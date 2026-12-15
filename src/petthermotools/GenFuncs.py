import contextlib
import numpy as np
import pandas as pd
import copy
from pathlib import Path
import psutil
import multiprocessing
import os
import re
import sys
import platform
import subprocess
from petthermotools.Compositions import *
from petthermotools.core_config import MAX_WORKERS, get_performance_core_count
# scipy.optimize (~0.3 s to import) is imported where nnls is used, so that MELTS worker processes,
# which import this module, start without it. ptt.nnls is still provided by __init__.py.


@contextlib.contextmanager
def _quiet_engine_output():
    """Redirect fd 1/2 (stdout/stderr) to the null device for the duration of the block.

    The alphaMELTS C engine writes its progress text to stderr (fd 2) as many small, unbuffered
    writes -- about 400 KB for one small run. Where that lands determines the cost: in a real
    Jupyter/VS Code kernel every worker's fd 2 funnels through one shared pipe, measured ~40%
    slower than letting it go to the null device instead (see MAINTENANCE_NOTES.md). Used by the
    worker functions behind `multi_path`, `equilibrate_multi`, `findLiq_multi`, `findCO2_multi`,
    `mineral_cosaturation` and the melting calculations, each via their own `quiet_engine` kwarg.

    Restores the original descriptors in a `finally`, including on an exception, so a worker's own
    traceback (printed via fd 2 by the normal Python/multiprocessing machinery) is never silently
    lost -- only the engine's own writes, made *inside* this block, are discarded.

    A Python-level sys.stdout/sys.stderr that writes straight to fd 1/2 is swapped for the null
    device too (see _swap_std_streams_to_devnull); one that does not, such as ipykernel's OutStream
    in a notebook, is left alone, so Python prints inside the block still reach the notebook.
    """
    _flush_std_streams()
    saved = {fd: os.dup(fd) for fd in (1, 2)}
    saved_streams = (sys.stdout, sys.stderr)
    devnull = os.open(os.devnull, os.O_WRONLY)
    null_streams = []
    try:
        os.dup2(devnull, 1)
        os.dup2(devnull, 2)
        null_streams = _swap_std_streams_to_devnull(only_fd_backed=True)
        yield
    finally:
        _flush_std_streams()
        sys.stdout, sys.stderr = saved_streams
        for stream in null_streams:
            stream.close()
        for fd, dup in saved.items():
            os.dup2(dup, fd)
            os.close(dup)
        os.close(devnull)


def _flush_std_streams():
    # sys.stdout/sys.stderr can be None, e.g. in a Windows worker started without a console
    for stream in (sys.stdout, sys.stderr):
        if stream is not None:
            stream.flush()


def _writes_to_fd(stream, fd):
    # True for a terminal or Windows console stream on that fd; False for streams that send
    # output elsewhere (ipykernel's OutStream, StringIO) or have no fd at all
    try:
        return stream is not None and stream.fileno() == fd
    except (AttributeError, OSError, ValueError):   # io.UnsupportedOperation is OSError + ValueError
        return False


def _swap_std_streams_to_devnull(only_fd_backed):
    """Point sys.stdout/sys.stderr at the null device, after fd 1/2 have been redirected there.

    Redirecting the fds alone is not enough on Windows: when a process shares a console, Python's
    sys.stdout is a console stream that writes with WriteConsoleW to whatever handle fd 1 now refers
    to, and the NUL device rejects that with "OSError: [WinError 1] Incorrect function". In a
    worker that broke every MELTS calculation at MELTSdynamic()'s own start-up print (see
    MAINTENANCE_NOTES.md 2026-11-08). The null file is opened as UTF-8 so any character can be
    printed to it, whatever the platform's default encoding.
    """
    opened = []
    for name, fd in (("stdout", 1), ("stderr", 2)):
        if not only_fd_backed or _writes_to_fd(getattr(sys, name), fd):
            opened.append(open(os.devnull, "w", encoding="utf-8"))
            setattr(sys, name, opened[-1])
    return opened


_quiet_redirect_done = False   # see _permanently_quiet_engine_output below; one flag per
                                # WORKER PROCESS (spawn gives each worker a fresh copy of this
                                # module, so this starts False in every worker and is only ever
                                # flipped once per process).


def _permanently_quiet_engine_output():
    """One-way fd 1/2 -> devnull redirect that is never restored, applied at most once per
    worker process. NOT the same thing as the `_quiet_engine_output()` context manager above, and
    deliberately not built on it -- that one is a `with`-block that restores the real fd 1/2 on
    exit, which is provably too narrow for the alphaMELTS engine: it buffers its own stdout/stderr
    output internally (confirmed by direct test, originally for findLiq_multi -- wrapping one
    findLiq_MELTS call in `with _quiet_engine_output():` let every byte of "alphaMELTS for Python
    version..."/"...Checking saturation state..."/"Convergence error..." chatter through anyway,
    landing AFTER the block had already restored the real fd 2, because the flush happens at
    process exit, not during the call) and the same delayed-flush mechanism is what let "Caught
    SIGTERM: a termination request was sent to the program" through on every timeout-kill. A
    redirect that is simply never undone catches the flush no matter when it happens, confirmed
    against a real SIGTERM kill mid-calculation (5/5 trials, zero leaked bytes).

    ONLY safe to call from inside a genuinely short-lived multiprocessing worker (one spawned via
    `Process(target=...)`, used for exactly one task or a small, bounded group, then retired) --
    NEVER from a long-lived process such as the caller's own main/notebook-kernel process, since
    there is nothing to later "restore" it and every subsequent print/output in that process would
    be silently lost for the rest of the session. Confirm the calling function's own signature is
    `(q, index, ...)`/`(q, i, ...)` (a worker target, not a top-level public function the user calls
    directly) before using this.
    """
    global _quiet_redirect_done
    if _quiet_redirect_done:
        return
    _flush_std_streams()
    devnull = os.open(os.devnull, os.O_WRONLY)
    os.dup2(devnull, 1)
    os.dup2(devnull, 2)
    os.close(devnull)
    # Worker errors reach the parent through the result queue (mp_utils), not stderr, so nothing
    # is lost by swapping both streams unconditionally here
    _swap_std_streams_to_devnull(only_fd_backed=False)
    _quiet_redirect_done = True


Names = {'liquid1': '_Liq',
        'olivine1': '_Ol',
        'orthopyroxene1': '_Opx',
        'clinopyroxene1': '_Cpx',
        'garnet1': '_Grt',
        'spinel1': '_Sp',
        'alkali-feldspar1': '_Kspar',
        'quartz1': '_Qtz',
        'rhm-oxide1': '_Rhm',
        'apatite1': '_Apa',
        'olivine2': '_Ol2',
        'plagioclase1': '_Plag',
        'clinopyroxene2': '_Cpx2',
        'clinopyroxene3': '_Cpx3',
        'plagioclase2': '_Plag2',
        'spinel2': '_Sp2',
        'alkali-feldspar2': '_Kspar2',
        'garnet2': '_Grt2',
        'rhm-oxide2': '_Rhm2',
        'quartz2': '_Qtz2',
        'orthopyroxene2': '_Opx2',
        'apatite2': '_Apa2',
        'fluid1': '_Fl',
        'liquid2': '_Liq2',
        'liquid3': '_Liq3',
        'liquid4': '_Liq4',}
        # 'feldspar1': '_Fsp',
        # 'feldspar2': '_Fsp2'}

Names_MM = {'liq1': '_Liq',
            'ol1': '_Ol',
            'opx1': '_Opx',
            'cpx1': '_Cpx',
            'g1': '_Grt',
            'spl1': '_Sp',
            'fsp1': '_Fsp',
            'ol2': '_Ol2',
            'cpx2': '_Cpx2',
            'cpx3': '_Cpx3',
            'opx2': '_Opx2',
            'g2': '_Grt2',
            'fsp2': '_Fsp2',
            'spl2': '_Sp2',
            'fl1': '_Fl',
            'liq2': '_Liq2',
            'liq3': '_Liq3',
            'liq4': '_Liq4',
            'pl1': '_Plag',
            'pl2': '_Plag2',
            'afs1': '_Kspar',
            'afs2': '_Kspar2'}

Names_MM_replace = {'liq1': 'liquid1',
            'ol1': 'olivine1',
            'opx1': 'orthopyroxene1',
            'cpx1': 'clinopyroxene1',
            'g1': 'garnet1',
            'spl1': 'spinel1',
            'fsp1': 'feldspar1',
            'ol2': 'olivine1',
            'cpx2': 'clinopyroxene2',
            'cpx3': 'clinopyroxene3',
            'opx2': 'orthopyroxene2',
            'g2': 'garnet2',
            'fsp2': 'feldspar2',
            'spl2': 'spinel2',
            'ilm1': 'rhm-oxide1',
            'ilm2': 'rhm-oxide2',
            'fl1': 'fluid1',
            'liq2': 'liquid2',
            'liq3': 'liquid3',
            'liq4': 'liquid4',
            'pl1': 'plagioclase1',
            'pl2': 'plagioclase2',
            'afs1': 'alkali-feldspar1',
            'afs2': 'alkali-feldspar2'}

# Molar masses
molar_masses = {
    "SiO2_Liq": 60.0843,
    "Al2O3_Liq": 101.9613,
    "TiO2_Liq": 79.866,
    "FeOt_Liq": 71.844,
    "MgO_Liq": 40.304,
    "MnO_Liq": 70.937,
    "CaO_Liq": 56.077,
    "Na2O_Liq": 61.979,
    "K2O_Liq": 94.196
}

OXIDE_MW = {
    "SiO2": 60.084,
    "TiO2": 79.866,
    "Al2O3": 101.961,
    "Fe2O3": 159.69,
    "Cr2O3": 151.990,
    "FeO": 71.844,
    "MnO": 70.937,
    "MgO": 40.304,
    "CaO": 56.077,
    "Na2O": 61.979,
    "K2O": 94.200,
    "P2O5": 141.945,
    "H2O": 18.015,
    "CO2": 44.010,
}

OXIDE_N = {
    "SiO2": 2,
    "TiO2": 2,
    "Al2O3": 3,
    "Fe2O3": 3,
    "Cr2O3": 3,
    "FeO": 1,
    "MnO": 1,
    "MgO": 1,
    "CaO": 1,
    "Na2O": 1,
    "K2O": 1,
    "P2O5": 5,
    "H2O": 1,
    "CO2": 2,
}

CATION_MW = {
    "SiO2": 28.086,  # Si
    "TiO2": 47.868,  # Ti
    "Al2O3": 26.982,  # Al
    "Fe2O3": 55.845,  # Fe
    "Cr2O3": 51.996,  # Cr
    "FeO": 55.845,  # Fe
    "MnO": 54.938,  # Mn
    "MgO": 24.305,  # Mg
    "CaO": 40.078,  # Ca
    "Na2O": 22.990,  # Na
    "K2O": 39.098,  # K
    "P2O5": 30.974,  # P
    "H2O": 1.008,  # H
    "CO2": 12.011,  # C
}

CATION_N = {
    "SiO2": 1,
    "TiO2": 1,
    "Al2O3": 2,
    "Fe2O3": 2,
    "Cr2O3": 2,
    "FeO": 1,
    "MnO": 1,
    "MgO": 1,
    "CaO": 1,
    "Na2O": 2,
    "K2O": 2,
    "P2O5": 2,
    "H2O": 2,
    "CO2": 1,
}


def calculate_retained_masses(
    results: dict, residual: list[str] = ["liquid"]
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Calculates retained mass (g) and retention fraction (%) for each phase

    between step t and step t+1.

    Parameters
    ----------
    results : dict
        Contains 'mass_g' DataFrame and individual phase composition DataFrames.
    residual : list of str, default ['liquid']
        Phases to consider 100% retained (fixed). Can contain any combination of:
        'liquid', 'fluid', and/or 'solid'.
    """
    mass_df = results["mass_g"].copy()
    mass_df = mass_df.loc[:,~mass_df.columns.str.contains('_cumsum')]
    phase_dict = results.copy()

    n_steps_minus_1 = len(mass_df) - 1
    mass_cols = {c: i for i, c in enumerate(mass_df.columns)}
    # mass_df's own values read once as a plain array -- `.loc[t, p]`
    # label lookups inside the per-step loop below were a real, if smaller,
    # contributor to the same pandas-indexing overhead profiled as the
    # dominant cost of this function (confirmed 2026-10-20); a RangeIndex
    # (which mass_df always has, coming out of compile_results/stich) makes
    # label == position here, which the ORIGINAL code already implicitly
    # relied on (`mass_df.loc[t, p]` with `t` a plain loop integer), so
    # positional array access is exactly equivalent, not just faster.
    mass_arr = mass_df.to_numpy()

    # Preallocated arrays (not DataFrames) for the two outputs, matching
    # the original's all-zero initialisation -- filled via cheap array
    # writes in the loop below, wrapped in a DataFrame only once at the
    # end, same index/columns as before.
    retained_mass_arr = np.zeros((n_steps_minus_1, len(mass_df.columns)))
    retention_fraction_arr = np.zeros((n_steps_minus_1, len(mass_df.columns)))

    # Per-phase (NOT per-step) cache: the Fe-species column filter only
    # depends on a phase's own DataFrame columns, which never change
    # during this function, and the whole (steps x oxides) array can be
    # pulled out of pandas ONCE instead of via a fresh `.loc[step, cols]`
    # lookup on every single (phase, step) query -- confirmed by profiling
    # (2026-10-20) that this was the dominant cost of `stich`/`calculate_
    # retained_masses` for a batch with Frac_solid/Frac_fluid set:
    # clean_phase_comp was called ~1000+ times per run, re-deriving its
    # column filter and re-walking pandas' label-based indexing machinery
    # every time, for data that is identical across every one of those
    # calls for a given phase.
    _phase_arrays: dict[str, np.ndarray] = {}

    def _phase_array(phase_name: str) -> np.ndarray:
        arr = _phase_arrays.get(phase_name)
        if arr is None:
            df = phase_dict[phase_name]
            # Regex matches FeO, Fe2O3, or Fe3/Fet variations, leaving FeOt intact
            exclude_pattern = r"^(FeO|Fe2O3)(_|\b)|^Fe3.*Fet"
            cols_to_use = [
                c
                for c in df.columns
                if not re.search(exclude_pattern, c, re.IGNORECASE)
            ]
            arr = df[cols_to_use].fillna(0.0).to_numpy() / 100.0
            _phase_arrays[phase_name] = arr
        return arr

    def clean_phase_comp(phase_name: str, step: int) -> np.ndarray:
        """Extracts compositional vector excluding non-total Fe species dynamically."""
        return _phase_array(phase_name)[step]

    def is_fixed_phase(phase_name: str) -> bool:
        """Determines if a phase should be 100% retained based on the residual list."""
        name_lower = phase_name.lower()
        if "liquid" in residual and name_lower.startswith("liquid"):
            return True
        if "fluid" in residual and name_lower.startswith("fluid"):
            return True
        if "solid" in residual and not (
            name_lower.startswith("liquid") or name_lower.startswith("fluid")
        ):
            return True
        return False

    for t in range(len(mass_df) - 1):
        # 1. Identify active phases at step t
        active_phases = [
            p
            for p in mass_df.columns
            if p in phase_dict and mass_arr[t, mass_cols[p]] > 0
        ]

        if not active_phases:
            continue

        # Separate phases into fixed (100% retained) vs variable (solved by NNLS)
        fixed_phases = [p for p in active_phases if is_fixed_phase(p)]
        variable_phases = [p for p in active_phases if not is_fixed_phase(p)]

        # 2. Calculate total oxide mass target at step t+1 (C_next)
        active_next_phases = [
            p
            for p in mass_df.columns
            if p in phase_dict and mass_arr[t + 1, mass_cols[p]] > 0
        ]

        if not active_next_phases:
            continue

        # Get number of oxide columns from the first phase
        sample_phase = clean_phase_comp(active_phases[0], t)
        num_oxides = len(sample_phase)

        C_next = np.zeros(num_oxides)
        for p in active_next_phases:
            p_mass = mass_arr[t + 1, mass_cols[p]]
            p_comp = clean_phase_comp(p, t + 1)
            C_next += p_mass * p_comp

        # 3. Process Fixed Phases (Retain 100% mass at step t)
        C_fixed = np.zeros(num_oxides)
        for p in fixed_phases:
            orig_mass = mass_arr[t, mass_cols[p]]
            p_comp = clean_phase_comp(p, t)

            # Store 100% retention directly
            retained_mass_arr[t, mass_cols[p]] = orig_mass
            retention_fraction_arr[t, mass_cols[p]] = 100.0

            # Accumulate oxide mass contribution from fixed phases
            C_fixed += orig_mass * p_comp

        # 4. If no variable phases need solving, proceed to next step
        if not variable_phases:
            continue

        # 5. Build Composition Matrix A_var for variable phases
        A_var_list = []
        for p in variable_phases:
            comp_row = clean_phase_comp(p, t)
            A_var_list.append(comp_row)

        A_var = np.array(A_var_list).T  # Shape: (num_oxides, num_variable_phases)

        # 6. Adjust target vector: C_target = C_next - C_fixed
        C_target = C_next - C_fixed
        C_target = np.maximum(
            0.0, C_target
        )  # Enforce non-negative target mass

        # Clean NaNs / Infs
        A_var = np.nan_to_num(A_var, nan=0.0, posinf=0.0, neginf=0.0)
        C_target = np.nan_to_num(C_target, nan=0.0, posinf=0.0, neginf=0.0)

        # Filter inactive oxide rows
        valid_rows = (np.abs(A_var).sum(axis=1) > 0) | (C_target > 0)
        A_var_clean = A_var[valid_rows]
        C_target_clean = C_target[valid_rows]

        if A_var_clean.size == 0 or np.all(C_target_clean == 0):
            continue

        # 7. Solve NNLS for variable phases
        from scipy.optimize import nnls
        retained_masses, _ = nnls(A_var_clean, C_target_clean)

        # 8. Store results for variable phases
        for idx, p in enumerate(variable_phases):
            r_mass = retained_masses[idx]
            orig_mass = mass_arr[t, mass_cols[p]]

            retained_mass_arr[t, mass_cols[p]] = r_mass
            retention_fraction_arr[t, mass_cols[p]] = (
                (r_mass / orig_mass) * 100.0 if orig_mass > 0 else 0.0
            )

    retained_mass_df = pd.DataFrame(
        retained_mass_arr, index=mass_df.index[:-1], columns=mass_df.columns
    )
    retention_fraction_df = pd.DataFrame(
        retention_fraction_arr, index=mass_df.index[:-1], columns=mass_df.columns
    )

    return retained_mass_df, retention_fraction_df

# Number of cations per oxide
cation_numbers = {
    "SiO2_Liq": 1,
    "Al2O3_Liq": 2,
    "TiO2_Liq": 1,
    "FeOt_Liq": 1,
    "MgO_Liq": 1,
    "MnO_Liq": 1,
    "CaO_Liq": 1,
    "Na2O_Liq": 2,
    "K2O_Liq": 2
}

def control_path_parameters(L, P_bar, T_C, P_start_bar, T_start_C, P_end_bar, T_end_C,
                            dp_bar, dt_C, P_path_bar, T_path_C, fO2_offset):
    if P_bar is None:
        P_bar = [None] * int(L)
    elif type(P_bar) == float or type(P_bar) == int:
        P_bar = np.zeros(int(L)) + P_bar
    if T_C is None:
        T_C = [None] * int(L)
    elif type(T_C) == float or type(T_C) == int:
        T_C = np.zeros(int(L)) + T_C

    if P_start_bar is None:
        P_start_bar = [None] * int(L)
    elif type(P_start_bar) == float or type(P_start_bar) == int:
        P_start_bar = np.zeros(int(L)) + P_start_bar
    if T_start_C is None:
        T_start_C = [None] * int(L)
    elif type(T_start_C) == float or type(T_start_C) == int:
        T_start_C = np.zeros(int(L)) + T_start_C

    if P_end_bar is None:
        P_end_bar = [None] * int(L)
    elif type(P_end_bar) == float or type(P_end_bar) == int:
        P_end_bar = np.zeros(int(L)) + P_end_bar
    if T_end_C is None:
        T_end_C = [None] * int(L)
    elif type(T_end_C) == float or type(T_end_C) == int:
        T_end_C = np.zeros(int(L)) + T_end_C

    if dp_bar is None:
        dp_bar = [None] * int(L)
    elif type(dp_bar) == float or type(dp_bar) == int:
        dp_bar = np.zeros(int(L)) + dp_bar
    if dt_C is None:
        dt_C = [None] * int(L)
    elif type(dt_C) == float or type(dt_C) == int:
        dt_C = np.zeros(int(L)) + dt_C

    if P_path_bar is None:
        P_path_bar = [None] * int(L)
    elif len(np.shape(P_path_bar))  == 1:
        P_path_bar = np.vstack([P_path_bar] * int(L))
    if T_path_C is None:
        T_path_C = [None] * int(L)
    elif len(np.shape(T_path_C))  == 1:
        T_path_C = np.vstack([T_path_C] * int(L))

    if fO2_offset is None:
        fO2_offset = [None] * int(L)
    elif type(fO2_offset) == float or type(fO2_offset) == int:
        fO2_offset = np.zeros(int(L)) + fO2_offset

    return P_bar, T_C, P_start_bar, T_start_C, P_end_bar, T_end_C, dp_bar, dt_C, P_path_bar, T_path_C, fO2_offset

def merge_sequential_phases(output_dict):
    """
    Identifies mineral phases of the same group and merges them into a single 
    dataframe if they never coexist (mass_g > 0) in the same row.
    """
    # 1. Identify groups (e.g., 'cpx', 'spl', 'ilm')
    groups = {}
    for key in output_dict.keys():
        if key in ["sys", "Conditions"] or key.endswith("_prop"):
            continue
        
        match = re.match(r"([a-zA-Z\-]+)([0-9]+)", key)
        if match:
            prefix, _ = match.groups()
            if prefix not in groups:
                groups[prefix] = []
            groups[prefix].append(key)

    new_dict = {k: v for k, v in output_dict.items() if k in ["sys", "Conditions"]}
    
    for prefix, instances in groups.items():
        # Sort instances to ensure deterministic merging (cpx1, cpx2...)
        instances.sort(key=lambda x: int(re.search(r'\d+', x).group()))
        
        # We will keep a list of "active" merged bins for this mineral
        # Each bin: {'data': df, 'prop': df, 'indices_with_mass': set}
        bins = []

        for inst in instances:
            df_data = output_dict[inst]
            df_prop = output_dict[f"{inst}_prop"]
            
            # Identify row indices where this phase exists (mass > 0)
            current_active_rows = set(df_prop.index[df_prop['mass_g'] > 0].tolist())
            
            merged = False
            for b in bins:
                # Check for overlap: Is the intersection of active rows empty?
                if not current_active_rows.intersection(b['active_rows']):
                    # NO OVERLAP: Merge this instance into the existing bin
                    # We combine data; assuming identical columns, we fill zeros/NaNs
                    b['data'] = b['data'].add(df_data, fill_value=0)
                    b['prop'] = b['prop'].add(df_prop, fill_value=0)
                    b['active_rows'].update(current_active_rows)
                    merged = True
                    break
            
            if not merged:
                # OVERLAP or FIRST INSTANCE: Create a new bin
                bins.append({
                    'data': df_data.copy(),
                    'prop': df_prop.copy(),
                    'active_rows': current_active_rows
                })

        # 2. Re-insert merged/separated bins back into the dictionary with new numbering
        for i, b in enumerate(bins, 1):
            new_label = f"{prefix}{i}"
            new_dict[new_label] = b['data']
            new_dict[f"{new_label}_prop"] = b['prop']

    return new_dict

# Oxides used to judge how similar two clinopyroxenes are (those missing from a model are skipped)
_CPX_COMPARE_OXIDES = ['SiO2', 'TiO2', 'Al2O3', 'Cr2O3', 'FeOt', 'MnO', 'MgO', 'CaO', 'Na2O', 'K2O']

def order_clinopyroxenes(Results, prefix="clinopyroxene"):
    """
    Relabels the clinopyroxenes in one result dictionary so the labels mean the same for
    every model (MELTS or MAGEMin) and every row:

    - a clinopyroxene on its own is always clinopyroxene1;
    - when two coexist, the higher-CaO one (augite) is clinopyroxene1 and the lower-CaO one
      (e.g. pigeonite) is clinopyroxene2;
    - when three or more coexist, the two most similar in composition to the latest
      clinopyroxene1 and clinopyroxene2 (from earlier rows) keep those labels, higher CaO
      first, and the less similar ones become clinopyroxene3, 4, ... If there is no earlier
      row to compare with, the highest-CaO one is clinopyroxene1 and the lowest-CaO one
      clinopyroxene2.

    Each row is only reordered between the existing clinopyroxene tables (composition and
    '_prop' together), so no values are created or lost. A table left with no
    clinopyroxene in any row is removed.

    Parameters:
    ----------
    Results : dict
        Results of one calculation with long phase names ('clinopyroxene1',
        'clinopyroxene1_prop', ...), as in `stich_work` before the column suffixes are added.
        The '_prop' tables must have a 'mass_g' column.
    prefix : str
        Phase name to reorder.

    Returns:
    ----------
    Results : dict
        The same dictionary, with the clinopyroxene tables reordered.
    """
    names = sorted((k for k in Results if re.fullmatch(rf"{prefix}\d+", k)),
                   key=lambda k: int(k[len(prefix):]))
    if len(names) < 2:
        return Results

    present_all = np.column_stack([Results[f"{n}_prop"]['mass_g'].fillna(0.0).to_numpy(dtype=float) > 0
                                   for n in names])
    oxides = [c for c in _CPX_COMPARE_OXIDES if all(c in Results[n].columns for n in names)]
    comp = np.stack([Results[n][oxides].fillna(0.0).to_numpy(dtype=float) for n in names])
    i_cao = oxides.index('CaO')

    n_rows = present_all.shape[0]
    perm = np.tile(np.arange(len(names)), (n_rows, 1))   # perm[row, slot] = table the row comes from
    ref = [None, None]                                   # latest clinopyroxene1 / 2 compositions
    for r in range(n_rows):
        present = np.flatnonzero(present_all[r])
        if len(present) == 0:
            continue
        by_cao = present[np.argsort(-comp[present, r, i_cao], kind="stable")]
        if len(present) <= 2:
            order = list(by_cao)
        else:
            if ref[0] is not None and ref[1] is not None:
                pairs = [(a, b) for a in present for b in present if a != b]
                a, b = min(pairs, key=lambda p: np.linalg.norm(comp[p[0], r] - ref[0])
                                                + np.linalg.norm(comp[p[1], r] - ref[1]))
                if comp[a, r, i_cao] < comp[b, r, i_cao]:
                    a, b = b, a
            else:
                a, b = by_cao[0], by_cao[-1]
            order = [a, b] + [p for p in by_cao if p not in (a, b)]
        perm[r] = order + [p for p in range(len(names)) if p not in order]
        ref[0] = comp[order[0], r]
        if len(order) > 1:
            ref[1] = comp[order[1], r]

    if (perm == np.arange(len(names))).all():
        return Results

    rows = np.arange(n_rows)[None, :]
    for kind in ("", "_prop"):
        columns = list(dict.fromkeys(c for n in names for c in Results[n + kind].columns))
        tables = [Results[n + kind].reindex(columns=columns) for n in names]
        values = np.stack([t.to_numpy() for t in tables])[perm.T, rows]
        for s, n in enumerate(names):
            Results[n + kind] = pd.DataFrame(values[s], index=tables[s].index,
                                             columns=columns).infer_objects()

    for s, n in enumerate(names):
        if s > 0 and not present_all[rows[0], perm[:, s]].any():
            del Results[n], Results[n + "_prop"]
    return Results

def estimate_t(comp=None, P_bar=None):
    # Use eq22 from Putirka 2008 to estimate the liquidus temperate of a melt - provides a starting point for the liquidus search routine
    if isinstance(comp, dict):
        df = pd.DataFrame([comp])
        comp_is_single = True
    elif isinstance(comp, pd.DataFrame):
        df = comp.copy()
        comp_is_single = False
    else:
        raise TypeError("comp must be dict or pandas DataFrame")

    df = df.fillna(0.0)

    n_rows = len(df)

    if np.isscalar(P_bar):
        P = pd.Series(P_bar, index=df.index)
    else:
        P = pd.Series(P_bar)

        if comp_is_single:
            # Single composition, multiple pressures
            df = pd.concat([df]*len(P), ignore_index=True)
            P = pd.Series(P.values, index=df.index)
            n_rows = len(df)
        else:
            if len(P) != n_rows:
                raise ValueError("Length of P_bar must match number of compositions")

            P.index = df.index

    P_GPa = P / 10000.0

    oxide_moles = pd.DataFrame(index=df.index)

    for oxide in molar_masses:
        oxide_moles[oxide] = df.get(oxide, 0.0) / molar_masses[oxide]

    cation_moles = pd.DataFrame(index=df.index)

    for oxide in oxide_moles.columns:
        moles = oxide_moles[oxide] * cation_numbers[oxide]
        cation_moles[oxide] = moles

    cation_moles = cation_moles.div(cation_moles.sum(axis=1), axis=0)

    # Extract components
    Fe = cation_moles.get('FeOt_Liq', 0)
    Mg = cation_moles.get('MgO_Liq', 0)
    Mn = cation_moles.get('MnO_Liq', 0)
    Ca = cation_moles.get('CaO_Liq', 0)
    Si = cation_moles.get('SiO2_Liq', 1e-12)
    Al = cation_moles.get('Al2O3_Liq', 0)
    Ti = cation_moles.get('TiO2_Liq', 0)

    CNM = Fe + Mg + Mn + Ca
    CSi = Si

    # Numerical safety
    CNM = np.clip(CNM, 1e-12, None)
    CSi = np.clip(CSi, 1e-12, None)
    Al  = np.clip(Al, 0, 0.999999)
    Ti  = np.clip(Ti, 0, 0.999999)
    Mn  = np.clip(Mn, 0, 0.999999)
    Fe  = np.clip(Fe, 0, 0.999999)
    Mg  = np.clip(Mg, 1e-12, None)

    NF = (7/2)*np.log(1-Al) + 7*np.log(1-Ti)

    H2O = df.get("H2O_Liq", 0)

    lnD = np.log(
        (0.666 - (-0.049*Mn + 0.027*Fe))
        /
        (Mg + 0.259*Mn + 0.299*Fe)
    )

    T = (
        (15294.6 + 1318.8*P_GPa + 2.4834*(P_GPa**2))
        /
        (8.048
         + 2.8352*lnD
         + 2.097*np.log(1.5*CNM)
         + 2.575*np.log(3*CSi)
         - 1.41*NF
         + 0.222*H2O
         + 0.5*P_GPa)
    )

    T[T < 750] = 750

    if comp_is_single and np.isscalar(P_bar):
        return T.iloc[0]

    return T

def memory_limit(cores = multiprocessing.cpu_count()):
    if psutil.virtual_memory().available/(1034**3) < 2:
        if cores > 2:
            print("Limiting calculations to 2 processes due to limitations in available memory")
            return 2
        else:
            return cores
    elif psutil.virtual_memory().available/(1034**3) < 4:
        if cores > 4:
            print("Limiting calculations to 4 processes due to limitations in available memory")
            return 4
        else:
            return cores
    elif psutil.virtual_memory().available/(1024**3)<6:
        if cores > 6:
            print("Limiting calculations to 6 processes due to limitations in available memory")
            return 6
        else:
            return cores
    else:
        return cores

def check_array(var):
    '''
    Checks the provided data is a numpy array. If a list or pandas Series is provided instead
    it is converted.
    '''
    if type(var) == list:
        var_new = np.array(var)
        return var_new
    elif isinstance(var, pd.Series):
        # Independent of to_float's own pd.Series handling (see that function's
        # comment for the full diagnosis) -- check_array is called on its own in
        # some places, and its stated job is "guarantee this is a numpy array", so
        # it should not pass a Series through unconverted either.
        return var.to_numpy()
    else:
        return var

def rename_keys_with_prefix(d, mapping):
    '''
    Renames keys in a dictionary based on an exact match or a prefix match defined 
    in a mapping dictionary.

    This is primarily used to convert short-form phase names (e.g., 'ol1') from 
    MAGEMinCalc into longer names used by alphaMELTS for Python (e.g., 'olivine1').

    Parameters:
    ----------
    d : dict
        The input dictionary whose keys need renaming.
    mapping : dict
        A mapping dictionary where keys are the old names/prefixes (e.g., 'ol1') 
        and values are the new names/prefixes (e.g., 'olivine1').

    Returns:
    ---------
    new_dict : dict
        A new dictionary with the keys renamed according to the mapping logic.
    '''
    new_dict = {}
    for k, v in d.items():
        # 1. Exact match
        if k in mapping:
            new_key = mapping[k]

        # 2. Prefix match (e.g. ol1_ → olivine1_)
        else:
            new_key = k
            for old, new in mapping.items():
                if k.startswith(old + "_"):
                    new_key = k.replace(old, new, 1)
                    break

        new_dict[new_key] = v
    return new_dict

# Julia package versions this release of PetThermoTools is tested with: checked when MAGEMinCalc
# is loaded, and installed by install_MAGEMinCalc() / update_MAGEMinCalc()
_MAGEMINCALC_VERSION = "0.7.0"
_MAGEMIN_C_VERSION = "2.4.6"

_JULIA_INITIALIZED = False
_JULIA_MAIN_READY = False
_JULIA_WORKERS_READY = False

def _ensure_julia_main_ready():
    """
    Lightweight bootstrap: activates the Julia project on the MAIN embedded
    session and loads MAGEMinCalc there, but does NOT start any `Distributed`
    worker processes. This is all that `equilibrate`/`equilibrate_multi` and
    `findLiq_julia` (via `findLiq_multi`) actually need -- both call
    `jl.MAGEMinCalc.<...>` directly on the main session and get their own
    speed-up from MAGEMin_C's internal threading inside a single
    `multi_point_minimization` call (see `_ensure_julia_ready`'s
    `PYTHON_JULIACALL_THREADS` comment), not from `Distributed`/`addprocs`.

    Previously, these two call paths only worked if the user had already
    called `activate_petthermotools_env()` (-> `_ensure_julia_workers()`)
    first -- the only place that loaded MAGEMinCalc onto Main at all --
    which also unconditionally paid the `addprocs(cores, ...)` start-up cost
    (booting `cores` full separate Julia processes) even though neither call
    path uses those workers. Splitting this out means `equilibrate_multi`/
    `findLiq_multi`'s MAGEMin branches can self-initialise on first use.

    `_ensure_julia_workers()` (below) still does everything this does PLUS
    the `Distributed` worker pool, for `multi_path_julia`/`barometry`-style
    calls that genuinely parallelise across per-row `pmap` tasks -- call that
    (or `activate_petthermotools_env()`) instead when you need those workers.
    """
    global _JULIA_MAIN_READY

    if not _JULIA_MAIN_READY:
        _ensure_julia_ready()

        from juliacall import Main as jl

        env_dir = Path.home() / ".petthermotools_julia_env"
        jl_env_path = env_dir.as_posix()

        jl.seval(f"""
            using Pkg
            Pkg.activate("{jl_env_path}")
            using MAGEMinCalc
            if pkgversion(MAGEMinCalc) != v"{_MAGEMINCALC_VERSION}" || pkgversion(MAGEMinCalc.MAGEMin_C) != v"{_MAGEMIN_C_VERSION}"
                error("Incorrect version! Expected MAGEMinCalc v{_MAGEMINCALC_VERSION} with MAGEMin_C v{_MAGEMIN_C_VERSION}, " *
                      "found MAGEMinCalc v$(pkgversion(MAGEMinCalc)) with MAGEMin_C v$(pkgversion(MAGEMinCalc.MAGEMin_C)). " *
                      "Please run ptt.update_MAGEMinCalc()")
            end
        """)

        _JULIA_MAIN_READY = True

def _ensure_julia_workers():
    """
    The master function that actually boots the environment and workers.
    It checks the flag so it only ever executes once per session.
    """
    global _JULIA_WORKERS_READY

    if not _JULIA_WORKERS_READY:
        print("Initializing MAGEMin environment and workers...")
        _ensure_julia_main_ready()  # Main session + MAGEMinCalc, idempotent

        import sys
        from juliacall import Main as jl

        env_dir = Path.home() / ".petthermotools_julia_env"
        jl_env_path = env_dir.as_posix()

        # Format Python path safely for Julia strings (prevents Windows crash)
        py_exe = sys.executable.replace('\\', '\\\\')
        cores = memory_limit(cores=get_performance_core_count())

        # 2. Boot Workers with STRICT environment mapping
        # This guarantees workers know exactly which Python to use for PythonCall
        jl.seval(f"""
            using Distributed
            if nworkers() <= 1
                addprocs(
                    {cores},
                    exeflags=["--project={jl_env_path}"],
                    env=Dict(
                        "JULIA_PYTHONCALL_EXE" => "{py_exe}",
                        "JULIA_CONDAPKG_BACKEND" => "Null",
                        "JULIA_PROJECT" => "{jl_env_path}"
                    )
                )
            end
        """)

        # 3. Force environment activation on all workers
        jl.seval("@everywhere import Pkg")
        jl.seval(f'@everywhere Pkg.activate("{jl_env_path}")')

        # 4. Load the packages
        # jl.seval("@everywhere using PythonCall")
        jl.seval("@everywhere using MAGEMinCalc")
        print("Julia Environment and Workers Ready.")
        # MAGEMinCalc loads MAGEMin_C with `using`, so it is reachable as MAGEMinCalc.MAGEMin_C
        print(f"MAGEMinCalc v{jl.seval('string(pkgversion(MAGEMinCalc))')}, "
              f"MAGEMin_C v{jl.seval('string(pkgversion(MAGEMinCalc.MAGEMin_C))')}")
        _JULIA_WORKERS_READY = True

def activate_petthermotools_env():
    """
    Public API: Smart Activator. Boots the main Julia session AND the
    Distributed worker pool (for multi_path_julia/barometry-style calls).

    No longer required before equilibrate/equilibrate_multi, a MAGEMin
    findLiq_multi call or a MAGEMin phaseDiagram_calc -- these self-initialise
    the lightweight main-session path on first use (see
    _ensure_julia_main_ready's docstring). Still useful/necessary before
    path()/crystallisation/barometry-style calls that use the Distributed pool
    this also boots.

    Pre-loads Mac/Linux. Defers Windows to protect MELTS multiprocessing.

    Note: the Julia environment this activates (`~/.petthermotools_julia_env`) is a
    single, shared location used by every Python environment (conda envs, venvs, ...)
    on this machine -- not one per environment. See `install_MAGEMinCalc`'s docstring
    for the full explanation.
    """
    # Environment variables that must be set before juliacall's first
    # import (JULIA_PYTHONCALL_EXE, JULIA_CONDAPKG_BACKEND,
    # PYTHON_JULIACALL_THREADS) are all set inside _ensure_julia_ready()
    # itself now, so every entry point gets them, not just this one.
    _ensure_julia_workers()  # calls _ensure_julia_ready() first, internally
    # else:
    #     print("Windows detected: Environment pre-activation is bypassed to prevent process deadlocks.")
    #     print("MAGEMin workers will automatically load when you run your first calculation.")

def cleanup_julia_workers():
    """
    Public API: Manual shutdown for Windows users.
    Run this before a MELTS calculation if MAGEMin was previously run.
    """
    global _JULIA_WORKERS_READY
    if platform.system() == "Windows":
        if _JULIA_WORKERS_READY:
            from juliacall import Main as jl
            print("Shutting down background MAGEMin workers...")
            jl.seval("rmprocs(workers())")
            _JULIA_WORKERS_READY = False
            print("Workers terminated. System resources released.")

def _ensure_julia_ready():
    """
    Private helper to configure Julia only when actually needed.
    This prevents 'import PetThermoTools' from being slow.
    """
    global _JULIA_INITIALIZED

    if not _JULIA_INITIALIZED:
        import juliapkg

        # Must be set BEFORE juliacall's first import anywhere in the
        # process -- it's read once when libjulia starts, not dynamically,
        # so setting it later (even earlier in this same function, after
        # something else has already imported juliacall) would be too late.
        # Without this, the embedded Julia process defaults to 1 thread,
        # and MAGEMin_C's own internal parallelism across points inside a
        # single multi_point_minimization call (used by findLiq_julia and
        # by the existing equilibrate/equilibrate_multi) never materialises.
        # Confirmed directly: a 200-point findLiq_julia batch took 614.6s at
        # 1 thread vs 167.0s at 4 threads (3.68x), same result either way.
        # Only for the ONE shared, internally-threaded call inside the main
        # embedded Julia process -- NOT a substitute for the separate
        # Distributed worker processes _ensure_julia_workers() starts for
        # path/crystallisation-style multi-row calls: MAGEMin_C's own
        # minimization functions use Threads.@threads internally, and Julia
        # forbids a second concurrent/nested use of that from ANY other
        # thread or task in the same process (confirmed directly: both
        # Threads.@threads and Threads.@spawn for independent, concurrent
        # MAGEMin_C sessions either crashed the process outright or raised
        # "`@threads :static` cannot be used concurrently or nested") -- so
        # Distributed (separate OS processes, each with its own Julia
        # runtime) remains the only safe way to run multiple independent
        # MAGEMin_C sessions at once, and stays unchanged here.
        #
        # Deliberately performance-cores-only (not all logical cores, e.g.
        # 4 of 8 on this machine's Apple Silicon 4P+4E split), even though a
        # real benchmark (40-row findLiq_julia batch, repeated twice each,
        # idle machine) measured all-logical-cores as ~18% faster (4
        # threads: 34.64s/35.17s; 8 threads: 28.55s/28.62s). Kept
        # conservative on purpose: MAGEMin_C's internal Threads.@threads
        # :static scheduling waits for the slowest thread every round, so
        # if something else on the machine is using an efficiency core at
        # the same time, that thread becomes the straggler EVERY round --
        # the all-cores setting could then end up slower than this default,
        # not faster, and leaves no headroom for other concurrent work
        # either way (the idle-machine benchmark above cannot see this,
        # since nothing else was competing for a core during it). This
        # mirrors the known reason MELTS's own multiprocessing pool (which
        # does use all logical cores, and is why MELTS batches show ~100%
        # in Activity Monitor vs MAGEMin's ~50%) is a deliberately
        # heavier-weight, dedicate-the-machine tool.
        #
        # To use more threads anyway (e.g. you know nothing else will be
        # running): set the env var yourself BEFORE `import petthermotools`
        # (or before calling any MAGEMin function) -- this uses setdefault,
        # so an already-set value is always honoured, no code change
        # needed:
        #     import os
        #     os.environ["PYTHON_JULIACALL_THREADS"] = "8"  # or your target count
        #     import petthermotools as ptt
        os.environ.setdefault("PYTHON_JULIACALL_THREADS", str(get_performance_core_count()))

        # juliacall's own documented recommendation whenever threads > 1:
        # without this, confirmed directly (macOS crash report) that a real
        # findLiq_julia call through Python can segfault -- SIGBUS inside
        # Julia's own JIT codegen lock (jl_generate_fptr_impl), a race
        # between threads compiling methods concurrently during MAGEMinCalc's
        # first real use. With it set, the same call converges correctly
        # with no crash. Trade-off (documented by juliacall itself): this
        # changes Python's signal handling, so Ctrl-C no longer raises
        # KeyboardInterrupt while inside a Julia call -- accepted here since
        # an occasional uninterruptible wait is far preferable to a segfault.
        os.environ.setdefault("PYTHON_JULIACALL_HANDLE_SIGNALS", "yes")

        # Also must be set before juliacall's first import, same reasoning
        # as above. Previously these two were only set inside the PUBLIC
        # activate_petthermotools_env() (before it called this function),
        # so equilibrate_multi/findLiq_multi's MAGEMin branches -- which
        # call this function directly, bypassing activate_petthermotools_
        # env() entirely -- never set them. Without JULIA_CONDAPKG_BACKEND
        # ="Null", CondaPkg provisions its OWN local Python environment
        # under the project folder (a `.CondaPkg/.pixi/...` directory) the
        # first time anything in MAGEMinCalc triggers a PythonCall init,
        # instead of using JULIA_PYTHONCALL_EXE's target -- confirmed
        # directly: this not only points PythonCall at the wrong Python,
        # the resulting fresh package resolution it triggers also silently
        # pulled in an incompatible Parsers version, breaking MAGEMinCalc's
        # CSV dependency entirely (`UndefVarError: xparse not defined in
        # Parsers`) for every subsequent import, not just that one call.
        os.environ.setdefault("JULIA_PYTHONCALL_EXE", sys.executable)
        os.environ.setdefault("JULIA_CONDAPKG_BACKEND", "Null")

        env_path = Path.home() / ".petthermotools_julia_env"

        if env_path.exists():
            # Register the project and version requirement
            os.environ["JULIA_PROJECT"] = str(env_path)
            juliapkg.require_julia("~1.11")

            # Pins Parsers to the 2.x line in juliacall's OWN private
            # bootstrap project (one per Python environment, e.g.
            # <env>/julia_env on Windows, ~/anaconda3/julia_env-style on
            # Mac/conda) -- a DIFFERENT project from ~/.petthermotools_
            # julia_env above, which install_MAGEMinCalc()/update_
            # MAGEMinCalc() already pin separately. Both pins are needed:
            # whichever project's Parsers loads FIRST in this process wins
            # for the rest of its life (Julia can't load two versions of
            # one package), and juliacall's own project always loads
            # first. Without this, a transitive, unconstrained pull of
            # Parsers in juliacall's project (via CondaPkg -> JSON) can
            # resolve to Parsers 3.0.0 (the registry's "latest" since
            # ~Oct 2026, which dropped the PosLen/xparse API MAGEMin_C's
            # own hard-pinned CSV dependency still needs), permanently
            # breaking `using MAGEMinCalc` for the rest of the process
            # with `UndefVarError: xparse not defined in Parsers` /
            # `PosLen not defined in WeakRefStrings` -- confirmed directly
            # on a fresh Windows install (petthermotools 1.2.1,
            # MAGEMinCalc 0.6.4): a clean `pip install` + `install_
            # MAGEMinCalc()` + `activate_petthermotools_env()` failed this
            # way every time until this exact fix (juliapkg.add then
            # juliapkg.resolve) was applied by hand, after which
            # activate_petthermotools_env() completed and findLiq_multi
            # converged 10/10. A file-based alternative (a package-shipped
            # juliapkg.json declaring the same constraint, which juliapkg
            # also auto-discovers) was tried first and reverted: it only
            # reaches users on an editable/source install, since `setup.py`
            # ships `*.jl` files but not `*.json`, so it silently protected
            # no released install at all. This code-based call has no such
            # gap -- it's live source, not packaging-dependent data. Only
            # ever changes anything the FIRST time a given Python
            # environment's juliacall project doesn't already have this
            # pin (juliapkg.resolve() is then a one-time cost for that
            # environment, not a per-call one -- see juliapkg's own
            # content-hash change-detection).
            juliapkg.add("Parsers", "69de0a69-1ddd-5017-9359-2bf0b02dc9f0", version="2")
            juliapkg.resolve()

            _JULIA_INITIALIZED = True
            print("Julia environment detected.")
        else:
            print("Julia environment not available. Please run the `install_MAGEMinCalc()` function first.")

def _reset_comp_index(comp):
    '''
    The calculations look up DataFrame rows by label (comp.loc[i] for i = 0, 1, 2, ...), so a composition
    DataFrame needs the index 0, 1, ..., n-1. If it has a different index, a copy with the index reset is
    returned and a message is printed; otherwise (including dicts, Series and None) the input is returned as is.
    The caller's DataFrame is never modified.
    '''
    if isinstance(comp, pd.DataFrame) and not comp.index.equals(pd.RangeIndex(len(comp))):
        print("Note: the index of the input DataFrame has been reset to 0, 1, 2, ... for these calculations. "
              "The index of the output may not match the index of the input.")
        return comp.copy().reset_index(drop=True)
    return comp

def to_float(x):
    '''
    Converts input data (scalar, list, tuple, numpy array, or pandas Series) to float type.

    Parameters:
    ----------
    x : scalar (int, float) or array-like (list, tuple, np.ndarray, pd.Series)
        The input data to be converted. Can also be None.

    Returns:
    ----------
    float or list of float or numpy.ndarray of float or None
        The input data converted to float type. Returns None if input is None.
    '''
    if x is None:
        return None
    if isinstance(x, (int, float)):
        return float(x)
    if isinstance(x, (list, tuple)):
        return [float(v) for v in x]
    if isinstance(x, pd.Series):
        # A column pulled straight out of a DataFrame (e.g. `T_C=data['Temperature']`)
        # is a very natural way to pass per-row values, but previously fell through
        # to the "leave unchanged" branch below -- every caller's own
        # `type(x) == np.ndarray` check then missed it (np.zeros(n) + a Series is
        # still a Series, not an ndarray, so the length>1 broadcast branch some
        # callers use doesn't convert it either), so the WHOLE Series got treated
        # as a single scalar value and broadcast per row instead of being indexed
        # per row. Confirmed live via equilibrate_multi: the MELTS engine was
        # silently handed a pandas Series as its pressure/temperature, every row's
        # calcEquilibriumState() failed internally, and that failure was masked by
        # equilibrate_MELTS's own bare `except:`, surfacing much later as a
        # confusing IndexError/KeyError in stich_work. .to_numpy() drops the
        # pandas index, same as how a list input is already treated positionally.
        return x.to_numpy().astype(float)
    if isinstance(x, np.ndarray):
        return x.astype(float)
    return x  # leave unchanged if unexpected type

def label_results(Result,label):
    '''
    Renames the keys of a results dictionary based on a specified input parameter 
    (e.g., pressure, H2O content) to create descriptive, sortable labels.

    Example: Renames 'Run 1' to 'P = 1000 bars' if label='P_bar'.

    Parameters:
    ----------
    Result : dict
        A dictionary where keys are generic (e.g., 'Run 0') and values are the 
        standard simulation output dictionaries (which contain an 'Input' key).
    label : str
        The input parameter to use for labeling. Common options include:
        'pressure', 'P_bar', 'CO2', 'CO2_init', 'fO2', 'fO2_offset', 'H2O', 'H2O_init'.

    Returns:
    ----------
    new_out : dict
        The result dictionary with keys replaced by descriptive, sorted strings.
        If the label is not found, a copy of the original dictionary is returned.
    '''
    Results = Result.copy()
    new_out = {}
    if  label == "CO2" or label == "CO2_init":
        for r in Results:
            new_out['CO2 = ' + str(Results[r]['Input']['comp']['CO2_Liq']) + ' wt%'] = Results[r].copy()
        new_out = dict(sorted(new_out.items(), key=lambda x: float(x[0].split('=')[1].split(' ')[1])))
    elif label == "pressure" or label == "P" or label == "P_bar":
        for r in Results:
            new_out['P = ' + str(Results[r]['Input']['P_bar']) + ' bars'] = Results[r].copy()
        new_out = dict(sorted(new_out.items(), key=lambda x: float(x[0].split('=')[1].split(' ')[1])))
    elif label == "P_start_bar":
        for r in Results:
            new_out['P_start = ' + str(Results[r]['Input']['P_start_bar']) + ' bars'] = Results[r].copy()
        new_out = dict(sorted(new_out.items(), key=lambda x: float(x[0].split('=')[1].split(' ')[1])))
    elif label == "fO2" or label == "fO2_offset":
        for r in Results:
            new_out['fO2 = ' + Results[r]['Input']['fO2_buffer'] + ' ' + str(round(Results[r]['Input']['fO2_offset'],2))] = Results[r].copy()
        new_out = dict(sorted(new_out.items(), key=lambda x: float(x[0].split('=')[1].split(' ')[2])))
    elif label == 'H2O' or label == "H2O_init":
        for r in Results:
            new_out['H2O = ' + str(Results[r]['Input']['comp']['H2O_Liq']) + ' wt%'] = Results[r].copy()
        new_out = dict(sorted(new_out.items(), key=lambda x: float(x[0].split('=')[1].split(' ')[1])))
    elif label == 'Fe3Fet' or label == "Fe3Fet_init":
        for r in Results:
            new_out['Fe3Fet = ' + str(Results[r]['Input']['comp']['Fe3Fet_Liq'])] = Results[r].copy()
        new_out = dict(sorted(new_out.items(), key=lambda x: float(x[0].split('=')[1].split(' ')[1])))
    
    if len(new_out) == 0:
        new_out = Results.copy()
    
    return new_out

def comp_check(comp_lith, Model, MELTS_filter, Fe3Fet):
    '''
    Checks and preprocesses the input bulk composition before full standardization.

    Handles string inputs (e.g., sample names) by looking them up in a global 
    Compositions dictionary (if not pyMelt), converts Series to dicts, and ensures 
    minimum required volatile/trace components are present for MELTS.

    Parameters:
    ----------
    comp_lith : str, dict, or pd.Series
        The input composition, oxide concentration in wt% or a string name corresponding to one of the saved compositions (G2, KLB-1, KG1).
    Model : str
        Thermodynamic model to be used (e.g., "MELTSv1.0.2", "Green2025").
    MELTS_filter : bool
        If True and using a MELTS model, ensures K2O, P2O5, H2O, and CO2 are 
        initialized to zero if missing.
    Fe3Fet : float, optional
        Initial Fe³⁺/Fe_total ratio override.

    Returns:
    ----------
    comp : dict or pd.DataFrame
        The preprocessed composition dictionary or DataFrame.
    '''
    if type(comp_lith) == str:
        if Model != "pyMelt":
            comp = Compositions[comp_lith]
        else:
            comp = comp_lith
    else:
        comp = comp_lith.copy()

    # if comp is entered as a pandas series, it must first be converted to a dict
    if Model != "pyMelt":
        if type(comp) == pd.core.series.Series:
            comp = comp.to_dict()

        comp = comp_fix(Model = Model, comp = comp, Fe3Fet_Liq = Fe3Fet)

    if "MELTS" in Model and MELTS_filter == True:
        if type(comp) == pd.core.frame.DataFrame:
            comp['K2O_Liq'] = np.zeros(len(comp['SiO2_Liq']))
            comp['P2O5_Liq'] = np.zeros(len(comp['SiO2_Liq']))
            comp['H2O_Liq'] = np.zeros(len(comp['SiO2_Liq']))
            comp['CO2_Liq'] = np.zeros(len(comp['SiO2_Liq']))
        else:
            comp['K2O_Liq'] = 0
            comp['P2O5_Liq'] = 0
            comp['H2O_Liq'] = 0
            comp['CO2_Liq'] = 0
    
    return comp

def comp_fix(Model=None, comp=None, Fe3Fet_Liq=None, H2O_Liq=None, CO2_Liq=None, keep_columns=False):
    '''
    Standardizes and ensures correct formatting of input compositions for thermodynamic calculations.

    This function performs several critical operations:
    1. **Fe Speciation:** Calculates FeOt and Fe3Fet columns if FeO/Fe2O3 are present.
    2. **Header Standardization:** Renames common headers (e.g., 'SiO2') to 
       standard "ideal" headers (e.g., 'SiO2_Liq') that are used in subsequent functions.
    3. **Initialization:** Initializes any missing required oxide/volatile columns to 0.0.
    4. **Redox/Volatile Overrides:** Applies optional external `Fe3Fet_Liq`, `H2O_Liq`, 
       and `CO2_Liq` overrides, handling scalar and array-like inputs.
    5. **Normalization:** Normalizes the non-volatile oxides to 100% *minus* the 
       specified volatile contents (H2O_Liq, CO2_Liq).
    6. **Type Enforcement:** Ensures all required component values are float type.

    Parameters:
    ----------
    Model : str, default "MELTSv1.0.2"
        Thermodynamic model (e.g., "MELTSvx.x.x" or "Green2025").
    comp : dict or pd.DataFrame
        Input composition, oxide values in wt%.
    Fe3Fet_Liq, H2O_Liq, CO2_Liq : float or np.ndarray, optional
        Optional overrides for redox or volatiles. If arrays are used, the output
        will be a DataFrame with the corresponding number of rows.
    keep_columns : bool, default False
        If False, returns only the standardized columns required for calculations 
        (Columns_ideal). If True, preserves all original columns.

    Returns:
    ----------
    comp : dict or pd.DataFrame
        New composition with correct headers, types, and normalization.
    '''
    if Model is None:
        Model = "MELTSv1.0.2"

    if isinstance(comp, pd.DataFrame):
        comp = comp.copy(deep=True)
    elif isinstance(comp, dict):
        comp = copy.deepcopy(comp)

    # Create a copy to avoid SettingWithCopy warnings
    Comp_start = comp.copy()

    # --- 1. PRE-CALCULATE Fe SPECIATION IF AVAILABLE ---
    if isinstance(comp, pd.DataFrame):
        # Helper to ensure existing Fe cols are float before math
        fe_cols = [c for c in ['FeO_Liq', 'Fe2O3_Liq', 'FeO', 'Fe2O3'] if c in comp.columns]
        comp[fe_cols] = comp[fe_cols].astype(float)

        if "FeO_Liq" in comp.columns and "Fe2O3_Liq" in comp.columns:
            if "FeOt_Liq" not in comp.columns:
                comp['FeOt_Liq'] = comp['FeO_Liq'] + 0.8998 * comp['Fe2O3_Liq']
            if "Fe3Fet_Liq" not in comp.columns:
                comp['Fe3Fet_Liq'] = (1 - comp['FeO_Liq'] / (comp['FeO_Liq'] + 0.8998 * comp['Fe2O3_Liq']))
        elif "FeOt_Liq" not in comp.columns and "FeO_Liq" in comp.columns and "Fe2O3_Liq" not in comp.columns:
            comp['FeOt_Liq'] = comp["FeO_Liq"]
        elif "FeOt_Liq" not in comp.columns and "FeO_Liq" not in comp.columns and "Fe2O3_Liq" in comp.columns:
            comp['FeOt_Liq'] = 0.8998*comp['Fe2O3_Liq']
        
        if "FeO" in comp.columns and "Fe2O3" in comp.columns:
            if "FeOt" not in comp.columns:
                comp['FeOt'] = comp['FeO'] + 0.8998 * comp['Fe2O3']
            if "Fe3Fet" not in comp.columns:
                comp['Fe3Fet'] = 1 - comp['FeO'] / (comp['FeO'] + 0.8998 * comp['Fe2O3'])
        elif "FeOt" not in comp.columns and "FeOt_Liq" not in comp.columns and "FeO" in comp.columns and "Fe2O3" not in comp.columns:
            comp['FeOt'] = comp["FeO"]
        elif "FeOt" not in comp.columns and "FeOt_Liq" not in comp.columns and "FeO" not in comp.columns and "Fe2O3" in comp.columns:
            comp['FeOt'] = 0.8998*comp['Fe2O3']

        Comp_start = comp.copy()
    
    elif isinstance(comp, dict):
        for k in ['FeO_Liq', 'Fe2O3_Liq', 'FeO', 'Fe2O3']:
            if k in comp: comp[k] = float(comp[k])

        if "FeO_Liq" in comp and "Fe2O3_Liq" in comp:
            if "FeOt_Liq" not in comp:
                comp['FeOt_Liq'] = comp['FeO_Liq'] + 0.8998 * comp['Fe2O3_Liq']
            if "Fe3Fet_Liq" not in comp:
                comp['Fe3Fet_Liq'] = (1 - comp['FeO_Liq'] / (comp['FeO_Liq'] + 0.8998 * comp['Fe2O3_Liq']))
        elif "FeOt_Liq" not in comp and "FeO_Liq" in comp and "Fe2O3_Liq" not in comp:
            comp['FeOt_Liq'] = comp["FeO_Liq"]
        elif "FeOt_Liq" not in comp and "FeO_Liq" not in comp and "Fe2O3_Liq" in comp:
            comp['FeOt_Liq'] = 0.8998*comp['Fe2O3_Liq']
                
        if "FeO" in comp and "Fe2O3" in comp:
            if "FeOt" not in comp:
                comp['FeOt'] = comp['FeO'] + 0.8998 * comp['Fe2O3']
            if "Fe3Fet" not in comp:
                comp['Fe3Fet'] = 1 - comp['FeO'] / (comp['FeO'] + 0.8998 * comp['Fe2O3'])
        elif "FeOt_Liq" not in comp and "FeOt" not in comp and "FeO" in comp and "Fe2O3" not in comp:
            comp['FeOt'] = comp["FeO"]
        elif "FeOt_Liq" not in comp and "FeOt" not in comp and "FeO" not in comp and "Fe2O3" in comp:
            comp['FeOt'] = 0.8998*comp['Fe2O3']
        
        Comp_start = comp.copy()

    # --- 2. DEFINE COLUMNS BASED ON MODEL ---
    if "MELTS" in Model:
        Columns_bad = ['SiO2', 'TiO2', 'Al2O3', 'Cr2O3', 'FeOt', 'MnO', 'MgO', 'CaO', 'Na2O', 'K2O', 'P2O5', 'H2O', 'CO2', 'Fe3Fet']
        Columns_ideal = ['SiO2_Liq', 'TiO2_Liq', 'Al2O3_Liq', 'Cr2O3_Liq', 'FeOt_Liq', 'MnO_Liq', 'MgO_Liq', 'CaO_Liq', 'Na2O_Liq', 'K2O_Liq', 'P2O5_Liq', 'H2O_Liq', 'CO2_Liq', 'Fe3Fet_Liq']
    else:
        Columns_bad = ['SiO2', 'TiO2', 'Al2O3', 'FeOt', 'MgO', 'CaO', 'Na2O', 'K2O', 'H2O', 'Cr2O3', 'Fe3Fet']
        Columns_ideal = ['SiO2_Liq', 'TiO2_Liq', 'Al2O3_Liq', 'FeOt_Liq', 'MgO_Liq', 'CaO_Liq', 'Na2O_Liq', 'K2O_Liq', 'Cr2O3_Liq', 'H2O_Liq', 'Fe3Fet_Liq']

    # --- 3. STANDARDIZE HEADERS AND ENFORCE FLOAT TYPE ---
    if isinstance(comp, pd.DataFrame):
        # Rename bad columns
        rename_dict = {el: el + '_Liq' for el in Comp_start.columns if el in Columns_bad}
        comp = comp.rename(columns=rename_dict)

        # Initialize missing IDEAL columns with 0.0
        for el in Columns_ideal:
            if el not in comp.columns:
                comp[el] = 0.0
        
        # Enforce float ONLY on the ideal columns (preserve strings in other columns)
        cols_to_numeric = [col for col in comp.columns if col in Columns_ideal]
        comp[cols_to_numeric] = comp[cols_to_numeric].astype(float)

    elif isinstance(comp, dict):
        # Move bad keys to good keys
        for el in list(Comp_start.keys()):
            if el in Columns_bad:
                comp[el + '_Liq'] = float(comp[el])
                del comp[el]

        # Initialize missing keys
        for el in Columns_ideal:
            if el not in comp:
                comp[el] = 0.0
        
        # Enforce float ONLY on ideal keys
        for key in comp:
            if key in Columns_ideal:
                comp[key] = float(comp[key])

    # --- 4. HANDLE Fe3Fet_Liq ---
    if Fe3Fet_Liq is not None:
        if isinstance(comp, dict):
            if not isinstance(Fe3Fet_Liq, np.ndarray):
                comp['Fe3Fet_Liq'] = float(Fe3Fet_Liq)
            else:
                Comp = pd.DataFrame([comp] * len(Fe3Fet_Liq))
                Comp['Fe3Fet_Liq'] = Fe3Fet_Liq.astype(float)
                comp = Comp.copy()
        else:
            comp['Fe3Fet_Liq'] = np.full(len(comp), Fe3Fet_Liq, dtype=float)

    # --- 5. HANDLE VOLATILES AND NORMALIZATION ---
    excluded_from_sum = ["Fe3Fet_Liq"]

    if H2O_Liq is None:
        H2O = False
    else:
        H2O = True
        excluded_from_sum = excluded_from_sum + ["H2O_Liq"]

    if CO2_Liq is None:
        CO2 = False
    else:
        CO2 = True
        excluded_from_sum = excluded_from_sum + ["CO2_Liq"]

    if H2O_Liq is None and CO2_Liq is not None:
        H2O_Liq = np.zeros(len(CO2_Liq)) if isinstance(CO2_Liq, np.ndarray) else 0.0
    elif H2O_Liq is not None and CO2_Liq is None:
        CO2_Liq = np.zeros(len(H2O_Liq)) if isinstance(H2O_Liq, np.ndarray) else 0.0
    
    if isinstance(H2O_Liq, np.ndarray) and not isinstance(CO2_Liq, np.ndarray):
        CO2_Liq = np.full(len(H2O_Liq), CO2_Liq, dtype=float)
    elif isinstance(CO2_Liq, np.ndarray) and not isinstance(H2O_Liq, np.ndarray):
        H2O_Liq = np.full(len(CO2_Liq), H2O_Liq, dtype=float)

    
    
    # Case A: No external volatiles
    if H2O_Liq is None and CO2_Liq is None:
        if isinstance(comp, dict):
            total = sum(v for k, v in comp.items() if k in Columns_ideal and k != "Fe3Fet_Liq")
            for n in comp:
                if n in Columns_ideal and n != "Fe3Fet_Liq":
                    comp[n] = (comp[n] / total) * 100.0
        else:
            oxides = [c for c in comp.columns if c in Columns_ideal and c != "Fe3Fet_Liq"]
            total = comp[oxides].sum(axis=1)
            comp.loc[:, oxides] = comp[oxides].div(total, axis=0) * 100.0

    # Case B: External volatiles provided
    else:
        volatiles = H2O_Liq + CO2_Liq

        if isinstance(comp, dict):
            if isinstance(H2O_Liq, np.ndarray) or isinstance(CO2_Liq, np.ndarray):
                length = len(H2O_Liq) if isinstance(H2O_Liq, np.ndarray) else len(CO2_Liq)
                comp = pd.DataFrame([comp] * length)
                if H2O:
                    comp['H2O_Liq'] = H2O_Liq
                if CO2:
                    comp['CO2_Liq'] = CO2_Liq
            else:
                if H2O:
                    comp['H2O_Liq'] = float(H2O_Liq)
                if CO2:
                    comp['CO2_Liq'] = float(CO2_Liq)
        else:
            if H2O:
                comp['H2O_Liq'] = H2O_Liq if isinstance(H2O_Liq, np.ndarray) else float(H2O_Liq)
            if CO2:
                comp['CO2_Liq'] = CO2_Liq if isinstance(CO2_Liq, np.ndarray) else float(CO2_Liq)

        if isinstance(comp, dict):
            total = sum(v for k, v in comp.items() if k in Columns_ideal and k not in excluded_from_sum)
            for n in comp:
                if n in Columns_ideal and n not in excluded_from_sum:
                    comp[n] = (comp[n] / total) * (100.0 - volatiles)
        else:
            oxides = [c for c in comp.columns if c in Columns_ideal and c not in excluded_from_sum]
            total = comp[oxides].sum(axis=1)
            scale = 100.0 - volatiles
            comp.loc[:, oxides] = comp[oxides].div(total, axis=0).mul(scale, axis=0)

    # --- 6. FINAL FILTERING BASED ON KEEP_COLUMNS ---
    if not keep_columns:
        if isinstance(comp, pd.DataFrame):
            # Select only columns present in Columns_ideal
            cols_to_return = [c for c in comp.columns if c in Columns_ideal]
            comp = comp[cols_to_return]
        elif isinstance(comp, dict):
            # Remove keys not in Columns_ideal
            keys_to_remove = [k for k in comp.keys() if k not in Columns_ideal]
            for k in keys_to_remove:
                del comp[k]

    return comp

def compile_results(results):
    # identify all unique keys to set up output dataframes
    unique_keys = set()
    properties = {}

    for step_data in results.values():
        for key, value in step_data.items():
            if "_keys" not in key:
                unique_keys.add(key)
            else:
                base_key = key[:-5]
                if base_key not in properties:
                    properties[base_key] = value

    unique_keys = sorted(unique_keys)

    sorted_steps = sorted(results.keys())
    n_steps = len(sorted_steps)

    index_map = {step: i for i, step in enumerate(sorted_steps)}

    # Determine each key's columns (identical logic/branching to before) and
    # preallocate one NaN-filled NUMPY array per key, rather than a
    # DataFrame -- filled below via direct array-row assignment (cheap: a
    # single memcpy-like write) instead of per-cell `.iloc[row_i] = value`
    # (expensive: pandas re-validates dtype and rebuilds internal block
    # structure on every single-row write -- confirmed via profiling to be
    # the dominant cost of this function, ~630ms/run, almost entirely
    # inside pandas' _setitem_with_indexer machinery). Each DataFrame is
    # built ONCE at the end from the completed array, so the returned
    # structure (columns, index, float64 dtype, NaN for anything never
    # filled) is identical to before.
    columns_by_key = {}
    arrays = {}

    for key in unique_keys:
        if key == "Conditions":
            columns = ['temperature', 'pressure', 'h', 's', 'v', 'mass', 'dvdp', 'logfO2']
        elif "_prop" not in key:
            columns = ['SiO2', 'TiO2', 'Al2O3', 'Fe2O3', 'Cr2O3', 'FeO',
                    'MnO', 'MgO', 'CaO', 'Na2O', 'K2O',
                    'P2O5', 'H2O', 'CO2']
        elif "_key" not in key:
            columns = properties[key]
        else:
            continue   # matches the original's implicit no-entry fallthrough

        columns_by_key[key] = columns
        arrays[key] = np.full((n_steps, len(columns)), np.nan, dtype=float)

    # fill output
    for step, step_data in results.items():

        row_i = index_map[step]

        for key, value in step_data.items():

            if key.endswith("_keys"):
                continue

            if key not in arrays:
                continue

            if len(value) == arrays[key].shape[1]:
                arrays[key][row_i, :] = value
            else:
                print(f"Size mismatch, potentially errored results on step {row_i}")

    new_results = {
        key: pd.DataFrame(arrays[key], index=range(n_steps), columns=columns_by_key[key])
        for key in unique_keys if key in arrays
    }

    return new_results

def stich(Res, multi = None, Model = None, Frac_fluid = None, Frac_solid = None, Frac_liquid = None):
    '''
    Processes, cleans, and combines the raw output from single or multiple 
    alphaMELTS/MAGEMinCalc calculations into a standardized format.

    Key operations performed by this function and its worker (`stich_work`):
    1. **Unit Conversion/Renaming:** Converts units (e.g., P_kbar to P_bar, rho to kg/m³), 
       renames property columns (e.g., `h` to `h_J`), and adds density and volume columns.
    2. **Fe Speciation:** Calculates FeOt and Fe3Fet for all phases in MELTS outputs.
    3. **Cleanup:** Removes invalid steps (e.g., where mass/h/T is 0.0).
    4. **Key Standardization:** Renames short-form phase keys (e.g., 'liq1') to 
       long-form (e.g., 'liquid1').
    5. **Suffix Application:** Adds standard suffixes (e.g., `_Liq`, `_Ol`) to the 
       composition and property columns of each phase DataFrame.
    6. **Aggregation:** Creates three new key DataFrames: 'All' (combined conditions and 
       all phase properties), 'mass_g', 'volume_cm3', and 'rho_kg/m3' (phase mass/volume/density 
       arrays, including cumulative values if requested).

    Parameters:
    ----------
    Res : dict
        Final results from the crystallisation/decompression calculations.
    multi : bool, optional
        If True, `Res` is a dictionary of dictionaries (from a multi-process run).
        If None/False, `Res` is a single calculation output dictionary.
    Model : str
        e.g., "MELTSvx.x.x" or "Green2025" (for MAGEMinCalc) to determine the correct processing logic.
    Frac_fluid : bool, optional
        If True, calculates cumulative mass for the fluid phase(s).
    Frac_solid : bool, optional
        If True, calculates cumulative mass for the solid phase(s).

    Returns:
    ----------
    Results : dict
        A copy of the input dictionary (`Res`) with standardized column names, units, 
        and the aggregated 'All', 'mass_g', 'volume_cm3', and 'rho_kg/m3' DataFrames.
    '''
    Results = Res.copy()
    if "MELTS" in Model:
        Order = ['SiO2', 'TiO2', 'Al2O3', 'Cr2O3', 'Fe2O3', 'FeO', 'FeOt', 'MnO', 'MgO', 'CaO', 'Na2O', 'K2O', 'P2O5', 'H2O', 'CO2', 'Fe3Fet']
        if multi is None:
            Results = stich_work(Results = Results, Order = Order, Model = "MELTS", Frac_fluid = Frac_fluid, Frac_solid = Frac_solid, Frac_liquid = Frac_liquid)
        else:
            for Ind in Res:
                Result = Res[Ind].copy()
                # if "Conditions" in Result.keys():
                Result = stich_work(Results = Result, Order = Order, Model = "MELTS", Frac_fluid = Frac_fluid, Frac_solid = Frac_solid, Frac_liquid = Frac_liquid)
                Results[Ind] = Result.copy()
    else:
        if Model == "Weller2024":
            Order = ['SiO2', 'TiO2', 'Al2O3', 'Cr2O3', 'FeOt', 'MgO', 'CaO', 'Na2O', 'K2O', 'Fe3Fet']
        else:
            Order = ['SiO2', 'TiO2', 'Al2O3', 'Cr2O3', 'FeOt', 'MgO', 'CaO', 'Na2O', 'K2O', 'H2O', 'Fe3Fet']

        if multi is None:
            Results = stich_work(Results = Results, Order = Order, Model = "Green2025", Frac_fluid = Frac_fluid, Frac_solid = Frac_solid, Frac_liquid = Frac_liquid)
        else:
            for Ind in Res:
                Result = Res[Ind].copy()
                Result = stich_work(Results = Result, Order = Order, Model = "Green2025", Frac_fluid = Frac_fluid, Frac_solid = Frac_solid, Frac_liquid = Frac_liquid)
                Results[Ind] = Result.copy()

    return Results

def stich_work(Results = None, Order = None, Model = "MELTS", Frac_fluid = None, Frac_solid = None, Frac_liquid = None):
    '''
    Internal worker function for `stich`. Performs the core unit conversions, 
    data cleaning, Fe speciation, and property standardization on a single 
    simulation result dictionary.

    Parameters:
    ----------
    Results : dict
        The raw output dictionary from a single MELTS/MAGEMinCalc run.
    Order : list
        List of oxide names defining the desired output column order.
    Model : str, default "MELTS"
        Thermodynamic model type ("MELTS" or "Green2025").
    Frac_fluid, Frac_solid : bool, optional
        Flags for cumulative mass calculation.

    Returns:
    ----------
    Results : dict
        The processed and cleaned result dictionary.
    '''
    if "MELTS" in Model:    
        Results['Conditions'] = Results['Conditions'].rename(columns = {'temperature':'T_C'})
        Results['Conditions'] = Results['Conditions'].rename(columns = {'pressure':'P_bar'})
    else:
        Results['Conditions'] = Results['Conditions'].rename(columns = {'P_kbar': 'P_bar'})
        Results['Conditions']['P_bar'] = Results['Conditions']['P_bar']*1000

    SN = []
    for R in Results:
        if '_prop' not in R and R != 'Conditions' and R != "sys":
            SN += [R]

    for R in SN:
        if "MELTS" in Model:
            Results[R].loc[:,'FeOt'] = Results[R].loc[:,'FeO'].fillna(0.0) + 71.844/(159.69/2)*Results[R].loc[:,'Fe2O3'].fillna(0.0)
            Results[R].loc[:,'Fe3Fet'] = (71.844/(159.69/2)*Results[R].loc[:,'Fe2O3'].fillna(0.0))/Results[R].loc[:,'FeOt'].fillna(0.0)
            try:
                Results[R][Results[R + '_prop']['mass'] == 0.0] = np.nan
            except:
                Results[R][Results[R + '_prop']['Mass'] == 0.0] = np.nan
            Results[R] = Results[R][Order]
            if R == "fluid1":
                fluid = Results[R].copy()
                El = ['SiO2', 'TiO2', 'Al2O3', 'Cr2O3', 'FeO', 'Fe2O3', 'FeOt', 'Fe3Fet',
                      'MnO','MgO', 'CaO', 'Na2O', 'K2O', 'P2O5']
                for e in El:
                    fluid = fluid.drop(columns = e)
                fluid.loc[:,'X_H2O_mol'] = (fluid.loc[:, 'H2O']/18)/(fluid.loc[:, 'H2O']/18 + fluid.loc[:, 'CO2']/44)
                fluid.loc[:,'X_CO2_mol'] = 1 - fluid.loc[:, 'X_H2O_mol']
        else:
            Results[R] = Results[R].rename(columns = {'FeO': 'FeOt'})
            Tot = Results[R].sum(axis = 1)
            for el in Results[R]:
                Results[R][el] = 100*Results[R][el]/Tot

            Results[R]['Fe3Fet'] = Results[R]['O']/(((159.69/2)/71.844)*Results[R]['FeOt'] - Results[R]['FeOt'])
            Results[R][Results[R + '_prop']['mass_g'] == 0.0] = np.nan
            Results[R] = Results[R][Order]

    if "MELTS" in Model:
        Remove = np.where(Results['Conditions']['h'] == 0.0)[0]
    else:
        Remove = np.where(Results['Conditions']['T_C'] == 0.0)[0]

    for R in Results:
        if len(Remove) > 0:
            Results[R] = Results[R].drop(labels = Remove)
            
    ### Fix units
    if "MELTS" in Model:
        Results['Conditions'] = Results['Conditions'].rename(columns=dict(zip(['h', 's', 'v', 'mass', 'logfO2', 'dvdp'],['H_J', 'S_J/K', 'V_cm^3', 'mass_g', 'log10(fO2)', 'dVdP_cm^3/bar'])))
        Results['Conditions']['rho_kg/m^3'] = 1000*Results['Conditions']['mass_g']/Results['Conditions']['V_cm^3']
        for n in SN:
            Results[n + '_prop']['rho'] = Results[n + '_prop']['rho']*1000 #convert to kg/m3
            Results[n + '_prop']['cp'] = Results[n + '_prop']['cp']/(Results[n + '_prop']['mass']/1000) #
            Results[n + '_prop'] = Results[n + '_prop'].rename(columns=dict(zip(['g','h','s','v','cp','dcpdt','dvdt','dpdt',
                                                                                 'd2vdt2','d2vdtdp','d2vdp2','rho','mass'],
                                                                                 ['G_J','H_J','S_J/K', 'V_cm^3','Cp_J/(kg.K^2)',
                                                                                 'dCpdT_J/(kg.K^2)','dVdT_cm^3/K','dPdT_bar/K',
                                                                                 'd2VdT2_cm^3/K^2', 'd2VdTdP_cm^3/(bar.K)', 'd2VdP2_cm^3/bar^2',
                                                                                 'rho_kg/m^3','mass_g'])))
                                                                                # ['g_J','h_J','s_J/K', 'v_cm3','cp_J/kg/K',
                                                                                #  'dcpdt_J/K','dvdt_cm3/K','dpdt_bar/K',
                                                                                #  'd2vdt2_cm3/K2', 'd2vdtdp_cm3/bar.K', 'd2vdp2_cm3/bar2',
                                                                                #  'rho_kg/m3','mass_g'])))
    else:
        Results['Conditions']['h_kJ/mol'] = 1000*Results['Conditions']['h_kJ/mol']*Results['Conditions']['mass_g']/Results['Conditions']['mass_per_mole_g/mol']
        Results['Conditions']['s_kJ/K'] = 1000*Results['Conditions']['s_kJ/K']*Results['Conditions']['mass_g']/Results['Conditions']['mass_per_mole_g/mol']
        Results['Conditions']['v_cm3'] = Results['Conditions']['mass_g']/(Results['Conditions']['rho_kg/m3']/1000)
        Results['Conditions'] = Results['Conditions'].rename(columns=dict(zip(['h_kJ/mol','s_kJ/K', 'v_cm3',
                                                                               'rho_kg/m3', 'cp_J/K/kg'],
                                                                              ['H_J','S_J/K','V_cm^3',
                                                                               'rho_kg/m^3', 'Cp_J/(kg.K^2)'])))

        for n in SN:
            Results[n + '_prop']['v_cm3'] = Results['Conditions']['V_cm^3']*Results[n+'_prop']['vol%']
            Results[n+'_prop']['h_kJ/mol'] = 1000*Results[n+'_prop']['h_kJ/mol']*Results[n+'_prop']['mol%']*(Results[n+'_prop']['mass_g']/(Results['Conditions']['mass_per_mole_g/mol']*Results[n+'_prop']['mass%']))
            Results[n+'_prop']['s_kJ/K'] = 1000*Results[n+'_prop']['s_kJ/K']*(Results[n+'_prop']['mass_g']/(Results['Conditions']['mass_per_mole_g/mol']*Results[n+'_prop']['mass%']))
            Results[n+'_prop'] = Results[n+'_prop'].rename(columns=dict(zip(['h_kJ/mol','s_kJ/K', 'v_cm3',
                                                                             'cp_J/kg/K', 'rho_kg/m3'],
                                                                             ['H_J', 'S_J/K', 'V_cm^3',
                                                                              'Cp_J/(kg.K^2)', 'rho_kg/m^3'])))

    for s in Results:
        if s == "Conditions":
            priority = ['T_C', 'P_bar', 'mass_g', 'H_J', 'S_J/K', 'V_cm^3', 'rho_kg/m^3', 'log10(fO2)']
            others = [c for c in Results['Conditions'].columns if c not in priority]
            Results['Conditions'] = Results['Conditions'][priority + others]
        elif s != "sys":
            if '_prop' in s:
                if "MELTS" in Model:
                    priority = ['mass_g', 'rho_kg/m^3', 'V_cm^3', 'G_J','H_J','S_J/K', 'Cp_J/(kg.K^2)',
                                'dCpdT_J/(kg.K^2)','dVdT_cm^3/K','dPdT_bar/K',
                                'd2VdT2_cm^3/K^2', 'd2VdTdP_cm^3/(bar.K)', 'd2VdP2_cm^3/bar^2']
                    others = [c for c in Results[s].columns if c not in priority]
                    Results[s] = Results[s][priority + others]
                else:
                    priority = ['mass_g', 'rho_kg/m^3','V_cm^3', 'H_J', 'S_J/K', 'Cp_J/(kg.K^2)']
                    others = [c for c in Results[s].columns if c not in priority]
                    Results[s] = Results[s][priority + others]

    Results = rename_keys_with_prefix(Results, Names_MM_replace)

    # Same clinopyroxene labels for every model: augite = clinopyroxene1, pigeonite = 2
    Results = order_clinopyroxenes(Results)

    SN = []
    for R in Results:
        if '_prop' not in R and R != 'Conditions' and R != "sys":
            SN += [R]

    Results_Mass = pd.DataFrame(data = np.zeros((len(Results['Conditions']['T_C']), len(SN))), columns = SN)
    Results_Volume = Results_Mass.copy()
    Results_rho = Results_Mass.copy()
    for n in SN:
        Results_Mass[n] = Results[n + '_prop']['mass_g'].fillna(0.0)
        Results_Volume[n] = Results[n + '_prop']['V_cm^3'].fillna(0.0)
        Results_rho[n] = Results[n + '_prop']['rho_kg/m^3'].fillna(0.0)

    if Frac_solid is True or Frac_fluid is True:
        if Frac_solid is None:
            Results_Mass['fluid1_cumsum'] = Results_Mass['fluid1'].fillna(0.0).cumsum()
        elif Frac_fluid is None:
            for n in SN:
                if n != 'liquid1' and n!= 'fluid1' and n != 'liq1' and n != 'fl1':
                    Results_Mass[n + '_cumsum'] = Results_Mass[n].fillna(0.0).cumsum()
        else:
            for n in SN:
                if n != 'liquid1' and n != 'liq1':
                    Results_Mass[n + '_cumsum'] = Results_Mass[n].fillna(0.0).cumsum()

    # if Frac_liquid:
    #     Results_Mass['liquid1_cumsum'] = Results_Mass['liquid1'].fillna(0.0).cumsum()

    Results_All = Results['Conditions'].copy()
    for R in Results:
        if R != "Conditions" and R != "sys":
            if "MELTS" in Model:
                if any(n in R for n in Names):
                    for n in Names:
                        if n in R:
                            Results[R] = Results[R].add_suffix(Names[n])                
                else:
                    if '_prop' in R:
                        Results[R] = Results[R].add_suffix('_' + R[:-5])
                    else:
                        Results[R] = Results[R].add_suffix('_' + R)
            else:
                if any(n in R for n in Names_MM):
                    for n in Names_MM:
                        if n in R:
                            Results[R] = Results[R].add_suffix(Names_MM[n])         
                elif any(n in R for n in Names):
                    for n in Names:
                        if n in R:
                            Results[R] = Results[R].add_suffix(Names[n])
                else:       
                    if '_prop' in R:
                        Results[R] = Results[R].add_suffix('_' + R[:-5])
                    else:
                        Results[R] = Results[R].add_suffix('_' + R)

            if  R != "fluid1":
                Results_All = pd.concat([Results_All, Results[R]], axis = 1)

    Results['All'] = Results_All
    # print(Results['All'].columns[Results['All'].columns.str.contains('mass_g_')])
    def combine_headers(row):
        return ','.join([col[7:] for col in Results['All'].loc[:, Results['All'].columns.str.contains('mass_g_')].columns if row[col] > 0.0 and not pd.isna(row[col])])

    Results['PhaseList'] = Results['All'].apply(combine_headers, axis=1)

    Results['mass_g'] = Results_Mass.fillna(0.0)
    Results['volume_cm3'] = Results_Volume.fillna(0.0)
    Results['rho_kg/m3'] = Results_rho.fillna(0.0)

    if "MELTS" in Model:
        if Frac_solid or Frac_fluid:
            if Frac_solid is None:
                residual_mass = calculate_retained_masses(Results, residual = ['liquid', 'solid'])[0]
                Results['residual_mass_g'] = residual_mass.copy()
                residual_mass = residual_mass.add_suffix('_cumsum')
                residual_mass = residual_mass.loc[:,residual_mass.columns.str.contains("fluid")]
            elif Frac_fluid is None:
                residual_mass = calculate_retained_masses(Results, residual = ['liquid', 'fluid'])[0]
                Results['residual_mass_g'] = residual_mass.copy()
                residual_mass = residual_mass.add_suffix('_cumsum')
                residual_mass = residual_mass.loc[:,~residual_mass.columns.str.contains("liquid|fluid")]
            else:
                residual_mass = calculate_retained_masses(Results, residual = ['liquid'])[0]
                Results['residual_mass_g'] = residual_mass.copy()
                residual_mass = residual_mass.add_suffix('_cumsum')
                residual_mass = residual_mass.loc[:,~residual_mass.columns.str.contains("liquid")]
            
            zero_row = pd.DataFrame(0, index=[0], columns=residual_mass.columns)
            residual_mass = pd.concat([zero_row, residual_mass], ignore_index = True)
            Results['mass_g'][residual_mass.columns] = Results['mass_g'][residual_mass.columns] - residual_mass.cumsum()

        if Frac_liquid:
            Results['mass_g']['liquid1_cumsum'] = Results['mass_g']['liquid1'].cumsum()
            residual_mass = calculate_retained_masses(Results, residual = ['solid', 'fluid'])[0]
            Results['residual_mass_g'] = residual_mass.copy()
            residual_mass = residual_mass.add_suffix('_cumsum')
            residual_mass = residual_mass.loc[:,residual_mass.columns.str.contains("liquid")]

            zero_row = pd.DataFrame(0, index=[0], columns=residual_mass.columns)
            residual_mass = pd.concat([zero_row, residual_mass], ignore_index = True)
            Results['mass_g'][residual_mass.columns] = Results['mass_g'][residual_mass.columns] - residual_mass.cumsum()



        if 'fluid1' in Results.keys():
            if "MELTS" in Model:
                Results['fluid1'] = fluid.add_suffix('_Fl')

            Results['All'] = pd.concat([Results['All'], Results['fluid1']], axis = 1)

    if Results['mass_g'].sum(axis = 1).iloc[-1] == 0.0:
        for R in Results:
            Results[R].drop(Results[R].tail(1).index,inplace=True)

    return Results

def standardize_mineral_labels(output_dict):
    # Phase list definitions
    # Note: Using tuples for the abbreviations matrix for Pythonic structure
    dict_ss = {
        "sp": ("spinel", [("sp", "spinel"), ("mt", "magnetite")]),
        "spl": ("spinel", [("spl", "spinel"), ("cm", "chromite"), ("usp", "uvospinel"), ("mgt", "magnetite")]),
        "mu": ("muscovite", [("pat", "paragonite"), ("mu", "muscovite")]),
        "amp": ("amphibole", [("gl", "glaucophane"), ("act", "actinolite"), ("cumm", "cummingtonite"), ("tr", "tremolite"), ("amp", "amphibole")]),
        "ilm": ("ilmenite", [("hem", "hematite"), ("ilm", "ilmenite")]),
        "ilmm": ("ilmenite", [("hemm", "hematite"), ("ilmm", "ilmenite")]),
        "nph": ("nepheline", [("K-nph", "K-rich nepheline"), ("nph", "nepheline")]),
        "cpx": ("clinopyroxene", [("pig", "pigeonite"), ("Na-cpx", "Na-rich clinopyroxene"), ("cpx", "clinopyroxene")]),
        "dio": ("diopside", [("dio", "diopside"), ("omph", "omphacite"), ("jd", "jadeite")]),
        "occm": ("carbonate", [("sid", "siderite"), ("ank", "ankerite"), ("mag", "magnesite"), ("cc", "calcite")]),
        "oamp": ("orthoamhibole", [("anth", "anthophyllite"), ("ged", "gedrite")])
    }

    # 1. Define the Group Merges
    group_merges = {
        "sp": "spl",
        "spl": "spl",
        "cpx": "cpx",
        "dio": "cpx",
        "ilm": "ilm",
        "ilmm": "ilm",
        "amp": "amp",
        "oamp": "amp"
    }

    # 2. Build a Reverse Lookup Map
    reverse_lookup = {}
    for group_key, (name, abbr_list) in dict_ss.items():
        target_label = group_merges.get(group_key, group_key)
        for abbr, full_name in abbr_list:
            reverse_lookup[abbr] = target_label

    # 3. Process the output_dict keys
    new_dict = {}
    rename_map = {}
    group_counters = {}

    # Identify unique base keys (e.g., "pl1", "mgt1")
    all_keys = output_dict.keys()
    base_instances = sorted(list(set(
        k.replace("_prop", "") for k in all_keys 
        if k not in ["sys", "Conditions"] and "_prop" in k or not k.endswith("_prop")
    )))

    # Narrow down to specific phase instances
    for orig_instance in base_instances:
        if orig_instance in ["sys", "Conditions"]:
            continue
            
        # Extract prefix (letters) and suffix (numbers)
        match = re.match(r"([a-zA-Z\-]+)([0-9]*)", orig_instance)
        if match:
            prefix, suffix = match.groups()
            
            if prefix in reverse_lookup:
                target_group = reverse_lookup[prefix]
                
                # Increment counter
                group_counters[target_group] = group_counters.get(target_group, 0) + 1
                new_instance = f"{target_group}{group_counters[target_group]}"
                rename_map[orig_instance] = new_instance
            else:
                rename_map[orig_instance] = orig_instance

    # 4. Construct the final dictionary
    for old_key, value in output_dict.items():
        if old_key in ["sys", "Conditions"]:
            new_dict[old_key] = value
            continue

        is_prop = "_prop" in old_key
        base = old_key.replace("_prop", "")
        
        if base in rename_map:
            new_key = f"{rename_map[base]}_prop" if is_prop else rename_map[base]
            new_dict[new_key] = value
        else:
            new_dict[old_key] = value

    return new_dict