import numpy as np
import pandas as pd
from petthermotools.GenFuncs import *
from petthermotools.Plotting import *
from petthermotools.Path import *
from petthermotools.MELTS import *
from petthermotools.MELTS import _MODEL_CODES
from petthermotools.core_config import MAX_WORKERS, resolve_cores
from petthermotools.Liq import equilibrate_multi_v2, _MAGEMin_bulk_rows, _equilibrate_MAGEMin_raw
from petthermotools.mp_utils import run_tasks, TaskStatus
import itertools
import platform
import multiprocessing
from multiprocessing import Queue
from multiprocessing import Process
from tqdm.auto import tqdm, trange
import random
import time
import psutil




def make_grid_variables_from_phase_diagram(Results = None, x_col = "T_C", y_col = "P_bar"):
    """
    Grid all variables in a phaseDiagram_calc-style dataframe
    onto the same X–Y mesh.

    Parameters
    ----------
    df : pandas.DataFrame
        Output from ptt.phaseDiagram_calc
    x_col, y_col : str
        Grid axes (most likely T–P or P–T)

    Returns
    -------
    X, Y : np.ndarray
        Meshgrid arrays, shape (number of y values, number of x values).
    Z_dict : dict
        Dictionary of gridded variables for ALL other columns, each the same shape as X, with
        Z_dict[col][j, i] the value at (x_vals[i], y_vals[j]).

    Each row is placed by its own x and y values, so the rows can be in any order (nGibbs
    returns them ordered by pressure, MELTS by temperature) and the grid need not be square.
    Grid points with no result (failed points, or the extra points phaseDiagram_refine adds)
    are NaN (None for text columns). If two rows share an (x, y) point, the later one is used.
    """
    if Results is None:
        print('Please provide results from the ptt.phaseDiagram_calc function.')

    df = Results.copy()
    # Unique grid axes
    x_vals = np.unique(df[x_col])
    y_vals = np.unique(df[y_col])

    X, Y = np.meshgrid(x_vals, y_vals)
    shape = X.shape

    # Row and column of each result in the grid
    i_x = np.searchsorted(x_vals, df[x_col].values)
    j_y = np.searchsorted(y_vals, df[y_col].values)

    # All columns except the grid axes
    z_cols = [c for c in df.columns if c not in (x_col, y_col)]

    Z_dict = {}
    for col in z_cols:
        values = df[col].values
        if pd.api.types.is_numeric_dtype(values) and not pd.api.types.is_bool_dtype(values):
            Z = np.full(shape, np.nan)
        else:
            Z = np.full(shape, None, dtype=object)
        Z[j_y, i_x] = values
        Z_dict[col] = Z

    return X, Y, Z_dict


def phaseDiagram_calc_v1(cores = None, Model = None, bulk = None, T_C = None, P_bar = None,
                      T_min_C = None, T_max_C = None, T_num = None,
                      P_min_bar = None, P_max_bar = None, P_num = None,
                      Fe3Fet_Liq = None, H2O_Liq = None, CO2_Liq = None,
                      Fe3Fet_init = None, H2O_init = None, CO2_init = None,
                      fO2_buffer = None, fO2_offset = None, i_max = 15, grid = True, refine = None,
                      Suppress = ['rutile', 'tridymite'], quiet_engine = True):
    """
    The original phaseDiagram_calc (up to v1.3.10), kept for comparison and for one release.
    For MELTS models phaseDiagram_calc now uses isobar chains (faster, no failed points in the
    2026-12 tests), and for MAGEMin models it uses MAGEMinCalc.equilibrate (2026-12); for nGibbs
    models phaseDiagram_calc still calls this function.

    Calculates a Phase Diagram (P-T grid) for a given bulk composition using MELTS or MAGEMinCalc
    via parallel processing.

    The function handles setting up the T-P grid, distributing calculations across multiple 
    cores, and iteratively re-attempting failed points up to a maximum number of attempts (`i_max`).

    Parameters:
    -----------
    cores : int, optional
        The number of CPU cores for parallel processing. Defaults to all available cores.
    Model : str, optional, default "MELTSv1.0.2"
        The name of the thermodynamic model to use (e.g., "MELTSv1.0.2", "pMELTS", "Green2025").
    bulk : dict or pandas.Series
        The bulk composition of the system (wt% oxides).
    T_C, P_bar : array-like, optional
        Explicit arrays of temperature (°C) and pressure (bar) values. If provided, they 
        override the min/max/num parameters.
    T_min_C, T_max_C, T_num : float, float, int, optional
        Minimum, maximum, and number of temperature points for the grid creation.
    P_min_bar, P_max_bar, P_num : float, float, int, optional
        Minimum, maximum, and number of pressure points for the grid creation.
    Fe3Fet_init, H2O_init, CO2_init : float, optional
        Initial $\text{Fe}^{3+}/\\Sigma\text{Fe}$ ratio, $\text{H}_2\text{O}$ (wt%), and $\text{CO}_2$ (wt%) 
        content used to initialize the bulk system. These replace the deprecated `_Liq` arguments.
    Fe3Fet_Liq, H2O_Liq, CO2_Liq : float, optional
        **DEPRECATED**. Use `Fe3Fet_init`, `H2O_init`, `CO2_init` instead.
    fO2_buffer : str, optional
        Oxygen buffer to constrain redox state (e.g., "FMQ", "NNO").
    fO2_offset : float, optional
        Offset to apply to the $\text{f}\text{O}_2$ buffer value (log units).
    i_max : int, optional, default 15
        The maximum number of times the parallel loop will re-attempt to calculate missing P-T points.
    grid : bool, optional, default True
        If True, a full 2D T-P meshgrid is created. If False, T\\_C and P\\_bar must be 1D arrays of the same length.
    refine : int, optional
        The number of times to run `phaseDiagram_refine` after the initial calculation to improve
        phase boundary resolution.
    quiet_engine : bool, default True
        If True, redirects the MELTS engine's stdout/stderr to the null device for the duration of
        each calculation, which can give a significant speed-up by avoiding large volumes of text
        being written to the console/notebook. Set to False to inspect the raw engine output for
        debugging purposes.

    Returns:
    --------
    pandas.DataFrame
        A DataFrame containing the results for all successfully calculated P-T points, 
        including phase fractions, compositions, and thermodynamic properties.
    """

    ## make sure everything is a float
    T_C        = to_float(T_C)
    T_min_C   = to_float(T_min_C)
    T_max_C  = to_float(T_max_C)
    T_num   = to_float(T_num)

    P_bar      = to_float(P_bar)
    P_min_bar = to_float(P_min_bar)
    P_max_bar= to_float(P_max_bar)
    P_num  = to_float(P_num)

    Fe3Fet_init= to_float(Fe3Fet_init)
    Fe3Fet_Liq = to_float(Fe3Fet_Liq)
    H2O_init   = to_float(H2O_init)
    H2O_Liq    = to_float(H2O_Liq)
    CO2_init   = to_float(CO2_init)
    CO2_Liq    = to_float(CO2_Liq)
    fO2_offset = to_float(fO2_offset)

    T_C        = check_array(T_C)
    T_min_C   = check_array(T_min_C)
    T_max_C  = check_array(T_max_C)
    T_num   = check_array(T_num)

    P_bar      = check_array(P_bar)
    P_min_bar = check_array(P_min_bar)
    P_max_bar= check_array(P_max_bar)
    P_num  = check_array(P_num)

    Fe3Fet_init= check_array(Fe3Fet_init)
    Fe3Fet_Liq = check_array(Fe3Fet_Liq)
    H2O_init   = check_array(H2O_init)
    H2O_Liq    = check_array(H2O_Liq)
    CO2_init   = check_array(CO2_init)
    CO2_Liq    = check_array(CO2_Liq)
    fO2_offset = check_array(fO2_offset)

    if H2O_Liq is not None:
        print('Warning - the kwarg "H2O_Liq" will be removed from v1.0.0 onwards. Please use "H2O_init" instead.')
        if H2O_init is None:
            H2O_init = H2O_Liq

    if CO2_Liq is not None:
        print('Warning - the kwarg "CO2_Liq" will be removed from v1.0.0 onwards. Please use "CO2_init" instead.')
        if CO2_init is None:
            CO2_init = CO2_Liq

    if Fe3Fet_Liq is not None:
        print('Warning - the kwarg "Fe3Fet_Liq" will be removed from v1.0.0 onwards. Please use "Fe3Fet_init" instead.')
        if Fe3Fet_init is None:
            Fe3Fet_init = Fe3Fet_Liq

    comp = bulk.copy()

    
    ############## nGibbs branch ################## -> Future dev in sparsifying output for large grids to look more like ptt outputs?
    if Model.startswith('n'):
        try:
            from petthermotools.nGibbs_bridge import _nGibbs_models, build_PT_vectors, nGibbsAPI, grid_sample
        except: 
            pass # Installation hint in module __init__.py
    _ng_base = Model[:-6] if Model.endswith('NoProp') else Model
    if Model.startswith('n') and _ng_base in _nGibbs_models:
        try: # Try to follow user directions, otherwise fallback to generous defaults          
            P_vec, T_vec, is_grid = build_PT_vectors(T_C = T_C, P_bar = P_bar, 
                        T_min_C = T_min_C, T_max_C = T_max_C, T_num = T_num, 
                        P_min_bar = P_min_bar, P_max_bar = P_max_bar, P_num = P_num)           
               
            T_min_C = T_vec.min()
            T_max_C = T_vec.max()
            P_min_bar = P_vec.min()
            P_max_bar = P_vec.max()
            T_num = len(T_vec) if len(T_vec) > 100 else 100
            P_num = len(P_vec) if len(P_vec) > 100 else 100
            requested = (len(T_vec), len(P_vec))

        except:
            requested = (T_num, P_num)
            if T_min_C is None: # Set reasonable defaults if no T or P vals are provided.
                T_min_C = 1000 if 'pMELTS' in Model else 800
            if T_max_C is None:
                T_max_C = 1800 if 'pMELTS' in Model else 1500
            if T_num is None or T_num < 100:
                T_num = 100
            if P_min_bar is None:
                P_min_bar = 10000 if 'pMELTS' in Model else 1
            if P_max_bar is None:
                P_max_bar = 30000 if 'pMELTS' in Model else 10000
            if P_num is None or P_num < 100:
                P_num = 100

        if any(n is not None and int(n) < 100 for n in requested):
            req_T, req_P = ("default" if n is None else int(n) for n in requested)
            print(f"phaseDiagram_calc: nGibbs models use a grid of at least 100 x 100 points; "
                  f"the {req_T} T x {req_P} P grid requested has been increased to {int(T_num)} x {int(P_num)}, "
                  f"evenly spaced from {T_min_C:g} to {T_max_C:g} C and {P_min_bar:g} to {P_max_bar:g} bar.")

        # Express a grid as a PT path to keep output table as singular unit 
        Path_Table = grid_sample([[P_min_bar, P_max_bar, P_num], [T_min_C, T_max_C, T_num]])
        
        return nGibbsAPI(Model = _ng_base+"NoProp", comp = comp, T_path_C = Path_Table[:,1], P_path_bar = Path_Table[:,0],
                      Fe3Fet_Liq = Fe3Fet_Liq, H2O_Liq = H2O_Liq, CO2_Liq = CO2_Liq, # Here these overrides are guarunteed to be floats or None
                      Fe3Fet_init = Fe3Fet_init, H2O_init = H2O_init, CO2_init = CO2_init, # Here these overrides are guarunteed to be floats or None
                      fO2_buffer = fO2_buffer, fO2_offset = fO2_offset, Suppress = Suppress)['All']

    #####################

    if fO2_buffer is not None:
        if fO2_buffer != "NNO":
            if fO2_buffer != "FMQ":
                if fO2_buffer != "IW":
                    raise Warning("fO2 buffer specified is not an allowed input. This argument can only be 'FMQ' or 'NNO' \n if you want to offset from these buffers use the 'fO2_offset' argument.")

    if "MELTS" not in Model:
        if fO2_buffer == "FMQ":
            fO2_buffer = "qfm"
        if fO2_buffer == "NNO":
            fO2_buffer = "nno"

    cores = resolve_cores(cores)

    if Model is None:
        Model = "MELTSv1.0.2"

    if "MELTS" not in Model:
        cores = memory_limit(cores = cores)

    # if comp is entered as a pandas series, it must first be converted to a dict
    if type(comp) == pd.core.series.Series:
        comp = comp.to_dict()

    # ensure the bulk composition has the correct headers etc.
    comp = comp_fix(Model = Model, comp = comp, Fe3Fet_Liq = Fe3Fet_init, H2O_Liq = H2O_init, CO2_Liq=CO2_init)

    if type(comp) == dict:
        if comp['Fe3Fet_Liq'] == 0.0 and "MELTS" in Model and fO2_buffer is None:
            raise Warning("MELTS often fails to produce any results when no ferric Fe is included in the starting composition and an fO2 buffer is not set.")

    if T_min_C is not None:
        T_C = np.linspace(T_min_C, T_max_C, int(T_num))     # to_float made T_num a float

    if P_min_bar is not None:
        P_bar = np.linspace(P_min_bar, P_max_bar, int(P_num))

    if grid is True:
        P, T = np.meshgrid(P_bar, T_C)
    else:
        P, T = P_bar, T_C

    T_flat = np.round(T.T.flatten(),2)
    P_flat = np.round(P.T.flatten(),2)

    T_flat = np.flip(T_flat)
    P_flat = np.flip(P_flat)

    if "MELTS" not in Model:
        flat = np.array([T_flat, P_flat]).T
        # flat = np.array([T_flat, P_flat]).T
        # T_flat = flat[0]
        # P_flat = flat[1]
        from juliacall import Main as jl 
        julia_Suppress = None                
        if Suppress == ['rutile', 'tridymite']:
            Suppress = None
            julia_Suppress = None

        if Suppress is not None:
            jl.Suppress = Suppress
            jl.seval("Suppress = Vector{String}(Suppress)")
            julia_Suppress = jl.Suppress
        
        args = {
            "Model": Model,
            "comp": jl.seval("Dict")(comp),
            "cores": cores,

            "T_C": T_flat,

            "P_bar": P_flat,

            "fO2_buffer": fO2_buffer,
            "fO2_offset": fO2_offset,
            "suppress": julia_Suppress}
        args = jl.seval("Dict")(args)
        Results = jl.MAGEMinCalc.phaseDiagram_calc(args)

        new_results = {}
        for key in Results.keys():
            new_results[key] = merge_sequential_phases(Results[key])

        Results = stich(new_results, multi = True, Model = Model)

        c = 0
        for i in Results.keys():
            if len(Results[i]['All']['T_C']) > 1:
                if c == 0:
                    Combined = Results[i]['All'].copy()
                    c = 1
                else:
                    Combined = pd.concat([Combined, Results[i]['All']], axis = 0, ignore_index = True)

                Combined['T_C'] = np.round(Combined['T_C'], 2)
                Combined['P_bar'] = np.round(Combined['P_bar'], 2)
                Combined = Combined.sort_values(['T_C', 'P_bar'])
                Combined = Combined.reset_index(drop = True)
                if "MELTS" in Model:
                    Combined = Combined.dropna(subset = ['H_J'])

        Res_flat = np.array([Combined['T_C'], Combined['P_bar']]).T
        new_flat = flat[np.where((flat[:, None] == Res_flat).all(-1).any(-1) == False)]

        if len(new_flat.T[0]) > 1:
            T_flat = new_flat.T[0][:]
            P_flat = new_flat.T[1][:]
            if (j % 2) != 0:
                T_flat = np.flip(T_flat)
                P_flat = np.flip(P_flat)

            A = len(P_flat)//cores + 1
        
        # return Results
    else:
        flat = np.array([T_flat, P_flat]).T

        A = len(P_flat)//cores + 1

        c = 0
        j = 0

        while len(T_flat)>1:
            if j > i_max:
                break

            # Initialize an empty list to store subarrays
            subarrays_T = []
            subarrays_P = []

            # Loop through the indices and create subarrays
            for i in range(cores):
                subarray_T = T_flat[i::cores]
                subarrays_T.append(subarray_T)
                
                subarray_P = P_flat[i::cores]
                subarrays_P.append(subarray_P)

            print('Attempt ' + str(j))

            qs = []
            ps = []
            j = j + 1

            for i in range(cores):
                if "MELTS" in Model:
                    T_path_C = T_flat[i*A:(i+1)*A]
                    P_path_bar = P_flat[i*A:(i+1)*A]
                else:
                    T_path_C = np.array(subarrays_T[i])
                    P_path_bar = np.array(subarrays_P[i])


                if "MELTS" in Model:
                    if len(T_path_C) > 150:
                        T_path_C = T_path_C[:99]
                        P_path_bar = P_path_bar[:99]
                else:
                    if len(T_path_C) > 500:
                        T_path_C = T_path_C[:499]
                        P_path_bar = P_path_bar[:499]

                if "MELTS" in Model:
                    if j % 3 == 0 and len(T_path_C) > 0:
                        ed = (5*np.random.random())
                        # ed can land arbitrarily close to 0 (np.random.random() can even
                        # return exactly 0.0), which used to make len(...)/ed blow past the
                        # array length (or divide by zero outright) and leave an empty slice.
                        # Clamp the cut point into [0, len-1] so at least one point survives.
                        cut = round(len(T_path_C)/ed) if ed > 0 else 0
                        cut = min(cut, len(T_path_C)-1)
                        T_path_C = T_path_C[cut:]
                        P_path_bar = P_path_bar[cut:]

                if j % 2 > 0:
                    T_path_C = np.flip(T_path_C)
                    P_path_bar = np.flip(P_path_bar)

                # Once the number of still-missing points drops below `cores` (common in
                # later retry rounds as the grid fills in), the fixed-size i*A:(i+1)*A share
                # below leaves nothing for the higher-index workers -- T_path_C/P_path_bar end
                # up empty, and path_MELTS's `T[0]` then raises IndexError. Skip spawning a
                # worker with no points instead of crashing; the next round still has the full
                # set of not-yet-calculated points to retry (nothing here is deleted from
                # `flat`), so no points are silently dropped.
                if len(T_path_C) == 0:
                    continue

                q = Queue()
                p = Process(target = path, args = (q,i), kwargs = {'Model': Model, 'comp': comp,
                                                                'T_path_C': T_path_C,
                                                                'P_path_bar': P_path_bar,
                                                                'fO2_buffer': fO2_buffer,
                                                                'fO2_offset': fO2_offset,
                                                                'Suppress': Suppress,
                                                                'find_liquidus': False,
                                                                'quiet_engine': quiet_engine})

                ps.append([p,q, i])
                p.start()

            if "MELTS" in Model:
                TIMEOUT = 240
            else:
                TIMEOUT = 1200

            start = time.time()
            first = True
            if "MELTS" not in Model:
                for p, q, idx in ps:
                    if time.time() - start < TIMEOUT - 10:
                        try:
                            ret = q.get(timeout = TIMEOUT - (time.time()-start) + 10)
                        except:
                            ret = []
                    else:
                        if first == True:
                            print('Timeout Reached. Calculation will continue in a new process.')
                            first = False
                        try:
                            ret = q.get(timeout = 30)
                        except:
                            ret = []

                    qs.append(ret)

                TIMEOUT = 5
                start = time.time()
                for p, q, idx in ps:
                    if p.is_alive():
                        while time.time() - start <= TIMEOUT:
                            if not p.is_alive():
                                p.join()
                                p.terminate()
                                break
                            time.sleep(.1)
                        else:
                            p.terminate()
                            p.join(5)
                    else:
                        p.join()
                        p.terminate()

                for p, q, idx in ps:
                    p.kill()

                Results = {}
                for i in range(len(qs)):
                    if len(qs[i]) > 0:
                        Res, index = qs[i]
                        Results['index = ' + str(index)] = Res

                new_results = {}
                for key in Results.keys():
                    new_results[key] = merge_sequential_phases(Results[key])

                Results = stich(new_results, multi = True, Model = Model)
            else:
                Results = {}
                for p, q, idx in ps:
                    results = {}
                    # drain queue while waiting for calculation to finish
                    while True:
                        try:
                            item = q.get(timeout=0.1)

                            run_index, step_i, data = item
                            results[step_i] = data

                        except Empty:
                            time.sleep(0.001)
                            pass

                        # Timeout condition
                        if time.time() - start > TIMEOUT:
                            print("Timeout — terminating process")
                            p.terminate()
                            break

                    # If process finished and queue empty → break
                        if not p.is_alive():
                            try:
                                # Drain remaining items
                                while True:
                                    item = q.get_nowait()
                                    run_index, step_i, data = item
                                    results[step_i] = data
                            except Empty:
                                time.sleep(0.001)
                                pass
                            break
                    Results[f"Run {idx}"] = results
                
                new_results = {}
                for key in Results.keys():
                    if len(Results[key])>0:
                        new_results[key] = compile_results(Results[key])

                Results = stich(new_results, multi=True, Model = Model)

            for i in Results.keys():
                if len(Results[i]['All']['T_C']) > 1:
                    if c == 0:
                        Combined = Results[i]['All'].copy()
                        c = 1
                    else:
                        Combined = pd.concat([Combined, Results[i]['All']], axis = 0, ignore_index = True)

                    Combined['T_C'] = np.round(Combined['T_C'], 2)
                    Combined['P_bar'] = np.round(Combined['P_bar'], 2)
                    Combined = Combined.sort_values(['T_C', 'P_bar'])
                    Combined = Combined.reset_index(drop = True)
                    if "MELTS" in Model:
                        Combined = Combined.dropna(subset = ['H_J'])

            Res_flat = np.array([Combined['T_C'], Combined['P_bar']]).T
            new_flat = flat[np.where((flat[:, None] == Res_flat).all(-1).any(-1) == False)]

            if len(new_flat.T[0]) > 1:
                T_flat = new_flat.T[0][:]
                P_flat = new_flat.T[1][:]
                if (j % 2) != 0:
                    T_flat = np.flip(T_flat)
                    P_flat = np.flip(P_flat)

                A = len(P_flat)//cores + 1
            else:
                break

    flat = np.round(np.array([T.flatten(), P.flatten()]).T,2)
    Res_flat = np.round(np.array([Combined['T_C'].values, Combined['P_bar'].values]).T,2)
    new_flat = flat[np.where((flat[:, None] == Res_flat).all(-1).any(-1) == False)]

    if np.shape(new_flat)[0] > 0.0:
        A = np.zeros((np.shape(new_flat)[0], np.shape(Combined.values)[1]))
        A[:,:2] = new_flat

        B = Combined.values

        C = np.concatenate((A, B))

        Combined = pd.DataFrame(columns = list(Combined.keys()), data = C)

    Combined['T_C'] = np.round(Combined['T_C'], 2)
    Combined['P_bar'] = np.round(Combined['P_bar'], 2)
    Combined = Combined.sort_values(['T_C', 'P_bar'])
    Combined = Combined.reset_index(drop = True)
    Combined = Combined.dropna(subset = ['T_C'])
    # Combined = Combined.drop(columns = 'Phase List')

    if refine is not None:
        for i in range(refine):
            Combined = phaseDiagram_refine_v1(Data = Combined, Model = Model, bulk = bulk, Fe3Fet_Liq=Fe3Fet_init, cores = cores,
                                        H2O_Liq=H2O_init, CO2_Liq=CO2_init, fO2_buffer=fO2_buffer, fO2_offset=fO2_offset, i_max = i_max,
                                        quiet_engine = quiet_engine)

    return Combined


# The worker side lives in _melts_worker.py so that a worker process does not import this module
# (matplotlib, scipy and the path code); imported here under the names used below and in the tests.
from petthermotools._melts_worker import (_PHASE_DIAGRAM_DEFAULT_SUPPRESS, _apply_suppress_to_node,
                                          _isobar_chain_task)


def _max_step_up(T_flat):
    """The largest step up in T a chain takes from a melt-free point without a new process: one
    step of the T grid (the smallest spacing of the T values), or 0 for a single temperature."""
    T_unique = np.unique(np.round(np.asarray(T_flat, dtype=float), 6))
    return float(np.min(np.diff(T_unique))) * 1.001 if len(T_unique) > 1 else 0.0


def _isobar_segments(T_flat, P_flat, fO2_offsets, n_chains=None):
    """Split the points into chains of adjacent isobars.

    n_chains=None gives one chain per pressure; otherwise the pressures (ascending) are split into
    `n_chains` contiguous blocks of near-equal size (np.array_split). The first isobar of a chain
    runs from its hottest point down; each later one starts from whichever of its ends is nearer
    in T to where the previous isobar finished (hottest end on a tie). On a regular grid that is a
    serpentine -- hot->cold, cold->hot, ... -- so every step is one grid step in T or P and a
    chain never jumps from cold to hot (see _isobar_chain_task).

    Chosen 2026-12-12 over (a) a new process before every step up of more than one grid step,
    melt or not, and (b) the same rule as here with each isobar's direction chosen to need the
    fewest new processes: on five bulks plus a 25x25 KLB-1 grid, each with two refine passes, (a)
    was 2-3x slower and (b) left more refined points with a higher G than a fresh engine finds
    (hydrous rhyolite 31 vs 5). Returns [(segment_id, ((row, T_C, P_bar, fO2_offset), ...)), ...]."""
    pressures = np.unique(P_flat)
    blocks = ([[P] for P in pressures] if n_chains is None
              else [b for b in np.array_split(pressures, min(int(n_chains), len(pressures))) if len(b)])
    segments = []
    for block in blocks:
        points = []
        for P in block:
            rows = np.flatnonzero(P_flat == P)
            rows = rows[np.argsort(-T_flat[rows], kind="stable")]          # hot -> cold
            if points and abs(T_flat[rows[-1]] - points[-1][1]) < abs(T_flat[rows[0]] - points[-1][1]):
                rows = rows[::-1]                                          # cold -> hot
            points.extend((int(r), float(T_flat[r]), float(P), fO2_offsets[r]) for r in rows)
        seg_id = f"P={block[0]:g}" if len(block) == 1 else f"P={block[0]:g}-{block[-1]:g}"
        segments.append((seg_id, tuple(points)))
    return segments


def _run_isobar_chains(segments, *, cores, timeout, task_kwargs, on_result):
    """Run every chain; `on_result(row, Results)` is called for each solved point.

    A point that fails, stalls (Liq._check_not_stalled) or hangs for `timeout` s is skipped, and
    the rest of its chain is solved in a new process. A chain that stops early (a big step up in
    T from a melt-free point, see _isobar_chain_task) continues in a new process from the point
    where it stopped. Either way the rest is queued as soon as the chain ends, not after the other
    chains finish. Every attempt solves or skips at least one point, so this always ends.
    Returns the skipped rows."""
    done, skipped = set(), []
    restarts = itertools.count(1)

    def _capture(item):
        Results, row = item
        done.add(row)
        on_result(row, Results)

    def _rest_of_chain(res):
        seg_id, points = res.index
        todo = [p for p in points if p[0] not in done]
        if todo and res.status is not TaskStatus.OK:
            skipped.append(todo[0][0])                 # the point in flight when it failed
            todo = todo[1:]
        return [(f"{seg_id.split('#')[0]}#{next(restarts)}", tuple(todo))] if todo else []

    longest = max(len(points) for _sid, points in segments)
    run_tasks(_isobar_chain_task, segments, task_kwargs=task_kwargs, cores=cores,
              timeout=timeout * longest + 60.0, stall_timeout=timeout, max_retries=0,
              max_tasks_per_worker=1, on_progress=_capture, on_finalised=_rest_of_chain)
    return skipped


def _results_to_table(collected, n, Model):
    """{row: equilibrate_MELTS Results} -> the stiched 'All' table with rows 0..n-1 (NaN where missing)."""
    if not collected:
        return pd.DataFrame({'H_J': np.full(n, np.nan)})
    keys = list(dict.fromkeys(k for R in collected.values() for k in R))
    final = {}
    for key in keys:
        parts = {row: R[key].iloc[0] for row, R in collected.items() if key in R}
        final[key] = pd.DataFrame.from_dict(parts, orient="index").reindex(np.arange(n))
    return stich(final, Model=Model)['All'].reindex(np.arange(n))


def _phase_mass_columns(table):
    return [c for c in table.columns if c.startswith('mass_g_') and '%' not in c and 'mole' not in c]


def _unconverged(table):
    """Boolean array: no result, the zero sentinel, or phase masses that do not add up to the
    system mass (to 0.5 %; e.g. a 230 g assemblage from 100 g of bulk)."""
    if 'H_J' not in table.columns:
        return np.ones(len(table), dtype=bool)
    bad = table['H_J'].isna() | (table['H_J'] == 0.0)
    mcols = _phase_mass_columns(table)
    if mcols and 'mass_g' in table.columns:
        total = table[mcols].fillna(0.0).sum(axis=1)
        bad |= (total - table['mass_g']).abs() > 0.005 * table['mass_g']
    return bad.to_numpy()


def _assemblages(table):
    mcols = _phase_mass_columns(table)
    M = table[mcols].fillna(0.0).to_numpy() > 0.0
    names = np.array([c[len('mass_g_'):] for c in mcols])
    return np.array([' '.join(sorted(names[m])) for m in M], dtype=object)


def _gibbs_J(table, T_C):
    return (table['H_J'] - (np.asarray(T_C) + 273.15) * table['S_J/K']).to_numpy()


def _boundary_cells(table, T_flat, P_flat):
    """Boolean array: converged grid points whose assemblage differs from a converged
    T or P neighbour's (both points of each such pair)."""
    ok = ~_unconverged(table)
    Tu, Pu = np.unique(T_flat), np.unique(P_flat)
    iT, iP = np.searchsorted(Tu, T_flat), np.searchsorted(Pu, P_flat)
    A = np.full((len(Tu), len(Pu)), '', dtype=object)
    V = np.zeros(A.shape, dtype=bool)
    A[iT, iP] = _assemblages(table)
    V[iT, iP] = ok
    flag = np.zeros(A.shape, dtype=bool)
    d = (A[1:, :] != A[:-1, :]) & V[1:, :] & V[:-1, :]
    flag[1:, :] |= d
    flag[:-1, :] |= d
    d = (A[:, 1:] != A[:, :-1]) & V[:, 1:] & V[:, :-1]
    flag[:, 1:] |= d
    flag[:, :-1] |= d
    return flag[iT, iP]


def _replace_rows(table, new):
    """Overwrite whole rows of `table` with `new` (aligned on the index), adding any new columns
    (a phase that only appears in the replaced rows)."""
    if not len(new):
        return table
    table = table.reindex(columns=table.columns.union(new.columns, sort=False))
    table.loc[new.index, :] = np.nan
    table.loc[new.index, new.columns] = new.to_numpy()
    return table


_MAGEMIN_BATCH_POINTS = 1000      # grid points per MAGEMinCalc.equilibrate call


def _julia_thread_count():
    """Threads of the embedded Julia session. Only call after a MAGEMin calculation:
    PetThermoTools sets the thread count (PYTHON_JULIACALL_THREADS) just before juliacall's
    first import, and importing it earlier would start Julia with one thread."""
    from juliacall import Main as jl
    return int(jl.seval("Threads.nthreads()"))


def _concat_MAGEMin_raw(batches):
    """Join raw MAGEMinCalc.equilibrate outputs (dicts of DataFrames, one per batch) row-wise.

    A phase absent from a batch gets zero rows there, as MAGEMinCalc gives for points where a
    phase it found elsewhere in the same call is not stable."""
    columns = {}
    for raw in batches:
        for key, df in raw.items():
            columns.setdefault(key, list(df.columns))
    joined = {}
    for key, cols in columns.items():
        frames = [raw[key] if key in raw else
                  pd.DataFrame(np.zeros((len(raw['Conditions']), len(cols))), columns=cols)
                  for raw in batches]
        joined[key] = pd.concat(frames, ignore_index=True)
    return joined


def _phaseDiagram_calc_MAGEMin(Model, bulk, T_C, P_bar, T_min_C, T_max_C, T_num,
                               P_min_bar, P_max_bar, P_num, Fe3Fet_init, H2O_init, CO2_init,
                               fO2_buffer, fO2_offset, grid, refine, Suppress, cores):
    """phaseDiagram_calc for MAGEMin models (Green2025, Weller2024).

    Every grid point is an independent equilibrium calculation, so the grid is solved with
    MAGEMinCalc.equilibrate on the main Julia session, in batches of _MAGEMIN_BATCH_POINTS
    points; MAGEMin_C spreads each batch over Julia's threads. No Distributed worker processes
    are started, so activate_petthermotools_env() is not needed. The bulk is normalised to
    100 wt% (incl. O and H2O) before it is sent, as MAGEMinCalc's path() does.

    Failed points are kept with NaN values: points MAGEMin_C reports as not converged
    (status > 0), points of a batch that raised an error, and points whose returned T and P do
    not match the requested ones."""
    T_C, T_min_C, T_max_C, T_num = (check_array(to_float(v)) for v in (T_C, T_min_C, T_max_C, T_num))
    P_bar, P_min_bar, P_max_bar, P_num = (check_array(to_float(v)) for v in (P_bar, P_min_bar, P_max_bar, P_num))
    Fe3Fet_init, H2O_init, CO2_init = (check_array(to_float(v)) for v in (Fe3Fet_init, H2O_init, CO2_init))
    fO2_offset = check_array(to_float(fO2_offset))

    if fO2_buffer is not None and fO2_buffer not in ("NNO", "FMQ", "IW"):
        raise ValueError("fO2 buffer specified is not an allowed input. This argument can only be "
                         "'FMQ' or 'NNO' -- if you want to offset from these buffers use the "
                         "'fO2_offset' argument.")
    fO2_buffer = {"FMQ": "qfm", "NNO": "nno"}.get(fO2_buffer, fO2_buffer)

    if isinstance(Suppress, str):
        raise ValueError(f"Suppress='{Suppress}' is not available for MAGEMin models; give a list of phases.")
    if Suppress == ['rutile', 'tridymite']:          # the MELTS default; MAGEMin uses its own phase names
        Suppress = None

    comp = bulk.copy()
    if type(comp) == pd.core.series.Series:
        comp = comp.to_dict()
    if type(comp) != dict:
        raise ValueError("phaseDiagram_calc takes one bulk composition (a dict or pandas Series).")
    comp = comp_fix(Model=Model, comp=comp, Fe3Fet_Liq=Fe3Fet_init, H2O_Liq=H2O_init, CO2_Liq=CO2_init)

    # --- the flattened P-T grid, built as for the MELTS models ---
    if T_min_C is not None:
        T_C = np.linspace(T_min_C, T_max_C, int(T_num))
    if P_min_bar is not None:
        P_bar = np.linspace(P_min_bar, P_max_bar, int(P_num))
    P, T = np.meshgrid(P_bar, T_C) if grid is True else (P_bar, T_C)
    T_flat = np.round(np.asarray(T, dtype=float).T.flatten(), 2)
    P_flat = np.round(np.asarray(P, dtype=float).T.flatten(), 2)
    n = len(T_flat)

    # One offset for the whole grid: MAGEMinCalc.equilibrate (v0.6.5) fails when given one
    # offset per point (it wraps the vector in another vector).
    if isinstance(fO2_offset, np.ndarray) and len(np.unique(fO2_offset)) > 1:
        raise ValueError("For MAGEMin models fO2_offset must be a single value.")
    offset = None if fO2_buffer is None else (0.0 if fO2_offset is None else float(np.ravel(fO2_offset)[0]))

    row = _MAGEMin_bulk_rows(comp, Model)[0]
    row = 100.0 * row / row.sum()

    batches, rows_done, errors = [], [], []
    starts = range(0, n, _MAGEMIN_BATCH_POINTS)
    pbar = tqdm(total=n, desc="phaseDiagram_calc")
    try:
        for start in starts:
            rows = np.arange(start, min(start + _MAGEMIN_BATCH_POINTS, n))
            try:
                batches.append(_equilibrate_MAGEMin_raw(
                    np.tile(row, (len(rows), 1)), T_flat[rows], P_flat[rows], Model,
                    fO2_buffer=fO2_buffer, fO2_offset=offset, Suppress=Suppress))
                rows_done.append(rows)
            except Exception as e:         # keep the other batches; these points stay NaN
                errors.append(f"points {rows[0]}-{rows[-1]}: {type(e).__name__}: {e}")
            pbar.update(len(rows))
    finally:
        pbar.close()
    for message in errors:
        print(f"phaseDiagram_calc: MAGEMin raised an error for {message}")

    if not batches:
        raise RuntimeError("phaseDiagram_calc: every MAGEMin calculation raised an error (see above).")
    n_threads = _julia_thread_count()
    rows_done = np.concatenate(rows_done)
    raw = _concat_MAGEMin_raw(batches)
    status = raw['Conditions'].pop('status').to_numpy() if 'status' in raw['Conditions'] else np.zeros(len(rows_done))
    table = stich(merge_sequential_phases(raw), Model=Model)['All']

    # Map the results back to the grid by position; then compare the returned T and P with the
    # requested ones, so a row that does not belong to its grid point counts as failed.
    labels = table.index.to_numpy()
    table.index = rows_done[labels]
    status = status[labels]
    wrong_PT = ~(np.isclose(table['T_C'].to_numpy(dtype=float), T_flat[table.index], atol=0.01)
                 & np.isclose(table['P_bar'].to_numpy(dtype=float), P_flat[table.index], atol=0.01))
    failed = (status > 0) | wrong_PT
    table.loc[failed, [c for c in table.columns if c not in ('T_C', 'P_bar')]] = np.nan

    Combined = table.reindex(np.arange(n))
    Combined['T_C'] = T_flat
    Combined['P_bar'] = P_flat
    Combined = Combined.sort_values(['T_C', 'P_bar']).reset_index(drop=True)

    n_missing = n - len(table)
    print(f"phaseDiagram_calc: {n - n_missing - int(failed.sum())}/{n} grid points solved with MAGEMin "
          f"({Model}) on {n_threads} Julia thread(s); {int((status > 0).sum())} did not converge, "
          f"{n_missing + int(wrong_PT.sum())} missing or mismatched (kept as NaN).")

    if refine is not None:
        for _ in range(refine):
            Combined = phaseDiagram_refine(Data=Combined, Model=Model, bulk=bulk, cores=cores,
                                           Fe3Fet_Liq=Fe3Fet_init, H2O_Liq=H2O_init, CO2_Liq=CO2_init,
                                           fO2_buffer={"qfm": "FMQ", "nno": "NNO"}.get(fO2_buffer, fO2_buffer),
                                           fO2_offset=fO2_offset)
    return Combined


def phaseDiagram_calc(cores=None, Model=None, bulk=None, T_C=None, P_bar=None,
                      T_min_C=None, T_max_C=None, T_num=None,
                      P_min_bar=None, P_max_bar=None, P_num=None,
                      Fe3Fet_Liq=None, H2O_Liq=None, CO2_Liq=None,
                      Fe3Fet_init=None, H2O_init=None, CO2_init=None,
                      fO2_buffer=None, fO2_offset=None, i_max=15, grid=True, refine=None,
                      Suppress=['rutile', 'tridymite'], quiet_engine=True,
                      max_tasks_per_worker=20, timeout=None, retry=True, recheck=False,
                      isobars_per_chain=None):
    """
    Calculates a phase diagram (the stable assemblage on a P-T grid) for one bulk composition,
    using MELTS or MAGEMin, in parallel.

    MELTS models: the isobars are split into one chain of adjacent isobars per worker process.
    Each chain runs on one engine and walks its isobars one after the other, alternately from
    high to low and from low to high temperature, so every grid point starts from its
    neighbour's solved state. A chain never jumps more than one temperature step up from a
    melt-free point (it continues in a new process instead): from a solid state hundreds of
    degrees colder, MELTS can return a solid assemblage above the liquidus.

    Why chain: the alphaMELTS C library keeps the last solved state per process, so every
    calculation starts from whatever that process solved last. The previous version of this
    function (now phaseDiagram_calc_v1) could start a point from a far-away one; when the engine
    stalled or found a local minimum the result was a wrong assemblage or a melt fraction off by
    up to 55 wt% (2026-12 comparisons on KG1, KLB-1, G2, basalt, gabbro and rhyolite bulks).
    Starting from the neighbour keeps any such error close to the right answer.

    Safety nets (MELTS models):
    - a point that returns the previous point's phase masses unchanged at a new T counts as
      failed (stalled engine; see Liq._check_not_stalled);
    - a point that fails, stalls, or gives no result within `timeout` s is skipped and the rest
      of its chain continues on a fresh engine;
    - `retry`: failed points, and points whose phase masses do not add up to the system mass,
      are solved once more with a fresh engine each;
    - `recheck` (optional, slower): points whose assemblage differs from a grid neighbour's are
      solved again with a fresh engine each, and the answer with the lower Gibbs energy is kept.

    MAGEMin models (Green2025, Weller2024): every grid point is solved independently with
    MAGEMinCalc.equilibrate in the main Julia session, in batches of 1000 points spread over
    Julia's threads; activate_petthermotools_env() is not needed. Points MAGEMin reports as not
    converged, and points that are missing from its output or come back at a different T or P,
    are kept with NaN values.

    nGibbs models are passed to phaseDiagram_calc_v1 unchanged.

    Parameters
    ----------
    cores : int, optional
        The number of CPU cores for parallel processing. Defaults to all available cores.
        Not used for MAGEMin models, which use Julia's threads (set when Julia starts; see
        PYTHON_JULIACALL_THREADS).
    Model : str, optional, default "MELTSv1.0.2"
        The thermodynamic model (e.g., "MELTSv1.0.2", "pMELTS", "Green2025").
    bulk : dict or pandas.Series
        The bulk composition of the system (wt% oxides).
    T_C, P_bar : array-like, optional
        Explicit arrays of temperature (°C) and pressure (bar) values. If provided, they
        override the min/max/num parameters.
    T_min_C, T_max_C, T_num : float, float, int, optional
        Minimum, maximum, and number of temperature points for the grid.
    P_min_bar, P_max_bar, P_num : float, float, int, optional
        Minimum, maximum, and number of pressure points for the grid.
    Fe3Fet_init, H2O_init, CO2_init : float, optional
        Initial Fe3+/ΣFe ratio, H2O (wt%) and CO2 (wt%) of the bulk system.
    Fe3Fet_Liq, H2O_Liq, CO2_Liq : float, optional
        **DEPRECATED**. Use `Fe3Fet_init`, `H2O_init`, `CO2_init` instead.
    fO2_buffer : str, optional
        Oxygen buffer to constrain redox state ("FMQ", "NNO" or "IW").
    fO2_offset : float or array-like, optional
        Offset from the fO2 buffer (log units): one value, or (MELTS) one per grid point.
    i_max : int, optional, default 15
        nGibbs models only: the maximum number of rounds re-attempting missing points. Not
        used for MELTS models (see `retry`) or MAGEMin models.
    grid : bool, optional, default True
        If True, a full 2D T-P meshgrid is created. If False, T_C and P_bar must be 1D arrays
        of the same length.
    refine : int, optional
        The number of times to run `phaseDiagram_refine` after the initial calculation to
        improve phase boundary resolution.
    Suppress : list of str or "All", optional, default ['rutile', 'tridymite']
        Phases to exclude from the calculation.
    quiet_engine : bool, default True
        If True, redirects the MELTS engine's stdout/stderr to the null device during each
        calculation (much faster). Set to False to inspect the raw engine output.
    max_tasks_per_worker : int
        No longer used (each chain runs on its own engine in its own worker process); kept so
        existing calls keep working.
    timeout : float or None, default None
        MELTS models: seconds one grid point may take before it counts as hung. None: 45 s on
        Windows, 20 s elsewhere.
    retry : bool, default True
        MELTS models: solve failed points once more with a fresh engine each.
    recheck : bool, default False
        MELTS models: re-solve every point on an assemblage boundary with a fresh engine and
        keep the lower-G answer. Costs about 10x the run time (21x21 grids with 4 workers:
        3-9 s without, 45-125 s with). In the 2026-12-12 tests it changed nothing for
        peridotites, basalts and G2, fixed 1 near-tie gabbro cell, and cut the doubtful cells
        of a hydrous rhyolite from 19 to 10. Worth using for hydrous, near-solidus diagrams.
        Only for grid=True (ignored otherwise).
    isobars_per_chain : int or None, default None
        MELTS models: how many adjacent isobars one worker process walks. None: the isobars
        are split evenly into `cores` chains, so only `cores` worker processes are started
        (fastest; the chain layout, and so the answer in near-tie cells, then depends on
        `cores`). 1: one chain per isobar, independent of `cores` but slower (one process start
        per isobar). Suppress="All" always uses 1, because the phases to suppress are found
        per isobar.

    Returns
    -------
    pandas.DataFrame
        One row per grid point, sorted by T_C then P_bar. For MELTS and MAGEMin models, points
        that never converged are kept with NaN properties (phaseDiagram_refine needs every grid
        point present).
    """
    if Model is None:
        Model = "MELTSv1.0.2"

    if Model not in _MODEL_CODES and not Model.startswith('n'):        # MAGEMin models
        if H2O_Liq is not None and H2O_init is None:
            H2O_init = H2O_Liq
        if CO2_Liq is not None and CO2_init is None:
            CO2_init = CO2_Liq
        if Fe3Fet_Liq is not None and Fe3Fet_init is None:
            Fe3Fet_init = Fe3Fet_Liq
        return _phaseDiagram_calc_MAGEMin(Model=Model, bulk=bulk, T_C=T_C, P_bar=P_bar,
                                          T_min_C=T_min_C, T_max_C=T_max_C, T_num=T_num,
                                          P_min_bar=P_min_bar, P_max_bar=P_max_bar, P_num=P_num,
                                          Fe3Fet_init=Fe3Fet_init, H2O_init=H2O_init, CO2_init=CO2_init,
                                          fO2_buffer=fO2_buffer, fO2_offset=fO2_offset, grid=grid,
                                          refine=refine, Suppress=Suppress, cores=cores)

    if Model not in _MODEL_CODES:          # nGibbs models (their names contain "MELTS")
        return phaseDiagram_calc_v1(cores=cores, Model=Model, bulk=bulk, T_C=T_C, P_bar=P_bar,
                                    T_min_C=T_min_C, T_max_C=T_max_C, T_num=T_num,
                                    P_min_bar=P_min_bar, P_max_bar=P_max_bar, P_num=P_num,
                                    Fe3Fet_Liq=Fe3Fet_Liq, H2O_Liq=H2O_Liq, CO2_Liq=CO2_Liq,
                                    Fe3Fet_init=Fe3Fet_init, H2O_init=H2O_init, CO2_init=CO2_init,
                                    fO2_buffer=fO2_buffer, fO2_offset=fO2_offset, i_max=i_max,
                                    grid=grid, refine=refine, Suppress=Suppress,
                                    quiet_engine=quiet_engine)

    T_C = check_array(to_float(T_C))
    T_min_C = check_array(to_float(T_min_C))
    T_max_C = check_array(to_float(T_max_C))
    T_num = check_array(to_float(T_num))
    P_bar = check_array(to_float(P_bar))
    P_min_bar = check_array(to_float(P_min_bar))
    P_max_bar = check_array(to_float(P_max_bar))
    P_num = check_array(to_float(P_num))
    Fe3Fet_init = check_array(to_float(Fe3Fet_init))
    Fe3Fet_Liq = check_array(to_float(Fe3Fet_Liq))
    H2O_init = check_array(to_float(H2O_init))
    H2O_Liq = check_array(to_float(H2O_Liq))
    CO2_init = check_array(to_float(CO2_init))
    CO2_Liq = check_array(to_float(CO2_Liq))
    fO2_offset = check_array(to_float(fO2_offset))

    if H2O_Liq is not None and H2O_init is None:
        H2O_init = H2O_Liq
    if CO2_Liq is not None and CO2_init is None:
        CO2_init = CO2_Liq
    if Fe3Fet_Liq is not None and Fe3Fet_init is None:
        Fe3Fet_init = Fe3Fet_Liq

    comp = bulk.copy()

    if fO2_buffer is not None and fO2_buffer not in ("NNO", "FMQ", "IW"):
        raise ValueError("fO2 buffer specified is not an allowed input. This argument can only be "
                          "'FMQ' or 'NNO' -- if you want to offset from these buffers use the "
                          "'fO2_offset' argument.")

    cores = resolve_cores(cores)

    if type(comp) == pd.core.series.Series:
        comp = comp.to_dict()

    comp = comp_fix(Model=Model, comp=comp, Fe3Fet_Liq=Fe3Fet_init, H2O_Liq=H2O_init, CO2_Liq=CO2_init)

    if type(comp) == dict:
        if comp['Fe3Fet_Liq'] == 0.0 and fO2_buffer is None:
            raise Warning("MELTS often fails to produce any results when no ferric Fe is included in "
                           "the starting composition and an fO2 buffer is not set.")

    # --- build the flattened P-T grid -- identical construction to phaseDiagram_calc's own ---
    if T_min_C is not None:
        T_C = np.linspace(T_min_C, T_max_C, int(T_num))
    if P_min_bar is not None:
        P_bar = np.linspace(P_min_bar, P_max_bar, int(P_num))

    if grid is True:
        P, T = np.meshgrid(P_bar, T_C)
    else:
        P, T = P_bar, T_C

    T_flat = np.round(np.asarray(T).T.flatten(), 2)
    P_flat = np.round(np.asarray(P).T.flatten(), 2)
    n = len(T_flat)

    if timeout is None:
        timeout = 45.0 if platform.system() == "Windows" else 20.0

    if isinstance(fO2_offset, np.ndarray):
        if len(fO2_offset) == 1:
            fO2_offsets = [float(fO2_offset[0])] * n
        elif len(fO2_offset) == n:
            fO2_offsets = [float(x) for x in fO2_offset]
        else:
            raise ValueError(f"fO2_offset must be one value or one per grid point ({n}), "
                             f"not {len(fO2_offset)} values.")
    else:
        fO2_offsets = [None if fO2_offset is None else float(fO2_offset)] * n

    n_isobars = len(np.unique(P_flat))
    if isinstance(Suppress, str) and Suppress == "All":
        n_chains = None                                      # one chain per isobar
    elif isobars_per_chain is None:
        n_chains = min(cores, n_isobars)
    else:
        n_chains = int(np.ceil(n_isobars / max(1, int(isobars_per_chain))))
    segments = _isobar_segments(T_flat, P_flat, fO2_offsets, n_chains=n_chains)
    print(f"phaseDiagram_calc:{n} grid points on {n_isobars} isobar(s) in {len(segments)} chain(s); "
          f"each chain runs on one engine, alternating down and up in T from one isobar to the next.")

    collected = {}
    pbar = tqdm(total=n, desc="phaseDiagram_calc")

    def _store(row, Results):
        if row not in collected:
            pbar.update(1)
        collected[row] = Results

    try:
        skipped = _run_isobar_chains(segments, cores=cores, timeout=timeout, on_result=_store,
                                     task_kwargs={'Model': Model, 'comp': comp, 'fO2_buffer': fO2_buffer,
                                                  'Suppress': Suppress, 'quiet_engine': quiet_engine,
                                                  'max_step_up': _max_step_up(T_flat)})
    finally:
        pbar.close()

    Combined = _results_to_table(collected, n, Model)
    failed = _unconverged(Combined)
    print(f"phaseDiagram_calc:{n - int(failed.sum())}/{n} grid points converged in the isobar "
          f"chains ({len(skipped)} skipped after a failed, stalled or hung calculation).")

    def _fresh_engine_solve(rows):
        """Solve grid points `rows` with one fresh engine each; table indexed by `rows`."""
        offsets = None if fO2_offsets[0] is None else np.array([fO2_offsets[r] for r in rows])
        try:
            out = equilibrate_multi_v2(cores=cores, Model=Model, bulk=comp, T_C=T_flat[rows],
                                       P_bar=P_flat[rows], fO2_buffer=fO2_buffer, fO2_offset=offsets,
                                       Suppress=Suppress, quiet_engine=quiet_engine,
                                       max_tasks_per_worker=1, timeout=timeout, same_bulk=True)
            table = out['All'].reindex(np.arange(len(rows)))   # keeps the input order (stich keeps labels)
        except KeyError:
            # equilibrate_multi raises KeyError('Conditions') when every point of a batch fails
            table = pd.DataFrame({'H_J': np.full(len(rows), np.nan)})
        table.index = rows
        return table

    if retry and failed.any():
        rows = np.flatnonzero(failed)
        print(f"phaseDiagram_calc:solving {len(rows)} failed point(s) again with a fresh engine each...")
        new = _fresh_engine_solve(rows)
        new = new[~_unconverged(new)]
        Combined = _replace_rows(Combined, new)
        print(f"phaseDiagram_calc:recovered {len(new)}/{len(rows)} point(s).")

    if recheck and not grid:
        print("phaseDiagram_calc:recheck needs grid=True; skipped.")
    elif recheck:
        rows = np.flatnonzero(_boundary_cells(Combined, T_flat, P_flat))
        print(f"phaseDiagram_calc:rechecking {len(rows)} point(s) on assemblage boundaries "
              f"with a fresh engine each...")
        if len(rows):
            new = _fresh_engine_solve(rows)
            G_old = _gibbs_J(Combined.loc[rows], T_flat[rows])
            G_new = _gibbs_J(new, T_flat[rows])
            better = ~_unconverged(new) & (G_new < G_old - 1e-6)
            changed = better & (_assemblages(new) != _assemblages(Combined.loc[rows]))
            Combined = _replace_rows(Combined, new[better])
            print(f"phaseDiagram_calc:recheck found a lower-G answer at {int(better.sum())} point(s) "
                  f"({int(changed.sum())} with a different assemblage).")

    # Keep every grid point, including ones that never converged (NaN
    # properties) -- matching old phaseDiagram_calc's own actual contract
    # (it keeps a zero-sentinel row per failed point rather than dropping
    # it), which phaseDiagram_refine_v2's neighbour-lookup logic depends
    # on: it needs every (T_C, P_bar) combination present to find "below"/
    # "above" neighbours, which an earlier dropna()-ing version of this
    # function broke (confirmed: crashed phaseDiagram_refine_v2 on a real
    # 2500-point grid with some non-converged points). T_C/P_bar are set
    # directly from the known input grid, not from Output['All'], since a
    # genuinely failed (never-collected) point's own Conditions sheet is
    # NaN there too.
    Combined['T_C'] = np.round(T_flat, 2)
    Combined['P_bar'] = np.round(P_flat, 2)
    Combined = Combined.sort_values(['T_C', 'P_bar']).reset_index(drop=True)

    if refine is not None:
        for _ in range(refine):
            Combined = phaseDiagram_refine(Data=Combined, Model=Model, bulk=bulk, cores=cores,
                                           Fe3Fet_Liq=Fe3Fet_init, H2O_Liq=H2O_init, CO2_Liq=CO2_init,
                                           fO2_buffer=fO2_buffer, fO2_offset=fO2_offset,
                                           quiet_engine=quiet_engine, timeout=timeout, retry=retry)

    return Combined


def phaseDiagram_calc_v2(cores=None, Model=None, bulk=None, T_C=None, P_bar=None,
                          T_min_C=None, T_max_C=None, T_num=None,
                          P_min_bar=None, P_max_bar=None, P_num=None,
                          Fe3Fet_Liq=None, H2O_Liq=None, CO2_Liq=None,
                          Fe3Fet_init=None, H2O_init=None, CO2_init=None,
                          fO2_buffer=None, fO2_offset=None, grid=True,
                          Suppress=['rutile', 'tridymite'], quiet_engine=True,
                          max_tasks_per_worker=20, timeout=None, retry=True, recheck=False,
                          isobars_per_chain=None):
    """Former name of phaseDiagram_calc (same calculation), kept so existing calls keep working."""
    return phaseDiagram_calc(cores=cores, Model=Model, bulk=bulk, T_C=T_C, P_bar=P_bar,
                             T_min_C=T_min_C, T_max_C=T_max_C, T_num=T_num,
                             P_min_bar=P_min_bar, P_max_bar=P_max_bar, P_num=P_num,
                             Fe3Fet_Liq=Fe3Fet_Liq, H2O_Liq=H2O_Liq, CO2_Liq=CO2_Liq,
                             Fe3Fet_init=Fe3Fet_init, H2O_init=H2O_init, CO2_init=CO2_init,
                             fO2_buffer=fO2_buffer, fO2_offset=fO2_offset, grid=grid,
                             Suppress=Suppress, quiet_engine=quiet_engine,
                             max_tasks_per_worker=max_tasks_per_worker, timeout=timeout,
                             retry=retry, recheck=recheck, isobars_per_chain=isobars_per_chain)


def phaseDiagram_refine_v1(Data = None, Model = None, bulk = None, Fe3Fet_Liq = None, H2O_Liq = None, CO2_Liq = None,
                        fO2_buffer = None, fO2_offset = None, i_max = 15, cores = None, quiet_engine = True):
    """
    The original phaseDiagram_refine (up to v1.3.10), kept for one release: recalculates with
    phaseDiagram_calc_v1. phaseDiagram_refine now recalculates with phaseDiagram_calc.

    Refines an existing Phase Diagram calculation by identifying and calculating new P-T points
    near inferred phase boundaries.

    The function first generates a finer grid of P and T points. It then uses the phase assemblage
    information from the existing `Data` to interpolate values where phase assemblages are
    homogeneous, and flags points where the phase assemblage changes (i.e., near phase boundaries)
    for re-calculation using `phaseDiagram_calc_v1`.

    Parameters:
    -----------
    Data : pandas.DataFrame
        The existing phase diagram calculation results (output from `phaseDiagram_calc`).
    Model : str, optional
        The thermodynamic model used for the initial calculation.
    bulk : dict or pandas.Series, optional
        The bulk composition of the system.
    Fe3Fet_Liq, H2O_Liq, CO2_Liq : float, optional
        Initial system volatile contents and redox state used for the calculation.
    fO2_buffer : str, optional
        Oxygen buffer used for the calculation.
    fO2_offset : float, optional
        Offset to the $\text{f}\text{O}_2$ buffer value (log units).
    i_max : int, optional, default 15
        The maximum number of attempts for the sub-call to `phaseDiagram_calc_v1` to resolve new points.
    quiet_engine : bool, default True
        Passed through to the `phaseDiagram_calc_v1` sub-call; if True, redirects the MELTS engine's
        stdout/stderr to the null device for the duration of each calculation. Set to False to
        inspect the raw engine output for debugging purposes.

    Returns:
    --------
    pandas.DataFrame
        A consolidated DataFrame containing the original data, the newly interpolated data (for
        homogeneous regions), and the newly calculated data (for phase boundary regions),
        providing a refined P-T phase diagram.
    """
    
    Combined = Data.copy()

    # find existing T,P data
    T_C = Combined['T_C'].unique()
    P_bar = Combined['P_bar'].unique()

    # calculate new T,P points
    T_C_new = np.round(np.linspace(np.nanmin(T_C), np.nanmax(T_C), 2*len(T_C)-1),2)
    P_bar_new = np.round(np.linspace(np.nanmin(P_bar), np.nanmax(P_bar), 2*len(P_bar)-1),2)

    # set up the new T,P grid
    T, P = np.meshgrid(T_C_new, P_bar_new)

    # extract the phase information from the current dataframe
    def combine_headers(row):
        return ','.join([col[5:] for col in Combined.loc[:, Combined.columns.str.contains('mass_g_')].columns if row[col] > 0.0 and not pd.isna(row[col])])

    # Apply the function to each row
    Combined['PhaseResults'] = Combined.apply(combine_headers, axis=1).tolist()
    # Combined = Combined.drop(columns = 'Phase List')

    ## find values that match T
    # Convert Combined['T_C'] to a set of rounded unique values for faster lookup
    unique_combined_T_C = set(np.round(Combined['T_C'].unique(), 2))
    unique_combined_P_bar = set(np.round(Combined['P_bar'].unique(), 2))

    # Flatten T and P and round their values
    flattened_T = np.round(T.flatten(), 2)
    flattened_P = np.round(P.flatten(), 2)

    # Check for matches and print them

    matching_df = Data.copy()
    # matching_df = matching_df.drop(columns = 'Phase List')
    T_C = []
    P_bar = []
    A = None
    for i in range(len(flattened_T)):
        if flattened_T[i] in unique_combined_T_C and flattened_P[i] in unique_combined_P_bar:
            continue
        elif flattened_T[i] in unique_combined_T_C and flattened_P[i] not in unique_combined_P_bar:
            sorted_arr = np.sort(np.unique(flattened_P))
            idx = np.searchsorted(sorted_arr, flattened_P[i])

            below = sorted_arr[idx - 1]
            above = sorted_arr[idx + 1]

            if Combined['PhaseResults'].iloc[np.where((Combined['T_C'].values == flattened_T[i]) & (Combined['P_bar'].values == below))[0][0]] == Combined['PhaseResults'].iloc[np.where((Combined['T_C'].values == flattened_T[i]) & (Combined['P_bar'].values == above))[0][0]]:
                if A is None:
                    A = (matching_df.iloc[np.where((Combined['T_C'].values == flattened_T[i]) & (Combined['P_bar'].values == below))[0][0],:].values + matching_df.iloc[np.where((Combined['T_C'].values == flattened_T[i]) & (Combined['P_bar'].values == above))[0][0],:].values)/2
                    A[0] = flattened_T[i]
                    A[1] = flattened_P[i]
                else:
                    B = (matching_df.iloc[np.where((Combined['T_C'].values == flattened_T[i]) & (Combined['P_bar'].values == below))[0][0],:].values + matching_df.iloc[np.where((Combined['T_C'].values == flattened_T[i]) & (Combined['P_bar'].values == above))[0][0],:].values)/2
                    B[0] = flattened_T[i]
                    B[1] = flattened_P[i]
                    A = np.vstack((A,B))

            else:
                T_C.append(flattened_T[i])
                P_bar.append(flattened_P[i])
        elif flattened_T[i] not in unique_combined_T_C and flattened_P[i] in unique_combined_P_bar:
            sorted_arr = np.sort(np.unique(flattened_T))
            idx = np.searchsorted(sorted_arr, flattened_T[i])

            below = sorted_arr[idx - 1]
            above = sorted_arr[idx + 1]

            if Combined['PhaseResults'].iloc[np.where((Combined['T_C'].values == below) & (Combined['P_bar'].values == flattened_P[i]))[0][0]] == Combined['PhaseResults'].iloc[np.where((Combined['T_C'].values == above) & (Combined['P_bar'].values == flattened_P[i]))[0][0]]:
                if A is None:
                    A = (matching_df.iloc[np.where((Combined['T_C'].values == below) & (Combined['P_bar'].values == flattened_P[i]))[0][0],:].values + matching_df.iloc[np.where((Combined['T_C'].values == above) & (Combined['P_bar'].values == flattened_P[i]))[0][0],:].values)/2
                    A[0] = flattened_T[i]
                    A[1] = flattened_P[i]
                else:

                    B = (matching_df.iloc[np.where((Combined['T_C'].values == below) & (Combined['P_bar'].values == flattened_P[i]))[0][0],:].values + matching_df.iloc[np.where((Combined['T_C'].values == above) & (Combined['P_bar'].values == flattened_P[i]))[0][0],:].values)/2
                    B[0] = flattened_T[i]
                    B[1] = flattened_P[i]
                    A = np.vstack((A,B))

            else:
                T_C.append(flattened_T[i])
                P_bar.append(flattened_P[i])
        else:
            sorted_arr = np.sort(np.unique(flattened_T))
            idx = np.searchsorted(sorted_arr, flattened_T[i])

            below_T = sorted_arr[idx - 1]
            above_T = sorted_arr[idx + 1]

            sorted_arr = np.sort(np.unique(flattened_P))
            idx = np.searchsorted(sorted_arr, flattened_P[i])

            below_P = sorted_arr[idx - 1]
            above_P = sorted_arr[idx + 1]

            index_1 = np.where((Combined['T_C'].values == below_T) & (Combined['P_bar'].values == below_P))[0][0]
            index_2 = np.where((Combined['T_C'].values == above_T) & (Combined['P_bar'].values == below_P))[0][0]
            index_3 = np.where((Combined['T_C'].values == below_T) & (Combined['P_bar'].values == above_P))[0][0]
            index_4 = np.where((Combined['T_C'].values == above_T) & (Combined['P_bar'].values == above_P))[0][0]

            if Combined['PhaseResults'].loc[index_1] == Combined['PhaseResults'].loc[index_2] == Combined['PhaseResults'].loc[index_3] == Combined['PhaseResults'].loc[index_4]:
                if A is None:
                    A = (matching_df.iloc[index_1,:] + matching_df.iloc[index_2,:] + matching_df.iloc[index_3,:] + matching_df.iloc[index_4,:])/4
                    A["T_C"] = flattened_T[i]
                    A["P_bar"] = flattened_P[i]
                else:
                    B = (matching_df.iloc[index_1,:] + matching_df.iloc[index_2,:] + matching_df.iloc[index_3,:] + matching_df.iloc[index_4,:])/4
                    B["T_C"] = flattened_T[i]
                    B["P_bar"] = flattened_P[i]
                    A = np.vstack((A,B))

            else:
                T_C.append(flattened_T[i])
                P_bar.append(flattened_P[i])

    B = matching_df.values

    C = np.concatenate((A, B))

    matching_df = pd.DataFrame(columns = list(matching_df.keys()), data = C)

    matching_df['T_C'] = np.round(matching_df['T_C'], 2)
    matching_df['P_bar'] = np.round(matching_df['P_bar'], 2)
    matching_df = matching_df.sort_values(['T_C', 'P_bar'])
    matching_df = matching_df.reset_index(drop = True)
    matching_df = matching_df.dropna(subset = ['T_C'])

    
    T_C = np.array(T_C)
    P_bar = np.array(P_bar)

    print(f"Performing another {len(T_C)} calculations with interpolation used to calculate {len(matching_df) - len(Data)} points.")

    if "MELTS" in Model:
        idx_add = np.where(matching_df['H_J'] == 0.0)[0]

        T_C = np.round(np.concatenate((T_C, matching_df.loc[idx_add,'T_C'].values)),2)
        P_bar = np.round(np.concatenate((P_bar, matching_df.loc[idx_add,'P_bar'].values)),2)

        matching_df = matching_df.loc[np.where(matching_df['H_J'] != 0.0)[0],:]
        matching_df = matching_df.reset_index(drop = True)

    New = phaseDiagram_calc_v1(cores = cores,
                            Model = Model, bulk = bulk, T_C = T_C, P_bar = P_bar,
                            Fe3Fet_init = Fe3Fet_Liq, H2O_init = H2O_Liq, CO2_init = CO2_Liq,
                            fO2_buffer = fO2_buffer, fO2_offset = fO2_offset, i_max = i_max, grid = False,
                            quiet_engine = quiet_engine)
    

    # A = New.values
    # B = matching_df.values

    # C = np.concatenate((A,B))

    out = pd.concat([New,matching_df])

    out['T_C'] = np.round(out['T_C'], 2)
    out['P_bar'] = np.round(out['P_bar'], 2)
    out = out.sort_values(['T_C', 'P_bar'])
    out = out.reset_index(drop = True)
    out = out.dropna(subset = ['T_C'])

    return out


def phaseDiagram_refine(Data=None, Model=None, bulk=None, Fe3Fet_Liq=None, H2O_Liq=None, CO2_Liq=None,
                        fO2_buffer=None, fO2_offset=None, i_max=15, cores=None, quiet_engine=True,
                        max_tasks_per_worker=20, timeout=None, retry=True):
    """
    Refines an existing phase diagram by calculating new P-T points near inferred phase
    boundaries.

    The grid spacing is halved in T and P. New points whose neighbours in `Data` all have the
    same assemblage are interpolated; points between different assemblages (near a phase
    boundary), and points of `Data` that never converged, are calculated with phaseDiagram_calc.

    Parameters
    ----------
    Data : pandas.DataFrame
        The existing phase diagram (output of `phaseDiagram_calc`).
    Model : str
        The thermodynamic model used for the initial calculation.
    bulk : dict or pandas.Series
        The bulk composition of the system.
    Fe3Fet_Liq, H2O_Liq, CO2_Liq : float, optional
        Initial Fe3+/ΣFe, H2O and CO2 of the system used for the calculation.
    fO2_buffer : str, optional
        Oxygen buffer used for the calculation.
    fO2_offset : float, optional
        Offset from the fO2 buffer (log units).
    i_max : int, optional, default 15
        Passed to phaseDiagram_calc (nGibbs models only).
    cores : int, optional
        The number of CPU cores for parallel processing.
    quiet_engine : bool, default True
        Passed to phaseDiagram_calc.
    max_tasks_per_worker, timeout, retry
        Passed to phaseDiagram_calc (MELTS models).

    Returns
    -------
    pandas.DataFrame
        The original data, the interpolated points and the newly calculated points, sorted by
        T_C then P_bar.
    """
    Combined = Data.copy()

    T_C = Combined['T_C'].unique()
    P_bar = Combined['P_bar'].unique()

    T_C_new = np.round(np.linspace(np.nanmin(T_C), np.nanmax(T_C), 2 * len(T_C) - 1), 2)
    P_bar_new = np.round(np.linspace(np.nanmin(P_bar), np.nanmax(P_bar), 2 * len(P_bar) - 1), 2)

    T, P = np.meshgrid(T_C_new, P_bar_new)
    flattened_T = np.round(T.flatten(), 2)
    flattened_P = np.round(P.flatten(), 2)

    # Same selection as phaseDiagram_refine_v1, with the lookups built once: v1 searches the
    # whole table for every neighbour and re-stacks the growing array for every interpolated
    # point, which took ~16 s of a 27 s second refine pass on a 61x41 KLB-1 grid.
    #
    # Assemblage of each existing row ('' when no phase has mass, e.g. a failed point).
    mass_cols = [c for c in Combined.columns if 'mass_g_' in c]
    has_phase = np.nan_to_num(Combined[mass_cols].to_numpy(dtype=float), nan=0.0) > 0.0
    names = np.array([c[5:] for c in mass_cols], dtype=object)
    assemblage = [','.join(names[m]) for m in has_phase]

    row_of = {}                                  # (T_C, P_bar) -> first row with those values
    for r, key in enumerate(zip(Combined['T_C'].to_numpy(), Combined['P_bar'].to_numpy())):
        row_of.setdefault(key, r)

    old_T = set(np.round(Combined['T_C'].unique(), 2))
    old_P = set(np.round(Combined['P_bar'].unique(), 2))
    new_T, new_P = np.unique(flattened_T), np.unique(flattened_P)
    pos_T = {v: k for k, v in enumerate(new_T)}
    pos_P = {v: k for k, v in enumerate(new_P)}

    values = Data.to_numpy()
    iT, iP = Data.columns.get_loc('T_C'), Data.columns.get_loc('P_bar')
    interpolated, T_C, P_bar = [], [], []
    for fT, fP in zip(flattened_T, flattened_P):
        T_known, P_known = fT in old_T, fP in old_P
        if T_known and P_known:
            continue
        # neighbours in the existing grid: 2 along an isotherm or isobar, 4 at a cell centre
        Tn = (fT,) if T_known else (new_T[pos_T[fT] - 1], new_T[pos_T[fT] + 1])
        Pn = (fP,) if P_known else (new_P[pos_P[fP] - 1], new_P[pos_P[fP] + 1])
        rows = [row_of[(t, p)] for p in Pn for t in Tn]
        if len({assemblage[r] for r in rows}) == 1:          # all the same: interpolate
            row = values[rows[0]]
            for r in rows[1:]:
                row = row + values[r]
            row = row / len(rows)
            row[iT], row[iP] = fT, fP
            interpolated.append(row)
        else:                                                 # a phase boundary: calculate
            T_C.append(fT)
            P_bar.append(fP)

    data = np.concatenate((np.vstack(interpolated), values)) if interpolated else values
    matching_df = pd.DataFrame(columns=list(Data.columns), data=data)

    matching_df['T_C'] = np.round(matching_df['T_C'], 2)
    matching_df['P_bar'] = np.round(matching_df['P_bar'], 2)
    matching_df = matching_df.sort_values(['T_C', 'P_bar'])
    matching_df = matching_df.reset_index(drop=True)
    matching_df = matching_df.dropna(subset=['T_C'])

    T_C = np.array(T_C)
    P_bar = np.array(P_bar)

    print(f"phaseDiagram_refine: recalculating {len(T_C)} boundary point(s), "
          f"interpolating {len(matching_df) - len(Data)} homogeneous point(s).")

    if "MELTS" in Model:
        # NaN is phaseDiagram_calc's non-convergence marker (it keeps every grid point rather
        # than dropping one); 0.0 is phaseDiagram_calc_v1's. Both mean "never computed".
        not_converged = matching_df['H_J'].isna() | (matching_df['H_J'] == 0.0)
        idx_add = np.where(not_converged)[0]
        T_C = np.round(np.concatenate((T_C, matching_df.loc[idx_add, 'T_C'].values)), 2)
        P_bar = np.round(np.concatenate((P_bar, matching_df.loc[idx_add, 'P_bar'].values)), 2)
        matching_df = matching_df.loc[np.where(~not_converged)[0], :]
        matching_df = matching_df.reset_index(drop=True)

    New = phaseDiagram_calc(cores=cores, Model=Model, bulk=bulk, T_C=T_C, P_bar=P_bar, grid=False,
                            Fe3Fet_init=Fe3Fet_Liq, H2O_init=H2O_Liq, CO2_init=CO2_Liq,
                            fO2_buffer=fO2_buffer, fO2_offset=fO2_offset, i_max=i_max,
                            quiet_engine=quiet_engine, max_tasks_per_worker=max_tasks_per_worker,
                            timeout=timeout, retry=retry)

    out = pd.concat([New, matching_df])
    out['T_C'] = np.round(out['T_C'], 2)
    out['P_bar'] = np.round(out['P_bar'], 2)
    out = out.sort_values(['T_C', 'P_bar'])
    out = out.reset_index(drop=True)
    out = out.dropna(subset=['T_C'])

    return out


# Former name of phaseDiagram_refine (same calculation), kept so existing calls keep working.
phaseDiagram_refine_v2 = phaseDiagram_refine


def animate_phaseDiagram(base_kwargs, frame_kwargs, P_units="bar", T_units="C",
                         label=True, colormap=None, interval=500):
    """
    Animate a phase diagram over a sequence of phaseDiagram_calc calls using FuncAnimation.

    Parameters
    ----------
    base_kwargs : dict
        kwargs passed to phaseDiagram_calc for every frame (e.g. Model, bulk, T_C, P_bar).
    frame_kwargs : dict
        Maps kwarg name(s) to an array of values, one per frame.
        e.g. ``{"fO2_offset": np.linspace(-5, 5, 21)}`` produces 21 frames, each
        overriding the matching key in base_kwargs with the corresponding value.
    P_units : str
        Pressure axis units: "bar" (default), "MPa", "kbar", or "GPa".
    T_units : str
        Temperature axis units: "C" (default) or "K".
    label : bool
        Whether to print phase-field number labels on the diagram.
    colormap : str or None
        Matplotlib colormap name. Defaults to "Reds".
    interval : int
        Milliseconds between frames.

    Returns
    -------
    matplotlib.animation.FuncAnimation
        Call .save() to export or display with HTML(anim.to_jshtml()) in a notebook.
    """
    from matplotlib.animation import FuncAnimation

    cmap_name = colormap if colormap is not None else "Reds"

    priority_order = [
        'Liq', 'Ol', 'Opx', 'Cpx', 'Grt', 'Sp', 'Kspar', 'Qtz', 'Rhm', 'Apa',
        'Ol2', 'Plag', 'Cpx2', 'Plag2', 'Sp2', 'Kspar2', 'Grt2', 'Rhm2', 'Qtz2',
        'Opx2', 'Apa2', 'Fl', 'Liq2', 'Liq3', 'Liq4', 'Fsp', 'Fsp2'
    ]

    def sort_assemblage(assemblage_str):
        if assemblage_str == "None":
            return "None"
        parts = assemblage_str.split()
        def sort_key(phase):
            if phase in priority_order:
                return (0, priority_order.index(phase))
            return (1, phase)
        return " ".join(sorted(parts, key=sort_key))

    def get_assemblage_labels(df):
        phase_cols = [c for c in df.columns if 'mass_g' in c and '%' not in c and 'mole' not in c]
        labels = []
        for _, row in df.iterrows():
            active = [p[7:] for p in phase_cols if not np.isnan(row[p]) and row[p] > 0.0]
            if active:
                active = ['Fsp' if x == 'Plag10' else x for x in active]
                labels.append(sort_assemblage(" ".join(set(active))))
            else:
                labels.append("None")
        return labels

    # frame_kwargs maps kwarg name(s) → array of values; broadcast into per-frame dicts.
    lengths = [len(v) for v in frame_kwargs.values() if hasattr(v, '__len__')]
    n_frames = lengths[0] if lengths else 1
    per_frame = [
        {k: (v[i] if hasattr(v, '__len__') else v) for k, v in frame_kwargs.items()}
        for i in range(n_frames)
    ]

    # Pre-compute all frames upfront.
    precomputed = []
    for fkw in per_frame:
        precomputed.append(phaseDiagram_calc(**{**base_kwargs, **fkw}))

    # Build master phase→id mapping across all frames so colors/numbers are stable.
    all_assemblages = set()
    for df in precomputed:
        all_assemblages.update(a for a in get_assemblage_labels(df) if a != "None")

    master_phases = sorted(list(all_assemblages))
    phase_to_id = {phase: i for i, phase in enumerate(master_phases)}
    max_id = max(phase_to_id.values()) if phase_to_id else 0
    p_scale = {"bar": 1, "MPa": 0.1, "kbar": 0.001, "GPa": 0.0001}.get(P_units, 1)

    fig, axes = plt.subplots(1, 2, figsize=(10, 6), gridspec_kw={'width_ratios': [8, 2]})

    # Scale legend text so all entries fit regardless of how many phases exist.
    n_phases = max(len(master_phases), 1)
    fig_h_pts = fig.get_size_inches()[1] * fig.dpi * (72.0 / fig.dpi)  # figure height in pts
    legend_fontsize = min(9, max(4, int(fig_h_pts * 0.80 / n_phases)))
    legend_y_step = 1.0 / n_phases

    def _draw(ax_main, ax_legend, df, fkw):
        ax_main.cla()
        ax_legend.cla()
        ax_legend.axis("off")

        Results = df.copy()
        Results['Phase'] = get_assemblage_labels(Results)
        Results['PhaseNo.'] = Results['Phase'].map(phase_to_id)
        Results = Results.sort_values(['T_C', 'P_bar'])

        T_vals = np.unique(Results['T_C'])
        P_vals = np.unique(Results['P_bar'])
        grid = Results['PhaseNo.'].values.reshape((len(T_vals), len(P_vals)))

        T_plot = T_vals + 273.15 if T_units == "K" else T_vals
        P_plot = P_vals * p_scale

        ax_main.imshow(
            grid.T,
            extent=[T_plot.min(), T_plot.max(), P_plot.min(), P_plot.max()],
            cmap=cmap_name, vmin=0, vmax=max_id,
            zorder=2, aspect='auto', origin='lower'
        )

        title = ",  ".join(f"{k} = {v:.3g}" for k, v in fkw.items())
        ax_main.set_title(title, fontsize=10)
        ax_main.set_xlabel('Temperature ($\\degree$K)' if T_units == "K" else 'Temperature ($\\degree$C)')
        ylabel_map = {"MPa": "Pressure (MPa)", "kbar": "Pressure (kbar)", "GPa": "Pressure (GPa)"}
        ax_main.set_ylabel(ylabel_map.get(P_units, "Pressure (bar)"))

        if label:
            for phase_name, p_id in phase_to_id.items():
                subset = Results[Results['Phase'] == phase_name]
                if not subset.empty:
                    ax_main.text(
                        subset['T_C'].median(),
                        subset['P_bar'].median() * p_scale,
                        str(p_id), ha='center', va='center', fontsize=8
                    )

        # Draw legend from master mapping so it never changes between frames.
        for phase_name, p_id in phase_to_id.items():
            ax_legend.text(0.05, 1.0 - (p_id + 0.5) * legend_y_step,
                           f"{p_id}. {phase_name}",
                           fontsize=legend_fontsize, transform=ax_legend.transAxes, va='center')

    def _update(frame_idx):
        _draw(axes[0], axes[1], precomputed[frame_idx], per_frame[frame_idx])
        return axes

    _draw(axes[0], axes[1], precomputed[0], per_frame[0])

    return FuncAnimation(fig, _update, frames=len(precomputed), interval=interval, blit=False)
