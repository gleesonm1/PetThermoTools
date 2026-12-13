"""
Code that runs inside the spawned MELTS worker processes of phaseDiagram_calc (MELTS models).

Kept apart from PhaseDiagrams.py and Liq.py so that a worker imports only numpy, pandas, MELTS.py
and GenFuncs.py (not matplotlib, scipy, the plotting/path/trace modules): a spawned process re-imports
whatever module its task function lives in, and on macOS/Windows that import is most of a worker's
start-up time. Together with the lazy package namespace in worker processes (__init__.py), a worker
starts in about half the time of one that imports the whole package.
"""
import numpy as np


def _result_signature(Results):
    """Phase names plus every phase's mass from one equilibrate_MELTS result, or None for a
    single-phase result (an all-liquid result legitimately repeats at different T/P: 100 g of
    liquid with the bulk composition). Masses only: a stalled solve still nudges trace
    components (e.g. Cr2O3 in the liquid), but leaves phase masses within ~1e-8 relative."""
    phases = sorted(k[:-5] for k in Results if k.endswith('_prop') and k[:-5] in Results
                    and Results[k]['mass'].iloc[0] > 0)
    if len(phases) < 2:
        return None
    return tuple(phases), np.array([Results[p + '_prop']['mass'].iloc[0] for p in phases], dtype=float)


def _repeats_signature(sig, sig0):
    """True if result signature `sig` repeats `sig0` (same phases, same masses to 1e-6): the
    engine stalled, when the two results are for different T, P or bulk (see Liq._check_not_stalled)."""
    return (sig is not None and sig0 is not None and sig[0] == sig0[0] and len(sig[1]) == len(sig0[1])
            and np.allclose(sig[1], sig0[1], rtol=1e-6, atol=1e-8))


def _bulk_list_from_comp(comp):
    """Same comp-dict -> normalised 19-element MELTS bulk list conversion
    as equilibrate_MELTS's own (MELTS.py) -- duplicated here (not
    imported) because it's two lines and the alternative is a shared
    helper neither function currently has; see GenFuncs/MAINTENANCE_NOTES
    for that as a flagged future refactor, not done here."""
    if type(comp) == list:
        bulk = comp.copy()
    else:
        bulk = [comp['SiO2_Liq'], comp['TiO2_Liq'], comp['Al2O3_Liq'],
                comp['Fe3Fet_Liq']*((159.69/2)/71.844)*comp['FeOt_Liq'], comp['Cr2O3_Liq'],
                (1 - comp['Fe3Fet_Liq'])*comp['FeOt_Liq'], comp['MnO_Liq'], comp['MgO_Liq'], 0.0, 0.0,
                comp['CaO_Liq'], comp['Na2O_Liq'], comp['K2O_Liq'], comp['P2O5_Liq'], comp['H2O_Liq'],
                comp['CO2_Liq'], 0.0, 0.0, 0.0]
    return list(100*np.array(bulk)/np.sum(bulk))


_PHASE_DIAGRAM_DEFAULT_SUPPRESS = ("rutile", "tridymite")   # what equilibrate_MELTS suppresses for Suppress=None


def _apply_suppress_to_node(node, Suppress, T_C, P_bar):
    """Suppress phases on `node` once, the way equilibrate_MELTS does on every call (Suppress=None
    -> rutile and tridymite; "All" -> every phase saturated at T+500 C except fluid/water; a list ->
    those phases). Nodes made from `node` with addNodeAfter() inherit the setting."""
    if Suppress is None:
        Suppress = _PHASE_DIAGRAM_DEFAULT_SUPPRESS
    if isinstance(Suppress, str) and Suppress == "All":
        node.engine.pressure = P_bar
        node.engine.temperature = T_C + 500
        Suppress = [p for p in node.engine.calcSaturationState() if p not in ("fluid", "water")]
    elif isinstance(Suppress, str):
        Suppress = [Suppress]
    for p in Suppress:
        node.engine.setSystemProperties("Suppress", p)


def _isobar_chain_task(q, segment, *, Model, comp, fO2_buffer=None, Suppress=None, quiet_engine=True,
                       max_step_up=None):
    """run_tasks worker for phaseDiagram_calc: walk one chain of points on ONE engine.

    segment = (segment_id, ((row, T_C, P_bar, fO2_offset), ...)): the points in the order to solve
    them (PhaseDiagrams._isobar_segments: adjacent isobars, on a regular grid alternately
    hot->cold and cold->hot). Each point is hopped off the previous point's solved node, so it
    starts from its neighbour's equilibrium.

    Stops early, before a point more than `max_step_up` degrees hotter than the previous point
    when the previous point has no liquid; the caller solves the rest of the chain in a new
    process. From a melt-free state 300-600 C colder, pMELTS put KLB-1 at 1800 C into
    Cpx + Ol + Sp with no liquid (2026-12-12). Hopping off an older (hotter) node, or a new
    MELTSdynamic in the same process, does not avoid that -- the C library keeps the last solved
    state per process -- but a new process does. (Restarting before every big step up, melt or
    not, was 2-3x slower in refine and no more accurate.)

    Every point is reported (q.put) as soon as it is solved, so a failure loses only the point in
    flight. Raises on a non-converged point, or on a stalled one (the previous point's phase masses
    returned unchanged, see Liq._check_not_stalled); the caller skips that point and solves the
    rest of the chain in a new process."""
    from meltsdynamic import MELTSdynamic
    from petthermotools.GenFuncs import _permanently_quiet_engine_output
    from petthermotools.MELTS import _MODEL_CODES, equilibrate_MELTS

    if quiet_engine:
        _permanently_quiet_engine_output()   # before MELTSdynamic() is constructed
    _seg_id, points = segment
    node = MELTSdynamic(_MODEL_CODES.get(Model, 1))
    node.engine.setSystemProperties("Output", "none")   # no *_tbl.txt files in the working directory
    node.engine.setBulkComposition(_bulk_list_from_comp(comp))
    _row, T0, P0, _off = points[0]
    _apply_suppress_to_node(node, Suppress, T0, P0)

    last_sig, last_TP, last_liquid = None, None, True
    for row, T_C, P_bar, fO2_offset in points:
        if (max_step_up is not None and last_TP is not None and not last_liquid
                and T_C - last_TP[0] > max_step_up):
            return                     # a big step up from a melt-free point: the rest goes to a new process
        node = node.addNodeAfter()
        Results, _affinity = equilibrate_MELTS(Model=Model, comp=comp, T_C=T_C, P_bar=P_bar,
                                               fO2_buffer=fO2_buffer, fO2_offset=fO2_offset,
                                               melts=node, Affinity=False,
                                               skip_bulk_update=True, skip_suppress=True)
        if not Results:
            raise RuntimeError(f"equilibrate_MELTS did not converge at P={P_bar} bar, T={T_C} C")
        sig = _result_signature(Results)
        if (T_C, P_bar) != last_TP and _repeats_signature(sig, last_sig):
            raise RuntimeError(f"equilibrate_MELTS returned the previous point's state unchanged at "
                               f"P={P_bar} bar, T={T_C} C -- the engine stalled; not a valid equilibrium")
        last_sig, last_TP = sig, (T_C, P_bar)
        last_liquid = 'liquid1_prop' in Results and Results['liquid1_prop']['mass'].iloc[0] > 0
        q.put([Results, row])
