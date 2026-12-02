import contextlib
import numpy as np
import pandas as pd
from petthermotools.GenFuncs import *
from petthermotools.GenFuncs import _ensure_julia_ready
from petthermotools.GenFuncs import _quiet_engine_output
from petthermotools.GenFuncs import _permanently_quiet_engine_output
from petthermotools.GenFuncs import _reset_comp_index
from petthermotools.core_config import MAX_WORKERS, resolve_cores
from petthermotools.Plotting import *
from petthermotools.MELTS import *
from petthermotools.Compositions import *
import multiprocessing
from multiprocessing import Queue
from multiprocessing import Process
import time
import sys
from tqdm.auto import tqdm, trange
from pathlib import Path

def AdiabaticDecompressionMelting(cores = MAX_WORKERS,
                                  Model = "pMELTS", bulk = "KLB-1", comp_lith_1 = None, 
                                  comp_lith_2 = None, comp_lith_3 = None, T_start_C = None, Tp_C = 1350, Tp_Method = None,
                                  P_start_bar = 30000, P_end_bar = 2000, dp_bar = 200, 
                                  P_path_bar = None, Frac = False, prop = None, 
                                  fO2_buffer = None, fO2_offset = None, Fe3Fet = None, MELTS_filter = True,
                                  quiet_engine = True):
    """
    Performs adiabatic decompression melting calculations simulating mantle upwelling 
    (e.g., beneath mid-ocean ridges or plumes) using MELTS, MAGEMin, or pyMelt.

    The function determines the phase equilibria and melt fraction along a user-defined 
    pressure path starting from a specified mantle potential temperature ($T_{\text{p}}$).

    Parameters
    ----------
    cores : int, optional
        Number of CPU cores to use for multiprocessing (currently mainly used as a placeholder 
        for future multi-simulation batch runs). Defaults to total available.
    Model : str, optional, default "pMELTS"
        Thermodynamic model. Options include MELTS variants ("MELTSv1.0.2", "pMELTS", etc.), 
        MAGEMin variants ("Green2025", "Weller2024"), or an empirical model "pyMelt".
    bulk : dict or str, optional, default "KLB-1"
        Bulk composition name (e.g., "KLB-1") or composition dictionary. 
    T_start_C : float, optional
        Temperature (°C) at the first pressure of the path. If given, it is used directly and
        `Tp_C` / `Tp_Method` are ignored.
    Tp_C : float or np.ndarray, optional, default 1350
        Mantle **potential temperature** ($T_{\text{p}}$) in °C. Only used when `T_start_C` is None.
    Tp_Method : str, optional, default None
        Method to calculate the **starting temperature** ($T_{\text{start}}$) on the adiabat
        at $P_{\text{start\\_bar}}$ from `Tp_C`. If None (MELTS models), the starting temperature is
        the one whose bulk entropy at $P_{\text{start\\_bar}}$ equals that of the subsolidus mantle at
        `Tp_C` and 1 bar (melt suppressed). If "pyMelt", it uses the `pyMelt` solid adiabat.
    P_start_bar, P_end_bar, dp_bar : float or array, optional
        Starting, ending, and step size pressures (in bar) for the adiabatic decompression path. 
        Defaults: 30000, 2000, and 200, respectively.
    P_path_bar : np.ndarray, optional
        User-specified pressure path (in bar). If provided, this overrides `P_start_bar`, 
        `P_end_bar`, and `dp_bar`.
    Frac : bool, optional, default False
        Placeholder for fractional melting implementation (currently not available).
    prop : list, optional
        Lithology proportions (fractions) for multi-lithology models (used by "pyMelt").
    fO2_buffer : {"FMQ", "NNO"}, optional
        Redox buffer for oxygen fugacity control.
    fO2_offset : float, optional
        Offset (log units) from the chosen $\text{f}\text{O}_2$ buffer.
    Fe3Fet : float, optional
        Initial $\text{Fe}^{3+}/\\Sigma\text{Fe}$ ratio for the bulk composition.
    MELTS_filter : bool, default True
        If True, applies a filter to oxide components to manage common MELTS calculation instability issues.
    quiet_engine : bool, optional
        If True (default), the MELTS engine's own progress text is suppressed for speed. Set to
        False to see its raw per-step output for debugging.

    Returns
    -------
    Results : dict
        A dictionary containing DataFrames for the system and phase compositions and properties along 
        the decompression path.

    Notes
    -----
    - Currently limited to single-lithology melting.
    - Normalizes output mass so that total initial mass = 1.

    Examples
    --------
    Run a single adiabatic decompression path from 3.0 GPa to 0.2 GPa:

    >>> results = AdiabaticDecompressionMelting(Model="pMELTS", bulk="KLB-1",
    ...                                        Tp_C=1350, P_start_bar=30000,
    ...                                        P_end_bar=2000, dp_bar=200)

    Run with an explicit pressure path:

    >>> import numpy as np
    >>> P_path = np.linspace(30000, 2000, 20)
    >>> results = AdiabaticDecompressionMelting(Model="pMELTS", comp_lith_1="KLB-1",
    ...                                        P_path_bar=P_path, Tp_C=1400)
    """
    cores = resolve_cores(cores)

    if Frac and "MELTS" not in Model:
        print('Fractional melting not yet enabled for the MAGEMin calculations.')

    Tp_C        = to_float(Tp_C)
    Tp_C        = check_array(Tp_C)
    T_start_C        = to_float(T_start_C)
    T_start_C        = check_array(T_start_C)

    P_path_bar = to_float(P_path_bar)
    P_start_bar= to_float(P_start_bar)
    P_end_bar  = to_float(P_end_bar)
    dp_bar     = to_float(dp_bar)

    Fe3Fet = to_float(Fe3Fet)
    fO2_offset = to_float(fO2_offset)

    P_path_bar = check_array(P_path_bar)
    P_start_bar= check_array(P_start_bar)
    P_end_bar  = check_array(P_end_bar)
    dp_bar     = check_array(dp_bar)

    Fe3Fet = check_array(Fe3Fet)
    fO2_offset = check_array(fO2_offset)

    s = None # placeholder for Tp calculation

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

    if bulk is not None and comp_lith_1 is None:
        comp_lith_1 = bulk
    comp_lith_1 = _reset_comp_index(comp_lith_1)

    if T_start_C is not None:
        Tp_C = None

    comp_1 = comp_check(comp_lith_1, Model, MELTS_filter, Fe3Fet)

    # place holders for when code is expanded to account for multi-lithology mantle
    if comp_lith_2 is not None:
        comp_2 = comp_check(comp_lith_2, Model, MELTS_filter, Fe3Fet)
    else:
        comp_2 = None

    if comp_lith_3 is not None:
        comp_3 = comp_check(comp_lith_3, Model, MELTS_filter, Fe3Fet)
    else:
        comp_3 = None


    # At present calculations only work for a single simulation - this represents a placeholder for when the code is expanded to account for multiple simulations
    One = 0
    if Model != "pyMelt":
        if type(comp_1) == pd.core.frame.DataFrame: # simplest scenario - one calculation per bulk composition imported
            A = len(comp_1['SiO2_Liq'])//cores
            B = len(comp_1['SiO2_Liq'])%cores
        if P_start_bar is not None and type(P_start_bar) == np.ndarray: #one calculation per P loaded
            A = len(P_start_bar)//cores
            B = len(P_start_bar)%cores
        elif Tp_C is not None and type(Tp_C) == np.ndarray: # one calculation per T loaded.
            A = len(Tp_C)//cores
            B = len(Tp_C)%cores

        else: # just one calculation
            One = 1
            A = 1
            B = 0
    else:
        if P_start_bar is not None and type(P_start_bar) == np.ndarray: #one calculation per P loaded
            A = len(P_start_bar)//cores
            B = len(P_start_bar)%cores
        elif Tp_C is not None and type(Tp_C) == np.ndarray: # one calculation per T loaded.
            A = len(Tp_C)//cores
            B = len(Tp_C)%cores

        else: # just one calculation
            One = 1
            A = 1
            B = 0

    Group = np.zeros(A) + cores
    if B > 0:
        Group = np.append(Group, B)

    qs = []
    q = Queue()

    # perform calculation if only 1 calculation is specified
    if One == 1:
        if "MELTS" in Model or "pyMelt" in Model:
            # A given T_start_C replaces the potential-temperature search entirely (Tp_C was set to
            # None above), so the search is only run when T_start_C is None.
            if T_start_C is None and Tp_Method == "pyMelt":
                try:
                    import pyMelt as m
                except ImportError:
                    raise RuntimeError('You havent installed pyMelt or there is an error when importing pyMelt. pyMelt is currently required to estimate the starting point for the melting calculations. Try running %pip install pyMelt')
            elif T_start_C is None:
                p = Process(target = s_search, args = (q,),
                            kwargs = {'Model': Model, 'comp': comp_1, 'Tp_C': Tp_C, 'quiet_engine': quiet_engine})
                p.start()

                try:
                    s = q.get(timeout=30)
                except:
                    p.terminate()
                    p.join(5)
                    raise Exception("Tp search failed. Use T_start_C instead.")
                p.join(5)

            p = Process(target = AdiabaticMelt, args = (q, 1),
                        kwargs = {'Model': Model, 'comp_1': comp_1, 'comp_2': comp_2, 'comp_3': comp_3,
                                'T_start_C': T_start_C, 'Tp_C': Tp_C, 'Tp_Method': Tp_Method, 'P_path_bar': P_path_bar,
                                'P_start_bar': P_start_bar, 'P_end_bar': P_end_bar, 'dp_bar': dp_bar,
                                'fO2_buffer': fO2_buffer, 'fO2_offset': fO2_offset, 'Frac': Frac, 'prop': prop, 's': s,
                                'quiet_engine': quiet_engine})

            p.start()
            try:
                ret = q.get(timeout = 600)
            except:
                ret = []

            TIMEOUT = 5
            start = time.time()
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

            if len(ret) > 0:
                Results, index = ret
                if Model != "pyMelt":
                    Results = stich(Results, Model = Model, Frac_liquid=Frac)

                    if Frac:
                        def _add_F(res):
                            F = res['mass_g']['liquid1_cumsum']/res['mass_g'].loc[0].sum()
                            res['All'] = res['All'].drop(columns='F', errors='ignore')
                            res['All'].insert(2, 'F', F)

                        if 'All' in Results.keys():
                            _add_F(Results)
                        else:
                            for r in Results.keys():
                                _add_F(Results[r])

                    # MELTS can fail part-way down the path (e.g. fractional melting at high Tp just
                    # after cpx-out); the steps done before the failure are returned, so say so.
                    P_final = P_path_bar[-1] if P_path_bar is not None else P_end_bar
                    if 'All' in Results.keys() and len(Results['All']) > 0 and P_final is not None:
                        P_last = Results['All']['P_bar'].iloc[-1]
                        if P_last > P_final + 1e-6:
                            print(f"Note: the calculation stopped at {P_last:.0f} bar, before the final pressure "
                                  f"({P_final:.0f} bar), because the MELTS engine failed to converge. "
                                  f"The results up to that point are returned.")


                    # make mass relative to 1 at the start of the model
                    # Tot = Results['mass_g'].sum(axis = 1)[0]
                    # Results['mass_frac'] = Results['mass_g']/Tot
                    # Results['All'].loc[:,Results['All'].columns.str.contains('mass_g_')] = Results['All'].loc[:,Results['All'].columns.str.contains('mass_g_')]/Tot
                return Results
            else:
                print("Note: the melting calculation failed and returned no results.")
                Results = {}
                return Results
        else:
            if T_start_C is None:
                if Tp_Method == "pyMelt":
                    try:
                        import pyMelt as m
                        Lithologies = {'KLB-1': m.lithologies.matthews.klb1(),
                                    'KG1': m.lithologies.matthews.kg1(),
                                    'G2': m.lithologies.matthews.eclogite(),
                                    'hz': m.lithologies.shorttle.harzburgite()}
                    except ImportError:
                        raise RuntimeError('You havent installed pyMelt or there is an error when importing pyMelt. pyMelt is currently required to estimate the starting point for the melting calculations.')

                    lz = m.lithologies.matthews.klb1()
                    mantle = m.mantle([lz], [1], ['Lz'])
                    T_start_C = mantle.adiabat(P_start_bar/10000.0, Tp_C)
                else:
                    T_start_C = None
        
            from juliacall import Main as jl
            

            comp_1['O'] = comp_1['Fe3Fet_Liq']*(((159.69/2)/71.844)*comp_1['FeOt_Liq'] - comp_1['FeOt_Liq'])

            if type(comp_1) == dict:
                comp_julia = jl.seval("Dict")(comp_1) 
            else:
                comp_new = comp_1.loc[0].to_dict()
                comp_julia = jl.seval("Dict")(comp_new)

            Output_jl = jl.MAGEMinCalc.AdiabaticDecompressionMelting(comp = comp_julia, P_start_kbar = P_start_bar/1000.0, 
                                                                P_end_kbar = P_end_bar/1000.0, dp_kbar = dp_bar/1000.0,
                                                                T_start_C = T_start_C, fo2_buffer = fO2_buffer, 
                                                                fo2_offset = fO2_offset, Model = Model, Tp_C = Tp_C)
            Results = dict(Output_jl)

            Results = stich(Results, Model = Model)

            # make mass relative to 1 at the start of the model
            # Tot = Results['mass_g'].sum(axis = 1)[0]
            # Results['mass_frac'] = Results['mass_g']/Tot
            # Results['All'].loc[:,Results['All'].columns.str.contains('mass_g_')] = Results['All'].loc[:,Results['All'].columns.str.contains('mass_g_')]/Tot

    return Results

def AdiabaticMelt(q, index, *, Model = None, comp_1 = None, comp_2 = None, comp_3 = None, Tp_Method = "pyMelt",
                  Tp_C = None, T_start_C = None, P_start_bar = None, P_end_bar = None, dp_bar = None, P_path_bar = None,
                  Frac = None, fO2_buffer = None, fO2_offset = None, prop = None, s = None, quiet_engine = True):
    '''
    Worker function to perform a single Adiabatic Decompression Melting (ADM) simulation.

    This function is intended to be run in a separate process by `AdiabaticDecompressionMelting`. 
    It interfaces with the specific model (MELTS, pyMelt, or MAGEMin) to calculate 
    the P-T-melt path.

    Parameters:
    ----------
    q : multiprocessing.Queue
        Output queue for sending back results.
    index : int
        Index of the calculation run (for batch runs) to aid in result indexing.
    Model : str, optional
        Thermodynamic model to use (e.g., "pMELTS", "pyMelt", "Green2025").
    comp_1, comp_2, comp_3 : dict or str, optional
        Bulk composition(s) for the lithologies.
    Tp_Method : str, default "pyMelt"
        Method for calculating the starting temperature on the adiabat.
    Tp_C : float, optional
        Mantle potential temperature ($T_{\text{p}}$) in °C.
    P_start_bar, P_end_bar, dp_bar : float, optional
        Starting, ending, and step size pressures (in bar).
    P_path_bar : np.ndarray, optional
        User-specified pressure path (in bar).
    Frac : bool, optional
        Placeholder for fractional melting implementation.
    fO2_buffer : str, optional
        Oxygen fugacity buffer.
    fO2_offset : float, optional
        Offset from the $\text{f}\text{O}_2$ buffer (log units).
    prop : list, optional
        Lithology proportions (used by "pyMelt" multi-lithology models).

    Returns:
    ----------
    None
        The function returns results via `q.put()`:
        `q.put([Results, index])`
        where `Results` is a dictionary of DataFrames containing the melt path data.
    '''
    Results = {}
    if "MELTS" in Model:
        try:
            if quiet_engine:
                _permanently_quiet_engine_output()   # one-way; see that function's own docstring
            Results = AdiabaticDecompressionMelting_MELTS(Model = Model, comp = comp_1, T_start_C = T_start_C, Tp_C = Tp_C, Tp_Method = Tp_Method,
                                                      P_path_bar = P_path_bar, P_start_bar = P_start_bar, P_end_bar = P_end_bar, dp_bar = dp_bar,
                                                      fO2_buffer = fO2_buffer, fO2_offset = fO2_offset, s = s, Frac = Frac)
            q.put([Results, index])
        except:
            q.put([])

        return
    
    elif Model == "pyMelt":
        try:
            import pyMelt as m
            Lithologies = {'KLB-1': m.lithologies.matthews.klb1(),
                        'KG1': m.lithologies.matthews.kg1(),
                        'G2': m.lithologies.matthews.eclogite(),
                        'hz': m.lithologies.shorttle.harzburgite()}
        except ImportError:
            raise RuntimeError('You havent installed pyMelt or there is an error when importing pyMelt. pyMelt is currently required to estimate the starting point for the melting calculations.')

        lith_1 = Lithologies[comp_1]

        if prop is None:
            mantle = m.mantle([lith_1],[1],[comp_1])
            column = mantle.adiabaticMelt(Tp_C, Pstart = P_start_bar/10000, Pend = P_end_bar/10000, dP = -dp_bar/10000)
            Results['All'] = pd.DataFrame(data = np.zeros((len(column.P), 3)), columns = ['T_C', 'P_bar', 'mass_g_Liq'])
            Results['All']['T_C'] = column.T
            Results['All']['P_bar'] = column.P*10000
            Results['All']['mass_g_Liq'] = column.F
        
        if prop is not None:
            if type(prop) == float or type(prop) == int:
                mantle = m.mantle([lith_1],[1],[comp_1])
                column = mantle.adiabaticMelt(Tp_C, Pstart = P_start_bar/10000, Pend = P_end_bar/10000, dP = -dp_bar/10000)
                Results['All'] = pd.DataFrame(data = np.zeros((len(column.P), 3)), columns = ['T_C', 'P_bar', 'mass_Liq'])
                Results['All']['T_C'] = column.T
                Results['All']['P_bar'] = column.P*10000
                Results['All']['mass_g_Liq'] = column.F
            else:
                if len(prop) == 2:
                    lith_2 = Lithologies[comp_2]

                    mantle = m.mantle([lith_1, lith_2], [prop[0], prop[1]], [comp_1, comp_2])
                    column = mantle.adiabaticMelt(Tp_C, Pstart = P_start_bar/10000, Pend = P_end_bar/10000, dP = -dp_bar/10000)
                    Results['All'] = pd.DataFrame(data = np.zeros((len(column.P), 5)), columns = ['T_C', 'P_bar', 'mass_g_Liq_tot',
                                                                                                  'mass_g_Liq_'+comp_1,
                                                                                                  'mass_g_Liq_'+comp_2])
                    Results['All']['T_C'] = column.T
                    Results['All']['P_bar'] = column.P*10000
                    Results['All']['mass_g_Liq_tot'] = column.F
                    Results['All']['mass_g_Liq_'+comp_1] = column.lithologies[comp_1].F
                    Results['All']['mass_g_Liq_'+comp_2] = column.lithologies[comp_2].F

                if len(prop) == 3:
                    lith_2 = Lithologies[comp_2]
                    lith_3 = Lithologies[comp_3]
                        
                    mantle = m.mantle([lith_1, lith_2, lith_3], [prop[0], prop[1], prop[2]], [comp_1, comp_2, comp_3])
                    column = mantle.adiabaticMelt(Tp_C, Pstart = P_start_bar/10000, Pend = P_end_bar/10000, dP = -dp_bar/10000)
                    Results['All'] = pd.DataFrame(data = np.zeros((len(column.P), 6)), columns = ['T_C', 'P_bar', 'mass_g_Liq_tot',
                                                                                                  'mass_g_Liq_'+comp_1,
                                                                                                  'mass_g_Liq_'+comp_2,
                                                                                                  'mass_g_Liq_'+comp_3])
                    Results['All']['T_C'] = column.T
                    Results['All']['P_bar'] = column.P*10000
                    Results['All']['mass_g_Liq_tot'] = column.F
                    Results['All']['mass_g_Liq_'+comp_1] = column.lithologies[comp_1].F
                    Results['All']['mass_g_Liq_'+comp_2] = column.lithologies[comp_2].F
                    Results['All']['mass_g_Liq_'+comp_3] = column.lithologies[comp_3].F
        
        q.put([Results, index])
        return

    else:
        if Tp_Method == "pyMelt":
            try:
                import pyMelt as m
                Lithologies = {'KLB-1': m.lithologies.matthews.klb1(),
                            'KG1': m.lithologies.matthews.kg1(),
                            'G2': m.lithologies.matthews.eclogite(),
                            'hz': m.lithologies.shorttle.harzburgite()}
            except ImportError:
                raise RuntimeError('You havent installed pyMelt or there is an error when importing pyMelt. pyMelt is currently required to estimate the starting point for the melting calculations.')

        
            lz = m.lithologies.matthews.klb1()
            mantle = m.mantle([lz], [1], ['Lz'])
            T_start_C = mantle.adiabat(P_start_bar/10000.0, Tp_C)
        else:
            T_start_C = None

        from juliacall import Main as jl, convert as jlconvert
        # env_dir = Path.home() / ".petthermotools_julia_env"
        # jl_env_path = env_dir.as_posix()


        # jl.seval("using MAGEMinCalc")

        comp_1['O'] = comp_1['Fe3Fet_Liq']*(((159.69/2)/71.844)*comp_1['FeOt_Liq'] - comp_1['FeOt_Liq'])

        if type(comp_1) == dict:
            comp_julia = jl.seval("Dict")(comp_1) 
        else:
            comp_new = comp_1.loc[0].to_dict()
            comp_julia = jl.seval("Dict")(comp_new)

        Output_jl = jl.MAGEMinCalc.AdiabaticDecompressionMelting(comp = comp_julia, P_start_kbar = P_start_bar/1000.0, 
                                                              P_end_kbar = P_end_bar/1000.0, dp_kbar = dp_bar/1000.0,
                                                              T_start_C = T_start_C, fo2_buffer = fO2_buffer, 
                                                              fo2_offset = fO2_offset, Model = Model, Tp_C = Tp_C)
        Results = dict(Output_jl)
        # Results = stich(Results, Model = Model)
        
        q.put([Results, index])
        return
        

