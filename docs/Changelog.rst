================================================
Change Log
================================================

Version 1.3.12 (Dec 2026)
====================================
phaseDiagram_calc with a MAGEMin model (Green2025, Weller2024) no longer needs ptt.activate_petthermotools_env(): the grid points are solved with MAGEMinCalc's equilibrate in the main Julia session, spread over Julia's threads, so no Julia worker processes are started (the slow step on Windows). On a 21 x 21 basalt grid (Mac, 4 cores) the results are identical to the previous method and the calculation takes about as long (11-21 s), without the activation step. Points MAGEMin reports as not converged, or that are missing from its output, are kept with NaN values. A single fO2_offset only.
MAGEMin crystallisation and melting paths now calculate the Fe3+ oxygen with an Fe2O3 molar mass of 159.69 (previously 159.59), as the rest of PetThermoTools does; results change slightly (e.g. a median change of 0.05 g in phase masses on a 21 x 21 phase diagram, none with an fO2 buffer).
Requires MAGEMinCalc v0.7.0 with MAGEMin_C 2.4.6 (previously 2.2.6); run ptt.update_MAGEMinCalc(). MAGEMin calculations are about 3x faster. Phase equilibria are essentially unchanged (median change in phase masses 0.003 g, liquid compositions within 0.03 wt%, the same liquidus temperatures), but MAGEMin_C 2.4.6 calculates the thermodynamic properties of solution phases from their full Gibbs energy: entropies change (system +3%, liquid +8-9%, olivine -13%), so adiabatic decompression melting (AdiabaticDecompressionMelting) gives temperatures 5-10 C lower and about 18% less melt for the same Tp; thermal expansivities ('alpha_1/K') are about 9x larger (MAGEMin_C 2.2.6 divided them by an extra factor of 10); liquid densities are about 2% higher. Per-phase heat capacities ('Cp_J/(kg.K^2)_...') are still given per kg (MAGEMinCalc converts MAGEMin_C's new per-mole-of-oxides values). Known issue: with an fO2 buffer, MAGEMin_C 2.4.6's system heat capacity ('cp_J/kg/K') is about 9% lower than the mass-weighted sum of the phases' values.
Clinopyroxene labels are now the same for every model (MELTS and MAGEMin) and every row of a result: when two clinopyroxenes coexist, Cpx is the higher-CaO one (augite) and Cpx2 the lower-CaO one (e.g. pigeonite); a clinopyroxene on its own is always Cpx. Previously the order followed the engine's output and Cpx was the low-Ca pyroxene in some MELTS results, and, with MAGEMin_C 2.4.6, in some MAGEMin results. When three coexist, the two most like the preceding Cpx and Cpx2 keep those labels and the least similar becomes Cpx3. Only labels change: values are swapped between the Cpx and Cpx2 columns where needed.
MAGEMin phase diagrams no longer show a PetThermoTools progress bar as well as MAGEMin_C's own.

Version 1.3.11 (Dec 2026)
====================================
The nGibbs models ("nMELTSv1.0.2", "nMELTSv1.2.0", with or without "NoProp") now use nGibbs 1.0. Each model is downloaded from Hugging Face the first time it is used (MELTS102 about 143 MB, MELTS120 about 78 MB), and only the model a calculation asks for is downloaded and loaded. An older nGibbs gives an error at the first nGibbs calculation; update it with pip install --upgrade ngibbs.
The thermodynamic properties of the nGibbs models with properties can now come from either 'alphaMELTS' (the default; alphaMELTS' calcPhaseProperties on the nGibbs assemblages) or 'internal' (nGibbs' own MELTS equations of state, calculated with the assemblage; alphaMELTS not needed). Choose for a session with petthermotools.nGibbs_bridge.NGIBBS_PROP_ENGINE = 'internal'.
phaseDiagram_calc has a new calculation method for the MELTS models. The grid is split into chains of adjacent isobars, one per core; each chain is solved on one MELTS engine, walking its isobars alternately from high to low and low to high temperature, so every point starts from its neighbour's solution. Before any rise of more than one temperature step from a point with no melt, the chain continues in a new process: MELTS keeps its last solution per process, and a large jump up in temperature from a melt-free state can converge to a solid assemblage above the liquidus. In tests on six bulk compositions (basalt, G2, KG1, KLB-1, gabbro, hydrous rhyolite; 21 x 21 grids, 4 cores) it was 1.4-700x faster than the previous method on five of them (1 s slower on the basalt), left no failed points, and gave the same result on every run. The previous method left 1-5 failed points on five of the six. Wrong assemblages (a higher-energy result than the best one found) fell from 3 to 0 on KG1 and 1 to 0 on KLB-1, but remain near the solidus of the hydrous rhyolite (19 points with both methods; 10 with recheck=True). Points that fail are solved once more on a fresh engine (retry=True). New options: timeout, retry, recheck (re-solve points on assemblage boundaries with a fresh engine and keep the lower-energy result; about 10x slower, worth using for hydrous, near-solidus diagrams) and isobars_per_chain. Points that never converge are now kept with NaN values (previously zeros). MAGEMin and nGibbs models are unchanged.
phaseDiagram_refine uses the new phaseDiagram_calc for its new points, and chooses which points to calculate or interpolate much faster (the same points and values as before; e.g. 0.3 s instead of 19 s for the second refine pass of a 31 x 21 grid). It also no longer fails when no point can be interpolated.
The previous functions are available for one release as phaseDiagram_calc_v1 and phaseDiagram_refine_v1. phaseDiagram_calc_v2 and phaseDiagram_refine_v2 are now other names for phaseDiagram_calc and phaseDiagram_refine.
Fixed phaseDiagram_calc_v1 (and so phaseDiagram_calc with MAGEMin models) failing when the grid is given as T_min_C/T_max_C/T_num or P_min_bar/P_max_bar/P_num.
A worker process that is stopped part-way through sending a result (after a timeout) can no longer leave the whole calculation waiting forever; worker processes also start faster.
Fixed batch calculations (equilibrate_multi, findLiq_multi, saturation_pressure, multi_path, phaseDiagram_calc, ...) occasionally stopping with "BrokenPipeError: [WinError 109] The pipe has been ended" on Windows, when a worker process finished at the same moment the calculation was checking on it.
Fixed phase densities ('rho_kg/m^3') from the nGibbs models with properties (e.g. "nMELTSv1.0.2", prop_engine='alphaMELTS'), which were 100x too low: alphaMELTS' calcPhaseProperties returns density as 10 x g/cm^3, and it was stored unconverted. Densities are now calculated from each phase's mass and volume. supCalc now also returns 'rho_kg/m^3' (the existing 'rho' is unchanged, in alphaMELTS' 10 x g/cm^3). Known issue: with alphaMELTS 2.3.1, nGibbs liquid properties from the alphaMELTS route are NaN and the bulk 'Conditions' totals leave the liquid out (to be fixed with alphaMELTS 2.3.2); prop_engine='internal' does not have this problem.
Fixed make_grid_variables_from_phase_diagram putting values in the wrong grid cells, without an error, unless the results were sorted by temperature then pressure and the grid was square (nGibbs phase diagrams are sorted by pressure). Each result is now placed by its own T and P, in any order; missing grid points are NaN.
phaseDiagram_calc with an nGibbs model now prints a message when the requested grid has fewer than 100 temperatures or pressures and is increased to the nGibbs minimum of 100 x 100.

Version 1.3.10 (Dec 2026)
====================================
Fixed a bug in calc_trace_conc when it was given the results of several fractional calculations at once (e.g. isobaric_crystallisation with a list of pressures and Frac_solid=True, or the trace_params keyword with several runs): each run started from the final melt composition of the previous run, instead of from the initial concentrations supplied. Each run now starts from initial_conc, and gives the same result as running it on its own. Single calculations, and batch (non-fractional) calculations, were not affected.

Version 1.3.9 (Dec 2026)
====================================
AdiabaticDecompressionMelting: T_start_C now works as intended. If it is given, the calculation starts at that temperature and Tp_C is ignored; previously the starting temperature was always calculated from Tp_C.
AdiabaticDecompressionMelting: more robust search for the starting temperature from Tp_C with the MELTS models. The previous search only looked above Tp_C, so at high potential temperatures (where the mantle is already partly molten at the starting pressure and the correct starting temperature is below Tp_C) it returned the wrong temperature or failed, and no results were returned. If no starting temperature can be found, a clear error now suggests using T_start_C instead.
AdiabaticDecompressionMelting: if the MELTS engine fails part way through a calculation (e.g. fractional melting at high potential temperatures), the results up to that point are now returned, with a note giving the pressure at which the calculation stopped, instead of no results at all.

Version 1.3.8 (Nov 2026)
====================================
AdiabaticDecompressionMelting with Frac=True now adds the cumulative melt fraction, F, to Results['All'].
saturation_pressure, when solving for both pressure and liquidus temperature (T_init_C), now returns the composition of the fluid (X_H2O and X_CO2) at the saturation pressure; previously these were always NaN.
Composition DataFrames with an index other than 0, 1, 2, ... (for example after filtering rows) are now handled correctly by the calculation functions: the index is reset for the calculation and a note is printed.
multi_path and the crystallisation wrapper functions now raise a clear error if no starting temperature is given and find_liquidus is not True, instead of failing inside each calculation. The warning about zero H2O in MELTS calculations is now a normal Python warning rather than an error. Updated multi_path docstring.

Version 1.3.7 (Nov 2026)
====================================
New trace_params keyword on multi_path and all of the crystallisation and decompression wrapper functions (isobaric_crystallisation, isochoric_crystallisation, polybaric_crystallisation_path, polybaric_crystallisation_onestep, isothermal_decompression, isentropic_decompression, ...): runs the trace element engine on the results of the calculation, e.g. trace_params = {'initial_conc': {'Ni': 250.0}, 'partition_models': {'ol': 'Beattie1991'}}. The function then returns (Results, trace_conc, trace_d).
New calc_accumulated_melt function (ptt.calc_accumulated_melt): calculates the trace element composition of the accumulated (pooled) melt from a fractional melting calculation.
New plot_ree function (ptt.plot_ree): chondrite-normalised (CI, McDonough & Sun, 1995) REE diagrams, one line per row.

Version 1.3.6 (Nov 2026)
====================================
Fixed MELTS calculations failing on Windows with "OSError: [WinError 1] Incorrect function" when Python is run from a console (e.g. a terminal), caused by the suppression of the MELTS engine's own output in the worker processes.

Version 1.3.5 (Nov 2026)
====================================
ptt.activate_petthermotools_env() now prints the installed versions of MAGEMinCalc and MAGEMin_C.

Version 1.3.4 (Nov 2026)
====================================
The trace element engine now loads with ``import petthermotools as ptt``: it is available as ``ptt.te`` (e.g. ``ptt.te.calc_trace_conc``, ``ptt.te.coeffs``), and the main functions are also available directly (``ptt.calc_trace_conc``, ``ptt.show_trace_models``, ``ptt.show_trace_citations``, ``ptt.PxTraceElementCalculator``, ``ptt.OlTraceElementCalculator``, ``ptt.GrtTraceElementCalculator``). The separate ``from petthermotools.trace_engine import trace_engine as te`` import still works.
te.show_models() and te.show_citations() are renamed show_trace_models() and show_trace_citations(), so their purpose is clear at the top level of ptt. The old names still work with ``te.``.

Version 1.3.1 (Nov 2026)
====================================
Trace element engine (beta): new composition-dependent partitioning models for low-Ca pyroxene after Sun & Liang (2013) ("Sun2013"), olivine REE + Y after Sun & Liang (2014) ("Sun2014") and garnet after Sun & Liang (2013) ("Sun2013", passed as partition_models={"garnet": "Sun2013"}), each checked against the authors' own calculators. The olivine model from v1.3.0 is registered as "Beattie1991" (the v1.3.0 notes incorrectly called it "Beattie1993").
New te.show_models() and te.show_citations() list the available partitioning models for each phase, with short notes on each model and the references to cite.
Sun2012 now uses the same Avogadro constant and unrounded coefficients as the authors' calculator, so clinopyroxene partition coefficients may shift very slightly compared with v1.3.0. Wood1997 no longer prints numpy RuntimeWarnings for rows without a pyroxene.
Fractional melting (Frac=True) is now enabled in AdiabaticDecompressionMelting for the MELTS models: melt is removed at each step, and the cumulative extracted melt is reported (mass_g column liquid1_cumsum). calc_trace_conc recognises these results and carries the residue's trace element concentrations from one step to the next, so incompatible elements are correctly depleted in later melts. Fractional melting is not yet available for MAGEMin models (a message is printed if requested).
AdiabaticDecompressionMelting no longer rescales the mass_g_ columns of Results['All'] to fractions of the starting mass, and no longer returns Results['mass_frac']; masses are now reported in grams (the starting system is 100 g), consistent with the other calculation functions.
New MgO_limit keyword on multi_path and the crystallisation wrapper functions (isobaric_crystallisation, isochoric_crystallisation, polybaric_crystallisation_path, polybaric_crystallisation_onestep): ends a calculation once the MgO content of the liquid (wt%) falls below this value. MELTS models only; ignored with a warning for MAGEMin models.

Version 1.3.0 (Nov 2026)
====================================
Beta release of the trace element engine (petthermotools.trace_engine). calc_trace_conc calculates trace element concentrations in the liquid and in each phase along the output of crystallisation or melting calculations (e.g. isobaric_crystallisation, AdiabaticDecompressionMelting), using either a built-in set of partition coefficients (D_Gibson_2010), your own coefficients supplied as a dictionary, or composition-dependent partitioning models for specific phases.
Composition-dependent models included in this beta: clinopyroxene REE + Y partitioning after Sun & Liang (2012) ("Sun2012", checked against the authors' own spreadsheet calculator) and Wood & Blundy (1997) ("Wood1997"), and olivine partitioning after Beattie (1993) ("Beattie1993").
Load it with: from petthermotools.trace_engine import trace_engine as te. As a beta, function names and options may still change in future releases; please report any problems.

Version 1.2.3 (Oct 2026)
====================================
multi_path, equilibrate_multi, findLiq_multi and saturation_pressure now use a more robust calculation engine by default. The previous implementation could reuse a MELTS engine's internal state between unrelated rows of a batch, which was found to occasionally produce silently incorrect results (confirmed in roughly 1 in 8 runs at the scale tested for multi_path); every row now always starts from a freshly initialised engine unless you explicitly ask for reuse.
As part of this change, a stuck or crashed calculation within a batch is now handled individually, instead of the whole batch/round waiting on or being discarded by it, and stray worker processes left behind after a crashed or interrupted calculation are now properly cleaned up rather than lingering in the background.
multi_path now reports the timeout being used at the start of a calculation, and gives a clearer breakdown at the end (completed / returned partial results after a crash / returned partial results after timing out / returned no results) instead of a single success/fail count that could under-report calculations that actually returned usable partial results.
Fixed a bug where multi_path, equilibrate_multi, findLiq_multi and saturation_pressure could silently produce incorrect or incomplete results when a pandas Series (e.g. a DataFrame column, such as T_C=data['Temperature']) was passed directly for T_C/P_bar, rather than a plain number, list, or numpy array.
Faster result assembly for large batch calculations.

Version 1.2.2 (Oct 2026)
====================================
Fixed a Julia package conflict (Parsers.jl) that could prevent MAGEMin calculations from running at all on a fresh install, including via a Julia environment used internally by juliacall that install_MAGEMinCalc()/update_MAGEMinCalc() could not reach directly.
install_MAGEMinCalc() and update_MAGEMinCalc() now warn if they are about to overwrite a local development version of MAGEMinCalc, and their docstrings now explain that the Julia environment they manage is shared by every Python environment on your machine, not created separately for each one.

Version 1.2.1 (Oct 2026)
====================================
findLiq_multi rebuilt on a faster, more robust calculation engine: better reliability at scale, a progress bar, and support for MAGEMin models (previously unavailable for findLiq_multi).
Fixed the MELTS engine's own startup banner and status text (e.g. "alphaMELTS for Python version...", "Setting calculation mode to...") leaking into notebook output during batch calculations (equilibrate_multi, findCO2_multi, multi_path, saturation_pressure, and others).
The cores argument on the parallel calculation functions now also accepts 'performance' (the default, performance cores only) or 'all' (every logical core); invalid values now raise a clear error instead of being silently misused.

Version 1.2.0 (Oct 2026)
====================================
New quiet_engine keyword (default True) on multi_path, the crystallisation/decompression wrapper functions, equilibrate_multi, findCO2_multi, findLiq_multi, supCalc, mineral_cosaturation, saturation_pressure, phaseDiagram_calc and AdiabaticDecompressionMelting: suppresses the MELTS engine's console output for a sizeable speed-up in batch calculations. Set quiet_engine=False to see the raw engine output for debugging.
Faster package import: the nGibbs/torch dependency is now only loaded the first time an nGibbs model is actually used.
Repeated import banner messages (e.g. "alphaMELTS for Python files successfully located") no longer print once per worker process during a batch calculation.
Fixed a crash (IndexError) that could occur in later retry rounds of large phaseDiagram_calc calculations.
Fixed the Fe2O3 molar mass used throughout the package (159.59 -> 159.69 g/mol); results shift slightly, mostly by less than 1e-3 relative.
Progress bars no longer require ipywidgets to be installed.
Fixed a Julia package precompilation failure (WeakRefStrings/Parsers version conflict) that could occur in ptt.install_MAGEMinCalc() / ptt.update_MAGEMinCalc(); installation failures now raise immediately rather than only showing up later when the environment is first used.
findSatPressure and findSatPressure_multi now raise a DeprecationWarning pointing to saturation_pressure().

Version 1.1.9 (Sept 2026)
====================================
Fixed bug that was appearing for fluid saturated models.

Version 1.1.6 (Aug 2026)
====================================
Updated installation script to automatically download alphaMELTS v2.3.2 files.

Version 1.1.4 (Jun 2026)
====================================
Improved version control for julia installation

Version 1.1.3 (Jun 2026)
====================================
Change to Python-Julia conection to allow better integration when performing multiple MAGEMin calculations.

Version 1.1.2 (Jun 2026)
====================================
Pre-release of nGibbs included in package for Volcali workshop

Version 1.0.0 (Jun 2026)
====================================
Full release to accompany publication of manuscript in Volcanica
Includes fix to potential temperature search when using pMELTS (can set Tp as input to melting calcs)

Version 0.4.0 (March 2026)
====================================
Major update to MAGEMinCalc. Please run ptt.update_MAGEMinCalc().
Change to how calculations in MAGEMin are called. 
Ability to specify a starting temperature (rather than a potential temperatue for melting calculations).

Version 0.3.22 (March 2026)
====================================
Update to MAGEMinCalc. Please run ptt.update_MAGEMinCalc()
Fix to minor bug with equilibrium crystallization calcs in MAGEMinCalc.

Version 0.3.22 (March 2026)
====================================
Major update to the way path calculations are computed, allowing the results of partial calculations to be returned. Influences phase diagram and barometry calculations as well. 
Should also lead to a small speed improvement due to a move away from Pandas
Code compatible with Pandas v3.

Version 0.3.21 (February 2026)
====================================
Update to harker plotting function to fix bug with individual models

Version 0.3.20 (January 2026)
====================================
Automatic detection of parallelization based on number of performance cores (rather than total logical processors).
Added examples for saving results to ReadTheDocs.

Version 0.3.16 (January 2026)
====================================
Update to import messages and identification of potential memory issues when using julia

Version 0.3.12 (January 2026)
====================================
Relabelling of T_Liq to T_Liq_C in saturation pressure outputs

Version 0.3.11 (January 2026)
====================================
Fix the no solution issue for solubility calculations

Version 0.3.10 (January 2026)
====================================
Updated installation routine for julia packages

Version 0.3.9 (January 2026)
====================================
Replace zeros with nans in saturation pressure calculations

Version 0.3.8 (January 2026)
====================================
Implement of new installation routine for MAGEMinCalc via Victor.

Version 0.3.7 (January 2026)
====================================
Small update to PyPI distribution to fix error in distribution of v0.3.6

Version 0.3.6 (January 2026)
====================================
Added new plotting options for phase abundance (ptt.phase_mass_comparison())

Version 0.3.4 (January 2026)
====================================
Fix minor bug in harker plots
Allow lists as inputs to most function key word arguments (e.g., P_bar etc.)
Added Fe redox to labeling
Add "Phase List" as a column header in outputs
Ensure consistent coloration when making multiple plots of phase abundance.

Version 0.3.2 (December 2025)
====================================
Updated installation functions for more streamlined installation process.

Version 0.3.0 (December 2025)
====================================
Update to the documentation of all functions. 
Units now included for all outputs and consistency in outputs between alphaMELTS and MAGEMin calculations.
Update MAGEMinCalc to v0.5.2 - use  `ptt.update_MAGEMinCalc()` function.

Version 0.2.55 (November 2025)
====================================
Outputs between MELTS and MAGEMin calculations are now consistent and indicated with correct units.
Update MAGEMinCalc to v0.5.1 - use `ptt.update_MAGEMinCalc()` function

Version 0.2.49 (October 2025)
====================================
In all notebooks ptt must now be imported as `import petthermotools`, `import PetThermoTools` is depreciated.
Major update to MAGEMinCalc - please use v0.5.0 and MAGEMin_C v2.0.6.
Phase Diagram code has better optimization and should have less calculation time
More plotting options added.

Version 0.2.40 (August 2025)
====================================
Adding melting calculations to MAGEMinCalc extension - works with MAGEMin_C up to v1.9.6.

Version 0.2.39 (July 2025)
====================================
Fix to minor bugs influencing crystallization calculations. Changes to the name of functions used for barometry calculations.
Please ensure you're updated to MAGEMinCalc v0.4.3 (see instructions) if running MAGEMin calculations.

Version 0.2.32 (March 28th 2025)
====================================
Changes to the underlying code and associated MAGEMinCalc library to improve the ease of integration between the packages. Adiabatic decompression melting in MAGEMinCalc is temporarily turn off.
MAGEMinCalc v0.4.1 https://github.com/gleesonm1/MAGEMinCalc/archive/refs/tags/v0.4.1.zip 

Version 0.2.30 (January 16th 2025)
====================================
Updates to MAGEMinCalc that allow greater integration with PetThermoTools and reduce the dependency on the pyMAGEMINcalc package.
Fixes to minor bugs included output of single equilibrium calculations.
MAGEMin_C v1.6.9 https://github.com/ComputationalThermodynamics/MAGEMin_C.jl/archive/refs/tags/v1.6.9.zip
MAGEMinCalc v0.3.8 https://github.com/gleesonm1/MAGEMinCalc/archive/refs/tags/v0.3.8.zip 

Version 0.2.25 (November 28th 2024)
=====================================
New 'supCalc' function added to work as a supplemental calculator
Automatically adds alphaMELTS for Python files to path if working in VICTOR.
Fixed other minor bugs.
pyMAGEMINcalc v0.0.8 https://github.com/gleesonm1/pyMAGEMINcalc/archive/refs/tags/v0.0.8.zip
MAGEMinCalc v0.3.4 https://github.com/gleesonm1/MAGEMinCalc/archive/refs/tags/v0.3.4.zip 
MAGEMin_C v1.3.5 (tested up to v1.5.9) https://github.com/ComputationalThermodynamics/MAGEMin_C.jl/archive/refs/tags/v1.3.5.zip 

Version 0.2.20 (October 20th 2024)
=====================================
Update to equilibrate_multi function to allow calculations with Holland et al. (2018) thermodynamic model.
Input code on ptt import to determine whether alphaMELTS files are in the Python path.
pyMAGEMINcalc v0.0.8 https://github.com/gleesonm1/pyMAGEMINcalc/archive/refs/tags/v0.0.8.zip
MAGEMinCalc v0.3.4 https://github.com/gleesonm1/MAGEMinCalc/archive/refs/tags/v0.3.4.zip 
MAGEMin_C v1.3.5 (tested up to v1.5.0) https://github.com/ComputationalThermodynamics/MAGEMin_C.jl/archive/refs/tags/v1.3.5.zip 

Version 0.2.18 (October 10th 2024)
=====================================
Updated installation guide for PetThermoTools with admin issues noted.
Update to equilibrate_multi to allow users to 'turn off' solid phases as requested.
Other minor bugs fixed.

Version 0.2.13 (September 17th 2024)
========================================
New installation guide for PetThermoTools and alphaMELTS for Python added.
equilibrate_multi now only returns one variable - a DataFrame containing all information about the calculation including the affinity of undersaturated phases.
A new approach to solving volatile saturation pressures has been added but has not been thoroughly tested.
Release for alphaMELTS workshop at GSA connects 2024.
pyMAGEMINcalc v0.0.7 https://github.com/gleesonm1/pyMAGEMINcalc/archive/refs/tags/v0.0.7.zip
MAGEMinCalc v0.3.2 https://github.com/gleesonm1/MAGEMinCalc/archive/refs/tags/v0.3.2.zip 
MAGEMin_C v1.3.5 (tested up to v1.5.0) https://github.com/ComputationalThermodynamics/MAGEMin_C.jl/archive/refs/tags/v1.3.5.zip 

Version 0.2.5 (January 11th, 2024)
========================================
Liquidus code updated to accept single (integer or float) inputs for initial temperature guess.
Path/crysatllization and degassing codes now return cumulate sum of fractionated phases - e.g., Results['Mass']['olivine1_cumsum']

Version 0.2.4 (January 9th, 2024)
======================================
Update to crystallization and decompression codes so that the output DataFrames are always the same length.

Version 0.2.1 (November 22nd, 2023)
=====================================
Repository name updated to PetThermoTools (Petrology Thermodynamics Tools).
Change-log and available functions linked to ReadTheDocs.
pyMAGEMINcalc, MAGEMinCalc, and MAGEMin_C versions are as listed above.

Version 0.1.29 (November 10th, 2023)
=======================================
Updated function name for mineral barometry code ('find_mineral_cosaturation').
Added schematic showing current available functions to ReadTheDocs.

For full functionality when using MAGEMin calculations, make sure PetThermoTools v0.1.29 is installed:
pyMAGEMINcalc v0.0.7 https://github.com/gleesonm1/pyMAGEMINcalc/archive/refs/tags/v0.0.7.zip
MAGEMinCalc v0.2.22 https://github.com/gleesonm1/MAGEMinCalc/archive/refs/tags/v0.2.22.zip 
MAGEMin_C v1.3.5 https://github.com/ComputationalThermodynamics/MAGEMin_C.jl/archive/refs/tags/v1.3.5.zip 

Version 0.1.28 (October 11th, 2023)
=======================================
Added adiabatic decompression melting function

Version 0.1.25 (August 8th, 2023)
======================================
Added both "comp" and "bulk" keyword arguments to multi_path for consistency with prior versions.