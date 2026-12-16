"""
Reference results from the MAGEMin route as it was before MAGEMinCalc v0.6.5 and the
equilibrate-based phase diagrams (2026-12).

Run once with the old code, then compare the new code against the CSVs it writes:
    python Unit_tests/integration/magemin/capture_reference_v1.py [--out DIR]

Needs Julia + MAGEMinCalc (ptt.install_MAGEMinCalc()). Writes one CSV per case and
timings.json (seconds; the first phase diagram includes Julia's compilation, so it is run
twice). Not run in CI.
"""
import argparse
import json
import platform
import sys
import time
from pathlib import Path

import numpy as np

BASALT = {'SiO2_Liq': 49.40, 'TiO2_Liq': 1.83, 'Al2O3_Liq': 12.00, 'Cr2O3_Liq': 0.0,
          'FeOt_Liq': 10.80, 'MnO_Liq': 0.17, 'MgO_Liq': 12.40, 'CaO_Liq': 9.55,
          'Na2O_Liq': 1.93, 'K2O_Liq': 0.37, 'P2O5_Liq': 0.21, 'H2O_Liq': 0.0}

T_GRID = np.linspace(900, 1300, 21)
P_GRID = np.linspace(500, 10000, 21)

PHASE_DIAGRAMS = {
    "pd_green2025_dry": {"Model": "Green2025", "Fe3Fet_init": 0.15},
    "pd_green2025_wet_FMQ": {"Model": "Green2025", "H2O_init": 2.0, "fO2_buffer": "FMQ", "fO2_offset": 0.0},
    "pd_weller2024_dry": {"Model": "Weller2024", "Fe3Fet_init": 0.15},
}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default=str(Path(__file__).parent / "reference_v1"))
    out = Path(parser.parse_args().out)
    out.mkdir(parents=True, exist_ok=True)

    import petthermotools as ptt

    timings = {}
    start = time.perf_counter()
    ptt.activate_petthermotools_env()
    timings["activate_petthermotools_env"] = time.perf_counter() - start
    # Only after activating: PetThermoTools sets Julia's thread count before juliacall's first import
    from juliacall import Main as jl

    first = True
    for name, kwargs in PHASE_DIAGRAMS.items():
        for attempt in (("first_call", "repeat") if first else ("repeat",)):
            start = time.perf_counter()
            pd_out = ptt.phaseDiagram_calc(bulk=BASALT, T_C=T_GRID, P_bar=P_GRID, **kwargs)
            timings[f"{name} ({attempt})"] = time.perf_counter() - start
        first = False
        pd_out.to_csv(out / f"{name}.csv", index=False)
        print(f"{name}: {len(pd_out)} points, {timings[f'{name} (repeat)']:.1f} s")

    start = time.perf_counter()
    xtal = ptt.isobaric_crystallisation(Model="Green2025", bulk=BASALT, T_start_C=1300.0, T_end_C=1000.0,
                                        dt_C=10.0, P_bar=3000.0, Fe3Fet_init=0.15)
    timings["isobaric_crystallisation"] = time.perf_counter() - start
    xtal["All"].to_csv(out / "xtal_green2025_3kbar.csv", index=False)

    start = time.perf_counter()
    melt = ptt.AdiabaticDecompressionMelting(Model="Green2025", bulk="KLB-1", Tp_C=1350.0,
                                             P_start_bar=30000.0, P_end_bar=10000.0, dp_bar=1000.0,
                                             Fe3Fet=0.1)
    timings["AdiabaticDecompressionMelting"] = time.perf_counter() - start
    melt["All"].to_csv(out / "melt_green2025_KLB1.csv", index=False)

    meta = {"timings_s": timings,
            "machine": platform.platform(), "python": sys.version.split()[0],
            "petthermotools": ptt.__version__,
            "MAGEMinCalc": jl.seval("string(pkgversion(MAGEMinCalc))"),
            "MAGEMin_C": jl.seval("string(pkgversion(MAGEMinCalc.MAGEMin_C))"),
            "julia_threads": int(jl.seval("Threads.nthreads()")),
            "julia_workers": int(jl.seval("nworkers()")),
            "T_grid_C": [float(T_GRID[0]), float(T_GRID[-1]), len(T_GRID)],
            "P_grid_bar": [float(P_GRID[0]), float(P_GRID[-1]), len(P_GRID)]}
    (out / "timings.json").write_text(json.dumps(meta, indent=2))
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
