"""
Compare a set of MAGEMin results against the reference CSVs (capture_reference_v1.py):
    python Unit_tests/integration/magemin/compare_to_reference.py NEW_DIR [--ref DIR]

Phase diagrams are matched on (T_C, P_bar); crystallisation and melting by row. For each case
it reports points missing from either set, points whose assemblage differs, and the largest
differences in phase masses (g per 100 g) and in liquid composition (wt%). Needs no Julia.
"""
import argparse
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

# The result tables have a few hundred columns; merging them triggers this harmless warning
warnings.filterwarnings("ignore", category=pd.errors.PerformanceWarning)

LIQ_OXIDES = ["SiO2_Liq", "MgO_Liq", "FeOt_Liq", "CaO_Liq", "Al2O3_Liq", "Na2O_Liq", "H2O_Liq"]


def assemblage(df):
    mass = df.filter(like="mass_g_").fillna(0.0)
    return mass.apply(lambda r: frozenset(c[7:] for c, v in r.items() if v > 1e-6), axis=1)


def compare(ref, new, keys):
    if keys:
        for d in (ref, new):
            d[keys] = d[keys].round(2)
        merged = ref.merge(new, on=keys, how="outer", suffixes=("_ref", "_new"), indicator=True)
        missing = {"only_in_reference": int((merged["_merge"] == "left_only").sum()),
                   "only_in_new": int((merged["_merge"] == "right_only").sum())}
        both = merged[merged["_merge"] == "both"]
        ref_m = both[[c for c in both.columns if c.endswith("_ref")]].rename(columns=lambda c: c[:-4])
        new_m = both[[c for c in both.columns if c.endswith("_new")]].rename(columns=lambda c: c[:-4])
    else:
        n = min(len(ref), len(new))
        missing = {"rows_reference": len(ref), "rows_new": len(new)}
        ref_m, new_m = ref.iloc[:n].reset_index(drop=True), new.iloc[:n].reset_index(drop=True)

    report = dict(missing)
    report["points_compared"] = len(ref_m)
    report["assemblage_differs"] = int((assemblage(ref_m) != assemblage(new_m)).sum())
    mass_cols = sorted(set(ref_m.filter(like="mass_g_").columns) | set(new_m.filter(like="mass_g_").columns))
    d_mass = (ref_m.reindex(columns=mass_cols).fillna(0) - new_m.reindex(columns=mass_cols).fillna(0)).abs()
    report["max_dmass_g"] = round(float(d_mass.values.max()), 4) if len(d_mass) else 0.0
    report["median_dmass_g"] = round(float(np.median(d_mass.values.max(axis=1))), 6) if len(d_mass) else 0.0
    oxides = [c for c in LIQ_OXIDES if c in ref_m.columns and c in new_m.columns]
    if oxides:
        d_liq = (ref_m[oxides] - new_m[oxides]).abs()
        report["max_dLiq_wt%"] = round(float(np.nanmax(d_liq.values)), 4) if d_liq.notna().any().any() else None
    return report


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("new")
    parser.add_argument("--ref", default=str(Path(__file__).parent / "reference_v1"))
    args = parser.parse_args()
    for ref_file in sorted(Path(args.ref).glob("*.csv")):
        new_file = Path(args.new) / ref_file.name
        if not new_file.exists():
            print(f"{ref_file.stem}: no new result")
            continue
        keys = ["T_C", "P_bar"] if ref_file.stem.startswith("pd_") else None
        print(f"{ref_file.stem}: {compare(pd.read_csv(ref_file), pd.read_csv(new_file), keys)}")


if __name__ == "__main__":
    main()
