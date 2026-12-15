"""
Tier A tests for the clinopyroxene labels (no MELTS or Julia needed).

MELTS and MAGEMin number coexisting clinopyroxenes in whatever order their engines report
them, so 'Cpx' was augite in some results and pigeonite in others. `order_clinopyroxenes`
(run inside `stich` for every model) makes the labels consistent: augite (higher CaO) is
Cpx, pigeonite (lower CaO) is Cpx2, and when three coexist the one least like the earlier
Cpx/Cpx2 becomes Cpx3.
"""
import numpy as np
import pandas as pd

from petthermotools.GenFuncs import order_clinopyroxenes, stich


def long_name_results(instances):
    """Results as stich_work holds them: instances = {name: [(CaO, MgO) or None per row]}.
    Each phase's '_prop' table carries a 'tag' equal to its CaO, to check that the property
    row moves with the composition row."""
    n = len(next(iter(instances.values())))
    out = {"Conditions": pd.DataFrame({"T_C": np.arange(n, dtype=float)})}
    for name, rows in instances.items():
        get = lambda i, default: [default if r is None else r[i] for r in rows]
        out[name] = pd.DataFrame({"SiO2": [np.nan if r is None else 50.0 for r in rows],
                                  "FeOt": [np.nan if r is None else 10.0 for r in rows],
                                  "MgO": get(1, np.nan), "CaO": get(0, np.nan)})
        out[name + "_prop"] = pd.DataFrame({"mass_g": [0.0 if r is None else 5.0 for r in rows],
                                            "tag": get(0, 0.0)})
    return out


def column(results, name, col="CaO"):
    return results[name][col].tolist()


def test_two_coexisting_put_high_ca_first():
    res = order_clinopyroxenes(long_name_results({
        "clinopyroxene1": [(20.0, 15.0), (5.0, 25.0), (19.0, 15.0)],
        "clinopyroxene2": [None, (19.0, 15.0), (5.0, 25.0)]}))
    np.testing.assert_allclose(column(res, "clinopyroxene1"), [20.0, 19.0, 19.0])
    np.testing.assert_allclose(column(res, "clinopyroxene2"), [np.nan, 5.0, 5.0])
    np.testing.assert_allclose(column(res, "clinopyroxene1_prop", "tag"), [20.0, 19.0, 19.0])
    np.testing.assert_allclose(column(res, "clinopyroxene2_prop", "tag"), [0.0, 5.0, 5.0])


def test_a_lone_clinopyroxene_is_always_the_first():
    res = order_clinopyroxenes(long_name_results({
        "clinopyroxene1": [(20.0, 15.0), None],
        "clinopyroxene2": [None, (5.0, 25.0)]}))
    np.testing.assert_allclose(column(res, "clinopyroxene1"), [20.0, 5.0])
    assert "clinopyroxene2" not in res and "clinopyroxene2_prop" not in res   # left empty


def test_third_goes_to_the_one_least_like_earlier_rows():
    augite, pigeonite = (19.0, 15.0), (4.0, 25.0)
    odd = (21.0, 2.0)           # highest CaO, but nothing like the earlier pyroxenes
    res = order_clinopyroxenes(long_name_results({
        "clinopyroxene1": [augite, odd],
        "clinopyroxene2": [pigeonite, (4.5, 24.5)],
        "clinopyroxene3": [None, (18.5, 15.5)]}))
    np.testing.assert_allclose(column(res, "clinopyroxene1"), [19.0, 18.5])
    np.testing.assert_allclose(column(res, "clinopyroxene2"), [4.0, 4.5])
    np.testing.assert_allclose(column(res, "clinopyroxene3"), [np.nan, 21.0])


def test_third_with_no_earlier_rows_goes_by_cao():
    res = order_clinopyroxenes(long_name_results({
        "clinopyroxene1": [(12.0, 18.0)],
        "clinopyroxene2": [(20.0, 15.0)],
        "clinopyroxene3": [(4.0, 25.0)]}))
    assert column(res, "clinopyroxene1") == [20.0]
    assert column(res, "clinopyroxene2") == [4.0]
    assert column(res, "clinopyroxene3") == [12.0]


def test_nothing_changes_when_already_in_order():
    res = long_name_results({"clinopyroxene1": [(20.0, 15.0)], "clinopyroxene2": [(5.0, 25.0)]})
    tables = {k: v for k, v in res.items()}
    out = order_clinopyroxenes(res)
    assert all(out[k] is tables[k] for k in tables)


# --- the same rule through stich, for each engine's raw output ---------------------------------

MM_OXIDES = ["SiO2", "Al2O3", "CaO", "MgO", "FeO", "K2O", "Na2O", "TiO2", "O", "Cr2O3", "H2O"]
MM_PROPS = ["mass_g", "mass%", "mol%", "vol%", "rho_kg/m3", "cp_J/kg/K", "alpha_1/K", "s_kJ/K", "h_kJ/mol"]
MM_CONDITIONS = ["T_C", "P_kbar", "mass_g", "mass_per_mole_g/mol", "rho_kg/m3", "eta_Pa.s", "s_kJ/K",
                 "h_kJ/mol", "alpha_1/K", "cp_J/kg/K", "log10(fO2)", "log10(dQFM)"]


def magemin_phase(cao, mass):
    comp = pd.DataFrame({ox: np.ones(len(cao)) for ox in MM_OXIDES})
    comp["SiO2"], comp["FeO"], comp["O"], comp["CaO"] = 50.0, 10.0, 0.2, cao
    comp["MgO"] = 40.0 - np.asarray(cao)
    prop = pd.DataFrame({p: np.ones(len(cao)) for p in MM_PROPS})
    prop["mass_g"], prop["mass%"], prop["mol%"], prop["vol%"] = mass, mass / 100, mass / 100, mass / 100
    return comp, prop


def test_magemin_results_through_stich():
    conditions = pd.DataFrame({c: np.ones(3) for c in MM_CONDITIONS})
    conditions["T_C"], conditions["P_kbar"], conditions["mass_g"] = [1100.0, 1080.0, 1060.0], 3.0, 100.0
    raw = {"Conditions": conditions}
    raw["cpx1"], raw["cpx1_prop"] = magemin_phase([20.0, 5.0, 4.0], np.array([10.0, 10.0, 10.0]))
    raw["cpx2"], raw["cpx2_prop"] = magemin_phase([0.0, 19.0, 19.0], np.array([0.0, 8.0, 8.0]))
    raw["cpx3"], raw["cpx3_prop"] = magemin_phase([0.0, 0.0, 12.0], np.array([0.0, 0.0, 2.0]))
    out = stich(raw, Model="Green2025")["All"]
    both = out["mass_g_Cpx2"] > 0
    assert (out.loc[both, "CaO_Cpx"] > out.loc[both, "CaO_Cpx2"]).all()
    assert "mass_g_Cpx3" in out.columns and out["mass_g_Cpx3"].iloc[-1] == 2.0


MELTS_OXIDES = ['SiO2', 'TiO2', 'Al2O3', 'Cr2O3', 'Fe2O3', 'FeO', 'MnO', 'MgO', 'CaO', 'Na2O', 'K2O',
                'P2O5', 'H2O', 'CO2']
MELTS_PROPS = ['g', 'h', 's', 'v', 'cp', 'dcpdt', 'dvdt', 'dpdt', 'd2vdt2', 'd2vdtdp', 'd2vdp2', 'rho', 'mass']


def melts_phase(cao, mass):
    comp = pd.DataFrame({ox: np.ones(len(cao)) for ox in MELTS_OXIDES})
    comp["SiO2"], comp["FeO"], comp["CaO"], comp["MgO"] = 50.0, 10.0, cao, 40.0 - np.asarray(cao)
    prop = pd.DataFrame({p: np.ones(len(cao)) for p in MELTS_PROPS})
    prop["mass"] = mass
    return comp, prop


def test_melts_results_through_stich():
    conditions = pd.DataFrame({"temperature": [1100.0, 1080.0], "pressure": 1000.0, "h": -1.0,
                               "s": 1.0, "v": 1.0, "mass": 100.0, "logfO2": -8.0, "dvdp": 0.0})
    raw = {"Conditions": conditions}
    raw["clinopyroxene1"], raw["clinopyroxene1_prop"] = melts_phase([5.0, 5.0], np.array([10.0, 10.0]))
    raw["clinopyroxene2"], raw["clinopyroxene2_prop"] = melts_phase([0.0, 19.0], np.array([0.0, 8.0]))
    out = stich(raw, Model="MELTSv1.0.2")["All"]
    np.testing.assert_allclose(out["CaO_Cpx"], [5.0, 19.0])        # lone pigeonite, then augite joins
    np.testing.assert_allclose(out["CaO_Cpx2"], [np.nan, 5.0])
    np.testing.assert_allclose(out["mass_g_Cpx"], [10.0, 8.0])
