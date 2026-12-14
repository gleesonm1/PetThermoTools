"""
Tier A tests for phaseDiagram_calc with MAGEMin models (no Julia needed).

MAGEMin phase diagrams are solved with MAGEMinCalc.equilibrate on the main Julia session, in
batches. MAGEMinCalc is replaced here by a fake that returns tables shaped like its own, with a
liquid mass that encodes each point's T and P, so the tests can check that every result lands
on its own grid point, and that failed points (not converged, an error in a batch, or a
returned T-P that does not match the request) are kept as NaN rather than dropped.
"""
import numpy as np
import pandas as pd
import pytest

import petthermotools as ptt
from petthermotools import PhaseDiagrams as PD

BASALT = {'SiO2_Liq': 49.4, 'TiO2_Liq': 1.83, 'Al2O3_Liq': 12.0, 'Cr2O3_Liq': 0.0, 'FeOt_Liq': 10.8,
          'MnO_Liq': 0.17, 'MgO_Liq': 12.4, 'CaO_Liq': 9.55, 'Na2O_Liq': 1.93, 'K2O_Liq': 0.37,
          'P2O5_Liq': 0.21, 'H2O_Liq': 0.5}

OXIDES = ["SiO2", "Al2O3", "CaO", "MgO", "FeO", "K2O", "Na2O", "TiO2", "O", "Cr2O3", "H2O"]
PROPS = ["mass_g", "mass%", "mol%", "vol%", "rho_kg/m3", "cp_J/kg/K", "alpha_1/K", "s_kJ/K", "h_kJ/mol"]
CONDITIONS = ["T_C", "P_kbar", "mass_g", "mass_per_mole_g/mol", "rho_kg/m3", "eta_Pa.s", "s_kJ/K",
              "h_kJ/mol", "alpha_1/K", "cp_J/kg/K", "log10(fO2)", "log10(dQFM)", "status"]

T = np.array([1100.0, 1150.0, 1200.0, 1250.0])
P = np.array([1000.0, 3000.0, 5000.0])


def liq_mass(T_C, P_bar):
    """The fake's liquid mass (g): a unique value for every (T, P) on the test grid."""
    return np.asarray(T_C) / 20.0 + np.asarray(P_bar) / 1000.0


def phase(n, mass, SiO2):
    comp = pd.DataFrame({ox: np.full(n, 1.0) for ox in OXIDES})
    comp["SiO2"], comp["FeO"], comp["O"] = SiO2, 10.0, 0.2
    prop = pd.DataFrame({p: np.full(n, 1.0) for p in PROPS})
    prop["mass_g"], prop["mass%"], prop["mol%"], prop["vol%"] = mass, mass / 100, mass / 100, mass / 100
    return comp, prop


def fake_raw(T_C, P_kbar, status=None):
    n = len(T_C)
    conditions = pd.DataFrame({c: np.ones(n) for c in CONDITIONS})
    conditions["T_C"], conditions["P_kbar"], conditions["mass_g"] = T_C, P_kbar, 100.0
    conditions["status"] = np.zeros(n, dtype=int) if status is None else status
    liq = liq_mass(T_C, P_kbar * 1000)
    raw = {"Conditions": conditions}
    raw["liq1"], raw["liq1_prop"] = phase(n, liq, 50.0)
    raw["ol1"], raw["ol1_prop"] = phase(n, 100.0 - liq, 40.0)
    return raw


@pytest.fixture
def magemin(monkeypatch):
    """Replace the Julia call; record what each batch was sent."""
    calls = []

    def fake(bulk_rows, T_C, P_bar, Model, fO2_buffer=None, fO2_offset=None, Suppress=None):
        calls.append({"bulk_rows": bulk_rows, "T_C": np.array(T_C), "P_bar": np.array(P_bar),
                      "Model": Model, "fO2_buffer": fO2_buffer, "fO2_offset": fO2_offset,
                      "Suppress": Suppress})
        return fake_raw(np.asarray(T_C, float), np.asarray(P_bar, float) / 1000.0)

    monkeypatch.setattr(PD, "_equilibrate_MAGEMin_raw", fake)
    monkeypatch.setattr(PD, "_julia_thread_count", lambda: 4)
    return calls


def test_every_point_lands_on_its_own_grid_point(magemin):
    out = ptt.phaseDiagram_calc(Model="Green2025", bulk=BASALT, T_C=T, P_bar=P, Fe3Fet_init=0.15)
    assert len(out) == len(T) * len(P)
    assert list(out[["T_C", "P_bar"]].itertuples(index=False)) == sorted(
        (t, p) for t in T for p in P)
    np.testing.assert_allclose(out["mass_g_Liq"], liq_mass(out["T_C"], out["P_bar"]))
    assert "status" not in out.columns
    assert not out["mass_g_Liq"].isna().any()


def test_what_magemin_is_sent(magemin):
    ptt.phaseDiagram_calc(Model="Weller2024", bulk=BASALT, T_C=T, P_bar=P, Fe3Fet_init=0.15,
                          fO2_buffer="FMQ", fO2_offset=1.0)
    (call,) = magemin
    rows = call["bulk_rows"]
    assert rows.shape == (len(T) * len(P), 10)               # Weller2024: no H2O column
    np.testing.assert_allclose(rows.sum(axis=1), 100.0)      # normalised before sending
    assert np.all(rows == rows[0])                           # one bulk for every point
    O = 0.15 * ((159.69 / 2) / 71.844 * 10.8 - 10.8)
    np.testing.assert_allclose(rows[0, 8] / rows[0, 0], O / 49.4)
    assert (call["fO2_buffer"], call["fO2_offset"], call["Suppress"]) == ("qfm", 1.0, None)


def test_points_are_sent_in_batches(magemin, monkeypatch):
    monkeypatch.setattr(PD, "_MAGEMIN_BATCH_POINTS", 5)
    out = ptt.phaseDiagram_calc(Model="Green2025", bulk=BASALT, T_C=T, P_bar=P)
    assert [len(c["T_C"]) for c in magemin] == [5, 5, 2]
    np.testing.assert_allclose(out["mass_g_Liq"], liq_mass(out["T_C"], out["P_bar"]))


def test_a_batch_that_raises_leaves_its_points_as_nan(magemin, monkeypatch, capsys):
    monkeypatch.setattr(PD, "_MAGEMIN_BATCH_POINTS", 5)
    fake = PD._equilibrate_MAGEMin_raw

    def second_batch_fails(bulk_rows, T_C, P_bar, Model, **kwargs):
        if len(magemin) == 1:
            magemin.append("failed batch")
            raise RuntimeError("MAGEMin fell over")
        return fake(bulk_rows, T_C, P_bar, Model, **kwargs)

    monkeypatch.setattr(PD, "_equilibrate_MAGEMin_raw", second_batch_fails)
    out = ptt.phaseDiagram_calc(Model="Green2025", bulk=BASALT, T_C=T, P_bar=P)
    assert len(out) == 12
    assert out["mass_g_Liq"].isna().sum() == 5
    good = out["mass_g_Liq"].notna()
    np.testing.assert_allclose(out.loc[good, "mass_g_Liq"], liq_mass(out.loc[good, "T_C"], out.loc[good, "P_bar"]))
    printed = capsys.readouterr().out
    assert "points 5-9: RuntimeError: MAGEMin fell over" in printed
    assert "5 missing or mismatched" in printed


def test_unconverged_and_mismatched_points_are_nan(monkeypatch, capsys):
    def fake(bulk_rows, T_C, P_bar, Model, **kwargs):
        T_C = np.array(T_C, float)
        status = np.zeros(len(T_C), dtype=int)
        status[2] = 3                               # did not converge
        T_C[4] += 50.0                              # comes back with the wrong temperature
        return fake_raw(T_C, np.asarray(P_bar, float) / 1000.0, status)

    monkeypatch.setattr(PD, "_equilibrate_MAGEMin_raw", fake)
    monkeypatch.setattr(PD, "_julia_thread_count", lambda: 4)
    out = ptt.phaseDiagram_calc(Model="Green2025", bulk=BASALT, T_C=T, P_bar=P)
    assert len(out) == 12
    nan = out["mass_g_Liq"].isna()
    assert nan.sum() == 2
    # grid points 2 and 4 (P-major order): (1200, 1000) and (1100, 3000)
    assert set(map(tuple, out.loc[nan, ["T_C", "P_bar"]].to_numpy())) == {(1200.0, 1000.0), (1100.0, 3000.0)}
    assert out.drop(columns=["T_C", "P_bar"]).loc[nan].isna().all().all()
    printed = capsys.readouterr().out
    assert "10/12 grid points" in printed and "1 did not converge, 1 missing or mismatched" in printed


def test_concat_fills_phases_missing_from_a_batch_with_zeros():
    a = fake_raw(np.array([1100.0, 1150.0]), np.array([1.0, 1.0]))
    b = fake_raw(np.array([1200.0]), np.array([1.0]))
    del b["ol1"], b["ol1_prop"]
    joined = PD._concat_MAGEMin_raw([a, b])
    assert len(joined["Conditions"]) == 3 and len(joined["ol1_prop"]) == 3
    assert joined["ol1_prop"]["mass_g"].iloc[2] == 0.0
    assert list(joined["ol1"].columns) == list(a["ol1"].columns)


@pytest.mark.parametrize("kwargs, message", [
    ({"fO2_buffer": "FMQ", "fO2_offset": np.linspace(-1, 1, 12)}, "single value"),
    ({"Suppress": "All"}, "not available for MAGEMin"),
])
def test_unsupported_options_raise(magemin, kwargs, message):
    with pytest.raises(ValueError, match=message):
        ptt.phaseDiagram_calc(Model="Green2025", bulk=BASALT, T_C=T, P_bar=P, **kwargs)
    assert not magemin
