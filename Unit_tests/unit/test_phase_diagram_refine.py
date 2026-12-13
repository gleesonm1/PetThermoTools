"""
Tier A test for phaseDiagram_refine's point selection (no alphaMELTS needed).

phaseDiagram_refine halves the grid spacing, interpolates new points whose neighbours all have
the same assemblage, and recalculates the rest. Its selection was rewritten for speed (lookups
built once); this pins it to the legacy phaseDiagram_refine_v1, which is kept unchanged.
"""
import numpy as np
import pandas as pd
import pytest

from petthermotools import PhaseDiagrams as PD


def synthetic_grid():
    """5 x 4 grid: olivine only at high T, olivine + cpx below 1150 C or above 3000 bar,
    one failed point (zero sentinel). Phase masses vary smoothly so interpolation is visible."""
    rng = np.random.default_rng(1)
    rows = []
    for T in (1000.0, 1050.0, 1100.0, 1150.0, 1200.0):
        for P in (1000.0, 2000.0, 3000.0, 4000.0):
            cpx = 5.0 + rng.random() if (T < 1150.0 or P > 3000.0) else 0.0
            rows.append({'T_C': T, 'P_bar': P, 'mass_g': 100.0, 'H_J': -1.5e6 - T,
                         'mass_g_liquid1': 90.0 - cpx - 0.01 * T, 'mass_g_olivine1': 10.0 + 0.01 * T,
                         'mass_g_clinopyroxene1': cpx})
    df = pd.DataFrame(rows)
    failed = (df['T_C'] == 1100.0) & (df['P_bar'] == 2000.0)
    df.loc[failed, ['mass_g', 'H_J', 'mass_g_liquid1', 'mass_g_olivine1', 'mass_g_clinopyroxene1']] = 0.0
    return df


def run(refine, calc_name, monkeypatch, Data):
    sent = {}

    def stub(**kw):
        sent['T'], sent['P'] = np.asarray(kw['T_C']), np.asarray(kw['P_bar'])
        return pd.DataFrame({'T_C': kw['T_C'], 'P_bar': kw['P_bar']})

    monkeypatch.setattr(PD, calc_name, stub)
    return refine(Data=Data, Model="MELTSv1.0.2", bulk={}, cores=1), sent


def test_refine_selects_and_interpolates_exactly_like_the_legacy_code(monkeypatch):
    Data = synthetic_grid()
    new, sent_new = run(PD.phaseDiagram_refine, "phaseDiagram_calc", monkeypatch, Data)
    old, sent_old = run(PD.phaseDiagram_refine_v1, "phaseDiagram_calc_v1", monkeypatch, Data)
    pd.testing.assert_frame_equal(new, old, check_exact=True)
    np.testing.assert_array_equal(sent_new['T'], sent_old['T'])
    np.testing.assert_array_equal(sent_new['P'], sent_old['P'])
    # the refined grid is complete: 9 x 7 points
    assert len(new) == 63 and new[['T_C', 'P_bar']].drop_duplicates().shape[0] == 63
    # the failed point is recalculated, and so is a point on the cpx-in boundary
    calc = set(zip(sent_new['T'], sent_new['P']))
    assert (1100.0, 2000.0) in calc and (1125.0, 1000.0) in calc
    # a point inside the olivine-only field is interpolated, not recalculated
    assert (1175.0, 1500.0) not in calc
    mid = new[(new['T_C'] == 1175.0) & (new['P_bar'] == 1500.0)].iloc[0]
    assert mid['mass_g_clinopyroxene1'] == 0.0 and mid['mass_g_olivine1'] == pytest.approx(10.0 + 11.75)


def test_refine_with_no_homogeneous_points_does_not_crash(monkeypatch):
    """Checkerboard of assemblages: every new point is on a boundary, so nothing is interpolated
    (the legacy code crashed here)."""
    Data = pd.DataFrame({'T_C': [1000.0, 1000.0, 1100.0, 1100.0], 'P_bar': [1000.0, 2000.0, 1000.0, 2000.0],
                         'mass_g': 100.0, 'H_J': -1.0e6,
                         'mass_g_liquid1': [100.0, 0.0, 0.0, 100.0], 'mass_g_olivine1': [0.0, 100.0, 100.0, 0.0]})
    out, sent = run(PD.phaseDiagram_refine, "phaseDiagram_calc", monkeypatch, Data)
    assert len(sent['T']) == 5 and len(out) == 9
