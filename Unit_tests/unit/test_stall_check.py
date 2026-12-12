"""
Tier A tests for Liq._check_not_stalled (equilibrate_multi_v2 / phaseDiagram_calc_v2).

The alphaMELTS C library keeps the last solved state per process, and calcEquilibriumState
occasionally reports success without moving from it: the result repeats the previous point's
phase masses at a new T/P. _check_not_stalled rejects such a result. These tests use fake
equilibrate_MELTS result dicts, so no alphaMELTS is needed.
"""
from types import SimpleNamespace

import pandas as pd
import pytest

from petthermotools import Liq


def result(**masses):
    """A minimal equilibrate_MELTS-shaped result: per phase a composition table and a _prop table."""
    out = {'Conditions': pd.DataFrame({'temperature': [0.0]})}
    for phase, mass in masses.items():
        out[phase] = pd.DataFrame({'SiO2': [50.0], 'MgO': [10.0]})
        out[phase + '_prop'] = pd.DataFrame({'mass': [mass]})
    return out


def point(T, P=10000.0, comp=None):
    return SimpleNamespace(T_C=T, P_bar=P, comp=comp if comp is not None else {'SiO2_Liq': 50.0})


@pytest.fixture(autouse=True)
def fresh_worker():
    """Each test starts like a newly spawned worker (no previous result)."""
    Liq._last_equilibrate_v2_result = None
    yield
    Liq._last_equilibrate_v2_result = None


def test_identical_multiphase_result_at_new_temperature_is_rejected():
    Liq._check_not_stalled(point(1200.0), result(liquid1=1.3005, olivine1=19.3472, garnet1=21.8647))
    with pytest.raises(RuntimeError, match="previous point"):
        Liq._check_not_stalled(point(1425.0), result(liquid1=1.3005, olivine1=19.3472, garnet1=21.8647))


def test_stall_with_tiny_numerical_drift_is_still_rejected():
    """Real stalls keep phase masses to ~1e-8 relative, not bit-for-bit."""
    Liq._check_not_stalled(point(1200.0), result(liquid1=1.3005, olivine1=19.3472))
    with pytest.raises(RuntimeError):
        Liq._check_not_stalled(point(1225.0, 27500.0), result(liquid1=1.3005 * (1 + 6e-9), olivine1=19.3472))


def test_genuinely_different_result_is_accepted():
    Liq._check_not_stalled(point(1200.0), result(liquid1=1.3005, olivine1=19.3472))
    Liq._check_not_stalled(point(1225.0), result(liquid1=1.3012, olivine1=19.3401))


def test_same_point_twice_is_accepted():
    """Repeating the same T, P and bulk legitimately repeats the answer."""
    Liq._check_not_stalled(point(1200.0), result(liquid1=1.3005, olivine1=19.3472))
    Liq._check_not_stalled(point(1200.0), result(liquid1=1.3005, olivine1=19.3472))


def test_all_liquid_results_are_never_rejected():
    """100 g of liquid is the correct answer at every T above the liquidus."""
    Liq._check_not_stalled(point(1500.0), result(liquid1=100.0))
    Liq._check_not_stalled(point(1525.0), result(liquid1=100.0))


def test_multiphase_result_after_all_liquid_result_is_accepted():
    """Regression: the first version crashed (TypeError) when the previous result had no signature."""
    Liq._check_not_stalled(point(1500.0), result(liquid1=100.0))
    Liq._check_not_stalled(point(1100.0), result(liquid1=40.0, olivine1=60.0))


def test_different_assemblage_with_same_masses_is_accepted():
    Liq._check_not_stalled(point(1200.0), result(liquid1=50.0, olivine1=50.0))
    Liq._check_not_stalled(point(1225.0), result(liquid1=50.0, orthopyroxene1=50.0))
