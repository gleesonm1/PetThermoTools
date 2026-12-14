"""
Tier A: phase densities from calcPhaseProperties (supCalc, the nGibbs alphaMELTS property route).

calcPhaseProperties returns `rho` as 10 x g/cm^3, so density is taken from its mass (g) and volume
(cm^3) instead. Values below are from an olivine at 1150 C / 2000 bar (2026-12-13): calcPhaseProperties
gave mass 100 g, v 29.9176 cm^3, rho 33.4252; equilibrate_multi gave 3342.5 kg/m^3 for the same olivine.
"""
import numpy as np
import pytest

from petthermotools.MELTS import _density_kg_m3


def test_density_matches_the_equilibrium_calculation():
    assert _density_kg_m3(100.0, 29.9176) == pytest.approx(3342.5, abs=0.1)
    # and is 100 x calcPhaseProperties' own rho for the same phase
    assert _density_kg_m3(100.0, 29.9176) == pytest.approx(100 * 33.4252, rel=1e-4)


def test_density_of_arrays_and_missing_volumes():
    rho = _density_kg_m3(np.array([100.0, 100.0, 50.0]), np.array([29.9176, 0.0, np.nan]))
    assert rho[0] == pytest.approx(3342.5, abs=0.1)
    assert np.isnan(rho[1]) and np.isnan(rho[2])
    assert isinstance(_density_kg_m3(100.0, 29.9176), float)
