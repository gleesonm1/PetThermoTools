"""
Tier A tests for which code phaseDiagram_calc runs (no alphaMELTS needed).

phaseDiagram_calc runs the isobar-chain code for the MELTS models, _phaseDiagram_calc_MAGEMin for
the MAGEMin models, and passes the nGibbs models (whose names also contain "MELTS") to
phaseDiagram_calc_v1. The old names phaseDiagram_calc_v2 / phaseDiagram_refine_v2 must keep working.
"""
import numpy as np
import pandas as pd
import pytest

import petthermotools as ptt
from petthermotools import PhaseDiagrams as PD

BASALT = {'SiO2_Liq': 50.0, 'TiO2_Liq': 1.5, 'Al2O3_Liq': 14.0, 'FeOt_Liq': 11.0, 'MnO_Liq': 0.2,
          'MgO_Liq': 8.0, 'CaO_Liq': 11.0, 'Na2O_Liq': 2.5, 'K2O_Liq': 0.4, 'P2O5_Liq': 0.2,
          'Cr2O3_Liq': 0.0, 'H2O_Liq': 0.5, 'CO2_Liq': 0.0, 'Fe3Fet_Liq': 0.15}


@pytest.fixture
def v1_calls(monkeypatch):
    calls = []

    def fake_v1(**kwargs):
        calls.append(kwargs)
        return "v1 result"

    monkeypatch.setattr(PD, "phaseDiagram_calc_v1", fake_v1)
    return calls


@pytest.fixture
def chain_calls(monkeypatch):
    """Stub the isobar chains: record the segments, solve nothing."""
    calls = []

    def fake_chains(segments, *, cores, timeout, task_kwargs, on_result):
        calls.append({'segments': segments, 'cores': cores, 'Model': task_kwargs['Model']})
        return []

    monkeypatch.setattr(PD, "_run_isobar_chains", fake_chains)
    return calls


@pytest.mark.parametrize("Model", ["Green2025", "Weller2024"])
def test_magemin_models_go_to_the_magemin_function(Model, monkeypatch, v1_calls, chain_calls):
    calls = []
    monkeypatch.setattr(PD, "_phaseDiagram_calc_MAGEMin", lambda **kw: calls.append(kw) or "MAGEMin result")
    out = ptt.phaseDiagram_calc(Model=Model, bulk=BASALT, T_C=[1000.0], P_bar=[1000.0],
                                refine=2, cores=2, Fe3Fet_Liq=0.2)
    assert out == "MAGEMin result"
    assert not v1_calls and not chain_calls
    (kw,) = calls
    assert (kw['Model'], kw['refine'], kw['cores'], kw['Fe3Fet_init']) == (Model, 2, 2, 0.2)


@pytest.mark.parametrize("Model", ["nMELTSv1.0.2", "nMELTSv1.2.0NoProp"])
def test_ngibbs_models_go_to_v1_with_their_own_options(Model, v1_calls, chain_calls):
    out = ptt.phaseDiagram_calc(Model=Model, bulk=BASALT, T_C=[1000.0], P_bar=[1000.0],
                                i_max=4, refine=2, cores=2)
    assert out == "v1 result"
    assert not chain_calls
    (kw,) = v1_calls
    assert (kw['Model'], kw['i_max'], kw['refine'], kw['cores']) == (Model, 4, 2, 2)


@pytest.mark.parametrize("Model", [None, "MELTSv1.0.2", "pMELTS", "MELTSv1.1.0", "MELTSv1.2.0"])
def test_melts_models_run_the_isobar_chains(Model, v1_calls, chain_calls):
    out = ptt.phaseDiagram_calc(Model=Model, bulk=BASALT, T_C=[1100.0, 1200.0],
                                P_bar=[1000.0, 2000.0, 3000.0], cores=2, retry=False)
    assert not v1_calls
    (call,) = chain_calls
    assert call['Model'] == (Model or "MELTSv1.0.2")
    assert len(call['segments']) == 2                          # one chain per core by default
    # every grid point is kept, NaN where nothing converged
    assert len(out) == 6 and out['H_J'].isna().all()
    assert list(zip(out['T_C'], out['P_bar']))[:3] == [(1100.0, 1000.0), (1100.0, 2000.0),
                                                        (1100.0, 3000.0)]


def test_refine_runs_phaseDiagram_refine_that_many_times(monkeypatch, chain_calls):
    seen = []

    def fake_refine(Data=None, **kwargs):
        seen.append(kwargs)
        return Data

    monkeypatch.setattr(PD, "phaseDiagram_refine", fake_refine)
    ptt.phaseDiagram_calc(Model="MELTSv1.0.2", bulk=BASALT, T_C=[1100.0, 1200.0],
                          P_bar=[1000.0, 2000.0], cores=2, retry=False, refine=3, timeout=7.0)
    assert len(seen) == 3
    assert all(kw['timeout'] == 7.0 and kw['Model'] == "MELTSv1.0.2" for kw in seen)


def test_v2_name_forwards_every_option(monkeypatch):
    got = {}
    monkeypatch.setattr(PD, "phaseDiagram_calc", lambda **kw: got.update(kw) or "new")
    assert PD.phaseDiagram_calc_v2(Model="pMELTS", bulk=BASALT, T_C=[1.0], P_bar=[2.0], grid=False,
                                   recheck=True, isobars_per_chain=3, timeout=9.0, retry=False) == "new"
    assert (got['Model'], got['grid'], got['recheck'], got['isobars_per_chain'], got['timeout'],
            got['retry']) == ("pMELTS", False, True, 3, 9.0, False)


def test_public_names():
    assert ptt.phaseDiagram_calc is PD.phaseDiagram_calc
    assert ptt.phaseDiagram_refine_v2 is ptt.phaseDiagram_refine
    for name in ("phaseDiagram_calc_v1", "phaseDiagram_refine_v1", "phaseDiagram_calc_v2"):
        assert callable(getattr(ptt, name))
