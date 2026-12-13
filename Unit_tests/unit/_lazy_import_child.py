"""Runs inside a spawned worker process for test_worker_import.py; writes what it found as JSON."""
import json
import sys

HEAVY = ("matplotlib", "scipy.optimize", "petthermotools.Plotting", "petthermotools.PhaseDiagrams",
         "petthermotools.Path", "petthermotools.Liq")


def report(out_path):
    import petthermotools._melts_worker   # noqa: F401  (what phaseDiagram_calc_v2's workers import)
    loaded_by_worker_import = [m for m in HEAVY if m in sys.modules]
    import petthermotools as ptt
    has_compositions = "KLB-1" in ptt.Compositions          # first ptt.<name> lookup loads the package
    namespace = {}
    exec("from petthermotools import *", namespace)
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump({"loaded_by_worker_import": loaded_by_worker_import,
                   "has_compositions": has_compositions,
                   "star_import_has": sorted(k for k in ("phaseDiagram_calc_v2", "isobaric_crystallisation",
                                                         "Compositions", "np") if k in namespace),
                   "missing_attribute_raises": _raises(ptt)}, f)


def _raises(ptt):
    try:
        ptt.no_such_name_in_petthermotools
    except AttributeError:
        return True
    return False
