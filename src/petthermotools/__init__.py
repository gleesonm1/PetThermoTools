__author__ = 'Matthew Gleeson'

import numpy as np
import pandas as pd
import sys
import os
import warnings
import site
import sysconfig
import importlib
import multiprocessing
from pathlib import Path
# import subprocess
# import glob
from subprocess import Popen, PIPE
from os import path
import platform

# import importlib.util

# # Check if 'meltsdynamic' exists in the current Python path
# spec = importlib.util.find_spec("meltsdynamic")

# Child processes spawned by multiprocessing (every multi_* / *_multi worker)
# re-import the whole package from scratch, so these import-time messages
# would otherwise print once per worker (visible in a notebook/IDE kernel as
# the message repeated 100+ times for a batch run). Only the main process
# prints them. Note: `multiprocessing.parent_process()` is NOT a reliable
# signal here — it is only populated by `_bootstrap()`, which runs *after*
# the spawned child has already re-imported this module, so it still reads
# as None during this very import. `current_process().name` is set to
# something other than "MainProcess" (e.g. "Process-1") before the child's
# re-import begins, so it is the check that actually works at import time.
_IS_MAIN_PROCESS = multiprocessing.current_process().name == "MainProcess"

try:
    if os.path.exists('/home/jovyan/shared/Models/alphaMELTS'):
        sys.path.append('/home/jovyan/shared/Models/alphaMELTS')
    from meltsdynamic import MELTSdynamic
    if _IS_MAIN_PROCESS:
        print("alphaMELTS for Python files successfully located.")
except (ImportError, ModuleNotFoundError) as e:
    warnings.warn(f"Failed to import MELTSdynamic: {e}. \nUse `import sys; sys.path.append(r'path_to_alphaMELTS_4_python')` to add the alphaMELTS for Python files to the Python path.")

if _IS_MAIN_PROCESS:
    system = platform.system()
    if system != "Windows":
        print("If you are planning on using the Green et al. (2025) or Weller et al. (2024) thermodynamic models through MAGEMin for crystallization, melting, or phase diagram calculations\n" \
        "you will need to run `ptt.activate_petthermotools_env()` at the start of each notebook, prior to any calculations, every time you restart the kernel. \n" \
        "This step establishes the python-julia connection and sets up the julia workers. Expect it to take about 20-40s on most machines.")
    else:
        print("If you are planning on using the Green et al. (2025) or Weller et al. (2024) thermodynamic models through MAGEMin for crystallization, melting, or phase diagram calculations \n" \
        "you will need to run `ptt.activate_petthermotools_env()` at the start of each notebook, prior to any calculations, every time you restart the kernel. \n" \
        "This step establishes the python-julia connection and sets up the julia workers. Expect it to take about 20-40s on most machines. \n" \
        "NOTE - once `ptt.activate_petthermotools_env()` has been run you WILL NOT be able to run any calculations with the MELTS models. It is my recommendation that Windows \n" \
        "users run the MAGEMin models in one notebook and the MELTS models in another notebook. I'm actively working to try and find a way around this.")

# Every name in these modules becomes ptt.<name>, exactly as `from petthermotools.<module> import *`
# in this order would do (a later module's name replaces an earlier one's):
_STAR_IMPORTED_MODULES = (
    "Installation",    # test installation script
    "core_config",     # functions used to assess core numbers
    "GenFuncs",        # general functions used across multiple types of calculations
    "Plotting",        # plotting functions used in multiple types of calculations
    "Barom",           # main functions that call the barometry calculations
    "Liq",             # functions required to find liquidus
    "PhaseDiagrams",   # code to create phase diagrams
    "Path_wrappers",   # specific crystallisation calculations; simply calls the code in petthermotools.Path
    "Path",            # functions required to perform path calculations
    "Melting",         # functions required to simulate mantle melting
    "Saturation",      # functions required to perform volatile saturation calculations
    "MELTS",           # functions used to call MELTS calculations
    "Compositions",    # compositions saved for use in petthermotools
    "Methods",
)


def _load_public_api():
    """Import the submodules and copy their names into this package's namespace (ptt.<name>)."""
    namespace = globals()
    import matplotlib.pyplot as plt
    namespace["plt"] = plt
    for module_name in _STAR_IMPORTED_MODULES:
        module = importlib.import_module(f"petthermotools.{module_name}")
        names = getattr(module, "__all__", None)
        if names is None:   # the same names `from module import *` takes
            names = [k for k in vars(module) if not k.startswith("_")]
        for k in names:
            namespace[k] = getattr(module, k)
    from scipy.optimize import nnls   # was re-exported by GenFuncs before it imported scipy lazily
    namespace["nnls"] = nnls
    # Trace element engine (beta): everything is available as ptt.te.<name>; the main user functions are also ptt.<name>
    from petthermotools.trace_engine import trace_engine as te
    namespace["te"] = te
    for k in ("calc_trace_conc", "show_trace_models", "show_trace_citations", "PxTraceElementCalculator",
              "OlTraceElementCalculator", "GrtTraceElementCalculator", "calc_accumulated_melt"):
        namespace[k] = getattr(te, k)
    # ── nGibbs neural-network emulator registry ──────────────────────────────────
    # Instantiated once in nGibbs_bridge.py and imported here so users can
    # inspect or extend the registry via `ptt._nGibbs_models`.
    # Path.py also imports from nGibbs_bridge, so there is no duplication.
    from petthermotools.nGibbs_bridge import _nGibbs_models
    namespace["_nGibbs_models"] = _nGibbs_models
    if not len(_nGibbs_models) and _IS_MAIN_PROCESS:
        print(
            "nGibbs not installed — nGibbs emulators are unavailable. "
            "Install it if you'd like with `ptt.install_nGibbs()` (~300 MB storage required)."
        )


if _IS_MAIN_PROCESS:
    _load_public_api()
else:
    # A worker process (MELTS calculations run in spawned processes) imports only the submodule
    # its task lives in, plus what that submodule imports itself, so it starts in a fraction of
    # the time. Everything else is loaded on the first ptt.<name> lookup (this includes
    # `from petthermotools import *` and code in the user's script that spawn re-runs in the worker).
    _public_api_loaded = False

    def __getattr__(name):
        global _public_api_loaded
        if name.startswith("__") and name != "__all__":
            raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
        if not _public_api_loaded:
            _public_api_loaded = True
            _load_public_api()
        if name == "__all__":   # `from petthermotools import *`: the names it would take without __all__
            return [k for k in globals() if not k.startswith("_")]
        try:
            return globals()[name]
        except KeyError:
            raise AttributeError(f"module {__name__!r} has no attribute {name!r}") from None

# version
from ._version import __version__


