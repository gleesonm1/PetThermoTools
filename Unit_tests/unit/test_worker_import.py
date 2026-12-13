"""
Tier A: worker processes import only what their task needs (no alphaMELTS needed).

MELTS calculations run in spawned processes, and a spawned process re-imports the module its task
function lives in. phaseDiagram_calc_v2's task lives in petthermotools._melts_worker, and in a
worker process `import petthermotools` loads the rest of the package only on the first ptt.<name>
lookup, so a worker starts without matplotlib, scipy or the plotting/path modules. These tests pin
that, and that ptt.<name> and `from petthermotools import *` still work inside a worker.
"""
import json
import subprocess
import sys
from pathlib import Path

from _proc_helpers import utf8_env

UNIT = Path(__file__).resolve().parent
SRC = UNIT.parents[1] / "src"

DRIVER = """
import sys, multiprocessing as mp
sys.path[:0] = [{src!r}, {unit!r}]
import _lazy_import_child
if __name__ == "__main__":
    p = mp.get_context("spawn").Process(target=_lazy_import_child.report, args=({out!r},))
    p.start(); p.join(180)
    sys.exit(p.exitcode if p.exitcode is not None else 99)
"""


def _run_child(tmp_path):
    out = tmp_path / "child.json"
    code = DRIVER.format(src=str(SRC), unit=str(UNIT), out=str(out))
    proc = subprocess.run([sys.executable, "-c", code], cwd=tmp_path, env=utf8_env(),
                          capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=240)
    assert proc.returncode == 0, f"worker failed (exit {proc.returncode}):\n{proc.stderr[-3000:]}"
    return json.loads(out.read_text(encoding="utf-8"))


def test_worker_process_starts_without_the_rest_of_the_package(tmp_path):
    got = _run_child(tmp_path)
    assert got["loaded_by_worker_import"] == []
    # ...and the package is still all there when worker code (or the user's script, which spawn
    # re-runs in the worker) asks for it
    assert got["has_compositions"]
    assert got["star_import_has"] == ["Compositions", "isobaric_crystallisation", "np", "phaseDiagram_calc_v2"]
    assert got["missing_attribute_raises"]
