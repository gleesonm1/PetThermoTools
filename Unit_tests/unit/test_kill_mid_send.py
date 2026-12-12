"""
Tier A: killing a worker part-way through sending a result must not hang run_tasks.

Before 2026-12-12 every worker sent its results through one shared multiprocessing.Queue. A worker
killed (stall/timeout) in the middle of writing a large message took the queue's write lock with
it and left half a message in the shared pipe: the supervisor then waited forever in read() for the
rest, and every other worker forever for the lock (phaseDiagram_calc_v2 hung for hours on a machine
slowed by swapping; _kill_mid_send_repro.py hung 3/3 with that code). Each worker now has its own
pipe, so a kill can only break that worker's pipe, which the supervisor reads as end-of-file.

The repro needs a worker that ignores SIGTERM, so it runs on POSIX only (on Windows, terminate()
cannot be ignored, which also removes the window this test forces open).
"""
import json
import subprocess
import sys
from pathlib import Path

import pytest

from _proc_helpers import utf8_env

UNIT = Path(__file__).resolve().parent
SRC = UNIT.parents[1] / "src"


@pytest.mark.skipif(sys.platform == "win32", reason="needs a worker that can ignore SIGTERM")
def test_a_worker_killed_mid_send_does_not_hang_the_supervisor(tmp_path):
    out = tmp_path / "result.json"
    env = utf8_env()
    env["PYTHONPATH"] = str(SRC)
    try:
        subprocess.run([sys.executable, str(UNIT / "_kill_mid_send_repro.py"), "petthermotools.mp_utils",
                        str(out)], cwd=tmp_path, env=env, capture_output=True, timeout=120)
    except subprocess.TimeoutExpired:
        pytest.fail("run_tasks hung after a worker was killed in the middle of sending a result")
    got = json.loads(out.read_text(encoding="utf-8"))
    assert got["seconds"] < 60
    # every task is accounted for: the hangers and the writers were all killed by the stall check
    assert got["status"] == {str(i): "gave_up" for i in range(8)}
