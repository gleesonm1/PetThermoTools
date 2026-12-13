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
    env = utf8_env()
    env["PYTHONPATH"] = str(SRC)
    # Whether a writer is killed mid-send is a timing race: the stall check measures "now" once per
    # pass, so a writer that started a little after the hangers is not yet overdue in that pass, and
    # while the supervisor spends 1-2 s killing hangers it starts its send, which the next read step
    # then takes in full (so it finishes OK). On GitHub runners 2/4 (macOS) and 4/4 (Linux) writers
    # escaped this way (2026-12-12). Both outcomes are correct; the run is repeated until at least one
    # writer was killed mid-send, and skipped (not passed) if that never happens.
    for attempt in range(3):
        out = tmp_path / f"result{attempt}.json"
        try:
            subprocess.run([sys.executable, str(UNIT / "_kill_mid_send_repro.py"), "petthermotools.mp_utils",
                            str(out)], cwd=tmp_path, env=env, capture_output=True, timeout=120)
        except subprocess.TimeoutExpired:
            pytest.fail("run_tasks hung after a worker was killed in the middle of sending a result")
        got = json.loads(out.read_text(encoding="utf-8"))
        assert got["seconds"] < 60
        # every task is accounted for: hangers (even) are always killed; writers (odd) either
        # finished their send or were killed part-way through it
        status = got["status"]
        assert sorted(status) == [str(i) for i in range(8)]
        assert all(status[str(i)] == "gave_up" for i in range(0, 8, 2)), status
        assert all(status[str(i)] in ("gave_up", "ok") for i in range(1, 8, 2)), status
        if any(status[str(i)] == "gave_up" for i in range(1, 8, 2)):
            return
    pytest.skip("no writer was killed mid-send in 3 runs on this machine (timing); nothing hung")
