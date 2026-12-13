"""
Tier A: a worker's pipe reaching end-of-file must not abort run_tasks on Windows.

On Windows, Connection.poll() raises BrokenPipeError (WinError 109) once the worker has closed
its end and the pipe is empty, where POSIX returns True. run_tasks called poll() right after a
worker's last message and again for dead workers, so a worker exiting at the wrong moment aborted
the whole call (test_run_tasks_follow_up failed once this way on a GitHub Windows runner,
2026-12-12). On POSIX the Windows behaviour is reproduced here by patching poll() in the
supervisor (spawned workers are not affected), so the bug is caught on every platform.
"""
import os
import socket
import sys
import time
from multiprocessing import connection as mp_connection

import pytest

from petthermotools import mp_utils
from petthermotools.mp_utils import run_tasks, TaskStatus, _quick_task


class _BrokenAtEOF:
    def poll(self, timeout=0.0):
        raise BrokenPipeError(109, "The pipe has been ended")


def test_a_broken_pipe_reads_as_end_of_file():
    assert mp_utils._readable(_BrokenAtEOF()) is True


def _at_eof(conn):
    """True if the worker has closed `conn` and nothing is left to read (POSIX socketpair)."""
    s = socket.socket(fileno=os.dup(conn.fileno()))
    try:
        return s.recv(1, socket.MSG_PEEK | socket.MSG_DONTWAIT) == b""
    except BlockingIOError:
        return False
    finally:
        s.close()


def _windows_like_poll(original):
    """poll() that raises BrokenPipeError at end-of-file with nothing left to read, as on Windows."""
    def poll(self, timeout=0.0):
        # checked first: the original poll() goes through wait(), which the test also patches
        if _at_eof(self):
            raise BrokenPipeError(109, "The pipe has been ended")
        return original(self, timeout)
    return poll


def _wait_hiding_eof(original):
    """wait() that does not report pipes that are only at end-of-file. Normally the read step sees
    a dead worker's end-of-file first and the window that failed on Windows (worker gone before
    the dead-worker check) is microseconds wide; hiding it sends every exited worker through that
    check, so the bug shows every time."""
    def wait(object_list, timeout=None):
        ready = original(object_list, timeout)
        # (wait() is also used by Process.join() on process sentinels, which are plain ints)
        shown = [c for c in ready if not (isinstance(c, mp_connection.Connection) and _at_eof(c))]
        if ready and not shown and timeout:
            time.sleep(timeout)          # do not spin on pipes that are always "ready"
        return shown
    return wait


@pytest.mark.skipif(sys.platform == "win32", reason="reproduces Windows pipes on a POSIX socketpair")
def test_workers_exiting_after_their_last_message_do_not_abort_run_tasks(monkeypatch):
    monkeypatch.setattr(mp_connection.Connection, "poll", _windows_like_poll(mp_connection.Connection.poll))
    monkeypatch.setattr(mp_utils.mp_connection, "wait", _wait_hiding_eof(mp_connection.wait))
    # every worker exits straight after each task (max_tasks_per_worker=1), many times over
    fail = (3, 11, 17)
    out = run_tasks(_quick_task, range(40), task_kwargs={'fail_indices': fail}, cores=4,
                    timeout=60.0, max_tasks_per_worker=1, max_retries=0)
    assert sorted(out) == list(range(40))
    for i, res in out.items():
        assert res.status is (TaskStatus.GAVE_UP if i in fail else TaskStatus.OK), (i, res)
