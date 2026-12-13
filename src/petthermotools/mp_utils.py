"""
mp_utils.py -- a shared multiprocessing supervisor for PetThermoTools's
"one task = one freshly-initialised engine process" calculations.

Used by the _v2 batch functions (multi_path, equilibrate_multi_v2, findLiq_multi,
saturation_pressure_v2, phaseDiagram_calc, ...). It is the concrete form of
the Part (ii) #1 "persistent worker pool" item from the cleanup plan; a toy,
MELTS-free smoke test is in ``if __name__ == "__main__":`` at the bottom.

Design constraint this preserves: the alphaMELTS C library cannot be
reinitialised in-process after a failure, so a worker that fails or times
out always exits -- it never attempts a second task -- and the supervisor
replaces it with a freshly spawned process. This module only changes how
that spawn/queue/timeout/retry bookkeeping is done, not the one-process-per-
risky-unit-of-work architecture itself.
"""

import os
import time
import traceback
import multiprocessing as mp
from dataclasses import dataclass
from enum import Enum
import queue
import threading
from collections import deque
from multiprocessing import connection as mp_connection
from multiprocessing.reduction import ForkingPickler
from typing import Any, Callable, Dict, Iterable, List, Optional


# Explicit "spawn" context everywhere in this module, so macOS / Windows /
# Linux behave identically regardless of the platform default (Linux forks
# by default today; Python 3.14 moves its default to forkserver).
_CTX = mp.get_context("spawn")


def _describe_exception(exc):
    # e.g. "KeyError: 'liquid1' (MELTS.py, line 1043, in path_MELTS)" -- str(exc) alone
    # loses both the exception type and where it was raised
    tb = traceback.extract_tb(exc.__traceback__)
    where = f" ({os.path.basename(tb[-1].filename)}, line {tb[-1].lineno}, in {tb[-1].name})" if tb else ""
    return f"{type(exc).__name__}: {exc}{where}"

# Message tags on a worker's pipe. task_fn never sees or produces these itself -- see
# _ProgressProxy below.
#   worker -> supervisor: (_READY,)  (_PROGRESS, item)  (_DONE, status, error, retiring)
#   supervisor -> worker: (_TASK, index)  (_SHUTDOWN,)
_READY = "__mp_utils_ready__"
_PROGRESS = "__mp_utils_progress__"
_DONE = "__mp_utils_done__"
_TASK = "__mp_utils_task__"
_SHUTDOWN = "__mp_utils_shutdown__"


class TaskStatus(str, Enum):
    OK = "ok"
    TIMEOUT = "timeout"    # ran past the absolute per-task `timeout`
    STALLED = "stalled"    # ran past `stall_timeout` with no activity reported
    CRASHED = "crashed"
    GAVE_UP = "gave_up"    # retries exhausted (started life as TIMEOUT/STALLED/CRASHED)


@dataclass
class TaskResult:
    index: Any
    status: TaskStatus
    error: Optional[str] = None  # set for anything other than OK
    attempts: int = 1


@dataclass
class _Tracked:
    """Supervisor-side bookkeeping for the task a given worker is running."""
    index: Any
    process: Any
    started: float
    last_activity: float  # updated when the task is sent and on every _PROGRESS item


@dataclass
class _Worker:
    """Supervisor-side bookkeeping for one worker process and its private pipe."""
    process: Any
    conn: Any
    since: float               # when it was started (booting) or said it was retiring
    state: str = "booting"     # booting -> idle <-> busy -> retiring


class _Sender:
    """
    Sends a worker's messages to the supervisor over the worker's own pipe, in order, from a
    background thread, so the task can carry on computing while a large result is written.

    Messages are pickled in the caller's thread (so an unpicklable result raises inside task_fn
    and is reported as CRASHED, instead of being lost in a background thread). The pipe belongs to
    this worker alone: if the process is killed in the middle of a message, only this pipe is
    broken, and the supervisor sees end-of-file on it -- nothing shared is left locked.
    """

    def __init__(self, conn):
        self._conn = conn
        self._queue = queue.Queue()
        self._error = None
        self._thread = threading.Thread(target=self._run, name="mp_utils-sender", daemon=True)
        self._thread.start()

    def send(self, obj):
        if self._error is not None:
            raise self._error
        self._queue.put(bytes(ForkingPickler.dumps(obj)))

    def _run(self):
        while True:
            data = self._queue.get()
            if data is None:
                return
            try:
                self._conn.send_bytes(data)
            except OSError as exc:       # supervisor gone; nothing left to report to
                self._error = exc
                return

    def close(self):
        """Send everything still queued, then stop the thread."""
        self._queue.put(None)
        self._thread.join()


class _ProgressProxy:
    """
    What `task_fn` actually gets: something that looks like a queue (``.put(item)``) and sends
    each item to the supervisor, which attributes it to this worker's current task for
    stall-detection -- regardless of whatever format task_fn itself chooses to put() (path_MELTS's
    `[run_index, step_i, data]`, this module's own toy `("progress", i, "halfway")`, or anything
    else). `on_progress` callbacks still see exactly the original, un-wrapped item.
    """
    __slots__ = ("_sender",)

    def __init__(self, sender):
        self._sender = sender

    def put(self, item):
        self._sender.send((_PROGRESS, item))


def _worker_loop(task_fn, conn, task_kwargs, max_tasks):
    """
    Runs inside a spawned child process for the lifetime of that process.

    Says it is ready, then runs one task at a time as the supervisor sends them, calling
    ``task_fn(q, index, **task_kwargs)``, where `q` is a `_ProgressProxy` task_fn can call
    ``q.put(item)`` on exactly like a real multiprocessing.Queue -- the same calling convention
    Path.path() and the per-index body of Path.path_multi() already use.

    Exit conditions, all reported to the supervisor via a `retiring=True` flag on the `_DONE`
    message, so it stops sending this process work and reaps it once its pipe closes:
    - cleanly, on `_SHUTDOWN` or when the supervisor closes the pipe -- no `_DONE` is sent, there
      is no task in flight to report on.
    - immediately, if `task_fn` raises for the task it is currently running. This is deliberate:
      "new process = clean C library" is preserved by never attempting a second task in a process
      that just failed one. The supervisor sees the CRASHED report, retires this process, and
      spawns a fresh replacement if there is still work left.
    - after `max_tasks` *successful* tasks (if `max_tasks` is not None). This is the important
      one: `task_fn` reporting success only means it didn't raise -- it does NOT mean the engine
      state behind it is trustworthy. path_MELTS, for one real example, wraps its own liquidus
      search in a bare `except:` and returns *normally* on failure (MELTS.py: `except:
      print('Liquidus calculation failed.'); return Results`), so a task_fn built on it could
      report OK on a process whose MELTS engine just had an internal failure. Capping
      tasks-per-worker bounds how many *subsequent* tasks can silently run on that same,
      possibly-bad state before a fresh process is forced. Raising or disabling this cap should
      only follow an audit of task_fn's own call chain confirming every real failure actually
      raises instead of being swallowed -- not assumed.
    """
    sender = _Sender(conn)
    try:
        sender.send((_READY,))
        completed = 0
        while True:
            try:
                message = conn.recv()
            except (EOFError, OSError):
                return                      # supervisor closed the pipe
            if message[0] != _TASK:
                return                      # _SHUTDOWN
            index = message[1]
            try:
                task_fn(_ProgressProxy(sender), index, **task_kwargs)
                completed += 1
                retiring = max_tasks is not None and completed >= max_tasks
                sender.send((_DONE, TaskStatus.OK, None, retiring))
                if retiring:
                    return
            except Exception as exc:  # noqa: BLE001 -- intentionally broad: see
                # module docstring. Reporting *what* failed is the point --
                # today's `except: idx.append(i); break` in path_multi reports
                # nothing back to the parent at all.
                sender.send((_DONE, TaskStatus.CRASHED, _describe_exception(exc), True))
                return
    finally:
        sender.close()


def _readable(conn):
    """True if `conn` has a message waiting or has reached end-of-file (the worker closed it).

    On POSIX, poll() returns True at end-of-file, and the recv() that follows raises EOFError.
    On Windows it raises BrokenPipeError instead (WinError 109) once the other end is closed and
    the pipe is empty, so a worker exiting just after its last message used to abort run_tasks
    (seen on a GitHub Windows runner, 2026-12-12). Treated as end-of-file here, so the next recv()
    raises and the worker is removed exactly as on POSIX."""
    try:
        return conn.poll(0)
    except OSError:
        return True


def run_tasks(
    task_fn: Callable,
    indices: Iterable[Any],
    *,
    task_kwargs: Optional[Dict[str, Any]] = None,
    cores: int = 1,
    timeout: float = 240.0,
    stall_timeout: Optional[float] = None,
    startup_timeout: Optional[float] = None,
    max_retries: int = 0,
    kill_grace: float = 5.0,
    max_tasks_per_worker: Optional[int] = 3,
    on_progress: Optional[Callable[[Any], None]] = None,
    on_finalised: Optional[Callable[["TaskResult"], Iterable[Any]]] = None,
) -> Dict[Any, TaskResult]:
    """
    Run ``task_fn(q, index, **task_kwargs)`` once per item in `indices`,
    across up to `cores` persistent worker processes, and return one
    TaskResult per index.

    This is the one implementation meant to replace the near-identical
    "spawn `cores` fresh processes per round, wait for the whole round,
    repeat" loop currently duplicated in multi_path, equilibrate_multi,
    findCO2_multi, findLiq_multi, mineral_cosaturation,
    AdiabaticDecompressionMelting and phaseDiagram_calc. Each worker gets
    the next index as soon as it is free, so one slow task no longer idles
    the other `cores - 1` workers for the rest of a round. Each worker has
    its own pipe to the supervisor, so killing one (timeout, stall) can
    never leave anything shared locked or half-written.

    Parameters
    ----------
    task_fn : callable
        ``task_fn(q, index, **task_kwargs)``. May push its own progress
        items via ``q.put(item)`` while it runs (exactly as path_MELTS
        already does, once per path step) -- see `stall_timeout` and
        `on_progress`. Must raise on failure rather than swallowing its
        own exceptions, so this function can see and report it.
    indices : iterable
        One entry per unit of work (e.g. a row index into a composition
        DataFrame). Order is not preserved in the no-failure case because
        workers race for the next item; `TaskResult.index` says which
        input each result belongs to.
    task_kwargs : dict, optional
        Keyword arguments passed to every call of `task_fn`, in addition
        to `q` and `index`.
    cores : int, default 1
        Upper bound on concurrent workers. Clamped to ``len(indices)`` --
        a 2-item batch never starts more than 2 workers, regardless of
        machine size.
    timeout : float, default 240.0
        Absolute per-task budget, in seconds, measured from when a worker
        actually starts that task (not from when the round began, and not
        derived from any other task's size) -- see module docstring's
        rationale versus today's per-round, smallest-group-sized timeout.
        This is a backstop for "technically still progressing, just slow
        overall" -- `stall_timeout` is almost always what you want for
        catching a genuinely stuck calculation sooner.
    stall_timeout : float or None, default None
        Kill and retry a task if no progress item has arrived for this
        many seconds -- measured from the *last* activity (a fresh task
        starting counts as activity too), not from the task's start. This
        is what actually catches "stuck inside one C call that never
        returns" quickly: path_MELTS reports progress once per path step
        (see MELTS.py's per-step `q.put([run_index, step_i, data])`), so a
        hang inside any single step's calcEquilibriumState() call is
        detectable as soon as `stall_timeout` seconds pass with no new
        step reported -- it does not need to wait for the much larger
        absolute `timeout` to elapse. Left as None (disabled) by default
        because it only works if task_fn actually reports progress
        periodically; a task_fn that only reports once at the very end
        would look "stalled" for its entire runtime.
    startup_timeout : float or None, default None
        Kill and replace a worker that has been alive this many seconds
        without ever reporting that it is ready -- i.e. still stuck somewhere in
        its own process bootstrap (unpickling task_fn/args, or whatever
        that import pulls in: a real task_fn like _path_task_v2 imports
        the whole petthermotools package to be resolved at all). Without
        this, such a worker is invisible to both the timeout check (which
        only tracks workers once they have a task) and the liveness sweep
        (which only catches a worker that has actually died, not one that
        is alive but wedged) -- `while outstanding:` then never
        terminates, confirmed live via a repro that forces a real-engine
        worker to re-import the full package under spawn on a loaded CI
        machine (see MAINTENANCE_NOTES.md). Left as None (disabled) by
        default, same reasoning as `stall_timeout`: package-import time
        under contention is not bounded by `timeout` the way a stuck
        calculation is (measured anywhere from under a second to several
        seconds under concurrent load in this session's own benchmarking),
        so defaulting this to `timeout` -- tried first, reverted
        2026-10-22 -- made ordinary slow-but-healthy imports indistinguish-
        able from a genuinely wedged worker, confirmed live as a self-
        sustaining kill/respawn storm (every replacement hits the same
        contention and gets killed again) under test_timeout_handling.py's
        own 6-concurrent-scenario fixture. Set this explicitly, well above
        your environment's worst-case import time, only once you want the
        start-up hang protection badly enough to accept that tradeoff.
        Always safe to kill such a worker: tasks are only sent to workers
        that have said they are ready, so it holds no task, and the work
        it would have got is still pending for the replacement (or any
        other free worker) to pick up.
    max_retries : int, default 0
        How many additional attempts a CRASHED/TIMEOUT/STALLED task gets
        before its TaskResult is finalised as GAVE_UP. Defaults to 0:
        retrying a TIMEOUT or STALLED task (as opposed to a CRASHED one)
        is frequently just paying the same wait again for the same stuck
        calculation, especially before `stall_timeout` is tuned to catch
        it quickly. Raise this once `stall_timeout` is set low enough that
        a retry is actually cheap, or if task_fn's failures are genuinely
        transient (e.g. sensitive to a randomised initial guess).
    kill_grace : float, default 5.0
        Seconds to wait after `terminate()` (SIGTERM) before escalating to
        `kill()` (SIGKILL) and then bounding the final `join()` by the same
        amount -- replaces today's unbounded `p.join()` after `terminate()`,
        which can hang forever if SIGTERM is ignored.
    max_tasks_per_worker : int or None, default 3
        A worker voluntarily exits (and is replaced) after this many
        SUCCESSFUL tasks, not just after a CRASHED/TIMEOUT one. task_fn
        reporting success only means it didn't raise -- it does not mean
        the engine state behind it is trustworthy (see _worker_loop's
        docstring: path_MELTS swallows its own liquidus-search failures
        and returns normally). This bounds how many further tasks can run
        on a silently-bad process before a fresh one is forced, matching
        the safety margin today's Path.path_multi gets from its hard-coded
        `index[:3]` cap. Set to None only once task_fn's whole call chain
        is confirmed to always raise on a genuine engine-level failure.
    on_progress : callable, optional
        Called with each item a task_fn pushes via `q.put(item)` (e.g. a
        single path_MELTS step), unwrapped back to exactly what task_fn
        sent. Lets a caller keep today's "partial results survive a
        timeout" behaviour instead of only getting the final per-task
        outcome.
    on_finalised : callable, optional
        Called with each task's final TaskResult (after any retries); may return new indices,
        which are queued straight away (with the same settings) -- follow-up work that depends
        on how a task ended, without waiting for the other tasks to finish. Their results are
        in the returned dict too. New indices must not repeat earlier ones.

    Returns
    -------
    dict[index -> TaskResult]
        Exactly one entry per input index, always -- including GAVE_UP
        entries for anything that never succeeded, so a truncated/failed
        run is visible in the return value instead of silently absent
        (contrast with today's multi_path, where del Results[run][-1]
        followed by `if Results[run]:` can make a killed-early run vanish
        from the output with no trace).
    """
    task_kwargs = dict(task_kwargs or {})
    indices = list(indices)
    if not indices:
        return {}
    cores = max(1, cores)               # _top_up never starts more workers than there is work for

    # One duplex pipe per worker, and nothing shared between workers. With a shared
    # multiprocessing.Queue, a worker killed while writing a message (timeout, stall) took the
    # queue's write lock with it and left half a message in the shared pipe: the supervisor then
    # waited forever in read() for the rest, and every other worker forever for the lock (seen
    # 2026-12-12, phaseDiagram_calc_v2 on a machine slowed by heavy swapping). Now a killed
    # worker can only break its own pipe, which the supervisor sees as end-of-file.
    attempts: Dict[Any, int] = {i: 1 for i in indices}  # 1 = the initial attempt
    outstanding = set(indices)          # indices without a finalised TaskResult yet
    pending = deque(indices)            # indices waiting for a free worker
    results: Dict[Any, TaskResult] = {}
    tracked_by_pid: Dict[int, _Tracked] = {}
    workers: Dict[int, _Worker] = {}

    def _spawn_worker():
        parent_conn, child_conn = _CTX.Pipe(duplex=True)
        p = _CTX.Process(
            target=_worker_loop,
            args=(task_fn, child_conn, task_kwargs, max_tasks_per_worker),
            daemon=True,
        )
        p.start()
        child_conn.close()   # the worker holds the only other end: its death reads as EOF here
        workers[p.pid] = _Worker(p, parent_conn, time.time())

    def _terminate(process):
        process.terminate()
        process.join(kill_grace)
        if process.is_alive():
            process.kill()
            process.join(kill_grace)

    def _finalise_or_retry(index, status: TaskStatus, error: Optional[str]):
        if index not in outstanding:
            return  # already finalised; ignore a stale/racing report
        if status is not TaskStatus.OK and attempts[index] < 1 + max_retries:
            attempts[index] += 1
            pending.append(index)  # goes back in for any free worker to pick up
            return
        if status is not TaskStatus.OK:
            status = TaskStatus.GAVE_UP
        results[index] = TaskResult(index, status, error, attempts=attempts[index])
        outstanding.discard(index)
        if on_finalised is not None:
            for new in on_finalised(results[index]) or ():
                if new in attempts:
                    raise ValueError(f"on_finalised returned an index that was already used: {new!r}")
                attempts[new] = 1
                outstanding.add(new)
                pending.append(new)

    def _remove(pid, status=None, error=None):
        """Drop worker `pid`: make sure its process is dead and reaped, close its pipe, and
        finalise the task it was running (if any) with `status`. Does not spawn a replacement:
        _top_up() does that while there is work left."""
        w = workers.pop(pid, None)
        if w is None:
            return
        if w.process.is_alive():
            _terminate(w.process)        # includes its own bounded join()
        else:
            w.process.join()             # reap: it has exited (no zombie / open handle)
        w.conn.close()
        t = tracked_by_pid.pop(pid, None)
        if t is not None:
            _finalise_or_retry(t.index, status or TaskStatus.CRASHED,
                               error or f"worker process died unexpectedly (exit code {w.process.exitcode})")

    def _dispatch(pid):
        """Send the next pending index to idle worker `pid`."""
        w = workers[pid]
        index = pending.popleft()
        try:
            w.conn.send((_TASK, index))
        except OSError:                  # it died between saying ready and now
            pending.appendleft(index)
            _remove(pid)
            return
        w.state = "busy"
        now = time.time()
        tracked_by_pid[pid] = _Tracked(index, w.process, now, now)

    def _handle(pid, message):
        w = workers[pid]
        tag = message[0]
        if tag == _READY:
            w.state = "idle"
        elif tag == _PROGRESS:
            if pid in tracked_by_pid:
                tracked_by_pid[pid].last_activity = time.time()
            if on_progress is not None:
                on_progress(message[1])
        elif tag == _DONE:
            _, status, error, retiring = message
            t = tracked_by_pid.pop(pid, None)
            if retiring:
                # It exits on its own now; reaped when its pipe reports EOF (or, if it has not
                # exited after kill_grace, terminated by the retiring sweep below).
                w.state = "retiring"
                w.since = time.time()
            else:
                w.state = "idle"
            if t is not None:
                _finalise_or_retry(t.index, status, error)

    def _top_up():
        """Keep enough workers alive for the work left (never more than `cores`)."""
        live = sum(1 for w in workers.values() if w.state != "retiring")
        wanted = min(cores, len(pending) + len(tracked_by_pid))
        for _ in range(wanted - live):
            _spawn_worker()

    try:
        while outstanding:
            now = time.time()

            # 1. Per-task timeout/stall check. `stall_timeout` (measured since the LAST activity)
            #    is what actually catches a hung calcEquilibriumState() call quickly; `timeout`
            #    (measured since the task started) is just the backstop for "slow but still moving".
            for pid, t in list(tracked_by_pid.items()):
                if stall_timeout is not None and now - t.last_activity > stall_timeout:
                    _remove(pid, TaskStatus.STALLED, f"no activity for over {stall_timeout}s")
                elif now - t.started > timeout:
                    _remove(pid, TaskStatus.TIMEOUT, "timed out")

            # 2. Workers that have not said they are ready within `startup_timeout` (still stuck
            #    in process bootstrap) are replaced; they hold no task, so nothing is lost.
            #    Retiring workers still alive after kill_grace are terminated.
            for pid, w in list(workers.items()):
                if w.state == "booting" and startup_timeout is not None and now - w.since > startup_timeout:
                    _remove(pid)
                elif w.state == "retiring" and now - w.since > kill_grace:
                    _remove(pid)

            # 3. Hand pending work to idle workers; start workers if there are too few.
            for pid, w in list(workers.items()):
                if pending and w.state == "idle":
                    _dispatch(pid)
            _top_up()

            # 4. Read every message that has arrived, from every worker. A worker that has died
            #    (crashed, killed, or exited after retiring) reads as EOF once its last message
            #    has been read, so its messages are never lost and its task is finalised exactly
            #    once.
            conns = {w.conn: pid for pid, w in workers.items()}
            for conn in mp_connection.wait(list(conns), timeout=0.1):
                pid = conns[conn]
                while pid in workers:
                    try:
                        message = conn.recv()
                    except (EOFError, OSError):
                        _remove(pid)
                        break
                    _handle(pid, message)
                    if not _readable(conn):
                        break

            # 5. Belt and braces: a process that is gone but whose pipe did not report EOF.
            for pid, w in list(workers.items()):
                if not w.process.is_alive() and not _readable(w.conn):
                    _remove(pid)

        return results
    finally:
        # Guaranteed cleanup: whatever happens above -- including the caller hitting Ctrl-C, or an
        # exception raised out of this loop -- every worker this call started is told to shut
        # down and is then terminated/joined. Nothing is left running with its timeout no longer
        # enforced.
        for w in workers.values():
            try:
                w.conn.send((_SHUTDOWN,))
            except OSError:
                pass
        for w in list(workers.values()):
            w.process.join(min(kill_grace, 1.0))
            if w.process.is_alive():
                _terminate(w.process)
            w.conn.close()
        workers.clear()


# ---------------------------------------------------------------------------
# multi_path, sketched against run_tasks (illustrative only -- Path.py is
# NOT changed, and this block is not imported or executed by anything).
# ---------------------------------------------------------------------------
#
# Today, Path.multi_path's batch branch spawns `cores` fresh processes per
# round running Path.path_multi (which itself loops over up to 3 indices
# before exiting), repeating rounds until every index has reported. With
# run_tasks, the per-index body of that loop becomes the task_fn -- closer
# to today's single-run Path.path() than to path_multi, since looping across
# many indices is now run_tasks's job:
#
#     def _path_task(q, i, *, Model, comp, T_path_C, P_path_bar, ...):
#         # exactly the body already inside path_multi's `for i in index:`,
#         # minus the addNodeAfter() reuse (new process per task => always a
#         # fresh MELTSdynamic(), so the "does addNodeAfter leak state after
#         # a failure" question from the plan doesn't need answering here).
#         Results, tr = path_MELTS(Model=Model, comp=comp, T_path_C=T_path_C[i],
#                                   P_path_bar=P_path_bar[i], ..., q=q, index=i)
#         if tr is False:
#             raise RuntimeError("path_MELTS reported trial failure")
#
#     results = run_tasks(
#         _path_task, range(len(T_path_C)),
#         task_kwargs=dict(Model=Model, comp=comp, T_path_C=T_path_C, P_path_bar=P_path_bar, ...),
#         cores=cores, timeout=timeout_main, max_retries=2,
#         on_progress=lambda item: Results.setdefault(item[0], {}).__setitem__(item[1], item[2]),
#     )
#     # results[i].status is TaskStatus.OK / TIMEOUT / CRASHED / GAVE_UP for
#     # every i in range(len(T_path_C)) -- including the ones that never
#     # succeeded, instead of today's silent omission from the output.


def _toy_task(q, i, *, fail_indices=(), hang_indices=(), steady_indices=()):
    """
    A deliberately trivial task_fn for the smoke test below. Must be a
    module-level function (not defined inside `if __name__ == "__main__":`,
    where the first version of this test accidentally put it) -- under the
    `spawn` context every worker re-imports this module and looks up
    `task_fn` by its qualified name, so it has to already exist as a normal
    module attribute. This is the same constraint today's Path.path_multi /
    Path.path already satisfy by being ordinary top-level functions in
    Path.py.
    """
    import random
    if i in steady_indices:
        # Several genuine progress reports, each gap well under
        # stall_timeout -- proves steady (if individually slow) progress
        # is never mistaken for a stall, even once the *cumulative* time
        # exceeds stall_timeout.
        for step in range(5):
            time.sleep(0.15)
            q.put(("progress", i, step))
        return
    if i in hang_indices:
        q.put(("progress", i, "started"))  # one report, then total silence
        time.sleep(5)  # >> stall_timeout, but < the overall `timeout` below
    if i in fail_indices:
        raise ValueError(f"synthetic failure for task {i}")
    q.put(("progress", i, "halfway"))
    time.sleep(random.uniform(0.01, 0.05))


def _quick_task(q, i, *, fail_indices=()):
    """Module-level (see _toy_task's docstring for why) task_fn for the
    high-churn zombie-leak regression test."""
    if i in fail_indices:
        raise ValueError(f"synthetic failure for task {i}")


def _flaky_task(q, i, *, fail_frac=0.3, hang_frac=0.2):
    """
    Module-level task_fn for the short-timeout/high-churn race regression
    test: a deterministic (seeded by `i`) mix of near-instant successes,
    near-instant crashes, and hangs that will always exceed the short
    timeout used below. Combined with a short `timeout` and fast
    `kill_grace`, this maximises worker spawn/kill/respawn churn -- the
    condition that produced AttributeError: 'NoneType' object has no
    attribute 'is_alive' live in an earlier version of run_tasks (a worker
    dying fast enough that its own start message was processed after it
    had already been removed).
    """
    import random
    import time
    r = random.Random(i)
    x = r.random()
    if x < hang_frac:
        time.sleep(30)
    elif x < hang_frac + fail_frac:
        raise ValueError(f"synthetic failure for task {i}")


if __name__ == "__main__":
    # Toy, MELTS-free smoke test of the pool-management logic itself:
    # plain successes, a task that always raises (max_retries=0 -> GAVE_UP
    # on the first failure, no wasted retry), a task that goes silent after
    # one report (caught by stall_timeout, much sooner than the 10s overall
    # `timeout`), and a task that makes slow-but-steady progress (never
    # mistaken for a stall). Run directly: `python -m petthermotools.mp_utils`.
    progress_seen = []
    start = time.time()
    out = run_tasks(
        _toy_task,
        range(9),
        task_kwargs=dict(fail_indices={3}, hang_indices={5}, steady_indices={8}),
        cores=4,
        timeout=10.0,
        stall_timeout=0.5,
        max_retries=0,
        on_progress=progress_seen.append,
    )
    elapsed = time.time() - start

    for i in range(9):
        print(i, out[i].status.value, out[i].attempts, out[i].error)
    print(f"elapsed: {elapsed:.1f}s")

    assert out[3].status is TaskStatus.GAVE_UP and out[3].attempts == 1
    assert "synthetic failure" in out[3].error

    assert out[5].status is TaskStatus.GAVE_UP and out[5].attempts == 1
    assert "no activity" in out[5].error  # killed by stall_timeout, not the 10s timeout

    for i in (0, 1, 2, 4, 6, 7, 8):
        assert out[i].status is TaskStatus.OK, (i, out[i])

    assert len(progress_seen) >= 6 + 5  # >=1 per quick success, 5 for the steady task

    # The whole run must finish in well under the 10s overall `timeout` --
    # proves task 5 was actually killed by stall_timeout (~0.5s after its
    # one report), not by waiting out the much larger absolute budget.
    assert elapsed < 5.0, f"took {elapsed:.1f}s -- stall_timeout does not seem to be firing"

    print("mp_utils smoke test: OK")

    # --- High-churn test for the "voluntary retirement leaks a worker"
    # bug: with max_tasks_per_worker=1, EVERY successful task retires its
    # worker, which used to be cleaned up only by the liveness sweep's
    # *next* pass -- a pass that may never come if that was also the last
    # outstanding task. Found for real, not hypothesised: a live
    # findLiq_multi run (named findLiq_multi_v2 at the time; later promoted
    # to replace the old findLiq_multi, see MAINTENANCE_NOTES.md 2026-10-10)
    # left several worker processes running (and
    # burning ~80% CPU) for 30-50+ minutes after the parent script had
    # already returned (see MAINTENANCE_NOTES.md). cores=8 with 60 tasks
    # forces dozens of spawn/retire cycles, maximising the chance of
    # catching a leak if the fix regresses.
    import multiprocessing as _mp

    fail_set = set(range(0, 60, 7))  # a scattered mix of crashes and successes
    out2 = run_tasks(
        _quick_task,
        range(60),
        task_kwargs=dict(fail_indices=fail_set),
        cores=8,
        timeout=5.0,
        max_retries=0,
        max_tasks_per_worker=1,
    )
    leaked = _mp.active_children()
    print(f"\nhigh-churn test: {len(out2)} tasks, {len(fail_set)} designed to fail, "
          f"{len(leaked)} worker process(es) still alive after run_tasks returned.")
    assert len(leaked) == 0, f"LEAK: {leaked}"
    for i in fail_set:
        assert out2[i].status is TaskStatus.GAVE_UP, (i, out2[i])
    for i in set(range(60)) - fail_set:
        assert out2[i].status is TaskStatus.OK, (i, out2[i])
    print("high-churn zombie-leak test: OK")

    # --- Short-timeout/high-churn race regression test: see _flaky_task's
    # docstring. Repeated several times since the race that produced
    # AttributeError: 'NoneType' object has no attribute 'is_alive' (found
    # live via a real findLiq_multi run against a real dataset, 10-30s
    # timeouts) is timing-dependent, not guaranteed to reproduce every
    # single run -- the point is many independent chances, none of which
    # should ever crash the supervisor itself (individual task failures,
    # i.e. GAVE_UP, are expected and fine).
    for trial in range(5):
        out3 = run_tasks(
            _flaky_task,
            range(80),
            task_kwargs=dict(fail_frac=0.3, hang_frac=0.2),
            cores=8,
            timeout=2.0,
            max_retries=1,
            max_tasks_per_worker=5,
            kill_grace=1.0,
        )
        assert len(out3) == 80
    leaked3 = _mp.active_children()
    assert len(leaked3) == 0, f"LEAK: {leaked3}"
    print("short-timeout/high-churn race regression test (5 trials, 400 tasks total): OK")
