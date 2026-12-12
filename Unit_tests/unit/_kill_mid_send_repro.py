"""
Repro for test_kill_mid_send.py: a worker killed while it is part-way through sending a large
result must not hang run_tasks (seen 2026-12-12 with the old shared multiprocessing.Queue: the
supervisor waited forever in read() for the rest of the message, every other worker forever for
the queue's write lock).

How it forces a kill mid-send (POSIX: relies on a worker ignoring SIGTERM):
- "hanger" tasks report once, then ignore SIGTERM and sleep, so when the stall check kills one,
  the supervisor spends `kill_grace` (1 s) waiting for it before escalating to SIGKILL;
- "writer" tasks report once at the same time, then start sending a 64 MB item while the
  supervisor is busy with a hanger. Nothing reads the pipe meanwhile, so the write is left
  part-done, and the same stall check pass (already overdue for them too) kills them mid-write.

python _kill_mid_send_repro.py <module providing run_tasks> <out.json>
"""
import json
import sys
import time

BIG = 64 * 1024 * 1024


def task(q, i):
    import signal
    q.put((i, "started"))
    if i % 2 == 0:                                   # hanger
        signal.signal(signal.SIGTERM, signal.SIG_IGN)
        time.sleep(60)
    else:                                            # writer
        time.sleep(1.3)
        q.put((i, b"x" * BIG))


def main(module_name, out_path):
    import importlib
    mod = importlib.import_module(module_name)
    t0 = time.time()
    res = mod.run_tasks(task, range(8), cores=4, timeout=60.0, stall_timeout=1.0, kill_grace=1.0,
                        max_tasks_per_worker=1, max_retries=0)
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump({"seconds": round(time.time() - t0, 1),
                   "status": {str(k): v.status.value for k, v in sorted(res.items())}}, f)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
