"""
Tier A test for run_tasks's on_finalised hook (spawned workers, no alphaMELTS needed).

phaseDiagram_calc uses it to queue the rest of a chain as soon as that chain stops, instead of
waiting for every other chain to finish first.
"""
import pytest

from petthermotools.mp_utils import run_tasks, TaskStatus, _quick_task


def test_follow_up_tasks_are_run_and_reported():
    """Each task i < 10 queues i + 10 when it ends; a failed task's follow-up still runs."""
    seen = []

    def follow_up(res):
        seen.append((res.index, res.status))
        return [res.index + 10] if res.index < 10 else []

    out = run_tasks(_quick_task, [0, 1, 2], task_kwargs={'fail_indices': (1, 12)}, cores=2,
                    timeout=60.0, max_tasks_per_worker=1, on_finalised=follow_up)
    assert sorted(out) == [0, 1, 2, 10, 11, 12]
    assert {i for i, r in out.items() if r.status is not TaskStatus.OK} == {1, 12}
    assert sorted(i for i, _s in seen) == [0, 1, 2, 10, 11, 12]


def test_a_repeated_index_is_refused():
    with pytest.raises(ValueError, match="already used"):
        run_tasks(_quick_task, [0, 1], cores=1, timeout=60.0, on_finalised=lambda res: [1 - res.index])
