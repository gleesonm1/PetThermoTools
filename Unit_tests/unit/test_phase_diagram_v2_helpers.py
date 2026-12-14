"""
Tier A tests for the helpers behind phaseDiagram_calc_v2's isobar chains (no alphaMELTS needed).

phaseDiagram_calc_v2 walks chains of isobars on one engine, alternately from high to low and low to
high T; these tests pin how the
grid is split into chains, which rows count as failed, which points the optional recheck
re-solves, and how replacement rows are merged back.
"""
import numpy as np
import pandas as pd
import pytest

from petthermotools import PhaseDiagrams as PD


def grid(T, P):
    """Flattened grid in phaseDiagram_calc_v2's order (meshgrid(P, T), transposed)."""
    Pm, Tm = np.meshgrid(P, T)
    return np.round(Tm.T.flatten(), 2), np.round(Pm.T.flatten(), 2)


def table(**cols):
    return pd.DataFrame(cols)


def test_one_chain_per_pressure_walked_from_hot_to_cold():
    T_flat, P_flat = grid([1000.0, 1100.0, 1200.0], [1000.0, 2000.0])
    segs = PD._isobar_segments(T_flat, P_flat, [None] * len(T_flat))
    assert [{P for _r, _T, P, _o in points} for _sid, points in segs] == [{1000.0}, {2000.0}]
    for _sid, points in segs:
        assert [T for _row, T, _P, _off in points] == [1200.0, 1100.0, 1000.0]
        assert all(P_flat[row] == P and T_flat[row] == T for row, T, P, _off in points)
    assert sorted(row for _sid, points in segs for row, _T, _P, _o in points) == list(range(len(T_flat)))


def test_chains_of_adjacent_isobars_are_balanced_and_walk_a_serpentine():
    """Each chain starts at the hot end of its first isobar, then alternates direction, so every
    step is one grid step in T or P -- never a jump from the cold end back up to the hot end."""
    T_flat, P_flat = grid([1000.0, 1100.0, 1200.0], [1000.0, 2000.0, 3000.0, 4000.0, 5000.0])
    segs = PD._isobar_segments(T_flat, P_flat, [None] * len(T_flat), n_chains=2)
    assert [[P for _r, T, P, _o in points if T == 1200.0] for _sid, points in segs] == \
        [[1000.0, 2000.0, 3000.0], [4000.0, 5000.0]]
    assert [T for _r, T, _P, _o in segs[0][1]] == [1200.0, 1100.0, 1000.0, 1000.0, 1100.0, 1200.0,
                                                   1200.0, 1100.0, 1000.0]
    assert [T for _r, T, _P, _o in segs[1][1]] == [1200.0, 1100.0, 1000.0, 1000.0, 1100.0, 1200.0]
    for _sid, points in segs:
        steps = [(abs(b[1] - a[1]), abs(b[2] - a[2])) for a, b in zip(points, points[1:])]
        assert all(dT <= 100.0 and dP <= 1000.0 and (dT == 0 or dP == 0) for dT, dP in steps)
    assert sorted(row for _sid, points in segs for row, _T, _P, _o in points) == list(range(len(T_flat)))
    assert [sid for sid, _points in segs] == ["P=1000-3000", "P=4000-5000"]


def test_scattered_points_start_each_isobar_from_the_nearer_end():
    """Refine points: the next isobar starts from whichever end is nearer in T to where the
    previous one finished (hot end on a tie)."""
    T_flat = np.array([1500.0, 1400.0, 1300.0, 1450.0, 1350.0, 1200.0, 1600.0])
    P_flat = np.array([1000.0, 1000.0, 1000.0, 2000.0, 2000.0, 3000.0, 3000.0])
    (_sid, points), = PD._isobar_segments(T_flat, P_flat, [None] * 7, n_chains=1)
    assert [(T, P) for _r, T, P, _o in points] == [
        (1500.0, 1000.0), (1400.0, 1000.0), (1300.0, 1000.0),      # first isobar: hot -> cold
        (1350.0, 2000.0), (1450.0, 2000.0),                        # 1350 is nearer 1300: upwards
        (1600.0, 3000.0), (1200.0, 3000.0)]                        # 1600 is nearer 1450: downwards


def test_max_step_up_is_one_step_of_the_temperature_grid():
    assert PD._max_step_up(np.array([1200.0, 1225.0, 1250.0, 1200.0])) == pytest.approx(25.0 * 1.001)
    assert PD._max_step_up(np.array([1300.0, 1312.5, 1400.0])) == pytest.approx(12.5 * 1.001)
    assert PD._max_step_up(np.array([1300.0, 1300.0])) == 0.0


def test_more_chains_than_isobars_gives_one_chain_per_isobar():
    T_flat, P_flat = grid([1000.0, 1100.0], [1000.0, 2000.0])
    offsets = [None] * len(T_flat)
    assert PD._isobar_segments(T_flat, P_flat, offsets, n_chains=8) == PD._isobar_segments(T_flat, P_flat, offsets)


def test_segments_are_hashable_and_carry_each_points_fO2_offset():
    T_flat, P_flat = np.array([900.0, 950.0]), np.array([500.0, 500.0])
    segs = PD._isobar_segments(T_flat, P_flat, [0.5, -1.0])
    hash(segs[0])                                   # run_tasks keys its results by segment
    assert segs[0][1] == ((1, 950.0, 500.0, -1.0), (0, 900.0, 500.0, 0.5))


def test_unconverged_flags_missing_zero_and_mass_imbalanced_rows():
    t = table(H_J=[-1e6, np.nan, 0.0, -1e6], mass_g=[100.0, np.nan, 100.0, 100.0],
              mass_g_Liq=[60.0, np.nan, 0.0, 200.0], mass_g_Ol=[40.0, np.nan, 0.0, 30.02])
    assert PD._unconverged(t).tolist() == [False, True, True, True]


def test_unconverged_uses_the_system_mass_so_an_fO2_buffer_is_not_a_failure():
    t = table(H_J=[-1e6], mass_g=[100.9], mass_g_Liq=[100.9])   # oxygen gained from a buffer
    assert PD._unconverged(t).tolist() == [False]


def test_boundary_cells_flag_both_sides_of_an_assemblage_change_only():
    T_flat, P_flat = grid([1000.0, 1100.0, 1200.0], [1000.0, 2000.0])
    liq = np.where(T_flat >= 1100.0, 100.0, 60.0)
    ol = np.where(T_flat >= 1100.0, 0.0, 40.0)
    t = table(H_J=-np.ones(len(T_flat)), mass_g=100.0 + 0 * liq, mass_g_Liq=liq, mass_g_Ol=ol)
    flag = PD._boundary_cells(t, T_flat, P_flat)
    assert flag.tolist() == (T_flat <= 1100.0).tolist()   # 1000 C and its 1100 C neighbour


def test_boundary_cells_ignore_differences_with_a_failed_neighbour():
    T_flat, P_flat = grid([1000.0, 1100.0], [1000.0])
    t = table(H_J=[-1.0, np.nan], mass_g=[100.0, np.nan], mass_g_Liq=[100.0, np.nan])
    assert not PD._boundary_cells(t, T_flat, P_flat).any()


def test_replace_rows_overwrites_whole_rows_and_adds_new_phase_columns():
    old = table(H_J=[-1.0, -2.0, -3.0], mass_g_Liq=[100.0, 50.0, 100.0], mass_g_Ol=[0.0, 50.0, 0.0])
    new = pd.DataFrame({'H_J': [-9.0], 'mass_g_Liq': [70.0], 'mass_g_Grt': [30.0]}, index=[1])
    out = PD._replace_rows(old, new)
    assert list(out.columns) == ['H_J', 'mass_g_Liq', 'mass_g_Ol', 'mass_g_Grt']
    assert out.loc[1, ['H_J', 'mass_g_Liq', 'mass_g_Grt']].tolist() == [-9.0, 70.0, 30.0]
    assert np.isnan(out.loc[1, 'mass_g_Ol'])                # not left over from the old answer
    assert out.loc[[0, 2], 'H_J'].tolist() == [-1.0, -3.0]


class _FakeEngine:
    def __init__(self, saturated=()):
        self.suppressed, self.saturated = [], list(saturated)
        self.pressure = self.temperature = None

    def setSystemProperties(self, key, value):
        assert key == "Suppress"
        self.suppressed.append(value)

    def calcSaturationState(self):
        return self.saturated


class _FakeNode:
    def __init__(self, saturated=()):
        self.engine = _FakeEngine(saturated)


@pytest.mark.parametrize("Suppress, expected", [
    (None, ["rutile", "tridymite"]),                 # same default as equilibrate_MELTS
    (["rutile", "tridymite"], ["rutile", "tridymite"]),
    ([], []),
    ("garnet", ["garnet"]),
])
def test_suppression_matches_equilibrate_MELTS(Suppress, expected):
    node = _FakeNode()
    PD._apply_suppress_to_node(node, Suppress, 1200.0, 1000.0)
    assert node.engine.suppressed == expected


def test_suppress_all_keeps_fluid_and_water_and_probes_at_T_plus_500():
    node = _FakeNode(saturated=["olivine", "fluid", "water", "spinel"])
    PD._apply_suppress_to_node(node, "All", 1200.0, 1000.0)
    assert node.engine.suppressed == ["olivine", "spinel"]
    assert (node.engine.temperature, node.engine.pressure) == (1700.0, 1000.0)
