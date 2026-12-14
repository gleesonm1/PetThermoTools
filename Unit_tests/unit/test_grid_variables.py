"""
make_grid_variables_from_phase_diagram places each result by its own T and P (no alphaMELTS needed).

It used to reshape the columns in row order, which only worked for square grids sorted by T then P.
nGibbs returns its results sorted by P, and the reshape put them in the wrong cells without an error.
"""
import numpy as np
import pandas as pd

import petthermotools as ptt


def results(T, P):
    """A phase-diagram-style table whose values encode their own (T, P): value = T + P / 1e5."""
    Tm, Pm = np.meshgrid(T, P)
    T_flat, P_flat = Tm.flatten(), Pm.flatten()
    return pd.DataFrame({"T_C": T_flat, "P_bar": P_flat,
                         "mass_g_Liq": T_flat + P_flat / 1e5,
                         "phase": [f"{t:g}/{p:g}" for t, p in zip(T_flat, P_flat)]})


def check(X, Y, Z):
    assert Z["mass_g_Liq"].shape == X.shape
    np.testing.assert_allclose(Z["mass_g_Liq"], X + Y / 1e5)


T = np.array([1100.0, 1150.0, 1200.0, 1250.0])
P = np.array([1000.0, 2000.0, 3000.0])


def test_any_row_order_and_a_non_square_grid():
    df = results(T, P)
    for order in (["T_C", "P_bar"], ["P_bar", "T_C"]):
        X, Y, Z = ptt.make_grid_variables_from_phase_diagram(df.sort_values(order), "T_C", "P_bar")
        assert X.shape == (len(P), len(T))
        check(X, Y, Z)
    shuffled = df.sample(frac=1, random_state=0)
    check(*ptt.make_grid_variables_from_phase_diagram(shuffled, "T_C", "P_bar"))


def test_swapped_axes():
    X, Y, Z = ptt.make_grid_variables_from_phase_diagram(results(T, P), x_col="P_bar", y_col="T_C")
    assert X.shape == (len(T), len(P))
    np.testing.assert_allclose(Z["mass_g_Liq"], Y + X / 1e5)


def test_missing_points_are_nan_and_text_columns_are_kept():
    df = results(T, P)
    df = df[~((df["T_C"] == 1150) & (df["P_bar"] == 2000))]
    X, Y, Z = ptt.make_grid_variables_from_phase_diagram(df, "T_C", "P_bar")
    hole = (X == 1150) & (Y == 2000)
    assert np.isnan(Z["mass_g_Liq"][hole]).all()
    np.testing.assert_allclose(Z["mass_g_Liq"][~hole], (X + Y / 1e5)[~hole])
    assert Z["phase"][hole][0] is None
    assert Z["phase"][(X == 1250) & (Y == 1000)][0] == "1250/1000"
