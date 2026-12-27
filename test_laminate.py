"""Checks against known results. Run with:  python test_laminate.py"""

from dataclasses import replace

import numpy as np

from laminate import CARBON_EPOXY, Laminate, parse_layup, stress_transform, tsai_wu_factor

# The [0/30/-45] carbon/epoxy laminate with 5 mm plies is a worked example in
# A. K. Kaw, Mechanics of Composite Materials (chapter 4).
THICK = replace(CARBON_EPOXY, t=5.0)


def test_kaw_ABD():
    A, B, D = Laminate(THICK, "[0/30/-45]").ABD()
    # Book values are in Pa.m, Pa.m^2 and Pa.m^3; converted here to N/mm, N, N.mm
    A_book = np.array([[17.39, 3.884, 0.5663], [3.884, 4.533, -1.141], [0.5663, -1.141, 4.525]]) * 1e5
    B_book = np.array([[-3.129, 0.9855, -1.072], [0.9855, 1.158, -1.072], [-1.072, -1.072, 0.9855]]) * 1e6
    D_book = np.array([[33.43, 6.461, -5.240], [6.461, 9.320, -5.596], [-5.240, -5.596, 7.663]]) * 1e6
    for mine, book in ((A, A_book), (B, B_book), (D, D_book)):
        assert np.allclose(mine, book, rtol=2e-3)


def test_kaw_strains():
    strain, curvature = Laminate(THICK, "[0/30/-45]").deform(N=(1, 1, 0))  # 1000 N/m
    assert np.allclose(strain, [3.123e-7, 3.492e-6, -7.598e-7], rtol=2e-3)
    assert np.allclose(curvature, np.array([2.971e-5, -3.285e-4, 4.101e-4]) / 1000, rtol=2e-3)


def test_kaw_tsai_wu():
    # 60-degree ply under (2, -3, 4) MPa: the book gives a load factor of 22.39
    stress = stress_transform(60) @ np.array([2, -3, 4])
    assert np.isclose(tsai_wu_factor(CARBON_EPOXY, stress), 22.39, rtol=2e-3)


def test_quasi_isotropic():
    s = Laminate(CARBON_EPOXY, "[0/45/-45/90]s").stiffness()
    assert np.isclose(s["Ex"], s["Ey"])
    assert np.isclose(s["Gxy"], s["Ex"] / (2 * (1 + s["nuxy"])))


def test_single_direction_gives_ply_values():
    s = Laminate(CARBON_EPOXY, "[0/0/0/0]").stiffness()
    assert np.isclose(s["Ex"], CARBON_EPOXY.E1) and np.isclose(s["Ey"], CARBON_EPOXY.E2)


def test_symmetric_has_no_coupling():
    _, B, _ = Laminate(CARBON_EPOXY, "[0/30/-45]s").ABD()
    assert np.allclose(B, 0, atol=1e-6)


def test_stresses_balance_the_load():
    lam, N, M = Laminate(CARBON_EPOXY, "[0/30/-45/90]"), (50, 20, -10), (3, -2, 1)
    rows = lam.ply_stresses(N, M)
    force, moment = np.zeros(3), np.zeros(3)
    for top, bottom in zip(rows[::2], rows[1::2]):
        z0, z1, s0, s1 = top["z"], bottom["z"], top["xy"], bottom["xy"]
        force += (s0 + s1) / 2 * (z1 - z0)
        moment += (z1 - z0) / 6 * (s0 * (2 * z0 + z1) + s1 * (z0 + 2 * z1))
    assert np.allclose(force, N) and np.allclose(moment, M)


def test_layup_text():
    assert parse_layup("[0/45/-45]s") == [0, 45, -45, -45, 45, 0]


if __name__ == "__main__":
    for name, check in list(globals().items()):
        if name.startswith("test_"):
            check()
            print("passed ", name)
