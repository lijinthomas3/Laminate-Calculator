"""
Laminate calculator
===================
Stiffness, ply stresses and first-ply failure of a composite laminate,
using classical laminate theory (CLT).

Units used everywhere:
    stress and stiffness  MPa  (N/mm^2)
    thickness             mm
    force per width  N    N/mm
    moment per width M    N      (N.mm/mm)

Axes: x is the 0-degree direction, y is the 90-degree direction.
Ply 1 is the top ply. z is measured from the middle of the laminate and
is negative at the top.
"""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Ply:
    """One layer of material. Direction 1 is along the fibres."""

    name: str
    E1: float      # stiffness along the fibres, MPa
    E2: float      # stiffness across the fibres, MPa
    G12: float     # in-plane shear stiffness, MPa
    nu12: float    # major Poisson's ratio
    t: float       # ply thickness, mm
    # Strengths in MPa, all positive. Needed only for the failure check.
    Xt: float = None   # tension along the fibres
    Xc: float = None   # compression along the fibres
    Yt: float = None   # tension across the fibres
    Yc: float = None   # compression across the fibres
    S: float = None    # in-plane shear

    def Q(self):
        """Stiffness matrix of the ply in its own fibre directions."""
        nu21 = self.nu12 * self.E2 / self.E1
        d = 1 - self.nu12 * nu21
        return np.array([
            [self.E1 / d, self.nu12 * self.E2 / d, 0],
            [self.nu12 * self.E2 / d, self.E2 / d, 0],
            [0, 0, self.G12],
        ])


def stress_transform(angle):
    """Matrix that turns x-y stresses into fibre-direction stresses."""
    c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
    return np.array([
        [c * c, s * s, 2 * c * s],
        [s * s, c * c, -2 * c * s],
        [-c * s, c * s, c * c - s * s],
    ])


def rotated_Q(ply, angle):
    """Stiffness matrix of a ply whose fibres lie at `angle` degrees to x."""
    T = stress_transform(angle)
    R = np.diag([1, 1, 2])  # converts tensor shear strain to engineering
    return np.linalg.inv(T) @ ply.Q() @ R @ T @ np.linalg.inv(R)


def parse_layup(text):
    """Turn '[0/45/-45/90]s' into a list of angles. A final 's' mirrors it."""
    text = text.replace(" ", "")
    symmetric = text.lower().endswith("s")
    inside = text[text.index("[") + 1:text.index("]")]
    angles = [float(a) for a in inside.split("/")]
    return angles + angles[::-1] if symmetric else angles


def tsai_wu_factor(ply, stress):
    """
    How many times the load can be multiplied before the ply fails.
    `stress` is [s1, s2, t12] in the fibre directions. Below 1 means failed.
    """
    if None in (ply.Xt, ply.Xc, ply.Yt, ply.Yc, ply.S):
        raise ValueError(f"Add all five strengths to '{ply.name}' first.")
    s1, s2, t12 = stress
    F1, F2 = 1 / ply.Xt - 1 / ply.Xc, 1 / ply.Yt - 1 / ply.Yc
    F11, F22, F66 = 1 / (ply.Xt * ply.Xc), 1 / (ply.Yt * ply.Yc), 1 / ply.S**2
    F12 = -0.5 * np.sqrt(F11 * F22)
    # a*R^2 + b*R - 1 = 0, solved for the positive load factor R
    a = F11 * s1**2 + F22 * s2**2 + F66 * t12**2 + 2 * F12 * s1 * s2
    b = F1 * s1 + F2 * s2
    if a < 1e-18:  # no stress in this ply
        return np.inf
    return (-b + np.sqrt(b * b + 4 * a)) / (2 * a)


class Laminate:
    """A stack of identical plies at different angles, listed from the top."""

    def __init__(self, ply, layup):
        self.ply = ply
        self.angles = parse_layup(layup) if isinstance(layup, str) else list(layup)
        self.h = ply.t * len(self.angles)
        self.z = np.linspace(-self.h / 2, self.h / 2, len(self.angles) + 1)

    def ABD(self):
        """The A (stretching), B (coupling) and D (bending) matrices."""
        A, B, D = np.zeros((3, 3)), np.zeros((3, 3)), np.zeros((3, 3))
        for angle, z0, z1 in zip(self.angles, self.z[:-1], self.z[1:]):
            Q = rotated_Q(self.ply, angle)
            A += Q * (z1 - z0)
            B += Q * (z1**2 - z0**2) / 2
            D += Q * (z1**3 - z0**3) / 3
        return A, B, D

    def _full(self):
        A, B, D = self.ABD()
        return np.block([[A, B], [B, D]])

    def stiffness(self):
        """In-plane Ex, Ey, Gxy (MPa) and Poisson's ratio nuxy of the laminate."""
        a = np.linalg.inv(self._full())[:3, :3] * self.h
        return {"Ex": 1 / a[0, 0], "Ey": 1 / a[1, 1],
                "Gxy": 1 / a[2, 2], "nuxy": -a[0, 1] / a[0, 0]}

    def deform(self, N=(0, 0, 0), M=(0, 0, 0)):
        """Mid-plane strains and curvatures under N = (Nx, Ny, Nxy) and M."""
        result = np.linalg.solve(self._full(), np.r_[N, M].astype(float))
        return result[:3], result[3:]

    def ply_stresses(self, N=(0, 0, 0), M=(0, 0, 0)):
        """Stresses at the top and bottom of every ply, as a list of rows."""
        strain0, curvature = self.deform(N, M)
        rows = []
        for i, angle in enumerate(self.angles):
            for side, z in (("top", self.z[i]), ("bottom", self.z[i + 1])):
                xy = rotated_Q(self.ply, angle) @ (strain0 + z * curvature)
                rows.append({"ply": i + 1, "angle": angle, "side": side, "z": z,
                             "xy": xy, "12": stress_transform(angle) @ xy})
        return rows

    def first_failure(self, N=(0, 0, 0), M=(0, 0, 0)):
        """The first ply to fail (Tsai-Wu) and the load factor when it does."""
        checks = [(tsai_wu_factor(self.ply, r["12"]), r["ply"], r["angle"])
                  for r in self.ply_stresses(N, M)]
        factor, ply, angle = min(checks, key=lambda c: round(c[0], 9))
        return {"load_factor": factor, "ply": ply, "angle": angle}


# Textbook carbon/epoxy (T300/N5208), often used in worked examples.
CARBON_EPOXY = Ply("T300/N5208 carbon/epoxy", E1=181000, E2=10300, G12=7170,
                   nu12=0.28, t=0.125, Xt=1500, Xc=1500, Yt=40, Yc=246, S=68)
