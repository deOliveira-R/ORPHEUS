"""The 26 rigid motions of the membership gate G2a, with the membership each one has in the four groups it reads.

The columns are ``group_of(CARTESIAN, 1)`` (the slab), ``group_of(CYLINDRICAL, 1)``, ``group_of(SPHERICAL, 1)`` and
``group_of(CARTESIAN, 2)``; ``T`` is member and ``F`` is not. The first three columns are what ``Chart(c).contains`` answered
(captured by ``capture_u2.py`` on the tree that still held ``Chart``; deleted at W6 U6, in the git history); the fourth is the hand predicate "the linear part is
the identity or the mirror about z, and the translation lies along e_z".
"""
from __future__ import annotations

import numpy as np

from orpheus.geometry.transformation import RigidMotion as M

_E = np.eye(3)


def motions_with_membership() -> list[tuple[str, M, str]]:
    r, t, rot = M.reflection, M.translation_by, M.rotation_about_axis
    s4, c4 = np.sin(0.4), np.cos(0.4)
    return [
        ("identity", M.identity(3), "TTTT"),
        ("mirror x=0", r(normal=_E[0]), "FTTF"),
        ("mirror y=0", r(normal=_E[1]), "TTTF"),
        ("mirror z=0", r(normal=_E[2]), "TTTT"),
        ("mirror (1,1,0)", r(normal=(1, 1, 0)), "FTTF"),
        ("mirror x=1", r(normal=_E[0], offset=1.0), "FFFF"),
        ("half-turn z", rot(axis=_E[2], angle=np.pi), "FTTF"),
        ("half-turn x", rot(axis=_E[0], angle=np.pi), "TTTF"),
        ("half-turn y", rot(axis=_E[1], angle=np.pi), "FTTF"),
        ("quarter-turn z", rot(axis=_E[2], angle=np.pi / 2), "FTTF"),
        ("turn z 0.7", rot(axis=_E[2], angle=0.7), "FTTF"),
        ("turn z -2.1", rot(axis=_E[2], angle=-2.1), "FTTF"),
        ("turn x 0.7", rot(axis=_E[0], angle=0.7), "TFTF"),
        ("turn y 0.3", rot(axis=_E[1], angle=0.3), "FFTF"),
        ("turn (1,1,1) 2pi/3", rot(axis=(1, 1, 1), angle=2 * np.pi / 3), "FFTF"),
        ("inversion", M.inversion(3), "FTTF"),
        ("+e_x", t(_E[0]), "FFFF"),
        ("+e_y", t(_E[1]), "TFFF"),
        ("+e_z", t(_E[2]), "TTFT"),
        ("-3.3 e_z", t(-3.3 * _E[2]), "TTFT"),
        ("(1,1,1)", t((1, 1, 1)), "FFFF"),
        ("mirror z then +0.5 e_z", t(0.5 * _E[2]) @ r(normal=_E[2]), "TTFT"),
        ("mirror x then +0.5 e_y", t(0.5 * _E[1]) @ r(normal=_E[0]), "FFFF"),
        ("turn z 0.7 then +0.9 e_z", t(0.9 * _E[2]) @ rot(axis=_E[2], angle=0.7), "FTFF"),
        ("turn z 0.7 then +e_x", t(_E[0]) @ rot(axis=_E[2], angle=0.7), "FFFF"),
        ("mirror (-sin .4, cos .4, 0)", r(normal=(-s4, c4, 0)), "FTTF"),
    ]
