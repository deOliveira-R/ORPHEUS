"""The groups the encoding and the name of a group are gated over, built lazily.

Every member is a thunk, never a built group: a parametrised row names its group by label and builds it in its own
body, so a constructor that raises reddens that row alone and collection is never the failure (a production call in a
``parametrize`` argument list kills collection when the call raises).

``encoded_population`` is the population of the exact-encoding gate: the 30 groups the named constructors build, the
six rows of ``group_of``, a lattice of length 0.1, a half-shift glide, and two screw COMPONENTS (a screw is no
admitted group, so it can only be a component). The second screw has the same nearest double for its pitch as the
first and is another rational; it is the one member whose key a pitch rounded to its double does not keep apart.
``second_generating_sets`` are three pairs of generating sets of one value. ``named_groups`` is the 30 with their
names; ``generated_groups`` is the population of the name-distinctness gate.
"""
from __future__ import annotations

import functools
import itertools
from collections.abc import Callable
from typing import Any

import numpy as np

from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.spatial_group import group_of
from orpheus.geometry.symmetry import CoordinateSubspace, IdentityComponent, Lattice, Realization
from orpheus.geometry.transformation import RigidMotion

Thunk = Callable[[], Any]

NAMED_GROUP_NAMES = (
    "Trivial", "Dinfh", "Oh", "Ih", "SO3", "O3",
    *(f"sigma_{a}" for a in "xyz"), *(f"SO2_{a}" for a in "xyz"), *(f"O2_{a}" for a in "xyz"),
    *(f"C_{n}" for n in range(2, 9)), *(f"D_{n}h" for n in range(1, 9)),
)

ROWS = (
    (CoordSystem.CARTESIAN, 1), (CoordSystem.CARTESIAN, 2), (CoordSystem.CARTESIAN, 3),
    (CoordSystem.CYLINDRICAL, 1), (CoordSystem.CYLINDRICAL, 2), (CoordSystem.SPHERICAL, 1),
)


def no_lattice(d: int = 3) -> Lattice:
    return Lattice(CoordinateSubspace(d, ()), ())


def skew(axis: int) -> np.ndarray:
    """The generator of the rotation about a coordinate axis, as a 3 x 3 skew matrix."""
    w = np.zeros((3, 3))
    b, c = (axis + 1) % 3, (axis + 2) % 3
    w[c, b], w[b, c] = 1.0, -1.0
    return w


def translations(*axes: int, d: int = 3) -> tuple[tuple[np.ndarray, np.ndarray], ...]:
    return tuple((np.zeros((d, d)), np.eye(d)[i]) for i in axes)


def named_thunks() -> tuple[tuple[str, Thunk], ...]:
    """The 30 groups of the named constructors, each with the name it has always had."""
    constructors: list[Thunk] = [
        Realization.trivial, Realization.dinfh, Realization.oh, Realization.ih, Realization.so3, Realization.o3,
    ]
    for make in (Realization.mirror, Realization.so2, Realization.o2):
        constructors += [functools.partial(make, a) for a in "xyz"]
    constructors += [functools.partial(Realization.cn, n) for n in range(2, 9)]
    constructors += [functools.partial(Realization.dnh, n) for n in range(1, 9)]
    return tuple(zip(NAMED_GROUP_NAMES, constructors, strict=True))


def row_thunks() -> tuple[tuple[str, Thunk], ...]:
    return tuple((f"row {c.value} {d}", functools.partial(group_of, c, d)) for c, d in ROWS)


def screw() -> IdentityComponent:
    """The screw about z with pitch 1/3, as a component: omega = 3 skew(z), v = e_z."""
    return IdentityComponent.spanned_by(3, ((3.0 * skew(2), np.array([0.0, 0.0, 1.0])),))


def screw_near() -> IdentityComponent:
    """A screw whose pitch is another rational with the same nearest double as 1/3."""
    return IdentityComponent.spanned_by(3, ((3.000000000000001 * skew(2), np.array([0.0, 0.0, 1.0000000000000002])),))


def lattice_of_length_a_tenth() -> Realization:
    return Realization.generated_by((), (), Lattice(CoordinateSubspace(3, (0,)), (0.1,)))


def half_shift_glide() -> Realization:
    return Realization.generated_by(
        (RigidMotion(np.diag([1.0, -1.0, 1.0]), np.array([0.5, 0.0, 0.0])),), (), Lattice(CoordinateSubspace(3, (0,)), (1.0,)),
    )


def encoded_population() -> tuple[tuple[str, Thunk], ...]:
    extra: tuple[tuple[str, Thunk], ...] = (
        ("screw", screw), ("screw with a pitch of the same nearest double", screw_near),
        ("lattice 0.1", lattice_of_length_a_tenth), ("half-shift glide", half_shift_glide),
    )
    return named_thunks() + row_thunks() + extra


def second_generating_sets() -> tuple[tuple[str, Thunk, Thunk], ...]:
    """(label, one spelling, another spelling) of one value."""
    def sigmas() -> Realization:
        return Realization.generated_by(
            (RigidMotion(np.diag([1.0, 1.0, -1.0])), RigidMotion(np.diag([-1.0, 1.0, 1.0]))), (), no_lattice())

    def sigmas_and_a_product() -> Realization:
        return Realization.generated_by(
            (RigidMotion(np.diag([-1.0, 1.0, -1.0])), RigidMotion(np.diag([-1.0, 1.0, 1.0])),
             RigidMotion(np.diag([1.0, 1.0, -1.0]))), (), no_lattice())

    def doubled_twist() -> Realization:
        return Realization.generated_by((), ((skew(2), np.zeros(3)), (skew(2), np.zeros(3))), no_lattice())

    def screw_scaled() -> IdentityComponent:
        return IdentityComponent.spanned_by(3, ((6.0 * skew(2), np.array([0.0, 0.0, 2.0])),))

    return (
        ("D_2h from two mirrors and from three generators", sigmas, sigmas_and_a_product),
        ("SO(2)_z from a doubled twist and from its constructor", doubled_twist, functools.partial(Realization.so2, "z")),
        ("the screw from (6 skew, 2 e_z) and from (3 skew, e_z)", screw_scaled, screw),
    )


def _signed_permutations() -> list[np.ndarray]:
    out = []
    for p in itertools.permutations(range(3)):
        for s in itertools.product((1.0, -1.0), repeat=3):
            q = np.zeros((3, 3))
            for i, j in enumerate(p):
                q[i, j] = s[i]
            out.append(q)
    return out


@functools.cache
def generated_groups() -> dict[str, Realization]:
    """Each signed permutation alone and 150 random pairs of them, with each of the eight coordinate translation sets,
    keyed by the content digest of the group they generate, so that a group reached twice is one member. A refused
    generating set is skipped. ``default_rng(3)`` draws the pairs, one block of 150 per translation set."""
    from orpheus.values.content import content_digest

    perms = _signed_permutations()
    rng = np.random.default_rng(3)
    groups: dict[str, Realization] = {}
    for u in [(), (0,), (1,), (2,), (0, 1), (0, 2), (1, 2), (0, 1, 2)]:
        gens = [(i,) for i in range(48)] + [tuple(sorted(rng.choice(48, 2, replace=False))) for _ in range(150)]
        for gs in gens:
            try:
                g = Realization.generated_by(tuple(RigidMotion(perms[i]) for i in gs), translations(*u), no_lattice())
            except Exception:  # a generating set the door refuses is not a member
                continue
            groups.setdefault(content_digest(g), g)
    return groups
