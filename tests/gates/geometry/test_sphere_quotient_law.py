r"""The quotients of the sphere are admitted by the law that admits the quotients of :math:`\mathbb{R}^3`.

One admission law serves both bases: a group is admitted when it is its own orbit stabiliser and :meth:`Section.of
<orpheus.geometry.spatial_group.Section.of>` answers; on the sphere it must also have no translation, lattice or shift.
The population is generated (``_orbit_population.translation_free_groups``: every subgroup of the 48 signed permutations
times the five rotation kinds, and the named families), and the admitted set is held to the hand count of the
classification (8 mirror groups, 6 axial groups, :math:`O(3)`), which is written from the groups and not from the law.

Each admitted quotient is then held to oracles that read only the group's elements (its coset representatives and its
rotation part), never the section's derived data:

- the section lift is a right inverse of the orbit coordinate, bitwise, and lands on the sphere in the fundamental domain;
- the orbit coordinate is constant on orbits, under sampled elements;
- the orbit coordinate SEPARATES orbits: the lift of the coordinate of a point lies in the point's orbit, decided from the
  elements (the half a quotient map can fail, and the one a constant map passes);
- the realization is the image of the sphere, as a set: every sphere point lands in it, every point of it is the image of
  a sphere point, and its measure is the hand table's (the point, an interval of length 2 or 1, the disk, the half disk
  or the quarter disk);
- on an axial group the chart keeps the rotation axis (the axial coordinate) on every axis;
- every non-trivial entry has a wall, so the unit norm determines the column the chart drops;
- the realization's label is its walls.
"""

from __future__ import annotations

import numpy as np
import pytest

from orpheus.geometry.manifold import SPHERE, Quotient
from orpheus.geometry.symmetry import AxisRotation, FullRotation, Realization
from orpheus.geometry.transformation import RigidMotion
from tests.gates.geometry._orbit_population import sphere_hand_count, translation_free_groups

_E = np.eye(3)

#: The hand table of the realizations: (dimension, measure of the chart set, the label after the base's name).  The
#: measure is the length of an interval or the area of a planar set as a fraction of the unit disk's.
SHAPE = {
    "Trivial": (2, None, None),
    "sigma_x": (2, 1.0, "D^2"), "sigma_y": (2, 1.0, "D^2"), "sigma_z": (2, 1.0, "D^2"),
    "sigma_xy": (2, 0.5, "D^2|y>=0"), "sigma_xz": (2, 0.5, "D^2|z>=0"), "sigma_yz": (2, 0.5, "D^2|z>=0"),
    "sigma_xyz": (2, 0.25, "D^2|y>=0 & z>=0"),
    **{f"O2_{a}": (1, 2.0, "[-1,1]") for a in "xyz"},
    **{f"Dinfh_{a}": (1, 1.0, "[0,1]") for a in "xyz"},
    "O3": (0, None, "point"),
}


def _admitted_by_the_door(group: Realization) -> bool:
    try:
        SPHERE.quotient(group)
    except (ValueError, NotImplementedError):
        return False
    return True


@pytest.fixture(scope="module")
def entries() -> "dict[str, Quotient]":
    return {name: SPHERE.quotient(g) for name, g in sphere_hand_count().items()}


def _sphere_points(n: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=(n, 3))
    strata = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [-1, 0, 0], [0, -1, 0], [0, 0, -1], [0.6, 0.8, 0], [-0.6, 0, 0.8],
                       [0, 0.6, -0.8], [0.6, -0.8, 0], [0, 0.6, 0.8], [-0.48, 0.6, -0.64]], dtype=float)
    x = np.vstack([x, strata])
    return x / np.linalg.norm(x, axis=1, keepdims=True)


def _invariant(group: Realization, z: np.ndarray) -> tuple:
    """The orbit invariant of ``z`` under the identity component alone, read from the rotation part."""
    rotation = group.component.rotation
    if isinstance(rotation, FullRotation):
        return (round(float(np.linalg.norm(z)), 10),)
    if isinstance(rotation, AxisRotation):
        a = rotation.axis
        return (round(float(z[a]), 10), round(float(np.hypot(*[z[i] for i in range(3) if i != a])), 10))
    return tuple(round(float(v), 10) for v in z)


def _same_orbit(group: Realization, x: np.ndarray, y: np.ndarray) -> bool:
    """``y`` lies in the orbit of ``x``: some coset representative carries ``x`` to ``y`` modulo the identity component."""
    target = _invariant(group, y)
    return any(_invariant(group, m.linear @ x) == target for m in group.representatives)


def _sampled_linears(group: Realization, rng: np.random.Generator, n: int = 6) -> "list[np.ndarray]":
    rotation, out = group.component.rotation, []
    for m in group.representatives:
        for _ in range(n):
            Q = m.linear
            if isinstance(rotation, AxisRotation):
                Q = RigidMotion.rotation_about_axis(axis=tuple(_E[rotation.axis]), angle=rng.uniform(0, 2 * np.pi)).linear @ Q
            elif isinstance(rotation, FullRotation):
                A = np.linalg.qr(rng.normal(size=(3, 3)))[0]
                Q = (A * np.sign(np.linalg.det(A))) @ Q
            out.append(Q)
    return out


def _chart_grid(q: Quotient) -> np.ndarray:
    """The points of a 41-per-axis grid of [-1, 1]^k that the realization admits, in the chart's own shape."""
    k = q.realization.ambient_dim
    t = np.linspace(-1.0, 1.0, 41)
    if k == 1:
        return t[np.array([bool(q.realization.contains(np.array([v]))) for v in t])]
    g = np.array(np.meshgrid(t, t)).reshape(2, -1).T
    return g[np.array([bool(q.realization.contains(p[None, :])) for p in g])]


def _fail(bad: list) -> None:
    if bad:
        pytest.fail(f"{len(bad)} sphere entr(ies) disagree with the oracle: {bad[:6]}")


# -- the gates --------------------------------------------------------------------------------------------------------


def test_the_sphere_law_admits_exactly_the_hand_count() -> None:
    """Over every translation-free group the door spells (122), the sphere admits exactly the 15 of the classification."""
    population = translation_free_groups()
    hand = sphere_hand_count()
    assert len(population) == 122 and len(hand) == 15
    assert len(set(hand.values())) == 15 and set(hand.values()) <= set(population)
    admitted = {g for g in population if _admitted_by_the_door(g)}
    missing = sorted(n for n, g in hand.items() if g not in admitted)
    extra = sorted(g.name for g in admitted - set(hand.values()))
    assert not missing and not extra, f"refused but in the hand count: {missing}; admitted outside it: {extra}"


def test_the_section_lift_is_a_right_inverse_onto_the_fundamental_domain(entries: "dict[str, Quotient]") -> None:
    bad = []
    for name, q in entries.items():
        if q.by.is_trivial or q.realization.dim == 0:
            continue
        c = _chart_grid(q)
        lifted = np.asarray(q.section_lift(c))
        if np.abs(np.linalg.norm(lifted, axis=1) - 1.0).max() > 4e-16 or not q.fundamental_domain.contains(lifted):
            bad.append((name, "off the sphere or the fundamental domain"))
        if not np.array_equal(np.asarray(q.orbit_coordinates(lifted)).reshape(c.shape), c):
            bad.append((name, "pi . s != id"))
    _fail(bad)


def test_the_orbit_coordinate_is_constant_on_orbits(entries: "dict[str, Quotient]") -> None:
    rng, bad = np.random.default_rng(20261216), []
    for name, q in entries.items():
        x = _sphere_points(200, 1)
        here = np.asarray(q.orbit_coordinates(x))
        worst = max((np.abs(np.asarray(q.orbit_coordinates(x @ Q.T)) - here).max() if here.size else 0.0)
                    for Q in _sampled_linears(q.by, rng))
        if worst > 1e-15:
            bad.append((name, worst))
    _fail(bad)


def test_the_orbit_coordinate_separates_orbits(entries: "dict[str, Quotient]") -> None:
    """Two points with one coordinate are in one orbit: the lift of a point's coordinate lies in the point's orbit."""
    bad = []
    for name, q in entries.items():
        if q.by.is_trivial:
            continue
        x = _sphere_points(400, 2)
        lifted = np.asarray(q.section_lift(q.orbit_coordinates(x)))
        n = sum(not _same_orbit(q.by, a, b) for a, b in zip(x, lifted))
        if n:
            bad.append((name, n))
    _fail(bad)


def test_the_realization_is_the_image_of_the_sphere(entries: "dict[str, Quotient]") -> None:
    bad = []
    full = _chart_grid(SPHERE.quotient(Realization.mirror("x")))  # the unit disk on the grid
    for name, q in entries.items():
        dim, measure, _ = SHAPE[name]
        if q.dim != dim:
            bad.append((name, "dimension", q.dim))
        if q.by.is_trivial or dim == 0:
            continue
        if not q.realization.contains(np.asarray(q.orbit_coordinates(_sphere_points(400, 3)))):
            bad.append((name, "a sphere point lands outside the realization"))
        grid = _chart_grid(q)
        got = (grid.max() - grid.min()) if dim == 1 else len(grid) / len(full)
        if abs(got - measure) > (1e-12 if dim == 1 else 0.06):
            bad.append((name, "measure", got, measure))
    _fail(bad)


def test_an_axial_chart_keeps_its_rotation_axis(entries: "dict[str, Quotient]") -> None:
    """On every axial entry the chart reads the axial coordinate (on D_inf,h, |Omega_a|), whatever the axis: the unit norm
    determines the orbit circle's radius, the wall that is not the rotation axis."""
    bad = []
    for name, q in entries.items():
        rotation = q.by.component.rotation
        if isinstance(rotation, AxisRotation) and q._chart_columns != (rotation.axis,):
            bad.append((name, q._chart_columns))
    _fail(bad)
    w = np.linspace(0.0, 1.0, 11)
    for a in range(3):
        lifted = np.asarray(entries[f"Dinfh_{'xyz'[a]}"].section_lift(w))
        assert np.array_equal(lifted[:, a], w)


def test_every_nontrivial_entry_has_a_wall(entries: "dict[str, Quotient]") -> None:
    walled = [name for name, q in entries.items() if not q.by.is_trivial and q.section.chamber]
    assert len(walled) == 14, walled


def test_the_realization_is_labelled_by_its_walls(entries: "dict[str, Quotient]") -> None:
    bad = [(name, q.realization.name) for name, q in entries.items()
           if SHAPE[name][2] is not None and q.realization.name != SHAPE[name][2]]
    _fail(bad)
