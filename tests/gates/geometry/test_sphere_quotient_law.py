r"""The quotients of the sphere are admitted by the law that admits the quotients of :math:`\mathbb{R}^3`.

One admission law serves both bases: a group is admitted when the base answers that each of its generators maps it onto
itself (the sphere refuses a motion that moves its centre), it is its own orbit stabiliser and :meth:`Section.of
<orpheus.geometry.spatial_group.Section.of>` answers.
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

Two more read the law's refusals and its convention: every refusal of the population is a ``ValueError`` with its reason
(none a ``NotImplementedError``), and the dropped column is equivariant under the permutations of the axes except on the
13 pairs of the finite groups with several walls, where it is a declared convention.
"""

from __future__ import annotations

import collections

import numpy as np
import pytest

from orpheus.geometry.manifold import SPHERE, SphereQuotient
from orpheus.geometry.symmetry import AxisRotation, FullRotation, NoRotation, Realization
from orpheus.geometry.transformation import RigidMotion
from tests.gates.geometry._orbit_population import sphere_hand_count, translation_free_groups

_E = np.eye(3)

#: The hand table of the realizations: (dimension, measure of the chart set, the label after the base's name).  The
#: measure is the length of an interval or the area of a planar set as a fraction of the unit disk's; ``None`` where the
#: chart is no planar set (the trivial group's, which is the sphere itself, and the point).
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
def entries() -> "dict[str, SphereQuotient]":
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
    rotation = group.rotation_subgroup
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
    rotation, out = group.rotation_subgroup, []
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


def _chart_grid(q: SphereQuotient) -> np.ndarray:
    """The points of a 41-per-axis grid of [-1, 1]^k that the realization admits, in the chart's own shape; on a chart
    that is the sphere itself (the trivial group's, three columns) a seeded set of points of the sphere."""
    k = q.realization.ambient_dim
    if k == 3:
        return _sphere_points(400, 5)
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


def test_the_section_lift_is_a_right_inverse_onto_the_fundamental_domain(entries: "dict[str, SphereQuotient]") -> None:
    bad = []
    for name, q in entries.items():
        if q.realization.dim == 0:
            continue
        c = _chart_grid(q)
        lifted = np.asarray(q.section_lift(c))
        if np.abs(np.linalg.norm(lifted, axis=1) - 1.0).max() > 4e-16 or not q.fundamental_domain.contains(lifted):
            bad.append((name, "off the sphere or the fundamental domain"))
        if not np.array_equal(np.asarray(q.orbit_coordinates(lifted)).reshape(c.shape), c):
            bad.append((name, "pi . s != id"))
    _fail(bad)


def test_the_orbit_coordinate_is_constant_on_orbits(entries: "dict[str, SphereQuotient]") -> None:
    rng, bad = np.random.default_rng(20261216), []
    for name, q in entries.items():
        x = _sphere_points(200, 1)
        here = np.asarray(q.orbit_coordinates(x))
        worst = max((np.abs(np.asarray(q.orbit_coordinates(x @ Q.T)) - here).max() if here.size else 0.0)
                    for Q in _sampled_linears(q.by, rng))
        if worst > 1e-15:
            bad.append((name, worst))
    _fail(bad)


def test_the_orbit_coordinate_separates_orbits(entries: "dict[str, SphereQuotient]") -> None:
    """Two points with one coordinate are in one orbit: the lift of a point's coordinate lies in the point's orbit."""
    bad = []
    for name, q in entries.items():
        x = _sphere_points(400, 2)
        lifted = np.asarray(q.section_lift(q.orbit_coordinates(x)))
        n = sum(not _same_orbit(q.by, a, b) for a, b in zip(x, lifted))
        if n:
            bad.append((name, n))
    _fail(bad)


def test_the_realization_is_the_image_of_the_sphere(entries: "dict[str, SphereQuotient]") -> None:
    bad = []
    full = _chart_grid(SPHERE.quotient(Realization.mirror("x")))  # the unit disk on the grid
    for name, q in entries.items():
        dim, measure, _ = SHAPE[name]
        if q.dim != dim:
            bad.append((name, "dimension", q.dim))
        if dim == 0:
            continue
        if not q.realization.contains(np.asarray(q.orbit_coordinates(_sphere_points(400, 3)))):
            bad.append((name, "a sphere point lands outside the realization"))
        if measure is None:  # the chart is the sphere itself, no planar set: the realization is the base, by hand
            if q.realization != SPHERE:
                bad.append((name, "the chart of the trivial group is not the sphere", q.realization.name))
            continue
        grid = _chart_grid(q)
        got = (grid.max() - grid.min()) if dim == 1 else len(grid) / len(full)
        if abs(got - measure) > (1e-12 if dim == 1 else 0.06):
            bad.append((name, "measure", got, measure))
    _fail(bad)


def test_an_axial_chart_keeps_its_rotation_axis(entries: "dict[str, SphereQuotient]") -> None:
    """On every axial entry the chart reads the axial coordinate (on D_inf,h, |Omega_a|), whatever the axis: the unit norm
    determines the orbit circle's radius, the wall that is not the rotation axis."""
    bad = []
    for name, q in entries.items():
        rotation = q.by.rotation_subgroup
        if isinstance(rotation, AxisRotation) and q._chart_columns != (rotation.axis,):
            bad.append((name, q._chart_columns))
    _fail(bad)
    w = np.linspace(0.0, 1.0, 11)
    for a in range(3):
        lifted = np.asarray(entries[f"Dinfh_{'xyz'[a]}"].section_lift(w))
        assert np.array_equal(lifted[:, a], w)


def test_every_nontrivial_entry_has_a_wall(entries: "dict[str, SphereQuotient]") -> None:
    walled = [name for name, q in entries.items() if not q.by.is_trivial and q.section.chamber]
    assert len(walled) == 14, walled


def test_the_realization_is_labelled_by_its_walls(entries: "dict[str, SphereQuotient]") -> None:
    bad = [(name, q.realization.name) for name, q in entries.items()
           if SHAPE[name][2] is not None and q.realization.name != SHAPE[name][2]]
    _fail(bad)


def _refusal_kind(group: Realization) -> str:
    """How the sphere answers ``group``: admitted, refused as not its own stabiliser, refused by a tagged boundary of the
    section, or ``"not implemented"``, which no translation-free group should meet."""
    try:
        SPHERE.quotient(group)
    except NotImplementedError:
        return "not implemented"
    except ValueError as err:
        if "An orbit space is named by its stabiliser" in str(err):
            return "stabiliser"
        if "SCOPE-BOUNDARY[" in str(err):
            return "section"
        return "other"
    return "admitted"


def test_every_refusal_on_the_sphere_is_a_value_error_with_its_reason() -> None:
    """Over the 122 translation-free groups the sphere answers each with its reason, told apart by type: 15 admitted, 10
    refused as not their own stabiliser (:math:`SO(2)_a`, :math:`SO(3)`, and :math:`C_{\\infty h}` and :math:`D_\\infty`
    about each axis, whose orbits are those of :math:`D_{\\infty h}` about it), 97 by a tagged boundary of the section, and
    none by a ``NotImplementedError`` (until the stabiliser of the six was spelled, they met "not spelled; no shipped
    member reaches this")."""
    population = translation_free_groups()
    kinds = collections.Counter(_refusal_kind(g) for g in population)
    assert dict(kinds) == {"admitted": 15, "stabiliser": 10, "section": 97}, dict(kinds)
    flipped = [g for g in population if isinstance(g.rotation_subgroup, AxisRotation) and g.orbit_stabiliser != g
               and any(m.linear[g.rotation_subgroup.axis, g.rotation_subgroup.axis] < 0.0 for m in g.representatives)]
    assert len(flipped) == 6, [g.name for g in flipped]
    for g in flipped:
        letter = "xyz"[g.rotation_subgroup.axis]
        assert g.orbit_stabiliser == Realization.dinfh(letter), g.name
        with pytest.raises(ValueError, match=f"is the orbit space S\\^2/{g.orbit_stabiliser.name}:"):
            SPHERE.quotient(g)


def _conjugate(group: Realization, P: np.ndarray) -> Realization:
    """:math:`P G P^T` for a permutation matrix :math:`P`, built from the conjugated representatives and generators."""
    from orpheus.geometry.symmetry import CoordinateSubspace, Lattice

    return Realization.generated_by(
        tuple(RigidMotion(P @ m.linear @ P.T) for m in group.representatives),
        tuple((P @ W @ P.T, np.zeros(3)) for W in group.rotation_generators),
        Lattice(CoordinateSubspace(3, ()), ()),
    )


def test_the_dropped_column_is_equivariant_except_on_the_finite_groups_with_several_walls(
        entries: "dict[str, SphereQuotient]") -> None:
    """The dropped column is a theorem on the axial and full rotation groups and a declared convention on a finite group
    (the first wall): over the 15 entries and the 6 permutations of the axes (90 pairs), the conjugate entry
    :math:`P G P^T` keeps the image under :math:`P` of the columns :math:`G` keeps on 77 pairs, and on 13 it does not,
    all 13 on the finite groups with several walls (``sigma_xy``, ``sigma_xz``, ``sigma_yz``, ``sigma_xyz``), where only a
    permutation of the group's own walls would avoid it."""
    import itertools

    by_group = {q.by: name for name, q in entries.items()}
    pairs, moved = 0, []
    for name, q in entries.items():
        for perm in itertools.permutations(range(3)):
            P = np.eye(3)[list(perm)]
            conjugate = _conjugate(q.by, P)
            assert conjugate in by_group, (name, perm)
            pairs += 1
            if q.realization.dim == 0:
                continue
            image = sorted(int(np.flatnonzero(P[:, c])[0]) for c in q._chart_columns)
            if image != sorted(entries[by_group[conjugate]]._chart_columns):
                moved.append((name, perm))
    assert pairs == 90
    assert len(moved) == 13, moved
    assert {name for name, _ in moved} == {"sigma_xy", "sigma_xz", "sigma_yz", "sigma_xyz"}, moved
    assert all(isinstance(entries[name].by.rotation_subgroup, NoRotation) and len(entries[name].section.chamber) >= 2
               for name, _ in moved)
