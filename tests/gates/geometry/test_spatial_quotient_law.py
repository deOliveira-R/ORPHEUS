r"""The quotients of :math:`\mathbb{R}^3` are a law, not a table (ruling B1 of U3b, ``scratch/ontology/w6/open/U3/rulings_U3b.md``).

The population is GENERATED and written down: every group spanned by up to three of nine signed-permutation generators,
one of five rotation kinds and one of eight translation sets, deduplicated by group equality; the gates read the table
of the admitted groups (``_spatial_population.py``), and ``test_the_rule_derives_the_table`` holds the rule to it.  The law admits a group when it is
its own orbit stabiliser and :meth:`Section.of <orpheus.geometry.spatial_group.Section.of>` answers; the six rows of
:func:`~orpheus.geometry.spatial_group.group_of` are six of the admitted groups, and the others (31 of 37) are quotients no
row names.  The 37th is :math:`E(3)`, whose orbit space is a point (the section with no axes and no wall), admitted since
the section of a transitive group was spelled; its orbit is all of space, one point modulo the translations.  Each admitted quotient is then held to an oracle that reads only the group's ELEMENTS (its representatives, its
rotation and its translations), never :class:`~orpheus.geometry.orbit_volume.OrbitVolume` nor the section's derived data:

- the orbit volume through a section point, counted or measured from the orbit itself, against ``orbit_volume.at`` read at
  the point's :attr:`~orpheus.geometry.manifold.FlatQuotient.radial_column`;
- the section lift is a right inverse of the orbit coordinate, bitwise;
- the orbit coordinate is constant on orbits, under sampled elements with random rotation angles and translations;
- the orbit space's dimension is 3 minus the generic orbit dimension;
- the flat orbit space has no barycentre, and the reason is the oracle's: the orbit mean is injective (no translation, no
  lattice, every section axis fixed by every element) for the trivial group alone among the tabled groups.
"""

from __future__ import annotations

import collections

import numpy as np
import pytest

from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.manifold import SPHERE, Quotient, RealSpace
from orpheus.geometry.spatial_group import Section, group_of
from orpheus.geometry.symmetry import AxisRotation, FullRotation, NoRotation, Realization
from orpheus.geometry.transformation import RigidMotion
from tests.gates.geometry._spatial_population import TABLE, derived_groups, tabled_groups

E3 = RealSpace(3)
_E = np.eye(3)
ROWS = [(CoordSystem.CARTESIAN, 1), (CoordSystem.CARTESIAN, 2), (CoordSystem.CARTESIAN, 3),
        (CoordSystem.CYLINDRICAL, 1), (CoordSystem.CYLINDRICAL, 2), (CoordSystem.SPHERICAL, 1)]


@pytest.fixture(scope="module")
def law() -> "list[Realization]":
    """The admitted groups, read from the table (``_spatial_population.TABLE``; the rule is held to it below)."""
    return list(tabled_groups())


# -- the oracle: the group's elements only ---------------------------------------------------------------------------------


def _ball(p: int) -> float:
    v = {0: 1.0, 1: 2.0}
    for k in range(2, p + 1):
        v[k] = v[k - 2] * 2 * np.pi / k
    return v[p]


def _oracle_orbit(g: Realization, x: np.ndarray) -> "tuple[float, float | None]":
    """The orbit volume through ``x`` per unit measure of the translations, and the radius it is a power of (``None`` for
    a finite orbit): the count of distinct images modulo the translations, or the measure of the orbit's circles/sphere."""
    U = list(g.component.translations.axes)
    if len(U) == 3:
        return 1.0, None  # a transitive group: the orbit is all of space, one point modulo the translations

    def mod_u(v: np.ndarray) -> np.ndarray:
        v = np.array(v, dtype=float)
        v[U] = 0.0
        return v

    images = [mod_u(m.linear @ x) for m in g.representatives]
    rotation = g.component.rotation
    if isinstance(rotation, NoRotation):
        return float(len({tuple(np.round(p, 9)) for p in images})), None
    if isinstance(rotation, FullRotation):
        r = float(np.linalg.norm(mod_u(x)))
        return 4 * np.pi * r * r, r
    a = rotation.axis
    if all(i in U for i in range(3) if i != a):
        return float(len({tuple(np.round(p, 9)) for p in images})), None
    rho = float(np.hypot(*[mod_u(x)[i] for i in range(3) if i != a]))
    heights = {round(p[a], 9) for p in images} if a not in U else {0.0}
    return len(heights) * 2 * np.pi * rho, rho


def _sampled_elements(g: Realization, rng: np.random.Generator, n: int = 6) -> "list[tuple[np.ndarray, np.ndarray]]":
    rotation, out = g.component.rotation, []
    for m in g.representatives:
        for _ in range(n):
            Q = m.linear
            if isinstance(rotation, AxisRotation):
                Q = RigidMotion.rotation_about_axis(axis=tuple(_E[rotation.axis]), angle=rng.uniform(0, 2 * np.pi)).linear @ Q
            elif isinstance(rotation, FullRotation):
                A = np.linalg.qr(rng.normal(size=(3, 3)))[0]
                Q = (A * np.sign(np.linalg.det(A))) @ Q
            t = m.translation.copy()
            for a in g.component.translations.axes:
                t[a] += rng.uniform(-3, 3)
            out.append((Q, t))
    return out


def _mean_is_injective(g: Realization, section_axes: "tuple[int, ...]") -> bool:
    rotation = g.component.rotation
    if g.component.translations.axes or g.lattice.axes.axes or isinstance(rotation, FullRotation):
        return False
    lin = g.linear_part().representatives
    return all(
        (not isinstance(rotation, AxisRotation) or rotation.axis == ax) and all(np.array_equal(m.linear[:, ax], _E[ax]) for m in lin)
        for ax in section_axes
    )


def _fail(bad: "list[tuple] | list[str]") -> None:
    if bad:
        groups = sorted({b if isinstance(b, str) else b[0] for b in bad})
        pytest.fail(f"{len(groups)} law-admitted quotient(s) disagree with the oracle ({len(bad)} readings): {groups}; first: {bad[:3]}")


# -- the gates -------------------------------------------------------------------------------------------------------------


def test_the_rule_derives_the_table() -> None:
    """The population derived by the rule equals the table as a set, both ways, each difference named (about 70 s, the
    rule's cost; the other gates read the table).  Mutations: a row dropped from the table, and a row added that the
    rule does not admit (``T_z:SO2_z``, not its own stabiliser), each redden this gate."""
    derived, tabled = set(derived_groups()), set(tabled_groups())
    assert len(tabled) == len(TABLE) == 37
    assert not (derived - tabled), sorted(g.name for g in derived - tabled)
    assert not (tabled - derived), sorted(g.name for g in tabled - derived)


def test_the_law_admits_37_groups_and_the_six_rows_among_them(law: "list[Realization]") -> None:
    assert len(law) == 37
    rows = [group_of(c, d) for c, d in ROWS]
    assert sum(r in law for r in rows) == 6
    assert all(isinstance(E3.quotient(g), Quotient) for g in law)


def test_the_orbit_volume_is_the_orbits_own_measure(law: "list[Realization]") -> None:
    rng, bad = np.random.default_rng(20261216), []
    for g in law:
        q = E3.quotient(g)
        v, S = q.orbit_volume, q.section
        for _ in range(3):
            x = S.lift(np.abs(rng.uniform(0.2, 1.5, size=S.dimension)))
            vol, r = _oracle_orbit(g, x)
            pred = v.constant if r is None else float(v.at(np.array([abs(x[q.radial_column])]))[0])
            if abs(vol - pred) > 1e-9 * max(1.0, vol):
                bad.append((g.name, vol, pred))
    _fail(bad)


def test_the_section_lift_is_a_right_inverse_bitwise(law: "list[Realization]") -> None:
    rng, bad = np.random.default_rng(1), []
    for g in law:
        q = E3.quotient(g)
        S = q.section
        c = np.abs(rng.uniform(0.2, 1.5, size=(50, S.dimension)))
        c = c[:, 0] if S.dimension == 1 else c
        back = np.asarray(q.orbit_coordinates(q.section_lift(c)))
        if not np.array_equal(back.reshape(np.shape(c)), c):
            bad.append(g.name)
    _fail(bad)


def test_the_orbit_coordinate_is_constant_on_orbits(law: "list[Realization]") -> None:
    rng, bad = np.random.default_rng(2), []
    for g in law:
        q = E3.quotient(g)
        X = rng.normal(size=(40, 3))
        here = np.asarray(q.orbit_coordinates(X))
        worst = max(np.abs(np.asarray(q.orbit_coordinates(X @ Q.T + t)) - here).max(initial=0.0) for Q, t in _sampled_elements(g, rng))
        if worst > 1e-12:
            bad.append((g.name, worst))
    _fail(bad)


def test_the_dimension_law(law: "list[Realization]") -> None:
    probe = np.random.default_rng(3).normal(size=(6, 3))
    bad = [g.name for g in law
           if E3.quotient(g).dim != 3 - (0 if g.lie_dimension == 0 else g.generic_orbit_dimension(probe))]
    _fail(bad)


def test_the_flat_arm_has_no_barycentre_because_the_mean_identifies_only_the_trivial_group_s_orbits(
    law: "list[Realization]",
) -> None:
    """The orbit mean is a member of the sphere's orbit spaces, not of the flat ones, and the injectivity oracle
    (``_mean_is_injective``) is the reason: among the tabled groups it admits the trivial group and no other.  A linear
    group that moves something has vectors whose orbit mean is 0, the mean of the origin's orbit, and a group with
    translations or a lattice has orbits with no mean, so on a flat base the mean tells the orbits apart for the trivial
    group alone, where it is the identity.  On the sphere the norm gives back what the mean loses for some groups, so the
    sphere arm keeps the member with its named refusal (``test_spatial_quotient.py``, G3k).  The positive control: the
    sphere arm has the member.  Reddens: a flat orbit space that answers a barycentre, or a tabled group other than the
    trivial one whose orbit mean the oracle calls injective."""
    assert hasattr(SPHERE.quotient(Realization.mirror("x")), "barycentre")
    _fail([g.name for g in law if hasattr(E3.quotient(g), "barycentre")])
    admitted = {g.name for g in law if _mean_is_injective(g, E3.quotient(g).section.subspace.axes)}
    assert admitted == {Realization.trivial().name}, admitted


#: The scales of the isotropy law, from the least subnormal to near the largest double.
_TINY = np.finfo(float).tiny
SCALES = (5e-324, 1e-300, 1e-100, 1e-15, 1e-12, 1e-9, 1.0, 1e6, 1e9, 1e100, 1e160, 1e300)


def test_the_isotropy_is_scale_free(law: "list[Realization]") -> None:
    r"""The action is linear, so :math:`G_{\lambda x} = G_x` for every :math:`\lambda > 0`: at a generic point of the
    chamber, at a point on each wall, and at a point on every wall at once, read at twelve scales from 5e-324 to 1e300.

    A scaled point is read only where the double ``s * x`` has the direction of :math:`\lambda x`: no coordinate underflows
    to zero, and no two nonzero coordinates are subnormal-rounded against each other (at 5e-324 the generic point's 0.45
    and 0.3 round to 0, and the double is then a point on a wall, whose isotropy is rightly larger).  The unit point on the
    section's first axis keeps its direction at every scale, so every scale is read on at least one point of every group.

    Beside each point on a wall, the two points :math:`10^{-13}` of the point's size off that wall, on either side, are
    read at the same twelve scales: within the membership tolerance they are the wall point, so their isotropy is the
    wall point's at every scale, and the entry check, which reads the walls, admits the one outside the chamber at every
    scale too (an absolute wall tolerance admitted it at 1 and refused it at 1e6)."""
    bad, read = [], collections.Counter()
    for g in law:
        q = E3.quotient(g)
        S = q.section
        generic = np.array([0.7, 0.45, 0.3][: S.dimension])
        points = [(S.lift(generic), None)] + ([(S.lift(np.eye(S.dimension)[0]), None)] if S.dimension else [])
        for j, (column, _) in enumerate(S.chamber):
            p = generic.copy()
            p[S.subspace.axes.index(column)] = 0.0
            on_wall = S.lift(p)
            points.append((on_wall, None))
            for side in (-1.0, 1.0):
                near = on_wall.copy()
                near[column] = side * 1e-13 * float(np.abs(on_wall).max())
                points.append((near, on_wall))
        if S.chamber:
            p = generic.copy()
            for column, _ in S.chamber:
                p[S.subspace.axes.index(column)] = 0.0
            points.append((S.lift(p), None))
        for x, wall_point in points:
            c = x
            here = q.isotropy(x)
            if wall_point is not None and here != q.isotropy(wall_point):
                bad.append((g.name[:30], c.tolist(), 1.0, "off the wall point", here.name[:30]))
            for s in SCALES:
                y = s * x
                if not np.array_equal(y == 0, x == 0) or (np.count_nonzero(x) > 1 and np.abs(y[x != 0]).min() < _TINY):
                    continue
                read[(g, s)] += 1
                try:
                    there = q.isotropy(s * x)
                except ValueError as err:
                    bad.append((g.name[:30], c.tolist(), s, str(err)[:40]))
                    continue
                if there != here:
                    bad.append((g.name[:30], c.tolist(), s, there.name[:30], here.name[:30]))
    unread = [(g.name[:30], s) for g in law for s in SCALES if not read[(g, s)]]
    assert not unread, unread
    _fail(bad)
