r"""The flat arm's two answers the line space's fibre needs, and the section whose walls are its Weyl group.

Four groups of gates.

* THE PLANAR ORBIT STABILISER. :math:`SO(2)` of the plane has the circles about the origin for its orbits, so its
  stabiliser is :math:`O(2)`, the whole stabiliser of the origin, which is its own. Every element of :math:`O(2)` keeps the
  radius of a sampled point (``default_rng(3)``, 64 points, standard normal, rotations by 0, 0.7 and 2.3 rad composed with
  each coset representative): the stabiliser is not too large. :math:`\mathbb{R}^2/O(2)` is the half-line, with the orbit
  volume :math:`(2, 2, 0)` (:math:`2\pi r`). A finite group of the line or the plane answers itself.
* THE POINT SECTION. A transitive group has the orbit space a point. :math:`E(3)` and :math:`E(2)` answer the section with
  no axes and no wall: Weyl order 1, the lift of the empty coordinate tuple is the origin, every point's orbit coordinates
  are the empty row, the section lift of the empty rows is the origin, and the orbit volume is :math:`(1, 1, d)`. A
  transitive group that is not its own stabiliser (:math:`T(3)` and :math:`T(2)` alone) is refused where the quotient asks
  for the stabiliser, with the stabiliser's name in the message; the screw with its normal plane is refused at its
  stabiliser (a pitch).
* THE WALLS ARE THE WEYL GROUP. Over every group the section admits among the 122 translation-free groups and the
  population of the spatial law (the table ``_spatial_population.TABLE``), the order of :math:`W` is the number of sign
  changes :math:`D` of the section's columns that some element of the group restricts to on :math:`\Sigma` while carrying
  :math:`\Sigma` onto itself, read by the test from the group (``contains_element`` on the :math:`2^{d-k}` sign
  extensions of :math:`D` off :math:`\Sigma`), never from the chamber; and those sign changes are exactly the sign changes
  of the walled columns. The shared upstream with production is ``Realization.contains_element``, which production's
  Weyl matrices also read.
* THE WEYL GROUP, DERIVED. ``Section.weyl`` is the group of the walls' sign changes in the section's coordinates, built
  on each read and never stored: against a hand table, against the group's own elements, and refused by name on the point
  section, where no group of motions in dimension 0 is spelled.

First reds, at the tree before the two answers: ``orbit_stabiliser`` of :math:`SO(2)` of the plane raises
``NotImplementedError`` (dimension 2 not spelled); ``Section.of`` of a transitive group raises
``SCOPE-BOUNDARY[point-section]``; ``Section`` has no ``weyl_order`` and no ``is_folded``. Mutations: ``weyl_order``
answered as ``2 ** dimension`` reddens the walls gate on every section with an unwalled axis (the slab's, the trivial
group's); the planar stabiliser answered as :math:`SO(2)` reddens the idempotence row (its stabiliser is not itself).

Interpreter class U.
"""
from __future__ import annotations

import itertools

import numpy as np
import pytest

from orpheus.geometry.manifold import RealSpace
from orpheus.geometry.spatial_group import Section
from tests.gates.geometry._spatial_population import tabled_groups
from orpheus.geometry.symmetry import CoordinateSubspace, Lattice, Realization
from orpheus.geometry.transformation import RigidMotion
from tests.gates.geometry._group_population import no_lattice, skew, translations
from tests.gates.geometry._orbit_population import translation_free_groups

_J = np.array([[0.0, -1.0], [1.0, 0.0]])


def _plane(motions=(), twists=()) -> Realization:
    return Realization.generated_by(tuple(motions), tuple(twists), Lattice(CoordinateSubspace(2, ()), ()))


def _so2_plane() -> Realization:
    return _plane(twists=((_J, np.zeros(2)),))


def _euclidean(d: int) -> Realization:
    """:math:`E(d)` from its translations, its rotation algebra and one reflection, written from the generators."""
    if d == 2:
        return _plane((RigidMotion(np.diag([-1.0, 1.0])),), ((_J, np.zeros(2)),) + translations(0, 1, d=2))
    return Realization.generated_by(
        (RigidMotion(np.diag([-1.0, 1.0, 1.0])),), tuple((skew(a), np.zeros(3)) for a in range(3)) + translations(0, 1, 2),
        no_lattice(),
    )


# -- the planar orbit stabiliser ----------------------------------------------------------------------------------------


def test_the_rotations_of_the_plane_have_the_orthogonal_group_for_stabiliser():
    """SO(2) of the plane answers O(2): the rotations and one mirror, and O(2) is its own stabiliser."""
    o2 = _so2_plane().orbit_stabiliser
    assert o2 == _plane((RigidMotion(np.diag([-1.0, 1.0])),), ((_J, np.zeros(2)),))
    assert o2.orbit_stabiliser == o2


def test_every_element_of_the_planar_stabiliser_keeps_the_radius():
    """The stabiliser is not too large: every sampled element keeps |p| of 64 sampled points."""
    o2 = _so2_plane().orbit_stabiliser
    points = np.random.default_rng(3).standard_normal((64, 2))
    for representative in o2.representatives:
        for angle in (0.0, 0.7, 2.3):
            c, s = np.cos(angle), np.sin(angle)
            linear = np.array([[c, -s], [s, c]]) @ representative.linear
            np.testing.assert_allclose(np.linalg.norm(points @ linear.T, axis=1), np.linalg.norm(points, axis=1), rtol=1e-14)


def test_the_plane_modulo_its_orthogonal_group_is_the_half_line():
    q = RealSpace(2).quotient(_so2_plane().orbit_stabiliser)
    assert q.section == Section(CoordinateSubspace(2, (0,)), ((0, 1),))
    v = q.orbit_volume
    assert (v.exponent, v.weyl_order, v.translation_rank) == (2, 2, 0)


@pytest.mark.parametrize("group", [
    pytest.param(lambda: Realization.generated_by((RigidMotion(np.diag([-1.0])),), (), Lattice(CoordinateSubspace(1, ()), ())), id="mirror of the line"),
    pytest.param(lambda: _plane((RigidMotion(np.diag([-1.0, 1.0])), RigidMotion(np.diag([1.0, -1.0])))), id="D_2h of the plane"),
])
def test_a_finite_group_of_the_line_or_the_plane_is_its_own_stabiliser(group):
    g = group()
    assert g.orbit_stabiliser == g


# -- the point section --------------------------------------------------------------------------------------------------


@pytest.mark.parametrize("d", [2, 3])
def test_a_transitive_group_has_the_point_for_its_section(d):
    group = _euclidean(d)
    assert group.orbit_stabiliser == group
    section = Section.of(group)
    assert section == Section(CoordinateSubspace(d, ()), ())
    assert section.weyl_order == 1 and not section.is_folded and section.dimension == 0
    np.testing.assert_array_equal(section.lift(()), np.zeros(d))
    q = RealSpace(d).quotient(group)
    points = np.random.default_rng(5).standard_normal((7, d))
    assert q.orbit_coordinates(points).shape == (7, 0)
    np.testing.assert_array_equal(q.section_lift(np.zeros((7, 0))), np.zeros((7, d)))
    v = q.orbit_volume
    assert (v.exponent, v.weyl_order, v.translation_rank) == (1, 1, d)


@pytest.mark.parametrize("d", [2, 3])
def test_the_translations_alone_are_refused_with_their_stabiliser_named(d):
    group = Realization.generated_by((), translations(*range(d), d=d), no_lattice(d))
    stabiliser = group.orbit_stabiliser
    assert stabiliser == _euclidean(d) and stabiliser != group
    with pytest.raises(ValueError, match=r"orbit space") as refusal:
        RealSpace(d).quotient(group)
    assert stabiliser.name in str(refusal.value)


def test_the_screw_with_its_normal_plane_is_refused_at_its_stabiliser():
    z = np.zeros((3, 3))
    e = np.eye(3)
    screw = Realization.generated_by((), ((skew(2), e[2]), (z, e[0]), (z, e[1])), no_lattice())
    with pytest.raises(NotImplementedError, match="a pitch"):
        RealSpace(3).quotient(screw)


# -- the walls are the Weyl group ---------------------------------------------------------------------------------------


def _weyl_from_the_group(group: Realization, axes: tuple[int, ...]) -> set[tuple[int, ...]]:
    """The sign changes of the section's columns that an element of ``group`` carrying the section onto itself restricts to,
    each as the tuple of its signs on ``axes``; read from the group, never from a chamber."""
    d = group.dimension
    off = [i for i in range(d) if i not in axes]
    found = set()
    for signs in itertools.product((1.0, -1.0), repeat=len(axes)):
        for rest in itertools.product((1.0, -1.0), repeat=len(off)):
            diagonal = np.ones(d)
            diagonal[list(axes)] = signs
            diagonal[off] = rest
            if group.contains_element(RigidMotion(np.diag(diagonal))):
                found.add(tuple(int(s) for s in signs))
                break
    return found


def _walls_as_signs(section: Section) -> set[tuple[int, ...]]:
    walled = [section.subspace.axes.index(column) for column, _ in section.chamber]
    out = set()
    for flipped in itertools.chain.from_iterable(itertools.combinations(walled, r) for r in range(len(walled) + 1)):
        out.add(tuple(-1 if i in flipped else 1 for i in range(section.dimension)))
    return out


def _admitted_sections():
    seen = {}
    for g in (*translation_free_groups(), *tabled_groups()):
        try:
            seen.setdefault(g, Section.of(g))
        except ValueError:
            continue
    return seen


def test_the_walls_of_every_admitted_section_are_its_weyl_group():
    """Over the admitted sections: the order of the Weyl group, counted by the test from the group's elements, is 2^walls
    (the theorem ``Section.of`` states and no longer re-checks), and the walls' sign changes are that Weyl group.
    The population is counted so that a filter that admits nothing cannot pass: 25 of the 122 translation-free groups
    and the 37 groups of the spatial law, 47 distinct groups (15 lie in both; [M] 2026-12-16)."""
    sections = _admitted_sections()
    assert len(sections) == 47, len(sections)
    bad = []
    for g, s in sections.items():
        hand = _weyl_from_the_group(g, s.subspace.axes)
        if len(hand) != 2 ** len(s.chamber) or s.weyl_order != len(hand) or _walls_as_signs(s) != hand:
            bad.append((g.name, s.weyl_order, sorted(hand), s.chamber))
    assert not bad, bad
    assert {s.weyl_order for s in sections.values()} >= {1, 2, 4, 8}  # the control: every order the population holds


def test_a_section_refuses_two_walls_on_one_column():
    with pytest.raises(ValueError, match="its own column"):
        Section(CoordinateSubspace(3, (0, 1)), ((0, 1), (0, -1)))


# -- the Weyl group, derived from the walls ------------------------------------------------------------------------------
#
# ``Section.weyl`` is the Weyl group as a group of motions of the section, built from the chamber on each read and never
# stored (one datum, the walls, and one derived spelling). Its elements are gated against sign changes written by hand
# in the section's own coordinates, on rows where a wall's ambient column differs from its section axis (O2_y: column 2
# is section axis 1; T_x:Dinfh_x: column 1 is section axis 0), and against the group's own elements on every admitted
# section with an axis. First red, on the tree before it: ``Section`` has no ``weyl``. Mutation: the sign change written
# on the ambient column in place of the section axis reddens the hand table (O2_y, T_x:Dinfh_x, and every row whose
# section drops a column before a wall).

#: name: the sign changes of W, each the diagonal of its linear part in the section's coordinates, written by hand.
_WEYL_BY_HAND = {
    "Trivial": {(1, 1, 1)},
    "sigma_x": {(1, 1, 1), (-1, 1, 1)},
    "T_x:sigma_x": {(1, 1)},
    "O2_y": {(1, 1), (1, -1)},
    "T_x:Dinfh_x": {(1,), (-1,)},
    "O3": {(1,), (-1,)},
    "Dinfh_y": {(1, 1), (-1, 1), (1, -1), (-1, -1)},
    "T_z:D_2h": {(1, 1), (-1, 1), (1, -1), (-1, -1)},
    "D_2h": {(a, b, c) for a in (1, -1) for b in (1, -1) for c in (1, -1)},
}


def _weyl_signs(section: Section) -> set[tuple[int, ...]]:
    """The elements of ``section.weyl``, each a linear diagonal sign change with no shift, as its diagonal."""
    out = set()
    for m in section.weyl.elements:
        D = np.diag(np.diag(m.linear))
        if np.abs(m.linear - D).max() != 0.0 or np.abs(m.translation).max(initial=0.0) != 0.0:
            raise AssertionError(f"an element of W is not a sign change: {m.linear.tolist()}, {m.translation.tolist()}")
        out.add(tuple(int(x) for x in np.diag(m.linear)))
    return out


def test_the_weyl_group_is_the_sign_changes_of_the_walled_axes_by_hand():
    rows = {g.name: g for g in tabled_groups()}
    for name, hand in _WEYL_BY_HAND.items():
        section = Section.of(rows[name])
        assert section.weyl.dimension == section.dimension, name
        assert _weyl_signs(section) == hand, (name, sorted(_weyl_signs(section)))
        assert len(section.weyl.elements) == section.weyl_order == len(hand), name


#: The walls of nine sections as faces of a box in the section, written by hand: the face on the section axis of each walled
#: column whose outward normal points into the wall (every chamber here is ``x_c >= 0``).
_WALL_FACES_BY_HAND = {
    "Trivial": (),
    "sigma_x": ((0, -1),),
    "T_x:sigma_x": (),
    "O2_y": ((1, -1),),
    "T_x:Dinfh_x": ((0, -1),),
    "O3": ((0, -1),),
    "Dinfh_y": ((0, -1), (1, -1)),
    "T_z:D_2h": ((0, -1), (1, -1)),
    "D_2h": ((0, -1), (1, -1), (2, -1)),
}


def test_the_walls_are_faces_in_the_sections_own_coordinates_by_hand():
    """``Section.wall_faces`` against a hand table; two rows (``O2_y``, ``T_x:Dinfh_x``) have a wall whose ambient column
    is not its section axis, so reading the column as the axis reddens them."""
    from orpheus.geometry.face import Face

    rows = {g.name: g for g in tabled_groups()}
    for name, hand in _WALL_FACES_BY_HAND.items():
        assert Section.of(rows[name]).wall_faces == tuple(Face(a, s) for a, s in hand), name


def test_the_weyl_group_is_the_groups_own_on_every_section_with_an_axis():
    """Over the 47 admitted sections less the point section (46): the elements of ``weyl`` are the sign changes the group's
    own elements restrict to on the section, and their number is ``weyl_order``."""
    checked = 0
    for g, s in _admitted_sections().items():
        if s.dimension == 0:
            continue
        hand = _weyl_from_the_group(g, s.subspace.axes)
        assert _weyl_signs(s) == hand and len(s.weyl.elements) == s.weyl_order, g.name
        checked += 1
    assert checked == 46, checked


def test_the_weyl_group_is_derived_and_never_stored():
    import dataclasses

    section = Section.of(Realization.o3())
    assert {f.name for f in dataclasses.fields(Section)} == {"subspace", "chamber"}
    section.weyl
    assert "weyl" not in vars(section)


def test_the_point_section_names_why_its_weyl_group_is_not_a_group_of_motions():
    """The section of E(3) has no axis: its Weyl group is the one element of O(0), whose order ``weyl_order`` answers (1),
    and no group of motions in dimension 0 is spelled (a ``CoordinateSubspace`` has an ambient dimension of at least 1), so
    ``weyl`` refuses with the tagged scope boundary."""
    point = Section.of(_euclidean(3))
    assert point.dimension == 0 and point.weyl_order == 1
    with pytest.raises(ValueError, match="the ambient dimension must be at least 1"):
        CoordinateSubspace(0, ())
    with pytest.raises(ValueError, match=r"SCOPE-BOUNDARY\[point-weyl\]"):
        point.weyl
