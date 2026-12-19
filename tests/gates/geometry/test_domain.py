"""Gates of the domain: ``geometry/domain.py``, a box in an orbit space with its regions, materials and face roles.

The ladder, by gate id, each rung resting on the ones below it:

* G7a, G7f: the foundations (the faces are the box's faces off the walls of W; the fields are total and the refusals raise).
* G7b: deck admission through the normaliser of the Weyl group, on the deck's motion with its position.
* G7c, G7d: the derived deck group, against ``Realization.generated_by`` and a hand motion table, on boxes with a nonzero
  lower edge and on a box whose width a double rounds (the exact lattice length).
* G7e: the deck group and the symmetry are derived, never stored.
* G7g: the symmetry of the two colourings, merged to the coarsest product partition, with its face permutation; and the
  symmetry and the deck group as groups fixing the origin moved to a point.

G7r, the same questions over the admitted groups of the spatial law, is ``test_domain_population.py`` (about 65 s, so it
is not on a CI list).

First red, on the tree before the domain: every test of this file fails at its first import, ``orpheus.geometry.domain``
does not exist. Every refusal here is an unconditional ``raise``, so each gate reads the same under ``python -O`` and
without it (interpreter class U).
"""
from __future__ import annotations

import dataclasses
import itertools
import pickle
from fractions import Fraction

import numpy as np
import pytest
from orpheus.geometry.face import Face

_THIS = "tests/gates/geometry/test_domain.py"
_A = f"{_THIS}::test_g7a_the_faces_are_the_box_faces_off_the_walls_of_w"
_F = f"{_THIS}::test_g7f_the_fields_are_total_and_the_refusals_raise"


def _parts():
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck, TranslationDeck
    from orpheus.geometry.domain import Domain
    from orpheus.geometry.face import Face
    from orpheus.geometry.manifold import RealSpace
    from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition
    from orpheus.geometry.spatial_group import group_of
    from orpheus.values.content import FrozenMapping

    def box_domain(coord, lower, upper, roles, materials=(0,)):
        k = len(lower)
        factors = tuple(LevelCuts(Level.axis(a), (), Bounded(lower[a]), Bounded(upper[a])) for a in range(k))
        quotient = RealSpace(3).quotient(group_of(coord, k))
        return Domain(quotient, RegionPartition(factors, Box(tuple(lower), tuple(upper))), materials, FrozenMapping(roles))

    return CoordSystem, MirrorDeck, TranslationDeck, Domain, Face, box_domain


#: The six rows of the face inventory: the factory call and the faces, by name, the domain must have.
_INVENTORY = (
    ("slab", lambda D: D.slab((0.0, 1.0, 2.0), (0, 1), left=0, right=1), (Face(0, -1), Face(0, +1))),
    ("solid cylinder", lambda D: D.cylinder((0.0, 1.0), (0,), outer=0), (Face(0, +1),)),
    ("hollow cylinder", lambda D: D.cylinder((0.5, 1.0), (0,), outer=0, inner=1), (Face(0, -1), Face(0, +1))),
    ("solid sphere", lambda D: D.sphere((0.0, 1.0), (0,), outer=0), (Face(0, +1),)),
    ("hollow sphere", lambda D: D.sphere((0.5, 1.0), (0,), outer=0, inner=0), (Face(0, -1), Face(0, +1))),
    ("pin cell (Wigner-Seitz)", lambda D: D.wigner_seitz_pin_cell(), (Face(0, +1),)),
)


@pytest.mark.foundation
@pytest.mark.parametrize("label,build,faces", _INVENTORY, ids=[r[0] for r in _INVENTORY])
def test_g7a_the_faces_are_the_box_faces_off_the_walls_of_w(label, build, faces) -> None:
    """The roles are keyed exactly by the faces of the box in the orbit space: a solid body has no face at r = 0 (a wall of
    W), a hollow one has its inner face; and the (r, z) box of a solid cylinder has three faces.
    Reddened by: listing the wall face (``_wall_faces`` empty)."""
    C, _, _, Domain, Face, box_domain = _parts()
    domain = build(Domain)
    assert tuple(domain.roles) == faces
    assert domain.faces == faces
    rz = box_domain(C.CYLINDRICAL, (0.0, 0.0), (1.0, 2.0), {Face(0, 1): 0, Face(1, -1): 0, Face(1, 1): 0})
    assert rz.faces == (Face(0, +1), Face(1, -1), Face(1, +1))
    with pytest.raises(ValueError, match="carries no role"):
        box_domain(C.CYLINDRICAL, (0.0, 0.0), (1.0, 2.0), {Face(0, -1): 0, Face(0, 1): 0, Face(1, -1): 0, Face(1, 1): 0})


@pytest.mark.rests_on(_A)
def test_g7b_a_deck_is_admitted_iff_its_motion_normalises_w() -> None:
    """A mirror on the curved outer face of a cylinder and on its hollow inner face is refused (x -> 2R - x does not normalise
    W = {+-x}; its linear part does); a translation deck on one face of a slab only is refused; the mirror on a slab face and
    on the axial faces of (r, z) are admitted. The refusal says what is true of every group (the motion does not map the
    orbit space to itself) and names its scope boundary; it names no kind of wall.
    Reddened by: admitting through the motion's linear part alone."""
    from orpheus.geometry.deck import DeckError

    C, M, T, Domain, Face, box_domain = _parts()
    for build in (lambda: Domain.cylinder((0.0, 1.0), (0,), outer=M()), lambda: Domain.cylinder((0.5, 1.0), (0,), outer=0, inner=M())):
        with pytest.raises(DeckError, match=r"does not map the orbit space to itself.*SCOPE-BOUNDARY\[deck-lift\]") as info:
            build()
        assert "curved" not in str(info.value)
    with pytest.raises(DeckError, match="carries a TranslationDeck but its partner xmax carries 0"):
        Domain.slab((0.0, 1.0), (0,), left=T(), right=0)
    Domain.slab((0.0, 1.0), (0,), left=M(), right=0)
    box_domain(C.CYLINDRICAL, (0.0, 0.0), (1.0, 2.0), {Face(0, 1): 0, Face(1, -1): M(), Face(1, 1): M()})


@pytest.mark.rests_on(_A)
def test_g7c_the_deck_group_of_two_mirrors_is_the_infinite_dihedral_group() -> None:
    """The slab [1, 4] with a mirror on both faces derives the infinite dihedral group: the group generated by the mirror at
    1 and the lattice of the translation by 6 (the translation spelled as a motion beside the mirror is refused by the closure
    I2, so the group holds it as its lattice). The box [0.1, 0.4], whose width a double rounds, derives one group whichever
    mirror names it, with the lattice length the rational 2(0.4 - 0.1), and not the group of the rounded length.
    Reddened by: the mirror about the origin; the width rounded to a double."""
    from orpheus.geometry.symmetry import CoordinateSubspace, Lattice, Realization
    from orpheus.geometry.transformation import RigidMotion

    _, M, _, Domain, _, _ = _parts()
    domain = Domain.slab((1.0, 4.0), (0,), left=M(), right=M())
    expected = Realization.generated_by((RigidMotion.reflection(normal=[1.0], offset=1.0),), (), Lattice(CoordinateSubspace(1, (0,)), (6.0,)))
    assert domain.deck_group == expected
    assert domain.deck_group.content_digest == expected.content_digest
    inexact = Domain.slab((0.1, 0.4), (0,), left=M(), right=M())
    width = Fraction(0.4) - Fraction(0.1)
    assert float(2 * width) != 2 * width, "the witness needs a width no double holds"
    for offset in (0.1, 0.4):
        assert inexact.deck_group.contains_element(RigidMotion.reflection(normal=[1.0], offset=offset))
        exact = Realization.generated_by(
            (RigidMotion.reflection(normal=[1.0], offset=offset),), (), Lattice(CoordinateSubspace(1, (0,)), (2 * width,))
        )
        assert exact == inexact.deck_group
    rounded = Realization.generated_by(
        (RigidMotion.reflection(normal=[1.0], offset=0.1),), (), Lattice(CoordinateSubspace(1, (0,)), (float(2 * width),))
    )
    assert rounded != inexact.deck_group


@pytest.mark.rests_on(_A)
def test_g7d_the_deck_group_against_a_hand_motion_table() -> None:
    """The motions of the derived deck group on three boxes against a hand table: the two mirrors of a slab, the translation
    by 2 of the periodic box [0, 2], and the translations by the pitch along x and y of the periodic pin cell.
    Reddened by: a translation deck by twice the separation."""
    from orpheus.geometry.manifold import RealSpace
    from orpheus.geometry.region_partition import Box, RegionPartition
    from orpheus.geometry.spatial_group import group_of
    from orpheus.geometry.transformation import RigidMotion
    from orpheus.values.content import FrozenMapping

    C, M, T, Domain, Face, _ = _parts()
    slab = Domain.slab((0.0, 3.0), (0,), left=M(), right=M()).deck_group
    for motion, member in ((RigidMotion(np.array([[-1.0]]), np.array([0.0])), True),
                           (RigidMotion(np.array([[-1.0]]), np.array([6.0])), True),
                           (RigidMotion.translation_by([6.0]), True),
                           (RigidMotion.translation_by([3.0]), False),
                           (RigidMotion(np.array([[-1.0]]), np.array([3.0])), False)):
        assert slab.contains_element(motion) is member
    periodic = Domain.slab((0.0, 2.0), (0,), left=T(), right=T()).deck_group
    assert periodic.contains_element(RigidMotion.translation_by([2.0]))
    assert not periodic.contains_element(RigidMotion.translation_by([1.0]))
    assert not periodic.contains_element(RigidMotion(np.array([[-1.0]]), np.array([2.0])))
    pitch = 1.26
    pin = Domain(
        RealSpace(3).quotient(group_of(C.CARTESIAN, 2)),
        RegionPartition.shells((0, 1), (pitch / 2, pitch / 2), (0.41, 0.475), Box((0.0, 0.0), (pitch, pitch))),
        (2, 1, 0),
        FrozenMapping({f: T() for f in (Face(0, -1), Face(0, 1), Face(1, -1), Face(1, 1))}),
    ).deck_group
    for vector, member in (((pitch, 0.0), True), ((0.0, pitch), True), ((pitch, pitch), True), ((pitch / 2, 0.0), False)):
        assert pin.contains_element(RigidMotion.translation_by(list(vector))) is member


@pytest.mark.rests_on(_A)
def test_g7e_the_deck_group_and_the_symmetry_are_derived_never_stored() -> None:
    """Neither is a field, neither moves the digest when read, and neither is in the instance's ``__dict__`` after a read
    (the original's, and the unpickled copy's; the pickle leg alone cannot fail, because ``ContentIdentity.__reduce__``
    rebuilds from the constructor arguments, so the original's ``vars`` is the leg with teeth).
    Reddened by: ``functools.cached_property`` on ``deck_group``."""
    _, _, _, Domain, _, _ = _parts()
    domain = Domain.pwr_slab_half_cell()
    fields = {f.name for f in dataclasses.fields(Domain)}
    assert fields == {"quotient", "regions", "materials", "roles"}
    before = domain.content_digest
    domain.deck_group, domain.symmetry
    assert domain.content_digest == before
    assert not {"deck_group", "symmetry"} & set(vars(domain))
    copy = pickle.loads(pickle.dumps(domain))
    copy.deck_group
    assert not {"deck_group", "symmetry"} & set(vars(copy))


@pytest.mark.foundation
def test_g7f_the_fields_are_total_and_the_refusals_raise() -> None:
    """One material per region; the roles keyed exactly by the faces; a point outside the closed box refused by
    ``material_at``, a point inside answered by its region; a base that is not R^3 (the line by its trivial group, the
    sphere by its trivial group), a box of the wrong dimension and a cylinder box crossing r = 0 refused.
    Reddened by: skipping the box check in ``material_at``."""
    from orpheus.geometry.manifold import RealSpace, Sphere
    from orpheus.geometry.symmetry import Realization

    C, _, _, Domain, Face, box_domain = _parts()
    with pytest.raises(ValueError, match="one material id per region"):
        Domain.slab((0.0, 1.0, 2.0), (0,), left=0, right=0)
    with pytest.raises(ValueError, match="are not the faces"):
        box_domain(C.CARTESIAN, (0.0,), (1.0,), {Face(0, -1): 0, Face(0, 1): 0, Face(1, 1): 0})
    with pytest.raises(TypeError, match="a material id is an int, got bool"):
        Domain.slab((0.0, 1.0), (True,), left=0, right=0)
    domain = Domain.slab((0.0, 1.0, 3.0), (4, 7), left=0, right=0)
    np.testing.assert_array_equal(domain.material_at([[0.5], [1.0], [2.0], [3.0], [0.0]]), [4, 4, 7, 7, 4])
    for outside in ([[-1e-12]], [[3.0 + 1e-12]]):
        with pytest.raises(ValueError, match="outside the closed box"):
            domain.material_at(outside)
    for base in (RealSpace(1).quotient(Realization.trivial(1)), Sphere().quotient(Realization.trivial())):
        with pytest.raises(ValueError, match="not an orbit space of R\\^3"):
            Domain(base, domain.regions, domain.materials, domain.roles)
    square = box_domain(C.CARTESIAN, (0.0, 0.0), (1.0, 1.0), {f: 0 for f in (Face(0, -1), Face(0, 1), Face(1, -1), Face(1, 1))})
    with pytest.raises(ValueError, match="the box has 2 axes and the section of .* has 1"):
        Domain(domain.quotient, square.regions, (0,), square.roles)
    with pytest.raises(ValueError, match="leaves the closed chamber"):
        box_domain(C.CYLINDRICAL, (-1.0,), (1.0,), {Face(0, -1): 0, Face(0, 1): 0})


@pytest.mark.foundation
def test_a_domain_refuses_a_quotient_that_is_not_flat() -> None:
    """The consumers of a domain read ``quotient.orbit_volume`` and ``quotient.angular_chart``, which only a flat orbit space declares, so
    the field is a ``FlatQuotient`` and refuses any other kind of orbit space, whatever interpreter runs (an unconditional ``raise``, never an
    ``assert``).  Every orbit space of R^3 that the constructors admit is flat, so the row builds a sphere quotient whose base it sets to R^3
    past its constructor: the one object the check exists for.
    Reddened by: removing the check from ``Domain.__post_init__`` (the construction then fails later, on a missing member)."""
    from orpheus.geometry.manifold import RealSpace, Sphere, SphereQuotient
    from orpheus.geometry.symmetry import Realization

    _, _, _, Domain, _, _ = _parts()
    domain = Domain.slab((0.0, 1.0), (0,), left=0, right=0)
    quotient = Sphere().quotient(Realization.trivial())
    assert isinstance(quotient, SphereQuotient)
    stranger = object.__new__(SphereQuotient)
    object.__setattr__(stranger, "base", RealSpace(3))
    object.__setattr__(stranger, "by", quotient.by)
    with pytest.raises(TypeError, match="Domain.quotient is a FlatQuotient"):
        Domain(stranger, domain.regions, domain.materials, domain.roles)


@pytest.mark.rests_on(_F)
def test_g7g_the_symmetry_preserves_both_colourings_on_the_merged_partition() -> None:
    """(0, 1, 2, 4) with (0, 0, 0) is one material on [0, 4] and has the mirror (an unmerged reading sees cells of widths 1,
    1, 2 and none); (0, 1, 3, 4) with (0, 1, 0) has x -> 4 - x and its face permutation swaps the two faces; a role colouring
    that differs on the two faces leaves only the identity; the square pin cell has the eight signed permutations of its
    centre, the 1 : 1.5 rectangle the four that keep the axes, and the square [3.3, 3.6] x [0, 0.3], whose centre a double
    rounds, its eight.
    Reddened by: not merging equal neighbours; a symmetry that ignores the role colouring."""
    from orpheus.geometry.manifold import RealSpace
    from orpheus.geometry.region_partition import Box, RegionPartition
    from orpheus.geometry.spatial_group import group_of
    from orpheus.geometry.transformation import RigidMotion
    from orpheus.values.content import FrozenMapping

    C, _, T, Domain, Face, box_domain = _parts()
    assert len(Domain.slab((0.0, 1.0, 2.0, 4.0), (0, 0, 0), left=0, right=0).symmetry.elements) == 2
    assert len(Domain.slab((0.0, 1.0, 3.0, 4.0), (0, 0, 1), left=0, right=0).symmetry.elements) == 1
    symmetric = Domain.slab((0.0, 1.0, 3.0, 4.0), (0, 1, 0), left=0, right=0)
    sigma = RigidMotion.reflection(normal=[1.0], offset=2.0)
    assert symmetric.symmetry.contains_element(sigma)
    assert dict(symmetric.face_permutation(sigma)) == {Face(0, -1): Face(0, +1), Face(0, +1): Face(0, -1)}
    assert len(Domain.slab((0.0, 1.0, 3.0, 4.0), (0, 1, 0), left=0, right=1).symmetry.elements) == 1
    pitch = 1.26
    for upper, order in (((pitch, pitch), 8), ((pitch, 1.5 * pitch), 4)):
        pin = Domain(
            RealSpace(3).quotient(group_of(C.CARTESIAN, 2)),
            RegionPartition.shells((0, 1), (upper[0] / 2, upper[1] / 2), (0.41, 0.475), Box((0.0, 0.0), upper)),
            (2, 1, 0),
            FrozenMapping({f: T() for f in (Face(0, -1), Face(0, 1), Face(1, -1), Face(1, 1))}),
        )
        assert len(pin.symmetry.elements) == order
    off_origin = box_domain(C.CARTESIAN, (3.3, 0.0), (3.3 + 0.3, 0.3), {f: 0 for f in (Face(0, -1), Face(0, 1), Face(1, -1), Face(1, 1))})
    assert len(off_origin.symmetry.elements) == 8


@pytest.mark.foundation
def test_g7g_the_symmetry_is_the_origin_group_moved_to_the_exact_centre() -> None:
    """The symmetry and the deck group are each a group fixing the origin moved to a point (``Realization.about``).

    On the square [0.1, 0.1 + 0.7] x [0, 0.7] the symmetry is the eight signed permutations moved to the exact centre
    ((0.1 + 0.8)/2 in rationals, which no double holds), and not the same group moved to the centre a double rounds: the
    comparison is of two values of the group, so it does not read how ``about`` is spelled. On the square
    [3.3, 3.3 + 0.3] x [0, 0.3] the same eight motions spelled about the double centre do not close (I2), which is why the
    group is moved and not spelled. The deck group of two mirrors is the linear mirror and the lattice moved to either
    mirror.
    Reddened by: the symmetry moved to the double centre; the mirror about the origin."""
    from orpheus.geometry.symmetry import CoordinateSubspace, Lattice, Realization
    from orpheus.geometry.transformation import RigidMotion

    C, MirrorDeck, _, _, Face, box_domain = _parts()
    every = (Face(0, -1), Face(0, 1), Face(1, -1), Face(1, 1))
    linears = tuple(
        RigidMotion(np.array([[s0 if j == p[i] else 0.0 for j in range(2)] for i, s0 in enumerate(signs)]))
        for p in itertools.permutations(range(2)) for signs in itertools.product((1.0, -1.0), repeat=2)
    )
    none = Lattice(CoordinateSubspace(2, ()), ())
    lower, upper = (0.1, 0.0), (0.1 + 0.7, 0.7)
    square = box_domain(C.CARTESIAN, lower, upper, {f: 0 for f in every})
    centre = tuple((Fraction(a) + Fraction(b)) / 2 for a, b in zip(lower, upper))
    rounded = tuple(Fraction(0.5 * (a + b)) for a, b in zip(lower, upper))
    assert centre != rounded, "the witness needs a centre no double holds"
    origin = Realization.generated_by(linears, (), none)
    assert square.symmetry == origin.about(centre)
    assert square.symmetry != origin.about(rounded)

    lower, upper = (3.3, 0.0), (3.3 + 0.3, 0.3)
    assert len(box_domain(C.CARTESIAN, lower, upper, {f: 0 for f in every}).symmetry.elements) == 8
    c = 0.5 * (np.asarray(lower) + np.asarray(upper))
    with pytest.raises(ValueError, match="I2"):
        Realization.generated_by(tuple(RigidMotion(m.linear, c - m.linear @ c) for m in linears), (), none)

    slab = box_domain(C.CARTESIAN, (3.3,), (3.3 + 0.3,), {Face(0, -1): MirrorDeck(), Face(0, 1): MirrorDeck()})
    width = Fraction(3.3 + 0.3) - Fraction(3.3)
    mirror = Realization.generated_by((RigidMotion(np.diag([-1.0])),), (), Lattice(CoordinateSubspace(1, (0,)), (2 * width,)))
    assert slab.deck_group == mirror.about((Fraction(3.3),)) == mirror.about((Fraction(3.3 + 0.3),))

    # The shift asserted by hand, through the group's public content (its canonical coset representatives, each a
    # row-major linear part with its exact shift): the x-mirror about the exact centre is x -> -x + (0.1 + 0.8) in
    # rationals, a shift no double holds; a sign flip of the move gives -(0.1 + 0.8).
    exact = Fraction(0.1) + Fraction(0.1 + 0.7)
    assert exact != Fraction(float(exact)), "the witness needs a shift no double holds"
    kind, cosets = dict(square.symmetry.content_parts())["finite"]
    assert kind == "cosets"
    mirror_x = [shift for linear, shift in cosets if tuple(linear) == (-1, 0, 0, 1)]
    assert mirror_x == [(exact, Fraction(0))], mirror_x


@pytest.mark.foundation
def test_g7g_the_merge_reads_every_factor() -> None:
    """On [0, 4]^2 the factor on x is cut at 2 (materials 0 | 1) and the factor on y at 1 and 2 with one material along y: the
    y-factor merges to one interval, so y -> 4 - y is a symmetry (2 elements); unmerged, its cells (1, 1, 2) are not mirrored.
    Reddened by: merging only the first factor (``merge_first_axis_only``)."""
    from orpheus.geometry.manifold import RealSpace
    from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition
    from orpheus.geometry.spatial_group import group_of
    from orpheus.geometry.transformation import RigidMotion

    C, _, _, Domain, Face, _ = _parts()
    regions = RegionPartition(
        (LevelCuts(Level.axis(0), (2.0,), Bounded(0.0), Bounded(4.0)), LevelCuts(Level.axis(1), (1.0, 2.0), Bounded(0.0), Bounded(4.0))),
        Box((0.0, 0.0), (4.0, 4.0)),
    )
    domain = Domain(RealSpace(3).quotient(group_of(C.CARTESIAN, 2)), regions, (0, 0, 0, 1, 1, 1),
                    {f: 0 for f in (Face(0, -1), Face(0, 1), Face(1, -1), Face(1, 1))})
    assert len(domain.symmetry.elements) == 2
    assert domain.symmetry.contains_element(RigidMotion(np.diag([1.0, -1.0]), np.array([0.0, 4.0])))


@pytest.mark.foundation
def test_g7c_a_single_mirror_sits_on_its_own_face() -> None:
    """``slab((0, 1), left=0, right=MirrorDeck())``: the deck group holds the reflection at 1 and not the one at 0.
    Reddened by: placing a single mirror at the box's lower edge (``single_mirror_at_lower``)."""
    from orpheus.geometry.transformation import RigidMotion

    _, M, _, Domain, _, _ = _parts()
    group = Domain.slab((0.0, 1.0), (0,), left=0, right=M()).deck_group
    assert group.contains_element(RigidMotion.reflection(normal=[1.0], offset=1.0))
    assert not group.contains_element(RigidMotion.reflection(normal=[1.0], offset=0.0))


@pytest.mark.foundation
def test_g7g_the_symmetry_normalises_w_on_a_hollow_body() -> None:
    """The uniform hollow cylinder [0.5, 1] with equal tags: x -> 1.5 - x keeps the box, both colourings and the roles, and
    does not normalise W = {+-x}, so the symmetry is the identity alone.
    Reddened by: a symmetry that drops the normaliser test (``no_weyl_in_symmetry``)."""
    _, _, _, Domain, _, _ = _parts()
    assert len(Domain.cylinder((0.5, 1.0), (0,), outer=0, inner=0).symmetry.elements) == 1


@pytest.mark.foundation
def test_g7f_an_end_the_box_makes_idle_is_refused() -> None:
    """One domain, one spelling: an end of a factor that no point of the box reaches is a second spelling, refused.

    * an axis factor's ``Unbounded`` end (qa's witness, the slab [0, 4] cut at 1 and 3, materials 0, 1, 0: the open spelling
      lost the mirror), the message naming ``Bounded`` at the box edge;
    * on the 3-4-5 box [0, 3] x [0, 4] about the origin (the farthest distance exactly 5): a radial upper end ``Bounded(5.0)``
      and past it, while ``Unbounded()`` builds;
    * on [3, 4] x [4, 5] about the origin (the nearest distance exactly 5): a radial lower end ``Bounded(5.0)`` and below it
      (positive), while ``Bounded(0.0)`` and ``Bounded(5.5)`` (a hole the box reaches) build.
    Reddened by: admitting an idle end; deciding reach with a strict inequality at the exact boundary."""
    from orpheus.geometry.manifold import RealSpace
    from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition, Unbounded
    from orpheus.geometry.spatial_group import group_of

    C, _, _, Domain, Face, _ = _parts()
    slab_q = RealSpace(3).quotient(group_of(C.CARTESIAN, 1))
    two = {Face(0, -1): 0, Face(0, 1): 0}
    for lower, upper in ((Bounded(0.0), Unbounded()), (Unbounded(), Bounded(4.0)), (Unbounded(), Unbounded())):
        regions = RegionPartition((LevelCuts(Level.axis(0), (1.0, 3.0), lower, upper),), Box((0.0,), (4.0,)))
        with pytest.raises(ValueError, match=r"is Unbounded\(\).*spell it Bounded\((0\.0|4\.0)\), the box edge"):
            Domain(slab_q, regions, (0, 1, 0), two)
    plane_q = RealSpace(3).quotient(group_of(C.CARTESIAN, 2))
    four = {f: 0 for f in (Face(0, -1), Face(0, 1), Face(1, -1), Face(1, 1))}

    def radial(lower, upper, cuts, box):
        return Domain(plane_q, RegionPartition((LevelCuts(Level.radial((0, 1), (0.0, 0.0)), cuts, lower, upper),), box), (0, 1), four)

    far = Box((0.0, 0.0), (3.0, 4.0))
    for v in (5.0, 5.5):
        with pytest.raises(ValueError, match=rf"upper end Bounded\({v}\), which no point of the box passes.*Unbounded\(\)"):
            radial(Bounded(0.0), Bounded(v), (2.0,), far)
    radial(Bounded(0.0), Unbounded(), (2.0,), far)
    near = Box((3.0, 4.0), (4.0, 5.0))
    for v in (5.0, 4.5):
        with pytest.raises(ValueError, match=rf"lower end Bounded\({v}\), which no point of the box lies below.*Bounded\(0\.0\)"):
            radial(Bounded(v), Unbounded(), (6.0,), near)
    radial(Bounded(0.0), Unbounded(), (6.0,), near)
    Domain(plane_q, RegionPartition((LevelCuts(Level.radial((0, 1), (0.0, 0.0)), (6.0,), Bounded(5.5), Unbounded()),), near), (0, 1), four)


@pytest.mark.foundation
def test_g7d_a_translation_pair_is_the_exact_width() -> None:
    """On the slab [0.1, 0.4] a translation pair is the lattice length 0.4 - 0.1 in rationals, which the double
    0.30000000000000004 rounds.
    Reddened by: the width read as the difference of the doubles."""
    _, _, T, Domain, _, _ = _parts()
    exact = Fraction(0.4) - Fraction(0.1)
    assert exact != Fraction(0.4 - 0.1), "the witness needs a width no double holds"
    assert Domain.slab((0.1, 0.4), (0,), left=T(), right=T()).deck_group.lattice.lengths == (exact,)


@pytest.mark.foundation
def test_g7f_a_factory_reads_its_arguments_once_and_refuses_in_their_names() -> None:
    """An iterator of breakpoints and of materials is read once at the factory's edge (the domain equals the one built from
    tuples); ``from_thicknesses`` refuses a zero thickness and ``wigner_seitz_pin_cell`` a pitch too small for its radii in
    the names of their own arguments; a negative ``r_0`` is refused as a radius outside the chamber before any role is read.
    Reddened by: a factory that reads its breakpoints twice; a refusal that names breakpoints the caller never gave."""
    C, M, _, Domain, Face, _ = _parts()
    for coord in (C.CARTESIAN, C.CYLINDRICAL):
        built = Domain.uniform_boundary(coord, iter((0.5, 1.0, 2.0)), iter((0, 1)), 0)
        assert built == Domain.uniform_boundary(coord, (0.5, 1.0, 2.0), (0, 1), 0)
    assert Domain.slab(iter((0.0, 1.0)), iter((0,)), left=M(), right=0) == Domain.slab((0.0, 1.0), (0,), left=M(), right=0)
    with pytest.raises(ValueError, match=r"Domain\.from_thicknesses: thicknesses\[1\]"):
        Domain.from_thicknesses(coord=C.CARTESIAN, thicknesses=(1.0, 0.0), mat_ids=(0, 1), roles={Face(0, -1): 0, Face(0, 1): 0})
    with pytest.raises(ValueError, match=r"Domain\.wigner_seitz_pin_cell: r_fuel < r_clad < pitch/sqrt\(pi\)"):
        Domain.wigner_seitz_pin_cell(pitch=1.0)
    with pytest.raises(ValueError, match="leaves the closed chamber"):
        Domain.from_thicknesses(coord=C.CYLINDRICAL, thicknesses=(1.0,), mat_ids=(0,), roles={Face(0, 1): 0}, r_0=-0.5)


@pytest.mark.foundation
def test_g7g_face_permutation_reads_the_face_action() -> None:
    """``face_permutation`` answers from ``face_action``: on every element of the symmetry of a 2-D square (8 elements) and
    of a 3-D box with three different sides (8 elements) the two agree, the action lists every element once, and each
    permutation is the geometric one, the motion carrying a point of a face onto a point of its image face (an oracle
    independent of both). Reddened by: an empty face action; a face action whose permutations are the identity."""
    C, _, _, _, Face, box_domain = _parts()

    def faces(k):
        return {Face(a, s): 0 for a in range(k) for s in (-1, 1)}

    for domain in (box_domain(C.CARTESIAN, (0.0, 0.0), (2.0, 2.0), faces(2)), box_domain(C.CARTESIAN, (0.0, 0.0, 0.0), (1.0, 2.0, 3.0), faces(3))):
        elements = domain.symmetry.elements
        action = domain.face_action()
        assert len(elements) == 8 and len(action) == len(elements)
        box, centre = domain.box, np.array([float(c) for c in domain.box.centre])
        for motion, permutation in action:
            assert domain.face_permutation(motion) == permutation
            for face, image in permutation.items():
                point = centre.copy()
                point[face.axis] = box.position(face)
                moved = np.asarray(motion.linear) @ point + np.asarray(motion.translation)
                assert moved[image.axis] == pytest.approx(box.position(image), abs=1e-12)


@pytest.mark.foundation
def test_g7f_roles_is_a_mapping_or_a_type_error_that_names_it() -> None:
    """``roles`` is a mapping from faces to roles: the constructor and ``from_thicknesses`` refuse anything else with a
    ``TypeError`` that names the argument, the retired positional pair ``(0, 0)``, ``None`` and a list or an iterator of
    ``(Face, role)`` pairs alike; a dict builds. Reddened by: dropping either refusal (the factory's falls to the
    mapping wrapper's own message, which names nothing; the constructor's admits a list of pairs)."""
    C, _, _, Domain, Face, box_domain = _parts()
    pairs = [(Face(0, -1), 0), (Face(0, 1), 0)]
    for roles in ((0, 0), None, pairs, iter(pairs)):
        with pytest.raises(TypeError, match=r"Domain\.from_thicknesses: roles maps each Face to its role"):
            Domain.from_thicknesses(coord=C.CARTESIAN, thicknesses=(1.0,), mat_ids=(0,), roles=roles)
    built = Domain.from_thicknesses(coord=C.CARTESIAN, thicknesses=(1.0,), mat_ids=(0,), roles=dict(pairs))
    with pytest.raises(TypeError, match=r"Domain\.roles maps each Face to its role, got list"):
        Domain(built.quotient, built.regions, built.materials, pairs)
