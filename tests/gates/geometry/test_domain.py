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
    ("slab", lambda D: D.slab((0.0, 1.0, 2.0), (0, 1), left=0, right=1), ("xmin", "xmax")),
    ("solid cylinder", lambda D: D.cylinder((0.0, 1.0), (0,), outer=0), ("xmax",)),
    ("hollow cylinder", lambda D: D.cylinder((0.5, 1.0), (0,), outer=0, inner=1), ("xmin", "xmax")),
    ("solid sphere", lambda D: D.sphere((0.0, 1.0), (0,), outer=0), ("xmax",)),
    ("hollow sphere", lambda D: D.sphere((0.5, 1.0), (0,), outer=0, inner=0), ("xmin", "xmax")),
    ("pin cell (Wigner-Seitz)", lambda D: D.wigner_seitz_pin_cell(), ("xmax",)),
)


@pytest.mark.foundation
@pytest.mark.parametrize("label,build,faces", _INVENTORY, ids=[r[0] for r in _INVENTORY])
def test_g7a_the_faces_are_the_box_faces_off_the_walls_of_w(label, build, faces) -> None:
    """The roles are keyed exactly by the faces of the box in the orbit space: a solid body has no face at r = 0 (a wall of
    W), a hollow one has its inner face; and the (r, z) box of a solid cylinder has three faces.
    Reddened by: listing the wall face (``_wall_faces`` empty)."""
    C, _, _, Domain, Face, box_domain = _parts()
    domain = build(Domain)
    assert tuple(f.name for f in domain.roles) == faces
    assert tuple(f.name for f in domain.faces) == faces
    rz = box_domain(C.CYLINDRICAL, (0.0, 0.0), (1.0, 2.0), {Face(0, 1): 0, Face(1, -1): 0, Face(1, 1): 0})
    assert tuple(f.name for f in rz.faces) == ("xmax", "ymin", "ymax")
    with pytest.raises(ValueError, match="carries no role"):
        box_domain(C.CYLINDRICAL, (0.0, 0.0), (1.0, 2.0), {Face(0, -1): 0, Face(0, 1): 0, Face(1, -1): 0, Face(1, 1): 0})


@pytest.mark.rests_on(_A)
def test_g7b_a_deck_is_admitted_iff_its_motion_normalises_w() -> None:
    """A mirror on the curved outer face of a cylinder and on its hollow inner face is refused (x -> 2R - x does not normalise
    W = {+-x}; its linear part does); a translation deck on one face of a slab only is refused; the mirror on a slab face and
    on the axial faces of (r, z) are admitted.
    Reddened by: admitting through the motion's linear part alone."""
    from orpheus.geometry.deck import DeckError

    C, M, T, Domain, Face, box_domain = _parts()
    with pytest.raises(DeckError, match="does not normalise the Weyl group"):
        Domain.cylinder((0.0, 1.0), (0,), outer=M())
    with pytest.raises(DeckError, match="does not normalise the Weyl group"):
        Domain.cylinder((0.5, 1.0), (0,), outer=0, inner=M())
    with pytest.raises(DeckError, match="needs a TranslationDeck on the opposite face"):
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
    assert {k.name: v.name for k, v in symmetric.face_permutation(sigma).items()} == {"xmin": "xmax", "xmax": "xmin"}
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
