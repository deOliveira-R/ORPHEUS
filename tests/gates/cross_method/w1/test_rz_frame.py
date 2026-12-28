"""The frame of a face is its orbit space's section: G11a of ``.claude/plans/ontology_w6_spec.md``.

On the (r, z) section of the cylindrical group the second coordinate is the ambient z, so the face ``ymax`` is normal to the
column z of a direction, not to the column y (the azimuthal component, which the rule's fold makes non-negative on every
ordinate and which is no function on the orbit space). Every reader of the normal component reads the section
(:meth:`Section.normal <orpheus.geometry.spatial_group.Section.normal>`): the face form of the trace, the door's weighed-legs
conjunct, and the half-range partition.

The witness is the axis tuple (a radial axis, then a Cartesian axis) posed on two orbit spaces: the (r, z) section of the
cylindrical group and the (x, y) section of the Cartesian group. The rule, ``Quadrature.folded_product(4, 4)``, has distinct
columns 1 and 2, so a reader of the wrong column reads a different vector and a different partition (the sums of
:math:`|c|\\,w` over the two columns are 7.0210 and 6.5504, `[M]` 2026-12-17). The legs are vectors and partitions,
never a scalar sum: on this rule columns 0 and 1 carry the same sum (7.0210), so a sum cannot tell them apart.

First red `[M]` at 20a49bbb3: the (r, z) ``ymax`` face form was :math:`|\\Omega_y|\\,w` (sum 7.0209880654), every ordinate was
outflow at ``ymax`` and none at ``ymin``, and the door admitted the legs.
"""
from __future__ import annotations

import types

import numpy as np
import pytest

from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.deck import MirrorDeck
from orpheus.geometry.face import Face
from orpheus.mesh.axis import AxisCoord, AxisMesh, RadialAxisMesh
from orpheus.numerics.direct_sum import DirectSumSpace
from orpheus.numerics.quadrature.directional import Quadrature
from orpheus.numerics.trace import _angular_factor, _face_summand, face_form_weights, is_angular_trace, trace_space
from orpheus.transport.phase_spaces import trace_faces
from tests.gates.cross_method.w1._trace_gate_fixtures import hand_energy_factor

YMIN, YMAX = Face(1, -1), Face(1, +1)


def _rule() -> Quadrature:
    return Quadrature.folded_product(4, 4)


def orbit_space_of(coord: CoordSystem, dimension: int):
    """The one door from a coordinate word to an orbit space, imported here so that the file collects on a tree without it."""
    from orpheus.geometry.domain import orbit_space_of as door

    return door(coord, dimension)


def _faces(coord: CoordSystem):
    axes = (RadialAxisMesh(edges=[0.0, 1.0, 2.0], coord=AxisCoord.RADIAL_CYLINDRICAL, role_outer=0),
            AxisMesh(edges=[0.0, 1.0, 3.0], role_low=MirrorDeck(), role_high=MirrorDeck()))
    from orpheus.mesh.legacy_adapter import structured_of

    from orpheus.transport.mesh.material_mesh import MaterialMesh

    # The (r, z) carrier no door builds (row vi): the three members ``trace_faces`` reads, the face shape being the carrier's own method over the stub's mesh.
    stub = types.SimpleNamespace(structured=structured_of(axes), orbit_space=orbit_space_of(coord, 2))
    stub._structured = stub.structured
    stub.face_shape = MaterialMesh.face_shape.__get__(stub)
    return trace_faces(stub)


def _column_form(q: Quadrature, column: int) -> np.ndarray:
    return np.abs(np.asarray(q.mean_axis_cosine(column))) * np.asarray(q.weights, dtype=float)


def test_the_two_columns_are_distinguishable_on_the_rule() -> None:
    """X1: the witness separates the right column from the wrong one, as a vector and as a partition."""
    q = _rule()
    assert not np.allclose(_column_form(q, 1), _column_form(q, 2))
    assert (np.asarray(q.mean_axis_cosine(1)) > 0).sum() != (np.asarray(q.mean_axis_cosine(2)) > 0).sum()


def test_g11a_i_the_face_form_is_the_section_column() -> None:
    q = _rule()
    rz = trace_space(_faces(CoordSystem.CYLINDRICAL), q, hand_energy_factor(1))
    xy = trace_space(_faces(CoordSystem.CARTESIAN), q, hand_energy_factor(1))
    np.testing.assert_array_equal(face_form_weights(rz.summand(YMAX)), _column_form(q, 2))
    np.testing.assert_array_equal(face_form_weights(xy.summand(YMAX)), _column_form(q, 1))
    np.testing.assert_array_equal(face_form_weights(rz.summand(Face(0, +1))), _column_form(q, 0))


def test_g11a_ii_the_half_range_partition_is_the_section_column() -> None:
    q = _rule()
    z = np.asarray(q.mean_axis_cosine(2))
    from orpheus.numerics.tangential import half_range

    section = orbit_space_of(CoordSystem.CYLINDRICAL, 2).section
    for face, leaving in ((YMAX, z > 0), (YMIN, z < 0)):
        column, sign = section.normal(face)
        assert half_range(q, column, sign=sign).outflow.array().tolist() == np.flatnonzero(leaving).tolist(), face


def test_g11a_iii_the_door_refuses_a_leg_weighed_on_the_wrong_column() -> None:
    q = _rule()
    energy = hand_energy_factor(1)
    rz_faces, xy_faces = _faces(CoordSystem.CYLINDRICAL), _faces(CoordSystem.CARTESIAN)
    honest = trace_space(rz_faces, q, energy)
    assert is_angular_trace(honest)
    # The ymax leg on the (r, z) support weighed by the column-1 form: the form the index reader minted.
    rz_ymax = next(f for f in rz_faces if f.key == YMAX)
    xy_ymax = next(f for f in xy_faces if f.key == YMAX)
    wrong = _face_summand(rz_ymax, _angular_factor(xy_ymax, q), energy, rz_ymax.measure)
    forged = DirectSumSpace.of_pairs(tuple((label, wrong if label == YMAX else s) for label, s in honest.summands))
    assert not is_angular_trace(forged)


def test_g11a_iv_the_mirror_of_a_face_is_the_section_column() -> None:
    """The ordinate pairing of a mirror on a face reflects the column the section names: the realizer reads the pairing's
    motion, the deck's motion at the face lifted into the ambient space. On the (x, y) section the face ``ymax`` is mirrored
    about y; on the (r, z) section it is mirrored about z. First red at 20a49bbb3: the (r, z) call minted the y mirror (the
    face's axis index) and the folded rule refused it (``PairingDoesNotCrossError``: the fold spent sigma_y)."""
    from orpheus.geometry.deck import MirrorDeck, pairing_of
    from orpheus.geometry.region_partition import Box
    from orpheus.geometry.transformation import RigidMotion
    from orpheus.numerics.quadrature.ordinate_pairing import ordinate_pairing
    from orpheus.sn.boundary.realizer import _SNSites

    def column_mirror(column: int) -> RigidMotion:
        return RigidMotion.reflection(normal=np.eye(3)[column])

    # The (x, y) control needs a rule closed under the y mirror: the folded rule spent it (its fold is sigma_y).
    full = Quadrature.level_symmetric(sn_order=4)
    xy = orbit_space_of(CoordSystem.CARTESIAN, 2).section
    y_mirror = ordinate_pairing(full, column_mirror(1)).indices.tolist()
    assert y_mirror != ordinate_pairing(full, column_mirror(2)).indices.tolist()  # X1: the two mirrors differ
    on_xy = pairing_of(MirrorDeck(), YMAX, section=xy, box=Box((0.0, 0.0), (1.0, 3.0)))
    assert _SNSites.mirror_pairing(types.SimpleNamespace(quadrature=full), on_xy).indices.tolist() == y_mirror
    q = _rule()
    rz = orbit_space_of(CoordSystem.CYLINDRICAL, 2).section
    on_rz = pairing_of(MirrorDeck(), YMAX, section=rz, box=Box((0.0, 0.0), (2.0, 3.0)))
    got = _SNSites.mirror_pairing(types.SimpleNamespace(quadrature=q), on_rz).indices
    np.testing.assert_array_equal(got, ordinate_pairing(q, column_mirror(2)).indices)
    z = np.asarray(q.mean_axis_cosine(2))
    np.testing.assert_array_equal(z[got], -z)


def test_the_section_lifts_a_motion_of_its_coordinates_into_the_ambient_space() -> None:
    """``Section.lift_motion`` is a homomorphism from the motions of the section's coordinates into the motions of R³, the
    identity on the columns off the section: identity to identity, a product to the product, and on the (r, z) section the
    reflection and the translation of the section's axis 1 to those of the column z. First red at c49dba1ad: no such verb."""
    from orpheus.geometry.transformation import RigidMotion

    rz = orbit_space_of(CoordSystem.CYLINDRICAL, 2).section
    flip = RigidMotion(np.diag([1.0, -1.0]), np.array([0.0, 4.0]))
    shift = RigidMotion.translation_by([0.0, 3.0])
    assert rz.lift_motion(RigidMotion.identity(2)) == RigidMotion.identity(3)
    assert rz.lift_motion(flip @ shift) == rz.lift_motion(flip) @ rz.lift_motion(shift)
    assert rz.lift_motion(flip) == RigidMotion(np.diag([1.0, 1.0, -1.0]), np.array([0.0, 0.0, 4.0]))
    assert rz.lift_motion(shift) == RigidMotion.translation_by([0.0, 0.0, 3.0])
    with pytest.raises(ValueError, match="a motion of the section's 2 coordinates"):
        rz.lift_motion(RigidMotion.identity(3))


def test_a_pairing_is_the_deck_motion_at_the_face_lifted_and_its_lengths_are_the_exact_ones() -> None:
    """The motion of a pairing is :func:`deck_motion` (from :func:`exact_deck_motion`) lifted by the section: the mirror's
    plane sits at the face's position and the translation is the box's width, in R³. Two boxes of different widths give one
    ordinate permutation, read from the linear part. First red at c49dba1ad: ``pairing_of`` took a dimension and minted a
    unit translation and a mirror through the origin, in the section's coordinates."""
    from fractions import Fraction

    from orpheus.geometry.deck import MirrorDeck, TranslationDeck, deck_motion, pairing_of
    from orpheus.geometry.region_partition import Box
    from orpheus.numerics.quadrature.ordinate_pairing import ordinate_pairing

    rz = orbit_space_of(CoordSystem.CYLINDRICAL, 2).section
    box = Box((0.0, 0.1), (2.0, 0.3))
    for deck in (MirrorDeck(), TranslationDeck()):
        pairing = pairing_of(deck, YMAX, section=rz, box=box)
        assert pairing.motion == rz.lift_motion(deck_motion(deck, YMAX, box))
        assert pairing.motion.dimension == 3 and pairing.section == rz
    wrap = pairing_of(TranslationDeck(), YMAX, section=rz, box=box).motion.translation
    assert wrap.tolist() == [0.0, 0.0, float(Fraction(0.3) - Fraction(0.1))]
    mirror = pairing_of(MirrorDeck(), YMAX, section=rz, box=box).motion.translation
    assert mirror.tolist() == [0.0, 0.0, float(2 * Fraction(0.3))]
    q = _rule()
    wide = pairing_of(MirrorDeck(), YMAX, section=rz, box=Box((0.0, 0.0), (2.0, 7.0)))
    narrow = pairing_of(MirrorDeck(), YMAX, section=rz, box=box)
    assert wide.motion != narrow.motion and wide.motion.linear_part == narrow.motion.linear_part
    assert ordinate_pairing(q, wide.motion.linear_part) == ordinate_pairing(q, narrow.motion.linear_part)


@pytest.mark.parametrize("dimension", [1, 2, 3])
def test_the_realizer_and_the_pairing_give_one_ordinate_permutation_on_every_cartesian_face(dimension: int) -> None:
    """On every face of the Cartesian sections the realizer's ordinate permutation is the one of the pairing's motion, which is
    the mirror of the column the face's axis is."""
    from orpheus.geometry.deck import MirrorDeck, pairing_of
    from orpheus.geometry.region_partition import Box
    from orpheus.geometry.transformation import RigidMotion
    from orpheus.numerics.quadrature.ordinate_pairing import ordinate_pairing
    from orpheus.sn.boundary.realizer import _SNSites

    q = Quadrature.level_symmetric(sn_order=4)
    section = orbit_space_of(CoordSystem.CARTESIAN, dimension).section
    box = Box((0.0,) * dimension, (1.0,) * dimension)
    for face in (f for f in Face.all() if f.axis < dimension):
        pairing = pairing_of(MirrorDeck(), face, section=section, box=box)
        expected = ordinate_pairing(q, RigidMotion.reflection(normal=np.eye(3)[face.axis]))
        assert _SNSites.mirror_pairing(types.SimpleNamespace(quadrature=q), pairing) == expected, face


def test_a_pairing_reads_its_law_from_its_section() -> None:
    """A hand-built pairing whose mirror or translation stands on another column than the one its section names is refused:
    on the (r, z) section the face ``ymax`` mirrored about y, or glued along y, is not its own mirror nor its periodic
    gluing. First red at c49dba1ad: the pairing carried no section, and its law read the face's axis as a column."""
    from orpheus.geometry.deck import DeckError, FacePairing
    from orpheus.geometry.transformation import RigidMotion

    rz = orbit_space_of(CoordSystem.CYLINDRICAL, 2).section
    assert FacePairing(YMAX, YMAX, RigidMotion.reflection(normal=np.eye(3)[2]), rz).is_self_paired
    with pytest.raises(DeckError, match="not the reflection in its own plane"):
        FacePairing(YMAX, YMAX, RigidMotion.reflection(normal=np.eye(3)[1]), rz)
    assert not FacePairing(YMAX, YMIN, RigidMotion.translation_by([0.0, 0.0, 2.0]), rz).is_self_paired
    with pytest.raises(DeckError, match="along its axis"):
        FacePairing(YMAX, YMIN, RigidMotion.translation_by([0.0, 2.0, 0.0]), rz)


def test_a_pairing_refuses_a_motion_of_another_dimension_and_a_translation_off_its_column() -> None:
    """Two refusals of the pairing's law, each reached by an input no earlier check refuses: on the 2-D (x, y) section a
    motion of the section's dimension (2) in place of the ambient one (3), and a periodic gluing of ``xmin`` to ``xmax``
    whose translation has the face's sign along x but also a component along y. Controls: the same gluing in the ambient
    dimension and on the column is admitted. Each refusal removed in turn reddens this test."""
    from orpheus.geometry.deck import DeckError, FacePairing
    from orpheus.geometry.domain import orbit_space_of
    from orpheus.geometry.transformation import RigidMotion

    xy = orbit_space_of(CoordSystem.CARTESIAN, 2).section
    xmin, xmax = Face(0, -1), Face(0, +1)
    with pytest.raises(DeckError, match=r"face xmin is paired by a motion of dimension 2, not one of the ambient space of dimension 3"):
        FacePairing(xmin, xmax, RigidMotion.translation_by([-0.5, 0.0]), xy)
    with pytest.raises(DeckError, match=r"face xmin is glued to xmax by a translation \[-0.5, 0.1, 0.0\]"):
        FacePairing(xmin, xmax, RigidMotion.translation_by([-0.5, 0.1, 0.0]), xy)
    assert FacePairing(xmin, xmax, RigidMotion.translation_by([-0.5, 0.0, 0.0]), xy).partner == xmax


def test_a_site_refuses_a_box_that_leaves_the_chamber() -> None:
    """The site reads the domain's own check of its box (:func:`~orpheus.geometry.domain.require_box_in_chamber`): a box
    of a 1-D cylinder from r = -1 crosses the wall r = 0, and a 2-D box on a 1-D section has an axis too many; both are
    refused as the domain refuses them. First red: the site admitted both."""
    from orpheus.geometry.domain import orbit_space_of
    from orpheus.geometry.region_partition import Box
    from orpheus.transport.boundary_conditions.admission import FaceSite

    cylinder = orbit_space_of(CoordSystem.CYLINDRICAL, 1)
    with pytest.raises(ValueError, match=r"FaceSite xmax: the box \(-1.0,\) to \(1.0,\) leaves the closed chamber"):
        FaceSite(Face(0, +1), cylinder, Box((-1.0,), (1.0,)))
    with pytest.raises(ValueError, match=r"FaceSite xmax: the box has 2 axes and the section of .* has 1"):
        FaceSite(Face(0, +1), cylinder, Box((0.5, 0.0), (1.0, 1.0)))


def test_a_site_is_a_face_of_its_box_in_its_section() -> None:
    """A site refuses, at construction and in both modes, a face that is not a face of its box in its section: one rule
    (:func:`~orpheus.geometry.domain.face_inventory`, which reads :meth:`Section.on_wall`), three readers (the inventory,
    the face record, the site). Typed offenders: ``ymax`` on a 1-D cylinder (off the section) and ``xmin`` of a solid
    sphere (the pole, on a wall of the chamber). Controls: the outer face of the solid sphere and the inner face of a
    hollow one are admitted. First red: the site admitted both offenders."""
    from orpheus.geometry.domain import orbit_space_of
    from orpheus.geometry.region_partition import Box
    from orpheus.transport.boundary_conditions.admission import FaceSite

    cylinder, sphere = orbit_space_of(CoordSystem.CYLINDRICAL, 1), orbit_space_of(CoordSystem.SPHERICAL, 1)
    solid, hollow = Box((0.0,), (1.0,)), Box((0.5,), (1.0,))
    with pytest.raises(ValueError, match=r"FaceSite ymax: not a face of the box .* the faces are \['xmin', 'xmax'\]"):
        FaceSite(Face(1, +1), cylinder, hollow)
    with pytest.raises(ValueError, match=r"FaceSite xmin: not a face of the box .* the faces are \['xmax'\]"):
        FaceSite(Face(0, -1), sphere, solid)
    assert FaceSite(Face(0, +1), sphere, solid).face == Face(0, +1)
    assert FaceSite(Face(0, -1), sphere, hollow).face == Face(0, -1)


def test_a_site_holds_its_face_its_orbit_space_and_its_box_and_reads_curvature_from_the_group() -> None:
    """A site is the face, the orbit space and the box (what a domain answers for one of its faces); a face is curved iff the
    continuous part of the group moves its normal. On the (r, z) section ``xmax`` is curved and ``ymax`` is not; every face
    of a Cartesian section is flat; the radial faces of the cylinder and the sphere are curved. First red at c49dba1ad: the
    site held a coordinate word and a dimension, and curvature read the word."""
    import dataclasses

    from orpheus.geometry.region_partition import Box
    from orpheus.transport.boundary_conditions import FaceSite

    assert tuple(f.name for f in dataclasses.fields(FaceSite)) == ("face", "space", "box")
    rz = orbit_space_of(CoordSystem.CYLINDRICAL, 2)
    box2 = Box((0.0, 0.0), (1.0, 1.0))
    assert FaceSite(Face(0, +1), rz, box2).is_curved and not FaceSite(YMAX, rz, box2).is_curved
    for coord in (CoordSystem.CYLINDRICAL, CoordSystem.SPHERICAL):
        assert FaceSite(Face(0, +1), orbit_space_of(coord, 1), Box((0.0,), (1.0,))).is_curved
    for dimension in (1, 2, 3):
        flat = orbit_space_of(CoordSystem.CARTESIAN, dimension)
        box = Box((0.0,) * dimension, (1.0,) * dimension)
        assert not any(FaceSite(f, flat, box).is_curved for f in Face.all() if f.axis < dimension)


def test_g11a_v_a_trace_is_the_boundary_of_one_orbit_space() -> None:
    """Faces of two orbit spaces are refused by the trace's builder: the ``ymax`` of the (x, y) section beside the other three
    faces of the (r, z) section (``xmax``, the radial axis's outer face, and ``ymin``) would weigh one leg on column 1. First red at 20a49bbb3: a face
    record carried no orbit space."""
    rz_faces, xy_faces = _faces(CoordSystem.CYLINDRICAL), _faces(CoordSystem.CARTESIAN)
    mixed = tuple(f for f in rz_faces if f.key != YMAX) + tuple(f for f in xy_faces if f.key == YMAX)
    assert len(mixed) == 3 and len({f.key for f in mixed}) == 3  # X1: one face per key, so only the orbit spaces differ
    with pytest.raises(ValueError, match="a trace is the boundary of one orbit space"):
        trace_space(mixed, _rule(), hand_energy_factor(1))


_RZ_DOORS = ("MaterialMesh", "SNProblem", "SNProblem.from_axes", "DiffusionMesh")


@pytest.mark.parametrize("door", _RZ_DOORS)
def test_g11a_vi_every_door_that_refuses_an_rz_problem_still_refuses(door: str) -> None:
    """Reading the frame through the section opens no (r, z) problem: each of the four doors that refuse a two-dimensional
    cylindrical problem at 20a49bbb3 still refuses it, by a ``NotImplementedError`` naming the 2-D non-Cartesian case. The
    mutation that removes the two refusals of the legacy adapter reddens each door. First red at 20a49bbb3: a mesh's roles
    were keyed by face names, so this fixture (keyed by faces) is refused at the mesh's construction, before any door; on a
    name-keyed fixture the four doors refuse at 20a49bbb3 too (`[M]` 2026-12-17, the probe ``rz_doors_base.py`` of the
    unit's record)."""
    from orpheus.diffusion.augmented_mesh import DiffusionMesh
    from orpheus.mesh.structured import Mesh2D
    from orpheus.sn.problem import SNProblem
    from orpheus.transport.mesh.material_mesh import MaterialMesh
    from tests.gates.cross_method.w1._fixtures import _sn_mixtures

    mixture = _sn_mixtures(1)[0]
    mesh = Mesh2D(edges_x=np.array([0.0, 1.0, 2.0]), edges_y=np.array([0.0, 1.0, 3.0]), mat_map=np.zeros((2, 2), dtype=int),
                  face_roles={Face(0, +1): 0, YMIN: MirrorDeck(), YMAX: MirrorDeck()}, coord=CoordSystem.CYLINDRICAL)
    rz_axes = (RadialAxisMesh(edges=[0.0, 1.0, 2.0], coord=AxisCoord.RADIAL_CYLINDRICAL, role_outer=0),
               AxisMesh(edges=[0.0, 1.0, 3.0], role_low=MirrorDeck(), role_high=MirrorDeck()))
    doors = {
        "MaterialMesh": lambda: MaterialMesh(mesh, {0: mixture}),
        "SNProblem": lambda: SNProblem(mesh, _rule(), {0: mixture}),
        "SNProblem.from_axes": lambda: SNProblem.from_axes(rz_axes, _rule(), {0: mixture}),
        "DiffusionMesh": lambda: DiffusionMesh(mesh, {0: mixture}),
    }
    assert tuple(doors) == _RZ_DOORS
    with pytest.raises(NotImplementedError, match="2-D non-Cartesian"):
        doors[door]()


_CURVED = {  # by hand: the faces whose normal the rotations of the group move
    (CoordSystem.CARTESIAN, 1): {Face(0, -1): False, Face(0, +1): False},
    (CoordSystem.CYLINDRICAL, 1): {Face(0, -1): True, Face(0, +1): True},
    (CoordSystem.SPHERICAL, 1): {Face(0, -1): True, Face(0, +1): True},
    (CoordSystem.CARTESIAN, 2): {f: False for f in Face.all() if f.axis < 2},
    (CoordSystem.CYLINDRICAL, 2): {Face(0, -1): True, Face(0, +1): True, YMIN: False, YMAX: False},
    (CoordSystem.CARTESIAN, 3): {f: False for f in Face.all()},
}


@pytest.mark.parametrize("geometry", list(_CURVED), ids=lambda g: f"{g[0].name.lower()}-{g[1]}" if isinstance(g, tuple) else str(g))
def test_the_orbit_space_says_which_faces_are_curved(geometry) -> None:
    """A face is curved iff the rotations of the group move its normal, the column the section names: the table over the six
    geometries and every face, written by hand. Mutation: read the face's section axis as the column; ``ymax`` of (r, z)
    (axis 1, column z) then reads the y column, which the rotations about z move. First red at c49dba1ad: no such verb."""
    space = orbit_space_of(*geometry)
    assert {face: space.is_curved(face) for face in _CURVED[geometry]} == _CURVED[geometry]
