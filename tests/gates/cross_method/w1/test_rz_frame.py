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
    return trace_faces(types.SimpleNamespace(axes=axes, ndim=2, areas=None, orbit_space=orbit_space_of(coord, 2)))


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
    from orpheus.mesh.axis import face_outflow_ordinates

    section = orbit_space_of(CoordSystem.CYLINDRICAL, 2).section
    assert face_outflow_ordinates(section, YMAX, q).tolist() == np.flatnonzero(z > 0).tolist()
    assert face_outflow_ordinates(section, YMIN, q).tolist() == np.flatnonzero(z < 0).tolist()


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
    """The ordinate pairing of a mirror on a face reflects the column the section names, minted in the ambient space. On the
    (x, y) section the face ``ymax`` is mirrored about y; on the (r, z) section it is mirrored about z. First red at 20a49bbb3:
    the (r, z) call minted the y mirror (the face's axis index) and the folded rule refused it (``PairingDoesNotCrossError``:
    the fold spent sigma_y), so a specular axial wall of an (r, z) problem was refused for the wrong reason."""
    from orpheus.geometry.deck import mirror_motion
    from orpheus.numerics.quadrature.ordinate_pairing import ordinate_pairing
    from orpheus.sn.boundary.realizer import _SNSites

    # The (x, y) control needs a rule closed under the y mirror: the folded rule spent it (its fold is sigma_y).
    full = Quadrature.level_symmetric(sn_order=4)
    xy = types.SimpleNamespace(quadrature=full, normal=orbit_space_of(CoordSystem.CARTESIAN, 2).section.normal)
    y_mirror = ordinate_pairing(full, mirror_motion("y", 3)).indices.tolist()
    assert y_mirror != ordinate_pairing(full, mirror_motion("z", 3)).indices.tolist()  # X1: the two mirrors differ
    assert _SNSites.mirror_pairing(xy, YMAX).indices.tolist() == y_mirror
    q = _rule()
    rz = types.SimpleNamespace(quadrature=q, normal=orbit_space_of(CoordSystem.CYLINDRICAL, 2).section.normal)
    got = _SNSites.mirror_pairing(rz, YMAX).indices
    np.testing.assert_array_equal(got, ordinate_pairing(q, mirror_motion("z", 3)).indices)
    z = np.asarray(q.mean_axis_cosine(2))
    np.testing.assert_array_equal(z[got], -z)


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
