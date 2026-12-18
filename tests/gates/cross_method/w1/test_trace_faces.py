r"""G06k: ``trace_faces(mesh)`` yields one ``FaceSpec`` per traced face (N06, spec 7.7 row G06k; D12).

Per face in ``face_labels`` order: ``measure`` a 0-d array on a 1-D face and of ``cell_shape`` otherwise, byte-equal to the face-area arithmetic written out here (``hand_face_area``: the 1-D
``areas[0|-1]``, and the ascending-axis outer product of the transverse widths for ``d >= 2``) on the harness slab, sphere, cylinder and box and on the 3-D box, and, the independent leg a copy cannot be, equal
within rtol 1e-13 on every box face to ``volumes / width`` of the boundary layer. ``FaceSpec.positions`` has shape ``(prod(cell_shape), mesh.ndim)`` in C order over ``cell_shape``: the atom of the named slot
``(0, 1)`` of each 3-D box face is the face coordinate on the face's axis and the centres of cell 0 and cell 1 of the transverse axes in ascending order (computed here from the mesh's edges), and on a 1-D face
``positions`` is the face coordinate, shape ``(1, 1)``. ``FaceSpec`` is ONE concrete class of ``numerics/trace.py`` with content identity: two builds are equal and hash-equal, a face differing in one position, in
``measure`` or in ``sign`` is unequal, and its arrays are read-only. First red on the base: import only. Mutations: reverse the ascending-axis order of the transverse outer product (3-D arm); list the positions in
Fortran order (``positions`` arm). Exact on any host (products of float64 edge differences computed identically; the rtol leg is a stated tolerance).
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _fixtures as fx, _trace_gate_fixtures as g
from orpheus.geometry.face import Face

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_snapshot_harness.py")]


def _meshes():
    out = {f"harness {kind}": fx.sn_problem(kind, 2)[0] for kind in fx.SN_KINDS}
    out["3-D box"] = g.box3d_problem()
    return out


def _hand_area(mesh, face):
    if mesh.ndim == 1:
        return np.asarray(mesh.areas[0] if face.key.sign < 0 else mesh.areas[-1], dtype=float)
    return np.asarray(g.hand_face_area_cart2d_like(mesh, face.key), dtype=float)


@pytest.mark.parametrize("name", ["harness slab", "harness box", "harness sphere", "harness cylinder", "3-D box"])
def test_the_measure_is_the_face_area_by_the_definition_and_by_bytes(name: str) -> None:
    from orpheus.transport.phase_spaces import trace_faces

    mesh = _meshes()[name]
    faces = tuple(trace_faces(mesh))
    if not faces:
        pytest.fail(f"{name}: no faces")
    for face in faces:
        measure = np.asarray(face.measure)
        want = _hand_area(mesh, face)
        if measure.shape != (() if mesh.ndim == 1 else tuple(face.cell_shape)) or measure.dtype != want.dtype or measure.tobytes() != want.tobytes():
            pytest.fail(f"{name} {face.key}: measure {measure.shape} differs from the hand face-area arithmetic")


def test_a_box_face_area_is_the_boundary_layer_volume_over_its_width() -> None:
    from orpheus.transport.phase_spaces import trace_faces

    checked = 0
    for name in ("harness box", "3-D box"):
        mesh = _meshes()[name]
        volumes = np.asarray(mesh.volumes, dtype=float).reshape(tuple(len(np.asarray(a.edges)) - 1 for a in mesh.axes))
        for face in trace_faces(mesh):
            axis, last = face.key.axis, face.key.sign > 0
            edges = np.asarray(mesh.axes[axis].edges, dtype=float)
            width = edges[-1] - edges[-2] if last else edges[1] - edges[0]
            layer = np.take(volumes, -1 if last else 0, axis=axis)
            if not np.allclose(np.asarray(face.measure), layer / width, rtol=1e-13, atol=0.0):
                pytest.fail(f"{name} {face.key}: measure differs from volumes / width")
            checked += 1
    if checked != 10:
        pytest.fail(f"checked {checked} box faces, expected 10 (4 + 6)")


def test_the_positions_are_the_face_cell_atoms_in_c_order() -> None:
    from orpheus.transport.phase_spaces import trace_faces

    mesh = g.box3d_problem()
    for face in trace_faces(mesh):
        positions = np.asarray(face.positions)
        if positions.shape != (int(np.prod(face.cell_shape)), mesh.ndim):
            pytest.fail(f"{face.key}: positions has shape {positions.shape}")
        transverse = [i for i in range(mesh.ndim) if i != face.key.axis]
        edges = [np.asarray(mesh.axes[i].edges, dtype=float) for i in range(mesh.ndim)]
        centre = {i: (edges[i][:-1] + edges[i][1:]) / 2 for i in transverse}
        want = np.empty(mesh.ndim)
        want[face.key.axis] = edges[face.key.axis][-1] if face.key.sign > 0 else edges[face.key.axis][0]
        want[transverse[0]], want[transverse[1]] = centre[transverse[0]][0], centre[transverse[1]][1]
        if positions[1].tobytes() != want.tobytes():
            pytest.fail(f"{face.key}: the atom of slot (0, 1) is {positions[1]}, expected {want}")
    slab = fx.sn_problem("slab", 2)[0]
    for face in trace_faces(slab):
        if np.asarray(face.positions).shape != (1, 1):
            pytest.fail(f"slab {face.key}: positions has shape {np.asarray(face.positions).shape}, expected (1, 1)")


def test_a_face_spec_has_content_identity_and_read_only_arrays() -> None:
    from orpheus.transport.phase_spaces import trace_faces
    from orpheus.numerics.trace import FaceSpec

    mesh = g.box3d_problem()
    a, b = tuple(trace_faces(mesh)), tuple(trace_faces(mesh))
    face = a[0]
    if not (isinstance(face, FaceSpec) and face == b[0] and hash(face) == hash(b[0])):
        pytest.fail("two builds of a face are not equal and hash-equal")
    moved = np.array(face.positions)
    moved[0, 0] += 1.0
    for label, other in (
        ("a position", dataclasses.replace(face, positions=moved)),
        ("the measure", dataclasses.replace(face, measure=np.asarray(face.measure) * 2.0)),
        ("the sign (the opposite face's key)", dataclasses.replace(face, key=face.key.opposite)),
    ):
        if other == face:
            pytest.fail(f"a face differing in {label} compares equal")
    for array in (face.measure, face.positions):
        if np.asarray(array).flags.writeable:
            pytest.fail("a FaceSpec array is writeable")


def test_the_axis_and_the_sign_of_a_face_are_read_from_its_key_and_stored_nowhere_else() -> None:
    """On the 3-D box the section is the identity, so a face's normal is its key's axis and sign; the face stores neither beside the
    key and its orbit space (the normal is a property read through the section, and the (r, z) row of
    ``test_rz_frame.py`` is where the column differs from the axis)."""
    from orpheus.numerics.trace import FaceSpec
    from orpheus.transport.phase_spaces import trace_faces

    mesh = g.box3d_problem()
    for face in trace_faces(mesh):
        if face.normal != (face.key.axis, face.key.sign):
            pytest.fail(f"{face.key}: the normal {face.normal} is not the key's axis and sign on the box")
    names = {f.name for f in dataclasses.fields(FaceSpec)}
    if names & {"axis_index", "sign", "normal"}:
        pytest.fail(f"FaceSpec stores {names & {'axis_index', 'sign', 'normal'}} beside the key")
    face = trace_faces(mesh)[0]
    with pytest.raises(ValueError):
        dataclasses.replace(face, key=Face.parse("north"))


def test_a_non_integer_extent_of_the_cell_shape_is_refused_and_not_truncated() -> None:
    from orpheus.transport.phase_spaces import trace_faces

    face = trace_faces(g.box3d_problem())[0]
    with pytest.raises(TypeError):
        dataclasses.replace(face, cell_shape=(3.5, 2))


@pytest.mark.parametrize("geometry, keys", [("slab", (Face(0, -1), Face(0, +1))), ("sphere", (Face(0, +1),)), ("cylinder", (Face(0, +1),)), ("hollow_sphere", (Face(0, +1),))], ids=["slab", "sphere", "cylinder", "hollow_sphere"])
def test_the_traced_faces_of_a_curvilinear_body_are_its_outer_face_alone(geometry: str, keys: tuple[str, ...]) -> None:
    r"""A solid sphere or cylinder traces ``xmax`` alone (the pole at r = 0 is the angular closure's regularity condition, not a face), the slab traces both ends: an assertion on the face
    list of the mesh itself, the keys written out here (the bare material mesh, so no boundary condition of a problem names a face that the list could be checked against by a raise).
    The hollow sphere is the control that its inner face is a tag with no trace in the list as well. Mutation: the single face of the curvilinear list renamed ``xmin``."""
    from orpheus.transport.phase_spaces import trace_faces
    from tests.gates.transport import _phase_space_cases as cases

    got = tuple(face.key for face in trace_faces(cases.GEOMETRIES[geometry]()))
    if got != keys:
        pytest.fail(f"{geometry}: the traced faces read {got}, expected {keys}")
