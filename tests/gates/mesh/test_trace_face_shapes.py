r"""``trace_face_shapes(axes)``: the axis-tuple spelling of the traced-face list (layer DAG Phase 4).

The trace spaces are laid out over ``phase_spaces.trace_faces``, which reads the structured mesh; no production code calls this function, and it retires with the axes.

The REFERENCE is a hand-written literal per geometry: the faces carrying a trace, in ``face_labels`` order (axis
ascending, endpoint in the axis's own order), each with the per-axis cell counts of the OTHER axes. A solid radial
axis has no face at its pole and a hollow one has no trace at its inner surface (#511), so both read one face,
``xmax`` (the endpoint word ``"outer"`` reads as that face, ``mesh.axis.face_of_endpoint``). The rows are the geometries a trace is built on: slab, solid and hollow sphere
and cylinder, a non-square 2-D Cartesian mesh (``nx != ny``, so a transposed shape is visible) and a synthetic
3-axis tuple (six faces).

Named first reds: reversing the label order (``slab`` and ``cart2d`` rows), a shape that keeps the face's own axis
(``cart2d``, ``3d``), and a label list that admits the hollow inner endpoint (``hollow_*`` rows).
"""
from __future__ import annotations

import numpy as np
import pytest

from orpheus.geometry import Domain
from orpheus.geometry.deck import MirrorDeck
from orpheus.mesh import AxisMesh, CellsByCount, Mesh2D, Mesher, axes_from_legacy_mesh, trace_face_shapes
from orpheus.geometry.face import Face

pytestmark = pytest.mark.foundation


def _radial(kind: str, inner: float) -> tuple:
    build = Domain.sphere if kind == "sphere" else Domain.cylinder
    roles = {"outer": 0} if inner == 0.0 else {"outer": 0, "inner": 0}
    mesh = Mesher(build((inner, 1.0), (0,), **roles)).partition(CellsByCount.uniform_width(4)).mesh
    return axes_from_legacy_mesh(mesh)


def _slab() -> tuple:
    geometry = Domain.slab((0.0, 1.0), (0,), left=MirrorDeck(), right=MirrorDeck())
    return axes_from_legacy_mesh(Mesher(geometry).partition(CellsByCount.uniform_width(4)).mesh)


def _cart2d() -> tuple:
    mesh = Mesh2D(
        edges_x=np.linspace(0.0, 1.0, 4), edges_y=np.linspace(0.0, 1.0, 3), mat_map=np.zeros((3, 2), dtype=int),
        face_roles={face: MirrorDeck() for face in (Face(0, -1), Face(0, +1), Face(1, -1), Face(1, +1))},
    )
    return axes_from_legacy_mesh(mesh)


def _three_axes() -> tuple:
    return tuple(AxisMesh(np.linspace(0.0, 1.0, n + 1), MirrorDeck(), MirrorDeck()) for n in (2, 3, 5))


#: (axes builder, the hand literal: (face name, endpoint, shape) in the canonical order)
_CASES = {
    "slab": (_slab, ((Face(0, -1), ()), (Face(0, +1), ()))),
    "sphere": (lambda: _radial("sphere", 0.0), ((Face(0, +1), ()),)),
    "hollow_sphere": (lambda: _radial("sphere", 0.5), ((Face(0, +1), ()),)),
    "cylinder": (lambda: _radial("cylinder", 0.0), ((Face(0, +1), ()),)),
    "hollow_cylinder": (lambda: _radial("cylinder", 0.5), ((Face(0, +1), ()),)),
    "cart2d": (_cart2d, ((Face(0, -1), (2,)), (Face(0, +1), (2,)), (Face(1, -1), (3,)), (Face(1, +1), (3,)))),
    "3d": (_three_axes, (
        (Face(0, -1), (3, 5)), (Face(0, +1), (3, 5)), (Face(1, -1), (2, 5)), (Face(1, +1), (2, 5)),
        (Face(2, -1), (2, 3)), (Face(2, +1), (2, 3)),
    )),
}


@pytest.mark.parametrize("case", list(_CASES))
def test_the_traced_faces_are_the_hand_inventory(case: str) -> None:
    build, expected = _CASES[case]
    got = trace_face_shapes(build())
    if got != expected:
        pytest.fail(f"{case}: trace_face_shapes reads {got}, the hand inventory is {expected}")


def test_every_shape_is_a_tuple_of_ints() -> None:
    """A shape is the codimension-1 cell count, an ``int`` tuple (a numpy scalar would hash and compare like an int
    and still break a ``CoproductLayout`` key built from it)."""
    for case, (build, _) in _CASES.items():
        for label, shape in trace_face_shapes(build()):
            if type(shape) is not tuple or not all(type(n) is int for n in shape):
                pytest.fail(f"{case}/{label.name}: shape {shape!r} is not a tuple of int")
