"""The one door that refuses a two-dimensional curvilinear mesh (``refuse_curvilinear_2d``), read on the structured mesh.

Lives in the transport tests because it reads a function of ``orpheus.transport``; the mesh it is handed is built by the mesh layer's fixtures.
"""

from __future__ import annotations

import ast
import pathlib

import numpy as np
import pytest

pytestmark = pytest.mark.foundation


def _cells_of(*edges: np.ndarray):
    from tests.gates.mesh.test_structured_mesh import _cells_of as cells_of

    return cells_of(*edges)


def _body(word: str):
    from tests.gates.mesh.test_structured_mesh import _body as body

    return body(word)


def test_g9h_the_one_door_refuses_a_curvilinear_mesh_of_two_axes_by_a_raise() -> None:
    """``refuse_curvilinear_2d`` refuses the (r, z) mesh (a Weyl group of order 2 over two axes), names ``2-D non-Cartesian`` and the scope
    boundary ``rz-mesh``, and refuses nothing else: the plane, the one-axis cylinder and the sphere pass. It is a ``raise``, so it holds under ``-O``
    (the reading of this test under each interpreter is the gate's). An AST read finds the ``raise`` of the refusal once."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck, TranslationDeck
    from orpheus.geometry.domain import Domain, orbit_space_of
    from orpheus.geometry.face import Face
    from orpheus.mesh.structured import StructuredMesh
    from orpheus.transport.mesh import curvilinear_scope
    from orpheus.transport.mesh.curvilinear_scope import refuse_curvilinear_2d
    from orpheus.values.content import FrozenMapping

    e = np.array([0.0, 1.0, 2.0])
    cells = _cells_of(e, e)
    rz = StructuredMesh.over(
        Domain(orbit_space_of(CoordSystem.CYLINDRICAL, 2), cells, (0,) * 4, FrozenMapping({Face(0, +1): 1, Face(1, -1): MirrorDeck(), Face(1, +1): MirrorDeck()})), cells
    )
    xy = StructuredMesh.over(
        Domain(orbit_space_of(CoordSystem.CARTESIAN, 2), cells, (0,) * 4, FrozenMapping({Face(a, s): TranslationDeck() for a in (0, 1) for s in (-1, 1)})), cells
    )
    with pytest.raises(NotImplementedError, match="2-D non-Cartesian") as refusal:
        refuse_curvilinear_2d(rz)
    assert "rz-mesh" in str(refusal.value)
    for mesh in (xy, StructuredMesh.over(_body("slab"), _cells_of(np.linspace(0.0, 2.0, 3))), StructuredMesh.over(_body("cylinder"), _cells_of(np.linspace(0.0, 1.7, 3))), StructuredMesh.over(_body("sphere"), _cells_of(np.linspace(0.0, 1.7, 3)))):
        refuse_curvilinear_2d(mesh)
    tree = ast.parse(pathlib.Path(curvilinear_scope.__file__).read_text())
    assert sum(isinstance(n, ast.Raise) for n in ast.walk(tree)) == 1


def _plane_over(quotient, e0: np.ndarray, e1: np.ndarray):
    """The mesh of a quotient of two axes over the cells ``e0`` x ``e1``, one material, a tag on every face of its inventory."""
    from orpheus.geometry.domain import Domain, face_inventory
    from orpheus.mesh.structured import StructuredMesh
    from orpheus.values.content import FrozenMapping

    cells = _cells_of(e0, e1)
    roles = FrozenMapping({face: k + 1 for k, face in enumerate(face_inventory(quotient, cells.box))})
    return StructuredMesh.over(Domain(quotient, cells, (0,) * ((len(e0) - 1) * (len(e1) - 1)), roles), cells)


@pytest.mark.parametrize("name", ["fold-x", "fold-xy"])
def test_the_door_asks_whether_the_quotient_is_curved_and_admits_a_mirror_folded_plane(name: str) -> None:
    """A Cartesian plane folded by mirrors is flat: its orbit volume has the exponent 1, and a Cartesian streaming operator exists for it, so the door admits it. The
    hand expectations: a plane folded once (Weyl order 2) measures its first axis as 2 times the width (cells 1 and 1.5 give 2 and 3), folded twice (order 4)
    as 4 times (4 and 6); the second axis is the width (1, 2)."""
    from orpheus.mesh.structured import StructuredMesh
    from orpheus.transport.mesh.curvilinear_scope import refuse_curvilinear_2d
    from tests.gates.geometry._folded_planes import folded_plane

    mesh = _plane_over(folded_plane(name), np.array([0.0, 1.0, 2.5]), np.array([0.0, 1.0, 3.0]))
    assert isinstance(mesh, StructuredMesh)
    weyl = {"fold-x": 2.0, "fold-xy": 4.0}[name]
    assert mesh.measures[0].tolist() == [weyl * 1.0, weyl * 1.5] and mesh.measures[1].tolist() == [1.0, 2.0]
    refuse_curvilinear_2d(mesh)


@pytest.mark.parametrize("lower", [0.0, 0.5])
def test_the_door_refuses_the_rz_mesh_solid_and_hollow_and_its_message_carries_the_scope_token(lower: float) -> None:
    """The (r, z) mesh of the cylinder, solid (the axis at 0) and hollow (an inner radius 0.5), is curved (the exponent 2 on its radial axis): refused. The message
    carries the bracketed token ``SCOPE-BOUNDARY[rz-mesh]`` beside the fragment ``2-D non-Cartesian`` that the frame gates grep."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.domain import orbit_space_of
    from orpheus.transport.mesh.curvilinear_scope import refuse_curvilinear_2d

    mesh = _plane_over(orbit_space_of(CoordSystem.CYLINDRICAL, 2), np.array([lower, lower + 1.0, lower + 2.0]), np.array([0.0, 1.0, 3.0]))
    with pytest.raises(NotImplementedError) as refusal:
        refuse_curvilinear_2d(mesh)
    assert "SCOPE-BOUNDARY[rz-mesh]" in str(refusal.value) and "2-D non-Cartesian" in str(refusal.value)
