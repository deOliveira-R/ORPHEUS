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
