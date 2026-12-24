"""U9b step 3': the method meshes (``CPMesh``, ``MCMesh``, ``MOCMesh``) read a ``StructuredMesh``.

The rows read the colouring symmetry the method meshes and ``MaterialMesh`` share, the behaviour of the three classes on a builder's mesh, the material map, the refusal of a
body of more than one axis and ``bind`` on a method mesh. The static rows (the scanners over the sources) live in ``test_carriers_read_the_structured_mesh.py``, with the
carriers' own.
"""

from __future__ import annotations

import numpy as np
import pytest

from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.deck import MirrorDeck
from orpheus.geometry.domain import Domain
from orpheus.geometry.face import Face
from orpheus.mesh.mesher import Mesher
from orpheus.mesh.partition import CellsByCount

pytestmark = pytest.mark.foundation

_CARRIERS = "tests/gates/cross_method/w1/test_carriers_read_the_structured_mesh.py"

_INNER, _OUTER = Face(0, -1), Face(0, +1)


def _old_bodies():
    """``(name, Mesh1D, elements)``: one-axis bodies with the order of their colouring group written by hand.

    The bodies with 2 elements are Cartesian with equal end roles, mirror-symmetric breakpoints and materials that read the same from both ends; every other body breaks one of
    the four (the materials, the widths, the roles, the chart).
    """
    mirror = MirrorDeck()
    cases = (
        ("A|B|A tagged", CoordSystem.CARTESIAN, [0.0, 1.0, 2.0, 3.0], [0, 1, 0], {_INNER: 0, _OUTER: 0}, 2),
        ("A|B|A mirrors", CoordSystem.CARTESIAN, [0.0, 1.0, 2.0, 3.0], [0, 1, 0], {_INNER: mirror, _OUTER: mirror}, 2),
        ("A|B|A off the origin", CoordSystem.CARTESIAN, [-1.5, -0.5, 0.5, 1.5], [0, 1, 0], {_INNER: 0, _OUTER: 0}, 2),
        ("one material", CoordSystem.CARTESIAN, [0.0, 1.0, 2.0, 3.0], [1, 1, 1], {_INNER: mirror, _OUTER: mirror}, 2),
        ("A|B|B", CoordSystem.CARTESIAN, [0.0, 1.0, 2.0, 3.0], [0, 1, 1], {_INNER: 0, _OUTER: 0}, 1),
        ("A|B|C", CoordSystem.CARTESIAN, [0.0, 1.0, 2.0, 3.0], [0, 1, 2], {_INNER: 0, _OUTER: 0}, 1),
        ("unequal widths", CoordSystem.CARTESIAN, [0.0, 1.0, 2.5, 3.0], [0, 1, 0], {_INNER: 0, _OUTER: 0}, 1),
        ("two tags", CoordSystem.CARTESIAN, [0.0, 1.0, 2.0, 3.0], [0, 1, 0], {_INNER: 0, _OUTER: 1}, 1),
        ("mirror and tag", CoordSystem.CARTESIAN, [0.0, 1.0, 2.0, 3.0], [0, 1, 0], {_INNER: mirror, _OUTER: 0}, 1),
        ("solid cylinder", CoordSystem.CYLINDRICAL, [0.0, 1.0, 2.0, 3.0], [0, 1, 0], {_OUTER: 0}, 1),
        ("hollow cylinder", CoordSystem.CYLINDRICAL, [0.5, 1.0, 1.5, 2.0], [0, 1, 0], {_INNER: 0, _OUTER: 0}, 1),
        ("sphere", CoordSystem.SPHERICAL, [0.0, 1.0, 2.0, 3.0], [0, 1, 0], {_OUTER: 0}, 1),
    )
    for name, coord, breakpoints, materials, roles, elements in cases:
        domain = Domain.interval(coord, breakpoints, materials, roles)
        yield name, Mesher(domain).partition(CellsByCount.uniform_width(2)).mesh, elements


@pytest.mark.rests_on(f"{_CARRIERS}::test_g9b_each_carriers_material_read_is_the_meshs_cell_materials")
def test_the_one_axis_symmetry_of_a_structured_mesh_is_the_old_meshs() -> None:
    """``one_axis_symmetry`` of the structured mesh equals ``Mesh1D.symmetry`` of the mesh it upgrades, body by body, with the order of each group written by hand.

    ``Mesh1D.symmetry`` is the independent side: it reads the old class's region table and ``face_roles``. Red before the function existed (``ImportError``).
    Mutation: the materials of the shared function rolled by one cell, or replaced by zeros.
    """
    from orpheus.mesh.legacy_adapter import structured_of
    from orpheus.mesh.structured import one_axis_symmetry

    bodies = list(_old_bodies())
    assert len(bodies) == 12 and {elements for _, _, elements in bodies} == {1, 2}
    for name, old, elements in bodies:
        group = one_axis_symmetry(structured_of(old))
        assert len(group.elements) == elements, name
        assert group == old.symmetry, name
