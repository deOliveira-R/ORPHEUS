r"""A geometry's faces: the inventory rule, the group its end roles select, the roles of the named cells.

Three claims about a :class:`~orpheus.geometry.Domain` and its faces, each stated in geometry's vocabulary
alone (the layer-DAG re-filing, ``.claude/plans/layer_dag.md``, 2026-10-26, candidate 2 of the Phase 3 sub-cone report:
they lived in ``tests/gates/mesh/`` beside the mesh rows that compare a mesh with them).

* ``TestTheOneInventoryRule``: :func:`~orpheus.geometry.domain.face_inventory` names the faces by the topology law in
  one, two and three dimensions; the expected faces are written by hand
  (``tests/gates/geometry/_face_fixtures.py::FIRST_AXIS``). Its two-mesh rows (both meshes name the same first-axis
  faces, both constructors ask the one rule) stay in ``tests/gates/mesh/test_mesh2d_face_roles.py::TestTheOneInventoryRule``.
* ``TestTheSymmetryIsTheGeometrys``: ``Domain.symmetry`` is the group a direct call of ``colouring_symmetry``
  gives on the geometry's raw breakpoints, ids and end roles, with the order counted by hand (gate 6 of wave 2, law L-C
  input). The rows that a mesh gives the same group stay in ``tests/gates/mesh/test_face_roles.py::TestTheSymmetryIsTheGeometrys``
  and rest on this one.
* ``TestTheNamedCells``: ``wigner_seitz_pin_cell`` is the cylindricalised lattice cell, tag 0 on its outer surface (the
  model binds it to a white wall elsewhere); ``pwr_slab_half_cell`` is bounded by two symmetry planes, a mirror deck on
  both (the user's ruling of 2026-09-30: the role is the model's).

Every test is ``foundation``; claim kind THEOREM. Class names are kept from the source files, which keep their mesh
rows under the same class names: a citation names the file.
"""
from __future__ import annotations

from tests._harness.faces import roles_in_face_order
import inspect

import numpy as np
import pytest

from orpheus.geometry import Domain, MirrorDeck
from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.domain import face_inventory, orbit_space_of
from orpheus.geometry.region_partition import Box
from tests.gates._content_identity_helpers import require
from tests.gates.geometry._face_fixtures import FIRST_AXIS as _FIRST_AXIS
from tests.gates.geometry._face_fixtures import SLABS as _SLABS
from tests.gates.geometry._face_fixtures import reference_group as _reference
from tests.gates.geometry._face_fixtures import slab_geometry as _geometry
from orpheus.geometry.face import Face

pytestmark = pytest.mark.foundation


class TestTheOneInventoryRule:
    """The rule itself: ``face_inventory(orbit_space_of(coord, d), box)`` is ``boundary_points`` along the first axis and both ends along
    every further axis (the box's further sides are off every wall). First red: a solid radial first axis given ``xmin``
    (the pre-``FaceRoles`` ``_faces_2d`` shape)."""

    @pytest.mark.parametrize("case", list(_FIRST_AXIS))
    def test_the_rule_itself(self, case):
        coord, edges, faces = _FIRST_AXIS[case]
        first = (edges[0], edges[-1])
        assert face_inventory(orbit_space_of(coord, 1), Box((first[0],), (first[1],))) == faces
        assert face_inventory(orbit_space_of(coord, 2), Box((first[0], 1.0), (first[1], 2.0))) == faces + (Face(1, -1), Face(1, +1))
        box3 = Box((first[0], 1.0, 1.0), (first[1], 2.0, 2.0))
        if coord is CoordSystem.CARTESIAN:
            assert face_inventory(orbit_space_of(coord, 3), box3) == faces + (Face(1, -1), Face(1, +1), Face(2, -1), Face(2, +1))
        else:  # the cylindrical group has no three-dimensional orbit space: the door refuses it
            with pytest.raises(ValueError, match="no group for the coordinate word CYLINDRICAL with an orbit space of dimension 3"):
                orbit_space_of(coord, 3)


@pytest.mark.rests_on("tests/gates/geometry/test_colouring_symmetry.py::test_colouring_symmetry_reads_runs_and_roles")
class TestTheSymmetryIsTheGeometrys:
    """Gate 6, the geometry half: the geometry's group is the direct call's, of the hand-counted order, identity first."""

    @pytest.mark.parametrize("label", [row[0] for row in _SLABS])
    def test_the_geometry_gives_the_reference_group(self, label: str) -> None:
        (_, breakpoints, ids, low, high, count), = [row for row in _SLABS if row[0] == label]
        geometry = _geometry(breakpoints, ids, low, high)
        require(len(geometry.symmetry.elements) == count, f"{label}: {len(geometry.symmetry.elements)} elements, expected {count}")
        require(len(_reference(geometry).elements) == count, f"{label}: the direct call's group has the hand-counted order")
        require(geometry.symmetry.elements[0].is_identity, "the identity is first")


class TestTheNamedCells:
    """``wigner_seitz_pin_cell`` is the cylindricalised lattice cell, tag 0 on
    its outer surface (the model binds it to a white wall elsewhere);
    ``pwr_slab_half_cell`` is bounded by two symmetry planes, a mirror deck on
    both. Another role is another body (``Domain.cylinder`` /
    ``.slab``). First reds: a ``face_roles=`` or ``boundaries=`` keyword
    re-added (the signature row); the model's role changed (the role row)."""

    @pytest.mark.parametrize("name", ["wigner_seitz_pin_cell", "pwr_slab_half_cell"])
    def test_no_role_keyword(self, name):
        parameters = inspect.signature(getattr(Domain, name)).parameters
        assert not {"boundaries", "face_roles"} & set(parameters), name
        assert inspect.Parameter.VAR_KEYWORD not in {p.kind for p in parameters.values()}, name

    def test_the_models_roles(self):
        assert roles_in_face_order(Domain.wigner_seitz_pin_cell()) == (0,)
        assert roles_in_face_order(Domain.pwr_slab_half_cell()) == (MirrorDeck(), MirrorDeck())
