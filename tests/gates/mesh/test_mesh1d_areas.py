"""The face areas of a one-dimensional mesh are the density of the orbit space's volume.

The mesh half of ``tests/gates/geometry/test_domain_factories.py`` (a geometry-layer file cannot import the mesh): ``Mesh1D.areas`` IS
``OrbitVolume.at(edges)`` bitwise on the three coordinate words, the one definition of the face measure. The mesh is built directly, so the
row reads the areas and not the mesher.
"""

from __future__ import annotations

import numpy as np
import pytest

from orpheus.geometry import CoordSystem
from orpheus.geometry.domain import orbit_space_of
from orpheus.geometry.face import Face
from orpheus.mesh import Mesh1D

pytestmark = pytest.mark.foundation

_COORDS = [CoordSystem.CARTESIAN, CoordSystem.CYLINDRICAL, CoordSystem.SPHERICAL]


def _mesh(coord: CoordSystem, edges: np.ndarray) -> Mesh1D:
    return Mesh1D(
        coord=coord, edges=edges, volumes=coord.measure(edges), region_ids=np.zeros(len(edges) - 1, dtype=int), region_materials=(0,),
        face_roles={Face(0, -1): 0, Face(0, +1): 0} if coord is CoordSystem.CARTESIAN or edges[0] > 0.0 else {Face(0, +1): 0},
    )


@pytest.mark.parametrize("coord", _COORDS, ids=lambda c: c.name.lower())
def test_g7j_the_mesh_areas_are_the_orbit_volume_density(coord):
    """``Mesh1D.areas`` IS ``OrbitVolume.at(edges)``, bitwise: the one definition of the face measure.

    Mutation: ``Mesh1D`` reads ``constant * T'(r)`` on the sphere (a second rounding of the area, one or two ulp away on 37308 of 80000 random
    edges): the sphere row reddens and the cylinder row stays green, which is the control that the gate reads the body and not the plumbing.
    A ``4 pi r**2`` spelling is bitwise ``at`` (measured), so this row does not distinguish it; the closed-form row of
    ``test_domain_factories.py`` pins the body."""
    edges = np.sort(np.random.default_rng(5).uniform(0.0, 9.0, 61))
    edges[0] = 0.0
    volume = orbit_space_of(coord, 1).orbit_volume
    assert _mesh(coord, edges).areas.tobytes() == volume.at(edges).tobytes()


def test_the_radial_axis_of_a_two_dimensional_mesh_is_its_first() -> None:
    """``Mesh2D.volumes`` puts the cell measures on the first axis: for both words a 2-D mesh carries the quotient's radial column is the
    ambient column of its section's first axis. Mutation: the quotient of ``orbit_space_of`` read at another section."""
    from orpheus.geometry import CoordSystem

    for coord in (CoordSystem.CARTESIAN, CoordSystem.CYLINDRICAL):
        space = orbit_space_of(coord, 2)
        assert space.section.direction(0) == space.radial_column, coord
