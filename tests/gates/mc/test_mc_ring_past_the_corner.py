"""A ring of a Monte Carlo pin cell at or past the cell's corner is refused; one just inside it builds.

The square cell ``[0, pitch]^2`` reaches the distance ``pitch/sqrt(2)`` from its centre at the corners and no farther, so a ring
radius at or past it bounds a ring that holds no point of the cell: the input contradicts itself, and the flight would never
meet its material. The region partition refuses such a radius (the ring past it holds no point of the box), and both MC builders
reach it: the concentric pin cell (its radii less the last) and ``_partition_of``, the partition ``MCMesh`` builds over a
cylinder mesh (its interior edges). The
message names the ring, its centre and the box, which is what a caller who gave a pitch and radii can act on.

First red, on the tree before the refusal: both builders constructed with the ring past the corner.
"""
from __future__ import annotations

import pytest
from tests._harness import meshes

pytestmark = pytest.mark.foundation

#: pitch/sqrt(2) = 0.8909545...: the ring 0.9 lies past the corner, 0.88 just inside it.
_PITCH = 1.26


def _cylinder_mesh(edges):
    from orpheus.geometry import Domain
    from orpheus.mesh import CellsByCount

    return meshes.mesh_of(Domain.cylinder(edges, tuple(range(len(edges) - 1)), outer=0), CellsByCount.uniform_width(1))


def test_a_pin_cell_ring_past_the_corner_is_refused() -> None:
    from orpheus.mc.solver import concentric_pin_cell

    with pytest.raises(ValueError, match=r"the ring from 0\.9 (to 1\.0|outward) about the centre \(0\.63, 0\.63\).*the box \(0\.0, 0\.0\) to \(1\.26, 1\.26\)"):
        concentric_pin_cell((0.5, 0.9), (0, 1, 2), _PITCH)
    assert concentric_pin_cell((0.5, 0.88), (0, 1, 2), _PITCH).regions.count == 3


def test_a_cylinder_mesh_ring_past_the_corner_is_refused() -> None:
    """The cylinder-mesh builder, ``_partition_of``, read directly: ``MCMesh`` over a cylinder is refused at its binding
    today (``TOPOLOGY``, #547, ``test_mc_boundary_table.py``) before it partitions, so the class cannot reach the refusal;
    the builder it calls does, and is gated here so that the refusal holds when #547 lifts."""
    from orpheus.mc.solver import _partition_of
    from orpheus.mesh.legacy_adapter import structured_of

    with pytest.raises(ValueError, match=r"the ring from 0\.9 (to 1\.0|outward) about the centre \(0\.63, 0\.63\).*the box \(0\.0, 0\.0\) to \(1\.26, 1\.26\)"):
        _partition_of(structured_of(_cylinder_mesh((0.0, 0.5, 0.9, 1.0))), _PITCH)
    assert _partition_of(structured_of(_cylinder_mesh((0.0, 0.5, 0.88, 1.0))), _PITCH).count == 3
