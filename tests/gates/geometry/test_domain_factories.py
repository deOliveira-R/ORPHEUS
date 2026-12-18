"""The ``Domain`` factories carry what the one-axis geometry class they replace carried: the laws, the boundary read off the box, the areas.

The breakpoint laws are the factories' refusals, the boundary points are the faces of the box, and the face areas and cell measures of a mesh
are the :class:`~orpheus.geometry.orbit_volume.OrbitVolume` of the orbit space, one definition. Gates G7h (the laws and the faces), G7i (the
retired members have no successor spelled on the domain), G7k (the cell measures equal ``CoordSystem.measure`` bitwise) and G7l (the face
areas are the closed forms, bitwise).
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from orpheus.geometry import CoordSystem
from orpheus.geometry.coord import MeasureCoordinate
from orpheus.geometry.domain import Domain, orbit_space_of

pytestmark = pytest.mark.foundation

_REFUSALS = [
    pytest.param(lambda: Domain.slab((1.0,), (), left=0, right=0), ValueError, "at least 2 breakpoints", id="fewer-than-two"),
    pytest.param(lambda: Domain.slab((0.0, 1.0, 1.0), (0, 1), left=0, right=0), ValueError, "strictly increasing", id="equal-pair"),
    pytest.param(lambda: Domain.slab((0.0, 2.0, 1.0), (0, 1), left=0, right=0), ValueError, "strictly increasing", id="decreasing-pair"),
    pytest.param(lambda: Domain.slab((0.0, math.nan, 2.0), (0, 1), left=0, right=0), ValueError, r"breakpoints\[1\] is NaN", id="nan"),
    pytest.param(lambda: Domain.slab((0.0, 1.0, math.inf), (0, 1), left=0, right=0), ValueError, r"breakpoints\[2\] is infinite", id="inf"),
    pytest.param(lambda: Domain.cylinder((-0.5, 1.0), (0,), outer=0, inner=0), ValueError, "leaves the closed chamber", id="negative-radius-cylinder"),
    pytest.param(lambda: Domain.sphere((-0.5, 1.0), (0,), outer=0, inner=0), ValueError, "leaves the closed chamber", id="negative-radius-sphere"),
    pytest.param(lambda: Domain.slab((0.0, 1.0, 2.0), (0,), left=0, right=0), ValueError, "one material id per region|one material id", id="material-id-count"),
    pytest.param(lambda: Domain.slab((0.0, 1.0, 2.0), (0, 1.0), left=0, right=0), TypeError, "a material id is an int", id="material-id-not-int"),
]


class TestBreakpointLaws:
    """G7h: the laws a one-axis domain admits are the factories' refusals (the clauses of the retired constructor, one row each)."""

    @pytest.mark.parametrize("build, error, fragment", _REFUSALS)
    def test_refusal(self, build, error, fragment):
        with pytest.raises(error, match=fragment):
            build()

    def test_a_slab_admits_any_origin(self):
        d = Domain.slab((-1.0, 0.0, 2.0), (0, 1), left=0, right=0)
        assert d.regions.factors[0].breakpoints == (-1.0, 0.0, 2.0)

    def test_a_sphere_may_be_hollow(self):
        d = Domain.sphere((0.1, 1.0), (0,), outer=0, inner=1)
        assert d.regions.factors[0].breakpoints[0] == 0.1


_BOUNDARY_TABLE = [
    (CoordSystem.CARTESIAN, 0.0, 2), (CoordSystem.CARTESIAN, 1.0, 2),
    (CoordSystem.CYLINDRICAL, 0.0, 1), (CoordSystem.CYLINDRICAL, 0.5, 2),
    (CoordSystem.SPHERICAL, 0.0, 1), (CoordSystem.SPHERICAL, 0.5, 2),
]


def _body(coord: CoordSystem, r_0: float) -> Domain:
    if coord is CoordSystem.CARTESIAN:
        return Domain.slab((r_0, 2.0), (0,), left=0, right=0)
    factory = Domain.cylinder if coord is CoordSystem.CYLINDRICAL else Domain.sphere
    return factory((r_0, 2.0), (0,), outer=0, **({"inner": 0} if r_0 > 0 else {}))


class TestTheBoundaryIsDerived:
    """G7h: one role per face of the box (what the retired ``boundary_points`` listed): a solid body has one face, a hollow one and a slab two."""

    @pytest.mark.parametrize("coord, r_0, n_faces", _BOUNDARY_TABLE, ids=[f"{c.name.lower()}-r0={r}" for c, r, _ in _BOUNDARY_TABLE])
    def test_boundary_points(self, coord, r_0, n_faces):
        d = _body(coord, r_0)
        assert len(d.faces) == n_faces == len(d.roles)
        assert (d.box.lower[0], d.box.upper[0]) == (r_0, 2.0)


@pytest.mark.parametrize("name", ["coord", "breakpoints", "mat_ids", "face_roles", "is_hollow", "boundary_points", "intervals", "measure", "tags"])
def test_g7i_a_domain_carries_none_of_the_retired_members(name):
    """G7i. Nine of the ten spellings of the retired one-axis class are no member of the domain (the tenth, ``symmetry``, is a ``Realization``
    here and not the colouring symmetry it was): their successors are the derived verbs (``regions``, ``materials``, ``roles``,
    ``quotient.orbit_volume``). Mutation: a ``coord`` or ``breakpoints`` property added to ``Domain`` reddens it."""
    assert not hasattr(Domain.slab((0.0, 1.0), (0,), left=0, right=0), name)


_COORDS = [CoordSystem.CARTESIAN, CoordSystem.CYLINDRICAL, CoordSystem.SPHERICAL]
_EDGES = np.concatenate([np.linspace(0.0, 5.0, 2001), np.random.default_rng(7).uniform(0.0, 9.0, 4000)])
_EDGES.sort()


@pytest.mark.parametrize("coord", _COORDS, ids=lambda c: c.name.lower())
def test_g7k_the_cell_measures_equal_the_coordinate_measure_bitwise(coord):
    """G7k. ``OrbitVolume.cell_measures(edges)`` equals ``CoordSystem.measure`` of each cell, bitwise, on the three coordinate words
    (the measures the interval rules and a two-dimensional mesh read). Mutation: a cell volume as ``measure(b) - measure(a)`` with the sign or the constant re-derived."""
    edges = np.unique(_EDGES)
    volume = orbit_space_of(coord, 1).orbit_volume
    ref = coord.measure(edges)
    assert volume.cell_measures(edges).tobytes() == ref.tobytes()


def test_g7l_the_face_areas_are_the_closed_forms_bitwise():
    """G7l. ``OrbitVolume.at`` is the closed-form area of the orbit, ``(|W|/2) S_(p-1) r**(p-1)``, and equals ``1``, ``2 pi r`` and ``4 pi r**2``
    BITWISE on the three words. The sphere's ``c * T'(r)`` differs from ``4 pi r**2`` on the same edges (the control: the two spellings of one
    quantity are two floating-point products, and only the closed form is the area).
    Mutation: the body ``constant * MeasureCoordinate.derivative(r)`` moves the sphere on 37308 of 80000 random edges and reddens this row; a
    cylinder density times ``1 + 1e-15`` reddens it too."""
    edges = np.unique(_EDGES)
    closed = {CoordSystem.CARTESIAN: np.ones_like(edges), CoordSystem.CYLINDRICAL: 2.0 * np.pi * edges, CoordSystem.SPHERICAL: 4.0 * np.pi * edges**2}
    for coord, expected in closed.items():
        assert orbit_space_of(coord, 1).orbit_volume.at(edges).tobytes() == expected.tobytes(), coord
    v = orbit_space_of(CoordSystem.SPHERICAL, 1).orbit_volume
    derived = v.constant * MeasureCoordinate(v.exponent).derivative(edges)
    assert np.any(derived != closed[CoordSystem.SPHERICAL]), "control: c * T' is a different rounding of the sphere's area"
