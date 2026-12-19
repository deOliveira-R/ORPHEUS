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
from orpheus.geometry.face import Face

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
        assert d.one_axis_factor().breakpoints == (-1.0, 0.0, 2.0)

    def test_a_sphere_may_be_hollow(self):
        d = Domain.sphere((0.1, 1.0), (0,), outer=0, inner=1)
        assert d.one_axis_factor().breakpoints[0] == 0.1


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


# -- the one-axis verb, and the two pins the retired geometry's tests held ----------------------------------------------------------------


def test_the_one_axis_verb_returns_the_factor_of_a_one_axis_domain():
    """``Domain.one_axis_factor`` is the one answer to "the axis factor of this domain, or a refusal": the cuts of a slab, a cylinder and a
    sphere, written here by hand, end to end."""
    assert Domain.slab((0.0, 0.5, 2.5, 3.0), (1, 0, 1), left=0, right=0).one_axis_factor().breakpoints == (0.0, 0.5, 2.5, 3.0)
    assert Domain.cylinder((0.0, 0.25, 1.0), (1, 0), outer=0).one_axis_factor().breakpoints == (0.0, 0.25, 1.0)
    assert Domain.sphere((0.5, 1.0, 2.0), (1, 0), outer=0, inner=1).one_axis_factor().breakpoints == (0.5, 1.0, 2.0)


def test_the_one_axis_verb_refuses_a_domain_that_is_not_cut_along_one_axis():
    """A 1-D domain cut by a radial level, a plane cell cut along two axes and a plane cell cut along one (every ``slab_pin_cell``) are
    legal values of a domain and are no domain of one axis: one refusal, one wording.

    Mutation: the verb returns ``regions.factors[0]`` without asking it is an axis (the radial row reddens); without asking the box is of
    dimension 1 (the plane-cell row reddens)."""
    from tests._harness import foreign_domains as foreign

    with pytest.raises(ValueError, match="one axis"):
        foreign.one_axis_cut_by_a_radial_level().one_axis_factor()
    with pytest.raises(ValueError, match="one axis"):
        foreign.plane_cell_cut_along_two_axes().one_axis_factor()
    from orpheus.mc.solver import default_slab_pin_cell

    for cell in (foreign.plane_cell_of_mirrors(), default_slab_pin_cell()):  # one factor, an axis, in a box of dimension 2
        with pytest.raises(ValueError, match="one axis"):
            cell.one_axis_factor()


def test_the_pin_cell_half_cell_assigns_fuel_clad_coolant_to_its_regions_in_order():
    """The half cell is fuel | clad | coolant, ids 2, 1, 0, from the left: read against the regions at one point of each, by hand.

    Mutation: the ids reversed ``(0, 1, 2)``."""
    cell = Domain.pwr_slab_half_cell()
    assert cell.materials == (2, 1, 0)
    assert [int(cell.material_at([x])) for x in (0.45, 1.0, 1.5)] == [2, 1, 0]


@pytest.mark.parametrize("r_0", [0.0, 0.25, -1.5])
def test_from_thicknesses_is_the_left_fold_of_the_widths_from_any_origin(r_0):
    """The stored breakpoints are the left fold from ``r_0``, bit for bit, whatever its sign: the origin of a slab is free.

    Mutation: ``initial=min(r_0, 0.0)`` (a positive origin clamped) reddens the 0.25 row; a dropped origin reddens both others."""
    widths = (0.1, 0.2, 0.3, 0.4, 0.5)
    folded = [r_0]
    for t in widths:
        folded.append(folded[-1] + t)
    domain = Domain.from_thicknesses(coord=CoordSystem.CARTESIAN, thicknesses=widths, mat_ids=range(5), roles={_LOW: 0, _HIGH: 0}, r_0=r_0)
    assert domain.one_axis_factor().breakpoints == tuple(folded) and domain.materials == (0, 1, 2, 3, 4)


def test_from_thicknesses_is_the_left_fold_of_the_widths():
    """``from_thicknesses`` stores the left fold :math:`((r_0 + t_0) + t_1) + t_2`, bit for bit; a correctly rounded sum of the same widths
    (``math.fsum``) is another float, so a different fold is seen.

    Mutation: the breakpoints from a prefix ``math.fsum``."""
    widths = (0.1, 0.2, 0.3)
    left_fold = ((0.0 + 0.1) + 0.2) + 0.3
    assert left_fold != math.fsum(widths), "control: the left fold and the exact sum differ on this witness"
    domain = Domain.from_thicknesses(coord=CoordSystem.CARTESIAN, thicknesses=widths, mat_ids=(0, 1, 2), roles={_LOW: 0, _HIGH: 0})
    assert domain.one_axis_factor().breakpoints[-1] == left_fold


_LOW, _HIGH = Face(0, -1), Face(0, +1)


# -- the invariants of the retired structured geometry's own gates, held by the domain's factories -------------------------------------------


@pytest.mark.parametrize(
    "thicknesses, r_0",
    [(("0.5", "2.0"), 0.0), ((True, True), 0.0), ((0.5, 2.0), "0.0")],
    ids=["string-thickness", "bool-thickness", "string-origin"],
)
def test_from_thicknesses_refuses_a_scalar_that_is_not_a_real_number(thicknesses, r_0):
    """No coercion of a string or a bool into a width or an origin. Mutation: the factory casts with ``float``."""
    with pytest.raises(TypeError, match="must be a real number"):
        Domain.from_thicknesses(coord=CoordSystem.CARTESIAN, thicknesses=thicknesses, mat_ids=(0, 1), roles={_LOW: 0, _HIGH: 0}, r_0=r_0)


def test_a_role_is_a_deck_or_a_tag_and_a_deck_is_accepted():
    """``None`` and a string are no role (the refusal names the three kinds); a mirror and a tag are. Mutation: the parse admits ``None``."""
    from orpheus.geometry import MirrorDeck

    for bad in (None, "vacuum"):
        with pytest.raises(TypeError, match="a face role is a MirrorDeck, a TranslationDeck or an int tag"):
            Domain.slab((0.0, 1.0), (0,), left=bad, right=0)
    built = Domain.slab((0.0, 2.0), (0,), left=MirrorDeck(), right=3)
    assert built.roles[_LOW] == MirrorDeck() and built.roles[_HIGH] == 3


def test_the_roles_are_exactly_the_faces_of_the_body():
    """A role at the centre of a solid body, a hollow body without its inner role and a slab with one role are refused by the faces' own law.

    Mutation: ``Domain.roles`` checked for membership of the faces rather than equality with them."""
    with pytest.raises(ValueError, match="are not the faces"):
        Domain.interval(CoordSystem.SPHERICAL, (0.0, 2.0), (0,), {_LOW: 0, _HIGH: 0})
    with pytest.raises(ValueError, match="are not the faces"):
        Domain.interval(CoordSystem.CYLINDRICAL, (0.5, 2.0), (0,), {_HIGH: 0})
    with pytest.raises(ValueError, match="are not the faces"):
        Domain.interval(CoordSystem.CARTESIAN, (0.0, 1.0), (0,), {_LOW: 0})


def test_a_string_coordinate_is_refused_by_the_door():
    """The coordinate is a ``CoordSystem`` member, never the retired kind tag. Mutation: the door accepts ``'SLB'``."""
    with pytest.raises(TypeError, match="reads a CoordSystem"):
        Domain.interval("SLB", (0.0, 1.0), (0,), {_LOW: 0, _HIGH: 0})


def test_breakpoints_are_stored_not_re_derived_and_numpy_and_int_inputs_are_canonical():
    """Five breakpoints whose widths re-add to other floats round-trip bitwise; integer and numpy inputs are stored as ``float`` and ``int``;
    ``-0.0`` is the stored ``+0.0``. Mutation: the factory stores the widths' running sum."""
    import numpy as np

    edges = (0.0, 0.17, 0.45, 0.62, 1.0)
    widths = np.diff(edges).tolist()
    refolded = ((((0.0 + widths[0]) + widths[1]) + widths[2]) + widths[3])
    assert refolded != edges[-2], "control: the widths re-add to another float"
    assert Domain.slab(edges, (0, 1, 2, 3), left=0, right=0).one_axis_factor().breakpoints == edges
    d = Domain.slab((0, np.float64(1.0), 2), (np.int64(3), 1), left=0, right=0)
    factor = d.one_axis_factor()
    assert all(type(b) is float for b in factor.breakpoints) and factor.breakpoints == (0.0, 1.0, 2.0)
    assert all(type(m) is int for m in d.materials) and d.materials == (3, 1)
    assert math.copysign(1.0, Domain.slab((-0.0, 1.0), (0,), left=0, right=0).one_axis_factor().breakpoints[0]) == 1.0


def test_the_pin_cells_are_the_documented_bodies():
    """The Wigner-Seitz cell is a cylinder cut at the radii and the cell radius, ids 2, 1, 0, outer tag 0 on its one face; the half cell is
    the thickness fold with a mirror on each face. Mutation: the outer tag moved, or a radius dropped."""
    ws = Domain.wigner_seitz_pin_cell(r_fuel=0.9, r_clad=1.1, pitch=3.6)
    assert (ws.one_axis_factor().breakpoints, ws.materials, dict(ws.roles)) == ((0.0, 0.9, 1.1, float(3.6 / math.sqrt(math.pi))), (2, 1, 0), {_HIGH: 0})
    from orpheus.geometry import MirrorDeck

    half = Domain.pwr_slab_half_cell(fuel_half=0.9, clad_thick=0.2, cool_thick=0.7)
    assert half == Domain.from_thicknesses(
        coord=CoordSystem.CARTESIAN, thicknesses=(0.9, 0.2, 0.7), mat_ids=(2, 1, 0), roles={_LOW: MirrorDeck(), _HIGH: MirrorDeck()},
    )


def test_adjacent_regions_may_share_a_material():
    """Two neighbouring regions with one id are legal (the colouring is not required to be injective). Mutation: ``Domain`` refuses a repeated id."""
    d = Domain.slab((0.0, 1.0, 2.0), (3, 3), left=0, right=0)
    assert d.materials == (3, 3) and d.material_at([[0.5]]).tolist() == [3]
