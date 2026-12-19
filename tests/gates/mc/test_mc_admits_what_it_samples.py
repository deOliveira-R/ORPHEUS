"""``solve_monte_carlo`` admits the domain it samples and nothing else.

The walk wraps a point by the pitch at every face of a square cell and locates it in the regions: it samples ONE kind of domain, a periodic
square cell :math:`[0, p]^2` of the Cartesian plane whose four faces carry the translation deck. A domain is a larger type (a mirror on a face,
a vacuum tag, the (r, z) orbit space, a box that is not a square at the origin), and the walk would solve each as the periodic cell without
reading the difference (measured: four mirrors, four vacuum tags and the (r, z) cylinder each returned the translation cell's eigenvalue to the
bit). The door asks the domain, and every other domain is refused with the one message of the existing check. Also gated here: the periodic-cell
factory of ``Domain`` that the pin-cell functions build through, and a point of the box that no region holds (a hole), which the walk's
lookup refuses by name where it once raised an ``IndexError`` from a tuple.

Mutations: the door removed (each refusal row reddens); the hole check removed from the walk's lookup (the hole row reddens with an
``IndexError``).
"""

from __future__ import annotations

import pytest

from orpheus.data.macro_xs.synthetic import get_mixture
from orpheus.geometry import Domain
from orpheus.geometry.deck import TranslationDeck
from orpheus.geometry.face import Face
from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition
from orpheus.mc import solver as mc
from orpheus.values.content import FrozenMapping
from tests._harness import foreign_domains as foreign

pytestmark = pytest.mark.foundation

_MATERIALS = {0: get_mixture("B", "2g"), 1: get_mixture("B", "2g"), 2: get_mixture("A", "2g")}


def _solve(domain: Domain):
    params = mc.MCParams(n_neutrons=50, n_inactive=1, n_active=2, pitch=foreign.PITCH, seed=1, geometry=domain)
    return mc.solve_monte_carlo(_MATERIALS, params)


@pytest.mark.parametrize(
    "build",
    [foreign.plane_cell_of_mirrors, foreign.plane_cell_of_vacuum_tags, foreign.rz_cylinder_cell],
    ids=["four-mirrors", "four-vacuum-tags", "rz-cylinder"],
)
def test_the_walk_refuses_a_domain_that_is_not_the_periodic_cell(build) -> None:
    with pytest.raises(ValueError, match="MC samples a periodic square cell"):
        _solve(build())


def test_the_walk_refuses_a_box_that_is_not_a_square_at_the_origin() -> None:
    faces = {Face(a, s): TranslationDeck() for a in (0, 1) for s in (-1, 1)}
    for lower, upper in (((0.0, 0.0), (3.6, 2.0)), ((1.0, 1.0), (4.6, 4.6))):
        partition = RegionPartition((LevelCuts(Level.axis(0), (1.7,), Bounded(lower[0]), Bounded(upper[0])),), Box(lower, upper))
        domain = Domain.periodic_cell(partition, (0, 2))
        assert dict(domain.roles) == faces
        with pytest.raises(ValueError, match="MC samples a periodic square cell"):
            _solve(domain)


def test_the_periodic_cell_factory_is_the_plane_with_a_translation_on_each_face() -> None:
    cell = mc.default_slab_pin_cell()
    assert set(cell.roles) == {Face(a, s) for a in (0, 1) for s in (-1, 1)}
    assert all(isinstance(role, TranslationDeck) for role in cell.roles.values())
    assert cell.periodic_pitch() == 3.6
    assert cell.quotient == foreign.plane_cell_of_mirrors().quotient
    with pytest.raises(ValueError, match="plane"):
        Domain.periodic_cell(Domain.slab((0.0, 1.0), (0,), left=0, right=0).regions, (0,))


def test_the_walk_refuses_a_point_in_a_hole_by_name() -> None:
    """A partition with a hole inside the box: a flight that lands in the hole is a ``ValueError`` that says so, as ``Domain.material_at`` says it."""
    domain = foreign.plane_cell_with_a_hole()
    assert domain.periodic_pitch() == foreign.PITCH
    with pytest.raises(ValueError, match="no region"):
        _solve(domain)
    with pytest.raises(ValueError, match="no region"):
        domain.material_at_point((0.0, 0.0))


def test_the_solver_module_reads_no_coordinate_word_for_a_domain_and_builds_none_by_the_bare_constructor() -> None:
    """``orpheus/mc/solver.py`` calls neither ``orbit_space_of`` nor the bare ``Domain(...)``: the plane cell is ``Domain.periodic_cell``."""
    import ast
    import inspect

    called = {
        node.func.id for node in ast.walk(ast.parse(inspect.getsource(mc)))
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
    }
    assert "orbit_space_of" not in called and "Domain" not in called
    assert "periodic_cell" in inspect.getsource(mc), "control: the module does call the factory"


def test_a_concentric_pin_cell_refuses_radii_that_do_not_grow_from_zero() -> None:
    """The last radius is no cut, yet it is read as a radius: a non-positive or non-increasing list, the last entry included, is refused by name.
    Mutation: the check dropped (the last radius then goes unread and a decreasing list builds)."""
    for radii in ((0.5, 0.4, 1.0), (0.5, 1.0, 1.0), (-0.1, 0.5, 1.0), (0.5, 1.0, 0.9)):
        with pytest.raises(ValueError, match="strictly increasing"):
            mc.concentric_pin_cell(radii, (0, 1, 2), foreign.PITCH)
    assert mc.concentric_pin_cell((0.5, 1.0, 2.0), (0, 1, 2), foreign.PITCH).regions.count == 3


def test_the_cylinder_quotient_cannot_carry_a_translation_on_every_face() -> None:
    """The quotient clause of ``periodic_pitch`` is implied by its role clause: a translation does not normalise the Weyl group of the (r, z)
    orbit space, so no domain of it carries translations on all its faces and the cylinder is refused by its tags (the mutation that removes the
    quotient clause alone is an equivalent mutant, and this row is the proof). Mutation: the deck admission accepts a translation on a curved face."""
    from orpheus.geometry.deck import DeckError

    roles = {Face(0, 1): TranslationDeck(), Face(1, -1): TranslationDeck(), Face(1, 1): TranslationDeck()}
    rz = foreign.rz_cylinder_cell()
    with pytest.raises(DeckError, match="does not normalise the Weyl group"):
        Domain(rz.quotient, rz.regions, rz.materials, FrozenMapping(roles))
