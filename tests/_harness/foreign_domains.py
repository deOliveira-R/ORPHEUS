"""Domains that are legal values and that a reader of one axis, or the Monte Carlo walk, does not read.

Each is built by the bare constructor of :class:`~orpheus.geometry.domain.Domain` from parts, because no factory spells them: a domain of
one axis cut by a radial level, a periodic plane cell whose faces carry a mirror, a vacuum tag, the (r, z) orbit space, and a plane cell
whose partition has a hole. The gates that show a door refuses them each build the domain here and name the door.
"""

from __future__ import annotations

from orpheus.geometry import CoordSystem, Domain
from orpheus.geometry.deck import MirrorDeck, TranslationDeck
from orpheus.geometry.domain import orbit_space_of
from orpheus.geometry.face import Face
from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition, Unbounded
from orpheus.values.content import FrozenMapping

PITCH = 3.6
_PLANE_FACES = tuple(Face(axis, sign) for axis in (0, 1) for sign in (-1, +1))


def one_axis_cut_by_a_radial_level() -> Domain:
    """A 1-D domain whose one factor is a radial level about x = 2 (the level :math:`|x - 2|`), not an axis."""
    partition = RegionPartition((LevelCuts(Level((0,), (2.0,)), (1.0,), Bounded(0.0), Unbounded()),), Box((0.0,), (4.0,)))
    return Domain(orbit_space_of(CoordSystem.CARTESIAN, 1), partition, (0, 1), FrozenMapping({Face(0, -1): 0, Face(0, +1): 0}))


def _plane_partition() -> RegionPartition:
    return RegionPartition((LevelCuts(Level.axis(0), (0.7, 2.9), Bounded(0.0), Bounded(PITCH)),), Box((0.0, 0.0), (PITCH, PITCH)))


def plane_cell_with(role_of_each_face) -> Domain:
    """The square cell :math:`[0, p]^2` of the Cartesian plane with ``role_of_each_face()`` on each of its four faces."""
    return Domain(orbit_space_of(CoordSystem.CARTESIAN, 2), _plane_partition(), (0, 2, 0), FrozenMapping({f: role_of_each_face() for f in _PLANE_FACES}))


def plane_cell_of_mirrors() -> Domain:
    return plane_cell_with(MirrorDeck)


def plane_cell_of_vacuum_tags() -> Domain:
    return plane_cell_with(lambda: 0)


def rz_cylinder_cell() -> Domain:
    """The (r, z) orbit space of the cylinder on the box :math:`[0, p]^2`: three faces (the axis is a wall of the chamber)."""
    return Domain(
        orbit_space_of(CoordSystem.CYLINDRICAL, 2), _plane_partition(), (0, 2, 0),
        FrozenMapping({Face(0, 1): 0, Face(1, -1): 0, Face(1, 1): 0}),
    )


def plane_cell_cut_along_two_axes() -> Domain:
    """A plane cell cut at x = 1.7 and at y = 1.2: two axis factors, so no one axis factor."""
    cuts = (LevelCuts(Level.axis(0), (1.7,), Bounded(0.0), Bounded(PITCH)), LevelCuts(Level.axis(1), (1.2,), Bounded(0.0), Bounded(PITCH)))
    return Domain.periodic_cell(RegionPartition(cuts, Box((0.0, 0.0), (PITCH, PITCH))), (0, 1, 2, 0))


def plane_cell_cut_along_one_axis() -> Domain:
    """A plane cell cut at x = 0.7 and x = 2.9 only (the shape of every slab pin cell): one axis factor in a box of dimension 2."""
    return Domain.periodic_cell(_plane_partition(), (0, 2, 0))


def plane_cell_with_a_hole() -> Domain:
    """A periodic plane cell whose one radial factor is bounded at 1.5 about the centre: a corner of the box lies in no region."""
    c = PITCH / 2.0
    partition = RegionPartition((LevelCuts(Level.radial((0, 1), (c, c)), (0.9,), Bounded(0.0), Bounded(1.5)),), Box((0.0, 0.0), (PITCH, PITCH)))
    return Domain(
        orbit_space_of(CoordSystem.CARTESIAN, 2), partition, (2, 0), FrozenMapping({f: TranslationDeck() for f in _PLANE_FACES}),
    )
