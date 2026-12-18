"""The site of a hand face: what a domain answers for one of its faces, built from a coordinate word and a dimension.

A gate that poses a realizer on a face it did not mesh names the face, the coordinate system and the dimension; the site
holds the orbit space those pose (:func:`~orpheus.geometry.domain.orbit_space_of`) and a box. The box is
``[1/2, 1]`` on every axis, so that no face of it lies on a wall of the orbit space: the inner face of a radial axis is
then the inner surface of a hollow body, which is what a gate naming ``Face(0, -1)`` on a curvilinear system means.
"""

from __future__ import annotations

from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.domain import orbit_space_of
from orpheus.geometry.face import Face
from orpheus.geometry.region_partition import Box
from orpheus.transport.boundary_conditions import FaceSite


def hand_box(dimension: int) -> Box:
    """The box ``[1/2, 1]^dimension``: off every wall of every orbit space."""
    return Box((0.5,) * dimension, (1.0,) * dimension)


def hand_face_site(face: Face, coord: CoordSystem, dimension: int) -> FaceSite:
    """The site of ``face`` on the box :func:`hand_box` of the orbit space ``coord`` poses in ``dimension`` dimensions."""
    return FaceSite(face, orbit_space_of(coord, dimension), hand_box(dimension))
