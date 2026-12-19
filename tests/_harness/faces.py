"""The two faces of a domain of one axis, and the sides a test lists from the outside inward, keyed by their face.

A test parametrised over the coordinate words lists the roles of a body's faces as a short tuple (the two ends of a slab or a hollow body, the one outer face of a
solid cylinder or sphere). :func:`by_face` keys that tuple by :class:`~orpheus.geometry.face.Face`, so that a domain is built through the one factory,
:meth:`~orpheus.geometry.domain.Domain.interval`, with the roles it stores. It reads no domain: the tuple is the caller's own list, its last entry is the
upper end of the axis (the outer face of a radial body), and a tuple of one is a body with that face alone.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

from orpheus.geometry import Domain
from orpheus.geometry.face import Face

LOW = Face(0, -1)
HIGH = Face(0, +1)


def by_face(sides: Sequence[Any]) -> dict[Face, Any]:
    """``sides`` keyed by face: ``(low, high)`` for two, ``(high,)`` for one."""
    sides = tuple(sides)
    if len(sides) not in (1, 2):
        raise ValueError(f"a body of one axis has one or two faces, got {len(sides)} side(s)")
    return dict(zip((LOW, HIGH)[-len(sides):], sides, strict=True))


def roles_in_face_order(domain: Domain) -> tuple[Any, ...]:
    """The roles of ``domain`` read through its faces (the lower end first), never through the order its mapping happens to hold."""
    return tuple(domain.roles[face] for face in domain.faces)
