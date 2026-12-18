"""A one-axis domain from a coordinate word and a tuple of roles, the spelling of the retired one-axis geometry constructor with a coordinate word and a tuple of roles.

For a test parametrised over coordinate words whose roles arrive as a tuple, inner face first (two on a slab or a hollow body, one on a
solid cylinder or sphere). A test with a literal coordinate word calls the :class:`~orpheus.geometry.domain.Domain` factory of that word.
"""

from __future__ import annotations

import itertools
from collections.abc import Iterable, Sequence
from typing import Any

from orpheus.geometry import CoordSystem, Domain


def interval_domain(coord: CoordSystem, breakpoints: Iterable[float], mat_ids: Iterable[int], face_roles: Sequence[Any]) -> Domain:
    """The domain of ``coord`` cut at ``breakpoints``, with ``face_roles`` (inner first) on its faces."""
    roles = tuple(face_roles)
    if coord is CoordSystem.CARTESIAN:
        if len(roles) != 2:
            raise ValueError(f"a slab has two boundary points (left, right); got {len(roles)} role(s)")
        return Domain.slab(breakpoints, mat_ids, left=roles[0], right=roles[1])
    factory = Domain.cylinder if coord is CoordSystem.CYLINDRICAL else Domain.sphere
    if len(roles) == 1:
        return factory(breakpoints, mat_ids, outer=roles[0])
    if len(roles) == 2:
        return factory(breakpoints, mat_ids, outer=roles[1], inner=roles[0])
    raise ValueError(f"a {coord.name.lower()} body has one or two boundary faces; got {len(roles)} role(s)")


def interval_domain_from_thicknesses(
    coord: CoordSystem, thicknesses: Iterable[float], mat_ids: Iterable[int], face_roles: Sequence[Any], r_0: float = 0.0,
) -> Domain:
    """:func:`interval_domain` of the breakpoints that the left fold of ``thicknesses`` from ``r_0`` gives."""
    breakpoints = tuple(itertools.accumulate(thicknesses, initial=r_0))
    return interval_domain(coord, breakpoints, mat_ids, face_roles)
