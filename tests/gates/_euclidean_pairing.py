"""The pairing of a space with a formless slot, read in its Euclidean completion: the one spelling the gates share (at the root of the gate tree, so that a numerics helper and the SN gates read the same one)."""

from __future__ import annotations

from typing import Any

import numpy as np

from orpheus.numerics.space import is_composite_element


def _coordinates(space: Any, x: Any) -> Any:
    """The coordinates of ``x``: a composite element is read through its flat chart (a composite of the primal is admitted at the dual by arity and label), anything else through the space's door."""
    return np.asarray(x.to_flat()) if is_composite_element(x) else space.coordinates_of(x)


def pair(space: Any, a: Any, b: Any) -> float:
    """``<a, b>`` in ``space.euclidean()`` (the formless slots counting), of the coordinates of ``a`` and ``b``: the element map from a space to its completion is the identity on coordinates."""
    return space.euclidean().inner_product(_coordinates(space, a), _coordinates(space, b))
