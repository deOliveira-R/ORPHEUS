r"""Space builders and the doors a space is read through: the moment head and the radial characteristic sums.

The base :class:`~orpheus.numerics.space.FunctionSpace` lives in ``numerics/space.py`` and its subclasses are the allow-list
:data:`~orpheus.numerics.space.FUNCTION_SPACE_ARMS`: :class:`~orpheus.numerics.space.TensorSpace`, :class:`~orpheus.numerics.direct_sum.DirectSumSpace`
and the dual leaf :class:`~orpheus.numerics.space.DualSpace`. This sub-package defines no subclass of it; its modules are functions that mint
or read spaces of those arms:

* :mod:`~orpheus.numerics.spaces.moment_head` — the one door a moment head is read through, :func:`~orpheus.numerics.spaces.moment_head.moment_head_axis`
  (its layout is a value the basis carries; the head space is the generic :meth:`~orpheus.numerics.space.TensorSpace.of_basis` space).
* :mod:`~orpheus.numerics.spaces.radial_characteristic_space` — :func:`~orpheus.numerics.spaces.radial_characteristic_space.radial_interior_space`
  and :func:`~orpheus.numerics.spaces.radial_characteristic_space.radial_boundary_space`, the two direct sums of tensor spaces, one summand per leg
  labelled by :func:`~orpheus.numerics.spaces.radial_characteristic_space.leg_label`, that carry the psi-half state of the radial characteristic method.

The trace spaces are in :mod:`orpheus.numerics.trace`, whose tier marker :data:`~orpheus.numerics.trace.TraceRole` this package re-exports. The full field is no class of this package: it is the
:class:`~orpheus.numerics.direct_sum.DirectSumSpace` of a ``bulk`` and a ``trace`` summand, the carrier of the full streaming operator and of every bulk
:math:`\oplus` boundary composite.

References
----------

* Grand Report v3 §5.3 — Space hierarchy.
* :mod:`orpheus.numerics.space` — the :class:`~orpheus.numerics.space.FunctionSpace` base.
"""

from __future__ import annotations

from orpheus.numerics.spaces.moment_head import head_layout, moment_head_axis
from orpheus.numerics.trace import TraceRole

__all__ = [
    "TraceRole",
    "head_layout",
    "moment_head_axis",
]
