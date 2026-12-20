r"""Builders of the three operators that take their ends as required keywords: each is built on the coordinate spaces its own data fixes.

A :class:`~orpheus.numerics.elementary_operators.PermutationOperator`, a
:class:`~orpheus.numerics.elementary_operators.TraceRestrictionOperator` and a
:class:`~orpheus.numerics.assembled_operator.SparseAssembledOperator` are stored-ends operators
(:class:`~orpheus.numerics.operator.StoredEndsOperator`): a test that is about the action of the
operator, and not about its ends, builds it through one of the three functions here, whose ends are the
coordinate spaces :math:`\mathbb R^{\text{shape}}` the data's own lengths determine. A test about the ends passes
its own spaces to the constructor.
"""

from __future__ import annotations

import numpy as np

from orpheus.numerics.assembled_operator import SparseAssembledOperator
from orpheus.numerics.elementary_operators import PermutationOperator, TraceRestrictionOperator
from orpheus.numerics.space import FunctionSpace, coordinate_space_of

__all__ = ["assembled_on", "permutation_on", "trace_restriction_on"]


def _along(axis: int, extent: int) -> FunctionSpace:
    """The coordinate space whose extent along ``axis`` is ``extent`` and whose other axes have length one."""
    if axis < 0:
        raise ValueError(f"_along: the axis must be non-negative, got {axis}")
    return coordinate_space_of((1,) * axis + (extent,))


def permutation_on(perm: np.ndarray, axis: int = 0) -> PermutationOperator:
    """The permutation ``perm`` along ``axis``, built on the coordinate space of its own length at both ends."""
    n = int(np.asarray(perm).size)
    space = _along(axis, n)
    return PermutationOperator(perm, axis, domain=space, codomain=space)


def trace_restriction_on(indices: np.ndarray, n_total: int, axis: int = 0) -> TraceRestrictionOperator:
    """The restriction of ``n_total`` rows onto ``indices`` along ``axis``, on the coordinate spaces of those two lengths."""
    kept = int(np.asarray(indices).size)
    return TraceRestrictionOperator(indices, n_total, axis, domain=_along(axis, int(n_total)), codomain=_along(axis, kept))


def assembled_on(matrix: object) -> SparseAssembledOperator:
    r"""The sparse carrier of ``matrix`` acting :math:`\mathbb R^{\text{cols}} \to \mathbb R^{\text{rows}}`."""
    from scipy import sparse

    rows, cols = sparse.csr_array(matrix).shape
    return SparseAssembledOperator(matrix, domain=coordinate_space_of((int(cols),)), codomain=coordinate_space_of((int(rows),)))
