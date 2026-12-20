r"""Builders of the three operators that take their ends as required keywords: each is built on the coordinate spaces its own data fixes.

A :class:`~orpheus.numerics.elementary_operators.PermutationOperator`, a
:class:`~orpheus.numerics.elementary_operators.TraceRestrictionOperator` and a
:class:`~orpheus.numerics.assembled_operator.SparseAssembledOperator` are stored-ends operators
(:class:`~orpheus.numerics.operator.StoredEndsOperator`): a test that is about the action of the
operator, and not about its ends, builds it through one of the three functions here, whose ends are the
coordinate spaces :math:`\mathbb R^{\text{shape}}` of the operand's shape (the one-axis space of the data's length for axis 0, the
shape the test acts on for any other axis). A test about the ends passes its own spaces to the constructor.
"""

from __future__ import annotations

import numpy as np

from orpheus.numerics.assembled_operator import SparseAssembledOperator
from orpheus.numerics.elementary_operators import DiagonalOperator, PermutationOperator, TraceRestrictionOperator
from orpheus.numerics.operator import ZeroOperator
from orpheus.numerics.space import FunctionSpace, coordinate_space_of

__all__ = ["assembled_on", "field_on", "permutation_on", "placed_zero_on", "trace_restriction_on"]


def _domain_shape(owner: str, shape: tuple[int, ...] | None, axis: int, extent: int) -> tuple[int, ...]:
    """The shape of the space an operator acts on: ``shape`` when given, else the one-axis ``(extent,)``, which only axis 0 can mean."""
    if axis < 0:
        raise ValueError(f"{owner}: the axis must be non-negative, got {axis}")
    if shape is None:
        if axis != 0:
            raise ValueError(f"{owner}: along axis {axis} the shape of the space acted on is required; a one-axis space cannot be gathered along it")
        shape = (extent,)
    shape = tuple(int(d) for d in shape)
    if axis >= len(shape) or shape[axis] != extent:
        raise ValueError(f"{owner}: the shape {shape} has no extent {extent} along axis {axis}")
    return shape


def permutation_on(perm: np.ndarray, axis: int = 0, *, shape: tuple[int, ...] | None = None) -> PermutationOperator:
    """The permutation ``perm`` along ``axis`` of the coordinate space of ``shape`` (default ``(len(perm),)``, valid for axis 0), at both ends."""
    n = int(np.asarray(perm).size)
    space = coordinate_space_of(_domain_shape("permutation_on", shape, axis, n))
    return PermutationOperator(perm, axis, domain=space, codomain=space)


def trace_restriction_on(indices: np.ndarray, n_total: int, axis: int = 0, *, shape: tuple[int, ...] | None = None) -> TraceRestrictionOperator:
    """The restriction of ``n_total`` rows onto ``indices`` along ``axis``: from the coordinate space of ``shape`` onto the same with the kept rows."""
    kept = int(np.asarray(indices).size)
    full = _domain_shape("trace_restriction_on", shape, axis, int(n_total))
    onto = full[:axis] + (kept,) + full[axis + 1:]
    return TraceRestrictionOperator(indices, n_total, axis, domain=coordinate_space_of(full), codomain=coordinate_space_of(onto))


def assembled_on(matrix: object) -> SparseAssembledOperator:
    r"""The sparse carrier of ``matrix`` acting :math:`\mathbb R^{\text{cols}} \to \mathbb R^{\text{rows}}`."""
    from scipy import sparse

    rows, cols = sparse.csr_array(matrix).shape
    return SparseAssembledOperator(matrix, domain=coordinate_space_of((int(cols),)), codomain=coordinate_space_of((int(rows),)))


def field_on(coefficient: np.ndarray, space: "FunctionSpace", *, spans: tuple[int, ...] = (0,)) -> DiagonalOperator:
    """The field ``coefficient`` placed on ``space`` (a one-axis space unless ``spans`` says where the coefficient lies): it reports ``space`` as both ends."""
    return DiagonalOperator(coefficient, shape=tuple(space.shape), spans=spans, space=space)


def placed_zero_on(domain: "FunctionSpace", codomain: "FunctionSpace") -> ZeroOperator:
    """The zero :math:`0_{V,W}` between two spaces, a canonical map placed by its caller."""
    return ZeroOperator.between(domain, codomain)
