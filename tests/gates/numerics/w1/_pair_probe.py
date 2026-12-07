r"""Spaces the N08 gates share (spec 7.9). Not a test module: every function RETURNS data and none asserts.

``python -O`` strips a bare ``assert`` of a helper, so the collected test files assert. The class under test is read by each gate file's own ``pair_class``, at call time, so that on a tree without ``orpheus.numerics.trial_test`` a gate row fails in its body
and the file collects (a gate file of a layered directory names no project module by string).

The 3-label pair of 7.9: ``A`` an angular axis of 4 ordinates with the form ``Diag(0.7, 1.3, 0.45, 2.1)``, ``E`` an energy axis of 3 groups with no form,
``X`` a spatial axis of 3 cells with the form ``Diag(1.1, 0.35, 2.7)``; each factor whole.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from orpheus.numerics.axis import Axis, BasisKind, Declared
from orpheus.numerics.direct_sum import DirectSumSpace
from orpheus.numerics.factor import Factor, FormlessVariance, Kind, Subquotient, Variance, VarianceChart
from orpheus.numerics.metric import DiagonalMetric, NoForm
from orpheus.numerics.space import TensorSpace

M, F = Kind.MEASURE, Kind.FUNCTION
D, I = VarianceChart.DENSITY, VarianceChart.INTEGRATED


def cell(space: Any, label: str) -> tuple[Kind, VarianceChart]:
    """The ``(kind, chart)`` of one slot, read from the space's factor."""
    factor = space.factor(label)
    return factor.kind, factor.chart


def diag_axis(label: str, weights: tuple[float, ...]) -> Axis:
    return Axis(label, (len(weights),), origin=Declared(BasisKind.NODAL, DiagonalMetric(np.asarray(weights, dtype=float))))


def energy_axis(groups: int) -> Axis:
    return Axis("energy", (groups,), origin=Declared(BasisKind.NODAL, NoForm()))


def whole(axis: Axis) -> Subquotient:
    return Subquotient.whole(int(np.prod(axis.shape)))


def tensor(kind: Kind, axes: tuple[Axis, ...], chart: VarianceChart = D) -> TensorSpace:
    """The tensor space of ``axes`` in ``kind``: each factor whole, energy formless, every other slot in ``chart``."""
    factors = []
    for axis in axes:
        if axis.label == "energy":
            factors.append(Factor(axis, FormlessVariance.MEASURE if kind is M else FormlessVariance.FUNCTION, whole(axis)))
        else:
            factors.append(Factor(axis, Variance(kind, chart), whole(axis)))
    return TensorSpace.of_axes(*factors)


ANGULAR = diag_axis("angular", (0.7, 1.3, 0.45, 2.1))
SPATIAL = diag_axis("spatial", (1.1, 0.35, 2.7))
ENERGY = energy_axis(3)
AXES3 = (ANGULAR, ENERGY, SPATIAL)


def trial3() -> TensorSpace:
    return tensor(M, AXES3)


def fn3() -> TensorSpace:
    return tensor(F, AXES3)


def two(space: Any) -> DirectSumSpace:
    """The sum of ``space`` with itself under the summand labels ``a`` and ``b``."""
    return DirectSumSpace.of_pairs((("a", space), ("b", space)))


def nested(space: Any) -> DirectSumSpace:
    """A sum as the one summand ``p`` of a sum: production builds this shape."""
    return DirectSumSpace.of_pairs((("p", two(space)),))
