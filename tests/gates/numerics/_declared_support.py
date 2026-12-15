"""Constructors the name-built fixtures of the numerics gates share (N04, spec 6.5 "Tests, the file set"): not a test module.

A fixture whose form holds a zero weight, or a dense form with a declared kernel, is a space over a singular form, which a ``Factor`` admits
only on the quotient by the form's kernel: the whole index set ``S``, modulo ``K`` the form's own kernel (the zero indices of a diagonal form,
the declared kernel of a dense one). ``declared_mod_kernel`` is that one spelling, so each such fixture names its subquotient in its call.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from orpheus.numerics.axis import Axis, BasisKind
from orpheus.numerics.factor import Factor, Kind, Subquotient, Variance
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.metric import DenseMetric, DiagonalMetric, DualMetric, NoForm
from orpheus.numerics.space import TensorSpace
from orpheus.numerics.declaration import Coord


def declared_mod_kernel(name: str, shape: tuple[int, ...], variance: Any, *, form: Any) -> TensorSpace:
    """``TensorSpace.declared(name, shape, variance, form=form)`` on the subquotient ``Coord(n, all) / form.kernel``."""
    axis = Axis.on_finite_set(name, tuple(int(d) for d in shape), form)
    n = int(np.prod(axis.shape))
    return TensorSpace.of_axes(Factor(axis, variance, Subquotient(Coord(n, tuple(range(n))), form.kernel)))


def factor_mod_kernel(axis: Axis, variance: Any = None) -> Factor:
    """The factor of ``axis`` on the subquotient ``Coord(n, all) / axis.form.kernel`` (``(MEASURE, DENSITY)`` unless ``variance`` is given)."""
    n = int(np.prod(axis.shape))
    v = Variance(Kind.MEASURE, VarianceChart.DENSITY) if variance is None else variance
    return Factor(axis, v, Subquotient(Coord(n, tuple(range(n))), axis.form.kernel))


def whole_on_mod_kernel(axis: Axis, kind: Kind, chart: VarianceChart) -> Factor:
    """``Factor.whole_on(axis, kind, chart)`` on the quotient by the axis form's kernel where the axis has one (a form with a zero weight)."""
    if isinstance(axis.form, NoForm):
        return Factor.whole_on(axis, kind, chart)
    n = int(np.prod(axis.shape))
    return Factor(axis, Variance(kind, chart), Subquotient(Coord(n, tuple(range(n))), axis.form.kernel))


def leading_aligned(weights: Any, shape: tuple[int, ...]) -> DiagonalMetric:
    """The diagonal form of ``weights`` read leading-aligned over ``shape``: a proper prefix of the shape (or any broadcastable array) broadcast to the whole shape.

    The weights of the retired ``inner_product_weights=`` slot were broadcast against the leading axes of an element; a factor's form lives over exactly
    the axis shape, so the broadcast is stated here."""
    w = np.asarray(weights, dtype=float)
    return DiagonalMetric(np.broadcast_to(w.reshape(w.shape + (1,) * (len(shape) - w.ndim)), tuple(int(d) for d in shape)))


def head_end_violations(head: TensorSpace, *, diagonal: bool) -> list[str]:
    """The ways the two ends of a single-factor head are off the one end pair (N10a, #756); empty when it holds. Returns, never asserts (``python -O``).

    On the diagonal verdict the DENSITY end is a ``DiagonalMetric`` and the INTEGRATED end a ``DualMetric`` of a ``DiagonalMetric``; on the dense verdict both ends are
    a ``DenseMetric``. The ends are read as ``{factor.chart: factor.form, factor.riesz().chart: factor.riesz().form}``, so a head of either chart is read alike.
    """
    factor = head.factors[0]
    ends = {factor.chart: factor.form, factor.riesz().chart: factor.riesz().form}
    density, integrated = ends[VarianceChart.DENSITY], ends[VarianceChart.INTEGRATED]
    out: list[str] = []
    if diagonal:
        if not isinstance(density, DiagonalMetric):
            out.append(f"the density end is {type(density).__name__}, expected DiagonalMetric")
        if not (isinstance(integrated, DualMetric) and isinstance(integrated.primal, DiagonalMetric)):
            out.append(f"the integrated end is {type(integrated).__name__}, expected a DualMetric of a DiagonalMetric")
    else:
        for name, end in (("density", density), ("integrated", integrated)):
            if not isinstance(end, DenseMetric):
                out.append(f"the {name} end is {type(end).__name__}, expected DenseMetric")
    return out


def _layout_of_shape(label: str, shape: tuple[int, ...], unit: Any) -> Any:
    """The coefficient layout whose shape IS ``shape``: a flat ``ModeLayout`` of the declared unit on a rank-1 shape, the harmonic ``(l, m)`` table on the rank-2 shape ``(L + 1, 2 L + 1)``.

    A layout is compared with the axis by SHAPE (the production mints the axis shape from ``layout.shape``), so a fixture states a layout of its shape; it raises on a shape no layout here has."""
    from orpheus.numerics.coefficient_layout import HarmonicLayout, ModeLayout

    if len(shape) == 1:
        return ModeLayout(unit.reshape(-1), label)
    if len(shape) == 2 and shape[1] == 2 * shape[0] - 1:
        return HarmonicLayout(shape[0] - 1)
    raise ValueError(f"declared_axis: no coefficient layout of shape {shape} (a rank-1 flat layout or the harmonic (l, m) table)")


def declared_axis(label: str, shape: tuple[int, ...], kind: Any, form: Any = None) -> Axis:
    """The axis of an index set no generating object minted, by its kind and its form alone: points on the finite support the label names (``BasisKind.NODAL``), or a coefficient head (``Modal(unit)``) on the layout and the support a head always has: a ``ModeLayout`` that declares the unit (flat, over the ``prod(shape)`` coefficients) and the finite support the label names.

    ``form=None`` is the counting form over ``shape``. The spelling the retired ``Axis(label, shape, origin=Declared(kind, form))`` answered."""
    from orpheus.numerics.axis import Coefficients, Modal, VarianceChart
    from orpheus.numerics.coefficient_layout import ModeLayout
    from orpheus.numerics.index_set import IndexSet
    from orpheus.numerics.measure import FormedIndexSet

    shape = tuple(int(n) for n in shape)
    if isinstance(kind, Modal):
        layout = _layout_of_shape(label, shape, np.asarray(kind.unit, dtype=float))
        head = Coefficients(layout, kind, IndexSet(label, int(np.prod(shape, dtype=np.int64))), VarianceChart.DENSITY)
        return Axis(label, shape, formed=FormedIndexSet.of(head, DiagonalMetric.counting(shape) if form is None else form))
    if kind is not BasisKind.NODAL:
        raise TypeError(f"declared_axis: the kind must be BasisKind.NODAL or Modal(unit), got {kind!r}")
    return Axis.on_finite_set(label, shape, form)
