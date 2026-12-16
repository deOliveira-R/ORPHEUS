r"""The factor: one slot of a tensor product, typed by its axis, its variance and the subquotient it spans.

A :class:`Factor` is an :class:`~orpheus.numerics.axis.Axis` (an index set with its form: the one stored object) together with a
**variance** (how the slot transforms: a function or a measure, a density or an integrated chart) and a
**subquotient** :math:`S/K` (the subspace of the axis's flattened coordinates :math:`\mathbb{R}^n` the slot ranges over, modulo the
kernel :math:`K` it is quotiented by). Every construction states its variance and its subquotient; there is no default.

The two variance types
======================

A factor on a **formed** axis (an axis whose form is a :class:`~orpheus.numerics.metric.DiagonalMetric` or a
:class:`~orpheus.numerics.metric.DenseMetric`) carries a :class:`Variance`, the Klein four-group torsor of ``(kind, chart)``
with its two involutions: :meth:`Variance.dual` flips both coordinates and :meth:`Variance.riesz` flips the chart, the change
of chart a form induces. A factor on a **formless** axis (the form is :class:`~orpheus.numerics.metric.NoForm`) carries a
:class:`FormlessVariance`, two values, ``FUNCTION`` (a density) and ``MEASURE`` (integrated), with ``dual`` only: a chart
change needs a form to pass through, so a formless axis has no ``riesz``, and a function that is integrated on a formless axis is
not a value of either type. :attr:`Factor.kind` and :attr:`Factor.chart` read the slot's :class:`Kind` and
:class:`VarianceChart` off the variance of either type.

The form a subquotient induces
==============================

On the density end the form of :math:`S/K` is the Schur complement of the axis form on the quotient, a STATIONARY value and not a
minimum: the quadratic form made stationary over each coset of :math:`K`. A form that is indefinite on :math:`K` has no minimum, and
the Schur complement is still defined; on a diagonal form it is the weights on :math:`S \setminus K`, whatever their signs, and zero
elsewhere.
The form is computed once, at construction, so a constructed factor always has its form. On the integrated end it is the inverse face of its density partner: the density form with its ``side`` flipped
on a dense form (:meth:`~orpheus.numerics.metric.DenseMetric.flipped`, one stated matrix and no second inversion), the dual
metric of the density form on a diagonal form.

Constructibility
================

The factor requires an INVERTIBLE induced form on :math:`S/K`, and positivity is asked by the verbs that need it
(:meth:`~orpheus.numerics.space.FunctionSpace.norm` refuses a form that reads a negative direction, and so do 2 more of the 5 verbs that
need positivity; the metric module names the five). It refuses, at
construction, a slot on a singular form that is not quotiented by the form's kernel: a density factor needs
:math:`S \cap \ker G \subseteq K`, an integrated factor needs its density partner (its ``riesz`` image) to satisfy it. On a diagonal
form the kernel is the exact zero set of the weights, so the condition decides invertibility exactly and a negative weight at any
index is admitted. On a dense form the kernel is the declared kernel, the form is positive semi-definite where the formal path built
it, and on such a form the same condition implies an invertible induced form, so no further test is made.

:attr:`Factor.signature` is the signature :math:`(n_+, 0, n_-)` of the induced form ON :math:`S/K` (the middle zero is the invariant that the
induced form is invertible, and :math:`n_+ + n_- = \dim S/K`; exact, from the signs of the weights on :math:`S \setminus K`, on a diagonal form;
the declared :math:`(\dim, 0, 0)` on a dense form), a triple of the type the metric arms return (whose own signature is on the stored index
set, the kernel in :math:`n_0`). :attr:`Factor.positive` is the induced form's
:attr:`~orpheus.numerics.metric.HilbertMetric.positive`, the predicate the refusing verbs ask (``norm`` and the weighted
orthonormalisation of the form itself; the frame's door of its measure's weights, before it reads the Gram's own signs). A formless factor has
neither. The Krein arm of the form, which would give a signed space a norm, is not built (issue #706).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from enum import Enum, unique

from typing import TypeAlias, cast, get_args

import numpy as np
from numpy.typing import NDArray

from orpheus.values.content import ContentIdentity

from .axis import Axis, VarianceChart
from .declaration import Ann, Coord, Declaration, Spanned, contains, intersect
from .metric import DenseMetric, DiagonalMetric, DualMetric, Entry, HilbertMetric, MetricSide, NoForm

__all__ = ["Factor", "FormlessVariance", "Kind", "Subquotient", "Variance", "VarianceArms"]


@unique
class Kind(Enum):  # concept: dual | role: component | kind: set
    r"""Whether a slot holds the values of a function or the weights of a measure."""

    FUNCTION = "function"
    MEASURE = "measure"

    def flip(self) -> "Kind":
        r"""The other kind."""
        return Kind.MEASURE if self is Kind.FUNCTION else Kind.FUNCTION


@unique
class FormlessVariance(Enum):  # concept: dual | role: arm | kind: set
    r"""The variance of a factor on a formless axis: one bit.

    A function is a density and a measure is integrated; the chart is implied by the kind, so there is no chart change and no
    ``riesz``.
    """

    FUNCTION = "function"
    MEASURE = "measure"

    def dual(self) -> "FormlessVariance":
        r"""The other value."""
        return FormlessVariance.MEASURE if self is FormlessVariance.FUNCTION else FormlessVariance.FUNCTION

    def functions(self) -> "FormlessVariance":
        r"""The nodal-function element of the orbit ``{slot, dual}``: :attr:`FUNCTION`."""
        return FormlessVariance.FUNCTION

    @property
    def kind(self) -> Kind:
        r"""The slot's :class:`Kind`."""
        return Kind.FUNCTION if self is FormlessVariance.FUNCTION else Kind.MEASURE

    @property
    def chart(self) -> VarianceChart:
        r"""The slot's :class:`VarianceChart`, implied by the kind."""
        return VarianceChart.DENSITY if self is FormlessVariance.FUNCTION else VarianceChart.INTEGRATED


@dataclass(frozen=True)
class Variance:  # concept: dual | role: arm | kind: set
    r"""The variance of a factor on a formed axis: the pair ``(kind, chart)``, all four values legal (the Klein four-group torsor)."""

    kind: Kind
    chart: VarianceChart

    def __post_init__(self) -> None:
        if not isinstance(self.kind, Kind):
            raise TypeError(f"Variance kind must be a Kind, got {type(self.kind).__name__}")
        if not isinstance(self.chart, VarianceChart):
            raise TypeError(f"Variance chart must be a VarianceChart, got {type(self.chart).__name__}")

    def dual(self) -> "Variance":
        r"""Both coordinates flipped: the variance of the dual slot."""
        return Variance(self.kind.flip(), self.chart.flip())

    def riesz(self) -> "Variance":
        r"""The chart flipped, the kind kept: the change of chart a form induces."""
        return Variance(self.kind, self.chart.flip())

    def functions(self) -> "Variance":
        r"""The nodal-function element of the Klein orbit: ``(FUNCTION, DENSITY)``."""
        return Variance(Kind.FUNCTION, VarianceChart.DENSITY)


#: The closed sum of the variances a factor carries: the pair ``(kind, chart)`` stated, or the formless variance a bare axis implies.
VarianceArms: TypeAlias = Variance | FormlessVariance


@dataclass(frozen=True, eq=False)
class Subquotient(ContentIdentity):  # concept: subspace | role: head | kind: space
    r"""The subspace ``S`` of :math:`\mathbb{R}^n` a slot ranges over, modulo the kernel ``K`` it is quotiented by, with
    :math:`K \subseteq S` decided.

    ``(in ∪ tang)/tang`` and ``Sub(in)`` are isomorphic and distinct (their duals differ) and compare unequal.
    """

    S: Declaration
    K: Declaration

    def __post_init__(self) -> None:
        for name, d in (("S", self.S), ("K", self.K)):
            if not isinstance(d, (Coord, Spanned, Ann)):
                raise TypeError(f"Subquotient {name} must be a Declaration (Coord, Spanned or Ann), got {type(d).__name__}")
        if self.S.n != self.K.n:
            raise ValueError(f"subquotient: S is declared on R^{self.S.n} and K on R^{self.K.n}")
        if not contains(self.S, self.K):  # an undecided inclusion raises "subspace inclusion is undecided"
            raise ValueError(f"subquotient kernel is not declared inside its subspace: K = {self.K!r}, S = {self.S!r}")

    @classmethod
    def whole(cls, n: int) -> "Subquotient":
        r"""The whole space modulo nothing."""
        return cls(Coord(n, tuple(range(n))), Coord(n, ()))

    @property
    def n(self) -> int:
        r"""The dimension of the ambient space."""
        return self.S.n

    @property
    def live(self) -> tuple[int, ...] | None:
        r"""The live set ``S`` minus ``K`` as sorted coordinate indices when both are ``Coord``, else ``None`` (a declared
        subspace has no enumerable coordinates).

        The meet ``S`` with the annihilator of ``K``, spelled in coordinates: the one place the set difference is written, until a
        non-``Coord`` arm of the declaration algebra enumerates its own.
        """
        if isinstance(self.S, Coord) and isinstance(self.K, Coord):
            return tuple(sorted(set(self.S.indices) - set(self.K.indices)))
        return None

    @property
    def is_whole(self) -> bool:
        r"""True for the whole space modulo nothing."""
        return self == Subquotient.whole(self.n)

    @property
    def dim(self) -> int:
        r"""``dim S - dim K``."""
        return self.S.dim - self.K.dim

    def dual(self) -> "Subquotient":
        r"""The subquotient of the dual: ``(Ann K) / (Ann S)``."""
        return Subquotient(self.K.ann(), self.S.ann())


def _flat_weights(form: DiagonalMetric) -> np.ndarray:
    r"""The weights of a diagonal form on the flattened index set (row-major)."""
    return np.asarray(form.weights).ravel()


@dataclass(frozen=True, eq=False)
class Factor(ContentIdentity):  # concept: factor | role: head | kind: space
    r"""One slot of a tensor product: an axis, the variance the slot is read in and the subquotient it spans.

    Refused at construction: a subquotient on another number of coordinates than the axis (``ValueError``); a variance of the
    wrong type for the axis's form (``TypeError``); a slot on a singular form that is not quotiented by its kernel (a negative weight of a diagonal form is
    admitted: the form is required invertible, not positive); the
    zero-dimensional state on a dense form; a state whose induced form the table of :meth:`_density_form` does not build (a ``Spanned``
    kernel not the form's own, an annihilator that is not the form's). The induced form is built once, here, so no read of a constructed
    factor refuses.
    """

    axis: Axis
    variance: VarianceArms
    sk: Subquotient
    #: The density form of the density partner, computed once at construction (``None`` on a formless axis): a constructed factor has
    #: its form, so construction refuses exactly the states the build cannot make.
    _induced: DiagonalMetric | DenseMetric | None = field(init=False, compare=False, repr=False)

    def __post_init__(self) -> None:
        if not isinstance(self.axis, Axis):
            raise TypeError(f"Factor axis must be an Axis, got {type(self.axis).__name__}")
        if not isinstance(self.variance, VarianceArms):
            arms = " or a ".join(a.__name__ for a in get_args(VarianceArms))
            raise TypeError(f"Factor variance must be a {arms}, got {type(self.variance).__name__}")
        if not isinstance(self.sk, Subquotient):
            raise TypeError(f"Factor sk must be a Subquotient, got {type(self.sk).__name__}")
        n = int(np.prod(self.axis.shape)) if self.axis.shape else 1
        if self.sk.n != n:
            raise ValueError(f"factor: the subquotient lives in R^{self.sk.n}, the axis {self.axis.label!r} has {n} coordinates")
        formless = isinstance(self.axis.form, NoForm)
        # ELEGANCE-DEBT[guard] #757 the variance type must agree with the axis's form at run time; retires when the factor splits
        # by the axis's form into a formless and a formed class, so that the disagreement is unspellable.
        if isinstance(self.variance, FormlessVariance) != formless:
            raise TypeError(
                f"factor: axis {self.axis.label!r} is {'formless' if formless else 'formed'}, so its factor takes a "
                f"{'FormlessVariance' if formless else 'Variance'}, got {type(self.variance).__name__}"
            )
        if formless:
            object.__setattr__(self, "_induced", None)
            return
        self._require_constructible()
        if isinstance(self.axis.form, DenseMetric) and self.sk.dim == 0:
            # SCOPE-BOUNDARY[guard]
            # machinery: a zero-form arm of Form, which a DenseMetric of dimension zero would need
            # ruling: ON03-2 (scratch/ontology/w1/open/N03/rulings.md), the orchestrator, 2026-11-24
            # revisit: W8a
            raise ValueError("the induced dense form is the zero form, which DenseMetric does not spell")
        axis_form = self.axis.form
        assert not isinstance(axis_form, NoForm)  # narrowing only: the formless case returned above
        object.__setattr__(self, "_induced", self._density_form(self._density_partner(), axis_form))

    def _density_partner(self) -> Subquotient:
        r"""The subquotient of the density chart this slot's form is induced from: this one on the density end, its dual on the
        integrated end (the ``riesz`` image)."""
        return self.sk if self.variance.chart is VarianceChart.DENSITY else self.sk.dual()

    def _require_constructible(self) -> None:
        r"""Refuse a slot the form cannot induce an invertible form on: the kernel quotient.

        The density partner's ``S`` meets the form's kernel inside its ``K``. On a diagonal form the kernel is the exact zero set of the
        weights, so this is exactly the statement that every weight on ``S`` minus ``K`` is nonzero, whatever its sign.
        """
        sk, form = self._density_partner(), self.axis.form
        assert not isinstance(form, NoForm)  # narrowing only: the formless case returned before
        kernel = form.kernel
        meet = intersect(sk.S, kernel)  # an undecided meet raises "subspace intersection is undecided"
        if not contains(sk.K, meet):
            raise ValueError(f"factor: a slot on a singular form needs the quotient by its kernel (quotient by {kernel!r})")

    @property
    def form(self) -> Entry:
        r"""The form of the slot: :class:`NoForm` on a formless axis; else the form of the slot's own chart (:meth:`_form_in`)."""
        if self._induced is None:
            return self.axis.form  # a NoForm
        return self._form_in(self.chart)

    def _form_in(self, chart: VarianceChart) -> DiagonalMetric | DenseMetric | DualMetric:
        r"""The form of the density partner read in ``chart``: the density form where ``chart`` is DENSITY, and on the integrated end its inverse face (the
        dense form with its ``side`` flipped, the dual metric of a diagonal form). It maps the coordinates of an element in ``chart`` to those in the other chart.

        The factor holds the density form (``_induced``) whatever its own chart is, so both faces are read here, never rebuilt through a partner factor.
        """
        return self._face_of(self._formed("form"), chart)

    def _face_of(self, density: DiagonalMetric | DenseMetric, chart: VarianceChart) -> DiagonalMetric | DenseMetric | DualMetric:
        r"""The face in ``chart`` of the density form ``density`` of this factor's axis (the induced form for a slot, the axis's own form for the whole axis)."""
        if chart is VarianceChart.DENSITY:
            return density
        if isinstance(density, DenseMetric):
            # ELEGANCE-DEBT[guard] #780 the dense arm returns ``flipped()`` where the diagonal arm reads ``density.dual()``; retires when the dual of a
            # ``DenseMetric`` is seeded to its flipped face, so that both arms read ``density.dual()``.
            return density.flipped()
        return cast(DualMetric, density.dual())  # a diagonal form's dual is its dual metric

    def _density_form(self, sk: Subquotient, axis_form: DiagonalMetric | DenseMetric) -> DiagonalMetric | DenseMetric:
        r"""The Schur complement of ``axis_form`` on ``sk`` (a stationary value, not a minimum), stored on the axis's full index set."""
        if sk.is_whole:
            return axis_form
        if isinstance(axis_form, DenseMetric) and isinstance(sk.S, Coord) and sk.S.dim == sk.S.n and isinstance(sk.K, Spanned):
            if sk.K != axis_form.kernel:  # the whole space modulo a declared subspace is the form's own only modulo ITS kernel
                raise ValueError("subquotient kernel is not the form's declared kernel")
            return axis_form
        if isinstance(axis_form, DiagonalMetric) and isinstance(sk.S, Coord) and isinstance(sk.K, Coord):
            keep = np.zeros(sk.n, dtype=bool)
            keep[list(sk.live or ())] = True
            return DiagonalMetric(np.where(keep, _flat_weights(axis_form), 0.0).reshape(self.axis.shape))
        if isinstance(axis_form, DenseMetric) and isinstance(sk.S, Coord) and isinstance(sk.K, Coord):
            # the Schur complement of a positive semi-definite form is positive semi-definite, and no sign is read here
            # (the boundary of the dense arm is tagged at :attr:`Factor.signature`)
            live = list(sk.live or ())
            # the form is exactly zero on its own Coord kernel and couples to nothing there: eliminate only the rest of K
            own_kernel = set(axis_form.kernel.indices) if isinstance(axis_form.kernel, Coord) else set()
            quotiented = [i for i in sk.K.indices if i not in own_kernel]
            gram = np.asarray(axis_form.matrix)
            out = np.zeros_like(gram)
            if live:
                block = gram[np.ix_(live, live)]
                if quotiented:
                    coupling = gram[np.ix_(live, quotiented)]
                    block = block - coupling @ np.linalg.solve(gram[np.ix_(quotiented, quotiented)], coupling.T)
                out[np.ix_(live, live)] = block
            dead = tuple(sorted(set(sk.K.indices) | (set(range(sk.n)) - set(sk.S.indices))))
            return DenseMetric.of(out, kernel=Coord(sk.n, dead), side=MetricSide.METRIC)
        if isinstance(axis_form, DenseMetric) and isinstance(sk.S, Ann):
            kernel = axis_form.kernel
            if not (isinstance(kernel, Spanned) and sk.S == kernel.ann()):
                raise ValueError("subquotient subspace is not the annihilator of the form's declared kernel")
            if sk.K != Coord(sk.n, ()):
                raise ValueError("subquotient kernel is not the form's declared kernel")
            return axis_form
        raise ValueError("a declared subspace has no enumerable coordinates: the induced form of this (form, S, K) is not built")

    @classmethod
    def whole_on(cls, axis: Axis, kind: Kind, chart: VarianceChart) -> "Factor":
        r"""The factor of ``axis``, whole, in ``kind`` and ``chart`` where the axis has a form and in the :class:`FormlessVariance` of ``kind`` where it has none.

        The mint of the sites whose axis form is not known statically (a distinct test basis, the scheme's moment axis), and the one branch on a
        form outside the factor (ELEGANCE-DEBT[guard] #757: the variance type must agree with the axis's form at run time; it retires when the
        factor splits by the axis's form, so that the disagreement is unspellable).
        """
        variance: VarianceArms = (
            (FormlessVariance.FUNCTION if kind is Kind.FUNCTION else FormlessVariance.MEASURE)
            if isinstance(axis.form, NoForm)
            else Variance(kind, chart)
        )
        return cls(axis, variance, Subquotient.whole(int(np.prod(axis.shape))))

    def unit_in(self, chart: VarianceChart) -> NDArray:
        r"""The coordinates of the constant function :math:`1` in ``chart``.

        The axis writes its :attr:`~orpheus.numerics.axis.Axis.unit` :math:`u` in ONE chart, :attr:`~orpheus.numerics.axis.Axis.unit_chart`. In that chart the
        answer is :math:`u`. In the other chart it is the form of the unit's chart applied to :math:`u` (the form carries the coordinates of an element in its
        chart to the other chart): :math:`G\,u` for a unit in the DENSITY chart (the masses of the constant), :math:`G_D^{-1}u` for a unit in the INTEGRATED chart
        (a frame head, :math:`G_D` its Gram: the inverse face of the Gram, which is the pseudo-inverse on a diagonal head and the Moore-Penrose inverse
        (:meth:`~orpheus.numerics.metric.DenseMetric.flipped`) on a dense one, with the kernel components zero, as every native frame head has always used it;
        where the Gram is singular this is one representative of a coset of its kernel, the minimum-norm one). A formless slot has no form to carry anything:
        :math:`u`, in either chart. The kind of the slot enters neither the form nor the value.

        The two readers of the slot ask the same question in two charts. The covector of integration over the slot,
        :math:`m` with :math:`\int x = \langle m, x\rangle` for an element of coordinates :math:`x` in the slot's chart, is the constant written in the OPPOSITE
        chart (the pairing of a function with a measure is chart-blind: in the density chart :math:`\int f\,dV = \langle f, G\,\mathbf 1_D\rangle =
        \langle f, \mathbf 1_I\rangle`; in the integrated chart the coordinates are the masses and :math:`\int = \langle \mu, \mathbf 1_D\rangle`), so
        ``unit_in(chart.flip())`` (:meth:`integration_covector`); what the section and the pullback of the axis marginal embed is the constant in the slot's own chart,
        ``unit_in(chart)`` (:meth:`embedded_constant`).
        """
        unit = self.axis.unit
        if self._induced is None or chart is self.axis.unit_chart:
            return unit
        return np.asarray(self._form_in(self.axis.unit_chart).apply(unit))

    def constant_scale(self) -> float:
        r"""The scale of the constant's pairing with its measure over the FULL axis: :math:`\sum_i |u_i\,(G u)_i|`, correctly rounded, :math:`u` the axis's unit and
        :math:`G` the axis's own form carrying it to the other chart (the unit alone on a formless axis). It does not depend on the slot's ``(S, K)`` or its chart:
        it is the size of the terms of the mass of the whole axis (:math:`\Sigma|w|` on a nodal axis, :math:`4\pi` on a sphere-rule frame head), against which a mass
        of the slot is compared to zero, since the slot's own terms shrink with the embedded constant when it is round-off (inside ``K``, or absent from ``S`` on a head orthogonal to the constants)."""
        unit = self.axis.unit
        form = self.axis.form
        other = unit if isinstance(form, NoForm) else np.asarray(self._face_of(form, self.axis.unit_chart).apply(unit))
        return math.fsum(np.abs(unit * other).ravel())

    def integration_covector(self) -> NDArray:
        r"""The covector of integration over this slot: the coordinates :math:`m` with :math:`\int x = \langle m, x\rangle` for an element of coordinates :math:`x`
        in the slot's chart. It is the constant function written in the chart OPPOSITE to the slot's, ``unit_in(chart.flip())``."""
        return self.unit_in(self.chart.flip())

    def embedded_constant(self) -> NDArray:
        r"""The coordinates of the constant function :math:`1` in the slot's own chart, ``unit_in(chart)``: what the pullback and the section of the axis marginal embed."""
        return self.unit_in(self.chart)

    @property
    def kind(self) -> Kind:
        r"""The slot's :class:`Kind`, read off the variance of either type."""
        return self.variance.kind

    @property
    def chart(self) -> VarianceChart:
        r"""The slot's :class:`VarianceChart`, read off the variance of either type."""
        return self.variance.chart

    def _formed(self, what: str) -> DiagonalMetric | DenseMetric:
        r"""The induced density form, or the ``AttributeError`` of a formless factor, which has no form to read ``what`` from."""
        if self._induced is None:
            raise AttributeError(f"factor: axis {self.axis.label!r} is formless, so its factor has no {what}")
        return self._induced

    @property
    def signature(self) -> tuple[int, int, int]:
        r"""``(n_+, 0, n_-)`` of the induced form on the quotient :math:`S/K`, with ``n_+ + n_- == dim``.

        The middle entry is the invariant of the unit: the induced form is invertible, so it has no kernel on :math:`S/K`. On a diagonal form
        ``n_+`` and ``n_-`` count the positive and the negative weights on ``S`` minus ``K`` of the density partner, read exactly (the
        induced form holds exactly zero off ``S`` minus ``K``, which the quotient does not see). On a dense form the signature is the declared
        ``(dim, 0, 0)``, which is the truth only where the form is positive semi-definite by the formal path (a raw indefinite matrix under
        ``python -O`` reads it too, and is not refused). The metric arms' own ``signature`` is on the stored index set with the kernel in
        ``n_0``. A formless factor has no form and so no signature: the property raises ``AttributeError``.
        """
        form = self._formed("signature")
        # The dense routes: the whole space, a Spanned or Ann subspace, the Coord-pair Schur complement, and a raw matrix under python -O
        # (whose sign test is a debug-build misuse check) all read their DECLARED signature here, as fact.
        # SCOPE-BOUNDARY[guard] a dense form's signature and positive flag are declared, not read from its eigenvalues
        # machinery: an indefinite dense form arm with an exact rank and sign decision (rational arithmetic, or a certificate from the producer)
        # ruling: section 6.4b (C1) of .claude/plans/ontology_w1_spec.md, the orchestrator, 2026-11-25
        # revisit: #706
        if isinstance(form, DiagonalMetric):
            weights = _flat_weights(form)
            return (int(np.count_nonzero(weights > 0.0)), 0, int(np.count_nonzero(weights < 0.0)))
        return (self.dim, 0, 0)

    @property
    def positive(self) -> bool:
        r"""Whether the induced form has no negative direction: its :attr:`~orpheus.numerics.metric.HilbertMetric.positive`, the one
        predicate. A formless factor has none to ask: the property raises ``AttributeError``."""
        return self._formed("positivity").positive

    @property
    def stored_shape(self) -> tuple[int, ...]:
        r"""The axis's index shape: what the slot stores."""
        return self.axis.shape

    @property
    def dim(self) -> int:
        r"""``dim S - dim K``."""
        return self.sk.dim

    def dual(self) -> "Factor":
        r"""The dual slot: both variance coordinates flipped, the subquotient dualised."""
        return Factor(self.axis, self.variance.dual(), self.sk.dual())

    def functions(self) -> "Factor":
        r"""The nodal-function element of the slot's Klein orbit: the axis kept, the variance ``(FUNCTION, DENSITY)`` (:attr:`FormlessVariance.FUNCTION` on a
        formless slot, whose orbit is the slot and its dual), and the subquotient that element carries, the density partner's (:meth:`_density_partner`: a
        subquotient is relative to its chart, so it is the input's on a density slot and its dual on an integrated one)."""
        return Factor(self.axis, self.variance.functions(), self._density_partner())

    def riesz(self) -> "Factor":
        r"""The slot's image under the form's change of chart.

        A formless factor has no ``riesz``: its :class:`FormlessVariance` has none, so the call raises ``AttributeError``.
        """
        # a FormlessVariance has no riesz: the AttributeError of the formless case is raised by the variance (#757)
        return Factor(self.axis, self.variance.riesz(), self.sk.dual())  # pyright: ignore[reportAttributeAccessIssue]
