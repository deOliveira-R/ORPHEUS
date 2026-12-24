r"""Function spaces for the operator-algebra framework.

A *function space* is the domain or codomain of a linear operator. In
the matrix-free transport algebra, every operator :math:`A : V \to W`
acts on discrete flux distributions that live in a definite
:class:`FunctionSpace` — angular-flux space, scalar-flux space, a
boundary-trace space, and so on. Tagging operators with their
:attr:`domain` and :attr:`range` lets the composition machinery in
:mod:`orpheus.numerics.operator` reject ill-formed compositions at
construction time (raising :class:`IncompatibleOperatorComposition`),
preventing the harmful-stub anti-pattern where a downstream Krylov
consumer hits a shape mismatch mid-iteration.

The *Hilbert-adjoint* refinement (:meth:`LinearOperator.adjoint`,
``A.H``) further requires the domain and range to carry an inner
product. A space stores no metric of its own: the inner product of a
:class:`TensorSpace` is the Kronecker product of its factors' forms, in
slot order, and that of a direct sum is the block-diagonal one. The L²
inner product :math:`\langle x, y \rangle_w = \sum_i w_i \, x_i \, y_i`
reduces to the Euclidean :math:`\sum_i x_i \, y_i` on a factor whose form
is the counting form, the natural default for spaces that have no canonical
quadrature (cell-flux, region-flux). For angular-flux and
boundary-trace spaces the quadrature weights ARE the canonical
weights of the factor's form, so the adjoint identity
:math:`\langle A x, y \rangle_W = \langle x, A^* y \rangle_V`
becomes a non-trivial consistency check (see test
``tests/gates/numerics/test_operator.py::test_hilbert_adjoint_weighted_identity``).

Where the anticipated specialisations landed
============================================

The Grand Report v3 (§5.3, §6.1) anticipated a richer Space ontology as
subclasses layered on :class:`FunctionSpace`. It landed as AXES and as
whole-boundary spaces instead, under the ruling that a space is the
ordered product of its axes (:class:`~orpheus.numerics.axis.Axis`):

* ``MeshFunctionSpace`` — the spatial axis, minted by the hub from the
  cell volumes (``MaterialMesh.bulk_space``).
* **The angular boundary trace** — shipped as ONE whole-boundary direct
  sum (:func:`~orpheus.numerics.trace.trace_space`), one tensor-space
  summand per face; inflow / outflow are half-range views of the summand
  (its angular axis restricted to the ordinates the face's half-range keeps; the
  summand stores the face form :math:`|\Omega\cdot\hat n|\,w` on its angular axis and the face-cell area :math:`A_f` on its spatial axis, and the sign of
  :math:`\Omega\cdot\hat n` lives only in the half-range), not directional tags.
* ``RegionSpace`` — a coarser stage of the same filtration, reached by
  the axis marginal (:mod:`orpheus.numerics.axis_marginal`: retraction
  and section), not by a class.
* ``EnergyGroupSpace`` — :class:`~orpheus.numerics.axis.EnergyAxis`, a
  one-dimensional mesh in energy.
* ``DiscreteAngularSpace`` —
  :meth:`~orpheus.numerics.axis.Axis.of_measure` on the
  quadrature's measure, which carries the invariance group.

Of the compositional dunders anticipated with them, ``S * T`` (the tensor
product, :class:`TensorSpace`, the space of factors) ships on :class:`TensorSpace`; ``S.dual()`` (the dual space) is a verb of the base,
answered by both arms; the direct sum is not a dunder but the labelled :class:`~orpheus.numerics.direct_sum.DirectSumSpace`.

References
----------

* Trefethen, L.N. & Bau, D. (1997). *Numerical Linear Algebra*. SIAM.
  §1 — vector spaces, inner products, the Hilbert adjoint vs.
  representation transpose distinction.
* Reed, M. & Simon, B. (1980). *Methods of Modern Mathematical
  Physics I: Functional Analysis*, §III.6 (Hilbert spaces, Riesz
  representation, the adjoint operator).
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from functools import cached_property
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any, Callable, Generic, Iterator, Optional, TypeAlias, TypeVar, cast, final

import numpy as np
from numpy.typing import NDArray

from .axis import Axis, BasisKind
from .coproduct_layout import _index_along
from .declaration import Declaration
from .coordinate_space import coordinates, leading_coordinates
from .factor import Factor, FormlessVariance, Kind, Subquotient, Variance, VarianceArms
from .axis import VarianceChart
from orpheus.values.content import name_digest
from .metric import (
    DenseMetric,
    DiagonalMetric,
    FactoredMetric,
    HilbertMetric,
    NoForm,
    _require_positive,
)

if TYPE_CHECKING:
    from .basis.base import Basis, TruncatedBasis
    from .measure import DiscreteMeasure


__all__ = [
    "CarrierSpec",
    "Covector",
    "FunctionSpace",
    "Member",
    "Mint",
    "declares",
    "mint_element",
    "TensorSpace",
    "act_on_flat_coordinates",
    "admit_matrix",
    "coordinate_space_of",
    "factor_tail",
]

#: The space's element type (what a member of :math:`V` IS): a bare
#: ``NDArray`` for a tensor space, a bulk ⊕ boundary composite field for
#: :class:`~orpheus.numerics.direct_sum.DirectSumSpace`. The
#: PEP-696 default is ``Any`` because a bare ``FunctionSpace`` annotation
#: (the operator layer's ``domain`` / ``codomain`` slots) genuinely holds
#: EITHER realization today — specializing those slots to the operator's
#: own carrier (``FunctionSpace[Domain]``, the #65 two-param discipline
#: extended to the space layer) is the follow-on step, not this one.
Carrier = TypeVar("Carrier", default=Any)


@dataclass(frozen=True, eq=False, kw_only=True, repr=False)
class Member:  # concept: member | role: head | kind: element.member
    r"""A typed element of a space: its coordinates and the space they belong to.

    The nominal type the space's membership check reads. A member is
    compared with the space by content identity on every run
    (:meth:`FunctionSpace.coordinates_of`), which is the only check that
    separates two spaces of equal shape and different metric; a bare array
    is the raw path. Its subclasses are
    :class:`~orpheus.numerics.field.Field`, every production quantity on
    :math:`V` with its physical role and units, and :class:`Covector`, an
    element of :math:`V^{*}`. A bare ``Member`` is an element of :math:`V`
    with no physical role: the constant function :math:`1` that
    :attr:`FunctionSpace.integral` lowers is one. This base
    lives here, with the space that asks the question, because ``field.py``
    imports this module and the concept order runs space before field.

    Parameters
    ----------
    values : NDArray
        The coordinates; ``values.shape`` must equal ``space.shape``.
    space : FunctionSpace
        The space the coordinates belong to.

    Notes
    -----
    ``eq=False``: an ndarray field makes value equality element-wise, so a
    member is identified by object identity.
    """

    values: NDArray
    space: "FunctionSpace"

    def __post_init__(self) -> None:
        coordinates(self.values, self.space.shape, owner=type(self).__name__)


def contract(values: Any, coordinates: Any) -> float:
    r"""The canonical contraction :math:`\sum_i v_i c_i` of admitted coordinates, in numpy's sum (``np.sum`` of the elementwise product): the one body that :meth:`Covector.evaluate` and the tensor arm's pairing
    (``TensorSpace._pair``, the contraction of the metric applied to one operand with the other) both call, each after its own admission of the operands.

    The pairing of two members :math:`x, y` of a tensor space with every slot formed is ``contract(G.apply(x), y)``, :math:`\sum (Gx) \odot y`; a direct sum's pairing is the sum of the summands' pairings, left to right over the summands
    (the sum's ``_pair``), and a space with a formless slot has no pairing: its completion (:meth:`~orpheus.numerics.space.FunctionSpace.euclidean`) pairs. Two reasons for this spelling, both load-bearing:

    * **Bit identity.** The diagonal spelling ``np.sum(w * x * y)`` evaluates as ``(w*x)*y``, and ``G.apply(x)`` is ``w * x``, so the reduction tree is the same. The matmul spelling ``y @ (diag(w) @ x)`` is NOT equivalent:
      `[M]` it differs on 60 to 70 percent of draws at ``n = 15`` (the design scan's draw read 1360 of 2000), worst per-seed deviation 46 to 16384 ULP, relative ``9.2e-15`` to ``2.1e-12`` over 40 seeds (archivist census), so routing the
      shipped diagonal path through a densified matmul would move pinned numbers tree-wide. The bit-exact witness is the pairing-spelling gate of ``tests/gates/numerics/test_dense_metric.py``.
    * **Single source.** ``orpheus.numerics.operator.AdjointOperator`` builds the Hilbert adjoint from ``apply_metric`` and ``apply_inverse_metric`` while the pairing that judges it derives from ``apply_metric`` here, so the two
      agree by construction (the ERR-067 family, two metric spellings diverging silently, is unspellable).
    """
    return float(np.sum(values * coordinates))


@dataclass(frozen=True, eq=False, kw_only=True, repr=False)
class Covector(Member):  # concept: covector | role: head | kind: element.covector
    r"""A co-vector: a member of the dual :math:`V^{*}`, paired canonically with :math:`V`.

    The functional :math:`\langle w, \cdot\rangle_V` of a density :math:`w`
    on :math:`V` is the element :math:`\flat_V w = G\,w` of :math:`V^{*}`,
    and its value on a member :math:`x` of :math:`V` is the canonical,
    metric-free pairing

    .. math::

       c(x) = \sum_i c_i\, x_i , \qquad c = G\,w ,
       \qquad\text{so}\qquad c(x) = \langle w, x\rangle_V .

    The metric is read once, at the mint (``FunctionSpace.flat``), and
    never again: :meth:`evaluate` contracts coordinates. Its ``space`` is
    :math:`V^{*}` (``V.dual()``), so ``evaluate`` asks the dual's primal
    whether ``x`` is a member, and a member of an equal-shape space with
    another metric is refused.

    The specialised constructor is ``FunctionSpace.flat``; the raw one,
    ``Covector(values=…, space=V.dual())``, is the mint of an operation that computes the
    coordinates itself (``TensorSpace.integral``, the sum's ``integral``,
    :meth:`~orpheus.numerics.pairing.DualPairing.covector`). It is one mint for every case because the
    space's own ``member`` is not: its class follows the carrier of the space (``CarrierSpec``, W3,
    #707). Read over the Klein population and the four real slab spaces with each one's dual (44 duals),
    ``integral.space.member`` mints a ``Covector`` on 8 of 16 tensor cases and a plain ``Member`` on 8, and
    on a direct sum refuses on 27 of 28 and mints a ``FullField`` on 1. The raw constructor must be handed the
    coordinates the mint would compute; it retires when the carrier follows the space.

    :meth:`evaluate` reaches :func:`contract`, the one body of the canonical contraction (metric-free: the form was applied at the mint; the coordinate sums tagged #751 and ``InnerProductFunctional.evaluate`` spell the sum elsewhere). It is reached by every covector's
    evaluation, by :class:`~orpheus.numerics.pairing.DualPairing` (whose value is ``covector(x).evaluate(y)``), by the production reaction-rate
    sites, and by the tensor arm's pairing (:meth:`TensorSpace._pair`), which contracts the forms applied to one operand with the other.

    Conforms to :class:`~orpheus.numerics.functional.Functional`
    structurally (it exposes ``evaluate``); it is declared here, beside
    :class:`FunctionSpace`, because ``FunctionSpace.flat`` mints it and the
    concept order runs space before functional.
    """

    def evaluate(self, x: Any, /) -> float:
        r"""Return :math:`c(x) = \sum_i c_i x_i` for a member ``x`` of :math:`V`."""
        return contract(self.values, self.space.dual().coordinates_of(x))

    def __repr__(self) -> str:
        return f"Covector(shape={self.values.shape}, space={self.space.name!r})"


def is_composite_element(x: Any) -> bool:
    r"""Whether ``x`` is a typed element of a direct sum: a carrier with ``blocks`` and ``with_blocks``. The ONE definition, here because ``space`` is the lowest module that
    :func:`require_coordinates` and ``direct_sum`` (which already imports ``space``) can both reach: no new import edge, and ``space`` cannot name ``direct_sum``.
    The question is answered from what the object's type and instance declare, not by evaluating ``blocks`` (a property that builds the blocks)."""
    return declares(x, "blocks") and declares(x, "with_blocks")


def declares(x: Any, name: str) -> bool:
    r"""Whether ``x`` declares ``name`` (a class attribute or property, or an instance field), WITHOUT evaluating it: ``hasattr`` runs a property's getter, and the ``blocks`` of a face field mints every
    block, so the kind question of a sum would pay for the blocks it then reads again."""
    return hasattr(type(x), name) or name in getattr(x, "__dict__", ())


def require_coordinates(x: Any, verb: str) -> None:
    r"""Refuse a typed element handed to a verb that takes coordinates: ``flat_on`` acts on arrays, and a member's coordinates are read through ``coordinates_of`` / ``leading_coordinates_of`` first."""
    if isinstance(x, Member) or is_composite_element(x):
        raise TypeError(f"{verb} takes coordinates (an array), not a typed {type(x).__name__}: read its coordinates through the space (coordinates_of) first")


#: The subclasses of :class:`FunctionSpace`, the closed sum of its two arms: the module-qualified names of :class:`TensorSpace` and of the direct sum
#: (:class:`~orpheus.numerics.direct_sum.DirectSumSpace`). The class-creation hook of :class:`FunctionSpace` refuses every other subclass at any depth.
#: A module-level constant, so that the names it holds are data and not reference edges of the concept table.
FUNCTION_SPACE_ARMS: frozenset[str] = frozenset({
    "orpheus.numerics.space.TensorSpace",
    "orpheus.numerics.direct_sum.DirectSumSpace",
})


#: A mint: the call that makes the element of a space from its packed coordinates, ``mint(values=<packed coordinates>, space=<the space that mints>)``: the space is passed, and a mint that builds on a space of its own (the coupled system's dual mint, #633) ignores it. The type is ``Callable[..., Any]`` and nothing static holds what a mint returns: since the Member-class guard of the tensor arm retired, a mint that returns a non-``Member`` is minted silently (no pyright row holds it). A :class:`Member` subclass is one (``cls(values=, space=)``); so is a composite's builder.
Mint: TypeAlias = Callable[..., Any]


def mint_element(mint: Optional[Mint], values: Any, space: Any, what: str = "zero-element factory") -> Any:
    r"""The element ``mint`` makes of ``values`` on ``space``, ``mint(values=values, space=space)``: the one call both arms make, and the one refusal of a space that carries no mint of the kind ``what``."""
    if mint is None:
        raise RuntimeError(
            f"{space!r} carries no {what}: the layer that builds the space installs its CarrierSpec "
            f"(the member seam, #788 and #790; the typed elements live above the numerics layer)."
        )
    return mint(values=values, space=space)


@dataclass(frozen=True)
class CarrierSpec:  # concept: space | role: component | kind: set
    r"""The mints of a space and of its dual: the pair ``(member, dual_member)``, :class:`Member` and :class:`Covector` by default.

    A space mints its elements as ``carrier.member(values=..., space=space)``; the dual of a space carries the swapped pair (:meth:`dual`), so the elements of
    ``V.dual()`` are covectors, the data side, and those of ``V.dual().dual()`` are members again. A mint is any callable taking ``values=`` and ``space=``: a :class:`Member`
    subclass (a face field, a covector) or the builder of a composite. ``None`` is "no mint installed" (a space whose builder installed none, :data:`~orpheus.numerics.direct_sum.NO_MINT`):
    it refuses ``member()`` and the zero doors (:func:`mint_element`).

    SCOPE-BOUNDARY[guard]
    machinery: members that follow their space by type, so that the member class is a function of the space's content (W3)
    ruling: issue #707 (second comment, 2026-11-11, confirmed 2026-11-12) and section 6.5 of .claude/plans/ontology_w1_spec.md
    revisit: W3, the known defect: two equal spaces carrying different carriers are equal and mint different member classes, and the space's own verbs reach it by two producers: partial duals composed to the all-slot dual carry the default pair, so V.dual(on=[a]).dual(on=[b, c]) mints Member where V.dual() mints Covector; and the dual of such a space is equal to V and mints Covector where V mints Member (witnesses: the two strict xfails in tests/gates/numerics/w1/test_n04_review_repairs.py); and a product of two spaces whose carriers disagree (a dual times a primal, a mixed tensor) takes the default pair, a legitimate case that does not raise (witness: the row of that file that pins it); and the direct sum holds the same object under the same law through FunctionSpace._settled: kept on the space and on its all-slot dual, absent on every Riesz and partial-dual image (88 of 280 spaces of the installed face sums keep it, the other 192 refuse), a sum with no mint installed (NO_MINT) refuses where a tensor space mints the default Member (a plain Member has no blocks), and the face family's two roles share one space, so the flux class is minted for every role (the role classes are #633, #666 and W3)
    """

    member: Optional[Mint] = Member
    dual_member: Optional[Mint] = Covector

    def __post_init__(self) -> None:
        for name, mint in (("member", self.member), ("dual_member", self.dual_member)):
            if mint is not None and not callable(mint):
                raise TypeError(f"CarrierSpec {name} must be a mint (a callable taking values= and space=) or None, got {mint!r}")

    def dual(self) -> "CarrierSpec":
        r"""The pair of the dual space: the two mints swapped."""
        return CarrierSpec(self.dual_member, self.member)


#: The default pair of a tensor space that holds no carrier: ``(Member, Covector)``, one shared value (a carrier is frozen).
_DEFAULT_CARRIER = CarrierSpec()


def label_set(on: Any) -> frozenset[str]:
    r"""The one parse of a label collection: a bare string is ONE label (never its characters), any other iterable of labels is frozen. Whether a space holds them is
    :meth:`FunctionSpace.factor_labels_in`."""
    return frozenset((on,)) if isinstance(on, str) else frozenset(on)


@dataclass(frozen=True, eq=False, repr=False)
class FunctionSpace(ABC, Generic[Carrier]):  # concept: space | role: component | kind: space
    r"""The common type of the spaces of discrete fields: an abstract class with exactly two arms, a :class:`TensorSpace` over factors and a
    :class:`~orpheus.numerics.direct_sum.DirectSumSpace` of labelled spaces.

    The subclasses are closed (:data:`FUNCTION_SPACE_ARMS`): a class that is not one of the two arms is refused when it is defined, and both arms are
    ``@final``, so a subclass of an arm is a static error too. A verb is declared here only where both arms answer it; a verb of one arm only
    (the axis verbs of the factors, ``flat_on``) lives on that arm, and the type that is branched on by arm is :data:`~orpheus.numerics.direct_sum.SpaceArms`.
    The base stores nothing: the inner product, the shape and the name of a space are derived by each arm from the factors or the summands it holds.

    A space encodes pure *geometry*: the degrees of freedom (``shape``), the inner product and the composition algebra (``*``, :meth:`dual`).
    Units do NOT live on the space; they are a property of the quantity, carried by the :class:`~orpheus.numerics.field.Field` role leaf
    (issues #205, #207, #208).

    **Identity** is :meth:`identity_key`, the one definition from which ``==`` and ``hash`` derive: a tensor space is its factors; a direct sum is its
    summands' keys, labelled and tagged, so covariance travels into a composite. Two spaces with the same ``name`` and ``shape`` need not be equal.
    """

    def __init_subclass__(cls, **kwargs: Any) -> None:
        super().__init_subclass__(**kwargs)
        key = f"{cls.__module__}.{cls.__qualname__}"
        if key not in FUNCTION_SPACE_ARMS:
            raise TypeError(
                f"{key}: FunctionSpace has exactly two arms, {sorted(FUNCTION_SPACE_ARMS)}; a space is a TensorSpace over factors or a DirectSumSpace of spaces, "
                f"and neither arm is subclassed"
            )

    @property
    @abstractmethod
    def name(self) -> str:
        r"""The display string of the space, derived from its factors or summands. Its characters are part of the identity of the spaces built from it
        (``kernel_projection_gauge`` turns it into an axis label), so a change of the text is a change of identity."""

    @property
    @abstractmethod
    def shape(self) -> tuple[int, ...]:
        r"""The shape of an element's coordinates: the concatenation of the axes' shapes on a tensor space, the flat length on a direct sum."""

    @abstractmethod
    def identity_key(self) -> tuple[Any, ...]:
        r"""The content that IS this space: the one definition of its identity.

        ``==`` and ``hash`` derive from it here, in the base class only (#631, finding F7 of the S6a review). A tagged tuple per arm: a tensor space is
        ``("tensor", factors)``; a direct sum is ``("dsum", ((label, summand key), ...))``, so covariance and the labels are identity.
        """

    @cached_property
    def _identity(self) -> tuple[Any, ...]:
        return self.identity_key()

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, FunctionSpace):
            return NotImplemented
        return other is self or self._identity == other._identity

    def __hash__(self) -> int:
        return hash(self._identity)

    @property
    @abstractmethod
    def has_coordinate_cone(self) -> bool:
        r"""Whether per-component positivity is meaningful on this space.

        ``True`` on a tensor space whose factors are all ``NODAL`` (components are point or cell values, the coordinate cone
        :math:`K = \{x \ge 0\}` is the physical positive cone); ``False`` where any factor is ``MODAL`` (components are expansion coefficients,
        so a per-component sign test is meaningless and is refused, not answered); on a direct sum the conjunction over its summands, nested sums included.
        """

    @abstractmethod
    def axis_index_of_coordinates(self, label: str) -> NDArray:
        r"""The index along the axis labeled ``label`` of every flat coordinate: a tensor space answers from its factor, a direct sum places each summand's answer through its layout."""

    @abstractmethod
    def flat_on(self, x: Any, labels: Any) -> Any:
        r"""The forms of the slots named in ``labels`` applied to ``x``, one slot at a time in slot order (a ``NoForm`` slot is refused: it has no form to apply): a tensor space applies them, a
        direct sum applies each summand's forms where the summand holds the label (the ``riesz(on=)`` and ``dual(on=)`` rule, law L6)."""

    @abstractmethod
    def sharp_on(self, x: Any, labels: Any) -> Any:
        r"""The inverse of :meth:`flat_on`: the inverse faces of the forms of the slots named in ``labels`` applied to ``x`` (the pseudo-inverse on a diagonal form), a tensor space in slot order, a
        direct sum summand by summand where the summand holds the label (the ``riesz(on=)`` and ``dual(on=)`` rule, law L6)."""

    def apply_form_on(self, x: Any, labels: Any) -> Any:
        r""":meth:`flat_on` on the leading coordinates of a typed element or of coordinates: the action of the lowering leg of an identification on ``labels`` (the raising leg is this action
        of the partner space).
        Returned as coordinates: the typed partner element is the carrier's question (W3)."""
        return self.flat_on(self.leading_coordinates_of(x), labels)

    @abstractmethod
    def completed(self, on: Any) -> "FunctionSpace":
        r"""This space with the forms of the slots ``on`` replaced by the counting form: the one core of :meth:`~orpheus.numerics.space.FunctionSpace.euclidean` and :meth:`~orpheus.numerics.space.FunctionSpace.counting`. A completion changes forms and nothing else, so it keeps the carrier."""

    @cached_property
    def _euclidean(self) -> "FunctionSpace":
        return self._make_euclidean()

    def euclidean(self) -> "FunctionSpace":
        r"""The completion of the formless slots by the counting form, memoised as ``dual`` is: ``V.euclidean() is V.euclidean()``, and ``V.euclidean().euclidean() is V.euclidean()`` (a completion has no formless slot left). The forms of the formed slots are kept, so it is the space whose form every reader of ``V`` reads
        (law of the readers: ``apply_metric``, ``apply_inverse_metric``, ``metric_diagonal``, ``rank``, ``positive``, ``negative`` and ``kernel_basis`` of ``V`` are those of ``V.euclidean()``)."""
        return self._euclidean

    @abstractmethod
    def _make_euclidean(self) -> "FunctionSpace":
        r"""The completion that :meth:`euclidean` memoises: each arm builds it once."""

    @abstractmethod
    def counting(self) -> "FunctionSpace":
        r"""The completion of every slot by the counting form."""

    @abstractmethod
    def functions(self) -> "FunctionSpace":
        r"""The space of nodal functions on the factors of this space: in each slot's Klein orbit the ``(FUNCTION, DENSITY)`` element (:meth:`~orpheus.numerics.factor.Factor.functions`), a formless slot
        the ``FormlessVariance.FUNCTION`` one. It forgets the variance it is asked on (``V.dual().functions() == V.functions()``), is idempotent, and keeps labels, shapes and axes.
        It equals ``V.dual().riesz(on=L)`` with ``L`` the formed labels whose slot reads ``INTEGRATED`` in ``V.dual()``."""

    def euclidean_norm(self, x: Carrier) -> float:
        r"""The norm of ``x`` in the Euclidean completion ``E`` of this space: ``E.norm(E.member(self.coordinates_of(x)))``, the one spelling of the composition. The element map from this space to its completion is the identity on
        stored coordinates, realised by the door ``coordinates_of``; the completion's norm is taken on the completion's own typed member: a member of this space is not a member of the completion, and the completion of a space whose carrier mints on the space it is handed (a tensor space, and each
        production primal sum: the two full fields, the ray's field space, the coupled sums and the restriction's codomain) mints a member of the completion."""
        completion = self.euclidean()
        return completion.norm(completion.member(self.coordinates_of(x)))

    @abstractmethod
    def factor_labels(self) -> frozenset[str]:
        r"""The labels of the factors the space holds: a tensor space its own, a direct sum the union over its summands (summand labels are not factor labels)."""

    def factor_labels_refusal(self, labels: frozenset[str]) -> Optional[str]:
        r"""Why ``labels`` is not a set of factor labels this space holds (the reason, in words), or ``None`` where it is: the parse of a label collection as a VALUE, the one predicate the raising
        parse :meth:`factor_labels_in` and the identification's question :meth:`riesz_refusal` both read."""
        held = self.factor_labels()
        unknown = sorted(labels - held)
        if unknown:
            return f"unknown factor labels {unknown}; the space holds {sorted(held)} (summand labels are not factor labels)"
        return None

    def factor_labels_in(self, on: Any) -> frozenset[str]:
        r"""``on`` parsed (:func:`label_set`) as factor labels this space holds, returned as a ``frozenset``; a label the space does not hold is refused."""
        labels = label_set(on)
        refusal = self.factor_labels_refusal(labels)
        if refusal is not None:
            raise KeyError(refusal)
        return labels

    def __repr__(self) -> str:
        return f"{type(self).__name__}({self.name!r}, shape={self.shape})"

    # ------------------------------------------------------------------
    # Membership
    # ------------------------------------------------------------------

    def coordinates_of(self, x: Any) -> Any:
        r"""Return the coordinates of ``x`` as a member of this space, or refuse it.

        Membership is the space's verb, asked by every verb that takes an
        element, and it is a parse with two legs, both checked on every run
        (``-O`` included):

        * **the identity leg.** A typed member, a :class:`Member` (a
          :class:`~orpheus.numerics.field.Field`, a :class:`Covector` on a
          dual space, or the bare constant function), is compared with this
          space by content identity, and its coordinates are returned. This
          is the only check that separates two spaces of equal shape and
          different metric.
        * **the shape leg.** A bare array must be an element of the
          coordinate space :math:`\mathbb R^{\text{shape}}`: its shape equals
          :attr:`shape` exactly
          (:func:`~orpheus.numerics.coordinate_space.coordinates`). A scalar
          verb's elements are members, and a trailing batch has no inner
          product (a pairing over a payload is posed on the explicit tensor
          product ``V * P``).

        The shape leg is what keeps numpy's broadcast closure out of every
        verb: handed a ``(2,)`` array where the space is ``(2, 1)``, the
        product would silently be an outer product (ERR-122). A bare array
        passes only the shape leg; an equal-shape array of another space is
        indistinguishable from a member, which is why production hands typed
        members (#664 tracks the operator algebra's bare iterate).
        """
        if isinstance(x, Member):
            if x.space != self:
                raise ValueError(
                    f"{type(x).__name__} on {x.space!r} is not a member of {self!r}."
                )
            return x.values
        return coordinates(x, self.shape, owner=repr(self))

    def leading_coordinates_of(self, x: Any) -> Any:
        r"""Return the coordinates of ``x`` for an ACTION on this space, or refuse it.

        An action (a metric leg, an operator's matvec) acts on the space's
        leading axes, so a trailing payload rides through unchanged: the
        action is :math:`A \otimes I_P` on :math:`V \otimes P`. A typed member
        is compared by content identity (see :meth:`coordinates_of`); a bare
        array's leading shape must equal :attr:`shape`
        (:func:`~orpheus.numerics.coordinate_space.leading_coordinates`), and a
        plain ``list`` or ``tuple`` is read by that shape leg as an array is.
        Every element that is none of these goes through :meth:`coordinates_of`,
        the one home of the identity leg, which a direct sum extends to its
        typed element: the two membership verbs cannot disagree on an element.
        Both legs run on every run.
        """
        if not isinstance(x, (np.ndarray, list, tuple)):
            return self.coordinates_of(x)
        return leading_coordinates(x, self.shape, owner=repr(self))

    # ------------------------------------------------------------------
    # Inner product / norm
    # ------------------------------------------------------------------

    def inner_product(self, x: Carrier, y: Carrier) -> float:
        r"""Return :math:`\langle x, y \rangle`: ``_pair(_admit(x), _admit(y))``, each argument admitted once, then the two paired. This is the one spelling of the verb; an arm
        defines the two steps and not the verb (so :meth:`norm` and this verb cannot read their argument differently).

        A tensor space pairs the whole metric on the coordinates of ``x`` and ``y``: the weights act on the LEADING axes
        (:func:`orpheus.numerics.metric._broadcast_leading`, the convention :meth:`apply_metric` uses), and the reduction is :math:`\sum (G\odot x)\, y`
        (:func:`contract` of :meth:`flat_on` over every slot with ``y``), left to right; the matmul spelling ``y @ (diag(w) @ x)`` is deliberately unspellable
        (up to 1792 ULP apart at n=15). Before 2026-08-04 the pairing took numpy's default TRAILING broadcast while :meth:`apply_metric` took the leading
        one, so the two disagreed silently on a square shape and raised on a non-square one (the degree-3 spherical-harmonic head on its production
        layout): the adjoint identity is false by construction when the pairing and the metric legs read different axes (the ERR-067 family). A direct
        sum pairs summand by summand in label order (its :meth:`_pair`).

        Parameters
        ----------
        x, y : Carrier
            Members of this space: typed members (compared by content identity), or bare arrays of exactly :attr:`shape` on the raw path (see
            :meth:`coordinates_of`).

        Returns
        -------
        float
            Scalar inner product.
        """
        return self._pair(self._admit(x), self._admit(y))

    @abstractmethod
    def _admit(self, x: Carrier) -> Any:
        r"""The first step of the pairing, which every space implements: the element admitted ONCE (its membership refused or confirmed) and put in the form that :meth:`_pair` reads."""

    @abstractmethod
    def _pair(self, a: Any, b: Any) -> float:
        r"""The second step of the pairing, which every space implements: the pairing of two admitted elements. :meth:`inner_product` is ``_pair(_admit(x), _admit(y))`` and :meth:`norm` takes the square root of ``_pair(c, c)``."""

    def norm(self, x: Carrier) -> float:
        r"""Return the induced :math:`L^2` norm
        :math:`\sqrt{\langle x, x \rangle}`.

        Carrier-generic through the two steps of the pairing (:meth:`_admit`, :meth:`_pair`): the element is admitted once and paired with itself.

        Raises ``ValueError`` on a space that reads a negative direction (:attr:`negative`, summed over the members of a composite), in every
        build: the square root of a signed form is not a norm, and the Krein arm of the form is not built (issue #706). The reading is exact on a
        diagonal form (and on its dual and its tensor products) and declared as 0 on a dense one, whose positivity rests on the formal path; a
        raw indefinite dense form under ``python -O`` is caught by the one exact check left, a negative :math:`\langle x, x\rangle`, with the
        same message.
        """
        _require_positive(self, "FunctionSpace.norm")
        admitted = self._admit(x)
        square = self._pair(admitted, admitted)
        if square < 0.0:
            raise ValueError(
                f"FunctionSpace.norm needs a positive form: <x, x> = {square} is negative, and the Krein arm of the form is not built (issue #706)"
            )
        return float(np.sqrt(square))

    @property
    @abstractmethod
    def negative(self) -> int:
        r"""The number of negative directions of the space's form: the whole metric's on a tensor space; a direct sum sums its summands'."""

    @property
    def positive(self) -> bool:
        r"""Whether the space's form has no negative direction: the predicate :func:`~orpheus.numerics.metric._require_positive` asks of a space
        and of a form alike."""
        return self.negative == 0

    def flat(self, density: Any) -> Covector:
        r"""Mint the co-vector :math:`\flat_V w = G\,w`, the functional :math:`\langle w, \cdot\rangle_V`.

        The one specialised constructor of :class:`Covector`: ``density``
        is a member of this space (a typed member compared by content, or a
        bare array of the exact shape), and the result
        is a member of :math:`V^{*}` whose value on a member :math:`x` is
        :math:`\langle w, x\rangle_V`. The forms of every slot are applied
        here, once, through :meth:`flat_on` over every label: a space with a formless slot has no
        :math:`\flat` (``flat_on`` refuses it; the completion, :meth:`euclidean`, is the space that has one); the
        number one is :attr:`unit`, never ``np.ones``.
        """
        return Covector(
            values=np.asarray(self.flat_on(self.coordinates_of(density), self.factor_labels())),
            space=self.dual(),
        )

    @property
    @abstractmethod
    def unit(self) -> NDArray:
        r"""The coordinates of the constant function :math:`1` on this space: the tensor product of the axes' units on a tensor space, the summands' units concatenated on a direct sum.

        Each axis writes its unit in the chart its origin states (:attr:`~orpheus.numerics.axis.Axis.unit_chart`), which is the chart of the slot
        only where the slot is in that chart; the integration co-vector is :attr:`integral`, which reads the slots' charts.
        """

    @property
    @abstractmethod
    def integral(self) -> Covector:
        r"""The integration co-vector :math:`\int \cdot\,dV`: the covector :math:`m` whose value on the coordinates :math:`x` of a member is its integral.

        On a tensor space it is the tensor product of the factors' covectors of integration
        (:meth:`~orpheus.numerics.factor.Factor.integration_covector`, the constant function's coordinates in the chart opposite to the slot's, where the law is
        stated and derived), on a direct sum the concatenation of the summands'. It is minted as a :class:`Covector` of the dual space. It is
        :math:`\flat_V` of :attr:`unit` where every slot is in the chart of its axis's unit, and not in general: the unit is written in the charts of
        the axes' origins, not of the slots.
        """

    # ------------------------------------------------------------------
    # Metric application (Hilbert adjoint building blocks, Wave O / O.2b)
    # ------------------------------------------------------------------

    @abstractmethod
    def metric_diagonal(self) -> NDArray | None:
        r"""The diagonal of the metric over this space's coordinates, or ``None`` if it is not diagonal.

        :math:`G\mathbf 1`, of :attr:`shape`: all ones on a Euclidean space,
        the whole metric's :meth:`~orpheus.numerics.metric.HilbertMetric.diagonal`
        otherwise. A consumer that needs node weights (a frame's measure on a
        subset of the coordinates, the kernel gauge's summands) reads them
        here. A direct sum answers with the concatenation of its blocks'
        diagonals in its flat layout.
        """

    @abstractmethod
    def apply_metric(self, x: Carrier) -> Carrier:
        r"""Apply the Hilbert metric :math:`G\odot x` (identity on a counting form).

        Carrier-generic surface: a tensor space applies the Kronecker product of its factors' forms to the leading axes of a bare-array ``x``;
        a direct sum applies a per-block metric to a structured field (the Wave-O direct-sum adjoint). This is the
        building block :class:`~orpheus.numerics.operator.AdjointOperator`
        applies to the codomain before the transpose.
        """

    @abstractmethod
    def apply_inverse_metric(self, x: Carrier) -> Carrier:
        r"""Apply the Moore–Penrose pseudo-inverse metric :math:`G^{+}\odot x`.

        Carrier-generic surface (see :meth:`apply_metric`). For the
        diagonal realization this is
        ``(1/G)⊙x`` where ``G ≠ 0``, and ``0`` on the metric's null space
        (``G = 0`` — e.g. the tangential partial-current trace slots where
        ``|Ω·n| = 0``). The pseudo-inverse is exact for the Hilbert adjoint:
        the null-space components carry zero ``⟨·,·⟩_G`` weight and are zero
        in any matvec output by construction. Applied
        to the domain after the transpose. For a strictly-positive metric
        (e.g. the angular quadrature weights ``w_n``) this is plain ``x/G``,
        so the spherical-harmonic adjoint path stays bit-identical.
        """

    @property
    def n_coordinates(self) -> int:
        r"""The length of the space's flat chart, :math:`\dim V = \prod` :attr:`shape`.

        A member's coordinates are an array of :attr:`shape`; their C-order
        ravel is a vector of :math:`\mathbb R^{n}` with this :math:`n`. A
        matrix realising a map :math:`V \to W` is
        ``(W.n_coordinates, V.n_coordinates)`` (:func:`admit_matrix`).
        """
        return int(np.prod(self.shape))

    @property
    @abstractmethod
    def has_zero(self) -> bool:
        r"""Whether :meth:`member` mints an element of this space."""

    @abstractmethod
    def tensor_summands(self) -> "Iterator[tuple[NDArray, TensorSpace]]":
        r"""The summands of this space that are not sums, each with the flat-chart indices it holds."""

    @property
    @abstractmethod
    def rank(self) -> int:
        r"""The dimension of :math:`V / \ker G`, on which this space's inner
        product is non-degenerate (numerics_untangling.md ruling 74): the
        element size when the metric is non-degenerate (or Euclidean), less
        when it has a kernel (the tangential trace slots, dead moment-head
        slots, a rank-deficient Parseval head). The adjoint is posed on the
        quotient, so its laws hold modulo the kernel. A direct sum adds its summands' ranks."""

    @abstractmethod
    def kernel_on(self, on: Any) -> Declaration:
        r"""The declared kernel of the form :meth:`apply_form_on` applies on the slots ``on``, on the flat C-order chart: the form's own (:attr:`~orpheus.numerics.metric.HilbertMetric.kernel`), so its
        dimension and its dead coordinates are read with no basis built. A direct sum places each summand's in the chart."""

    @abstractmethod
    def kernel_basis_on(self, on: Any) -> NDArray:
        r"""An orthonormal basis of the kernel of the form :meth:`apply_form_on` applies on the slots ``on``, ``(n, k)`` columns in the flat C-order chart; a slot outside ``on`` carries no
        form, so it has no kernel direction. A direct sum answers block-wise over the slots each summand holds."""

    def kernel_basis(self) -> NDArray:
        r"""An orthonormal basis of :math:`\ker G`, the ``(n, n − rank)`` columns
        in the flat C-order chart (:meth:`HilbertMetric.kernel_basis`; none on a
        Euclidean space): :meth:`kernel_basis_on` on every label."""
        return self.kernel_basis_on(self.factor_labels())

    @abstractmethod
    def member(self, coordinates: NDArray) -> Carrier:
        r"""The member whose coordinates are ``coordinates``: the inverse of the
        coordinate chart, so ``coordinates_of(member(c)) == c`` and
        ``member(c).space == self``.

        The class follows the space (#707 ruling R5): on a tensor space it is
        the class its carrier names, a :class:`Member` on a primal and a
        :class:`Covector` on the all-slot dual, the integrated data side. A direct sum
        mints the typed element its builder installed.
        """

    # ------------------------------------------------------------------
    # The two involutions
    # ------------------------------------------------------------------

    @abstractmethod
    def dual(self, on: Any = None) -> "FunctionSpace":
        r"""Return the dual space :math:`V^*`, the space of covectors on this one, or with ``on=`` a set of factor labels the flip of those factors only.

        :math:`V^*` has this space's coordinates and the inverse Riesz form
        :math:`G^{+}` as its metric (numerics_untangling.md ruling 26, issue
        #617), and it is a distinct space: ``V.dual() != V`` (ruling 75), so
        the composition guard refuses a covector where a vector is expected.
        A tensor space's dual flips the variance of every factor; a direct
        sum's is the sum of its summands' duals (biproduct duality,
        :meth:`_make_dual`).

        Memoised per space, since the dual is a function of the space alone:
        ``V.dual() is V.dual()``, and ``V.dual().dual() is V`` (the
        involution :math:`V^{**} = V`, by object identity). `[M]` the
        K2 gate counts the mints of one slab adjoint solve at two tolerances (3 and 5
        outer iterations): 8 in both (5 tensor spaces, 3 direct sums), one per
        distinct primal asked for, where each matvec rebuilds the dual arrows;
        before the memo one such solve minted 5 645 duals (10 965 at tight
        tolerances), S6a spec 2026-10-21.
        """

    @cached_property
    def _dual(self) -> "FunctionSpace":
        dual = self._make_dual()
        # The involution as object identity: the dual's own dual is this
        # space, seeded on the dual unless it already knows its dual.
        vars(dual).setdefault("_dual", self)
        return dual

    @abstractmethod
    def _make_dual(self) -> "FunctionSpace":
        r"""Build :math:`V^*` (called once per space, by :meth:`dual`)."""

    def _settled[C: FunctionSpace](self, candidate: C) -> C:
        r"""The space a derivation returns: ``self`` when ``candidate`` equals this space, the memoised all-slot dual when it equals that, ``candidate`` (built without a carrier) otherwise.

        The ONE place that says which derived spaces keep a carrier (the declared edge of :class:`CarrierSpec`, W3): both arms end their derivations here. ``self`` and its dual are
        of the candidate's arm whenever they equal it (the casts say so: equality is within an arm)."""
        if candidate == self:
            return cast(C, self)
        flipped = cast(C, self._dual)
        return flipped if candidate == flipped else candidate

    @abstractmethod
    def riesz(self, on: Any = None) -> "FunctionSpace":
        r"""The Riesz image: the chart of each factor flipped through its form, on every factor or with ``on=`` the factors with those labels (law L5, L6).

        Refused where a flipped slot is formless: a change of chart needs a form to pass through.
        """

    @abstractmethod
    def riesz_refusal(self, on: frozenset[str]) -> Optional[str]:
        r"""Why :meth:`riesz` refuses ``on`` (the reason, in words), or ``None`` where it does not: the question of "does a label identification apply here" as a VALUE, read from the space's own parse
        (:meth:`factor_labels_refusal`, :meth:`TensorSpace.formless_refusal`), so no refusal is caught out of ``riesz`` to be read."""


@final
@dataclass(frozen=True, eq=False, repr=False)
class TensorSpace(FunctionSpace):  # concept: space | role: arm | kind: space
    r"""The tensor space of factors :math:`V = F_1 \otimes \dots \otimes F_k`: one value of one type, for every product of slots.

    A slot is a :class:`~orpheus.numerics.factor.Factor`: an axis (the index set, its form and its origin), a variance (a function or a
    measure, a density or an integrated chart) and a subquotient :math:`S/K`. The space is its ordered tuple of factors, so ``of_axes(a, b)``
    puts ``a`` first, the shape is the concatenation of the axes' shapes, and the metric is the Kronecker product of the factors' forms in
    slot order (:meth:`flat_on`, :meth:`sharp_on`): the one place the order of the application is spelled. A slot whose form is
    :class:`~orpheus.numerics.metric.NoForm` (the energy slot of a flux) is refused by :meth:`flat_on`, :meth:`sharp_on`, :meth:`flat`, :meth:`inner_product` and :meth:`norm`
    (:meth:`formed_labels_in`), and passed by :meth:`apply_metric` and :meth:`apply_inverse_metric` as the canonical identification of weight one; the completion
    (:meth:`euclidean`) gives the slot the counting form, which is applied as a product with one.

    **The Klein action per slot.** :meth:`dual` flips the variance of every slot (kind and chart, and dualises the subquotient), :meth:`riesz`
    flips the chart only, and each takes ``on=`` a set of labels, so a space may be dual on one slot and primal on another: the two
    involutions commute and ``dual(on=L).dual(on=M) == dual(on=L ^ M)``. ``riesz`` is refused on a formless slot: a change of chart needs a
    form to pass through.

    **The member class** follows the space (issue #707): a member of ``V`` is a :class:`Member`, a member of ``V.dual()`` a :class:`Covector`
    (the data side). The pair is the space's :class:`CarrierSpec`, not part of its identity.

    **Constructors.** ``of_axes(*factors)`` takes factors, so every call states its variances; ``of_measure``, ``of_basis`` and ``declared``
    are one-factor constructors whose body is ``of_axes(Factor(axis, variance, Subquotient.whole(n)))``; ``a * b`` concatenates the slot
    lists; ``sub(*labels)`` is the sub-product on those labels in slot order, of which ``tail``, ``without_axis`` and the head read are calls.
    The labels are unique (``ValueError``), and the empty product is refused.

    Parameters
    ----------
    factors : tuple[Factor, ...]
        The slots, in order.
    carrier : CarrierSpec | None, keyword-only, default None
        The member classes; ``None`` is the default pair ``(Member, Covector)``.
    """

    factors: tuple[Factor, ...]
    carrier: Optional[CarrierSpec] = field(default=None, repr=False, compare=False, kw_only=True)

    def __post_init__(self) -> None:
        factors = tuple(self.factors)
        if not factors:
            raise ValueError("a tensor space needs at least one factor: the empty product has no index set")
        for f in factors:
            if not isinstance(f, Factor):
                raise TypeError(
                    f"a tensor space is built from Factors (state the variance of each slot), got {type(f).__name__}"
                )
        if self.carrier is not None and not isinstance(self.carrier, CarrierSpec):
            raise TypeError(f"carrier must be a CarrierSpec or None, got {type(self.carrier).__name__}")
        labels = [f.axis.label for f in factors]
        repeated = sorted({l for l in labels if labels.count(l) > 1})
        if repeated:
            raise ValueError(f"a tensor space has unique labels; {repeated} repeat in {labels}")
        object.__setattr__(self, "factors", factors)

    @cached_property
    def _shape(self) -> tuple[int, ...]:
        shape: tuple[int, ...] = ()
        for f in self.factors:
            shape = shape + f.axis.shape
        return shape

    @property
    def shape(self) -> tuple[int, ...]:
        r"""The concatenation of the factors' axes' shapes, in slot order."""
        return self._shape

    @cached_property
    def _name(self) -> str:
        readable = "*".join(f"{f.axis.label}{f.axis.shape}" for f in self.factors)
        return f"{readable}#{name_digest(self.factors)}"

    @property
    def name(self) -> str:
        r"""The factors' labels and shapes joined by ``*``, then the content digest of the factors."""
        return self._name

    def identity_key(self) -> tuple[Any, ...]:
        r"""The space is its ordered factors: ``("tensor", factors)``, so the variance, the subquotient and the slot order are identity."""
        return ("tensor", self.factors)

    # ------------------------------------------------------------------
    # Constructors
    # ------------------------------------------------------------------

    @classmethod
    def of_axes(cls, *factors: Factor) -> "TensorSpace":
        r"""The ordered product of ``factors``: the one composition. It takes :class:`Factor` s (an :class:`Axis` is a ``TypeError``)."""
        return cls(factors=tuple(factors))

    @classmethod
    def of_measure(cls, measure: "DiscreteMeasure", label: str, variance: VarianceArms) -> "TensorSpace":
        r"""The discrete :math:`L^2(\mu)` space a measure samples: one factor over :meth:`Axis.of_measure
        <orpheus.numerics.axis.Axis.of_measure>`, whole, in the stated variance."""
        axis = Axis.of_measure(measure, label)
        return cls.of_axes(Factor(axis, variance, Subquotient.whole(int(np.prod(axis.shape)))))

    @classmethod
    def of_basis(cls, basis: "Basis | TruncatedBasis", variance: VarianceArms) -> "TensorSpace":
        r"""The coefficient space a basis spans: one factor over :meth:`Axis.of_basis <orpheus.numerics.axis.Axis.of_basis>`, whole, in the
        stated variance."""
        axis = Axis.of_basis(basis)
        return cls.of_axes(Factor(axis, variance, Subquotient.whole(int(np.prod(axis.shape)))))

    @classmethod
    def declared(
        cls, name: str, shape: tuple[int, ...], variance: VarianceArms, *, form: DiagonalMetric | DenseMetric | NoForm | None = None,
    ) -> "TensorSpace":
        r"""The space of a declared index set no generating object minted: one nodal factor, whole, in the stated variance.

        ``form`` is the factor's form, stored by the axis (:meth:`Axis.on_finite_set`); ``None`` is the counting form over ``shape``.
        """
        axis = Axis.on_finite_set(name, tuple(int(d) for d in shape), form)
        return cls.of_axes(Factor(axis, variance, Subquotient.whole(int(np.prod(axis.shape)))))

    # ------------------------------------------------------------------
    # The slots
    # ------------------------------------------------------------------

    @property
    def labels(self) -> tuple[str, ...]:
        r"""The labels of the slots, in slot order."""
        return tuple(f.axis.label for f in self.factors)

    @property
    def axes(self) -> tuple[Axis, ...]:
        r"""The factors' axes, in slot order (a restricted axis is returned only where the space was built with one)."""
        return tuple(f.axis for f in self.factors)

    @property
    def formed_labels(self) -> tuple[str, ...]:
        r"""The labels of the slots that carry a form (every slot but the formless ones), in slot order."""
        return tuple(f.axis.label for f in self.factors if not isinstance(f.variance, FormlessVariance))

    def formless_refusal(self, labels: frozenset[str], verb: str) -> Optional[str]:
        r"""Why the slots ``labels`` cannot be passed through a form for ``verb`` (the reason, in words), or ``None``: a selected slot that carries no form. The one predicate and the one message of a
        selected formless slot, shared by :meth:`formed_labels_in` and :meth:`riesz_refusal`."""
        formless = [l for l in self.labels if l in labels and l not in self.formed_labels]
        if formless:
            return f"{verb} is not defined: the slots {formless} have no form; complete the formless slots with euclidean()"
        return None

    def riesz_refusal(self, on: frozenset[str]) -> Optional[str]:
        return self.factor_labels_refusal(on) or self.formless_refusal(on, "riesz")

    def formed_labels_in(self, on: Any, verb: str) -> frozenset[str]:
        r"""``on`` parsed as labels of slots this space holds (:meth:`~FunctionSpace.factor_labels_in`; ``None`` is every slot), each of which carries a form: the set, or one ``ValueError`` keyed on ``verb``.

        The one predicate and the one ``raise`` of a selected formless slot, shared by ``riesz``, :meth:`~orpheus.numerics.space.FunctionSpace.flat_on` and ``sharp_on``: a form is needed to pass a chart through and to be applied. The message
        begins ``<verb> is not defined: `` and ends ``complete the formless slots with euclidean()``.
        """
        labels = frozenset(self.labels) if on is None else self.factor_labels_in(on)
        refusal = self.formless_refusal(labels, verb)
        if refusal is not None:
            raise ValueError(refusal)
        return labels

    def _axis_index(self, label: str) -> int:
        labels = self.labels
        hits = [i for i, l in enumerate(labels) if l == label]
        if len(hits) != 1:
            raise ValueError(f"axis lookup: label {label!r} names {len(hits)} axes of {self!r} (have {list(labels)}) — need exactly one.")
        return hits[0]

    def position(self, label: str) -> int:
        r"""The slot index of the factor labeled ``label``."""
        return self._axis_index(label)

    def axis_index_of_coordinates(self, label: str) -> NDArray:
        r"""The index along the factor labeled ``label`` of every flat coordinate, in the flat chart's order (an integer array of ``n_coordinates``).

        The sibling of :meth:`~orpheus.numerics.coproduct_layout.CoproductLayout.axis_index` on a space: ``space.axis_index_of_coordinates("energy")`` is the
        group of each coordinate. The factor must span one array position (an energy axis does; a 2-D spatial factor has no single index).
        """
        positions = self.positions_spanned_by(self.sub(label))
        if len(positions) != 1:
            raise ValueError(f"axis_index_of_coordinates: the factor {label!r} of {self!r} spans {len(positions)} array positions, so it has no single index")
        (position,) = positions
        return _index_along(self.shape, position)

    def factor(self, label: str) -> Factor:
        r"""The factor labeled ``label``."""
        return self.factors[self._axis_index(label)]

    def axis(self, label: str) -> Axis:
        r"""The axis of the factor labeled ``label``: ``space.axis("energy").shape[0]`` is the group count."""
        return self.factor(label).axis

    def _again(self, factors: tuple[Factor, ...], carrier: Optional[CarrierSpec]) -> "TensorSpace":
        return TensorSpace(factors=factors, carrier=carrier)

    def with_axis(self, factor: Factor) -> "TensorSpace":
        r"""This product with ``factor`` appended last, every other factor unchanged. It takes a :class:`Factor`, so a variance is stated."""
        return self._again(self.factors + (factor,), self.carrier)

    def sub(self, *labels: str) -> "TensorSpace":
        r"""The sub-product on ``labels``, in slot order: the one verb of which ``tail``, ``without_axis`` and the head read are calls.

        An unknown label is a ``KeyError``, a label list not in slot order (or repeating a label, or empty) a ``ValueError``.
        """
        known = self.factor_labels_in(labels)
        positions = [self._axis_index(l) for l in labels]
        if not labels or positions != sorted(set(positions)) or len(known) != len(labels):
            raise ValueError(f"sub: the labels {list(labels)} are not a non-empty sub-product, in slot order, of {list(self.labels)}")
        return self._again(tuple(self.factors[i] for i in positions), self.carrier)

    def tail(self, k: int) -> "TensorSpace":
        r"""The tensor space of the last ``k`` factors, with their variances."""
        if isinstance(k, bool) or not isinstance(k, int) or not 1 <= k <= len(self.factors):
            raise ValueError(f"tail takes 1 <= k <= {len(self.factors)} (an int), got {k!r}")
        return self.sub(*self.labels[len(self.factors) - k:])

    def restricted_on(self, label: str, indices: tuple[int, ...]) -> "TensorSpace":
        r"""This product with the factor ``label`` replaced by its restriction to ``indices``: the axis cut by :meth:`Axis.restricted`,
        the subquotient whole, the variance the factor's own. The other factors and the slot order are unchanged.

        Raises
        ------
        ValueError
            From :meth:`Axis.restricted` on a bad index set or a non-rank-1 axis, and from :class:`Factor` when the kept indices meet
            the factor's kernel.
        """
        old = self.factor(label)
        kept = Factor(old.axis.restricted(indices), old.variance, Subquotient.whole(len(indices)))
        return self._again(tuple(kept if f.axis.label == label else f for f in self.factors), self.carrier)

    def without_axis(self, label: str) -> "TensorSpace":
        r"""The product of the OTHER factors, each keeping its variance, form and subquotient."""
        self._axis_index(label)
        return self.sub(*(l for l in self.labels if l != label))

    def __mul__(self, other: "FunctionSpace") -> "TensorSpace":
        r"""The product :math:`V \otimes W`: the concatenation of the slot lists, associative; ``NotImplemented`` against any operand that is not a tensor space.

        The product's carrier is the factors' when they agree and the default pair when they differ. A product whose carriers disagree is legitimate,
        a dual times a primal is a mixed tensor (4 of 1143 products measured, all in ``tests/gates/numerics/test_dual_metric.py``), so it does not
        raise: a mixed product takes the default carrier, and mints :class:`Member`. The ``isinstance`` test is the binary-operator
        protocol (``NotImplemented`` for any operand that is not a tensor space), which no space removes, so it is not a door of the arm question.
        """
        if not isinstance(other, TensorSpace):
            return NotImplemented
        return self._again(self.factors + other.factors, self.carrier if self.carrier == other.carrier else None)

    def positions_spanned_by(self, sub: "TensorSpace") -> tuple[int, ...]:
        r"""The array positions of this space that the factors of ``sub`` occupy, read by label.

        ``sub`` is a sub-product of this space's factors, in this space's order; an operator acting on it acts on this space as
        :math:`A \otimes I` on the other positions, and these are the positions :math:`A` acts on. A factor may span several array
        positions (a 2-D spatial mesh), so the answer is in array positions, not factor indices.
        """
        labels = sub.labels
        ordered = tuple(l for l in self.labels if l in labels)
        if ordered != labels:
            raise ValueError(
                f"positions_spanned_by: {sub!r} (axes {labels}) is not a sub-product, in order, of {self!r} (axes {self.labels})."
            )
        positions: list[int] = []
        dimension = 0
        for axis in self.axes:
            rank = len(axis.shape)
            if axis.label in labels:
                positions.extend(range(dimension, dimension + rank))
            dimension += rank
        return tuple(positions)

    @property
    def has_coordinate_cone(self) -> bool:
        return all(ax.kind is BasisKind.NODAL for ax in self.axes)

    @property
    def unit(self) -> NDArray:
        r"""The coordinates of the constant function :math:`1`: the tensor product of the axes' units, :math:`u = u_1 \otimes \dots \otimes u_k`
        (ones on a nodal axis, the carried unit on a modal one, which on a frame head is the moments :math:`\Phi^{\mathsf T} w`)."""
        unit = np.ones(())
        for ax in self.axes:
            unit = np.multiply.outer(unit, np.asarray(ax.unit))
        return unit.reshape(self.shape)

    @property
    def integral(self) -> Covector:
        r"""The tensor product of the factors' covectors of integration, in slot order, minted as a :class:`Covector` of the dual space."""
        values = np.ones(())
        for factor in self.factors:
            values = np.multiply.outer(values, factor.integration_covector())
        return Covector(values=values.reshape(self.shape), space=self.dual())

    # ------------------------------------------------------------------
    # The metric: the Kronecker product of the forms, in slot order
    # ------------------------------------------------------------------

    @cached_property
    def _metrics(self) -> dict[frozenset[str], FactoredMetric]:
        return {}

    @property
    def form_condition(self) -> float:
        r"""The condition of the form over the formed slots, the product over the dense factors (:attr:`~orpheus.numerics.metric.HilbertMetric.kappa`)."""
        return self._metric_on(frozenset(self.formed_labels)).kappa

    def _metric_on(self, labels: frozenset[str]) -> FactoredMetric:
        r"""The Kronecker product of the forms of the slots in ``labels``, in slot order; the other slots carry no form (``NoForm``)."""
        metric = self._metrics.get(labels)
        if metric is None:
            metric = FactoredMetric(tuple(
                (f.axis.shape, f.form if f.axis.label in labels else NoForm()) for f in self.factors
            ))
            self._metrics[labels] = metric
        return metric

    def flat_on(self, x: Any, labels: Any) -> Any:
        r"""The product of the forms of the slots in ``labels`` applied to ``x``, one slot at a time in slot order (2.4). A selected ``NoForm`` slot is refused (:meth:`formed_labels_in`).

        The one body of the forward walk: ``flat``, ``apply_metric`` and the pairing are calls of it (``integral`` is the tensor product of the factors' covectors of integration, not a call of it).
        ``x`` is COORDINATES (an array of the stored shape, or flat), on both arms: a typed element is refused (:func:`require_coordinates`), and its caller reads the coordinates through the space's membership verbs first.
        """
        require_coordinates(x, "flat_on")
        return self._metric_on(self.formed_labels_in(labels, "flat_on")).apply(x)

    def sharp_on(self, x: Any, labels: Any) -> Any:
        r"""The inverse of :meth:`flat_on`: the inverse faces of the forms of the slots in ``labels``, in slot order (the pseudo-inverse on a
        diagonal form). A selected ``NoForm`` slot is refused (:meth:`formed_labels_in`). ``x`` is COORDINATES, as in :meth:`flat_on`: a typed element is refused (:func:`require_coordinates`)."""
        require_coordinates(x, "sharp_on")
        return self._metric_on(self.formed_labels_in(labels, "sharp_on")).apply_inverse(x)

    @property
    def _whole_metric(self) -> HilbertMetric:
        r"""The metric over every slot: the Kronecker product of the factors' forms, in slot order."""
        return self._metric_on(frozenset(self.labels))

    def _admit(self, x: Any) -> Any:
        r"""The first step of the pairing: the coordinates of ``x`` as a member of this space (:meth:`coordinates_of`), asked once per argument."""
        return self.coordinates_of(x)

    def _pair(self, a: Any, b: Any) -> float:
        r"""The second step of the pairing: the contraction (:func:`contract`) of the forms of every slot applied to ``a`` (:meth:`flat_on`) with ``b``, two admitted coordinate vectors; no operand is admitted again."""
        return contract(self.flat_on(a, self.labels), b)

    @property
    def negative(self) -> int:
        r"""The number of negative directions of the whole metric (0 on a counting form)."""
        return self._whole_metric.negative

    def metric_diagonal(self) -> NDArray | None:
        r"""The diagonal of the whole metric over this space's coordinates, of :attr:`shape`, or ``None`` if it is not diagonal."""
        return self._whole_metric.diagonal(self.shape)

    @property
    def rank(self) -> int:
        r"""The dimension of :math:`V / \ker G`: the rank of the whole metric over :attr:`shape`."""
        return self._whole_metric.rank(self.shape)

    @property
    def has_zero(self) -> bool:
        r"""True: a tensor space always mints its member."""
        return True

    def tensor_summands(self) -> "Iterator[tuple[NDArray, TensorSpace]]":
        r"""This space, the one summand, with all its flat indices."""
        yield np.arange(self.n_coordinates), self

    def kernel_on(self, on: Any) -> Declaration:
        r"""The kernel of the Kronecker product of the forms of the slots ``on``, the others weight one."""
        return self._metric_on(self.factor_labels_in(on)).kernel

    def kernel_basis_on(self, on: Any) -> NDArray:
        r"""An orthonormal basis of :meth:`kernel_on`."""
        return self._metric_on(self.factor_labels_in(on)).kernel_basis(self.shape)

    def factor_labels(self) -> frozenset[str]:
        r"""The labels of the slots, as a set."""
        return frozenset(self.labels)

    def _chart_values(self, coordinates: NDArray) -> NDArray:
        """The coordinates as a float array of :attr:`shape` (flat or shaped)."""
        return np.asarray(coordinates, dtype=float).reshape(self.shape)

    def apply_metric(self, x: Any) -> Any:
        r"""The metric :math:`G x`: :meth:`apply_form_on` over the formed slots (the whole identification's lowering leg, one body with the label arm's); a formless slot is the canonical identification of weight one. The readers of ``V`` read the completion's form: they are those of ``V.euclidean()`` (:meth:`euclidean`)."""
        return self.apply_form_on(x, self.formed_labels)

    def apply_inverse_metric(self, x: Any) -> Any:
        r"""The pseudo-inverse metric :math:`G^{+} x`: :meth:`sharp_on` over the formed slots, on the leading coordinates; a formless slot is the canonical identification of weight one."""
        return self.sharp_on(self.leading_coordinates_of(x), self.formed_labels)

    # ------------------------------------------------------------------
    # The two involutions, per slot
    # ------------------------------------------------------------------

    def dual(self, on: Any = None) -> "TensorSpace":
        r"""The dual on the slots ``on`` (every slot by default): each of those factors dualised, the others unchanged.

        ``dual(on=L).dual(on=M) == dual(on=L ^ M)`` (law L4) and ``dual(on=all) is dual()``, memoised (so ``V.dual().dual() is V``);
        ``on=()`` is the space itself; an unknown label is a ``KeyError``.

        The member class follows the construction path, not the space's content (the declared boundary of :class:`CarrierSpec`, W3, issue
        #707). A flip that lands on the space itself or on its all-slot dual returns that memoised object, with its carrier; any other flip
        carries the default pair. Two measured consequences, both equal spaces minting different member classes: ``V.dual(on=[a]).dual(on=[b, c])``
        equals ``V.dual()`` and mints :class:`Member` where ``V.dual()`` mints :class:`Covector`; and ``X = W.dual()`` of such a ``W`` (equal to
        ``V.dual()``) equals ``V`` and mints :class:`Covector` where ``V`` mints :class:`Member`.
        """
        return self._flip(on, Factor.dual)

    def riesz(self, on: Any = None) -> "TensorSpace":
        r"""The Riesz image on the slots ``on`` (every slot by default): the chart of each flipped through its form (law L5).

        Refused, "riesz is not defined: ", where a slot of ``on`` is formless: a change of chart needs a form to pass through. The member class
        follows the factors, as for :meth:`dual`.
        """
        return self._flip(self.formed_labels_in(on, "riesz"), Factor.riesz)

    def _flip(self, on: Any, per_factor: Callable[[Factor], Factor]) -> "TensorSpace":
        r"""The one core of :meth:`dual` and :meth:`riesz`: ``per_factor`` on each slot of ``on``, the others unchanged, in the carrier that
        the resulting factors name (the space itself, its memoised all-slot dual, or the default pair)."""
        labels = frozenset(self.labels) if on is None else self.factor_labels_in(on)
        factors = tuple(per_factor(f) if f.axis.label in labels else f for f in self.factors)
        return self._settled(self._again(factors, None))

    def _make_dual(self) -> "TensorSpace":
        carrier = (self.carrier if self.carrier is not None else _DEFAULT_CARRIER).dual()
        return self._again(tuple(f.dual() for f in self.factors), carrier)

    def member(self, coordinates: NDArray) -> Any:
        r"""The member whose coordinates are ``coordinates``, of the class its carrier names (a :class:`Member` on a primal, a
        :class:`Covector` on the all-slot dual)."""
        carrier = self.carrier if self.carrier is not None else _DEFAULT_CARRIER
        return mint_element(carrier.member, self._chart_values(coordinates), self, "member mint")

    # ------------------------------------------------------------------
    # The completions
    # ------------------------------------------------------------------

    def completed(self, on: Any) -> "TensorSpace":
        r"""This space with the forms of the slots ``on`` replaced by the counting form: the one core of :meth:`euclidean` and :meth:`counting`.

        A replaced slot is the counting axis over the same shape, whole, and keeps its kind and chart (a formless slot takes the
        :class:`Variance` its :class:`FormlessVariance` implies); the counting form is applied by the walk, as a product with one.
        """
        labels = self.factor_labels_in(on)
        if not labels:
            return self
        return self._again(tuple(_counting_factor(f) if f.axis.label in labels else f for f in self.factors), self.carrier)

    def _make_euclidean(self) -> "TensorSpace":
        r"""The completion of the formless slots by the counting form (the energy slot); the angular and spatial forms are kept."""
        return self.completed(on=frozenset(l for l in self.labels if l not in self.formed_labels))

    def counting(self) -> "TensorSpace":
        r"""The completion of every slot by the counting form."""
        return self.completed(on=self.labels)

    def functions(self) -> "TensorSpace":
        r"""The space of nodal functions on the factors: :meth:`~orpheus.numerics.factor.Factor.functions` on every slot, through :meth:`_flip`."""
        return self._flip(None, Factor.functions)


def _counting_factor(f: Factor) -> Factor:
    r"""The slot ``f`` with its axis replaced by the counting axis over the same shape, whole, in the variance it had.

    A formless variance is re-stated as the literal :class:`Variance` it implies (the production-mint gate requires every mint to state its variance
    literally, so the map :attr:`FormlessVariance.kind` and :attr:`FormlessVariance.chart` define is written out here, not read).
    """
    shape = f.axis.shape
    axis = f.axis.with_form(DiagonalMetric.counting(shape))
    whole = Subquotient.whole(int(np.prod(shape)))
    if isinstance(f.variance, FormlessVariance):
        if f.variance is FormlessVariance.FUNCTION:
            return Factor(axis, Variance(Kind.FUNCTION, VarianceChart.DENSITY), whole)
        return Factor(axis, Variance(Kind.MEASURE, VarianceChart.INTEGRATED), whole)
    return Factor(axis, f.variance, whole)

# ---------------------------------------------------------------------------
# Pre-populated common-space factories
# ---------------------------------------------------------------------------
#
# These are *factory functions*, not module-level singletons, because
# the shape of an angular-flux space depends on the mesh dimensions —
# every solver instance carries its own (n_cells, n_ordinates, n_groups)
# triple. Factories give the caller named, well-typed construction
# sites without forcing premature commitment to a global instance.


def coordinate_space_of(shape: tuple[int, ...]) -> FunctionSpace:
    r"""The coordinate space :math:`\mathbb R^{\text{shape}}` (Euclidean): the chart of a shape, posed as a space by whoever means it.

    :func:`admit_matrix` poses an UNPOSED matrix carrier of a caller that declares none (the matrix inverse) on it, so a posed and an unposed
    carrier go through one :func:`act_on_flat_coordinates`; the operator builders of ``tests/_harness`` pose their test operators on it.
    A stored-ends operator (:class:`~orpheus.numerics.operator.StoredEndsOperator`) is never posed on it by the library.
    """
    return TensorSpace.declared(
        "R^" + "x".join(str(d) for d in shape), tuple(int(d) for d in shape), Variance(Kind.FUNCTION, VarianceChart.DENSITY),
    )


def act_on_flat_coordinates(
    source: FunctionSpace,
    target: FunctionSpace,
    x: Any,
    action: "Callable[[NDArray], NDArray]",
) -> NDArray:
    r"""A map :math:`V \to W` held as a matrix, acting on a member: ``x`` in, an element of ``target`` out.

    A matrix :math:`M` realises a linear map between two spaces in their flat
    charts (the C-order ravel of the coordinates, :attr:`FunctionSpace.n_coordinates`
    long). Acting on a member is three steps, and this is their one
    definition: parse ``x`` at ``source``'s ACTION verb
    (:meth:`FunctionSpace.leading_coordinates_of`, so a trailing payload
    :math:`P` rides through as :math:`M \otimes I_P`), ravel the leading axes
    into the chart, act, and return the result in ``target``'s shape. The
    result is an element of ``target`` because it takes ``target``'s exact
    shape (#683).

    A matrix carrier's transpose is the SAME call with the ends swapped,
    :math:`M^{\mathsf T}` from ``target`` to ``source``, so the forward and the
    transpose arm cannot disagree on which space each end is.
    """
    coordinates = np.asarray(source.leading_coordinates_of(x))
    payload = coordinates.shape[len(source.shape):]
    if not payload:
        return np.asarray(action(coordinates.reshape(source.n_coordinates))).reshape(target.shape)
    # The payload folds into ONE column axis: a matrix action is M @ X on an
    # (n, p) block, and a higher-rank block is not that (LAPACK's lu_solve
    # batches its leading axes, so an (n, p, q) block is solved wrongly).
    columns = coordinates.reshape(source.n_coordinates, int(np.prod(payload)))
    return np.asarray(action(columns)).reshape(tuple(target.shape) + payload)


def admit_matrix(
    shape: tuple[int, int],
    domain: "FunctionSpace | None",
    codomain: "FunctionSpace | None",
    *,
    owner: str,
    unposed: "tuple[tuple[int, ...], tuple[int, ...]] | None" = None,
) -> "tuple[FunctionSpace, FunctionSpace]":
    r"""Parse a matrix and its ends into the two charts it acts between, ``(source, target)``.

    The one admission of every carrier that holds a matrix. A matrix carrier
    is posed on both ends or on neither, as the adjoint is
    (:func:`~orpheus.numerics.operator.posed`):

    * **posed**: the charts are ``domain`` and ``codomain``, and the matrix
      must be ``(codomain.n_coordinates, domain.n_coordinates)``;
    * **unposed**: the charts are the coordinate spaces
      (:func:`coordinate_space_of`) of the ``unposed`` shapes the carrier
      declares, ``(source shape, target shape)``, by default the matrix's own
      :math:`\mathbb R^{\text{cols}}` and :math:`\mathbb R^{\text{rows}}`;
      the matrix must map one into the other.

    The charts are what :func:`act_on_flat_coordinates` acts between, and they
    are read off the same :attr:`FunctionSpace.n_coordinates`, so the
    admission and the action cannot disagree.

    Raises
    ------
    ValueError
        One end posed and the other not, or a matrix that does not map the
        source chart into the target chart.
    """
    if (domain is None) != (codomain is None):
        raise ValueError(
            f"{owner}: a matrix carrier is posed on both ends or on neither; got domain={domain!r}, "
            f"codomain={codomain!r}."
        )
    if domain is not None and codomain is not None:
        source, target = domain, codomain
    else:
        source_shape, target_shape = unposed if unposed is not None else ((shape[1],), (shape[0],))
        source, target = coordinate_space_of(source_shape), coordinate_space_of(target_shape)
    expected = (target.n_coordinates, source.n_coordinates)
    if tuple(shape) != expected:
        raise ValueError(
            f"{owner}: a {shape[0]}×{shape[1]} matrix does not map {source!r} into {target!r}, "
            f"which needs {expected[0]}×{expected[1]} (codomain.n_coordinates × domain.n_coordinates)."
        )
    return source, target


def factor_tail(width: int) -> tuple[int, ...]:
    r"""The shape suffix a factor of ``width`` coefficients adds to a composed space.

    ``()`` for a one-dimensional factor, ``(width,)`` otherwise. A
    one-dimensional factor is :math:`\mathbb R`, and
    :math:`V \otimes \mathbb R \cong V`, so composing with it leaves the space
    (and every buffer on it) unchanged: a cell-average closure's bulk and face
    buffers stay byte-identical to the moment-free ones (#240 D5b). The one rule
    behind every trailing spatial-moment axis, on cells and on faces alike.
    """
    return () if width == 1 else (width,)

