r"""Linear-operator algebra for matrix-free transport solvers.

The neutron transport eigenvalue problem and its fixed-source cousin
both reduce to compositions of a small set of linear operators acting
on a discrete flux distribution :math:`\psi`:

.. math::

    \Bigl(A - \sum_i g_i\Bigr)\,\psi \;=\; q
    \qquad \text{(fixed source)}

.. math::

    \Bigl(A - \sum_i g_i\Bigr)\,\psi \;=\; \tfrac{1}{k}\,F\,\psi
    \qquad \text{(eigenvalue)}

where :math:`A` is the INVERTIBLE resolvent operand and the
:math:`g_i` are the lagged coupling gains — for SN the binding is
:math:`A = L + C`, streaming plus collision, with gains
:math:`(S,\ B)`, the honest within-group operator :math:`L+C-S-B`;
the letter matters: project-wide, ``L`` names the STREAMING LEAF
(alone not invertible) and the invertible left-hand-side operand is
``A`` — :math:`S` is the scattering source operator, :math:`F` is the
fission source operator (never a gain in the eigenvalue posing: the
outer loop scales it by :math:`1/k`), and :math:`q` is an external
source (Trefethen & Bau 1997, §3.2 frame the matrix-free Krylov
view). For an SN sweep, an MoC
ray-tracer, a CP collision-probability matrix, or a diffusion BiCGSTAB
solve, the *outer* algebra is identical even though the *implementation*
of each operator differs by orders of magnitude in cost and structure.

This module installs the **algebra** as runtime-checkable Protocols.
Any object providing ``apply(x) -> Lx`` participates. Each further
ability is a per-axis THREE-LAYER surface (#226, Design C):

* a **predicate** (:attr:`~LinearOperator.is_invertible` /
  :attr:`~LinearOperator.is_adjointable`) — the runtime,
  instance-accurate truth, reading structure AND values (a
  zero-coefficient multiplier reports ``False``; a sum of two or more
  terms reports ``False``, its inverse being named by its split),
  recursive on composites;
* an **operator-returning method** (``inverse()`` / :attr:`~LinearOperator.H`)
  — the canonical act; ``.H`` lives on the base (one generic wrapper
  realization exists) and refuses EAGERLY (:class:`MissingAdjoint`),
  while ``inverse()`` lives per-class: a structurally-non-invertible
  type simply does not declare it (misuse is a *static* error), and a
  value-dependent type declares it and raises :class:`NotInvertible`;
* a **realization verb** (``solve`` / ``apply_transpose``) — present
  exactly where a native realization exists (the wrap-delegate family
  delegates through ``solve``; the composer transpose laws recurse
  through ``apply_transpose``), never as an exists-but-raises stub.

The checked bridges :func:`invertible` / :func:`adjointable` (PEP-647
``TypeGuard``) convert the runtime predicate into the static permission
at guarded call sites — you cannot obtain the permission without
executing the check. Composition mismatches still fail at COMPOSITION
time, never mid-iteration: the composers guard ``apply`` eagerly
(``TypeError``), ``.H`` gates at construction, and the value-dependent
``inverse()`` guards raise before any inverse object exists — so a
downstream :class:`scipy.sparse.linalg.LinearOperator` consumer never
silently hits a broken stub. Many transport operators have no
efficient inverse action — the scattering source S is never inverted
directly; the fission source F is rank-deficient — and their honest
surface is METHOD ABSENCE, not an advertising flag. See
:ref:`operator-algebra` for the full design rationale.
"""

from __future__ import annotations

import math
import weakref
from abc import ABCMeta, abstractmethod, update_abstractmethods
from collections.abc import Callable, Hashable, Iterable, Iterator
from dataclasses import dataclass, field
from enum import Enum
from functools import cached_property
from typing import (
    final,
    TYPE_CHECKING,
    Any,
    Callable,
    Final,
    Generic,
    Optional,
    Protocol,
    Self,
    TypeGuard,
    TypeVar,
    cast,
    runtime_checkable,
)

import numpy as np
from numpy.typing import NDArray

from orpheus.numerics.identification import WHOLE, Identification, NotIdentifiable, RieszPair
from orpheus.numerics.space import Covector, FunctionSpace
from orpheus.numerics.vector import Vector

if TYPE_CHECKING:
    from orpheus.numerics.functional import Functional


# ── Two-parameter operator typevars (#65 / P4.5) ──────────────────────
# The honest operator type is ``LinearOperator[Domain, Codomain]``:
# ``apply`` maps an input carrier ``Domain`` to a (possibly distinct)
# output carrier ``Codomain`` — the carrier's ``(Representation, Role)``
# grid cell IS the operator's ``(Domain, Codomain)`` (the double-category
# 1-morphism between cells; see :ref:`operator-algebra`). The names are
# spelled in full (NOT ``Din``/``Cout``) because ``Domain`` already reads
# as "in" and ``Codomain`` as "out" — the abbreviation said nothing.
#
# ONE invariant pair (#65): :class:`LinearOperator` is now a
# SINGLE base — a ``@runtime_checkable`` Protocol that ALSO carries the
# algebra dunders as default-method bodies — so there is no longer a
# separate variant read-Protocol and an invariant impl-Mixin to reconcile.
# ``Domain``/``Codomain`` are therefore **invariant**: the variance the old
# split needed never reached the leaves (every leaf inherits the one base
# and the static carrier collapses to ``Vector`` at the numerics layer, so
# co/contra-variance bought nothing — and a contravariant TypeVar cannot be
# passed to the invariant composer bases). PEP-696 default
# ``Codomain = Domain`` makes ``LinearOperator[V] ≡ LinearOperator[V, V]``,
# so the endomorphic majority — and every existing single-parameter
# subscript site — keeps one parameter. The native
# ``typing.TypeVar(default=…)`` requires-python ``>=3.13``.
Domain = TypeVar("Domain", bound=Vector)  # operator input carrier
Codomain = TypeVar("Codomain", bound=Vector, default=Domain)  # operator output carrier
D2 = TypeVar("D2", bound=Vector)  # __matmul__ other-operand domain
_Word = TypeVar("_Word")  # a term of the left fold (an operator, narrowed or not)

__all__ = [
    "LinearOperator",
    "StoredEndsOperator",
    "ZeroMorphism",
    "ZeroOperator",
    "SupportsInverse",
    "SupportsAdjoint",
    "SupportsTransposeSolve",
    "NotInvertible",
    "MissingAdjoint",
    "invertible",
    "adjointable",
    "transpose_invertible",
    "posed",
    "bound_ends",
    "pullback_covector",
    "integral_pullback_covector",
    "IncompatibleOperatorComposition",
    "MatrixTooLarge",
    "InverseWrapMixin",
    "OperatorSum",
    "OperatorProduct",
    "linear_combination",
    "composition",
    "FusedAtom",
    "AdjointOperator",
    "adjoint_refusal",
    "DescentVerdict",
    "descent_verdict",
    "NotIdentifiable",
    "UnmetIdentification",
    "Unbound",
    "RieszLeg",
    "CanonicalMap",
    "IdentityOperator",
    "PointwiseOperator",
    "TensorProductOperator",
]


def _agreed_space(
    ops: tuple, role: str, owner: str,
) -> Optional["FunctionSpace"]:
    r"""The space a COMMUTATIVE composite's operands agree on, or ``None``.

    The two composites whose operands commute — the sum :math:`A + B` and the
    tensor product :math:`A \otimes B` on disjoint axes — cannot resolve their
    spaces BY POSITION, because position is not part of their identity: if
    ``(A & B).domain`` were ``ops[0].domain``, the derived space of an
    order-INDEPENDENT operator would be order-DEPENDENT, contradicting the
    type's own defining law. So they resolve by **agreement** instead, and this
    is that law, written once:

    * every operand that declares the space must declare the SAME one, else
      the composite is ill-posed and this raises;
    * an operand that declares nothing contributes nothing — silence is not
      disagreement (the module-wide ``None`` semantics: spaces are optional
      while the tree migrates, and a skipped check is never a failed one);
    * all silent ⟹ ``None``, the composite is unbound like its operands.

    Contrast :class:`OperatorProduct`, the one NON-commutative composite:
    ``A @ B`` genuinely maps ``B.domain → A.codomain``, so it resolves by
    position and an unbound factor there poisons that end. The law follows the
    algebra in both cases.

    ⚠ **Why agreement is enough, and where it would stop being enough.** A
    factor's binding in this module is a WHOLE-space binding, not a per-leg
    one: a :class:`~orpheus.numerics.elementary_operators.PermutationOperator` with ``axis=0`` acting on a
    ``(4, 3)`` trace declares ``domain.shape == (4, 3)`` — both axes — because
    it broadcasts on the rest. So the factors of a tensor product are not
    describing separate legs to be multiplied together; each bound factor is
    describing the WHOLE space, and at most one of them can be non-trivial.
    Should genuine per-leg bindings ever arrive (an energy-dependent group
    kernel bound on its own axis), agreement becomes the wrong law and a
    product-space constructor is what has to be built — which is what the
    docstrings on the two tensor-product classes say, rather than silently
    picking one leg.

    ⚠ **The message keeps the phrase** ``equal <role>s`` **deliberately.** It
    predates this helper (it was :class:`OperatorSum`'s own inline wording) and
    two gates in ``tests/gates/sn/operators/test_typed_residual_evaluation.py`` pin it
    as the provenance marker that says *this* guard fired and not some
    incidental raise elsewhere. ``owner`` is prefixed so the marker still
    identifies WHICH composite refused now that the law is shared.
    """
    declared = [
        (op, space)
        for op in ops
        if (space := getattr(op, role, None)) is not None
    ]
    if not declared:
        return None
    first_op, agreed = declared[0]
    for op, space in declared[1:]:
        if space != agreed:
            raise IncompatibleOperatorComposition(
                f"{owner} requires equal {role}s; "
                f"{type(first_op).__name__} declares {agreed!r} while "
                f"{type(op).__name__} declares {space!r}."
            )
    return agreed


class _Identity:  # concept: compose | role: part | kind: element
    r"""An operator compared by OBJECT IDENTITY, never by its own ``__eq__``.

    The free vector space is the free vector space on operator OBJECTS (ruling
    23, design D2): two separately built ``L`` stay two terms, because whether
    two different objects are the same operator is a question the algebra
    cannot answer. Keying on this wrapper is what keeps an atom's ``__eq__``
    out of the algebra — so an atom with ``__hash__ = None`` (the mutable
    dataclass ``StreamingOperator``) sums, compares and collects like any
    other.
    """

    __slots__ = ("operator",)

    def __init__(self, operator: object) -> None:
        self.operator = operator

    def __eq__(self, other: object) -> bool:
        return isinstance(other, _Identity) and other.operator is self.operator

    def __hash__(self) -> int:
        return id(self.operator)


def _algebra_key(op: object) -> Hashable:
    r"""The key by which the algebra collects and compares ``op``.

    An atom is keyed by its identity (:class:`_Identity`). A formal arrow (the
    adjoint, the dual, the inverse) is keyed by its kind and its inner's key (an adjoint also by the identification it is relative to: ``("adjoint", relative_to, key(inner))``),
    so ``A.H == A.H`` across two builds although each ``.H`` mints a fresh
    wrapper (ruling 53's spec, Q5; memoisation was rejected). A combination
    or a word is keyed by its structure, and a Riesz leg by its Riesz pair. The keyed classes are exactly the
    :class:`_KeyedEquality` ones, each declaring its key; every other operator,
    nominal or structural, is an atom.
    """
    return op._algebra_key() if isinstance(op, _KeyedEquality) else _Identity(op)


class _KeyedEquality:  # concept: value | role: twin | kind: element
    r"""Equality and hashing by :func:`_algebra_key` — the formal objects.

    Mixed into the classes whose identity is their structure: the
    combination, the word, the three formal arrows and the Riesz leg. Any
    other atom inherits ``object``'s identity equality, which is the same relation the key reads.
    """

    __slots__ = ()

    @abstractmethod
    def _algebra_key(self) -> Hashable:
        """The structural key: the kind, and the keys of the parts."""

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, _KeyedEquality):
            return NotImplemented
        return _algebra_key(self) == _algebra_key(other)

    def __hash__(self) -> int:
        return hash(_algebra_key(self))


class NotInvertible(TypeError):  # concept: inverse | role: annex | kind: record
    r"""Asked for the inverse of an operator that cannot produce one.

    The INVERSE-axis refusal: raised **eagerly** by
    :meth:`inverse` overrides (and the inverse-family constructors) when
    the operator's :attr:`~LinearOperator.is_invertible` is ``False`` —
    the VALUE-dependent arm of the two-kinds split. A zero-coefficient
    :class:`~orpheus.numerics.elementary_operators.DiagonalOperator`, a sum of two or more terms
    (whose inverse is named by its split), a product with a singular factor: the TYPE supports
    inversion, this INSTANCE refuses, at construction of the inverse and
    never mid-iteration. (The STRUCTURAL arm — :class:`~orpheus.numerics.operator.ZeroOperator`,
    masks, source dyads, for which no inverse exists mathematically —
    does not declare :meth:`inverse` at all, so misuse there is a
    *static* error, not this exception.) ``TypeError`` parentage carries
    the retired ``MissingCapability``'s public contract forward — no
    ``except`` clause written against the old gate changes meaning.
    """


class MissingAdjoint(TypeError):  # concept: adjoint | role: annex | kind: record
    r"""Asked for the Hilbert adjoint of an operator that has none.

    The ADJOINT-axis refusal: raised **eagerly**
    by :meth:`LinearOperator.adjoint` / :attr:`LinearOperator.H` when
    :attr:`~LinearOperator.is_adjointable` is ``False`` — at wrapper
    CONSTRUCTION, never lazily at the first ``.apply`` (the pre-carve
    behaviour). Also the refusal of the raw-transpose realization verb
    (``apply_transpose``) on composites whose operands cannot all
    transpose. ``TypeError`` parentage mirrors :class:`NotInvertible`.
    """


class IncompatibleOperatorComposition(ValueError):  # concept: compose | role: annex | kind: record
    """A composition's operands carry incompatible function spaces.

    Raised at composition time when two operators with declared
    :attr:`domain`/:attr:`codomain` carry shapes that cannot be combined
    (Sum: ``a.domain != b.domain`` or ``a.codomain != b.codomain``;
    Product ``A @ B``: ``A.domain != B.codomain``). The check is
    skipped when either operand has ``None`` for its domain or codomain
    — backward-compatible with operators predating Issue 9.6 that
    carry no function-space metadata.
    """


class MatrixTooLarge(RuntimeError):  # concept: ends | role: annex | kind: record
    r"""A :meth:`LinearOperator.as_matrix` materialization exceeds its size gate.

    A **resource effect on a TOTAL functor**: every
    linear operator on a finite-dimensional space *has* a matrix — the
    functor ``Op → Mat`` is total — but materializing it commits
    :math:`O(n^2)` memory and :math:`n` applications, which this
    environment may refuse. That is why this is a ``RuntimeError``
    (a refused resource commitment), NOT a ``TypeError``/``ValueError``
    (the request is neither ill-typed nor ill-valued), and why there is
    deliberately NO ``is_materializable`` predicate alongside
    :attr:`LinearOperator.is_invertible` / ``is_adjointable``: those are
    *structural restriction* predicates (they read the operator's
    structure and values), whereas the size gate is a pure resource
    precheck that reads nothing but a dimension. Callers that want the
    fallback pattern write ``try: A.as_matrix() except MatrixTooLarge:
    <iterative path>`` — or raise the per-call ``max_dimension``.
    """


def _check_dimension(
    op: "LinearOperator", shape: tuple[int, ...], max_dimension: int,
) -> None:
    r"""Refuse a densification whose basis dimension exceeds ``max_dimension``.

    The one size gate of every densification of ``op``, whichever algorithm
    computes it (:meth:`LinearOperator.as_matrix` by probing,
    :func:`~orpheus.numerics.assembled_operator.dense` by assembly).
    """
    n = int(np.prod(shape)) if shape else 1
    if n > max_dimension:
        raise MatrixTooLarge(
            f"densifying {type(op).__name__}: basis dimension "
            f"{n} (= prod{shape}) exceeds max_dimension="
            f"{max_dimension}. A dense matrix would commit ~"
            f"{8 * n * n / 1e6:.0f} MB. Raise max_dimension= if this "
            f"size is intended, or keep the operator matrix-free."
        )


def _resolve_basis_shape(
    op: "LinearOperator",
    basis_shape: "tuple[int, ...] | None",
) -> tuple[int, ...]:
    r"""Resolve the basis shape a materialization iterates over.

    The SINGLE SOURCE for the resolution rule shared by
    :meth:`LinearOperator.as_matrix` and the eager
    :class:`~orpheus.numerics.matrix_inverse_operator.MatrixInverseOperator`
    constructor (which must know the resolved shape to reshape solutions
    back into carriers): an explicit ``basis_shape`` wins; otherwise the
    operator's own :attr:`~LinearOperator.domain` supplies its ``shape``;
    an operator with neither is un-materializable *as posed* and the
    caller is told both remedies.
    """
    if basis_shape is not None:
        return tuple(int(d) for d in basis_shape)
    domain = op.domain
    if domain is None:
        raise ValueError(
            f"as_matrix on {type(op).__name__}: the operator carries no "
            f"domain FunctionSpace, so the basis shape cannot be derived. "
            f"Either construct the operator with a space, or pass an "
            f"explicit basis_shape= (the element shape apply consumes, "
            f"e.g. (ng, 1) for an infinite-medium group operator)."
        )
    return tuple(domain.shape)


@runtime_checkable
class LinearOperator(Protocol[Domain, Codomain]):  # concept: ends | role: weld | kind: morphism.operator | welded: ends, compose, adjoint, transpose, otensor
    r"""Contract for a matrix-free linear operator on a flux vector.

    Any object exposing :meth:`apply` participates. The further
    abilities are per-axis structural surfaces (the module docstring's
    three layers): the recursive predicates
    :attr:`is_invertible`/:attr:`is_adjointable` are the runtime truth,
    ``inverse()``/:attr:`H` the operator-returning acts, and
    ``solve``/``apply_transpose`` the per-class realization verbs —
    declared exactly where a native realization exists, never as
    stubs. There is no capability registry to keep in sync: the single
    source of truth for what an operator can do is the operator's own
    structure and values, read through the predicates.

    The two composites are wired through the dunders: ``+``, ``-``, unary
    ``-``, ``α *`` and ``/ α`` mint the formal linear combination
    (:func:`linear_combination`, an :class:`OperatorSum`), and ``@`` the
    flattened word (:func:`composition`, an :class:`OperatorProduct`), so the
    typical algebra of the Boltzmann transport equation,
    :math:`(L + C - S - B)`, can be built with the natural Python syntax.
    The composites derive their predicates recursively per the closure
    laws documented in :ref:`operator-algebra`.

    Notes
    -----
    Shape and dtype are deliberately not part of the protocol. numpy
    duck-typing (broadcasting + dtype promotion) handles them at
    ``apply`` call time. Imposing a static shape would forbid operators
    whose action shape depends on the input (a multi-group transport
    sweep can output a different layout than its input vector). If a
    consumer needs shape information, it can probe ``op.apply(x)`` on a
    known-size probe vector once at setup.
    """

    @property
    @abstractmethod
    def domain(self) -> Optional["FunctionSpace"]:
        """The function space this operator consumes — DEMANDED of every
        subclass (the S4-amendment, 2026-08-22: an operator is not an
        operator without its two spaces, and this base no longer supplies
        a silent ``None`` default an implementer can inherit unawares).

        Every class must ANSWER, in one of four ways:

        * **bind** — return a space stored/threaded at construction (the
          :class:`~orpheus.transport.operators.fission.FissionOperator`
          precedent: space MANDATORY, non-Optional return);
        * **derive** — compute it from operands/held data (the
          composites' agreement/position laws, :class:`InverseWrapMixin`'s
          swap, a mesh-holding leaf reading its mesh's space);
        * **the pointwise law** — the members of :class:`PointwiseOperator`
          that name no space (a field built without one) answer ``None``
          BY LAW; an unplaced :class:`CanonicalMap` answers ``None`` until a
          neighbour or :meth:`CanonicalMap.placed_on` gives it ends;
        * **a documented Optional** — an explicit override returning
          ``FunctionSpace | None`` whose docstring names the campaign
          that owns its mandatory flip. ⛔ This arm is EMPTY since CS4c
          step 6 item 6.4 (2026-09-07): S/C/iso flipped at CS4c K2b /
          steps 2–5 (``BoundOperator``'s mandatory kw-only ends), L and
          the three boundary leaves at item 6.4 — the last documented
          Optionals in the tree. It stays listed so a future leaf that
          reaches for it knows the answer is "bind or derive", never a
          new Optional.

        The post-flip law: a BOUND leaf's ends are never ``None`` — only
        the pointwise-law members answer ``None``, BY LAW. What was never
        legal is SILENCE.
        """
        ...

    @property
    @abstractmethod
    def codomain(self) -> Optional["FunctionSpace"]:
        """The function space this operator produces — DEMANDED of every
        subclass. See :attr:`domain` for the four legitimate answers and
        the Optional-until-terminal semantics.
        """
        ...

    # ------------------------------------------------------------------
    # Per-axis structural predicates (#226 inverse-as-operator carve).
    # Each is the RUNTIME advertisement for one operator-returning
    # method (:meth:`inverse` / :meth:`H`); the propagation LAW lives in
    # the composer method bodies, and these predicates compute the
    # matching "does it work?" answer recursively from the operands —
    # never a cached registry that can drift. The static bridges are
    # :func:`invertible` / :func:`adjointable` (narrowing to
    # :class:`SupportsInverse` / :class:`SupportsAdjoint`).
    # ------------------------------------------------------------------

    @property
    def is_invertible(self) -> bool:
        r"""Whether this operator can produce its inverse OPERATOR (:meth:`inverse`).

        The RUNTIME, instance-accurate predicate. Unlike
        ``isinstance(op, SupportsInverse)`` — which
        sees only class-level method presence — this property reads the
        operator's actual structure and values, so it correctly reports a
        one-term combination :math:`cA` as invertible exactly when :math:`A`
        is, a sum of two or more terms as non-invertible, and a
        zero-coefficient
        :class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`
        as singular (``min|f| = 0``). Composites derive it recursively from
        their operands; the default is ``False`` — an operator is
        invertible only by explicit override.

        On an end whose metric has a kernel the predicate reads invertibility on the quotient by that kernel
        (:attr:`is_injective` is the statement about the space itself). It never says "bijection": a composite binding whose whole trace kernel goes to zero answers ``True``. It is a
        flag that APPLIES on an adjoint: :attr:`AdjointOperator.is_invertible` may apply the inner and its inverse to judge their descent.
        """
        return False

    @property
    def is_injective(self) -> bool:
        r"""Whether this operator kills no vector of its domain, proven by the operator's own structure: ``False`` unless a class says so.

        Read where a metric has a kernel, where :attr:`is_invertible` speaks of the quotient and cannot answer it.
        """
        return False

    def descends_by_law(self, identification: Identification) -> "Optional[DescentVerdict]":
        r"""What this operator's own structure proves about its descent relative to ``identification``, or ``None`` where no law speaks.

        ``A : V → W`` descends iff ``P_W A (I − P_V) = 0`` (:class:`DescentVerdict`). A class that can prove the answer from its own structure overrides this; a composite law reads its
        parts through :func:`descent_proof` alone, so a law composes over laws and never over a measurement. ``None`` here, and :func:`descent_verdict` decides by application.
        """
        return None

    def inverse_descends_by_law(self, identification: Identification) -> "Optional[DescentVerdict]":
        r"""Does the inverse of this operator, where it has one, descend by a law: stated by the operator whose inverse it is, read on that operator alone, so that no law builds an inverse or applies.

        The base states what injectivity alone gives, read through the kernel dimensions (:func:`injective_inverse_descends`), and ``None`` for an operator not proven injective (:attr:`is_injective`); a class whose
        inverse is known from its structure states its own. It is not :attr:`is_invertible`: it says nothing about whether an inverse exists, and speaks only where one does. Its readers go through
        :func:`inverse_descent_proof`, which answers first what needs no statement: a metric-free operator, and a codomain whose form has no kernel.
        """
        return injective_inverse_descends(self, identification) if self.is_injective else None

    def dual_descends_by_law(self, identification: Identification) -> "Optional[DescentVerdict]":
        r"""The law of this operator's DUAL, ``identification`` read on the dual's own ends, or ``None``.

        A second fact beside :meth:`descends_by_law`: the operator descends iff its columns on the domain's kernel land in the codomain's, the dual iff the operator's rows on the codomain's kernel vanish off
        the domain's, and neither gives the other.
        """
        return None

    @property
    def operands(self) -> "tuple[LinearOperator, ...]":
        r"""The operators this one holds as its parts; ``()`` on a leaf.

        The ONE walk over parts: every structural fold reads it (the placement's, the metric-free adjoint's, the promise to a tolerance), so a class that holds an operator states it here. The exception is a class
        whose held operators are declared with a type to which no class that states this member can be assigned (leaf-like realized arrays and bindings): it has no part a fold could read, and the test suite pins each such class by name.
        """
        return ()

    @property
    def promises_to_tolerance(self) -> bool:
        r"""Whether this operator, or one of its parts, computes its action only to a stated tolerance, so that no exact test of the action can be read."""
        return any(part.promises_to_tolerance for part in self.operands)

    @property
    def is_adjointable(self) -> bool:
        r"""Whether this operator realises its Euclidean transpose (``apply_transpose``, :meth:`dual`).

        The RUNTIME predicate for the transpose axis: ``True`` iff
        ``apply_transpose`` runs on every input of this instance, so
        :meth:`dual` constructs and applies. The Hilbert adjoint
        :attr:`H` = ``♯ ∘ dual ∘ ♭`` needs a second fact, that both ends'
        metrics give Riesz legs (:func:`posed`): ``.H`` exists iff both hold,
        and refuses with :class:`MissingAdjoint` otherwise (`[M]`
        2026-10-18, ``tests/gates/test_adjointability_is_honest.py``,
        which pins both directions). The
        transpose-of-a-sum law :math:`(A+B)^{\mathsf T} = A^{\mathsf T} +
        B^{\mathsf T}` is realised in the composer method bodies; this
        predicate is the matching *advertisement* —
        ``(A+B).is_adjointable == A.is_adjointable and B.is_adjointable`` —
        structurally computed rather than cached in a string set. Default
        ``False``; an operator with a working ``apply_transpose`` overrides.
        """
        return False

    @property
    def is_transpose_invertible(self) -> bool:
        r"""Whether this forward realises its TRANSPOSED solve :math:`(A^{\mathsf T})^{-1}`.

        The third capability of a forward, beside :attr:`is_invertible`
        (``solve``) and :attr:`is_adjointable` (``apply_transpose``):
        ``True`` iff ``solve_transpose`` exists AND runs on every input of
        this instance. It is the capability the inverse's adjoint needs, by
        the law :math:`(A^{-1})^{\mathsf T} = (A^{\mathsf T})^{-1}`: an
        inverse object is adjointable iff its forward is transpose-invertible
        (:class:`InverseOperator`, the SN sweep, the coupled substitution all
        read this one predicate). Neither of the other two flags answers it:
        before #616 a multi-D ``(L+C)`` transposed its action but not its sweep
        (a Gauss–Seidel ``(L+C) − B_lower`` still does, #681), and a
        ``callable(solve_transpose)`` test passes a method that raises (`[M]`
        2026-10-18, ``tests/gates/test_adjointability_is_honest.py``).
        Default ``False``; a forward with a working ``solve_transpose``
        overrides. Three composites derive it: :class:`OperatorProduct`
        through each factor's inverse OBJECT (whether it transposes, so a
        scaled or permuted factor qualifies though it has no transposed
        solve of its own), :class:`~orpheus.numerics.coupled_system.CoupledOperator`
        from its diagonal blocks' own transposed solves (the substitution
        calls ``block.solve_transpose``), and the inverse family
        (:class:`InverseWrapMixin`) from its forward's transpose. A sum has
        none: its inverse is a Green, whose transpose is the Green of the
        dual sum. A one-term combination :math:`cA` has none either; a native
        one is owed when a scaled block first sits on a coupled grid's
        diagonal.
        """
        return False

    @property
    def is_metric_free_adjoint(self) -> bool:
        r"""Whether this operator's Hilbert adjoint needs NO metric — i.e.
        it equals its own Euclidean transpose under EVERY inner product.

        ``True`` on the canonical maps (the identity and the zero,
        :class:`CanonicalMap`), which commute with every metric, and
        on the bound classes whose adjoint is a metric-free law
        (:class:`ZeroMorphism`'s swapped zero); composites derive it
        recursively (the module's predicate discipline — computed from
        operands, never cached). A field multiplier is NOT metric-free: it
        commutes only with diagonal metrics (issue #625). The adjoint door
        reads this: an UNBOUND operator may take ``.H`` iff this is
        ``True``, because then and only then is the transpose the honest
        answer rather than the R2 hazard. Default ``False``.
        """
        return False

    @property
    def is_assemblable(self) -> bool:
        r"""Whether this operator emits its own sparse matrix.

        The ASSEMBLY axis, the third structural surface beside
        :attr:`is_invertible` and :attr:`is_adjointable`: ``True`` iff a
        structural ``(row, col, value)`` emission of this operator exists
        (the stencil-assembly third consumption mode of the per-cell
        closure algebra). Composites derive it from their parts: a sum or a
        word emits iff every term or factor does. The default is ``False``:
        an operator emits only by explicit override, and the probing
        :meth:`as_matrix` stays the total representation for everything
        else. The emission itself and its laws live downstream
        (:func:`~orpheus.numerics.assembled_operator.assemble`, ruling 24);
        this module states only the flag.
        """
        return False

    def apply(self, x: Domain, /) -> Codomain:
        r"""Return :math:`L\,x`.

        Mandatory. Every concrete :class:`LinearOperator` must implement
        this (the body here is the Protocol contract stub); the
        composers guard its presence eagerly at composition time.

        The two type variables express the operator honestly: ``apply``
        maps an input carrier :data:`Domain` to a (possibly distinct)
        output carrier :data:`Codomain`. The endomorphic majority (``C``,
        the loss solve, the flat ``np.ndarray`` of the scipy
        serialization boundary) is the special case ``Codomain == Domain``,
        spelled with a single parameter via the PEP-696 default
        (``LinearOperator[V] ≡ LinearOperator[V, V]``); the
        source-producing operators ``S``/``F`` are the genuine
        ``Codomain ≠ Domain`` case (flux carrier → source/sink carrier).
        """
        ...

    # ------------------------------------------------------------------
    # Algebra dunders — default-method bodies (#65)
    #
    # These carry real bodies ON this Protocol, so an explicit subclass
    # ``class Foo(LinearOperator[A, B])`` inherits BOTH the ``apply``
    # contract AND the natural Python algebra (``+``, ``-``, ``*`` scalar,
    # ``@`` composition) with no separate mixin. The dunders delegate to
    # the composer constructors, which enforce the capability-closure laws.
    # ------------------------------------------------------------------

    def __add__(self, other: "LinearOperator[Domain, Codomain]") -> "LinearOperator[Domain, Codomain]":
        if _is_scalar(other):
            return NotImplemented
        return linear_combination(((1.0, self), (1.0, other)))

    def __radd__(self, other: "LinearOperator[Domain, Codomain]") -> "LinearOperator[Domain, Codomain]":
        # The scalar 0 is the zero of ``sum(operators)``'s start value: absorbed.
        if _is_scalar(other):
            return self if other == 0 else NotImplemented
        return linear_combination(((1.0, other), (1.0, self)))

    def __sub__(self, other: "LinearOperator[Domain, Codomain]") -> "LinearOperator[Domain, Codomain]":
        if _is_scalar(other):
            return NotImplemented
        return linear_combination(((1.0, self), (-1.0, other)))

    def __rsub__(self, other: "LinearOperator[Domain, Codomain]") -> "LinearOperator[Domain, Codomain]":
        if _is_scalar(other):
            return NotImplemented
        return linear_combination(((1.0, other), (-1.0, self)))

    def __mul__(self, other: float) -> "LinearOperator[Domain, Codomain]":
        if not _is_scalar(other):
            return NotImplemented
        return linear_combination(((float(other), self),))

    def __rmul__(self, other: float) -> "LinearOperator[Domain, Codomain]":
        return self.__mul__(other)

    def __neg__(self) -> "LinearOperator[Domain, Codomain]":
        r"""Unary minus: :math:`-A`, the one-term combination :math:`(-1)A`."""
        return linear_combination(((-1.0, self),))

    def __truediv__(self, scalar: float) -> "LinearOperator[Domain, Codomain]":
        r"""Scalar division: ``A / α`` is ``(1/α) * A``.

        Reads more naturally than the reciprocal-multiply form
        ``(1.0 / α) * A`` — eigenvalue/Krylov normalisation
        (``F / k_eff``), homogenisation averages. Division by zero raises
        :class:`ZeroDivisionError` per the standard Python convention.
        """
        if not _is_scalar(scalar):
            return NotImplemented
        return linear_combination(((1.0 / float(scalar), self),))

    def __matmul__(self, other: "LinearOperator[D2, Domain]") -> "LinearOperator[D2, Codomain]":
        # ``self`` (Domain → Codomain) ∘ ``other`` (D2 → Domain) is D2 → Codomain.
        return composition(self, other)

    def __and__(self, other: "LinearOperator[Domain]") -> "TensorProductOperator":
        r"""Return :math:`A \otimes B` — the per-axis tensor-product operator.

        For two operators acting on independent tensor axes, ``A & B``
        produces the operator whose action is "apply A on its axis, apply
        B on its axis" (sequentially; commutative because axes are
        disjoint). See
        ``docs/theory/foundations/operator_tensor_network.rst §tensor-network-decomposition``.

        If either operand is already a :class:`TensorProductOperator`,
        the result is flattened so ``(A & B) & C`` and ``A & (B & C)``
        produce the same instance ``TensorProductOperator((A, B, C))``.
        """
        return TensorProductOperator._build(self, other)

    def __rand__(self, other: "LinearOperator[Domain]") -> "TensorProductOperator":
        return TensorProductOperator._build(other, self)

    def __call__(self, *args, **kwargs):
        """Alias for :meth:`apply`. Lets user code write ``A(x)``.

        Accepts ``*args, **kwargs`` so any multi-argument ``apply``
        composes ergonomically (``op(x, y)`` reads as math); the generic
        forwarding is retained for future multi-argument operators.
        """
        return self.apply(*args, **kwargs)

    def __pow__(
        self: "LinearOperator[Domain, Domain]", n: int,
    ) -> "LinearOperator[Domain, Domain]":
        r"""Return :math:`A^n` for non-negative integer ``n``.

        Only an *endomorphic* operator is powerable (``A @ A`` requires
        ``A``'s codomain to equal its domain) — the precondition lives in
        the ``self`` annotation, so ``S**2`` on a flux→source ``S`` is a
        call-site type error, not a runtime surprise.

        ``n == 0`` returns :class:`IdentityOperator`. ``n == 1``
        returns ``self`` unchanged. ``n >= 2`` builds the composition
        ``A @ A @ ... @ A`` via repeated :meth:`__matmul__`. Negative
        powers raise :class:`ValueError` — operator inverse construction
        is not part of this API; use the operator's :meth:`solve`
        capability directly when an inverse is needed.
        """
        if not isinstance(n, (int, np.integer)):
            return NotImplemented
        if n < 0:
            raise ValueError(
                "operator inverse not constructed via __pow__; "
                "consult the operator's solve() capability for inverse "
                "actions."
            )
        if n == 0:
            return IdentityOperator()
        if n == 1:
            return self
        result: "LinearOperator[Domain, Domain]" = self
        for _ in range(n - 1):
            result = result @ self
        return result

    # ------------------------------------------------------------------
    # Adjoint
    # ------------------------------------------------------------------

    def adjoint(self, relative_to: Identification = WHOLE) -> "LinearOperator[Codomain, Domain]":
        r"""Return the Hilbert adjoint :math:`A^*`, relative to ``relative_to`` (the whole identification, ``.H``, by default).

        The adjoint SWAPS the carriers: for ``A : Domain → Codomain`` the
        adjoint is ``A^* : Codomain → Domain`` (it maps the codomain back
        to the domain), so the return type is the swapped
        ``[Codomain, Domain]``.

        For an operator :math:`A : V \to W` with diagonal inner-product
        weights :math:`w_V` (on the domain) and :math:`w_W` (on the
        codomain), the Hilbert adjoint satisfies

        .. math::

           \langle A x, y \rangle_W \;=\; \langle x, A^* y \rangle_V

        which gives :math:`A^* y = (1/w_V) \odot
        \mathrm{apply\_transpose}(w_W \odot y)`. When both weight
        arrays are ``None`` (Euclidean inner product on both sides)
        the adjoint reduces to the representation transpose.

        The returned wrapper preserves :meth:`apply` (= adjoint
        action) and swaps :attr:`domain` ↔ :attr:`codomain`.

        This is THE DOOR: the predicate :func:`adjoint_refusal` is read here, once, and only then is the VALUE asked of :meth:`_adjoint`, so a subclass that overrides the value rule
        cannot skip a refusal.

        Raises
        ------
        MissingAdjoint
            **Eagerly, here at construction** when the adjoint is not :func:`posed`: this operator has no adjoint kind (it is not adjoint-capable), an end is unbound
            (:class:`Unbound`), or the identification does not apply at an end of the operator (:class:`UnmetIdentification`) — a wrapper that
            could only fail at its first ``.apply`` is the broken-stub anti-pattern this module refuses.
        NotDescending
            The operator does not descend to the quotient by its domain's form kernel, on a ``LEAKS`` verdict alone.
        """
        refusal = adjoint_refusal(self, relative_to)
        if refusal is not None:
            raise refusal
        return self._adjoint(relative_to)

    def _adjoint(self, relative_to: Identification) -> "LinearOperator[Codomain, Domain]":
        r"""The VALUE rule of the adjoint, consulted by :meth:`adjoint` after the predicate found nothing: the formal arrow ``AdjointOperator(self, relative_to)``.

        A class whose adjoint has a closed form (the canonical maps, a sum of them, an involution, a marginal pair) overrides THIS, never :meth:`adjoint`."""
        return AdjointOperator(self, relative_to)

    @property
    def H(self) -> "LinearOperator[Codomain, Domain]":
        """Alias for :meth:`adjoint` — the Hilbert-adjoint vocabulary
        (``A.H`` reads as "A dagger"). Swaps the carriers
        ``[Domain, Codomain] → [Codomain, Domain]`` (see
        :meth:`adjoint`)."""
        return self.adjoint()

    def dual(self) -> "LinearOperator[Codomain, Domain]":
        r"""Return the dual arrow :math:`A^{\mathsf T} : W^* \to V^*`.

        The METRIC-FREE half of the Hilbert adjoint: the representation
        transpose, carried between the dual spaces. For ``A : V → W`` the
        dual maps ``W* → V*`` — the same array arithmetic as
        :meth:`apply_transpose`, with the arrow bookkeeping made explicit
        (:meth:`~orpheus.numerics.space.FunctionSpace.dual` on each end).
        The Hilbert adjoint is then the theorem-shaped composition

        .. math::

           A^{*} \;=\; \sharp_V \circ A^{\mathsf T} \circ \flat_W
           \qquad\text{(``RieszLeg(domain.dual()) ∘ A.dual() ∘
           RieszLeg(codomain)``)}

        realized by :class:`AdjointOperator` — the dual is the middle
        factor, and the metrics live entirely in the two Riesz legs
        (:class:`RieszLeg`).

        Involution: ``A.dual().dual() is A`` (object identity — the
        wrapper's own :meth:`_DualOperator.dual` returns the inner).

        Raises
        ------
        MissingAdjoint
            Eagerly, when this operator is not :attr:`is_adjointable`
            (no working ``apply_transpose``) — same broken-stub-refusing
            style as :meth:`adjoint`.
        """
        if not adjointable(self):
            raise MissingAdjoint(
                f"{type(self).__name__} is not adjointable — .dual() "
                f"requires is_adjointable=True (a working apply_transpose); "
                f"the dual arrow IS the transpose, carried between the "
                f"dual spaces."
            )
        return _DualOperator(self)

    # ------------------------------------------------------------------
    # Materialization — the functor OUT of the operator category
    # ------------------------------------------------------------------

    def as_matrix(
        self,
        *,
        basis_shape: tuple[int, ...] | None = None,
        max_dimension: int = 4096,
    ) -> np.ndarray:
        r"""Materialize the explicit matrix :math:`[A]` of this operator.

        Where :meth:`inverse` / :attr:`H` / composition are
        *endofunctors* (``Op → Op``), ``as_matrix`` is the **functor OUT
        of the operator category** (``Op → Mat``) — the
        serialization boundary. Column :math:`j` is the operator applied
        to the :math:`j`-th basis element:

        .. math::

            [A]_{:,j} \;=\; \operatorname{ravel}\bigl(A\,e_j\bigr),
            \qquad e_j = \operatorname{unravel}(\delta_j),

        with basis elements enumerated in **C-order** over
        ``basis_shape`` and outputs raveled the same way — so for a
        group-leading ``(ng, 1)`` carrier, column ``j`` is the response
        to a unit source in group ``j``, and ``[A] @ x.ravel() ==
        A.apply(x).ravel()`` exactly. The matrix is
        ``(prod(output shape), prod(basis_shape))`` — RECTANGULAR when
        the operator is not endomorphic; the output dimension emerges
        from :meth:`apply` itself, never from declared metadata.

        This default is the apply-to-basis pattern. An operator that HOLDS
        its matrix reads it instead
        (:class:`~orpheus.numerics.assembled_operator.SparseAssembledOperator`
        densifies its CSR;
        :class:`~orpheus.numerics.matrix_inverse_operator.MatrixInverseOperator`
        runs one batched LU backsolve). An operator that only KNOWS its
        stencil does not override: its structural densification is
        :func:`~orpheus.numerics.assembled_operator.dense`, chosen by the
        consumer. The return is a DENSE :class:`numpy.ndarray`.

        Parameters
        ----------
        basis_shape : tuple[int, ...], optional
            The element shape :meth:`apply` consumes. Default: derived
            from :attr:`domain` (``domain.shape``); REQUIRED explicitly
            for operators carrying no space (bare/test-constructed
            operators on the legal-until-CS4 ``None`` path — the
            infinite-medium production operators thread the
            problem's pose since campaign 1 CS1 and derive).
        max_dimension : int, optional
            The size gate: refuse (``MatrixTooLarge``) when
            ``prod(basis_shape) > max_dimension``. Default ``4096`` —
            a 4096² float64 is 134 MB and 4096 applications, generous
            for every dense-by-construction consumer (0-D energy
            spectra, CP ``[P]``) and prohibitive for none of them;
            a meshed SN full-field operator is refused by design.
            Per-call configurable — a RESOURCE knob, not structure
            (see :class:`MatrixTooLarge`).

        Raises
        ------
        ValueError
            No ``basis_shape`` given and the operator carries no
            :attr:`domain` to derive one from.
        MatrixTooLarge
            The resolved basis dimension exceeds ``max_dimension``.

        Notes
        -----
        **Honest scope**: the default serves ndarray-carrier operators
        (the energy/scattering blocks, small compositions, quadrature
        maps). Typed-carrier operators (``FullField`` SN composites)
        are not constructible from ndarray basis columns — and sit far
        above any sane gate; they stay matrix-free.

        **The representation, by probing** (numerics_untangling.md ruling
        60): the matrix is fixed by the spaces' coordinates, the axes in
        their order, and column :math:`j` is :math:`A e_j` raveled. This is
        total over operators with spaces. Structural assembly is a faster
        algorithm for the same matrix and lives downstream
        (:func:`~orpheus.numerics.assembled_operator.dense`); the consumer
        that pays for the densification chooses it. The probed and the
        assembled matrices are two algorithms the equivalence gates compare:
        they share the leaves' coefficients, and differ in everything that
        composes them (the laws against :math:`n` applications).
        """
        shape = _resolve_basis_shape(self, basis_shape)
        _check_dimension(self, shape, max_dimension)
        n = int(np.prod(shape)) if shape else 1
        columns = []
        for j in range(n):
            e_flat = np.zeros(n)
            e_flat[j] = 1.0
            column = self.apply(cast(Domain, e_flat.reshape(shape)))
            columns.append(np.asarray(column).ravel())
        return np.column_stack(columns)

    # ------------------------------------------------------------------
    # Repr
    # ------------------------------------------------------------------

    def __repr__(self) -> str:
        cls = type(self).__name__
        d = getattr(self, "domain", None)
        c = getattr(self, "codomain", None)
        d_name = repr(d.name) if d is not None else "'?'"
        c_name = repr(c.name) if c is not None else "'?'"
        # The two-axis surface, tokens present iff True.
        axes = "".join(
            f" {token}"
            for token, on in (
                ("invertible", getattr(self, "is_invertible", False)),
                ("adjointable", getattr(self, "is_adjointable", False)),
            )
            if on
        )
        return f"<{cls} domain={d_name} codomain={c_name}{axes}>"


@dataclass(eq=False, repr=False)
class StoredEndsOperator(
    LinearOperator[Domain, Codomain], Generic[Domain, Codomain],
):  # concept: ends | role: head | kind: morphism.operator
    r"""An operator that stores its two ends: an arrow :math:`V \to W` holding both spaces.

    The ends are the two keyword-only fields ``domain`` and ``codomain``, both mandatory, so a
    construction names both and the swap of the two (which type-checks and builds a well-formed
    reversed arrow) cannot be spelled silently. Each end is a
    :class:`~orpheus.numerics.space.FunctionSpace`: an end that is ``None`` is refused with a
    ``TypeError``, and an end is **write-once**, so an arrow's end cannot be re-bound after
    construction (the respelling is a new operator built with the other end; for a dataclass
    subclass, ``dataclasses.replace`` does that). The base declares ``apply`` abstract, so it is never built bare.

    A subclass is either a dataclass, which inherits the generated keyword-only ``__init__``
    and puts its own datum before the ends, or a class with a hand-written ``__init__`` that
    calls ``super().__init__(domain=domain, codomain=codomain)`` first.

    Twenty classes of ``orpheus/`` are subclasses (by an AST walk) and eight still hold their ends by hand; both lists are
    in :ref:`bound-operator`.
    """

    #: The function space this operator consumes: mandatory, keyword-only.
    domain: "FunctionSpace" = field(kw_only=True)  # pyright: ignore[reportIncompatibleMethodOverride]

    #: The function space this operator produces: mandatory, keyword-only.
    codomain: "FunctionSpace" = field(kw_only=True)  # pyright: ignore[reportIncompatibleMethodOverride]

    @abstractmethod
    def apply(self, x: Domain, /) -> Codomain:
        r"""Return :math:`L\,x`; every stored-ends operator defines its own action."""


def _write_once_end(name: str) -> property:
    r"""A write-once property realizing one arrow end of :class:`StoredEndsOperator`.

    It is installed AFTER the ``@dataclass`` decorator has run, the one order that satisfies
    the three parties. ``dataclass`` collects ``domain`` and ``codomain`` from the class-body
    field sentinels and generates the keyword-only mandatory ``__init__``, then deletes the
    no-default sentinels and re-runs :func:`abc.update_abstractmethods`, which would re-expose
    :class:`LinearOperator`'s abstract properties and make every leaf uninstantiable. The
    abstract property is also a data descriptor, so it would shadow the instance attribute
    ``__init__`` writes. Installing THIS concrete property afterwards closes both: the
    generated ``self.domain = ...`` lands in the setter below (the first write passes, a
    ``None`` or a second write refuses), and the second :func:`abc.update_abstractmethods`
    call re-derives the abstract set, ``{apply}``, from the class.
    """
    storage = "_" + name

    def fget(self: "StoredEndsOperator") -> "FunctionSpace":
        return getattr(self, storage)

    def fset(self: "StoredEndsOperator", value: "FunctionSpace") -> None:
        if not isinstance(value, FunctionSpace):
            raise TypeError(
                f"{type(self).__name__}.{name} is a mandatory end, a FunctionSpace; got {value!r}."
            )
        if hasattr(self, storage):
            raise AttributeError(
                f"{type(self).__name__}.{name} is write-once: an arrow's end cannot be "
                f"re-bound after construction; build a new operator with the other end."
            )
        object.__setattr__(self, storage, value)

    fget.__doc__ = f"The operator's {name}: a mandatory, write-once end."
    return property(fget, fset)


StoredEndsOperator.domain = _write_once_end("domain")  # type: ignore[assignment]
StoredEndsOperator.codomain = _write_once_end("codomain")  # type: ignore[assignment]
update_abstractmethods(StoredEndsOperator)


# ───────────────────────────────────────────────────────────────────────
# Narrowing targets + checked bridges (#226 — Design C)
# ───────────────────────────────────────────────────────────────────────
#
# Each capability axis has THREE layers, and each layer carries the truth
# it alone can express:
#
#   1. the PREDICATE (``is_invertible`` / ``is_adjointable``) — runtime,
#      instance-accurate, value- and structure-aware; the polymorphic
#      override point every class defines its truth through;
#   2. the NARROWING TARGET below (``SupportsInverse``/``SupportsAdjoint``,
#      a Protocol EXTENDING :class:`LinearOperator`) — the static type a
#      guarded branch may treat the operand as;
#   3. the CHECKED BRIDGE (:func:`invertible` / :func:`adjointable`, a
#      PEP-647 ``TypeGuard``) — the ONE construct that converts the
#      runtime predicate into the static permission. You cannot obtain
#      the permission without executing the check (contrast the retired
#      ``cast(...)`` bridge, which asserted without checking).
#
# The Protocols are deliberately NOT ``runtime_checkable``: an
# ``isinstance`` check reads class-level method presence, which is
# class-uniform on composites (every ``OperatorSum`` defines
# ``apply_transpose`` even when a summand cannot transpose) and blind to
# value-dependent leaves (a zero-coefficient multiplier still has an
# ``inverse`` method). The bridge functions are the only sanctioned
# runtime→static conversion.


class SupportsInverse(LinearOperator[Domain, Codomain], Protocol):  # concept: inverse | role: interface | kind: morphism.operator
    r"""Narrowing target: an operator whose :meth:`inverse` may be called.

    Extends :class:`LinearOperator`, so a branch narrowed by
    :func:`invertible` keeps the WHOLE algebra (``apply``, ``H``,
    composition dunders) alongside the licensed :meth:`inverse`. Never
    ``isinstance`` this (see the section comment); never annotate a
    parameter with it to *demand* invertibility — the static layer can
    certify only SPELLING (the method exists), never SOLVABILITY (the
    value-level predicate) — guard with :func:`invertible` instead.
    """

    def inverse(self) -> "LinearOperator[Codomain, Domain]": ...


class SupportsAdjoint(LinearOperator[Domain, Codomain], Protocol):  # concept: transpose | role: interface | kind: morphism.operator
    r"""Narrowing target: an operator whose ``apply_transpose`` may be called.

    Extends :class:`LinearOperator`; the branch narrowed by
    :func:`adjointable` may call the raw Euclidean transpose verb
    ``apply_transpose`` (the realization the metric-aware
    :attr:`~LinearOperator.H` wrapper delegates to — two DIFFERENT
    objects: :math:`T^{\mathsf T}` vs :math:`G^{-1}T^{\mathsf T}G`).
    ``.H`` itself needs no narrowing — it lives on the base with an
    eager :class:`MissingAdjoint` gate.
    """

    def apply_transpose(self, x: Codomain, /) -> Domain: ...


class SupportsTransposeSolve(LinearOperator[Domain, Codomain], Protocol):  # concept: transpose | role: interface | kind: morphism.operator
    r"""Narrowing target: an operator whose ``solve_transpose`` may be called.

    The transposed-solve sibling of :class:`SupportsInverse` /
    :class:`SupportsAdjoint`: the branch narrowed by
    :func:`transpose_invertible` may call ``solve_transpose``, which returns
    :math:`(A^{\mathsf T})^{-1} y`, the realisation the inverse family's
    transpose rides by the law :math:`(A^{-1})^{\mathsf T} = (A^{\mathsf T})^{-1}`.
    Same discipline: never ``isinstance`` this, never annotate a parameter
    with it to demand the capability.
    """

    def solve_transpose(self, y: Domain, /) -> Codomain: ...


def invertible(
    op: "LinearOperator[Domain, Codomain]",
) -> "TypeGuard[SupportsInverse[Domain, Codomain]]":
    r"""Checked bridge: narrow ``op`` to :class:`SupportsInverse` iff invertible.

    The runtime check and the static permission are ONE construct: a
    branch guarded by this function may call ``op.inverse()`` with no
    ``cast`` — and deleting the guard un-narrows the call, so CLI
    pyright REDs (the guard is type-load-bearing).

    Deliberately ``TypeGuard``, NOT ``TypeIs``: the predicate is
    VALUE-dependent (a zero-coefficient multiplier structurally *has*
    ``inverse()`` while reporting ``False``), so only the one-directional
    promise is honest — ``True`` licenses the call; ``False`` makes no
    static claim. A free function because PEP 647 narrowing applies only
    through a call expression and a method form narrows its first
    *explicit* argument, never ``self`` — no property spelling exists.
    Guard at ``LinearOperator``-typed sites only: ``TypeGuard`` REPLACES
    (does not intersect) the declared type, so guarding an
    already-concrete operand would widen it.
    """
    return op.is_invertible


def adjointable(
    op: "LinearOperator[Domain, Codomain]",
) -> "TypeGuard[SupportsAdjoint[Domain, Codomain]]":
    r"""Checked bridge: narrow ``op`` to :class:`SupportsAdjoint` iff adjointable.

    The adjoint-axis twin of :func:`invertible` — same one-directional
    ``TypeGuard`` semantics, same free-function necessity, same
    guard-at-``LinearOperator``-typed-sites discipline. Licenses the raw
    ``apply_transpose`` realization verb in composer law bodies
    (:math:`(A+B)^{\mathsf T} = A^{\mathsf T} + B^{\mathsf T}`) and
    gates the eager :attr:`~LinearOperator.H` construction.
    """
    return op.is_adjointable


def transpose_invertible(
    op: "LinearOperator[Domain, Codomain]",
) -> "TypeGuard[SupportsTransposeSolve[Domain, Codomain]]":
    r"""Checked bridge: narrow ``op`` to :class:`SupportsTransposeSolve` iff it realises its transposed solve.

    The third bridge beside :func:`invertible` and :func:`adjointable`, with
    their one-directional ``TypeGuard`` semantics: ``True`` licenses
    ``op.solve_transpose`` (:attr:`~LinearOperator.is_transpose_invertible`).
    The attribute is read with a ``False`` default because an operand typed
    only by a narrower protocol need not carry it.
    """
    return bool(getattr(op, "is_transpose_invertible", False))


def posed(op: "LinearOperator[Domain, Codomain]", identification: Identification = WHOLE) -> bool:
    r"""Whether ``op``'s adjoint relative to ``identification`` (the whole one, ``.H``, by default) is POSED: :func:`adjoint_refusal` finds nothing.

    The free-function reader beside :func:`adjointable` (which answers only whether a Euclidean transpose is coded, so ``.dual()`` runs); :func:`adjointable` is the first arm of the
    predicate, so ``posed(op, d)`` is True exactly when ``op.adjoint(d)`` and ``AdjointOperator(op, d)`` build: the three doors read the one predicate and cannot disagree. Like the predicate
    it may APPLY ``op``, to judge its descent, so what an application raises reaches the caller."""
    return adjoint_refusal(op, identification) is None


def bound_ends(op: "LinearOperator[Domain, Codomain]") -> "tuple[FunctionSpace, FunctionSpace]":
    r"""Parse: the ``(domain, codomain)`` of an operator bound on both ends.

    :attr:`~LinearOperator.domain` and :attr:`~LinearOperator.codomain` are
    ``Optional`` on the base because the pointwise-law members answer ``None``
    by law, and a composite derives its ends from its factors, so the static
    type of a composition's end is ``Optional`` even where the composite binds
    it at runtime. A consumer that reads a space THROUGH an operator (the integral
    of its codomain, a member of its domain) parses the two ends here, once:
    the runtime check and the static permission are one construct, and the
    returned pair is the structure, so nothing downstream re-checks it (the
    capability bridges :func:`invertible` and :func:`adjointable` narrow a
    protocol with a ``TypeGuard``; this one returns the parsed ends, because
    an end is a value and not a capability). The single-end twin, private to
    its module, is ``near_kernel._domain``.

    Raises
    ------
    ValueError
        If either end is ``None`` (a spaceless pointwise operator, or a
        composition of such): the operator has no space to read.
    """
    domain, codomain = op.domain, op.codomain
    if domain is None or codomain is None:
        raise ValueError(
            f"bound_ends: {type(op).__name__} is unbound (domain={domain!r}, codomain={codomain!r}); a space is read "
            f"through an operator only where both of its ends are bound."
        )
    return domain, codomain


def pullback_covector(op: "LinearOperator", covector: Covector) -> Covector:
    r""":math:`T^{\mathsf T} c`: the covector ``covector`` on the codomain of a bound operator :math:`T`, pulled back through :math:`T`, a member of the dual of its domain.

    The value on a member :math:`x` of the domain is :math:`\langle c, T x\rangle_{\mathrm{codomain}}`. The covector is admitted by the codomain's dual space (a covector of another space is refused,
    ``is not a member of``), and the result is minted on the dual of the domain from the ends the operator is bound on. A bare array is not a covector and is refused.

    **ELEGANCE-DEBT[twin-path] #783** — this function stands beside ``op.dual()``, the algebra's own spelling of :math:`T^{\mathsf T}`, because the dual arrow admits its input against the primal
    codomain and so refuses a covector of the codomain's dual; it retires when ``op.dual()`` acts on members of ``codomain.dual()``, and callers then write ``op.dual().apply(covector)``.
    """
    if not isinstance(covector, Covector):
        raise TypeError(f"pullback_covector: the covector must be a Covector of the codomain's dual space; got {type(covector).__name__}")
    domain, codomain = bound_ends(op)
    # the dual arrow refuses the typed integral of its own codomain (#783): it acts on the covector's coordinates and the covector is minted on the domain's dual space directly
    return Covector(values=np.asarray(op.dual().apply(codomain.dual().coordinates_of(covector))), space=domain.dual())


def integral_pullback_covector(op: "LinearOperator") -> Covector:
    r""":math:`T^{\mathsf T}\!\int_{\mathrm{codomain}}`: the integration covector of the codomain of a bound operator :math:`T`, pulled back through :math:`T`, a member of the dual of its domain.

    The value on a member :math:`x` of the domain is :math:`\langle 1, T x\rangle_{\mathrm{codomain}}`. It is a function of the operator alone: the covector is minted on the dual of the domain from the two
    ends the operator is bound on, so no coefficient, face or half-range is read here and none can disagree with the operator. Its two consumers are the oriented current of a face
    (:func:`~orpheus.numerics.trace.oriented_current_covector`, :math:`T` the retraction against the face form) and the volume-integrated reaction rate
    (:class:`~orpheus.transport.integrated_reaction_rate.IntegratedReactionRate`, :math:`T` the multiplier of the cross section).
    """
    return pullback_covector(op, bound_ends(op)[1].integral)


def _inverse_transposes(op: "LinearOperator[Domain, Codomain]") -> bool:
    r"""Whether :math:`(A^{-1})^{\mathsf T}` exists through the canonical surface: ``op`` is
    invertible and its inverse OBJECT transposes.

    The predicate of the swap laws :math:`(A^{*})^{-1} = (A^{-1})^{*}`
    (:attr:`AdjointOperator.is_invertible`) and
    :math:`(A^{\mathsf T})^{-1} = (A^{-1})^{\mathsf T}`
    (:attr:`_DualOperator.is_invertible`), and of a product's transposed
    solve. :attr:`AdjointOperator.is_invertible` asks the same two questions through :func:`_quotient_inverse_refusal`, which also
    requires both descents and names the one that fails. A leaf's NATIVE transposed solve is
    :func:`transpose_invertible`, which the inverse object's own flag reads
    (:class:`InverseWrapMixin`), so the two agree on every wrapped leaf.
    """
    return invertible(op) and adjointable(op.inverse())


# ───────────────────────────────────────────────────────────────────────
# The refusals of the adjoint: one predicate, one door (W2a A3)
# ───────────────────────────────────────────────────────────────────────
#
# The VALUE of the adjoint of a composite is ONE :class:`AdjointOperator` taken at the composite's own ends, relative to an identification ``d``:
#
#     A^d  =  lower_{d.at(V*)}  .  A^T  .  lower_{d.at(d.adjoint_end(W))}   :   d.adjoint_end(W) -> d.adjoint_end(V)
#
# the two Riesz legs; the first applied lowers at ``d.adjoint_end(W)``, so it raises into ``d.partner(d.adjoint_end(W))``, the dual of ``W``. The dual distributes inside the value (``A^T`` is the metric-free wrapper); the legs stand only at the two ends. For ``WHOLE``,
# ``d.adjoint_end(W) = W`` and ``lower_{d.at(V*)}`` applies ``G_V^+``, so ``A^d = G_V^+ A^T G_W``, today's formula bit for bit. The REFUSAL is one predicate over the
# operator and its own ends, :func:`adjoint_refusal`, read by exactly three functions: :func:`posed`, the door ``op.adjoint(d)`` (:meth:`LinearOperator.adjoint`) and the constructor of
# :class:`AdjointOperator`. A subclass supplies a VALUE RULE, ``_adjoint`` (its only ``adjoint`` is a typed face that is just the door's call), which the door consults only after the predicate has found nothing, so no override can bypass the
# predicate: ``posed(op, d)``, ``op.adjoint(d)`` building and ``AdjointOperator(op, d)`` building are the same fact.


class Unbound(MissingAdjoint):  # concept: adjoint | role: annex | kind: record
    r"""The refusal of an adjoint whose operator declares no end and is not metric-free."""


class UnmetIdentification(NotIdentifiable, MissingAdjoint):  # concept: adjoint | role: annex | kind: record
    r"""The refusal of an adjoint relative to an identification that does not apply at one of the operator's OWN ends: a label the space does not hold, or a slot of the label set that has no form.

    A :class:`~orpheus.numerics.identification.NotIdentifiable` (the identification's refusal, which :meth:`~orpheus.numerics.identification.Identification.at` raises) that is also a
    :class:`MissingAdjoint`, so the doors of the adjoint refuse it with the type they refuse every other adjoint with. The value ``lower . A^T . lower`` reads only the operator's own ends,
    so a space without the label in the middle of a word is no reason to refuse."""


class NotDescending(MissingAdjoint):  # concept: adjoint | role: annex | kind: record
    r"""The refusal of an adjoint whose operator does not descend to the quotient by its domain's form kernel: the kernel condition :math:`P_W A (I - P_V) = 0` fails, so no operator satisfies the adjoint
    identity on the whole codomain."""


def _descent_refusal(op: "LinearOperator[Any, Any]", identification: Identification) -> "Optional[NotDescending]":
    r"""The refusal where :func:`descent_verdict` reads ``LEAKS``, or ``None``. :attr:`~DescentVerdict.UNDECIDED` is admitted."""
    if descent_verdict(op, identification) is not DescentVerdict.LEAKS:
        return None
    return NotDescending(
        f"{type(op).__name__}: the kernel condition fails relative to {identification!r}: a direction the domain's form cannot see is sent to one the codomain's form sees, so no operator satisfies the "
        f"adjoint identity on all of the codomain. The adjoint of the part that descends, (A @ P_V).H with P_V the projector off the domain's kernel, can be spelled and is not returned here: its value "
        f"depends on the chart."
    )


def adjoint_refusal(op: "LinearOperator[Any, Any]", identification: Identification = WHOLE) -> "Optional[MissingAdjoint]":
    r"""The ONE predicate of the adjoint door: the refusal the adjoint of ``op`` relative to ``identification`` meets, or ``None``.

    Its arms, in order: (1) the operator is not adjointable (:class:`MissingAdjoint`: no coded transpose, so no dual arrow); (2) an end undeclared and the adjoint not metric-free
    (:class:`Unbound`); (3) the identification does not apply at an OWN end of the operator (:class:`UnmetIdentification`; a middle space of a word without the label is legal); (4) the operator does
    not descend to the quotient by its domain's form kernel (:class:`NotDescending`, on a ``LEAKS`` verdict of :func:`descent_verdict` alone). An operator
    whose codomain is its domain's partner (``V -> V*``) is no refusal: ``A^d = lower . A^T . lower`` at the operator's own ends is its adjoint like any other's, and it is told from
    ``A.dual()`` by its ends. The VALUE never depends on the route of the predicate: it is one :class:`AdjointOperator` at the ends of ``op`` (a Riesz leg returns the leg
    of its dual pair). The identification's applicability is read as a value
    (:meth:`~orpheus.numerics.identification.Identification.meets`), so arms 1 to 3 answer by a refusal and never by a ``KeyError`` or a ``ValueError``. Arm 4 may APPLY the operator, where neither the
    form nor a law settles the verdict, so what an application raises reaches the caller.

    SCOPE-BOUNDARY[guard] — machinery: the identification of a formless slot (arm 3, where the slot named has no form).
    ruling: SQ57 and SQ60 (8), ``scratch/ontology/w2/spec/rulings_spec.md``.
    revisit: when W3 lands the kind of a space and decides the formless slot."""
    if not adjointable(op):
        return MissingAdjoint(
            f"{type(op).__name__} is not adjointable — .H/.adjoint() requires is_adjointable=True (a working apply_transpose on every constituent). "
            f"The Hilbert adjoint of this operator does not exist as posed."
        )
    ends = _ends(op)
    if not getattr(op, "is_metric_free_adjoint", False) and any(end is None for end in ends):
        return Unbound(
            f"{type(op).__name__} is UNBOUND (domain/codomain None) — the Hilbert adjoint needs the two spaces' metrics; declare both, or take "
            f"the dual arrow .dual(), which needs no metric. (The identity and the zero, canonical maps, are metric-free; a field multiplier needs the space whose metric it meets.)"
        )
    # only the operator's OWN ends: the value ``lower . A^T . lower`` reads only them, so a middle space of a word without the label is legal
    for end in ends:
        if end is not None and (reason := identification.meets(end)) is not None:
            return UnmetIdentification(f"{type(op).__name__}: the identification {identification!r} does not apply at its end {end!r}: {reason}")
    if all(end is not None for end in ends):
        return _descent_refusal(op, identification)
    return None


# ───────────────────────────────────────────────────────────────────────
# Descent to the quotient by the form's kernel
# ───────────────────────────────────────────────────────────────────────


class DescentVerdict(Enum):  # concept: adjoint | role: component | kind: set
    r"""Whether an operator descends to the quotient by the form's kernel, relative to an identification: the answer of :func:`descent_verdict`.

    ``A : V → W`` descends iff :math:`P_W A (I - P_V) = 0`, where :math:`P` projects off the kernel of the form: a direction the domain's form cannot see is sent to one the codomain's cannot see either. It is the
    condition under which the Riesz formula is the adjoint of ``A`` on the whole of ``W``. A verdict is a proof, or a measurement above its floor, or it is :attr:`UNDECIDED`.

    A verdict has no truth value: it is one of three, and ``bool`` raises, so ``if descent_verdict(...)`` cannot pass on :attr:`LEAKS`. It is compared with a member.
    """

    DESCENDS = "descends"
    LEAKS = "leaks"
    UNDECIDED = "undecided"

    def __bool__(self) -> bool:
        raise TypeError(f"{self} has no truth value: a verdict is one of three, so compare it with a member (``is DescentVerdict.DESCENDS``)")


#: The algebra's own refusals: each subclasses an exception a probe catches, and each propagates from every application.
_ALGEBRA_REFUSALS = (MissingAdjoint, NotInvertible, NotIdentifiable, IncompatibleOperatorComposition, MatrixTooLarge)
#: What an operator raises on an input form it does not take.
_UNREADABLE = (TypeError, ValueError, AttributeError, RuntimeError)
_PROBE_SEED = 705
#: The descent bound in units of the machine epsilon, per unit of gain and of form condition.
_PROBE_ULPS = 64.0

#: Verdicts of :func:`descent_verdict`, keyed by operator identity and identification; an entry dies with its operator. No law reads it.
_DESCENT_MEMO: "dict[tuple[int, Identification], DescentVerdict]" = {}


def descent_verdict(op: "LinearOperator", identification: Identification) -> DescentVerdict:
    r"""Whether ``op`` descends to the quotient by the form's kernel relative to ``identification``.

    Five steps, the first that answers: a metric-free operator descends, its ends unread; the domain's form has no kernel; the operator's own law (:meth:`LinearOperator.descends_by_law`); an operator holding a
    promise to a tolerance and no law is :attr:`~DescentVerdict.UNDECIDED`, since the exact test would read the tolerance as a leak; the exact test on the operator as a whole (:func:`_probe`). The verdict is held for
    the operator OBJECT: two operators that compare equal are judged each on its own.
    """
    key = (id(op), identification)
    known = _DESCENT_MEMO.get(key)
    if known is not None:
        return known
    verdict = descent_proof(op, identification)
    if verdict is None:
        if op.promises_to_tolerance:
            verdict = DescentVerdict.UNDECIDED
        else:
            space, _ = bound_ends(op)  # a metric-free operator is proven above, and the door refuses an unbound one that is not
            verdict = _probe(op, space, identification.kernel_basis(space), identification)
    _DESCENT_MEMO[key] = verdict
    weakref.finalize(op, _DESCENT_MEMO.pop, key, None)
    return verdict


def descent_proof(op: "LinearOperator", identification: Identification) -> Optional[DescentVerdict]:
    r"""The verdict of ``op`` that is a PROOF: a metric-free adjoint, an empty kernel of its domain, or its own law; ``None`` otherwise. The only thing a law reads of a part.

    A metric-free operator descends, stated here once: its adjoint is its transpose under EVERY inner product, degenerate ones included, so :math:`\langle Ax, y\rangle_W = \langle x, A^{\mathsf T}y\rangle_V`
    with a form that does not see :math:`x` leaves no component of :math:`Ax` for the codomain's form to see. Otherwise a part with an undeclared end proves nothing.
    """
    if op.is_metric_free_adjoint:
        return DescentVerdict.DESCENDS
    V, W = _ends(op)
    if V is None or W is None:
        return None
    if identification.kernel(V).dim == 0:
        return DescentVerdict.DESCENDS
    return op.descends_by_law(identification)


def all_proven(parts: "Iterable[LinearOperator]", identification: Identification) -> Optional[DescentVerdict]:
    r""":attr:`~DescentVerdict.DESCENDS` where every part is proven to descend, else ``None``: the law of a composition of parts, which says nothing about a leak."""
    if all(descent_proof(part, identification) is DescentVerdict.DESCENDS for part in parts):
        return DescentVerdict.DESCENDS
    return None


def _kernel_dimensions(op: "LinearOperator", identification: Identification) -> Optional[tuple[int, int]]:
    r"""The kernel dimensions of the forms of ``op``'s domain and codomain, or ``None`` where an end is undeclared."""
    V, W = _ends(op)
    if V is None or W is None:
        return None
    return identification.kernel(V).dim, identification.kernel(W).dim


def injective_leak(op: "LinearOperator", identification: Identification) -> Optional[DescentVerdict]:
    r"""An injective operator with more kernel in its domain than in its codomain leaks: it cannot fit the one into the other. ``None`` otherwise."""
    dimensions = _kernel_dimensions(op, identification)
    if op.is_injective and dimensions is not None and dimensions[0] > dimensions[1]:
        return DescentVerdict.LEAKS
    return None


def injective_inverse_descends(forward: "LinearOperator", identification: Identification) -> Optional[DescentVerdict]:
    r"""The verdict of :math:`A^{-1}` read on an injective ``A : V → W``, :math:`N_V, N_W` the two kernels.

    More kernel in :math:`W` than in :math:`V`: the inverse leaks. Equal dimensions: if :math:`A^{-1} N_W \subset N_V`, injectivity and the equal dimensions make it equal :math:`N_V`, so :math:`A N_V = N_W`; the
    converse is the same argument. So the inverse's verdict is the forward's, where the forward's is a proof. Fewer in :math:`W`: no statement.
    """
    dimensions = _kernel_dimensions(forward, identification)
    if dimensions is None:
        return None
    in_V, in_W = dimensions
    if in_W > in_V:
        return DescentVerdict.LEAKS
    if in_W == in_V:
        return descent_proof(forward, identification)
    return None


def inverse_descent_proof(forward: "LinearOperator", identification: Identification) -> Optional[DescentVerdict]:
    r"""The verdict of :math:`A^{-1}` that is a PROOF, read on ``A : V → W`` alone: the inverse of a metric-free operator is metric-free; a form of :math:`W` with no kernel leaves the inverse nothing to carry out
    of one; otherwise the operator's own statement (:meth:`LinearOperator.inverse_descends_by_law`)."""
    if forward.is_metric_free_adjoint:
        return DescentVerdict.DESCENDS
    _, W = _ends(forward)
    if W is not None and identification.kernel(W).dim == 0:
        return DescentVerdict.DESCENDS
    return forward.inverse_descends_by_law(identification)


def _input_forms(space: FunctionSpace) -> "Iterator[Callable[[NDArray], object]]":
    r"""The forms an operator on ``space`` may take coordinates in: the typed member where the space mints one, then the bare array."""
    if space.has_zero:
        yield space.member
    yield lambda x: x.reshape(space.shape)


def _image(op: "LinearOperator", form: "Callable[[NDArray], object]", codomain: FunctionSpace, x: NDArray) -> NDArray:
    return np.asarray(codomain.coordinates_of(op.apply(form(x))), dtype=float).ravel()


def _first_image(op: "LinearOperator", domain: FunctionSpace, codomain: FunctionSpace) -> "Optional[tuple[Callable[[NDArray], object], NDArray]]":
    r"""``op`` applied to the seeded Gaussian in the first input form it takes: the form, and the gain :math:`|(Ax)_i|_\infty / |x|_\infty` of each codomain summand. ``None`` where it takes no form."""
    x = np.random.default_rng(_PROBE_SEED).standard_normal(domain.n_coordinates)
    for form in _input_forms(domain):
        try:
            y = _image(op, form, codomain, x)
        except _ALGEBRA_REFUSALS:
            raise
        except _UNREADABLE:
            continue
        return form, np.array([np.abs(y[part]).max(initial=0.0) for part, _ in codomain.tensor_summands()]) / np.abs(x).max()
    return None


def _gains(op: "LinearOperator", domain: FunctionSpace, codomain: FunctionSpace) -> Optional[NDArray]:
    r"""The gain of ``op`` into each codomain summand, read from its leaf parts: a sum's is :math:`\sum_m |c_m| g(w_m)`, a word's :math:`g_i(A_1)\prod_{m>1}\max_l g_l(A_m)`.

    A composite's own image is small where its parts cancel, and the rounding it carries is the parts'. A factor that declares no end takes the one its neighbour declares.

    ELEGANCE-DEBT[guard] #840: the branches on a sum and on a word, here and in :func:`_probe`, stand where a member, the operator's gain into each codomain summand, would answer; they retire when that member
    exists, its default read by one application.
    """
    if isinstance(op, OperatorSum):
        total: Optional[NDArray] = None
        for coefficient, word in op.terms:
            gain = _gains(word, word.domain or domain, word.codomain or codomain)
            if gain is None:
                return None
            total = abs(coefficient) * gain if total is None else total + abs(coefficient) * gain
        return total
    if isinstance(op, OperatorProduct):
        inward, factor_gains = domain, []
        for position, factor in reversed(list(enumerate(op.factors))):
            source = factor.domain or inward
            target = codomain if position == 0 else factor.codomain or op.factors[position - 1].domain or source
            gain = _gains(factor, source, target)
            if gain is None:
                return None
            factor_gains.append(gain)
            inward = target
        return factor_gains[-1] * math.prod(float(g.max()) for g in factor_gains[:-1])
    read = _first_image(op, domain, codomain)
    return None if read is None else read[1]


def _probe(op: "LinearOperator", space: FunctionSpace, coordinates: NDArray, identification: Identification) -> DescentVerdict:
    r"""The exact test: ``op`` applied to each column of ``coordinates``, a basis of the kernel of ``space``'s form, and the part of each image outside the codomain's kernel read against the rounding it can carry.

    For a column in domain summand ``j``, rescaled to unit maximum, and each codomain summand ``i``:

    .. math::

       |P_{W_i} (A r)_i|_\infty \le 64\,\varepsilon\,\max(\kappa(V_j), \kappa(W_i))\, g_i(A),

    :math:`\kappa` the condition of the summand's form (:attr:`~orpheus.numerics.space.TensorSpace.form_condition`) and :math:`g_i` the gain (:func:`_gains`). The bound is the floor of the test: a leak under it reads as
    descending (a unit leak beside 1e14 inside one summand; 1e-9 between forms conditioned at 1e6 or worse), and the floor of an operator is not the floor of its inverse, which is tested on its own.

    The input form is chosen once, on the gain application: an exception of any later application propagates, as do the algebra's own refusals from every one.

    An operator that takes neither the typed member of its domain nor bare coordinates cannot be fed and is UNDECIDED, as is one that raises on the gain vector in every form. The door admits it, so the
    adjoint of such a leaking operator is the adjoint of :math:`P_W A P_V`.

    A production operator is admitted with a failing identity today (#707, remedy R7: the moment head becomes two spaces). Where the scattering order is at or above what the rule resolves, the kernel of the moment
    head mixes degrees, and ``scattering.on_moment_domain()`` leaks and cannot be fed. `[M]` 2026-12-28, slab, Gauss-Legendre with 2 ordinates, P3: the verdict is UNDECIDED, ``.H`` is posed, and the adjoint
    identity is missed by 0.037 relative. No solve asks for that arrow (the quality review's 20 adjoint solves at such orders asked no UNDECIDED verdict).

    SCOPE-BOUNDARY[guard] an operator no input form feeds is UNDECIDED and admitted.
    machinery: the carrier specification of a space, which makes every operator feedable
    ruling: SQ79 and SQ98.6, ``scratch/ontology/w2/spec/rulings_spec.md``
    revisit: W3, ``CarrierSpec``; the moment-head witness above is #707 (R7)
    """
    _, codomain = bound_ends(op)
    read = _first_image(op, space, codomain)
    if read is None:
        return DescentVerdict.UNDECIDED
    form, gains = read
    if isinstance(op, (OperatorSum, OperatorProduct)):
        of_parts = _gains(op, space, codomain)
        if of_parts is None:
            return DescentVerdict.UNDECIDED
        gains = of_parts
    into = list(codomain.tensor_summands())
    out_of = list(space.tensor_summands())
    condition_in = [s.form_condition for _, s in out_of]
    condition_out = [s.form_condition for _, s in into]
    kernel_out = identification.kernel_basis(codomain)
    for column in coordinates.T:
        r = column / np.abs(column).max()
        j = max(range(len(out_of)), key=lambda k: np.abs(r[out_of[k][0]]).max())
        y = _image(op, form, codomain, r)
        y = y - kernel_out @ (kernel_out.T @ y)
        for i, (part, _) in enumerate(into):
            bound = _PROBE_ULPS * np.finfo(float).eps * max(condition_in[j], condition_out[i]) * gains[i]
            if not np.abs(y[part]).max(initial=0.0) <= bound:
                return DescentVerdict.LEAKS
    return DescentVerdict.DESCENDS


# ───────────────────────────────────────────────────────────────────────
# Composition primitives
# ───────────────────────────────────────────────────────────────────────


# ---------------------------------------------------------------------------
# Adjoint wrapper
# ---------------------------------------------------------------------------


@final
class RieszLeg(_KeyedEquality, LinearOperator[Domain, Domain], Generic[Domain]):  # concept: adjoint | role: part | kind: morphism.operator
    r"""The Riesz leg :math:`V \to V^*` of a :class:`~orpheus.numerics.identification.RieszPair`: the form of its identification applied at its space.

    The pair is all a leg is: its domain is the pair's space ``V``, its codomain the pair's partner (``V.dual()`` on the whole arm), both non-Optional by construction, and two legs
    are equal when their pairs are. ``apply`` is the pair's :meth:`~orpheus.numerics.identification.RieszPair.lower`, which is the identification's action at the space
    (:meth:`~orpheus.numerics.space.FunctionSpace.apply_metric` on the whole arm, :meth:`~orpheus.numerics.space.FunctionSpace.apply_form_on` on a label arm), so the metric
    ARITHMETIC stays single-sourced in the space's resolved :class:`~orpheus.numerics.metric.HilbertMetric` (or its per-axis path) and this class contributes only the ARROW.
    ``apply_transpose`` is the action of the leg of :meth:`~orpheus.numerics.identification.RieszPair.transpose`, at ``partner(V)*``: every shipped metric realization is symmetric (a
    diagonal weight; a :class:`DenseMetric` admitted only through its symmetry guard), so the matrix of :math:`\flat^{\mathsf T} : \mathrm{partner}(V)^* \to V^*` is the matrix of
    :math:`\flat`, and the two differ in their ends alone (the same ends on the whole identification, where ``partner(V)*`` is ``V``).

    **One class, both directions.** The leg that raises into ``V`` is the leg that lowers at the partner of ``V``: ``RieszLeg(d.at(d.partner(V)))``, from ``partner(V)`` to
    ``partner(partner(V))``, which is ``V`` (on the whole identification the object ``V``, on a label arm a space equal to it). On a dual space the leg is the inverse map: a dual
    space (:meth:`~orpheus.numerics.space.FunctionSpace.dual`) carries the inverse Riesz form :math:`G^{+}` (numerics_untangling.md ruling 26, issue #617), so
    ``RieszLeg(V.dual())`` :math:`: V^* \to V^{**} = V` applies :math:`G^{+}`, the Moore-Penrose inverse Riesz map (the reciprocal on the metric's range, zero on its kernel: the
    tangential ``|Ω·n| = 0`` trace slots). The round trip is the law of the pseudo-inverse and not the identity: :math:`G^{+} G = P_{\mathrm{range}(G)}`, the identity exactly
    when the metric is strictly positive (`[M]` 2026-08-30: a legal 2-D ``Quadrature.product(4,4)`` mesh has 32/64 tangential trace slots and round-trip trace defect ``2.87``;
    every strictly-positive fixture reads ``≤ 4.4e-16``).

    Constructed by the tests and tools that spell a leg, by :class:`AdjointOperator`, whose factors at the two ends these are (``lower_{d.at(d.adjoint_end(W))}`` first, which maps into the dual of the inner's codomain,
    ``lower_{d.at(V*)}`` last), and by the leg's own law (:meth:`_adjoint`).

    ELEGANCE-DEBT[ends] #330 (W2b, SQ24): a leg is also minted from a bare space, ``RieszLeg(space)``, which mints ``WHOLE.at(space)``; the route retires when the
    47 space-form constructions of the test tree are re-spelled (the ratchet of the one-adjoint gate reads 0)."""

    def __init__(self, of: "RieszPair | FunctionSpace") -> None:
        self.riesz_pair: Final = of if isinstance(of, RieszPair) else WHOLE.at(of)

    def descends_by_law(self, identification: Identification) -> Optional[DescentVerdict]:
        return DescentVerdict.DESCENDS  # a leg acts slot by slot, so it sends a kernel slot to a kernel slot, under every identification

    def dual_descends_by_law(self, identification: Identification) -> Optional[DescentVerdict]:
        return DescentVerdict.DESCENDS  # the dual of a leg acts as the leg of the transposed pair

    def _algebra_key(self) -> Hashable:
        return ("riesz", self.riesz_pair)

    def _adjoint(self, relative_to: Identification) -> "LinearOperator[Domain, Domain]":
        r"""A law of the leg: relative to the leg's OWN identification its adjoint is the leg of the dual pair, :meth:`~orpheus.numerics.identification.RieszPair.dual`
        (the adjoint of :math:`\flat^d_V` is :math:`\flat^d_{V^*}`). Under another identification the adjoint is the formal arrow of the generic value rule."""
        if relative_to == self.riesz_pair.identification:
            return RieszLeg(self.riesz_pair.dual())
        return super()._adjoint(relative_to)

    @property
    def domain(self) -> "FunctionSpace":
        return self.riesz_pair.space

    @property
    def codomain(self) -> "FunctionSpace":
        return self.riesz_pair.partner

    def apply(self, x: Domain) -> Domain:
        return self.riesz_pair.lower(x)

    def apply_transpose(self, x: Domain) -> Domain:
        # ♭ᵀ has ♭'s matrix (symmetric forms) and starts at partner(V)*: see the class docstring.
        return self.riesz_pair.transpose().lower(x)

    @property
    def is_adjointable(self) -> bool:
        # The transpose is coded (``apply_transpose``: a symmetric G has the transpose's matrix), so ``.dual()`` runs, and ``.H`` is posed on both ends (the codomain V* carries G⁺,
        # ruling 26).
        return True


class _DualOperator(_KeyedEquality, LinearOperator[Codomain, Domain], Generic[Domain, Codomain]):  # concept: transpose | role: head | kind: morphism.operator
    r"""The dual arrow :math:`A^{\mathsf T} : W^* \to V^*` — the
    representation transpose with honest dual-space bookkeeping.

    The metric-free middle factor of the Hilbert adjoint (see
    :meth:`LinearOperator.dual`). ``apply`` IS ``inner.apply_transpose``;
    what this wrapper adds is the ARROW: domain/codomain are the DUALS of
    the inner's codomain/domain, so a composition chain can track bras vs
    kets through :meth:`~orpheus.numerics.space.FunctionSpace.dual` (its minted
    consumer — the §1 non-endomorphism made physical).

    Same explicit ``Generic[Domain, Codomain]`` pinning as
    :class:`AdjointOperator` (the PEP-696 parameter-order note there).

    Laws, as structure:

    * involution — ``A.dual().dual() is A`` (:meth:`dual` returns the
      inner: object identity);
    * transpose of the dual is the inner's action —
      :meth:`apply_transpose` delegates to ``inner.apply``;
    * dagger–dual commutation — ``(A.dual()).H = (A.H).dual()``, a theorem
      once each dual space carries the inverse Riesz form (ruling 26): the
      dual arrow's adjoint is the base sandwich on its dual ends, and the
      commutation is gated as a law, not taken as a second route.
    """

    def __init__(self, inner: "SupportsAdjoint[Domain, Codomain]") -> None:
        self.inner: Final = inner

    def descends_by_law(self, identification: Identification) -> Optional[DescentVerdict]:
        return self.inner.dual_descends_by_law(identification)

    def dual_descends_by_law(self, identification: Identification) -> Optional[DescentVerdict]:
        return self.inner.descends_by_law(identification)  # the dual of the dual is the operator

    def _algebra_key(self) -> Hashable:
        # A formal arrow is its kind and its inner (ruling 53's spec, Q5).
        return ("dual", _algebra_key(self.inner))

    @property
    def operands(self) -> "tuple[LinearOperator, ...]":
        r"""The operator this is the dual of."""
        return (self.inner,)

    @property
    def domain(self) -> Optional["FunctionSpace"]:
        c = getattr(self.inner, "codomain", None)
        return c.dual() if c is not None else None

    @property
    def codomain(self) -> Optional["FunctionSpace"]:
        d = getattr(self.inner, "domain", None)
        return d.dual() if d is not None else None

    def apply(self, y: Codomain) -> Domain:
        return self.inner.apply_transpose(y)

    def apply_transpose(self, x: Domain) -> Codomain:
        # (Aᵀ)ᵀ = A — the inner's forward action, no metric anywhere.
        return self.inner.apply(x)

    @property
    def is_adjointable(self) -> bool:
        return True

    def dual(self) -> "LinearOperator[Domain, Codomain]":
        # Involution as OBJECT IDENTITY: (Aᵀ)ᵀ = A.
        return self.inner

    @property
    def is_invertible(self) -> bool:
        r"""The swap law on the dual arrow: :math:`(A^{\mathsf T})^{-1} = (A^{-1})^{\mathsf T}`.

        The Euclidean twin of :attr:`AdjointOperator.is_invertible`: the dual
        is invertible iff the inner is AND the inner's inverse transposes.
        """
        return _inverse_transposes(self.inner)

    def inverse(self) -> "LinearOperator[Domain, Codomain]":
        r"""The inverse of the dual = the dual of the inverse, as an object.

        :math:`(A^{\mathsf T})^{-1} = (A^{-1})^{\mathsf T}`, routed as
        ``A.inverse().dual()`` (the twin of :meth:`AdjointOperator.inverse`).
        Gated by :attr:`is_invertible`.
        """
        if not (invertible(self.inner) and adjointable(self.inner.inverse())):
            raise NotInvertible(
                f"_DualOperator.inverse(): the swap law (A^T)^{{-1}} = "
                f"(A^{{-1}})^T needs the inner {type(self.inner).__name__} "
                f"invertible and its inverse adjointable."
            )
        return self.inner.inverse().dual()

def _quotient_inverse_refusal(inner: "LinearOperator[Any, Any]", identification: Identification) -> "Optional[NotInvertible]":
    r"""The refusal of the inverse of ``inner``'s adjoint, or ``None``: the one answer :attr:`AdjointOperator.is_invertible` and :meth:`AdjointOperator.inverse` read.

    The swap law :math:`(A^{*})^{-1} = (A^{-1})^{*}` needs an inverse whose adjoint exists, and on a singular form it holds on the quotient only where :math:`A` AND :math:`A^{-1}` both descend.

    SCOPE-BOUNDARY[guard] quotient-inverse (W3): a pair with an ``UNDECIDED`` member is refused, although its quotient inverse may exist.
    machinery: the carrier specification of a space, which makes every operator feedable and leaves no pair ``UNDECIDED``
    ruling: SQ74 and SQ83, ``scratch/ontology/w2/spec/rulings_spec.md``
    revisit: W3, ``CarrierSpec``"""
    if not invertible(inner):
        return NotInvertible(f"AdjointOperator.inverse(): the inner {type(inner).__name__} is not invertible, so the adjoint-inverse swap law (A.H).inverse() = (A.inverse()).H does not apply.")
    quotient = "AdjointOperator.inverse(): the inverse of the adjoint is read on the quotient by the form's kernel, which needs the inner and its inverse both to descend;"
    if (verdict := descent_verdict(inner, identification)) is not DescentVerdict.DESCENDS:
        return NotInvertible(f"{quotient} the inner {type(inner).__name__} reads {verdict.value}.")
    inverse = inner.inverse()
    if not adjointable(inverse):
        return NotInvertible(f"AdjointOperator.inverse(): the inner's inverse {type(inverse).__name__} is not adjointable, so (A.inverse()).H does not exist.")
    if (verdict := descent_verdict(inverse, identification)) is not DescentVerdict.DESCENDS:
        return NotInvertible(f"{quotient} the inverse {type(inverse).__name__} reads {verdict.value}.")
    return None


class AdjointOperator(_KeyedEquality, LinearOperator[Codomain, Domain], Generic[Domain, Codomain]):  # concept: adjoint | role: head | kind: morphism.operator
    r"""The Hilbert-adjoint ARROW :math:`A^{*} : W \to V` — first-class.

    Public since CS4c step 1 (the dagger-arrow promotion, R2 ruling —
    until then the private ``_AdjointOperator``): the realization of the
    dagger functor, constructed by :meth:`LinearOperator.adjoint` /
    ``A.H`` (the canonical door; direct construction reads the same predicate, :func:`adjoint_refusal`, so the constructor builds exactly what the door builds).

    Presents the SWAPPED carriers: an inner ``A : Domain → Codomain``
    becomes ``A^* : Codomain → Domain``. The explicit
    ``Generic[Domain, Codomain]`` pins the class's type-parameter order to
    ``[Domain, Codomain]`` (the non-defaulted ``Domain`` first) even though
    the base is the swapped ``LinearOperator[Codomain, Domain]`` — without
    it ``Codomain`` (which carries ``default=Domain``) would land before
    the non-defaulted ``Domain`` in the inferred parameter list, which
    PEP-696 forbids. This is the ONLY composer with ``[Codomain, Domain]``
    order.

    Constructed by :meth:`LinearOperator.adjoint` (and its alias
    ``A.H``). Domain/codomain are swapped relative to the inner operator;
    :meth:`apply` performs the weight-aware adjoint action.

    Construction is gated EAGERLY by the predicate :func:`adjoint_refusal`, whose first arm is :func:`adjointable`:
    a constructed arrow has an ``inner`` that is a
    :class:`SupportsAdjoint` — there is no lazy capability gate left to
    fail at call time.

    **The arrow is a composition of three first-class factors, built at
    construction** (CS4c R2 ruling, 2026-08-30): the domain/codomain
    exchange is realized in code — for ``A : V → W``,

    .. math::

       A^{*} \;=\; \underbrace{\sharp_V}_{V^* \to V}
       \circ \underbrace{A^{\mathsf T}}_{W^* \to V^*}
       \circ \underbrace{\flat_W}_{W \to W^*}

    and relative to an identification ``d`` it is
    ``RieszLeg(d.at(inner.domain.dual())) ∘ _DualOperator(inner) ∘ RieszLeg(d.at(d.adjoint_end(inner.codomain)))``
    (the leg at the inner's codomain end acts first; for ``WHOLE`` the whole form ``G_V^+ A^T G_W``). The metric arithmetic
    lives in the legs (single-sourced through the space's
    :class:`~orpheus.numerics.metric.HilbertMetric`); this class holds
    the composition plus what only the named arrow can carry: the
    eager refusals, the #280 swap law (:meth:`inverse` — an object
    identity), and the dagger laws as structure:

    * involution — ``A.H.H is A`` where :math:`A` descends or its adjoint is metric-free (:meth:`_adjoint` relative to the same identification returns the inner);
    * transpose of the adjoint — a THEOREM of the legs,
      :math:`(A^{*})^{\mathsf T} = \flat_W \circ A \circ \sharp_V`
      (metrics symmetric by admission), which closed #375's dead-end:
      ``A.H`` is adjointable, and ``A.H.H`` is posed under the condition of the involution law above, where it IS ``A``.

    An UNBOUND end (a ``None`` space on a metric-free-exempt inner)
    contributes an :class:`IdentityOperator` leg — the Euclidean metric
    as the neutral element, bit-identical to the pre-CS4c skip branch.
    """

    def __init__(self, inner: "LinearOperator[Domain, Codomain]", relative_to: Identification = WHOLE) -> None:
        # The constructor reads ONE predicate, :func:`adjoint_refusal` (the same one :func:`posed` and the door ``op.adjoint(d)`` read), so the direct constructor builds exactly
        # what ``.H`` builds: a non-adjointable operator, an unbound end (the S4 amendment, user ruling 2026-08-22: a bare Euclidean transpose wearing the Hilbert adjoint's
        # name was the catalogued R2 hazard) and an identification that does not apply are all refused here, eagerly.
        refusal = adjoint_refusal(inner, relative_to)
        if refusal is not None:
            raise refusal
        self.inner = cast("SupportsAdjoint[Domain, Codomain]", inner)
        self.relative_to: Final = relative_to
        # The three factors, built HERE: the two Riesz legs under ``relative_to`` and the metric-free middle. The first factor applied is the lowering leg at ``adjoint_end(inner_codomain)``, which maps into the dual of
        # the inner's codomain; the last one is the lowering leg at the dual of the inner's domain. A None end (metric-free exemption) gets the neutral element.
        inner_domain = getattr(inner, "domain", None)
        inner_codomain = getattr(inner, "codomain", None)
        self._codomain_leg: "RieszLeg | IdentityOperator" = (
            RieszLeg(relative_to.at(relative_to.adjoint_end(inner_codomain))) if inner_codomain is not None else IdentityOperator()
        )
        self._dual: "_DualOperator[Domain, Codomain]" = _DualOperator(self.inner)
        self._domain_leg: "RieszLeg | IdentityOperator" = (
            RieszLeg(relative_to.at(inner_domain.dual())) if inner_domain is not None else IdentityOperator()
        )

    def descends_by_law(self, identification: Identification) -> Optional[DescentVerdict]:
        r"""Relative to the identification it was taken under, the adjoint descends: its value is read on the live block of each end."""
        return DescentVerdict.DESCENDS if identification == self.relative_to else None

    def inverse_descends_by_law(self, identification: Identification) -> Optional[DescentVerdict]:
        r"""The inverse of an adjoint is the adjoint of the inverse, :math:`(A^d)^{-1} = (A^{-1})^d`, so it descends relative to the identification it is taken under, as every adjoint does."""
        return DescentVerdict.DESCENDS if identification == self.relative_to else None

    def _algebra_key(self) -> Hashable:
        # A formal arrow is its kind, what it is relative to, and its inner (ruling 53's spec, Q5; SQ57).
        return ("adjoint", self.relative_to, _algebra_key(self.inner))

    @property
    def is_metric_free_adjoint(self) -> bool:
        return bool(getattr(self.inner, "is_metric_free_adjoint", False))

    @property
    def operands(self) -> "tuple[LinearOperator, ...]":
        r"""The operator this is the adjoint of."""
        return (self.inner,)

    @property
    def domain(self) -> Optional["FunctionSpace"]:
        # A^d : d.adjoint_end(W) -> d.adjoint_end(V); for WHOLE that is W -> V.
        end = getattr(self.inner, "codomain", None)
        return None if end is None else self.relative_to.adjoint_end(end)

    @property
    def codomain(self) -> Optional["FunctionSpace"]:
        end = getattr(self.inner, "domain", None)
        return None if end is None else self.relative_to.adjoint_end(end)

    def apply(self, y: Codomain) -> Domain:
        # The Hilbert-adjoint action, as the leg composition built at
        # construction:
        #   (A^* y)_V = ♯_V(Aᵀ(♭_W y)) = G_V⁺ ⊙ apply_transpose(G_W ⊙ y)
        # Each leg applies its Riesz pair's action, which is the space's, so the SAME composition serves a flat-ndarray metric AND a composite bulk ⊕ trace metric with its
        # pseudo-inverse on the singular partial-current trace. The legs are the individually-mutable seams the ledger's per-leg battery reads.
        return self._domain_leg.apply(self._dual.apply(self._codomain_leg.apply(y)))

    def apply_transpose(self, x: Domain) -> Codomain:
        r"""The representation transpose of the adjoint — a THEOREM of
        the legs (#375's four-line composition, landed).

        :math:`(A^{*})^{\mathsf T} = (G_V^{+} A^{\mathsf T}
        G_W)^{\mathsf T} = G_W\, A\, G_V^{+} = \flat_W \circ A \circ
        \sharp_V` — the metrics transpose to themselves because every
        shipped realization is symmetric (diagonal weights; a
        :class:`~orpheus.numerics.metric.DenseMetric` is admitted only
        through its symmetry guard). Until CS4c this raised a stub with
        zero witnesses; the capability replaces it, and
        :attr:`is_adjointable` advertises it honestly.
        """
        return self._codomain_leg.apply_transpose(self.inner.apply(self._domain_leg.apply_transpose(x)))

    @property
    def is_adjointable(self) -> bool:
        # True by the theorem above: apply_transpose needs only the legs
        # (always built) and the inner's forward action (always present).
        return True

    def _adjoint(self, relative_to: Identification) -> "LinearOperator[Domain, Codomain]":
        r"""The dagger involution as an OBJECT IDENTITY, relative to the SAME identification: ``A.adjoint(d).adjoint(d) is A`` where ``A`` descends or its adjoint is metric-free.

        :math:`(A^{d})^{d} = P_W A P_V`, which is :math:`A` on the quotient exactly where ``A`` descends: there the inner IS the answer. Where its verdict is ``UNDECIDED`` the answer is the formal
        arrow, whose value is :math:`P_W A P_V`. Relative to another
        identification ``d'`` the adjoint is the formal arrow ``AdjointOperator(self, d')``, the generic value rule (the door has already read the predicate)."""
        if relative_to == self.relative_to and (self.is_metric_free_adjoint or descent_verdict(self.inner, relative_to) is DescentVerdict.DESCENDS):
            return cast("LinearOperator[Domain, Codomain]", self.inner)
        return super()._adjoint(relative_to)

    @property
    def is_invertible(self) -> bool:
        r"""Whether the adjoint's inverse operator exists — the swap law (#280) on the quotient.

        The inverse of the adjoint IS the adjoint of the inverse, :math:`(A^{*})^{-1} = (A^{-1})^{*}`, on the quotient by the form's kernel: ``False`` exactly where
        :func:`_quotient_inverse_refusal` answers a refusal. It may APPLY the inner and its inverse, to judge their descent.
        """
        return _quotient_inverse_refusal(self.inner, self.relative_to) is None

    def inverse(self) -> "LinearOperator[Domain, Codomain]":
        r"""The inverse of the adjoint = the adjoint of the inverse (#280).

        :math:`(A^{*})^{-1} = (A^{-1})^{*}` — the operator-algebra swap law,
        an OBJECT IDENTITY here (not a computed numerical equivalence): this
        wrapper IS ``A.H``, so its inverse routes to ``A.inverse().H``. Gated
        by :attr:`is_invertible` (``A`` invertible, ``A.inverse()``
        adjointable, and neither :math:`A` nor :math:`A^{-1}` leaking). The metric adjoint-solve
        :math:`A^{-1\,*} b = G_V^{+}\,\mathrm{apply\_transpose}(G_W\,b)` then
        falls out of :meth:`apply` (which already routes
        ``inner.apply_transpose``) FOR FREE — no ``AdjointOperator.solve`` /
        no metric code enters the sweep.
        """
        refusal = _quotient_inverse_refusal(self.inner, self.relative_to)
        if refusal is not None:
            raise refusal
        return cast("SupportsInverse", self.inner).inverse().adjoint(self.relative_to)


# ───────────────────────────────────────────────────────────────────────
# The free algebra: a sum is a formal linear combination, a product a word
# ───────────────────────────────────────────────────────────────────────
#
# The operators V → W form a real vector space, and under composition a
# monoid. The two composites realise exactly those structures and nothing
# more (numerics_untangling.md ruling 23, package S2):
#
#   OperatorSum     = {word ↦ coefficient}   unordered; empty = the zero map
#   OperatorProduct = (f₁, …, fₙ), n ≥ 2     ordered; no factor a product
#   a word          = an atom, or a product
#
# The laws of the free vector space (associativity, commutativity, collection
# of like terms, scalar distributivity, 0·A = 0, A − A = 0) and of the free
# monoid (associativity) are EQUALITIES OF THE REPRESENTATION: the two
# constructors below normalise, so ``(A + B) + C`` and ``A + (B + C)`` are the
# same combination and ``(AB)C`` and ``A(BC)`` the same word. Composition is
# NOT distributed over a sum — ``A(B + C)`` stays a word whose second factor
# is a sum — because distributing changes the cost of ``apply`` (two
# applications of ``A``), and ruling 23 claims only the abelian-group laws and
# scalar distributivity.


def _is_scalar(value: object) -> bool:
    """A real scalar the algebra multiplies by (``bool`` excluded)."""
    return isinstance(value, (int, float, np.floating, np.integer)) and not isinstance(value, bool)


def _capability_refusal(
    subject: str, requirement: str, law: str, parts: "Iterable[object]", predicate: str,
) -> str:
    r"""The one refusal message of a composite capability law: the law, and each part's predicate.

    A composite has a capability exactly when every term or factor has it;
    the refusal names the law that needs it and reads the predicate off each
    part, so the part that lacks it is in the message.
    """
    readings = ", ".join(f"{type(part).__name__}.{predicate}={getattr(part, predicate)}" for part in parts)
    return f"{subject} requires {requirement} ({law}); {readings}."


def _require_apply(op: object, owner: str) -> None:
    # Eager, at composition: a term that cannot act is refused HERE, never at
    # the first ``apply`` inside a Krylov iteration.
    if not callable(getattr(op, "apply", None)):
        raise TypeError(
            f"{owner} requires apply on every operand; {type(op).__name__} "
            f"lacks 'apply'."
        )


def _ends(op: object) -> "tuple[Optional[FunctionSpace], Optional[FunctionSpace]]":
    """The (domain, codomain) an operand declares; ``None`` where it declares none."""
    return getattr(op, "domain", None), getattr(op, "codomain", None)


def linear_combination(terms: "Iterable[tuple[float, LinearOperator]]") -> "LinearOperator":
    r"""Return :math:`\sum_i c_i A_i`, normalised — the one constructor of a sum.

    Every ``+``, ``-``, unary ``-``, ``α *`` and ``/ α`` routes here. The
    result is normalised, so each law of the free vector space is an
    equality of what this returns:

    * an operand that is itself an :class:`OperatorSum` is FLATTENED, its
      coefficients scaled (associativity; ``α(A + B) = αA + αB``);
    * terms with the same :func:`_algebra_key` COLLECT, their coefficients
      added (``A + A = 2A``; ``(α + β)A = αA + βA``), in first-insertion
      order;
    * a zero coefficient drops its term, and a zero operand
      (:class:`ZeroMorphism`, :class:`ZeroOperator`) is ABSORBED; each still
      contributes its spaces;
    * a term that awaits its ends (an unplaced :class:`CanonicalMap`, or a word
      or arrow of such) is REPLACED by its placed component on the spaces the
      other operands agree on (:func:`_placed`), the neighbours' own space
      objects, so ``B + I`` holds :math:`\mathrm{id}_V` and ``I + A`` for
      ``A : V → W`` is refused (:class:`IncompatibleOperatorComposition`); with
      nothing agreed the term stays unplaced;
    * no surviving term is the zero map: :class:`ZeroMorphism` on the agreed
      spaces, or the unplaced :class:`ZeroOperator` when every operand awaits
      its ends (a field built without a space included); with another
      unbound operand the zero cannot be minted and the construction refuses;
    * one surviving term ``1·A`` whose own ends are the combination's is
      ``A`` itself (``(A + B) − B is A``; ``1·A is A``).

    Every operand that ENTERS contributes its spaces to the agreement law
    (:func:`_agreed_space`), whether it survives as a term, cancels, is an
    absorbed zero, or is a flattened inner sum: ``A − A`` must still know it
    is the zero map ``V → W``, or it could not mint its :class:`ZeroMorphism`.

    The coefficients are floats, so the collection is exact only where the
    float arithmetic is: ``0.1A + 0.2A − 0.3A`` leaves ``5.55e-17·A``, not the
    zero. That is recorded (``test_linear_combination.py`` c05), never hidden
    behind a tolerance in ``__eq__``.
    """
    words: list[tuple[float, LinearOperator]] = []
    carriers: list[object] = []
    entered: list[object] = []
    for coefficient, op in terms:
        _require_apply(op, "OperatorSum")
        c = float(coefficient)
        carriers.append(op)
        if isinstance(op, OperatorSum):
            entered.extend(w for _, w in op.terms)
            if c != 0.0:
                words.extend((c * ci, wi) for ci, wi in op.terms)
            continue
        entered.append(op)
        if c != 0.0 and not isinstance(op, (ZeroMorphism, ZeroOperator)):
            words.append((c, op))
    agreed_domain = _agreed_space(tuple(carriers), "domain", "OperatorSum")
    agreed_codomain = _agreed_space(tuple(carriers), "codomain", "OperatorSum")
    placed = [(c, _placed(w, agreed_domain, agreed_codomain)) for c, w in words]
    carriers.extend(w for (_, w), (_, old) in zip(placed, words) if w is not old)
    agreed_domain = _agreed_space(tuple(carriers), "domain", "OperatorSum")
    agreed_codomain = _agreed_space(tuple(carriers), "codomain", "OperatorSum")
    collected: dict[Hashable, list] = {}
    for c, w in placed:
        slot = collected.get(key := _algebra_key(w))
        if slot is None:
            collected[key] = [c, w]
        else:
            slot[0] += c
    surviving = tuple((c, w) for c, w in collected.values() if c != 0.0)
    if not surviving:
        return _zero_of(entered, agreed_domain, agreed_codomain)
    if len(surviving) == 1:
        c, w = surviving[0]
        if c == 1.0 and _ends(w) == (agreed_domain, agreed_codomain):
            return w
    return OperatorSum(surviving, domain=agreed_domain, codomain=agreed_codomain)


def _zero_of(
    entered: list[object],
    domain: Optional["FunctionSpace"],
    codomain: Optional["FunctionSpace"],
) -> "LinearOperator":
    r"""The zero map of a combination whose every term cancelled or was zero.

    :class:`ZeroMorphism` on the agreed spaces; the unplaced
    :class:`ZeroOperator` when every operand awaits its ends (:func:`unplaced`
    or an interim field), so the zero has none to take; otherwise a refusal.

    SCOPE-BOUNDARY[guard] machinery: every operator end a space, so that a
    non-pointwise operator always brings both (numerics_untangling.md ruling
    26, case (1)). ruling: the S2 gate spec's Q3, the orchestrator, 2026-10-20
    (the plan's calls under ruling 51). revisit: when every end is bound, this
    refusal cannot fire.
    """
    if domain is not None and codomain is not None:
        zero: LinearOperator = ZeroMorphism(domain=domain, codomain=codomain)
    elif all(unplaced(op) or _interim_field(op) for op in entered):
        zero = ZeroOperator()
    else:
        raise ValueError(
            f"OperatorSum: the zero combination of "
            f"{', '.join(sorted({type(op).__name__ for op in entered}))} has no "
            f"bound spaces, so its ZeroMorphism cannot be minted. Bind the "
            f"operator's domain and codomain (a declared scope edge: every "
            f"operator end a space is ruling 26, not yet built)."
        )
    return zero


class OperatorSum(_KeyedEquality, LinearOperator[Domain, Codomain]):  # concept: compose | role: arm | kind: morphism.operator
    r"""A formal linear combination :math:`\sum_i c_i\,w_i` of operator words.

    The element of the free vector space on operator words, :math:`V \to W`:
    :attr:`terms` holds the ``(coefficient, word)`` pairs, each word an atom
    or an :class:`OperatorProduct`, never a sum, never zero, no two with the
    same :func:`_algebra_key`. Equality and the hash read the MULTISET of
    terms and the ends (``A + B == B + A``); the insertion order is kept only
    for the floating-point fold of :meth:`apply`.

    The two ends are STORED and not derived from the terms: a sum is an element of the hom-set
    agreed over everything that ENTERED it (an absorbed zero, a cancelled term, a flattened inner
    sum), so a spaceless term plus a placed zero is a one-term sum on the zero's spaces, which no
    function of the surviving terms returns.

    ELEGANCE-DEBT[ends] #330 (W2b): the ends are the hand-held ``_domain`` and ``_codomain``; this retires
    in W2b, the unit that makes *unplaced* a state of an operator, when the sum takes the one
    mechanism, :class:`StoredEndsOperator`.

    Minted by :func:`linear_combination` — every ``+``, ``-``, ``α *`` routes
    there — which normalises; constructing the class directly is reserved to
    that function (its terms must already be collected).

    Every capability is the linear law over the terms, read once:

    * :meth:`apply` :math:`= \sum_i c_i\,w_i(x)`, a LEFT FOLD in insertion
      order, so a left-nested spelling ``((A − S) − N) − B`` applies as
      ``((Ax − Sx) − Nx) − Bx``, bit for bit what the binary sum computed.
      The fold multiplies only where :math:`c \ne \pm 1` (a −1 is a
      subtraction, bit-identical to adding :math:`(-1)\,w(x)`), and it
      accumulates in place into a buffer it allocated itself, never into an
      operand's output (``test_composition_cost.py`` holds the allocation at
      ≤ 4 vectors per degree of freedom);
    * :meth:`apply_transpose`, :meth:`dual`, :attr:`is_assemblable`,
      :attr:`is_adjointable`: the
      fold of the terms' own;
    * :attr:`is_invertible`: only a ONE-term combination with an invertible
      word, :math:`(cA)^{-1} = c^{-1}A^{-1}`. A sum of two or more terms has
      no inverse of its own (ruling 50): its inverse is named by its
      splitting, :class:`~orpheus.numerics.green_operator.GreenOperator`
      ``(M, N)`` for :math:`A = M - N`.

    The Hilbert adjoint is the base's :math:`\sharp \circ \text{dual} \circ
    \flat`, taken ONCE at the combination's ends, with the dual distributed
    over the terms (ruling 53's precise form). The literal distribution
    :math:`\sum_i c_i\,w_i^{*}` is a theorem only where every term is bound
    to a non-degenerate metric: a spaceless pointwise term on a dense metric
    misses reciprocity by 1.26e-3 under it (#625), which the once-at-the-ends
    form does not.
    """

    def __init__(
        self,
        terms: "tuple[tuple[float, LinearOperator], ...]",
        *,
        domain: Optional["FunctionSpace"],
        codomain: Optional["FunctionSpace"],
    ) -> None:
        self._terms: Final = terms
        self._domain: Final = domain
        self._codomain: Final = codomain

    @property
    def terms(self) -> "tuple[tuple[float, LinearOperator], ...]":
        """The ``(coefficient, word)`` pairs, in first-insertion order."""
        return self._terms

    @property
    def operands(self) -> "tuple[LinearOperator, ...]":
        r"""The operators of the terms, in order."""
        return tuple(w for _, w in self.terms)

    @property
    def domain(self) -> Optional["FunctionSpace"]:
        return self._domain

    @property
    def codomain(self) -> Optional["FunctionSpace"]:
        return self._codomain

    def descends_by_law(self, identification: Identification) -> Optional[DescentVerdict]:
        return all_proven(self.operands, identification)

    def _algebra_key(self) -> Hashable:
        return (
            "+",
            frozenset((_algebra_key(w), c) for c, w in self._terms),
            self._domain,
            self._codomain,
        )

    def apply(self, x: Domain, /, *args: Any, **kwargs: Any) -> Codomain:
        if len(self._terms) == 1:
            return self._apply_scaled(x, *args, **kwargs)
        if args or kwargs:
            raise TypeError(
                f"OperatorSum.apply: a combination of {len(self._terms)} terms "
                f"takes one operand; got the extra arguments "
                f"{args!r} {sorted(kwargs)!r}."
            )
        return _left_fold(self._terms, lambda w: w.apply(x))

    def _apply_scaled(self, x: Domain, /, *args: Any, **kwargs: Any) -> Codomain:
        r"""The one-term action :math:`c\,w(x)`, its extra arguments forwarded.

        A seed ``initial_guess`` lives in the OUTPUT space of :math:`c\,w`, so
        the word's own solve is seeded with it divided by :math:`c`:
        :math:`(\alpha A)^{-1} = \alpha^{-1}A^{-1}` seeds :math:`A^{-1}` with
        :math:`\alpha x_0` (the S2 spec's Q4; its witness is c30).
        """
        c, w = self._terms[0]
        seed = kwargs.get("initial_guess")
        if seed is not None:
            kwargs = {**kwargs, "initial_guess": seed / c}
        return c * w.apply(x, *args, **kwargs)

    def _adjointable_terms(self, verb: str) -> "tuple[tuple[float, SupportsAdjoint], ...]":
        # The checked bridge, once per call: (Σ cᵢwᵢ)ᵀ = Σ cᵢwᵢᵀ needs every term's.
        terms = tuple((c, w) for c, w in self._terms if adjointable(w))
        if len(terms) != len(self._terms):
            raise MissingAdjoint(_capability_refusal(
                f"OperatorSum.{verb}", "every term to transpose", "(Σ cᵢwᵢ)ᵀ = Σ cᵢwᵢᵀ",
                (w for _, w in self._terms), "is_adjointable",
            ))
        return terms

    def apply_transpose(self, y: Codomain, /, *args: Any, **kwargs: Any) -> Domain:
        terms = self._adjointable_terms("apply_transpose")
        if len(terms) == 1:
            c, w = terms[0]
            seed = kwargs.get("initial_guess")
            if seed is not None:  # the seed lives in the output of cAᵀ, as in apply
                kwargs = {**kwargs, "initial_guess": seed / c}
            return c * w.apply_transpose(y, *args, **kwargs)
        if args or kwargs:
            raise TypeError(
                "OperatorSum.apply_transpose: a combination of two or more "
                "terms takes one operand."
            )
        return _left_fold(terms, lambda w: w.apply_transpose(y))

    @property
    def is_adjointable(self) -> bool:
        return all(w.is_adjointable for _, w in self._terms)

    @property
    def is_metric_free_adjoint(self) -> bool:
        # A combination of metric-free operators is metric-free (derived).
        return all(part.is_metric_free_adjoint for part in self.operands)

    def _adjoint(self, relative_to: Identification) -> "LinearOperator[Codomain, Domain]":
        r"""The value rule of :math:`A^d`; on a combination whose adjoint is metric-free (:attr:`is_metric_free_adjoint`, the one question the predicate asks too), the combination of their adjoints.

        The canonical maps are closed under linear combination and the adjoint
        is linear on them: :math:`(\sum_i c_i K_i)^{*} = \sum_i \bar c_i K_i^{*}`
        (the coefficients are real), so ``(2.5 * id_V).H`` is ``2.5 * id_V``.
        Any other sum keeps the wrapper: the adjoint does not distribute over a
        general sum (``operator-adjoint-composites``, "Why not distribute"; SQ42, SQ50).

        (The quotient (orbit-space) adjoint of a mixed sum, which reads the kernel, is W3's.)"""
        if self.is_metric_free_adjoint:
            return linear_combination((c, w.adjoint(relative_to)) for c, w in self._terms)
        return super()._adjoint(relative_to)

    def dual(self) -> "LinearOperator[Codomain, Domain]":
        r"""Return :math:`(\sum_i c_i w_i)^{\mathsf T} = \sum_i c_i w_i^{\mathsf T}`.

        The dual distributes over the terms exactly, with no metric anywhere
        (ruling 53). The combination of the duals carries the dual spaces of
        this one's ends through the absorbed zero map between them, so a sum
        whose every term is spaceless keeps the spaces an absorbed zero gave
        it.
        """
        dual_terms: list[tuple[float, LinearOperator]] = [
            (c, w.dual()) for c, w in self._adjointable_terms("dual")
        ]
        if self._domain is not None and self._codomain is not None:
            dual_terms.append(
                (1.0, ZeroMorphism(domain=self._codomain.dual(), codomain=self._domain.dual()))
            )
        return linear_combination(dual_terms)

    @property
    def is_invertible(self) -> bool:
        r"""``True`` iff this is ONE term :math:`cA` with :math:`A` invertible.

        :math:`(cA)^{-1} = c^{-1}A^{-1}` is algebra-closed. A sum of two or
        more terms has no inverse of its own (ruling 50): there is no
        algorithm for :math:`(A + B)^{-1}` from the terms, and the
        preconditioned splitting that does invert it needs a SPLIT the sum
        does not carry — which term is implicit is the Strategy's choice,
        never the spelling's.
        """
        return len(self._terms) == 1 and self._terms[0][1].is_invertible

    def inverse_descends_by_law(self, identification: Identification) -> Optional[DescentVerdict]:
        r"""A one-term combination :math:`cA`, :math:`c \neq 0`, has the inverse :math:`c^{-1}A^{-1}`: the term's (:func:`inverse_descent_proof`). A sum of two or more terms states nothing (its inverse is a Green)."""
        if len(self.terms) != 1 or self.terms[0][0] == 0:
            return None
        return inverse_descent_proof(self.terms[0][1], identification)

    def inverse(self) -> "LinearOperator[Codomain, Domain]":
        r"""Return :math:`(cA)^{-1} = c^{-1}A^{-1}`, or refuse a true sum."""
        if len(self._terms) != 1:
            raise NotInvertible(
                f"OperatorSum.inverse: a sum of {len(self._terms)} terms has no "
                f"inverse of its own. Name its splitting A = M − N and build "
                f"GreenOperator(M, N) (numerics_untangling.md ruling 50); a "
                f"Strategy mints it from its splitting, which in S_N is "
                f"Splitting.green (ruling 65)."
            )
        c, w = self._terms[0]
        if not invertible(w):
            raise NotInvertible(
                f"OperatorSum.inverse: (cA)^{{-1}} = c^{{-1}}A^{{-1}} needs an "
                f"invertible A; {type(w).__name__}.is_invertible is False."
            )
        return linear_combination(((1.0 / c, w.inverse()),))

    @property
    def is_assemblable(self) -> bool:
        return all(w.is_assemblable for _, w in self._terms)

    def __repr__(self) -> str:
        return "(" + " + ".join(f"{c!r}·{w!r}" for c, w in self._terms) + ")"


def _left_fold(
    terms: "tuple[tuple[float, _Word], ...]",
    act: "Callable[[_Word], Any]",
) -> Any:
    r"""The left fold :math:`((c_1 a_1 + c_2 a_2) + c_3 a_3) + \cdots`, :math:`a_i = \mathrm{act}(w_i)`.

    The rounding of every multi-term action is fixed here, once: the left
    association in insertion order; after the first term a coefficient
    :math:`\pm 1` is applied as an addition or a subtraction (no multiply, no
    negated temporary), any other coefficient multiplied in; the first term
    is multiplied by its coefficient unless that is 1. The accumulator is mutated only once it
    is a value the fold's own arithmetic produced, never an operand's output
    (which may be the operand's input, or a buffer the operand keeps), so the
    remaining terms accumulate into it in place. In place is taken only
    where it is the out-of-place result exactly (:func:`_accumulates_in_place`),
    so the fold's VALUE never depends on the optimisation.
    """
    iterator = iter(terms)
    c, w = next(iterator)
    accumulator = act(w)
    owned = c != 1.0
    if owned:
        accumulator = c * accumulator
    for c, w in iterator:
        value = act(w)
        if owned and _accumulates_in_place(accumulator, value):
            if c == -1.0:
                accumulator -= value
            else:
                accumulator += value if c == 1.0 else c * value
        else:
            accumulator = (
                accumulator - value if c == -1.0
                else accumulator + (value if c == 1.0 else c * value)
            )
            owned = True
        del value
    return accumulator


def _accumulates_in_place(accumulator: Any, value: Any) -> bool:
    r"""Whether ``accumulator += value`` is ``accumulator + value``, exactly.

    NumPy's in-place operators keep the accumulator's shape and dtype, so they
    differ from the out-of-place sum when a later term broadcasts wider or
    promotes the dtype (`[M]` the S2 qa review: a wider broadcast raises, a
    float32 accumulator silently stays float32). A typed carrier with no
    in-place operator falls back to the out-of-place one, which is exact.
    """
    if not (isinstance(accumulator, np.ndarray) and isinstance(value, np.ndarray)):
        return not isinstance(accumulator, np.ndarray)
    return (
        np.result_type(accumulator, value) == accumulator.dtype
        and np.broadcast_shapes(accumulator.shape, value.shape) == accumulator.shape
    )


def composition(*operators: "LinearOperator") -> "LinearOperator":
    r"""Return :math:`A_1 A_2 \cdots A_n`, normalised — the one constructor of a word.

    Every ``@`` routes here. An operand that is an :class:`OperatorProduct`
    is FLATTENED (associativity: ``(AB)C`` and ``A(BC)`` are one word), and
    a one-term combination :math:`cW` gives its coefficient to the result
    and its word to the factors (:math:`A(\alpha B) = \alpha(AB)`) when the
    word carries the combination's ends (a spaceless word whose spaces an
    absorbed zero supplied stays one factor, ends and all). A sum of
    two or more terms is ONE factor: composition is not distributed. A factor
    that awaits its ends (an unplaced :class:`CanonicalMap`) is REPLACED by its
    placed component on the spaces its neighbours agree on
    (:func:`_placed_factors`), and is kept as a factor: the unit law is not
    claimed.
    """
    coefficient = 1.0
    factors: list[LinearOperator] = []
    for op in operators:
        _require_apply(op, "OperatorProduct")
        # A one-term combination gives up its coefficient only when its word
        # carries the combination's own ends (the collapse test of
        # :func:`linear_combination`); a word that is spaceless where the
        # combination is bound stays inside it, so its ends are not lost.
        if isinstance(op, OperatorSum) and len(op.terms) == 1 and _ends(op.terms[0][1]) == _ends(op):
            c, op = op.terms[0]
            coefficient *= c
        if isinstance(op, OperatorProduct):
            factors.extend(op.factors)
        else:
            factors.append(op)
    placed = _placed_factors(tuple(factors))
    word = placed[0] if len(placed) == 1 else OperatorProduct(placed)
    return word if coefficient == 1.0 else linear_combination(((coefficient, word),))


class OperatorProduct(_KeyedEquality, LinearOperator[Domain, Codomain]):  # concept: compose | role: arm | kind: morphism.operator
    r"""A word :math:`A_1 A_2 \cdots A_n` of operators, :math:`n \ge 2`.

    The element of the free monoid: :attr:`factors` holds the factors left
    to right, no factor a product, no factor a one-term combination (its
    coefficient moved to the enclosing combination). Equality and the hash
    read the tuple of the factors' keys. Minted by :func:`composition` —
    every ``@`` routes there.

    The ends: :attr:`domain` is the rightmost factor's that speaks, and
    :attr:`codomain` the leftmost's. A factor that passes its neighbour's
    space through (:func:`contributes_no_ends`: an unplaced identity, which
    acts at its operand's space, or a field built without one) speaks for
    neither end; an unplaced zero determines no space, so it speaks and
    answers ``None``. The adjacent-ends law is checked at construction through
    the same pass-through, so ``A @ I @ B`` with ``I`` unplaced checks ``A``
    against ``B``.

    Laws, as folds over the factors:

    * :meth:`apply`: right to left, :math:`A_1(A_2(\cdots A_n x))`;
    * :meth:`solve`: :math:`A_n^{-1} \cdots A_1^{-1}`, through each factor's
      canonical surface ``.inverse().apply``; :meth:`inverse` wraps it as
      :class:`InverseOperator`;
    * :meth:`apply_transpose`: left to right,
      :math:`A_n^{\mathsf T}(\cdots A_1^{\mathsf T} y)`; :meth:`dual` the
      reversed word of the factors' duals;
    * :attr:`is_assemblable`: every factor emits (the law
      :math:`[A_1 \cdots A_n] = [A_1] \cdots [A_n]` lives downstream, in
      :func:`~orpheus.numerics.assembled_operator.assemble`).

    The Hilbert adjoint is the base's, taken ONCE at the word's ends (ruling
    53's precise form). The reversed word of the factors' adjoints
    :math:`A_n^{*} \cdots A_1^{*}` inserts :math:`\flat \sharp = G G^{+}` at
    every middle space, a projector where the middle metric is singular
    (the S\ :sub:`N` partial-current trace until S6): 6.4e-2 off
    reciprocity on such a middle, which the once-at-the-ends form is not.
    """

    def __init__(self, factors: "tuple[LinearOperator, ...]") -> None:
        self._factors: Final = factors
        # The adjacent-ends law, right to left, a factor that contributes no
        # ends passing its operand's space through.
        passing = getattr(factors[-1], "codomain", None)
        for left in reversed(factors[:-1]):
            if contributes_no_ends(left):
                continue
            left_domain = getattr(left, "domain", None)
            if left_domain is not None and passing is not None and left_domain != passing:
                raise IncompatibleOperatorComposition(
                    f"OperatorProduct requires each factor's domain to equal "
                    f"the codomain of the factors to its right; "
                    f"{type(left).__name__} declares domain {left_domain!r} "
                    f"against {passing!r}."
                )
            passing = getattr(left, "codomain", None)

    @property
    def factors(self) -> "tuple[LinearOperator, ...]":
        """The factors, left to right (``A @ B`` is ``(A, B)``)."""
        return self._factors

    @property
    def operands(self) -> "tuple[LinearOperator, ...]":
        r"""The factors of the word, left to right."""
        return self.factors

    @property
    def domain(self) -> Optional["FunctionSpace"]:
        for factor in reversed(self._factors):
            if not contributes_no_ends(factor):
                return getattr(factor, "domain", None)
        return None

    @property
    def codomain(self) -> Optional["FunctionSpace"]:
        for factor in self._factors:
            if not contributes_no_ends(factor):
                return getattr(factor, "codomain", None)
        return None

    def descends_by_law(self, identification: Identification) -> Optional[DescentVerdict]:
        return all_proven(self.operands, identification)

    def _algebra_key(self) -> Hashable:
        return ("@",) + tuple(_algebra_key(f) for f in self._factors)

    def apply(self, x: Domain, /) -> Codomain:
        value: Any = x
        for factor in reversed(self._factors):
            value = factor.apply(value)
        return value

    def solve(self, b: Codomain, /) -> Domain:
        r"""Solve :math:`(A_1 \cdots A_n)\,x = b` as :math:`A_n^{-1}(\cdots A_1^{-1} b)`."""
        if not self.is_invertible:
            raise NotInvertible(_capability_refusal(
                "OperatorProduct.solve", "every factor to be invertible",
                "(A₁…Aₙ)⁻¹ = Aₙ⁻¹…A₁⁻¹", self._factors, "is_invertible",
            ))
        value: Any = b
        for factor in self._factors:
            value = cast("SupportsInverse", factor).inverse().apply(value)
        return value

    def _adjointable_factors(self, verb: str) -> "tuple[SupportsAdjoint, ...]":
        # The checked bridge, once per call: (A₁…Aₙ)ᵀ needs every factor's.
        factors = tuple(f for f in self._factors if adjointable(f))
        if len(factors) != len(self._factors):
            raise MissingAdjoint(_capability_refusal(
                f"OperatorProduct.{verb}", "every factor to transpose",
                "(A₁…Aₙ)ᵀ = Aₙᵀ…A₁ᵀ", self._factors, "is_adjointable",
            ))
        return factors

    def apply_transpose(self, y: Codomain, /) -> Domain:
        value: Any = y
        for factor in self._adjointable_factors("apply_transpose"):
            value = factor.apply_transpose(value)
        return value

    def solve_transpose(self, y: Domain, /) -> Codomain:
        r"""Solve :math:`(A_1 \cdots A_n)^{\mathsf T} x = y` as :math:`A_1^{-\mathsf T}(\cdots A_n^{-\mathsf T} y)`."""
        if not self.is_transpose_invertible:
            raise NotInvertible(
                "OperatorProduct.solve_transpose requires every factor's "
                "inverse to transpose ((A₁…Aₙ)⁻ᵀ = A₁⁻ᵀ…Aₙ⁻ᵀ); "
                + ", ".join(type(f).__name__ for f in self._factors)
                + "."
            )
        value: Any = y
        for factor in reversed(self._factors):
            inverse = cast("SupportsInverse", factor).inverse()
            if not adjointable(inverse):  # excluded by is_transpose_invertible above
                raise NotInvertible(f"{type(factor).__name__}'s inverse has no transpose.")
            value = inverse.apply_transpose(value)
        return value

    @property
    def is_invertible(self) -> bool:
        return all(f.is_invertible for f in self._factors)

    @property
    def is_transpose_invertible(self) -> bool:
        return all(_inverse_transposes(f) for f in self._factors)

    def inverse_descends_by_law(self, identification: Identification) -> Optional[DescentVerdict]:
        r"""The inverse of a word is the word of the factors' inverses in reverse order: proven to descend where each factor's inverse is (:func:`inverse_descent_proof`), and no statement otherwise."""
        proven = all(inverse_descent_proof(factor, identification) is DescentVerdict.DESCENDS for factor in self.factors)
        return DescentVerdict.DESCENDS if proven else None

    def inverse(self) -> "InverseOperator":
        r"""Return :math:`(A_1 \cdots A_n)^{-1}`, the generic family member wrapping this word.

        ``inverse().apply(q)`` delegates to :meth:`solve`; the wrapper adds
        the family's seeded-apply contract (#285) and the object-identity
        involution. (The ALGEBRA-CLOSED inverses — a permutation's, the
        identity's, a one-term combination's — are first-class forward
        operators in their own structure and stay unwrapped.)
        """
        if not self.is_invertible:
            raise NotInvertible(_capability_refusal(
                "OperatorProduct.inverse", "every factor to be invertible",
                "(A₁…Aₙ)⁻¹ = Aₙ⁻¹…A₁⁻¹", self._factors, "is_invertible",
            ))
        return InverseOperator(self)

    @property
    def is_adjointable(self) -> bool:
        return all(f.is_adjointable for f in self._factors)

    @property
    def is_metric_free_adjoint(self) -> bool:
        # A word of metric-free operators is metric-free (derived).
        return all(part.is_metric_free_adjoint for part in self.operands)

    def dual(self) -> "LinearOperator[Codomain, Domain]":
        r"""Return :math:`(A_1 \cdots A_n)^{\mathsf T} = A_n^{\mathsf T} \cdots A_1^{\mathsf T}`, exact (ruling 53)."""
        return composition(*(f.dual() for f in reversed(self._adjointable_factors("dual"))))

    @property
    def is_assemblable(self) -> bool:
        return all(f.is_assemblable for f in self._factors)

    def __repr__(self) -> str:
        return "(" + " @ ".join(repr(f) for f in self._factors) + ")"


class FusedAtom(LinearOperator[Domain, Codomain]):  # concept: algorithm | role: weld | kind: morphism.operator | welded: algorithm, compose
    r"""An atom that realises an algebraic expression with an action of its own.

    The free algebra never fuses (numerics_untangling.md ruling 52): ``+`` and
    ``@`` build combinations and words, never a realisation chosen by a type
    test on the operands. Where a method needs an expression realised by a
    faster or direct action — the WDD sweep for :math:`L + C`, the scheduled
    forward substitution for :math:`L + C - B_{\rm lower}`, the moment-emitting
    sweep for :math:`P\,A^{-1}` — its OWNER builds an atom carrying that action,
    and the atom states the expression it realises as :meth:`expansion`.

    Everything the atom does not realise itself is its expansion's, read from
    ONE cached expansion: the ends, the transpose (through the expansion's
    dual arrow), the adjointability and metric-freeness, and assemblability.
    A subclass overrides a face
    only where it has a realisation of its own (the sweep atom's
    :math:`M(\sigma)^{\mathsf T}`), so a capability its expansion gains reaches
    the atom with no edit here; the assembly functor reads the expansion too.
    """

    @abstractmethod
    def expansion(self) -> "LinearOperator[Domain, Codomain]":
        """The plain combination or word this atom realises."""

    @cached_property
    def expanded(self) -> "LinearOperator[Domain, Codomain]":
        """The ONE cached :meth:`expansion` every non-realised face reads."""
        return self.expansion()

    def _check_expansion_agrees(self) -> None:
        """Evaluate :attr:`expanded` at construction: the expansion's agreement law refuses a mis-spaced pair here, not on the first ``.domain`` read."""
        self.expanded

    def descends_by_law(self, identification: Identification) -> Optional[DescentVerdict]:
        return descent_proof(self.expanded, identification)

    @property
    def operands(self) -> "tuple[LinearOperator, ...]":
        r"""The word this atom is the fused form of."""
        return (self.expanded,)

    @property
    def domain(self) -> Optional["FunctionSpace"]:
        return self.expanded.domain

    @property
    def codomain(self) -> Optional["FunctionSpace"]:
        return self.expanded.codomain

    def apply_transpose(self, y: Codomain, /) -> Domain:
        # The expansion's dual arrow; its construction refuses (MissingAdjoint)
        # an expression with a part that does not transpose.
        return self.expanded.dual().apply(y)

    @property
    def is_adjointable(self) -> bool:
        return self.expanded.is_adjointable

    @property
    def is_metric_free_adjoint(self) -> bool:
        return all(part.is_metric_free_adjoint for part in self.operands)

    @final
    @property
    def is_assemblable(self) -> bool:
        # Final: an atom realises an ACTION of its own; its assembly is its
        # expansion's, always (ruling 52, read at the S3 review).
        return self.expanded.is_assemblable


class PointwiseOperator(LinearOperator[Domain, Domain]):  # concept: multiplier | role: head | kind: morphism.operator
    r"""The multiplier family: multiplication by a coefficient function on one space.

    A member is the field :math:`M_f` of a function :math:`f` (:class:`~orpheus.numerics.elementary_operators.DiagonalOperator`):
    each output entry depends only on the SAME input entry, so nothing
    couples and nothing is transposed across. The bound, typed-carrier
    realization the transport layer documents is
    :class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`;
    this base is the engine stratum. The identity and the zero are the
    constants of this family, but they are :class:`CanonicalMap` members: they
    name no space of their own and a neighbour places them, which a field
    never is (a field is an element of its space's function algebra, so it
    names its space).

    The laws the type declares:

    * **The ends are the field's space.** :attr:`domain` and :attr:`codomain`
      answer the space the field was built on. A field built without one
      (the interim, :func:`_interim_field`) answers ``None`` BY LAW and acts
      at its operand's space, obtained at operation time; the sum and the
      product skip it exactly as they skip an unplaced identity.
    * **The transpose is the operator:** ``A.dual()`` acts as ``A``
      (each output entry depends only on the same input entry), so every
      member is adjointable in the Euclidean sense.
    * **The Hilbert adjoint needs a metric.** A field commutes only with
      DIAGONAL metrics, so on a dense-metric space its Hilbert adjoint is
      :math:`G^{+} D G \ne D` (`[M]` issue #625: a 1.4e-3 reciprocity miss on a
      3×3 dense metric); a member without a space has no metric to take it
      against, so its ``.H`` refuses, and it meets a metric only inside a
      composite whose bound ends pose the adjoint (numerics_untangling.md
      ruling 53). (Real coefficients throughout: the complexification thread
      revisits at Campaign 2's resolvent.)

    The boundary of the family is the commutation theorem, not endomorphy:
    :class:`~orpheus.numerics.elementary_operators.PermutationOperator` is
    endomorphic and acts on many spaces, yet permuting does NOT commute with a
    general diagonal metric, so its adjoint genuinely needs the spaces: it is
    correctly NOT a member. Bound multipliers (``MultiplicationOperator``,
    :class:`RieszLeg`) are pointwise in ACTION but defined by a
    space's data: they stay bound classes.
    """

    @property
    def domain(self) -> Optional["FunctionSpace"]:
        r"""``None`` BY LAW for a member built without a space (the interim)."""
        return None

    @property
    def codomain(self) -> Optional["FunctionSpace"]:
        r"""``None`` BY LAW for a member built without a space (the interim)."""
        return None

    @property
    def is_adjointable(self) -> bool:
        return True  # the Euclidean transpose of a real multiplier is itself


def _interim_field(op: object) -> bool:
    r"""Whether ``op`` is a field built without its space, which acts at its operand's space.

    ELEGANCE-DEBT[ends] #330 (W2b): a field's space is required at construction, which
    retires this reader and the interim with it (the 138 constructions without
    a space are W2b's); until then such a field is skipped by the sum and the
    product, and it is not :func:`unplaced`: a neighbour never places it.
    """
    return isinstance(op, PointwiseOperator) and op.domain is None


class CanonicalMap(_KeyedEquality, LinearOperator[Domain, Codomain]):  # concept: canonical-map | role: head | kind: morphism.operator
    r"""A map determined by its ends alone: the identity :math:`\mathrm{id}_V : V \to V` and the zero :math:`0_{V,W} : V \to W`.

    One class each, in two states. UNPLACED, the map names no space: it acts
    on every operand, its ends are ``None``, and a sum or a product that holds
    it REPLACES it by its placed component on the spaces its neighbours already
    hold (:func:`_placed`; no space is ever built for it). PLACED, the map is
    the component, an ordinary operator with ends. :meth:`placed_on` is the
    explicit placement, and refuses (:class:`IncompatibleOperatorComposition`)
    what :meth:`admits` refuses: the identity maps a space to itself only, the
    zero admits every pair.

    The class holds one datum, the placement: ``None``, or the pair
    ``(domain, codomain)``, from which both ends are read. It is not a
    :class:`StoredEndsOperator`, whose setter refuses the ``None`` an unplaced
    map answers. Equality reads the class and the placement, so two unplaced
    identities are equal and collect in a sum, two identities placed on equal
    spaces are equal, and a placed and an unplaced one are different.

    Every canonical map commutes with every metric, so
    :attr:`is_metric_free_adjoint` holds and the adjoint is the canonical map
    of the swapped ends (:math:`\mathrm{id}_V^{*} = \mathrm{id}_V`,
    :math:`0_{V,W}^{*} = 0_{W,V}`), the dual the canonical map on the dual ends.
    Unplaced, both are the map itself.
    """

    def __init__(self, placement: "Optional[tuple[FunctionSpace, FunctionSpace]]" = None) -> None:
        if placement is not None:
            domain, codomain = placement
            for name, space in (("domain", domain), ("codomain", codomain)):
                if not isinstance(space, FunctionSpace):
                    raise TypeError(
                        f"{type(self).__name__}: the {name} of a placement is a FunctionSpace; got {space!r}."
                    )
            if not self.admits(domain, codomain):
                raise IncompatibleOperatorComposition(
                    f"{type(self).__name__} cannot be placed on the pair domain {domain!r}, codomain {codomain!r}."
                )
        self._placement: Final = placement

    @abstractmethod
    def apply(self, x: Domain, /) -> Codomain:
        r"""Return the map's action; every canonical map defines its own."""

    @abstractmethod
    def admits(self, domain: "FunctionSpace", codomain: "FunctionSpace") -> bool:
        r"""Whether this map can be placed on ``domain`` and ``codomain``."""

    @abstractmethod
    def _determined_on(
        self, domain: "Optional[FunctionSpace]", codomain: "Optional[FunctionSpace]",
    ) -> "Optional[tuple[FunctionSpace, FunctionSpace]]":
        r"""The ends that two neighbours' spaces, each possibly undetermined, fix for this map, or ``None``."""

    @property
    def domain(self) -> "Optional[FunctionSpace]":
        return None if self._placement is None else self._placement[0]

    @property
    def codomain(self) -> "Optional[FunctionSpace]":
        return None if self._placement is None else self._placement[1]

    def placed_on(self, domain: "FunctionSpace", codomain: "FunctionSpace") -> Self:
        r"""Return the component of this family on ``domain`` and ``codomain``: a new object of the same class, placed.

        Raises
        ------
        TypeError
            An end is not a :class:`~orpheus.numerics.space.FunctionSpace`.
        IncompatibleOperatorComposition
            :meth:`admits` is False for the pair.
        """
        return type(self)((domain, codomain))

    def _algebra_key(self) -> Hashable:
        return (type(self).__name__, self._placement)

    @property
    def is_adjointable(self) -> bool:
        return True

    @property
    def is_metric_free_adjoint(self) -> bool:
        return True  # a canonical map commutes with every metric

    def _adjoint(self, relative_to: Identification) -> "CanonicalMap":
        r"""The canonical map of the ends ``(d.adjoint_end(codomain), d.adjoint_end(domain))`` relative to ``d``; for ``WHOLE`` the swapped ends. The map itself where unplaced or an endomorphism."""
        if self._placement is None:
            return self
        domain, codomain = self._placement
        ends = (relative_to.adjoint_end(codomain), relative_to.adjoint_end(domain))
        return self if ends == (domain, codomain) else self.placed_on(*ends)

    def dual(self) -> "CanonicalMap":
        r"""The canonical map on the dual ends, :math:`W^{*} \to V^{*}`; the map itself where unplaced."""
        if self._placement is None:
            return self
        domain, codomain = self._placement
        return self.placed_on(codomain.dual(), domain.dual())

    @property
    def is_assemblable(self) -> bool:
        return self._placement is not None  # an unplaced map has no extent to emit

    def __repr__(self) -> str:
        if self._placement is None:
            return f"{type(self).__name__}()"
        return f"{type(self).__name__}.placed_on({self._placement[0]!r}, {self._placement[1]!r})"


class IdentityOperator(CanonicalMap[Domain, Domain]):  # concept: canonical-map | role: arm | kind: morphism.operator
    r"""The identity :math:`I\,x = x`: :math:`\mathrm{id}_V : V \to V` once placed, the unit of composition.

    It maps a space to itself only, so a neighbour that determines ONE space
    places it (:meth:`_determined_on`), and a pair of two unequal spaces
    refuses it. Both laws are ALGEBRA-CLOSED: :meth:`inverse` and
    :meth:`~CanonicalMap.adjoint` return this very instance, and there is no
    ``solve`` verb to keep (solving with the identity IS applying its
    inverse, itself).
    """

    def apply(self, x: Domain, /) -> Domain:
        return x

    def apply_transpose(self, x: Domain, /) -> Domain:
        return x

    def admits(self, domain: "FunctionSpace", codomain: "FunctionSpace") -> bool:
        return domain == codomain

    def _determined_on(
        self, domain: "Optional[FunctionSpace]", codomain: "Optional[FunctionSpace]",
    ) -> "Optional[tuple[FunctionSpace, FunctionSpace]]":
        space = domain if domain is not None else codomain
        if space is None:
            return None
        return (space, space) if domain is None or codomain is None else (domain, codomain)

    @property
    def is_invertible(self) -> bool:
        return True  # I^{-1} = I

    def inverse(self) -> "IdentityOperator[Domain]":
        r"""Return :math:`I^{-1} = I`, this very instance."""
        return self


class ZeroOperator(CanonicalMap[Domain, Codomain]):  # concept: canonical-map | role: arm | kind: morphism.operator
    r"""The zero :math:`0\,x = 0`: :math:`0_{V,W} : V \to W` once placed, the absorbing element of a sum.

    A zero is determined by BOTH its ends, so a neighbour places it only where
    two spaces are determined, and it admits every pair. Unplaced it is the
    endomorphic zero of the operand's own space (``0.0 * x`` echoes the
    operand); placed it is the zero of the CODOMAIN, shape and payload tail
    as :class:`ZeroMorphism`, the declared twin it is kept equal to until
    W2b deletes that class.

    STRUCTURALLY non-invertible, the singular map par excellence, so it
    declares no ``inverse()`` at all: misuse is a static error, the honest
    surface for a type whose inverse does not exist mathematically (Design C;
    a raising stub would be the harmful-stub anti-pattern this module is
    designed against).
    """

    @classmethod
    def between(cls, domain: "FunctionSpace", codomain: "FunctionSpace") -> "ZeroOperator":
        r"""Return the zero :math:`0_{V,W}` on ``domain`` and ``codomain``."""
        return cls().placed_on(domain, codomain)

    def apply(self, x: Domain, /) -> Codomain:
        if self._placement is None:
            # The zero of the operand's own space: ``0.0 * x`` echoes it (bare
            # ``np.ndarray`` to ``np.zeros_like(x)`` bit-exact; a typed carrier
            # to a fresh same-class zero through its scalar dunder).
            return cast("Codomain", 0.0 * x)
        domain, codomain = self._placement
        arr = np.asarray(x)
        payload = arr.shape[len(domain.shape):]
        return cast("Codomain", np.zeros(codomain.shape + payload, dtype=arr.dtype))

    def apply_transpose(self, x: Codomain, /) -> Domain:
        if self._placement is None:
            return cast("Domain", 0.0 * x)
        domain, codomain = self._placement
        arr = np.asarray(x)
        payload = arr.shape[len(codomain.shape):]
        return cast("Domain", np.zeros(domain.shape + payload, dtype=arr.dtype))

    def admits(self, domain: "FunctionSpace", codomain: "FunctionSpace") -> bool:
        return True

    def _determined_on(
        self, domain: "Optional[FunctionSpace]", codomain: "Optional[FunctionSpace]",
    ) -> "Optional[tuple[FunctionSpace, FunctionSpace]]":
        return None if domain is None or codomain is None else (domain, codomain)

    # is_invertible inherits the base ``False``: the zero map is singular.


# ── Placement: the canonical maps a sum or a product hold ──────────────


def states_an_end(op: object) -> bool:
    r"""Whether ``op`` answers a space of its own for its domain or its codomain, so that it is placed by its own statement and not by a neighbour."""
    return getattr(op, "domain", None) is not None or getattr(op, "codomain", None) is not None


def _unplaced_leaves(op: object) -> "Optional[tuple[CanonicalMap, ...]]":
    r"""The unplaced canonical maps ``op`` is built of, or ``None`` where some leaf is placed or is no canonical map.

    ONE walk over :attr:`~LinearOperator.operands`, so no wrapper lets an operator that awaits
    its ends pass for one that has them. A node that states an end of its own is not unplaced,
    whatever it holds: a holder states its ends and places the identity inside it itself.
    """
    if isinstance(op, CanonicalMap):
        return (op,) if op._placement is None else None
    parts = getattr(op, "operands", ())
    if not parts or states_an_end(op):
        return None
    leaves: "tuple[CanonicalMap, ...]" = ()
    for part in parts:
        found = _unplaced_leaves(part)
        if found is None:
            return None
        leaves += found
    return leaves


def unplaced(op: object) -> bool:
    r"""Whether ``op`` awaits its ends from a neighbour: an unplaced canonical map, or a sum, product or arrow of such and of nothing else."""
    return _unplaced_leaves(op) is not None


def passes_ends(op: object) -> bool:
    r"""Whether ``op`` is unplaced and made of identities alone, so it acts at the space of its neighbour."""
    leaves = _unplaced_leaves(op)
    return leaves is not None and all(isinstance(leaf, IdentityOperator) for leaf in leaves)


def contributes_no_ends(op: object) -> bool:
    r"""Whether a product reads neither end from ``op``: it passes its neighbour's space through.

    An unplaced identity does, and so does a field built without a space; an
    unplaced zero does not, since it determines no space and answers ``None``
    for the end it does not see.
    """
    return passes_ends(op) or _interim_field(op)


def _placed(
    word: "LinearOperator",
    domain: "Optional[FunctionSpace]",
    codomain: "Optional[FunctionSpace]",
) -> "LinearOperator":
    r"""``word`` with its unplaced canonical maps replaced by their components on the spaces two neighbours determine.

    The one law of placement, TOTAL over the algebra: a canonical map is placed
    where the spaces determine it (the identity by one space, the zero by
    both) and left as it is with less; a scalar multiple and a sum place every
    term on the same pair; a product places its factors by
    :func:`_placed_factors`, a factor that is itself partly placed (``0 A``,
    whose codomain nothing yet determines) included; the dual of a word placed
    on :math:`(D, C)` is the dual of the word placed on
    :math:`(C^{*}, D^{*})`, the adjoint the same with the swapped pair and the
    spaces themselves, and every wrapper of an inverse (:class:`InverseWrapMixin`)
    places its forward on the swapped pair. A word made of identities alone
    maps a space to itself, so it is refused on two unequal spaces: by the
    predicate of this function for a word, by ``admits`` for a leaf.

    A node with no law of placement is returned as it is where it has no
    operands, or states an end of its own (:func:`states_an_end`); a node with
    operands, no end and no law raises: a new family of the algebra owes one.
    A node none of whose operands changed is returned itself, not rebuilt.

    SCOPE-BOUNDARY[guard] machinery: the ends of a tensor product and of a fused atom's
    expansion. ruling: SQ44 and SQ52, the orchestrator, 2026-12-20. revisit: when W2b gives the
    tensor product its ends. A tensor product or a fused atom that awaits its ends is refused
    beside an operand that determines an end; one that holds a placed part keeps it as it is.
    """
    if isinstance(word, CanonicalMap):
        ends = None if word._placement is not None else word._determined_on(domain, codomain)
        return word if ends is None else word.placed_on(*ends)
    if domain is not None and codomain is not None and domain != codomain and passes_ends(word):
        raise IncompatibleOperatorComposition(
            f"{type(word).__name__} awaits its ends and holds identities alone, which map a space to itself; "
            f"it cannot be placed on the pair domain {domain!r}, codomain {codomain!r}."
        )
    if isinstance(word, OperatorSum):
        terms = tuple((c, _placed(w, domain, codomain)) for c, w in word.terms)
        return word if all(new is old for (_, new), (_, old) in zip(terms, word.terms)) else linear_combination(terms)
    if isinstance(word, OperatorProduct):
        factors = _placed_factors(word.factors, domain, codomain)
        return word if all(new is old for new, old in zip(factors, word.factors)) else composition(*factors)
    if isinstance(word, _DualOperator):
        dual_ends = (None if codomain is None else codomain.dual(), None if domain is None else domain.dual())
        inner = _placed(word.inner, *dual_ends)
        return word if inner is word.inner else inner.dual()
    if isinstance(word, AdjointOperator):
        # the inner's ends are the adjoint's own ends mapped back through the identification: the end map is an involution on the ends it reaches
        ends = tuple(None if end is None else word.relative_to.adjoint_end(end) for end in (codomain, domain))
        inner = _placed(cast("LinearOperator", word.inner), *ends)
        return word if inner is word.inner else inner.adjoint(word.relative_to)
    if isinstance(word, InverseWrapMixin):
        inner = _placed(cast("LinearOperator", word.inner), codomain, domain)
        return word if inner is word.inner else cast("Any", inner).inverse()
    if isinstance(word, (FusedAtom, TensorProductOperator)):
        if unplaced(word) and (domain is not None or codomain is not None):
            raise IncompatibleOperatorComposition(
                f"{type(word).__name__} awaits its ends and cannot be placed on the pair domain {domain!r}, "
                f"codomain {codomain!r}: placing inside a tensor product or a fused atom is not built (W2b)."
            )
        return word
    if not word.operands or states_an_end(word):
        return word
    # ELEGANCE-DEBT[guard] #841: retires when placement is a member each composite states, so a family without it cannot be written.
    raise TypeError(f"_placed: no placement law for {type(word).__name__}, which has operands and states no end of its own.")


def _placed_factors(
    factors: "tuple[LinearOperator, ...]",
    domain: "Optional[FunctionSpace]" = None,
    codomain: "Optional[FunctionSpace]" = None,
) -> "tuple[LinearOperator, ...]":
    r"""``factors`` of a word :math:`A_1 \cdots A_n` with each unplaced canonical map placed on the spaces its neighbours determine.

    The spaces at the :math:`n + 1` joints of the word are read from the
    factors that declare theirs, from the word's own ``domain`` and
    ``codomain`` where given, and through a factor that passes a space through
    (:func:`contributes_no_ends`), which are read last, until no joint changes:
    a run such as ``A @ I @ I`` takes its space from the left or from the
    right alike, and a declared space is never overridden by one passed
    through. Each
    factor is then placed by :func:`_placed` on the two joints around it.
    """
    n = len(factors)
    joints: "list[Optional[FunctionSpace]]" = [codomain] + [None] * (n - 1) + [domain]
    for k, factor in enumerate(factors):
        if not contributes_no_ends(factor):
            for joint, space in ((k, getattr(factor, "codomain", None)), (k + 1, getattr(factor, "domain", None))):
                if joints[joint] is None:
                    joints[joint] = space
    changed = True
    while changed:
        changed = False
        for k, factor in enumerate(factors):
            if contributes_no_ends(factor) and (space := joints[k] if joints[k] is not None else joints[k + 1]) is not None:
                for joint in (k, k + 1):
                    if joints[joint] is None:
                        joints[joint] = space
                        changed = True
    return tuple(_placed(factor, joints[k + 1], joints[k]) for k, factor in enumerate(factors))


class ZeroMorphism(StoredEndsOperator):  # concept: canonical-map | role: twin | kind: morphism.operator
    r"""The zero MAP between two DECLARED spaces:
    :math:`0 : \mathcal D \to \mathcal C`.

    An operator :math:`A : \mathcal D \to \mathcal C` maps the domain
    to the codomain; its action — including the zero action — produces an
    element of :math:`\mathcal C`. The zero map is the ONE operator whose
    action cannot reveal which spaces it connects (every probe returns
    zero), so unlike every other operator it cannot even be *probed* into
    a pair — the pair must be DECLARED, and this class demands both at
    construction (the S4-amendment's base demand, in its sharpest
    instance). The canonical production member is the vacuum boundary
    law's :math:`R = 0 : \Gamma_+ \to \Gamma_-` — the α → 0 member of
    the albedo family ``α · (geometric link)``, realized structurally
    (the link is never built just to be zeroed).

    The action mints the codomain's zero from the BOUND shape, with the
    seam's payload convention: the space describes the STRUCTURAL axes,
    and any trailing axes the operand carries beyond the domain's rank
    (group/spatial payload at the trace seam) ride through unchanged —
    ``zeros(codomain.shape + payload)``. The transpose mints the
    domain's the same way (:math:`0^{\mathsf T} : \mathcal C \to
    \mathcal D` — under #276 A4 duality typing it consumes the
    codomain-cotangent and emits the domain-cotangent, and a zero is a
    zero on either side). This is
    :class:`~orpheus.numerics.elementary_operators.TraceRestrictionOperator`'s trailing-axes-intact convention,
    stated on a bound pair.
    The pre-amendment spelling reached these shapes through per-site
    ``codomain_zero``/``transpose_zero`` closures, which duplicated what
    the bound spaces already knew; deriving from the binding retires the
    closures AND their caller-side consistency check (the hook-vs-space
    agreement is now unspellable — single source).

    :meth:`adjoint` is algebra-closed and metric-free: the Hilbert
    adjoint of the zero map is the zero map of the swapped pair, in any
    inner product — no sandwich, no wrapper.

    Deliberately UNPARAMETERIZED (the :class:`~orpheus.numerics.elementary_operators.PermutationOperator`
    precedent): the ndarray-seam consumers (the boundary trace algebra)
    do not satisfy the ``Vector`` protocol statically, and the two
    ``FunctionSpace``\ s — not static type parameters — are this
    operator's identity.
    """

    def __init__(
        self,
        *,
        domain: "FunctionSpace",
        codomain: "FunctionSpace",
    ) -> None:
        if domain is None or codomain is None:  # a loud guard, not typing
            raise TypeError(
                "ZeroMorphism demands BOTH spaces at construction — the "
                "zero map is the one operator whose action cannot reveal "
                "its pair, so the pair must be declared. For the"
                " endomorphic zero at the operand's own space use"
                " ZeroOperator()."
            )
        super().__init__(domain=domain, codomain=codomain)

    def apply(self, x: object, /) -> "np.ndarray":
        r"""The zero of the CODOMAIN — bound structural axes + the
        operand's payload tail, in the operand's dtype."""
        arr = np.asarray(x)
        payload = arr.shape[len(self.domain.shape):]
        return np.zeros(self.codomain.shape + payload, dtype=arr.dtype)

    def apply_transpose(self, y: object, /) -> "np.ndarray":
        r"""The zero of the DOMAIN (the transpose lands there), payload
        riding through as in :meth:`apply`."""
        arr = np.asarray(y)
        payload = arr.shape[len(self.codomain.shape):]
        return np.zeros(self.domain.shape + payload, dtype=arr.dtype)

    @property
    def is_adjointable(self) -> bool:
        return True  # 0^* exists in any metric: the swapped zero map

    @property
    def is_metric_free_adjoint(self) -> bool:
        return True  # the adjoint of a zero is the zero of the exchanged ends, whatever the metric

    def _adjoint(self, relative_to: Identification) -> "ZeroMorphism":
        r"""``0^d : d.adjoint_end(\mathcal C) \to d.adjoint_end(\mathcal D)`` — the zero map of the exchanged ends (metric-free: the zero is self-dual up to the swap)."""
        domain, codomain = bound_ends(self)
        return ZeroMorphism(domain=relative_to.adjoint_end(codomain), codomain=relative_to.adjoint_end(domain))

    # is_invertible inherits ``False``; no ``inverse()`` is declared —
    # the same Design-C surface as the endomorphic ZeroOperator.


class _WrappedForward(Protocol):  # concept: ends | role: interface | kind: morphism.operator
    r"""The MINIMAL structural contract the wrap-delegate back-half consumes.

    Exactly what :class:`InverseWrapMixin` itself reads of its wrapped
    forward :math:`A`: the function-space pair the inverse SWAPS
    (``domain``/``codomain``) and the forward matvec its ``solve``
    un-inverts through (``apply``). Nothing more — the
    :class:`~orpheus.numerics.matrix_inverse_operator.MatrixInverseOperator`
    sibling inverts the MATERIALIZATION and never touches ``inner.solve``
    or ``inner.is_invertible`` (it reads values, not structure), so the
    minimal contract is these three members only (the tighter
    :class:`_InvertibleForward` bound fits the solve-backed siblings).

    Each sibling NARROWS ``_ForwardT`` to what its own ctor guard and
    algorithm need: :class:`InverseOperator` to
    :class:`_InvertibleForward`;
    :class:`~orpheus.sn.operators.sweep_operator.SweepOperator` to the
    nominal schedule-triangular family;
    :class:`~orpheus.numerics.green_operator.GreenOperator` to the
    difference :math:`M - N` of its split; ``MatrixInverseOperator`` to
    :class:`LinearOperator` (its guard needs :meth:`~LinearOperator.as_matrix`).
    """

    @property
    def domain(self) -> Optional["FunctionSpace"]: ...

    @property
    def codomain(self) -> Optional["FunctionSpace"]: ...

    def apply(self, x: Any, /) -> Any: ...


class _InvertibleForward(_WrappedForward, Protocol):  # concept: inverse | role: interface | kind: morphism.operator
    r"""A solve-backed invertible forward — :class:`InverseOperator`'s narrowing.

    Extends the family-minimal :class:`_WrappedForward` with the two
    members the GENERIC sibling consumes: ``is_invertible`` (its ctor
    guard is the leaf's own value check) and :meth:`solve` — the
    forward's NATIVE inverse-action realization, the permanent face the
    family wrapper delegates through, so the verb lives exactly on the
    conformers the family wraps (value leaves, the product, the sweep
    composites). Delegating through one contract keeps the inverse OBJECT
    and the realization on ONE body (``coding-elegance`` Pattern 2 — no
    reciprocal twin path that could drift by a rounding).
    """

    @property
    def is_invertible(self) -> bool: ...

    def solve(self, b: Any, /) -> Any: ...


_ForwardT = TypeVar("_ForwardT", bound=_WrappedForward)


class InverseWrapMixin(Generic[_ForwardT], metaclass=ABCMeta):  # concept: inverse | role: part | kind: morphism
    r"""The wrap-delegate back-half shared by every inverse-family sibling.

    An inverse operator in this codebase is a thin typed wrapper around
    its own FORWARD operator :math:`A` (:attr:`inner`): the wrapper's
    :meth:`apply` realizes :math:`A^{-1}` by the sibling's algorithm, and
    everything else is delegation — the byte-identical back-half shared
    by every inverse-family sibling (:class:`InverseOperator`,
    :class:`~orpheus.sn.operators.sweep_operator.SweepOperator`,
    :class:`~orpheus.numerics.green_operator.GreenOperator`), extracted
    once the third sibling appeared (defer-until-≥2):

    * :attr:`domain` / :attr:`codomain` — the SWAP of the forward's: an
      inverse maps the forward's codomain back to its domain.
    * :meth:`solve` — solving :math:`A^{-1}\,y = b` IS applying
      :math:`A`: the forward matvec ``inner.apply``, delegated.
    * ``is_invertible`` is ``True`` and :meth:`inverse` returns the
      wrapped forward ITSELF — the involution :math:`(A^{-1})^{-1} = A`
      holds by OBJECT IDENTITY, typed per sibling
      through ``_ForwardT``.

    **The canonical seeded-apply signature is part of the back-half**
    (#285, resolved STRUCTURAL): the abstract :meth:`apply` declares
    ``apply(x, /, *, initial_guess=None)`` — the
    :class:`~orpheus.numerics.iteration.SupportsSeededApply` contract
    the iteration drivers consume — so a new sibling CANNOT forget the
    keyword: pyright rejects an override that drops it (LSP), and
    ``ABCMeta`` blocks instantiating a sibling that fails to implement
    it.  Members with no use for a start accept-and-ignore, documented
    per type (an exact inverse, the direct sweep included, has nothing to
    seed; the Green threads it as its splitting iteration's start).

    Siblings keep exactly three things of their own: the constructor
    GUARD (what makes their ``inner`` invertible — a value check, a
    type, a derivable splitting), the :meth:`apply` body (the inversion
    algorithm), and ``__repr__``.

    * The TRANSPOSE axis, by the law
      :math:`(A^{-1})^{\mathsf T} = (A^{\mathsf T})^{-1}`:
      :meth:`apply_transpose` is the forward's transposed solve
      ``inner.solve_transpose``, and :attr:`is_adjointable` is
      :func:`transpose_invertible` of the forward (the SN sweep's reverse
      scan, a coupled block substitution, a diagonal leaf all answer
      through it). Read the other way, the inverse's transposed solve is
      the forward's transpose: :meth:`solve_transpose` is
      ``inner.apply_transpose`` and :attr:`is_transpose_invertible` is
      :func:`adjointable` of the forward.
    * :attr:`is_metric_free_adjoint` is the forward's: an operator that
      commutes with every diagonal metric has an inverse that does too, so
      the inverse of a multiplier needs no spaces for its ``.H``.

    A sibling whose transpose is not the forward's transposed solve
    overrides these: :class:`~orpheus.numerics.green_operator.GreenOperator`
    (its transpose is the Green of the dual sum), and
    ``MatrixInverseOperator`` (the ``trans=1`` backsolve on its own LU
    factors). ``.H`` itself is the base's: ``♯ ∘ dual ∘ ♭`` when
    :func:`posed`.

    (This wrap-delegate family is ONE of two kinds of inverse in the
    algebra: ALGEBRA-CLOSED structures invert into themselves — a
    permutation's inverse IS a permutation, a one-term combination's a
    one-term combination — and stay unwrapped as first-class forwards. The canonical
    statement of the split lives on :meth:`OperatorProduct.inverse`.)
    """

    def __init__(self, inner: _ForwardT) -> None:
        #: The forward operator :math:`A` this is the inverse of.
        self.inner = inner

    @property
    def operands(self) -> "tuple[LinearOperator, ...]":
        r"""The forward this wraps."""
        return (cast("LinearOperator", self.inner),)

    def inverse_descends_by_law(self, identification: Identification) -> Optional[DescentVerdict]:
        r"""The inverse of :math:`A^{-1}` is ``A``: its own proof."""
        return descent_proof(cast("LinearOperator", self.inner), identification)

    @property
    def domain(self) -> Optional["FunctionSpace"]:
        # An inverse maps the forward's CODOMAIN back to its DOMAIN.
        return self.inner.codomain

    @property
    def codomain(self) -> Optional["FunctionSpace"]:
        return self.inner.domain

    @abstractmethod
    def apply(self, x: Any, /, *, initial_guess: Any | None = None) -> Any:
        r"""Return :math:`A^{-1}\,x` by this sibling's inversion algorithm.

        ``initial_guess`` is the inverse family's canonical driver
        signature: iterative drivers thread the
        previous iterate uniformly, with no per-type signature probes.
        """
        ...

    def solve(self, b: Any, /) -> Any:
        r"""Solve :math:`A^{-1}\,y = b`, i.e. return :math:`A\,b` (the forward).

        The un-invert face: an inverse object IS invertible, and its
        realization verb is the forward matvec — keeping the involution
        web closed (``is_invertible ⟺ a working solve`` on every family
        member).
        """
        return self.inner.apply(b)

    @property
    def is_invertible(self) -> bool:
        return True  # (A^{-1})^{-1} = A — the wrapped forward itself

    def inverse(self) -> _ForwardT:
        r"""Return :math:`(A^{-1})^{-1} = A` — the wrapped forward, by identity.

        The involution law holds as an OBJECT-IDENTITY
        fact: ``A.inverse().inverse() is A``.
        """
        return self.inner

    def apply_transpose(self, x: Any, /) -> Any:
        r"""Return :math:`(A^{-1})^{\mathsf T} x = (A^{\mathsf T})^{-1} x` — the forward's transposed solve."""
        inner = cast("LinearOperator", self.inner)
        if not transpose_invertible(inner):
            raise MissingAdjoint(
                f"{type(self).__name__}.apply_transpose: the forward "
                f"{type(inner).__name__} is not transpose-invertible, so "
                f"(A^{{-1}})^T = (A^T)^{{-1}} has no realisation."
            )
        return inner.solve_transpose(x)

    @property
    def is_adjointable(self) -> bool:
        # (A^{-1})^T = (A^T)^{-1}: the inverse transposes iff its forward
        # realises the transposed solve.
        return transpose_invertible(cast("LinearOperator", self.inner))

    def solve_transpose(self, y: Any, /) -> Any:
        r"""Solve :math:`(A^{-1})^{\mathsf T} x = y`, i.e. return :math:`A^{\mathsf T} y` (the forward's transpose)."""
        inner = cast("LinearOperator", self.inner)
        if not adjointable(inner):
            raise MissingAdjoint(
                f"{type(self).__name__}.solve_transpose: the forward "
                f"{type(inner).__name__} has no transpose, so "
                f"((A^{{-1}})^T)^{{-1}} = A^T has no realisation."
            )
        return inner.apply_transpose(y)

    @property
    def is_transpose_invertible(self) -> bool:
        # ((A^{-1})^T)^{-1} = A^T: exists iff the forward transposes.
        return adjointable(cast("LinearOperator", self.inner))

    @property
    def is_metric_free_adjoint(self) -> bool:
        # An operator commuting with every diagonal metric has an inverse
        # that commutes with it too.
        return bool(getattr(self.inner, "is_metric_free_adjoint", False))


class InverseOperator(_KeyedEquality, InverseWrapMixin[_InvertibleForward], LinearOperator):  # concept: inverse | role: head | kind: morphism.operator
    r"""The inverse operator :math:`A^{-1}` of a solve-backed leaf, in operator form.

    The GENERIC member of the #226 inverse family — the name is earned by
    exactly the universal contract and nothing more ("round-trip
    alone earns only *InverseOperator*"): :meth:`apply` inverts, the
    round-trip :math:`A^{-1}(A\,x) = x` holds to the forward's own ``solve``
    precision, and no fancier invariant (S-direct seed-independence,
    G-Neumann, M-materialise) is promised. Structured inverses with a
    distinguishing invariant get their own named types
    (:class:`~orpheus.sn.operators.sweep_operator.SweepOperator` for the
    triangular sweep;
    :class:`~orpheus.numerics.green_operator.GreenOperator` for a named
    split :math:`M - N`;
    :class:`~orpheus.numerics.matrix_inverse_operator.MatrixInverseOperator`
    for the dense direct factorization) — this class serves any
    solve-backed forward with NO more specific named inverse: the
    value-bearing LEAVES (:class:`~orpheus.numerics.elementary_operators.DiagonalOperator`,
    :class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`),
    whose inverse action is an exact pointwise division, AND the
    invertible COMPOSITES: :meth:`OperatorProduct.inverse` returns
    ``InverseOperator(self)`` (#285), so the wrapped inverse action there
    is the product's own ``solve``, :math:`B^{-1}(A^{-1}\,q)`, not a
    division.

    **One realization, not a reciprocal twin.** :meth:`apply` DELEGATES to
    the forward's own :meth:`solve`, bit-identical to today's gated call —
    it does NOT re-derive the inverse action. For a value-bearing LEAF the
    delegation matters doubly: a reciprocal twin would (a) differ from
    ``solve`` by a rounding (:math:`(1/c)\cdot b \neq b/c` in FP), and
    (b) for a cross-section multiplier mint a units-dishonest "reciprocal
    cross-section" field (:math:`1/\Sigma` is a mean free path, a
    DIFFERENT named quantity). The division realization carries the
    inverse semantics without either lie.

    The wrap-delegate back-half (domain↔codomain swap /
    ``solve→inner.apply`` / ``is_invertible`` / ``inverse()→inner``) is
    inherited from :class:`InverseWrapMixin`. This class keeps only its
    ctor guard (the leaf's own ``is_invertible`` value check),
    :meth:`apply`, and ``__repr__``.
    """

    def __init__(self, inner: _InvertibleForward) -> None:
        if not inner.is_invertible:
            raise NotInvertible(
                f"InverseOperator requires an invertible leaf; "
                f"{type(inner).__name__}.is_invertible is False."
            )
        super().__init__(inner)

    def descends_by_law(self, identification: Identification) -> Optional[DescentVerdict]:
        r""":func:`inverse_descent_proof` of the forward."""
        return inverse_descent_proof(cast("LinearOperator", self.inner), identification)

    def _algebra_key(self) -> Hashable:
        # A formal arrow is its kind and its inner (ruling 53's spec, Q5).
        return ("inverse", _algebra_key(self.inner))

    def apply(self, x: Any, /, *, initial_guess: Any | None = None) -> Any:
        r"""Return :math:`A^{-1}\,x` — the leaf's own ``solve`` (bit-identical).

        ``initial_guess`` is the inverse family's CANONICAL driver
        signature: iterative drivers thread the previous
        iterate uniformly, with no per-type signature probes.  An EXACT
        pointwise inverse has no use for a starting point — the argument is
        accepted and unused, as on the direct
        :class:`~orpheus.sn.operators.sweep_operator.SweepOperator` (the
        curvilinear starting direction is computed from the source, #282).
        """
        del initial_guess  # exact inverse — no iterative start to seed
        return self.inner.solve(x)

    def __repr__(self) -> str:
        return f"InverseOperator({self.inner!r})"


class TensorProductOperator(LinearOperator):  # concept: otensor | role: head | kind: morphism.operator
    r"""Per-axis tensor product :math:`A \otimes B \otimes \cdots`.

    Given a tuple of linear operators :math:`A_1, A_2, \ldots, A_k`
    acting on **independent** tensor axes (i.e. each carries an
    ``axis`` attribute and broadcasts on the rest), the tensor product
    operator's action is the sequential per-axis application

    .. math::

        (A_1 \otimes A_2 \otimes \cdots \otimes A_k)\,x
        \;=\; A_k\bigl(\cdots A_2(A_1\,x) \cdots\bigr).

    Because the constituents act on disjoint axes, the order does not
    matter (the operators commute on the joint tensor). Both structural
    axes are factor-wise INTERSECTIONS — invertible iff every factor
    is, adjointable iff every factor is — computed recursively by the
    predicates, and the inverse is ALGEBRA-CLOSED (a tensor product of
    the factor inverses), so there is no ``solve`` verb.

    Algebraic laws (verified by tests):

    * **Adjoint distributivity**:
      :math:`(A \otimes B)^* = A^* \otimes B^*`.
    * **Per-axis composition**:
      :math:`(A \otimes B) \circ (C \otimes D) = (A \circ C) \otimes (B \circ D)`
      when ``A``/``C`` share an axis and ``B``/``D`` share an axis.
    * **Inverse on every axis**:
      :math:`(A \otimes B)^{-1} = A^{-1} \otimes B^{-1}` when both
      factors are invertible.
    * **Spaces by AGREEMENT, not position** (:attr:`domain`): since the
      factors commute, a position-based rule would give an
      order-independent operator order-dependent spaces. Every factor
      that declares a space must declare the same one; silence
      contributes nothing; disagreement raises
      :class:`IncompatibleOperatorComposition`. This is the law
      :class:`OperatorSum` — the other commutative composite — already
      obeyed, shared as :func:`_agreed_space`.

    Parameters
    ----------
    ops : tuple of LinearOperator
        The tensor-product factors. Each MUST advertise an ``axis``
        attribute (or accept an ``axis`` kwarg in :meth:`apply`) and
        broadcast on every other axis. :class:`IdentityOperator`,
        :class:`~orpheus.numerics.elementary_operators.DiagonalOperator`, and any
        :class:`OperatorProduct`/:class:`OperatorSum` of such operators
        satisfy the contract.

    Notes
    -----

    Relation to numpy: :func:`numpy.kron`, :func:`numpy.tensordot`,
    :func:`numpy.einsum` are array primitives — the *implementation*
    layer. :class:`TensorProductOperator` is the *operator algebra
    type* — it carries axis tags, capability set, and the algebraic
    laws above. Its :meth:`apply` routes through each constituent's
    :meth:`apply`, which is itself typically a single ``np.einsum`` or
    broadcast-multiply. Different abstraction layers, complementary.

    Operators with non-axis-preserving signatures (e.g. an angular
    moment projection that consumes one ordinate axis and produces
    two harmonic-coefficient axes) do not fit this contract — their
    action changes tensor rank. Use them directly via their own
    :meth:`apply`; do not wrap in :class:`TensorProductOperator`.
    """

    def __init__(self, ops: tuple) -> None:
        if len(ops) < 1:
            raise ValueError("TensorProductOperator requires at least one factor")
        # Eager apply-guard per factor (composition time, never at call).
        for op in ops:
            if not callable(getattr(op, "apply", None)):
                raise TypeError(
                    f"TensorProductOperator factor must expose 'apply'; "
                    f"{type(op).__name__} lacks it."
                )
        self.ops: tuple = tuple(ops)
        # Eager space agreement, for the same reason :class:`OperatorSum`
        # checks it and by the same shared law: the factors COMMUTE, so the
        # product's spaces cannot be a function of factor order.
        _agreed_space(self.ops, "domain", "TensorProductOperator")
        _agreed_space(self.ops, "codomain", "TensorProductOperator")

    @property
    def operands(self) -> "tuple[LinearOperator, ...]":
        r"""The tensor factors, one per slot."""
        return tuple(self.ops)

    @property
    def domain(self) -> Optional["FunctionSpace"]:
        r"""The space the factors agree on — see :func:`_agreed_space`.

        A factor that declares nothing (the group-axis
        :class:`IdentityOperator` every shipped boundary law carries) leaves
        the binding to the factor that does, so ``K_ω ⊗ I`` is bound exactly
        where ``K_ω`` is. Before G6.3 step 8.0 this returned the base's
        ``None``, which meant the binding was real at the inner factor and
        INVISIBLE at the object a realizer hands out — and, because
        :class:`AdjointOperator` reads the spaces to apply the metrics, it
        also meant ``(K_ω ⊗ I).H`` silently degraded to the Euclidean
        transpose (`[M]` 87 % relative error against the weighted adjoint on
        the Lambertian, exact only for the specular mirror, whose metric
        cancels).
        """
        return _agreed_space(self.ops, "domain", "TensorProductOperator")

    @property
    def codomain(self) -> Optional["FunctionSpace"]:
        """The space the factors agree on — see :attr:`domain`."""
        return _agreed_space(self.ops, "codomain", "TensorProductOperator")

    @staticmethod
    def _build(a: "LinearOperator", b: "LinearOperator") -> "TensorProductOperator":
        """Construct a flattened ``A & B`` instance.

        If either operand is itself a :class:`TensorProductOperator`,
        absorb its factors so ``(A & B) & C`` and ``A & (B & C)`` both
        produce ``TensorProductOperator((A, B, C))``.
        """
        a_ops = a.ops if isinstance(a, TensorProductOperator) else (a,)
        b_ops = b.ops if isinstance(b, TensorProductOperator) else (b,)
        return TensorProductOperator(a_ops + b_ops)

    def apply(self, x: np.ndarray) -> np.ndarray:
        out = x
        for op in self.ops:
            out = op.apply(out)
        return out

    def apply_transpose(self, x: np.ndarray) -> np.ndarray:
        out = x
        # Adjoint of tensor product is tensor product of adjoints.
        # Apply transposes of factors (order irrelevant for disjoint
        # axes); the per-factor guard-narrow licenses each call.
        for op in self.ops:
            if not adjointable(op):
                raise MissingAdjoint(
                    f"TensorProductOperator.apply_transpose requires "
                    f"every factor to transpose ((A⊗B)^T = A^T⊗B^T); "
                    f"{type(op).__name__}.is_adjointable is False."
                )
            out = op.apply_transpose(out)
        return out

    # NO ``solve``: the inverse is ALGEBRA-CLOSED —
    # :meth:`inverse` returns the tensor product of the factor inverses,
    # a first-class forward — so solving is ``.inverse().apply(b)``.

    @property
    def is_invertible(self) -> bool:
        # (A⊗B)^{-1} = A^{-1}⊗B^{-1} — invertible iff every factor is
        # (recursive over the factors, like every composite predicate).
        return all(op.is_invertible for op in self.ops)

    def inverse(self) -> "TensorProductOperator":
        r"""Return :math:`(A \otimes B \otimes \cdots)^{-1} = A^{-1} \otimes B^{-1} \otimes \cdots`.

        The factor-wise structural inverse (the docstring's "inverse on
        every axis" law). Factor ORDER is preserved —
        the factors act on disjoint axes and commute, exactly as
        :meth:`solve` applies them in stored order — so the action is
        bit-identical to :meth:`solve` given each factor's own
        ``inverse().apply ≡ solve`` identity.
        """
        factor_inverses = []
        for op in self.ops:
            if not invertible(op):
                raise NotInvertible(
                    f"TensorProductOperator.inverse requires every factor "
                    f"to be invertible ((A⊗B)^{{-1}} = A^{{-1}}⊗B^{{-1}}); "
                    f"{type(op).__name__}.is_invertible is False."
                )
            factor_inverses.append(op.inverse())
        return TensorProductOperator(tuple(factor_inverses))

    @property
    def is_adjointable(self) -> bool:
        # (A⊗B)^T = A^T⊗B^T — adjointable iff every factor is.
        return all(op.is_adjointable for op in self.ops)

    @property
    def is_metric_free_adjoint(self) -> bool:
        # A tensor product of metric-free operators is metric-free (derived).
        return all(part.is_metric_free_adjoint for part in self.operands)
