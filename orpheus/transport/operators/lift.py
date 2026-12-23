r"""The lift — how a BULK action enters the composite ``bulk ⊕ trace`` carrier.

Every volumetric operator of the transport algebra (the gains :math:`S`,
:math:`N_{2n}`, :math:`F`; the multiplier :math:`M[f]`; a diffusion energy
binding lifted onto its scalar composite) acts on the bulk block alone and
emits **nothing** on the trace: *extension by zero*. Until CS4c step 5 that
one fact was spelled **nine times** across four modules (`[M]` 2026-09-04,
the step-5 census: ``transfer.py`` 2, ``fission.py`` 2,
``isotropic_transfer.py`` 1, ``multiplication_operator.py`` 4), once per
operator per carrier family, each spelling naming the trace's zero class by
hand. This module is the ONE home (``coding-elegance`` Pattern 2), and the
ruling that made it possible is R-2 of the step-5 design round
(``.claude/plans/cs4c_binding_design.md`` §19.5): the zero-trace emission
is **blessed** as the bulk operators' composite action — not a transitional
shim — and the carriers declare their role partners
(:class:`~orpheus.transport.fields._bases.RolePair`), so the verb names the
output ROLE and the operand's own class supplies the leaf.

The verbs, the mixin, and the operator:

* :func:`admit_composite` / :func:`admit_array` — the family's carrier
  parses. *Each binding acts through the body its ends select* (the step-5
  outcome): a composite-bound operator admits exactly the
  :class:`~orpheus.transport.full_field.FullField` whose BOTH blocks ride
  the bound end's block spaces (and, when the body reads a role, whose
  interior is that role's leaf); a plain-bound operator admits an element
  of its bound end, through the end's one parse
  (:meth:`~orpheus.numerics.space.FunctionSpace.coordinates_of`): a typed
  member compared by content, or a bare array of the end's exact shape
  (the user's ruling D1, 2026-10-30). A composite fed to a plain binding,
  or an operand of neither type, is a ``TypeError`` naming the operator; a
  wrong shape or a member of another space is the parse's ``ValueError``
  — the ``singledispatchmethod`` tables and their
  ``isinstance`` carrier arms (`[M]` 3 tables / 13 arms / 12 carrier
  parses at ``f90f7914``) are retired by these two. ⚠ Two declared
  exemptions live outside this module by ruling R-5:
  :class:`~orpheus.transport.operators.transfer.LegendreMomentTransfer`'s
  typed moment arms (a parse of the MOMENT carrier by the operator that
  owns it, kept for the signature's legibility) and
  :class:`~orpheus.transport.operators.fission.FissionMomentOperator`'s
  layout admission (a shape, not a carrier). The AST census
  (``tests/gates/transport/test_no_carrier_dispatch.py``) names both.
* :func:`lift_bulk_action` — *a bulk action enters the composite by
  extension-by-zero on the trace*: run the interior body, emit the zero
  trace of the operand's boundary class in the output role.
* :func:`lift_pointwise` — the same, for a body that is a bare-array map
  on the interior VALUES (the energy bindings, the multiplier's engine):
  admission, the body, the role transition, the zero trace — ONE spelling
  for :class:`BulkLift`'s two verbs and the multiplier's two.
* :func:`embed_bulk_assembly` — the assembly-mode twin: a bulk operator's
  sparse emission embedded in the composite flat layout ``[bulk C-ravel |
  trace]`` (index-identity on the bulk block, zero trace rows/columns).
* :class:`CompositeBound` — the two-end binding whose ends are composites:
  the interior reads every composite-bound operator shares.
* :class:`BulkLift` — a bulk-born operator (bound on the interior spaces)
  as an operator on the composite: ``apply``/``apply_transpose`` through
  the verb, its emission through the embed. This is what a scalar-composite
  consumer (diffusion) builds over its plain-bound energy bindings, so the
  energy bindings themselves stay plain-bound (R-4: the array carriers are
  theirs) and the composite is the lift's — one composite action for the
  whole family instead of a ``FullField`` arm on each energy operator.

The angular gains' lift (the frame's :math:`\ell = 0` conjugation plus the
:math:`\ell \ge 1` redistribution, selected at construction from which end
of the retained analysis face the domain's interior is) is
:class:`~orpheus.transport.operators.angular_lift.AngularLift`, built on
these verbs.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import TYPE_CHECKING, Literal, Optional, cast

import numpy as np

from orpheus.numerics.field import Field
from orpheus.numerics.operator import (
    DescentVerdict,
    LinearOperator,
    MissingAdjoint,
    adjointable,
)
from orpheus.numerics.space import Member, admit_matrix
from orpheus.numerics.direct_sum import bulk_and_trace
from orpheus.transport.fields._bases import BoundaryField, BulkField, FieldRole
from orpheus.transport.full_field import FullField
from orpheus.transport.operators.bound_operator import BoundOperator

if TYPE_CHECKING:
    from typing import Callable

    from scipy import sparse

    from orpheus.geometry.face import Face
    from orpheus.numerics.direct_sum import DirectSumSpace
    from orpheus.numerics.identification import Identification
    from orpheus.numerics.space import FunctionSpace, TensorSpace

__all__ = [
    "BulkLift",
    "CompositeBound",
    "admit_array",
    "admit_composite",
    "embed_bulk_assembly",
    "interior_space_of",
    "lift_bulk_action",
    "lift_pointwise",
]

#: Which of a binding's two ends an admission reads.
End = Literal["domain", "codomain"]


def _end_space(op: "BoundOperator", end: End) -> "FunctionSpace":
    r"""The space bound at ``end`` — the tag read once, as a ternary, typed
    (a :class:`BoundOperator` carries both ends; no ``getattr``, no cast)."""
    return op.domain if end == "domain" else op.codomain


def _blocks_of(space: "FunctionSpace", *, owner: str) -> tuple["TensorSpace", "FunctionSpace"]:
    r"""The ``(interior, trace)`` block pair of a composite end — the ONE
    composite-space parse of the operator tier.

    A composite binding's end is the full-field
    :class:`~orpheus.numerics.direct_sum.DirectSumSpace` (summands ``bulk`` and
    ``trace``), read by :func:`~orpheus.numerics.direct_sum.bulk_and_trace`; a
    plain space carries no blocks and refuses loudly, naming the owner.
    This tier's refusal is a ``TypeError`` because the defect is a
    binding on the WRONG KIND of space, and the message names the operator.
    """
    return bulk_and_trace(space, owner=owner)


def interior_space_of(space: "FunctionSpace", *, owner: str) -> "TensorSpace":
    r"""The bulk (interior) block of a composite end (see :func:`_blocks_of`)."""
    return _blocks_of(space, owner=owner)[0]


def admit_composite(
    op: "BoundOperator",
    x: object,
    *,
    end: End = "domain",
    carrier: "type[BulkField] | None" = None,
) -> FullField:
    r"""Admit ``x`` as the composite element of ``op``'s bound ``end``.

    The carrier is the :class:`~orpheus.transport.full_field.FullField`
    whose interior rides the end's interior space AND whose trace rides the
    end's trace space — content equality (``==``, the ``(name, shape)``
    identity every carrier-minted space carries), never object identity.
    Both blocks, because a composite is an element of the direct SUM: an
    operand with a foreign trace would otherwise be admitted and its trace
    echoed back as the emission's (the elegance review's S2). A bare array,
    a typed bulk field outside its composite, or a composite on ANOTHER
    interior (the moment iterate handed to an angular-bound gain — the D16
    non-endomorphism the step-5 census measured at 143 feeds per windowed
    solve) is refused with the operator's name and both spaces, so the
    caller can bind the operator on the end it meant (``on_moment_domain()``
    for the moment iterate).

    ``carrier`` — when the body READS the operand as a role leaf (the
    angular gains integrate a flux, take a moment field's ℓ = 0 slot), the
    admission also refuses an interior of another class on the SAME space
    (space does not determine role — the flux and the source/sink of one
    family share a space by the S2a doctrine). The class is the END's, fixed
    at construction; this is the one admission, not a per-call dispatch.
    """
    owner = type(op).__name__
    space = _end_space(op, end)
    interior, trace = _blocks_of(space, owner=owner)
    if not isinstance(x, FullField):
        raise TypeError(
            f"{owner}: this binding acts on the composite FullField "
            f"(bulk ⊕ trace) of its bound {end}; got {type(x).__name__}. A "
            f"typed bulk field rides inside a FullField; a bare array is "
            f"the PLAIN binding's carrier (the ends select the carrier)."
        )
    if x.interior.space != interior:
        raise TypeError(
            f"{owner}: the composite's interior rides {x.interior.space!r} "
            f"(a {type(x.interior).__name__}) but this binding's {end} "
            f"interior is {interior!r} — every binding acts through the "
            f"body its ends select; bind the operator on the space the "
            f"iterate lives on (on_moment_domain() for a moment iterate)."
        )
    if x.boundary.space != trace:
        raise TypeError(
            f"{owner}: the composite's trace rides {x.boundary.space!r} but "
            f"this binding's {end} trace is {trace!r} — a composite is an "
            f"element of the direct sum; both blocks must be the bound end's."
        )
    if carrier is not None and not isinstance(x.interior, carrier):
        raise TypeError(
            f"{owner}: the body selected by this binding's ends reads a "
            f"{carrier.__name__} interior; got {type(x.interior).__name__} "
            f"on the same space — role is class identity, and the space "
            f"cannot tell a flux from a source/sink."
        )
    return x


def admit_array(
    op: "BoundOperator", x: object, *, end: End = "domain",
) -> np.ndarray:
    r"""Admit ``x`` as an element of ``op``'s plain bound ``end``; return its coordinates.

    A plain binding (an energy binding on the scalar space, a multiplier
    on a bulk space) acts on the elements of its end, bare or typed — the
    model-portable contract every solver family feeds. The admission is the
    end's one parse (:meth:`~orpheus.numerics.space.FunctionSpace.coordinates_of`):
    a typed member is compared with the end by content identity and its
    values returned (the user's ruling D1, 2026-10-30), and a bare array
    must have the end's exact shape. Only two refusals are this binding's
    own: a composite is refused naming :class:`BulkLift` (the composite
    action is the lift's), and an operand that is neither an array nor a
    member is refused by type. A typed operand returns the same bare array
    as its values (typed in, bare out): a known residue owned by #633, the
    role typing of the arrows.
    """
    owner = type(op).__name__
    space = _end_space(op, end)
    if isinstance(x, FullField):
        raise TypeError(
            f"{owner}: bound on the plain space {space!r}, fed the composite "
            f"FullField — lift the binding onto the composite with "
            f"BulkLift({owner}(...), domain=composite, codomain=composite)."
        )
    if not isinstance(x, (np.ndarray, Member)):
        raise TypeError(
            f"{owner}: the plain binding acts on elements of {space!r}, a "
            f"member or a numpy array of shape {tuple(space.shape)}; got "
            f"{type(x).__name__}."
        )
    return space.coordinates_of(x)


def reads_bulk_alone(space: "FunctionSpace", identification: "Identification") -> "Optional[DescentVerdict]":
    r"""The descent of a bulk action on the composite ``space``: it reads the ``bulk`` summand alone, so it descends where that summand's form has no kernel.

    :func:`lift_bulk_action` extends by zero on the trace, so a kernel direction of the trace is annihilated. A kernel inside the bulk form is not judged here (``None``).
    """
    bulk = cast("DirectSumSpace", space).summand("bulk")
    return DescentVerdict.DESCENDS if identification.kernel_basis(bulk).shape[1] == 0 else None


def reads_no_kernel_ordinate(
    space: "FunctionSpace", identification: "Identification", ordinates_read: "Callable[[Face], frozenset[int]]",
) -> "Optional[DescentVerdict]":
    r"""The descent of a face action on the composite ``space``: on every face of the ``trace`` summand, no ordinate a kernel vector touches is one ``ordinates_read(face)`` holds.

    A kernel direction of a face is then never read, so it is annihilated; where one is read the answer is not proven (``None``).
    """
    trace = cast("DirectSumSpace", cast("DirectSumSpace", space).summand("trace"))
    for face in trace.summand_labels:
        if _kernel_ordinates(cast("TensorSpace", trace.summand(face)), identification) & ordinates_read(cast("Face", face)):
            return None
    return DescentVerdict.DESCENDS


def _kernel_ordinates(face: "TensorSpace", identification: "Identification") -> frozenset[int]:
    r"""The ordinates of ``face`` at which some kernel vector of its form is not zero."""
    kernel = identification.kernel_basis(face)
    if not kernel.shape[1]:
        return frozenset()
    factors = face.factors
    position = next(k for k, factor in enumerate(factors) if factor.axis.label == "angular")
    at = sum(len(factor.axis.shape) for factor in factors[:position])
    touched = np.moveaxis(np.any(kernel != 0.0, axis=1).reshape(face.shape), at, 0)
    return frozenset(np.flatnonzero(touched.reshape(face.shape[at], -1).any(axis=1)).tolist())


def lift_bulk_action(
    x: FullField,
    interior_action: Callable[[BulkField], Field],
    *,
    trace_role: FieldRole,
) -> FullField:
    r"""A bulk action enters the composite by extension-by-zero on the trace.

    ``interior_action`` maps the operand's bulk block to the output bulk
    block (the operator's own body, typed on its own terms); the output
    trace is the ZERO field of the operand's boundary class in
    ``trace_role`` — the same class for an emission (``SOURCE_SINK``) as
    the nine retired hand spellings named, and the flux class for an
    inverse (``FLUX``). The zero rides the operand's trace space — which
    :func:`admit_composite` has already proved is the bound end's (CS4b
    S4: output blocks ride the operand's blocks) — allocated through the
    ONE :meth:`~orpheus.numerics.field.Field.zeros` primitive.
    """
    trace = x.boundary
    partner = cast("type[BoundaryField]", type(trace).role_partner(trace_role))
    return FullField(
        interior=cast("BulkField", interior_action(x.interior)),
        boundary=partner.zeros(trace.space),
    )


def lift_pointwise(
    op: "BoundOperator",
    x: object,
    body: Callable[[np.ndarray], np.ndarray],
    *,
    end: End,
    role: FieldRole,
    out_space: "FunctionSpace",
) -> FullField:
    r"""The lifted action of a bare-array body on the interior VALUES.

    Admit the composite of ``end``, run ``body`` on the interior's values,
    wrap the result in the operand's ``role`` partner on ``out_space``, and
    emit the zero trace in the same role — the ONE spelling behind
    :class:`BulkLift`'s ``apply``/``apply_transpose`` and the multiplier's
    ``apply``/``solve`` (the elegance review's S8: the module that owns the
    lift verb carried the uncollapsed twins).
    """
    psi = admit_composite(op, x, end=end)

    def act(bulk: BulkField) -> Field:
        return bulk.into_role(role, body(bulk.values), space=out_space)

    return lift_bulk_action(psi, act, trace_role=role)


def embed_bulk_assembly(
    bulk: "sparse.csr_array | sparse.coo_array",
    *,
    domain: "FunctionSpace",
    codomain: "FunctionSpace",
) -> "sparse.coo_array":
    r"""Embed a bulk operator's sparse emission in the composite flat layout.

    The composite flat vector is ``[bulk C-ravel | trace]``
    (:meth:`~orpheus.transport.full_field.Composite.to_flat`), so a bulk
    operator's ``n_bulk × n_bulk`` emission is index-identity on the
    leading block and zero on every trace row and column — the assembly
    twin of :func:`lift_bulk_action`. The entries are carried verbatim
    (no arithmetic), so the embedded action reproduces the bulk action
    bit-for-bit.
    """
    from scipy import sparse

    owner = "embed_bulk_assembly"
    admit_matrix(
        cast("tuple[int, int]", bulk.shape),
        interior_space_of(domain, owner=owner), interior_space_of(codomain, owner=owner), owner=owner,
    )
    coo = sparse.coo_array(bulk)
    return sparse.coo_array(
        (coo.data, (coo.row, coo.col)),
        shape=(codomain.n_coordinates, domain.n_coordinates),
    )


@dataclass(eq=False)
class CompositeBound(BoundOperator["FullField", "FullField"]):  # concept: ends | role: arm | kind: morphism.operator
    r"""A two-end binding whose ends are COMPOSITE spaces — the interior reads
    every composite-bound operator shares (the angular lifts, the bulk lift),
    kept off :class:`~orpheus.transport.operators.bound_operator.BoundOperator`
    so a plain-bound leaf does not inherit a method that refuses on every
    instance (the elegance review's S7)."""

    def descends_by_law(self, identification: "Identification") -> "Optional[DescentVerdict]":
        return reads_bulk_alone(self.domain, identification)

    @property
    def _domain_interior(self) -> "TensorSpace":
        """The domain's bulk block — the operand's space."""
        return interior_space_of(self.domain, owner=type(self).__name__)

    @property
    def _codomain_interior(self) -> "TensorSpace":
        """The codomain's bulk block — the space the lift emits on."""
        return interior_space_of(self.codomain, owner=type(self).__name__)


@dataclass(eq=False)
class BulkLift(CompositeBound):  # concept: restrict | role: arm | kind: morphism.operator
    r"""A bulk-born operator lifted onto the composite ``bulk ⊕ trace``.

    ``inner`` is bound on the composite's interior spaces (its ``domain``
    / ``codomain`` content-equal the composite ends' interiors — admitted
    at construction, so a lift of an operator bound elsewhere is
    unspellable). The lift acts by :func:`lift_pointwise` in both
    directions and assembles by :func:`embed_bulk_assembly`; its
    capability axes are the inner's (adjointable iff the inner is,
    assemblable iff the inner is).

    The diffusion solver's binding (CS4c step 5, R-4): the energy
    bindings :class:`~orpheus.transport.operators.isotropic_transfer.IsotropicScattering`
    + :class:`~orpheus.transport.operators.isotropic_transfer.IsotropicN2N`
    on the mesh's scalar ``bulk_space``, lifted here onto the scalar
    composite ``full_field_space`` so the loss ``L + C − lift(K_iso) − B``
    composes under the ``OperatorSum`` guard and assembles for the exact
    resolvent.

    Parameters
    ----------
    inner : LinearOperator
        The bulk operator — bare-array in, bare-array out on the interior
        spaces.
    domain, codomain : DirectSumSpace
        The composite ends (kw-only, write-once — the base).
    """

    inner: "LinearOperator"

    @property
    def operands(self) -> "tuple[LinearOperator, ...]":
        r"""The interior operator this lifts."""
        return (self.inner,)

    def __post_init__(self) -> None:
        owner = type(self).__name__
        dom, cod = self._domain_interior, self._codomain_interior
        if self.inner.domain != dom or self.inner.codomain != cod:
            raise TypeError(
                f"{owner}: the lifted {type(self.inner).__name__} is bound "
                f"on {self.inner.domain!r} → {self.inner.codomain!r}, but "
                f"the composite's interiors are {dom!r} → {cod!r} — bind "
                f"the inner operator on the composite's interior spaces."
            )

    def apply(self, x: FullField, /) -> FullField:
        r"""``inner`` on the bulk block, the zero source/sink on the trace."""
        return lift_pointwise(
            self, x, self.inner.apply, end="domain",
            role=FieldRole.SOURCE_SINK, out_space=self._codomain_interior,
        )

    def apply_transpose(self, x: FullField, /) -> FullField:
        r"""``innerᵀ`` on the bulk cotangent, the zero source/sink on the trace."""
        inner = self.inner
        if not adjointable(inner):
            raise MissingAdjoint(
                f"BulkLift.apply_transpose requires an adjointable inner "
                f"operator; {type(inner).__name__}.is_adjointable is False."
            )
        return lift_pointwise(
            self, x, inner.apply_transpose, end="codomain",
            role=FieldRole.SOURCE_SINK, out_space=self._domain_interior,
        )

    @property
    def is_adjointable(self) -> bool:
        return self.inner.is_adjointable

    @property
    def is_assemblable(self) -> bool:
        return self.inner.is_assemblable

    def assembled_matrix(
        self, emit: "Callable[[LinearOperator], sparse.csr_array]", /,
    ) -> "sparse.coo_array":
        r"""The inner's emission in the composite flat layout."""
        return embed_bulk_assembly(
            emit(self.inner), domain=self.domain, codomain=self.codomain,
        )

    def __repr__(self) -> str:
        return f"BulkLift({self.inner!r})"
