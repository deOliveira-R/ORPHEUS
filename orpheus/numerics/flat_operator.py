r"""The flattened realization of a typed-carrier operator.

:class:`FlattenedOperator` conjugates a
:class:`~orpheus.numerics.operator.LinearOperator` whose carrier is a
**flat-vector-like composite** into an operator on **bare 1-D
ndarrays**. "Flat-vector-like" is the *ravellable* protocol
:mod:`~orpheus.numerics.iteration` duck-types on — an instance
``to_flat()`` paired with a class-level ``from_flat(flat, template)``
factory, deliberately unnamed as a type so ``numerics`` need not
import ``transport`` (the canonical instance is the transport
``FullField``):

.. math::

    A_{\rm flat} \;=\; \operatorname{flat} \circ A \circ
        \operatorname{unflat} .

Why it exists (#290 P4 — the diffusion resolvent)
=================================================

:meth:`~orpheus.numerics.operator.LinearOperator.as_matrix` feeds its
apply-to-basis loop with **ndarray** basis columns, so a typed-carrier
operator cannot materialize directly (the honest-scope note on
``as_matrix``: SN composites "stay matrix-free" — they are also far
above any sane size gate). The diffusion loss
:math:`A = L + C - S - B` is the counterexample the note anticipated:
typed on the scalar composite AND small enough for the dense direct
resolvent. This adapter is the one bridge — the flat-layout knowledge
stays where it lives (the carrier's own ``to_flat`` / ``from_flat``,
Pattern 2), and the resolvent is spelled

.. code-block:: python

    A_flat = FlattenedOperator(A, template)     # template: a zero composite
    A_inv  = MatrixInverseOperator(A_flat)      # eager LU — the #290 resolvent
    x_flat = A_inv.apply(q.to_flat())
    x      = type(template).from_flat(x_flat, template)

``domain`` / ``codomain`` need no re-derivation: a composite space
(:class:`~orpheus.numerics.direct_sum.DirectSumSpace`)
already carries the flat direct-sum dimension as its ``shape``
identity, so the inner operator's spaces are reported verbatim and
``as_matrix`` derives ``basis_shape = (n_interior + n_trace,)`` for free.

The TEMPLATE is input-side metadata only: basis vectors are unflattened
through it (shapes, spaces, meshes, concrete composite class), while the
output side just re-flattens whatever composite ``inner.apply`` emits —
role changes (flux in, source out) pass through untouched.

Structural axes: the flattened operator is a *serialization* of
``inner``, not new structure, and the flat chart is an isometry of
coordinates, so it carries exactly the structure ``inner`` carries, by
law: it transposes when ``inner`` does
(:math:`(\flat A\flat^{-1})^{\mathsf T} = \flat A^{\mathsf T}\flat^{-1}`,
:meth:`FlattenedOperator.apply_transpose`) and inverts when ``inner``
does (:math:`(\flat A\flat^{-1})^{-1} = \flat A^{-1}\flat^{-1}`,
:meth:`FlattenedOperator.inverse`: the SN sweep, flattened, is the
near-kernel witness's block route). An inner without an inverse of its
own (the diffusion loss) is still inverted by VALUES, through an
explicit :class:`~orpheus.numerics.matrix_inverse_operator.MatrixInverseOperator`
over the flattened operator. The METRIC-correct adjoint lives on the
TYPED operator, where the block metrics are visible; the flat transpose
is the Euclidean one. (Until 2026-10-31 the adapter was apply-only by
declaration: its ``is_adjointable`` read ``False`` while U0's
``apply_transpose`` worked, and the algebra's ``.dual()`` door refused a
transpose it could realise.)
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable, Optional, cast

import numpy as np

from orpheus.numerics.operator import LinearOperator, adjointable, invertible

if TYPE_CHECKING:
    from scipy import sparse

    from orpheus.numerics.space import FunctionSpace


__all__ = ["FlattenedOperator"]


class FlattenedOperator(LinearOperator):  # concept: ends | role: arm | kind: morphism.operator
    r"""``flat ∘ A ∘ unflat`` — a typed-carrier operator on bare 1-D vectors.

    (Deliberately unparameterized, the ndarray-carrier family
    convention — the ``IsotropicScattering`` / ``DiagonalOperator``
    precedent: the carrier TypeVars are bounded by the typed-vector
    protocol a bare ``ndarray`` does not satisfy.)

    Parameters
    ----------
    inner : LinearOperator
        The typed-carrier operator (e.g. the diffusion loss
        ``L + C − S − B`` on the scalar composite).
    template : ravellable composite
        A composite instance supplying the unflatten metadata (shapes,
        spaces, meshes, concrete class) — canonically a zero composite
        on the operator's mesh. Must satisfy
        ``from_flat(template.to_flat(), template) ≡ template``
        structurally (the round-trip invariant of the flat protocol).

    Notes
    -----
    ``apply(x)`` accepts a member of :attr:`domain` (a composite) or its
    coordinate vector of the domain's exact shape, read through the
    domain's chart (``coordinates_of``), and returns the 1-D flattened
    action. The input basis element is
    reconstructed as the SAME concrete class as ``template`` (via the
    carrier's ``from_flat``); the output is whatever composite
    ``inner.apply`` emits, re-flattened via ITS ``to_flat``.
    """

    def __init__(self, inner: "LinearOperator", template: Any) -> None:
        self.inner = inner
        self.template = template
        #: The flat dimension — frozen from the template at construction
        #: (one ``to_flat`` allocation; also the input-size guard).
        self.n_flat: int = int(np.asarray(template.to_flat()).size)

    @property
    def operands(self) -> "tuple[LinearOperator, ...]":
        r"""The operator this is the flat-chart form of."""
        return (self.inner,)

    @property
    def domain(self) -> "Optional[FunctionSpace]":
        # The inner operator's space identity IS flat-compatible: a
        # composite DirectSumSpace's ``shape`` is the direct-sum flat
        # dimension, so as_matrix derives basis_shape from it directly.
        return getattr(self.inner, "domain", None)

    @property
    def codomain(self) -> "Optional[FunctionSpace]":
        return getattr(self.inner, "codomain", None)

    def apply(self, x: Any, /) -> np.ndarray:
        r"""Return ``inner.apply(unflat(x)).to_flat()``; ``x`` is a flat vector or a member of :attr:`domain`."""
        flat = self._flat_coordinates(x, self.domain)
        if flat.size != self.n_flat:
            raise ValueError(
                f"FlattenedOperator.apply: input size {flat.size} does "
                f"not match the template's flat size {self.n_flat}."
            )
        carrier = type(self.template).from_flat(flat, self.template)
        return np.asarray(self.inner.apply(carrier).to_flat())

    # ── Assembly passthrough (stencil-assembly 2b) ────────────────────
    #
    # The flat serialization is TRANSPARENT to structural assembly: a
    # typed operator's sparse emission is ALREADY in the flat layout
    # (the emitters scatter into the carrier's own ``to_flat`` DOF
    # numbering, the 2-P0 never-re-derive rule), so the flattened view's
    # emission IS the inner operator's, dimension-checked against the
    # template. Through it ``dense`` reaches the diffusion resolvent:
    # ``MatrixInverseOperator(FlattenedOperator(A, t))`` LU-factors the
    # assembled matrix instead of probing n columns.

    def apply_transpose(self, y: Any, /) -> np.ndarray:
        r"""Return ``inner.apply_transpose(unflat(y)).to_flat()``: the transpose of ``flat ∘ A ∘ unflat`` by law.

        The flat chart and the template's carrier are an isometry of
        coordinates, so :math:`(\flat A\, \flat^{-1})^{\mathsf T} =
        \flat A^{\mathsf T} \flat^{-1}`; the template unflattens the
        codomain's coordinates, which is the domain's for the endomorphisms
        this adapter serves (a square inner, :attr:`n_flat` on both ends).
        """
        flat = self._flat_coordinates(y, self.codomain)
        if flat.size != self.n_flat:
            raise ValueError(
                f"FlattenedOperator.apply_transpose: input size {flat.size} does "
                f"not match the template's flat size {self.n_flat}."
            )
        carrier = type(self.template).from_flat(flat, self.template)
        return np.asarray(self.inner.dual().apply(carrier).to_flat())

    @staticmethod
    def _flat_coordinates(x: Any, space: "Optional[FunctionSpace]") -> np.ndarray:
        r"""The flat coordinates of ``x`` in ``space``'s chart: a member of the declared end
        (a composite) or its bare coordinate vector (#707 A1; the template
        retires in A4, NM-2)."""
        coordinates = x if space is None else space.coordinates_of(x)
        return np.asarray(coordinates, dtype=float).ravel()

    @property
    def is_invertible(self) -> bool:
        r"""The flat chart is an isometry of coordinates, so this inverts exactly when ``inner`` does."""
        return invertible(self.inner)

    def inverse(self) -> "FlattenedOperator":
        r"""Return ``flat ∘ A⁻¹ ∘ unflat``: :math:`(\flat A\,\flat^{-1})^{-1} = \flat A^{-1} \flat^{-1}`, by law.

        The inverse of a flattened operator is the flattened inverse, on the
        same template (the endomorphisms this adapter serves keep one chart on
        both ends): the SN sweep, flattened, is the inverse of the flattened
        :math:`L + C`. The near-kernel witness's block route reads it.
        """
        if not invertible(self.inner):
            raise ValueError(
                f"FlattenedOperator.inverse: the inner {type(self.inner).__name__} does not invert."
            )
        return FlattenedOperator(self.inner.inverse(), self.template)

    @property
    def is_adjointable(self) -> bool:
        r"""The flat chart is an isometry of coordinates, so this transposes exactly when ``inner`` does.

        :meth:`apply_transpose` realises the transpose through the inner
        operator's dual arrow; until this flag was derived (2026-10-31) it read
        the base's ``False`` while that method worked, and the algebra's
        ``.dual()`` door refused a transpose the adapter could realise (the
        diffusion pencil's annihilation check, reached once the check spelled
        the transpose through the door).
        """
        return adjointable(self.inner)

    @property
    def is_assemblable(self) -> bool:
        return self.inner.is_assemblable

    def assembled_matrix(
        self, emit: "Callable[[LinearOperator], sparse.csr_array]", /,
    ) -> "sparse.sparray | sparse.spmatrix":
        r"""Return the inner operator's emission (the flat layouts coincide).

        Raises
        ------
        ValueError
            The inner emission's dimensions contradict the template's
            flat size: a layout drift between an emitter and the
            carrier's ``to_flat`` (impossible by construction; checked
            because silence here would corrupt every consumer).
        """
        matrix = emit(self.inner)
        rows, cols = cast("tuple[int, int]", matrix.shape)
        if rows != self.n_flat or cols != self.n_flat:
            raise ValueError(
                f"FlattenedOperator's assembly: the inner emission is "
                f"{rows}×{cols} but the template's flat size is "
                f"{self.n_flat}: an emitter drifted from the carrier's "
                f"to_flat layout."
            )
        return matrix

    def __repr__(self) -> str:
        return (
            f"FlattenedOperator({self.inner!r}, n_flat={self.n_flat})"
        )
