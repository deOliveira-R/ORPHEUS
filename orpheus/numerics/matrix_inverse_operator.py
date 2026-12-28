r"""The dense direct inverse :math:`A^{-1}` of a small materializable operator.

The fourth member of the #226 inverse family (taxonomy §12 step 5).
``A.inverse()`` is a STRUCTURE-KEYED factory — the concrete subclass is
the mathematical OBJECT the inverse is, never the algorithm's name
(taxonomy §13): a schedule-triangular forward returns the
direct-substitution :class:`~orpheus.sn.operators.sweep_operator.SweepOperator`;
a general sum returns the preconditioned-splitting
:class:`~orpheus.numerics.green_operator.GreenOperator`; a value-bearing
leaf returns the pointwise :class:`~orpheus.numerics.operator.InverseOperator`.
This class is the inverse of a **structureless small** operator — the 0-D
energy spectrum, a CP collision-probability block, any composition whose
only exploitable property is that it FITS: materialize
:math:`[A]` (:func:`~orpheus.numerics.assembled_operator.dense`: its
structural assembly where it emits one, else the probed
:meth:`~orpheus.numerics.operator.LinearOperator.as_matrix`), factor it once
(LU), and every :meth:`apply` is a direct backsolve.

**The name is earned** (taxonomy §13, M-row):

* **M-materialise** — ``Ainv.as_matrix() @ A.as_matrix() ≈ I`` BOTH ways
  **at MACHINE·cond precision**. The precision GRAIN is the
  distinguisher, not the method's existence (spec §27.A): ``as_matrix``
  is a universal base method, so an iterative inverse also satisfies the
  identity — but only to its driver tolerance (each of its columns is an
  iterative solve), while this class's :meth:`as_matrix` override is one
  batched backsolve on the identity against the SAME LU factorization —
  no second realization, no iteration floor.
* **M-direct** — the true residual :math:`\lVert A(A^{-1}q) - q\rVert \le
  K\,\varepsilon_{\mathrm{mach}}\,\kappa(A)\,\lVert q\rVert` at
  machine-times-condition grain (a DIRECT solve, not an iteration
  tolerance), and the result is bit-identical under any
  ``initial_guess`` — an exact inverse has nothing to seed, so the
  canonical family keyword is accepted and ignored (contrast the sweep's
  Carlson closure and the Green's splitting start, which consume it).

**Values, not structure — the guard difference.** The constructor
deliberately does NOT require ``inner.is_invertible``. That predicate is
STRUCTURAL — it reads the operand tree (a sum of two or more terms is
never invertible by itself: its inverse is named by its split, ruling 50 of
numerics_untangling.md). The matrix realization reads VALUES: ``(L+C) − S``,
a sum the algebra will not invert, materializes to a perfectly invertible
matrix, and THIS class inverts it. That is the
taxonomy §3 ``strategy=`` override seam realized honestly: not a flag on
``.inverse()`` but an explicit construction by a consumer who knows the
problem is small (the type IS the strategy choice). The guards that
remain are the honest ones — the size gate
(:class:`~orpheus.numerics.operator.MatrixTooLarge` propagates from the
eager materialization), squareness (a rectangular operator has no
two-sided inverse), and exact singularity (a zero LU pivot raises
:class:`numpy.linalg.LinAlgError` at CONSTRUCTION — this module family's
composition-time-not-call-time principle; NEAR-singularity is not
refused, it is priced into the M-direct :math:`\kappa(A)` bound).

**Consumers.** ``direct_eigenvalue``'s (the test-side dense oracle,
``tests/gates/numerics/_dense_eigen_oracle.py``, once in production)
dense ``np.linalg.solve(A, F)`` IS this operator's action written as free
functions — the latent consumer that made the promotion finishable
(taxonomy §5); the engine itself stays ndarray-pure (its closed-form
verification is the point). The homogeneous solver is the FIRST
production consumer (taxonomy step 5b):
:func:`~orpheus.homogeneous.solver.solve_homogeneous_infinite` spells
``K = MatrixInverseOperator(loss) @ production`` and reads the eigenvalue
by the rank-one route, :math:`k = \langle \nu\Sigma_f, A^{-1}\chi\rangle`
(one ``MatrixInverseOperator`` apply, no dense eigen-solve) — the explicit direct-realization choice over the
structure-keyed ``loss.inverse()`` (which would return the iterative
Green splitting). CP's ``[P]`` — dense by construction, §14b — is the
next production method in line.

**Placement.** A leaf module importing :mod:`orpheus.numerics.operator`
and :mod:`orpheus.numerics.assembled_operator` (for :func:`dense`), one tier
below the assembly functor in the concept order; nothing in ``operator.py``
routes back here. Since step 5 ONE structure-keyed factory does:
:meth:`~orpheus.numerics.coupled_system.CoupledOperator.inverse` returns
this type for a non-triangular square materializable block grid (a late
import on its side — the coupled grid's whole-system EXTRACT), and its
typed carrier round-trips through the :meth:`apply` /
:meth:`apply_transpose` ravellable seam below.
"""
from __future__ import annotations

import warnings
from functools import cached_property
from typing import Any, Optional, cast

import numpy as np
from numpy.linalg import LinAlgError
from scipy.linalg import LinAlgWarning, lapack, lu_factor, lu_solve

from orpheus.numerics.assembled_operator import dense
from orpheus.numerics.identification import Identification
from orpheus.numerics.space import act_on_flat_coordinates, admit_matrix
from orpheus.numerics.operator import (
    InverseWrapMixin,
    LinearOperator,
    MatrixTooLarge,
    DescentVerdict,
    injective_inverse_descends,
    _resolve_basis_shape,
)

__all__ = ["MatrixInverseOperator"]


class MatrixInverseOperator(InverseWrapMixin["LinearOperator"], LinearOperator):  # concept: inverse | role: weld | kind: morphism.operator | welded: inverse, algorithm
    r"""The inverse operator :math:`A^{-1}` of a small materializable ``A``,
    realized as a one-time LU factorization of ``dense(inner)`` (its
    structural assembly where it emits one, else its probed
    :meth:`~orpheus.numerics.operator.LinearOperator.as_matrix`) plus a
    direct backsolve per :meth:`apply`.

    Construction is EAGER: the materialization IS the guard. Size
    (:class:`~orpheus.numerics.operator.MatrixTooLarge`), squareness
    (``ValueError``), and exact singularity
    (:class:`numpy.linalg.LinAlgError`) all surface here, never at apply
    time. ``inner.is_invertible`` is deliberately not consulted — the
    matrix realization reads values, not structure (see the module
    docstring for the ``(−S)+(L+C)`` witness).

    The wrap-delegate back-half — (``apply`` inverts,
    ``solve`` un-inverts), the domain↔codomain swap, ``solve`` = the
    forward matvec ``inner.apply``, and the object-identity involution
    ``inverse() → inner`` — is inherited from
    :class:`~orpheus.numerics.operator.InverseWrapMixin`. This class
    keeps the family's three per-sibling pieces: its ctor guard, its
    :meth:`apply` body, and ``__repr__``.

    Parameters
    ----------
    inner : LinearOperator
        The forward operator to invert. Anything with a working
        :meth:`~orpheus.numerics.operator.LinearOperator.as_matrix` —
        which is any apply-bearing operator below the size gate.
    basis_shape : tuple[int, ...], optional
        The element shape ``inner.apply`` consumes; resolution shares
        :meth:`~orpheus.numerics.operator.LinearOperator.as_matrix`'s
        single source (explicit wins, else ``inner.domain.shape``, else
        an informative ``ValueError``). It is the materialisation's probe
        shape; the operands are members of ``inner``'s ends, or, when
        ``inner`` is unposed, arrays of this shape.
    max_dimension : int, optional
        The materialization size gate, forwarded to ``dense``
        (default ``4096`` — see
        :class:`~orpheus.numerics.operator.MatrixTooLarge`).
    """

    def __init__(
        self,
        inner: "LinearOperator",
        *,
        basis_shape: tuple[int, ...] | None = None,
        max_dimension: int = 4096,
    ) -> None:
        shape = _resolve_basis_shape(inner, basis_shape)
        matrix = dense(inner, basis_shape=shape, max_dimension=max_dimension)
        rows, cols = matrix.shape
        if rows != cols:
            raise ValueError(
                f"MatrixInverseOperator requires a SQUARE materialization; "
                f"{type(inner).__name__} materialized as {rows}×{cols} "
                f"(basis shape {shape}). A rectangular operator has no "
                f"two-sided inverse — M-materialise is unsatisfiable."
            )
        #: The charts of A (A⁻¹ maps them the other way): its two ends, or,
        #: unposed, ℝ^basis_shape on both, the carrier it was materialised over.
        self._domain_chart, self._codomain_chart = admit_matrix(
            (rows, cols), inner.domain, inner.codomain, owner=f"MatrixInverseOperator({type(inner).__name__})",
            unposed=(shape, shape),
        )
        #: The 1-norm of the materialised operator, read BEFORE the in-place
        #: factorisation overwrites it: the reciprocal-condition estimate needs it.
        self._norm_1 = float(np.abs(matrix).sum(axis=0).max()) if matrix.size else 0.0
        # One factorization for the operator's lifetime; scipy's own
        # singularity signal is a WARNING (getrf info > 0), which would
        # let a zero pivot flow into inf/nan backsolves — silence it and
        # raise the loud construction-time error from the U diagonal
        # instead (exactly the condition scipy warns on). Cardinal Rule 1:
        # fail at construction, never return a non-inverse.
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", LinAlgWarning)
            # ``matrix`` is a fresh ctor-local from ``dense`` — factor it
            # in place (1×n² transient instead of 2× at the gate ceiling).
            self._lu = lu_factor(matrix, overwrite_a=True)
        if np.any(np.diag(self._lu[0]) == 0.0):
            raise LinAlgError(
                f"MatrixInverseOperator: the materialization of "
                f"{type(inner).__name__} is exactly singular (zero LU "
                f"pivot) — the operator has no inverse. (Near-singular "
                f"operators are NOT refused; their conditioning is priced "
                f"into the M-direct residual bound.)"
            )
        super().__init__(inner)

    def descends_by_law(self, identification: Identification) -> Optional[DescentVerdict]:
        r"""The forward's verdict read through the dimensions: this inverse exists only of an injective forward, its construction refusing a zero pivot."""
        return injective_inverse_descends(self.inner, identification)

    @cached_property
    def reciprocal_condition(self) -> float:
        r"""LAPACK's estimate of :math:`1/\kappa_1(A) = 1/(\lVert A\rVert_1 \lVert A^{-1}\rVert_1)`, from the factors.

        ``getrf``'s factors and the 1-norm read before the factorisation
        overwrote :math:`A`, handed to ``gecon``: :math:`O(n^2)` on top of the
        :math:`O(n^3)` factorisation, so a factorising method records its
        conditioning for free (the space-membership campaign's R3.4: a
        near-singular posing is solved, never refused, and its conditioning
        is recorded). ``gecon`` is an estimate, never larger than the true
        :math:`1/\kappa_1` by more than a modest factor, and usually exact
        (``[M]`` the test-architect: 5 of 5 matrices within 1.000).
        """
        if self._norm_1 == 0.0:
            return 0.0
        (gecon,) = lapack.get_lapack_funcs(("gecon",), (self._lu[0],))
        rcond, info = gecon(self._lu[0], self._norm_1, norm="1")
        if info != 0:
            raise ValueError(f"MatrixInverseOperator: LAPACK gecon returned info = {info}.")
        return float(rcond)

    def _flat_of(self, x: Any) -> np.ndarray:
        r"""Ravel a TYPED (ravellable) operand through its ``to_flat``.

        An array operand never comes here: it is a member of a space and acts
        through :func:`~orpheus.numerics.space.act_on_flat_coordinates`."""
        return np.asarray(x.to_flat(), dtype=float).ravel()

    def _returned_as(self, solution: np.ndarray, x: Any, space: Any) -> Any:
        r"""Re-type a backsolve result as a member of its carrier space.

        A TYPED (ravellable) operand's solution is the space's member with
        those coordinates (:meth:`~orpheus.numerics.space.FunctionSpace.member`,
        the inverse of the chart, #707 ruling R5): it carries the SPACE's
        member roles (a solution is a state, never the rhs's source role,
        the role-honesty half of the typed seam). An operator that declares
        no space has no chart to invert, and refuses.
        """
        del x
        if space is None:
            raise ValueError(
                f"MatrixInverseOperator: a typed (ravellable) operand needs "
                f"a carrier space to mint the typed result; "
                f"{type(self.inner).__name__} declares no space. Pass arrays, "
                f"or declare the operator's ends."
            )
        return space.member(solution)

    def apply(self, x: Any, /, *, initial_guess: Any | None = None) -> Any:
        r"""Return :math:`A^{-1}x` — one LU backsolve against the stored factors.

        ``initial_guess`` is the inverse family's canonical driver
        signature (taxonomy §12 step 3); an exact direct inverse has
        nothing to seed, so it is accepted and unused — which is
        precisely the M-direct seed-independence invariant. An array
        operand is a member of ``A``'s codomain and the solution an element
        of ``A``'s domain, in its exact shape
        (:func:`~orpheus.numerics.space.act_on_flat_coordinates`;
        :meth:`apply_transpose` is the same call with the ends swapped). A typed
        (ravellable) operand round-trips through the carrier seam
        (:meth:`_flat_of` / :meth:`_returned_as` — the solution is minted
        as a member of the DOMAIN).
        """
        del initial_guess  # exact direct inverse — M-direct IS seed-independence
        if not hasattr(x, "to_flat"):
            return act_on_flat_coordinates(self._codomain_chart, self._domain_chart, x, lambda v: lu_solve(self._lu, v))
        return self._returned_as(lu_solve(self._lu, self._flat_of(x)), x, self.inner.domain)

    @property
    def is_adjointable(self) -> bool:
        r"""``True`` unconditionally — the transpose of a MATERIALIZED
        matrix is free: :meth:`apply_transpose` backsolves the SAME LU
        factors under LAPACK's transpose flag (no re-factorization, no
        dependence on ``inner``'s own adjointability — the matrix
        realization reads values, and a value matrix always transposes)."""
        return True

    def apply_transpose(self, b: Any, /) -> Any:
        r"""Return :math:`A^{-\mathsf T}b` — the transpose backsolve on the
        stored factors (``lu_solve(..., trans=1)``).

        The arm the operator-algebra swap law rides (#280 R5/R11):
        ``grid.H.inverse()`` routes through
        ``AdjointOperator.inverse() = inner.inverse().H``, whose ``.H``
        exists only because THIS inverse is adjointable — the metric
        conjugation then wraps this Euclidean transpose backsolve. An array
        operand is a member of ``A``'s domain and the result an element of
        ``A``'s codomain (#683: the transpose arm once reshaped to the domain's
        basis shape on both arms). A typed operand's result is a member of
        the CODOMAIN (the transpose maps the opposite way).
        """
        if not hasattr(b, "to_flat"):
            return act_on_flat_coordinates(
                self._domain_chart, self._codomain_chart, b, lambda v: lu_solve(self._lu, v, trans=1),
            )
        return self._returned_as(lu_solve(self._lu, self._flat_of(b), trans=1), b, self.inner.codomain)

    def as_matrix(
        self,
        *,
        basis_shape: tuple[int, ...] | None = None,
        max_dimension: int = 4096,
    ) -> np.ndarray:
        r"""Materialize :math:`[A^{-1}]` — one batched backsolve on the identity.

        The structure-specific override (taxonomy §11.4): the dimension
        is already known from construction and the LU factors already
        held, so the generic apply-to-basis loop collapses to
        ``lu_solve(lu, I)`` — the same math, batched in one LAPACK call.
        The base contract is honored: an explicit ``basis_shape`` must
        agree with the materialized dimension, and ``max_dimension``
        still gates (the caller may pass a tighter budget than the
        constructor's).
        """
        n = self._lu[0].shape[0]
        if basis_shape is not None and int(np.prod(basis_shape)) != n:
            raise ValueError(
                f"as_matrix on MatrixInverseOperator: basis_shape "
                f"{basis_shape} (dimension {int(np.prod(basis_shape))}) "
                f"contradicts the materialized dimension {n}."
            )
        if n > max_dimension:
            raise MatrixTooLarge(
                f"as_matrix on MatrixInverseOperator: dimension {n} "
                f"exceeds max_dimension={max_dimension}."
            )
        return lu_solve(self._lu, np.eye(n))

    def __repr__(self) -> str:
        n = self._lu[0].shape[0]
        return f"MatrixInverseOperator({self.inner!r}, n={n})"
