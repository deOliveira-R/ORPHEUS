r"""#705 — a round-trip shortcut is taken only where a checked predicate proves it.

The user's ruling (2026-11-10): "To be able to take the shortcut, we must be
able to predict that the shortcut is correct." Several methods return a stored
object in place of computing a round trip (``A.H.H is A``, ``(A⁻¹)⁻¹ is A``,
the swap law ``(A*)⁻¹ = (A⁻¹)*``, the axis retraction/pullback pair). On a
metric with zero weights an operator ``A : V → W`` is a map on the quotient
``V / ker G_V``, and it has an adjoint there iff it satisfies the KERNEL
CONDITION (ruling 80, ``spaces.rst`` ``spaces-adjoint-kernel-condition``)::

    P_W A (I − P_V) = 0,        P = G⁺G  (FunctionSpace.project_live).

Computed out, the double adjoint is ``(A*)* = G_W⁺ (G_V⁺ Aᵀ G_W)ᵀ G_V =
P_W A P_V`` (the metrics are symmetric by admission). So the shortcut ``A.H.H
is A`` is exact on the quotient iff ``A − P_W A P_V = (I − P_W) A``, i.e. iff
the kernel condition holds; when it fails no adjoint exists and ``.H`` must
refuse with :class:`~orpheus.numerics.operator.MissingAdjoint`.

Every row compares a SHORTCUT with the round trip COMPUTED by constructing the
wrapper directly (``AdjointOperator(A.H)``, a dense solve against the
wrapper's materialised matrix), never by a flag. The spec, with each row's
predicate, tolerance derivation and mutation, is
``scratch/shortcut_census/gate_spec.md``.

Row kinds: THEOREM (a law for every admissible input) unless marked RECORD.
V&V level L0 (term verification of the operator algebra's laws against dense
``numpy`` references built from the operator's own ``apply`` on unit vectors;
nothing on the reference side is built by the algebra under test).

Red today, by design (each turned green by the named plan step of
``~/.claude/plans/zesty-dazzling-hanrahan.md``):

* step 2 (the predicate in ``LinearOperator.adjoint``): every ``test_d_*``
  refusal row and ``test_e2_the_predicate_runs_on_a_degenerate_domain``;
* the ``HilbertMetric.kernel_basis`` law rows (``test_k_*``): the verb the
  orchestrator ruled for the exact check (2026-11-10), not yet written.

Tolerances: ``64ε`` relative for exact algebra (a dense product of a 3×3
matrix and at most three diagonal or dense 3×3 metric faces; measured ≤ 2ε,
``scratch/shortcut_census/probes/measure_fixtures.py``); ``SAFETY · κ · ε``
for a matrix inverse (κ the 2-norm condition number of the inverted matrix,
``SAFETY = 64``); the Green's own ``tol`` (times κ and a safety of 10) for
``GreenOperator``.

``-O``-safe: every assertion is ``np.testing`` or ``pytest.fail``/``raises``.
"""

from __future__ import annotations

import numpy as np
import pytest

from orpheus.numerics.elementary_operators import DiagonalOperator, PermutationOperator
from orpheus.numerics.metric import DenseMetric, MetricSide
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.declaration import Coord
from orpheus.numerics.factor import Kind, Variance
from tests.gates._dense import declared_kernel
from tests.gates.numerics._declared_support import declared_mod_kernel
from orpheus.numerics.operator import (
    AdjointOperator,
    IdentityOperator,
    InverseOperator,
    LinearOperator,
    MissingAdjoint,
    adjointable,
    invertible,
)
from orpheus.numerics.space import FunctionSpace
from tests.gates.numerics.test_linear_combination import Mat, _space

pytestmark = [
    pytest.mark.l0,
    pytest.mark.rests_on(
        "tests/gates/numerics/test_quotient_metric.py::test_B3_project_live_is_the_g_orthogonal_projector_onto_range_g",
        "tests/gates/numerics/test_quotient_metric.py::test_B1_metric_rank_is_the_hand_count",
    ),
]

_EPS = float(np.finfo(float).eps)
_EXACT = 64.0 * _EPS
_SAFETY = 64.0
#: The fragment the predicate's refusal must carry (the orchestrator, 2026-11-10).
_KERNEL = "kernel condition"


def _fail(msg: str) -> None:
    pytest.fail(msg)


def _wrap(op) -> AdjointOperator:
    """``AdjointOperator(op)`` built directly (the computed path), through the static narrowing."""
    if not adjointable(op):
        _fail(f"fixture: {type(op).__name__} is not adjointable")
    return AdjointOperator(op)


def _inv(op) -> LinearOperator:
    """``op.inverse()`` through the static narrowing."""
    if not invertible(op):
        _fail(f"fixture: {type(op).__name__} is not invertible")
    return op.inverse()


# ───────────────────────────────────────────────────────────────────────
# ADAPTER — the one place that names the kernel-basis verb's spelling
# ───────────────────────────────────────────────────────────────────────


def _kernel_basis(space: FunctionSpace) -> np.ndarray:
    r"""The columns of an ``(n, k)`` array spanning ``ker G`` of ``space``'s metric,
    ``k = n − rank``, in the flat (C-order) chart. The ruled verb is
    ``HilbertMetric.kernel_basis()`` (the orchestrator, 2026-11-10); if it lands with
    another signature, re-spell it HERE only."""
    # PORT (W2a A5 prototype): the verb landed on the space
    return np.asarray(space.kernel_basis(), dtype=float)


def _project_live(space: FunctionSpace, x):
    r"""PORT (W2a A5 prototype): ``P = G⁺G`` is the round trip of the whole identification, ``raise(lower(x))``."""
    return space.dual().apply_metric(space.apply_metric(x))


def _dense_space(name: str, gram, dim: int) -> FunctionSpace:
    r"""PORT (W2a A5 prototype): a dense-Gram space today declares its kernel and the side its matrix is on."""
    g = np.asarray(gram, float)
    kernel = declared_kernel(g, dim) if dim else Coord(g.shape[0], ())
    return declared_mod_kernel(name, (g.shape[0],), Variance(Kind.FUNCTION, VarianceChart.DENSITY), form=DenseMetric.of(g, kernel=kernel, side=MetricSide.METRIC))


# ───────────────────────────────────────────────────────────────────────
# Fixtures — every operator is built in the test body (L100: a rebinding arm
# cannot reach an object built at collection)
# ───────────────────────────────────────────────────────────────────────


def _dense_singular(name: str) -> FunctionSpace:
    """A rank-2 dense Gram on ℝ³ with exact integer entries: ``G = B Bᵀ``."""
    B = np.array([[1.0, 1.0], [0.0, 1.0], [1.0, 0.0]])
    return _dense_space(name, B @ B.T, 1)


#: name -> (domain, codomain) on ℝ³; the domain degenerate in every row but
#: the codomain-only one.
_DEGENERATE = {
    "diag_domain": lambda: (_space("sp_dv", [1.0, 0.0, 2.0]), _space("sp_dw", [4.0, 1.0, 0.25])),
    "diag_both": lambda: (_space("sp_bv", [1.0, 0.0, 2.0]), _space("sp_bw", [0.0, 1.0, 0.25])),
    "dense_both": lambda: (_dense_singular("sp_xv"), _dense_singular("sp_xw")),
}
_FULL_RANK = {
    "diag": lambda: (_space("sp_fv", [1.0, 2.0, 0.5]), _space("sp_fw", [4.0, 1.0, 0.25])),
    "dense": lambda: (
        _dense_space("sp_gd", [[2.0, 0.5, 0.0], [0.5, 1.0, 0.25], [0.0, 0.25, 4.0]], 0),
        _dense_space("sp_gw", [[2.0, 0.5, 0.0], [0.5, 1.0, 0.25], [0.0, 0.25, 4.0]], 0),
    ),
}


def _matrix(op: LinearOperator, n: int = 3) -> np.ndarray:
    """The dense matrix of ``op`` from its own ``apply`` on unit vectors."""
    return np.column_stack([np.asarray(op.apply(e), dtype=float) for e in np.eye(n)])


def _proj(space: FunctionSpace, n: int = 3) -> np.ndarray:
    return np.column_stack([np.asarray(_project_live(space, e), dtype=float) for e in np.eye(n)])


def _respecting(seed: int, V: FunctionSpace, W: FunctionSpace) -> np.ndarray:
    """A random 3×3 matrix with its kernel-to-live block removed: ``A − P_W A (I − P_V)``."""
    A = np.random.default_rng(seed).standard_normal((3, 3)) + 3.0 * np.eye(3)
    return A - _proj(W) @ A @ (np.eye(3) - _proj(V))


def _leaking(seed: int, V: FunctionSpace, W: FunctionSpace, size: float = 1.0) -> np.ndarray:
    """A kernel-respecting matrix plus a leak of relative ``size`` from ``ker G_V`` into the live part of W."""
    A = _respecting(seed, V, W)
    K = _kernel_of(V)
    z = K[:, 0]
    live = _proj(W) @ np.random.default_rng(seed + 1000).standard_normal(3)
    return A + size * np.linalg.norm(A, 2) * np.outer(live / np.linalg.norm(live), z / np.linalg.norm(z))


def _kernel_of(V: FunctionSpace) -> np.ndarray:
    """A kernel basis computed in the TEST from ``I − P`` (independent of the verb under test)."""
    Q = np.eye(3) - _proj(V)
    u, s, _ = np.linalg.svd(Q)
    return u[:, s > 0.5]


class TMat(Mat):
    """A ``Mat`` that also realises its transposed solve, so its inverse is adjointable
    (``InverseWrapMixin.is_adjointable`` reads ``is_transpose_invertible``)."""

    @property
    def is_transpose_invertible(self) -> bool:
        return self._inv

    def solve_transpose(self, y):
        return np.linalg.solve(self.M.T, y)


class CountingMat(Mat):
    """A ``Mat`` counting its forward applications (the predicate's probe is a forward apply)."""

    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self.calls = 0

    def apply(self, x):
        self.calls += 1
        return super().apply(x)


# ═══════════════════════════════════════════════════════════════════════
# A — S1, the double adjoint on a degenerate metric: the four-part shape
# ═══════════════════════════════════════════════════════════════════════


@pytest.mark.verifies("g-adjoint-definition")
@pytest.mark.parametrize("case", list(_DEGENERATE))
@pytest.mark.parametrize("seed", [1, 2, 3])
def test_a_the_computed_double_adjoint_is_the_live_sandwich(case, seed):
    r"""(a) ``_wrap(A.H)`` (the double adjoint COMPUTED, bypassing
    ``AdjointOperator.adjoint``) equals ``P_W A P_V`` to 64ε‖A‖, for a
    kernel-respecting ``A``. THEOREM: ``(A*)* = G_W⁺(G_V⁺AᵀG_W)ᵀG_V``. First red:
    a Riesz leg that is not the metric's (``AdjointOperator.apply`` skipping
    ``♯``)."""
    V, W = _DEGENERATE[case]()
    A = _respecting(seed, V, W)
    computed = _matrix(_wrap(Mat(A, V, W).H))
    ref = _proj(W) @ A @ _proj(V)
    np.testing.assert_allclose(computed, ref, rtol=0, atol=float(_EXACT * np.linalg.norm(A, 2)),
                               err_msg=f"[{case}] computed (A*)* != P_W A P_V")


@pytest.mark.verifies("g-adjoint-definition")
@pytest.mark.parametrize("case", list(_DEGENERATE))
@pytest.mark.parametrize("seed", [1, 2, 3])
def test_b_the_shortcut_agrees_with_the_computed_round_trip_on_the_visible_part(case, seed):
    r"""(b) ``‖P_W (A.H.H − computed) P_V‖ ≤ 64ε‖A‖``, the shortcut read through
    its ``apply``. For an honest shortcut (``A.H.H is A``) this is
    ``P_W(A − P_W A P_V)P_V = 0`` for every ``A`` (the projectors are
    idempotent): the row is blind to the kernel condition by design, and its
    tooth is a shortcut that returns the WRONG object (arm ``hh_scaled``:
    ``AdjointOperator.adjoint`` returning ``2·inner``)."""
    V, W = _DEGENERATE[case]()
    A = Mat(_respecting(seed, V, W), V, W)
    AH = A.H
    short = _matrix(AH.H)
    computed = _matrix(_wrap(AH))
    gap = _proj(W) @ (short - computed) @ _proj(V)
    if np.linalg.norm(gap, 2) > _EXACT * np.linalg.norm(A.M, 2):
        _fail(f"[{case}] shortcut and computed double adjoint differ on the quotient: {np.linalg.norm(gap, 2):.2e}")


@pytest.mark.verifies("g-adjoint-definition")
@pytest.mark.parametrize("case", list(_DEGENERATE))
@pytest.mark.parametrize("seed", [1, 2, 3])
def test_c_the_remainder_is_exactly_invisible(case, seed):
    r"""(c) ``A − computed = (I − P_W) A``: what the shortcut adds over the
    computed round trip lies in ``ker G_W`` entirely. Equivalent to the kernel
    condition (``P_W A − P_W A P_V = P_W A (I − P_V)``), so it holds for every
    operator ``.H`` admits. ACTIVATION leg: the full-norm remainder is nonzero
    (> 1e-3 ‖A‖) on every case whose codomain or domain is degenerate, so the
    row is not comparing equal objects. First red: a leaking ``A`` reaching
    the shortcut (``test_d_*`` stops it at ``.H``)."""
    V, W = _DEGENERATE[case]()
    A = _respecting(seed, V, W)
    op = Mat(A, V, W)
    computed = _matrix(_wrap(op.H))
    remainder = _matrix(op.H.H) - computed
    np.testing.assert_allclose(remainder, (np.eye(3) - _proj(W)) @ A, rtol=0,
                               atol=float(_EXACT * np.linalg.norm(A, 2)), err_msg=f"[{case}] remainder is not (I − P_W) A")
    if np.linalg.norm(remainder, 2) <= 1e-3 * np.linalg.norm(A, 2) and case != "diag_domain":
        _fail(f"[{case}] activation: the shortcut equals the computed round trip in full norm")


# ═══════════════════════════════════════════════════════════════════════
# D — the negative controls: an operator breaking the kernel condition has
# no adjoint, and .H refuses (RED today: .H succeeds)
# ═══════════════════════════════════════════════════════════════════════


@pytest.mark.xfail(strict=True, reason="A5: descent")
@pytest.mark.verifies("g-adjoint-definition")
@pytest.mark.parametrize("case", list(_DEGENERATE))
@pytest.mark.parametrize("seed", [1, 2, 3, 4, 5])
def test_d1_a_leaking_operator_has_no_adjoint(case, seed):
    r"""``P_W A (I − P_V) ≠ 0`` ⟹ ``A.H`` raises ``MissingAdjoint`` naming the
    kernel condition. Five seeds (vv #31: the leak direction varies with the
    seed). RED today: ``.H`` returns an ``AdjointOperator`` whose computed
    double adjoint differs from ``A`` on the quotient."""
    V, W = _DEGENERATE[case]()
    A = Mat(_leaking(seed, V, W), V, W)
    with pytest.raises(MissingAdjoint, match=_KERNEL):
        A.H


@pytest.mark.xfail(strict=True, reason="A5: descent")
@pytest.mark.parametrize("size", [1e-6, 1e-10])
def test_d2_a_small_leak_is_still_refused(size):
    r"""A leak of relative size 1e-6 and 1e-10 (far above the threshold
    ``c·ε``, ``c = 64``) is refused: the bound is not so loose that a small
    leak passes. RED today."""
    V, W = _DEGENERATE["diag_domain"]()
    A = Mat(_leaking(7, V, W, size=size), V, W)
    with pytest.raises(MissingAdjoint, match=_KERNEL):
        A.H


def test_d3_a_rounding_level_leak_is_admitted():
    r"""A leak of relative size 2ε (below ``c·ε``) is NOT refused: the bound is
    not so tight that rounding refuses an honest operator (the production
    population reads ≤ 1.4ε, ``probes/probe_bound.log``). Green today; reds
    under a predicate that compares against an exact zero."""
    V, W = _DEGENERATE["diag_domain"]()
    A = Mat(_leaking(7, V, W, size=2 * _EPS), V, W)
    if not isinstance(A.H, AdjointOperator):
        _fail("a rounding-level leak was refused")


@pytest.mark.parametrize("seed", [1, 2, 3])
def test_d4_a_degenerate_codomain_alone_never_refuses(seed):
    r"""DISCRIMINATION: on a full-rank domain the kernel condition holds for
    every ``A`` (``I − P_V = 0``), even one writing into ``ker G_W``; ``.H``
    must not refuse. Green today; reds under a predicate that also checks the
    codomain side (``(I − P_W) A ≠ 0`` is invisible, not a leak)."""
    V, W = _space("sp_cv", [1.0, 2.0, 0.5]), _space("sp_cw", [0.0, 1.0, 0.25])
    A = Mat(np.random.default_rng(seed).standard_normal((3, 3)), V, W)
    AH = A.H
    np.testing.assert_allclose(_matrix(_wrap(AH)), _proj(W) @ A.M, rtol=0, atol=float(_EXACT * np.linalg.norm(A.M, 2)))


def test_d5_the_old_refusal_still_fires_first():
    r"""WIRING ORDER: an operator that is not adjointable, on a degenerate domain,
    raises the old "not adjointable" refusal and not the kernel condition (no
    probe is applied to an operator with no transpose). Green today and after."""
    V, W = _DEGENERATE["diag_domain"]()
    A = Mat(_leaking(3, V, W), V, W, adjointable=False)
    with pytest.raises(MissingAdjoint) as err:
        A.H
    msg = str(err.value)
    if "not adjointable" not in msg or _KERNEL in msg:
        _fail(f"wrong refusal or order: {msg!r}")


# ═══════════════════════════════════════════════════════════════════════
# E — the route: the predicate runs exactly where it must (AP #26)
# ═══════════════════════════════════════════════════════════════════════


@pytest.mark.parametrize("case", list(_FULL_RANK))
def test_e1_no_probe_on_full_rank_ends(case):
    r"""On two full-rank ends ``.H`` applies the operator 0 times (no check: the
    kernel condition holds vacuously, and a computed probe would read rounding,
    ``probes/probe_bound.log``: 1e-16, not 0). Green today; reds under a
    predicate that probes unconditionally."""
    V, W = _FULL_RANK[case]()
    A = CountingMat(np.eye(3) + 0.1, V, W)
    A.H
    if A.calls != 0:
        _fail(f"[{case}] .H applied A {A.calls} times on full-rank ends")


@pytest.mark.xfail(strict=True, reason="A5: descent")
@pytest.mark.parametrize("case", list(_DEGENERATE))
def test_e2_the_predicate_runs_on_a_degenerate_domain(case):
    r"""On a degenerate domain ``.H`` applies the operator at least once (the
    probe) and at most ``k = n − rank`` + 1 times (the exact check plus one
    scale matvec). RED today (0 applications): the X1 activation witness that
    the predicate executes."""
    V, W = _DEGENERATE[case]()
    A = CountingMat(_respecting(1, V, W), V, W)
    A.H
    k = V.n_coordinates - V.rank
    if not 1 <= A.calls <= k + 1:
        _fail(f"[{case}] .H applied A {A.calls} times; expected 1..{k + 1}")


# ═══════════════════════════════════════════════════════════════════════
# F — nonsingular metrics: the shortcut equals the computed round trip in full norm
# ═══════════════════════════════════════════════════════════════════════


@pytest.mark.verifies("g-adjoint-definition")
@pytest.mark.parametrize("case", list(_FULL_RANK))
def test_f1_double_adjoint_full_norm(case):
    r"""S1 on full-rank metrics: ``A.H.H`` and ``_wrap(A.H)`` agree in
    full norm. Tolerance ``64·κ(G)·ε`` for the dense metric (two Gram faces,
    one a solve), 64ε for the diagonal. Partner of the identity-only rows
    ``test_linear_combination.py::test_c26`` and ``test_riesz_legs.py:229``."""
    V, W = _FULL_RANK[case]()
    A = Mat(np.random.default_rng(11).standard_normal((3, 3)), V, W)
    kappa = max(np.linalg.cond(_matrix_of_metric(V)), np.linalg.cond(_matrix_of_metric(W)))
    np.testing.assert_allclose(_matrix(A.H.H), _matrix(_wrap(A.H)), rtol=0,
                               atol=float(_SAFETY * kappa * _EPS * np.linalg.norm(A.M, 2)))


def _matrix_of_metric(V: FunctionSpace) -> np.ndarray:
    return np.column_stack([np.asarray(V.apply_metric(e), dtype=float) for e in np.eye(3)])


@pytest.mark.verifies("g-adjoint-definition")
def test_f2_the_dual_involution_is_computed_exactly():
    r"""S2: ``A.dual().dual() is A``, and the computed double dual
    ``_DualOperator(_narrow_dual(A))`` (built by ``A.dual().dual`` bypassed through the
    class) applies ``A`` bit-exactly (array_equal: two transposes of a
    transpose, no arithmetic)."""
    from orpheus.numerics.operator import _DualOperator

    V, W = _FULL_RANK["diag"]()
    A = Mat(np.random.default_rng(12).standard_normal((3, 3)), V, W)
    if A.dual().dual() is not A:
        _fail("A.dual().dual() is not A")
    d = A.dual()
    if not adjointable(d):
        _fail("fixture: the dual is not adjointable")
        return
    np.testing.assert_array_equal(_matrix(_DualOperator(d)), A.M)


@pytest.mark.verifies("inverse-as-operator")
@pytest.mark.parametrize("case", list(_FULL_RANK))
def test_f3_swap_law_against_the_dense_inverse_of_the_adjoint(case):
    r"""S4 on full-rank metrics: ``A.H.inverse()`` (the swap-law shortcut,
    ``_inv(A).H``) against the dense inverse of the materialised ``A.H``,
    ``64·κ(A.H)·ε``. First red: a swap law routed to the forward solve (arm
    ``swap_forward``)."""
    V, W = _FULL_RANK[case]()
    V, W = V, V  # an endomorphism
    A = TMat(np.random.default_rng(13).standard_normal((3, 3)) + 3 * np.eye(3), V, V, invertible=True)
    AH = A.H
    X = _matrix(AH)
    ref = np.linalg.inv(X)
    np.testing.assert_allclose(_matrix(_inv(AH)), ref, rtol=0,
                               atol=float(_SAFETY * np.linalg.cond(X) * _EPS * np.linalg.norm(ref, 2)))


@pytest.mark.verifies("inverse-as-operator")
def test_f4_the_dual_inverse_against_the_dense_inverse():
    r"""S5: ``_inv(A.dual())`` (``inner.inverse().dual()``) against the dense
    inverse of ``Aᵀ``, ``64·κ·ε``. First green row of S5 (the census found none)."""
    V, _ = _FULL_RANK["diag"]()
    A = TMat(np.random.default_rng(14).standard_normal((3, 3)) + 3 * np.eye(3), V, V, invertible=True)
    ref = np.linalg.inv(A.M.T)
    np.testing.assert_allclose(_matrix(_inv(A.dual())), ref, rtol=0,
                               atol=float(_SAFETY * np.linalg.cond(A.M) * _EPS * np.linalg.norm(ref, 2)))


# ═══════════════════════════════════════════════════════════════════════
# G — S4 on a degenerate metric: the swap law on the quotient
# ═══════════════════════════════════════════════════════════════════════


def _respecting_endo(seed: int, V: FunctionSpace) -> np.ndarray:
    """An invertible endomorphism with ``A(ker G) ⊆ ker G`` (hence ``= ker G``)."""
    A = _respecting(seed, V, V)
    return A + 3.0 * (np.eye(3) - _proj(V))  # keep the kernel-to-kernel block invertible


@pytest.mark.verifies("inverse-as-operator")
@pytest.mark.parametrize("case", ["diag_both", "dense_both"])
@pytest.mark.parametrize("seed", [1, 2, 3])
def test_g1_swap_law_is_the_quotient_inverse(case, seed):
    r"""``A.H.inverse()`` against the COMPUTED quotient inverse of ``A.H``: the
    dense matrix ``X`` of ``A.H`` restricted to ``range G`` (an orthonormal
    basis ``Q`` of it), inverted there: ``x = Q (QᵀXQ)⁻¹ Qᵀ b``. Agreement
    after ``P_V``, ``64·κ·ε``; and the quotient inverse law ``P_V A.H x = P_V
    b``. Both sides of the space are degenerate (an endomorphism of V). First
    red: a swap law routed to the forward solve."""
    V, _ = _DEGENERATE[case]()
    A = TMat(_respecting_endo(seed, V), V, V, invertible=True)
    AH = A.H
    X = _matrix(AH)
    u, s, _ = np.linalg.svd(_proj(V))
    Q = u[:, s > 0.5]
    Xq = Q.T @ X @ Q
    b = np.random.default_rng(seed + 50).standard_normal(3)
    ref = Q @ np.linalg.solve(Xq, Q.T @ b)
    x = np.asarray(_inv(AH).apply(b))
    P = _proj(V)
    tol = _SAFETY * np.linalg.cond(Xq) * _EPS * np.linalg.norm(ref)
    np.testing.assert_allclose(P @ x, P @ ref, rtol=0, atol=tol, err_msg=f"[{case}] swap law != quotient inverse")
    np.testing.assert_allclose(P @ (X @ x), P @ b, rtol=0, atol=float(tol * np.linalg.norm(X, 2)),
                               err_msg=f"[{case}] P A.H (A.H)⁻¹ b != P b")


@pytest.mark.xfail(strict=True, reason="A5: descent")
@pytest.mark.parametrize("case", ["diag_both", "dense_both"])
@pytest.mark.parametrize("seed", [1, 2, 3])
def test_g2_a_leaking_inverse_has_no_adjoint(case, seed):
    r"""The swap law's other spelling: for a leaking invertible ``A`` the
    inverse leaks too, and ``_inv(A).H`` refuses with the kernel condition.
    RED today (``[M]`` census: the swap-law round trip misses by 1.35)."""
    V, _ = _DEGENERATE[case]()
    M = _leaking(seed, V, V) + 3.0 * (np.eye(3) - _proj(V))
    A = TMat(M, V, V, invertible=True)
    with pytest.raises(MissingAdjoint, match=_KERNEL):
        _inv(A).H


# ═══════════════════════════════════════════════════════════════════════
# I — the inverse family: the involution to the wrapper's declared tolerance
# ═══════════════════════════════════════════════════════════════════════


@pytest.mark.verifies("inverse-as-operator")
def test_i1_inverse_operator_involution_against_the_dense_inverse():
    r"""S3, ``InverseOperator``: ``A⁻¹.inverse() is A`` (exact: a direct solve
    is an exact two-sided inverse to κε), and the COMPUTED ``(A⁻¹)⁻¹``, the
    dense inverse of ``A⁻¹``'s materialised matrix, equals ``A`` to
    ``64·κ(A)·ε‖A‖``. Partner of ``test_inverse_universal.py:149``."""
    V, _ = _FULL_RANK["diag"]()
    A = Mat(np.random.default_rng(21).standard_normal((3, 3)) + 3 * np.eye(3), V, V, invertible=True)
    inv = InverseOperator(A)
    if _inv(inv) is not A:
        _fail("(A⁻¹)⁻¹ is not A")
    np.testing.assert_allclose(np.linalg.inv(_matrix(inv)), A.M, rtol=0,
                               atol=float(_SAFETY * np.linalg.cond(A.M) * _EPS * np.linalg.norm(A.M, 2)))


@pytest.mark.verifies("matrix-inverse-materialise")
def test_i2_matrix_inverse_involution_against_the_dense_inverse():
    r"""S3, ``MatrixInverseOperator``: its ``inverse()`` (the inner) against
    the dense inverse of the wrapper's own action, ``64·κ·ε``."""
    from orpheus.numerics.matrix_inverse_operator import MatrixInverseOperator

    V, _ = _FULL_RANK["diag"]()
    A = Mat(np.random.default_rng(22).standard_normal((3, 3)) + 3 * np.eye(3), V, V, invertible=True)
    inv = MatrixInverseOperator(A)
    np.testing.assert_allclose(_matrix(_inv(inv)), np.linalg.inv(_matrix(inv)), rtol=0,
                               atol=float(_SAFETY * np.linalg.cond(A.M) * _EPS * np.linalg.norm(A.M, 2)))


@pytest.mark.verifies("green-split-inverse")
def test_i3_green_involution_to_its_tolerance():
    r"""S3, ``GreenOperator``: ``G.inverse()`` is the forward ``M − N`` (exact),
    while ``G`` is an inverse only to its ``tol``: the computed round trip
    ``(M − N) G q`` misses ``q`` by at most ``10 · tol · κ`` relative, and
    ``_inv(G).apply(G.apply(q))`` the same. RECORD leg: the miss is above
    64ε (``[M]`` census 3.7e-9 at tol 1e-8), so the involution is NOT exact and
    the bound is the Green's ``tol``, not ``ε``."""
    from orpheus.numerics.green_operator import GreenOperator
    from tests.gates.numerics.test_linear_combination import _split

    M, S, F = _split()
    tol = 1e-8
    G = GreenOperator(M, S + F, tol=tol)
    q = np.random.default_rng(23).standard_normal(4)
    A = M.M - S.M - F.M
    rt = np.asarray(_inv(G).apply(G.apply(q)))
    miss = np.linalg.norm(rt - q) / np.linalg.norm(q)
    if miss > 10 * tol * np.linalg.cond(A):
        _fail(f"G⁻¹G q misses q by {miss:.2e} > 10·tol·κ")


# ═══════════════════════════════════════════════════════════════════════
# X — the exact-by-algebra shortcuts (no predicate; the claim "always" is gated)
# ═══════════════════════════════════════════════════════════════════════


def test_x1_identity_inverse_is_itself_and_applies_the_identity():
    """S6: ``I.inverse() is I``, and the computed inverse of ``I``'s matrix is ``I`` (array_equal)."""
    Id = IdentityOperator()
    if Id.inverse() is not Id:
        _fail("I⁻¹ is not I")
    np.testing.assert_array_equal(np.linalg.inv(_matrix(Id)), np.eye(3))


def test_x2_permutation_inverse_against_the_dense_inverse():
    """S20: ``P.inverse()`` against the dense inverse of P's matrix (array_equal: a permutation matrix
    inverts exactly)."""
    perm = np.array([2, 0, 1])
    Pm = PermutationOperator(perm, domain=_space("sp_perm", [1.0, 1.0, 1.0]), codomain=_space("sp_perm", [1.0, 1.0, 1.0]))  # PORT: a permutation declares its ends
    np.testing.assert_array_equal(_matrix(_inv(Pm)), np.linalg.inv(_matrix(Pm)))


@pytest.mark.verifies("combination-inverse")
def test_x3_one_term_and_word_inverses_against_the_dense_inverse():
    r"""S15 and S17: ``(c·A).inverse()`` and ``(A @ B).inverse()`` against the
    dense inverse of the materialised composite, ``64·κ·ε``."""
    V, _ = _FULL_RANK["diag"]()
    r = np.random.default_rng(31)
    A = Mat(r.standard_normal((3, 3)) + 3 * np.eye(3), V, V, invertible=True)
    B = Mat(r.standard_normal((3, 3)) + 3 * np.eye(3), V, V, invertible=True)
    for name, op in (("2.5·A", 2.5 * A), ("A@B", A @ B)):
        X = _matrix(op)
        ref = np.linalg.inv(X)
        np.testing.assert_allclose(_matrix(_inv(op)), ref, rtol=0,
                                   atol=float(_SAFETY * np.linalg.cond(X) * _EPS * np.linalg.norm(ref, 2)), err_msg=name)


def test_x4_sum_and_word_duals_against_the_dense_transpose():
    r"""S14 and S16: ``(2A − B).dual()`` and ``(A @ B).dual()`` apply the dense
    transpose of the composite (64ε)."""
    V, _ = _FULL_RANK["diag"]()
    r = np.random.default_rng(32)
    A, B = Mat(r.standard_normal((3, 3)), V, V), Mat(r.standard_normal((3, 3)), V, V)
    for name, op in (("2A−B", 2.0 * A - B), ("A@B", A @ B)):
        X = _matrix(op)
        np.testing.assert_allclose(_matrix(op.dual()), X.T, rtol=0, atol=float(_EXACT * np.linalg.norm(X, 2)), err_msg=name)


def test_x5_diagonal_inverse_against_the_dense_inverse():
    """A computed-inverse leaf (DiagonalOperator) beside the shortcut ones: ``_inv(_inv(D))``
    applies D, and ``D⁻¹``'s matrix is the dense inverse (64ε)."""
    D = DiagonalOperator(np.array([2.0, 3.0, 5.0]), shape=(3,), spans=(0,))
    np.testing.assert_allclose(_matrix(_inv(D)), np.diag([0.5, 1 / 3, 0.2]), rtol=0, atol=_EXACT)
    np.testing.assert_allclose(_matrix(_inv(_inv(D))), _matrix(D), rtol=0, atol=_EXACT * 5)


# ═══════════════════════════════════════════════════════════════════════
# P — S21–S23: the pencil and the posings dagger through the operators' .H
# ═══════════════════════════════════════════════════════════════════════


@pytest.mark.xfail(strict=True, reason="A5: descent")
def test_p1_the_adjoint_pencil_refuses_a_leaking_member():
    r"""``OperatorPencil(A, F).H`` takes ``A.H``; with ``A`` leaking on a
    degenerate space it refuses (the check is inherited, not re-spelled). RED
    today. The posings ``EigenPosing.H()`` and ``SourcePosing.H(R)`` route to the
    same ``.H`` and refuse with it."""
    from orpheus.numerics.pencil import OperatorPencil
    from orpheus.numerics.posing import K_MAP, EigenPosing, SourcePosing

    V, _ = _DEGENERATE["diag_both"]()
    A = Mat(_leaking(4, V, V), V, V)
    F = Mat(_respecting(5, V, V), V, V)
    pencil = OperatorPencil(A, F)
    with pytest.raises(MissingAdjoint, match=_KERNEL):
        pencil.H
    with pytest.raises(MissingAdjoint, match=_KERNEL):
        EigenPosing(pencil, K_MAP).H()
    with pytest.raises(MissingAdjoint, match=_KERNEL):
        SourcePosing(A, np.ones(3)).H(np.ones(3))


def test_p2_the_adjoint_pencil_of_respecting_members_is_their_adjoints():
    r"""Positive leg: kernel-respecting members dagger, and the adjoint pencil's
    members are the members' ``.H`` (their matrices: 64ε)."""
    from orpheus.numerics.pencil import OperatorPencil

    V, _ = _DEGENERATE["diag_both"]()
    A, F = Mat(_respecting(4, V, V), V, V), Mat(_respecting(5, V, V), V, V)
    PH = OperatorPencil(A, F).H
    np.testing.assert_allclose(_matrix(PH.lhs), _matrix(A.H), rtol=0, atol=float(_EXACT * np.linalg.norm(A.M, 2)))
    np.testing.assert_allclose(_matrix(PH.rhs), _matrix(F.H), rtol=0, atol=float(_EXACT * np.linalg.norm(F.M, 2)))


# ═══════════════════════════════════════════════════════════════════════
# R — S9/S10: the axis pair is exact by algebra on the quotient
# ═══════════════════════════════════════════════════════════════════════


_AXIS_ROWS = [("zero-weight nodal", "angular"), ("zero-weight nodal", "spatial"),
              ("folded(4,4) frame L4", "spatial"), ("cylinder folded(4,8) moment L1", "spatial"),
              ("slab GL8 angular_bulk", "angular")]


@pytest.mark.verifies("spaces-collapse-adjoint-is-pullback")
@pytest.mark.parametrize("name,label", _AXIS_ROWS, ids=[f"{n}|{l}" for n, l in _AXIS_ROWS])
def test_r1_the_axis_pair_satisfies_the_kernel_condition_and_agrees_on_the_quotient(name, label):
    r"""THEOREM (class 5, exact by algebra): under the product metric ``G_k ⊗
    G_rest``, ``R(I − P_V) = mᵀ ⊗ (I − P_rest)`` (``mᵀP_k = mᵀ``), so the kernel
    condition holds identically for the retraction and the pullback. Per row,
    five seeds: (1) ``‖P_W R (I − P_V) x‖ ≤ 64ε‖Rx‖``; (2) the shortcut
    ``R.H`` (the pullback) and the computed sandwich ``_wrap(R)``
    agree after ``P_V`` (64ε); (3) the shortcut ``R.H.H`` and the computed
    ``_wrap(R.H)`` agree after ``P_W``. ACTIVATION: on the degenerate
    rows the full-norm gap of (2) is > 1e-2 (``[M]`` 0.58–0.97,
    ``probes/probe_axis_pair.log``), the census's 0.384/0.725 quantity. First
    red: a pullback that writes into a live slot (arm ``pullback_live_write``)."""
    from orpheus.numerics.axis_marginal import AxisRetractionOperator
    from tests.gates.numerics._axis_marginal_lift_support import registry

    V = registry()[name]
    R = AxisRetractionOperator.of(V, label)
    W = R.codomain
    Pb = R.H
    sandwich, hh = _wrap(R), _wrap(Pb)
    degenerate = V.rank < V.n_coordinates
    full_gap = 0.0
    for seed in range(5):
        rng = np.random.default_rng(seed)
        x, y = rng.standard_normal(V.shape), rng.standard_normal(W.shape)
        Rx, Py = np.asarray(R.apply(x)), np.asarray(Pb.apply(y))
        leak = np.asarray(_project_live(W, R.apply(x - _project_live(V, x))))
        if np.linalg.norm(leak) > _EXACT * np.linalg.norm(Rx):
            _fail(f"[{name}|{label}] R breaks the kernel condition: {np.linalg.norm(leak) / np.linalg.norm(Rx):.2e}")
        d = Py - np.asarray(sandwich.apply(y))
        full_gap = max(full_gap, float(np.linalg.norm(d) / np.linalg.norm(Py)))
        if np.linalg.norm(_project_live(V, d)) > _EXACT * np.linalg.norm(Py):
            _fail(f"[{name}|{label}] R.H and the computed sandwich differ on the quotient")
        e = Rx - np.asarray(hh.apply(x))
        if np.linalg.norm(_project_live(W, e)) > _EXACT * np.linalg.norm(Rx):
            _fail(f"[{name}|{label}] R.H.H and the computed double adjoint differ on the quotient")
    if degenerate and full_gap <= 1e-2:
        _fail(f"[{name}|{label}] activation: a degenerate row shows no full-norm gap ({full_gap:.1e})")


# ═══════════════════════════════════════════════════════════════════════
# K — the ruled verb HilbertMetric.kernel_basis (RED today: not written)
# ═══════════════════════════════════════════════════════════════════════


_KB_SPACES = {
    "diag_one_zero": lambda: _space("kb_d1", [1.0, 0.0, 2.0]),
    "diag_two_zeros": lambda: _space("kb_d2", [0.0, 1.0, 0.0]),
    "dense_rank2": lambda: _dense_singular("kb_x"),
    "full_rank": lambda: _space("kb_f", [1.0, 2.0, 0.5]),
}


@pytest.mark.parametrize("case", list(_KB_SPACES))
def test_k1_the_kernel_basis_spans_the_kernel(case):
    r"""Three laws of ``kernel_basis``: (i) each column is in ``ker G``
    (``‖G k‖ ≤ 64ε‖G‖‖k‖``); (ii) the columns are independent (rank of the
    basis = its column count, singular values > 1e-8 of the largest);
    (iii) the count is ``n − rank``. Also: the factored (axis-built) zero-weight
    space's basis, through the same laws, in ``test_k2``. RED today:
    ``kernel_basis`` does not exist."""
    V = _KB_SPACES[case]()
    K = _kernel_basis(V)
    n = V.n_coordinates
    G = np.column_stack([np.asarray(V.apply_metric(e), dtype=float).ravel() for e in np.eye(n).reshape(n, *V.shape)])
    if K.shape != (n, n - V.rank):
        _fail(f"[{case}] kernel basis shape {K.shape}, expected {(n, n - V.rank)}")
    for j in range(K.shape[1]):
        if np.linalg.norm(G @ K[:, j]) > _EXACT * np.linalg.norm(G, 2) * np.linalg.norm(K[:, j]):
            _fail(f"[{case}] column {j} is not in ker G")
    if K.shape[1]:
        s = np.linalg.svd(K, compute_uv=False)
        if s.min() <= 1e-8 * s.max():
            _fail(f"[{case}] the kernel basis is dependent: singular values {s}")


def test_k2_the_kernel_basis_of_a_factored_metric():
    r"""The axis-built zero-weight space (a ``FactoredMetric`` of two diagonal
    blocks, 12 coordinates of rank 8 — ``probes/probe_axis_pair.log``): the
    same three laws."""
    from tests.gates.numerics._axis_marginal_lift_support import registry

    V = registry()["zero-weight nodal"]
    n = V.n_coordinates
    K = _kernel_basis(V)
    if K.shape != (n, n - V.rank) or K.shape[1] == 0:
        _fail(f"kernel basis shape {K.shape}, expected {(n, n - V.rank)}")
    for j in range(K.shape[1]):
        k = K[:, j].reshape(V.shape)
        if np.linalg.norm(np.asarray(V.apply_metric(k))) > _EXACT * np.linalg.norm(k) * 2.0:
            _fail(f"column {j} is not in ker G")
    s = np.linalg.svd(K, compute_uv=False)
    if s.min() <= 1e-8 * s.max():
        _fail("the kernel basis is dependent")
