r"""U0 rung 5 — every SN entry under the Fredholm verdict.

Spec ``scratch/membership_covector/u0/spec_u0.md`` §1 rung 5 (S1-S7, S9-S15; S8 and S16a/b are in ``tests/gates/sn/operators/test_predicted_loss_kernel.py``). Entries: eigen on ``solve_sn``,
``solve_sn_adjoint`` and the multiplying source's k-solve; source on ``solve_sn_fixed_source``,
``solve_sn_adjoint_fixed_source`` and ``solve_sn_multiplying_source`` (q on at(1)) — the orchestrator's list, 2026-10-31.
"""
from __future__ import annotations

import warnings

import numpy as np
import pytest

from orpheus.data.macro_xs.synthetic import make_mixture
from orpheus.mesh import AxisMesh
from orpheus.numerics.quadrature import Quadrature
from orpheus.sn import (
    solve_sn, solve_sn_adjoint, solve_sn_adjoint_fixed_source, solve_sn_fixed_source, solve_sn_multiplying_source,
)
from orpheus.transport.boundary_conditions import WallCondition
from tests.gates._exterior import conditions_for
from tests.gates.sn._reversal_oracle import reversal_hand
from tests.gates.sn.operators import test_loss_kernel_gauge as T

from tests.gates.transport._singular_loss_fixtures import (
    ABSORBER, FIS_FEEDS, FIS_ISOLATED, FIS_ISOLATED_KINF, FIS_REGULAR, PURE_1G, bordered_member, dense_of, null, slab,
)

from orpheus.numerics.evidence import Measured
from orpheus.numerics.fredholm import Gauge, NoSolution, Solve
from orpheus.transport import absorbing_chain as _ac  # noqa: F401  (the predicate the rows rest on)

_Refusal = NoSolution


def _verdict_of(solution):
    return solution.exit_report.solvability


_FRAGMENT = "no steady solution"
GL8 = Quadrature.gauss_legendre(n_ordinates=8)
pytestmark = [pytest.mark.l1, pytest.mark.rests_on(
    "tests/gates/transport/test_absorbing_chain_predictor.py",
    "tests/gates/numerics/test_fredholm_verdict.py",
    "tests/gates/sn/operators/test_predicted_loss_kernel.py",
)]


def _quiet(f):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return f()


# ── fixed source ─────────────────────────────────────────────────────────────────────────────────────────

@pytest.mark.catches("ERR-123")
@pytest.mark.parametrize("inner", [None, "krylov"])
def test_S1_a_positive_source_on_a_closed_pure_scatterer_is_refused(inner, monkeypatch):
    """[M] today 727.8 (SI) / 1.71e16 after 67.5 s (Krylov), admissibility 'always admitted: A is invertible'. The refusal
    precedes every sweep: a spy on the two private arms counts 0 calls."""
    import orpheus.sn.solver as S
    calls = []
    for arm in ("_solve_fixed_source_si", "_solve_fixed_source_krylov"):
        honest = getattr(S, arm)
        monkeypatch.setattr(S, arm, lambda *a, _h=honest, **k: (calls.append(1), _h(*a, **k))[1])
    with pytest.raises(_Refusal, match=_FRAGMENT):
        solve_sn_fixed_source({0: PURE_1G}, slab(), GL8, np.ones((8, 1, 8)), max_inner=200, inner_solver=inner)
    assert calls == []


def test_S2_a_closed_wall_carrying_inflow_is_refused():
    """The left co-vector's TRACE leg: zero bulk source, white(1.0) + uniform(1.0) inflow; the rhs is trace-only and pairs
    at 0.092 [M]. Today: max phi 20.5, max_inner exhausted, 'always admitted'."""
    wall = WallCondition.white(1.0) + WallCondition.uniform(1.0)
    assert isinstance(wall, WallCondition)
    with pytest.raises(_Refusal, match=_FRAGMENT):
        solve_sn_fixed_source({0: PURE_1G}, slab(None, 0), GL8, np.zeros((8, 1, 8)), max_inner=200,
                              boundary_conditions={0: wall})


@pytest.mark.parametrize("label,kw", [
    ("absorber", dict(materials={0: ABSORBER}, mesh=slab(), source=np.ones((8, 1, 8)), bcs={})),
    ("white0.5_inflow", dict(materials={0: PURE_1G}, mesh=slab(None, 0), source=np.zeros((8, 1, 8)),
                             bcs={0: WallCondition.white(0.5) + WallCondition.uniform(1.0)})),
])
def test_S3_an_admitted_posing_states_its_verdict(label, kw):
    """[M] today 'the pure-transport question is always admitted: A is invertible' on both (20.0 and 3.90)."""
    sol = _quiet(lambda: solve_sn_fixed_source(kw["materials"], kw["mesh"], GL8, kw["source"], boundary_conditions=kw["bcs"]))
    assert isinstance(_verdict_of(sol), Solve) and "absorption" in _verdict_of(sol).because
    assert "always admitted" not in str(sol.exit_report.admissibility)


def _one_d(c=1.0, cells=8, quad=GL8, stretch=1.0):
    axes = (AxisMesh(edges=T._graded(1.0, cells, stretch), role_low=T._R, role_high=T._R),)
    return axes, T._mesh((cells,), [(T._R, T._R)], c=c, ng=1, quad=quad, stretch=stretch)


@pytest.mark.parametrize("inner", [None, "krylov"])
def test_S4_a_balanced_source_is_gauged_to_the_minimum_G_norm_member(inner):
    """REFERENCE: dense bordered-G member on the production rhs. [M] today both arms return a member off it by a CONSTANT
    kernel component 2.39e-3 (a valid solution, not the gauged one). Arm ``trace_only_projector`` (today's
    _exit_gauge_trace scope) reds: the physical kernel is 1 on the bulk AND the trace."""
    from orpheus.sn.solver import _build_fixed_source_rhs
    axes, problem = _one_d()
    system, tmpl = T._loss_system(problem)
    n, nb = tmpl.to_flat().size, tmpl.interior.values.size
    A = dense_of(lambda e: T._apply_loss(system, tmpl, e), n)
    _, R = null(A)
    sv = np.linalg.svd(A, compute_uv=False)
    cond_regular = sv[0] / sv[-2]            # the condition of A on the complement of its one-dimensional kernel
    bal = np.linspace(-1.0, 1.0, 8) + 0.3 * np.sin(np.arange(8))
    bal -= bal.mean()
    src = np.broadcast_to(bal[None, None, :], (8, 1, 8)).copy()
    q = np.asarray(_build_fixed_source_rhs(src, problem).to_flat(), float)
    G = np.asarray(problem.full_field_space.metric_diagonal(), dtype=float)
    x_ref = bordered_member(A, q, R, (G[:, None] * R).T)
    sol = _quiet(lambda: solve_sn_fixed_source({0: T._mixture(1, 1.0)}, axes, GL8, src, max_inner=400, inner_tol=1e-13,
                                               inner_solver=inner, boundary_conditions=conditions_for(axes, T._CONDITIONS)))
    x = np.asarray(sol.angular_flux.to_flat())
    np.testing.assert_allclose(x, x_ref, rtol=0, atol=10 * 1e-13 * cond_regular * np.abs(x_ref).max())


# ── the union kernel on the d = 2 DD box ─────────────────────────────────────────────────────────────────

def _box(c, quad=None, ng=1, stretch=1.0):
    axes = tuple(AxisMesh(edges=T._graded(e, n, stretch), role_low=T._R, role_high=T._R) for e, n in ((1.0, 3), (2.0, 4)))
    return axes, quad or Quadrature.level_symmetric(sn_order=2)


def test_S5_the_DD_kernel_with_an_ordinary_source_is_gauged_as_today():
    """[M] c = 0.9: nullity 2, left vectors trace-only (mass 1.000), uniform source pairs 2.4e-15 -> Gauge, dim 2."""
    axes, quad = _box(0.9)
    n_ord = int(np.asarray(quad.weights).size)
    sol = _quiet(lambda: solve_sn_fixed_source({0: T._mixture(1, 0.9)}, axes, quad, np.ones((n_ord, 1, 3, 4)),
                                               boundary_conditions=conditions_for(axes, T._CONDITIONS)))
    assert isinstance(_verdict_of(sol), Gauge) and sol.outcome.gauge.dimension == 2


def test_S6_the_union_kernel_refuses_a_uniform_source():
    """[M] c = 1: nullity 3 = 2 + 1; uniform source pairs 0.522. Today max phi 2.90e3, max_inner exhausted, trace gauged."""
    axes, quad = _box(1.0)
    n_ord = int(np.asarray(quad.weights).size)
    with pytest.raises(_Refusal, match=_FRAGMENT):
        solve_sn_fixed_source({0: T._mixture(1, 1.0)}, axes, quad, np.ones((n_ord, 1, 3, 4)),
                              boundary_conditions=conditions_for(axes, T._CONDITIONS))


def test_S7_the_union_kernel_gauges_a_source_balanced_against_its_bulk_covector():
    """[M] L[:nb] has singular values (0.522, 1.9e-14, 1.5e-15): ONE bulk direction (the physical co-vector); a random
    bulk source with that direction removed pairs 1.2e-15 -> Gauge on DD (+) physical (G-orthogonal on the trace)."""
    axes, quad = _box(1.0)
    problem = T._mesh((3, 4), [(T._R, T._R)] * 2, c=1.0, ng=1, quad=quad)
    system, tmpl = T._loss_system(problem)
    n, nb = tmpl.to_flat().size, tmpl.interior.values.size
    L, _ = null(dense_of(lambda e: T._apply_loss(system, tmpl, e), n))
    u = np.linalg.svd(L[:nb], full_matrices=False)[0][:, 0]
    qb = np.random.default_rng(1).random(nb)
    qb -= u * (u @ qb)
    n_ord = int(np.asarray(quad.weights).size)
    sol = _quiet(lambda: solve_sn_fixed_source({0: T._mixture(1, 1.0)}, axes, quad, qb.reshape(n_ord, 1, 3, 4),
                                               boundary_conditions=conditions_for(axes, T._CONDITIONS)))
    assert isinstance(_verdict_of(sol), Gauge) and sol.outcome.gauge.dimension == 3


# ── eigen entries (q = the fission emission) ─────────────────────────────────────────────────────────────

@pytest.mark.catches("ERR-123")
@pytest.mark.verifies("fredholm-eigen-whole-pencil")
def test_S9_solve_sn_refuses_emission_into_the_class():
    """[M] today k = 1.25, max_inner exhausted, 'an eigen question has no admissibility to check'."""
    with pytest.raises(_Refusal, match=_FRAGMENT):
        solve_sn({0: FIS_FEEDS}, slab(), GL8, max_outer=60, max_inner=200)


@pytest.mark.verifies("fredholm-eigen-whole-pencil")
def test_S10_solve_sn_gauges_an_isolated_class():
    """[M] today k = 1.25 (the gauged value), no verdict recorded."""
    sol = _quiet(lambda: solve_sn({0: FIS_ISOLATED}, slab(), GL8))
    assert sol.outcome.lam == pytest.approx(FIS_ISOLATED_KINF, rel=1e-6)
    assert isinstance(_verdict_of(sol), Gauge)


#: An absorption-free class that CARRIES fission: the (n,2n) gain offsets the fission and the scatter loss exactly
#: (dyadic: removal 0.5 - 0.375 - 2 x 0.0625 = 0.0 in floats). Both eigen posings are refused on it.
FISSILE_N2N_BALANCED = make_mixture(sig_t=np.array([0.5]), sig_c=np.array([0.0]), sig_f=np.array([0.0625]),
                                    nu=np.array([2.5]), chi=np.array([1.0]), sig_s=np.array([[0.375]]),
                                    sig_2=np.array([[0.0625]]))


@pytest.mark.verifies("fredholm-eigen-whole-pencil")
def test_S11_solve_sn_adjoint_refuses_fission_carried_by_the_class():
    """The daggered posing's annihilators are flat(r), r in ker A, and the range of F^H is the production nu Sf:
    refused iff an absorption-free class carries fission. [M] FISSILE_N2N_BALANCED: NoSolution on both entries."""
    with pytest.raises(_Refusal, match=_FRAGMENT):
        solve_sn_adjoint({0: FISSILE_N2N_BALANCED}, slab(), GL8, max_outer=60, max_inner=200)


@pytest.mark.verifies("fredholm-eigen-whole-pencil")
def test_S11b_the_adjoint_refuses_exactly_where_the_forward_does():
    """The eigen verdict is the PENCIL's (the user's ruling, 2026-10-31: the posing derives it): the kernel must be the
    whole pencil's, F r = 0 on the modes AND F^T w = 0 on the annihilators, a condition symmetric under ``.H``. So
    FIS_FEEDS (fission emits into the absorption-free class {2}) is refused by BOTH eigen entries.

    [REFUTED 2026-10-31] the earlier row "the adjoint GAUGES a class that only receives fission neutrons": the
    daggered annihilators flat(r) pair to zero with the range of F^H whenever F r = 0, so that reading could never
    refuse, and gauging was not residual-neutral for A^H psi = mu F^H psi. [M] qa (scratch/membership_covector/u0/
    review/qa.md, F1): the adjoint then returned lambda = 0.9999999999999987 at every max_outer with a Rayleigh gap of
    0.769, against 0.0 with the gauge removed. Arm ``adjoint_reads_its_own_range`` (the daggered verdict paired with
    F^H only) reddens this row."""
    for entry in (solve_sn, solve_sn_adjoint):
        with pytest.raises(_Refusal, match=_FRAGMENT):
            entry({0: FIS_FEEDS}, slab(), GL8, max_outer=60, max_inner=200)


def test_S12_the_multiplying_source_k_solve_refuses_before_the_subcriticality_check():
    """DISCRIMINATION. [M] today SupercriticalSourceProblem after 288.9 s (the k-solve runs to its budget). Post-carve
    the eigen verdict fires first, so the row is fast."""
    with pytest.raises(_Refusal, match=_FRAGMENT) as info:
        solve_sn_multiplying_source({0: FIS_FEEDS}, slab(), GL8, np.ones((8, 2, 8)), max_inner=200)
    assert "SUBCRITICAL" not in str(info.value)


def test_S13_the_multiplying_source_is_solved_when_subcritical():
    """[M] today Asserted(k = 0.625) and max phi 233.2; kept beside the Solve verdict."""
    sol = _quiet(lambda: solve_sn_multiplying_source({0: FIS_REGULAR}, slab(), GL8, np.ones((8, 2, 8)), max_inner=200))
    assert isinstance(_verdict_of(sol), Solve)
    assert type(sol.exit_report.admissibility).__name__ == "Asserted"   # the subcriticality predicate, unchanged


# ── the adjoint fixed source: the LEFT projector ─────────────────────────────────────────────────────────

def test_S14_the_adjoint_fixed_source_refuses_a_positive_detector():
    """[M] today 727.8 silent, 'the pure-transport adjoint question has no admissibility to check'."""
    with pytest.raises(_Refusal, match=_FRAGMENT):
        solve_sn_adjoint_fixed_source({0: PURE_1G}, slab(), GL8, np.ones((1, 8)), max_inner=200)


@pytest.mark.parametrize("cells,quad,stretch", [(8, GL8, 1.0), (3, Quadrature.gauss_legendre(n_ordinates=4), 2.0)],
                         ids=["GL8_uniform", "GL4_graded"])
def test_S15_the_adjoint_member_is_annihilated_by_the_left_covectors(cells, quad, stretch):
    """THEOREM on the returned member x of A^H x = q (A^H = G^-1 A^T G): (i) the residual is at the solver's tolerance;
    (ii) w(x) = 0 canonically for every left co-vector w of A, i.e. x is G-orthogonal to ker A^H = sharp(w): the
    minimum-G-norm member of the ADJOINT coset. [M] cos(sharp(w), r) = 0.80 / 0.60, so the forward projector (today's
    sn/solver.py:2920 wiring; arm ``forward_projector``) gives w(x) = 7.7e-2 / 5.5e-2."""
    axes, problem = _one_d(cells=cells, quad=quad, stretch=stretch)
    system, tmpl = T._loss_system(problem)
    n = tmpl.to_flat().size
    A = dense_of(lambda e: T._apply_loss(system, tmpl, e), n)
    L, R = null(A)
    G = problem.full_field_space.metric_diagonal()
    V = np.diff(np.asarray(axes[0].edges))
    bal = np.random.default_rng(3).random(cells)
    bal -= (V @ bal) / V.sum()              # flat(r)(q) = 0: r is the constant, so the detector integrates to zero
    sv = np.linalg.svd(A, compute_uv=False)
    cond_regular = sv[0] / sv[-2]
    sol = _quiet(lambda: solve_sn_adjoint_fixed_source({0: T._mixture(1, 1.0)}, axes, quad, bal[None, :], inner_tol=1e-13,
                                                       max_inner=2000, boundary_conditions=conditions_for(axes, T._CONDITIONS)))
    x = np.asarray(sol.angular_flux.to_flat())
    w = L[:, 0]
    assert abs(w @ x) <= 10 * 1e-13 * cond_regular * np.linalg.norm(w) * np.linalg.norm(x)


# ── the 2-D adjoint entries (#616: the multi-D transposed sweep made them runnable) ─────────────────────
# N10c (R9): the SN trace form carries the face area, ``G_trace = |Omega.n_f| w_n A_f``. The rows below were S15b; they are S15d to S15g. The trace
# coordinate of the G-adjoint member is -sigma times the adjoint face flux, which lies outside the positive cone on the outgoing slots BY CONSTRUCTION
# (the balance covector's trace half is -sigma |c| w A_f and G_trace = |c| w A_f, so G^-1 W = -sigma); it is neither a defect of the operator
# (S15d: reciprocity holds) nor N10c's. The cone predicate on adjoint traces and the #636 proof step are one open issue.

_INNER_TOL = 1e-13
_LS2 = Quadrature.level_symmetric(sn_order=2)


def _mirror_box_problem(c, *, stretch=1.0, quad=None, cells=(3, 4)):
    r"""The reflective LS2 ``(cells)`` mirror box of the S15 rows as an ``SNProblem`` (one group, the ``c`` of the row)."""
    return T._mesh(cells, [(T._R, T._R)] * len(cells), c=c, ng=1, quad=quad or _LS2, stretch=stretch)


def _box_axes(cells, stretch):
    return tuple(AxisMesh(edges=T._graded(e, n, stretch), role_low=T._R, role_high=T._R) for e, n in zip((1.0, 2.0), cells))


def _dense_system(problem):
    r"""``(A, L, R, G, cond)``: the dense loss of the problem, its left and right null bases, production's full-field metric and ``σ_0 / σ_gap`` (the conditioning of the regular part)."""
    system, tmpl = T._loss_system(problem)
    n = tmpl.to_flat().size
    A = dense_of(lambda e: T._apply_loss(system, tmpl, e), n)
    L, R = null(A)
    g = np.asarray(problem.full_field_space.metric_diagonal(), float).ravel()
    sv = np.linalg.svd(A, compute_uv=False)
    return A, L, R, g, sv[0] / sv[-L.shape[1] - 1]


def _sharp(L, g):
    r"""``G^-1 L`` on the slots where the metric is positive (``ker A^H = sharp(ker A^T)``)."""
    out = np.zeros_like(L)
    positive = g > 0.0
    out[positive] = L[positive] / g[positive, None]
    return out


def _g_projection(x, basis, g):
    r"""``|| G-orthogonal projection of x onto span(basis) ||_G / || x ||_G``."""
    root = np.sqrt(g)
    q, _ = np.linalg.qr(root[:, None] * basis)
    return float(np.linalg.norm(q.T @ (root * x)) / np.linalg.norm(root * x))


def _adjoint_with_pre_gauge_iterate(c, cells, stretch, detector, monkeypatch, *, quad=None, tol=_INNER_TOL):
    r"""``(solution, x_pre)``: the adjoint fixed-source solve of the row and the iterate the exit gauge was handed (the state BEFORE the projection)."""
    from orpheus.sn import solver as solver_module

    quad = quad or _LS2
    seen: dict[str, np.ndarray] = {}
    original = solver_module._exit_gauge

    def spy(psi, *, kernel):
        if kernel is not None and kernel.dimension:
            seen["pre"] = np.asarray(psi.to_flat(), float).copy()
        return original(psi, kernel=kernel)

    monkeypatch.setattr(solver_module, "_exit_gauge", spy)
    axes = _box_axes(cells, stretch)
    sol = _quiet(lambda: solve_sn_adjoint_fixed_source({0: T._mixture(1, c)}, axes, quad, detector, inner_tol=tol, max_inner=4000,
                                                       boundary_conditions=conditions_for(axes, T._CONDITIONS)))
    return sol, seen["pre"]


#: S15d rows: (id, stretch, seed, source kind, quadrature): forward fixed source with the isotropic source ``s`` against the adjoint with the detector ``s``.
_S15D = [("dd_uniform_pos5", 1.0, 5, "pos", None), ("dd_uniform_rand1", 1.0, 1, "rand", None), ("dd_graded_pos5", 1.5, 5, "pos", None),
         ("dd_graded_rand1", 1.5, 1, "rand", None), ("dd_graded2_pos5", 2.0, 5, "pos", None),
         ("dd_graded_LS4", 1.5, 5, "pos", Quadrature.level_symmetric(sn_order=4))]


@pytest.mark.catches("ERR-130")
@pytest.mark.parametrize("label,stretch,seed,kind,quad", _S15D, ids=[r[0] for r in _S15D])
@pytest.mark.verifies("spaces-trace-area-green")
def test_S15d_the_gauged_members_reverse_each_other(label, stretch, seed, kind, quad):
    r"""Direction-reversal reciprocity of the two entries: ``x_adj = S P x_fw`` on the d = 2 mirror box at ``c = 0.9``, bulk AND trace, ``P`` the ordinate reversal
    :math:`\Omega_n \mapsto -\Omega_n` (the same cell or face cell; a permutation built by hand from the quadrature's direction vectors), ``S = 1`` on the bulk and
    ``-sigma`` on the trace (``sigma = sign(Omega_n . n_f)`` of the adjoint slot, the outward normal read from the face key). ``x_fw`` is the forward member gauged in the same
    form, ``x_adj`` the adjoint member as returned; one group, isotropic scattering, source = detector. Tolerance ``1e-12`` of ``max|x_fw|`` (the stack reads at most 1.7e-13 on 6 of 6 rows: a
    bound of order ``kappa(A) eps``, as the leakage-free rows).

    The law is a statement about the two returned members and nothing about the form: with the counting form the adjoint trace coordinates carry one extra factor ``A_f`` and the law fails by
    0.66 to 0.86 as returned (counting-form arm of the battery: 6 of 6 red), and with the form ``A_f**2`` by 2.0 to 6.4. It is evidence that the gauged member the form picks is the reciprocal one,
    together with the two witnesses that need no solve (``test_trace_area.py``: the conservation covector, the operator-level reversal identity); it does not compare either member
    with the continuous face flux. The trace coordinate of the G-adjoint member is ``-sigma`` times the adjoint face flux: it lies outside the positive cone on the outgoing slots by
    construction (the ``S`` here), which is neither N10c's defect nor an operator defect.
    """
    quad = quad or _LS2
    cells, c = (3, 4), 0.9
    axes = _box_axes(cells, stretch)
    n_ord = int(np.asarray(quad.weights).size)
    s = np.random.default_rng(seed).random(cells) + (0.5 if kind == "pos" else 0.0)
    bcs = conditions_for(axes, T._CONDITIONS)
    forward = _quiet(lambda: solve_sn_fixed_source({0: T._mixture(1, c)}, axes, quad, np.broadcast_to(s, (n_ord, 1) + cells).copy(), inner_tol=_INNER_TOL, max_inner=4000, boundary_conditions=bcs))
    adjoint = _quiet(lambda: solve_sn_adjoint_fixed_source({0: T._mixture(1, c)}, axes, quad, s[None], inner_tol=_INNER_TOL, max_inner=4000, boundary_conditions=bcs))
    x_fw = np.asarray(forward.outcome.state.to_flat(), float).ravel()
    x_adj = np.asarray(adjoint.outcome.state.to_flat(), float).ravel()
    hand = reversal_hand(_mirror_box_problem(c, stretch=stretch, quad=quad))
    predicted = x_fw[hand.perm].copy()
    predicted[hand.n_bulk:] *= -hand.sigma
    scale = float(np.max(np.abs(x_fw)))
    bulk = float(np.max(np.abs(x_adj[:hand.n_bulk] - predicted[:hand.n_bulk]))) / scale
    trace = float(np.max(np.abs(x_adj[hand.n_bulk:] - predicted[hand.n_bulk:]))) / scale
    assert bulk <= 1e-12 and trace <= 1e-12, (bulk, trace)


#: S15e rows, moved to the two first candidates the stack measured (the form leaves the DD half of the pre-gauge iterate nothing to remove, so the activation is the
#: CONSTANT-mode half's): (id, cells, stretch, detector kind, seed). ``c = 1``, LS2, one group.
_S15E = [("union_4x5_graded_rand3", (4, 5), 1.5, "rand", 3), ("union_3x4_uniform_corner", (3, 4), 1.0, "corner", 3)]


def _detector(kind, cells, stretch, seed):
    volumes = np.multiply.outer(*[np.diff(e) for e in (T._graded(1.0, cells[0], stretch), T._graded(2.0, cells[1], stretch))])
    if kind == "rand":
        detector = np.random.default_rng(seed).random(cells)
    else:
        detector = np.zeros(cells)
        detector[(0,) * len(cells)] = 1.0
    return detector - (volumes * detector).sum() / volumes.sum()


@pytest.mark.parametrize("label,cells,stretch,kind,seed", _S15E, ids=[r[0] for r in _S15E])
def test_S15e_the_2d_adjoint_member_is_annihilated_by_the_left_covectors(label, cells, stretch, kind, seed, monkeypatch):
    r"""S15's THEOREM on the d = 2 mirror box (LS2, ``c = 1``, the union kernel): the returned x of :math:`A^{\mathsf H}x = q`, with a bulk detector whose volume integral is removed. Asserts
    (i) the residual: :math:`\lVert A^{\mathsf H}x - q\rVert/\lVert q\rVert \le 10\,\tau_{\rm inner}` through the posing's own verb AND through the dense :math:`G^{-1}A^{\mathsf T}G`;
    (ii) activation: the gauge MOVED the iterate, its own displacement at least 1e-3, with the part of that displacement along the diamond-difference kernel (the c = 0.9 left kernel of the same mesh,
    ``sharp(L_DD)``) within the bound of (iii) beside the total: on this form the iterate carries no DD component (about 4e-15), so the activation is the CONSTANT-mode half's (1.0e-2 and 4.4e-3);
    (iii) :math:`w(x) = 0` for every left co-vector w of A (the minimum-G-norm member of the adjoint coset), within ``10 tau cond``.

    The two rows replace the earlier pair (``(3,4)`` uniform and graded, random detector): their activation was the counting form's (the graded one carried a DD part of 2.3e-2 of the 5.0e-2). Arms
    (battery, in process, ``python -O``): ``gauge_off`` reds both rows at (ii) (the exit report is ``NotApplicable``; (iii) is not reached, so its tooth under this arm is unobserved); ``forward_projector`` (the posing's kernel
    replaced by its adjoint) reds both rows at (i) (the residual reads 1.3e-1 and 6.4e-2 against ``10 tau``; (iii) is not reached); ``reflect`` (the gauge returns ``x_g + (x_g - x)``, the iterate moved to the other side of the
    projection) passes (i) and (ii), because the removed component lies in the kernel and the displacement is doubled, and reds (iii) alone within this row: ``|w x|`` reads 1.0e-2 and 1.5e-2 against bounds of 2.5e-9 and 1.8e-9 (the line aimed at is the ``|w @ x|`` assertion; the arm is built through the flat chart and is a
    type-correct mutation, its log read for the assertion and not for a crash). Clause (iii) has a tooth that (i) and (ii) do not share, and it is ``reflect``. The three gauge arms also red S15d, the reversal identity, on 6 of 6 rows
    at its trace sum (0.06 to 0.11 against 1e-12): that row does not tell them apart.
    """
    axes = _box_axes(cells, stretch)
    problem = T._mesh(cells, [(T._R, T._R)] * 2, c=1.0, ng=1, quad=_LS2, stretch=stretch)
    A, L, _, g, cond_regular = _dense_system(problem)
    _, LDD, _, _, _ = _dense_system(T._mesh(cells, [(T._R, T._R)] * 2, c=0.9, ng=1, quad=_LS2, stretch=stretch))
    detector = _detector(kind, cells, stretch, seed)
    sol, x_pre = _adjoint_with_pre_gauge_iterate(1.0, cells, stretch, detector[None], monkeypatch)
    assert isinstance(_verdict_of(sol), Gauge) and sol.outcome.gauge.dimension == L.shape[1]
    posing, state = sol.outcome.posing, sol.outcome.state
    q = np.asarray(posing.source.to_flat(), float).ravel()
    x = np.asarray(state.to_flat(), float).ravel()
    own = np.linalg.norm(np.asarray(posing.residual(state).to_flat(), float)) / np.linalg.norm(q)
    pos = g > 0.0
    AH = np.zeros_like(A)
    AH[pos] = (A.T * g[None, :])[pos] / g[pos, None]
    dense = np.linalg.norm(AH @ x - q) / np.linalg.norm(q)
    assert own <= 10 * _INNER_TOL and dense <= 10 * _INNER_TOL, (own, dense)
    moved = sol.exit_report.gauge
    assert isinstance(moved, Measured) and moved.value >= 1e-3, moved
    bound = 10 * _INNER_TOL * cond_regular
    dd_part = _g_projection(x_pre, _sharp(LDD, g), g)
    assert dd_part <= bound, (dd_part, bound, moved.value)
    for w in L.T:
        assert abs(w @ x) <= bound * np.linalg.norm(w) * np.linalg.norm(x)


@pytest.mark.parametrize("stretch", [1.5, 2.0], ids=["graded1.5", "graded2.0"])
def test_S15f_the_pre_gauge_iterate_has_no_component_on_the_dense_left_kernel_sharp(stretch, monkeypatch):
    r"""A FORM witness, not a gauge witness (the arm ``gauge_off`` cannot redden it): on the graded ``(3,4)`` LS2 box at ``c = 0.9`` with a bulk detector (the DD kernel alone), the pre-gauge iterate of the adjoint
    solve has G-displacement ``disp_onto_sharp_L`` onto the sharp of the dense LEFT kernel, ``G^-1 L`` with ``L`` from the dense loss and ``G`` production's full-field metric of the tree under test, within
    (iii)'s bound ``10 tau cond``. It is S15d's companion in one fixed form: the pre-gauge iterate ``y = G x`` is form-free, so under the counting form the adjoint member carries a component ``A_f``
    times the face flux along the sawtooth and the displacement reads 2.19e-2 (graded) and 8.85e-2 (graded2) against 1e-15 here. The exit report's own displacement is BLIND to the counting form (the gauge and
    its covector are mutated together: it reads 4.5e-16 under it), which is why this row reads the iterate against the independent dense kernel instead. The same displacement is read a second time with the HAND metric
    (``g_bulk_measure`` then ``(|c| w) * g_face_area`` per face, built from no production space) in place of production's ``G``: it is green unmutated (9.4e-15 and 4.9e-15 at stretch 1.5 and 2.0, the bound 1.3e-9 and 2.3e-9)
    and red under the counting form (1.6e-2 and 5.3e-2) and under ``A_f**2`` (2.0e-2 and 5.3e-2), so the row does not depend on production's metric to say which form is right.
    """
    cells = (3, 4)
    problem = T._mesh(cells, [(T._R, T._R)] * 2, c=0.9, ng=1, quad=_LS2, stretch=stretch)
    _, L, _, g, cond_regular = _dense_system(problem)
    volumes = np.multiply.outer(*[np.diff(e) for e in (T._graded(1.0, 3, stretch), T._graded(2.0, 4, stretch))])
    detector = np.random.default_rng(3).random(cells)
    detector -= (volumes * detector).sum() / volumes.sum()
    _, x_pre = _adjoint_with_pre_gauge_iterate(0.9, cells, stretch, detector[None], monkeypatch)
    displacement = _g_projection(x_pre, _sharp(L, g), g)
    assert displacement <= 10 * _INNER_TOL * cond_regular, (displacement, 10 * _INNER_TOL * cond_regular)
    from tests.gates.cross_method.w1.test_composite_record_hand_oracle import _hand

    g_hand = _hand(problem, with_area=True)
    hand = _g_projection(x_pre, _sharp(L, g_hand), g_hand)
    assert hand <= 10 * _INNER_TOL * cond_regular, (hand, 10 * _INNER_TOL * cond_regular)


#: S15g rows: (id, stretch, quadrature): the planted DD witness, no solve beyond the converged member.
_S15G = [("graded1.5_LS2", 1.5, _LS2), ("uniform_LS2", 1.0, _LS2), ("graded1.5_LS4", 1.5, Quadrature.level_symmetric(sn_order=4))]


@pytest.mark.parametrize("label,stretch,quad", _S15G, ids=[r[0] for r in _S15G])
def test_S15g_the_adjoint_projector_removes_a_planted_DD_component(label, stretch, quad):
    r"""The planted witness of the DD half of the ADJOINT projector, no solve path to blind it: add a 5 % G-norm multiple of one column of the dense ``G^-1 L_DD`` to the converged adjoint
    member ``x`` of the ``(3,4)`` box at ``c = 0.9``, and hand it to production's adjoint projector (``posing.kernel.projector``). BUILT IN PRODUCTION'S ``G`` and says so: with a hand ``G`` the plant is blind to the form
    (the return stays at most 7.3e-16 under the counting form too). Asserts the displacement equals the plant (``rel 1e-6``), the member is returned within the (1a) bound
    ``eps (s0/s_gap) sqrt(kappa_G) scale + 2 eps scale`` (the readings are 8.7e-16 and below; the SVD's rank cut of production's kernel basis is not in the bound, ``[R]``), and (iii) comes back within
    ``10 tau cond`` while the plant itself reads at least a thousand times above it. Arms: ``forward_projector`` (the pencil's kernel in place of the posing's) leaves the plant: displacement 3.2e-17, the
    member off by 2.3e-2 to 9.4e-2; the counting form returns 6.1e-3 to 2.1e-2 and leaves (iii) at 1.6e6 to 1.2e7 of its bound; ``A_f**2`` 9.0e-3 to 2.6e-2.
    """
    c, cells = 0.9, (3, 4)
    problem = T._mesh(cells, [(T._R, T._R)] * 2, c=c, ng=1, quad=quad, stretch=stretch)
    A, L, _, g, cond_regular = _dense_system(problem)
    axes = _box_axes(cells, stretch)
    volumes = np.multiply.outer(*[np.diff(np.asarray(a.edges)) for a in axes])
    detector = np.random.default_rng(3).random(cells)
    detector -= (volumes * detector).sum() / volumes.sum()
    sol = _quiet(lambda: solve_sn_adjoint_fixed_source({0: T._mixture(1, c)}, axes, quad, detector[None], inner_tol=_INNER_TOL, max_inner=4000,
                                                       boundary_conditions=conditions_for(axes, T._CONDITIONS)))
    x = np.asarray(sol.outcome.state.to_flat(), float).ravel()
    column = _sharp(L[:, :1], g)[:, 0]
    alpha = 0.05 * np.sqrt(np.sum(g * x * x)) / np.sqrt(np.sum(g * column * column))
    planted = x + alpha * column
    planted_relative = float(np.sqrt(np.sum(g * (alpha * column) ** 2)) / np.sqrt(np.sum(g * planted * planted)))
    projector = sol.outcome.posing.kernel.projector
    returned = np.asarray(projector.gauge(planted), float)
    assert projector.displacement(planted) == pytest.approx(planted_relative, rel=1e-6)
    sv = np.linalg.svd(A, compute_uv=False)
    eps = np.finfo(float).eps
    scale = float(np.max(np.abs(planted)))
    bound = eps * (sv[0] / sv[-L.shape[1] - 1]) * np.sqrt(g.max() / g[g > 0].min()) * scale + 2 * eps * scale
    assert float(np.max(np.abs(returned - x))) <= bound, (float(np.max(np.abs(returned - x))), bound)
    iii = 10 * _INNER_TOL * cond_regular

    def worst(vector):
        return max(abs(w @ vector) / (np.linalg.norm(w) * np.linalg.norm(vector)) for w in L.T)

    assert worst(returned) <= iii and worst(planted) >= 1e3 * iii, (worst(returned), worst(planted), iii)


def test_S15c_the_2d_adjoint_eigenvalue_is_the_forward_one():
    r"""k^dagger = k on the d = 2 fissile mirror box through the daggered pencil and the multi-D transposed sweep (#616),
    and both entries carry the same Gauge verdict. [M] 1.44 vs 1.4399999998.

    BLIND TO THE GAUGE, by measurement: no 2-D adjoint EIGEN posing measured gives the gauge anything to do. The adjoint
    entry's gauge displacement is at most 1.0e-14 on 3 of 3 candidates (this LS2 box, the same box graded 1.5, an LS4
    ng = 2 box), and with the gauge removed (arm ``gauge_off``) the left pairing reads at most 5.5e-15 (`[M]` 2026-10-31,
    ``scratch/membership_covector/u3b/ta/p10_adjoint_gauge.py``): the power iteration's iterate carries no kernel
    component. The adjoint gauge's witnesses are S15e, S15f and S15g."""
    axes, quad = _box(0.5)
    fissile = {0: T._mixture(1, 0.5, fissile=True)}
    bcs = conditions_for(axes, T._CONDITIONS)
    forward = _quiet(lambda: solve_sn(fissile, axes, quad, boundary_conditions=bcs))
    adjoint = _quiet(lambda: solve_sn_adjoint(fissile, axes, quad, boundary_conditions=bcs))
    assert abs(forward.outcome.keff - adjoint.outcome.keff) <= 1e-8
    assert type(_verdict_of(forward)) is type(_verdict_of(adjoint)) is Gauge
