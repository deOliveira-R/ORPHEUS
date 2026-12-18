r"""C5.5 (#225) — d=3 end-to-end value gates through the production entries.

The 3-axis SNProblem runs on the d-generic ``FullFieldWavefront`` oracle
spine from day one. These gates are the acceptance criteria for the
admission, each driven through the production ``solve_sn`` /
``solve_sn_fixed_source`` entry (C5-G17 — the axes tuple IS the 3-D
entry surface):

* **k_inf 3-D ≡ 2-D ≡ 1-D** (the headline, L0 eigenvalue → closed
  form): k_inf = λ_max(A⁻¹F) with A = diag(Σ_t) − Σ_s₀ᵀ is
  flux-shape-independent — the same value at every dimension on a
  homogeneous reflective box, computed by a reference that never
  touches the streaming operator (structurally independent). ≥2 groups
  ONLY (1G is degenerate — k = νΣ_f/Σ_a regardless of flux shape).
* **Infinite-medium flux shape** (L1 → closed form): pure absorber
  per-ordinate ψ_{n,g} = Q_g/(W·Σ_{t,g}) — DD is flat-flux exact and
  c=0 converges immediately, so the bound is solver-tolerance-tight;
  PLUS the scattering companion φ = (diag(Σ_t) − Σ_s₀ᵀ)⁻¹Q (group
  coupling active — a Mode-6 convention-drift catcher the pure
  absorber is blind to; convergence-limited tolerance).
* **Mode-9 G-S ≡ Jacobi FP-invariance** (vv-principles Mode 9): the
  boundary-G-S splitting must converge to the Jacobi fixed point on a
  config that BREAKS the degenerate coincidences — vacuum/reflective
  MIXED faces, nx≠ny≠nz, heterogeneous 2G, DIAGONAL cubature
  (level-symmetric: shared faces across octants — the ERR-056
  discipline). An all-reflective isotropic box would pass with a wrong
  splitting.

Mode-2 asymmetry is everywhere: distinct per-axis cell counts AND
extents, per-group distinct sources, axis-asymmetric BCs — a mu_y↔mu_z
swap or a transposed mat_map is a detectable difference, not a
symmetric coincidence.

Assertions are ``np.testing`` only (Mode-8: bare asserts are inert
under the canonical ``python -O`` invocation).
"""

from __future__ import annotations

import numpy as np
import pytest

from orpheus.derivations import get
from orpheus.data.macro_xs.synthetic import get_mixture, make_mixture
from orpheus.geometry import StructuredGeometry
from orpheus.mesh import CellsByCount, Mesh2D, Mesher
from orpheus.numerics.quadrature import Quadrature
from orpheus.mesh import AxisMesh
from orpheus.sn.solver import (
    _as_problem,
    _angular_representation,
    solve_sn,
    solve_sn_fixed_source,
)
from orpheus.sn.problem import SNProblem
from orpheus.geometry.deck import MirrorDeck
from orpheus.transport.boundary_conditions import WallCondition
from tests.gates._exterior import conditions_for
from orpheus.geometry.face import Face

#: Exterior conditions of the tags this file's meshes carry (wave 2: a face's role is a deck or an int tag; the condition a tag
#: stands for is declared at the solve, keyword ``boundary_conditions``).
_CONDITIONS = {0: WallCondition.vacuum()}



def _d3_axes(extents=(1.0, 2.0, 3.0), cells=(3, 4, 5), bcs=None):
    """Distinct counts AND extents per axis (Mode-2 asymmetry); all-reflective
    unless ``bcs`` declares the per-axis ``(low, high)`` laws."""
    bcs = bcs or [(MirrorDeck(), MirrorDeck())] * 3
    return tuple(
        AxisMesh(
            edges=np.linspace(0.0, ext, n + 1), role_low=lo, role_high=hi,
        )
        for ext, n, (lo, hi) in zip(extents, cells, bcs)
    )


# ─── (b)(iii) THE HEADLINE — k_inf 3-D ≡ 2-D ≡ 1-D ───────────────────────


@pytest.mark.l1
@pytest.mark.verifies("matrix-eigenvalue", "multigroup")
@pytest.mark.parametrize("ng_key", ["2g", "4g"])
def test_kinf_3d_equals_2d_equals_1d_homogeneous_reflective(ng_key) -> None:
    """k_inf on a homogeneous all-reflective box at d=1, 2, 3.

    Closed-form reference: ``case.k_inf`` (matrix eigenvalue, never
    touches the sweep). All-reflective, declared on every surface of
    each dimension's mesh. Cell counts are
    deliberately small AND asymmetric (k_inf is mesh-independent, so
    the asymmetry is free Mode-2 insurance).
    """
    case = get(f"sn_slab_{ng_key[0]}eg_1rg")
    mix = next(iter(case.materials.values()))
    materials = {0: mix}
    quad3 = Quadrature.level_symmetric(sn_order=4)

    sol3 = solve_sn(
        materials,
        (_carrier1 := _d3_axes(extents=(0.5, 0.75, 0.5), cells=(2, 3, 2))),
        quad3, keff_tol=1e-10, inner_tol=1e-11, boundary_conditions=conditions_for(_carrier1, _CONDITIONS),
    )
    sol2 = solve_sn(
        materials,
        (_carrier2 := Mesh2D(
            edges_x=np.linspace(0.0, 0.5, 3),
            edges_y=np.linspace(0.0, 0.75, 4),
            mat_map=np.zeros((2, 3), dtype=int),
            face_roles={face: MirrorDeck() for face in (Face(0, -1), Face(0, +1), Face(1, -1), Face(1, +1))},
        )),
        quad3, keff_tol=1e-10, inner_tol=1e-11, boundary_conditions=conditions_for(_carrier2, _CONDITIONS),
    )
    sol1 = solve_sn(
        materials,
        Mesher(StructuredGeometry.from_homogeneous(0.5, MirrorDeck())).partition(
            CellsByCount.uniform_width(2),
        ).mesh,
        Quadrature.gauss_legendre(n_ordinates=8),
        keff_tol=1e-10, inner_tol=1e-11, boundary_conditions=conditions_for(Mesher(StructuredGeometry.from_homogeneous(0.5, MirrorDeck())).partition(
            CellsByCount.uniform_width(2),
        ).mesh, _CONDITIONS),
    )

    for label, sol in (("3-D", sol3), ("2-D", sol2), ("1-D", sol1)):
        np.testing.assert_allclose(
            sol.outcome.keff, case.k_inf, atol=1e-8, rtol=0,
            err_msg=f"{ng_key} {label}: keff vs closed-form k_inf",
        )
    np.testing.assert_allclose(sol3.outcome.keff, sol2.outcome.keff, atol=1e-8, rtol=0)
    np.testing.assert_allclose(sol2.outcome.keff, sol1.outcome.keff, atol=1e-8, rtol=0)


# ─── (b)(i) infinite-medium flux shape — closed form ─────────────────────


@pytest.mark.l1
@pytest.mark.verifies("transport-cartesian")
def test_d3_pure_absorber_per_ordinate_psi_exact() -> None:
    """Pure absorber, all-reflective: ψ_{n,g} = Q_g/(W·Σ_{t,g}) per ordinate.

    The sharpest Mode-1/3/4 probe: DD is exact for flat flux, so EVERY
    ordinate must carry the closed-form value to solver-tolerance
    precision. Per-group distinct Q and distinct Σ_t make a group swap
    observable.

    ⛔ An earlier docstring justified the tolerance with "c=0 needs no
    iteration".  That is FALSE here and it was the test-design defect:
    ``c = 0`` kills the SCATTERING iteration, not the REFLECTIVE-BOUNDARY
    one.  With every face reflective there is no leakage and no
    scattering, so the only coupling left is the boundary and the only
    damping is absorption — the DD face sawtooth decays at `[M]`
    ρ ≈ 0.9853 per sweep and needs **1631** sweeps at this Σ_t.  Against
    the default ``max_inner=1000`` the solve therefore truncated at 999,
    returned an honest ``history.converged = False``, and this gate — which
    never read that flag — asserted an arbitrary mid-descent iterate.  It
    was green only by luck: pre-#337 the 999th iterate happened to sit at
    2.05e-11, inside ``rtol=1e-10`` by 5×; #337's (correct, ratified)
    quadrature change raised the largest cosine 6.4 %, lifting the sweep
    count 1369 → 1631 and the truncated error to 3.29e-10, across the line.

    So the budget is granted explicitly and **convergence is asserted
    before any value is read**.  The tolerance is unchanged: a converged
    solve delivers `[M]` 2.79e-14, so ``rtol=1e-10`` keeps ~3.5 orders of
    margin and stays a real catcher.  Relaxing it to accommodate the
    truncated iterate would have been ``vv-principles`` anti-pattern #16 —
    asserting around a producer defect instead of quoting its guarantee.

    Diagnosis of record: ``scratch/d3_absorber_diagnosis.md``.  The
    remaining production hole — a best-effort ``max_inner`` exit is
    indistinguishable from a certified one at the public entries — is
    tracked separately; this gate defends itself by checking the flag.
    """
    quad = Quadrature.level_symmetric(sn_order=4)
    mix = make_mixture(
        sig_t=np.array([0.8, 1.6]),
        sig_c=np.array([0.8, 1.6]),       # pure absorber: Σ_c = Σ_t
        sig_f=np.array([0.0, 0.0]),
        nu=np.array([0.0, 0.0]),
        chi=np.zeros(2),  # non-fissile ⇒ null spectrum (S10a __post_init__ guard)
        sig_s=np.zeros((2, 2)),
    )
    Q_g = np.array([1.0, 0.5])
    W = float(np.sum(quad.weights))
    q = np.broadcast_to(
        (Q_g / W)[None, :, None, None, None], (quad.n_ordinates, 2, 3, 4, 5),
    ).copy()

    sol = solve_sn_fixed_source(
        {0: mix}, _d3_axes(), quad,
        external_source=q,
        inner_tol=1e-13,
        max_inner=4000,          # [M] 1631 sweeps needed here; ~2.5x headroom, boundary_conditions=conditions_for(_d3_axes(), _CONDITIONS)
    )
    # Read the flag BEFORE any value: an unconverged solve returns a
    # best-effort iterate that is indistinguishable from a certified one.
    np.testing.assert_equal(bool(sol.record.converged), True)
    psi = np.asarray(sol.angular_flux.interior.values)   # (N, ng, 3, 4, 5)
    sig_t = np.asarray(mix.SigT)
    for g in range(2):
        np.testing.assert_allclose(
            psi[:, g], Q_g[g] / (W * sig_t[g]), rtol=1e-10,
            err_msg=f"per-ordinate flat-flux identity, group {g}",
        )
    phi = np.asarray(sol.scalar_flux.values)
    for g in range(2):
        np.testing.assert_allclose(phi[g], Q_g[g] / sig_t[g], rtol=1e-10)


@pytest.mark.l1
@pytest.mark.verifies("transport-cartesian", "multigroup")
def test_d3_scattering_infinite_medium_matches_multigroup_balance() -> None:
    """Scattering medium, all-reflective: φ = (diag(Σ_t) − Σ_s₀ᵀ)⁻¹ Q.

    The group-coupling companion (Mode-6 convention-drift catcher —
    Σ_s vs Σ_sᵀ is observable because mixture C's scattering matrix is
    asymmetric). Tolerance is SI-convergence-limited, not
    discretization-limited (DD stays flat-flux exact): the iterate-
    delta criterion under-estimates the true error by ~1/(1−c).
    """
    quad = Quadrature.level_symmetric(sn_order=4)
    mix = get_mixture("C", "2g")
    Q_g = np.array([1.0, 0.5])
    W = float(np.sum(quad.weights))
    q = np.broadcast_to(
        (Q_g / W)[None, :, None, None, None], (quad.n_ordinates, 2, 3, 4, 5),
    ).copy()

    sol = solve_sn_fixed_source(
        {0: mix}, (_carrier3 := _d3_axes()), quad,
        external_source=q,
        inner_tol=1e-13,
        # Same all-reflective boundary iteration as the pure-absorber gate
        # above, with a scattering iteration ON TOP, so the budget is
        # strictly larger than that one's measured 1631 sweeps. The looser
        # rtol below was absorbing a truncated iterate; the flag check is
        # what makes a truncation loud instead of silent.
        max_inner=4000, boundary_conditions=conditions_for(_carrier3, _CONDITIONS),
    )
    np.testing.assert_equal(bool(sol.record.converged), True)
    phi = np.asarray(sol.scalar_flux.values)
    sig_s0 = np.asarray(mix.SigS[0].todense())
    A = np.diag(np.asarray(mix.SigT)) - sig_s0.T
    phi_exact = np.linalg.solve(A, Q_g)
    for g in range(2):
        np.testing.assert_allclose(
            phi[g], phi_exact[g], rtol=1e-7,
            err_msg=f"multigroup infinite-medium balance, group {g}",
        )


# ─── (b)(ii) Mode-9 — G-S ≡ Jacobi on the degenerate-breaking box ────────


@pytest.mark.l1
@pytest.mark.slow
@pytest.mark.catches("ERR-056")
@pytest.mark.verifies("transport-cartesian", "multigroup")
def test_d3_gauss_seidel_jacobi_fixed_point_invariance() -> None:
    """Boundary-G-S and Jacobi converge to the SAME d=3 fixed point.

    The config breaks every degenerate coincidence (vv Mode 9):
    vacuum/reflective MIXED faces (x-refl / y-vac / z-refl —
    axis-asymmetric, so a wrong reflection partner shifts the answer),
    nx≠ny≠nz, heterogeneous 2G fuel|moderator split across x (non-flat
    flux activates the wavefront redistribution), and a DIAGONAL
    cubature (level-symmetric — faces shared across octant groups, the
    ERR-056 reflect-order discipline). A splitting bug that is exact on
    the reflective isotropic box is WRONG here.
    """
    quad = Quadrature.level_symmetric(sn_order=4)
    refl, vac = MirrorDeck(), 0
    axes = _d3_axes(
        extents=(2.0, 1.5, 1.0), cells=(5, 3, 4),
        bcs=[(refl, refl), (vac, vac), (refl, refl)],
    )
    mat_map = np.zeros((5, 3, 4), dtype=int)
    mat_map[:2] = 2
    materials = {2: get_mixture("A", "2g"), 0: get_mixture("B", "2g")}

    def _keff_flux(schedule: str):
        sol = solve_sn(
            materials, axes, quad,
            keff_tol=1e-10, inner_tol=1e-11, inner_schedule=schedule,
            mat_map=mat_map, boundary_conditions=conditions_for(axes, _CONDITIONS),
        )
        return sol.outcome.keff, np.asarray(sol.scalar_flux.values)

    k_j, phi_j = _keff_flux("jacobi")
    k_gs, phi_gs = _keff_flux("gauss_seidel")

    # Non-degeneracy guard: the flux must be genuinely non-flat.
    profile = phi_j[0]
    if float(profile.max() / profile.min()) <= 1.2:
        pytest.fail("degenerate (near-flat) flux — Mode-9 config broken")

    np.testing.assert_allclose(k_gs, k_j, atol=1e-8, rtol=0)
    np.testing.assert_allclose(
        phi_gs / phi_gs.mean(), phi_j / phi_j.mean(), rtol=1e-6, atol=1e-8,
    )


# ─── C5-G15/G16 real-mesh twins + C5-G18 entry-surface semantics ─────────


@pytest.mark.foundation
def test_d3_real_mesh_window_passthrough_and_gs_admissible() -> None:
    """Real-mesh twins of the C5.4 duck-typed gate pins.

    d=3: NO moment windowing (the in-sweep moment kernel is 2-D-only)
    and boundary-G-S IS admissible (the schedule + scheduled sweep are
    d-generic; FP-invariance proven by the Mode-9 gate above).
    """
    quad = Quadrature.level_symmetric(sn_order=4)
    mats = {0: get_mixture("A", "2g")}
    sn = SNProblem.from_axes((_carrier4 := _d3_axes()), quad, mats, boundary_conditions=conditions_for(_carrier4, _CONDITIONS))

    base = object()
    scattering_stub = type(
        "S", (), {"quadrature": quad, "scattering_order": 0},
    )()
    from orpheus.numerics.iteration import NATIVE

    representation = _angular_representation(scattering_stub, sn)
    wrapped = representation.precondition(base)
    np.testing.assert_equal(representation is NATIVE, True)
    np.testing.assert_equal(wrapped is base, True)

    # The G-S labelling REIFIES the splitting (#226 step 2; a Strategy VALUE
    # since the consumers campaign's step 2): it splits the real boundary law
    # and fuses ``(L+C) - B_lower``, so real operators replace the pre-carve
    # namespace/string stubs — on a 3-D Cartesian mesh exactly as on 2-D.
    from orpheus.sn.coupled_system import build_within_group_system
    from orpheus.sn.operators.boundary import SNMaskedBoundaryOperator
    from orpheus.sn.operators.scheduled_invertible import (
        ScheduledInvertibleOperator,
    )
    from orpheus.sn.splitting import Splitting, resolve_schedule

    record = build_within_group_system(sn, sn.mat_xs)
    splitting = Splitting.from_schedule(
        record, resolve_schedule(sn, "gauss_seidel"),
    )
    np.testing.assert_equal(
        isinstance(splitting.implicit, ScheduledInvertibleOperator), True,
    )
    # The labelling moves the BOUNDARY's lower half only; the collision gains
    # ride both labellings unchanged (S, N₂ₙ, then the boundary piece).
    np.testing.assert_equal(
        isinstance(splitting.explicit[-1], SNMaskedBoundaryOperator), True,
    )


@pytest.mark.foundation
def test_axes_declared_laws_are_taken_verbatim() -> None:
    """C5-G18, re-posed at step 3c: the entry takes each axis's declared law
    verbatim, face by face — there is no default left to fill (the retired
    entry default filled an all-undeclared tuple and left a partly declared
    one alone; an undeclared law is now refused at ``AxisMesh``).
    A mixed declaration is the input a fill or an overwrite would change."""
    refl, vac = MirrorDeck(), 0
    axes = _d3_axes(bcs=[(vac, refl), (refl, vac), (vac, vac)])
    problem = _as_problem(
        axes, Quadrature.level_symmetric(sn_order=4), {0: get_mixture("A", "2g")}, boundary_conditions=conditions_for(axes, _CONDITIONS),
    )
    # the declared kind of each face, read off the REALIZED operator's type (the string ``kind`` of the retired law is gone): a
    # mirror deck realizes to a unit scaled ordinate permutation, a vacuum tag to the zero map
    from orpheus.sn.boundary.realized_operators import ScaledOrdinatePermutation, ZeroMap

    np.testing.assert_equal(
        {face: ("vacuum" if isinstance(problem.bc[face], ZeroMap)
                else "reflective" if isinstance(problem.bc[face], ScaledOrdinatePermutation) and problem.bc[face].alpha == 1.0
                else type(problem.bc[face]).__name__) for face in problem.bc},
        {Face(0, -1): "vacuum", Face(0, +1): "reflective", Face(1, -1): "reflective",
         Face(1, +1): "vacuum", Face(2, -1): "vacuum", Face(2, +1): "vacuum"},
    )
