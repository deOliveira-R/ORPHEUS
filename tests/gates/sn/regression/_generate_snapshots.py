"""Generate the frozen-reference SN regression snapshots.

This script is the **Issue 16 redesign**: instead of snapshotting
every existing SN test, it captures a **minimum frozen-reference set**
proving operator-algebra equivalence under DD across all geometry,
group-count, BC, and quadrature combinations the SN solver supports.

Run::

    python -m tests.gates.sn.regression._generate_snapshots
    python -m tests.gates.sn.regression._generate_snapshots --case slab_2g_homogeneous_dd_n20

Each snapshot writes ``snapshots/<name>.npz`` containing ``(keff,
scalar_flux, case_name, case_description, generator_commit)`` as the
authoritative pre-reshape reference. The companion test
``test_dd_regression.py`` re-runs each case and asserts bit-for-bit
agreement.

**The snapshots are NOT a verification reference.** They are a
regression gate detecting unintended numerical drift across refactors.
End-to-end correctness verification runs through L0/L1
analytical-reference tests (``l1_analytical/test_kinf_homogeneous.py``,
the curvilinear MMS suites, F_N / Case-method cross-verifications).

When this script is run on a different solver state than the snapshots
were generated against, the reproductions will mismatch — that is the
intended behaviour. The protocol for legitimate updates: (1) audit why
the new output is correct (with V&V evidence), (2) re-run the
generator, (3) commit both the new snapshot AND the audit narrative
in the same commit.
"""
from __future__ import annotations

import argparse
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import numpy as np

from orpheus.data.macro_xs.synthetic import get_mixture
from orpheus.geometry import CoordSystem, StructuredGeometry
from orpheus.mesh import CellsByCount, Mesh2D, Mesher
from orpheus.numerics.quadrature import Quadrature
from orpheus.sn.solver import solve_sn, solve_sn_fixed_source
from orpheus.geometry.deck import MirrorDeck
from orpheus.transport.boundary_conditions import WallCondition
from tests.gates._exterior import conditions_for
from orpheus.geometry.face import Face

#: Exterior conditions of the tags this file's meshes carry (wave 2: a face's role is a deck or an int tag; the condition a tag
#: stands for is declared at the solve, keyword ``boundary_conditions``).
_CONDITIONS = {0: WallCondition.specular(1.0), 1: WallCondition.vacuum()}



SNAPSHOT_DIR = Path(__file__).parent / "snapshots"


def _n_groups(ng: str) -> int:
    """Map the group-count tag to the integer group count."""
    return {"1g": 1, "2g": 2, "4g": 4}[ng]


# ─── case configuration helpers ──────────────────────────────────────


def _slab_homogeneous(ng: str, n_cells: int) -> dict:
    fuel = get_mixture("A", ng)
    geom = StructuredGeometry(
        coord=CoordSystem.CARTESIAN,
        breakpoints=(0.0, 2.0),
        mat_ids=(0,),
        face_roles=(MirrorDeck(), MirrorDeck()),
    )
    mesh = Mesher(geom).partition(CellsByCount.uniform_volume(n_cells)).mesh
    return dict(
        materials={0: fuel}, mesh=mesh,
        quadrature=Quadrature.gauss_legendre(n_ordinates=8),
        scattering_order=0,
    )


def _slab_3region(ng: str, n_cells: int) -> dict:
    """Fuel | moderator | fuel, equal thicknesses summing to 2 cm."""
    fuel = get_mixture("A", ng)
    mod = get_mixture("B", ng)
    geom = StructuredGeometry.from_thicknesses(
        coord=CoordSystem.CARTESIAN,
        thicknesses=(0.5, 1.0, 0.5),
        mat_ids=(0, 1, 0),
        face_roles=(MirrorDeck(), MirrorDeck()),
    )
    # equal subdivision across regions: total cells split per outer thickness
    n_per_region = (n_cells // 4, n_cells // 2, n_cells // 4)
    mesh = Mesher(geom).partition(
        tuple(CellsByCount.uniform_volume(n) for n in n_per_region),
    ).mesh
    return dict(
        materials={0: fuel, 1: mod}, mesh=mesh,
        quadrature=Quadrature.gauss_legendre(n_ordinates=8),
        scattering_order=0,
    )


def _sphere_homogeneous(ng: str, n_cells: int) -> dict:
    fuel = get_mixture("A", ng)
    geom = StructuredGeometry(
        coord=CoordSystem.SPHERICAL,
        breakpoints=(0.0, 2.0),
        mat_ids=(0,),
        face_roles=(0,),
    )
    mesh = Mesher(geom).partition(CellsByCount.uniform_volume(n_cells)).mesh
    return dict(
        materials={0: fuel}, mesh=mesh,
        quadrature=Quadrature.gauss_legendre(n_ordinates=8),
        scattering_order=0,
    )


def _sphere_3region(ng: str, n_cells: int) -> dict:
    fuel = get_mixture("A", ng)
    mod = get_mixture("B", ng)
    geom = StructuredGeometry.from_thicknesses(
        coord=CoordSystem.SPHERICAL,
        thicknesses=(0.5, 1.0, 0.5),
        mat_ids=(0, 1, 0),
        face_roles=(0,),
    )
    n_per_region = (n_cells // 4, n_cells // 2, n_cells // 4)
    mesh = Mesher(geom).partition(
        tuple(CellsByCount.uniform_volume(n) for n in n_per_region),
    ).mesh
    return dict(
        materials={0: fuel, 1: mod}, mesh=mesh,
        quadrature=Quadrature.gauss_legendre(n_ordinates=8),
        scattering_order=0,
    )


def _cylinder_homogeneous(ng: str, n_cells: int, quad_kind: str) -> dict:
    fuel = get_mixture("A", ng)
    geom = StructuredGeometry(
        coord=CoordSystem.CYLINDRICAL,
        breakpoints=(0.0, 2.0),
        mat_ids=(0,),
        face_roles=(0,),
    )
    mesh = Mesher(geom).partition(CellsByCount.uniform_volume(n_cells)).mesh
    if quad_kind == "folded_4x8":
        quadrature = Quadrature.folded_product(n_mu=4, n_phi=8)
    elif quad_kind == "folded_4x6":
        quadrature = Quadrature.folded_product(n_mu=4, n_phi=6)
    elif quad_kind == "folded_2x4":
        quadrature = Quadrature.folded_product(n_mu=2, n_phi=4)
    else:
        raise ValueError(f"unknown cylinder quadrature kind: {quad_kind}")
    return dict(
        materials={0: fuel}, mesh=mesh, quadrature=quadrature,
        scattering_order=0,
    )


def _cylinder_3region(ng: str, n_cells: int, quad_kind: str) -> dict:
    fuel = get_mixture("A", ng)
    mod = get_mixture("B", ng)
    geom = StructuredGeometry.from_thicknesses(
        coord=CoordSystem.CYLINDRICAL,
        thicknesses=(0.5, 1.0, 0.5),
        mat_ids=(0, 1, 0),
        face_roles=(0,),
    )
    n_per_region = (n_cells // 4, n_cells // 2, n_cells // 4)
    mesh = Mesher(geom).partition(
        tuple(CellsByCount.uniform_volume(n) for n in n_per_region),
    ).mesh
    if quad_kind == "folded_4x8":
        quadrature = Quadrature.folded_product(n_mu=4, n_phi=8)
    elif quad_kind == "folded_4x6":
        quadrature = Quadrature.folded_product(n_mu=4, n_phi=6)
    elif quad_kind == "folded_2x4":
        quadrature = Quadrature.folded_product(n_mu=2, n_phi=4)
    else:
        raise ValueError(f"unknown cylinder quadrature kind: {quad_kind}")
    return dict(
        materials={0: fuel, 1: mod}, mesh=mesh, quadrature=quadrature,
        scattering_order=0,
    )


def _slab_p1_aniso(ng: str, n_cells: int) -> dict:
    """Slab with B mixture (μ_bar=0.6, strongly anisotropic, P1 data).

    **Fixed-source, NOT eigenvalue.** Mixture B is a non-multiplying
    moderator (``Σ_f = νΣ_f = 0``), so an eigenvalue formulation is
    malformed — ``k = production / absorption = 0 / absorption`` and the
    production-rate-normalised power iteration divides by zero (the legacy
    ``eigen`` snapshots were frozen as all-NaN; not a meaningful gate).
    The P1 Galerkin assembly path — the thing this case exists to pin — is
    exercised identically by a fixed-source solve.  With a uniform
    isotropic source and reflective BCs the converged scalar flux is the
    flat infinite-medium solution ``φ = (diag(Σ_t) − Σ_{s0}^T)^{-1} Q``,
    which is the structurally-independent corroboration of the snapshot
    (closed-form linear-algebra, no transport discretisation).
    """
    mod = get_mixture("B", ng)
    n_groups = _n_groups(ng)
    n_ord = 8
    geom = StructuredGeometry(
        coord=CoordSystem.CARTESIAN,
        breakpoints=(0.0, 2.0),
        mat_ids=(0,),
        face_roles=(MirrorDeck(), MirrorDeck()),
    )
    mesh = Mesher(geom).partition(CellsByCount.uniform_volume(n_cells)).mesh
    quadrature = Quadrature.gauss_legendre(n_ordinates=n_ord)
    # Iso scalar source magnitude 1.0 ⇒ per-ordinate density 1.0/sum_w
    # (R-1 Step 4 A1 producer-side /W projection convention).
    sum_w = float(quadrature.weights.sum())
    external_source = np.full((n_ord, n_groups, n_cells), 1.0 / sum_w)
    return dict(
        materials={0: mod}, mesh=mesh, quadrature=quadrature,
        scattering_order=1, kind="fixed_source",
        external_source=external_source,
        # Explicit SI (the flat reflective solution is exact for the WDD
        # sweep, so SI is bit-stable and fast; the curvilinear krylov
        # auto-flip is unnecessary and ~100× slower here). c=0.975 group-2
        # needs a deep inner budget to reach the convergence floor.
        inner_solver="source_iteration", max_inner=3000, inner_tol=1e-13,
    )


def _sphere_p1_aniso(ng: str, n_cells: int) -> dict:
    """Sphere with B mixture; activates Pℓ Galerkin path on curvilinear sweep.

    Fixed-source for the same reason as :func:`_slab_p1_aniso` — mixture B
    has no fission so the eigenvalue is undefined.  Pins the curvilinear
    Pℓ Galerkin closure; corroborated against the closed-form flat
    infinite-medium flux.
    """
    mod = get_mixture("B", ng)
    n_groups = _n_groups(ng)
    n_ord = 8
    geom = StructuredGeometry(
        coord=CoordSystem.SPHERICAL,
        breakpoints=(0.0, 2.0),
        mat_ids=(0,),
        face_roles=(0,),
    )
    mesh = Mesher(geom).partition(CellsByCount.uniform_volume(n_cells)).mesh
    quadrature = Quadrature.gauss_legendre(n_ordinates=n_ord)
    sum_w = float(quadrature.weights.sum())
    external_source = np.full((n_ord, n_groups, n_cells), 1.0 / sum_w)
    return dict(
        materials={0: mod}, mesh=mesh, quadrature=quadrature,
        scattering_order=1, kind="fixed_source",
        external_source=external_source,
        inner_solver="source_iteration", max_inner=3000, inner_tol=1e-13,
    )


def _cartesian_2d(ng: str, n_per_side: int) -> dict:
    """2D Cartesian homogeneous, LS_4 (12 ordinates), single material.

    Pins the 2D wavefront sweep diagonal scheduling against any
    refactor that touches ``orpheus/sn/sweep.py::_sweep_jacobi``.
    """
    fuel = get_mixture("A", ng)
    L = 2.0
    mesh = Mesh2D(
        edges_x=np.linspace(0.0, L, n_per_side + 1),
        edges_y=np.linspace(0.0, L, n_per_side + 1),
        mat_map=np.zeros((n_per_side, n_per_side), dtype=int),
        face_roles={
            Face(0, -1): MirrorDeck(),
            Face(0, +1): MirrorDeck(),
            Face(1, -1): MirrorDeck(),
            Face(1, +1): MirrorDeck(),
        },
    )
    return dict(
        materials={0: fuel}, mesh=mesh,
        quadrature=Quadrature.level_symmetric(sn_order=4),
        scattering_order=0,
        # This snapshot stays on the Krylov-on-apply path (kept
        # bit-identical across the "2-D SI Phase A" carve).  The 2-D
        # source-iteration inner is now LIVE (the stale guard was
        # deleted); its regression coverage is the heterogeneous
        # ``2d_2g_..._het_si`` snapshot below — a 1G homogeneous
        # reflective case is doubly degenerate (flat flux, shape-
        # independent k) and cannot pin the SI flux shape.  On this
        # homogeneous reflective case Krylov reaches the analytical
        # k_inf = νΣ_f/Σ_a = 1.5 exactly.
        inner_solver="krylov",
    )


def _cartesian_2d_het_si(ng: str) -> dict:
    """2-D Cartesian HETEROGENEOUS fuel|moderator, SOURCE-ITERATION inner.

    Regression coverage for the now-live 2-D Cartesian eigenvalue
    source-iteration inner (Wave O "2-D SI Phase A" — the stale guard at
    ``SNSolver._solve_source_iteration`` deleted).  Heterogeneous + 2G +
    reflective so the flux is genuinely NON-FLAT across x (fuel|moderator
    split) — this is the SI flux-shape regression the 1G-homogeneous
    ``2d_1g_LS4_dd_15x15`` Krylov snapshot cannot pin (1G + homogeneous is
    doubly degenerate).  The SI value is verified SI ≡ Krylov ≡ closed-form
    on this configuration by ``tests/gates/sn/eigenvalue/test_keff_2d.py::
    TestSIKrylov2DEquivalence``.
    """
    fuel = get_mixture("A", ng)
    mod = get_mixture("B", ng)
    nx, ny = 8, 4
    mat = np.zeros((nx, ny), dtype=int)
    mat[:4, :] = 2  # fuel (mat id 2) | moderator (mat id 0) split across x
    mesh = Mesh2D(
        edges_x=np.linspace(0.0, 2.0, nx + 1),
        edges_y=np.linspace(0.0, 1.0, ny + 1),
        mat_map=mat,
        face_roles={
            Face(0, -1): MirrorDeck(),
            Face(0, +1): MirrorDeck(),
            Face(1, -1): MirrorDeck(),
            Face(1, +1): MirrorDeck(),
        },
    )
    return dict(
        materials={2: fuel, 0: mod}, mesh=mesh,
        quadrature=Quadrature.level_symmetric(sn_order=4),
        scattering_order=0,
        inner_solver="source_iteration",
    )


def _cartesian_2d_p1_aniso_het_si(ng: str) -> dict:
    r"""2-D Cartesian HETEROGENEOUS fuel|moderator, P1 ANISOTROPIC, SI inner.

    **The 2-D anisotropic-scattering moment-projection pin (Phase 5a).**

    Every other 2-D snapshot is ``scattering_order=0`` (isotropic), so the
    angular→moment reduction inside ``ScatteringOperator`` only ever exercises
    the :math:`\ell=0` block (the scalar flux).  The ``2d_octant_equivalence_05``
    snapshot is anisotropic *source* (per-ordinate Q) which BYPASSES the
    frame's analysis (M) path entirely.
    This case is the FIRST 2-D snapshot that drives the full
    :math:`\phi_\ell^m = \sum_n w_n Y_\ell^m \psi_n` projection (``\ell\ge 1``)
    through the 2-D wavefront SI iterate.

    It is the trap-closer for the angular-windowing carve: a windowing that
    reduces angular→scalar but keeps ONLY :math:`\phi_0` (dropping the
    :math:`\ell\ge 1` moments S consumes) would pass EVERY other 2-D snapshot
    and fail HERE.  See ``.claude/agent-memory/test-architect/``
    ``phase5a_angular_windowing_verification_plan.md`` §3a.

    **Fixed-source, NOT eigenvalue.** Mixture B is a non-multiplying moderator
    (``Σ_f = νΣ_f = 0``); an eigenvalue formulation is malformed (``k = 0/abs``
    → NaN).  The P1 Galerkin assembly path — the thing this case exists to pin —
    is exercised identically by a fixed-source solve.  The structurally-
    independent corroboration is the flat infinite-medium limit on the
    reflective sub-block (closed-form ``φ = (diag Σ_t − Σ_{s0}^T)^{-1} Q``),
    but the fuel|moderator x-split makes the realised flux genuinely NON-FLAT
    so the redistribution + moment-projection terms are active (vv-principles
    H2/H1: heterogeneous + ≥2G, not a degenerate homogeneous/1G case).
    """
    fuel = get_mixture("A", ng)       # fissile, but eigen unused (fixed-source)
    mod = get_mixture("B", ng)        # μ̄=0.6 strongly anisotropic, P1 data
    n_groups = _n_groups(ng)
    nx, ny = 8, 4
    mat = np.zeros((nx, ny), dtype=int)
    mat[:4, :] = 2                    # fuel (id 2) | moderator (id 0) split in x
    mesh = Mesh2D(
        edges_x=np.linspace(0.0, 2.0, nx + 1),
        edges_y=np.linspace(0.0, 1.0, ny + 1),
        mat_map=mat,
        # vacuum-x / reflective-y: the x-split + vacuum-x drives a non-flat
        # profile; reflective-y keeps the y-trace exercise (subtlety (c)).
        face_roles={
            Face(0, -1): 1,
            Face(0, +1): 1,
            Face(1, -1): MirrorDeck(),
            Face(1, +1): MirrorDeck(),
        },
    )
    quadrature = Quadrature.level_symmetric(sn_order=4)
    n_ord = quadrature.n_ordinates             # derive N from the quadrature (Pattern 14)
    # Per-ordinate density (producer-side /W projection, R-1 Step 4 A1).
    sum_w = float(quadrature.weights.sum())
    external_source = np.full((n_ord, n_groups, nx, ny), 1.0 / sum_w)
    return dict(
        materials={2: fuel, 0: mod}, mesh=mesh, quadrature=quadrature,
        scattering_order=1, kind="fixed_source",
        external_source=external_source,
        inner_solver="source_iteration", max_inner=3000, inner_tol=1e-12,
    )


def _slab_fixed_source(ng: str, n_cells: int) -> dict:
    """Slab vacuum-BC fixed-source with uniform isotropic external Q.

    No fission. The reference output is :math:`\\phi`-only (no k_eff);
    the ``kind="fixed_source"`` flag dispatches this case to
    ``solve_sn_fixed_source``.
    """
    fuel = get_mixture("A", ng)
    L = 2.0
    n_ord = 8
    n_groups = _n_groups(ng)
    mesh = Mesher(StructuredGeometry.from_homogeneous(L, 1)).partition(
        CellsByCount.uniform_width(n_cells),
    ).mesh
    quadrature = Quadrature.gauss_legendre(n_ordinates=n_ord)
    # R-1 Step 4 A1 — ``external_source`` is **per-ordinate density**
    # (already projected via ``/sum_w`` at the caller boundary).
    # Iso scalar source magnitude 1.0 ⇒ per-ord density ``1.0/sum_w``.
    # The snapshot remains bit-identical because the scalar flux only
    # depends on the iso magnitude: ``Σ_n w_n · ψ_n = sum_w · (1/sum_w)/Σ_t``.
    # Issue #196 PR-INDEX-5: principled shape ``(N, ng, nx, ny)``.
    sum_w = float(quadrature.weights.sum())
    external_source = np.full(
        (n_ord, n_groups, n_cells), 1.0 / sum_w,
    )
    return dict(
        materials={0: fuel}, mesh=mesh, quadrature=quadrature,
        scattering_order=0, kind="fixed_source",
        external_source=external_source,
    )


# ─── snapshot case registry ──────────────────────────────────────────


@dataclass(frozen=True)
class SnapshotCase:
    """One regression snapshot definition.

    The ``builder`` callable returns a kwargs dict consumed by both the
    generator and the regression test, so the two sides cannot drift
    apart in mesh / quadrature / material configuration.
    """
    name: str
    description: str
    builder: Callable[[], dict]


CASES: tuple[SnapshotCase, ...] = (
    SnapshotCase(
        "slab_2g_homogeneous_dd_n20",
        "DD slab 2G homogeneous, GL-8, n=20",
        lambda: _slab_homogeneous("2g", 20),
    ),
    SnapshotCase(
        "slab_2g_3reg_dd_n40",
        "DD slab fuel|moderator|fuel, 2G, GL-8, n=40",
        lambda: _slab_3region("2g", 40),
    ),
    SnapshotCase(
        "sphere_2g_homogeneous_dd_n20",
        "DD sphere 2G homogeneous, GL-8, n=20",
        lambda: _sphere_homogeneous("2g", 20),
    ),
    SnapshotCase(
        "sphere_2g_3reg_dd_n40",
        "DD sphere fuel|moderator|fuel, 2G, GL-8, n=40",
        lambda: _sphere_3region("2g", 40),
    ),
    # Q5.6.3: the cylinder cases ride the carrying folded family the
    # admission accepts (LS4 -> folded_4x8, product(2,4) -> folded_2x4);
    # artifacts re-captured with the swap, stamped INTERIM — the [1/2, 1]
    # arc absorber still clamps folded levels, so these baselines move
    # again at Q5.6.4 (the absorber retirement lands WITH its own
    # acceptance instruments and re-captures these by name).
    #
    # ⛔ Q5.6.4 LANDED (2026-08-11) and that prediction was WRONG: `[M]`
    # only ONE of the three cylinder DD cases moved
    # (cyl_2g_3reg_folded_4x8_dd_n40, re-captured). The two 1G HOMOGENEOUS
    # cases did NOT, for two different reasons worth knowing before
    # crediting either as a cylinder-closure catcher:
    #
    #   * folded_2x4 has M = 2 ordinates per level, and `[M]` the new
    #     omega-midpoint partition is BIT-IDENTICAL to the retired
    #     eta-midpoint one at M = 2 (the single interior chord midpoint
    #     (eta_0+eta_1)/2 = 0 IS the arc edge at omega = pi/2). They
    #     diverge only from M = 3. So this case's tau did not change at
    #     all, and no M = 2 fixture can ever see a partition change.
    #
    #     ⛔ REFUTED 2026-08-12 — the second sentence is FALSE, and it is
    #     the load-bearing one. The PARTITION half is correct (`[M]` the
    #     two partitions agree to 5.0e-17 at M = 2). But tau DID change:
    #     `[M]` 0.292893 -> 0.5, delta = 2.071e-01. The partition is not
    #     tau's only input — the SAME commit ALSO retired the [1/2, 1]
    #     absorber, and that clamp was BINDING at M = 2. So a claim about
    #     the partition cannot conclude anything about tau, and "no M = 2
    #     fixture can ever see a partition change" (true) was silently
    #     doing duty as "no M = 2 fixture can ever see a tau change"
    #     (false).
    #
    #     ⟹ the enclosing conclusion (only ONE of the three cylinder DD
    #     cases moved) still HOLDS — but not "for two different reasons".
    #     Both 1G homogeneous cases are blind for the SAME reason, the one
    #     spelled out in the next bullet: a homogeneous medium's angular
    #     flux is near-flat, which nulls the angular redistribution the
    #     closure feeds. The M = 2 partition identity is a true but
    #     IRRELEVANT observation about this case.
    #
    #     The generalisable lesson (now `vv-principles` #25): when one
    #     commit bundles several changes, a per-artefact "this did not
    #     move" reason must be checked against EVERY mechanism the commit
    #     retired, not just the headline one.
    #   * folded_4x8 DID get a new tau, but `[M]` its flux moves only
    #     1.14e-10 under a deliberate tau := 0.7 mutation (vs 8.78e-02 for
    #     the 2G 3-region case) — a homogeneous medium's angular flux is
    #     near-flat, which nulls the angular redistribution the closure
    #     feeds (vv-principles anti-pattern #4). Effectively blind at
    #     snapshot tolerance.
    #
    # ⟹ of the four cylinder artifacts, ONLY cyl_2g_3reg_folded_4x8_dd_n40
    # and walk_matvec_cyl_2g are genuine angular-closure catchers. Do not
    # read a green homogeneous cylinder snapshot as evidence about tau.
    SnapshotCase(
        "cyl_1g_homogeneous_folded_4x8_dd_n20",
        "DD cylinder 1G homogeneous, folded_product(4x8) (16 ord), n=20",
        lambda: _cylinder_homogeneous("1g", 20, "folded_4x8"),
    ),
    SnapshotCase(
        "cyl_1g_homogeneous_folded_2x4_dd_n20",
        "DD cylinder 1G homogeneous, folded_product(2x4) (4 ord), n=20",
        lambda: _cylinder_homogeneous("1g", 20, "folded_2x4"),
    ),
    SnapshotCase(
        "cyl_2g_3reg_folded_4x8_dd_n40",
        "DD cylinder fuel|moderator|fuel, 2G, folded_product(4x8), n=40",
        lambda: _cylinder_3region("2g", 40, "folded_4x8"),
    ),
    # P4.9a (2026-08-28): the DEGENERATE-exercising sibling.  [M] the
    # per-cell degenerate solve path (and with it the walk-applied angular
    # march) executes ONLY on cylinders with n_phi ≡ 2 (mod 4) — the
    # staggered azimuthal circle then places one bit-exact η = 0 ordinate
    # per μ-level.  Every other frozen artifact uses n_phi ∈ {4, 8} and
    # calls it ZERO times in a full solve, so this row is the eigenvalue-
    # level anchor for that path (heterogeneous 2G so the redistribution
    # term is ACTIVE — a homogeneous medium nulls it, see the bullets
    # above).  Captured at the P4.9a tip, where the CYL_DEG affine-carve
    # rows prove the carved path bit-identical to the pre-carve tree.
    SnapshotCase(
        "cyl_2g_3reg_folded_4x6_dd_n40",
        "DD cylinder fuel|moderator|fuel, 2G, folded_product(4x6) DEGENERATE, n=40",
        lambda: _cylinder_3region("2g", 40, "folded_4x6"),
    ),
    SnapshotCase(
        "slab_2g_p1_aniso_dd_n20",
        "DD slab 2G + B mixture P1 anisotropic FIXED-SOURCE, GL-8, n=20",
        lambda: _slab_p1_aniso("2g", 20),
    ),
    SnapshotCase(
        "sphere_2g_p1_aniso_dd_n20",
        "DD sphere 2G + B mixture P1 anisotropic FIXED-SOURCE, GL-8, n=20",
        lambda: _sphere_p1_aniso("2g", 20),
    ),
    SnapshotCase(
        "2d_1g_LS4_dd_15x15",
        "DD 2D Cartesian 1G homogeneous, LS_4 (12 ord), 15x15, krylov inner",
        lambda: _cartesian_2d("1g", 15),
    ),
    SnapshotCase(
        "2d_2g_LS4_dd_8x4_het_si",
        "DD 2D Cartesian 2G fuel|moderator, LS_4 (12 ord), 8x4, source-iteration inner",
        lambda: _cartesian_2d_het_si("2g"),
    ),
    SnapshotCase(
        "slab_fixed_source_dd_n20",
        "DD slab fixed-source 1G, vacuum BCs, uniform isotropic Q, GL-8, n=20",
        lambda: _slab_fixed_source("1g", 20),
    ),
    SnapshotCase(
        "2d_2g_p1_aniso_dd_8x4_het_si",
        "DD 2D Cartesian 2G fuel|moderator P1 ANISOTROPIC FIXED-SOURCE, "
        "LS_4 (12 ord), 8x4, source-iteration inner (Phase 5a moment-path pin)",
        lambda: _cartesian_2d_p1_aniso_het_si("2g"),
    ),
)

# Cases queued for follow-up snapshot work (remain unimplemented here):
#   - cyl_white_bc_dd_n20       (post-Issue 7 — BoundaryTraceLaw tensor decomposition)


# ─── snapshot generation / loading ───────────────────────────────────


def _git_short_sha() -> str:
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "--short=12", "HEAD"],
            stderr=subprocess.DEVNULL,
        ).decode().strip()
    except Exception:
        return "unknown"


# ── Convergence configuration — the SINGLE SOURCE OF TRUTH ────────────
#
# These are the solver stopping criteria the snapshots were generated
# against.  They are read by BOTH ``run_case`` (to drive the solve) AND
# ``test_dd_regression`` (to derive the principled correctness tolerance
# ``SAFETY × conv_tol`` per quantity).  Coding-elegance Pattern 7 — the
# convention (here: the convergence floor) lives at ONE definition site;
# the generator and the test cannot drift apart on what "converged" means.
#
# A case's ``builder()`` cfg may override any of these per-case (the P1
# anisotropic cases need a deeper inner budget for c≈0.97; see the
# builders).  ``run_case`` merges the cfg override over these defaults.
EIGEN_DEFAULTS = dict(
    max_outer=500, keff_tol=1e-12, flux_tol=1e-10,
    max_inner=300, inner_tol=1e-10,
)
FIXED_SOURCE_DEFAULTS = dict(
    max_inner=500, inner_tol=1e-12,
)

# Per-quantity ↦ which convergence-config key governs its iterative floor.
# k_eff converges on ``|Δk| < keff_tol``; the eigen flux converges on the
# relative-norm ``flux_tol``; the fixed-source flux converges on
# ``inner_tol``.  The test reads these to pass the right ``conv_tol`` to
# ``assert_regression`` for each quantity it pins.
EIGEN_KEFF_TOL_KEY = "keff_tol"
EIGEN_FLUX_TOL_KEY = "flux_tol"
FIXED_SOURCE_FLUX_TOL_KEY = "inner_tol"


def run_config(cfg: dict) -> dict:
    """Resolve the effective solver convergence config for a case.

    Merges any per-case override in ``cfg`` over the kind's defaults.
    Returned dict is the authoritative record of the stopping criteria
    the snapshot was generated against — the test reads ``conv_tol`` off
    it (never hardcodes).
    """
    kind = cfg.get("kind", "eigen")
    base = FIXED_SOURCE_DEFAULTS if kind == "fixed_source" else EIGEN_DEFAULTS
    resolved = dict(base)
    for key in base:
        if key in cfg:
            resolved[key] = cfg[key]
    # inner_solver is an optional override carried by some cases.
    if "inner_solver" in cfg:
        resolved["inner_solver"] = cfg["inner_solver"]
    return resolved


def case_conditions(cfg: dict) -> dict:
    """The exterior conditions of the tags ``cfg``'s mesh carries (this module's table): what every consumer passes as ``boundary_conditions``."""
    return conditions_for(cfg["mesh"], _CONDITIONS)


def run_case(cfg: dict):
    """Run the configured case (eigen or fixed-source) and return result.

    Shared between snapshot generation and the regression test so the
    two paths cannot drift in solver-tolerance configuration. Iteration
    parameters resolve through :func:`run_config` (defaults + per-case
    override), making the cfg the single source of truth.
    """
    kind = cfg.get("kind", "eigen")
    rc = run_config(cfg)
    if kind == "fixed_source":
        kwargs = dict(
            scattering_order=cfg.get("scattering_order", 0),
            max_inner=rc["max_inner"], inner_tol=rc["inner_tol"],
        )
        if "inner_solver" in rc:
            kwargs["inner_solver"] = rc["inner_solver"]
        return solve_sn_fixed_source(
            cfg["materials"], cfg["mesh"], cfg["quadrature"],
            cfg["external_source"], **kwargs, boundary_conditions=case_conditions(cfg),
        )
    if kind == "eigen":
        kwargs = dict(
            scattering_order=cfg.get("scattering_order", 0),
            max_outer=rc["max_outer"],
            keff_tol=rc["keff_tol"], flux_tol=rc["flux_tol"],
            max_inner=rc["max_inner"], inner_tol=rc["inner_tol"],
        )
        if "inner_solver" in rc:
            kwargs["inner_solver"] = rc["inner_solver"]
        return solve_sn(
            cfg["materials"], cfg["mesh"], cfg["quadrature"], **kwargs, boundary_conditions=case_conditions(cfg),
        )
    raise ValueError(f"unknown case kind: {kind!r}")


def generate_one(case: SnapshotCase, *, sha: str | None = None) -> Path:
    """Run the case and write the snapshot .npz file."""
    cfg = case.builder()
    result = run_case(cfg)
    SNAPSHOT_DIR.mkdir(parents=True, exist_ok=True)
    out = SNAPSHOT_DIR / f"{case.name}.npz"

    payload: dict = dict(
        scalar_flux=np.asarray(result.scalar_flux.values, dtype=np.float64),
        case_name=np.array(case.name),
        case_description=np.array(case.description),
        case_kind=np.array(cfg.get("kind", "eigen")),
        generator_commit=np.array(sha or _git_short_sha()),
    )
    if cfg.get("kind", "eigen") == "eigen":
        payload["keff"] = np.float64(result.outcome.keff)

    np.savez_compressed(out, **payload)
    return out


def generate_all(case_names: list[str] | None = None) -> list[Path]:
    sha = _git_short_sha()
    written = []
    for case in CASES:
        if case_names and case.name not in case_names:
            continue
        path = generate_one(case, sha=sha)
        written.append(path)
        print(f"wrote  {path.relative_to(Path.cwd())}")
    return written


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Generate frozen-reference SN regression snapshots.",
    )
    parser.add_argument(
        "--case", action="append", default=None,
        help="Restrict to a specific case name (repeatable).",
    )
    parser.add_argument(
        "--list", action="store_true",
        help="List available cases and exit.",
    )
    args = parser.parse_args()
    if args.list:
        for case in CASES:
            print(f"  {case.name:50s}  {case.description}")
        return
    written = generate_all(case_names=args.case)
    print(f"generated {len(written)} snapshot(s) in {SNAPSHOT_DIR}")


if __name__ == "__main__":
    main()
