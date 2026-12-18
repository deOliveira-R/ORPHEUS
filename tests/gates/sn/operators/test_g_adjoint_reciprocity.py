r"""G-adjoint reciprocity for the SN composites ``(L + C - B)`` and the full
within-group loss ``(L + C - S - B)`` (Wave O / O.2b R5; full-loss rows Phase
2.5 S0.2, #280).

The Hilbert adjoint ``A.H`` is the **G-adjoint** :math:`A^\dagger = G^{-1}
A^{\mathsf T} G`, NOT the plain Euclidean transpose. For the SN within-group
loss operator :math:`A = L + C - B` acting on the composite carrier
:math:`V_{\rm bulk} \oplus V_{\rm trace}`
(:class:`~orpheus.numerics.direct_sum.DirectSumSpace`), the metric
:math:`G` is block-diagonal:

* **bulk** :math:`G_{\rm bulk} = V_{\rm cell}\,w_n` (phase-space measure
  :math:`\mathrm{d}V\,\mathrm{d}\Omega`),
* **trace** :math:`G_{\rm trace} = |\Omega\cdot\hat n_f|\,w_n\,A_f`
  (partial-current surface measure, the face-cell area :math:`A_f` carried by the hand oracle ``g_face_area``).

These tests pin the *defining* adjoint property — reciprocity
:math:`\langle A\psi,\varphi\rangle_G = \langle\psi, A^\dagger\varphi\rangle_G`
— and an L11 negative control proving the :math:`|\Omega\cdot\hat n|` weighting
is load-bearing.

Anti-R1 (metric-blind false green)
==================================

The reciprocity inner products are evaluated with an **independent**
``g_inner`` built directly from the hand-built table ``face_omega_dot_n(sn)`` (the signed direction cosines of the quadrature through each traced face) + ``sn.quad.weights``
+ ``sn.volumes`` — NOT from the production metric under test
(``op.codomain.inner_product``). If ``op.H`` used a *wrong internal* metric
:math:`G'`, then :math:`\langle A\psi,\varphi\rangle_{G'} \ne \langle\psi,
G'^{-1}A^{\mathsf T}G'\varphi\rangle_{G_{\rm true}}` — the residual is O(1).
Evaluating with the true (independent) metric is what makes the test able to
see a wrong adjoint (test-architect verification plan §2, risk R1). A separate
cross-check pins ``g_inner == op.codomain.inner_product`` so a wrong *metric
population* is also caught.

These are algebraic identities (exact by construction), so the suite is
``@pytest.mark.foundation`` — no ``verifies()`` label (no theory equation; the
claim is a software/algebra invariant). One exception:
:func:`test_tangential_trace_slots_are_a_zero_summand_of_the_loss` (§5) also
carries ``verifies("dd-null-counting-law")``, because its column leg pins the
``+ #{tangential trace DOFs}`` term of that law as vectors: every tangential
unit vector is in ``ker A``.

``-O``-safe (vv Mode 8): every gate is a ``pytest.fail`` function call — a bare
``assert`` is stripped to a NO-OP under the canonical ``python -O``. Migrated off
bare ``assert`` in S6.3 (issue #222) so the curvilinear (sphere/cyl) angular
second-triangular-factor reciprocity — the gate S6.3's walk-move leans on —
ACTUALLY FIRES under ``-O`` instead of being a false green.

References
----------

* ``.claude/agent-memory/test-architect/phase4_o2b_g_adjoint_verification_plan.md``
  — §2 (reciprocity), §3 (L11 wrong-metric control), §4 (crosswalk).
* ``.claude/plans/glimmering-launching-lantern.md`` — Phase 4 / O.2b R5.
* Dense-probe oracle (structurally independent ``G^{-1}A^{\mathsf T}G`` fold):
  ``diag_p42_adjoint_oracle.py::validate_composite_adjoint``, used at landing
  and not preserved in git.
"""

from __future__ import annotations

from orpheus.transport.fields.cross_section_field import CrossSectionField

import numpy as np
import pytest

from scipy.sparse import csr_matrix

from orpheus.data.macro_xs.synthetic import make_mixture
from orpheus.geometry import CoordSystem, StructuredGeometry
from orpheus.mesh import CellEdges, CellsByCount, Mesh2D, Mesher
from orpheus.sn.operators.boundary import SNBoundaryOperator
from orpheus.sn.problem import SNProblem
from orpheus.sn.solver import SNSolver
from orpheus.sn.operators.streaming import StreamingOperator, StreamingCollisionOperator
from orpheus.transport.operators.multiplication_operator import MultiplicationOperator
from orpheus.numerics.quadrature import Quadrature
from orpheus.transport.fields.angular_flux import AngularFlux
from orpheus.transport.fields.angular_boundary_flux import AngularBoundaryFlux
from orpheus.transport.timed_full_field import TimedFullField
from orpheus.numerics.operator import RieszLowerOperator
from tests.gates.sn._test_helpers import (
    cart2d_2g_nonsquare,
    face_omega_dot_n,
    g_bulk_measure,
    g_inner,
    g_trace_cosine_weight,
    placeholder_materials,
)
from dataclasses import replace
from orpheus.geometry.deck import MirrorDeck
from orpheus.transport.boundary_conditions import WallCondition
from tests.gates._exterior import conditions_for
from tests.gates.numerics._euclidean_pairing import pair
from orpheus.geometry.face import Face

#: Exterior conditions of the tags this file's meshes carry (wave 2: a face's role is a deck or an int tag; the condition a tag
#: stands for is declared at the solve, keyword ``boundary_conditions``).
_CONDITIONS = {0: WallCondition.specular(1.0)}



# ═══════════════════════════════════════════════════════════════════════
# Mesh builders (homogeneous, reflective — B ≠ 0, the A_ss block live)
#
# Campaign phase P5 (`.claude/plans/archive/affine_boundary_source_channel.md`) adds
# the two ``slab_declared_*`` cases, whose ``xmin`` carries a DECLARED
# ``PrescribedInflow``. They state a capability WIDENING: before P3 that law
# realized to an affine operator with no transpose, so ``B.is_adjointable`` —
# a conjunction over faces — was **False** for the whole block and ``A.H`` did
# not exist. One prescribed face poisoned the adjoint of every other face on
# the mesh. Post-P3 the law is the bound zero morphism and the block is
# adjointable again, which is what these cases exercise through the reciprocity
# body that was already here.
#
# ⚠ **Count CASES, not rows.** The 3 new cases multiply into 6 parametrized
# rows and only **3** read anything the declaration changes. Measured, these
# stay green under four separate mutations (`affine`, `identity`, a nonlinear
# control, and a transpose-leak) while the control reddens 17 sibling
# reciprocity rows:
#
#   * ``test_full_field_space_metric_matches_independent_reference`` on BOTH new
#     cases — bit-identical to ``[slab_2g]`` (`[M]` ``g_inner ==
#     inner_product == -0.6830574021861343`` for all three). The metric is built
#     from ``volumes`` / ``weights`` / ``face_omega_dot_n`` and never reads
#     ``sn.bc``, so no boundary-law change can EVER move it.
#   * ``test_full_loss_reciprocity_per_group_one_hot[slab_declared_prescribed_2g]``
#     — B-blind by construction: ``_one_hot_group_composite`` zeroes the whole
#     trace block, which is exactly where ``B``'s range and co-range live, so
#     both sides are identically 0 (Mode 12, not a sub-floor residual).
#
# They cost nothing and are kept, but they are NOT coverage, and a changelog
# saying "+6 rows" would overstate this change by a factor of two. The test
# that keeps the count honest: for each row a new case multiplies into, name
# the line in its BODY that reads the thing the case varies.
# ═══════════════════════════════════════════════════════════════════════

#: The P5 declaration. The amplitude is irrelevant to every row in this module
#: — that is the point: ``q`` is not what the realizer tier produces, so a law
#: carrying a source must still realize to an operator that cannot see it.
_PRESCRIBED_INFLOW = WallCondition.uniform(2.5)


def _declared_faces(*faces) -> tuple[tuple, dict[int, WallCondition]]:
    """``(roles, conditions)`` of a body's faces, each a deck (its own role) or a ``WallCondition`` (carried on a fresh tag, declared at
    the solve): the wave 2 spelling of "this face's law", one tag per condition so no symmetry claim is made that was not."""
    roles: list = []
    conditions: dict[int, WallCondition] = {}
    for face in faces:
        if isinstance(face, WallCondition):
            conditions[len(conditions)] = face
            roles.append(len(conditions) - 1)
        else:
            roles.append(face)
    return tuple(roles), conditions


def _make_slab(
    nx: int = 4, R: float = 1.0, ng: int = 1, sigma: float = 0.5,
    left=MirrorDeck(),
    right=MirrorDeck(),
):
    quad = Quadrature.gauss_legendre(4)
    (role_left, role_right), conditions = _declared_faces(left, right)
    geom = StructuredGeometry.slab((0.0, R), (0,), left=role_left, right=role_right)
    mesh = Mesher(geom).partition(CellsByCount.uniform_width(nx)).mesh
    sn = SNProblem(mesh, quad, placeholder_materials(ng=ng), boundary_conditions=conditions)
    # Per-group-varying σ_t so the 2g row is non-degenerate in the group axis
    # (exercises the G_bulk broadcast over ng); rank-d (ng, *spatial).
    sig_t = np.stack(
        [np.full(sn.spatial_shape, sigma * (1.0 + 0.5 * g)) for g in range(ng)], axis=0
    )
    return sn, sig_t


def _make_sphere(nx: int = 4, R: float = 1.0, ng: int = 1, sigma: float = 0.5):
    quad = Quadrature.gauss_legendre(4)
    geom = StructuredGeometry.sphere((0.0, R), (0,), outer=0)
    mesh = Mesher(geom).partition(CellsByCount.uniform_width(nx)).mesh
    sn = SNProblem(mesh, quad, placeholder_materials(ng=ng), boundary_conditions=conditions_for(mesh, _CONDITIONS))
    sig_t = np.stack(
        [np.full(sn.spatial_shape, sigma * (1.0 + 0.5 * g)) for g in range(ng)], axis=0
    )
    return sn, sig_t


def _make_cyl(nx: int = 4, R: float = 1.0, ng: int = 1, sigma: float = 0.5):
    r"""Cylinder on the REGULAR folded rule (no degenerate ordinates).

    ``folded_product(4, 8)``: staggered parent nodes at
    :math:`\varphi = (k + \tfrac12)\pi/4` exclude :math:`\pi/2`, so every
    ordinate has a genuine radial cosine — the counterpart of
    :func:`_make_cyl_product`'s pure-azimuthal-bearing degenerate row.
    (LS4 until Q5.6.3; this fixture feeds ``walk_matvec_cyl_2g.npz``,
    re-captured with the swap.)
    """
    quad = Quadrature.folded_product(n_mu=4, n_phi=8)
    geom = StructuredGeometry.cylinder((0.0, R), (0,), outer=0)
    mesh = Mesher(geom).partition(CellsByCount.uniform_width(nx)).mesh
    sn = SNProblem(mesh, quad, placeholder_materials(ng=ng), boundary_conditions=conditions_for(mesh, _CONDITIONS))
    sig_t = np.full((ng, nx), sigma)
    return sn, sig_t


def _make_cyl_product(nx: int = 4, R: float = 1.0, ng: int = 1, sigma: float = 0.5):
    r"""Cylinder on a pure-azimuthal-bearing folded rule — the
    DEGENERATE-class row.

    ``Quadrature.folded_product(n_mu=2, n_phi=6)``: the staggered parent
    at :math:`n_\varphi \equiv 2 \pmod 4` places a node at
    :math:`\varphi = \pi/2` exactly, and the roots-of-unity circle (E3)
    stores exact points — so one ordinate per level carries
    :math:`\mu_x = 0.0` **bit-exactly** (`[M]` probed at the 6.3
    migration; the pre-6.3 NODE_ALIGNED ``product(2, 4)`` fixture's
    :math:`\varphi = \pi/2` ordinates carried
    :math:`|\mu_x| \approx 6\cdot 10^{-17}` from float trig): genuinely
    degenerate pure-azimuthal ordinates whose cell balance is
    volumetric (the matvec's degenerate branch, no face march), now in
    the family the cylinder mesh ADMITS. The :func:`_make_cyl` rule has
    NO such ordinates, so every pre-2.5a reciprocity row was
    structurally BLIND to the degenerate rows of the transpose (which
    silently dropped them — the #280 2.5a completion; vv Mode 7: this
    builder ACTIVATES the term the sibling rows null by quadrature
    choice).
    """
    quad = Quadrature.folded_product(n_mu=2, n_phi=6)
    geom = StructuredGeometry.cylinder((0.0, R), (0,), outer=0)
    mesh = Mesher(geom).partition(CellsByCount.uniform_width(nx)).mesh
    sn = SNProblem(mesh, quad, placeholder_materials(ng=ng), boundary_conditions=conditions_for(mesh, _CONDITIONS))
    sig_t = np.stack(
        [np.full(sn.spatial_shape, sigma * (1.0 + 0.5 * g)) for g in range(ng)], axis=0
    )
    return sn, sig_t


def _make_ld_slab(ng: int = 2, sigma: float = 0.5):
    r"""LD slab, NON-UNIFORM h + group- AND space-varying σ_t (#310 C2).

    The spec §4.4 reciprocity config: heterogeneous ≥2G on non-uniform
    widths, so ``M = diag(h, θh)`` varies cell-to-cell (the mass-order
    discriminant is live) and the random composite's slope moments are
    genuinely exercised against a non-flat coefficient field.
    """
    from orpheus.transport.spatial.linear_discontinuous import (
        LinearDiscontinuous,
    )

    quad = Quadrature.gauss_legendre(4)
    edges = np.array([0.0, 0.17, 0.45, 0.62, 1.0])       # non-uniform h
    geom = StructuredGeometry.slab(
        (0.0, 1.0), (0,), left=MirrorDeck(), right=MirrorDeck(),
    )
    mesh = Mesher(geom).partition(CellEdges(edges)).mesh
    sn = SNProblem(mesh, quad, placeholder_materials(ng=ng),
                scheme=LinearDiscontinuous(), boundary_conditions=conditions_for(mesh, _CONDITIONS))
    nx = sn.spatial_shape[0]
    space_factor = 1.0 + 0.3 * np.arange(nx) / nx        # spatially het
    sig_t = np.stack(
        [sigma * (1.0 + 0.5 * g) * space_factor for g in range(ng)], axis=0,
    )
    return sn, sig_t


def _make_cart2d(ng: int = 2, sigma: float = 0.5):
    r"""2-D Cartesian DD, reflective nonsquare (#310 C4 — the multi-D row).

    The G-metric reciprocity on cart2d is NOT slab-degenerate (the L19
    correction): the trace weight ``|Ω·n|·w_n·A_f`` varies per ordinate AND per
    face normal, so a Euclidean-trace ``.H`` reds here at O(1) exactly as
    on the curvilinear rows.  σ_t per-group-varying (anti-#3).
    """
    sn = cart2d_2g_nonsquare()
    sig_t = np.stack(
        [np.full(sn.spatial_shape, sigma * (1.0 + 0.5 * g)) for g in range(ng)],
        axis=0,
    )
    return sn, sig_t


#: The singular-metric multi-D fixture (#493): a non-square 3 × 4 box on
#: 2.0 × 3.0, so an x/y confusion has somewhere to show, with a checkerboard
#: material map.
_PRODUCT44_CELLS = (3, 4)
_PRODUCT44_EXTENTS = (2.0, 3.0)


#: The two boundary kinds the product-(4, 4) rows are parametrised over: a mirror deck, and the tag ``0`` declared the vacuum wall.
_PRODUCT44_ROLE = {"vacuum": 0, "reflective": MirrorDeck()}


def _cart2d_product44_problem(
    kind: str, materials: dict, scattering_order: int = 0,
) -> SNProblem:
    r"""2-D Cartesian DD on ``Quadrature.product(4, 4)``, one boundary kind (``"vacuum"`` or ``"reflective"``) on all faces.

    ``product(4, 4)`` puts half of its 16 ordinates on each face's tangent
    plane with a cosine that is EXACTLY ``0.0`` (every ordinate has
    :math:`\mu_x = 0` or :math:`\mu_y = 0`), so the trace metric
    :math:`|\Omega\cdot\hat n|\,w_n\,A_f` is SINGULAR: 224 of the 832 composite
    degrees of freedom carry zero weight at ``ng = 2``. Posed through
    :class:`~orpheus.sn.problem.SNProblem`, as production poses.
    """
    nx, ny = _PRODUCT44_CELLS
    mesh = Mesh2D(
        edges_x=np.linspace(0.0, _PRODUCT44_EXTENTS[0], nx + 1),
        edges_y=np.linspace(0.0, _PRODUCT44_EXTENTS[1], ny + 1),
        mat_map=(np.add.outer(np.arange(nx), np.arange(ny)) % 2).astype(int),
        coord=CoordSystem.CARTESIAN,
        face_roles={face: _PRODUCT44_ROLE[kind] for face in (Face(0, -1), Face(0, +1), Face(1, -1), Face(1, +1))},
    )
    return SNProblem(
        mesh, Quadrature.product(4, 4), materials,
        scattering_order=scattering_order, boundary_conditions=conditions_for(mesh, {0: WallCondition.vacuum()}),
    )


def _make_cart2d_product44(kind: str, ng: int = 2, sigma: float = 0.5):
    r"""The multi-D SINGULAR-metric reciprocity rows (#493, gate G1).

    Before these rows the only singular-metric case in ``_BUILDERS`` was
    ``cyl_product_2g``, a 1-D cylinder, which runs the 1-D path and not the
    multi-D octant walk. On the multi-D walk the streaming operator READS the
    tangential trace slots: it carries a grazing ordinate as if it moved in the
    ``+1`` direction and takes its inflow from the whole lower-face slot, not
    through a selector. The read never reaches a weighted row only because it
    is multiplied by the streaming coefficient :math:`|\mu_a|/\Delta_a`, which
    is exactly ``0.0`` there. ``test_g_adjoint_reciprocity_full_block`` on
    these rows is the claim-level gate of that exactness; `[M]` 2026-09-22 it
    reads 2.8e-16 (vacuum) and 2.5e-16 (reflective), and it reds when the
    grazing coefficient is ``δ · max g`` with ``δ = 1e-3`` (9.8e-6) down to
    ``δ ≈ 1e-8`` (9.8e-11); at ``δ = 1e-13`` it is below the ``1e-12`` floor.

    **Stabiliser — what these rows cannot see.** The reciprocity defect reads
    only the block ``A[range(G), ker(G)]``. A WRITE into a tangential row
    lands on a zero-weight row of the codomain metric and is invisible, and so
    is ERR-040-class misclassification (a tangential ordinate put in the
    inflow or outflow selector), which sends the kernel into the kernel. Both
    are caught by the structural gate
    :func:`test_tangential_trace_slots_are_a_zero_summand_of_the_loss`, which
    also resolves the grazing coefficient to ``δ = 1e-13``.
    """
    sn = _cart2d_product44_problem(
        kind, placeholder_materials(ng=ng, mat_ids=(0, 1)),
    )
    sig_t = np.stack(
        [np.full(sn.spatial_shape, sigma * (1.0 + 0.5 * g)) for g in range(ng)],
        axis=0,
    )
    return sn, sig_t


def _make_ld_2d(ng: int = 2, sigma: float = 0.5):
    r"""LD 2-D Cartesian, reflective NONSQUARE + NON-UNIFORM h, het σ (#310 C5).

    The spec §6.1 reciprocity config — both #310 moment-metric faces live
    at once, each on its own committed convention:

    * the BULK metric carries the d=2 moment-mass Kronecker
      ``V·w_n ⊗ [1, θ, θ, θ²]`` (ruling 3's d-generic kron, first
      instantiated at d=2 here — :func:`g_bulk_measure`'s independent
      spelling vs the production moment axis's weights (the cell basis's
      Gram), pinned equal by the metric cross-check row);
    * the TRACE is the moment-resolved ``[avg, transverse-slope]`` face
      (#251), whose angular face form ``|Ω·n|·w_n`` broadcasts
      UNIFORMLY over the moment axis, and whose spatial leg carries the
      face-cell area ``A_f`` on every moment slot (the hand ``g_face_area``);
      there is no spatial moment mass on the trace (the θ-mass is a bulk
      phase-space-measure concept).  ``g_inner``'s trace term and the
      production :func:`~orpheus.numerics.trace.trace_space` (the face form of each summand) spell the same
      broadcast, so the cross-check row pins the convention too.

    Non-uniform on BOTH axes (``M = diag`` varies cell-to-cell), reflective
    (``B`` live on the moment-resolved trace), σ_t group- AND space-varying.
    """
    from orpheus.mesh import Mesh2D
    from orpheus.transport.spatial.linear_discontinuous import (
        LinearDiscontinuous,
    )

    geom = Mesh2D(
        edges_x=np.array([0.0, 0.17, 0.45, 0.62, 1.0]),
        edges_y=np.array([0.0, 0.33, 0.8, 1.4]),
        mat_map=np.zeros((4, 3), dtype=int),
        face_roles={
            Face(0, -1): MirrorDeck(),
            Face(0, +1): MirrorDeck(),
            Face(1, -1): MirrorDeck(),
            Face(1, +1): MirrorDeck(),
        },
    )
    sn = SNProblem(
        geom, Quadrature.level_symmetric(2), placeholder_materials(ng=ng),
        scheme=LinearDiscontinuous(), boundary_conditions=conditions_for(geom, _CONDITIONS),
    )
    nx, ny = sn.spatial_shape
    space_factor = (
        1.0 + 0.3 * (np.arange(nx)[:, None] + 2.0 * np.arange(ny)[None, :])
        / (nx + ny)
    )
    sig_t = np.stack(
        [sigma * (1.0 + 0.5 * g) * space_factor for g in range(ng)], axis=0,
    )
    return sn, sig_t


_BUILDERS = {
    "slab": lambda: _make_slab(ng=1),
    "sphere": lambda: _make_sphere(ng=1),
    "cyl": lambda: _make_cyl(ng=1),
    "slab_2g": lambda: _make_slab(ng=2),
    "sphere_2g": lambda: _make_sphere(ng=2),
    "cyl_product_2g": lambda: _make_cyl_product(ng=2),
    "ld_slab_2g": lambda: _make_ld_slab(ng=2),
    "cart2d_2g": lambda: _make_cart2d(ng=2),
    "ld_2d_2g": lambda: _make_ld_2d(ng=2),
    # ── #493 G1: the singular trace metric on the multi-D walk. Two CASES,
    # four rows: ``test_g_adjoint_reciprocity_full_block`` reads the
    # tangential content through ``A = L + C − B`` (the grazing read of the
    # octant walk), ``test_full_field_space_metric_matches_independent_reference``
    # pins the singular metric's population. Stabiliser: see
    # :func:`_make_cart2d_product44`.
    "cart2d_product44_vacuum_2g": lambda: _make_cart2d_product44("vacuum"),
    "cart2d_product44_reflective_2g": lambda: _make_cart2d_product44(
        "reflective",
    ),
    # ── P5: a DECLARED PrescribedInflow no longer poisons the block's
    # transpose. Two partner faces, because the prescribed face alone can
    # never be the reciprocity content:
    #
    #   * ``reflective`` — a deck permutation. Its transpose under
    #     ``|Ω·n|·w_n`` must pair rows of matching weight, so a mis-paired
    #     permutation reds. This is the same partner P5's linearity module
    #     uses, so the two read the same fixture.
    #   * ``white`` — the rank-one Lambertian, whose kernel is BUILT from the
    #     cosine metric. It is the metric-loaded partner, and the `[M]` that
    #     SAYS SO is the WRONG-metric reading **1.351e-01** in
    #     ``test_wrong_trace_metric_breaks_reciprocity``, not the true-metric
    #     residual (1.68e-16) — a small positive residual is exactly what a
    #     metric-BLIND gate produces too.
    #
    # ⚠ Why a partner is MANDATORY and not belt-and-braces: the zero morphism
    # is the most metric-blind object there is (``0ᵀ = 0`` under EVERY metric),
    # so reciprocity on an all-prescribed mesh is satisfied by any metric
    # whatsoever — a provable non-catcher (``vv`` Mode 12). The claim these
    # rows carry is that the prescribed face does not DESTROY a neighbour's
    # genuinely metric-dependent reciprocity, which needs the neighbour.
    #
    # ⚠ These rows assert reciprocity of ``B``, NOT that a white-faced SN solve is a
    # supported configuration. (Until wave 2 the white face was reachable only as a
    # law object, the tag registry refusing it (#189); it is a ``WallCondition`` on
    # a tag now, and the diffuse chain is admitted on a Cartesian face.)
    "slab_declared_prescribed_2g": lambda: _make_slab(
        ng=2, left=_PRESCRIBED_INFLOW,
    ),
    "slab_declared_prescribed_white_2g": lambda: _make_slab(
        ng=2, left=_PRESCRIBED_INFLOW, right=WallCondition.white(),
    ),
}


# ═══════════════════════════════════════════════════════════════════════
# Independent G inner product + random composite (structurally independent
# of the production DirectSumSpace metric — anti-R1).  The oracle trio
# g_bulk_measure / g_trace_cosine_weight / g_inner is SHARED with the
# tests/gates/sn/solve adjoint batteries — single-sourced in
# tests/gates/sn/_test_helpers.py (#276 A4 sweep).
# ═══════════════════════════════════════════════════════════════════════


def _random_composite(
    sn: SNProblem, rng: np.random.Generator,
) -> TimedFullField:
    r"""Random NON-FLAT 2-block composite (bulk + boundary both random).

    B.2d: System A's composite carries no ψ½ block — the reciprocity gates
    below pin the (A,A) block's G-adjoint on the 2-block metric (the walk's
    no-leg surfaces zero-substitute the seed and discard the pullback, i.e.
    the honest ray-decoupled block); the COUPLED reciprocity including
    System B's ``G_sd = V_cell`` gauge is the grid ``.H`` gate
    (``test_psi_half_coupling::TestCoupledBuilder``).
    """
    N, ng = sn.quad.n_ordinates, sn.ng
    per_axis = sn.scheme.spatial_basis_per_axis
    if per_axis > 1:
        # A multi-moment closure (LD): the bulk carries the trailing 2^d
        # spatial-moment axis with RANDOM (non-zero) slope moments — the
        # §4.4 anisotropy audit's requirement (an all-flat suite is blind
        # to a dropped/mis-signed slope row).
        tail_size = per_axis ** sn.ndim
        bulk = AngularFlux(
            values=rng.standard_normal((N, ng, *sn.spatial_shape, tail_size)),
            space=sn.angular_trial_space,
        )
    else:
        bulk = AngularFlux(values=rng.standard_normal((N, ng, *sn.spatial_shape)), space=sn.angular_bulk_space)
    boundary = AngularBoundaryFlux(
        values=rng.standard_normal(int(sn.angular_trace.layout.total_size)),
        space=sn.angular_trace,
    )
    return TimedFullField(
        interior=bulk, boundary=boundary,
        _history=(), history_depth=2,
    )


def _loss_operator(sn: SNProblem, sig_t: np.ndarray):
    r"""The within-group loss ``A = L + C - B`` (the boundary sibling ``-B`` live)."""
    L = StreamingOperator.pose(sn)
    C = MultiplicationOperator.from_mesh(sig_t, sn)
    B = SNBoundaryOperator(sn)
    return StreamingCollisionOperator(L, C) - B  # S2: the atom built explicitly


# ═══════════════════════════════════════════════════════════════════════
# §2 — G-adjoint reciprocity (the defining adjoint property)
# ═══════════════════════════════════════════════════════════════════════


@pytest.mark.foundation
@pytest.mark.catches("ERR-066")
@pytest.mark.parametrize("case", list(_BUILDERS))
@pytest.mark.catches("ERR-130")
@pytest.mark.verifies("spaces-trace-area-green")
def test_g_adjoint_reciprocity_full_block(case):
    r"""``⟨Aψ,φ⟩_G = ⟨ψ, A.H φ⟩_G`` for ``A = L + C - B`` (G = bulk V·w_n ⊕ trace |Ω·n|·w_n·A_f).

    The defining property of the G-adjoint, evaluated with the INDEPENDENT
    ``g_inner`` (anti-R1). Random non-flat ψ, φ on both blocks so the
    partial-current trace metric (which varies across ordinates as
    :math:`|\mu_n|`) is not degenerate.

    The ``cyl_product_2g`` row is the ERR-066 catcher: it activates the
    degenerate pure-azimuthal class every ``level_symmetric`` row nulls by
    rule choice, so a transpose that drops the volumetric branch reds here
    at O(1).

    The two ``cart2d_product44_*`` rows are the multi-D singular-metric rows
    (#493): the octant walk reads the tangential trace slots and annihilates
    the read by an exactly-zero streaming coefficient, and these rows red if
    that coefficient is not zero. They are blind to writes into tangential
    rows and to ERR-040-class misclassification; the stabiliser is stated on
    :func:`_make_cart2d_product44`.
    """
    sn, sig_t = _BUILDERS[case]()
    A = _loss_operator(sn, sig_t)
    if not A.is_adjointable:  # the adjoint must be reachable (carve P4 rewire)
        pytest.fail(f"[{case}] adjoint unreachable: A.is_adjointable is False")

    rng = np.random.default_rng(2026)
    psi = _random_composite(sn, rng)
    phi = _random_composite(sn, rng)

    lhs = g_inner(A.apply(psi), phi, sn)
    rhs = g_inner(psi, A.H.apply(phi), sn)
    rel = abs(lhs - rhs) / (abs(lhs) + abs(rhs) + 1e-300)
    if not rel < 1e-12:
        pytest.fail(
            f"[{case}] G-reciprocity broken: ⟨Aψ,φ⟩_G={lhs:.6e} vs "
            f"⟨ψ,A.Hφ⟩_G={rhs:.6e} (rel={rel:.2e})"
        )


@pytest.mark.foundation
@pytest.mark.parametrize("case", list(_BUILDERS))
@pytest.mark.catches("ERR-130")
def test_full_field_space_metric_matches_independent_reference(case):
    r"""The production composite metric == the independent ``g_inner``.

    Cross-check that ``op.codomain.inner_product`` (the
    :class:`~orpheus.numerics.direct_sum.DirectSumSpace` metric
    built from ``sn.full_field_space``) reproduces the reference built from raw
    ``face_omega_dot_n`` / ``volumes`` — catches a wrong metric *population* (a
    dropped factor, a double-count, a mis-broadcast over the group axis).
    """
    sn, sig_t = _BUILDERS[case]()
    space = sn.full_field_space
    rng = np.random.default_rng(7)
    a = _random_composite(sn, rng)
    b = _random_composite(sn, rng)
    ref = g_inner(a, b, sn)
    prod = pair(space, a, b)
    rel = abs(ref - prod) / (abs(ref) + abs(prod) + 1e-300)
    if not rel < 1e-13:
        pytest.fail(
            f"[{case}] DirectSumSpace.inner_product {prod:.6e} != independent "
            f"reference {ref:.6e} (rel={rel:.2e}) — wrong metric population"
        )


@pytest.mark.foundation
def test_ld_moment_mass_metric_is_load_bearing(monkeypatch):
    r"""#310 C2 ruling 3, the stabiliser proof: a slope-row transpose error
    is VISIBLE to the θ-carrying metric and EXACTLY INVISIBLE to a
    slope-ghost metric.

    Plant a slope-row sign flip in LD's registered batch VJP (the ψ̂
    cotangent negated — the M-R1c slope-row error class) and measure the
    reciprocity defect ``|⟨Aψ,φ⟩_m − ⟨ψ, A.H φ⟩_m|`` under two bulk
    measures:

    * the θ-metric (``V·w_n ⊗ diag(1, θ)``): the mutation moves the defect
      O(1) — the committed reciprocity row has teeth on the slope rows;
    * a slope-GHOST metric (``V·w_n ⊗ diag(1, 0)`` — the L18 ghost-G
      family): the mutated defect equals the unmutated defect EXACTLY —
      the error class sits in the ghost metric's stabiliser (Mode 12), so
      a metric that drops the moment mass is structurally BLIND here.

    The asymmetry IS the proof the moment mass is load-bearing in the
    reciprocity gate (spec §4.2); the metric-FREE value catchers are the
    Euclidean oracles (the SymPy/dense ``AᵀM⁻¹`` gates + G2).
    """
    from orpheus.transport.spatial.linear_discontinuous import (
        LinearDiscontinuous,
    )

    sn, sig_t = _make_ld_slab(ng=2)
    A = _loss_operator(sn, sig_t)
    rng = np.random.default_rng(3104)
    psi = _random_composite(sn, rng)
    phi = _random_composite(sn, rng)

    def _ghost_inner(a, b) -> float:
        # bulk V·w_n ⊗ diag(1, 0) + the TRUE trace metric.
        w_n = np.asarray(sn.quad.weights, dtype=float)
        V = np.asarray(sn.volumes, dtype=float)
        base = (w_n.reshape((w_n.shape[0], 1, 1)) * V[None, None])[..., None]
        ghost = base * np.array([1.0, 0.0])
        bulk = float(np.sum(ghost * a.interior.values * b.interior.values))
        trace = 0.0
        for f_idx, face in enumerate(sn.angular_trace.layout.blocks):
            w_face = g_trace_cosine_weight(sn, f_idx, with_cosine=True)
            af, bf = a.boundary.face_view(face), b.boundary.face_view(face)
            trace += float(np.sum(af * bf * w_face[:, None]))
        return bulk + trace

    def _defect(inner) -> float:
        return abs(inner(A.apply(psi), phi) - inner(psi, A.H.apply(phi)))

    theta_clean = _defect(lambda x, y: g_inner(x, y, sn))
    ghost_clean = _defect(_ghost_inner)

    orig = LinearDiscontinuous.residual_kernel_batch_transpose

    def slope_flipped(self, **kw):
        psi_bar_cot, psi_in_cots = orig(self, **kw)
        psi_bar_cot = psi_bar_cot.copy()
        psi_bar_cot[..., 1] = -psi_bar_cot[..., 1]   # the planted slope flip
        return psi_bar_cot, psi_in_cots

    monkeypatch.setattr(
        LinearDiscontinuous, "residual_kernel_batch_transpose", slope_flipped,
    )
    theta_mut = _defect(lambda x, y: g_inner(x, y, sn))
    ghost_mut = _defect(_ghost_inner)

    scale = abs(float(g_inner(psi, psi, sn)))
    if not theta_mut > 1e-6 * scale:
        pytest.fail(
            f"θ-metric reciprocity did not red on the slope flip "
            f"(defect {theta_mut:.3e}, clean {theta_clean:.3e}) — the "
            "moment-mass metric row has no slope teeth"
        )
    if not np.isclose(ghost_mut, ghost_clean, rtol=0.0, atol=1e-12 * scale):
        pytest.fail(
            f"slope-ghost metric SAW the slope flip (mutated {ghost_mut:.3e} "
            f"vs clean {ghost_clean:.3e}) — the stabiliser asymmetry proof "
            "is broken"
        )


# ═══════════════════════════════════════════════════════════════════════
# §3 — L11 negative control: the |Ω·n| weighting MUST be load-bearing
# ═══════════════════════════════════════════════════════════════════════


@pytest.mark.foundation
@pytest.mark.parametrize(
    "case",
    # slab + sphere break strongly (dense oracle: 6.4e-2 / 8.3e-1); cyl breaks
    # only marginally (1.9e-3) because its single reflective face carries less
    # of the reciprocity residual — so the decisive control lives on slab/sphere.
    #
    # ⭐ P5 added the two declared-prescribed cases, and adding them here is the
    # POINT, not housekeeping. The ``_BUILDERS`` note argues that a prescribed
    # face needs a metric-loaded PARTNER because the zero morphism is
    # metric-blind — an argument about what a positive reading can and cannot
    # prove. Leaving it ungated meant the module asserted the argument in prose
    # and nowhere in a gate. `[M]` wrong-metric relative residual:
    # ``slab_declared_prescribed_2g`` **2.410e-01**, ``…_white_2g``
    # **1.351e-01**, versus ``sphere``'s **1.213e-03** — the two ungated cases
    # fire 100–200× harder than the one that was gated.
    #
    # ⛔ The generalisable half: their TRUE-metric residuals (1.98e-16 /
    # 1.68e-16) were never evidence of metric-loading. A metric-BLIND gate
    # produces exactly the same small positive reading. Only the wrong-metric
    # leg distinguishes them (``vv`` #11 / Mode 12).
    ["slab", "sphere",
     "slab_declared_prescribed_2g", "slab_declared_prescribed_white_2g"],
)
def test_wrong_trace_metric_breaks_reciprocity(case):
    r"""Dropping ``|Ω·n|`` from the trace metric MUST break reciprocity (L11).

    ``A.H`` is built for the TRUE metric ``G``. Evaluating reciprocity under a
    WRONG metric ``G'`` (trace = ``w_n`` only, no ``|Ω·n|``) gives an O(1)
    residual — proving the ``|Ω·n|`` cosine weighting is load-bearing and that
    §2 is not a vacuous (metric-blind) green. Paired positive(§2)+negative(§3)
    per ERR-051 / vv-principles L11.
    """
    sn, sig_t = _BUILDERS[case]()

    # Precondition (anti-dud): the partial-current weight |Ω·n| must genuinely
    # VARY across ordinates on a reflective face, else dropping it is a no-op
    # and the control cannot fire (G-4 latent-dud lesson).
    spreads = [
        float(np.ptp(np.abs(row))) for row in face_omega_dot_n(sn)
    ]
    if not max(spreads) > 0.1:
        pytest.fail(
            f"[{case}] |Ω·n| spread {max(spreads):.3f} too small — the wrong-metric "
            f"control would be a dud (quadrature degeneracy)."
        )

    A = _loss_operator(sn, sig_t)
    rng = np.random.default_rng(2026)
    psi = _random_composite(sn, rng)
    phi = _random_composite(sn, rng)

    AH_phi = A.H.apply(phi)  # built for the TRUE metric G
    lhs_wrong = g_inner(A.apply(psi), phi, sn, with_cosine=False)
    rhs_wrong = g_inner(psi, AH_phi, sn, with_cosine=False)
    rel_wrong = abs(lhs_wrong - rhs_wrong) / (
        abs(lhs_wrong) + abs(rhs_wrong) + 1e-300
    )
    if not rel_wrong > 1e-3:
        pytest.fail(
            f"[{case}] wrong metric (drop |Ω·n|) did NOT break reciprocity "
            f"(rel={rel_wrong:.2e}); the |Ω·n|·w_n weighting is NOT load-bearing — "
            f"§2 proves nothing."
        )


# ═══════════════════════════════════════════════════════════════════════
# §4 — G3: the FULL within-group loss ``(L + C - S - B)`` (Phase 2.5 S0.2)
# ═══════════════════════════════════════════════════════════════════════
#
# S† landed at 15185e5 (#276 A2b / #118) and F† with it, so composite ``.H``
# reachability extends to the full within-group loss. These rows harden the
# adjoint-matvec surface the #280 apply-loop unification (2.5a) rebuilds —
# the pre-carve composite canary (gate-spec §13, S0 row).
#
# Config discipline (vv §0.6): the group-transfer transpose lives in S, so
# the mixtures carry ASYMMETRIC SigS (strong downscatter, weak upscatter —
# symmetric SigS ⟹ S† = S and the gate is blind, the ERR-002 family). The
# 2G rows additionally carry asymmetric P1 blocks + Sig2 ≠ 0 (the n2n arm
# rides S's kernel, scattering_order=1); the 4G rows are P0-only (the pure
# group-axis trap at width 4). Heterogeneous 2-material meshes; slab +
# sphere (the curvilinear trace metric is the non-degenerate one).
#
# Mode-12 honesty: a POSING-sign mutation (+S for −S) is INVISIBLE to
# reciprocity BY CONSTRUCTION — ⟨Aψ,φ⟩_G = ⟨ψ,A.Hφ⟩_G holds for whatever A
# was posed, so this gate is NEVER credited against posing errors (those
# are pinned by the solver-level k anchors). The S-specific tooth here is
# the transpose-drop (S wired where Sᵀ belongs inside .H) — O(1) under
# asymmetric SigS.

_P0_2G_A = np.array([[0.38, 0.10], [0.05, 0.90]])
_P1_2G_A = np.array([[0.02, 0.01], [0.00, 0.04]])
_P0_2G_B = np.array([[0.55, 0.03], [0.12, 0.40]])
_P1_2G_B = np.array([[0.06, 0.02], [0.01, 0.03]])

# 4G [g_from, g_to]: strong downscatter above the diagonal, weak upscatter
# below — strongly non-normal group transfer at width 4.
_P0_4G_A = np.array(
    [
        [0.30, 0.15, 0.05, 0.01],
        [0.01, 0.35, 0.20, 0.04],
        [0.00, 0.02, 0.40, 0.25],
        [0.00, 0.00, 0.01, 0.50],
    ]
)
_P0_4G_B = np.array(
    [
        [0.45, 0.08, 0.02, 0.00],
        [0.03, 0.28, 0.30, 0.02],
        [0.01, 0.01, 0.35, 0.18],
        [0.00, 0.02, 0.03, 0.42],
    ]
)


def _mix_2g(p0: np.ndarray, p1: np.ndarray, sig2: np.ndarray):
    m = make_mixture(
        sig_t=np.array([0.5, 1.0]), sig_c=np.array([0.01, 0.02]),
        sig_f=np.array([0.0, 0.0]), nu=np.array([0.0, 0.0]),
        chi=np.zeros(2), sig_s=p0,
    )
    m = replace(m, SigS=[csr_matrix(p0), csr_matrix(p1)], Sig2=[csr_matrix(sig2)])
    return m


def _mix_4g(p0: np.ndarray):
    ng = 4
    return make_mixture(
        sig_t=np.array([0.6, 0.9, 1.1, 1.4]), sig_c=np.full(ng, 0.02),
        sig_f=np.zeros(ng), nu=np.zeros(ng), chi=np.zeros(ng), sig_s=p0,
    )


def _full_loss_case(
    coord: CoordSystem, ng: int,
    left=MirrorDeck(),
):
    r"""Het 2-material mesh + the full loss ``A = (L + C) - S - A_BA - B``.

    ``S`` is the PRODUCTION scattering operator off a real :class:`SNSolver`
    (never a re-implementation); σ_t comes off the same material field the
    solver consumes (one source).

    **Campaign step 4c (THE LIFT) — the A_BA reciprocity leaf.** On a
    seed-carrying mesh (the sphere, R12a) the within-group loss carries the
    bulk→ray coupling ``A_BA = RadialCharacteristicEmission`` (``S`` is now pure
    bulk). Its ``.H`` sums the ``w·K_isoᵀ(Reconstructionᵀ χ_seed)`` bulk pullback
    the S-adjoint used to carry inline — WITHOUT this leaf the composite ``.H`` is
    mathematically WRONG on a carrying mesh (a silent-correctness landmine). A
    **present-zero** seed hides the loss (``Reconstructionᵀ(0) = 0``), but
    ``_random_composite`` seeds a NONZERO ψ½ block, so the sphere rows are a real
    composite-level catcher of an ``A_BA.apply_transpose`` corruption
    (``test_tooth_a_ba_transpose_drop_reds``). Seedless meshes (slab) have no ray
    coupling, so the leaf is absent there (``RadialCharacteristicEmission`` rejects
    a seedless mesh).

    NOTE (R2): reciprocity ``⟨Aψ,φ⟩_G = ⟨ψ, A.Hφ⟩_G`` holds for WHATEVER A is
    posed, so it cannot catch a *deleted* A_BA leaf (A.apply and A.H drop it
    consistently) — the DELETED-leaf catcher is L4-S (the driver-routing sentinel
    in ``test_psi_half_coupling``); this leaf makes the gate test the CORRECT
    complete loss and catches an A_BA transpose that is present-but-wrong.
    """
    quad = Quadrature.gauss_legendre(4)
    breakpoints, mat_ids = (0.0, 0.25, 0.75, 1.0), (0, 1, 0)
    rules = (
        CellsByCount.uniform_width(1),
        CellsByCount.uniform_width(2),
        CellsByCount.uniform_width(1),
    )
    conditions: dict[int, WallCondition] = {}
    if coord is CoordSystem.CARTESIAN:
        (role_left, role_right), conditions = _declared_faces(left, MirrorDeck())
        geom = StructuredGeometry.slab(
            breakpoints, mat_ids, left=role_left, right=role_right,
        )
    else:
        # A solid sphere/cylinder has ONE true face, so there is no partner to
        # carry the reciprocity content — a ``left`` law would sit at the centre, which is
        # not a boundary at all. The P5 declared cases are Cartesian only.
        #
        # ⛔ REFUSE rather than silently drop. Accepting a ``left`` here and
        # ignoring it would hand back a mesh with NO declaration and a
        # permanently-green row — a silently-inert declaration, which is
        # precisely the pre-P2′ defect this whole campaign exists to close.
        # Reproducing it inside the campaign's own gates would be the joke that
        # writes itself. A comment is not a guard; this is.
        if left != MirrorDeck():
            raise ValueError(
                f"_full_loss_case: {coord.name} has one true face, so "
                f"left={left!r} has nowhere to go and would be silently "
                f"dropped. Declare on the outer face, or use a Cartesian case."
            )
        # A curved body's reflecting face is a response (rule R2): the tag 0, declared the unit specular wall.
        geom = StructuredGeometry.uniform_boundary(
            coord, breakpoints, mat_ids, 0,
        )
        conditions = {0: WallCondition.specular(1.0)}
    mesh = Mesher(geom).partition(rules).mesh
    if ng == 2:
        mixtures = {
            0: _mix_2g(_P0_2G_A, _P1_2G_A, np.array([[0.0, 0.03], [0.01, 0.0]])),
            1: _mix_2g(_P0_2G_B, _P1_2G_B, np.array([[0.0, 0.02], [0.02, 0.0]])),
        }
        order = 1
    else:
        mixtures = {0: _mix_4g(_P0_4G_A), 1: _mix_4g(_P0_4G_B)}
        order = 0
    sn = SNProblem(mesh, quad, mixtures, scattering_order=order, boundary_conditions=conditions)
    S = SNSolver(sn).problem.system.factors.scattering
    sig_t = np.asarray(
        CrossSectionField.total_of(sn.mat_xs).values, dtype=float
    )
    # B.2d: this is System A's (A,A) block ``L + C − S − B_a`` on the honest
    # 2-block composite — the coupling blocks (A_AB/A_BA/B_b) live on the
    # coupled grid, whose full block ``.H`` reciprocity is G-c2.5
    # (``test_psi_half_coupling::TestCoupledBuilder``); a FullField-summable
    # fused spelling is unrepresentable since the eviction.
    A = StreamingCollisionOperator(
        StreamingOperator.pose(sn),
        MultiplicationOperator.from_mesh(sig_t, sn),
    ) - S - SNBoundaryOperator(sn)
    return sn, A, S


def _full_loss_case_cart2d():
    r"""cart2d-DD full loss ``A = (L+C) − S − B`` (#310 C4 — the multi-D row).

    The 2-D sibling of :func:`_full_loss_case`: the SAME het 2-material
    P0/P1 mixtures on a reflective NON-SQUARE box (nx=4 ≠ ny=5), so S
    carries live asymmetric group transfer and the trace metric is the
    4-face ``|Ω·n|·w_n·A_f``.  ``scattering_order=0`` — the S† content here is
    the group-transfer transpose composing through ``OperatorSum.H`` on
    the multi-D walk; the anisotropic-order composition rows stay with the
    1-D full-loss cases.
    """
    from orpheus.mesh import Mesh2D

    mesh = Mesh2D(
        edges_x=np.linspace(0.0, 2.0, 5),
        edges_y=np.linspace(0.0, 3.0, 6),
        mat_map=np.array([[0, 1, 1, 0, 0], [1, 0, 0, 1, 0],
                          [0, 0, 1, 0, 1], [1, 0, 0, 0, 1]]),
        face_roles={
            Face(0, -1): MirrorDeck(),
            Face(0, +1): MirrorDeck(),
            Face(1, -1): MirrorDeck(),
            Face(1, +1): MirrorDeck(),
        },
    )
    mixtures = {
        0: _mix_2g(_P0_2G_A, _P1_2G_A, np.array([[0.0, 0.03], [0.01, 0.0]])),
        1: _mix_2g(_P0_2G_B, _P1_2G_B, np.array([[0.0, 0.02], [0.02, 0.0]])),
    }
    sn = SNProblem(mesh, Quadrature.level_symmetric(4), mixtures, scattering_order=0, boundary_conditions=conditions_for(mesh, _CONDITIONS))
    S = SNSolver(sn).problem.system.factors.scattering
    sig_t = np.asarray(
        CrossSectionField.total_of(sn.mat_xs).values, dtype=float
    )
    A = StreamingCollisionOperator(
        StreamingOperator.pose(sn),
        MultiplicationOperator.from_mesh(sig_t, sn),
    ) - S - SNBoundaryOperator(sn)
    return sn, A, S


_FULL_LOSS_BUILDERS = {
    "slab_2g": lambda: _full_loss_case(CoordSystem.CARTESIAN, 2),
    "sphere_2g": lambda: _full_loss_case(CoordSystem.SPHERICAL, 2),
    "slab_4g": lambda: _full_loss_case(CoordSystem.CARTESIAN, 4),
    "sphere_4g": lambda: _full_loss_case(CoordSystem.SPHERICAL, 4),
    "cart2d_2g": _full_loss_case_cart2d,
    # P5 — the SAME widening claim one tier up: with ``S`` in the sum, the
    # composite ``.H`` must still exist and still be reciprocal on a mesh whose
    # ``xmin`` declares a prescribed inflow. Reflective partner (see the
    # ``_BUILDERS`` note on why a partner is mandatory).
    "slab_declared_prescribed_2g": lambda: _full_loss_case(
        CoordSystem.CARTESIAN, 2, left=_PRESCRIBED_INFLOW,
    ),
}


def _one_hot_group_composite(
    sn: SNProblem, rng: np.random.Generator, g: int,
) -> TimedFullField:
    r"""A composite supported ONLY in group ``g`` (bulk random, trace zero).

    The S group-transfer transpose lives in the BULK group axis (S is
    trace-silent), so the one-hot bulk isolates the g-restricted residual;
    the trace blocks are group-diagonal and fully covered by the random-φ
    row above.
    """
    N, ng = sn.quad.n_ordinates, sn.ng
    bulk_vals = np.zeros((N, ng, *sn.spatial_shape))
    bulk_vals[:, g] = rng.standard_normal((N, *sn.spatial_shape))
    boundary = AngularBoundaryFlux(
        values=np.zeros(int(sn.angular_trace.layout.total_size)),
        space=sn.angular_trace,
    )
    return TimedFullField(
        interior=AngularFlux(values=bulk_vals, space=sn.angular_bulk_space),
        boundary=boundary,
        _history=(), history_depth=2,
    )


@pytest.mark.foundation
@pytest.mark.parametrize("case", list(_FULL_LOSS_BUILDERS))
@pytest.mark.catches("ERR-130")
@pytest.mark.verifies("spaces-trace-area-green")
def test_full_loss_g_adjoint_reciprocity(case):
    r"""``⟨Aψ,φ⟩_G = ⟨ψ, A.H φ⟩_G`` for the FULL loss ``A = (L+C) - S - B``.

    The composite claim (beyond the leaf-level Euclidean S† gates in
    ``test_scattering_adjoint``): S† COMPOSES into the full-loss G-adjoint
    through ``OperatorSum.H`` WITH the block metric.
    """
    sn, A, _ = _FULL_LOSS_BUILDERS[case]()
    if not A.is_adjointable:
        pytest.fail(
            f"[{case}] full-loss adjoint unreachable — S†/F† landed (#276), "
            f"so the a∧b chain must propagate is_adjointable."
        )
    rng = np.random.default_rng(20260704)
    psi = _random_composite(sn, rng)
    phi = _random_composite(sn, rng)
    lhs = g_inner(A.apply(psi), phi, sn)
    rhs = g_inner(psi, A.H.apply(phi), sn)
    rel = abs(lhs - rhs) / (abs(lhs) + abs(rhs) + 1e-300)
    if not rel < 1e-12:
        pytest.fail(
            f"[{case}] full-loss G-reciprocity broken: ⟨Aψ,φ⟩_G={lhs:.6e} vs "
            f"⟨ψ,A.Hφ⟩_G={rhs:.6e} (rel={rel:.2e})"
        )


@pytest.mark.foundation
@pytest.mark.parametrize("case", list(_FULL_LOSS_BUILDERS))
@pytest.mark.catches("ERR-130")
def test_full_loss_reciprocity_per_group_one_hot(case):
    r"""Per-group rows (vv L27): ``φ_g`` one-hot in each group ``g``.

    A g'→g group-transfer transpose swap shows in the g-restricted residual
    — the weight-summed scalar of the random-φ row could partially mask it
    (anti-pattern #8's group-axis sibling).
    """
    sn, A, _ = _FULL_LOSS_BUILDERS[case]()
    rng = np.random.default_rng(97)
    psi = _random_composite(sn, rng)
    for g in range(sn.ng):
        phi_g = _one_hot_group_composite(sn, rng, g)
        lhs = g_inner(A.apply(psi), phi_g, sn)
        rhs = g_inner(psi, A.H.apply(phi_g), sn)
        rel = abs(lhs - rhs) / (abs(lhs) + abs(rhs) + 1e-300)
        if not rel < 1e-12:
            pytest.fail(
                f"[{case}] per-group reciprocity broken in group {g}: "
                f"lhs={lhs:.6e} rhs={rhs:.6e} (rel={rel:.2e}) — a "
                f"group-transfer transpose defect restricted to g={g}."
            )


@pytest.mark.foundation
def test_tooth_s_transpose_drop_reds(monkeypatch):
    r"""TOOTH: wiring S (not Sᵀ) into the adjoint breaks full-loss
    reciprocity O(1) under asymmetric SigS — the gate SEES the
    group-transfer transpose. In-process monkeypatch; ``-O``-safe."""
    sn, A, S = _FULL_LOSS_BUILDERS["slab_2g"]()
    monkeypatch.setattr(
        type(S), "apply_transpose", lambda self, chi: self.apply(chi),
    )
    rng = np.random.default_rng(11)
    psi = _random_composite(sn, rng)
    phi = _random_composite(sn, rng)
    lhs = g_inner(A.apply(psi), phi, sn)
    rhs = g_inner(psi, A.H.apply(phi), sn)
    rel = abs(lhs - rhs) / (abs(lhs) + abs(rhs) + 1e-300)
    if not rel > 1e-6:
        pytest.fail(
            f"transpose-drop mutation NOT caught (rel={rel:.2e}) — the "
            f"full-loss gate is blind to the S group-transfer transpose; "
            f"check the mixture asymmetry has not degraded."
        )


# ``test_tooth_a_ba_transpose_drop_reds`` RETIRED at B.2d d2 with its
# mechanism: the FullField-summable fused spelling (the FusedRayEmissionGain
# shim leaf inside ``_full_loss_case``) is unrepresentable on the 2-block
# composite. The A_BA-transpose corruption catcher is the BLOCK-level
# reciprocity tooth ``test_psi_half_coupling::TestCoupledLift.
# test_L1_adj_pullback_catcher_has_teeth`` (the direct nonzero-χ Euclidean
# fwd↔adj cross-check on the operator itself).




# ═══════════════════════════════════════════════════════════════════════
# §5 — G2: the tangential trace slots are a zero direct summand of the loss
# (#493)
#
# The reciprocity rows above see only the block ``A[range(G), ker(G)]`` of
# the loss, so on the singular metric of ``product(4, 4)`` they are blind to
# everything the loss does on the tangential rows themselves: a write into a
# tangential row, and a tangential ordinate misclassified as inflow or
# outflow. This gate pins the OBJECT instead of the functional: on the
# tangential slots ``K`` the production loss is zero from both sides, bitwise.
# ═══════════════════════════════════════════════════════════════════════


def _balanced_2g_mixtures() -> dict:
    r"""Two 2-group mixtures: asymmetric P0 and P1 scatter, (n,2n), fission.

    Material 0 is fissile; material 1 is not. Both carry up- and
    down-scatter and an (n,2n) transfer, so ``S`` and ``N_2n`` are live and
    non-symmetric in the loss. ``σ_t`` is COMPUTED from the removal identity
    and the identity is asserted (``Mixture.assert_balanced``), so the
    fixture is a consistent mixture, not only a nonzero one.
    """
    specs = {
        0: dict(
            sig_c=np.array([0.25, 0.65]), sig_f=np.array([0.05, 0.30]),
            nu=np.array([2.4, 2.4]), chi=np.array([1.0, 0.0]),
            sig_s=np.array([[0.30, 0.20], [0.05, 0.60]]),
            sig_s1=np.array([[0.06, 0.02], [0.00, 0.10]]),
            sig_2=np.array([[0.0, 0.02], [0.01, 0.0]]),
        ),
        1: dict(
            sig_c=np.array([0.02, 0.10]), sig_f=np.zeros(2),
            nu=np.zeros(2), chi=np.zeros(2),
            sig_s=np.array([[0.40, 0.18], [0.01, 1.89]]),
            sig_s1=np.array([[0.10, 0.03], [0.00, 0.40]]),
            sig_2=np.array([[0.0, 0.01], [0.0, 0.0]]),
        ),
    }
    mixtures = {}
    for mat_id, s in specs.items():
        sig_t = (
            s["sig_c"] + s["sig_f"]
            + s["sig_s"].sum(axis=1) + s["sig_2"].sum(axis=1)
        )
        mixture = make_mixture(sig_t=sig_t, **s)
        mixture.assert_balanced()
        mixtures[mat_id] = mixture
    return mixtures


def _tangential_kernel_mask(sn: SNProblem) -> np.ndarray:
    r"""The kernel of the composite metric, from RAW data.

    Over the flat composite ``[bulk.ravel(), trace]``: a bulk slot never
    (its weight ``V·w_n`` is positive); a trace slot iff its ordinate's
    ``Ω·n`` on that face is EXACTLY ``0.0``. Face rows of ``face_omega_dot_n``
    follow the order of the trace's labels.
    """
    n_bulk = sn.quad.n_ordinates * sn.ng * int(np.prod(sn.spatial_shape))
    trace_space = sn.angular_trace
    omega_dot_n = face_omega_dot_n(sn)
    trace = np.zeros(int(trace_space.n_coordinates), dtype=bool)
    for row, face in enumerate(trace_space.summand_labels):
        on_face = np.zeros(trace_space.summand(face).shape, dtype=bool)
        on_face[omega_dot_n[row] == 0.0] = True
        trace[trace_space.slice_of(face)] = on_face.ravel()
    return np.concatenate([np.zeros(n_bulk, dtype=bool), trace])


def _zero_composite(sn: SNProblem) -> TimedFullField:
    return TimedFullField(
        interior=AngularFlux(
            values=np.zeros((sn.quad.n_ordinates, sn.ng, *sn.spatial_shape)),
            space=sn.angular_bulk_space,
        ),
        boundary=AngularBoundaryFlux(
            values=np.zeros(int(sn.angular_trace.layout.total_size)),
            space=sn.angular_trace,
        ),
        _history=(), history_depth=2,
    )


@pytest.mark.foundation
@pytest.mark.verifies("dd-null-counting-law")
@pytest.mark.parametrize("bc", ["vacuum", "reflective"])
def test_tangential_trace_slots_are_a_zero_summand_of_the_loss(bc):
    r"""On the tangential trace slots ``K`` the loss is zero from both sides.

    ``A = (L + C) − S − N_2n − B_a``, the production loss off
    ``sn.system.factors``, on the ``product(4, 4)`` box of
    :func:`_cart2d_product44_problem` with the consistent 2-group mixtures of
    :func:`_balanced_2g_mixtures` (P1 scatter, (n,2n) live). ``K`` is the set
    of trace slots whose ordinate grazes the face, ``Ω·n == 0.0`` exactly,
    which is the zero set of the trace metric. Three legs, all BITWISE:

    1. ``A e_t == 0`` for every ``t ∈ K``, exhaustively: every tangential unit
       vector is in ``ker A``. This is the ``+ #{tangential trace DOFs}``
       term of :eq:`dd-null-counting-law` as vectors, where the
       T + R test in ``test_loss_nullspace_reflective_box`` pins its count.
       It is the leg that sees the mechanism of #493: the multi-D octant walk
       READS the tangential slot (a grazing ordinate rides the ``+1``
       direction and takes its inflow from the whole lower-face slot) and the
       read is annihilated only because the streaming coefficient
       :math:`|\mu_a|/\Delta_a` is exactly ``0.0``.
    2. ``(A x)[K] == 0`` for 20 random ``x``: the loss writes nothing into a
       tangential row.
    3. ``(Aᵀ y)[K] == 0`` for 20 random ``y``: the same fact as leg 1 read
       through the production transpose walk.

    Together: the tangential slots are a direct summand on which ``A`` is
    zero, ``A P_K = 0 = P_K A``.

    **Preconditions, asserted first.** ``|K| = 224`` (8 of the 16 ordinates
    graze every face: ``2 groups × 8 × (4 + 4 + 3 + 3)`` face cells), which
    is non-vacuity: a rule whose grazing cosines were only round-off zeros
    would empty ``K`` and pass every leg. ``K`` is counted a second way from
    the quadrature's own cosines, and ``K`` equals the zero set of the
    PRODUCTION metric (``RieszLowerOperator`` of the all-ones composite), so the
    gate's ``K`` is the kernel the adjoint actually projects.

    **What reds it** (in-process mutations, ``python -O``, `[M]` 2026-09-22):
    a grazing streaming coefficient ``δ · max g`` down to ``δ = 1e-13``
    (below the reciprocity rows' floor near ``1e-10``); a tangential ordinate
    classified as inflow or as outflow under vacuum (the ERR-040 class; under
    reflective the deck pairing refuses it at construction); a linear write
    from a bulk slot into a tangential row. The reciprocity rows are blind to
    the last three. **Stabiliser:** this gate reads only the ``K`` rows and
    columns, so it says nothing about the transport content on the range
    block; that is the reciprocity rows' job.
    """
    sn = _cart2d_product44_problem(
        bc, _balanced_2g_mixtures(), scattering_order=1,
    )
    factors = sn.system.factors
    A = (
        factors.streaming_collision - factors.scattering - factors.n2n
        - factors.boundary
    )
    template = _zero_composite(sn)
    kernel = _tangential_kernel_mask(sn)
    n = kernel.size

    # ── preconditions ────────────────────────────────────────────────
    nx, ny = sn.spatial_shape
    grazing_x = int(np.sum(np.asarray(sn.quad.mu_x) == 0.0))
    grazing_y = int(np.sum(np.asarray(sn.quad.mu_y) == 0.0))
    from_quadrature = sn.ng * (2 * grazing_x * ny + 2 * grazing_y * nx)
    if not (int(kernel.sum()) == from_quadrature == 224):
        pytest.fail(
            f"[{bc}] precondition: |K| from Ω·n == 0.0 is {int(kernel.sum())}, "
            f"from the quadrature's cosines {from_quadrature}, expected 224 "
            f"— the fixture no longer has exact grazing cosines, and every "
            f"leg below would be vacuous"
        )
    ones = TimedFullField.from_flat(np.ones(n), template)
    metric_zero_set = (
        RieszLowerOperator(sn.full_field_space).apply(ones).to_flat() == 0.0
    )
    if not np.array_equal(kernel, metric_zero_set):
        pytest.fail(
            f"[{bc}] precondition: the tangential mask ({int(kernel.sum())} "
            f"slots) is not the production metric's zero set "
            f"({int(metric_zero_set.sum())} slots)"
        )

    def apply_flat(op_apply, flat: np.ndarray) -> np.ndarray:
        return op_apply(TimedFullField.from_flat(flat, template)).to_flat()

    # ── leg 1: every tangential unit vector is in ker A ──────────────
    worst, worst_slot = 0.0, -1
    for t in np.flatnonzero(kernel):
        unit = np.zeros(n)
        unit[t] = 1.0
        column = np.max(np.abs(apply_flat(A.apply, unit)))
        if column > worst:
            worst, worst_slot = float(column), int(t)
    if worst != 0.0:
        pytest.fail(
            f"[{bc}] A e_t != 0 for a tangential slot: max|A e_t| = "
            f"{worst:.3e} at flat slot {worst_slot} — the loss reads a "
            f"grazing trace slot into a nonzero row (a streaming coefficient "
            f"that is not exactly 0, or a tangential ordinate in a selector)"
        )

    # ── legs 2 and 3: no tangential row, forward or transpose ────────
    for seed in range(20):
        rng = np.random.default_rng(seed)
        x = rng.standard_normal(n)
        y = rng.standard_normal(n)
        forward_rows = apply_flat(A.apply, x)[kernel]
        transpose_rows = apply_flat(A.apply_transpose, y)[kernel]
        if np.any(forward_rows != 0.0):
            pytest.fail(
                f"[{bc}] seed {seed}: (A x)[K] != 0, max "
                f"{np.max(np.abs(forward_rows)):.3e} — the loss WRITES into "
                f"a tangential row"
            )
        if np.any(transpose_rows != 0.0):
            pytest.fail(
                f"[{bc}] seed {seed}: (Aᵀ y)[K] != 0, max "
                f"{np.max(np.abs(transpose_rows)):.3e} — the transpose walk "
                f"writes into a tangential row"
            )
