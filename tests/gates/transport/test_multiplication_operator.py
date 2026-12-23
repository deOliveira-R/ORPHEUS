r"""Foundation / L0 tests for :class:`MultiplicationOperator` (#257 S3b).

The §5.7 promotion ``M[f]`` of a
:class:`~orpheus.transport.fields.cross_section_field.CrossSectionField`
to a diagonal :class:`~orpheus.numerics.operator.LinearOperator`. Two
test families:

1. **Broadcast oracle** — the generalised N-D
   :class:`~orpheus.numerics.elementary_operators.DiagonalOperator` engine on the
   σ_t leading-ordinate form reduces EXACTLY to the legacy
   ``sigma[None] * psi`` at the VALUES level. The discriminating regime
   is a 2-D mesh carrier ``(N_ord, ng, nx, ny)`` with **nx ≠ ny** and
   **ng = 2** — the only shape where a transposed broadcast axis would
   mis-scale rather than silently agree (variable-swap failure mode #2).
   Primary assertion :func:`numpy.testing.assert_array_equal` (it IS the
   same operation); a ``nulp=1`` fallback is documented only against a
   future re-association (per the test-architect spec, gate item 1).

2. **Multiplier-algebra law-suite** (the intrinsic-properties directive)
   — the laws that make "a coefficient IS a diagonal operator" literally
   true: :math:`M[1]=I`, :math:`M[0]=0` (codomain-aware: collision's zero
   is a SOURCE, not a flux), linearity :math:`M[af+bg]=aM[f]+bM[g]`
   (tested on ≥2G ASYMMETRIC HETEROGENEOUS coefficients — anti-pattern
   #3/#4: a 1G / homogeneous coefficient is blind here), self-adjointness
   :math:`M[f]^*=M[f]`, the spectrum law
   :math:`\mathrm{spec}(M[f])=\mathrm{ess\,range}(f)` (``is_invertible``
   iff ``min|f|>0``), and the homomorphism :math:`M[f]M[g]=M[fg]` tested at
   the VALUES level via the numerics engine on the raw product array
   (``σ·σ'`` has units ``cm⁻²``, so the homomorphism is a numerics-engine
   property — built directly, NOT as a ``CrossSectionField``).

The resolvent-assembly leg (``L + M[σ] → StreamingCollisionOperator``, the
sweep/matvec matching the legacy resolvent and the analytical
``k_∞ = νΣf/Σa`` / streaming-equilibrium references) is verified by the
EXISTING structurally-independent gates that stay green:
``tests/gates/sn/verification/analytical/test_kinf_homogeneous.py`` and
``tests/gates/sn/operators/test_streaming_collision_operator.py`` (the
``test_si_carve_recovers_analytical_kinf`` + the
``..._recovers_q_over_sigma_composite`` streaming-equilibrium leg). This
file adds an L0 bare-engine streaming-equilibrium values check so the
broadcast itself is pinned without a full solve.

``foundation`` — software invariants (the multiplier-algebra laws), not
a theory-page equation claim.

References
----------

* ``.claude/plans/issue_257_coefficient_field_promotion.md`` — S3b.
* ``.claude/agent-memory/test-architect/issue_257_s3_multiplication_operator_verification.md``
  — the 5 gate verdicts + failure-mode exposure.
* Grand Report v3 §5.5–5.7 (the operator promotion).

Layer DAG Phase 4 (2026-11-01): the file builds material meshes and spells each space it reads from the raw
constructors of orpheus.transport.phase_spaces (the SN problem's and the diffusion mesh's cached mints are those
constructors on the problem's own ingredients, gated in
tests/gates/sn/mesh/test_the_mints_are_the_raw_constructors.py and
tests/gates/diffusion/test_scalar_trace_is_the_raw_constructor.py).
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from orpheus.geometry import CoordSystem, Domain
from orpheus.mesh import CellsByCount, Mesh2D, Mesher
from orpheus.numerics.assembled_operator import assemble
from orpheus.numerics.elementary_operators import DiagonalOperator
from orpheus.numerics.operator import (
    IdentityOperator,
    IncompatibleOperatorComposition,
    NotInvertible,
    OperatorSum,
)
from orpheus.numerics.quadrature import Quadrature
from orpheus.transport.mesh.material_mesh import MaterialMesh
from orpheus.transport.spatial import DiamondDifference, LinearDiscontinuous
from tests.gates.transport._phase_space_cases import angular_full_field_space
from orpheus.numerics.direct_sum import DirectSumSpace
from orpheus.mesh import CellEdges
from orpheus.geometry.deck import MirrorDeck
from orpheus.transport.fields.angular_flux import AngularFlux
from orpheus.transport.fields.angular_boundary_flux import AngularBoundaryFlux
from orpheus.transport.fields.cross_section_field import CrossSectionField
from orpheus.transport.fields.scalar_flux import ScalarFlux
from orpheus.transport.operators.multiplication_operator import MultiplicationOperator
from orpheus.transport.fields import AngularSourceSink
from orpheus.transport.timed_full_field import TimedFullField
from tests.gates.transport._materials import placeholder_materials
from tests.gates.transport._phase_space_cases import posing_quadrature, posing_scheme
from tests.gates.transport._phase_space_cases import slab_mesh
from orpheus.numerics.factor import Kind, Variance
from orpheus.numerics.axis import VarianceChart
from orpheus.geometry.face import Face


pytestmark = pytest.mark.foundation


# vv Mode-8: the canonical ORPHEUS invocation is ``python -O``, which
# strips bare ``assert`` to a NO-OP. These structural gates (isinstance /
# capability-set / membership) MUST fire under -O, so they route through
# ``pytest.fail`` (a function call) rather than a bare ``assert`` (a
# false-green tripwire under -O).
def _require(condition: bool, message: str) -> None:
    """A -O-firing assertion (NOT a bare ``assert``)."""
    if not condition:
        pytest.fail(message)


# ═══════════════════════════════════════════════════════════════════════
# Fixtures — a 1-D slab and the discriminating 2-D nx≠ny carrier.
# ═══════════════════════════════════════════════════════════════════════


def _cartesian_2d_mesh(nx: int = 5, ny: int = 3, ng: int = 2) -> MaterialMesh:
    """The discriminating regime: nx ≠ ny, ng = 2.

    A transposed broadcast axis (the N-D generalisation's NEW risk —
    variable-swap mode #2) mis-scales or raises ONLY when the carrier
    has ≥2 complement axes of DIFFERENT sizes. nx ≠ ny + ng = 2 makes a
    wrong ``broadcast_axes`` observable; a square mesh would silently
    agree.
    """
    mesh = Mesh2D(
        edges_x=np.linspace(0.0, 2.0, nx + 1),
        edges_y=np.linspace(0.0, 1.0, ny + 1),
        mat_map=np.zeros((nx, ny), dtype=int),
        coord=CoordSystem.CARTESIAN,
        face_roles={
            Face(0, -1): 0,
            Face(0, +1): 0,
            Face(1, -1): 0,
            Face(1, +1): 0,
        },
    )
    return MaterialMesh(mesh, placeholder_materials(ng=ng))


def _random_state(problem: MaterialMesh, ng: int = 2, seed: int = 42) -> TimedFullField:
    """Random :class:`TimedFullField` whose bulk has shape ``(N, ng, *spatial)``."""
    ffs_problem = angular_full_field_space(problem, posing_quadrature(problem), posing_scheme(problem))
    rng = np.random.default_rng(seed)
    N = posing_quadrature(problem).n_ordinates
    state = TimedFullField.zeros(interior=AngularFlux, boundary=AngularBoundaryFlux, space=ffs_problem)
    return replace(
        state,
        interior=replace(
            state.interior,
            values=rng.standard_normal((N, ng, *problem.spatial_shape)),
        ),
    )


def _positive_sigma(problem: MaterialMesh, ng: int = 2, seed: int = 11) -> np.ndarray:
    """Heterogeneous positive σ ``(ng, *spatial)``, bounded away from 0."""
    rng = np.random.default_rng(seed)
    return 0.3 + 0.5 * rng.random((ng, *problem.spatial_shape))


def _multiplier(
    problem: MaterialMesh, sigma: np.ndarray, *, plain: bool = False,
) -> MultiplicationOperator:
    """``M[σ]`` from a raw ndarray (wrapped into a CrossSectionField),
    bound as production binds it — the mesh's composite, both ends — or,
    with ``plain=True``, on the scalar ``bulk_space`` (the bare-array
    binding the homogeneous / diffusion outer loops feed; CS4c step 5:
    the ends select the body, so the bare arm is the PLAIN binding's)."""
    ffs_problem = angular_full_field_space(problem, posing_quadrature(problem), posing_scheme(problem))
    space = problem.bulk_space if plain else ffs_problem
    return MultiplicationOperator(
        coefficient=CrossSectionField(values=sigma, space=problem.bulk_space),
        domain=space, codomain=space,
    )


# ═══════════════════════════════════════════════════════════════════════
# 1. Broadcast oracle — the generalised engine ≡ legacy sigma[None]*psi.
# ═══════════════════════════════════════════════════════════════════════


class TestBroadcastOracle:
    """The σ_t leading-ordinate broadcast reduces EXACTLY to ``σ[None]·ψ``."""

    def test_2d_nxneqny_engine_equals_legacy_broadcast(self):
        """nx≠ny, ng=2: the engine result IS ``sigma[None] * psi`` at VALUES level.

        The discriminating regime for axis-ordering bugs (variable-swap
        mode #2). ``assert_array_equal`` is the PRIMARY gate — both forms
        are ``expand_dims`` on the leading axis, so they are the SAME
        operation (0 ULP expected, reduction_depth = 1 pure
        broadcast-multiply). A ``nulp=1`` fallback would be documented
        only against a future re-association; none exists today.
        """
        sn = _cartesian_2d_mesh(nx=5, ny=3, ng=2)
        sigma = _positive_sigma(sn, ng=2, seed=101)
        psi = _random_state(sn, ng=2, seed=202)

        M = _multiplier(sn, sigma)
        engine_result = M.apply(psi).interior.values
        legacy_result = sigma[None] * psi.interior.values

        np.testing.assert_array_equal(engine_result, legacy_result)

    def test_2d_codomain_is_source_not_flux(self):
        """The codomain of ``M[σ]`` is a SOURCE (collision rate), not a flux."""
        sn = _cartesian_2d_mesh(nx=5, ny=3, ng=2)
        M = _multiplier(sn, _positive_sigma(sn, ng=2, seed=303))
        out = M.apply(_random_state(sn, ng=2, seed=404))
        _require(
            isinstance(out.interior, AngularSourceSink),
            f"M[σ].apply codomain bulk must be AngularSourceSink (a SOURCE), "
            f"got {type(out.interior).__name__}",
        )
        # Multiplier has no face-trace action → boundary is implicit zero.
        np.testing.assert_array_equal(out.boundary.values, 0.0)

    def test_solve_codomain_returns_to_flux(self):
        """``M[σ]^{-1} q = q/σ`` returns a flux (inverse of flux→source)."""
        sn = _cartesian_2d_mesh(nx=5, ny=3, ng=2)
        sigma = _positive_sigma(sn, ng=2, seed=505)
        q = _random_state(sn, ng=2, seed=606)
        M = _multiplier(sn, sigma)
        out = M.solve(q)
        _require(
            isinstance(out.interior, AngularFlux),
            f"M[σ].solve codomain bulk must be AngularFlux (a flux), "
            f"got {type(out.interior).__name__}",
        )
        np.testing.assert_array_equal(out.interior.values, q.interior.values / sigma[None])

    def test_round_trip_solve_apply_identity(self):
        """``solve(apply(ψ)) == ψ`` for a coefficient bounded away from 0."""
        sn = _cartesian_2d_mesh(nx=5, ny=3, ng=2)
        sigma = _positive_sigma(sn, ng=2, seed=707)
        psi = _random_state(sn, ng=2, seed=808)
        M = _multiplier(sn, sigma)
        round_trip = M.solve(M.apply(psi))
        np.testing.assert_allclose(
            round_trip.interior.values, psi.interior.values, rtol=1e-14, atol=1e-15,
        )


# ═══════════════════════════════════════════════════════════════════════
# 2. The multiplier-algebra law-suite (intrinsic-properties directive).
# ═══════════════════════════════════════════════════════════════════════


class TestMultiplierAlgebraLaws:
    r"""The §5.7 embedding ``M : L^∞ → B(L²)`` is a faithful unital
    *-homomorphism onto the diagonal subalgebra.
    """

    def test_M_one_is_identity(self):
        r""":math:`M[1] = I` — the constant-one coefficient acts as the identity."""
        sn = _cartesian_2d_mesh(nx=5, ny=3, ng=2)
        ones = np.ones((2, *sn.spatial_shape))
        M1 = _multiplier(sn, ones)
        psi = _random_state(sn, ng=2, seed=909)
        I = IdentityOperator()
        # On the VALUES level (the engine domain): M[1]·x == I·x == x.
        np.testing.assert_array_equal(
            M1.apply(psi).interior.values, I.apply(psi.interior.values),
        )

    def test_M_zero_is_codomain_aware_zero_operator(self):
        r""":math:`M[0] = 0` — the zero coefficient acts as the zero map.

        Codomain-aware: collision's zero is a *zero SOURCE*, not a zero
        flux (M[f] is a ROLE-mapping bound multiplier, so its zero is the
        codomain's — unlike the endomorphic pointwise
        :class:`ZeroOperator`, whose echo is its own space's zero). The
        structurally-independent reference is the zero AngularSourceSink
        composite, hand-assembled.
        """
        sn = _cartesian_2d_mesh(nx=5, ny=3, ng=2)
        zeros = np.zeros((2, *sn.spatial_shape))
        M0 = _multiplier(sn, zeros)
        psi = _random_state(sn, ng=2, seed=111)

        out = M0.apply(psi)
        # The zero coefficient maps every flux to the zero SOURCE.
        _require(
            isinstance(out.interior, AngularSourceSink),
            f"M[0].apply codomain bulk must be AngularSourceSink (a zero "
            f"SOURCE, not a zero flux), got {type(out.interior).__name__}",
        )
        np.testing.assert_array_equal(out.interior.values, 0.0)

        # Structurally-independent reference: the zero source-composite
        # built directly from psi (the codomain's zero, hand-assembled —
        # the pre-S4-amendment spelling routed this through ZeroOperator's
        # retired codomain_zero hook, which added nothing the direct
        # construction does not state).
        zero_source = replace(
            psi,
            interior=AngularSourceSink(
                values=np.zeros_like(psi.interior.values),
                space=psi.interior.space,
            ),
        )
        np.testing.assert_array_equal(
            out.interior.values, zero_source.interior.values,
        )
        # M[0] is NOT invertible — its spectrum is {0}.
        _require(
            not M0.is_invertible,
            "M[0] must NOT be invertible (spectrum is {0})",
        )

    def test_linearity_M_af_plus_bg(self):
        r""":math:`M[a f + b g] = a\,M[f] + b\,M[g]` on ≥2G asymmetric het.

        The coefficient fields ``f``, ``g`` are 2-group HETEROGENEOUS and
        per-group ASYMMETRIC (NOT 1G / homogeneous — anti-pattern #3/#4,
        which would null the group/spatial structure). Verified at the
        VALUES level: the promotion is a linear map on the coefficient
        vector space.
        """
        sn = _cartesian_2d_mesh(nx=5, ny=3, ng=2)
        f = _positive_sigma(sn, ng=2, seed=131)
        g = _positive_sigma(sn, ng=2, seed=141)
        # Asymmetry between the two groups (so a g0↔g1 swap is observable).
        f[1] *= 2.5
        g[0] *= 0.4
        a, b = 1.7, -0.6

        psi = _random_state(sn, ng=2, seed=151)
        M_combo = _multiplier(sn, a * f + b * g)
        M_f = _multiplier(sn, f)
        M_g = _multiplier(sn, g)

        lhs = M_combo.apply(psi).interior.values
        # a·M[f]·ψ + b·M[g]·ψ at the values level.
        rhs = (
            a * M_f.apply(psi).interior.values
            + b * M_g.apply(psi).interior.values
        )
        np.testing.assert_allclose(lhs, rhs, rtol=1e-14, atol=1e-15)

    def test_self_adjoint_M_H_equals_M(self):
        r""":math:`M[f]^* = M[f]` — a real coefficient is self-adjoint.

        ``apply_transpose == apply`` BIT-EXACTLY (the representation
        transpose applies no metric). ``.H`` equals the forward action to
        ULP, not to the bit: since CS4c step 2 the ends are mandatory, so
        the adjoint's Riesz legs genuinely EXECUTE the composite metric
        roundtrip :math:`G^{+}(f\odot(G\,x))` — analytically the
        identity (a diagonal coefficient commutes with a diagonal
        metric), numerically a multiply–divide round trip (`[M]` at the
        flip: max 4.5e-16 relative, 46 % of entries off by 1 ULP). The
        pre-flip bit-identity was a property of the ANONYMOUS mint
        skipping the metrics entirely — a claim about a spelling that no
        longer exists, not about the law.
        """
        sn = _cartesian_2d_mesh(nx=5, ny=3, ng=2)
        M = _multiplier(sn, _positive_sigma(sn, ng=2, seed=161))
        psi = _random_state(sn, ng=2, seed=171)

        forward = M.apply(psi).interior.values
        np.testing.assert_array_equal(
            M.apply_transpose(psi).interior.values, forward,
        )
        # .H action == forward through the executed metric roundtrip: the
        # commuting law, at the roundtrip's honest ULP cost.
        np.testing.assert_array_almost_equal_nulp(
            M.H.apply(psi).interior.values, forward, nulp=4,
        )

    def test_spectrum_invertible_iff_min_abs_positive(self):
        r""":math:`\mathrm{spec}(M[f]) = \mathrm{ess\,range}(f)`.

        ``is_invertible`` iff ``min|f| > 0``. A coefficient with a zero
        entry has 0 in its spectrum → the inverse axis REVOKED (solve
        raises NotInvertible), while apply still works.
        """
        sn = _cartesian_2d_mesh(nx=5, ny=3, ng=2)
        psi = _random_state(sn, ng=2, seed=181)

        # Bounded away from 0 → invertible (and always adjointable).
        pos = _positive_sigma(sn, ng=2, seed=191)
        M_pos = _multiplier(sn, pos)
        _require(
            M_pos.is_invertible and M_pos.is_adjointable,
            "min|f|>0 must advertise both structural axes",
        )

        # A single zero entry → 0 in the spectrum → invertibility revoked.
        with_zero = pos.copy()
        with_zero[1, 2, 1] = 0.0
        M_zero = _multiplier(sn, with_zero)
        _require(
            M_zero.is_adjointable and not M_zero.is_invertible,
            "a coefficient with a zero entry must revoke invertibility "
            "(and keep the self-adjoint transpose)",
        )
        with pytest.raises(NotInvertible):
            M_zero.solve(psi)
        # apply still works (the multiplier is defined; only the inverse
        # is undefined at the zero).
        np.testing.assert_array_equal(
            M_zero.apply(psi).interior.values, with_zero[None] * psi.interior.values,
        )

    def test_homomorphism_M_f_compose_M_g_equals_M_fg(self):
        r""":math:`M[f]\,M[g] = M[f\,g]` at the VALUES level.

        The composition of two multipliers is the multiplier of the
        product. Tested via the numerics engine on the raw arrays — the
        product ``σ·σ'`` has units ``cm⁻²`` (NOT a cross section), so the
        homomorphism is a property of the engine, built directly on the
        product array (NOT a ``CrossSectionField``, which would mis-state
        the units). The composite carrier round-trips through
        AngularSourceSink between the two applies, so the engine product
        is the structurally-independent reference.
        """
        sn = _cartesian_2d_mesh(nx=5, ny=3, ng=2)
        f = _positive_sigma(sn, ng=2, seed=211)
        g = _positive_sigma(sn, ng=2, seed=221)
        f[1] *= 1.9  # 2G asymmetry.
        psi = _random_state(sn, ng=2, seed=231)

        # M[f] ∘ M[g] applied via the two engines (values level), each
        # minted on the angular-flux domain, constant over the ordinate.
        domain = psi.interior.space.shape
        eng_g = DiagonalOperator(g, shape=domain, spans=(1, 2, 3))
        eng_f = DiagonalOperator(f, shape=domain, spans=(1, 2, 3))
        composed = eng_f.apply(eng_g.apply(psi.interior.values))

        # M[f·g] — the engine on the raw product array (units cm⁻², so
        # NOT a CrossSectionField; the homomorphism is a numerics fact).
        eng_fg = DiagonalOperator(f * g, shape=domain, spans=(1, 2, 3))
        product = eng_fg.apply(psi.interior.values)

        np.testing.assert_allclose(composed, product, rtol=1e-14, atol=1e-15)


# ═══════════════════════════════════════════════════════════════════════
# 3. L0 streaming-equilibrium — the bare-engine values check.
#
# The full resolvent-assembly leg (L + M[σ] → StreamingCollisionOperator, sweep
# matching kinf / streaming-equilibrium) is the EXISTING gate set that
# stays green:
#   tests/gates/sn/verification/analytical/test_kinf_homogeneous.py
#   tests/gates/sn/operators/test_streaming_collision_operator.py::
#     TestStreamingCollisionSolveBridgeRegression::{test_si_carve_recovers_analytical_kinf,
#       test_fixed_source_homogeneous_reflective_recovers_q_over_sigma_composite}
# This pins the BARE multiplier algebra without a solve.
# ═══════════════════════════════════════════════════════════════════════


class TestStreamingEquilibriumValuesLeg:
    r"""On a flat-σ collision-only balance ``C ψ = Q``, ``ψ = Q/σ``.

    A degenerate streaming-equilibrium check at the multiplier level: with
    no streaming term the within-group balance is purely ``M[σ_t]ψ = Q``,
    whose solution is ``ψ = M[σ_t]^{-1}Q = Q/σ_t``. This is the L0 leg
    that the bare engine is correct; the full ``φ = Q/(Σ_t(1−c))``
    streaming-equilibrium with scattering is the StreamingCollisionOperator gate.
    """

    def test_collision_only_balance_recovers_q_over_sigma(self):
        sn = slab_mesh(nx=4, ng=2)
        sigma_t = 0.8 * np.ones((2, *sn.spatial_shape))  # flat Σ_t.
        Q = _random_state(sn, ng=2, seed=241)
        M = _multiplier(sn, sigma_t)
        psi = M.solve(Q)
        # M[σ_t]·ψ == Q (the balance is satisfied).
        np.testing.assert_allclose(
            M.apply(psi).interior.values, Q.interior.values, rtol=1e-14, atol=1e-15,
        )
        # And ψ == Q/σ_t explicitly.
        np.testing.assert_array_equal(
            psi.interior.values, Q.interior.values / sigma_t[None],
        )


# ═══════════════════════════════════════════════════════════════════════
# 3. #261 — the composition-guard space metadata.
#
# The gap the collapse of ``CollisionOperator`` folded UP into the base:
# a multiplier may carry the optional composite ``FunctionSpace`` and so
# JOIN the W-D ``OperatorSum`` composition guard (``L + C``). The retired
# subclass added NOTHING the base lacked once the base gained ``space`` —
# these gates pin that the base now does the job (the collapse's premise).
# ═══════════════════════════════════════════════════════════════════════


class TestSpaceMetadataAndGuardJoin:
    """``space`` → ``domain``/``codomain`` → the multiplier joins the guard."""

    def test_space_anonymous_construction_refuses(self):
        """No ends → NO OPERATOR (CS4c step 2): the pre-CS4c mesh-free
        default (``domain``/``codomain`` = ``None``, guard skipping) is
        retired — the ends are mandatory kw-only, so the anonymous mint
        is a ``TypeError`` at the signature. Local twin of the ledger's
        R2-C row."""
        sn = slab_mesh()
        sigma = _positive_sigma(sn)
        with pytest.raises(TypeError, match="domain|codomain"):
            MultiplicationOperator(  # type: ignore[call-arg]
                coefficient=CrossSectionField(
                    values=sigma, space=sn.bulk_space,
                ),
            )

    def test_space_threads_to_domain_and_codomain(self):
        """A supplied ``space`` is reported as BOTH ``domain`` AND ``codomain``
        — the multiplier is space-endomorphic (flux block → source block, same
        shape), so ``codomain == domain``."""
        sn = slab_mesh()
        ffs_sn = angular_full_field_space(sn, posing_quadrature(sn), posing_scheme(sn))
        space = ffs_sn
        M = MultiplicationOperator(
            coefficient=CrossSectionField(values=_positive_sigma(sn), space=sn.bulk_space),
            domain=space, codomain=space,
        )
        _require(M.domain is space, "domain must be the supplied space")
        _require(M.codomain is space, "codomain must equal domain (endomorphic)")


    def test_matching_spaces_compose(self):
        """Two multipliers on the SAME space compose into an ``OperatorSum``
        (the guard VALIDATES — equal domains AND codomains)."""
        sn = slab_mesh()
        ffs_sn = angular_full_field_space(sn, posing_quadrature(sn), posing_scheme(sn))
        space = ffs_sn
        a = MultiplicationOperator(
            coefficient=CrossSectionField(values=_positive_sigma(sn, seed=1), space=sn.bulk_space),
            domain=space, codomain=space,
        )
        b = MultiplicationOperator(
            coefficient=CrossSectionField(values=_positive_sigma(sn, seed=2), space=sn.bulk_space),
            domain=space, codomain=space,
        )
        _require(
            isinstance(a + b, OperatorSum),
            "matching-space multipliers must compose into an OperatorSum",
        )

    def test_mismatched_spaces_red_the_guard(self):
        """Two multipliers on DIFFERENT spaces RED the ``OperatorSum``
        composition guard — the gap-fill's whole purpose. A formerly
        ``None``-spaced ``CollisionOperator`` skipped this check; the
        space-carrying ``MultiplicationOperator`` no longer can mis-compose
        silently."""
        sn_a = slab_mesh(nx=4)
        ffs_sn_a = angular_full_field_space(sn_a, posing_quadrature(sn_a), posing_scheme(sn_a))
        sn_b = slab_mesh(nx=6)  # distinct spatial shape → distinct full_field_space
        a = MultiplicationOperator(
            coefficient=CrossSectionField(values=_positive_sigma(sn_a), space=sn_a.bulk_space),
            domain=ffs_sn_a, codomain=ffs_sn_a,
        )
        b = MultiplicationOperator(
            coefficient=CrossSectionField(values=_positive_sigma(sn_b), space=sn_b.bulk_space),
            domain=angular_full_field_space(sn_b, posing_quadrature(sn_b), posing_scheme(sn_b)), codomain=angular_full_field_space(sn_b, posing_quadrature(sn_b), posing_scheme(sn_b)),
        )
        with pytest.raises(IncompatibleOperatorComposition):
            _ = a + b


# ═══════════════════════════════════════════════════════════════════════
# 4. The meshless bare-ndarray apply arm (#276 — homogeneous C − K_iso).
#
# The singledispatch arm that lets ``M[σ]`` act on a bare ``(ng, *spatial)``
# group block (NO ordinate axis, NO mesh), so the collision operator
# composes on a mesh-free MaterialMesh and realizes as a dense matrix via
# apply-to-basis-vectors. The load-bearing gate is CROSS-ARM CONSISTENCY:
# the bare arm must agree with the validated FullField-engine arm per
# ordinate (structurally independent — raw ``coeff*x`` vs the engine's
# leading-axis broadcast). The single-cell homogeneous config is
# axis-/group-blind, so these gates run on the discriminating 2-D nx≠ny
# carrier (a wrong axis or a group-drop is observable here, NOT meshless).
# ═══════════════════════════════════════════════════════════════════════


class TestMeshlessBareArm:
    """``M[σ].apply(bare (ng,*spatial))`` — the meshless diagonal multiply."""

    @staticmethod
    def _asym_sigma(ng: int, nx: int, ny: int) -> np.ndarray:
        """Deterministic σ asymmetric across groups AND the two unequal
        spatial axes — a group-drop or an x↔y swap is observable."""
        return (
            np.arange(1, 1 + ng * nx * ny, dtype=float).reshape(ng, nx, ny)
        ) * 0.1

    def test_bare_arm_is_sigma_times_x(self):
        r""":math:`M[\sigma]\,\phi = \sigma \odot \phi` on a bare ``(ng,*spatial)``
        — the PLAIN binding's body (CS4c step 5: a composite-bound multiplier
        refuses the bare array; the bare arm is the plain binding's).

        The explicit ``out.shape == sigma.shape`` is load-bearing:
        ``assert_array_equal`` BROADCASTS, so a spurious leading axis (the
        engine-style ``(1,ng,nx,ny)`` mutation) would pass the value compare
        — only the shape gate reds it.
        """
        sn = _cartesian_2d_mesh(nx=5, ny=3, ng=2)
        sigma = self._asym_sigma(2, 5, 3)
        x = np.random.default_rng(0).uniform(0.1, 1.0, size=(2, 5, 3))
        C = _multiplier(sn, sigma, plain=True)

        out = C.apply(x)
        _require(
            out.shape == sigma.shape,
            f"bare apply must return (ng,*spatial)={sigma.shape}, got {out.shape}",
        )
        np.testing.assert_array_equal(out, sigma * x)

    def test_cross_arm_consistency_bare_equals_fullfield_per_ordinate(self):
        r"""The bare arm equals the FullField-engine arm on EVERY ordinate.

        The load-bearing structurally-independent pin: feed the SAME block
        ``x`` to the bare arm AND broadcast it across all N ordinates into a
        :class:`FullField`; the bare result must equal the FullField bulk at
        every ordinate. The two arms reach the value by DIFFERENT code paths
        (raw ``coeff*x`` vs the ``DiagonalOperator`` leading-axis broadcast),
        so a wrong axis / broadcast in the new arm reds against the validated
        206-caller engine path.
        """
        sn = _cartesian_2d_mesh(nx=5, ny=3, ng=2)
        ffs_sn = angular_full_field_space(sn, posing_quadrature(sn), posing_scheme(sn))
        sigma = self._asym_sigma(2, 5, 3)
        x = np.random.default_rng(1).uniform(0.1, 1.0, size=(2, 5, 3))
        # Two BINDINGS of one coefficient (CS4c step 5): the plain one runs
        # the bare body, the composite one the lifted body — the same engine.
        C_plain = _multiplier(sn, sigma, plain=True)
        C = _multiplier(sn, sigma)

        N = posing_quadrature(sn).n_ordinates
        bulk_vals = np.broadcast_to(x[None], (N, 2, 5, 3)).copy()
        state = TimedFullField.zeros(
            interior=AngularFlux, boundary=AngularBoundaryFlux, space=ffs_sn,
        )
        psi_bcast = replace(state, interior=replace(state.interior, values=bulk_vals))

        bare_out = C_plain.apply(x)
        ff_out = C.apply(psi_bcast).interior.values
        _require(
            bare_out.shape == (2, 5, 3),
            f"bare apply shape must be (ng,nx,ny)=(2,5,3), got {bare_out.shape}",
        )
        for n in range(N):
            np.testing.assert_array_equal(bare_out, ff_out[n])

    def test_bare_arm_is_self_adjoint(self):
        r""":math:`M[\sigma]^* = M[\sigma]` on a bare block (real coefficient)."""
        sn = _cartesian_2d_mesh(nx=5, ny=3, ng=2)
        C = _multiplier(sn, self._asym_sigma(2, 5, 3), plain=True)
        x = np.random.default_rng(2).uniform(0.1, 1.0, size=(2, 5, 3))
        np.testing.assert_array_equal(C.apply_transpose(x), C.apply(x))

    def test_dispatch_raises_on_unsupported_type(self):
        """The ends select the carrier (CS4c step 5): on BOTH bindings an
        alien object is a ``TypeError`` naming the operator; the composite
        binding also refuses a bare array and a typed bulk member (its
        operand is the ``FullField``), and the plain binding the composite.
        The plain binding ADMITS a typed member of its end, by content
        (the user's ruling D1, 2026-10-30): the same values as the bare call.
        """
        sn = _cartesian_2d_mesh(nx=5, ny=3, ng=2)
        ffs_sn = angular_full_field_space(sn, posing_quadrature(sn), posing_scheme(sn))
        sigma = self._asym_sigma(2, 5, 3)
        for C in (_multiplier(sn, sigma), _multiplier(sn, sigma, plain=True)):
            with pytest.raises(TypeError, match="MultiplicationOperator"):
                C.apply(object())  # pyright: ignore[reportArgumentType, reportCallIssue]  (the refusal under test)
        with pytest.raises(TypeError, match="MultiplicationOperator"):
            _multiplier(sn, sigma).apply(ScalarFlux(values=sigma, space=sn.bulk_space))
        plain = _multiplier(sn, sigma, plain=True)
        np.testing.assert_array_equal(
            np.asarray(plain.apply(ScalarFlux(values=sigma, space=sn.bulk_space))), plain.apply(sigma.copy()),
        )
        with pytest.raises(TypeError, match="FullField"):
            _multiplier(sn, sigma).apply(sigma.copy())
        with pytest.raises(TypeError, match="BulkLift"):
            _multiplier(sn, sigma, plain=True).apply(
                TimedFullField.zeros(
                    interior=AngularFlux, boundary=AngularBoundaryFlux,
                    space=ffs_sn,
                ),
            )


class TestInverseOperatorFace:
    """#226 taxonomy step 1 (§12.1/§12.4): the typed ``.inverse()`` face."""

    @pytest.mark.foundation
    def test_inverse_apply_is_solve_bit_identical_and_involutive(self):
        """``M.inverse().apply ≡ M.solve`` bit-id (delegation, not a
        reciprocal-field twin) + I1 round-trip on the bulk values +
        ``(M⁻¹)⁻¹ is M`` by object identity."""
        mesh = slab_mesh()
        sigma = _positive_sigma(mesh)
        M = _multiplier(mesh, sigma)
        psi = _random_state(mesh)
        q = M.apply(psi)  # a genuine source-typed rhs
        inv = M.inverse()
        np.testing.assert_array_equal(
            inv.apply(q).interior.values, M.solve(q).interior.values,
            err_msg="M.inverse().apply is not M.solve bit-identically",
        )
        np.testing.assert_array_almost_equal_nulp(  # I1: M⁻¹(M ψ) = ψ
            inv.apply(q).interior.values, np.asarray(psi.interior.values), nulp=2
        )
        assert inv.inverse() is M  # (M⁻¹)⁻¹ — object identity

    @pytest.mark.foundation
    def test_singular_coefficient_inverse_raises(self):
        """NEGATIVE (§12.4): a TRUE-zero entry (spectrum law) refuses."""
        mesh = slab_mesh()
        sigma = _positive_sigma(mesh).copy()
        sigma[0, 0] = 0.0
        with pytest.raises(NotInvertible, match="zero"):
            _multiplier(mesh, sigma).inverse()


# ═══════════════════════════════════════════════════════════════════════
# G-C1 — the tier-2 classmethod is provably the ctor (vv#28 closure)
# ═══════════════════════════════════════════════════════════════════════


class TestTierTwoEquivalence:
    """Every extract-and-mint classmethod owes ``classmethod-built ≡
    ctor-built`` on the same inputs (the CS4c three-tier discipline §3),
    so the exact-ctor fixtures upstream provably represent production —
    vv#28's simple-ctor-vs-composite-factory blindness, closed for C."""

    def test_from_mesh_equals_the_exact_ctor(self):
        """``from_mesh(σ, mesh, space=ffs)`` ≡ ``MultiplicationOperator(cf,
        domain=ffs, codomain=ffs)`` — same ends BY IDENTITY (the sugar threads
        the space it is handed), same coefficient array, bit-identical action
        on the same probe. The default-space arm (a method problem's cached
        ``full_field_space``) is ``tests/gates/sn/operators/test_multiplication_operator_on_the_problem.py``'s."""
        sn = slab_mesh()
        ffs_sn = angular_full_field_space(sn, posing_quadrature(sn), posing_scheme(sn))
        sigma = _positive_sigma(sn)
        via_classmethod = MultiplicationOperator.from_mesh(sigma, sn, space=ffs_sn)
        via_ctor = MultiplicationOperator(
            coefficient=CrossSectionField(values=sigma, space=sn.bulk_space),
            domain=ffs_sn,
            codomain=ffs_sn,
        )
        _require(
            via_classmethod.domain is via_ctor.domain
            and via_classmethod.codomain is via_ctor.codomain,
            "the sugar must thread the SAME space object the ctor was "
            "handed (identity, not mere equality)",
        )
        np.testing.assert_array_equal(
            via_classmethod.coefficient.values, via_ctor.coefficient.values,
        )
        psi = _random_state(sn, ng=2, seed=211)
        np.testing.assert_array_equal(
            np.asarray(via_classmethod.apply(psi).interior.values),
            np.asarray(via_ctor.apply(psi).interior.values),
        )

    def test_from_mesh_refuses_a_spaceless_mesh(self):
        """The sugar's resolution chain bottoming out is a REFUSAL, not an
        unbound operator (the tier-2 face of R2): a mesh carrying neither
        ``full_field_space`` nor ``bulk_space`` cannot supply the ends."""

        class _Meshless:
            pass

        sn = slab_mesh()
        cf = CrossSectionField(
            values=_positive_sigma(sn), space=sn.bulk_space,
        )  # typed coefficient: the WRAP arm needs no mesh, so the
        # resolution chain is what this probe actually reaches.
        with pytest.raises(TypeError, match="neither"):
            MultiplicationOperator.from_mesh(cf, _Meshless())


# ── The four meshes of TestTheCoefficientBroadcastsOverTheAxesItDoesNotSpan (from the SN reciprocity file's builders) ──


def _group_sigma(spatial_shape: tuple[int, ...], space_factor, ng: int = 2, sigma: float = 0.5) -> np.ndarray:
    """A group- (and, with ``space_factor``, space-) varying sigma ``(ng, *spatial)``."""
    return np.stack([sigma * (1.0 + 0.5 * g) * np.broadcast_to(space_factor, spatial_shape) for g in range(ng)], axis=0)


def _ld_slab_case():
    """LD slab, NON-UNIFORM h, group- and space-varying sigma (#310 C2)."""
    edges = np.array([0.0, 0.17, 0.45, 0.62, 1.0])
    geometry = Domain.slab((0.0, 1.0), (0,), left=MirrorDeck(), right=MirrorDeck())
    mesh = MaterialMesh(Mesher(geometry).partition(CellEdges(edges)).mesh, placeholder_materials(ng=2))
    nx = mesh.spatial_shape[0]
    return mesh, Quadrature.gauss_legendre(4), LinearDiscontinuous(), _group_sigma(mesh.spatial_shape, 1.0 + 0.3 * np.arange(nx) / nx)


def _ld_2d_case():
    """LD 2-D Cartesian, NONSQUARE and NON-UNIFORM h, het sigma (#310 C5)."""
    mesh2d = Mesh2D(
        edges_x=np.array([0.0, 0.17, 0.45, 0.62, 1.0]), edges_y=np.array([0.0, 0.33, 0.8, 1.4]),
        mat_map=np.zeros((4, 3), dtype=int), face_roles={f: MirrorDeck() for f in (Face(0, -1), Face(0, +1), Face(1, -1), Face(1, +1))},
    )
    mesh = MaterialMesh(mesh2d, placeholder_materials(ng=2))
    nx, ny = mesh.spatial_shape
    factor = 1.0 + 0.3 * (np.arange(nx)[:, None] + 2.0 * np.arange(ny)[None, :]) / (nx + ny)
    return mesh, Quadrature.level_symmetric(2), LinearDiscontinuous(), _group_sigma(mesh.spatial_shape, factor)


def _dd_slab_case():
    """DD slab, 4 equal cells, group-varying sigma."""
    geometry = Domain.slab((0.0, 1.0), (0,), left=MirrorDeck(), right=MirrorDeck())
    mesh = MaterialMesh(Mesher(geometry).partition(CellsByCount.uniform_width(4)).mesh, placeholder_materials(ng=2))
    return mesh, Quadrature.gauss_legendre(4), DiamondDifference(), _group_sigma(mesh.spatial_shape, 1.0)


def _dd_cart2d_case():
    """DD 2-D Cartesian, reflective NONSQUARE (5 x 7 on 2 x 3), group-varying sigma."""
    mesh2d = Mesh2D(
        edges_x=np.linspace(0.0, 2.0, 6), edges_y=np.linspace(0.0, 3.0, 8), mat_map=np.zeros((5, 7), dtype=int),
        coord=CoordSystem.CARTESIAN, face_roles={f: MirrorDeck() for f in (Face(0, -1), Face(0, +1), Face(1, -1), Face(1, +1))},
    )
    mesh = MaterialMesh(mesh2d, placeholder_materials(ng=2))
    return mesh, Quadrature.level_symmetric(4), DiamondDifference(), _group_sigma(mesh.spatial_shape, 1.0)


def _random_composite(ffs: DirectSumSpace, rng: np.random.Generator) -> TimedFullField:
    """A random NON-FLAT 2-block state on ``ffs`` (bulk, with an LD bulk's slope moments, and trace both random)."""
    interior, trace = ffs.summand("bulk"), ffs.summand("trace")
    if not (isinstance(trace, DirectSumSpace) and all("angular" in face.labels for _, face in trace.summands)):
        pytest.fail(f"the SN full-field space's trace is {type(trace).__name__}, not a direct sum of face summands over an angular factor")
    return TimedFullField(
        interior=AngularFlux(values=rng.standard_normal(interior.shape), space=interior),
        boundary=AngularBoundaryFlux(values=rng.standard_normal(trace.shape), space=trace),
        _history=(), history_depth=2,
    )


# The LD rows catch ERR-119 (σ broadcast over the leading ordinate axis only);
# the DD rows are its controls, green under the re-dropped bug, so they carry
# no marker.
# The LD rows catch ERR-119 (each reds under the leading-axis-only broadcast);
# the DD rows are the controls (green under it). They are separate test
# functions because the catches marker must be a DECORATOR for the graph to
# read it (a pytest.param mark is invisible to the error index).
_LD_CASES = ("ld_slab_2g", "ld_2d_2g")
_DD_CASES = ("dd_slab_2g", "dd_cart2d_2g")


class TestTheCoefficientBroadcastsOverTheAxesItDoesNotSpan:
    r"""``M[σ]`` is constant over every bulk axis σ does not span (S2, 2026-10-20).

    A cross section spans the energy and spatial axes, so on a
    linear-discontinuous bulk ``(N, ng, *spatial, n_moments)`` the multiply
    is :math:`(σψ)_{n,g,\mathbf c,k} = σ_{g,\mathbf c}\,ψ_{n,g,\mathbf c,k}`:
    the cell-constant σ multiplies each spatial moment alike. Until S2 the
    engine broadcast over the LEADING ordinate axis only, so ``M[σ]`` refused
    an LD carrier outright (``DiagonalOperator(broadcast_axes=(0,)) expects a
    rank-4 coefficient for a 5-D carrier``). Nothing reached it while ``L + C``
    fused into the sweep atom, whose own walk applies σ; once ``+`` stopped
    fusing (numerics_untangling.md ruling 52) the plain ``L + C`` applies C by
    itself. The DD rows are the controls: their bulk has no moment axis. The
    rows comparing the plain ``L + C`` with the SN sweep atom are
    ``tests/gates/sn/operators/test_multiplication_operator_on_the_problem.py``'s
    (same class name) since layer DAG Phase 4.
    """

    @staticmethod
    def _cases():
        """``case -> (material mesh, quadrature, closure, sigma)``: the four meshes of the SN reciprocity file's
        ``_make_*`` builders (layer DAG Phase 4: the same edges, rules and sigma fields, posed as material meshes; the
        spaces are the raw constructors')."""
        return {
            "ld_slab_2g": _ld_slab_case, "ld_2d_2g": _ld_2d_case,
            "dd_slab_2g": _dd_slab_case, "dd_cart2d_2g": _dd_cart2d_case,
        }

    @pytest.mark.catches("ERR-119")
    @pytest.mark.parametrize("case", _LD_CASES)
    def test_the_multiply_is_sigma_expanded_on_the_ordinate_and_moment_axes(self, case):
        """The LD rows of :meth:`_multiply_is_sigma_expanded`."""
        self._multiply_is_sigma_expanded(case)

    @pytest.mark.parametrize("case", _DD_CASES)
    def test_the_multiply_is_sigma_expanded_on_the_ordinate_axis_dd_control(self, case):
        """The DD controls of :meth:`_multiply_is_sigma_expanded`."""
        self._multiply_is_sigma_expanded(case)

    def _multiply_is_sigma_expanded(self, case):
        """``M[σ]ψ`` equals σ expanded BY HAND on the ordinate axis (and the
        trailing moment axis of an LD bulk) times ψ, bit for bit. Mutation:
        broadcast σ over the leading axis only, and the LD rows refuse."""
        mesh, quadrature, scheme, sig = self._cases()[case]()
        ffs = angular_full_field_space(mesh, quadrature, scheme)
        C = MultiplicationOperator.from_mesh(sig, mesh, space=ffs)
        psi = _random_composite(ffs, np.random.default_rng(2026))
        values = np.asarray(psi.interior.values)
        has_moment_axis = values.ndim == sig.ndim + 2
        expanded = sig[None, ..., None] if has_moment_axis else sig[None]
        assert has_moment_axis == case.startswith("ld"), "the fixture is not the shape it names"
        np.testing.assert_array_equal(
            np.asarray(C.apply(psi).interior.values), expanded * values,
        )


    @pytest.mark.catches("ERR-119")
    def test_the_assembled_diagonal_reads_the_same_broadcast(self):
        """The LD row of :meth:`_assembled_diagonal_reads_the_same_broadcast`."""
        self._assembled_diagonal_reads_the_same_broadcast("ld_slab_2g")

    def test_the_assembled_diagonal_reads_the_same_broadcast_dd_control(self):
        """The DD control of :meth:`_assembled_diagonal_reads_the_same_broadcast`."""
        self._assembled_diagonal_reads_the_same_broadcast("dd_cart2d_2g")

    def _assembled_diagonal_reads_the_same_broadcast(self, case):
        """``assemble(M[σ])`` emits σ expanded on the SAME axes the engine
        multiplies on, so the assembled bulk block reproduces ``apply``'s bulk
        bit for bit (the trace rows are the multiplier's zero)."""
        mesh, quadrature, scheme, sig = self._cases()[case]()
        ffs = angular_full_field_space(mesh, quadrature, scheme)
        C = MultiplicationOperator.from_mesh(sig, mesh, space=ffs)
        psi = _random_composite(ffs, np.random.default_rng(11))
        bulk = np.asarray(psi.interior.values)
        n_bulk = bulk.size
        matrix = assemble(C).matrix.tocsr()[:n_bulk, :n_bulk]
        np.testing.assert_array_equal(
            (matrix @ bulk.ravel()).reshape(bulk.shape),
            np.asarray(C.apply(psi).interior.values),
        )

    def test_a_direct_sum_that_is_not_the_full_field_is_refused(self):
        """A domain that is a direct sum but not the full field (bulk, trace) has no tensor bulk whose axes σ spans, so the
        multiplier refuses it rather than guess a position (the user's ruling, 2026-10-20). Positive control beside it: the
        same values on the axis-built bulk construct."""
        from orpheus.numerics.direct_sum import DirectSumSpace

        sn = slab_mesh()
        sigma = _positive_sigma(sn)
        cf = CrossSectionField(values=sigma, space=sn.bulk_space)
        MultiplicationOperator(coefficient=cf, domain=sn.bulk_space, codomain=sn.bulk_space)
        not_the_full_field = DirectSumSpace.of_pairs((("x", sn.bulk_space), ("y", sn.bulk_space)))
        with pytest.raises(TypeError, match="is a direct sum that is not the full field"):
            MultiplicationOperator(coefficient=cf, domain=not_the_full_field, codomain=not_the_full_field)


# ── moved here by the layer DAG Phase 2 refresh (specs_2r §5) ──


@pytest.mark.rests_on("tests/gates/numerics/test_dual_metric.py::test_Q2b_a_field_multiplier_has_no_spaceless_adjoint")
def test_Q2b_the_transport_field_multiplier_declares_no_metric_free_adjoint() -> None:
    """Split from numerics' ``test_dual_metric.py::test_Q2b_a_field_multiplier_has_no_spaceless_adjoint``: a diagonal
    FIELD multiplier commutes only with diagonal metrics (#625), so transport's ``MultiplicationOperator`` must not
    declare a metric-free adjoint. The numerics row's tail read the flag only ``if`` it was a property, so a flag
    re-declared as a plain class attribute ``True`` was invisible to it; this row reads the attribute through the
    MRO whatever its kind (the first class that defines it) (``[R]``, the spec's §5)."""
    flag = next(vars(c)["is_metric_free_adjoint"] for c in MultiplicationOperator.__mro__ if "is_metric_free_adjoint" in vars(c))
    value = flag.fget(None) if isinstance(flag, property) and flag.fget is not None else flag
    if value is not False:
        pytest.fail(f"MultiplicationOperator declares a metric-free adjoint ({value!r})")


def test_g4inj_a_plain_multiplier_with_no_zero_is_injective_and_the_composite_binding_is_not() -> None:
    """W2a A5b G4inj: a plain multiplier with no zero entry is injective; with a zero entry it is not; the composite binding, which maps the trace to zero, is not (``is_invertible`` reads True there).
    Red: ``is_injective`` absent."""
    sn = _cartesian_2d_mesh(nx=3, ny=2)
    sigma = _positive_sigma(sn)
    holed = sigma.copy()
    holed[0, 0, 0] = 0.0
    composite = _multiplier(sn, sigma)
    _require(composite.is_invertible and not composite.is_injective, "the composite binding reads injective")
    _require(_multiplier(sn, sigma, plain=True).is_injective, "a plain multiplier with no zero entry reads not injective")
    _require(not _multiplier(sn, holed, plain=True).is_injective, "a plain multiplier with a zero entry reads injective")
