r"""**G5.3** — the MOMENT-domain sibling: *each binding acts through the body its ends select*.

The retained analysis face :math:`M \otimes I` has two ends — the per-ordinate
space it reads and the moment space it writes — and an
:class:`~orpheus.transport.operators.angular_lift.AngularLift`'s DOMAIN interior
is one of them. Which one SELECTS the body, once, at construction (CS4c step 5,
ruling R-1):

* ``domain.interior == flux_analysis.domain`` — the **angular** end. The operand
  is :math:`\psi`; :math:`\phi` is its angular integral; the
  :math:`\ell \ge 1` half runs the fused conjugation
  :math:`R\,\Lambda\,M` (``conjugate(frame, ·)``); the transpose's cotangent is a
  per-ordinate source/sink.
* ``domain.interior == flux_analysis.codomain`` — the **moment** end
  (:meth:`~orpheus.transport.operators.angular_lift.AngularLift.on_moment_domain`).
  The operand is ALREADY :math:`M\psi` — the 2-D Cartesian windowed SI iterate,
  which never materialises the per-ordinate flux between sweeps; :math:`\phi`
  is its :math:`\ell = 0` slot; the :math:`\ell \ge 1` half runs
  :math:`R\,\Lambda` through the typed grid path (:math:`M` skipped —
  re-projecting would double-project); the cotangent is a moment source/sink.

**What this replaces, and why it is a stronger claim.** Until step 5 the moment
iterate was handed to the ANGULAR-bound operator, which dispatched on the
carrier's class per call — `[M]` 143 such feeds per windowed solve, the shipped
non-endomorphism the step-0 census measured. So the two bodies lived on one
instance and no gate could speak about the BINDING. They are now two operators
with different ends, and *neither calls the other* (the ``coding-standards``
rewire-demotion check): the angular binding runs ``conjugate(frame, Λ)``, the
moment sibling runs ``Λ`` then the minted source-reconstruction FACE.

**The fixture** is the ``2d_2g_p1_aniso`` family: ``Mesh2D`` 8×4, fuel|moderator
split in x, vacuum-x / reflective-y, ``level_symmetric(4)`` (24 ordinates),
mixtures ``A``/``B`` at 2 groups, ``scattering_order=1``. It is the ONE
configuration that drives the full :math:`\phi_\ell^m` projection with
:math:`\ell \ge 1` through a 2-D iterate — heterogeneous, ≥2G, anisotropic,
asymmetric ``SigS`` (`vv` H1/H2, Modes 2/6). Its end-to-end value anchor is the
frozen regression snapshot
``tests/gates/sn/regression/test_dd_regression.py[2d_2g_p1_aniso_dd_8x4_het_si]``,
which pins the windowed solve the sibling now serves — **cited, not duplicated**
(``plan-authoring`` §9: the gate that re-measures a number owns it).

**Layers, per leg.** (a) structural — the ends; (b) flux-shape — the two
bindings' values; (c) structural — transpose reciprocity, a CAPABILITY gate
(there is no production 2-D adjoint today, §19.2 machinery-first, so this row
has no regression floor under it and says so); (d) admission.

`vv` Mode-8: ``pytest.fail`` / ``np.testing.*`` only (fire under ``python -O``).
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from orpheus.data.macro_xs.synthetic import get_mixture
from orpheus.mesh import Mesh2D
from orpheus.numerics.quadrature import Quadrature
from orpheus.numerics.space import FunctionSpace
from orpheus.numerics.direct_sum import DirectSumSpace
from orpheus.sn.problem import SNProblem
from orpheus.sn.solver import SNSolver
from orpheus.transport.fields.angular_flux import AngularFlux
from orpheus.transport.fields.harmonic_moment_flux import HarmonicMomentFlux
from orpheus.transport.frames.harmonic_frame import HarmonicFrame
from orpheus.transport.operators.fission import FissionOperator
from orpheus.transport.fields import (
    AngularSourceSink,
    HarmonicMomentSourceSink,
)

from tests.gates.sn.operators._composite_operand import (
    bulk_apply,
    zero_trace_composite,
)
from orpheus.geometry.deck import MirrorDeck
from orpheus.transport.boundary_conditions import WallCondition
from tests.gates._exterior import conditions_for
from orpheus.numerics.factor import Factor, Kind
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.space import TensorSpace
from orpheus.numerics.direct_sum import BULK, DirectSumSpace, TRACE
from orpheus.geometry.face import Face

#: Exterior conditions of the tags this file's meshes carry (wave 2: a face's role is a deck or an int tag; the condition a tag
#: stands for is declared at the solve, keyword ``boundary_conditions``).
_CONDITIONS = {0: WallCondition.vacuum()}


pytestmark = pytest.mark.foundation

_NX, _NY = 8, 4
_L = 1


def require(condition: bool, message: str) -> None:
    if not condition:
        pytest.fail(message)


@pytest.fixture(scope="module")
def problem() -> SNProblem:
    """The ``2d_2g_p1_aniso`` mesh — mirrors ``_cartesian_2d_p1_aniso_het_si``."""
    mat = np.zeros((_NX, _NY), dtype=int)
    mat[:4, :] = 2                       # fuel (id 2) | moderator (id 0)
    mesh = Mesh2D(
        edges_x=np.linspace(0.0, 2.0, _NX + 1),
        edges_y=np.linspace(0.0, 1.0, _NY + 1),
        mat_map=mat,
        face_roles={
            Face(0, -1): 0,
            Face(0, +1): 0,
            Face(1, -1): MirrorDeck(),
            Face(1, +1): MirrorDeck(),
        },
    )
    return SNProblem(
        mesh,
        Quadrature.level_symmetric(sn_order=4),
        {2: get_mixture("A", "2g"), 0: get_mixture("B", "2g")},
        scattering_order=_L, boundary_conditions=conditions_for(mesh, _CONDITIONS))


@pytest.fixture(scope="module")
def solver(problem) -> SNSolver:
    return SNSolver(problem)


def _psi(problem, seed: int) -> AngularFlux:
    """A standard-normal per-ordinate flux — SIGNED, so a sign-preserving
    body cannot pass by accident, and rich enough that every ℓ ≤ 1 moment
    carries signal."""
    rng = np.random.default_rng(seed)
    return AngularFlux(
        values=rng.standard_normal(problem.angular_bulk_space.shape),
        space=problem.angular_bulk_space,
    )


# ═══════════════════════════════════════════════════════════════════════
# G5.3a — the ends
# ═══════════════════════════════════════════════════════════════════════


class TestEnds:
    def test_the_sibling_swaps_the_domain_interior_and_keeps_everything_else(
        self, solver,
    ):
        r"""``S_w.domain == of_pairs(flux_analysis.codomain, trace)`` and
        ``S_w.codomain == S.codomain``.

        The sibling is the SAME datum, the SAME two faces, the SAME codomain;
        only the domain's interior moves to the analysis face's other end. It
        is built through :func:`dataclasses.replace`, so every admission
        re-runs and the selection lands on the moment end.

        ⚠ ``==``, **never** ``is``: `[M]` the rebuilt composite is
        value-equal to a freshly-composed ``of_pairs`` and NOT the same
        object (space identity here is ``(name, shape)``, content-derived).
        An identity assertion would be a false red the first time
        ``of_pairs`` stops interning.
        """
        S = solver.problem.system.factors.scattering
        S_w = S.on_moment_domain()

        expected_domain = DirectSumSpace.of_pairs(((BULK, S.flux_analysis.codomain), (TRACE, S.domain.summand("trace"))))
        require(
            S_w.domain == expected_domain,
            f"the moment sibling's domain is {S_w.domain!r}, expected the "
            f"composite of the analysis face's CODOMAIN with the angular "
            f"binding's own trace block ({expected_domain!r}).",
        )
        require(
            S_w.codomain == S.codomain,
            "the moment sibling must EMIT on the same angular composite as "
            "the angular binding — only the domain moves.",
        )
        # The datum and the faces are shared, not re-derived.
        require(S_w.transfer is S.transfer, "the sibling re-bound the datum")
        require(
            S_w.flux_analysis is S.flux_analysis
            and S_w.source_reconstruction is S.source_reconstruction,
            "the sibling re-minted a face — it must carry the SAME two faces, "
            "or the two ends no longer share one frame/metric.",
        )
        require(
            S_w.legendre_order == S.legendre_order == _L,
            "the sibling changed the binding's Legendre order",
        )

    def test_the_moment_sibling_is_not_an_endomorphism(self, solver):
        """Its domain and codomain are DIFFERENT spaces — stated, because the
        ``OperatorSum`` guard would refuse it and the windowed driver
        deliberately consumes the gains one by one rather than summing them."""
        S_w = solver.problem.system.factors.scattering.on_moment_domain()
        require(
            S_w.domain != S_w.codomain,
            "the moment sibling came out endomorphic — then it is not "
            "consuming the moment representation, and the windowed driver's "
            "whole reason for it is gone.",
        )


# ═══════════════════════════════════════════════════════════════════════
# G5.3b — the two bindings compute one operator
# ═══════════════════════════════════════════════════════════════════════


class TestBitIdentity:
    r"""The moment sibling fed :math:`M\psi` equals the angular binding fed
    :math:`\psi`, at 0 ULP.

    Pillar: **regression-by-inheritance** — the angular binding's value on this
    fixture IS what production computed before the carve (and still computes on
    every non-windowed path), so the second side is a shipped reference rather
    than a re-derivation. Independence: two distinct BOUND operators running
    two distinct bodies; neither calls the other.
    """

    def test_the_two_ends_agree_bit_for_bit(self, solver, problem):
        r"""``S_w.apply(Mψ ⊕ 0).interior == S.apply(ψ ⊕ 0).interior`` — ``array_equal``.

        `[M]` 2026-09-04, this fixture, 200 seeds (``default_rng(s)``,
        standard-normal ψ): **200/200 ``array_equal``, max |Δ| = 0.0** over the
        whole sweep — so bit-identity is a property of the FIXTURE, not of one
        draw (`vv` anti-#31). The two bodies share :math:`\Lambda` and the
        frame's :math:`R`, and their :math:`\ell = 0` halves are the same
        scalar flux (pinned below), which is why the equality is exact rather
        than ULP-banded.
        """
        S = solver.problem.system.factors.scattering
        S_w = S.on_moment_domain()
        psi = _psi(problem, seed=2026)
        moments = S.flux_analysis.apply(psi)

        via_angular = bulk_apply(S, psi)
        via_moment = S_w.apply(
            zero_trace_composite(moments, S_w.domain.summand("trace")),
        ).interior

        np.testing.assert_array_equal(
            np.asarray(via_moment.values), np.asarray(via_angular.values),
            err_msg="the moment-domain sibling drifted from the angular "
                    "binding fed the corresponding angular field — the two "
                    "ends must compute ONE operator.",
        )

    def test_the_two_ends_read_the_same_scalar_flux(self, solver, problem):
        r"""The DECOMPOSITION leg: the :math:`\ell = 0` halves coincide.

        Without it the row above is a claim about a SUM and could hold by two
        errors cancelling. The angular end reduces :math:`\phi = \int\psi\,
        d\Omega`; the moment end reads the :math:`\ell = 0` slot of
        :math:`M\psi` (:math:`Y_0^0 = 1`). Two different reductions of the same
        data, `[M]` bit-equal — which is what makes the row above an
        :math:`\ell \ge 1` statement.
        """
        S = solver.problem.system.factors.scattering
        S_w = S.on_moment_domain()
        psi = _psi(problem, seed=2026)
        moments = S.flux_analysis.apply(psi)
        np.testing.assert_array_equal(
            np.asarray(
                moments.scalar_flux(space=S_w.isotropic_energy.domain).values,
            ),
            np.asarray(psi.integrate_angular().values),
            err_msg="the moment end's ℓ=0 slot must BE the angular end's "
                    "∫ψ dΩ — if these differ the bit-identity row is a "
                    "coincidence of two compensating errors.",
        )

    def test_the_fixture_activates_the_l_ge_1_body(self, solver, problem):
        r"""ACTIVATION (`vv` #19, `lessons L40c`): the :math:`\ell \ge 1` body
        is SELECTED and its emission is non-zero.

        A binding whose ``is_isotropic`` is True selects NO redistribution at
        all, and then every equality row above holds with both sides running
        the same ℓ = 0 fast path — the equality would be true and empty. This
        row pins the three preconditions: order ≥ 1, the operand's ℓ ≥ 1
        moments non-zero, and the emitted source non-zero.
        """
        S = solver.problem.system.factors.scattering
        psi = _psi(problem, seed=2026)
        moments = np.asarray(S.flux_analysis.apply(psi).values)
        require(S.legendre_order >= 1, "the fixture is P0 — ℓ≥1 is not exercised")
        require(
            not S.is_isotropic,
            "the binding reports is_isotropic — the ℓ≥1 body is not selected, "
            "so both ends run the same ℓ=0 fast path and every equality row "
            "above is vacuous.",
        )
        require(
            float(np.max(np.abs(moments[1:]))) > 1e-6,
            "the operand's ℓ≥1 moments are ≈ 0 — the redistribution is fed "
            "nothing.",
        )
        require(
            float(np.max(np.abs(np.asarray(bulk_apply(S, psi).values)))) > 1e-6,
            "the emission is ≈ 0 — a zero morphism satisfies every equality "
            "row with both sides structurally zero.",
        )


# ═══════════════════════════════════════════════════════════════════════
# G5.3c — transpose reciprocity (a CAPABILITY gate)
# ═══════════════════════════════════════════════════════════════════════


class TestTransposeReciprocity:
    r"""``⟨S_w m, χ⟩ = ⟨m, S_wᵀ χ⟩`` on the asymmetric fixture.

    ⚠ **No production consumer.** There is no 2-D adjoint in ORPHEUS today
    (§19.2 — the moment sibling's transpose is machinery-first), so this is a
    CAPABILITY gate, not a regression floor: nothing downstream would redden if
    it were deleted, which is exactly why it has to exist here. Stated, so an
    audit does not read it as coverage of a shipped adjoint path.

    The reference is the Euclidean pairing computed in the test from raw
    arrays — structurally independent of ``full_transfer_kernel``, which is
    what the transpose is spelled from.
    """

    def _pairing(self, solver, problem, seed):
        S = solver.problem.system.factors.scattering
        S_w = S.on_moment_domain()
        psi = _psi(problem, seed)
        moments = S.flux_analysis.apply(psi)
        rng = np.random.default_rng(seed + 1)
        chi_values = rng.standard_normal(S_w.codomain.summand("bulk").shape)
        chi = AngularSourceSink(
            values=chi_values, space=S_w.codomain.summand("bulk"),
        )
        forward = S_w.apply(
            zero_trace_composite(moments, S_w.domain.summand("trace")),
        )
        back = S_w.apply_transpose(
            zero_trace_composite(chi, S_w.codomain.summand("trace")),
        )
        return moments, chi_values, forward, back

    def test_euclidean_reciprocity(self, solver, problem):
        r"""`[M]` rel ``3.10e-16`` on seed 7 — the pairing closes.

        The fixture's ``SigS`` is asymmetric per material and the two
        materials differ, so a group-axis flip in the transpose lands O(1)
        away (`vv` Mode 2/6); the tolerance is the reduction-depth ULP floor,
        not a fitted band.
        """
        moments, chi_values, forward, back = self._pairing(solver, problem, 7)
        lhs = float(np.sum(np.asarray(forward.interior.values) * chi_values))
        rhs = float(np.sum(np.asarray(moments.values) * np.asarray(back.interior.values)))
        require(
            abs(lhs) > 1e-6,
            "the pairing is ≈ 0 — reciprocity holds trivially and the row "
            "carries no information.",
        )
        np.testing.assert_allclose(
            lhs, rhs, rtol=1e-12,
            err_msg="⟨S_w m, χ⟩ ≠ ⟨m, S_wᵀ χ⟩ — the moment end's transpose is "
                    "not the reversal of the body its ends select.",
        )

    def test_the_reciprocity_row_has_teeth(self, solver, problem):
        r"""NEGATIVE leg (`vv` #11 / #19): a WRONG transpose of the SAME shape
        breaks the pairing by O(1).

        A positive reading of reciprocity is compatible with a transpose that
        is blind to the group axis, so the discriminating reading is the one
        under a deliberately wrong operator. The wrong operator here is the
        moment sibling's own transpose with its GROUP axis reversed — the
        same shape, the same cotangent, one convention flipped. The fixture's
        ``SigS`` is asymmetric per material (`[M]` mixture A
        ``[[0.38, 0.10], [0.05, 0.90]]``) and the two materials differ, so the
        flip must move the pairing far outside the reciprocity tolerance.
        (Re-keyed 2026-09-05: the first spelling compared a signed pairing
        against a squared NORM — two quantities that cannot coincide, so the
        row was green under every mutation of the transpose; the qa review's
        F-1.)
        """
        moments, chi_values, forward, back = self._pairing(solver, problem, 7)
        lhs = float(np.sum(np.asarray(forward.interior.values) * chi_values))
        back_values = np.asarray(back.interior.values)
        group_axis = len(back.interior.head.shape)  # the head's axes lead; then ng
        wrong_back = np.flip(back_values, axis=group_axis)
        rhs_wrong = float(np.sum(np.asarray(moments.values) * wrong_back))
        require(
            abs(lhs) > 1e-6,
            "the pairing is ≈ 0 — the negative leg carries no information.",
        )
        require(
            abs(lhs - rhs_wrong) > 1e-3 * abs(lhs),
            f"a group-flipped transpose still closes the pairing (lhs {lhs:.6e}, "
            f"flipped rhs {rhs_wrong:.6e}) — the fixture cannot see the group "
            f"convention of the transpose, and the reciprocity row above is "
            f"blind to a flipped Σ_{{s,0}}ᵀ.",
        )

    def test_the_cotangent_lands_on_the_domains_own_end(self, solver, problem):
        r"""The transpose's output rides the DOMAIN's interior, in the end's own
        source/sink class — a moment cotangent, not a per-ordinate one.

        This is the structural half of the row above: a transpose that emitted
        a per-ordinate cotangent would still close SOME pairing, but not the
        one the moment end's operand lives in.
        """
        S_w = solver.problem.system.factors.scattering.on_moment_domain()
        _m, _chi, _fwd, back = self._pairing(solver, problem, 7)
        require(
            isinstance(back.interior, HarmonicMomentSourceSink),
            f"the moment end's cotangent is a "
            f"{type(back.interior).__name__}, not a HarmonicMomentSourceSink.",
        )
        require(
            back.interior.space == S_w.domain.summand("bulk"),
            "the cotangent does not ride the moment binding's own domain "
            "interior.",
        )
        np.testing.assert_array_equal(
            np.asarray(back.boundary.values), 0.0,
            err_msg="a volumetric gain's transpose must emit the ZERO trace.",
        )


# ═══════════════════════════════════════════════════════════════════════
# G5.3d — admission
# ═══════════════════════════════════════════════════════════════════════


class TestAdmission:
    def test_a_third_interior_is_refused_naming_both_ends(self, solver, problem):
        r"""A domain whose interior is NEITHER end of the analysis face is
        refused at construction, with a message naming the operator and both
        admissible spaces.

        **FIRST RED:** `[M]` at ``f90f7914`` the moment-domain construction
        ITSELF raised (*"the flux-analysis face is bound to a different angular
        space than this binding's interior"*), because the admission compared
        BOTH faces against the DOMAIN's interior — so the widening's first
        witness is a construction that used to fail. The third space here is
        the mesh's SCALAR bulk: a real space of the right family and the wrong
        end.
        """
        S = solver.problem.system.factors.scattering
        third = TensorSpace.of_axes(*problem.bulk_space.factors)
        require(
            third != S.flux_analysis.domain and third != S.flux_analysis.codomain,
            "the 'third' space coincides with an admissible end — the negative "
            "leg is not negative.",
        )
        with pytest.raises(TypeError, match="neither end of the analysis face"):
            replace(
                S,
                domain=DirectSumSpace.of_pairs(((BULK, third), (TRACE, S.domain.summand("trace")))),
            )

    def test_the_reconstruction_face_is_admitted_against_the_CODOMAIN(
        self, solver, problem,
    ):
        r"""The codomain-side guard, on the MOMENT sibling — the F-1 repair's
        own witness.

        Both faces are minted on the angular space the binding EMITS on, i.e.
        the CODOMAIN's interior. On an angular endomorphism that is also the
        domain's interior, so a guard keyed on either end reads the same and
        the distinction is invisible — `[M]` every shipped binding before step 5
        was such an endomorphism. On the moment sibling they DIFFER, so:

        * a correct reconstruction face must be ACCEPTED (a guard still keyed
          on the domain makes the sibling unconstructible — that is the F-1
          blocking finding), and
        * a face minted on ANOTHER quadrature's space must still be REFUSED
          (a guard simply deleted loses the only check on the reconstruction
          end).

        Both legs, because either one alone passes under one of the two wrong
        repairs.
        """
        S = solver.problem.system.factors.scattering
        S_w = S.on_moment_domain()          # positive leg: it constructs

        require(
            S_w.source_reconstruction.codomain == S_w.codomain.summand("bulk"),
            "the sibling's reconstruction face does not land on its codomain "
            "interior — the guard is being read against the wrong end.",
        )
        require(
            S_w.source_reconstruction.codomain != S_w.domain.summand("bulk"),
            "the sibling's domain and codomain interiors coincide, so this "
            "row cannot discriminate a domain-keyed guard from a "
            "codomain-keyed one.",
        )

        other = SNProblem(
            problem.mesh, Quadrature.level_symmetric(sn_order=6),
            problem.materials, boundary_conditions=conditions_for(problem.mesh, _CONDITIONS),
        )
        other_interior = other.full_field_space.summand("bulk")
        assert other_interior is not None
        wrong = HarmonicFrame.for_space(
            other_interior, _L,
        ).source_reconstruction_on(other_interior)
        with pytest.raises(TypeError, match="mint the faces"):
            replace(S_w, source_reconstruction=wrong)

    def test_the_moment_sibling_refuses_the_angular_composite(
        self, solver, problem,
    ):
        r"""``S_w.apply(ψ ⊕ 0)`` is a ``TypeError`` naming both interiors.

        The operand must ride the operator's OWN domain: a per-ordinate flux
        handed to a moment-bound gain is exactly the shipped non-endomorphism
        the carve removed, and it is now a loud refusal instead of a silent
        second body.
        """
        S_w = solver.problem.system.factors.scattering.on_moment_domain()
        psi = _psi(problem, seed=11)
        with pytest.raises(TypeError, match="body its ends select"):
            S_w.apply(zero_trace_composite(psi, S_w.domain.summand("trace")))

    def test_the_angular_binding_refuses_the_moment_composite(
        self, solver, problem,
    ):
        r"""The mirror: the ANGULAR binding refuses :math:`M\psi`.

        `[M]` this is the feed the step-0 census counted **143** times per
        windowed solve — silently dispatched to a second body. Without this row
        the carve's whole subject could regress to a class-dispatch arm and
        nothing would notice.
        """
        S = solver.problem.system.factors.scattering
        moments = S.flux_analysis.apply(_psi(problem, seed=11))
        assert isinstance(moments, HarmonicMomentFlux)
        with pytest.raises(TypeError, match="body its ends select"):
            S.apply(zero_trace_composite(moments, S.domain.summand("trace")))


# ═══════════════════════════════════════════════════════════════════════
# The siblings — one row per member of the lift family
# ═══════════════════════════════════════════════════════════════════════


def _sn_mesh_with_n2n() -> SNProblem:
    r"""The fixture's geometry over a 2-group mixture that CARRIES an (n,2n)
    channel (``sig_2`` non-zero) — mixture A/B have none, so on the module
    fixture ``N2N`` is honestly the zero morphism (`[M]` ``is_isotropic``
    True, emission ``max|·| = 0.0``) and a row comparing its two ends
    compares 0.0 with 0.0 (the qa review's F-2)."""
    from orpheus.data.macro_xs.synthetic import make_mixture

    sig_s = np.array([[0.38, 0.10], [0.05, 0.90]])
    sig_2 = np.array([[0.02, 0.01], [0.0, 0.03]])       # asymmetric, non-zero
    sig_t = np.array([0.90, 1.40])
    mix = make_mixture(
        sig_t=sig_t, sig_c=sig_t - sig_s.sum(axis=1) - sig_2.sum(axis=1),
        sig_f=np.zeros(2), nu=np.zeros(2), chi=np.zeros(2),
        sig_s=sig_s, sig_2=sig_2,
    )
    mat = np.zeros((_NX, _NY), dtype=int)
    mesh = Mesh2D(
        edges_x=np.linspace(0.0, 2.0, _NX + 1),
        edges_y=np.linspace(0.0, 1.0, _NY + 1),
        mat_map=mat,
        face_roles={
            Face(0, -1): 0,
            Face(0, +1): 0,
            Face(1, -1): MirrorDeck(),
            Face(1, +1): MirrorDeck(),
        },
    )
    return SNProblem(mesh, Quadrature.level_symmetric(sn_order=4), {0: mix}, scattering_order=_L, boundary_conditions=conditions_for(mesh, _CONDITIONS))


class TestTheOtherLifts:
    def test_the_n2n_sibling_constructs_and_agrees_across_the_ends(self):
        r""":math:`N_{2n}` has a live windowed consumer — the driver hands the
        windowed SI BOTH gains (``S.on_moment_domain()``,
        ``N2N.on_moment_domain()``) — so its two ends must agree like ``S``'s.

        On a datum that CARRIES the channel (see :func:`_sn_mesh_with_n2n`;
        the module fixture's mixtures have none). The (n,2n) stack here is
        :math:`P_0` only, so the :math:`\ell \ge 1` body is honestly absent
        on both ends (``is_isotropic`` True — the D3 finding: the body runs
        iff the DATUM carries a moment above :math:`\ell = 0`); the row pins
        the :math:`\ell = 0` lift across the ends, with an ACTIVATION leg so
        a zero morphism cannot pass it.
        """
        sn = _sn_mesh_with_n2n()
        N = SNSolver(sn).problem.system.factors.n2n
        N_w = N.on_moment_domain()
        psi = _psi(sn, seed=31)
        angular = np.asarray(bulk_apply(N, psi).values)
        require(
            float(np.abs(angular).max()) > 0.0,
            "the (n,2n) lift emitted nothing on a datum that carries the "
            "channel — the row would compare 0.0 with 0.0.",
        )
        require(N.is_isotropic, "the fixture's (n,2n) stack is P0 — declared")
        moments = N.flux_analysis.apply(psi)
        np.testing.assert_array_equal(
            np.asarray(
                N_w.apply(
                    zero_trace_composite(moments, N_w.domain.summand("trace")),
                ).interior.values,
            ),
            angular,
            err_msg="the (n,2n) moment sibling drifted from its angular "
                    "binding.",
        )

    def test_the_fission_sibling_constructs(self, problem):
        r"""``F.on_moment_domain()`` is admissible by the BASE — machinery-first.

        ⚠ **No consumer today** (§16.1): fission is the eigenvalue OUTER
        source and the windowed driver windows the within-group gains only. The
        row exists because the base's ``on_moment_domain`` is ONE body for the
        whole family, so a repair that special-cased the transfer core would
        leave ``F`` unconstructible and nothing else would say so. It asserts
        the ends and the ℓ = 0 agreement, not a production path.
        """
        F = FissionOperator.from_solver_data(
            mat_xs=problem.mat_xs, space=problem.full_field_space,
        )
        F_w = F.on_moment_domain()
        require(
            F_w.domain.summand("bulk") == F.flux_analysis.codomain,
            "the fission sibling's domain interior is not the analysis face's "
            "codomain — the base's on_moment_domain body is not one body.",
        )
        require(
            F_w.codomain == F.codomain,
            "the fission sibling changed its emission end.",
        )
        psi = _psi(problem, seed=41)
        moments = F.flux_analysis.apply(psi)
        np.testing.assert_array_equal(
            np.asarray(
                F_w.apply(
                    zero_trace_composite(moments, F_w.domain.summand("trace")),
                ).interior.values,
            ),
            np.asarray(bulk_apply(F, psi).values),
            err_msg="the fission moment sibling drifted from its angular "
                    "binding (χ carries no angle, so the two ends differ only "
                    "in how they reduce φ — and those reductions agree).",
        )
