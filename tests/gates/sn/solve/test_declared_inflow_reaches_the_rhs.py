r"""A DECLARED prescribed inflow reaches the solve's right-hand side.

Phase **P2′** of `.claude/plans/archive/affine_boundary_source_channel.md`. The affine
boundary law is :math:`\gamma_-\psi = L\,\gamma_+\psi + q`, and the composite
source :math:`q = q_{\rm bulk} \oplus q_\partial` has always been the channel
:math:`q_\partial` belongs in. What was missing is the step *before* it: a
:meth:`~orpheus.transport.boundary_conditions.WallCondition.uniform` **declared as a boundary
condition** never reached that channel. It realized into an affine operator that
nothing consumed — so the
declaration was **silently inert**.

⭐ **Why these gates exist in this shape** (user ruling, 2026-08-05):

    *Tests must route through the machinery that a user would exercise without
    bypassing code functionality. Or else it's not testing the path the users
    go through.*

The pre-existing non-vacuum coverage supplies :math:`q_\partial` by hand
(``AngularBoundarySourceSink.prescribed_inflow`` straight into a composite
source), deliberately bypassing the law tier — see
``docs/theory/verification/sn.rst``'s §4.6 MMS, which says so explicitly. That
verifies the CHANNEL and is silent about every step a user actually takes. These
gates start from the **declaration** and assert it arrives.

⚠ **The keystone is** :meth:`TestTheDeclarationIsNotInert.test_a_declared_inflow_changes_the_rhs`.
Every other row here would pass against a ``declared_boundary_source`` that read the declaration
correctly while nothing called it — which was exactly the pre-P2′ state, one
level down. That row is the one that fails if the wiring is removed.
"""

from __future__ import annotations

import numpy as np
import pytest

from orpheus.geometry import CoordSystem, StructuredGeometry
from orpheus.mesh import CellsByCount, Mesher
from orpheus.geometry.deck import MirrorDeck
from orpheus.numerics.quadrature import Quadrature
from orpheus.sn.problem import SNProblem
from orpheus.sn.solver import _build_fixed_source_rhs
from orpheus.transport.fields import AngularBoundarySourceSink
from tests.gates.sn._test_helpers import placeholder_materials
from orpheus.transport.boundary_conditions import WallCondition
from orpheus.geometry.face import Face



pytestmark = pytest.mark.l1

_VALUE = 2.5


def _faces(xmin, xmax) -> tuple[tuple, dict[int, WallCondition]]:
    """``(roles, conditions)`` of the two faces: each a deck (its own role) or a ``WallCondition`` (its own tag, declared at the
    solve). ``None`` is the vacuum wall, the default of both faces. One tag per face, so the faces declare independently."""
    roles: list = []
    conditions: dict[int, WallCondition] = {}
    for face in (xmin, xmax):
        if isinstance(face, MirrorDeck):
            roles.append(face)
        else:
            conditions[len(conditions)] = WallCondition.vacuum() if face is None else face
            roles.append(len(conditions) - 1)
    return tuple(roles), conditions


def _slab(ng: int = 2, n_ord: int = 8, nx: int = 4, xmin=None, xmax=None) -> SNProblem:
    """A homogeneous slab whose faces declare ``xmin`` and ``xmax`` (a ``WallCondition`` or a deck; vacuum by default): the
    declaration rides the posing path, the channel a user travels (until wave 2 the realized law was installed on a built problem)."""
    (left, right), conditions = _faces(xmin, xmax)
    geom = StructuredGeometry.slab((0.0, 2.0), (0,), left=left, right=right)
    mesh = Mesher(geom).partition(CellsByCount.uniform_volume(nx)).mesh
    quad = Quadrature.gauss_legendre(n_ordinates=n_ord)
    return SNProblem(mesh, quad, placeholder_materials(ng=ng), boundary_conditions=conditions)


def _bulk(sn: SNProblem) -> np.ndarray:
    return np.zeros((sn.quad.n_ordinates, sn.ng, *sn.spatial_shape))


class TestOnlyPrescribedInflowContributes:
    r""":math:`q = 0` for every law whose content is the linear factor."""

    @pytest.mark.parametrize(
        "law",
        [WallCondition.vacuum(), MirrorDeck(), WallCondition.uniform(0.0)],
        ids=["vacuum", "reflective", "prescribed(zero)"],
    )
    def test_a_sourceless_law_contributes_nothing(self, law) -> None:
        """Vacuum, reflective, and a zero-source prescribed all give q = 0.

        The third is the discriminating one: it IS the prescribed family, so a
        family-only test would wrongly expect a contribution. What decides is
        the source's VALUE.
        """
        sn = _slab(xmin=law)
        assert sn.declared_boundary_source().linf == 0.0

    def test_a_declared_inflow_lands_on_that_faces_inflow_rows_only(self) -> None:
        r""":math:`q \in \Gamma_-(f)` for the declaring face, zero elsewhere."""
        sn = _slab(xmin=WallCondition.uniform(_VALUE))
        q = sn.declared_boundary_source()
        inflow = sn.half_range(Face(0, -1)).inflow.array()
        view = np.asarray(q.face_view(Face(0, -1)))

        np.testing.assert_array_equal(view[inflow], _VALUE)
        np.testing.assert_array_equal(np.delete(view, inflow, axis=0), 0.0)
        # The OTHER face still declares vacuum and must stay untouched — the
        # per-face mapping is not broadcast.
        np.testing.assert_array_equal(np.asarray(q.face_view(Face(0, +1))), 0.0)

    def test_two_faces_can_declare_independently(self) -> None:
        """Different faces, different sources — neither overwrites the other."""
        sn = _slab(xmin=WallCondition.uniform(1.0), xmax=WallCondition.uniform(3.0))
        q = sn.declared_boundary_source()
        for face, value in ((Face(0, -1), 1.0), (Face(0, +1), 3.0)):
            rows = sn.half_range(face).inflow.array()
            np.testing.assert_array_equal(
                np.asarray(q.face_view(face))[rows], value
            )


class TestTheDeclarationIsNotInert:
    r"""⭐ The keystone — the declaration reaches the RHS the solvers consume."""

    def test_a_declared_inflow_changes_the_rhs(self) -> None:
        r"""⭐ The gate that fails if P2′'s wiring is removed.

        ``_build_fixed_source_rhs`` is the single construction point for the
        composite ``q = q_bulk ⊕ q_∂`` that BOTH inner paths (source iteration
        and Krylov) consume. Before P2′ its bulk-array arm hard-coded
        a zero trace — so a user could declare an inflow and get vacuum,
        with no error anywhere.

        Both legs are necessary: the vacuum leg pins that the arm is not simply
        always non-zero, and the declared leg pins the arrival.
        """
        vacuum = _slab()
        rhs_vacuum = _build_fixed_source_rhs(_bulk(vacuum), vacuum)
        assert rhs_vacuum.boundary.linf == 0.0

        declared = _slab(xmin=WallCondition.uniform(_VALUE))
        rhs_declared = _build_fixed_source_rhs(_bulk(declared), declared)
        assert rhs_declared.boundary.linf == pytest.approx(_VALUE), (
            "a DECLARED prescribed inflow did not reach the composite RHS — "
            "the declaration is inert, which is the whole defect P2′ closes"
        )

    def test_the_bulk_leaf_is_untouched_by_the_boundary_wiring(self) -> None:
        """The two leaves are independent — q_∂ arriving must not perturb q_bulk.

        Compared against the SAME bulk array through a vacuum mesh, so the only
        difference between the two runs is the declaration.
        """
        rng = np.random.default_rng(20260805)
        vacuum = _slab()
        bulk = rng.standard_normal((vacuum.quad.n_ordinates, vacuum.ng, *vacuum.spatial_shape))
        declared = _slab(xmin=WallCondition.uniform(_VALUE))
        np.testing.assert_array_equal(
            np.asarray(_build_fixed_source_rhs(bulk, vacuum).interior.values),
            np.asarray(_build_fixed_source_rhs(bulk, declared).interior.values),
        )


class TestTheSourceCannotBeSpecifiedTwice:
    r"""Two answers to one question is refused, not silently resolved."""

    def test_declaring_AND_supplying_a_composite_boundary_raises(self) -> None:
        """Adding would double-count; overriding would make one input a no-op.

        This is reachable: a caller may legitimately pass a composite source
        (the pre-P2′ way to get an inflow) against a mesh that now also
        declares one.
        """
        sn = _slab(xmin=WallCondition.uniform(_VALUE))
        from orpheus.transport.fields import AngularSourceSink
        from orpheus.transport.timed_full_field import TimedFullField

        inflow_rows = sn.half_range(Face(0, -1)).inflow.array()
        slot = np.zeros(
            AngularBoundarySourceSink.zeros(sn.angular_trace).face_view(Face(0, -1)).shape
        )
        slot[inflow_rows] = 1.0
        composite = TimedFullField(
            interior=AngularSourceSink.from_isotropic(
                np.zeros((sn.ng, *sn.spatial_shape)), sn
            ),
            boundary=AngularBoundarySourceSink.prescribed_inflow(
                sn, {Face(0, -1): slot}
            ),
            _history=(),
            history_depth=2,
        )
        with pytest.raises(ValueError, match="specified"):
            _build_fixed_source_rhs(composite, sn)

    def test_a_composite_boundary_is_still_accepted_without_a_declaration(
        self,
    ) -> None:
        """Positive leg: the pre-existing composite path is NOT broken.

        Without it the row above would pass against an implementation that
        rejected every composite boundary source — which would break the §4.6
        MMS and every other direct-supply consumer.
        """
        sn = _slab()  # all vacuum — nothing declared
        from orpheus.transport.fields import AngularSourceSink
        from orpheus.transport.timed_full_field import TimedFullField

        inflow_rows = sn.half_range(Face(0, -1)).inflow.array()
        slot = np.zeros(
            AngularBoundarySourceSink.zeros(sn.angular_trace).face_view(Face(0, -1)).shape
        )
        slot[inflow_rows] = 1.0
        composite = TimedFullField(
            interior=AngularSourceSink.from_isotropic(
                np.zeros((sn.ng, *sn.spatial_shape)), sn
            ),
            boundary=AngularBoundarySourceSink.prescribed_inflow(
                sn, {Face(0, -1): slot}
            ),
            _history=(),
            history_depth=2,
        )
        assert _build_fixed_source_rhs(composite, sn).boundary.linf == 1.0


# ─────────────────────────────────────────────────────────────────────
# P3 — ⭐ SINGLE DELIVERY, asserted on the converged answer
# ─────────────────────────────────────────────────────────────────────


def _het_slab(n_ord: int = 8, xmin=None) -> SNProblem:
    r"""Heterogeneous, 2G, asymmetric ``SigS``, scattering-active.

    NOT ``placeholder_materials``: ``SigS ≡ 0`` there, so a delivered inflow
    never feeds a scattering source and the SI solve collapses to a single
    sweep. The delivery-COUNT claim survives that degeneracy, but a claim read
    off the converged flux would be config-blind — and ``c ≈ 0.90–0.96`` here
    means the inflow actually propagates through the scattering source.
    """
    from orpheus.data.macro_xs.synthetic import get_mixture

    (left, right), conditions = _faces(xmin, None)
    geom = StructuredGeometry.from_thicknesses(
        coord=CoordSystem.CARTESIAN,
        thicknesses=(1.0, 2.0),
        mat_ids=(0, 1),
        face_roles=(left, right),
    )
    mesh = Mesher(geom).partition(CellsByCount.uniform_volume(6)).mesh
    return SNProblem(
        mesh, Quadrature.gauss_legendre(n_ordinates=n_ord),
        {0: get_mixture("A", "2g"), 1: get_mixture("D", "2g")}, boundary_conditions=conditions,
    )


def _composite(sn: SNProblem, *, boundary_value: float = 0.0,
               bulk_level: float = 1.0):
    r"""ONE bulk spelling for every leg of every row below — deliberately.

    ⚠ ``_build_fixed_source_rhs``'s two arms take DIFFERENT bulk sources: the
    bulk-array arm a per-ordinate ``(N, ng, *spatial)`` array, the composite arm
    an :class:`AngularSourceSink`. Feeding one to each leg of a two-channel
    comparison produces a difference in the BULK that reads as a difference in
    the boundary channel (measured: ``φ[0] = 3.083`` vs ``2.480``, which cost a
    probe). Always routing through this helper makes that trap unspellable.
    """
    from orpheus.transport.fields import AngularSourceSink
    from orpheus.transport.timed_full_field import TimedFullField

    slot = np.zeros(
        AngularBoundarySourceSink.zeros(sn.angular_trace).face_view(Face(0, -1)).shape
    )
    slot[sn.half_range(Face(0, -1)).inflow.array()] = boundary_value
    return TimedFullField(
        interior=AngularSourceSink.from_isotropic(
            np.full((sn.ng, *sn.spatial_shape), bulk_level), sn,
        ),
        boundary=AngularBoundarySourceSink.prescribed_inflow(sn, {Face(0, -1): slot}),
        _history=(),
        history_depth=2,
    )


def _solve(sn: SNProblem, inner: str, **kw):
    from orpheus.sn.solver import (
        SNSolver, _solve_fixed_source_krylov, _solve_fixed_source_si,
    )

    q = _build_fixed_source_rhs(_composite(sn, **kw), sn)
    solver = SNSolver(
        sn, inner_solver=inner,
        max_inner=2000, inner_tol=1e-13,
    )
    driver = (
        _solve_fixed_source_si if inner == "source_iteration"
        else _solve_fixed_source_krylov
    )
    # step 3: the arms take the QUESTION the entry posed — pure transport at
    # σ = 0 (``at(0.0)`` IS ``system.loss``) — its admissibility evidence, and the
    # Fredholm verdict the public entry would have handed them (space-membership U0)
    from orpheus.numerics.evidence import NotApplicable
    from orpheus.numerics.posing import SourcePosing
    from orpheus.sn.solver import _SWEPT, _as_coupled
    posing = SourcePosing.of_pencil(sn.pencil, 0.0, _as_coupled(sn, q))
    return driver(
        solver, sn, q, 0.0, 2000, 1e-13,
        posing=posing,
        admissibility=NotApplicable("a pure-transport posing has no subcriticality to check"),
        solvability=posing.solvability(conditioning=_SWEPT),
    )


def _gamma_minus(sol, sn: SNProblem, face: str) -> np.ndarray:
    """The converged INFLOW trace of ``face`` — the boundary law's own output."""
    rows = sn.half_range(face).inflow.array()
    return np.asarray(sol.angular_flux.boundary.face_view(face))[rows]


@pytest.mark.catches("ERR-075")
@pytest.mark.verifies("bc-single-delivery")
@pytest.mark.parametrize("inner", ["source_iteration", "krylov"])
def test_the_declared_boundary_law_holds_on_the_answer(inner: str) -> None:
    r"""⭐⭐ SINGLE DELIVERY: :math:`\gamma_-\psi|_f = q_f` exactly, at convergence.

    **The row the whole campaign is for.** The affine boundary law is
    ``γ₋ψ = L γ₊ψ + q`` and prescribed inflow is the ``L = 0`` case, so the
    converged inflow trace IS the declared source. No reference solver, no
    discretization dependence, no tolerance: the boundary condition is a
    DEFINITION, and this reads it off the answer.

    `[M]` at ``ef4c3537`` (pre-P3), on this fixture, printed at 12 dp:

    ===========================================  ============
    configuration                                ``γ₋(xmin)``
    ===========================================  ============
    double delivery (``B`` affine AND ``q_∂``)   ``5.0``
    single delivery (either channel alone)       ``2.5``
    channel lost                                 ``0.0``
    ===========================================  ============

    Three configurations, three exactly-distinguishable readings, one
    assertion. ``assert_array_equal`` rather than ``allclose`` is MEASURED, not
    assumed: the double reading is ``2.5 + 2.5`` (exact in IEEE) and the single
    reading is a copy. Should a future moment-resolved trace make it inexact,
    descend to ``assert_array_almost_equal_nulp`` and say why — do NOT reach for
    ``rtol``, which would blur the 1× / 2× distinction this row exists to make.

    ⭐ **Why ``B(0) == 0`` at the leaf cannot replace this row.** That gate sees
    a non-linear ``B``, and the realistic regressions here are LINEAR: setting
    ``L := IdentityOperator`` for prescribed inflow is perfectly linear and
    perfectly invisible to it, while this row reddens immediately. Conversely a
    superposition/slope gate (``φ`` affine in ``q``) is a provable non-catcher —
    a doubled delivery is ``q → 2q``, which is *still exactly affine in* ``q``,
    so the slope test passes with the wrong slope (``vv`` Mode 12).

    ⭐ **The ``krylov`` parameter is load-bearing.** Pre-P3 it did not merely
    give a wrong number, it RAISED: an affine ``A(x) = A_lin(x) − c`` breaks
    GMRES's Arnoldi relation ``A V_k = V_{k+1} H_k``, so the residual scipy
    tracks is meaningless and ``_check_convergence_claim`` catches the
    divergence (``ConvergenceClaimError``, ``‖Aψ − q‖/‖q‖ = 1.718``).
    Declared prescribed inflow × Krylov was UNUSABLE — before P2′ as well as
    after it — and only #189 (the law was not a registered ``BC`` kind) kept that
    out of every production driver.
    """
    sn = _het_slab(xmin=WallCondition.uniform(_VALUE))
    sol = _solve(sn, inner)

    got = _gamma_minus(sol, sn, Face(0, -1))

    # Leg 1 — the DELIVERY COUNT, which is what this row is for. ``atol`` is
    # 1e-9 against readings of 0.0 / 2.5 / 5.0: eleven orders of margin, so the
    # three cases stay exactly distinguishable while the message stays readable.
    np.testing.assert_allclose(
        got, _VALUE, rtol=0.0, atol=1e-9,
        err_msg=(
            f"[{inner}] γ₋(xmin) = {got.min():.12f}..{got.max():.12f}, "
            f"expected {_VALUE}. {_VALUE * 2} means the inflow is delivered "
            f"TWICE (an affine operator is back in the B block AND q_∂ carries "
            f"it); 0.0 means the channel is lost."
        ),
    )

    # Leg 2 — the EXACTNESS claim, which differs by path and is MEASURED.
    if inner == "source_iteration":
        # SI writes the source into the inflow slot and sweeps from it, so the
        # converged trace is a COPY of q — bit-exact, and asserted as such.
        np.testing.assert_array_equal(got, _VALUE)
    else:
        # ⚠ Krylov SOLVES the trace rows instead of copying a seed into them, so
        # they carry the ITERATION RESIDUAL. Exactness is not promised even where
        # it is read: `[M]` 2026-08 (P3) this fixture read 18 ULP at 2.5, and
        # `[M]` 2026-10-24 at 471c4737 it reads 0 ULP (in part the sweep-left
        # preconditioner of #200; 11 ULP with it forced to the identity).
        #
        # ⛔ The deviation is bounded by ``inner_tol``, NOT by machine epsilon,
        # and its ULP count is not monotone in the tolerance: `[M]` 2026-10-24,
        # GL-8 ``vac|vac``, inner_tol 1e-13 … 1e-8 reads 0, 5, 104, 39,
        # 196 894 ULP, every reading below 3.6e-3 × q·inner_tol (the table on
        # the boundary-conditions theory page, :ref:`bc-architecture-of-record`
        # links it). So ``nulp=64`` is a budget for THIS module's
        # ``inner_tol = 1e-13`` (pinned in ``_solve``), not a universal
        # floating-point claim. Loosening the solver tolerance
        # here without raising the budget is a legitimate red, and the right
        # response is to re-derive the budget from the new tolerance rather than
        # to inflate this number.
        #
        # Kept in ULP rather than as an ``rtol`` even so: a ULP count reads as a
        # floating-point claim that someone must justify, whereas an ``rtol``
        # invites being scaled off ``inner_tol`` until it spans the 1×/2× gap
        # this row exists to separate.
        np.testing.assert_array_almost_equal_nulp(
            got, np.full(got.shape, _VALUE), nulp=64,
        )
    # The other face declares VACUUM, so its inflow trace is zero. Without this
    # leg the row is green against a q broadcast to every face.
    np.testing.assert_array_equal(
        _gamma_minus(sol, sn, Face(0, +1)), 0.0,
        err_msg=(
            f"[{inner}] γ₋(xmax) is non-zero on a face declaring vacuum — the "
            f"declared source is reaching faces that did not declare it."
        ),
    )


@pytest.mark.parametrize("inner", ["source_iteration", "krylov"])
def test_an_undeclared_face_has_a_zero_inflow_trace(inner: str) -> None:
    r"""PC⁻, the negative control for the row above.

    An all-vacuum mesh under the identical bulk source must read
    :math:`\gamma_-\psi = 0` on both faces. Without this, the keystone would
    pass against an implementation that wrote ``_VALUE`` onto every inflow trace
    unconditionally — and its own second leg could not catch that, because it
    reads the same mesh that declared the source.
    """
    sn = _het_slab()  # nothing declared
    sol = _solve(sn, inner)
    for face in (Face(0, -1), Face(0, +1)):
        np.testing.assert_array_equal(
            _gamma_minus(sol, sn, face), 0.0,
            err_msg=f"[{inner}] γ₋({face}) is non-zero with no law declared",
        )


def test_the_two_user_paths_reach_the_same_fixed_point() -> None:
    r"""Gate B: DECLARING the law and SUPPLYING ``q_∂`` by hand agree.

    The two routes a user can take to the same physics:

    * declare ``WallCondition.uniform(2.5)`` on the face and
      let :meth:`~orpheus.sn.problem.SNProblem.declared_boundary_source` assemble ``q_∂`` (the declaration tier);
    * install vacuum and hand :meth:`prescribed_inflow` the same values
      directly (the channel tier — what the §4.6 MMS does).

    ⭐ **BIT-IDENTICAL, and that is the post-carve claim.** `[M]`
    ``|φ_declared − φ_supplied|_inf = 0.000000e+00``, ``array_equal = True``, on
    both inner solvers at ``‖φ‖ = 6.838442``. After P3 the two routes are not two
    computations that agree — they are ONE float program: both assemble the same
    ``q_∂`` into the same composite RHS, and the realized ``B`` contributes zero
    on both. Nothing is left to differ.

    ⛔ **Do NOT weaken this to a tolerance.** Pre-P3 the same comparison read
    ``1.998e-13`` with ``array_equal = False`` — because *then* the declared route
    delivered through ``B`` while the supplied route delivered through ``q_ext``,
    two genuinely different computations reaching one fixed point. That number
    belongs to the DEFECT, not to the fix, and a gate built on it would be blind
    to the very thing this row exists for: a ``2.9e-14`` relative divergence
    sails through any ``rtol`` scaled off ``inner_tol``. If this row ever needs a
    tolerance again, the two channels have stopped being one program — which is
    the finding, not the noise.

    ⚠ Distinguish this from the keystone's Krylov leg, which is not promised
    exact (it reads 0 ULP at 471c4737 and 18 ULP read at P3, 2026-08). That
    leg compares ``γ₋ψ`` against the *literal* ``2.5``, and on Krylov the trace
    rows are SOLVED rather than copied, so they carry the iteration residual.
    Three different numbers, three different claims — conflating them is how a
    correct gate gets loosened.
    """
    declared = _het_slab(xmin=WallCondition.uniform(_VALUE))
    supplied = _het_slab()  # vacuum everywhere; q_∂ comes in the composite

    phi_declared = np.asarray(
        _solve(declared, "source_iteration").scalar_flux.values
    )
    phi_supplied = np.asarray(
        _solve(supplied, "source_iteration",
               boundary_value=_VALUE).scalar_flux.values
    )
    scale = float(np.max(np.abs(phi_supplied)))
    np.testing.assert_array_equal(
        phi_declared, phi_supplied,
        err_msg=(
            "the law tier and the channel tier no longer produce the same float "
            "program. Post-P3 they must be BIT-identical: both assemble the same "
            "q_∂ into the same composite RHS and the realized B contributes zero "
            "to both. A non-zero difference here means a second delivery path "
            "has reappeared — do NOT relax this to a tolerance (see docstring)."
        ),
    )
    # Activation: the comparison is only meaningful if the inflow MOVED the
    # answer. Against the no-inflow control it must differ substantially.
    phi_vacuum = np.asarray(
        _solve(_het_slab(), "source_iteration").scalar_flux.values
    )
    assert np.max(np.abs(phi_declared - phi_vacuum)) > 1e-3 * max(scale, 1.0), (
        "the inflow barely changed the flux, so this row would pass even if "
        "both legs ignored q_∂ entirely"
    )
