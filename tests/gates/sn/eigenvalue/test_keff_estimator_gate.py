r"""#291/#259 — the SN k-estimator cross-engine gate + its mutation teeth.

THE CLAIM UNDER GATE: the reported k is the eigenvalue of the problem
``solve_fixed_source`` poses (only fission scaled by 1/k; scattering and
the (n,2n) emission plain gains) — spelled
``k = R_νΣf / (R_Σa + L − E_2n)`` in :meth:`SNSolver.compute_keff`.

GROUND TRUTH: the converged-fixed-point **map ratio**
``k* = P(Mφ*) / P(φ*)`` with ``M: φ ↦ solve_fixed_source(Fφ)`` — at the
dominant eigenvector ANY positive linear functional gives the
eigenvalue. Structurally independent of the estimator's spelling: it
consumes only the iteration map and a linear functional, never the
absorption/leakage/n2n decomposition under test. (The SN analogue of
the diffusion ``TestEngineCrossGate`` — no vacuum absolute-k anchor
existed in tests/gates/sn before this gate; every prior k assertion consumed
the estimator itself.)

Characterized pre-fix defects this gate REDs on (2026-07-03, pre-fix
@ ``d1daaac``): vacuum slab reported 1.8377 vs true 0.9816 (**+87%**);
het vacuum sphere +22.5%; reflective Σ₂≠0 reported 1.9286 vs true
2.6128 (**−26%**, zero leakage — the R7 convention defect). Post-fix
agreement ≤ 6e-10 at these tolerances.

TEETH (vv discipline — a gate's bite is proven, permanently): the
leakage-drop mutation REDs the vacuum leg and leaves the reflective leg
**bitwise** green (that asymmetry IS the #291 catcher — reflective
faces are a structural zero, never a computed one); the leakage
sign-flip REDs the vacuum leg; the old-convention (n,2n)-in-numerator
mutation REDs the Σ₂≠0 leg; the d=3 transverse-enumeration mutants
(reversed / transposed) red the 3-D vacuum leg, whose face-measure
ARRAY is additionally object-pinned against the boundary layer's
``volumes / Δ_axis`` (Mode-12 discipline). All mutations are
in-process monkeypatches (never a git-checkout revert —
process-discipline rule).

``foundation`` — a solver-invariant claim (estimator ≡ posed problem),
pinned by an exact self-reference, not a literature value.
"""
from __future__ import annotations

from orpheus.transport.fields.cross_section_field import CrossSectionField

import copy
import functools
from typing import NamedTuple

import numpy as np
import pytest

from orpheus.data.macro_xs.synthetic import get_mixture
from orpheus.geometry import CoordSystem, StructuredGeometry
from orpheus.geometry.deck import MirrorDeck
from orpheus.transport.boundary_conditions import WallCondition
from tests.gates._exterior import conditions_for
from orpheus.mesh import CellsByCount, Mesher
from orpheus.numerics.eigenvalue import power_iteration
from orpheus.numerics.quadrature import Quadrature
from orpheus.sn.problem import SNProblem
from orpheus.sn.solver import SNSolver, _as_problem
from orpheus.mesh import AxisMesh
from orpheus.transport.integrated_reaction_rate import IntegratedReactionRate
from dataclasses import replace
from orpheus.geometry.face import Face

pytestmark = pytest.mark.foundation

#: The roles this file's bodies are written in: the tag ``0`` declared the vacuum wall, and the mirror deck (Cartesian only).
_VACUUM = 0
_REFLECTIVE = MirrorDeck()
_CONDITIONS = {0: WallCondition.vacuum()}


def _mesh(regions, bc, coord):
    """regions = [(mat_id, thickness_cm, n_cells), ...]; ``bc`` is the role of every face (``_VACUUM`` or ``_REFLECTIVE``)."""
    geom = StructuredGeometry.from_thicknesses(
        coord=coord,
        thicknesses=tuple(t for _, t, _ in regions),
        mat_ids=tuple(m for m, _, _ in regions),
        face_roles=(bc, bc) if coord is CoordSystem.CARTESIAN else (bc,),
    )
    return Mesher(geom).partition(
        tuple(CellsByCount.uniform_volume(n) for *_, n in regions),
    ).mesh


#: The eigenvalue tolerance ``_solve`` drives every solve with; a gate
#: comparing two solves of one posed problem reads its band from this.
_KEFF_TOL = 1e-9


def _solve(materials, mesh, scattering_order=0, quadrature=None, conditions=None):
    """Converged eigenpair via the production driver, solver retained (``conditions``: the table of the tags ``mesh`` carries)."""
    problem = _as_problem(
        mesh, quadrature if quadrature is not None else Quadrature.gauss_legendre(8),
        materials, scattering_order=scattering_order,
        boundary_conditions=conditions_for(mesh, _CONDITIONS if conditions is None else conditions),
    )
    solver = SNSolver(
        problem,
        keff_tol=_KEFF_TOL, flux_tol=1e-8, max_inner=2000, inner_tol=1e-11,
    )
    _o = power_iteration(solver, max_iter=2000)
    keff, phi = _o.keff, _o.flux_distribution
    return solver, keff, phi


def _map_ratio_kstar(solver, phi):
    """One application of the power-iteration map at the fixed point.

    ``k* = P(Mφ*)/P(φ*)`` — P is the (linear) total production
    functional; at the converged eigenvector the ratio is the dominant
    eigenvalue of the posed problem regardless of the estimator's
    decomposition.
    """
    q = solver.compute_fission_source(phi, 1.0)
    phi_next = solver.solve_fixed_source(q, phi.copy())
    return solver.compute_production_rate(phi_next) / \
        solver.compute_production_rate(phi)


def _mixture_with_n2n():
    """Library fuel + an asymmetric injected Sig2 (the #269 fixture idiom).

    Every macro_xs.synthetic mixture has Sig2 = 0, so the (n,2n) convention leg
    would be vacuously green on library data (vv Mode 10); the asymmetry
    also catches a g_from↔g_to swap.
    """
    from scipy.sparse import csr_matrix

    fuel = copy.deepcopy(get_mixture("A", "2g"))
    sig2 = np.array([[0.0, 0.03], [0.01, 0.0]])
    fuel = replace(fuel, Sig2=[csr_matrix(sig2)], SigT=np.asarray(fuel.SigT) + sig2.sum(axis=1))
    return fuel


# The d=3 vacuum box for the transverse-area-product arm (#291 3-D wire):
# distinct per-axis cell counts AND distinct, strongly non-uniform width
# patterns (x increasing, y decreasing, z mixed — Mode-2 asymmetry), so a
# transposed or reversed transverse enumeration moves the leakage sum O(1)
# instead of cancelling on a symmetric coincidence.
_D3_EDGES = (
    np.array([0.0, 0.3, 0.8, 1.6, 3.0]),   # x: 4 cells, widths ↑
    np.array([0.0, 1.2, 1.9, 2.4]),        # y: 3 cells, widths ↓
    np.array([0.0, 0.9, 1.4]),             # z: 2 cells
)


def _d3_vacuum_sn_mesh():
    axes = tuple(
        AxisMesh(edges=e, role_low=_VACUUM, role_high=_VACUUM) for e in _D3_EDGES
    )
    return SNProblem.from_axes(
        axes, Quadrature.level_symmetric(sn_order=4),
        {0: get_mixture("A", "2g")}, boundary_conditions=conditions_for(axes, _CONDITIONS),
    )


def _d3_vacuum_solve():
    """Converged d=3 all-vacuum eigenpair, solver retained."""
    solver = SNSolver(
        _d3_vacuum_sn_mesh(),
        keff_tol=1e-9, flux_tol=1e-8, max_inner=2000, inner_tol=1e-11,
    )
    _o = power_iteration(solver, max_iter=2000)
    keff, phi = _o.keff, _o.flux_distribution
    return solver, keff, phi


# ═══════════════════════════════════════════════════════════════════════
# The cross-engine gate: reported k ≡ the posed problem's eigenvalue.
# ═══════════════════════════════════════════════════════════════════════


@pytest.mark.verifies("sn-keff-update")
class TestReportedKeffIsThePosedEigenvalue:
    """reported k ≡ map-ratio k* across the BC × Σ₂ defect matrix."""

    RTOL = 5e-8  # measured post-fix agreement ≤ 6e-10; ~80× headroom

    @pytest.mark.verifies("sn-leakage-functional")
    @pytest.mark.catches("ERR-064")
    def test_vacuum_slab(self):
        """[#291] Vacuum-bounded slab — the leakage term is load-bearing.

        Pre-fix this leg reads 1.8377 vs true 0.9816 (+87%): the
        absorption-only denominator reports a near-critical leaky slab
        as strongly supercritical.
        """
        solver, keff, phi = _solve(
            {0: get_mixture("A", "2g")},
            _mesh([(0, 8.0, 40)], _VACUUM, CoordSystem.CARTESIAN),
        )
        k_star = _map_ratio_kstar(solver, phi)
        np.testing.assert_allclose(keff, k_star, rtol=self.RTOL)

    @pytest.mark.verifies("sn-leakage-functional")
    @pytest.mark.catches("ERR-064")
    def test_vacuum_sphere_curvilinear_face_area(self):
        """[#291] Vacuum sphere — pins the 4πR² face-area convention.

        The leakage functional integrates the trace's net current over
        ``MaterialMesh.areas`` — the SAME geometric convention the cell
        volumes integrate under. A missing/extra 4π (vv Mode 3) moves
        the denominator's leakage term ~an order of magnitude and REDs
        this leg.
        """
        solver, keff, phi = _solve(
            {0: get_mixture("A", "2g")},
            _mesh([(0, 4.0, 20)], _VACUUM, CoordSystem.SPHERICAL),
        )
        k_star = _map_ratio_kstar(solver, phi)
        np.testing.assert_allclose(keff, k_star, rtol=self.RTOL)

    @pytest.mark.verifies("sn-leakage-functional")
    def test_vacuum_3d_box_transverse_area_product(self):
        """[#291 d=3 arm] Vacuum box — the transverse-area outer product.

        The d=3 leakage term integrates each face's net current over
        the outer product of the two transverse axes' edge widths in
        ascending-axis order (the ``face_shape`` enumeration). k* (map
        ratio) never consumes the face areas, so on the Mode-2
        asymmetric box any transposed / reversed / wrong-axis
        enumeration moves the reported k off k* (teeth proven in
        ``TestGateTeeth``). This is also the not-slow WIRING pin for
        the d=3 vacuum eigenvalue class (the ERR-069 discipline —
        before the wire, this path raised ``NotImplementedError`` and
        only a slow-tier gate could see it).
        """
        solver, keff, phi = _d3_vacuum_solve()
        k_star = _map_ratio_kstar(solver, phi)
        np.testing.assert_allclose(keff, k_star, rtol=self.RTOL)

    def test_reflective_lattice_bitwise_degenerate(self):
        """Reflective ⟹ the estimator IS the lattice functional, bitwise.

        Reflective faces are a STRUCTURAL zero in the leakage loop
        (skipped, never accumulated) and Σ₂ = 0 makes the emission an
        exact 0.0 — so the reported k must equal the historical
        ``production/absorption`` arithmetic EXACTLY (float ``==``, not
        allclose): ``P/(A + 0.0 − 0.0)`` is the same division. This is
        the pin that keeps every reflective anchor and regression
        snapshot in the suite unmoved by #291.
        """
        solver, keff, phi = _solve(
            {0: get_mixture("A", "2g")},
            _mesh([(0, 8.0, 40)], _REFLECTIVE, CoordSystem.CARTESIAN),
        )
        production = IntegratedReactionRate(
            CrossSectionField.fission_production_of(solver.problem.mat_xs)
        ).evaluate(phi)
        absorption = IntegratedReactionRate(
            CrossSectionField.absorption_of(solver.problem.mat_xs)
        ).evaluate(phi)
        assert keff == production / absorption, (
            f"reflective Σ₂=0 reported k={keff!r} must be BITWISE the "
            f"lattice functional {production / absorption!r} — the "
            f"leakage/n2n terms must be structural zeros, not computed "
            f"±noise."
        )
        # And the lattice functional is the posed eigenvalue here too.
        np.testing.assert_allclose(
            keff, _map_ratio_kstar(solver, phi), rtol=self.RTOL,
        )

    @pytest.mark.catches("ERR-065")
    @pytest.mark.verifies("spaces-pairing-sites-contraction")
    def test_reflective_n2n_convention(self):
        """[R7] Σ₂≠0, zero leakage — the (n,2n) placement is load-bearing.

        Pre-fix this leg reads 1.9286 vs true 2.6128 (−26%): the
        (νΣf+2Σ₂)/Σa spelling equals the posed problem's eigenvalue only
        when Σ₂=0 or k=1. The unified estimator puts the emission on the
        net-removal side and lands on k* for any Σ₂.
        """
        solver, keff, phi = _solve(
            {0: _mixture_with_n2n()},
            _mesh([(0, 8.0, 40)], _REFLECTIVE, CoordSystem.CARTESIAN),
        )
        k_star = _map_ratio_kstar(solver, phi)
        np.testing.assert_allclose(keff, k_star, rtol=self.RTOL)


# ═══════════════════════════════════════════════════════════════════════
# The face-measure OBJECT pin (vv Mode 12: pin the object, not only the
# functional through which the k gate consumes it).
# ═══════════════════════════════════════════════════════════════════════


class TestFaceAreaObjectPin:
    """The ``measure`` of each ``FaceSpec`` of the problem ≡ boundary-layer ``volumes / Δ_axis``, all faces.

    The k gate above sees the face measure only through the leakage
    functional; this pin fixes the ARRAY itself against an
    independently-assembled oracle — the mesh's own cell volumes
    divided by the face axis's boundary width. The shaped ``volumes``
    array carries the mesh's ascending-axis cell enumeration, which is
    exactly the ``face_shape`` enumeration the trace layout uses, so
    agreement here localizes any ordering defect to the exact face
    array instead of a k residual.
    """

    def test_d3_face_measure_matches_volume_ratio_on_all_six_faces(self):
        sn = _d3_vacuum_sn_mesh()
        measures = {spec.key: spec.measure for spec in sn.faces}
        volumes = np.asarray(sn.volumes, dtype=float).reshape(
            sn.spatial_shape
        )
        widths = [np.diff(e) for e in _D3_EDGES]
        for axis, prefix in enumerate("xyz"):
            for face, layer in ((Face(axis, -1), 0), (Face(axis, +1), -1)):
                area = np.asarray(measures[face])
                # Trace authority: the summand is (N, ng, *face_spatial).
                np.testing.assert_equal(
                    area.shape, sn.angular_trace.summand(face).shape[2:],
                    err_msg=f"{face}: face measure vs trace-slot spatial "
                            f"shape",
                )
                oracle = (
                    np.take(volumes, layer, axis=axis) / widths[axis][layer]
                )
                np.testing.assert_allclose(
                    area, oracle, rtol=1e-13,
                    err_msg=f"{face}: face measure vs boundary-layer "
                            f"volumes/Δ oracle",
                )

    def test_d2_face_measure_unchanged_by_the_d3_wire(self):
        """The d=2 arm is the single-axis degenerate of the same body.

        ``reduce(outer, [w])`` IS ``w`` — assert the 2-D face measure
        equals the transverse width vector bitwise, so the #291
        2-D estimator arithmetic reads the transverse widths.
        """
        axes = (
            AxisMesh(edges=_D3_EDGES[0], role_low=_VACUUM, role_high=_VACUUM),
            AxisMesh(edges=_D3_EDGES[1], role_low=_VACUUM, role_high=_VACUUM),
        )
        sn = SNProblem.from_axes(
            axes, Quadrature.level_symmetric(sn_order=4),
            {0: get_mixture("A", "2g")}, boundary_conditions=conditions_for(axes, _CONDITIONS),
        )
        measures = {spec.key: spec.measure for spec in sn.faces}
        np.testing.assert_array_equal(measures[Face(0, -1)], np.diff(_D3_EDGES[1]))
        np.testing.assert_array_equal(measures[Face(1, +1)], np.diff(_D3_EDGES[0]))


# ═══════════════════════════════════════════════════════════════════════
# Mutation teeth — the gate's bite, proven in-process and permanently.
# ═══════════════════════════════════════════════════════════════════════


class TestGateTeeth:
    """Seeded estimator defects MUST red the gate exactly where claimed."""

    def test_leakage_drop_reds_vacuum_stays_bitwise_on_reflective(
        self, monkeypatch,
    ):
        """The #291 catcher asymmetry: drop L ⟹ vacuum REDs, reflective exact.

        With ``_boundary_leakage_rate`` muted to 0.0 the vacuum leg must
        re-develop an O(L/A) ≈ 87% bias against k* — and the reflective
        leg must stay BITWISE identical to the unmutated solve, proving
        the reflective arithmetic never touched the leakage path at all.
        """
        # Reflective reference BEFORE mutation (clean process state).
        _, k_refl_clean, _ = _solve(
            {0: get_mixture("A", "2g")},
            _mesh([(0, 8.0, 40)], _REFLECTIVE, CoordSystem.CARTESIAN),
        )

        with monkeypatch.context() as m:
            m.setattr(
                SNSolver, "_boundary_leakage_rate",
                lambda self, fission_production: 0.0,
            )
            solver, k_vac_mut, phi = _solve(
                {0: get_mixture("A", "2g")},
                _mesh([(0, 8.0, 40)], _VACUUM, CoordSystem.CARTESIAN),
            )
            k_star = _map_ratio_kstar(solver, phi)
            rel_gap = abs(k_vac_mut / k_star - 1.0)
            assert rel_gap > 0.05, (
                f"leakage-drop mutation must re-open the #291 bias on the "
                f"vacuum leg (expected ~0.87 relative), got {rel_gap:.3e} "
                f"— the gate has no teeth against the omission it exists "
                f"to catch."
            )

            _, k_refl_mut, _ = _solve(
                {0: get_mixture("A", "2g")},
                _mesh([(0, 8.0, 40)], _REFLECTIVE, CoordSystem.CARTESIAN),
            )
            assert k_refl_mut == k_refl_clean, (
                f"reflective reported k moved under the leakage-drop "
                f"mutation ({k_refl_mut!r} vs {k_refl_clean!r}) — the "
                f"reflective path is supposed to be a STRUCTURAL zero "
                f"that never evaluates the leakage functional."
            )

    def test_leakage_sign_flip_reds_vacuum(self, monkeypatch):
        """A sign-flipped L (A−L denominator) must red the vacuum leg.

        Detection is accepted in EITHER mode — the flipped denominator
        ``A−L ≈ 0.07`` drives a huge-k / negative-k transient whose
        fission source flips the iterate negative, so the observed
        outcome is the scale-bridge guard RAISING on the degenerate
        state (a crash-RED, the loudest catch); if a variant mutant
        survived to convergence instead, the reported k must disagree
        with k* O(1). The only forbidden outcome is a mutant that
        solves AND matches k*.
        """
        true_rate = SNSolver._boundary_leakage_rate

        with monkeypatch.context() as m:
            m.setattr(
                SNSolver, "_boundary_leakage_rate",
                lambda self, p: -true_rate(self, p),
            )
            try:
                solver, k_mut, phi = _solve(
                    {0: get_mixture("A", "2g")},
                    _mesh([(0, 8.0, 40)], _VACUUM, CoordSystem.CARTESIAN),
                )
            except RuntimeError:
                return  # the guard caught the mutant mid-iteration — RED
            k_star = _map_ratio_kstar(solver, phi)
            assert abs(k_mut / k_star - 1.0) > 0.05, (
                "a sign-flipped leakage term must move the vacuum "
                "reported k O(1) — the gate failed to catch A−L."
            )

    def test_old_convention_reds_n2n_leg(self, monkeypatch):
        """The retired (νΣf+2Σ₂)/Σa spelling must red the Σ₂≠0 leg (R7)."""

        def old_convention_keff(self, flux_distribution):
            production = self.compute_production_rate(flux_distribution)
            absorption = IntegratedReactionRate(
                CrossSectionField.absorption_of(self.problem.mat_xs)
            ).evaluate(flux_distribution)
            return production / absorption

        with monkeypatch.context() as m:
            m.setattr(SNSolver, "compute_keff", old_convention_keff)
            solver, k_mut, phi = _solve(
                {0: _mixture_with_n2n()},
                _mesh([(0, 8.0, 40)], _REFLECTIVE, CoordSystem.CARTESIAN),
            )
            k_star = _map_ratio_kstar(solver, phi)
            assert abs(k_mut / k_star - 1.0) > 0.05, (
                "the old n2n-in-numerator convention must disagree with "
                "the posed eigenvalue on a Σ₂≠0 problem (measured −26% "
                "pre-fix) — the Σ₂≠0 leg failed to catch it."
            )

    def test_transverse_ordering_mutants_red_the_3d_vacuum_leg(
        self, monkeypatch,
    ):
        """d=3 face-measure enumeration mutants must be caught.

        Two mutants of the face measure ``trace_faces`` hands the leakage read, on the Mode-2 asymmetric box:

        * REVERSED — the first transverse axis enumerated descending
          (``measure[::-1]``): shape-silent, value-wrong on the
          non-uniform widths; the reported k must leave the k* band.
        * TRANSPOSED — the transverse axes swapped (``measure.T``): with
          distinct per-axis counts the swapped array has the wrong shape,
          and the accepted detection is a loud crash-RED (``FaceSpec``
          refuses a measure that is not of its cell shape); a square-face
          survivor would have to miss k*. The only forbidden outcome is a
          mutant that solves AND matches k*.
        """
        from orpheus.transport import phase_spaces

        true_faces = phase_spaces.trace_faces

        def mutated(measure_of):
            return lambda mesh: tuple(
                replace(face, measure=measure_of(face.measure)) for face in true_faces(mesh)
            )

        with monkeypatch.context() as m:
            m.setattr(phase_spaces, "trace_faces", mutated(lambda measure: measure[::-1]))
            solver, k_mut, phi = _d3_vacuum_solve()
            k_star = _map_ratio_kstar(solver, phi)
            gap = abs(k_mut / k_star - 1.0)
            assert gap > 100 * TestReportedKeffIsThePosedEigenvalue.RTOL, (
                f"the reversed transverse enumeration must move the d=3 "
                f"reported k off the posed eigenvalue (got relative gap "
                f"{gap:.3e}) — the 3-D vacuum leg has no teeth against "
                f"face-cell ordering defects."
            )

        with monkeypatch.context() as m:
            m.setattr(phase_spaces, "trace_faces", mutated(lambda measure: measure.T))
            try:
                solver, k_mut, phi = _d3_vacuum_solve()
            except ValueError:
                return  # FaceSpec refuses the swapped enumeration — RED
            k_star = _map_ratio_kstar(solver, phi)
            assert abs(k_mut / k_star - 1.0) > \
                100 * TestReportedKeffIsThePosedEigenvalue.RTOL, (
                    "a transposed transverse enumeration survived the "
                    "face constructor AND matched k* — the d=3 vacuum leg has "
                    "no teeth against the axis swap."
                )


# ═══════════════════════════════════════════════════════════════════════
# ERR-094: a face that returns the fraction α < 1 of its outflow leaks
# (1 − α) J⁺, and the reported k must count it.
# ═══════════════════════════════════════════════════════════════════════

_HERE = "tests/gates/sn/eigenvalue/test_keff_estimator_gate.py"
_POSED = f"{_HERE}::TestReportedKeffIsThePosedEigenvalue"
_THE_MIRROR_ACTION = (
    # The hand-written mirror gather at partial weight, bit-exact (it left the retired
    # geometry/test_reemission_closure.py in wave 2's slice S3, 210ccf16).
    "tests/gates/sn/operators/test_sn_boundary_realizer.py::"
    "TestRealizeSpecular::"
    "test_specular_partial_weight_matches_hand_computed"
)
_THE_DIFFUSE_ACTION = (
    # The realized white wall at partial weight against a hand-written cosine-weighted
    # reference (it left the retired geometry/test_reemission_closure.py in wave 2's
    # slice S3, 210ccf16). [M] 2026-10-25, qa: it reddens under a white amplitude
    # alpha -> alpha^2, which the rows resting on it do not see.
    "tests/gates/sn/operators/test_sn_boundary_realizer.py::"
    "TestRealizeWhite::"
    "test_white_partial_weight_matches_weight_times_the_closed_form"
)
_THE_CORNER_ACTION = (
    "tests/gates/sn/operators/test_psi_half_coupling.py::TestB_b_RayBoundary::"
    "test_partial_specular_corner_is_alpha_times_the_mirror"
)

#: The two walls of a face returning the fraction ``alpha`` of its outflow: the specular return (``WallCondition.specular(alpha)``)
#: and the diffuse return (``WallCondition.white(alpha)``), which the same predicate read as a closed face (``[M]`` 2026-09-30
#: below). The mirror deck has no amplitude and is not a row: it is the foundation the alpha = 1 edge rests on. (Until wave 2 the
#: specular wall was ``AlbedoBoundary(alpha, SpecularReturn("x"))`` and the diffuse one ``WhiteBoundary("x", outward_sign, alpha)``,
#: which needed the face's outward normal; a condition is face-agnostic, the realizer reads the face from the site.)
_RETURN_SPELLINGS = {
    "albedo-specular": WallCondition.specular,
    "white": WallCondition.white,
}

#: Fuel (mixture A) on [0, 4] cm, moderator (mixture B) on [4, 6] cm: the
#: two faces see different media, so the two faces' leakages differ and a
#: defect reading one face for both is not cancelled by symmetry.
_FUEL_MODERATOR = {0: get_mixture("A", "2g"), 1: get_mixture("B", "2g")}


def _posed_mesh(shape: str):
    """The three bodies of this section, whose faces carry the tags 0 (``left``, the slab only) and 1 (``right``: the slab's right
    face, and the one outer face of the sphere and the cylinder)."""
    left, right = 0, 1
    if shape == "slab":
        return Mesher(StructuredGeometry.slab(
            (0.0, 4.0, 6.0), (0, 1), left=left, right=right,
        )).partition(
            (CellsByCount.uniform_width(20), CellsByCount.uniform_width(10)),
        ).mesh
    if shape == "sphere":
        return Mesher(StructuredGeometry.sphere(
            (0.0, 4.0), (0,), outer=right,
        )).partition(CellsByCount.uniform_width(20)).mesh
    if shape == "cylinder":
        return Mesher(StructuredGeometry.cylinder(
            (0.0, 6.0), (0,), outer=right,
        )).partition(CellsByCount.uniform_width(12)).mesh
    raise ValueError(shape)


class _Eigenpair(NamedTuple):
    reported_k: float
    map_ratio_k: float
    lattice_functional: float  # production / absorption, no leakage term


@functools.lru_cache(maxsize=None)
def _partial_return_eigenpair(shape: str, left: WallCondition, right: WallCondition) -> _Eigenpair:
    """One converged solve per posed problem, shared by the rows below; ``left`` and ``right`` are the conditions of the tags 0 and 1."""
    quadrature = (
        Quadrature.folded_product(n_mu=4, n_phi=8) if shape == "cylinder"
        else None
    )
    solver, keff, phi = _solve(
        _FUEL_MODERATOR, _posed_mesh(shape), quadrature=quadrature, conditions={0: left, 1: right},
    )
    production = IntegratedReactionRate(
        CrossSectionField.fission_production_of(solver.problem.mat_xs)
    ).evaluate(phi)
    absorption = IntegratedReactionRate(
        CrossSectionField.absorption_of(solver.problem.mat_xs)
    ).evaluate(phi)
    return _Eigenpair(
        float(keff), float(_map_ratio_kstar(solver, phi)),
        float(production / absorption),
    )


def _returning(shape: str, spelling: str, alpha: float) -> _Eigenpair:
    """The eigenpair with the wall ``spelling(alpha)`` on every face."""
    wall = _RETURN_SPELLINGS[spelling]
    return _partial_return_eigenpair(shape, wall(alpha), wall(alpha))


class TestPartialReturnLeakage:
    r"""ERR-094: the leakage term of the SN eigenvalue counts every face whose
    law's response amplitude :math:`\alpha` (the return ratio
    :math:`J^-/J^+`) is not 1.

    The ladder, each rung resting on the ones below it:

    * foundations (reused): the vacuum slab and sphere and the bitwise
      reflective lattice functional above, on which ERR-064 was caught;
    * edges: :math:`\alpha = 0` is the vacuum problem, :math:`\alpha = 1` is
      the closed problem whose estimator is bitwise the lattice functional;
    * interior: :math:`0 < \alpha < 1`, the reported k against the map-ratio
      eigenvalue, which never reads the leakage term;
    * companion: k strictly increasing in :math:`\alpha`.

    The physics value at :math:`0 < \alpha < 1` against a structurally
    independent reference (the trajectory resolvent) is the L1 module
    ``tests/gates/sn/verification/analytical/test_partial_reflector_resolvent.py``;
    the rows here are the estimator's identity with the posed problem, and
    they share the realized boundary operator with the solver, so they are
    blind to an operator realizing the wrong amplitude (``[M]`` 2026-09-30,
    the battery's realizer arm, ``scratch/boundary_ontology/battery_err094.md``).

    Fixtures: two groups (mixtures A and B), Gauss-Legendre 8; the slab is
    fuel on [0, 4] cm and moderator on [4, 6] cm (30 cells), the sphere is
    fuel of radius 4 cm (20 cells), the cylinder fuel of radius 6 cm (12 cells,
    folded product 4 x 8).
    """

    #: The map-ratio band of the ERR-064 rows, at the same solve settings
    #: (``[M]`` 2026-09-30: agreement at most 6.5e-10 on the 11 interior rows).
    RTOL = TestReportedKeffIsThePosedEigenvalue.RTOL

    #: Two solves of one posed problem agree to the eigenvalue tolerance
    #: that drove them; ten times it is the band.
    EDGE_RTOL = 10 * _KEFF_TOL

    _INTERIOR = [
        *[("slab", s, a) for s in ("albedo-specular", "white")
          for a in (0.3, 0.7)],
        *[("sphere", "albedo-specular", a) for a in (0.3, 0.7)],
    ]

    @pytest.mark.rests_on(
        f"{_POSED}::test_vacuum_slab",
        f"{_POSED}::test_vacuum_sphere_curvilinear_face_area",
        f"{_POSED}::test_reflective_lattice_bitwise_degenerate",
        f"{_HERE}::TestPartialReturnLeakage::test_alpha_zero_is_the_vacuum_problem",
        f"{_HERE}::TestPartialReturnLeakage::test_alpha_one_is_the_lattice_functional",
        _THE_MIRROR_ACTION, _THE_DIFFUSE_ACTION,
    )
    @pytest.mark.verifies("sn-leakage-functional")
    @pytest.mark.catches("ERR-094")
    @pytest.mark.parametrize(
        "shape, spelling, alpha", _INTERIOR,
        ids=[f"{sh}-{sp}-{a}" for sh, sp, a in _INTERIOR],
    )
    def test_reported_k_is_the_posed_eigenvalue(self, shape, spelling, alpha):
        r"""Claim kind: THEOREM (the estimator equals the posed problem's
        eigenvalue, whatever the law). Reference: the map ratio
        :math:`P(M\phi^*)/P(\phi^*)`, one more application of the transport
        inverse to the fission source, which never reads the leakage term.

        First red, measured 2026-09-30 with the leakage predicate reverted to
        ``response_kernel.is_zero`` (the defect): reported k against the map
        ratio, slab albedo-specular 1.51527 vs 0.79402 at
        :math:`\alpha = 0.3` (+91 %) and 1.51096 vs 1.06615 at 0.7 (+42 %),
        slab white 1.51501 vs 0.79254 (+91 %) and 1.50977 vs 1.06396 (+42 %),
        sphere 1.77787 vs 0.47292 (+276 %) and 1.82448 vs 0.88317 (+107 %).
        """
        pair = _returning(shape, spelling, alpha)
        np.testing.assert_allclose(
            pair.reported_k, pair.map_ratio_k, rtol=self.RTOL,
            err_msg=(
                f"{shape}, {spelling}({alpha}) on every face: the reported k "
                f"is not the posed eigenvalue, so the leakage term dropped "
                f"(or mis-weighted) the (1 - alpha) of the outflow this law "
                f"does not return (ERR-094)."
            ),
        )

    @pytest.mark.rests_on(
        f"{_POSED}::test_vacuum_slab",
        f"{_HERE}::TestPartialReturnLeakage::test_reported_k_is_the_posed_eigenvalue",
    )
    @pytest.mark.verifies("sn-leakage-functional")
    @pytest.mark.catches("ERR-094")
    def test_two_faces_returning_different_fractions(self):
        r"""The two faces carry two walls of different amplitudes
        (``WallCondition.specular(0.3)`` left,
        ``WallCondition.specular(0.7)`` right) over different
        media, so the leakage sum must read each face's own amplitude. Until
        the reflective cleanup the left wall was spelled
        ``ReflectiveBoundary("x", 0.3)``, the same matrix (``[M]`` 2026-10-01,
        the carry fixture ``eigen_slab_0.3_0.7``: k bitwise equal). First red (``is_zero`` predicate,
        ``[M]`` 2026-09-30): 1.45591 vs 0.84509 (+72 %).
        """
        pair = _partial_return_eigenpair(
            "slab", WallCondition.specular(0.3), WallCondition.specular(0.7),
        )
        np.testing.assert_allclose(
            pair.reported_k, pair.map_ratio_k, rtol=self.RTOL,
            err_msg="slab, albedo-specular(0.3) | albedo-specular(0.7): the "
                    "reported k is not the posed eigenvalue (ERR-094).",
        )

    _ZERO_EDGE = [
        ("slab", "albedo-specular"), ("slab", "white"),
        ("sphere", "albedo-specular"), ("cylinder", "albedo-specular"),
    ]

    @pytest.mark.rests_on(
        f"{_POSED}::test_vacuum_slab",
        f"{_POSED}::test_vacuum_sphere_curvilinear_face_area",
        _THE_CORNER_ACTION,
    )
    @pytest.mark.catches("ERR-094")
    @pytest.mark.parametrize(
        "shape, spelling", _ZERO_EDGE, ids=[f"{a}-{b}" for a, b in _ZERO_EDGE],
    )
    def test_alpha_zero_is_the_vacuum_problem(self, shape, spelling):
        r"""Edge: a face returning nothing is a vacuum face, so the problem
        with :math:`\alpha = 0` is the vacuum problem and its k is the
        vacuum k. ``[M]`` 2026-09-30: equal to the last bit on all 6 rows of
        the then three-spelling table; the cylinder row, spelled
        ``ReflectiveBoundary("x", 0.0)`` until the reflective cleanup, moved
        to the specular wall with its k bitwise unchanged (``[M]`` 2026-10-01,
        the carry fixture ``eigen_cylinder_0.0``).

        What reddens it: on the sphere and the cylinder, the curvilinear
        corner (the off-quadrature :math:`\mu = \pm 1` ray at the outer
        surface) returning its full outflow instead of :math:`\alpha` of it,
        the corner half of ERR-094. ``[M]``: the unscaled corner gives sphere
        0.341797 vs 0.343057 (3.7e-3) and cylinder 0.892467 vs 0.890774
        (1.9e-3). This is the end-to-end witness that the solve consumes the
        corner action; the operator-level catcher is the corner gate this row
        rests on. The slab rows are the control: a slab has no corner, and the
        leakage predicate counted :math:`\alpha = 0` before the fix and after
        it.
        """
        vacuum = _partial_return_eigenpair(shape, WallCondition.vacuum(), WallCondition.vacuum())
        pair = _returning(shape, spelling, 0.0)
        np.testing.assert_allclose(
            pair.reported_k, vacuum.reported_k, rtol=self.EDGE_RTOL,
            err_msg=(
                f"{shape}, {spelling}(0): a face returning nothing must pose "
                f"the vacuum problem; on a curved body a corner that re-emits "
                f"its outflow is the defect (ERR-094)."
            ),
        )

    _ONE_EDGE = [
        ("slab", "albedo-specular"), ("slab", "white"), ("sphere", "albedo-specular"),
    ]

    @pytest.mark.rests_on(f"{_POSED}::test_reflective_lattice_bitwise_degenerate")
    @pytest.mark.parametrize(
        "shape, spelling", _ONE_EDGE, ids=[f"{a}-{b}" for a, b in _ONE_EDGE],
    )
    def test_alpha_one_is_the_lattice_functional(self, shape, spelling):
        r"""Edge: a face returning everything is a structural zero of the
        leakage sum, skipped and never accumulated, so the reported k is
        BITWISE production / absorption, as for the mirror (the foundation
        row). The rows are the spellings other than ``ReflectiveBoundary``
        whose amplitude is 1: they pin that the skip reads the AMPLITUDE. A
        skip spelled "is a perfect mirror" sums the white row's net current
        (round-off) and reds it; a skip removed altogether reds all three
        (``[M]`` the battery, ``scratch/boundary_ontology/battery_err094.md``).
        """
        pair = _returning(shape, spelling, 1.0)
        assert pair.reported_k == pair.lattice_functional, (
            f"{shape}, {spelling}(1): reported k={pair.reported_k!r} must be "
            f"BITWISE the lattice functional {pair.lattice_functional!r}; a "
            f"face returning every particle is a structural zero of the "
            f"leakage sum, never a computed one."
        )

    _ORDERED = [
        ("slab", "albedo-specular"), ("slab", "white"),
        ("sphere", "albedo-specular"),
    ]

    @pytest.mark.rests_on(
        f"{_HERE}::TestPartialReturnLeakage::test_alpha_zero_is_the_vacuum_problem",
        f"{_HERE}::TestPartialReturnLeakage::test_alpha_one_is_the_lattice_functional",
        f"{_HERE}::TestPartialReturnLeakage::test_reported_k_is_the_posed_eigenvalue",
    )
    @pytest.mark.catches("ERR-094")
    @pytest.mark.parametrize(
        "shape, spelling", _ORDERED, ids=[f"{a}-{b}" for a, b in _ORDERED],
    )
    def test_k_rises_with_the_returned_fraction(self, shape, spelling):
        r"""Companion, claim kind THEOREM: the boundary operator
        :math:`\alpha B_1` is non-negative and increasing in :math:`\alpha`,
        so the dominant eigenvalue is non-decreasing in it, strictly here
        because the returned neutrons reach fissile material:
        k(0) < k(0.3) < k(0.7) < k(1).

        ``[M]`` 2026-09-30: slab 0.67922 < 0.79402 < 1.06615 < 1.48880
        (white 0.79254, 1.06396, 1.48601); sphere 0.34306 < 0.47292 <
        0.88317 < 1.87500. With the ``is_zero`` predicate the slab rows red
        (1.51527 > 1.51096 > 1.48880, the order reversed). The sphere rows do
        NOT red under that defect (1.77787 < 1.82448 < 1.87500, still
        increasing): their teeth are the interior rows, and they are kept as
        the ordering's statement on a curved body.
        """
        ks = [_returning(shape, spelling, a).reported_k for a in (0.0, 0.3, 0.7, 1.0)]
        if not np.all(np.diff(ks) > 0.0):
            pytest.fail(
                f"{shape}, {spelling}: k must rise strictly with the returned "
                f"fraction alpha in (0, 0.3, 0.7, 1); got {ks} (ERR-094: a "
                f"leakage term that ignores alpha < 1 breaks the order)."
            )
