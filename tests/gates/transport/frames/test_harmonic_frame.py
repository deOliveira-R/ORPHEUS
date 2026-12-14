r"""Foundation tests for the :class:`HarmonicFrame` factory and its minted faces.

The F-1 contract (``frame_square_recarve.md``):

* the frame is the SHARED ``(basis, measure)`` operator factory —
  :meth:`from_galerkin` upgrades a generic ``frame_faces.angular_frame(quadrature, L)``
  sharing its basis + measure (table bit-identical), and identity is the
  table's identity (same-pairing frames compare equal);
* the mint verbs (:meth:`flux_analysis_on` / :meth:`source_reconstruction_on`)
  emit BOUND, carrier-typed operator faces — members of the numerics
  :class:`~orpheus.numerics.projection.AnalysisOperator` /
  :class:`~orpheus.numerics.projection.ReconstructionOperator` role family —
  taking at mint time the one input the frame cannot know (the angular field
  space) and deriving the moment codomain once (moment = f(angular, L),
  never the reverse), with the F-0 Parseval-dressed ``basis_space(frame)`` as
  the codomain's SH factor (single source);
* each face's ``apply`` is **bit-identical** to the generic ``np.ndarray``
  face it wraps — the typed seam adds carriers and binding, never a number;
* a wrong carrier raises ``TypeError``; a right-role carrier on a
  content-different space is REFUSED (the bound-operator admission, keeping
  the space-content vocabulary);
* a minted face's ``.H`` is the PHYSICAL Hilbert adjoint on the F-0 metrics —
  the S6-precursor pin ``M.H = R/W`` runs through the TRANSPORT face.

Foundation mark: these verify software invariants (the typed wrapper equals
the raw-face path; which object is bound where); the ``M.H = R/W`` closure is
the F-0 physics relation re-pinned through the transport seam.

Layer DAG Phase 4 (2026-11-01): posed on material meshes and the raw constructors; the row comparing a face's
codomain with the SN problem's factory moved to tests/gates/sn/mesh/test_harmonic_frame_on_the_problem.py.
"""
from __future__ import annotations

from orpheus.numerics.space import FunctionSpace

import numpy as np
import pytest

from orpheus.geometry import StructuredGeometry
from orpheus.mesh import CellsByCount, Mesh2D, Mesher
from orpheus.numerics.basis.indicator_basis import IndicatorBasis
from orpheus.numerics.frame import GalerkinFrame
from orpheus.geometry.manifold import RealSpace
from orpheus.numerics.measure import DiscreteMeasure
from orpheus.numerics.quadrature import Quadrature
from orpheus.transport.mesh.material_mesh import MaterialMesh
from orpheus.transport.phase_spaces import angular_bulk_space
from orpheus.transport.spatial import LinearDiscontinuous
from tests.gates.transport._phase_space_cases import moment_space
from orpheus.transport.fields.angular_flux import AngularFlux
from orpheus.transport.fields.harmonic_moment_flux import HarmonicMomentFlux
from orpheus.transport.frames import HarmonicAnalysisOperator, HarmonicFrame
from orpheus.transport.fields import (
    AngularSourceSink,
    HarmonicMomentSourceSink,
)

from tests.gates.transport._materials import placeholder_materials
from orpheus.numerics import frame_faces
from orpheus.numerics.axis import Declared, BasisKind
from orpheus.geometry.deck import MirrorDeck
from tests.gates.transport._phase_space_cases import posing_quadrature
from tests.gates.transport._phase_space_cases import slab_mesh
from orpheus.numerics.factor import Factor, Kind, Variance
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.space import TensorSpace
from orpheus.numerics.metric import DiagonalMetric
from orpheus.numerics.metric import DenseMetric
from orpheus.numerics.axis import Axis
from tests.gates.numerics._declared_support import whole_on_mod_kernel


pytestmark = pytest.mark.foundation

_L = 2


def _2d_mesh(nx: int = 3, ny: int = 3, ng: int = 1) -> MaterialMesh:
    mesh = Mesh2D(
        edges_x=np.linspace(0, 1, nx + 1),
        edges_y=np.linspace(0, 1, ny + 1),
        mat_map=np.zeros((nx, ny), dtype=int),
        face_roles={"xmin": MirrorDeck(), "xmax": MirrorDeck(), "ymin": MirrorDeck(), "ymax": MirrorDeck()},
    )
    return MaterialMesh(mesh, placeholder_materials(ng=ng))


def _frame(m: MaterialMesh, L: int = _L) -> HarmonicFrame:
    return HarmonicFrame.from_galerkin(frame_faces.angular_frame(posing_quadrature(m), L))


def _angular_values(m: MaterialMesh, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    return rng.standard_normal((posing_quadrature(m).n_ordinates, m.ng, *m.spatial_shape))


def _head(m: MaterialMesh, L: int = _L):
    """The angular head this mesh's frame induces — the SINGLE source of the layout (#429)."""
    return TensorSpace.of_axes(whole_on_mod_kernel(Axis.of_basis(frame_faces.angular_frame(posing_quadrature(m), L).basis), Kind.MEASURE, VarianceChart.DENSITY))


def _moment_values(m: MaterialMesh, seed: int, L: int = _L) -> np.ndarray:
    r"""Random moment values in the HEAD's own layout.

    ⛔ RE-KEYED 2026-09-02 (#429). This built ``(L+1, 2L+1, …)``
    unconditionally — the rectangular spherical-harmonic head — on a
    ``_slab_mesh`` whose rule now binds the FLAT Legendre head ``(L+1,)``.
    Both families stay exercised in this module: ``_slab_mesh`` is flat,
    ``_2d_mesh`` (level-symmetric) is rectangular.
    """
    rng = np.random.default_rng(seed)
    return rng.standard_normal((*_head(m, L).shape, m.ng, *m.spatial_shape))


# ── from_galerkin: a behaviour-identical upgrade; the frame is SHARED ──


class TestFromGalerkin:
    def test_is_a_galerkin_frame_sharing_basis_measure(self) -> None:
        m = slab_mesh()
        gf = frame_faces.angular_frame(posing_quadrature(m), _L)
        frame = HarmonicFrame.from_galerkin(gf)
        assert isinstance(frame, type(gf))  # Liskov: HarmonicFrame IS-A GalerkinFrame
        assert frame.basis is gf.basis
        assert frame.measure is gf.measure
        # the trial table (Yₗᵐ tabulation) is bit-identical
        np.testing.assert_array_equal(frame.table, gf.table)

    def test_inherited_faces_unchanged(self) -> None:
        """The generic ndarray faces are inherited untouched (0-ULP-safe)."""
        m = slab_mesh()
        gf = frame_faces.angular_frame(posing_quadrature(m), _L)
        frame = HarmonicFrame.from_galerkin(gf)
        vals = _angular_values(m, 1)
        np.testing.assert_array_equal(
            frame_faces.FrameAnalysis.of(frame).apply(vals), frame_faces.FrameAnalysis.of(gf).apply(vals),
        )

    def test_a_trial_basis_without_a_truncation_order_is_rejected_at_both_doors(self) -> None:
        """The door is from_galerkin's ONLY remaining job (F-1) — and the
        direct constructor carries the same guard, so a harmonic frame over
        an indicator trial is unspellable, loudly, early. Since #429 tracker
        2.5 the door asks for the TruncatedBasis SURFACE (a truncation
        order), not for one class: the fold's sigma-even harmonics and the
        slab's Legendre basis pass exactly as the full harmonics do."""
        indicator = IndicatorBasis((np.array([0.0, 1.0, 2.0]),), RealSpace(1))
        measure = DiscreteMeasure(
            nodes=np.array([0.5, 1.5]), weights=np.ones(2), support=RealSpace(1),
        )
        with pytest.raises(TypeError, match="truncation order"):
            HarmonicFrame.from_galerkin(GalerkinFrame(indicator, measure))
        with pytest.raises(TypeError, match="truncation order"):
            HarmonicFrame(indicator, measure)  # type: ignore[arg-type]

    def test_same_pairing_frames_compare_equal(self) -> None:
        """The shareability half A1 destroyed: identity is the TABLE's
        identity again — two frames over the same (basis, measure) are the
        same projection, and no field-space binding distinguishes them."""
        m = slab_mesh()
        gf = frame_faces.angular_frame(posing_quadrature(m), _L)
        assert HarmonicFrame.from_galerkin(gf) == HarmonicFrame.from_galerkin(gf)


# ── the mint: bound faces, derived codomain, refusals ──────────────────


class TestMint:
    def test_flux_analysis_face_is_a_bound_role_member(self) -> None:
        m = slab_mesh()
        bulk = angular_bulk_space(m, posing_quadrature(m))
        frame = _frame(m)
        face = frame.flux_analysis_on(bulk)
        from orpheus.numerics.projection import AnalysisOperator

        assert isinstance(face, HarmonicAnalysisOperator)
        assert isinstance(face, AnalysisOperator)
        assert face.domain is bulk   # bound instance, not a copy
        assert face.frame is frame                   # the shared factory


    def test_moment_codomain_shape_against_a_hand_written_literal(self) -> None:
        r"""The EXTERNAL pin (``coding-standards``): the codomain's shape written by HAND, per family.

        This gate's whole value is that its literal is authored independently
        of the frame, so a drift of the single source reds here. ⛔ RE-KEYED
        2026-09-02 (#429): the literal was ``(3, 5, ng, *spatial)`` on the
        SLAB — the full-sphere family the slab bound before the fix. The slab
        now binds the flat Legendre head, so the honest hand-written literal
        there is ``(3, ng, *spatial)``; the rectangular literal MOVES to the
        sphere-rule fixture rather than being deleted, because losing it would
        leave the rectangular family with no external pin at all.
        """
        slab = slab_mesh()
        bulk_slab = angular_bulk_space(slab, posing_quadrature(slab))
        face = _frame(slab).flux_analysis_on(bulk_slab)
        assert face.codomain.shape == (3, slab.ng, *slab.spatial_shape)
        assert HarmonicMomentFlux(values=np.zeros(moment_space(slab, posing_quadrature(slab), _L).shape), space=moment_space(slab, posing_quadrature(slab), _L), L=_L).space.shape == (
            3, slab.ng, *slab.spatial_shape
        )

        sphere = _2d_mesh()
        sphere_face = _frame(sphere).flux_analysis_on(angular_bulk_space(sphere, posing_quadrature(sphere)))
        assert sphere_face.codomain.shape == (3, 5, sphere.ng, *sphere.spatial_shape)
        assert HarmonicMomentFlux(values=np.zeros(moment_space(sphere, posing_quadrature(sphere), _L).shape), space=moment_space(sphere, posing_quadrature(sphere), _L), L=_L).space.shape == (
            3, 5, sphere.ng, *sphere.spatial_shape
        )

    def test_codomain_sh_factor_is_the_frames_parseval_space(self) -> None:
        """The single-source pin: the minted codomain's SH factor IS the
        frame's own F-0-dressed ``basis_space`` object — the Parseval metric
        rides into the product with no re-derivation. (LS4 measures a
        DIAGONAL discrete Gram, so the factor is genuinely dressed here;
        on the slab's DENSE verdict the same read returns the undressed
        continuum space — honest either way, one source both ways.)"""
        m = _2d_mesh()
        bulk = angular_bulk_space(m, posing_quadrature(m))
        frame = _frame(m)
        face = frame.flux_analysis_on(bulk)
        from orpheus.numerics.space import TensorSpace

        assert isinstance(face.codomain, TensorSpace)
        assert face.codomain.sub(face.codomain.labels[0]) == frame_faces.basis_space(frame)

    def test_widened_angular_space_mints_widened_faces(self) -> None:
        """A spatial-moment-widened angular domain (the LD iterate width)
        derives a moment codomain carrying the densified moment factor —
        read off the SPACE at mint time, not off any operand — and the two
        minted faces close the square on the SAME derived moment space."""
        from orpheus.transport.spatial import LinearDiscontinuous

        mesh = Mesher(StructuredGeometry.from_homogeneous(1.0, 0)).partition(
            CellsByCount.uniform_width(4),
        ).mesh
        m = MaterialMesh(mesh, placeholder_materials(ng=2))
        bulk = angular_bulk_space(m, posing_quadrature(m))
        trial = LinearDiscontinuous().trial_space(bulk, m.axes)
        widened = AngularFlux.zeros(trial)
        frame = _frame(m)
        analysis = frame.flux_analysis_on(widened.space)
        assert analysis.domain is widened.space
        moments = analysis.apply(widened)
        assert isinstance(moments, HarmonicMomentFlux)
        assert moments.space is analysis.codomain
        assert moments.spatial_moments_per_axis == 2
        # the square's other minted edge derives the SAME moment space
        recon = frame.source_reconstruction_on(widened.space)
        assert recon.domain == analysis.codomain
        assert recon.codomain is widened.space


# ── the flux-analysis face (M ⊗ I) ─────────────────────────────────────


class TestFluxAnalysisFace:
    def test_apply_bit_identical_and_rides_the_bound_codomain(self) -> None:
        m = slab_mesh()
        bulk = angular_bulk_space(m, posing_quadrature(m))
        frame = _frame(m)
        face = frame.flux_analysis_on(bulk)
        vals = _angular_values(m, 2)
        psi = AngularFlux(values=vals, space=bulk)
        moments = face.apply(psi)
        assert isinstance(moments, HarmonicMomentFlux)
        assert moments.space is face.codomain    # bound codomain, no re-mint
        assert moments.L == _L
        np.testing.assert_array_equal(
            moments.values, frame_faces.FrameAnalysis.of(frame).apply(vals),
        )

    def test_wrong_carrier_raises(self) -> None:
        m = slab_mesh()
        bulk = angular_bulk_space(m, posing_quadrature(m))
        face = _frame(m).flux_analysis_on(bulk)
        moment = HarmonicMomentFlux(values=_moment_values(m, 4), space=moment_space(m, posing_quadrature(m), _L), L=_L)
        with pytest.raises(TypeError, match="unsupported carrier"):
            face.apply(moment)  # type: ignore[arg-type]

    def test_content_different_operand_is_refused(self) -> None:
        """The bound-operator admission (the space-content invariant): a
        right-role carrier riding a content-DIFFERENT space is refused,
        naming both spaces."""
        m = slab_mesh(nx=4)
        bulk = angular_bulk_space(m, posing_quadrature(m))
        other = slab_mesh(nx=5)  # different spatial axis → different space
        face = _frame(m).flux_analysis_on(bulk)
        psi = AngularFlux(values=_angular_values(other, 11), space=angular_bulk_space(other, posing_quadrature(other)))
        with pytest.raises(TypeError, match="bound to angular domain"):
            face.apply(psi)

    def test_transpose_round_trips_the_carriers_and_accepts_values(self) -> None:
        """``apply_transpose`` is the representation transpose: codomain
        carrier → domain carrier, bit-identical to the numerics face; the
        raw-``ndarray`` seam (what ``AdjointOperator`` drives) returns raw
        values."""
        m = slab_mesh()
        bulk = angular_bulk_space(m, posing_quadrature(m))
        frame = _frame(m)
        face = frame.flux_analysis_on(bulk)
        moment = HarmonicMomentFlux(
            values=_moment_values(m, 5), space=face.codomain, L=_L,
            spatial_moments=1,
        )
        back = face.apply_transpose(moment)
        assert isinstance(back, AngularFlux)
        assert back.space is face.domain
        np.testing.assert_array_equal(
            back.values, frame_faces.FrameAnalysis.of(frame).apply_transpose(moment.values),
        )
        np.testing.assert_array_equal(
            face.apply_transpose(moment.values),
            frame_faces.FrameAnalysis.of(frame).apply_transpose(moment.values),
        )

    def test_s6_precursor_the_faces_H_is_the_physical_adjoint(self) -> None:
        r"""``face.H = R/W`` THROUGH the transport face — the S6-precursor pin.

        The minted face's ``.H`` routes the generic ``AdjointOperator``
        sandwich through the BOUND product spaces: the F-0 Parseval SH factor
        on the moment side, the per-axis (quadrature ⊗ cell) measures on the
        angular side. The cell metrics cancel interior (the composite law)
        and the SH closure collapses to the one scalar ``W`` — so the
        transport face's adjoint equals ``FrameReconstruction.of(frame)/W`` exactly
        as the numerics face's does. Runs on the LS4 2-D mesh (DIAGONAL
        verdict — the dressing is live; the slab's DENSE arm has no such
        claim and is pinned separately in ``test_frame.py``).
        """
        m = _2d_mesh()
        bulk = angular_bulk_space(m, posing_quadrature(m))
        frame = _frame(m)
        face = frame.flux_analysis_on(bulk)
        W = float(frame.measure.weights.sum())
        y = _moment_values(m, 6)
        np.testing.assert_allclose(
            face.H.apply(y),
            frame_faces.FrameReconstruction.of(frame).apply(y) / W,
            rtol=1e-12, atol=1e-13,
        )


# ── the source-reconstruction face (R ⊗ I) ─────────────────────────────


class TestSourceReconstructionFace:
    def test_apply_bit_identical_and_rides_the_bound_codomain(self) -> None:
        m = slab_mesh()
        bulk = angular_bulk_space(m, posing_quadrature(m))
        frame = _frame(m)
        face = frame.source_reconstruction_on(bulk)
        vals = _moment_values(m, 6)
        q = HarmonicMomentSourceSink(
            values=vals, space=face.domain, L=_L, spatial_moments=1,
        )
        out = face.apply(q)
        assert isinstance(out, AngularSourceSink)
        assert out.space is bulk
        np.testing.assert_array_equal(
            out.values, frame_faces.FrameReconstruction.of(frame).apply(vals),
        )

    def test_wrong_carrier_raises(self) -> None:
        m = slab_mesh()
        bulk = angular_bulk_space(m, posing_quadrature(m))
        face = _frame(m).source_reconstruction_on(bulk)
        psi = AngularFlux(values=_angular_values(m, 7), space=bulk)
        with pytest.raises(TypeError, match="unsupported carrier"):
            face.apply(psi)  # type: ignore[arg-type]

    def test_content_different_operand_is_refused(self) -> None:
        m = slab_mesh(nx=4)
        bulk = angular_bulk_space(m, posing_quadrature(m))
        other = slab_mesh(nx=5)
        face = _frame(m).source_reconstruction_on(bulk)
        q = HarmonicMomentSourceSink(values=_moment_values(other, 12), space=moment_space(other, posing_quadrature(other), _L), L=_L)
        with pytest.raises(TypeError, match="bound to moment domain"):
            face.apply(q)

    def test_is_adjointable_and_H_is_W_times_M(self) -> None:
        r"""The face ADDS the transpose over the apply-only role, so ``R.H``
        is free — and on the F-0 metrics it is the physical ``W·M``
        (the mirror of the analysis face's S6-precursor pin)."""
        m = _2d_mesh()
        bulk = angular_bulk_space(m, posing_quadrature(m))
        frame = _frame(m)
        face = frame.source_reconstruction_on(bulk)
        assert face.is_adjointable
        W = float(frame.measure.weights.sum())
        v = _angular_values(m, 8)
        np.testing.assert_allclose(
            face.H.apply(v),
            W * frame_faces.FrameAnalysis.of(frame).apply(v),
            rtol=1e-12, atol=1e-13,
        )

    def test_2d_typed_round(self) -> None:
        """2-D smoke on the minted pair: analyse a flux, synthesise a source
        — the two faces the production windowed path composes."""
        m = _2d_mesh()
        bulk = angular_bulk_space(m, posing_quadrature(m))
        frame = _frame(m)
        analysis = frame.flux_analysis_on(bulk)
        recon = frame.source_reconstruction_on(bulk)
        psi = AngularFlux(values=_angular_values(m, 10), space=bulk)
        moments = analysis.apply(psi)
        assert moments.values.shape == (*_head(m).shape, m.ng, *m.spatial_shape)
        assert _head(m).shape == (_L + 1, 2 * _L + 1), "a sphere rule: rectangular"
        q = HarmonicMomentSourceSink(
            values=moments.values, space=recon.domain, L=_L, spatial_moments=1,
        )
        assert isinstance(recon.apply(q), AngularSourceSink)


# ── shareability: one factory, many faces, one table ───────────────────


class TestShareability:
    def test_two_mints_share_the_frame_and_its_table(self) -> None:
        """The 'derived, not independent' guarantee at the array level: every
        face minted from one frame reads the SAME cached table (the F-1
        repair of A1's unshareable factory)."""
        m = slab_mesh()
        bulk = angular_bulk_space(m, posing_quadrature(m))
        frame = _frame(m)
        a = frame.flux_analysis_on(bulk)
        r = frame.source_reconstruction_on(bulk)
        assert a.frame is r.frame is frame
        assert a.frame.table is r.frame.table


class TestP7DenseMetricRidesTheMint:
    def test_the_harmonic_frame_moment_space_carries_the_dense_parseval_metric(self):
        r"""C4 (P7, battery arm M8) — the mint's docstring promises *"the
        Parseval metric rides into the product"*, and until the
        factored-product arm landed that promise silently broke on a
        DENSE-measured frame: the SH factor's matrix metric was dropped
        and the product reverted to Euclidean on that block ([M] the
        pre-repair probe read 33.0 where G ⊗ w gives 109.0). On the
        production-shaped mint (slab GL(4) mesh, L=2 — measured DENSE)
        the moment codomain now carries a metric object whose pairing
        FACTORIZES on separable probes: (SH ⟨·,·⟩_{G⁺}) × (cell
        measure), each factor read independently of the product.
        """
        from orpheus.numerics.basis import GramStructure
        from orpheus.numerics.space import FunctionSpace

        # ⛔ RE-KEYED 2026-09-02 (#429). This rode the slab GL(4) frame at
        # L = 2, whose DENSE verdict was ERR-080's own signature — the forged
        # (mu, 0, 0) nodes made the degenerate m > 0 harmonics linearly
        # dependent, so the Gram was rank-deficient. The repaired slab frame
        # binds the Legendre basis and measures DIAGONAL, so the gate would
        # have gone INERT there (its whole subject is the DENSE arm).
        # ``level_symmetric(4)`` at L = 3 is the production-shaped DENSE mint
        # that replaces it: a sphere rule, harmonic basis, `[M]` verdict DENSE
        # (LS4 at L = 2 measures DIAGONAL, which is why the order moves too).
        m = _2d_mesh()
        bulk = angular_bulk_space(m, posing_quadrature(m))
        L_dense = 3
        frame = HarmonicFrame.from_galerkin(frame_faces.angular_frame(posing_quadrature(m), L_dense))
        assert frame.discrete_gram_structure is GramStructure.DENSE
        assert (
            HarmonicFrame.from_galerkin(frame_faces.angular_frame(posing_quadrature(m), 2))
            .discrete_gram_structure
            is GramStructure.DIAGONAL
        ), "the ORDER is what makes this frame dense — state it, do not assume it"
        moment = frame.flux_analysis_on(bulk).codomain
        assert isinstance(moment.factors[0].form, DenseMetric), "the dense factor was dropped"
        sh = frame_faces.basis_space(frame)
        cell_axes = bulk.axes
        assert cell_axes is not None
        cell = TensorSpace.of_axes(*(Factor.whole_on(_a, Kind.MEASURE, VarianceChart.DENSITY) for _a in cell_axes[1:]))
        rng = np.random.default_rng(5)
        xv = rng.standard_normal(sh.shape)
        yv = rng.standard_normal(sh.shape)
        xc = rng.standard_normal(cell.shape)
        yc = rng.standard_normal(cell.shape)
        x = np.multiply.outer(xv, xc)
        y = np.multiply.outer(yv, yc)
        assert moment.euclidean().inner_product(x, y) == pytest.approx(
            sh.euclidean().inner_product(xv, yv) * cell.euclidean().inner_product(xc, yc), rel=1e-12
        )


# ── CS4c §14.4 — the HUB: interning + the blessed for_space chain ──────


class TestHubInterning:
    """One frame per ``(rule, L)`` as an OBJECT IDENTITY, at both tiers
    (the quadrature's per-L intern of the GalerkinFrame; the transport
    upgrade intern riding the upstream frame's instance dict) — so every
    consumer reaching a frame through the generator channel shares one
    cached table."""

    def test_angular_frame_interns_per_L(self) -> None:
        m = slab_mesh()
        g1, g2 = frame_faces.angular_frame(posing_quadrature(m), _L), frame_faces.angular_frame(posing_quadrature(m), _L)
        assert g1 is g2
        assert frame_faces.angular_frame(posing_quadrature(m), _L + 1) is not g1

    def test_from_galerkin_interns_the_upgrade(self) -> None:
        m = slab_mesh()
        h1 = HarmonicFrame.from_galerkin(frame_faces.angular_frame(posing_quadrature(m), _L))
        h2 = HarmonicFrame.from_galerkin(frame_faces.angular_frame(posing_quadrature(m), _L))
        assert h1 is h2
        assert h1.table is h2.table

    def test_distinct_rule_instances_do_not_share(self) -> None:
        """No false sharing: content-equal but DISTINCT quadrature
        instances mint distinct frames (the #403 hazard direction — the
        intern keys the generator instance, never axis content, because
        axis identity deliberately drops the nodes)."""
        q1 = Quadrature.gauss_legendre(n_ordinates=4)
        q2 = Quadrature.gauss_legendre(n_ordinates=4)
        assert frame_faces.angular_frame(q1, _L) is not frame_faces.angular_frame(q2, _L)

    def test_for_space_is_the_blessed_chain(self) -> None:
        """``for_space(space, L)`` ≡ reach the axis's generator, mint,
        upgrade — and lands on the SAME interned object a direct
        ``from_galerkin(frame_faces.angular_frame(quad, L))`` returns."""
        m = slab_mesh()
        bulk = angular_bulk_space(m, posing_quadrature(m))
        via_space = HarmonicFrame.for_space(bulk, _L)
        via_quad = HarmonicFrame.from_galerkin(frame_faces.angular_frame(posing_quadrature(m), _L))
        assert via_space is via_quad

    def test_for_space_refuses_a_generator_less_axis(self) -> None:
        """The CS5 refusal names both parties (the axis and the asker):
        a space whose angular axis was hand-built carries no generator
        channel — for_space must not invent one."""
        from orpheus.numerics.axis import Axis
        from orpheus.numerics.space import FunctionSpace

        bare = TensorSpace.of_axes(Factor.whole_on(Axis(label="angular", shape=(4,), origin=Declared(BasisKind.NODAL)), Kind.MEASURE, VarianceChart.DENSITY), Factor.whole_on(Axis(label="energy", shape=(2,), origin=Declared(BasisKind.NODAL)), Kind.MEASURE, VarianceChart.DENSITY))
        with pytest.raises(ValueError, match="HarmonicFrame.for_space"):
            HarmonicFrame.for_space(bare, _L)


class TestMomentSpaceOnIsTheSingleSource:
    """``moment_space_on`` is public (CS4c §14.4): the faces' bound ends
    are exactly its reading, so a field minted OUTSIDE from it can never
    drift from what the faces derive."""

    def test_faces_bind_exactly_its_reading(self) -> None:
        m = slab_mesh()
        bulk = angular_bulk_space(m, posing_quadrature(m))
        frame = _frame(m)
        space = bulk
        moment = frame.moment_space_on(space)
        assert frame.flux_analysis_on(space).codomain is moment or (
            frame.flux_analysis_on(space).codomain == moment
        )
        assert frame.source_reconstruction_on(space).domain == moment


# ── moved here by the layer DAG Phase 2 refresh (specs_2r §5) ──


@pytest.mark.parametrize("arm", ["declared", "finite_support"])
def test_O4_for_space_refuses_an_axis_that_is_not_a_direction_measure(arm):
    """The per-consumer refusal, widened to every axis that holds no direction measure (improves
    test_frame_mints_refuse_a_moment_space.py, which builds the moment-space arm only): a declared axis (no stored measure) and a
    measure over a FINITE set. What is refused is the support, not the Python class: a measure on the sphere is admitted
    (``test_O4b``). The fragment pinned is the shortest distinctive one, so the message may be reworded without reddening."""
    from orpheus.numerics.index_set import IndexSet
    from orpheus.transport.frames import HarmonicFrame
    if arm == "declared":
        q = Quadrature.gauss_legendre(4)
        ax = Axis("angular", (q.n_ordinates,), origin=Declared(BasisKind.NODAL, DiagonalMetric(np.asarray(q.weights, float))))
    else:
        ax = Axis.of_measure(DiscreteMeasure(np.arange(4.0).reshape(4, 1), np.ones(4), IndexSet("g", 4)), "angular")
    with pytest.raises(ValueError, match="HarmonicFrame.for_space"):
        HarmonicFrame.for_space(TensorSpace.of_axes(Factor.whole_on(ax, Kind.MEASURE, VarianceChart.DENSITY)), 1)


def test_O4b_for_space_admits_a_bare_direction_measure_axis():
    """A measure on the sphere that is no Quadrature (no fibration, no claims) is a direction set: ``for_space`` answers it. The
    independent anchor is the sphere's own integrals (Lebedev order 7 integrates degree 2 exactly): the frame's metric reproduces
    :math:`\\int d\\Omega = 4\\pi` and :math:`\\int \\mu_i\\mu_j d\\Omega = (4\\pi/3)\\delta_{ij}` on the bare measure."""
    from orpheus.transport.frames import HarmonicFrame
    leb = Quadrature.lebedev(7)
    bare = DiscreteMeasure(np.asarray(leb.nodes).copy(), np.asarray(leb.weights).copy(), leb.support)
    assert type(bare) is DiscreteMeasure
    ax = Axis.of_measure(bare, "angular")
    frame = HarmonicFrame.for_space(TensorSpace.of_axes(Factor.whole_on(ax, Kind.MEASURE, VarianceChart.DENSITY)), 1)
    assert frame.measure is bare   # the frame is bound to the measure object the axis stores
    w, x = np.asarray(bare.weights, float), np.asarray(bare.nodes, float)
    np.testing.assert_allclose(w.sum(), 4.0 * np.pi, rtol=1e-13)
    np.testing.assert_allclose(x.T @ (w[:, None] * x), 4.0 * np.pi / 3.0 * np.eye(3), atol=1e-12)


@pytest.mark.xfail(
    strict=True,
    raises=ValueError,
    reason="moment_space_on still matches the FromQuadrature origin; it is re-spelled on the support in C2 of #794",
)
def test_O4c_moment_space_on_admits_what_for_space_admits():
    """The two doors of one frame follow ONE law, the measure's support: ``moment_space_on`` admits the bare direction measure
    that ``for_space`` admits. Red by design until C2 of #794 re-spells it (the strict xfail flips there)."""
    from orpheus.transport.frames import HarmonicFrame
    leb = Quadrature.lebedev(7)
    bare = DiscreteMeasure(np.asarray(leb.nodes).copy(), np.asarray(leb.weights).copy(), leb.support)
    space = TensorSpace.of_axes(Factor.whole_on(Axis.of_measure(bare, "angular"), Kind.MEASURE, VarianceChart.DENSITY))
    frame = HarmonicFrame.for_space(space, 1)
    frame.moment_space_on(space)
