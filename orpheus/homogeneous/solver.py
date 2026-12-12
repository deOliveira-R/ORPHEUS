r"""Homogeneous infinite-medium reactor eigenvalue solver.

Solves for the neutron spectrum and k-infinity in an infinite homogeneous
medium.  All spatial and angular dependence integrates out; the transport
equation reduces to the pure energy-balance eigenvalue problem

    A φ = (1/k) F φ,
        A = diag(Σ_t) − Σ_s0ᵀ − 2·Σ₂ᵀ,
        F = χ ⊗ νΣ_f,

with k_inf = λ_max(A⁻¹F).

The eigenproblem is spelled in the operator algebra itself (taxonomy step
5b) over the problem's OWN hub, :class:`HomogeneousProblem` (CS4c coda,
ruling R-c1, 2026-09-08): the place the consumed objects live — the pose
space, the mixture-direct kernel and cross-section fields, and the bound
operators built on them — as cached, per-instance state the solver reads
off. The loss operator ``A = C − K_iso`` is the collision diagonal
C = diag(Σ_t) minus the model-shared isotropic energy operators
``IsotropicScattering`` (Σ_s0ᵀ) and ``IsotropicN2N`` (2·Σ₂ᵀ); streaming L
is identically zero in an infinite medium and is dropped. The problem's
TERMINAL OBJECT is the pencil ``(A, F)`` (R-cc2/R-cc5, 2026-09-12: a
Problem builds its pencil as its last step; how the pencil is inverted
is the Strategy's). F is the rank-one fission dyad
:math:`|\chi\rangle\langle\nu\Sigma_f|`, so the resolvent
:math:`K = A^{-1}F` is rank one and its dominant eigenpair is exact in one
solve: :math:`k_\infty = \langle\nu\Sigma_f, A^{-1}\chi\rangle`,
:math:`\varphi \propto A^{-1}\chi` (one eager LU factorization through
:class:`~orpheus.numerics.matrix_inverse_operator.MatrixInverseOperator`).
The operators are the SAME ones the meshed SN solver uses, not a bespoke
matrix (#276).

(n,2n) convention: the (n,2n) reaction is a loss-side multiplicity-2
transfer.  It lives ONLY in A (as 2·Σ₂ᵀ), NOT in the fission production
F — the two emitted neutrons are redistributed by 2·Σ₂, they are not
produced with the fission spectrum χ.  Production is νΣ_f only.

.. seealso:: :ref:`theory-homogeneous` — Key Facts, eigenvalue equations, scattering convention.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property
from typing import TYPE_CHECKING, assert_never

import numpy as np

from orpheus.data.macro_xs.mixture import Mixture
from orpheus.data.materials import energy_axis_of
from orpheus.numerics.axis import Axis, BasisKind, Declared
from orpheus.numerics.axis_marginal import AxisRetractionOperator
from orpheus.numerics.matrix_inverse_operator import MatrixInverseOperator
from orpheus.numerics.operator import pullback_covector
from orpheus.numerics.factor import Factor, FormlessVariance, Kind, Subquotient, Variance
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.space import TensorSpace
from orpheus.transport.fields.cross_section_field import CrossSectionField
from orpheus.transport.fields.scalar_flux import ScalarFlux
from orpheus.transport.kernels import FissionKernel, TransferKernel
from orpheus.transport.material_field import FissionMaterialField, TransferMaterialField
from orpheus.transport.integrated_reaction_rate import IntegratedReactionRate
from orpheus.transport.operators.isotropic_transfer import (
    IsotropicFission,
    IsotropicN2N,
    IsotropicScattering,
)
from orpheus.transport.operators.multiplication_operator import MultiplicationOperator
from orpheus.numerics.gauge import ScaleGauge
from orpheus.numerics.mesh_free_function import values_without_position
from orpheus.numerics.observable import Eigenvalue, FluxIntegral, Observable, PointValue, Ratio
from orpheus.numerics.evidence import Measured
from orpheus.numerics.fredholm import PredictedKernel, Solvable
from orpheus.numerics.outcome import EigenOutcome

if TYPE_CHECKING:
    from orpheus.transport.four_spaces import FourSpaces
    from orpheus.numerics.pencil import OperatorPencil
    from orpheus.numerics.posing import EigenPosing
    from orpheus.numerics.operator import LinearOperator


# ---------------------------------------------------------------------------
# Result container
# ---------------------------------------------------------------------------

@dataclass
class HomogeneousResult:  # concept: solution | role: weld | kind: record | welded: solution, merge
    """Result of a homogeneous infinite reactor calculation.

    The energy-grid diagnostics (``representative_energy``, ``energy_widths``,
    ``lethargy_widths``) are ``None`` when the underlying
    :class:`~orpheus.data.macro_xs.mixture.Mixture` has no physical energy grid
    (synthetic / Sood-style XS, post-Phase-E). In that case ``flux_per_energy`` /
    ``flux_per_lethargy`` raise — the quantities are not defined without a grid.

    These three are the :class:`~orpheus.data.energy_grid.EnergyGrid` value
    object's own properties — ``representative_energy`` is the **geometric** group
    centre :math:`\\sqrt{E_{\\rm up}E_{\\rm lo}}` (the natural abscissa on the log
    energy axis, NOT the arithmetic midpoint) — read from ``mixture.energy_grid``
    rather than re-deriving the group geometry here.
    """

    outcome: EigenOutcome[ScalarFlux]
    """The kind-typed answer (consumers campaign step 3, 2026-09-17): the
    k-eigen question over the 0-D pencil, the gauged representative (a
    :class:`~orpheus.transport.fields.scalar_flux.ScalarFlux` on the posed ``(NG, 1)`` space), λ = k∞ with its one-point trajectory, and the
    :class:`~orpheus.numerics.gauge.ScaleGauge` that fixed the representative
    — the fission production rate νΣf·φ = 100 n/cm³/s, recorded as the
    functional that ran plus its target rather than applied anonymously.
    ``k_inf`` and ``flux`` are READ off it (one storage, the historical names)."""
    representative_energy: np.ndarray | None  # (NG,) — geometric group-centre energies (eV); None if no grid
    energy_widths: np.ndarray | None  # (NG,) — ΔE group widths (eV); None if no grid
    lethargy_widths: np.ndarray | None  # (NG,) — Δu lethargy widths; None if no grid
    sig_prod: float  # one-group production XS (1/cm)
    sig_abs: float  # one-group absorption XS (1/cm)
    mixture: Mixture
    #: The Fredholm verdict on the eigen posing (:mod:`orpheus.numerics.fredholm`), with the
    #: factorisation's reciprocal-condition estimate.
    solvability: Solvable

    @property
    def k_inf(self) -> float:
        r"""The infinite-medium multiplication factor — the outcome's λ under the k map."""
        return self.outcome.keff

    @property
    def flux(self) -> np.ndarray:
        r"""(NG,) — the group fluxes on the gauge's section (νΣf·φ = 100 n/cm³/s).

        A view of the coordinates of the outcome's posed ``(NG, 1)`` member. Its accuracy is
        pinned by ``test_kinf_exact_reference`` (the exact rational flux of
        the float inputs, within a derived forward-error bound)."""
        return self.outcome.state.values[:, 0]

    def read(self, observable: Observable) -> Measured:
        r"""Read one observable off the answer, as production's self-report (#405 P2 step 7a).

        The 0-D answer has no position, so its measure is per unit volume
        (the infinite medium's, :mod:`orpheus.numerics.observable`), in the
        production gauge νΣf·φ = 100: the eigenvalue reads k∞; a flux
        integral of one region's weight returns the integral of the weight
        against the stored state over the pose, :math:`\langle m\otimes w,
        \psi\rangle` (the weight read on a medium with no position,
        :func:`~orpheus.numerics.mesh_free_function.values_without_position`;
        the covector is the weight pulled back through the retraction along
        the spatial axis); on the 0-D pose the point weight is 1 and it is
        :math:`\sum_g w_g\varphi_g`;
        a ratio reads the quotient of its operands' readings; a point value
        is refused. A reading is :class:`~orpheus.numerics.evidence.Measured`:
        a self-report that verification puts on trial, never a guarantee.
        """
        match observable:
            case Eigenvalue():
                return Measured(self.k_inf)
            case FluxIntegral(weight=weight):
                weights = np.array([float(w) for w in values_without_position(weight, self.flux.shape[0])])
                # the pose is re-derived from the mixture: the state's space came from the same function in the solve, so this refuses a stored state replaced by one of another space; it does not compare two derivations
                pose = _pose_space(self.mixture)
                spatial = AxisRetractionOperator.of(pose, "spatial")
                return Measured(pullback_covector(spatial, pose.sub("energy").dual().member(weights)).evaluate(self.outcome.state))
            case Ratio() as ratio:
                return ratio.quotient(self.read)
            case PointValue():
                raise ValueError("HomogeneousResult: a point value names a position, and a 0-D answer has none")
            case _:
                assert_never(observable)

    @property
    def flux_per_energy(self) -> np.ndarray:
        if self.energy_widths is None:
            raise ValueError(
                "flux_per_energy is undefined for synthetic XS without an "
                "energy grid (mixture.eg is None). Build the Mixture from "
                "an Isotope library or pass an explicit eg= to make_mixture."
            )
        return self.flux / self.energy_widths

    @property
    def flux_per_lethargy(self) -> np.ndarray:
        if self.lethargy_widths is None:
            raise ValueError(
                "flux_per_lethargy is undefined for synthetic XS without "
                "an energy grid (mixture.eg is None). Build the Mixture "
                "from an Isotope library or pass an explicit eg= to "
                "make_mixture."
            )
        return self.flux / self.lethargy_widths


# ---------------------------------------------------------------------------
# Solver — k∞ = λ_max(A⁻¹F) over the transport operator algebra
# ---------------------------------------------------------------------------

def _pose_space(mix: Mixture) -> TensorSpace:
    r"""The space the infinite-medium problem poses on: Energy ⊗ the quotient point.

    Minted from the MIXTURE — the problem's own physics — never read off
    a carrier (CS4a K2): the energy axis goes through the ONE energy-arm
    rule (:func:`~orpheus.data.materials.energy_axis_of`, the
    same rule ``MaterialMesh.bulk_space`` routes through, so the two
    spellings cannot diverge), and the spatial factor is the explicit
    quotient point with the COUNTING weight (``weights=None`` — the
    normalized per-unit-volume density convention; the counting-measure
    premise the rate pairing below rests on).

    Since the CS4c coda (R-c1) this is the ONE spelling of the pose: the
    hub's :attr:`HomogeneousProblem.space` calls it, and nothing on the
    homogeneous path builds a carrier any more (a genuine unit-cell
    ``Mesh1D`` carrier's ``bulk_space`` mints an ``==`` space — the
    identity-bridge gate keeps that reference honest).

    **CS4a-R rulings this space's consumers rest on.** The reaction
    rates in :func:`solve_homogeneous_infinite` read the typed
    integrated co-vector
    (:class:`~orpheus.transport.integrated_reaction_rate.IntegratedReactionRate`
    — EE-1, landed CS4b S7; until then they were the tree's only raw
    two-ndarray pairing site, a recorded CS4a deliberate). The ⟨1,φ⟩
    total-flux leg IS this space's own pairing — the integration
    co-vector of the pose, not a reaction rate. And both condensed cross
    sections are spelled as SAME-PAIRING ratios ⟨Σ,φ⟩/⟨1,φ⟩, so they are
    measure-invariant whatever weight a future pose carries (XD-6) — the
    counting weight here is a convention this function states, not a
    contract those ratios depend on.
    """
    energy = energy_axis_of([mix])
    return TensorSpace.of_axes(
        Factor(energy, FormlessVariance.MEASURE, Subquotient.whole(int(np.prod(energy.shape)))),
        # The one-cell counting axis is honestly generator-less (CS5):
        # the infinite-medium pose has no mesh, so no spatial measure
        # object exists to name — ``Declared`` IS the record (ruling 82).
        Factor(
            Axis("spatial", (1,), origin=Declared(BasisKind.NODAL)),
            Variance(Kind.MEASURE, VarianceChart.DENSITY),
            Subquotient.whole(1),
        ),
    )


@dataclass(frozen=True, eq=False)
class HomogeneousProblem:  # concept: hub | role: weld | kind: element | welded: hub, pencil, posing, nullspace, four
    r"""The infinite-medium problem — the HUB the homogeneous family's consumed objects live on.

    Ruled at the CS4c coda (R-c1, the user, 2026-09-08): *"The homogeneous
    problem needs a hub, just like the function SNMesh (future SNProblem)
    currently fulfills, to act as the place the consumed objects live (and
    a save state)."* This is that hub, minted in the solver module for now;
    the carve into a standalone ``HomogeneousProblem`` module with a thin
    Problem → Solution solver is the consumers campaign's, the sibling of
    the ``SNMesh`` → ``SNProblem`` carve that landed at #412 (plan §22.5).

    **What it determines, from its generating datum alone.** A
    :class:`~orpheus.data.macro_xs.mixture.Mixture` is the whole physics
    of an infinite homogeneous medium, so every consumed object is minted
    from it and from nothing else (O1's *honest pose*: no ``[0, 1]`` edges,
    no invented node, no coordinate system on the path — until the coda
    the cross sections came through a fabricated one-cell
    ``MaterialMesh.from_materials`` carrier whose edges, node and chart
    `[M]` nothing consumed):

    * the pose :attr:`space` — Energy ⊗ the quotient point
      (:func:`_pose_space`, the one spelling);
    * the material fields on the quotient point's one-cell :attr:`layout`
      — the scattering and (n,2n) transfer stacks
      (:attr:`scattering`, :attr:`n2n`) and the fission datum
      (:attr:`fission`), each the kernel tier's own mixture-direct mint;
    * the cross-section fields, BORN on the pose
      (:attr:`total_cross_section_field`,
      :attr:`absorption_cross_section_field`,
      :attr:`fission_production_field`) — never re-posed, so a field on a
      space nothing checks is unspellable here;
    * the bound operators on the pose — :attr:`collision`,
      :attr:`isotropic_transfer` (``IsoS + IsoN2N``), :attr:`loss`
      (``C − K_iso``) and :attr:`production` (the fission dyad) — the
      PENCIL ``(A, F)``, the problem's terminal object; the resolvent
      ``A⁻¹F`` is the SOLVER's composition, a Strategy choice, and lives
      on no hub (R-cc5, 2026-09-12 — until then a ``multiplication``
      property held it here) — and the typed reaction-rate co-vectors
      :attr:`production_rate` / :attr:`absorption_rate`.

    **State.** Every consumed object is a ``cached_property`` — minted once
    per instance and then ``is``-identical on every read (the hub is the
    owner: identity is ``is`` WITHIN it), keyed by the mixture in the sense
    that two hubs over equal mixtures mint ``==`` objects (they are two
    owners; ``is`` across them is not a claim). Per-instance, never
    module-scope: a module memo would mask every decoy a gate installs on
    the pose (the verification plan's H-2).

    `[M]` bit-identical to the retired carrier route on the D5 population
    (8 of 8: ``k_inf``, the flux bytes, both rates) and on the operator
    tier (``A``/``F`` against the frozen pre-carve capture) — a re-source,
    not a re-baseline.
    """

    mixture: Mixture

    @property
    def ng(self) -> int:
        """The group count — the mixture's."""
        return self.mixture.ng

    # ── identity: CONTENT of the generating datum (R-cc3, 2026-09-12) ──
    def __eq__(self, other: object) -> bool:
        """Two hubs pose the SAME problem iff their mixtures carry the same
        CONTENT — the one generating datum, compared by
        :class:`~orpheus.data.macro_xs.mixture.Mixture`'s own content
        identity — so a problem over a saved-and-reloaded mixture compares
        equal and can key a registry. The SN hub's identity is the same
        definition over its generating data (`MaterialMesh._identity_key`,
        extended by `SNProblem`); GitHub #459. (Until 2026-09-12 an interim tier
        compared the mixture OBJECT, because ``Mixture`` had no content
        equality and the dataclass default raised.)"""
        if type(other) is not type(self):
            return NotImplemented
        return self.mixture == other.mixture  # type: ignore[attr-defined]

    def __hash__(self) -> int:
        return hash((type(self), self.mixture))

    @cached_property
    def space(self) -> TensorSpace:
        r"""The pose, Energy ⊗ the quotient point — :func:`_pose_space`, the one spelling."""
        return _pose_space(self.mixture)

    @cached_property
    def four_spaces(self) -> "FourSpaces":
        r"""The flux, source, importance and response spaces of the pose (:ref:`spaces-trial-test-four`): the pair of the pose :attr:`space`, on which the solver allocates the flux, with its nodal-function test
        space (:meth:`~orpheus.numerics.space.FunctionSpace.functions`). Nothing is node-tested: the spatial slot is the quotient point, tested by its cell integral."""
        from orpheus.numerics.trial_test import TrialTest
        from orpheus.transport.four_spaces import FourSpaces

        return FourSpaces(TrialTest.nodal(self.space, frozenset()))

    @cached_property
    def layout(self) -> dict[int, tuple[np.ndarray, ...]]:
        r"""The quotient point's one-cell material layout: material ``0`` on cell ``0``."""
        return {0: (np.arange(1),)}

    # ── the material fields (the kernel tier's mixture-direct mints) ────
    @cached_property
    def scattering(self) -> TransferMaterialField:
        r"""The scattering channel's Legendre stack (yield 1) over the layout."""
        return TransferMaterialField({0: TransferKernel.scattering(self.mixture)}, self.layout)

    @cached_property
    def n2n(self) -> TransferMaterialField:
        r"""The (n,2n) channel's Legendre stack (yield 2) over the layout."""
        return TransferMaterialField({0: TransferKernel.n2n(self.mixture)}, self.layout)

    @cached_property
    def fission(self) -> FissionMaterialField:
        r"""The fission datum :math:`\chi \otimes \nu\Sigma_f` over the layout."""
        return FissionMaterialField({0: FissionKernel.from_mixture(self.mixture)}, self.layout)

    # ── the cross-section fields, born on the pose ─────────────────────
    def _field(self, values: np.ndarray) -> CrossSectionField:
        return CrossSectionField(values=np.asarray(values, dtype=float).reshape(self.ng, 1), space=self.space)

    @cached_property
    def total_cross_section_field(self) -> CrossSectionField:
        r""":math:`\Sigma_t` on the pose (1/cm)."""
        return self._field(self.mixture.SigT)

    @cached_property
    def absorption_cross_section_field(self) -> CrossSectionField:
        r""":math:`\Sigma_a` on the pose (1/cm)."""
        return self._field(self.mixture.absorption_xs)

    @cached_property
    def fission_production_field(self) -> CrossSectionField:
        r""":math:`\nu\Sigma_f` on the pose (1/cm) — production, the only fission channel in :math:`F`."""
        return self._field(self.mixture.SigP)

    # ── the bound operators on the pose ────────────────────────────────
    @cached_property
    def collision(self) -> MultiplicationOperator:
        r"""The collision diagonal :math:`C = M[\Sigma_t]` on the pose."""
        return MultiplicationOperator(
            coefficient=self.total_cross_section_field, domain=self.space, codomain=self.space,
        )

    @cached_property
    def isotropic_scattering(self) -> IsotropicScattering:
        r""":math:`\Sigma_{s0}^T` — the isotropic scattering transfer on the pose."""
        return IsotropicScattering(self.scattering.at_order(0), domain=self.space, codomain=self.space)

    @cached_property
    def isotropic_n2n(self) -> IsotropicN2N:
        r""":math:`2\Sigma_2^T` — the (n,2n) transfer on the pose (a loss-side multiplicity-2 channel)."""
        return IsotropicN2N(self.n2n.at_order(0), domain=self.space, codomain=self.space)

    @cached_property
    def isotropic_transfer(self) -> "LinearOperator":
        r""":math:`K_\mathrm{iso} = \Sigma_{s0}^T + 2\Sigma_2^T`."""
        return self.isotropic_scattering + self.isotropic_n2n

    @cached_property
    def pencil(self) -> "OperatorPencil":
        r"""The Problem's LAST step — the pencil :math:`(A, F)` on the hub's space.

        ``OperatorPencil(loss, production)`` (consumers campaign step 2, R-cc2 /
        shape (B), 2026-09-13): the same TYPE the SN hub poses, over this
        hub's two operators; the Strategy composes the resolvent
        (``MatrixInverseOperator(pencil.at(σ))``) — the hub holds no inverse.
        """
        from orpheus.numerics.pencil import OperatorPencil

        return OperatorPencil(self.loss, self.production, kernel=self.predicted_kernel)

    @cached_property
    def eigen_posing(self) -> "EigenPosing":
        r"""The k-eigenvalue question :math:`A\phi = F\phi/k` — the pencil with the k map."""
        from orpheus.numerics.posing import K_MAP, EigenPosing

        return EigenPosing(self.pencil, K_MAP)

    @cached_property
    def loss(self) -> "LinearOperator":
        r"""The loss operator :math:`A = C - K_\mathrm{iso}` for an infinite medium.

        Streaming :math:`L` is identically zero in an infinite medium and
        dropped. Returned UN-materialized (an
        :class:`~orpheus.numerics.operator.OperatorSum`) — the consumer
        chooses the realization: the solver hands it to
        :class:`~orpheus.numerics.matrix_inverse_operator.MatrixInverseOperator`,
        whose constructor densifies it through
        :func:`~orpheus.numerics.assembled_operator.dense` (its structural
        assembly, every term being assemblable; the shape derives from the
        threaded domain) and LU-factors it once.
        Every arm poses on :attr:`space`, so the combination's agreement law
        VALIDATES the spaces instead of skipping them. The terms flatten:
        ``C − K_iso`` is the three-term combination ``C − S − 2Σ₂ᵀ`` (K_iso
        keeps its name as the property above; only its parentheses go), so the
        loss applies as ``(Cx − Sx) − 2Σ₂ᵀx`` (numerics_untangling.md ruling
        54).
        """
        return self.collision - self.isotropic_transfer

    @cached_property
    def predicted_kernel(self) -> PredictedKernel:
        r"""The loss's kernel and annihilators: one mode per absorption-free closed energy class.

        An infinite medium has no faces, so a final class of the
        group-transfer graph with zero net removal on every member never loses
        a neutron, and the loss is singular there
        (:func:`~orpheus.transport.absorbing_chain.absorption_free_closed_classes`,
        declared data only). The modes' values come from the assembled loss:
        the class block's null vector, and the left co-vector on the class and
        its feeders (:meth:`PredictedKernel.of_closed_blocks
        <orpheus.numerics.fredholm.PredictedKernel.of_closed_blocks>`). The
        pose's coordinates are the groups, so a class's degrees of freedom are
        its groups.
        """
        from orpheus.numerics.assembled_operator import dense

        from orpheus.transport.absorbing_chain import absorption_free_closed_classes

        classes = absorption_free_closed_classes([self.mixture], None)
        if not classes:
            return PredictedKernel.trivial(self.space, "no absorption-free closed class: every final energy class "
                                                       "removes neutrons")
        blocks = tuple(
            (np.asarray(cls.members, dtype=np.intp), np.asarray(cls.feeders, dtype=np.intp),
             f"homogeneous_absorption_free_class{'_'.join(map(str, cls.members))}")
            for cls in classes
        )
        return PredictedKernel.of_closed_blocks(
            self.space, dense(self.loss), blocks,
            f"the absorption-free closed classes {[c.members for c in classes]} of an infinite medium",
        )

    @cached_property
    def production(self) -> IsotropicFission:
        r"""The fission production dyad :math:`F = \chi \otimes \nu\Sigma_f` on the pose."""
        return IsotropicFission(self.fission, domain=self.space, codomain=self.space)

    # ── the reaction-rate co-vectors ───────────────────────────────────
    @cached_property
    def production_rate(self) -> IntegratedReactionRate:
        r"""The typed integrated co-vector :math:`\langle\nu\Sigma_f, \cdot\rangle` (EE-1)."""
        return IntegratedReactionRate(self.fission_production_field)

    @cached_property
    def absorption_rate(self) -> IntegratedReactionRate:
        r"""The typed integrated co-vector :math:`\langle\Sigma_a, \cdot\rangle` (EE-1)."""
        return IntegratedReactionRate(self.absorption_cross_section_field)


def solve_homogeneous_infinite(mix: Mixture) -> HomogeneousResult:
    r"""Solve the infinite-medium eigenvalue problem for a homogeneous mixture.

    Poses the pencil on the problem's own hub, :class:`HomogeneousProblem`:
    the loss operator :math:`\mathbf{A} = C - K_\mathrm{iso} =
    \operatorname{diag}(\Sigma_t) - \Sigma_{s0}^{T} - 2\Sigma_2^{T}`
    (model-shared transport operators) and the fission production dyad
    :math:`\mathbf{F} = \chi \otimes \nu\Sigma_f`. Because
    :math:`\mathbf{F}` is rank one, so is :math:`\mathbf{K} =
    \mathbf{A}^{-1}\mathbf{F}`, and its dominant eigenpair is exact:
    :math:`k_\infty = \langle\nu\Sigma_f, \mathbf{A}^{-1}\chi\rangle`
    and the flux spectrum :math:`\varphi \propto \mathbf{A}^{-1}\chi`,
    normalised so the fission production rate
    :math:`\nu\Sigma_f \cdot \varphi = 100` n/cm³/s.

    (n,2n) enters ONLY through :math:`\mathbf{A}` (as :math:`2\Sigma_2^T`),
    never the production :math:`\mathbf{F}` — see the module docstring.

    Parameters
    ----------
    mix : Mixture
        Macroscopic cross sections for the homogeneous medium.

    Returns
    -------
    HomogeneousResult
    """
    # The problem is the HUB (R-c1): the mixture-minted pose, the
    # mixture-direct fields and the bound operators live on it, minted
    # once per instance — the solver only reads.  Nothing is fabricated:
    # no carrier, no [0, 1] edges, no node, no chart (O1's honest pose).
    problem = HomogeneousProblem(mix)
    space = problem.space
    ng = problem.ng

    # k∞ and the flux spectrum φ from the RANK-ONE structure of the pencil.
    # F = |χ⟩⟨νΣf| (the fission dyad: the emission spectrum column times the
    # production-rate row), so K = A⁻¹F = |A⁻¹χ⟩⟨νΣf| is rank one too, and
    # its only non-zero eigenvalue is
    #
    #     k∞ = ⟨νΣf, A⁻¹χ⟩,   with eigenvector   φ ∝ A⁻¹χ
    #
    # (K(A⁻¹χ) = A⁻¹χ ⟨νΣf, A⁻¹χ⟩). It is the dominant one unconditionally:
    # every other eigenvalue of a rank-one operator is 0. The flux A⁻¹χ lies
    # in the positive cone when A is a non-singular M-matrix (A⁻¹ ≥ 0), which
    # holds when every group's removal exceeds its (n,2n) gain; an
    # (n,2n)-dominated group can break that, and then φ, not k, is suspect.
    # The flux is gauged by the hub's production rate below (the same νΣf
    # row as the dyad's ``fission.production_rate``; on the 0-D pose the two
    # agree, and the gauge's is the measure-carrying one). One solve and
    # one contraction give the exact eigenpair — no dense eigen-solver, whose
    # last bits are the platform library's (`[M]` 2026-10-01: a macOS update
    # moved geev's k∞ by 1 ULP on an unchanged tree). The rank one is the
    # model's: the mixture carries one fission spectrum (#549).
    #
    # The STRATEGY: invert the loss by an explicit dense inverse — one eager
    # LU factorization, the realization the exactly-solvable 0-D problem
    # earns (the structure-keyed ``loss.inverse()`` would return the
    # ITERATIVE splitting; constructing the matrix inverse explicitly IS the
    # strategy choice, which is why it lives here and not on the hub).
    fission = problem.production
    # The Fredholm verdict (space-membership U0), the eigen posing's own: on a
    # singular loss it is solvable iff the kernel is the whole pencil's (no
    # fission emission reaches an absorption-free closed class); the
    # inverse is of A + Pi, nonsingular on a semisimple kernel, which returns
    # the minimum-norm member directly and IS the loss itself on a trivial
    # kernel (bit-identical). Its reciprocal-condition estimate is recorded.
    kernel = problem.predicted_kernel
    inverse = MatrixInverseOperator(kernel.deflate(problem.loss))
    solvability = problem.eigen_posing.solvability(conditioning=Measured(inverse.reciprocal_condition))
    phi = inverse.apply(fission.emission_spectrum)
    k_inf = float(fission.production_rate.evaluate(phi).item())

    # The reaction rates are the typed integrated co-vectors ⟨Σx, ·⟩
    # (IntegratedReactionRate — EE-1, landed CS4b S7): production (νΣf)
    # and absorption (Σa), each the φ†=1 degenerate of the homogenization
    # PG bilinear ⟨φ†, M[Σx]φ⟩. The functional's measure authority is its
    # cross section's space, and the hub's fields are BORN on the pose
    # (CS4a K2 — the pose is the measure authority; G2.5's ×2-weighted-
    # pose mutation holds because the rates follow the pose), so the
    # pre-coda ``replace(..., space=space)`` re-poses are gone — there is
    # nothing to re-pose. Production is νΣf ONLY: the (n,2n) reaction is
    # a loss-side transfer folded into A as 2Σ₂ᵀ, never a production
    # channel.
    production_rate = problem.production_rate
    absorption_rate = problem.absorption_rate

    # The GAUGE (consumers campaign step 3, 2026-09-17): the eigenvector is a
    # RAY, and returning a representative is choosing a SECTION of the scale
    # quotient — here the deliberately-named reactor-physics target "fission
    # production rate νΣf·φ = 100 n/cm³/s".  The section is a recorded OBJECT
    # (the functional that ran + its target) on the outcome, not an anonymous
    # rescale: ``apply`` IS ``φ · 100 / ⟨νΣf, φ⟩`` — the arithmetic this line
    # spelled by hand until step 3, bit-for-bit.  The state is the POSED
    # (ng, 1) column, typed as a member of the pose's space, so the rates'
    # membership check holds on every run (a flat (ng,) array cannot even
    # be built into it: the 0.225-for-0.095 class of the space-membership
    # plan is unspellable on this path).
    phi_member = ScalarFlux(values=phi.reshape(ng, 1), space=space)
    gauge = ScaleGauge(production_rate.evaluate, 100.0)
    phi_gauged = gauge.apply(phi_member)
    prod_rate = production_rate.evaluate(phi_gauged)
    abs_rate = absorption_rate.evaluate(phi_gauged)
    # The one-group condensed cross sections are INTENSIVE: σ̄x = ⟨Σx,φ⟩/⟨1,φ⟩.
    # The rate leg reads the XS field's space measure, the flux leg the
    # pose's own pairing — the same measure by the content-equality gate —
    # so a point-weight rescale moves BOTH legs together and the ratio is
    # measure-invariant by construction (CS4a-R ruling XD-6 — a quantity
    # documented as a cross section cannot scale with the point weight;
    # the XD-6 gate scales the weight ×2 and pins rate-moves/ratio-stays).
    # ⟨1,φ⟩ is the pose's integration co-vector ``space.integral``, the
    # flat of the constant function (its coordinates are ones on this
    # nodal pose), not a reaction rate. Bit-identical to the pre-review
    # ``float(phi.sum())`` on the counting point (D5 pins it).
    total_flux = space.integral.evaluate(phi_gauged)

    if mix.eg is None:
        # Synthetic XS — no physical energy grid, so lethargy / per-energy
        # diagnostics are not defined.  k_inf and the flux spectrum still
        # carry meaningful information; only the per-energy plotting path
        # is unavailable.
        representative_energy = None
        energy_widths = None
        lethargy_widths = None
    else:
        # The group geometry is the EnergyGrid value object's own — the
        # GEOMETRIC group centre (the natural log-axis abscissa) and the
        # energy / lethargy widths — read off ``mixture.energy_grid``, NOT
        # re-derived here (single source of the group structure).
        eg = mix.energy_grid
        representative_energy = eg.representative_energy
        energy_widths = eg.energy_widths
        lethargy_widths = eg.lethargy_widths

    # The kind-typed OUTCOME (step 3): the question, the gauged representative,
    # λ = k∞ (a direct solve — a one-point trajectory) and the section that
    # picked the representative.  ``k_inf``/``flux`` are READ off it.
    return HomogeneousResult(
        outcome=EigenOutcome(
            posing=problem.eigen_posing,
            state=phi_gauged,
            lam=k_inf,
            trajectory=(k_inf,),
            gauge=gauge,
        ),
        representative_energy=representative_energy,
        energy_widths=energy_widths,
        lethargy_widths=lethargy_widths,
        sig_prod=prod_rate / total_flux,
        sig_abs=abs_rate / total_flux,
        mixture=mix,
        solvability=solvability,
    )
