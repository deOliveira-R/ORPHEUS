r"""Per-cell update strategy contract for a transport sweep.

The sweep walks the spatial mesh once per ordinate, and for each cell
it solves the same shape of algebraic problem: combine the local
volumetric source, the upstream face flux (and, in curvilinear
geometry, the upstream angular half-flux) with the local total cross
section and a *spatial closure* — Diamond Difference (DD), Linear
Discontinuous (LD), Exponential Characteristic (EC), Step — to
produce the cell-average flux plus the downstream face flux and (for
sphere/cylinder) the downstream angular half-flux.

The cell-update math is **the same algebra** in slab, sphere, and
cylindrical 1-D — only the populated fields of
:class:`StreamingTerms` change; the
remaining ``if`` check in a strategy tests the *structural presence* of a
downstream face (``face_area_downstream > 0.0``), NOT the geometry kind
— and the angular closure's contributions arrive as ASSEMBLED arguments
(P4.9a), never as a thread the scheme inspects (the geometry-as-data collapse is
``docs/theory/foundations/discretization.rst §discretization-space-angle``).
Lifting the closure out of the sweep body into a
:class:`DiscretizationScheme` strategy (Cardinal Rule 2) lets the
cell-update math be unit-tested in isolation, lets closures be swapped
(DD → LD → EC → Step) without touching the sweep driver, and keeps the
closure-specific algebra local to a strategy module.  Concrete strategies
live in sibling modules
(:mod:`~orpheus.transport.spatial.diamond`,
:mod:`~orpheus.transport.spatial.linear_discontinuous`); the sweep consumes
whichever one the mesh selected, via per-visit :class:`CellVisit` packets
from :meth:`SNProblem.dag_walk` that pre-resolve the sweep direction so the
strategy sees no sign-of-:math:`\mu` branching.  The strategy-pattern
rationale and the geometry-blind closure algebra are documented in
``docs/theory/methods/sn/index.rst`` and
``docs/theory/foundations/discretization.rst``.

References
==========

* Lewis, E. E., & Miller, W. F. (1984). *Computational Methods of
  Neutron Transport*.  §5.3 — cell-update closures (Diamond
  Difference, weighted-DD, Linear Discontinuous); §4.5 — the
  Morel--Montry angular closure used for
  :math:`\psi_{n+1/2,\,i}`.
* Lathrop, K., & Carlson, B. (1966). *J. Comp. Phys.* 1:173 — the
  :math:`\alpha` dome recursion that feeds the curvilinear cell
  update; implemented form Hébert (2009) *Applied Reactor Physics*
  §3.9.3 (cylinder) / §3.9.4 (sphere), Eqs. 3.423-3.424, which is
  also the authority for the cell balance and the
  :math:`\Delta A / w` factor.
* Morel, J. E., & Montry, G. R. (1984). *Analysis and Elimination of
  the Discrete-Ordinates Flux Dip*.  Transport Theory and Statistical
  Physics 13(5):615--633 — primary source for the weighted angular
  closure :math:`\tau`; the form implemented is Bailey, Morel & Chang
  (2010), NSE 165(2):149--169, Eqs. (42)/(43).

  ⛔ *Retracted citation (2026-08-27).*  This entry read "Bailey,
  T. S., Adams, M. L., Yang, B., & Zika, M. R. (2009).  A piecewise
  linear finite element discretization of the diffusion equation for
  arbitrary polyhedral grids. JCP 227, 3738-3757.  Eq. 50 (dome
  recursion) and Eq. 74 (Morel--Montry) feed the curvilinear cell
  update."  That is the **wrong Bailey paper** — a piecewise-linear
  FE *diffusion* paper unrelated to curvilinear S\ :sub:`N`.  Issue
  #168 Phase B retracted it across
  ``orpheus/geometry/reduced_operator.py`` (retired 2026-08-28 — its α
  content lives in :mod:`orpheus.sn.angular.redistribution`, the packet
  in this module), :mod:`orpheus.transport.spatial.diamond` and
  :mod:`orpheus.sn.angular.closure`; this module and
  ``docs/theory/methods/sn/index.rst`` were missed.  Full account:
  ``docs/theory/methods/sn/curvilinear_one_group.rst``
  ``§sn-citation-corrections``.
* See also :doc:`/theory/methods/sn/index`, "Cell update
  strategies (the strategy contract)".

See also
========

* :class:`StreamingTerms` — the per-(cell, direction) packet a
  strategy receives; defined in this module (P4.3, 2026-08-28) beside
  the contract that consumes it.
* :class:`~orpheus.sn.mesh.reduced_operator.ReducedStreamingOperator` —
  builds the streaming terms; its ``streaming_terms()`` method is
  the canonical extraction site.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass
from enum import Enum
from functools import cache
from typing import TYPE_CHECKING, Any, ClassVar, Protocol, runtime_checkable

import numpy as np

from orpheus.numerics.basis.interval_legendre_basis import spatial_moment_basis
from orpheus.numerics.factor import Factor, Kind
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.space import factor_tail
from orpheus.numerics.registry import RegistryMixin

if TYPE_CHECKING:  # pragma: no cover
    from ._ubld import D1ClosedForm
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.basis.interval_legendre_basis import TensorProductBasis
    from orpheus.numerics.space import FunctionSpace, TensorSpace
    from orpheus.mesh import Axis1D
    from orpheus.mesh.structured import StructuredMesh


def _curved_words_of(mesh: "StructuredMesh") -> list[str]:
    """The coordinate word of ``mesh`` as a one-element list when some axis of its orbit space is curved (orbit-volume exponent above 1), else empty."""
    from orpheus.geometry import CoordSystem
    from orpheus.geometry.domain import coordinate_word
    from orpheus.mesh.axis import AxisCoord

    quotient = mesh.domain.quotient
    curved = any(quotient.axis_volume(a).exponent > 1 for a in range(mesh.ndim))
    chart = {CoordSystem.SPHERICAL: AxisCoord.RADIAL_SPHERICAL, CoordSystem.CYLINDRICAL: AxisCoord.RADIAL_CYLINDRICAL}
    return [chart[coordinate_word(mesh.domain)].value] if curved else []


# ═══════════════════════════════════════════════════════════════════════
# StreamingTerms — the per-(cell, direction) evaluation point a scheme consumes
# ═══════════════════════════════════════════════════════════════════════

@dataclass(frozen=True, slots=True)
class StreamingTerms:  # concept: streaming | role: component | kind: element
    """Per-(cell, direction) inputs a spatial scheme's cell update consumes.

    ⚠ Not "purely geometric" — that claim stood on this class until
    2026-08-28 and is withdrawn.  The packet is the **evaluation point**
    of a spatial closure for a *directional* method: the cell's metric
    data (``face_area_inner`` / ``face_area_outer`` / ``volume`` — the
    mesh's, single-sourced there) together with the ordinate's
    coordinate (``mu`` / ``abs_mu`` — the quadrature's).  A spatial
    closure is legitimately *parameterized* by direction (DD's
    ``a = 2|mu|A/denom - 1``, LD's ``g = |mu|/h``) without being
    angular-closure-aware.  (⛔ Until P4.7 the packet also carried
    ``delta_A_over_w`` — the ΔA/w spatial ⊗ angular coupling — rebuilt
    per ``(cell, direction)`` inside the sweep loop, a fusion that
    bought nothing at this tier.  The fusion's OWNER is the angular
    closure — ``_dAw_per_level``, minted at construction, P4.9a — and
    the scan cache interns the strategy-side copy formed from its two
    factors at build; the per-packet copy retired at P4.7.)

    All curvature fields are populated for **every** geometry
    (Issue #196 Phase G Step 2.5):

    * **Slab**: neutral-curvature values — ``face_area_inner =
      face_area_outer = 1.0`` (and the closure-owned/cache-interned
      ΔA/w coupling is identically zero there).  The
      Morel–Montry angular weight is NOT carried here (Issue #236
      Step C — it is closure-owned); the neutral slab closure
      (IdentityAngularClosure) supplies τ = 1, α = 0, so the assembled
      angular contributions the caller hands a scheme (P4.9a) are the
      neutral zeros and the M-M contribution never engages.  Plus
      the always-populated ``volume`` and ``abs_mu``.
    * **Sphere / cylinder**: physically-populated curvature fields
      from the dome recursion (the M-M angular weight is closure-owned,
      not carried here — Issue #236 Step C).

    Cylindrical ``abs_mu`` is read from the global ordinate
    ``mu_x[level_indices[mu_level_idx][direction_idx]]`` because
    cylindrical ``direction_idx`` is the within-level azimuthal index
    :math:`m \\in [0, M)`, not the global ordinate.  (The SIGNED
    ``mu`` and the cell ``chord_length`` retired at P4.7 — `[M]` zero
    production readers each; the sweep pre-resolves direction into
    :attr:`CellVisit.face_area_downstream` and the balance enters
    through :math:`\\Sigma_t V` and :math:`|\\mu| A`.)

    Before Step 2.5, slab left the curvature fields as ``None`` and
    cell-update strategies branched on ``alpha_in is None`` to
    discriminate slab from curvilinear.  Step 2.5 retires that
    branch — slab carries neutral curvature so the unified
    cell-balance helper consumes the same packet regardless of
    geometry.  Geometry is data, not control-flow (Cardinal Rule 2
    + Pattern 4: make illegal states unrepresentable).

    Geometric, not direction-resolved
    =================================

    Per Cardinal Rule 2 (architecture), this primitive carries
    **chart-positional** labels — labels that are independent of the
    sweep's marching direction.  The two face-area fields are named
    by their geometric position relative to :math:`r=0`:

    * :attr:`face_area_inner` is :math:`A_{i-1/2}` — the face closer
      to the centre of the geometry (smaller :math:`r`).
    * :attr:`face_area_outer` is :math:`A_{i+1/2}` — the face farther
      from the centre (larger :math:`r`).

    These labels do **not** depend on which way the sweep is
    marching.  For an outward sweep (centre → boundary,
    :math:`\\mu > 0`) the inner face is the upstream / incoming face;
    for an inward sweep (boundary → centre, :math:`\\mu < 0`) the
    outer face is the upstream / incoming face.  The
    sweep-direction resolution — *which* of the two faces is
    "downstream" for a given visit — is the sweep producer's job:
    :class:`CellVisit` packs this packet together with the
    sweep-resolved :attr:`CellVisit.face_area_downstream`, stamped by
    the SN walk.  The packet itself carries no sweep-frame datum.  (⛔
    Two withdrawn clauses, kept per the correction discipline: "and is
    reusable by future MoC / CP / diffusion" stood on this class until
    2026-08-27 — reuse is decided by contract, not by census — and the
    "purely geometric" claim until 2026-08-28.)

    The trailing ``volume`` and ``abs_mu`` fields are populated by
    **all three factories** so that a downstream
    :class:`~orpheus.transport.spatial.scheme.DiscretizationScheme` strategy
    receives a self-contained per-cell, per-direction packet and need
    not reach back into ``SNProblem`` or the ``Quadrature``.  Every
    surviving curvature field is populated for **every** geometry
    (Step 2.5; slab carries neutral values) as a required ``float``
    (Pattern 4), so cell-update strategies consume the same packet
    regardless of chart — geometry is **data, not control-flow**.  Slab
    vs curvilinear is carried by the VALUES (neutral vs physical
    curvature fields; the assembled angular contributions zero vs
    non-neutral), NOT by any flag on this geometry packet — Issue #236
    Step C retired the former M-M ``alpha_in`` / ``alpha_out`` /
    ``tau_mm`` fields (the angular closure owns that data).
    """

    face_area_inner: float
    """:math:`A_{i-1/2}` — area of the **inner** radial face
    (closer to :math:`r=0`).

    Geometric label, independent of sweep direction.  See class
    docstring "Geometric, not direction-resolved".
    """

    face_area_outer: float
    """:math:`A_{i+1/2}` — area of the **outer** radial face
    (farther from :math:`r=0`).

    Geometric label, independent of sweep direction.  See class
    docstring "Geometric, not direction-resolved".
    """

    # Issue #236 Step C: the Morel–Montry ``alpha_in`` / ``alpha_out`` /
    # ``tau_mm`` are NO LONGER carried on the per-cell geometry packet.  The
    # angular weight :math:`\\tau` is an angular-scheme property owned by the
    # MorelMontryAngularSweep angular closure; the derived constants
    # ``c_in`` / ``c_out`` and ``tau`` are stamped on
    # :class:`~orpheus.transport.spatial.scheme.CellVisit`.  The α-dome itself
    # survives on :class:`ReducedStreamingOperator` (``alpha_half`` /
    # ``alpha_per_level``).

    # ``mu_start`` retired 2026-08-26.  It was the middle link of a
    # three-link dead chain: AngularRedistribution.mu_start_per_level ->
    # StreamingTerms.mu_start -> StreamingCoefficientCache.mu_start -> nothing.
    # [M] the terminal had ZERO readers of any kind (no attribute access,
    # no getattr by name), so this field's only production consumer was
    # the WRITE into it -- while its own docstring claimed
    # ``MorelMontryAngularSweep`` consumed it.  The closure does consume a
    # starting direction; it reads the OWNER
    # (``AngularRedistribution.mu_start_per_level``), which is why the
    # claim read as true.  The chain was ERR-058's threading; the un-weld
    # gave the datum one owner and the thread became dead weight.

    volume: float
    """Cell volume :math:`V_i`.

    Populated by all three factories from
    :attr:`~orpheus.mesh.structured.Mesh1D.volumes`: slab uses
    ``mesh.volumes[i]`` (which equals ``widths[i]`` for unit
    cross-section in 1-D Cartesian); sphere uses
    :math:`\\tfrac{4}{3}\\pi(r_{i+1}^3 - r_i^3)`; cylinder uses
    :math:`\\pi(r_{i+1}^2 - r_i^2)` (per unit axial length).  Carried
    on the streaming-terms packet so that the
    :class:`~orpheus.transport.spatial.scheme.DiscretizationScheme` cell-update
    contract receives :math:`V_i` directly without needing access to
    the underlying ``SNProblem``.
    """

    abs_mu: float
    """Absolute primary direction cosine.

    :math:`|\\mu|` for slab and sphere (axial direction cosine);
    :math:`|\\eta|` for cylindrical 1-D radial sweeps (the radial
    direction cosine).  Slab and sphere factories compute this as
    ``abs(quadrature.mu_x[direction_idx])`` — for those geometries
    ``direction_idx`` is the global ordinate index.  The cylindrical
    factory resolves the global ordinate through
    :attr:`~orpheus.sn.angular.redistribution.AngularMeasure.level_indices` because cylindrical
    ``direction_idx`` is the within-level azimuthal index
    :math:`m \\in [0, M)`, not the global ordinate index.  By
    ORPHEUS convention, ``mu_x`` carries :math:`\\mu` for sphere and
    :math:`\\eta` for cylinder, and both are real-valued, so the
    absolute value is always well-defined.

    The cylindrical pure-azimuthal degenerate case (``abs_mu ==
    0``) is signalled by cell-update strategies via
    :attr:`~orpheus.transport.spatial.scheme.CellResult.outgoing_spatial_flux`
    set to ``None`` (no radial face flow on the cell).
    """


# ═══════════════════════════════════════════════════════════════════════
# CellVisit — one visit to one cell during an SN sweep
# ═══════════════════════════════════════════════════════════════════════

@dataclass(frozen=True, slots=True)
class CellVisit:  # concept: scheme | role: part | kind: element
    r"""One visit to one cell during a transport sweep.

    A cell-graph transport sweep (S\ :sub:`N` is the producer today) is
    a topological sort of the **directed cell graph**
    for a given ordinate, where edges are oriented by
    :math:`\mathrm{sign}(\Omega \cdot \hat n_{\text{face}})`.  This
    dataclass is the per-visit packet a
    :class:`DiscretizationScheme` strategy receives — all sweep-direction data
    is **pre-resolved** here.  The strategy sees only the
    upstream/downstream view of this cell, never the geometric
    inner/outer view.

    A **transport-layer** per-cell visit packet — method-generic, not
    SN-only, and (P4.9a) purely SPATIAL: it carries the cell's
    evaluation-point data and the sweep-resolved downstream face.  The
    angular closure's contributions reach a scheme as ASSEMBLED
    arguments of :meth:`DiscretizationScheme.update` / ``residual``
    (``angular_denom_term`` / ``angular_numer_upstream``), never as
    closure-named fields on the visit — the former ``c_in`` / ``c_out``
    / ``tau`` stamp left with the un-weld (the closure owns them; the
    mesh no longer copies closure data onto visits).  SN's mesh is the
    producer today
    (:meth:`orpheus.sn.problem.SNProblem.dag_walk`); any other
    cell-graph transport method may stamp the same packet.  MoC is
    deliberately **not** such a consumer (its per-ray traversal has a
    different mathematical structure — fiber bundles / solution
    sheaves, not a topological sort over a cell graph), so there is no
    shared ``SweepGraph`` Protocol.

    Attributes
    ----------
    cell_idx : int
        Spatial cell index in the SNProblem.  The cell update reads
        ``total_xs[cell_idx]`` and ``source[cell_idx]`` at the call
        site (the strategy itself does not see ``cell_idx``).
    streaming_terms : StreamingTerms
        The per-(cell, direction) evaluation-point packet from
        :class:`~orpheus.sn.mesh.reduced_operator.ReducedStreamingOperator`.
        Carries cell volume, face areas (inner / outer —
        chart-positional labels), the :math:`\Delta A / w`
        redistribution factor, and signed + absolute primary direction
        cosine.  (The former :math:`\alpha` / :math:`\tau_{mm}` fields
        left the packet at #236 Step C — the angular closure owns them.)
    face_area_downstream : float
        **Sweep-direction-resolved**: which of the two cell faces
        (inner or outer) is the downstream face for this visit.
        Issue #196 Phase G Step 2.5 made this float-always (was
        ``float | None``) so the unified cell-balance helper can
        consume one number regardless of geometry.

        * For slab / Cartesian: ``1.0`` — neutral value; the slab
          denominator's ``2|\mu|`` term reads ``2 * abs_mu *
          face_area_downstream = 2|μ|·1``.
        * For curvilinear with :math:`\mu \ge 0` (outward sweep,
          centre → boundary): equals
          ``streaming_terms.face_area_outer``.
        * For curvilinear with :math:`\mu < 0` (inward sweep,
          boundary → centre): equals
          ``streaming_terms.face_area_inner``.
        * For the cylindrical pure-azimuthal degenerate case
          (``abs_mu == 0``): ``0.0`` — the cell has no spatial
          face flow, so the ``2|\mu| A_{\rm down}`` term vanishes
          via ``face_area_downstream = 0`` (geometric truth) rather than via a
          threshold on ``abs_mu``.
    Notes
    -----
    The companion :attr:`UpstreamState.spatial_upstream` is **also**
    sweep-direction-resolved by the orchestrator (it is the flux
    flowing INTO the cell from the previously-visited cell along
    the topological ordering).  Together,
    :attr:`face_area_downstream` and
    :attr:`UpstreamState.spatial_upstream` give the cell-update
    strategy a fully resolved view of "what flows into me, what
    flows out of me" — no sign-of-:math:`\mu` branching inside the
    strategy.

    Frozen + slotted: instances are immutable and lightweight.
    """

    cell_idx: int
    streaming_terms: StreamingTerms
    face_area_downstream: float = 0.0


# ═══════════════════════════════════════════════════════════════════════
# Per-cell input state
# ═══════════════════════════════════════════════════════════════════════

@dataclass(frozen=True, slots=True)
class UpstreamState:  # concept: scheme | role: component | kind: element
    r"""Per-cell input state that a :class:`DiscretizationScheme` consumes.

    Attributes
    ----------
    spatial_upstream :
        Shape ``(ng,)``.  Face flux entering this cell from the
        upstream radial face — :math:`\psi_{i-1/2}` for sphere /
        cylinder; the upstream face flux for slab.  Always populated
        (the sweep always carries a face flux into the cell update).

    P4.9a: the former ``angular_upstream`` field left — the angular
    thread belongs to the angular closure's march, which the SN walk
    applies; a scheme sees the thread only through the assembled
    ``angular_numer_upstream`` argument.

    Frozen + slotted: instances are immutable and lightweight.
    """

    spatial_upstream: np.ndarray


# ═══════════════════════════════════════════════════════════════════════
# Per-cell output state
# ═══════════════════════════════════════════════════════════════════════

@dataclass(frozen=True, slots=True)
class CellResult:  # concept: scheme | role: component | kind: element
    r"""Per-cell output state produced by a :class:`DiscretizationScheme`.

    Attributes
    ----------
    cell_average_flux :
        Shape ``(ng,)``.  The cell-average flux
        :math:`\overline{\psi}_i = \mathrm{numer}/\mathrm{denom}` from
        the closure's algebraic solve.
    outgoing_spatial_flux :
        Shape ``(ng,)`` for the typical case; ``None`` for the
        cylindrical pure-azimuthal degenerate case
        (``streaming_terms.abs_mu == 0``) where the cell has no
        radial face flow.  For Diamond Difference,
        :math:`\psi_{i+1/2} = 2\overline{\psi}_i - \psi_{i-1/2}`.
    P4.9a: the former ``outgoing_angular_state`` field left — a spatial
    scheme closes no angular axis; the walk applies the closure's march
    (:meth:`~orpheus.sn.angular.closure.AngularClosureBase.advance_psi_half`)
    to the returned :attr:`cell_average_flux` itself.

    Frozen + slotted: instances are immutable and lightweight.
    """

    cell_average_flux: np.ndarray
    outgoing_spatial_flux: np.ndarray | None = None


# ═══════════════════════════════════════════════════════════════════════
# Face-transmission damping — the gauge-freedom half that belongs to the
# CLOSURE (the other half is the boundary set; see
# ``SNProblem.reflective_axis_pairs``)
# ═══════════════════════════════════════════════════════════════════════

class FaceModeDamping(Enum):  # concept: scheme | role: annex | kind: record
    r"""Does this closure damp every mode of its own face transmission?

    The three states are genuinely distinct and the third is not a
    failure to be swallowed: ``UNDETERMINED`` means *we could not ask*,
    which is neither "there is freedom" nor "there is none".
    """

    DAMPED = "damped"
    r"""Every face mode decays.  A reflective loop cannot sustain one."""

    UNDAMPED = "undamped"
    r"""Some face mode survives transmission unattenuated (:math:`|\lambda| = 1`).
    Around a closed reflective loop it returns to itself, so the assembled
    loss operator acquires a null space — a GAUGE FREEDOM."""

    UNDETERMINED = "undetermined"
    r"""The closure could not be driven at this dimension.  Callers MUST
    treat this as "unknown", never as :attr:`DAMPED` — the honest response
    is to say so and leave the answer ungauged."""


@dataclass(frozen=True, slots=True)
class FaceTransmissionSpectrum:  # concept: scheme | role: annex | kind: record
    r"""The measured verdict of :meth:`DiscretizationSchemeBase.face_transmission_spectrum`.

    Attributes
    ----------
    damping :
        The three-state verdict.
    spectral_radius :
        :math:`\rho(\Sigma)` — the measured number the verdict rests on.
        ``None`` iff :attr:`FaceModeDamping.UNDETERMINED` (nothing was
        measured; per the ``balance_defect`` discipline, ``None`` means
        *not measured*, never *measured and small*).
    undetermined_because :
        Why the closure could not be driven — carried so the caller's
        warning can name the real obstruction instead of guessing.
        ``None`` unless ``UNDETERMINED``.
    """

    damping: FaceModeDamping
    spectral_radius: float | None = None
    undetermined_because: str | None = None


# ``rho`` is measured EXACTLY 1.0 for an undamped closure (the sawtooth
# eigenvalue is -1 by construction, not by cancellation), so the tolerance
# only absorbs the eigensolver's own noise.
_UNDAMPED_ATOL = 1e-9

# Two deliberately DIFFERENT probe cells.  The classification is a property
# of the CLOSURE, not of a cell — so the two must agree, and a scheme whose
# verdict is cell-dependent is reported UNDETERMINED rather than classified
# from a single lucky draw (`vv-principles` #13: one sample is not a survey).
# Each cell is ``(s_axes, sigma_t)``: the per-axis streaming coefficients
# g_a = |mu_a|/Delta_a (the kernel's ``s_axes``) and the total cross section.
# `[M]` 2026-08-14 diamond_difference reads rho = 1.0000000000 on BOTH;
# linear_discontinuous reads 0.6373008435 / 0.8607021518 — the margin moves
# with the cell, the verdict does not.
_PROBE_CELLS: tuple[tuple[tuple[float, float, float], float], ...] = (
    ((0.7, 1.3, 0.4), 0.9),   # asymmetric streaming, thick
    ((1.0, 1.0, 1.0), 0.3),   # symmetric streaming, thin
)


def _face_transmission_matrix(
    scheme: "DiscretizationSchemeBase",
    ndim: int,
    s_axes: tuple[float, ...],
    sigma_t: float,
) -> np.ndarray:
    r"""Assemble :math:`\Sigma` by driving the closure one unit inflow at a time.

    Column :math:`j` is the outgoing face vector produced by a
    source-free cell whose inflow is the :math:`j`-th face-moment unit
    vector — i.e. the closure's own kernel IS the definition, read
    column by column.  Square of side ``ndim * moments_per_face``.
    ``s_axes`` is the per-axis streaming coefficient
    :math:`g_a = |\mu_a|/\Delta_a`, as the kernel names it, and ``sigma_t``
    the total cross section.  The
    algebra of record for this matrix, and the proof of every verdict it
    feeds, is :mod:`orpheus.derivations.discrete.sn.face_transmission`.
    """
    moments_per_face = scheme.face_moment_count(ndim)
    face_shape = (1, 1, 1) + factor_tail(moments_per_face)
    s_axes_batch = tuple(np.full((1, 1, 1), float(s_axes[a])) for a in range(ndim))
    reaction_xs = np.full((1, 1), float(sigma_t))
    q_cells = np.zeros((1, 1))

    columns = []
    for j in range(ndim * moments_per_face):
        inflow_axis, moment = divmod(j, moments_per_face)
        psi_in = []
        for axis in range(ndim):
            face = np.zeros(face_shape)
            if axis == inflow_axis:
                face.reshape(-1)[moment] = 1.0
            psi_in.append(face)
        _avg, psi_out = scheme.cell_kernel_batch(
            psi_in=tuple(psi_in), s_axes=s_axes_batch,
            reaction_xs=reaction_xs, Q_cells=q_cells,
        )
        columns.append(np.concatenate([np.ravel(o) for o in psi_out]))
    return np.asarray(columns).T


@cache
def _face_transmission_spectrum(
    scheme_type: "type[DiscretizationSchemeBase]", ndim: int,
) -> FaceTransmissionSpectrum:
    r"""Cached per ``(closure, ndim)`` — see :meth:`face_transmission_spectrum`.

    Keyed on the TYPE, not the instance: the verdict is a property of the
    closure and `[M]` does not move with the probe cell, so one
    eigendecomposition serves every mesh, group and iterate.
    """
    scheme = scheme_type()
    radii: list[float] = []
    for s_axes, sigma_t in _PROBE_CELLS:
        try:
            sigma = _face_transmission_matrix(
                scheme, ndim, s_axes[:ndim], sigma_t,
            )
        except Exception as exc:  # the closure cannot be driven here
            return FaceTransmissionSpectrum(
                damping=FaceModeDamping.UNDETERMINED,
                undetermined_because=(
                    f"{scheme_type.__name__} could not be driven at "
                    f"ndim={ndim}: {type(exc).__name__}: {exc}"
                ),
            )
        radii.append(float(np.abs(np.linalg.eigvals(sigma)).max()))

    verdicts = {r >= 1.0 - _UNDAMPED_ATOL for r in radii}
    if len(verdicts) != 1:
        # A cell-DEPENDENT verdict means this predicate does not describe
        # the closure, only the draw — refuse rather than pick one.
        return FaceTransmissionSpectrum(
            damping=FaceModeDamping.UNDETERMINED,
            undetermined_because=(
                f"{scheme_type.__name__} at ndim={ndim} classifies "
                f"differently on the two probe cells (rho = "
                f"{', '.join(f'{r:.10f}' for r in radii)}), so the damping "
                f"is a property of the cell rather than of the closure."
            ),
        )
    return FaceTransmissionSpectrum(
        damping=(
            FaceModeDamping.UNDAMPED if verdicts.pop()
            else FaceModeDamping.DAMPED
        ),
        spectral_radius=max(radii),
    )


# ═══════════════════════════════════════════════════════════════════════
# DiscretizationScheme Protocol
# ═══════════════════════════════════════════════════════════════════════

@runtime_checkable
class DiscretizationScheme(Protocol):  # concept: scheme | role: head | kind: morphism
    r"""Strategy contract for a per-cell SN sweep update.

    Concrete implementations (e.g. :class:`DiamondDifference` shipping
    in Round 2 of Wave C) are ``@dataclass`` instances exposing the
    two class-level traits below and the :meth:`update` method.  The
    contract follows the project's pattern (see
    :class:`~orpheus.numerics.operator.LinearOperator`,
    :class:`~orpheus.sn.angular.closure.AngularClosureBase`,
    :class:`~orpheus.sn.angular.redistribution.AngularMeasure`):
    ``@runtime_checkable Protocol``, satisfied by structural
    typing — concrete strategies do **not** need to inherit.

    Attributes
    ----------
    is_linear : bool
        Whether the closure is linear in the inputs.  Diamond
        Difference is linear; weighted-DD with a flux-dependent
        weight, Step's positivity-fixup, and exponential
        characteristic with a clipped argument are not.  Read-only
        class attribute.
    is_positivity_preserving : bool
        Whether non-negative inputs guarantee non-negative outputs.
        Diamond Difference is **not** positivity preserving (Lewis
        & Miller §5.3); Step is.  Read-only class attribute.
    is_affine_scannable : bool
        Whether the closure admits the closed-form affine recurrence
        :math:`\psi_{\rm out} = a\,\psi_{\rm in} + b` (Blelloch §1.5), the
        cell-average being an affine function of a **single** upstream face
        flux, so the DAG-free *scan* schedules (``CumprodScan``,
        ``ScanMarch``) can consume it.  ``True`` for Diamond Difference;
        ``True`` for Linear-Discontinuous too — its two face moments couple,
        but the local slope is eliminated by the Schur complement, leaving a
        single-upstream recurrence.  ``False`` is the safe default (the scan
        strategies gate their ``supports`` on this trait; a non-scannable
        scheme is routed to the DAG wavefront).  A **single-axis** (1-D
        prefix-scannability) statement, distinct from
        ``transverse_coupling_is_facewise`` (the cross-axis statement).
        Read-only class attribute.
    transverse_coupling_is_facewise : bool
        Whether, in :math:`d \ge 2`, a NON-swept axis couples through a
        **0th-order face value** (a Dirichlet trace) rather than a
        **1st-order slope moment** — equivalently, whether the d-D cell
        closure is **tensor-product separable** into independent per-axis
        1-D scans chained by scalar face traces.  ``True`` for the slopeless
        cell-average closures (Diamond Difference / Step): the transverse
        term folds into the scan's affine source, so a row-march
        (``ScanMarch``) admits them.  ``False`` (the default) for the
        bilinear DG-P1 Linear-Discontinuous closure: its transverse coupling
        is a per-axis slope moment that CANNOT reduce to a single face value,
        so the d-D LD closure is irreducibly axis-coupled and rides the DAG
        wavefront.  Distinct from the single-axis ``is_affine_scannable``;
        the :math:`d \ge 2` scan-march gates on THIS trait
        (``docs/theory/methods/sn/loss_representation.rst §loss-rep-scanmarch-facewise``).
        Read-only class attribute.
    spatial_basis_per_axis : int
        The number of spatial moments the cell closure carries **per spatial
        axis** (its 1-D moment-basis size).  ``1`` for the slopeless
        cell-average closures (Diamond Difference / Step — basis ``{1}``);
        ``2`` for Linear-Discontinuous (Legendre ``{1, P₁}`` per axis).  The
        tensor-product (Kronecker) UBLD structure makes the per-cell
        (:math:`(\text{per\_axis})^d`) and per-face
        (:math:`(\text{per\_axis})^{d-1}`) moment counts dimension-dependent
        derivations of this single per-axis number (per-AXIS, not per-cell:
        LD's per-cell count is dimension-dependent).  The boolean
        ``per_axis > 1`` is the GATE on every multi-moment wiring site;
        DD/Step at ``per_axis == 1`` keep the scalar face + ``psi_avg``
        byte-identical (no trailing length-1 axis appended — #240 D5b).
        Derivation:
        ``docs/theory/methods/sn/cartesian_multid.rst §spatial-moment-space``.
        Read-only class attribute.
    diffusion_limit_consistent : bool
        Whether the scheme's THICK-DIFFUSION limit is a *consistent*
        diffusion discretization for the leading-order scalar flux — the
        SPATIAL half of the (spatial ⊗ angular) diffusion-limit condition.
        ``True`` for Diamond Difference (Larsen–Morel–Miller 1987
        Eq. (4.24)) and full Linear-Discontinuous (Larsen–Morel 1989 Part II
        Eq. (4.16), which requires the slope SOURCE moment :math:`\hat Q`
        threaded); ``False`` (the default) for Step (LMM-1987 Eq. (5.20)).
        This is the SPATIAL axis ONLY; the ANGULAR first-order condition
        lives on the redistribution closure as
        ``beta_first_order_consistent``, and a (scheme, closure) PAIR is
        valid iff both hold
        (:func:`~orpheus.sn.sweep.pairing.pair_diffusion_limit_consistent`).
        ⚠ Do NOT conflate the spatial DD verdict (``True``) with
        DD-in-ANGLE's first-order :math:`\beta`-failure (the curvilinear flux
        dip) — that is an angular-axis result.  Read-only class attribute.
    supports_curvilinear : bool
        Whether the scheme has a CURVILINEAR (sphere/cylinder) cell closure —
        i.e. whether :meth:`update` / :meth:`residual` accept non-neutral
        ASSEMBLED angular contributions (P4.9a: ``angular_denom_term`` /
        ``angular_numer_upstream``) in their balance.
        ``True`` for Diamond Difference; ``False`` (the default) for
        Linear-Discontinuous (the curvilinear LD closure is not yet implemented —
        Issue #158 curvilinear arm / #6; published: Adams-Martin 1992 App. A).  The 1-D sweep-strategy selection
        reads this so a curvilinear mesh paired with a slab-only scheme is
        rejected at SELECTION (a clear reason), rather than passing
        ``supports()`` on the geometry-blind ``is_affine_scannable`` and
        raising mid-sweep.  Read-only class attribute.

    Notes
    -----
    All seven traits are class-level so they can be inspected without
    instantiating the strategy: ``is_linear`` gates stiffness-based closure
    selection; ``is_positivity_preserving`` is the cone-preservation flag
    (honest values, no production reader yet — #390 tracks wiring the
    element predicate ``Field.cone_violations`` as its first consumer);
    ``is_affine_scannable`` gates the 1-D sweep-schedule; and
    ``transverse_coupling_is_facewise`` gates the multi-D scan-march (and a
    future diffusion ADI / line-SOR preconditioner — #240's confirmed next
    consumer).
    """

    is_linear: bool
    is_positivity_preserving: bool
    is_affine_scannable: bool
    transverse_coupling_is_facewise: bool
    spatial_basis_per_axis: int
    diffusion_limit_consistent: bool
    supports_curvilinear: bool

    def update(
        self,
        visit: CellVisit,
        total_xs: np.ndarray,
        source: np.ndarray,
        upstream_state: UpstreamState,
        *,
        angular_denom_term: float = 0.0,
        angular_numer_upstream: np.ndarray | None = None,
    ) -> CellResult:
        r"""Compute the per-cell average flux and the downstream SPATIAL state.

        Parameters
        ----------
        visit :
            One visit to this cell during the sweep.  Contains the
            per-(cell, direction) :class:`StreamingTerms` packet
            (the closure's evaluation point) plus the
            sweep-direction-resolved :attr:`face_area_downstream`.
            Geometry is data, not control-flow (Issue #196 Phase G
            Step 2.5): ``visit.face_area_downstream > 0.0`` signals
            "this cell has a downstream spatial face" (any geometry);
            ``visit.face_area_downstream == 0.0`` signals "no
            spatial face flow" (cylindrical pure-azimuthal
            degenerate).
        total_xs :
            Shape ``(ng,)``.  Per-group total cross section
            :math:`\Sigma_t` on this cell.
        source :
            Shape ``(ng,)``.  Per-group volumetric source
            :math:`Q_i` on this cell, **already weight-normalized**
            by the sweep (the sweep applies its
            :math:`1/\sum_n w_n` factor at the call site so the
            strategy receives the full per-ordinate volumetric
            source ready to plug into the numerator).
        upstream_state :
            Per-cell input state.  See :class:`UpstreamState`.
            ``upstream_state.spatial_upstream`` is the flux flowing
            **into** this cell from the previously-visited cell —
            already sweep-direction-resolved by the orchestrator.
        angular_denom_term :
            Scalar.  The angular closure's ASSEMBLED contribution to the
            cell-balance denominator for this (cell, ordinate) — for the
            Morel--Montry closure, :math:`(\Delta A/w)\,c_{\rm out}`.
            Default ``0.0`` (Cartesian / no angular coupling).  Assembled
            by the CALLER (the SN walk) from closure-minted constants;
            a scheme consumes it as data and never derives it (P4.9a).
        angular_numer_upstream :
            Shape ``(ng,)`` or ``None``.  The closure's assembled
            contribution to the upstream numerator —
            :math:`(\Delta A/w)\,c_{\rm in}\,\psi^a_{m-1/2}` for M-M.
            ``None`` means the zero contribution.

        Returns
        -------
        CellResult
            The cell-average flux + the downstream spatial state
            (``outgoing_spatial_flux is None`` on the
            cylindrical-degenerate visit — the caller skips the
            face-flux update).  P4.9a: no angular output — the walk
            applies the closure's march to ``cell_average_flux``.
        """
        ...

    def residual(
        self,
        cell_avg: np.ndarray,
        visit: CellVisit,
        total_xs: np.ndarray,
        source: np.ndarray,
        upstream_state: UpstreamState,
        *,
        angular_denom_term: float = 0.0,
        angular_numer_upstream: np.ndarray | None = None,
    ) -> np.ndarray:
        r"""Per-cell operator residual :math:`L_{\text{cell}}\,\bar\psi - q`.

        Takes the same assembled angular contributions as :meth:`update`
        (see there).  Companion to :meth:`update`: where ``update`` answers the
        **solve direction** ("given the source and upstream state,
        find the cell-average flux that satisfies the cell balance"),
        :meth:`residual` answers the **apply direction** ("given a
        probe value for the cell-average flux, evaluate the discrete
        per-cell operator action minus the right-hand side").

        Round-trip invariant
        --------------------

        For any ``visit``, ``total_xs``, ``source``, ``upstream_state``::

            result   = strategy.update(visit, total_xs, source,
                                       upstream_state)
            residual = strategy.residual(result.cell_average_flux,
                                         visit, total_xs, source,
                                         upstream_state)
            assert np.allclose(residual, 0.0, atol=1e-13)

        i.e. evaluating the operator residual at the cell-average
        flux returned by ``update`` yields zero to floating-point
        rounding.  This is the strategy-layer apply-vs-solve
        consistency contract.

        Use case
        --------

        The residual is the discrete per-cell operator action used by
        the matvec form ``(L + C).apply(\psi)`` — needed for explicit
        Krylov inner solvers, GMRES preconditioning, and operator-
        algebra composition above the cell-update layer.  At any
        probe point ``cell_avg`` (not necessarily the solved value),
        the residual is the per-group residual of the discretised
        cell-balance equation.

        Parameters
        ----------
        cell_avg :
            Shape ``(ng,)``.  Per-group cell-average flux probe
            point at which the operator residual is evaluated.
        visit :
            Same as :meth:`update` — pre-resolved sweep-direction
            view of the cell.
        total_xs :
            Shape ``(ng,)``.  Per-group total cross section
            :math:`\Sigma_t` on this cell.
        source :
            Shape ``(ng,)``.  Per-group volumetric source on this
            cell, **on the same already-weight-normalised convention
            that** :meth:`update` **consumes**.  The residual is
            affine in this argument (a shift ``source += δ`` shifts
            the residual by ``-δ``).
        upstream_state :
            Per-cell upstream state — same convention as
            :meth:`update`.

        Returns
        -------
        np.ndarray
            Shape ``(ng,)``.  Per-group residual
            :math:`L_{\text{cell}}\,\bar\psi - q`.  Linear in
            ``cell_avg`` (the cell-update closures shipped today are
            all linear; non-linear closures may shadow this with a
            non-linear ``residual``).
        """
        ...

    # NOTE: the scan-family capability methods — ``affine_scan_coefficients``
    # (1-D / curvilinear chain), ``cartesian_scan_coefficients`` +
    # ``reflect_scan_coefficients`` (the multi-D row-march), and the batched
    # kernel pair ``cell_kernel_batch`` / ``residual_kernel_batch`` — are NOT
    # part of this Protocol.  They are OPT-IN capabilities (guarded by the
    # ``is_affine_scannable`` / ``transverse_coupling_is_facewise`` traits and
    # the strategy ``supports`` gates), carried on
    # :class:`DiscretizationSchemeBase` with raising defaults.  The Protocol
    # declares ONLY the universal per-cell contract (``update`` / ``residual``)
    # every scheme MUST provide, so a minimal synthetic scheme passes
    # ``@runtime_checkable`` ``isinstance`` on the two required members alone.


# ═══════════════════════════════════════════════════════════════════════
# DiscretizationSchemeBase — concrete ABC carrying RegistryMixin
# ═══════════════════════════════════════════════════════════════════════


class DiscretizationSchemeBase(RegistryMixin, ABC):  # concept: scheme | role: weld | kind: morphism | welded: scheme, algorithm, transpose
    r"""Concrete abstract base for self-registering cell-update strategies.

    Layered on :class:`RegistryMixin`: strategies that inherit it self-register
    under their ``key=`` class-creation kwarg, gaining name-keyed lookup via
    :meth:`create`.  The :class:`DiscretizationScheme` Protocol stays alongside
    — third-party / synthetic strategies (e.g. test mocks) that do not want to
    inherit can still satisfy the contract by providing the right methods.

    Subclasses MUST declare:

    * ``is_linear: ClassVar[bool]`` — whether the closure is linear
      in the inputs (Diamond Difference is linear; weighted-DD with a
      flux-dependent weight is not).
    * ``is_positivity_preserving: ClassVar[bool]`` — whether
      non-negative inputs guarantee non-negative outputs (Step is
      positivity-preserving; DD is not).
    * :meth:`update` — the per-cell algorithm.

    Notes
    -----

    Adding a new strategy is a one-line edit::

        class Step(DiscretizationSchemeBase, key="step"):
            is_linear: ClassVar[bool] = True
            is_positivity_preserving: ClassVar[bool] = True

            def update(self, visit, total_xs, source, upstream_state):
                ...

    No registry insert; ``DiscretizationSchemeBase.create("step")`` is
    immediately callable.

    Σ-stateless advection–reaction contract
    =======================================

    The coefficient / kernel methods (:meth:`affine_scan_coefficients`,
    :meth:`cell_kernel_batch`, :meth:`residual_kernel_batch`) hold **NO**
    cross-section state — a scheme instance carries no :math:`\Sigma`, no
    materials, no mesh.  The reaction-rate is an EXPLICIT argument
    (``reaction_xs`` on the coefficient + kernel methods; ``total_xs`` on the
    per-cell :meth:`update` / :meth:`residual`), so any consumer may pass an
    arbitrary reaction-rate: SN's :math:`\Sigma_t`, an off-diagonal removal
    :math:`\Sigma_r = \Sigma_t - \Sigma_{s0}`, a diffusion-removal, a
    pure-advection :math:`\Sigma \to 0`.  This is the **model-agnostic
    advection–reaction** spatial discretization the diffusion solver will
    consume (standalone AND as the consistent-DSA preconditioner, #2).
    ``streaming`` / ``s_axes`` are kept distinct from ``reaction_xs`` — the one
    genuine SN/CFD frame conflict (diffusion has no advective :math:`\mu`
    coefficient).  The Step ↔ upwind / DD ↔ central-box / LD ↔ DG-P1-upwind
    reading and the CFD Péclet blend are
    ``docs/theory/foundations/discretization.rst §discretization-closures``;
    the Σ-statelessness teeth are
    :mod:`tests.gates.transport.spatial.test_scheme_reaction_rate_contract`.

    Generic affine reconstruction ops
    =================================

    A consistent affine scheme is fully characterized, per cell, by the three
    :math:`\Sigma_t`-epoch coefficients ``(a, inverse_denom, w)`` from
    :meth:`affine_scan_coefficients` (``a`` the face transmission multiplier,
    ``inverse_denom`` the reciprocal cell-balance diagonal, ``w`` the
    cell-average blend weight — DD's ``½``, LD's ``1/(1+k)``).  Both the scan
    SOLVE and the matvec APPLY consume those coefficients through the generic
    base staticmethods (:meth:`source_emission`, :meth:`cell_average`,
    :meth:`outgoing_face_from_average`; the reverse walks ride the matching
    VJP :meth:`outgoing_face_from_average_transpose`, #311) — pure functions
    of the faces / source and ``w``, no instance state — so the
    discretization math lives in exactly
    one place per scheme (its :meth:`affine_scan_coefficients` + these shared
    staticmethods), never duplicated in a sweep body (Cardinal Rule 2).  The
    universality of the convex face blend
    :math:`\bar\psi = (1-w)\psi_{\rm in} + w\,\psi_{\rm out}` (exactness on a
    constant flux forces the two weights to sum to one, leaving ``w`` the only
    free per-cell number) and its outflow inverse are
    ``docs/theory/foundations/discretization.rst §discretization-closures``.

    The coefficients are in the ×V "denom" convention (``inverse_denom = 1/S``
    with ``S`` the ×V cell-balance diagonal) — the convention the scan cache
    (:class:`~orpheus.sn.sweep.cache.CollisionCache`) uses; the matvec APPLY
    instead rides the scheme's ÷V ``g=|μ|/Δ`` :meth:`residual_kernel_batch`
    UNIFORMLY (every affine scheme, no per-scheme matvec branch — #158/#240).

    At ``w=½`` (Diamond Difference) the scan SOLVE ops are **byte-identical**
    to the pre-coefficient-model closures (``÷½`` is an exact power-of-2
    ``×2``), so DD's scan snapshots stay strict (the
    ``tests/gates/sn/sweep/core -W error::DriftWarning`` gate).  DD's matvec APPLY is
    a deliberate principled ~1-ULP re-baseline onto the ÷V kernel (one uniform
    matvec kernel, no per-scheme flag), sanctioned by ``vv-principles``
    §"Bit-identity vs principled-equivalence"; the same governs LD's ×V-scan vs
    ÷V-kernel agreement.
    """

    registry: ClassVar[dict[str, type["DiscretizationSchemeBase"]]] = {}

    is_linear: ClassVar[bool]
    is_positivity_preserving: ClassVar[bool]
    is_affine_scannable: ClassVar[bool] = False
    """Opt-out default (``False``): a scheme is assumed NOT affine-scannable
    unless it declares otherwise.  An affine scheme overrides to ``True`` AND
    supplies the per-cell coefficient triple ``(a, inverse_denom, w)`` via
    :meth:`affine_scan_coefficients` — its *entire* scan SOLVE contribution
    (#158 the coefficient model); the generic reconstruction staticmethods on
    this base do the rest (see the class docstring §"Generic affine
    reconstruction ops" and the Protocol trait contract for what qualifies)."""

    transverse_coupling_is_facewise: ClassVar[bool] = False
    r"""Opt-in (``False`` default): does the multi-D cell closure couple a
    NON-swept axis only through a **0th-order face value** (so the :math:`d`-D
    update is tensor-product separable into per-axis 1-D scans chained by scalar
    traces)?  ``True`` for Diamond Difference / Step (facewise); LD opts OUT
    (its transverse coupling is a 1st-order slope moment — bilinear,
    non-separable — so it rides the DAG wavefront).  ⚠ This is the CROSS-AXIS
    claim, distinct from the single-axis ``is_affine_scannable``: overloading
    the 1-D trait to license the multi-D scan-march silently misroutes a 2-D LD
    mesh into inline DD (#240 D5-0), which minting this trait makes
    unrepresentable.  A diffusion ADI / line-SOR preconditioner (#240's next
    consumer) reads this SAME predicate — the trait is named for the scheme
    property, not the ``ScanMarch`` strategy.  Derivation:
    ``docs/theory/methods/sn/loss_representation.rst §loss-rep-scanmarch-facewise``.
    Read-only class attribute."""

    spatial_basis_per_axis: ClassVar[int] = 1
    r"""The cell closure's number of spatial moments **per spatial axis** (its
    1-D moment-basis size); default ``1`` for the slopeless cell-average
    closures (Diamond Difference / Step), ``2`` for Linear-Discontinuous.  The
    tensor-product (Kronecker) UBLD structure makes the per-cell
    (:math:`(\text{per\_axis})^d`) and per-face
    (:math:`(\text{per\_axis})^{d-1}`) moment counts dimension-dependent
    derivations of this single per-axis number (per-AXIS, not per-cell: LD's
    per-cell count is dimension-dependent).  The boolean ``per_axis > 1`` is the
    GATE on every multi-moment wiring site (#240 D5b); DD/Step at
    ``per_axis == 1`` keep the scalar face + rank-3 ``psi_avg`` byte-identical
    (no trailing length-1 axis appended — a uniform length-1 axis would
    re-associate DD's emit einsum and break bit-identity).  Derivation (the
    Kronecker layout + the append policy):
    ``docs/theory/methods/sn/cartesian_multid.rst §spatial-moment-space``; the
    d=1 reduction is :mod:`orpheus.transport.spatial._ubld` (``d1_closed_form``).
    Read-only class attribute."""

    diffusion_limit_consistent: ClassVar[bool] = False
    r"""Whether the scheme's thick-diffusion limit is a consistent diffusion
    discretization for the leading-order scalar flux — the SPATIAL half of the
    (spatial ⊗ angular) diffusion-limit condition.  Opt-in (``False`` default).
    ``True`` for Diamond Difference (Larsen–Morel–Miller 1987 Eq. (4.24)) and
    full Linear-Discontinuous (Larsen–Morel 1989 Part II Eq. (4.16) — requires
    the slope SOURCE moment); ``False`` for Step (LMM-1987 Eq. (5.20)).  The
    ANGULAR first-order condition is the redistribution closure's
    ``beta_first_order_consistent`` (Bailey–Morel–Chang 2010 Eq. (42)); the
    PAIR's validity is their conjunction
    (:func:`~orpheus.sn.sweep.pairing.pair_diffusion_limit_consistent`).  ⚠ The
    spatial DD verdict (``True``) is NOT the DD-in-angle :math:`\beta`-failure
    (the curvilinear flux dip is an ANGULAR artefact — BMC 2010, not LMM 1987).
    Read-only class attribute."""

    supports_curvilinear: ClassVar[bool] = False
    r"""Whether the scheme has a curvilinear (sphere/cylinder) cell closure
    (handles the Morel–Montry angular-redistribution thread).  Opt-in
    (``False`` default — slab/Cartesian only until a curvilinear closure is
    declared).  The 1-D sweep-strategy selection reads this so a curvilinear
    mesh with a slab-only scheme is rejected at SELECTION (a clear
    ``Compatibility`` reason), not passed on the geometry-blind
    ``is_affine_scannable`` trait and raised mid-sweep.  ``True`` for Diamond
    Difference; ``False`` for Linear-Discontinuous (the curvilinear LD closure
    is not yet implemented — #158/#6).  Read-only class attribute."""

    has_transpose_kernel: ClassVar[bool] = False
    r"""Whether this scheme REGISTERS its transpose kernels — DERIVED, never declared.

    ``True`` iff the subclass overrides
    :meth:`residual_kernel_batch_transpose` (the Cartesian batch VJP — the
    reverse walks' scheme-uniform kernel) AND, if it claims
    :attr:`supports_curvilinear`, also :meth:`streaming_cell_transpose` (the
    1-D curvilinear cell-balance VJP).  Set by ``__init_subclass__`` from the
    overrides themselves, so a declared capability with no kernel behind it
    (the pre-2.5a "predicate lie") is unrepresentable — the registration IS
    the flag (#310 ruling 2), and the registration must COVER the scheme's
    own forward span (#310 C2).  ``True`` for Diamond Difference (both
    kernels); ``False`` for Linear-Discontinuous until its UBLD
    Schur-residual batch VJP registers (#310 C2 — LD is slab-only, so the
    batch kernel alone covers its span).
    Consumers:
    :attr:`~orpheus.sn.operators.streaming.StreamingOperator.is_adjointable`
    (an eager ``.H`` on a non-transposable scheme raises ``MissingAdjoint`` at
    construction, Pattern 4) and the reverse walk's entry guard (a typed
    ``NotImplementedError``, never a silent scalar-buffer broadcast against
    moment-tailed cotangents).  The discrete Euclidean reverse-DAG transpose is
    ``docs/theory/methods/sn/loss_representation.rst §loss-rep-orientation-two-frames``."""

    has_transpose_solve_kernel: ClassVar[bool] = False
    r"""Whether this scheme REGISTERS its transposed cell SOLVE — DERIVED, never declared.

    ``True`` iff the subclass overrides :meth:`cell_kernel_batch_transpose`,
    the VJP of :meth:`cell_kernel_batch` that the multi-D reverse sweep
    :math:`(L+C)^{-\mathsf T}` bottoms in (#616).  The sibling of
    :attr:`has_transpose_kernel`, which reads the APPLY transpose: the matvec
    transpose and the solve transpose are different kernels, so they are
    different registrations.  Set by ``__init_subclass__`` from the override,
    so the flag and the kernel cannot drift apart.  Read by the wavefront
    family's ``has_transpose_sweep``."""

    def __init_subclass__(cls, **kwargs: Any) -> None:
        super().__init_subclass__(**kwargs)
        # Registration-coupled trait (#310 ruling 2): the flag DERIVES from
        # the transpose-kernel overrides, so flag and kernels cannot drift
        # apart — declaring the capability without registering the kernels
        # (or vice versa) is unrepresentable.  The registration must cover
        # the scheme's own forward span (#310 C2): the Cartesian batch VJP
        # always, plus the curvilinear cell-balance VJP iff the scheme
        # claims curvilinear support.
        cls.has_transpose_kernel = (
            cls.residual_kernel_batch_transpose
            is not DiscretizationSchemeBase.residual_kernel_batch_transpose
        ) and (
            not cls.supports_curvilinear
            or cls.streaming_cell_transpose
            is not DiscretizationSchemeBase.streaming_cell_transpose
        )
        cls.has_transpose_solve_kernel = (
            cls.cell_kernel_batch_transpose
            is not DiscretizationSchemeBase.cell_kernel_batch_transpose
        )

    @property
    def is_multi_moment(self) -> bool:
        r"""``True`` iff this closure carries within-cell spatial moments.

        The named, scheme-level form of the ``per_axis > 1`` gate the
        multi-moment wiring keys on (#240 D5b): a closure is multi-moment iff
        it tracks a within-cell slope (``ψ̂``) beyond the cell-average — LD →
        ``True``; DD / Step → ``False``.  This is the UNCONDITIONAL scheme
        truth (it reads the closure's basis size, not any field provenance), so
        the inner-walk moment-buffer checks route through it rather than
        re-spelling ``spatial_basis_per_axis > 1`` (single source of truth).
        Equivalent to
        :func:`~orpheus.transport.spatial._ubld.octant_moment_frame_signs`
        ``is not None`` at a streaming octant and to the 1-D scan's
        ``moment_tail != ()`` width-presence test."""
        return self.spatial_basis_per_axis > 1

    @classmethod
    def cell_basis(cls, ndim: int) -> "TensorProductBasis":
        r"""The closure's within-cell basis on a ``ndim``-dimensional cell.

        The tensor product of ``ndim`` interval Legendre factors of
        :attr:`spatial_basis_per_axis` polynomials each
        (:func:`~orpheus.numerics.basis.interval_legendre_basis.spatial_moment_basis`):
        the cell average alone for the slopeless closures, the average and the
        slope per axis for linear discontinuous. The moment counts, the face
        traces, the parity under a mirror and the moment mass are this
        object's, read off it. Minted per call (the basis is a value), so a
        read of its Gram is a read at use.
        """
        return spatial_moment_basis(cls.spatial_basis_per_axis, ndim)

    @classmethod
    def moment_tail(cls, ndim: int) -> tuple[int, ...]:
        r"""The trailing moment-axis shape of a bulk buffer on a ``ndim``-dimensional cell.

        The tail rule :func:`~orpheus.numerics.space.factor_tail` applied to the
        dimension of :meth:`cell_basis`: ``()`` for the slopeless closures (their
        buffers stay byte-identical to the moment-free ones, #240 D5b),
        ``(p^d,)`` otherwise.
        """
        return factor_tail(cls.cell_basis(ndim).dimension)

    @classmethod
    def face_moment_count(cls, ndim: int) -> int:
        r"""The dimension of the trace space on every face of a ``ndim``-dimensional cell.

        :meth:`cell_basis` repeats one interval factor over the axes, so the
        face normal to every axis has the same trace dimension, :math:`p^{d-1}`
        (1 on a 1-D cell, whose faces are points). The one site that relies on
        that isotropy: the face cochains, the boundary trace layout and the
        face-transmission probe size their faces from here.
        """
        return cls.cell_basis(ndim).face_dimension(0)

    def face_transmission_spectrum(self, ndim: int) -> FaceTransmissionSpectrum:
        r"""Does this closure leave any face mode UNDAMPED? — ASKED, never declared.

        Drives the scheme's own :meth:`cell_kernel_batch` on a
        source-free probe cell, one unit inflow face-moment at a time, to
        assemble the face-to-face transmission :math:`\Sigma` and return
        :math:`\rho(\Sigma)`.  Nothing is tabulated: a future closure
        answers for itself with no edit here (the *ask-don't-tabulate*
        ruling, Q6-E — the sibling of :attr:`has_transpose_kernel`'s
        "DERIVED, never declared", one level up: that one reads which
        methods exist, this one reads what they compute).

        **Why the spectral radius is the whole question.**  For a
        single-moment closure the transmission is
        :math:`\Sigma = (2/D)\,\mathbf{1}w^{\mathsf T} - I` with
        :math:`w_a = 2|\mu_a|A_a`, :math:`D = \Sigma_t V + \sum_b w_b`,
        whose spectrum is

        =========================  ==============================  =============
        eigenvalue                 eigenvector                     multiplicity
        =========================  ==============================  =============
        :math:`1 - 2\Sigma_t V/D`  :math:`\mathbf 1`                          1
        :math:`-1`                 :math:`\{v: w^{\mathsf T}v = 0\}`  :math:`d-1`
        =========================  ==============================  =============

        The first is the physical, **absorption-damped** mode.  The
        second is a **cell-average-blind sawtooth**: it drives
        :math:`\psi_c = 0`, so the absorption term :math:`\Sigma_t V\psi_c`
        never sees it and it transmits at unit magnitude.  So
        :math:`\rho(\Sigma) \ge 1` **iff** some mode is undamped — no
        subspace restriction is needed, which is what lets this work
        unchanged on a moment-tailed face (LD's face carries
        ``spatial_basis_per_axis ** (ndim - 1)`` moments) and makes
        ``ndim = 1`` fall out on its own rather than as a special case.

        Around a **closed reflective loop** two :math:`-1`\ s compose to
        :math:`+1`, so an undamped mode returns to itself and the
        assembled loss operator :math:`A = L + C - S - B` acquires a null
        space.  That — together with the boundary set
        (:attr:`~orpheus.sn.problem.SNProblem.reflective_axis_pairs`)
        — is the gauge freedom the kernel gauge fixes
        (:func:`~orpheus.sn.operators.loss_kernel_gauge.predicted_discretization_kernel`).

        `[M]` 2026-08-14, on both probe cells:

        ==================== ============ ============ ==================
        scheme               ``ndim=1``   ``ndim=2``   ``ndim=3``
        ==================== ============ ============ ==================
        diamond_difference   damped       **1.0**      **1.0**
        linear_discontinuous damped       0.637/0.861  ``UNDETERMINED``
        ==================== ============ ============ ==================

        Diamond reads **exactly** ``1.0000000000`` on both probes; LD's
        margin moves with the cell but its verdict does not — the
        classification is a property of the CLOSURE, which is why two
        probe cells are run and required to agree.

        ⚠ ``UNDETERMINED`` is a third state, not a synonym for
        :attr:`FaceModeDamping.DAMPED`.  LD at ``ndim = 3`` raises from
        its own ``assemble_inflow_axis`` (``axis in {0, d-1}`` only) — a
        pre-existing LD limitation.  A caller that cannot classify MUST
        say so and leave the answer ungauged; silently assuming "damped"
        is the blindness this whole surface exists to remove.
        """
        return _face_transmission_spectrum(type(self), int(ndim))

    @classmethod
    def _registry_base(cls) -> type:
        return DiscretizationSchemeBase

    @abstractmethod
    def update(
        self,
        visit: CellVisit,
        total_xs: np.ndarray,
        source: np.ndarray,
        upstream_state: UpstreamState,
        *,
        angular_denom_term: float = 0.0,
        angular_numer_upstream: np.ndarray | None = None,
    ) -> CellResult:
        ...

    @abstractmethod
    def residual(
        self,
        cell_avg: np.ndarray,
        visit: CellVisit,
        total_xs: np.ndarray,
        source: np.ndarray,
        upstream_state: UpstreamState,
        *,
        angular_denom_term: float = 0.0,
        angular_numer_upstream: np.ndarray | None = None,
    ) -> np.ndarray:
        r"""Per-cell operator residual :math:`L_{\text{cell}}\,\bar\psi - q`.

        See :meth:`DiscretizationScheme.residual` for the full contract.
        Subclasses MUST implement this in lockstep with :meth:`update`
        — the two methods describe the same per-cell linear system
        in solve direction (``update``) and apply direction
        (``residual``).
        """
        ...

    def cell_kernel_batch(
        self,
        *,
        psi_in: tuple[np.ndarray, ...],
        s_axes: tuple[np.ndarray, ...],
        reaction_xs: np.ndarray,
        Q_cells: np.ndarray,
    ) -> tuple[np.ndarray, tuple[np.ndarray, ...]]:
        r"""Pure batched SOLVE cell kernel — the level-vectorised extension point.

        Solve the strategy's cell closure for the cell-average flux on one
        topological level, vectorised over ``(N_oct, ng, n_diag)``: given the
        per-axis incoming face fluxes ``psi_in`` + streaming coefficients
        ``s_axes`` (positional-by-axis, ``d = 1, 2, 3``), the level's
        ``reaction_xs`` ``(ng, n_diag)`` and source ``Q_cells``, return
        ``(psi_avg, psi_out)`` with ``psi_out`` the d-tuple of outgoing face
        fluxes.

        STORAGE-FREE by contract (S6.4(e)): gathering the inputs from and
        scattering ``psi_out`` back into the face cochain is the WALK's job
        (:meth:`~orpheus.sn.loss_representation.sweep_graph.SweepDependencyGraph.walk_full` /
        :meth:`~orpheus.sn.loss_representation.sweep_graph.SweepDependencyGraph.walk_windowed`
        via the ``_CellSolve`` level operation) — a strategy supplies ONLY
        its cell algebra.  Default raises :exc:`NotImplementedError`;
        :class:`DiamondDifference` overrides; future closures (Step / LD /
        EC) override this pair to join the batched wavefront walks (the
        per-cell :meth:`update` stays the canonical reference contract).
        """
        raise NotImplementedError(
            f"{type(self).__name__} does not implement cell_kernel_batch. "
            "Override the kernel pair (cell_kernel_batch / "
            "residual_kernel_batch) to enable the batched wavefront walks."
        )

    def residual_kernel_batch(
        self,
        *,
        psi_bar: np.ndarray,
        psi_in: tuple[np.ndarray, ...],
        s_axes: tuple[np.ndarray, ...],
        reaction_xs: np.ndarray,
        Q_cells: np.ndarray,
    ) -> tuple[np.ndarray, tuple[np.ndarray, ...]]:
        r"""Pure batched APPLY cell kernel — the level-vectorised residual.

        The apply-direction companion of :meth:`cell_kernel_batch`, exactly
        as the per-cell :meth:`residual` is the companion of :meth:`update`:
        evaluate the strategy's per-cell operator residual at the GIVEN
        probe cell-average ``psi_bar`` ``(N_oct, ng, n_diag)`` and
        reconstruct the outgoing faces from it.  Returns
        ``(residual, psi_out)``.

        Round-trip contract: at ``psi_bar`` equal to the value
        :meth:`cell_kernel_batch` solves for (same inputs), the residual
        vanishes to FP noise — the batched analogue of the per-cell
        :meth:`residual`/:meth:`update` contract.  Implement the pair in
        LOCKSTEP (one per-level linear system, two directions).  Default
        raises :exc:`NotImplementedError`.
        """
        raise NotImplementedError(
            f"{type(self).__name__} does not implement residual_kernel_batch. "
            "Override the kernel pair (cell_kernel_batch / "
            "residual_kernel_batch) to enable the batched wavefront walks."
        )

    def residual_kernel_batch_transpose(
        self,
        *,
        res_bar: np.ndarray,
        psi_out_bar: tuple[np.ndarray, ...],
        s_axes: tuple[np.ndarray, ...],
        reaction_xs: np.ndarray,
    ) -> tuple[np.ndarray, tuple[np.ndarray, ...]]:
        r"""Pure batched VJP of :meth:`residual_kernel_batch` — the reverse-mode pair.

        Given the residual cotangent ``res_bar`` and the d-tuple of
        downstream-face cotangents ``psi_out_bar`` (the cotangents of the
        forward's ``(residual, psi_out)`` outputs — same batch layout, same
        positional-by-axis convention), return ``(psi_bar_cot, psi_in_cots)``
        — the cotangents of the forward's ``(psi_bar, psi_in)`` inputs —
        computed from the SAME :math:`\Sigma_t`-epoch data ``(s_axes,
        reaction_xs)`` the forward consumed (Pattern 2 — no twin
        coefficients).  The matvec transpose is source-free: the forward's
        ``Q_cells`` enters ``−R`` and its cotangent belongs to the solve
        path, so no source cotangent is returned.

        The scheme-uniform CARTESIAN reverse kernel: the 1-D reverse loop
        walk's Cartesian arm (#310 C2) and the multi-D reverse wavefront's
        ``_CellResidualTranspose`` level op (#310 C3) both bottom here — the
        exact mirror of the forward arms bottoming in
        :meth:`residual_kernel_batch`.  Overriding it is one conjunct of the
        derived :attr:`has_transpose_kernel` registration; a scheme claiming
        :attr:`supports_curvilinear` must ALSO register
        :meth:`streaming_cell_transpose` (the curvilinear cell-balance arm's
        kernel).  Default raises.
        """
        raise NotImplementedError(
            f"{type(self).__name__} registers no batch transpose kernel "
            "(residual_kernel_batch_transpose) — the adjoint matvec on this "
            "scheme is a typed deferral (#310)."
        )

    def cell_kernel_batch_transpose(
        self,
        *,
        psi_avg_bar: np.ndarray,
        psi_out_bar: tuple[np.ndarray, ...],
        s_axes: tuple[np.ndarray, ...],
        reaction_xs: np.ndarray,
    ) -> tuple[np.ndarray, tuple[np.ndarray, ...]]:
        r"""Batched VJP of :meth:`cell_kernel_batch` — the transposed cell SOLVE.

        The fourth corner of the kernel square (solve, apply, and their
        transposes): the forward solve maps ``(Q, ψ_in) ↦ (ψ̄, ψ_out)``
        linearly, and this returns its transpose, ``(ψ̄̄, ψ̄_out) ↦ (Q̄,
        ψ̄_in)``: the source cotangent ``Q̄`` (shaped like the cell
        unknown, per ordinate) and the d-tuple of upstream-face cotangents.
        Consumed by the ``_CellSolveTranspose`` level operation, which the
        reverse walks of :math:`(L+C)^{-\mathsf T}` drive over the MIRROR
        graphs (#616); the walk owns the addressing, this owns only the cell
        algebra.  Overriding it is the registration that derives
        :attr:`has_transpose_solve_kernel`.  Default raises.
        """
        raise NotImplementedError(
            f"{type(self).__name__} registers no transposed solve kernel "
            "(cell_kernel_batch_transpose) — the reverse sweep (L+C)⁻ᵀ on "
            "this scheme is a typed deferral (#616)."
        )

    def streaming_cell_transpose(
        self,
        *,
        res_bar: np.ndarray,
        psi_out_bar: np.ndarray,
        denom: np.ndarray,
        abs_mu_A_total: np.ndarray,
        volume: float,
    ) -> tuple[np.ndarray, np.ndarray]:
        r"""Per-cell VJP of the streamed cell relation — the CURVILINEAR reverse arm's kernel.

        The transpose extension point of the 1-D loop-walk cell relation
        {residual :math:`m = (\text{denom}\,\bar\psi - |\mu|A_{\rm tot}\,
        \psi_{\rm in} - \text{numer})/V`, face chain
        :math:`\psi_{\rm out} = f(\bar\psi, \psi_{\rm in})`}: given the
        residual cotangent ``res_bar`` ``(ng, n)`` and the downstream face
        cotangent ``psi_out_bar`` ``(ng, n)``, return
        ``(psi_bar_cot, psi_in_bar)`` — the cell-average cotangent (the walk
        scatter-adds it; each cell slot is visited by exactly one leg, so the
        single scatter is bit-identical to in-place accumulation) and the
        upstream face cotangent (the reversed march's carry).

        SPATIAL relation ONLY (#310 ruling 1): the Morel–Montry
        angular-numerator cotangent stays with the walk and
        ``AngularClosureBase.angular_adjoint`` — a kernel folding the angular
        thread would re-fuse the spatial/angular closure separation the
        codebase deliberately keeps.

        STORAGE-FREE by contract, like the batch pair: the walk owns
        gather/scatter and the ψ-independent coefficient recomputation
        (``cell_balance_for_streaming`` — Pattern 2, the SAME coefficients as
        the forward).  Since #310 C2 this kernel serves the 1-D CURVILINEAR
        reverse arm only (single-occupant DD geometry — the mirror of the
        forward's ``cell_balance`` arm); the Cartesian reverse rides the
        scheme-uniform :meth:`residual_kernel_batch_transpose`.  Overriding
        it is the curvilinear conjunct of the derived
        :attr:`has_transpose_kernel` (required iff
        :attr:`supports_curvilinear`).
        """
        raise NotImplementedError(
            f"{type(self).__name__} registers no transpose kernel "
            "(streaming_cell_transpose) — the curvilinear adjoint "
            "matvec/solve on this scheme is a typed deferral (#310)."
        )

    # ── Scan-family capability (Issue #236 §2 — the DAG-free schedules) ──
    #
    # The DAG-free *scan* schedules (CumprodScan, ScanMarch) traverse cells
    # coupled along the sweep direction (cell i inflow = cell i-1 outflow),
    # so they cannot use the independent-batch ``cell_kernel_batch`` (which
    # solves a level of cells whose inflows are ALL already known).  They
    # need instead the closed-form affine recurrence ``ψ_out = a·ψ_in + b``
    # plus the two solve-directions of the closure relation.  A scheme that
    # is ``is_affine_scannable`` overrides this triple; the defaults raise so
    # a non-affine scheme is never silently scanned (the scan strategies'
    # ``supports`` gate keeps it off the scan path, and these raises are the
    # belt-and-braces backstop).

    def affine_scan_coefficients(
        self,
        *,
        abs_mu: np.ndarray,
        face_area_downstream: np.ndarray,
        face_area_total: np.ndarray,
        angular_denom_term: np.ndarray,
        volume: np.ndarray,
        reaction_xs: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        r""":math:`\Sigma_t`-epoch affine-scan coefficients ``(a, inverse_denom, w)``.

        P4.9a (row 3b): the angular closure's denominator contribution
        arrives ASSEMBLED — ``angular_denom_term`` is the ``(N, nx)``
        product the CALLER builds from closure-minted constants (M-M:
        ``(ΔA/w)·c_out``; Cartesian: zeros).  A scheme adds it to its
        diagonal as data and never sees a closure-named constant.

        The scheme's **entire** group-3 contribution (#158 the coefficient
        model): the three per-ordinate-per-cell-per-group coefficients that
        characterize a consistent affine cell, all source-INDEPENDENT (one
        constant-:math:`\Sigma_t` epoch):

        * ``a`` — the closed-form scan (Blelloch §1.5) transmission multiplier
          of the first-order recurrence :math:`\psi^{s}[i+1]=a[i]\psi^{s}[i]+b[i]`;
        * ``inverse_denom`` — the reciprocal cell-balance diagonal :math:`1/S`;
        * ``w`` — the **cell-average blend weight**
          (:math:`\bar\psi=(1-w)\psi_{\rm in}+w\,\psi_{\rm out}`); DD's ``w=½``,
          LD's ``w=1/(1+k)``.

        The source-dependent emission ``b`` and the order-dependent
        ``cumprod_a`` are NOT here — ``cumprod_a`` is a scan-schedule transform
        (:class:`~orpheus.sn.sweep.cache.CollisionCache`), and ``b``
        plus the cell-average / outgoing-face / matvec-residual operations are
        the representation's job, applied generically from these coefficients by
        the base reconstruction staticmethods (:meth:`source_emission`,
        :meth:`cell_average`, :meth:`outgoing_face_from_average`; the same three
        coefficients feed the scan, the matvec, and a future explicit-matrix
        assembly — no per-scheme closure method, no cell math in any sweep
        body).

        Default raises :exc:`NotImplementedError`; an ``is_affine_scannable``
        scheme (:class:`DiamondDifference`, :class:`LinearDiscontinuous`)
        overrides.  A non-affine scheme leaves it raising — and the scan
        strategies' ``supports`` gate on ``is_affine_scannable`` keeps it
        off the scan path in the first place.
        """
        raise NotImplementedError(
            f"{type(self).__name__} does not implement affine_scan_coefficients "
            "(is_affine_scannable is False).  Only affine-scannable closures "
            "supply the (a, inverse_denom, w) coefficient triple consumed by "
            "CumprodScan / ScanMarch; non-affine closures run on the DAG "
            "wavefront schedule."
        )

    def cartesian_scan_coefficients(
        self,
        *,
        s_scan: np.ndarray,
        s_transverse: tuple[np.ndarray, ...],
        reaction_xs: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, tuple[np.ndarray, ...]]:
        r"""Cartesian row-march scan coefficients ``(a, inverse_denom, w, transverse_couplings)``.

        The multi-D **scan-march** analogue of :meth:`affine_scan_coefficients`
        (which is the 1-D / curvilinear chain producer): given the RAW down-face
        streaming ``g = |μ|/Δ`` on the **scanned** axis (``s_scan``) and on the
        already-known **transverse** axes (``s_transverse``, one entry per
        non-swept Cartesian axis — the 0th-order face traces a row-march
        absorbs into its affine source), plus the local :math:`\Sigma_t`,
        return the four :math:`\Sigma_t`-epoch coefficients that drive the
        in-row first-order x-scan ``ψ_out = a·ψ_in + b``:

        * ``a`` — the scan transmission multiplier (source-INDEPENDENT);
        * ``inverse_denom`` — the reciprocal cell-balance diagonal
          :math:`1/S` with :math:`S = \Sigma_t + (\text{scan diag}) +
          \sum (\text{transverse diag})`;
        * ``w`` — the cell-average blend weight
          (:math:`\bar\psi = (1-w)\psi_{\rm in} + w\,\psi_{\rm out}`);
        * ``transverse_couplings`` — one coefficient per transverse axis, the
          scheme-OWNED coupling on the known upstream transverse face flux that
          enters BOTH the diagonal (above) AND the affine source (the caller
          folds :math:`\sum c_\perp\,\psi_\perp^{\rm in}` into ``QV`` before
          :meth:`source_emission`).  For Diamond Difference each is
          :math:`2 g_\perp` (its diamond :math:`2 = 1/w_{\rm DD}`).

        The caller (``ScanMarch._sweep_interior``) composes the recurrence
        generically via the base staticmethods — folding
        :math:`\sum c_\perp\,\psi_\perp^{\rm in}` into ``QV`` for
        :meth:`source_emission`, then :meth:`cell_average` /
        :meth:`outgoing_face_from_average` — so the diamond ``2`` and the blend
        ``w`` live HERE, never inline in the row body (#239 the 2-D
        coefficient-model lift).

        Only a ``transverse_coupling_is_facewise`` scheme overrides this — the
        separable facewise transverse coupling is exactly the precondition the
        d-D row-march needs (a bilinear LD closure carries its transverse term
        as a slope moment, not a face value, and rides the DAG wavefront
        instead — its ``False`` trait keeps it off the scan-march, and this
        default raise is the belt-and-braces backstop).

        Default raises :exc:`NotImplementedError`.
        """
        raise NotImplementedError(
            f"{type(self).__name__} does not implement "
            "cartesian_scan_coefficients (transverse_coupling_is_facewise is "
            "False).  Only a facewise/separable closure supplies the row-march "
            "scan coefficients consumed by the multi-D ScanMarch; a bilinear "
            "closure rides the DAG wavefront schedule."
        )

    def reflect_scan_coefficients(
        self, psi_bar: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray]:
        r"""Apply-direction x-face reflection scan coefficients ``(α, β)``.

        The matvec twin of :meth:`cartesian_scan_coefficients`: in the APPLY
        direction the cell-average ``psi_bar`` is KNOWN (the probe), so the
        downstream x-face is the pure reconstruction
        :math:`\psi_{\rm out} = (\bar\psi - (1-w)\psi_{\rm in})/w =
        \beta + \alpha\,\psi_{\rm in}` — a first-order recurrence in the faces
        with ``α = −(1−w)/w`` and ``β = ψ̄/w`` (the recurrence form of
        :meth:`outgoing_face_from_average`, so the blend ``w`` lives in the
        scheme, never inline).  For Diamond Difference ``w = ½`` gives ``α = −1``
        (a pure reflection, :math:`|α| = 1` so no scan underflow) and
        ``β = 2ψ̄``.

        Only a ``transverse_coupling_is_facewise`` scheme overrides it (the
        scan-march apply twin); the default raises.
        """
        raise NotImplementedError(
            f"{type(self).__name__} does not implement reflect_scan_coefficients "
            "(transverse_coupling_is_facewise is False)."
        )

    def reflect_scan_coefficients_transpose(
        self, res_bar: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray]:
        r"""Apply-TRANSPOSE reflection scan coefficients ``(α, β_pullback)``.

        The reverse-direction sibling of :meth:`reflect_scan_coefficients`
        (#310 C4 — the row-march reverse): the forward apply reconstructs the
        scanned-axis faces from the KNOWN probe via ``ψ_out = α·ψ_in + β(ψ̄)``;
        its reverse-mode needs the ψ̄-INDEPENDENT coefficient pair —

        * ``α = −(1−w)/w`` — the transpose of a first-order linear chain is a
          first-order linear chain with the SAME multiplier, run in the
          opposite direction (the ``ordinate_scan_transpose`` chain);
        * ``β_pullback = ∂β/∂ψ̄ = 1/w`` — the diagonal pullback of the
          β-leg onto the probe cotangent (``ψ̄† += β̄·β_pullback``).

        Both are the unit application of the #311 generic VJP
        :meth:`outgoing_face_from_average_transpose` at the scheme's blend
        weight (``(β_pullback, α) = VJP(1, w)``) — the reflect scan IS
        :meth:`outgoing_face_from_average` in recurrence form, so its
        transpose coefficients are that op's, single-sourced.  ``res_bar``
        is a SHAPE template only (the coefficients broadcast against the
        row batch).  Only a ``transverse_coupling_is_facewise`` scheme
        overrides it; the default raises.
        """
        raise NotImplementedError(
            f"{type(self).__name__} does not implement "
            "reflect_scan_coefficients_transpose "
            "(transverse_coupling_is_facewise is False)."
        )

    def moment_scan_closure(
        self,
        *,
        abs_mu: np.ndarray,
        face_area_downstream: np.ndarray,
        volume: np.ndarray,
        reaction_xs: np.ndarray,
    ) -> "D1ClosedForm":
        r"""Per-cell closed form for the 1-D multi-moment SCAN (#240 D5b-S3).

        The slope-source-aware companion of
        :meth:`affine_scan_coefficients`, consumed by the scan-march's
        multi-moment branch (gated on :attr:`is_multi_moment`) to fold the
        threaded scattering-slope source ``Σ_s·φ̂`` into the face-chain
        affine source and reconstruct the ``(ψ̄, ψ̂)`` cell moments.  Only a
        multi-moment scheme overrides it (LD today; see
        :meth:`~orpheus.transport.spatial.linear_discontinuous.LinearDiscontinuous.moment_scan_closure`);
        the default raises — the same capability-method idiom as
        :meth:`affine_scan_coefficients` / :meth:`reflect_scan_coefficients`.
        """
        raise NotImplementedError(
            f"{type(self).__name__} does not implement moment_scan_closure "
            "(is_multi_moment is False)."
        )

    def _assert_moment_mass_is_expressible(
        self, axes: "tuple[Axis1D, ...]",
    ) -> None:
        r"""Refuse a moment mass this codebase cannot yet SPELL.

        .. admonition:: ✅ the transitional tag is GONE (P4.6, 2026-08-29) —
           the family consumes the AXES
           :class: note

           This family took a whole-mesh ``coord: CoordSystem`` tag until
           P4.6; the warning below is the design record that priced that
           trade and is kept as history.  The signatures now take the
           per-axis :class:`~orpheus.mesh.axis.Axis1D` objects and
           ask each one ``has_constant_volume_element`` — a polymorphic read
           of the measure's behaviour at the granularity the Kronecker'd
           mass is actually built at (a mixed (r, z) mesh is admissible by
           construction, which the whole-mesh enum structurally cannot
           name).  The full M+R mint (``scheme.mint(chart)`` — both products
           of one bilinear form) remains the P4-mint, gated on CS5.

        .. admonition:: ``coord`` was TRANSITIONAL — do not inherit it as a
           decision (HISTORY — resolved above)
           :class: warning

           This method (and the two producers that call it) take the chart as
           a **tag**, and a tag is the wrong thing to take.  The mass is
           :math:`M_{kj} = \\int b_k b_j\\,\\mathrm{d}V`: what it needs is the
           **measure**, and ``coord`` is a proxy the callee has to
           re-interpret.  Discriminating on a tag to recover a measure is the
           missing-type smell ``nexus discriminations`` exists to find.

           The tell that it is a proxy is the predicate below: it is not a
           three-way dispatch but ``is not CARTESIAN`` — i.e. *"is the volume
           element constant across the cell?"*, which is a property of the
           MEASURE's behaviour, not of the chart's identity, and is exactly
           what makes the unit-width shortcut valid on a slab.

           ⭐ The right shape is already derived, and it is a sibling
           relationship rather than a new abstraction::

               M_kj = ∫ b_k b_j            dV     # Galerkin matrix of 1
               R_kj = ∫ b_k b_j (∇·ê_r)    dV     # Galerkin matrix of ∇·ê_r

           the SAME construction against different integrands, so the moment
           mass and the redistribution pairing are two products of ONE
           bilinear form and should be minted together by the object that
           owns the measure — ``scheme.mint(chart)``, §5 of
           ``.claude/plans/streaming_path_says_what_it_is.md``, phase P4.

           ⚠ Why the tag ships in the meantime, stated so the trade is
           visible rather than implied: the guard is a CORRECTNESS repair —
           `[M]` the slab's mass was being installed on the sphere AND the
           cylinder, bit-identical, silently — and it could not exist at all
           while the producer was never told its chart.  One tag-dispatch
           was the smallest thing that makes the wrong value unspellable
           today.  P4 dissolves it; nothing here should be built upon.


        The cell mass is :math:`M_{kj} = \int b_k b_j \, \mathrm{d}V`, so
        it depends on the basis (the scheme's) **and** on the measure (the
        chart's).  On a Cartesian chart :math:`M/V` is width-independent,
        which is why the tensor-Legendre diagonal evaluated at unit width is
        exact there.  On a curvilinear chart it is neither:

        * **non-diagonal** — `[M]` the true :math:`M/V` at a spherical pole
          cell is ``[[1, 0.5], [0.5, 0.4]]``;
        * **cell-dependent** — it varies with :math:`r_i`, i.e. along a
          DIFFERENT axis.

        A per-axis :class:`~orpheus.numerics.axis.Axis` weight vector can
        express neither, so there is no honest value to return — and the
        value that WAS returned is the slab's, silently
        (`[M]` 2026-08-26: sphere and cylinder both installed
        ``[1, 0.3333]``, bit-identical to a slab).  Refusing is the honest
        answer until the machinery exists.

        ⭐ Until P7 (2026-08-30) this was blocked on TWO independent
        things, deliberately named because they need opposite repairs:
        the **machinery** (a non-Hadamard space metric — ORPHEUS #409)
        and the **value**. P7 landed the machinery — the
        :class:`~orpheus.numerics.metric.DenseMetric` family makes a
        non-Hadamard metric expressible on a space, and the frame's
        DENSE arm already installs one — so the refusal now stands on
        ONE blocker: the **value**. Which :math:`G` is right is pinned
        by physical functionals and needs #158's cell solve to have a
        consumer; *expressible* is not *known*, and nothing here may
        install a guess.

        Single-moment schemes are unaffected on every chart: the cell
        average's mass is :math:`V/V = 1` whatever the measure.
        """
        kinds = sorted({ax.coord.value for ax in axes if not ax.has_constant_volume_element})
        self._refuse_a_curved_moment_mass(kinds)

    def _refuse_a_curved_moment_mass(self, kinds: "list[str]") -> None:
        """Refuse the moment mass of a multi-moment closure on the curved charts ``kinds`` (none: nothing to refuse); the one spelling of the refusal."""
        if self.is_multi_moment and kinds:
            kinds_text = ", ".join(kinds)
            raise NotImplementedError(
                f"{type(self).__name__} has no moment mass on a "
                f"{kinds_text} axis: the true M/V there is cell-dependent "
                "AND non-diagonal (a spherical pole cell wants "
                "[[1, 0.5], [0.5, 0.4]]), which a per-axis Axis weight "
                "vector cannot express.  Returning the Cartesian diagonal "
                "would install the SLAB's mass on a curved chart.  The "
                "non-Hadamard metric machinery exists (P7: a space can "
                "carry a dense metric object); what remains is the VALUE "
                "— see ORPHEUS #158 (the cell solve that gives the value "
                "a consumer) and #612 (the cell-dependent moment metric)."
            )

    def moment_axis(self, axes: "tuple[Axis1D, ...]") -> "Axis":
        r"""The within-cell spatial-moment axis: the continuum head of :meth:`cell_basis`.

        ``Axis.of_basis(self.cell_basis(len(axes)))``, a coefficient axis (:class:`~orpheus.numerics.axis.Coefficients`): label ``"spatial_moment"``
        (the cell basis's layout label), shape ``(p^d,)``, weights the basis's
        Gram, unit :math:`e_0` (the coefficients of the constant function), kind
        **MODAL**.

        The weights are the per-volume moment mass
        :math:`M_{ii}/V = \prod_a 1/(2 o_a + 1)` over the multi-index
        :math:`(o_0, \dots, o_{d-1})` in the Kronecker order: ``[1, θ]`` for LD
        at d = 1 and ``[1, θ, θ, θ²]`` at d = 2, with :math:`\theta = 1/3`. The
        bulk measure of a moment-tailed field is ``G_bulk = V·w_n ⊗ weights``
        (#310 C2 ruling 3: an average-only ``V·w_n`` mis-weights the slope
        degrees of freedom and makes ``.H`` a wrong adjoint on the slope rows).
        This axis is the one spelling of that mass: the UBLD kernels read the
        same Gram off the same basis (``_ubld.mass_1d``). Until the moment-basis
        carve (#423) the scheme also exposed it as ``moment_mass_diagonal``.

        The moments are expansion
        COEFFICIENTS (:math:`\psi \approx \bar\psi + \xi\hat\psi`,
        contravariant), so the metric is the Gram :math:`G`, not the
        :math:`G^{-1}` a frame's analysis face would install on covariant
        moments. A positive function has legally signed slope coefficients, so
        ``has_coordinate_cone`` reads ``False`` through this factor. Every
        axis-built bulk space that carries the moment tail composes this one
        object, so the field layer and the composite interior cannot spell the
        mass twice (CS4b crosswalk B5).

        Refused on a slopeless closure (``is_multi_moment`` is False): the
        moment-tail rule appends no factor at width 1 (the byte-identity
        invariant, #240 D5b-S3-A0), so a trivial ``(1,)`` moment axis is a state
        no composed space admits (Pattern 4). Refused on a curved chart by
        :meth:`_assert_moment_mass_is_expressible`: the machinery that retires
        that refusal is a frame face for contravariant coefficients, the trial
        coefficient space dressed by the cell Gram (#612).

        ELEGANCE-DEBT[axes-scheme] #646: the axis-tuple form is read by the tests that pass an axis tuple; it retires with them at step 2, and :meth:`moment_axis_over` is the form the carriers read.
        """
        self._require_a_moment_axis()
        self._assert_moment_mass_is_expressible(axes)
        return self._moment_axis_of(len(axes))

    def moment_axis_over(self, mesh: "StructuredMesh") -> "Axis":
        r"""The within-cell spatial-moment axis of ``mesh``: :meth:`moment_axis`, reading the mesh's axis count and the curvature of its orbit space.

        A mesh is curved along an axis whose orbit volume has an exponent above 1 (:meth:`FlatQuotient.axis_volume <orpheus.geometry.manifold.FlatQuotient.axis_volume>`).
        """
        self._require_a_moment_axis()
        self._refuse_a_curved_moment_mass(_curved_words_of(mesh))
        return self._moment_axis_of(mesh.ndim)

    def _require_a_moment_axis(self) -> None:
        if not self.is_multi_moment:
            raise NotImplementedError(
                f"{type(self).__name__} has no moment axis "
                "(is_multi_moment is False): the moment-tail policy "
                "appends no factor at width 1, so there is no moment axis "
                "to mint."
            )

    def _moment_axis_of(self, ndim: int) -> "Axis":
        from orpheus.numerics.axis import Axis

        return Axis.of_basis(self.cell_basis(ndim))

    def trial_space_over(self, space: "TensorSpace", mesh: "StructuredMesh") -> "TensorSpace":
        r"""``space`` in this closure's within-cell basis over ``mesh``: :meth:`trial_space`, reading the mesh and not an axis tuple.

        A space whose spatial shape is not ``mesh.shape`` is refused with :class:`ValueError`.
        """
        if not self.is_multi_moment:
            return space
        spatial = space.axis("spatial").shape
        if spatial != mesh.shape:
            raise ValueError(
                f"{type(self).__name__}.trial_space_over: the space's spatial axis has shape {spatial}, but the mesh has shape {mesh.shape}; pass the mesh the space was built over."
            )
        return space.with_axis(Factor.whole_on(self.moment_axis_over(mesh), Kind.MEASURE, VarianceChart.DENSITY))

    def trial_space(self, space: "TensorSpace", axes: "tuple[Axis1D, ...]") -> "TensorSpace":
        r"""``space`` in this closure's within-cell basis: :math:`V \otimes V_{\rm moment}`, or ``space`` itself.

        The one spelling of the widening rule "append the scheme's :meth:`moment_axis`": a multi-moment closure (LD)
        returns ``space.with_axis(self.moment_axis(axes))``, so the trial Gram carries the moment mass; a slopeless
        closure (DD) returns ``space`` itself, the same object, because its trial basis is the cell average.
        :attr:`SNProblem.angular_trial_space <orpheus.sn.problem.SNProblem.angular_trial_space>` and the axis-built arm
        of :meth:`BulkField.compose_spatial_moments
        <orpheus.transport.fields._bases.BulkField.compose_spatial_moments>` both read it.

        ``axes`` must be the mesh axes ``space``'s spatial axis was built over: the moment axis reads their count (the
        cell-basis dimension) and their charts (the curved-chart refusal of :meth:`moment_axis`). A space whose spatial
        shape is not :func:`~orpheus.mesh.axis.spatial_shape` of ``axes`` is refused with :class:`ValueError`. This is
        the declared edge of machinery not built yet: when a space's spatial axis carries its own chart, ``axes`` is
        read off ``space`` and the second argument, with this refusal, retires.

        ELEGANCE-DEBT[axes-scheme] #646: the axis-tuple form is read by the tests that pass an axis tuple; it retires with them at step 2, and :meth:`trial_space_over` is the form the carriers read.
        """
        if not self.is_multi_moment:
            return space
        from orpheus.mesh import spatial_shape

        spatial = space.axis("spatial").shape
        if spatial != spatial_shape(axes):
            raise ValueError(
                f"{type(self).__name__}.trial_space: the space's spatial axis has shape {spatial}, but the axes "
                f"describe a spatial shape {spatial_shape(axes)}; pass the axes the space was built over."
            )
        return space.with_axis(Factor.whole_on(self.moment_axis(axes), Kind.MEASURE, VarianceChart.DENSITY))

    # ── Generic affine reconstruction ops (#158 Inc B / #240 D2) ─────────────
    #
    # Pure functions of the face fluxes / source and the blend weight ``w`` —
    # no instance state, no scheme-specific constant.  The GENERIC
    # advection–reaction reconstruction shared by every affine scheme (and
    # inherited by the future diffusion scheme).  See the class docstring
    # §"Generic affine reconstruction ops" for the universality argument and
    # the bit-identity-vs-principled-equivalence note.

    @staticmethod
    def source_emission(
        QV: np.ndarray, inverse_denom: np.ndarray, w: "float | np.ndarray",
    ) -> np.ndarray:
        r"""Affine-scan additive source coefficient ``b = QV · inverse_denom / w``.

        The per-cell source term of the recurrence ``ψ_out = a·ψ_in + b``.  ``QV``
        is the volumetric source on the cell (already weight-normalised per
        ordinate, times cell volume; for a curvilinear sweep it carries the
        Morel–Montry angular contribution folded in by the caller).  DD's
        historical ``2·QV·inverse_denom`` is the ``w=½`` special case.
        """
        return QV * inverse_denom / w

    @staticmethod
    def cell_average(
        face_in: np.ndarray, face_out: np.ndarray, w: "float | np.ndarray",
    ) -> np.ndarray:
        r"""Cell-average from the face pair: ``ψ̄ = (1−w)·ψ_in + w·ψ_out``.

        The universal convex face blend (exactness-on-constants forces the
        weights to sum to one).  DD's ``½(ψ_in + ψ_out)`` is the ``w=½`` special
        case.
        """
        return (1.0 - w) * face_in + w * face_out

    @staticmethod
    def outgoing_face_from_average(
        psi_bar: np.ndarray, face_in: np.ndarray, w: "float | np.ndarray",
    ) -> np.ndarray:
        r"""Downstream face flux from the cell average: ``ψ_out = (ψ̄ − (1−w)·ψ_in)/w``.

        The inverse of :meth:`cell_average` (the convex face blend
        ``ψ̄ = (1−w)·ψ_in + w·ψ_out``).  The universal affine-scheme outflow
        reconstruction: DD's diamond mean ``2ψ̄ − ψ_in`` is the ``w=½`` case
        (byte-identical: ``÷½`` is an exact power-of-2 ``×2``); LD's
        ``(1+k)ψ̄ − k·ψ_in`` is the ``w=1/(1+k)`` case (a principled ~1-ULP
        re-baseline off a different reduction tree — see the class docstring
        §"Generic affine reconstruction ops").
        """
        return (psi_bar - (1.0 - w) * face_in) / w

    @staticmethod
    def outgoing_face_from_average_transpose(
        face_out_bar: np.ndarray, w: "float | np.ndarray",
    ) -> tuple[np.ndarray, np.ndarray]:
        r"""VJP of :meth:`outgoing_face_from_average`: ``(ψ̄†, ψ_in†) = (f̄/w, −((1−w)/w)·f̄)``.

        The w-generic reverse-mode pair of the affine outflow reconstruction —
        each returned cotangent is the partial derivative times the
        outgoing-face cotangent ``f̄``: ``∂ψ_out/∂ψ̄ = 1/w`` and
        ``∂ψ_out/∂ψ_in = −(1−w)/w``.  The single source of the reverse walks'
        face-chain pair (#311): DD's hand-transposed diamond chain
        ``(2f̄, −f̄)`` is the ``w=½`` case (byte-identical — ``÷½`` is an
        exact power-of-2 ``×2`` and ``(1−½)/½ = 1`` exactly, so ``×(−1)`` is
        the exact sign flip); LD's ``((1+k)·f̄, −k·f̄)`` is the ``w=1/(1+k)``
        case (#310 C2).
        """
        avg_cot = face_out_bar / w
        in_cot = (-(1.0 - w) / w) * face_out_bar
        return avg_cot, in_cot


__all__ = [
    "CellResult",
    "DiscretizationScheme",
    "DiscretizationSchemeBase",
    "CellVisit",
    "UpstreamState",
]
