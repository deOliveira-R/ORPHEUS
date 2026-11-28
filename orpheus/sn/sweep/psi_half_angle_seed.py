r"""The Hébert §3.9.4 starting-direction DD march — the direct ψ½ solver.

This module hosts :func:`carlson_inward_sweep_from_source`, the Hébert
(3.434)–(3.435) diamond-difference march along the starting direction
:math:`\mu = \mp 1` — the ENGINE of the #282 route-(a) direct
starting-direction treatment (#280 Phase 2.5d).

The starting-direction transport equation
=========================================

At the angular edge :math:`\mu_{\rm start}` of a curvilinear μ-level the
angular redistribution coefficient :math:`1 - \mu^2` vanishes
(:math:`\alpha_{1/2} = 0`, Hébert Eq. 3.423), so the streaming–collision
balance DECOUPLES from the α-cascade and reduces to a plain DD recurrence
in radius:

.. math::
   :label: hebert-3-434

   \bar\phi_i \;=\; \frac{\Delta r_i \cdot \bar Q_i
                            + 2 \cdot \bar\phi_{i+1/2}}
                          {\Delta r_i \cdot \Sigma_i + 2}
   \quad\text{Hébert Eq. (3.434)}

.. math::
   :label: hebert-3-435

   \bar\phi_{i-1/2} \;=\; 2 \cdot \bar\phi_i - \bar\phi_{i+1/2}
   \quad\text{Hébert Eq. (3.435)}

with the cell-averaged source at the starting direction folded from the
Legendre moments via :math:`P_\ell(\pm 1) = (\pm 1)^\ell`:

.. math::
   :label: hebert-3-432-source

   \bar Q_i \;=\; \sum_\ell \frac{2\ell+1}{2}\,Q_\ell(r_i)\,(\pm 1)^\ell

(the fold lives in
:func:`~orpheus.numerics.spaces.radial_characteristic_space.fold_moments_to_radial_characteristic`
— the R14 helper the operator seed arms and the source factories share).

Development history — the seed-strategy zoo (retired 2026-07-04, 2.5d d3)
=========================================================================

The recurrence seed :math:`\psi_{1/2,i}` was historically produced by a
swappable ``PsiHalfAngleSeed`` strategy family on the M-M closure:

* ``ZeroSeed`` — the pre-ERR-026 hardcoded zero (wrong term
  initialization, Mode 3);
* ``CarlsonInwardSweep`` — this module's march driven by the PROXY
  source :math:`\bar Q = \Sigma_t\phi_0/\!\sum w`, exact only at the
  flat-flux equilibrium (ERR-058 b — O(1) wrong off equilibrium, floored
  the curvilinear MMS at ~0.04 L2 independent of mesh, Issue #195);
* ``AngularEdgeExtrapolation`` — the operator-consistent 2-point angular
  extrapolation of the ITERATE, which fixed the matvec (#195) but left
  the SOLVE seeded from the PREVIOUS iterate — the #282 seed LAG (sphere
  cold residual 5.18e5, seed-sensitivity 4.57e-2).

Route (a) (#282, ruling R10) retired the whole strategy family: the
starting-direction flux is now first-class STATE (the
``RadialCharacteristicField`` System-B composite of the coupled state,
present per level under the R12a predicate), the SOLVE marches it directly from the TRUE
q½ source through this function, and the APPLY reads the given carrier
block.  On a non-carrying level (R12a: NODE_ALIGNED
full-circle product rules start ON an edge node, level-symmetric and
full STAGGERED rules start η-degenerate — the τ_raw = 0 / τ_raw = 1
trichotomy is the gated consequence, Q5.4/T26) the closure inlines the
2-point angular-edge extrapolation.  Since Q5.6.3 a CYLINDER has no such
level: admission refuses every non-carrying rule, and the σ_y-FOLDED
family it admits carries on every arc (Q5.6).  See
:meth:`~orpheus.sn.angular.closure.MorelMontryAngularSweep.edge_extrapolated_seed`.

References
==========

* Hébert, A. (2009).  *Applied Reactor Physics*.  §3.9.4 pp. 141-144,
  Eqs. (3.432)-(3.435).  Local copy:
  ``scratch/literature/Hebert(2009)Chapter3.pdf``.
* Pomraning, G.C. (1989).  *The Transport Equation in General
  Geometry*.  NSE 101:330-340 p. 339.  Cross-reference for the
  structural singularity at r = 0 in curvilinear geometry.
* Literature memo: ``.claude/agent-memory/literature-researcher/phase_d_carlson_coupled_pole.md``.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from orpheus.transport.spatial.diamond import _DD_W
from orpheus.transport.spatial.scheme import DiscretizationSchemeBase

if TYPE_CHECKING:
    from collections.abc import Iterable

    from orpheus.numerics.spaces.radial_characteristic_space import (
        RadialCharacteristicBoundarySpace,
        RadialCharacteristicInteriorSpace,
    )

#: The Hébert (3.435) face chain ``f ← 2·c − f`` IS the diamond (``w = ½``)
#: affine chain, so every reverse march below pulls its chain cotangent pair
#: through the ONE w-generic VJP primitive at ``w = _DD_W`` (#311) — the
#: same single-sourcing the scheme layer uses; the pair ``(2f̄, −f̄)`` is the
#: byte-identical ``w=½`` evaluation.
outgoing_face_from_average_transpose = (
    DiscretizationSchemeBase.outgoing_face_from_average_transpose
)


def carlson_inward_sweep_from_source(
    Q_bar: np.ndarray,
    sigma_t: np.ndarray,
    dr: np.ndarray,
    bc_outer_value: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    r"""Run the Hébert §3.9.4 (3.434)-(3.435) starting-direction DD march.

    The direct solver of the starting-direction ODE along the level's
    own ray — the sphere's diameter (:math:`\mu = -1`) or a folded
    cylinder level's ξ = 0 ray (:math:`\eta = -\sin\theta_p`, Q5.6) —
    marches INWARD from ``i = nx-1`` down to ``i = 0``, entering each
    cell through its OUTER face.  The engine is COSINE-AGNOSTIC: the
    caller passes PATH widths (``Δr/|η_start|``; the sphere's ÷1.0 is
    bit-exact), so one recurrence serves both families.  The same recurrence marches the
    OUTWARD :math:`\mu = +1` leg by reversing the cell axis of every
    input and un-reversing the output (orientation is carried by the
    DATA, never a flag — the 2.5a discipline):

    .. code-block:: python

       cells_rev, face_out = carlson_inward_sweep_from_source(
           Q_plus[:, ::-1], sigma_t[:, ::-1], dr[::-1], pole_face,
       )
       cells_plus = cells_rev[:, ::-1]      # outward-marched ψ½⁺ cells
       # face_out is the outer-face (r = R) value — the outflow corner.

    Parameters
    ----------
    Q_bar : np.ndarray, shape ``(ng, nx)``
        Cell-averaged TRUE source at the starting direction — the
        Legendre fold :eq:`hebert-3-432-source` of the within-group
        source moments (``fold_moments_to_radial_characteristic``).  For an
        isotropic source this is :math:`\tfrac12 \bar Q_{\rm iso}`.
    sigma_t : np.ndarray, shape ``(ng, nx)``
        Cell-centred total cross-section, per-group, per-cell.
    dr : np.ndarray, shape ``(nx,)``
        PATH-length cell widths along the march ray — the radial widths
        divided by the start ray's radial cosine (``Δr/|η_start|``;
        the sphere's ray has :math:`|\mu| = 1` so its path widths ARE
        the radial widths, bit-for-bit).
    bc_outer_value : np.ndarray, shape ``(ng,)``
        The ENTRY face value — for the inward leg the outer-face
        (r = R) angular flux at :math:`\mu = -1` (the inflow corner:
        0 for vacuum, the reflected outflow corner for reflective);
        for the reversed outward call the pole-continuation value
        :math:`\psi^+_{1/2}(0) = \psi^-_{1/2}(0)`.

    Returns
    -------
    phi_cells : np.ndarray, shape ``(ng, nx)``
        Cell-centred starting-direction flux
        :math:`\bar\phi_i \equiv \psi_{1/2,i}` (the M-M recurrence seed
        on the inward leg).
    phi_face_final : np.ndarray, shape ``(ng,)``
        The EXIT face value after the last marched cell — the r = 0
        pole face on the inward leg (the pole-continuation datum the
        outward leg starts from), the r = R outer face on the reversed
        outward call (the outflow corner).

    Notes
    -----
    The recurrence is sequential in cells (each step depends on its
    upwind neighbour's face value) and vectorised across groups via
    NumPy broadcasting.
    """
    ng, nx = Q_bar.shape
    phi_aux = np.zeros((ng, nx), dtype=Q_bar.dtype)
    phi_face = bc_outer_value.copy()  # (ng,) — entry face at i = nx
    for k in range(nx - 1, -1, -1):
        denom = dr[k] * sigma_t[:, k] + 2.0       # (ng,)
        phi_cell = (dr[k] * Q_bar[:, k] + 2.0 * phi_face) / denom
        phi_aux[:, k] = phi_cell
        # Hébert (3.435): step to the next (downwind) face.
        phi_face = 2.0 * phi_cell - phi_face
    return phi_aux, phi_face


def carlson_inward_sweep_transpose(
    cells_bar: np.ndarray,
    final_face_bar: np.ndarray,
    sigma_t: np.ndarray,
    dr: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    r"""Euclidean adjoint of :func:`carlson_inward_sweep_from_source`.

    The forward march :math:`(\bar Q, f_{\rm entry}) \mapsto (\bar\phi_{\rm cells},
    f_{\rm exit})` is the linear inward DD recurrence (Hébert 3.434/3.435).  This
    is its transpose — the reverse-mode adjoint (#280 Phase 2.5b): given
    cotangents on the marched cells (:math:`\bar\phi_{\rm cells}`-cotangent
    ``cells_bar``) and the exit face (``final_face_bar``), return the cotangents
    on the source (``Q_bar``) and the entry face (``bc_outer_bar``).

    The forward marches ``k = nx-1 → 0`` (inward); the adjoint retraces
    ``k = 0 → nx-1`` (outward), threading the running face cotangent ``f_bar``
    from the exit face back to the entry face — the seed-block sibling of the
    bulk reverse-scan :func:`ordinate_scan_transpose`.

    Parameters
    ----------
    cells_bar : ndarray, shape ``(ng, nx)``
        Cotangent on the marched cell fluxes :math:`\bar\phi_i`.
    final_face_bar : ndarray, shape ``(ng,)``
        Cotangent on the exit (``phi_face_final``) face.
    sigma_t, dr : ndarray
        The SAME ``(ng, nx)`` cross-section and ``(nx,)`` widths the forward
        march consumed.

    Returns
    -------
    Q_bar : ndarray, shape ``(ng, nx)``
        Cotangent on the cell-averaged source ``Q_bar`` (the forward's input).
    bc_outer_bar : ndarray, shape ``(ng,)``
        Cotangent on the entry face ``bc_outer_value``.
    """
    ng, nx = cells_bar.shape
    Q_bar = np.zeros((ng, nx), dtype=cells_bar.dtype)
    f_bar = final_face_bar.copy()               # cotangent on f[0] = exit face
    for k in range(nx):
        denom = dr[k] * sigma_t[:, k] + 2.0     # (ng,)
        # forward: phi_cell[k] = (dr[k]·Q[k] + 2·f_in)/denom; f_out = 2·phi_cell − f_in.
        # f_bar here is the cotangent on f_out (= the face AFTER cell k).
        avg_cot, f_in_bar = outgoing_face_from_average_transpose(f_bar, _DD_W)
        c_bar = cells_bar[:, k] + avg_cot
        Q_bar[:, k] = (dr[k] / denom) * c_bar
        f_in_bar = f_in_bar + (2.0 / denom) * c_bar
        f_bar = f_in_bar                        # cotangent on f_in = f[k+1], next step
    return Q_bar, f_bar


def radial_characteristic_residual_march(
    sigma: np.ndarray, cells: np.ndarray, two_over_dr: np.ndarray,
    f_entry: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    r"""ONE starting-direction DD-residual march — the forward-direction
    analogue of :func:`carlson_inward_sweep_from_source`.

    Marches the Hébert (3.434) residual ``mᵢ = σᵢ·cᵢ + (2/Δrᵢ)·(cᵢ − fᵢ)``
    with the DD face chain ``f ← 2·cᵢ − f`` in ASCENDING cell order from the
    entry face ``f_entry``; returns ``(rows, f_exit)``.  Both ψ½ legs route
    through this one body — the inward (:math:`\mu = -1`) leg marches its
    REVERSED data (orientation is DATA, never a flag — the 2.5a discipline
    :func:`carlson_inward_sweep_from_source` uses for the SOLVE).

    ``sigma`` / ``cells`` are ``(ng, n)``; ``two_over_dr`` is ``(n,)``;
    ``f_entry`` / ``f_exit`` are ``(ng,)``.
    """
    rows = np.empty_like(cells)
    f = f_entry.copy()
    for i in range(cells.shape[1]):
        rows[:, i] = sigma[:, i] * cells[:, i] + two_over_dr[i] * (cells[:, i] - f)
        f = 2.0 * cells[:, i] - f
    return rows, f


def radial_characteristic_forward_residual(
    interior_values: np.ndarray,
    boundary_values: np.ndarray,
    interior_space: "RadialCharacteristicInteriorSpace",
    boundary_space: "RadialCharacteristicBoundarySpace",
    sigma: np.ndarray, dr: np.ndarray,
    *, levels: "Iterable[int]", start_cosines: "dict[int, float] | None" = None,
) -> tuple[np.ndarray, np.ndarray]:
    r"""The forward ``(L+C)`` action :math:`A_{BB}\,\psi_{1/2} =
    (\mu\,\partial_r + \sigma_t)\,\psi_{1/2}` on the starting-direction block —
    the SINGLE SOURCE of the ψ½ forward residual.

    Per carried level: the Hébert (3.434)-residual of each leg
    (:func:`radial_characteristic_residual_march`) with the DD face chain
    reconstructed from the STATE cells (entry face: the inflow corner for the
    :math:`\mu=-1` leg, that leg's pole face for the :math:`\mu=+1` leg), plus
    the two corner rows — the inflow corner is the identity row, the outflow
    corner the ``streamed − stored`` self-consistency defect (the same
    free-sign convention as the trace outflow slots).  The face chains replay
    the solve's march arithmetic on the stored cells (same ops, same order),
    so the ``apply ∘ solve`` outflow-corner defect closes to ``0.0``
    bit-exactly (the cell round-trip is principled-equiv at ~FP ULP — the
    forward's ``2/Δr`` and the march's ``Δr·σ+2`` reassociate).

    The ONE production caller is the standalone ``A_BB``
    (:meth:`~orpheus.sn.operators.radial_characteristic.RadialCharacteristicOperator.apply`)
    — the walk's fused wrapper retired at step 6 with the joint channel
    (Cardinal Rule 2: no forward twin).

    The state arrives SPLIT-NATIVE (4e): the marched cells on System B's
    interior flat buffer, the r = R corners on its boundary flat buffer —
    the same numbers the retired unified layout interleaved, so the
    residual arithmetic (ops and order) is byte-identical; only the view
    targets differ.  ``sigma`` is the caller's diagonal (:math:`\sigma_t`
    for the fused ``(L+C)``, ZERO for the σ-free streaming block — the seed
    rows are affine in σ like the bulk walk).  Returns the
    ``(interior, boundary)`` residual buffer pair.  ``levels`` are the level
    indices the march visits, ``problem.radial_characteristic_levels`` in the
    problem's order.
    """
    interior_out = np.zeros_like(interior_values)
    boundary_out = np.zeros_like(boundary_values)
    for p in levels:
        # Per-level PATH widths (Q5.6): the start ray at radial cosine s_p
        # traverses Δr of radius over Δr/s_p of path.  Spelled dr/s_p (the
        # same expression the solve's march uses) so the residual replays
        # the march's exact arithmetic and the apply∘solve outflow-corner
        # closure stays bit-exact.  ``None`` / the sphere's s = 1.0 divide
        # bit-exactly — those paths are byte-identical to the pre-Q5.6 code.
        s_p = 1.0 if start_cosines is None else start_cosines[p]
        two_over_dr = 2.0 / (dr / s_p)
        c_minus = interior_space.slot_view(interior_values, p, -1)   # (ng, nx)
        k_minus = boundary_space.slot_view(boundary_values, p, -1)   # (ng,)
        c_plus = interior_space.slot_view(interior_values, p, +1)
        k_plus = boundary_space.slot_view(boundary_values, p, +1)
        # inward starting-direction leg: enter at the outer corner; march the
        # reversed data so the ascending helper covers outer→inner; exit
        # face = pole.
        rows_rev, f_pole = radial_characteristic_residual_march(
            sigma[:, ::-1], c_minus[:, ::-1], two_over_dr[::-1], k_minus,
        )
        interior_space.slot_view(interior_out, p, -1)[:] = rows_rev[:, ::-1]
        # outward leg: pole continuation ψ½⁺(0) = ψ½⁻(0).
        rows_plus, f_outer = radial_characteristic_residual_march(
            sigma, c_plus, two_over_dr, f_pole,
        )
        interior_space.slot_view(interior_out, p, +1)[:] = rows_plus
        # corner rows: inflow = identity I·ψ½.corner(−1); outflow = streamed −
        # stored (the free-sign self-consistency defect).
        boundary_space.slot_view(boundary_out, p, -1)[:] = k_minus
        boundary_space.slot_view(boundary_out, p, +1)[:] = f_outer - k_plus
    return interior_out, boundary_out


def radial_characteristic_forward_residual_transpose(
    interior_values: np.ndarray,
    boundary_values: np.ndarray,
    interior_space: "RadialCharacteristicInteriorSpace",
    boundary_space: "RadialCharacteristicBoundarySpace",
    sigma: np.ndarray, dr: np.ndarray,
    *, levels: "Iterable[int]", start_cosines: "dict[int, float] | None" = None,
) -> tuple[np.ndarray, np.ndarray]:
    r"""Euclidean transpose of :func:`radial_characteristic_forward_residual`
    — the PURE :math:`A_{BB}^{\mathsf T}` reverse-mode (NO ``A_AB`` coupling).

    Exact reverse-mode of the forward straight-line program: the corner rows
    reverse first, then the :math:`\mu=+1` leg's chain (cells descending — the
    reverse of its outward march), the pole continuation hands the running
    face cotangent to the :math:`\mu=-1` leg's reversal (cells ascending), and
    the :math:`\mu=-1` chain's final face cotangent lands on the inflow corner
    (the forward's entry read).

    This is the ``A_BB`` transpose in ISOLATION.  The ``A_AB``
    recurrence-coupling term's transpose is the explicit grid block
    (:meth:`~orpheus.sn.operators.radial_characteristic.RadialCharacteristicSeeding.apply_transpose`);
    that term is NOT part of ``A_BB`` and is never applied here.  The cotangent
    arrives split-native (4e — interior rows / boundary corner rows) and the
    pullback returns the ``(interior, boundary)`` pair; the reversal
    arithmetic is byte-identical to the retired unified spelling.  ``levels``
    are the level indices the reversal visits, in the forward's order.
    """
    interior_out = np.zeros_like(interior_values)
    boundary_out = np.zeros_like(boundary_values)
    for p in levels:
        # Per-level PATH widths — the exact reverse-mode of the forward's
        # dr/s_p spelling (see the forward's comment; sphere byte-identical).
        s_p = 1.0 if start_cosines is None else start_cosines[p]
        two_over_dr = 2.0 / (dr / s_p)
        mb_minus = interior_space.slot_view(interior_values, p, -1)  # m̄½⁻ (ng, nx)
        kb_minus = boundary_space.slot_view(boundary_values, p, -1)  # m̄k⁻ (ng,)
        mb_plus = interior_space.slot_view(interior_values, p, +1)
        kb_plus = boundary_space.slot_view(boundary_values, p, +1)
        cb_minus = interior_space.slot_view(interior_out, p, -1)
        cb_plus = interior_space.slot_view(interior_out, p, +1)
        # reverse the corner rows: mk⁺ = f_R⁺ − k⁺ ⟹ f̄ = m̄k⁺, k̄⁺ = −m̄k⁺;
        # mk⁻ = k⁻ ⟹ k̄⁻ += m̄k⁻.
        boundary_space.slot_view(boundary_out, p, +1)[:] = -kb_plus
        f_bar = kb_plus.copy()
        corner_minus_bar = kb_minus.copy()
        # reverse the + (outward) leg: cells descending.
        for i in range(dr.size - 1, -1, -1):
            avg_cot, f_bar = outgoing_face_from_average_transpose(f_bar, _DD_W)
            cb_plus[:, i] += avg_cot
            cb_plus[:, i] += (sigma[:, i] + two_over_dr[i]) * mb_plus[:, i]
            f_bar += -two_over_dr[i] * mb_plus[:, i]
        # pole continuation: f̄ flows into the − leg's final face.
        # reverse the − (inward) leg: cells ascending.
        for i in range(dr.size):
            avg_cot, f_bar = outgoing_face_from_average_transpose(f_bar, _DD_W)
            cb_minus[:, i] += avg_cot
            cb_minus[:, i] += (sigma[:, i] + two_over_dr[i]) * mb_minus[:, i]
            f_bar += -two_over_dr[i] * mb_minus[:, i]
        # the − chain's entry face was the inflow corner.
        corner_minus_bar += f_bar
        boundary_space.slot_view(boundary_out, p, -1)[:] = corner_minus_bar
    return interior_out, boundary_out


__all__ = [
    "carlson_inward_sweep_from_source",
    "carlson_inward_sweep_transpose",
    "radial_characteristic_residual_march",
    "radial_characteristic_forward_residual",
    "radial_characteristic_forward_residual_transpose",
]
