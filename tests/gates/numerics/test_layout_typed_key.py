r"""The ψ½ radial sums' ``(level, sign)`` leg layout.

The ψ½ ray is posed as two direct sums
(:func:`~orpheus.numerics.spaces.radial_characteristic_space.radial_interior_space`,
:func:`~orpheus.numerics.spaces.radial_characteristic_space.radial_boundary_space`),
each with one summand per leg, labelled by
:func:`~orpheus.numerics.spaces.radial_characteristic_space.leg_label` and laid out
flat in the order of the single
:func:`~orpheus.numerics.spaces.radial_characteristic_space._leg_keys`
walk (so the level-stride generalization this module pins holds for both sums).

**Why this gate exists (test-architect deliverable-1 gap).** The production
sphere-GL mesh carries exactly **one** seed-carrying μ-level, so every existing
pin exercises the layout at ``n_levels == 1``. At a single level the flat offset
of leg ``(pos, sign)`` is ``sign_pos · per_leg`` — the level-stride term
``2 · pos · per_leg`` is identically zero (``pos == 0`` always) and therefore
**unconstrained**. A typed-key regression in the level-index term (a wrong
emission order, a dropped ``2·`` stride, a re-hand-rolled offset) is invisible to
every single-level test. This module pins the layout at a **multi-level**
synthetic (``levels = (0, 2, 5)``), where ``pos`` runs ``0, 1, 2`` and the stride
term is live — and mutation-proves the golden has teeth. The interior (cells) and
boundary (corner) spaces each carry the ``2·pos`` stride, so both are pinned.

Pure numerics — no mesh: a radial sum needs only ``levels``, the energy factor, ``nx``,
``cell_volumes``. All assertions are ``np.testing.assert_*`` / :func:`pytest.fail`
(function calls — they fire under the canonical ``python -O``, unlike bare
``assert``; vv Mode 8).
"""

from __future__ import annotations

import numpy as np
import pytest

import orpheus.numerics.spaces.radial_characteristic_space as sds_mod
from orpheus.numerics.axis import EnergyAxis
from orpheus.numerics.direct_sum import DirectSumSpace
from orpheus.numerics.factor import Factor, Kind
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.spaces.radial_characteristic_space import leg_label, radial_boundary_space, radial_interior_space

pytestmark = [pytest.mark.foundation]

# The canonical layout conventions, hard-coded HERE (independent of the
# production module) so a production emission-order mutation diverges from the
# golden rather than silently tracking it.
_SIGN_ORDER = (-1, +1)  # sign_pos: -1 → 0 (inward, first), +1 → 1 (outward)


def _closed_form_interior_slot(
    levels: tuple[int, ...], ng: int, nx: int, level: int, sign: int,
) -> tuple[int, tuple[int, ...], int]:
    r"""The ``(offset, shape, flat_size)`` the INTERIOR (cells) sum MUST
    assign, derived from first principles (NOT from the production code):

    * one cells leg = ``(ng, nx)`` ⇒ ``per_leg = ng·nx``;
    * legs walk ``(level ascending, sign ∈ (-1, +1))`` ⇒ leg index
      ``2·pos + sign_pos`` (``pos`` the level's rank, ``sign_pos`` from
      :data:`_SIGN_ORDER`);
    * the slot sits at ``leg_index · per_leg``.
    """
    per_leg = ng * nx
    pos = levels.index(level)
    sign_pos = _SIGN_ORDER.index(sign)
    return (2 * pos + sign_pos) * per_leg, (ng, nx), ng * nx


def _closed_form_boundary_slot(
    levels: tuple[int, ...], ng: int, level: int, sign: int,
) -> tuple[int, tuple[int, ...], int]:
    r"""The ``(offset, shape, flat_size)`` the BOUNDARY (corner) sum MUST
    assign — the corner sibling of :func:`_closed_form_interior_slot` with
    ``per_leg = ng`` (a ``(ng,)`` corner per leg)."""
    per_leg = ng
    pos = levels.index(level)
    sign_pos = _SIGN_ORDER.index(sign)
    return (2 * pos + sign_pos) * per_leg, (ng,), ng


def _assert_layout_matches_closed_form(
    interior: DirectSumSpace,
    boundary: DirectSumSpace,
    levels: tuple[int, ...], ng: int, nx: int,
) -> None:
    r"""Assert every ``(level, sign)`` leg of BOTH radial sums matches the
    closed form (the offset is the start of the leg's slice, the shape the summand's).

    Raises :class:`AssertionError` (via ``np.testing``) on the first mismatch —
    so callers can both USE it as a gate and CATCH it to prove teeth.
    """
    for level in levels:
        for sign in _SIGN_ORDER:
            key = (level, sign)
            ileg = leg_label(level, sign)
            islice = interior.slice_of(ileg)
            ishape = interior.summand(ileg).shape
            i_off, i_shape, i_flat = _closed_form_interior_slot(
                levels, ng, nx, level, sign,
            )
            np.testing.assert_equal(
                islice.start, i_off, err_msg=f"interior offset mismatch at {key}",
            )
            np.testing.assert_equal(
                ishape, i_shape, err_msg=f"interior shape mismatch at {key}",
            )
            np.testing.assert_equal(
                islice.stop - islice.start, i_flat,
                err_msg=f"interior flat_size mismatch at {key}",
            )
            bslice = boundary.slice_of(ileg)
            bshape = boundary.summand(ileg).shape
            b_off, b_shape, b_flat = _closed_form_boundary_slot(
                levels, ng, level, sign,
            )
            np.testing.assert_equal(
                bslice.start, b_off, err_msg=f"boundary offset mismatch at {key}",
            )
            np.testing.assert_equal(
                bshape, b_shape, err_msg=f"boundary shape mismatch at {key}",
            )
            np.testing.assert_equal(
                bslice.stop - bslice.start, b_flat,
                err_msg=f"boundary flat_size mismatch at {key}",
            )


def radial_leg_view(space: DirectSumSpace, flat: np.ndarray, level: int, sign: int) -> np.ndarray:
    r"""The leg ``(level, sign)`` of the flat buffer of a radial sum, as a writable view of its summand's shape: addressed by label, cut by the sum's own slice."""
    leg = leg_label(level, sign)
    return flat[space.slice_of(leg)].reshape(space.summand(leg).shape)


# ── The multi-level fixture ──────────────────────────────────────────────
_LEVELS = (0, 2, 5)
_NG, _NX = 2, 4
_CELL_VOLUMES = np.array([1.5, 2.5, 3.5, 4.5])  # shape (nx,), SPD


def _multilevel_spaces() -> tuple[DirectSumSpace, DirectSumSpace]:
    energy = Factor.whole_on(EnergyAxis.synthetic(_NG), Kind.MEASURE, VarianceChart.DENSITY)
    interior = radial_interior_space(_LEVELS, energy, _NX, _CELL_VOLUMES)
    boundary = radial_boundary_space(_LEVELS, energy, _NX, _CELL_VOLUMES)
    return interior, boundary


# ── The pin ──────────────────────────────────────────────────────────────


def test_multilevel_offsets_match_closed_form():
    r"""Every ``(level, sign)`` leg of both radial sums lands at the closed-form
    offset.

    THE gate the single-level production pins cannot provide: at ``levels =
    (0, 2, 5)`` the level-stride term ``2·pos·per_leg`` is exercised for
    ``pos ∈ {0, 1, 2}`` (interior inward-cells offsets 0, 16, 32 — stride
    ``2·per_leg = 16``).
    """
    interior, boundary = _multilevel_spaces()
    _assert_layout_matches_closed_form(interior, boundary, _LEVELS, _NG, _NX)
    # interior total = n_legs · (ng·nx); boundary total = n_legs · ng.
    n_legs = 3 * 2
    np.testing.assert_equal(interior.shape, (n_legs * (_NG * _NX),))
    np.testing.assert_equal(boundary.shape, (n_legs * _NG,))


def test_multilevel_metric_weights_correspond_to_the_layout_slots():
    r"""Each slot's ``G_sd = V_cell`` weights sit at the slot's flat region.

    The layout offsets AND the state-metric weights are emitted in ONE walk
    over the legs (C2c single-source), so a slot's flat region and its V_cell
    weights must correspond: interior cells → ``V_cell`` per group; boundary
    corner → ``V(r=R)``.  A regression that re-derived the metric order
    independently of the layout walk (the retired parallel ``np.tile``) would
    break this correspondence without moving any offset — so the offset golden
    alone cannot catch it.
    """
    interior, boundary = _multilevel_spaces()
    i_w = np.asarray(interior.metric_diagonal())
    b_w = np.asarray(boundary.metric_diagonal())
    for level in _LEVELS:
        for sign in _SIGN_ORDER:
            cells_w = i_w[interior.slice_of(leg_label(level, sign))]
            corner_w = b_w[boundary.slice_of(leg_label(level, sign))]
            # cells: V_cell per group (ng tiled copies of the nx-vector).
            np.testing.assert_array_equal(cells_w, np.tile(_CELL_VOLUMES, _NG))
            # corner: the r = R gauge weight V[-1] on every group.
            np.testing.assert_array_equal(
                corner_w, np.full(_NG, float(_CELL_VOLUMES[-1])),
            )


def test_multilevel_views_roundtrip_without_aliasing():
    r"""Per-leg writes through the leg's view do not alias.

    The behavioral consequence of correct, non-overlapping offsets: a distinct
    sentinel written into each of the 3 · 2 legs (cells and corner) reads back
    exactly, with no cross-leg bleed. A single-level layout cannot exercise the
    inter-level stride this catches.
    """
    interior, boundary = _multilevel_spaces()
    ibuf = np.zeros(interior.shape)
    bbuf = np.zeros(boundary.shape)
    # Write a unique sentinel per (level, sign) leg.
    sentinels: dict[tuple[int, int], tuple[float, float]] = {}
    tag = 1.0
    for level in _LEVELS:
        for sign in _SIGN_ORDER:
            cell_val, corner_val = tag, tag + 0.5
            radial_leg_view(interior, ibuf, level, sign)[:] = cell_val
            radial_leg_view(boundary, bbuf, level, sign)[:] = corner_val
            sentinels[(level, sign)] = (cell_val, corner_val)
            tag += 10.0
    # Read back — each leg must recover EXACTLY its own sentinel.
    for level in _LEVELS:
        for sign in _SIGN_ORDER:
            cell_val, corner_val = sentinels[(level, sign)]
            np.testing.assert_array_equal(
                radial_leg_view(interior, ibuf, level, sign),
                np.full((_NG, _NX), cell_val),
            )
            np.testing.assert_array_equal(
                radial_leg_view(boundary, bbuf, level, sign),
                np.full((_NG,), corner_val),
            )


# ── Why multi-level: the stride term is single-level-blind ───────────────


def test_level_stride_term_is_single_level_blind():
    r"""``2·pos`` vs ``pos`` coincide at one level, diverge from ``pos = 1``.

    A pure-arithmetic demonstration (no production call) that the level-index
    coefficient is unobservable at ``n_levels == 1`` — the reason a single-level
    fixture is an insufficient pin and this module builds a 3-level one.
    """
    per_leg = _NG * _NX  # the interior (cells) per-leg size

    def leg_offset(pos: int, sign_pos: int, *, correct: bool) -> int:
        stride = (2 * pos) if correct else pos  # the mutant drops the factor 2
        return (stride + sign_pos) * per_leg

    # Single level (pos = 0): correct and mutant are IDENTICAL for both signs.
    for sign_pos in (0, 1):
        np.testing.assert_equal(
            leg_offset(0, sign_pos, correct=True),
            leg_offset(0, sign_pos, correct=False),
        )
    # From pos = 1 the two DIVERGE — only a multi-level fixture sees it.
    np.testing.assert_(leg_offset(1, 0, correct=True) != leg_offset(1, 0, correct=False))
    np.testing.assert_(leg_offset(2, 0, correct=True) != leg_offset(2, 0, correct=False))


# ── Teeth: a production emission-order mutation reds the golden ───────────


def test_offset_golden_reds_under_production_emission_mutation(monkeypatch):
    r"""Corrupting the production leg-emission order REDs the multi-level golden.

    Mutation-proof that :func:`test_multilevel_offsets_match_closed_form` is not
    vacuous. Reversing the module's ``_SIGNS`` constant to ``(+1, -1)`` flips the
    within-leg sign order that the walk emits — so ``(level, -1)`` and
    ``(level, +1)`` legs swap offsets, diverging from the hard-coded
    :data:`_SIGN_ORDER` golden. ``monkeypatch`` auto-restores ``_SIGNS`` (never a
    ``git checkout`` on an uncommitted file).
    """
    monkeypatch.setattr(sds_mod, "_SIGNS", (+1, -1))
    interior, boundary = _multilevel_spaces()
    try:
        _assert_layout_matches_closed_form(interior, boundary, _LEVELS, _NG, _NX)
    except AssertionError:
        return  # expected — the golden caught the emission-order corruption.
    pytest.fail(
        "the offset golden did NOT red under the _SIGNS emission-order "
        "mutation — the gate is vacuous (a wrong layout would ship green)."
    )
