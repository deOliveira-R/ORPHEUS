"""The indicator basis refuses descending edges, and ascending edges put the fast groups in the high cell (the orientation trap).

The orientation trap (P5.0 memo FLAG 1)
---------------------------------------
``IndicatorBasis.evaluate`` buckets points into cells by the interval body of the partition its edges cut, which assumes
ASCENDING edges. The canonical ``eg`` is DESCENDING. Feeding descending coarse edges to ``IndicatorBasis`` used to build a
basis whose partition still held (row-sums stay 1, because every point lands in an end cell at worst) while it silently
REVERSED the coarse-group order (fast fine groups landed in the thermal coarse column). The basis now refuses descending edges
when it is built, so the trap cannot be walked into; the ``overlap_to`` law that stays pinned is the coarse-group ORDER
(fast-first), which ``TestOrientationTrap`` shows against the live ``IndicatorBasis`` with the ascending edges it accepts.

These two rows exercise only :class:`~orpheus.numerics.basis.indicator_basis.IndicatorBasis` (numerics): they moved from
``tests/gates/data/test_energy_grid.py`` by the layer-DAG re-filing (Phase 1b, 2026-10-26), and the data-side law
they motivate (``EnergyGrid.overlap_to`` keeps the coarse groups fast-first) stays there as
``TestOverlapToIntrinsic::test_coarse_group_order_is_fast_first``. The descending grid ``_EG_DESC`` is defined here, the lower layer, and that file imports it.

vv Mode-8: every assertion is ``np.testing.*`` (the suite runs ``-O``; bare ``assert`` is stripped).
"""

from __future__ import annotations

import numpy as np
import pytest

from orpheus.geometry.manifold import HALF_LINE
from orpheus.numerics.basis.indicator_basis import IndicatorBasis

pytestmark = pytest.mark.foundation


# A small DESCENDING energy grid: 4 groups, fast-first (group 0 fastest).
_EG_DESC = np.array([1.0e7, 1.0e6, 1.0e3, 1.0e0, 1.0e-5])  # 5 edges → 4 groups


# ══════════════════════════════════════════════════════════════════════
# The orientation trap — demonstrated against the LIVE IndicatorBasis
# (needs NO SUT; pins the FLAG-1 silent coarse-group-order reversal)
# ══════════════════════════════════════════════════════════════════════


class TestOrientationTrap:
    """The descending-edge refusal that retired the coarse-group-order reversal.

    These run unconditionally — they exercise the live ``IndicatorBasis``:
    the first that it refuses the descending edges that used to reverse the
    coarse-group ORDER, the second what the ascending edges it accepts do.
    """

    @staticmethod
    def _fine_points(eg_desc: np.ndarray) -> np.ndarray:
        """Geometric-midpoint representative energy of each fine group."""
        return np.sqrt(eg_desc[:-1] * eg_desc[1:])

    def test_descending_edges_are_refused(self) -> None:
        """Descending coarse edges are refused when the basis is built, so no coarse order can be reversed in silence.

        The edges are the ones the basis used to accept and answer with a reversed order: fast fine groups (low fine-index,
        high energy) landed in the HIGH coarse column. Mutation: drop the edge check of ``IndicatorBasis.__post_init__``.
        """
        coarse_desc = np.array([1.0e7, 1.0e3, 1.0e-5])
        with pytest.raises(ValueError):
            IndicatorBasis(edges_per_axis=(coarse_desc,), partition_of=HALF_LINE)

    def test_ascending_edges_required_for_fast_first(self) -> None:
        """Reversing edges to ASCENDING is what the partition's intervals need.

        With ascending coarse edges the fast fine groups map to the HIGH
        ascending-cell index; the implementer must reverse that cell axis
        back to recover fast-first coarse groups (or build the partition map
        explicitly, orientation-free).
        """
        fine_pts = self._fine_points(_EG_DESC)
        coarse_asc = np.array([1.0e-5, 1.0e3, 1.0e7])     # ascending
        table = IndicatorBasis(
            edges_per_axis=(coarse_asc,), partition_of=HALF_LINE,
        ).evaluate(fine_pts)
        np.testing.assert_array_equal(table.sum(axis=1), np.ones(4))
        # Fast fine groups (high energy) → high ascending-cell index (1).
        np.testing.assert_array_equal(
            table.argmax(axis=1), np.array([1, 1, 0, 0]),
            err_msg="ascending-edge cell index puts fast groups in the high cell",
        )
