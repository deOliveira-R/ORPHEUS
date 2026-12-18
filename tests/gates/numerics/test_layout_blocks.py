r"""L0 — :class:`~orpheus.numerics.coproduct_layout.CoproductLayout` foundation tests.

The L1 primitive that powers post-D-G
:class:`~orpheus.transport.fields.angular_boundary_flux.AngularBoundaryFlux`. Pins:

* :class:`LayoutBlock` invariants (``flat_size`` the derived ``prod(shape)``,
  ``offset >= 0``).
* :class:`CoproductLayout` invariants (``total_size == sum(slot.flat_size)``,
  contiguous packing with no gap or overlap).
* :class:`LayoutBlock.slice_view` returns a memory-shared view (no copy).
* :meth:`CoproductLayout.from_named_shapes` produces contiguous offsets in
  iteration order.

References
----------

* Depth B plan §3.4 (Option Ω flat-buffer storage).
* Plan §6 step D-G prep.
"""
from __future__ import annotations

import numpy as np
import pytest

from orpheus.geometry.face import Face

from orpheus.numerics.coproduct_layout import CoproductLayout, LayoutBlock


pytestmark = [pytest.mark.foundation]


# ───────────────────────────────────────────────────────────────────────
# A. LayoutBlock invariants
# ───────────────────────────────────────────────────────────────────────


class TestLayoutBlockInvariants:
    def test_flat_size_matches_prod_shape(self) -> None:
        layout = CoproductLayout.from_named_shapes([(Face(0, -1), (4, 3))])
        assert layout.blocks[Face(0, -1)].flat_size == 12

    def test_flat_size_is_derived_not_stored(self) -> None:
        # A stored size could disagree with the shape; the property cannot, and the constructor takes no such keyword.
        with pytest.raises(TypeError):
            LayoutBlock(key=Face(0, -1), shape=(4, 3), flat_size=11)  # type: ignore[call-arg]

    def test_frozen(self) -> None:
        from dataclasses import FrozenInstanceError
        slot = CoproductLayout.from_named_shapes([(Face(0, -1), (4,))]).blocks[Face(0, -1)]
        with pytest.raises(FrozenInstanceError):
            slot.offset = 1  # type: ignore[misc]


class TestLayoutBlockSliceView:
    def test_slice_view_round_trip(self) -> None:
        flat = np.arange(20, dtype=float)
        slot = CoproductLayout.from_named_shapes([("lead", (4,)), ("middle", (2, 3))]).blocks["middle"]
        view = slot.slice_view(flat)
        assert view.shape == (2, 3)
        np.testing.assert_array_equal(view, flat[4:10].reshape(2, 3))

    def test_slice_view_is_memory_shared(self) -> None:
        flat = np.zeros(10, dtype=float)
        slot = CoproductLayout.from_named_shapes([("lead", (2,)), ("seg", (4,))]).blocks["seg"]
        view = slot.slice_view(flat)
        view[:] = 5.0
        np.testing.assert_array_equal(flat[2:6], np.full(4, 5.0))
        assert flat[0] == 0.0 and flat[6] == 0.0

    def test_slice_view_reshape_2d(self) -> None:
        flat = np.arange(24, dtype=float)
        slot = CoproductLayout.from_named_shapes([("lead", (8,)), ("square", (2, 2, 2))]).blocks["square"]
        view = slot.slice_view(flat)
        assert view.shape == (2, 2, 2)
        np.testing.assert_array_equal(view.ravel(), flat[8:16])


# ───────────────────────────────────────────────────────────────────────
# B. CoproductLayout invariants
# ───────────────────────────────────────────────────────────────────────


class TestCoproductLayoutInvariants:
    def test_total_size_is_the_sum_of_the_sizes(self) -> None:
        layout = CoproductLayout.from_named_shapes([("a", (3,)), ("b", (4,))])
        assert layout.total_size == 7

    def test_duplicate_keys_raise(self) -> None:
        with pytest.raises(ValueError, match="distinct"):
            CoproductLayout.from_named_shapes([("a", (3,)), ("a", (2,))])


# ───────────────────────────────────────────────────────────────────────
# C. CoproductLayout.from_named_shapes — the canonical constructor
# ───────────────────────────────────────────────────────────────────────


class TestFromNamedShapes:
    def test_two_face_slab_1g(self) -> None:
        layout = CoproductLayout.from_named_shapes([
            (Face(0, -1), (2, 1)),
            (Face(0, +1), (2, 1)),
        ])
        assert layout.total_size == 4
        assert layout.blocks[Face(0, -1)].offset == 0
        assert layout.blocks[Face(0, -1)].flat_size == 2
        assert layout.blocks[Face(0, +1)].offset == 2
        assert layout.blocks[Face(0, +1)].flat_size == 2

    def test_one_face_sphere(self) -> None:
        layout = CoproductLayout.from_named_shapes([(Face(0, +1), (4, 3))])
        assert layout.total_size == 12
        assert Face(0, -1) not in layout.blocks
        assert layout.blocks[Face(0, +1)].offset == 0

    def test_four_face_2d_cartesian(self) -> None:
        # N=4, ng=2, nx=3, ny=2 — typical small 2-D mesh
        N, ng, nx, ny = 4, 2, 3, 2
        layout = CoproductLayout.from_named_shapes([
            (Face(0, -1), (N, ng, ny)),  # 16
            (Face(0, +1), (N, ng, ny)),  # 16
            (Face(1, -1), (N, ng, nx)),  # 24
            (Face(1, +1), (N, ng, nx)),  # 24
        ])
        expected_total = N * ng * (2 * ny + 2 * nx)
        assert layout.total_size == expected_total == 80

        # Verify contiguous packing.
        assert layout.blocks[Face(0, -1)].offset == 0
        assert layout.blocks[Face(0, +1)].offset == 16
        assert layout.blocks[Face(1, -1)].offset == 32
        assert layout.blocks[Face(1, +1)].offset == 56

    def test_per_face_shapes_reachable_via_slice_view(self) -> None:
        N, ng, nx, ny = 4, 2, 3, 2
        layout = CoproductLayout.from_named_shapes([
            (Face(0, -1), (N, ng, ny)),
            (Face(0, +1), (N, ng, ny)),
            (Face(1, -1), (N, ng, nx)),
            (Face(1, +1), (N, ng, nx)),
        ])
        flat = np.zeros(layout.total_size)

        xmin_view = layout.blocks[Face(0, -1)].slice_view(flat)
        ymax_view = layout.blocks[Face(1, +1)].slice_view(flat)
        assert xmin_view.shape == (N, ng, ny)
        assert ymax_view.shape == (N, ng, nx)

        xmin_view[:] = 1.0
        ymax_view[:] = 9.0
        # Pure writes through views must land in the right flat region.
        np.testing.assert_array_equal(flat[:16], np.full(16, 1.0))
        np.testing.assert_array_equal(flat[56:], np.full(24, 9.0))
        # Other regions untouched.
        np.testing.assert_array_equal(flat[16:56], np.zeros(40))


# B3.4c's face-name bijection (``face_name``/``face_normal``/``face_opposite`` of the retired ``orpheus.geometry.faces``)
# retired with those helpers: its laws are the typed face's own, gated in ``tests/gates/geometry/test_face.py`` (the round
# trip and order of the six names, ``opposite`` an involution with no fixed point on the same axis, the parse refusal).
