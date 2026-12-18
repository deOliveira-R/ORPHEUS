r"""L0 — ``SNProblem.angular_trace.layout`` (the per-geometry boundary face layout) foundation tests.

Pins the per-geometry :class:`~orpheus.numerics.coproduct_layout.CoproductLayout`
provider that supplies the flat layout for post-D-G pure-Field
:class:`~orpheus.transport.fields.angular_boundary_flux.AngularBoundaryFlux`.

Geometry coverage:

* 1-D slab — two faces (``xmin``, ``xmax``), each ``(N, ng)``.
* 1-D curvilinear (sphere, cylinder) — single outer face (``xmax``).
* 2-D Cartesian — four faces (``xmin``, ``xmax``, ``ymin``, ``ymax``).

CRITICAL: the layout excludes interior wavefront cache cells (the
pre-D-G ``xmin_xmax_buf`` / ``ymin_ymax_buf`` interior positions
``[1:nx, :]`` and ``[:, 1:ny]`` are NOT here). Interior cells live as
ephemeral local arrays inside ``_sweep_jacobi``, matching the
1-D blueprint pattern (``psi_face_chain_scan`` is local in
``_sweep_1d_unified``).

References
----------

* Depth B plan §3.4 (Option Ω flat-buffer storage) and §6 step D-G.
* `.claude/agent-memory/test-architect/dg_boundary_flux_pure_field_verification.md`
  §3.1 (Rank 5 failure mode — "interior cells in layout").
"""
from __future__ import annotations

import numpy as np
import pytest

from orpheus.geometry import StructuredGeometry
from orpheus.mesh import CellsByCount, Mesh2D, Mesher
from orpheus.numerics.coproduct_layout import CoproductLayout
from orpheus.numerics.quadrature import Quadrature
from orpheus.sn.problem import SNProblem

from tests.gates.sn._test_helpers import placeholder_materials
from orpheus.geometry.deck import MirrorDeck
from orpheus.transport.boundary_conditions import WallCondition
from tests.gates._exterior import conditions_for
from orpheus.geometry.face import Face

#: Exterior conditions of the tags this file's meshes carry (wave 2: a face's role is a deck or an int tag; the condition a tag
#: stands for is declared at the solve, keyword ``boundary_conditions``).
_CONDITIONS = {0: WallCondition.vacuum()}



pytestmark = [pytest.mark.foundation]


# ───────────────────────────────────────────────────────────────────────
# Geometry fixtures
# ───────────────────────────────────────────────────────────────────────


def _slab_mesh(nx: int = 4, ng: int = 2) -> SNProblem:
    mesh = Mesher(StructuredGeometry.slab(
        (0.0, 1.0), (0,), left=0, right=0,
    )).partition(CellsByCount.uniform_width(nx)).mesh
    quad = Quadrature.gauss_legendre(n_ordinates=4)
    return SNProblem(mesh, quad, placeholder_materials(ng=ng), boundary_conditions=conditions_for(mesh, _CONDITIONS))


def _spherical_mesh(nx: int = 4, ng: int = 2) -> SNProblem:
    mesh = Mesher(StructuredGeometry.sphere(
        (0.0, 1.0), (0,), outer=0,
    )).partition(CellsByCount.uniform_width(nx)).mesh
    quad = Quadrature.gauss_legendre(n_ordinates=4)
    return SNProblem(mesh, quad, placeholder_materials(ng=ng), boundary_conditions=conditions_for(mesh, _CONDITIONS))


def _2d_mesh(nx: int = 3, ny: int = 2, ng: int = 2) -> SNProblem:
    mesh = Mesh2D(
        edges_x=np.linspace(0, 1, nx + 1),
        edges_y=np.linspace(0, 1, ny + 1),
        mat_map=np.zeros((nx, ny), dtype=int),
        face_roles={
            Face(0, -1): MirrorDeck(),
            Face(0, +1): MirrorDeck(),
            Face(1, -1): MirrorDeck(),
            Face(1, +1): MirrorDeck(),
        },
    )
    quad = Quadrature.level_symmetric(sn_order=4)
    return SNProblem(mesh, quad, placeholder_materials(ng=ng), boundary_conditions=conditions_for(mesh, _CONDITIONS))


# ───────────────────────────────────────────────────────────────────────
# Per-geometry layouts
# ───────────────────────────────────────────────────────────────────────


class TestBoundaryFaceLayout:
    def test_slab_layout_has_xmin_and_xmax(self) -> None:
        m = _slab_mesh(nx=5, ng=2)
        layout = m.angular_trace.layout
        N = m.quad.n_ordinates
        assert isinstance(layout, CoproductLayout)
        assert set(layout.blocks) == {Face(0, -1), Face(0, +1)}
        assert layout.blocks[Face(0, -1)].shape == (N, 2)
        assert layout.blocks[Face(0, +1)].shape == (N, 2)
        assert layout.total_size == 2 * N * 2

    def test_sphere_layout_has_only_xmax(self) -> None:
        m = _spherical_mesh(nx=5, ng=2)
        layout = m.angular_trace.layout
        N = m.quad.n_ordinates
        assert set(layout.blocks) == {Face(0, +1)}
        assert layout.blocks[Face(0, +1)].shape == (N, 2)
        assert layout.total_size == N * 2

    def test_2d_layout_has_four_faces(self) -> None:
        m = _2d_mesh(nx=3, ny=2, ng=2)
        layout = m.angular_trace.layout
        N = m.quad.n_ordinates
        assert set(layout.blocks) == {Face(0, -1), Face(0, +1), Face(1, -1), Face(1, +1)}
        assert layout.blocks[Face(0, -1)].shape == (N, 2, 2)
        assert layout.blocks[Face(0, +1)].shape == (N, 2, 2)
        assert layout.blocks[Face(1, -1)].shape == (N, 2, 3)
        assert layout.blocks[Face(1, +1)].shape == (N, 2, 3)
        assert layout.total_size == N * 2 * (2 * 2 + 2 * 3)

    def test_2d_layout_excludes_interior_cells(self) -> None:
        """CRITICAL: post-D-G layout contains ONLY face slots.

        Pre-D-G ``xmin_xmax_buf`` had shape ``(N, ng, nx+1, ny)`` =
        ``N*ng*(nx+1)*ny`` cells (face slots ``[0, :]`` and ``[nx, :]``
        PLUS interior slots ``[1:nx, :]``). Post-D-G the boundary
        face layout contains only ``[0, :]`` and ``[nx, :]`` per
        x-face — i.e. ``2 * N*ng*ny``, NOT ``N*ng*(nx+1)*ny``.

        Catches Rank 5 failure mode per the verification memo:
        layout botched to include interior cells (carve incomplete).
        Per Option I (2026-05-28), interior cells live as ephemeral
        local arrays in ``_sweep_jacobi`` — not in AngularBoundaryFlux,
        not in any sweep-private type.
        """
        m = _2d_mesh(nx=3, ny=2, ng=2)
        N = m.quad.n_ordinates
        layout = m.angular_trace.layout
        x_faces = 2 * N * 2 * 2   # xmin + xmax, each (N, ng, ny)
        y_faces = 2 * N * 2 * 3   # ymin + ymax, each (N, ng, nx)
        assert layout.total_size == x_faces + y_faces
        legacy_total = N * 2 * (3 + 1) * 2 + N * 2 * 3 * (2 + 1)
        assert layout.total_size < legacy_total, (
            f"CoproductLayout post-D-G {layout.total_size} should be smaller "
            f"than pre-D-G conflated buffer total {legacy_total} — "
            f"interior cells are ephemeral local arrays in the sweep."
        )

    def test_layout_is_idempotent_property(self) -> None:
        m = _slab_mesh()
        a = m.angular_trace.layout
        b = m.angular_trace.layout
        assert set(a.blocks) == set(b.blocks)
        for name in a.blocks:
            assert a.blocks[name].shape == b.blocks[name].shape
            assert a.blocks[name].offset == b.blocks[name].offset
        assert a.total_size == b.total_size
