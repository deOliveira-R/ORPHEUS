r"""The legacy-mesh adapter: translation between an axis tuple and a structured mesh.

:func:`axes_from_legacy_mesh` reads the per-axis edges and endpoint roles of a
:class:`~orpheus.mesh.structured.Mesh1D` or
:class:`~orpheus.mesh.structured.Mesh2D` into a tuple of
:class:`~orpheus.mesh.axis.AxisMesh` / :class:`~orpheus.mesh.axis.RadialAxisMesh`;
:func:`legacy_mesh_from_axes` builds the structured mesh an axis tuple
describes, the adapter mesh :meth:`~orpheus.sn.problem.SNProblem.from_axes`
synthesizes for the consumers still reading ``SNProblem.mesh``.

The adapter knows both the axis primitive (:mod:`orpheus.mesh.axis`) and the
structured mesh (:mod:`orpheus.mesh.structured`), so it carries more knowledge
than either and lives above both: it imports the two, and neither imports it.
It sat in :mod:`orpheus.mesh.axis` until the layer-DAG campaign (2026-10),
where its function-local import of the structured mesh closed the cycle
``axis -> structured -> face_roles -> axis`` (the criterion:
``docs/architecture/layering.rst``). Each half retires when its consumers
read axes (#646): :func:`legacy_mesh_from_axes` when no consumer reads
``SNProblem.mesh`` at d <= 2, :func:`axes_from_legacy_mesh` when the
``Mesh1D``/``Mesh2D`` entry surfaces are axis-native. Retiring both is
deleting this module.

:func:`structured_of` is the one door by which a carrier takes a mesh: an old mesh, or an axis tuple with its cell table, becomes the
:class:`~orpheus.mesh.structured.StructuredMesh` over the coarsest domain that carries it, and a structured mesh passes unchanged. It is an interim
whose only callers are the constructors of the carriers; it retires with this module.
"""

from __future__ import annotations

import numpy as np

from collections.abc import Mapping

from orpheus.geometry.deck import FaceRole
from orpheus.geometry.face import Face
from orpheus.geometry import CoordSystem
from orpheus.geometry.domain import Domain, coordinate_word, orbit_space_of
from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition
from orpheus.mesh.axis import (
    Axis1D,
    AxisCoord,
    AxisMesh,
    RadialAxisMesh,
    coord_system,
    roles_of_axes,
    spatial_shape,
)
from orpheus.mesh.structured import Mesh1D, Mesh2D, StructuredMesh
from orpheus.values.content import FrozenMapping


# ═══════════════════════════════════════════════════════════════════════
# Legacy-mesh → axis-tuple adapter
# ═══════════════════════════════════════════════════════════════════════

def axes_from_legacy_mesh(mesh) -> tuple[Axis1D, ...]:
    r"""Extract the canonical axis tuple from a legacy ``Mesh1D`` /
    ``Mesh2D``.

    Wraps the legacy mesh's per-axis edge arrays + face roles in
    :class:`AxisMesh` / :class:`RadialAxisMesh` so the
    :class:`~orpheus.sn.problem.SNProblem` constructor can expose
    :attr:`SNProblem.axes` regardless of which constructor surface the
    caller used.

    Mesh1D mapping (per coordinate system):

    * ``CARTESIAN`` → ``(AxisMesh(edges=mesh.edges,
      role_low=mesh.face_roles[Face(0, -1)], role_high=mesh.face_roles[Face(0, +1)]),)``.
    * ``SPHERICAL`` → ``(RadialAxisMesh(edges=mesh.edges,
      coord=RADIAL_SPHERICAL, role_outer=mesh.outer_role,
      role_inner=...),)``. A solid body has one face (the centre is an
      interior point and carries no role). On a hollow body the inner face
      is a tag the axis carries as ``role_inner`` and the trace inventory
      does not list (no inner-surface trace, #511); the adapter synthesizes
      no cavity.
    * ``CYLINDRICAL`` → same as SPHERICAL with
      ``RADIAL_CYLINDRICAL``.

    Mesh2D mapping (Cartesian only — :class:`Mesh2D` cylindrical is
    not used by any SN sweep today):

    * ``CARTESIAN`` → ``(AxisMesh(edges=mesh.edges_x,
      role_low=face_roles[Face(0, -1)], role_high=face_roles[Face(0, +1)]),
      AxisMesh(edges=mesh.edges_y, role_low=face_roles[Face(1, -1)],
      role_high=face_roles[Face(1, +1)]))``.
    """
    if isinstance(mesh, Mesh1D):
        if mesh.coord == CoordSystem.CARTESIAN:
            return (
                AxisMesh(
                    edges=mesh.edges,
                    role_low=mesh.face_roles[Face(0, -1)],
                    role_high=mesh.face_roles[Face(0, +1)],
                ),
            )
        if mesh.coord == CoordSystem.SPHERICAL:
            return (
                RadialAxisMesh(
                    edges=mesh.edges,
                    coord=AxisCoord.RADIAL_SPHERICAL,
                    role_outer=mesh.outer_role,
                    role_inner=mesh.face_roles.get(Face(0, -1)),
                ),
            )
        if mesh.coord == CoordSystem.CYLINDRICAL:
            return (
                RadialAxisMesh(
                    edges=mesh.edges,
                    coord=AxisCoord.RADIAL_CYLINDRICAL,
                    role_outer=mesh.outer_role,
                    role_inner=mesh.face_roles.get(Face(0, -1)),
                ),
            )
        raise ValueError(
            f"axes_from_legacy_mesh: unsupported Mesh1D.coord {mesh.coord!r}"
        )

    if isinstance(mesh, Mesh2D):
        if mesh.coord != CoordSystem.CARTESIAN:
            raise NotImplementedError(
                f"axes_from_legacy_mesh: 2-D non-Cartesian "
                f"(coord={mesh.coord!r}) has no SN sweep today; "
                f"axis-tuple extraction is undefined."
            )
        roles = mesh.face_roles
        return (
            AxisMesh(edges=mesh.edges_x, role_low=roles[Face(0, -1)], role_high=roles[Face(0, +1)]),
            AxisMesh(edges=mesh.edges_y, role_low=roles[Face(1, -1)], role_high=roles[Face(1, +1)]),
        )

    raise TypeError(
        f"axes_from_legacy_mesh: expected Mesh1D or Mesh2D; "
        f"got {type(mesh).__name__}"
    )


# ═══════════════════════════════════════════════════════════════════════
# Axis-tuple → legacy-mesh ADAPTER builder (for SNProblem.from_axes)
# ═══════════════════════════════════════════════════════════════════════

def legacy_mesh_from_axes(
    axes: tuple[Axis1D, ...],
    mat_map: np.ndarray | None = None,
):
    r"""Build the legacy :class:`Mesh1D` / :class:`Mesh2D` ADAPTER for an axis tuple.

    C5.1 (#225): this is NO LONGER a round-trip source — the axes an
    :class:`~orpheus.sn.problem.SNProblem` carries are the caller's
    objects verbatim. :meth:`SNProblem.from_axes` calls this builder only
    to synthesize the d≤2 ``SNProblem.mesh`` adapter for the consumers
    still reading through it (1-D reduced streaming construction,
    trace build, realizer metadata) — each dissolves across C5.2–C5.5,
    and this builder narrows/retires with them.

    Parameters
    ----------
    axes : tuple of Axis1D
        Axes describing the mesh. Length 1 → :class:`Mesh1D`;
        length 2 → :class:`Mesh2D` Cartesian. Length ≥3 is not
        supported in C1 (no ``Mesh3D`` dataclass exists today —
        D9 of the ultraplan).
    mat_map : ndarray or None
        Material-id assignment. Shape ``(n_0,)`` for 1-D or
        ``(n_0, n_1)`` for 2-D. Defaults to all-zeros (single
        material with id 0).
    """
    shape = spatial_shape(axes)
    if mat_map is None:
        mat_map = np.zeros(shape, dtype=int)
    else:
        mat_map = np.asarray(mat_map, dtype=int)
        # NOTE: SNProblem._init_core re-validates this shape — it is the
        # SURVIVING guard when this adapter builder retires with the
        # legacy mesh consumers (C5.2-C5.5); do not delete the
        # _init_core copy as "redundant" with this one.
        if mat_map.shape != shape:
            raise ValueError(
                f"legacy_mesh_from_axes: mat_map shape {mat_map.shape} "
                f"must match spatial_shape={shape}"
            )

    if len(axes) == 1:
        (ax,) = axes
        coord = coord_system(axes)
        edges = np.asarray(ax.edges, dtype=float)
        # No geometry: each maximal run of one material is a region (labelling by
        # material id would fuse disjoint pieces of one material into one region).
        materials = mat_map.ravel()
        run_starts = np.r_[True, materials[1:] != materials[:-1]]
        return Mesh1D(
            coord=coord,
            edges=edges,
            volumes=coord.measure(edges),
            region_ids=np.cumsum(run_starts) - 1,
            region_materials=tuple(materials[run_starts].tolist()),
            face_roles=roles_of_axes(axes),
        )

    if len(axes) == 2:
        ax0, ax1 = axes
        if ax0.coord != AxisCoord.CARTESIAN or ax1.coord != AxisCoord.CARTESIAN:
            raise NotImplementedError(
                f"legacy_mesh_from_axes: 2-D non-Cartesian (axes coords "
                f"{ax0.coord!r}, {ax1.coord!r}) has no Mesh2D today."
            )
        return Mesh2D(
            ax0.edges, ax1.edges, mat_map,
            face_roles=roles_of_axes(axes),
            coord=CoordSystem.CARTESIAN,
        )

    raise NotImplementedError(
        f"legacy_mesh_from_axes: the legacy mesh ADAPTER is genuinely "
        f"d≤2 (Mesh1D / Mesh2D are the d≤2 user-facing dataclasses); "
        f"{len(axes)}-axis meshes are mesh-adapter-free by design — "
        f"construct via SNProblem.from_axes (C5.5, #225), which passes "
        f"mesh=None at d≥3 and never calls this builder."
    )


# ═══════════════════════════════════════════════════════════════════════
# Old mesh / axis tuple → StructuredMesh (the door of the carriers)
# ═══════════════════════════════════════════════════════════════════════

def _cells_of(edges_per_axis: tuple[np.ndarray, ...]) -> RegionPartition:
    """The cells of a product of bounded axes: one factor per axis, cut at the interior edges, the ends its bounds."""
    factors = tuple(
        LevelCuts(Level.axis(a), tuple(float(x) for x in e[1:-1]), Bounded(float(e[0])), Bounded(float(e[-1])))
        for a, e in enumerate(edges_per_axis)
    )
    return RegionPartition(factors, Box(tuple(float(e[0]) for e in edges_per_axis), tuple(float(e[-1]) for e in edges_per_axis)))


def _structured_of_table(
    coord: CoordSystem, edges_per_axis: tuple[np.ndarray, ...], table: np.ndarray, roles: "Mapping[Face, FaceRole]",
) -> StructuredMesh:
    """The mesh of the cells cut by ``edges_per_axis`` over the coarsest domain carrying ``table``, one material per cell (the integrated measures)."""
    cells = _cells_of(edges_per_axis)
    domain = Domain.carrying(orbit_space_of(coord, len(edges_per_axis)), cells, np.asarray(table, dtype=int), roles)
    return StructuredMesh.over(domain, cells)


def _structured_of_mesh1d(mesh: Mesh1D) -> StructuredMesh:
    """A ``Mesh1D`` keeps its regions: a region is a maximal run of one label, so two adjacent intervals of one material stay two regions, and its stored measures.

    A region of a domain is one connected interval of its cuts, numbered in geometric order, and a regionwise field is indexed by that number. A ``Mesh1D`` whose
    region label of a cell is not the number of its run (a permuted order, or one label on two separated runs) colours its regions a second time beside the
    material, which the domain does not carry: it has no faithful upgrade and is refused, naming the first cell whose label is not its run number.

    ELEGANCE-DEBT[door] #646: retires with :func:`structured_of`, at step 5 of the flip of the consumers (U9b); a regionwise field of such a mesh is re-posed per region.
    """
    edges = np.asarray(mesh.edges, dtype=float)
    ids = np.asarray(mesh.region_ids)
    starts = np.flatnonzero(np.r_[True, ids[1:] != ids[:-1]])
    run_numbers = np.cumsum(np.r_[False, ids[1:] != ids[:-1]])
    if (off := np.flatnonzero(ids != run_numbers)).size:
        j = int(off[0])
        raise ValueError(
            f"structured_of: the Mesh1D's region label {int(ids[j])} of cell {j} is not its run number {int(run_numbers[j])}: a region of the domain is one interval numbered in "
            "geometric order, so a regionwise field of this mesh has no faithful upgrade and must be re-posed per region"
        )
    breakpoints = [float(edges[0]), *(float(edges[j]) for j in starts[1:]), float(edges[-1])]
    domain = Domain.interval(mesh.coord, breakpoints, [int(mesh.mat_ids[j]) for j in starts], dict(mesh.face_roles))
    structured = StructuredMesh(domain, _cells_of((edges,)), (np.asarray(mesh.volumes),))
    structured.__dict__["areas"] = mesh.areas  # the old mesh's own array, so the face areas stay one object through the door
    return structured


def _chart_of_axes(axes: "tuple[AxisMesh | RadialAxisMesh, ...]") -> CoordSystem:
    """The coordinate word of an axis tuple: :func:`~orpheus.mesh.axis.coord_system`, except that a radial cylindrical axis beside a Cartesian one is the cylindrical word
    on two axes, the (r, z) mesh, which the carriers refuse by :func:`~orpheus.transport.mesh.curvilinear_scope.refuse_curvilinear_2d` (one refusal, one spelling)."""
    try:
        return coord_system(axes)
    except NotImplementedError:
        if len(axes) == 2 and axes[0].coord is AxisCoord.RADIAL_CYLINDRICAL and axes[1].coord is AxisCoord.CARTESIAN:
            return CoordSystem.CYLINDRICAL
        raise


def structured_of(mesh, cell_materials: np.ndarray | None = None) -> StructuredMesh:
    r"""The :class:`~orpheus.mesh.structured.StructuredMesh` an old mesh, or an axis tuple with its cell table, describes; a structured mesh is returned as it is.

    * A :class:`~orpheus.mesh.structured.Mesh1D` keeps its regions (a regionwise integral tells two regions of one material apart) and its stored cell measures, so
      its volumes, edges, cell materials and face roles are the old mesh's bit for bit. The labels of its regions are renumbered in order of appearance.
    * A :class:`~orpheus.mesh.structured.Mesh2D`, or a tuple of :class:`~orpheus.mesh.axis.AxisMesh` / :class:`~orpheus.mesh.axis.RadialAxisMesh` with a cell table
      (``cell_materials``, one material per cell; all zeros when omitted), holds no region: its domain is the coarsest one carrying the table
      (:meth:`~orpheus.geometry.domain.Domain.carrying`) and its measures are the integrated ones. A tuple of two or more axes that is not Cartesian is refused as
      :func:`~orpheus.mesh.axis.coord_system` refuses it, except the (r, z) pair, which is the cylindrical mesh of two axes that the carriers refuse.
    * A mesh that is already structured holds its cell materials, so none is given beside it.

    ELEGANCE-DEBT[door] #646: retires when no carrier or test builder is given an old mesh or an axis tuple, at step 5 of the flip of the consumers (U9b); this module goes with it.
    """
    if isinstance(mesh, StructuredMesh):
        if cell_materials is not None:
            raise TypeError("structured_of: a StructuredMesh holds its cell materials; none is given beside it")
        return mesh
    if isinstance(mesh, (Mesh1D, Mesh2D)):
        if cell_materials is not None:
            raise TypeError(f"structured_of: a {type(mesh).__name__} holds its cell materials; none is given beside it")
        if isinstance(mesh, Mesh1D):
            return _structured_of_mesh1d(mesh)
        return _structured_of_table(mesh.coord, (np.asarray(mesh.edges_x, dtype=float), np.asarray(mesh.edges_y, dtype=float)), mesh.mat_map, dict(mesh.face_roles))
    if isinstance(mesh, tuple) and mesh and all(isinstance(a, (AxisMesh, RadialAxisMesh)) for a in mesh):
        edges = tuple(np.asarray(a.edges, dtype=float) for a in mesh)
        cells_shape = tuple(len(e) - 1 for e in edges)
        table = np.zeros(cells_shape, dtype=int) if cell_materials is None else np.asarray(cell_materials, dtype=int)
        if table.shape != cells_shape:
            raise ValueError(f"structured_of: the cell table has shape {table.shape}, the cells have shape {cells_shape}")
        chart = _chart_of_axes(mesh)
        return _structured_of_table(chart, edges, table, roles_of_axes(mesh, chart))
    raise TypeError(f"structured_of: a Mesh1D, a Mesh2D, a StructuredMesh or a non-empty tuple of axes, got {type(mesh).__name__}")


def axes_of_structured(mesh: StructuredMesh) -> tuple[Axis1D, ...]:
    r"""The axis tuple a :class:`~orpheus.mesh.structured.StructuredMesh` describes: a radial axis for a body of one axis in a curvilinear word, a Cartesian axis otherwise.

    The roles are the domain's (the inner tag of a hollow radial body is the radial axis's ``role_inner``), the labels the canonical ones. The inverse of
    :func:`structured_of` on the axis tuples a carrier admits.

    The tuple is derived once per mesh object and kept on it (the carriers that share a mesh share its axes, as they shared the caller's axes before the carriers read a
    structured mesh).

    ELEGANCE-DEBT[door] #646: retires with :func:`structured_of`, at step 5 of the flip of the consumers (U9b).
    """
    if (held := mesh.__dict__.get(_AXES_SLOT)) is not None:
        return held
    axes = _axes_of_structured(mesh)
    mesh.__dict__[_AXES_SLOT] = axes
    return axes


_AXES_SLOT = "_axes_of_structured"


def _axes_of_structured(mesh: StructuredMesh) -> tuple[Axis1D, ...]:
    roles = mesh.domain.roles
    word = coordinate_word(mesh.domain)
    if mesh.ndim == 1 and word is not CoordSystem.CARTESIAN:
        chart = {CoordSystem.SPHERICAL: AxisCoord.RADIAL_SPHERICAL, CoordSystem.CYLINDRICAL: AxisCoord.RADIAL_CYLINDRICAL}[word]
        return (RadialAxisMesh(edges=mesh.edges_along(0), coord=chart, role_outer=roles[Face(0, +1)], role_inner=roles.get(Face(0, -1))),)
    return tuple(AxisMesh(edges=mesh.edges_along(a), role_low=roles[Face(a, -1)], role_high=roles[Face(a, +1)]) for a in range(mesh.ndim))
