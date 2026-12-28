"""Mesh data structures for 1-D and 2-D geometries.

A mesh is an immutable description of a spatial domain: cell edges,
material assignments, and derived quantities (volumes, areas,
cell centres).  Solvers receive a mesh and build mutable,
solver-specific state on top of it.

Both :class:`Mesh1D` and :class:`Mesh2D` are frozen dataclasses --
once created, their fields cannot be reassigned.

Mesh construction from geometry
-------------------------------

A :class:`Mesh1D` is built by a :class:`~orpheus.mesh.mesher.Mesher`: load a
:class:`~orpheus.geometry.domain.Domain`, partition it by interval rules
(:mod:`orpheus.mesh.partition`), read the mesh::

    mesh = Mesher(geometry).partition(CellsByCount.uniform_width(8)).mesh

The mesh itself holds no geometry: its coordinate system, cells, the material
of each cell and the role on each boundary face are all it is. The mesher lifts
the geometry's regions and face roles onto the cells and faces.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import KW_ONLY, dataclass, field, replace
import functools
from functools import reduce
from typing import TYPE_CHECKING, assert_never

import numpy as np

from orpheus.geometry.colouring import ColouringSymmetry, UncomputedSymmetries, colouring_symmetry
from orpheus.geometry.deck import FaceRole
from orpheus.geometry.coord import CoordSystem, MeasureCoordinate
from orpheus.geometry.domain import Domain, coordinate_word, orbit_space_of
from orpheus.values.scalars import parse_entries, parse_index, parse_integer, parse_positions
from orpheus.geometry.face import Face
from orpheus.geometry.region_partition import Bounded, Box, RegionPartition
from orpheus.mesh.face_roles import FaceRoles
from orpheus.values.content import ContentIdentity
from orpheus.numerics.mesh_free_function import MeshFreeFunction, RegionwiseConstant, Symbolic

if TYPE_CHECKING:
    from collections.abc import Iterable

    from orpheus.geometry.manifold import FlatQuotient
    from orpheus.geometry.region_partition import Level, LevelCuts
    from orpheus.numerics.basis.indicator_basis import IndicatorBasis
    from orpheus.numerics.measure import DiscreteMeasure


# ═══════════════════════════════════════════════════════════════════════
# Mesh1D
# ═══════════════════════════════════════════════════════════════════════

def _measure_band(edges: np.ndarray, exponent: int, constant: float) -> tuple[np.ndarray, int]:
    r"""The unit and the width of the band inside which a stored cell measure may sit from the integrated one: ``(unit, band)``, the unit one value per cell, in the
    same unit as the measures, and ``band`` a count of units, :math:`2p + 5` (7 on a slab, 9 on a cylinder, 11 on a sphere).

    The measure the stored value is checked against is the shell :math:`c\,(T(r_{j+1}) - T(r_j))` between the realised edges, :math:`T(r) = r^p`. The stored measure
    of an equal-measure cell is the share :math:`m/n`. Each realised edge carries at most 1 ulp from forming :math:`t_j = T(a) + f_j\,\Delta T`, the root's rounding (at
    most 1 ulp, allowing a :math:`\sqrt[p]{\cdot}` that is not correctly rounded) amplified by :math:`p` in :math:`T(r)`, and a half ulp from re-evaluating :math:`T`:
    :math:`p + 1.5` ulp per edge. Two edges, plus the subtraction, the constant and the share (about 2 ulp together), give :math:`2p + 5`. `[M]` The largest gap over
    about 46 000 random legal equal-volume partitions is 3.05, 6.53 and 7.62 ulp (macOS libm); a volume from the wrong coordinate system is about 6e15 ulp off.
    A volume given with its edges (``CellEdges``, a shell) is the measure itself: 0 ulp.

    **The unit is the ulp at the scale of the compared quantity, and the scale depends on the axis.** On a radial axis (:math:`p > 1`, a half-line, an edge never
    negative) the edges carry their rounding at their own magnitude, so the unit is the spacing of :math:`c\,T(r_{j+1})`, the cell's larger end. On a translation axis
    (:math:`p = 1`, :math:`T` linear) the edges are placed affinely in the interval, so an edge's error is at the magnitude of the interval's ENDS whatever the edge's own
    size, and the unit is the spacing of :math:`c \max(|T(r_0)|, |T(r_N)|)`. The spacing of a signed number is negative and of 0 is :math:`5\cdot10^{-324}`, so
    a unit read off the cell's own right edge admitted every positive measure on a cell with a negative right edge and refused a legal cell ending at 0 (`[M]` the slab
    [-3, 3] in 10 equal cells). `[M]` Over 300 slabs (wholly negative, across zero, centred) of up to 2000 cells in four rules, the stored measure is within 3.5 ulp of
    the ends' unit; over positive slabs 2.24 ulp (2.5 ulp of the cell's own edge, the unit before); over [1e6, 1e6+1] and [-1e6-1, -1e6] 0.92.
    """
    e = np.asarray(edges, dtype=float)
    if exponent == 1:
        end = float(np.max(np.abs(constant * MeasureCoordinate(exponent)(np.array([e[0], e[-1]])))))
        return np.full(len(e) - 1, np.spacing(end)), 2 * exponent + 5
    return np.spacing(np.abs(constant * MeasureCoordinate(exponent)(e[1:]))), 2 * exponent + 5


@dataclass(frozen=True, eq=False)
class Mesh1D(ContentIdentity):  # concept: mesh | role: weld | kind: set | welded: mesh, regions
    r"""A 1-D mesh: cells in one coordinate system, a region label on each, a role on each boundary face.

    The general constructor takes exactly what a 1-D discretisation is. A
    mesh is normally built by a :class:`~orpheus.mesh.mesher.Mesher` from a
    :class:`~orpheus.geometry.domain.Domain` and interval rules; the
    constructor is what the mesher, a relabelling or a refinement calls.

    Parameters
    ----------
    coord : CoordSystem
        The coordinate system; it gives the measure and the face areas.
    edges : array_like
        Shape ``(N+1,)``.
        The cell edges, strictly increasing and finite; :math:`r_0 \ge 0` on a
        cylinder or a sphere.
    volumes : array_like
        Shape ``(N,)``.
        The cell volumes (lengths on a slab, areas per unit height on a
        cylinder). Stored, not recomputed: an equal share :math:`m/n` of an
        interval is exact, and the shell between realised edges is not
        (ERR-020). Each must be the coordinate system's measure of its cell
        within :func:`_measure_band` ulp.
    region_ids : array_like of int
        Shape ``(N,)``.
        The region label of each cell, ``0 .. R-1``: the partition the mesh
        refines, which an external mesh carries as its cell labels (Gmsh's
        physical volume groups) and the :class:`~orpheus.mesh.mesher.Mesher`
        writes as each cell's interval. Required; an unlabelled mesh is one
        region. Labels are positions, the convention of a
        :class:`~orpheus.numerics.mesh_free_function.RegionwiseConstant`'s
        rows, so a region table reads out to the cells as :meth:`per_cell`.
    region_materials : tuple of int, length R
        The material id of each region, indexed by label; every entry labels
        some cell. The cells' material ids are derived from it
        (:attr:`mat_ids`, through :meth:`per_cell`), never given beside it. It moves to the system
        with the posing work (#522); the mesh does not hold its geometry,
        because an external mesh has none (the user's ruling of 2026-10-03).
    face_roles : mapping of face name to FaceRole
        The role on each boundary face (a deck or an ``int`` tag), over
        exactly the mesh's :func:`~orpheus.geometry.domain.face_inventory`:
        ``xmin`` and ``xmax`` on a slab or a hollow body, ``xmax`` alone on a
        solid cylinder or sphere, whose centre carries no role. No radial face
        is a deck. Stored as a :class:`~orpheus.mesh.face_roles.FaceRoles`, the
        value :class:`Mesh2D` stores too.

    Notes
    -----
    **Identity is content** (:class:`~orpheus.values.content.ContentIdentity`,
    #405 P1 step 5, 2026-10-02): the coordinate system, edges, volumes,
    region labels, the region → material map and the face roles (the
    material ASSIGNMENT, never the materials' data), so two meshes with the same cells, labels, map and roles
    are equal and hash alike in every process; this is the discretisation
    digest the reference cache keys on, and it never reads the materials.
    Until then the mesh compared bitwise by a hand-written ``__eq__`` and
    could not be hashed.
    """

    coord: CoordSystem
    edges: np.ndarray
    volumes: np.ndarray
    region_ids: np.ndarray
    region_materials: tuple[int, ...]
    face_roles: "Mapping[Face, FaceRole]"

    # Derived from the content, so not content (``compare=False``).
    mat_ids: np.ndarray = field(init=False, repr=False, compare=False)
    widths: np.ndarray = field(init=False, repr=False, compare=False)
    centers: np.ndarray = field(init=False, repr=False, compare=False)
    areas: np.ndarray = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        if not isinstance(self.coord, CoordSystem):
            raise TypeError(
                f"Mesh1D.coord is a CoordSystem member, got {type(self.coord).__name__}"
            )
        edges = parse_positions(self.edges, "Mesh1D.edges")
        if len(edges) < 2 or not np.all(np.diff(edges) > 0):
            raise ValueError(
                f"Mesh1D.edges are at least two strictly increasing positions; got {edges}"
            )
        if self.coord is not CoordSystem.CARTESIAN and edges[0] < 0.0:
            raise ValueError(
                f"Mesh1D.edges: a radial coordinate starts at r_0 >= 0, got {edges[0]!r}"
            )
        n = len(edges) - 1
        volumes = parse_positions(self.volumes, "Mesh1D.volumes")
        if volumes.shape != (n,):
            raise ValueError(
                f"Mesh1D.volumes: {n} cell(s) need {n} volume(s), got shape {volumes.shape}"
            )
        if not np.all(volumes > 0.0):
            j = int(np.argmin(volumes))
            raise ValueError(
                f"Mesh1D.volumes[{j}] = {volumes[j]!r}: a cell volume is positive"
            )
        shells = self.coord.measure(edges)
        unit, band = _measure_band(edges, self.coord.measure_coordinate.exponent, self.coord.measure_constant)
        off = np.abs(volumes - shells) / unit
        if not np.all(off <= band):
            j = int(np.argmax(off))
            raise ValueError(
                f"Mesh1D.volumes[{j}] = {volumes[j]!r} is not the {self.coord.name.lower()} "
                f"measure of the cell [{edges[j]!r}, {edges[j + 1]!r}], {shells[j]!r} "
                f"({off[j]:.3g} ulp off; at most {band})"
            )
        region_ids = np.array(
            [parse_index(r, f"Mesh1D.region_ids[{k}]", "a region label")
             for k, r in enumerate(parse_entries(self.region_ids, "Mesh1D.region_ids", "int"))],
            dtype=int,
        )
        if region_ids.shape != (n,):
            raise ValueError(
                f"Mesh1D.region_ids: {n} cell(s) need {n} region label(s), got {len(region_ids)}"
            )
        region_materials = tuple(
            parse_integer(m, f"Mesh1D.region_materials[{k}]", "a material id")
            for k, m in enumerate(parse_entries(
                self.region_materials, "Mesh1D.region_materials",
                "material ids indexed by region label (a tuple of material ids)",
            ))
        )
        cells_per_region = np.bincount(region_ids, minlength=len(region_materials))
        if len(cells_per_region) > len(region_materials):
            raise ValueError(
                f"Mesh1D.region_ids: the label {len(cells_per_region) - 1} has no material "
                f"({len(region_materials)} region(s) in region_materials)"
            )
        if not np.all(cells_per_region):
            raise ValueError(
                f"Mesh1D.region_materials: the region {int(np.argmin(cells_per_region))} labels no cell; "
                f"every region is some cells' label"
            )
        face_roles = FaceRoles.over(
            Box((float(edges[0]),), (float(edges[-1]),)), self.face_roles,
            "Mesh1D.face_roles", coord=self.coord,
        )
        region_ids.flags.writeable = False
        widths = np.diff(edges)
        centers = 0.5 * (edges[:-1] + edges[1:])
        areas = orbit_space_of(self.coord, 1).orbit_volume.at(edges)
        areas.flags.writeable = False
        for name, value in (
            ("edges", edges), ("volumes", volumes), ("region_ids", region_ids),
            ("region_materials", region_materials), ("face_roles", face_roles), ("widths", widths), ("centers", centers),
            ("areas", areas),
        ):
            object.__setattr__(self, name, value)
        mat_ids = self.per_cell(np.asarray(region_materials, dtype=int))
        mat_ids.flags.writeable = False
        object.__setattr__(self, "mat_ids", mat_ids)


    # ── Derived properties ────────────────────────────────────────────

    @property
    def N(self) -> int:
        """Number of cells."""
        return len(self.edges) - 1

    def per_cell(self, region_values: "np.typing.ArrayLike") -> np.ndarray:
        """A per-region table read out to the cells: row ``r`` of ``region_values`` for every cell labelled ``r``."""
        return np.asarray(region_values)[self.region_ids]

    def cell_integrals(self, weight: MeshFreeFunction) -> np.ndarray:
        r"""The weight integrated over each cell: ``[g, i]`` is :math:`\int_{V_i} w_g\,dV`, shape ``(G, N)``.

        The co-vector a flux integral :math:`\langle w, \phi\rangle` pairs with
        a cell-average flux, :math:`\sum_{g,i} \phi_{g,i} \int_{V_i} w_g\,dV`,
        which is exact for a piecewise-constant answer (#405 P2 step 7b.2.1).
        In frame vocabulary it is the analysis of the weight onto the mesh's
        indicator basis against the continuous measure
        :math:`dV = c\,dT(r)`, :math:`T(r) = r^p`. It is not the analysis
        against :attr:`volume_measure`, whose atoms sit at the cell centres:
        that would be the midpoint rule.

        * A :class:`~orpheus.numerics.mesh_free_function.RegionwiseConstant`
          is read through the region labels (:meth:`per_cell`; its rows are
          the regions, so its region count must be the mesh's) times the
          stored cell volumes. The stored volume is the cell's measure (it
          can sit a few ulp from :math:`c(T(r_{i+1}) - T(r_i))`, and on a thin
          cell far from the axis the two differ: `[M]` 1.9e-8 relative on a
          hollow cylinder at r = 100, qa of 7b.2.1).
        * A :class:`~orpheus.numerics.mesh_free_function.Symbolic` weight is
          integrated in :math:`r` by SymPy: one antiderivative per group
          (continuous for a ``Piecewise``, so a step inside a cell is
          integrated exactly), evaluated at the cells' edges as the binary
          rationals they are, then converted to a double and scaled by
          :math:`c` (two roundings, at most 2.7e-16 relative, `[M]`
          against mpmath). A weight that depends on the direction is refused
          (:meth:`~orpheus.numerics.mesh_free_function.Symbolic.without`).

        The scope edge of the exact integration is the weight's step
        locations, :meth:`~orpheus.numerics.mesh_free_function.Symbolic.steps`
        (its SCOPE-BOUNDARY entry, one definition with every other reader):
        a non-smooth construct (a ``Piecewise`` condition, ``Heaviside``,
        ``Abs``, ``Max``, ``Min``, ``sign``) is admitted only with an argument
        polynomial in :math:`r`, where SymPy's antiderivative is reliable
        (qa's witness: ``Piecewise((1, sin(3r) > 0), (0, True))`` over [2, 3]
        integrates to 0), and a floor-type jump is refused; any other
        failure of the integration is refused naming the weight.
        """
        match weight:
            case RegionwiseConstant():
                if weight.n_regions != len(self.region_materials):
                    raise ValueError(
                        f"Mesh1D.cell_integrals: the weight has {weight.n_regions} region(s); "
                        f"the mesh has {len(self.region_materials)}"
                    )
                return self.per_cell(weight.values).T * self.volumes
            case Symbolic():
                import sympy

                r = Symbolic.r
                measure = sympy.diff(r ** self.coord.measure_coordinate.exponent, r)
                edges = [sympy.Rational(float(e)) for e in self.edges]
                integrals = np.empty((weight.n_groups, self.N))
                scalar_weight = weight.without(Symbolic.mu, Symbolic.phi)
                scalar_weight.steps((float(self.edges[0]), float(self.edges[-1])))  # the scope edge, refused here
                for g, w in enumerate(scalar_weight.expressions):
                    try:
                        antiderivative = sympy.integrate(w * measure, r)
                        at_edges = [antiderivative.subs(r, e) for e in edges]
                        integrals[g] = [float(b - a) for a, b in zip(at_edges, at_edges[1:])]
                    except (TypeError, ValueError, NotImplementedError) as failure:
                        raise ValueError(
                            f"Mesh1D.cell_integrals: group {g}'s weight {w} cannot be integrated over the "
                            f"cells ({type(failure).__name__}: {failure})"
                        ) from None
                return self.coord.measure_constant * integrals
            case _:
                assert_never(weight)

    @property
    def total_width(self) -> float:
        """Total extent of the mesh (outer edge minus inner edge)."""
        return float(self.edges[-1] - self.edges[0])

    @property
    def boundary_points(self) -> tuple[float, ...]:
        """The positions of the boundary faces, inner first, in the order of :attr:`face_roles`."""
        return self.coord.boundary_points(float(self.edges[0]), float(self.edges[-1]))

    @property
    def outer_role(self) -> FaceRole:
        r"""The role on the outer face, :math:`r = r_R` (a slab's right face)."""
        return self.face_roles[Face(0, +1)]

    @property
    def symmetry(self) -> ColouringSymmetry:
        r"""The colouring symmetry of this mesh: the geometry's group, read from the REGIONS and the end roles.

        The cell edges and the material of each cell go to :func:`~orpheus.geometry.colouring.colouring_symmetry`,
        which merges adjacent cells of one material itself; that merge, not any reading of the regions here, is why a
        mesh and the geometry it refines give one group whatever the cell partition.
        """
        roles = tuple(self.face_roles.values())
        return colouring_symmetry(
            self.coord, (float(self.edges[0]), float(self.edges[-1])), self.edges,
            [self.region_materials[r] for r in self.region_ids], roles[0], roles[-1],
        )

    @property
    def volume_measure(self):
        r"""Cell-volume :class:`~orpheus.numerics.measure.DiscreteMeasure`.

        The natural integration measure :math:`\mu_V = \sum_i V_i \,
        \delta_{c_i}` whose atoms are the cell centres :math:`c_i =
        \tfrac12(x_{i-1/2} + x_{i+1/2})` carrying weight equal to the
        cell volume :math:`V_i`. Used at production integration
        sites where the historic ``np.sum(values * mesh.volumes)``
        idiom expresses an integral against the cell-volume measure
        — calling ``mesh.volume_measure(values)`` makes the integral
        structurally explicit and removes the manual ``np.sum`` /
        broadcasting boilerplate.

        See Also
        --------
        :meth:`orpheus.numerics.measure.DiscreteMeasure.integrate` —
        the array overload accepts the pre-evaluated value array
        directly (Issue 9.6 B4 extension).
        """
        # Local import to avoid a circular dependency at module
        # import time — :mod:`orpheus.numerics.measure` does not
        # import :mod:`orpheus.mesh.structured`, but the inverse
        # direction would force every consumer of mesh.py to bring
        # in the measure module.
        from orpheus.geometry.manifold import RealSpace
        from orpheus.numerics.measure import DiscreteMeasure
        return DiscreteMeasure(
            nodes=self.centers,
            weights=self.volumes,
            # The same ``RealSpace(1)`` ``indicator_basis`` partitions below.
            support=RealSpace(1),
        )

    def indicator_basis(self):
        r"""The mesh's cells AS a piecewise-constant :class:`~orpheus.numerics.basis.IndicatorBasis`.

        The **trial (synthesis) side** of a homogenisation / condensation
        :class:`~orpheus.numerics.frame.FrameBase` (the flux-weighted case is a
        :class:`~orpheus.numerics.frame.PetrovGalerkinFrame`) — the span of the
        cell indicators :math:`\{\mathbf{1}_R\}` is exactly the space of
        functions piecewise-constant on this mesh's cells, the coarse
        target of the flux-weighted projection (see
        :meth:`orpheus.sn.solution.Solution.homogenize`).

        Symmetric with :attr:`volume_measure`: the mesh **yields** its
        basis view, exactly as it yields its measure view. The mesh does
        **not** inherit :class:`~orpheus.numerics.basis.base.Basis` — a
        basis is the measure-*free* half of a frame, while the mesh
        carries the volume measure, so inheriting would conflate the two
        roles. The yielded :class:`IndicatorBasis` holds no mesh (only
        this mesh's edge array and the manifold they partition), and reads its
        membership table from the region partition those edges cut.
        """
        # Local import — same circular-dependency avoidance as
        # :attr:`volume_measure` (a generator in ``numerics`` is imported where a mesh yields it).
        from orpheus.numerics.basis.indicator_basis import IndicatorBasis
        from orpheus.geometry.manifold import RealSpace
        return IndicatorBasis(
            edges_per_axis=(np.asarray(self.edges, dtype=float),),
            partition_of=RealSpace(1),
        )

    def with_distinct_cell_ids(self) -> "Mesh1D":
        r"""This mesh with every cell its **own** region and material id, ``0 .. N-1`` in cell order.

        The geometry the **homogenisation** result needs: a coarse
        :class:`~orpheus.transport.mesh.material_mesh.MaterialMesh` carries one
        fresh effective :class:`~orpheus.data.macro_xs.mixture.Mixture` per cell,
        so the cell-indexed homogenised materials key 1:1 into the cells.
        Polymorphic with :meth:`Mesh2D.with_distinct_cell_ids`, so
        ``Solution.homogenize`` stays dimension-agnostic. Edges, volumes and face
        roles carry through unchanged.
        """
        return replace(self, region_ids=np.arange(self.N, dtype=int), region_materials=tuple(range(self.N)))


# ═══════════════════════════════════════════════════════════════════════
# Mesh2D
# ═══════════════════════════════════════════════════════════════════════

@dataclass(frozen=True, eq=False)
class Mesh2D(ContentIdentity):  # concept: mesh | role: weld | kind: set | welded: mesh, regions
    """Two-dimensional mesh: Cartesian (x, y) or cylindrical (r, z).

    The boundary faces follow the one topology rule of
    :func:`~orpheus.geometry.domain.face_inventory`, as :class:`Mesh1D`'s do:
    along the first axis the :meth:`CoordSystem.boundary_points` of its edges
    (both ends on (x, y) and on a hollow (r, z); only the outer surface on a
    solid (r, z), whose axis :math:`r = 0` is interior and carries no role),
    and along the second axis (y or z) both ends, named ``xmin``, ``xmax``,
    ``ymin``, ``ymax``. A role per face, rather than per side, is the seed for
    a side whose faces carry different roles.

    Parameters
    ----------
    edges_x : ndarray
        Shape ``(Nx+1,)``.
        Edge positions in the first direction (x or r).
    edges_y : ndarray
        Shape ``(Ny+1,)``.
        Edge positions in the second direction (y or z).
    mat_map : ndarray
        Shape ``(Nx, Ny)``.
        Integer material ID for each cell.
    face_roles : mapping of face name to FaceRole
        Keyword-only. One role (a deck or an ``int`` tag) per boundary face of
        the mesh's :func:`~orpheus.geometry.domain.face_inventory`, exactly: a
        missing face and an extra face are both refused, and ``None`` is not a
        role (:func:`~orpheus.geometry.deck.parse_face_role`). Stored as a
        :class:`~orpheus.mesh.face_roles.FaceRoles`, in inventory order, the
        value :class:`Mesh1D` stores too.
    coord : CoordSystem
        ``CARTESIAN`` for (x, y) or ``CYLINDRICAL`` for (r, z).

    Notes
    -----
    **A value with content identity**, as :class:`Mesh1D`
    (:class:`~orpheus.values.content.ContentIdentity`, #405 P1 step 5,
    2026-10-02): the arrays are stored as read-only copies, ``-0.0``
    canonicalised, and two meshes with equal edges, material map, roles and
    coordinate system are equal and hash alike. Until then the constructor
    aliased the caller's writeable arrays, and ``==`` raised on any pair of
    distinct meshes (the dataclass default compared ndarrays).
    """

    edges_x: np.ndarray
    edges_y: np.ndarray
    mat_map: np.ndarray
    _: KW_ONLY
    face_roles: "Mapping[Face, FaceRole]"
    coord: CoordSystem = CoordSystem.CARTESIAN

    def __post_init__(self) -> None:
        # The shared parsers, as Mesh1D: read-only copies (the mesh is a
        # value, and the caller's arrays stay theirs), ``-0.0`` canonicalised,
        # NaN, infinities, booleans and non-integral material ids refused.
        if np.ndim(self.edges_x) != 1 or np.ndim(self.edges_y) != 1:
            raise ValueError("edges_x and edges_y must be 1-D arrays")
        edges_x = parse_positions(self.edges_x, "Mesh2D.edges_x")
        edges_y = parse_positions(self.edges_y, "Mesh2D.edges_y")
        rows = parse_entries(self.mat_map, "Mesh2D.mat_map", "rows of int")
        mat_map = np.array(
            [[parse_integer(m, f"Mesh2D.mat_map[{i}][{j}]", "a material id")
              for j, m in enumerate(parse_entries(row, f"Mesh2D.mat_map[{i}]", "int"))]
             for i, row in enumerate(rows)],
            dtype=int,
        )
        if len(edges_x) < 2 or len(edges_y) < 2:
            raise ValueError("edge arrays must have at least 2 elements")
        if not np.all(np.diff(edges_x) > 0):
            raise ValueError("edges_x must be strictly monotonically increasing")
        if not np.all(np.diff(edges_y) > 0):
            raise ValueError("edges_y must be strictly monotonically increasing")

        nx = len(edges_x) - 1
        ny = len(edges_y) - 1
        if mat_map.shape != (nx, ny):
            raise ValueError(
                f"mat_map shape {mat_map.shape} must be ({nx}, {ny})"
            )
        if self.coord not in (CoordSystem.CARTESIAN, CoordSystem.CYLINDRICAL):
            raise ValueError(
                f"Mesh2D supports CARTESIAN or CYLINDRICAL, got {self.coord}"
            )

        face_roles = FaceRoles.over(
            Box((float(edges_x[0]), float(edges_y[0])), (float(edges_x[-1]), float(edges_y[-1]))), self.face_roles,
            "Mesh2D.face_roles", coord=self.coord,
        )

        mat_map.flags.writeable = False
        object.__setattr__(self, "face_roles", face_roles)
        object.__setattr__(self, "edges_x", edges_x)
        object.__setattr__(self, "edges_y", edges_y)
        object.__setattr__(self, "mat_map", mat_map)

    # ── Derived properties ────────────────────────────────────────────

    @property
    def nx(self) -> int:
        """Number of cells in x (or r) direction."""
        return len(self.edges_x) - 1

    @property
    def ny(self) -> int:
        """Number of cells in y (or z) direction."""
        return len(self.edges_y) - 1

    @property
    def dx(self) -> np.ndarray:
        """Cell widths in x (or r) direction, shape (Nx,)."""
        return np.diff(self.edges_x)

    @property
    def dy(self) -> np.ndarray:
        """Cell widths in y (or z) direction, shape (Ny,)."""
        return np.diff(self.edges_y)

    @property
    def centers_x(self) -> np.ndarray:
        """Cell centres in x (or r) direction, shape (Nx,)."""
        return 0.5 * (self.edges_x[:-1] + self.edges_x[1:])

    @property
    def centers_y(self) -> np.ndarray:
        """Cell centres in y (or z) direction, shape (Ny,)."""
        return 0.5 * (self.edges_y[:-1] + self.edges_y[1:])

    @property
    def volumes(self) -> np.ndarray:
        """Cell volumes of shape ``(Nx, Ny)``: the cell measures of the orbit space ``coord`` poses along its radial axis, times the widths along the other.

        The radial axis is the first: it is the section axis whose ambient column is the quotient's
        :attr:`~orpheus.geometry.manifold.FlatQuotient.radial_column` for both words a 2-D mesh carries (gated in ``test_mesh1d_areas.py``)."""
        measures = orbit_space_of(self.coord, 2).orbit_volume.cell_measures(self.edges_x)
        return measures[:, np.newaxis] * np.diff(self.edges_y)[np.newaxis, :]

    @property
    def volume_measure(self):
        r"""2-D cell-volume :class:`~orpheus.numerics.measure.DiscreteMeasure`.

        Atoms are the ``(x_i, y_j)`` cell-centre pairs ordered with
        ``np.meshgrid(..., indexing='ij')`` — the same layout the
        ``volumes.ravel()`` exposes — and weights are the
        flattened cell volumes. Shape ``(Nx*Ny, 2)`` for the node
        array, ``(Nx*Ny,)`` for the weights.

        See Also
        --------
        :meth:`Mesh1D.volume_measure` — the 1-D analogue.
        """
        from orpheus.geometry.manifold import RealSpace
        from orpheus.numerics.measure import DiscreteMeasure
        cx = self.centers_x
        cy = self.centers_y
        X, Y = np.meshgrid(cx, cy, indexing="ij")
        nodes = np.stack([X.ravel(), Y.ravel()], axis=-1)  # (Nx*Ny, 2)
        weights = self.volumes.ravel()                     # (Nx*Ny,)
        return DiscreteMeasure(
            nodes=nodes,
            weights=weights,
            support=RealSpace(2),
        )

    @property
    def symmetry(self) -> UncomputedSymmetries:
        """The typed pessimistic answer: no group machinery exists for a 2-D carrier yet.

        SCOPE-BOUNDARY[guard] machinery: the wallpaper-group search over a cell's isometries.
        ruling: the specification ``wave2_boundary_carve.md`` section 2.2, approved by the user 2026-10-23.
        revisit: when a 2-D geometry value exists to carry the group.
        """
        return UncomputedSymmetries("Mesh2D")

    @property
    def mat_ids(self) -> np.ndarray:
        """Flat material-ID array, shape (Nx*Ny,).

        Compatible with :func:`~orpheus.data.cell_xs.assemble_cell_xs`.
        """
        return self.mat_map.ravel()

    def indicator_basis(self):
        r"""The mesh's cells AS a 2-D :class:`~orpheus.numerics.basis.IndicatorBasis`.

        The 2-D analogue of :meth:`Mesh1D.indicator_basis` — the **trial (synthesis)
        side** of a homogenisation :class:`~orpheus.numerics.frame.FrameBase`. The
        indicator basis holds both axes' edges (``edges_per_axis = (edges_x,
        edges_y)``), so its membership table is built per axis and flattened in the
        ``"ij"`` / C order that matches this mesh's :attr:`volume_measure` nodes (and
        ``mat_map.ravel()``) — the same flat-cell ordering in any dimension.
        """
        from orpheus.numerics.basis.indicator_basis import IndicatorBasis
        from orpheus.geometry.manifold import RealSpace
        return IndicatorBasis(
            edges_per_axis=(
                np.asarray(self.edges_x, dtype=float),
                np.asarray(self.edges_y, dtype=float),
            ),
            partition_of=RealSpace(2),
        )

    def with_distinct_cell_ids(self) -> "Mesh2D":
        r"""A geometry-identical copy whose every cell is its **own** material id.

        Returns this mesh with ``mat_map = arange(Nx*Ny).reshape(Nx, Ny)`` — one
        distinct id per cell in ``"ij"`` / C order, matching the
        :meth:`indicator_basis` cell ordering — so the cell-indexed homogenised
        materials key 1:1 into the cells. Polymorphic with
        :meth:`Mesh1D.with_distinct_cell_ids`, so ``Solution.homogenize`` stays
        dimension-agnostic. The geometry (edges, coord, face roles) carries through.
        """
        mat_map = np.arange(self.nx * self.ny, dtype=int).reshape(self.nx, self.ny)
        return replace(self, mat_map=mat_map)

    def cell_integrals(self, weight: MeshFreeFunction) -> np.ndarray:
        """The 2-D twin of :meth:`Mesh1D.cell_integrals`; not built.

        ELEGANCE-DEBT[guard] #824: retires when ``Mesh2D`` carries region
        labels and ``Symbolic`` owns the second axis's coordinate (z, or x
        and y), so a weight can be read through the labels or integrated over
        a 2-D cell. The one refusal stands here, where the missing code goes,
        so no reader branches on the mesh's type.
        """
        raise NotImplementedError(
            "Mesh2D.cell_integrals: a 2-D cell integral needs the mesh's region labels and the second "
            "coordinate of a symbolic weight (region labels: #569; the coordinate: #824)"
        )


# ═══════════════════════════════════════════════════════════════════════
# StructuredMesh
# ═══════════════════════════════════════════════════════════════════════

@dataclass(frozen=True, eq=False)
class StructuredMesh(ContentIdentity):  # concept: mesh | role: head | kind: set
    r"""A domain with a second partition, the cells, and the cell measures: the one mesh of every dimension.

    Parameters
    ----------
    domain : Domain
        The box in an orbit space with its regions, their materials and the role of each face.
    cells : RegionPartition
        A product of bounded axis factors, one per axis of the domain's box, cutting the same box (a radial factor is refused: a
        cell is a box). The cells need not refine the domain's regions: a cell's material is the domain's at the cell's centre, and
        :attr:`is_exact` says whether no cell straddles a region cut (a mesh of the mesher always does not).
    measures : tuple of ndarray
        One array per axis, the measures of that axis's cells. They are the rule's output and not derivable from the cuts alone:
        an equal-volume cell is stored as its share :math:`m/n` and sits a few ulp from :math:`c\,(T(r_{j+1}) - T(r_j))` (ERR-020),
        so a stored measure is checked against the integrated one within :func:`_measure_band`, never recomputed.
        :meth:`over` derives them for a mesh nobody refined by a rule.

    Notes
    -----
    The cell volumes (the outer product of the measures, left to right), the material and the region of each cell are derived once, at
    construction, from these three fields; the edges, widths and centres of an axis are read through :meth:`edges_along`,
    :meth:`widths_along` and :meth:`centres_along` (a per-axis read is a method of the axis, so a read written for the one-dimensional
    mesh's ``edges`` raises ``AttributeError`` and does not mean an array), and the measure of an axis as a discrete measure through
    :meth:`axis_measure`. The areas of the faces of a body of one axis (:attr:`areas`) are derived on each read.
    """

    domain: Domain
    cells: RegionPartition
    measures: tuple[np.ndarray, ...]

    _edges: tuple[np.ndarray, ...] = field(init=False, repr=False, compare=False)
    _widths: tuple[np.ndarray, ...] = field(init=False, repr=False, compare=False)
    _centres: tuple[np.ndarray, ...] = field(init=False, repr=False, compare=False)
    volumes: np.ndarray = field(init=False, repr=False, compare=False)
    cell_materials: np.ndarray = field(init=False, repr=False, compare=False)
    region_ids: np.ndarray = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        if not isinstance(self.domain, Domain):
            raise TypeError(f"StructuredMesh.domain is a Domain, got {type(self.domain).__name__}")
        if not isinstance(self.cells, RegionPartition):
            raise TypeError(f"StructuredMesh.cells is a RegionPartition, got {type(self.cells).__name__}")
        box = self.domain.box
        d = box.dimension
        if self.cells.box != box:
            raise ValueError(f"StructuredMesh: the cells cover the box {self.cells.box.lower!r} to {self.cells.box.upper!r}, the domain's box is {box.lower!r} to {box.upper!r}")
        factors = self.cells.factors
        if len(factors) != d or any(not f.level.is_axis or f.level.axes != (a,) for a, f in enumerate(factors)):
            raise ValueError(
                f"StructuredMesh.cells is one axis factor per axis, in order (a cell is a box: a radial factor is a region and not a cell); "
                f"got the levels {[f.level.axes for f in factors]!r} over {d} axis(es)"
            )
        if any(not (isinstance(f.lower, Bounded) and isinstance(f.upper, Bounded)) for f in factors):
            raise ValueError("StructuredMesh.cells: an axis factor of the cells is bounded at both ends")
        edges = tuple(np.array(f.breakpoints, dtype=float) for f in factors)
        measures = tuple(parse_positions(m, f"StructuredMesh.measures[{a}]") for a, m in enumerate(_once_per_axis(self.measures, d)))
        for a, (e, m) in enumerate(zip(edges, measures)):
            if m.shape != (len(e) - 1,):
                raise ValueError(f"StructuredMesh.measures[{a}]: {len(e) - 1} cell(s) need as many measures, got shape {m.shape}")
            if not np.all(m > 0.0):
                j = int(np.argmin(m))
                raise ValueError(f"StructuredMesh.measures[{a}][{j}] = {m[j]!r}: a cell measure is positive")
            volume = self.domain.quotient.axis_volume(a)
            integrated = volume.cell_measures(e)
            unit, band = _measure_band(e, volume.exponent, volume.constant)
            off = np.abs(m - integrated) / unit
            if not np.all(off <= band):
                j = int(np.argmax(off))
                raise ValueError(
                    f"StructuredMesh.measures[{a}][{j}] = {m[j]!r} is not the measure of the cell [{e[j]!r}, {e[j + 1]!r}], "
                    f"{integrated[j]!r} ({off[j]:.3g} ulp off; at most {band})"
                )
        widths = tuple(np.diff(e) for e in edges)
        centres = tuple(0.5 * (e[:-1] + e[1:]) for e in edges)
        volumes = reduce(np.multiply.outer, measures) if d > 1 else measures[0]
        points = np.stack(np.meshgrid(*centres, indexing="ij"), axis=-1)
        region_ids = np.asarray(self.domain.region_at(points))  # the one admission: a centre outside the domain's support (in a hole, or beyond a bounded end) is refused there
        cell_materials = np.asarray(self.domain.materials, dtype=int)[region_ids]
        for array in (*edges, *measures, *widths, *centres, volumes, cell_materials, region_ids):
            array.flags.writeable = False
        for name, value in (("_edges", edges), ("measures", measures), ("_widths", widths), ("_centres", centres),
                            ("volumes", volumes), ("cell_materials", cell_materials), ("region_ids", region_ids)):
            object.__setattr__(self, name, value)

    @classmethod
    def over(cls, domain: Domain, cells: RegionPartition) -> "StructuredMesh":
        """The mesh of ``cells`` over ``domain`` whose measures are the integrated ones, for cells no interval rule placed."""
        if not isinstance(domain, Domain):
            raise TypeError(f"StructuredMesh.domain is a Domain, got {type(domain).__name__}")
        if not isinstance(cells, RegionPartition):
            raise TypeError(f"StructuredMesh.cells is a RegionPartition, got {type(cells).__name__}")
        factors = cells.factors
        sound = len(factors) == domain.box.dimension and all(isinstance(f.lower, Bounded) and isinstance(f.upper, Bounded) for f in factors)
        measures = (
            tuple(domain.quotient.axis_volume(a).cell_measures(np.array(f.breakpoints, dtype=float)) for a, f in enumerate(factors)) if sound else ()
        )
        return cls(domain, cells, measures)

    @classmethod
    def carrying(cls, quotient: "FlatQuotient", cells: RegionPartition, cell_materials: "Iterable[int]", roles: Mapping[Face, FaceRole]) -> "StructuredMesh":
        """The mesh of ``cells`` over the coarsest domain carrying the cell table ``cell_materials`` (:meth:`Domain.carrying`), with ``roles`` on its faces: the one composition of the cell-table door with :meth:`over`."""
        return cls.over(Domain.carrying(quotient, cells, cell_materials, roles), cells)

    @property
    def ndim(self) -> int:
        """The number of axes."""
        return self.domain.box.dimension

    @property
    def shape(self) -> tuple[int, ...]:
        """The number of cells along each axis."""
        return tuple(len(m) for m in self.measures)

    def _axis(self, axis: object, what: str) -> int:
        """``axis`` as an index of the axes of this mesh: an integer of ``0 .. ndim - 1``; a negative index does not read from the end."""
        if isinstance(axis, bool) or not isinstance(axis, (int, np.integer)):
            raise TypeError(f"StructuredMesh.{what}: the axis is an integer, got {type(axis).__name__} {axis!r}")
        if not 0 <= axis < self.ndim:
            raise ValueError(f"StructuredMesh.{what}: the axis is one of 0 .. {self.ndim - 1}, got {axis}")
        return int(axis)

    def edges_along(self, axis: int) -> np.ndarray:
        """The cell edges along ``axis``, strictly increasing, the two ends of the box included (read-only)."""
        return self._edges[self._axis(axis, "edges_along")]

    def widths_along(self, axis: int) -> np.ndarray:
        """The cell widths along ``axis``, differences of its edges (read-only). The measure of a cell is :meth:`axis_measure`, which is the width only on an axis whose orbit volume is a width."""
        return self._widths[self._axis(axis, "widths_along")]

    def centres_along(self, axis: int) -> np.ndarray:
        """The cell centres along ``axis``, midpoints of its edges (read-only)."""
        return self._centres[self._axis(axis, "centres_along")]

    def face_shape(self, face: Face) -> tuple[int, ...]:
        """The cell counts of the boundary face ``face``: those of the axes other than ``face.axis``, in axis order; ``()`` on a mesh of one axis."""
        normal = self._axis(face.axis, "face_shape")
        return tuple(n for a, n in enumerate(self.shape) if a != normal)

    def axis_measure(self, axis: int) -> "DiscreteMeasure":
        r"""The discrete measure of one axis: atoms at its cell centres, weights the stored cell measures of that axis, on :math:`\mathbb{R}`.

        A derived read: the stored content is the array of weights (:attr:`measures`); the centres are determined by the cells, so storing the measure would hold them twice.
        """
        from orpheus.geometry.manifold import RealSpace
        from orpheus.numerics.measure import DiscreteMeasure

        a = self._axis(axis, "axis_measure")
        return DiscreteMeasure(nodes=self._centres[a], weights=self.measures[a], support=RealSpace(1))

    @functools.cached_property
    def is_exact(self) -> bool:
        r"""Whether every cell lies in one region of the domain, so that a regionwise quantity integrates over a cell as its region's value times the cell's measure.

        Decided by the bounds of the domain's levels, never by sampling. A cut of an axis level is an edge of that axis or it is inside a cell (the comparison is bitwise: an edge
        one ulp from the cut is not the cut). A radial level (a distance from a point) is read at every one of its bounds: a cut is straddled by a cell box that reaches strictly
        nearer and strictly farther; a bounded lower end (the edge of a hole) is crossed by a box that reaches strictly nearer than it; a bounded upper end (the edge of the
        support) by a box that reaches strictly beyond it. Each is decided exactly where the float comparison is within rounding of a tie
        (:meth:`Box.reaches_below <orpheus.geometry.region_partition.Box.reaches_below>`). A mesh of the mesher is exact; the cells of a pin cell over concentric rings are not,
        and neither are cells that overlap a hole of the domain or run beyond its support (the cell measures are those of the cells in every case, never of their intersection with
        the regions).
        """
        for factor in self.domain.regions.factors:
            level = factor.level
            if level.is_axis:
                if not np.all(np.isin(np.asarray(factor.cuts, dtype=float), self._edges[level.axes[0]])):
                    return False
            elif self._crosses_a_distance(level, factor):
                return False
        return True

    def _crosses_a_distance(self, level: "Level", factor: "LevelCuts") -> bool:
        """Whether some cell box crosses a bound (a cut, a bounded lower end above 0, a bounded upper end) of the radial ``factor`` about the centre of ``level``."""
        axes, centre = level.axes, level.centre
        assert centre is not None  # type narrowing: a radial level has its centre
        low = np.zeros(self.shape)
        high = np.zeros(self.shape)
        for k, a in enumerate(axes):
            shape = [1] * self.ndim
            shape[a] = -1
            lo, hi, c = self._edges[a][:-1].reshape(shape), self._edges[a][1:].reshape(shape), centre[k]
            low = low + (np.clip(c, lo, hi) - c) ** 2
            high = high + np.maximum(np.abs(lo - c), np.abs(hi - c)) ** 2

        def box_at(index: tuple) -> Box:
            return Box(tuple(float(self._edges[a][i]) for a, i in enumerate(index)), tuple(float(self._edges[a][i + 1]) for a, i in enumerate(index)))

        def crossed(bound: float, nearer: bool, farther: bool) -> bool:
            """Some cell reaches strictly nearer than ``bound`` (if ``nearer``) and strictly farther (if ``farther``), the exact comparison where the float one is within rounding."""
            squared = float(bound) ** 2
            margin = 1e-12 * squared
            below = (low < squared - margin) if nearer else True
            beyond = (high > squared + margin) if farther else True
            if np.any(below & beyond):
                return True
            ambiguous = (np.abs(low - squared) <= margin) | (np.abs(high - squared) <= margin)
            for index in zip(*np.nonzero(ambiguous)):
                box = box_at(index)
                if (not nearer or box.reaches_below(axes, centre, float(bound))) and (not farther or box.reaches_beyond(axes, centre, float(bound))):
                    return True
            return False

        if any(crossed(cut, True, True) for cut in factor.cuts):
            return True
        if isinstance(factor.lower, Bounded) and factor.lower.value > 0.0 and crossed(factor.lower.value, True, False):
            return True
        return isinstance(factor.upper, Bounded) and crossed(factor.upper.value, False, True)

    @functools.cached_property
    def areas(self) -> np.ndarray:
        """The area of the level set at each edge of a body of one axis (:meth:`OrbitVolume.at`), derived on the first read and read-only (one array, as :attr:`is_exact` is one value); not defined above one axis.

        SCOPE-BOUNDARY[guard] the face measures of a mesh of more than one axis are not built: a refusal stands where they would be read.
        machinery: one array of face measures per axis and side (the density of the axis at its edges times the cell measures of the other axes)
        ruling: the orchestrator, 2026-12-19, on the review of the structured mesh (the refusal stays an unconditional raise: under ``-O`` the area of axis 0 alone would be a wrong array)
        revisit: when a reader asks the area of a face of a mesh of two or three axes
        """
        if self.ndim != 1:
            raise ValueError(f"StructuredMesh.areas: the area of a face is read on a body of one axis, this mesh has {self.ndim}")
        areas = np.array(self.domain.quotient.axis_volume(0).at(self._edges[0]))
        areas.setflags(write=False)
        return areas

    def per_cell(self, region_values: "np.typing.ArrayLike") -> np.ndarray:
        """A per-region table read out to the cells."""
        return np.asarray(region_values)[self.region_ids]

    def with_distinct_cell_ids(self) -> "StructuredMesh":
        """This mesh with every cell its own region and material id, ``0 .. N-1`` in C order."""
        d = self.domain
        distinct = Domain(d.quotient, self.cells, tuple(range(int(np.prod(self.shape)))), d.roles)
        return StructuredMesh(distinct, self.cells, self.measures)

    @property
    def volume_measure(self) -> "DiscreteMeasure":
        r"""The cell-volume :class:`~orpheus.numerics.measure.DiscreteMeasure` :math:`\mu_V = \sum_i V_i\,\delta_{c_i}`.

        The atoms are the cell centres :math:`c_i`, in C order (``np.meshgrid(..., indexing="ij")`` flattened, the order of ``volumes.ravel()``), each
        carrying the stored cell volume :math:`V_i` as its weight; the support is :math:`\mathbb{R}^d`. On one axis the nodes are the array of the
        centres, shape ``(N,)``; on more they are the ``(N, d)`` stack of the centre tuples. The weights are the outer product of the weights of
        :meth:`axis_measure`, bit for bit. Integrating a cell-centred field against it is the sum :math:`\sum_i V_i f_i`, the midpoint rule over the cells
        and not the integral of :meth:`cell_integrals`.
        """
        from orpheus.geometry.manifold import RealSpace
        from orpheus.numerics.measure import DiscreteMeasure

        if self.ndim == 1:
            nodes = self._centres[0]
        else:
            nodes = np.stack([c.ravel() for c in np.meshgrid(*self._centres, indexing="ij")], axis=-1)
        return DiscreteMeasure(nodes=nodes, weights=self.volumes.ravel(), support=RealSpace(self.ndim))

    def indicator_basis(self) -> "IndicatorBasis":
        r"""The mesh's cells as a piecewise-constant :class:`~orpheus.numerics.basis.IndicatorBasis` on :math:`\mathbb{R}^d`.

        The trial side of a homogenisation frame: the span of the cell indicators :math:`\{\mathbf{1}_R\}` is the space of functions piecewise constant
        on the cells. The basis holds the cells' edge arrays, one per axis, and reads its membership table from the partition they cut (a point on an
        interior edge joins the lower cell; cells in C order, the order of :attr:`volume_measure`). It holds no mesh: a mesh yields the basis and does
        not inherit it, because a basis is the measure-free half of a frame and the mesh carries the measure.
        """
        from orpheus.geometry.manifold import RealSpace
        from orpheus.numerics.basis.indicator_basis import IndicatorBasis

        return IndicatorBasis(edges_per_axis=tuple(np.asarray(e, dtype=float) for e in self._edges), partition_of=RealSpace(self.ndim))

    def cell_integrals(self, weight: MeshFreeFunction) -> np.ndarray:
        r"""The weight integrated over each cell: ``[g, ...]`` is :math:`\int_{V_i} w_g\,dV`, shape ``(G, *shape)``.

        The co-vector a flux integral :math:`\langle w, \phi\rangle` pairs with a cell-average flux, :math:`\sum_{g,i} \phi_{g,i} \int_{V_i} w_g\,dV`,
        which is exact for a piecewise-constant answer. It is the analysis of the weight onto the cells' indicator basis against the continuous
        measure :math:`dV = c\,dT(r)`, :math:`T(r) = r^p`, of the domain's orbit volume, and not against :attr:`volume_measure`, whose atoms sit at the
        cell centres (that is the midpoint rule).

        * A :class:`~orpheus.numerics.mesh_free_function.RegionwiseConstant` is read through the domain's regions (:meth:`per_cell`; its rows are the
          regions, so its region count must be the domain's) times the stored cell volumes, on any number of axes. The stored volume is the cell's
          measure (it can sit a few ulp from :math:`c(T(r_{i+1}) - T(r_i))`). It is the integral only when no cell straddles a region cut
          (:attr:`is_exact`); a mesh whose cells do not refine the regions is refused, because the value a staircase gives (the region of the cell's
          centre times its whole measure) is not the integral (`[M]` 6.45 percent off on a slab cut at 0.9 against a region cut at 1, 2.55 percent on a sphere).
        * A :class:`~orpheus.numerics.mesh_free_function.Symbolic` weight is integrated in :math:`r` by SymPy on a body of one axis: one antiderivative
          per group (continuous for a ``Piecewise``, so a step inside a cell is integrated exactly), evaluated at the cells' edges as the binary
          rationals they are, then converted to a double and scaled by :math:`c` (two roundings, at most 2.7e-16 relative). A weight that depends on
          the direction is refused (:meth:`~orpheus.numerics.mesh_free_function.Symbolic.without`).

        The scope edge of the exact integration is the weight's step locations,
        :meth:`~orpheus.numerics.mesh_free_function.Symbolic.steps` (one definition with every other reader): a non-smooth construct (a ``Piecewise``
        condition, ``Heaviside``, ``Abs``, ``Max``, ``Min``, ``sign``) is admitted only with an argument polynomial in :math:`r`, and a floor-type jump is
        refused; any other failure of the integration is refused naming the weight.

        SCOPE-BOUNDARY[guard] the integral of a regionwise function over a cell cut by a region boundary: the arm refuses it.
        machinery: the measure of a cell's part in each region (the cell box cut by the region partition, for cuts that are axis levels and radial levels)
        ruling: the orchestrator, 2026-12-19, on the review of the structured mesh (an unconditional refusal: under ``-O`` the staircase would be returned as the integral)
        revisit: when a reader integrates a regionwise weight over cells that do not refine the regions

        ELEGANCE-DEBT[guard] #824: retires when ``Symbolic`` owns the second axis's coordinate (z, or x and y), so a weight can be integrated over a 2-D
        cell. The one refusal stands here, where the missing code goes, so no reader branches on the mesh's type.
        """
        match weight:
            case RegionwiseConstant():
                if weight.n_regions != len(self.domain.materials):
                    raise ValueError(
                        f"StructuredMesh.cell_integrals: the weight has {weight.n_regions} region(s); "
                        f"the domain has {len(self.domain.materials)}"
                    )
                if not self.is_exact:
                    raise NotImplementedError(
                        "StructuredMesh.cell_integrals: a regionwise weight over a cell cut by a region boundary has no integral here "
                        "(the cells do not refine the regions; is_exact says so)"
                    )
                return np.moveaxis(self.per_cell(weight.values), -1, 0) * self.volumes
            case Symbolic():
                if self.ndim != 1:
                    raise NotImplementedError(
                        f"StructuredMesh.cell_integrals: a symbolic weight over a {self.ndim}-D cell needs the second "
                        "coordinate of the weight (#824)"
                    )
                import sympy

                volume = self.domain.quotient.axis_volume(0)
                r = Symbolic.r
                measure = sympy.diff(r ** volume.exponent, r)
                edges = [sympy.Rational(float(e)) for e in self._edges[0]]
                integrals = np.empty((weight.n_groups, self.shape[0]))
                scalar_weight = weight.without(Symbolic.mu, Symbolic.phi)
                scalar_weight.steps((float(self._edges[0][0]), float(self._edges[0][-1])))  # the scope edge, refused here
                for g, w in enumerate(scalar_weight.expressions):
                    try:
                        antiderivative = sympy.integrate(w * measure, r)
                        at_edges = [antiderivative.subs(r, e) for e in edges]
                        integrals[g] = [float(b - a) for a, b in zip(at_edges, at_edges[1:])]
                    except (TypeError, ValueError, NotImplementedError) as failure:
                        raise ValueError(
                            f"StructuredMesh.cell_integrals: group {g}'s weight {w} cannot be integrated over the "
                            f"cells ({type(failure).__name__}: {failure})"
                        ) from None
                return volume.constant * integrals
            case _:
                assert_never(weight)


def one_axis_symmetry(mesh: StructuredMesh) -> ColouringSymmetry:
    r"""The colouring symmetry of a mesh of one axis: the group of its regions and end roles, read from the cell edges.

    The cell edges and the cell materials go raw to :func:`~orpheus.geometry.colouring.colouring_symmetry`, which merges adjacent cells of one material itself; that merge is
    why a mesh and the geometry it refines give one group whatever the cell partition. Read by ``MaterialMesh`` and by the base of the method meshes. Whether the symmetry is a
    fact of the domain or of the mesh is decided at #843, and until then this is a module function.
    """
    edges, roles = mesh.edges_along(0), tuple(mesh.domain.roles.values())
    return colouring_symmetry(
        coordinate_word(mesh.domain), (float(edges[0]), float(edges[-1])), edges.tolist(), [int(i) for i in mesh.cell_materials], roles[0], roles[-1],
    )


def _once_per_axis(measures: object, d: int) -> tuple:
    if not isinstance(measures, tuple) or len(measures) != d:
        raise ValueError(f"StructuredMesh.measures is a tuple of one array per axis ({d}), got {type(measures).__name__}")
    return measures
