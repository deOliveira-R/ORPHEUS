r"""The test builders of meshes (R35, W6 unit U9b): what a test means by a mesh, built through the production doors.

A builder is named by what a test MEANS (a homogeneous slab of ``n`` cells, a two-region cylinder, a box with a cell table, a pin cell) and takes physical
arguments only: extents, cell counts, materials, face roles. It encodes no expected value and re-implements no production computation: the domain is the
product of ``Domain``'s factories, the cells of a 1-D body are ``Mesher.partition``'s, the cells of a box are placed by the production cell-table door
:meth:`~orpheus.geometry.domain.Domain.carrying` and ``StructuredMesh.over``. The aim is that U10 and the later units edit THIS file, not the tests.

What every builder returns, today and after
===========================================

Every builder returns a :class:`~orpheus.mesh.structured.StructuredMesh` (ruling R71), so a migrated test reads ``mesh.domain``, ``mesh.cell_materials``,
``mesh.edges_along(0)`` and never an old member. Two spellings produce it, and which one is in use TODAY (at the tip of step 2a):

- the 2-D and 3-D boxes (:func:`box`, :func:`box_3d`, :func:`box_with_cell_table`) and the 1-D bodies' cells over a domain the door builds go through the
  production doors that already return a ``StructuredMesh`` (``Domain.carrying`` and ``StructuredMesh.over``);
- the 1-D bodies (:func:`homogeneous_slab` to :func:`mesh_of`, :func:`pin_cell_concentric`, :func:`pin_cell_slab`) take the production ``Mesher``'s result, which
  TODAY is a :class:`~orpheus.mesh.structured.Mesh1D`, through the interim door ``structured_of`` (in the ONE private function :func:`_structured_mesh`), and
  :func:`pin_cell_2d` takes the :class:`~orpheus.mesh.structured.Mesh2D` of ``pwr_pin_2d`` through the same function.

At step 3 the Mesher returns the new class, :func:`_structured_mesh` becomes the identity and is deleted, and no test is edited (the sentence of the gate
``tests/gates/tools/test_mesh_builders.py`` that names the debt changes with it).

ELEGANCE-DEBT[door-builders] #646: the ``structured_of`` call of :func:`_structured_mesh` retires at step 3 of the flip of the consumers (U9b), when ``Mesher.mesh`` and ``pwr_pin_2d`` return a ``StructuredMesh``.

Rules every builder holds
=========================

(a) no expected value and no production computation; (b) it returns the mesh and nothing else (a test that needs the domain reads ``mesh.domain``);
(c) an argument is what the test means, so a re-spelling of a production door is one edit here; (d) no ``isinstance`` and no mode flag that swaps a door:
the rule that places the cells is an argument (``rule``, a function of the cell count, ``CellsByCount.uniform_width`` by default), a pair of constructors is
two builders; (e) the module source holds no numeric literal except the defaults of its signatures (``tests/gates/tools/test_mesh_builders.py`` reads that row);
(f) a function that receives raw input parses it before it branches, and refuses a malformed one by name. The default extents of a test are the test's own:
nothing here is dyadic by accident, because no extent is defaulted.

The faces are named by the production inventory (``Face.all()`` and ``face_inventory``), the roles by ``Face``; a role is a tag (an ``int``) or a deck.
"""
from __future__ import annotations

import types
from collections.abc import Callable, Iterable, Mapping, Sequence
from typing import Any

import numpy as np

from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.deck import FaceRole
from orpheus.geometry.domain import Domain, face_inventory, orbit_space_of
from orpheus.geometry.face import Face
from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition
from orpheus.mesh.factories import pwr_pin_2d
from orpheus.mesh.legacy_adapter import structured_of
from orpheus.mesh.mesher import Mesher
from orpheus.mesh.partition import CellsByCount, IntervalRule
from orpheus.mesh.structured import StructuredMesh
from orpheus.transport.mesh.material_mesh import MaterialMesh
from orpheus.values.scalars import parse_positive_real, parse_real

__all__ = [
    "box",
    "box_3d",
    "box_with_cell_table",
    "homogeneous_cylinder",
    "homogeneous_slab",
    "homogeneous_sphere",
    "layered_body",
    "layered_slab",
    "material_mesh",
    "mesh_of",
    "pin_cell_2d",
    "pin_cell_concentric",
    "pin_cell_slab",
]

#: The rule that places the cells of an interval from its count: a function of the count, the argument ``rule`` of the 1-D builders.
Rule = Callable[[int], IntervalRule]

_NO_ROLES: Mapping[Face, FaceRole] = types.MappingProxyType({})


# -- the one function that holds the interim door ----------------------------------------------------------------------------------

def _structured_mesh(mesh: object) -> StructuredMesh:
    """The structured mesh of what a production door returned: ``structured_of`` while a door returns an old class (today), the identity after step 3.

    ELEGANCE-DEBT[door-builders] #646: retires at step 3 of the flip of the consumers (U9b), when the Mesher and ``pwr_pin_2d`` return a ``StructuredMesh``.
    """
    return structured_of(mesh)


def _mesh_over(domain: Domain, rules: "IntervalRule | tuple[IntervalRule, ...]") -> StructuredMesh:
    """The mesh the production Mesher places on ``domain`` by ``rules``, as a structured mesh."""
    return _structured_mesh(Mesher(domain).partition(rules).mesh)


# -- parsing at the edge ------------------------------------------------------------------------------------------------------------

def _per_layer(cells: object, what: str) -> tuple[int, ...]:
    """The cell count of each layer, a sequence of counts (a bare number is refused by name: one count per layer is given)."""
    if isinstance(cells, (str, bytes)) or not isinstance(cells, Iterable):
        raise TypeError(f"{what}: cells is one cell count per layer (a sequence), got {type(cells).__name__} {cells!r}")
    return tuple(cells)


def _sequence(values: object, what: str) -> tuple[Any, ...]:
    """``values`` as a tuple, refusing a string, a mapping and a non-iterable by name."""
    if isinstance(values, (str, bytes, Mapping)) or not isinstance(values, Iterable):
        raise TypeError(f"{what} is a sequence, got {type(values).__name__} {values!r}")
    return tuple(values)


def _pair(roles: object, what: str) -> tuple[FaceRole, FaceRole]:
    """The two end roles of a body with two faces, ``(low, high)``."""
    given = _sequence(roles, what)
    if len(given) != len(_ends()):
        raise ValueError(f"{what} is a pair (the role at the low end, the role at the high end), got {len(given)} entries")
    low, high = given
    return low, high


def _ends() -> tuple[Face, Face]:
    """The two faces of an axis: the lower end, then the upper end (the first two of ``Face.all()``)."""
    low, high, *_ = Face.all()
    return low, high


# -- 1-D bodies (the production Mesher) ------------------------------------------------------------------------------------------

def homogeneous_slab(
    width: float, cells: int, *, roles: tuple[FaceRole, FaceRole] = (0, 0), material: int = 0, lo: float = 0.0, rule: Rule = CellsByCount.uniform_width,
) -> StructuredMesh:
    r"""The mesh of a slab of one material from ``lo`` to ``lo + width``, ``cells`` cells by ``rule``, ``roles`` = (the low face's role, the high face's).

    Calls ``Domain.slab`` and ``Mesher.partition``.
    """
    extent = parse_positive_real(width, "homogeneous_slab", "width")
    start = parse_real(lo, "homogeneous_slab: lo")
    left, right = _pair(roles, "homogeneous_slab: roles")
    domain = Domain.slab((start, start + extent), (material,), left=left, right=right)
    return _mesh_over(domain, rule(cells))


def _homogeneous_body(
    make: Callable[..., Domain], name: str, radius: float, cells: int, outer: FaceRole, inner: FaceRole | None, inner_radius: float, material: int, rule: Rule,
) -> StructuredMesh:
    """The shared body of the sphere and the cylinder: one material between ``inner_radius`` and ``radius``; ``inner`` is the role of the inner face of a hollow body."""
    outside = parse_positive_real(radius, name, "radius")
    start = parse_real(inner_radius, f"{name}: inner_radius")
    domain = make((start, outside), (material,), outer=outer, inner=inner)
    return _mesh_over(domain, rule(cells))


def homogeneous_sphere(
    radius: float, cells: int, *, outer: FaceRole = 0, inner: FaceRole | None = None, inner_radius: float = 0.0, material: int = 0,
    rule: Rule = CellsByCount.uniform_width,
) -> StructuredMesh:
    r"""The mesh of a sphere of one material (hollow when ``inner`` is a role: its inner face, at ``inner_radius``), ``outer`` the role of the outer surface.

    Calls ``Domain.sphere`` and ``Mesher.partition``.
    """
    return _homogeneous_body(Domain.sphere, "homogeneous_sphere", radius, cells, outer, inner, inner_radius, material, rule)


def homogeneous_cylinder(
    radius: float, cells: int, *, outer: FaceRole = 0, inner: FaceRole | None = None, inner_radius: float = 0.0, material: int = 0,
    rule: Rule = CellsByCount.uniform_width,
) -> StructuredMesh:
    r"""The mesh of a cylinder of one material (hollow when ``inner`` is a role: its inner face, at ``inner_radius``), ``outer`` the role of the outer surface.

    Calls ``Domain.cylinder`` and ``Mesher.partition``.
    """
    return _homogeneous_body(Domain.cylinder, "homogeneous_cylinder", radius, cells, outer, inner, inner_radius, material, rule)


def layered_slab(
    thicknesses: Sequence[float], materials: Sequence[int], cells: Sequence[int], *, roles: tuple[FaceRole, FaceRole] = (0, 0), lo: float = 0.0,
    rule: Rule = CellsByCount.uniform_width,
) -> StructuredMesh:
    r"""The mesh of a slab of layers from ``lo``: layer ``k`` has thickness ``thicknesses[k]``, material ``materials[k]`` and ``cells[k]`` cells by ``rule``.

    Calls ``Domain.from_thicknesses`` and ``Mesher.partition`` with one rule per layer.
    """
    layers = _sequence(thicknesses, "layered_slab: thicknesses")
    counts = _per_layer(cells, "layered_slab")
    left, right = _pair(roles, "layered_slab: roles")
    low, high = _ends()
    domain = Domain.from_thicknesses(
        coord=CoordSystem.CARTESIAN, thicknesses=layers, mat_ids=_sequence(materials, "layered_slab: materials"), roles={low: left, high: right}, r_0=lo,
    )
    return _mesh_over(domain, tuple(rule(n) for n in counts))


def layered_body(
    coord: CoordSystem, radii: Sequence[float], materials: Sequence[int], cells: Sequence[int], *, outer: FaceRole = 0, inner: FaceRole | None = None,
    inner_radius: float = 0.0, rule: Rule = CellsByCount.uniform_width,
) -> StructuredMesh:
    r"""The mesh of a layered sphere or cylinder (``coord`` the word): layer ``k`` ends at ``radii[k]``, from ``inner_radius``; ``outer`` is the role of the outer surface, ``inner`` the role of the inner face of a hollow body.

    Calls the production factory of the word (``Domain.sphere`` or ``Domain.cylinder``) and ``Mesher.partition`` with one rule per layer.
    """
    factory = {CoordSystem.SPHERICAL: Domain.sphere, CoordSystem.CYLINDRICAL: Domain.cylinder}.get(coord)
    if factory is None:
        raise ValueError(f"layered_body: coord is CoordSystem.SPHERICAL or CoordSystem.CYLINDRICAL (a slab is layered_slab), got {coord!r}")
    breakpoints = (parse_real(inner_radius, "layered_body: inner_radius"), *_sequence(radii, "layered_body: radii"))
    counts = _per_layer(cells, "layered_body")
    domain = factory(breakpoints, _sequence(materials, "layered_body: materials"), outer=outer, inner=inner)
    return _mesh_over(domain, tuple(rule(n) for n in counts))


def pin_cell_concentric(cells: int, *, rule: Rule = CellsByCount.uniform_width, **physical: float) -> StructuredMesh:
    r"""The mesh of the Wigner-Seitz cylinder of a square pin cell, ``cells`` cells in each of its three regions; ``physical`` is ``r_fuel``, ``r_clad``, ``pitch``.

    Calls ``Domain.wigner_seitz_pin_cell`` and ``Mesher.partition``.
    """
    return _mesh_over(Domain.wigner_seitz_pin_cell(**physical), rule(cells))


def pin_cell_slab(cells: int, *, rule: Rule = CellsByCount.uniform_width, **physical: float) -> StructuredMesh:
    r"""The mesh of the PWR half cell as a slab (fuel, clad, coolant), ``cells`` cells in each; ``physical`` is ``fuel_half``, ``clad_thick``, ``cool_thick``.

    Calls ``Domain.pwr_slab_half_cell`` and ``Mesher.partition``.
    """
    return _mesh_over(Domain.pwr_slab_half_cell(**physical), rule(cells))


def mesh_of(domain: Domain, cells: int, *, rule: Rule = CellsByCount.uniform_width) -> StructuredMesh:
    r"""The mesh of a one-axis domain the test built itself, ``cells`` cells in each interval by ``rule``. Calls ``Mesher.partition``."""
    if not isinstance(domain, Domain):
        raise TypeError(f"mesh_of: domain is a Domain, got {type(domain).__name__}")
    return _mesh_over(domain, rule(cells))


# -- boxes (the production cell-table door) --------------------------------------------------------------------------------------

def _cells_of(edges: Sequence[Sequence[float]], what: str) -> RegionPartition:
    """The cells of a product of bounded axes: one axis factor per axis, cut at the interior edges, the first and last edges its bounds (public constructors only)."""
    factors = []
    for axis, given in enumerate(_sequence(edges, f"{what}: edges")):
        first, *rest = (float(x) for x in _sequence(given, f"{what}: edges of axis {axis}"))
        if not rest:
            raise ValueError(f"{what}: the edges of axis {axis} are at least two positions, got {given!r}")
        *interior, last = rest
        factors.append(LevelCuts(Level.axis(axis), tuple(interior), Bounded(first), Bounded(last)))
    lower = tuple(factor.lower.value for factor in factors)
    upper = tuple(factor.upper.value for factor in factors)
    return RegionPartition(tuple(factors), Box(lower, upper))


def _cell_shape(edges: Sequence[Sequence[float]], what: str) -> tuple[int, ...]:
    """The number of cells along each axis of the box cut at ``edges`` (one array of edges per axis)."""
    return tuple(np.diff(_sequence(axis, f"{what}: edges of an axis")).size for axis in _sequence(edges, f"{what}: edges"))


def _box_over(
    coord: CoordSystem, edges: Sequence[Sequence[float]], table: object, role: FaceRole, roles: Mapping[Face, FaceRole], what: str,
) -> StructuredMesh:
    """The mesh of the box cut at ``edges`` whose cell materials are ``table``: ``role`` on every face of the inventory, ``roles`` overriding a face."""
    cells = _cells_of(edges, what)
    quotient = orbit_space_of(coord, cells.box.dimension)
    inventory = face_inventory(quotient, cells.box)
    if not isinstance(roles, Mapping):
        raise TypeError(f"{what}: roles maps a Face to its role, got {type(roles).__name__}")
    stray = [face for face in roles if face not in inventory]
    if stray:
        raise ValueError(f"{what}: roles names {stray!r}, which are not faces of this box ({list(inventory)!r})")
    domain = Domain.carrying(quotient, cells, table, {face: roles.get(face, role) for face in inventory})
    return StructuredMesh.over(domain, cells)


def box(
    edges_x: Sequence[float], edges_y: Sequence[float], *, material: int = 0, role: FaceRole = 0, roles: Mapping[Face, FaceRole] = _NO_ROLES,
    coord: CoordSystem = CoordSystem.CARTESIAN,
) -> StructuredMesh:
    r"""The mesh of a 2-D box cut at ``edges_x`` and ``edges_y``, one ``material`` in every cell; ``role`` on every face, ``roles`` (a mapping of ``Face``) overriding some.

    ``coord`` is the word: Cartesian (x, y) by default, or cylindrical for the (r, z) box. Calls ``Domain.carrying`` and ``StructuredMesh.over``.
    """
    return _box_over(coord, (edges_x, edges_y), np.full(_cell_shape((edges_x, edges_y), "box"), material), role, roles, "box")


def box_3d(
    edges: Sequence[Sequence[float]], *, material: int = 0, role: FaceRole = 0, roles: Mapping[Face, FaceRole] = _NO_ROLES,
) -> StructuredMesh:
    r"""The mesh of a Cartesian box of ``edges`` (one array per axis), one ``material`` in every cell; ``role`` on every face, ``roles`` overriding some.

    Calls ``Domain.carrying`` and ``StructuredMesh.over``.
    """
    return _box_over(CoordSystem.CARTESIAN, edges, np.full(_cell_shape(edges, "box_3d"), material), role, roles, "box_3d")


def box_with_cell_table(
    edges_x: Sequence[float], edges_y: Sequence[float], table: Any, *, role: FaceRole = 0, roles: Mapping[Face, FaceRole] = _NO_ROLES,
    coord: CoordSystem = CoordSystem.CARTESIAN,
) -> StructuredMesh:
    r"""The mesh of a 2-D box coloured by ``table``, one material id per cell, shape (cells along x, cells along y).

    The domain is the coarsest one carrying the table (``Domain.carrying``). Calls ``Domain.carrying`` and ``StructuredMesh.over``.
    """
    return _box_over(coord, (edges_x, edges_y), table, role, roles, "box_with_cell_table")


def pin_cell_2d(*, role: FaceRole, **physical: Any) -> StructuredMesh:
    r"""The 2-D Cartesian PWR pin cell of ``pwr_pin_2d`` (``physical`` is its ``radii``, ``mat_ids``, ``pitch``, ``n_cells``), ``role`` on its four faces."""
    return _structured_mesh(pwr_pin_2d(role=role, **physical))


# -- the carrier ---------------------------------------------------------------------------------------------------------------------

def material_mesh(mesh: StructuredMesh, materials: Any, *, sigma_t_cell: np.ndarray | None = None) -> MaterialMesh:
    r"""The ``MaterialMesh`` over a mesh of this module, ``materials`` the stage-1 declaration (``Materials`` or a mapping of material id to ``Mixture``)."""
    if not isinstance(mesh, StructuredMesh):
        raise TypeError(f"material_mesh: mesh is a StructuredMesh (a builder of tests._harness.meshes), got {type(mesh).__name__}")
    return MaterialMesh(mesh, materials, sigma_t_cell)
