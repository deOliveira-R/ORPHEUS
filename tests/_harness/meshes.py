r"""The test builders of meshes (R35, W6 unit U9b): what a test means by a mesh, built through the production doors.

A builder is named by what a test MEANS (a homogeneous slab of ``n`` cells, a two-region cylinder, a box with a cell table, a pin cell) and takes physical
arguments only: extents, cell counts, materials, face roles. It encodes no expected value and re-implements no production computation: the domain is the
product of ``Domain``'s factories, the cells of a 1-D body are ``Mesher.partition``'s, the cells of a box are ``RegionPartition.of_edges`` (the one production
door of "the cells of a box at these edges") placed over the domain of the production cell-table door ``Domain.carrying`` by ``StructuredMesh.over``. The aim is
that U10 and the later units edit THIS file, not the tests.

What every builder returns, today and after
===========================================

Every builder returns a :class:`~orpheus.mesh.structured.StructuredMesh` (ruling R71), so a migrated test reads ``mesh.domain``, ``mesh.cell_materials``,
``mesh.edges_along(0)`` and never an old member. The boxes go through production doors that already return it. The 1-D bodies (:func:`homogeneous_slab` to
:func:`mesh_of`, :func:`pin_cell_concentric`, :func:`pin_cell_slab`) take the production ``Mesher``'s result, which TODAY is a
:class:`~orpheus.mesh.structured.Mesh1D`, through the interim door ``structured_of``, and :func:`pin_cell_2d` takes the
:class:`~orpheus.mesh.structured.Mesh2D` of ``pwr_pin_2d`` through it; both calls are in the ONE private function :func:`_structured_mesh`.
At step 3 the Mesher and ``pwr_pin_2d`` return the new class, :func:`_structured_mesh` becomes the identity and is deleted, and no test is edited.

ELEGANCE-DEBT[door-builders] #646: the ``structured_of`` call of :func:`_structured_mesh` retires at step 3 of the flip of the consumers (U9b), when ``Mesher.mesh`` and ``pwr_pin_2d`` return a ``StructuredMesh``.

The shape of the arguments, and why
===================================

A builder's argument is the argument of the production door it calls (R75), so that a re-spelling of the door is one edit here: the roles of a 1-D body are a pair
``(low, high)`` (the faces of ``Domain.interval``, whose two ends are two faces) and the roles of a box are a mapping by ``Face`` over one role for every face
(``Domain.carrying``'s roles, a box having a face per side and axis); the radial bodies take ``outer`` and ``inner=(radius, role)`` (the inner face of a hollow body is
its radius and its role together, ``(0.0, None)`` being the solid body, whose centre is no face). ``cells`` is one argument (R74): an ``int`` (that many cells of equal
width, the sugar of ``CellsByCount.uniform_width``) or the production rule itself (``CellsByCount.uniform_volume(n)``, ``CellsByMaxWidth``, ``CellEdges``); a layered
builder takes one per layer, or a single one for every layer. Two builders for two bodies (a sphere and a cylinder, not a coordinate word), and one ``box`` that takes
as many edge arrays as the box has axes (it refuses more than the three named axes, and none). A function that receives raw input parses it before it branches and
refuses a malformed one by name.

What a builder cannot say. Regions: a 1-D body keeps one region per layer (two layers of one material are two regions, R56), while a cell table (:func:`box_with_cell_table`)
holds no region, so its domain is the coarsest one carrying the table (two separated blocks of one colour are three regions with materials ``(0, 1, 0)``, one colour
on two diagonal cells nine). No 2-D builder declares two regions of one material; the regions of a 2-D mesh are settled at step 3 (R68).

Rules every builder holds
=========================

(a) no expected value and no production computation; (b) it returns the mesh and nothing else (a test that needs the domain reads ``mesh.domain``); (c) no ``isinstance``
that swaps a door: the ``isinstance`` calls of this module parse an argument at the edge; (d) the module source holds no numeric literal except the defaults of its
signatures (``tests/gates/tools/test_mesh_builders.py`` reads that row); (e) no extent is defaulted, so no extent is dyadic by accident.
"""
from __future__ import annotations

import types
from collections.abc import Iterable, Mapping, Sequence
from typing import Any

import numpy as np

from orpheus.geometry.coord import AXIS_NAMES, CoordSystem
from orpheus.geometry.deck import FaceRole
from orpheus.geometry.domain import Domain, face_inventory, orbit_space_of
from orpheus.geometry.face import Face
from orpheus.geometry.region_partition import RegionPartition
from orpheus.mesh.factories import pwr_pin_2d
from orpheus.mesh.legacy_adapter import structured_of
from orpheus.mesh.mesher import Mesher
from orpheus.mesh.partition import CellsByCount, IntervalRule
from orpheus.mesh.structured import StructuredMesh
from orpheus.transport.mesh.material_mesh import MaterialMesh
from orpheus.values.scalars import parse_positive_real, parse_real

__all__ = [
    "box",
    "box_with_cell_table",
    "homogeneous_cylinder",
    "homogeneous_slab",
    "homogeneous_sphere",
    "layered_cylinder",
    "layered_slab",
    "layered_sphere",
    "material_mesh",
    "mesh_of",
    "pin_cell_2d",
    "pin_cell_concentric",
    "pin_cell_slab",
]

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

def _sequence(values: object, what: str) -> tuple[Any, ...]:
    """``values`` as a tuple, refusing a string, a mapping and a non-iterable by name."""
    if isinstance(values, (str, bytes, Mapping)) or not isinstance(values, Iterable):
        raise TypeError(f"{what} is a sequence, got {type(values).__name__} {values!r}")
    return tuple(values)


def _rule(cells: object, what: str) -> IntervalRule:
    """One ``cells`` argument as the production rule: an ``int`` is that many cells of equal width, a rule is itself; anything else (a ``bool``, a float) is refused by name."""
    if isinstance(cells, IntervalRule):
        return cells
    if isinstance(cells, bool) or not isinstance(cells, (int, np.integer)):
        raise TypeError(f"{what}: cells is a cell count (an int) or an interval rule (CellsByCount, CellsByMaxWidth, CellEdges), got {type(cells).__name__} {cells!r}")
    return CellsByCount.uniform_width(int(cells))


def _rules(cells: object, what: str) -> "IntervalRule | tuple[IntervalRule, ...]":
    """``cells`` as the rule the Mesher takes: one cells argument for every interval, or a sequence of them, one per interval."""
    if isinstance(cells, (IntervalRule, int, np.integer)):
        return _rule(cells, what)
    return tuple(_rule(c, what) for c in _sequence(cells, f"{what}: cells"))


def _pair(roles: object, what: str) -> tuple[FaceRole, FaceRole]:
    """The two end roles of a body with two faces, ``(low, high)``."""
    given = _sequence(roles, what)
    if len(given) != len(_ends()):
        raise ValueError(f"{what} is a pair (the role at the low end, the role at the high end), got {len(given)} entries")
    low, high = given
    return low, high


def _ends() -> tuple[Face, Face]:
    """The two faces of the first axis: the lower end, then the upper end, ordered by the SIGN of the face (not by the position ``Face.all()`` happens to list them in)."""
    first = min(face.axis for face in Face.all())
    low, high = sorted((face for face in Face.all() if face.axis == first), key=lambda face: face.sign)
    return low, high


def _hollow(inner: object, what: str) -> tuple[float, FaceRole | None]:
    """The inner face of a radial body as ``(radius, role)``: ``(0.0, None)`` is the solid body, any other pair a hollow one."""
    given = _sequence(inner, f"{what}: inner")
    if len(given) != len(_ends()):
        raise ValueError(f"{what}: inner is the pair (inner radius, the role of the inner face), got {len(given)} entries")
    radius, role = given
    radius = parse_real(radius, f"{what}: the inner radius")
    if radius and role is None:
        raise ValueError(f"{what}: inner = ({radius}, None) is a hollow body with no role on its inner face; give the role, or (0.0, None) for a solid body")
    if not radius and role is not None:
        raise ValueError(f"{what}: inner = (0.0, {role!r}) gives a role to the centre of a solid body, which is interior and has none; give an inner radius, or (0.0, None)")
    return radius, role


# -- 1-D bodies (the production Mesher) ------------------------------------------------------------------------------------------

def layered_slab(
    thicknesses: Sequence[float], materials: Sequence[int], cells: object, *, roles: tuple[FaceRole, FaceRole] = (0, 0), lo: float = 0.0,
) -> StructuredMesh:
    r"""The mesh of a slab of layers from ``lo``: layer ``k`` has thickness ``thicknesses[k]`` and material ``materials[k]``; ``cells`` one cells argument per layer, or one for all;
    ``roles`` = (the low face's role, the high face's).

    Calls ``Domain.from_thicknesses`` and ``Mesher.partition`` with one rule per layer.
    """
    layers = tuple(parse_positive_real(t, "layered_slab", f"thicknesses[{k}]") for k, t in enumerate(_sequence(thicknesses, "layered_slab: thicknesses")))
    left, right = _pair(roles, "layered_slab: roles")
    low, high = _ends()
    domain = Domain.from_thicknesses(
        coord=CoordSystem.CARTESIAN, thicknesses=layers, mat_ids=_sequence(materials, "layered_slab: materials"), roles={low: left, high: right},
        r_0=parse_real(lo, "layered_slab: lo"),
    )
    return _mesh_over(domain, _rules(cells, "layered_slab"))


def homogeneous_slab(
    width: float, cells: object, *, roles: tuple[FaceRole, FaceRole] = (0, 0), material: int = 0, lo: float = 0.0,
) -> StructuredMesh:
    r"""The mesh of a slab of one material from ``lo`` to ``lo + width``: the one-layer :func:`layered_slab`."""
    return layered_slab((width,), (material,), cells, roles=roles, lo=lo)


def layered_sphere(
    radii: Sequence[float], materials: Sequence[int], cells: object, *, outer: FaceRole = 0, inner: tuple[float, FaceRole | None] = (0.0, None),
) -> StructuredMesh:
    r"""The mesh of a layered sphere: layer ``k`` ends at ``radii[k]``, the first starts at the inner radius of ``inner = (radius, role)`` (``(0.0, None)`` is solid);
    ``outer`` is the role of the outer surface. Calls ``Domain.sphere`` and ``Mesher.partition``."""
    return _layered_body(Domain.sphere, "layered_sphere", radii, materials, cells, outer, inner)


def layered_cylinder(
    radii: Sequence[float], materials: Sequence[int], cells: object, *, outer: FaceRole = 0, inner: tuple[float, FaceRole | None] = (0.0, None),
) -> StructuredMesh:
    r"""The mesh of a layered cylinder: as :func:`layered_sphere`, over ``Domain.cylinder``."""
    return _layered_body(Domain.cylinder, "layered_cylinder", radii, materials, cells, outer, inner)


def _layered_body(
    make: Any, name: str, radii: Sequence[float], materials: Sequence[int], cells: object, outer: FaceRole, inner: tuple[float, FaceRole | None],
) -> StructuredMesh:
    """The one body of the two layered radial builders: ``make`` is the production factory of the word."""
    start, inner_role = _hollow(inner, name)
    breakpoints = (start, *(parse_positive_real(r, name, f"radii[{k}]") for k, r in enumerate(_sequence(radii, f"{name}: radii"))))
    domain = make(breakpoints, _sequence(materials, f"{name}: materials"), outer=outer, inner=inner_role)
    return _mesh_over(domain, _rules(cells, name))


def homogeneous_sphere(
    radius: float, cells: object, *, outer: FaceRole = 0, inner: tuple[float, FaceRole | None] = (0.0, None), material: int = 0,
) -> StructuredMesh:
    r"""The mesh of a sphere of one material: the one-layer :func:`layered_sphere`."""
    return layered_sphere((radius,), (material,), cells, outer=outer, inner=inner)


def homogeneous_cylinder(
    radius: float, cells: object, *, outer: FaceRole = 0, inner: tuple[float, FaceRole | None] = (0.0, None), material: int = 0,
) -> StructuredMesh:
    r"""The mesh of a cylinder of one material: the one-layer :func:`layered_cylinder`."""
    return layered_cylinder((radius,), (material,), cells, outer=outer, inner=inner)


def pin_cell_concentric(cells: object, **physical: float) -> StructuredMesh:
    r"""The mesh of the Wigner-Seitz cylinder of a square pin cell, ``cells`` in each of its three regions; ``physical`` is ``r_fuel``, ``r_clad``, ``pitch``.

    Calls ``Domain.wigner_seitz_pin_cell`` and ``Mesher.partition``.
    """
    return _mesh_over(Domain.wigner_seitz_pin_cell(**physical), _rules(cells, "pin_cell_concentric"))


def pin_cell_slab(cells: object, **physical: float) -> StructuredMesh:
    r"""The mesh of the PWR half cell as a slab (fuel, clad, coolant), ``cells`` in each; ``physical`` is ``fuel_half``, ``clad_thick``, ``cool_thick``.

    Calls ``Domain.pwr_slab_half_cell`` and ``Mesher.partition``.
    """
    return _mesh_over(Domain.pwr_slab_half_cell(**physical), _rules(cells, "pin_cell_slab"))


def mesh_of(domain: Domain, cells: object) -> StructuredMesh:
    r"""The mesh of a one-axis domain the test built itself, ``cells`` in each interval (or one per interval). Calls ``Mesher.partition``."""
    if not isinstance(domain, Domain):
        raise TypeError(f"mesh_of: domain is a Domain, got {type(domain).__name__}")
    return _mesh_over(domain, _rules(cells, "mesh_of"))


# -- boxes (the production cell-table door) --------------------------------------------------------------------------------------

def _over(
    coord: CoordSystem, cells: RegionPartition, table: object, role: FaceRole, roles: Mapping[Face, FaceRole], what: str,
) -> StructuredMesh:
    """The mesh of ``cells`` whose cell materials are ``table``: ``role`` on every face of the inventory, ``roles`` overriding a face."""
    quotient = orbit_space_of(coord, cells.box.dimension)
    inventory = face_inventory(quotient, cells.box)
    if not isinstance(roles, Mapping):
        raise TypeError(f"{what}: roles maps a Face to its role, got {type(roles).__name__}")
    stray = [face for face in roles if face not in inventory]
    if stray:
        raise ValueError(f"{what}: roles names {stray!r}, which are not faces of this box ({list(inventory)!r})")
    domain = Domain.carrying(quotient, cells, table, {face: roles.get(face, role) for face in inventory})
    return StructuredMesh.over(domain, cells)


def _cells(edges: Sequence[Sequence[float]], what: str) -> RegionPartition:
    """The cells of the box cut at ``edges`` (one array per axis): the production door, after the count of axes is checked here."""
    if len(edges) > len(AXIS_NAMES):
        raise ValueError(f"{what}: a box has at most {len(AXIS_NAMES)} axes, got {len(edges)} edge arrays")
    return RegionPartition.of_edges(edges)


def box(
    *edges: Sequence[float], material: int = 0, role: FaceRole = 0, roles: Mapping[Face, FaceRole] = _NO_ROLES, coord: CoordSystem = CoordSystem.CARTESIAN,
) -> StructuredMesh:
    r"""The mesh of a box cut at ``edges`` (one array of edges per axis, as many as the box has axes, at most three), one ``material`` in every cell; ``role`` on every face, ``roles``
    (a mapping of ``Face``) overriding some. ``coord`` is the word: Cartesian by default, or cylindrical for the (r, z) box of two axes.

    Calls ``RegionPartition.of_edges``, ``Domain.carrying`` and ``StructuredMesh.over``.
    """
    cells = _cells(edges, "box")
    return _over(coord, cells, np.full(cells.shape, material), role, roles, "box")


def box_with_cell_table(
    table: Any, *edges: Sequence[float], role: FaceRole = 0, roles: Mapping[Face, FaceRole] = _NO_ROLES, coord: CoordSystem = CoordSystem.CARTESIAN,
) -> StructuredMesh:
    r"""The mesh of a box cut at ``edges`` (one array per axis) coloured by ``table``, one material id per cell, shape (cells along each axis).

    The domain is the coarsest one carrying the table (``Domain.carrying``). Calls ``RegionPartition.of_edges``, ``Domain.carrying`` and ``StructuredMesh.over``.
    """
    return _over(coord, _cells(edges, "box_with_cell_table"), table, role, roles, "box_with_cell_table")


def pin_cell_2d(*, role: FaceRole, **physical: Any) -> StructuredMesh:
    r"""The 2-D Cartesian PWR pin cell of ``pwr_pin_2d`` (``physical`` is its ``radii``, ``mat_ids``, ``pitch``, ``n_cells``), ``role`` on its four faces."""
    return _structured_mesh(pwr_pin_2d(role=role, **physical))


# -- the carrier ---------------------------------------------------------------------------------------------------------------------

def material_mesh(mesh: StructuredMesh, materials: Any, *, sigma_t_cell: np.ndarray | None = None) -> MaterialMesh:
    r"""The ``MaterialMesh`` over a mesh of this module, ``materials`` the stage-1 declaration (``Materials`` or a mapping of material id to ``Mixture``).

    ELEGANCE-DEBT[door-builders] #646: the ``isinstance`` guard says a builder's mesh is required (``MaterialMesh`` still also accepts an old mesh); it retires at step 5, when ``MaterialMesh`` takes a ``StructuredMesh`` only.
    """
    if not isinstance(mesh, StructuredMesh):
        raise TypeError(f"material_mesh: mesh is a StructuredMesh (a builder of tests._harness.meshes), got {type(mesh).__name__}")
    return MaterialMesh(mesh, materials, sigma_t_cell)
