r"""The test builders of meshes (R35, ``tests/_harness/meshes.py``): each is the production door's own result, spelled by hand at its row.

Each row spells the production call a test used to write (``Domain.<factory>`` and ``Mesher.partition``; ``Mesh2D``; ``pwr_pin_2d``) with DISTINCT physical
arguments (a distinct role on every face, a distinct material per layer, unequal thicknesses, ``nx != ny``, a table that is not its own transpose), hands the
result through ``structured_of`` (the interim door, step 3 deletes it) and requires the builder's mesh to equal it field by field. Because that compares a builder with
the door it calls, each row also holds an independent reading: the edges, the roles and the cell materials equal the hand-given arguments, and a box equals the
``structured_of`` of the OLD ``Mesh2D`` on the same arguments (a different route to the same cells).

Each comparison has its planted control: the same comparison on a builder whose argument is changed (roles swapped, a material moved, a cell more) raises.
A last row reads the source of the builder module: no numeric literal except in the defaults of a signature, and ``structured_of`` called in one function only.
Helpers raise; none holds a bare ``assert`` (this module's helpers are read under ``python -O`` too).
"""
from __future__ import annotations

import ast
import itertools
import pathlib
from collections.abc import Callable

import numpy as np
import pytest

from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.deck import MirrorDeck
from orpheus.geometry.domain import Domain, face_inventory, orbit_space_of
from orpheus.geometry.face import Face
from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition
from orpheus.mesh.factories import pwr_pin_2d
from orpheus.mesh.legacy_adapter import structured_of
from orpheus.mesh.mesher import Mesher
from orpheus.mesh.partition import CellsByCount
from orpheus.mesh.structured import Mesh2D, StructuredMesh
from tests._harness import meshes

pytestmark = pytest.mark.foundation

MODULE = pathlib.Path(meshes.__file__)
XMIN, XMAX, YMIN, YMAX, ZMIN, ZMAX = Face.all()


# -- the comparison, which raises -------------------------------------------------------------------------------------------------

def _bits(a: object) -> bytes:
    return np.ascontiguousarray(np.asarray(a)).tobytes()


def _require_same(got: StructuredMesh, want: StructuredMesh, what: str) -> None:
    """Raise unless ``got`` equals ``want`` field by field (the arrays bit for bit, the roles in inventory order)."""
    if not isinstance(got, StructuredMesh):
        raise AssertionError(f"{what}: a builder returns a StructuredMesh, got {type(got).__name__}")
    if got.shape != want.shape:
        raise AssertionError(f"{what}: shape {got.shape} != {want.shape}")
    for axis in range(want.ndim):
        for name in ("edges_along", "widths_along", "centres_along"):
            if _bits(getattr(got, name)(axis)) != _bits(getattr(want, name)(axis)):
                raise AssertionError(f"{what}: {name}({axis}) differs")
        if _bits(got.measures[axis]) != _bits(want.measures[axis]):
            raise AssertionError(f"{what}: measures[{axis}] differ")
    for name in ("volumes", "cell_materials", "region_ids"):
        if _bits(getattr(got, name)) != _bits(getattr(want, name)):
            raise AssertionError(f"{what}: {name} differ")
    if list(got.domain.roles.items()) != list(want.domain.roles.items()):
        raise AssertionError(f"{what}: roles {list(got.domain.roles.items())} != {list(want.domain.roles.items())}")
    if got.domain.materials != want.domain.materials:
        raise AssertionError(f"{what}: domain materials {got.domain.materials} != {want.domain.materials}")
    if got.domain != want.domain or got.cells != want.cells:
        raise AssertionError(f"{what}: the domain or the cells differ")
    if got.is_exact != want.is_exact:
        raise AssertionError(f"{what}: is_exact differs")


def _require_true(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def _require_roles(mesh: StructuredMesh, given: dict[Face, object], what: str) -> None:
    """Raise unless the mesh's roles are exactly ``given`` (a face to its role)."""
    _require_true(dict(mesh.domain.roles) == given, f"{what}: roles {dict(mesh.domain.roles)} != the given {given}")


def _require_edges(mesh: StructuredMesh, axis: int, lower: float, upper: float, cells: int, what: str) -> None:
    edges = mesh.edges_along(axis)
    _require_true(len(edges) == cells + 1 and edges[0] == lower and edges[-1] == upper, f"{what}: edges of axis {axis} are not {cells} cells from {lower!r} to {upper!r}: {edges!r}")


def _planted(check: Callable[[], None], what: str) -> None:
    """Raise unless ``check`` (a comparison of a builder against a changed argument) itself raises: the comparison reads a swap as different."""
    try:
        check()
    except AssertionError:
        return
    raise AssertionError(f"{what}: the planted change was read as equal")


def _door(domain: Domain, rule) -> StructuredMesh:
    """The hand spelling of a 1-D row: the production Mesher, then the interim door."""
    return structured_of(Mesher(domain).partition(rule).mesh)


# -- the rows ------------------------------------------------------------------------------------------------------------------------

def test_homogeneous_slab_is_the_door_s_result() -> None:
    got = meshes.homogeneous_slab(2.7, 5, roles=(1, 2), material=4)
    want = _door(Domain.slab((0.0, 2.7), (4,), left=1, right=2), CellsByCount.uniform_width(5))
    _require_same(got, want, "homogeneous_slab")
    _require_edges(got, 0, 0.0, 2.7, 5, "homogeneous_slab")
    _require_roles(got, {XMIN: 1, XMAX: 2}, "homogeneous_slab")
    _require_true(set(got.cell_materials.tolist()) == {4} and got.cell_materials.shape == (5,), "homogeneous_slab: the cells are material 4")
    _planted(lambda: _require_same(meshes.homogeneous_slab(2.7, 5, roles=(2, 1), material=4), want, "swap"), "slab roles swapped")
    _planted(lambda: _require_same(meshes.homogeneous_slab(2.7, 5, roles=(1, 2), material=3), want, "material"), "slab material moved")
    _planted(lambda: _require_same(meshes.homogeneous_slab(2.7, 6, roles=(1, 2), material=4), want, "cells"), "slab one cell more")


def test_homogeneous_slab_from_an_offset_and_by_equal_volume() -> None:
    got = meshes.homogeneous_slab(1.9, 4, lo=0.4, rule=CellsByCount.uniform_volume)
    want = _door(Domain.slab((0.4, 0.4 + 1.9), (0,), left=0, right=0), CellsByCount.uniform_volume(4))
    _require_same(got, want, "homogeneous_slab(lo, volume)")
    _require_edges(got, 0, 0.4, 0.4 + 1.9, 4, "homogeneous_slab(lo)")


@pytest.mark.parametrize("hollow", [False, True], ids=["solid", "hollow"])
@pytest.mark.parametrize("name", ["sphere", "cylinder"])
def test_a_homogeneous_body_is_the_door_s_result(name: str, hollow: bool) -> None:
    build = {"sphere": meshes.homogeneous_sphere, "cylinder": meshes.homogeneous_cylinder}[name]
    factory = {"sphere": Domain.sphere, "cylinder": Domain.cylinder}[name]
    inner, start = (4, 0.2) if hollow else (None, 0.0)
    got = build(1.3, 4, outer=3, inner=inner, inner_radius=start, material=5, rule=CellsByCount.uniform_volume)
    want = _door(factory((start, 1.3), (5,), outer=3, inner=inner), CellsByCount.uniform_volume(4))
    _require_same(got, want, f"homogeneous_{name}")
    _require_edges(got, 0, start, 1.3, 4, f"homogeneous_{name}")
    # a solid body has the one outer face; the two ends of a hollow one carry two DISTINCT roles, so a swap is caught
    _require_roles(got, {XMAX: 3, XMIN: 4} if hollow else {XMAX: 3}, f"homogeneous_{name}")
    _planted(lambda: _require_same(build(1.3, 4, outer=3, inner=inner, inner_radius=start, material=6, rule=CellsByCount.uniform_volume), want, "material"), "body material moved")
    if hollow:
        _planted(lambda: _require_same(build(1.3, 4, outer=4, inner=3, inner_radius=start, material=5, rule=CellsByCount.uniform_volume), want, "swap"), "hollow roles swapped")


def test_a_layered_slab_is_the_door_s_result() -> None:
    thicknesses, materials, cells = (0.5, 1.1, 0.7), (3, 1, 2), (2, 3, 4)
    got = meshes.layered_slab(thicknesses, materials, cells, roles=(5, 6), lo=0.25)
    want = _door(
        Domain.from_thicknesses(coord=CoordSystem.CARTESIAN, thicknesses=thicknesses, mat_ids=materials, roles={XMIN: 5, XMAX: 6}, r_0=0.25),
        tuple(CellsByCount.uniform_width(n) for n in cells),
    )
    _require_same(got, want, "layered_slab")
    _require_roles(got, {XMIN: 5, XMAX: 6}, "layered_slab")
    _require_true(got.cell_materials.tolist() == [3, 3, 1, 1, 1, 2, 2, 2, 2], f"layered_slab: cell materials {got.cell_materials.tolist()}")
    edges = got.edges_along(0)
    for breakpoint in itertools.accumulate(thicknesses, initial=0.25):
        _require_true(bool(np.any(edges == breakpoint)), f"layered_slab: the breakpoint {breakpoint!r} is not a cell edge")
    _planted(lambda: _require_same(meshes.layered_slab(thicknesses, (3, 2, 1), cells, roles=(5, 6), lo=0.25), want, "materials"), "layer materials permuted")
    _planted(lambda: _require_same(meshes.layered_slab(thicknesses, materials, (2, 4, 3), roles=(5, 6), lo=0.25), want, "cells"), "layer cells permuted")
    _planted(lambda: _require_same(meshes.layered_slab(thicknesses, materials, cells, roles=(6, 5), lo=0.25), want, "roles"), "slab roles swapped")


@pytest.mark.parametrize("hollow", [False, True], ids=["solid", "hollow"])
@pytest.mark.parametrize("coord", [CoordSystem.SPHERICAL, CoordSystem.CYLINDRICAL], ids=["sphere", "cylinder"])
def test_a_layered_body_is_the_door_s_result(coord: CoordSystem, hollow: bool) -> None:
    factory = {CoordSystem.SPHERICAL: Domain.sphere, CoordSystem.CYLINDRICAL: Domain.cylinder}[coord]
    inner, start = (8, 0.15) if hollow else (None, 0.0)
    radii, materials, cells = (0.5, 1.4, 2.2), (1, 2, 0), (3, 2, 4)
    got = meshes.layered_body(coord, radii, materials, cells, outer=7, inner=inner, inner_radius=start)
    want = _door(factory((start, *radii), materials, outer=7, inner=inner), tuple(CellsByCount.uniform_width(n) for n in cells))
    _require_same(got, want, f"layered_body({coord.name})")
    _require_roles(got, {XMAX: 7, XMIN: 8} if hollow else {XMAX: 7}, "layered_body")
    _require_true(got.cell_materials.tolist() == [1, 1, 1, 2, 2, 0, 0, 0, 0], f"layered_body: cell materials {got.cell_materials.tolist()}")
    _planted(lambda: _require_same(meshes.layered_body(coord, radii, (1, 0, 2), cells, outer=7, inner=inner, inner_radius=start), want, "materials"), "layer materials permuted")
    if hollow:
        _planted(lambda: _require_same(meshes.layered_body(coord, radii, materials, cells, outer=8, inner=7, inner_radius=start), want, "swap"), "hollow roles swapped")


def test_the_pin_cells_are_the_door_s_result() -> None:
    got = meshes.pin_cell_concentric(3, rule=CellsByCount.uniform_volume, r_fuel=0.8, pitch=3.3)
    want = _door(Domain.wigner_seitz_pin_cell(r_fuel=0.8, pitch=3.3), CellsByCount.uniform_volume(3))
    _require_same(got, want, "pin_cell_concentric")
    _require_true(got.cell_materials.tolist() == [2, 2, 2, 1, 1, 1, 0, 0, 0], f"pin_cell_concentric: cell materials {got.cell_materials.tolist()}")
    _planted(lambda: _require_same(meshes.pin_cell_concentric(3, rule=CellsByCount.uniform_volume, r_fuel=0.85, pitch=3.3), want, "radius"), "fuel radius moved")
    half = meshes.pin_cell_slab(2, fuel_half=0.8)
    _require_same(half, _door(Domain.pwr_slab_half_cell(fuel_half=0.8), CellsByCount.uniform_width(2)), "pin_cell_slab")
    _require_true(half.cell_materials.tolist() == [2, 2, 1, 1, 0, 0], f"pin_cell_slab: cell materials {half.cell_materials.tolist()}")
    _require_true(all(isinstance(role, MirrorDeck) for role in half.domain.roles.values()) and set(half.domain.roles) == {XMIN, XMAX}, "pin_cell_slab: a mirror on each of the two faces")


def test_mesh_of_is_the_mesher_on_the_domain_the_test_built() -> None:
    domain = Domain.slab((0.0, 0.9, 2.5), (7, 8), left=1, right=2)
    got = meshes.mesh_of(domain, 3)
    _require_same(got, _door(domain, CellsByCount.uniform_width(3)), "mesh_of")
    _require_true(got.domain == domain, "mesh_of: the mesh is over the domain the test built")
    _planted(lambda: _require_same(meshes.mesh_of(domain, 4), got, "cells"), "mesh_of one cell more")


EDGES_X = np.array([0.0, 0.3, 0.9, 1.2, 2.0])  # four cells
EDGES_Y = np.array([0.0, 0.5, 1.1, 1.6])  # three cells: nx != ny
FACES_2D = {XMIN: 1, XMAX: 2, YMIN: 3, YMAX: 4}  # four distinct roles


def _old_box(table: np.ndarray, roles: dict, coord: CoordSystem = CoordSystem.CARTESIAN) -> StructuredMesh:
    """The old class on the same arguments, upgraded by the door: a different route to the same cells than the builder's ``Domain.carrying``."""
    return structured_of(Mesh2D(EDGES_X, EDGES_Y, table, face_roles=roles, coord=coord))


def test_a_box_is_the_old_mesh_on_the_same_arguments() -> None:
    got = meshes.box(EDGES_X, EDGES_Y, material=2, roles=FACES_2D)
    _require_same(got, _old_box(np.full((4, 3), 2), FACES_2D), "box vs Mesh2D")
    _require_edges(got, 0, 0.0, 2.0, 4, "box")
    _require_edges(got, 1, 0.0, 1.6, 3, "box")
    _require_roles(got, FACES_2D, "box")
    _require_true(set(got.cell_materials.ravel().tolist()) == {2} and got.cell_materials.shape == (4, 3), "box: every cell is material 2")
    _require_true(len(got.domain.materials) == 1, "box: a constant fill is a one-region domain")
    _planted(lambda: _require_same(meshes.box(EDGES_X, EDGES_Y, material=2, roles={XMIN: 2, XMAX: 1, YMIN: 3, YMAX: 4}), got, "swap"), "box x faces swapped")
    _planted(lambda: _require_same(meshes.box(EDGES_X, EDGES_Y, material=2, roles={XMIN: 1, XMAX: 2, YMIN: 4, YMAX: 3}), got, "swap"), "box y faces swapped")
    _planted(lambda: _require_same(meshes.box(EDGES_Y, EDGES_X, material=2, roles=FACES_2D), got, "transpose"), "box axes transposed")


def test_a_box_gives_one_role_to_every_face_unless_a_face_is_named() -> None:
    got = meshes.box(EDGES_X, EDGES_Y, role=9, roles={YMAX: 4})
    _require_roles(got, {XMIN: 9, XMAX: 9, YMIN: 9, YMAX: 4}, "box role")
    _require_same(got, _old_box(np.zeros((4, 3), dtype=int), {XMIN: 9, XMAX: 9, YMIN: 9, YMAX: 4}), "box role vs Mesh2D")


def test_a_cylindrical_box_has_the_inventory_of_the_rz_mesh() -> None:
    roles = {XMAX: 2, YMIN: 3, YMAX: 4}  # the axis r = 0 is interior and carries no role
    got = meshes.box(EDGES_X, EDGES_Y, roles=roles, coord=CoordSystem.CYLINDRICAL)
    _require_same(got, _old_box(np.zeros((4, 3), dtype=int), roles, CoordSystem.CYLINDRICAL), "cylindrical box vs Mesh2D")
    _require_roles(got, roles, "cylindrical box")


def test_a_box_with_a_cell_table_is_the_old_mesh_on_the_same_arguments() -> None:
    table = np.arange(12).reshape(4, 3) % 5 + (np.arange(12).reshape(4, 3) // 7)  # a table that is not its own transpose, with repeats
    _require_true(table.shape != table.T.shape, "the table is not square")
    got = meshes.box_with_cell_table(EDGES_X, EDGES_Y, table, roles=FACES_2D)
    _require_same(got, _old_box(table, FACES_2D), "box_with_cell_table vs Mesh2D")
    _require_true(_bits(got.cell_materials) == _bits(table), "box_with_cell_table: the cell materials are the table")
    _require_roles(got, FACES_2D, "box_with_cell_table")
    swapped = table.copy()
    swapped[0, 0], swapped[3, 2] = swapped[3, 2], swapped[0, 0]
    _planted(lambda: _require_same(meshes.box_with_cell_table(EDGES_X, EDGES_Y, swapped, roles=FACES_2D), got, "table"), "two cells of the table exchanged")


def test_a_free_colouring_has_one_region_per_cell_and_a_product_of_cuts_is_that_product() -> None:
    free = meshes.box_with_cell_table(EDGES_X, EDGES_Y, np.arange(12).reshape(4, 3))
    _require_true(len(free.domain.materials) == 12, f"a free colouring: one region per cell, got {len(free.domain.materials)}")
    product = meshes.box_with_cell_table(EDGES_X, EDGES_Y, np.add.outer(np.array([0, 0, 1, 1]), np.array([0, 5, 5])))
    _require_true(len(product.domain.materials) == 4, f"a product of cuts (x cut once, y cut once): four regions, got {len(product.domain.materials)}")


def test_a_3d_box_is_the_door_spelled_at_the_row() -> None:
    edges = (EDGES_X, EDGES_Y, np.array([0.0, 1.0, 2.5]))
    roles = {XMIN: 1, XMAX: 2, YMIN: 3, YMAX: 4, ZMIN: 5, ZMAX: 6}
    got = meshes.box_3d(edges, material=3, roles=roles)
    cells = RegionPartition(
        tuple(LevelCuts(Level.axis(a), tuple(float(x) for x in e[1:-1]), Bounded(float(e[0])), Bounded(float(e[-1]))) for a, e in enumerate(edges)),
        Box(tuple(float(e[0]) for e in edges), tuple(float(e[-1]) for e in edges)),
    )
    quotient = orbit_space_of(CoordSystem.CARTESIAN, len(edges))
    _require_true(tuple(face_inventory(quotient, cells.box)) == Face.all(), "the inventory of a 3-D box is the six faces")
    want = StructuredMesh.over(Domain.carrying(quotient, cells, np.full((4, 3, 2), 3), roles), cells)
    _require_same(got, want, "box_3d")
    for axis, e in enumerate(edges):
        _require_edges(got, axis, float(e[0]), float(e[-1]), len(e) - 1, "box_3d")
    _require_roles(got, roles, "box_3d")
    _require_true(set(got.cell_materials.ravel().tolist()) == {3} and got.shape == (4, 3, 2), "box_3d: every cell is material 3")
    _planted(lambda: _require_same(meshes.box_3d(edges, material=3, roles={**roles, ZMIN: 6, ZMAX: 5}), want, "swap"), "box_3d z faces swapped")


def test_the_pin_cell_in_2d_is_the_door_s_result() -> None:
    got = meshes.pin_cell_2d(role=MirrorDeck(), n_cells=6, pitch=3.6)
    want = structured_of(pwr_pin_2d(n_cells=6, pitch=3.6, role=MirrorDeck()))
    _require_same(got, want, "pin_cell_2d")
    table = got.cell_materials
    _require_true(table.shape == (6, 6) and table[0, 0] == 0 and table[3, 3] == 2, f"pin_cell_2d: coolant at the corner, fuel at the centre; got {table[0, 0]} and {table[3, 3]}")
    _planted(lambda: _require_same(meshes.pin_cell_2d(role=MirrorDeck(), n_cells=6, pitch=3.5), want, "pitch"), "pin pitch moved")
    _require_true(set(got.domain.roles) == {XMIN, XMAX, YMIN, YMAX} and all(isinstance(r, MirrorDeck) for r in got.domain.roles.values()), "pin_cell_2d: a mirror on each of the four faces")
    _planted(lambda: _require_same(meshes.pin_cell_2d(role=7, n_cells=6, pitch=3.6), want, "role"), "pin role moved")


def test_a_material_mesh_holds_the_builder_s_mesh() -> None:
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.transport.mesh.material_mesh import MaterialMesh

    mesh = meshes.layered_slab((0.5, 1.5), (0, 1), (2, 3))
    mixtures = {0: get_mixture("A", "2g"), 1: get_mixture("B", "2g")}
    carrier = meshes.material_mesh(mesh, mixtures)
    _require_true(isinstance(carrier, MaterialMesh) and carrier.structured is mesh, "material_mesh: the carrier reads the mesh it was given")
    _require_true(carrier.mat_map is mesh.cell_materials, "material_mesh: the carrier's material map is the mesh's cell materials")
    _require_true(carrier.ng == mixtures[0].ng, "material_mesh: the carrier's group count is the materials'")
    with pytest.raises(TypeError, match="material_mesh: mesh is a StructuredMesh"):
        meshes.material_mesh(object(), mixtures)  # type: ignore[arg-type]


@pytest.mark.parametrize(
    ("call", "error", "fragment"),
    [
        (lambda: meshes.homogeneous_slab(-1.0, 3), ValueError, "width"),
        (lambda: meshes.homogeneous_slab(1.0, 3, roles=(0, 0, 0)), ValueError, "homogeneous_slab: roles is a pair"),
        (lambda: meshes.homogeneous_slab(1.0, 3, roles=5), TypeError, "homogeneous_slab: roles is a sequence"),
        (lambda: meshes.layered_slab((1.0, 1.0), (0, 1), 3), TypeError, "layered_slab: cells is one cell count per layer"),
        (lambda: meshes.layered_body(CoordSystem.CARTESIAN, (1.0,), (0,), (2,)), ValueError, "layered_body: coord is"),
        (lambda: meshes.box(EDGES_X, EDGES_Y, roles={ZMAX: 1}), ValueError, "not faces of this box"),
        (lambda: meshes.box(EDGES_X, EDGES_Y, roles=[(XMIN, 1)]), TypeError, "roles maps a Face to its role"),
        (lambda: meshes.box([0.0], EDGES_Y), ValueError, "at least two positions"),
        (lambda: meshes.mesh_of("slab", 3), TypeError, "mesh_of: domain is a Domain"),
    ],
)
def test_a_builder_refuses_a_malformed_argument_by_name(call: Callable[[], object], error: type[Exception], fragment: str) -> None:
    with pytest.raises(error, match=fragment):
        call()


# -- the source of the module ----------------------------------------------------------------------------------------------------

def numeric_literals_outside_defaults(source: str) -> list[tuple[int, object]]:
    """The numeric constants (not ``bool``) of ``source`` that are not inside a default value of a function signature, as (line, value)."""
    tree = ast.parse(source)
    default_nodes: set[int] = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda)):
            for default in (*node.args.defaults, *(d for d in node.args.kw_defaults if d is not None)):
                default_nodes.update(id(inner) for inner in ast.walk(default))
    return [
        (node.lineno, node.value)
        for node in ast.walk(tree)
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float, complex)) and not isinstance(node.value, bool) and id(node) not in default_nodes
    ]


def callers_of(source: str, name: str) -> set[str]:
    """The names of the functions whose body calls ``name`` (``<module>`` for a call outside any function)."""
    tree = ast.parse(source)
    found: set[str] = set()
    for function in [tree, *(n for n in ast.walk(tree) if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)))]:
        owner = "<module>" if function is tree else function.name  # type: ignore[union-attr]
        stack = list(ast.iter_child_nodes(function))
        while stack:
            node = stack.pop()
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == name:
                found.add(owner)
            stack.extend(ast.iter_child_nodes(node))
    return found


def test_the_literal_row_reads_a_planted_literal_red_and_the_defaults_green() -> None:
    planted = "def f(x: float = 0.0, *, y: int = 3):\n    return x + 2.5\n"
    _require_true(numeric_literals_outside_defaults(planted) == [(2, 2.5)], f"the reader missed the planted literal: {numeric_literals_outside_defaults(planted)}")
    clean = "def f(x: float = 0.0, *, y: int = 3):\n    return x\n"
    _require_true(numeric_literals_outside_defaults(clean) == [], "the reader flagged a default")
    indexed = "def f(e):\n    return e[0], e[1:-1]\n"
    _require_true(len(numeric_literals_outside_defaults(indexed)) == 3, "the reader missed an index literal")


def test_no_builder_holds_a_numeric_literal_other_than_a_default() -> None:
    found = numeric_literals_outside_defaults(MODULE.read_text())
    _require_true(not found, f"numeric literals outside the defaults of tests/_harness/meshes.py: {found}")
    defaults = [
        node for node in ast.walk(ast.parse(MODULE.read_text()))
        if isinstance(node, ast.FunctionDef) and not node.name.startswith("_") and (node.args.defaults or node.args.kw_defaults)
    ]
    _require_true(len(defaults) >= 10, f"the public builders carry their defaults in the signature, {len(defaults)} read")


def test_the_interim_door_is_called_in_one_function_only() -> None:
    source = MODULE.read_text()
    _require_true(callers_of(source, "structured_of") == {"_structured_mesh"}, f"structured_of is called by {callers_of(source, 'structured_of')}")
    _require_true(callers_of("def a():\n    structured_of(1)\n\ndef b():\n    structured_of(2)\n", "structured_of") == {"a", "b"}, "the reader missed two callers")
    _require_true("ELEGANCE-DEBT[door-builders] #646" in source, "the interim door carries its debt tag")


def test_every_public_builder_returns_a_structured_mesh() -> None:
    """The module's own claim, read on one call of each: it returns the new class today and after step 3."""
    built = [
        meshes.homogeneous_slab(1.7, 2), meshes.homogeneous_sphere(1.7, 2), meshes.homogeneous_cylinder(1.7, 2),
        meshes.layered_slab((0.6, 1.1), (0, 1), (2, 2)), meshes.layered_body(CoordSystem.SPHERICAL, (0.6, 1.1), (0, 1), (2, 2)),
        meshes.pin_cell_concentric(2), meshes.pin_cell_slab(2), meshes.mesh_of(Domain.slab((0.0, 1.0), (0,), left=0, right=0), 2),
        meshes.box(EDGES_X, EDGES_Y), meshes.box_3d((EDGES_X, EDGES_Y, EDGES_Y)), meshes.box_with_cell_table(EDGES_X, EDGES_Y, np.zeros((4, 3), dtype=int)),
        meshes.pin_cell_2d(role=0),
    ]
    not_structured = [type(m).__name__ for m in built if not isinstance(m, StructuredMesh)]
    _require_true(not not_structured, f"builders that return another class: {not_structured}")
    _require_true(len(built) == len(meshes.__all__) - 1, f"{len(built)} builders called, {len(meshes.__all__) - 1} mesh builders exported")
