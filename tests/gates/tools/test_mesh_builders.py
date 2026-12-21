r"""The test builders of meshes (R35, ``tests/_harness/meshes.py``): each is the production door's own result, spelled by hand at its row.

Each row spells the production call a test used to write (``Domain.<factory>`` and ``Mesher.partition``; ``Mesh2D``; ``pwr_pin_2d``) with DISTINCT physical
arguments (a distinct role on every face, a distinct material per layer, unequal thicknesses, ``nx != ny``, a table that is not its own transpose), hands the
result through ``structured_of`` (the interim door, step 3 deletes it) and requires the builder's mesh to equal it field by field. Because that compares a builder with
the door it calls, each row also holds an independent reading: the FULL edge arrays, the roles and the cell materials equal the hand-given arguments, and a box
equals the fields of the OLD ``Mesh2D`` on the same arguments (its own ``volumes``, ``edges_x``, ``centers_x``, ``dx``, ``mat_map`` and ``face_roles``, read off the old
class, not off its upgrade).

Every argument of every builder has a witness (R76): a row that calls the builder with the argument changed and requires the mesh to differ, so a builder that ignores
the argument reddens (``test_every_argument_is_witnessed``), and a row on the defaults reads what the builder returns when the argument is not given.
Each comparison has its planted control: the same comparison on a builder whose argument is changed (roles swapped, a material moved, a cell more) raises.
The source rows: no numeric literal in the builder module except in the defaults of a signature, ``structured_of`` called in one function only, the cells of a box
spelled in ONE definition of the tree (``RegionPartition.of_edges``; a planted second copy is found), the module exports what the gate calls.
Helpers raise; none holds a bare ``assert`` (this module's helpers are read under ``python -O`` too).
"""
from __future__ import annotations

import ast
import itertools
import pathlib
from collections.abc import Callable
from typing import Any

import numpy as np
import pytest

import orpheus
from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.deck import MirrorDeck
from orpheus.geometry.domain import Domain
from orpheus.geometry.face import Face
from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition
from orpheus.mesh.factories import pwr_pin_2d
from orpheus.mesh.legacy_adapter import structured_of
from orpheus.mesh.mesher import Mesher
from orpheus.mesh.partition import CellEdges, CellsByCount
from orpheus.mesh.structured import Mesh2D, StructuredMesh
from tests._harness import meshes

pytestmark = pytest.mark.foundation

MODULE = pathlib.Path(meshes.__file__)
ORPHEUS_ROOT = pathlib.Path(orpheus.__file__).resolve().parent
REPO_ROOT = ORPHEUS_ROOT.parent
XMIN, XMAX, YMIN, YMAX, ZMIN, ZMAX = Face.all()


# -- the comparison, which raises -------------------------------------------------------------------------------------------------

def _bits(a: object) -> bytes:
    return np.ascontiguousarray(np.asarray(a)).tobytes()


def _require_true(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def _require_same(got: StructuredMesh, want: StructuredMesh, what: str) -> None:
    """Raise unless ``got`` equals ``want`` field by field (the arrays bit for bit, the roles in inventory order)."""
    _require_true(isinstance(got, StructuredMesh), f"{what}: a builder returns a StructuredMesh, got {type(got).__name__}")
    _require_true(got.shape == want.shape, f"{what}: shape {got.shape} != {want.shape}")
    for axis in range(want.ndim):
        for name in ("edges_along", "widths_along", "centres_along"):
            _require_true(_bits(getattr(got, name)(axis)) == _bits(getattr(want, name)(axis)), f"{what}: {name}({axis}) differs")
        _require_true(_bits(got.measures[axis]) == _bits(want.measures[axis]), f"{what}: measures[{axis}] differ")
    for name in ("volumes", "cell_materials", "region_ids"):
        _require_true(_bits(getattr(got, name)) == _bits(getattr(want, name)), f"{what}: {name} differ")
    _require_true(list(got.domain.roles.items()) == list(want.domain.roles.items()), f"{what}: roles {list(got.domain.roles.items())} != {list(want.domain.roles.items())}")
    _require_true(got.domain.materials == want.domain.materials, f"{what}: domain materials {got.domain.materials} != {want.domain.materials}")
    _require_true(got.domain == want.domain and got.cells == want.cells, f"{what}: the domain or the cells differ")
    _require_true(got.is_exact == want.is_exact, f"{what}: is_exact differs")


def _require_roles(mesh: StructuredMesh, given: dict[Face, object], what: str) -> None:
    """Raise unless the mesh's roles are exactly ``given`` (a face to its role)."""
    _require_true(dict(mesh.domain.roles) == given, f"{what}: roles {dict(mesh.domain.roles)} != the given {given}")


def _require_edges(mesh: StructuredMesh, axis: int, given: object, what: str) -> None:
    """Raise unless the FULL edge array of ``axis`` is bit for bit the hand-given array."""
    got, want = mesh.edges_along(axis), np.asarray(given, dtype=float)
    _require_true(_bits(got) == _bits(want), f"{what}: the edges of axis {axis} are {got!r}, not the given {want!r}")


def _require_ends(mesh: StructuredMesh, axis: int, lower: float, upper: float, cells: int, what: str) -> None:
    """Raise unless the axis has ``cells`` cells from ``lower`` to ``upper`` (the ends bit for bit)."""
    edges = mesh.edges_along(axis)
    _require_true(len(edges) == cells + 1 and edges[0] == lower and edges[-1] == upper, f"{what}: edges of axis {axis} are not {cells} cells from {lower!r} to {upper!r}: {edges!r}")


def _planted(check: Callable[[], None], what: str) -> None:
    """Raise unless ``check`` (a comparison of a builder against a changed argument) itself raises: the comparison reads the change as different."""
    try:
        check()
    except AssertionError:
        return
    raise AssertionError(f"{what}: the planted change was read as equal")


def _door(domain: Domain, rule: Any) -> StructuredMesh:
    """The hand spelling of a 1-D row: the production Mesher, then the interim door."""
    return structured_of(Mesher(domain).partition(rule).mesh)


def _differ(a: StructuredMesh, b: StructuredMesh) -> bool:
    try:
        _require_same(a, b, "differ")
    except AssertionError:
        return True
    return False


# -- the rows of the 1-D bodies ----------------------------------------------------------------------------------------------------

def test_homogeneous_slab_is_the_door_s_result() -> None:
    got = meshes.homogeneous_slab(2.7, 5, roles=(1, 2), material=4)
    want = _door(Domain.slab((0.0, 2.7), (4,), left=1, right=2), CellsByCount.uniform_width(5))
    _require_same(got, want, "homogeneous_slab")
    _require_ends(got, 0, 0.0, 2.7, 5, "homogeneous_slab")
    _require_roles(got, {XMIN: 1, XMAX: 2}, "homogeneous_slab")
    _require_true(set(got.cell_materials.tolist()) == {4} and got.cell_materials.shape == (5,), "homogeneous_slab: the cells are material 4")
    _planted(lambda: _require_same(meshes.homogeneous_slab(2.7, 5, roles=(2, 1), material=4), want, "swap"), "slab roles swapped")
    _planted(lambda: _require_same(meshes.homogeneous_slab(2.7, 5, roles=(1, 2), material=3), want, "material"), "slab material moved")
    _planted(lambda: _require_same(meshes.homogeneous_slab(2.7, 6, roles=(1, 2), material=4), want, "cells"), "slab one cell more")


def test_homogeneous_slab_from_an_offset_and_by_equal_volume() -> None:
    got = meshes.homogeneous_slab(1.9, CellsByCount.uniform_volume(4), lo=0.4)
    want = _door(Domain.slab((0.4, 0.4 + 1.9), (0,), left=0, right=0), CellsByCount.uniform_volume(4))
    _require_same(got, want, "homogeneous_slab(lo, volume)")
    _require_ends(got, 0, 0.4, 0.4 + 1.9, 4, "homogeneous_slab(lo)")


def test_a_cells_argument_is_a_count_or_the_production_rule_itself() -> None:
    given = np.array([0.0, 0.2, 0.7, 1.7, 2.1])  # an irregular grid: only the rule itself can say it
    got = meshes.homogeneous_slab(2.1, CellEdges(given))
    _require_edges(got, 0, given, "a CellEdges rule")
    _require_same(got, _door(Domain.slab((0.0, 2.1), (0,), left=0, right=0), CellEdges(given)), "a CellEdges rule")
    _require_edges(meshes.homogeneous_slab(2.1, 4), 0, np.linspace(0.0, 2.1, 5), "an int")  # an int is uniform width (the sugar)
    # one rule per layer, an int and a rule together
    layers = meshes.layered_slab((0.5, 1.0), (1, 2), (3, CellEdges(np.array([0.5, 0.6, 1.5]))))
    _require_edges(layers, 0, np.concatenate([np.linspace(0.0, 0.5, 4), [0.6, 1.5]]), "an int and a rule")
    _planted(lambda: _require_same(meshes.homogeneous_slab(2.1, 4), got, "rule"), "the irregular grid read as the even one")


@pytest.mark.parametrize("hollow", [False, True], ids=["solid", "hollow"])
@pytest.mark.parametrize("name", ["sphere", "cylinder"])
def test_a_homogeneous_body_is_the_door_s_result(name: str, hollow: bool) -> None:
    build = {"sphere": meshes.homogeneous_sphere, "cylinder": meshes.homogeneous_cylinder}[name]
    factory = {"sphere": Domain.sphere, "cylinder": Domain.cylinder}[name]
    inner, start = ((0.2, 4), 0.2) if hollow else ((0.0, None), 0.0)
    rule = CellsByCount.uniform_volume(4)
    got = build(1.3, rule, outer=3, inner=inner, material=5)
    want = _door(factory((start, 1.3), (5,), outer=3, inner=inner[1]), rule)
    _require_same(got, want, f"homogeneous_{name}")
    _require_ends(got, 0, start, 1.3, 4, f"homogeneous_{name}")
    # a solid body has the one outer face; the two ends of a hollow one carry two DISTINCT roles, so a swap is caught
    _require_roles(got, {XMAX: 3, XMIN: 4} if hollow else {XMAX: 3}, f"homogeneous_{name}")
    _require_true(set(got.cell_materials.tolist()) == {5}, f"homogeneous_{name}: the cells are material 5")
    _planted(lambda: _require_same(build(1.3, rule, outer=3, inner=inner, material=6), want, "material"), "body material moved")
    _planted(lambda: _require_same(build(1.3, 4, outer=3, inner=inner, material=5), want, "rule"), "equal volume read as equal width")
    if hollow:
        _planted(lambda: _require_same(build(1.3, rule, outer=4, inner=(0.2, 3), material=5), want, "swap"), "hollow roles swapped")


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
@pytest.mark.parametrize("name", ["sphere", "cylinder"])
def test_a_layered_body_is_the_door_s_result(name: str, hollow: bool) -> None:
    build = {"sphere": meshes.layered_sphere, "cylinder": meshes.layered_cylinder}[name]
    factory = {"sphere": Domain.sphere, "cylinder": Domain.cylinder}[name]
    inner, start = ((0.15, 8), 0.15) if hollow else ((0.0, None), 0.0)
    radii, materials, cells = (0.5, 1.4, 2.2), (1, 2, 0), (3, 2, 4)
    got = build(radii, materials, cells, outer=7, inner=inner)
    want = _door(factory((start, *radii), materials, outer=7, inner=inner[1]), tuple(CellsByCount.uniform_width(n) for n in cells))
    _require_same(got, want, f"layered_{name}")
    _require_roles(got, {XMAX: 7, XMIN: 8} if hollow else {XMAX: 7}, f"layered_{name}")
    _require_true(got.cell_materials.tolist() == [1, 1, 1, 2, 2, 0, 0, 0, 0], f"layered_{name}: cell materials {got.cell_materials.tolist()}")
    _planted(lambda: _require_same(build(radii, (1, 0, 2), cells, outer=7, inner=inner), want, "materials"), "layer materials permuted")
    _planted(lambda: _require_same(build(radii, materials, cells, outer=6, inner=inner), want, "outer"), "outer role moved")
    if hollow:
        _planted(lambda: _require_same(build(radii, materials, cells, outer=8, inner=(0.15, 7)), want, "swap"), "hollow roles swapped")
    # one cells argument for every layer
    _require_same(build(radii, materials, 3, outer=7, inner=inner), _door(factory((start, *radii), materials, outer=7, inner=inner[1]), CellsByCount.uniform_width(3)), f"layered_{name}, one count")


def test_the_pin_cells_are_the_door_s_result() -> None:
    got = meshes.pin_cell_concentric(CellsByCount.uniform_volume(3), r_fuel=0.8, pitch=3.3)
    want = _door(Domain.wigner_seitz_pin_cell(r_fuel=0.8, pitch=3.3), CellsByCount.uniform_volume(3))
    _require_same(got, want, "pin_cell_concentric")
    _require_true(got.cell_materials.tolist() == [2, 2, 2, 1, 1, 1, 0, 0, 0], f"pin_cell_concentric: cell materials {got.cell_materials.tolist()}")
    _require_roles(got, {XMAX: 0}, "pin_cell_concentric")
    _planted(lambda: _require_same(meshes.pin_cell_concentric(CellsByCount.uniform_volume(3), r_fuel=0.85, pitch=3.3), want, "radius"), "fuel radius moved")
    _planted(lambda: _require_same(meshes.pin_cell_concentric(3, r_fuel=0.8, pitch=3.3), want, "rule"), "equal volume read as equal width")
    half = meshes.pin_cell_slab(2, fuel_half=0.8)
    _require_same(half, _door(Domain.pwr_slab_half_cell(fuel_half=0.8), CellsByCount.uniform_width(2)), "pin_cell_slab")
    _require_true(half.cell_materials.tolist() == [2, 2, 1, 1, 0, 0], f"pin_cell_slab: cell materials {half.cell_materials.tolist()}")
    _require_true(all(isinstance(role, MirrorDeck) for role in half.domain.roles.values()) and set(half.domain.roles) == {XMIN, XMAX}, "pin_cell_slab: a mirror on each of the two faces")
    _planted(lambda: _require_same(meshes.pin_cell_slab((2, 3, 2), fuel_half=0.8), half, "counts"), "a count per region read as one count")
    _require_same(meshes.pin_cell_slab((2, 3, 2), fuel_half=0.8), _door(Domain.pwr_slab_half_cell(fuel_half=0.8), tuple(CellsByCount.uniform_width(n) for n in (2, 3, 2))), "pin_cell_slab, a count per region")


def test_mesh_of_is_the_mesher_on_the_domain_the_test_built() -> None:
    domain = Domain.slab((0.0, 0.9, 2.5), (7, 8), left=1, right=2)
    got = meshes.mesh_of(domain, 3)
    _require_same(got, _door(domain, CellsByCount.uniform_width(3)), "mesh_of")
    _require_true(got.domain == domain, "mesh_of: the mesh is over the domain the test built")
    _planted(lambda: _require_same(meshes.mesh_of(domain, 4), got, "cells"), "mesh_of one cell more")
    cyl = Domain.cylinder((0.0, 0.9, 2.5), (7, 8), outer=1)
    _require_same(meshes.mesh_of(cyl, CellsByCount.uniform_volume(3)), _door(cyl, CellsByCount.uniform_volume(3)), "mesh_of, a rule")
    _planted(lambda: _require_same(meshes.mesh_of(cyl, CellsByCount.uniform_volume(3)), meshes.mesh_of(cyl, 3), "rule"), "mesh_of: the rule of a curvilinear body")
    per_interval = meshes.mesh_of(domain, (2, CellEdges(np.array([0.9, 1.0, 2.5]))))
    _require_edges(per_interval, 0, np.array([0.0, 0.45, 0.9, 1.0, 2.5]), "mesh_of, one rule per interval")


# -- the rows of the boxes ---------------------------------------------------------------------------------------------------------

EDGES_X = np.array([0.0, 0.3, 0.9, 1.2, 2.0])  # four cells
EDGES_Y = np.array([0.0, 0.5, 1.1, 1.6])  # three cells: nx != ny
EDGES_Z = np.array([0.0, 1.0, 2.5])
FACES_2D = {XMIN: 1, XMAX: 2, YMIN: 3, YMAX: 4}  # four distinct roles


def _old_box(table: np.ndarray, roles: dict, coord: CoordSystem = CoordSystem.CARTESIAN) -> Mesh2D:
    """The OLD class on the same arguments: a route to the cells that does not run the production door of the cells."""
    return Mesh2D(EDGES_X, EDGES_Y, table, face_roles=roles, coord=coord)


def _require_the_old_class(mesh: StructuredMesh, old: Mesh2D, what: str) -> None:
    """Raise unless the mesh's fields are the OLD class's own (read off ``old``, not off its upgrade), bit for bit."""
    _require_true(_bits(mesh.edges_along(0)) == _bits(old.edges_x) and _bits(mesh.edges_along(1)) == _bits(old.edges_y), f"{what}: edges differ from the old mesh's")
    _require_true(_bits(mesh.centres_along(0)) == _bits(old.centers_x) and _bits(mesh.centres_along(1)) == _bits(old.centers_y), f"{what}: centres differ from the old mesh's")
    _require_true(_bits(mesh.widths_along(0)) == _bits(old.dx) and _bits(mesh.widths_along(1)) == _bits(old.dy), f"{what}: widths differ from the old mesh's")
    _require_true(_bits(mesh.volumes) == _bits(old.volumes), f"{what}: volumes differ from the old mesh's")
    _require_true(_bits(mesh.cell_materials) == _bits(old.mat_map), f"{what}: cell materials differ from the old mesh's mat_map")
    _require_true(list(mesh.domain.roles.items()) == list(old.face_roles.items()), f"{what}: roles differ from the old mesh's face_roles")


def test_a_box_is_the_old_mesh_on_the_same_arguments() -> None:
    got = meshes.box(EDGES_X, EDGES_Y, material=2, roles=FACES_2D)
    old = _old_box(np.full((4, 3), 2), FACES_2D)
    _require_same(got, structured_of(old), "box vs structured_of(Mesh2D)")
    _require_the_old_class(got, old, "box")
    _require_edges(got, 0, EDGES_X, "box")
    _require_edges(got, 1, EDGES_Y, "box")
    _require_roles(got, FACES_2D, "box")
    _require_true(set(got.cell_materials.ravel().tolist()) == {2} and got.cell_materials.shape == (4, 3), "box: every cell is material 2")
    _require_true(len(got.domain.materials) == 1, "box: a constant fill is a one-region domain")
    _planted(lambda: _require_same(meshes.box(EDGES_X, EDGES_Y, material=2, roles={XMIN: 2, XMAX: 1, YMIN: 3, YMAX: 4}), got, "swap"), "box x faces swapped")
    _planted(lambda: _require_same(meshes.box(EDGES_X, EDGES_Y, material=2, roles={XMIN: 1, XMAX: 2, YMIN: 4, YMAX: 3}), got, "swap"), "box y faces swapped")
    _planted(lambda: _require_same(meshes.box(EDGES_Y, EDGES_X, material=2, roles=FACES_2D), got, "transpose"), "box axes transposed")
    shifted = EDGES_X.copy()
    shifted[1:-1] *= 1.0 + 1.0e-9  # the interior edges moved by a part in a billion: the full array is compared
    _planted(lambda: _require_edges(meshes.box(shifted, EDGES_Y, material=2, roles=FACES_2D), 0, EDGES_X, "shifted"), "interior edges shifted")
    _planted(lambda: _require_the_old_class(meshes.box(shifted, EDGES_Y, material=2, roles=FACES_2D), old, "shifted"), "interior edges shifted, read off the old class")


def test_a_box_gives_one_role_to_every_face_unless_a_face_is_named() -> None:
    got = meshes.box(EDGES_X, EDGES_Y, role=9, roles={YMAX: 4})
    _require_roles(got, {XMIN: 9, XMAX: 9, YMIN: 9, YMAX: 4}, "box role")
    _require_the_old_class(got, _old_box(np.zeros((4, 3), dtype=int), {XMIN: 9, XMAX: 9, YMIN: 9, YMAX: 4}), "box role")


def test_a_cylindrical_box_has_the_inventory_of_the_rz_mesh() -> None:
    roles = {XMAX: 2, YMIN: 3, YMAX: 4}  # the axis r = 0 is interior and carries no role
    got = meshes.box(EDGES_X, EDGES_Y, roles=roles, coord=CoordSystem.CYLINDRICAL)
    _require_the_old_class(got, _old_box(np.zeros((4, 3), dtype=int), roles, CoordSystem.CYLINDRICAL), "cylindrical box")
    _require_roles(got, roles, "cylindrical box")


def test_a_box_with_a_cell_table_is_the_old_mesh_on_the_same_arguments() -> None:
    table = np.arange(12).reshape(4, 3) % 5 + (np.arange(12).reshape(4, 3) // 7)  # a table that is not its own transpose, with repeats
    got = meshes.box_with_cell_table(table, EDGES_X, EDGES_Y, roles=FACES_2D)
    old = _old_box(table, FACES_2D)
    _require_same(got, structured_of(old), "box_with_cell_table vs structured_of(Mesh2D)")
    _require_the_old_class(got, old, "box_with_cell_table")
    _require_edges(got, 0, EDGES_X, "box_with_cell_table")
    _require_edges(got, 1, EDGES_Y, "box_with_cell_table")
    _require_true(_bits(got.cell_materials) == _bits(table), "box_with_cell_table: the cell materials are the table")
    _require_roles(got, FACES_2D, "box_with_cell_table")
    swapped = table.copy()
    swapped[0, 0], swapped[3, 2] = swapped[3, 2], swapped[0, 0]
    _planted(lambda: _require_same(meshes.box_with_cell_table(swapped, EDGES_X, EDGES_Y, roles=FACES_2D), got, "table"), "two cells of the table exchanged")
    cylindrical = meshes.box_with_cell_table(table, EDGES_X, EDGES_Y, roles={XMAX: 2, YMIN: 3, YMAX: 4}, coord=CoordSystem.CYLINDRICAL)
    _require_the_old_class(cylindrical, _old_box(table, {XMAX: 2, YMIN: 3, YMAX: 4}, CoordSystem.CYLINDRICAL), "cylindrical box_with_cell_table")


def test_a_free_colouring_has_one_region_per_cell_and_a_product_of_cuts_is_that_product() -> None:
    free = meshes.box_with_cell_table(np.arange(12).reshape(4, 3), EDGES_X, EDGES_Y)
    _require_true(len(free.domain.materials) == 12, f"a free colouring: one region per cell, got {len(free.domain.materials)}")
    product = meshes.box_with_cell_table(np.add.outer(np.array([0, 0, 1, 1]), np.array([0, 5, 5])), EDGES_X, EDGES_Y)
    _require_true(len(product.domain.materials) == 4, f"a product of cuts (x cut once, y cut once): four regions, got {len(product.domain.materials)}")


def test_a_box_of_three_axes_is_the_door_s_result_and_the_hand_given_edges() -> None:
    roles = {XMIN: 1, XMAX: 2, YMIN: 3, YMAX: 4, ZMIN: 5, ZMAX: 6}
    got = meshes.box(EDGES_X, EDGES_Y, EDGES_Z, material=3, roles=roles)
    _require_true(got.ndim == 3 and got.shape == (4, 3, 2), f"a box of three edge arrays has three axes, got {got.shape}")
    for axis, e in enumerate((EDGES_X, EDGES_Y, EDGES_Z)):
        _require_edges(got, axis, e, "box of three axes")
    _require_roles(got, roles, "box of three axes")
    _require_true(set(got.cell_materials.ravel().tolist()) == {3}, "box of three axes: every cell is material 3")
    widths = [np.diff(e) for e in (EDGES_X, EDGES_Y, EDGES_Z)]
    np.testing.assert_allclose(got.volumes, widths[0][:, None, None] * widths[1][None, :, None] * widths[2][None, None, :], rtol=1e-14)
    cells = RegionPartition(
        (LevelCuts(Level.axis(0), (0.3, 0.9, 1.2), Bounded(0.0), Bounded(2.0)), LevelCuts(Level.axis(1), (0.5, 1.1), Bounded(0.0), Bounded(1.6)), LevelCuts(Level.axis(2), (1.0,), Bounded(0.0), Bounded(2.5))),
        Box((0.0, 0.0, 0.0), (2.0, 1.6, 2.5)),
    )
    _require_true(got.cells == cells, "the cells of a box of three axes are the hand-spelled product (literal cuts and ends)")
    _planted(lambda: _require_roles(meshes.box(EDGES_X, EDGES_Y, EDGES_Z, material=3, roles={**roles, ZMIN: 6, ZMAX: 5}), roles, "swap"), "z faces swapped")


def test_the_door_of_the_cells_of_a_box() -> None:
    cells = RegionPartition.of_edges((EDGES_X, EDGES_Y))
    by_hand = RegionPartition(
        (LevelCuts(Level.axis(0), (0.3, 0.9, 1.2), Bounded(0.0), Bounded(2.0)), LevelCuts(Level.axis(1), (0.5, 1.1), Bounded(0.0), Bounded(1.6))), Box((0.0, 0.0), (2.0, 1.6)),
    )
    _require_true(cells == by_hand, "RegionPartition.of_edges is the product spelled with literal cuts and ends")
    _require_true(cells.shape == (4, 3), f"the cells number (4, 3), got {cells.shape}")
    shifted = RegionPartition.of_edges((EDGES_X * (1.0 + 1.0e-9) - 0.0 * EDGES_X, EDGES_Y))
    _planted(lambda: _require_true(shifted == by_hand, "shifted"), "an edge array scaled by a part in a billion")
    for bad, fragment in (
        ((), "at least one axis"), (5.0, "sequence of one array per axis"), (([0.0],), "at least two edges"), ((EDGES_X, [0.0, 0.0]), "of_edges: the edges of axis 1 are strictly increasing"),
        (([0.0, np.nan],), "finite real numbers"), (([0.0, 1.0, 0.5],), "of_edges: the edges of axis 0 are strictly increasing"), ((2.0,), "finite real numbers|one-dimensional"),
    ):
        with pytest.raises(ValueError, match=fragment):
            RegionPartition.of_edges(bad)


def test_the_pin_cell_in_2d_is_the_door_s_result() -> None:
    got = meshes.pin_cell_2d(role=MirrorDeck(), n_cells=6, pitch=3.6)
    want = structured_of(pwr_pin_2d(n_cells=6, pitch=3.6, role=MirrorDeck()))
    _require_same(got, want, "pin_cell_2d")
    table = got.cell_materials
    _require_true(table.shape == (6, 6) and table[0, 0] == 0 and table[3, 3] == 2, f"pin_cell_2d: coolant at the corner, fuel at the centre; got {table[0, 0]} and {table[3, 3]}")
    _require_true(set(got.domain.roles) == {XMIN, XMAX, YMIN, YMAX} and all(isinstance(r, MirrorDeck) for r in got.domain.roles.values()), "pin_cell_2d: a mirror on each of the four faces")
    _planted(lambda: _require_same(meshes.pin_cell_2d(role=MirrorDeck(), n_cells=6, pitch=3.5), want, "pitch"), "pin pitch moved")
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
    other = {0: get_mixture("B", "2g"), 1: get_mixture("A", "2g")}
    _require_true(not np.array_equal(meshes.material_mesh(mesh, other).sigma_t_cell, carrier.sigma_t_cell), "material_mesh: the materials argument reaches the carrier")
    cell_ids = np.asarray(mesh.cell_materials).ravel()
    for cell, material in enumerate(cell_ids):
        np.testing.assert_array_equal(carrier.sigma_t_cell[:, cell], np.asarray(mixtures[int(material)].SigT), err_msg=f"material_mesh: cell {cell} carries the total cross section of its own material {int(material)}")
    given = 2.0 * carrier.sigma_t_cell
    _require_true(np.array_equal(meshes.material_mesh(mesh, mixtures, sigma_t_cell=given).sigma_t_cell, given), "material_mesh: sigma_t_cell reaches the carrier")
    with pytest.raises(TypeError, match="material_mesh: mesh is a StructuredMesh"):
        meshes.material_mesh(object(), mixtures)  # type: ignore[arg-type]


# -- the defaults, read -------------------------------------------------------------------------------------------------------------

def test_the_defaults_are_what_the_builders_return_when_an_argument_is_not_given() -> None:
    slab = meshes.homogeneous_slab(1.7, 3)
    _require_roles(slab, {XMIN: 0, XMAX: 0}, "homogeneous_slab, default roles")
    _require_true(set(slab.cell_materials.tolist()) == {0}, "homogeneous_slab: the default material is 0")
    _require_ends(slab, 0, 0.0, 1.7, 3, "homogeneous_slab: lo defaults to 0.0")
    layers = meshes.layered_slab((0.6, 1.1), (4, 5), 2)
    _require_roles(layers, {XMIN: 0, XMAX: 0}, "layered_slab, default roles")
    _require_ends(layers, 0, 0.0, 0.6 + 1.1, 4, "layered_slab: lo defaults to 0.0")
    for build in (meshes.homogeneous_sphere, meshes.homogeneous_cylinder):
        body = build(1.7, 3)
        _require_roles(body, {XMAX: 0}, f"{build.__name__}, default outer, solid")
        _require_true(set(body.cell_materials.tolist()) == {0}, f"{build.__name__}: the default material is 0")
        _require_ends(body, 0, 0.0, 1.7, 3, f"{build.__name__}: the solid body starts at the centre")
    for build in (meshes.layered_sphere, meshes.layered_cylinder):
        body = build((0.6, 1.7), (4, 5), 2)
        _require_roles(body, {XMAX: 0}, f"{build.__name__}, default outer, solid")
        _require_ends(body, 0, 0.0, 1.7, 4, f"{build.__name__}: the solid body starts at the centre")
    plain = meshes.box(EDGES_X, EDGES_Y)
    _require_roles(plain, {XMIN: 0, XMAX: 0, YMIN: 0, YMAX: 0}, "box, default role")
    _require_true(set(plain.cell_materials.ravel().tolist()) == {0}, "box: the default material is 0")
    _require_true(plain.domain.quotient == meshes.box(EDGES_X, EDGES_Y, coord=CoordSystem.CARTESIAN).domain.quotient and len(plain.domain.roles) == 4, "box: the default word is Cartesian (four faces)")
    tabled = meshes.box_with_cell_table(np.zeros((4, 3), dtype=int), EDGES_X, EDGES_Y)
    _require_roles(tabled, {XMIN: 0, XMAX: 0, YMIN: 0, YMAX: 0}, "box_with_cell_table, default role and Cartesian word")


# -- every argument is witnessed ---------------------------------------------------------------------------------------------------

_B = meshes
_RULE_V = CellsByCount.uniform_volume(4)
_GRID_SLAB = CellEdges(np.array([0.25, 0.5, 1.0, 1.5, 0.25 + 1.9]))  # the slab of _SLAB, cut irregularly
_GRID = CellEdges(np.array([0.0, 0.1, 0.4, 1.0, 1.9]))
_DOM = Domain.cylinder((0.0, 0.9, 2.5), (7, 8), outer=1)
_DOM2 = Domain.cylinder((0.0, 0.9, 2.7), (7, 8), outer=1)
_TABLE = np.arange(12).reshape(4, 3) % 4


def _sphere(**kw: Any) -> Callable[..., StructuredMesh]:
    return lambda v: _B.homogeneous_sphere(**{"radius": 1.3, "cells": 4, **kw, **v})


def _cylinder(**kw: Any) -> Callable[..., StructuredMesh]:
    return lambda v: _B.homogeneous_cylinder(**{"radius": 1.3, "cells": 4, **kw, **v})


def _call(fn: Callable[..., StructuredMesh], base: dict[str, Any]) -> Callable[[dict[str, Any]], StructuredMesh]:
    return lambda v: fn(**{**base, **v})


_SLAB = _call(_B.homogeneous_slab, {"width": 1.9, "cells": 4, "roles": (1, 2), "material": 3, "lo": 0.25})
_LSLAB = _call(_B.layered_slab, {"thicknesses": (0.5, 1.1), "materials": (3, 1), "cells": (2, 3), "roles": (1, 2), "lo": 0.25})
_HSPH = _call(_B.homogeneous_sphere, {"radius": 1.3, "cells": 4, "outer": 3, "inner": (0.2, 4), "material": 5})
_HCYL = _call(_B.homogeneous_cylinder, {"radius": 1.3, "cells": 4, "outer": 3, "inner": (0.2, 4), "material": 5})
_LSPH = _call(_B.layered_sphere, {"radii": (0.5, 1.4), "materials": (1, 2), "cells": (2, 3), "outer": 3, "inner": (0.2, 4)})
_LCYL = _call(_B.layered_cylinder, {"radii": (0.5, 1.4), "materials": (1, 2), "cells": (2, 3), "outer": 3, "inner": (0.2, 4)})
_PINC = _call(_B.pin_cell_concentric, {"cells": 3, "r_fuel": 0.8, "r_clad": 1.0, "pitch": 3.3})
_PINS = _call(_B.pin_cell_slab, {"cells": 2, "fuel_half": 0.8, "clad_thick": 0.3, "cool_thick": 0.6})
_MESHOF = _call(_B.mesh_of, {"domain": _DOM, "cells": 3})
_BOX = _call(lambda **kw: _B.box(*kw.pop("edges"), **kw), {"edges": (EDGES_X, EDGES_Y), "material": 2, "role": 7, "roles": {YMAX: 4}, "coord": CoordSystem.CARTESIAN})
_TAB = _call(lambda **kw: _B.box_with_cell_table(kw.pop("table"), *kw.pop("edges"), **kw), {"table": _TABLE, "edges": (EDGES_X, EDGES_Y), "role": 7, "roles": {YMAX: 4}, "coord": CoordSystem.CARTESIAN})
_PIN2 = _call(_B.pin_cell_2d, {"role": 5, "n_cells": 6, "pitch": 3.6})

#: (builder, argument, a change of it that must change the mesh). A builder that ignores the argument reddens its row.
WITNESSES: list[tuple[str, Callable[[dict[str, Any]], StructuredMesh], dict[str, Any]]] = [
    ("homogeneous_slab width", _SLAB, {"width": 2.1}), ("homogeneous_slab cells (a count)", _SLAB, {"cells": 5}), ("homogeneous_slab cells (a rule)", _SLAB, {"cells": _GRID_SLAB}),
    ("homogeneous_slab roles", _SLAB, {"roles": (2, 1)}), ("homogeneous_slab material", _SLAB, {"material": 4}), ("homogeneous_slab lo", _SLAB, {"lo": 0.5}),
    ("layered_slab thicknesses", _LSLAB, {"thicknesses": (0.5, 1.2)}), ("layered_slab materials", _LSLAB, {"materials": (1, 3)}), ("layered_slab cells (counts)", _LSLAB, {"cells": (3, 2)}),
    ("layered_slab cells (one rule for all)", _LSLAB, {"cells": 3}), ("layered_slab roles", _LSLAB, {"roles": (2, 1)}), ("layered_slab lo", _LSLAB, {"lo": 0.5}),
    ("homogeneous_sphere radius", _HSPH, {"radius": 1.4}), ("homogeneous_sphere cells (a count)", _HSPH, {"cells": 5}), ("homogeneous_sphere cells (a rule)", _HSPH, {"cells": _RULE_V}),
    ("homogeneous_sphere outer", _HSPH, {"outer": 6}), ("homogeneous_sphere inner role", _HSPH, {"inner": (0.2, 6)}), ("homogeneous_sphere inner radius", _HSPH, {"inner": (0.3, 4)}),
    ("homogeneous_sphere material", _HSPH, {"material": 6}),
    ("homogeneous_cylinder radius", _HCYL, {"radius": 1.4}), ("homogeneous_cylinder cells (a count)", _HCYL, {"cells": 5}), ("homogeneous_cylinder cells (a rule)", _HCYL, {"cells": _RULE_V}),
    ("homogeneous_cylinder outer", _HCYL, {"outer": 6}), ("homogeneous_cylinder inner role", _HCYL, {"inner": (0.2, 6)}), ("homogeneous_cylinder inner radius", _HCYL, {"inner": (0.3, 4)}),
    ("homogeneous_cylinder material", _HCYL, {"material": 6}),
    ("layered_sphere radii", _LSPH, {"radii": (0.5, 1.5)}), ("layered_sphere materials", _LSPH, {"materials": (2, 1)}), ("layered_sphere cells (counts)", _LSPH, {"cells": (3, 2)}),
    ("layered_sphere cells (a rule)", _LSPH, {"cells": _RULE_V}), ("layered_sphere outer", _LSPH, {"outer": 6}), ("layered_sphere inner role", _LSPH, {"inner": (0.2, 6)}),
    ("layered_sphere inner radius", _LSPH, {"inner": (0.3, 4)}),
    ("layered_cylinder radii", _LCYL, {"radii": (0.5, 1.5)}), ("layered_cylinder materials", _LCYL, {"materials": (2, 1)}), ("layered_cylinder cells (counts)", _LCYL, {"cells": (3, 2)}),
    ("layered_cylinder cells (a rule)", _LCYL, {"cells": _RULE_V}), ("layered_cylinder outer", _LCYL, {"outer": 6}), ("layered_cylinder inner role", _LCYL, {"inner": (0.2, 6)}),
    ("layered_cylinder inner radius", _LCYL, {"inner": (0.3, 4)}),
    ("pin_cell_concentric cells (a count)", _PINC, {"cells": 4}), ("pin_cell_concentric cells (a rule)", _PINC, {"cells": CellsByCount.uniform_volume(3)}),
    ("pin_cell_concentric r_fuel", _PINC, {"r_fuel": 0.85}), ("pin_cell_concentric r_clad", _PINC, {"r_clad": 1.05}), ("pin_cell_concentric pitch", _PINC, {"pitch": 3.4}),
    ("pin_cell_slab cells (a count)", _PINS, {"cells": 3}), ("pin_cell_slab cells (counts per region)", _PINS, {"cells": (2, 3, 2)}),
    ("pin_cell_slab fuel_half", _PINS, {"fuel_half": 0.85}), ("pin_cell_slab clad_thick", _PINS, {"clad_thick": 0.35}), ("pin_cell_slab cool_thick", _PINS, {"cool_thick": 0.65}),
    ("mesh_of domain", _MESHOF, {"domain": _DOM2}), ("mesh_of cells (a count)", _MESHOF, {"cells": 4}), ("mesh_of cells (a rule)", _MESHOF, {"cells": _RULE_V}),
    ("mesh_of cells (one per interval)", _MESHOF, {"cells": (2, 3)}),
    ("box edges (x)", _BOX, {"edges": (EDGES_X * 1.1, EDGES_Y)}), ("box edges (y)", _BOX, {"edges": (EDGES_X, EDGES_Y * 1.1)}), ("box an extra axis", _BOX, {"edges": (EDGES_X, EDGES_Y, EDGES_Z), "roles": {}}),
    ("box material", _BOX, {"material": 3}), ("box role", _BOX, {"role": 8}), ("box roles", _BOX, {"roles": {YMAX: 5}}), ("box coord", _BOX, {"coord": CoordSystem.CYLINDRICAL, "roles": {YMAX: 4}}),
    ("box_with_cell_table table", _TAB, {"table": (_TABLE + 1) % 4}), ("box_with_cell_table edges (x)", _TAB, {"edges": (EDGES_X * 1.1, EDGES_Y)}),
    ("box_with_cell_table edges (y)", _TAB, {"edges": (EDGES_X, EDGES_Y * 1.1)}), ("box_with_cell_table role", _TAB, {"role": 8}), ("box_with_cell_table roles", _TAB, {"roles": {YMAX: 5}}),
    ("box_with_cell_table coord", _TAB, {"coord": CoordSystem.CYLINDRICAL, "roles": {YMAX: 4}}),
    ("pin_cell_2d role", _PIN2, {"role": 6}), ("pin_cell_2d n_cells", _PIN2, {"n_cells": 8}), ("pin_cell_2d pitch", _PIN2, {"pitch": 3.5}),
    ("pin_cell_2d radii", _PIN2, {"radii": [1.2, 1.5]}), ("pin_cell_2d mat_ids", _PIN2, {"mat_ids": [3, 1, 0]}),
]


@pytest.mark.parametrize(("label", "build", "change"), WITNESSES, ids=[w[0] for w in WITNESSES])
def test_every_argument_is_witnessed(label: str, build: Callable[[dict[str, Any]], StructuredMesh], change: dict[str, Any]) -> None:
    """The builder, called with the argument changed, returns another mesh: a builder that ignores the argument returns the same one and this row is red."""
    _require_true(_differ(build({}), build(change)), f"{label}: changing the argument did not change the mesh (the argument is ignored)")


def _labels_witness(label: str, builder: str, parameter: str) -> bool:
    """A witness label is ``<builder> <parameter> [qualifier]``; it witnesses a parameter by the WHOLE token (the label of ``roles`` does not witness ``role``)."""
    token = label.split()
    return token[:2] == [builder, parameter]


def test_a_label_witnesses_only_its_own_whole_parameter_token() -> None:
    """CONTROL of the coverage row: with the witnesses of ``role`` deleted and those of ``roles`` kept, ``role`` is reported missing (a prefix match read it as witnessed)."""
    kept = ["box roles", "box material", "box_with_cell_table role (default)"]
    _require_true(not any(_labels_witness(label, "box", "role") for label in kept), "the label of roles witnessed role")
    _require_true(any(_labels_witness(label, "box", "roles") for label in kept), "a label does not witness its own parameter")
    _require_true(_labels_witness("layered_slab cells (counts)", "layered_slab", "cells"), "a qualified label does not witness its parameter")
    real = [w[0] for w in WITNESSES]
    without = [label for label in real if not _labels_witness(label, "box", "role")]
    _require_true(len(without) == len(real) - 1 and not any(_labels_witness(label, "box", "role") for label in without), "the real table has one witness of box.role and the control removes it")


def test_the_witnesses_cover_every_argument_of_every_builder() -> None:
    """Every named parameter of every exported builder (and the keyword of a ``**physical``) is a witness label, so a new argument without a witness reddens here."""
    import inspect

    named = [w[0] for w in WITNESSES]
    missing = []
    for name in meshes.__all__:
        if name == "material_mesh":  # its own row: the materials and sigma_t_cell reach the carrier
            continue
        for parameter in inspect.signature(getattr(meshes, name)).parameters.values():
            if parameter.kind is parameter.VAR_KEYWORD:  # the physical keywords of a pin cell are witnessed by name
                continue
            if not any(_labels_witness(label, name, parameter.name) for label in named):
                missing.append(f"{name}.{parameter.name}")
    _require_true(not missing, f"arguments with no witness row: {missing}")


# -- refusals ----------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize(
    ("call", "error", "fragment"),
    [
        (lambda: meshes.homogeneous_slab(-1.0, 3), ValueError, "thicknesses"),
        (lambda: meshes.homogeneous_slab(1.0, 3, roles=(0, 0, 0)), ValueError, "layered_slab: roles is a pair"),
        (lambda: meshes.homogeneous_slab(1.0, 3, roles=5), TypeError, "roles is a sequence"),
        (lambda: meshes.homogeneous_slab(1.0, True), TypeError, "cells is a cell count"),
        (lambda: meshes.homogeneous_slab(1.0, 2.5), TypeError, "cells is a sequence"),
        (lambda: meshes.layered_slab((1.0, 1.0), (0, 1), "ab"), TypeError, "cells is a cell count|is a sequence"),
        (lambda: meshes.layered_sphere((1.0,), (0,), 2, inner=(0.3,)), ValueError, "inner is the pair"),
        (lambda: meshes.layered_sphere((1.0,), (0,), 2, inner=(0.3, None)), ValueError, "inner = .0.3, None. is a hollow body with no role"),
        (lambda: meshes.layered_cylinder((1.0,), (0,), 2, inner=(0.0, 5)), ValueError, "inner = .0.0, 5. gives a role to the centre"),
        (lambda: meshes.layered_cylinder((1.0,), (0,), 2, inner=0.3), TypeError, "inner is a sequence"),
        (lambda: meshes.box(EDGES_X, EDGES_Y, roles={ZMAX: 1}), ValueError, "not faces of this box"),
        (lambda: meshes.box(EDGES_X, EDGES_Y, roles=[(XMIN, 1)]), TypeError, "roles maps a Face to its role"),
        (lambda: meshes.box([0.0], EDGES_Y), ValueError, "at least two edges"),
        (lambda: meshes.box(), ValueError, "at least one axis"),
        (lambda: meshes.box(EDGES_X, EDGES_Y, EDGES_Z, EDGES_X), ValueError, "at most 3 axes"),
        (lambda: meshes.box_with_cell_table(np.zeros((2, 2), dtype=int), EDGES_X, EDGES_Y), ValueError, "cell table has shape"),
        (lambda: meshes.mesh_of("slab", 3), TypeError, "mesh_of: domain is a Domain"),
    ],
)
def test_a_builder_refuses_a_malformed_argument_by_name(call: Callable[[], object], error: type[Exception], fragment: str) -> None:
    with pytest.raises(error, match=fragment):
        call()


# -- the source ---------------------------------------------------------------------------------------------------------------------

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


def cells_of_a_box_definitions(source: str) -> list[str]:
    """The functions of ``source`` that spell "the cells of a box at given edges": a call ``LevelCuts(Level.axis(..), <cuts that are not a literal>, Bounded(..), Bounded(..))`` together with a ``Box(..)`` call."""
    tree = ast.parse(source)
    found = []
    for function in (n for n in ast.walk(tree) if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))):
        calls = [n for n in ast.walk(function) if isinstance(n, ast.Call)]
        named = lambda c, label: (isinstance(c.func, ast.Name) and c.func.id == label) or (isinstance(c.func, ast.Attribute) and c.func.attr == label)  # noqa: E731
        has_box = any(named(c, "Box") for c in calls)
        for c in calls:
            if named(c, "LevelCuts") and len(c.args) == 4 and isinstance(c.args[0], ast.Call) and named(c.args[0], "axis") and all(isinstance(e, ast.Call) and named(e, "Bounded") for e in c.args[2:]):
                literal = isinstance(c.args[1], (ast.Tuple, ast.List)) and all(isinstance(e, ast.Constant) for e in c.args[1].elts)
                if has_box and not literal:
                    found.append(function.name)
                    break
    return found


_OLD_COPY = '''
def _cells_of(edges):
    box = Box(tuple(float(e[0]) for e in edges), tuple(float(e[-1]) for e in edges))
    return RegionPartition(tuple(LevelCuts(Level.axis(a), tuple(float(x) for x in e[1:-1]), Bounded(float(e[0])), Bounded(float(e[-1]))) for a, e in enumerate(edges)), box)
'''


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


def box_compositions(source: str) -> list[str]:
    """The functions of ``source`` that spell "the mesh of a cell table": one body that calls ``Domain.carrying(..)`` and ``StructuredMesh.over(..)`` (or ``cls.over(..)``) together."""
    tree = ast.parse(source)
    found = []
    for function in (n for n in ast.walk(tree) if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))):
        calls = [n for n in ast.walk(function) if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)]
        door = any(c.func.attr == "carrying" and isinstance(c.func.value, ast.Name) and c.func.value.id == "Domain" for c in calls)
        placed = any(c.func.attr == "over" and isinstance(c.func.value, ast.Name) and c.func.value.id in {"StructuredMesh", "cls"} for c in calls)
        if door and placed:
            found.append(function.name)
    return found


_OLD_COMPOSITION = '''
def _structured_box_2d(edges_x, edges_y, cell_materials):
    cells = RegionPartition.of_edges((edges_x, edges_y))
    domain = Domain.carrying(orbit_space_of(CoordSystem.CARTESIAN, 2), cells, cell_materials, FACES)
    return StructuredMesh.over(domain, cells)
'''


def test_the_cells_of_a_box_are_spelled_in_one_definition() -> None:
    """The population: every ``.py`` of ``orpheus/`` (``domain._interval_parts`` was a second spelling of the one-axis case, R84; the MMS harness of ``orpheus/derivations`` held a third spelling of the composition, R100), ``tests/_harness``,
    ``tests/gates/mesh`` and ``tests/gates/tools``. Two things are spelled once each: the cells of a box (``RegionPartition.of_edges``) and the mesh of a cell table (``StructuredMesh.carrying``)."""
    files = [
        *sorted(ORPHEUS_ROOT.rglob("*.py")),
        *sorted((REPO_ROOT / "tests" / "_harness").glob("*.py")), *sorted((REPO_ROOT / "tests" / "gates" / "mesh").glob("*.py")), *sorted((REPO_ROOT / "tests" / "gates" / "tools").glob("*.py")),
    ]
    _require_true(len(files) > 200, f"the population is {len(files)} files")
    _require_true(any(f.name == "sn.py" and "mms" in f.parts for f in files), "the population does not hold the MMS harness of orpheus/derivations")
    found = {(f.relative_to(REPO_ROOT).as_posix(), name) for f in files for name in cells_of_a_box_definitions(f.read_text())}
    _require_true(found == {("orpheus/geometry/region_partition.py", "of_edges")}, f"the cells of a box are spelled in {sorted(found)}, not in RegionPartition.of_edges alone")
    composed = {(f.relative_to(REPO_ROOT).as_posix(), name) for f in files for name in box_compositions(f.read_text())}
    _require_true(composed == {("orpheus/mesh/structured.py", "carrying")}, f"the mesh of a cell table is composed in {sorted(composed)}, not in StructuredMesh.carrying alone")
    # the readers find a planted second copy (the text of the copy the adapter and this harness held), and the doors themselves
    _require_true(cells_of_a_box_definitions(_OLD_COPY) == ["_cells_of"], "the reader missed the planted second copy")
    _require_true(cells_of_a_box_definitions((ORPHEUS_ROOT / "geometry" / "region_partition.py").read_text()) == ["of_edges"], "the reader missed the door")
    _require_true(box_compositions(_OLD_COMPOSITION) == ["_structured_box_2d"], "the reader missed the planted third spelling of the composition")
    _require_true(box_compositions((ORPHEUS_ROOT / "mesh" / "structured.py").read_text()) == ["carrying"], "the reader missed the composition door")


def test_every_public_builder_returns_a_structured_mesh() -> None:
    """The module's own claim, read on one call of each: it returns the new class today and after step 3."""
    built = [
        meshes.homogeneous_slab(1.7, 2), meshes.homogeneous_sphere(1.7, 2), meshes.homogeneous_cylinder(1.7, 2),
        meshes.layered_slab((0.6, 1.1), (0, 1), (2, 2)), meshes.layered_sphere((0.6, 1.1), (0, 1), (2, 2)), meshes.layered_cylinder((0.6, 1.1), (0, 1), (2, 2)),
        meshes.pin_cell_concentric(2), meshes.pin_cell_slab(2), meshes.mesh_of(Domain.slab((0.0, 1.0), (0,), left=0, right=0), 2),
        meshes.box(EDGES_X, EDGES_Y), meshes.box_with_cell_table(np.zeros((4, 3), dtype=int), EDGES_X, EDGES_Y), meshes.pin_cell_2d(role=0),
    ]
    not_structured = [type(m).__name__ for m in built if not isinstance(m, StructuredMesh)]
    _require_true(not not_structured, f"builders that return another class: {not_structured}")
    _require_true(len(built) == len(meshes.__all__) - 1, f"{len(built)} builders called, {len(meshes.__all__) - 1} mesh builders exported")
