"""U9b step 1, the door: ``structured_of`` and ``Domain.carrying``.

The fidelity of the door is read on populations: the Mesher's meshes of the three bodies (equal-volume and equal-width rules, so the stored measures are not the
integrated ones), a ``Mesh1D`` with two adjacent regions of one material, a ``Mesh2D`` filled with one material, cut by a product and coloured freely, and an axis
tuple with its cell table. On each the upgraded mesh's edges, volumes (bit for bit), cell materials, ordered face roles and ``is_exact`` equal the old mesh's.
The comparison is hand-checked by a planted control: one volume off by one ulp is read as different.
"""

from __future__ import annotations

import numpy as np
import pytest

pytestmark = pytest.mark.foundation


def _same_bits(a: np.ndarray, b: np.ndarray) -> bool:
    a, b = np.asarray(a), np.asarray(b)
    return a.shape == b.shape and a.tobytes() == b.tobytes()


def _differences(old, new) -> list[str]:
    """The rows on which the upgraded mesh ``new`` differs from the old mesh ``old`` (empty: the door is faithful)."""
    from orpheus.mesh.structured import Mesh1D

    d = new.ndim
    names = []
    if isinstance(old, Mesh1D):
        old_edges, old_materials = (np.asarray(old.edges),), np.asarray(old.mat_ids)
    else:
        old_edges, old_materials = (np.asarray(old.edges_x), np.asarray(old.edges_y)), np.asarray(old.mat_map)
    if any(not _same_bits(old_edges[a], new.edges_along(a)) for a in range(d)):
        names.append("edges")
    if not _same_bits(np.asarray(old.volumes), new.volumes):
        names.append("volumes")
    if not np.array_equal(old_materials, new.cell_materials):
        names.append("cell_materials")
    if list(old.face_roles.items()) != list(new.domain.roles.items()):
        names.append("roles")
    if not new.is_exact:
        names.append("is_exact")
    return names


def _mesher_meshes():
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.geometry.domain import Domain
    from orpheus.geometry.face import Face
    from orpheus.mesh.mesher import Mesher
    from orpheus.mesh.partition import CellsByCount

    slab = Domain.interval(CoordSystem.CARTESIAN, [0.0, 0.7, 1.3, 2.0], [0, 1, 0], {Face(0, -1): MirrorDeck(), Face(0, +1): 3})
    cylinder = Domain.interval(CoordSystem.CYLINDRICAL, [0.0, 0.4, 1.1, 1.7], [2, 0, 1], {Face(0, +1): 1})
    hollow = Domain.interval(CoordSystem.CYLINDRICAL, [0.3, 0.9, 1.7], [0, 1], {Face(0, -1): 2, Face(0, +1): 1})
    sphere = Domain.interval(CoordSystem.SPHERICAL, [0.0, 1.0, 1.9], [0, 1], {Face(0, +1): 1})
    out = []
    for domain in (slab, cylinder, hollow, sphere):
        for rule in (CellsByCount.uniform_volume(3), CellsByCount.uniform_width(4)):
            out.append(Mesher(domain).partition(rule).mesh)
    return out


def _two_regions_of_one_material():
    """A slab whose two adjacent regions carry one material: the door must keep two regions (a regionwise table indexes regions)."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.geometry.face import Face
    from orpheus.mesh.structured import Mesh1D

    edges = np.array([0.0, 0.5, 1.0, 1.5, 2.0])
    return Mesh1D(
        CoordSystem.CARTESIAN, edges, np.diff(edges), np.array([0, 0, 1, 1]), (3, 3),
        {Face(0, -1): MirrorDeck(), Face(0, +1): MirrorDeck()},
    )


def _mesh2d(table: np.ndarray):
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.geometry.face import Face
    from orpheus.mesh.structured import Mesh2D

    ex, ey = np.array([0.0, 0.4, 1.0, 1.7]), np.array([0.0, 0.5, 1.5])
    roles = {Face(0, -1): MirrorDeck(), Face(0, +1): 1, Face(1, -1): 2, Face(1, +1): MirrorDeck()}
    return Mesh2D(ex, ey, table, face_roles=roles)


_TABLES = {
    "constant": np.full((3, 2), 4),
    "product of cuts": np.array([[0, 1], [0, 1], [2, 1]]),
    "free": np.arange(6).reshape(3, 2),
}


def test_the_door_is_faithful_on_the_mesher_populations() -> None:
    from orpheus.mesh.legacy_adapter import structured_of

    meshes = _mesher_meshes()
    assert len(meshes) == 8
    assert [_differences(m, structured_of(m)) for m in meshes] == [[]] * 8


def test_a_mesh1d_keeps_its_regions_and_its_stored_measures() -> None:
    """Two regions of one material stay two regions (the mutation that reduces by material reddens the count), and a stored measure is not integrated again."""
    from orpheus.mesh.legacy_adapter import structured_of

    mesh = _two_regions_of_one_material()
    new = structured_of(mesh)
    assert _differences(mesh, new) == []
    assert new.domain.regions.count == 2 and new.domain.materials == (3, 3)
    assert np.array_equal(new.region_ids, mesh.region_ids)
    for m in _mesher_meshes():
        assert _same_bits(structured_of(m).measures[0], m.volumes)


@pytest.mark.parametrize("kind", sorted(_TABLES))
def test_a_mesh2d_becomes_the_coarsest_domain_carrying_its_table(kind: str) -> None:
    """The regions of a constant fill are one; of a product of cuts that product (2 x 2 here: the cut at x = 0.4 is a cut of the table, the cut at x = 1.0 is not); of a free
    colouring, one per cell."""
    from orpheus.mesh.legacy_adapter import structured_of

    mesh = _mesh2d(_TABLES[kind])
    new = structured_of(mesh)
    assert _differences(mesh, new) == []
    assert new.domain.regions.count == {"constant": 1, "product of cuts": 4, "free": 6}[kind]


def test_an_axis_tuple_with_a_cell_table_is_the_door_of_from_axes() -> None:
    from orpheus.mesh.axis import AxisMesh
    from orpheus.mesh.legacy_adapter import legacy_mesh_from_axes, structured_of

    axes = (AxisMesh(np.array([0.0, 0.5, 1.0, 2.0]), 1, 2), AxisMesh(np.array([0.0, 1.0, 1.5]), 3, 4))
    table = np.array([[0, 0], [1, 1], [1, 2]])
    new = structured_of(axes, table)
    assert _differences(legacy_mesh_from_axes(axes, table), new) == []
    assert np.array_equal(new.cell_materials, table)
    assert structured_of(axes).domain.regions.count == 1
    three = tuple(AxisMesh(np.array([0.0, 1.0, 3.0]), 1, 2) for _ in range(3))
    assert structured_of(three).shape == (2, 2, 2)


def test_a_structured_mesh_is_returned_as_it_is_and_what_is_not_a_mesh_is_refused() -> None:
    from orpheus.mesh.axis import AxisMesh
    from orpheus.mesh.legacy_adapter import structured_of

    mesh = structured_of(_two_regions_of_one_material())
    assert structured_of(mesh) is mesh
    with pytest.raises(TypeError, match="holds its cell materials"):
        structured_of(mesh, np.zeros(4, dtype=int))
    with pytest.raises(TypeError, match="got str"):
        structured_of("a mesh")
    with pytest.raises(TypeError, match="got tuple"):
        structured_of(())
    with pytest.raises(ValueError, match="cell table has shape"):
        structured_of((AxisMesh(np.array([0.0, 1.0, 2.0]), 1, 2),), np.zeros(3, dtype=int))


def test_an_rz_axis_tuple_upgrades_to_the_cylindrical_mesh_of_two_axes_and_a_spherical_pair_is_refused() -> None:
    """The (r, z) pair is the cylindrical word on two axes, which the door builds (the carriers refuse it, in ``test_carriers_read_the_structured_mesh``); any other
    non-Cartesian multi-axis tuple is still refused by ``coord_system``."""
    from orpheus.mesh.axis import AxisCoord, AxisMesh, RadialAxisMesh
    from orpheus.mesh.legacy_adapter import structured_of

    axes = (RadialAxisMesh(np.array([0.0, 1.0, 2.0]), AxisCoord.RADIAL_CYLINDRICAL, 1), AxisMesh(np.array([0.0, 1.0, 2.0]), 2, 3))
    assert structured_of(axes).ndim == 2
    spherical = (RadialAxisMesh(np.array([0.0, 1.0, 2.0]), AxisCoord.RADIAL_SPHERICAL, 1), AxisMesh(np.array([0.0, 1.0, 2.0]), 2, 3))
    with pytest.raises(NotImplementedError, match="all-Cartesian"):
        structured_of(spherical)


@pytest.mark.parametrize("labels, first", [((1, 1, 0, 0), 0), ((0, 1, 1, 0), 3), ((0, 0, 1, 0), 3)])
def test_a_mesh1d_whose_labels_are_not_its_run_numbers_has_no_upgrade(labels, first: int) -> None:
    """R56: a permuted order and one label on two separated runs colour the regions a second time beside the material; the door refuses them (an unconditional
    ``ValueError`` naming the first cell whose label is not its run number), where it upgraded them to a different region numbering."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.geometry.face import Face
    from orpheus.mesh.legacy_adapter import structured_of
    from orpheus.mesh.structured import Mesh1D

    edges = np.array([0.0, 0.5, 1.0, 1.5, 2.0])
    mesh = Mesh1D(CoordSystem.CARTESIAN, edges, np.diff(edges), np.array(labels), (3, 4), {Face(0, -1): MirrorDeck(), Face(0, +1): MirrorDeck()})
    with pytest.raises(ValueError, match=rf"region label {labels[first]} of cell {first} is not its run number"):
        structured_of(mesh)


def test_the_comparison_reads_one_ulp_as_a_difference() -> None:
    """The planted control of ``_differences``: the faithful pair reads empty, a volume one ulp off and a material changed read as differences."""
    from orpheus.mesh.legacy_adapter import structured_of
    from orpheus.mesh.structured import StructuredMesh

    mesh = _mesh2d(_TABLES["free"])
    new = structured_of(mesh)
    assert _differences(mesh, new) == []
    nudged = np.array(mesh.volumes)
    nudged[0, 0] = np.nextafter(nudged[0, 0], 1.0)
    assert _differences(type("Old", (), {"volumes": nudged, "edges_x": mesh.edges_x, "edges_y": mesh.edges_y, "mat_map": mesh.mat_map, "face_roles": mesh.face_roles})(), new) == ["volumes"]
    other = StructuredMesh.over(new.domain.__class__(new.domain.quotient, new.domain.regions, (9, *new.domain.materials[1:]), new.domain.roles), new.cells)
    assert _differences(mesh, other) == ["cell_materials"]


def test_domain_carrying_refuses_a_table_that_is_not_the_cells() -> None:
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.domain import Domain, orbit_space_of
    from orpheus.geometry.face import Face
    from orpheus.geometry.region_partition import RegionPartition

    cells = RegionPartition.of_edges((np.array([0.0, 1.0, 2.0]), np.array([0.0, 1.0, 3.0])))
    quotient = orbit_space_of(CoordSystem.CARTESIAN, 2)
    roles = {Face(a, s): 1 for a in (0, 1) for s in (-1, 1)}
    carried = Domain.carrying(quotient, cells, [[0, 0], [1, 1]], roles)
    assert carried.regions.count == 2 and carried.materials == (0, 1)
    with pytest.raises(ValueError, match="cell table has shape"):
        Domain.carrying(quotient, cells, np.zeros((2, 3), dtype=int), roles)
    with pytest.raises(ValueError, match="4 entries|has 3 entries"):
        Domain.carrying(quotient, cells, [0, 1, 2], roles)
    with pytest.raises(TypeError, match="is an int"):
        Domain.carrying(quotient, cells, [[0.5, 0], [1, 1]], roles)


def test_the_tags_of_a_carrier_are_read_from_the_domain_of_its_mesh_and_the_mesh_class_does_not_matter() -> None:
    """Step 2, ``tests/_harness/exterior.py``: ``tags_of_carrier`` (so ``conditions_for``) reads the roles from the domain, so the Mesher's mesh, its upgrade, a
    ``Mesh2D`` and the upgrade of it carry the tags the roles GIVEN above state (slab: 3; cylinder: 1; hollow cylinder: 1 and 2; sphere: 1; the box: 1 and 2), whichever class
    the mesh is. The expected tags are the ones the fixtures spell, not read off a mesh."""
    from orpheus.mesh.legacy_adapter import structured_of
    from tests._harness.exterior import conditions_for, tags_of_carrier

    expected = [(3,), (3,), (1,), (1,), (1, 2), (1, 2), (1,), (1,)]
    for mesh, tags in zip(_mesher_meshes(), expected, strict=True):
        assert tags_of_carrier(mesh) == tags == tags_of_carrier(structured_of(mesh))
    box = _mesh2d(_TABLES["free"])
    assert tags_of_carrier(box) == (1, 2) == tags_of_carrier(structured_of(box))
    table = {1: "one", 2: "two", 3: "three"}
    assert conditions_for(structured_of(box), table) == {1: "one", 2: "two"}
    with pytest.raises(KeyError, match=r"no condition for \[2\]"):
        conditions_for(structured_of(box), {1: "one"})
