"""The structured mesh: a domain, a second partition (the cells) and the cell measures.

``StructuredMesh(domain, cells, measures)`` is the one mesh of every dimension. Each gate imports the names it needs inside its body, so the file
collects on a tree where the class does not exist yet (its reading there is an ``ImportError`` per test, the import-only red).

Every refusal under test is an unconditional ``raise``, so every row reads identically under ``python -O`` and plain.
"""

from __future__ import annotations

import ast
import itertools
import pathlib
from functools import reduce

import numpy as np
import pytest

pytestmark = pytest.mark.foundation


# ── fixtures, each a hand-written value ────────────────────────────────────────────────────────────────────────────────


def _cells_of(*edges: np.ndarray):
    """The cells of a product of bounded axis factors, one per axis, cut at the interior edges."""
    from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition

    box = Box(tuple(float(e[0]) for e in edges), tuple(float(e[-1]) for e in edges))
    return RegionPartition(
        tuple(LevelCuts(Level.axis(a), tuple(float(x) for x in e[1:-1]), Bounded(float(e[0])), Bounded(float(e[-1]))) for a, e in enumerate(edges)), box
    )


def _body(word: str):
    """A body of one axis with two regions: the slab [0, 2], the cylinder and the sphere [0, 1.7]; every outer face a tag."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.geometry.domain import Domain
    from orpheus.geometry.face import Face

    if word == "slab":
        return Domain.interval(CoordSystem.CARTESIAN, [0.0, 1.0, 2.0], [0, 1], {Face(0, -1): MirrorDeck(), Face(0, +1): MirrorDeck()})
    coord = {"cylinder": CoordSystem.CYLINDRICAL, "sphere": CoordSystem.SPHERICAL}[word]
    return Domain.interval(coord, [0.0, 1.0, 1.7], [0, 1], {Face(0, +1): 1})


def _equal_volume_cells(domain, n: int) -> "tuple[np.ndarray, np.ndarray]":
    """The edges and stored shares of ``n`` equal-volume cells in each interval of ``domain``, by the interval rule of the mesher."""
    from orpheus.mesh.partition import CellsByCount

    rule = CellsByCount.uniform_volume(n)
    pieces = [rule.cells(domain, iv) for iv in zip(domain.one_axis_factor().breakpoints[:-1], domain.one_axis_factor().breakpoints[1:])]
    edges = np.concatenate([pieces[0][0], *(e[1:] for e, _ in pieces[1:])])
    return edges, np.concatenate([v for _, v in pieces])


# ── G9d: the stored measures ───────────────────────────────────────────────────────────────────────────────────────────


@pytest.mark.parametrize("word", ["slab", "cylinder", "sphere"])
def test_g9d_a_stored_measure_is_kept_to_the_bit_and_is_not_the_integrated_one(word: str) -> None:
    """The mesh keeps the measures it is given, bit for bit (``.tobytes()``), and an equal-volume share is not the integrated measure.

    The second half is the positive control of the first: if the stored share equalled the integrated measure, a mesh that recomputed its
    measures would pass the first half too. On the equal-volume cylinder and sphere at least one cell differs bitwise (ERR-020)."""
    from orpheus.mesh.structured import StructuredMesh

    domain = _body(word)
    edges, shares = _equal_volume_cells(domain, 7)
    mesh = StructuredMesh(domain, _cells_of(edges), (shares,))
    assert mesh.volumes.tobytes() == shares.tobytes()
    assert mesh.measures[0].tobytes() == shares.tobytes()
    integrated = StructuredMesh.over(domain, _cells_of(edges)).volumes
    if word != "slab":
        assert integrated.tobytes() != shares.tobytes()
    assert np.max(np.abs(integrated - shares) / np.spacing(integrated)) < 40


def test_g9d_the_equal_width_case_is_bitwise_the_integrated_one() -> None:
    """On equal-width cells of a slab the integrated measure is the width of the cell, bitwise (the one case where derived is stored)."""
    from orpheus.mesh.structured import StructuredMesh

    edges = np.linspace(0.0, 2.0, 9)
    domain = _body("slab")
    mesh = StructuredMesh.over(domain, _cells_of(edges))
    assert mesh.volumes.tobytes() == np.diff(edges).tobytes()


@pytest.mark.parametrize("word", ["slab", "cylinder", "sphere"])
def test_g9d_the_band_is_two_p_plus_five_ulp_of_the_outer_measure(word: str) -> None:
    """A stored measure within ``2p + 5`` ulp of the integrated one (7, 9, 11) is admitted and one beyond the band is refused: the band the old
    one-dimensional mesh enforced, read at its two sides. Mutation: skip the check; the refusal row reddens."""
    from orpheus.mesh.structured import StructuredMesh

    p = {"slab": 1, "cylinder": 2, "sphere": 3}[word]
    domain = _body(word)
    edges = np.linspace(0.0, 1.7, 6) if word != "slab" else np.linspace(0.0, 2.0, 6)
    domain = _body(word) if word != "slab" else _body("slab")
    cells = _cells_of(edges)
    exact = StructuredMesh.over(domain, cells).measures[0]
    constant = exact[0] / (edges[1] ** p - edges[0] ** p)  # the rule's constant, read off the first cell
    # the unit: the ulp at the scale of the compared quantity; on a translation axis (the slab) the magnitude of the axis's ends, on a radial axis the cell's larger end
    outer = np.full(5, np.spacing(constant * max(abs(edges[0]), abs(edges[-1])) ** p)) if p == 1 else np.spacing(constant * edges[1:] ** p)
    inside = exact.copy()
    inside[2] += (2 * p + 4) * outer[2]
    StructuredMesh(domain, cells, (inside,))
    beyond = exact.copy()
    beyond[2] += (2 * p + 7) * outer[2]
    with pytest.raises(ValueError, match="ulp off"):
        StructuredMesh(domain, cells, (beyond,))


def test_g9d_a_mesh_whose_end_edge_is_one_ulp_off_the_box_refuses() -> None:
    from orpheus.mesh.structured import StructuredMesh

    domain = _body("slab")
    edges = np.linspace(0.0, 2.0, 5)
    shifted = edges.copy()
    shifted[-1] = np.nextafter(2.0, 3.0)
    with pytest.raises(ValueError, match="the cells cover the box"):
        StructuredMesh(domain, _cells_of(shifted), (np.diff(shifted),))


def test_g9d_a_radial_factor_in_the_cells_refuses() -> None:
    """A cell is a box: a distance level in ``cells`` is a region and not a cell. The cells below have the right number of factors (two over
    two axes) and the second is a plain axis, so only the kind of the first factor can refuse them. Mutation: admit it; this reddens."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import TranslationDeck
    from orpheus.geometry.domain import Domain, orbit_space_of
    from orpheus.geometry.face import Face
    from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition
    from orpheus.mesh.structured import StructuredMesh
    from orpheus.values.content import FrozenMapping

    box = Box((0.0, 0.0), (3.0, 3.0))
    radial = LevelCuts(Level.radial((0, 1), (1.5, 1.5)), (0.5, 1.0), Bounded(0.0), Bounded(2.2))
    axis = LevelCuts(Level.axis(1), (1.0,), Bounded(0.0), Bounded(3.0))
    roles = FrozenMapping({Face(a, s): TranslationDeck() for a in (0, 1) for s in (-1, 1)})
    plane = Domain(orbit_space_of(CoordSystem.CARTESIAN, 2), _cells_of(np.array([0.0, 3.0]), np.array([0.0, 3.0])), (0,), roles)
    with pytest.raises(ValueError, match="one axis factor per axis"):
        StructuredMesh(plane, RegionPartition((radial, axis), box), (np.ones(3), np.ones(2)))


def test_g9d_the_measures_are_one_positive_array_per_axis_of_the_cells_count() -> None:
    from orpheus.mesh.structured import StructuredMesh

    domain = _body("slab")
    cells = _cells_of(np.linspace(0.0, 2.0, 5))
    good = np.diff(np.linspace(0.0, 2.0, 5))
    for bad, why in (((good,), None), ((good[:3],), "need as many measures"), ((good * 0.0,), "positive"), ((good, good), "one array per axis"), (good, "one array per axis")):
        if why is None:
            StructuredMesh(domain, cells, bad)
        else:
            with pytest.raises(ValueError, match=why):
                StructuredMesh(domain, cells, bad)


@pytest.mark.parametrize("word", ["slab", "cylinder", "sphere"])
def test_the_face_areas_of_a_body_of_one_axis_are_the_closed_forms_bitwise(word: str) -> None:
    """``areas`` are the area of the level set at each edge: 1, :math:`2\\pi r`, :math:`4\\pi r^2`, written by hand, on 2000 random edges (bitwise).
    That row reads the area at the edges: a mutation that reads it at the cell centres changes the length and reddens every word; the next row names the
    edges by a hand table."""
    from orpheus.mesh.structured import StructuredMesh

    edges = np.sort(np.random.default_rng(5).uniform(0.0, 9.0, 2000))
    edges[0] = 0.0 if word != "slab" else edges[0]
    hand = {"slab": np.ones_like(edges), "cylinder": 2.0 * np.pi * edges, "sphere": 4.0 * np.pi * edges ** 2}[word]
    domain = _body(word)
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.domain import Domain
    from orpheus.geometry.face import Face
    from orpheus.geometry.deck import MirrorDeck

    coord = {"slab": CoordSystem.CARTESIAN, "cylinder": CoordSystem.CYLINDRICAL, "sphere": CoordSystem.SPHERICAL}[word]
    roles = {Face(0, -1): MirrorDeck(), Face(0, +1): MirrorDeck()} if word == "slab" else {Face(0, +1): 1}
    big = Domain.interval(coord, edges.tolist(), list(range(len(edges) - 1)), roles)
    mesh = StructuredMesh.over(big, _cells_of(edges))
    assert mesh.areas.tobytes() == hand.tobytes()
    del domain


@pytest.mark.parametrize(
    "word, edges, hand",
    [
        ("slab", [0.5, 1.0, 2.0, 4.0], [1.0, 1.0, 1.0, 1.0]),
        ("cylinder", [0.0, 1.0, 2.0, 4.0], [0.0, 2.0 * np.pi, 4.0 * np.pi, 8.0 * np.pi]),
        ("sphere", [0.0, 1.0, 2.0], [0.0, 4.0 * np.pi, 16.0 * np.pi]),
    ],
)
def test_the_face_areas_sit_at_the_edges_and_not_at_the_cell_centres_by_a_hand_table(word: str, edges: list, hand: list) -> None:
    """One area per EDGE (one more than the cells): the cylinder cut at 0, 1, 2, 4 has the areas 0, 2 pi, 4 pi, 8 pi, the sphere cut at 0, 1, 2 has
    0, 4 pi, 16 pi, the slab 1 each. Mutation: read the area at the cell centres (``orbit_volume.at(self.centres[0])``); the length is one short and the values are the
    areas at 0.5, 1.5, 3 (not the table's), so it reddens all three rows under both interpreters."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.geometry.domain import Domain
    from orpheus.geometry.face import Face
    from orpheus.mesh.structured import StructuredMesh

    coord = {"slab": CoordSystem.CARTESIAN, "cylinder": CoordSystem.CYLINDRICAL, "sphere": CoordSystem.SPHERICAL}[word]
    roles = {Face(0, -1): MirrorDeck(), Face(0, +1): MirrorDeck()} if word == "slab" else {Face(0, +1): 1}
    domain = Domain.interval(coord, [edges[0], edges[-1]], [0], roles)
    areas = StructuredMesh.over(domain, _cells_of(np.asarray(edges))).areas
    assert areas.shape == (len(edges),)
    np.testing.assert_allclose(areas, hand, rtol=4e-16, atol=0.0)


# ── the cells' materials ───────────────────────────────────────────────────────────────────────────────────────────────


def test_the_material_of_a_cell_is_the_domains_at_its_centre_by_a_hand_table() -> None:
    """Slab [0, 2] cut at 1 with materials (0, 1), four cells: the centres 0.25, 0.75, 1.25, 1.75 read (0, 0, 1, 1)."""
    from orpheus.mesh.structured import StructuredMesh

    mesh = StructuredMesh.over(_body("slab"), _cells_of(np.linspace(0.0, 2.0, 5)))
    assert mesh.cell_materials.tolist() == [0, 0, 1, 1]
    assert mesh.region_ids.tolist() == [0, 0, 1, 1]
    assert not mesh.cell_materials.flags.writeable


def test_a_cell_colouring_that_is_free_per_cell_is_a_domain_whose_regions_are_the_cells() -> None:
    """A mesh nobody refined from a coarse domain (``Mesh2D``'s per-cell material map) is the domain whose regions are its cells, one id each in
    C order; the mesh reads that map back by hand: the (3 x 2) map below has its (ix, iy) entry at ``mat[ix, iy]``."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import TranslationDeck
    from orpheus.geometry.domain import Domain, orbit_space_of
    from orpheus.geometry.face import Face
    from orpheus.mesh.structured import StructuredMesh
    from orpheus.values.content import FrozenMapping

    mat = np.array([[4, 7], [7, 4], [0, 0]])
    cells = _cells_of(np.array([0.0, 1.0, 2.5, 3.0]), np.array([0.0, 1.0, 2.0]))
    roles = FrozenMapping({Face(a, s): TranslationDeck() for a in (0, 1) for s in (-1, 1)})
    mesh = StructuredMesh.over(Domain(orbit_space_of(CoordSystem.CARTESIAN, 2), cells, tuple(int(v) for v in mat.ravel()), roles), cells)
    assert mesh.cell_materials.tolist() == mat.tolist()
    distinct = mesh.with_distinct_cell_ids()
    assert distinct.cell_materials.tolist() == [[0, 1], [2, 3], [4, 5]]
    assert distinct.domain.roles == mesh.domain.roles and distinct.measures[0].tobytes() == mesh.measures[0].tobytes()


@pytest.mark.parametrize("n", [1, 2, 3, 7, 10, 20, 40])
def test_the_pin_cell_materials_are_the_hand_rule_of_the_retiring_factory(n: int) -> None:
    """The centroid rule of the retiring ``pwr_pin_2d`` (a cell is the innermost annulus whose radius reaches its centre's distance from the
    middle of the pitch), spelled here by hand, equals ``Domain.material_at`` at the cell centres of a concentric pin cell, cell for cell."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import TranslationDeck
    from orpheus.geometry.domain import Domain, orbit_space_of
    from orpheus.geometry.face import Face
    from orpheus.geometry.region_partition import Box, RegionPartition
    from orpheus.mesh.structured import StructuredMesh
    from orpheus.values.content import FrozenMapping

    pitch, radii, ids = 3.6, [0.9, 1.1], [2, 1, 0]
    edges = np.linspace(0.0, pitch, n + 1)
    domain = Domain(
        orbit_space_of(CoordSystem.CARTESIAN, 2), RegionPartition.shells((0, 1), (pitch / 2, pitch / 2), tuple(radii), Box((0.0, 0.0), (pitch, pitch))),
        tuple(ids), FrozenMapping({Face(a, s): TranslationDeck() for a in (0, 1) for s in (-1, 1)}),
    )
    mesh = StructuredMesh.over(domain, _cells_of(edges, edges))
    centres = 0.5 * (edges[:-1] + edges[1:])
    cx, cy = np.meshgrid(centres, centres, indexing="ij")
    r = np.sqrt((cx - pitch / 2) ** 2 + (cy - pitch / 2) ** 2)
    hand = np.full((n, n), ids[-1], dtype=int)
    for k in range(len(radii) - 1, -1, -1):
        hand[r <= radii[k]] = ids[k]
    assert mesh.cell_materials.tobytes() == hand.tobytes()


# ── G9c: the three-dimensional carrier, and the (r, z) one ─────────────────────────────────────────────────────────────


def test_g9c_a_box_of_three_axes_builds_from_a_domain_and_its_volume_is_the_outer_product_by_hand() -> None:
    """The cell volume of a Cartesian box is the product of its three widths, folded left to right (``np.multiply.outer``): the 2 x 3 x 2 box
    with the edges below has the volumes and the layered materials written out. Mutation: drop the third factor; the construction raises."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.geometry.domain import Domain, orbit_space_of
    from orpheus.geometry.face import Face
    from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition
    from orpheus.mesh.structured import StructuredMesh
    from orpheus.values.content import FrozenMapping

    ex, ey, ez = np.array([0.0, 0.1, 2.0]), np.array([0.0, 0.7, 2.0, 4.0]), np.array([0.0, 0.3, 4.0])
    cells = _cells_of(ex, ey, ez)
    box = Box((0.0, 0.0, 0.0), (2.0, 4.0, 4.0))
    layers = RegionPartition((LevelCuts(Level.axis(0), (0.5,), Bounded(0.0), Bounded(2.0)), LevelCuts(Level.axis(1), (), Bounded(0.0), Bounded(4.0)), LevelCuts(Level.axis(2), (), Bounded(0.0), Bounded(4.0))), box)
    roles = FrozenMapping({Face(a, s): MirrorDeck() for a in (0, 1, 2) for s in (-1, 1)})
    mesh = StructuredMesh.over(Domain(orbit_space_of(CoordSystem.CARTESIAN, 3), layers, (5, 9), roles), cells)
    assert mesh.ndim == 3 and mesh.shape == (2, 3, 2)
    w0s, w1s, w2s = np.diff(ex).tolist(), np.diff(ey).tolist(), np.diff(ez).tolist()
    expected = np.array([[[(w0 * w1) * w2 for w2 in w2s] for w1 in w1s] for w0 in w0s])  # the fold, left to right, one rounding at a time
    assert mesh.volumes.tobytes() == expected.tobytes()
    assert mesh.cell_materials[:, 0, 0].tolist() == [5, 9]
    two_factors = RegionPartition(cells.factors[:2], box)
    with pytest.raises(ValueError, match="one axis factor per axis"):
        StructuredMesh(mesh.domain, two_factors, (np.diff(ex), np.diff(ey)))


def test_g9h_the_rz_mesh_builds_and_its_volumes_are_the_recorded_cylinder_volumes() -> None:
    """The (r, z) mesh builds on the cylinder's two-dimensional orbit space; its volumes are the bytes ``compute_volumes_2d`` returned
    (``tests/gates/geometry/_tables/coord_measures.py``, a frozen record), and the total is the cylinder's volume by the closed form
    :math:`\\pi R^2 H` to 1e-14 (an independent second side: no cell measure enters it)."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.geometry.domain import Domain, orbit_space_of
    from orpheus.geometry.face import Face
    from orpheus.mesh.structured import StructuredMesh
    from orpheus.values.content import FrozenMapping
    from tests.gates.geometry._tables import coord_measures as table

    for (nr, nz), recorded in table.VOLUMES_2D.items():
        er, ez = table.edges_2d(nr, nz)
        cells = _cells_of(er, ez)
        roles = FrozenMapping({Face(0, +1): 1, Face(1, -1): MirrorDeck(), Face(1, +1): MirrorDeck()})
        mesh = StructuredMesh.over(Domain(orbit_space_of(CoordSystem.CYLINDRICAL, 2), cells, (0,) * (nr * nz), roles), cells)
        assert mesh.volumes.ravel().tolist() == [float.fromhex(h) for h in recorded]
        assert abs(mesh.volumes.sum() - np.pi * er[-1] ** 2 * (ez[-1] - ez[0])) <= 1e-14 * np.pi * er[-1] ** 2 * (ez[-1] - ez[0])


# ── the two parses of the role colouring, and the two computations of the symmetry ─────────────────────────────────────


def test_the_two_parses_of_the_role_colouring_accept_and_refuse_the_same_assignments() -> None:
    """``FaceRoles.over`` (the coordinate word) and ``Domain`` (the orbit space) decide every assignment of {tag, mirror, translation} to the
    faces of the five bodies (3 words in 1-D, 2 in 2-D) solid and hollow identically: 312 assignments, exception type included. The gate dies
    with ``FaceRoles``; the population it reads is then ``Domain``'s own refusals. Positive control: both columns hold refusals and accepts."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck, TranslationDeck
    from orpheus.geometry.domain import Domain, face_inventory, orbit_space_of
    from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition
    from orpheus.mesh.face_roles import FaceRoles
    from orpheus.values.content import FrozenMapping

    choices = [0, MirrorDeck(), TranslationDeck()]
    accepted = refused = total = 0
    for coord, d in ((CoordSystem.CARTESIAN, 1), (CoordSystem.CYLINDRICAL, 1), (CoordSystem.SPHERICAL, 1), (CoordSystem.CARTESIAN, 2), (CoordSystem.CYLINDRICAL, 2)):
        for lo in (0.0, 0.5):
            lower, upper = (lo,) + ((0.0,) if d == 2 else ()), (2.0,) + ((3.0,) if d == 2 else ())
            box = Box(lower, upper)
            space = orbit_space_of(coord, d)
            faces = face_inventory(space, box)
            regions = RegionPartition(tuple(LevelCuts(Level.axis(a), (), Bounded(lower[a]), Bounded(upper[a])) for a in range(d)), box)
            for combo in itertools.product(choices, repeat=len(faces)):
                roles = dict(zip(faces, combo))
                try:
                    FaceRoles.over(box, roles, "x", coord=coord)
                    one = "ok"
                except Exception as error:  # noqa: BLE001 - the type of the refusal is the thing compared
                    one = type(error).__name__
                try:
                    Domain(space, regions, (0,), FrozenMapping(roles))
                    two = "ok"
                except Exception as error:  # noqa: BLE001
                    two = type(error).__name__
                assert one == two, (coord, d, lo, combo, one, two)
                total += 1
                accepted += one == "ok"
                refused += one != "ok"
    assert (total, accepted > 0, refused > 0) == (312, True, True)


@pytest.mark.parametrize(
    ("materials", "left", "right", "order"),
    [((0, 1, 0), "mirror", "mirror", 2), ((0, 1, 2), "mirror", "mirror", 1), ((0, 1, 0), "mirror", 7, 1), ((0, 1, 0), 3, 3, 2), ((0, 0, 0), "mirror", "mirror", 2)],
    ids=["symmetric", "asymmetric colouring", "different end roles", "tag on both ends", "one material"],
)
def test_the_group_of_a_slab_is_the_hand_counted_one_and_its_faces_swap(materials, left, right, order) -> None:
    """The symmetry group of the slab [0, 3] cut at 1 and 2: the identity, and the reflection when the colouring and the end roles are
    mirror symmetric. The face action of the reflection swaps ``xmin`` and ``xmax`` (a hand table); the mirror motion maps x to 3 - x."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.geometry.domain import Domain
    from orpheus.geometry.face import Face

    role = {"mirror": MirrorDeck()}
    domain = Domain.interval(CoordSystem.CARTESIAN, [0.0, 1.0, 2.0, 3.0], list(materials), {Face(0, -1): role.get(left, left), Face(0, +1): role.get(right, right)})
    action = domain.face_action()
    assert len(action) == order
    assert dict(action[0][1]) == {Face(0, -1): Face(0, -1), Face(0, +1): Face(0, +1)}
    if order == 2:
        motion, faces = action[1]
        assert dict(faces) == {Face(0, -1): Face(0, +1), Face(0, +1): Face(0, -1)}
        assert float(np.asarray(motion.linear)[0, 0]) == -1.0 and float(np.asarray(motion.translation)[0]) == 3.0


# ── the content of the mesh ────────────────────────────────────────────────────────────────────────────────────────────


def test_the_content_digest_of_the_mesh_is_the_independent_hand_encoding_and_depends_on_every_part() -> None:
    """The digest of a mesh equals the hand encoding of its content parts (``tests/_harness/hand_encoding.py``, a second encoder), and changes
    with the domain (cylinder to sphere) and with a measure (a one-ulp change of one stored measure moves it: the stored measures are content). The cells are not varied here."""
    from orpheus.mesh.structured import StructuredMesh
    from orpheus.values.content import content_digest
    from tests._harness.hand_encoding import hand_digest

    domain = _body("cylinder")
    edges, shares = _equal_volume_cells(domain, 3)
    mesh = StructuredMesh(domain, _cells_of(edges), (shares,))
    assert content_digest(mesh).hex() == hand_digest(mesh)
    moved = shares.copy()
    moved[0] = np.nextafter(moved[0], 1.0)
    assert content_digest(StructuredMesh(domain, _cells_of(edges), (moved,))) != content_digest(mesh)
    assert content_digest(StructuredMesh(_body("sphere"), _cells_of(edges), (StructuredMesh.over(_body("sphere"), _cells_of(edges)).measures[0],))) != content_digest(mesh)
    again = StructuredMesh(domain, _cells_of(edges), (shares.copy(),))
    assert again == mesh and hash(again) == hash(mesh)


# ── the member verbs: each against a hand table, then against the retiring classes bitwise ────────────────────────────


def _slab_mesh(edges, materials=None, cuts=None):
    """The slab over ``[edges[0], edges[-1]]`` whose regions are cut at ``cuts`` (materials ``materials``), its cells cut at every edge."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.geometry.domain import Domain
    from orpheus.geometry.face import Face
    from orpheus.mesh.structured import StructuredMesh

    cuts = [float(edges[0]), *(cuts or []), float(edges[-1])]
    materials = materials or [0] * (len(cuts) - 1)
    domain = Domain.interval(CoordSystem.CARTESIAN, cuts, materials, {Face(0, -1): MirrorDeck(), Face(0, +1): MirrorDeck()})
    return StructuredMesh.over(domain, _cells_of(np.asarray(edges, dtype=float)))


def _plane_mesh(ex, ey, region_of_cell):
    """The Cartesian plane box over ``ex`` x ``ey`` whose regions are its cells, one id each in C order, region ``k`` of material ``region_of_cell[k]``."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import TranslationDeck
    from orpheus.geometry.domain import Domain, orbit_space_of
    from orpheus.geometry.face import Face
    from orpheus.mesh.structured import StructuredMesh
    from orpheus.values.content import FrozenMapping

    cells = _cells_of(np.asarray(ex, dtype=float), np.asarray(ey, dtype=float))
    roles = FrozenMapping({Face(a, s): TranslationDeck() for a in (0, 1) for s in (-1, 1)})
    return StructuredMesh.over(Domain(orbit_space_of(CoordSystem.CARTESIAN, 2), cells, tuple(region_of_cell), roles), cells)


def test_volume_measure_is_the_cell_centre_atoms_with_the_cell_volumes_by_hand_tables() -> None:
    """``volume_measure`` is :math:`\\sum_i V_i \\delta_{c_i}`, a property: a slab cut at 0, 1, 3 has atoms (0.5, 2) of weights (1, 2); the
    cylinder cut at 0, 1, 2 has weights :math:`\\pi (1, 3)`; the sphere over [0, 2] one atom 1 of weight :math:`32\\pi/3`; a plane of
    cells 1 x 1, 2 x 1 (edges x: 0, 1, 3; y: 0, 2) has atoms (0.5, 1), (2, 1) in ``ij`` order of weights (2, 4), on ``RealSpace(2)``."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.geometry.domain import Domain
    from orpheus.geometry.face import Face
    from orpheus.geometry.manifold import RealSpace
    from orpheus.mesh.structured import StructuredMesh

    slab = _slab_mesh([0.0, 1.0, 3.0]).volume_measure
    assert slab.nodes.tolist() == [0.5, 2.0] and slab.weights.tolist() == [1.0, 2.0] and slab.support == RealSpace(1)
    for word, edges, hand in (("cylinder", [0.0, 1.0, 2.0], [np.pi * 1.0, np.pi * 3.0]), ("sphere", [0.0, 2.0], [4.0 * np.pi * 8.0 / 3.0])):
        coord = {"cylinder": CoordSystem.CYLINDRICAL, "sphere": CoordSystem.SPHERICAL}[word]
        domain = Domain.interval(coord, [edges[0], edges[-1]], [0], {Face(0, +1): 1})
        measure = StructuredMesh.over(domain, _cells_of(np.asarray(edges))).volume_measure
        assert measure.nodes.tolist() == [0.5 * (a + b) for a, b in zip(edges[:-1], edges[1:])]
        np.testing.assert_allclose(measure.weights, hand, rtol=4e-16, atol=0.0)
    plane = _plane_mesh([0.0, 1.0, 3.0], [0.0, 2.0], [0, 0]).volume_measure
    assert plane.nodes.tolist() == [[0.5, 1.0], [2.0, 1.0]] and plane.weights.tolist() == [2.0, 4.0] and plane.support == RealSpace(2)


def test_indicator_basis_is_the_cells_edges_on_real_space_and_its_table_is_the_hand_membership() -> None:
    """The basis holds the cells' edge arrays on ``RealSpace(d)``; on the slab cut at 0, 1, 3 the points (0.2, 1.5, 2.9, 1.0) read the one-hot rows
    (1,0), (0,1), (0,1), (1,0) (the point on an edge joins the lower cell); on the plane cut at x 0, 1, 2 and y 0, 5 the flat ``ij`` cell of (1.5, 3) is 1."""
    from orpheus.geometry.manifold import RealSpace

    basis = _slab_mesh([0.0, 1.0, 3.0]).indicator_basis()
    assert [e.tolist() for e in basis.edges_per_axis] == [[0.0, 1.0, 3.0]] and basis.partition_of == RealSpace(1)
    assert basis.evaluate(np.array([[0.2], [1.5], [2.9], [1.0]])).tolist() == [[1, 0], [0, 1], [0, 1], [1, 0]]
    plane = _plane_mesh([0.0, 1.0, 2.0], [0.0, 5.0], [0, 0]).indicator_basis()
    assert [e.tolist() for e in plane.edges_per_axis] == [[0.0, 1.0, 2.0], [0.0, 5.0]] and plane.partition_of == RealSpace(2)
    assert plane.evaluate(np.array([[1.5, 3.0]])).tolist() == [[0, 1]]


def test_cell_integrals_of_a_regionwise_weight_is_the_table_row_of_the_cell_region_times_its_volume_by_hand() -> None:
    """Slab [0, 2] of regions (0, 1) cut at 1, four cells of volume 0.5, table rows (2, 3) and (5, 7) (regions x groups): the (groups x cells) table is
    ((1, 1, 2.5, 2.5), (1.5, 1.5, 3.5, 3.5)). The plane of 2 x 2 free cells (x edges 0, 1, 3; y edges 0, 2, 3) has the volumes (2, 1; 4, 2); with the
    rows (1, 2), (3, 4), (5, 6), (7, 8) of its four regions the table is arranged (group, ix, iy): ((2, 3), (20, 14)) and ((4, 4), (24, 16))."""
    from orpheus.numerics.mesh_free_function import RegionwiseConstant

    out = _slab_mesh([0.0, 0.5, 1.0, 1.5, 2.0], [0, 1], [1.0]).cell_integrals(RegionwiseConstant(np.array([[2.0, 3.0], [5.0, 7.0]])))
    assert out.tolist() == [[1.0, 1.0, 2.5, 2.5], [1.5, 1.5, 3.5, 3.5]]
    plane = _plane_mesh([0.0, 1.0, 3.0], [0.0, 2.0, 3.0], [0, 1, 2, 3]).cell_integrals(RegionwiseConstant(np.array([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0], [7.0, 8.0]])))
    assert plane.tolist() == [[[2.0, 3.0], [20.0, 14.0]], [[4.0, 4.0], [24.0, 16.0]]]


@pytest.mark.parametrize("word", ["slab", "cylinder", "sphere"])
def test_cell_integrals_of_a_symbolic_weight_is_the_closed_form_integral_of_the_measure(word: str) -> None:
    """Over the cells [0, 1], [1, 2] the integral of the weight 1 against the measure is the shell: (1, 1) on a slab, :math:`\\pi (1, 3)` on a cylinder,
    :math:`4\\pi/3 (1, 7)` on a sphere, and of the weight r the first moment: :math:`(1/2)(1, 3)`, :math:`2\\pi/3 (1, 7)`, :math:`\\pi (1, 15)`, written by hand."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.geometry.domain import Domain
    from orpheus.geometry.face import Face
    from orpheus.mesh.structured import StructuredMesh
    from orpheus.numerics.mesh_free_function import Symbolic

    coord = {"slab": CoordSystem.CARTESIAN, "cylinder": CoordSystem.CYLINDRICAL, "sphere": CoordSystem.SPHERICAL}[word]
    roles = {Face(0, -1): MirrorDeck(), Face(0, +1): MirrorDeck()} if word == "slab" else {Face(0, +1): 1}
    mesh = StructuredMesh.over(Domain.interval(coord, [0.0, 2.0], [0], roles), _cells_of(np.array([0.0, 1.0, 2.0])))
    one = {"slab": [1.0, 1.0], "cylinder": [np.pi, 3.0 * np.pi], "sphere": [4.0 * np.pi / 3.0, 28.0 * np.pi / 3.0]}[word]
    moment = {"slab": [0.5, 1.5], "cylinder": [2.0 * np.pi / 3.0, 14.0 * np.pi / 3.0], "sphere": [np.pi, 15.0 * np.pi]}[word]
    np.testing.assert_allclose(mesh.cell_integrals(Symbolic.of(1, 1)), [one, one], rtol=1e-14, atol=0.0)
    np.testing.assert_allclose(mesh.cell_integrals(Symbolic.of(Symbolic.r, 0))[0], moment, rtol=1e-14, atol=0.0)
    assert not mesh.cell_integrals(Symbolic.of(Symbolic.r, 0))[1].any()


def test_cell_integrals_refuses_a_table_of_the_wrong_region_count_and_a_symbolic_weight_above_one_axis() -> None:
    """A table whose rows are not the domain's regions (3 rows over 2 regions) raises ``ValueError`` under both interpreters (the refusal is a
    parse of the caller's input: read as a wrong table under ``-O``); a symbolic weight on the plane raises ``NotImplementedError``."""
    from orpheus.numerics.mesh_free_function import RegionwiseConstant, Symbolic

    mesh = _slab_mesh([0.0, 0.5, 1.0, 1.5, 2.0], [0, 1], [1.0])
    with pytest.raises(ValueError, match="the weight has 3 region"):
        mesh.cell_integrals(RegionwiseConstant(np.ones((3, 1))))
    with pytest.raises(NotImplementedError, match="#824"):
        _plane_mesh([0.0, 1.0], [0.0, 1.0], [0]).cell_integrals(Symbolic.of(1, 1))


def test_per_cell_and_distinct_ids_are_the_hand_tables() -> None:
    """``per_cell`` reads a per-region table out to the cells: regions (0, 1) of cells (0, 0, 1, 1) and the table (10, 20) give (10, 10, 20, 20);
    ``with_distinct_cell_ids`` makes each cell its own region and material in C order (0 .. 3), its measures and roles kept."""
    mesh = _slab_mesh([0.0, 0.5, 1.0, 1.5, 2.0], [7, 9], [1.0])
    assert mesh.per_cell(np.array([10, 20])).tolist() == [10, 10, 20, 20]
    distinct = mesh.with_distinct_cell_ids()
    assert distinct.region_ids.tolist() == [0, 1, 2, 3] and distinct.cell_materials.tolist() == [0, 1, 2, 3]
    assert distinct.measures[0].tobytes() == mesh.measures[0].tobytes() and distinct.domain.roles == mesh.domain.roles


def _the_same(a, b) -> bool:
    return np.asarray(a).tobytes() == np.asarray(b).tobytes() and np.asarray(a).shape == np.asarray(b).shape


@pytest.mark.parametrize("word", ["slab", "cylinder", "sphere"])
def test_the_member_verbs_equal_the_retiring_one_dimensional_mesh_bitwise(word: str) -> None:
    """Regression while ``Mesh1D`` exists (the hand tables above are the reading): on a mesh of three regions, 9 equal-volume cells, every verb
    of the retiring class and its successor give the same bytes."""
    from orpheus.geometry import CoordSystem, Domain, MirrorDeck
    from orpheus.mesh import CellsByCount, Mesher
    from orpheus.mesh.structured import StructuredMesh
    from orpheus.numerics.mesh_free_function import RegionwiseConstant, Symbolic
    from tests._harness.faces import by_face

    coord = {"slab": CoordSystem.CARTESIAN, "cylinder": CoordSystem.CYLINDRICAL, "sphere": CoordSystem.SPHERICAL}[word]
    domain = Domain.from_thicknesses(coord=coord, thicknesses=(0.5, 1.0, 0.5), mat_ids=(0, 1, 0), roles=by_face((0,) if word != "slab" else (MirrorDeck(), 0)))
    old = Mesher(domain).partition(CellsByCount.uniform_volume(3)).mesh
    new = StructuredMesh(domain, _cells_of(np.asarray(old.edges)), (np.asarray(old.volumes),))
    assert _the_same(new.volume_measure.nodes, old.volume_measure.nodes) and _the_same(new.volume_measure.weights, old.volume_measure.weights)
    assert new.volume_measure.support == old.volume_measure.support
    assert _the_same(new.indicator_basis().edges_per_axis[0], old.indicator_basis().edges_per_axis[0])
    assert new.indicator_basis().partition_of == old.indicator_basis().partition_of
    table = RegionwiseConstant(np.arange(6.0).reshape(3, 2) + 0.1)
    assert _the_same(new.cell_integrals(table), old.cell_integrals(table))
    for weight in (Symbolic.of(1, 1), Symbolic.of(Symbolic.r, Symbolic.r * 3)):
        assert _the_same(new.cell_integrals(weight), old.cell_integrals(weight))
    assert _the_same(new.per_cell(np.array([3, 5, 7])), old.per_cell(np.array([3, 5, 7])))
    assert _the_same(new.with_distinct_cell_ids().cell_materials, old.with_distinct_cell_ids().mat_ids)


def test_the_member_verbs_equal_the_retiring_two_dimensional_mesh_bitwise() -> None:
    """Regression while ``Mesh2D`` exists: its volume measure, indicator basis and distinct ids against the successor's, on a 3 x 2 plane."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import TranslationDeck
    from orpheus.geometry.face import Face
    from orpheus.mesh.structured import Mesh2D

    ex, ey = np.array([0.0, 1.0, 2.5, 3.0]), np.array([0.0, 1.0, 2.0])
    mat = np.array([[4, 7], [7, 4], [0, 0]])
    old = Mesh2D(ex, ey, mat, face_roles={Face(a, s): TranslationDeck() for a in (0, 1) for s in (-1, 1)}, coord=CoordSystem.CARTESIAN)
    new = _plane_mesh(ex, ey, mat.ravel().tolist())
    assert _the_same(new.volume_measure.nodes, old.volume_measure.nodes) and _the_same(new.volume_measure.weights, old.volume_measure.weights)
    assert all(_the_same(a, b) for a, b in zip(new.indicator_basis().edges_per_axis, old.indicator_basis().edges_per_axis))
    assert _the_same(new.with_distinct_cell_ids().cell_materials, old.with_distinct_cell_ids().mat_map)


# ── G9d, the Mesher's own meshes: ``CellEdges`` and ``Refined`` ─────────────────────────────────────────────────────────


@pytest.mark.parametrize("hollow", [False, True])
@pytest.mark.parametrize("word", ["slab", "cylinder", "sphere"])
def test_g9d_a_mesher_mesh_from_cell_edges_and_from_refined_is_a_structured_mesh_with_its_stored_measures(word: str, hollow: bool) -> None:
    """The mesh of the retiring ``Mesher`` over two intervals of materials (0, 1) by ``CellEdges`` (hand edges, the shell is the measure itself) and by
    ``2 * uniform_volume(3)`` and ``4 * uniform_width(2)`` (``Refined``: shares) constructs as a ``StructuredMesh`` that keeps the stored volumes bit for
    bit. The deviation of a stored volume from the integrated one, in ulp of :math:`c\\,T(r_{j+1})` (the unit of the constructor's band, :math:`2p+5`),
    is 0 for ``CellEdges``, positive for ``Refined`` on a curved body (the positive control: the shares are not the integrated measures) and within
    the band on all three words; the largest over this row's meshes is 1.25 (slab), 2.75 (cylinder) and 2.75 (sphere) ulp, against the bands 7, 9 and 11;
    a random population of 320 refined meshes per word, edges and rules drawn at random, reaches at most 2.0, 6.0 and 6.0."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.geometry.domain import Domain
    from orpheus.geometry.face import Face
    from orpheus.mesh.mesher import Mesher
    from orpheus.mesh.partition import CellEdges, CellsByCount
    from orpheus.mesh.structured import StructuredMesh

    coord = {"slab": CoordSystem.CARTESIAN, "cylinder": CoordSystem.CYLINDRICAL, "sphere": CoordSystem.SPHERICAL}[word]
    start = 0.4 if (hollow or word == "slab") else 0.0
    roles = {Face(0, +1): 2}
    if word == "slab":
        roles[Face(0, -1)] = MirrorDeck()
    elif hollow:
        roles[Face(0, -1)] = 1
    domain = Domain.interval(coord, [start, start + 1.1, start + 2.3], [0, 1], roles)
    p = {"slab": 1, "cylinder": 2, "sphere": 3}[word]
    first = np.array([start, start + 0.3, start + 0.45, start + 1.1])
    second = np.array([start + 1.1, start + 1.35, start + 2.3])
    rules = {
        "CellEdges": (CellEdges(first), CellEdges(second)),
        "Refined volume": 2 * CellsByCount.uniform_volume(3),
        "Refined width": 4 * CellsByCount.uniform_width(2),
    }
    largest = {}
    for name, rule in rules.items():
        old = Mesher(domain).partition(rule).mesh
        edges = np.asarray(old.edges)
        mesh = StructuredMesh(domain, _cells_of(edges), (np.asarray(old.volumes),))
        assert mesh.volumes.tobytes() == np.asarray(old.volumes).tobytes()
        integrated = StructuredMesh.over(domain, _cells_of(edges)).volumes
        constant = float(domain.quotient.orbit_volume.constant)
        off = np.abs(mesh.volumes - integrated) / np.spacing(constant * edges[1:] ** p)
        largest[name] = float(off.max())
        assert largest[name] <= 2 * p + 5
    assert largest["CellEdges"] == 0.0
    if word != "slab":
        assert max(largest["Refined volume"], largest["Refined width"]) > 0.0
    assert max(largest.values()) < {"slab": 1.5, "cylinder": 3.0, "sphere": 3.0}[word]


# ── the amend round: the band at the scale of the compared quantity, exactness, the axis verbs, the names ─────────────────


def _slab_domain(lo: float, hi: float):
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.geometry.domain import Domain
    from orpheus.geometry.face import Face

    return Domain.interval(CoordSystem.CARTESIAN, [lo, hi], [0], {Face(0, -1): MirrorDeck(), Face(0, +1): MirrorDeck()})


def _equal_share_cells(lo: float, hi: float, n: int):
    """The edges and the stored equal shares of ``n`` cells of the slab ``[lo, hi]`` by the interval rule of the mesher (the rule's own output)."""
    from orpheus.mesh.partition import CellsByCount

    return CellsByCount.uniform_volume(n).cells(_slab_domain(lo, hi), (lo, hi))


def _plane_free(ex, ey, measures):
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import TranslationDeck
    from orpheus.geometry.domain import Domain, orbit_space_of
    from orpheus.geometry.face import Face
    from orpheus.mesh.structured import StructuredMesh
    from orpheus.values.content import FrozenMapping

    cells = _cells_of(np.asarray(ex, dtype=float), np.asarray(ey, dtype=float))
    roles = FrozenMapping({Face(a, s): TranslationDeck() for a in (0, 1) for s in (-1, 1)})
    return StructuredMesh(Domain(orbit_space_of(CoordSystem.CARTESIAN, 2), cells, (0,) * ((len(ex) - 1) * (len(ey) - 1)), roles), cells, measures)


def _one_dimensional_mesh(lo: float, hi: float, edges, volumes):
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.geometry.face import Face
    from orpheus.mesh.structured import Mesh1D

    e = np.asarray(edges, dtype=float)
    return Mesh1D(
        coord=CoordSystem.CARTESIAN, edges=e, volumes=np.asarray(volumes, dtype=float), region_ids=np.zeros(len(e) - 1, dtype=int),
        region_materials=(0,), face_roles={Face(0, -1): MirrorDeck(), Face(0, +1): MirrorDeck()},
    )


@pytest.mark.catches("ERR-133")
def test_the_band_has_one_function_that_both_classes_call() -> None:
    """The band of ``2p + 5`` ulp and its unit are stated by ONE function, ``_measure_band``, and ``Mesh1D`` and ``StructuredMesh`` both call it; the twin
    ``_volume_ulps`` and ``_measure_ulps`` are gone. An AST read finds the one definition and the two callers."""
    import ast as _ast
    import orpheus.mesh.structured as module

    tree = _ast.parse(pathlib.Path(module.__file__).read_text())
    defined = {n.name for n in _ast.walk(tree) if isinstance(n, _ast.FunctionDef)}
    assert "_measure_band" in defined and not defined & {"_volume_ulps", "_measure_ulps"}
    callers = set()
    for cls in (n for n in tree.body if isinstance(n, _ast.ClassDef)):
        if any(isinstance(c, _ast.Call) and getattr(c.func, "id", "") == "_measure_band" for c in _ast.walk(cls)):
            callers.add(cls.name)
    assert callers == {"Mesh1D", "StructuredMesh"}
    # the band of one slab, cylinder and sphere by hand: 2 p + 5
    unit, band = module._measure_band(np.array([0.5, 1.0, 2.0]), 2, 3.0)
    assert band == 9 and unit.shape == (2,)


@pytest.mark.catches("ERR-133")
def test_a_wrong_measure_on_a_wholly_negative_slab_refuses_on_both_classes() -> None:
    """The slab [-2, -1] in 4 cells: a stored measure 100 times its width is not the measure of the cell. The unit is the spacing of the magnitude of the compared
    quantity (np.spacing of a negative number is negative, so every positive measure was admitted); the exact measures build."""
    from orpheus.mesh.structured import StructuredMesh

    edges = np.linspace(-2.0, -1.0, 5)
    domain = _slab_domain(-2.0, -1.0)
    StructuredMesh(domain, _cells_of(edges), (np.diff(edges),))
    with pytest.raises(ValueError, match="ulp off"):
        StructuredMesh(domain, _cells_of(edges), (100.0 * np.diff(edges),))
    _one_dimensional_mesh(-2.0, -1.0, edges, np.diff(edges))
    with pytest.raises(ValueError, match="ulp off"):
        _one_dimensional_mesh(-2.0, -1.0, edges, 100.0 * np.diff(edges))


@pytest.mark.catches("ERR-133")
@pytest.mark.parametrize("n", [10, 400])
def test_a_legal_equal_volume_slab_across_zero_builds_on_both_classes(n: int) -> None:
    """The slab [-3, 3] in 10 and in 400 equal cells, shares as the interval rule stores them (their edge 0 gives a unit of 5e-324 at a right edge of 0): the
    stored measures are inside the band at the scale of the interval's ends, and both classes build them."""
    from orpheus.mesh.structured import StructuredMesh

    edges, shares = _equal_share_cells(-3.0, 3.0, n)
    StructuredMesh(_slab_domain(-3.0, 3.0), _cells_of(edges), (shares,))
    _one_dimensional_mesh(-3.0, 3.0, edges, shares)


@pytest.mark.catches("ERR-133")
def test_a_wrong_measure_on_a_box_centred_on_the_origin_refuses_and_the_right_ones_build() -> None:
    """The plane box [-0.63, 0.63] x [-0.63, 0.63] in 3 x 3 cells: the widths build, and one measure of 5.0 on the first cell (the width is 0.42) refuses."""
    edges = np.linspace(-0.63, 0.63, 4)
    good = (np.diff(edges), np.diff(edges))
    _plane_free(edges, edges, good)
    bad = np.diff(edges).copy()
    bad[0] = 5.0
    with pytest.raises(ValueError, match="ulp off"):
        _plane_free(edges, edges, (bad, np.diff(edges)))


@pytest.mark.catches("ERR-133")
def test_the_band_on_a_translated_slab_is_two_p_plus_five_ulp_of_the_ends_magnitude_and_is_two_edged() -> None:
    """The slab [2, 4] in 4 cells: a measure 6 ulp (one band-step inside 7) of the end magnitude 4.0 off admits, 8 ulp refuses, on cell 0 whose own edge (2.5) has a
    smaller spacing than the ends': the unit of a translation axis is the spacing of the larger end of the box, the scale the edges were placed at."""
    from orpheus.mesh.structured import StructuredMesh

    edges = np.linspace(2.0, 4.0, 5)
    domain = _slab_domain(2.0, 4.0)
    spacing = np.spacing(4.0)
    for k, admitted in ((6.0, True), (-6.0, True), (8.0, False), (-8.0, False)):
        moved = np.diff(edges).copy()
        moved[0] += k * spacing
        if admitted:
            StructuredMesh(domain, _cells_of(edges), (moved,))
        else:
            with pytest.raises(ValueError, match="ulp off"):
                StructuredMesh(domain, _cells_of(edges), (moved,))


# ── exactness of the cells against the regions ────────────────────────────────────────────────────────────────────────────


def test_is_exact_says_whether_a_cell_straddles_a_region_cut_by_hand_tables() -> None:
    """The slab [0, 2] of regions cut at 1: cells cut at 0, 0.5, 1, 1.5, 2 hold every cut as an edge, so no cell straddles (exact); cells cut at 0, 0.9, 2 do
    not (the cell [0.9, 2] holds the cut inside); and a cell edge one ulp above the cut 1.0 is NOT the cut (the comparison is bitwise): the cell [0.5, 1+ulp] straddles. The
    pin cell (square cells over concentric rings, cut at the radii) is not exact: the cell that holds the circle of radius 0.9 straddles it. A mesh of the mesher is exact."""
    from orpheus.mesh import CellsByCount, Mesher

    assert _slab_mesh([0.0, 0.5, 1.0, 1.5, 2.0], [0, 1], [1.0]).is_exact is True
    assert _slab_mesh([0.0, 0.9, 2.0], [0, 1], [1.0]).is_exact is False
    assert _slab_mesh([0.0, 0.5, float(np.nextafter(1.0, 2.0)), 1.5, 2.0], [0, 1], [1.0]).is_exact is False
    assert _slab_mesh([0.0, 0.5, 2.0]).is_exact is True  # a domain of one region has no cut

    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import TranslationDeck
    from orpheus.geometry.domain import Domain, orbit_space_of
    from orpheus.geometry.face import Face
    from orpheus.geometry.region_partition import Box, RegionPartition
    from orpheus.mesh.structured import StructuredMesh
    from orpheus.values.content import FrozenMapping

    pitch = 3.6
    edges = np.linspace(0.0, pitch, 9)
    domain = Domain(
        orbit_space_of(CoordSystem.CARTESIAN, 2), RegionPartition.shells((0, 1), (pitch / 2, pitch / 2), (0.9, 1.1), Box((0.0, 0.0), (pitch, pitch))),
        (2, 1, 0), FrozenMapping({Face(a, s): TranslationDeck() for a in (0, 1) for s in (-1, 1)}),
    )
    assert StructuredMesh.over(domain, _cells_of(edges, edges)).is_exact is False
    sphere = _body("sphere")
    assert Mesher(sphere).partition(CellsByCount.uniform_volume(3)).mesh.N == 6  # a mesher mesh: its interval cuts are cell edges by construction
    assert StructuredMesh.over(sphere, _cells_of(np.array([0.0, 0.5, 1.0, 1.35, 1.7]))).is_exact is True


def test_the_regionwise_integral_on_a_mesh_that_is_not_exact_is_refused_and_the_symbolic_one_is_the_exact_integral() -> None:
    """The slab [0, 2] of regions (0, 1) cut at 1, cells cut at 0.9: the regionwise table (1, 3) would give the staircase (0.9, 3.3) for cell [0.9, 2] where the
    integral is 0.1 + 3.0 = 3.1 (6.45 percent off); the arm refuses with ``NotImplementedError`` (an unconditional raise: under ``-O`` a wrong table is silent) that names the cell
    cut by a region boundary. The symbolic weight of the same function (a Piecewise step) integrates exactly: (0.9, 3.1). The docstring carries a SCOPE-BOUNDARY with its three fields."""
    import inspect

    import sympy

    from orpheus.mesh.structured import StructuredMesh
    from orpheus.numerics.mesh_free_function import RegionwiseConstant, Symbolic

    mesh = _slab_mesh([0.0, 0.9, 2.0], [0, 1], [1.0])
    with pytest.raises(NotImplementedError, match="cell cut by a region boundary"):
        mesh.cell_integrals(RegionwiseConstant(np.array([[1.0], [3.0]])))
    step = sympy.Piecewise((1, Symbolic.r < 1), (3, True))
    np.testing.assert_allclose(mesh.cell_integrals(Symbolic.of(step, 0))[0], [0.9, 3.1], rtol=1e-14, atol=0.0)
    doc = inspect.getdoc(StructuredMesh.cell_integrals).lower()
    assert "scope-boundary[" in doc and all(field in doc for field in ("machinery:", "ruling:", "revisit:"))


# ── the axis verbs and the names ──────────────────────────────────────────────────────────────────────────────────────────


def test_the_per_axis_reads_are_methods_of_the_axis_and_no_attribute_bears_an_old_name() -> None:
    """``edges_along``, ``widths_along`` and ``centres_along`` return the arrays of one axis (the slab cut at 0, 1, 3: edges (0, 1, 3), widths (1, 2), centres (0.5, 2); the
    plane adds y cut at 0, 2: edges (0, 2)), read-only. The old names ``edges``, ``widths``, ``centres`` and ``centers`` are bound to nothing, so a stale read raises
    ``AttributeError`` (``mesh.edges[-1]`` meant a float on the one-dimensional mesh and would silently mean an array). An AST read of the class finds no attribute, property,
    method or ``__setattr__`` target of those names, and the same read finds ``edges`` on ``Mesh1D`` (the positive control)."""
    import ast as _ast
    import orpheus.mesh.structured as module

    mesh = _plane_mesh([0.0, 1.0, 3.0], [0.0, 2.0], [0, 0])
    assert mesh.edges_along(0).tolist() == [0.0, 1.0, 3.0] and mesh.edges_along(1).tolist() == [0.0, 2.0]
    assert mesh.widths_along(0).tolist() == [1.0, 2.0] and mesh.centres_along(0).tolist() == [0.5, 2.0] and mesh.centres_along(1).tolist() == [1.0]
    assert not mesh.edges_along(0).flags.writeable
    for old in ("edges", "widths", "centres", "centers"):
        with pytest.raises(AttributeError):
            getattr(mesh, old)

    def names(cls: "_ast.ClassDef") -> set[str]:
        """The attribute names a class defines: its class-level annotated names, assignments and methods, the targets of ``self.x = ...``, the names written to
        ``object.__setattr__(self, "x", ...)`` and the first entries of the ``("x", value)`` pairs a ``for`` loop stores (a local variable is not an attribute)."""
        found: set[str] = set()
        for stmt in cls.body:
            if isinstance(stmt, _ast.AnnAssign) and isinstance(stmt.target, _ast.Name):
                found.add(stmt.target.id)
            elif isinstance(stmt, (_ast.FunctionDef, _ast.AsyncFunctionDef)):
                found.add(stmt.name)
            elif isinstance(stmt, _ast.Assign):
                found.update(t.id for t in stmt.targets if isinstance(t, _ast.Name))
        for node in _ast.walk(cls):
            if isinstance(node, _ast.Assign):
                found.update(t.attr for t in node.targets if isinstance(t, _ast.Attribute))
            elif isinstance(node, _ast.Call) and getattr(node.func, "attr", "") == "__setattr__" and len(node.args) >= 2 and isinstance(node.args[1], _ast.Constant):
                found.add(node.args[1].value)
            elif isinstance(node, _ast.For) and isinstance(node.iter, _ast.Tuple):
                found.update(
                    pair.elts[0].value for pair in node.iter.elts
                    if isinstance(pair, _ast.Tuple) and pair.elts and isinstance(pair.elts[0], _ast.Constant) and isinstance(pair.elts[0].value, str)
                )
        return found

    tree = _ast.parse(pathlib.Path(module.__file__).read_text())
    classes = {n.name: n for n in tree.body if isinstance(n, _ast.ClassDef)}
    assert "edges" in names(classes["Mesh1D"])
    assert not names(classes["StructuredMesh"]) & {"edges", "widths", "centres", "centers"}


@pytest.mark.parametrize("bad", [-1, 2, 7, True, 1.0, "0", None])
def test_the_axis_of_a_per_axis_read_is_parsed(bad) -> None:
    """The three per-axis reads and ``axis_measure`` take an integer axis of ``0 .. ndim - 1``; a negative index does not read from the end (``-1`` is refused, not the last
    axis), and a bool, a float, a string and ``None`` are refused by name."""
    mesh = _plane_mesh([0.0, 1.0, 3.0], [0.0, 2.0], [0, 0])
    expected = ValueError if isinstance(bad, int) and not isinstance(bad, bool) else TypeError
    for read in (mesh.edges_along, mesh.widths_along, mesh.centres_along, mesh.axis_measure):
        with pytest.raises(expected, match="axis"):
            read(bad)


def test_the_axis_measure_is_the_centres_with_the_stored_weights_and_the_volume_weights_are_their_outer_product_bitwise() -> None:
    """``axis_measure(a)`` is a derived read: the atoms are the cell centres of the axis and the weights the stored array of that axis (the same bytes), on
    ``RealSpace(1)``. The weights of ``volume_measure`` are the outer product of the axis weights, folded left to right, bit for bit: on the slab, the cylinder, a 2-D box, the
    (r, z) mesh of the cylinder and a 3-D box (the products written here by hand with ``np.multiply.outer``)."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck, TranslationDeck
    from orpheus.geometry.domain import Domain, face_inventory, orbit_space_of
    from orpheus.geometry.manifold import RealSpace
    from orpheus.mesh.structured import StructuredMesh
    from orpheus.values.content import FrozenMapping

    rng = np.random.default_rng(23)
    meshes = [StructuredMesh.over(_body("slab"), _cells_of(np.linspace(0.0, 2.0, 7))), StructuredMesh.over(_body("cylinder"), _cells_of(np.array([0.0, 0.3, 0.9, 1.7])))]
    for coord, d in ((CoordSystem.CARTESIAN, 2), (CoordSystem.CYLINDRICAL, 2), (CoordSystem.CARTESIAN, 3)):
        axes = [np.concatenate([[0.0], np.cumsum(rng.uniform(0.1, 1.0, n))]) for n in (3, 4, 2)[:d]]
        space = orbit_space_of(coord, d)
        cells = _cells_of(*axes)
        roles = FrozenMapping({face: k + 1 for k, face in enumerate(face_inventory(space, cells.box))})
        meshes.append(StructuredMesh.over(Domain(space, cells, (0,) * int(np.prod([len(a) - 1 for a in axes])), roles), cells))
    for mesh in meshes:
        weights = [mesh.axis_measure(a).weights for a in range(mesh.ndim)]
        for a in range(mesh.ndim):
            axis = mesh.axis_measure(a)
            assert axis.weights.tobytes() == mesh.measures[a].tobytes() and axis.nodes.tobytes() == mesh.centres_along(a).tobytes() and axis.support == RealSpace(1)
        product = weights[0]
        for w in weights[1:]:
            product = np.multiply.outer(product, w)
        assert mesh.volume_measure.weights.tobytes() == product.ravel().tobytes()


# ── hand tables that outlive the retiring classes ────────────────────────────────────────────────────────────────────────


def test_a_regionwise_table_is_read_through_the_regions_and_not_the_materials_on_a_curved_body() -> None:
    """The cylinder [0, 3] of three regions A|B|A with materials (1, 0, 1), cells of one width 1 (one per region): the table rows (10, 20, 30) belong to the REGIONS
    0, 1, 2, so the cell integrals are the rows times the shells :math:`\\pi (1, 3, 5)`: (10 pi, 60 pi, 150 pi). A reader of the materials would read rows (20, 10, 20); a
    reader of the widths would drop the pi and the 3 and 5."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.domain import Domain
    from orpheus.geometry.face import Face
    from orpheus.mesh.structured import StructuredMesh
    from orpheus.numerics.mesh_free_function import RegionwiseConstant

    domain = Domain.interval(CoordSystem.CYLINDRICAL, [0.0, 1.0, 2.0, 3.0], [1, 0, 1], {Face(0, +1): 1})
    mesh = StructuredMesh.over(domain, _cells_of(np.array([0.0, 1.0, 2.0, 3.0])))
    out = mesh.cell_integrals(RegionwiseConstant(np.array([[10.0], [20.0], [30.0]])))
    np.testing.assert_allclose(out, [[10.0 * np.pi, 60.0 * np.pi, 150.0 * np.pi]], rtol=4e-16, atol=0.0)
    assert mesh.cell_materials.tolist() == [1, 0, 1] and mesh.region_ids.tolist() == [0, 1, 2]


def test_the_two_dimensional_volume_measure_has_the_ij_node_order_by_hand() -> None:
    """The plane of x cut at 0, 1, 3 and y cut at 0, 2, 3 (two cells along y): the atoms are (0.5, 1), (0.5, 2.5), (2, 1), (2, 2.5), the first axis slowest (``ij`` order),
    of weights 2, 1, 4, 2 (an ``xy`` order would give (0.5, 1), (2, 1), (0.5, 2.5), (2, 2.5))."""
    measure = _plane_mesh([0.0, 1.0, 3.0], [0.0, 2.0, 3.0], [0, 0, 0, 0]).volume_measure
    assert measure.nodes.tolist() == [[0.5, 1.0], [0.5, 2.5], [2.0, 1.0], [2.0, 2.5]]
    assert measure.weights.tolist() == [2.0, 1.0, 4.0, 2.0]


# ── the facts the docstrings state, read at the object ───────────────────────────────────────────────────────────────────


def test_region_ids_are_derived_at_construction_with_the_materials() -> None:
    """``region_ids`` is read-only data derived with ``cell_materials`` when the mesh is built, not a property that locates the centres again on every read: two reads
    are the same object, and the array is not writable."""
    mesh = _slab_mesh([0.0, 0.5, 1.0, 1.5, 2.0], [0, 1], [1.0])
    assert mesh.region_ids is mesh.region_ids and not mesh.region_ids.flags.writeable
    assert mesh.region_ids.dtype == np.int_ and mesh.region_ids.tolist() == [0, 0, 1, 1]


def test_the_areas_refusal_above_one_axis_is_a_tagged_scope_boundary_and_an_unconditional_raise() -> None:
    """``areas`` of a mesh of two axes raises ``ValueError`` under both interpreters (under ``-O`` a missing refusal would return the area of axis 0 alone), and its
    docstring carries a ``SCOPE-BOUNDARY`` with its machinery, ruling and revisit lines."""
    import inspect

    from orpheus.mesh.structured import StructuredMesh

    with pytest.raises(ValueError, match="one axis"):
        _plane_mesh([0.0, 1.0], [0.0, 1.0], [0]).areas
    doc = inspect.getdoc(StructuredMesh.areas).lower()
    assert "scope-boundary[" in doc and all(field in doc for field in ("machinery:", "ruling:", "revisit:"))


def test_the_second_axis_symbolic_refusal_and_its_twin_cite_issue_824_and_the_edge_rows_stay() -> None:
    """The ELEGANCE-DEBT tags of the refusal of a symbolic weight above one axis, on ``StructuredMesh`` and on ``Mesh2D``, cite the issue that prices it (#824) and not #569;
    the refusal's message cites it; and the two debt-ledger edge rows of ``StructuredMesh`` (to ``RegionwiseConstant`` and ``Symbolic``) stand."""
    import inspect
    import tomllib

    from orpheus.mesh.structured import Mesh2D, StructuredMesh
    from orpheus.numerics.mesh_free_function import Symbolic

    for cls in (StructuredMesh, Mesh2D):
        doc = inspect.getdoc(cls.cell_integrals)
        tag = doc[doc.index("ELEGANCE-DEBT[guard]"):][:40]
        assert "#824" in tag and "#569" not in tag
    with pytest.raises(NotImplementedError, match="#824"):
        _plane_mesh([0.0, 1.0], [0.0, 1.0], [0]).cell_integrals(Symbolic.of(1, 1))
    root = pathlib.Path(__file__).resolve().parents[3]
    edges = tomllib.loads((root / "docs/architecture/concept_debt.toml").read_text())["edge"]
    mine = {e["dst"].rsplit("::", 1)[1] for e in edges if e["src"].endswith("structured.py::StructuredMesh")}
    assert mine == {"RegionwiseConstant", "Symbolic"}


def test_the_members_that_keep_their_names_have_the_type_of_the_old_member_on_a_body_of_one_axis() -> None:
    """``volumes``, ``region_ids`` and ``areas`` of the one-dimensional mesh were float, int and float arrays of one dimension; the successors read the same shape and
    dtype on a body of one axis (``cell_materials`` is the successor of ``mat_ids`` and the flat read of the old two-dimensional ``mat_ids`` is its ``ravel``)."""
    from orpheus.mesh import CellsByCount, Mesher

    domain = _body("cylinder")
    old = Mesher(domain).partition(CellsByCount.uniform_volume(4)).mesh
    from orpheus.mesh.structured import StructuredMesh

    new = StructuredMesh(domain, _cells_of(np.asarray(old.edges)), (np.asarray(old.volumes),))
    for name, theirs in (("volumes", old.volumes), ("region_ids", old.region_ids), ("areas", old.areas)):
        mine = getattr(new, name)
        assert (mine.dtype, mine.ndim, mine.shape) == (theirs.dtype, theirs.ndim, theirs.shape), name
    assert new.cell_materials.dtype == old.mat_ids.dtype and new.cell_materials.shape == old.mat_ids.shape


# ── the bounds of a radial level: a hole, an outer end, a tie ─────────────────────────────────────────────────────────────


def _roles_of(quotient, box):
    from orpheus.geometry.domain import face_inventory
    from orpheus.values.content import FrozenMapping

    return FrozenMapping({f: 1 for f in face_inventory(quotient, box)})


def _hole_domain(lower: float, upper=None):
    """The box [0, 3]^2 of one region: the points at a distance from (1.5, 1.5) between ``lower`` and ``upper`` (a hole inside ``lower``, nothing beyond ``upper``)."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.domain import Domain, orbit_space_of
    from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition, Unbounded

    box = Box((0.0, 0.0), (3.0, 3.0))
    ring = LevelCuts(Level.radial((0, 1), (1.5, 1.5)), (), Bounded(lower), Unbounded() if upper is None else Bounded(upper))
    space = orbit_space_of(CoordSystem.CARTESIAN, 2)
    return Domain(space, RegionPartition((ring,), box), (0,), _roles_of(space, box))


def test_a_cell_over_the_hole_of_the_domain_makes_the_mesh_not_exact_and_the_regionwise_integral_is_refused() -> None:
    """The box [0, 3]^2 with a hole of radius 0.2 at its centre, cut in 2 x 2 cells that all meet at the centre: every cell holds part of the hole, so the mesh is NOT exact
    and the regionwise integral (which would total the box, 9.0, where the region holds 9 - 0.04 pi = 8.8743) is refused. The same cells over the box with no hole read exact."""
    from orpheus.mesh.structured import StructuredMesh
    from orpheus.numerics.mesh_free_function import RegionwiseConstant

    mesh = StructuredMesh.over(_hole_domain(0.2), _cells_of(np.array([0.0, 1.5, 3.0]), np.array([0.0, 1.5, 3.0])))
    assert mesh.is_exact is False
    with pytest.raises(NotImplementedError, match="cell cut by a region boundary"):
        mesh.cell_integrals(RegionwiseConstant(np.ones((1, 1))))
    # no hole (a lower end of 0) and no cut: the same cells read exact
    assert StructuredMesh.over(_hole_domain(0.0), _cells_of(np.array([0.0, 1.5, 3.0]), np.array([0.0, 1.5, 3.0]))).is_exact is True


def test_a_cell_beyond_the_outer_end_of_a_radial_level_makes_the_mesh_not_exact() -> None:
    """The region is the disc of radius 1.2 about (1.5, 1.5) in the box [0, 3]^2: every 2 x 2 cell has its centre (distance 1.06) in the disc, so the domain gives it a material,
    but its far corner (distance 2.12) is outside the support, so the cell lies partly outside the domain and the mesh is not exact."""
    from orpheus.mesh.structured import StructuredMesh

    mesh = StructuredMesh.over(_hole_domain(0.0, 1.2), _cells_of(np.array([0.0, 1.5, 3.0]), np.array([0.0, 1.5, 3.0])))
    assert mesh.is_exact is False


def test_a_mesh_that_refines_a_hollow_body_is_exact_and_its_volumes_are_the_hand_shells() -> None:
    """The hollow cylinder [1, 3] (a hole of radius 1 inside) in cells cut at 1, 1.5, 2, 3 holds no cell over the hole (the first cell starts exactly at the edge of the
    hole): exact, and the volumes are pi (r_{j+1}^2 - r_j^2) = 1.25 pi, 1.75 pi, 5 pi; the regionwise integral of the table (2, 3) is 2 and 3 times them."""
    import math

    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.domain import Domain
    from orpheus.geometry.face import Face
    from orpheus.mesh.structured import StructuredMesh
    from orpheus.numerics.mesh_free_function import RegionwiseConstant

    domain = Domain.interval(CoordSystem.CYLINDRICAL, [1.0, 2.0, 3.0], [0, 1], {Face(0, +1): 1, Face(0, -1): 1})
    mesh = StructuredMesh.over(domain, _cells_of(np.array([1.0, 1.5, 2.0, 3.0])))
    assert mesh.is_exact is True
    np.testing.assert_allclose(mesh.volumes, [1.25 * math.pi, 1.75 * math.pi, 5.0 * math.pi], rtol=4e-16, atol=0.0)
    np.testing.assert_allclose(mesh.cell_integrals(RegionwiseConstant(np.array([[2.0], [3.0]])))[0], [2.5 * math.pi, 3.5 * math.pi, 15.0 * math.pi], rtol=4e-16, atol=0.0)


def _tie_mesh(x: float):
    """The box [0, 3]^2 with the region of the points within 1 of the line x = 1.5 (a one-axis radial level about 1.5, cut at 1), cells cut at 0.5, ``x`` along x."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.domain import Domain, orbit_space_of
    from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition, Unbounded
    from orpheus.mesh.structured import StructuredMesh

    box = Box((0.0, 0.0), (3.0, 3.0))
    regions = RegionPartition((LevelCuts(Level.radial((0,), (1.5,)), (1.0,), Bounded(0.0), Unbounded()),), box)
    space = orbit_space_of(CoordSystem.CARTESIAN, 2)
    return StructuredMesh.over(Domain(space, regions, (0, 1), _roles_of(space, box)), _cells_of(np.array([0.0, 0.5, x, 3.0]), np.array([0.0, 3.0])))


def test_a_cell_edge_tangent_to_a_radial_cut_is_exact_and_one_ulp_inside_it_straddles() -> None:
    """The cut is the distance 1 from the line x = 1.5, that is the points x = 0.5 and x = 2.5; a cell whose far edge is exactly 2.5 (tangent: it reaches the cut and no
    further) does not straddle, the same edge one ulp lower (2.5 - ulp, whose cell [x, 3] reaches strictly nearer than the cut and strictly farther) does, and so does one ulp higher
    (the cell [0.5, x] then reaches strictly beyond the cut). The readings differ by one ulp, inside the rounding of the squared distance, so only the exact comparison decides them."""
    x = 2.5
    assert _tie_mesh(x).is_exact is True
    assert _tie_mesh(float(np.nextafter(x, 0.0))).is_exact is False
    assert _tie_mesh(float(np.nextafter(x, 3.0))).is_exact is False


def test_the_band_of_a_translation_axis_carries_the_constant_of_the_axis_on_a_mirror_folded_plane() -> None:
    """The plane folded by x to -x, box [0, 3] x [0, 2] in 100 cells along x: the cell measure along x is 2 (the Weyl order) times the width, so the unit is the spacing of
    c max |T| = 2 * 3 = 6.0; a first measure 6 units off the share admits, 8 units off refuses, and 1.5 times it refuses. A unit that dropped the constant (spacing of 3.0, half as
    large) would read the 6 units as 12 and refuse."""
    from orpheus.geometry.domain import Domain
    from orpheus.mesh.structured import StructuredMesh
    from orpheus.geometry.region_partition import Box
    from tests.gates.geometry._folded_planes import folded_plane

    n = 100
    ex = np.array([3.0 * j / n for j in range(n)] + [3.0])
    ey = np.array([0.0, 0.5, 2.0])
    cells = _cells_of(ex, ey)
    quotient = folded_plane("fold-x")
    domain = Domain(quotient, cells, (0,) * (n * 2), _roles_of(quotient, cells.box))
    share = np.full(n, 2.0 * 3.0 / n)
    spacing = np.spacing(6.0)
    for moved, admitted in ((6.0 * spacing, True), (-6.0 * spacing, True), (8.0 * spacing, False), (-8.0 * spacing, False)):
        measures = share.copy()
        measures[0] += moved
        if admitted:
            StructuredMesh(domain, cells, (measures, np.diff(ey)))
        else:
            with pytest.raises(ValueError, match="ulp off"):
                StructuredMesh(domain, cells, (measures, np.diff(ey)))
    measures = share.copy()
    measures[0] *= 1.5
    with pytest.raises(ValueError, match="ulp off"):
        StructuredMesh(domain, cells, (measures, np.diff(ey)))


def test_the_regions_and_the_materials_of_the_cells_are_derived_from_one_locate_of_the_centres() -> None:
    """One call of ``RegionPartition.locate`` per construction (the materials are the domain's table read at the region ids), and a mesh whose centre falls in a hole of the domain
    is refused when it is built."""
    from orpheus.geometry.region_partition import RegionPartition
    from orpheus.mesh.structured import StructuredMesh

    calls = []
    original = RegionPartition.locate
    RegionPartition.locate = lambda self, points: (calls.append(1), original(self, points))[1]  # type: ignore[method-assign]
    try:
        _plane_mesh([0.0, 1.0, 2.0], [0.0, 1.0, 3.0], [0, 1, 1, 0])
    finally:
        RegionPartition.locate = original  # type: ignore[method-assign]
    assert len(calls) == 1
    with pytest.raises(ValueError, match="outside the domain.s support"):
        StructuredMesh.over(_hole_domain(0.5), _cells_of(np.array([0.0, 1.0, 2.0, 3.0]), np.array([0.0, 1.0, 2.0, 3.0])))


def _ends_mesh(box_x: tuple, edges_x: list, lower: float, upper):
    """The plane box ``box_x`` x [0, 4] with one region, the points whose distance from the origin lies between ``lower`` and ``upper``; cells cut at ``edges_x`` along x."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.domain import Domain, orbit_space_of
    from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition, Unbounded
    from orpheus.mesh.structured import StructuredMesh

    box = Box((box_x[0], 0.0), (box_x[1], 4.0))
    ring = LevelCuts(Level.radial((0, 1), (0.0, 0.0)), (), Bounded(lower), Unbounded() if upper is None else Bounded(upper))
    space = orbit_space_of(CoordSystem.CARTESIAN, 2)
    return StructuredMesh.over(Domain(space, RegionPartition((ring,), box), (0,), _roles_of(space, box)), _cells_of(np.array(edges_x), np.array([0.0, 4.0])))


def test_a_hole_or_an_outer_end_that_intrudes_by_one_ulp_makes_the_mesh_not_exact_and_one_that_touches_the_box_is_refused() -> None:
    """The exact tie at a bounded end (an end that touches the box is refused by the partition, so the tie that is reachable is the one-ulp intrusion), on the distance from the origin. The box [1, 3] x [0, 4] in the cells [1, 2], [2, 3]: the nearest point of the box is (1, 0), at the distance
    1, so a lower end of 1.0 is refused as idle (no hole) and a lower end one ulp above puts a hole of one ulp in the first cell (not exact, though the float comparison of the squared
    distances is within rounding of a tie). The box [0, 3] x [0, 4] in the cells [0, 1.5], [1.5, 3]: the farthest point is (3, 4), at the distance 5, so an upper end of 5.0 is idle and
    one ulp below it leaves one ulp of the second cell beyond the support (not exact)."""
    one_up = float(np.nextafter(1.0, 2.0))
    assert _ends_mesh((1.0, 3.0), [1.0, 2.0, 3.0], one_up, None).is_exact is False
    assert _ends_mesh((0.0, 3.0), [0.0, 1.5, 3.0], 0.0, float(np.nextafter(5.0, 0.0))).is_exact is False
    with pytest.raises(ValueError, match=r"lower end Bounded\(1\.0\), which no point of the box lies below"):
        _ends_mesh((1.0, 3.0), [1.0, 2.0, 3.0], 1.0, None)
    with pytest.raises(ValueError, match=r"upper end Bounded\(5\.0\), which no point of the box passes"):
        _ends_mesh((0.0, 3.0), [0.0, 1.5, 3.0], 0.0, 5.0)


def test_a_centre_beyond_a_bounded_upper_end_is_refused_by_the_domains_admission_and_not_restated_in_the_mesh() -> None:
    """The cell centres (0.75, 2) and (2.25, 2) against the upper end 0.5 of the distance from the origin: the centre lies outside the domain's support, so the mesh cannot be built; the
    refusal is the domain's own (``Domain.region_at``), a typed ``ValueError`` that names the support, and the mesh module holds no second statement of it."""
    import inspect

    from orpheus.mesh import structured

    with pytest.raises(ValueError, match=r"outside the domain's support \(in a hole, or beyond a bounded end\)"):
        _ends_mesh((0.0, 3.0), [0.0, 1.5, 3.0], 0.0, 0.5)
    assert "lies in no region" not in inspect.getsource(structured)
