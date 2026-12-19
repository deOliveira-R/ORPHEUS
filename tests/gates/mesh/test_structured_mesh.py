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
    outer = np.spacing(constant * edges[1:] ** p)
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
    Mutation: ``constant * exponent * r**(p-1)`` (two roundings where the closed form has one) reddens the sphere row."""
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
