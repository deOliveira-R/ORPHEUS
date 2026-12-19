"""Gates of the Monte Carlo and MoC locators: each of their four routines is a delegate of the partition's one interval body.

Today MC holds three point locators (the concentric pin cell, the slab pin cell and ``MCMesh`` ``material_id_at``) and MoC one
(``_identify_region``), each with its own search of the cuts. Two of the MC three give an interface point to the outer region and
two answer a point outside the pitch box without refusing it; MoC adds ``1e-12`` to every radius. The unit makes the four call the
partition's point form (``RegionPartition.locate_point`` and ``LevelCuts.interval_at``), which reads inner-owns and is total on
the box the routine is asked about.

Ladder (the gate ids of the unit's specification): the partition's own gates are the foundation, ``test_region_partition.py`` G4c
and G4e (the interval body and the interface convention). G5a rests on them (the routines reproduce a record whose cut rows are
inner-owns); G5b (no routine holds a search) and G5c (the closed pitch box is asked once) rest on G5a, because a delegate that
answered another value would make both readings meaningless.

Interpreter class U: every refusal is an unconditional ``raise``, so each gate reads the same under ``python -O`` and without it.
"""
from __future__ import annotations

import ast
import pathlib
from typing import Any

import numpy as np
import pytest

_THIS = "tests/gates/cross_method/test_locator_one_home.py"
_G4C = "tests/gates/geometry/test_region_partition.py::test_g4c_the_exterior_codes_and_the_c_order_product"
_G4E = "tests/gates/geometry/test_region_partition.py::test_g4e_an_interface_value_belongs_to_the_lower_interval"
_G5A = f"{_THIS}::test_g5a_the_routines_read_the_record_bytes_for_bytes"

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
N_DRAWN = 2000
DELEGATE_CALLS = frozenset({"locate", "locate_point", "interval_of", "interval_at"})
ROUTINES = (
    "orpheus/mc/solver.py::MCMesh.material_id_at",
    "orpheus/moc/geometry.py::_identify_region",
)


def _record() -> dict[str, tuple[float, np.ndarray, np.ndarray]]:
    from tests.gates.mc._tables.material_id_at import MATERIAL_ID_AT

    return {name: (pitch, np.asarray(points, dtype=float), np.asarray(ids, dtype=np.int64)) for name, pitch, points, ids in MATERIAL_ID_AT}


class _DomainLocator:
    """A pin-cell domain read through its one verb: the two pin cells are a ``Domain`` on the pitch box (no locator body of their own),
    and this wrapper gives the record's point form ``material_id_at(x, y)`` over ``Domain.material_at``."""

    def __init__(self, domain: Any) -> None:
        self.domain, self.pitch = domain, float(domain.box.upper[0])

    def material_id_at(self, x: float, y: float) -> int:
        return int(self.domain.material_at((x, y)))


def _routines() -> dict[str, Any]:
    from orpheus.geometry import Domain, TranslationDeck
    from orpheus.mc.solver import MCMesh, concentric_pin_cell, default_concentric_pin_cell, default_slab_pin_cell, slab_pin_cell
    from orpheus.mesh import CellsByCount, Mesher

    mesh = Mesher(Domain.slab((0.0, 0.5, 1.0), (2, 0), left=TranslationDeck(), right=TranslationDeck())
                  ).partition(CellsByCount.uniform_width(1)).mesh
    return {"slab": _DomainLocator(default_slab_pin_cell()), "concentric": _DomainLocator(default_concentric_pin_cell()), "mesh": MCMesh(mesh, pitch=2.0)}


@pytest.mark.rests_on(_G4C, _G4E)
@pytest.mark.parametrize("name", ["slab", "concentric", "mesh"])
def test_g5a_the_routines_read_the_record_bytes_for_bytes(name: str) -> None:
    """G5a. Each MC ``material_id_at`` reads the ids of ``MATERIAL_ID_AT`` byte for byte: at the 2000 points of
    ``default_rng(6).uniform(0, p, (2000, 2))``, then on every cut and one ulp either side, on the radial cut rows (c - r_k, c)
    and (c, c - r_k) of the pin cell (their computed distance is exactly r_k at pitch 3.6 and is asserted here), and on the
    corners of the pin cell. The ids on the cut rows are inner-owns written by hand, so the slab pin cell and ``MCMesh`` (outer-owns
    today) differ from the record on their cuts.
    Named red input (X1): ``default_slab_pin_cell()`` read at (0.7, 1.8) reads 1 today and the record reads 0 (4 of 12
    cut rows of the slab, 1 of 3 of the mesh); the corner rows and the drawn points are green today.
    Reddened by: restoring outer-owns in the slab pin cell or ``MCMesh`` (their cut rows); reading the pin cell's last radius as a
    cut (the corner rows).
    """
    pitch, points, ids = _record()[name]
    routine = _routines()[name]
    assert routine.pitch == pitch
    assert len(points) > N_DRAWN and ids.dtype == np.int64
    read = np.array([routine.material_id_at(float(x), float(y)) for x, y in points], dtype=np.int64)
    assert read.tobytes() == ids.tobytes(), (
        f"{name}: {int((read != ids).sum())} of {len(ids)} rows differ; first rows {np.flatnonzero(read != ids)[:6].tolist()}"
    )
    if name == "concentric":
        from tests.gates.mc._tables.material_id_at import RADIAL_DISTANCES

        on_the_cut = [RADIAL_DISTANCES[i] for i in range(12) if i % 3 == 1]
        assert on_the_cut == [0.9, 0.9, 1.1, 1.1], on_the_cut


@pytest.mark.rests_on(_G5A)
def test_g5a_the_cylinder_leg_the_mesh_partition_reads_the_pin_cell() -> None:
    """G5a, the cylinder leg. ``_partition_of(mesh, 3.6)`` on the mesh of ``test_mcmesh_cylindrical_matches_concentric`` (cells 10,
    3 and 7 by ``uniform_volume``) locates the 2000 drawn points of ``default_rng(6)`` on the cell, and ``mesh.mat_ids`` of the
    region read there equals the ids of ``MATERIAL_ID_AT`` for the pin cell, 2000 of 2000. No cylinder ``MCMesh`` can be built
    (#547 and #654 refuse every one), so the function is gated and not the mesh.
    Named red input (X1): ``_partition_of`` does not exist today.
    Reddened by: cuts ``edges[:-1]`` in place of ``edges[1:-1]`` (4 rows).
    """
    from orpheus.geometry import Domain
    from orpheus.mc.solver import _partition_of
    from orpheus.mesh import CellsByCount, Mesher

    mesh = Mesher(Domain.wigner_seitz_pin_cell(r_fuel=0.9, r_clad=1.1, pitch=3.6)).partition((
        CellsByCount.uniform_volume(10), CellsByCount.uniform_volume(3), CellsByCount.uniform_volume(7),
    )).mesh
    _, points, ids = _record()["concentric"]
    drawn = points[:N_DRAWN]
    assert drawn.shape == (N_DRAWN, 2)
    regions = _partition_of(mesh, 3.6).locate(drawn)
    assert regions.shape == (N_DRAWN,) and int(regions.min()) >= 0 and int(regions.max()) < len(mesh.mat_ids)
    assert np.asarray(mesh.mat_ids)[regions].astype(np.int64).tobytes() == ids[:N_DRAWN].tobytes()


@pytest.mark.rests_on(_G5A)
def test_g5a_the_routines_reach_the_partitions_point_form(monkeypatch: pytest.MonkeyPatch) -> None:
    """The execution evidence of G5a (X1): a table match through a hand copy of the old bodies would pass G5a. Each MC routine
    calls ``RegionPartition.locate_point`` (the mesh) or ``locate`` (a pin-cell ``Domain``) once per point and MoC's ``_identify_region`` calls ``LevelCuts.interval_at`` once.
    Named red input (X1): ``RegionPartition.locate_point`` does not exist today (``monkeypatch`` raises ``AttributeError``).
    """
    from orpheus.geometry.region_partition import LevelCuts, RegionPartition
    from orpheus.moc.geometry import _identify_region, _pin_rings

    calls = {"point": 0, "interval": 0}
    real_point, real_interval, real_locate = RegionPartition.locate_point, LevelCuts.interval_at, RegionPartition.locate

    def point(self: RegionPartition, p: Any) -> int:
        calls["point"] += 1
        return real_point(self, p)

    def interval(self: LevelCuts, value: float) -> int:
        calls["interval"] += 1
        return real_interval(self, value)

    def locate(self: RegionPartition, points: Any) -> Any:  # the array form, which ``Domain.material_at`` reads (the pin cells are domains)
        calls["point"] += 1
        return real_locate(self, points)

    monkeypatch.setattr(RegionPartition, "locate_point", point)
    monkeypatch.setattr(RegionPartition, "locate", locate)
    monkeypatch.setattr(LevelCuts, "interval_at", interval)
    for name, routine in _routines().items():
        calls["point"] = 0
        for x, y in ((0.3, 0.4), (0.8, 0.2), (0.5, 0.9)):
            routine.material_id_at(x, y)
        assert calls["point"] == 3, (name, calls)
    calls["interval"] = 0
    assert _identify_region(1.0, 1.0, _pin_rings(1.0, 1.0, np.array([0.4, 0.7]))) == 0
    assert calls["interval"] == 1, calls


def _delegates_without_a_search(source: str, qualname: str) -> bool:
    """True when the routine ``qualname`` of ``source`` calls one of the four delegate verbs and holds no search of its own."""
    from tools.ontology import w6_donewhen as dw

    mod = dw.parse_source(source)
    fn = dict(dw.functions(mod.syntax))[qualname]
    calls = {c.func.attr if isinstance(c.func, ast.Attribute) else getattr(c.func, "id", None)
             for c in dw.own_nodes(fn) if isinstance(c, ast.Call)}
    return bool(calls & DELEGATE_CALLS) and not (dw.calls_searchsorted(fn) or dw.scans_bounded(fn))


@pytest.mark.rests_on(_G5A)
def test_g5b_no_routine_of_mc_and_moc_holds_a_locator_body() -> None:
    """G5b. 0 routines of ``orpheus/mc`` and ``orpheus/moc`` match DW4's filter (a ``searchsorted`` or a bounded scan) outside the
    named non-locators, and each of the four routines calls ``locate``, ``locate_point``, ``interval_of`` or ``interval_at``. The
    instrument is DW4's own scan, read on those two packages (``tools/ontology/w6_donewhen.py``), beside the planted control: a
    locator body planted in ``orpheus/mc`` reads 3 and a delegate planted beside it reads 0.
    Named red input (X1): DW4 reads 4 routines in ``mc/`` and ``moc/`` today (the three ``material_id_at`` and ``_identify_region``).
    Mutation for the reviewers: restore ``_identify_region``'s loop (``for k in range(len(radii)): if r <= radii[k] + 1e-12``); the
    count reads 1 and the delegate check reads False for the routine.
    """
    from tools.ontology import w6_donewhen as dw

    controls = dw.scan_dw4({"orpheus/mc/_planted.py": dw.parse_source(dw.CONTROL_DW4)})
    assert controls.count == 3, "the control must be found in orpheus/mc for the zero below to mean anything"
    delegate = "def f(p, part):\n    return part.locate_point(p)\n"
    assert dw.scan_dw4({"orpheus/mc/_planted.py": dw.parse_source(delegate)}).count == 0
    assert _delegates_without_a_search(delegate, "f")
    assert not _delegates_without_a_search("def f(x, e):\n    return np.searchsorted(e, x)\n", "f")

    tree = {rel.relative_to(REPO_ROOT).as_posix(): dw.parse_source(rel.read_text())
            for pkg in ("mc", "moc") for rel in sorted((REPO_ROOT / "orpheus" / pkg).rglob("*.py"))}
    # The partition's own module is scanned too: its one search is ``LevelCuts._search`` (DW4's home), and a second one in it
    # (the point form searching on its own) would be a second body.
    partition_file = REPO_ROOT / "orpheus" / "geometry" / "region_partition.py"
    tree["orpheus/geometry/region_partition.py"] = dw.parse_source(partition_file.read_text())
    second = "        return int(self._search(value))"
    planted = partition_file.read_text()
    assert planted.count(second) == 1
    planted = planted.replace(second, '        return int(np.searchsorted(self._cut_array, value, side="left"))')
    assert dw.scan_dw4({"orpheus/geometry/region_partition.py": dw.parse_source(planted)}).count >= 1, "the planted second search must be found"
    assert len(tree) >= 2 and "orpheus/mc/solver.py" in tree and "orpheus/moc/geometry.py" in tree
    found = dw.scan_dw4(tree)
    assert found.count == 0, [str(m) for m in found.members]
    for ident in ROUTINES:
        rel, qual = ident.split("::")
        source = (REPO_ROOT / rel).read_text()
        assert _delegates_without_a_search(source, qual), f"{ident} holds no call of a delegate verb or holds a search"


@pytest.mark.rests_on(_G5A)
@pytest.mark.parametrize("name", ["slab", "concentric", "mesh"])
def test_g5c_the_closed_pitch_box_is_asked_once(name: str) -> None:
    """G5c. On each implementor a point of the closed pitch box beyond the last cut reads the outer region, a point of the box's
    closed boundary is admitted, and a point outside the box raises ``ValueError`` (``material_id_at(-1.0, 0.0)`` first).
    The slab and the mesh read the last cell for every x past their last cut, the pin cell the outer material for every corner.
    Named red input (X1): ``default_slab_pin_cell()`` read at (-1.0, 0.0) answers (0) today, and so do the other two
    for a point outside the box (4000 x in (-1, p + 1) for the slab).
    Mutation for the reviewers: clamp the point into the box in place of raising; the three refusal rows redden.
    """
    routine = _routines()[name]
    p = routine.pitch
    beyond_the_last_cut = {
        "slab": ((3.5, 1.0), (p, p)),
        "concentric": ((0.01, 0.01), (0.0, 0.0), (p, p)),
        "mesh": ((0.9, 0.3), (1.5, 1.0), (p, p)),
    }[name]
    for x, y in beyond_the_last_cut:
        assert routine.material_id_at(x, y) == 0, (name, x, y)
    for x, y in ((-1.0, 0.0), (0.0, -1.0), (p + 1.0, 0.0), (0.0, p + 1.0), (float(np.nextafter(p, np.inf)), 0.5)):
        with pytest.raises(ValueError):
            routine.material_id_at(x, y)


@pytest.mark.parametrize("make", [
    lambda c: c.concentric_pin_cell([0.9, 1.1, 1.5], [2, 1, 0], 3.6),
    lambda c: c.concentric_pin_cell([0.9, 1.1], [2, 1], 3.6),
    lambda c: c.slab_pin_cell([0.7, 0.9], [0, 1], 3.6),
    lambda c: c.slab_pin_cell([0.7], [0, 1, 2], 3.6),
], ids=["pin-cell-a-radius-per-annulus", "pin-cell-too-few-materials", "slab-short", "slab-long"])
def test_a_material_list_that_does_not_match_the_partition_is_refused_at_construction(make: Any) -> None:
    """The partition's count is known at construction, so a ``mat_ids`` list of another length is a ``ValueError`` there, not an
    ``IndexError`` in the middle of a random walk, and a pin cell given a radius for every annulus (``len(radii) == len(mat_ids)``, the
    retired convention) or too few materials does not silently lose its outer material (the interfaces are one fewer than the materials).
    Named red input (X1), as measured when the gate landed: the retired class ``ConcentricPinCell(radii=[0.9, 1.1], mat_ids=[2, 1, 0],
    pitch=3.6)`` constructed before the refusal and read material 1 at ``(1.5, 1.5)`` where the base read 0.
    Mutation for the reviewers: delete a ``len`` comparison of ``__post_init__``; its row reddens.
    """
    import orpheus.mc.solver as solver

    with pytest.raises(ValueError, match="one material per"):
        make(solver)


def test_a_pin_cell_is_immutable() -> None:
    """A pin cell is a frozen ``Domain`` that holds tuples: the list it was given may change, the cell does not, and two builds of the same data
    are one value (equal, with one hash).
    Mutation for the reviewers: build the domain with the caller's list held (``list(...)`` removed from the factory); the last assertion reddens."""
    import dataclasses

    from orpheus.mc.solver import concentric_pin_cell, default_concentric_pin_cell, default_slab_pin_cell, slab_pin_cell

    for cell in (default_concentric_pin_cell(), default_slab_pin_cell()):
        with pytest.raises(dataclasses.FrozenInstanceError):
            cell.materials = (0,)  # type: ignore[misc]
    radii, boundaries = [0.9, 1.1], [0.7, 0.9]
    pin = concentric_pin_cell(radii, [2, 1, 0], 3.6)
    slab = slab_pin_cell(boundaries, [0, 1, 2], 3.6)
    radii[0] = boundaries[0] = 0.1
    again = concentric_pin_cell((0.9, 1.1), (2, 1, 0), 3.6)
    assert pin == again and hash(pin) == hash(again)
    assert slab.regions.factors[0].breakpoints == (0.0, 0.7, 0.9, 3.6)  # a partition read: the cell is a box of dimension 2


@pytest.mark.parametrize("make", [
    lambda c: c.concentric_pin_cell([1.1, 0.9], [2, 1, 0], 3.6),
    lambda c: c.concentric_pin_cell([0.0, 0.9], [2, 1, 0], 3.6),
    lambda c: c.slab_pin_cell([0.9, 0.7], [0, 1, 2], 3.6),
    lambda c: c.slab_pin_cell([0.7, 0.7], [0, 1, 2], 3.6),
], ids=["pin-cell-descending", "pin-cell-zero-radius", "slab-descending", "slab-repeated"])
def test_a_cell_that_cannot_be_partitioned_is_refused_at_construction(make: Any) -> None:
    """Interfaces that do not increase strictly, or a first radius at the centre, cut no region, and the cell says so when it is built
    and not at the first flight.
    Mutation for the reviewers: make ``RegionPartition`` accept unordered cuts; the four rows redden.
    """
    import orpheus.mc.solver as solver

    with pytest.raises(ValueError):
        make(solver)


def test_a_mesh_with_another_number_of_materials_than_cells_is_refused() -> None:
    """``MCMesh`` refuses a mesh whose material list does not match its partition, as the two cells do."""
    import types

    import orpheus.mc.solver as solver
    from orpheus.geometry import CoordSystem

    routine = _routines()["mesh"]
    short = types.SimpleNamespace(coord=CoordSystem.CYLINDRICAL, edges=np.array([0.0, 0.9, 1.1, 2.0]), mat_ids=np.array([2, 1]))
    built = object.__new__(solver.MCMesh)
    built._bind_and_realize = lambda mesh, conditions: None  # type: ignore[method-assign]
    with pytest.raises(ValueError, match="one material per cell"):
        solver.MCMesh.__init__(built, short, routine.pitch)  # type: ignore[arg-type]
