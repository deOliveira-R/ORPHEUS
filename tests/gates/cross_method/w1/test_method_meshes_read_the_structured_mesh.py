"""U9b step 3': the method meshes (``CPMesh``, ``MCMesh``, ``MOCMesh``) read a ``StructuredMesh``.

The rows read the colouring symmetry the method meshes and ``MaterialMesh`` share, the behaviour of the three classes on a builder's mesh, the material map, the refusal of a
body of more than one axis and ``bind`` on a method mesh. The static rows (the scanners over the sources) live in ``test_carriers_read_the_structured_mesh.py``, with the
carriers' own.
"""

from __future__ import annotations

import ast
import json
import pathlib
import warnings

import numpy as np
import pytest

from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.deck import MirrorDeck, TranslationDeck
from orpheus.geometry.domain import Domain
from orpheus.geometry.face import Face
from orpheus.mesh.mesher import Mesher
from orpheus.mesh.partition import CellsByCount

pytestmark = pytest.mark.foundation

_CARRIERS = "tests/gates/cross_method/w1/test_carriers_read_the_structured_mesh.py"

_INNER, _OUTER = Face(0, -1), Face(0, +1)

_BUILDERS = "tests/gates/tools/test_mesh_builders.py"
_THIS = "tests/gates/cross_method/w1/test_method_meshes_read_the_structured_mesh.py"


def _old_bodies():
    """``(name, Mesh1D, elements)``: one-axis bodies with the order of their colouring group written by hand.

    The bodies with 2 elements are Cartesian with equal end roles, mirror-symmetric breakpoints and materials that read the same from both ends; every other body breaks one of
    the four (the materials, the widths, the roles, the chart).
    """
    mirror = MirrorDeck()
    cases = (
        ("A|B|A tagged", CoordSystem.CARTESIAN, [0.0, 1.0, 2.0, 3.0], [0, 1, 0], {_INNER: 0, _OUTER: 0}, 2),
        ("A|B|A mirrors", CoordSystem.CARTESIAN, [0.0, 1.0, 2.0, 3.0], [0, 1, 0], {_INNER: mirror, _OUTER: mirror}, 2),
        ("A|B|A off the origin", CoordSystem.CARTESIAN, [-1.5, -0.5, 0.5, 1.5], [0, 1, 0], {_INNER: 0, _OUTER: 0}, 2),
        ("one material", CoordSystem.CARTESIAN, [0.0, 1.0, 2.0, 3.0], [1, 1, 1], {_INNER: mirror, _OUTER: mirror}, 2),
        ("A|B|B", CoordSystem.CARTESIAN, [0.0, 1.0, 2.0, 3.0], [0, 1, 1], {_INNER: 0, _OUTER: 0}, 1),
        ("A|B|C", CoordSystem.CARTESIAN, [0.0, 1.0, 2.0, 3.0], [0, 1, 2], {_INNER: 0, _OUTER: 0}, 1),
        ("unequal widths", CoordSystem.CARTESIAN, [0.0, 1.0, 2.5, 3.0], [0, 1, 0], {_INNER: 0, _OUTER: 0}, 1),
        ("two tags", CoordSystem.CARTESIAN, [0.0, 1.0, 2.0, 3.0], [0, 1, 0], {_INNER: 0, _OUTER: 1}, 1),
        ("mirror and tag", CoordSystem.CARTESIAN, [0.0, 1.0, 2.0, 3.0], [0, 1, 0], {_INNER: mirror, _OUTER: 0}, 1),
        ("solid cylinder", CoordSystem.CYLINDRICAL, [0.0, 1.0, 2.0, 3.0], [0, 1, 0], {_OUTER: 0}, 1),
        ("hollow cylinder", CoordSystem.CYLINDRICAL, [0.5, 1.0, 1.5, 2.0], [0, 1, 0], {_INNER: 0, _OUTER: 0}, 1),
        ("sphere", CoordSystem.SPHERICAL, [0.0, 1.0, 2.0, 3.0], [0, 1, 0], {_OUTER: 0}, 1),
    )
    for name, coord, breakpoints, materials, roles, elements in cases:
        domain = Domain.interval(coord, breakpoints, materials, roles)
        yield name, Mesher(domain).partition(CellsByCount.uniform_width(2)).mesh, elements


@pytest.mark.rests_on(f"{_CARRIERS}::test_g9b_each_carriers_material_read_is_the_meshs_cell_materials")
def test_the_one_axis_symmetry_of_a_structured_mesh_is_the_old_meshs() -> None:
    """``one_axis_symmetry`` of the structured mesh equals ``Mesh1D.symmetry`` of the mesh it upgrades, body by body, with the order of each group written by hand.

    ``Mesh1D.symmetry`` is the independent side: it reads the old class's region table and ``face_roles``. Red before the function existed (``ImportError``).
    Mutation: the materials of the shared function rolled by one cell, or replaced by zeros.
    """
    from orpheus.mesh.legacy_adapter import structured_of
    from orpheus.mesh.structured import one_axis_symmetry

    bodies = list(_old_bodies())
    assert len(bodies) == 12 and {elements for _, _, elements in bodies} == {1, 2}
    for name, old, elements in bodies:
        group = one_axis_symmetry(structured_of(old))
        assert len(group.elements) == elements, name
        assert group == old.symmetry, name


# ── G1: the three classes and the three solves on a structured mesh ─────────────────────────────────────────────────────────────────


def _materials():
    from orpheus.data.macro_xs.synthetic import get_mixture

    return {0: get_mixture("A", "2g"), 1: get_mixture("B", "2g")}


def _given(name: str):
    """``(Mesh1D, StructuredMesh)`` of one body, the structured one from the test builders (no door call)."""
    from tests._harness import meshes

    mirror, translation = MirrorDeck(), TranslationDeck()
    coord, roles, built = {
        "slab": (CoordSystem.CARTESIAN, {_INNER: mirror, _OUTER: 0}, lambda: meshes.layered_slab((0.5, 0.7), (0, 1), 3, roles=(mirror, 0))),
        "cylinder": (CoordSystem.CYLINDRICAL, {_OUTER: 0}, lambda: meshes.layered_cylinder((0.5, 1.2), (0, 1), 3, outer=0)),
        "sphere": (CoordSystem.SPHERICAL, {_OUTER: 0}, lambda: meshes.layered_sphere((0.5, 1.2), (0, 1), 3, outer=0)),
        "periodic slab": (CoordSystem.CARTESIAN, {_INNER: translation, _OUTER: translation},
                          lambda: meshes.layered_slab((0.5, 0.7), (0, 1), 3, roles=(translation, translation))),
    }[name]
    old = Mesher(Domain.from_thicknesses(coord=coord, thicknesses=(0.5, 0.7), mat_ids=(0, 1), roles=roles)).partition(CellsByCount.uniform_width(3)).mesh
    return old, built()


def _cp(mesh):
    from orpheus.cp.solver import CPMesh
    from orpheus.transport.boundary_conditions import WallCondition

    return CPMesh(mesh, boundary_conditions={0: WallCondition.white()})


def _moc(mesh):
    from orpheus.moc.geometry import MOCMesh
    from orpheus.moc.quadrature import MOCQuadrature
    from orpheus.transport.boundary_conditions import WallCondition

    return MOCMesh(mesh, MOCQuadrature.create(n_azi=4, n_polar=1), ray_spacing=0.2, boundary_conditions={0: WallCondition.specular(1.0)})


def _mc(mesh):
    from orpheus.mc.solver import MCMesh

    return MCMesh(mesh, 1.2)


_CLASSES = (("CPMesh", _cp, "slab"), ("CPMesh", _cp, "cylinder"), ("CPMesh", _cp, "sphere"), ("MOCMesh", _moc, "cylinder"), ("MCMesh", _mc, "periodic slab"))


@pytest.mark.rests_on(f"{_CARRIERS}::test_g9b_each_carriers_material_read_is_the_meshs_cell_materials", _BUILDERS)
@pytest.mark.parametrize(("name", "build", "body"), _CLASSES, ids=[f"{n} {b}" for n, _, b in _CLASSES])
def test_g1_each_method_mesh_constructs_on_a_structured_mesh(name, build, body) -> None:
    """Each class constructs on a builder's structured mesh (there is no old member left to read: the structured mesh has no ``edges``, ``N``, ``mat_ids``, ``coord`` or
    ``widths``), and ``mesh`` is the object given, for an old ``Mesh1D`` and for a structured mesh. No cylinder ``MCMesh`` can be built (its table refuses every one, #547, #654).

    Red before the flip: ``AttributeError`` (``coord`` in CP and MoC, ``mat_ids`` in MC). Mutation: any one old read restored.
    """
    for given in _given(body):
        assert build(given).mesh is given, type(given).__name__


@pytest.mark.rests_on(f"{_CARRIERS}::test_g9b_each_carriers_material_read_is_the_meshs_cell_materials", _BUILDERS)
@pytest.mark.parametrize(("method", "body"), [("cp", "slab"), ("cp", "cylinder"), ("cp", "sphere"), ("moc", "cylinder"), ("mc", "periodic slab")])
def test_g1_each_solve_runs_on_a_structured_mesh(method: str, body: str) -> None:
    """``solve_cp``, ``solve_moc`` and a short ``solve_monte_carlo`` run to the end on a builder's structured mesh, and give the ``keff`` of the same body given as a
    ``Mesh1D`` bit for bit (one body, two doors into the same reads)."""
    from orpheus.cp.solver import solve_cp
    from orpheus.mc.solver import MCParams, solve_monte_carlo
    from orpheus.moc.solver import solve_moc
    from orpheus.transport.boundary_conditions import WallCondition

    def solve(mesh) -> float:
        if method == "cp":
            result = solve_cp(_materials(), mesh, boundary_conditions={0: WallCondition.white()})
            assert result.geometry is mesh
        elif method == "moc":
            result = solve_moc(_materials(), mesh, n_azi=4, n_polar=1, ray_spacing=0.2, boundary_conditions={0: WallCondition.specular(1.0)})
            assert result.moc_mesh.mesh is mesh
        else:
            result = solve_monte_carlo(_materials(), MCParams(n_neutrons=20, n_inactive=3, n_active=10, pitch=1.2, seed=1, geometry=_mc(mesh)))
        return float(result.keff)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # the short runs report their own non-convergence
        old, built = _given(body)
        on_old, on_built = solve(old), solve(built)
    assert on_old == on_built and np.isfinite(on_old)


# ── the bodies of the records (the ``Mesh1D`` each was captured from) ──────────────────────────────────────────────────────────────


def _record_body(coord: CoordSystem, roles: dict):
    """A ``Mesh1D`` of the declared body on ``coord`` with ``roles`` on its faces."""
    from tests.gates.cross_method.w1 import _method_mesh_records as records

    domain = Domain.interval(coord, list(records.BREAKPOINTS), list(records.MATERIALS), roles)
    return Mesher(domain).partition(tuple(CellsByCount.uniform_width(n) for n in records.CELLS)).mesh


def record_cp_bodies():
    return {
        "slab": _record_body(CoordSystem.CARTESIAN, {_INNER: MirrorDeck(), _OUTER: 0}),
        "cylinder": _record_body(CoordSystem.CYLINDRICAL, {_OUTER: 0}),
        "sphere": _record_body(CoordSystem.SPHERICAL, {_OUTER: 0}),
    }


def record_moc_body():
    return _record_body(CoordSystem.CYLINDRICAL, {_OUTER: 0})


def record_mc_slab():
    return _record_body(CoordSystem.CARTESIAN, {_INNER: TranslationDeck(), _OUTER: TranslationDeck()})


def record_mc_cylinder():
    return _record_body(CoordSystem.CYLINDRICAL, {_OUTER: 0})


# ── G2: the record of what the method meshes read at the base ───────────────────────────────────────────────────────────────────────

_RECORD = pathlib.Path(__file__).with_name("method_mesh_base.json")


def _method_readings(structured: bool) -> dict[str, dict[str, np.ndarray]]:
    from orpheus.mesh.legacy_adapter import structured_of
    from tests.gates.cross_method.w1 import _method_mesh_records as records

    held = structured_of if structured else lambda mesh: mesh
    return {
        **{f"cp {name}": records.cp_readings(held(mesh)) for name, mesh in record_cp_bodies().items()},
        "moc": records.moc_readings(held(record_moc_body())),
        "mc slab": records.mc_slab_readings(held(record_mc_slab())),
        "mc cylinder": records.mc_cylinder_readings(structured_of(record_mc_cylinder())),
    }


@pytest.mark.rests_on(f"{_CARRIERS}::test_r66_the_derived_areas_of_the_structured_mesh_equal_the_areas_of_the_old_mesh_bit_for_bit")
def test_g2_the_method_meshes_read_what_they_read_at_the_base() -> None:
    """CP's ``P_inf`` on a slab, a cylinder and a sphere of two materials and unequal widths, MoC's radii, region areas, material ids and pitch, and MC's cells and material ids
    at 64 fixed points: read off the ``Mesh1D`` and off its structured mesh in one process (equal bit for bit), and equal to the record captured at ``eb402cd4c`` from the
    ``Mesh1D`` (ids bit for bit, floats within a relative 1e-12, a margin for another platform's libm).

    A record, not a reference (``_method_mesh_capture.py``). The values are pinned by hand elsewhere: CP's geometry on a homogeneous body by
    ``cp/test_cp_first_collision.py::test_the_first_collision_probability_is_the_closed_form``; MC's ids by the cut rows of ``cross_method/test_locator_one_home.py``; MoC by
    ``moc/test_ray_tracing.py::test_moc_mesh_region_areas_two_region`` and ``::test_moc_mesh_mat_ids``.
    Red before the flip: the structured leg raises. Mutation: ``cell_materials`` rolled by one cell; CP's slab widths scaled by ``1 + 1e-6``.
    """
    record = json.loads(_RECORD.read_text())["methods"]
    on_old, on_structured = _method_readings(False), _method_readings(True)
    assert set(on_old) == set(on_structured) == set(record) and len(record) == 6
    for name, held in record.items():
        assert set(on_old[name]) == set(held)
        for member, values in held.items():
            old, new, base = on_old[name][member], on_structured[name][member], np.asarray(values)
            assert np.array_equal(old, new), (name, member, "the two doors disagree")
            if base.dtype.kind == "i":
                assert np.array_equal(new, base), (name, member)
            else:
                np.testing.assert_allclose(new, base, rtol=1e-12, atol=0.0, err_msg=f"{name} {member}")


# ── G3: the material map is the mesh's ──────────────────────────────────────────────────────────────────────────────────────────────


@pytest.mark.parametrize(("build", "body"), [(_mc, "periodic slab"), (_moc, "cylinder")], ids=["MCMesh", "MOCMesh"])
def test_g3_the_method_meshes_hold_no_copy_of_the_material_map(build, body) -> None:
    """``MCMesh`` and ``MOCMesh`` store no material array: none under a material-map name, none equal to the mesh's ``cell_materials`` under another.

    It reads the instance attributes by name and the integer arrays by value: a copy held as a tuple or a list, or an array of another dtype kind, is not seen.

    Red before the flip: the class does not construct on a structured mesh. Mutation: a copy of ``cell_materials`` stored on the instance.
    """
    _, mesh = _given(body)
    held = build(mesh)
    assert not set(vars(held)) & {"mat_ids", "_mat_ids", "mat_map", "_mat_map", "region_mat_ids"}
    materials = held.structured.cell_materials
    copies = [name for name, value in vars(held).items()
              if isinstance(value, np.ndarray) and value.dtype.kind == "i" and value.shape == materials.shape and np.array_equal(value, materials)]
    assert copies == []
    assert len(set(materials.tolist())) == 2  # the body carries two materials, so an equal array would be a copy of the map


# ── G4: a body of more than one axis is refused ─────────────────────────────────────────────────────────────────────────────────────


def _plane_meshes():
    from orpheus.mesh.legacy_adapter import structured_of
    from orpheus.mesh.structured import Mesh2D

    old = Mesh2D(np.linspace(0.0, 1.0, 3), np.linspace(0.0, 1.0, 4), np.zeros((2, 3), dtype=int), face_roles={Face(a, s): 0 for a in (0, 1) for s in (-1, 1)})
    return old, structured_of(old)


def _mc_with_the_wall(mesh):
    """``MCMesh`` with the tag bound: a plane body carries tags, and an unbound one would be refused before anything read an axis."""
    from orpheus.mc.solver import MCMesh
    from orpheus.transport.boundary_conditions import WallCondition

    return MCMesh(mesh, 1.2, boundary_conditions={0: WallCondition.specular(1.0)})


@pytest.mark.parametrize("build", [_cp, _mc_with_the_wall, _moc], ids=["CPMesh", "MCMesh", "MOCMesh"])
def test_g4_each_method_mesh_refuses_a_body_of_two_axes(build) -> None:
    """A ``Mesh2D`` with every face tagged, and its structured mesh, are refused by ``Domain.one_axis_factor``: a ``ValueError``, before any guard reads a first axis.

    Red before the flip: ``BoundaryRefused`` (CP, MC) or ``AttributeError`` (MoC). Mutation: the ``one_axis_factor`` line of ``Mesh1DMethodMesh._adopt`` deleted.
    """
    for given in _plane_meshes():
        with pytest.raises(ValueError, match="one_axis_factor"):
            build(given)


# ── G5: bind reads the method mesh ──────────────────────────────────────────────────────────────────────────────────────────────────


@pytest.mark.rests_on(f"{_THIS}::test_the_one_axis_symmetry_of_a_structured_mesh_is_the_old_meshs")
def test_g5_bind_reads_the_roles_and_the_symmetry_of_the_method_mesh() -> None:
    """``face_roles`` are the declared roles on each class, and ``symmetry`` is the group written by hand: a periodic three-region ``MCMesh`` slab has 2 elements for the
    materials A B A on equal widths and 1 for A B B. Only MC reaches a non-trivial group: CP admits a slab as mirror and tag, whose unequal ends hold no reflection, and
    MoC a solid cylinder.

    Red before the flip: ``AttributeError``. Mutation: zeros passed as the materials in ``one_axis_symmetry`` (A B B then has the mirror).
    """
    from tests._harness import meshes

    translation = TranslationDeck()
    for materials, elements in (((0, 1, 0), 2), ((0, 1, 1), 1)):
        mc = _mc(meshes.layered_slab((0.4, 0.4, 0.4), materials, 2, roles=(translation, translation)))
        assert dict(mc.face_roles) == {_INNER: translation, _OUTER: translation}
        assert mc.binding.symmetry == mc.symmetry and len(mc.symmetry.elements) == elements, materials
    cp, moc = _cp(_given("slab")[1]), _moc(_given("cylinder")[1])
    assert dict(cp.face_roles) == {_INNER: MirrorDeck(), _OUTER: 0} and len(cp.symmetry.elements) == 1
    assert dict(moc.face_roles) == {_OUTER: 0} and len(moc.symmetry.elements) == 1


# ── G7: the record of the traced faces at the base ─────────────────────────────────────────────────────────────────────────────────


@pytest.mark.rests_on("tests/gates/mesh/test_trace_face_shapes.py::test_the_traced_faces_are_the_hand_inventory")
def test_g7_the_traced_faces_are_what_they_were_at_the_base() -> None:
    """The ``FaceSpec`` tuple of ``trace_faces`` (key, cell shape, orbit space, measure, positions) on the six cases of the carriers' ``_face_cases``, and on one 2-D box
    of unequal axes, equals the record captured at ``eb402cd4c``: keys, shapes and spaces equal, floats within a relative 1e-12 (G2's margin and its reason).

    A record, not a reference: the re-spelling moves no value, so the row is green on both sides of it and its evidence is the mutation (the widths of the next axis taken for
    the face's own; ``areas[0]`` taken for the outer face). The first reddens on the unequal box by ``FaceSpec``'s shape ``ValueError``, not by the comparison with the
    record. The 3-D boxes of ``_face_cases`` carry the same edges on every axis, so a reversal of the two transverse axes of the measure changes no entry there and is not
    seen.
    """
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.mesh.axis import AxisMesh
    from orpheus.mesh.legacy_adapter import structured_of
    from orpheus.transport.mesh.material_mesh import MaterialMesh
    from orpheus.transport.phase_spaces import trace_faces
    from tests.gates.cross_method.w1 import _method_mesh_records as records
    from tests.gates.cross_method.w1.test_carriers_read_the_structured_mesh import _face_cases

    record = json.loads(_RECORD.read_text())["faces"]
    cases = dict(_face_cases())
    cases["2-D box, unequal axes"] = structured_of((AxisMesh(np.array([0.0, 1.0, 3.0]), 1, 2), AxisMesh(np.array([0.0, 0.5, 0.9, 2.0]), 1, 2)))
    assert list(cases) == list(record) and len(cases) == 7
    for name, mesh in cases.items():
        read = records.face_readings(trace_faces(MaterialMesh(mesh, {0: get_mixture("A", "2g")})))
        assert len(read) == len(record[name]), name
        for face, held in zip(read, record[name]):
            assert (face["key"], face["cell_shape"], face["space"]) == (held["key"], held["cell_shape"], held["space"]), name
            for member in ("measure", "positions"):
                new, base = np.asarray(face[member]), np.asarray(held[member])
                assert new.shape == base.shape, (name, member)
                np.testing.assert_allclose(new, base, rtol=1e-12, atol=0.0, err_msg=f"{name} {face['key']} {member}")


# ── G10: an axis tuple is refused ───────────────────────────────────────────────────────────────────────────────────────────────


@pytest.mark.rests_on(f"{_THIS}::test_g1_each_method_mesh_constructs_on_a_structured_mesh")
@pytest.mark.parametrize(("name", "build", "body"), _CLASSES, ids=[f"{n} {b}" for n, _, b in _CLASSES])
def test_g10_each_method_mesh_refuses_an_axis_tuple(name, build, body) -> None:
    """An axis tuple states no materials, and the door would fill material 0 into every cell: a method mesh refuses it by a ``TypeError``.

    Red before the refusal: the class constructs on the tuple, every cell material 0. Mutation: the refusal deleted.
    """
    from orpheus.mesh.legacy_adapter import axes_of_structured

    _, mesh = _given(body)
    with pytest.raises(TypeError, match="axis tuple"):
        build(axes_of_structured(mesh))


# ── G11: the traced faces are read from the mesh's members ──────────────────────────────────────────────────────────────────────


def test_g11_trace_faces_asks_the_mesh_for_the_face_shape_widths_and_centres(monkeypatch: pytest.MonkeyPatch) -> None:
    """``trace_faces`` calls the structured mesh's ``face_shape`` once per face and its ``widths_along`` and ``centres_along`` once per face and transverse axis.

    A route, not a value (G7 holds the values): it sees that the three members are called, not that nothing is also restated. Red before the re-spelling: no call of any
    of the three. Mutation: one of the three spelled inline again.
    """
    import collections

    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.mesh.axis import AxisMesh
    from orpheus.mesh.legacy_adapter import structured_of
    from orpheus.mesh.structured import StructuredMesh
    from orpheus.transport.mesh.material_mesh import MaterialMesh
    from orpheus.transport.phase_spaces import trace_faces

    box = structured_of(tuple(AxisMesh(np.array(edges), 1, 2) for edges in ([0.0, 1.0, 3.0], [0.0, 0.5, 0.9, 2.0], [0.0, 0.3, 1.0])))
    carrier = MaterialMesh(box, {0: get_mixture("A", "2g")})
    calls: collections.Counter = collections.Counter()
    for owner, name in ((StructuredMesh, "face_shape"), (StructuredMesh, "widths_along"), (StructuredMesh, "centres_along")):
        def spy(self, argument, _real=getattr(owner, name), _name=name):
            calls[_name] += 1
            return _real(self, argument)

        monkeypatch.setattr(owner, name, spy)
    faces = trace_faces(carrier)
    assert len(faces) == 6
    assert calls == {"face_shape": len(faces), "widths_along": 2 * len(faces), "centres_along": 2 * len(faces)}


# ── G12: the interim public mesh is declared debt ───────────────────────────────────────────────────────────────────────────────


@pytest.mark.parametrize("carrier", ["MaterialMesh", "Mesh1DMethodMesh"])
def test_g12_the_public_mesh_of_a_carrier_carries_the_given_mesh_debt_tag(carrier: str) -> None:
    """The ``mesh`` attribute that returns the object given is an interim; step 5 finds it by its tag. Mutation: the tag deleted."""
    from orpheus.transport.mesh.material_mesh import MaterialMesh
    from orpheus.transport.method import Mesh1DMethodMesh

    owner = {"MaterialMesh": MaterialMesh, "Mesh1DMethodMesh": Mesh1DMethodMesh}[carrier]
    assert "ELEGANCE-DEBT[given-mesh] #646" in (owner.mesh.__doc__ or "")


# ── G8: one caller of the reference's cell average ───────────────────────────────────────────────────────────────────────────────────

_ROOT = pathlib.Path(__file__).resolve().parents[4]
#: The point of contact, and the module that tests the verb itself.
_CELL_AVERAGE_CALLERS = {"tests/gates/_reference_pairing.py", "tests/gates/homogeneous/test_reference_cell_mean.py"}


def _names_of(tree: ast.AST, name: str) -> int:
    """The definitions of ``name`` and the loads of it, as a bare name or an attribute, and the strings that are exactly it (``getattr``)."""
    return sum(
        1
        for n in ast.walk(tree)
        if (isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)) and n.name == name)
        or (isinstance(n, ast.Name) and n.id == name)
        or (isinstance(n, ast.Attribute) and n.attr == name)
        or (isinstance(n, ast.Constant) and n.value == name)
    )


def _calls_of(tree: ast.AST, name: str) -> int:
    return sum(1 for n in ast.walk(tree) if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and n.func.attr == name)


def test_g8_the_reference_is_read_on_a_mesh_at_one_place() -> None:
    """``phi_on_mesh`` has no definition and no reference in ``orpheus/`` and ``tests/``; ``phi_cell_average`` is called by the harness's point of contact and by the module
    that tests the verb, and by nothing else.

    The verb's callers are read as attribute calls in the AST: a call through an alias of the verb, or by ``getattr``, is not seen.

    Red at the base: one definition and one caller of ``phi_on_mesh``, two other callers of ``phi_cell_average``. Mutation: a call added in any test.
    """
    gone, verb = "phi_on" + "_mesh", "phi_cell" + "_average"
    assert _names_of(ast.parse(f"def {gone}(a):\n    return a.{gone}(1)\n"), gone) == 2
    assert _calls_of(ast.parse(f"ref.{verb}(edges)\n"), verb) == 1
    trees = {p.relative_to(_ROOT).as_posix(): ast.parse(p.read_text()) for d in ("orpheus", "tests") for p in (_ROOT / d).rglob("*.py")}
    assert len(trees) > 1000
    assert {m for m, t in trees.items() if _names_of(t, gone)} == set()
    assert {m for m, t in trees.items() if _calls_of(t, verb)} == _CELL_AVERAGE_CALLERS
