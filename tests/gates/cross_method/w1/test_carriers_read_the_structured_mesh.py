"""U9b step 1: the carriers read a ``StructuredMesh`` and nothing else.

The carriers are ``MaterialMesh``, ``MaterialXSField``, ``SNProblem``, ``DiffusionMesh`` and the reduced streaming operator. Each constructor takes its mesh through
``structured_of`` once; from then on the class's own code reads the structured mesh. The rows read the sources by AST (each with a planted control that the scanner
finds a known violation), and the behaviour at run time: the material read of a carrier IS the mesh's ``cell_materials``; the public ``mesh`` is the object given; the (r, z)
mesh is refused at every door; ``axes`` is not a member of the method protocol; a slab held as a structured mesh admits the consistent DSA a slab always admitted.
"""

from __future__ import annotations

import ast
import pathlib

import numpy as np
import pytest

pytestmark = pytest.mark.foundation

ROOT = pathlib.Path(__file__).resolve().parents[4] / "orpheus"

#: The modules whose classes are carriers: their own code reads the structured mesh.
CARRIER_MODULES = (
    "transport/mesh/material_mesh.py",
    "transport/mesh/material_xs_field.py",
    "sn/problem.py",
    "diffusion/augmented_mesh.py",
    "sn/mesh/reduced_operator.py",
)
#: The modules of the method meshes and their entries: their code reads the structured mesh the method mesh holds.
METHOD_MODULES = (
    "cp/solver.py",
    "mc/solver.py",
    "moc/geometry.py",
    "moc/solver.py",
    "transport/method.py",
)
OLD_MESH_CLASSES = frozenset({"Mesh1D", "Mesh2D", "AxisMesh", "RadialAxisMesh"})


def _tree(relative: str) -> ast.Module:
    return ast.parse((ROOT / relative).read_text())


def _isinstance_on_old_mesh(tree: ast.AST) -> int:
    """The calls ``isinstance(x, <old mesh class>)`` (a class, or a tuple naming one)."""
    return sum(
        1
        for n in ast.walk(tree)
        if isinstance(n, ast.Call)
        and isinstance(n.func, ast.Name)
        and n.func.id == "isinstance"
        and len(n.args) == 2
        and any(isinstance(x, ast.Name) and x.id in OLD_MESH_CLASSES for x in ast.walk(n.args[1]))
    )


def _annotations(tree: ast.AST):
    """Every annotation expression of the tree (arguments, returns, annotated assignments), a string annotation parsed."""
    for n in ast.walk(tree):
        found = []
        if isinstance(n, ast.arg) and n.annotation is not None:
            found.append(n.annotation)
        elif isinstance(n, ast.FunctionDef) and n.returns is not None:
            found.append(n.returns)
        elif isinstance(n, ast.AnnAssign):
            found.append(n.annotation)
        for a in found:
            if isinstance(a, ast.Constant) and isinstance(a.value, str):
                try:
                    a = ast.parse(a.value, mode="eval").body
                except SyntaxError:
                    continue
            yield a


def _union_over_old_mesh(tree: ast.AST) -> int:
    """The annotations that are a union (``A | B`` or ``Union[...]``) with an old mesh class among its members."""
    count = 0
    for a in _annotations(tree):
        names = {x.id for x in ast.walk(a) if isinstance(x, ast.Name)} | {x.attr for x in ast.walk(a) if isinstance(x, ast.Attribute)}
        is_union = any(isinstance(x, ast.BinOp) and isinstance(x.op, ast.BitOr) for x in ast.walk(a)) or "Union" in names
        if is_union and names & OLD_MESH_CLASSES:
            count += 1
    return count


def _stored_material_map(tree: ast.AST) -> int:
    """The assignments that store a material map on an instance: ``self.mat_map``, ``self._mat_map``, ``self.mat_ids``, ``self._mat_ids`` (a property that returns the mesh's is not one)."""
    names = {"mat_map", "_mat_map", "mat_ids", "_mat_ids"}
    count = 0
    for n in ast.walk(tree):
        targets = n.targets if isinstance(n, ast.Assign) else [n.target] if isinstance(n, (ast.AnnAssign, ast.AugAssign)) else []
        count += sum(1 for t in targets if isinstance(t, ast.Attribute) and t.attr in names)
    return count


def _is_the_mesh_of_a_partition(node: ast.AST) -> bool:
    """``<x>.partition(...).mesh``: what the ``Mesher`` produced (the default pin cells of CP and MoC), not the object a carrier was given."""
    return isinstance(node, ast.Attribute) and isinstance(node.value, ast.Call) and isinstance(node.value.func, ast.Attribute) and node.value.func.attr == "partition"


def _reads_off_a_parameter_named_mesh(tree: ast.AST) -> int:
    """The loads ``mesh.<attr>`` in a function that takes a parameter ``mesh``: in the method modules that parameter is the object given, read before the door."""
    reads = 0
    for fn in (n for n in ast.walk(tree) if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))):
        if "mesh" not in {a.arg for a in fn.args.posonlyargs + fn.args.args + fn.args.kwonlyargs}:
            continue
        reads += sum(1 for n in ast.walk(fn) if isinstance(n, ast.Attribute) and isinstance(n.value, ast.Name) and n.value.id == "mesh" and isinstance(n.ctx, ast.Load))
    return reads


def _reads_of_the_given_mesh(tree: ast.AST) -> int:
    """The reads of the object a carrier was given: a load of ``.mesh`` or ``._given_mesh`` on any receiver, and every use of a local bound from one, that is not a
    hand-off (the value of a keyword ``given=``, or the argument of the door ``structured_of``)."""
    reads = 0
    for fn in (n for n in ast.walk(tree) if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)) and n.name != "mesh"):  # ``mesh`` is the view of the slot itself
        handed: set[int] = set()
        for call in (n for n in ast.walk(fn) if isinstance(n, ast.Call)):
            handed |= {id(k.value) for k in call.keywords if k.arg == "given"}
            if isinstance(call.func, ast.Name) and call.func.id == "structured_of":
                handed |= {id(a) for a in call.args}
        loads = [n for n in ast.walk(fn) if isinstance(n, ast.Attribute) and n.attr in ("mesh", "_given_mesh") and isinstance(n.ctx, ast.Load)]
        loads += [n for n in ast.walk(fn) if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id == "getattr" and len(n.args) >= 2   # ``getattr(o, "mesh")``
                  and isinstance(n.args[1], ast.Constant) and n.args[1].value in ("mesh", "_given_mesh")]
        loads = [n for n in loads if not _is_the_mesh_of_a_partition(n)]
        locals_: set[str] = {a.arg for a in fn.args.args + fn.args.kwonlyargs if a.arg == "given"}  # a parameter ``given`` IS the object given
        for store in (n for n in ast.walk(fn) if isinstance(n, ast.Assign) and any(isinstance(t, ast.Attribute) and t.attr == "_given_mesh" for t in n.targets)):
            handed |= {id(a) for a in ast.walk(store.value)}  # the one slot that holds it
        for assign in (n for n in ast.walk(fn) if isinstance(n, ast.Assign)):
            if any(a in loads for a in ast.walk(assign.value)) and all(isinstance(t, ast.Name) for t in assign.targets):
                locals_ |= {t.id for t in assign.targets if isinstance(t, ast.Name)}
                handed |= {id(a) for a in ast.walk(assign.value)}
        reads += sum(1 for n in loads if id(n) not in handed)
        reads += sum(1 for n in ast.walk(fn) if isinstance(n, ast.Name) and n.id in locals_ and isinstance(n.ctx, ast.Load) and id(n) not in handed)
    return reads


_PLANTED = {
    "isinstance": "def f(m):\n    return isinstance(m, Mesh1D)\n",
    "union": "def f(mesh: Mesh1D | Mesh2D | None):\n    pass\n",
    "union-string": 'def f(mesh: "Mesh1D | Mesh2D"):\n    pass\n',
    "stored map": "class A:\n    def __init__(self, m):\n        self.mat_map = m\n",
    "given mesh": "class A:\n    def f(self, other):\n        return other._given_mesh.volumes\n",
    "given mesh through a local": "class A:\n    def f(self, other):\n        g = other.mesh\n        return g.volumes\n",
    "given mesh as a parameter": "class A:\n    def f(self, given):\n        return slab_streaming(given, 4)\n",
    "given mesh through getattr": "class A:\n    def f(self, other):\n        return getattr(other, 'mesh').volumes\n",
    "given mesh through getattr and a local": "class A:\n    def f(self, other):\n        g = getattr(other, '_given_mesh', None)\n        return g.volumes\n",
    "read off a parameter": "class A:\n    def __init__(self, mesh):\n        self.n = mesh.N\n",
    "another object's mesh": "class A:\n    def f(self, other):\n        return other.mesh\n",
}


@pytest.mark.parametrize(("scan", "kind"), [(_isinstance_on_old_mesh, "isinstance"), (_union_over_old_mesh, "union"), (_union_over_old_mesh, "union-string"),
                                            (_stored_material_map, "stored map"), (_reads_of_the_given_mesh, "given mesh"), (_reads_of_the_given_mesh, "given mesh through a local"), (_reads_of_the_given_mesh, "given mesh as a parameter"),
                                            (_reads_of_the_given_mesh, "given mesh through getattr"), (_reads_of_the_given_mesh, "given mesh through getattr and a local"),
                                            (_reads_off_a_parameter_named_mesh, "read off a parameter"), (_reads_of_the_given_mesh, "another object's mesh")])
def test_each_scanner_finds_a_planted_violation(scan, kind: str) -> None:
    """The positive control of the four scans below: a known violation of each kind is counted once."""
    assert scan(ast.parse(_PLANTED[kind])) == 1


def test_the_mesh_of_a_partition_is_not_counted_as_the_given_mesh() -> None:
    """The exemption of the given-object scanner, and its edge: ``Mesher(d).partition(c).mesh`` is not counted (the planted row above counts ``other.mesh``)."""
    assert _reads_of_the_given_mesh(ast.parse("def f(d, c):\n    mesh = Mesher(d).partition(c).mesh\n    return mesh\n")) == 0


def test_no_method_module_reads_off_its_mesh_parameter() -> None:
    """In the five method modules no function reads an attribute of a parameter named ``mesh``: a constructor hands it to ``_adopt`` and reads ``self.structured``."""
    assert {m: _reads_off_a_parameter_named_mesh(_tree(m)) for m in METHOD_MODULES} == dict.fromkeys(METHOD_MODULES, 0)


def test_the_carriers_name_no_old_mesh_class_in_a_branch_or_a_union() -> None:
    """0 of the 5 carrier modules holds an ``isinstance`` on an old mesh class or a union annotation over one (the door is the only reader of the old classes)."""
    trees = {m: _tree(m) for m in CARRIER_MODULES}
    assert len(trees) == 5
    assert {m: _isinstance_on_old_mesh(t) for m, t in trees.items()} == dict.fromkeys(CARRIER_MODULES, 0)
    assert {m: _union_over_old_mesh(t) for m, t in trees.items()} == dict.fromkeys(CARRIER_MODULES, 0)


def test_no_carrier_stores_a_material_map() -> None:
    """The material map of a carrier is the mesh's ``cell_materials`` (a property), and no carrier module assigns one to an instance."""
    assert {m: _stored_material_map(_tree(m)) for m in CARRIER_MODULES} == dict.fromkeys(CARRIER_MODULES, 0)


def test_the_one_field_that_holds_a_material_map_is_the_cross_section_fields_by_reference() -> None:
    """``MaterialXSField`` takes ``mat_map`` as a field (a test requires it to be built with no mesh); it is the one class-level field of a material map in the five carrier
    modules, and the runtime row above ties it to the mesh's ``cell_materials`` by ``is``."""
    fields = {
        (m, n.target.id)
        for m in CARRIER_MODULES
        for n in ast.walk(_tree(m))
        if isinstance(n, ast.AnnAssign) and isinstance(n.target, ast.Name) and n.target.id in ("mat_map", "mat_ids")
    }
    assert fields == {("transport/mesh/material_xs_field.py", "mat_map")}


def test_no_carrier_code_reads_the_object_it_was_given() -> None:
    """The object a carrier was given is held (``mesh``, a read-only view of one slot) and handed on (``given=`` of a respelling or a promotion, the argument of the
    door), never read: no module of the carriers, nor the readers of a carrier that took the structured mesh, reads it, directly or through a local."""
    modules = (*CARRIER_MODULES, *METHOD_MODULES, "sn/solution.py", "sn/solver.py", "sn/acceleration/dsa.py", "sn/coupled_system.py", "transport/fields/_bases.py", "transport/phase_spaces.py")
    assert len(modules) == 16
    assert {m: _reads_of_the_given_mesh(_tree(m)) for m in modules} == dict.fromkeys(modules, 0)


def test_the_door_is_called_by_constructors_only() -> None:
    """``structured_of`` is called in the modules of the carriers and the entry that builds a problem from axes, and in the one MMS harness whose cases return a mesh (and nowhere else in ``orpheus/``).

    ELEGANCE-DEBT[door-builders] #646: ``derivations/continuous/mms/sn.py`` is allowed only while ``Mesher.partition(...).mesh`` returns the old ``Mesh1D``; it retires when the Mesher returns a ``StructuredMesh`` (the Mesher flip), which removes the module's one call and this entry.
    """
    allowed = {"transport/mesh/material_mesh.py", "transport/method.py", "sn/problem.py", "diffusion/augmented_mesh.py", "sn/mesh/reduced_operator.py", "derivations/continuous/mms/sn.py"}
    callers = set()
    for path in ROOT.rglob("*.py"):
        tree = ast.parse(path.read_text())
        if any(isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id == "structured_of" for n in ast.walk(tree)):
            callers.add(path.relative_to(ROOT).as_posix())
    assert callers == allowed


# ── the run-time rows ────────────────────────────────────────────────────────────────────────────────────────────────────────────────


def _slab_mesh():
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.geometry.domain import Domain
    from orpheus.geometry.face import Face
    from orpheus.mesh.mesher import Mesher
    from orpheus.mesh.partition import CellsByCount

    domain = Domain.interval(CoordSystem.CARTESIAN, [0.0, 1.0, 3.0], [0, 1], {Face(0, -1): MirrorDeck(), Face(0, +1): MirrorDeck()})
    return Mesher(domain).partition(CellsByCount.uniform_width(3)).mesh


def _carriers(mesh):
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.diffusion.augmented_mesh import DiffusionMesh
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.sn.problem import SNProblem
    from orpheus.transport.mesh.material_mesh import MaterialMesh

    mixtures = {0: get_mixture("A", "2g"), 1: get_mixture("B", "2g")}
    return {
        "MaterialMesh": MaterialMesh(mesh, mixtures),
        "SNProblem": SNProblem(mesh, Quadrature.gauss_legendre(n_ordinates=4), mixtures),
        "DiffusionMesh": DiffusionMesh(mesh, mixtures),
    }


def test_g9b_each_carriers_material_read_is_the_meshs_cell_materials() -> None:
    """On one slab (a ``Mesh1D`` given, then the structured mesh given): the material map of each carrier, and of the cross-section field it mints, IS the array
    ``cell_materials`` of the structured mesh it holds (``is``, not an equal copy), and the cell volumes are the mesh's."""
    from orpheus.mesh.legacy_adapter import structured_of
    from orpheus.mesh.structured import StructuredMesh

    old = _slab_mesh()
    for given in (old, structured_of(old)):
        for name, carrier in _carriers(given).items():
            held = carrier.structured
            assert isinstance(held, StructuredMesh), name
            assert carrier.mat_map is held.cell_materials, name
            assert carrier.mat_xs.mat_map is held.cell_materials, name
            assert carrier.volumes is held.volumes, name
            assert np.array_equal(carrier.mat_map, old.mat_ids), name


def test_g9b_the_method_meshes_material_reads_are_the_meshs_cell_materials(monkeypatch: pytest.MonkeyPatch) -> None:
    """``MOCMesh.region_mat_ids`` (a solid cylinder) and the ``mat_ids`` and ``volumes`` of the ``CPSolver`` that ``solve_cp`` builds (a slab) ARE the arrays of the structured
    mesh (``is``). ``CPResult`` does not carry the solver, so its constructor records it; a ``CPSolver`` the test built would compare the array with itself. ``MCMesh`` has no
    member that returns its material map (``test_g3`` of the method-mesh module covers it)."""
    import warnings

    from orpheus.cp import solver as cp
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.moc.geometry import MOCMesh
    from orpheus.moc.quadrature import MOCQuadrature
    from orpheus.transport.boundary_conditions import WallCondition
    from tests._harness import meshes
    from orpheus.geometry.deck import MirrorDeck

    cylinder = meshes.layered_cylinder((0.5, 1.2), (0, 1), 3, outer=0)
    moc = MOCMesh(cylinder, MOCQuadrature.create(n_azi=4, n_polar=1), ray_spacing=0.2, boundary_conditions={0: WallCondition.specular(1.0)})
    assert moc.region_mat_ids is cylinder.cell_materials

    built = []
    init = cp.CPSolver.__init__

    def recording(self, *args, **kwargs):
        init(self, *args, **kwargs)
        built.append(self)

    monkeypatch.setattr(cp.CPSolver, "__init__", recording)
    slab = meshes.layered_slab((0.5, 0.7), (0, 1), 3, roles=(MirrorDeck(), 0))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        cp.solve_cp({0: get_mixture("A", "2g"), 1: get_mixture("B", "2g")}, slab, boundary_conditions={0: WallCondition.white()})
    assert len(built) == 1
    assert built[0].mat_ids is slab.cell_materials
    assert built[0].volumes is slab.volumes


def test_the_public_mesh_is_the_object_given() -> None:
    from orpheus.mesh.legacy_adapter import structured_of
    from orpheus.transport.mesh.material_mesh import MaterialMesh

    old = _slab_mesh()
    held = structured_of(old)
    for given in (old, held):
        for name, carrier in _carriers(given).items():
            assert carrier.mesh is given, name
            assert carrier.with_cross_sections(carrier.sigma_t_cell * 1.0).mesh is given, name
    assert structured_of(held) is held
    assert MaterialMesh(held, _carriers(old)["MaterialMesh"].materials).structured is held


def test_the_axes_are_not_a_member_of_the_method_protocol() -> None:
    """``axes`` left the ``TransportMethod`` protocol (the shared body asks the faces that carry a trace, ``face_labels``); the control reads a member that stayed."""
    from orpheus.transport.method import TransportMethod

    members = set(TransportMethod.__protocol_attrs__)
    assert {"binding", "face_labels"} <= members
    assert "axes" not in members


def test_the_traced_faces_of_the_mesh_are_the_traced_faces_of_its_axes() -> None:
    """The two spellings of the traced-face list agree on a slab, a hollow and a solid cylinder, a sphere, a box and a 3-D box (``trace_face_labels`` reads the domain and
    is the list ``trace_faces`` reads; ``mesh.axis.face_labels`` reads an axis tuple and retires with the axes), faces and order."""
    from orpheus.mesh.axis import face_labels
    from orpheus.mesh.legacy_adapter import axes_of_structured, structured_of
    from orpheus.transport.mesh.material_mesh import trace_face_labels

    cases = _face_cases()
    assert len(cases) == 6
    for name, mesh in cases.items():
        assert trace_face_labels(mesh) == face_labels(axes_of_structured(mesh)), name
    # the control: the hollow cylinder lists its outer face only, though its domain has two faces
    hollow = cases["hollow cylinder"]
    assert len(hollow.domain.faces) == 2 and len(trace_face_labels(hollow)) == 1


def _face_cases():
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.geometry.domain import Domain
    from orpheus.geometry.face import Face
    from orpheus.mesh.legacy_adapter import structured_of
    from orpheus.mesh.mesher import Mesher
    from orpheus.mesh.partition import CellsByCount
    from orpheus.mesh.axis import AxisMesh

    def one(coord, breakpoints, roles):
        return structured_of(Mesher(Domain.interval(coord, breakpoints, [0] * (len(breakpoints) - 1), roles)).partition(CellsByCount.uniform_width(2)).mesh)

    box = lambda n: structured_of(tuple(AxisMesh(np.array([0.0, 1.0, 3.0]), 1, 2) for _ in range(n)))  # noqa: E731
    return {
        "slab": one(CoordSystem.CARTESIAN, [0.0, 2.0], {Face(0, -1): MirrorDeck(), Face(0, +1): 1}),
        "solid cylinder": one(CoordSystem.CYLINDRICAL, [0.0, 2.0], {Face(0, +1): 1}),
        "hollow cylinder": one(CoordSystem.CYLINDRICAL, [0.5, 2.0], {Face(0, -1): 2, Face(0, +1): 1}),
        "sphere": one(CoordSystem.SPHERICAL, [0.0, 2.0], {Face(0, +1): 1}),
        "box": box(2),
        "3-D box": box(3),
    }


@pytest.mark.parametrize("door", ["MaterialMesh", "SNProblem", "DiffusionMesh", "cylindrical_streaming"])
def test_g9h_the_rz_mesh_is_refused_at_every_door_in_both_forms(door: str) -> None:
    """The (r, z) mesh, given as a ``Mesh2D`` on the cylindrical word or as the structured mesh over its orbit space, is refused by ``refuse_curvilinear_2d`` at the four
    doors: ``NotImplementedError`` naming ``2-D non-Cartesian`` and the boundary ``rz-mesh``, an unconditional ``raise`` (the row reads the same under ``python -O``)."""
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.diffusion.augmented_mesh import DiffusionMesh
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.geometry.face import Face
    from orpheus.mesh.legacy_adapter import structured_of
    from orpheus.mesh.structured import Mesh2D
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.sn.mesh.reduced_operator import cylindrical_streaming
    from orpheus.sn.problem import SNProblem
    from orpheus.transport.mesh.material_mesh import MaterialMesh

    old = Mesh2D(
        np.array([0.0, 1.0, 2.0]), np.array([0.0, 1.0, 3.0]), np.zeros((2, 2), dtype=int),
        face_roles={Face(0, +1): 0, Face(1, -1): MirrorDeck(), Face(1, +1): MirrorDeck()}, coord=CoordSystem.CYLINDRICAL,
    )
    mixtures = {0: get_mixture("A", "2g")}
    quadrature = Quadrature.folded_product(4, 6)
    doors = {
        "MaterialMesh": lambda m: MaterialMesh(m, mixtures),
        "SNProblem": lambda m: SNProblem(m, quadrature, mixtures),
        "DiffusionMesh": lambda m: DiffusionMesh(m, mixtures),
        "cylindrical_streaming": lambda m: cylindrical_streaming(m, quadrature),
    }
    for given in (old, structured_of(old)):
        with pytest.raises(NotImplementedError, match="2-D non-Cartesian") as refusal:
            doors[door](given)
        assert "SCOPE-BOUNDARY[rz-mesh]" in str(refusal.value)


def test_the_two_rz_doors_of_the_carriers_call_the_one_refusal() -> None:
    """The refusal is one function read at the shared body of the three carriers and at the cylindrical stencil; no carrier module raises its own."""
    for module in ("transport/mesh/material_mesh.py", "sn/mesh/reduced_operator.py"):
        calls = [n for n in ast.walk(_tree(module)) if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id == "refuse_curvilinear_2d"]
        assert len(calls) == 1, module


def test_a_slab_held_as_a_structured_mesh_admits_the_consistent_dsa_a_slab_always_admitted() -> None:
    """``DSALowOrderSystem.from_problem`` admits a 1-D Cartesian problem whatever mesh object it was given (it asked ``isinstance(problem.mesh, Mesh1D)`` and refused
    a slab given as the structured mesh, with ``NotImplementedError``): the low-order matrices of the two problems are equal bit for bit, and a sphere is still refused."""
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.geometry.domain import Domain
    from orpheus.geometry.face import Face
    from orpheus.mesh.legacy_adapter import structured_of
    from orpheus.mesh.mesher import Mesher
    from orpheus.mesh.partition import CellsByCount
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.sn.acceleration import DSALowOrderSystem
    from orpheus.sn.problem import SNProblem

    mixtures = {0: get_mixture("A", "2g"), 1: get_mixture("B", "2g")}
    quadrature = Quadrature.gauss_legendre(n_ordinates=4)
    domain = Domain.interval(CoordSystem.CARTESIAN, [0.0, 1.5, 5.0], [0, 1], {Face(0, -1): MirrorDeck(), Face(0, +1): MirrorDeck()})
    mesh = Mesher(domain).partition(CellsByCount.uniform_width(3)).mesh
    on_old = DSALowOrderSystem.from_problem(SNProblem(mesh, quadrature, mixtures))
    on_new = DSALowOrderSystem.from_problem(SNProblem(structured_of(mesh), quadrature, mixtures))
    assert np.array_equal(on_old.a_low, on_new.a_low) and np.array_equal(on_old.g_map, on_new.g_map)
    from orpheus.transport.boundary_conditions import WallCondition

    sphere = Mesher(Domain.interval(CoordSystem.SPHERICAL, [0.0, 2.0], [0], {Face(0, +1): 0})).partition(CellsByCount.uniform_width(3)).mesh
    curved = SNProblem(structured_of(sphere), quadrature, mixtures, boundary_conditions={0: WallCondition.vacuum()})
    with pytest.raises(NotImplementedError):
        DSALowOrderSystem.from_problem(curved)


def test_r46_the_identity_key_of_an_axis_is_the_hand_written_tuple() -> None:
    """The axis key (the one digest of the problem's geometry) is hand-written here for a slab and a hollow cylinder: kind, the edge bytes, the two roles, the canonical
    labels (the chart of a radial axis). It did not move with the flip of the carriers."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.mesh.axis import AxisCoord
    from orpheus.transport.mesh.material_mesh import MaterialMesh, _axis_key

    slab = _face_cases()["slab"]
    assert _axis_key(slab, CoordSystem.CARTESIAN, 0) == ("AxisMesh", np.asarray(slab.edges_along(0)).tobytes(), slab.domain.roles[next(iter(slab.domain.roles))], 1, "min", "max")
    hollow = _face_cases()["hollow cylinder"]
    assert _axis_key(hollow, CoordSystem.CYLINDRICAL, 0) == ("RadialAxisMesh", np.asarray(hollow.edges_along(0)).tobytes(), AxisCoord.RADIAL_CYLINDRICAL, 1, 2, "outer")
    assert MaterialMesh is not None


# ── the rows of the amend round (R56 to R61) ────────────────────────────────────────────────────────────────────────────────────────


def _layered_sphere():
    from orpheus.geometry import CoordSystem, Domain
    from orpheus.geometry.face import Face
    from orpheus.mesh import CellsByCount, Mesher

    domain = Domain.from_thicknesses(coord=CoordSystem.SPHERICAL, thicknesses=(0.5, 1.0, 0.5), mat_ids=(0, 1, 0), roles={Face(0, 1): 0})
    return Mesher(domain).partition(tuple(CellsByCount.uniform_width(n) for n in (2, 4, 2))).mesh


_FROZEN = pathlib.Path(__file__).with_name("both_ways_base_frozen.json")


def _four_region_readings(structured: bool) -> dict[str, float]:
    """The reading the frozen file holds: a slab and a sphere of four regions on materials (5, 7, 7, 5) (regions 1 and 2 adjacent, one material), solved posed as the
    ``Mesh1D`` or as its upgrade, and the five regionwise weights and keff read. The same fixture ``both_ways_capture.py`` of the oracle ran on the base tree."""
    import warnings

    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.geometry.face import Face
    from orpheus.mesh.legacy_adapter import structured_of
    from orpheus.mesh.structured import Mesh1D
    from orpheus.numerics.mesh_free_function import RegionwiseConstant
    from orpheus.numerics.observable import FluxIntegral
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.sn import solver
    from orpheus.transport.boundary_conditions import WallCondition

    out: dict[str, float] = {}
    for coord in (CoordSystem.CARTESIAN, CoordSystem.SPHERICAL):
        edges = np.array([0.0, 0.3, 0.7, 1.2, 1.5, 2.1, 2.6, 3.0])
        roles = {Face(0, -1): MirrorDeck(), Face(0, +1): MirrorDeck()} if coord is CoordSystem.CARTESIAN else {Face(0, +1): 0}
        volumes = np.diff(edges) if coord is CoordSystem.CARTESIAN else 4.0 * np.pi / 3.0 * np.diff(edges**3)
        old = Mesh1D(coord=coord, edges=edges, volumes=volumes, region_ids=np.array([0, 1, 1, 2, 3, 3, 3]), region_materials=(5, 7, 7, 5), face_roles=roles)
        weights = {"distinct": np.array([[1.0, 0.5], [3.0, 2.0], [7.0, 11.0], [13.0, 17.0]])}
        for k in range(4):
            table = np.zeros((4, 2))
            table[k, 1] = 1.0
            weights[f"region{k}"] = table
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            sol = solver.solve_sn({5: get_mixture("A", "2g"), 7: get_mixture("B", "2g")}, structured_of(old) if structured else old, Quadrature.gauss_legendre(n_ordinates=8),
                                  keff_tol=1e-12, flux_tol=1e-11, max_inner=400, inner_tol=1e-12,
                                  **({} if coord is CoordSystem.CARTESIAN else {"boundary_conditions": {0: WallCondition.vacuum()}}))
        for name, table in weights.items():
            out[f"{coord.name}/{name}"] = float(sol.read(FluxIntegral(RegionwiseConstant(table))).value)
        out[f"{coord.name}/keff"] = float(sol.outcome.keff)
    return out


@pytest.mark.parametrize("structured", [False, True], ids=["the Mesh1D", "its upgrade"])
def test_r65_the_regionwise_integrals_read_the_values_the_base_tree_read_off_the_mesh1d(structured: bool) -> None:
    """The both-ways row of R57, against a FROZEN reading. ``both_ways_base_frozen.json`` holds the 12 values (a slab and a sphere, four regions on materials
    (5, 7, 7, 5), five regionwise weights and keff) read on the base tree ``b56eb1c6f`` off the ``Mesh1D``; the tip reads them posed as the ``Mesh1D`` and as its upgrade.
    The tolerance is a relative 1e-8 because the file is a record taken on one platform (the solves end at a 1e-12 tolerance, so another BLAS may move the last digits);
    the same capture agreed with the base bit for bit on the platform that took it (``oracle/diff_oracle.py``). A region read as another region, or two regions merged,
    moves a value by a factor of order one, and the four regions read four distinct values."""
    import json

    frozen = json.loads(_FROZEN.read_text())
    got = _four_region_readings(structured)
    assert set(got) == {k.replace("/Mesh1D/", "/") for k in frozen}, sorted(got)
    for key, value in got.items():
        base = float.fromhex(frozen[key.replace("/", "/Mesh1D/", 1)])
        assert value == pytest.approx(base, rel=1e-8, abs=0.0), (key, value, base)
    for coord in ("CARTESIAN", "SPHERICAL"):
        assert len({got[f"{coord}/region{k}"] for k in range(4)}) == 4, f"the four regions of the {coord} problem read as fewer than four"


def test_r57_the_two_and_three_axis_reads_are_refused_by_the_problems_dimension() -> None:
    """The refusals the old read had are kept by the problem's dimension: 2-D under ``#569``, 3-D saying the problem holds no mesh it can read."""
    import warnings

    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.mesh import AxisMesh
    from orpheus.numerics.mesh_free_function import Symbolic
    from orpheus.numerics.observable import FluxIntegral
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.sn import solve_sn

    for n_axes, quadrature, fragment, kind in ((2, Quadrature.level_symmetric(sn_order=4), "#569", NotImplementedError), (3, Quadrature.level_symmetric(sn_order=4), "holds no mesh", ValueError)):
        axes = tuple(AxisMesh(edges=np.linspace(0.0, 0.5 + 0.25 * a, 3), role_low=MirrorDeck(), role_high=MirrorDeck()) for a in range(n_axes))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            sol = solve_sn({0: get_mixture("A", "2g")}, axes, quadrature, keff_tol=1e-8, inner_tol=1e-9)
        with pytest.raises(kind, match=fragment):
            sol.read(FluxIntegral(Symbolic.of(1, 0)))


def test_the_areas_are_one_read_only_array_and_the_reduced_operator_reads_that_array() -> None:
    """R59: ``StructuredMesh.areas`` is derived once and read-only; the problem's ``areas`` and the reduced operator's ``face_areas`` are that array (``is``)."""
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.mesh.legacy_adapter import structured_of
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.sn.problem import SNProblem

    mesh = _layered_sphere()
    for given in (mesh, structured_of(mesh)):
        problem = SNProblem(given, Quadrature.gauss_legendre(n_ordinates=4), {0: get_mixture("A", "2g"), 1: get_mixture("B", "2g")}, boundary_conditions={0: __import__("orpheus.transport.boundary_conditions", fromlist=["WallCondition"]).WallCondition.vacuum()})
        areas = problem.structured.areas
        assert areas is problem.structured.areas and areas is problem.areas and areas is problem.reduced.face_areas
        assert not areas.flags.writeable
        with pytest.raises(ValueError, match="read-only"):
            areas[0] = 1.0
    assert np.array_equal(structured_of(mesh).areas, mesh.areas)


def test_the_public_mesh_is_read_only() -> None:
    """The given object is one slot held behind a read-only member: assigning ``mesh`` is refused and the respelling still hands the original on."""
    old = _slab_mesh()
    for carrier in _carriers(old).values():
        with pytest.raises(AttributeError):
            carrier.mesh = "x"
        assert carrier.with_cross_sections(carrier.sigma_t_cell * 1.0).mesh is old


def test_solve_sn_is_given_a_list_of_axes_as_it_was_at_the_base() -> None:
    """The entry admits a sequence of axes (a list, as the base did), not a tuple only."""
    import warnings

    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.mesh import AxisMesh
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.sn import solve_sn

    axes = [AxisMesh(edges=np.linspace(0.0, 1.0, 5), role_low=MirrorDeck(), role_high=MirrorDeck())]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        by_list = solve_sn({0: get_mixture("A", "2g")}, axes, Quadrature.gauss_legendre(n_ordinates=4), keff_tol=1e-8, inner_tol=1e-9)
        by_tuple = solve_sn({0: get_mixture("A", "2g")}, tuple(axes), Quadrature.gauss_legendre(n_ordinates=4), keff_tol=1e-8, inner_tol=1e-9)
    assert by_list.outcome.keff == by_tuple.outcome.keff


def test_the_dsa_guard_refuses_a_two_dimensional_cartesian_problem_at_its_own_arm() -> None:
    """The guard's ``ndim`` arm has a witness: a 2-D Cartesian problem is refused by the guard (``1-D Cartesian slab only``), not by a check further down."""
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.mesh import AxisMesh
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.sn.acceleration import DSALowOrderSystem
    from orpheus.sn.problem import SNProblem

    axes = tuple(AxisMesh(edges=np.linspace(0.0, 1.0, 4), role_low=MirrorDeck(), role_high=MirrorDeck()) for _ in range(2))
    problem = SNProblem.from_axes(axes, Quadrature.level_symmetric(sn_order=4), {0: get_mixture("A", "2g")})
    with pytest.raises(NotImplementedError, match="1-D Cartesian slab only"):
        DSALowOrderSystem.from_problem(problem)


def test_the_from_axes_legacy_mesh_and_the_structured_mesh_agree_bit_for_bit() -> None:
    """``SNProblem.from_axes`` derives the mesh it hands to old readers (``problem.mesh``) and the structured mesh it reads from one input: the volumes and the edges are equal bit for bit."""
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.mesh import AxisMesh
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.sn.problem import SNProblem

    axes = tuple(AxisMesh(edges=np.linspace(0.0, 1.0 + a, 4 + a), role_low=MirrorDeck(), role_high=MirrorDeck()) for a in range(2))
    problem = SNProblem.from_axes(axes, Quadrature.level_symmetric(sn_order=4), {0: get_mixture("A", "2g")})
    assert np.array_equal(np.asarray(problem.mesh.volumes), problem.structured.volumes)
    assert all(np.array_equal(problem.structured.edges_along(a), axes[a].edges) for a in range(2))


def test_the_scheme_reads_a_mesh_as_it_read_the_axes() -> None:
    """``moment_axis`` and ``trial_space`` read a mesh's axis count and curvature: the same axis as the axis-tuple form on a slab, and the same refusal on a sphere."""
    from orpheus.mesh.legacy_adapter import axes_of_structured, structured_of
    from orpheus.transport.spatial.linear_discontinuous import LinearDiscontinuous

    ld = LinearDiscontinuous()
    slab = _face_cases()["slab"]
    assert ld.moment_axis(slab) == ld.moment_axis(axes_of_structured(slab))
    sphere = _face_cases()["sphere"]
    with pytest.raises(NotImplementedError, match="spherical") as over:
        ld.moment_axis(sphere)
    with pytest.raises(NotImplementedError, match="spherical") as axes:
        ld.moment_axis(axes_of_structured(sphere))
    assert str(over.value) == str(axes.value)
    assert structured_of(sphere) is sphere


def test_an_rz_axis_tuple_is_refused_by_the_one_refusal_that_names_rz_mesh() -> None:
    """The (r, z) axis tuple (its door builds the cylindrical mesh of two axes) is refused by ``refuse_curvilinear_2d``, at ``SNProblem.from_axes`` and at the door's
    mesh, with the one message: ``SCOPE-BOUNDARY[rz-mesh] 2-D non-Cartesian``."""
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.mesh.axis import AxisCoord, AxisMesh, RadialAxisMesh
    from orpheus.mesh.legacy_adapter import structured_of
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.sn.problem import SNProblem
    from orpheus.transport.mesh.curvilinear_scope import refuse_curvilinear_2d

    axes = (RadialAxisMesh(np.array([0.0, 1.0, 2.0]), AxisCoord.RADIAL_CYLINDRICAL, 1), AxisMesh(np.array([0.0, 1.0, 2.0]), 2, 3))
    with pytest.raises(NotImplementedError, match=r"SCOPE-BOUNDARY\[rz-mesh\] 2-D non-Cartesian"):
        refuse_curvilinear_2d(structured_of(axes))
    with pytest.raises(NotImplementedError, match=r"SCOPE-BOUNDARY\[rz-mesh\] 2-D non-Cartesian"):
        SNProblem.from_axes(axes, Quadrature.folded_product(4, 6), {0: get_mixture("A", "2g")})


def _axes_reads(tree: ast.AST) -> int:
    """The loads of an attribute ``axes`` on any receiver (the old-vocabulary tuple a carrier derives for the tests that still pass one)."""
    return sum(1 for n in ast.walk(tree) if isinstance(n, ast.Attribute) and n.attr == "axes" and isinstance(n.ctx, ast.Load))


def test_no_carrier_code_reads_the_axes_derived_from_its_mesh() -> None:
    """R58: the carriers, the method meshes, the trace and the readers that took the structured mesh read it, not its derived axis tuple. The planted control: a read of
    ``other.axes`` is counted once."""
    assert _axes_reads(ast.parse("class A:\n    def f(self, other):\n        return other.axes\n")) == 1
    modules = (*CARRIER_MODULES, *METHOD_MODULES, "sn/solution.py", "sn/solver.py", "sn/coupled_system.py", "diffusion/operators.py", "transport/phase_spaces.py")  # ``_bases.py`` reads ``space.axes``, a homonym
    assert {m: _axes_reads(_tree(m)) for m in modules} == dict.fromkeys(modules, 0)


@pytest.mark.parametrize("coord_name", ["CARTESIAN", "SPHERICAL", "CYLINDRICAL"])
def test_r66_the_derived_areas_of_the_structured_mesh_equal_the_areas_of_the_old_mesh_bit_for_bit(coord_name: str) -> None:
    """R66: the door seeds the areas of an old ``Mesh1D`` into its upgrade, so on that path the body of ``StructuredMesh.areas`` never runs and a comparison of the
    seeded array with the old one compares an object with itself. This row runs the DERIVED body (the function of the cached property, on the upgrade, ignoring the seed)
    and compares it with ``Mesh1D.areas``, bitwise, on a non-uniform mesh (three regions of 3, 5 and 2 cells) of each coordinate system."""
    from orpheus.geometry import CoordSystem, Domain
    from orpheus.geometry.face import Face
    from orpheus.mesh import CellsByCount, Mesher
    from orpheus.mesh.legacy_adapter import structured_of
    from orpheus.mesh.structured import StructuredMesh

    coord = CoordSystem[coord_name]
    roles = {Face(0, 1): 0, **({Face(0, -1): 0} if coord is CoordSystem.CARTESIAN else {})}
    domain = Domain.from_thicknesses(coord=coord, thicknesses=(0.37, 1.1, 0.53), mat_ids=(0, 1, 0), roles=roles)
    old = Mesher(domain).partition(tuple(CellsByCount.uniform_width(n) for n in (3, 5, 2))).mesh
    upgrade = structured_of(old)
    assert upgrade.__dict__["areas"] is old.areas, "the door no longer seeds the areas: this row's premise (and the one-array identity of R59) has moved"
    derived = np.asarray(StructuredMesh.areas.func(upgrade))
    assert derived.shape == old.areas.shape and derived.tobytes() == np.asarray(old.areas).tobytes()
