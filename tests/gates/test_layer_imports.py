"""Import-linter: enforce the L0 / L1 / (input) / L2 / L3 layer contract.

Layers (per plan §P3.0):
  (values) (values/)   — what a value is and when two values are the same
                         (layer_dag.md ruling 6); imports nothing from orpheus.
  L0  (derivations/)   — Branch-1 references (SymPy / mpmath);
                         beside L1 and the input layer, below L2: it
                         may import numerics, geometry, mesh and data.
  L1  (numerics/)      — math primitives; knows no neutrons.
  (input) (geometry/, data/) — geometry + nuclear data.
  (mesh)  (mesh/)      — the discretisation overlay on the geometry:
                         imports geometry and numerics; geometry,
                         data and numerics never import it.
  L2  (transport/)     — transport vocabulary; method-agnostic.
  L3  (sn/, moc/, cp/, mc/, diffusion/, kinetics/,
       fuel/, thermal_hydraulics/, homogeneous/) — one method's
       machinery; method-specific.
  L4  (plotting.py)    — orchestration; consumes everything.

Imports flow only L3 -> L2 -> L1 (and L3 -> L0 references, and any
layer above the input layer -> input). L1 imports no input package except
geometry, an edge pending layer_dag.md P1; numerics -> data is forbidden
(layer_dag.md P2). Forbidden edges raise the parametrised test.

Tolerances:
  - TYPE_CHECKING imports are edges like any other (retired at layer-DAG
    P3: 7 of 7 tolerated imports were transport -> sn/diffusion, 3 of them
    dead, 0 from numerics; a typing-only import of a method type from L2
    was a concept in the wrong layer).
  - WHITELIST entries cover transitional exemptions retired by
    later Phase 3 steps; each whitelist entry carries a comment
    naming its retirement trigger.
"""
from __future__ import annotations

import ast
import pathlib
import subprocess
import sys
from collections.abc import Iterable

import pytest

ORPHEUS_ROOT = pathlib.Path(__file__).resolve().parents[2] / "orpheus"

# Layer assignment.
# Layer DAG ruling 6: what a value is (the admitted reals) and when two values are
# the same (content identity); the lowest package, importing nothing from orpheus.
VALUES_PACKAGES: frozenset[str] = frozenset({"values"})
# The traced memo (``orpheus/memo/``): between ``values`` and ``numerics``, beside ``geometry``; it imports ``values`` and itself only.
MEMO_PACKAGES: frozenset[str] = frozenset({"memo"})
L0_PACKAGES: frozenset[str] = frozenset({"derivations"})
INPUT_PACKAGES: frozenset[str] = frozenset({"geometry", "data"})
# Wave 2 WF2.4 (the retirement of orpheus/geometry/boundary/): geometry is the declarative layer below numerics and
# imports nothing from it; the last eight edges were the boundary package's, the 16 modules retired here.
NUMERICS_PACKAGES: frozenset[str] = frozenset({"numerics"})
MESH_PACKAGES: frozenset[str] = frozenset({"mesh"})
# #405 P1 step 8: the specification composes materials, geometry and a question;
# above data, geometry and numerics; a sibling of mesh (neither imports the other); below transport, L3 and derivations.
SPECIFICATION_PACKAGES: frozenset[str] = frozenset({"specification"})
# #405 P2 step 1: the reference package (readings, published and reference solutions,
# the certificates); above the specification, below transport, L3 and derivations,
# which writes reference solutions and so may import it.
REFERENCE_PACKAGES: frozenset[str] = frozenset({"reference"})
# P2 (layer_dag.md ruling 2): data sits strictly above numerics; numerics names nothing in data.
DATA_PACKAGES: frozenset[str] = frozenset({"data"})
L2_PACKAGES: frozenset[str] = frozenset({"transport"})
L3_PACKAGES: frozenset[str] = frozenset(
    {
        "sn",
        "moc",
        "cp",
        "mc",
        "diffusion",
        "kinetics",
        "fuel",
        "thermal_hydraulics",
        "homogeneous",
    }
)

#: L4, orchestration: it consumes every layer, so no layer imports it (the layer DAG plan, ruling 29).
L4_PACKAGES: frozenset[str] = frozenset({"plotting"})

#: Every top-level name under ``orpheus/``: its packages and its modules (``plotting``).
ORPHEUS_TOP_LEVEL: frozenset[str] = frozenset(
    path.stem if path.suffix == ".py" else path.name
    for path in ORPHEUS_ROOT.iterdir()
    if (path.is_dir() and (path / "__init__.py").is_file()) or (path.suffix == ".py" and path.name != "__init__.py")
)

FORBIDDEN_EDGES: dict[str, frozenset[str]] = {
    "values": ORPHEUS_TOP_LEVEL - VALUES_PACKAGES,
    "memo": ORPHEUS_TOP_LEVEL - VALUES_PACKAGES - MEMO_PACKAGES,
    "numerics": DATA_PACKAGES | MESH_PACKAGES | SPECIFICATION_PACKAGES | REFERENCE_PACKAGES | L2_PACKAGES | L3_PACKAGES | L0_PACKAGES | L4_PACKAGES,
    "geometry": NUMERICS_PACKAGES | MEMO_PACKAGES | DATA_PACKAGES | MESH_PACKAGES | SPECIFICATION_PACKAGES | REFERENCE_PACKAGES | L2_PACKAGES | L3_PACKAGES | L0_PACKAGES | L4_PACKAGES,
    "data": MESH_PACKAGES | SPECIFICATION_PACKAGES | REFERENCE_PACKAGES | L2_PACKAGES | L3_PACKAGES | L0_PACKAGES | L4_PACKAGES,
    "mesh": SPECIFICATION_PACKAGES | REFERENCE_PACKAGES | L2_PACKAGES | L3_PACKAGES | L0_PACKAGES | L4_PACKAGES,
    "specification": MESH_PACKAGES | REFERENCE_PACKAGES | L2_PACKAGES | L3_PACKAGES | L0_PACKAGES | L4_PACKAGES,
    "reference": MESH_PACKAGES | L2_PACKAGES | L3_PACKAGES | L0_PACKAGES | L4_PACKAGES,
    "transport": L3_PACKAGES | L4_PACKAGES,
    "sn": L3_PACKAGES - {"sn"} | L4_PACKAGES,
    "moc": L3_PACKAGES - {"moc"} | L4_PACKAGES,
    "cp": L3_PACKAGES - {"cp"} | L4_PACKAGES,
    "mc": L3_PACKAGES - {"mc"} | L4_PACKAGES,
    "diffusion": L3_PACKAGES - {"diffusion"} | L4_PACKAGES,
    "kinetics": L3_PACKAGES - {"kinetics"} | L4_PACKAGES,
    "fuel": L3_PACKAGES - {"fuel"} | L4_PACKAGES,
    "thermal_hydraulics": L3_PACKAGES - {"thermal_hydraulics"} | L4_PACKAGES,
    "homogeneous": L3_PACKAGES - {"homogeneous"} | L4_PACKAGES,
    "derivations": L2_PACKAGES | L3_PACKAGES | L4_PACKAGES,
}

# Empty since layer DAG P4b and P4c (2026-10-22): the two MMS harnesses pose no
# production problem from derivations/ any more. A new row needs its retirement trigger.
WHITELIST: frozenset[tuple[str, str]] = frozenset()


def _iter_python_modules(root: pathlib.Path) -> Iterable[pathlib.Path]:
    for p in root.rglob("*.py"):
        if "__pycache__" in p.parts:
            continue
        yield p


def _top_level_package(rel_path: pathlib.Path) -> str:
    return rel_path.parts[0]


def _absolute_module(
    rel_path: pathlib.PurePosixPath, node: ast.ImportFrom, root_package: tuple[str, ...] = ("orpheus",),
) -> str | None:
    """The absolute dotted name an ``ImportFrom`` reads, relative imports resolved.

    ``from ..transport import x`` in ``orpheus/mesh/axis.py`` is
    ``orpheus.transport``: a relative import of level ``n`` climbs ``n - 1``
    packages above the one holding the module. Without this the linter reads
    the bare ``transport`` and drops it at the ``orpheus.`` prefix test.
    ``rel_path`` is relative to ``root_package``'s directory: ``("orpheus",)``
    for a production module, ``("tests", "gates")`` for a gate file (the
    test-layer gate, ``tests/gates/test_test_layers.py``), so a gate's
    ``from . import _fixtures`` resolves under ``tests.gates`` and not under
    ``orpheus``.
    """
    if node.level == 0:
        return node.module
    package = (*root_package, *rel_path.parts[:-1])
    if node.level - 1 > len(package) - 1:
        return None
    base = package[: len(package) - (node.level - 1)]
    return ".".join((*base, node.module) if node.module else base)


def _is_orpheus_module(dotted: str) -> bool:
    """Whether ``dotted`` names a module or package file under ``orpheus/``."""
    parts = dotted.split(".")
    if parts[0] != "orpheus" or len(parts) < 2:
        return False
    path = ORPHEUS_ROOT.joinpath(*parts[1:])
    return path.with_suffix(".py").is_file() or (path / "__init__.py").is_file()


def _is_gate_module(dotted: str) -> bool:
    """Whether ``dotted`` names a module or package file under ``tests/gates/``."""
    parts = dotted.split(".")
    if parts[:2] != ["tests", "gates"] or len(parts) < 3:
        return False
    path = ORPHEUS_ROOT.parent.joinpath(*parts)
    return path.with_suffix(".py").is_file() or (path / "__init__.py").is_file()


def _is_type_checking_guard(test: ast.expr) -> bool:
    """``if TYPE_CHECKING:`` or ``if typing.TYPE_CHECKING:``."""
    return (isinstance(test, ast.Name) and test.id == "TYPE_CHECKING") or (
        isinstance(test, ast.Attribute) and test.attr == "TYPE_CHECKING"
    )


def _imports_of_source(
    rel_path: pathlib.PurePosixPath, src: str, root_package: tuple[str, ...] = ("orpheus",),
) -> list[tuple[str, bool]]:
    """Parse imports, marking TYPE_CHECKING-guarded ones.

    Every import statement at every depth: module top level, a function or
    class body, a ``TYPE_CHECKING`` block. ``root_package`` is the package
    ``rel_path`` is relative to (``_absolute_module``).
    """
    tree = ast.parse(src, filename=str(rel_path))
    results: list[tuple[str, bool]] = []

    def _visit(node: ast.AST, in_tc: bool) -> None:
        if isinstance(node, ast.If) and _is_type_checking_guard(node.test):
            for child in node.body:
                _visit(child, True)
            for child in node.orelse:
                _visit(child, in_tc)
            return
        if isinstance(node, ast.ImportFrom):
            module = _absolute_module(rel_path, node, root_package)
            if module:
                # A name that is itself a module (`from orpheus import sn`,
                # `from orpheus.numerics import operator`) is an edge to THAT
                # module; recording only `node.module` would let the package
                # root stand in for it and hide the edge.
                submodules = [
                    f"{module}.{a.name}"
                    for a in node.names
                    if _is_orpheus_module(f"{module}.{a.name}") or _is_gate_module(f"{module}.{a.name}")
                ]
                other_names = len(submodules) < len(node.names)
                if other_names or not submodules:
                    results.append((module, in_tc))
                results.extend((name, in_tc) for name in submodules)
        elif isinstance(node, ast.Import):
            for alias in node.names:
                results.append((alias.name, in_tc))
        for child in ast.iter_child_nodes(node):
            _visit(child, in_tc)

    _visit(tree, False)
    return results


def _check_source(
    rel: pathlib.PurePosixPath, src: str, whitelist: frozenset[tuple[str, str]] | None = None,
) -> list[str]:
    """The layer violations of one module's source, ``rel`` relative to ``orpheus/``.

    ``whitelist`` is the exemption set read; the vacuous-row guard passes the
    set minus one row to ask whether that row still names a live edge. The
    default ``None`` reads the module's ``WHITELIST`` at CALL time, so a probe
    that rebinds ``WHITELIST`` reaches every caller.
    """
    if whitelist is None:
        whitelist = WHITELIST
    src_pkg = _top_level_package(rel)
    if src_pkg not in FORBIDDEN_EDGES:
        return []
    forbidden = FORBIDDEN_EDGES[src_pkg]
    rel_str = rel.as_posix()
    violations: list[str] = []
    for module_name, _is_tc in _imports_of_source(rel, src):
        if not module_name.startswith("orpheus."):
            continue
        tgt_pkg = module_name.split(".")[1]
        if tgt_pkg not in forbidden:
            continue
        if (rel_str, tgt_pkg) in whitelist:
            continue
        violations.append(
            f"{rel} imports {module_name} "
            f"(forbidden: {src_pkg} → {tgt_pkg})"
        )
    return violations


def _check_module(module_path: pathlib.Path) -> list[str]:
    rel = pathlib.PurePosixPath(module_path.relative_to(ORPHEUS_ROOT).as_posix())
    return _check_source(rel, module_path.read_text())


_ALL_MODULES = sorted(_iter_python_modules(ORPHEUS_ROOT))


@pytest.mark.foundation
@pytest.mark.parametrize("module_path", _ALL_MODULES, ids=str)
def test_no_forbidden_imports(module_path: pathlib.Path) -> None:
    violations = _check_module(module_path)
    assert not violations, "\n".join(violations)


@pytest.mark.foundation
@pytest.mark.parametrize("target", ["orpheus.numerics.space", "orpheus.geometry.chord", "orpheus.plotting"])
def test_values_imports_nothing_from_orpheus(target: str) -> None:
    """Ruling 6: ``values`` is the bottom of the package graph. A values module importing any other
    orpheus package or module is a violation; the row reads it on a synthetic source, so the gate's
    red exists in the tree (X1), and ``ORPHEUS_TOP_LEVEL`` is checked to hold the names it must."""
    assert {"numerics", "geometry", "plotting", "values", "memo"} <= ORPHEUS_TOP_LEVEL, sorted(ORPHEUS_TOP_LEVEL)
    violations = _check_source(pathlib.PurePosixPath("values/probe.py"), f"import {target}\n")
    assert violations and "forbidden: values" in violations[0], violations


@pytest.mark.foundation
@pytest.mark.parametrize(
    "source",
    [
        "from orpheus.numerics.measure import DiscreteMeasure\n",
        "import orpheus.numerics.operator\n",
        "from orpheus.numerics import space\n",
        "def f():\n    from orpheus.numerics.quadrature import Quadrature\n",
        "from typing import TYPE_CHECKING\nif TYPE_CHECKING:\n    from orpheus.numerics.space import FunctionSpace\n",
        "from ..numerics.measure import DiscreteMeasure\n",
    ],
)
def test_geometry_imports_nothing_from_numerics(source: str) -> None:
    """Wave 2 WF2.4: geometry sits below numerics and imports nothing from it, at any import kind. The row reads a synthetic
    ``geometry/`` source, so the gate's red exists in the tree after the retirement (X1); the tree-wide row
    ``test_no_forbidden_imports`` is red at the base tip on the six ``geometry/boundary`` modules that held the last edges
    (``_base``, ``_source``, ``_specular``, ``albedo``, ``reflective``, ``white``)."""
    assert "numerics" in FORBIDDEN_EDGES["geometry"], sorted(FORBIDDEN_EDGES["geometry"])
    violations = _check_source(pathlib.PurePosixPath("geometry/probe.py"), source)
    assert violations and "forbidden: geometry \u2192 numerics" in violations[0], violations
    # the negative leg: the same source in a package that MAY import numerics reads clean
    assert _check_source(pathlib.PurePosixPath("transport/probe.py"), source.replace("..numerics", "orpheus.numerics")) == []


# ---------------------------------------------------------------------------
# The points and the group action live in geometry (layer_dag.md rulings 1, 8)
# ---------------------------------------------------------------------------
#
# The point groups (`symmetry`), the exact realization of C_n they generate
# (`roots_of_unity`) and the point sets they act on (the `Manifold` closed sum)
# are geometry: numerics (measures, quadratures, bases) imports them, never the
# reverse. Until WP-B (2026-10-22) all three were numerics modules, which put
# geometry -> numerics edges under the rigid-motion core.

# `manifold` is in the set although the numerics half kept a module of its own
# (`index_set`): a numerics module of that stem could only be a re-export shim.
_GEOMETRY_OWNED_NUMERICS_STEMS: frozenset[str] = frozenset({"symmetry", "roots_of_unity", "manifold"})


def _modules_defining_class(root: pathlib.Path, name: str) -> list[str]:
    """Every module under ``root`` whose top level defines ``class <name>`` (AST)."""
    return sorted(
        str(path.relative_to(ORPHEUS_ROOT))
        for path in _iter_python_modules(root)
        if any(
            isinstance(node, ast.ClassDef) and node.name == name
            for node in ast.parse(path.read_text(encoding="utf-8")).body
        )
    )


@pytest.mark.foundation
def test_the_points_and_the_group_action_are_geometry() -> None:
    """No numerics module is the point-group, root-of-unity or manifold module (a
    re-export shim of the old path included), none defines the
    ``Manifold`` ABC, and geometry holds the point groups. The class finder is checked on
    its known member first (X1): geometry's own ``RigidMotion``."""
    assert _modules_defining_class(ORPHEUS_ROOT / "geometry", "RigidMotion") == [
        "geometry/transformation.py"
    ]
    misplaced = sorted(
        str(p.relative_to(ORPHEUS_ROOT))
        for p in _iter_python_modules(ORPHEUS_ROOT / "numerics")
        if p.stem in _GEOMETRY_OWNED_NUMERICS_STEMS
    )
    assert not misplaced, f"geometry concepts still in numerics: {misplaced}"
    assert _modules_defining_class(ORPHEUS_ROOT / "numerics", "Manifold") == []
    assert _modules_defining_class(ORPHEUS_ROOT / "geometry", "Manifold") == ["geometry/manifold.py"]
    assert (ORPHEUS_ROOT / "geometry" / "symmetry.py").is_file()
    assert (ORPHEUS_ROOT / "geometry" / "roots_of_unity.py").is_file()


def _geometry_dynamic_numerics_imports(src: str) -> list[str]:
    """The ``orpheus.numerics`` modules ``src`` names as a string literal handed to ``importlib.import_module`` or ``__import__``."""
    return [t for t in _dynamic_imports(src) if t == "orpheus.numerics" or t.startswith("orpheus.numerics.")]


@pytest.mark.foundation
def test_geometry_never_imports_numerics_through_an_importlib_string() -> None:
    """The one shape the import linter cannot see: ``FORBIDDEN_EDGES["geometry"]`` refuses every static numerics import at every
    kind, and a string literal handed to ``importlib.import_module`` is not an import statement. (This gate was the finite
    index sets' alone, ruling 8; the static shapes it also refused are the linter's now, so the gate keeps the dynamic one.)
    The predicate is checked first on the shape it must refuse and on one it must admit (X1)."""
    assert _geometry_dynamic_numerics_imports("import importlib\ndef f():\n    return importlib.import_module('orpheus.numerics.index_set')\n")
    assert _geometry_dynamic_numerics_imports("def f():\n    return __import__('orpheus.numerics')\n")
    assert not _geometry_dynamic_numerics_imports("import importlib\ndef f():\n    return importlib.import_module('orpheus.geometry.deck')\n")
    modules = list(_iter_python_modules(ORPHEUS_ROOT / "geometry"))
    assert len(modules) > 0
    offenders = [
        f"{path.relative_to(ORPHEUS_ROOT)}: {target}"
        for path in modules
        for target in _geometry_dynamic_numerics_imports(path.read_text(encoding="utf-8"))
    ]
    assert not offenders, offenders


# ---------------------------------------------------------------------------
# The numerics -> geometry edge, and the discipline that keeps it a DAG edge
# ---------------------------------------------------------------------------
#
# `numerics/__init__.py` imports `measure`, whose supports are geometry's
# (`geometry.manifold`, with the point groups of `geometry.symmetry`). Until WF2.4 of the wave-2
# carve (2026-10-24) that edge closed a genuine package CYCLE: `orpheus.geometry.__init__`
# imported `orpheus.geometry.boundary`, which imported back into `orpheus.numerics` while
# `orpheus.numerics.__init__` was still mid-execution. The boundary package retired, geometry
# imports nothing from numerics (`FORBIDDEN_EDGES["geometry"]` names it), and the cycle is gone
# (`scratch/layer_dag/layer_census.py` reads no {geometry, numerics} SCC).
#
# The discipline that made the cycle survivable stays as the rule for the layers that import
# numerics: a partially-initialised package can serve `from orpheus.numerics.measure import X`
# (a SUBMODULE import, resolved through the module system) but NOT `from orpheus.numerics import X`
# (an ATTRIBUTE lookup on a package whose body has not reached that line yet), and the failure of
# the second form is a hard ImportError at interpreter start-up, not a subtle wrong answer.
# One gate states it structurally, the cold-import list end to end.

# `geometry` is not a root here: it imports nothing from numerics at all (`FORBIDDEN_EDGES["geometry"]`), so its case would be vacuous.
_INPUT_PACKAGE_ROOTS = sorted((INPUT_PACKAGES - {"geometry"}) | MESH_PACKAGES | SPECIFICATION_PACKAGES)


@pytest.mark.foundation
@pytest.mark.parametrize("package", _INPUT_PACKAGE_ROOTS)
def test_input_layer_imports_numerics_only_by_submodule(package: str) -> None:
    """An input-layer package may not import the `numerics` PACKAGE itself.

    `from orpheus.numerics.measure import DiscreteMeasure` is fine;
    `from orpheus.numerics import DiscreteMeasure` is not, because the second
    form is an attribute lookup that fails while `numerics/__init__` is still
    executing — which is exactly the state it is in when `measure` reaches
    across to `geometry.manifold`.
    """
    offenders: list[str] = []
    for module_path in _iter_python_modules(ORPHEUS_ROOT / package):
        source = module_path.read_text(encoding="utf-8")
        tree = ast.parse(source, filename=str(module_path))
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom):
                # `level > 0` is a relative import — never cross-package.
                if node.level == 0 and node.module == "orpheus.numerics":
                    names = ", ".join(a.name for a in node.names)
                    offenders.append(
                        f"{module_path.relative_to(ORPHEUS_ROOT)}:{node.lineno} "
                        f"`from orpheus.numerics import {names}` — use the "
                        f"submodule (`from orpheus.numerics.<mod> import ...`)"
                    )
            elif isinstance(node, ast.Import):
                for alias in node.names:
                    if alias.name == "orpheus.numerics":
                        offenders.append(
                            f"{module_path.relative_to(ORPHEUS_ROOT)}:"
                            f"{node.lineno} `import orpheus.numerics`"
                        )
    assert not offenders, (
        "input-layer -> numerics imports must be SUBMODULE-level; these are "
        "package-level and will deadlock the numerics->geometry back-edge:\n"
        + "\n".join(offenders)
    )


@pytest.mark.foundation
@pytest.mark.parametrize(
    "entry",
    [
        "orpheus",
        "orpheus.numerics",
        "orpheus.geometry.symmetry",
        # layer DAG WP-B (2026-10-22): the points and the group action moved
        # down into geometry; the face naming left face_layout for geometry (and
        # retired with the face names: the typed face is orpheus.geometry.face);
        # the finite index sets stayed in numerics, in their own module.
        "orpheus.geometry.face",
        "orpheus.geometry.roots_of_unity",
        "orpheus.numerics.index_set",
        "orpheus.numerics.coproduct_layout",
        # R2 of #434 (2026-09-03): the four entries the V1 cycle killed that
        # the list above could not see — `[M]` with `manifold -> symmetry` at
        # module scope AND symmetry still importing the axis table from
        # manifold, 6 of 9 entry points died while `import orpheus` stayed
        # green (order-dependent; plan-authoring §6d).
        "orpheus.geometry.manifold",
        "orpheus.numerics.measure",
        # (``orpheus.numerics.invariance`` was an entry until S5, 2026-10-19,
        # which deleted the module: invariance is the measure's composition.)
        "orpheus.numerics.quadrature.registry",
        "orpheus.geometry",
        "orpheus.geometry.transformation",
        # P1 step 1 of #405 (2026-09-25): the mesh became its own package,
        # importing geometry and numerics; each moved module cold. (The boundary
        # package, the realization seam and the SN shim retired in WF2.4.)
        "orpheus.mesh",
        "orpheus.mesh.structured",
        "orpheus.mesh.factories",
        "orpheus.mesh.axis",
        # the layer-DAG campaign: the legacy-mesh adapter left the axis
        # module for its own, above axis and structured.
        "orpheus.mesh.legacy_adapter",
        "orpheus.sn.solver",
        # step 2 of the consumers campaign (2026-09-13): the Strategy value
        # module — solver -> splitting -> operators/loss_representation, no
        # runtime edge back to the hub (plan-authoring §6d).
        "orpheus.sn.splitting",
        # step 3 U1 (2026-09-17): the Solution-tier types — the gauges (the
        # section that picked the representative) and the kind-typed outcomes
        # + the exit report; numerics-tier, importing posing/pencil/
        # operator only (plan-authoring §6d; consumers_step3_design.md §6.3).
        "orpheus.numerics.gauge",
        "orpheus.numerics.outcome",
        # step 2 C3b (2026-09-13): the terminal-object types — numerics-tier,
        # importing only the operator algebra (plan §6.3: no new package edge).
        "orpheus.numerics.pencil",
        "orpheus.numerics.posing",
        # #405 P1 steps 6 and 7 (2026-10-02): the mesh-free functions (S6.21),
        # the question values (S7.13) and the one real-number parser (#559).
        "orpheus.numerics.mesh_free_function",
        "orpheus.numerics.question",
        "orpheus.values",
        "orpheus.values.content",
        "orpheus.values.scalars",
        # #405 P1 step 8 (S8.3): the specification and its keys.
        "orpheus.specification",
        "orpheus.data.cells",
        "orpheus.geometry.extent",
        # #405 P2 step 1: the enclosure and the reference package.
        "orpheus.numerics.enclosure",
        # #405 P2 step 3: the observables.
        "orpheus.numerics.observable",
        "orpheus.reference",
    ],
)
def test_entry_point_imports_in_a_fresh_interpreter(entry: str) -> None:
    """Each entry point imports cleanly from a COLD interpreter.

    The end-to-end companion to the structural gate above, and the one that
    cannot be fooled: a cycle that resolves only because some other module
    happened to be imported first will fail here. It must be a subprocess —
    in-process the modules are already in ``sys.modules`` and every import is
    a no-op.
    """
    result = subprocess.run(
        [sys.executable, "-c", f"import {entry}"],
        capture_output=True,
        text=True,
        cwd=ORPHEUS_ROOT.parent,
    )
    assert result.returncode == 0, (
        f"`import {entry}` failed in a fresh interpreter:\n{result.stderr}"
    )


def _cold_loaded_modules(code: str) -> set[str]:
    """The ``orpheus`` modules in ``sys.modules`` after ``code`` runs in a fresh interpreter.

    The one cold-interpreter probe the run-time import gates share: the AST rows cannot
    see an ``importlib`` call or an import a module performs when it runs, and this reads
    what actually loaded."""
    probe = code + "\nimport sys; print(*sorted(m for m in sys.modules if m.split('.')[0] == 'orpheus'))\n"
    result = subprocess.run([sys.executable, "-c", probe], capture_output=True, text=True, cwd=ORPHEUS_ROOT.parent)
    assert result.returncode == 0, result.stderr
    return set(result.stdout.split())


@pytest.mark.foundation
def test_values_loads_nothing_else_of_orpheus_in_a_fresh_interpreter() -> None:
    """Ruling 6 at run time: a cold ``import orpheus.values.content`` loads only ``orpheus`` and
    ``orpheus.values``. The AST row above cannot see an ``importlib`` call or an import a module's
    code performs when it runs; this one reads ``sys.modules`` after the import, so it can. The
    loaded set must contain the module imported (the instrument's control), and nothing outside
    the package (``[M]`` 2026-10-22: 4 modules; 64 when the encoder lived in numerics)."""
    loaded = _cold_loaded_modules("import orpheus.values.content")
    assert "orpheus.values.content" in loaded, loaded
    outside = sorted(m for m in loaded if m != "orpheus" and m.split(".")[1] != "values")
    assert not outside, f"importing orpheus.values.content loaded modules outside orpheus.values: {outside}"


def _moc_modules_after_loading_the_registry(control: str = "") -> list[str]:
    loaded = _cold_loaded_modules(
        "from orpheus.derivations import reference_values\n"
        "reference_values.continuous_all_names()\n" + control
    )
    return sorted(m for m in loaded if m == "orpheus.moc" or m.startswith("orpheus.moc."))


@pytest.mark.foundation
def test_loading_the_reference_registry_loads_no_moc_module() -> None:
    """Layer DAG P4b at run time: the continuous-reference walk imports every
    ``orpheus.derivations`` module, so a reference that imported the MoC method
    loaded it into every consumer of the registry (``[M]`` 2026-10-22, before
    the move: ``orpheus.moc`` and four submodules). The control imports
    ``orpheus.moc`` after the walk in the same probe and requires it seen, so
    an empty reading is the tree's, not a broken probe's."""
    assert "orpheus.moc" in _moc_modules_after_loading_the_registry("import orpheus.moc\n")
    loaded = _moc_modules_after_loading_the_registry()
    assert not loaded, f"loading the continuous-reference registry loaded the MoC method: {loaded}"


# ---------------------------------------------------------------------------
# The linter's own law, on synthetic sources
# ---------------------------------------------------------------------------
#
# Every parametrised row above reads a real module, so a row the tree never
# exercises has no witness: the `geometry -> mesh` row, for instance, is only
# ever green, and a linter that lost it would stay green. These legs feed the
# pure `_check_source` one import each, and each forbidden leg must name the
# edge it forbids.

_FORBIDDEN_LEGS = [
    ("mesh/x.py", "from orpheus.transport.fields import X\n", "mesh → transport"),
    ("geometry/__init__.py", "from orpheus.mesh.structured import Mesh1D\n", "geometry → mesh"),
    ("data/x.py", "import orpheus.mesh\n", "data → mesh"),
    ("numerics/x.py", "from orpheus.mesh import Mesh1D\n", "numerics → mesh"),
    # A relative import climbing out of the package: `from ..transport`
    # in `orpheus/mesh/x.py` reads `orpheus.transport`.
    ("mesh/x.py", "from ..transport import fields\n", "mesh → transport"),
    # A package named as an imported name off the root: `from orpheus import sn`.
    ("transport/x.py", "from orpheus import sn\n", "transport → sn"),
    # #405 P1 step 8 (S8.3): the tempting spelling of the group-count rule.
    ("specification/x.py", "from orpheus.transport.mesh import MaterialMesh\n", "specification → transport"),
    ("specification/x.py", "from orpheus.mesh import Mesher\n", "specification → mesh"),
    ("specification/x.py", "from orpheus.derivations import get\n", "specification → derivations"),
    ("specification/x.py", "from orpheus.sn.problem import SNProblem\n", "specification → sn"),
    ("data/x.py", "from orpheus.specification import Specification\n", "data → specification"),
    ("geometry/x.py", "from orpheus.specification import Specification\n", "geometry → specification"),
    ("numerics/x.py", "from orpheus.specification import Specification\n", "numerics → specification"),
    ("mesh/x.py", "from orpheus.specification import Specification\n", "mesh → specification"),
    # A lazy L0 -> L3 import: a function-body import is an edge like any other.
    ("derivations/x.py", "def f():\n    from orpheus.cp.solver import CPParams\n", "derivations → cp"),
    # The retired WHITELIST rows: re-adding either turns its leg red.
    (
        "derivations/continuous/sood_registry/builders.py",
        "def f():\n    from orpheus.cp.solver import CPParams\n",
        "derivations → cp",
    ),
    # Layer DAG P4b (2026-10-22): the MoC MMS reference poses no MoC problem.
    ("derivations/continuous/mms/moc.py", "from orpheus.moc.geometry import MOCMesh\n", "derivations → moc"),
    # layer_dag.md P2: numerics names nothing in data, guarded or not, and L1
    # has no TYPE_CHECKING tolerance at all.
    ("numerics/x.py", "from orpheus.data.energy_grid import EnergyGrid\n", "numerics → data"),
    (
        "numerics/x.py",
        "from typing import TYPE_CHECKING\nif TYPE_CHECKING:\n    from orpheus.data.macro_xs.mixture import Mixture\n",
        "numerics → data",
    ),
    (
        "numerics/x.py",
        "from typing import TYPE_CHECKING\nif TYPE_CHECKING:\n    from orpheus.sn.problem import SNProblem\n",
        "numerics → sn",
    ),
    # Layer DAG P3: a TYPE_CHECKING import is an edge like any other.
    ("transport/x.py", "from typing import TYPE_CHECKING\nif TYPE_CHECKING:\n    from orpheus.sn.problem import SNProblem\n", "transport → sn"),
    ("numerics/x.py", "from typing import TYPE_CHECKING\nif TYPE_CHECKING:\n    from orpheus.transport.mesh.material_mesh import MaterialMesh\n", "numerics → transport"),
    # Layer DAG WP-E1 (ruling 7): the realization seam is transport's, and a
    # geometry module that reached for it again would re-weld the declaration
    # to its realization.
    ("geometry/deck.py", "from orpheus.transport.boundary_conditions import WallCondition\n", "geometry → transport"),
    ("geometry/deck.py", "from orpheus.sn.boundary.realized_operators import ZeroMap\n", "geometry → sn"),
    # WF2.4: geometry imports nothing from numerics (the boundary package held the last eight edges).
    ("geometry/deck.py", "from orpheus.numerics.quadrature.ordinate_pairing import ordinate_pairing\n", "geometry → numerics"),
    (
        "geometry/deck.py",
        "from typing import TYPE_CHECKING\nif TYPE_CHECKING:\n    from orpheus.numerics.measure import DiscreteMeasure\n",
        "geometry → numerics",
    ),
    # The operator-algebra shapes of the retired "geometry declares, never builds an operator" gate (its successor, D.14: the
    # general rule refuses what that gate refused, at every import kind).
    ("geometry/deck.py", "from orpheus.numerics.operator import LinearOperator\n", "geometry → numerics"),
    ("geometry/deck.py", "def f():\n    from orpheus.numerics.operator import LinearOperator\n", "geometry → numerics"),
    ("geometry/deck.py", "from orpheus.numerics import operator\n", "geometry → numerics"),
]

_ADMITTED_LEGS = [
    ("mesh/x.py", "from orpheus.geometry.deck import MirrorDeck\n"),
    ("mesh/x.py", "from orpheus.numerics.measure import DiscreteMeasure\n"),
    ("mesh/x.py", "from .structured import Mesh1D\n"),
    ("transport/x.py", "from orpheus.mesh import Mesh1D\n"),
    ("derivations/x.py", "from orpheus.mesh import Mesh1D\n"),
    ("specification/x.py", "from orpheus.data.cells import CellCoefficient\n"),
    ("specification/x.py", "from orpheus.geometry.extent import GeometryExtent\n"),
    ("specification/x.py", "from orpheus.numerics.question import Eigen\n"),
    ("derivations/x.py", "from orpheus.specification import Specification\n"),
    ("transport/x.py", "from orpheus.specification import Specification\n"),
    ("sn/x.py", "from orpheus.specification import Specification\n"),
    # layer_dag.md P2: the energy arm's view and rule live in data, over the numerics axis.
    ("data/x.py", "from orpheus.numerics.axis import EnergyAxis\n"),
    ("sn/x.py", "from typing import TYPE_CHECKING\nif TYPE_CHECKING:\n    from orpheus.transport.mesh.material_mesh import MaterialMesh\n"),
    # Layer DAG WP-E1: the realization reads the declarations, and both
    # method realizers read the realization.
    ("transport/x.py", "from orpheus.geometry.deck import MirrorDeck, TranslationDeck\n"),
    ("sn/x.py", "from orpheus.transport.boundary_conditions.realization import RealizerTable\n"),
    ("diffusion/x.py", "from orpheus.transport.boundary_conditions.realization import RealizerTable\n"),
]


@pytest.mark.foundation
@pytest.mark.parametrize(("rel", "source", "edge"), _FORBIDDEN_LEGS)
def test_the_linter_refuses_each_forbidden_edge(rel: str, source: str, edge: str) -> None:
    violations = _check_source(pathlib.PurePosixPath(rel), source)
    assert len(violations) == 1 and f"(forbidden: {edge})" in violations[0], violations


@pytest.mark.foundation
@pytest.mark.parametrize(("rel", "source"), _ADMITTED_LEGS)
def test_the_linter_admits_each_allowed_edge(rel: str, source: str) -> None:
    assert _check_source(pathlib.PurePosixPath(rel), source) == []


# ---------------------------------------------------------------------------
# The closed references import only the interface vocabulary of numerics
# ---------------------------------------------------------------------------
#
# The user's ruling of 2026-10-06 (`.claude/plans/characteristic_reference_
# architecture.md`, rulings ledger): a continuous reference is closed, purpose
# built and limited in scope, while production numerics is versatile and
# changes as production grows, so churn must stay in production. A reference
# under `derivations/continuous/` or `derivations/common/` imports from
# `orpheus.numerics` only the vocabulary it shares with its consumers (the
# question, the observables and the answer function; the traced memo is a package of its own, ``orpheus.memo``, that a
# reference imports freely); content
# identity and the scalar parsers are `orpheus.values`, below every package, so
# a reference imports them freely; its mathematics is the reference kernel's
# (`orpheus/derivations/common/dense_pencil.py`, `quadrature.py`), on numpy,
# scipy and mpmath. A change to this set is a contract change.
#
# `content` and `scalars` were members until layer DAG ruling 6 (2026-10-22)
# moved them to `orpheus.values`; a reference still normalises a key argument
# with the rule the content encoder applies (#405 P3 step 2c, C1).

REFERENCE_INTERFACE_NUMERICS: frozenset[str] = frozenset(
    {"question", "observable", "mesh_free_function"}
)

_CLOSED_REFERENCE_ROOTS: tuple[str, ...] = ("derivations/continuous/", "derivations/common/")

# The production machinery a closed reference never imports at all (the user's
# ruling of 2026-10-06, "Add mesh and methods"): the discretization overlay,
# the transport vocabulary and every method package. Its input and interface
# vocabulary (data, geometry, the specification, the reference package) stays
# importable.
REFERENCE_FORBIDDEN_PACKAGES: frozenset[str] = MESH_PACKAGES | L2_PACKAGES | L3_PACKAGES

# Exempt by name, with the reason (the user's rulings on the gate's scope,
# 2026-10-06): the SN MMS harness poses production meshes, so its subject is
# a production object and it follows production's changes by nature. (The Sood
# registry's builder module, exempt until layer DAG P4 of 2026-10-22, was
# deleted with its entry. The MoC MMS module, exempt until layer DAG P4b of
# 2026-10-22, gave its problem posing to its test, `tests/gates/moc/test_mms.py`.)
# `derivations/discrete/` is outside the roots for the same reason (an algebra
# of record of a production discretization).
_REFERENCE_INSULATION_EXEMPT: frozenset[str] = frozenset(
    {
        "derivations/continuous/mms/sn.py",  # the MMS harness that poses SN meshes (mesh, quadrature, the cell-average slot from numerics.basis; no transport since P4c)
    }
)


def _imported_targets(rel_path: pathlib.PurePosixPath, src: str) -> list[str]:
    """Every dotted name a module's imports bind, at any depth, ``TYPE_CHECKING`` included.

    ``from orpheus.numerics import question`` binds ``orpheus.numerics.question``
    and ``from orpheus import numerics`` binds ``orpheus.numerics``: the imported
    NAME is part of the target when the module is a package the gate rules on, so
    a package-level import cannot pass for an interface one, nor the reverse.
    """
    targets: list[str] = []
    for node in ast.walk(ast.parse(src, filename=str(rel_path))):
        if isinstance(node, ast.ImportFrom):
            module = _absolute_module(rel_path, node)
            if not module:
                continue
            if module in ("orpheus", "orpheus.numerics", "orpheus.geometry"):
                targets.extend(f"{module}.{alias.name}" for alias in node.names)
            else:
                targets.append(module)
        elif isinstance(node, ast.Import):
            targets.extend(alias.name for alias in node.names)
    return targets


def _numerics_submodule(module_name: str) -> str | None:
    """The `numerics` submodule a dotted name reads, ``""`` for the package itself."""
    if module_name == "orpheus.numerics":
        return ""
    if module_name.startswith("orpheus.numerics."):
        return module_name.split(".")[2]
    return None


def _dynamic_imports(src: str) -> list[str]:
    """Module names passed as string LITERALS to ``importlib.import_module`` or ``__import__``.

    A name built at run time (concatenated, formatted) is not decidable from the
    source and is not seen: the gate's declared blind spot.
    """
    names: list[str] = []
    for node in ast.walk(ast.parse(src)):
        if not (isinstance(node, ast.Call) and node.args):
            continue
        func = node.func
        called = func.attr if isinstance(func, ast.Attribute) else getattr(func, "id", "")
        argument = node.args[0]
        if called in {"import_module", "__import__"} and isinstance(argument, ast.Constant) and isinstance(argument.value, str):
            names.append(argument.value)
    return names


#: The geometric mathematics that left numerics at layer DAG WP-B (2026-10-22). A move
#: must not widen what a closed reference may import: under the ruling of 2026-10-06
#: these were numerics mathematics a reference does not import, so they stay refused
#: as geometry modules. A reference keeps importing the geometry's input vocabulary.
REFERENCE_FORBIDDEN_GEOMETRY: frozenset[str] = frozenset(
    {"orpheus.geometry.symmetry", "orpheus.geometry.manifold", "orpheus.geometry.roots_of_unity"}
)


def _reference_insulation_violations(
    rel: pathlib.PurePosixPath, src: str, exempt: frozenset[str] | None = None,
) -> list[str]:
    """The non-interface `numerics` imports of one closed-reference module.

    ``exempt`` is the exemption set read; the vacuous-row guard passes the set
    minus one entry to ask whether that entry still exempts a live import. The
    default ``None`` reads ``_REFERENCE_INSULATION_EXEMPT`` at CALL time.
    """
    if exempt is None:
        exempt = _REFERENCE_INSULATION_EXEMPT
    rel_str = rel.as_posix()
    if not rel_str.startswith(_CLOSED_REFERENCE_ROOTS) or rel_str in exempt:
        return []
    imported = _imported_targets(rel, src) + _dynamic_imports(src)
    violations: list[str] = []
    for module_name in imported:
        if module_name.startswith("orpheus.") and module_name.split(".")[1] in REFERENCE_FORBIDDEN_PACKAGES:
            violations.append(
                f"{rel} imports {module_name} (a closed reference never imports production "
                f"machinery: {sorted(REFERENCE_FORBIDDEN_PACKAGES)})"
            )
            continue
        if any(module_name == m or module_name.startswith(m + ".") for m in REFERENCE_FORBIDDEN_GEOMETRY):
            violations.append(
                f"{rel} imports {module_name} (a closed reference does not import the geometric "
                f"mathematics that left numerics at layer DAG WP-B: {sorted(REFERENCE_FORBIDDEN_GEOMETRY)})"
            )
            continue
        submodule = _numerics_submodule(module_name)
        if submodule is None or submodule in REFERENCE_INTERFACE_NUMERICS:
            continue
        violations.append(
            f"{rel} imports {module_name} (a closed reference may import from numerics only "
            f"{sorted(REFERENCE_INTERFACE_NUMERICS)})"
        )
    return violations


@pytest.mark.foundation
def test_closed_references_import_only_the_numerics_interface() -> None:
    violations = [
        violation
        for module_path in _iter_python_modules(ORPHEUS_ROOT / "derivations")
        for violation in _reference_insulation_violations(
            pathlib.PurePosixPath(module_path.relative_to(ORPHEUS_ROOT).as_posix()),
            module_path.read_text(encoding="utf-8"),
        )
    ]
    assert not violations, "\n".join(violations)


_INSULATION_REFUSED_LEGS = [
    ("derivations/common/x.py", "from orpheus.numerics.eigenvalue import power_iteration\n"),
    ("derivations/continuous/x/y.py", "import orpheus.numerics.quadrature.registry\n"),
    ("derivations/common/x.py", "from ...numerics.eigenvalue import power_iteration\n"),
    ("derivations/common/x.py", "def f():\n    from orpheus.numerics.pencil import OperatorPencil\n"),
    ("derivations/common/x.py", "from typing import TYPE_CHECKING\nif TYPE_CHECKING:\n    from orpheus.numerics.operator import LinearOperator\n"),
    ("derivations/common/x.py", "from orpheus.numerics import power_iteration\n"),
    ("derivations/common/x.py", "import importlib\nm = importlib.import_module('orpheus.numerics.eigenvalue')\n"),
    ("derivations/common/x.py", "from orpheus import numerics\n"),
    ("derivations/common/x.py", "from ... import numerics\n"),
]

_INSULATION_ADMITTED_LEGS = [
    ("derivations/common/x.py", "from orpheus.numerics.question import Eigen\n"),
    ("derivations/common/x.py", "from orpheus.numerics import question\n"),
    ("derivations/continuous/x/y.py", "from orpheus.memo.traced_memo import traced_memo\n"),
    ("derivations/continuous/mms/sn.py", "from orpheus.numerics.quadrature import Quadrature\n"),
    ("derivations/discrete/sn/x.py", "from orpheus.numerics.eigenvalue import power_iteration\n"),
    ("derivations/common/x.py", "import numpy as np\nimport scipy.linalg\n"),
    ("derivations/continuous/mms/sn.py", "from orpheus.mesh import Mesh1D\n"),
    ("derivations/common/x.py", "from orpheus.geometry import StructuredGeometry\nfrom orpheus.data.materials import Materials\n"),
    ("derivations/common/x.py", "from orpheus.specification import Specification\nfrom orpheus.reference import ReferenceSolution\n"),
]


_INSULATION_REFUSED_PRODUCTION_LEGS = [
    ("derivations/continuous/x/y.py", "from orpheus.mesh import Mesh1D\n"),
    ("derivations/common/x.py", "def f():\n    from orpheus.transport.fields import X\n"),
    ("derivations/continuous/x/y.py", "from orpheus.cp import CPParams\n"),
    ("derivations/continuous/x/y.py", "from orpheus import mesh\n"),
    ("derivations/common/x.py", "from ...sn.problem import SNProblem\n"),
    # The retired Sood builder: re-adding its exempt entry turns this red.
    ("derivations/continuous/sood_registry/builders.py", "from orpheus.cp import CPParams\n"),
    # The retired MoC MMS exemption (layer DAG P4b): the same.
    ("derivations/continuous/mms/moc.py", "from orpheus.moc.geometry import MOCMesh\n"),
]


@pytest.mark.foundation
@pytest.mark.parametrize(("rel", "source"), _INSULATION_REFUSED_LEGS)
def test_reference_insulation_refuses_each_import_shape(rel: str, source: str) -> None:
    violations = _reference_insulation_violations(pathlib.PurePosixPath(rel), source)
    assert len(violations) == 1 and "may import from numerics only" in violations[0], violations


@pytest.mark.foundation
@pytest.mark.parametrize(("rel", "source"), _INSULATION_REFUSED_PRODUCTION_LEGS)
def test_reference_insulation_refuses_production_machinery(rel: str, source: str) -> None:
    violations = _reference_insulation_violations(pathlib.PurePosixPath(rel), source)
    assert len(violations) == 1 and "never imports production machinery" in violations[0], violations


_INSULATION_REFUSED_GEOMETRY_LEGS = [
    ("derivations/common/x.py", "from orpheus.geometry.symmetry import SubgroupOfO3\n"),
    ("derivations/continuous/x/y.py", "from orpheus.geometry.manifold import SPHERE\n"),
    ("derivations/common/x.py", "def f():\n    from orpheus.geometry.roots_of_unity import roots_of_unity\n"),
    ("derivations/common/x.py", "from orpheus.geometry import symmetry\n"),
    ("derivations/common/x.py", "import importlib\nm = importlib.import_module('orpheus.geometry.manifold')\n"),
]


@pytest.mark.foundation
@pytest.mark.parametrize(("rel", "source"), _INSULATION_REFUSED_GEOMETRY_LEGS)
def test_reference_insulation_refuses_the_geometry_that_left_numerics(rel: str, source: str) -> None:
    violations = _reference_insulation_violations(pathlib.PurePosixPath(rel), source)
    assert len(violations) == 1 and "left numerics at layer DAG WP-B" in violations[0], violations


@pytest.mark.foundation
@pytest.mark.parametrize(("rel", "source"), _INSULATION_ADMITTED_LEGS)
def test_reference_insulation_admits_the_interface_and_the_exempt(rel: str, source: str) -> None:
    assert _reference_insulation_violations(pathlib.PurePosixPath(rel), source) == []


# ---------------------------------------------------------------------------
# Production insulation: no production module imports the reference tree
# ---------------------------------------------------------------------------
#
# The direction the closed-reference block above does not read: production importing ``derivations``
# (#641 item 1). It is a function beside the table and not new ``FORBIDDEN_EDGES`` rows because plain rows
# would put 100 (file, package) rows in 95 test files, the method gates that read their references, into
# ``tests/gates/test_test_layers.py``, and ``plotting.py`` has no row to carry one. The refused set is
# ``L0_PACKAGES``; the scan is the one the reference block runs (``_imported_targets`` plus
# ``_dynamic_imports``). Coverage holds by construction: the population is the ``rglob`` of ``orpheus/``.
# Declared blind spots: a dynamic import whose name is built at run time (an f-string head), and the
# run-time ``_resolve`` of ``orpheus/memo/traced_memo.py``; the cold-import gate reads import-time
# executions only.

# Production importing the reference tree: refused.
_PRODUCTION_INSULATION_REFUSED_LEGS = [
    ("cp/x.py", "from orpheus.derivations.common.kernels import chord_half_lengths\n"),
    ("sn/x.py", "def f():\n    from orpheus.derivations.common.kernels import chord_half_lengths\n"),
    ("transport/x.py", "from ..derivations import get\n"),
    ("sn/x.py", "from typing import TYPE_CHECKING\nif TYPE_CHECKING:\n    from orpheus.derivations.common import quadrature\n"),
    ("plotting.py", "import orpheus.derivations.common.kernels\n"),
    ("sn/x.py", "import importlib\nm = importlib.import_module('orpheus.derivations.common.kernels')\n"),
]

# Admitted: production importing production; the reference importing production (the other direction, which stays legal);
# text that names the package and imports nothing; a third-party module named ``derivations``.
_PRODUCTION_INSULATION_ADMITTED_LEGS = [
    ("sn/x.py", "from orpheus.numerics import quadrature\n"),
    ("derivations/x.py", "from orpheus.geometry import StructuredGeometry\n"),
    ("cp/x.py", '"""See orpheus.derivations.common.kernels."""\n'),
    ("sn/x.py", "import derivations\n"),
]


def _production_insulation_violations(rel: pathlib.PurePosixPath, src: str) -> list[str]:
    """The imports, static and string-literal dynamic, that a production module makes of the reference tree.

    A target is a violation iff its first dotted component is ``orpheus`` and its second is in ``L0_PACKAGES``
    (a third-party module named ``derivations`` is not). The population is every module whose top-level
    package is not in ``L0_PACKAGES``; ``plotting.py`` and ``orpheus/__init__.py`` included."""
    if rel.parts[0] in L0_PACKAGES:
        return []
    return [
        f"{rel} imports {target} (production never imports the reference tree {sorted(L0_PACKAGES)}, #641)"
        for target in _imported_targets(rel, src) + _dynamic_imports(src)
        if (parts := target.split("."))[0] == "orpheus" and len(parts) > 1 and parts[1] in L0_PACKAGES
    ]


def _production_population() -> list[pathlib.Path]:
    return sorted(
        p for p in _iter_python_modules(ORPHEUS_ROOT)
        if p.relative_to(ORPHEUS_ROOT).parts[0] not in L0_PACKAGES
    )


def _production_violations_of_the_tree() -> list[str]:
    return [
        v
        for p in _production_population()
        for v in _production_insulation_violations(
            pathlib.PurePosixPath(p.relative_to(ORPHEUS_ROOT).as_posix()), p.read_text(encoding="utf-8")
        )
    ]


@pytest.mark.foundation
def test_production_imports_nothing_from_the_reference_tree() -> None:
    """G1, the real tree: 0 production imports of ``orpheus.derivations``.

    Red input at the base tip: ``orpheus/cp/solver.py`` lines 49, 50 and 51 (3 statements in 1 production file, by an AST pass
    independent of this scanner). The population is asserted non-empty and to hold ``cp/solver.py``, so an empty walk cannot
    read as a clean tree.
    """
    population = _production_population()
    assert len(population) > 200 and any(p.name == "solver.py" and p.parent.name == "cp" for p in population), len(population)
    violations = _production_violations_of_the_tree()
    assert not violations, "\n".join(violations)


@pytest.mark.foundation
@pytest.mark.parametrize(("rel", "source"), _PRODUCTION_INSULATION_REFUSED_LEGS)
def test_production_insulation_refuses_each_import_shape(rel: str, source: str) -> None:
    violations = _production_insulation_violations(pathlib.PurePosixPath(rel), source)
    assert len(violations) == 1 and "never imports the reference tree" in violations[0], violations


@pytest.mark.foundation
@pytest.mark.parametrize(("rel", "source"), _PRODUCTION_INSULATION_ADMITTED_LEGS)
def test_production_insulation_admits_the_legal_direction_and_text(rel: str, source: str) -> None:
    assert _production_insulation_violations(pathlib.PurePosixPath(rel), source) == []


@pytest.mark.foundation
def test_production_insulation_reads_a_reinjected_import_in_the_real_source() -> None:
    """Mutation of the landed source: prepend one reference import to a COPY of the text of ``cp/solver.py``; the scan counts exactly
    one more violation than on the file (the control that the function reads a real module's syntax, not only the synthetic legs)."""
    rel = pathlib.PurePosixPath("cp/solver.py")
    source = (ORPHEUS_ROOT / "cp" / "solver.py").read_text(encoding="utf-8")
    mutant = "from orpheus.derivations.common.kernels import chord_half_lengths\n" + source
    assert len(_production_insulation_violations(rel, mutant)) == len(_production_insulation_violations(rel, source)) + 1


@pytest.mark.foundation
def test_production_insulation_population_holds_a_known_member_of_each_shape() -> None:
    """Positive control for the population: ``plotting.py``, ``orpheus/__init__.py`` and ``cp/solver.py`` are in it; ``derivations/`` is not."""
    names = {p.relative_to(ORPHEUS_ROOT).as_posix() for p in _production_population()}
    assert {"plotting.py", "__init__.py", "cp/solver.py"} <= names, sorted(names)[:5]
    assert not any(n.startswith("derivations/") for n in names)


# G2: a cold interpreter per production package imports every module under it. The AST rows cannot see an import a module
# performs when it runs; this reads what loaded. Declared blind spot: an import executed lazily inside a call.
_COLD_PACKAGE_CODE = (
    "import importlib, pkgutil\n"
    "import orpheus.{pkg} as p\n"
    "for m in pkgutil.walk_packages(p.__path__, p.__name__ + '.'):\n"
    "    importlib.import_module(m.name)\n"
)

_PRODUCTION_PACKAGES = sorted(
    d.name for d in ORPHEUS_ROOT.iterdir() if d.is_dir() and (d / "__init__.py").is_file() and d.name not in L0_PACKAGES
)


@pytest.mark.foundation
@pytest.mark.parametrize("package", _PRODUCTION_PACKAGES)
def test_a_production_package_loads_nothing_of_the_reference_tree_cold(package: str) -> None:
    """G2: after importing every module under ``orpheus.<package>`` in a fresh interpreter, no loaded module is under an
    ``L0_PACKAGES`` package.

    Red input at the base tip: ``cp`` (``import orpheus.cp.solver`` loads 11 ``orpheus.derivations*`` modules; 0 for the 17 other
    packages). The control row below reads the filter on a module known to load them."""
    loaded = _cold_loaded_modules(_COLD_PACKAGE_CODE.format(pkg=package))
    assert f"orpheus.{package}" in loaded, sorted(loaded)[:5]
    leaked = sorted(m for m in loaded if len(m.split(".")) > 1 and m.split(".")[1] in L0_PACKAGES)
    assert not leaked, f"importing every module of orpheus.{package} loaded the reference tree: {leaked}"


@pytest.mark.foundation
def test_the_cold_filter_sees_the_reference_tree_when_it_is_imported() -> None:
    """Positive control of G2's filter: importing a reference module loads ``orpheus.derivations*`` modules, and the package list
    the gate ranges over is non-empty and holds ``cp``, ``sn`` and ``numerics``."""
    loaded = _cold_loaded_modules("import orpheus.derivations.common.kernels")
    assert any(m.split(".")[1:2] == ["derivations"] for m in loaded), sorted(loaded)
    assert {"cp", "sn", "numerics"} <= set(_PRODUCTION_PACKAGES), _PRODUCTION_PACKAGES


@pytest.mark.foundation
def test_the_cold_gate_reddens_on_a_reinjected_import_in_a_mutant_cp_solver(tmp_path: pathlib.Path) -> None:
    """G2's mutation, in a cold interpreter: load a COPY of ``cp/solver.py`` with the three base-tip imports re-added as
    ``orpheus.cp.solver`` (registered in ``sys.modules`` before ``exec_module``) and require ``orpheus.derivations*`` modules loaded.
    A shadow directory on ``sys.path`` would not do: ``orpheus.cp.solver.__file__`` would stay the tree's."""
    source = (ORPHEUS_ROOT / "cp" / "solver.py").read_text(encoding="utf-8")
    imports = (
        "from orpheus.derivations.common.kernels import chord_half_lengths\n"
        "from orpheus.derivations.common.quadrature import composite_gauss_legendre\n"
        "from orpheus.derivations.continuous.flat_source_cp.geometry import _ki3_mp as _ki3_kernel\n"
    )
    anchor = "from __future__ import annotations\n"
    assert source.count(anchor) == 1, "the mutant anchor is missing"
    mutant = tmp_path / "solver.py"
    mutant.write_text(source.replace(anchor, anchor + imports, 1), encoding="utf-8")
    code = (
        "import importlib.util, sys\n"
        "import orpheus.cp\n"
        f"spec = importlib.util.spec_from_file_location('orpheus.cp.solver', {str(mutant)!r})\n"
        "mod = importlib.util.module_from_spec(spec)\n"
        "sys.modules['orpheus.cp.solver'] = mod\n"
        "spec.loader.exec_module(mod)\n"
    )
    loaded = _cold_loaded_modules(code)
    assert any(m.startswith("orpheus.derivations") for m in loaded), sorted(loaded)[:5]


# ---------------------------------------------------------------------------
# Every exemption row names a live edge
# ---------------------------------------------------------------------------
#
# An exemption that outlives its edge is a hole with no witness: a WHITELIST
# row for a deleted module, or an insulation exemption for a module that no
# longer imports production machinery, admits the next import spelled there
# while every other test stays green. Each row is checked by removing it alone
# and requiring its own module to redden the predicate it exempts. Layer DAG
# P4 (2026-10-22), whose deletion of the Sood builders left two such rows.


@pytest.mark.foundation
def test_every_exemption_row_names_a_live_edge() -> None:
    stale: list[str] = []
    for rel, pkg in sorted(WHITELIST):
        path = ORPHEUS_ROOT / rel
        if not path.is_file():
            stale.append(f"WHITELIST row {(rel, pkg)}: {rel} does not exist")
            continue
        violations = _check_source(
            pathlib.PurePosixPath(rel), path.read_text(encoding="utf-8"), WHITELIST - {(rel, pkg)},
        )
        if not any(v.endswith(f" → {pkg})") for v in violations):
            stale.append(f"WHITELIST row {(rel, pkg)}: {rel} imports nothing from orpheus.{pkg}")
    for rel in sorted(_REFERENCE_INSULATION_EXEMPT):
        path = ORPHEUS_ROOT / rel
        if not path.is_file():
            stale.append(f"insulation exemption {rel!r}: the file does not exist")
            continue
        if not _reference_insulation_violations(
            pathlib.PurePosixPath(rel), path.read_text(encoding="utf-8"), _REFERENCE_INSULATION_EXEMPT - {rel},
        ):
            stale.append(f"insulation exemption {rel!r}: the module imports nothing the exemption admits")
    assert not stale, "stale exemption rows:\n" + "\n".join(stale)


# ---------------------------------------------------------------------------
# Inside a package, the module graph is a DAG (the open cycles are listed)
# ---------------------------------------------------------------------------
#
# The package linter above sees edges BETWEEN packages; a cycle between two
# modules of one package is invisible to it. Inside a package the same law
# holds: a module imports only modules whose vocabulary is smaller, so the
# graph of the package's direct children (its modules and subpackages) is
# acyclic at every import kind (top level, function body, TYPE_CHECKING). A
# cycle is a concept in the wrong module. An import of the package facade
# itself (`from orpheus.mesh import X` inside `orpheus/mesh/`) is resolved
# through the facade's own imports, so it cannot hide an edge.
#
# The cycles still open are listed EXACTLY: a new cycle is red, and a listed
# cycle that no longer exists is red too (the row is retired with the cycle).
# [M] 2026-10-22 (layer DAG rounds 2-4): the mesh, data, transport and
# diffusion cycles were broken, and the sn cycle shrank from 8 members to 5;
# these remain.

_OPEN_INTRA_PACKAGE_CYCLES: dict[str, frozenset[frozenset[str]]] = {
    # The traced-memo boot pair (numerics_untangling.md: by design, a bootstrap).
    "memo": frozenset({frozenset({"_traced_memo_boot", "traced_memo"})}),
    # The SN hub caches values built from above it (`system`, the loss-kernel
    # gauge): the discretization welded to the posing layer (#529).
    "sn": frozenset({frozenset({"coupled_system", "loss_representation", "operators", "problem", "sweep"})}),
}


def _package_children(package_dir: pathlib.Path) -> set[str]:
    modules = {p.stem for p in package_dir.glob("*.py") if p.stem != "__init__"}
    subpackages = {p.name for p in package_dir.iterdir() if (p / "__init__.py").is_file()}
    return modules | subpackages


def _intra_package_graph(package_dir: pathlib.Path) -> dict[str, set[str]]:
    """The import graph of one package's direct children, at every import kind.

    The package may sit at any depth (`orpheus/transport/fields/`): its children
    are named relative to it, and an import of its facade resolves through the
    facade's own imports.
    """
    prefix = list(package_dir.relative_to(ORPHEUS_ROOT.parent).parts)
    depth = len(prefix)
    children = _package_children(package_dir)

    def targets(path: pathlib.Path) -> tuple[set[str], bool]:
        rel = pathlib.PurePosixPath(path.relative_to(ORPHEUS_ROOT).as_posix())
        found: set[str] = set()
        facade = False
        for module_name, _is_tc in _imports_of_source(rel, path.read_text(encoding="utf-8")):
            parts = module_name.split(".")
            if parts[:depth] != prefix:
                continue
            if len(parts) == depth:
                facade = True
            elif parts[depth] in children:
                found.add(parts[depth])
        return found, facade

    facade_targets, _ = targets(package_dir / "__init__.py")
    graph: dict[str, set[str]] = {child: set() for child in children}
    for path in package_dir.rglob("*.py"):
        rel_parts = path.relative_to(package_dir).with_suffix("").parts
        if rel_parts == ("__init__",):
            continue
        child = rel_parts[0]
        found, facade = targets(path)
        if facade:
            found |= facade_targets
        graph[child] |= found - {child}
    return graph


def _cycles(graph: dict[str, set[str]]) -> frozenset[frozenset[str]]:
    """The strongly connected components of ``graph`` with more than one node."""
    index: dict[str, int] = {}
    low: dict[str, int] = {}
    stack: list[str] = []
    on_stack: set[str] = set()
    found: set[frozenset[str]] = set()

    def visit(node: str) -> None:
        index[node] = low[node] = len(index)
        stack.append(node)
        on_stack.add(node)
        for nxt in sorted(graph[node]):
            if nxt not in index:
                visit(nxt)
                low[node] = min(low[node], low[nxt])
            elif nxt in on_stack:
                low[node] = min(low[node], index[nxt])
        if low[node] == index[node]:
            component = set()
            while True:
                member = stack.pop()
                on_stack.discard(member)
                component.add(member)
                if member == node:
                    break
            if len(component) > 1:
                found.add(frozenset(component))

    for node in sorted(graph):
        if node not in index:
            visit(node)
    return frozenset(found)


@pytest.mark.foundation
def test_the_cycle_finder_finds_a_planted_cycle() -> None:
    """Positive control for the predicate the tree scan runs."""
    graph = {"axis": {"structured"}, "structured": {"face_laws"}, "face_laws": {"axis"}, "leaf": set()}
    assert _cycles(graph) == frozenset({frozenset({"axis", "structured", "face_laws"})})
    assert _cycles({"a": {"b"}, "b": set()}) == frozenset()


@pytest.mark.foundation
def test_every_package_module_graph_is_acyclic_but_the_listed_cycles() -> None:
    # Every package at every depth: a cycle between the modules of a nested
    # package (`orpheus/transport/fields/`) is as much a misplaced concept as one
    # between top-level children, and a top-level scan cannot see it.
    packages = sorted(p.parent for p in ORPHEUS_ROOT.rglob("__init__.py") if p.parent != ORPHEUS_ROOT)
    # The denominator is stated, so an empty walk cannot read as a clean tree.
    assert len(packages) > 50, [p.name for p in packages]
    assert any(p.parent != ORPHEUS_ROOT for p in packages), "the walk reached no nested package"
    new: list[str] = []
    stale: list[str] = []
    for package_dir in packages:
        name = ".".join(package_dir.relative_to(ORPHEUS_ROOT).parts)
        found = _cycles(_intra_package_graph(package_dir))
        listed = _OPEN_INTRA_PACKAGE_CYCLES.get(name, frozenset())
        new += [f"{name}: {sorted(c)}" for c in found - listed]
        stale += [f"{name}: {sorted(c)}" for c in listed - found]
    stale += [f"{name}: no such package" for name in _OPEN_INTRA_PACKAGE_CYCLES
              if not (ORPHEUS_ROOT.joinpath(*name.split(".")) / "__init__.py").is_file()]
    assert not new, (
        "a module cycle inside a package (a concept sits in the wrong module): " + "; ".join(new)
    )
    assert not stale, (
        "a listed open cycle no longer exists; retire its _OPEN_INTRA_PACKAGE_CYCLES row: " + "; ".join(stale)
    )


# ---------------------------------------------------------------------------
# The memo package (unit memo-digest, specification part B 2.3, gates G1, G9, G13)
# ---------------------------------------------------------------------------
#
# ``orpheus/memo/`` sits between ``values`` and ``numerics``, beside ``geometry``: it imports the standard library, numpy and
# ``orpheus.values`` only; ``values`` and ``geometry`` do not import it. A source package with no row is UNCHECKED
# (``_check_source`` returns nothing), so the first red of G1 is the absent row.

_MEMO_FORBIDDEN_LEGS = [
    ("memo/x.py", "from orpheus.numerics.measure import M\n", "memo → numerics"),
    ("memo/x.py", "def f():\n    from orpheus.numerics import space\n", "memo → numerics"),
    ("memo/x.py", "from orpheus.geometry.chord import C\n", "memo → geometry"),
    ("geometry/x.py", "from orpheus.memo.traced_memo import traced_memo\n", "geometry → memo"),
    ("geometry/x.py", "from orpheus import memo\n", "geometry → memo"),
    ("values/x.py", "from orpheus.memo import traced_memo\n", "values → memo"),
]
_MEMO_ADMITTED_LEGS = [
    ("memo/x.py", "from orpheus.values.content import encode\nimport numpy\n"),
    ("memo/x.py", "from . import traced_memo\nfrom orpheus.memo import traced_memo\n"),
    ("numerics/x.py", "from orpheus.memo.traced_memo import traced_memo\n"),
]


@pytest.mark.foundation
def test_the_memo_package_has_its_layer_row_and_geometry_and_values_forbid_it() -> None:
    """G1. Red at base: ``orpheus/memo/`` does not exist, so the name is in no set and the row is absent."""
    assert (ORPHEUS_ROOT / "memo" / "__init__.py").is_file(), "orpheus/memo/ is not a package"
    assert "memo" in ORPHEUS_TOP_LEVEL
    assert "memo" in FORBIDDEN_EDGES, "the memo has no row: a module of orpheus/memo/ is unchecked"
    assert FORBIDDEN_EDGES["memo"] == ORPHEUS_TOP_LEVEL - VALUES_PACKAGES - {"memo"}
    assert "memo" in FORBIDDEN_EDGES["geometry"] and "memo" in FORBIDDEN_EDGES["values"]
    assert "memo" not in FORBIDDEN_EDGES["numerics"]


@pytest.mark.foundation
@pytest.mark.parametrize(("rel", "source", "edge"), _MEMO_FORBIDDEN_LEGS)
def test_the_linter_refuses_each_edge_into_or_out_of_the_memo(rel: str, source: str, edge: str) -> None:
    violations = _check_source(pathlib.PurePosixPath(rel), source)
    assert len(violations) == 1 and f"(forbidden: {edge})" in violations[0], violations


@pytest.mark.foundation
@pytest.mark.parametrize(("rel", "source"), _MEMO_ADMITTED_LEGS)
def test_the_linter_admits_each_allowed_memo_edge(rel: str, source: str) -> None:
    assert _check_source(pathlib.PurePosixPath(rel), source) == []


@pytest.mark.foundation
def test_the_real_memo_geometry_and_values_modules_obey_the_memo_rows() -> None:
    memo = sorted((ORPHEUS_ROOT / "memo").glob("*.py"))
    assert len(memo) >= 4, f"input count {len(memo)}: orpheus/memo/ holds the package and the three modules"
    checked = [*memo, *sorted((ORPHEUS_ROOT / "geometry").rglob("*.py")), *sorted((ORPHEUS_ROOT / "values").glob("*.py"))]
    assert not [v for path in checked for v in _check_module(path)]


@pytest.mark.foundation
def test_the_reference_interface_names_only_numerics_modules_that_exist_and_not_the_memo() -> None:
    """G9. The existence leg is green at base; the absence of ``traced_memo`` is red at base (the member is listed today); the
    planted member shows the existence leg can fail."""
    def missing(names: frozenset[str]) -> list[str]:
        return sorted(n for n in names if not ((ORPHEUS_ROOT / "numerics" / f"{n}.py").is_file() or (ORPHEUS_ROOT / "numerics" / n / "__init__.py").is_file()))

    assert missing(REFERENCE_INTERFACE_NUMERICS | {"no_such_module"}) == ["no_such_module"]
    assert missing(REFERENCE_INTERFACE_NUMERICS) == []
    assert "traced_memo" not in REFERENCE_INTERFACE_NUMERICS, "the memo is a package of its own that a reference imports freely"


@pytest.mark.foundation
def test_the_memo_loads_only_values_and_itself_in_a_fresh_interpreter() -> None:
    """G13. Red at base: ``orpheus.memo`` does not exist (the child raises); today the numerics home loads 50 orpheus modules.
    The child exits unless ``orpheus.__file__`` is under ORPHEUS_ROOT (a child run elsewhere imports the main tree)."""
    probe = (f"import orpheus, os\nif not os.path.realpath(orpheus.__file__).startswith({str(ORPHEUS_ROOT)!r}): raise SystemExit('wrong tree')\n"
             "import orpheus.memo.traced_memo")
    loaded = _cold_loaded_modules(probe)
    assert "orpheus.memo.traced_memo" in loaded, loaded
    outside = sorted(m for m in loaded if m != "orpheus" and m.split(".")[1] not in ("memo", "values"))
    assert not outside, f"importing the memo loaded modules outside orpheus.memo and orpheus.values: {outside}"
    assert "orpheus.values.content" in loaded
