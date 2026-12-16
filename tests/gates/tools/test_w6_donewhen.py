"""The done-when script of the geometry wave (``tools/ontology/w6_donewhen.py``): its three gates.

The script reads every done-when row of the wave as a static AST predicate over ``orpheus/``, plus one
runtime row (DW1), and exits 0 when every row is at its target, 1 when a row is red, and 2 when a planted
control is not found. A reading is evidence only if the instrument that gave it can read otherwise, so the
gates here test the instrument and not the tree: they never read a tree member and never depend on how far
the geometry wave has got.

Interface points the gates read (the script's design): ``ROWS``, a tuple of ``Row(id, scan, target,
control)``; ``Row.scan(tree)`` returns a ``Reading(count, members)``, where ``tree`` maps each repository
path under ``orpheus/`` to its parsed ``ast.Module``; ``Row.control`` is a source string (a planted module
for DW1); ``main(tree, rows=ROWS, dw1_module=..., space=...)`` takes a ``pathlib.Path`` and returns the exit
code, printing one line per row that starts with the row id and ends in ``GREEN``, ``RED`` or
``ABSENT <name>``. Every test imports the script inside its body, so with the script absent each gate is
red for its own reason (``ModuleNotFoundError``) and not as one collection error.

Interpreter class U (every assertion identical under ``python -O`` and plain). Helpers raise or return.

Ladder (declared per test by ``rests_on``): G0a (the controls are found) and G0c (the imports) are the
foundations; G0b (the exit codes) rests on G0a, since a control that is not found makes the exit-code
reading meaningless.
"""
from __future__ import annotations

import ast
import dataclasses
import importlib
import os
import pathlib
import subprocess
import sys
import textwrap
from types import ModuleType
from typing import Any

import pytest

pytestmark = pytest.mark.foundation

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
SCRIPT = REPO_ROOT / "tools" / "ontology" / "w6_donewhen.py"
ME = "tests/gates/tools/test_w6_donewhen.py::"
G0A = ME + "test_every_static_rows_control_is_found_and_a_clean_module_reads_zero"

# One row per row of section 1 of the specification except DW11 (gated by its own runtime gate).
ROW_IDS = {"DW1", "DW2a", "DW2b", "DW3a", "DW3b", "DW3c", "DW4", "DW5", "DW6", "DW7", "DW8", "DW9", "DW10", "DW12"}
CLEAN = "def f():\n    return 0\n"
PLANTED_PATH = "orpheus/geometry/_planted.py"
DELETED_NAMES = {"SubgroupOfO3", "StructuredGeometry", "Chart", "Mesh1D", "Mesh2D", "AxisMesh", "RadialAxisMesh"}
ALLOWED_ORPHEUS = {
    ("orpheus", None),
    ("orpheus.geometry.manifold", "RealSpace"),
    ("orpheus.geometry.manifold", "Quotient"),
    ("orpheus.geometry.coord", "CoordSystem"),
}


def script() -> ModuleType:
    return importlib.import_module("tools.ontology.w6_donewhen")


def tree_of(code: str, path: str = PLANTED_PATH) -> dict[str, ast.Module]:
    return {path: ast.parse(code)}


def static_rows(mod: ModuleType) -> list[Any]:
    return [row for row in mod.ROWS if row.id != "DW1"]


def imported_targets(source: str) -> list[tuple[str, str | None]]:
    """Every ``(module, name)`` an ``import`` or ``from ... import`` statement of ``source`` binds, function
    bodies included. ``import a.b`` is ``("a.b", None)``; a relative import keeps its dots in the module."""
    found: list[tuple[str, str | None]] = []
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, ast.Import):
            found += [(alias.name, None) for alias in node.names]
        elif isinstance(node, ast.ImportFrom):
            found += [("." * node.level + (node.module or ""), alias.name) for alias in node.names]
    return found


def import_violations(source: str) -> list[str]:
    """What the script may not import: a name a geometry unit deletes, or an ``orpheus`` import beyond the
    allowed set; anything else must be standard library (by top-level module)."""
    bad: list[str] = []
    for module, name in imported_targets(source):
        parts = set(module.split(".")) | ({name} if name else set())
        if parts & DELETED_NAMES or "faces" in module.split(".") or name == "faces":
            bad.append(f"{module}:{name} names a deleted symbol")
        elif module.split(".")[0] == "orpheus":
            if (module, name) not in ALLOWED_ORPHEUS:
                bad.append(f"{module}:{name} is not an allowed orpheus import")
        elif module.startswith("."):
            bad.append(f"{module}:{name} is relative")
        elif module.split(".")[0] not in sys.stdlib_module_names:
            bad.append(f"{module}:{name} is not standard library")
    return bad


def module_level_imports(source: str) -> list[tuple[str, str | None]]:
    """The imports that are direct statements of the module body (not inside a function or the entry's ``if``)."""
    found: list[tuple[str, str | None]] = []
    for node in ast.parse(source).body:
        if isinstance(node, ast.Import):
            found += [(alias.name, None) for alias in node.names]
        elif isinstance(node, ast.ImportFrom):
            found += [(node.module or "", alias.name) for alias in node.names]
    return found


def run_script(tree_root: pathlib.Path, cwd: pathlib.Path) -> subprocess.CompletedProcess[str]:
    """The script as the maintainer runs it: ``python -I`` from a directory outside the repository."""
    env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "ORPHEUS_TREE")}
    env["ORPHEUS_TREE"] = str(tree_root)
    return subprocess.run([sys.executable, "-I", str(SCRIPT)], cwd=cwd, env=env, capture_output=True, text=True,
                          timeout=600)


def test_the_script_has_one_row_per_row_of_the_wave() -> None:
    """The row ids are exactly the 14 rows of section 1 except DW11 (G3b's), each once."""
    mod = script()
    ids = [row.id for row in mod.ROWS]
    assert sorted(ids) == sorted(ROW_IDS), (sorted(ids), sorted(ROW_IDS))
    assert len(ids) == len(set(ids)), "a row appears twice"


def test_every_static_rows_control_is_found_and_a_clean_module_reads_zero() -> None:
    """G0a. For each of the 13 static rows, ``scan`` on a tree made of the row's own planted control alone reads
    at least 1, and on a planted negative (a function returning 0) reads 0. The first half is the positive
    control (a zero on the real tree is believed only beside it); the second half says the predicate is not
    vacuously true. Named red input (X1): replace DW4's ``searchsorted`` predicate by one that matches nothing
    and DW4's control reads 0."""
    mod = script()
    rows = static_rows(mod)
    assert len(rows) == 13, [row.id for row in rows]
    lost = [row.id for row in rows if row.scan(tree_of(row.control)).count < 1]
    assert not lost, f"controls not found by their own predicate: {lost}"
    noisy = {row.id: row.scan(tree_of(CLEAN)).count for row in rows if row.scan(tree_of(CLEAN)).count != 0}
    assert not noisy, f"a clean module reads nonzero: {noisy}"


@pytest.mark.rests_on(G0A)
def test_a_planted_tree_with_the_dw1_lookup_failing_reads_red_without_a_traceback(
        tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str]) -> None:
    """G0b, first leg. On a planted tree with ``dw1_module`` naming a module that does not exist, ``main``
    returns 1 (a red row), prints ``ABSENT group_of`` and no traceback. Named red input: let the lookup raise
    ``AttributeError`` in place of reading red, and ``main`` raises or the line is absent."""
    mod = script()
    plant = tmp_path / PLANTED_PATH
    plant.parent.mkdir(parents=True)
    plant.write_text(CLEAN)
    code = mod.main(tmp_path, dw1_module="_w6_absent")
    out = capsys.readouterr()
    assert code == 1, (code, out.out)
    assert "ABSENT group_of" in out.out, out.out
    assert "Traceback" not in out.out + out.err


@pytest.mark.rests_on(G0A)
def test_dw1_reads_its_target_on_its_planted_module_and_a_lost_control_exits_two(
        tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]) -> None:
    """G0b, second leg. DW1's control (a temporary module whose ``group_of(c, d)`` returns ``"trivial"``, with a
    stub ``space`` whose ``quotient(g)`` returns an instance of ``Quotient``) alone reads GREEN and ``main``
    returns 0; the same row with the module absent returns 1. With one static row's ``control`` replaced by a
    module that does not trigger it, ``main`` returns 2 even though the other rows are red (2 takes
    precedence over 1)."""
    from orpheus.geometry.manifold import Quotient
    mod = script()
    name = "_w6_dw1_control"
    (tmp_path / f"{name}.py").write_text(textwrap.dedent("""\
        def group_of(c, d):
            return "trivial"
        """))
    monkeypatch.syspath_prepend(str(tmp_path))
    monkeypatch.delitem(sys.modules, name, raising=False)
    tree_dir = tmp_path / "tree"
    plant = tree_dir / PLANTED_PATH
    plant.parent.mkdir(parents=True)
    plant.write_text(CLEAN)

    class StubSpace:
        def quotient(self, g: object) -> object:
            return object.__new__(Quotient)

    dw1 = tuple(row for row in mod.ROWS if row.id == "DW1")
    assert len(dw1) == 1
    code = mod.main(tree_dir, rows=dw1, dw1_module=name, space=StubSpace)
    out = capsys.readouterr().out
    line = next(ln for ln in out.splitlines() if ln.startswith("DW1"))
    assert code == 0 and "GREEN" in line and "RED" not in line and "ABSENT" not in line, (code, out)

    assert mod.main(tree_dir, rows=dw1, dw1_module="_w6_absent", space=StubSpace) == 1
    capsys.readouterr()

    row = next(r for r in static_rows(mod) if r.id == "DW4")
    lost = dataclasses.replace(row, control=CLEAN)
    rows = tuple(lost if r.id == "DW4" else r for r in mod.ROWS)
    code = mod.main(tree_dir, rows=rows, dw1_module="_w6_absent")
    out = capsys.readouterr().out
    assert code == 2 and "CONTROL FAILED DW4" in out, (code, out)


@pytest.mark.rests_on(G0A)
def test_the_tree_check_exits_two_when_orpheus_is_not_the_named_tree(tmp_path: pathlib.Path) -> None:
    """G0b, subprocess leg. Run as ``python -I <script>`` from a directory outside the repository: with
    ``ORPHEUS_TREE`` naming an empty directory (``orpheus`` then resolves elsewhere, or not at all) the exit
    code is 2 and ``CONTROL FAILED tree`` is printed; with ``ORPHEUS_TREE`` naming this repository's root the
    line is not printed. Named red input: drop the tree check from a copy of the script, and the first
    assertion reddens."""
    empty = tmp_path / "empty_tree"
    empty.mkdir()
    outside = tmp_path / "cwd"
    outside.mkdir()
    refused = run_script(empty, outside)
    assert refused.returncode == 2 and "CONTROL FAILED tree" in refused.stdout, (refused.returncode, refused.stdout,
                                                                                refused.stderr)
    accepted = run_script(REPO_ROOT, outside)
    assert "CONTROL FAILED tree" not in accepted.stdout, accepted.stdout
    assert str(REPO_ROOT) in accepted.stdout, "the script must print the orpheus.__file__ it resolved"


def test_the_script_imports_nothing_a_geometry_unit_deletes() -> None:
    """G0c. An AST read of the script's import statements (function bodies included, by ``ast.walk``) finds only
    the standard library, ``orpheus`` itself, ``RealSpace`` and ``Quotient`` of ``orpheus.geometry.manifold``
    and ``CoordSystem`` of ``orpheus.geometry.coord``; no deleted name of the specification is imported (the
    predicates name them as strings, which is legal); and the module body's own import statements are the
    standard library alone, so the entry's path insertion precedes every ``orpheus`` import.

    The checker is validated first on planted sources (X1): each forbidden spelling is flagged and the
    allowed set is not. Named red input: add ``from orpheus.geometry.symmetry import SubgroupOfO3``."""
    planted_bad = [
        "from orpheus.geometry.symmetry import SubgroupOfO3\n",
        "def f():\n    from orpheus.geometry.faces import face_normal\n",
        "import orpheus.mesh.structured\n",
        "from orpheus.geometry.chart import Chart\n",
        "import numpy\n",
    ]
    planted_good = [
        "import ast, sys\nfrom pathlib import Path\n",
        "def f():\n    from orpheus.geometry.manifold import RealSpace, Quotient\n"
        "    from orpheus.geometry.coord import CoordSystem\n    import orpheus\n",
    ]
    assert all(import_violations(src) for src in planted_bad), [import_violations(s) for s in planted_bad]
    assert not any(import_violations(src) for src in planted_good), [import_violations(s) for s in planted_good]

    source = SCRIPT.read_text()
    assert imported_targets(source), "the script imports nothing at all: the reader found no statement"
    assert not import_violations(source), import_violations(source)
    top = module_level_imports(source)
    assert top, "the control for the module-level reader: the script imports something at module level"
    assert all(m.split(".")[0] in sys.stdlib_module_names for m, _ in top), top
