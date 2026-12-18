"""The done-when script of the geometry wave (``tools/ontology/w6_donewhen.py``): its three gates.

The script reads every done-when row of the wave as a static AST predicate over ``orpheus/``, plus one
runtime row (DW1), and exits 0 when every row is at its target, 1 when a row is red, and 2 when a planted
control is not found. A reading is evidence only if the instrument that gave it can read otherwise, so the
gates here test the instrument and not the tree: they never read a tree member and never depend on how far
the geometry wave has got.

Interface points the gates read (the script's design): ``ROWS``, a tuple of ``StaticRow`` and one
``RuntimeRow`` (DW1), each with an id, a target and a planted control; a static row scans a tree, which maps
each repository path under ``orpheus/`` to a ``ParsedModule`` (the syntax and the lines that carry a tag),
into a ``Reading`` of a count and its members; ``main(tree, rows=ROWS, dw1_module=..., space=...)`` takes a ``pathlib.Path`` and returns the exit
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

from tests.gates._retired import _controls

pytestmark = pytest.mark.foundation

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
SCRIPT = REPO_ROOT / "tools" / "ontology" / "w6_donewhen.py"
ME = "tests/gates/tools/test_w6_donewhen.py::"
G0A = ME + "test_every_static_rows_control_is_found_and_a_clean_module_reads_zero"

# One row per row of section 1 of the specification except DW11 (gated by its own runtime gate).
ROW_IDS = {"DW1", "DW2a", "DW2b", "DW3a", "DW3b", "DW3c", "DW4", "DW5", "DW6", "DW7", "DW8", "DW9", "DW10", "DW12"}
CLEAN = "def f():\n    return 0\n"
DELETED_NAMES = {"SubgroupOfO3", "StructuredGeometry", "Chart", "Mesh1D", "Mesh2D", "AxisMesh", "RadialAxisMesh"}
ALLOWED_ORPHEUS = {
    ("orpheus", None),
    ("orpheus.geometry.manifold", "RealSpace"),
    ("orpheus.geometry.manifold", "Quotient"),
    ("orpheus.geometry.coord", "CoordSystem"),
}


def script() -> ModuleType:
    return importlib.import_module("tools.ontology.w6_donewhen")


def planted_path() -> str:
    return script().PLANTED_PATH


def tree_of(code: str, path: str | None = None) -> dict[str, Any]:
    """A tree of one module, parsed by the script's own reader so that a debt tag in ``code`` is read."""
    mod = script()
    return {path or mod.PLANTED_PATH: mod.parse_source(code)}


def trees_of(**files: str) -> dict[str, Any]:
    """A tree of several modules; the keyword is the path with ``__`` for ``/`` and ``_py`` for ``.py``."""
    mod = script()
    return {name.replace("__", "/").removesuffix("_py") + ".py": mod.parse_source(code) for name, code in files.items()}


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


# The exact reading of each static row's planted control, pinned here from the specification's arms and not
# read back from the script: every arm of a row's predicate holds one member of its control, so a lost arm
# lowers the count.
COUNTS = {"DW2a": 5, "DW2b": 6, "DW3a": 1, "DW3b": 3, "DW3c": 3, "DW4": 3, "DW5": 3, "DW6": 2, "DW7": 5,
          "DW8": 2, "DW9": 4, "DW10": 12, "DW12": 5}


def test_every_static_rows_control_is_found_and_a_clean_module_reads_zero() -> None:
    """G0a. For each of the 13 static rows, ``scan`` on a tree made of the row's own planted control alone reads
    exactly the pinned count (every arm of the predicate holds one member), the row's ``control_found`` agrees,
    the control is NOT at the row's target, and a planted negative (a function returning 0) reads 0. The first
    half is the positive control (a zero on the real tree is believed only beside it); the second half says
    the predicate is not vacuously true. Named red input (X1): drop DW4's ``searchsorted`` arm and DW4's
    control reads 2, not 3."""
    mod = script()
    rows = static_rows(mod)
    assert len(rows) == 13, [row.id for row in rows]
    assert {row.id for row in rows} == set(COUNTS)
    reads = {row.id: row.scan(tree_of(row.control)) for row in rows}
    wrong = {rid: (r.count, COUNTS[rid]) for rid, r in reads.items() if r.count != COUNTS[rid]}
    assert not wrong, f"control readings differ from the pinned arms (got, pinned): {wrong}"
    lost = [row.id for row in rows if not row.control_found()]
    assert not lost, f"controls not found by their own predicate: {lost}"
    at_target = [row.id for row in rows if row.target(reads[row.id])]
    assert not at_target, f"a control must read off its target, or the target is untested: {at_target}"
    noisy = {row.id: row.scan(tree_of(CLEAN)).count for row in rows if row.scan(tree_of(CLEAN)).count != 0}
    assert not noisy, f"a clean module reads nonzero: {noisy}"


def reading_at(row_id: str, tree: dict[str, Any]) -> Any:
    return next(r for r in static_rows(script()) if r.id == row_id).scan(tree)


def verdict(row_id: str, tree: dict[str, Any]) -> bool:
    row = next(r for r in static_rows(script()) if r.id == row_id)
    return bool(row.target(row.scan(tree)))


TAGGED = "def f(c):\n    # ELEGANCE-DEBT[guard]: a branch\n    return c is CoordSystem.CYLINDRICAL\n"
UNTAGGED = "def f(c):\n    return c is CoordSystem.CYLINDRICAL\n"
HELPER_TAGGED = ("def outer(c):\n    def inner():\n        # ELEGANCE-DEBT[guard]: the helper\n        return 1\n"
                 "    return c is CoordSystem.CYLINDRICAL\n")


def test_each_rows_target_reads_true_at_a_planted_target_tree_and_false_off_it() -> None:
    """G0d. The verdict of each row is the row's ``target`` on its reading, and a verdict is evidence only if
    a planted tree on each side of it flips it. For the rows whose target is not ``count == 0`` this is the only
    gate that reads the target. Named red input: make any one target ``lambda r: True``."""
    mod = script()
    # DW2a and DW2b: a tag moves an sn / cp branch to the target, an untagged one does not; geometry, mesh and
    # transport are at target only at zero; mc and moc are not a target for DW2a; DW2b targets every package.
    for pkg in ("sn", "cp"):
        assert verdict("DW2a", tree_of(TAGGED, f"orpheus/{pkg}/_p.py")), pkg
        assert not verdict("DW2a", tree_of(UNTAGGED, f"orpheus/{pkg}/_p.py")), pkg
        assert not verdict("DW2a", tree_of(HELPER_TAGGED, f"orpheus/{pkg}/_p.py")), "a helper's tag tags its outer"
    for pkg in ("geometry", "mesh", "transport"):
        assert not verdict("DW2a", tree_of(TAGGED, f"orpheus/{pkg}/_p.py")), pkg
        assert not verdict("DW2a", tree_of(UNTAGGED, f"orpheus/{pkg}/_p.py")), pkg
    for pkg in ("mc", "moc"):
        assert verdict("DW2a", tree_of(UNTAGGED, f"orpheus/{pkg}/_p.py")), pkg
    assert verdict("DW2a", tree_of(CLEAN))
    edge = "def group_of(c, d):\n    return c is CoordSystem.CYLINDRICAL\n"
    assert verdict("DW2a", tree_of(edge, "orpheus/geometry/spatial_group.py")), "the parse edge is admitted"
    assert not verdict("DW2a", tree_of(edge, "orpheus/geometry/other.py")), "the parse edge is by path and name"
    relabel = "def f(p):\n    if p.is_cartesian:\n        return 1\n"
    tagged_relabel = "def f(p):\n    # SCOPE-BOUNDARY[guard]: x\n    if p.is_cartesian:\n        return 1\n"
    assert verdict("DW2b", tree_of(tagged_relabel, "orpheus/sn/_p.py")) and verdict("DW2b", tree_of(CLEAN))
    assert not verdict("DW2b", tree_of(relabel, "orpheus/mc/_p.py")) and not verdict("DW2b", tree_of(relabel))
    # DW3a: exactly the class in face.py.
    face = "class Face:\n    pass\n"
    assert verdict("DW3a", tree_of(face, mod.FACE_MODULE))
    assert not verdict("DW3a", {}) and not verdict("DW3a", tree_of(face))
    assert not verdict("DW3a", {**tree_of(face, mod.FACE_MODULE), **tree_of(face, "orpheus/geometry/other.py")})
    # DW3b, DW3c: the home of the strings and the string parser are exempt; a near miss in a word is not a site.
    assert verdict("DW3b", tree_of('x = "xmin"\n', mod.FACE_MODULE))
    assert verdict("DW3b", tree_of('def f(u):\n    return f"{u} admin", f"{u}_min"\n'))
    assert not verdict("DW3b", tree_of('x = "xmin"\n'))
    assert verdict("DW3c", tree_of("face_normal(1)\n", mod.FACE_MODULE))
    assert not verdict("DW3c", tree_of("face_normal(1)\n"))
    assert not verdict("DW3c", tree_of("face_normal(1)\n", "orpheus/geometry/faces.py")), "the retired parser's path is exempt no longer"
    # DW4: the one search (``LevelCuts._search``) and the named non-locators are exempt, a docstring mention is not a scan.
    search = "def interval_of(x, e):\n    return searchsorted(e, x)\n"
    home = "class LevelCuts:\n    def _search(self, x, e):\n        return searchsorted(e, x)\n"
    assert verdict("DW4", tree_of(home, "orpheus/geometry/region_partition.py"))
    assert not verdict("DW4", tree_of(home, "orpheus/geometry/other.py"))
    assert verdict("DW4", tree_of('def f():\n    "searchsorted"\n'))
    assert not verdict("DW4", tree_of(search))
    # DW5: exactly the class Domain in domain.py.
    domain = "class Domain:\n    materials: tuple[int, ...]\n"
    assert verdict("DW5", tree_of(domain, "orpheus/geometry/domain.py"))
    assert not verdict("DW5", {}), "losing the one holder must not read at target"
    assert not verdict("DW5", tree_of(domain, "orpheus/geometry/other.py"))
    assert not verdict("DW5", {**tree_of(domain, "orpheus/geometry/domain.py"), **tree_of(domain, "orpheus/mesh/m.py")})
    # DW6: exactly one mesh class and no isinstance site; derivations are not production.
    mesh = "class Mesh1D:\n    pass\n"
    assert verdict("DW6", tree_of(mesh))
    assert not verdict("DW6", {}) and not verdict("DW6", tree_of(mesh + "class Mesh2D:\n    pass\n"))
    assert not verdict("DW6", tree_of(mesh + "def f(m):\n    return isinstance(m, Mesh1D)\n"))
    assert not verdict("DW6", tree_of(mesh, "orpheus/derivations/_p.py")), "derivations classes are not counted"
    assert dict(reading_at("DW6", tree_of("def f(m):\n    return m.ndim == 1\n", "orpheus/mesh/_p.py")).census) == {"mesh": 1}
    assert dict(reading_at("DW6", tree_of("def f(m):\n    return m.ndim == 1\n", "orpheus/derivations/_p.py")).census) == {"derivations": 1}
    # DW10: the face's own module, whose name is the section's letter of its axis, is exempt; the same read elsewhere is not.
    letter = 'def name(face):\n    return f"{AXIS_NAMES[face.axis]}max"\n'
    assert verdict("DW10", tree_of(letter, mod.FACE_MODULE)) and not verdict("DW10", tree_of(letter, "orpheus/geometry/other.py"))
    # DW9: every holder is in sn and AxisCoord is gone.
    holder = "class K:\n    coord: CoordSystem\n"
    assert verdict("DW9", tree_of(holder, "orpheus/sn/_p.py")) and verdict("DW9", tree_of(CLEAN))
    assert not verdict("DW9", tree_of(holder)) and not verdict("DW9", tree_of("class AxisCoord:\n    pass\n", "orpheus/sn/_p.py"))
    # DW12: a read that is not the receiver of an unlisted attribute is admitted, and the homonym is excluded.
    assert verdict("DW12", tree_of("def f(q):\n    return q.by\n"))
    assert verdict("DW12", tree_of("def f(q):\n    return q.by.dim\n", mod.CERTIFICATE_MODULE))
    assert not verdict("DW12", tree_of("def f(q):\n    return q.by.dim\n"))
    assert not verdict("DW12", tree_of("x = SubgroupOfO3\n"))
    assert reading_at("DW12", tree_of("def f(q):\n    return q.by\n")).count == 1
    # DW1: six pairs of six.
    assert mod.target_dw1(mod.Reading(6)) and not mod.target_dw1(mod.Reading(5)) and not mod.target_dw1(mod.Reading(0))


def test_a_predicate_arm_the_control_cannot_hold_reads_alone() -> None:
    """G0e. The arms that a one-file control cannot separate, each on its own plant: the two spellings of
    ``SubgroupOfO3`` count a file each; an f-string suffix needs a formatted value before it; a function that
    only names ``searchsorted`` in a docstring or in a nested function does not own the call; and a parsed
    module cannot be built without its tag lines, so a tree of plain ``ast`` output is a type error."""
    mod = script()
    both = trees_of(a_py="x = SubgroupOfO3\n", b_py="def f(m):\n    return m.SubgroupOfO3\n")
    assert reading_at("DW12", both).count == 2
    assert reading_at("DW3b", tree_of('def f(u):\n    return f"{u}min"\n')).count == 1
    assert reading_at("DW3b", tree_of('def f(u):\n    return f"a min"\n')).count == 0
    nested = "def outer():\n    def inner(x, e):\n        return searchsorted(e, x)\n"
    assert [str(m) for m in reading_at("DW4", tree_of(nested)).members] == [mod.PLANTED_PATH + "::outer.inner"]
    assert reading_at("DW3a", tree_of("class Other:\n    pass\n")).count == 0, "DW3a names the class Face only"
    holder = "class K:\n    materials: object\n"
    assert reading_at("DW5", tree_of(holder)).count == 1
    assert reading_at("DW5", tree_of(holder, "orpheus/sn/_p.py")).count == 0, "``materials`` is an id map in geometry and mesh only"
    assert dict(reading_at("DW6", tree_of(next(r for r in static_rows(mod) if r.id == "DW6").control)).census) == {"production": 5}
    with pytest.raises(TypeError):
        mod.ParsedModule(ast.parse(CLEAN))  # type: ignore[call-arg]


def test_the_tag_reader_reads_a_planted_tag_and_only_the_functions_own_lines() -> None:
    """G0f. ``is_tagged`` through ``parse_source``: a comment holding ``ELEGANCE-DEBT[`` or ``SCOPE-BOUNDARY[`` in
    the function's own lines tags it; the same function without the comment does not; a tag inside a nested
    helper tags the helper and not the function around it. Named red input: ``is_tagged`` always True."""
    mod = script()
    assert [m.tagged for m in reading_at("DW2a", tree_of(TAGGED)).members] == [True]
    assert [m.tagged for m in reading_at("DW2a", tree_of(UNTAGGED)).members] == [False]
    assert [m.tagged for m in reading_at("DW2a", tree_of(UNTAGGED.replace("return", "# SCOPE-BOUNDARY[g]\n    return"))).members] == [True]
    assert [(m.qualname, m.tagged) for m in reading_at("DW2a", tree_of(HELPER_TAGGED)).members] == [("outer", False)]
    on_a_lambda = UNTAGGED.replace("return", "key = lambda v: v  # SCOPE-BOUNDARY[g]\n    return")  # a lambda carries no tag of its own
    assert [m.tagged for m in reading_at("DW2a", tree_of(on_a_lambda)).members] == [True]
    assert mod.parse_source(TAGGED).tag_lines == frozenset({2})


@pytest.mark.rests_on(G0A)
def test_a_planted_tree_with_the_dw1_lookup_failing_reads_red_without_a_traceback(
        tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str]) -> None:
    """G0b, first leg. On a planted tree with ``dw1_module`` naming a module that does not exist, ``main``
    returns 1 (a red row), prints ``ABSENT group_of`` and no traceback. Named red input: let the lookup raise
    ``AttributeError`` in place of reading red, and ``main`` raises or the line is absent."""
    mod = script()
    plant = tmp_path / planted_path()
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
    from orpheus.geometry.manifold import FlatQuotient
    mod = script()
    name = "_w6_dw1_control"
    (tmp_path / f"{name}.py").write_text(textwrap.dedent("""\
        def group_of(c, d):
            return "trivial"
        """))
    monkeypatch.syspath_prepend(str(tmp_path))
    monkeypatch.delitem(sys.modules, name, raising=False)
    tree_dir = tmp_path / "tree"
    plant = tree_dir / planted_path()
    plant.parent.mkdir(parents=True)
    plant.write_text(CLEAN)

    class StubSpace:
        def quotient(self, g: object) -> object:
            return object.__new__(FlatQuotient)  # a concrete arm: the head is abstract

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
        _controls.PLANTED_CHART_IMPORT,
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


def test_dw4_the_home_is_the_one_search_and_a_second_search_beside_it_reads() -> None:
    """The witness of DW4's home (the point form of the partition, which gives ``interval_of`` and ``interval_at`` one shared
    ``LevelCuts._search``). The home is ``LevelCuts._search``: a planted ``LevelCuts`` whose ``_search`` holds the
    ``searchsorted`` reads 0, one whose ``interval_of`` holds its own ``searchsorted`` beside ``_search`` reads exactly 1, and the
    member is ``LevelCuts.interval_of``; the same module with the search moved back into ``interval_of`` reads 1 (the old home
    is no longer exempt).
    Named red input (X1): ``LOCATOR_HOME`` names ``LevelCuts.interval_of`` today, so the first plant reads 1 (its ``_search`` is
    counted) and the second reads the member ``LevelCuts._search`` as well as ``LevelCuts.interval_of``.
    Mutation for the reviewers: leave ``LOCATOR_HOME`` at ``interval_of``; both plants redden.
    """
    mod = script()
    path = "orpheus/geometry/region_partition.py"
    one = "class LevelCuts:\n    def _search(self, v):\n        return searchsorted(self.cuts, v)\n    def interval_of(self, v):\n        return self._search(v)\n"
    two = ("class LevelCuts:\n    def _search(self, v):\n        return searchsorted(self.cuts, v)\n"
           "    def interval_of(self, v):\n        return searchsorted(self.cuts, v, side='left')\n")
    moved_back = "class LevelCuts:\n    def interval_of(self, v):\n        return searchsorted(self.cuts, v)\n"
    assert mod.LOCATOR_HOME == path + "::LevelCuts._search"
    assert reading_at("DW4", tree_of(one, path)).count == 0
    second = reading_at("DW4", tree_of(two, path))
    assert second.count == 1 and [m.qualname for m in second.members] == ["LevelCuts.interval_of"]
    assert reading_at("DW4", tree_of(moved_back, path)).count == 1


def test_dw3c_reads_a_parser_call_planted_in_the_real_tree_at_the_retired_parsers_path() -> None:
    """DW3c on the tree as it stands, plus one module at the path of the retired string parser that defines ``face_normal``
    and calls it once: the reading rises by exactly one. The parser's own module was exempt while it existed, and an
    exemption kept after its deletion would hide a parser re-created at that path (the instrument would read zero on a
    tree that holds one), so this is the witness that no dead exemption remains."""
    mod = script()
    tree = mod.load_tree(REPO_ROOT)
    assert "orpheus/geometry/faces.py" not in tree, "the string parser's module is retired"
    planted = {**tree, "orpheus/geometry/faces.py": mod.parse_source('def face_normal(face):\n    return face\n\n\nface_normal("xmin")\n')}
    assert mod.scan_dw3c(planted).count == mod.scan_dw3c(tree).count + 1
