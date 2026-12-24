r"""Every ``ELEGANCE-DEBT[<word>]`` token in ``orpheus/`` (``guard`` and every other bracket word, N09) carries its issue and its
retiring change — the debt ledger the ``coding-standards`` rule promises.

**The rule** (``.claude/rules/coding-standards.md``, "A guard is elegance debt
— tag it, and name what retires it", ``[R]`` user 2026-09-07): a runtime guard
is a protection *today* and never the target state; every guard that lands
carries the token ``ELEGANCE-DEBT[guard]``, the issue number that prices its
retirement, and ONE sentence naming the structural change that makes the
guarded mistake unspellable. ``grep -rn "ELEGANCE-DEBT" orpheus/`` is then the
ledger — and a ledger is only as honest as its entries, which is what this
gate reads.

**Three legs, per ``plan-authoring`` §6c (a gate lands with the case it
catches):**

* **structure** — every token line carries ``#<issue>`` and a non-empty
  sentence within three lines that names a change (the predicate below);
* **non-vacuity** — at least ONE tagged guard exists in ``orpheus/`` (`[M]`
  the token count was **0** before CS4c step 6 item 6.3 landed the first,
  ``FullField.require_member`` / #457 — a gate over an empty population is
  vacuously green, so this file lands in the SAME commit as the first token);
* **positive control, inside the body** — a fixture string carrying the token
  WITHOUT an issue number is classified as a violation by the same predicate
  that scans the tree, so a broken predicate cannot read the tree as clean
  (``code-search``: validate a filter against a known member before trusting
  its negative).

Python ``re`` over ``pathlib.rglob``, never the shell (``grep`` here is
ugrep, and a completeness claim is re-run in Python). Foundation mark:
a corpus invariant, no physics claim.
"""

from __future__ import annotations

import pathlib
import re

import pytest

from tests.gates import _refusal_gates as rg

pytestmark = pytest.mark.foundation

#: EVERY ``ELEGANCE-DEBT[<word>]`` token, whatever the bracket word (``guard``, ``pairing-chart``, ...): a word no ledger read would be a debt the ledger cannot see (N09, qa 3).
_TOKEN = re.compile(r"ELEGANCE-DEBT\[[^\]\n]+\]")
_ISSUE = re.compile(r"#\d+")
#: A sentence that NAMES a change: "retires when …", "until …", "when …".
_RETIRING_CHANGE = re.compile(r"\b(retires?|retired|until|when)\b", re.IGNORECASE)


def _repo_root() -> pathlib.Path:
    return pathlib.Path(__file__).resolve().parents[2]


def _violations_in(text: str, *, label: str) -> list[str]:
    """Every token in ``text`` that lacks an issue number on its line or a
    retiring-change sentence within ±3 lines — the ONE predicate both the
    tree scan and the positive control run."""
    lines = text.splitlines()
    out: list[str] = []
    for i, line in enumerate(lines):
        if not _TOKEN.search(line):
            continue
        if not _ISSUE.search(line):
            out.append(f"{label}:{i + 1}: token without an issue number")
            continue
        window = " ".join(lines[max(0, i - 3): i + 4])
        if not _RETIRING_CHANGE.search(window):
            out.append(
                f"{label}:{i + 1}: token names no retiring change within ±3 lines"
            )
    return out


def _tagged_guards(
    root: pathlib.Path | None = None,
) -> tuple[list[str], list[str], list[tuple[str, str]]]:
    """``(token sites, violations, token lines)`` over every ``*.py`` under ``root``.

    ``root`` is an ``orpheus/`` directory (default: the repository's); a mutation is a copy of it
    (``plan`` 5.3: every walk takes a root path). A token line is ``(site, text)``; the wave leg
    reads those, so the token is walked once.
    """
    root = _repo_root() / "orpheus" if root is None else root
    sites: list[str] = []
    violations: list[str] = []
    token_lines: list[tuple[str, str]] = []
    for path in sorted(root.rglob("*.py")):
        text = path.read_text(encoding="utf-8")
        rel = path.relative_to(root.parent).as_posix()
        for i, line in enumerate(text.splitlines()):
            if _TOKEN.search(line):
                sites.append(f"{rel}:{i + 1}")
                token_lines.append((f"{rel}:{i + 1}", line))
        violations.extend(_violations_in(text, label=rel))
    return sites, violations, token_lines


def test_the_predicate_flags_a_tag_without_an_issue_number():
    """POSITIVE CONTROL — the same predicate the tree scan runs must classify
    an untagged-by-issue token as a violation, and a well-formed one as
    clean. Without this leg an empty ``violations`` list is compatible with a
    predicate that matches nothing."""
    bad = "    ELEGANCE-DEBT[guard] — retires when B is bound on its own end.\n"
    good = (
        "    ELEGANCE-DEBT[guard] #457 — a runtime guard is a protection;\n"
        "    it retires when every leaf is bound on the end it acts on.\n"
    )
    if not _violations_in(bad, label="control"):
        pytest.fail("the predicate did not flag a token without an issue number")
    if _violations_in(good, label="control"):
        pytest.fail(f"the predicate flagged a well-formed tag: {_violations_in(good, label='control')}")
    missing_change = "    ELEGANCE-DEBT[guard] #999 — a protection for now.\n"
    if not _violations_in(missing_change, label="control"):
        pytest.fail("the predicate did not flag a token that names no retiring change")
    other_word = "    # ELEGANCE-DEBT[pairing-chart] a coordinate sum, not a pairing; retires when the functional is typed.\n"
    if not _violations_in(other_word, label="control"):
        pytest.fail("the predicate did not flag a token with a bracket word other than guard and no issue number")
    for odd in ("pairing2", "Pairing-Chart", "pairing_chart"):
        planted = f"    # ELEGANCE-DEBT[{odd}] a coordinate sum, not a pairing; retires when the functional is typed.\n"
        if not _violations_in(planted, label="control"):
            pytest.fail(f"the predicate did not flag a token whose bracket word {odd!r} holds a digit, an uppercase letter or an underscore, with no issue number")
        bplanted = "SCOPE-BOUNDARY[" + odd + "] "
        if not _boundary_violations_in(bplanted, label="control"):
            pytest.fail(f"the predicate did not flag a boundary whose bracket word {odd!r} holds a digit, an uppercase letter or an underscore")
    other_word_ok = "    # ELEGANCE-DEBT[pairing-chart] #751 a coordinate sum; retires when the functional is typed.\n"
    if _violations_in(other_word_ok, label="control"):
        pytest.fail("the predicate flagged a well-formed token with a bracket word other than guard")


def test_every_tagged_guard_carries_its_issue_and_its_retiring_change():
    """The ledger: ≥ 1 tagged guard in ``orpheus/`` (non-vacuity), and every
    one carries ``#<issue>`` on its line and names the change that retires it
    within three lines."""
    sites, violations, _ = _tagged_guards()
    if not sites:
        pytest.fail(
            "no ELEGANCE-DEBT[guard] token in orpheus/ — the ledger is empty, "
            "so this gate is vacuous; either a guard lost its tag or the last "
            "guard retired and this file should retire with it"
        )
    if violations:
        pytest.fail(
            "ELEGANCE-DEBT[guard] ledger violations:\n  " + "\n  ".join(violations)
        )


# ------------------------------------------------------------ the test harness and the gate helpers

#: The debts the TEST side holds (R77, R93): ``tests/_harness/`` and the helper modules of ``tests/gates/**`` (every ``*.py`` there that is not a collected ``test_*.py``) carry interim doors too: the builders' ``structured_of`` call
#: and the nine helpers that keep the old mesh class for a waiting importer (``door-builders`` #646). A ledger that reads ``orpheus/`` only counts none of them and checks no retirement. The predicate is the one of the tree scan.
_HARNESS_DEBTS = ("door-builders",)

#: The helpers of ``tests/gates/**`` that keep the OLD mesh class (R100), each for a waiting importer named in its own tag: the exact set. The three method helpers pass the class through from ``_wave2_s4_helpers.chart_mesh``; the other four build it (``sn/_test_helpers`` flipped with its callers in R107; the CP standoff file keeps its own two old meshes until step 3').
_STAY_OLD: frozenset[str] = frozenset()

#: The script that rebuilds an old tree's output by construction (it states "never re-capture" or "run on the commit before"): it is not a helper anyone imports and it keeps the old class on purpose.
_PRE_FLIP_CAPTURE_SCRIPTS = frozenset({"tests/gates/sn/_fixtures/wave_t_t3/_capture_pre_t3_snapshots.py"})
_OLD_CLASSES = frozenset({"Mesher", "Mesh1D", "Mesh2D"})


def _helper_files(tests_root: pathlib.Path) -> list[pathlib.Path]:
    """The non-test modules under ``tests_root`` (``tests/``): ``_harness/*.py`` and every ``*.py`` of ``gates/**`` whose name does not start with ``test_`` (a collected test module quotes the token in its prose and controls)."""
    harness = sorted((tests_root / "_harness").glob("*.py"))
    gates = sorted(p for p in (tests_root / "gates").rglob("*.py") if not p.name.startswith("test_") and p.name != "_refusal_gates.py" and "__pycache__" not in p.parts)   # ``_refusal_gates.py`` QUOTES the production token to read it: not a debt of its own
    return [*harness, *gates]


def _harness_tags(tests_root: pathlib.Path | None = None) -> tuple[list[str], list[str], list[tuple[str, str]]]:
    """``(token sites, violations, token lines)`` over the helper modules of ``tests_root`` (default: the repository's ``tests/``)."""
    tests_root = _repo_root() / "tests" if tests_root is None else tests_root
    sites: list[str] = []
    violations: list[str] = []
    token_lines: list[tuple[str, str]] = []
    for path in _helper_files(tests_root):
        text = path.read_text(encoding="utf-8")
        rel = path.relative_to(tests_root.parent).as_posix()
        for i, line in enumerate(text.splitlines()):
            if _TOKEN.search(line):
                sites.append(f"{rel}:{i + 1}")
                token_lines.append((f"{rel}:{i + 1}", line))
        violations.extend(_violations_in(text, label=rel))
    return sites, violations, token_lines


def test_the_harness_ledger_counts_the_builders_door_and_the_stay_old_helpers():
    """The builders' interim door and the stay-old helpers are in the ledger, carry their issue and their retiring change, and nothing else of the test side holds a debt."""
    sites, violations, token_lines = _harness_tags()
    words = {m.group(0) for _, line in token_lines for m in [_TOKEN.search(line)] if m}
    if not any(site.startswith("tests/_harness/meshes.py:") for site in sites):
        pytest.fail(f"the builders' ELEGANCE-DEBT[door-builders] is not in the harness ledger: {sorted(words)}, {sites}")
    helpers = {site.split(":")[0] for site in sites if site.startswith("tests/gates/")}
    if helpers != _STAY_OLD:
        pytest.fail(f"the stay-old helpers are the {len(_STAY_OLD)} named in _STAY_OLD (a helper that flips takes its tag out of this set in the same diff); tagged but not named: {sorted(helpers - _STAY_OLD)}; named but not tagged: {sorted(_STAY_OLD - helpers)}")
    unknown = sorted(w for w in words if not any(d in w for d in _HARNESS_DEBTS))
    if unknown:
        pytest.fail(f"a harness debt this row does not know (add it to _HARNESS_DEBTS with its retirement): {unknown}")
    if violations:
        pytest.fail("harness ELEGANCE-DEBT ledger violations:\n  " + "\n  ".join(violations))


def test_the_harness_ledger_flags_a_planted_tag_without_its_retirement(tmp_path):
    """POSITIVE CONTROL for the harness walk: a copy of ``tests/_harness`` and of one helper of ``tests/gates``, with one tag stripped of its issue number, and one of its retiring sentence, is read red; a ``test_*.py`` module quoting the token is NOT read."""
    copy = tmp_path / "tests"
    (copy / "_harness").mkdir(parents=True)
    (copy / "gates" / "transport").mkdir(parents=True)
    text = (_repo_root() / "tests" / "_harness" / "meshes.py").read_text(encoding="utf-8")
    helper = tmp_path / "tests" / "gates" / "transport" / "_planted_helper.py"
    quoting = tmp_path / "tests" / "gates" / "transport" / "test_quoting.py"
    quoting.write_text("# ELEGANCE-DEBT[door-builders] quoted in a test module: not a ledger entry\n", encoding="utf-8")
    (copy / "_harness" / "meshes.py").write_text(text, encoding="utf-8")
    good = "# ELEGANCE-DEBT[door-builders] #646: keeps the old class for a waiting importer; retires when the method meshes read the structured mesh.\n"
    helper.write_text(good, encoding="utf-8")
    sites, clean, _ = _harness_tags(copy)
    if clean or not any("_planted_helper.py" in s for s in sites) or any("test_quoting.py" in s for s in sites):
        raise RuntimeError(f"UNINSTALLABLE: the unmutated copy is red or misread: {clean}, {sites}")
    helper.write_text(good.replace(" #646", ""), encoding="utf-8")
    _, helper_no_issue, _ = _harness_tags(copy)
    helper.write_text(good.replace("retires when", "stays while"), encoding="utf-8")
    _, helper_no_change, _ = _harness_tags(copy)
    helper.write_text(good, encoding="utf-8")
    (copy / "_harness" / "meshes.py").write_text(text.replace("ELEGANCE-DEBT[door-builders] #646", "ELEGANCE-DEBT[door-builders]"), encoding="utf-8")
    _, no_issue, _ = _harness_tags(copy)
    (copy / "_harness" / "meshes.py").write_text(text.replace("retires at step 3", "stays").replace("retires", "stays").replace("when ", "while "), encoding="utf-8")
    _, no_change, _ = _harness_tags(copy)
    if not (no_issue and no_change and helper_no_issue and helper_no_change):
        pytest.fail(f"the harness walk missed a planted violation: harness no issue {bool(no_issue)}, harness no change {bool(no_change)}, helper no issue {bool(helper_no_issue)}, helper no change {bool(helper_no_change)}")


def _old_factories(orpheus_root: pathlib.Path | None = None) -> frozenset[str]:
    """The names of the old mesh classes and of every module-level callable of ``orpheus/`` that returns one (R102, computed, not listed): ``Mesher``, ``Mesh1D``, ``Mesh2D``, and each function whose return annotation names ``Mesh1D`` or ``Mesh2D`` or that
    returns a call of one of them (``pwr_pin_2d``, ``default_pin_cell_mesh``, ``legacy_mesh_from_axes``, today)."""
    import ast

    root = _repo_root() / "orpheus" if orpheus_root is None else orpheus_root
    names = set(_OLD_CLASSES)
    for path in sorted(root.rglob("*.py")):
        for node in ast.parse(path.read_text(encoding="utf-8")).body:
            if not isinstance(node, ast.FunctionDef):
                continue
            annotated = node.returns is not None and any(c in ast.unparse(node.returns) for c in ("Mesh1D", "Mesh2D"))
            returned = any(isinstance(r, ast.Return) and isinstance(r.value, ast.Call) and isinstance(r.value.func, ast.Name) and r.value.func.id in {"Mesh1D", "Mesh2D"} for r in ast.walk(node))
            if annotated or returned:
                names.add(node.name)
    return frozenset(names)


def _called_old_objects(text: str, old: frozenset[str]) -> list[str]:
    """The old-class callables ``text`` calls, by the object called: an import with ``as``, an ``import m as a`` and a plain assignment ``X = Y`` are followed to the name they stand for (the static leg reads the called object, not its spelling)."""
    import ast

    tree = ast.parse(text)
    alias: dict[str, str] = {}
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom):
            alias.update({(a.asname or a.name): a.name for a in node.names})
        elif isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            value = node.value
            if isinstance(value, ast.Name):
                alias[node.targets[0].id] = value.id
            elif isinstance(value, ast.Attribute):
                alias[node.targets[0].id] = value.attr

    def resolve(name: str) -> str:
        seen: set[str] = set()
        while name in alias and name not in seen and alias[name] != name:
            seen.add(name)
            name = alias[name]
        return name

    called = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, (ast.Name, ast.Attribute)):
            name = resolve(node.func.id if isinstance(node.func, ast.Name) else node.func.attr)
            if name in old:
                called.add(name)
    return sorted(called)


def _old_class_builders(tests_root: pathlib.Path, old: frozenset[str] | None = None) -> dict[str, list[str]]:
    """The helper modules of ``tests_root`` that call an old-class callable (see :func:`_called_old_objects`) and carry no ``door-builders`` tag, with what they call; the two capture scripts are named apart."""
    old = _old_factories() if old is None else old
    found: dict[str, list[str]] = {}
    for path in _helper_files(tests_root):
        rel = path.relative_to(tests_root.parent).as_posix()
        text = path.read_text(encoding="utf-8")
        if "ELEGANCE-DEBT[door-builders]" in text or rel in _PRE_FLIP_CAPTURE_SCRIPTS:
            continue
        called = _called_old_objects(text, old)
        if called:
            found[rel] = called
    return found


def test_a_helper_that_builds_the_old_mesh_class_carries_the_debt(tmp_path):
    """R98, R102: a helper that flipped returns a ``StructuredMesh`` and one that did not says so. No untagged helper of ``tests/_harness`` or ``tests/gates/**`` calls ``Mesher``, ``Mesh1D``, ``Mesh2D`` or a callable of ``orpheus/`` that returns one, under any
    local name. PLANTED CONTROLS: a helper reverted to ``Mesher(..).partition(..).mesh``; the same through ``import Mesher as M`` and through ``M = Mesher``; one call of each factory; a tagged helper (clean); a capture script not named apart."""
    old = _old_factories()
    factories = sorted(old - _OLD_CLASSES)
    if len(factories) < 3:
        pytest.fail(f"the computed old-class factories of orpheus/ are {factories}: expected pwr_pin_2d, default_pin_cell_mesh and legacy_mesh_from_axes at least")
    found = _old_class_builders(_repo_root() / "tests", old)
    if found:
        pytest.fail(f"helpers that build the old mesh class and carry no ELEGANCE-DEBT[door-builders]: {found}")
    copy = tmp_path / "tests"
    (copy / "_harness").mkdir(parents=True)
    (copy / "gates" / "transport").mkdir(parents=True)
    helper = copy / "gates" / "transport" / "_planted_helper.py"
    planted = {
        "plain": ("def carried_mesh(geometry, rule):\n    return Mesher(geometry).partition(rule).mesh\n", ["Mesher"]),
        "import as": ("from orpheus.mesh.mesher import Mesher as M\n\ndef carried_mesh(geometry, rule):\n    return M(geometry).partition(rule).mesh\n", ["Mesher"]),
        "assigned": ("from orpheus.mesh import mesher\nM = mesher.Mesher\n\ndef carried_mesh(geometry, rule):\n    return M(geometry).partition(rule).mesh\n", ["Mesher"]),
        **{f"factory {name}": (f"from orpheus.mesh.factories import {name} as made\n\ndef carried_mesh():\n    return made()\n", [name]) for name in factories},
    }
    for label, (source, want) in planted.items():
        helper.write_text(source, encoding="utf-8")
        got = _old_class_builders(copy, old)
        if got != {"tests/gates/transport/_planted_helper.py": want}:
            pytest.fail(f"the reader missed a planted helper ({label}): {got}")
    helper.write_text("# ELEGANCE-DEBT[door-builders] #646: waits; retires when x.\n" + planted["plain"][0], encoding="utf-8")
    if _old_class_builders(copy, old):
        pytest.fail("the reader flagged a tagged helper")
    helper.write_text("def carried_mesh(geometry):\n    return geometry\n", encoding="utf-8")
    if _old_class_builders(copy, old):
        pytest.fail("the reader flagged a helper that calls no old-class callable")
    helper.unlink()
    script = copy / "gates" / "transport" / "capture_other.py"
    script.write_text("m = Mesh2D(1)\n", encoding="utf-8")
    if _old_class_builders(copy, old) != {"tests/gates/transport/capture_other.py": ["Mesh2D"]}:
        pytest.fail(f"the reader missed a capture script that is not named apart: {_old_class_builders(copy, old)}")


def _flipped_helper_files(tests_root: pathlib.Path) -> list[pathlib.Path]:
    """The flipped helper modules: the helpers of ``tests/_harness`` and ``tests/gates/**`` that carry no ``door-builders`` tag, are not a capture script, and read the builders (``tests._harness.meshes``): computed."""
    import re

    reads = re.compile(r"from tests\._harness import[^\n]*\bmeshes\b|tests\._harness\.meshes|from tests\._harness\.meshes import|^\s+from tests\._harness import \(\s*$")
    return [
        p for p in _helper_files(tests_root)
        if p.name != "meshes.py" and p.parent.name != "_harness" and "ELEGANCE-DEBT[door-builders]" not in p.read_text(encoding="utf-8") and reads.search(p.read_text(encoding="utf-8"))
        and p.relative_to(tests_root.parent).as_posix() not in _PRE_FLIP_CAPTURE_SCRIPTS
    ]


#: The annotation tokens of a zero-argument helper whose result is a mesh, a carrier or a problem: it is called.
_BUILT = ("MaterialMesh", "StructuredMesh", "SNProblem", "SNSolver", "DiffusionMesh", "Callable[[], ", "dict[str, object]")
#: A helper that writes a snapshot or runs a capture is never called.
_NOT_CALLED = ("main", "regenerate", "capture", "generate", "_git_short")
#: The flipped helper modules no call reaches, each with its reason: they are read by the static leg only.
_STATIC_ONLY = {
    "tests/gates/mc/_tables/capture_u5.py": "a record capture script: its one mesh is built inside main, which rewrites the table",
    "tests/gates/sn/_fixtures/wave_t_t4/_capture_pre_t4_snapshots.py": "a snapshot capture script: its builders are called only by its main, which writes the .npz",
    "tests/gates/sn/regression/_generate_snapshots.py": "a snapshot generator: every builder runs a solve and returns its result for the file it writes",
}


def _constructions_by(calls: "list[tuple[str, object]]", files: "set[str]") -> list[str]:
    """Call each ``(label, callable)`` with the constructors of ``Mesh1D`` and ``Mesh2D`` recording their caller: the first frame outside ``orpheus/mesh/`` (the Mesher, the factories and the adapter pass the call through; a production consumer such as ``SNProblem.from_axes`` that builds its own legacy adapter is its own caller). A construction whose caller is a file of ``files`` is returned (the runtime leg: whatever the spelling, the old class
    was built by that helper)."""
    import sys

    from orpheus.mesh.structured import Mesh1D, Mesh2D

    root = str(_repo_root() / "orpheus" / "mesh")
    seen: list[str] = []
    originals = {cls: cls.__init__ for cls in (Mesh1D, Mesh2D)}

    def traced(cls):
        def init(self, *args, **kwargs):
            frame = sys._getframe(1)
            while frame is not None and frame.f_code.co_filename.startswith(root):
                frame = frame.f_back
            if frame is not None and pathlib.Path(frame.f_code.co_filename).resolve().as_posix() in files:
                seen.append(f"{cls.__name__} built in {pathlib.Path(frame.f_code.co_filename).name}:{frame.f_lineno}")
            originals[cls](self, *args, **kwargs)
        return init

    for cls in originals:
        cls.__init__ = traced(cls)  # type: ignore[method-assign]
    try:
        for _, call in calls:
            built = call()  # type: ignore[operator]
            if isinstance(built, dict):
                for member in built.values():
                    if callable(member):
                        member()
    finally:
        for cls, init in originals.items():
            cls.__init__ = init  # type: ignore[method-assign]
    return sorted(set(seen))


def _flipped_calls(files: list[pathlib.Path]) -> "tuple[list[tuple[str, object]], dict[str, int]]":
    """Every zero-argument function of the flipped modules whose annotation names a built thing (``_BUILT``) and whose name is not a capture, plus the calls of :func:`_argument_calls`; with the count of calls per module."""
    import ast
    import importlib

    calls: list[tuple[str, object]] = []
    per_module: dict[str, int] = {}
    argument_calls = _argument_calls()
    for path in files:
        rel = path.relative_to(_repo_root()).as_posix()
        module = importlib.import_module(rel[:-3].replace("/", "."))
        per_module[rel] = 0
        for node in ast.parse(path.read_text(encoding="utf-8")).body:
            if not isinstance(node, ast.FunctionDef) or node.name.startswith(_NOT_CALLED) or node.returns is None:
                continue
            a = node.args
            if len(a.args) - len(a.defaults) or any(d is None for d in a.kw_defaults) or not any(tok in ast.unparse(node.returns) for tok in _BUILT):
                continue
            calls.append((f"{rel}::{node.name}", getattr(module, node.name)))
            per_module[rel] += 1
        for name, args, *kwargs in argument_calls.get(rel, ()):
            calls.append((f"{rel}::{name}", lambda f=getattr(module, name), args=args, kw=(kwargs or [{}])[0]: f(*args, **kw)))
            per_module[rel] += 1
    return calls, per_module


def _argument_calls() -> "dict[str, list[tuple]]":
    """The helpers that take arguments, with the arguments of one call each (a mesh builder with a required argument is not reached by a call of no arguments)."""
    import numpy as np

    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.face import Face
    from tests.gates.transport._carry_cases import BODIES
    from tests.gates.transport._materials import placeholder_materials

    cells_by_mat = {0: (np.array([0, 1]), np.array([0, 0]))}
    return {
        "tests/gates/transport/_boundary_conditions_helpers.py": [("slab_mesh", ({Face(0, -1): 0, Face(0, +1): 0},)), ("mesh2d", ({Face(0, -1): 0, Face(0, +1): 0, Face(1, -1): 1, Face(1, +1): 2},))],
        "tests/gates/transport/_dropped_laws_helpers.py": [("_hollow", (CoordSystem.CYLINDRICAL,))],
        "tests/gates/transport/_singular_loss_fixtures.py": [("slab", ())],
        "tests/gates/transport/_wave2_s4_helpers.py": [("chart_mesh", ("slab",), {"left": 0, "right": 0})],
        "tests/gates/transport/_hollow_inner_helpers.py": [("_hollow_mesh", (CoordSystem.CYLINDRICAL,)), ("_hollow_mesh", (CoordSystem.SPHERICAL,))],
        "tests/gates/transport/_phase_space_cases.py": [("two_region_mesh", (CoordSystem.CARTESIAN, np.linspace(0.0, 1.0, 6), (0, 0)))],
        "tests/gates/sn/verification/analytical/_aba_reference.py": [("aba_uniform_width_mesh", (CoordSystem.SPHERICAL, 4))],
        "tests/gates/sn/verification/analytical/_case_slab_reference.py": [("case_slab_mesh", (2,))],
        "tests/gates/cross_method/_true_ends_acceptance_cases.py": [("_diffusion_mesh", ("CARTESIAN",))],
        "tests/gates/cross_method/w1/_fixtures.py": [("sn_problem", (kind, 2)) for kind in ("slab", "box", "sphere", "cylinder")] + [("diffusion_problem", (2,))],
        "tests/gates/sn/operators/_full_space_states.py": [("mesh_slab", ("vacuum",))],
        "tests/gates/sn/architecture/_sn_consumers_helpers.py": [("mesh_of", (next(iter(BODIES)),), {"left": 0, "right": 0, "outer": 0})],
        "tests/gates/sn/_singular_loss_box.py": [("box_mesh", ((3, 2), ((0, 0), (0, 0))))],
        "tests/gates/transport/_carrier_helpers.py": [("unit_cell_carrier", (placeholder_materials(),))],
        "tests/gates/transport/_materials.py": [("material_xs_from_raw", (), {"sig_s": {0: [np.eye(1)]}, "cells_by_mat": cells_by_mat, "ng": 1, "nx": 2})],
    }


def test_the_flipped_helpers_build_no_old_class_when_called(monkeypatch):
    """R98, R102, the runtime leg: every flipped helper module (computed, see :func:`_flipped_helper_files`) is called (the zero-argument builders by annotation, the others by ``_argument_calls``) with ``Mesh1D`` and ``Mesh2D`` recording their caller; no construction has a flipped
    helper as its caller, whatever the helper's spelling. A module no call reaches is named in ``_STATIC_ONLY`` with its reason and is read by the static leg only. PLANTED CONTROL: a module written to disk that builds the old class through an alias in a zero-argument function is read red by the same reader."""
    import importlib.util
    import sys

    files = _flipped_helper_files(_repo_root() / "tests")
    calls, per_module = _flipped_calls(files)
    unreached = sorted(m for m, n in per_module.items() if n == 0)
    if unreached != sorted(_STATIC_ONLY):
        pytest.fail(f"the flipped helper modules no call reaches are the {len(_STATIC_ONLY)} named in _STATIC_ONLY (a module that gains a call leaves it); unreached: {unreached}")
    if len(files) < 18 or len(calls) < 25:
        pytest.fail(f"the population is {len(files)} flipped helper modules and {len(calls)} calls")
    built = _constructions_by(calls, {p.resolve().as_posix() for p in files})
    if built:
        pytest.fail(f"flipped helpers that build the old class when called: {built}")
    # the planted control: a helper module in a scratch directory
    import tempfile

    with tempfile.TemporaryDirectory() as scratch:
        planted = pathlib.Path(scratch) / "planted_helper.py"
        planted.write_text(
            "from orpheus.geometry.domain import Domain\nfrom orpheus.mesh.mesher import Mesher as M\nfrom orpheus.mesh.partition import CellsByCount\n\n"
            "def slab_mesh():\n    return M(Domain.slab((0.0, 1.0), (0,), left=0, right=0)).partition(CellsByCount.uniform_width(2)).mesh\n", encoding="utf-8")
        spec = importlib.util.spec_from_file_location("planted_helper", planted)
        module = importlib.util.module_from_spec(spec)  # type: ignore[arg-type]
        sys.modules["planted_helper"] = module
        try:
            spec.loader.exec_module(module)  # type: ignore[union-attr]
            hit = _constructions_by([("planted", module.slab_mesh)], {planted.resolve().as_posix()})
            miss = _constructions_by([("planted", module.slab_mesh)], {"/nowhere.py"})
        finally:
            del sys.modules["planted_helper"]
    if len(hit) != 1 or miss:
        pytest.fail(f"the runtime reader missed a planted helper (hit {hit}) or flagged a helper that is not of the population (miss {miss})")


# ------------------------------------------------------------ scope boundaries

#: A guard at the declared edge of machinery a user ruling chose not to build
#: (``coding-standards``, "A guard is debt, or it is a declared scope boundary",
#: ``[R]`` user 2026-09-22). It carries three fields within three lines: the
#: machinery that would derive the refused property, the ruling that defers
#: it, and what would overturn that ruling.
#: EVERY ``SCOPE-BOUNDARY[<word>]`` token, whatever the bracket word (``guard``, ``face-adapter``, ``cell-moment``).
_BOUNDARY = re.compile(r"SCOPE-BOUNDARY\[[^\]\n]+\]")
_BOUNDARY_FIELDS = ("machinery:", "ruling:", "revisit:")


def _boundary_violations_in(text: str, *, label: str) -> list[str]:
    """Every boundary token in ``text`` missing a field within ±3 lines — the
    ONE predicate both the tree scan and the positive control run."""
    lines = text.splitlines()
    out: list[str] = []
    for i, line in enumerate(lines):
        if not _BOUNDARY.search(line):
            continue
        window = " ".join(lines[max(0, i - 3): i + 4]).lower()
        missing = [f for f in _BOUNDARY_FIELDS if f not in window]
        if missing:
            out.append(f"{label}:{i + 1}: boundary token without {', '.join(missing)}")
    return out


def _boundary_guards() -> tuple[list[str], list[str]]:
    root = _repo_root() / "orpheus"
    sites: list[str] = []
    violations: list[str] = []
    for path in sorted(root.rglob("*.py")):
        text = path.read_text(encoding="utf-8")
        rel = path.relative_to(_repo_root()).as_posix()
        sites += [f"{rel}:{i + 1}" for i, line in enumerate(text.splitlines()) if _BOUNDARY.search(line)]
        violations.extend(_boundary_violations_in(text, label=rel))
    return sites, violations


def test_the_boundary_predicate_flags_a_tag_missing_a_field():
    """POSITIVE CONTROL — a boundary token with all three fields is clean, and
    one missing any field is a violation, by the predicate the scan runs."""
    good = (
        "    SCOPE-BOUNDARY[guard] — machinery: the Gröbner-basis engine.\n"
        "    ruling: D0.1, the user, 2026-08-31. revisit: a request outside.\n"
    )
    if _boundary_violations_in(good, label="control"):
        pytest.fail(f"the predicate flagged a well-formed boundary: {_boundary_violations_in(good, label='control')}")
    for field in _BOUNDARY_FIELDS:
        bad = good.replace(field, "")
        if not _boundary_violations_in(bad, label="control"):
            pytest.fail(f"the predicate did not flag a boundary missing {field!r}")
    other = good.replace("SCOPE-BOUNDARY[guard]", "SCOPE-BOUNDARY[face-adapter]")
    if _boundary_violations_in(other, label="control") or not _boundary_violations_in(other.replace("revisit:", ""), label="control"):
        pytest.fail("the predicate does not read a boundary token whose bracket word is not guard")


def test_every_scope_boundary_names_its_machinery_ruling_and_revisit_condition():
    """The boundary ledger: ≥ 1 declared boundary in ``orpheus/`` (the orbit-space
    admission's door, non-vacuity), and every one names the machinery that
    would derive the refused property, the ruling, and what would overturn it."""
    sites, violations = _boundary_guards()
    if not any("geometry/manifold.py" in s for s in sites):
        pytest.fail("the orbit-space admission's door carries no SCOPE-BOUNDARY[guard] token; the ledger's known member is missing")
    if violations:
        pytest.fail("SCOPE-BOUNDARY[guard] ledger violations:\n  " + "\n  ".join(violations))


# ------------------------------------------------------------------ the wave leg

#: The issues of the W0 units that tag a refusal (``ontology_w0_spec.md`` 5.3, decision 9): each token line
#: naming one carries ``#<issue> (W<digit>[ab]?)``, the wave that retires the refusal, written ONCE, in the tag.
#: The wave that retires a refusal deletes the refusal and its tag in one diff and removes its issue from this set.
_WAVE_TAGGED_ISSUES = frozenset({709, 711, 725})


def _wave_violations(token_lines: list[tuple[str, str]]) -> list[str]:
    """Every token line naming an issue of the set without ``#<issue> (W<digit>[ab]?)`` right after the number, and every
    issue of the set with no token line at all. The wave token sits INSIDE parentheses after the number: a bare
    ``\\bW3\\b`` would be met by the tag's own sentence ``Retires when W3`` and a wrong wave would pass."""
    out: list[str] = []
    for issue in sorted(_WAVE_TAGGED_ISSUES):
        mine = [(site, line) for site, line in token_lines if re.search(rf"#{issue}(?!\d)", line)]
        if not mine:
            out.append(f"#{issue}: no ELEGANCE-DEBT[guard] token line names it")
        for site, line in mine:
            if not re.search(rf"#{issue}(?!\d)\s*\(W\d[ab]?\)", line):
                out.append(f"{site}: the tag of #{issue} carries no wave in the form '#{issue} (W<digit>)'")
    return out


def test_the_wave_predicate_reads_the_parenthesised_wave_and_nothing_else():
    """POSITIVE CONTROL, inside the body: the wave in the sentence only is a violation; a well-formed tag is clean;
    ``#7090`` is not ``#709``; an issue with no token line is a violation."""
    tags = lambda *lines: [(f"p:{i}", ln) for i, ln in enumerate(lines)]  # noqa: E731
    well = [
        "# ELEGANCE-DEBT[guard] #709 (W3): x. Retires when y.",
        "# ELEGANCE-DEBT[guard] #710 (W1): x. Retires when y.",
        "# ELEGANCE-DEBT[guard] #711 (W8a): x. Retires when y.",
        "# ELEGANCE-DEBT[guard] #725 (W5): x. Retires when y.",
    ]
    if _wave_violations(tags(*well)):
        pytest.fail(f"the predicate flagged well-formed tags: {_wave_violations(tags(*well))}")
    sentence_only = [well[0].replace("#709 (W3)", "#709"), *well[1:]]
    if len(_wave_violations(tags(*sentence_only))) != 1:
        pytest.fail("the predicate did not flag a wave written in the sentence only")
    wrong_form = [well[0].replace("(W3)", "(3)"), *well[1:]]
    if len(_wave_violations(tags(*wrong_form))) != 1:
        pytest.fail("the predicate did not flag a wave that is not W<digit>")
    prefix_only = ["# ELEGANCE-DEBT[guard] #7090 (W3): x. Retires when y.", *well[1:]]
    if not any(v.startswith("#709:") for v in _wave_violations(tags(*prefix_only))):
        pytest.fail("the predicate read #7090 as #709")
    if len(_wave_violations(tags(*well[1:]))) != 1:
        pytest.fail("the predicate did not flag an issue with no token line")


def _imported_orpheus() -> pathlib.Path:
    """The ``orpheus/`` directory pytest imported (the repository's, except in a run on a patched copy)."""
    return rg.import_root() / "orpheus"


def test_every_refusal_tag_of_w0_carries_the_wave_that_retires_it():
    """First red: 0 of the 3 tag lines exist today. The leg makes the tag carry its wave and nothing more; it does not
    force the retirement (the wave's own done-when does)."""
    _, _, token_lines = _tagged_guards(_imported_orpheus())
    violations = _wave_violations(token_lines)
    if violations:
        pytest.fail("wave leg violations:\n  " + "\n  ".join(violations))


def test_mutation_deleting_a_wave_from_the_tag_is_one_violation_naming_its_issue(tmp_path):
    """Mutation of the wave leg: copy every ``orpheus/**/*.py`` (no ``__pycache__``) to ``<tmp>/orpheus``, require the
    unmutated copy green (a reading red before the mutation proves nothing), delete ``(W3)`` from the #709 tag line
    of ``transport/fields/_bases.py`` in the copy, and require exactly one violation, naming 709."""
    rg.copy_orpheus_py(rg.import_root(), tmp_path)
    copy = tmp_path / "orpheus"
    _, _, lines = _tagged_guards(copy)
    before = _wave_violations(lines)
    if before:
        raise RuntimeError(f"UNINSTALLABLE: the unmutated copy is already red, so the mutation proves nothing: {before}")
    bases = copy / "transport" / "fields" / "_bases.py"
    text = bases.read_text(encoding="utf-8")
    tag = [ln for ln in text.splitlines() if "ELEGANCE-DEBT[guard] #709" in ln]
    if len(tag) != 1 or tag[0].count("(W3)") != 1:
        raise RuntimeError(f"UNINSTALLABLE: the #709 tag line is not unique with one '(W3)': {tag}")
    bases.write_text(text.replace(tag[0], tag[0].replace("(W3)", "")), encoding="utf-8")
    _, _, mutated = _tagged_guards(copy)
    after = _wave_violations(mutated)
    if len(after) != 1 or "#709" not in after[0]:
        pytest.fail(f"expected exactly one violation naming 709, got {after}")
