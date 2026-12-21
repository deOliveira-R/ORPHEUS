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

#: The helpers of ``tests/gates/**`` that keep the OLD mesh class (R100), each for a waiting importer named in its own tag: the exact set. The three method helpers pass the class through from ``_wave2_s4_helpers.chart_mesh``; the other five build it.
_STAY_OLD = frozenset({
    "tests/gates/cp/_cp_s4_helpers.py", "tests/gates/mc/_mc_s4_helpers.py", "tests/gates/moc/_moc_s4_helpers.py", "tests/gates/sn/_test_helpers.py",
    "tests/gates/transport/_boundary_conditions_helpers.py", "tests/gates/transport/_dropped_laws_helpers.py", "tests/gates/transport/_singular_loss_fixtures.py", "tests/gates/transport/_wave2_s4_helpers.py",
})

#: Two scripts that rebuild an old tree's output by construction (each states "never re-capture" or "run on the commit before"): they are not helpers anyone imports and they keep the old class on purpose.
_PRE_FLIP_CAPTURE_SCRIPTS = frozenset({"tests/gates/mc/_tables/capture_u5.py", "tests/gates/sn/_fixtures/wave_t_t3/_capture_pre_t3_snapshots.py"})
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


def _old_class_builders(tests_root: pathlib.Path) -> dict[str, list[str]]:
    """The helper modules of ``tests_root`` that call ``Mesher``, ``Mesh1D`` or ``Mesh2D`` (an AST read of the calls, not of the prose) and carry no ``door-builders`` tag, with the classes they call; the two capture scripts are named apart."""
    import ast

    found: dict[str, list[str]] = {}
    for path in _helper_files(tests_root):
        rel = path.relative_to(tests_root.parent).as_posix()
        text = path.read_text(encoding="utf-8")
        if "ELEGANCE-DEBT[door-builders]" in text or rel in _PRE_FLIP_CAPTURE_SCRIPTS:
            continue
        called = sorted({n.func.id if isinstance(n.func, ast.Name) else n.func.attr for n in ast.walk(ast.parse(text)) if isinstance(n, ast.Call) and isinstance(n.func, (ast.Name, ast.Attribute)) and (n.func.id if isinstance(n.func, ast.Name) else n.func.attr) in _OLD_CLASSES})
        if called:
            found[rel] = called
    return found


def test_a_helper_that_builds_the_old_mesh_class_carries_the_debt(tmp_path):
    """R98: a helper that flipped returns a ``StructuredMesh`` and one that did not says so. No untagged helper of ``tests/_harness`` or ``tests/gates/**`` calls ``Mesher``, ``Mesh1D`` or ``Mesh2D``. PLANTED CONTROL: a copy of the helper population
    in which one helper is reverted to ``Mesher(..).partition(..).mesh`` is read red; the same helper with the tag is clean; a capture script that is not named apart is read red."""
    found = _old_class_builders(_repo_root() / "tests")
    if found:
        pytest.fail(f"helpers that build the old mesh class and carry no ELEGANCE-DEBT[door-builders]: {found}")
    copy = tmp_path / "tests"
    (copy / "_harness").mkdir(parents=True)
    (copy / "gates" / "transport").mkdir(parents=True)
    helper = copy / "gates" / "transport" / "_planted_helper.py"
    helper.write_text("def carried_mesh(geometry, rule):\n    return Mesher(geometry).partition(rule).mesh\n", encoding="utf-8")
    if _old_class_builders(copy) != {"tests/gates/transport/_planted_helper.py": ["Mesher"]}:
        pytest.fail(f"the reader missed a helper reverted to the old class: {_old_class_builders(copy)}")
    helper.write_text("# ELEGANCE-DEBT[door-builders] #646: waits; retires when x.\n" + helper.read_text(encoding="utf-8"), encoding="utf-8")
    if _old_class_builders(copy):
        pytest.fail("the reader flagged a tagged helper")
    script = copy / "gates" / "transport" / "capture_other.py"
    script.write_text("m = Mesh2D(1)\n", encoding="utf-8")
    if _old_class_builders(copy) != {"tests/gates/transport/capture_other.py": ["Mesh2D"]}:
        pytest.fail(f"the reader missed a capture script that is not named apart: {_old_class_builders(copy)}")


def _not_structured(builders: dict[str, "object"]) -> list[str]:
    """The names of ``builders`` (zero-argument callables returning a mesh, or a carrier whose ``.mesh`` is one) whose mesh is not a :class:`~orpheus.mesh.structured.StructuredMesh`."""
    from orpheus.mesh.structured import StructuredMesh

    bad = []
    for name, build in builders.items():
        built = build()  # type: ignore[operator]
        mesh = built if not hasattr(built, "mesh") else built.mesh
        if not isinstance(mesh, StructuredMesh):
            bad.append(f"{name}: {type(mesh).__name__}")
    return bad


def test_the_flipped_helpers_return_the_structured_mesh():
    """R98, the dynamic leg: one call of each flipped helper that takes no argument (the geometry table of the phase-space cases, its two-region 2-D mesh, the functional helpers' rectangle, the hollow bodies) returns a ``StructuredMesh``. PLANTED CONTROL: the same reader
    reads a builder reverted to the old class (``Mesher(..).partition(..).mesh``) red, and a ``MaterialMesh`` of one green."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.domain import Domain
    from orpheus.mesh.mesher import Mesher
    from orpheus.mesh.partition import CellsByCount
    from tests.gates.transport import _functional_helpers as functional
    from tests.gates.transport import _hollow_inner_helpers as hollow
    from tests.gates.transport import _phase_space_cases as phase

    flipped: dict[str, object] = {f"_phase_space_cases.{name}": build for name, build in phase.GEOMETRIES.items()}
    flipped["_phase_space_cases.cart2d_two_region_mesh"] = phase.cart2d_two_region_mesh
    flipped["_functional_helpers.cartesian_2d_mesh"] = functional.cartesian_2d_mesh
    for coord in (CoordSystem.CYLINDRICAL, CoordSystem.SPHERICAL):
        flipped[f"_hollow_inner_helpers._hollow_mesh[{coord.name}]"] = lambda coord=coord: hollow._hollow_mesh(coord)
    if len(flipped) < 10:
        pytest.fail(f"the population is {len(flipped)} helpers: {sorted(flipped)}")
    bad = _not_structured(flipped)
    if bad:
        pytest.fail(f"flipped helpers that return the old class: {bad}")
    reverted = {"reverted": lambda: Mesher(Domain.slab((0.0, 1.0), (0,), left=0, right=0)).partition(CellsByCount.uniform_width(2)).mesh}
    if len(_not_structured(reverted)) != 1:
        pytest.fail("the reader missed a builder reverted to the old class")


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
