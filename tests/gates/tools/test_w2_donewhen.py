"""The done-when script of the operator-ends wave (tools/ontology/w2_donewhen.py): its gates (W2a, unit A0).

The script prints one line per row, <id> | <reading> | <status>, and exits 0, 1 or 2. These gates test the instrument and the
table it prints: the printed table equals the literal pinned here (SQ26), and the one exit code asserted is 2 (the instrument is
broken: a planted control is invisible). Exit 0 against 1 is never asserted: a unit that moves a row edits the literal below and
the script in the same commit, and which of 0 and 1 the script returns follows from the literal.

Hard and record: PINNED_ROWS is hard (the classes, the verdict counts, the sets named by the rows, the status of each row);
the instance counts are a record, held by the literal RECORD of tests/_harness/operator_ends.py and re-recorded by
python -I tools/ontology/w2_donewhen.py --record, so a unit that changes the fixtures re-records in its own commit.

Interpreter class U. Helpers raise. The population and the shortcut table are built once and passed to run.
"""
from __future__ import annotations

import ast
import dataclasses
import functools
import importlib
import os
import pathlib
import subprocess
import sys
import tempfile
import textwrap

import pytest

from tests._harness import operator_ends as H

pytestmark = pytest.mark.foundation

ROOT = pathlib.Path(__file__).resolve().parents[3]
SCRIPT = ROOT / "tools" / "ontology" / "w2_donewhen.py"

#: The printed table before A1: DW-A2, A3, A4, A5, A12 MISSED, DW-A1 MET (a record of the tip's reading), the owned rows OWNED.
PINNED_ROWS = (
    'DW-A1 | 69 of 69 concrete classes reached, not reached: none; all 69: wrong space 10, wrong variance 22, no ends 9, undecided 13, FITS 15; numerics/ 31: wrong space 6, wrong variance 6, no ends 8, undecided 3, FITS 8 | MET',
    'DW-A2 | 4 of 9 no-ends classes await no ends: RadialCharacteristicReconstruction, RankOneOperator, TensorProductOperator, TraceRestrictionOperator | MISSED',
    'DW-A3 | hand-assigning 8: CoupledOperator, CrossGramInverse, OperatorSum, PermutationOperator, SparseAssembledOperator, SystemRestrictionOperator, TraceRestrictionOperator, ZeroMorphism; subclasses of StoredEndsOperator in numerics/ 0 | MISSED',
    'DW-A4 | I + A: built, apply raised ValueError; Ab + I: built, applies; 0 + A: built, applies; I + B: built, applies | MISSED',
    'DW-A5 | ConstantMultiplier: 1 class definition, 2 isinstance readers (orpheus/, tests/, tools/) | MISSED',
    'DW-A6 | SA-6 and NM-3: the strict xfail rows that the one adjoint flips (owned by the prototype, not read here) | OWNED',
    'DW-A7 | across-pairing instances (codomain == domain.dual()) are of the classes RieszLowerOperator, RieszRaiseOperator; the adjoint builds on every one of them, no refusal exists | OWNED',
    'DW-A8 | test_dual_metric.py under the unified refusal predicate (owned by the prototype, not read here) | OWNED',
    'DW-A9 | shortcut table, codomain-side live block, singular space: inexact S1, S4, S21, S22, S23; S9, S10 (the stored pullback pair) recorded and excluded | OWNED',
    'DW-A10 | the #705 control: A.H of a leaking operator builds, A.H.H is A: True, the computed double adjoint differs from A by 1.00 (relative) | OWNED',
    'DW-A11 | the ported shortcut gate, test_shortcut_prediction.py (owned by the prototype, not read here) | OWNED',
    'DW-A12 | 0 classes under concept canonical_map (CanonicalMap does not exist) | MISSED',
)


def script():
    return importlib.import_module("tools.ontology.w2_donewhen")


@functools.cache
def _population():
    return H.build_population()


@functools.cache
def _shortcuts():
    return H.shortcut_table()


@functools.cache
def _subprocess_run() -> tuple[int, list[str]]:
    """The script as a user runs it: -I, from a directory outside the repository, the tree named by ORPHEUS_TREE."""
    with tempfile.TemporaryDirectory() as cwd:
        env = {**os.environ, "ORPHEUS_TREE": str(ROOT)}
        flags = [] if __debug__ else ["-O"]  # the script runs under the interpreter this session runs under
        done = subprocess.run([sys.executable, *flags, "-I", str(SCRIPT)], cwd=cwd, env=env, capture_output=True, text=True, timeout=900)
    return done.returncode, done.stdout.splitlines()


def test_the_printed_table_is_the_pinned_literal():
    """G0b (SQ26): one line per row with its reading and its status; the exit code is not asserted (only that no control failed)."""
    code, lines = _subprocess_run()
    assert code in (0, 1), (code, lines[-5:])
    assert not [l for l in lines if l.startswith("CONTROL FAILED")], lines
    assert [l for l in lines if l.startswith("DW-")] == list(PINNED_ROWS)


def test_the_script_reads_the_tree_it_was_given():
    _, lines = _subprocess_run()
    assert lines[0] == f"orpheus.__file__ = {ROOT / 'orpheus' / '__init__.py'}"


def test_the_record_lines_are_the_recorded_counts():
    """The population's instance counts equal the literal RECORD of the harness (re-recorded by --record)."""
    _, lines = _subprocess_run()
    assert [l for l in lines if l.startswith("REC-")] == H.render_record(H.RECORD)
    assert H.RECORD["instances"] == H.RECORD["structural"] + H.RECORD["derived"]
    assert not H.RECORD["capped"]


def test_the_record_composition_is_what_the_fixtures_and_the_realized_sum_seed_give():
    """RECORD (the composition at the tip): 69 of 69 concrete classes are reached; the per-class counts sum to the instances."""
    assert sum(H.RECORD["per_class"].values()) == H.RECORD["instances"]
    assert set(H.RECORD["per_class"]) == H.concrete_class_names()
    assert len(H.RECORD["per_class"]) == 69


def test_the_script_exits_2_when_a_planted_control_is_invisible(monkeypatch):
    """A verdict function that cannot read the planted controls makes DW-A1's control invisible: CONTROL FAILED DW-A1, exit 2."""
    monkeypatch.setattr(H, "verdict", lambda op, table: ("FITS", "mutated"))
    lines, code = script().run(ROOT, population=_population(), shortcuts=_shortcuts())
    assert code == 2
    assert "CONTROL FAILED DW-A1" in lines


def test_each_row_has_a_control_that_the_tree_does_not_supply():
    """Every row of the build list names a control; a row whose control reads false makes the exit 2 and names the row."""
    mod = script()
    rows = tuple(dataclasses.replace(r, control=lambda ctx: False) if r.id == "DW-A5" else r for r in mod.BUILD_ROWS)
    lines, code = mod.run(ROOT, rows=rows, population=_population(), shortcuts=_shortcuts())
    assert code == 2 and "CONTROL FAILED DW-A5" in lines and not [l for l in lines if l.startswith("CONTROL FAILED") and l != "CONTROL FAILED DW-A5"]
    assert [r.id for r in mod.BUILD_ROWS] == ["DW-A1", "DW-A2", "DW-A3", "DW-A4", "DW-A5", "DW-A12"]


def test_a_script_that_prints_met_for_a_missed_row_is_not_the_pinned_table():
    """Mutation (5), in-process: DW-A2's reading is read as at target; the printed line differs from the literal."""
    mod = script()
    rows = tuple(dataclasses.replace(r, read=lambda ctx, r=r: (r.read(ctx)[0], True)) if r.id == "DW-A2" else r for r in mod.BUILD_ROWS)
    lines, _ = mod.run(ROOT, rows=rows, population=_population(), shortcuts=_shortcuts())
    printed = [l for l in lines if l.startswith("DW-")]
    assert printed != list(PINNED_ROWS)
    assert [p for p, q in zip(printed, PINNED_ROWS) if p != q] == [PINNED_ROWS[1].replace("| MISSED", "| MET")]


def test_the_script_exits_2_with_no_tree_and_with_a_tree_that_is_not_one():
    for env_tree in ("", tempfile.gettempdir() + "/no-such-tree"):
        with tempfile.TemporaryDirectory() as cwd:
            done = subprocess.run([sys.executable, "-I", str(SCRIPT)], cwd=cwd, env={**os.environ, "ORPHEUS_TREE": env_tree}, capture_output=True, text=True, timeout=120)
        assert done.returncode == 2 and "CONTROL FAILED tree" in done.stdout, done.stdout


def test_the_script_refuses_an_unknown_argument():
    with tempfile.TemporaryDirectory() as cwd:
        done = subprocess.run([sys.executable, "-I", str(SCRIPT), "--records"], cwd=cwd, env={**os.environ, "ORPHEUS_TREE": str(ROOT)}, capture_output=True, text=True, timeout=120)
    assert done.returncode == 2 and "unknown arguments" in done.stdout


# ── the AST readers and their planted controls ──────────────────────────────────────────────────────────────────────────


def test_the_hand_assigner_reader_finds_a_planted_class_and_not_a_clean_one():
    mod = script()
    planted = ast.parse(mod.PLANTED_ASSIGNER)
    assert mod.hand_assigners(planted) == ["Planted"]
    assert mod.hand_assigners(ast.parse("class C:\n    def f(self):\n        self.domain = 1\n        other._domain = 2\n")) == []
    annotated = ast.parse("class C:\n    def f(self):\n        self._codomain: int = 1\n")
    assert mod.hand_assigners(annotated) == ["C"]
    nested = ast.parse("class A:\n    class B:\n        def f(self):\n            self._domain = 1\n")
    assert mod.hand_assigners(nested) == ["B"]


def test_the_stored_ends_reader_reads_the_bases_through_a_subscript_and_an_attribute():
    mod = script()
    src = "class A(StoredEndsOperator): pass\nclass B(m.StoredEndsOperator[X]): pass\nclass C(Other): pass\nclass StoredEndsOperator: pass\n"
    assert mod.stored_ends_subclasses(ast.parse(src)) == ["A", "B"]


def test_the_constant_multiplier_reader_counts_a_definition_and_both_spellings_of_a_reader():
    mod = script()
    src = textwrap.dedent("""
        class ConstantMultiplier: pass
        def f(x): return isinstance(x, ConstantMultiplier)
        def g(x, m): return issubclass(x, (int, m.ConstantMultiplier))
        def h(x): return isinstance(x, int)
        """)
    assert mod.constant_multiplier_sites(ast.parse(src)) == (1, 2)


def test_the_readers_refuse_what_is_not_a_parsed_module_and_a_tree_that_is_not_a_path(tmp_path):
    mod = script()
    for reader in (mod.hand_assigners, mod.stored_ends_subclasses, mod.constant_multiplier_sites):
        with pytest.raises(TypeError, match="ast.Module"):
            reader("class A: pass")
    with pytest.raises(TypeError, match="pathlib.Path"):
        mod.parse_tree(str(ROOT))
    with pytest.raises(ValueError, match="not a directory"):
        mod.parse_tree(tmp_path)


def test_the_value_types_of_the_script_refuse_the_states_they_must_not_hold(tmp_path):
    mod = script()
    with pytest.raises(ValueError, match="DW-A"):
        mod.Row("DW1", lambda c: ("", True), lambda c: True)
    with pytest.raises(TypeError, match="callable"):
        mod.Row("DW-A1", None, lambda c: True)
    with pytest.raises(ValueError, match="existing directory"):
        mod.Context(tmp_path / "absent", {"x": ast.parse("")}, None, {}, [])
    with pytest.raises(ValueError, match="empty"):
        mod.Context(tmp_path, {}, None, {}, [])


def test_the_no_ends_row_counts_a_planted_class_as_the_fifth_and_not_a_planted_field():
    """DW-A2's control, on its own: the planted class is found; a planted PointwiseOperator subclass is not counted."""
    mod = script()
    assert mod.control_a2(mod.Context(ROOT, {"x": ast.parse("")}, _population(), H.class_verdicts(_population()), _shortcuts()))


def test_the_canonical_map_row_finds_a_planted_third_member():
    mod = script()
    assert mod.control_a12(None)
    head = H.planted_class("Head", ends_none=False)
    assert H.members_under(head, [head]) == []


def test_the_sum_law_control_needs_both_refusals_and_both_builds():
    mod = script()
    assert mod.control_a4(None)


# ── the record's rewriting ────────────────────────────────────────────────────────────────────────────────────────────


SAMPLE = {"instances": 3, "structural": 1, "derived": 2, "capped": False, "across": 1, "seed_failures": ["a -> E"], "per_class": {"X": 3}}


def test_the_record_is_written_between_its_markers_and_read_back(tmp_path):
    """--record rewrites the text between the two markers and nothing else; the block reads back as the record written."""
    text = SCRIPT.read_text(encoding="utf-8") and (ROOT / "tests" / "_harness" / "operator_ends.py").read_text(encoding="utf-8")
    copy = tmp_path / "operator_ends_copy.py"
    copy.write_text(text, encoding="utf-8")
    H.write_record(SAMPLE, str(copy))
    new = copy.read_text(encoding="utf-8")
    tree = ast.parse(new)
    block = [n for n in tree.body if isinstance(n, ast.AnnAssign) and getattr(n.target, "id", "") == "RECORD"]
    assert len(block) == 1 and ast.literal_eval(block[0].value) == SAMPLE
    before = text.split("# RECORD-BEGIN\n")[0], text.split("# RECORD-END\n")[1]
    assert (new.split("# RECORD-BEGIN\n")[0], new.split("# RECORD-END\n")[1]) == before
    bare = tmp_path / "bare.py"
    bare.write_text("x = 1\n", encoding="utf-8")
    with pytest.raises(ValueError, match="exactly one RECORD block"):
        H.write_record(SAMPLE, str(bare))


# ── the imports and the names ─────────────────────────────────────────────────────────────────────────────────────────────


def test_the_script_imports_only_the_standard_library_at_module_level():
    """G0c (layer): the module level of the script imports the standard library only; orpheus and the harness load inside the entry."""
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    names = {a.name.split(".")[0] for n in tree.body if isinstance(n, ast.Import) for a in n.names}
    names |= {n.module.split(".")[0] for n in tree.body if isinstance(n, ast.ImportFrom) and n.module and n.level == 0}
    assert names <= set(sys.stdlib_module_names), names - set(sys.stdlib_module_names)


def test_the_script_and_the_harness_name_no_path_outside_the_tracked_tree():
    """G0c: no string constant of the script, the harness or the two gates names a path of the untracked workspace; the planted control is found 1 of 1."""
    needle = "scr" + "atch"

    def hits(source: str) -> int:
        return sum(1 for n in ast.walk(ast.parse(source)) if isinstance(n, ast.Constant) and isinstance(n.value, str) and needle in n.value)

    assert hits(f"x = 'a/{needle}/b'") == 1
    for rel in ("tools/ontology/w2_donewhen.py", "tests/_harness/operator_ends.py", "tests/gates/numerics/test_operator_ends.py"):
        assert hits((ROOT / rel).read_text(encoding="utf-8")) == 0, rel
