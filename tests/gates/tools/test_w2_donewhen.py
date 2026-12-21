"""The done-when script of the operator-ends wave (tools/ontology/w2_donewhen.py): its gates (W2a, unit A0).

The script prints one line per row, <id> | <reading> | <status>, and exits 0, 1 or 2. These gates test the instrument and the
table it prints: the printed table equals the literal pinned here (SQ26), and the one exit code asserted is 2 (the instrument is
broken: a planted control is invisible). Exit 0 against 1 is never asserted: a unit that moves a row edits the literal below and
the script in the same commit, and which of 0 and 1 the script returns follows from the literal.

Hard and record: PINNED_ROWS is hard (the classes, the verdict counts, the sets named by the rows, the status of each row);
the instance counts are a record, held by the file tests/_harness/operator_ends_record.json and re-recorded by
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

#: The printed table after A3: DW-A1 to A5 and DW-A12 MET, the owned rows OWNED (A6, A7, A8 and A11 measured by A3).
PINNED_ROWS = (
    'DW-A1 | 66 of 66 concrete classes reached, not reached: none; all 66: off-square 14, wrong space 4, wrong variance 23, no ends 5, undecided 2, unplaced 2, FITS 16; numerics/ 30: off-square 4, wrong space 4, wrong variance 5, no ends 4, undecided 2, unplaced 2, FITS 9; on-square verdicts, off-square alone when no object is on the square; 27 classes have objects off the square (960 objects); 38 objects of 12 classes are built outside every hub and set no verdict | MET',
    'DW-A2 | 3 of 5 no-ends classes await no ends: RadialCharacteristicReconstruction, RankOneOperator, TensorProductOperator | MET',
    'DW-A3 | hand-assigning 3: CoupledOperator, OperatorSum, SystemRestrictionOperator; subclasses of StoredEndsOperator in numerics/ 5: CrossGramInverse, PermutationOperator, SparseAssembledOperator, TraceRestrictionOperator, ZeroMorphism | MET',
    'DW-A4 | I + A: refused (IncompatibleOperatorComposition); Ab + I: refused (IncompatibleOperatorComposition); 0 + A: built, applies; I + B: built, applies | MET',
    'DW-A5 | ConstantMultiplier: 0 class definition, 0 isinstance readers (orpheus/, tests/, tools/) | MET',
    'DW-A6 | SA-6 and NM-3: the strict xfail rows that the one adjoint flips (SA-6 3 of 3 and NM-3 1 of 1 pass with their markers removed, read by their own gates) | OWNED',
    'DW-A7 | 850 across-pairing objects (codomain == domain.dual()) of the classes RieszLowerOperator, RieszRaiseOperator, each a stamped leg of the whole identification; the adjoint builds on 850 and is refused on 0 | OWNED',
    'DW-A8 | test_dual_metric.py under the unified refusal predicate (84 of 84, read by its own gate) | OWNED',
    'DW-A9 | shortcut table, codomain-side live block, singular space: inexact S1, S4, S21, S22, S23; S9, S10 (the stored pullback pair) recorded and excluded | OWNED',
    'DW-A10 | the #705 control: A.H of a leaking operator builds, A.H.H is A: True, the codomain-side leak |P A (I - P)| of A is 0.70 (absolute, read from the matrix) | OWNED',
    'DW-A11 | the ported shortcut gate, test_shortcut_prediction.py (65 of 92 pass and 27 are strict xfail until A5, read by its own gate) | OWNED',
    'DW-A12 | 2 classes under CanonicalMap: IdentityOperator, ZeroOperator | MET',
)
#: The census line (a measurement, not a verdict on the Riesz legs, which are judged by their own law).
PINNED_DIRECTION = 'CENSUS-riesz-direction | the dual is an involution and the spaces mark no side: 612 of 850 Riesz-leg objects are judged by their law, and 612 of them read FITS bound either way round (the direction of a leg is a limit of the instrument) | MEASURED'
PINNED_CENSUS = 'CENSUS-riesz-duals | flux.dual() is not the response space on 6 of 8 hubs (sn_box, sn_box_p1, sn_cylinder, sn_slab, sn_slab_anisotropic, sn_sphere); 808 of 842 Riesz-leg objects stand on them | MEASURED'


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
    assert [l for l in lines if l.startswith("CENSUS-")] == [PINNED_CENSUS, PINNED_DIRECTION]


def test_the_script_reads_the_tree_it_was_given():
    _, lines = _subprocess_run()
    assert lines[0] == f"orpheus.__file__ = {ROOT / 'orpheus' / '__init__.py'}"


def test_the_record_lines_are_the_recorded_counts():
    """The population's object counts equal the literal RECORD of the harness (re-recorded by --record)."""
    _, lines = _subprocess_run()
    assert [l for l in lines if l.startswith("REC-")] == H.render_record(H.RECORD)
    assert H.RECORD["objects"] == H.RECORD["structural"] + H.RECORD["derived"]
    assert not H.RECORD["capped"]


def test_the_record_composition_is_what_the_fixtures_and_the_realized_sum_seed_give():
    """RECORD (the composition at the tip): every concrete class is reached; the per-class counts sum to the objects."""
    assert sum(H.RECORD["per_class"].values()) == H.RECORD["objects"]
    assert set(H.RECORD["per_class"]) == H.concrete_class_names()
    assert len(H.RECORD["per_class"]) == len(H.concrete_class_names())


def test_the_script_exits_2_when_a_planted_control_is_invisible(monkeypatch):
    """A verdict function that cannot read the planted controls makes DW-A1's control invisible: CONTROL FAILED DW-A1, exit 2."""
    monkeypatch.setattr(H, "verdict", lambda op, hub: (H.Verdict.FITS, "mutated"))
    lines, code = script().run(ROOT, population=_population(), shortcuts=_shortcuts())
    assert code == 2
    assert "CONTROL FAILED DW-A1" in lines


def test_each_row_has_a_control_that_the_tree_does_not_supply():
    """Every row of the build list names a control; a row whose control reads false makes the exit 2 and names the row."""
    mod = script()
    rows = tuple(dataclasses.replace(r, control=lambda ctx: mod._reading(0)) if r.id == "DW-A5" else r for r in mod.build_rows())
    lines, code = mod.run(ROOT, rows=rows, population=_population(), shortcuts=_shortcuts())
    assert code == 2 and "CONTROL FAILED DW-A5" in lines and not [l for l in lines if l.startswith("CONTROL FAILED") and l != "CONTROL FAILED DW-A5"]
    assert [r.id for r in mod.build_rows() if not r.owned] == ["DW-A1", "DW-A2", "DW-A3", "DW-A4", "DW-A5", "DW-A12"]
    assert [r.id for r in mod.build_rows()] == [f"DW-A{n}" for n in range(1, 13)]


def test_a_script_that_prints_missed_for_a_met_row_is_not_the_pinned_table():
    """Mutation (5), in-process: a row at target (DW-A4) is read as missing its target; the printed line differs from the literal in that one line."""
    mod = script()
    met = next(i for i, line in enumerate(PINNED_ROWS) if line.startswith("DW-A4 ") and line.endswith("| MET"))
    row_id = PINNED_ROWS[met].split(" | ")[0]
    rows = tuple(dataclasses.replace(r, target=lambda reading: False) if r.id == row_id else r for r in mod.build_rows())
    lines, _ = mod.run(ROOT, rows=rows, population=_population(), shortcuts=_shortcuts())
    printed = [l for l in lines if l.startswith("DW-")]
    assert printed != list(PINNED_ROWS)
    assert [p for p, q in zip(printed, PINNED_ROWS) if p != q] == [PINNED_ROWS[met].replace("| MET", "| MISSED")]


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
    core = mod._core()
    with pytest.raises(ValueError, match="DW-A"):
        mod._number("DW1")
    with pytest.raises(ValueError, match="callables"):
        core.ControlledRow("DW-A1", None, lambda r: True, str, lambda c: core.Reading(0), 0, ())
    with pytest.raises(ValueError, match="non-negative"):
        core.Reading(-1)
    with pytest.raises(ValueError, match="tuple of strings"):
        core.Reading(1, (1,))
    with pytest.raises(ValueError, match="existing directory"):
        mod.Context(tmp_path / "absent", {"x": ast.parse("")}, None, {}, [])
    with pytest.raises(ValueError, match="empty"):
        mod.Context(tmp_path, {}, None, {}, [])


def test_the_exit_law_is_two_over_one_over_zero():
    core = script()._core()
    assert [core.exit_code([], False), core.exit_code([], True), core.exit_code(["DW-A1"], False), core.exit_code(["DW-A1"], True)] == [0, 1, 2, 2]


def test_the_no_ends_row_is_at_target_on_the_three_named_classes_and_not_on_any_three():
    """DW-A2's target is the three classes the plan names (S-7), not a count of three."""
    mod = script()
    row = {r.id: r for r in mod.build_rows()}["DW-A2"]
    named = mod._reading(3, sorted(mod.TARGET_NO_ENDS))
    assert row.target(named) and not row.target(mod._reading(3, ["A", "B", "C"]))


def test_the_no_ends_row_counts_a_planted_class_as_the_fifth_and_not_a_planted_field():
    """DW-A2's control, on its own: the planted class is found; a planted PointwiseOperator subclass is not counted."""
    mod = script()
    got = mod.control_a2(mod.Context(ROOT, {"x": ast.parse("")}, _population(), H.class_verdicts(_population()), _shortcuts()))
    assert (got.count, got.members) == (1, ("PlantedNoEnds",))


def test_the_canonical_map_row_finds_a_planted_third_member():
    mod = script()
    assert mod.control_a12(None).members == ("PlantedIdentity", "PlantedThird", "PlantedZero")
    head = H.planted_class("Head", ends_none=False)
    assert H.members_under(head, [head]) == []


def test_the_sum_law_control_needs_both_refusals_and_both_builds():
    mod = script()
    assert mod.control_a4(None).members == ("I + A", "Ab + I", "0 + A", "I + B")


# ── the record's rewriting ────────────────────────────────────────────────────────────────────────────────────────────


SAMPLE = {"objects": 3, "structural": 1, "derived": 2, "capped": False, "depth_cut": 4, "across": 1, "refusals": {"H MissingAdjoint": 2}, "off_square": {"X": 1},
          "hubless": {"Y": 1}, "seed_failures": ["a -> E"], "per_class": {"X": 3}}


def test_the_record_file_is_rewritten_and_read_back_and_the_moved_lines_are_returned(tmp_path):
    """--record rewrites the data file beside the harness; it reads back as the record written and the lines that moved are returned."""
    import json

    copy = tmp_path / "record.json"
    copy.write_text(H.RECORD_FILE.read_text(encoding="utf-8"), encoding="utf-8")
    delta = H.write_record(SAMPLE, str(copy))
    assert json.loads(copy.read_text(encoding="utf-8")) == SAMPLE
    assert f"objects: {H.RECORD['objects']} -> 3" in delta and "seed_failures: + a -> E" in delta
    assert H.write_record(SAMPLE, str(copy)) == []
    with pytest.raises(ValueError, match=".json file"):
        H.write_record(SAMPLE, str(tmp_path / "notes.txt"))
    assert json.loads(H.RECORD_FILE.read_text(encoding="utf-8")) == H.RECORD


def test_a_control_with_the_right_count_and_the_wrong_members_is_not_found():
    """The shared core's ``control_found`` reads the members as well as the count (a control that only counted would let a lost arm pass)."""
    mod = script()
    rows = tuple(dataclasses.replace(r, control=lambda ctx: mod._reading(3, ["x", "y", "z"])) if r.id == "DW-A5" else r for r in mod.build_rows())
    lines, code = mod.run(ROOT, rows=rows, population=_population(), shortcuts=_shortcuts())
    assert code == 2 and "CONTROL FAILED DW-A5" in lines


# ── the imports and the names ─────────────────────────────────────────────────────────────────────────────────────────────


def test_the_script_imports_only_the_standard_library_at_module_level():
    """G0c (layer): the module level of the script imports the standard library only; orpheus and the harness load inside the entry."""
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    names = {a.name.split(".")[0] for n in tree.body if isinstance(n, ast.Import) for a in n.names}
    names |= {n.module.split(".")[0] for n in tree.body if isinstance(n, ast.ImportFrom) and n.module and n.level == 0}
    assert names <= set(sys.stdlib_module_names), names - set(sys.stdlib_module_names)


def test_the_script_and_the_harness_name_no_path_outside_the_tracked_tree():
    """G0c: no string constant of the script, the shared core, the harness or the two gates names a path of the untracked workspace; the planted control is found 1 of 1."""
    needle = "scr" + "atch"

    def hits(source: str) -> int:
        return sum(1 for n in ast.walk(ast.parse(source)) if isinstance(n, ast.Constant) and isinstance(n.value, str) and needle in n.value)

    assert hits(f"x = 'a/{needle}/b'") == 1
    for rel in ("tools/ontology/w2_donewhen.py", "tools/ontology/donewhen.py", "tests/_harness/operator_ends.py",
                "tests/gates/tools/test_operator_ends.py", "tests/gates/tools/test_w2_donewhen.py"):
        assert hits((ROOT / rel).read_text(encoding="utf-8")) == 0, rel


def test_the_docs_carry_the_recorded_counts_and_the_verdict_counts():
    """The page that describes the census holds a copy of the record; this row reads it against the literal RECORD and the ledger, so a
    re-record that does not touch the page is red."""
    page = (ROOT / "docs" / "theory" / "foundations" / "operator_algebra.rst").read_text(encoding="utf-8")
    section = page[page.index(".. _ends-census:"):page.index(".. _operator-algebra-history:")]
    flat = " ".join(section.split())
    r = H.RECORD
    assert f"has {r['objects']} objects, {r['structural']} structural and {r['derived']} reached through a derived form" in flat
    census = H.riesz_census(_population())
    assert f"{census['legs_on_broken']} of the {census['legs']} Riesz-leg objects" in flat and len(census["broken"]) == 6 and census["hubs"] == 8
    readings = H.class_readings(_population())
    assert f"{sum(1 for r in readings.values() if r[1])} classes have objects off the square ({sum(r[1] for r in readings.values())}" in flat.replace("Twenty-seven", "27")
    assert f"{sum(H.hubless_counts(_population()).values())} objects of {len(H.hubless_counts(_population()))} classes are built outside every hub" in flat
    counts = H.ledger_counts()
    assert (f"{counts['FITS']} read FITS, {counts['wrong variance']} wrong variance, {counts['wrong space']} wrong space, "
            f"{counts['off-square']} off-square, {counts['no ends']} no ends and {counts['undecided']} undecided") in flat
