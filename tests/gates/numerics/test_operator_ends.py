"""The instruments of the ends census (``tests/_harness/operator_ends.py``): their gates (W2a, unit A0).

What is gated hard: the three planted controls of the verdict function, the classes the walk reaches (every concrete class of
``LinearOperator``, among them the three reached only through ``.H``), the end-pattern table's keys, the verdict of each class,
the leaking set of the shortcut table on the codomain-side live block. What is a record: the instance counts (the literal
``RECORD`` of the harness, compared by ``tests/gates/tools/test_w2_donewhen.py`` with what the script prints) and, in the
shortcut table, the whole-chart and two-sided columns and the stored pullback pair.

Interpreter class U: every assertion reads alike under ``python -O`` and plain, and the one gate that runs the verdict table in
both (G0e) starts the two interpreters itself. Helpers raise.

Ladder: G0a (the controls are found) rests on nothing; the verdict table (A0-2) rests on G0a, since a verdict function that
returns FITS everywhere prints the same table under both interpreters.
"""
from __future__ import annotations

import ast
import functools
import json
import pathlib
import subprocess
import sys
import tempfile

import pytest

from tests._harness import operator_ends as H

pytestmark = pytest.mark.foundation

ROOT = pathlib.Path(__file__).resolve().parents[3]
ME = "tests/gates/numerics/test_operator_ends.py::"
G0A = ME + "test_the_three_planted_controls_are_found"

#: LAW-by-measurement: the rows of the shortcut table that leak on the singular space, read on the codomain-side live block.
LEAKING_ROWS = frozenset({("S1", "singular"), ("S4", "singular"), ("S21", "singular"), ("S22", "singular"), ("S23", "singular")})
#: The classes the walk reaches only through a derived form (``.H``, ``.inverse()``, ``.dual()``): hard, and the teeth of a walker that skips ``.H``.
DERIVED_ONLY = frozenset({"AdjointOperator", "RieszLowerOperator", "RieszRaiseOperator", "InverseOperator", "_DualOperator"})
ONLY_THROUGH_H = frozenset({"AdjointOperator", "RieszLowerOperator", "RieszRaiseOperator"})


@functools.cache
def population() -> H.Population:
    return H.build_population()


@functools.cache
def verdicts() -> dict[str, str]:
    return H.class_verdicts(population())


def test_the_three_planted_controls_are_found():
    """G0a: a synthetic atom declared (W, V), (V, V.dual()) and with a None end reads wrong space, wrong variance, no ends; beside them
    the positives of the arrow, partner, same and free branches read FITS and the arrow bound backwards reads wrong variance."""
    got = H.planted_verdicts(population())
    assert [g[2] for g in got] == ["wrong space", "wrong variance", "no ends", "FITS", "wrong variance", "FITS", "FITS", "FITS"], got
    assert all(want == read for _, want, read in got)


def test_a_verdict_function_that_returns_fits_everywhere_loses_the_controls(monkeypatch):
    """Mutation (1), in-process: the controls are read red 3 of 3 (the planted verdicts differ from what they must read)."""
    monkeypatch.setattr(H, "verdict", lambda op, table: ("FITS", "mutated"))
    got = H.planted_verdicts(population())
    assert [read for _, _, read in got] == ["FITS"] * 8
    assert sum(1 for _, want, read in got if want != read) == 4  # the four non-FITS wants


def test_the_walk_reaches_every_concrete_class_and_the_tables_agree():
    """G0d: the walk reaches every concrete class; the end-pattern table (with the wrappers) and the verdict table are keyed by them."""
    concrete = H.concrete_class_names()
    assert set(verdicts()) == concrete
    assert set(H.EXPECTED_VERDICT) == concrete
    assert set(H.END_PATTERN) | H.WRAPPERS == concrete
    assert not set(H.END_PATTERN) & H.WRAPPERS
    heads = {value[0] for value in H.END_PATTERN.values()}
    assert heads == {"arrow", "same", "partner", "free", "outside"}, heads
    assert len(concrete) == 69 and not population().capped


def test_the_verdict_of_every_class_is_the_pinned_record():
    """A0-2 (RECORD, S8: its only law is G0a): the verdict of each of the 69 concrete classes, worst over its instances."""
    assert verdicts() == H.EXPECTED_VERDICT
    counts = H.verdict_counts(verdicts())
    assert counts == {"wrong space": 10, "wrong variance": 22, "no ends": 9, "undecided": 13, "FITS": 15}, counts
    numerics = H.numerics_class_names()
    assert len(numerics) == 31
    assert H.verdict_counts(verdicts(), numerics) == {"wrong space": 6, "wrong variance": 6, "no ends": 8, "undecided": 3, "FITS": 8}


def test_three_classes_are_reached_only_through_the_adjoint_form():
    """Hard, and the teeth of mutation (2): the classes whose every instance is a derived one, and those only ``.H`` reaches."""
    by_class: dict[str, list[H.Instance]] = {}
    for inst in population().instances:
        by_class.setdefault(inst.cls, []).append(inst)
    derived_only = {c for c, rows in by_class.items() if all(i.derived for i in rows)}
    through_h = {c for c, rows in by_class.items() if all(".H" in i.path for i in rows)}
    assert derived_only == DERIVED_ONLY, derived_only
    assert through_h == ONLY_THROUGH_H, through_h


def test_a_walker_that_skips_the_adjoint_form_loses_three_classes(monkeypatch):
    """Mutation (2), in-process: with ``.H`` removed from the derived forms the reach falls to 66 of 69 (the three classes above)."""
    monkeypatch.setattr(H, "DERIVED_FORMS", tuple(f for f in H.DERIVED_FORMS if f[0] != "H"))
    reached = {i.cls for i in H.build_population().instances}
    assert H.concrete_class_names() - reached == ONLY_THROUGH_H
    assert len(reached) == 66


def test_the_realized_sum_seed_is_judged_on_the_slab_hub():
    """A0-3: the mesh-free seed builds a RealizedSum from two terms and reads FITS on the slab hub; judged with no hub it reads undecided."""
    seed = H.realized_sum_seed()
    assert type(seed).__name__ == "RealizedSum" and len(seed.terms) == 2
    assert H.verdict(seed, population().hubs["sn_slab"])[0] == "FITS"
    assert H.verdict(seed, None)[0] == "undecided"
    keyed = [i for i in population().instances if i.path.startswith("sn_slab.realized_sum")]
    assert keyed and all(i.hub == "sn_slab" for i in keyed)
    assert {"RealizedSum", "ScaledOrdinatePermutation", "RankOneReemission"} <= {i.cls for i in keyed}


def test_without_the_realized_sum_seed_realized_sum_is_not_reached(monkeypatch):
    """Mutation (3), in-process: delete the seed and RealizedSum is not reached (68 of 69)."""
    original = H.seeds

    def without() -> dict:
        out = original()
        out.pop("sn_slab.realized_sum")
        return out

    monkeypatch.setattr(H, "seeds", without)
    reached = {i.cls for i in H.build_population().instances}
    assert H.concrete_class_names() - reached == {"RealizedSum"}


def test_the_walker_reports_a_cap_and_refuses_a_malformed_cap():
    walker = H.Walker(max_nodes=5)
    for key, seed in list(H.seeds().items())[:3]:
        walker.walk(seed, key)
    assert walker.capped
    for bad in (0, -1, 2.5, "9", None):
        with pytest.raises(ValueError, match="max_nodes"):
            H.Walker(max_nodes=bad)


def test_each_instance_is_found_once():
    instances = population().instances
    assert len({id(i.op) for i in instances}) == len(instances)
    assert population().n_structural + population().n_derived == len(instances)


def test_the_value_types_refuse_the_states_they_must_not_hold():
    op = H.IdentityOperator()
    with pytest.raises(ValueError, match="hub"):
        H.Instance("IdentityOperator", "numerics.operator", "a.b", False, "c", op)
    with pytest.raises(ValueError, match="non-empty"):
        H.Instance("", "m", "p", False, None, op)
    with pytest.raises(TypeError, match="LinearOperator"):
        H.Instance("X", "m", "p", False, None, object())
    with pytest.raises(ValueError, match="structural"):
        H.Population((), 1, False, (), {})
    inst = H.Instance("IdentityOperator", "numerics.operator", "a.b", False, "a", op)
    with pytest.raises(ValueError, match="no role table"):
        H.Population((inst,), 0, False, (), {})
    with pytest.raises(ValueError, match="unknown site"):
        H.ShortcutReading("S99", "singular", 0.0, 0.0, 0.0, None, None, None, "")
    with pytest.raises(ValueError, match="unknown space"):
        H.ShortcutReading("S1", "wide", 0.0, 0.0, 0.0, None, None, None, "")
    with pytest.raises(ValueError, match="non-negative"):
        H.ShortcutReading("S1", "singular", -1.0, 0.0, 0.0, None, None, None, "")
    with pytest.raises(ValueError, match="non-negative"):
        H.ShortcutReading("S1", "singular", float("nan"), 0.0, 0.0, None, None, None, "")


def test_the_parsers_refuse_malformed_input_by_name():
    with pytest.raises(ValueError, match="unknown verdicts"):
        H.verdict_counts({"X": "fine"})
    with pytest.raises(ValueError, match="unknown column"):
        H.leaking_sites([], "sideways")
    with pytest.raises(ValueError, match="unknown spaces"):
        H.leaking_sites([], "whole", spaces=("wide",))
    with pytest.raises(ValueError, match="tolerance"):
        H.shortcut_table(tolerance=0.0)
    with pytest.raises(TypeError, match="base must be a class"):
        H.members_under("IdentityOperator", [])
    with pytest.raises(ValueError, match=".py file"):
        H.write_record({}, "notes.txt")


def test_the_sum_law_reading_distinguishes_a_refusal_from_a_sum_that_builds():
    """DW-A4's reading function, on a stub that refuses every sum and on the library's own sum."""
    def refuse(a, b):
        raise H.numerics_operator.IncompatibleOperatorComposition("planted")

    assert set(H.sum_law_reading(refuse).values()) == {"refused (IncompatibleOperatorComposition)"}
    assert set(H.sum_law_reading(lambda a, b: a + b)) == {"I + A", "Ab + I", "0 + A", "I + B"}
    assert H.sum_law_reading(lambda a, b: a + b)["I + A"] == "built, apply raised ValueError"


# ── G0f: the shortcut table ────────────────────────────────────────────────────────────────────────────────────────────

ROWS = H.shortcut_table()
#: The rows that cannot be built, pinned: a site that starts to raise must not vanish from the table without a red (RECORD).
NOT_TESTABLE = frozenset({("S19", "full rank"), ("S19", "singular"), ("S19", "singular, A keeps the kernel"),
                          ("S24", "singular"), ("S24", "singular, A keeps the kernel"),
                          ("S26", "full rank"), ("S26", "singular"), ("S26", "singular, A keeps the kernel")})
TESTABLE = [r for r in ROWS if r.codomain_side is not None or r.defect_codomain_side is not None]


def _param(row: H.ShortcutReading):
    marks = [pytest.mark.xfail(strict=True, reason="the stored double adjoint leaks the kernel (codomain-side live block)")] if (row.site, row.space) in LEAKING_ROWS else []
    return pytest.param(row, id=f"{row.site}-{row.space}", marks=marks)


@pytest.mark.parametrize("row", [_param(r) for r in TESTABLE if r.site not in H.PULLBACK_PAIR])
def test_a_shortcut_is_exact_on_the_codomain_side_live_block(row):
    """G0f: the stored object agrees with the computed one on the codomain-side live block, within the tolerance written beside it
    (``operator_ends.TOL``); the five rows of the singular space that leak are strict xfail."""
    assert row.exact_on("codomain_side") is True, (row.site, row.space, row.codomain_side, row.defect_codomain_side)


def test_the_rows_that_cannot_be_built_are_the_pinned_ones():
    """RECORD: 8 of the 83 rows read ``not testable`` (S19 and S26 have no production instance on these spaces; S24 has no face space with a kernel)."""
    assert len(ROWS) == 83
    assert {(r.site, r.space) for r in ROWS if r.note.startswith("not testable")} == NOT_TESTABLE
    assert {(r.site, r.space) for r in ROWS if r.whole is None and r.defect_whole is None} == NOT_TESTABLE


def test_the_leaking_set_is_exactly_the_pinned_one():
    """G0f, not xfailed: the rows that leak are S1, S4, S21, S22, S23 on the singular space, and no others (S9 and S10 excluded)."""
    leaking = {(r.site, r.space) for r in ROWS if r.site not in H.PULLBACK_PAIR and r.exact_on("codomain_side") is False}
    assert leaking == LEAKING_ROWS, leaking
    assert H.leaking_sites(ROWS, "codomain_side") == {s for s, _ in LEAKING_ROWS}


def test_the_two_sided_live_block_cannot_see_a_leak_but_the_whole_chart_and_the_codomain_side_do():
    """RECORD (the reason for the codomain-side column): the two-sided block restricts the input too, so ``P_W A P_V`` equals ``A`` and only S4 differs."""
    assert H.leaking_sites(ROWS, "two_sided") == {"S4"}
    assert H.leaking_sites(ROWS, "whole") == {"S1", "S4", "S21", "S22", "S23"}


def test_the_stored_pullback_pair_is_recorded_and_excluded():
    """RECORD: S9 and S10 (W2b's stored pullback pair) read inexact on the whole chart of a singular space and exact on both live blocks."""
    pair = [r for r in ROWS if r.site in H.PULLBACK_PAIR and r.space != "full rank"]
    assert pair and all(r.exact_on("codomain_side") is True and r.exact_on("two_sided") is True for r in pair)
    assert {(r.site, r.space) for r in pair if r.exact_on("whole") is False} == {
        ("S9", "singular"), ("S9", "singular, A keeps the kernel"), ("S9", "singular, contracted axis"),
        ("S10", "singular"), ("S10", "singular, A keeps the kernel")}


def test_a_wide_tolerance_turns_the_leaking_rows_into_passes():
    """Mutation (4), in-process: with a tolerance of 1e3 no row leaks, so the strict xfail of G0f would flip to XPASS and fail."""
    rows = H.shortcut_table(tolerance=1e3)
    assert H.leaking_sites(rows, "codomain_side") == frozenset()
    assert H.TOL == 1e-10


def test_the_codomain_side_of_a_leak_is_the_leak():
    """The codomain-side deviation of S1 on the singular space is the leak ``|P_W A (I - P_V)|`` of its operator, read from the matrix
    (the kernel column of ``A`` on the live rows, over the normaliser of the deviation), and the same under S21, S22, S23 (they inherit S1)."""
    import numpy as np

    live = [0, 1]  # the live coordinates of the weights (1, 1, 0)
    leak = float(np.abs(H._MA[live, 2]).max() / max(1.0, np.abs(H._MA[live, :]).max()))
    reading = {r.site: r.codomain_side for r in ROWS if r.space == "singular"}
    assert abs(reading["S1"] - leak) < 1e-12, (reading["S1"], leak)
    assert reading["S21"] == reading["S22"] == reading["S23"] == reading["S1"]


# ── G0e: the verdict table under both interpreters ─────────────────────────────────────────────────────────────────────

_PRINT_VERDICTS = (
    "import sys, json\nsys.path.insert(0, sys.argv[1])\n"
    "from tests._harness import operator_ends as H\n"
    "print(json.dumps({'debug': __debug__, 'verdicts': H.class_verdicts(H.build_population())}))\n")


@pytest.mark.rests_on(G0A)
@pytest.mark.parametrize("flags", [["-O"], []], ids=["-O", "plain"])
def test_the_verdict_table_is_read_under_each_interpreter_by_subprocess(flags):
    """G0e: a fresh interpreter, started by this test with and without ``-O``, reads the pinned table (a table read in one process cannot see ``__debug__`` change)."""
    with tempfile.TemporaryDirectory() as cwd:
        done = subprocess.run([sys.executable, *flags, "-I", "-c", _PRINT_VERDICTS, str(ROOT)], cwd=cwd, capture_output=True, text=True, timeout=600)
    assert done.returncode == 0, done.stderr[-2000:]
    got = json.loads(done.stdout.strip().splitlines()[-1])
    assert got["debug"] is (not flags)
    assert got["verdicts"] == H.EXPECTED_VERDICT


def test_the_harness_names_no_path_outside_the_tracked_tree():
    """G0c (the harness half): no string constant names a path of the untracked workspace; the planted control is found 1 of 1."""
    needle = "scr" + "atch"

    def hits(source: str) -> int:
        return sum(1 for n in ast.walk(ast.parse(source)) if isinstance(n, ast.Constant) and isinstance(n.value, str) and needle in n.value)

    assert hits(f"x = '{needle}/ontology/w2'") == 1
    assert hits((ROOT / "tests" / "_harness" / "operator_ends.py").read_text(encoding="utf-8")) == 0
