"""The instruments of the ends census (``tests/_harness/operator_ends.py``): their gates (W2a, unit A0).

What is gated hard: the three planted controls of the verdict function, the classes the walk reaches (every concrete class of
``LinearOperator``, among them the three reached only through ``.H``), the end-pattern table's keys, the verdict of each class,
the leaking set of the shortcut table on the codomain-side live block. What is a record: the instance counts (the literal
record file of the harness, compared by ``tests/gates/tools/test_w2_donewhen.py`` with what the script prints) and, in the
shortcut table, the whole-chart and two-sided columns and the stored pullback pair.

Interpreter class U: every assertion reads alike under ``python -O`` and plain, and the one gate that runs the verdict table in
both (G0e) starts the two interpreters itself. Helpers raise.

Ladder: G0a (the controls are found) rests on nothing; the verdict table (A0-2) rests on G0a, since a verdict function that
returns FITS everywhere prints the same table under both interpreters.
"""
from __future__ import annotations

import ast
import dataclasses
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
ME = "tests/gates/tools/test_operator_ends.py::"
G0A = ME + "test_the_planted_controls_are_found"

#: Measured: the rows of the shortcut table that leak on the singular space, read on the codomain-side live block.
#: The rows whose operand the door refuses because it does not descend: the stored double adjoints of a leaking operator. No row leaks.
REFUSED_ROWS = frozenset({("S1", "singular"), ("S4", "singular"), ("S21", "singular"), ("S22", "singular"), ("S23", "singular")})
#: The classes the walk reaches only through a derived form (``.H``, ``.inverse()``, ``.dual()``): hard, and the teeth of a walker that skips ``.H``.
DERIVED_ONLY = frozenset({"AdjointOperator", "RieszLeg", "InverseOperator", "_DualOperator"})
ONLY_THROUGH_H = frozenset({"AdjointOperator", "RieszLeg"})


@functools.cache
def population() -> H.Population:
    return H.build_population()


@functools.cache
def verdicts() -> dict[str, H.Verdict]:
    return H.class_verdicts(population())


def test_the_planted_controls_are_found():
    """G0a: twelve synthetic atoms, each on a hub's own spaces, read what they are planted to read: beside every negative (a foreign
    label, a domain on no space of the hub, a cod that is not its role, a None end, an arrow backwards, a Riesz leg that fails its
    law, a same-role atom across two roles) a positive of the branch (an arrow, a lowering and a raising leg, a same, a free)."""
    got = H.planted_verdicts(population())
    assert len(got) == 12
    assert [want for _, want, _ in got].count(H.Verdict.FITS) == 5
    assert all(want == read for _, want, read in got), [g for g in got if g[1] != g[2]]


def test_a_verdict_function_that_returns_fits_everywhere_loses_the_controls(monkeypatch):
    """Mutation (1), in-process: the controls are read red 7 of 12 (the seven planted negatives)."""
    monkeypatch.setattr(H, "verdict", lambda op, hub: (H.Verdict.FITS, "mutated"))
    got = H.planted_verdicts(population())
    assert sum(1 for _, want, read in got if want != read) == 7


def _red_rows(monkeypatch, cls: type, replacement) -> list[str]:
    with monkeypatch.context() as mp:
        mp.setattr(cls, "reading", replacement)
        return [what for what, want, read in H.planted_verdicts(population()) if want != read]


def test_an_arrow_read_backwards_never_fitting_or_a_partner_read_as_same_loses_the_controls(monkeypatch):
    """A0-R6, in-process: the three silent mutants of the FITS arm of the arrow and the Riesz-leg patterns (an arrow read with its
    ends swapped, an arrow that never fits, a leg read as a role-preserving map) each leave a planted positive red."""
    def swapped(self, d, c, rd, rc):
        ok = self.cod in rd and self.dom in rc
        return (H.Verdict.FITS, "swapped") if ok else (H.Verdict.WRONG_VARIANCE, "swapped")

    def never(self, d, c, rd, rc):
        return H.Verdict.WRONG_VARIANCE, "never fits"

    forward, backward = "arrow, flux -> source", "arrow, source -> flux (the wrong way round)"
    assert {forward, backward} <= set(_red_rows(monkeypatch, H.Arrow, swapped))
    assert forward in _red_rows(monkeypatch, H.Arrow, never)
    legs = {"Riesz lowering leg, V -> V.dual(), on the slab", "Riesz raising leg, V.dual() -> V", "Riesz lowering leg, V -> V (not the dual)"}
    assert legs <= set(_red_rows(monkeypatch, H.Partner, H.Same.reading))


def test_the_laws_of_the_wrappers_read_a_correct_atom_and_its_three_forms_as_fits(monkeypatch):
    """A0-R2: a synthetic ``A: flux -> source`` bound on a hub whose spaces are each other's duals reads FITS, and so do its adjoint
    (``source -> flux``), its inverse (``source -> flux``) and its dual (``importance -> response``, read from the spaces' own
    ``dual()``). Each law replaced by another's reddens the reading, except the adjoint and the inverse, which are one law."""
    assert set(H.wrapper_readings(population()).values()) == {H.Verdict.FITS}
    laws = {"adjoint": (H.AdjointOperator, H._adjoint_law), "inverse": (H.InverseOperator, H._inverse_law), "dual": (H._DualOperator, H._dual_law)}
    outcome = {}
    for name, (wrapper, law) in laws.items():
        for other_name, (_, other) in laws.items():
            if other_name == name:
                continue
            with monkeypatch.context() as mp:
                mp.setitem(H.WRAPPER_LAWS, wrapper, other)
                outcome[(name, other_name)] = H.wrapper_readings(population())[name] is H.Verdict.FITS
    assert outcome == {("adjoint", "inverse"): True, ("adjoint", "dual"): False, ("inverse", "adjoint"): True,
                       ("inverse", "dual"): False, ("dual", "adjoint"): False, ("dual", "inverse"): False}, outcome
    with monkeypatch.context() as mp:
        mp.setitem(H.WRAPPER_LAWS, H.InverseOperator, lambda op, sub, rod: H._operand(sub, op.inner))
        assert H.wrapper_readings(population())["inverse"] is not H.Verdict.FITS


def test_the_walk_reaches_every_concrete_class_and_the_ledger_has_one_row_for_each():
    """G0d: the walk reaches every concrete class; the ledger has one row per class, an atom's end pattern or, for the seven wrapper
    classes, ``None`` and a law in ``WRAPPER_LAWS``; the patterns are the five of the sum type."""
    concrete = H.concrete_class_names()
    assert set(verdicts()) == concrete == set(H.CLASS_LEDGER)
    wrappers = {name for name, (pattern, _) in H.CLASS_LEDGER.items() if pattern is None}
    assert wrappers == {cls.__name__ for cls in H.WRAPPER_LAWS} and len(wrappers) == 7
    kinds = {type(pattern) for pattern, _ in H.CLASS_LEDGER.values() if pattern is not None}
    assert kinds == {H.Arrow, H.Same, H.Partner, H.Free, H.Outside}, kinds
    assert len(concrete) == len(H.CLASS_LEDGER) and not population().capped


def test_the_verdict_of_every_class_is_the_ledger_row():
    """A0-2 (RECORD, S8: its only law is G0a): the verdict of each concrete class, over its hub-keyed objects on the square, is the ledger's."""
    assert verdicts() == {name: verdict for name, (_, verdict) in H.CLASS_LEDGER.items()}
    counts = H.verdict_counts(verdicts())
    assert counts == H.ledger_counts() and sum(counts.values()) == len(H.concrete_class_names())
    numerics = H.numerics_class_names()
    assert numerics <= H.concrete_class_names() and numerics
    assert H.verdict_counts(verdicts(), numerics) == H.ledger_counts(numerics)
    readings = H.class_readings(population())
    assert sum(1 for v, k, n in readings.values() if v is H.Verdict.OFF_SQUARE) == counts["off-square"]
    free = H.hubless_counts(population())
    assert all(k + free.get(c, 0) == n for c, (v, k, n) in readings.items() if v is H.Verdict.OFF_SQUARE)
    assert all(k < n for c, (v, k, n) in readings.items() if v is not H.Verdict.OFF_SQUARE)


def test_a_class_with_one_off_square_and_one_wrong_variance_object_reads_wrong_variance_one_of_two_off(monkeypatch):
    """A0-R10: the class reading is the verdict over its on-square objects and ``k of N`` off the square; the worst of all would read off-square."""
    hub = population().hubs["homog"]
    fs = hub.spaces
    ax = H.Axis.on_finite_set("planted_label", (2,), H.DiagonalMetric(H.np.ones(2)))
    foreign = H.TensorSpace.of_axes(H.Factor(ax, H.Variance(H.Kind.FUNCTION, H.VarianceChart.DENSITY), H.Subquotient.whole(2)))
    ops = [H._synth("MultiplicationOperator", foreign, fs["source"]), H._synth("MultiplicationOperator", fs["source"], fs["flux"])]
    insts = tuple(H.Instance("MultiplicationOperator", f"p{i}", "planted", False, "homog", op) for i, op in enumerate(ops))
    planted = H.Population(insts, len(insts), False, (), population().hubs, {"planted": H.Seed(ops[0], "homog")})
    assert H.class_readings(planted) == {"MultiplicationOperator": (H.Verdict.WRONG_VARIANCE, 1, 2)}
    monkeypatch.setattr(H, "class_readings", lambda pop: {"MultiplicationOperator": (min(H.verdict(i.op, hub)[0] for i in pop.instances), 1, 2)})
    assert H.class_readings(planted)["MultiplicationOperator"][0] is H.Verdict.OFF_SQUARE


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
    """Mutation (2), in-process: with ``.H`` removed from the derived forms the reach falls to 64 of 67 (the three classes above)."""
    monkeypatch.setattr(H, "DERIVED_FORMS", tuple(f for f in H.DERIVED_FORMS if f[0] != "H"))
    reached = {i.cls for i in H.build_population().instances}
    assert H.concrete_class_names() - reached == ONLY_THROUGH_H
    assert len(reached) == len(H.concrete_class_names()) - len(ONLY_THROUGH_H)


def test_the_realized_sum_seed_stands_on_the_slab_hubs_own_spaces():
    """A0-R5: the seed builds a RealizedSum from two terms keyed to the slab hub, reads FITS there and undecided with no hub, and every
    seed keyed to a hub has all its ends among that hub's end spaces."""
    seed = population().seeds["realized_sum"]
    assert type(seed.obj).__name__ == "RealizedSum" and len(seed.obj.terms) == 2
    assert seed.hub == "sn_slab" and not seed.fixture
    assert H.verdict(seed.obj, population().hubs["sn_slab"])[0] is H.Verdict.FITS
    assert H.verdict(seed.obj, None)[0] is H.Verdict.UNDECIDED
    keyed = [i for i in population().instances if i.seed == "realized_sum"]
    assert keyed and all(i.hub == "sn_slab" for i in keyed)
    assert {"RealizedSum", "ScaledOrdinatePermutation", "RankOneReemission"} <= {i.cls for i in keyed}
    assert H.seed_misfits(population()) == []


def test_the_two_direct_seeds_are_keyed_to_the_slab_hub_and_three_classes_read_through_no_hub(monkeypatch):
    """A0-R5: the two ``direct_*`` seeds are built on the slab's spaces and keyed to the slab hub; the classes judged only through
    seeds that belong to no hub are the three pinned."""
    direct = {k: s for k, s in population().seeds.items() if k.startswith("direct_")}
    assert len(direct) == 2 and all(s.hub == "sn_slab" and not s.fixture for s in direct.values())
    assert H.hubless_only_classes(population()) == ["CrossGramInverse", "PointwiseOperator"]


def test_a_seed_keyed_to_the_wrong_hub_is_a_misfit(monkeypatch):
    """Mutation (6), in-process: the RealizedSum seed keyed to the box hub (4 ordinates against the slab's, other trace spaces) has
    ends that are not the box hub's, and ``seed_misfits`` names them."""
    original = H.seeds

    def rekeyed() -> dict:
        out = original()
        out["realized_sum"] = H.Seed(out["realized_sum"].obj, "sn_box", fixture=False)
        return out

    monkeypatch.setattr(H, "seeds", rekeyed)
    misfits = H.seed_misfits(H.build_population())
    assert misfits and {seed for seed, _ in misfits} == {"realized_sum"}


def test_without_the_realized_sum_seed_realized_sum_is_not_reached(monkeypatch):
    """Mutation (3), in-process: delete the seed and RealizedSum is not reached (66 of 67)."""
    original = H.seeds

    def without() -> dict:
        out = original()
        out.pop("realized_sum")
        return out

    monkeypatch.setattr(H, "seeds", without)
    reached = {i.cls for i in H.build_population().instances}
    assert H.concrete_class_names() - reached == {"RealizedSum"}


def test_the_walker_reports_a_cap_and_refuses_a_malformed_cap():
    walker = H.Walker(max_nodes=5)
    for key, seed in list(H.seeds().items())[:3]:
        walker.walk(seed.obj, key)
    assert walker.capped
    for bad in (0, -1, 2.5, "9", None):
        with pytest.raises(ValueError, match="max_nodes"):
            H.Walker(max_nodes=bad)


def test_the_walker_keys_objects_by_identity_and_not_by_content():
    """The walker counts objects: the same object met twice is one, two equal-by-content objects are two (67 of the 80 classes define
    no equality, and ``id()`` is also the guard against a cycle)."""
    one, two = H.IdentityOperator(), H.IdentityOperator()
    walker = H.Walker()
    walker.walk([one, one, two], "r")
    assert len(walker.seen) == 2
    assert population().n_structural + population().n_derived == len(population().instances)


def test_the_value_types_refuse_the_states_they_must_not_hold():
    op = H.IdentityOperator()
    with pytest.raises(ValueError, match="non-empty"):
        H.Instance("", "p", "s", False, None, op)
    with pytest.raises(TypeError, match="LinearOperator"):
        H.Instance("X", "p", "s", False, None, object())
    with pytest.raises(ValueError, match="structural"):
        H.Population((), 1, False, (), {}, {})
    inst = H.Instance("IdentityOperator", "a.b", "a", False, "c", op)
    with pytest.raises(ValueError, match="no four spaces"):
        H.Population((inst,), 0, False, (), {}, {"a": H.Seed(op, "c")})
    with pytest.raises(ValueError, match="hub of its seed"):
        H.Population((inst,), 0, False, (), {"c": H.Hub("c", population().hubs["homog"].spaces)}, {"a": H.Seed(op, None)})
    with pytest.raises(ValueError, match="name of a hub"):
        H.Seed(op, "")
    with pytest.raises(ValueError, match="four spaces"):
        H.Hub("x", {"flux": None})
    with pytest.raises(ValueError, match="not a role"):
        H.Arrow("flux", "response ")
    with pytest.raises(ValueError, match="reason"):
        H.Outside("")
    with pytest.raises(ValueError, match="middle does not match"):
        H.Arrow("flux", "source").then(H.Arrow("flux", "source"))
    with pytest.raises(ValueError, match="unknown site"):
        H.ShortcutReading("S99", "singular", 0.0, 0.0, 0.0, None, None, None, "")
    with pytest.raises(ValueError, match="unknown space"):
        H.ShortcutReading("S1", "wide", 0.0, 0.0, 0.0, None, None, None, "")
    with pytest.raises(ValueError, match="non-negative"):
        H.ShortcutReading("S1", "singular", -1.0, 0.0, 0.0, None, None, None, "")
    with pytest.raises(ValueError, match="non-negative"):
        H.ShortcutReading("S1", "singular", float("nan"), 0.0, 0.0, None, None, None, "")


def test_the_parsers_refuse_malformed_input_by_name():
    with pytest.raises(ValueError, match="not verdicts"):
        H.verdict_counts({"X": "fine"})
    with pytest.raises(ValueError, match="unknown column"):
        H.leaking_sites([], "sideways")
    with pytest.raises(ValueError, match="unknown spaces"):
        H.leaking_sites([], "whole", spaces=("wide",))
    with pytest.raises(ValueError, match="tolerance"):
        H.shortcut_table(tolerance=0.0)
    with pytest.raises(TypeError, match="base must be a class"):
        H.members_under("IdentityOperator", [])
    with pytest.raises(ValueError, match=".json file"):
        H.write_record({}, "notes.txt")


def test_the_sum_law_reading_distinguishes_a_refusal_from_a_sum_that_builds():
    """DW-A4's reading function, on a stub that refuses every sum and on the library's own sum."""
    def refuse(a, b):
        raise H.numerics_operator.IncompatibleOperatorComposition("planted")

    assert set(H.sum_law_reading(refuse).values()) == {"refused (IncompatibleOperatorComposition)"}
    assert set(H.sum_law_reading(lambda a, b: a + b)) == {"I + A", "Ab + I", "0 + A", "I + B"}
    library = H.sum_law_reading(lambda a, b: a + b)
    assert library["I + A"] == library["Ab + I"] == "refused (IncompatibleOperatorComposition)"  # the identity beside a non-endomorphism is refused (SQ35)
    assert library["0 + A"] == library["I + B"] == "built, applies"

    def builds_then_fails(a, b):
        class Built:
            def apply(self, x):
                raise ValueError("planted: the sum built and its apply fails")

        return Built()

    assert set(H.sum_law_reading(builds_then_fails).values()) == {"built, apply raised ValueError"}


# ── G0f: the shortcut table ────────────────────────────────────────────────────────────────────────────────────────────

try:
    ROWS = H.shortcut_table()
    ROWS_ERROR: Exception | None = None
except Exception as error:  # a table that does not build is one red test with the reason, not a collection error of the whole file
    ROWS, ROWS_ERROR = [], error
#: The rows that cannot be built, pinned: a site that starts to raise must not vanish from the table without a red (pinned).
NOT_TESTABLE = frozenset({("S19", "full rank"), ("S19", "singular"), ("S19", "singular, A keeps the kernel"),
                          ("S24", "singular"), ("S24", "singular, A keeps the kernel"),
                          ("S26", "full rank"), ("S26", "singular"), ("S26", "singular, A keeps the kernel")})
TESTABLE = [r for r in ROWS if r.codomain_side is not None or r.defect_codomain_side is not None]


def _param(row: H.ShortcutReading):
    return pytest.param(row, id=f"{row.site}-{row.space}")


@pytest.mark.parametrize("row", [_param(r) for r in TESTABLE if r.site not in H.PULLBACK_PAIR])
def test_a_shortcut_is_exact_on_the_codomain_side_live_block(row):
    """G0f: the stored object agrees with the computed one on the codomain-side live block, within the tolerance written beside it
    (``operator_ends.TOL``). The five rows of the singular space whose operand leaks are refused by the door and hold no reading."""
    assert row.exact_on("codomain_side") is True, (row.site, row.space, row.codomain_side, row.defect_codomain_side)


def test_the_shortcut_table_builds():
    if ROWS_ERROR is not None:
        raise AssertionError(f"the shortcut table did not build: {type(ROWS_ERROR).__name__}: {ROWS_ERROR}")
    assert len(ROWS) == 83


def test_the_live_coordinates_are_the_ones_the_subquotients_declare():
    """The projectors of the codomain-side and two-sided blocks come from each end's ``Subquotient.live``; they are the coordinates the
    metric leaves live, on every space of the table and on a two-axis space, and a matrix of the wrong shape is refused by name."""
    import numpy as np

    for space in (*H._spaces().values(), H._two_axis([1.0, 2.0, 0.5, 1.5], H.W_SING), H._two_axis(H.W_SING, H.W_FULL)):
        assert list(H.live_coordinates(space)) == list(H._live(space))
    V = H._spaces()["singular"]
    with pytest.raises(ValueError, match="block_readings"):
        H.block_readings(np.zeros((2, 2)), np.zeros((2, 2)), V, V)
    leaking = H.block_readings(H._MA, np.diag(np.diag(H._MA)), V, V)
    assert leaking["codomain_side"] > H.TOL and leaking["whole"] > H.TOL


def test_the_rows_that_cannot_be_built_are_the_pinned_ones():
    """Pinned: 8 of the 83 rows read ``not testable`` (S19 and S26 have no production instance on these spaces; S24 has no face space with a kernel)."""
    assert len(ROWS) == 83
    assert {(r.site, r.space) for r in ROWS if r.note.startswith("not testable")} == NOT_TESTABLE
    assert {(r.site, r.space) for r in ROWS if r.whole is None and r.defect_whole is None} == NOT_TESTABLE | REFUSED_ROWS


def test_the_leaking_set_is_exactly_the_pinned_one():
    """G0f: no row leaks, and the rows the door refuses are S1, S4, S21, S22, S23 on the singular space (S9 and S10 excluded)."""
    assert {(r.site, r.space) for r in ROWS if r.site not in H.PULLBACK_PAIR and r.exact_on("codomain_side") is False} == set()
    assert {(r.site, r.space) for r in ROWS if r.note == H.REFUSED_NOTE} == REFUSED_ROWS
    assert H.refused_sites(ROWS) == {s for s, _ in REFUSED_ROWS}


def _planted(site: str, column: str, value: float) -> list:
    """The table with one row of the singular space reading ``value`` on ``column``."""
    return [dataclasses.replace(r, **{column: value, f"defect_{column}": value}) if (r.site, r.space) == (site, "singular") else r for r in ROWS]


def test_the_two_sided_live_block_cannot_see_a_leak_but_the_whole_chart_and_the_codomain_side_do():
    """The three columns are read apart: a planted leak on the codomain side is found there and not by the two-sided reading, whose input is restricted too."""
    for column in ("whole", "two_sided", "codomain_side"):
        assert H.leaking_sites(ROWS, column) == frozenset()
    rows = _planted("S2", "codomain_side", 1.0)
    assert H.leaking_sites(rows, "codomain_side") == {"S2"} and H.leaking_sites(rows, "two_sided") == frozenset()


def test_the_stored_pullback_pair_is_recorded_and_excluded():
    """Measured: S9 and S10 (W2b's stored pullback pair) read inexact on the whole chart of a singular space and exact on both live blocks."""
    pair = [r for r in ROWS if r.site in H.PULLBACK_PAIR and r.space != "full rank"]
    assert pair and all(r.exact_on("codomain_side") is True and r.exact_on("two_sided") is True for r in pair)
    assert {(r.site, r.space) for r in pair if r.exact_on("whole") is False} == {
        ("S9", "singular"), ("S9", "singular, A keeps the kernel"), ("S9", "singular, contracted axis"),
        ("S10", "singular"), ("S10", "singular, A keeps the kernel")}


def test_a_wide_tolerance_turns_the_leaking_rows_into_passes():
    """Mutation (4), in-process: a planted row whose reading lies between ``TOL`` and 1e3 leaks at the table's tolerance and passes at 1e3."""
    rows = _planted("S2", "codomain_side", 1.0)
    assert H.leaking_sites(rows, "codomain_side") == {"S2"} and H.TOL == 1e-10
    wide = [dataclasses.replace(r, tolerance=1e3) for r in rows]
    assert H.leaking_sites(wide, "codomain_side") == frozenset()


def test_the_codomain_side_of_a_leak_is_the_leak():
    """The leak ``|P_W A (I - P_V)|`` of the operator of S1 on the singular space is nonzero (read from the matrix), and the codomain-side rows of S1, S21, S22, S23 read the refusal of the door and no deviation."""
    import numpy as np

    live = [0, 1]  # the live coordinates of the weights (1, 1, 0)
    assert float(np.abs(H._MA[live, 2]).max()) > H.TOL
    reading = {r.site: r for r in ROWS if r.space == "singular"}
    assert [(reading[s].note, reading[s].codomain_side) for s in ("S1", "S21", "S22", "S23")] == [(H.REFUSED_NOTE, None)] * 4


# ── G0e: the verdict table under both interpreters ─────────────────────────────────────────────────────────────────────

_PRINT_VERDICTS = (
    "import sys, json\nsys.path.insert(0, sys.argv[1])\n"
    "from tests._harness import operator_ends as H\n"
    "print(json.dumps({'debug': __debug__, 'verdicts': {k: v.name for k, v in H.class_verdicts(H.build_population()).items()}}))\n")


@pytest.mark.rests_on(G0A)
@pytest.mark.parametrize("flags", [["-O"], []], ids=["-O", "plain"])
def test_the_verdict_table_is_read_under_each_interpreter_by_subprocess(flags):
    """G0e: a fresh interpreter, started by this test with and without ``-O``, reads the pinned table (a table read in one process cannot see ``__debug__`` change)."""
    with tempfile.TemporaryDirectory() as cwd:
        done = subprocess.run([sys.executable, *flags, "-I", "-c", _PRINT_VERDICTS, str(ROOT)], cwd=cwd, capture_output=True, text=True, timeout=600)
    assert done.returncode == 0, done.stderr[-2000:]
    got = json.loads(done.stdout.strip().splitlines()[-1])
    assert got["debug"] is (not flags)
    assert got["verdicts"] == {name: verdict.name for name, (_, verdict) in H.CLASS_LEDGER.items()}


def test_the_harness_names_no_path_outside_the_tracked_tree():
    """G0c (the harness half): no string constant names a path of the untracked workspace; the planted control is found 1 of 1."""
    needle = "scr" + "atch"

    def hits(source: str) -> int:
        return sum(1 for n in ast.walk(ast.parse(source)) if isinstance(n, ast.Constant) and isinstance(n.value, str) and needle in n.value)

    assert hits(f"x = '{needle}/ontology/w2'") == 1
    assert hits((ROOT / "tests" / "_harness" / "operator_ends.py").read_text(encoding="utf-8")) == 0


# ── A0-R12 to A0-R16: hub-less objects, the laws of the sum and the product, the leg's direction, the ledger's sources ──────────────


def _homog():
    hub = population().hubs["homog"]
    return hub, hub.spaces["flux"], hub.spaces["source"]


def test_an_object_with_no_hub_is_counted_beside_its_class_and_sets_no_verdict():
    """A0-R12: a class with one FITS object on a hub and one object built outside every hub reads FITS, not undecided; with no object on a hub
    it reads as its hub-less objects (undecided); the hub-less object is counted in N."""
    hub, f, s = _homog()
    fits, orphan = (H._synth("MultiplicationOperator", f, s) for _ in range(2))
    seeds = {"planted": H.Seed(fits, "homog"), "orphan": H.Seed(orphan, None)}
    both = H.Population((H.Instance("MultiplicationOperator", "a", "planted", False, "homog", fits),
                         H.Instance("MultiplicationOperator", "b", "orphan", False, None, orphan)), 2, False, (), population().hubs, seeds)
    assert H.class_readings(both) == {"MultiplicationOperator": (H.Verdict.FITS, 0, 2)} and H.hubless_counts(both) == {"MultiplicationOperator": 1}
    alone = H.Population(both.instances[1:], 1, False, (), population().hubs, seeds)
    assert H.class_readings(alone) == {"MultiplicationOperator": (H.Verdict.UNDECIDED, 0, 1)}
    readings = H.class_readings(population())
    assert readings["RieszLeg"][0] is H.Verdict.FITS and readings["FrameAnalysis"][0] is H.Verdict.OFF_SQUARE


def test_the_sum_and_the_product_have_planted_atoms_that_read_what_their_laws_say(monkeypatch):
    """A0-R14: a product with a ``Same`` atom first, a sum whose first term is a ``Same`` atom and a product of two arrows each read FITS by the
    law of their wrapper; the law's mutants (``Same.then`` keeping ``Same``, the sum taking its first term, the product not reversed) redden them."""
    hub, f, s = _homog()
    A = H._synth("MultiplicationOperator", f, s)
    B = H._synth("SweepOperator", s, f)
    keep = H._synth("PermutationOperator", f, f)
    second = H._synth("PermutationOperator", f, s)
    forms = {"product, Same atom first": H.composition(A, keep), "sum, Same term first": H.linear_combination(((1.0, second), (1.0, A))),
             "product of two arrows": H.composition(B, A)}

    def read() -> dict[str, H.Verdict]:
        return {name: H.verdict(op, hub)[0] for name, op in forms.items()}

    assert set(read().values()) == {H.Verdict.FITS}
    original_then = H.EndPattern.then

    def same_keeps(self, following):
        return self if isinstance(self, H.Same) and isinstance(following, H.Arrow) else original_then(self, following)

    with monkeypatch.context() as mp:
        mp.setattr(H.EndPattern, "then", same_keeps)
        assert read()["product, Same atom first"] is not H.Verdict.FITS
    with monkeypatch.context() as mp:
        mp.setitem(H.WRAPPER_LAWS, H.OperatorSum, lambda op, sub, rod: H._operand(sub, op.terms[0][1]))
        assert read()["sum, Same term first"] is not H.Verdict.FITS
    with monkeypatch.context() as mp:
        def forward(op, sub, rod):
            result = H._operand(sub, op.factors[0])
            for factor in op.factors[1:]:
                result = result.then(H._operand(sub, factor))
            return result

        mp.setitem(H.WRAPPER_LAWS, H.OperatorProduct, forward)
        assert read()["product of two arrows"] is not H.Verdict.FITS


def test_the_dual_of_a_role_is_read_from_the_spaces_own_dual():
    """A0-R2, F9: on the slab no space of the hub is the dual of another (every role maps to no role); on the homogeneous hub the duals are the
    partners. Neither is read from a table."""
    slab, homog = population().hubs["sn_slab"], population().hubs["homog"]
    assert set(slab.role_of_dual.values()) == {H.NO_ROLE}
    assert homog.role_of_dual == {"flux": "response", "response": "flux", "source": "importance", "importance": "source"}


def test_the_direction_of_a_riesz_leg_is_a_stated_limit_of_the_instrument():
    """A0-R15: the dual is an involution and no space says which of ``V`` and ``V.dual()`` is the primal one, so a leg bound the wrong way round
    reads FITS on every hub and the direction is not judged; when the spaces mark a side this row flips and the law becomes directed."""
    for hub in population().hubs.values():
        f = hub.spaces["flux"]
        assert f.dual().dual() is f
        assert H.verdict(H._synth("RieszLeg", f, f.dual()), hub)[0] is H.Verdict.FITS
        assert H.verdict(H._synth("RieszLeg", f.dual(), f), hub)[0] is H.Verdict.FITS


def test_every_row_of_the_ledger_names_the_class_it_is_read_against():
    """A0-R14: the pattern column is an input with no second source; each row ends with the file and class of its declaration, and the class
    is declared in that file."""
    text = pathlib.Path(H.__file__).read_text(encoding="utf-8")
    block = text[text.index("# LEDGER-BEGIN"):text.index("# LEDGER-END")]
    rows = [line for line in block.splitlines() if line.startswith("    '")]
    assert len(rows) == len(H.CLASS_LEDGER)
    for line in rows:
        name = line.split("'")[1]
        where = line.rsplit("# ", 1)[1]
        path, cls = where.split("::")
        assert cls == name, line
        assert f"class {name}(" in (ROOT / path).read_text(encoding="utf-8") or f"class {name}:" in (ROOT / path).read_text(encoding="utf-8"), line


def test_a_harness_built_seed_keyed_to_the_wrong_hub_is_a_misfit(monkeypatch):
    """A0-R5, F10: ``diffusion.assembled_loss`` is built by the harness from the diffusion fixture; keyed to the homogeneous hub its ends are
    not that hub's, and ``seed_misfits`` names it."""
    original = H.seeds

    def rekeyed() -> dict:
        out = original()
        out["diffusion.assembled_loss"] = H.Seed(out["diffusion.assembled_loss"].obj, "homog", fixture=False)
        return out

    monkeypatch.setattr(H, "seeds", rekeyed)
    assert {seed for seed, _ in H.seed_misfits(H.build_population())} == {"diffusion.assembled_loss"}
