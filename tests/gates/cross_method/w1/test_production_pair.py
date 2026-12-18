r"""G11a (N11a, spec 7.12; rulings R3, R5, R18, R26, R35): production declares the trial/test pair on its three hubs.

``SNProblem.four_spaces``, ``DiffusionMesh.four_spaces`` and ``HomogeneousProblem.four_spaces`` are each a ``cached_property`` returning ``FourSpaces(TrialTest.nodal(trial, node_tested))``. Fixtures: the SN slab ``slab_dd_p1``
of ``tests/gates/cross_method/_source_chart_cases.py`` (trial ``full_field_space``), the diffusion slab mesh of the same module (trial ``full_field_space``) and ``HomogeneousProblem(get_mixture("A", "2g"))`` (trial ``space``), through
``_n11_fixtures``. Rows: (i) the type and the cache; (ii) the identity law ``pair.trial is <the space>``; (iii) ``node_tested``; (iv) the cells of the four spaces against the hand literals (SN 36 of 36 = 7.13 on 3 leaves x 4 spaces x 3 labels;
diffusion 32 of 32; 0-D 8 of 8), each formless cell read as a ``FormlessVariance``; (v) the test is ``V.dual().riesz(on=L)``, ``L`` the formed labels reading ``INTEGRATED`` in ``V.dual()`` (3 of 3); (vi) the law of the residual's chart on 7 spaces
(the 5 SN problems, the diffusion slab, the 0-D pose); (vii) an ``ast`` census of ``orpheus/``: the calls ``.riesz(...)`` whose receiver is a call ``.dual(...)`` read exactly 2, both in ``numerics/trial_test.py`` (a witness, green today); its
positive control is the same census on a copy of ``trial_test.py`` with a third appended. Counts are read, not typed beyond the two of 7.12.

Reading at the base tip ``ce3dbc998`` (run, ``python -O -m pytest``): every row but (vii) is red by ``AttributeError`` naming ``four_spaces`` (no hub has the accessor; the behavioural first red is the first cell, which cannot run before it exists);
(vii) is green (the witness of W1-P10's last clause). The cells of the hand-built pair are green today (N08's G08a), which is why no row reads a behavioural red before the accessor.


Recorded run at the base tip (``python -O -m pytest``, the nine files together, ``scratch/ontology/w1/open/N11/gates/run_tip.log``): this file 23 rows, 22 red (22 by AttributeError naming four_spaces), 1 green (the witnesses listed above)."""

from __future__ import annotations

import ast
from pathlib import Path

import pytest

from tests.gates.cross_method.w1 import _n11_fixtures as fx
from tests.gates.numerics.w1 import _source_probe as sp
from orpheus.geometry.face import Face

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_pairing_four_spaces.py")]

HUBS = ("sn", "dm", "hp")
M, F = "MEASURE", "FUNCTION"
D, I = "DENSITY", "INTEGRATED"


def _hub(name: str):
    return {"sn": fx.sn, "dm": fx.dm, "hp": fx.hp}[name]()


def _trial(name: str):
    return {"sn": fx.space("sn.full"), "dm": fx.space("dm.full"), "hp": fx.space("hp")}[name]


def _cell(leaf, label):
    f = leaf.factor(label)
    return (f.kind.name, f.chart.name)


@pytest.mark.parametrize("hub", HUBS)
def test_four_spaces_is_a_cached_four_spaces(hub: str) -> None:
    from orpheus.transport.four_spaces import FourSpaces

    h = _hub(hub)
    four = h.four_spaces
    assert isinstance(four, FourSpaces), f"{hub}: four_spaces is {type(four).__name__}"
    assert h.four_spaces is four, f"{hub}: four_spaces is not cached"


@pytest.mark.verifies("spaces-production-pair")
@pytest.mark.parametrize("hub", HUBS)
def test_the_identity_law(hub: str) -> None:
    four = _hub(hub).four_spaces
    assert four.pair.trial is _trial(hub), f"{hub}: pair.trial is not the space the solver allocates the flux on"
    assert four.flux is four.pair.trial, f"{hub}: FourSpaces.flux is not pair.trial"


@pytest.mark.verifies("spaces-production-pair")
@pytest.mark.parametrize("hub, want", [("sn", frozenset({"angular"})), ("dm", frozenset()), ("hp", frozenset())])
def test_node_tested_is_the_methods(hub: str, want: frozenset) -> None:
    got = _hub(hub).four_spaces.pair.node_tested
    assert type(got) is frozenset and got == want, f"{hub}: node_tested is {got!r}"


# the literal tables (the cells are (kind, chart); a formless energy cell is (M, I) for a measure and (F, D) for a function)
_SN = {  # label -> (flux, source, importance, response)
    "angular": ((M, D), (M, D), (F, D), (F, D)),
    "energy": ((M, I), (M, I), (F, D), (F, D)),
    "spatial": ((M, D), (M, I), (F, D), (F, I)),
}
_DM_BULK = {"energy": ((M, I), (M, I), (F, D), (F, D)), "spatial": ((M, D), (M, I), (F, D), (F, I))}
_DM_TRACE = {
    "angular": ((M, I), (M, I), (F, D), (F, D)),
    "energy": ((M, I), (M, I), (F, D), (F, D)),
    "spatial": ((M, D), (M, I), (F, D), (F, I)),
}
_HP = _DM_BULK
_ROLES = ("flux", "source", "importance", "response")


def _leaf_tables(hub: str):
    """``[(leaf name, table, accessor of the leaf from a full space)]``."""
    if hub == "sn":
        return [("bulk", _SN, ("bulk",)), ("trace/xmin", _SN, ("trace", Face(0, -1))), ("trace/xmax", _SN, ("trace", Face(0, +1)))]
    if hub == "dm":
        return [("bulk", _DM_BULK, ("bulk",)), ("trace/xmin", _DM_TRACE, ("trace", Face(0, -1))), ("trace/xmax", _DM_TRACE, ("trace", Face(0, +1)))]
    return [("space", _HP, ())]


@pytest.mark.verifies("spaces-production-pair")
@pytest.mark.parametrize("hub", HUBS)
def test_the_cells_of_the_four_spaces(hub: str) -> None:
    from orpheus.numerics.factor import FormlessVariance, Variance

    four = _hub(hub).four_spaces
    n = 0
    for name, table, path in _leaf_tables(hub):
        for r, role in enumerate(_ROLES):
            space = getattr(four, role)
            leaf = space.leaf(*path) if path else space
            for label, row in table.items():
                f = leaf.factor(label)
                assert _cell(leaf, label) == row[r], f"{hub} {name} {role} {label}: cell {_cell(leaf, label)} against the literal {row[r]}"
                want_type = FormlessVariance if label == "energy" else Variance
                assert isinstance(f.variance, want_type), f"{hub} {name} {role} {label}: variance is a {type(f.variance).__name__}"
                n += 1
    assert n == {"sn": 36, "dm": 32, "hp": 8}[hub], f"{hub}: {n} cells read"


@pytest.mark.verifies("spaces-production-pair")
@pytest.mark.parametrize("hub", HUBS)
def test_the_test_space_is_the_dual_riesz_of_the_integrated_labels(hub: str) -> None:
    pair = _hub(hub).four_spaces.pair
    Vd = pair.trial.dual()
    L = {lab for leaf in fx.leaves(Vd) for lab in leaf.formed_labels if _cell(leaf, lab)[1] == I}
    assert pair.test == Vd.riesz(on=L), f"{hub}: the test is not trial.dual().riesz(on={sorted(L)})"


def _laws(trial, nt, pair):
    n = 0
    for t, r in zip(fx.leaves(trial), fx.leaves(pair.residual_space)):
        for lab in t.labels:
            node_tested_and_formed = lab in nt and lab in t.formed_labels
            want = (M, D) if node_tested_and_formed else (M, I)
            assert _cell(r, lab) == want, f"label {lab}: the residual cell is {_cell(r, lab)}, the law says {want}"
            n += 1
    return n


@pytest.mark.verifies("spaces-production-pair")
@pytest.mark.parametrize("which", ["slab_dd_p1", "slab_ld_p1", "sphere_dd", "2d_dd_p1", "2d_ld", "dm", "hp"])
def test_the_law_of_the_residuals_chart(which: str) -> None:
    import warnings

    from tests.gates.cross_method import _source_chart_cases as cc

    if which == "dm":
        hub = fx.dm()
    elif which == "hp":
        hub = fx.hp()
    else:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            hub = cc.problems()[which]()
    pair = hub.four_spaces.pair
    assert _laws(pair.trial, pair.node_tested, pair) > 0
    for t, te in zip(fx.leaves(pair.trial), fx.leaves(pair.test)):
        for lab in t.labels:
            assert _cell(te, lab) == (F, D), f"{which} {lab}: the test cell is {_cell(te, lab)}, the verb fixes (FUNCTION, DENSITY)"


def _census(text_by_file: dict[str, str]) -> list[tuple[str, int]]:
    """Calls ``<x>.dual(...).riesz(...)``: a call of ``riesz`` whose receiver is a call of ``dual``."""
    hits = []
    for name, text in text_by_file.items():
        for n in ast.walk(ast.parse(text)):
            if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and n.func.attr == "riesz":
                r = n.func.value
                if isinstance(r, ast.Call) and isinstance(r.func, ast.Attribute) and r.func.attr == "dual":
                    hits.append((name, n.lineno))
    return hits


def test_the_hand_derivation_occurs_once_in_production() -> None:
    root = sp.ORPHEUS
    texts = {str(p.relative_to(root)): p.read_text() for p in sorted(root.rglob("*.py"))}
    assert len(texts) > 100, "the census ranges over the orpheus tree"
    real = _census(texts)
    trial_test = "numerics/trial_test.py"
    control = _census({trial_test: sp.with_function_appended(texts[trial_test], "def _planted(v):\n    return v.dual().riesz(on=())")})
    base = [h for h in real if h[0] == trial_test]
    assert len(control) == len(base) + 1, f"the positive control reads {len(control)} on the copy, {len(base)} on the file"
    assert len(real) == 2 and {h[0] for h in real} == {trial_test}, f"the census reads {real}"


def _trial_test_calls(text_by_file: dict[str, str]) -> tuple[list[tuple[str, int]], list[tuple[str, int]]]:
    """The calls of the constructor ``TrialTest(...)`` and of the derived door ``TrialTest.nodal(...)``, as ``(file, line)``."""
    ctor, nodal = [], []
    for name, text in text_by_file.items():
        for n in ast.walk(ast.parse(text)):
            if not isinstance(n, ast.Call):
                continue
            f = n.func
            if isinstance(f, ast.Name) and f.id == "TrialTest":
                ctor.append((name, n.lineno))
            if isinstance(f, ast.Attribute) and f.attr == "nodal" and isinstance(f.value, ast.Name) and f.value.id == "TrialTest":
                nodal.append((name, n.lineno))
    return ctor, nodal


def test_production_builds_its_three_pairs_through_the_derived_door() -> None:
    root = sp.ORPHEUS
    texts = {str(p.relative_to(root)): p.read_text() for p in sorted(root.rglob("*.py"))}
    assert len(texts) > 100, "the census ranges over the orpheus tree"
    ctor, nodal = _trial_test_calls(texts)
    planted = dict(texts, **{"sn/problem.py": sp.with_function_appended(texts["sn/problem.py"], "def _planted(t):\n    return TrialTest(t, t.functions(), frozenset())\n\ndef _planted2(t):\n    return TrialTest.nodal(t, frozenset())")})
    p_ctor, p_nodal = _trial_test_calls(planted)
    assert len(p_ctor) == len(ctor) + 1 and len(p_nodal) == len(nodal) + 1, "control: a planted constructor call and a planted derived-door call are counted"
    assert ctor == [] and sorted(f for f, _ in nodal) == ["diffusion/augmented_mesh.py", "homogeneous/solver.py", "sn/problem.py"], f"production reads constructor calls {ctor} and derived-door calls {nodal}"
