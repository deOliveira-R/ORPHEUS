r"""G11g, ``ast`` half (N11a, spec 7.12; rulings R23, R27, R35, R36, R38): the contraction has one body.

The one body is a single primitive on ADMITTED coordinates, ``float(np.sum(<values> * <coordinates>))``: ``Covector.evaluate`` calls it after its own admission and ``TensorSpace._pair(a, b)`` calls it on ``flat_on(a, all labels)`` and ``b`` with no re-admission;
``HilbertMetric.pairing`` retires. The refusal clauses are G11d's (R38). Both rows read source text only (``_source_probe``), with their positive control in the same test.

Rows: (i) no class of ``numerics/metric.py`` defines ``pairing`` (control: a ``def pairing`` appended to ``HilbertMetric`` of a copy reads red, and ``apply`` is found on the same class); (ii) over the four files ``space.py``, ``direct_sum.py``, ``metric.py`` and ``pairing.py`` of ``numerics/``
there is exactly one body ``np.sum(<a> * <b>)``, a function (neither ``evaluate`` nor ``_pair``) that both ``Covector.evaluate`` and ``TensorSpace._pair`` call; ``_pair`` calls ``flat_on`` and calls none of ``.apply(``, ``._walk(``, ``.pairing(``, ``.flat(``, ``.evaluate(`` (control: a copy of
``space.py`` whose ``_pair`` returns ``float(np.sum(self.apply_metric(a) * b))`` reads one body more). **What the count excludes (R35):** the 5 bodies outside the four files at the tip (``posing.py:56``, ``kernel_projection_gauge.py:325`` and ``:329``, ``quadrature/rules_sphere.py:536`` and ``:678``) are coordinate
sums or norms of hand weights and not the contraction of a space's form (the weighted-norm issue and #751 own them): the clause's population is the four files.

Reading at the base tip ``ce3dbc998``: (i) red by value (``HilbertMetric`` defines ``pairing``, ``metric.py:430``); (ii) red by value (2 bodies in the four files, ``space.py:204`` and ``metric.py:437``; ``_pair`` calls ``self._whole_metric.pairing``). Exact on any host (text).


Recorded run at the base tip (``python -O -m pytest``, the nine files together, ``scratch/ontology/w1/open/N11/gates/run_tip.log``): this file 2 rows, 2 red (2 by AssertionError (pairing is defined; 2 bodies)), 0 green (the witnesses listed above)."""

from __future__ import annotations

import ast

import pytest

from tests.gates.numerics.w1 import _source_probe as sp

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/numerics/w1/test_one_spelling_of_the_contraction.py")]

FOUR = ("numerics/space.py", "numerics/direct_sum.py", "numerics/metric.py", "numerics/pairing.py")
FORBIDDEN = ("apply", "_walk", "pairing", "flat", "evaluate")


def _classes_defining(text: str, name: str) -> list[str]:
    return [c.name for c in ast.walk(sp.parse(text)) if isinstance(c, ast.ClassDef) and sp.defines(c, name)]


@pytest.mark.verifies("spaces-contraction-one-body")
def test_no_class_of_metric_defines_pairing() -> None:
    text = sp.read("numerics/metric.py")
    assert "HilbertMetric" in _classes_defining(text, "apply"), "control: the predicate does not find apply on HilbertMetric"
    tree = sp.parse(text)
    sp.klass(tree, "HilbertMetric").body.append(ast.parse("def pairing(self, a, b):\n    return 0.0").body[0])
    assert "HilbertMetric" in [c.name for c in ast.walk(tree) if isinstance(c, ast.ClassDef) and sp.defines(c, "pairing")], "control: a planted pairing is not found"
    assert _classes_defining(text, "pairing") == [], f"pairing is defined on {_classes_defining(text, 'pairing')}"


def _bodies(texts: dict[str, str]) -> list[tuple[str, str, int]]:
    return [(f, fn, line) for f, text in texts.items() for fn, line in sp.contraction_bodies(sp.parse(text))]


@pytest.mark.verifies("spaces-contraction-one-body")
def test_the_contraction_has_one_body_called_by_evaluate_and_pair() -> None:
    texts = {f: sp.read(f) for f in FOUR}
    real = _bodies(texts)
    space = texts["numerics/space.py"]
    planted = dict(texts)
    planted["numerics/space.py"] = sp.with_method_replaced(space, "TensorSpace", "_pair", "return float(np.sum(self.apply_metric(a) * b))")
    assert len(_bodies(planted)) == len([b for b in real if not (b[0] == "numerics/space.py" and b[1] == "_pair")]) + 1, "control: a second body spelled in _pair is not counted"
    assert len(real) == 1, f"the four files hold {len(real)} bodies np.sum(a * b): {real}"
    home = real[0][1]
    assert home not in ("evaluate", "_pair"), f"the one body sits in {home}, not in a function both call"
    tree = sp.parse(space)
    evaluate = sp.method(sp.klass(tree, "Covector"), "evaluate")
    pair = sp.method(sp.klass(tree, "TensorSpace"), "_pair")
    assert home in sp.called_names(evaluate), f"Covector.evaluate does not call {home}"
    assert home in sp.called_names(pair), f"TensorSpace._pair does not call {home}"
    assert "flat_on" in sp.called_names(pair), "TensorSpace._pair does not call flat_on"
    bad = [a for a in FORBIDDEN if sp.calls_of(pair, a)]
    assert not bad, f"TensorSpace._pair calls {bad}"
