r"""G11g, production half (N11a, spec 7.12; rulings R23, R27, R36, R41): on a completed space the inner product is the contraction of ``flat`` with ``evaluate``, one body, and the sum's ``_pair`` is the left-to-right accumulation of its summands' pairings.

Fixtures (``_n11_fixtures``): the three production bulk spaces completed (``V.euclidean()``: ``sn.bulk``, ``dm.bulk``, ``hp``) and ``dm.full_field_space.euclidean()``; 5 seeded POSITIVE pairs each (a sum of ``n`` positive terms obeys ``2 (n + k) eps``); the hand sum
``sum(w a b)`` with the quadrature weights, cell volumes and the face form of the fixture and counting energy (``_n11_fixtures.hand``). The admission counts of the face rows (R36, R41) are those rows' own assertion, on the completion.

Rows: (iii) ``E.inner_product(a, b)`` is bytewise ``E.flat(a).evaluate(b)`` (one body, two calls) and agrees with the hand sum within ``2 (n + k) eps``; (iv) ``ast`` finds the ``total +=`` loop of ``DirectSumSpace._pair`` and
``Es.inner_product(x, y)`` of ``dm.full_field_space.euclidean()`` equals the left-to-right sum of the summands' ``inner_product`` bytewise and the hand sum within ``2 (n + k) eps``.

Reading at the base tip ``ce3dbc998``: (iii) green (a witness of a bit-preserving re-point: 15 of 15); (iv) the ``ast`` leg green and the value leg red by ``AttributeError`` (``DirectSumSpace`` has no ``euclidean`` until commit 1; 7.12 calls (iv) green today, which holds for the loop and not for the
completed sum, see the report's ``NEEDS``).


Recorded run at the base tip (``python -O -m pytest``, the nine files together, ``scratch/ontology/w1/open/N11/gates/run_tip.log``): this file 5 rows, 1 red (1 by AttributeError (euclidean on a sum)), 4 green (the witnesses listed above)."""

from __future__ import annotations

import ast

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _n11_fixtures as fx
from tests.gates.numerics.w1 import _source_probe as sp

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/numerics/w1/test_one_contraction_body.py")]


def _close(got: float, want: float, n: int, k: int) -> bool:
    return abs(got - want) <= 2 * (n + k) * fx.EPS * abs(want)


@pytest.mark.verifies("spaces-contraction-one-body")
@pytest.mark.parametrize("name", fx.BULK_NAMES)
def test_inner_product_is_flat_then_evaluate_and_the_hand_sum(name: str) -> None:
    E = fx.space(name).euclidean()
    w, k = fx.hand(name)
    xs, ys = fx.draws(E, 5, 21), fx.draws(E, 5, 22)
    for a, b in zip(xs, ys):
        ip = E.inner_product(a, b)
        assert np.array(ip).tobytes() == np.array(float(E.flat(a).evaluate(b))).tobytes(), f"{name}: inner_product is not flat(a).evaluate(b)"
        assert _close(float(ip), float(np.sum(w * a.reshape(-1) * b.reshape(-1))), a.size, int(k.max())), f"{name}: inner_product is not the hand sum within 2 (n + k) eps"


def test_the_sums_pair_is_a_left_to_right_loop() -> None:
    cls = sp.klass(sp.parse(sp.read("numerics/direct_sum.py")), "DirectSumSpace")
    pair = sp.method(cls, "_pair")
    loops = [n for n in ast.walk(pair) if isinstance(n, ast.For) and any(isinstance(m, ast.AugAssign) and isinstance(m.op, ast.Add) for m in ast.walk(n))]
    assert len(loops) == 1, f"DirectSumSpace._pair has {len(loops)} accumulating loops (total +=), expected 1"
    flat = ast.parse("def _pair(self, a, b):\n    return float(sum(1 for _ in a))").body[0]
    assert not [n for n in ast.walk(flat) if isinstance(n, ast.For) and any(isinstance(m, ast.AugAssign) for m in ast.walk(n))], "control: a loop-free body reads as a loop"


def test_the_sums_inner_product_is_the_left_to_right_sum_of_its_summands() -> None:
    S = fx.space("dm.full")
    E = S.euclidean()
    w, k = fx.hand("dm.full")
    for x, y in zip(fx.draws(E, 5, 31), fx.draws(E, 5, 32)):
        xp, yp = E.unpack(x), E.unpack(y)
        total = 0.0
        for label, s in E.summands:
            total += s.inner_product(xp[label], yp[label])
        got = E.inner_product(x, y)
        assert np.array(got).tobytes() == np.array(total).tobytes(), "the sum's inner_product is not the left-to-right sum of its summands' inner products"
        assert _close(float(got), float(np.sum(w * x * y)), x.size, int(k.max())), "the sum's inner_product is not the hand sum within 2 (n + k) eps"
