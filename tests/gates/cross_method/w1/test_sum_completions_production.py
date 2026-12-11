r"""G11f, production half (N11a, spec 7.12; rulings R37, R42, R39): the sum arm on ``sn.full_field_space`` and ``dm.full_field_space``.

Fixtures (``_n11_fixtures``): the flux sums of the SN slab ``slab_dd_p1`` (bulk, trace ``xmin``, trace ``xmax``; 192 coordinates) and of the diffusion slab. Rows: (v) the sum's ``apply_metric`` equals the hand outer product of the formed factors'
diagonals per summand within ``2 k eps`` (the diagonals are written from the quadrature weights, the cell volumes and the face cosine form and area of the fixture, never from a metric of a space) and is bytewise the per-summand
``apply_metric`` (the sum's body is today's); (vi) the completion keeps the carrier (``is``) and mints the element class of the carrier (``zero()`` of the completion is the class of ``zero()`` of the sum, where a carrier-less sum raises); (vii) a carrier mints on the space it is handed (R51): on each production sum the completion ``W`` (each of ``completed(on=energy)``, ``euclidean()``, ``counting()``, a space that differs from the sum) mints members of ``W`` (``W.member(c).space == W``) and its door ``W.coordinates_of`` refuses the sum's own member (``is not a member of``), with the admitted leg beside the refused one (the member of ``W`` is admitted and reads its coordinates back).

Reading at the base tip ``ce3dbc998``: (v) green on both sums (witnesses of a body kept: R37); (vi) red by ``AttributeError`` (a sum has no ``euclidean``, ``counting`` or ``completed``).


Recorded run at the base tip (``python -O -m pytest``, the nine files together, ``scratch/ontology/w1/open/N11/gates/run_tip.log``): this file 4 rows, 2 red (2 by AttributeError (completed on a sum)), 2 green (the witnesses listed above)."""

from __future__ import annotations

import re

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _n11_fixtures as fx

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/numerics/w1/test_sum_completions.py")]


@pytest.mark.parametrize("name", fx.SUM_NAMES)
def test_the_sums_apply_metric_is_the_hand_product_and_the_summandwise_body(name: str) -> None:
    S = fx.space(name)
    diag, k = fx.hand(name)
    for x in fx.draws(S):
        got = np.asarray(S.apply_metric(x))
        ok, worst = fx.within(got, diag * x, 2 * k * fx.EPS)
        assert ok, f"{name}: apply_metric beyond 2 k eps of the hand outer product (worst ratio {worst:.3g})"
        parts = S.unpack(x)
        summandwise = np.asarray(S.pack({label: _apply(s, parts[label]) for label, s in S.summands}))
        assert got.tobytes() == summandwise.tobytes(), f"{name}: the sum's apply_metric is not the per-summand one"


def _apply(s, part):
    if fx.is_sum(s):
        sub = s.unpack(part)
        return s.pack({label: _apply(t, sub[label]) for label, t in s.summands})
    return s.apply_metric(part)


@pytest.mark.parametrize("name", fx.SUM_NAMES)
def test_the_completion_keeps_the_carrier_and_mints_its_class(name: str) -> None:
    V = fx.space(name)
    assert V.has_zero, f"{name}: the production sum mints no element"
    want = type(V.zero())
    for what, W in (("completed(on=energy)", V.completed(on=("energy",))), ("euclidean()", V.euclidean()), ("counting()", V.counting())):
        assert W.carrier is V.carrier, f"{name} {what}: the carrier is not kept"
        assert type(W.zero()) is want, f"{name} {what}: zero() is a {type(W.zero()).__name__}, the sum's is {want.__name__}"


@pytest.mark.parametrize("name", fx.SUM_NAMES)
def test_the_completion_mints_its_own_members_and_refuses_the_sums(name: str) -> None:
    V = fx.space(name)
    c = fx.draws(V, 1)[0]
    x = V.member(c)
    assert x.space == V, f"{name}: the sum's own member is minted on the sum"
    for what, W in (("completed(on=energy)", V.completed(on=("energy",))), ("euclidean()", V.euclidean()), ("counting()", V.counting())):
        assert W != V, f"{name} {what}: the completion is the sum itself, so no refusal can be read"
        mine = W.member(c)
        assert mine.space == W, f"{name} {what}: the completion mints a member of {mine.space.name!r}, not of itself"
        assert np.array_equal(np.asarray(W.coordinates_of(mine)).reshape(-1), np.asarray(c).reshape(-1)), f"{name} {what}: its own member is not read back"
        with pytest.raises(ValueError, match=re.escape("is not a member of")):
            W.coordinates_of(x)


@pytest.mark.parametrize("name", fx.SUM_NAMES + fx.BULK_NAMES)
def test_a_completion_is_its_own_completion(name: str) -> None:
    """``V.euclidean().euclidean() is V.euclidean()`` on the production sums and the production bulk spaces (the memo law: a completion has no formless slot left, so its completion is itself; a sum of unchanged summands is itself)."""
    V = fx.space(name)
    E = V.euclidean()
    assert E.euclidean() is E, f"{name}: the completion's completion is another object"
    assert V.euclidean() is E, f"{name}: the completion is not memoised"
