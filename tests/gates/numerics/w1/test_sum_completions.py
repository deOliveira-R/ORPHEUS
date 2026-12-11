r"""G11f, numerics half (N11a, spec 7.12; rulings R30, R37, R42, R44, R45): the sum arm is complete.

The verbs that TAKE labels (``flat_on``, ``sharp_on``, ``dual(on=)``, ``riesz(on=)``, ``completed(on=)``) are realised on ``DirectSumSpace`` per summand through ONE spelling of the label rule ``labels & s.factor_labels()``; the verbs that take
NO labels (``apply_metric``, ``apply_inverse_metric``, ``euclidean``, ``counting``, ``functions``) are summand-wise. No ``formed_labels`` is minted on a sum. The completion keeps the carrier (R42).

Fixtures (hand sums of ``_pair_probe``, no production module): ``two(trial3())``, ``nested(trial3())``, the MIXED sum ``DirectSumSpace.of_pairs((("a", trial3()), ("b", trial3().euclidean())))`` whose label ``energy`` is formless in ``a`` and
formed in ``b``, a hand tensor space and a hand sum that carry a non-default carrier (toy ``Member`` and ``Covector`` subclasses of ``test_carrier_protocol``). Hand weights: angular ``(0.7, 1.3, 0.45, 2.1)`` and spatial ``(1.1, 0.35, 2.7)`` of the
fixture, one on a completed or formless energy slot, one flat chart per summand in label order.

Rows: (i) the mixed sum runs the five label-free verbs and equals the per-summand results; ``formed_labels`` is no attribute of the sum (a witness); (ii) ``completed(on=L)``, ``euclidean()`` and ``counting()`` equal the hand ``of_pairs`` of the
summands' own completions, and ``euclidean()`` is cached; (iii) ``sharp_on`` equals the hand per-summand divide within ``2 k eps`` (positive draws) and ``flat_on`` then ``sharp_on`` returns ``x`` within ``2 k eps``; (iv) ``ast`` over ``numerics/direct_sum.py``:
exactly one spelling of the per-summand rule, called (or held) by ``flat_on``, ``sharp_on``, ``completed`` and ``_flip``, with positive controls (a spelling appended reads one more; the operands swapped still reads one); (v) the sum's
``apply_metric`` is the hand outer product of the formed factors' diagonals within ``2 k eps`` and bytewise the per-summand ``apply_metric`` (today's body); (vi) the completions keep the carrier on both arms and mint an element of the class the carrier names.

Reading at the base tip ``ce3dbc998``: green (witnesses): the absence of ``formed_labels`` (i), the mixed sum's summand-wise ``apply_metric`` (i), the sum's ``apply_metric`` rows (v) and the tensor arm of (vi); red by ``AttributeError`` naming ``sharp_on``, ``completed``, ``euclidean``, ``counting`` or ``functions`` for every other behavioural row, and (iv) red by value (2 spellings against 1).

Recorded run at the base tip (``python -O -m pytest``, the nine files together, ``scratch/ontology/w1/open/N11/gates/run_tip.log``): this file 29 rows, 23 red (22 by AttributeError (sharp_on, completed, euclidean, counting, functions on the sum) and 1 by AssertionError (the label rule is spelled 2 times)), 6 green (the witnesses listed above). Green rows 7.12 does not name (findings): the 2 mixed-sum ``apply_metric`` rows of (i)."""

from __future__ import annotations

import numpy as np
import pytest

from orpheus.numerics.direct_sum import DirectSumSpace
from orpheus.numerics.space import CarrierSpec, TensorSpace
from tests.gates.numerics.w1 import _pair_probe as pp
from tests.gates.numerics.w1 import _source_probe as sp
from tests.gates.numerics.w1._pair_probe import nested, trial3, two
from tests.gates.numerics.w1.test_carrier_protocol import _toy_member_classes

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/numerics/w1/test_direct_sum.py")]

EPS = float(np.finfo(float).eps)
WA = np.array([0.7, 1.3, 0.45, 2.1])
WS = np.array([1.1, 0.35, 2.7])
WEIGHT = {"angular": WA[:, None, None] * np.ones((1, 3, 1)), "spatial": np.ones((1, 3, 1)) * WS[None, None, :]}


def _mixed() -> DirectSumSpace:
    return DirectSumSpace.of_pairs((("a", trial3()), ("b", trial3().euclidean())))


SUMS = {"two": lambda: two(trial3()), "nested": lambda: nested(trial3()), "mixed": _mixed}
NAMES = list(SUMS)


def _leaves(V):
    return [leaf for _, s in V.summands for leaf in _leaves(s)] if isinstance(V, DirectSumSpace) else [V]


def _formed_diag(leaf, labels=None):
    """The hand diagonal of the formed factors of a ``trial3()``-shaped leaf restricted to ``labels`` (all formed ones by default), and the number ``k`` of factors it multiplies."""
    use = [l for l in ("angular", "spatial") if (labels is None or l in labels) and l in leaf.formed_labels]
    d = np.ones((4, 3, 3))
    for l in use:
        d = d * WEIGHT[l]
    return d, len(use)


def _draw(V, seed=3):
    return 0.5 + np.random.default_rng(seed).random(tuple(V.shape))


def _summand_results(S, verb):
    return [(label, getattr(s, verb)()) for label, s in S.summands]


@pytest.mark.parametrize("verb", ["euclidean", "counting", "functions"])
def test_the_mixed_sum_realises_the_label_free_verbs_summand_wise(verb: str) -> None:
    S = _mixed()
    want = DirectSumSpace.of_pairs(tuple(_summand_results(S, verb)))
    assert getattr(S, verb)() == want, f"mixed sum: {verb}() is not the sum of the summands' {verb}()"


@pytest.mark.parametrize("verb", ["apply_metric", "apply_inverse_metric"])
def test_the_mixed_sum_applies_its_metric_summand_wise(verb: str) -> None:
    S = _mixed()
    x = _draw(S)
    parts = S.unpack(x)
    want = S.pack({label: getattr(s, verb)(parts[label]) for label, s in S.summands})
    assert getattr(S, verb)(x).tobytes() == np.asarray(want).tobytes(), f"mixed sum: {verb} differs from the per-summand results"


def test_no_formed_labels_is_minted_on_a_sum() -> None:
    """A witness (green today): formedness is a leaf's property, and a mixed sum is constructible, so a sum-level set would hand a formless label to a summand (R30)."""
    S = _mixed()
    mixed = [l for l in S.factor_labels() if any(l in s.labels and l not in s.formed_labels for _, s in S.summands) and any(l in s.formed_labels for _, s in S.summands)]
    assert mixed == ["energy"], "the fixture is not the mixed sum (energy formless in a, formed in b)"
    assert not hasattr(DirectSumSpace, "formed_labels") and not hasattr(S, "formed_labels"), "a formed_labels was minted on the sum"


def _hand_completion(S, L):
    return DirectSumSpace.of_pairs(tuple((label, s.completed(on=frozenset(L) & s.factor_labels())) for label, s in S.summands))


@pytest.mark.verifies("spaces-sum-completion")
@pytest.mark.parametrize("name", NAMES)
@pytest.mark.parametrize("L", [("energy",), ("angular", "spatial"), ("angular", "energy", "spatial")])
def test_completed_is_the_sum_of_the_summands_completions(name: str, L: tuple[str, ...]) -> None:
    S = SUMS[name]()
    assert S.completed(on=L) == _hand_completion(S, L), f"{name}: completed(on={L}) is not the sum of the summands' own completions"


@pytest.mark.verifies("spaces-sum-completion")
@pytest.mark.parametrize("name", NAMES)
def test_euclidean_and_counting_are_the_summands_and_euclidean_is_cached(name: str) -> None:
    S = SUMS[name]()
    assert S.euclidean() == DirectSumSpace.of_pairs(tuple((l, s.euclidean()) for l, s in S.summands)), f"{name}: euclidean()"
    assert S.counting() == DirectSumSpace.of_pairs(tuple((l, s.counting()) for l, s in S.summands)), f"{name}: counting()"
    assert S.euclidean() is S.euclidean(), f"{name}: euclidean() is not cached"
    assert all(not leaf.formed_labels or "energy" in leaf.euclidean().formed_labels for leaf in _leaves(S)), "every leaf's completion has a formed energy slot"


@pytest.mark.parametrize("name", ["two", "nested"])
@pytest.mark.parametrize("L", [("angular",), ("spatial",), ("angular", "spatial")])
def test_sharp_on_is_the_per_summand_divide_and_inverts_flat_on(name: str, L: tuple[str, ...]) -> None:
    S = SUMS[name]()
    x = _draw(S)
    got = S.sharp_on(x, L)
    parts = S.unpack(x)
    want = S.pack({label: parts[label] / _formed_diag(s, set(L))[0] for label, s in S.summands} if name == "two" else {"p": S.summand("p").pack({l: S.summand("p").unpack(parts["p"])[l] / _formed_diag(s, set(L))[0] for l, s in S.summand("p").summands})})
    k = len(L)
    err = np.abs(np.asarray(got) - np.asarray(want))
    assert np.all(err <= 2 * k * EPS * np.abs(np.asarray(want))), f"{name} {L}: sharp_on beyond 2 k eps of the hand divide, worst {np.max(err / np.abs(want)):.3e}"
    back = np.asarray(S.sharp_on(S.flat_on(x, L), L))
    assert np.all(np.abs(back - x) <= 2 * k * EPS * np.abs(x)), f"{name} {L}: flat_on then sharp_on does not return x within 2 k eps"


def test_the_label_rule_has_one_spelling_and_four_users() -> None:
    text = sp.read("numerics/direct_sum.py")
    tree = sp.parse(text)
    # the positive controls come first: a spelling appended reads one more; the operands swapped still read one (either order is counted)
    real = sp.label_rule_spellings(tree)
    assert sp.label_rule_spellings(sp.parse(sp.with_function_appended(text, "def _planted(held, s):\n    return held & s.factor_labels()"))) == real + 1, "control: an appended spelling is not counted"
    assert sp.label_rule_spellings(sp.parse("def f(held, s):\n    return s.factor_labels() & held")) == 1 and sp.label_rule_spellings(sp.parse("def f(held, s):\n    return held & s.factor_labels()")) == 1, "control: an operand order is missed"
    assert real == 1, f"the per-summand label rule is spelled {real} times in direct_sum.py, expected 1"
    cls = sp.klass(tree, "DirectSumSpace")
    import ast

    defs = [fn for fn in ast.walk(tree) if isinstance(fn, ast.FunctionDef)]
    holders = [fn for fn in defs if sp.label_rule_spellings(fn) == 1 and not any(inner is not fn and sp.label_rule_spellings(inner) == 1 for inner in defs if inner in list(ast.walk(fn)))]
    assert len(holders) == 1, f"the one spelling sits in {len(holders)} functions"
    home = holders[0].name
    for user in ("flat_on", "sharp_on", "completed", "_flip"):
        fn = sp.method(cls, user)
        assert user == home or home in sp.called_names(fn), f"{user} does not serve itself from the one spelling ({home})"


@pytest.mark.parametrize("name", ["two", "nested"])
def test_the_sums_apply_metric_is_the_hand_outer_product_and_the_summand_wise_body(name: str) -> None:
    S = SUMS[name]()
    x = _draw(S)
    got = np.asarray(S.apply_metric(x))
    parts = S.unpack(x)
    if name == "two":
        hand = np.concatenate([(parts[label].reshape(4, 3, 3) * _formed_diag(s)[0]).reshape(-1) for label, s in S.summands])
        ks = 2
    else:
        inner = S.summand("p")
        hand = np.concatenate([(inner.unpack(parts["p"])[l].reshape(4, 3, 3) * _formed_diag(s)[0]).reshape(-1) for l, s in inner.summands])
        ks = 2
    assert np.all(np.abs(got - hand) <= 2 * ks * EPS * np.abs(hand)), f"{name}: apply_metric beyond 2 k eps of the hand outer product"
    summandwise = np.asarray(S.pack({label: s.apply_metric(parts[label]) for label, s in S.summands}))
    assert got.tobytes() == summandwise.tobytes(), f"{name}: the sum's apply_metric is not the per-summand one"


def _carried():
    Primal, Dual = _toy_member_classes()
    spec = CarrierSpec(member=Primal, dual_member=Dual)
    A = trial3()
    tensor = TensorSpace(factors=A.factors, carrier=spec)
    summed = two(trial3()).with_carrier(spec)
    return Primal, {"tensor": tensor, "sum": summed}


@pytest.mark.verifies("spaces-sum-completion")
@pytest.mark.parametrize("arm", ["tensor", "sum"])
def test_the_completion_keeps_the_carrier_and_mints_its_class(arm: str) -> None:
    Primal, spaces = _carried()
    V = spaces[arm]
    for what, W in (("completed(on=energy)", V.completed(on=("energy",))), ("euclidean()", V.euclidean()), ("counting()", V.counting())):
        assert W.carrier is V.carrier, f"{arm} {what}: the carrier is not kept"
        minted = W.member(np.zeros(W.n_coordinates))
        assert type(minted) is Primal, f"{arm} {what}: a {type(minted).__name__} was minted, the carrier names {Primal.__name__}"
