r"""G08d: the three invariants of the pair and the spaces' parse of ``node_tested``, each with rows that redden when the check is removed, and the equality contract (N08 spec 7.9; rulings R10, R20, R24, R33, R36).

``test_each_invariant_reddens_when_removed`` has one row per defect, each a pair with exactly that defect (an exception matching the fragment) and, as control, the same pair with the defect removed (it constructs):
(1) five rows of ``trial and test are not the same sum of the same labels``: a tensor trial with a sum test; a sum trial with a tensor test; two sums with other summand labels; a nested sum against a tensor at one
summand; the test's summands in another order (R39: order is part of the tree); (2) five rows of ``trial and test leaves carry different labels``: a flat pair, inside a nested sum, test labels renamed at an equal count, a test
that holds a label the trial lacks, and the test's slots permuted (R39); (3) six rows of ``trial and test kinds must be opposite``: a flat pair, one summand of a nested sum, the defect on the FIRST of two summands, kinds equal on
the FIRST label only and on the LAST label only, and equal kinds in different charts on one label. That is 16 rows, and the invariants' marker is on them alone.
``test_an_unknown_label_is_the_spaces_refusal``: a label of no space is the space algebra's own ``KeyError`` (``unknown factor labels``). The pair has no raise of its own for it, and the row is a witness of the
refusal and not of the pair's call of the parse: the same refusal is raised whether the pair's constructor reaches it through the parse or ``riesz`` does, so no mutation of the pair's own code reddens it.
``test_node_tested_is_parsed_by_the_spaces`` (R33): a ``set``, a ``list`` and a ``tuple`` of the labels build pairs equal to the ``frozenset`` one and hashable; a ``str`` is ONE label (SQ69.5), also where the string is a label of one
letter. ``test_a_list_of_labels_is_stored_as_a_frozenset``: what the pair's own call of the parse adds is the normalisation of the stored value, so a pair built from a ``list`` stores a ``frozenset`` (by type) and equals the
pair built from the ``frozenset``; removing the pair's call of the parse reddens it. ``test_a_sum_of_different_label_sets_constructs`` (R36): the shape the diffusion bulk and trace have (summands holding different labels) with ``node_tested`` a label of the first summand only.
``test_a_node_label_on_a_formless_slot_is_riesz_s_refusal``: the pair adds no door in front of ``riesz``. ``test_equality_reads_the_three_data`` (R20): pairs built from equal data are ``==`` and hash equal; pairs
differing in ``node_tested`` alone are ``!=``.

Reading at the base tip ``3d61767f7``: all red, ``ModuleNotFoundError: No module named 'orpheus.numerics.trial_test'``. Exact on any host: raises and equalities of spaces.
"""

from __future__ import annotations

import re
from typing import Any, Callable

import pytest

from orpheus.numerics.direct_sum import DirectSumSpace
from orpheus.numerics.space import TensorSpace
from tests.gates.numerics.w1 import _pair_probe as pp
from tests.gates.numerics.w1._pair_probe import D, F, M, I, cell, fn3, nested, trial3, two

pytestmark = pytest.mark.foundation


ONE = "trial and test are not the same sum of the same labels"
TWO = "trial and test leaves carry different labels"
THREE = "trial and test kinds must be opposite"
UNKNOWN = "unknown factor labels ['ghost']"
NONE: frozenset[str] = frozenset()

Build = Callable[[], tuple[Any, Any, frozenset[str]]]


def _short(space: TensorSpace) -> TensorSpace:
    """The test without its last slot: its leaf labels differ from the trial's."""
    return TensorSpace.of_axes(*space.factors[:2])


def _renamed(kind: Any) -> TensorSpace:
    """The 3-label space of ``kind`` whose angular label is ``harmonic``: the same number of labels, one of them another name."""
    return pp.tensor(kind, (pp.diag_axis("harmonic", (0.7, 1.3, 0.45, 2.1)), pp.ENERGY, pp.SPATIAL))


def _rows() -> dict[str, tuple[type[Exception], str, Build, Build]]:
    trial, test = trial3(), fn3()
    return {
        "1 tensor trial, sum test": (ValueError, ONE, lambda: (trial, two(test), NONE), lambda: (trial, test, NONE)),
        "1 sum trial, tensor test": (ValueError, ONE, lambda: (two(trial), test, NONE), lambda: (two(trial), two(test), NONE)),
        "1 other summand labels": (ValueError, ONE, lambda: (two(trial), DirectSumSpace.of_pairs((("a", test), ("c", test))), NONE), lambda: (two(trial), two(test), NONE)),
        "1 nested sum against a tensor at a summand": (ValueError, ONE, lambda: (nested(trial), DirectSumSpace.of_pairs((("p", test),)), NONE), lambda: (nested(trial), nested(test), NONE)),
        "1 the test's summands in another order": (ValueError, ONE, lambda: (two(trial), DirectSumSpace.of_pairs((("b", test), ("a", test))), NONE), lambda: (two(trial), two(test), NONE)),
        "2 leaf labels differ": (ValueError, TWO, lambda: (trial, _short(test), NONE), lambda: (trial, test, NONE)),
        "2 leaf labels differ in a nested sum": (ValueError, TWO, lambda: (nested(trial), nested(_short(test)), NONE), lambda: (nested(trial), nested(test), NONE)),
        "2 test labels renamed at an equal count": (ValueError, TWO, lambda: (trial, _renamed(F), NONE), lambda: (trial, test, NONE)),
        "2 the test's slots permuted": (ValueError, TWO, lambda: (trial, TensorSpace.of_axes(*reversed(test.factors)), NONE), lambda: (trial, test, NONE)),
        "2 a test holding a label the trial lacks": (ValueError, TWO, lambda: (_short(trial), test, NONE), lambda: (_short(trial), _short(test), NONE)),
        "3 kinds equal": (ValueError, THREE, lambda: (trial, trial, NONE), lambda: (trial, test, NONE)),
        "3 kinds equal on one summand of a nested sum": (ValueError, THREE, lambda: (nested(trial), DirectSumSpace.of_pairs((("p", DirectSumSpace.of_pairs((("a", test), ("b", trial)))),)), NONE),
                                                         lambda: (nested(trial), nested(test), NONE)),
        "3 kinds equal on the first of two summands": (ValueError, THREE, lambda: (two(trial), DirectSumSpace.of_pairs((("a", trial), ("b", test))), NONE), lambda: (two(trial), two(test), NONE)),
        "3 kinds equal on the first label only": (ValueError, THREE, lambda: (trial, pp.with_kinds(test, {"angular": M}), NONE), lambda: (trial, test, NONE)),
        "3 kinds equal on the last label only": (ValueError, THREE, lambda: (trial, pp.with_kinds(test, {"spatial": M}), NONE), lambda: (trial, test, NONE)),
        "3 equal kinds in different charts on one label": (ValueError, THREE, lambda: (trial, pp.with_kinds(test, {"angular": M}, I), NONE), lambda: (trial, test, NONE)),
        }


@pytest.mark.verifies("spaces-trial-test-invariants")
@pytest.mark.parametrize("row", list(_rows()))
def test_each_invariant_reddens_when_removed(row: str) -> None:
    exception, fragment, defect, control = _rows()[row]
    pair = pp.pair_class()
    with pytest.raises(exception, match=re.escape(fragment)):
        pair(*defect())
    assert pair(*control()).residual_space is not None, "control: the pair with the defect removed constructs"


def test_an_unknown_label_is_the_spaces_refusal() -> None:
    """A witness of the space algebra's refusal, reached from the pair's constructor (the parse reaches it first; with the parse removed ``riesz`` raises the same error)."""
    with pytest.raises(KeyError, match=re.escape(UNKNOWN)):
        pp.pair_class()(trial3(), fn3(), frozenset({"ghost"}))


def test_a_list_of_labels_is_stored_as_a_frozenset() -> None:
    """The pair's own call of the parse normalises the stored value: a ``list`` of labels is stored as a ``frozenset`` and the pair equals the one built from the ``frozenset``."""
    pair = pp.pair_class()
    labels = ["angular", "spatial"]
    got, want = pair(trial3(), fn3(), labels), pair(trial3(), fn3(), frozenset(labels))
    assert type(got.node_tested) is frozenset, "the stored node_tested is a frozenset, not the list it was given"
    assert got.node_tested == frozenset(labels) and got == want, "the pair built from the list equals the pair built from the frozenset"


def test_node_tested_is_parsed_by_the_spaces() -> None:
    pair = pp.pair_class()
    labels = ("angular", "spatial")
    want = pair(trial3(), fn3(), frozenset(labels))
    for spelling in (set(labels), list(labels), tuple(labels)):
        got = pair(trial3(), fn3(), spelling)
        assert got == want and hash(got) == hash(want) and got.node_tested == frozenset(labels), f"a {type(spelling).__name__} of the labels does not build the frozenset's pair"
    one = pp.diag_axis("x", (0.5, 1.0))
    for text, trial, test in (("angular", trial3(), fn3()), ("x", pp.tensor(M, (one,)), pp.tensor(F, (one,)))):
        assert pair(trial, test, text) == pair(trial, test, {text}), f"a bare string is one label (SQ69.5): {text!r}"


@pytest.mark.verifies("spaces-trial-test-derived")
def test_a_sum_of_different_label_sets_constructs() -> None:
    """The diffusion bulk and trace hold different labels; ``node_tested`` names a label of the first summand only."""
    with_angular, without = pp.tensor(M, pp.AXES3), pp.tensor(M, (pp.ENERGY, pp.SPATIAL))
    trial = DirectSumSpace.of_pairs((("t", with_angular), ("b", without)))
    test = DirectSumSpace.of_pairs((("t", pp.tensor(F, pp.AXES3)), ("b", pp.tensor(F, (pp.ENERGY, pp.SPATIAL)))))
    pair = pp.pair_class()(trial, test, frozenset({"angular"}))
    assert cell(pair.residual_space.summand("t"), "angular") == (M, D), "the node-tested label is flipped back where the summand holds it"
    assert cell(pair.residual_space.summand("b"), "spatial") == (M, I), "the summand without the label is derived with no node-tested label"


def test_a_node_label_on_a_formless_slot_is_riesz_s_refusal() -> None:
    with pytest.raises(ValueError, match=re.escape("riesz is not defined: ")):
        pp.pair_class()(trial3(), fn3(), frozenset({"energy"}))


def test_equality_reads_the_three_data() -> None:
    pair = pp.pair_class()
    one, again = pair(trial3(), fn3(), frozenset({"angular"})), pair(trial3(), fn3(), frozenset({"angular"}))
    assert one == again and hash(one) == hash(again), "pairs built from equal data are equal and hash equal"
    assert one != pair(trial3(), fn3(), NONE), "pairs differing in node_tested alone are unequal"
