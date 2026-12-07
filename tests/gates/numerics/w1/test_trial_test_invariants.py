r"""G08d: the four invariants of the pair, each with a row that reddens when its check is removed, and the equality contract (N08 spec 7.9; rulings R10, R20, R24).

``test_each_invariant_reddens_when_removed`` has nine rows, one per defect, each a pair with exactly that defect (a ``ValueError`` matching the fragment) and, as control, the same pair with the defect removed
(it constructs): (1) four rows of ``trial and test are not the same sum of the same labels``: a tensor trial with a sum test; a sum trial with a tensor test; two sums with other summand labels; a nested sum
against a tensor at one summand; (2) two rows of ``trial and test leaves carry different labels``, on a flat pair and inside a nested sum; (3) two rows of ``trial and test kinds must be opposite``, on a flat pair
and on one summand of a nested sum; (4) ``node_tested names no label of the pair``.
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
from tests.gates.numerics.w1._pair_probe import fn3, nested, trial3, two

pytestmark = pytest.mark.foundation


def pair_class() -> Any:
    """The class under test: the one name the proof-of-teeth battery re-points (R24); its import is read at call time, so the file collects on a tree without the module."""
    from orpheus.numerics.trial_test import TrialTest

    return TrialTest


ONE = "trial and test are not the same sum of the same labels"
TWO = "trial and test leaves carry different labels"
THREE = "trial and test kinds must be opposite"
FOUR = "node_tested names no label of the pair"
NONE: frozenset[str] = frozenset()


def _short(space: TensorSpace) -> TensorSpace:
    """The test without its last slot: its leaf labels differ from the trial's."""
    return TensorSpace.of_axes(*space.factors[:2])


def _rows() -> dict[str, tuple[str, Callable[[], tuple[Any, Any, frozenset[str]]], Callable[[], tuple[Any, Any, frozenset[str]]]]]:
    trial, test = trial3(), fn3()
    return {
        "1 tensor trial, sum test": (ONE, lambda: (trial, two(test), NONE), lambda: (trial, test, NONE)),
        "1 sum trial, tensor test": (ONE, lambda: (two(trial), test, NONE), lambda: (two(trial), two(test), NONE)),
        "1 other summand labels": (ONE, lambda: (two(trial), DirectSumSpace.of_pairs((("a", test), ("c", test))), NONE), lambda: (two(trial), two(test), NONE)),
        "1 nested sum against a tensor at a summand": (ONE, lambda: (nested(trial), DirectSumSpace.of_pairs((("p", test),)), NONE), lambda: (nested(trial), nested(test), NONE)),
        "2 leaf labels differ": (TWO, lambda: (trial, _short(test), NONE), lambda: (trial, test, NONE)),
        "2 leaf labels differ in a nested sum": (TWO, lambda: (nested(trial), nested(_short(test)), NONE), lambda: (nested(trial), nested(test), NONE)),
        "3 kinds equal": (THREE, lambda: (trial, trial, NONE), lambda: (trial, test, NONE)),
        "3 kinds equal on one summand of a nested sum": (THREE, lambda: (nested(trial), DirectSumSpace.of_pairs((("p", DirectSumSpace.of_pairs((("a", test), ("b", trial)))),)), NONE),
                                                         lambda: (nested(trial), nested(test), NONE)),
        "4 a label of no space": (FOUR, lambda: (trial, test, frozenset({"ghost"})), lambda: (trial, test, frozenset({"angular"}))),
    }


@pytest.mark.parametrize("row", list(_rows()))
def test_each_invariant_reddens_when_removed(row: str) -> None:
    fragment, defect, control = _rows()[row]
    pair = pair_class()
    with pytest.raises(ValueError, match=re.escape(fragment)):
        pair(*defect())
    assert pair(*control()).residual_space is not None, "control: the pair with the defect removed constructs"


def test_a_node_label_on_a_formless_slot_is_riesz_s_refusal() -> None:
    with pytest.raises(ValueError, match=re.escape("riesz is not defined: ")):
        pair_class()(trial3(), fn3(), frozenset({"energy"}))


def test_equality_reads_the_three_data() -> None:
    pair = pair_class()
    one, again = pair(trial3(), fn3(), frozenset({"angular"})), pair(trial3(), fn3(), frozenset({"angular"}))
    assert one == again and hash(one) == hash(again), "pairs built from equal data are equal and hash equal"
    assert one != pair(trial3(), fn3(), NONE), "pairs differing in node_tested alone are unequal"
