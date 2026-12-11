r"""G09a (row 10 of 7.10): ``DirectSumSpace.flat_on(x, labels)`` applies the forms of ``labels`` leaf by leaf, where the leaf holds the label (N09 spec 3.7, 6.10 commit 1).

Three rows. (a) against the hand oracle: the angular weights typed by hand per leaf, an expected value with no ``flat_on`` in it, bytewise on 60 draws; (b) against the leaf-by-leaf walk written here from
``TensorSpace.flat_on`` (a leaf that holds none of the labels is returned unchanged), on six ``(space, labels)`` cases, including a sum whose leaves hold different label sets and a nested sum; (c) every label of
the space equals ``apply_metric`` (that half shares ``_cut_coordinates`` with the verb and is not independent: the teeth of the file are (a) and (b)).

The file imports nothing of ``orpheus.numerics.pairing``, so it collects and runs at commit 1. Reading at the base tip ``e03c2a741``: all red, ``AttributeError: 'DirectSumSpace' object has no attribute 'flat_on'``.
Exact on any host: bytewise equalities of computations with computations.
"""

from __future__ import annotations

import numpy as np
import pytest

from tests.gates.numerics.w1 import _pair_probe as pp
from tests.gates.numerics.w1._pairing_probe import ANG, hand_angular, leafwise_flat_on, hetero_sum, sum_of

pytestmark = pytest.mark.foundation

DRAWS = 60


def _rng() -> np.random.Generator:
    return np.random.default_rng(7)


@pytest.mark.verifies("spaces-pairing-value")
def test_row10_the_angular_weights_typed_by_hand_leaf_by_leaf() -> None:
    sp = sum_of(pp.fn3())
    rng = _rng()
    bad = [i for i in range(DRAWS) if np.asarray(sp.flat_on(x := rng.normal(size=sp.shape), ANG)).tobytes() != np.asarray(hand_angular(sp, x)).tobytes()]
    assert not bad, f"flat_on on a sum differs from the hand angular weights on {len(bad)} of {DRAWS} draws"


@pytest.mark.parametrize(
    "case",
    ["sum angular", "sum angular spatial", "hetero spatial", "hetero angular", "nested angular", "sum empty"],
)
@pytest.mark.verifies("spaces-pairing-value")
def test_row10_the_sum_is_leaf_by_leaf(case: str) -> None:
    si, hb, ne = sum_of(pp.fn3()), hetero_sum(), pp.nested(pp.two(pp.fn3()))
    sp, labels = {
        "sum angular": (si, ANG),
        "sum angular spatial": (si, frozenset({"angular", "spatial"})),
        "hetero spatial": (hb, frozenset({"spatial"})),
        "hetero angular": (hb, ANG),
        "nested angular": (ne, ANG),
        "sum empty": (si, frozenset()),
    }[case]
    rng = _rng()
    bad = [i for i in range(DRAWS) if np.asarray(sp.flat_on(x := rng.normal(size=sp.shape), labels)).tobytes() != leafwise_flat_on(sp, x, labels).reshape(sp.shape).tobytes()]
    assert not bad, f"{case}: flat_on differs from the leaf-by-leaf walk on {len(bad)} of {DRAWS} draws"


@pytest.mark.verifies("spaces-pairing-value")
def test_row10_every_formed_label_is_apply_metric() -> None:
    sp = sum_of(pp.fn3())
    formed = frozenset(pp.fn3().formed_labels)  # every leaf is fn3: no label is formless in one leaf and formed in another
    rng = _rng()
    bad = [i for i in range(DRAWS) if np.asarray(sp.flat_on(x := rng.normal(size=sp.shape), formed)).tobytes() != np.asarray(sp.apply_metric(x)).tobytes()]
    assert not bad, f"flat_on over the formed labels differs from apply_metric on {len(bad)} of {DRAWS} draws"
    with pytest.raises(ValueError, match="flat_on is not defined"):
        sp.flat_on(rng.normal(size=sp.shape), frozenset(sp.factor_labels()))


class _TypedElement:
    """A duck of a typed element of a direct sum: it carries ``blocks`` and ``with_blocks`` (the protocol ``is_composite_element`` reads)."""

    blocks = ()

    def with_blocks(self, blocks: object) -> "_TypedElement":
        return self


def test_row10_the_tensor_arm_refuses_a_typed_element_by_name() -> None:
    """One contract for ``flat_on`` on both arms (amendment 1, E4): it takes COORDINATES, and a typed element is refused with a message that says so (the tensor arm used to refuse it by an accident of an array coercion, with
    a message about a shape)."""
    sp = pp.fn3()
    member = sp.member(np.zeros(sp.shape))
    with pytest.raises(TypeError, match="flat_on takes coordinates"):
        sp.flat_on(member, ANG)
    assert np.asarray(sp.flat_on(np.zeros(sp.shape), ANG)).shape == sp.shape


def test_row10_the_sum_arm_refuses_a_typed_element_by_name() -> None:
    sp = sum_of(pp.fn3())
    with pytest.raises(TypeError, match="flat_on takes coordinates"):
        sp.flat_on(_TypedElement(), ANG)
    assert np.asarray(sp.flat_on(np.zeros(sp.shape), ANG)).shape == sp.shape
