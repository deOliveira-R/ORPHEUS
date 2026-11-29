r"""G04x: the abstract base does not construct, a tensor space answers no legacy metric field, a leaf states one metric source, a mixed product keeps the default carrier (N04, rulings W1, W2, W5a, W6).

(i) ``FunctionSpace`` itself is refused with a ``TypeError`` (a real ``raise``: this file runs under ``-O``) whose message says a space is a ``TensorSpace`` of factors or one of the
listed arms; each class of the allow-list ``FUNCTION_SPACE_ARMS`` still constructs (one instance per arm, built here). Mutation: the refusal removed from ``FunctionSpace.__post_init__`` reddens the bare row.
(ii) on a ``TensorSpace`` the two leaf fields ``inner_product_weights`` and ``metric`` raise ``AttributeError`` naming ``factor(label).form``, and on the one leaf arm, ``DualSpace``, they answer ``None``. Mutation: the
fields returning ``None`` on a tensor space again reddens the refusal row.
(iii) the one leaf arm, ``DualSpace``, refuses every metric source of its own, in three arms: the array (``inner_product_weights``) alone, the object (``metric``) alone, and both, each "carries a metric source of its own";
the refusal of ``DualSpace.__post_init__`` is not under ``__debug__``, so the rows read the same with and without ``-O``, and a control builds the dual with no source. The base guard of ``FunctionSpace.__post_init__``
("one metric source only", ELEGANCE-DEBT #759) has no constructible witness until N07: no class reaches it, since ``DualSpace`` refuses first and ``TensorSpace`` and ``DirectSumSpace`` pass no metric field. It is not gated here and not deleted.
Mutation: the refusal removed from ``DualSpace.__post_init__`` reddens the three arms.
(iv) the product of two spaces whose carriers disagree (a dual times a primal: a mixed tensor) does not raise and takes the default carrier, so it mints ``Member``; the product of two spaces
whose carriers agree keeps that carrier. Mutation: the product taking the left factor's carrier reddens the mixed row.

Exact on any host: classes, identities and a raise.
"""

from __future__ import annotations

import numpy as np
import pytest

from tests.gates.numerics.w1 import _tensor_probe as T
from orpheus.numerics.direct_sum import DirectSumSpace
from orpheus.numerics.space import TensorSpace

pytestmark = pytest.mark.foundation


def _require(cond: object, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def arm_instances() -> dict[str, object]:
    r"""One instance per allow-listed arm, keyed by the arm's module-qualified name."""
    from orpheus.numerics.axis import EnergyAxis
    from orpheus.numerics.factor import Factor, Kind, VarianceChart
    from orpheus.numerics.space import DualSpace, TensorSpace
    from orpheus.numerics.direct_sum import DirectSumSpace

    bulk = TensorSpace.of_axes(Factor.whole_on(EnergyAxis.synthetic(2), Kind.MEASURE, VarianceChart.DENSITY))
    instances: list[object] = [
        bulk,
        DirectSumSpace.of_pairs(tuple((f's{i}', m) for i, m in enumerate((bulk, bulk.dual())))),
        DualSpace(name="leaf", shape=bulk.shape, primal=bulk),
    ]
    return {f"{type(x).__module__}.{type(x).__qualname__}": x for x in instances}


def arms_missing(instances: dict[str, object], listed: object) -> list[str]:
    r"""The allow-listed classes that no instance represents (an instance of a class, or of a subclass of it, represents it)."""
    classes = [type(x) for x in instances.values()]
    missing = []
    for key in listed:  # type: ignore[attr-defined]
        represented = any(f"{b.__module__}.{b.__qualname__}" == key for c in classes for b in c.__mro__)
        if not represented:
            missing.append(key)
    return missing


def test_the_base_refuses_direct_construction() -> None:
    from orpheus.numerics.space import FUNCTION_SPACE_ARMS, FunctionSpace

    with pytest.raises(TypeError, match="not constructed directly"):
        FunctionSpace("x", (3,), inner_product_weights=np.ones(3))  # type: ignore[abstract]
    with pytest.raises(TypeError, match="TensorSpace of factors"):
        FunctionSpace("y", (2,))  # type: ignore[abstract]
    instances = arm_instances()
    _require(all(isinstance(x, FunctionSpace) for x in instances.values()), "an arm instance is not a FunctionSpace")
    _require(all(type(x) is not FunctionSpace for x in instances.values()), "an arm instance is the bare base")
    missing = arms_missing(instances, FUNCTION_SPACE_ARMS)
    _require(not missing, f"{len(missing)} of {len(FUNCTION_SPACE_ARMS)} allow-listed arms have no constructing fixture: {missing}")
    _require(arms_missing({}, ["a.B"]) == ["a.B"], "the census does not find an arm with no instance")


def test_a_tensor_space_answers_no_legacy_metric_field() -> None:
    space = T.triple_space()
    for name in ("inner_product_weights", "metric"):
        with pytest.raises(AttributeError, match=r"factor\(label\)\.form"):
            getattr(space, name)
        with pytest.raises(AttributeError):
            getattr(space.dual(), name)
    instances = arm_instances()
    dual = next(x for k, x in instances.items() if k.endswith(".DualSpace"))
    _require(dual.metric is None and dual.inner_product_weights is None, "a leaf arm does not answer its metric fields")  # type: ignore[attr-defined]


def _leaf_dual() -> tuple[TensorSpace, np.ndarray]:
    from orpheus.numerics.axis import EnergyAxis
    from orpheus.numerics.factor import Factor, Kind, VarianceChart

    primal = TensorSpace.of_axes(Factor.whole_on(EnergyAxis.synthetic(2), Kind.MEASURE, VarianceChart.DENSITY))
    return primal, np.ones(primal.shape)


@pytest.mark.parametrize("sources", ["array", "object", "both"])
def test_a_leaf_refuses_a_metric_source_of_its_own(sources: str) -> None:
    from orpheus.numerics.metric import DiagonalMetric
    from orpheus.numerics.space import DualSpace

    primal, weights = _leaf_dual()
    given = {
        "array": dict(inner_product_weights=weights),
        "object": dict(metric=DiagonalMetric(weights)),
        "both": dict(inner_product_weights=weights, metric=DiagonalMetric(weights)),
    }[sources]
    with pytest.raises(ValueError, match="carries a metric source of its own"):
        DualSpace(name="two", shape=primal.shape, primal=primal, **given)


def test_a_leaf_with_no_metric_source_constructs() -> None:
    from orpheus.numerics.space import DualSpace

    primal, _ = _leaf_dual()
    one = DualSpace(name="none", shape=primal.shape, primal=primal)
    _require(one.metric is None and one.inner_product_weights is None, "the control with no source does not construct as a leaf")


def test_a_mixed_product_takes_the_default_carrier() -> None:
    from orpheus.numerics.space import Covector, Member

    primal = T.triple_space().sub("angular")
    other = T.triple_space().sub("spatial")
    column = np.ones(primal.shape + other.shape)
    mixed = primal.dual() * other
    _require(mixed.carrier is None, "a mixed product does not take the default carrier")
    _require(type(mixed.member(column)) is Member, "a mixed product does not mint Member")
    _require((primal * other.dual()).carrier is None, "the swapped mixed product does not take the default carrier")
    both = primal.dual() * other.dual()
    _require(both.carrier == primal.dual().carrier and type(both.member(column)) is Covector, "two dual spaces do not keep the dual carrier")
