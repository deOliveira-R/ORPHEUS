r"""G04x: the abstract base does not construct, no space answers a legacy metric field, a mixed product keeps the default carrier (N04, rulings W1, W2, W5a, W6; re-posed at N07, R5).

(i) ``FunctionSpace`` itself is refused with the language's own ``TypeError`` ("Can't instantiate abstract class": the base is abstract, and no hand-written test stands behind the refusal);
each class of the closed set ``FUNCTION_SPACE_ARMS`` still constructs (one instance per arm, built here). Mutation: a base with no abstract member constructs and reddens the bare row.
(ii) none of the two arms stores a metric source: ``inner_product_weights`` and ``metric`` raise the plain ``AttributeError`` on a tensor space, on a direct sum and on both of their duals. Mutation: a
field of that name returning ``None`` on an arm again reddens the row.
(iii) the product of two spaces whose carriers disagree (a dual times a primal: a mixed tensor) does not raise and takes the default carrier, so it mints ``Member``; the product of two spaces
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
    from orpheus.numerics.factor import Factor, Kind
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.space import TensorSpace
    from orpheus.numerics.direct_sum import DirectSumSpace

    bulk = TensorSpace.of_axes(Factor.whole_on(EnergyAxis.synthetic(2), Kind.MEASURE, VarianceChart.DENSITY))
    instances: list[object] = [
        bulk,
        DirectSumSpace.of_pairs(tuple((f's{i}', m) for i, m in enumerate((bulk, bulk.dual())))),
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

    with pytest.raises(TypeError, match="Can't instantiate abstract class"):
        FunctionSpace()  # type: ignore[abstract]
    with pytest.raises(TypeError, match="Can't instantiate abstract class"):
        FunctionSpace("x", (3,))  # type: ignore[abstract, call-arg]  (the arguments of the retired leaf: the abstractness is refused first)
    instances = arm_instances()
    _require(all(isinstance(x, FunctionSpace) for x in instances.values()), "an arm instance is not a FunctionSpace")
    _require(all(type(x) is not FunctionSpace for x in instances.values()), "an arm instance is the bare base")
    missing = arms_missing(instances, FUNCTION_SPACE_ARMS)
    _require(not missing, f"{len(missing)} of {len(FUNCTION_SPACE_ARMS)} allow-listed arms have no constructing fixture: {missing}")
    _require(arms_missing({}, ["a.B"]) == ["a.B"], "the census does not find an arm with no instance")


def test_no_space_answers_a_legacy_metric_field() -> None:
    space = T.triple_space()
    total = next(x for x in arm_instances().values() if isinstance(x, DirectSumSpace))
    for held in (space, space.dual(), total, total.dual()):
        for name in ("inner_product_weights", "metric"):
            with pytest.raises(AttributeError, match=name):
                getattr(held, name)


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
