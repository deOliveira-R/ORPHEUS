r"""The restriction cache of ``SNMethodSpace`` is no part of its identity (N06 K7, ruling W27).

``SNMethodSpace.restriction(key, tier)`` reads one ``functools.cached_property`` mapping ``(tier, key)`` to the operator
``TraceRestrictionOperator.onto(view, summand)``. Rows: two holders built from equal content are equal and hash equal before either reads a
restriction, and stay equal and hash equal after ONE of them has built its cache; the cached operator is built once (the same object on a
second read) and is the ``onto`` restriction of the face's door view (its codomain equals ``inflow(key)``, its domain ``full(key)``). On the
harness slab at ``ng = 2``. Mutation: make the cache a dataclass field compared by the generated equality (the equality row reddens, a holder
with a built cache then differs from a fresh one). Exact on any host (constructed objects, no floating-point comparison).
"""

from __future__ import annotations

import pytest

from tests.gates.cross_method.w1 import _fixtures as fx

pytestmark = [pytest.mark.foundation]


def _two_holders():
    from orpheus.sn.mesh.method_space import SNMethodSpace

    problem, _ = fx.sn_problem("slab", 2)
    held = problem.method_space
    twin = SNMethodSpace(held.trace)
    fresh = SNMethodSpace(held.trace)
    return twin, fresh


def test_two_equal_holders_stay_equal_after_one_builds_its_cache() -> None:
    twin, fresh = _two_holders()
    if twin != fresh or hash(twin) != hash(fresh):
        pytest.fail("two holders of equal content are not equal before any restriction is read")
    key = twin.trace.summand_labels[0]
    twin.restriction(key, "inflow")
    if twin != fresh or hash(twin) != hash(fresh):
        pytest.fail("a holder that has built its restriction cache no longer equals a holder that has not")


def test_the_cached_restriction_is_built_once_and_is_the_onto_of_the_door_view() -> None:
    twin, _ = _two_holders()
    for key in twin.trace.summand_labels:
        for tier, door in (("outflow", twin.outflow), ("inflow", twin.inflow)):
            first, second = twin.restriction(key, tier), twin.restriction(key, tier)
            if first is not second:
                pytest.fail(f"{key} {tier}: the restriction is rebuilt on a second read")
            if first.codomain != door(key) or first.domain != twin.full(key):
                pytest.fail(f"{key} {tier}: the cached restriction is not the onto restriction of the door view")


def test_an_unknown_face_is_the_holders_key_error() -> None:
    twin, _ = _two_holders()
    with pytest.raises(KeyError, match="Unknown face"):
        twin.restriction("zmax", "inflow")


def test_the_holders_record_of_a_cut_is_the_record_the_view_stores() -> None:
    """``SNMethodSpace.kept(key, tier)`` is equal by content to the restriction the door view's angular axis stores (ruling W29), on every face and tier."""
    twin, _ = _two_holders()
    for key in twin.trace.summand_labels:
        for tier, door in (("outflow", twin.outflow), ("inflow", twin.inflow)):
            if twin.kept(key, tier) != door(key).axis("angular").restriction:
                pytest.fail(f"{key} {tier}: the holder's record of the cut differs from the view's")
