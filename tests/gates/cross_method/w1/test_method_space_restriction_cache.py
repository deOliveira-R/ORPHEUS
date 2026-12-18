r"""The restriction cache of ``SNMethodSpace`` is no part of its identity (N06 K7, ruling W27; re-posed at N12 C2 of #794, where the holder is compared by identity).

``SNMethodSpace.restriction(key, tier)`` reads one ``functools.cached_property`` mapping ``(tier, key)`` to the operator
``TraceRestrictionOperator.onto(view, summand)``. Rows: the holder is built from its four inputs and compared by identity (``eq=False``: it is built once per
problem and holds the cache in one place), so two holders of one problem's inputs are two objects, each equal to itself with a hash that does not move when
ITS cache is built, and the cache of one is not the cache of the other; the cached operator is built once (the same object on a
second read) and is the ``onto`` restriction of the face's door view (its codomain equals ``inflow(key)``, its domain ``full(key)``). On the
harness slab at ``ng = 2``. Mutation: make the cache a dataclass field compared by the generated equality (the row of the hash reddens: a dataclass with a mutable field is unhashable). Exact on any host (constructed objects, no floating-point comparison).
"""

from __future__ import annotations

import pytest

from tests.gates.cross_method.w1 import _fixtures as fx
from orpheus.geometry.face import Face

pytestmark = [pytest.mark.foundation]


def _two_holders():
    from orpheus.sn.mesh.method_space import SNMethodSpace

    problem, _ = fx.sn_problem("slab", 2)
    held = problem.method_space
    twin = SNMethodSpace(held.mesh, held.quadrature, held.faces, held.scheme)
    fresh = SNMethodSpace(held.mesh, held.quadrature, held.faces, held.scheme)
    return twin, fresh


def test_a_holders_identity_does_not_move_when_it_builds_its_cache_and_its_cache_is_its_own() -> None:
    twin, fresh = _two_holders()
    if twin == fresh or twin != twin:
        pytest.fail("a holder is not compared by identity")
    before = hash(twin)
    key = twin.trace.summand_labels[0]
    built = twin.restriction(key, "inflow")
    if hash(twin) != before or twin != twin:
        pytest.fail("a holder that has built its restriction cache is no longer the object it was")
    if fresh.restriction(key, "inflow") is built:
        pytest.fail("two holders share one restriction cache")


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
        twin.restriction(Face(2, +1), "inflow")


def test_the_holders_record_of_a_cut_is_the_record_the_view_stores() -> None:
    """``SNMethodSpace.kept(key, tier)`` is equal by content to the restriction the door view's angular axis stores (ruling W29), on every face and tier."""
    twin, _ = _two_holders()
    for key in twin.trace.summand_labels:
        for tier, door in (("outflow", twin.outflow), ("inflow", twin.inflow)):
            if twin.kept(key, tier) != door(key).axis("angular").restriction:
                pytest.fail(f"{key} {tier}: the holder's record of the cut differs from the view's")
