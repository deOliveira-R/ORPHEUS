r"""The two energy-binding callers branch on ``is_full_field`` and catch nothing: a full field whose bulk is a sum is refused, not read as "not a full field" (N07 spec 6.8, ruling R24).

``_admit_plain_scalar_ends`` (the plain-scalar admission of the energy bindings) and ``MultiplicationOperator.__post_init__`` once asked "is this end the full field?" by catching the ``TypeError`` of
``bulk_and_trace``; that swallowed the second refusal of the door (a ``(bulk, trace)`` sum whose bulk summand is itself a sum). Each now asks ``is_full_field`` and reads the bulk only on a yes,
so the bulk refusal reaches the caller's caller. Witnesses, one row per caller and per leg:

* a sum labelled ``(bulk, trace)`` whose bulk is itself a sum raises the bulk refusal ("needs the bulk summand of the full field to be a tensor space") at BOTH callers;
* a sum with other labels takes the "not a full field" branch at both: ``_admit_plain_scalar_ends`` falls through to its shape check (it names the group axis), ``MultiplicationOperator`` raises its own
  "not the full field" refusal;
* the predicate itself reads ``True`` on a ``(bulk, trace)`` sum whatever its bulk, and ``False`` on a sum with other labels, on a tensor space and on a ray instance.

First red: on commit 3 of N07 (``d8c95821b``), where the callers catch ``TypeError``, the two refusal rows read the "not a full field" branch (the bulk refusal is swallowed), and the predicate rows fail on the import.
Mutation (in-process, ``monkeypatch``): make ``is_full_field`` return ``False`` at the callers' module namespaces, and the two refusal rows read red. Exact on any host.
"""

from __future__ import annotations

import numpy as np
import pytest

pytestmark = pytest.mark.foundation

BULK_REFUSAL = "needs the bulk summand of the full field to be a tensor space"


def _require(cond: object, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def spaces():
    r"""``(tensor, full_bad, other)``: a tensor space, the ``(bulk, trace)`` sum whose bulk is a sum, and a sum with the labels ``(x, y)``."""
    from orpheus.numerics.direct_sum import BULK, TRACE, DirectSumSpace
    from tests.gates.numerics.w1 import _tensor_probe as tp

    a, b = tp.triple_space(), tp.triple_space((0.4, 1.1, 0.7, 1.6))
    full_bad = DirectSumSpace.of_pairs(((BULK, DirectSumSpace.of_pairs((("s0", a), ("s1", b)))), (TRACE, a)))
    other = DirectSumSpace.of_pairs((("x", a), ("y", b)))
    return a, full_bad, other


def energy_binding_stub(domain, codomain):
    r"""An object with the two ends and a class name, which is all ``_admit_plain_scalar_ends`` reads of its operator."""

    class StubBinding:
        pass

    stub = StubBinding()
    stub.domain, stub.codomain = domain, codomain  # type: ignore[attr-defined]
    return stub


def multiplier(domain):
    from tests.gates.transport._phase_space_cases import slab_mesh
    from orpheus.transport.fields.cross_section_field import CrossSectionField
    from orpheus.transport.operators.multiplication_operator import MultiplicationOperator

    mesh = slab_mesh()
    sigma = 0.3 + np.zeros((2, *mesh.spatial_shape))
    return MultiplicationOperator(coefficient=CrossSectionField(values=sigma, space=mesh.bulk_space), domain=domain, codomain=domain)


def test_the_predicate_reads_the_labels_and_nothing_else() -> None:
    from orpheus.numerics.direct_sum import BULK, TRACE, INTERIOR, BOUNDARY, DirectSumSpace, is_full_field

    a, full_bad, other = spaces()
    full_ok = DirectSumSpace.of_pairs(((BULK, a), (TRACE, a)))
    ray = DirectSumSpace.of_pairs(((INTERIOR, a), (BOUNDARY, a)))
    _require(is_full_field(full_ok) is True, "a (bulk, trace) sum with a tensor bulk does not read as a full field")
    _require(is_full_field(full_bad) is True, "a (bulk, trace) sum whose bulk is a sum does not read as a full field (the predicate reads the labels only)")
    for name, space in (("a sum with other labels", other), ("a ray instance", ray), ("a tensor space", a)):
        _require(is_full_field(space) is False, f"{name} reads as a full field")


@pytest.mark.rests_on("tests/gates/cross_method/w1/test_full_field_predicate_callers.py::test_the_predicate_reads_the_labels_and_nothing_else")
def test_the_plain_scalar_admission_does_not_swallow_the_bulk_refusal() -> None:
    from orpheus.transport.operators.isotropic_transfer import _admit_plain_scalar_ends

    a, full_bad, other = spaces()
    with pytest.raises(TypeError, match=BULK_REFUSAL):
        _admit_plain_scalar_ends(energy_binding_stub(full_bad, full_bad), 2)
    with pytest.raises(TypeError, match=r"requires a scalar \(ng, \*spatial\) space") as caught:
        _admit_plain_scalar_ends(energy_binding_stub(other, other), -1)
    _require("binds the plain scalar space" not in str(caught.value) and BULK_REFUSAL not in str(caught.value), f"a sum with other labels is read as a full field: {caught.value}")


@pytest.mark.rests_on("tests/gates/cross_method/w1/test_full_field_predicate_callers.py::test_the_predicate_reads_the_labels_and_nothing_else")
def test_the_multiplier_does_not_swallow_the_bulk_refusal() -> None:
    _, full_bad, other = spaces()
    with pytest.raises(TypeError, match=BULK_REFUSAL):
        multiplier(full_bad)
    with pytest.raises(TypeError, match="is a direct sum that is not the full field") as caught:
        multiplier(other)
    _require(BULK_REFUSAL not in str(caught.value), f"a sum with other labels meets the bulk refusal: {caught.value}")


@pytest.mark.rests_on("tests/gates/cross_method/w1/test_full_field_predicate_callers.py::test_the_predicate_reads_the_labels_and_nothing_else")
def test_the_refusal_rows_are_red_when_the_callers_read_every_end_as_not_a_full_field(monkeypatch: pytest.MonkeyPatch) -> None:
    r"""The mutation of the module docstring, run in-process: a predicate that answers ``False`` at both callers puts the bulk-refusal inputs on the "not a full field" branch."""
    from orpheus.transport.operators import isotropic_transfer as it
    from orpheus.transport.operators import multiplication_operator as mo

    _, full_bad, _ = spaces()
    monkeypatch.setattr(it, "is_full_field", lambda space: False)
    monkeypatch.setattr(mo, "is_full_field", lambda space: False)
    with pytest.raises(TypeError) as first:
        it._admit_plain_scalar_ends(energy_binding_stub(full_bad, full_bad), 2)
    _require(BULK_REFUSAL not in str(first.value), "the plain-scalar admission still raises the bulk refusal under the mutation: the row cannot see the predicate")
    with pytest.raises(TypeError) as second:
        multiplier(full_bad)
    _require(BULK_REFUSAL not in str(second.value), "the multiplier still raises the bulk refusal under the mutation: the row cannot see the predicate")
