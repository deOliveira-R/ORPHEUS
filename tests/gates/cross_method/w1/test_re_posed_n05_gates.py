r"""G06p: the N05 gates that read what N06 deletes, re-posed (N06, spec 7.7 row G06p; spec 6.7 "Re-baselines").

G05j: over the 33 harness composites at ``ng + 1`` the energy-extent guard refuses all of them, ``(refused, passed) == (33, 0)`` (the ray instances carry an energy factor). G05o: the 33 harness composites
answer ``has_coordinate_cone`` True. A trace with an LD face tail (cart2d, LD): ``trace_space(...).has_coordinate_cone is True``, where today's leaf answers ``None`` (``[M]`` §m.1). The legacy-leaf arm of G05o keeps
a synthetic leaf until N07; G02h's refusal rows on the stored second sign retire with D2 (their deletion is the builder's, not a row here).
First reds on the base: ``(27, 6)`` is today's count and ``has_coordinate_cone`` reads ``None`` on 33 of 33; the LD row is import-only. Rows 1 and 2 turn green when the ray summands and the trace become tensor
sums (step (4), with the deletions, where G05j and G05o are re-posed); the LD row at step (2). Mutation: route the ray builder back to a summand without an energy factor (the (33, 0) row reddens).
Exact on any host (constructed spaces and refusals).
"""

from __future__ import annotations

import pytest

from tests.gates.cross_method.w1 import _trace_gate_fixtures as g
from tests.gates.cross_method.w1.test_direct_sum_on_problems import composites_with_ng

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_direct_sum_on_problems.py")]


@pytest.mark.xfail(strict=True, reason="the ray summands and the trace become tensor sums at step (4) of N06")
def test_the_energy_guard_refuses_all_33_harness_composites_at_a_wrong_group_count() -> None:
    from orpheus.transport.operators._energy_conformity import assert_energy_extent_conforms as guard

    refused = passed = 0
    for _name, space, ng in composites_with_ng():
        guard(space, ng, operator="G06p")
        try:
            guard(space, ng + 1, operator="G06p")
            passed += 1
        except ValueError as error:
            if "energy extent" not in str(error):
                pytest.fail(f"the refusal is not the energy-extent refusal: {error}")
            refused += 1
    if (refused, passed) != (33, 0):
        pytest.fail(f"the guard refused {refused} and passed {passed} of the 33 harness composites at ng + 1, expected 33 and 0")


@pytest.mark.xfail(strict=True, reason="the trace becomes a tensor sum at step (4) of N06")
def test_the_33_harness_composites_answer_a_coordinate_cone() -> None:
    answers = [(name, space.has_coordinate_cone) for name, space, _ng in composites_with_ng()]
    wrong = [(n, a) for n, a in answers if a is not True]
    if len(answers) != 33 or wrong:
        pytest.fail(f"{len(wrong)} of {len(answers)} composites answer other than True: {wrong[:3]}")


def test_a_trace_with_an_ld_face_tail_answers_a_coordinate_cone() -> None:
    _, trace = g.build_trace(g.cart2d(), g.rule("product(4,4)"), "LD")
    if trace.has_coordinate_cone is not True:
        pytest.fail(f"the LD trace answers {trace.has_coordinate_cone!r}, expected True")
