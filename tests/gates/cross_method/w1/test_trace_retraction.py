r"""G06a: the angular retraction reads the trace's three tensor spaces (N06, spec 7.7 row G06a; W1-P1).

On cart2d/``product(4,4)`` (a ``V/K`` face form) and the harness slab, ``AxisRetractionOperator.of(s, "angular")`` returns an operator for ``trace.summand(key)``,
``outflow(summand, half)`` and ``inflow(summand, half)``, and each codomain equals ``current(summand)`` (``summand.without_axis("angular")``). ``of(trace, "angular")``
on the sum is refused with a message that names the summand address.

First red on the base (import only): ``orpheus.numerics.trace`` does not exist. The behavioural red the row names: 4 of 5 trace-side spaces of the base raise ``TypeError`` at
``numerics/space.py:365`` and ``current_space`` raises ``ValueError``; the sum's refusal at ``direct_sum.py:526`` names no summand address. Mutation (for the reviewers): rename
the summand's angular factor ``"ordinates"`` and the three calls raise; drop the address from the sum's message and the fragment row reddens.
Host-independent (no stored bytes); not in the CI step until its step (2).
"""

from __future__ import annotations

import pytest

from tests.gates.cross_method.w1 import _fixtures as fx, _trace_gate_fixtures as g

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_snapshot_harness.py")]


def _cases():
    problem, _ = fx.sn_problem("slab", 2)
    return {"harness slab": (problem, problem.quad), "cart2d/product(4,4)": (g.cart2d(), g.rule("product(4,4)"))}


@pytest.mark.parametrize("case", ["harness slab", "cart2d/product(4,4)"])
def test_the_retraction_of_each_trace_side_space_lands_on_the_current_tier(case: str) -> None:
    from orpheus.numerics.axis_marginal import AxisRetractionOperator
    from orpheus.numerics.trace import current, inflow, outflow

    mesh, q = _cases()[case]
    faces, trace = g.build_trace(mesh, q)
    for face in faces:
        summand, half = trace.summand(face.key), g.half_of(q, face)
        for name, space in (("summand", summand), ("outflow", outflow(summand, half)), ("inflow", inflow(summand, half))):
            operator = AxisRetractionOperator.of(space, "angular")
            if operator.codomain != current(summand):
                pytest.fail(f"{case} {face.key} {name}: the retraction's codomain is not current(summand)")


def test_the_sum_refuses_the_retraction_and_names_the_summand_address() -> None:
    from orpheus.numerics.axis_marginal import AxisRetractionOperator

    faces, trace = g.build_trace(g.cart2d(), g.rule("product(4,4)"))
    with pytest.raises(Exception, match=r"space\.summand\(") as caught:
        AxisRetractionOperator.of(trace, "angular")
    if faces[0].key.name not in str(caught.value) and repr(faces[0].key) not in str(caught.value) and "<face>" not in str(caught.value):
        pytest.fail(f"the refusal names the address but no face: {caught.value}")
