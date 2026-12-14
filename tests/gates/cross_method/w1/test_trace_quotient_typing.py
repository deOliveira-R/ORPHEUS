r"""G06g: the face angular factor is typed ``V/K`` with ``K`` the exact zero set of its form (N06, spec 7.7 row G06g; D7).

``K`` equals the half-range's tangential set on every rule and axis of the axis-form population (``_axis_form_population.py``); ``riesz().riesz()`` returns the factor; a whole ``sk`` on a singular
face form is refused at construction with the fragment "needs the quotient by its kernel"; on a synthetic rule with a zero weight on a non-tangential ordinate ``K`` contains that ordinate and the
tangential set does not, and a view that would keep it is refused by ``Factor`` (the one door; the builder has no fragment of its own).
First red on the base: import only (``numerics.trace``); the premise (refusal at ``Factor`` construction, ``numerics/factor.py:271``) holds today and is the second row's behaviour. The synthetic rule exists
only here (0 of 17 shipped rules carries an exact zero weight). Mutation: take ``K`` from the half-range's tangential set and the synthetic rule's factor is no longer refused.
"""

from __future__ import annotations

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _trace_gate_fixtures as g

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_snapshot_harness.py")]


def test_the_kernel_is_the_exact_zero_set_on_every_two_dimensional_rule_and_the_factor_is_its_own_double_dual() -> None:
    from tests.gates.cross_method.w1 import _axis_form_population as population

    checked = 0
    for name, build in population._rules():
        q = build()
        if not (np.any(q.mean_axis_cosine(0)) and np.any(q.mean_axis_cosine(1))):
            continue
        faces, trace = g.build_trace(g.cart2d(), q)
        for face in faces:
            factor = trace.summand(face.key).factor("angular")
            kernel = tuple(int(i) for i in factor.sk.K.indices)
            if kernel != g.hand_tangential(q, face.axis_index):
                pytest.fail(f"{name} {face.key}: K is not the zero set of |c| w")
            if kernel != tuple(int(i) for i in g.half_of(q, face).tangential.indices):
                pytest.fail(f"{name} {face.key}: K differs from the half-range's tangential set on a shipped rule")
            if factor.riesz().riesz() != factor:
                pytest.fail(f"{name} {face.key}: riesz().riesz() is not the factor")
            checked += 1
    if checked < 4 * 8:
        pytest.fail(f"only {checked} (rule, face) pairs were checked: the population filter dropped the rules")


def test_a_whole_subquotient_on_a_singular_face_form_is_refused_at_construction() -> None:
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.factor import Factor, Kind, Subquotient, Variance
    from orpheus.numerics.axis import VarianceChart

    q = g.rule("product(4,4)")
    axis = Axis.of_quadrature(q, "angular", face_axis=0)
    n = int(np.prod(axis.shape))
    with pytest.raises(ValueError, match="needs the quotient by its kernel"):
        Factor(axis, Variance(Kind.MEASURE, VarianceChart.DENSITY), Subquotient.whole(n))


def test_a_zero_weight_on_a_non_tangential_ordinate_is_in_the_kernel_and_a_view_that_keeps_it_is_refused() -> None:

    from orpheus.numerics.trace import outflow
    from orpheus.numerics.quadrature import Quadrature

    q = g.rule("product(4,4)")
    weights = np.asarray(q.weights).copy()
    outflow_row = g.hand_outflow(q, "xmin")[0]
    weights[outflow_row] = 0.0
    from orpheus.numerics.measure import DiscreteMeasure

    measure = DiscreteMeasure(q.nodes, weights, q.support, q.invariance_group, q.exactness)
    synthetic = Quadrature(measure=measure, level_structure=q.level_structure, folded_by=q.folded_by)
    if not isinstance(synthetic, Quadrature) or g.hand_tangential(synthetic, 0) == g.hand_tangential(q, 0):
        pytest.fail("the synthetic rule's zero set does not differ from the shipped rule's: the control is inert")
    faces, trace = g.build_trace(g.cart2d(), synthetic)
    face = {f.key: f for f in faces}["xmin"]
    summand = trace.summand("xmin")
    kernel = tuple(int(i) for i in summand.factor("angular").sk.K.indices)
    if outflow_row not in kernel:
        pytest.fail("the zero-weight non-tangential ordinate is not in K")
    if outflow_row in tuple(int(i) for i in g.half_of(synthetic, face).tangential.indices):
        pytest.fail("the half-range's tangential set holds the non-tangential ordinate")
    with pytest.raises(ValueError, match="needs the quotient by its kernel"):
        outflow(summand, g.half_of(synthetic, face))
