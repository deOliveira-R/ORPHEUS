r"""G06c: the flat weight of a face slot is ``|c| w`` (x) ``1_ng`` (x) ``1_face`` [(x) ``1_moments``], angular leading (N06, spec 7.7 row G06c).

Population: the harness slab and sphere at ``ng`` 2 and 3 (the harness box and cylinder are excluded: a constant face form makes the group-first control blind there) and
cart2d at the four tangential rules with the diamond and the linear-discontinuous closure (the LD face tail is a fourth slot). The oracle is a hand rule
(``abs(mean_axis_cosine) * weights``, broadcast along every other slot); a control that tiles the group axis first must read False on every fixture, and the gate asserts it.
First red on the base: import only (``numerics.trace``). Mutation: multiply the weights by the group index; tile the group axis first. Exact on any host and any numpy (a broadcast and a copy).
"""

from __future__ import annotations

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _fixtures as fx, _trace_gate_fixtures as g

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_snapshot_harness.py")]


def _population():
    out = []
    for kind in ("slab", "sphere"):
        for ng in (2, 3):
            problem, _ = fx.sn_problem(kind, ng)
            out.append((f"{kind}_ng{ng}", problem, problem.quad, "DD"))
    for rule in g.RULES:
        for scheme in ("DD", "LD"):
            out.append((f"cart2d_{rule}_{scheme}", g.cart2d(), g.rule(rule), scheme))
    return out


@pytest.mark.parametrize("name", [p[0] for p in _population()])
def test_the_flat_weight_of_each_face_slot_is_the_cosine_weighted_form_with_the_angular_slot_leading(name: str) -> None:
    mesh, q, scheme = next((m, qq, s) for n, m, qq, s in _population() if n == name)
    faces, trace = g.build_trace(mesh, q, scheme)
    for face in faces:
        summand = trace.summand(face.key)
        expected = g.hand_flat_weight(q, face.key, tuple(summand.shape))
        flat = np.ascontiguousarray(summand.metric_diagonal()).reshape(-1)
        if flat.shape != expected.shape or flat.tobytes() != expected.tobytes():
            pytest.fail(f"{name} {face.key}: the flat weight differs from |c| w broadcast angular-leading")
        n = summand.shape[0]
        control = np.tile(g.hand_face_form(q, face.axis_index), expected.size // n)
        if control.tobytes() == expected.tobytes():
            pytest.fail(f"{name} {face.key}: the group-first control is blind here and cannot enter the population")
