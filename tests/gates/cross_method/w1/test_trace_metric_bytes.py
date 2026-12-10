r"""G06c: the flat weight of a face slot is ``|c| w`` (x) ``1_ng`` (x) ``A_f`` [(x) ``1_moments``], angular leading (N06, spec 7.7 row G06c; N10c, R9: the face-spatial factor is the face's area ``A_f``).

Population: the harness slab and sphere at ``ng`` 2 and 3 (the harness box and cylinder are excluded: a constant face form makes the group-first control blind there) and
cart2d at the four tangential rules with the diamond and the linear-discontinuous closure (the LD face tail is a fourth slot). The oracle is a hand rule
(``abs(mean_axis_cosine) * weights``, broadcast along every other slot, times the hand area of the face cell from the raw edges and the coordinate system: one rounding of a product of two doubles, so the bytes are the same on every host); a control that tiles the group axis first must read False on every fixture, and the gate asserts it.
First red on the base: import only (``numerics.trace``). Mutation: multiply the weights by the group index; tile the group axis first. Exact on any host and any numpy (a broadcast and a copy).
"""

from __future__ import annotations

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _fixtures as fx, _trace_gate_fixtures as g

from tests.gates.sn._test_helpers import g_face_area

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_snapshot_harness.py")]


#: The names of the population (a static list: no production is called at collection, so a production raise reddens the rows that read it and does not kill the collection of the scope).
_NAMES = [f"{kind}_ng{ng}" for kind in ("slab", "sphere") for ng in (2, 3)] + [f"cart2d_{rule}_{scheme}" for rule in g.RULES for scheme in ("DD", "LD")]


def _entry(name: str):
    r"""``(mesh, quadrature, scheme)`` of the population member ``name``, built on demand."""
    if name.startswith("cart2d_"):
        rule, scheme = name[len("cart2d_"):].rsplit("_", 1)
        return g.cart2d(), g.rule(rule), scheme
    kind, ng = name.split("_ng")
    problem, _ = fx.sn_problem(kind, int(ng))
    return problem, problem.quad, "DD"


@pytest.mark.catches("ERR-130")
@pytest.mark.parametrize("name", _NAMES)
@pytest.mark.verifies("spaces-trace-area-inner")
def test_the_flat_weight_of_each_face_slot_is_the_cosine_weighted_form_with_the_angular_slot_leading(name: str) -> None:
    mesh, q, scheme = _entry(name)
    faces, trace = g.build_trace(mesh, q, scheme)
    for face in faces:
        summand = trace.summand(face.key)
        area = np.asarray(g.hand_face_area_cart2d_like(mesh, face.key) if name.startswith("cart2d_") else g_face_area(mesh, face.key))
        expected = (g.hand_flat_weight(q, face.key, tuple(summand.shape)).reshape(summand.shape) * area.reshape((1, 1) + area.shape + (1,) * (len(summand.shape) - 2 - area.ndim))).reshape(-1)
        flat = np.ascontiguousarray(summand.metric_diagonal()).reshape(-1)
        if flat.shape != expected.shape or flat.tobytes() != expected.tobytes():
            pytest.fail(f"{name} {face.key}: the flat weight differs from |c| w broadcast angular-leading")
        n = summand.shape[0]
        control = np.tile(g.hand_face_form(q, face.axis_index), expected.size // n)
        if control.tobytes() == expected.tobytes():
            pytest.fail(f"{name} {face.key}: the group-first control is blind here and cannot enter the population")
