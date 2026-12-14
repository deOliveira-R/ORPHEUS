r"""G06f: the face-angular axis and the views' restricted axes (N06, spec 7.7 row G06f).

On cart2d at the four tangential rules, per face: the angular axis of the face summand has form ``|c| w`` (byte-equal to ``abs(mean_axis_cosine) * weights``) and kernel exactly the tangential
set; for each half the view's axis is ``Axis.restricted(h.indices)``, its weights are the parent's at ``h.indices`` byte for byte, and its ``Restriction.parent_key`` is the parent's digest.
First red on the base: import only (``numerics.trace``). Mutations: restrict to the other half's indices (byte row); mint the angular axis with the other ``face_axis`` (form row, visible on ``product(4,4)``).
Exact on any host (copies and slices).
"""

from __future__ import annotations

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _trace_gate_fixtures as g

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_snapshot_harness.py")]


@pytest.mark.parametrize("rule", g.RULES)
def test_the_angular_axis_carries_the_face_form_and_each_view_restricts_it(rule: str) -> None:
    from orpheus.numerics.trace import inflow, outflow

    q = g.rule(rule)
    faces, trace = g.build_trace(g.cart2d(), q)
    for face in faces:
        summand = trace.summand(face.key)
        angular = summand.factor("angular")
        form = np.asarray(angular.axis.form.weights)
        expected = g.hand_face_form(q, face.axis_index)
        if form.tobytes() != expected.tobytes():
            pytest.fail(f"{rule} {face.key}: the angular form is not |c| w byte for byte")
        kernel = tuple(int(i) for i in angular.sk.K.indices)
        if kernel != g.hand_tangential(q, face.axis_index):
            pytest.fail(f"{rule} {face.key}: the kernel {kernel} is not the exact zero set of the form")
        half = g.half_of(q, face)
        for name, view_of, indices in (("outflow", outflow, g.hand_outflow(q, face.key)), ("inflow", inflow, g.hand_inflow(q, face.key))):
            view = view_of(summand, half).factor("angular").axis
            if tuple(int(i) for i in view.restriction.indices) != indices:
                pytest.fail(f"{rule} {face.key} {name}: the view's live indices are not the half's")
            if np.asarray(view.form.weights).tobytes() != expected[list(indices)].tobytes():
                pytest.fail(f"{rule} {face.key} {name}: the view's weights are not the parent's at the indices")
            if view.restriction.parent_key != angular.axis.index_set_key:
                pytest.fail(f"{rule} {face.key} {name}: the restriction's parent key is not the parent axis's index-set key")
