r"""G08c: the pair on a trace summand, whose angular factor is a quotient (N08 spec 7.9; rulings R17, R22, R24).

``FaceSpec(Face(0, -1), (3,), measure, positions, space=...)`` with the hand ``positions`` ``[[0, 1/6], [0, 1/2], [0, 5/6]]`` and
``trace_space((face,), Quadrature.product(4, 4), energy)`` (``energy`` formless ``MEASURE``, 2 groups), the summand ``xmin``, built through ``orpheus.numerics.trace`` and no ``transport`` module.
The face the gate builds on is asserted: the summand's spatial axis reads back the positions array. Its angular factor is the tangential quotient, ``(MEASURE, DENSITY)``, not whole, dimension 8 of 16
(hand literals). The test is the same factors with the kinds flipped and the same subquotient. With ``node_tested = {angular}`` the residual's angular cell is ``(MEASURE, DENSITY)`` of dimension 8
(literal row) and, as a consistency check, equals the trial's angular factor.

Reading at the base tip ``3d61767f7``: the face rows build and pass; the pair row red, ``ModuleNotFoundError: No module named 'orpheus.numerics.trial_test'``. Exact on any host: the face is integer-indexed
and the positions are compared with ``np.allclose`` at default tolerance on values written as ``k/6``; every other reading is an enum member, an integer or an equality of factors.
"""

from __future__ import annotations

import numpy as np
import pytest

from orpheus.numerics.factor import Factor, FormlessVariance, Subquotient
from orpheus.numerics.quadrature import Quadrature
from orpheus.numerics.space import TensorSpace
from orpheus.numerics.trace import FaceSpec, trace_space
from tests.gates.numerics.w1 import _pair_probe as pp
from tests.gates.numerics.w1._pair_probe import D, F, M, cell, energy_axis
from orpheus.geometry.face import Face
from tests.gates.cross_method.w1._trace_gate_fixtures import hand_orbit_space

pytestmark = pytest.mark.foundation


POSITIONS = np.array([[0.0, 1 / 6], [0.0, 1 / 2], [0.0, 5 / 6]])


def _summand() -> TensorSpace:
    face = FaceSpec(key=Face(0, -1), cell_shape=(3,), measure=np.full(3, 1 / 3), positions=POSITIONS, space=hand_orbit_space(np.asarray(POSITIONS).shape[1]))
    energy = Factor(energy_axis(2), FormlessVariance.MEASURE, Subquotient.whole(2))
    return trace_space((face,), Quadrature.product(4, 4), energy).summand(Face(0, -1))


def _test_of(summand: TensorSpace) -> TensorSpace:
    """The nodal-function space on the summand's factors: the verb of the space (R18, R46)."""
    return summand.functions()


def test_the_face_the_gate_builds_on() -> None:
    summand = _summand()
    assert np.allclose(np.asarray(summand.factor("spatial").axis.nodes), POSITIONS), "the summand's spatial axis does not read back the face's positions"
    angular = summand.factor("angular")
    assert (angular.kind, angular.chart) == (M, D), "the angular factor's cell"
    assert not angular.sk.is_whole, "the angular factor is the tangential quotient, not whole"
    assert angular.dim == 8 and angular.axis.shape[0] == 16, "the angular factor has dimension 8 of 16"


@pytest.mark.verifies("spaces-trial-test-derived")
def test_trace_summand_residual_derives() -> None:
    summand = _summand()
    pair = pp.pair_class()(summand, _test_of(summand), frozenset({"angular"}))
    assert cell(pair.residual_space, "angular") == (M, D), "the residual's angular cell"
    assert pair.residual_space.factor("angular").dim == 8, "the residual's angular dimension"
    assert pair.residual_space.factor("angular") == summand.factor("angular"), "consistency: the residual's angular factor is the trial's, with equal kernel"
