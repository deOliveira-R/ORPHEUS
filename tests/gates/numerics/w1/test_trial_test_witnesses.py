r"""G08b: the pair on the layouts the library builds and on the corner shapes (N08 spec 7.9; rulings R8, R17, R24).

Three rows, each asserting a hand literal first and a production-against-production equality second (named a consistency check):

* ``test_moment_and_ordinate_layouts``: ``frame = angular_frame(Quadrature.lebedev(11), 2)``. Ordinate layout: ``trial = measure_space(frame)``, ``test = trial.dual().riesz()``,
  ``node_tested = {angular}``; the residual's ``angular`` cell is ``(MEASURE, DENSITY)``. Moment layout: ``trial = basis_space(frame)``, ``test = test_space(frame).dual()``,
  ``node_tested = {}``; the residual's ``harmonic`` cell is ``(MEASURE, INTEGRATED)`` and the functional's ``(FUNCTION, DENSITY)``, which no absolute rule "integrated off the
  nodes" reproduces (R8); the residual equals ``test_space(frame)`` (consistency). The two layouts differ on the slot, its label and then its chart.
* ``test_zero_d_residual_is_the_trial``: a hand energy-only pair; the residual's ``energy`` cell is ``(MEASURE, INTEGRATED)``. On the production pose (``energy`` times ``spatial``)
  the residual equals the trial only when ``spatial`` is node-tested. The production 0-D pair (``HomogeneousProblem.four_spaces``) node-tests nothing (the spatial slot is the quotient point, tested by its cell integral), so its residual is not the trial.
* ``test_index_sets_differ_on_a_label``: a pair whose trial and test differ in index set on the label ``x`` (5 against 3 points): it constructs, the residual has shape ``(3,)`` and the functional
  ``(5,)``.

Reading at the base tip ``3d61767f7``: all three red, ``ModuleNotFoundError: No module named 'orpheus.numerics.trial_test'``. Exact on any host: enum members, integers and equalities of spaces.
"""

from __future__ import annotations

import pytest

import orpheus.numerics.frame_faces as ff
from orpheus.numerics.quadrature import Quadrature
from tests.gates.numerics.w1 import _pair_probe as pp
from tests.gates.numerics.w1._pair_probe import D, F, I, M, cell, diag_axis, energy_axis, tensor

pytestmark = pytest.mark.foundation


@pytest.mark.verifies("spaces-trial-test-derived")
def test_moment_and_ordinate_layouts() -> None:
    pair = pp.pair_class()
    frame = ff.angular_frame(Quadrature.lebedev(11), 2)
    ordinate_trial = ff.measure_space(frame)
    ordinate = pair(ordinate_trial, ordinate_trial.dual().riesz(), frozenset({"angular"}))
    moment = pair(ff.basis_space(frame), ff.test_space(frame).dual(), frozenset())
    assert cell(ordinate.residual_space, "angular") == (M, D), "ordinate layout: the residual's angular cell"
    assert cell(moment.residual_space, "harmonic") == (M, I), "moment layout: the residual's harmonic cell"
    assert cell(moment.functional_space, "harmonic") == (F, D), "moment layout: the functional's harmonic cell"
    assert ordinate.residual_space == ordinate.trial, "consistency: the ordinate residual is the trial"
    assert moment.residual_space == ff.test_space(frame), "the dual is an involution: the residual is the dual of the dual of the test basis's space (a check of V** = V, not of the pair)"
    noded = pair(ff.basis_space(frame), ff.test_space(frame).dual(), frozenset({"harmonic"}))
    assert noded.residual_space != ff.test_space(frame) and cell(noded.residual_space, "harmonic") == (M, D), "the relation to test_space holds only where no label is node-tested"
    assert ordinate.residual_space.labels != moment.residual_space.labels, "the layouts differ on the slot's label"
    assert cell(ordinate.residual_space, "angular") != cell(moment.residual_space, "harmonic"), "the layouts differ on the slot's chart"


@pytest.mark.verifies("spaces-trial-test-derived")
def test_zero_d_residual_is_the_trial() -> None:
    """An energy-only pair, whose slot is formless: the row sees the ``dual`` half of the derivation and not ``riesz`` (reddens under 0 of the 2 mutations that only drop or empty ``riesz``)."""
    energy = energy_axis(3)
    trial, test = tensor(M, (energy,)), tensor(F, (energy,))
    pair = pp.pair_class()(trial, test, frozenset())
    assert cell(pair.residual_space, "energy") == (M, I), "the energy-only residual's cell"
    assert pair.residual_space == trial, "consistency: the energy-only residual is the trial"


@pytest.mark.verifies("spaces-trial-test-derived")
def test_index_sets_differ_on_a_label() -> None:
    """Trial and test of different size on one label: the row sees the ``dual`` half of the derivation and not ``riesz`` (reddens under 0 of the 2 mutations that only drop or empty ``riesz``)."""
    five = diag_axis("x", (0.5, 1.0, 1.5, 2.0, 2.5))
    three = diag_axis("x", (0.7, 1.4, 2.1))
    trial, test = tensor(M, (five,)), tensor(F, (three,))
    pair = pp.pair_class()(trial, test, frozenset())
    assert tuple(pair.residual_space.shape) == (3,), "the residual lives on the test's index set"
    assert tuple(pair.functional_space.shape) == (5,), "the functional lives on the trial's index set"
    assert pair.residual_space != trial, "consistency: the residual is not the trial when the index sets differ"
