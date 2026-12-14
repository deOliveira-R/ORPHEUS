r"""Issue #776 item 1: every derived space of a valid trial/test pair on a production moment space builds its section and its pullback over the head slot.

The 12 production moment spaces whose angular head has a singular Gram (the box and the cylinder at L1, L2, L3, each built by ``SNProblem.moment_space`` and by
``HarmonicFrame.moment_space_on``) carry 48 valid pairs ``TrialTest(S, S.dual(), node_tested)`` (``node_tested`` any subset of the head and the spatial labels: the energy slot is formless and
``riesz`` refuses it). The derived spaces ``residual_space`` and ``functional_space`` put the head slot in the density chart with the form's kernel in ``K``; before the retirement of the guard of
#774 one of the two derived spaces of each of the 48 pairs refused its section and its pullback (24 functional, 24 residual). Here each of the 96 derived spaces builds the section, whose mass is
the rule's total weight by hand (``math.fsum`` of the frame's weights; the representative does not enter the pairing), ``R E phi = phi``, ``R R^dagger phi = mass phi``, and on every density-chart head slot the representative is the constant's own coefficient vector ``e_0``.

Cross-method directory: it builds the SN problem, which a ``numerics`` gate may not import.
"""

from __future__ import annotations

import itertools
import math

import numpy as np
import pytest

from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.axis_marginal import AxisRetractionOperator, AxisSectionOperator
from orpheus.numerics.trial_test import TrialTest
from orpheus.transport.frames.harmonic_frame import HarmonicFrame
from tests.gates.cross_method.w1 import _fixtures as fx

pytestmark = pytest.mark.l0


def _require(condition: object, message: str) -> None:
    if not condition:
        pytest.fail(message)


def _is_frame_head(axis) -> bool:
    r"""A frame-dressed head: coefficients in the INTEGRATED chart."""
    from orpheus.numerics.axis import Coefficients

    return isinstance(axis.index_set, Coefficients) and axis.unit_chart is VarianceChart.INTEGRATED


def _singular_spaces():
    r"""The 12 production moment spaces whose head form is singular: ``(name, space, frame)``: the frame is the one that dresses the head (an axis stores its Gram and layout, not the frame)."""
    out = []
    for kind in ("box", "cylinder"):
        problem, _ = fx.sn_problem(kind, 2)
        for level in (1, 2, 3):
            angular = problem.angular_bulk_space
            for builder, space in (
                ("SNProblem.moment_space", problem.moment_space(level)),
                ("HarmonicFrame.moment_space_on", HarmonicFrame.for_space(angular, level).moment_space_on(angular)),
            ):
                heads = [f for f in space.factors if _is_frame_head(f.axis)]
                _require(len(heads) == 1 and heads[0].axis.form.kernel.dim > 0, f"{kind} L{level} {builder}: the fixture must hold one head with a singular form")
                out.append((f"{kind} L{level} {builder}", space, HarmonicFrame.for_space(angular, level)))
    return out


def _pairs(space):
    labels = [label for label in space.labels if label != "energy"]
    subsets = [frozenset(c) for r in range(len(labels) + 1) for c in itertools.combinations(labels, r)]
    return [TrialTest(space, space.dual(), nt) for nt in subsets]


@pytest.mark.catches("ERR-128")
@pytest.mark.verifies("spaces-unit-chart-mass")
def test_every_derived_space_of_every_valid_pair_on_a_singular_production_space_builds_its_section():
    spaces = _singular_spaces()
    _require(len(spaces) == 12, f"the census is 12 production spaces, got {len(spaces)}")
    built = 0
    dense = 0
    pairs = 0
    for name, space, frame in spaces:
        (head,) = [f.axis.label for f in space.factors if _is_frame_head(f.axis)]
        weights = np.asarray(frame.measure.weights)
        head_mass = math.fsum(weights)  # the rule's total weight, by hand: the mass of the constant 1
        for pair in _pairs(space):
            pairs += 1
            for role, derived in (("residual_space", pair.residual_space), ("functional_space", pair.functional_space)):
                section = AxisSectionOperator.of(derived, head)
                _require(section.mass == pytest.approx(head_mass, rel=1e-12), f"{name} {sorted(pair.node_tested)} {role}: mass {section.mass!r} against the head's {head_mass!r}")
                marginal = derived.without_axis(head)
                phi = np.random.default_rng(3).uniform(0.5, 1.5, marginal.shape)
                np.testing.assert_allclose(np.asarray(AxisRetractionOperator.of(derived, head).apply(section.apply(phi))), phi, rtol=1e-12, err_msg=f"{name} {role}")
                pullback = AxisRetractionOperator.of(derived, head).H
                np.testing.assert_allclose(np.asarray(AxisRetractionOperator.of(derived, head).apply(pullback.apply(phi))), head_mass * phi, rtol=1e-12, err_msg=f"{name} {role}: R(R^dagger phi) = mass phi")
                if derived.factor(head).chart is VarianceChart.DENSITY:  # the representative is the constant's own coefficients e_0 (the rule integrates every mode against 1)
                    e0 = np.zeros(int(np.prod(space.axis(head).shape)))
                    e0[0] = 1.0
                    np.testing.assert_allclose(np.asarray(AxisRetractionOperator.of(derived, head)._unit), e0, rtol=0, atol=1e-15, err_msg=f"{name} {sorted(pair.node_tested)} {role}")
                    dense += 1
                built += 1
    _require(pairs == 48, f"the census is 48 valid pairs, got {pairs}")
    _require(dense > 0, "no derived head slot was in the density chart")
    _require(built == 96, f"the census is 96 derived spaces, got {built}")
