r"""G09e (rows 17, 18 and 19 of 7.10): the two production verbs of ``FourSpaces`` and the Step A helper (N09 spec 3.7, 6.10).

Row 17: ``FourSpaces.importance_source()`` is ``DualPairing(importance, node_tested)`` and ``response_flux()`` is ``DualPairing(response, node_tested)``, called as production methods: on N08's pair and on the real slab pair
``importance_source().right == source``, ``response_flux().right == flux`` and the two differ. Row 18 (ON09-U2): on N08's pair with an INTEGRATED test (or trial) on the node-tested label ``angular`` both verbs construct and evaluate,
bytewise against the hand oracle (``x / w`` where the left factor is integrated, ``w * x`` where it is a density; weights typed by hand), 400 of 400 draws in all. Row 19: the Step A helper
``tests.gates._true_ends.pairing_of(state_space)`` (ONE argument, R16) builds ``DualPairing(state.dual().riesz(on={angular, spatial}), {angular})`` and its partner is the residual space of the pair built on that importance (the source space the true ends will give the operator, #707; it is not the operator's codomain today). The importance literal is the one ``_pairing_real.four`` spells, so this row witnesses the helper's arity and routing, not an independent derivation.

Reading at the base tip ``e03c2a741``: rows 17 and 18 red, ``AttributeError: 'FourSpaces' object has no attribute 'importance_source'``; row 19 red, ``ModuleNotFoundError: No module named 'orpheus.numerics.pairing'`` (its first statement reads the class under test).
Exact on any host.
"""

from __future__ import annotations

from typing import cast

import numpy as np
import pytest

from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.factor import Factor, Variance
from orpheus.numerics.space import TensorSpace
from orpheus.numerics.trial_test import TrialTest
from tests.gates._true_ends import pairing_of
from tests.gates.cross_method.w1 import _pairing_real as real
from tests.gates.numerics.w1 import _pair_probe as pp
from tests.gates.numerics.w1 import _pairing_probe as pr
from tests.gates.numerics.w1._pair_probe import F, I, M, fn3, trial3
from tests.gates.numerics.w1._pairing_probe import ANG, W
from orpheus.transport.four_spaces import FourSpaces

pytestmark = pytest.mark.foundation


def _n08_four() -> FourSpaces:
    return FourSpaces(TrialTest(trial3(), fn3(), ANG))


@pytest.mark.parametrize("which", ["n08", "slab"])
@pytest.mark.verifies("spaces-pairing-derived")
def test_row17_the_two_verbs_are_the_pairings_of_the_two_spaces(which: str) -> None:
    fs = _n08_four() if which == "n08" else real.four()
    a, b = fs.importance_source(), fs.response_flux()
    cls = pr.pairing_class()
    assert a == cls(fs.importance, fs.pair.node_tested) and b == cls(fs.response, fs.pair.node_tested)
    assert a.right == fs.source and b.right == fs.flux
    assert a != b


def _integrated_pair(side: str) -> TrialTest:
    def angular(space: TensorSpace, kind: object) -> TensorSpace:
        return TensorSpace.of_axes(*[Factor(f.axis, Variance(kind, I), f.sk) if f.axis.label == "angular" else f for f in space.factors])  # type: ignore[arg-type]

    return TrialTest(trial3(), angular(fn3(), F), ANG) if side == "test" else TrialTest(angular(trial3(), M), fn3(), ANG)


@pytest.mark.parametrize("side", ["test", "trial"])
@pytest.mark.verifies("spaces-pairing-value")
def test_row18_an_integrated_factor_on_the_node_tested_label_constructs_and_evaluates(side: str) -> None:
    fs = FourSpaces(_integrated_pair(side))
    g, bad, n = np.random.default_rng(11), 0, 0
    for verb, left in ((fs.importance_source, fs.importance), (fs.response_flux, fs.response)):
        p = verb()
        chart = cast(TensorSpace, left).factor("angular").chart
        wl = W.reshape((4,) + (1,) * (len(left.shape) - 1))
        for _ in range(100):
            x, y = g.normal(size=left.shape), g.normal(size=p.right.shape)
            bad += p(x, y) != float(np.sum(((x / wl) if chart is I else (wl * x)) * y))
            n += 1
    assert n == 200 and bad == 0, f"{bad} of {n} values differ from the hand oracle"


def test_row19_the_step_a_helper_builds_the_pairing_from_the_operators_end() -> None:
    cls, flux = pr.pairing_class(), real.flux_space()
    four = real.four()
    h = pairing_of(flux)
    lit = cls(flux.dual().riesz(on={"angular", "spatial"}), frozenset({"angular"}))
    assert h == lit
    assert h.right == four.source
    assert h != cls(four.importance, frozenset())
