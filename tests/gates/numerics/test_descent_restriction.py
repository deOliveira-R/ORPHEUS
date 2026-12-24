r"""Descent where a space holds only part of an identification, and where the dead coordinates are those of the form (rulings SQ108.1, SQ109).

An identification restricted to a space is the identification on the labels the space holds; a coordinate is dead where a factor of the form annihilates it, read factor by factor.
The oracle of every leak row is spelled here from the weights: the dead coordinates are named by hand, so no row reads the kernel it judges from the code under test.
"""
from __future__ import annotations

import numpy as np
import pytest

from orpheus.numerics import operator as O
from orpheus.numerics.axis import Axis
from orpheus.numerics.coupled_system import CoupledOperator, SystemRestrictionOperator
from orpheus.numerics.declaration import Coord
from orpheus.numerics.direct_sum import DirectSumSpace
from orpheus.numerics.elementary_operators import PermutationOperator, TraceRestrictionOperator
from orpheus.numerics.factor import Factor, Subquotient
from orpheus.numerics.identification import WHOLE, LabelIdentification
from orpheus.numerics.metric import DenseMetric, MetricSide
from orpheus.numerics.space import TensorSpace
from tests._harness import operator_ends as OE
from tests.gates.numerics import test_coupled_operator as toy

pytestmark = pytest.mark.foundation

BOTH = LabelIdentification({"alpha", "beta"})
#: The dead coordinates of the toy sum ``alpha(3) + beta(2)`` with one zero weight in each summand.
DEAD = (2, 4)


def _space(*factors) -> TensorSpace:
    return TensorSpace.of_axes(*(Factor(OE._axis(label, weights), OE._DV, OE._subquotient(weights)) for label, weights in factors))


def _leaks(op: O.LinearOperator, dead_in: tuple[int, ...], dead_out: tuple[int, ...]) -> bool:
    r"""Whether some dead coordinate of the domain is sent outside the dead coordinates of the codomain."""
    V, W = op.domain, op.codomain
    for j in dead_in:
        image = np.asarray(op.apply(V.member(np.eye(V.n_coordinates)[j])).to_flat(), dtype=float)
        image[list(dead_out)] = 0.0
        if np.any(np.abs(image) > 1e-9):
            return True
    return False


@pytest.fixture
def singular_toy(monkeypatch: pytest.MonkeyPatch):
    r"""The toy coupled members with one zero weight each."""
    monkeypatch.setattr(toy, "_SP_A", toy._toy_space("alpha", (3,), np.array([1.0, 2.0, 0.0])))
    monkeypatch.setattr(toy, "_SP_B", toy._toy_space("beta", (2,), np.array([3.0, 0.0])))


@pytest.mark.parametrize("pattern", ["upper", "lower", "full"])
def test_a_grid_whose_summands_hold_the_labels_in_part_is_not_proven_to_descend(singular_toy, pattern: str) -> None:
    grid = toy._grid(pattern, assemblable=False)
    assert _leaks(grid, DEAD, DEAD)
    assert grid.descends_by_law(BOTH) is not O.DescentVerdict.DESCENDS
    # the toy members feed no exact test, so the fold has no measurement to add to the silent law
    assert O.descent_verdict(grid, BOTH) is not O.DescentVerdict.DESCENDS


def _restricted_word():
    Va, Vb = _space(("alpha", OE.W_SING)), _space(("beta", [1.0, 2.0]))
    S = DirectSumSpace.of_pairs((("p", Va), ("q", Vb)))
    r = SystemRestrictionOperator(S, label="p")
    back = CoupledOperator(((OE._DenseOp(OE._MA, Va, Va),), (OE._DenseOp(np.ones((2, 3)), Va, Vb),)), domain=r.codomain, codomain=S)
    return Va, Vb, r, back


def test_an_identification_at_a_summand_keeps_the_labels_the_summand_holds() -> None:
    Va, Vb, _, _ = _restricted_word()
    assert BOTH.kernel(Va).dim == int(np.count_nonzero(np.asarray(OE.W_SING) == 0.0)) > 0
    assert BOTH.kernel(Vb).dim == 0
    assert LabelIdentification({"beta"}).kernel(Va).dim == 0
    assert BOTH.meets(Va) is not None  # ``meets`` answers for the whole identification, and keeps refusing


def test_a_word_through_a_restriction_is_not_proven_under_both_labels() -> None:
    Va, _, r, back = _restricted_word()
    (j,) = np.flatnonzero(np.asarray(OE.W_SING) == 0.0)
    word = back @ r
    # the word sends x_p to (M x_p, 1 x_p): the dead coordinate of ``a`` reaches the live ones of ``p``
    assert np.any(np.delete(OE._MA[:, j], j) != 0.0)
    assert O.descent_verdict(word, BOTH) is not O.DescentVerdict.DESCENDS
    # the restriction itself descends: its codomain keeps the labels of its summand
    assert r.descends_by_law(BOTH) is O.DescentVerdict.DESCENDS


# ── dead coordinates: the form's, factor by factor ────────────────────


def test_a_weight_product_that_underflows_is_not_a_dead_coordinate() -> None:
    V = _space(("g", [1.0, 1.0, 0.0]), ("o", [1.0]))
    W = _space(("g", [1e-200] * 3), ("o", [1e-200]))
    gather = TraceRestrictionOperator(np.arange(3), 3, 0, domain=V, codomain=W)
    assert gather.descends_by_law(WHOLE) is O.DescentVerdict.LEAKS
    assert isinstance(O.adjoint_refusal(gather, WHOLE), O.NotDescending)


def test_a_negative_weight_is_not_a_dead_coordinate() -> None:
    V, W = _space(("g", [-1.0, 1.0])), _space(("g", [1.0]))
    assert TraceRestrictionOperator(np.array([0]), 2, 0, domain=V, codomain=W).descends_by_law(WHOLE) is O.DescentVerdict.DESCENDS


def test_a_gather_under_a_label_set_reads_the_dead_coordinates_of_those_labels() -> None:
    V, W = _space(("g", [1.0, 1.0]), ("o", [1.0, 0.0])), _space(("g", [1.0]), ("o", [1.0, 1.0]))
    gather = TraceRestrictionOperator(np.array([0]), 2, 0, domain=V, codomain=W)
    assert gather.descends_by_law(WHOLE) is O.DescentVerdict.LEAKS
    assert gather.descends_by_law(LabelIdentification({"g"})) is O.DescentVerdict.DESCENDS


def test_a_dense_factor_states_its_dead_coordinates_when_its_kernel_is_a_coordinate_set() -> None:
    form = DenseMetric.of(np.diag([2.0, 3.0, 0.0]), kernel=Coord(3, (2,)), side=MetricSide.METRIC)
    axis = Axis.on_finite_set("g", (3,), form)
    V = TensorSpace.of_axes(Factor(axis, OE._DV, Subquotient(Coord(3, (0, 1, 2)), Coord(3, (2,)))))
    W = _space(("g", [1.0, 1.0]))
    assert WHOLE.kernel(V) == Coord(3, (2,))
    gather = TraceRestrictionOperator(np.array([0, 2]), 3, 0, domain=V, codomain=W)
    assert gather.descends_by_law(WHOLE) is O.DescentVerdict.LEAKS


def test_an_adjoint_taken_under_one_identification_is_not_proven_under_another() -> None:
    V = OE._space1(OE.W_SING)
    A = OE._DenseOp(np.arange(1.0, 10.0).reshape(3, 3), V, V)
    adjoint = A.adjoint(LabelIdentification(()))
    assert adjoint.descends_by_law(WHOLE) is None
    assert O.descent_verdict(adjoint, WHOLE) is O.DescentVerdict.LEAKS


# ── the permutation is the gather with sigma = pi ─────────────────────


@pytest.mark.parametrize("codomain_weights, rows, leaks", [([1.0, 0.0, 1.0], [2, 1, 0], False), ([0.0, 1.0, 1.0], [0, 2, 1], True)])
def test_a_permutation_on_a_singular_space_is_judged(codomain_weights, rows, leaks: bool) -> None:
    V = _space(("g", [1.0, 0.0, 1.0]), ("o", [1.0, 1.0]))
    W = _space(("g", codomain_weights), ("o", [1.0, 1.0]))
    P = PermutationOperator(np.array(rows), domain=V, codomain=W)
    expected = O.DescentVerdict.LEAKS if leaks else O.DescentVerdict.DESCENDS
    assert P.descends_by_law(WHOLE) is expected
    assert P.dual().descends_by_law(WHOLE) is O.descent_verdict(P.dual(), WHOLE) is not None
    assert isinstance(O.adjoint_refusal(P, WHOLE), O.NotDescending) is leaks
    if not leaks:
        assert P.H is not None


# ── metric-free implies descends ──────────────────────────────────────


@pytest.mark.parametrize("make", [lambda I: I & I, lambda I: (2.0 * I) & I], ids=["I&I", "2I&I"])
def test_a_metric_free_operator_with_no_ends_is_judged_without_them(make) -> None:
    op = make(O.IdentityOperator())
    assert O.descent_verdict(op, WHOLE) is O.DescentVerdict.DESCENDS
    assert op.H.is_invertible
    assert op.H.inverse() is not None
