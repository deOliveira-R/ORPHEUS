r"""Descent where a space holds only part of an identification, and where the dead coordinates are those of the form (rulings SQ108.1, SQ109).

An identification restricted to a space is the identification on the labels the space holds; a coordinate is dead where a factor of the form annihilates it, read factor by factor.
A law reads laws: it applies nothing and builds no operator.

The oracle of every leak row is spelled here from the weights: the dead coordinates are named by hand, so no row reads the kernel it judges from the code under test.
"""
from __future__ import annotations

import importlib
import pkgutil

import numpy as np
import pytest

import orpheus
from orpheus.numerics import operator as O
from orpheus.numerics.axis import Axis
from orpheus.numerics.coupled_system import CoupledOperator, CoupledSubstitutionOperator, SystemRestrictionOperator
from orpheus.numerics.declaration import Coord
from orpheus.numerics.direct_sum import DirectSumSpace
from orpheus.numerics.elementary_operators import DiagonalOperator, PermutationOperator, TraceRestrictionOperator
from orpheus.numerics.factor import Factor, Subquotient
from orpheus.numerics.identification import WHOLE, LabelIdentification
from orpheus.numerics.metric import DenseMetric, MetricSide
from orpheus.numerics.space import TensorSpace
from tests._harness import operator_ends as OE
from tests.gates.numerics import test_coupled_operator as toy
from tests.gates.numerics import test_one_adjoint as K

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
    r"""The toy coupled members with one zero weight each, and the ``space`` a production member has, without which the exact test cannot read an image."""
    A = toy._toy_space("alpha", (3,), np.array([1.0, 2.0, 0.0]))
    B = toy._toy_space("beta", (2,), np.array([3.0, 0.0]))
    monkeypatch.setattr(toy, "_SP_A", A)
    monkeypatch.setattr(toy, "_SP_B", B)
    monkeypatch.setattr(toy._AlphaField, "space", property(lambda _: A), raising=False)
    monkeypatch.setattr(toy._BetaField, "space", property(lambda _: B), raising=False)


@pytest.mark.catches("ERR-134")
@pytest.mark.parametrize("identification", [WHOLE, BOTH], ids=["whole", "both labels"])
@pytest.mark.parametrize("pattern", ["upper", "lower", "full"])
def test_a_grid_that_leaks_over_summands_holding_the_labels_in_part_is_refused(singular_toy, pattern: str, identification) -> None:
    grid = toy._grid(pattern, assemblable=False)
    assert _leaks(grid, DEAD, DEAD)
    assert grid.descends_by_law(identification) is not O.DescentVerdict.DESCENDS
    assert O.descent_verdict(grid, identification) is O.DescentVerdict.LEAKS
    assert isinstance(O.adjoint_refusal(grid, identification), O.NotDescending)


@pytest.mark.parametrize("verdict", list(O.DescentVerdict), ids=[v.value for v in O.DescentVerdict])
def test_a_verdict_has_no_truth_value(verdict) -> None:
    """Every member of an ``Enum`` is truthy by default, so ``if descent_verdict(...)`` would pass on ``LEAKS``."""
    with pytest.raises(TypeError, match="no truth value"):
        bool(verdict)


def _restricted_word():
    Va, Vb = _space(("alpha", OE.W_SING)), _space(("beta", [1.0, 2.0]))
    S = DirectSumSpace.of_pairs((("p", Va), ("q", Vb)))
    r = SystemRestrictionOperator(S, label="p")
    back = CoupledOperator(((OE._DenseOp(OE._MA, Va, Va),), (OE._DenseOp(np.ones((2, 3)), Va, Vb),)), domain=r.codomain, codomain=S)
    return Va, Vb, r, back


@pytest.mark.catches("ERR-134")
def test_an_identification_at_a_summand_keeps_the_labels_the_summand_holds() -> None:
    Va, Vb, _, _ = _restricted_word()
    assert BOTH.kernel(Va).dim == int(np.count_nonzero(np.asarray(OE.W_SING) == 0.0)) > 0
    assert BOTH.kernel(Vb).dim == 0
    assert LabelIdentification({"beta"}).kernel(Va).dim == 0
    assert BOTH.meets(Va) is not None  # ``meets`` answers for the whole identification, and keeps refusing


@pytest.mark.catches("ERR-134")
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


# ── a law reads laws: no application, no inverse built ────────────────


class _Count:
    def __init__(self, monkeypatch: pytest.MonkeyPatch) -> None:
        self.applications = self.inverses = 0
        apply, init = toy._Block.apply, O.InverseWrapMixin.__init__

        def counted_apply(block, x, /):
            self.applications += 1
            return apply(block, x)

        def counted_init(wrap, inner):
            self.inverses += 1
            init(wrap, inner)

        monkeypatch.setattr(toy._Block, "apply", counted_apply)
        monkeypatch.setattr(O.InverseWrapMixin, "__init__", counted_init)


def test_the_law_of_a_substitution_over_solve_only_diagonals_builds_no_inverse(singular_toy, monkeypatch: pytest.MonkeyPatch) -> None:
    substitution = toy._grid("upper", assemblable=False).inverse()
    assert isinstance(substitution, CoupledSubstitutionOperator)
    count = _Count(monkeypatch)
    assert substitution.descends_by_law(WHOLE) is None
    assert (count.applications, count.inverses) == (0, 0)
    count.inverses = 0  # the positive control of both spies: the dense inverse of a full grid is one inverse and applies the blocks
    toy._grid("full", assemblable=False).inverse()
    assert count.inverses == 1 and count.applications > 0


def test_the_law_of_the_inverse_of_a_word_of_full_grids_applies_nothing(monkeypatch: pytest.MonkeyPatch) -> None:
    word = toy._grid("full", assemblable=False) @ toy._grid("full", assemblable=False)
    inverse = O.InverseOperator(word)
    count = _Count(monkeypatch)
    inverse.descends_by_law(WHOLE)
    assert (count.applications, count.inverses) == (0, 0)


# ── the inverse: stated by the operator whose inverse it is (SQ111) ────


class _NotProvenInjective(K._Block):
    """A block whose forward is proven to descend and which states nothing of its injectivity, so nothing of its inverse."""

    is_injective = False


def _inverse_cases() -> "list[tuple[str, O.LinearOperator, bool]]":
    r"""``(name, forward, stated)``: ``stated`` is False on the falsifier of the forward's statement, where the answer is ``None``."""
    ok, leak = K._pair()
    bok, bleak = K._blocks()
    V = K._vs()
    bare = _NotProvenInjective(bok.M, bok.domain, bok.codomain)
    live = DiagonalOperator(np.array([2.0, 3.0, 5.0]), shape=(3,), spans=(0,), space=V)
    swap = _space(("g", [1.0, 0.0, 1.0]))
    # a 3-cycle is not its own inverse, so reading pi for its inverse changes the verdict here
    cycle = PermutationOperator(np.array([1, 2, 0]), domain=_space(("g", [0.0, 1.0, 1.0])), codomain=_space(("g", [1.0, 1.0, 0.0])))
    # keeps the dead slot; its transpose does not, so its adjoint under the empty label set has an inverse that leaks under WHOLE
    keeps = K._Lawful(np.array([[2.0, 0.0, 0.0], [1.0, 3.0, 1.0], [0.0, 0.0, 5.0]]), swap, swap)
    onto_singular = K._Lawful(np.diag([2.0, 3.0, 5.0]), _space(("g", [1.0, 1.0, 1.0])), swap)
    return [
        ("diagonal whose forward states no proof", live, False),
        ("permutation", PermutationOperator(np.array([2, 1, 0]), domain=swap, codomain=swap), True),
        ("leaking permutation", PermutationOperator(np.array([1, 0, 2]), domain=swap, codomain=swap), True),
        ("permutation that is not an involution", cycle, True),
        ("adjoint under another identification", keeps.adjoint(LabelIdentification(())), False),
        ("inverse of an inverse", onto_singular.inverse(), True),
        ("adjoint", ok.H, True),
        ("word", ok @ ok, True),
        ("word with a leaking factor", leak @ ok, False),
        ("one-term sum", 2.0 * ok, True),
        ("inverse", ok.inverse(), True),
        ("grid", K._grid([[bok, None], [bok, bok]]), True),
        ("grid with a leaking coupling", K._grid([[bok, None], [bleak, bok]]), False),
        ("grid whose diagonal states nothing of its inverse", K._grid([[bare, None], [bok, bok]]), False),
    ]


@pytest.mark.parametrize("name, forward, stated", _inverse_cases(), ids=[c[0] for c in _inverse_cases()])
def test_the_statement_of_an_inverse_is_the_exact_test_of_that_inverse(name: str, forward: O.LinearOperator, stated: bool) -> None:
    answer = forward.inverse_descends_by_law(WHOLE)
    if not stated:
        assert answer is None
        return
    assert answer is not None
    inverse = forward.inverse()
    assert answer.value == K._exact(inverse)


def _operator_classes() -> "set[type]":
    for info in pkgutil.walk_packages(orpheus.__path__, "orpheus."):
        if not info.name.startswith("orpheus.derivations"):
            importlib.import_module(info.name)

    def under(cls):
        for sub in cls.__subclasses__():
            yield sub
            yield from under(sub)

    return {c for c in under(O.LinearOperator) if c.__module__.startswith("orpheus.")}


#: The operators that admit an inverse and state nothing of it, each with the reason.
_SILENT_INVERSES = {
    "IdentityOperator": "metric-free: the reader answers",
    "TensorProductOperator": "no descent law on a tensor product",
    "FlattenedOperator": "the flattened view of an operator, judged by the exact test",
    "RadialCharacteristicOperator": "the ray system's diagonal block: its forms have no kernel, so the reader answers",
    "_DualOperator": "the inverse of a dual would need the dual law of the inverse, which no class states",
    "RealizedBoundary": "a realized array operator, never a diagonal block",
    "RealizedSum": "a realized array operator, never a diagonal block",
    "RankOneReemission": "a realized array operator, never a diagonal block",
    "ScaledOrdinatePermutation": "a realized array operator, never a diagonal block",
    "ZeroMap": "a realized array operator, never a diagonal block",
}


def test_every_operator_that_admits_an_inverse_states_it_or_is_listed() -> None:
    admits = {c for c in _operator_classes() if not getattr(c, "_is_protocol", False) and (hasattr(c, "inverse") or hasattr(c, "solve"))}
    states = {c for c in admits if c.inverse_descends_by_law is not O.LinearOperator.inverse_descends_by_law or c.is_injective is not O.LinearOperator.is_injective}
    silent = {c.__name__ for c in admits - states}
    assert silent == set(_SILENT_INVERSES), (sorted(silent - set(_SILENT_INVERSES)), sorted(set(_SILENT_INVERSES) - silent))
    assert {"OperatorProduct", "CoupledOperator", "StreamingCollisionOperator", "ScheduledInvertibleOperator", "DiagonalOperator", "MultiplicationOperator"} <= {c.__name__ for c in states}
