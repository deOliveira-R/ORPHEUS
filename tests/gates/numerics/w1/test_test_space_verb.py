r"""G11e (N11a, spec 7.12; rulings R18, R29, R35, R45): the verb ``functions()`` returns the space of nodal functions on the factors of ``V``.

In each slot's Klein orbit the verb picks the ``(FUNCTION, DENSITY)`` element, with the subquotient that the density chart reads, ``Factor._density_partner()``: the input's on a density slot and its dual on an integrated one. On a formless
slot (orbit ``{slot, dual}``) the element is ``FormlessVariance.FUNCTION``. The name ``functions`` is ``[R]`` (6.12 outcome 1).

Fixtures (six hand spaces of ``_pair_probe``, no production module): ``trial3()`` (angular 4 / energy 3 formless / spatial 3), ``two(trial3())``, ``nested(trial3())``, the trace summand of ``test_trial_test_trace_summand.py`` (its angular factor is
a quotient, dimension 8 of 16), a space whose spatial slot is ``(MEASURE, INTEGRATED)`` (G08b's moment layout), and the integrated-quotient space of R29: ``pp.diag_axis("angular", (0.7, 0.0, 1.3, 2.1))`` as
``Factor(ax, Variance(MEASURE, DENSITY), Subquotient(Coord(4, (0, 1, 2, 3)), Coord(4, (1,))))`` then ``.riesz()``, beside a formless energy slot (on it the kept subquotient and the law disagree). Rows: (i) the cells against the hand
spelling ``fn3()`` of N08 and the literal ``(FUNCTION, DENSITY)``, on the tensor arm and on both sums; (ii) ``V.functions() == V.dual().riesz(on=L)``, ``L`` the formed labels reading ``INTEGRATED`` in ``V.dual()``, on the six spaces;
(iii) idempotence and forgetting the input variance; (iv) labels, shapes, axes kept slot by slot and the subquotient the density partner's; (v) a formless slot stays formless; (vi) ``TrialTest.nodal(V, frozenset())`` (the derived door: the pair of a trial with ``V.functions()``) constructs on
``trial3()`` and is refused ("trial and test kinds must be opposite") on ``trial3().dual()``. Every comparison is an equality of spaces, enums or integers (exact on any host).

Reading at the base tip ``ce3dbc998``: every row red by ``AttributeError`` (``functions`` is absent on ``TensorSpace`` and on ``DirectSumSpace``); the alternative names ``test_functions``, ``nodal`` and ``test_space`` are absent too (a witness
that the red is the name of 7.12 and no other). The cell values are green by derivation today (M4 item 5), so no behavioural red precedes the verb.


Recorded run at the base tip (``python -O -m pytest``, the nine files together, ``scratch/ontology/w1/open/N11/gates/run_tip.log``): this file 32 rows, 31 red (31 by AttributeError naming functions (the one green row is the fixture witness)), 1 green (the witnesses listed above)."""

from __future__ import annotations

import re

import pytest

from orpheus.numerics.declaration import Coord
from orpheus.numerics.direct_sum import DirectSumSpace
from orpheus.numerics.factor import Factor, FormlessVariance, Kind, Subquotient, Variance
from orpheus.numerics.space import TensorSpace
from tests.gates.numerics.w1 import _pair_probe as pp
from tests.gates.numerics.w1 import _source_probe as sp
from tests.gates.numerics.w1._pair_probe import D, F, I, M, cell, fn3, nested, trial3, two
from tests.gates.numerics.w1.test_trial_test_trace_summand import _summand as trace_summand

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/numerics/w1/test_trial_test_twelve_cells.py")]


def _moment_layout() -> TensorSpace:
    return TensorSpace.of_axes(
        Factor(pp.ANGULAR, Variance(M, D), pp.whole(pp.ANGULAR)),
        Factor(pp.ENERGY, FormlessVariance.MEASURE, pp.whole(pp.ENERGY)),
        Factor(pp.SPATIAL, Variance(M, I), pp.whole(pp.SPATIAL)),
    )


def _integrated_quotient() -> TensorSpace:
    ax = pp.diag_axis("angular", (0.7, 0.0, 1.3, 2.1))
    dens = Factor(ax, Variance(M, D), Subquotient(Coord(4, (0, 1, 2, 3)), Coord(4, (1,))))
    return TensorSpace.of_axes(dens.riesz(), Factor(pp.ENERGY, FormlessVariance.MEASURE, pp.whole(pp.ENERGY)))


SPACES = {
    "trial3": trial3,
    "two": lambda: two(trial3()),
    "nested": lambda: nested(trial3()),
    "trace_summand": trace_summand,
    "moment_layout": _moment_layout,
    "integrated_quotient": _integrated_quotient,
}
NAMES = list(SPACES)


def _leaves(V):
    if isinstance(V, DirectSumSpace):
        return [leaf for _, s in V.summands for leaf in _leaves(s)]
    return [V]


def _law(V):
    """``V.dual().riesz(on=L)``, ``L`` the formed labels whose slot reads ``INTEGRATED`` in ``V.dual()``."""
    Vd = V.dual()
    L = {lab for leaf in _leaves(Vd) for lab in leaf.formed_labels if cell(leaf, lab)[1] is I}
    return Vd.riesz(on=L)


def test_the_name_of_the_verb_is_the_specifications() -> None:
    """The red is the name of 7.12: ``functions`` is the verb on both arms."""
    for arm in (TensorSpace, DirectSumSpace):
        assert hasattr(arm, "functions"), f"{arm.__name__} has no verb functions"


@pytest.mark.verifies("spaces-test-space-verb")
@pytest.mark.parametrize("name", ["trial3", "two", "nested"])
def test_the_cells_are_the_hand_spelling(name: str) -> None:
    V = SPACES[name]()
    hand = {"trial3": fn3, "two": lambda: two(fn3()), "nested": lambda: nested(fn3())}[name]()
    got = V.functions()
    assert got == hand, f"{name}: functions() is not the hand spelling of the test space"
    for leaf in _leaves(got):
        for lab in leaf.labels:
            f = leaf.factor(lab)
            if lab == "energy":
                assert f.variance is FormlessVariance.FUNCTION, f"{name} energy: {f.variance!r}"
            else:
                assert cell(leaf, lab) == (F, D), f"{name} {lab}: {cell(leaf, lab)}"


@pytest.mark.verifies("spaces-test-space-verb")
@pytest.mark.parametrize("name", NAMES)
def test_it_is_the_dual_riesz_on_the_integrated_labels(name: str) -> None:
    V = SPACES[name]()
    assert V.functions() == _law(V), f"{name}: functions() differs from V.dual().riesz(on=L)"


@pytest.mark.verifies("spaces-test-space-verb")
@pytest.mark.parametrize("name", NAMES)
def test_it_is_idempotent_and_forgets_the_input_variance(name: str) -> None:
    V = SPACES[name]()
    fV = V.functions()
    assert fV.functions() == fV, f"{name}: not idempotent"
    assert V.dual().functions() == fV, f"{name}: V.dual().functions() differs from V.functions()"


def test_the_moment_layout_gives_the_same_cells() -> None:
    V = _moment_layout()
    for leaf in _leaves(V.functions()):
        assert [cell(leaf, lab) for lab in ("angular", "spatial")] == [(F, D), (F, D)], "the moment layout's cells"


@pytest.mark.verifies("spaces-test-space-verb")
@pytest.mark.parametrize("name", NAMES)
def test_labels_shapes_axes_kept_and_the_subquotient_is_the_density_partners(name: str) -> None:
    V = SPACES[name]()
    got = V.functions()
    assert V.shape == got.shape, f"{name}: the shape changed"
    for src, out in zip(_leaves(V), _leaves(got)):
        assert src.labels == out.labels, f"{name}: the labels changed"
        for f, g in zip(src.factors, out.factors):
            assert g.axis == f.axis, f"{name} {f.axis.label}: the axis changed"
            assert g.sk == f._density_partner(), f"{name} {f.axis.label}: the subquotient is not the density partner's"
            if isinstance(f.variance, Variance):
                want = f.sk if f.chart is D else f.sk.dual()
                assert g.sk == want, f"{name} {f.axis.label}: the subquotient is not the input's on a density slot and its dual on an integrated one"


def test_the_integrated_quotient_slot_discriminates_the_kept_subquotient_from_the_law() -> None:
    """A witness (green today, no verb needed): on the integrated-quotient slot the kept subquotient is not the law's, so the fixture can tell the two spellings apart."""
    V = _integrated_quotient()
    f = V.factor("angular")
    kept = Factor(f.axis, Variance(F, D), f.sk)
    assert not f.sk.is_whole, "the integrated-quotient slot is not whole"
    assert kept != _law(V).factor("angular"), "the kept subquotient agrees with the law on the discriminating fixture (it must not)"


@pytest.mark.verifies("spaces-test-space-verb")
def test_the_verb_follows_the_law_on_the_integrated_quotient_slot() -> None:
    V = _integrated_quotient()
    assert V.functions().factor("angular") == _law(V).factor("angular"), "functions() does not follow the law on the discriminating fixture"


@pytest.mark.parametrize("name", NAMES)
def test_a_formless_slot_stays_formless(name: str) -> None:
    V = SPACES[name]()
    for leaf in _leaves(V.functions()):
        assert isinstance(leaf.factor("energy").variance, FormlessVariance), f"{name}: the energy slot is no longer formless"


@pytest.mark.verifies("spaces-test-space-verb")
def test_the_derived_pair_is_legal_iff_the_trial_is_a_measure_space() -> None:
    V = trial3()
    pair = pp.pair_class().nodal(V, frozenset())
    assert pair.trial is V and pair.test == V.functions() and pair.node_tested == frozenset(), "the derived door builds the pair of the trial with its nodal functions"
    with pytest.raises(ValueError, match=re.escape("trial and test kinds must be opposite")):
        W = V.dual()
        pp.pair_class().nodal(W, frozenset())


def test_the_variance_arms_answer_functions_and_the_factor_dispatches_on_them() -> None:
    """``Factor.functions`` reads the variance's own ``functions()`` and holds no ``isinstance`` of its own: ``isinstance(..., FormlessVariance)`` calls in ``orpheus/`` number 3 (the tagged guard of ``Factor.__post_init__`` and the two of ``space.py``), with the planted fourth read."""
    import ast

    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.factor import FormlessVariance, Kind, Variance

    assert FormlessVariance.MEASURE.functions() is FormlessVariance.FUNCTION and FormlessVariance.FUNCTION.functions() is FormlessVariance.FUNCTION
    assert Variance(Kind.MEASURE, VarianceChart.INTEGRATED).functions() == Variance(Kind.FUNCTION, VarianceChart.DENSITY)

    def census(texts: dict[str, str]) -> int:
        n = 0
        for text in texts.values():
            for c in ast.walk(ast.parse(text)):
                if isinstance(c, ast.Call) and getattr(c.func, "id", None) == "isinstance" and len(c.args) == 2 and "FormlessVariance" in ast.dump(c.args[1]):
                    n += 1
        return n

    texts = {str(p.relative_to(sp.ORPHEUS)): p.read_text() for p in sorted(sp.ORPHEUS.rglob("*.py"))}
    planted = dict(texts, **{"numerics/factor.py": sp.with_function_appended(texts["numerics/factor.py"], "def _planted(v):\n    return isinstance(v, FormlessVariance)")})
    assert census(planted) == census(texts) + 1, "control: a planted isinstance read is counted"
    assert census(texts) == 3, f"isinstance(..., FormlessVariance) reads in orpheus/: {census(texts)}"
