r"""G09b (rows 1, 2, 3, 5, 13, 14 and 15 of 7.10): the object ``DualPairing(left, on)``: its partner is derived, its ``on`` is parsed by the space algebra, its verbs are one body, and it holds no arm door (N09 spec 3.7).

Row 1: two dataclass fields (``left``, ``on``), ``right`` a ``cached_property`` whose one statement is ``return self.left.riesz(on=self.on).dual()``, and the partner equals the hand-derived spaces of N08's pair.
Row 1b: the member class of ``right`` over the Klein population follows the carrier (16 Covector against Member, 4 and 4 with ``on`` empty, 40 sum cases refused). Row 2 (the Klein law that makes the derivation one spelling): ``riesz(on).dual() == dual().riesz(on)`` on 64 ``(space, on)`` cases of 18 spaces; its tooth is a mutation of ``Factor`` outside this file (the battery's A3); the two controls here are that the population reaches a subquotient that a flip changes (so such a mutation can bite) and that the partner depends on the label set. It holds at the base tip by design: it is a property of ``Factor``. Row 3: a label with no form is refused by ``riesz`` itself with ``riesz``'s own message (the pairing adds none).
Row 5: ``on`` is parsed by ``factor_labels_in`` (a ``list`` becomes the ``frozenset``, a ``str`` is a ``TypeError``, an unknown label a ``KeyError``), equality and hash on ``(left, on)``. Row 13: ``__call__`` is
``return self.covector(x).evaluate(y)`` and ``Covector.evaluate`` names no ``DualPairing``. Row 14: ``covector`` values (bytewise ``flat_on``), space (``right.dual()``), and the delegation by ``ast``. Row 15: no arm door in the
module (the one-metric-home gate's own predicate, run on the module text).

Reading at the base tip ``e03c2a741``: rows 1, 3, 5, 13, 14, 15 red with ``ModuleNotFoundError: No module named 'orpheus.numerics.pairing'``; row 2 holds. Exact on any host: raises, equalities of spaces, bytes of computations.
"""

from __future__ import annotations

import ast
import dataclasses
import functools
import inspect
from typing import Any

import numpy as np
import pytest

from orpheus.numerics.declaration import Coord
from orpheus.numerics.direct_sum import DirectSumSpace
from orpheus.numerics.factor import Subquotient
from orpheus.numerics.space import Covector
from orpheus.numerics.trial_test import TrialTest
from tests.gates.numerics.w1 import _pair_probe as pp
from tests.gates.numerics.w1 import _pairing_probe as pr
from tests.gates.numerics.w1._pair_probe import D, I
from tests.gates.numerics.w1._pairing_probe import ANG, fn3, trial3
from tests.gates.numerics.w1.test_one_metric_home import doors

pytestmark = pytest.mark.foundation


def _pair() -> TrialTest:
    return TrialTest(trial3(), fn3(), ANG)


def _class_node(source: str, name: str) -> ast.ClassDef:
    return next(n for n in ast.parse(source).body if isinstance(n, ast.ClassDef) and n.name == name)


def _body(node: ast.AST) -> list[str]:
    """The statements of a function without its docstring, unparsed."""
    return [ast.unparse(s) for s in node.body if not (isinstance(s, ast.Expr) and isinstance(s.value, ast.Constant))]  # type: ignore[attr-defined]


def _method(source: str, cls: str, name: str) -> ast.FunctionDef:
    return next(n for n in _class_node(source, cls).body if isinstance(n, ast.FunctionDef) and n.name == name)


@pytest.mark.verifies("spaces-pairing-derived")
def test_row1_right_is_derived_not_a_field() -> None:
    cls = pr.pairing_class()
    assert [f.name for f in dataclasses.fields(cls)] == ["left", "on"], "the pairing stores two fields and nothing else"
    assert isinstance(cls.__dict__["right"], functools.cached_property), "right is a cached_property, not a field"
    assert _body(_method(pr.pairing_module_source(), "DualPairing", "right")) == ["return self.left.riesz(on=self.on).dual()"], "right is one statement"


@pytest.mark.verifies("spaces-pairing-derived")
def test_row1_the_partner_of_the_pair_is_the_derived_space() -> None:
    pair, cls = _pair(), pr.pairing_class()
    assert cls(pair.test, ANG).right == pair.residual_space
    assert cls(pair.functional_space, ANG).right == pair.trial
    assert cls(pair.trial, frozenset()).right == pair.trial.dual(), "an empty on is the canonical pairing with the plain dual"


@pytest.mark.verifies("spaces-pairing-derived")
def test_row2_riesz_dual_equals_dual_riesz_on_the_population() -> None:
    pop = pr.klein_population()
    cases = [(s, on) for s in pop for on in pr.subsets(pr.formed_of(s))]
    bad = [on for s, on in cases if s.riesz(on=on).dual() != s.dual().riesz(on=on)]
    assert len(pop) == 18 and len(cases) >= 64, f"the population shrank: {len(pop)} spaces, {len(cases)} cases"
    assert not bad, f"the two spellings of the partner disagree on {len(bad)} of {len(cases)} cases"


def test_row2_control_the_law_reaches_a_subquotient_flip() -> None:
    """The law's tooth is a mutation of ``Factor.riesz`` or ``dual`` (the battery's A3), which lives outside this file; this control is what lets such a mutation bite: the population holds quotient spaces whose
    subquotient is NOT its own dual under the flip, on both kinds, so a variance-dependent subquotient flip changes one side of the law and not the other."""
    quotients = [s for s in pr.klein_population() if any(f.sk != f.sk.dual() for leaf in pr.leaves(s) for f in leaf.factors)]
    kinds = {f.kind for s in quotients for leaf in pr.leaves(s) for f in leaf.factors if f.sk != f.sk.dual()}
    assert len(quotients) >= 4 and len(kinds) == 2, f"{len(quotients)} spaces with a self-non-dual subquotient, kinds {sorted(k.name for k in kinds)}"


def test_row2_control_the_partner_depends_on_the_label_set() -> None:
    n = dis = 0
    for s in pr.klein_population():
        subs = pr.subsets(pr.formed_of(s))
        for a in subs:
            for b in subs:
                if a != b:
                    n += 1
                    dis += s.riesz(on=a).dual() != s.dual().riesz(on=b)
    assert n > 0 and dis > 0, f"the partner never depends on the label set: {dis} of {n}"


@pytest.mark.verifies("spaces-pairing-derived")
def test_row2b_the_partners_subquotient_is_the_hand_annihilator_rule() -> None:
    """The partner ``riesz(on).dual()`` of a quotient factor ``V/Coord{3}`` (``S = R^4``, ``K = Coord{3}`` on ``R^4``) has its subquotient written here from the rule and not computed by ``riesz`` or ``dual``: ``riesz`` and
    ``dual`` each replace ``(S, K)`` by ``(K^perp, S^perp)``, so a label in ``on`` (one ``riesz``, one ``dual``) returns ``(S, K)`` and a label not in ``on`` (one ``dual``) gives ``(K^perp, S^perp) = (Coord{0,1,2}, 0)``.
    Population: the four quotient spaces (function and measure, density and integrated) with ``on`` the label and empty, 8 cases; mutants A1 (``Factor.dual`` keeps the subquotient) and A2 (``Factor.riesz`` keeps it) are the
    teeth (A1 moves 8 of 8, A2 4 of 8). The control: the population holds a factor whose subquotient the flip changes (the hand dual differs from the factor's own)."""
    own = Subquotient(Coord(4, (0, 1, 2, 3)), Coord(4, (3,)))
    flipped = Subquotient(Coord(4, (0, 1, 2)), Coord(4, ()))
    assert own != flipped, "control: the flip changes this subquotient"
    cases = [(sp, on) for chart in (D, I) for sp in pr.quotient_spaces(chart) for on in (frozenset({"a"}), frozenset())]
    assert len(cases) == 8
    bad = []
    for sp, on in cases:
        assert sp.factors[0].sk == own, "the population's factor carries the declared subquotient"
        want = own if on else flipped
        got = pr.pairing_class()(sp, on).right.factors[0].sk
        if got != want:
            bad.append((sorted(on), got))
    assert not bad, f"the partner's subquotient differs from the hand rule on {len(bad)} of {len(cases)} cases: {bad[:2]}"


@pytest.mark.verifies("spaces-pairing-derived")
def test_row1b_the_member_class_of_right_follows_the_carrier_over_the_population() -> None:
    """The class of ``member`` is decided by the carrier of the space (``CarrierSpec``, W3), not stated by the derivation order. Over the Klein population (64 cases, 40 of them on sums), as read at the verification:
    on a tensor space with ``on`` non-empty (16 cases) ``right.member`` is a ``Covector`` and ``dual().riesz(on).member`` a plain ``Member``; with ``on`` empty (8 cases) the two spellings are one space and mint a
    ``Covector`` on 4 and a ``Member`` on 4; ``right.dual().member`` is a ``Member`` on 20 of the 24 tensor cases and a ``Covector`` on the 4 empty-``on`` ones; a direct sum refuses either mint on all 40. A mutation
    of the derivation order (mutant Q4) moves the 16: the partner is read from the pairing's own ``right``, so the row reddens under it."""
    import collections

    def cls(sp: Any) -> str:
        try:
            return type(sp.member(np.zeros(sp.shape))).__name__
        except RuntimeError:
            return "refused"

    c: collections.Counter[tuple[str, bool, str, str, str]] = collections.Counter()
    for s in pr.klein_population():
        arm = "sum" if isinstance(s, DirectSumSpace) else "tensor"
        for on in pr.subsets(pr.formed_of(s)):
            r = pr.pairing_class()(s, on).right
            c[(arm, bool(on), cls(r), cls(s.dual().riesz(on=on)), cls(r.dual()))] += 1
    assert dict(c) == {
        ("sum", False, "refused", "refused", "refused"): 10,
        ("sum", True, "refused", "refused", "refused"): 30,
        ("tensor", False, "Covector", "Covector", "Member"): 4,
        ("tensor", False, "Member", "Member", "Covector"): 4,
        ("tensor", True, "Covector", "Member", "Member"): 16,
    }, dict(c)


@pytest.mark.verifies("spaces-pairing-derived")
def test_row3_a_formless_label_is_refused_by_riesz_with_its_own_message() -> None:
    cls = pr.pairing_class()
    with pytest.raises(ValueError) as want:
        trial3().riesz(on={"energy"})
    with pytest.raises(ValueError) as got:
        cls(trial3(), frozenset({"energy"}))
    assert str(got.value) == str(want.value), "the pairing adds no check and no message for a label with no form"
    assert "riesz is not defined" in str(got.value)
    with pytest.raises(ValueError, match="riesz is not defined"):
        cls(fn3(), frozenset({"energy"}))
    assert cls(trial3(), ANG).on == ANG


@pytest.mark.verifies("spaces-pairing-derived")
def test_row5_on_is_parsed_by_the_space_algebra() -> None:
    cls, imp = pr.pairing_class(), fn3()
    p, q = cls(imp, ["angular"]), cls(imp, ANG)
    assert p == q and hash(p) == hash(q), "equal and hash equal on (left, on)"
    assert p.on == ANG and isinstance(p.on, frozenset)
    assert cls(imp, ANG) != cls(imp, frozenset({"spatial"})), "pairings differing in on alone are unequal"
    with pytest.raises(TypeError, match="not the string"):
        cls(imp, "angular")
    with pytest.raises(KeyError, match="unknown factor labels"):
        cls(imp, {"ghost"})


@pytest.mark.verifies("spaces-pairing-value")
def test_row13_call_is_one_body() -> None:
    src = pr.pairing_module_source()
    assert _body(_method(src, "DualPairing", "__call__")) == ["return self.covector(x).evaluate(y)"]
    evaluate = inspect.getsource(Covector.evaluate)
    assert "DualPairing" not in evaluate, "Covector.evaluate names no pairing: with both sentences the two verbs would recurse"


@pytest.mark.verifies("spaces-pairing-value")
def test_row14_covector_values_space_and_delegation() -> None:
    cls, imp = pr.pairing_class(), fn3()
    pair = _pair()
    p = cls(imp, ANG)
    x = np.random.default_rng(1).normal(size=imp.shape)
    c = p.covector(x)
    assert isinstance(c, Covector)
    assert c.values.tobytes() == np.asarray(imp.flat_on(x, ANG)).tobytes()
    assert c.space == pair.residual_space.dual()
    ps, sp = cls(pr.sum_of(imp), ANG), pr.sum_of(imp)
    xs = np.random.default_rng(2).normal(size=sp.shape)
    cs = ps.covector(xs)
    assert cs.values.tobytes() == np.asarray(sp.flat_on(xs, ANG)).tobytes() and cs.space == ps.right.dual()
    calls = {n.func.attr for n in ast.walk(_method(pr.pairing_module_source(), "DualPairing", "covector")) if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)}
    assert "flat_on" in calls, "covector applies the form through flat_on"
    assert not calls & {"apply", "apply_inverse", "_walk", "apply_block", "sharp_on"}, f"covector reaches another verb: {sorted(calls)}"


def test_row15_the_module_holds_no_arm_door() -> None:
    found = doors(pr.pairing_module_source(), "orpheus/numerics/pairing.py")
    assert found == {}, f"pairing.py names an arm: {sorted(found)}"
