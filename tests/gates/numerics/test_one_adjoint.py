r"""W2a unit A3, the one adjoint: the adjoint of a composite is ONE value at the composite's own ends, relative to an identification.

Specification: ``.claude/plans/ontology_w2a_a3a5.md``, section 6.3 and the "A3 hand-off". The population-free rows are here; the rows that read A0's population (G3a)
are in ``tests/gates/tools/test_one_adjoint_census.py``. The rows of the A5 unit (descent) are not here.

Rows: G3b depth-2 composites over a leg; G3c the 0.35 witness; G3d the kernel coordinate of ``(2.5 I + B).H``; G3e the one door (behaviour and AST); G3f the leg
stamp; G3m the two arms of the identification; G3n two object laws pinned False; G3o ``relative_to`` in the key; G3p where the legs are built; G3q the one
distributed adjoint (SQ42). Every assertion reads alike under ``python -O`` and plain; helpers raise.
"""

from __future__ import annotations

import ast
import pathlib

import numpy as np
import pytest

from orpheus.numerics import operator as O
from orpheus.numerics.factor import Factor
from orpheus.numerics.identification import WHOLE, Identification, LabelIdentification, RieszPair, WholeIdentification
from orpheus.numerics.pairing import DualPairing
from orpheus.numerics.space import TensorSpace
from tests._harness import operator_ends as OE
from tests.gates.cross_method.w1._trace_gate_fixtures import hand_energy_factor
from tests.gates.numerics.test_true_ends_member_seam import _CrossSide
from tests.gates.numerics.test_true_ends_member_seam import _space as nm3_space
from tests.gates.numerics.w1 import _source_probe as sp

pytestmark = pytest.mark.foundation

ROOT = pathlib.Path(__file__).resolve().parents[3]
EPS = float(np.finfo(float).eps)


def _matrix(op: O.LinearOperator) -> np.ndarray:
    """The dense matrix of ``op`` in coordinates, column by column from unit members."""
    d, c = op.domain, op.codomain
    n = d.n_coordinates
    cols = []
    for i in range(n):
        y = op.apply(np.eye(n)[i].reshape(d.shape))
        try:
            y = c.coordinates_of(y)
        except Exception:
            y = getattr(y, "values", y)
        cols.append(np.asarray(y, float).ravel())
    return np.stack(cols, 1)


def _leg_space():
    V = nm3_space()
    return V, O.RieszLowerOperator(WHOLE.at(V)), O.RieszLowerOperator(WHOLE.at(V))


def _two_formed():
    wa, wb = [1.0, 2.0, 0.0], [2.0, 3.0]
    return TensorSpace.of_axes(Factor(OE._axis("a", wa), OE._DV, OE._subquotient(wa)), Factor(OE._axis("b", wb), OE._DV, OE._subquotient(wb)))


# ── G3b: depth-2 composites over a leg ──────────────────────────────────────────────────────────────────────────────────


def test_g3b_depth_two_composites_over_a_leg_build_as_one_adjoint() -> None:
    """G3b. ``(2f).H``, ``(2(2f).H).H``, ``((f+f').H @ I).H``, ``(2f).H.dual().H`` and ``((f@I).H + f.H).H`` build as an ``AdjointOperator`` and are posed; the
    controls ``(2X).H`` and ``((2f).H @ X).H`` are refused ``AcrossPairing``. First red at A2: ``AcrossPairing`` does not exist; teeth M3-1 and M3-9."""
    V, f, f2 = _leg_space()
    X, I = _CrossSide(V), O.IdentityOperator()
    builds = {
        "(2f).H": lambda: (2.0 * f).H,
        "(2(2f).H).H": lambda: (2.0 * (2.0 * f).H).H,
        "((f+f').H @ I).H": lambda: ((f + f2).H @ I).H,
        "(2f).H.dual().H": lambda: (2.0 * f).H.dual().H,
        "((f@I).H + f.H).H": lambda: ((f @ I).H + f.H).H,
    }
    for name, thunk in builds.items():
        r = thunk()
        assert isinstance(r, O.AdjointOperator) and O.posed(r), f"{name} does not build as one posed AdjointOperator: {type(r).__name__}"
    for name, thunk in {"(2X).H": lambda: (2.0 * X).H, "((2f).H @ X).H": lambda: ((2.0 * f).H @ X).H}.items():
        with pytest.raises(O.AcrossPairing):
            thunk()


def test_g3b_the_value_of_two_f_adjoint_is_the_numpy_formula() -> None:
    """``(2f).H : V* -> V`` equals ``G^+ (2G)^T G^+`` modulo the kernel to 64 eps of the oracle's max norm (``G`` the diagonal metric)."""
    V, f, _ = _leg_space()
    G = np.diag(np.kron([0.5, 2.0, 4.0], [1.0, 3.0]))
    r = (2.0 * f).H
    assert r.domain == V.dual() and r.codomain == V
    oracle = np.linalg.pinv(G) @ (2.0 * G).T @ np.linalg.pinv(G)
    assert float(np.abs(_matrix(r) - oracle).max()) <= 64 * EPS * float(np.abs(oracle).max())


# ── G3c: the 0.35 witness ───────────────────────────────────────────────────────────────────────────────────────────────


def test_g3c_the_value_is_taken_at_the_ends_not_distributed_through_a_leaking_middle() -> None:
    """G3c. ``(A_leak @ C).H`` equals ``G^+ (A_leak C)^T G`` (the value at the ends) and differs from the distributed law ``(G^+ C^T G)(G^+ A^T G)`` by 0.35.
    A mutation guard (the A2 tree also reads it); teeth: M3-2."""
    Gs = np.diag(OE.W_SING)
    Gp = np.linalg.pinv(Gs)
    MC = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.5, 0.3, 0.0]])
    ends = Gp @ (OE._MA @ MC).T @ Gs
    law = (Gp @ MC.T @ Gs) @ (Gp @ OE._MA.T @ Gs)
    assert abs(float(np.abs(law - ends).max()) - 0.35) < 1e-12, "the fixture does not discriminate the law from the ends"
    Vs = OE._space1(OE.W_SING)
    h = (OE._DenseOp(OE._MA, Vs, Vs) @ OE._DenseOp(MC, Vs, Vs)).H
    m = np.stack([np.asarray(h.apply(np.eye(3)[i]), float).ravel() for i in range(3)], 1)
    assert isinstance(h, O.AdjointOperator)
    assert float(np.abs(m - ends).max()) <= 64 * EPS * float(np.abs(ends).max())
    assert float(np.abs(m - law).max()) > 0.3, "the value was distributed through the middle space"


# ── G3d: the kernel coordinate ──────────────────────────────────────────────────────────────────────────────────────────


def test_g3d_the_adjoint_of_a_mixed_sum_with_an_identity_reads_zero_on_the_kernel_coordinate() -> None:
    """G3d. On the metric ``[4, 0, 1, 2]``, ``(2.5 I + B).H x`` is exactly 0.0 on the kernel coordinate (the first leg ``G^+`` writes exact zeros there) and equals the
    hand law ``G^+ (2.5 I + B)^T G x`` on the live block. A mutation guard (the A2 tree also reads 0); teeth M3-3 (the identity term distributed as ``I.H = I`` reads 5)."""
    S4 = OE._space1([4.0, 0.0, 1.0, 2.0])
    MB4 = np.arange(16.0).reshape(4, 4) / 7 + np.eye(4)
    MB4[:, 1] = 0.0
    MB4[1, :] = 0.0
    B4, I4 = OE._DenseOp(MB4, S4, S4), O.IdentityOperator().placed_on(S4, S4)
    x = np.array([1.0, 2.0, 3.0, 4.0])
    h = (2.5 * I4 + B4).H
    y = np.asarray(h.apply(x), float).ravel()
    assert y[1] == 0.0, f"the kernel coordinate reads {y[1]}"
    g = np.array([4.0, 0.0, 1.0, 2.0])
    gp = np.array([0.25, 0.0, 1.0, 0.5])
    hand = gp * ((2.5 * np.eye(4) + MB4).T @ (g * x))  # G^+ (2.5 I + B)^T G x, the value at the ends
    live = [0, 2, 3]
    assert float(np.abs(y[live] - hand[live]).max()) <= 64 * EPS * float(np.abs(hand).max())


# ── G3e: the one door ───────────────────────────────────────────────────────────────────────────────────────────────────


def _operator_tree() -> ast.Module:
    return sp.parse(sp.read("numerics/operator.py"))


def _functions(tree: ast.AST) -> list[tuple[str, ast.FunctionDef]]:
    """Every function with its qualified name ``Class.method`` or ``function``."""
    out: list[tuple[str, ast.FunctionDef]] = []

    def walk(node: ast.AST, prefix: str) -> None:
        for child in ast.iter_child_nodes(node):
            if isinstance(child, ast.ClassDef):
                walk(child, child.name + ".")
            elif isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef)):
                out.append((prefix + child.name, child))  # type: ignore[arg-type]
                walk(child, prefix + child.name + ".")
            else:
                walk(child, prefix)

    walk(tree, "")
    return out


def _callers_of(tree: ast.AST, name: str) -> list[str]:
    """The qualified functions whose own body (nested functions excluded) calls ``name``."""
    hits = []
    for q, fn in _functions(tree):
        nested = {id(n) for sub in ast.walk(fn) if sub is not fn and isinstance(sub, (ast.FunctionDef, ast.AsyncFunctionDef)) for n in ast.walk(sub)}
        for n in ast.walk(fn):
            if id(n) in nested or not isinstance(n, ast.Call):
                continue
            f = n.func
            if (isinstance(f, ast.Name) and f.id == name) or (isinstance(f, ast.Attribute) and f.attr == name):
                hits.append(q)
                break
    return sorted(hits)


def _instantiators_of(tree: ast.AST, cls: str) -> list[str]:
    return _callers_of(tree, cls)


def test_g3e_all_three_doors_refuse_an_across_operator_with_one_message() -> None:
    """G3e, behaviour. For an across ``X``: ``posed(X)`` is False, ``X.H`` raises ``AcrossPairing``, and ``AdjointOperator(X)`` raises it with the same message.
    First red at A2: ``AcrossPairing`` does not exist; teeth M3-4 (the constructor skips the fold) and M3-5 (``posed`` reads the A2 predicate)."""
    X = _CrossSide(nm3_space())
    assert O.posed(X) is False
    with pytest.raises(O.AcrossPairing) as via_h:
        X.H
    with pytest.raises(O.AcrossPairing) as via_door:
        O.AdjointOperator(X)
    assert str(via_h.value) == str(via_door.value) == str(O.adjoint_refusal(X, WHOLE))
    assert "DualPairing" in str(via_h.value)
    assert issubclass(O.AcrossPairing, O.MissingAdjoint) and issubclass(O.Unbound, O.MissingAdjoint)


def _g3e_census(text: str) -> dict[str, object]:
    tree = ast.parse(text)
    fns = dict(_functions(tree))
    classes = {n.name for n in ast.walk(tree) if isinstance(n, ast.ClassDef)}
    defs = {q.rsplit(".", 1)[-1] for q in fns}
    bad_defaults = 0
    for _, fn in _functions(tree):
        args = fn.args
        pos = args.posonlyargs + args.args
        defaults = [None] * (len(pos) - len(args.defaults)) + list(args.defaults)
        pairs = list(zip(pos, defaults, strict=True)) + list(zip(args.kwonlyargs, args.kw_defaults, strict=True))
        for a, d in pairs:
            if a.arg in ("relative_to", "identification"):
                none_default = isinstance(d, ast.Constant) and d.value is None
                any_ann = a.annotation is not None and "Any" in ast.unparse(a.annotation)
                bad_defaults += int(none_default or any_ann)
    return {
        "adjoint_refusal_callers": _callers_of(tree, "adjoint_refusal"),
        "unbound_sites": _instantiators_of(tree, "Unbound"),
        "across_sites": _instantiators_of(tree, "AcrossPairing"),
        "has_distributes": "DistributesAdjoint" in classes,
        "has_adjoint_parts": "_adjoint_parts" in defs,
        "bad_defaults": bad_defaults,
        "offender_reads_parts": "_parts" in {n.id for n in ast.walk(fns["_across_offender"]) if isinstance(n, ast.Name)} if "_across_offender" in fns else False,
        "posed": ast.unparse(fns["posed"]) if "posed" in fns else "",
        "init": ast.unparse(fns["AdjointOperator.__init__"]) if "AdjointOperator.__init__" in fns else "",
        "linear_adjoint": ast.unparse(fns["LinearOperator.adjoint"]) if "LinearOperator.adjoint" in fns else "",
        "sum_adjoint": ast.unparse(fns["OperatorSum.adjoint"]) if "OperatorSum.adjoint" in fns else "",
    }


def test_g3e_the_door_is_one_fold_read_by_exactly_two_functions() -> None:
    """G3e, AST over ``numerics/operator.py`` (SQ59: only what exists in A3). ``adjoint_refusal`` is called by exactly ``posed`` and ``AdjointOperator.__init__``;
    ``Unbound`` is instantiated only in ``_unbound_refusal`` and ``AcrossPairing`` only in ``adjoint_refusal``; no ``DistributesAdjoint`` and no ``_adjoint_parts``; the
    across offender reads ``_parts``; no parameter named ``relative_to`` or ``identification`` has a ``None`` default or an ``Any`` annotation anywhere in ``numerics/``."""
    got = _g3e_census(sp.read("numerics/operator.py"))
    assert got["adjoint_refusal_callers"] == ["AdjointOperator.__init__", "posed"], got["adjoint_refusal_callers"]
    assert got["unbound_sites"] == ["_unbound_refusal"] and got["across_sites"] == ["adjoint_refusal"], (got["unbound_sites"], got["across_sites"])
    assert not got["has_distributes"] and not got["has_adjoint_parts"]
    assert got["offender_reads_parts"], "the across offender does not read _parts"
    assert "adjoint_refusal" in str(got["posed"]) and "is None" in str(got["posed"])
    assert "raise" in str(got["init"]) and "adjoint_refusal" in str(got["init"])
    assert "AdjointOperator" in str(got["linear_adjoint"])
    assert "LinearOperator.adjoint" in str(got["sum_adjoint"]) or "adjoint(" in str(got["sum_adjoint"])
    total = sum(_g3e_census(p.read_text())["bad_defaults"] for p in sorted((ROOT / "orpheus" / "numerics").rglob("*.py")))  # type: ignore[misc]
    assert total == 0, f"{total} relative_to/identification parameters carry a None default or an Any annotation"


def test_g3e_the_census_has_teeth_on_planted_controls() -> None:
    """Controls (X1): a planted raise of ``AcrossPairing``, a planted call of ``adjoint_refusal``, a planted ``_adjoint_parts`` and a planted ``relative_to: Any = None``
    each move the census by one."""
    text = sp.read("numerics/operator.py")
    base = _g3e_census(text)
    planted = {
        "across_sites": "class _P:\n    def f(self):\n        raise AcrossPairing('x')\n",
        "adjoint_refusal_callers": "class _P:\n    def f(self, o):\n        return adjoint_refusal(o)\n",
        "has_adjoint_parts": "class _P:\n    def _adjoint_parts(self):\n        return ()\n",
        "bad_defaults": "class _P:\n    def f(self, relative_to: Any = None):\n        return 1\n",
    }
    for key, src in planted.items():
        moved = _g3e_census(text + "\n" + src)[key]
        assert moved != base[key], f"planted control for {key} did not move the census"
    assert _g3e_census(text + "\n" + planted["bad_defaults"])["bad_defaults"] == base["bad_defaults"] + 1


@pytest.mark.xfail(strict=True, reason="A5: descent (NotDescending and _descent_refusal do not exist before the unit that decides descent)")
def test_g3e_the_descent_arm_has_one_site() -> None:
    """G3e, the A5 arm: ``NotDescending`` is instantiated only in ``_descent_refusal``, which only ``adjoint_refusal`` calls."""
    tree = _operator_tree()
    assert _instantiators_of(tree, "NotDescending") == ["_descent_refusal"]
    assert _callers_of(tree, "_descent_refusal") == ["adjoint_refusal"]


# ── G3f: the leg stamp ──────────────────────────────────────────────────────────────────────────────────────────────────


def test_g3f_a_leg_carries_its_riesz_pair_and_nothing_else_does() -> None:
    """G3f. A leg built from a Riesz pair is a ``RieszLeg`` with ``riesz_pair == the pair``, and its ``.H`` and ``(2f).H`` build (the stamp is read: the clause
    M3-9 reddens); the space route mints ``WHOLE.at(V)``; ``_DualOperator``, ``InverseOperator`` and ``AdjointOperator`` have no attribute ``riesz_pair``; a planted generic
    ``V -> V*`` operator is no ``RieszLeg`` and is refused. First red: import (``RieszPair`` and ``RieszLeg`` do not exist at A2)."""
    V = nm3_space()
    pair = WHOLE.at(V)
    assert isinstance(pair, RieszPair) and pair.space is V and pair.identification == WHOLE and pair.partner == V.dual()
    for leg_class in (O.RieszLowerOperator, O.RieszRaiseOperator):
        leg = leg_class(pair)
        assert isinstance(leg, O.RieszLeg) and leg.riesz_pair == pair
        assert isinstance(leg.H, O.AdjointOperator) and isinstance((2.0 * leg).H, O.AdjointOperator)
        assert leg_class(V).riesz_pair == WHOLE.at(V), "the space route does not mint WHOLE.at(space)"
    f = O.RieszLowerOperator(WHOLE.at(V))
    assert pair.dual() == WHOLE.at(V.dual())
    for wrapper in (f.dual(), O.AdjointOperator(f), O.InverseOperator(O.IdentityOperator().placed_on(V, V))):
        assert not hasattr(wrapper, "riesz_pair"), f"{type(wrapper).__name__} carries a stamp"
    assert not isinstance(_CrossSide(V), O.RieszLeg)
    with pytest.raises(O.AcrossPairing):
        _CrossSide(V).H


def test_g3f_the_dual_of_a_legs_adjoint_is_the_other_legs_value() -> None:
    """I3 as a law of the value: ``(2f).H.dual().H`` builds (G3b) and the adjoint of a leg is the other leg of the identification of the dual space."""
    V, f, _ = _leg_space()
    h = (2.0 * f).H
    assert h.domain == V.dual() and h.codomain == V
    assert isinstance(h.dual().H, O.AdjointOperator)


# ── G3m: the two arms ───────────────────────────────────────────────────────────────────────────────────────────────────


def test_g3m_the_label_arm_on_all_labels_has_the_whole_arms_legs_and_a_different_partner() -> None:
    """G3m. On an all-formed space and on the formless-slot space the ``lower`` and ``raise_`` actions of ``WHOLE`` and of ``LabelIdentification(formed labels)`` are
    bitwise equal; the partners differ (``V.riesz() != V.dual()``), so ``ALL != WHOLE``. The formless-slot refusal is ``FunctionSpace.riesz``'s policy (W3) and is not pinned.
    A collapse of the two arms is a decision: teeth M3-8."""
    V = _two_formed()
    ALL = LabelIdentification(frozenset(V.labels))
    assert ALL.partner(V) == V.riesz() and ALL.partner(V) != WHOLE.partner(V) and ALL != WHOLE and isinstance(WHOLE, WholeIdentification)
    rng = np.random.default_rng(1)
    x, y = rng.standard_normal(V.shape), rng.standard_normal(V.shape)
    assert np.array_equal(np.asarray(ALL.lower(V, x)).ravel(), np.asarray(WHOLE.lower(V, x)).ravel())
    assert np.array_equal(np.asarray(ALL.raise_(V, y)).ravel(), np.asarray(WHOLE.raise_(V, y)).ravel())
    E = TensorSpace.of_axes(hand_energy_factor(2), Factor(OE._axis("b", [2.0, 3.0]), OE._DV, OE._subquotient([2.0, 3.0])))
    formed = LabelIdentification(frozenset(E.formed_labels))
    xe = np.random.default_rng(4).standard_normal(E.shape)
    assert np.array_equal(np.asarray(formed.lower(E, xe)).ravel(), np.asarray(WHOLE.lower(E, xe)).ravel())
    assert formed.partner(E) != WHOLE.partner(E)


# ── G3n: two object laws pinned False ───────────────────────────────────────────────────────────────────────────────────


def test_g3n_two_laws_hold_as_values_and_not_as_objects() -> None:
    """G3n. ``(2A + B).H == 2A.H + B.H`` and ``(2f).H == 2 f.H`` are False as objects (the adjoint never distributes) and equal as values modulo the kernel;
    ``S.H.H is S``. First red: mutation M3-2 (distribution makes them True)."""
    V, f, _ = _leg_space()
    Vf = OE._space1(OE.W_FULL)
    A, B = OE._DenseOp(OE._MA, Vf, Vf), OE._DenseOp(OE._MB, Vf, Vf)
    assert not ((2.0 * A + B).H == 2.0 * A.H + B.H)
    assert not ((2.0 * f).H == 2.0 * f.H)
    S = 2.0 * A - B
    assert S.H.H is S
    x = np.random.default_rng(0).standard_normal(3)
    left, right = np.asarray((2.0 * A + B).H.apply(x)), np.asarray((2.0 * A.H + B.H).apply(x))
    assert float(np.abs(left - right).max()) <= 64 * EPS * float(np.abs(right).max())


# ── G3o: relative_to is in the key ──────────────────────────────────────────────────────────────────────────────────────


def test_g3o_the_identification_is_part_of_the_key_and_the_involution_is_relative() -> None:
    """G3o. ``A.adjoint(L) != A.H`` with different ends and the same value on the formed slots; ``f.adjoint(L).H`` is refused; ``S.H.H is S``.
    First red: import; teeth M3-6 (the key omits ``relative_to``) and M3-7 (the involution returns the inner for any identification)."""
    wa, wb = [1.0, 2.0, 0.0], [2.0, 3.0]
    V = _two_formed()
    L = LabelIdentification(frozenset({"a", "b"}))
    Gw = np.kron(np.diag(wa), np.diag(wb))
    N = np.linalg.svd(Gw)[2][4:].T
    P = Gw @ np.linalg.pinv(Gw)
    M = np.random.default_rng(2).standard_normal((6, 6))
    M = M - P @ M @ N @ N.T
    A = OE._DenseOp(M, V, V)
    hL, hW = A.adjoint(L), A.H
    assert hL != hW and (hL.domain != hW.domain or hL.codomain != hW.codomain)
    mL = np.stack([np.asarray(hL.apply(np.eye(6)[i].reshape(hL.domain.shape))).ravel() for i in range(6)], 1)
    mW = np.stack([np.asarray(hW.apply(np.eye(6)[i].reshape(hW.domain.shape))).ravel() for i in range(6)], 1)
    assert float(np.abs(mL - mW).max()) <= 64 * EPS * float(np.abs(mW).max())
    V3, f, _ = _leg_space()
    with pytest.raises(O.AcrossPairing):
        f.adjoint(LabelIdentification(frozenset({"a"}))).H
    assert hW.adjoint(WHOLE) is A and hW.adjoint(L) is not A


# ── G3p: where the legs are built ───────────────────────────────────────────────────────────────────────────────────────


_LEGS = ("RieszLowerOperator", "RieszRaiseOperator")
RATCHET = 47  # space-form leg constructions in tests/ and tools/ (SQ24's debt); retires in W2b at 0


def _leg_constructions(text: str, name: str) -> list[tuple[str, str | None, str]]:
    """``(leg, enclosing class, argument source)`` of every construction of a leg in ``text``."""
    out: list[tuple[str, str | None, str]] = []

    def walk(node: ast.AST, cls: str | None) -> None:
        for child in ast.iter_child_nodes(node):
            if isinstance(child, ast.Call):
                f = child.func
                nm = f.attr if isinstance(f, ast.Attribute) else getattr(f, "id", None)
                if nm in _LEGS:
                    out.append((nm, cls, ast.unparse(child.args[0]) if child.args else ""))
            walk(child, child.name if isinstance(child, ast.ClassDef) else cls)

    walk(ast.parse(text), None)
    return out


def _stamp_form(arg: str) -> bool:
    node = ast.parse(arg, mode="eval").body
    return isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and node.func.attr == "at"


def test_g3p_legs_are_built_only_inside_the_adjoint_and_from_a_pair() -> None:
    """G3p, the ``orpheus/`` row. ``RieszLowerOperator(`` and ``RieszRaiseOperator(`` are constructed only inside ``AdjointOperator`` (2 sites), each from an ``.at(...)``
    pair, and 0 constructions in ``orpheus/`` pass a space. Control: a call planted in another class counts +1. Teeth: M3-11 (a leg built in ``pairing.py``)."""
    rows = []
    for p in sorted((ROOT / "orpheus").rglob("*.py")):
        rows += [(str(p.relative_to(ROOT)), *r) for r in _leg_constructions(p.read_text(), p.name)]
    assert len(rows) == 2 and sorted(r[1] for r in rows) == sorted(_LEGS), rows
    assert all(r[0] == "orpheus/numerics/operator.py" and r[2] == "AdjointOperator" for r in rows), rows
    assert all(_stamp_form(r[3]) for r in rows), f"a leg in orpheus/ is built from a space: {rows}"
    planted = _leg_constructions("class Q:\n    def f(self, v):\n        return RieszLowerOperator(v)\n", "planted")
    assert len(planted) == 1 and not _stamp_form(planted[0][2]), "control: the planted space-form call is not counted"


def test_g3p_the_space_form_constructions_of_tests_and_tools_only_fall() -> None:
    """G3p, the ratchet over ``tests/`` and ``tools/``: the count of space-form leg constructions may only fall; it is 47 today (SQ24's blocker population). New code writes
    the stamp form (``RieszLowerOperator(WHOLE.at(V))``). The pinned literal retires in W2b at 0."""
    count = 0
    for top in ("tests", "tools"):
        for p in sorted((ROOT / top).rglob("*.py")):
            try:
                rows = _leg_constructions(p.read_text(), p.name)
            except SyntaxError:
                continue
            count += sum(not _stamp_form(r[2]) for r in rows)
    assert count <= RATCHET, f"{count} space-form leg constructions in tests/ and tools/ (the ratchet is {RATCHET})"
    assert count == RATCHET, f"the ratchet fell to {count}: lower RATCHET"


# ── G3q: the one distributed adjoint ────────────────────────────────────────────────────────────────────────────────────


def test_g3q_the_adjoint_of_a_sum_of_canonical_maps_is_the_sum_of_their_adjoints() -> None:
    """G3q (SQ42). ``(2.5 I + 3 I).H`` is an ``OperatorSum`` reading ``5.5 x`` on the kernel coordinate, where the mixed sum ``(2.5 I + B).H`` reads 0 (modulo the kernel
    they agree). A mutation guard; first red: M3-10 (D10 removed)."""
    S4 = OE._space1([4.0, 0.0, 1.0, 2.0])
    I4 = O.IdentityOperator().placed_on(S4, S4)
    x = np.array([1.0, 2.0, 3.0, 4.0])
    h = (2.5 * I4 + 3.0 * I4).H
    assert not isinstance(h, O.AdjointOperator)
    y = np.asarray(h.apply(x), float).ravel()
    assert float(np.abs(y - 5.5 * x).max()) <= 64 * EPS * 22.0
    pair = DualPairing(_two_formed(), frozenset({"a"}))
    assert pair.identification == LabelIdentification(frozenset({"a"}))


def test_g3q_the_pairing_holds_the_identification_it_adjoints_relative_to() -> None:
    """G3g/D8: ``DualPairing(V, on).identification == LabelIdentification(on)`` and ``pairing.adjoint(op) == op.adjoint(that)``."""
    V = _two_formed()
    pair = DualPairing(V, frozenset({"a"}))
    assert pair.identification == LabelIdentification(pair.on)
    A = OE._DenseOp(np.eye(6), V, V)
    assert pair.adjoint(A) == A.adjoint(pair.identification)
