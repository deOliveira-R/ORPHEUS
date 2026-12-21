r"""W2a unit A3, the one adjoint: the adjoint of a composite is ONE value at the composite's own ends, relative to an identification.

Specification: ``.claude/plans/ontology_w2a_a3a5.md``, section 6.3 and the "A3 hand-off". The population-free rows are here; the rows that read A0's population (G3a)
are in ``tests/gates/tools/test_one_adjoint_census.py``. The A5 unit's rows (descent) are here only as the one strict-xfail arm of G3e.

Rows: G3b depth-2 composites over a leg; G3c the 0.35 witness; G3d the kernel coordinate of ``(2.5 I + B).H``; G3e the one door (behaviour and AST); G3f the leg
stamp; G3m the two arms of the identification; G3n two object laws pinned False; G3o ``relative_to`` in the key; G3p where the legs are built; G3q the one
distributed adjoint (SQ42); G3r the three doors agree (SQ60.1, SQ62.1, SQ62.6); G3s the fold's offender at any position (SQ62.2); G3t the values of the arms (SQ62.3,
SQ62.4, SQ60.11); G3u the typed refusals and the parse of an identification (SQ60.6, SQ60.8, SQ62.5); G3v the ends named once, the pair's actions, the typing (SQ60.2,
SQ60.4, SQ60.7). The oracles of the G3t value rows are built by hand from the weights the fixtures were given, never from ``metric_diagonal()``, so on those rows the
input axis is independent of the production metric. Every assertion reads alike under ``python -O`` and plain; helpers raise.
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
from orpheus.numerics.axis_marginal import AxisRetractionOperator
from orpheus.numerics.direct_sum import DirectSumSpace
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
        "unmet_sites": _instantiators_of(tree, "UnmetIdentification"),
        "public_adjoint_defs": sorted(q for q in fns if q.rsplit(".", 1)[-1] == "adjoint"),
        "value_rule_defs": sorted(q for q in fns if q.rsplit(".", 1)[-1] == "_adjoint"),
        "has_distributes": "DistributesAdjoint" in classes,
        "has_adjoint_parts": "_adjoint_parts" in defs,
        "bad_defaults": bad_defaults,
        "offender_reads_parts": "_judged" in fns and "_parts" in {n.id for n in ast.walk(fns["_judged"]) if isinstance(n, ast.Name)}
        and "_judged" in {n.id for n in ast.walk(fns["_across_offender"]) if isinstance(n, ast.Name)} if "_across_offender" in fns else False,
        "unmet_reads_own_ends_only": "_unmet" in fns and "_judged" not in {n.id for n in ast.walk(fns["_unmet"]) if isinstance(n, ast.Name)} and "_parts" not in {n.id for n in ast.walk(fns["_unmet"]) if isinstance(n, ast.Name)},
        "refusal": ast.unparse(fns["adjoint_refusal"]) if "adjoint_refusal" in fns else "",
        "posed": ast.unparse(fns["posed"]) if "posed" in fns else "",
        "init": ast.unparse(fns["AdjointOperator.__init__"]) if "AdjointOperator.__init__" in fns else "",
        "linear_adjoint": ast.unparse(fns["LinearOperator.adjoint"]) if "LinearOperator.adjoint" in fns else "",
        "leg_reach_throughs": sum(isinstance(n, ast.Attribute) and n.attr == "identification" and isinstance(n.value, ast.Attribute) and n.value.attr == "riesz_pair"
                                  for c in ast.walk(tree) if isinstance(c, ast.ClassDef) and c.name.startswith("Riesz") for n in ast.walk(c)),  # the leg classes only: the fold's stamp row reads the stamp
    }


_FACE = "return super().adjoint(relative_to)"


def _is_face(fn: ast.FunctionDef) -> bool:
    """A typed FACE of the door: an ``@overload`` stub (its body is ``...``) or a def whose whole body, a docstring aside, is ``return super().adjoint(relative_to)``."""
    body = [s for i, s in enumerate(fn.body) if not (i == 0 and isinstance(s, ast.Expr) and isinstance(s.value, ast.Constant) and isinstance(s.value.value, str))]
    if fn.decorator_list and all(ast.unparse(d).endswith("overload") for d in fn.decorator_list):
        return all(isinstance(s, ast.Expr) and isinstance(s.value, ast.Constant) and s.value.value is Ellipsis for s in body)
    return len(body) == 1 and isinstance(body[0], ast.Return) and ast.unparse(body[0]) == _FACE


def _public_adjoint_offenders(texts: dict[str, str]) -> list[str]:
    """The ``adjoint`` defs that take ``relative_to`` (the door's signature) anywhere in ``texts``, other than ``LinearOperator.adjoint`` and the typed faces of it
    (SQ63.3): ``class.method`` per offender. An override with a branch before ``super()`` is an offender, since it can decide before the fold has been read."""
    out = []
    for name, text in texts.items():
        for cls in (c for c in ast.walk(ast.parse(text)) if isinstance(c, ast.ClassDef)):
            for fn in (f for f in cls.body if isinstance(f, ast.FunctionDef) and f.name == "adjoint"):
                if "relative_to" not in {a.arg for a in fn.args.args} or (cls.name == "LinearOperator" and name.endswith("operator.py")):
                    continue
                if not _is_face(fn):
                    out.append(f"{name}:{cls.name}.adjoint")
    return out


def test_g3e_only_the_door_and_its_typed_faces_define_a_public_adjoint_anywhere_in_orpheus() -> None:
    """G3e (SQ63.3). Over every ``.py`` file of ``orpheus/`` by AST, a def named ``adjoint`` that takes ``relative_to`` is ``LinearOperator.adjoint`` or a typed face of it (an
    ``@overload`` stub, or a body that is exactly ``return super().adjoint(relative_to)``). Controls: a planted face is admitted; a planted override with a branch before ``super()``,
    one that never reaches ``super()`` and an ``@overload``-less override that returns a stored object are each an offender. Teeth: a marginal ``adjoint`` that returns its shortcut before the door."""
    texts = {str(p.relative_to(ROOT)): p.read_text() for p in sorted((ROOT / "orpheus").rglob("*.py"))}
    assert len(texts) > 100 and "orpheus/numerics/axis_marginal.py" in texts
    assert _public_adjoint_offenders(texts) == []
    face = "class _P:\n    def adjoint(self, relative_to=WHOLE):\n        \"\"\"doc\"\"\"\n        return super().adjoint(relative_to)\n"
    stub = "class _P:\n    @overload\n    def adjoint(self, relative_to: A) -> int: ...\n"
    branch = "class _P:\n    def adjoint(self, relative_to=WHOLE):\n        if relative_to == WHOLE:\n            return self._q\n        return super().adjoint(relative_to)\n"
    never = "class _P:\n    def adjoint(self, relative_to=WHOLE):\n        return self._q\n"
    assert _public_adjoint_offenders({"f.py": face}) == [] and _public_adjoint_offenders({"f.py": stub}) == []
    assert _public_adjoint_offenders({"f.py": branch}) == ["f.py:_P.adjoint"] and _public_adjoint_offenders({"f.py": never}) == ["f.py:_P.adjoint"]
    planted = "\n".join(("class AxisRetractionOperator:\n    def adjoint(self, relative_to=WHOLE):\n        return self._pullback if relative_to == WHOLE else super().adjoint(relative_to)\n",))
    assert _public_adjoint_offenders({**texts, "orpheus/numerics/planted.py": planted}) == ["orpheus/numerics/planted.py:AxisRetractionOperator.adjoint"]


def test_g3e_the_door_is_one_fold_read_by_exactly_three_functions() -> None:
    """G3e, AST over ``numerics/operator.py`` (SQ59, SQ60.1, SQ60.3). ``adjoint_refusal`` is called by exactly ``posed``, ``LinearOperator.adjoint`` (the door of ``op.adjoint(d)``,
    whose value rules are the ``_adjoint`` methods consulted AFTER the fold) and ``AdjointOperator.__init__``; ``adjoint`` is defined publicly only by ``LinearOperator`` (every other
    class overrides ``_adjoint``; the only other ``adjoint`` defs are the typed faces of the door, one ``@overload`` per arm and an implementation that is exactly ``return super().adjoint(relative_to)``, which ``test_g3e_only_the_door_and_its_typed_faces_define_a_public_adjoint_anywhere_in_orpheus`` reads over all of ``orpheus/``); ``Unbound`` is instantiated only in ``_unbound_refusal``, ``AcrossPairing`` and ``UnmetIdentification`` only in
    ``adjoint_refusal``, which also holds the first arm (a non-adjointable operator is a ``MissingAdjoint``); no ``DistributesAdjoint`` and no ``_adjoint_parts``; the across offender
    reads ``_parts``; no parameter named ``relative_to`` or ``identification`` has a ``None`` default or an ``Any`` annotation anywhere in ``numerics/``; the legs reach the identification
    through the pair's ``lower`` and ``raise_`` (0 reads of ``riesz_pair.identification``). First red: ``UnmetIdentification`` and ``LinearOperator._adjoint`` do not exist; teeth: M3-4 and the
    mutants of the amend battery (an override that bypasses the door)."""
    got = _g3e_census(sp.read("numerics/operator.py"))
    assert got["adjoint_refusal_callers"] == ["AdjointOperator.__init__", "LinearOperator.adjoint", "posed"], got["adjoint_refusal_callers"]
    assert got["public_adjoint_defs"] == ["LinearOperator.adjoint"], got["public_adjoint_defs"]
    assert _public_adjoint_offenders({str(p.relative_to(ROOT)): p.read_text() for p in sorted((ROOT / "orpheus").rglob("*.py"))}) == []
    assert got["value_rule_defs"] == ["AdjointOperator._adjoint", "CanonicalMap._adjoint", "LinearOperator._adjoint", "OperatorSum._adjoint", "ZeroMorphism._adjoint"], got["value_rule_defs"]
    assert got["unbound_sites"] == ["_unbound_refusal"] and got["across_sites"] == ["adjoint_refusal"] and got["unmet_sites"] == ["adjoint_refusal"], (
        got["unbound_sites"], got["across_sites"], got["unmet_sites"])
    assert "MissingAdjoint(" in str(got["refusal"]) and "adjointable" in str(got["refusal"]), "the adjointable arm is not the first arm of the fold"
    assert not got["has_distributes"] and not got["has_adjoint_parts"]
    assert got["offender_reads_parts"], "the across fold does not read the one definition of the parts (_judged over _parts)"
    assert got["unmet_reads_own_ends_only"], "the meeting fold reads the parts: the identification applies to the operator's OWN ends only (SQ64.1)"
    assert "adjoint_refusal" in str(got["posed"]) and "is None" in str(got["posed"])
    assert "raise" in str(got["init"]) and "adjoint_refusal" in str(got["init"])
    assert "adjoint_refusal" in str(got["linear_adjoint"]) and "_adjoint(" in str(got["linear_adjoint"]) and "adjointable" not in str(got["linear_adjoint"])
    assert got["leg_reach_throughs"] == 0, "a leg reads riesz_pair.identification instead of the pair's own lower/raise_"
    total = sum(_g3e_census(p.read_text())["bad_defaults"] for p in sorted((ROOT / "orpheus" / "numerics").rglob("*.py")))  # type: ignore[misc]
    assert total == 0, f"{total} relative_to/identification parameters carry a None default or an Any annotation"


def test_g3e_the_census_has_teeth_on_planted_controls() -> None:
    """Controls (X1): a planted raise of ``AcrossPairing``, a planted call of ``adjoint_refusal``, a planted ``_adjoint_parts``, a planted ``relative_to: Any = None``, a planted
    public ``adjoint`` override and a planted ``riesz_pair.identification`` read each move the census by one."""
    text = sp.read("numerics/operator.py")
    base = _g3e_census(text)
    planted = {
        "across_sites": "class _P:\n    def f(self):\n        raise AcrossPairing('x')\n",
        "adjoint_refusal_callers": "class _P:\n    def f(self, o):\n        return adjoint_refusal(o)\n",
        "has_adjoint_parts": "class _P:\n    def _adjoint_parts(self):\n        return ()\n",
        "bad_defaults": "class _P:\n    def f(self, relative_to: Any = None):\n        return 1\n",
        "public_adjoint_defs": "class _P:\n    def adjoint(self, relative_to=WHOLE):\n        return 1\n",
        "leg_reach_throughs": "class RieszP:\n    def f(self):\n        return self.riesz_pair.identification\n",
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


# ── the amend round (SQ60, SQ61, SQ62): fixtures ────────────────────────────────────────────────────────────────────────

_WA, _WB, _WC = [1.0, 2.0, 0.0], [2.0, 3.0], [4.0, 1.5]


class _NotAdjointable(O.LinearOperator):
    """A bound ``V -> V`` stub whose ``is_adjointable`` is False: the planted operator all three doors refuse (SQ62.6)."""

    def __init__(self, V) -> None:
        self._V = V

    @property
    def domain(self):
        return self._V

    @property
    def codomain(self):
        return self._V

    @property
    def is_adjointable(self) -> bool:
        return False

    def apply(self, x):
        return x


def _sum_space():
    """``x = a (x) b`` (weights ``_WA``, ``_WB``) plus ``y = c`` (weights ``_WC``): a direct sum whose summand ``y`` holds no label of ``x``."""
    t1 = _two_formed()
    t2 = TensorSpace.of_axes(Factor(OE._axis("c", _WC), OE._DV, OE._subquotient(_WC)))
    return DirectSumSpace.of_pairs((("x", t1), ("y", t2)))


def _form_diag(weights_by_label: dict[str, list[float]], on: frozenset[str], layout: list[list[str]]) -> np.ndarray:
    """The diagonal of the forms of the slots ``on``, built by hand from the weights the fixtures were given: one Kronecker block per summand (``layout`` lists its labels)."""
    blocks = []
    for labels in layout:
        d = np.ones(1)
        for label in labels:
            w = np.asarray(weights_by_label[label], float) if label in on else np.ones(len(weights_by_label[label]))
            d = np.kron(d, w)
        blocks.append(d)
    return np.concatenate(blocks)


_WEIGHTS = {"a": _WA, "b": _WB, "c": _WC}


def _pinv_vec(g: np.ndarray) -> np.ndarray:
    return np.divide(1.0, g, out=np.zeros_like(g), where=g != 0)


def _outcome(thunk) -> str:
    """``built``, or the name of the refusal, read at one door."""
    try:
        thunk()
    except O.MissingAdjoint as error:
        return type(error).__name__
    return "built"


def _doors(op, d: Identification) -> tuple[bool, str, str, str]:
    """The three doors of one operator: ``posed(op, d)``, ``op.adjoint(d)`` and ``AdjointOperator(op, d)``, as ``(posed, adjoint, constructor, message of the fold)``."""
    refusal = O.adjoint_refusal(op, d)
    return O.posed(op, d), _outcome(lambda: op.adjoint(d)), _outcome(lambda: O.AdjointOperator(op, d)), "" if refusal is None else str(refusal)


# ── G3r: the three doors agree ──────────────────────────────────────────────────────────────────────────────────────────


def test_g3r_the_three_doors_agree_on_the_zero_of_the_algebra_and_on_the_planted_refusals() -> None:
    """G3r (SQ60.1, SQ62.1, SQ60.3, SQ62.6). For every operator below and both arms of ``Identification``, ``posed(op, d)`` is True exactly when ``op.adjoint(d)`` and
    ``AdjointOperator(op, d)`` build, and a refused one is refused by the same type at the two doors. The zeros ``f - f`` and ``X - X`` (a zero ``V -> V*``, metric-free: the
    adjoint of a zero is the zero) are posed under both arms, and so is the zero across the label arm. The planted positives, which every door must refuse: an across ``X`` (and its
    label twin, a dense map into the label arm's partner) with ``AcrossPairing``, and a non-adjointable stub with ``MissingAdjoint``. First red: the zero lies across at
    the fold (``posed`` False, the constructor ``AcrossPairing``, ``.H`` builds); the stub reads posed and builds at the constructor. Teeth: the amend battery (the fold's canonical row
    keyed on the class; ``adjointable`` outside the fold; ``ZeroMorphism`` overriding the door)."""
    V, f, _ = _leg_space()
    X = _CrossSide(V)
    T = _two_formed()
    L = LabelIdentification(frozenset({"a"}))
    rng = np.random.default_rng(5)
    rows = {
        "f - f / WHOLE": (f - f, WHOLE, "built"),
        "X - X / WHOLE": (X - X, WHOLE, "built"),
        "0_{V,V*} / WHOLE": (O.ZeroMorphism(domain=V, codomain=V.dual()), WHOLE, "built"),
        "0_{T,partner} / label arm": (O.ZeroMorphism(domain=T, codomain=L.partner(T)), L, "built"),
        "0_{V,V*} / label arm": (O.ZeroMorphism(domain=V, codomain=V.dual()), LabelIdentification(frozenset({"a"})), "built"),
        "dense T -> T / label arm": (OE._DenseOp(rng.standard_normal((6, 6)), T, T), L, "built"),
        "planted: X across / WHOLE": (X, WHOLE, "AcrossPairing"),
        "planted: dense T -> partner / label arm": (OE._DenseOp(rng.standard_normal((6, 6)), T, L.partner(T)), L, "AcrossPairing"),
        "planted: not adjointable / WHOLE": (_NotAdjointable(V), WHOLE, "MissingAdjoint"),
        "planted: not adjointable / label arm": (_NotAdjointable(T), L, "MissingAdjoint"),
    }
    bad = []
    for name, (op, d, expected) in rows.items():
        posed, via_adjoint, via_ctor, message = _doors(op, d)
        agree = via_adjoint == via_ctor == expected and posed is (expected == "built") and (message == "") == (expected == "built")
        if not agree:
            bad.append((name, posed, via_adjoint, via_ctor))
    assert not bad, f"the doors disagree on {len(bad)} of {len(rows)} rows: {bad}"


def test_g3r_the_refusal_of_a_door_is_the_refusal_of_the_fold() -> None:
    """The message ``op.adjoint(d)`` and ``AdjointOperator(op, d)`` raise is the fold's own, on the three kinds of refusal (across, unbound, not adjointable)."""
    V, f, _ = _leg_space()
    for op in (_CrossSide(V), _NotAdjointable(V), O.IdentityOperator() @ _CrossSide(V)):
        fold = O.adjoint_refusal(op, WHOLE)
        if fold is None:
            continue
        for thunk in (lambda op=op: op.adjoint(WHOLE), lambda op=op: O.AdjointOperator(op, WHOLE)):
            with pytest.raises(O.MissingAdjoint) as caught:
                thunk()
            assert type(caught.value) is type(fold) and str(caught.value) == str(fold)
    assert O.adjoint_refusal(_NotAdjointable(V), WHOLE) is not None and O.adjoint_refusal(_CrossSide(V), WHOLE) is not None


# ── G3s: the offender at any position ───────────────────────────────────────────────────────────────────────────────────


def test_g3s_the_fold_finds_the_offender_first_middle_and_last() -> None:
    """G3s (SQ62.2, M1). The across ``X`` is refused wherever it stands in a word or a sum: first (``(X @ I).H``, ``(2X + f).H``), middle (``(f.H @ X @ I).H``) and last
    (``((2f).H @ X).H``, ``(f + 2X).H``); each has its admitted twin, the same word with the leg ``f`` in place of ``X``, which builds. Teeth: the mutants 'the fold reads
    only the last part' (Q2) and 'only the first part' (Q1) each redden a different row."""
    V, f, _ = _leg_space()
    X, I = _CrossSide(V), O.IdentityOperator()
    refused = {
        "(X @ I).H": lambda: (X @ I).H,
        "(f.H @ X @ I).H": lambda: (f.H @ X @ I).H,
        "((2f).H @ X).H": lambda: ((2.0 * f).H @ X).H,
        "(2X + f).H": lambda: (2.0 * X + f).H,
        "(f + 2X).H": lambda: (f + 2.0 * X).H,
        "(f.H @ (2X + f)).H": lambda: (f.H @ (2.0 * X + f)).H,
    }
    admitted = {
        "(f @ I).H": lambda: (f @ I).H,
        "(f.H @ f @ I).H": lambda: (f.H @ f @ I).H,
        "((2f).H @ f).H": lambda: ((2.0 * f).H @ f).H,
        "(2f + f).H": lambda: (2.0 * f + f).H,
        "(f.H @ (2f + f)).H": lambda: (f.H @ (2.0 * f + f)).H,
    }
    for name, thunk in refused.items():
        with pytest.raises(O.AcrossPairing):
            thunk()
        assert name
    for name, thunk in admitted.items():
        assert O.posed(thunk()) and name


# ── G3t: the values of the arms ─────────────────────────────────────────────────────────────────────────────────────────


def test_g3t_the_canonical_maps_and_the_zero_end_where_the_identification_puts_them() -> None:
    """G3t (SQ62.3: Q9, Q10). Under ``L = LabelIdentification({a})`` the adjoint of the placed identity on ``T`` has both ends ``T*.riesz(on={a})`` (not ``T``), and the adjoint of a
    zero ``T -> W`` has the ends ``(W*.riesz({a}), T*.riesz({a}))``; the expected ends are spelled from ``dual`` and ``riesz``, not from the identification. Teeth: a ``CanonicalMap`` or
    ``ZeroMorphism`` adjoint that ignores ``relative_to`` (it gives the ends of the whole arm)."""
    T = _two_formed()
    W = TensorSpace.of_axes(Factor(OE._axis("a", _WA), OE._DV, OE._subquotient(_WA)))
    on = frozenset({"a"})
    L = LabelIdentification(on)
    end_T, end_W = T.dual().riesz(on=on), W.dual().riesz(on=on)
    ident = O.IdentityOperator().placed_on(T, T).adjoint(L)
    assert (ident.domain, ident.codomain) == (end_T, end_T) and end_T != T
    Z = O.ZeroMorphism(domain=T, codomain=W).adjoint(L)
    assert (Z.domain, Z.codomain) == (end_W, end_T) and end_W != W


def test_g3t_a_metric_free_adjoint_is_metric_free_and_an_unbound_scalar_multiple_of_it_builds() -> None:
    """G3t (Q13). ``U = AdjointOperator(2 I + 3 I)`` (the identity, unplaced, so its ends are ``None``) reads ``is_metric_free_adjoint`` True, and ``(2U).H`` builds (a metric-free
    adjoint needs no end); an ``AdjointOperator`` of a field multiplier-like operator reads False. Teeth: the property reading False refuses ``(2U).H`` ``Unbound``."""
    U = O.AdjointOperator(2.0 * O.IdentityOperator() + 3.0 * O.IdentityOperator())
    assert U.is_metric_free_adjoint is True
    built = (2.0 * U).H
    assert O.posed(2.0 * U) and built is not None
    V = nm3_space()
    assert O.AdjointOperator(OE._DenseOp(np.eye(6), V, V)).is_metric_free_adjoint is False


def test_g3t_the_inverse_of_a_label_arm_adjoint_is_relative_to_the_same_identification() -> None:
    """G3t (Q15). ``A.adjoint(L).inverse()`` is the adjoint of ``A``'s inverse relative to ``L``, not the whole one: it is an ``AdjointOperator`` with ``relative_to == L`` and
    applies as ``G^+ (M^{-1})^T G`` of the label arm on a vector (an oracle built by hand from the weights). Teeth: ``inverse`` using ``.H``."""
    V = _two_formed()
    L = LabelIdentification(frozenset({"a"}))
    M = np.random.default_rng(3).standard_normal((6, 6)) + 4.0 * np.eye(6)
    A = OE._DenseOp(M, V, V)
    inv = A.adjoint(L).inverse()
    assert isinstance(inv, O.AdjointOperator) and inv.relative_to == L
    D = _form_diag(_WEIGHTS, frozenset({"a"}), [["a", "b"]])
    x = np.random.default_rng(4).standard_normal(6)
    oracle = _pinv_vec(D) * (np.linalg.inv(M).T @ (D * x))
    got = np.asarray(inv.apply(x.reshape(inv.domain.shape))).ravel()
    assert float(np.abs(got - oracle).max()) <= 64 * EPS * float(np.abs(oracle).max())


def _dense_adjoint_value(op: O.LinearOperator, M: np.ndarray, Dv: np.ndarray, Dw: np.ndarray, d: Identification) -> float:
    """The relative deviation of ``op.adjoint(d)`` from ``G_V^+ M^T G_W`` with the hand diagonals ``Dv`` (domain) and ``Dw`` (codomain)."""
    adj = op.adjoint(d)
    got = _matrix(adj)
    oracle = _pinv_vec(Dv)[:, None] * (M.T * Dw[None, :])
    return float(np.abs(got - oracle).max() / np.abs(oracle).max())


def test_g3t_the_label_arm_value_is_the_hand_formula_on_a_tensor_space_and_on_a_direct_sum() -> None:
    """G3t (SQ62.3, SQ62.4, SQ60.11). ``A.adjoint(L_a)`` equals ``G_a^+ M^T G_a`` (the forms of the slots in ``on`` only, built by hand from the weights) on a strict subset of the
    labels, on a tensor space and on a direct sum whose second summand holds no ``a``; it differs from the whole arm's value by more than 0.1 on both. Teeth: legs that apply the
    whole arm's forms (Q3), a ``lower`` that ignores the labels (Q3b), the legs exchanged (Q4)."""
    rng = np.random.default_rng(7)
    on = frozenset({"a"})
    L = LabelIdentification(on)
    T = _two_formed()
    MT = rng.standard_normal((6, 6))
    A = OE._DenseOp(MT, T, T)
    D = _form_diag(_WEIGHTS, on, [["a", "b"]])
    assert _dense_adjoint_value(A, MT, D, D, L) <= 64 * EPS * 6
    Dw = _form_diag(_WEIGHTS, frozenset({"a", "b"}), [["a", "b"]])
    whole = np.abs(_matrix(A.H) - _matrix(A.adjoint(L))).max()
    assert whole > 0.1, "the fixture does not separate the label arm from the whole arm"
    S = _sum_space()
    MS = rng.standard_normal((8, 8))
    B = OE._DenseOp(MS, S, S)
    DS = _form_diag(_WEIGHTS, on, [["a", "b"], ["c"]])
    assert _dense_adjoint_value(B, MS, DS, DS, L) <= 64 * EPS * 8
    assert np.abs(_matrix(B.H) - _matrix(B.adjoint(L))).max() > 0.1 and Dw.size == 6


def test_g3t_the_two_marginals_read_the_label_arm_as_the_generic_adjoint() -> None:
    """G3t (Q-axis_marginal: the two new ``relative_to != WHOLE`` branches). Over ``T = a (x) b`` and ``L = {b}``: ``R.adjoint(L)`` and ``R.adjoint().adjoint(L)`` (the retraction
    over ``a`` and its pullback) are ``AdjointOperator`` values relative to ``L`` (not the shortcut objects of the whole arm), and each equals the hand formula
    ``G_dom^+ M^T G_cod`` of the forms of ``b`` (``M`` the dense matrix of the arrow, assembled from ``apply``). Teeth: a branch that returns the shortcut for any identification."""
    T = _two_formed()
    on = frozenset({"b"})
    L = LabelIdentification(on)
    R = AxisRetractionOperator.of(T, "a")
    P = R.adjoint()
    for op, dom_layout, cod_layout in ((R, [["a", "b"]], [["b"]]), (P, [["b"]], [["a", "b"]])):
        h = op.adjoint(L)
        assert isinstance(h, O.AdjointOperator) and h.relative_to == L and h != op.adjoint()
        M = _matrix(op)
        Dv = _form_diag(_WEIGHTS, on, dom_layout)  # the adjoint's codomain is the dual of the domain: G_V^+ on the slots of b
        Dw = _form_diag(_WEIGHTS, on, cod_layout)
        assert _dense_adjoint_value(op, M, Dv, Dw, L) <= 64 * EPS * 6


def test_g3t_an_identification_adjoint_composes_with_a_metric_free_adjoint_on_its_own_ends() -> None:
    """G3t (SQ62.4, S1). ``A.adjoint(L) @ AdjointOperator(2 I + 3 I, L)`` builds: the metric-free adjoint is placed on the ends its own identification gives (the inner on ``T``,
    not on the adjoint's ends), and applies as ``5 A.adjoint(L)``. First red: ``IncompatibleOperatorComposition``. Teeth: ``_placed`` dropping ``relative_to`` (Q11)."""
    T = _two_formed()
    L = LabelIdentification(frozenset({"a"}))
    M = np.random.default_rng(6).standard_normal((6, 6))
    A = OE._DenseOp(M, T, T)
    h = A.adjoint(L)
    U = O.AdjointOperator(2.0 * O.IdentityOperator() + 3.0 * O.IdentityOperator(), L)
    word = h @ U
    x = np.random.default_rng(8).standard_normal(6).reshape(h.domain.shape)
    got, want = np.asarray(word.apply(x)).ravel(), 5.0 * np.asarray(h.apply(x)).ravel()
    assert float(np.abs(got - want).max()) <= 64 * EPS * float(np.abs(want).max())


# ── G3u: typed refusals and the parse of an identification ─────────────────────────────────────────────────────────────


def test_g3u_a_label_identification_parses_its_labels() -> None:
    """G3u (SQ60.6). Any iterable of labels is frozen to a ``frozenset`` (a set, a list, a tuple and a generator equal the frozenset form and hash alike); the EMPTY set is refused at
    construction (the adjoint relative to no identification is the dual), and so is a bare string (it would read as its characters). ``DualPairing(V, ()).adjoint(A)`` is ``A.dual()``."""
    ref = LabelIdentification(frozenset({"a", "b"}))
    for spelled in ({"a", "b"}, ["a", "b"], ("b", "a"), (l for l in "ab"), frozenset({"a", "b"})):
        made = LabelIdentification(spelled)
        assert made == ref and hash(made) == hash(ref) and isinstance(made.on, frozenset)
    if __debug__:  # the two misuse checks of the parse are under ``if __debug__:`` (SQ60.6)
        with pytest.raises(ValueError, match="label set is empty"):
            LabelIdentification(frozenset())
        with pytest.raises(ValueError, match="label set is empty"):
            LabelIdentification([])
        with pytest.raises(TypeError):
            LabelIdentification("ab")
    with pytest.raises(ValueError):  # reading the identification of a pairing with no labels is refused in both interpreters
        DualPairing(_two_formed(), ()).identification
    T = _two_formed()
    A = OE._DenseOp(np.eye(6), T, T)
    assert DualPairing(T, ()).adjoint(A) == A.dual()


def test_g3u_a_refusal_is_typed_where_an_identification_does_not_meet_a_space() -> None:
    """G3u (SQ60.6, SQ60.8, SQ62.5). A label the space does not hold, and a label whose slot is formless, are refused ``NotIdentifiable`` (a ``MissingAdjoint``) by
    ``op.adjoint(d)`` and by the constructor, and ``posed`` reads False: no ``KeyError`` and no ``ValueError`` reaches a caller. Three operators (a dense map, the placed identity, a
    zero) and two spaces (the two-formed one and a space with a formless energy slot) are read."""
    T = _two_formed()
    E = TensorSpace.of_axes(hand_energy_factor(2), Factor(OE._axis("b", _WB), OE._DV, OE._subquotient(_WB)))
    cases = []
    for space, labels in ((T, {"zz"}), (T, {"a", "zz"}), (E, set(E.labels))):
        d = LabelIdentification(frozenset(labels))
        cases += [
            (OE._DenseOp(np.eye(space.n_coordinates), space, space), d),
            (O.IdentityOperator().placed_on(space, space), d),
            (O.ZeroMorphism(domain=space, codomain=space), d),
        ]
    for op, d in cases:
        assert O.posed(op, d) is False
        for thunk in (lambda op=op, d=d: op.adjoint(d), lambda op=op, d=d: O.AdjointOperator(op, d)):
            with pytest.raises(O.NotIdentifiable):
                thunk()
    assert issubclass(O.UnmetIdentification, O.MissingAdjoint) and issubclass(O.UnmetIdentification, O.NotIdentifiable)


def test_g3u_an_identification_refuses_a_space_it_does_not_apply_to_so_no_leg_exists_there() -> None:
    """G3u (SQ64.2, N2). ``Identification.at(V)`` raises ``NotIdentifiable`` where the identification does not meet ``V`` (a label the space does not hold, a formless slot of the
    labels), on the one constructor of a ``RieszPair``, so a leg at such a space cannot be spelled; the whole arm meets every space. The unplaced adjoint relative to an unmet
    identification, placed later between spaces (``I @ AdjointOperator(2I + 3I, Lzz)``), is refused with the same type, and no ``KeyError`` or ``ValueError`` reaches the caller.
    First red at 06a8aac85: ``at`` returns a pair, whose ``codomain`` raises ``KeyError``."""
    T = _two_formed()
    E = TensorSpace.of_axes(hand_energy_factor(2), Factor(OE._axis("b", _WB), OE._DV, OE._subquotient(_WB)))
    for space, labels in ((T, {"zz"}), (T, {"a", "zz"}), (E, set(E.labels))):
        with pytest.raises(O.NotIdentifiable):
            LabelIdentification(frozenset(labels)).at(space)
    assert WHOLE.at(T).partner == T.dual() and WHOLE.at(E).partner == E.dual()
    V = DirectSumSpace.of_pairs((("x", T), ("y", E)))  # a sum asks its summands: an unknown label, and a label held by a formless slot of a summand, are unmet
    for labels in ({"zz"}, {"a", "zz"}, {"a"} | set(E.labels)):
        assert LabelIdentification(frozenset(labels)).meets(V) is not None, labels
        with pytest.raises(O.NotIdentifiable):
            LabelIdentification(frozenset(labels)).at(V)
    assert LabelIdentification(frozenset({"a"})).meets(V) is None
    assert LabelIdentification(frozenset({"a"})).at(T).partner == T.riesz(on={"a"})
    Lzz = LabelIdentification(frozenset({"zz"}))
    with pytest.raises(O.NotIdentifiable):
        O.RieszLowerOperator(Lzz.at(T))
    placed_between = O.IdentityOperator().placed_on(T, T)
    with pytest.raises(O.NotIdentifiable):
        placed_between @ O.AdjointOperator(2.0 * O.IdentityOperator() + 3.0 * O.IdentityOperator(), Lzz)


def _u_space():
    """The space of ``b`` alone: the middle of ``T -> U -> T`` has no slot labelled ``a``."""
    return TensorSpace.of_axes(Factor(OE._axis("b", _WB), OE._DV, OE._subquotient(_WB)))


def _n1_words():
    """``C @ B : T -> U -> T`` through a space without ``a``, ``P @ R`` and ``I - P @ R`` (the retraction over ``a`` and its pullback, the shape of scattering through the moment
    space under the transport pairing on the angular label)."""
    T, U = _two_formed(), _u_space()
    rng = np.random.default_rng(1)
    B, C = OE._DenseOp(rng.standard_normal((2, 6)), T, U), OE._DenseOp(rng.standard_normal((6, 2)), U, T)
    R = AxisRetractionOperator.of(T, "a")
    P = R.adjoint()
    I = O.IdentityOperator().placed_on(T, T)
    return T, {"C @ B": C @ B, "P @ R": P @ R, "I - P @ R": I - P @ R}, (B, C)


def test_g3u_a_word_through_a_space_without_the_label_has_the_label_arms_adjoint_when_its_own_ends_carry_it() -> None:
    """G3u (SQ64.1, N1). The identification applies to an adjoint when it meets the operator's OWN ends, because the value ``lower . A^T . raise`` reads only them; a middle space
    without the label is legal and does not lie across. Under ``L = {a}``, ``C @ B`` (``T -> U -> T`` with ``U`` holding only ``b``), ``P @ R`` and ``I - P @ R`` build at all three
    doors and equal the hand oracle ``G_a^+ M^T G_a`` (the forms of the slot ``a`` only, built from the fixture's weights) to 64 eps; each equals the adjoint of the SAME matrix written as one
    operator, and ``C @ B`` differs from the whole arm's value by more than 0.1. A word whose OWN end lacks the label (``B @ C : U -> T -> U``) is still refused ``UnmetIdentification``.
    First red at 06a8aac85: the three words are refused ``NotIdentifiable`` at their interior atom (25 of 174 angular-labelled population operators, ``test_one_adjoint_census.py``)."""
    T, words, (B, C) = _n1_words()
    L = LabelIdentification(frozenset({"a"}))
    D = _form_diag(_WEIGHTS, frozenset({"a"}), [["a", "b"]])
    for name, op in words.items():
        assert _doors(op, L)[:3] == (True, "built", "built"), (name, _doors(op, L))
        M = _matrix(op)
        assert _dense_adjoint_value(op, M, D, D, L) <= 64 * EPS * 6, name
        one = OE._DenseOp(M, T, T)
        assert _doors(one, L)[:3] == _doors(op, L)[:3]
        assert float(np.abs(_matrix(one.adjoint(L)) - _matrix(op.adjoint(L))).max()) <= 64 * EPS * float(np.abs(M).max() + 1.0), name
        if name == "C @ B":  # the word that does not commute with the b-weights separates the two arms; ``P @ R`` commutes with them (the b slot passes through), so its two values agree
            assert float(np.abs(_matrix(op.H) - _matrix(op.adjoint(L))).max()) > 0.1, name
    with pytest.raises(O.UnmetIdentification) as refused:
        (B @ C).adjoint(L)
    assert "OperatorProduct" in str(refused.value) and O.posed(B @ C, L) is False
    with pytest.raises(O.AcrossPairing):  # the planted across atom is still refused where its own ends carry the label
        OE._DenseOp(np.eye(6), T, L.partner(T)).adjoint(L)


def test_g3m_the_label_arm_on_all_labels_has_the_whole_arms_actions_on_a_direct_sum_too() -> None:
    """G3m (SQ63.5), the direct sum. On ``_sum_space()`` (a tensor summand ``a (x) b`` and a summand ``c`` that holds no label of the first) the ``lower`` and ``raise_`` of
    ``LabelIdentification(all factor labels)`` equal those of ``WHOLE`` bitwise on coordinates, and the partners differ."""
    V = _sum_space()
    ALL = LabelIdentification(V.factor_labels())
    rng = np.random.default_rng(11)
    x, y = rng.standard_normal(V.n_coordinates), rng.standard_normal(V.n_coordinates)
    assert np.array_equal(np.asarray(ALL.lower(V, x)).ravel(), np.asarray(WHOLE.lower(V, x)).ravel())
    assert np.array_equal(np.asarray(ALL.raise_(V, y)).ravel(), np.asarray(WHOLE.raise_(V, y)).ravel())
    assert ALL.partner(V) == V.riesz() and ALL.partner(V) != WHOLE.partner(V)


def test_g3q_a_sum_asks_the_flag_and_not_the_class_whether_it_distributes() -> None:
    """G3q (SQ64.3, V16). ``I + U`` with ``U = AdjointOperator(2 I + 3 I)`` (metric-free, not a ``CanonicalMap``) has an adjoint that distributes over its terms: it is not an
    ``AdjointOperator`` wrapper, on both arms. Teeth: a sum that asks ``isinstance(term, CanonicalMap)`` keeps the wrapper for it (the class and the flag are two spellings of one
    question, and the flag is the definition)."""
    U = O.AdjointOperator(2.0 * O.IdentityOperator() + 3.0 * O.IdentityOperator())
    S = O.IdentityOperator() + U
    assert S.is_metric_free_adjoint and not isinstance(U, O.CanonicalMap)
    for d in (WHOLE, LabelIdentification(frozenset({"a"}))):
        assert not isinstance(S.adjoint(d), O.AdjointOperator), d
# ── G3v: the end named once, the pair's actions, the typing ────────────────────────────────────────────────────────────


def test_g3v_the_end_of_an_adjoint_is_one_method_of_the_identification() -> None:
    """G3v (SQ60.7). ``Identification.adjoint_end(E)`` is ``E.dual()``'s partner, on both arms; and no module of ``orpheus/`` spells ``partner(<x>.dual())`` outside ``identification.py``
    (6 sites at the unit's first tip). Control: the planted spelling is counted."""
    T = _two_formed()
    on = frozenset({"a"})
    assert WHOLE.adjoint_end(T) == T and LabelIdentification(on).adjoint_end(T) == T.dual().riesz(on=on)

    def spelled(text: str) -> int:
        return sum(
            isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and n.func.attr == "partner" and len(n.args) == 1
            and isinstance(n.args[0], ast.Call) and isinstance(n.args[0].func, ast.Attribute) and n.args[0].func.attr == "dual"
            for n in ast.walk(ast.parse(text))
        )

    assert spelled("def f(d, E):\n    return d.partner(E.dual())\n") == 1
    found = {str(p.relative_to(ROOT)): spelled(p.read_text()) for p in sorted((ROOT / "orpheus").rglob("*.py")) if p.name != "identification.py"}
    assert sum(found.values()) == 0, {k: v for k, v in found.items() if v}


def test_g3v_a_riesz_pair_names_its_two_actions() -> None:
    """G3v (SQ60.4). ``RieszPair.lower(x)`` and ``raise_(x)`` equal the identification's actions at the pair's space, bitwise, on both arms, and ``RieszLowerOperator`` and
    ``RieszRaiseOperator`` apply them (a leg reads no ``riesz_pair.identification``, which ``test_g3e_the_door_is_one_fold_read_by_exactly_three_functions`` counts)."""
    T = _two_formed()
    x = np.random.default_rng(9).standard_normal(T.shape)
    for d in (WHOLE, LabelIdentification(frozenset({"a"}))):
        pair = d.at(T)
        assert np.array_equal(np.asarray(pair.lower(x)), np.asarray(d.lower(T, x)))
        assert np.array_equal(np.asarray(pair.raise_(x)), np.asarray(d.raise_(T, x)))
        assert np.array_equal(np.asarray(O.RieszLowerOperator(d.at(T)).apply(x)), np.asarray(pair.lower(x)))


def test_g3v_the_two_metric_verbs_of_a_tensor_space_are_the_form_verbs_on_the_formed_slots() -> None:
    """G3v (SQ60.11, the tensor twin): ``TensorSpace.apply_metric`` and ``apply_inverse_metric`` are ``apply_form_on`` and ``apply_inverse_form_on`` on ``formed_labels`` (one body,
    by delegation; measured alpha-identical before the collapse)."""
    tree = ast.parse(sp.read("numerics/space.py"))
    fns = dict(_functions(tree))
    for verb, form in (("apply_metric", "apply_form_on"), ("apply_inverse_metric", "apply_inverse_form_on")):
        body = ast.unparse(fns[f"TensorSpace.{verb}"])
        assert form in body and "flat_on" not in body and "sharp_on" not in body, (verb, body)


def test_g3v_no_type_ignore_hides_a_door_or_a_false_return_annotation() -> None:
    """G3v (SQ60.2). ``numerics/`` has no ``# type: ignore`` on a line that calls ``super().adjoint`` or ``super()._adjoint`` or returns ``self.inner`` from an adjoint, and
    ``axis_marginal.py`` has none at all: the two marginals declare one ``@overload`` per arm of ``Identification``. The count of ``type: ignore`` in ``operator.py`` and
    ``axis_marginal.py`` is the amend's before and after (report: ``tools`` reads it)."""
    hits = []
    for p in sorted((ROOT / "orpheus" / "numerics").rglob("*.py")):
        for n, line in enumerate(p.read_text().splitlines(), 1):
            if "type: ignore" in line and ("super().adjoint" in line or "super()._adjoint" in line or "return self.inner" in line):
                hits.append(f"{p.name}:{n}")
    assert not hits, hits
    assert "type: ignore" not in (ROOT / "orpheus" / "numerics" / "axis_marginal.py").read_text()
    tree = ast.parse((ROOT / "orpheus" / "numerics" / "axis_marginal.py").read_text())
    overloaded = [f.name for f in ast.walk(tree) if isinstance(f, ast.FunctionDef) and f.name == "adjoint" and any(ast.unparse(d).endswith("overload") for d in f.decorator_list)]
    assert len(overloaded) == 4, overloaded  # two arms of each of the two marginals
