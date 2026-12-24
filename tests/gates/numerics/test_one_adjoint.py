r"""W2a unit A3, the one adjoint: the adjoint of a composite is ONE value at the composite's own ends, relative to an identification.

Specification: ``.claude/plans/ontology_w2a_a3a5.md``, section 6.3 and the "A3 hand-off". The population-free rows are here; the rows that read A0's population (G3a)
are in ``tests/gates/tools/test_one_adjoint_census.py``. The A5 unit's rows (descent) are here only as the one strict-xfail arm of G3e.

Rows: G3b depth-2 composites over a leg; G3c the 0.35 witness; G3d the kernel coordinate of ``(2.5 I + B).H``; G3e the one door (behaviour and AST); G3f the leg
stamp and the one leg class (A5a: one class, the twin legs of an across operator, the leg's law, the carrier, the battery's position); G3m the two arms of the identification; G3n two object laws pinned False; G3o ``relative_to`` in the key; G3p where the legs are built; G3q the one
distributed adjoint (SQ42); G3r the three doors agree (SQ60.1, SQ62.1, SQ62.6); G3s the fold's offender at any position (SQ62.2); G3t the values of the arms (SQ62.3,
SQ62.4, SQ60.11); G3u the typed refusals and the parse of an identification (SQ60.6, SQ60.8, SQ62.5); G3v the ends named once, the pair's actions, the typing (SQ60.2,
SQ60.4, SQ60.7). The oracles of the G3t value rows are built by hand from the weights the fixtures were given, never from ``metric_diagonal()``, so on those rows the
input axis is independent of the production metric. Every assertion reads alike under ``python -O`` and plain; helpers raise.
"""

from __future__ import annotations

import ast
import gc
import pathlib
import re
from dataclasses import dataclass

import numpy as np
import pytest

from orpheus.numerics import operator as O
from orpheus.numerics.axis import Axis
from orpheus.numerics.coupled_system import CoupledField, CoupledOperator, CoupledSubstitutionOperator, SystemRestrictionOperator
from orpheus.numerics.declaration import Coord, Spanned
from orpheus.numerics.factor import Factor, Subquotient
from orpheus.numerics.green_operator import GreenOperator
from orpheus.numerics.identification import WHOLE, Identification, LabelIdentification, RieszPair, WholeIdentification
from orpheus.numerics.pairing import DualPairing
from orpheus.numerics.axis_marginal import AxisRetractionOperator
from orpheus.numerics.direct_sum import DirectSumSpace
from orpheus.numerics.elementary_operators import DiagonalOperator
from orpheus.numerics.matrix_inverse_operator import MatrixInverseOperator
from orpheus.numerics.metric import DenseMetric, MetricSide, _DenseForm
from orpheus.numerics.space import CarrierSpec, FunctionSpace, TensorSpace
from orpheus.sn.operators.streaming import StreamingCollisionOperator
from tests._harness import operator_ends as OE
from tests.gates.sn.operators.test_loss_transpose_solve import _cyl_degenerate, _fresh_source, _loss
from tests._harness.one_leg import RIESZ_LEGS, leg_constructions, with_one_leg_dropped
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
    return V, O.RieszLeg(WHOLE.at(V)), O.RieszLeg(WHOLE.at(V))


def _descending(M: np.ndarray, V: FunctionSpace, d: Identification = WHOLE) -> np.ndarray:
    r""":math:`M (I - P_V)`: the planted matrix with the kernel directions of ``V``'s form sent to zero, so it descends whatever its codomain."""
    K = d.kernel_basis(V)
    return M - (M @ K) @ K.T


def _two_formed():
    wa, wb = [1.0, 2.0, 0.0], [2.0, 3.0]
    return TensorSpace.of_axes(Factor(OE._axis("a", wa), OE._DV, OE._subquotient(wa)), Factor(OE._axis("b", wb), OE._DV, OE._subquotient(wb)))


# ── G3b: depth-2 composites over a leg ──────────────────────────────────────────────────────────────────────────────────


def test_g3b_depth_two_composites_over_a_leg_build_as_one_adjoint() -> None:
    """G3b. ``(2f).H``, ``(2(2f).H).H``, ``((f+f').H @ I).H``, ``(2f).H.dual().H`` and ``((f@I).H + f.H).H`` build as an ``AdjointOperator`` and are posed; the
    words over the across ``X`` (``(2X).H``, ``((2f).H @ X).H``) build too, with the hand value ``G^+ M^T G_W`` (SQ67.1). First red of those two at 2db5cea33: refused
    ``AcrossPairing``; teeth: the across arm restored."""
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
    for name, op in {"(2X).H": 2.0 * X, "((2f).H @ X).H": (2.0 * f).H @ X}.items():
        _assert_adjoint_is_the_hand_formula(op, name)


def _assert_adjoint_is_the_hand_formula(op, name: str) -> None:
    """``op.H`` equals ``G_V^+ M^T G_W`` (the forms of the operator's own ends, read as their metric diagonals) to 64 eps of the oracle's max norm, at all three doors."""
    assert _doors(op, WHOLE)[:3] == (True, "built", "built"), (name, _doors(op, WHOLE))
    gv, gw = (np.asarray(s.metric_diagonal(), float).ravel() for s in (op.domain, op.codomain))
    oracle = np.diag(_pinv_vec(gv)) @ _matrix(op).T @ np.diag(gw)
    assert float(np.abs(_matrix(op.H) - oracle).max()) <= 64 * EPS * float(np.abs(oracle).max() + 1.0), name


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


def test_g3e_all_three_doors_build_an_across_operator_with_one_value() -> None:
    """G3e, behaviour (SQ67.1, overturning SQ51 (1)). For an across ``X : V -> V*``: ``posed(X)`` is True and ``X.H`` and ``AdjointOperator(X)`` both build ``G^+ M^T G^+``, at the ends
    ``V* -> V`` against the ``V -> V*`` of ``X.dual()``. First red at 2db5cea33: refused ``AcrossPairing`` at all three doors."""
    X = _CrossSide(nm3_space())
    _assert_adjoint_is_the_hand_formula(X, "X")
    h, c = X.H, O.AdjointOperator(X)
    assert h.domain == X.codomain and h.codomain == X.domain and np.array_equal(_matrix(h), _matrix(c))
    assert X.dual().domain == X.domain and h.domain != X.dual().domain
    assert issubclass(O.Unbound, O.MissingAdjoint)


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
        "unmet_sites": _instantiators_of(tree, "UnmetIdentification"),
        "public_adjoint_defs": sorted(q for q in fns if q.rsplit(".", 1)[-1] == "adjoint"),
        "value_rule_defs": sorted(q for q in fns if q.rsplit(".", 1)[-1] == "_adjoint"),
        "has_distributes": "DistributesAdjoint" in classes,
        "has_adjoint_parts": "_adjoint_parts" in defs,
        "bad_defaults": bad_defaults,
        "fold_instantiates": sorted({n.func.id for n in ast.walk(fns["adjoint_refusal"]) if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id[0].isupper()}) if "adjoint_refusal" in fns else [],
        "retired_names": sorted(({"_lies_across", "_judged", "_across_offender"} & defs) | ({"AcrossPairing"} & classes)),
        "unmet_reads_own_ends_only": "adjoint_refusal" in fns and "_ends" in {n.id for n in ast.walk(fns["adjoint_refusal"]) if isinstance(n, ast.Name)}
        and not {"operands", "_judged"} & {n.attr if isinstance(n, ast.Attribute) else n.id for n in ast.walk(fns["adjoint_refusal"]) if isinstance(n, (ast.Attribute, ast.Name))},
        "refusal": ast.unparse(fns["adjoint_refusal"]) if "adjoint_refusal" in fns else "",
        "posed": ast.unparse(fns["posed"]) if "posed" in fns else "",
        "init": ast.unparse(fns["AdjointOperator.__init__"]) if "AdjointOperator.__init__" in fns else "",
        "linear_adjoint": ast.unparse(fns["LinearOperator.adjoint"]) if "LinearOperator.adjoint" in fns else "",
        # the legs' ACTIONS only: the leg's own law (``_adjoint``) compares identifications, which is what the law is about
        "leg_reach_throughs": sum(isinstance(n, ast.Attribute) and n.attr == "identification" and isinstance(n.value, ast.Attribute) and n.value.attr == "riesz_pair"
                                  for c in ast.walk(tree) if isinstance(c, ast.ClassDef) and c.name.startswith("Riesz")
                                  for f in c.body if isinstance(f, ast.FunctionDef) and f.name != "_adjoint" for n in ast.walk(f)),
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


def test_g3e_the_door_is_one_predicate_read_by_exactly_three_functions() -> None:
    """G3e, AST over ``numerics/operator.py`` (SQ59, SQ60.1, SQ60.3). ``adjoint_refusal`` is called by exactly ``posed``, ``LinearOperator.adjoint`` (the door of ``op.adjoint(d)``,
    whose value rules are the ``_adjoint`` methods consulted AFTER the fold) and ``AdjointOperator.__init__``; ``adjoint`` is defined publicly only by ``LinearOperator`` (every other
    class overrides ``_adjoint``; the only other ``adjoint`` defs are the typed faces of the door, one ``@overload`` per arm and an implementation that is exactly ``return super().adjoint(relative_to)``, which ``test_g3e_only_the_door_and_its_typed_faces_define_a_public_adjoint_anywhere_in_orpheus`` reads over all of ``orpheus/``); ``Unbound`` and ``UnmetIdentification`` are instantiated only in
    ``adjoint_refusal``, whose constructed refusals are those two and ``MissingAdjoint``: three arms, no across arm (SQ67.1: no ``AcrossPairing``,
    ``_lies_across``, ``_judged`` or ``_across_offender``); no ``DistributesAdjoint`` and no ``_adjoint_parts``; no parameter named ``relative_to`` or ``identification`` has a ``None`` default or an ``Any`` annotation anywhere in ``numerics/``; the legs reach the identification
    through the pair's ``lower`` (0 reads of ``riesz_pair.identification`` outside the legs' own ``_adjoint``, which compares it). First red: ``UnmetIdentification`` and ``LinearOperator._adjoint`` do not exist; teeth: M3-4 and the
    mutants of the amend battery (an override that bypasses the door)."""
    got = _g3e_census(sp.read("numerics/operator.py"))
    assert got["adjoint_refusal_callers"] == ["AdjointOperator.__init__", "LinearOperator.adjoint", "posed"], got["adjoint_refusal_callers"]
    assert got["public_adjoint_defs"] == ["LinearOperator.adjoint"], got["public_adjoint_defs"]
    assert _public_adjoint_offenders({str(p.relative_to(ROOT)): p.read_text() for p in sorted((ROOT / "orpheus").rglob("*.py"))}) == []
    assert got["value_rule_defs"] == ["AdjointOperator._adjoint", "CanonicalMap._adjoint", "LinearOperator._adjoint", "OperatorSum._adjoint", "RieszLeg._adjoint", "ZeroMorphism._adjoint"], got["value_rule_defs"]
    assert got["unbound_sites"] == ["adjoint_refusal"] and got["unmet_sites"] == ["adjoint_refusal"], (got["unbound_sites"], got["unmet_sites"])
    assert got["fold_instantiates"] == ["MissingAdjoint", "Unbound", "UnmetIdentification"], got["fold_instantiates"]
    assert got["retired_names"] == [], got["retired_names"]
    assert "MissingAdjoint(" in str(got["refusal"]) and "adjointable" in str(got["refusal"]), "the adjointable arm is not the first arm of the fold"
    assert not got["has_distributes"] and not got["has_adjoint_parts"]
    assert got["unmet_reads_own_ends_only"], "the meeting fold reads the parts: the identification applies to the operator's OWN ends only (SQ64.1)"
    assert "adjoint_refusal" in str(got["posed"]) and "is None" in str(got["posed"])
    assert "raise" in str(got["init"]) and "adjoint_refusal" in str(got["init"])
    assert "adjoint_refusal" in str(got["linear_adjoint"]) and "_adjoint(" in str(got["linear_adjoint"]) and "adjointable" not in str(got["linear_adjoint"])
    assert got["leg_reach_throughs"] == 0, "a leg reads riesz_pair.identification instead of the pair's own lower"
    total = sum(_g3e_census(p.read_text())["bad_defaults"] for p in sorted((ROOT / "orpheus" / "numerics").rglob("*.py")))  # type: ignore[misc]
    assert total == 0, f"{total} relative_to/identification parameters carry a None default or an Any annotation"


def test_g3e_the_census_has_teeth_on_planted_controls() -> None:
    """Controls (X1): a planted class ``AcrossPairing``, a planted call of ``adjoint_refusal``, a planted ``_adjoint_parts``, a planted ``relative_to: Any = None``, a planted
    public ``adjoint`` override and a planted ``riesz_pair.identification`` read each move the census by one."""
    text = sp.read("numerics/operator.py")
    base = _g3e_census(text)
    planted = {
        "retired_names": "class AcrossPairing:\n    pass\n",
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


def _retired_spellings(identification_text: str, texts: list[str]) -> tuple[int, int, int]:
    """``(defs of raise_ in the identification module, _kind declarations, _opposite defs)``, the last two over the class bodies of the classes whose name starts ``Riesz``."""
    raises = sum(isinstance(n, ast.FunctionDef) and n.name == "raise_" for n in ast.walk(ast.parse(identification_text)))
    kinds = opposites = 0
    for text in texts:
        for c in (n for n in ast.walk(ast.parse(text)) if isinstance(n, ast.ClassDef) and n.name.startswith("Riesz")):
            for st in c.body:
                targets = st.targets if isinstance(st, ast.Assign) else [st.target] if isinstance(st, ast.AnnAssign) else []
                kinds += sum(getattr(t, "id", None) == "_kind" for t in targets)
                opposites += isinstance(st, ast.FunctionDef) and st.name == "_opposite"
    return raises, kinds, opposites


def test_g3e_the_reader_of_the_door_sees_a_fold_that_reads_the_parts() -> None:
    """Control (X1): a planted ``adjoint_refusal`` that reads ``op.operands`` reads ``unmet_reads_own_ends_only`` False; the tree reads True."""
    text = sp.read("numerics/operator.py")
    planted = text + "\n\ndef adjoint_refusal(op, identification=WHOLE):\n    ends = _ends(op)\n    return [p for p in op.operands]\n"
    assert _g3e_census(text)["unmet_reads_own_ends_only"] and not _g3e_census(planted)["unmet_reads_own_ends_only"]


def test_g3e_no_leg_is_told_from_another_by_a_direction() -> None:
    """G4. ``identification.py`` defines no ``raise_`` and no ``Riesz`` class of ``orpheus/`` declares ``_kind`` or defines ``_opposite``. Planted controls: a source holding one of each counts one of
    each. First red at 8f37b4bcf."""
    texts = [p.read_text() for p in sorted((ROOT / "orpheus").rglob("*.py"))]
    assert _retired_spellings(sp.read("numerics/identification.py"), texts) == (0, 0, 0)
    planted = "class RieszQ:\n    _kind = 'q'\n\n    def _opposite(self, p):\n        return p\n"
    assert _retired_spellings("class A:\n    def raise_(self, x):\n        return x\n", [planted]) == (1, 1, 1)


def test_g3e_the_descent_arm_has_one_site() -> None:
    """G3e, the A5 arm: ``NotDescending`` is instantiated only in ``_descent_refusal``, which only ``adjoint_refusal`` calls."""
    tree = _operator_tree()
    assert _instantiators_of(tree, "NotDescending") == ["_descent_refusal"]
    assert _callers_of(tree, "_descent_refusal") == ["adjoint_refusal"]


# ── G3f: the leg stamp ──────────────────────────────────────────────────────────────────────────────────────────────────


def test_g3f_a_leg_carries_its_riesz_pair_and_nothing_else_does() -> None:
    """G3f. A leg built from a Riesz pair is a ``RieszLeg`` with ``riesz_pair == the pair``; a leg is its pair (SQ77): two legs minted apart are equal and hash alike, legs of different pairs are not equal,
    and no leg caches another. Relative to its own identification its adjoint is the leg at the dual pair (SQ89, I3) with no test on the ends (SQ69.3), on both arms, and ``leg.H.H == leg``;
    ``(2f).H`` builds; the space route mints ``WHOLE.at(V)``; ``_DualOperator``, ``InverseOperator`` and ``AdjointOperator`` have no attribute ``riesz_pair``; a planted generic ``V -> V*``
    operator is no ``RieszLeg`` and its ``.H`` is the generic arrow."""
    V = nm3_space()
    pair = WHOLE.at(V)
    assert isinstance(pair, RieszPair) and pair.space is V and pair.identification == WHOLE and pair.partner == V.dual()
    leg = O.RieszLeg(WHOLE.at(V))
    assert leg.riesz_pair == pair
    twin = O.RieszLeg(WHOLE.at(V))
    assert leg == twin and hash(leg) == hash(twin) and leg != O.RieszLeg(WHOLE.at(V.dual())), "a leg is not keyed by its pair"
    assert isinstance(leg.H, O.RieszLeg) and leg.H.riesz_pair == pair.dual() and leg.H.H == leg, "leg.H is not the leg at the dual pair"
    assert "_partner_leg" not in vars(leg.H), "a leg holds a cache of its sibling"
    for d in (LabelIdentification({"a"}), LabelIdentification({"a", "b"})):
        T = _two_formed()
        for own in (O.RieszLeg(d.at(T)), O.RieszLeg(d.at(d.partner(T)))):
            h = own.adjoint(d)
            assert isinstance(h, O.RieszLeg) and h.riesz_pair == own.riesz_pair.dual() and h.adjoint(d) == own, f"the leg at {own.riesz_pair.space!r} under {d!r}"
    T = _two_formed()
    assert O.RieszLeg(WHOLE.at(T)) != O.RieszLeg(LabelIdentification({"a"}).at(T)), "the key of a leg does not carry the identification"
    assert isinstance((2.0 * leg).H, O.AdjointOperator)
    space_route = O.RieszLeg  # the space route under test, spelled through a name: the ratchet of G3p counts callers of the route, not this test of the route itself
    assert space_route(V).riesz_pair == WHOLE.at(V), "the space route does not mint WHOLE.at(space)"
    f = O.RieszLeg(WHOLE.at(V))
    assert pair.dual() == WHOLE.at(V.dual())
    for wrapper in (f.dual(), O.AdjointOperator(f), O.InverseOperator(O.IdentityOperator().placed_on(V, V))):
        assert not hasattr(wrapper, "riesz_pair"), f"{type(wrapper).__name__} carries a stamp"
    assert not isinstance(_CrossSide(V), O.RieszLeg)
    assert isinstance(_CrossSide(V).H, O.AdjointOperator)


def test_g3f_the_dual_of_a_legs_adjoint_is_the_other_legs_value() -> None:
    """I3 as a law of the value: ``(2f).H.dual().H`` builds (G3b) and the adjoint of a leg is the leg of the identification of the dual space."""
    V, f, _ = _leg_space()
    h = (2.0 * f).H
    assert h.domain == V.dual() and h.codomain == V
    assert isinstance(h.dual().H, O.AdjointOperator)


# ── A5a: one Riesz leg class (SQ77, SQ89) ──────────────────────────────────────────────────────────────────────────────


@pytest.mark.parametrize("d", [WHOLE, LabelIdentification({"a"}), LabelIdentification({"a", "b"})], ids=["WHOLE", "L{a}", "L{a,b}"])
def test_one_class_the_raising_leg_at_a_space_is_the_leg_at_its_partner(d: Identification) -> None:
    """One class. The raising leg at ``V`` is ``RieszLeg(d.at(d.partner(V)))``, from the partner of ``V`` to ``V``; no class is named for a direction. Positive controls: ``RieszLeg`` exists, and a
    generic ``V -> V*`` operator is no ``RieszLeg``. First red at 8f37b4bcf: ``RieszLeg`` is abstract (``TypeError``)."""
    V = _two_formed()
    leg = O.RieszLeg(d.at(d.partner(V)))
    assert leg.domain == d.partner(V) and leg.codomain == V
    assert not hasattr(O, "RieszLowerOperator") and not hasattr(O, "RieszRaiseOperator")
    assert hasattr(O, "RieszLeg") and not isinstance(_CrossSide(V), O.RieszLeg)


def test_the_twin_legs_of_an_across_operator_are_one_leg() -> None:
    """For an across ``A : V -> V*`` the two legs of ``A.H`` are equal; for ``B : V -> V`` on a non-flat metric they are not. First red at 8f37b4bcf: the two legs have different classes."""
    V = nm3_space()
    h = _CrossSide(V).H
    assert h._domain_leg == h._codomain_leg, (h._domain_leg.riesz_pair, h._codomain_leg.riesz_pair)
    B = OE._DenseOp(np.eye(V.n_coordinates), V, V)
    k = B.H
    assert k._domain_leg != k._codomain_leg, "the legs of an endomorphism's adjoint are one leg on a non-flat metric"


_LEG_ARMS = [WHOLE, LabelIdentification({"a"}), LabelIdentification({"a", "b"}), LabelIdentification(())]


@pytest.mark.parametrize("d", _LEG_ARMS, ids=["WHOLE", "L{a}", "L{a,b}", "L{}"])
def test_the_law_of_a_leg_is_the_leg_at_the_dual_pair(d: Identification) -> None:
    """Relative to its own identification ``d`` the adjoint of a leg ``l`` is ``RieszLeg(l.riesz_pair.dual())``, at the ends ``d.adjoint_end`` of the leg's ends, with the value of the hand matrix
    ``G_dom^+ M^T G_cod`` of the forms of the fixture weights; relative to another identification it is the generic ``AdjointOperator``. First red at 8f37b4bcf: ``RieszLeg`` is abstract (``TypeError``)."""
    T = _two_formed()
    on = frozenset({"a", "b"}) if d is WHOLE else d.on
    g = _form_diag(_WEIGHTS, on, [["a", "b"]])
    forms = {T: g, d.partner(T): _pinv_vec(g)}
    for V in (T, d.partner(T)):
        leg = O.RieszLeg(d.at(V))
        h = leg.adjoint(d)
        assert isinstance(h, O.RieszLeg) and h.riesz_pair == leg.riesz_pair.dual(), type(h).__name__
        assert h.domain == d.adjoint_end(leg.codomain) and h.codomain == d.adjoint_end(leg.domain)
        M = np.diag(forms[V])
        want = np.diag(_pinv_vec(forms[V])) @ M.T @ np.diag(forms[d.partner(T) if V is T else T])
        assert float(np.abs(_matrix(h) - want).max()) <= 64 * EPS * float(np.abs(want).max() + 1.0)
    other = LabelIdentification({"b"}) if d is not WHOLE else LabelIdentification({"a"})
    assert isinstance(O.RieszLeg(d.at(T)).adjoint(other), O.AdjointOperator), "a leg is a leg of its own identification only"


_TRANSPOSE_ARMS = [WHOLE, LabelIdentification({"a"}), LabelIdentification({"a", "b"}), LabelIdentification(())]


@pytest.mark.parametrize("verb", ["apply", "apply_transpose", "dual_apply"])
@pytest.mark.parametrize("d", _TRANSPOSE_ARMS, ids=["WHOLE", "L{a}", "L{a,b}", "L{}"])
def test_a_leg_admits_the_members_of_the_ends_of_its_verb_and_refuses_an_alien_one(d: Identification, verb: str) -> None:
    """SQ103.1. ``apply`` of the leg at ``V`` takes a member of ``V``; its transpose ``f^T : partner(V)* -> V*``, spelled ``apply_transpose`` or ``dual().apply``, takes a member of ``partner(V)*``.
    Each admits its own member, with the leg's coordinates, and refuses (``ValueError``) a member of another space: ``V*`` for ``apply``; for the transpose ``V*`` on the whole arm (where
    ``partner(V)*`` is ``V``) and ``V`` on a label arm. At the legs of ``V`` and of its
    partner. First red at cde1fdd7b: a label arm's transpose is lowered at ``V``, so it refuses its own member and admits the alien one."""
    T = _two_formed()
    rng = np.random.default_rng(5)
    for V in (T, d.partner(T)):
        leg = O.RieszLeg(d.at(V))
        if verb == "apply":
            own, alien, call = V, V.dual(), leg.apply
        else:
            own, alien = d.partner(V).dual(), (V.dual() if d is WHOLE else V)
            call = leg.apply_transpose if verb == "apply_transpose" else leg.dual().apply
            assert leg.dual().domain == own and leg.dual().codomain == V.dual(), "the dual's ends"
        values = rng.standard_normal(own.shape)
        got = np.asarray(call(own.member(values)), float)
        want = np.asarray(leg.apply(values), float)
        assert float(np.abs(got - want).max()) <= 64 * EPS * float(np.abs(want).max() + 1.0), f"{verb} at {d!r}"
        with pytest.raises(ValueError):
            call(alien.member(rng.standard_normal(alien.shape)))


@pytest.mark.parametrize("d", _TRANSPOSE_ARMS, ids=["WHOLE", "L{a}", "L{a,b}", "L{}"])
def test_the_pair_of_the_transpose_has_the_ends_of_the_legs_dual(d: Identification) -> None:
    """SQ103.1. :meth:`~orpheus.numerics.identification.RieszPair.transpose` is the pair whose leg is the transpose of the pair's leg: the leg of ``p.transpose()`` has the ends of ``RieszLeg(p).dual()``, at the
    pair of a space and at the pair of its partner. First red at cde1fdd7b: a pair has no ``transpose``."""
    T = _two_formed()
    for V in (T, d.partner(T)):
        leg = O.RieszLeg(d.at(V))
        across = O.RieszLeg(d.at(d.partner(V).dual()))
        assert d.at(V).transpose() == across.riesz_pair, "the pair of the transpose is not the pair at the partner's dual"
        assert (across.domain, across.codomain) == (leg.dual().domain, leg.dual().codomain), "the pair of the transpose does not have the ends of the leg's dual"


@pytest.mark.parametrize("d", _TRANSPOSE_ARMS, ids=["WHOLE", "L{a}", "L{a,b}", "L{}"])
def test_the_dual_of_a_built_adjoint_admits_the_members_of_its_own_domain(d: Identification) -> None:
    """SQ103.1. ``A.adjoint(d).dual()`` of a rectangular ``A : V -> U`` applies to a member of its own domain and refuses a member of the adjoint's codomain. First red at cde1fdd7b: on a
    label arm it refuses its own member (the last leg's transpose is lowered at the wrong space)."""
    V = _two_formed()
    wa, wb = [1.0, 2.0, 5.0], [3.0, 0.5]
    U = TensorSpace.of_axes(Factor(OE._axis("a", wa), OE._DV, OE._subquotient(wa)), Factor(OE._axis("b", wb), OE._DV, OE._subquotient(wb)))
    rng = np.random.default_rng(6)
    M = rng.standard_normal((U.n_coordinates, V.n_coordinates))
    if d.kernel_basis(V).shape[1]:
        with pytest.raises(O.NotDescending):
            OE._DenseOp(M, V, U).adjoint(d)
    A = OE._DenseOp(_descending(M, V, d), V, U)
    h = A.adjoint(d)
    k = h.dual()
    k.apply(k.domain.member(rng.standard_normal(k.domain.shape)))
    assert h.codomain != k.domain
    with pytest.raises(ValueError):
        k.apply(h.codomain.member(rng.standard_normal(h.codomain.shape)))


def test_a_pair_refuses_an_unmet_identification_at_construction_as_its_constructor_does() -> None:
    """SQ103.3. A pair is a met identification: ``RieszPair(V, d)`` refuses a ``d`` that does not meet ``V`` (a label the space does not hold; a formless slot) with the type and the text of
    ``d.at(V)``, and builds the met one as ``d.at(V)`` does, so no leg stands on an unmet pair. First red at cde1fdd7b: the direct construction builds, and the leg on it fails later with a ``KeyError``."""
    V = _two_formed()
    E = TensorSpace.of_axes(hand_energy_factor(2), Factor(OE._axis("b", [2.0, 3.0]), OE._DV, OE._subquotient([2.0, 3.0])))
    for space, d in ((V, LabelIdentification({"zz"})), (E, LabelIdentification(frozenset(E.labels)))):
        refusals = []
        for construct in (lambda: d.at(space), lambda: RieszPair(space, d)):
            with pytest.raises(O.NotIdentifiable) as refused:
                construct()
            refusals.append((type(refused.value), str(refused.value)))
        assert refusals[0] == refusals[1] and refusals[0][0] is O.NotIdentifiable, refusals
    assert RieszPair(V, LabelIdentification({"a"})) == LabelIdentification({"a"}).at(V)


def test_the_raising_legs_codomain_is_the_partner_of_the_partner() -> None:
    """The carrier. On a label arm the codomain of the raising leg at ``V`` equals ``V`` and is not the object ``V``; on the whole identification it is the object ``V``. First red at 8f37b4bcf:
    ``RieszLeg`` is abstract (``TypeError``)."""
    V = _two_formed()
    for d in (LabelIdentification({"a"}), LabelIdentification({"a", "b"})):
        leg = O.RieszLeg(d.at(d.partner(V)))
        assert leg.codomain == V and leg.codomain is not V, d
    assert O.RieszLeg(WHOLE.at(WHOLE.partner(V))).codomain is V


def test_the_battery_reads_its_legs_by_position_because_the_two_are_one_leg_across(monkeypatch: pytest.MonkeyPatch) -> None:
    """Why the SN per-leg battery selects ``_domain_leg`` or ``_codomain_leg`` by position: for an across operator the two legs are equal, so a selection by pair takes both and a selection by position
    takes one. The battery's table names the two positions, and its own mutation, applied here to an across operator, replaces one leg and keeps the other (a selection by pair would replace both; the SN
    leaves of the battery are endomorphisms, whose legs differ, so only an across operator can tell). First red at 8f37b4bcf: the legs have different classes."""
    V = nm3_space()
    h = _CrossSide(V).H
    positions = ("_domain_leg", "_codomain_leg")
    assert [n for n in positions if getattr(h, n) == h._domain_leg] == list(positions), "a selection by pair moves one leg only: the legs differ"
    assert sorted(RIESZ_LEGS.values()) == sorted(positions), "the battery does not select its legs by position"
    battery = ast.parse((ROOT / "tests/gates/sn/architecture/test_monomorphic_leaves.py").read_text())
    imported = {a.name for node in battery.body if isinstance(node, ast.ImportFrom) and node.module == "tests._harness.one_leg" for a in node.names}
    assert imported == {"RIESZ_LEGS", "with_one_leg_dropped"}, "the battery does not take its mutation from the shared helper"
    assert not {node.name for node in ast.walk(battery) if isinstance(node, ast.FunctionDef)} & {"with_one_leg_dropped", "_with_one_leg_dropped"}, "the battery defines its own mutation"
    for position, other in (positions, positions[::-1]):
        with monkeypatch.context() as patched:
            patched.setattr(O.AdjointOperator, "__init__", with_one_leg_dropped(position))
            mutated = _CrossSide(V).H
        assert isinstance(getattr(mutated, position), O.IdentityOperator) and isinstance(getattr(mutated, other), O.RieszLeg), f"dropping {position} did not leave {other}"


# ── G3m: the two arms ───────────────────────────────────────────────────────────────────────────────────────────────────


def test_g3m_the_label_arm_on_all_labels_has_the_whole_arms_legs_and_a_different_partner() -> None:
    """G3m. On an all-formed space and on the formless-slot space the ``lower`` actions of ``WHOLE`` and of ``LabelIdentification(formed labels)``, at the space and at each arm's partner of it, are
    bitwise equal; the partners differ (``V.riesz() != V.dual()``), so ``ALL != WHOLE``. The formless-slot refusal is ``FunctionSpace.riesz``'s policy (W3) and is not pinned.
    A collapse of the two arms is a decision: teeth M3-8."""
    V = _two_formed()
    ALL = LabelIdentification(frozenset(V.labels))
    assert ALL.partner(V) == V.riesz() and ALL.partner(V) != WHOLE.partner(V) and ALL != WHOLE and isinstance(WHOLE, WholeIdentification)
    rng = np.random.default_rng(1)
    x, y = rng.standard_normal(V.shape), rng.standard_normal(V.shape)
    assert np.array_equal(np.asarray(ALL.lower(V, x)).ravel(), np.asarray(WHOLE.lower(V, x)).ravel())
    assert np.array_equal(np.asarray(ALL.lower(ALL.partner(V), y)).ravel(), np.asarray(WHOLE.lower(WHOLE.partner(V), y)).ravel())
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
    """G3o. ``A.adjoint(L) != A.H`` with different ends and the same value on the formed slots; ``f.adjoint(L).H`` builds (SQ67.1); ``S.H.H is S``.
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
    _assert_adjoint_is_the_hand_formula(f.adjoint(LabelIdentification(frozenset({"a"}))), "f.adjoint(L{a})")
    assert hW.adjoint(WHOLE) is A and hW.adjoint(L) is not A


# ── G3p: where the legs are built ───────────────────────────────────────────────────────────────────────────────────────


RATCHET = 48  # space-form leg constructions in tests/ and tools/ (SQ24's debt); retires in W2b at 0. 47 -> 48 once: the one reader (``tests/_harness/one_leg.py``) resolves a name assigned from
# RieszLeg, so it also counts ``space_route(V)`` of G3f; a correction of the reader and not a new construction.


def test_g3p_legs_are_built_only_inside_the_adjoint_and_from_a_pair() -> None:
    """G3p, the ``orpheus/`` row. ``RieszLeg(`` is constructed only inside ``AdjointOperator`` (two sites, each from an ``.at(...)`` pair) and inside ``RieszLeg._adjoint`` (one site, from the dual
    of its own pair, SQ89), and 0 constructions in ``orpheus/`` pass a space. Control: a call planted in another class counts +1. Teeth: M3-11 (a leg built in ``pairing.py``)."""
    rows = []
    for p in sorted((ROOT / "orpheus").rglob("*.py")):
        rows += [(str(p.relative_to(ROOT)), *r) for r in leg_constructions(p.read_text())]
    leg = "RieszLeg"
    assert sorted((r[1], r[2]) for r in rows) == sorted([(leg, "AdjointOperator"), (leg, "AdjointOperator"), (leg, "RieszLeg")]), rows
    assert all(r[0] == "orpheus/numerics/operator.py" for r in rows), rows
    assert all(r[4] if r[2] == "AdjointOperator" else r[3] == "self.riesz_pair.dual()" for r in rows), f"a leg in orpheus/ is built from a space: {rows}"
    planted = leg_constructions("class Q:\n    def f(self, v):\n        return RieszLeg(v)\n")
    assert len(planted) == 1 and not planted[0][3], "control: the planted space-form call is not counted"
    aliased = leg_constructions("from orpheus.numerics.operator import RieszLeg as L\nroute = O.RieszLeg\nL(v)\nroute(w)\nroute(WHOLE.at(v))\n")
    assert [r[3] for r in aliased] == [False, False, True], f"control: the planted aliases are not counted: {aliased}"


def test_g3p_the_space_form_constructions_of_tests_and_tools_only_fall() -> None:
    """G3p, the ratchet over ``tests/`` and ``tools/``: the count of space-form leg constructions may only fall; it is 48 today (SQ24's blocker population). New code writes
    the stamp form (``RieszLeg(WHOLE.at(V))``). The pinned literal retires in W2b at 0."""
    count = 0
    for top in ("tests", "tools"):
        for p in sorted((ROOT / top).rglob("*.py")):
            try:
                rows = leg_constructions(p.read_text())
            except SyntaxError:
                continue
            count += sum(not r[3] for r in rows)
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
    adjoint of a zero is the zero) are posed under both arms, and so is the zero across the label arm, and so are the across ``X`` and its label twin, a dense map into the label arm's
    partner (SQ67.1). The planted positives, which every door must refuse: a non-adjointable stub with ``MissingAdjoint``. First red: the stub reads posed and builds at the constructor;
    at 2db5cea33 the two across rows are refused ``AcrossPairing``. Teeth: the amend battery (``adjointable`` outside the fold; ``ZeroMorphism`` overriding the door; the across arm restored)."""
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
        "dense T -> T / label arm": (OE._DenseOp(_descending(rng.standard_normal((6, 6)), T, L), T, T), L, "built"),
        "leaking T -> T / label arm": (OE._DenseOp(np.ones((6, 6)), T, T), L, "NotDescending"),
        "X across / WHOLE": (X, WHOLE, "built"),
        "dense T -> partner / label arm": (OE._DenseOp(_descending(rng.standard_normal((6, 6)), T, L), T, L.partner(T)), L, "built"),
        "leaking T -> partner / label arm": (OE._DenseOp(np.ones((6, 6)), T, L.partner(T)), L, "NotDescending"),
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
    """The message ``op.adjoint(d)`` and ``AdjointOperator(op, d)`` raise is the fold's own, on the kinds of refusal (unmet identification, not adjointable)."""
    V, _, _ = _leg_space()
    for op, d in ((_NotAdjointable(V), WHOLE), (_CrossSide(V), LabelIdentification(frozenset({"zz"})))):
        fold = O.adjoint_refusal(op, d)
        assert fold is not None
        for thunk in (lambda op=op, d=d: op.adjoint(d), lambda op=op, d=d: O.AdjointOperator(op, d)):
            with pytest.raises(O.MissingAdjoint) as caught:
                thunk()
            assert type(caught.value) is type(fold) and str(caught.value) == str(fold)


# ── G3s: an across part at any position ──────────────────────────────────────────────────────────────────────────────────


def test_g3s_an_across_part_first_middle_or_last_builds_with_the_hand_value() -> None:
    """G3s (SQ67.1). The across ``X`` builds wherever it stands in a word or a sum: first (``(X @ I).H``, ``(2X + f).H``), middle (``(f.H @ X @ I).H``) and last (``((2f).H @ X).H``,
    ``(f + 2X).H``), each with the hand value ``G_V^+ M^T G_W`` of the word's own ends. First red at 2db5cea33: all six refused ``AcrossPairing``; teeth: the across arm restored."""
    V, f, _ = _leg_space()
    X, I = _CrossSide(V), O.IdentityOperator()
    words = {
        "X @ I": X @ I,
        "f.H @ X @ I": f.H @ X @ I,
        "(2f).H @ X": (2.0 * f).H @ X,
        "2X + f": 2.0 * X + f,
        "f + 2X": f + 2.0 * X,
        "f.H @ (2X + f)": f.H @ (2.0 * X + f),
        # the same words with the leg ``f`` in place of ``X``: the control that the hand formula is read on a leg word too
        "f @ I": f @ I,
        "f.H @ f @ I": f.H @ f @ I,
        "(2f).H @ f": (2.0 * f).H @ f,
        "2f + f": 2.0 * f + f,
        "f.H @ (2f + f)": f.H @ (2.0 * f + f),
    }
    for name, op in words.items():
        _assert_adjoint_is_the_hand_formula(op, name)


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
    raw = np.random.default_rng(3).standard_normal((6, 6)) + 4.0 * np.eye(6)
    with pytest.raises(O.NotDescending):
        OE._DenseOp(raw, V, V).adjoint(L)
    K = L.kernel_basis(V)
    Q = np.eye(6) - K @ K.T
    M = Q @ raw @ Q + K @ K.T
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
    raw = rng.standard_normal((6, 6))
    with pytest.raises(O.NotDescending):
        OE._DenseOp(raw, T, T).adjoint(L)
    MT = _descending(raw, T)
    A = OE._DenseOp(MT, T, T)
    D = _form_diag(_WEIGHTS, on, [["a", "b"]])
    assert _dense_adjoint_value(A, MT, D, D, L) <= 64 * EPS * 6
    Dw = _form_diag(_WEIGHTS, frozenset({"a", "b"}), [["a", "b"]])
    whole = np.abs(_matrix(A.H) - _matrix(A.adjoint(L))).max()
    assert whole > 0.1, "the fixture does not separate the label arm from the whole arm"
    S = _sum_space()
    raw = rng.standard_normal((8, 8))
    with pytest.raises(O.NotDescending):
        OE._DenseOp(raw, S, S).adjoint(L)
    MS = _descending(raw, S)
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
    raw = np.random.default_rng(6).standard_normal((6, 6))
    with pytest.raises(O.NotDescending):
        OE._DenseOp(raw, T, T).adjoint(L)
    A = OE._DenseOp(_descending(raw, T, L), T, T)
    h = A.adjoint(L)
    U = O.AdjointOperator(2.0 * O.IdentityOperator() + 3.0 * O.IdentityOperator(), L)
    word = h @ U
    x = np.random.default_rng(8).standard_normal(6).reshape(h.domain.shape)
    got, want = np.asarray(word.apply(x)).ravel(), 5.0 * np.asarray(h.apply(x)).ravel()
    assert float(np.abs(got - want).max()) <= 64 * EPS * float(np.abs(want).max())


# ── G3u: typed refusals and the parse of an identification ─────────────────────────────────────────────────────────────


def test_g3u_a_label_identification_parses_its_labels() -> None:
    """G3u (SQ60.6 as overturned by SQ69.4, SQ65). Any iterable of labels is frozen to a ``frozenset`` (a set, a list, a tuple and a generator equal the frozenset form and hash alike), the empty
    set included (the neutral identification), and a bare string is ONE label and not its characters, in both interpreters."""
    ref = LabelIdentification(frozenset({"a", "b"}))
    for spelled in ({"a", "b"}, ["a", "b"], ("b", "a"), (l for l in "ab"), frozenset({"a", "b"})):
        made = LabelIdentification(spelled)
        assert made == ref and hash(made) == hash(ref) and isinstance(made.on, frozenset)
    assert LabelIdentification("ab") == LabelIdentification(frozenset({"ab"})) and LabelIdentification("ab").on == frozenset({"ab"})
    assert LabelIdentification(()) == LabelIdentification([]) and LabelIdentification(()).on == frozenset()


def test_g3u_a_refusal_is_typed_where_an_identification_does_not_meet_a_space() -> None:
    """G3u (SQ60.6, SQ60.8, SQ62.5). A label the space does not hold, and a label whose slot is formless, are refused ``UnmetIdentification`` (a ``MissingAdjoint``) by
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
        O.RieszLeg(Lzz.at(T))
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
    B, C = OE._DenseOp(_descending(rng.standard_normal((2, 6)), T), T, U), OE._DenseOp(rng.standard_normal((6, 2)), U, T)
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
    with pytest.raises(O.NotDescending):
        (C @ OE._DenseOp(np.ones((2, 6)), T, B.codomain)).adjoint(L)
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
    across = OE._DenseOp(np.eye(6), T, L.partner(T))  # an across operator whose ends carry the label builds (SQ67.1)
    assert _doors(across, L)[:3] == (True, "built", "built")


def test_g3m_the_label_arm_on_all_labels_has_the_whole_arms_actions_on_a_direct_sum_too() -> None:
    """G3m (SQ63.5), the direct sum. On ``_sum_space()`` (a tensor summand ``a (x) b`` and a summand ``c`` that holds no label of the first) the ``lower`` of
    ``LabelIdentification(all factor labels)``, at the space and at its partner, equals that of ``WHOLE`` bitwise on coordinates, and the partners differ."""
    V = _sum_space()
    ALL = LabelIdentification(V.factor_labels())
    rng = np.random.default_rng(11)
    x, y = rng.standard_normal(V.n_coordinates), rng.standard_normal(V.n_coordinates)
    assert np.array_equal(np.asarray(ALL.lower(V, x)).ravel(), np.asarray(WHOLE.lower(V, x)).ravel())
    assert np.array_equal(np.asarray(ALL.lower(ALL.partner(V), y)).ravel(), np.asarray(WHOLE.lower(WHOLE.partner(V), y)).ravel())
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


def test_g3v_a_riesz_pair_names_its_action() -> None:
    """G3v (SQ60.4). ``RieszPair.lower(x)`` equals the identification's action at the pair's space, bitwise, on both arms, and ``RieszLeg`` applies it
    (a leg's action reads no ``riesz_pair.identification``, which ``test_g3e_the_door_is_one_predicate_read_by_exactly_three_functions`` counts)."""
    T = _two_formed()
    x = np.random.default_rng(9).standard_normal(T.shape)
    for d in (WHOLE, LabelIdentification(frozenset({"a"}))):
        pair = d.at(T)
        assert np.array_equal(np.asarray(pair.lower(x)), np.asarray(d.lower(T, x)))
        assert np.array_equal(np.asarray(O.RieszLeg(d.at(T)).apply(x)), np.asarray(pair.lower(x)))


def test_g3v_the_two_metric_verbs_of_a_tensor_space_are_the_form_verbs_on_the_formed_slots() -> None:
    """G3v (SQ60.11, the tensor twin; SQ71 V3). ``TensorSpace.apply_metric`` is ``apply_form_on`` and ``apply_inverse_metric`` is ``sharp_on``, each on ``formed_labels``. The raising leg is the
    lowering action of the partner (SQ69.1), so no space carries an inverse form action of an identification."""
    fns = dict(_functions(ast.parse(sp.read("numerics/space.py"))))
    for verb, form, other in (("apply_metric", "apply_form_on", "sharp_on"), ("apply_inverse_metric", "sharp_on", "flat_on")):
        body = ast.unparse(fns[f"TensorSpace.{verb}"])
        assert f"self.{form}(" in body and "formed_labels" in body and other not in body, (verb, body)
    for space_class in (FunctionSpace, TensorSpace, DirectSumSpace):
        assert not hasattr(space_class, "apply_inverse_form_on"), f"{space_class.__name__} carries a retired verb"
    assert hasattr(FunctionSpace, "apply_form_on"), "control: the lowering action is found by the same probe"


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


# ── G3w: no refusal across the pairing (SQ67) ───────────────────────────────────────────────────────────────────────────

_REGULAR, _SINGULAR = [1.0, 2.0, 3.0], [1.0, 2.0, 0.0]
_ARMS = {"WHOLE": WHOLE, "L{a}": LabelIdentification(frozenset({"a"}))}
_PRODUCT_TOL = 1e-12


def _rel(x: np.ndarray, y: np.ndarray) -> float:
    return float(np.abs(x - y).max() / max(float(np.abs(x).max()), float(np.abs(y).max()), 1e-300))


class _Family:
    """Operators on the sides ``T = a (x) b`` (weights ``wa``, ``_WB``), its partner ``P = d.partner(T)`` and ``U`` (``b`` alone), with the hand matrices and the hand forms of each end.

    The forms are built from the fixture weights and not read from the space: ``g_T`` is ``kron(wa, wb)`` on the whole arm and ``kron(wa, 1)`` under ``L = {a}``; ``g_P`` its pseudo-inverse;
    ``g_U = wb`` (``U`` holds no slot ``a``). The across members of the family: ``X``, ``lower``, ``raise``, ``Cp @ B`` (through ``U``), ``Y @ E @ X``, sums with an across summand."""

    def __init__(self, arm: str, wa: list[float]) -> None:
        d = self.d = _ARMS[arm]
        T = self.T = TensorSpace.of_axes(Factor(OE._axis("a", wa), OE._DV, OE._subquotient(wa)), Factor(OE._axis("b", _WB), OE._DV, OE._subquotient(_WB)))
        U = _u_space()
        P = self.P = d.partner(T)
        gt = np.kron(wa, _WB) if d is WHOLE else np.kron(wa, np.ones(len(_WB)))
        self.g = {T: gt, P: _pinv_vec(gt), U: np.asarray(_WB, float)}
        rng = np.random.default_rng(7)

        def dense(cod, dom):
            m = rng.standard_normal((cod.n_coordinates, dom.n_coordinates))
            return OE._DenseOp(m, dom, cod), m

        lo, hi = O.RieszLeg(d.at(T)), O.RieszLeg(d.at(d.partner(T)))
        Mlo, Mhi = np.diag(gt), np.diag(_pinv_vec(gt))
        (B, mB), (Cp, mCp) = dense(U, T), dense(P, U)
        (X, mX), (X2, mX2) = dense(P, T), dense(P, T)
        (Y, mY), (E, mE), (Z, mZ) = dense(T, P), dense(P, P), dense(T, T)
        self.lo, self.hi, self.Mlo, self.Mhi = lo, hi, Mlo, Mhi
        #: name -> (operator, its hand matrix, domain, codomain)
        self.ops = {
            "X": (X, mX, T, P), "Z": (Z, mZ, T, T), "lower": (lo, Mlo, T, P), "raise": (hi, Mhi, P, T), "Y": (Y, mY, P, T),
            "Cp@B": (Cp @ B, mCp @ mB, T, P), "Y@X": (Y @ X, mY @ mX, T, T), "Y@E@X": (Y @ E @ X, mY @ mE @ mX, T, T), "raise@lower": (hi @ lo, Mhi @ Mlo, T, T),
            "lower@Z": (lo @ Z, Mlo @ mZ, T, P), "X+Cp@B": (X + Cp @ B, mX + mCp @ mB, T, P), "lower+X": (lo + X, Mlo + mX, T, P), "Z+Y@X": (Z + Y @ X, mZ + mY @ mX, T, T),
            "X-X2+Cp@B": (X - X2 + Cp @ B, mX - mX2 + mCp @ mB, T, P), "2*lower": (2.0 * lo, 2.0 * Mlo, T, P), "lower+lower": (lo + lo, 2.0 * Mlo, T, P), "X2": (X2, mX2, T, P),
        }
        #: the members the door refuses: those of the singular metric that do not descend
        self.leaking: "dict[str, tuple]" = {}
        if 0.0 in wa:
            descending = ("lower", "raise", "raise@lower", "2*lower", "lower+lower")
            self.leaking = {name: member for name, member in self.ops.items() if name not in descending}
            self.ops = {name: self.ops[name] for name in descending}
            for name in ("X", "Z", "Y", "X2"):
                _, m, v, w = self.leaking[name]
                zeroed = _descending(m, v, d)
                self.ops[f"{name}0"] = (OE._DenseOp(zeroed, v, w), zeroed, v, w)
        self.across = [n for n, (_, _, v, w) in self.ops.items() if (v, w) in ((T, P), (P, T))]

    def hand_adjoint(self, name: str) -> np.ndarray:
        _, m, v, w = self.ops[name]
        return np.diag(_pinv_vec(self.g[v])) @ m.T @ np.diag(self.g[w])

    def inner(self, space, x, y) -> float:
        """The end's own pairing verb, independent of the adjoint's formula: ``inner_product`` on the whole arm, ``DualPairing(end, on)`` on a label arm."""
        x, y = x.reshape(space.shape), y.reshape(space.shape)
        return space.inner_product(x, y) if self.d is WHOLE else DualPairing(space, self.d.on)(x, y)


_FAMILIES = [(arm, name) for arm in _ARMS for name in ("regular", "singular")]
#: (members, across members, sums, across sums) of the family on each metric
_SUMS = {"regular": (17, 12, 129, 104), "singular": (9, 7, 33, 29)}


def _family(arm: str, metric: str) -> _Family:
    return _Family(arm, _REGULAR if metric == "regular" else _SINGULAR)


@pytest.mark.parametrize(("arm", "metric"), _FAMILIES)
def test_g3w_a_word_and_one_operator_across_the_pairing_have_one_verdict_and_one_value(arm: str, metric: str) -> None:
    """G3w (SQ67.1). Each member of the family, a word, a sum, a leg or one operator, is posed, builds at all three doors, ends at the adjoint ends of its own ends, and equals the hand
    formula ``g_V^+ M^T g_W`` and the adjoint of the SAME matrix written as one operator. The population holds across members (ends ``V`` and its partner). First red at 2db5cea33:
    the across members are refused ``AcrossPairing``."""
    F = _family(arm, metric)
    assert len(F.across) == (12 if metric == "regular" else 7)
    assert len(F.leaking) == (0 if metric == "regular" else 12)
    for name, (op, M, V, W) in F.leaking.items():
        assert _doors(op, F.d)[:3] == (False, "NotDescending", "NotDescending"), (name, _doors(op, F.d))
        assert np.abs(M @ F.d.kernel_basis(V)).max() > 0.0, name
    for name, (op, M, V, W) in F.ops.items():
        assert _doors(op, F.d)[:3] == (True, "built", "built"), (name, _doors(op, F.d))
        h = op.adjoint(F.d)
        assert h.domain == F.d.adjoint_end(W) and h.codomain == F.d.adjoint_end(V), name
        want = F.hand_adjoint(name)
        assert _rel(_matrix(h), want) <= 64 * EPS, (name, _rel(_matrix(h), want))
        one = OE._DenseOp(M, V, W)
        assert _doors(one, F.d)[:3] == (True, "built", "built") and _rel(_matrix(one.adjoint(F.d)), want) <= 64 * EPS, name


@pytest.mark.parametrize(("arm", "metric"), _FAMILIES)
def test_g3w_the_scalar_sum_and_product_laws_hold_across_the_pairing(arm: str, metric: str) -> None:
    """``(cA)^d = c A^d``, ``(A+B)^d = A^d + B^d`` and, on the regular metric, ``(AB)^d = B^d A^d``, as values, with across summands and factors. On the singular metric the product law
    needs ``A`` to descend through the middle kernel, a separate question (A5), so it is read on the regular metric only. First red at 2db5cea33: the across terms are refused."""
    F = _family(arm, metric)
    sums = products = across_sums = across_products = 0
    for name, (op, M, V, W) in F.ops.items():
        assert _rel(_matrix((-2.5 * op).adjoint(F.d)), -2.5 * _matrix(op.adjoint(F.d))) <= 64 * EPS, name
    for n1, (o1, M1, V1, W1) in F.ops.items():
        for n2, (o2, M2, V2, W2) in F.ops.items():
            crosses = n1 in F.across or n2 in F.across
            if V1 == V2 and W1 == W2 and np.abs(M1 + M2).max() > 0:
                sums += 1
                across_sums += crosses
                assert _rel(_matrix((o1 + o2).adjoint(F.d)), _matrix(o1.adjoint(F.d)) + _matrix(o2.adjoint(F.d))) <= 64 * EPS, (n1, n2)
            if metric == "regular" and V1 == W2:
                products += 1
                across_products += crosses
                got = _matrix((o1 @ o2).adjoint(F.d))
                assert _rel(got, _matrix(o2.adjoint(F.d)) @ _matrix(o1.adjoint(F.d))) <= _PRODUCT_TOL, (n1, n2)
    assert (len(F.ops), len(F.across), sums, across_sums) == _SUMS[metric]
    if metric == "regular":
        assert (products, across_products) == (125, 100)


@pytest.mark.parametrize(("arm", "metric"), _FAMILIES)
def test_g3w_a_legs_adjoint_is_the_other_legs_value_and_the_involution_holds(arm: str, metric: str) -> None:
    """``lower^d`` is the raising leg at ``d.adjoint_end(T)`` and ``raise^d`` the lowering one, with the value of the other leg of ``T`` (SQ69.3), on both arms and with no test on the ends.
    Both are the leg at the dual pair (SQ89). Every member of the family has ``A^d.adjoint(d) == A``. First red at 5fdf7397a: under a label arm a leg's adjoint is the formal ``AdjointOperator``."""
    F = _family(arm, metric)
    E = F.d.adjoint_end(F.T)
    for leg, other, Mother in ((F.lo, O.RieszLeg(F.d.at(F.d.partner(E))), F.Mhi), (F.hi, O.RieszLeg(F.d.at(E)), F.Mlo)):
        h = leg.adjoint(F.d)
        assert _rel(_matrix(h), Mother) <= 64 * EPS, leg.riesz_pair
        assert h == other and h.riesz_pair == leg.riesz_pair.dual(), type(h).__name__
        assert h.domain == F.d.adjoint_end(leg.codomain) and h.codomain == F.d.adjoint_end(leg.domain)
    for name, (op, _, _, _) in F.ops.items():
        assert op.adjoint(F.d).adjoint(F.d) == op, name


@pytest.mark.parametrize(("arm", "metric"), _FAMILIES)
def test_g3w_the_defining_identity_holds_with_each_ends_own_pairing(arm: str, metric: str) -> None:
    """``<A psi, phi>_W = <psi, A^d phi>_V`` for random ``psi``, ``phi``, each side paired by its end's own verb (not by the adjoint's formula), across members included; on the singular
    metric ``psi`` is taken in the range of the form of ``V`` (the law is modulo the kernel, SQ50). First red at 2db5cea33: the across members are refused."""
    F = _family(arm, metric)
    rng = np.random.default_rng(11)
    for name, (op, _, V, W) in F.ops.items():
        h = op.adjoint(F.d)
        live = (F.g[V] != 0).astype(float)
        for _ in range(3):
            psi = rng.standard_normal(V.n_coordinates) * live
            phi = rng.standard_normal(W.n_coordinates)
            Apsi = np.asarray(_matrix(op) @ psi)
            Ahphi = _matrix(h) @ phi
            lhs, rhs = F.inner(W, Apsi, phi), F.inner(V, psi, Ahphi)
            scale = float(np.abs(Apsi) @ (F.g[W] * np.abs(phi)) + np.abs(psi) @ (F.g[V] * np.abs(Ahphi))) + 1e-300
            assert abs(lhs - rhs) <= 1e-13 * scale, (name, lhs, rhs)


@pytest.mark.parametrize(("arm", "metric"), _FAMILIES)
def test_g3w_composition_and_sum_refuse_the_wrong_one_of_the_adjoint_and_the_dual_by_its_ends(arm: str, metric: str) -> None:
    """The two adjoints of an across operator differ by their ends: ``A^d : partner(W) -> partner(V)`` against ``A.dual() : W* -> V*``. An endomorphism of the adjoint's domain composes
    with ``A^d`` and refuses ``A.dual()`` on the right, an endomorphism of its codomain on the left, and ``A^d + A.dual()`` is refused. On both arms ``A^d`` takes a typed member of its own
    domain and refuses one of ``A.dual()``'s (SQ69.1), on all 12 across members of each metric. A bare array does not tell them apart (the gap is tagged at the outcome's state-on-domain
    law). First red at 5fdf7397a under the label arm, 24 of 24 each way: the raising leg asked the space and not the partner."""
    F = _family(arm, metric)
    assert len(F.across) == (12 if metric == "regular" else 7)
    for name in F.across:
        op = F.ops[name][0]
        h, du = op.adjoint(F.d), op.dual()
        assert h.domain != du.domain and h.codomain != du.codomain, name
        right, left = OE._DenseOp(np.eye(h.domain.n_coordinates), h.domain, h.domain), OE._DenseOp(np.eye(h.codomain.n_coordinates), h.codomain, h.codomain)
        h @ right, left @ h, h + h
        for wrong in (lambda: du @ right, lambda: left @ du, lambda: h + du):
            with pytest.raises(O.IncompatibleOperatorComposition):
                wrong()
        own, foreign, bare = h.domain.member(np.ones(h.domain.shape)), du.domain.member(np.ones(du.domain.shape)), np.ones(h.domain.shape)
        h.apply(bare), du.apply(bare)  # record: a bare array tells neither apart
        h.apply(own)
        with pytest.raises(ValueError, match="is not a member of"):
            h.apply(foreign)


# ── amend 4 (SQ69, SQ70): the one raising body, the neutral identification, one parse of a label set, the condition of the leg law ──


def test_g3u_the_raising_action_is_the_lowering_action_of_the_partner() -> None:
    """SQ69.1, SQ89. No identification and no pair defines a second action: the raising leg at ``V`` is the leg of the pair at the partner, whose ``lower`` takes a member of the partner and refuses one
    of the space, on a space whose label arm moves its dual. First red at 5fdf7397a: the raising action asked the space."""
    for owner in (Identification, WholeIdentification, LabelIdentification, RieszPair):
        assert not hasattr(owner, "raise_"), f"{owner.__name__} carries a raising action"
    V = _two_formed()
    for d in (WHOLE, LabelIdentification({"a"})):
        pair = d.at(d.partner(V))
        pair.lower(pair.space.member(np.ones(pair.space.shape)))
        with pytest.raises(ValueError):
            pair.lower(V.member(np.ones(V.shape)))


@pytest.mark.parametrize("metric", ["regular", "singular"])
def test_g3u_the_adjoint_relative_to_the_empty_label_set_is_the_dual(metric: str) -> None:
    """SQ69.4 (SQ60.6 overturned). Relative to no identification the adjoint IS the dual, as a value of the one law, in both interpreters: ``A.adjoint(LabelIdentification(()))`` has the ends and
    the bits of ``A.dual()`` on every member of the family, and the pairing with no labels reads that identification. First red at 5fdf7397a: the parse refuses the empty set and
    ``DualPairing(V, ()).identification`` raises."""
    F = _family("WHOLE", metric)
    none = DualPairing(F.T, ()).identification
    assert none == LabelIdentification(()) and none.on == frozenset()
    rng = np.random.default_rng(3)
    for name, (op, _, V, W) in F.ops.items():
        h, du = op.adjoint(none), op.dual()
        assert h.domain == du.domain and h.codomain == du.codomain, name
        y = rng.standard_normal(W.n_coordinates).reshape(h.domain.shape)
        np.testing.assert_array_equal(np.asarray(h.apply(y)), np.asarray(du.apply(y)), err_msg=name)
    A = OE._DenseOp(rng.standard_normal((6, 6)), _two_formed(), _two_formed())
    y = rng.standard_normal(6).reshape(A.domain.shape)
    h = DualPairing(A.domain, ()).adjoint(A)
    assert h.domain == A.dual().domain and h.codomain == A.dual().codomain
    np.testing.assert_array_equal(np.asarray(h.apply(y)), np.asarray(A.dual().apply(y)))


def test_g3u_an_operator_with_an_undeclared_end_is_refused_unbound_and_its_dual_builds() -> None:
    """SQ71.1. The identification is read AT the ends, so SQ69.4 is a statement about an operator with both ends declared: with an undeclared end the adjoint is refused ``Unbound`` relative to every
    identification, the empty one included (the pairing with no labels reads it), the refusal names ``.dual()``, and the dual arrow builds. First red at e7102ce34: the message does not name ``.dual()``."""
    d = np.array([2.0, -0.5, 4.0])
    A = DiagonalOperator(d, shape=(3,), spans=(0,))
    assert A.domain is None and A.codomain is None and A.is_adjointable is True
    V = _named_space()
    for adjoint in (lambda: A.adjoint(LabelIdentification(())), lambda: A.adjoint(WHOLE), lambda: DualPairing(V, ()).adjoint(A)):
        with pytest.raises(O.Unbound, match=r"\.dual\(\)"):
            adjoint()
    y = np.array([1.0, -2.0, 0.5])
    du = A.dual()
    assert du.domain is None and du.codomain is None
    np.testing.assert_array_equal(np.asarray(du.apply(y)), d * y)


def _named_space():
    """A tensor space with one factor labelled ``"ab"``: a bare string read as its characters names no factor of it."""
    return TensorSpace.of_axes(Factor(OE._axis("ab", [1.0, 2.0]), OE._DV, OE._subquotient([1.0, 2.0])))


def test_g3u_a_bare_string_is_one_label_at_every_entry() -> None:
    """SQ69.5. One parse of a label set: ``LabelIdentification``, ``factor_labels_in``, ``riesz(on=)`` and ``DualPairing`` read a bare string as ONE label, in both interpreters, on a tensor space
    and on a direct sum. First red at 5fdf7397a: ``factor_labels_in`` raises ``TypeError``."""
    for V in (_named_space(), DirectSumSpace.of_pairs((("bulk", _named_space()),))):
        assert LabelIdentification("ab").on == frozenset({"ab"})
        assert V.factor_labels_in("ab") == frozenset({"ab"})
        assert V.riesz(on="ab") == V.riesz(on={"ab"})
        assert DualPairing(V, "ab").on == frozenset({"ab"}) and DualPairing(V, "ab") == DualPairing(V, {"ab"})
        with pytest.raises(KeyError):
            V.factor_labels_in("a")


def test_g3u_the_four_entries_read_the_one_parse(monkeypatch: pytest.MonkeyPatch) -> None:
    """SQ69.5, the single source: each entry calls ``label_set``. First red at 5fdf7397a: ``label_set`` does not exist; teeth: a second parse in either module."""
    from orpheus.numerics import identification as identification_module
    from orpheus.numerics import space as space_module

    seen: list[str] = []
    real = space_module.label_set
    for module, tag in ((space_module, "space"), (identification_module, "identification")):
        monkeypatch.setattr(module, "label_set", lambda on, tag=tag: (seen.append(tag), real(on))[1])
    V = _named_space()
    for entry, want in ((lambda: LabelIdentification("ab"), "identification"), (lambda: V.factor_labels_in("ab"), "space"), (lambda: V.riesz(on="ab"), "space"), (lambda: DualPairing(V, "ab"), "space")):
        seen.clear()
        entry()
        assert want in seen, want


def test_g3w_a_label_leg_relative_to_the_whole_identification_is_the_generic_value() -> None:
    """SQ70 S2 (mutant R1, the identification condition of the leg law dropped). The lowering leg of the label arm ``{b}`` is a leg of THAT identification only: relative to ``WHOLE`` its adjoint is
    ``G_V^+ M^T G_P`` with ``M = G_b`` on ``T = a (x) b``, slot ``a`` singular, and not the opposite leg. Hand forms from the fixture weights."""
    T = TensorSpace.of_axes(Factor(OE._axis("a", _SINGULAR), OE._DV, OE._subquotient(_SINGULAR)), Factor(OE._axis("b", _WB), OE._DV, OE._subquotient(_WB)))
    leg = O.RieszLeg(LabelIdentification({"b"}).at(T))
    h = leg.adjoint(WHOLE)
    M = np.diag(np.kron(np.ones(len(_SINGULAR)), _WB))
    gV, gP = np.kron(_SINGULAR, _WB), np.kron(_SINGULAR, _pinv_vec(np.asarray(_WB, float)))
    assert isinstance(h, O.AdjointOperator) and h.domain == leg.codomain.dual().dual() and h.codomain == T
    np.testing.assert_allclose(_matrix(h), np.diag(_pinv_vec(gV)) @ M.T @ np.diag(gP), rtol=0.0, atol=64 * EPS)


# ── W2a A5b stage 1: the facts the descent verdict is read from ────────


def _descent_space(wa: list[float], wb: list[float]) -> TensorSpace:
    return TensorSpace.of_axes(*(Factor(OE._axis(label, w), OE._DV, OE._subquotient(w)) for label, w in (("a", wa), ("b", wb))))


def _form_on_matrix(V: FunctionSpace, on: frozenset[str]) -> np.ndarray:
    n = V.n_coordinates
    return np.stack([np.asarray(V.apply_form_on(np.eye(n)[i].reshape(V.shape), on), float).ravel() for i in range(n)], 1)


def test_g4n_the_kernel_of_the_named_slots_is_the_kernel_of_the_form_applied_on_them() -> None:
    """``V.kernel_basis_on(on)`` on both arms: orthonormal columns, as many as ``n - rank`` of the matrix of ``apply_form_on(., on)``, each annihilated by it; ``kernel_basis()`` equals it on every label.
    Positive: a singular slot has columns; negative: a definite slot has none. Red: the member absent."""
    T = _descent_space([1.0, 1.0, 0.0], [1.0, 2.0])
    E = _descent_space([1.0, 1.0], [0.0, 3.0])
    S = DirectSumSpace.of_pairs((("x", T), ("y", E)))
    seen = {}
    for name, V in (("T", T), ("E", E), ("S", S)):
        for on in (frozenset({"a"}), frozenset({"b"}), frozenset({"a", "b"}), frozenset()):
            K, F = V.kernel_basis_on(on), _form_on_matrix(V, on)
            seen[name, "".join(sorted(on))] = K.shape[1]
            assert K.shape == (V.n_coordinates, V.n_coordinates - np.linalg.matrix_rank(F)), (name, on, K.shape)
            assert np.allclose(K.T @ K, np.eye(K.shape[1])) and np.abs(F @ K).max(initial=0.0) == 0.0, (name, on)
        np.testing.assert_array_equal(V.kernel_basis(), V.kernel_basis_on(V.factor_labels()))
    assert seen["T", "a"] == 2 and seen["T", "b"] == 0 and seen["S", "b"] == 2, seen


def test_g4n_an_identification_reads_the_kernel_of_the_slots_it_lowers() -> None:
    """``d.kernel_basis(V)``: the whole arm ``V.kernel_basis()``, a label arm ``V.kernel_basis_on(on)``, and no column at a space the identification does not meet."""
    V = _descent_space([1.0, 1.0, 0.0], [1.0, 2.0])
    np.testing.assert_array_equal(WHOLE.kernel_basis(V), V.kernel_basis())
    np.testing.assert_array_equal(LabelIdentification({"a"}).kernel_basis(V), V.kernel_basis_on({"a"}))
    assert LabelIdentification({"a"}).kernel_basis(V).shape == (6, 2) and LabelIdentification({"b"}).kernel_basis(V).shape == (6, 0)
    unmet = LabelIdentification({"elsewhere"})
    assert unmet.meets(V) is not None and unmet.kernel_basis(V).shape == (6, 0)


class _KillsOne(OE._DenseOp):
    """A dense operator that claims to be invertible and kills the last coordinate."""


def test_g4inj_injectivity_is_proven_by_the_operator_and_not_read_from_is_invertible() -> None:
    """``is_injective`` is True on a diagonal with no zero entry, False on a diagonal with a zero and on the base: an atom that claims ``is_invertible`` and kills a vector reads False.
    Red: the member absent; an ``is_injective`` answered from ``is_invertible`` reads True on the planted atom."""
    V = _descent_space([1.0, 1.0, 0.0], [1.0, 2.0])
    assert DiagonalOperator(np.array([1.0, 2.0, 3.0]), shape=(3,), spans=(0,)).is_injective
    assert not DiagonalOperator(np.array([1.0, 0.0, 3.0]), shape=(3,), spans=(0,)).is_injective
    killing = _KillsOne(np.diag([1.0, 1.0, 1.0, 1.0, 1.0, 0.0]), V, V)
    assert killing.is_invertible and not killing.is_injective


def test_g4y_the_dense_form_holds_the_condition_of_its_live_block() -> None:
    """``_DenseForm.kappa`` is the ratio of the largest to the smallest live singular value: planted ``(4, 2, 0.5)`` with a named or a spanned kernel reads 8.
    Red: ``kappa`` absent."""
    Q = np.linalg.qr(np.random.default_rng(7).standard_normal((4, 4)))[0]
    spanned = _DenseForm(Q @ np.diag([4.0, 2.0, 0.5, 0.0]) @ Q.T, Spanned(4, ("g4y",), 1))
    named = _DenseForm(np.diag([4.0, 2.0, 0.5, 0.0]), Coord(4, (3,)))
    assert np.isclose(spanned.kappa, 8.0, rtol=1e-12) and named.kappa == 8.0


_OPERANDS_TYPED = frozenset({"InverseWrapMixin", "_InvertibleForward", "_WrappedForward", "_ForwardT", "SupportsSourceEvaluation", "SupportsInverse", "SupportsAdjoint", "SupportsTransposeSolve"})


def _holder_census(texts: dict[str, str]) -> dict[str, list[str]]:
    """The operator classes of ``texts`` that hold an operator (an operator-typed constructor parameter, class-level field or ``self`` annotation, own or inherited), split: ``stated`` (the class or an
    ancestor below ``LinearOperator`` states ``operands``), ``closed`` (no class that states ``operands`` can be assigned to any of the declared types), ``open`` (neither: a forgotten holder)."""
    classes: dict[str, tuple[ast.ClassDef, list[str]]] = {}
    for text in texts.values():
        for n in ast.walk(ast.parse(text)):
            if isinstance(n, ast.ClassDef):
                classes[n.name] = (n, [ast.unparse(b).split("[")[0].split(".")[-1] for b in n.bases])

    def mro(k: str) -> list[str]:
        out = [k]
        for b in classes.get(k, (None, []))[1]:
            out += [x for x in mro(b) if x not in out]
        return out

    ops = {"LinearOperator"}
    while new := {k for k, (_, bases) in classes.items() if set(bases) & ops} - ops:
        ops |= new

    def states(k: str) -> bool:
        return any(isinstance(f, ast.FunctionDef) and f.name == "operands" for m in mro(k) if m in classes and m != "LinearOperator" for f in classes[m][0].body)

    stating = {k for k in ops | {"InverseWrapMixin"} if states(k)}
    admitted = {x for k in stating for x in mro(k)} - {"Generic", "Protocol", "object", "ContentIdentity"}
    admitted |= _OPERANDS_TYPED
    typed = ops | _OPERANDS_TYPED | {"InverseWrapMixin"}

    def names(t: str) -> set[str]:
        return set(re.findall(r"[A-Za-z_]\w*", t))

    def fields(node: ast.ClassDef) -> dict[str, str]:
        out = {}
        for x in node.body:
            if isinstance(x, ast.AnnAssign) and isinstance(x.target, ast.Name) and "ClassVar" not in ast.unparse(x.annotation):
                out[x.target.id] = ast.unparse(x.annotation)
        for f in (f for f in node.body if isinstance(f, ast.FunctionDef)):
            if f.name == "__init__":
                out |= {f"({a.arg})": ast.unparse(a.annotation) for a in f.args.posonlyargs + f.args.args + f.args.kwonlyargs if a.annotation}
            out |= {x.target.attr: ast.unparse(x.annotation) for x in ast.walk(f)
                    if isinstance(x, ast.AnnAssign) and isinstance(x.target, ast.Attribute) and isinstance(x.target.value, ast.Name) and x.target.value.id == "self"}
        return out

    census: dict[str, list[str]] = {"stated": [], "closed": [], "open": []}
    for k in sorted(ops - {"LinearOperator"}):
        held: dict[str, str] = {}
        for m in (m for m in mro(k) if m in classes and m != "LinearOperator"):
            for name, t in fields(classes[m][0]).items():
                if names(t) & typed:
                    held.setdefault(name, t)
        if held:
            census["stated" if states(k) else "open" if any(names(t) & admitted for t in held.values()) else "closed"].append(k)
    return census


#: The holders whose declared types no class that states ``operands`` can be assigned to.
_CLOSED_HOLDERS = ["AngularLift", "AxisPullbackOperator", "AxisSectionOperator", "BulkAnalysisOperator", "FissionMomentOperator", "FissionOperator", "MultiplicationOperator", "N2NOperator",
                   "RadialCharacteristicBoundaryOperator", "RealizedSum", "SNMaskedBoundaryOperator", "ScatteringOperator", "TransferOperator"]


def _orpheus_texts() -> dict[str, str]:
    return {str(p.relative_to(sp.ORPHEUS)): p.read_text() for p in sorted(sp.ORPHEUS.rglob("*.py"))}


def test_g4hold_no_holder_of_an_operator_is_forgotten() -> None:
    """Every class of ``orpheus/`` that holds an operator states ``operands``, or declares a type to which no class that states it can be assigned (pinned by name); ``_parts`` is gone and
    ``promises_to_tolerance`` is defined by the base and ``GreenOperator`` alone. Control: a planted holder with no ``operands`` is reported.
    Red: ``operands`` absent; with the member on the base alone the stated holders are reported."""
    census = _holder_census(_orpheus_texts())
    assert "CoupledOperator" in census["stated"] and census["open"] == [], census["open"]
    assert census["closed"] == sorted(_CLOSED_HOLDERS), census["closed"]
    assert len(census["stated"]) == 17, census["stated"]
    planted = _holder_census({"q.py": "class LinearOperator:\n    @property\n    def operands(self):\n        return ()\n\nclass Holder(LinearOperator):\n    def __init__(self, inner: LinearOperator):\n        self.inner = inner\n\nclass Sum(LinearOperator):\n    @property\n    def operands(self):\n        return ()\n"})
    assert planted["open"] == ["Holder"], planted
    texts = _orpheus_texts()
    defined = sorted(c.name for text in texts.values() for c in ast.walk(ast.parse(text)) if isinstance(c, ast.ClassDef) for n in c.body if isinstance(n, ast.FunctionDef) and n.name == "promises_to_tolerance")
    assert defined == ["GreenOperator", "LinearOperator"], defined
    assert not [n for n in ast.walk(ast.parse(texts["numerics/operator.py"])) if isinstance(n, ast.FunctionDef) and n.name == "_parts"], "_parts is left"


# ── W2a A5b stage 2: the descent verdict, the fold, the memo, the exact test and the numerics laws ───────────────────────
#
# Truth in these rows is built from the planted matrix and the planted kernels (``_truth``), never from the fold. ``_DenseOp`` states no law, so the exact test decides it;
# ``_Lawful`` states the truth of its own matrix as its law, so a composite of lawful parts is decided by the composite's law.

_DESCENDS, _LEAKS, _UNDECIDED = "descends", "leaks", "undecided"

_D2 = {"WHOLE": WHOLE, "L{a}": LabelIdentification(frozenset({"a"}))}


def _verdict(op: O.LinearOperator, d: Identification = WHOLE) -> str:
    return O.descent_verdict(op, d).value


def _law(op: O.LinearOperator, d: Identification = WHOLE) -> "str | None":
    answer = op.descends_by_law(d)
    return None if answer is None else answer.value


def _exact(op: O.LinearOperator, d: Identification = WHOLE) -> str:
    """The exact test alone, on the operator as a whole: no law, no memo."""
    return O._probe(op, op.domain, d.kernel_basis(op.domain), d).value


def _truth(M: np.ndarray, V: FunctionSpace, W: FunctionSpace, d: Identification = WHOLE, floor: float = 1e-9) -> str:
    """``P_W M N_V`` read on the planted matrix: the part of the image of each kernel vector outside the codomain's kernel."""
    Kv, Kw = d.kernel_basis(V), d.kernel_basis(W)
    image = M @ Kv
    image = image - Kw @ (Kw.T @ image)
    return _LEAKS if image.size and float(np.abs(image).max()) > floor else _DESCENDS


class _Lawful(OE._DenseOp):
    """A dense operator whose law is the truth of its matrix, and which is injective where its matrix is."""

    def descends_by_law(self, d):
        return O.DescentVerdict(_truth(self.M, self.domain, self.codomain, d))

    @property
    def is_injective(self) -> bool:
        return self.M.shape[0] >= self.M.shape[1] and np.linalg.matrix_rank(self.M) == self.M.shape[1]


class _Refuser(OE._DenseOp):
    """A dense operator whose ``apply`` takes neither a typed member nor coordinates, so no exact test can read it; its transpose works."""

    def apply(self, x):
        raise TypeError("takes only a carrier type of its own")


class _Counting(OE._DenseOp):
    """A dense operator counting its applications and its solves."""

    def __init__(self, M, d, c) -> None:
        super().__init__(M, d, c)
        self.applications: list[object] = []
        self.solves = 0

    def apply(self, x):
        self.applications.append(x)
        return super().apply(x)

    def solve(self, b):
        self.solves += 1
        return super().solve(b)


class _NoEnds(OE._DenseOp):
    """A dense operator that declares neither end."""

    def __init__(self, M) -> None:
        super().__init__(M, None, None)

    def apply(self, x):
        return self.M @ np.asarray(x, float).ravel()


def _vs() -> TensorSpace:
    return OE._space1(OE.W_SING)


def _ex_space(weights: list[float]) -> TensorSpace:
    return OE._space1(weights)


def _no_probe(monkeypatch: pytest.MonkeyPatch) -> None:
    def refuse(*args, **kwargs):
        raise AssertionError("the exact test ran")

    monkeypatch.setattr(O, "_probe", refuse)


def test_g4x_a_word_through_a_space_without_the_label_gets_a_verdict_and_no_exception() -> None:
    d = _D2["L{a}"]
    T, U = _descent_space(_SINGULAR, _WB), _u_space()
    rng = np.random.default_rng(3)
    Kt = d.kernel_basis(T)
    assert Kt.shape[1] > 0 and d.kernel_basis(U).shape[1] == 0
    mB = rng.standard_normal((U.n_coordinates, T.n_coordinates)) @ (np.eye(T.n_coordinates) - Kt @ Kt.T)
    mCp = rng.standard_normal((T.n_coordinates, U.n_coordinates))
    word = OE._DenseOp(mCp, U, T) @ OE._DenseOp(mB, T, U)
    assert _truth(mCp @ mB, T, T, d) == _DESCENDS
    assert _verdict(word, d) == _DESCENDS
    leaky = OE._DenseOp(mCp, U, T) @ OE._DenseOp(rng.standard_normal((U.n_coordinates, T.n_coordinates)), T, U)
    assert _verdict(leaky, WHOLE) == _LEAKS


_ALGEBRA_REFUSALS = (O.Unbound, O.MissingAdjoint, O.NotInvertible, O.NotIdentifiable, O.IncompatibleOperatorComposition, O.MatrixTooLarge)


class _Raising(OE._DenseOp):
    """Applies ``until`` times, then raises ``error``."""

    def __init__(self, V, error: BaseException, until: int) -> None:
        super().__init__(OE._MA, V, V)
        self.error, self.left = error, until

    def apply(self, x):
        y = super().apply(x)
        if self.left == 0:
            raise self.error
        self.left -= 1
        return y


@pytest.mark.parametrize("error", [ZeroDivisionError("z"), O.Unbound("u"), AttributeError("misspelled"), TypeError("later"), ValueError("later")], ids=lambda e: type(e).__name__)
def test_g4f_an_exception_of_a_later_application_propagates(error: BaseException) -> None:
    op = _Raising(_vs(), error, until=1)
    with pytest.raises(type(error), match=re.escape(str(error))):
        O.descent_verdict(op, WHOLE)


@pytest.mark.parametrize("refusal", _ALGEBRA_REFUSALS, ids=lambda c: c.__name__)
def test_g4f_a_refusal_of_the_algebra_propagates_from_the_gain_application(refusal: type[BaseException]) -> None:
    with pytest.raises(refusal):
        O.descent_verdict(_Raising(_vs(), refusal("own"), until=0), WHOLE)


@pytest.mark.parametrize("error", [ZeroDivisionError("own"), KeyError("own")], ids=["ZeroDivisionError", "KeyError"])
def test_g4f_an_exception_outside_the_unreadable_four_propagates_from_the_gain_application(error: BaseException) -> None:
    """Only ``TypeError``, ``ValueError``, ``AttributeError`` and ``RuntimeError`` mean the input form was not taken."""
    with pytest.raises(type(error)):
        O.descent_verdict(_Raising(_vs(), error, until=0), WHOLE)


def test_g4f_an_operator_no_form_feeds_is_undecided_and_a_readable_one_is_decided() -> None:
    V = _vs()
    assert _verdict(_Refuser(OE._MA, V, V)) == _UNDECIDED
    assert _verdict(OE._DenseOp(OE._MK, V, V)) == _DESCENDS


def _undecided_producers(text: str) -> list[str]:
    """The functions of ``text`` that produce ``DescentVerdict.UNDECIDED`` (a read in a comparison produces nothing)."""
    tree = ast.parse(text)
    compared = {id(n) for c in ast.walk(tree) if isinstance(c, ast.Compare) for n in [c.left, *c.comparators]}
    return sorted({
        fn.name
        for fn in ast.walk(tree) if isinstance(fn, ast.FunctionDef)
        for n in ast.walk(fn) if isinstance(n, ast.Attribute) and n.attr == "UNDECIDED" and id(n) not in compared
    })


def test_g4q_undecided_is_produced_by_the_exact_test_and_by_the_promise_rule_alone() -> None:
    found = [name for path in (ROOT / "orpheus").rglob("*.py") for name in _undecided_producers(path.read_text())]
    assert sorted(found) == ["_probe", "descent_verdict"]
    planted = "def third(x):\n    return DescentVerdict.UNDECIDED\ndef reads(v):\n    return v is DescentVerdict.UNDECIDED\n"
    assert _undecided_producers(planted) == ["third"]


def test_g4q_the_typed_member_is_tried_first_where_the_space_mints_one() -> None:
    V = _vs()
    op = _Counting(OE._MK, V, V)
    assert _verdict(op) == _DESCENDS
    first, rest = op.applications[0], op.applications[1:]
    assert not isinstance(first, np.ndarray) and rest and all(isinstance(x, np.ndarray) for x in rest)  # the member is refused once, coordinates thereafter
    assert len(op.applications) <= V.kernel_basis().shape[1] + 2


@pytest.mark.parametrize("arm", _D2)
def test_g4e_an_adjoint_relative_to_d_descends_with_no_application(arm: str, monkeypatch: pytest.MonkeyPatch) -> None:
    d = _D2[arm]
    T = _descent_space(_SINGULAR, _WB)
    rng = np.random.default_rng(11)
    adjoints = []
    for _ in range(4):
        M = rng.standard_normal((T.n_coordinates, T.n_coordinates))
        assert _truth(M, T, T, d) == _LEAKS
        adjoints.append(O.AdjointOperator(_Refuser(M, T, T), d))
    assert [_exact(A, d) for A in adjoints] == [_DESCENDS] * 4  # the matrix half of T1, on the value the adjoint applies
    _no_probe(monkeypatch)
    assert [_verdict(A, d) for A in adjoints] == [_DESCENDS] * 4


def test_g4e_the_dual_of_a_map_whose_transpose_leaks_is_decided_as_leaking() -> None:
    V = _vs()
    A = OE._DenseOp(OE._MA, V, V)
    dual = A.dual()
    assert _law(dual) is None and _verdict(dual) == _LEAKS


def _descent_legs() -> list[tuple[str, O.RieszLeg, Identification]]:
    """Every leg of the singular fixtures under each arm that meets it, with the arm the descent is judged under."""
    out = []
    for name, V in (("T", _descent_space(_SINGULAR, _WB)), ("Vs", _vs()), ("sum", _sum_space())):
        for arm, d in _D2.items():
            if d.meets(V) is not None:
                continue
            for end in (V, V.dual(), d.partner(V)):
                leg = O.RieszLeg(d.at(end))
                for judge_name, judge in _D2.items():
                    if judge.meets(leg.domain) is None and judge.meets(leg.codomain) is None:
                        out.append((f"{name}/{arm}/{judge_name}", leg, judge))
    return out


def test_g4t_every_leg_of_the_fixtures_descends_by_law_and_by_the_exact_test(monkeypatch: pytest.MonkeyPatch) -> None:
    legs = _descent_legs()
    singular = [(n, leg, d) for n, leg, d in legs if d.kernel_basis(leg.domain).shape[1] > 0]
    assert len(singular) >= 6
    assert [n for n, leg, d in singular if _exact(leg, d) != _DESCENDS] == []
    _no_probe(monkeypatch)
    assert [n for n, leg, d in legs if _verdict(leg, d) != _DESCENDS or (_law(leg, d) != _DESCENDS)] == []


def test_g4t_a_leg_whose_action_adds_a_kernel_component_reads_leaks(monkeypatch: pytest.MonkeyPatch) -> None:
    V = _vs()
    leg = O.RieszLeg(WHOLE.at(V))
    lower = RieszPair.lower
    def leaky(self, x):
        y = np.array(leg.codomain.coordinates_of(lower(self, x)), float)
        y[0] += leg.domain.coordinates_of(x)[2]  # the kernel coordinate of the input, sent to a live slot
        return y

    monkeypatch.setattr(RieszPair, "lower", leaky)
    assert _exact(leg) == _LEAKS


@pytest.mark.parametrize("arm", _D2)
def test_g4dl_the_dual_of_a_leg_descends_by_the_law_and_by_the_exact_test(arm: str, monkeypatch: pytest.MonkeyPatch) -> None:
    d = _D2[arm]
    V = _descent_space(_SINGULAR, _WB)
    leg = O.RieszLeg(d.at(V))
    dual = leg.dual()
    judges = [j for j in _D2.values() if j.meets(dual.domain) is None and j.meets(dual.codomain) is None]
    assert [_exact(dual, j) for j in judges] == [_DESCENDS] * len(judges) and any(j.kernel_basis(dual.domain).shape[1] for j in judges)
    _no_probe(monkeypatch)
    assert [_law(dual, j) for j in judges] == [_DESCENDS] * len(judges)
    assert all(leg.dual().dual_descends_by_law(j) == leg.descends_by_law(j) for j in judges)


@pytest.mark.parametrize("cls", [OE._DenseOp, _Lawful])
def test_g4dl_a_map_that_descends_and_whose_dual_leaks_gets_no_law_for_its_dual(cls: type[OE._DenseOp]) -> None:
    V = _vs()
    M = np.array([[1.0, 0.4, 0.0], [0.3, 1.2, 0.0], [0.5, 0.7, 1.0]])  # kernel column zero, kernel row not
    A = cls(M, V, V)
    assert _truth(M, V, V) == _DESCENDS
    assert _law(A.dual()) is None and _verdict(A.dual()) == _LEAKS
    assert A.dual().dual_descends_by_law(WHOLE) == A.descends_by_law(WHOLE)


# ── G5n: law equals exact test, class by class ──────────────────────────────────────────────────────────────────────────


def _pair(cls=_Lawful):
    """``(descending, leaking)`` lawful operators on the singular space, invertible, condition number below 1e3."""
    V = _vs()
    return cls(OE._MKI, V, V), cls(OE._MA, V, V)


class _Fused(O.FusedAtom):
    def __init__(self, word) -> None:
        self._word = word

    def expansion(self):
        return self._word

    def apply(self, x):
        return self.expanded.apply(x)


@dataclass
class _Sys:
    """One system of a coupled field: its coordinates on the singular space, with the ravellable protocol."""

    values: np.ndarray

    @property
    def space(self):
        return _vs()

    def to_flat(self) -> np.ndarray:
        return self.values

    @classmethod
    def from_flat(cls, flat, template):
        return cls(np.asarray(flat, float).reshape(template.values.shape))

    def copy(self):
        return _Sys(self.values.copy())

    def __add__(self, other):
        return _Sys(self.values + other.values)

    def __sub__(self, other):
        return _Sys(self.values - other.values)

    def __array__(self, dtype=None, copy=None):
        return np.asarray(self.values, dtype=dtype)


class _Block(_Lawful):
    """A lawful dense block of a coupled grid: it reads and returns a system."""

    def apply(self, x):
        return _Sys(super().apply(x))

    def solve(self, b):
        return _Sys(super().solve(b))


class _LawlessBlock(_Block):
    def descends_by_law(self, d):
        return None


def _two_systems() -> DirectSumSpace:
    V = _vs()

    def mint(*, values, space):
        return CoupledField(systems=tuple(_Sys(np.asarray(values[space.slice_of(label)], float)) for label in space.summand_labels), summand_labels=space.summand_labels)

    return DirectSumSpace.of(one=V, two=V).with_carrier(CarrierSpec(mint, mint))


def _grid(blocks):
    S = _two_systems()
    return CoupledOperator(blocks, domain=S, codomain=S)


def _blocks(cls=_Block):
    V = _vs()
    return cls(OE._MKI, V, V), cls(OE._MA, V, V)


def _numerics_law_cases() -> "list[tuple[str, O.LinearOperator]]":
    V = _vs()
    ok, leak = _pair()
    plain_ok, plain_leak = OE._DenseOp(OE._MKI, V, V), OE._DenseOp(OE._MA, V, V)
    S = _two_systems()
    bok, bleak = _blocks()
    blawless, _ = _blocks(_LawlessBlock)
    return [
        ("identity", O.IdentityOperator((V, V))),
        ("zero", O.ZeroMorphism(domain=V, codomain=V)),
        ("leg", O.RieszLeg(WHOLE.at(V))),
        ("adjoint", O.AdjointOperator(_Refuser(OE._MA, V, V))),
        ("dual of a leg", O.RieszLeg(WHOLE.at(V)).dual()),
        ("sum", ok + _Lawful(OE._MK, V, V)),
        ("sum with a leaking part", ok + leak),
        ("sum with a part with no law", ok + plain_ok),
        ("word", ok @ _Lawful(OE._MK, V, V)),
        ("word with a leaking part", ok @ leak),
        ("fused", _Fused(ok @ ok)),
        ("fused over a leak", _Fused(leak @ ok)),
        ("grid", _grid([[bok, None], [bok, bok]])),
        ("grid with a leaking block", _grid([[bok, None], [bleak, bok]])),
        ("grid with a block with no law", _grid([[bok, None], [blawless, bok]])),
        ("restriction", SystemRestrictionOperator(S, label="one")),
        ("substitution", CoupledSubstitutionOperator(_grid([[bok, None], [bok, bok]]))),
        ("substitution with a leaking coupling", CoupledSubstitutionOperator(_grid([[bok, None], [bleak, bok]]))),
        ("inverse of a word", O.InverseOperator(ok @ ok)),
        ("inverse of a word with a leaking factor", O.InverseOperator(leak @ ok)),
        ("inverse of an atom", O.InverseOperator(ok)),
        ("inverse of a leaking atom", O.InverseOperator(leak)),
        ("inverse of an atom with no law", O.InverseOperator(plain_ok)),
        ("LU inverse", MatrixInverseOperator(ok)),
        ("LU inverse of a leaking forward", MatrixInverseOperator(leak)),
        ("LU inverse of a forward with no law", MatrixInverseOperator(plain_ok)),
        ("dense with no law", plain_leak),
    ]


#: The cases whose law answers ``None``: each is the falsifier of its law, and the exact test decides it.
_NO_LAW = {
    "sum with a leaking part", "sum with a part with no law", "word with a leaking part", "fused over a leak", "grid with a block with no law",
    "substitution with a leaking coupling", "inverse of a word with a leaking factor", "inverse of an atom with no law", "LU inverse of a forward with no law",
    "dense with no law",
}


def test_g5n_each_numerics_law_equals_the_exact_test_and_answers_none_on_its_falsifier() -> None:
    cases = _numerics_law_cases()
    answered = {name: _law(op) for name, op in cases}
    assert {name for name, v in answered.items() if v is None} == _NO_LAW
    disagreeing = {name: (answered[name], _exact(op)) for name, op in cases if answered[name] is not None and answered[name] != _exact(op)}
    assert disagreeing == {}
    assert sum(v == _LEAKS for v in answered.values()) >= 3 and sum(v == _DESCENDS for v in answered.values()) >= 10
    assert all(_verdict(op) == _exact(op) for name, op in cases if name in _NO_LAW)


def test_g5n_a_grid_holding_a_block_with_an_end_none_gets_no_law() -> None:
    bok, _ = _blocks()
    assert _law(_grid([[bok, None], [_NoEnds(OE._MK), bok]])) is None


# ── G4c: the inverse of an atom ─────────────────────────────────────────────────────────────────────────────────────────


class _Placed(DiagonalOperator):
    """A diagonal placed between two spaces."""

    def __init__(self, values, domain, codomain) -> None:
        super().__init__(np.asarray(values, float), shape=(len(values),), spans=(0,), space=domain)
        self._to = codomain

    @property
    def codomain(self):
        return self._to


def _unequal(k_V_weights, k_W_weights, cls=_Counting, seed=5):
    V, W = _ex_space(k_V_weights), _ex_space(k_W_weights)
    M = np.random.default_rng(seed).standard_normal((V.n_coordinates, V.n_coordinates)) + 3.0 * np.eye(V.n_coordinates)
    return cls(M, V, W), M, V, W


@pytest.mark.parametrize("wrap", [MatrixInverseOperator, O.InverseOperator], ids=["lu", "solve"])
def test_g4c_a_codomain_kernel_larger_than_the_domains_leaks_with_no_solve(wrap, monkeypatch: pytest.MonkeyPatch) -> None:
    forward, *_ = _unequal([1.0, 1.0, 1.0, 0.0], [1.0, 1.0, 0.0, 0.0], cls=_Lawful)
    inverse = wrap(forward)
    _no_probe(monkeypatch)
    assert _verdict(inverse) == _LEAKS


def test_g4c_a_diagonal_between_unequal_kernels_reads_by_dimension() -> None:
    V, W = _ex_space([1.0, 1.0, 1.0, 0.0]), _ex_space([1.0, 1.0, 0.0, 0.0])
    op = _Placed([1.0, 2.0, 3.0, 4.0], V, W)
    assert _law(O.InverseOperator(op)) == _LEAKS
    assert _law(_Placed([1.0, 2.0, 3.0, 4.0], W, V)) == _LEAKS  # the atom itself: more kernel in than out
    assert _law(op) is None and _law(_Placed([1.0, 0.0, 3.0, 4.0], W, V)) is None


@pytest.mark.parametrize("wrap", [MatrixInverseOperator, O.InverseOperator], ids=["lu", "solve"])
def test_g4c_equal_kernel_dimensions_read_the_forwards_proof_or_its_own_exact_test(wrap) -> None:
    ok, leak = _pair()
    assert _law(wrap(ok)) == _DESCENDS
    assert _law(wrap(leak)) == _LEAKS and _exact(wrap(leak)) == _LEAKS
    for M in (OE._MKI, OE._MA):
        plain = OE._DenseOp(M, _vs(), _vs())
        assert _law(wrap(plain)) is None
        assert _verdict(wrap(plain)) == _truth(np.linalg.inv(M), _vs(), _vs())


@pytest.mark.parametrize("wrap", [MatrixInverseOperator, O.InverseOperator], ids=["lu", "solve"])
def test_g4c_a_codomain_kernel_smaller_than_the_domains_takes_the_exact_test(wrap) -> None:
    forward, M, V, W = _unequal([1.0, 1.0, 0.0, 0.0], [1.0, 1.0, 1.0, 0.0], cls=_Lawful)
    assert _law(wrap(forward)) is None
    assert _verdict(wrap(forward)) == _truth(np.linalg.inv(M), W, V)


def test_g4c_a_forward_that_claims_invertible_and_is_not_injective_gets_no_law() -> None:
    V, W = _ex_space([1.0, 1.0, 1.0, 0.0]), _ex_space([1.0, 1.0, 0.0, 0.0])
    claims = OE._DenseOp(np.eye(4), V, W)
    assert claims.is_invertible and not claims.is_injective
    assert _law(O.InverseOperator(claims)) is None


# ── G4k: composites are judged whole ────────────────────────────────────────────────────────────────────────────────────


def test_g4k_a_leaking_part_does_not_decide_its_composite() -> None:
    V = _vs()
    leak = _Lawful(OE._MA, V, V)
    absorbs = _Lawful(OE._MK, V, V)
    word = leak @ absorbs
    assert _truth(OE._MA @ OE._MK, V, V) == _DESCENDS and _verdict(word) == _DESCENDS
    difference = leak - _Lawful(OE._MA.copy(), V, V)
    assert _verdict(difference) == _DESCENDS
    other = leak - _Lawful(OE._MB, V, V)
    assert _verdict(other) == _truth(OE._MA - OE._MB, V, V) == _LEAKS


def _dense_form_space(G: np.ndarray, kernel: np.ndarray, label: str = "V") -> TensorSpace:
    n = len(G)
    spanned = Spanned(n, ("g4", float(kernel[0, 0])), kernel.shape[1])
    form = DenseMetric.of(DenseMetric.symmetrised(G), kernel=spanned, side=MetricSide.METRIC)
    return TensorSpace.of_axes(Factor(Axis.on_finite_set(label, (n,), form), OE._DV, Subquotient(Coord(n, tuple(range(n))), spanned)))


def _ones_space() -> TensorSpace:
    k = np.ones((3, 1)) / np.sqrt(3.0)
    P = np.eye(3) - k @ k.T
    return _dense_form_space(P @ np.diag([1.0, 2.0, 3.0]) @ P, k)


def _undeclared(leak: bool) -> "dict[str, tuple[O.LinearOperator, str]]":
    """The three composites with a part of undeclared end, and their truth."""
    V = _vs()
    inner = _NoEnds(OE._MA if leak else OE._MK)
    mk, mki = _Lawful(OE._MK, V, V), _Lawful(OE._MKI, V, V)
    E = _ones_space()
    identity = _Lawful(np.eye(3), E, E)
    diagonal = DiagonalOperator(np.array([1.0, 2.0, 4.0] if leak else [2.0, 2.0, 2.0]), shape=(3,), spans=(0,))
    return {"MK + U": mk + inner, "MKI U MKI": mki @ inner @ mki, "diagonal @ B": diagonal @ identity}


@pytest.mark.parametrize("name", ["MK + U", "MKI U MKI", "diagonal @ B"])
def test_g4k_a_composite_holding_a_part_of_undeclared_end_is_read_on_the_whole(name: str) -> None:
    assert _verdict(_undeclared(leak=True)[name]) == _LEAKS
    assert _verdict(_undeclared(leak=False)[name]) == _DESCENDS


# ── G4g2: the promise rule ──────────────────────────────────────────────────────────────────────────────────────────────


def _promising() -> "dict[str, O.LinearOperator]":
    V = _vs()
    M, N = _Lawful(OE._MKI, V, V), _Lawful(0.1 * OE._MK, V, V)
    G = GreenOperator(M, N)
    D = _Lawful(OE._MK, V, V)
    bok, _ = _blocks()
    return {"G": G, "2 G": 2.0 * G, "D @ G": D @ G, "D + G": D + G, "G dual": G.dual(), "grid with G": _grid([[G, None], [None, bok]])}


def test_g4g2_an_operator_holding_a_promise_is_undecided_and_is_not_probed(monkeypatch: pytest.MonkeyPatch) -> None:
    held = _promising()
    _no_probe(monkeypatch)
    assert {name: _verdict(op) for name, op in held.items()} == {name: _UNDECIDED for name in held}


def test_g4g2_the_same_system_solved_exactly_is_decided_and_a_leaker_with_no_tolerance_leaks() -> None:
    V = _vs()
    system = OE._DenseOp(OE._MKI, V, V) - OE._DenseOp(0.1 * OE._MK, V, V)
    assert _verdict(MatrixInverseOperator(system)) == _DESCENDS
    assert _verdict(OE._DenseOp(OE._MA, V, V)) == _LEAKS
    definite = GreenOperator(_Lawful(np.eye(3), _ex_space(OE.W_FULL), _ex_space(OE.W_FULL)), _Lawful(0.1 * np.eye(3), _ex_space(OE.W_FULL), _ex_space(OE.W_FULL)))
    assert _verdict(definite) == _DESCENDS  # no kernel: proven by step 1, whatever it promises


# ── G4l, G4m: duals have no door; a uniform scale moves no verdict ──────────────────────────────────────────────────────


def test_g4l_the_dual_of_a_leaking_operator_builds_and_is_an_involution() -> None:
    V = _vs()
    leak = OE._DenseOp(OE._MA, V, V)
    assert _verdict(leak) == _LEAKS
    assert leak.dual().dual() is leak


@pytest.mark.parametrize("scale", [1.0, 1e-6, 1e-12, 1e-200, 1e12])
def test_g4m_a_uniform_scale_moves_no_verdict(scale: float) -> None:
    V = _vs()
    assert _verdict(OE._DenseOp(scale * OE._MA, V, V)) == _LEAKS
    assert _verdict(OE._DenseOp(scale * OE._MK, V, V)) == _DESCENDS


# ── G4y: the floor and kappa ────────────────────────────────────────────────────────────────────────────────────────────


def _conditioned(seed: int, condition: float) -> "tuple[TensorSpace, np.ndarray, np.ndarray]":
    """An 8-coordinate dense form of rank 6 whose live singular values span ``condition``; the space, its kernel columns, the live projector."""
    r = np.random.default_rng(seed)
    q = np.linalg.qr(r.standard_normal((8, 8)))[0]
    K = q[:, :2]
    G = q[:, 2:] @ np.diag(np.geomspace(1.0, 1.0 / condition, 6)) @ q[:, 2:].T
    return _dense_form_space(G, K), K, np.eye(8) - K @ K.T


def _conditioned_maps(cv: float, cw: float, leak: float, count: int = 12):
    for t in range(count):
        r = np.random.default_rng(1000 + t)
        V, KV, PV = _conditioned(t, cv)
        W, KW, PW = _conditioned(500 + t, cw)
        M = PW @ r.standard_normal((8, 8)) @ PV + KW @ r.standard_normal((2, 2)) @ KV.T
        if leak:
            a = PW @ r.standard_normal(8)
            M = M + leak * np.outer(a / np.abs(a).max(), KV[:, 0] / np.abs(KV[:, 0]).max())
        yield OE._DenseOp(M, V, W)


@pytest.mark.parametrize(("cv", "cw"), [(1e6, 1e6), (1e6, 1.0), (1.0, 1e6)])
def test_g4y_a_descending_map_between_ill_conditioned_forms_is_read_as_descending(cv: float, cw: float) -> None:
    assert [_verdict(op) for op in _conditioned_maps(cv, cw, 0.0)] == [_DESCENDS] * 12
    assert [_verdict(op) for op in _conditioned_maps(cv, cw, 1e-3)] == [_LEAKS] * 12


def test_g4y_a_leak_just_above_the_bound_leaks_and_one_below_it_is_the_floor() -> None:
    V = _vs()

    def leaking(size: float) -> str:
        M = np.array(OE._MK)
        M[0, 2] = size
        return _verdict(OE._DenseOp(M, V, V))

    gain = float(np.abs(OE._MK).sum(axis=1).max())
    assert leaking(1e3 * 64 * EPS * gain) == _LEAKS
    assert leaking(1e-2 * 64 * EPS) == _DESCENDS  # below the floor: unresolvable by application, and named as such


def test_g4y_a_unit_leak_in_one_summand_beside_a_large_block_in_another_leaks() -> None:
    big, small = _ex_space([1.0, 2.0]), _ex_space([1.0, 3.0, 0.0])
    S = DirectSumSpace.of(big=big, small=small)
    def op(leak: float) -> OE._DenseOp:
        r = np.random.default_rng(1)
        M = np.zeros((5, 5))
        M[:2, :2] = 1e14 * r.standard_normal((2, 2))
        M[2:, 2:] = r.standard_normal((3, 3))
        M[2:4, 4] = 0.0
        M[2, 4] = leak
        return OE._DenseOp(M, S, S)

    leaking = op(1.0)
    read = O._first_image(leaking, S, S)
    assert read is not None and O._PROBE_ULPS * np.finfo(float).eps * read[1].max() > 1.0, "one global gain would not hide the unit leak: the row cannot tell the two bounds apart"
    assert _verdict(leaking) == _LEAKS and _verdict(op(0.0)) == _DESCENDS


@pytest.mark.parametrize("scale", [1.0, 1e14])
def test_g4y_the_inverse_of_a_tested_forward_takes_its_own_exact_test(scale: float) -> None:
    V = _vs()
    M = OE._DenseOp(np.array([[1.0, 0.0, 1.0], [0.0, scale, 0.0], [0.0, 0.0, 1.0]]), V, V)
    assert _verdict(M) == (_LEAKS if scale == 1.0 else _DESCENDS)  # beside 1e14 a unit leak is below the forward's floor
    inverse = MatrixInverseOperator(M)
    assert _law(inverse) is None and _verdict(inverse) == _LEAKS


# ── G4v(ii), G4memo ─────────────────────────────────────────────────────────────────────────────────────────────────────


class _BothForms(OE._DenseOp):
    """Reads a typed member of its domain and bare coordinates alike."""

    def apply(self, x):
        values = x if isinstance(x, np.ndarray) else self.domain.coordinates_of(x)
        return super().apply(values)


@pytest.mark.parametrize(("M", "truth"), [(OE._MA, _LEAKS), (OE._MK, _DESCENDS)])
def test_g4v_both_input_forms_give_one_verdict(M: np.ndarray, truth: str) -> None:
    V = _vs()
    assert _verdict(_BothForms(M, V, V)) == truth and _verdict(OE._DenseOp(M, V, V)) == truth


class _ByValue(_Counting):
    """Two of these on one space compare equal whatever their matrices."""

    def __eq__(self, other: object) -> bool:
        return isinstance(other, _ByValue) and other.domain == self.domain

    def __hash__(self) -> int:
        return hash(("by value", self.domain))


def test_g4memo_two_operators_that_compare_equal_are_judged_each_on_its_own() -> None:
    V = _vs()
    leak, ok = _ByValue(OE._MA, V, V), _ByValue(OE._MK, V, V)
    assert leak == ok
    assert _verdict(leak) == _LEAKS and _verdict(ok) == _DESCENDS
    read = len(ok.applications)
    assert read > 0 and _verdict(ok) == _DESCENDS and len(ok.applications) == read


def test_g4memo_an_entry_dies_with_its_operator() -> None:
    V = _vs()
    op = OE._DenseOp(OE._MA, V, V)
    key = (id(op), WHOLE)
    _verdict(op)
    assert key in O._DESCENT_MEMO
    del op
    gc.collect()
    assert key not in O._DESCENT_MEMO


# ── W2a A5b stage 5: the door, the quotient inverse, the involution ──────────────────────────────────────────────────────


class _Promising(OE._DenseOp):
    """A dense operator holding a promise to a tolerance, so its verdict is ``UNDECIDED`` while it can still be applied."""

    promises_to_tolerance = True


def _quotient_formula(M: np.ndarray, weights: list[float]) -> np.ndarray:
    """``G^+ M^T G`` on a diagonal form, from the planted weights."""
    g = np.asarray(weights, float)
    return np.diag(_pinv_vec(g)) @ M.T @ np.diag(g)


def test_g4s_a_leaking_operator_has_no_adjoint_and_the_part_that_descends_has_one() -> None:
    """G4s. ``A`` sends the kernel vector ``e_2`` to 0.7 on the live coordinate 1, so ``<A e_2, y>_W = 0.7`` at ``y = e_1`` while ``<e_2, X y>_V = 0`` for every ``X``: no adjoint exists."""
    V = _vs()
    A = OE._DenseOp(OE._MA, V, V)
    kernel, y = np.array([0.0, 0.0, 1.0]), np.array([0.0, 1.0, 0.0])
    assert V.inner_product(OE._MA @ kernel, y) == pytest.approx(0.7) and V.inner_product(kernel, y) == 0.0
    with pytest.raises(O.NotDescending, match="kernel condition"):
        A.H
    with pytest.raises(O.NotDescending, match="kernel condition"):
        O.AdjointOperator(A)
    assert not O.posed(A)
    P = DiagonalOperator(np.array([1.0, 1.0, 0.0]), shape=(3,), spans=(0,), space=V)
    built = (A @ P).H
    np.testing.assert_allclose(_matrix(built), _quotient_formula(OE._MA, OE.W_SING), atol=1e-12)


def test_g4p_the_quotient_inverse_is_refused_unless_the_inner_and_its_inverse_both_descend() -> None:
    V = _vs()
    refuser = _Refuser(OE._MKI, V, V)
    assert _verdict(refuser) == _UNDECIDED
    assert not refuser.H.is_invertible
    with pytest.raises(O.NotInvertible, match="quotient"):
        refuser.H.inverse()
    good = OE._DenseOp(OE._MKI, V, V)
    assert good.H.is_invertible
    np.testing.assert_allclose(_matrix(good.H.inverse()), _quotient_formula(np.linalg.inv(OE._MKI), OE.W_SING), atol=1e-12)


def test_g4p_an_invertible_composite_holding_a_leaking_atom_takes_the_swap() -> None:
    V = _vs()
    leaking = OE._DenseOp(OE._MA, V, V)
    other = OE._DenseOp(np.linalg.solve(OE._MA, OE._MKI), V, V)
    word = leaking @ other
    assert (_verdict(leaking), _verdict(word)) == (_LEAKS, _DESCENDS)
    assert word.H.is_invertible
    live = np.diag([1.0, 1.0, 0.0])
    expected = _quotient_formula(np.linalg.inv(OE._MKI), OE.W_SING)
    np.testing.assert_allclose(live @ _matrix(word.H.inverse()) @ live, live @ expected @ live, atol=1e-12)


def test_g4p_unequal_kernel_dimensions_refuse_in_each_direction() -> None:
    """A map placed between a form with one kernel direction and a form with two descends forwards and its inverse leaks; placed the other way it leaks forwards."""
    narrow, wide = _ex_space([1.0, 1.0, 0.0]), _ex_space([1.0, 0.0, 0.0])
    forward = OE._DenseOp(np.eye(3), narrow, wide)
    assert (_verdict(forward), _verdict(forward.inverse())) == (_DESCENDS, _LEAKS)
    assert not forward.H.is_invertible
    with pytest.raises(O.NotInvertible, match="quotient"):
        forward.H.inverse()
    with pytest.raises(O.NotDescending):
        OE._DenseOp(np.eye(3), wide, narrow).H


def test_g4r_the_involution_returns_the_inner_only_where_the_inner_descends() -> None:
    V = _vs()
    good = OE._DenseOp(OE._MKI, V, V)
    assert good.H.H is good
    refuser = _Refuser(OE._MA, V, V)
    assert _verdict(refuser) == _UNDECIDED
    assert refuser.H.H is not refuser and isinstance(refuser.H.H, O.AdjointOperator)
    promising = _Promising(OE._MA, V, V)
    assert _verdict(promising) == _UNDECIDED
    live = np.diag([1.0, 1.0, 0.0])
    np.testing.assert_allclose(_matrix(promising.H.H), live @ OE._MA @ live, atol=1e-12)
    free = O.IdentityOperator()
    assert free.H.H is free


def test_g4b_the_adjoint_of_the_sweep_on_the_degenerate_cylinder_solves_nothing_at_construction(monkeypatch: pytest.MonkeyPatch) -> None:
    """G4b. The sweep states its descent by law, so ``.H`` probes it with no solve; with the law removed the same construction probes the 9 kernel columns (mutant M5-3, the guard's red)."""
    problem = _cyl_degenerate()
    loss = _loss(problem)
    counts = {"solve": 0, "solve_transpose": 0}
    real = {name: getattr(StreamingCollisionOperator, name) for name in counts}
    for name in counts:
        def wrap(self, rhs, *args, _name=name, **kwargs):
            counts[_name] += 1
            return real[_name](self, rhs, *args, **kwargs)

        monkeypatch.setattr(StreamingCollisionOperator, name, wrap)
    sweep = loss.inverse()
    built = sweep.H
    assert counts == {"solve": 0, "solve_transpose": 0}
    built.apply(_fresh_source(problem))
    assert counts == {"solve": 0, "solve_transpose": 1}


def test_g4f_a_restriction_refuses_a_typed_carrier_with_a_refusal_the_exact_test_reads() -> None:
    """The exact test feeds an operator the typed member of its domain first and bare coordinates where that is refused. ``TraceRestrictionOperator`` reads arrays: fed a carrier that is not one (on a sum space the
    typed member reads as a 0-d object array) it refuses with ``ValueError``, a member of the unreadable set, and not with the ``IndexError`` of a shape read."""
    from orpheus.numerics.elementary_operators import TraceRestrictionOperator

    restriction = TraceRestrictionOperator(np.array([0, 1]), 3, domain=OE._space1([1.0, 2.0, 0.0]), codomain=OE._space1([1.0, 2.0]))
    for face in (restriction.apply, restriction.apply_transpose):
        with pytest.raises(ValueError, match="has no axis 0"):
            face(object())
    np.testing.assert_array_equal(restriction.apply(np.array([1.0, 2.0, 3.0])), [1.0, 2.0])


# ── G5n, the gather (SQ107): the restriction descends by its slots ──────────────────────────────────────────────────────


def _random_gathers(count: int = 300):
    """Gathers between diagonal spaces with random dead coordinates on both sides, with the hand matrix of each."""
    from orpheus.numerics.elementary_operators import TraceRestrictionOperator

    rng = np.random.default_rng(107)
    for _ in range(count):
        n = int(rng.integers(2, 6))
        rows = np.sort(rng.choice(n, int(rng.integers(1, n)), replace=False))
        V, W = (OE._space1(list(rng.integers(0, 2, k) * rng.uniform(1.0, 2.0, k))) for k in (n, rows.size))
        yield TraceRestrictionOperator(rows, n, domain=V, codomain=W), np.eye(n)[rows]


def test_g5n_a_gather_and_its_scatter_descend_by_their_slots_and_agree_with_the_hand_matrix() -> None:
    r"""``γ_S`` descends iff no dead gathered coordinate lands on a live one, the scatter iff no dead coordinate is scattered onto a live one. Each law is compared with the kernel condition of the hand matrix, under the
    whole identification and the one-slot label arm; all four answers occur."""
    seen: dict[str, int] = {}
    for gather, M in _random_gathers():
        V, W = gather.domain, gather.codomain
        for d in (WHOLE, LabelIdentification({"V"})):
            for member, law, truth in (("gather", gather.descends_by_law(d), _truth(M, V, W)), ("scatter", gather.dual_descends_by_law(d), _truth(M.T, W.dual(), V.dual()))):
                assert law is not None and law.value == truth, (member, d, M, V.metric_diagonal(), W.metric_diagonal(), law, truth)
                seen[f"{member} {truth}"] = seen.get(f"{member} {truth}", 0) + 1
    assert set(seen) == {f"{member} {truth}" for member in ("gather", "scatter") for truth in (_DESCENDS, _LEAKS)} and min(seen.values()) > 20, seen


def test_g5n_a_gather_that_reads_a_dead_coordinate_into_a_live_one_leaks() -> None:
    from orpheus.numerics.elementary_operators import TraceRestrictionOperator

    into_live = TraceRestrictionOperator(np.array([0, 2]), 3, domain=OE._space1([1.0, 2.0, 0.0]), codomain=OE._space1([1.0, 1.0]))
    out_of_dead = TraceRestrictionOperator(np.array([0, 1]), 3, domain=OE._space1([1.0, 2.0, 1.0]), codomain=OE._space1([0.0, 1.0]))
    assert into_live.descends_by_law(WHOLE) is O.DescentVerdict.LEAKS and out_of_dead.dual_descends_by_law(WHOLE) is O.DescentVerdict.LEAKS
    assert not O.posed(into_live)


def test_g5n_a_gather_between_forms_that_are_not_diagonal_has_no_law() -> None:
    r"""The law reads slots, so it says nothing of a dense form: not where the kernel is the rotated constant vector, and not where the dense matrix happens to annihilate one coordinate."""
    from orpheus.numerics.elementary_operators import TraceRestrictionOperator

    aligned = np.array([[0.0], [0.0], [1.0]])
    for V in (_ones_space(), _dense_form_space(np.array([[2.0, 1.0, 0.0], [1.0, 2.0, 0.0], [0.0, 0.0, 0.0]]), aligned)):
        assert V.kernel_basis().shape[1] == 1
        gather = TraceRestrictionOperator(np.array([0, 1]), 3, domain=V, codomain=OE._space1([1.0, 1.0]))
        assert gather.descends_by_law(WHOLE) is None and gather.dual_descends_by_law(WHOLE) is None
