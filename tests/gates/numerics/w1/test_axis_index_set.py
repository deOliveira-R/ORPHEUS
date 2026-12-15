r"""N12 (#794), the axis is an index set with a form: G2, G3, G4, G7, G8, G19, G22 (spec 7.12-c).

A completion keeps the index set and changes the form (G2, G4); restriction and completion commute (G3); the five-arm origin, its converting spellings and the face index of the axis are gone (G7, G8); the axis stores ONE object, the
form is the existing sum, and points with a diagonal form are always a measure (G19, G22). The populations are ``tests/gates/cross_method/w1/_n12_population.py``'s: the 13 production spaces, the 74 legs of the 25 angular
sums, the 61 rules.

Every row is red at the base for the reason its docstring states, except where it says it is green. A clause that reads a surface the unit adds (``formed``, ``index_set``, ``with_form``) is read through ``getattr`` and
recorded as a failed clause, so the base's own reading (a measured count) comes first and the missing surface is a line beside it. The module reads at collection nothing the unit adds.

Mutations (each read on a copy or in process, none on disk): G2, ``_counting_factor`` restored to ``Declared(NODAL, counting(shape))`` (red 112 of 158), the subquotient kept on the completion (red on the 73), the modal head's kind dropped,
``with_form`` returning ``replace(self, form=...)`` on the measure (red on the no-claims clause); G3, the restriction key restored to the full content digest; G7, a converting spelling kept in a copy; G8, the key's axis replaced
by another axis in the mint; G19, a ``form_over`` method on a new index-set arm; G22, ``of`` returning a plain ``FormedIndexSet`` for the pair.
"""

from __future__ import annotations

import ast
import dataclasses
import inspect
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _n12_population as pop12

pytestmark = pytest.mark.foundation

ROOT = Path(__file__).resolve().parents[4]
ORPHEUS = ROOT / "orpheus"

N_AXES_G2 = 158
N_PAIRS_G2 = 163
N_ZERO_COSINE_G2 = 73
N_LEGS = 74
SIX_NAMES = ("Origin", "FromMeasure", "FromQuadrature", "FromBasis", "FromFrame", "Declared")


def _fail(lines: list[str]) -> None:
    if lines:
        pytest.fail("\n".join(lines))


def _bytes(a: Any) -> bytes | None:
    return None if a is None else np.ascontiguousarray(a).tobytes()


def _is_counting(form: Any) -> bool:
    from orpheus.numerics.metric import DiagonalMetric

    return isinstance(form, DiagonalMetric) and bool(np.all(np.asarray(form.weights) == 1.0))


def _g2_axes() -> list[tuple[str, Any]]:
    """The 158 axes: the leaf factors of the 13 production spaces (84) and the restricted tier of each of the 74 angular face legs."""
    axes = [(f"{n}{p}:{f.axis.label}", f.axis) for n, V in pop12.spaces13().items() for p, T in pop12.leaves(V) for f in T.factors]
    for sum_name, label, summand in pop12.angular_legs():
        n = summand.axis("angular").shape[0]
        axes.append((f"{sum_name}/{label}:restricted", summand.restricted_on("angular", pop12.restricted_kept(n)).axis("angular")))
    return axes


def _modal_head() -> Any:
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.basis.interval_legendre_basis import IntervalLegendreBasis

    return Axis.of_basis(IntervalLegendreBasis(3))


def _kept_everything(axis: Any, counted: Any) -> bool:
    """What a completion keeps at the base's own vocabulary: kind, support, node bytes, layout and restriction record."""
    return (
        counted.kind == axis.kind and counted.support == axis.support and _bytes(counted.nodes) == _bytes(axis.nodes)
        and counted.layout == axis.layout and counted.restriction == axis.restriction
    )


@pytest.mark.catches("ERR-131")
def test_a_completion_keeps_the_index_set() -> None:
    """G2. Over every axis of the 13 production spaces and the restricted tiers of the 25 angular sums (158) and a modal head (``IntervalLegendreBasis(3)``): ``counting()``'s axis keeps the original's index set (kind, support, node
    bytes, layout, restriction record; after the unit the index-set OBJECT, ``is``, for a points axis), carries the counting form, and its stored object is not the original's and holds no claims. At least 38 axes carry rule points.
    On the 163 (rule, face) pairs a trace exists on: where a cosine is zero (73) the live dimension of the face factor is ``n - |K|`` and of its completion ``n``; where none is (90) both are ``n`` (green at the base, and must stay so)."""
    problems: list[str] = []
    axes = _g2_axes()
    if len(axes) != N_AXES_G2:
        problems.append(f"the population holds {len(axes)} axes, expected {N_AXES_G2}")
    lost: list[str] = []
    with_points = 0
    no_index_set = no_new_object = claims = 0
    for name, axis in axes:
        counted = pop12.one_axis_space(axis).counting().axis(axis.label)
        with_points += axis.nodes is not None
        if not (_kept_everything(axis, counted) and _is_counting(counted.form)):
            lost.append(name)
        if axis.nodes is not None:
            try:
                no_index_set += counted.index_set is not axis.index_set
                no_new_object += counted.formed is axis.formed
                claims += getattr(counted.formed, "exactness", None) is not None or getattr(counted.formed, "invariance_group", None) is not None
            except AttributeError:
                no_index_set += 1
                no_new_object += 1
    if with_points < 38:
        problems.append(f"the population holds {with_points} axes with rule points, expected at least 38")
    if lost:
        problems.append(f"{len(lost)} of {len(axes)} axes lose their index set or keep a measure under counting(): {lost[:4]}")
    if no_index_set or no_new_object or claims:
        problems.append(f"of the {with_points} points axes: {no_index_set} do not keep the index-set object, {no_new_object} do not build a new stored object, {claims} keep claims")
    # the modal head: the kind and the layout are index-set data and survive
    head = _modal_head()
    counted_head = pop12.one_axis_space(head).counting().axis(head.label)
    if not (counted_head.kind == head.kind and counted_head.layout == head.layout):
        problems.append(f"the modal head's counting() axis has kind {counted_head.kind!r} and layout {counted_head.layout!r}, expected {head.kind!r} and {head.layout!r}")
    # the 163 pairs
    from orpheus.numerics.space import TensorSpace

    pairs = pop12.rule_pairs()
    zero = bad_zero = bad_other = 0
    for rname, a, q in pairs:
        c = np.asarray(q.mean_axis_cosine(a), dtype=float)
        n, nz = len(c), int(np.sum(c == 0))
        V = TensorSpace.of_axes(pop12.angular_factor(q, a))
        n0, n1 = pop12.live_dimension(V), pop12.live_dimension(V.counting())
        if nz:
            zero += 1
            bad_zero += not (n0 == n - nz and n1 == n)
        else:
            bad_other += not (n0 == n1 == n)
    if len(pairs) != N_PAIRS_G2 or zero != N_ZERO_COSINE_G2:
        problems.append(f"the pairs: {len(pairs)} with {zero} zero-cosine, expected {N_PAIRS_G2} with {N_ZERO_COSINE_G2}")
    if bad_zero or bad_other:
        problems.append(f"live dimension: {bad_zero} of {zero} zero-cosine pairs and {bad_other} of {len(pairs) - zero} others disagree with n - |K| -> n")
    _fail(problems)


def test_restriction_and_completion_commute() -> None:
    """G3. On the restricted tier of every angular face leg (74 of the 25 sums) completing then restricting is restricting then completing, as axes (after the unit also ``restricted(A).with_form(counting) ==
    restricted(A.with_form(counting))`` at the axis), and the restricted axis has the nodes ``parent.nodes[J]`` and the parent's support."""
    legs = pop12.angular_legs()
    problems: list[str] = []
    not_commuting = bad_nodes = no_with_form = 0
    for sum_name, label, summand in legs:
        a = summand.axis("angular")
        kept = pop12.restricted_kept(a.shape[0])
        lhs = summand.restricted_on("angular", kept).counting().axis("angular")
        rhs = summand.counting().restricted_on("angular", kept).axis("angular")
        not_commuting += lhs != rhs
        cut = a.restricted(kept)
        parent_nodes = None if a.nodes is None else np.asarray(a.nodes)
        bad_nodes += not (cut.nodes is not None and parent_nodes is not None and np.array_equal(np.asarray(cut.nodes), parent_nodes[list(kept)]) and cut.support == a.support)
        try:
            from orpheus.numerics.metric import DiagonalMetric

            counting = DiagonalMetric.counting((len(kept),))
            full = DiagonalMetric.counting(a.shape)
            no_with_form += not (cut.with_form(counting) == a.with_form(full).restricted(kept))
        except AttributeError:
            no_with_form += 1
    if len(legs) != N_LEGS:
        problems.append(f"the population holds {len(legs)} legs, expected {N_LEGS}")
    if not_commuting:
        problems.append(f"{not_commuting} of {len(legs)} legs do not commute: restricting then completing is not completing then restricting")
    if bad_nodes:
        problems.append(f"{bad_nodes} of {len(legs)} restricted axes do not have the nodes parent.nodes[J] and the parent's support")
    if no_with_form:
        problems.append(f"{no_with_form} of {len(legs)} legs fail the axis-level law restricted(A).with_form(counting) == restricted(A.with_form(counting))")
    _fail(problems)


@pytest.mark.catches("ERR-131")
def test_counting_does_not_forget_which_nodes_it_counts() -> None:
    """G4. Two angular spaces over rules of the same shape and different nodes (the polar rule about x and about z) have different counting spaces."""
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.quadrature import directional as dq

    qx, qz = dq.gauss_legendre_on_polar_orbit(8, "x"), dq.gauss_legendre_on_polar_orbit(8, "z")
    sx, sz = pop12.one_axis_space(Axis.of_measure(qx, "angular")), pop12.one_axis_space(Axis.of_measure(qz, "angular"))
    if sx == sz:
        pytest.fail("the two rules' spaces are one space before any completion: the control is vacuous")
    if sx.counting() == sz.counting():
        pytest.fail("counting(S_x) == counting(S_z): the completion forgot the nodes")


def _orpheus_trees() -> list[tuple[Path, ast.Module]]:
    """The syntax tree of every file of ``orpheus/`` (411 at the opening), ``orpheus/memo/`` apart: its ``Origin`` is an unrelated alias of the traced memo."""
    return [(p, ast.parse(p.read_text())) for p in sorted(ORPHEUS.rglob("*.py")) if "memo" not in p.relative_to(ORPHEUS).parts]


def _names_in(tree: ast.AST, names: tuple[str, ...]) -> set[str]:
    found: set[str] = set()
    for n in ast.walk(tree):
        if isinstance(n, ast.Name) and n.id in names:
            found.add(n.id)
        elif isinstance(n, ast.Attribute) and n.attr in names:
            found.add(n.attr)
        elif isinstance(n, ast.alias) and n.name in names:
            found.add(n.name)
    return found


def test_no_origin_and_no_shim_survives() -> None:
    """G7. ``origin`` is neither a dataclass field nor a parameter of ``Axis`` (read from the fields and the signature, NOT ``hasattr``: ``origin`` has no default, so the class has no such attribute at the base); the six names ``Origin``,
    ``FromMeasure``, ``FromQuadrature``, ``FromBasis``, ``FromFrame``, ``Declared`` are undefined in ``orpheus.numerics.axis`` and no ``orpheus/`` file names one (an ``ast`` pass over every file but ``orpheus/memo/``);
    ``Quadrature`` has no field ``measure``, ``level_structure`` or ``folded_by``, no attribute ``measure``, and accepts none of the three as a keyword; ``Points`` has no ``fold`` or ``levels`` field.
    ``DiscreteMeasure(nodes=, weights=)`` is NOT asserted gone (a legitimate raw constructor, Q18)."""
    from orpheus.numerics import axis as axis_module
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.quadrature.directional import Quadrature

    problems: list[str] = []
    if "origin" in {f.name for f in dataclasses.fields(Axis)} or "origin" in inspect.signature(Axis).parameters:
        problems.append("Axis still has 'origin' among its fields or constructor parameters")
    defined = [n for n in SIX_NAMES if hasattr(axis_module, n)]
    if defined:
        problems.append(f"orpheus.numerics.axis still defines {defined}")
    trees = _orpheus_trees()
    functions: dict[str, set[str]] = {}
    hits: dict[str, set[str]] = {}
    for path, tree in trees:
        rel = str(path.relative_to(ROOT))
        found = _names_in(tree, SIX_NAMES)
        if found:
            hits[rel] = found
        for fn in ast.walk(tree):
            if isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
                names = _names_in(fn, SIX_NAMES)
                if names:
                    functions[f"{rel}::{fn.name}"] = names
    if hits:
        problems.append(f"{len(functions)} functions and {len(hits)} of {len(trees)} files of orpheus/ name {sorted({n for s in hits.values() for n in s})}: {sorted(hits)[:5]}")
    bad_fields = {"measure", "level_structure", "folded_by"} & {f.name for f in dataclasses.fields(Quadrature)}
    bad_params = {"measure", "level_structure", "folded_by"} & set(inspect.signature(Quadrature).parameters)
    if bad_fields or bad_params or hasattr(Quadrature, "measure"):
        problems.append(f"Quadrature has the fields {sorted(bad_fields)}, the keywords {sorted(bad_params)}, the attribute measure: {hasattr(Quadrature, 'measure')}")
    helper = ROOT / "tests" / "gates" / "cross_method" / "w1" / "_n12_population.py"
    helper_tree = ast.parse(helper.read_text())
    helper_hits = sorted(
        {
            f"line {n.lineno}: {what}"
            for n in ast.walk(helper_tree)
            for what in (
                [f"keyword {n.arg}="] if isinstance(n, ast.keyword) and n.arg in ("face_axis", "origin") else
                [f"name {n.name}"] if isinstance(n, ast.alias) and n.name in SIX_NAMES else
                [f"name {n.id}"] if isinstance(n, ast.Name) and n.id in SIX_NAMES else
                [f"string {n.value!r}"] if isinstance(n, ast.Constant) and n.value == "face_axis" else []
            )
        }
    )
    if helper_hits:
        problems.append(f"the population helper still spells the base ({len(helper_hits)} places, removed at build commit C5): {helper_hits[:4]}")
    try:
        from orpheus.numerics.measure import Points

        points_fields = {"fold", "levels"} & {f.name for f in dataclasses.fields(Points)}
        if points_fields:
            problems.append(f"Points has the fields {sorted(points_fields)}")
    except ImportError as error:
        problems.append(f"Points does not exist: {error}")
    _fail(problems)


def _class_nodes(path: Path) -> list[ast.ClassDef]:
    return [n for n in ast.walk(ast.parse(path.read_text())) if isinstance(n, ast.ClassDef)]


def test_the_face_is_the_key_not_a_field_of_the_axis() -> None:
    """G8. No class of ``numerics/axis.py``, ``measure.py`` or ``trace.py`` has a field named ``face_axis`` or ``face``, no function of them takes a ``face_axis`` parameter and no call passes one; ``Axis.of_quadrature`` takes no
    ``face_axis``; and on the 74 legs the angular axis's form equals ``abs(c[face_normal(key)[0]]) * w`` of the problem's quadrature, byte for byte, and its index set is the bulk's (``is``)."""
    from orpheus.geometry.faces import face_normal
    from orpheus.numerics.axis import Axis

    problems: list[str] = []
    numerics = ORPHEUS / "numerics"
    offenders: list[str] = []
    for fname in ("axis.py", "measure.py", "trace.py"):
        path = numerics / fname
        tree = ast.parse(path.read_text())
        for cls in (n for n in ast.walk(tree) if isinstance(n, ast.ClassDef)):
            for stmt in cls.body:
                if isinstance(stmt, ast.AnnAssign) and isinstance(stmt.target, ast.Name) and stmt.target.id in ("face_axis", "face"):
                    offenders.append(f"{fname}:{stmt.lineno} field {cls.name}.{stmt.target.id}")
        for n in ast.walk(tree):
            if isinstance(n, ast.arg) and n.arg == "face_axis":
                offenders.append(f"{fname}:{n.lineno} parameter face_axis")
            if isinstance(n, ast.keyword) and n.arg == "face_axis":
                offenders.append(f"{fname}:{n.value.lineno} keyword face_axis")
    if offenders:
        problems.append(f"{len(offenders)} places name the face on the axis: {offenders[:5]}")
    if "face_axis" in inspect.signature(Axis.of_quadrature).parameters:
        problems.append("Axis.of_quadrature takes face_axis")
    legs = pop12.angular_legs()
    form_bad = index_bad = 0
    for sum_name, label, summand in legs:
        q = pop12.leg_rule(sum_name)
        a = summand.axis("angular")
        expected = np.abs(np.asarray(q.mean_axis_cosine(face_normal(label)[0]), dtype=float)) * np.asarray(q.weights, dtype=float)
        form_bad += _bytes(np.asarray(a.form.weights, dtype=float)) != _bytes(expected)
        try:
            index_bad += a.index_set is not q.index_set
        except AttributeError:
            index_bad += 1
    if len(legs) != N_LEGS:
        problems.append(f"the population holds {len(legs)} legs, expected {N_LEGS}")
    if form_bad:
        problems.append(f"{form_bad} of {len(legs)} legs: the angular form is not abs(c) * w byte for byte")
    if index_bad:
        problems.append(f"{index_bad} of {len(legs)} legs: the angular axis's index set is not the bulk quadrature's own object")
    _fail(problems)


def _defines(path: Path, method: str) -> list[str]:
    return [c.name for c in _class_nodes(path) if any(isinstance(b, ast.FunctionDef) and b.name == method for b in c.body)]


def _field_names(cls: ast.ClassDef) -> list[str]:
    return [s.target.id for s in cls.body if isinstance(s, ast.AnnAssign) and isinstance(s.target, ast.Name)]


def _base_names(cls: ast.ClassDef) -> list[str]:
    """The names of the bases, a generic base (``FormedIndexSet[Points]``) by the class it subscripts."""
    return [ast.unparse(b.value if isinstance(b, ast.Subscript) else b) for b in cls.bases]


def test_the_form_is_the_one_sum_and_the_axis_has_one_stored_object() -> None:
    """G19. An ``ast`` pass over ``numerics/axis.py`` and ``numerics/measure.py``: no class defines ``form_over`` (the form is the existing ``Form`` sum, no second measure sum); ``FormedIndexSet`` is the only class with the fields
    ``index_set`` and ``form``; its only subclass in the two files is ``DiscreteMeasure``; and the dataclass fields of ``Axis`` are exactly ``label, shape, formed, restriction`` (the spec row's ``weighted`` is the name
    before the stored object was named ``FormedIndexSet``)."""
    from orpheus.numerics.axis import Axis

    numerics = ORPHEUS / "numerics"
    problems: list[str] = []
    form_over = {f: _defines(numerics / f, "form_over") for f in ("axis.py", "measure.py")}
    if any(form_over.values()):
        problems.append(f"{sum(len(v) for v in form_over.values())} classes define form_over: {form_over}")
    classes = [(f, c) for f in ("axis.py", "measure.py") for c in _class_nodes(numerics / f)]
    holders = [c.name for _, c in classes if {"index_set", "form"} <= set(_field_names(c)) and "FormedIndexSet" not in _base_names(c)]  # a subclass that narrows the two annotations holds no second copy
    if holders != ["FormedIndexSet"]:
        problems.append(f"the classes with the fields index_set and form are {holders}, expected ['FormedIndexSet']")
    subclasses = [c.name for _, c in classes if "FormedIndexSet" in _base_names(c)]
    if subclasses != ["DiscreteMeasure"]:
        problems.append(f"the subclasses of FormedIndexSet in the two files are {subclasses}, expected ['DiscreteMeasure']")
    fields = [f.name for f in dataclasses.fields(Axis)]
    if fields != ["label", "shape", "formed", "restriction"]:
        problems.append(f"the fields of Axis are {fields}, expected ['label', 'shape', 'formed', 'restriction']")
    _fail(problems)


_CHILD = r"""
import json, sys
import numpy as np
if sys.argv[2] == "plain" and not __debug__:
    raise RuntimeError("the child must run without -O")
from orpheus.numerics.index_set import IndexSet
from orpheus.numerics.measure import FormedIndexSet, Points
from orpheus.numerics.metric import DiagonalMetric
points = Points(None, IndexSet("t", 2))
try:
    FormedIndexSet(points, DiagonalMetric(np.ones(2))); out = "constructed"
except TypeError:
    out = "TypeError"
print(json.dumps({"debug": bool(__debug__), "raw": out}))
"""


def _child(mode: str) -> dict:
    import json

    env = {k: v for k, v in os.environ.items() if k != "PYTHONOPTIMIZE"}
    env["PYTHONPATH"] = os.pathsep.join([str(ROOT), *([env["PYTHONPATH"]] if env.get("PYTHONPATH") else [])])
    flags = ["-O"] if mode == "O" else []
    r = subprocess.run([sys.executable, *flags, "-c", _CHILD, str(ROOT), mode], env=env, cwd=ROOT, capture_output=True, text=True, timeout=180)
    if r.returncode != 0:
        pytest.fail(f"the {mode} child exited {r.returncode}: {r.stderr[-300:]}")
    return json.loads(r.stdout.strip().splitlines()[-1])


def test_points_with_a_diagonal_form_are_a_discrete_measure() -> None:
    """G22. On the 610 axes every axis whose index set is ``Points`` and whose form is a ``DiagonalMetric`` stores a ``DiscreteMeasure``; ``FormedIndexSet.of`` returns one for exactly that pair and a plain ``FormedIndexSet``
    for (coefficients, a Gram) and (points, ``NoForm``); the raw ``FormedIndexSet(points, diagonal)`` raises ``TypeError`` in a PLAIN child and constructs in an ``-O`` child."""
    from orpheus.numerics.metric import DiagonalMetric, NoForm

    problems: list[str] = []
    try:
        from orpheus.numerics.measure import DiscreteMeasure, FormedIndexSet, Points
    except ImportError as error:
        pytest.fail(f"FormedIndexSet and Points do not exist: {error}")
    axes = pop12.population_610()
    wrong = [k for k, a in axes.items() if isinstance(a.index_set, Points) and isinstance(a.form, DiagonalMetric) and not isinstance(a.formed, DiscreteMeasure)]
    if len(axes) != 610:
        problems.append(f"the population holds {len(axes)} axes, expected 610")
    if wrong:
        problems.append(f"{len(wrong)} of {len(axes)} points axes with a diagonal form do not store a DiscreteMeasure: {wrong[:3]}")
    head = _modal_head()
    points = next(a.index_set for a in axes.values() if isinstance(a.index_set, Points))
    cells = (
        ("(points, diagonal)", FormedIndexSet.of(points, DiagonalMetric(np.ones(points.nodes.shape[0]))), True),
        ("(coefficients, gram)", FormedIndexSet.of(head.index_set, head.form), False),
        ("(points, NoForm)", FormedIndexSet.of(points, NoForm()), False),
    )
    for name, built, is_measure in cells:
        if isinstance(built, DiscreteMeasure) != is_measure or type(built) not in (FormedIndexSet, DiscreteMeasure):
            problems.append(f"FormedIndexSet.of{name} returned {type(built).__name__}")
    plain, optimised = _child("plain"), _child("O")
    if plain["raw"] != "TypeError":
        problems.append(f"the raw FormedIndexSet(points, diagonal) in a plain child: {plain['raw']}, expected TypeError")
    if optimised["raw"] != "constructed":
        problems.append(f"the raw FormedIndexSet(points, diagonal) in an -O child: {optimised['raw']}, expected constructed")
    _fail(problems)
