r"""N10c amendment, rows D1 to D6: the pair (summand, half-range) of a face is made in one place, the keyed door ``SNMethodSpace.net_current`` (R30, R31, R32).

D1 (``ast`` census over ``orpheus/``): the functions of ``numerics/trace.py`` that take a half-range (``net_current``, ``outflow``, ``inflow``, ``cell_average_net_current``) are called with a half-range argument only
inside ``sn/mesh/method_space.py``. A call is resolved through the module's import table: ``from orpheus.numerics.trace import f [as g]``, ``import orpheus.numerics.trace [as t]`` and
``from orpheus.numerics import trace [as t]`` with attribute access, and a local rebinding ``h = f``. The constant ``HEMISPHERIC_HALF_RANGE`` (the scalar trace's two-point range, no face) is not a face's half-range and is not counted.
Planted controls: the bare call, the module-qualified call, the renamed import, the rebinding, each caught; a method of another object (``period.inflow``) and an unrelated import are not.
D2: the door is keyed by the face alone, it is the numerics function read on the face's own pair (bytes), and no public door of ``orpheus/sn`` takes a half-range.
D3 (``ast``): ``require_cell_average_face`` is called at one site of ``orpheus/`` (R31).
D4: the covector is a function of the operator alone (``oriented_current_covector(N)``): a ``Covector`` on the dual of the operator's domain, equal in value to the leakage's evaluation, refusing another face's member.
D5: the refusal of a face with a face-moment tail is witnessed by a fragment of its message on the door (the leakage's one call, row C6) and on the covector path (the gauge's balance weights).
D6: a consumer reads a space through the door's operator by one parse, ``bound_ends`` (``numerics/operator.py``): the operator's two ends, typed, or a refusal of a spaceless operator.

Tests that call the numerics functions directly with a hand pair (``tests/``) are a different population and are left alone: they build a pair on purpose.
"""

from __future__ import annotations

import ast
import inspect
from pathlib import Path

import numpy as np
import pytest

from orpheus.numerics import trace as trace_module
from orpheus.sn.mesh.method_space import SNMethodSpace
from tests.gates.cross_method.w1 import _trace_area_population as population

_REPO = Path(__file__).resolve().parents[4]
_HOME = "orpheus/sn/mesh/method_space.py"
_DEFINING = "orpheus/numerics/trace.py"
_TRACE_MODULE = "orpheus.numerics.trace"


def _half_range_functions(trace_text: str) -> dict[str, tuple[int, str]]:
    """``{function: (position, name) of its half-range parameter}`` for every public function of ``numerics/trace.py`` that takes one: a parameter annotated ``HalfRange`` (or named ``half_range``), read by ``ast`` from the module's text."""
    out: dict[str, tuple[int, str]] = {}
    for node in ast.parse(trace_text).body:
        if isinstance(node, ast.FunctionDef) and not node.name.startswith("_"):
            for position, arg in enumerate(node.args.args):
                if arg.arg == "half_range" or (arg.annotation is not None and "HalfRange" in ast.unparse(arg.annotation)):
                    out[node.name] = (position, arg.arg)
                    break
    return out


_TRACE_TEXT = (_REPO / _DEFINING).read_text()
_FUNCTIONS_BY_POSITION = _half_range_functions(_TRACE_TEXT)
_FUNCTIONS = frozenset(_FUNCTIONS_BY_POSITION)


def _resolver(tree: ast.AST, functions: frozenset[str] = _FUNCTIONS):
    """``node -> canonical function name or None`` for the calls of ``tree`` that reach one of ``functions``, through its import table and its local rebindings."""
    names: dict[str, str] = {}  # local name -> function
    modules: set[str] = set()  # dotted spellings of the trace module
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module == _TRACE_MODULE:
            names.update({a.asname or a.name: a.name for a in node.names if a.name in functions})
        elif isinstance(node, ast.ImportFrom) and node.module == "orpheus.numerics":
            modules.update(a.asname or a.name for a in node.names if a.name == "trace")
        elif isinstance(node, ast.Import):
            for a in node.names:
                if a.name == _TRACE_MODULE:
                    modules.add(a.asname or _TRACE_MODULE)

    def name_of(expr: ast.AST) -> str | None:
        if isinstance(expr, ast.Name):
            return names.get(expr.id)
        if isinstance(expr, ast.Attribute) and expr.attr in functions and ast.unparse(expr.value) in modules:
            return expr.attr
        return None

    changed = True
    while changed:  # a rebinding ``h = f`` (to a fixed point: ``g = h``)
        changed = False
        for node in ast.walk(tree):
            if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
                found = name_of(node.value)
                if found and names.get(node.targets[0].id) != found:
                    names[node.targets[0].id] = found
                    changed = True
    return lambda call: name_of(call.func)


def _half_argument_calls(text: str, positions: dict[str, tuple[int, str]] | None = None) -> list[int]:
    """The line of every call of one of the functions with a face's half-range argument: a positional at or after the function's half-range parameter or a keyword of that parameter's own name, not the constant."""
    positions = _FUNCTIONS_BY_POSITION if positions is None else positions
    tree = ast.parse(text)
    resolve = _resolver(tree, frozenset(positions))
    out = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        name = resolve(node)
        if name is None:
            continue
        lead, keyword = positions[name]
        args = list(node.args[lead:]) + [kw.value for kw in node.keywords if kw.arg == keyword]
        if any(ast.unparse(arg) != "HEMISPHERIC_HALF_RANGE" for arg in args):
            out.append(node.lineno)
    return out


def _census(positions: dict[str, tuple[int, str]] | None = None, overrides: dict[str, str] | None = None) -> dict[str, list[int]]:
    sites: dict[str, list[int]] = {}
    for path in sorted((_REPO / "orpheus").rglob("*.py")):
        rel = path.relative_to(_REPO).as_posix()
        if rel == _DEFINING:
            continue
        text = (overrides or {}).get(rel, path.read_text())
        lines = _half_argument_calls(text, positions)
        if lines:
            sites[rel] = lines
    return sites


_PLANTS = {
    "bare": "from orpheus.numerics.trace import net_current\nnet_current(summand, method.half_range(face))\n",
    "module-qualified": "import orpheus.numerics.trace as _tr\n_tr.net_current(summand, method.half_range(face))\n",
    "module from-import": "from orpheus.numerics import trace\ntrace.outflow(summand, half=h)\n",
    "dotted module": "import orpheus.numerics.trace\norpheus.numerics.trace.inflow(summand, h)\n",
    "renamed import": "from orpheus.numerics.trace import net_current as _nc\n_nc(summand, h)\n",
    "rebinding": "from orpheus.numerics.trace import cell_average_net_current\nf = cell_average_net_current\ng = f\ng(face, summand, h)\n",
}
_NOT_PLANTS = {
    "the scalar trace's constant": "from orpheus.numerics.trace import net_current, HEMISPHERIC_HALF_RANGE\nnet_current(summand, HEMISPHERIC_HALF_RANGE)\n",
    "a method of another object": "from orpheus.numerics.trace import inflow\nperiod.inflow(depth, outflow, arriving)\n",
    "an unrelated import": "from other.module import net_current\nnet_current(summand, h)\n",
}


@pytest.mark.parametrize("shape", list(_PLANTS))
def test_the_census_catches_each_planted_spelling(shape: str) -> None:
    """Positive controls: every spelling of a call with a face's half-range is found."""
    assert _half_argument_calls(_PLANTS[shape]) != [], shape


@pytest.mark.parametrize("shape", list(_NOT_PLANTS))
def test_the_census_does_not_count_what_is_not_a_pair(shape: str) -> None:
    """Negative controls: the constant, a method of another object and an unrelated import are not counted."""
    assert _half_argument_calls(_NOT_PLANTS[shape]) == [], shape


def test_the_derived_function_set_is_read_from_the_signatures() -> None:
    """The functions the census follows are those of ``numerics/trace.py`` that take a half-range, read from the module's own text: non-empty, containing ``net_current`` (at position 1) and the doors' other functions."""
    assert _FUNCTIONS and "net_current" in _FUNCTIONS and _FUNCTIONS_BY_POSITION["net_current"] == (1, "half_range")
    assert {"outflow", "inflow", "cell_average_net_current"} <= _FUNCTIONS, sorted(_FUNCTIONS)
    assert "require_cell_average_face" not in _FUNCTIONS and "oriented_current_covector" not in _FUNCTIONS


def test_a_new_half_range_function_called_with_a_hand_pair_reddens_the_census() -> None:
    """A function ADDED to ``trace.py`` that takes a half-range (planted in memory, no file edited) and is called from ``sn/solver.py`` with a hand pair is found by the derived set; the hand-written set of before would have missed it."""
    planted_trace = _TRACE_TEXT + "\n\ndef partial_current(summand, half_range):\n    return net_current(summand, half_range)\n"
    solver = "orpheus/sn/solver.py"
    planted_solver = (_REPO / solver).read_text() + "\n\ndef _x(self, face, method):\n    from orpheus.numerics.trace import partial_current\n    return partial_current(self.problem.angular_trace.summand(face), method.half_range(face))\n"
    positions = _half_range_functions(planted_trace)
    assert "partial_current" in positions
    sites = _census(positions, {solver: planted_solver})
    assert solver in sites, sites
    assert set(_census()) == {_HOME}, "the unplanted census is the home alone"


def test_a_face_pair_is_made_only_by_the_method_space() -> None:
    """D1: k of N sites of ``orpheus/`` carry a face's half-range to a trace function, and all of them are in ``method_space.py``."""
    sites = _census()
    total = sum(len(v) for v in sites.values())
    assert set(sites) == {_HOME}, f"{sum(len(v) for k, v in sites.items() if k != _HOME)} of {total} site(s) outside {_HOME}: {sites}"
    assert total >= 3, f"census vacuous: {total} sites"


def test_the_door_is_keyed_by_the_face_alone_and_is_the_face_s_own_pair() -> None:
    """D2: ``net_current(key)`` takes the key only, reads the numerics function on the face's own summand and half-range (bytes: one body), and answers an unknown face with ``KeyError``; ``SNMethodSpace`` has no second door for the covector."""
    assert list(inspect.signature(SNMethodSpace.net_current).parameters) == ["self", "key"]
    assert not hasattr(SNMethodSpace, "current_covector")
    rng = np.random.default_rng(0)
    checked = 0
    for label, build in population._builders().items():
        problem = build()
        method, trace = problem.method_space, problem.angular_trace
        for face in trace.summand_labels:
            summand = trace.summand(face)
            if "moments" in summand.labels:
                continue
            x = rng.standard_normal(summand.shape)
            own = trace_module.net_current(summand, method.half_range(face)).apply(x)
            assert np.asarray(method.net_current(face).apply(x)).tobytes() == np.asarray(own).tobytes(), (label, face)
            assert method.net_current(face).domain == summand, (label, face)
            checked += 1
        with pytest.raises(KeyError):
            method.net_current("nowhere")
    assert checked >= 40, checked


def test_the_refusal_is_called_at_one_site() -> None:
    """D3 (R31): ``require_cell_average_face`` is called at 1 site of ``orpheus/``."""
    sites = []
    for path in sorted((_REPO / "orpheus").rglob("*.py")):
        tree = ast.parse(path.read_text())
        sites += [f"{path.relative_to(_REPO).as_posix()}:{n.lineno}" for n in ast.walk(tree)
                  if isinstance(n, ast.Call) and (getattr(n.func, "id", None) or getattr(n.func, "attr", None)) == "require_cell_average_face"]
    assert len(sites) == 1, sites


def test_the_covector_is_a_function_of_the_operator_alone() -> None:
    """D4 (R32): ``oriented_current_covector(N)`` takes the operator alone, is a ``Covector`` on the dual of ``N``'s domain, equals the leakage's evaluation to ``64 eps`` of the sum of absolute terms, and refuses an equal-shape member of another face."""
    from orpheus.numerics.space import Covector
    from orpheus.numerics.trace import oriented_current_covector

    assert list(inspect.signature(oriented_current_covector).parameters) == ["current"]
    rng = np.random.default_rng(1)
    agreed = refused = 0
    for label, build in population._builders().items():
        problem = build()
        method, trace = problem.method_space, problem.angular_trace
        faces = [f for f in trace.summand_labels if "moments" not in trace.summand(f).labels]
        for a in faces:
            s = trace.summand(a)
            current = method.net_current(a)
            covector = oriented_current_covector(current)
            assert isinstance(covector, Covector) and covector.space == s.dual(), (label, a)
            x = rng.standard_normal(s.shape)
            leakage = current.codomain.integral.evaluate(current.codomain.member(np.asarray(current.apply(x))))
            scale = float(np.abs(np.asarray(covector.values)).ravel() @ np.abs(x).ravel())  # the sum of the absolute terms
            assert abs(covector.evaluate(s.member(x)) - leakage) <= 64 * np.finfo(float).eps * scale, (label, a)
            agreed += 1
            for b in faces:
                if b != a and trace.summand(b).shape == s.shape:
                    other = trace.summand(b).member(rng.standard_normal(s.shape))  # built outside the block: only the evaluation may refuse
                    with pytest.raises(ValueError):
                        covector.evaluate(other)
                    refused += 1
    assert agreed >= 40 and refused >= 100, (agreed, refused)


def test_a_space_is_read_through_the_door_s_operator_by_one_parse() -> None:
    """D6: ``bound_ends(N)`` of the door's operator is the face's own pair of spaces (the summand, and its current tier), on k of k cell-average faces; the covector's values are the bytes of ``N``'s Euclidean transpose on the codomain integral; a spaceless operator is refused with a fragment of the message."""
    from orpheus.numerics.elementary_operators import DiagonalOperator
    from orpheus.numerics.operator import bound_ends
    from orpheus.numerics.trace import oriented_current_covector

    read = 0
    for label, build in population._builders().items():
        problem = build()
        method, trace = problem.method_space, problem.angular_trace
        for face in trace.summand_labels:
            if "moments" in trace.summand(face).labels:
                continue
            current = method.net_current(face)
            domain, codomain = bound_ends(current)
            if not (domain == trace.summand(face) and codomain == method.current(face)):
                raise AssertionError((label, face))
            by_hand = np.asarray(current.apply_transpose(np.asarray(codomain.integral.values)))  # type: ignore[attr-defined]
            if np.asarray(oriented_current_covector(current).values).tobytes() != by_hand.tobytes():
                raise AssertionError((label, face))
            read += 1
    assert read >= 40, read
    with pytest.raises(ValueError, match="is unbound"):
        bound_ends(DiagonalOperator(np.ones(3), shape=(3,), spans=(0,)))


_FRAGMENT = "transverse face-moment tail"


def test_the_face_moment_refusal_has_a_witness_on_both_paths() -> None:
    """D5: on a face with a moments tail the door (the leakage's one call, pinned by row C6) and the gauge's balance weights (the covector path) both raise ``NotImplementedError`` carrying the fragment ``transverse face-moment tail``."""
    from orpheus.sn.operators.loss_kernel_gauge import _balance_weights
    from orpheus.transport.spatial.linear_discontinuous import LinearDiscontinuous
    from tests.gates.cross_method.w1 import _trace_gate_fixtures as g
    from orpheus.sn.mesh.method_space import SNMethodSpace
    from tests.gates.sn.operators import test_loss_kernel_gauge as gauge_rows

    mesh, q = g.cart2d(), g.rule("level_symmetric(4)")
    faces, ld = g.build_trace(mesh, q, "LD")
    with pytest.raises(NotImplementedError, match=_FRAGMENT):
        SNMethodSpace(mesh, q, faces, g.scheme("LD")).net_current(faces[0].key)
    with pytest.raises(NotImplementedError, match=_FRAGMENT):
        _balance_weights(gauge_rows._mesh((3, 4), [(gauge_rows._R, gauge_rows._R)] * 2, scheme=LinearDiscontinuous()))
