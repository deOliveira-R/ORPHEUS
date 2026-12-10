r"""N10c amendment, rows D1 to D3: the pair (summand, half-range) of a face is made in one place, ``SNMethodSpace`` (R30, R31, R32).

D1 (``ast`` census over ``orpheus/``): the functions of ``numerics/trace.py`` that take a half-range (``net_current``, ``outflow``, ``inflow``, ``cell_average_net_current``, ``face_current_covector``) are called
with a half-range argument only inside ``sn/mesh/method_space.py``; the constant ``HEMISPHERIC_HALF_RANGE`` (the scalar trace's two-point range, no face) is not a face's half-range and is not counted. The census has a planted positive control.
D2: the doors are keyed by the face alone, they are the numerics functions read on the face's own pair (bytes), and no public door of ``orpheus/sn`` takes a half-range.
D3 (``ast``): ``require_cell_average_face`` is called at one site of ``orpheus/`` (R31).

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
_FUNCTIONS = frozenset({"net_current", "outflow", "inflow", "cell_average_net_current", "face_current_covector"})
_HOME = "orpheus/sn/mesh/method_space.py"
_DEFINING = "orpheus/numerics/trace.py"


def _half_argument_calls(text: str) -> list[int]:
    """The line of every call of one of the functions with a face's half-range argument: a second positional (third for the two that lead with the face key) or a ``half``/``half_range`` keyword, not the constant."""
    out = []
    for node in ast.walk(ast.parse(text)):
        if not isinstance(node, ast.Call):
            continue
        name = node.func.id if isinstance(node.func, ast.Name) else None  # the functions are imported by name; a method of another object (``period.inflow``) is not one of them
        if name not in _FUNCTIONS:
            continue
        lead = 2 if name in {"cell_average_net_current", "face_current_covector"} else 1
        args = list(node.args[lead:]) + [kw.value for kw in node.keywords if kw.arg in {"half", "half_range"}]
        if any(ast.unparse(arg) != "HEMISPHERIC_HALF_RANGE" for arg in args):
            out.append(node.lineno)
    return out


def _census() -> dict[str, list[int]]:
    sites: dict[str, list[int]] = {}
    for path in sorted((_REPO / "orpheus").rglob("*.py")):
        rel = path.relative_to(_REPO).as_posix()
        if rel == _DEFINING:
            continue
        lines = _half_argument_calls(path.read_text())
        if lines:
            sites[rel] = lines
    return sites


def test_the_census_finds_a_planted_pair() -> None:
    """Positive control: a call with a face's half-range is found, the scalar trace's constant is not."""
    assert _half_argument_calls("net_current(summand, method.half_range(face))\n") == [1]
    assert _half_argument_calls("face_current_covector(face, summand, half)\n") == [1]
    assert _half_argument_calls("net_current(summand, HEMISPHERIC_HALF_RANGE)\n") == []
    assert _half_argument_calls("outflow(summand, half=h)\n") == [1]
    assert _half_argument_calls("period.inflow(depth, outflow, arriving)\n") == []


def test_a_face_pair_is_made_only_by_the_method_space() -> None:
    """D1: k of N sites of ``orpheus/`` carry a face's half-range to a trace function, and all of them are in ``method_space.py``."""
    sites = _census()
    total = sum(len(v) for v in sites.values())
    assert set(sites) == {_HOME}, f"{total} site(s), {sum(len(v) for k, v in sites.items() if k != _HOME)} outside {_HOME}: {sites}"
    assert total >= 4, f"census vacuous: {total} sites"


def test_the_doors_are_keyed_by_the_face_alone_and_are_the_face_s_own_pair() -> None:
    """D2: ``net_current(key)`` and ``current_covector(key)`` take the key only, and read the numerics functions on the face's own summand and half-range (bytes: one body)."""
    for name in ("net_current", "current_covector"):
        assert list(inspect.signature(getattr(SNMethodSpace, name)).parameters) == ["self", "key"], name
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
            covector = trace_module.face_current_covector(face, summand, method.half_range(face))
            assert np.asarray(getattr(method.current_covector(face), "values", method.current_covector(face))).tobytes() == np.asarray(getattr(covector, "values", covector)).tobytes(), (label, face)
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


def test_the_covector_is_typed_and_refuses_another_face_s_block() -> None:
    """D4 (R32): ``current_covector(face)`` is a ``Covector`` on the face's own dual space, equal in value to the leakage's evaluation, and it refuses an equal-shape member of another face."""
    from orpheus.numerics.space import Covector

    rng = np.random.default_rng(1)
    agreed = refused = 0
    for label, build in population._builders().items():
        problem = build()
        method, trace = problem.method_space, problem.angular_trace
        faces = [f for f in trace.summand_labels if "moments" not in trace.summand(f).labels]
        for a in faces:
            s = trace.summand(a)
            covector = method.current_covector(a)
            assert isinstance(covector, Covector) and covector.space == s.dual(), (label, a)
            x = rng.standard_normal(s.shape)
            current = method.net_current(a)
            leakage = current.codomain.integral.evaluate(current.codomain.member(np.asarray(current.apply(x))))
            scale = float(np.abs(np.asarray(covector.values)).ravel() @ np.abs(x).ravel())  # the sum of the absolute terms
            assert abs(covector.evaluate(s.member(x)) - leakage) <= 64 * np.finfo(float).eps * scale, (label, a)
            agreed += 1
            for b in faces:
                if b != a and trace.summand(b).shape == s.shape:
                    with pytest.raises(Exception):
                        covector.evaluate(trace.summand(b).member(rng.standard_normal(s.shape)))
                    refused += 1
    assert agreed >= 40 and refused >= 100, (agreed, refused)
