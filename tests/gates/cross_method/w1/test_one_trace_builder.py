r"""G06b: one builder, plain direct sums, no legacy class (N06, spec 7.7 row G06b).

``ast`` over ``orpheus/`` (derivations excluded): 0 ``ClassDef`` named for the six deleted classes; ``trace_space`` and ``hemispheric_trace`` both call ``_face_summand`` and return plain
``DirectSumSpace``s (the type of the value is ``DirectSumSpace`` exactly); ``FUNCTION_SPACE_ARMS`` holds no ``"N06"`` entry. Positive control: the walk finds ``DirectSumSpace`` and
``TensorSpace``. First red on the base: 6 of 6 ``ClassDef``s present and 6 ``"N06"`` entries. The class and allow-list rows land with the deletion (step (4)); the builder rows at step (2).
Mutation: define a subclass of ``DirectSumSpace`` in ``numerics/trace.py`` AND return it from ``trace_space``; this gate's exact-type row and G04c (the allow-list gate at N06) redden.
"""

from __future__ import annotations

import ast
from pathlib import Path

import pytest

from tests.gates.cross_method.w1 import _fixtures as fx, _trace_gate_fixtures as g

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_snapshot_harness.py")]

ROOT = Path(__file__).resolve().parents[4] / "orpheus"
RETIRED = ("AngularTraceSpace", "AngularFaceTraceSpace", "ScalarTraceSpace", "_RadialCharacteristicSubSpace", "RadialCharacteristicInteriorSpace", "RadialCharacteristicBoundarySpace")


def _class_names() -> set[str]:
    names: set[str] = set()
    for path in ROOT.rglob("*.py"):
        if "derivations" in path.relative_to(ROOT).parts:
            continue
        names |= {n.name for n in ast.walk(ast.parse(path.read_text())) if isinstance(n, ast.ClassDef)}
    return names


def test_the_walk_finds_the_classes_it_must_find() -> None:
    found = _class_names()
    if not {"DirectSumSpace", "TensorSpace"} <= found:
        pytest.fail("the positive control of the class walk failed: it does not find DirectSumSpace and TensorSpace")


@pytest.mark.xfail(strict=True, reason="the six classes are deleted at step (4) of N06")
def test_none_of_the_six_trace_and_radial_classes_is_defined() -> None:
    present = sorted(set(RETIRED) & _class_names())
    if present:
        pytest.fail(f"{len(present)} of 6 retired classes are still defined: {present}")


@pytest.mark.xfail(strict=True, reason="FUNCTION_SPACE_ARMS loses its six N06 entries at step (4) of N06")
def test_the_allow_list_holds_no_n06_entry() -> None:
    from orpheus.numerics.space import FUNCTION_SPACE_ARMS

    held = [k for k, v in dict(FUNCTION_SPACE_ARMS).items() if "N06" in str(v)] if hasattr(FUNCTION_SPACE_ARMS, "items") else [a for a in FUNCTION_SPACE_ARMS if "N06" in str(a)]
    if held:
        pytest.fail(f"FUNCTION_SPACE_ARMS holds {len(held)} N06 entries: {held}")


def test_the_two_builders_call_the_one_face_summand_and_return_plain_sums() -> None:
    from orpheus.numerics import trace as trace_module
    from orpheus.numerics.direct_sum import DirectSumSpace

    source = ast.parse(Path(trace_module.__file__).read_text())
    for name in ("trace_space", "hemispheric_trace"):
        fn = next(n for n in source.body if isinstance(n, ast.FunctionDef) and n.name == name)
        calls = {c.func.id for c in ast.walk(fn) if isinstance(c, ast.Call) and isinstance(c.func, ast.Name)}
        if "_face_summand" not in calls:
            pytest.fail(f"{name} does not call _face_summand")
    problem, _ = fx.sn_problem("slab", 2)
    for mesh, q in ((problem, problem.quad), (g.cart2d(), g.rule("product(4,4)"))):
        _, trace = g.build_trace(mesh, q)
        if type(trace) is not DirectSumSpace:
            pytest.fail(f"trace_space returns {type(trace).__name__}, not DirectSumSpace exactly")
    mesh, _solver, _ = fx.diffusion_problem(2)
    from orpheus.transport.phase_spaces import trace_faces

    hemi = trace_module.hemispheric_trace(tuple(trace_faces(mesh)), g.energy_factor(mesh))
    if type(hemi) is not DirectSumSpace:
        pytest.fail(f"hemispheric_trace returns {type(hemi).__name__}, not DirectSumSpace exactly")
