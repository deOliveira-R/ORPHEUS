r"""G06b: one builder, plain direct sums (N06, spec 7.7 row G06b).

``trace_space`` and ``hemispheric_trace`` both call ``_face_summand`` and return plain ``DirectSumSpace``s (the type of the value is ``DirectSumSpace`` exactly). The absence of the six deleted
classes is asserted once, by ``tests/gates/numerics/w1/test_retired_space_classes.py`` (G07a), and the closure of ``FunctionSpace`` by ``test_closed_on_two_arms.py`` (G07b). First red on the base: the builder rows at step (2).
Mutation: return a subclass of ``DirectSumSpace`` from ``trace_space``; this gate's exact-type row reddens, and G07b refuses the subclass at its definition.
"""

from __future__ import annotations

import ast
from pathlib import Path

import pytest

from tests.gates.cross_method.w1 import _fixtures as fx, _trace_gate_fixtures as g

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_snapshot_harness.py")]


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
