r"""N12 (#794), G17 (Q16): the SN method space mints its trace; a foreign rule is unspellable.

``SNMethodSpace`` is posed on the problem's own four inputs, ``(mesh, quadrature, faces, scheme)``, and its ``trace`` is derived from them by the one builder, never a field: a trace of another rule than the problem's cannot be passed.

First red at the base: ``SNMethodSpace`` has the one field ``trace``, ``SNMethodSpace(trace)`` constructs, and a method space on the trace of another rule than the problem's constructs (``lebedev(17)`` beside ``product(4,4)``,
``scratch/ontology/w1/open/794/m4_p6_base_reds.py``). Mutation: the trace taken as a field again reds the fields clause.
"""

from __future__ import annotations

import dataclasses

import pytest

from tests.gates.cross_method.w1 import _n12_population as pop12

pytestmark = pytest.mark.foundation

FIELDS = ["mesh", "quadrature", "faces", "scheme"]


def test_the_method_space_mints_its_trace() -> None:
    """``dataclasses.fields(SNMethodSpace)`` are ``mesh, quadrature, faces, scheme`` (no ``trace``); ``SNMethodSpace(trace)`` and a call with a ``trace=`` keyword are ``TypeError``s; over the 74 legs of the 25 sums,
    ``ms.trace.summand(k).axis("angular").formed.index_set is ms.quadrature.index_set`` (the points are the problem's own object); ``SNProblem.method_space.trace`` is the trace the problem reads."""
    from orpheus.sn.mesh.method_space import SNMethodSpace

    problems: list[str] = []
    fields = [f.name for f in dataclasses.fields(SNMethodSpace)]
    if fields != FIELDS:
        problems.append(f"the fields of SNMethodSpace are {fields}, expected {FIELDS}")
    legs = bad_points = bad_trace = 0
    trace_of_problem = None
    for name, problem in pop12.angular_problems().items():
        ms = problem.method_space
        trace_of_problem = problem.angular_trace
        bad_trace += ms.trace is not trace_of_problem
        for key, summand in ms.trace.summands:
            legs += 1
            try:
                bad_points += summand.axis("angular").formed.index_set is not ms.quadrature.index_set
            except AttributeError:
                bad_points += 1
    if legs != 74:
        problems.append(f"the population holds {legs} legs, expected 74")
    if bad_points:
        problems.append(f"{bad_points} of {legs} legs: the angular axis's points are not the method space's own quadrature's index set")
    if bad_trace:
        problems.append(f"{bad_trace} of 25 problems: method_space.trace is not the trace the problem reads")
    for label, call in (("SNMethodSpace(trace)", lambda: SNMethodSpace(trace_of_problem)), ("SNMethodSpace(trace=trace)", lambda: SNMethodSpace(trace=trace_of_problem))):
        try:
            call()
            problems.append(f"{label} constructs; expected TypeError")
        except TypeError:
            pass
    if problems:
        pytest.fail("\n".join(problems))


def test_the_inputs_are_parsed_and_a_rule_foreign_to_its_mesh_is_refused_at_construction() -> None:
    """Q38 (qa m9, elegance C4): ``SNMethodSpace(None, None, None, None)`` is a ``TypeError`` at construction (it constructed and failed at the first read of ``.trace`` with an ``AttributeError``); the method space of a problem
    over a rule of another size than the problem's (``GL(8)`` beside the problem's 4 ordinates) is a ``ValueError`` at construction (it constructed and minted a consistent trace of 8 ordinates beside the problem's 4); the
    trace is minted in the constructor (a method space holds it before any read); and ``SNProblem.__init__`` forces nothing by a bare expression statement."""
    import ast
    from pathlib import Path

    from orpheus.numerics.quadrature import Quadrature
    from orpheus.sn.mesh.method_space import SNMethodSpace

    problem = next(iter(pop12.angular_problems().values()))
    problems = []
    try:
        SNMethodSpace(None, None, None, None)  # type: ignore[arg-type]
        problems.append("SNMethodSpace(None, None, None, None) constructs")
    except TypeError:
        pass
    other = Quadrature.gauss_legendre(8 if problem.quad.n_ordinates != 8 else 4)
    try:
        SNMethodSpace(problem, other, problem.faces, problem.scheme)
        problems.append(f"a method space of a rule of {other.n_ordinates} ordinates over a problem of {problem.quad.n_ordinates} constructs")
    except ValueError as error:
        if "foreign" not in str(error):
            problems.append(f"the refusal does not say the rule is foreign to its mesh: {error}")
    # a foreign rule of the SAME ordinate count (the problem's points under other weights): refused by content, not by size
    import numpy as np

    from orpheus.numerics.metric import DiagonalMetric

    twin = Quadrature(index_set=problem.quad.index_set, form=DiagonalMetric(np.asarray(problem.quad.weights, dtype=float) * 0.9))
    try:
        SNMethodSpace(problem, twin, problem.faces, problem.scheme)
        problems.append("a method space of the problem's own points under other weights (same ordinate count) constructs")
    except ValueError as error:
        if "foreign" not in str(error):
            problems.append(f"the same-count refusal does not say the rule is foreign to its mesh: {error}")
    held = SNMethodSpace(problem, problem.quad, problem.faces, problem.scheme)
    if "_trace" not in vars(held):
        problems.append("the trace is not minted by the constructor")
    source = (Path(__file__).resolve().parents[4] / "orpheus" / "sn" / "problem.py").read_text()
    bare = [n.lineno for n in ast.walk(ast.parse(source)) if isinstance(n, ast.Expr) and isinstance(n.value, ast.Attribute)]
    if bare:
        problems.append(f"sn/problem.py has bare attribute statements at lines {bare}")
    if problems:
        pytest.fail("\n".join(problems))
