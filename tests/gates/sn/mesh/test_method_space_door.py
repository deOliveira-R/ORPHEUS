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
