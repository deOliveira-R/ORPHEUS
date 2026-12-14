r"""N12 (#794), the axis stores the generator's own object and no reader reaches a rule's weights through a counting axis: G9 and G10 (spec 7.12-c, Q14, Q15).

G9: an axis born of a rule stores that rule (``axis.formed is q``), the frame is cached on that object (``for_space`` twice returns one frame whose measure is ``q``), and a completion stores a NEW measure over the same points (the
index set is the rule's ``is``), on ones, with its own frame. G10: a REACHABILITY walk (dataclass fields, tuples and dicts, properties not followed) from a completed axis reaches no array byte-equal to the rule's weights; the
positive control in the same row is that the uncompleted axis reaches them on 61 of 61 rules; and the index sets ``Points`` and ``Coefficients`` have no field that holds a weight, a form, a Gram, a measure, an exactness claim or an
invariance group.

G10 is a GUARD, green at the base on the completed axes (the base completion forgets everything, so no path exists); its evidence of teeth is its mutation: the completion built as ``FormedIndexSet(index_set, form)`` plus the
old measure kept in a field (a wrapper ``Recounted``) reads red on 60 of 60 rules (``gauss_legendre(2)``'s weights are ones, so its walk compares nothing: excluded, stated).
"""

from __future__ import annotations

import dataclasses
from typing import Any

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _axis_form_population as pop
from tests.gates.cross_method.w1 import _n12_population as pop12

pytestmark = pytest.mark.foundation

N_RULES = 61
FIELDS_THAT_HOLD_A_CLAIM = ("weights", "form", "gram", "measure", "exactness", "invariance_group")
L = 2


def _fail(lines: list[str]) -> None:
    if lines:
        pytest.fail("\n".join(lines))


def reachable_arrays(root: Any) -> list[np.ndarray]:
    """Every array reached from ``root`` through dataclass fields, tuples, lists and dicts (properties and ``__dict__`` caches are not followed)."""
    seen: set[int] = set()
    stack = [root]
    arrays: list[np.ndarray] = []
    while stack:
        obj = stack.pop()
        if id(obj) in seen:
            continue
        seen.add(id(obj))
        if isinstance(obj, np.ndarray):
            arrays.append(obj)
        elif dataclasses.is_dataclass(obj) and not isinstance(obj, type):
            stack.extend(getattr(obj, f.name, None) for f in dataclasses.fields(obj))
        elif isinstance(obj, (tuple, list, frozenset)):
            stack.extend(obj)
        elif isinstance(obj, dict):
            stack.extend(obj.values())
    return arrays


def reaches(root: Any, weights: np.ndarray) -> bool:
    w = np.ascontiguousarray(weights, dtype=float)
    return any(a.dtype == w.dtype and a.shape == w.shape and np.ascontiguousarray(a).tobytes() == w.tobytes() for a in reachable_arrays(root))


def _compares_something(weights: Any) -> bool:
    """A rule whose weights are all ones is byte-equal to the counting form: the walk would compare the completion with itself."""
    return not bool(np.all(np.asarray(weights) == 1.0))


def test_the_axis_holds_the_quadratures_own_object() -> None:
    """G9. For each of the 61 rules: ``axis.formed is q``; ``HarmonicFrame.for_space(V)`` twice returns one frame (``is``) and ``frame.measure is q``; on the counting axis ``axis.formed.index_set is q.index_set`` and
    ``axis.formed is not q``, its form is ones, and ``for_space(V.counting())`` is a distinct frame whose measure weights are ones; a basis head's stored object is a ``FormedIndexSet`` whose index set is a ``Coefficients``."""
    from orpheus.numerics.axis import Axis
    from orpheus.transport.frames.harmonic_frame import HarmonicFrame

    problems: list[str] = []
    n = no_formed = frame_not_q = frame_not_one = 0
    no_points = counting_is_q = counting_form = counting_frame = 0
    for name, build in pop._rules():
        q = build()
        axis = Axis.of_quadrature(q)
        V = pop12.one_axis_space(axis)
        n += 1
        no_formed += getattr(axis, "formed", None) is not q
        first = HarmonicFrame.for_space(V, L)
        frame_not_one += HarmonicFrame.for_space(V, L) is not first
        frame_not_q += first.measure is not q
        counted = V.counting()
        counted_axis = counted.axis("angular")
        try:
            no_points += counted_axis.formed.index_set is not q.index_set
            counting_is_q += counted_axis.formed is q
            counting_form += not bool(np.all(np.asarray(counted_axis.form.weights) == 1.0))
        except AttributeError:
            no_points += 1
            counting_is_q += 1
            counting_form += 1
        try:
            other = HarmonicFrame.for_space(counted, L)
            counting_frame += other is first or not bool(np.all(np.asarray(other.measure.weights) == 1.0))
        except (TypeError, ValueError):
            counting_frame += 1
    if n != N_RULES:
        problems.append(f"the population holds {n} rules, expected {N_RULES}")
    if no_formed:
        problems.append(f"{no_formed} of {n} rules: axis.formed is not the rule's own object")
    if frame_not_one:
        problems.append(f"{frame_not_one} of {n} rules: for_space twice returned two frames")
    if frame_not_q:
        problems.append(f"{frame_not_q} of {n} rules: frame.measure is not the rule's own object")
    if no_points or counting_is_q:
        problems.append(f"counting axis: {no_points} of {n} do not keep the rule's index set object, {counting_is_q} keep the rule itself")
    if counting_form:
        problems.append(f"counting axis: {counting_form} of {n} do not carry the ones form")
    if counting_frame:
        problems.append(f"counting axis: {counting_frame} of {n} have no distinct frame on ones")
    from orpheus.numerics.basis.interval_legendre_basis import IntervalLegendreBasis

    head = Axis.of_basis(IntervalLegendreBasis(3))
    try:
        from orpheus.numerics.axis import Coefficients
        from orpheus.numerics.measure import FormedIndexSet

        if type(head.formed) is not FormedIndexSet or not isinstance(head.formed.index_set, Coefficients):
            problems.append(f"a basis head stores {type(head.formed).__name__} over {type(head.formed.index_set).__name__}")
    except (ImportError, AttributeError) as error:
        problems.append(f"the basis head's stored object cannot be read: {type(error).__name__}: {error}")
    _fail(problems)


def test_no_attribute_path_from_a_counting_axis_reaches_the_rules_weights() -> None:
    """G10. A reachability walk from each completed axis of the 25 angular sums (their 74 legs) and from the 61 rules' counting axes reaches no array byte-equal to the rule's weights (or, on a face leg, to the leg's own face
    form); the positive control in the same row: the uncompleted axis reaches them on 61 of 61 rules; and ``Points`` and ``Coefficients`` have no field named ``weights``, ``form``, ``gram``, ``measure``,
    ``exactness`` or ``invariance_group``."""
    from orpheus.numerics.axis import Axis

    problems: list[str] = []
    control = leaking = compared = 0
    for name, build in pop._rules():
        q = build()
        axis = Axis.of_quadrature(q)
        control += reaches(axis, q.weights)
        if not _compares_something(q.weights):
            continue
        compared += 1
        leaking += reaches(pop12.one_axis_space(axis).counting().axis("angular"), q.weights)
    if control != N_RULES:
        problems.append(f"the positive control reads {control} of {N_RULES}: the walk cannot reach a rule's weights through the uncompleted axis, so a zero is no evidence")
    if leaking:
        problems.append(f"{leaking} of {compared} counting axes reach their rule's weights")
    legs = leaking_legs = 0
    for sum_name, label, summand in pop12.angular_legs():
        a = summand.axis("angular")
        rule_weights = pop12.leg_rule(sum_name).weights
        completed = summand.counting().axis("angular")
        legs += 1
        for w in (rule_weights, a.form.weights):
            if _compares_something(w):
                leaking_legs += reaches(completed, w)
    if leaking_legs:
        problems.append(f"{leaking_legs} reads over {legs} completed face legs reach a weight vector")
    try:
        from orpheus.numerics.axis import Coefficients
        from orpheus.numerics.measure import Points

        for cls in (Points, Coefficients):
            held = sorted(set(FIELDS_THAT_HOLD_A_CLAIM) & {f.name for f in dataclasses.fields(cls)})
            if held:
                problems.append(f"{cls.__name__} has the fields {held}")
    except ImportError as error:
        problems.append(f"the index-set classes do not exist: {error}")
    _fail(problems)
