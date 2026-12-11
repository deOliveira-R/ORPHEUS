r"""N10c amendment, row R35: the partition of the 345 moved keys of the composite record is asserted, class by class.

The composite record (``composite_probes/composite_probes.npz``) was re-taken when the trace form gained the face area (the commit "feat(numerics): the trace form carries the face area": 345 of its 1195 arrays moved; their values at ``bcc106ff8`` are stored in
``composite_partition/base_of_moved.npz``, which is also the moved set). A re-taken array is evidence only where a statement that does not read the tip's production holds it. Every moved key is in exactly ONE of
four classes, and the gate fails if a key is in none, if the classes do not sum to the moved set, or if a class's control does not read different:

=====================  ====  ==========================================================================================================================================================
class                  keys  statement (inputs: the raw edges and coordinate system, the quadrature, the cell volumes and the record writer's own probe vectors; no production space)
=====================  ====  ==========================================================================================================================================================
``diagonal``            120  ``metric_diagonal``, ``apply_metric.*`` and ``apply_inverse_metric.*`` (flat and carrier charts) of ``full_field_space`` (90) and the box ``system.space`` (30): ``d`` (or ``v / d``) with
                             ``d = g_bulk_measure`` then ``(|c| w) g_face_area`` per face, the dual's the reciprocal. ``4 eps`` relative: the bulk block's ``V w`` product and the coupled-space concatenation associate
                             differently from the hand's.
``statement``            93  the same ``d`` in the two-column payload charts (``full_field_space`` 36, box ``system.space`` 12: ``4 eps``), the inner products and norms (``full_field_space`` 27, box ``system.space``
                             9: ``2 (n + 2) eps sum|terms|`` for a sum in another order, ``(n + 3) eps`` relative for the norm) and the timed frames (9: ``4 eps``, ``2 (n + 2) eps sum|terms|``).
``base times area``     114  the lifted full field (30) and the curvilinear System B's diagonal-linear keys (84): ``tip / base`` is, element by element, 1 or a hand face area or its reciprocal, to ``8 eps``. THIS CLASS
                             RESTS ON THE BASE RECORD: it is a statement of the change (the base record times an independent area), not of the value; it is weaker than the two above and is stated as such.
``regression only``      18  System B's scalar reductions (``inner_product``, ``norm``) on the curvilinear fixtures: the record's own ``metric_diagonal`` there has the ray blocks' size, not the hand diagonal's, so no hand
                             statement applies, and an elementwise ratio is not a statement about a scalar reduction. Named key by key in ``composite_partition/regression_only.txt``.
total                   345  120 + 93 + 114 + 18
=====================  ====  ==========================================================================================================================================================

Controls (each class, the same statement with the counting-form diagonal, or for ``base times area`` with the ratio 1 only): holds on none of the class's keys.
Two counts this table does not carry, and why: 255 keys "with an oracle" would count 156 that compare the record with its own diagonal, and a split into 63 "scalars" and 123 "sizes differ" misnames 57 keys: 36 of the 63 are payload arrays and 21 of the 123 are box keys of equal size. No bytewise assertion crosses two library routes; the tolerances name their cause.
"""

from __future__ import annotations

from pathlib import Path

import functools

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _snapshot as snap
from tests.gates.cross_method.w1._composite_probe_population import _SECOND_SEED, _payload
from tests.gates.cross_method.w1._fixtures import sn_problem
from tests.gates.cross_method.w1._trace_gate_fixtures import hand_flat_weight
from tests.gates.sn._test_helpers import g_bulk_measure, g_face_area

pytestmark = [pytest.mark.foundation]

_HERE = Path(__file__).resolve().parent
RECORD = _HERE / "composite_probes" / "composite_probes.npz"
BASE_OF_MOVED = _HERE / "composite_partition" / "base_of_moved.npz"
REGRESSION_ONLY = _HERE / "composite_partition" / "regression_only.txt"
_EPS = float(np.finfo(float).eps)
_SCALARS = ("inner_product", "norm")


@functools.cache
def _record() -> dict[str, np.ndarray]:
    with np.load(RECORD) as stored:
        return {key: stored[key] for key in stored.files}


@functools.cache
def _base() -> dict[str, np.ndarray]:
    with np.load(BASE_OF_MOVED) as stored:
        return {key: stored[key] for key in stored.files}


def _hand(problem, with_area: bool) -> np.ndarray:
    bulk = np.broadcast_to(g_bulk_measure(problem), tuple(problem.full_field_space.summand("bulk").shape)).ravel()
    blocks = [bulk]
    for face in problem.angular_trace.layout.blocks:
        shape = tuple(problem.angular_trace.summand(face).shape)
        form = hand_flat_weight(problem.quad, face, shape).reshape(shape)
        if with_area:
            area = np.asarray(g_face_area(problem, face), dtype=float)
            form = form * area.reshape((1, 1) + area.shape if area.ndim else ())
        blocks.append(form.reshape(-1))
    return np.concatenate(blocks)


_CACHE: dict[tuple[str, int, bool], np.ndarray] = {}
_AREAS: dict[tuple[str, int], np.ndarray] = {}


def _stem(fixture: str) -> tuple[str, int]:
    stem = fixture.split(".")[0]
    return stem.split("_")[1], int(stem[-1])


def _diagonal(fixture: str, with_area: bool) -> np.ndarray:
    kind, ng = _stem(fixture)
    if (kind, ng, with_area) not in _CACHE:
        _CACHE[(kind, ng, with_area)] = _hand(sn_problem(kind, ng)[0], with_area=with_area)
    return _CACHE[(kind, ng, with_area)]


def _face_areas(fixture: str) -> np.ndarray:
    """The distinct hand face areas of the fixture's problem (raw edges and coordinate system), with 1 and the reciprocals: the candidates of the ratio statement."""
    kind, ng = _stem(fixture)
    if (kind, ng) not in _AREAS:
        problem = sn_problem(kind, ng)[0]
        areas = np.unique(np.concatenate([np.ravel(g_face_area(problem, f)) for f in problem.angular_trace.summand_labels]))
        _AREAS[(kind, ng)] = np.concatenate([[1.0], areas, 1.0 / areas])
    return _AREAS[(kind, ng)]


def _split(key: str) -> tuple[str, str, str, str]:
    """``(fixture, component, tag, verb)`` of a record key ``fixture.component::tag.verb``."""
    fixture, name = key.split("::")
    component = fixture.split(".", 1)[1]
    tag, _, verb = name.partition(".")
    return fixture, component, tag, verb


def _statement(key: str, value: np.ndarray, with_area: bool) -> str | None:
    """The class (``"diagonal"`` or ``"statement"``) of a hand statement about ``value`` that holds, ``"fails"`` if one applies and does not, ``None`` if no hand statement applies to this key.

    Every expectation is built from the hand diagonal ``d`` (``g_bulk_measure`` then ``(|c| w) g_face_area`` per face, the dual's the reciprocal) and the record writer's own probe vectors (``_probe_vector``, the
    second seed, the two-column payload): no production space is read. A statement applies only where the hand diagonal has the size of the key's space (the System B ray blocks of the curvilinear fixtures do not).
    Tolerances, each with its cause: ``4 eps`` relative elementwise where the route is ``d`` times a probe (the bulk block's ``V w`` product and the coupled-space concatenation associate differently from the hand's);
    ``2 (n + 2) eps sum|terms|`` for an inner product (a reduction in another order); ``(n + 3) eps`` relative for a norm (the same, under a square root).
    """
    fixture, component, tag, verb = _split(key)
    d = _diagonal(fixture, with_area)
    n = d.size
    dd = 1.0 / d if tag == "dual" else d
    v = snap._probe_vector(n)
    if component in ("full_field_space", "system.space"):
        own = _record()[f"{fixture}::{tag}.metric_diagonal"]
        if own.size != n:
            return None
        if verb == "metric_diagonal":
            expected, kind = dd, "diagonal"
        elif verb.startswith("apply_metric.") and not verb.endswith("payload"):
            expected, kind = dd * v, "diagonal"
        elif verb.startswith("apply_inverse_metric.") and not verb.endswith("payload"):
            expected, kind = v / dd, "diagonal"
        elif verb.endswith("payload"):
            payload = _payload(n)
            expected, kind = (dd[:, None] * payload if verb.startswith("apply_metric") else payload / dd[:, None]).ravel(), "statement"
        elif verb == "inner_product":
            y = np.random.default_rng(_SECOND_SEED).standard_normal(n)
            terms = dd * v * y
            return _close_scalar(value, float(np.sum(terms)), 2 * (n + 2) * _EPS * float(np.sum(np.abs(terms))))
        elif verb == "norm":
            root = float(np.sqrt(np.sum(d * v * v)))
            return _close_scalar(value, root, (n + 3) * _EPS * root)
        else:
            return None
    elif component == "timed_full_field":
        second = 2.0 * v[::-1]
        if key.endswith("timed.apply_metric.to_flat"):
            expected, kind = d * second, "statement"
        elif key.endswith("timed.apply_inverse_metric.to_flat"):
            expected, kind = second / d, "statement"
        elif key.endswith("timed.inner_product"):
            terms = d * second * second
            return _close_scalar(value, float(np.sum(terms)), 2 * (n + 2) * _EPS * float(np.sum(np.abs(terms))))
        else:
            return None
    else:
        return None
    if value.size != expected.size:
        return None
    return kind if np.allclose(value, expected, rtol=4 * _EPS, atol=0) else "fails"


def _close_scalar(value: np.ndarray, expected: float, bound: float) -> str:
    return "statement" if abs(float(value.reshape(-1)[0]) - expected) <= bound else "fails"


def _ratio_holds(key: str, base: np.ndarray, value: np.ndarray, candidates: np.ndarray) -> bool:
    """The change from the base array to the tip array is, element by element, 1 or a hand face area (or its reciprocal) to ``8 eps`` (a product, a quotient and the area's own rounding): a statement of the CHANGE that reads the base record."""
    b, t = base.ravel(), value.ravel()
    if b.shape != t.shape:
        return False
    nonzero = b != 0
    ratio = t[nonzero] / b[nonzero]
    nearest = np.min(np.abs(ratio[:, None] - candidates[None, :]) / candidates[None, :], axis=1)
    return bool(np.all(nearest <= 8 * _EPS) and np.all(t[~nonzero] == 0))


def _regression_only() -> dict[str, str]:
    """The named keys no statement holds, with the reason line above each group (``# reason`` lines, then keys)."""
    out: dict[str, str] = {}
    reason = ""
    for line in REGRESSION_ONLY.read_text().splitlines():
        if line.startswith("#"):
            reason = line[1:].strip()
        elif line.strip():
            out[line.strip()] = reason
    return out


def _partition(with_area: bool = True) -> dict[str, list[str]]:
    """Every moved composite key (the keys of ``base_of_moved.npz``, the 345 arrays of the record that differ between the base and the commit "feat(numerics): the trace form carries the face area") in exactly one class."""
    record, base = _record(), _base()
    classes: dict[str, list[str]] = {"diagonal": [], "statement": [], "base times area": [], "regression only": [], "unclassed": []}
    named = _regression_only()
    for key in base:
        value = record[key]
        held = _statement(key, value, with_area)
        if held in ("diagonal", "statement"):
            classes[held].append(key)
            continue
        fixture, _, _, verb = _split(key)
        if held is None and verb not in _SCALARS and key not in named and _ratio_holds(key, base[key], value, _face_areas(fixture) if with_area else np.array([1.0])):
            classes["base times area"].append(key)
        elif key in named:
            classes["regression only"].append(key)
        else:
            classes["unclassed"].append(key)
    return classes


def test_every_moved_key_is_in_exactly_one_class_and_the_classes_sum_to_the_moved_set() -> None:
    """The partition is asserted: every key of the moved set is held by a hand diagonal, a hand statement, the base value times an independent hand area, or is named as regression only; none is in no class, and the classes sum to the moved set."""
    classes = _partition()
    moved = list(_base())
    assert not classes["unclassed"], f"{len(classes['unclassed'])} moved keys are in no class: {classes['unclassed'][:5]}"
    flat = [k for members in classes.values() for k in members]
    assert sorted(flat) == sorted(moved) and len(set(flat)) == len(flat) == len(moved), (len(flat), len(moved))
    assert set(classes["regression only"]) == set(_regression_only()), "a named regression-only key is held by a statement, or a key is named that is not moved"
    for name in ("diagonal", "statement", "base times area", "regression only"):
        assert classes[name], name
    sizes = {name: len(members) for name, members in classes.items()}
    assert sizes == {"diagonal": 120, "statement": 93, "base times area": 114, "regression only": 18, "unclassed": 0}, sizes  # the table of this file's docstring: a key that moves between two classes reddens here


@pytest.mark.parametrize("name", ["diagonal", "statement", "base times area"])
def test_the_control_without_the_area_holds_none_of_the_class(name: str) -> None:
    """Control: the same statement with the counting-form diagonal (no area; for the ratio class, the ratio 1 only) holds on none of the keys of the class: the oracle can fail on every one."""
    classes, counting = _partition(), _partition(with_area=False)
    members = set(classes[name])
    assert members
    assert not members & set(counting[name]), sorted(members & set(counting[name]))[:5]


def test_the_hand_diagonal_also_holds_the_unmoved_keys_it_reaches() -> None:
    """The metric keys of the unmoved layouts (slab, area 1) read the same hand diagonal: 4 eps, so the statement is not specific to the moved keys."""
    record, base = _record(), set(_base())
    held = 0
    for key in record:
        fixture, component, _, _ = _split(key) if "::" in key else (None, None, None, None)
        if fixture is None or not fixture.startswith("sn_") or component not in {"full_field_space", "system.space"} or key in base:
            continue
        if _statement(key, record[key], True) == "diagonal":
            held += 1
        else:
            assert _statement(key, record[key], True) in (None, "statement"), key
    assert held > 0
