r"""The doors of the closed sum answer for both arms, and the full field's bulk is a tensor space by type (N07 spec 6.8 "The doors", 7.8; rulings R1, R2, R16, R19).

Four witnesses, each a test of a function that exists at the base tip, each with a ``DirectSumSpace`` receiver:

* door 7, ``moment_head_axis(<sum>)``: refuses with a ``TypeError`` naming "is not a moment head"; the positive leg reads the layout of a harmonic head;
* door 8, ``is_radial_interior`` (the one door law's leg walk, ``carries``): a primal sum whose summands are tensor spaces with the asked factor labels reads ``True``; a nested sum, a tensor space, a sum with other labels and a dual sum read ``False``;
* door 9, ``is_angular_trace``: the sum of the trace of a quadrature (summands keyed by a face) reads ``True``; a bulk sum (summands keyed by no face), a nested sum and a tensor space read ``False``;
* ``bulk_and_trace``: a ``(bulk, trace)`` sum whose bulk summand is itself a direct sum is refused with a ``TypeError`` that names ``owner`` and says the bulk must be a tensor space (the interior of a full field is a tensor space by type, read once at this door); a tensor bulk is returned, and a sum with other labels keeps its older refusal.

The refusal's witness hands the full field to ``bulk_and_trace`` itself and not to ``interior_space_of`` of the transport layer: this file lives under ``tests/gates/numerics/`` and
the layer gate of the tests reads an import of ``orpheus.transport`` there as a violation. ``interior_space_of`` calls ``bulk_and_trace(space, owner=...)`` and returns its first element.

Readings at the base tip ``ac3536408``: the three answerers read their answers (they pin the present behaviour the unit must keep; GREEN today by design, each with its mutation below);
the ``bulk_and_trace`` refusal reads RED (the function returns the sum's bulk unchecked) until commit 3 of 6.8, where its last row turns green and the file joins ``gates.yml``.
Mutations: delete the refusal in ``bulk_and_trace`` in an in-memory copy (the refusal row reads red); make ``carries`` or ``is_angular_trace`` return a constant
(the ``True`` leg or the ``False`` leg reads red); make ``moment_head_axis`` accept a sum (door 7 reads red). Exact on any host.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pytest

from tests.gates.numerics.w1 import _tensor_probe as tp
from orpheus.geometry.face import Face
from tests.gates.cross_method.w1._trace_gate_fixtures import hand_orbit_space

pytestmark = pytest.mark.foundation

HERE = "tests/gates/numerics/w1/test_doors_answer_for_both_arms.py"


def _require(cond: object, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def two_bulk_summands() -> tuple[Any, Any]:
    r"""Two tensor spaces ``<angular, energy, spatial>`` with the same labels and different angular forms (a bulk, not a trace: the angular axis has no face axis)."""
    return tp.triple_space(), tp.triple_space((0.4, 1.1, 0.7, 1.6))


def bulk_sum() -> Any:
    from orpheus.numerics.direct_sum import DirectSumSpace

    a, b = two_bulk_summands()
    return DirectSumSpace.of_pairs((("s0", a), ("s1", b)))


def nested_sum() -> Any:
    from orpheus.numerics.direct_sum import DirectSumSpace

    a, _ = two_bulk_summands()
    return DirectSumSpace.of_pairs((("p", bulk_sum()), ("q", a)))


def face_trace() -> Any:
    r"""The angular trace of a product quadrature over one face of three cells: a sum whose summand has an angular axis with a face axis."""
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.numerics.trace import FaceSpec, trace_space
    from tests.gates.cross_method.w1 import _trace_gate_fixtures as g

    positions = np.zeros((3, 2))
    positions[:, 1] = np.arange(3)
    return trace_space((FaceSpec(Face(0, -1), (3,), np.ones(3), positions, space=hand_orbit_space(np.asarray(positions).shape[1])),), Quadrature.product(n_mu=4, n_phi=4), g.hand_energy_factor(2))


def harmonic_head(order: int) -> Any:
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.basis.spherical_harmonic_basis import SphericalHarmonicBasis
    from orpheus.numerics.factor import Kind
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.space import TensorSpace
    from tests.gates.numerics._declared_support import whole_on_mod_kernel

    return TensorSpace.of_axes(whole_on_mod_kernel(Axis.of_basis(SphericalHarmonicBasis(L=order)), Kind.MEASURE, VarianceChart.DENSITY))


def test_the_fixtures_are_what_the_rows_say() -> None:
    from orpheus.numerics.direct_sum import DirectSumSpace
    from orpheus.numerics.space import TensorSpace

    a, b = two_bulk_summands()
    _require(isinstance(a, TensorSpace) and isinstance(b, TensorSpace) and a != b, "the two bulk summands are not two distinct tensor spaces")
    _require(a.labels == b.labels == ("angular", "energy", "spatial"), f"the bulk summands carry the labels {a.labels}, {b.labels}")
    for sp in (bulk_sum(), nested_sum(), face_trace()):
        _require(isinstance(sp, DirectSumSpace), f"a fixture is a {type(sp).__name__}, a direct sum expected")
    _require(not isinstance(dict(bulk_sum().summands)["s0"], DirectSumSpace) and isinstance(dict(nested_sum().summands)["p"], DirectSumSpace), "the nested sum does not nest")


@pytest.mark.rests_on(HERE + "::test_the_fixtures_are_what_the_rows_say")
def test_door_7_a_moment_head_is_read_and_a_sum_is_refused() -> None:
    from orpheus.numerics.coefficient_layout import HarmonicLayout
    from orpheus.numerics.spaces.moment_head import moment_head_axis

    _require(moment_head_axis(harmonic_head(2)).layout == HarmonicLayout(2), "the positive leg: a harmonic head does not read its layout")
    for refused in (bulk_sum(), nested_sum()):
        with pytest.raises(TypeError, match="is not a moment head"):
            moment_head_axis(refused, owner="witness")
    with pytest.raises(TypeError, match="witness: "):
        moment_head_axis(bulk_sum(), owner="witness")


@pytest.mark.rests_on(HERE + "::test_the_fixtures_are_what_the_rows_say")
def test_door_8_a_summand_walk_answers_false_on_a_nested_sum() -> None:
    from orpheus.numerics.trace import carries

    labels = ("angular", "energy", "spatial")
    a, _ = two_bulk_summands()

    def has(asked):
        return lambda _key, summand: summand.labels == asked

    _require(carries(bulk_sum(), has(labels)) is True, "the True leg: a primal sum of tensor spaces with the asked labels")
    _require(carries(bulk_sum(), has(("energy", "cells"))) is False, "a sum with other labels reads True")
    _require(carries(nested_sum(), has(labels)) is False, "a nested sum reads True (its first summand is a sum, not a tensor space)")
    _require(carries(a, has(labels)) is False, "a tensor space (not a sum) reads True")
    _require(carries(bulk_sum().dual(), has(labels)) is False, "a dual sum reads True (the law asks the space to be primal)")


@pytest.mark.rests_on(HERE + "::test_the_fixtures_are_what_the_rows_say")
def test_door_9_an_angular_trace_is_a_sum_of_face_summands_only() -> None:
    from orpheus.numerics.trace import is_angular_trace

    a, _ = two_bulk_summands()
    _require(is_angular_trace(face_trace()) is True, "the True leg: the trace of a quadrature is not read as an angular trace")
    _require(is_angular_trace(bulk_sum()) is False, "a bulk sum (summands keyed by no face) reads as an angular trace")
    _require(is_angular_trace(nested_sum()) is False, "a nested sum reads as an angular trace")
    _require(is_angular_trace(a) is False, "a tensor space reads as an angular trace")


@pytest.mark.rests_on(HERE + "::test_the_fixtures_are_what_the_rows_say")
def test_bulk_and_trace_returns_a_tensor_bulk_and_keeps_its_label_refusal() -> None:
    from orpheus.numerics.direct_sum import BULK, TRACE, DirectSumSpace, bulk_and_trace

    a, b = two_bulk_summands()
    full = DirectSumSpace.of_pairs(((BULK, a), (TRACE, b)))
    bulk, trace = bulk_and_trace(full, owner="witness")
    _require(bulk is a and trace is b, "a (bulk, trace) sum with a tensor bulk does not return its two summands")
    other = DirectSumSpace.of_pairs((("x", a), ("y", b)))
    with pytest.raises(TypeError, match="witness needs a composite DirectSumSpace labelled"):
        bulk_and_trace(other, owner="witness")


@pytest.mark.rests_on(HERE + "::test_bulk_and_trace_returns_a_tensor_bulk_and_keeps_its_label_refusal")
def test_bulk_and_trace_refuses_a_bulk_that_is_a_sum() -> None:
    from orpheus.numerics.direct_sum import BULK, TRACE, DirectSumSpace, bulk_and_trace

    a, _ = two_bulk_summands()
    full = DirectSumSpace.of_pairs(((BULK, bulk_sum()), (TRACE, a)))
    with pytest.raises(TypeError, match="needs the bulk summand of the full field to be a tensor space") as caught:
        bulk_and_trace(full, owner="witness-owner")
    _require("witness-owner" in str(caught.value), f"the refusal does not name owner: {caught.value}")
    nested = DirectSumSpace.of_pairs(((BULK, nested_sum()), (TRACE, a)))
    with pytest.raises(TypeError, match="needs the bulk summand of the full field to be a tensor space"):
        bulk_and_trace(nested, owner="witness-owner")
