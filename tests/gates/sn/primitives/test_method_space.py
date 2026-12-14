r"""Tests for :class:`~orpheus.sn.mesh.method_space.SNMethodSpace` (N06, ruling W46; re-posed at N12 C2 of #794, ruling Q16).

The method space has FOUR fields, the inputs of the trace: ``mesh``, ``quadrature``, ``faces``, ``scheme``. It mints its own trace
(:attr:`~orpheus.sn.mesh.method_space.SNMethodSpace.trace`), so a rule foreign to the trace, a trace of another face list and a half-range of the wrong sign,
of another face or a missing one have no spelling: there is no argument to pass. The half-range of each face is derived from the rule and the sign of the face's
key. The face a realization acts on is the ``FaceSite`` the realizer receives beside the space.

These tests pin:

* the field set is exactly ``(mesh, quadrature, faces, scheme)`` and the constructor's signature has no other parameter, so a re-added trace or half-range argument reddens;
* the derived half-range of every face is the strict sign of the cosine on the face's own axis, with the face's own sign, written out from the quadrature's raw
  cosines and a literal axis and sign table (no ``face_normal`` and no ``half_range`` on the oracle side), on 3 rules and 6 faces;
* the two faces of one axis are unequal spaces in the mesh-less helper, and a restriction refuses the other face's summand (the witness of the helper's side-carrying atoms);
* a method space without its four inputs is a ``TypeError``, its face keys are the trace's labels, and its trace is built once;
* every door answers a face that is not in the trace with the one ``KeyError`` sentence (qa-A A6).

Retired with the ``SCOPE-BOUNDARY[guard]`` block of ``__post_init__`` (a trace whose angular axis weights a cosine on another axis than its label's, a trace of two
rules, a trace of another family: each is now unspellable, because the trace is not an argument) are the child-process rows that refused them.
"""
from __future__ import annotations

import dataclasses
import inspect

import numpy as np
import pytest

from orpheus.numerics.quadrature import Quadrature
from orpheus.sn.mesh.method_space import SNMethodSpace
from tests.gates.sn._test_helpers import face_method_space


pytestmark = pytest.mark.l0

#: The axis and the sign of the outward normal of each face, written out (a literal table, not ``face_normal``).
_AXIS_AND_SIGN = {"xmin": ("mu_x", -1), "xmax": ("mu_x", +1), "ymin": ("mu_y", -1), "ymax": ("mu_y", +1), "zmin": ("mu_z", -1), "zmax": ("mu_z", +1)}


def _space(quad, faces=("xmin", "xmax")):
    return face_method_space(quad, faces)


def test_the_field_set_is_the_four_inputs_and_the_constructor_takes_no_other_argument():
    """Four fields, ``mesh, quadrature, faces, scheme``; the trace and the half-ranges are derived, so there is no argument to pass them by."""
    assert [f.name for f in dataclasses.fields(SNMethodSpace)] == ["mesh", "quadrature", "faces", "scheme"]
    assert list(inspect.signature(SNMethodSpace).parameters) == ["mesh", "quadrature", "faces", "scheme"]
    for retired in ("minimal", "for_face", "inflow_indices_for_face", "face", "half_ranges"):
        assert not hasattr(SNMethodSpace, retired), retired
    held = _space(Quadrature.gauss_legendre(4))
    inputs = (held.mesh, held.quadrature, held.faces, held.scheme)
    for extra in ("trace", "half_ranges"):
        with pytest.raises(TypeError):
            SNMethodSpace(*inputs, **{extra: ()})
    with pytest.raises(TypeError):
        SNMethodSpace(held.trace)


def test_the_four_inputs_are_required():
    """A method space without its four inputs is unspellable: the realizers read every half-space off the trace the space mints."""
    with pytest.raises(TypeError):
        SNMethodSpace()
    held = _space(Quadrature.gauss_legendre(4))
    for k in range(4):
        with pytest.raises(TypeError):
            SNMethodSpace(*(x for i, x in enumerate((held.mesh, held.quadrature, held.faces, held.scheme)) if i != k))


def test_the_space_mints_its_trace_once_over_the_rule_it_was_given():
    """Positive control: the trace is minted once, over the rule given (the angular axis of every summand stores the rule's own points), and a face's inflow is the written-out incoming half-space."""
    quad = Quadrature.lebedev(17)
    space = _space(quad, ("xmin", "xmax", "ymin", "ymax"))
    assert space.trace is space.trace and space.quadrature is quad
    for key in space.trace.summand_labels:
        assert space.trace.summand(key).axis("angular").formed.index_set is quad.index_set
    assert space.trace.summand_labels == ("xmin", "xmax", "ymin", "ymax")
    np.testing.assert_array_equal(space.half_range("xmin").inflow.array(), np.flatnonzero(quad.mu_x > 0.0))
    np.testing.assert_array_equal(space.half_range("ymax").inflow.array(), np.flatnonzero(quad.mu_y < 0.0))
    np.testing.assert_array_equal(np.asarray(space.kept("xmin", "inflow").indices), np.flatnonzero(quad.mu_x > 0.0))


@pytest.mark.parametrize("make", [lambda: Quadrature.gauss_legendre(4), lambda: Quadrature.lebedev(17), lambda: Quadrature.product(4, 4)], ids=["gl4", "leb17", "prod4x4"])
def test_the_derived_half_range_is_the_strict_sign_of_the_cosine_on_the_faces_own_axis(make):
    """On each of the six faces: outflow is the set where ``sign * mu_axis > 0``, inflow where it is ``< 0`` (strict signs, the raw cosines of the rule, a literal table of axes and signs).

    The activation: the flipped sign would swap the two sets, so on every face the two sets are non-empty and disjoint (a rule whose
    cosine along the axis is not identically zero), and the expected set differs from the flipped one.
    """
    quad = make()
    keys = tuple(k for k, (axis, _) in _AXIS_AND_SIGN.items() if np.any(getattr(quad, axis) != 0.0)) if quad.mu_z is not None else ("xmin", "xmax")
    space = _space(quad, keys)
    for key in keys:
        axis, sign = _AXIS_AND_SIGN[key]
        mu = sign * np.asarray(getattr(quad, axis))
        half = space.half_range(key)
        np.testing.assert_array_equal(half.outflow.array(), np.flatnonzero(mu > 0.0), err_msg=f"{key}: outflow")
        np.testing.assert_array_equal(half.inflow.array(), np.flatnonzero(mu < 0.0), err_msg=f"{key}: inflow")
        assert half.outflow.array().size and half.inflow.array().size and not np.array_equal(half.outflow.array(), half.inflow.array())


def test_the_two_faces_of_one_axis_are_unequal_spaces_and_a_restriction_refuses_the_other_faces_summand():
    """The mesh-less helper's faces carry their side in the atoms of their face-spatial axis (``point_faces``), so the ``xmin`` and the ``xmax`` summands of ``face_trace`` are unequal spaces,
    though their angular axes are equal, and ``TraceRestrictionOperator.onto`` refuses the ``xmax`` inflow view against the ``xmin`` summand.

    The positive control: against its own summand the same view is accepted. The activation: with the atoms of both faces at zeros (the helper before ``627c97128``) the two summands compare
    equal and the refusal does not fire.
    """
    from orpheus.numerics.elementary_operators import TraceRestrictionOperator

    quad = Quadrature.gauss_legendre(4)
    space = _space(quad)
    trace = space.trace
    assert trace.summand("xmin") != trace.summand("xmax")
    assert TraceRestrictionOperator.onto(space.inflow("xmax"), trace.summand("xmax")) is not None
    with pytest.raises(ValueError, match="it belongs to another face or was cut from another axis"):
        TraceRestrictionOperator.onto(space.inflow("xmax"), trace.summand("xmin"))


def test_the_half_ranges_of_the_two_faces_of_an_axis_differ():
    """The two faces of ``x`` cut the ordinates the other way round: the half-range is the face's own, read from its key."""
    four = _space(Quadrature.lebedev(17), ("xmin", "xmax", "ymin", "ymax"))
    assert four.half_range("ymax") != four.half_range("ymin")
    assert four.half_range("xmax").outflow == four.half_range("xmin").inflow


def test_every_door_answers_an_unknown_face_with_the_one_key_error_sentence():
    """``half_range``, the four tiers, the restriction and the record of the cut: the same sentence naming the traced faces (qa-A A6: ``full`` and ``current`` read the summand's own message before)."""
    space = _space(Quadrature.lebedev(17), ("xmin", "xmax", "ymin", "ymax"))
    doors = {
        "half_range": lambda: space.half_range("zmax"), "full": lambda: space.full("zmax"), "outflow": lambda: space.outflow("zmax"),
        "inflow": lambda: space.inflow("zmax"), "current": lambda: space.current("zmax"),
        "restriction": lambda: space.restriction("zmax", "inflow"), "kept": lambda: space.kept("zmax", "inflow"),
    }
    for name, call in doors.items():
        with pytest.raises(KeyError, match=r"Unknown face 'zmax': the traced faces are \['xmin', 'xmax', 'ymin', 'ymax'\]"):
            call()
        assert name


@pytest.mark.parametrize("tier", ["full", "current", "net_current", ""])
def test_the_tier_dispatch_is_closed_on_the_two_half_tiers(tier):
    """``kept`` and ``restriction`` are defined on the two half tiers; any other tier reaches ``typing.assert_never`` (an ``AssertionError`` that ``-O`` does not strip), and not the
    ``UnboundLocalError`` (``kept``) or ``KeyError`` (``restriction``) that the open dispatch gave. The positive control: both half tiers answer."""
    quad = Quadrature.lebedev(17)
    space = _space(quad)
    for good in ("outflow", "inflow"):
        assert space.kept("xmin", good).indices is not None and space.restriction("xmin", good) is not None
    with pytest.raises(AssertionError):
        space.kept("xmin", tier)
    with pytest.raises(AssertionError):
        space.restriction("xmin", tier)
