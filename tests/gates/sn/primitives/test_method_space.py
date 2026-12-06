r"""Tests for :class:`~orpheus.sn.mesh.method_space.SNMethodSpace` (N06, ruling W46).

The method space has ONE field, the boundary trace. Its quadrature and the half-range of each face are derived from the trace (from each
summand's angular origin and the sign of its label), so a holder of a half-range of the wrong sign, of another face, a missing one, a face set
that differs from the trace's or a rule that differs from the trace's has no spelling: there is no argument to pass. It holds no mesh: the face a
realization acts on is the ``FaceSite`` the realizer receives beside the space.

These tests pin:

* the field set is exactly ``(trace,)`` and the constructor's signature has no other parameter, so a re-added field or a re-added half-range argument reddens
  (the lost gate of the retired trace class, qa-A F1: a half-range of the wrong sign was spellable at the holder in both modes);
* the derived half-range of every face is the strict sign of the cosine on the face's own axis, with the face's own sign, written out from the quadrature's raw
  cosines and a literal axis and sign table (no ``face_normal`` and no ``half_range`` on the oracle side), on 3 rules and 6 faces;
* the two faces of one axis are unequal spaces in the mesh-less helper, and a restriction refuses the other face's summand (the witness of the helper's side-carrying atoms);
* the trace is required, the holder compares and hashes by the trace's content, and its face keys are the trace's labels;
* every door answers a face that is not in the trace with the one ``KeyError`` sentence (qa-A A6);
* the parse of the trace in ``__post_init__`` (a raw-constructor misuse check under ``__debug__``, ``SCOPE-BOUNDARY[guard]``): a trace whose summand's angular
  axis weights a cosine on another axis than its label's, a trace of two rules and a trace of another family are refused WITHOUT ``-O`` (a child process), and the same
  constructions are accepted under ``-O`` (the control row), where the derivation reads the labels and the origins as they stand.
"""
from __future__ import annotations

import dataclasses
import inspect
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from orpheus.numerics.quadrature import Quadrature
from orpheus.sn.mesh.method_space import SNMethodSpace
from tests.gates.sn._test_helpers import face_trace, method_space_over


pytestmark = pytest.mark.l0

_ROOT = Path(__file__).resolve().parents[4]

#: The axis and the sign of the outward normal of each face, written out (a literal table, not ``face_normal``).
_AXIS_AND_SIGN = {"xmin": ("mu_x", -1), "xmax": ("mu_x", +1), "ymin": ("mu_y", -1), "ymax": ("mu_y", +1), "zmin": ("mu_z", -1), "zmax": ("mu_z", +1)}


def _trace(quad, faces=("xmin", "xmax")):
    return face_trace(quad, faces)


def test_the_field_set_is_the_trace_alone_and_the_constructor_takes_no_other_argument():
    """One field, ``trace``; the half-ranges, the quadrature and the faces are derived, so there is no argument to pass them by."""
    assert [f.name for f in dataclasses.fields(SNMethodSpace)] == ["trace"]
    assert list(inspect.signature(SNMethodSpace).parameters) == ["trace"]
    for retired in ("minimal", "for_face", "inflow_indices_for_face", "face", "mesh", "faces", "half_ranges"):
        assert not hasattr(SNMethodSpace, retired), retired
    quad = Quadrature.gauss_legendre(4)
    for extra in ("half_ranges", "faces", "quadrature"):
        with pytest.raises(TypeError):
            SNMethodSpace(_trace(quad), **{extra: ()})


def test_the_trace_is_required():
    """A trace-less space is unspellable: the realizers read every half-space off the ladder."""
    with pytest.raises(TypeError):
        SNMethodSpace()


def test_the_space_derives_its_quadrature_and_its_keys_from_the_trace_it_was_given():
    """Positive control: the held trace is the one given, its rule is the one the trace samples and a face's inflow is the written-out incoming half-space."""
    quad = Quadrature.lebedev(17)
    trace = _trace(quad, ("xmin", "xmax", "ymin", "ymax"))
    space = method_space_over(quad, trace)
    assert space.trace is trace and space.quadrature is quad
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
    space = method_space_over(quad, _trace(quad, keys))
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
    trace = _trace(quad)
    space = method_space_over(quad, trace)
    assert trace.summand("xmin") != trace.summand("xmax")
    assert TraceRestrictionOperator.onto(space.inflow("xmax"), trace.summand("xmax")) is not None
    with pytest.raises(ValueError, match="it belongs to another face or was cut from another axis"):
        TraceRestrictionOperator.onto(space.inflow("xmax"), trace.summand("xmin"))


def test_two_holders_over_equal_traces_are_equal_and_hash_equal_and_another_face_set_is_not():
    """A holder is its trace: two over equal content compare and hash equal, one over another face set does not."""
    quad = Quadrature.lebedev(17)
    four = method_space_over(quad, _trace(quad, ("xmin", "xmax", "ymin", "ymax")))
    assert four.half_range("ymax") != four.half_range("ymin")
    assert four == method_space_over(quad, _trace(quad, ("xmin", "xmax", "ymin", "ymax")))
    assert hash(four) == hash(method_space_over(quad, _trace(quad, ("xmin", "xmax", "ymin", "ymax"))))
    assert four != method_space_over(quad, _trace(quad))


def test_every_door_answers_an_unknown_face_with_the_one_key_error_sentence():
    """``half_range``, the four tiers, the net current, the restriction and the record of the cut: the same sentence naming the traced faces (qa-A A6: ``full`` and ``current`` read the summand's own message before)."""
    space = method_space_over(Quadrature.lebedev(17), _trace(Quadrature.lebedev(17), ("xmin", "xmax", "ymin", "ymax")))
    doors = {
        "half_range": lambda: space.half_range("zmax"), "full": lambda: space.full("zmax"), "outflow": lambda: space.outflow("zmax"),
        "inflow": lambda: space.inflow("zmax"), "current": lambda: space.current("zmax"), "net_current": lambda: space.net_current("zmax"),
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
    space = method_space_over(quad, _trace(quad))
    for good in ("outflow", "inflow"):
        assert space.kept("xmin", good).indices is not None and space.restriction("xmin", good) is not None
    with pytest.raises(AssertionError):
        space.kept("xmin", tier)
    with pytest.raises(AssertionError):
        space.restriction("xmin", tier)


_PARSE_CODE = """
import numpy as np, orpheus
print("file " + orpheus.__file__)
from orpheus.numerics.direct_sum import DirectSumSpace
from orpheus.numerics.quadrature import Quadrature
from orpheus.numerics.trace import trace_space
from orpheus.sn.mesh.method_space import SNMethodSpace
from tests.gates.sn._test_helpers import face_trace, point_faces, plain_energy_factor

quad = Quadrature.lebedev(17)
honest = face_trace(quad, ("xmin", "xmax", "ymin"))
x_summand = honest.summand("xmin")
relabelled = DirectSumSpace.of_pairs((("ymin", x_summand),))
two_rules = DirectSumSpace.of_pairs((("xmin", honest.summand("xmin")), ("xmax", face_trace(Quadrature.lebedev(13), ("xmax",)).summand("xmax"))))
plain = DirectSumSpace.of_pairs((("a", x_summand.without_axis("angular")), ("b", x_summand.without_axis("angular"))))
cases = {"honest": honest, "label_on_another_axis": relabelled, "two_rules": two_rules, "another_family": plain}
for name, trace in cases.items():
    try:
        SNMethodSpace(trace)
        print(name + " accepted")
    except (TypeError, ValueError) as error:
        print(name + " refused: " + str(error)[:160].replace(chr(10), " "))
    except Exception as error:
        print(name + " accepted-then-failed: " + type(error).__name__)
"""


def _parse(*flags: str) -> dict[str, str]:
    env = {k: v for k, v in os.environ.items() if k != "PYTHONOPTIMIZE"}
    env["PYTHONPATH"] = os.pathsep.join([str(_ROOT), *([env["PYTHONPATH"]] if env.get("PYTHONPATH") else [])])
    r = subprocess.run([sys.executable, *flags, "-c", _PARSE_CODE], env=env, cwd=_ROOT, capture_output=True, text=True, timeout=180)
    if r.returncode != 0:
        pytest.fail(f"the subprocess ({flags}) exited {r.returncode}: {r.stderr[-400:]}")
    lines = r.stdout.strip().splitlines()
    if not lines or Path(lines[0].split(" ", 1)[1]).resolve() != (_ROOT / "orpheus" / "__init__.py").resolve():
        pytest.fail(f"the child did not import the checkout: {lines[:1]}")
    return dict(line.split(" ", 1) for line in lines[1:])


def test_the_parse_refuses_a_label_on_another_axis_two_rules_and_another_family_without_O():
    """Without ``-O`` (a child process): the honest trace is accepted (positive control) and the three misuses are refused, each with its own sentence."""
    got = _parse()
    assert got["honest"] == "accepted", got
    assert got["label_on_another_axis"].startswith("refused") and "lies on axis" in got["label_on_another_axis"], got
    assert got["two_rules"].startswith("refused") and "one rule" in got["two_rules"], got
    assert got["another_family"].startswith("refused") and "angular boundary trace" in got["another_family"], got


def test_the_control_sees_the_misuses_accepted_under_O():
    """Under ``-O`` the parse is stripped: the same constructions are accepted (the parse is a ``__debug__`` check; the guarantee is the derivation), and the honest one still is."""
    got = _parse("-O")
    assert got["honest"] == "accepted", got
    for name in ("label_on_another_axis", "two_rules"):
        assert got[name] == "accepted", got
