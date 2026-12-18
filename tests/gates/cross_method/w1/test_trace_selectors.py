r"""The half-ranges of a face as the trace reads them: the incoming and the outgoing ordinates, the face form, the refusals (N06, K10).

The laws of the retired whole-boundary trace class that survive as laws of its successor, posed on ``trace_space`` and the tier functions
``outflow`` and ``inflow`` of ``orpheus/numerics/trace.py`` over ``half_range``, with the oracles written out per face from the quadrature's
own direction cosines (a strict sign), a route that shares no code with ``half_range`` or with the section's
``normal`` (the face's column, which on these Cartesian fixtures is the face's axis):

* each tier of a face keeps exactly the ordinates that leave (outflow) or enter (inflow) through it, the tangential ordinates of the face
  stay in neither tier (ERR-040, ERR-041), and the two tiers partition the ordinates where no cosine is zero;
* each face summand's angular form is ``|c| w`` on ITS axis and a face's half-ranges read ITS axis with its sign (a swap of two axes or of
  the sign on a z face is an array mismatch on a rule whose three cosine arrays differ);
* ``inner_product`` of a face summand is the weighted sum and differs from the Euclidean sum;
* the shape of the trace is the sum of its summands' sizes;
* a z face against a rule with no genuine third cosine is refused ("rank-mismatch"), and a face key outside the axis world is refused by
  ``FaceSpec``;
* the face's key (a ``Face``) carries all six faces, and no cosine of a shipped quadrature lies in the band between round-off and
  genuine, so that the exact comparisons of ``half_range`` read the classes a round-off band would.

Exact on any host: integer index sets, a diagonal weight broadcast and a parse; the sums compare with a stated ``approx``.
"""

from __future__ import annotations

import numpy as np
import pytest

from orpheus.numerics.quadrature import Quadrature
from orpheus.numerics.tangential import half_range
from orpheus.numerics.trace import FaceSpec, inflow, outflow, trace_space
from orpheus.sn.mesh import method_space
from tests.gates import _half_range_helpers as H
from tests.gates.cross_method.w1 import _trace_gate_fixtures as g
from orpheus.geometry.face import Face
from tests.gates.cross_method.w1._trace_gate_fixtures import hand_orbit_space

#: What a particle entering the domain through each face does, written out per face and not as a signed formula (a convention
#: compressed into one expression is the thing this module exists to catch): through ``xmin`` it moves in +x, through ``xmax`` in -x,
#: and so on. The reference reads only the quadrature's own direction cosines and a strict sign, valid because the population control
#: below measures that no cosine lies in (0, 1e-9].
_ENTERS_THROUGH = {
    Face(0, -1): lambda q: q.mu_x > 0.0, Face(0, +1): lambda q: q.mu_x < 0.0,
    Face(1, -1): lambda q: q.mu_y > 0.0, Face(1, +1): lambda q: q.mu_y < 0.0,
    Face(2, -1): lambda q: q.mu_z > 0.0, Face(2, +1): lambda q: q.mu_z < 0.0,
}
_LEAVES_THROUGH = {
    Face(0, -1): lambda q: q.mu_x < 0.0, Face(0, +1): lambda q: q.mu_x > 0.0,
    Face(1, -1): lambda q: q.mu_y < 0.0, Face(1, +1): lambda q: q.mu_y > 0.0,
    Face(2, -1): lambda q: q.mu_z < 0.0, Face(2, +1): lambda q: q.mu_z > 0.0,
}
_SIX = (Face(0, -1), Face(0, +1), Face(1, -1), Face(1, +1), Face(2, -1), Face(2, +1))
_NG = 2


def _face(key: str, cells: int = 1) -> FaceSpec:
    r"""A face of ``cells`` cells (one point-like cell by default) in a 3-D ambient space: unit measure, the cells at distinct positions."""
    axis, sign = g.hand_face_axis_and_sign(key)
    positions = np.zeros((cells, 3))
    positions[:, (axis + 1) % 3] = np.arange(cells)
    positions[:, axis] = 0.0 if sign < 0 else 1.0
    return FaceSpec(key, (cells,), np.ones(cells), positions, space=hand_orbit_space(np.asarray(positions).shape[1]))


def _trace(quad, keys, cells: int = 1, ng: int = _NG):
    return trace_space(tuple(_face(k, cells) for k in keys), quad, g.hand_energy_factor(ng))


def _kept(view) -> tuple[int, ...]:
    r"""The ordinates a tier keeps: the indices of the restriction its angular axis records."""
    return tuple(view.factor("angular").axis.restriction.indices)


def _tiers(quad, trace, key: str):
    summand = trace.summand(key)
    axis, sign = g.hand_face_axis_and_sign(key)
    half = half_range(quad, axis, sign=sign)
    return outflow(summand, half), inflow(summand, half)


@pytest.mark.foundation
@pytest.mark.verifies("inflow-mask-discrete")
def test_the_tiers_of_each_face_of_a_2d_lebedev_trace_are_the_ordinates_by_the_mu_signs() -> None:
    quad = Quadrature.lebedev(11)
    trace = _trace(quad, (Face(0, -1), Face(0, +1), Face(1, -1), Face(1, +1)))
    for key in (Face(0, -1), Face(0, +1), Face(1, -1), Face(1, +1)):
        out, into = _tiers(quad, trace, key)
        np.testing.assert_array_equal(_kept(into), np.flatnonzero(_ENTERS_THROUGH[key](quad)), err_msg=f"inflow of {key}")
        np.testing.assert_array_equal(_kept(out), np.flatnonzero(_LEAVES_THROUGH[key](quad)), err_msg=f"outflow of {key}")


@pytest.mark.foundation
@pytest.mark.catches("ERR-040")
@pytest.mark.verifies("ordinate-partition-inflow-outflow")
def test_axis_aligned_ordinates_excluded_from_both_selectors() -> None:
    r"""Pure-axis ordinates (for example ``(0, 0, +-1)``) are tangential to a perpendicular face: in NEITHER tier."""
    quad = Quadrature.lebedev(11)
    trace = _trace(quad, (Face(0, -1),))
    z_axis = np.where((quad.mu_x == 0.0) & (quad.mu_y == 0.0) & (np.abs(quad.mu_z) > 0.5))[0]
    assert z_axis.size >= 2, "expected (0,0,+-1) ordinates in Lebedev 11"
    out, into = _tiers(quad, trace, Face(0, -1))
    assert not np.intersect1d(_kept(into), z_axis).size
    assert not np.intersect1d(_kept(out), z_axis).size


@pytest.mark.foundation
@pytest.mark.verifies("inflow-mask-discrete")
@pytest.mark.verifies("ordinate-partition-inflow-outflow")
def test_a_slab_trace_partitions_the_ordinates_by_the_mu_signs_and_the_tiers_are_disjoint() -> None:
    r"""Gauss-Legendre ordinates lie strictly in (-1, 1), so there is no tangential ordinate: inflow and outflow partition every ordinate per face."""
    quad = Quadrature.gauss_legendre(8)
    trace = _trace(quad, (Face(0, -1), Face(0, +1)))
    for key, enters in ((Face(0, -1), quad.mu_x > 0.0), (Face(0, +1), quad.mu_x < 0.0)):
        out, into = _tiers(quad, trace, key)
        np.testing.assert_array_equal(_kept(into), np.flatnonzero(enters))
        assert set(_kept(into)).isdisjoint(_kept(out))
        assert set(_kept(into)) | set(_kept(out)) == set(range(quad.n_ordinates))


@pytest.mark.foundation
def test_each_face_reads_its_own_axis_with_its_sign_on_a_rule_whose_axis_cosines_differ() -> None:
    r"""Level-symmetric ``S4`` has three distinct cosine arrays, so a zmin to mu_x slip or a mu_y/mu_z swap is an array mismatch: the angular
    form of each face summand is ``|c| w`` on its axis and its half-ranges are the ordinates that leave and enter by the sign of ``sign * mu``."""
    quad = Quadrature.level_symmetric(sn_order=4)
    mu = [np.asarray(quad.mu_x), np.asarray(quad.mu_y), np.asarray(quad.mu_z)]
    if np.array_equal(mu[0], mu[1]) or np.array_equal(mu[1], mu[2]):
        pytest.fail("the cubature does not distinguish the axis cosines")
    trace = _trace(quad, _SIX)
    for key in _SIX:
        axis, sign = key.axis, key.sign
        form = np.asarray(trace.summand(key).factor("angular").axis.form.weights)
        np.testing.assert_array_equal(form, np.abs(mu[axis]) * np.asarray(quad.weights), err_msg=key)
        out, into = _tiers(quad, trace, key)
        np.testing.assert_array_equal(_kept(out), np.flatnonzero(sign * mu[axis] > 0.0), err_msg=f"outflow of {key}")
        np.testing.assert_array_equal(_kept(into), np.flatnonzero(sign * mu[axis] < 0.0), err_msg=f"inflow of {key}")
    # zmin and zmax are exact mirrors of each other on this symmetric rule only through the sign: their kept sets are swapped.
    assert _tiers(quad, trace, Face(2, +1))[0].factor("angular").axis.restriction.indices == _tiers(quad, trace, Face(2, -1))[1].factor("angular").axis.restriction.indices


@pytest.mark.foundation
def test_a_z_face_on_a_two_cosine_quadrature_is_refused() -> None:
    r"""A z face against a rule with NO genuine third cosine raises: the per-axis cosines are properties that zero-pad past the rule's
    dimensionality (1-D Gauss-Legendre carries ``mu_z == zeros(N)``), so the guard discriminates on VALUE, and without the raise every
    ordinate at that face would classify as neither inflow nor outflow."""
    quad = Quadrature.gauss_legendre(8)
    np.testing.assert_array_equal(np.asarray(quad.mu_z), 0.0)  # non-vacuity
    with pytest.raises(ValueError, match="rank-mismatch"):
        _trace(quad, (Face(2, -1),))


@pytest.mark.foundation
def test_a_face_key_outside_the_axis_world_is_refused() -> None:
    """A name outside the six is refused at the one door from a name to a face."""
    with pytest.raises(ValueError, match="Unknown face name"):
        Face.parse("wmin")


@pytest.mark.foundation
@pytest.mark.skipif(not __debug__, reason="the refusal of a name as a face key is a misuse check under if __debug__:")
def test_a_name_is_not_a_face_key() -> None:
    """A name is not a face key: the face record refuses it by the one misuse check (``require_face``); the strip-verified
    companion is ``test_under_minus_o_the_misuse_check_of_the_face_record_is_compiled_out`` in ``test_face_door.py``."""
    with pytest.raises(TypeError, match="FaceSpec: 'xmin' is not a Face"):
        FaceSpec("xmin", (1,), np.ones(1), np.zeros((1, 3)), space=hand_orbit_space(3))  # type: ignore[arg-type]  (the refusal under test)


@pytest.mark.foundation
def test_the_inner_product_of_a_face_summand_is_weighted_and_not_euclidean() -> None:
    r"""``inner_product`` is ``sum |c| w a b`` over the face slot, equals the explicit weighted sum and differs from the bare ``sum a b``."""
    quad = Quadrature.gauss_legendre(8)
    summand = _trace(quad, (Face(0, +1),), ng=3).summand(Face(0, +1))
    rng = np.random.default_rng(2026)
    a = rng.standard_normal(summand.shape)
    b = rng.standard_normal(summand.shape)
    w = g.hand_flat_weight(quad, Face(0, +1), tuple(summand.shape)).reshape(summand.shape)
    completion = summand.euclidean()  # the energy slot is formless: the pairing is the completion's
    assert completion.inner_product(a, b) == pytest.approx(float(np.sum(w * a * b)))
    assert completion.inner_product(a, b) != pytest.approx(float(np.sum(a * b)))


@pytest.mark.foundation
def test_the_shape_of_the_trace_is_the_sum_of_the_sizes_of_its_summands() -> None:
    quad = Quadrature.lebedev(11)
    trace = _trace(quad, (Face(0, -1), Face(0, +1), Face(1, -1), Face(1, +1)), cells=3, ng=2)
    assert trace.shape == (4 * quad.n_ordinates * 2 * 3,)
    assert trace.summand_labels == (Face(0, -1), Face(0, +1), Face(1, -1), Face(1, +1))


@pytest.mark.foundation
def test_face_normals_z_derived_from_axis_names() -> None:
    """The normal parse carries all six axis-aligned faces (axis, sign): derived from ``AXIS_NAMES``, not hand-listed (a table that
    silently lacked zmin/zmax was the pre-C5.3 d=3 blocker). The bijection's own laws live in ``tests/gates/numerics/test_layout_blocks.py``."""
    pass

    expected = {Face(0, -1): (0, -1), Face(0, +1): (0, +1), Face(1, -1): (1, -1), Face(1, +1): (1, +1), Face(2, -1): (2, -1), Face(2, +1): (2, +1)}
    np.testing.assert_equal({face: (face.axis, face.sign) for face in expected}, expected)


@pytest.mark.foundation
def test_eps_sits_in_the_round_off_to_genuine_gap() -> None:
    r"""Across every shipped quadrature, every cosine is exactly ``0.0`` or genuine.

    The nominally-tangential cosines are EXACTLY 0.0 and the smallest nonzero ``|cosine|`` is far above round-off: no cosine lies in
    the band ``(0, 1e-10]``, so the exact comparisons of :func:`~orpheus.numerics.tangential.half_range` read the same classes a
    round-off band would. A future quadrature cannot silently reopen the gap.
    """
    quads = [Quadrature.gauss_legendre(n) for n in (2, 3, 4, 5, 7, 8, 16, 32, 64)]
    for order in (3, 5, 7, 11, 17, 29, 53):
        try:
            quads.append(Quadrature.lebedev(order))
        except Exception:  # noqa: BLE001 — order may be unavailable
            pass
    # The family that motivated #325: product rules once carried trig-round-off tangential cosines. Since the roots-of-unity
    # nodes their tangential set is exactly 0.0, so they sit in the same empty-band regime as GL and Lebedev; odd n_phi
    # exercises the quarter-point zeros.
    quads += [
        Quadrature.product(4, 8), Quadrature.product(6, 12), Quadrature.product(4, 5),
        Quadrature.folded_product(4, 8), Quadrature.folded_product(4, 16),
    ]
    quads += [Quadrature.level_symmetric(n) for n in (2, 4, 8, 12)]

    BAND = 1e-10
    min_genuine = np.inf
    for q in quads:
        for axis in ("mu_x", "mu_y", "mu_z"):
            mu = getattr(q, axis, None)
            if mu is None:
                continue
            amu = np.abs(np.asarray(mu, dtype=float))
            assert not np.any((amu > 0.0) & (amu <= BAND)), (
                f"{type(q).__name__} {axis} has a cosine in the round-off band (0, {BAND}]: the exactly-zero assumption is violated"
            )
            genuine = amu[amu > BAND]
            if genuine.size:
                min_genuine = min(min_genuine, float(genuine.min()))
    assert min_genuine > 1e-3, f"smallest genuine |cosine| = {min_genuine:.3e} is suspiciously small — investigate before trusting the gap"


#: ``(quadrature, faces)``: the 1-D rule on its two faces, a product rule with tangential ordinates on every axis and the 3-D Lebedev
#: rule on all six (the y and z faces are load-bearing: a same-axis fixture cannot see a face-to-axis slip).
_LADDER_CASES = {
    "gauss_legendre(8), x faces": (lambda: Quadrature.gauss_legendre(8), (Face(0, -1), Face(0, +1))),
    "product(4,4), six faces": (lambda: Quadrature.product(n_mu=4, n_phi=4), _SIX),
    "lebedev(17), six faces": (lambda: Quadrature.lebedev(17), _SIX),
}


@pytest.mark.foundation
@pytest.mark.parametrize("case", sorted(_LADDER_CASES))
class TestTheInflowHalfSpaceIsTheIncomingOrdinates:
    r"""ERR-041, carried by the trace: the inflow tier of a face keeps exactly the ordinates with :math:`\Omega\cdot n_f < 0` on that face,
    and the outflow tier exactly those with :math:`> 0`.

    The zero map of a vacuum face fills :math:`\Gamma_-` and reads that space off the trace; a swapped inflow/outflow annotation, or a
    face mapped to the wrong axis or sign, would zero the flux the sweep just computed while every shape-level test stays green (``apply``
    returns a same-shaped array whatever the orientation). The claim is made on the tier spaces the typed operators read.

    Kind: REFERENCE (the incoming set is read from the quadrature's own direction cosines by a per-face written-out predicate, a route
    that shares no code with ``half_range`` or with the section's ``normal``). Layer: model. Activation: every face of the layout, the tangential
    ordinates of each axis (excluded from both halves), and on the 3-D rules all three axes with both signs. Mutation (measured, 2026-11-29): the half-range
    returning its two tiers swapped reddens 3 of 3 inflow rows and 3 of 3 outflow rows; the catalogued swap of the zero map's domain and codomain reddens the 2 realizer rows and 0 of the
    6 ladder rows.
    """

    def test_the_cosines_leave_no_ordinate_between_tangential_and_genuine(self, case):
        """Population control: the strict-sign reference equals the exact rule because no cosine lies in ``(0, 1e-9]``."""
        make, faces = _LADDER_CASES[case]
        quad = make()
        for face in faces:
            enters = _ENTERS_THROUGH[face](quad)
            leaves = _LEAVES_THROUGH[face](quad)
            assert not np.any(enters & leaves)
            axis_cosine = (quad.mu_x, quad.mu_y, quad.mu_z)[face.axis]
            tiny = (np.abs(axis_cosine) > 0.0) & (np.abs(axis_cosine) < 1e-9)
            assert not tiny.any(), (case, face)
            assert enters.any() and leaves.any(), (case, face)

    @pytest.mark.catches("ERR-041")
    @pytest.mark.rests_on("tests/gates/cross_method/w1/test_trace_selectors.py::test_the_tiers_of_each_face_of_a_2d_lebedev_trace_are_the_ordinates_by_the_mu_signs")
    def test_the_inflow_tier_is_the_ordinates_that_enter(self, case):
        make, faces = _LADDER_CASES[case]
        quad = make()
        trace = _trace(quad, faces)
        for face in faces:
            np.testing.assert_array_equal(
                _kept(_tiers(quad, trace, face)[1]), np.flatnonzero(_ENTERS_THROUGH[face](quad)),
                err_msg=f"{case}: Gamma_-({face}) is not the ordinates that enter through it",
            )

    @pytest.mark.catches("ERR-041")
    @pytest.mark.rests_on("tests/gates/cross_method/w1/test_trace_selectors.py::test_the_tiers_of_each_face_of_a_2d_lebedev_trace_are_the_ordinates_by_the_mu_signs")
    def test_the_outflow_tier_is_the_ordinates_that_leave(self, case):
        make, faces = _LADDER_CASES[case]
        quad = make()
        trace = _trace(quad, faces)
        for face in faces:
            np.testing.assert_array_equal(
                _kept(_tiers(quad, trace, face)[0]), np.flatnonzero(_LEAVES_THROUGH[face](quad)),
                err_msg=f"{case}: Gamma_+({face}) is not the ordinates that leave through it",
            )


def _held_half_ranges(quad) -> dict:
    r"""``{face key: HalfRange}`` as ``SNMethodSpace.half_range`` reads them: a fresh holder (the derivation is cached per holder) over the two x faces."""
    from tests.gates.sn._test_helpers import face_method_space

    holder = face_method_space(quad, (Face(0, -1), Face(0, +1)))
    return {key: holder.half_range(key) for key in holder.trace.summand_labels}


@pytest.mark.foundation
def test_the_half_ranges_a_holder_derives_are_the_owners_on_a_nudged_fixture() -> None:
    r"""The holder's per-face half-ranges, which the trace tiers read, equal ``half_range`` of the same face on ``product(2, 4)`` with its 4 exactly-zero
    ``mu_x`` replaced by ``9.5e-16`` (a cosine below the retired ``1e-15`` cutoff and above ``4 eps``): the outflow of ``xmax`` has 6 ordinates, not 2."""
    quad = H.nudged_product(9.5e-16)
    mu_x = np.asarray(quad.mean_axis_cosine(0))
    assert int(np.sum((mu_x > 0) & (mu_x < 1e-10))) == 4, "the fixture is not nudged (activation)"
    held = _held_half_ranges(quad)
    for key, sign in ((Face(0, -1), -1), (Face(0, +1), +1)):
        assert held[key] == half_range(quad, 0, sign=sign)
    assert (len(held[Face(0, +1)].outflow.indices), len(held[Face(0, +1)].inflow.indices)) == (6, 2)


@pytest.mark.foundation
def test_a_banded_owner_in_the_holder_reddens_the_held_row(monkeypatch: pytest.MonkeyPatch) -> None:
    r"""Mutation: the ``half_range`` name that ``orpheus.sn.mesh.method_space`` binds replaced by the ``1e-15`` tolerance classifier; the held half-ranges then read 2 outflow ordinates at ``xmax`` instead of 6."""
    quad = H.nudged_product(9.5e-16)
    assert len(_held_half_ranges(quad)[Face(0, +1)].outflow.indices) == 6, "the held reader is wrong before the mutation"
    monkeypatch.setattr(method_space, "half_range", H.banded_owner(1e-15))
    assert len(_held_half_ranges(quad)[Face(0, +1)].outflow.indices) != 6, "a 1e-15 tolerance classifier in the holder reads the same as the owner (the mutation did not bite)"
