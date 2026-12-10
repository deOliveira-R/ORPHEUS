r"""G06d: the face is in the content of the face-spatial axis, and the pairing of a measure with an axis has one law (N06, spec 7.7 row G06d; D1 and its second ruling).

The spaces of two different faces are different spaces on all four tiers (full, outflow, inflow, current): on cart2d (``product(4,4)``), the harness slab, the harness 2-D box and the 3-D
box of ``test_keff_estimator_gate.py``. On the slab ``outflow(xmin) != inflow(xmax)`` while their angular FACTORS are equal. ``E(g) @ C(f)`` (the production ``PartialCurrentOperator`` and
``IsotropicEmissionOperator``) is refused for every ordered pair of distinct faces and ``E(f) @ C(f)`` composes; the legitimate cross-face map composes. A transposed slot (the summand
ordered ``<angular, spatial, energy>``) changes the trace's identity (#684). The same atoms of a rank-2 face listed in Fortran order mint an unequal axis. The two faces of ``hemispheric_trace``
of the diffusion slab (equal areas) are unequal. The rank-0 face-spatial axis is minted through ``FromMeasure.form_over(shape)`` (form shape ``()``, weight 1.0).

First reds on the base: the rank-0 row (step (1), behavioural) is ``ValueError: axis form must live over exactly the axis shape: weights shape (1,) != axis shape ()`` at ``axis.py:583``;
every other row (step (2)) is import only (``numerics.trace``), with the behavioural red that on the generic ``Declared`` spatial factor the full and current tiers of ``xmin`` and ``xmax`` compare
equal and the cross-face chain composes. Mutations: build the spatial factor as a generic ``Declared`` ``"spatial"`` axis (reds the tier, chain and diffusion rows); order the summand
``<angular, spatial, energy>`` (reds the transposed-slot row alone, the byte arms cannot see it); list the atoms in Fortran order (reds the order row); remove the reshape from
``FromMeasure.form_over`` (reds the rank-0 row). Exact on any host (equality of constructed spaces and composition refusals).
"""

from __future__ import annotations

import itertools

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _fixtures as fx, _trace_gate_fixtures as g
from tests.gates.sn._test_helpers import g_face_area

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_snapshot_harness.py")]

def test_the_rank_0_face_spatial_axis_is_minted_through_form_over() -> None:
    from orpheus.geometry.manifold import RealSpace
    from orpheus.numerics.axis import Axis, FromMeasure
    from orpheus.numerics.measure import DiscreteMeasure

    origin = FromMeasure(DiscreteMeasure(nodes=np.array([[0.3]]), weights=np.ones(1), support=RealSpace(1)))
    axis = Axis("spatial", (), origin=origin)
    weights = np.asarray(axis.form.weights)
    if weights.shape != () or float(weights) != 1.0:
        pytest.fail(f"the rank-0 axis form is {weights.shape} {weights}, expected () and 1.0")
    if np.asarray(origin.form_over(()).weights).shape != ():
        pytest.fail("FromMeasure.form_over(()) does not return a form of shape ()")


def _populations():
    slab, _ = fx.sn_problem("slab", 2)
    box, _ = fx.sn_problem("box", 2)
    return {"cart2d": (g.cart2d(), g.rule("product(4,4)")), "slab": (slab, slab.quad), "box2d": (box, box.quad), "box3d": (g.box3d_problem(), None)}


def _tiers(trace, q, face):
    from orpheus.numerics.trace import current, full, inflow, outflow

    summand = trace.summand(face.key)
    half = g.half_of(q, face)
    return {"full": full(summand), "outflow": outflow(summand, half), "inflow": inflow(summand, half), "current": current(summand)}


@pytest.mark.parametrize("case", ["cart2d", "slab", "box2d", "box3d"])
def test_two_faces_are_different_spaces_on_all_four_tiers(case: str) -> None:
    mesh, q = _populations()[case]
    q = mesh.quad if q is None else q
    faces, trace = g.build_trace(mesh, q)
    tiers = {f.key: _tiers(trace, q, f) for f in faces}
    for a, b in itertools.combinations(faces, 2):
        equal = [t for t in ("full", "outflow", "inflow", "current") if tiers[a.key][t] == tiers[b.key][t]]
        if equal:
            pytest.fail(f"{case}: faces {a.key} and {b.key} have equal {equal} tiers")


def test_the_slab_mirror_views_differ_while_their_angular_factors_are_equal() -> None:
    mesh, q = _populations()["slab"]
    faces, trace = g.build_trace(mesh, q)
    by = {f.key: f for f in faces}
    lo, hi = by["xmin"], by["xmax"]
    from orpheus.numerics.trace import inflow, outflow

    o, i = outflow(trace.summand("xmin"), g.half_of(q, lo)), inflow(trace.summand("xmax"), g.half_of(q, hi))
    if o == i:
        pytest.fail("outflow(xmin) == inflow(xmax) on the slab")
    if o.factor("angular") != i.factor("angular"):
        pytest.fail("the angular factors of the mirror views differ: the control is not the slab's equal-cosine pair")


@pytest.mark.parametrize("case", ["box3d", "cart2d"])
def test_the_chain_composes_on_one_face_and_is_refused_across_faces(case: str) -> None:
    mesh, q = _populations()[case]
    q = mesh.quad if q is None else q
    faces, trace = g.build_trace(mesh, q)
    ops = {f.key: g.chain_operators(trace.summand(f.key), g.half_of(q, f)) for f in faces}
    for f in faces:
        C, E = ops[f.key]
        if not g.composes(E, C):
            pytest.fail(f"{case}: E({f.key}) @ C({f.key}) is refused")
    for a, b in itertools.permutations(faces, 2):
        if g.composes(ops[b.key][1], ops[a.key][0]):
            pytest.fail(f"{case}: E({b.key}) @ C({a.key}) composes")


def test_the_legitimate_cross_face_map_composes() -> None:
    from orpheus.numerics.elementary_operators import PermutationOperator, TraceRestrictionOperator
    from orpheus.numerics.trace import inflow, outflow

    mesh, q = _populations()["slab"]
    faces, trace = g.build_trace(mesh, q)
    lo, hi = {f.key: f for f in faces}["xmin"], {f.key: f for f in faces}["xmax"]
    s_lo, s_hi = trace.summand("xmin"), trace.summand("xmax")
    h_lo, h_hi = g.half_of(q, lo), g.half_of(q, hi)
    n = s_hi.factor("angular").axis.shape[0]
    r_out = TraceRestrictionOperator.onto(outflow(s_hi, h_hi), s_hi)
    r_in = TraceRestrictionOperator.onto(inflow(s_lo, h_lo), s_lo)
    perm = PermutationOperator(np.arange(len(h_hi.outflow.indices)), axis=0, domain=outflow(s_hi, h_hi), codomain=inflow(s_lo, h_lo))
    if not g.composes(r_in.H, perm, r_out):
        pytest.fail(f"scatter_in(xmin) @ P @ R_out(xmax) is refused (n={n})")


def test_a_transposed_slot_changes_the_trace_identity() -> None:
    from orpheus.numerics.direct_sum import DirectSumSpace
    from orpheus.numerics.space import TensorSpace

    mesh, q = _populations()["cart2d"]
    faces, trace = g.build_trace(mesh, q)
    swapped = DirectSumSpace.of_pairs([(f.key, TensorSpace.of_axes(*[trace.summand(f.key).factor(label) for label in ("angular", "spatial", "energy")])) for f in faces])
    if swapped == trace:
        pytest.fail("the trace with its energy and spatial slots transposed compares equal to the trace (#684)")


def test_fortran_ordered_atoms_mint_an_unequal_axis_on_every_rank_2_face() -> None:
    from orpheus.geometry.manifold import RealSpace
    from orpheus.numerics.axis import Axis, FromMeasure
    from orpheus.numerics.measure import DiscreteMeasure

    problem = g.box3d_problem()
    from orpheus.transport.phase_spaces import trace_faces

    faces = tuple(trace_faces(problem))
    for f in faces:
        c_order = np.asarray(f.positions)
        f_order = c_order.reshape(f.cell_shape + (c_order.shape[1],)).transpose(1, 0, 2).reshape(c_order.shape)
        a = Axis("spatial", f.cell_shape, origin=FromMeasure(DiscreteMeasure(nodes=c_order, weights=np.ones(len(c_order)), support=RealSpace(problem.ndim))))
        b = Axis("spatial", f.cell_shape, origin=FromMeasure(DiscreteMeasure(nodes=f_order, weights=np.ones(len(c_order)), support=RealSpace(problem.ndim))))
        if a == b:
            pytest.fail(f"face {f.key}: atoms listed in Fortran order mint an equal axis")


def test_the_two_hemispheric_faces_of_the_diffusion_slab_are_unequal() -> None:
    from orpheus.numerics.trace import hemispheric_trace
    from orpheus.transport.phase_spaces import trace_faces

    for ng in fx.GROUPS:
        mesh, _solver, _ = fx.diffusion_problem(ng)
        faces = tuple(trace_faces(mesh))
        sums = hemispheric_trace(faces, g.energy_factor(mesh))
        a, b = (sums.summand(f.key) for f in faces[:2])
        if a == b:
            pytest.fail(f"diffusion ng={ng}: the two faces' hemispheric summands compare equal")


@pytest.mark.parametrize("case", ["cart2d", "slab", "box2d", "box3d"])
def test_the_trace_is_one_value_whatever_the_order_the_faces_are_listed_in(case: str) -> None:
    from orpheus.numerics.trace import trace_space
    from orpheus.transport.phase_spaces import trace_faces

    mesh, q = _populations()[case]
    q = mesh.quad if q is None else q
    faces, trace = g.build_trace(mesh, q)
    reordered = trace_space(tuple(reversed(tuple(trace_faces(mesh)))), q, g.energy_factor(mesh))
    if len(faces) > 1 and tuple(reordered.summand_labels) != tuple(trace.summand_labels):
        pytest.fail(f"{case}: the reversed order lists the summands {reordered.summand_labels}, not {trace.summand_labels}")
    if reordered != trace:
        pytest.fail(f"{case}: two orders of one set of faces are two traces")


@pytest.mark.parametrize("case", ["cart2d", "slab", "box2d", "box3d"])
def test_every_summand_carries_the_problems_own_bulk_energy_factor(case: str) -> None:
    mesh, q = _populations()[case]
    q = mesh.quad if q is None else q
    faces, trace = g.build_trace(mesh, q)
    bulk = mesh.bulk_space.factor("energy")
    for face in faces:
        if trace.summand(face.key).factor("energy") != bulk:
            pytest.fail(f"{case} {face.key}: the summand's energy factor is not the problem's bulk energy factor")


def test_the_builders_spatial_axis_is_the_c_order_axis_of_the_faces_measure() -> None:
    """The builder's face-spatial axis equals one built here in C order and differs from the Fortran-order one (a builder that lists the atoms in Fortran order reddens this, which the Axis law alone cannot see).

    The weights of the axis are the face's AREA (N10c, R9: the trace form is the surface integral), taken from the hand statement ``g_face_area`` (raw edges and the coordinate system) and not from ``FaceSpec.measure``."""
    from orpheus.geometry.manifold import RealSpace
    from orpheus.numerics.axis import Axis, FromMeasure
    from orpheus.numerics.measure import DiscreteMeasure

    mesh = g.box3d_problem()
    faces, trace = g.build_trace(mesh, mesh.quad)
    for f in faces:
        c_order = np.asarray(f.positions)
        n = len(c_order)
        f_order = c_order.reshape(f.cell_shape + (c_order.shape[1],)).transpose(1, 0, 2).reshape(c_order.shape)

        hand_area = np.broadcast_to(np.asarray(g_face_area(mesh, f.key), dtype=float), f.cell_shape)

        def minted(nodes, weights=hand_area.reshape(-1)):
            return Axis("spatial", f.cell_shape, origin=FromMeasure(DiscreteMeasure(nodes=nodes, weights=weights, support=RealSpace(mesh.ndim))))

        live = trace.summand(f.key).factor("spatial").axis
        if live != minted(c_order):
            pytest.fail(f"face {f.key}: the builder's spatial axis is not the C-order axis")
        if live == minted(f_order):
            pytest.fail(f"face {f.key}: the builder's spatial axis equals the Fortran-order axis")


def test_the_pairing_of_a_measure_with_an_axis_tiles_the_atoms_in_c_order() -> None:
    """Distinct weights ``1..6`` on shape ``(3, 2)``: the form's weight at ``(i, j)`` is the weight of atom ``2 i + j`` (a Fortran reading gives ``i + 3 j``). A uniform fixture cannot see the order."""
    from orpheus.geometry.manifold import RealSpace
    from orpheus.numerics.axis import Axis, FromMeasure
    from orpheus.numerics.measure import DiscreteMeasure

    weights = np.arange(1.0, 7.0)
    nodes = np.stack([np.arange(6.0), np.zeros(6)], axis=1)
    axis = Axis("spatial", (3, 2), origin=FromMeasure(DiscreteMeasure(nodes=nodes, weights=weights, support=RealSpace(2))))
    form = np.asarray(axis.form.weights)
    if form.shape != (3, 2) or form[0, 1] != weights[1] or form[1, 0] != weights[2] or form[2, 1] != weights[5]:
        pytest.fail(f"the form of the paired axis is {form.tolist()}, not the C-order reshape of the weights")


def test_the_hemispheric_summand_of_a_non_uniform_box_face_weighs_each_cell_by_its_area() -> None:
    from orpheus.numerics.trace import hemispheric_trace
    from orpheus.transport.phase_spaces import trace_faces

    mesh = g.box3d_problem()
    faces = tuple(trace_faces(mesh))
    trace = hemispheric_trace(faces, g.energy_factor(mesh))
    for f in faces:
        measure = np.asarray(f.measure)
        if np.ptp(measure) == 0.0:
            pytest.fail(f"the control is inert: face {f.key} has a uniform measure")
        form = np.asarray(trace.summand(f.key).factor("spatial").axis.form.weights)
        if form.shape != measure.shape or form.tobytes() != np.ascontiguousarray(measure).tobytes():
            pytest.fail(f"face {f.key}: the spatial form is not the face measure in C order")
