r"""The WINDOWED arm's SI diagnostic trajectory — the pin the tree did not have.

**Why this file exists.**  On the windowed (moment) arm the SI increment norm
is the ONLY production consumer of the angular moment space's metric —
`[M]` 2026-09-07, a vv#29 instance census over one 2-D windowed solve
(``scratch/_step6_2c/p6_traffic.py``): **6 `norm` + 6 `inner_product` calls on
the moment `TensorSpace`, and ZERO `apply_metric` calls**, reached from
``solver.py:3823 ← iteration.py:801 ← field.py:379``.  And the tree's one pin of
that diagnostic, ``tests/gates/sn/solve/test_si_diagnostic_trajectory.py``, REFUSES a
windowed fixture by construction (its ``:245-247`` raises *"the 1-D slab
windowed the SI iterate — windowing is 2-D Cartesian"*).  So the moment
metric's effect on the recorded ρ trajectory was seen by **nothing**.

`[M]` the scale of what was unseen: re-running this exact driver with the
frame's Parseval-dressed head in place of the hub's continuum one
(``scratch/_step6_2c/p7_shim_forward.py``) leaves ``scalar_flux``
**bit-identical** and the residual (stopping) trajectory **bit-identical**,
and moves ``increment_norms`` by **91.6 % relative** and ρ by **3.85 %
relative** — a diagnostic-only movement, five orders above this pin's ``rtol``
and invisible to every other gate in the tree.

**The three legs, and why each is needed.**

1. **ROUTE** (``vv`` Mode 11) — a counting spy proves the recorded norms came
   from the MOMENT space and not from some other leaf: the count is asserted
   EXACT against ``len(record.increment_norms)``, never ``> 0``.
2. **VALUE** — the frozen trajectory, at ``rtol = 1e-9``.  Justified below.
3. **DISCRIMINATION** — the frozen numbers are metric-DEPENDENT, and the test
   says so with a measurement rather than a comment: the same vector's norm
   under the two candidate head metrics differs by ≈ ``4π``.  Without this leg
   the value pin is compatible with "the metric is inert", which is false.

**The tolerance is a claim.**  `[M]` the trajectory is bit-identical across two
runs in one process (``p16_windowed_pin.py``: ``array_equal`` True, max rel
0.0), so the floor is FP-reproducibility, not the solve.  ``rtol = 1e-9`` sits
~3 orders above a plausible cross-platform reduction-order drift and **7 orders
below** the 3.85 % ρ movement / 91.6 % norm movement it exists to catch.  It is
NOT read off the solve tolerance, because the pinned quantity is not what the
solve converges (the STOP rides the residual — ``iteration.py:795-801``).

⛔ **This file freezes a RECORD, not a reference** (``lessons`` §4): a red says
*something moved*, with zero information about which side is right.  Its
companion THEOREM is the Parseval identity in
``tests/gates/transport/frames/test_moment_metric_fork_premise.py``.

⭐ **RE-BASELINED at CS4c step 6 item 6.2c-ii (ruling R-6.2c-1, 2026-09-08:
Parseval on the ONE moment space).**  The head became axis-built and the hub
binds the frame's Parseval-dressed head; leg 2's numbers moved by the
predicted amount (first increment 41.80 → 3.514, the ``(2ℓ+1)/4π`` per-degree
rescaling of the measure; ρ's first three 0.5141/0.4469/0.4520 →
0.5339/0.4604/0.4379, its tail 0.515407 → 0.515407 to six figures) while
the converged flux and the residual (stopping) trajectory stayed
bit-identical — exactly the diagnostic-only movement the pin was frozen to
catch.  Leg 3 flipped sides: the hub's space IS the Parseval one, the
continuum head is the negative control, and the two are structurally UNEQUAL.
"""

from __future__ import annotations

import numpy as np
import pytest

from orpheus.geometry import CoordSystem
from orpheus.mesh import Mesh2D
from orpheus.numerics.quadrature import Quadrature
from orpheus.numerics.space import FunctionSpace, TensorSpace
from orpheus.numerics.spaces.moment_head import head_layout, moment_head_axis
from orpheus.sn.problem import SNProblem
from orpheus.sn.solver import solve_sn_fixed_source
from orpheus.transport.frames import HarmonicFrame
from tests.gates.sn.architecture.test_monomorphic_leaves import _two_region_fissile
from orpheus.numerics import frame_faces
from orpheus.geometry.deck import MirrorDeck
from orpheus.transport.boundary_conditions import WallCondition
from tests.gates._exterior import conditions_for
from orpheus.numerics.factor import Factor, Kind
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.axis import Axis
from tests.gates.numerics._declared_support import whole_on_mod_kernel
from orpheus.geometry.face import Face

#: Exterior conditions of the tags this file's meshes carry (wave 2: a face's role is a deck or an int tag; the condition a tag
#: stands for is declared at the solve, keyword ``boundary_conditions``).
_CONDITIONS = {0: WallCondition.vacuum()}


pytestmark = pytest.mark.foundation

_SN_ORDER = 4
_L = 1
_NG = 2
_INNER_TOL = 1e-6
_MAX_INNER = 60

#: `[M]` 2026-09-08, item 6.2c-ii's carve (``scratch/_step6_2c_ii_capture_pin.py``),
#: serial, one process: bit-identical across two runs.  21 recorded
#: increments (22 iterations); the head carries the PARSEVAL measure
#: (2ℓ+1)/4π (which metric is asserted directly, below).  The pre-6.2c-ii
#: record under the CONTINUUM Gram (2026-09-07, `main` @ 79d2944a) began
#: 4.179894982724e+01, 2.148977886811e+01, 9.603944803076e+00, … with ρ
#: 0.514122458983, 0.446907567640, 0.452014915232 and the same 0.5154 tail —
#: the per-degree rescaling moved every norm and the transient's ρ, and
#: nothing else.
_INCREMENT_NORMS = (
    3.514474665456e+00, 1.876376388366e+00, 8.638103445179e-01,
    3.783050970788e-01, 1.905250076482e-01, 9.395561078154e-02,
    4.711414441828e-02, 2.398082066636e-02, 1.222101989425e-02,
    6.257184540491e-03, 3.211368493661e-03, 1.650056186842e-03,
    8.487633667205e-04, 4.368677554167e-04, 2.249546543204e-04,
    1.158724504343e-04, 5.969756683535e-05, 3.076091049425e-05,
    1.585221444080e-05, 8.169864110239e-06, 4.210801858851e-06,
)

#: The first three contraction ratios — the shape of the transient.  The tail
#: settles to ≈ 0.5154 (the fixture's scattering ratio); pinning the head is
#: what carries the metric information, the tail is the physics.
_RHO_HEAD = (0.533899534633, 0.460360911528, 0.437949255273)
_RHO_TAIL = 0.515406596981

_RTOL = 1e-9


def _mesh() -> Mesh2D:
    mat_map = np.zeros((4, 3), dtype=int)
    mat_map[2:, :] = 1
    return Mesh2D(
        edges_x=np.array([0.0, 0.1, 0.35, 0.9, 1.6]),
        edges_y=np.array([0.0, 0.2, 0.5, 1.4]),
        mat_map=mat_map, coord=CoordSystem.CARTESIAN,
        face_roles={
            Face(0, -1): MirrorDeck(),
            Face(0, +1): 0,
            Face(1, -1): MirrorDeck(),
            Face(1, +1): 0,
        },
    )


def _is_moment_space(space: object) -> bool:
    return (
        isinstance(space, TensorSpace)
        and bool(space.factors)
        and _is_head(space.sub(space.labels[0]))
    )


def _is_head(space) -> bool:
    """A moment head, read through the one door (S7; until then ``isinstance(MomentHead)``)."""
    try:
        moment_head_axis(space)
    except TypeError:
        return False
    return True


@pytest.fixture(scope="module")
def solved():
    """ONE 2-D windowed SI solve, shared by every row (0.6 s cold)."""
    return solve_sn_fixed_source(
        _two_region_fissile(), (_carrier1 := _mesh()),
        Quadrature.level_symmetric(sn_order=_SN_ORDER),
        np.ones((24, _NG, 4, 3)),
        scattering_order=_L, inner_tol=_INNER_TOL, max_inner=_MAX_INNER,
        inner_schedule="jacobi", boundary_conditions=conditions_for(_carrier1, _CONDITIONS),
    )


# ═══════════════════════════════════════════════════════════════════════
# Leg 1 — ROUTE: the recorded norms came from the MOMENT space
# ═══════════════════════════════════════════════════════════════════════


def test_every_recorded_increment_norm_is_taken_on_the_moment_space(monkeypatch) -> None:
    r"""A counting spy on ``FunctionSpace.norm``, asserted EXACT.

    ``vv`` Mode 11: a green end-to-end pin proves nothing about WHICH space's
    metric produced it.  The count is pinned to ``len(increment_norms)``, not
    to ``> 0`` — so a solve that stops windowing (or an iterate that stops
    being a moment field) reddens here rather than silently re-pointing the
    value pin below at a different leaf.
    """
    calls: list[tuple[int, ...]] = []
    original = FunctionSpace.norm

    def spy(self, x):
        if _is_moment_space(self):
            calls.append(self.shape)
        return original(self, x)

    monkeypatch.setattr(FunctionSpace, "norm", spy)
    solution = solve_sn_fixed_source(
        _two_region_fissile(), (_carrier2 := _mesh()),
        Quadrature.level_symmetric(sn_order=_SN_ORDER),
        np.ones((24, _NG, 4, 3)),
        scattering_order=_L, inner_tol=_INNER_TOL, max_inner=_MAX_INNER,
        inner_schedule="jacobi", boundary_conditions=conditions_for(_carrier2, _CONDITIONS),
    )
    record = solution.record
    assert len(calls) == len(record.increment_norms) == len(_INCREMENT_NORMS)
    assert set(calls) == {(_L + 1, 2 * _L + 1, _NG, 4, 3)}, (
        "the windowed iterate's space must be the (head ⊗ energy ⊗ spatial) moment product"
    )


def test_the_recorded_trajectory_was_taken_under_the_PARSEVAL_head_metric() -> None:
    r"""WHICH metric the frozen numbers belong to — asserted on the ARRAY.

    This is the fork's own gate (``plan-authoring`` §2: a ruling must be
    visible in the test, not implied by a green).  The hub's moment space
    (:meth:`~orpheus.sn.problem.SNProblem.moment_space`) binds the
    frame's Parseval-dressed head (ruling R-6.2c-1, item 6.2c-ii) — an
    axis-built head whose single axis carries the reciprocal of the discrete
    Gram's diagonal, ``(2ℓ+1)/4π`` on this degree-exact sphere rule, in the
    live slots and 0 in the ``|m| > ℓ`` padding; the frame is its generator.
    """
    problem = SNProblem(
        (_carrier3 := _mesh()), Quadrature.level_symmetric(sn_order=_SN_ORDER), _two_region_fissile(), boundary_conditions=conditions_for(_carrier3, _CONDITIONS),
    )
    space = problem.moment_space(_L)
    assert isinstance(space, TensorSpace) and _is_moment_space(space)
    head = space.sub(space.labels[0])
    assert _is_head(head)
    assert len(head.factors) == 1 and head.axes is not None and len(head.axes) == 1
    frame = frame_faces.angular_frame(problem.quad, _L)
    assert head.axes[0] == Axis.of_frame(frame)
    weights = np.asarray(head.apply_metric(np.ones(head.shape)))  # the head's metric: the pseudo-inverse of its Gram's diagonal
    live = np.asarray(weights) > 0.0
    expected = (2.0 * np.arange(_L + 1) + 1.0) / (4.0 * np.pi)
    np.testing.assert_allclose(
        np.asarray(weights)[live],
        np.repeat(expected, [2 * l + 1 for l in range(_L + 1)]),
        rtol=1e-15, atol=0.0,
    )
    gram_diag = np.diagonal(frame.discrete_gram)
    np.testing.assert_allclose(
        np.asarray(weights)[live], 1.0 / gram_diag[gram_diag > 0.0], rtol=1e-15,
    )


# ═══════════════════════════════════════════════════════════════════════
# Leg 2 — VALUE: the frozen trajectory
# ═══════════════════════════════════════════════════════════════════════


def test_the_windowed_increment_norm_trajectory_reproduces(solved) -> None:
    r"""The frozen ``‖Δφ‖`` trajectory, ``rtol = 1e-9`` (module docstring)."""
    record = solved.record
    assert record.converged and record.iterations_run == len(_INCREMENT_NORMS) + 1
    np.testing.assert_allclose(
        np.asarray(record.increment_norms), np.asarray(_INCREMENT_NORMS),
        rtol=_RTOL, atol=0.0,
        err_msg=(
            "the windowed SI increment-norm trajectory moved. Check WHICH metric "
            "the moment space carries before re-baselining — a head-metric change "
            "moves this by ~92 % and moves NOTHING else (the converged flux and "
            "the residual trajectory are bit-identical either way)."
        ),
    )


def test_the_windowed_contraction_ratio_trajectory_reproduces(solved) -> None:
    r"""The ρ transient, and its settled tail.

    ρ is a RATIO, so it is blind to a UNIFORM rescaling of the norm
    (``lessons`` L58b) — which is exactly why the ratio pin alone is not
    enough and the un-normalised ``increment_norms`` row above is its
    partner.  The head-metric fork is NOT uniform (it is per-ℓ), so ρ does
    move: `[M]` 3.85 % relative.
    """
    ratios = np.asarray(solved.record.contraction_ratios)
    assert len(ratios) == len(_INCREMENT_NORMS) - 1
    np.testing.assert_allclose(
        ratios[:3], np.asarray(_RHO_HEAD), rtol=_RTOL, atol=0.0,
    )
    np.testing.assert_allclose(ratios[-1], _RHO_TAIL, rtol=_RTOL, atol=0.0)


def test_the_stop_rides_the_residual_not_the_increment(solved) -> None:
    r"""The claim that makes this file a DIAGNOSTIC pin rather than a value gate.

    ``iteration.py:795-801`` records the increment for diagnostics and stops on
    the residual; ``convergence.py:1088`` says ρ is *"a DIAGNOSTIC, not a
    verdict — deliberately NOT a StoppingCriterion"*.  Asserted structurally so
    a future change that promotes the increment to a criterion cannot land
    quietly — it would make the moment metric a CONVERGENCE input.
    """
    record = solved.record
    assert [c.name for c in record.criteria] == ["residual"]
    assert record.increment_norms  # recorded, and not among the criteria


# ═══════════════════════════════════════════════════════════════════════
# Leg 3 — DISCRIMINATION: the frozen numbers are metric-dependent
# ═══════════════════════════════════════════════════════════════════════


def test_the_pin_discriminates_the_head_metric_choice() -> None:
    r"""The two candidate head metrics give norms ≈ ``4π`` apart on ONE vector.

    Without this leg the frozen trajectory is compatible with *"the head's
    metric does not reach the recorded norm"*, which is false — and a future
    audit could delete the file as inert.  The separation is computed here, on
    a deterministic vector, so the pin's discriminating power is a measurement
    inside the test rather than a claim in its docstring (``vv`` #19).
    """
    problem = SNProblem(
        (_carrier4 := _mesh()), Quadrature.level_symmetric(sn_order=_SN_ORDER), _two_region_fissile(), boundary_conditions=conditions_for(_carrier4, _CONDITIONS),
    )
    dressed_space = problem.moment_space(_L)
    frame = HarmonicFrame.from_galerkin(frame_faces.angular_frame(problem.quad, _L))
    assert dressed_space == frame_faces.basis_space(frame) * problem.bulk_space, (
        "the hub's space IS the frame's dressed product — one space, two owners (O-5)"
    )
    continuum_space = TensorSpace.of_axes(whole_on_mod_kernel(Axis.of_basis(frame.basis), Kind.MEASURE, VarianceChart.DENSITY)) * problem.bulk_space   # the loser, as the negative control
    assert continuum_space.shape == dressed_space.shape
    assert continuum_space != dressed_space, (
        "the two candidates are two SPACES since 6.2c-ii — the metric-blind seam is gone"
    )

    rng = np.random.default_rng(20260907)
    x = rng.standard_normal(dressed_space.shape)
    # zero the |m| > l padding, as every real moment field has
    assert isinstance(dressed_space, TensorSpace)
    head = head_layout(dressed_space.sub(dressed_space.labels[0]))
    mask = np.zeros(head.shape, dtype=bool)
    for l in range(_L + 1):
        mask[head.degree_block(l)] = True
    x *= mask.reshape(head.shape + (1,) * (x.ndim - len(head.shape)))

    continuum_norm = continuum_space.euclidean_norm(x)
    dressed_norm = dressed_space.euclidean_norm(x)
    assert continuum_norm > 0.0 and dressed_norm > 0.0
    ratio = continuum_norm / dressed_norm
    assert 3.0 < ratio < 13.0, (
        f"the two head metrics must be separated on this pin's own quantity; "
        f"ratio={ratio:.4f} (expected ≈ sqrt(4π·4π/(2ℓ+1)) per ℓ, ~4-12×)"
    )
    assert abs(ratio - 1.0) > 1e3 * _RTOL
