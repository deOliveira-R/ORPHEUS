r"""N10c gates (7.11-c, rows C3, C4, C10, C11): the leakage of a face is the integral of its oriented current, the area once, in the trace form (R9, R20).

The leakage is :math:`L=\sum_{f\,:\,\alpha_f\neq1}\sum_{n,g,c}\sigma_f(n)\,|\Omega_n\cdot n_f|\,w_n\,A_{f,c}\,\psi_{n,g,c}`. Each row reads it against a statement of its own that
does not run through the production body: the hand sum of the quadrature and the returned state times the hand face area (``g_face_area``: raw edges and the
coordinate system, never ``FaceSpec.measure``), the analytic area of the sphere and the cylinder, the volume balance, and the identity
:math:`(J^++J^-)/(J^+-J^-)=(1+\alpha)/(1-\alpha)`.

Every row is a tolerance row (ON10-7: no slab bytes are pinned by a row; a stored byte of a reduction is a host key), derived below, and is host-independent. Mutations in process
(a monkeypatch of ``orpheus.numerics.trace._face_summand``, ``HalfRange.sign``): counting form, ``A_f**2``, the sign negated at the leakage.
"""

from __future__ import annotations

import functools
import warnings
from dataclasses import dataclass

import numpy as np
import pytest

from orpheus.geometry import CoordSystem, StructuredGeometry
from orpheus.mesh import CellsByCount, Mesher
from orpheus.numerics.quadrature import Quadrature
from orpheus.sn.solver import SNSolver, _system_a_member, solve_sn
from orpheus.transport.boundary_conditions import WallCondition
from orpheus.transport.fields.cross_section_field import CrossSectionField
from orpheus.transport.integrated_reaction_rate import IntegratedReactionRate
from tests.gates._exterior import conditions_for
from tests.gates.cross_method.w1 import _trace_area_population as population
from tests.gates.sn._test_helpers import face_omega_dot_n, g_face_area
from tests.gates.sn.eigenvalue import test_keff_estimator_gate as keff_gate
from orpheus.geometry.face import Face

pytestmark = [pytest.mark.l1, pytest.mark.rests_on("tests/gates/sn/eigenvalue/test_keff_estimator_gate.py")]

_EPS = float(np.finfo(float).eps)
_INNER_TOL = 1e-12


def _bridge(solver: SNSolver, fission_production: float) -> float:
    r"""The scale bridge of the leakage (the production ratio of the returned flux and the last inner iterate's), read through the shared reaction-rate functional."""
    reference = IntegratedReactionRate(CrossSectionField.fission_production_of(solver.problem.mat_xs)).evaluate(solver._scalar_flux(solver._phi_of_trace))
    return fission_production / reference


def _hand_terms(solver: SNSolver) -> tuple[float, float, int, dict[str, float]]:
    r"""``(L, sum|terms|, n_terms, {face: signed current sum})`` of the leaking faces, pre-bridge, from the quadrature, the hand area and the last inner iterate's trace."""
    problem = solver.problem
    trace = _system_a_member(solver._inner.iterate).boundary
    cosines = face_omega_dot_n(problem)
    labels = list(problem.angular_trace.summand_labels)
    weights = np.asarray(problem.quad.weights, dtype=float)
    total = absolute = 0.0
    terms = 0
    per_face: dict[str, float] = {}
    for face, op in problem.bc.items():
        if op.return_fraction == 1.0:
            continue
        view = np.asarray(trace.face_view(face))
        area = np.asarray(g_face_area(problem, face))
        lead = (slice(None),) + (None,) * (view.ndim - 1)
        flux = (cosines[labels.index(face)] * weights)[lead] * view
        scale = area.reshape((1, 1) + area.shape + (1,) * (view.ndim - 2 - area.ndim))
        part = float(np.sum(flux * scale))
        per_face[face] = part
        total += part
        absolute += float(np.sum(np.abs(flux * scale)))
        terms += view.size
    return total, absolute, terms, per_face


@dataclass(frozen=True)
class _Call:
    value: float
    hand: float
    bound: float


@functools.cache
def _leaking_calls(name: str) -> tuple[_Call, ...]:
    r"""Every ``_boundary_leakage_rate`` call of the forward solve of one leaking problem, with the hand leakage of the same call and its tolerance."""
    mesh, quad, conditions = population.leaking_builders()[name]()
    calls: list[_Call] = []
    original = SNSolver._boundary_leakage_rate

    def spy(self, fission_production):
        value = original(self, fission_production)
        total, absolute, terms, _ = _hand_terms(self)
        bridge = _bridge(self, fission_production)
        # n + 2 roundings of the contraction and the reduction, twice (two orders of summation) and one for the bridge
        calls.append(_Call(float(value), total * bridge, (2 * (terms + 2) * absolute * bridge + 2 * abs(total * bridge)) * _EPS))
        return value

    SNSolver._boundary_leakage_rate = spy
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            solve_sn(population.MIXTURE, mesh, quad, boundary_conditions=conditions, keff_tol=1e-10, flux_tol=1e-9, inner_tol=_INNER_TOL, max_inner=2000)
    finally:
        SNSolver._boundary_leakage_rate = original
    return tuple(calls)


@pytest.mark.parametrize("name", list(population.leaking_builders()))
@pytest.mark.verifies("spaces-trace-area-leakage-eq")
def test_the_leakage_is_the_hand_signed_sum_times_the_area_once(name: str) -> None:
    r"""C3: at every call of the 8 leaking problems the leakage equals ``Σ_leaking faces g_face_area · Σ (face_sign μ_axis) w ψ`` from the quadrature and the returned state.

    Tolerance: ``2 (n + 2) eps Σ|terms|`` (the contraction and the reduction in two orders of summation; ``n`` the term count read live), plus the rounding of the scale bridge.
    Mutations (in process): the counting form and ``A_f**2`` move the leakage by an order one on every non-slab problem; the leakage-local sign negation refuses the solve.

    Why there is no bytewise leg: the leakage (the integral of the oriented current, the retraction then the codomain's covector) and the base's hand expression (``sum(current * FaceSpec.measure)``) are the same
    arithmetic in two library calls (a covector evaluation and ``np.sum`` of a product, each reducing in the order its routine chooses), so their bytes agree on the macOS arm64 Accelerate host (109 of 109 calls of the 8 problems,
    read by the unit's ``physcmp`` script, which is not a gate) and are not guaranteed on another BLAS. Byte equality is asserted only between routes that are one body on one array, so the row holds the tolerance
    leg, whose cause is the summation order, and the equality to the base is a recorded reading and a host-keyed one.
    """
    calls = _leaking_calls(name)
    if not calls:
        pytest.fail(f"{name}: the solve made no leakage call")
    for index, call in enumerate(calls):
        if abs(call.value - call.hand) > call.bound:
            pytest.fail(f"{name} call {index}: leakage {call.value!r} against the hand {call.hand!r}, difference {abs(call.value - call.hand):.3e} > bound {call.bound:.3e}")


def _vacuum_solve(shape: str):
    r"""The converged vacuum eigenpair of the keff gate on ``shape``: ``(solver, keff, flux)``."""
    if shape == "box3d":
        return keff_gate._d3_vacuum_solve()
    coord, quad = {
        "sphere": (CoordSystem.SPHERICAL, None),
        "cylinder": (CoordSystem.CYLINDRICAL, Quadrature.folded_product(n_mu=4, n_phi=8)),
    }[shape]
    return keff_gate._solve({0: keff_gate.get_mixture("A", "2g")}, keff_gate._mesh([(0, 4.0, 20)], keff_gate._VACUUM, coord), quadrature=quad)


def _outer_radius(solver: SNSolver) -> float:
    return float(np.asarray(solver.problem.axes[0].edges, dtype=float)[-1])


@pytest.mark.parametrize("shape", ["sphere", "cylinder", "box3d"])
@pytest.mark.verifies("spaces-trace-area-leakage-eq")
def test_the_vacuum_leakage_is_the_analytic_area_times_the_outward_current(shape: str) -> None:
    r"""C4: on the vacuum sphere, cylinder and 3-D box of the keff gate, ``L = Σ_f A_f J_f^+`` with ``J^+ = Σ_{Ω·n>0} (Ω·n) w ψ`` from the quadrature and the area an ANALYTIC constant (``4πR²``,
    ``2πR`` per unit height, the product of the transverse widths): not ``FaceSpec.measure``. The inflow of a vacuum face is 0, so the net current is the outflow.

    Tolerance ``2 (n + 2) eps Σ|terms|`` as C3 (the reading is 1.9e-16 on the sphere).
    """
    solver, _, phi = _vacuum_solve(shape)
    production = float(IntegratedReactionRate(CrossSectionField.fission_production_of(solver.problem.mat_xs)).evaluate(solver._scalar_flux(phi)))
    value = solver._boundary_leakage_rate(production)
    problem = solver.problem
    trace = _system_a_member(solver._inner.iterate).boundary
    cosines = face_omega_dot_n(problem)
    labels = list(problem.angular_trace.summand_labels)
    weights = np.asarray(problem.quad.weights, dtype=float)
    total = absolute = 0.0
    terms = 0
    for face in problem.bc:
        view = np.asarray(trace.face_view(face))
        outward = np.where(cosines[labels.index(face)] > 0.0, cosines[labels.index(face)], 0.0) * weights
        if shape == "box3d":
            edges = [np.diff(np.asarray(axis.edges, dtype=float)) for axis in problem.axes]
            axis_index = "xyz".index(face.name[0])
            transverse = [w for k, w in enumerate(edges) if k != axis_index]
            area = np.multiply.outer(transverse[0], transverse[1])
        else:
            radius = _outer_radius(solver)
            area = np.asarray(4.0 * np.pi * radius * radius if shape == "sphere" else 2.0 * np.pi * radius)
        lead = (slice(None),) + (None,) * (view.ndim - 1)
        flux = outward[lead] * view
        scale = area.reshape((1, 1) + area.shape + (1,) * (view.ndim - 2 - area.ndim))
        total += float(np.sum(flux * scale))
        absolute += float(np.sum(np.abs(flux * scale)))
        terms += view.size
        entering = np.asarray(cosines[labels.index(face)] < 0.0)
        if np.any(view[entering] != 0.0):
            raise ValueError(f"{shape} {face}: a vacuum face carries an inflow")
    bridge = _bridge(solver, production)
    bound = (2 * (terms + 2) * absolute * bridge + 2 * abs(total * bridge)) * _EPS
    assert abs(value - total * bridge) <= bound, (value, total * bridge, bound)


_BALANCE_RTOL = 1e-8


@pytest.mark.parametrize("shape", ["sphere", "cylinder", "box3d"])
@pytest.mark.verifies("spaces-trace-area-leakage-eq")
def test_the_balance_closes(shape: str) -> None:
    r"""C10: on a converged solve of the sphere, the cylinder and the 3-D box, the volume balance ``|P/k* − A − L| / P`` closes, with ``k*`` the map ratio (which never reads a face area).

    The leakage is the one term that reads the face measure; with the counting form or ``A_f**2`` the residual is 0.28 to 161 on every non-slab problem, so ``1e-8`` is seven orders below the
    mutants and two above the convergence tolerance of the solve (``1e-9``).
    """
    solver, _, phi = _vacuum_solve(shape)
    reaction = lambda field: float(IntegratedReactionRate(field).evaluate(solver._scalar_flux(phi)))  # noqa: E731
    production = reaction(CrossSectionField.fission_production_of(solver.problem.mat_xs))
    absorption = reaction(CrossSectionField.absorption_of(solver.problem.mat_xs))
    leakage = float(solver._boundary_leakage_rate(production))
    k_star = float(keff_gate._map_ratio_kstar(solver, phi))
    residual = abs(production / k_star - absorption - leakage) / production
    assert residual < _BALANCE_RTOL, residual


_ALBEDOS = (0.2, 0.3, 0.5, 0.6, 0.7)


def _albedo_sphere(alpha: float):
    r"""A solid sphere whose one outer face returns the fraction ``alpha`` of its outflow specularly, solved to ``inner_tol = 1e-12``."""
    geometry = StructuredGeometry.sphere((0.0, 4.0), (0,), outer=1)
    mesh = Mesher(geometry).partition(CellsByCount.uniform_width(20)).mesh
    conditions = conditions_for(mesh, {0: WallCondition.specular(alpha), 1: WallCondition.specular(alpha)})
    solver_box: list[SNSolver] = []
    original = SNSolver._boundary_leakage_rate

    def spy(self, fission_production):
        solver_box.append(self)
        return original(self, fission_production)

    SNSolver._boundary_leakage_rate = spy
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            solve_sn(population.MIXTURE, mesh, Quadrature.gauss_legendre(8), boundary_conditions=conditions, keff_tol=1e-10, flux_tol=1e-9, inner_tol=_INNER_TOL, max_inner=2000)
    finally:
        SNSolver._boundary_leakage_rate = original
    return solver_box[-1]


@pytest.mark.parametrize("alpha", _ALBEDOS)
def test_the_sign_is_a_function_not_a_metric(alpha: float) -> None:
    r"""C11: the leakage is the NET current, so the sign is a function of the orientation and not a form: with ``σ = 1`` in place of ``σ_f`` the same sum reads ``J^+ + J^-``, which exceeds the leakage by
    ``(1 + α)/(1 − α)`` on a face whose inflow is ``α`` times its outflow (1.5 at 0.2, 1.857143 at 0.3, 3.0 at 0.5, 4.0 at 0.6, 5.666667 at 0.7).

    The sum with ``σ = 1`` is the hand current of the returned state; the net current is the production leakage. Tolerance ``100 × inner_tol`` relative: the stored inflow is the boundary law's image of the
    previous outflow, so the ratio is exact to the inner iteration's convergence (the solves use ``inner_tol = 1e-12``).
    """
    solver = _albedo_sphere(alpha)
    trace = _system_a_member(solver._inner.iterate).boundary
    problem = solver.problem
    weights = np.asarray(problem.quad.weights, dtype=float)
    cosines = face_omega_dot_n(problem)
    labels = list(problem.angular_trace.summand_labels)
    face = Face(0, +1)
    view = np.asarray(trace.face_view(face))
    area = float(np.asarray(g_face_area(problem, face)))
    lead = (slice(None),) + (None,) * (view.ndim - 1)
    ones_sum = float(np.sum(np.abs(cosines[labels.index(face)] * weights)[lead] * view)) * area
    net = float(solver._boundary_leakage_rate(1.0)) / _bridge(solver, 1.0)
    assert ones_sum / net == pytest.approx((1.0 + alpha) / (1.0 - alpha), rel=100 * _INNER_TOL), (ones_sum, net)
