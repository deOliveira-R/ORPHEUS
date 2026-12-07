r"""Issue #774: the unit of an axis states the chart it is written in, and the covector of integration reads it.

``Axis.unit`` is the coordinates of the constant function 1 in ONE chart that depends on the axis's origin: the INTEGRATED chart
on a frame head (the moments :math:`\Phi^{\mathsf T} w\,1`), the DENSITY chart on every other origin (point values, or the
coefficients of 1). In a slot of chart :math:`c` the covector of integration is the coordinates of 1 in the chart OPPOSITE to
:math:`c`: the slot's form applied to the unit where the slot's chart is the unit's own chart, the unit itself where it is not.
This file states the law by hand computations (sums with explicit weights) and calls production for the value.

Rows: (1) per origin arm, the unit is the coordinates of 1 in the chart ``Axis.unit_chart`` names, and the five arms are the
census; (2) the reproducer of #774 on a nodal axis with a non-identity diagonal form and its sibling on a frame head re-charted
to DENSITY; (3) the same law on a ``FromBasis`` Legendre head and on a spherical-harmonic head on its kernel quotient; (4)
``FunctionSpace.integral`` with one slot off the unit's chart, on a tensor space and on a direct sum; (5) a deficient head
(Gauss-Legendre 4 points, degree 5) and the zero unit; (6) the section's mass and the pullback's constant in the SLOT's chart on a nodal INTEGRATED slot,
and the edge on a singular head, where a frame head re-charted to DENSITY refuses the section and the pullback and not the retraction; (7) a full-rank
frame head in the DENSITY chart, against hand literals; (8) the section and the pullback on the slot types a nodal density slot does not exercise (a
Legendre head, a spherical-harmonic head on its kernel quotient, a nodal function slot, a formless slot); (9) a zero mass is refused where the mass is
read; (10) no reader takes the chart enum from ``orpheus.numerics.factor``.

Imports: ``numerics`` plus ``orpheus.geometry.manifold.RealSpace`` (a discrete measure needs its support), as the sibling gates of this directory do.

Exact on any host: every row compares a computation with a hand sum, and stores no bytes.
"""

from __future__ import annotations

from dataclasses import replace
from typing import get_args

import numpy as np
import pytest

V = np.array([0.4, 1.1, 0.7, 1.6])


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def _energy_factor():
    from orpheus.numerics.axis import EnergyAxis
    from orpheus.numerics.factor import Factor, FormlessVariance, Subquotient

    return Factor(EnergyAxis.synthetic(3), FormlessVariance.MEASURE, Subquotient.whole(3))


def _nodal_axis():
    from orpheus.geometry.manifold import RealSpace
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.measure import DiscreteMeasure

    return Axis.of_measure(DiscreteMeasure(nodes=np.arange(4, dtype=float)[:, None], weights=V, support=RealSpace(1)), "spatial")


def _nodal_space(kind, chart):
    from orpheus.numerics.factor import Factor, Subquotient, Variance
    from orpheus.numerics.space import TensorSpace

    return TensorSpace.of_axes(_energy_factor(), Factor(_nodal_axis(), Variance(kind, chart), Subquotient.whole(4)))


def _frame_head(quadrature, degree):
    r"""``(frame, head space, label, weights, matrix Phi, moments of a random psi, psi)``; Phi by synthesis of the unit coefficient vectors."""
    from orpheus.numerics import frame_faces

    frame = frame_faces.angular_frame(quadrature, degree)
    head = frame_faces.basis_space(frame)
    label = head.labels[0]
    shape = head.axis(label).shape
    n = int(np.prod(shape))
    w = np.asarray(frame.measure.weights)
    phi = np.stack([np.asarray(frame.basis.synthesize(np.eye(n)[k].reshape(shape), frame.table)).ravel() for k in range(n)], axis=1)
    psi = np.random.default_rng(5).uniform(0.1, 1.0, w.shape)
    moments = (phi.T @ (w * psi)).reshape(shape)
    return frame, head, label, w, phi, moments, psi


def _with_energy(head):
    from orpheus.numerics.space import TensorSpace

    return head * TensorSpace.of_axes(_energy_factor())


def _retract(space, label, x):
    from orpheus.numerics.axis_marginal import AxisRetractionOperator

    return np.asarray(AxisRetractionOperator.of(space, label).apply(x))


def _integral_of(space, x):
    return float(np.sum(np.asarray(space.integral.values) * np.asarray(x)))


# ---------------------------------------------------------------- row 1: the unit's chart, per origin arm


def test_the_origin_arms_are_the_five():
    from orpheus.numerics.axis import Declared, FromBasis, FromFrame, FromMeasure, FromQuadrature, Origin

    _require(set(get_args(Origin)) == {FromMeasure, FromQuadrature, FromBasis, FromFrame, Declared},
             f"a sixth origin arm must state its unit_chart: {get_args(Origin)}")


def test_nodal_arms_write_the_unit_in_the_density_chart():
    from orpheus.numerics.axis import Axis, BasisKind, Declared
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.metric import DiagonalMetric
    from orpheus.numerics.quadrature import Quadrature

    axes = (
        _nodal_axis(),
        Axis.of_quadrature(Quadrature.gauss_legendre(n_ordinates=8)),
        Axis("cells", (4,), origin=Declared(BasisKind.NODAL, DiagonalMetric(V))),
    )
    for axis in axes:
        assert axis.unit_chart is VarianceChart.DENSITY, type(axis.origin).__name__
        np.testing.assert_array_equal(axis.unit, np.ones(axis.shape))  # the values of the constant function 1


def test_frame_head_writes_the_unit_in_the_integrated_chart():
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.quadrature import Quadrature

    for quadrature, degree in ((Quadrature.gauss_legendre(n_ordinates=8), 3), (Quadrature.folded_product(4, 4), 2), (Quadrature.lebedev(order=7), 3)):
        _, head, label, w, phi, _, _ = _frame_head(quadrature, degree)
        axis = head.axis(label)
        assert axis.unit_chart is VarianceChart.INTEGRATED
        np.testing.assert_allclose(np.asarray(axis.unit).ravel(), phi.T @ w, rtol=1e-12, atol=1e-13)  # the moments of 1: sum_n w_n Phi_nj


def test_basis_head_writes_the_unit_in_the_density_chart():
    from orpheus.numerics import frame_faces
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.quadrature import Quadrature

    for quadrature, degree in ((Quadrature.gauss_legendre(n_ordinates=8), 3), (Quadrature.lebedev(order=7), 3)):
        frame = frame_faces.angular_frame(quadrature, degree)
        axis = Axis.of_basis(frame.basis)
        assert axis.unit_chart is VarianceChart.DENSITY
        one = np.asarray(frame.basis.synthesize(np.asarray(axis.unit), frame.table))  # the function with these coefficients is 1
        np.testing.assert_allclose(one, np.ones_like(one), atol=1e-12)


# ---------------------------------------------------------------- row 2: the reproducer of #774


def test_nodal_axis_integrated_slot_reads_the_coordinates_as_masses():
    from orpheus.numerics.factor import Kind
    from orpheus.numerics.axis import VarianceChart

    f = np.random.default_rng(3).uniform(0.2, 2.0, (3, 4))
    for kind in (Kind.MEASURE, Kind.FUNCTION):
        got = _retract(_nodal_space(kind, VarianceChart.INTEGRATED), "spatial", f * V)  # coordinates are the cell integrals
        np.testing.assert_allclose(got, (f * V).sum(axis=1), rtol=1e-14)
        control = _retract(_nodal_space(kind, VarianceChart.DENSITY), "spatial", f)
        np.testing.assert_allclose(control, (f * V).sum(axis=1), rtol=1e-14)


def test_the_retraction_is_chart_invariant_on_a_nodal_axis():
    from orpheus.numerics.factor import Kind
    from orpheus.numerics.axis import VarianceChart

    f = np.random.default_rng(3).uniform(0.2, 2.0, (3, 4))
    dens = _nodal_space(Kind.MEASURE, VarianceChart.DENSITY)
    a = _retract(dens.riesz(on=("spatial",)), "spatial", np.asarray(dens.flat_on(f, ("spatial",))))
    np.testing.assert_allclose(a, _retract(dens, "spatial", f), rtol=1e-14)


def test_frame_head_recharted_to_density_integrates():
    from orpheus.numerics.quadrature import Quadrature

    for quadrature, degree in ((Quadrature.gauss_legendre(n_ordinates=8), 3), (Quadrature.folded_product(4, 4), 2), (Quadrature.lebedev(order=7), 3)):
        _, head, label, w, _, moments, psi = _frame_head(quadrature, degree)
        truth = float((w * psi).sum())
        coefficients = np.asarray(head.flat_on(moments, (label,)))
        native = _retract(_with_energy(head), label, np.multiply.outer(moments, np.ones(3)))
        recharted = _retract(_with_energy(head.riesz()), label, np.multiply.outer(coefficients, np.ones(3)))
        np.testing.assert_allclose(native, truth * np.ones(3), rtol=1e-12)
        np.testing.assert_allclose(recharted, truth * np.ones(3), rtol=1e-12)


# ---------------------------------------------------------------- row 3: FromBasis heads


def test_legendre_head_in_the_integrated_slot():
    from orpheus.numerics import frame_faces
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.factor import Factor, Kind
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.numerics.space import TensorSpace

    frame = frame_faces.angular_frame(Quadrature.gauss_legendre(n_ordinates=8), 3)
    axis = Axis.of_basis(frame.basis)
    j = np.arange(4)
    weights = 4.0 * np.pi / (2 * j + 1)  # the Gram of the Legendre head on the sphere: |P_j|^2 = 4 pi / (2j + 1)
    np.testing.assert_allclose(np.asarray(axis.form.weights), weights, rtol=1e-13)  # type: ignore[union-attr]
    c = np.random.default_rng(2).standard_normal(axis.shape)
    truth = float(c[0] * 4.0 * np.pi)  # int P_j dmu = delta_j0 * |sphere|
    for chart in (VarianceChart.DENSITY, VarianceChart.INTEGRATED):
        space = TensorSpace.of_axes(Factor.whole_on(axis, Kind.MEASURE, chart), _energy_factor())
        x = c if chart is VarianceChart.DENSITY else c * weights
        got = _retract(space, axis.label, np.multiply.outer(x, np.ones(3)))
        np.testing.assert_allclose(got, truth * np.ones(3), rtol=1e-12, atol=1e-13)


def test_spherical_harmonic_head_on_its_kernel_quotient():
    from orpheus.numerics import frame_faces
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.declaration import Coord
    from orpheus.numerics.factor import Factor, Kind, Subquotient, Variance
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.numerics.space import TensorSpace

    frame = frame_faces.angular_frame(Quadrature.lebedev(order=7), 3)
    axis = Axis.of_basis(frame.basis)
    n = int(np.prod(axis.shape))
    form = axis.form
    c = np.random.default_rng(21).standard_normal(axis.shape) * (np.asarray(frame.basis.coefficient_weights) != 0)
    psi = np.asarray(frame.basis.synthesize(c, frame.table))
    truth = float((np.asarray(frame.measure.weights) * psi).sum())
    sk = Subquotient(form.kernel.ann(), Coord(n, ()))  # type: ignore[union-attr]
    for chart in (VarianceChart.DENSITY, VarianceChart.INTEGRATED):
        factor = Factor(axis, Variance(Kind.MEASURE, chart), sk.dual() if chart is VarianceChart.DENSITY else sk)
        x = c if chart is VarianceChart.DENSITY else np.asarray(form.apply(c))
        got = _retract(TensorSpace.of_axes(factor) * TensorSpace.of_axes(_energy_factor()), axis.label, np.multiply.outer(x, np.ones(3)))
        np.testing.assert_allclose(got, truth * np.ones(3), rtol=1e-11, atol=1e-12)


# ---------------------------------------------------------------- row 4: FunctionSpace.integral


def test_integral_of_a_tensor_space_with_a_slot_off_the_unit_chart():
    from orpheus.numerics.factor import Kind
    from orpheus.numerics.axis import VarianceChart

    f = np.random.default_rng(3).uniform(0.2, 2.0, (3, 4))
    integrated = _nodal_space(Kind.MEASURE, VarianceChart.INTEGRATED)
    density = _nodal_space(Kind.MEASURE, VarianceChart.DENSITY)
    np.testing.assert_allclose(np.asarray(integrated.integral.values), np.ones((3, 4)), rtol=1e-14)  # coordinates are masses: the covector is 1
    np.testing.assert_allclose(np.asarray(density.integral.values), np.outer(np.ones(3), V), rtol=1e-14)  # the masses
    np.testing.assert_allclose(_integral_of(integrated, f * V), float((f * V).sum()), rtol=1e-14)
    np.testing.assert_allclose(_integral_of(density, f), float((f * V).sum()), rtol=1e-14)


def test_integral_of_a_recharted_frame_head_times_cells():
    from orpheus.numerics.factor import Factor, Kind, Subquotient, Variance
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.numerics.space import TensorSpace

    _, head, label, w, _, moments, psi = _frame_head(Quadrature.gauss_legendre(n_ordinates=8), 3)
    f = np.random.default_rng(4).uniform(0.2, 2.0, 4)
    cells = TensorSpace.of_axes(Factor(_nodal_axis(), Variance(Kind.MEASURE, VarianceChart.DENSITY), Subquotient.whole(4)))
    truth = float((w * psi).sum()) * float((f * V).sum())
    coefficients = np.asarray(head.flat_on(moments, (label,)))
    np.testing.assert_allclose(_integral_of(head * cells, np.multiply.outer(moments, f)), truth, rtol=1e-12)
    np.testing.assert_allclose(_integral_of(head.riesz() * cells, np.multiply.outer(coefficients, f)), truth, rtol=1e-12)


def test_integral_of_a_direct_sum_is_the_concatenation_of_the_summands():
    from orpheus.numerics.direct_sum import DirectSumSpace
    from orpheus.numerics.factor import Kind
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.quadrature import Quadrature

    f = np.random.default_rng(3).uniform(0.2, 2.0, (3, 4))
    _, head, label, w, _, moments, psi = _frame_head(Quadrature.gauss_legendre(n_ordinates=8), 3)
    coefficients = np.asarray(head.flat_on(moments, (label,)))
    a = _nodal_space(Kind.MEASURE, VarianceChart.INTEGRATED)
    b = _with_energy(head.riesz())
    xb = np.multiply.outer(coefficients, np.ones(3))
    total = DirectSumSpace.of(a=a, b=b)
    x = np.concatenate([(f * V).ravel(), xb.ravel()])
    truth = float((f * V).sum()) + 3.0 * float((w * psi).sum())
    got = float(np.sum(np.asarray(total.integral.values).ravel() * x))
    np.testing.assert_allclose(got, truth, rtol=1e-12)


# ---------------------------------------------------------------- row 5: a deficient head and the zero unit


def test_deficient_head_integrates_in_either_chart():
    from orpheus.numerics.quadrature import Quadrature

    _, head, label, w, _, moments, psi = _frame_head(Quadrature.gauss_legendre(n_ordinates=4), 5)  # 6 modes on 4 points: rank 4
    truth = float((w * psi).sum())
    coefficients = np.asarray(head.flat_on(moments, (label,)))
    np.testing.assert_allclose(_retract(_with_energy(head), label, np.multiply.outer(moments, np.ones(3))), truth * np.ones(3), rtol=1e-12)
    np.testing.assert_allclose(_retract(_with_energy(head.riesz()), label, np.multiply.outer(coefficients, np.ones(3))), truth * np.ones(3), rtol=1e-12)
    np.testing.assert_allclose(_integral_of(_with_energy(head.riesz()), np.multiply.outer(coefficients, np.ones(3))), 3.0 * truth, rtol=1e-12)


def test_the_zero_unit_integrates_every_field_to_zero():
    from orpheus.numerics import frame_faces
    from orpheus.numerics.basis.orthonormal_span_basis import OrthonormalSpanBasis
    from orpheus.numerics.frame import GalerkinFrame
    from orpheus.numerics.measure import DiscreteMeasure

    v1 = np.array([1.0, -1.0, 0, 0, 0, 0])
    v2 = np.array([0, 0, 1.0, -1.0, 0, 0])
    w1 = np.ones(6)
    basis = replace(OrthonormalSpanBasis.of_generators(np.column_stack([v1, v2]), w1, label="unit_chart_kernel"), unit=np.zeros(2))
    frame = GalerkinFrame(basis, DiscreteMeasure(nodes=np.arange(6, dtype=float), weights=w1, support=basis.domain))
    head = frame_faces.basis_space(frame)
    label = head.labels[0]
    x = np.random.default_rng(9).standard_normal((2, 3))
    for space in (_with_energy(head), _with_energy(head.riesz())):
        np.testing.assert_array_equal(_retract(space, label, x), np.zeros(3))
        _require(_integral_of(space, x) == 0.0, "the zero unit integrates a field to a nonzero value")


# ---------------------------------------------------------------- row 6 (D5): the section and the pullback in the slot's chart


def test_section_mass_and_pullback_constant_on_a_nodal_integrated_slot():
    r"""The constant function 1 in the slot's INTEGRATED chart is the masses V: the section's mass is sum V = 3.8, the pullback embeds V, the section V/3.8."""
    from orpheus.numerics.axis_marginal import AxisRetractionOperator, AxisSectionOperator
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.factor import Kind

    space = _nodal_space(Kind.MEASURE, VarianceChart.INTEGRATED)
    section = AxisSectionOperator.of(space, "spatial")
    phi = np.array([1.0, 2.0, 3.0])
    np.testing.assert_allclose(section.mass, 3.8, rtol=1e-14)
    np.testing.assert_allclose(np.asarray(section.apply(phi))[0], V / 3.8 * 1.0, rtol=1e-14)
    np.testing.assert_allclose(np.asarray(AxisRetractionOperator.of(space, "spatial").H.apply(phi))[1], V * 2.0, rtol=1e-14)
    np.testing.assert_allclose(_retract(space, "spatial", np.asarray(section.apply(phi))), phi, rtol=1e-14)  # R o E = id


def test_section_mass_on_the_density_slot_is_unchanged():
    from orpheus.numerics.axis_marginal import AxisSectionOperator
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.factor import Kind

    np.testing.assert_allclose(AxisSectionOperator.of(_nodal_space(Kind.MEASURE, VarianceChart.DENSITY), "spatial").mass, 3.8, rtol=1e-14)


@pytest.mark.parametrize("fixture", ["GL4 L5", "folded(4,4) L2", "lebedev7 L3"])
def test_the_edge_on_a_singular_head_refuses_the_section_and_the_pullback_and_not_the_retraction(fixture):
    r"""A frame head of a SINGULAR Gram (the Gram's rank is 4 of 6, 5 of 15, 16 of 28 modes) re-charted to DENSITY: the retraction builds and integrates;
    the pullback's apply, the section's apply and mass, and ``of`` refuse, naming the singular form (the density coordinates of the constant are a coset, and no
    representative is chosen)."""
    from orpheus.numerics.axis_marginal import AxisRetractionOperator, AxisSectionOperator, _lift
    from orpheus.numerics.quadrature import Quadrature

    quadrature, degree = {"GL4 L5": (Quadrature.gauss_legendre(n_ordinates=4), 5), "folded(4,4) L2": (Quadrature.folded_product(4, 4), 2), "lebedev7 L3": (Quadrature.lebedev(order=7), 3)}[fixture]
    _, head, label, w, _, moments, psi = _frame_head(quadrature, degree)
    space = _with_energy(head.riesz())
    x = np.multiply.outer(np.asarray(head.flat_on(moments, (label,))), np.ones(3))
    np.testing.assert_allclose(_retract(space, label, x), float((w * psi).sum()) * np.ones(3), rtol=1e-12)
    pullback = AxisRetractionOperator.of(space, label).H
    section = _lift(space, label).section
    for call in (lambda: pullback.apply(np.ones(3)), lambda: section.apply(np.ones(3)), lambda: section.mass, lambda: AxisSectionOperator.of(space, label)):
        with pytest.raises(ValueError, match="written in the integrated chart and the slot is in the density chart.*singular"):
            call()


# ---------------------------------------------------------------- row 7 (A2-4): a full-rank head in the density chart


def _gl_head(n_ordinates, degree):
    from orpheus.numerics.quadrature import Quadrature

    return _frame_head(Quadrature.gauss_legendre(n_ordinates=n_ordinates), degree)


@pytest.mark.parametrize(("n_ordinates", "degree"), [(8, 3), (4, 1)])
def test_a_full_rank_head_in_the_density_chart_embeds_the_coefficients_of_one(n_ordinates, degree):
    r"""A frame head of full rank re-charted to DENSITY: the constant function 1 in the slot's chart is the coefficient vector ``e_0``.

    Hand derivation. The modes are the Legendre polynomials ``P_j`` at the Gauss-Legendre nodes (``n_ordinates`` points, weights ``w``,
    ``sum w = 2``), and ``degree <= n_ordinates - 1`` keeps every product ``P_j P_k`` under the rule's exactness ``2 n_ordinates - 1``. So the Gram is
    ``G = diag(2 / (2 j + 1))`` and invertible, the unit is the moments of 1, ``u_I = (sum_n w_n P_j(mu_n))_j = (2, 0, ..., 0)``
    (``P_0 = 1``, and ``P_j`` is orthogonal to ``P_0``). The coefficients of the constant function are those of ``1 = 1 * P_0``:
    ``u_D = G^{-1} u_I = (2 / 2, 0, ..., 0) = e_0``. The candidates it is told apart from: the bare unit ``u_I = (2, 0, ...)`` and the density form
    applied to it, ``G u_I = (4, 0, ...)``.
    The covector of integration of a DENSITY slot is the unit ``u_I``, so the mass is ``<u_I, u_D> = 2 * 1 = 2``, the measure's total mass
    (``int_{-1}^{1} dmu = 2``; the bare candidate gives ``<u_I, u_I> = 4``, the other ``<u_I, G u_I> = 8``). The section embeds ``u_D / 2 = e_0 / 2``
    and the pullback ``u_D = e_0``, each times the marginal field ``phi``.
    """
    from orpheus.numerics.axis_marginal import AxisRetractionOperator, AxisSectionOperator

    _, head, label, _, _, _, _ = _gl_head(n_ordinates, degree)
    space = _with_energy(head.riesz())
    modes = degree + 1
    e0 = np.zeros(modes)
    e0[0] = 1.0
    phi = np.array([1.0, 2.0, 3.0])
    section = AxisSectionOperator.of(space, label)
    np.testing.assert_allclose(section.mass, 2.0, rtol=1e-13)
    np.testing.assert_allclose(np.asarray(AxisRetractionOperator.of(space, label).H.apply(phi)), np.multiply.outer(e0, phi), rtol=1e-13, atol=1e-13)
    np.testing.assert_allclose(np.asarray(section.apply(phi)), np.multiply.outer(e0, phi) / 2.0, rtol=1e-13, atol=1e-13)


# ---------------------------------------------------------------- row 8 (A2-5): the section and the pullback on every slot type


@pytest.mark.parametrize("kind_name", ["MEASURE", "FUNCTION"])
def test_a_legendre_head_in_the_integrated_slot_has_the_mass_of_the_sphere(kind_name):
    r"""The Legendre head of ``FromBasis`` in the INTEGRATED chart (the coordinates are the masses ``G c``).

    Hand derivation. The unit is ``e_0`` (the coefficients of 1) in the DENSITY chart; the Gram is ``G = diag(4 pi / (2 j + 1))`` (the Legendre
    modes on the sphere, ``|P_j|^2 = 4 pi / (2 j + 1)``). The constant function in the INTEGRATED chart is the masses ``G e_0 = (4 pi, 0, 0, 0)``. The
    covector of an INTEGRATED slot is the DENSITY-chart unit ``e_0``, so the mass is ``<e_0, G e_0> = 4 pi``, the section embeds
    ``G e_0 / 4 pi = e_0`` and the pullback ``G e_0 = (4 pi, 0, 0, 0)``, each times ``phi``.
    """
    from orpheus.numerics import frame_faces
    from orpheus.numerics.axis import Axis, VarianceChart
    from orpheus.numerics.axis_marginal import AxisRetractionOperator, AxisSectionOperator
    from orpheus.numerics.factor import Factor, Kind
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.numerics.space import TensorSpace

    axis = Axis.of_basis(frame_faces.angular_frame(Quadrature.gauss_legendre(n_ordinates=8), 3).basis)
    space = TensorSpace.of_axes(Factor.whole_on(axis, Kind[kind_name], VarianceChart.INTEGRATED), _energy_factor())
    four_pi = 4.0 * np.pi
    masses = np.array([four_pi, 0.0, 0.0, 0.0])
    phi = np.array([1.0, 2.0, 3.0])
    section = AxisSectionOperator.of(space, axis.label)
    np.testing.assert_allclose(section.mass, four_pi, rtol=1e-13)
    np.testing.assert_allclose(np.asarray(AxisRetractionOperator.of(space, axis.label).H.apply(phi)), np.multiply.outer(masses, phi), rtol=1e-13, atol=1e-13)
    np.testing.assert_allclose(np.asarray(section.apply(phi)), np.multiply.outer(masses / four_pi, phi), rtol=1e-13, atol=1e-13)


def test_a_spherical_harmonic_head_on_its_kernel_quotient_has_the_mass_of_the_sphere():
    r"""The spherical-harmonic head of the Lebedev rule of order 7 (degree 3) on its kernel quotient, in the INTEGRATED chart.

    Hand derivation. The unit is ``e_0`` (the constant is the mode ``Y_00`` up to the coefficient basis's scale, whose Gram entry is the
    sphere's measure of the constant function, ``G_00 = 4 pi``, and the Gram is diagonal, zero on the kernel of the rule's under-resolved
    modes). The constant function in the INTEGRATED chart is ``G e_0 = 4 pi e_0``; the covector is ``e_0``; the mass is ``<e_0, 4 pi e_0> = 4 pi``;
    the pullback embeds ``4 pi e_0`` and the section ``e_0``, each times ``phi``.
    """
    from orpheus.numerics import frame_faces
    from orpheus.numerics.axis import Axis, VarianceChart
    from orpheus.numerics.axis_marginal import AxisRetractionOperator, AxisSectionOperator
    from orpheus.numerics.declaration import Coord
    from orpheus.numerics.factor import Factor, Kind, Subquotient, Variance
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.numerics.space import TensorSpace

    axis = Axis.of_basis(frame_faces.angular_frame(Quadrature.lebedev(order=7), 3).basis)
    n = int(np.prod(axis.shape))
    sk = Subquotient(axis.form.kernel.ann(), Coord(n, ()))  # type: ignore[union-attr]
    space = TensorSpace.of_axes(Factor(axis, Variance(Kind.MEASURE, VarianceChart.INTEGRATED), sk), _energy_factor())
    four_pi = 4.0 * np.pi
    e0 = np.zeros(axis.shape)  # the head is a (degree, order) grid: the constant is the mode (0, 0)
    e0[0, 0] = 1.0
    phi = np.array([1.0, 2.0, 3.0])
    section = AxisSectionOperator.of(space, axis.label)
    np.testing.assert_allclose(section.mass, four_pi, rtol=1e-12)
    np.testing.assert_allclose(np.asarray(AxisRetractionOperator.of(space, axis.label).H.apply(phi)), np.multiply.outer(four_pi * e0, phi), rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(np.asarray(section.apply(phi)), np.multiply.outer(e0, phi), rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize(("chart_name", "constant"), [("INTEGRATED", V), ("DENSITY", np.ones(4))])
def test_a_nodal_function_slot_has_the_mass_of_the_measure(chart_name, constant):
    r"""A nodal ``Kind.FUNCTION`` slot, in either chart: the mass is ``sum V = 0.4 + 1.1 + 0.7 + 1.6 = 3.8`` (hand).

    In the INTEGRATED chart the constant function is the masses ``V`` and the covector is the DENSITY-chart unit ``1``: ``<1, V> = 3.8``. In the DENSITY chart
    the constant is ``1`` and the covector the masses ``V``: ``<V, 1> = 3.8``. The pullback embeds the constant, the section embeds it over 3.8.
    """
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.axis_marginal import AxisRetractionOperator, AxisSectionOperator
    from orpheus.numerics.factor import Kind

    space = _nodal_space(Kind.FUNCTION, VarianceChart[chart_name])
    phi = np.array([1.0, 2.0, 3.0])
    section = AxisSectionOperator.of(space, "spatial")
    np.testing.assert_allclose(section.mass, 3.8, rtol=1e-14)
    np.testing.assert_allclose(np.asarray(AxisRetractionOperator.of(space, "spatial").H.apply(phi)), np.outer(phi, constant), rtol=1e-14)
    np.testing.assert_allclose(np.asarray(section.apply(phi)), np.outer(phi, constant) / 3.8, rtol=1e-14)


@pytest.mark.parametrize("kind_name", ["FUNCTION", "MEASURE"])
def test_a_formless_slot_integrates_by_counting(kind_name):
    r"""A formless axis (no measure, no form) of 4 cells, in the formless variance of either kind: the unit is ``1`` in both charts, so
    the retraction is the plain sum, the mass is the count 4 (hand), the pullback embeds ``1`` and the section ``1 / 4``.

    The ``FUNCTION`` slot is the formless variance whose chart equals the unit's (the covector read has no form to apply there); the ``MEASURE`` slot's chart is the
    other, which the section's and the pullback's read passes through with no partner form to ask for.
    """
    from orpheus.numerics.axis import Axis, BasisKind, Declared, VarianceChart
    from orpheus.numerics.axis_marginal import AxisRetractionOperator, AxisSectionOperator
    from orpheus.numerics.factor import Factor, Kind
    from orpheus.numerics.metric import NoForm
    from orpheus.numerics.space import TensorSpace

    axis = Axis("cells", (4,), origin=Declared(BasisKind.NODAL, NoForm()))  # a bare ``Declared(NODAL)`` carries the identity form: formless needs ``NoForm()``
    _require(isinstance(axis.form, NoForm), "the fixture axis must be formless")
    space = TensorSpace.of_axes(Factor.whole_on(axis, Kind[kind_name], VarianceChart.DENSITY), _energy_factor())
    x = np.random.default_rng(8).uniform(0.2, 2.0, (4, 3))
    phi = np.array([1.0, 2.0, 3.0])
    section = AxisSectionOperator.of(space, "cells")
    np.testing.assert_allclose(np.asarray(AxisRetractionOperator.of(space, "cells").apply(x)), x.sum(axis=0), rtol=1e-14)
    np.testing.assert_allclose(section.mass, 4.0, rtol=1e-14)
    np.testing.assert_allclose(np.asarray(AxisRetractionOperator.of(space, "cells").H.apply(phi)), np.multiply.outer(np.ones(4), phi), rtol=1e-14)
    np.testing.assert_allclose(np.asarray(section.apply(phi)), np.multiply.outer(np.ones(4), phi) / 4.0, rtol=1e-14)


# ---------------------------------------------------------------- row 9 (A2-6): the zero mass is refused where it is read


def test_a_zero_mass_is_refused_where_the_mass_is_read():
    r"""Weights ``(0.1, 0.2, -0.3)`` sum to 0 in the reals; as doubles their correctly rounded sum is ``2.8e-17``, round-off of the terms'
    scale ``0.6`` (``64 eps * 0.6 = 8.5e-15``). That mass is ZERO: the read of ``section.mass`` raises, so neither ``apply`` nor ``of`` (nor a
    caller of the private ``_lift``) divides by it; the retraction over the same axis stays legal.
    """
    from orpheus.geometry.manifold import RealSpace
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.axis_marginal import AxisRetractionOperator, AxisSectionOperator, _lift
    from orpheus.numerics.factor import Kind, Factor, Subquotient, Variance
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.measure import DiscreteMeasure
    from orpheus.numerics.space import TensorSpace

    weights = np.array([0.1, 0.2, -0.3])
    axis = Axis.of_measure(DiscreteMeasure(nodes=np.arange(3, dtype=float)[:, None], weights=weights, support=RealSpace(1)), "signed")
    space = TensorSpace.of_axes(_energy_factor(), Factor(axis, Variance(Kind.MEASURE, VarianceChart.DENSITY), Subquotient.whole(3)))
    x = np.random.default_rng(6).uniform(0.2, 2.0, (3, 3))
    np.testing.assert_allclose(np.asarray(AxisRetractionOperator.of(space, "signed").apply(x)), (x * weights).sum(axis=1), atol=1e-14)
    section = _lift(space, "signed").section
    for call in (lambda: section.mass, lambda: section.apply(np.ones(3)), lambda: AxisSectionOperator.of(space, "signed")):
        with pytest.raises(ValueError, match="zero total weight"):
            call()


# ---------------------------------------------------------------- row 10 (A2-7): the enum's old home


def _variance_chart_readers_of(module: str, relative: tuple[str, ...]) -> list[str]:
    r"""``file:line`` of every import of ``VarianceChart`` from ``module`` (dotted, or relative as ``relative`` names it) and every attribute read
    ``<alias>.VarianceChart`` of that module's alias, over ``orpheus/``, ``tests/`` and ``tools/`` (``ast``; a file that does not parse raises)."""
    import ast
    from pathlib import Path

    root = Path(__file__).resolve().parents[3]
    last = module.rsplit(".", 1)[1]
    found: list[str] = []
    for top in ("orpheus", "tests", "tools"):
        for path in sorted((root / top).rglob("*.py")):
            tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
            aliases: set[str] = set()
            for node in ast.walk(tree):
                if isinstance(node, ast.ImportFrom):
                    names = {a.name for a in node.names}
                    from_module = node.module == module or (node.level > 0 and node.module in relative)
                    if from_module and "VarianceChart" in names:
                        found.append(f"{path.relative_to(root)}:{node.lineno}")
                    if node.module == module.rsplit(".", 1)[0] and last in names:
                        aliases |= {a.asname or a.name for a in node.names if a.name == last}
                elif isinstance(node, ast.Import):
                    aliases |= {a.asname for a in node.names if a.name == module and a.asname}
            for node in ast.walk(tree):
                if isinstance(node, ast.Attribute) and node.attr == "VarianceChart":
                    value = node.value
                    if (isinstance(value, ast.Name) and value.id in aliases) or (isinstance(value, ast.Attribute) and value.attr == last):
                        found.append(f"{path.relative_to(root)}:{node.lineno}")
    return found


def test_no_one_reads_the_chart_enum_from_its_old_home():
    r"""``VarianceChart`` lives in ``orpheus.numerics.axis``: 0 imports of it from ``orpheus.numerics.factor`` (dotted, or ``from .factor`` inside the
    package) and 0 attribute reads ``factor.VarianceChart``. The positive control: the same walk, pointed at ``axis``, finds the imports."""
    old = _variance_chart_readers_of("orpheus.numerics.factor", ("factor",))
    _require(not old, f"VarianceChart is read from orpheus.numerics.factor at {old}")
    home = _variance_chart_readers_of("orpheus.numerics.axis", ("axis",))
    _require(len(home) >= 100, f"the walk finds only {len(home)} imports from orpheus.numerics.axis: it cannot see the old home either")
