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
and a singular head, where a frame head re-charted to DENSITY builds the section and the pullback with the representative orthogonal to the kernel as it builds the retraction; (7) a full-rank
frame head in the DENSITY chart, against hand literals; (8) the section and the pullback on the slot types a nodal density slot does not exercise (a
Legendre head, a spherical-harmonic head on its kernel quotient, a nodal function slot, a formless slot); (9) a zero mass is refused where the mass is
read; (10) no reader takes the chart enum from ``orpheus.numerics.factor``; (11) a slot of a
singular head without a kernel has a unique constant, and a quotient by named coordinates is built; (12) a dense full-rank head; (13) the embedded constant synthesises to 1 at the nodes; (14) the cached
covector and embedded constant are read-only; (17) the section and the pullback over a singular head are built (#776, the retired refusal of #774): the representative is the one orthogonal to the kernel
and the head's own Riesz image, a kernel shift moves no mass byte and no function at the nodes, and moves the coordinates.

Imports: ``numerics`` plus ``orpheus.geometry.manifold.RealSpace`` (a discrete measure needs its support), as the sibling gates of this directory do.

Exact on any host: every row compares a computation with a hand sum and stores no bytes, and the one byte comparison of two routes (row 17) compares one body with itself.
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


@pytest.mark.foundation
def test_the_index_sets_are_the_two_classes():
    """N12 C5 (the five origin arms retired): an axis stores ``Points`` or ``Coefficients``; the chart a unit is written in is stated by the coefficient class (a field) and is the DENSITY chart of every point set."""
    import dataclasses

    from orpheus.numerics.axis import Axis, Coefficients, VarianceChart
    from orpheus.numerics.measure import Points

    _require("unit_chart" in {f.name for f in dataclasses.fields(Coefficients)}, "a coefficient index set must state its unit_chart")
    _require("unit_chart" not in {f.name for f in dataclasses.fields(Points)}, "a point set states no chart: its unit is the point values")
    _require(Axis.on_finite_set("s", (3,)).unit_chart is VarianceChart.DENSITY, "the unit of a point set is written in the DENSITY chart")


@pytest.mark.l0
def test_nodal_arms_write_the_unit_in_the_density_chart():
    from orpheus.numerics.axis import Axis, BasisKind
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.metric import DiagonalMetric
    from orpheus.numerics.quadrature import Quadrature

    axes = (
        _nodal_axis(),
        Axis.of_quadrature(Quadrature.gauss_legendre(n_ordinates=8)),
        Axis.on_finite_set("cells", (4,), DiagonalMetric(V)),
    )
    for axis in axes:
        assert axis.unit_chart is VarianceChart.DENSITY, type(axis.index_set).__name__
        np.testing.assert_array_equal(axis.unit, np.ones(axis.shape))  # the values of the constant function 1


@pytest.mark.l0
def test_frame_head_writes_the_unit_in_the_integrated_chart():
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.quadrature import Quadrature

    for quadrature, degree in ((Quadrature.gauss_legendre(n_ordinates=8), 3), (Quadrature.folded_product(4, 4), 2), (Quadrature.lebedev(order=7), 3)):
        _, head, label, w, phi, _, _ = _frame_head(quadrature, degree)
        axis = head.axis(label)
        assert axis.unit_chart is VarianceChart.INTEGRATED
        np.testing.assert_allclose(np.asarray(axis.unit).ravel(), phi.T @ w, rtol=1e-12, atol=1e-13)  # the moments of 1: sum_n w_n Phi_nj


@pytest.mark.l0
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


@pytest.mark.l0
@pytest.mark.catches("ERR-128")
@pytest.mark.verifies("spaces-unit-chart-conversion")
def test_nodal_axis_integrated_slot_reads_the_coordinates_as_masses():
    from orpheus.numerics.factor import Kind
    from orpheus.numerics.axis import VarianceChart

    f = np.random.default_rng(3).uniform(0.2, 2.0, (3, 4))
    for kind in (Kind.MEASURE, Kind.FUNCTION):
        got = _retract(_nodal_space(kind, VarianceChart.INTEGRATED), "spatial", f * V)  # coordinates are the cell integrals
        np.testing.assert_allclose(got, (f * V).sum(axis=1), rtol=1e-14)
        control = _retract(_nodal_space(kind, VarianceChart.DENSITY), "spatial", f)
        np.testing.assert_allclose(control, (f * V).sum(axis=1), rtol=1e-14)


@pytest.mark.l0
@pytest.mark.catches("ERR-128")
@pytest.mark.verifies("spaces-unit-chart-covector")
def test_the_retraction_is_chart_invariant_on_a_nodal_axis():
    from orpheus.numerics.factor import Kind
    from orpheus.numerics.axis import VarianceChart

    f = np.random.default_rng(3).uniform(0.2, 2.0, (3, 4))
    dens = _nodal_space(Kind.MEASURE, VarianceChart.DENSITY)
    a = _retract(dens.riesz(on=("spatial",)), "spatial", np.asarray(dens.flat_on(f, ("spatial",))))
    np.testing.assert_allclose(a, _retract(dens, "spatial", f), rtol=1e-14)


@pytest.mark.l0
@pytest.mark.catches("ERR-128")
@pytest.mark.verifies("spaces-unit-chart-covector")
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


@pytest.mark.l0
@pytest.mark.catches("ERR-128")
@pytest.mark.verifies("spaces-unit-chart-covector")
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


@pytest.mark.l0
@pytest.mark.catches("ERR-128")
@pytest.mark.verifies("spaces-unit-chart-covector")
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


@pytest.mark.l0
@pytest.mark.catches("ERR-128")
@pytest.mark.verifies("spaces-unit-chart-covector")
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


@pytest.mark.l0
@pytest.mark.catches("ERR-128")
@pytest.mark.verifies("spaces-unit-chart-covector")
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


@pytest.mark.l0
@pytest.mark.catches("ERR-128")
@pytest.mark.verifies("spaces-unit-chart-covector")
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


@pytest.mark.l0
@pytest.mark.catches("ERR-128")
@pytest.mark.verifies("spaces-unit-chart-covector")
def test_deficient_head_integrates_in_either_chart():
    from orpheus.numerics.quadrature import Quadrature

    _, head, label, w, _, moments, psi = _frame_head(Quadrature.gauss_legendre(n_ordinates=4), 5)  # 6 modes on 4 points: rank 4
    truth = float((w * psi).sum())
    coefficients = np.asarray(head.flat_on(moments, (label,)))
    np.testing.assert_allclose(_retract(_with_energy(head), label, np.multiply.outer(moments, np.ones(3))), truth * np.ones(3), rtol=1e-12)
    np.testing.assert_allclose(_retract(_with_energy(head.riesz()), label, np.multiply.outer(coefficients, np.ones(3))), truth * np.ones(3), rtol=1e-12)
    np.testing.assert_allclose(_integral_of(_with_energy(head.riesz()), np.multiply.outer(coefficients, np.ones(3))), 3.0 * truth, rtol=1e-12)


@pytest.mark.l0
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


# ---------------------------------------------------------------- row 6: the section and the pullback in the slot's chart


@pytest.mark.l0
@pytest.mark.catches("ERR-128")
@pytest.mark.verifies("spaces-unit-chart-conversion")
@pytest.mark.verifies("spaces-unit-chart-mass")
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


@pytest.mark.l0
def test_section_mass_on_the_density_slot_is_unchanged():
    from orpheus.numerics.axis_marginal import AxisSectionOperator
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.factor import Kind

    np.testing.assert_allclose(AxisSectionOperator.of(_nodal_space(Kind.MEASURE, VarianceChart.DENSITY), "spatial").mass, 3.8, rtol=1e-14)


@pytest.mark.l0
@pytest.mark.catches("ERR-128")
@pytest.mark.parametrize("fixture", ["GL4 L5", "folded(4,4) L2", "lebedev7 L3"])
def test_a_singular_head_re_charted_to_density_integrates_and_builds_its_section_and_its_pullback(fixture):
    r"""A frame head of a SINGULAR Gram (the Gram's rank is 4 of 6, 5 of 15, 16 of 28 modes) re-charted to DENSITY: the retraction integrates, and the pullback and the section are built
    (the refusal of #774 is retired: the representative is the one orthogonal to the kernel, gated in row 17). Hand: the pullback embeds the constant, whose synthesis is 1 at the nodes, so
    the retraction of the pullback of ``phi`` is ``phi`` times the mass ``sum w`` (the rule's total weight)."""
    from orpheus.numerics.axis_marginal import AxisRetractionOperator, AxisSectionOperator, _lift

    head, label, w, phi_matrix, psi = _singular_head(fixture)
    moments = (phi_matrix.T @ (w * psi)).reshape(head.axis(label).shape)
    space = _with_energy(head.riesz())
    x = np.multiply.outer(np.asarray(head.flat_on(moments, (label,))), np.ones(3))
    np.testing.assert_allclose(_retract(space, label, x), float((w * psi).sum()) * np.ones(3), rtol=1e-12)
    pullback = AxisRetractionOperator.of(space, label).H
    section = AxisSectionOperator.of(space, label)
    _require(section is _lift(space, label).section, "the section is the memoised one")
    np.testing.assert_allclose(_retract(space, label, np.asarray(pullback.apply(np.ones(3)))), float(w.sum()) * np.ones(3), rtol=1e-12)
    np.testing.assert_allclose(section.mass, float(w.sum()), rtol=1e-12)


# ---------------------------------------------------------------- row 7: a full-rank head in the density chart


def _gl_head(n_ordinates, degree):
    from orpheus.numerics.quadrature import Quadrature

    return _frame_head(Quadrature.gauss_legendre(n_ordinates=n_ordinates), degree)


@pytest.mark.l0
@pytest.mark.catches("ERR-128")
@pytest.mark.verifies("spaces-unit-chart-conversion")
@pytest.mark.verifies("spaces-unit-chart-mass")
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


# ---------------------------------------------------------------- row 8: the section and the pullback on every slot type


@pytest.mark.l0
@pytest.mark.catches("ERR-128")
@pytest.mark.verifies("spaces-unit-chart-mass")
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


@pytest.mark.l0
@pytest.mark.catches("ERR-128")
@pytest.mark.verifies("spaces-unit-chart-mass")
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


@pytest.mark.l0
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


@pytest.mark.l0
@pytest.mark.parametrize("kind_name", ["FUNCTION", "MEASURE"])
def test_a_formless_slot_integrates_by_counting(kind_name):
    r"""A formless axis (no measure, no form) of 4 cells, in the formless variance of either kind: the unit is ``1`` in both charts, so
    the retraction is the plain sum, the mass is the count 4 (hand), the pullback embeds ``1`` and the section ``1 / 4``.

    The ``FUNCTION`` slot is the formless variance whose chart equals the unit's (the covector read has no form to apply there); the ``MEASURE`` slot's chart is the
    other, which the section's and the pullback's read passes through with no partner form to ask for.
    """
    from orpheus.numerics.axis import Axis, BasisKind, VarianceChart
    from orpheus.numerics.axis_marginal import AxisRetractionOperator, AxisSectionOperator
    from orpheus.numerics.factor import Factor, Kind
    from orpheus.numerics.metric import NoForm
    from orpheus.numerics.space import TensorSpace

    axis = Axis.on_finite_set("cells", (4,), NoForm())  # a bare ``Declared(NODAL)`` carries the identity form: formless needs ``NoForm()``
    _require(isinstance(axis.form, NoForm), "the fixture axis must be formless")
    space = TensorSpace.of_axes(Factor.whole_on(axis, Kind[kind_name], VarianceChart.DENSITY), _energy_factor())
    x = np.random.default_rng(8).uniform(0.2, 2.0, (4, 3))
    phi = np.array([1.0, 2.0, 3.0])
    section = AxisSectionOperator.of(space, "cells")
    np.testing.assert_allclose(np.asarray(AxisRetractionOperator.of(space, "cells").apply(x)), x.sum(axis=0), rtol=1e-14)
    np.testing.assert_allclose(section.mass, 4.0, rtol=1e-14)
    np.testing.assert_allclose(np.asarray(AxisRetractionOperator.of(space, "cells").H.apply(phi)), np.multiply.outer(np.ones(4), phi), rtol=1e-14)
    np.testing.assert_allclose(np.asarray(section.apply(phi)), np.multiply.outer(np.ones(4), phi) / 4.0, rtol=1e-14)


# ---------------------------------------------------------------- row 9: the zero mass is refused where it is read


@pytest.mark.l0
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


# ---------------------------------------------------------------- row 10: the enum's old home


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


@pytest.mark.foundation
def test_no_one_reads_the_chart_enum_from_its_old_home():
    r"""``VarianceChart`` lives in ``orpheus.numerics.axis``: 0 imports of it from ``orpheus.numerics.factor`` (dotted, or ``from .factor`` inside the
    package) and 0 attribute reads ``factor.VarianceChart``. The positive control: the same walk, pointed at ``axis``, finds the imports."""
    old = _variance_chart_readers_of("orpheus.numerics.factor", ("factor",))
    _require(not old, f"VarianceChart is read from orpheus.numerics.factor at {old}")
    home = _variance_chart_readers_of("orpheus.numerics.axis", ("axis",))
    _require(len(home) >= 100, f"the walk finds only {len(home)} imports from orpheus.numerics.axis: it cannot see the old home either")


# ---------------------------------------------------------------- row 11: a slot of a singular head without a kernel has a unique constant


def _lebedev_head():
    from orpheus.numerics.quadrature import Quadrature

    return _frame_head(Quadrature.lebedev(order=7), 3)


@pytest.mark.l0
@pytest.mark.catches("ERR-128")
@pytest.mark.verifies("spaces-unit-chart-conversion")
@pytest.mark.verifies("spaces-unit-chart-mass")
def test_a_slot_without_a_kernel_on_a_singular_head_embeds_the_unique_constant():
    r"""The Lebedev rule of order 7 at degree 3 has a singular Gram (12 of 28 modes are in its kernel), but the slot ``S = the 16 live coordinates``,
    ``K = 0`` is an ordinary space: its form is invertible, so the constant function has ONE coordinate vector in it.

    Hand derivation. The constant function is the mode ``(0, 0)`` with coefficient 1, so ``u_D = e_0`` (index 0 is live). The rule integrates the
    sphere, ``sum w = 4 pi``, and the covector of a DENSITY slot is the unit ``u_I = Phi^T w``, with ``<u_I, e_0> = sum_n w_n Phi_{n0} = sum w = 4 pi``:
    the mass is ``4 pi``, the pullback embeds ``e_0 (x) phi`` and the section ``e_0 / (4 pi) (x) phi``.
    """
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.axis_marginal import AxisRetractionOperator, AxisSectionOperator
    from orpheus.numerics.declaration import Coord
    from orpheus.numerics.factor import Factor, Kind, Subquotient, Variance
    from orpheus.numerics.space import TensorSpace

    _, head, label, _, _, _, _ = _lebedev_head()
    axis = head.axis(label)
    n = int(np.prod(axis.shape))
    dead = set(axis.form.kernel.indices)  # type: ignore[union-attr]
    live = tuple(i for i in range(n) if i not in dead)
    _require(len(live) == 16 and 0 in live, f"the fixture must hold 16 live coordinates including the constant's: {live}")
    factor = Factor(axis, Variance(Kind.MEASURE, VarianceChart.DENSITY), Subquotient(Coord(n, live), Coord(n, ())))
    space = TensorSpace.of_axes(factor, _energy_factor())
    four_pi = 4.0 * np.pi
    e0 = np.zeros(axis.shape)
    e0[0, 0] = 1.0
    phi = np.array([1.0, 2.0, 3.0])
    section = AxisSectionOperator.of(space, label)
    np.testing.assert_allclose(section.mass, four_pi, rtol=1e-12)
    np.testing.assert_allclose(np.asarray(AxisRetractionOperator.of(space, label).H.apply(phi)), np.multiply.outer(e0, phi), rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(np.asarray(section.apply(phi)), np.multiply.outer(e0, phi) / four_pi, rtol=1e-12, atol=1e-12)


@pytest.mark.l0
@pytest.mark.verifies("spaces-unit-chart-conversion")
@pytest.mark.verifies("spaces-unit-chart-mass")
@pytest.mark.catches("ERR-128")
def test_a_quotient_by_a_named_coordinate_on_a_full_rank_head_is_built():
    r"""Value pin: a slot the refusal of #774 never reached keeps its value. The head of Gauss-Legendre 8 at degree 3 has a full-rank Gram; its DENSITY slot quotiented by the
    coordinate 3 (``K = {3}``, ``S`` everything) is answered with the representative that is zero on ``K``. Hand: the constant is ``e_0``, the covector
    ``u_I = (2, 0, 0, 0)``, the mass ``<u_I, e_0> = 2``."""
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.axis_marginal import AxisRetractionOperator, AxisSectionOperator
    from orpheus.numerics.declaration import Coord
    from orpheus.numerics.factor import Factor, Kind, Subquotient, Variance
    from orpheus.numerics.space import TensorSpace

    _, head, label, _, _, _, _ = _gl_head(8, 3)
    factor = Factor(head.axis(label), Variance(Kind.MEASURE, VarianceChart.DENSITY), Subquotient(Coord(4, (0, 1, 2, 3)), Coord(4, (3,))))
    space = TensorSpace.of_axes(factor, _energy_factor())
    phi = np.array([1.0, 2.0, 3.0])
    e0 = np.array([1.0, 0.0, 0.0, 0.0])
    section = AxisSectionOperator.of(space, label)
    np.testing.assert_allclose(section.mass, 2.0, rtol=1e-13)
    np.testing.assert_allclose(np.asarray(AxisRetractionOperator.of(space, label).H.apply(phi)), np.multiply.outer(e0, phi), rtol=1e-13, atol=1e-13)


# ---------------------------------------------------------------- row 12: a dense full-rank head in the density chart


def _equispaced_legendre_frame(degree, n=8):
    r"""The equal-weight rule on ``n`` equispaced nodes of ``(-1, 1)``, declared on the orbit space it lives on: the one full-rank head whose Gram is DENSE
    (``n = 8``, degree 3: off-diagonal 0.222). Built as ``tests/gates/numerics/test_frame.py::_equispaced_legendre_frame``."""
    from orpheus.geometry.manifold import SPHERE
    from orpheus.geometry.symmetry import SubgroupOfO3
    from orpheus.numerics import frame_faces
    from orpheus.numerics.measure import DiscreteMeasure
    from orpheus.numerics.quadrature import Quadrature

    mu = np.linspace(-1.0, 1.0, n + 2)[1:-1]
    weights = np.full(mu.size, 2.0 / mu.size)
    return frame_faces.angular_frame(Quadrature._on_fibration(DiscreteMeasure(nodes=mu, weights=weights, support=SPHERE.quotient(SubgroupOfO3.O2("x")))), degree)


@pytest.mark.l0
@pytest.mark.catches("ERR-128")
@pytest.mark.verifies("spaces-unit-chart-conversion")
@pytest.mark.verifies("spaces-unit-chart-mass")
def test_a_dense_full_rank_head_in_the_density_chart_embeds_the_coefficients_of_one():
    r"""The equispaced-8 Legendre head at degree 3, whose Gram ``G = Phi^T W Phi`` is dense: the constant function in the DENSITY chart is ``e_0``.

    Hand derivation. Mode 0 is ``P_0 = 1``, so ``G e_0 = Phi^T W (Phi e_0) = Phi^T W 1 = Phi^T w = u_I``: whatever the off-diagonal entries of ``G``,
    ``u_D = G^{-1} u_I = e_0``. The covector of the DENSITY slot is ``u_I`` and ``<u_I, e_0> = u_I[0] = sum_n w_n = 8 * (2 / 8) = 2``. The pullback
    embeds ``e_0 (x) phi`` and the section ``e_0 / 2 (x) phi``. The head's inverse face is a ``DenseMetric.flipped()`` (not the diagonal pseudo-inverse).
    """
    from orpheus.numerics import frame_faces
    from orpheus.numerics.axis_marginal import AxisRetractionOperator, AxisSectionOperator
    from orpheus.numerics.metric import DenseMetric

    head = frame_faces.basis_space(_equispaced_legendre_frame(3))
    label = head.labels[0]
    _require(isinstance(head.factors[0]._induced, DenseMetric), "the fixture's form must be dense")  # type: ignore[attr-defined]
    space = _with_energy(head.riesz())
    e0 = np.array([1.0, 0.0, 0.0, 0.0])
    phi = np.array([1.0, 2.0, 3.0])
    section = AxisSectionOperator.of(space, label)
    np.testing.assert_allclose(section.mass, 2.0, rtol=1e-13)
    np.testing.assert_allclose(np.asarray(AxisRetractionOperator.of(space, label).H.apply(phi)), np.multiply.outer(e0, phi), rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(np.asarray(section.apply(phi)), np.multiply.outer(e0, phi) / 2.0, rtol=1e-12, atol=1e-12)


# ---------------------------------------------------------------- row 13: the embedded constant is the constant function


def _synthesis_matrix(frame, axis):
    n = int(np.prod(axis.shape))
    return np.stack([np.asarray(frame.basis.synthesize(np.eye(n)[k].reshape(axis.shape), frame.table)).ravel() for k in range(n)], axis=1)


@pytest.mark.l0
def test_the_density_chart_constant_synthesises_to_one_at_the_nodes():
    r"""The discriminating row of the law ``G u_D = u_I``: that law holds by linear algebra on every head a frame builds (``u_I = Phi^T w`` lies in the range of
    ``G = Phi^T W Phi``, so ``G G^+ u_I = u_I``), whether or not the constant is in the span, so the law holds for the correct value on every head a frame builds and cannot tell a head that spans 1 from one that
    does not (it does redden a bare ``u``, ``G u`` or ``diag^-1`` on a dense head, and it is not added: where the head spans the constant this row implies it, and both flag the
    same wrong candidates on the six heads probed). What sees every case is the value of the function the coordinates synthesise: ``Phi u_D = 1`` at every node. Read on the full-rank, the dense, and the three singular heads
    (the kernel-orthogonal representative synthesises to 1 as every representative does). Control, by hand: a head whose span is the single generator
    ``f = (1, ..., 6)`` under the weights ``w = (1, 2, 1, 3, 0.5, 1.5)`` lacks the constant, and its ``u_D`` synthesises to the projection of 1 on
    ``f``: ``c f`` with ``c = sum w f / sum w f^2 = 31.5 / 132.5``, which is not 1."""
    from orpheus.numerics import frame_faces
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.basis.orthonormal_span_basis import OrthonormalSpanBasis
    from orpheus.numerics.frame import GalerkinFrame
    from orpheus.numerics.measure import DiscreteMeasure
    from orpheus.numerics.quadrature import Quadrature

    frames = {
        "GL8 L3": frame_faces.angular_frame(Quadrature.gauss_legendre(n_ordinates=8), 3),
        "equispaced8 L3 (dense)": _equispaced_legendre_frame(3),
        "GL4 L5 (singular)": frame_faces.angular_frame(Quadrature.gauss_legendre(n_ordinates=4), 5),
        "folded(4,4) L2 (singular)": frame_faces.angular_frame(Quadrature.folded_product(4, 4), 2),
        "lebedev7 L3 (singular)": frame_faces.angular_frame(Quadrature.lebedev(order=7), 3),
    }
    for name, frame in frames.items():
        head = frame_faces.basis_space(frame)
        axis = head.axis(head.labels[0])
        density_factor = head.riesz().factors[0]
        u_d = np.asarray(density_factor.unit_in(VarianceChart.DENSITY)).ravel()
        synthesised = _synthesis_matrix(frame, axis) @ u_d
        np.testing.assert_allclose(synthesised, np.ones_like(synthesised), atol=1e-12, err_msg=name)
    f = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
    w = np.array([1.0, 2.0, 1.0, 3.0, 0.5, 1.5])
    basis = OrthonormalSpanBasis.of_generators(f[:, None], w, label="unit_chart_no_constant")
    frame = GalerkinFrame(basis, DiscreteMeasure(nodes=np.arange(6, dtype=float), weights=w, support=basis.domain))
    head = frame_faces.basis_space(frame)
    axis = head.axis(head.labels[0])
    u_d = np.asarray(head.riesz().factors[0].unit_in(VarianceChart.DENSITY)).ravel()
    synthesised = _synthesis_matrix(frame, axis) @ u_d
    np.testing.assert_allclose(synthesised, (31.5 / 132.5) * f, rtol=1e-12)
    _require(not np.allclose(synthesised, 1.0, atol=1e-3), "the control head lacks the constant: its constant must not synthesise to 1")


# ---------------------------------------------------------------- row 14: the cached arrays are read-only


@pytest.mark.foundation
def test_the_cached_covector_and_embedded_constant_are_read_only():
    r"""``covector`` and ``_unit`` are cached on the retraction that the space's memo shares among all its holders: a write into either would change every
    later ``apply``. They refuse a write, on a nodal DENSITY slot, a nodal INTEGRATED slot and a frame head in either chart."""
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.axis_marginal import AxisRetractionOperator
    from orpheus.numerics.factor import Kind

    _, head, label, _, _, _, _ = _gl_head(8, 3)
    cases = [
        (_nodal_space(Kind.MEASURE, VarianceChart.DENSITY), "spatial"),
        (_nodal_space(Kind.MEASURE, VarianceChart.INTEGRATED), "spatial"),
        (_with_energy(head), label),
        (_with_energy(head.riesz()), label),
    ]
    for space, name in cases:
        retraction = AxisRetractionOperator.of(space, name)
        for array in (retraction.covector, retraction._unit):
            with pytest.raises(ValueError, match="read-only"):
                array[0] = 99.0


# ---------------------------------------------------------------- row 15: a slot whose space meets the form's kernel in 0 on a singular head


@pytest.mark.l0
@pytest.mark.verifies("spaces-unit-chart-conversion")
@pytest.mark.verifies("spaces-unit-chart-mass")
@pytest.mark.catches("ERR-128")
@pytest.mark.parametrize("quotient", [(3,), (1, 5)], ids=["K={live[3]}", "K={live[1],live[5]}"])
def test_a_named_coordinate_quotient_on_a_singular_head_is_built_like_the_full_rank_pins(quotient):
    r"""Lebedev 7 at degree 3: the Gram is singular (12 of 28 modes in its kernel), but the slot ``S`` = the 16 live coordinates meets that kernel in 0, so
    the form restricted to ``S`` is invertible. Quotienting it by one or two named LIVE coordinates (``K = {live[3]}``, ``K = {live[1], live[5]}``) is the object
    the full-rank named-coordinate pins build: no direction of the form's kernel lies in the slot, so the constant has one representative.

    Hand derivation. The live coordinates are sorted and ``live[0] = 0`` is the constant's mode, so ``K`` does not contain it and the representative that is zero on ``K``
    keeps ``u_D = e_0``. The covector of the DENSITY slot is ``u_I = Phi^T w``, ``<u_I, e_0> = sum w = 4 pi`` (the rule integrates the sphere), so the mass is ``4 pi``,
    the pullback embeds ``e_0 (x) phi``, the section ``e_0 / (4 pi) (x) phi``, and ``Phi u_D = 1`` at every node (the function of ``e_0`` is the constant).
    """
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.axis_marginal import AxisRetractionOperator, AxisSectionOperator
    from orpheus.numerics.declaration import Coord
    from orpheus.numerics.factor import Factor, Kind, Subquotient, Variance
    from orpheus.numerics.space import TensorSpace

    frame, head, label, _, _, _, _ = _lebedev_head()
    axis = head.axis(label)
    n = int(np.prod(axis.shape))
    dead = set(axis.form.kernel.indices)  # type: ignore[union-attr]
    live = tuple(i for i in range(n) if i not in dead)
    _require(live[0] == 0 and len(live) == 16, f"the fixture's live coordinates must be 16 and start at the constant's mode: {live}")
    named = Coord(n, tuple(sorted(live[j] for j in quotient)))
    space = TensorSpace.of_axes(Factor(axis, Variance(Kind.MEASURE, VarianceChart.DENSITY), Subquotient(Coord(n, live), named)), _energy_factor())
    four_pi = 4.0 * np.pi
    e0 = np.zeros(axis.shape)
    e0[0, 0] = 1.0
    phi = np.array([1.0, 2.0, 3.0])
    section = AxisSectionOperator.of(space, label)
    retraction = AxisRetractionOperator.of(space, label)
    np.testing.assert_allclose(section.mass, four_pi, rtol=1e-12)
    np.testing.assert_allclose(np.asarray(retraction.H.apply(phi)), np.multiply.outer(e0, phi), rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(np.asarray(section.apply(phi)), np.multiply.outer(e0, phi) / four_pi, rtol=1e-12, atol=1e-12)
    synthesised = _synthesis_matrix(frame, axis) @ np.asarray(retraction._unit)
    np.testing.assert_allclose(synthesised, np.ones_like(synthesised), atol=1e-12)


# ---------------------------------------------------------------- row 16: the zero floor takes the axis's scale, not the slot's


def _density_slot_space(frame_kind, selector):
    r"""A DENSITY slot of a frame head with the declared ``(S, K)``; returns ``(space, label)``. ``frame_kind`` names the head, ``selector`` the slot."""
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.declaration import Coord
    from orpheus.numerics.factor import Factor, Kind, Subquotient, Variance
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.numerics.space import TensorSpace

    from orpheus.numerics import frame_faces

    if frame_kind == "lebedev7":
        frame = frame_faces.angular_frame(Quadrature.lebedev(order=7), 3)
    else:
        frame = frame_faces.angular_frame(Quadrature.gauss_legendre(n_ordinates=8), 3)
    head = frame_faces.basis_space(frame)
    label = head.labels[0]
    axis = head.axis(label)
    n = int(np.prod(axis.shape))
    kernel = set(axis.form.kernel.indices) if frame_kind == "lebedev7" else set()  # type: ignore[union-attr]
    live = tuple(i for i in range(n) if i not in kernel)
    S, K = {"leb_live_K0": (live, (0,)), "gl8_K0": (tuple(range(n)), (0,)), "leb_zero_space": (live, live)}[selector]
    slot = Factor(axis, Variance(Kind.MEASURE, VarianceChart.DENSITY), Subquotient(Coord(n, S), Coord(n, K)))
    return TensorSpace.of_axes(slot, _energy_factor()), label


@pytest.mark.l0
@pytest.mark.parametrize("frame_kind, selector", [("lebedev7", "leb_live_K0"), ("gl8", "gl8_K0")], ids=["lebedev7 L3 S=live K={0}", "GL8 L3 S=whole K={0}"])
def test_a_slot_whose_quotient_removes_the_constant_has_no_section(frame_kind, selector):
    r"""The constant function's class in ``S/K`` is ZERO when its coordinate ``e_0`` (the mode of 1, index 0 on both heads) lies in ``K``: the representative that is zero on
    ``K`` is the zero vector, so ``<m, u_s> = 0`` exactly, as a mathematical statement. The code's value is ``u_s`` of order ``1e-16`` times the covector's ``4 pi`` (Lebedev, ``1.6e-31``)
    or ``2`` (GL8, ``1.8e-33``): round-off of the axis's scale, ``4 pi`` and ``2``. The section would divide by it (``|E phi|`` of ``1e15..1e16``), so the read of the mass refuses,
    as it refuses a signed measure's zero, and the retraction over the same axis stays legal."""
    from orpheus.numerics.axis_marginal import AxisRetractionOperator, AxisSectionOperator, _lift

    space, label = _density_slot_space(frame_kind, selector)
    AxisRetractionOperator.of(space, label)  # the retraction is legal
    section = _lift(space, label).section
    for call in (lambda: section.mass, lambda: AxisSectionOperator.of(space, label)):
        with pytest.raises(ValueError, match=r"zero total weight.*integration covector vanishing on the slot's embedded constant.*lying inside K"):
            call()


@pytest.mark.l0
def test_the_zero_space_refuses_with_its_own_cause():
    r"""``K`` = all of ``S`` (Lebedev 7 L3, S = K = the 16 live coordinates): the quotient ``S/K`` is the zero space, which holds no constant, so its mass is exactly 0 and the message
    says what the cause is: the zero space."""
    from orpheus.numerics.axis_marginal import AxisSectionOperator

    space, label = _density_slot_space("lebedev7", "leb_zero_space")
    with pytest.raises(ValueError, match=r"zero total weight.*zero space"):
        AxisSectionOperator.of(space, label)


@pytest.mark.l0
@pytest.mark.verifies("spaces-unit-chart-mass")
def test_a_small_but_genuine_mass_is_built():
    r"""Control: a nodal axis with weights ``(1, 1, 1, 1e-9)`` quotiented by the first three coordinates (``K = {0, 1, 2}``). The covector is the induced form applied to the
    unit, ``(0, 0, 0, 1e-9)``, the embedded constant is ``(1, 1, 1, 1)``, and the mass is ``1e-9`` exactly: nine orders below the axis's scale ``3 + 1e-9``, and genuine because the weight
    on the surviving coordinate is a single exact nonzero number, not a cancellation. The floor (``64 eps`` times the axis's scale, ``4e-14``) is below it, so the section is built and
    divides by ``1e-9``."""
    from orpheus.geometry.manifold import RealSpace
    from orpheus.numerics.axis import Axis, VarianceChart
    from orpheus.numerics.axis_marginal import AxisSectionOperator
    from orpheus.numerics.declaration import Coord
    from orpheus.numerics.factor import Factor, Kind, Subquotient, Variance
    from orpheus.numerics.measure import DiscreteMeasure
    from orpheus.numerics.space import TensorSpace

    weights = np.array([1.0, 1.0, 1.0, 1e-9])
    axis = Axis.of_measure(DiscreteMeasure(nodes=np.arange(4, dtype=float)[:, None], weights=weights, support=RealSpace(1)), "small")
    slot = Factor(axis, Variance(Kind.MEASURE, VarianceChart.DENSITY), Subquotient(Coord(4, (0, 1, 2, 3)), Coord(4, (0, 1, 2))))
    space = TensorSpace.of_axes(_energy_factor(), slot)
    section = AxisSectionOperator.of(space, "small")
    np.testing.assert_allclose(section.mass, 1e-9, rtol=1e-12)


@pytest.mark.l0
def test_the_zero_floor_is_in_the_axis_scale_not_its_square():
    r"""Witness for the floor's scale: weights ``(0.1, 0.2, -0.3) * 1e-20`` sum to 0 in the reals, and as doubles their correctly rounded sum is ``-1.88e-37`` (round-off of the
    terms). The axis's scale is ``sum |w| = 6e-21``, so the floor ``64 eps * 6e-21`` is ``8.5e-35`` and the mass ``1.9e-37`` is below it: refused. A floor of the squared scale
    would be ``64 eps * (6e-21)^2 = 5.1e-55``, below the round-off, and the section would be built and divide by ``1.9e-37``. (The unscaled row above cannot see this: its squared scale
    ``0.36`` still gives a floor ``5e-15`` over its round-off ``2.8e-17``.) No row pins the factor ``64`` or halves of it: the floor is a bound on the round-off of a sum of a few
    terms, and a mass within a factor 2 of it is, by the same bound, indistinguishable from round-off, so no natural witness separates ``32 eps`` from ``64 eps``."""
    from orpheus.geometry.manifold import RealSpace
    from orpheus.numerics.axis import Axis, VarianceChart
    from orpheus.numerics.axis_marginal import AxisSectionOperator
    from orpheus.numerics.factor import Factor, Kind, Subquotient, Variance
    from orpheus.numerics.measure import DiscreteMeasure
    from orpheus.numerics.space import TensorSpace

    weights = np.array([0.1, 0.2, -0.3]) * 1e-20
    axis = Axis.of_measure(DiscreteMeasure(nodes=np.arange(3, dtype=float)[:, None], weights=weights, support=RealSpace(1)), "tiny")
    space = TensorSpace.of_axes(_energy_factor(), Factor(axis, Variance(Kind.MEASURE, VarianceChart.DENSITY), Subquotient.whole(3)))
    with pytest.raises(ValueError, match="zero total weight"):
        AxisSectionOperator.of(space, "tiny")


# ---------------------------------------------------------------- row 17: the section and the pullback over a singular head are built (#776 item 1)

_SINGULAR_HEADS = ["GL4 L5", "folded(4,4) L2", "lebedev7 L3"]
_SINGULAR_VIEWS = ["riesz", "dual"]  # the two ways a head's density-chart slot is minted; both quotient by the kernel of the form


def _singular_head(fixture):
    r"""``(head, label, w, phi, psi)`` of a singular frame head (the Gram's rank is 4 of 6, 5 of 15, 16 of 28 modes)."""
    from orpheus.numerics.quadrature import Quadrature

    quadrature, degree = {"GL4 L5": (Quadrature.gauss_legendre(n_ordinates=4), 5), "folded(4,4) L2": (Quadrature.folded_product(4, 4), 2), "lebedev7 L3": (Quadrature.lebedev(order=7), 3)}[fixture]
    _, head, label, w, phi, _, psi = _frame_head(quadrature, degree)
    return head, label, w, phi, psi


def _density_view(head, view):
    return _with_energy(head.riesz() if view == "riesz" else head.dual())


def _gram_kernel(phi, w):
    r"""An orthonormal basis (columns) of the kernel of the Gram ``Phi^T W Phi``, from its eigendecomposition: structurally independent of the production form's own kernel declaration."""
    gram = phi.T @ (w[:, None] * phi)
    values, vectors = np.linalg.eigh(gram)
    return vectors[:, values < 1e-12 * values.max()]


def _seeded_marginal(head, view, label, constant):
    r"""The marginal of a fresh space whose retraction holds ``constant`` as its embedded constant (the cached value seeded before the first read, so the shifted constant, not the code's, is what the row reads)."""
    from orpheus.numerics.axis_marginal import _lift

    space = _density_view(head, view)
    marginal = _lift(space, label)
    marginal.retraction.__dict__["_unit"] = constant
    return marginal


@pytest.mark.l0
@pytest.mark.catches("ERR-128")
@pytest.mark.verifies("spaces-unit-chart-conversion")
@pytest.mark.verifies("spaces-unit-chart-mass")
@pytest.mark.parametrize("view", _SINGULAR_VIEWS)
@pytest.mark.parametrize("fixture", _SINGULAR_HEADS)
def test_the_section_and_the_pullback_over_a_singular_head_are_built(fixture, view):
    r"""A DENSITY slot of a singular frame head, which quotients by the kernel of the Gram (``riesz`` of the head and ``dual`` of it): the section and the pullback are built, with
    the one representative the slot's Riesz map returns.

    Hand derivation. The mass is ``<m, u_s> = u_D^T G u_D = u_I^T G^+ u_I`` whatever the representative, and ``u_I = Phi^T w`` on a head whose first mode is the constant: the rule's total
    weight ``sum w`` (``<u_I, G^+ u_I> = sum w``, the constant function being in the head's span). ``R E phi = phi`` and ``E`` writes ``u_s phi / mass``, ``R^dagger`` writes ``u_s phi``."""
    from orpheus.numerics.axis_marginal import AxisRetractionOperator, AxisSectionOperator

    head, label, w, _, _ = _singular_head(fixture)
    space = _density_view(head, view)
    section = AxisSectionOperator.of(space, label)
    retraction = AxisRetractionOperator.of(space, label)
    np.testing.assert_allclose(section.mass, float(np.sum(w)), rtol=1e-12)
    unit = np.asarray(retraction._unit)
    shape = head.axis(label).shape
    phi_e = np.array([1.0, 2.0, 3.0])
    np.testing.assert_allclose(np.asarray(retraction.H.apply(phi_e)), np.multiply.outer(unit.reshape(shape), phi_e), rtol=0, atol=0)
    np.testing.assert_allclose(np.asarray(section.apply(phi_e)), np.multiply.outer(unit.reshape(shape), phi_e) / section.mass, rtol=1e-15, atol=0)
    np.testing.assert_allclose(_retract(space, label, np.asarray(section.apply(phi_e))), phi_e, rtol=1e-13)  # R o E = id to round-off


@pytest.mark.l0
@pytest.mark.catches("ERR-128")
@pytest.mark.verifies("spaces-unit-chart-conversion")
@pytest.mark.parametrize("view", _SINGULAR_VIEWS)
@pytest.mark.parametrize("fixture", _SINGULAR_HEADS)
def test_the_representative_is_orthogonal_to_the_kernel_and_is_the_riesz_image(fixture, view):
    r"""The embedded constant of a singular head's density slot is the representative orthogonal to the form's kernel: its inner product with each kernel direction (the kernel of the Gram
    ``Phi^T W Phi``, from its eigendecomposition) is round-off, and it is byte-equal to what the head's own Riesz map returns for the integrated unit (``head.flat_on(unit, (label,))``, the
    minimum-norm image ``G^+ u_I`` that the integration covector, ``integral`` and the retraction's transpose already ship). Byte equality is expected on every host because the two routes are one
    computation: both read the ONE inverse of the head's Gram (computed once, when the stated matrix is admitted; a flipped form holds the same pair, so both routes
    hand the same array) and act with it through the one body of a dense form's action (``metric._dense_block_action``), the whole-element verb on the embedded side and the positioned block on the Riesz side; the spy row
    ``w1/test_dense_form_one_action_body.py`` asserts that structure and says which leg differs if one does.
    The production slots are gated by orthogonality and the function alone. It synthesises to 1 at the nodes."""
    from orpheus.numerics.axis_marginal import AxisRetractionOperator

    head, label, w, phi, _ = _singular_head(fixture)
    space = _density_view(head, view)
    axis = head.axis(label)
    unit = np.asarray(AxisRetractionOperator.of(space, label)._unit)  # the first read of the embedded constant
    kernel = _gram_kernel(phi, w)
    _require(kernel.shape[1] == axis.form.kernel.dim > 0, f"{fixture}: the oracle kernel ({kernel.shape[1]}) must be the declared one ({axis.form.kernel.dim})")
    np.testing.assert_allclose(kernel.T @ unit, 0.0, atol=1e-12)
    riesz_image = np.asarray(head.flat_on(np.asarray(axis.unit).reshape(axis.shape), (label,))).ravel()
    _require(unit.tobytes() == riesz_image.tobytes(), f"{fixture}: the embedded constant is not byte-equal to the Riesz image of the unit")
    np.testing.assert_allclose(phi @ unit, np.ones(phi.shape[0]), atol=1e-12)


@pytest.mark.l0
@pytest.mark.catches("ERR-128")
@pytest.mark.verifies("spaces-unit-chart-mass")
@pytest.mark.parametrize("view", _SINGULAR_VIEWS)
@pytest.mark.parametrize("fixture", _SINGULAR_HEADS)
def test_a_kernel_shift_of_the_representative_moves_no_mass_and_no_function(fixture, view):
    r"""The coset is a coset: ``u_s + a k`` for ``k`` in the kernel (``a = 0.37``, ``k`` a unit kernel vector of the Gram) is another representative of the constant. The mass ``<m, u_s>`` is the
    pairing with the covector ``m = G u_D``, which annihilates the kernel, so at this amplitude it does not move a byte (the law is invariance to round-off: larger shifts flip a last bit); the
    function the pullback of the constant writes, ``Phi u_s``, is 1 at every node at the production representative and the same function (``<= 4e-15``, measured 5.6e-16 at most over every kernel
    direction of the three heads) at the shifted one; and the coordinates the section and the pullback WRITE do move (by ``a k`` scattered, over the mass for the section), which is why a
    representative is a choice and the code's is the orthogonal one."""
    from orpheus.numerics.axis_marginal import AxisRetractionOperator, AxisSectionOperator

    head, label, w, phi, _ = _singular_head(fixture)
    space = _density_view(head, view)
    section = AxisSectionOperator.of(space, label)  # built at the code's representative
    unit = np.asarray(section._unit)
    shift = 0.37 * _gram_kernel(phi, w)[:, 0]
    shifted = np.ascontiguousarray(unit + shift)
    marginal = _seeded_marginal(head, view, label, shifted)
    _require(marginal.section.mass.hex() == section.mass.hex(), f"{fixture}/{view}: the mass moved under a kernel shift: {section.mass!r} against {marginal.section.mass!r}")
    ones = np.ones(3)
    n = int(np.prod(head.axis(label).shape))
    function = phi @ np.asarray(AxisRetractionOperator.of(space, label).H.apply(ones)).reshape(n, 3)  # the function the production pullback of 1 writes, at the nodes
    function_shifted = phi @ np.asarray(marginal.retraction.H.apply(ones)).reshape(n, 3)
    np.testing.assert_allclose(function, np.ones_like(function), rtol=0, atol=1e-12)
    np.testing.assert_allclose(function_shifted, function, rtol=0, atol=4e-15)
    phi_e = np.array([1.0, 2.0, 3.0])
    expected = np.multiply.outer(shift.reshape(head.axis(label).shape), phi_e)  # the coordinates move by exactly the shift, scattered
    _require(np.abs(expected).max() > 0.1, f"{fixture}/{view}: the shift must be a visible vector")
    section_moved = np.asarray(marginal.section.apply(phi_e)) - np.asarray(section.apply(phi_e))
    pullback_moved = np.asarray(marginal.retraction.H.apply(phi_e)) - np.asarray(AxisRetractionOperator.of(space, label).H.apply(phi_e))
    np.testing.assert_allclose(pullback_moved, expected, rtol=0, atol=1e-14)
    np.testing.assert_allclose(section_moved * section.mass, expected, rtol=0, atol=1e-14)



@pytest.mark.l0
@pytest.mark.catches("ERR-128")
@pytest.mark.verifies("spaces-unit-chart-conversion")
@pytest.mark.parametrize("view", _SINGULAR_VIEWS)
@pytest.mark.parametrize("fixture", _SINGULAR_HEADS)
def test_on_a_head_whose_rule_integrates_every_mode_the_representative_is_the_constants_own_coefficients(fixture, view):
    r"""Hand. The first mode of each head is the constant function, and its rule integrates every other mode against 1 to zero, so the integrated unit is ``u_I = Phi^T w = (sum w) e_0``,
    ``G e_0 = Phi^T W (Phi e_0) = Phi^T w = u_I``, and ``e_0`` is orthogonal to the kernel (``G`` is symmetric, so its kernel is orthogonal to its range, and ``u_I = G e_0`` lies in the range; the Moore-Penrose image of ``u_I`` is then the one preimage in the range): the representative is ``e_0``, the coefficients
    of the constant function in the basis, with no choice involved (built here as ``e0``, the file's idiom, not read from production). On a head past its rule's exactness (Gauss-Legendre
    2 points at degree 5: ``|u_s - e_0|_inf = 0.34``) the value depends on the normalisation of the modes; no head of this gate is one, and this row is the tripwire that reddens on the first
    that is."""
    from orpheus.numerics.axis_marginal import AxisRetractionOperator

    head, label, _, _, _ = _singular_head(fixture)
    unit = np.asarray(AxisRetractionOperator.of(_density_view(head, view), label)._unit)
    e0 = np.zeros(int(np.prod(head.axis(label).shape)))
    e0[0] = 1.0
    np.testing.assert_allclose(unit, e0, rtol=0, atol=1e-15)
