"""Fixtures and independent evaluators for ``test_axis_marginal_lift.py``.

The fixtures are the production SHAPES (the shipped rules, the charts, the LD trial factor, the frame-dressed heads)
spelled in numerics vocabulary (``_phase_space_twins.py``, layer DAG Phase 4); that production builds exactly these
products is ``tests/gates/transport/test_phase_spaces.py``'s claim. The evaluators never
call ORPHEUS's ``basis.evaluate`` (X4): real spherical harmonics in ORPHEUS's
no-prefactor convention (``orpheus.numerics.basis.spherical_harmonic_basis``'s
module docstring: polar axis mu_x, cos(phi) = mu_y / sin(theta), sin(phi) =
mu_z / sin(theta); slot [l, l + m]; m > 0 -> cos(m phi), m < 0 -> sin(|m| phi);
Schmidt semi-normalised, no Condon-Shortley phase), built on
``scipy.special.lpmv`` with its (-1)^m phase removed; Legendre from
``numpy.polynomial.legendre``; a 40 x 80 product rule on the sphere built here.
"""
from __future__ import annotations

from orpheus.numerics.basis.spherical_harmonic_basis import SphericalHarmonicBasis
from orpheus.numerics.basis.legendre_basis import LegendreBasis


from functools import cache
from math import factorial

import numpy as np
from numpy.polynomial import legendre as npleg
from scipy.special import lpmv

from orpheus.numerics import frame_faces
from orpheus.numerics.axis import Axis, BasisKind, EnergyAxis, Modal
from orpheus.numerics.quadrature import Quadrature
from orpheus.numerics.space import FunctionSpace
from tests.gates.numerics._phase_space_twins import spatial_axis_1d, spatial_axis_2d, twin
from orpheus.numerics.factor import Factor, Kind, Subquotient, Variance
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.space import TensorSpace
from orpheus.numerics.metric import DiagonalMetric
from tests.gates.numerics._declared_support import factor_mod_kernel
from tests.gates.numerics._declared_support import whole_on_mod_kernel
from tests.gates.numerics._declared_support import declared_axis


@cache
def problems():
    """The six production-shaped phase spaces the S1 population reads, as numerics twins (layer DAG Phase 4; until
    then six ``_as_problem`` SN carriers, which a numerics gate may not import): the same quadratures, the same
    charts and cell edges (a 3-region slab of 3 + 5 + 7 cells, a 2-region sphere of 3 + 3, a 2-region cylinder of
    3 + 4, a 4 x 5 rectangle), two groups; the LD slab's widened trial space is ``Twin.ld_trial``."""
    slab_edges = np.concatenate([np.linspace(0.0, 0.37, 4), np.linspace(0.37, 1.9, 6)[1:], np.linspace(1.9, 4.13, 8)[1:]])
    sph_edges = np.concatenate([np.linspace(0.0, 1.5, 4), np.linspace(1.5, 3.0, 4)[1:]])
    cyl_edges = np.concatenate([np.linspace(0.0, 1.0, 4), np.linspace(1.0, 2.5, 5)[1:]])
    slab = spatial_axis_1d("slab", slab_edges)
    xy = spatial_axis_2d(np.linspace(0.0, 2.0, 5), np.linspace(0.0, 3.0, 6))
    return {
        "slab GL8": twin(Quadrature.gauss_legendre(n_ordinates=8), slab),
        "slab GL8 LD": twin(Quadrature.gauss_legendre(n_ordinates=8), slab),
        "sphere GL8": twin(Quadrature.gauss_legendre(n_ordinates=8), spatial_axis_1d("sphere", sph_edges)),
        "cylinder folded(4,8)": twin(Quadrature.folded_product(4, 8), spatial_axis_1d("cylinder", cyl_edges)),
        "xy LS4": twin(Quadrature.level_symmetric(sn_order=4), xy),
        "xy product(4,8)": twin(Quadrature.product(4, 8), xy),
    }


_W_SPA = np.array([0.2, 0.3, 0.4, 0.7, 1.4])


def _cells():
    return (EnergyAxis.synthetic(2), Axis.on_finite_set("spatial", (5,), DiagonalMetric(_W_SPA)))


def head_products():
    """Frame-dressed and continuum heads, each times energy(2) x spatial(5)."""
    cells = TensorSpace.of_axes(*(Factor.whole_on(_a, Kind.MEASURE, VarianceChart.DENSITY) for _a in _cells()))
    heads = {
        "folded(4,4) frame L2": frame_faces.basis_space(frame_faces.angular_frame(Quadrature.folded_product(4, 4), 2)),
        "folded(4,4) frame L4": frame_faces.basis_space(frame_faces.angular_frame(Quadrature.folded_product(4, 4), 4)),
        "product(4,8) frame L4": frame_faces.basis_space(frame_faces.angular_frame(Quadrature.product(4, 8), 4)),
        "lebedev7 frame L3": frame_faces.basis_space(frame_faces.angular_frame(Quadrature.lebedev(order=7), 3)),
        "GL8 frame L3": frame_faces.basis_space(frame_faces.angular_frame(Quadrature.gauss_legendre(n_ordinates=8), 3)),
        "continuum SH L3": TensorSpace.of_axes(whole_on_mod_kernel(Axis.of_basis(SphericalHarmonicBasis(L=3)), Kind.MEASURE, VarianceChart.DENSITY)),
        "continuum Legendre L3 z": TensorSpace.of_axes(whole_on_mod_kernel(Axis.of_basis(LegendreBasis(L=3, axis="z")), Kind.MEASURE, VarianceChart.DENSITY)),
    }
    return {k: h * cells for k, h in heads.items()} | {f"{k} [head alone]": h for k, h in heads.items()}


#: The frame each frame-dressed head of the population was dressed with, rebuilt by name: the axis stores the frame's Gram and its layout, never the frame (N12, C5), so a test that
#: needs the measure of a head reads it from the frame the fixture is built from. ``head_frame`` verifies the pair: ``Axis.of_frame(frame)`` equals the head axis.
_FRAME_OF_HEAD = {
    "folded(4,4) frame L2": (lambda: Quadrature.folded_product(4, 4), 2),
    "folded(4,4) frame L4": (lambda: Quadrature.folded_product(4, 4), 4),
    "product(4,8) frame L4": (lambda: Quadrature.product(4, 8), 4),
    "lebedev7 frame L3": (lambda: Quadrature.lebedev(order=7), 3),
    "GL8 frame L3": (lambda: Quadrature.gauss_legendre(n_ordinates=8), 3),
}
_RULE_OF_PROBLEM = {
    "slab GL8": lambda: Quadrature.gauss_legendre(n_ordinates=8),
    "slab GL8 LD": lambda: Quadrature.gauss_legendre(n_ordinates=8),
    "sphere GL8": lambda: Quadrature.gauss_legendre(n_ordinates=8),
    "cylinder folded(4,8)": lambda: Quadrature.folded_product(4, 8),
    "xy LS4": lambda: Quadrature.level_symmetric(sn_order=4),
    "xy product(4,8)": lambda: Quadrature.product(4, 8),
}


def head_frame(name):
    """The frame the head of the population space ``name`` was dressed with (a frame-dressed head, or a production moment space)."""
    if name in _FRAME_OF_HEAD:
        build, L = _FRAME_OF_HEAD[name]
    else:
        problem, level = name.rsplit(" moment L", 1)
        build, L = _RULE_OF_PROBLEM[problem], int(level)
    return frame_faces.angular_frame(build(), L)


def synthetic():
    return {
        "synthetic nodal": TensorSpace.of_axes(Factor.whole_on(Axis.on_finite_set("angular", (4,), DiagonalMetric(np.array([0.3, 0.7, 0.5, 0.5]))), Kind.MEASURE, VarianceChart.DENSITY), Factor.whole_on(Axis.on_finite_set("energy", (2,)), Kind.MEASURE, VarianceChart.DENSITY), Factor.whole_on(Axis.on_finite_set("spatial", (5,), DiagonalMetric(_W_SPA)), Kind.MEASURE, VarianceChart.DENSITY)),
        "zero-mass signed": TensorSpace.of_axes(Factor.whole_on(Axis.on_finite_set("angular", (2,), DiagonalMetric(np.array([1.0, -1.0]))), Kind.MEASURE, VarianceChart.DENSITY), Factor.whole_on(Axis.on_finite_set("spatial", (3,)), Kind.MEASURE, VarianceChart.DENSITY)),
    }


def zero_weight_nodal():
    """A nodal axis with one zero weight (legal: signed and zero weights are admitted)."""
    return TensorSpace.of_axes(factor_mod_kernel(Axis.on_finite_set("angular", (3,), DiagonalMetric(np.array([0.5, 0.0, 1.5])))), Factor.whole_on(Axis.on_finite_set("spatial", (4,), DiagonalMetric(np.array([1.0, 2.0, 0.5, 0.25]))), Kind.MEASURE, VarianceChart.DENSITY))


def _spd(n, seed):
    g = np.random.default_rng(seed).standard_normal((n, n))
    return g @ g.T + 3.0 * np.eye(n)


def dense_form_spaces():
    """D1, D2, D3 of tests/gates/numerics/test_retraction_adjoint_is_the_pullback.py, verbatim."""
    from orpheus.numerics.declaration import Coord
    from orpheus.numerics.metric import DenseMetric, MetricSide

    ang = Axis.on_finite_set("angular", (4,), DiagonalMetric(np.array([0.3, 0.9, 0.5, 0.3])))
    spa = Axis.on_finite_set("spatial", (5,), DiagonalMetric(np.array([1.0, 2.0, 0.5, 0.25, 3.0])))
    def dense(n: int, seed: int, label: str) -> Axis:
        return declared_axis(label, (n,), Modal(np.eye(n)[0]), DenseMetric.of(_spd(n, seed), kernel=Coord(n, ()), side=MetricSide.METRIC))

    md = Variance(Kind.MEASURE, VarianceChart.DENSITY)

    def whole(axis: Axis) -> Factor:
        return Factor(axis, md, Subquotient.whole(int(np.prod(axis.shape))))

    d1 = TensorSpace.of_axes(whole(ang), whole(spa), whole(dense(3, 1, "moment")))
    d2 = TensorSpace.of_axes(whole(dense(4, 2, "angular")), whole(spa))
    head = TensorSpace.of_axes(whole(dense(3, 3, "moment")))
    d3 = TensorSpace.of_axes(Factor.whole_on(ang, Kind.MEASURE, VarianceChart.DENSITY), Factor.whole_on(spa, Kind.MEASURE, VarianceChart.DENSITY)) * head
    return {"D1": d1, "D2": d2, "D3": d3}


@cache
def registry():
    """name -> space, every member of the S1 population (resolved by NAME at run time, L100)."""
    reg = {}
    for pn, p in problems().items():
        reg[f"{pn} angular_bulk"] = p.angular_bulk
        for L in (1, 2):
            reg[f"{pn} moment L{L}"] = p.moment(L)
    reg["slab GL8 LD angular_trial"] = problems()["slab GL8 LD"].ld_trial()
    reg["slab GL8 bulk"] = problems()["slab GL8"].bulk
    reg["xy LS4 bulk"] = problems()["xy LS4"].bulk
    reg |= {k: v for k, v in head_products().items() if "[head alone]" not in k}
    reg |= synthetic()
    reg["zero-weight nodal"] = zero_weight_nodal()
    reg |= dense_form_spaces()
    return reg


#: (space name, axis label) rows over a NODAL axis.
NODAL_ROWS = (
    [(f"{p} angular_bulk", "angular") for p in ("slab GL8", "slab GL8 LD", "sphere GL8", "cylinder folded(4,8)", "xy LS4", "xy product(4,8)")]
    + [("slab GL8 LD angular_trial", "angular"), ("slab GL8 bulk", "spatial"), ("xy LS4 bulk", "spatial"),
       ("synthetic nodal", "angular"), ("synthetic nodal", "energy"), ("synthetic nodal", "spatial"),
       ("zero-weight nodal", "angular"), ("D1", "angular"), ("D3", "angular"),
       ("folded(4,4) frame L4", "spatial")]
)
#: Production moment spaces: the head is a frame-dressed MOMENT head (covariant coordinates).
MOMENT_SPACE_ROWS = [(f"{p} moment L{L}", None) for p in ("slab GL8", "slab GL8 LD", "sphere GL8", "cylinder folded(4,8)", "xy LS4", "xy product(4,8)") for L in (1, 2)]
#: Frame-dressed heads x cells (dense positioned forms on three of them).
FRAME_HEAD_ROWS = [(k, None) for k in ("folded(4,4) frame L2", "folded(4,4) frame L4", "product(4,8) frame L4", "lebedev7 frame L3", "GL8 frame L3")]
#: Basis-minted (continuum) heads x cells: COEFFICIENT heads (contravariant coordinates).
COEFFICIENT_HEAD_ROWS = [(k, None) for k in ("continuum SH L3", "continuum Legendre L3 z")]
MODAL_ROWS = MOMENT_SPACE_ROWS + FRAME_HEAD_ROWS + COEFFICIENT_HEAD_ROWS
#: A synthetic coefficient head carrying a dense form on the axis the lift collapses. It was a NODAL row until U2
#: (plan space_membership_covector_gauge.md): a form lives only on a Modal axis, so D2's collapsed axis is a declared
#: coefficient axis with unit e_0. It is not in MODAL_ROWS, whose rows read the mass of a frame or continuum measure.
SYNTHETIC_MODAL_ROWS = [("D2", "angular")]


def resolve(name, label):
    V = registry()[name]
    return V, (V.axes[0].label if label is None else label)


def real_sh_table(L: int, directions: np.ndarray) -> np.ndarray:
    d = np.asarray(directions, float)
    mx, my, mz = d[:, 0], d[:, 1], d[:, 2]
    st = np.sqrt(np.maximum(1.0 - mx * mx, 0.0))
    phi = np.arctan2(mz, my)  # azimuth about mu_x, measured from mu_y toward mu_z
    out = np.zeros((d.shape[0], L + 1, 2 * L + 1))
    for l in range(L + 1):
        for m in range(-l, l + 1):
            am = abs(m)
            norm = 1.0 if m == 0 else np.sqrt(2.0 * factorial(l - am) / factorial(l + am))
            plm = ((-1.0) ** am) * lpmv(am, l, mx)  # strip Condon-Shortley
            ang = 1.0 if m == 0 else (np.cos(am * phi) if m > 0 else np.sin(am * phi))
            out[:, l, l + m] = norm * plm * ang
    return out


def legendre_table(L: int, mu: np.ndarray) -> np.ndarray:
    return npleg.legvander(np.asarray(mu, float), L)


def sphere_rule(n_mu: int = 40, n_phi: int = 80):
    """A high-order product rule on S^2 built here (GL in mu_x x uniform phi)."""
    x, wx = npleg.leggauss(n_mu)
    ph = (np.arange(n_phi) + 0.5) * 2 * np.pi / n_phi
    X, P = np.meshgrid(x, ph, indexing="ij")
    st = np.sqrt(1 - X ** 2)
    dirs = np.stack([X.ravel(), (st * np.cos(P)).ravel(), (st * np.sin(P)).ravel()], axis=1)
    w = (wx[:, None] * np.full(n_phi, 2 * np.pi / n_phi)[None, :]).ravel()
    return dirs, w
