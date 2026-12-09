"""The hand statement of the diagonal frame head's two ends (N10a, #756): the one oracle of the re-takes, written once.

Not a test module: every function RETURNS data and none asserts (``python -O`` strips an ``assert`` outside a collected module). It shares no
code with ``Factor``, ``DiagonalMetric`` or ``DualMetric``, and it does not spell the arithmetic the way production does: each end is stated in exact rational
arithmetic (``fractions.Fraction`` of the two floats, the result rounded once to a double), a different derivation of the correctly rounded quotient and product
that production computes by dividing and multiplying floats. It shares only its INPUTS with production: the head's weights are the diagonal of the
frame's own Gram (``frame.discrete_gram``), the spatial weights are the spatial axis's own form, the probe vectors are the harness's, and the order of the legs
is the walk order of ``FactoredMetric``. What it states is the arithmetic of the two ends of
a diagonal factor: the INTEGRATED end is ``x / w``, written exactly 0.0 where ``w == 0``; the DENSITY end is ``w * x``. A space applies its legs
HEAD FIRST, then the spatial leg; the dual space swaps the two ends of every leg, so its metric is the primal's inverse and conversely.
"""

from __future__ import annotations

import math
from fractions import Fraction

import numpy as np

from tests.gates.cross_method.w1 import _composite_probe_population as cp
from tests.gates.cross_method.w1 import _fixtures as fx
from tests.gates.cross_method.w1 import _snapshot as snap

Key = tuple[str, str]

#: The diagonal-head moment spaces of the harness: slab and sphere (box and cylinder carry a dense head, which N10a does not touch).
DIAGONAL_HEAD_KINDS: tuple[str, ...] = ("slab", "sphere")


def _signed_zero(x: float, w: float) -> float:
    """The IEEE sign of the zero of a product or quotient of ``x`` and ``w``: negative when exactly one of the two carries a negative sign bit."""
    return math.copysign(0.0, math.copysign(1.0, x) * math.copysign(1.0, w))


def _exact(x: np.ndarray, w: np.ndarray, rule) -> np.ndarray:
    xs, ws = np.broadcast_arrays(np.asarray(x, dtype=float), np.asarray(w, dtype=float))
    out = np.empty(xs.shape, dtype=float)
    flat = out.reshape(-1)
    for i, (xi, wi) in enumerate(zip(xs.reshape(-1).tolist(), ws.reshape(-1).tolist())):
        flat[i] = rule(xi, wi)
    return out


def _quotient(xi: float, wi: float) -> float:
    if wi == 0.0:
        return 0.0
    q = Fraction(xi) / Fraction(wi)
    return float(q) if q != 0 else _signed_zero(xi, wi)


def _product(xi: float, wi: float) -> float:
    p = Fraction(wi) * Fraction(xi)
    return float(p) if p != 0 else _signed_zero(xi, wi)


def integrated_end(x: np.ndarray, w: np.ndarray) -> np.ndarray:
    """``x / w`` where ``w != 0`` and the literal ``+0.0`` where ``w == 0``: the pseudo-inverse of a diagonal form.

    Stated in exact rational arithmetic: the quotient of ``Fraction(x)`` by ``Fraction(w)`` rounded ONCE to the nearest double, which is the correctly
    rounded IEEE quotient derived another way than by dividing floats. A zero quotient takes the sign of the IEEE rule (negative when exactly one operand
    carries a negative sign bit). Finite inputs only (``Fraction`` refuses an infinity or a NaN).
    """
    return _exact(x, w, _quotient)


def density_end(x: np.ndarray, w: np.ndarray) -> np.ndarray:
    """``w * x``: the form itself, with no mask; the exact rational product rounded once, a zero product taking the IEEE sign of its operands."""
    return _exact(x, w, _product)


def primal_metric(x: np.ndarray, head: np.ndarray, spatial: np.ndarray) -> np.ndarray:
    """The metric of a space whose head is on its INTEGRATED end and whose spatial leg is on its DENSITY end: head first, then spatial."""
    return density_end(integrated_end(x, head), spatial)


def primal_inverse_metric(x: np.ndarray, head: np.ndarray, spatial: np.ndarray) -> np.ndarray:
    """The inverse metric of the same space: the density end of the head, then the integrated end of the spatial leg."""
    return integrated_end(density_end(x, head), spatial)


def head_and_spatial_weights(space, tail_ndim: int = 0) -> tuple[np.ndarray, np.ndarray]:
    """``(head, spatial)`` weights of a three-factor tensor space (frame head, one other, spatial), broadcast to its shape plus ``tail_ndim`` payload dims.

    The head weights are ``np.diagonal(frame.discrete_gram)`` of the frame that is the origin of factor 0; the spatial weights are the form of the last factor's axis.
    """
    first, last = space.factors[0], space.factors[-1]
    ndim = len(space.shape)
    h = np.diagonal(np.asarray(first.axis.origin.frame.discrete_gram, dtype=float))
    s = np.asarray(last.axis.form.weights, dtype=float)
    head = h.reshape(first.axis.shape + (1,) * (ndim - len(first.axis.shape) + tail_ndim))
    spatial = s.reshape((1,) * (ndim - s.ndim) + s.shape + (1,) * tail_ndim)
    return head, spatial


def _flat(a: np.ndarray) -> np.ndarray:
    return np.ascontiguousarray(a).reshape(-1)


def snapshot_oracle() -> dict[Key, np.ndarray]:
    """The 12 harness arrays that move: ``d.moment_space(2).{apply_metric, apply_inverse_metric}`` of ``sn_{slab, sphere}_ng{1, 2, 3}``."""
    out: dict[Key, np.ndarray] = {}
    for kind in DIAGONAL_HEAD_KINDS:
        for ng in fx.GROUPS:
            problem, _ = fx.sn_problem(kind, ng)
            space = problem.moment_space(2)
            x = snap._probe_vector(int(space.n_coordinates)).reshape(space.shape)
            head, spatial = head_and_spatial_weights(space)
            fixture = snap.sn_fixture_name(kind, ng)
            out[(fixture, "d.moment_space(2).apply_metric")] = _flat(primal_metric(x, head, spatial))
            out[(fixture, "d.moment_space(2).apply_inverse_metric")] = _flat(primal_inverse_metric(x, head, spatial))
    return out


def dual_oracle() -> dict[Key, np.ndarray]:
    """The 18 dual arrays that move: the faces swapped on the 12 above, and ``metric_diagonal`` of the dual (its metric applied to ones)."""
    out: dict[Key, np.ndarray] = {}
    for kind in DIAGONAL_HEAD_KINDS:
        for ng in fx.GROUPS:
            problem, _ = fx.sn_problem(kind, ng)
            space = problem.moment_space(2)
            x = snap._probe_vector(int(space.n_coordinates)).reshape(space.shape)
            head, spatial = head_and_spatial_weights(space)
            fixture = snap.sn_fixture_name(kind, ng)
            out[(fixture, "d.dual.moment_space(2).apply_metric")] = _flat(primal_inverse_metric(x, head, spatial))
            out[(fixture, "d.dual.moment_space(2).apply_inverse_metric")] = _flat(primal_metric(x, head, spatial))
            out[(fixture, "d.dual.moment_space(2).metric_diagonal")] = _flat(primal_inverse_metric(np.ones(space.shape), head, spatial))
    return out


def composite_bulk_oracle() -> dict[Key, np.ndarray]:
    """The BULK slice of the 48 arrays (primal and dual, ``apply_metric`` and ``apply_inverse_metric``, flat and two-column payload) of ``sn_{slab, box}_ng{1, 2, 3}.lifted_full_field``.

    The lifted full field's bulk summand is its first: the order-0 head (weight 2 on the slab, 4 pi on the box), the energy slot (formless, skipped),
    the spatial leg. The bulk is the FIRST summand (the gate that calls this asserts it, since a helper's assert is stripped by ``-O``). The trace summand
    does not move at N10a and is compared by the record gate's existing leg, not here.
    """
    out: dict[Key, np.ndarray] = {}
    for kind in ("slab", "box"):
        for ng in fx.GROUPS:
            problem, _ = fx.sn_problem(kind, ng)
            space = cp._lifted_full_field(problem)
            bulk = dict(space.summands)["bulk"]
            n, nb = int(space.n_coordinates), int(bulk.n_coordinates)
            fixture = f"{snap.sn_fixture_name(kind, ng)}.lifted_full_field"
            for chart in ("flat", "payload"):
                v = cp._payload(n) if chart == "payload" else snap._probe_vector(n)
                tail = v.shape[1:]
                head, spatial = head_and_spatial_weights(bulk, tail_ndim=len(tail))
                x = v[:nb].reshape(bulk.shape + tail)
                metric, inverse = primal_metric(x, head, spatial), primal_inverse_metric(x, head, spatial)
                out[(fixture, f"primal.apply_metric.{chart}")] = _flat(metric)
                out[(fixture, f"primal.apply_inverse_metric.{chart}")] = _flat(inverse)
                out[(fixture, f"dual.apply_metric.{chart}")] = _flat(inverse)
                out[(fixture, f"dual.apply_inverse_metric.{chart}")] = _flat(metric)
    return out
