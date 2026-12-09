"""The hand statement of the diagonal frame head's two ends (N10a, #756): the one oracle of the re-takes, written once.

Not a test module: every function RETURNS data and none asserts (``python -O`` strips an ``assert`` outside a collected module). It shares no
code with ``Factor``, ``DiagonalMetric`` or ``DualMetric``; it shares only its INPUTS with production: the head's weights are the diagonal of the
frame's own Gram (``frame.discrete_gram``), the spatial weights are the spatial axis's own form. What it states is the arithmetic of the two ends of
a diagonal factor: the INTEGRATED end is ``x / w``, written exactly 0.0 where ``w == 0``; the DENSITY end is ``w * x``. A space applies its legs
HEAD FIRST, then the spatial leg; the dual space swaps the two ends of every leg, so its metric is the primal's inverse and conversely.
"""

from __future__ import annotations

import numpy as np

from tests.gates.cross_method.w1 import _composite_probe_population as cp
from tests.gates.cross_method.w1 import _fixtures as fx
from tests.gates.cross_method.w1 import _snapshot as snap

Key = tuple[str, str]

#: The diagonal-head moment spaces of the harness: slab and sphere (box and cylinder carry a dense head, which N10a does not touch).
DIAGONAL_HEAD_KINDS: tuple[str, ...] = ("slab", "sphere")


def integrated_end(x: np.ndarray, w: np.ndarray) -> np.ndarray:
    """``x / w`` where ``w != 0`` and the literal ``0.0`` where ``w == 0``: the pseudo-inverse of a diagonal form."""
    live = w != 0.0
    return np.where(live, x / np.where(live, w, 1.0), 0.0)


def density_end(x: np.ndarray, w: np.ndarray) -> np.ndarray:
    """``w * x``: the form itself, with no mask (a zero weight gives a zero whose sign is the product's)."""
    return w * x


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
