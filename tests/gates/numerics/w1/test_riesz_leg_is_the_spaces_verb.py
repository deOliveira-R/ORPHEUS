r"""G10c: the Riesz leg of a predicted or measured kernel is the space's own inverse-metric verb (N10a, #756).

``near_kernel._raise`` (the representatives :math:`G^{+}y` of left null vectors) and ``fredholm.PredictedKernel.H`` (the generators of :math:`\ker A^{\mathsf H}` raised through the same
leg) re-inverted a metric's diagonal by hand, ``(1/w) * y``, a second spelling of the pseudo-inverse that differs from ``space.apply_inverse_metric`` in the last bit. Each now makes ONE call of
the space's verb on the whole payload. This row holds each caller's output equal, in bytes, to that call on three diagonal moment heads (``level_symmetric(4)`` L = 2, ``lebedev(11)`` L = 3,
``gauss_legendre(16)`` L = 7), and asserts, from its own computation, that the retired hand reciprocal differs from the verb on at least one live entry of each fixture, so the row is not vacuous.

Red with the retired hand reciprocal restored in process, in both callers (the mutation is run by the builder, not kept).
Exact on any host: a computation compared with the verb in one process.
"""

from __future__ import annotations

import numpy as np
import pytest

pytestmark = pytest.mark.foundation

_HEADS = (("level_symmetric", (4,), 2), ("lebedev", (11,), 3), ("gauss_legendre", (16,), 7))


def _require(cond: object, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _same(a, b) -> bool:
    a, b = np.ascontiguousarray(a), np.ascontiguousarray(b)
    return a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes()


def _head(factory: str, args: tuple[int, ...], L: int):
    from orpheus.numerics.frame_faces import angular_frame, basis_space
    from orpheus.numerics.quadrature.directional import Quadrature

    return basis_space(angular_frame(getattr(Quadrature, factory)(*args), L))


def _verb(space, columns: np.ndarray) -> np.ndarray:
    return np.asarray(space.apply_inverse_metric(columns.reshape(space.shape + (columns.shape[1],))), dtype=float).reshape(columns.shape)


def _hand(space, columns: np.ndarray) -> np.ndarray:
    """The retired spelling: the reciprocal of the metric's diagonal, masked, times the columns."""
    weights = np.asarray(space.metric_diagonal(), dtype=float).reshape(-1)
    inverse = np.divide(1.0, weights, out=np.zeros_like(weights), where=weights != 0.0)
    return inverse[:, None] * columns


def _columns(space, seed: int) -> np.ndarray:
    return np.random.default_rng(seed).standard_normal((int(space.n_coordinates), 5))


def test_the_hand_reciprocal_differs_from_the_verb_on_every_fixture() -> None:
    for factory, args, L in _HEADS:
        space = _head(factory, args, L)
        c = _columns(space, 1)
        _require(not _same(_hand(space, c), _verb(space, c)), f"{factory}{args} L={L}: the hand reciprocal equals the verb, so the rows below would be vacuous")


def test_near_kernel_raise_is_the_spaces_verb() -> None:
    from orpheus.numerics import near_kernel

    for factory, args, L in _HEADS:
        space = _head(factory, args, L)
        c = _columns(space, 2)
        _require(_same(near_kernel._raise(c, space), _verb(space, c)), f"{factory}{args} L={L}: near_kernel._raise differs from space.apply_inverse_metric")


def test_predicted_kernel_adjoint_raises_through_the_spaces_verb() -> None:
    from orpheus.numerics.fredholm import PredictedKernel
    from orpheus.numerics.kernel_projection_gauge import KernelSummand

    for factory, args, L in _HEADS:
        space = _head(factory, args, L)
        n = int(space.n_coordinates)
        support = np.arange(1, n, 2)
        generators = np.random.default_rng(3).standard_normal((support.size, 2))
        summand = KernelSummand(support, generators, "probe")
        kernel = PredictedKernel(space, (summand,), (summand,), "a probe")
        full = np.zeros((n, 2))
        full[support] = generators
        want = _verb(space, full)[support]
        got = kernel.H.right[0].generators
        _require(_same(got, want), f"{factory}{args} L={L}: PredictedKernel.H raises through something other than space.apply_inverse_metric")
