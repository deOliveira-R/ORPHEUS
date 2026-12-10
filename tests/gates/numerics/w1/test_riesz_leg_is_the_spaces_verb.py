r"""G10c: the Riesz leg of a predicted or measured kernel is the space's own inverse-metric verb (N10a, #756).

``near_kernel._raise`` (the representatives :math:`G^{+}y` of left null vectors) and ``fredholm.PredictedKernel.H`` (the generators of :math:`\ker A^{\mathsf H}` raised through the same
leg) re-inverted a metric's diagonal by hand, ``(1/d) * y`` with ``d = space.metric_diagonal()``, a second spelling of the pseudo-inverse. Each now makes ONE call of the space's verb
``space.apply_inverse_metric`` on the whole payload. The caller rows hold each caller's output equal, in bytes, to that call, on two hand fixtures and three diagonal moment heads
(``level_symmetric(4)`` L = 2, ``lebedev(11)`` L = 3, ``gauss_legendre(16)`` L = 7). Equal bytes are asserted only between a caller and the verb it calls, one body on one operand,
so they hold on every host.

What the retired spelling computed depends on the chart. In a DENSITY slot the verb is ``y / w`` and the hand is ``y * (1 / w)``; in an INTEGRATED slot (every frame head) the form is
the dual metric of the Gram's diagonal ``g``, the verb is ``g * y`` and the hand is ``(1 / (1 / g)) * y``, which differs only where ``g`` does not survive the round trip. On the moment
heads that is one or two live entries of a Gram computed by the host's BLAS, so whether the hand differs there is a property of the host's last bits: it differed on 1 of 9, 1 of 16
and 1 of 8 live entries on macOS and on none of ``level_symmetric(4)`` on the Linux runner (`[M]` run 48452454947). Non-vacuity is therefore asserted on the two hand fixtures, whose
weights and probes are exact binary literals chosen so that the two spellings differ (computed and asserted in the row), and only REPORTED on the moment heads.

Red with the retired hand reciprocal restored in process, in each caller: the caller rows redden on the hand fixtures on any host.
"""

from __future__ import annotations

import numpy as np
import pytest

pytestmark = pytest.mark.foundation

_HEADS = (("level_symmetric", (4,), 2), ("lebedev", (11,), 3), ("gauss_legendre", (16,), 7))

#: Exact binary literals: 6.125 and 12.25 do not survive ``1 / (1 / g)`` (the INTEGRATED hand; 3.0 and 10.0 do), and the probe holds an entry ``x`` with
#: ``x / w != x * (1 / w)`` at every live weight (the DENSITY hand); the zero weight is the dead slot, quotiented, which both spellings write as 0.
_HAND_WEIGHTS = np.array([3.0, 6.125, 0.0, 10.0, 12.25])
_HAND_PROBE = np.array([[0.625, 0.5, 1.0], [1.125, 0.5, 1.0], [0.75, -0.5, 1.0], [0.375, 0.5, 1.0], [0.625, 1.125, 1.0]])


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


def _hand_space(chart_name: str):
    r"""A nodal axis with the literal weights, one slot in ``chart_name``: DENSITY carries the weights as the form, INTEGRATED the dual metric of them."""
    from orpheus.geometry.manifold import RealSpace
    from orpheus.numerics.axis import Axis, VarianceChart
    from orpheus.numerics.declaration import Coord
    from orpheus.numerics.factor import Factor, Kind, Subquotient, Variance
    from orpheus.numerics.measure import DiscreteMeasure
    from orpheus.numerics.space import TensorSpace

    n = _HAND_WEIGHTS.size
    axis = Axis.of_measure(DiscreteMeasure(nodes=np.arange(n, dtype=float)[:, None], weights=_HAND_WEIGHTS, support=RealSpace(1)), "spatial")
    dead = tuple(int(i) for i in np.flatnonzero(_HAND_WEIGHTS == 0.0))
    quotient = Subquotient(Coord(n, tuple(range(n))), Coord(n, dead))  # the slot quotients by the form's kernel, the dead slot
    return TensorSpace.of_axes(Factor(axis, Variance(Kind.FUNCTION, VarianceChart[chart_name]), quotient))


_FIXTURES = ("hand DENSITY", "hand INTEGRATED") + tuple(f"{factory}{args} L={L}" for factory, args, L in _HEADS)


def _fixture(name: str):
    r"""``(space, columns, columns_for_the_adjoint)`` of the fixture ``name``: a hand fixture, or a moment head with seeded columns (built in the row, never at collection)."""
    if name.startswith("hand "):
        return _hand_space(name.split()[1]), _HAND_PROBE, _HAND_PROBE
    factory, args, L = _HEADS[_FIXTURES.index(name) - 2]
    space = _head(factory, args, L)
    n = int(space.n_coordinates)
    return space, np.random.default_rng(2).standard_normal((n, 5)), np.random.default_rng(3).standard_normal((n, 2))


def _verb(space, columns: np.ndarray) -> np.ndarray:
    return np.asarray(space.apply_inverse_metric(columns.reshape(space.shape + (columns.shape[1],))), dtype=float).reshape(columns.shape)


def _hand(space, columns: np.ndarray) -> np.ndarray:
    """The retired spelling: the reciprocal of the metric's diagonal, masked, times the columns."""
    weights = np.asarray(space.metric_diagonal(), dtype=float).reshape(-1)
    inverse = np.divide(1.0, weights, out=np.zeros_like(weights), where=weights != 0.0)
    return inverse[:, None] * columns


def test_the_hand_reciprocal_differs_from_the_verb_on_the_hand_fixtures(record_property) -> None:
    from orpheus.numerics.metric import DiagonalMetric, DualMetric

    forms = {"DENSITY": DiagonalMetric, "INTEGRATED": DualMetric}
    for chart, form_type in forms.items():
        space = _hand_space(chart)
        _require(type(space.factors[0].form) is form_type, f"hand {chart}: the slot's form is {type(space.factors[0].form).__name__}, expected {form_type.__name__}")
        live = _HAND_WEIGHTS != 0.0
        differs = (_hand(space, _HAND_PROBE) != _verb(space, _HAND_PROBE)) & live[:, None]
        _require(bool(differs.any()), f"hand {chart}: the two spellings agree on every live entry, so a caller row could not see the hand")
    for factory, args, L in _HEADS:  # reported, not asserted: the count is a property of the host's BLAS (see the module docstring)
        space = _head(factory, args, L)
        c = np.random.default_rng(1).standard_normal((int(space.n_coordinates), 5))
        rows = int(np.any(_hand(space, c) != _verb(space, c), axis=1).sum())
        record_property(f"{factory}{args} L={L}: rows where the hand differs", rows)
        print(f"{factory}{args} L={L}: the hand reciprocal differs from the verb on {rows} of {c.shape[0]} rows on this host")


@pytest.mark.parametrize("name", _FIXTURES)
def test_near_kernel_raise_is_the_spaces_verb(name) -> None:
    from orpheus.numerics import near_kernel

    space, c, _ = _fixture(name)
    _require(_same(near_kernel._raise(c, space), _verb(space, c)), f"{name}: near_kernel._raise differs from space.apply_inverse_metric")


@pytest.mark.parametrize("name", _FIXTURES)
def test_predicted_kernel_adjoint_raises_through_the_spaces_verb(name) -> None:
    from orpheus.numerics.fredholm import PredictedKernel
    from orpheus.numerics.kernel_projection_gauge import KernelSummand

    space, _, g = _fixture(name)
    n = int(space.n_coordinates)
    support = np.arange(n) if name.startswith("hand") else np.arange(1, n, 2)
    generators = g[support]
    summand = KernelSummand(support, generators, "probe")
    kernel = PredictedKernel(space, (summand,), (summand,), "a probe")
    full = np.zeros((n, generators.shape[1]))
    full[support] = generators
    want = _verb(space, full)[support]
    got = kernel.H.right[0].generators
    _require(_same(got, want), f"{name}: PredictedKernel.H raises through something other than space.apply_inverse_metric")
