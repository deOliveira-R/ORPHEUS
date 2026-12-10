r"""A face of a dense form acts on an element through ONE body, whichever verb reaches it (the Linux red of N10a's tip, run 48452454947).

``DenseMetric.apply`` and ``apply_inverse`` (the whole element) and ``DenseMetric.apply_block`` (one positioned block of a ``FactoredMetric``) were two
spellings of one contraction: a BLAS ``matmul`` on a ``(K, rest)`` reshape and an ``einsum`` on a ``(lead, K, trail)`` reshape. The two sum in different
orders, so the embedded constant of a singular frame head (``Factor.unit_in``, the whole-element verb) and the head's Riesz image of its unit
(``flat_on``, the block verb) agreed in bytes on macOS Accelerate and not on the Linux runner, whose BLAS sums in another order. Both verbs now call
``metric._dense_block_action``. The rows assert that structure, which holds on every platform, and never the bytes of either spelling against a stored value.

Rows: (1) a spy on the one body: both routes of the four slots that reddened on Linux reach it, with the same face array (one buffer, so one execution
of the pseudo-inverse) and bytes, the same operand bytes and shape, and return the same bytes; (1b) ``flipped()`` reads the inverse the form already
holds (0 executions; constructing a form, 1); (2) the two verbs on random operands return the same bytes, because they are one call (before the change they
differed on this host for most probes, so the row's first red is the tip ``aefe3ab6b`` on any host where ``matmul`` and ``einsum`` disagree).
"""

from __future__ import annotations

import numpy as np
import pytest

pytestmark = pytest.mark.foundation

_SLOTS = [("GL4 L5", "riesz"), ("GL4 L5", "dual"), ("folded(4,4) L2", "riesz"), ("folded(4,4) L2", "dual")]


def _require(cond: object, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _head(fixture: str):
    from orpheus.numerics import frame_faces
    from orpheus.numerics.quadrature import Quadrature

    quadrature, degree = {"GL4 L5": (Quadrature.gauss_legendre(n_ordinates=4), 5), "folded(4,4) L2": (Quadrature.folded_product(4, 4), 2)}[fixture]
    return frame_faces.basis_space(frame_faces.angular_frame(quadrature, degree))


def _with_energy(space):
    from orpheus.numerics.axis import EnergyAxis
    from orpheus.numerics.factor import Factor, FormlessVariance, Subquotient
    from orpheus.numerics.space import TensorSpace

    return TensorSpace.of_axes(Factor(EnergyAxis.synthetic(3), FormlessVariance.MEASURE, Subquotient.whole(3)), *space.factors)


@pytest.mark.parametrize(("fixture", "view"), _SLOTS)
def test_both_routes_to_the_riesz_image_of_the_unit_are_one_body(fixture, view, monkeypatch):
    from orpheus.numerics import metric
    from orpheus.numerics.axis_marginal import AxisRetractionOperator
    from orpheus.numerics.metric import DenseMetric

    body = metric._dense_block_action
    calls: list[tuple[np.ndarray, bytes, bytes, tuple[int, ...], bytes]] = []

    def spy(matrix, x3):
        out = body(matrix, x3)
        # the face array itself is held, so the first route's buffer cannot be freed and its address reused by the second
        calls.append((matrix, np.ascontiguousarray(matrix).tobytes(), np.ascontiguousarray(x3).tobytes(), np.shape(x3), np.ascontiguousarray(out).tobytes()))
        return out

    monkeypatch.setattr(metric, "_dense_block_action", spy)
    head = _head(fixture)
    label = head.labels[0]
    axis = head.axis(label)
    _require(isinstance(axis.form, DenseMetric), f"{fixture}: the head's form is not dense, so this row does not read the dense arm")
    space = _with_energy(head.riesz() if view == "riesz" else head.dual())
    del calls[:]
    embedded = np.asarray(AxisRetractionOperator.of(space, label)._unit)
    by_unit_in = list(calls)
    del calls[:]
    image = np.asarray(head.flat_on(np.asarray(axis.unit).reshape(axis.shape), (label,))).ravel()
    by_flat_on = list(calls)
    _require(len(by_unit_in) == 1, f"{fixture}/{view}: the embedded constant reached the one body {len(by_unit_in)} times, expected 1 (a second spelling of the form's action)")
    _require(len(by_flat_on) == 1, f"{fixture}/{view}: the Riesz image reached the one body {len(by_flat_on)} times, expected 1")
    (a1, m1, x1, s1, o1), (a2, m2, x2, s2, o2) = by_unit_in[0], by_flat_on[0]
    _require(m1 == m2, f"{fixture}/{view}: the two routes read different bytes of the inverse face (two pseudo-inverses of one stated matrix)")
    same_buffer = a1 is a2 or a1.__array_interface__["data"][0] == a2.__array_interface__["data"][0]  # both held alive: one address is one buffer
    _require(same_buffer, f"{fixture}/{view}: the two routes read the inverse face from two buffers (equal bytes on this host; two executions of the pseudo-inverse, not one)")
    _require(x1 == x2 and s1 == s2, f"{fixture}/{view}: the two routes hand the body different operands ({s1} against {s2})")
    _require(o1 == o2 and embedded.tobytes() == image.tobytes(), f"{fixture}/{view}: one body on one operand returned different bytes")


def test_a_flip_reads_the_inverse_the_form_already_holds(monkeypatch):
    r"""``flipped()`` carries the pair the form computed at construction, swapped: it runs the pseudo-inverse 0 times (constructing a form runs it once,
    the positive control), its faces are the same arrays, and ``flipped().flipped()`` has the form's content and arrays."""
    from orpheus.numerics import metric
    from orpheus.numerics.declaration import Coord
    from orpheus.numerics.metric import DenseMetric, Face

    inverse = metric._inverse_on_live_block
    runs = [0]

    def spy(matrix, kernel):
        runs[0] += 1
        return inverse(matrix, kernel)

    monkeypatch.setattr(metric, "_inverse_on_live_block", spy)
    a = np.random.default_rng(11).standard_normal((5, 5))
    form = DenseMetric(DenseMetric.symmetrised(a @ a.T + 5 * np.eye(5)), kernel=Coord(5, ()), face=Face.METRIC)
    _require(runs[0] == 1, f"constructing a form ran the pseudo-inverse {runs[0]} times, expected 1: the spy does not see it")
    twin = form.flipped()
    back = twin.flipped()
    _require(runs[0] == 1, f"flipping ran the pseudo-inverse {runs[0] - 1} more times, expected 0")
    _require(twin.face is Face.GRAM and twin.matrix is form.inverse_matrix and twin.inverse_matrix is form.matrix, "the flipped twin does not carry the form's own faces, swapped")
    _require(back == form and back.matrix is form.matrix and back.inverse_matrix is form.inverse_matrix, "flipped().flipped() is not the form's content with the form's arrays")


def test_the_whole_element_verb_is_the_block_verb_at_start_zero():
    from orpheus.numerics.declaration import Coord
    from orpheus.numerics.metric import DenseMetric, Face

    rng = np.random.default_rng(7)
    probes = 0
    for k in (3, 6, 15):
        a = rng.standard_normal((k, k))
        form = DenseMetric(DenseMetric.symmetrised(a @ a.T + k * np.eye(k)), kernel=Coord(k, ()), face=Face.METRIC)
        for trail in (1, 4):
            for _ in range(10):
                x = rng.standard_normal((k, trail))
                for inverse in (False, True):
                    whole = form.apply_inverse(x) if inverse else form.apply(x)
                    block = form.apply_block(x, start=0, block_shape=(k,), inverse=inverse)
                    _require(np.asarray(whole).tobytes() == np.asarray(block).tobytes(), f"K={k}, trail={trail}, inverse={inverse}: the whole-element verb and the block verb differ in bytes")
                    probes += 1
    _require(probes == 120, f"{probes} probes read, expected 120")
