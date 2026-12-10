r"""A face of a dense form acts on an element through ONE body, whichever verb reaches it, and every face of one stated matrix reads ONE inverse.

The contract: ``DenseMetric.apply`` and ``apply_inverse`` (the whole element) and ``DenseMetric.apply_block`` (one positioned block of a
``FactoredMetric``) all call ``metric._dense_block_action``, and a form's two faces are read from the pair its stated matrix was admitted with (the
inverse computed once), which ``flipped`` and ``dataclasses.replace`` carry. The rows assert that structure, which holds on every platform, and never
the bytes of either spelling against a stored value.

Rows: (1) a spy on the one body: both routes of the four slots below reach it, with the same face array (one buffer, so one execution of the
pseudo-inverse) and bytes, the same operand bytes, shape and strides, and return the same bytes; (1b) ``flipped()``, ``replace`` of a form and
``flipped()`` of a subclass instance run the pseudo-inverse 0 times (constructing a form, 1), the subclass stays its class, and ``f.flipped().flipped()``
carries ``f``'s arrays; (2) the two verbs on random operands return the same bytes, because they are one call.

History, until the archivist's ERR entry takes it. At ``aefe3ab6b`` the whole-element verb was a BLAS ``matmul`` on a ``(K, rest)`` reshape and the
block verb an ``einsum`` on a ``(lead, K, trail)`` reshape, and ``flipped`` re-ran the pseudo-inverse of the stated matrix. The embedded constant of a
singular frame head (``Factor.unit_in``, the whole-element verb on a flipped form) and the head's Riesz image of its unit (``flat_on``, the block verb)
agreed in bytes on macOS Accelerate and not on the Linux runner (``[M]`` CI run 48452454947, four rows of ``test_unit_chart.py``, the slots below).
``[R]`` the two spellings sum in different orders, and the runner's BLAS in another order than macOS's; ``[M]`` on macOS they differed on 155 of 200
random ``6 x 6`` probes. The second reasoned cause is the two executions of the pseudo-inverse. ``[M]`` CI run 48480298903 of ``9a0ab3e6f``, with both
legs closed (one body, one inverse), reads the four rows green, so which of the two legs was the cause on the runner is not separated.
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
    calls: list[tuple[np.ndarray, bytes, bytes, tuple[int, ...], tuple[int, ...], bytes]] = []

    def spy(matrix, x3):
        out = body(matrix, x3)
        # the face array itself is held, so the first route's buffer cannot be freed and its address reused by the second
        calls.append((matrix, np.ascontiguousarray(matrix).tobytes(), np.ascontiguousarray(x3).tobytes(), np.shape(x3), np.asarray(x3).strides, np.ascontiguousarray(out).tobytes()))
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
    (a1, m1, x1, s1, t1, o1), (a2, m2, x2, s2, t2, o2) = by_unit_in[0], by_flat_on[0]
    _require(m1 == m2, f"{fixture}/{view}: the two routes read different bytes of the inverse face (two pseudo-inverses of one stated matrix)")
    same_buffer = a1 is a2 or a1.__array_interface__["data"][0] == a2.__array_interface__["data"][0]  # both held alive: one address is one buffer
    _require(same_buffer, f"{fixture}/{view}: the two routes read the inverse face from two buffers (equal bytes on this host; two executions of the pseudo-inverse, not one)")
    _require(x1 == x2 and s1 == s2, f"{fixture}/{view}: the two routes hand the body different operands ({s1} against {s2})")
    _require(t1 == t2, f"{fixture}/{view}: the two routes hand the body one operand in two layouts (strides {t1} against {t2}): the contraction may take another loop")
    _require(o1 == o2 and embedded.tobytes() == image.tobytes(), f"{fixture}/{view}: one body on one operand returned different bytes")


def test_a_flip_reads_the_inverse_the_form_already_holds(monkeypatch):
    r"""``flipped()``, ``dataclasses.replace`` of a form and ``flipped()`` of a subclass instance carry the pair the form's stated matrix was admitted with:
    each runs the pseudo-inverse 0 times (constructing a form runs it once, the positive control); the twin's faces are the same arrays, swapped; the
    subclass stays its class; and ``f.flipped().flipped()`` has ``f``'s content and arrays. First red at ``9a0ab3e6f``: ``DenseMetric.of`` does not
    exist; measured there with the constructor of that tree, ``replace`` of a form ran the pseudo-inverse once and the flip of a subclass returned a
    ``DenseMetric``."""
    import dataclasses

    from orpheus.numerics import metric
    from orpheus.numerics.declaration import Coord
    from orpheus.numerics.metric import DenseMetric, Face

    inverse = metric._inverse_on_live_block
    runs = [0]

    def spy(matrix, kernel):
        runs[0] += 1
        return inverse(matrix, kernel)

    class _Sub(DenseMetric):
        r"""A subclass with no field of its own: its flip must stay a ``_Sub``."""

    monkeypatch.setattr(metric, "_inverse_on_live_block", spy)
    a = np.random.default_rng(11).standard_normal((5, 5))
    stated = DenseMetric.symmetrised(a @ a.T + 5 * np.eye(5))
    for kind in (DenseMetric, _Sub):
        runs[0] = 0
        form = kind.of(stated, kernel=Coord(5, ()), face=Face.METRIC)
        _require(runs[0] == 1, f"{kind.__name__}: constructing a form ran the pseudo-inverse {runs[0]} times, expected 1: the spy does not see it")
        twin = form.flipped()
        back = twin.flipped()
        copy = dataclasses.replace(form)
        _require(runs[0] == 1, f"{kind.__name__}: flipping and replace ran the pseudo-inverse {runs[0] - 1} more times, expected 0")
        _require(type(twin) is kind and type(back) is kind and type(copy) is kind, f"{kind.__name__}: a flip or a replace changed the class to {type(twin).__name__}")
        _require(twin.face is Face.GRAM and twin.matrix is form.inverse_matrix and twin.inverse_matrix is form.matrix, f"{kind.__name__}: the flipped twin does not carry the form's own faces, swapped")
        _require(back == form and back.matrix is form.matrix and back.inverse_matrix is form.inverse_matrix, f"{kind.__name__}: flipped().flipped() is not the form's content with the form's arrays")
        _require(copy == form and copy.matrix is form.matrix and copy.inverse_matrix is form.inverse_matrix, f"{kind.__name__}: replace of the form does not carry its arrays")


def test_the_whole_element_verb_is_the_block_verb_at_start_zero():
    from orpheus.numerics.declaration import Coord
    from orpheus.numerics.metric import DenseMetric, Face

    rng = np.random.default_rng(7)
    probes = 0
    for k in (3, 6, 15):
        a = rng.standard_normal((k, k))
        form = DenseMetric.of(DenseMetric.symmetrised(a @ a.T + k * np.eye(k)), kernel=Coord(k, ()), face=Face.METRIC)
        for trail in (1, 4):
            for _ in range(10):
                x = rng.standard_normal((k, trail))
                for inverse in (False, True):
                    whole = form.apply_inverse(x) if inverse else form.apply(x)
                    block = form.apply_block(x, start=0, block_shape=(k,), inverse=inverse)
                    _require(np.asarray(whole).tobytes() == np.asarray(block).tobytes(), f"K={k}, trail={trail}, inverse={inverse}: the whole-element verb and the block verb differ in bytes")
                    probes += 1
    _require(probes == 120, f"{probes} probes read, expected 120")
