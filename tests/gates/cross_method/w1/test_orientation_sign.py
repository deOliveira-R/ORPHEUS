r"""G06h, the rows of the orientation of a face that read a stored record or compare two spellings of a contraction byte for byte (N06, spec 7.7 row G06h; D2, R2, R4).

The OUTPUT of ``net_current(summand, half_range)`` of ``numerics/trace.py`` on a seeded view is byte-equal to the hand rule ``sum_m sign |c| w view`` on the four tangential rules at ``ng = 2``
(``test_the_net_current_output_is_the_hand_contraction``, ``test_the_net_current_reads_the_angular_slot_by_its_label``) and, against the record, the value of the former ``AngularBoundaryFlux.net_current`` (a method
deleted on 2026-11-29; gate G06n holds its bytes): on the 12 harness SN problems and on the cart2d rules and schemes. Host: the hand-contraction rows compare two spellings of one contraction byte for byte (the
prototype measured 28 of 28 and 16 of 16 equal on this host), so they are not claimed exact on every numpy; the record rows are host-keyed. None of them is in the CI step. The rows that are exact on any host are
``test_orientation_sign_live.py``.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from orpheus.geometry.face import Face
from tests.gates.cross_method.w1 import _fixtures as fx, _trace_gate_fixtures as g

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_snapshot_harness.py")]


@pytest.mark.parametrize("rule", g.RULES)
def test_the_net_current_output_is_the_hand_contraction(rule: str) -> None:
    from orpheus.numerics.trace import net_current

    q = g.rule(rule)
    mesh = g.cart2d()
    faces, trace = g.build_trace(mesh, q)
    for face in faces:
        summand = trace.summand(face.key)
        half = g.half_of(q, face)
        view = np.random.default_rng(11).standard_normal(tuple(summand.shape))
        got = np.ascontiguousarray(net_current(summand, half).apply(view))
        want = np.ascontiguousarray(g.hand_net_current(q, face.key, view))
        if got.shape != want.shape or got.tobytes() != want.tobytes():
            pytest.fail(f"{rule} {face.key}: net_current's output differs from the hand contraction")


RECORD = Path(__file__).resolve().parent / "trace_probes" / "trace_probes.npz"
_VIEW_SEED = 5


def _record_row(recorded, fixture: str, face: Face) -> np.ndarray:
    return recorded[f"{fixture}::{face.name}.net_current"]


def test_the_net_current_output_is_the_recorded_bytes_on_the_harness_problems() -> None:
    """The OUTPUT of ``net_current(summand, problem.half_range(key))`` on the seeded view, byte for byte against the value the record holds (the bytes of the deleted ``AngularBoundaryFlux.net_current``), on the 12 harness SN problems (0 of 12 differ is required)."""
    from orpheus.numerics.trace import net_current, trace_space
    from tests.gates.cross_method.w1 import _snapshot as snap

    recorded = np.load(RECORD)
    bad, checked = [], 0
    for kind in fx.SN_KINDS:
        for ng in fx.GROUPS:
            problem, _ = fx.sn_problem(kind, ng)
            trace = trace_space(problem.faces, problem.quad, g.energy_factor(problem))
            for face in problem.faces:
                summand = trace.summand(face.key)
                view = np.random.default_rng(_VIEW_SEED).standard_normal(tuple(summand.shape))
                got = np.ascontiguousarray(net_current(summand, problem.half_range(face.key)).apply(view)).reshape(-1)
                checked += 1
                if got.tobytes() != _record_row(recorded, snap.sn_fixture_name(kind, ng), face.key).tobytes():
                    bad.append((kind, ng, face.key))
    if checked == 0 or bad:
        pytest.fail(f"{len(bad)} of {checked} harness net currents differ from the recorded bytes: {bad}")


@pytest.mark.parametrize("scheme", ["DD", "LD"])
@pytest.mark.parametrize("rule", g.RULES)
def test_the_net_current_output_is_the_recorded_bytes_on_cart2d(rule: str, scheme: str) -> None:
    from orpheus.numerics.trace import net_current

    q = g.rule(rule)
    faces, trace = g.build_trace(g.cart2d(), q, scheme)
    recorded = np.load(RECORD)
    for face in faces:
        summand = trace.summand(face.key)
        view = np.random.default_rng(_VIEW_SEED).standard_normal(tuple(summand.shape))
        got = np.ascontiguousarray(net_current(summand, g.half_of(q, face)).apply(view)).reshape(-1)
        if got.tobytes() != _record_row(recorded, f"cart2d_{rule}_{scheme}", face.key).tobytes():
            pytest.fail(f"cart2d {rule} {scheme} {face.key}: net_current's output differs from the recorded bytes")


def test_the_net_current_reads_the_angular_slot_by_its_label() -> None:
    """A summand ordered ``<energy, angular, spatial>`` with ``ng == n`` is a legal space: the sign lands on the angular slot, not on slot 0."""
    from orpheus.numerics.space import TensorSpace
    from orpheus.numerics.trace import net_current

    q = g.rule("product(4,4)")
    mesh = g.cart2d()
    faces, trace = g.build_trace(mesh, q)
    face = faces[0]
    summand = trace.summand(face.key)
    n = int(summand.factor("angular").axis.shape[0])
    ng_plain = g.hand_energy_factor(n)
    moved = TensorSpace.of_axes(ng_plain, summand.factor("angular"), summand.factor("spatial"))
    view = np.random.default_rng(3).standard_normal(tuple(moved.shape))
    got = np.ascontiguousarray(net_current(moved, g.half_of(q, face)).apply(view))
    want = np.ascontiguousarray(g.hand_net_current(q, face.key, np.moveaxis(view, 1, 0)))
    if got.shape != want.shape or got.tobytes() != want.tobytes():
        pytest.fail("net_current of an <energy, angular, spatial> summand with ng == n is not the contraction over the angular slot")
