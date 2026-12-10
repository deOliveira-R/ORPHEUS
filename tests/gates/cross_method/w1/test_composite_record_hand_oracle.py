r"""N10c amendment, row R35: the moved keys of the composite record that a hand statement reaches are held by it, and the partition of all 345 is stated.

The composite record (``composite_probes/composite_probes.npz``) was re-taken when the trace form gained the face area (``9fd2fc145``: 345 of its 1195 arrays moved). A re-taken array is evidence only where an
oracle that does not read production holds it. The oracle here is the hand diagonal of the coupled space of an SN fixture: ``g_bulk_measure`` (raw cell volumes times the quadrature weights) followed, face by face,
by ``(|c| w) * g_face_area`` (the hand cosine form times the hand area, raw edges and coordinate system), with the dual's diagonal its reciprocal. The keys it reaches are ``metric_diagonal``, ``apply_metric.*`` and
``apply_inverse_metric.*`` (``d * v`` and ``v / d`` on the probe vector of the record). It is a hand statement built from no production space, and it is held on the stored record, so the row is host-independent.

Tolerance: ``4 eps`` relative, with its cause. The production diagonal is the concatenation of the bulk block (``V_cell * w``, a product the hand builds in another association) and the trace blocks (one product of two
doubles per slot), and ``apply_metric`` is one more product with the probe vector; bytes are asserted only where a route is one product of two doubles (the face slots, row C1 of ``test_trace_area.py``), not here.

The row reaches 180 keys of the record (120 of them among the moved 345; the rest are slab keys and keys of the unmoved layouts, area 1). Control: the same hand diagonal WITHOUT the area (the counting form of the base) differs from the record on exactly the 120 moved keys it reaches (the base record read different on 120 of 120).

Partition of the 345 moved keys (the counts were read at ``0fea1c208`` against the base record ``bcc106ff8`` by the QA instrument ``qa_3_n2.py``, the keys this row reaches being the ``hand`` rows):

=========================  =======  =========  =====  =============================================================================================
class of fixture           moved    held by    bytes  regression only (reason)
                                    hand
=========================  =======  =========  =====  =============================================================================================
``full_field_space``       153      90         9      63: scalars (``inner_product``, ``norm``: a reduction the instrument does not rebuild)
``system.space`` (System B  153      30         3      123: the ray block and the coupled layout of System B (sizes differ from the hand diagonal)
rays and the coupled
spaces)
``lifted_full_field``      30       0          0      30: the moment layout of the lift (not reached by the hand diagonal)
``timed_full_field``       9        0          0      9: the time-stamped layout and its scalars (not reached)
total                      345      120        12     225 regression only (a stored array of an unchanged-in-meaning composite, re-taken; evidence of no oracle)
=========================  =======  =========  =====  =============================================================================================

The earlier claim of ``9fd2fc145``'s body (255 keys "with an oracle": 156 + 57 + 42) is withdrawn: the 156 compared the record with the record's own diagonal, which is self-consistency, and 57 + 42 were read from the
record's other keys; the figure with an oracle that does not read production is 120.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _snapshot as snap
from tests.gates.cross_method.w1._fixtures import sn_problem
from tests.gates.cross_method.w1._trace_gate_fixtures import hand_flat_weight
from tests.gates.sn._test_helpers import g_bulk_measure, g_face_area

pytestmark = [pytest.mark.foundation]

RECORD = Path(__file__).resolve().parent / "composite_probes" / "composite_probes.npz"
_EPS = float(np.finfo(float).eps)


def _hand(problem, with_area: bool) -> np.ndarray:
    bulk = np.broadcast_to(g_bulk_measure(problem), tuple(problem.full_field_space.summand("bulk").shape)).ravel()
    blocks = [bulk]
    for face in problem.angular_trace.layout.blocks:
        shape = tuple(problem.angular_trace.summand(face).shape)
        form = hand_flat_weight(problem.quad, face, shape).reshape(shape)
        if with_area:
            area = np.asarray(g_face_area(problem, face), dtype=float)
            form = form * area.reshape((1, 1) + area.shape if area.ndim else ())
        blocks.append(form.reshape(-1))
    return np.concatenate(blocks)


def _reached() -> list[tuple[str, str, str]]:
    """The keys of the SN composites a hand diagonal of the right size reaches: ``(key, verb, tag)``."""
    record = np.load(RECORD)
    out = []
    for key in record.files:
        fixture, name = key.split("::")
        if not fixture.startswith("sn_") or fixture.split(".", 1)[1] not in {"full_field_space", "system.space"}:
            continue
        tag, _, verb = name.partition(".")
        if verb == "metric_diagonal" or verb.startswith(("apply_metric.", "apply_inverse_metric.")):
            out.append((key, verb, tag))
    return out


def _held(with_area: bool) -> tuple[int, list[str]]:
    record = np.load(RECORD)
    cache: dict[tuple[str, int], np.ndarray] = {}
    held, differs = 0, []
    for key, verb, tag in _reached():
        fixture = key.split("::")[0]
        stem = fixture.split(".")[0]
        kind, ng = stem.split("_")[1], int(stem[-1])
        if (kind, ng) not in cache:
            cache[(kind, ng)] = _hand(sn_problem(kind, ng)[0], with_area=with_area)
        hand = cache[(kind, ng)]
        diagonal = record[f"{fixture}::{tag}.metric_diagonal"] if f"{fixture}::{tag}.metric_diagonal" in record.files else None
        if diagonal is None or diagonal.size != hand.size:
            continue
        hd = 1.0 / hand if tag == "dual" else hand
        value = record[key]
        if verb == "metric_diagonal":
            expected = hd
        else:
            v = snap._probe_vector(diagonal.size)
            if value.size != diagonal.size:
                continue
            expected = hd * v if verb.startswith("apply_metric.") else v / hd
        held += 1
        if not np.allclose(value, expected, rtol=4 * _EPS, atol=0):
            differs.append(key)
    return held, differs


def test_the_hand_diagonal_holds_the_moved_composite_keys_it_reaches() -> None:
    """The record's metric keys equal the hand diagonal (with the area) to ``4 eps``, on every key the hand reaches; at least 120 keys are reached."""
    held, differs = _held(with_area=True)
    assert not differs, f"{len(differs)} of {held} keys differ from the hand diagonal: {differs[:5]}"
    assert held >= 120, held


def test_the_control_without_the_area_reads_different() -> None:
    """The counting-form hand diagonal (no area) differs from the record on at least 120 keys: the oracle can fail."""
    held, differs = _held(with_area=False)
    assert len(differs) >= 120, (len(differs), held)
