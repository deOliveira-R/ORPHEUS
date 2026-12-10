r"""G06n: the trace record keeps the base's bytes (N06, spec 7.7 row G06n, decision D8).

The record ``trace_probes/trace_probes.npz`` was taken on the UNCHANGED base ``89d19f768`` by ``_trace_probe_population.write_record``, before any production
edit of unit N06, and was re-taken at N10c (R9: the trace form carries the face area) for 827 of its 1781 arrays: the metric verbs of the SN traces and their views, and the restrictions' ``.H`` applied to a seeded array (rounding, 2.2e-16); the trace record's slab keys and the diffusion trace move 0. Its population is the 12 harness SN traces, cart2d at the four tangential rules ``product(4,4)``,
``lebedev(17)``, ``level_symmetric(4)`` and the signed ``lebedev(13)`` with the diamond and the linear-discontinuous closure (a face tail), the scalar trace of the
three diffusion fixtures, and the radial interior and boundary spaces of the harness sphere and cylinder. Per trace: the (b) and (d) verbs, ``rank``,
``kernel_basis`` and the dual verbs; per face: the summand's and both views' metric verbs ((b) and (d)), the current tier's shape and diagonal, the three index sets, the two
restrictions' dense matrices and their ``.H`` matrices (and each applied to a seeded array), the tangential set read from the trace's half-ranges, and ``net_current`` on a seeded view. The harness is blind to what the record holds: it has no
tangential ordinate, and it cannot tell the box's x face form from its y face form.

Host-keyed: the arrays pass through LAPACK, so the stored bytes are compared on the stamped host and the gate FAILS on a foreign stamp with both stamps in the
message (a skip would be a silent green). It is not in the CI step. Green at the base tip by construction (two captures of the base are byte-equal). The input
that reddens it is in the unit's tree: swapping the axis a face's angular axis is minted on, or putting a factor on the face form, moves the cart2d rows.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _trace_probe_population as pop
from tests.gates.cross_method.w1 import _snapshot as snap

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_snapshot_harness.py")]

RECORD_DIR = Path(__file__).resolve().parent / "trace_probes"
RECORD_COUNT = 1781


def _require(cond: object, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _stamp_must_match() -> None:
    stamp = tuple((RECORD_DIR / "STAMP.txt").read_text().splitlines()[0].split("\t"))
    live = snap.host_stamp()
    _require(stamp == live, f"the trace record cannot be read on this host: it was taken on {stamp} and this host is {live}. Re-take it on this host at the last green commit before comparing.")


def test_the_trace_record_has_the_bases_bytes() -> None:
    _stamp_must_match()
    record = np.load(RECORD_DIR / "trace_probes.npz")
    live = {f"{f}::{n}": a for (f, n), a in pop.capture_trace_probes().items()}
    _require(len(record.files) == RECORD_COUNT, f"the record holds {len(record.files)} arrays, expected {RECORD_COUNT}")
    _require(sorted(live) == sorted(record.files), f"the population's keys differ from the record's: {sorted(set(live) ^ set(record.files))[:6]}")
    bad = [
        k
        for k in sorted(live)
        if np.ascontiguousarray(live[k]).dtype != record[k].dtype or live[k].shape != record[k].shape or np.ascontiguousarray(live[k]).tobytes() != record[k].tobytes()
    ]
    _require(not bad, f"{len(bad)} of {len(live)} trace arrays differ from the base's bytes: {bad[:6]}")


def test_the_manifest_matches_the_arrays() -> None:
    # The manifest's sha1 of each array is the array's: a hand edit of either file is read here.
    record = np.load(RECORD_DIR / "trace_probes.npz")
    rows = [line.split("\t") for line in (RECORD_DIR / "MANIFEST.txt").read_text().splitlines()]
    _require(sorted(f"{f}::{n}" for f, n, *_ in rows) == sorted(record.files), "the manifest and the arrays name different keys")
    bad = [f"{f}::{n}" for f, n, _shape, _dtype, sha in rows if snap.sha1(record[f"{f}::{n}"]) != sha]
    _require(not bad, f"{len(bad)} manifest digests differ from the stored arrays: {bad[:4]}")


def test_the_record_holds_every_case_the_harness_is_blind_to() -> None:
    _require(len((RECORD_DIR / "MANIFEST.txt").read_text().splitlines()) == RECORD_COUNT, "the manifest does not hold the expected number of lines")
    # The population the record exists for: each tangential rule with both closures, the diffusion scalar trace and the radial interior.
    keys = {tuple(line.split("\t")[:2]) for line in (RECORD_DIR / "MANIFEST.txt").read_text().splitlines()}
    fixtures = {f for f, _ in keys}
    for rule in pop.RULES:
        for scheme in pop.SCHEMES:
            _require(f"cart2d_{rule}_{scheme}" in fixtures, f"the record has no fixture for cart2d {rule} {scheme}")
    _require(all(("sn_sphere_ng2", q) in keys for q in ("radial_interior.metric_diagonal", "radial_interior.apply_metric_ones")), "the record lacks the radial interior's (b) group")
    _require(all(("diff_slab_ng2", q) in keys for q in ("scalar_trace.apply_metric", "scalar_trace.dual.apply_metric")), "the record lacks the scalar trace's (d) and dual verbs")
    _require(("cart2d_product(4,4)_LD", "xmin.slot_shape") in keys, "the record lacks the LD face tail's slot shape")
    shape = np.load(RECORD_DIR / "trace_probes.npz")["cart2d_product(4,4)_LD::xmin.slot_shape"]
    _require(len(shape) == 4, f"the LD face slot has {len(shape)} axes in the record, expected 4 (angular, energy, cell, moment tail)")
