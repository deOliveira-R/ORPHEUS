r"""G05m: the composite record keeps its stored bytes (the base's, except the 14 arrays N10a re-took; N05, spec 7.6 row G05m, decision ON05-11, additions ON05-22).

The record ``composite_probes/composite_probes.npz`` (1195 arrays) was taken on the UNCHANGED base ``ccecdc365`` by ``_composite_probe_population.write_record``,
before any production edit of the unit, over the tracked population builder, which names neither class N05 retires. Its population: the 33 composites of the 15 harness
fixtures (21 full fields, 12 coupled spaces, 6 of them System B ray instances reached through ``radial_characteristic_field_space``), each in both charts, primal and dual
(``apply_metric``, ``apply_inverse_metric`` flat, through the typed carrier, and with a two-column payload), ``rank``, ``kernel_basis``, ``metric_diagonal``,
``inner_product``, ``norm``, the member round trip; and the additions of ON05-22: a lifted full field (the moment bulk of ``angular_lift.py``, the codomain of
``BulkAnalysisOperator``) on the slab and the box, a ``TimedFullField`` with one frame in its history, the kernels of the loss-kernel gauge through its hand slices of the
bulk size (the harness's 12 SN fixtures all predict an empty kernel, 0 summands, so two all-specular 2-D boxes are built by the population builder on which both predictors answer: 112 arrays), the
diffusion solver's predicted kernel (0 summands on the 3 fixtures: the count rows only) and the group of each coordinate of the diffusion solver's full field (taken then by the solver's own method, now by ``full_field_space.axis_index_of_coordinates("energy")``). It was re-taken by N10a for the 14 ``lifted_full_field`` arrays of the box (#756), and by N10c (R9: the trace form carries the face area) for the 345 arrays of the 24 SN composites whose trace summand carries the area (the metric diagonal, both chart applications of the metric and its inverse, ``inner_product`` and ``norm``: the slab composites move 0); a later unit that moves a key re-takes it for that key with ``python -O -m tests.gates.cross_method.w1._composite_probe_population DIRECTORY``.

Host-keyed: the arrays pass through LAPACK, so the stored bytes are compared on the stamped host and the gate FAILS on a foreign stamp with both stamps in the message
(a skip would be a silent green); it is not in the CI step. GREEN at the tip of N10a by construction (the record is the base's except the 14 re-taken arrays, two captures byte-equal); the input that
reddens it is in the unit's tree: ``reverse the summand order of the sum's pack`` moves the metric rows of the typed chart and of the flat chart together (the record
holds the 42 arrays of the harness's (d) group, which the sum's metric must reach in slot order, and 585 more).

Three answers change by ruling: ``unit``, ``integral`` and ``has_coordinate_cone`` of a sum (ON05-10, ON05-25). The record holds no key for them; the key arm parses the
manifest, with a planted key as its positive control. The harness shares 42 arrays with the record (the ``d`` group of the composite spaces); the control row reads 42 of 42.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _composite_probe_population as pop
from tests.gates.cross_method.w1 import _snapshot as snap

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_snapshot_harness.py")]

RECORD_DIR = Path(__file__).resolve().parent / "composite_probes"
HARNESS_DIR = Path(__file__).resolve().parent / "snapshots"
RECORD_COUNT = 1195


def _require(cond: object, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _stamp_must_match() -> None:
    stamp = tuple((RECORD_DIR / "STAMP.txt").read_text().splitlines()[0].split("\t"))
    live = snap.host_stamp()
    _require(stamp == live, f"the composite record cannot be read on this host: it was taken on {stamp} and this host is {live}. Re-take it on this host at the last green commit before comparing.")


def test_the_composite_record_has_the_bases_bytes() -> None:
    _stamp_must_match()
    record = np.load(RECORD_DIR / "composite_probes.npz")
    live = {f"{f}::{n}": a for (f, n), a in pop.capture_composite_probes().items()}
    _require(len(record.files) == RECORD_COUNT, f"the record holds {len(record.files)} arrays, expected {RECORD_COUNT}")
    _require(sorted(live) == sorted(record.files), f"the population's keys differ from the record's: {sorted(set(live) ^ set(record.files))[:6]}")
    bad = [
        k
        for k in sorted(live)
        if np.ascontiguousarray(live[k]).dtype != record[k].dtype or live[k].shape != record[k].shape or np.ascontiguousarray(live[k]).tobytes() != record[k].tobytes()
    ]
    _require(not bad, f"{len(bad)} of {len(live)} composite arrays differ from the stored record: {bad[:6]}")


def test_the_record_holds_no_key_for_the_three_answers_that_change_by_ruling() -> None:
    manifest_keys = [tuple(line.split("\t")[:2]) for line in (RECORD_DIR / "MANIFEST.txt").read_text().splitlines()]
    npz_keys = [tuple(k.split("::")) for k in np.load(RECORD_DIR / "composite_probes.npz").files]
    _require(len(manifest_keys) == RECORD_COUNT and sorted(manifest_keys) == sorted(npz_keys), "the manifest and the arrays name different keys")
    found = pop.record_keys_are_admissible(manifest_keys)
    _require(not found, f"the record holds keys for answers that change by ruling (ON05-10, ON05-25): {found[:4]}")


def test_the_key_predicate_reads_a_planted_key() -> None:
    # Positive control of the arm above: the predicate finds each forbidden verb in a planted manifest, and nothing in a clean one.
    for verb in pop.FORBIDDEN_VERBS:
        planted = [("sn_slab_ng1.full_field_space", f"primal.{verb}")]
        _require(pop.record_keys_are_admissible(planted) == planted, f"the key predicate does not read a planted {verb!r} key")
    _require(pop.record_keys_are_admissible([("f", "primal.apply_metric.flat")]) == [], "the key predicate reads a clean key as forbidden")


def test_the_record_shares_42_arrays_with_the_harness() -> None:
    # The harness's (d) group on a composite space is the record's flat apply_metric / apply_inverse_metric of the same seeded vector: 42 of 42 equal.
    _stamp_must_match()
    _stamp, lines = snap.read_manifest(HARNESS_DIR / "MANIFEST.txt")
    harness = {(f, n): sha for f, n, _shape, _dtype, sha in (line.split("\t") for line in lines)}
    record = np.load(RECORD_DIR / "composite_probes.npz")
    shared = equal = 0
    for key in record.files:
        fixture_and_space, quantity = key.split("::")
        fixture, _, space = fixture_and_space.partition(".")
        harness_space = {"full_field_space": "full_field_space", "radial_field_space": "radial_characteristic_field_space"}.get(space)
        for verb in ("apply_metric", "apply_inverse_metric"):
            if harness_space is not None and quantity == f"primal.{verb}.flat":
                shared += 1
                equal += harness.get((fixture, f"d.{harness_space}.{verb}")) == snap.sha1(record[key])
    _require(shared == 42 and equal == 42, f"the record shares {shared} arrays with the harness and {equal} are byte-equal; expected 42 of 42")


def test_the_retaken_pairing_keys_equal_the_packed_hand_statement() -> None:
    """B10 (N10b, #760). After the stamp check: every stored ``inner_product`` and ``norm`` key of the record satisfies ``abs(stored - hand) <= 2 n eps sum|terms|`` against the packed hand statement
    ``np.sum(apply_metric(cx) * cy)`` of the same pair, rebuilt as ``arrays_of`` builds it (``x = member(probe)``, ``y = member(default_rng(7).standard_normal(n))``; the timed pair as ``_timed_pair``). The leg above keeps every stored array
    bytewise equal to the live one, so at the commit stored == live (bytes) and stored ~ hand (the cause's tolerance): the re-taken keys are held by a statement that is not the pairing's own loop. Host-keyed (the stored record), so not in the CI step."""
    from tests.gates.cross_method.w1 import _face_carrier_population as fp
    from tests.gates.cross_method.w1 import _fixtures as fx
    from tests.gates.cross_method.w1 import test_direct_sum_on_problems as dsp

    _stamp_must_match()
    record = np.load(RECORD_DIR / "composite_probes.npz")
    read = 0
    for name, space in dsp.composites():
        n = int(space.n_coordinates)
        x = space.member(snap._probe_vector(n))
        y = space.member(np.random.default_rng(pop._SECOND_SEED).standard_normal(n))
        cx, cy = np.asarray(x.to_flat()), np.asarray(y.to_flat())
        for tag, sp in (("primal", space), ("dual", space.dual())):
            stored = float(record[f"{name}::{tag}.inner_product"][0])
            _require(fp.within_the_cause(sp, stored, cx, cy), f"{name}::{tag}.inner_product: the stored {stored!r} is outside the bound of the cause of the packed hand statement")
            read += 1
        key = f"{name}::primal.norm"
        if key in record.files:
            _require(fp.norm_within_the_cause(space, float(record[key][0]), cx), f"{key}: the stored norm is outside the bound of the cause")
            read += 1
    for kind in fx.SN_KINDS:
        for ng in fx.GROUPS:
            key = f"{snap.sn_fixture_name(kind, ng)}.timed_full_field::timed.inner_product"
            if key not in record.files:
                continue
            problem, _ = fx.sn_problem(kind, ng)
            space, timed = pop._timed_pair(problem)
            cx = np.asarray(timed.to_flat())
            _require(fp.within_the_cause(space, float(record[key][0]), cx, cx), f"{key}: the stored value is outside the bound of the cause")
            read += 1
    _require(read == 105, f"{read} stored inner_product and norm keys were read, expected 105")
