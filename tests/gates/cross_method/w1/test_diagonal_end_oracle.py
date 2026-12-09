r"""G10b: the diagonal head's two ends equal the hand statement of 7.11-a (N10a, #756; spec rows A2d, A2h, A3, A4, A5).

The hand statement is ``_diagonal_end_oracle`` (written once; the three record gates read it too): the INTEGRATED end is ``x / w`` written exactly ``0.0`` where ``w == 0``, the DENSITY end is
``w * x``, a space applies its legs head first, and the dual swaps the ends of every leg. Every comparison is dtype, shape and ``.tobytes()``: ``0.0 == -0.0``, so ``==`` and
``assert_array_equal`` cannot see the sign of a dead slot's zero.

A2d: on ``level_symmetric(4)`` L = 2 (6 dead slots of 15) and ``folded_product(2, 4)`` L = 1 (3 of 6), with the control ``gauss_legendre(8)`` L = 2 (0 of 3), the probe ``x`` (negative at every dead
slot) and ``-x`` through the primal and dual ``apply_metric`` and ``apply_inverse_metric`` equal the hand statement in bytes and in the sign bit at the dead slots. A2h: over the harness walk (spaces and
duals, deduplicated by object identity) every factor whose axis form is a ``DiagonalMetric`` has a ``DiagonalMetric`` on DENSITY and a ``DualMetric`` on INTEGRATED; the 258 it reads are the
non-vacuity control. A2e: the pseudo-inverse of a ``DiagonalMetric`` has one body: ``apply_inverse`` and the ``inverse`` arm of ``apply_block`` both equal the hand statement in bytes, on weights where ``x / w`` and ``x * (1 / w)`` differ and with dead slots carrying a negative probe entry, so a mutation of either moves a reading (the leg computes that the two spellings differ). A3: the 12 arrays of ``snapshot_oracle`` live. A4: the 18 arrays of ``dual_oracle`` live. A5: the bulk slice of the 48 ``lifted_full_field`` arrays of ``composite_bulk_oracle`` live.

First red at ``1f6d87214``: A2d 16 of 24 byte reads and 8 of 24 sign-of-zero reads; A2h 12 of 258 factors; A3 12 of 12 arrays (163 of 432 entries); A4 18 of 18 (223 of 648); A5 14 of 48 slices (52 entries;
the 24 slab slices are controls, weight 2 cannot move). Mutations, in process: the base ``Factor._face_of`` put back reddens A2d 16 of 24 (sign 8 of 24), A2h 12 of 258, A3 12, A4 18, A5 14; the integrated
end ``(1/w) * x`` reddens A3 12, A4 18, A5 24 of 48 and A2d 6 of 24 (sign 4); the unmasked ``x / w`` and the mask writing ``0.0 * x`` redden A2d alone (bytes 8 and 4 of 24, sign 4 and 4), because no harness
head has a dead slot. Exact on any host: a live computation against the hand statement in one process, the head weights being one array read by both sides.
"""

from __future__ import annotations

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _composite_probe_population as cp
from tests.gates.cross_method.w1 import _diagonal_end_oracle as oracle
from tests.gates.cross_method.w1 import _dual_probe_population as dp
from tests.gates.cross_method.w1 import _fixtures as fx
from tests.gates.cross_method.w1 import _snapshot as snap

pytestmark = pytest.mark.foundation

_DEAD_FRAMES = (("level_symmetric", (4,), 2, 6), ("folded_product", (2, 4), 1, 3), ("gauss_legendre", (8,), 2, 0))
HARNESS_DIAGONAL_FACTORS = 258


def _require(cond: object, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _same(a, b) -> bool:
    a, b = np.ascontiguousarray(a), np.ascontiguousarray(b)
    return a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes()


def _flat(a) -> np.ndarray:
    return np.ascontiguousarray(np.asarray(a)).reshape(-1)


@pytest.mark.verifies("spaces-diagonal-ends-dead")
def test_a_dead_slot_reads_the_one_spelling() -> None:
    from orpheus.numerics.frame_faces import angular_frame, basis_space
    from orpheus.numerics.quadrature.directional import Quadrature

    byte_reads = sign_reads = bad_bytes = bad_signs = 0
    dead_total = negative_dead = 0
    for factory, args, L, expected_dead in _DEAD_FRAMES:
        frame = angular_frame(getattr(Quadrature, factory)(*args), L)
        space = basis_space(frame)
        w = np.diagonal(np.asarray(frame.discrete_gram, dtype=float))
        dead = w == 0.0
        _require(int(dead.sum()) == expected_dead, f"{factory}{args} L={L}: {int(dead.sum())} dead slots, expected {expected_dead}: the leg would be vacuous")
        dead_total += int(dead.sum())
        probe = np.where(dead, -1.0, 1.0) * (1.0 + np.arange(w.size) / 10.0)
        dual = space.dual()
        for x in (probe, -probe):
            negative_dead += int(np.count_nonzero(x[dead] < 0))
            integrated, density = oracle.integrated_end(x, w), oracle.density_end(x, w)
            xs = x.reshape(space.shape)
            reads = (
                ("apply_metric", space.apply_metric, integrated),
                ("apply_inverse_metric", space.apply_inverse_metric, density),
                ("dual.apply_metric", dual.apply_metric, density),
                ("dual.apply_inverse_metric", dual.apply_inverse_metric, integrated),
            )
            for verb, method, want in reads:
                got = _flat(method(xs))
                byte_reads += 1
                bad_bytes += not _same(got, want)
                sign_reads += 1
                bad_signs += not bool(np.all(np.signbit(got[dead]) == np.signbit(want[dead])))
    _require(dead_total == 9 and negative_dead >= 1, f"the dead-slot leg is vacuous: {dead_total} dead slots, {negative_dead} negative probe entries at them")
    _require(
        bad_bytes == 0 and bad_signs == 0,
        f"{bad_bytes} of {byte_reads} byte reads and {bad_signs} of {sign_reads} sign-of-zero reads differ from the hand statement (the integrated end writes +0.0 at a dead slot, the density end 0 * x)",
    )


def test_the_pseudo_inverse_of_a_diagonal_metric_has_one_body() -> None:
    from orpheus.numerics.metric import DiagonalMetric

    # Weights on which ``x / w`` and ``x * (1 / w)`` DISAGREE (3, 7, 10 and 0.1 have inexact reciprocals; 2, 0.5 and 4 do not), and a seeded normal probe.
    w = np.array([[3.0, 0.0, 7.0], [0.0, 10.0, 0.1]])
    probe = np.random.default_rng(5).standard_normal(w.shape)
    probe = np.where(w == 0.0, -np.abs(probe), probe)
    _require(int((w == 0.0).sum()) == 2 and bool(np.all(probe[w == 0.0] < 0)), "the one-body leg is vacuous: it needs dead slots with a negative probe entry")
    for x in (probe, np.stack([probe, -probe], axis=-1)):
        wb = np.broadcast_to(w.reshape(w.shape + (1,) * (x.ndim - w.ndim)), x.shape)
        division, product = x / np.where(wb != 0.0, wb, 1.0), x * (1.0 / np.where(wb != 0.0, wb, 1.0))
        _require(bool(np.any((division != product) & (wb != 0.0))), "the one-body leg is vacuous: x / w and x * (1 / w) agree on every live entry of its probe")
    metric = DiagonalMetric(w)
    reads = {"flat": probe, "payload": np.stack([probe, -probe], axis=-1)}
    bad = []
    for chart, x in reads.items():
        wb = w.reshape(w.shape + (1,) * (x.ndim - w.ndim))
        want = oracle.integrated_end(x, np.broadcast_to(wb, x.shape))
        if not _same(metric.apply_inverse(x), want):
            bad.append(f"apply_inverse.{chart}")
        if not _same(metric.apply_block(x, start=0, block_shape=w.shape, inverse=True), want):
            bad.append(f"apply_block.inverse.{chart}")
    lead = np.stack([probe, 2.0 * probe])
    want = oracle.integrated_end(lead, np.broadcast_to(w, lead.shape))
    if not _same(metric.apply_block(lead, start=1, block_shape=w.shape, inverse=True), want):
        bad.append("apply_block.inverse.start1")
    _require(not bad, f"{len(bad)} of 5 reads of the integrated end differ from the hand statement: {bad}")


def _walk_diagonal_factors() -> tuple[int, list[str]]:
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.metric import DiagonalMetric, DualMetric

    seen: dict[int, object] = {}  # keeps each space alive, so an id is never reused by a later space
    found = {"count": 0}
    bad: list[str] = []

    def walk(space, where: str) -> None:
        if space is None:
            return
        for side, sp in (("space", space), ("dual", space.dual())):
            if type(sp).__name__ == "DirectSumSpace":
                for _label, sub in sp.summands:
                    walk(sub, where)
            elif hasattr(sp, "factors") and id(sp) not in seen:
                seen[id(sp)] = sp
                for factor in sp.factors:
                    if isinstance(factor.axis.form, DiagonalMetric):
                        found["count"] += 1
                        want = DiagonalMetric if factor.chart is VarianceChart.DENSITY else DualMetric
                        if not isinstance(factor.form, want):
                            bad.append(f"{where}.{side}: {factor.chart.name} end is {type(factor.form).__name__}, expected {want.__name__}")

    for kind in fx.SN_KINDS:
        for ng in fx.GROUPS:
            problem, _ = fx.sn_problem(kind, ng)
            for name, getter, _groups in snap.SN_ROWS:
                walk(getter(problem), f"{snap.sn_fixture_name(kind, ng)}.{name}")
    for ng in fx.GROUPS:
        mesh, _solver, _ = fx.diffusion_problem(ng)
        for name, getter, _groups in snap.DIFFUSION_ROWS:
            walk(getter(mesh), f"{snap.diffusion_fixture_name(ng)}.{name}")
    return found["count"], bad


def test_every_diagonal_factor_of_the_harness_has_one_end_pair() -> None:
    count, bad = _walk_diagonal_factors()
    _require(count == HARNESS_DIAGONAL_FACTORS, f"the walk read {count} diagonal-axis factors, expected {HARNESS_DIAGONAL_FACTORS}: the population moved or the walk is vacuous")
    _require(not bad, f"{len(bad)} of {count} diagonal-axis factors are off the one end pair: {bad[:6]}")


@pytest.mark.verifies("spaces-diagonal-ends")
def test_snapshot_arrays_equal_the_hand_statement() -> None:
    want = oracle.snapshot_oracle()
    _require(len(want) == 12, f"the snapshot oracle names {len(want)} arrays, expected 12")
    bad = []
    for kind in oracle.DIAGONAL_HEAD_KINDS:
        for ng in fx.GROUPS:
            problem, _ = fx.sn_problem(kind, ng)
            space = problem.moment_space(2)
            v = snap._probe_vector(int(space.n_coordinates))
            fixture = snap.sn_fixture_name(kind, ng)
            for verb in ("apply_metric", "apply_inverse_metric"):
                key = (fixture, f"d.moment_space(2).{verb}")
                if not _same(snap._apply(space, verb, v), want[key]):
                    bad.append(key)
    _require(not bad, f"{len(bad)} of {len(want)} snapshot arrays differ from the hand statement: {bad[:6]}")


@pytest.mark.verifies("spaces-diagonal-ends")
def test_dual_arrays_equal_the_hand_statement() -> None:
    want = oracle.dual_oracle()
    _require(len(want) == 18, f"the dual oracle names {len(want)} arrays, expected 18")
    live = dp.capture_dual_probes()
    missing = [k for k in want if k not in live]
    _require(not missing, f"the dual population lacks {len(missing)} oracle keys: {missing[:4]}")
    bad = [k for k in want if not _same(live[k], want[k])]
    _require(not bad, f"{len(bad)} of {len(want)} dual arrays differ from the hand statement (the ends swapped): {bad[:6]}")


@pytest.mark.verifies("spaces-diagonal-ends")
def test_composite_bulk_equals_the_hand_statement() -> None:
    want = oracle.composite_bulk_oracle()
    _require(len(want) == 48, f"the composite oracle names {len(want)} slices, expected 48")
    live: dict[tuple[str, str], np.ndarray] = {}
    for kind in ("slab", "box"):
        for ng in fx.GROUPS:
            problem, _ = fx.sn_problem(kind, ng)
            space = cp._lifted_full_field(problem)
            _require(space.summands[0][0] == "bulk", f"{kind} ng{ng}: the first summand of the lifted full field is {space.summands[0][0]!r}, not 'bulk'")
            fixture = f"{snap.sn_fixture_name(kind, ng)}.lifted_full_field"
            for quantity, array in cp.arrays_of(space, typed=False).items():
                live[(fixture, quantity)] = array
    bad = [k for k, w in want.items() if not _same(_flat(live[k])[: w.size], w)]
    _require(not bad, f"{len(bad)} of {len(want)} bulk slices differ from the hand statement: {bad[:6]}")
