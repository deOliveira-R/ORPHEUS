r"""A flat face field on a summed space, as a block of an outer sum (N06 K7, ruling W28; issue #760, retiring at N10).

After the swap the angular trace and the two radial spaces are direct sums, while the fields production carries on them are flat members
(``AngularBoundaryFlux``, the radial interior and boundary fluxes). ``DirectSumSpace._block_forms`` decides each block's form once, by the
composite protocol, for ``_on_blocks``, ``inner_product`` and ``with_coordinates``; the flat arm of ``inner_product`` is one ``np.sum`` over
the flat chart, the order the legacy leaf used.

Rows:
(a) on the harness full fields (bulk ⊕ trace) and radial fields (interior ⊕ boundary), whose second block is a flat member of a summed
    space, the three verbs give the bytes the composite record holds (taken on the base, with the legacy leaves):
    ``primal.apply_metric.carrier_to_flat``, ``primal.apply_inverse_metric.carrier_to_flat``, ``primal.inner_product``,
    ``primal.member_roundtrip``;
(b) the flat arm written as the sum of the summands' pairings changes recorded inner products (the mutation, in process);
(c) over the same composites, a flat block sits on a summed summand only where that summand is one of the new sums (an angular trace or
    a radial sum), and no composite block sits on a summand that is not a sum.
The record is host-keyed (its stamp), so this file stays out of the CI step, as ``test_composite_record_bytes.py`` does.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _composite_probe_population as pop, _fixtures as fx, _snapshot as snap

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_composite_record_bytes.py")]

RECORD = Path(__file__).resolve().parent / "composite_probes" / "composite_probes.npz"
VERBS = ("primal.apply_metric.carrier_to_flat", "primal.apply_inverse_metric.carrier_to_flat", "primal.inner_product", "primal.member_roundtrip")
CASES = [("slab", 2, "full_field_space"), ("box", 2, "full_field_space"), ("sphere", 2, "full_field_space"), ("sphere", 2, "radial_field_space"),
         ("cylinder", 2, "radial_field_space")]


def _composite(kind: str, ng: int, which: str):
    problem, _ = fx.sn_problem(kind, ng)
    return f"{snap.sn_fixture_name(kind, ng)}.{which}", (problem.full_field_space if which == "full_field_space" else problem.radial_characteristic_field_space)


@pytest.mark.parametrize("kind, ng, which", CASES)
def test_a_flat_member_on_a_summed_space_gives_the_legacy_leafs_bytes(kind: str, ng: int, which: str) -> None:
    from orpheus.numerics.direct_sum import DirectSumSpace

    name, space = _composite(kind, ng, which)
    x = space.member(snap._probe_vector(int(space.n_coordinates)))
    flat_on_sums = [label for (label, s), block in zip(space.summands, x.blocks) if isinstance(s, DirectSumSpace) and not hasattr(block, "blocks")]
    if not flat_on_sums:
        pytest.fail(f"{name}: no block is a flat member of a summed space, so the row does not exercise the case")
    live = pop.arrays_of(space)
    recorded = np.load(RECORD)
    for verb in VERBS:
        want = recorded[f"{name}::{verb}"]
        got = np.ascontiguousarray(live[verb])
        if got.shape != want.shape or got.dtype != want.dtype or got.tobytes() != want.tobytes():
            pytest.fail(f"{name}: {verb} differs from the recorded bytes")


def test_the_flat_arm_as_summand_pairings_changes_recorded_inner_products(monkeypatch: pytest.MonkeyPatch) -> None:
    from orpheus.numerics import direct_sum as ds

    original = ds.DirectSumSpace.inner_product

    def per_summand(self, x, y):
        if ds._is_flat(x):
            px, py = self.layout.unpack(np.asarray(self.coordinates_of(x))), self.layout.unpack(np.asarray(self.coordinates_of(y)))
            return float(sum(s.inner_product(px[l].reshape(s.shape), py[l].reshape(s.shape)) for l, s in self.summands))
        return original(self, x, y)

    monkeypatch.setattr(ds.DirectSumSpace, "inner_product", per_summand)
    recorded = np.load(RECORD)
    moved = []
    for kind, ng, which in CASES:
        name, space = _composite(kind, ng, which)
        got = np.ascontiguousarray(pop.arrays_of(space)["primal.inner_product"])
        if got.tobytes() != recorded[f"{name}::primal.inner_product"].tobytes():
            moved.append(name)
    if not moved:
        pytest.fail("the per-summand pairing reproduces every recorded inner product: the row cannot tell the two orders apart")


def test_a_flat_block_sits_on_a_summed_summand_only_where_the_summand_is_a_new_sum(monkeypatch: pytest.MonkeyPatch) -> None:
    from orpheus.numerics import direct_sum as ds
    from orpheus.numerics.trace import is_angular_trace, is_radial_boundary, is_radial_interior

    cells: dict[str, int] = {"flat on a new sum": 0, "flat on another sum": 0, "composite on a non-sum": 0, "composite on a sum": 0}
    original = ds.DirectSumSpace._block_forms

    def spy(self, x, verb):
        out = original(self, x, verb)
        for _, s, _block, flat in out:
            if flat and isinstance(s, ds.DirectSumSpace):
                cells["flat on a new sum" if (is_angular_trace(s) or is_radial_interior(s) or is_radial_boundary(s)) else "flat on another sum"] += 1
            elif not flat:
                cells["composite on a sum" if isinstance(s, ds.DirectSumSpace) else "composite on a non-sum"] += 1
        return out

    monkeypatch.setattr(ds.DirectSumSpace, "_block_forms", spy)
    for kind, ng, which in CASES:
        _, space = _composite(kind, ng, which)
        pop.arrays_of(space)
    if cells["flat on a new sum"] == 0:
        pytest.fail(f"the spy saw no flat block on a new sum, so the row is blind: {cells}")
    if cells["flat on another sum"] or cells["composite on a non-sum"]:
        pytest.fail(f"an off-diagonal cell is reached outside the new sums: {cells}")
