r"""A flat face field on a summed space, the row that reads no stored record (N06 K7, ruling W28; split from ``test_flat_member_on_a_summed_space.py`` by N07).

Over the harness full fields (bulk ⊕ trace) and radial fields (interior ⊕ boundary), a flat block sits on a summed summand only where that summand is
one of the new sums (an angular trace or a radial sum), and no composite block sits on a summand that is not a sum: a spy on
``DirectSumSpace._block_forms`` counts the four cells.

Exact on any host: the row counts which of four cells each block falls in, from the types and the structure of the spaces alone; it compares no
float and loads no record, so it reads the same on every platform and is listed in the CI step "The space algebra gates (W1)".
"""

from __future__ import annotations

import pytest

from tests.gates.cross_method.w1 import _composite_probe_population as pop, _fixtures as fx, _snapshot as snap

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_composite_record_bytes.py")]

CASES = [("slab", 2, "full_field_space"), ("box", 2, "full_field_space"), ("sphere", 2, "full_field_space"), ("sphere", 2, "radial_field_space"),
         ("cylinder", 2, "radial_field_space")]


def _composite(kind: str, ng: int, which: str):
    problem, _ = fx.sn_problem(kind, ng)
    return f"{snap.sn_fixture_name(kind, ng)}.{which}", (problem.full_field_space if which == "full_field_space" else problem.radial_characteristic_field_space)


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
