r"""N12 (#794), G20 (Q19): a cut of one face offered to another face's domain is refused.

On a 2-D Cartesian mesh at the four tangential rules, diamond difference: for each of the 12 ordered pairs of distinct faces and each tier (outflow, inflow), ``TraceRestrictionOperator.onto(holder.<tier>(A), summand_B)`` refuses
(96 of 96: 48 by the whole-summand comparison ``view != expected``, 48 by the factor's own kernel refusal). The raw constructor's outcome is recorded in prose, not asserted: it refuses 64 of 96 at the base (the parent key
reads the full content digest) and 0 of 96 once the restriction key is the parent's index-set digest, which is why ``onto`` owns the refusal.

GUARD, green at the base (``scratch/ontology/w1/open/794/m4_p5_cut_other_face.py``: 96 of 96); it is the done-when of commit C3, read on the built tree. Mutation (in-process source patch of ``onto``, ``m4_p5d_mutation.py``): ``onto``
with the comparison ``view != expected`` removed admits 32 of 96 at the base and 48 of 96 under the index-set key.
"""

from __future__ import annotations

from collections.abc import Callable

import pytest

from tests.gates.cross_method.w1 import _trace_probe_population as tp

pytestmark = pytest.mark.foundation


def offers() -> list[tuple[str, str, str, str, object, object]]:
    """The 96 offers ``(rule, A, B, tier, view_A, summand_B)``: 4 rules x 12 ordered pairs of distinct faces x 2 tiers."""
    out = []
    for name, (holder, _q) in tp.cart2d_traces().items():
        if not name.endswith("_DD"):
            continue
        keys = holder.trace.summand_labels
        for a in keys:
            for b in keys:
                if a != b:
                    for tier in ("outflow", "inflow"):
                        out.append((name, a, b, tier, getattr(holder, tier)(a), holder.trace.summand(b)))
    return out


def count_refusals(onto: Callable[[object, object], object]) -> tuple[int, int]:
    """``(refused, offered)`` of ``onto`` over the 96 offers."""
    refused = total = 0
    for _name, _a, _b, _tier, view, summand in offers():
        total += 1
        try:
            onto(view, summand)
        except (TypeError, ValueError):
            refused += 1
    return refused, total


def test_a_cut_is_refused_on_another_faces_domain() -> None:
    from orpheus.numerics.elementary_operators import TraceRestrictionOperator

    refused, total = count_refusals(TraceRestrictionOperator.onto)
    if total != 96:
        pytest.fail(f"the population holds {total} offers, expected 96 (4 rules x 12 ordered pairs x 2 tiers)")
    if refused != total:
        pytest.fail(f"onto refuses {refused} of {total} cuts offered to another face's domain, expected 96 of 96")
