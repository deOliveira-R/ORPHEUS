r"""G08a: the pair derives the residual and the functional space, cell by cell (N08 spec 7.9, law L11; rulings R9, R13, R17, R24).

Two rows. ``test_twelve_cells`` reads the 12 cells of the table of 7.13 (4 spaces by 3 labels) from the 3-label pair against hand literals, each cell a
``(Kind, VarianceChart)`` pair of enum members written here, and the kinds of the four spaces (trial and residual measures, test and functional functions on
every slot). ``test_round_trip`` is a CONSISTENCY check of two production derivations of one upstream (``residual_space.riesz(on=node_tested).dual() == test``
and the same for the functional); the row a mutation of the derivation must redden is the cell row, because a mutation that moves both sides inside one call
leaves the round trip true (R24).

The class under test is read from the module ``pair_class`` at call time; the proof-of-teeth battery re-points the name to a text-edited copy.

Reading at the base tip ``3d61767f7``: both rows red, ``ModuleNotFoundError: No module named 'orpheus.numerics.trial_test'``. Exact on any host: enum members,
integers and equalities of spaces; nothing is compared as a float.
"""

from __future__ import annotations

from typing import Any

import pytest

from tests.gates.numerics.w1._pair_probe import D, F, I, M, cell, fn3, trial3

pytestmark = pytest.mark.foundation


def pair_class() -> Any:
    """The class under test: the one name the proof-of-teeth battery re-points (R24); its import is read at call time, so the file collects on a tree without the module."""
    from orpheus.numerics.trial_test import TrialTest

    return TrialTest


#: 7.13, written from the definitions: ``dual`` flips kind and chart of a slot, ``riesz`` on a node-tested slot flips the chart back; ``energy`` is formless
#: (the chart is implied by the kind).
TABLE = {
    "trial": {"angular": (M, D), "energy": (M, I), "spatial": (M, D)},
    "residual_space": {"angular": (M, D), "energy": (M, I), "spatial": (M, I)},
    "test": {"angular": (F, D), "energy": (F, D), "spatial": (F, D)},
    "functional_space": {"angular": (F, D), "energy": (F, D), "spatial": (F, I)},
}


def _pair():
    return pair_class()(trial3(), fn3(), frozenset({"angular"}))


def test_twelve_cells() -> None:
    pair = _pair()
    wrong = {(role, label): (cell(getattr(pair, role), label), want)
             for role, row in TABLE.items() for label, want in row.items() if cell(getattr(pair, role), label) != want}
    assert not wrong, f"cells that differ from 7.13 ({len(wrong)} of 12): {wrong}"
    kinds = {"trial": M, "residual_space": M, "test": F, "functional_space": F}
    for role, kind in kinds.items():
        assert {cell(getattr(pair, role), label)[0] for label in ("angular", "energy", "spatial")} == {kind}, f"{role} is not uniformly {kind}"


def test_round_trip() -> None:
    """A consistency check: two derivations of one upstream agree."""
    pair = _pair()
    on = frozenset({"angular"})
    assert pair.residual_space.riesz(on=on).dual() == pair.test, "the residual does not round-trip to the test"
    assert pair.functional_space.riesz(on=on).dual() == pair.trial, "the functional does not round-trip to the trial"
    assert pair.trial != pair.test, "control: the trial is not the test"
