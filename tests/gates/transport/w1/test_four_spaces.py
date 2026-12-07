r"""G08f: ``FourSpaces`` reads the pair's four members under transport's names and stores nothing twice (N08 spec 6.9, "Alternative A", ruled by the user, 2026-12-06).

Four rows, one per name, each an identity: ``flux is pair.trial``, ``source is pair.residual_space``, ``importance is pair.test``, ``response is pair.functional_space``; and one row that the class holds the pair
and no other datum (its only dataclass field is ``pair``) and refuses assignment. The names are transport's reading of the pair's structural members (R13); the verbs ``importance_source`` and
``response_flux`` are unit N09's and do not exist here.

Reading at the base of this commit: every row red, ``ModuleNotFoundError: No module named 'orpheus.transport.four_spaces'``. Exact on any host: identities and field names.
"""

from __future__ import annotations

import dataclasses
from typing import Any

import pytest

from orpheus.numerics.trial_test import TrialTest
from tests.gates.numerics.w1._pair_probe import fn3, trial3

pytestmark = pytest.mark.foundation


def four_spaces_class() -> Any:
    """The class under test, imported at call time so the file collects on a tree without the module."""
    from orpheus.transport.four_spaces import FourSpaces

    return FourSpaces


def _pair() -> TrialTest:
    return TrialTest(trial3(), fn3(), frozenset({"angular"}))


def test_flux_is_the_trial() -> None:
    pair = _pair()
    assert four_spaces_class()(pair).flux is pair.trial


def test_source_is_the_residual_space() -> None:
    pair = _pair()
    assert four_spaces_class()(pair).source is pair.residual_space


def test_importance_is_the_test() -> None:
    pair = _pair()
    assert four_spaces_class()(pair).importance is pair.test


def test_response_is_the_functional_space() -> None:
    pair = _pair()
    assert four_spaces_class()(pair).response is pair.functional_space


def test_the_class_holds_the_pair_and_nothing_else() -> None:
    cls = four_spaces_class()
    assert [f.name for f in dataclasses.fields(cls)] == ["pair"], "the class stores the pair only: the four names are read, never stored"
    four = cls(_pair())
    with pytest.raises(dataclasses.FrozenInstanceError):
        four.pair = _pair()  # type: ignore[misc]
