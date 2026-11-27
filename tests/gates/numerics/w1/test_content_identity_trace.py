r"""The content-identity roster of ``FaceSpec`` (N06, spec 6.7 and 7.7 G06k).

``FaceSpec`` is a ``ContentIdentity`` class whose arrays are read-only copies, so it owns one roster ``Entry`` and runs the legs of
``tests/gates/_content_identity_helpers.py``: equal content is one value, a moved part moves the digest, the pickle round trip.
``tests/gates/test_content_identity_census.py`` imports ``ROSTER`` from here for its population gate.
"""

from __future__ import annotations

import numpy as np
import pytest

from orpheus.numerics.trace import FaceSpec
from tests.gates._content_identity_helpers import (
    Entry,
    check_equal_pair,
    check_perturbation,
    check_pickle,
    check_population,
    leg,
    pair_ids,
    param_id,
    perturbation_ids,
)

pytestmark = pytest.mark.foundation


def _face(key="xmin", axis_index=0, sign=-1, cell_shape=(2,), measure=(0.5, 1.0), positions=((0.0, 0.25), (0.0, 0.75))) -> FaceSpec:
    return FaceSpec(key=key, axis_index=axis_index, sign=sign, cell_shape=cell_shape, measure=np.asarray(measure), positions=np.asarray(positions))


_FACE = Entry(
    cls=FaceSpec, base=lambda: _face(), parts=("key", "axis_index", "sign", "cell_shape", "measure", "positions"),
    perturb={
        "key": (leg("another key", lambda: _face(key="ymin")),),
        "axis_index": (leg("another axis", lambda: _face(axis_index=1)),),
        "sign": (leg("the other sign", lambda: _face(sign=1)),),
        "cell_shape": (leg("another cell shape", lambda: _face(cell_shape=(1, 2), measure=((0.5, 1.0),)), "measure"),),
        "measure": (leg("another measure", lambda: _face(measure=(0.5, 2.0))),),
        "positions": (leg("another position", lambda: _face(positions=((0.0, 0.25), (0.0, 0.5)))),),
    },
    pairs=(("two builds", lambda: _face(), lambda: _face()),),
)

ROSTER: tuple[Entry, ...] = (_FACE,)


@pytest.mark.parametrize("entry", ROSTER, ids=lambda e: e.id)
def test_population(entry: Entry) -> None:
    check_population(entry)


@pytest.mark.parametrize(
    "entry,part,the_leg",
    [pytest.param(e, p, l, id=param_id(e.id, p, l[0])) for e, p, l in perturbation_ids(ROSTER)],
)
def test_a_moved_part_moves_the_digest(entry: Entry, part: str, the_leg) -> None:
    check_perturbation(entry, part, the_leg)


@pytest.mark.parametrize("entry,pair", [pytest.param(e, p, id=param_id(e.id, p[0])) for e, p in pair_ids(ROSTER)])
def test_equal_content_is_one_value(entry: Entry, pair) -> None:
    check_equal_pair(entry, pair)


@pytest.mark.parametrize("entry", ROSTER, ids=lambda e: e.id)
def test_pickle_round_trip(entry: Entry) -> None:
    check_pickle(entry)


def test_the_census_imports_this_roster() -> None:
    """The entry is in the census' ROSTER (the population gate ranges over it); dropping the import reds here."""
    from tests.gates import test_content_identity_census as census

    if FaceSpec not in {e.cls for e in census.ROSTER}:
        pytest.fail("tests/gates/test_content_identity_census.py ROSTER has no entry for FaceSpec: import ROSTER from this file")
