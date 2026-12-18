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
from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.domain import orbit_space_of
from orpheus.geometry.face import Face
from tests.gates.cross_method.w1._trace_gate_fixtures import hand_orbit_space

pytestmark = pytest.mark.foundation


#: The (r, z) section of the cylindrical group: the same positions on another orbit space are another face. The base face
#: sits at x = 1/2, off the wall r = 0 of that section, so the leg moves the orbit space alone (a face on the wall is refused).
_RZ = orbit_space_of(CoordSystem.CYLINDRICAL, 2)


def _face(key=Face(0, -1), cell_shape=(2,), measure=(0.5, 1.0), positions=((0.5, 0.25), (0.5, 0.75)), space=None) -> FaceSpec:
    return FaceSpec(key=key, cell_shape=cell_shape, measure=np.asarray(measure), positions=np.asarray(positions),
                    space=hand_orbit_space(np.asarray(positions).shape[1]) if space is None else space)


_FACE = Entry(
    cls=FaceSpec, base=lambda: _face(), parts=("key", "cell_shape", "measure", "positions", "space"),
    perturb={
        "key": (
            leg("another axis", lambda: _face(key=Face(1, -1))),
            leg("the other sign", lambda: _face(key=Face(0, +1))),
        ),
        "cell_shape": (leg("another cell shape", lambda: _face(cell_shape=(1, 2), measure=((0.5, 1.0),)), "measure"),),
        "measure": (leg("another measure", lambda: _face(measure=(0.5, 2.0))),),
        "positions": (leg("another position", lambda: _face(positions=((0.5, 0.25), (0.5, 0.5)))),),
        "space": (leg("another orbit space (the (r, z) section)", lambda: _face(space=_RZ)),),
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
