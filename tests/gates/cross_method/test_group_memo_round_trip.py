r"""A group crosses the traced memo's constructor pickle and keeps its value and its exact key.

The traced memo hands a value to a generating process through ``orpheus.memo.traced_memo._constructor_pickle``, which
rebuilds a dataclass from its constructor arguments. A group is built from its canonical data, so the arguments the
pickle reads are the data and the rebuilt group is equal to the original with the same exact key. At the tree before
the group is a value, ``_constructor_pickle`` raises ``ContentlessError`` on ``o2("x")``, ``trivial()`` and ``cn(3)``
("takes the init-only argument(s) ['twists']"), and the screw component has no ``spanned_by`` to be built by.

This leg lives beside the cross-method gates and not with ``test_group_encoding.py`` because the geometry layer may not
import the memo (``FORBIDDEN_EDGES["geometry"]``) and the gate of that layer refuses such a test.

Mutation (reviewers, on a temporary copy): the pitch of the screw component stored as a float reddens the rows that
build a screw, before the pickle is read; a constructor argument of ``IdentityComponent`` left out of the dataclass
fields reddens every row.

Interpreter class U.
"""
from __future__ import annotations

import pickle

import pytest

from orpheus.memo.traced_memo import _constructor_pickle
from orpheus.values.content import encode_exact
from tests.gates.geometry._group_population import encoded_population

_POPULATION = dict(encoded_population())


@pytest.mark.rests_on("tests/gates/geometry/test_group_encoding.py::test_every_member_of_the_population_has_an_exact_key")
@pytest.mark.parametrize("label", list(_POPULATION))
def test_a_group_survives_the_constructor_pickle_with_its_value_and_its_exact_key(label):
    group = _POPULATION[label]()
    back = pickle.loads(_constructor_pickle(group))
    assert back == group
    assert encode_exact(back) == encode_exact(group)
