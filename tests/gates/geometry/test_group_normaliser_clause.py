r"""O(3) is normalised by every rotation about the origin and by no motion that moves it, whichever way the question is put.

The verbs of the group head are read by the table of the named groups (``test_spatial_group.py``, the three G2e
bodies on the 27 named groups); this file holds the one clause of that parity the table cannot carry, because it needs a
motion with a translation. For ``m`` the rotation by 0.7 rad about z followed by the translation (1, 0, 0):

* ``Realization.o3().is_normalised_by(m)`` is ``False``: conjugating O(3) by a motion that moves the origin leaves O(3);
* ``Realization.o3().linear_part().is_normalised_by(m.linear_part)`` is ``True``: the linear part of ``m`` is a
  rotation about the origin, which O(3) contains and so normalises.

The two clauses read the same at the tree before the group head moves and after it: this is a regression row by
design and has no first red. Its mutation (reviewers, on a temporary copy): ``is_normalised_by`` answering through the
linear part alone makes the first clause ``True``; ``linear_part`` returning the group itself with its translations
changes nothing here, as O(3) carries none.

Interpreter class U.
"""
from __future__ import annotations

from orpheus.geometry.symmetry import Realization
from orpheus.geometry.transformation import RigidMotion


def _motion() -> RigidMotion:
    return RigidMotion(RigidMotion.rotation_about_axis(axis=(0, 0, 1), angle=0.7).linear, (1, 0, 0))


def test_o3_is_not_normalised_by_a_motion_that_moves_the_origin():
    assert Realization.o3().is_normalised_by(_motion()) is False


def test_the_linear_part_of_o3_is_normalised_by_the_linear_part_of_that_motion():
    m = _motion()
    assert Realization.o3().linear_part().is_normalised_by(m.linear_part) is True
