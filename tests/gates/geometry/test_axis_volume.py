"""``FlatQuotient.axis_volume(a)``: which axis of a box carries the orbit volume, and with what constant.

On a flat orbit space the cell measure of an axis is the shell of the orbit volume on the one axis whose ambient column is the radius, and the width on every other.
``axis_volume(a)`` is the quotient's answer to "what measures an interval along axis ``a``": an :class:`~orpheus.geometry.orbit_volume.OrbitVolume` for every axis,
the orbit volume of the quotient on the radial axis and the unit one (exponent 1, order 1, constant 1) on the others. Every value below is a hand table (the exponent
:math:`p`, the order :math:`|W|` and the constant :math:`c = V_p |W| / 2` with :math:`V_1 = 2, V_2 = \\pi, V_3 = 4\\pi/3` written out), never read off the quotient.
Each name is imported inside its test body, so the file collects where the verb does not exist yet; the red reading is ``AttributeError``.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from tests.gates.geometry._folded_planes import folded_plane

pytestmark = pytest.mark.foundation

V = {1: 2.0, 2: math.pi, 3: 4.0 * math.pi / 3.0}


def _hand(p: int, weyl: int) -> tuple[int, int, float]:
    return (p, weyl, V[p] * weyl / 2.0)


#: ``quotient -> one (exponent, Weyl order, constant) per axis of the section``, written by hand. The slab and the plane and the 3-D box have trivial Weyl groups and
#: a unit constant on every axis; the cylinder and sphere fold their one axis (order 2); the (r, z) section carries the cylinder's radius on axis 0 and a width on
#: axis 1; a plane folded by one mirror puts its order on axis 0 (2 * dx), folded by two its order 4.
HAND = {
    ("CARTESIAN", 1): [_hand(1, 1)],
    ("CARTESIAN", 2): [_hand(1, 1), _hand(1, 1)],
    ("CARTESIAN", 3): [_hand(1, 1), _hand(1, 1), _hand(1, 1)],
    ("CYLINDRICAL", 1): [_hand(2, 2)],
    ("CYLINDRICAL", 2): [_hand(2, 2), _hand(1, 1)],
    ("SPHERICAL", 1): [_hand(3, 2)],
    ("fold-x", 2): [_hand(1, 2), _hand(1, 1)],
    ("fold-xy", 2): [_hand(1, 4), _hand(1, 1)],
}


def _quotient(key):
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.domain import orbit_space_of

    name, d = key
    return folded_plane(name) if name.startswith("fold") else orbit_space_of(CoordSystem[name], d)


@pytest.mark.parametrize("key", list(HAND), ids=lambda k: f"{k[0].lower()}-{k[1]}d")
def test_axis_volume_is_the_hand_table_on_every_quotient_the_tree_builds(key) -> None:
    """The six quotients of ``orbit_space_of`` (slab, plane, 3-D box, cylinder, (r, z), sphere) and the two mirror-folded planes: each axis reads the hand
    exponent, order and constant. The constant is :math:`V_p |W| / 2` (1, 1, 1; :math:`\\pi`, 1; :math:`4\\pi/3`; 2, 1; 4, 1) to the last bit of the closed form."""
    quotient = _quotient(key)
    for a, (p, weyl, c) in enumerate(HAND[key]):
        volume = quotient.axis_volume(a)
        assert (volume.exponent, volume.weyl_order) == (p, weyl)
        assert volume.constant == pytest.approx(c, rel=4e-16, abs=0.0)


@pytest.mark.parametrize("key", list(HAND), ids=lambda k: f"{k[0].lower()}-{k[1]}d")
def test_the_measure_of_a_cell_is_the_hand_closed_form_on_every_axis(key) -> None:
    """``axis_volume(a).cell_measures(edges)`` is :math:`c\\,(r_{j+1}^p - r_j^p)` written by hand (a slab or a flat axis: :math:`|W|/1` times the width), on the
    edges (0, 0.5, 2, 3.5). On every axis that is not radial the measure is bitwise ``np.diff`` of the edges (the order of the Weyl group sits on the radial axis alone)."""
    quotient = _quotient(key)
    edges = np.array([0.0, 0.5, 2.0, 3.5])
    for a, (p, weyl, c) in enumerate(HAND[key]):
        measures = quotient.axis_volume(a).cell_measures(edges)
        np.testing.assert_allclose(measures, c * (edges[1:] ** p - edges[:-1] ** p), rtol=4e-16, atol=0.0)
        if (p, weyl) == (1, 1):
            assert measures.tobytes() == np.diff(edges).tobytes()


@pytest.mark.parametrize("key", [k for k in HAND if k[0] not in ("CARTESIAN",)], ids=lambda k: f"{k[0].lower()}-{k[1]}d")
def test_the_radial_axis_carries_the_orbit_volume_of_the_quotient(key) -> None:
    """On the axis whose ambient column is the radius, ``axis_volume`` is the quotient's own orbit volume (the object, not a copy of its numbers)."""
    quotient = _quotient(key)
    radial = [a for a in range(len(HAND[key])) if quotient.section.direction(a) == quotient.radial_column]
    assert radial == [0]
    assert quotient.axis_volume(0) == quotient.orbit_volume


@pytest.mark.parametrize("bad", [-1, 1, 5, True, 1.0, "0", None])
def test_axis_volume_parses_its_axis(bad) -> None:
    """The axis is an integer of ``0 .. d - 1`` of the section, a negative index does not read from the end, and a bool or a string is refused by name: the slab has
    one axis, so 1 and 5 and -1 are refused with ``ValueError``, and ``True``, ``1.0``, ``"0"`` and ``None`` with ``TypeError``."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.domain import orbit_space_of

    quotient = orbit_space_of(CoordSystem.CARTESIAN, 1)
    with pytest.raises(ValueError if isinstance(bad, int) and not isinstance(bad, bool) else TypeError, match="axis"):
        quotient.axis_volume(bad)
