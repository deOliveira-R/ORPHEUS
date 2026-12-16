r"""A group is one value with one exact key, and a group with translations has a name that tells it from its linear part.

Two claims, both about the group as a ``Realization`` built from its canonical data.

G3o, THE EXACT KEY. ``encode_exact`` encodes every member of the population (``_group_population.encoded_population``:
the 30 groups of the named constructors, the six rows of ``group_of``, a lattice of length 0.1, a half-shift glide
and two screw components whose pitches are two rationals with one nearest double). Three pairs of generating sets of
one value give one key (D_2h from two mirrors and from three generators, SO(2)_z from a doubled twist, the screw from
a doubled twist and a half); the keys of the population are distinct except three equalities that are equalities of
VALUE (``o2("z")`` is the row (cylindrical, 2), ``o3()`` the row (spherical, 1), ``trivial()`` the row (Cartesian, 3)),
and the population of components compares by exact key where it holds no group. The constructors that take a
number refuse a float or a bool in a place that holds an int (``cn(3.0)`` after ``cn(3)``): the named constructors are
memoised, and an untyped cache would key ``3``, ``3.0`` and ``True`` alike. Planted controls, each refused: a rotation
about z with a translation along x does not close under the bracket; a pitch along a translation axis is not reduced
modulo the translations; a float pitch is not an exact rational. The round trip through the traced memo's constructor
pickle is gated beside this file's layer, in ``tests/gates/cross_method/test_group_memo_round_trip.py``, because the
geometry layer may not import the memo.

G3q, THE NAME. The 30 named groups keep the name they have always had; a group with translations U, no lattice and no
shift is named ``T_<letters of U>:<name of its linear part>`` (the six rows read ``T_yz:O2_x``, ``T_z:sigma_z``,
``Trivial``, ``T_z:Dinfh``, ``O2_z`` and ``O3``); over the population of ``generated_groups`` (278 groups, counted) the
names are 278 distinct.

First reds, at the tree before the group is built from its canonical data (each test reddens for the reason it names):
``encode_exact`` of ``o2("x")``, ``trivial()`` and ``cn(3)`` raises ``ContentlessError`` (a group compared by
identity); ``IdentityComponent.spanned_by`` does not exist, so the two screw rows and the two-generating-set rows
raise ``AttributeError``; ``AxisRotation(2, 0.5)`` is admitted; the rows ``T_yz:O2_x``, ``T_z:sigma_z`` and
``T_z:Dinfh`` read as a canonical-form rendering. The 30 names, the distinctness of the 278 names and the two
constructor-type rows are green at that tree by design (regression rows).

Mutations (reviewers apply them to a temporary copy, never in place; a mutation of what a named constructor
computes must first call ``cache_clear()`` on the eleven constructors, whose cache holds the group built before the
patch): the pitch of a component rounded to its nearest double and held as a ``Fraction`` reddens only the row
"screw with a pitch of the same nearest double" through "distinct groups share an exact key" under ``python -O``
(without the second screw it is green under ``-O``; under plain Python the ``__debug__`` cross-check in
``spanned_by`` reddens first); the pitch stored as a float reddens every row that builds a screw; the ``T_<U>:``
prefix dropped from the name gives 88 names for 278 groups and reads the slab row as ``O2_x``; the constructor cache
untyped reddens the two constructor-type rows.

Interpreter class U: every check is an ``assert`` of a test body or a ``pytest.raises``, both kept under ``python -O``.
"""
from __future__ import annotations

from fractions import Fraction

import pytest

from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.spatial_group import group_of
from orpheus.geometry.symmetry import (
    AxisRotation,
    CoordinateSubspace,
    CosetMotions,
    FullRotation,
    IdentityComponent,
    Realization,
)
from orpheus.geometry.transformation import RigidMotion
from orpheus.values.content import encode_exact
from tests.gates.geometry._group_population import (
    NAMED_GROUP_NAMES,
    no_lattice,
    translations,
    encoded_population,
    generated_groups,
    named_thunks,
    second_generating_sets,
)

_RATIONAL = "tests/gates/values/test_content_identity_rational.py::test_exactly_two_thirds_is_not_a_third"
_ME = "tests/gates/geometry/test_group_encoding.py::"

_POPULATION = dict(encoded_population())
_EXPECTED_VALUE_EQUALITIES = {
    frozenset({"O2_z", "row cylindrical 2"}),
    frozenset({"O3", "row spherical 1"}),
    frozenset({"Trivial", "row cartesian 3"}),
}


@pytest.mark.rests_on(_RATIONAL)
@pytest.mark.parametrize("label", list(_POPULATION))
def test_every_member_of_the_population_has_an_exact_key(label):
    key = encode_exact(_POPULATION[label]())
    assert isinstance(key, bytes) and key


@pytest.mark.rests_on(_ME + "test_every_member_of_the_population_has_an_exact_key")
@pytest.mark.parametrize("case", [c[0] for c in second_generating_sets()])
def test_two_generating_sets_of_one_value_give_one_key(case):
    _, one, other = next(c for c in second_generating_sets() if c[0] == case)
    assert encode_exact(one()) == encode_exact(other())


@pytest.mark.rests_on(_ME + "test_every_member_of_the_population_has_an_exact_key")
def test_the_exact_keys_are_distinct_except_the_three_equalities_of_value():
    by_key: dict[bytes, set[str]] = {}
    for label, make in _POPULATION.items():
        by_key.setdefault(encode_exact(make()), set()).add(label)
    shared = {frozenset(labels) for labels in by_key.values() if len(labels) > 1}
    assert shared == _EXPECTED_VALUE_EQUALITIES, (
        f"distinct groups share an exact key, or an expected equality is missing: {sorted(map(sorted, shared))}"
    )


def test_a_rotation_about_z_with_a_translation_along_x_does_not_close_under_the_bracket():
    with pytest.raises(ValueError, match="do not close under the bracket"):
        IdentityComponent(CoordinateSubspace(3, (0,)), AxisRotation(2, 0))


def test_a_pitch_along_a_translation_axis_is_reduced_modulo_the_translations():
    with pytest.raises(ValueError, match="reduced modulo the translations"):
        IdentityComponent(CoordinateSubspace(3, (2,)), AxisRotation(2, Fraction(1, 3)))


def test_a_float_pitch_is_not_an_exact_rational():
    with pytest.raises(TypeError, match="exact rational"):
        AxisRotation(2, 0.5)


def test_an_integer_pitch_and_the_same_rational_are_one_pitch():
    assert AxisRotation(2, 1) == AxisRotation(2, Fraction(1))
    assert encode_exact(AxisRotation(2, 1)) == encode_exact(AxisRotation(2, Fraction(1)))


def test_a_constructor_refuses_a_float_after_the_same_integer_was_built():
    Realization.cn(3)
    with pytest.raises(TypeError):
        Realization.cn(3.0)


def test_a_constructor_refuses_a_bool_after_the_same_integer_was_built():
    Realization.cn(1)
    with pytest.raises(TypeError):
        Realization.cn(True)


@pytest.mark.parametrize("label", list(NAMED_GROUP_NAMES))
def test_a_named_group_keeps_its_name(label):
    made = dict(named_thunks())[label]()
    assert made.name == label


@pytest.mark.parametrize(
    ("coord", "dimension", "name"),
    [
        (CoordSystem.CARTESIAN, 1, "T_yz:O2_x"),
        (CoordSystem.CARTESIAN, 2, "T_z:sigma_z"),
        (CoordSystem.CARTESIAN, 3, "Trivial"),
        (CoordSystem.CYLINDRICAL, 1, "T_z:Dinfh"),
        (CoordSystem.CYLINDRICAL, 2, "O2_z"),
        (CoordSystem.SPHERICAL, 1, "O3"),
    ],
)
def test_a_row_of_the_catalogue_is_named_by_its_translations_and_its_linear_part(coord, dimension, name):
    assert group_of(coord, dimension).name == name


def test_the_population_of_generated_groups_has_the_counted_size():
    assert len(generated_groups()) == 278


@pytest.mark.rests_on(_ME + "test_the_population_of_generated_groups_has_the_counted_size")
def test_the_names_of_the_generated_groups_are_all_distinct():
    names = [g.name for g in generated_groups().values()]
    assert len(set(names)) == len(names) == 278


def _c3_with_a_translation_along_its_axis() -> Realization:
    c3 = RigidMotion(RigidMotion.rotation_about_axis(axis=[0, 0, 1.0], angle=2 * 3.141592653589793 / 3).linear)
    return Realization.generated_by((c3,), translations(2), no_lattice())


@pytest.mark.catches("ERR-132")
def test_the_linear_part_of_a_cyclic_group_with_a_translation_drops_the_translation():
    """``linear_part`` of a named point group with translations is the point group alone: no translation, no lattice."""
    g = _c3_with_a_translation_along_its_axis()
    lp = g.linear_part()
    assert lp == Realization.cn(3)
    assert lp.component.translations.axes == ()


@pytest.mark.catches("ERR-132")
@pytest.mark.rests_on(_ME + "test_the_linear_part_of_a_cyclic_group_with_a_translation_drops_the_translation")
def test_a_cyclic_group_with_a_translation_is_named_by_its_translation_and_its_linear_part():
    """``T_z:C_3``: the name asks the linear part, which must not be the group itself (that recursed without end)."""
    assert _c3_with_a_translation_along_its_axis().name == "T_z:C_3"


def test_an_axis_of_rotation_is_one_whole_number():
    """One group has one exact key: a bool and a float are refused where an integer is held, a numpy integer is admitted."""
    import numpy as np

    with pytest.raises(TypeError):
        AxisRotation(True, 0)
    with pytest.raises(TypeError):
        AxisRotation(2.0, 0)
    assert AxisRotation(np.int64(2), 0) == AxisRotation(2, 0)
    assert type(AxisRotation(np.int64(2), 0).axis) is int


def test_the_ambient_dimension_of_a_full_rotation_is_one_whole_number():
    with pytest.raises(TypeError):
        FullRotation(2.0)
    with pytest.raises(TypeError):
        FullRotation(True)


def test_the_integer_entries_of_a_coset_linear_part_are_whole_numbers():
    """``int(1.9)`` is 1: a float entry would have been read as another group's entry, so it is refused."""
    entries = (1.9, 0, 0, 0, 1, 0, 0, 0, 1)
    with pytest.raises(TypeError):
        CosetMotions((entries,), ((0, 0, 0),))
    with pytest.raises(TypeError):
        CosetMotions(((True, 0, 0, 0, 1, 0, 0, 0, 1),), ((0, 0, 0),))


def test_a_named_constructor_returns_one_cached_value():
    """The named constructors are memoised: the second call is the first call's value, not an equal copy."""
    assert Realization.cn(3) is Realization.cn(3)
    assert Realization.mirror("z") is Realization.mirror("z")
