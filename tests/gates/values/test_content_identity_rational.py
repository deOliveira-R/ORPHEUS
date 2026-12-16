r"""A rational is a value with a key: the ``Fraction`` leaf of the content encoder.

A ``fractions.Fraction`` was a value the encoder refused (``ContentlessError``: no leaf for it), so a group whose
parts include an exact pitch or an exact shift could not be keyed. The leaf has two spellings, one per encoder.

* BY EQUALITY (``encode``, the key of ``content_digest``). Two values that are equal encode alike, across types,
  as they do for ``1``, ``1.0`` and ``True``: a ``Fraction`` equal to a double encodes as that double
  (``Fraction(1, 2)`` as ``0.5``, ``Fraction(3)`` as ``3``) and any other ``Fraction`` as its numerator and
  denominator. ``Fraction(1, 3)`` is not equal to the double nearest it, so it keys apart from ``1/3``, and from
  the double nearest it held as a ``Fraction`` (``Fraction(6004799503160661, 18014398509481984)``), which IS that
  double.
* EXACTLY (``encode_exact``, the key of the traced memo). Every ``Fraction`` encodes as its own type with its
  numerator and denominator, so ``Fraction(1, 2)`` is not ``0.5``, and the two rationals that share one nearest
  double are two keys.

Nine checks (and one control on the written-out constant), each its own test, so a leaf that is wrong in one way reddens one row. Interpreter class U (every
check is an ``assert`` of a test body, which pytest keeps under ``python -O``).

Each test names the input that reddens it. At the base tree every row raises ``ContentlessError`` at its first
``encode``. After the leaf, the mutation that encodes a ``Fraction`` by equality as its nearest double reddens
the two checks that compare ``Fraction(1, 3)`` to a double, and the exact leaf that drops the denominator reddens
the check that compares ``Fraction(1, 3)`` to ``Fraction(1, 2)``.
"""
from __future__ import annotations

from fractions import Fraction

import pytest

from orpheus.values.content import encode, encode_exact

pytestmark = pytest.mark.foundation

THIRD = Fraction(1, 3)
# The double nearest 1/3 written out as an exact rational, so the gate does not use the conversion it checks.
NEAREST_TO_THIRD = Fraction(6004799503160661, 18014398509481984)


def test_the_written_out_nearest_double_is_the_double_nearest_a_third():
    assert float(NEAREST_TO_THIRD) == 1 / 3
    assert NEAREST_TO_THIRD == Fraction(1 / 3)
    assert NEAREST_TO_THIRD != THIRD


def test_by_equality_a_half_encodes_as_the_double_half():
    assert encode(Fraction(1, 2)) == encode(0.5)


def test_by_equality_an_integral_fraction_encodes_as_the_integer():
    assert encode(Fraction(3)) == encode(3)


def test_by_equality_a_third_is_not_the_double_nearest_it():
    assert encode(THIRD) != encode(1 / 3)


def test_by_equality_a_third_is_not_its_nearest_double_held_as_a_fraction():
    assert encode(THIRD) != encode(NEAREST_TO_THIRD)


def test_exactly_a_half_is_not_the_double_half():
    assert encode_exact(Fraction(1, 2)) != encode_exact(0.5)


def test_exactly_a_third_is_not_its_nearest_double_held_as_a_fraction():
    assert encode_exact(THIRD) != encode_exact(NEAREST_TO_THIRD)


def test_exactly_two_thirds_is_not_a_third():
    assert encode_exact(Fraction(2, 3)) != encode_exact(THIRD)


def test_exactly_a_third_is_not_a_half():
    assert encode_exact(THIRD) != encode_exact(Fraction(1, 2))


def test_exactly_a_third_is_not_the_string_of_its_spelling():
    assert encode_exact(THIRD) != encode_exact("1/3")


def test_by_equality_a_whole_fraction_beyond_the_double_range_meets_the_integer_law():
    """``Fraction(n)`` equals ``n``, and an integer beyond 2**53 is refused with the leaf's own error, not an OverflowError."""
    for n in (2**60 + 1, 10**400):
        with pytest.raises(ValueError):
            encode(n)
        with pytest.raises(ValueError):
            encode(Fraction(n))


def test_by_equality_a_fraction_too_large_for_a_double_is_its_numerator_and_denominator():
    huge = Fraction(10**400, 3)
    assert encode(huge) != encode(Fraction(10**400 + 1, 3))
