r"""G7z: the laws of ``Realization.about``, the group moved to a point, and the exact lattice length it needs.

:math:`G` moved to :math:`c` is :math:`T_c\,G\,T_c^{-1}`: a coset representative :math:`x \mapsto Qx + s` becomes
:math:`x \mapsto Qx + s + (I - Q)c`, computed in rationals; the lattice and the continuous translations do not move. Its
four laws, each a gate here:

1. ``about(0)`` is the group (value and digest);
2. ``about(a).about(b) == about(a + b)``, exactly;
3. :math:`g \in G` iff :math:`T_c g T_c^{-1} \in` ``G.about(c)``;
4. ``about(t) == G`` iff the translation by :math:`t` normalises :math:`G` (``Realization.is_normalised_by``, a body that
   does not call ``about``);

and its refusal: a continuous rotation, or a named point group, moved off what it fixes modulo the translations raises the
tagged scope boundary ``off-axis-rotation``, never an approximation.

The population (51 groups): the 37 groups of the spatial law (``_spatial_population.tabled_groups``), the 12 named
constructors ``cn(4)``, ``cn(6)``, ``dnh(6)``, ``oh``, ``ih``, ``trivial``, ``mirror("z")``, ``so2("z")``, ``o2("z")``,
``dinfh``, ``so3``, ``o3``, and two groups with a rational lattice (a mirror with the lattice length 3/10 on x; C2z with the
swap of x and y on the lattice 1/3 by 1/3), whose lengths the test holds beside them. A point is drawn exact (an integer
over 1 to 8 plus a double, so a rational no double holds), zero on a rotation plane that is not translations and off the
translations for a named group, so every group admits it.

The lattice length (the first test): a :class:`~fractions.Fraction` is admitted, stored as the double where the rational is
one, so one length has one spelling and one digest; the rational :math:`2(0.4 - 0.1)` is held exactly.

First red, on the tree before ``about``: every law test raises ``AttributeError`` (``Realization`` has no ``about``); the
lattice test raises ``TypeError`` (a lattice length must be a real number, a ``Fraction`` is refused). Interpreter class U.
"""
from __future__ import annotations

from fractions import Fraction

import numpy as np
import pytest

from orpheus.geometry.symmetry import CoordinateSubspace, Lattice, Realization
from orpheus.geometry.transformation import RigidMotion


def _population() -> "list[tuple[Realization, dict[int, Fraction]]]":
    """Each group with its lattice lengths by axis (empty but for the two lattice groups)."""
    from tests.gates.geometry._spatial_population import tabled_groups

    named = [Realization.cn(4), Realization.cn(6), Realization.dnh(6), Realization.oh(), Realization.ih(), Realization.trivial(),
             Realization.mirror("z"), Realization.so2("z"), Realization.o2("z"), Realization.dinfh(), Realization.so3(),
             Realization.o3()]
    mirror = Realization.generated_by(
        (RigidMotion(np.diag([-1.0, 1.0, 1.0])),), (), Lattice(CoordinateSubspace(3, (0,)), (Fraction(3, 10),))
    )
    swap = Realization.generated_by(
        (RigidMotion(np.diag([-1.0, -1.0, 1.0])), RigidMotion(np.array([[0.0, 1, 0], [1, 0, 0], [0, 0, 1]]))),
        (), Lattice(CoordinateSubspace(3, (0, 1)), (Fraction(1, 3), Fraction(1, 3))),
    )
    return [(g, {}) for g in list(tabled_groups()) + named] + [
        (mirror, {0: Fraction(3, 10)}), (swap, {0: Fraction(1, 3), 1: Fraction(1, 3)})
    ]


def _fixed_off_translations(g: Realization) -> "list[int]":
    """The coordinates off the translations on which a point must vanish for ``about`` to answer: every one for the full
    rotation group or a named group, the rotation plane for a rotation about one axis."""
    from orpheus.geometry.symmetry import AxisRotation, FullRotation

    U, rot = set(g.translation_axes), g.rotation_subgroup
    named = not g.is_signed_permutation_group
    if isinstance(rot, AxisRotation) and not named:
        return [j for j in range(g.dimension) if j not in U and j != rot.axis]
    if isinstance(rot, FullRotation) or named:
        return [j for j in range(g.dimension) if j not in U]
    return []


def _admitted_point(g: Realization, rng: np.random.Generator) -> "tuple[Fraction, ...]":
    c = [Fraction(int(rng.integers(-50, 50)), int(rng.integers(1, 9))) + Fraction(float(rng.normal())) for _ in range(g.dimension)]
    for j in _fixed_off_translations(g):
        c[j] = Fraction(0)
    return tuple(c)


def _conjugate(m: RigidMotion, c: "tuple") -> RigidMotion:
    cf = np.array([float(x) for x in c])
    return RigidMotion(m.linear, m.translation + cf - m.linear @ cf)


def _sample(g: Realization, rng: np.random.Generator) -> "list[RigidMotion]":
    from tests.gates.geometry.test_spatial_quotient_law import _sampled_elements

    if g.is_finite:
        return list(g.elements[:24])
    return [RigidMotion(Q, t) for Q, t in _sampled_elements(g, rng, 2)][:24]


@pytest.mark.foundation
def test_a_lattice_length_is_exact_with_one_spelling() -> None:
    """A Fraction that is a double is stored as the double (one spelling, one digest); a rational no double holds is
    stored as itself; a non-positive length is refused."""
    width = Fraction(0.4) - Fraction(0.1)
    assert float(2 * width) != 2 * width
    exact = Lattice(CoordinateSubspace(1, (0,)), (2 * width,))
    assert exact.lengths == (2 * width,)
    two = Lattice(CoordinateSubspace(1, (0,)), (Fraction(2),))
    assert two.lengths == (2.0,) and type(two.lengths[0]) is float
    assert two.content_digest == Lattice(CoordinateSubspace(1, (0,)), (2.0,)).content_digest
    assert exact.content_digest != Lattice(CoordinateSubspace(1, (0,)), (float(2 * width),)).content_digest
    with pytest.raises(ValueError, match="positive"):
        Lattice(CoordinateSubspace(1, (0,)), (Fraction(-1, 3),))


@pytest.mark.foundation
def test_about_the_origin_is_the_group() -> None:
    """Law 1: ``about(0)`` is the group, as a value and as a digest, on every group of the population.
    Reddened by: the point read with the shift sign flipped (law 3 is the gate of that one; this law is the identity)."""
    population = _population()
    assert len(population) == 51
    for g, _ in population:
        moved = g.about(tuple(Fraction(0) for _ in range(g.dimension)))
        assert moved == g and moved.content_digest == g.content_digest, g.name


@pytest.mark.foundation
def test_about_composes_exactly() -> None:
    """Law 2: ``about(a).about(b) == about(a + b)``, exactly, on points no double holds; and the centre of [3.3, 3.6], the
    rational (3.3 + 3.5999999999999996)/2, moves the square's group to one value whichever way it is reached.
    Reddened by: the point rounded to doubles."""
    rng = np.random.default_rng(20261216)
    for g, _ in _population():
        for _ in range(4):
            a, b = _admitted_point(g, rng), _admitted_point(g, rng)
            assert g.about(a).about(b) == g.about(tuple(x + y for x, y in zip(a, b))), g.name
    square = Realization.generated_by(
        (RigidMotion(np.diag([-1.0, 1.0])), RigidMotion(np.array([[0.0, 1.0], [1.0, 0.0]]))), (), Lattice(CoordinateSubspace(2, ()), ())
    )
    centre = ((Fraction(3.3) + Fraction(3.3 + 0.3)) / 2, Fraction(0.15))
    assert len(square.about(centre).elements) == 8
    half = tuple(x / 2 for x in centre)
    assert square.about(half).about(half) == square.about(centre)


@pytest.mark.foundation
def test_about_conjugates_membership() -> None:
    r"""Law 3: :math:`g \in G` iff :math:`T_c g T_c^{-1} \in` ``G.about(c)``: every sampled element moves in, and a motion
    displaced off the group by 0.37 on every coordinate answers the same before and after the move. The four displaced
    motions that stay inside are the whole Euclidean group's (it holds every translation); the 352 others leave the group.
    Reddened by: the shift (Q - I)c in place of (I - Q)c."""
    rng = np.random.default_rng(3)
    members = outsiders = 0
    for g, _ in _population():
        c = _admitted_point(g, rng)
        moved = g.about(c)
        for m in _sample(g, rng):
            assert moved.contains_element(_conjugate(m, c)), g.name
            members += 1
            off = RigidMotion(m.linear, m.translation + 0.37)
            inside = g.contains_element(off)
            assert moved.contains_element(_conjugate(off, c)) == inside, g.name
            outsiders += not inside
    assert (members, outsiders) == (356, 352), (members, outsiders)


@pytest.mark.foundation
def test_about_a_translation_of_the_group_is_the_identity() -> None:
    r"""Law 4: ``about(t) == G`` iff the translation by :math:`t` normalises the group, on each axis at 1/3 and 5/7, at a half,
    one and -3 lattice lengths on a lattice axis, and at two random exact points: so a point of the continuous translations,
    a lattice translation and a direction every linear part fixes move the group to itself, and a half lattice length on a
    mirrored axis or a point off a fixed direction does not (a refused point counts as moved). The counts are read from
    the normaliser, the side of the law that does not call ``about``: 199 fixed (8 of them the whole Euclidean group's,
    which every translation normalises) and 218 moved.
    Reddened by: the point rounded to doubles; no refusal off the axis."""
    rng = np.random.default_rng(4)
    fixed = moved = 0
    for g, lengths in _population():
        d = g.dimension
        points = []
        for j in range(d):
            steps = (Fraction(1, 3), Fraction(5, 7))
            if j in lengths:
                steps += (lengths[j] / 2, lengths[j], -3 * lengths[j])
            points += [tuple(x if i == j else Fraction(0) for i in range(d)) for x in steps]
        points += [_admitted_point(g, rng) for _ in range(2)]
        for t in points:
            normalises = g.is_normalised_by(RigidMotion(np.eye(d), np.array([float(x) for x in t])))
            try:
                same = g.about(t) == g
            except ValueError:
                same = False
            assert same == normalises, (g.name, tuple(map(str, t)))
            fixed += same
            moved += not same
    assert (fixed, moved) == (199, 218), (fixed, moved)


@pytest.mark.foundation
def test_about_refuses_a_point_off_a_rotation_axis() -> None:
    """A continuous rotation, or a named group, moved by 1/3 on a coordinate off what it fixes and off the translations
    raises the tagged scope boundary, never an approximation; on its axis it answers (the named C_6 is itself); a point
    with too few coordinates is refused.
    Reddened by: no refusal off the axis."""
    refused = 0
    for g, _ in _population():
        off = _fixed_off_translations(g)
        if not off:
            continue
        point = tuple(Fraction(1, 3) if j == off[0] else Fraction(0) for j in range(g.dimension))
        with pytest.raises(ValueError, match=r"SCOPE-BOUNDARY\[off-axis-rotation\]"):
            g.about(point)
        refused += 1
    assert refused == 18, refused
    assert Realization.cn(6).about((0, 0, Fraction(1, 3))) == Realization.cn(6)
    with pytest.raises(ValueError, match="has 3 coordinates"):
        Realization.cn(6).about((0, 0))
