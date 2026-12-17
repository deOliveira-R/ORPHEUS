"""G7r: the faces, the deck admission and the face permutation of the domain over the admitted groups of the spatial law,
against oracles that read the group's elements only (its representatives, its rotation subgroup, its translation axes),
never the section's chamber nor the domain's code.

The population is the table of the spatial law (``_spatial_population.tabled_groups``, 37 groups) less the one group whose
section has no axis, ``T_xyz:O3`` (the whole Euclidean group, whose orbit space is a point): a box has at least one axis
(``Box`` refuses corners with no coordinates), so no domain is posed on that orbit space, and
``test_g7r_no_domain_is_posed_on_the_point_orbit_space`` holds that refusal. Per group two boxes of width 1, one with its
lower corner on every wall of the chamber and one off every wall (lower 0.5 on a walled column, -0.5 on the others).

The file takes about 65 s (the face permutation re-derives the symmetry on each call, by design: it is never stored), so
it is named and kept off the CI lists; ``test_domain.py`` holds the gates of the same objects on hand-built rows.

First red, on the tree before the domain: every test fails at its first import, ``orpheus.geometry.domain`` does not
exist. Interpreter class U.
"""
from __future__ import annotations

import numpy as np
import pytest

from tests.gates.geometry.test_domain import _parts

# -- G7r: the admitted groups of the spatial law -----------------------------------------------------------------------
#
# Per group two boxes of width 1, one with its lower corner on every wall of the chamber and one off every wall (lower 0.5
# on a walled column, -0.5 on the others). The oracles read the group's elements only (its representatives, its rotation
# subgroup, its translation axes), never the section's chamber nor the domain's code.

_E3 = np.eye(3)


def _law_groups():
    """The table of the spatial law less the groups whose section has no axis (a box has at least one)."""
    from orpheus.geometry.manifold import RealSpace
    from tests.gates.geometry._spatial_population import tabled_groups

    for g in tabled_groups():
        q = RealSpace(3).quotient(g)
        if q.section.dimension > 0:
            yield g, q


def _law_boxes():
    for g, q in _law_groups():
        section = q.section
        walled = {c for c, _ in section.chamber}
        for off in (0.0, 0.5):
            lower = tuple(off if section.direction(a) in walled else -0.5 for a in range(section.dimension))
            yield g, q, lower, tuple(x + 1.0 for x in lower)


def _rotations(g):
    """Rotations by multiples of a right angle in the group's rotation subgroup: about its axis, or about each coordinate
    axis for the full rotation group."""
    from orpheus.geometry.symmetry import AxisRotation, FullRotation
    from orpheus.geometry.transformation import RigidMotion

    r = g.rotation_subgroup
    turn = lambda a, k: RigidMotion.rotation_about_axis(axis=tuple(_E3[a]), angle=k * np.pi / 2).linear  # noqa: E731
    if isinstance(r, AxisRotation):
        return [turn(r.axis, k) for k in range(4)]
    if isinstance(r, FullRotation):
        return [np.eye(3)] + [turn(a, k) for a in range(3) for k in (1, 2, 3)]
    return [np.eye(3)]


def _is_wall(g, X0, n) -> bool:
    """Some element of the group fixes X0 (modulo its continuous translations) and reverses the normal n: the orbit space
    has no boundary there (a mirror, or the axis of a rotation), so the face carries no role."""
    U = list(g.translation_axes)
    for m in g.representatives:
        for R in _rotations(g):
            Y = R @ (m.linear @ X0 + m.translation) - X0
            Y[U] = 0.0
            if np.abs(Y).max() < 1e-12 and np.abs(R @ m.linear @ n + n).max() < 1e-12:
                return True
    return False


def _oracle_faces(section, lower, upper, g):
    from orpheus.geometry.face import Face
    from orpheus.geometry.region_partition import Box

    box, out = Box(lower, upper), []
    for a in range(len(lower)):
        for s in (-1, 1):
            f = Face(a, s)
            x0 = 0.5 * (np.array(lower) + np.array(upper))
            x0[a] = box.position(f)
            n = np.zeros(3)
            n[section.direction(a)] = s
            if not _is_wall(g, section.lift(x0), n):
                out.append(f)
    return out


def _lifted(section, motion):
    from orpheus.geometry.transformation import RigidMotion

    cols = list(section.subspace.axes)
    A, t = np.eye(3), np.zeros(3)
    A[np.ix_(cols, cols)] = motion.linear
    t[cols] = motion.translation
    return RigidMotion(A, t)


def _oracle_deck(face, deck, box):
    """The deck's motion on the section, written here and not read from the domain: the reflection in the face's plane, or
    the translation across the box to the face (the width, outward)."""
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.geometry.transformation import RigidMotion

    k, a = box.dimension, face.axis
    A, t = np.eye(k), np.zeros(k)
    if isinstance(deck, MirrorDeck):
        A[a, a] = -1.0
        t[a] = 2.0 * box.position(face)
    else:
        t[a] = face.sign * (box.upper[a] - box.lower[a])
    return RigidMotion(A, t)


def _normalises(g, D, rng) -> bool:
    """D h D^-1 and D^-1 h D lie in the group for each representative and one sampled element per coset."""
    from orpheus.geometry.transformation import RigidMotion
    from tests.gates.geometry.test_spatial_quotient_law import _sampled_elements

    Di = RigidMotion(D.linear.T, -D.linear.T @ D.translation)
    for Q, t in [(m.linear, m.translation) for m in g.representatives] + _sampled_elements(g, rng, 1):
        for a, b in ((D, Di), (Di, D)):
            c = RigidMotion(a.linear @ Q @ b.linear, a.linear @ (Q @ b.translation + t) + a.translation)
            if not g.contains_element(c):
                return False
    return True


def _unit_box(q, lower, upper, roles):
    from orpheus.geometry.domain import Domain
    from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition
    from orpheus.values.content import FrozenMapping

    factors = tuple(LevelCuts(Level.axis(a), (), Bounded(lower[a]), Bounded(upper[a])) for a in range(len(lower)))
    return Domain(q, RegionPartition(factors, Box(lower, upper)), (0,), FrozenMapping(roles))


@pytest.mark.foundation
def test_g7r_no_domain_is_posed_on_the_point_orbit_space() -> None:
    """The population's one group whose section has no axis is the whole Euclidean group, and a box with no axis is refused,
    so the orbit space that is a point has no domain: the 36 other groups are G7r's population."""
    from orpheus.geometry.region_partition import Box

    _parts()
    assert len(list(_law_groups())) == 36
    from orpheus.geometry.manifold import RealSpace
    from tests.gates.geometry._spatial_population import tabled_groups

    point = [g.name for g in tabled_groups() if RealSpace(3).quotient(g).section.dimension == 0]
    assert point == ["T_xyz:O3"]
    with pytest.raises(ValueError, match="one nonzero length"):
        Box((), ())


@pytest.mark.foundation
def test_g7r_the_faces_on_the_admitted_groups_are_the_faces_off_the_walls() -> None:
    """On 72 boxes (36 groups, two boxes each) ``Domain`` accepts exactly the faces the element oracle says carry a role;
    every wrong key set raises the domain's ``ValueError`` (never an error of its wording), and where it gives a reason the
    reason names a face that is given and is no face of the domain, or a face of the domain that is not given. The wording
    asks nothing of which group it is.
    Reddened by: listing the wall faces; a reason naming a face of the right key set."""
    import re

    from orpheus.geometry.face import Face

    boxes = refusals = reasons = walls = 0
    for g, q, lower, upper in _law_boxes():
        faces = _oracle_faces(q.section, lower, upper, g)
        every = [Face(a, s) for a in range(len(lower)) for s in (-1, 1)]
        assert _unit_box(q, lower, upper, {f: 0 for f in faces}).faces == tuple(faces), g.name
        boxes += 1
        walls += len(every) - len(faces)
        for wrong in (every, faces[1:]):
            if set(wrong) == set(faces):
                continue
            with pytest.raises(ValueError, match=r"are not the faces") as caught:
                _unit_box(q, lower, upper, {f: 0 for f in wrong})
            named = re.search(r"\(the face (\w+) lies", str(caught.value))
            if named is not None:
                assert Face.parse(named.group(1)) in set(wrong) ^ set(faces), (g.name, str(caught.value))
                reasons += 1
            refusals += 1
    # 50 reasons: a missing face is given a reason only where it would be a wall face (the inner surface of a hollow body);
    # the 21 refusals that miss the outer face opposite a wall carry none, where "as the inner surface does" misled.
    assert (boxes, walls, refusals, reasons) == (72, 40, 101, 50), (boxes, walls, refusals, reasons)


@pytest.mark.foundation
def test_g7r_deck_admission_on_the_admitted_groups_is_the_lifted_normaliser() -> None:
    """On the 72 boxes a mirror on each face, and a translation pair on each axis whose two faces carry roles, is admitted
    iff its motion, lifted to space (the section's columns moved, the others fixed), normalises the group.
    Reddened by: admitting through the motion's linear part alone (the translation dropped)."""
    from orpheus.geometry.deck import DeckError, MirrorDeck, TranslationDeck
    from orpheus.geometry.region_partition import Box

    _parts()
    rng = np.random.default_rng(9)
    tally = {True: 0, False: 0}
    for g, q, lower, upper in _law_boxes():
        box = Box(lower, upper)
        faces = _oracle_faces(q.section, lower, upper, g)
        for f in faces:
            for deck in (MirrorDeck(), TranslationDeck()):
                pair = (f,) if isinstance(deck, MirrorDeck) else (f, f.opposite)
                if isinstance(deck, TranslationDeck) and (f.sign > 0 or f.opposite not in faces):
                    continue
                expect = all(_normalises(g, _lifted(q.section, _oracle_deck(h, deck, box)), rng) for h in pair)
                try:
                    _unit_box(q, lower, upper, {h: (deck if h in pair else 0) for h in faces})
                    got = True
                except DeckError:
                    got = False
                assert got == expect, (g.name, lower, f.name, type(deck).__name__)
                tally[got] += 1
    assert tally == {True: 180, False: 160}, tally


@pytest.mark.foundation
def test_g7r_face_permutation_on_the_admitted_groups_is_the_image_of_each_face() -> None:
    """On the 72 boxes with every face a tag, each element of ``symmetry`` permutes the faces as it moves each face's centre
    and outward normal.
    Reddened by: ``_face_image`` answering the identity."""
    from orpheus.geometry.region_partition import Box

    _parts()
    maps = moved = 0
    for g, q, lower, upper in _law_boxes():
        box = Box(lower, upper)
        faces = _oracle_faces(q.section, lower, upper, g)
        d = _unit_box(q, lower, upper, {f: 0 for f in faces})
        k = len(lower)
        for motion in d.symmetry.elements:
            perm = d.face_permutation(motion)
            for f in faces:
                x0 = 0.5 * (np.array(lower) + np.array(upper))
                x0[f.axis] = box.position(f)
                n = np.zeros(k)
                n[f.axis] = f.sign
                y, m = motion.linear @ x0 + motion.translation, motion.linear @ n
                image = [h for h in faces if abs(y[h.axis] - box.position(h)) < 1e-12 and m[h.axis] == h.sign]
                assert image == [perm[f]], (g.name, lower, f.name)
                maps += 1
                moved += perm[f] != f
    assert (maps, moved) == (1449, 948), (maps, moved)
