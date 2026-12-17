r"""The orbit space M/G is one concept whatever M is, and the one door to it is ``GSpace.quotient``.

:class:`~orpheus.geometry.manifold.GSpace` is a manifold a group of rigid motions acts on; its one verb ``quotient``
answers an :class:`~orpheus.geometry.manifold.OrbitSpace`, and each base narrows the type returned. Two kinds of G-space
are in the closed sum: a :class:`~orpheus.geometry.manifold.PointSpace`, whose elements are points of the space the
motions act on or orbits of such points (it answers ``ambient_points``), and the oriented lines, whose elements are not
points (a motion acts on a line by :math:`(\Omega, p) \mapsto (Q\Omega, P_{(Q\Omega)^\perp}(Qp + t))`).
:class:`~orpheus.geometry.manifold.OrbitSpace` is the head of the concept ``orbit``: it holds the base, the group and the
name, and is abstract through its admission, which each arm answers. :class:`~orpheus.geometry.manifold.Quotient` (data
derived from a flat section, on a flat base or the unit sphere) and :class:`~orpheus.geometry.manifold.LineQuotient` (a
bundle over the directions) are its two arms.

- Every G-space class in the closed sum is a ``PointSpace`` or the oriented lines, and none raises on a member its type
  declares, read on an instance of each.
- The action on lines moves each line's point set (two points of a line, moved as points, lie on the image line in the
  order of its direction), and it is a group action: identity, composition, inverse, on seeded motions and lines. It is
  spelled once, ``Line.moved_by``, through the space's ``line`` and ``columns``, so it is held to neither spelling.
- Every ``M.quotient(G)`` answers an ``OrbitSpace``; the name is ``f"{base.name}/{by.name}"``, read from the head on both
  arms; nothing the head declares raises on a line quotient; the head cannot be instantiated.
- A line quotient is not a ``Quotient`` (it has no section, fold, lift or realization), and ``Quotient(ORIENTED_LINES,
  g)`` is refused at its type check, pointing to the base's own door, ``OrientedLines.quotient``.

First reds, on the tree before the split: ``PointSpace`` does not exist (a collection error); ``ORIENTED_LINES`` is no
``GSpace``, so it has no action.
"""
from __future__ import annotations

import inspect

import numpy as np
import pytest

from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.line import Line
from orpheus.geometry.manifold import (
    CIRCLE,
    COSINE_INTERVAL,
    ORIENTED_LINES,
    SPHERE,
    GSpace,
    LineQuotient,
    OrbitSpace,
    Ball,
    OrientedLines,
    PointSpace,
    Quotient,
    RealSpace,
)
from orpheus.geometry.spatial_group import group_of
from orpheus.geometry.symmetry import Realization
from orpheus.geometry.transformation import RigidMotion

pytestmark = pytest.mark.foundation

_HERE = "tests/gates/geometry/test_orbit_space.py::"
_BODIES = (CoordSystem.CARTESIAN, CoordSystem.CYLINDRICAL, CoordSystem.SPHERICAL)


def _walk(cls: type) -> set[type]:
    out = set()
    for sub in cls.__subclasses__():
        out |= {sub} | _walk(sub)
    return out


def _orbit_spaces() -> list[OrbitSpace]:
    spaces: list[OrbitSpace] = [RealSpace(3).quotient(Realization.trivial()), SPHERE.quotient(Realization.trivial())]
    for coord in _BODIES:
        g = group_of(coord, 1)
        spaces += [RealSpace(3).quotient(g), SPHERE.quotient(g.linear_part()), ORIENTED_LINES.quotient(g)]
    return spaces


def _instances() -> dict[type, GSpace]:
    """One instance of each concrete G-space class, with a member of it."""
    return {
        type(SPHERE): SPHERE, type(CIRCLE): CIRCLE, type(COSINE_INTERVAL): COSINE_INTERVAL, RealSpace: RealSpace(3),
        Ball: Ball(2), Quotient: SPHERE.quotient(Realization.o2("x")), OrientedLines: ORIENTED_LINES,
    }


def _a_member(space: GSpace) -> np.ndarray:
    if isinstance(space, OrientedLines):
        return np.array([[0.0, 0.6, 0.8, 0.3, 0.8, -0.6]])
    if isinstance(space, Quotient):
        return np.array([[0.3]])
    return {3: np.array([[0.0, 0.6, 0.8]]), 2: np.array([[0.6, 0.8]]), 1: np.array([[0.5]])}[space.ambient_dim]


def test_every_g_space_is_a_point_space_or_the_lines() -> None:
    """The closed sum: every concrete G-space class is a ``PointSpace`` or ``OrientedLines`` (the population is the
    subclass walk, and its control is that it holds both kinds), and each answers its type's members on a member."""
    concrete = {c for c in _walk(GSpace) if not inspect.isabstract(c)}
    assert OrientedLines in concrete and Quotient in concrete and RealSpace in concrete
    assert all(issubclass(c, PointSpace) or c is OrientedLines for c in concrete), concrete
    instances = _instances()
    assert set(instances) == concrete, concrete ^ set(instances)
    identity = RigidMotion.identity(3)
    for cls, space in instances.items():
        member = _a_member(space)
        assert space.contains(member), cls.__name__
        motion = identity if space.acting_dimension == 3 else RigidMotion.identity(space.acting_dimension)
        assert space.refusal(motion) is None, cls.__name__
        np.testing.assert_allclose(np.reshape(space.action(motion).apply(member), member.shape), member)
        if isinstance(space, PointSpace):
            space.ambient_points(member)
    assert not hasattr(ORIENTED_LINES, "ambient_points")


def _seeded_lines(n: int, seed: int) -> Line:
    rng = np.random.default_rng(seed)
    omega = rng.standard_normal((n, 3))
    omega /= np.linalg.norm(omega, axis=1)[:, None]
    return Line.through(rng.standard_normal((n, 3)), omega)


def _seeded_motion(rng: np.random.Generator) -> RigidMotion:
    q, _ = np.linalg.qr(rng.standard_normal((3, 3)))
    return RigidMotion(q, rng.standard_normal(3))


def _as_points(lines: Line) -> np.ndarray:
    return np.concatenate([lines.direction, lines.foot], axis=-1)


def test_the_line_space_and_its_element_have_one_membership_law() -> None:
    """``OrientedLines.contains`` answers true exactly for the columns ``OrientedLines.line`` reads: a direction 1e-13 off
    unit length is refused by both, one 4 ulp off is read by both, and a foot off the impact plane is refused by both;
    and the identity acts on every member. First red: ``contains`` read the space's own tolerance (1e-12) where the line
    reads 8 ulp, so a member raised under the identity (the elegance review's A1)."""
    omega = np.array([0.6, 0.0, 0.8])
    cases = {"off by 1e-13": np.r_[omega * (1.0 + 1e-13), 0.0, 1.0, 0.0],
             "off by 4 ulp": np.r_[omega * (1.0 + 4 * np.finfo(float).eps), 0.0, 1.0, 0.0],
             "foot off the plane": np.r_[omega, 0.0, 1.0, 1e-9],
             "a member": np.r_[omega, 0.0, 1.0, 0.0]}
    verdicts = {}
    for name, columns in cases.items():
        try:
            ORIENTED_LINES.line(columns[None, :])
            read = True
        except ValueError:
            read = False
        assert ORIENTED_LINES.contains(columns[None, :]) == read, name
        verdicts[name] = read
        if read:
            ORIENTED_LINES.action(RigidMotion.identity(3)).apply(columns[None, :])
    assert verdicts == {"off by 1e-13": False, "off by 4 ulp": True, "foot off the plane": False, "a member": True}


def test_the_action_on_lines_moves_their_point_sets() -> None:
    """The action is held to what neither of its spellings provides: the line's point set. On 32 seeded lines and 6
    seeded motions (``default_rng(11)``, orthogonal parts from QR, both determinants), two points of each line at seeded
    parameters ``s1 < s2`` along its direction, moved as points of R^3 by the motion, lie on the image line within 1e-12
    (their offset from its foot is parallel to its direction), in the order of its direction; the image is a member of
    the line space (a unit direction, a foot in its impact plane). The shared upstream is ``RigidMotion.on_points``.
    First reds (in process): the image direction reversed (the order flips); the foot moved but not projected back (not
    a member)."""
    rng = np.random.default_rng(11)
    lines = _seeded_lines(32, 3)
    x = _as_points(lines)
    s = np.sort(rng.uniform(-3.0, 3.0, (32, 2)), axis=1)
    a, b = x[:, 3:] + s[:, :1] * x[:, :3], x[:, 3:] + s[:, 1:] * x[:, :3]
    for g in (_seeded_motion(rng) for _ in range(6)):
        image = ORIENTED_LINES.action(g).apply(x)
        assert ORIENTED_LINES.contains(image)
        omega, foot = image[:, :3], image[:, 3:]
        for point in (g.on_points(a), g.on_points(b)):
            np.testing.assert_allclose(np.cross(point - foot, omega), 0.0, atol=1e-12)
        assert np.all(np.sum((g.on_points(b) - g.on_points(a)) * omega, axis=-1) > 0.0)


def test_the_action_on_lines_is_a_group_action() -> None:
    """On 32 seeded lines and 6 seeded motions (``default_rng(12)``): the identity acts as the identity,
    ``action(g h) == action(g) . action(h)``, and ``action(g^-1) . action(g)`` is the identity, to 1e-12."""
    rng = np.random.default_rng(12)
    x = _as_points(_seeded_lines(32, 4))
    np.testing.assert_allclose(ORIENTED_LINES.action(RigidMotion.identity(3)).apply(x), x, atol=1e-15)
    motions = [_seeded_motion(rng) for _ in range(6)]
    for g in motions:
        back = ORIENTED_LINES.action(g.inverse()).apply(ORIENTED_LINES.action(g).apply(x))
        np.testing.assert_allclose(back, x, atol=1e-12)
        for h in motions:
            composed = ORIENTED_LINES.action(g).apply(ORIENTED_LINES.action(h).apply(x))
            np.testing.assert_allclose(ORIENTED_LINES.action(g @ h).apply(x), composed, atol=1e-12)
    assert ORIENTED_LINES.acting_dimension == 3
    assert ORIENTED_LINES.refusal(RigidMotion.identity(2)) is not None


@pytest.mark.rests_on(_HERE + "test_every_g_space_is_a_point_space_or_the_lines")
def test_every_quotient_verb_answers_an_orbit_space_named_by_the_head() -> None:
    """Every ``M.quotient(G)`` answers an ``OrbitSpace`` of one of the two arms; the name is read from the head on both;
    equality is equality of (base, by)."""
    assert "name" not in vars(Quotient) and "name" not in vars(LineQuotient)
    spaces = _orbit_spaces()
    assert {type(q) for q in spaces} == {Quotient, LineQuotient}
    for q in spaces:
        assert isinstance(q, OrbitSpace)
        assert q.name == f"{q.base.name}/{q.by.name}"
    g = group_of(CoordSystem.SPHERICAL, 1)
    assert ORIENTED_LINES.quotient(g) == LineQuotient(g) and ORIENTED_LINES.quotient(g).base is ORIENTED_LINES
    assert ORIENTED_LINES.quotient(g) != RealSpace(3).quotient(g)


@pytest.mark.rests_on(_HERE + "test_every_quotient_verb_answers_an_orbit_space_named_by_the_head")
def test_nothing_on_the_head_raises_on_a_line_quotient() -> None:
    """Each public member of the head, with ``base`` and ``by``, is read on the line quotients of the three bodies; the
    head is abstract and cannot be instantiated."""
    members = sorted(n for n in vars(OrbitSpace) if not n.startswith("_")) + ["base", "by"]
    assert "name" in members, members
    for coord in _BODIES:
        q = ORIENTED_LINES.quotient(group_of(coord, 1))
        for m in members:
            getattr(q, m)
    assert inspect.isabstract(OrbitSpace)
    with pytest.raises(TypeError):
        OrbitSpace()  # type: ignore[abstract]


def test_a_line_quotient_is_not_a_quotient() -> None:
    """None of a quotient's section, fold, lift or realization exists on lines; a Quotient of the lines is refused at
    its type check, pointing to the line quotient."""
    q = ORIENTED_LINES.quotient(group_of(CoordSystem.CYLINDRICAL, 1))
    assert not isinstance(q, Quotient)
    for verb in ("section", "section_lift", "orbit_coordinates", "realization", "isotropy", "orbit_volume", "key"):
        assert not hasattr(q, verb), verb
    with pytest.raises(TypeError, match=r"OrientedLines\.quotient"):
        Quotient(ORIENTED_LINES, group_of(CoordSystem.CYLINDRICAL, 1))  # type: ignore[arg-type]
