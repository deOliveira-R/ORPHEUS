r"""The orbit space M/G is one concept whatever M is, and the one door to it is ``GSpace.quotient``.

:class:`~orpheus.geometry.manifold.GSpace` is a manifold a group of rigid motions acts on; its one verb ``quotient``
answers an :class:`~orpheus.geometry.manifold.OrbitSpace`, and each base narrows the type returned. Two kinds of G-space
are in the closed sum: a :class:`~orpheus.geometry.manifold.PointSpace`, whose elements are points of the space the
motions act on or orbits of such points, and the oriented lines, whose elements are not
points (a motion acts on a line by :math:`(\Omega, p) \mapsto (Q\Omega, P_{(Q\Omega)^\perp}(Qp + t))`).
:class:`~orpheus.geometry.manifold.OrbitSpace` is the head of the concept ``orbit``: it holds the base, the group and the
name, and is abstract through its admission, which each arm answers. :class:`~orpheus.geometry.manifold.Quotient` (the
orbit space of a point space) and :class:`~orpheus.geometry.manifold.LineQuotient` (a bundle over the directions) are its
two arms, and :class:`~orpheus.geometry.manifold.Quotient` is itself abstract, with three arms chosen by the base:
:class:`~orpheus.geometry.manifold.FlatQuotient` (a flat section), :class:`~orpheus.geometry.manifold.SphereQuotient`
(the level set of the flat one, for every group, the trivial one included) and
:class:`~orpheus.geometry.manifold.TrivialQuotient` (the trivial group on a base no engine reads).

- Every G-space class in the closed sum is a ``PointSpace`` or the oriented lines, and none raises on a member its type
  declares, read on an instance of each, the flat arm on a non-trivial group; none answers ``ambient_points``.
- The action on lines moves each line's point set (two points of a line, moved as points, lie on the image line in the
  order of its direction), and it is a group action: identity, composition, inverse, on seeded motions and lines. It is
  spelled once, ``Line.moved_by``, through the space's ``line`` and ``columns``, so it is held to neither spelling.
- Every ``M.quotient(G)`` answers an ``OrbitSpace``; the name is ``f"{base.name}/{by.name}"``, read from the head on both
  arms; nothing the head declares raises on a line quotient; the head cannot be instantiated.
- A line quotient is not a ``Quotient`` (it has no section, fold, lift or realization), and an arm built on the lines is
  refused at its type check, pointing to the base's own door, ``OrientedLines.quotient``.
- The base names its arm once, and the head admits a base under the arm it names only; the group of every orbit space is
  a group of the motions its base is acted on by (one law at the two ways in); ``S^2/{e}`` is the sphere arm's; the
  trivial groups of three spaces have three names.

The arms are imported inside the rows that read them (``_arms``), so the file collects on a tree with the one class.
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
    HALF_LINE,
    ORIENTED_LINES,
    REAL_LINE,
    SPHERE,
    GSpace,
    POINT,
    Interval,
    LineQuotient,
    OrbitSpace,
    Ball,
    OrientedLines,
    PointSpace,
    Product,
    Quotient,
    RealSpace,
    quotient_onto,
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


def _arms() -> "tuple[type[Quotient], type[Quotient], type[Quotient]]":
    """The three arms of :class:`Quotient`, imported where they are read, so that the file collects on a tree that has
    the one class only."""
    from orpheus.geometry.manifold import FlatQuotient, SphereQuotient, TrivialQuotient

    return FlatQuotient, SphereQuotient, TrivialQuotient


def _instances() -> dict[type, GSpace]:
    """One instance of each concrete G-space class, with a member of it: each arm of the point orbit space on a
    non-trivial group where its base has one (the flat arm on a mirror, not on the trivial group, whose quotient map is
    the identity and would hide a member that answers only on the trivial group)."""
    FlatQuotient, SphereQuotient, TrivialQuotient = _arms()
    return {
        type(SPHERE): SPHERE, type(CIRCLE): CIRCLE, type(COSINE_INTERVAL): COSINE_INTERVAL, RealSpace: RealSpace(3),
        Ball: Ball(2), SphereQuotient: SPHERE.quotient(Realization.o2("x")), OrientedLines: ORIENTED_LINES,
        FlatQuotient: RealSpace(3).quotient(Realization.mirror("x")), TrivialQuotient: Ball(3).quotient(Realization.trivial(3)),
    }


def _a_member(space: GSpace) -> np.ndarray:
    if isinstance(space, OrientedLines):
        return np.array([[0.0, 0.6, 0.8, 0.3, 0.8, -0.6]])
    return {3: np.array([[0.0, 0.6, 0.8]]), 2: np.array([[0.6, 0.8]]), 1: np.array([[0.5]])}[space.ambient_dim]


def test_every_g_space_is_a_point_space_or_the_lines() -> None:
    """The closed sum: every concrete G-space class is a ``PointSpace`` or ``OrientedLines`` (the population is the
    subclass walk, and its control is that it holds both kinds), and each answers its type's members on a member."""
    FlatQuotient, SphereQuotient, TrivialQuotient = _arms()
    concrete = {c for c in _walk(GSpace) if not inspect.isabstract(c)}
    assert OrientedLines in concrete and RealSpace in concrete
    assert {FlatQuotient, SphereQuotient, TrivialQuotient} <= concrete and Quotient not in concrete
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
        space.coordinates(member)
    # where an element sits in R^d is no member of a G-space: the orbit mean is the sphere arm's barycentre, and the
    # points a measure's candidate groups are read from are the measure's question
    assert not any(hasattr(c, "ambient_points") for c in concrete)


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
    FlatQuotient, SphereQuotient, _ = _arms()
    assert "name" not in vars(Quotient) and "name" not in vars(LineQuotient)
    spaces = _orbit_spaces()
    assert {type(q) for q in spaces} == {FlatQuotient, SphereQuotient, LineQuotient}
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
    FlatQuotient, _, _ = _arms()
    with pytest.raises(TypeError, match=r"OrientedLines\.quotient"):
        FlatQuotient(ORIENTED_LINES, group_of(CoordSystem.CYLINDRICAL, 1))  # type: ignore[arg-type]


def test_the_trivial_quotient_of_every_base_maps_onto_its_base() -> None:
    """``M/{e} -> M`` is the identity arrow on every arm: ``R^3/{e}`` and a line fibre's plane ``R^2/{e}`` (the flat arm)
    as much as ``S^2/{e}`` (the sphere arm, with no wall) and ``[-1,1]/{e}`` (the trivial arm).  Being trivial is the
    group's property, not an arm's, so ``quotient_onto`` asks the group; the arrow is the trivial quotient's own section
    lift, chart points in and points of the base out, so on a one-dimensional base a chart ``(n,)`` lands as ``(n, 1)``.
    Reddens: a clause asking the class ``TrivialQuotient``, which answers ``None`` on the three that are not trivial-arm
    members; the arrow spelled as the identity on arrays, which answers ``R^1/{e}``'s chart ``(n,)`` as ``(n,)``."""
    from orpheus.geometry.manifold import quotient_onto

    FlatQuotient, SphereQuotient, TrivialQuotient = _arms()
    e = Realization.trivial()
    plane = ORIENTED_LINES.quotient(e).over(np.array([0.36, 0.48, 0.8])).plane
    spaces = (RealSpace(3).quotient(e), plane, SPHERE.quotient(e), COSINE_INTERVAL.quotient(Realization.trivial(1)))
    assert {type(q) for q in spaces} == {FlatQuotient, SphereQuotient, TrivialQuotient}
    for q in spaces:
        arrow = quotient_onto(q, q.base)
        assert arrow is not None and arrow.codomain == q.base, q.name
        x = np.array([[0.36, 0.48, 0.8][: q.ambient_dim]])
        np.testing.assert_array_equal(arrow.apply(x), x)
    line = RealSpace(1).quotient(Realization.trivial(1))
    chart = np.array([0.3, -2.0, 5.0])
    assert quotient_onto(line, line.base).apply(chart).tobytes() == chart[:, None].tobytes()
    assert quotient_onto(line, line.base).apply(chart).shape == (3, 1)


def test_the_sphere_arm_answers_the_trivial_group() -> None:
    """``S^2/{e}`` is a :class:`SphereQuotient`: the sphere is the level set of ``R^3/{e}`` as of every other flat orbit
    space, and what the trivial group lacks is a chamber wall, whose column the unit norm would determine.  So nothing is
    dropped: the chart is the sphere itself, the section and the fold are the cone's, and the lift is the identity on the
    sphere, bitwise; the barycentre is the identity too, onto the sphere.  Reddens: the sphere arm refusing a group
    whose chamber has no wall, and a dropped column on the trivial group."""
    _, SphereQuotient, _ = _arms()
    q = SPHERE.quotient(Realization.trivial())
    assert type(q) is SphereQuotient
    assert q._dropped_column is None and q.realization == SPHERE
    # the section of the trivial group is the whole of R^3 with no wall: nothing is folded, so nothing is dropped
    assert q.section.subspace.axes == (0, 1, 2) and q.section.chamber == ()
    x = np.array([[0.0, 0.6, 0.8], [0.36, 0.48, -0.8], [1.0, 0.0, 0.0]])
    assert q.section_lift.apply(q.orbit_coordinates(x)).tobytes() == x.tobytes()
    assert q.barycentre.codomain == SPHERE and q.barycentre.apply(x).tobytes() == x.tobytes()


def _arm_bases() -> "dict[str, tuple[PointSpace, Realization]]":
    """One base per arm it names, each with a group of its own motions: the flat base and the sphere on a mirror, three
    bases no engine reads on their trivial groups, and an orbit space, whose quotients its own door answers."""
    return {
        "R^3": (RealSpace(3), Realization.mirror("x")),
        "S^2": (SPHERE, Realization.mirror("x")),
        "S^1": (CIRCLE, Realization.trivial(2)),
        "[-1,1]": (COSINE_INTERVAL, Realization.trivial(1)),
        "D^3": (Ball(3), Realization.trivial()),
        "S^2/O2_x": (SPHERE.quotient(Realization.o2("x")), Realization.trivial()),
    }


def test_the_base_names_its_arm_once_and_the_head_admits_only_that_arm() -> None:
    """The one admission law of the arms: the base names the arm of its orbit spaces once (``_arm``: the flat arm on
    ``R^d``, the sphere arm on ``S^2``, the trivial arm on a base no engine reads, none on an orbit space, whose own door
    answers, so it names the abstract head, which is never built), the door builds that arm from the base and the group,
    and the head admits a base under an arm iff the arm the base names is the class being built.  Over the 6 bases by the 3 arms: the 5 named pairs answer what the door
    answers, and the other 13 are refused by the law's message, before any arm's own admission.  Reddens: the head's
    check dropped (9 of the 13 are then admitted silently, each a second spelling or a space no derivation holds: a
    sphere arm on R^3 and on a ball, a flat arm on the sphere, a circle, an interval and a ball, and each of the three arms
    on an orbit space; the other 4 meet an arm's own refusal)."""
    arms = _arms()
    named = {"R^3": arms[0], "S^2": arms[1], "S^1": arms[2], "[-1,1]": arms[2], "D^3": arms[2], "S^2/O2_x": Quotient}
    built = refused = 0
    for label, (base, group) in _arm_bases().items():
        assert base._arm() is named[label], label
        for arm in arms:
            if arm is named[label]:
                q = arm(base, group)
                assert q == base.quotient(group) and type(base.quotient(group)) is arm, label
                built += 1
                continue
            with pytest.raises(TypeError, match="the orbit spaces of"):
                arm(base, group)
            refused += 1
    assert (built, refused) == (5, 13)


#: The bases of the dimension law, each asked for the trivial group of a space it is not acted on by: the flat arm
#: (``R^2``), the sphere arm (``S^2``), the trivial arm (an interval, a circle), the lines, and the head's own door
#: ``(M/H)/K``.  Keyed by name, so that collection builds no group.
_MISMATCHES = ("flat", "lines", "orbit-space", "sphere", "trivial-circle", "trivial-interval")


def _mismatch(label: str) -> "tuple[GSpace, Realization]":
    return {
        "flat": (RealSpace(2), Realization.trivial(3)),
        "sphere": (SPHERE, Realization.trivial(2)),
        "trivial-interval": (COSINE_INTERVAL, Realization.trivial(3)),
        "trivial-circle": (CIRCLE, Realization.trivial(1)),
        "lines": (ORIENTED_LINES, Realization.trivial(2)),
        "orbit-space": (SPHERE.quotient(Realization.o2("x")), Realization.trivial(1)),
    }[label]


@pytest.mark.parametrize("label", _MISMATCHES)
def test_every_door_admits_only_a_group_of_its_base_s_motions(label: str) -> None:
    """The one dimension law of the head: ``M.quotient(G)`` holds only when ``G`` is a group of the motions of ``R^d``
    that ``M`` is acted on by, ``d = M.acting_dimension``; the base's own trivial group is
    ``Realization.trivial(dimension=d)``.  One law, one function, asked at the two ways in: the point door (every
    ``PointSpace.quotient``) and ``OrbitSpace.__post_init__`` (the lines' door and a direct construction).  The positive
    control: each base admits its own trivial group.  Reddens: the law dropped at the point door (the ``orbit-space``
    case, whose door answers without constructing; the ``lines`` case, whose admission builds its spatial factor
    through the point door); its witness at the other way in is the next gate."""
    base, alien = _mismatch(label)
    own = base.quotient(Realization.trivial(base.acting_dimension))
    assert isinstance(own, OrbitSpace) and own.by.dimension == base.acting_dimension
    with pytest.raises(ValueError, match="name the base's own group"):
        base.quotient(alien)


_DIRECT = ("flat", "sphere", "trivial-circle", "trivial-interval")


@pytest.mark.parametrize("label", _DIRECT)
def test_a_direct_construction_admits_only_a_group_of_its_base_s_motions(label: str) -> None:
    """The same law at the other way in, ``OrbitSpace.__post_init__``: an arm constructed directly from its own base and
    a group of another space is refused by the law's message, before the arm's admission reads the group.  The positive
    control: each arm constructed directly from its base and the base's own trivial group equals the door's answer.
    Reddens: the law dropped in ``__post_init__`` (the two trivial-arm cases are then admitted silently; the flat and
    the sphere arm refuse with the group's action instead, a message that does not name the law)."""
    flat, sphere, trivial = _arms()
    arm = {"flat": flat, "sphere": sphere, "trivial-circle": trivial, "trivial-interval": trivial}[label]
    base, alien = _mismatch(label)
    assert isinstance(base, PointSpace)
    own = Realization.trivial(base.acting_dimension)
    assert arm(base, own) == base.quotient(own)
    with pytest.raises(ValueError, match="name the base's own group"):
        arm(base, alien)


def test_the_trivial_groups_of_three_spaces_have_three_names() -> None:
    """A name identifies: the trivial groups of ``R^1``, ``R^2`` and ``R^3`` are three groups, named ``Trivial(R^1)``,
    ``Trivial(R^2)`` and ``Trivial``, and each ``repr`` is the constructor call that rebuilds an equal group.  Reddens: a
    trivial group of the line or the plane named or spelled as space's."""
    groups = [Realization.trivial(d) for d in (1, 2, 3)]
    assert [g.name for g in groups] == ["Trivial(R^1)", "Trivial(R^2)", "Trivial"]
    assert groups[2] == Realization.trivial() and len({g.name for g in groups}) == 3
    assert all(a != b for i, a in enumerate(groups) for b in groups[i + 1:])
    for g in groups:
        assert eval(repr(g), {"Realization": Realization}) == g, repr(g)  # noqa: S307  the repr is a constructor call


#: The 7 bases no orbit-space engine reads, with the ambient dimension each is acted on in.
_NON_FLAT_BASES = {"S^1": (CIRCLE, 2), "[-1,1]": (COSINE_INTERVAL, 1), "[0,inf)": (HALF_LINE, 1), "R": (REAL_LINE, 1),
                   "[0,1]": (Interval(0.0, 1.0), 1), "D^2": (Ball(2), 2), "D^3": (Ball(3), 3)}


@pytest.mark.parametrize("label", sorted(_NON_FLAT_BASES))
def test_the_trivial_group_s_section_is_the_whole_space_on_every_base(label: str) -> None:
    """The trivial group folds nothing, so on a base no engine reads its section is the whole ambient space ``R^d``
    (every axis), with no wall and a Weyl group of order 1; the answer is written by hand here, not read from
    ``Section.of``.  Reddens: the section refused on a base that is neither flat nor a sphere (the form of the tree before
    the orbit spaces were split by their base, where it raised ``NotImplementedError`` on these 7 bases)."""
    base, d = _NON_FLAT_BASES[label]
    section = base.quotient(Realization.trivial(d)).section
    assert (section.subspace.axes, section.chamber, section.weyl_order) == (tuple(range(d)), (), 1)


#: Every trivial quotient the tree builds, with points inside each base: the flat bases of one, two and three
#: dimensions, the sphere, and the bases no orbit-space engine reads.
_TRIVIAL_POINTS = {
    "R^1": (RealSpace(1), [[-3.0], [0.5], [4.0]]),
    "R^2": (RealSpace(2), [[-3.0, 1.0], [0.5, 0.25], [4.0, -7.0]]),
    "R^3": (RealSpace(3), [[-3.0, 1.0, 2.0], [0.5, 0.25, -1.0], [4.0, -7.0, 0.0]]),
    "S^2": (SPHERE, [[0.0, 0.6, 0.8], [0.36, 0.48, -0.8], [-1.0, 0.0, 0.0]]),
    "S^1": (CIRCLE, [[0.6, 0.8], [-0.8, 0.6], [0.0, -1.0]]),
    "[-1,1]": (COSINE_INTERVAL, [[-0.5], [0.2], [0.9]]),
    "[0,1]": (Interval(0.0, 1.0), [[0.1], [0.5], [0.9]]),
    "[0,inf)": (HALF_LINE, [[0.1], [2.0], [7.0]]),
    "R": (REAL_LINE, [[-3.0], [0.5], [4.0]]),
    "D^2": (Ball(2), [[0.1, 0.2], [-0.3, 0.4], [0.0, 0.0]]),
    "D^3": (Ball(3), [[0.1, 0.2, 0.3], [-0.3, 0.4, 0.0], [0.0, 0.0, 0.0]]),
}


@pytest.mark.parametrize("label", sorted(_TRIVIAL_POINTS))
def test_every_map_of_a_trivial_quotient_is_the_identity_in_the_shape_of_what_it_returns(label: str) -> None:
    """The trivial group folds nothing, so on every base and every arm each map of ``M/{e}`` is the identity on values,
    read by the derivation every group goes through (no branch on the trivial group); and the shape says what is
    returned, on every arm alike: chart coordinates of one column are ``(n,)`` (``coordinates``,
    ``orbit_coordinates``), points of the base are ``(n, d)`` (``representative``, the section lift), and the carry of
    each point is the identity motion of ``R^d``.  Reddens: the chart of a one-dimensional trivial quotient answered as
    ``(n, 1)`` (``R^1/{e}``'s ``coordinates`` and the trivial arm's ``orbit_coordinates`` before the shortcuts went),
    or its lift as ``(n,)``; any map that moves a point."""
    base, rows = _TRIVIAL_POINTS[label]
    d = base.ambient_dim
    q = base.quotient(Realization.trivial(base.acting_dimension))
    x = np.array(rows, dtype=float)
    chart = x[:, 0] if d == 1 else x
    for point in x:
        g = q.carry(point)
        assert g.linear.tobytes() == np.eye(d).tobytes() and not np.any(g.translation), (label, point)
    for verb in (q.coordinates, q.orbit_coordinates):
        out = np.asarray(verb(x))
        assert out.shape == chart.shape and out.tobytes() == chart.tobytes(), (label, verb.__name__, out.shape)
    for out in (np.asarray(q.representative(x)), np.asarray(q.section_lift.apply(chart))):
        assert out.shape == x.shape and out.tobytes() == x.tobytes(), (label, out.shape)


@pytest.mark.parametrize("label", ["S^1", "[-1,1]", "D^3"])
def test_the_trivial_arm_lifts_only_points_of_its_chart(label: str) -> None:
    """The trivial arm's lift reads chart points like every arm's: a point of the chart is lifted to itself, and a point
    outside it is the orbit coordinate of no orbit and is refused.  Reddens: the lift spelled as the identity on arrays,
    which answers ``(5, 5)`` on the circle, ``3`` on the interval and ``(2, 0, 0)`` on the ball."""
    base, rows = _TRIVIAL_POINTS[label]
    q = base.quotient(Realization.trivial(base.acting_dimension))
    inside = np.array(rows[:1], dtype=float)
    assert np.asarray(q.section_lift.apply(inside)).tobytes() == inside.tobytes()
    outside = {"S^1": [[5.0, 5.0]], "[-1,1]": [[3.0]], "D^3": [[2.0, 0.0, 0.0]]}[label]
    with pytest.raises(ValueError, match="outside the orbit space's chart"):
        q.section_lift.apply(np.array(outside))


@pytest.mark.parametrize("arm", [0, 1, 2], ids=["flat", "sphere", "trivial"])
def test_a_base_that_is_no_point_space_is_refused_by_its_type_first(arm: int) -> None:
    """An arm built on a manifold no group acts on (the one-point space, a product of intervals) is refused by its type,
    before the dimension law, which asks the base a question only a G-space answers.  Reddens: the dimension law asked
    first, which answers an ``AttributeError`` (no ``acting_dimension``) in place of the type's refusal."""
    cls = _arms()[arm]
    for base in (POINT, Product(COSINE_INTERVAL, COSINE_INTERVAL)):
        with pytest.raises(TypeError, match="is not a point space"):
            cls(base, Realization.trivial())  # type: ignore[arg-type]


@pytest.mark.parametrize("label", ["S^2/O3", "R^3/T_xyz:O3"])
def test_an_orbit_space_with_no_chart_column_still_reads_only_points_of_its_base(label: str) -> None:
    """An orbit space whose chart has no column (a transitive group) answers ``(n, 0)`` for ``n`` points of its base,
    and refuses an array that is not points of its base, like every other orbit space.  Reddens: the empty chart
    answered before the width is read, which takes an array of width 7 for two points of the base."""
    q = {"S^2/O3": lambda: SPHERE.quotient(Realization.o3()),
         "R^3/T_xyz:O3": lambda: RealSpace(3).quotient(next(g for g in _translation_o3()))}[label]()
    assert np.asarray(q.orbit_coordinates(np.array([[0.0, 0.6, 0.8], [1.0, 0.0, 0.0]]))).shape == (2, 0)
    with pytest.raises(ValueError, match="reads points of the base"):
        q.orbit_coordinates(np.ones((2, 7)))


def _translation_o3() -> "list[Realization]":
    from tests.gates.geometry._spatial_population import tabled_groups

    return [g for g in tabled_groups() if g.name == "T_xyz:O3"]


@pytest.mark.parametrize("label", ["R^3/sigma_x", "S^2/sigma_x", "S^1/e", "D^3/e"])
def test_an_orbit_space_is_a_direction_set_iff_its_base_is(label: str) -> None:
    """Whether the points are directions is the base's question, answered once by the head on every arm: an orbit space
    of the sphere is a direction set, one of a flat base or of a circle or ball is not.  Reddens: an arm answering
    other than its base (the flat arm answering ``True``, or the sphere arm ``False``)."""
    q = {"R^3/sigma_x": lambda: RealSpace(3).quotient(Realization.mirror("x")),
         "S^2/sigma_x": lambda: SPHERE.quotient(Realization.mirror("x")),
         "S^1/e": lambda: CIRCLE.quotient(Realization.trivial(2)),
         "D^3/e": lambda: Ball(3).quotient(Realization.trivial(3))}[label]()
    assert q.is_direction_set is q.base.is_direction_set
    assert q.is_direction_set is (q.base == SPHERE)


class _Odd:
    """A table of two functions on R^3: ``z``, invariant under ``O(2)_z``, and ``x``, which is not."""

    @staticmethod
    def evaluate(points: np.ndarray) -> np.ndarray:
        return np.stack([points[:, 2], points[:, 0]], axis=1)


def test_a_flat_base_has_its_own_generic_points() -> None:
    """A flat base answers its own generic points, so a flat orbit space's descent probe needs no ``probe=``: on
    ``R^3/O(2)_z`` the slot ``z`` descends and ``x`` does not, and the orbit volume reads the same points.  Reddens: the
    generic points of a flat base kept beside the base (the descent probe then refuses for want of the points its own
    orbit volume reads)."""
    q = RealSpace(3).quotient(Realization.o2("z"))
    probe = q.base._generic_probe()
    assert probe.shape == (4, 3) and q.base.contains(probe)
    assert q.descending_slots(_Odd()).tolist() == [True, False]
    assert q.orbit_volume.exponent == 2


@pytest.mark.parametrize("label, rows", [("[-1,1]", [[0.1, 0.2]]), ("[-1,1]", [[[0.1]], [[0.2]]]), ("D^3", [[0.1, 0.2]])],
                         ids=["interval-width-2", "interval-3-d", "ball-width-2"])
def test_the_trivial_arm_reads_a_set_of_points_by_the_head_s_rule(label: str, rows: list) -> None:
    """The trivial arm reads a set of points as every arm does (:meth:`Quotient._point_set`, then the width): an array
    ``(n,)`` is ``n`` points of one coordinate, which ``representative`` answers as ``(n, 1)`` points of a one-dimensional
    base, and an array of a width that is neither the base's nor the chart's, or of three axes, is refused by
    ``coordinates`` and ``representative`` alike.  Reddens: the arm's own ``coordinates`` answering the array as it
    stands, which took a width-2 point of ``[-1,1]`` and of ``D^3`` and a 3-D array."""
    base, _ = _TRIVIAL_POINTS[label]
    q = base.quotient(Realization.trivial(base.acting_dimension))
    if base.ambient_dim == 1:
        points = np.array([0.1, 0.2])
        assert np.asarray(q.representative(points)).shape == (2, 1)
        assert np.asarray(q.coordinates(points)).shape == (2,)
    for verb in (q.coordinates, q.representative):
        with pytest.raises(ValueError):
            verb(np.array(rows))


@pytest.mark.parametrize("make", [lambda: RealSpace(3).quotient(Realization.o3()), lambda: SPHERE.quotient(Realization.o2("x")),
                                  lambda: COSINE_INTERVAL.quotient(Realization.trivial(1))], ids=["flat", "sphere", "trivial"])
def test_a_one_column_chart_reads_a_set_of_points_by_the_head_s_rule(make) -> None:
    """The section lift reads its chart points as every verb reads a set (:meth:`Quotient._point_set`): an array ``(n,)`` is
    ``n`` points of the one column, and an array of two axes of another width, or of three axes, is refused, on every arm.
    Reddens: the one-column chart flattened (``reshape(-1, 1)``), which read ``(2, 7)`` as 14 points and ``(2, 2, 1)``
    as 4."""
    q = make()
    assert q.realization.ambient_dim == 1
    assert np.asarray(q.section_lift.apply(np.array([0.1, 0.2]))).shape == (2, q.base.ambient_dim)
    for rows in (np.full((2, 7), 0.1), np.full((2, 2, 1), 0.1)):
        with pytest.raises(ValueError):
            q.section_lift.apply(rows)


def test_the_induced_map_reads_a_source_given_in_its_chart() -> None:
    """The induced map :math:`M/K \\to M/H` is defined on the orbit space, so it answers a source point in either of its
    coordinate systems: the cosines of :math:`S^2/O(2)_x` sent onto :math:`S^2/D_{\\infty h,x}` are :math:`|\\mu|`,
    bitwise and with the signed zero cleared, and the chart points of :math:`S^2/\\sigma_y` sent onto :math:`S^2/O(2)_x`
    are their ``x`` column.  Reddens: the lifted points corrupted before the target reads them (a roll of their columns),
    and the target reading the chart as base points (a refusal, as before the map read the chart)."""
    axial = SPHERE.quotient(Realization.o2("x"))
    mu = np.array([-0.5, -0.0, 0.0, 0.3, 1.0])
    onto = quotient_onto(axial, SPHERE.quotient(Realization.dinfh("x")))
    assert onto is not None and onto.apply(mu).tobytes() == np.abs(mu).tobytes()
    fold = SPHERE.quotient(Realization.mirror("y"))
    chart = np.array([[0.36, 0.8], [-0.6, 0.0]])
    onto = quotient_onto(fold, axial)
    assert onto is not None and onto.apply(chart).tobytes() == chart[:, 0].tobytes()


def test_the_presentation_refusal_names_a_place_only_where_the_arm_reads_it() -> None:
    """The sphere arm reads its hand table, so its refusal says to register a builder there; the flat arm reads no table,
    so its refusal says so and names none.  Reddens: one message on every arm naming the sphere's table."""
    with pytest.raises(NotImplementedError) as sphere:
        SPHERE.quotient(Realization.dinfh("z")).invariant_presentation
    with pytest.raises(NotImplementedError) as flat:
        RealSpace(3).quotient(Realization.mirror("x")).invariant_presentation
    assert "register its builder" in str(sphere.value) and "_sphere_presentations, or" in str(sphere.value)
    assert "register its builder" not in str(flat.value) and "reads no table of builders" in str(flat.value)


def test_a_point_is_an_array_and_a_scalar_is_refused() -> None:
    """A set of points is an array, ``(n, w)`` or ``(n,)``, so a 0-d scalar is refused, also by ``contains`` on a
    one-column chart whose realization would answer it (ruled: a set of points is an array).  Reddens: a scalar read as
    one point of one coordinate."""
    q = SPHERE.quotient(Realization.o2("x"))
    assert q.realization.contains(0.3)
    with pytest.raises(ValueError, match="a set of points is an array"):
        q.contains(0.3)
