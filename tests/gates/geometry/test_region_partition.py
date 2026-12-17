"""Gates of the one partition form: ``geometry/region_partition.py`` and the interval body it homes.

A region partition cuts levels (real functions on the points of the section) at interior cut values and takes the products
of the intervals in C order. The interval body is ``LevelCuts.interval_of``: inner-owns (an interface value belongs to the
lower interval), two exterior codes ``below`` and ``beyond`` on a level at a bounded end, and a refusal of a non-finite
value. A product of factors has one exterior code, ``outside`` = N.
``ConcentricPartition.region_containing`` is its delegate and keeps the bytes it returned before.

The ladder, by the gate ids of the unit's specification, each rung resting on the ones below it:

* G4c, G4f: the foundations (the interval body and the product; the closed box and the partition's own box).
* G4e: the interface convention, on the cuts of the four partitions of G4b.
* G4b: the delegate against ``REGION_CONTAINING`` (a RECORD of the tree before the delegation, captured by
  ``_tables/capture_u4.py``, deleted at W6 U6, in the git history; its kind is a record, the law it stands beside is G4e's).
* G4a: the pin cell, a radial level in a box, against the mesh's own material map.
* G4d: equivariance of the partition's permutation under a mirror, against the chord's ``region_entered``, and under every
  automorphism of a product (the mirrors of each axis, the exchange of two axis factors), ``outside`` fixed.

Every refusal here is an unconditional ``raise``, so each gate reads the same under ``python -O`` and without it.
"""
from __future__ import annotations

import numpy as np
import pytest

from tests.gates.geometry._tables.region_containing import REGION_CONTAINING

_THIS = "tests/gates/geometry/test_region_partition.py"
_C = f"{_THIS}::test_g4c_the_exterior_codes_and_the_c_order_product"
_E = f"{_THIS}::test_g4e_an_interface_value_belongs_to_the_lower_interval"
_F = f"{_THIS}::test_g4f_the_partition_owns_a_closed_box"


#: The material of each cell of a 10 x 10 grid on a pitch of 3.6, by the distance of the cell's centre from (1.8, 1.8): 2 within
#: 0.9, 1 within 1.1, 0 beyond.  Written out, so the reading needs no mesh (the geometry layer knows none).
_PIN_MATERIALS = np.array([[int(c) for c in row] for row in (
    "0000000000", "0000000000", "0001111000", "0012222100", "0012222100",
    "0012222100", "0012222100", "0001111000", "0000000000", "0000000000",
)])


def test_g4a_the_pin_cell_is_one_radial_level_with_an_unbounded_outer_end() -> None:
    """A pin cell of pitch 3.6 is cuts (0.9, 1.1) about the cell centre: 100 of 100 cells read ``_PIN_MATERIALS``.

    The upper end is unbounded, so the 68 cells whose centre lies beyond r = 1.1, the four corners among them, read the
    outer region (material 0) and not an exterior code. Of the 100 cells, 32 straddle a cut.
    The partition is built through ``RegionPartition.shells``, the one radial factor with the ends ``Bounded(0.0)`` and
    ``Unbounded()``, and equals the factor written out by hand.
    Reddened by: ``locate`` reading an ``Unbounded()`` upper end as an exterior code (68 cells redden); ``shells`` with a
    lower end ``Unbounded()`` (it differs from the factor written out).
    """
    from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition, Unbounded

    ex = ey = np.linspace(0.0, 3.6, 11)
    box = Box((float(ex[0]), float(ey[0])), (float(ex[-1]), float(ey[-1])))
    centre = (0.5 * (ex[0] + ex[-1]), 0.5 * (ey[0] + ey[-1]))
    cx, cy = 0.5 * (ex[:-1] + ex[1:]), 0.5 * (ey[:-1] + ey[1:])
    gx, gy = np.meshgrid(cx, cy, indexing="ij")
    centres = np.stack([gx, gy], axis=-1)
    partition = RegionPartition.shells((0, 1), centre, (0.9, 1.1), box)
    by_hand = RegionPartition((LevelCuts(Level.radial((0, 1), centre), (0.9, 1.1), Bounded(0.0), Unbounded()),), box)
    assert partition == by_hand and partition.factors[0].lower == Bounded(0.0) and partition.factors[0].upper == Unbounded()

    regions = partition.locate(centres)
    assert regions.shape == _PIN_MATERIALS.shape == (10, 10)
    assert regions.max() == 2 and partition.count == 3, "the unbounded outer end is a region, never an exterior code"
    materials = np.array([2, 1, 0])[regions]
    np.testing.assert_array_equal(materials, _PIN_MATERIALS)

    corner = np.hypot(gx - centre[0], gy - centre[1])
    half = 0.5 * float(ex[1] - ex[0])
    near, far = np.maximum(corner - half * np.sqrt(2.0), 0.0), corner + half * np.sqrt(2.0)
    straddling = ((near < 0.9) & (far > 0.9)) | ((near < 1.1) & (far > 1.1))
    assert int(straddling.sum()) == 32
    assert int((corner > 1.1).sum()) == 68
    assert np.all(materials[(corner > 2.2)] == 0), "the corners read the outer region"


@pytest.mark.rests_on(_E)
def test_g4b_the_delegate_keeps_the_bytes_of_the_interval_body_it_replaced(monkeypatch: pytest.MonkeyPatch) -> None:
    """``ConcentricPartition.region_containing`` reads ``REGION_CONTAINING`` on the four partitions, at every table point.

    The table (``_tables/region_containing.py``, 2009 + 2011 + 2009 + 2005 points) holds what the method returned before
    the interval body moved; the factor ``LevelCuts(Level.axis(0), breakpoints[1:-1], Bounded(first), Bounded(last))`` reads
    the same numbers, so the body exists once and the refusals stay the chart's.
    The path is gated beside the output: ``region_containing`` calls ``LevelCuts.interval_of`` (a counting wrapper reads at
    least one call), and returns what it returns; an old interval body put back into ``region_containing`` leaves the bytes
    equal and the count 0.
    Reddened by: ``side="right"`` in ``interval_of`` (the interior breakpoints, and the points one ulp either side); the
    old interval body inside ``region_containing`` (the call count).
    """
    from orpheus.geometry.manifold import RealSpace
    from orpheus.geometry.spatial_group import group_of
    from orpheus.geometry.chord import ConcentricPartition
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.region_partition import Bounded, Level, LevelCuts

    calls: list[int] = []
    original = LevelCuts.interval_of

    def counting(self: LevelCuts, values: object) -> np.ndarray:
        calls.append(1)
        return original(self, values)

    monkeypatch.setattr(LevelCuts, "interval_of", counting)
    probe = ConcentricPartition.of(CoordSystem.CARTESIAN, (-1.0, 0.5, 2.0))
    assert probe.region_containing(np.array([0.25, 1.0])).tolist() == [0, 1]
    assert len(calls) == 1, "region_containing places its values through the one interval body"
    monkeypatch.undo()

    assert len(REGION_CONTAINING) == 4
    for coord_name, breakpoints, points, regions in REGION_CONTAINING:
        x = np.asarray(points, dtype=float)
        expected = np.asarray(regions)
        part = ConcentricPartition.of(CoordSystem[coord_name], breakpoints)
        np.testing.assert_array_equal(part.region_containing(x), expected, err_msg=f"{coord_name} {breakpoints}")
        factor = LevelCuts(Level.axis(0), breakpoints[1:-1], Bounded(breakpoints[0]), Bounded(breakpoints[-1]))
        np.testing.assert_array_equal(factor.interval_of(x), expected, err_msg=f"{coord_name} {breakpoints} (the body itself)")


@pytest.mark.rests_on(_C)
def test_g4c_the_exterior_codes_and_the_c_order_product() -> None:
    """A bounded end has the codes ``below`` and ``beyond``; an unbounded end has none; the product is row-major.

    On cuts (1.0,) with the ends 0.5 and 2.0 the values 0.3, 0.7, 1.5, 2.5 read 2 (``below``), 0, 1, 3 (``beyond``);
    ``nan`` is refused; the upper end unbounded reads 2.5 as 1; non-increasing cuts, an end inside the cuts, and
    ``breakpoints`` of an unbounded end raise. The 2 x 3 product in ``Box((0, 0), (2, 3))`` puts (1.5, 2.5) at
    1 * 3 + 2 = 5, (1.5, 0.5) at 3, and every point outside, (-1, 2.5), (1.5, 4.0) and (-1, 4), at the one code
    ``outside`` = 6: a product has no two ends, so it has one exterior class, and ``below`` and ``beyond`` are the two
    codes of a level only.
    Reddened by: Fortran order in ``locate`` ((1.5, 0.5) reads 1); ``outside`` = N + 1 (the three outside points).
    """
    from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition, Unbounded

    radial = Level.radial((0,), (0.0,))
    both = LevelCuts(radial, (1.0,), Bounded(0.5), Bounded(2.0))
    values = radial.values(np.array([[0.3], [0.7], [1.5], [2.5]]))
    assert both.interval_of(values).tolist() == [2, 0, 1, 3]
    assert (both.below, both.beyond) == (2, 3)
    assert both.breakpoints == (0.5, 1.0, 2.0)
    with pytest.raises(ValueError, match="non-finite"):
        both.interval_of(np.array([np.nan]))
    with pytest.raises(ValueError, match="non-finite"):
        both.interval_of(np.array([0.7, np.inf]))
    open_above = LevelCuts(radial, (1.0,), Bounded(0.5), Unbounded())
    assert open_above.interval_of(np.array([2.5])).tolist() == [1]
    assert open_above.interval_of(np.array([0.3])).tolist() == [2], "a bounded lower end still has its code"
    with pytest.raises(ValueError):
        open_above.breakpoints
    with pytest.raises(ValueError):
        LevelCuts(radial, (1.0, 1.0), Bounded(0.5), Bounded(2.0))
    with pytest.raises(ValueError):
        LevelCuts(radial, (2.0, 1.0), Bounded(0.0), Bounded(3.0))
    with pytest.raises(ValueError):
        LevelCuts(radial, (1.0,), Bounded(1.0), Bounded(2.0))
    with pytest.raises(ValueError):
        LevelCuts(radial, (1.0,), Bounded(0.5), Bounded(1.0))
    assert LevelCuts(radial, (), Bounded(0.0), Unbounded()).interval_of(np.array([5.0])).tolist() == [0]

    product = RegionPartition(
        (
            LevelCuts(Level.axis(0), (1.0,), Bounded(0.0), Bounded(2.0)),
            LevelCuts(Level.axis(1), (1.0, 2.0), Bounded(0.0), Bounded(3.0)),
        ),
        Box((0.0, 0.0), (2.0, 3.0)),
    )
    got = product.locate(np.array([[1.5, 2.5], [1.5, 0.5], [-1.0, 2.5], [1.5, 4.0], [-1.0, 4.0]]))
    assert got.tolist() == [5, 3, 6, 6, 6]
    assert (product.count, product.outside) == (6, 6)
    assert not hasattr(product, "below") and not hasattr(product, "beyond"), "a product has one exterior code"
    assert product.locate(np.array([[-1.0, 2.5]])).tolist() == product.locate(np.array([[1.5, 4.0]])).tolist() == [product.outside]
    every = product.locate(np.array([[x, y] for x in (0.5, 1.5) for y in (0.5, 1.5, 2.5)]))
    assert every.tolist() == list(range(6)), "the last factor varies fastest"


@pytest.mark.rests_on(_C)
def test_g4e_an_interface_value_belongs_to_the_lower_interval() -> None:
    """``interval_of`` at each cut reads the lower interval; one ulp above reads the upper; on the cuts of all four partitions.

    The premise is the convention of the home today: at breakpoint 0.5 of the first table partition,
    ``ConcentricPartition.region_containing`` reads region 0 (inner-owns). It is a fact of the base tree and no longer an
    independent reading: ``region_containing`` now delegates to the same body, so the premise compares the body with itself,
    and G4b's recorded table is what pins the convention.
    Reddened by: ``side="right"`` (every cut reads the upper interval).
    """
    from orpheus.geometry.manifold import RealSpace
    from orpheus.geometry.spatial_group import group_of
    from orpheus.geometry.chord import ConcentricPartition
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.region_partition import Bounded, Level, LevelCuts

    home = ConcentricPartition.of(CoordSystem.CARTESIAN, (-1.0, 0.5, 2.0))
    assert home.region_containing(np.array([0.5])).tolist() == [0], "the premise: the home owns an interface to the inner region"
    seen = 0
    for _, breakpoints, _, _ in REGION_CONTAINING:
        factor = LevelCuts(Level.axis(0), breakpoints[1:-1], Bounded(breakpoints[0]), Bounded(breakpoints[-1]))
        for j, cut in enumerate(breakpoints[1:-1]):
            assert int(factor.interval_of(np.array([cut]))[0]) == j, f"{breakpoints}: the cut {cut} reads the lower interval"
            above = np.nextafter(cut, np.inf)
            assert int(factor.interval_of(np.array([above]))[0]) == j + 1, f"{breakpoints}: one ulp above {cut} reads the upper"
            seen += 1
    assert seen == 4, "the four partitions hold four interior cuts between them"


@pytest.mark.rests_on(_C)
def test_g4d_the_permutation_of_a_mirror_automorphism_and_the_chord_it_reorders() -> None:
    """The permutation of an automorphism is one permutation of ``range(N)``, and the chord's entered regions follow it, 8 of 8.

    ``p`` cuts (1, 3) in [0, 4]; the mirror x -> 4 - x reverses the regions, so ``permutation`` is (2, 1, 0), a bijection on
    the value (``outside`` is fixed and is not in it). The region entered by the chord of the mirrored line equals the
    permuted region entered by the chord of the line, read through ``Crossings.region_entered`` (the chord reads the level's
    own codes, whose ``below`` = 3 and ``beyond`` = 4 swap, written by hand as (2, 1, 0, 4, 3)), for two base points and four
    directions. A translation is no automorphism of ``p``: refused. On a product every automorphism satisfies
    ``locate(g x) == (sigma, N)[locate(x)]`` on 2000 points inside and outside the box: on a 2 x 3 product the mirror of y,
    the mirror of x and their product; on a square 2 x 2 product the exchange of x and y. A product bounded on both axes
    has its mirrors admitted (the two exterior codes it once had were refused for it).
    A quarter turn is the one motion here that is not its own inverse, and the mirror of two equal pins carries a radial
    factor onto another.
    Reddened by: ``permutation`` returning its inverse (the quarter turn alone sees it); returning the identity; ``permutation`` without the exchange of two axis factors; without
    the check that the motion maps the box onto itself (the eighth turn about the centre of the pin cell reads fixed).
    """
    from orpheus.geometry.manifold import RealSpace
    from orpheus.geometry.spatial_group import group_of
    from orpheus.geometry.chord import ConcentricPartition
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.line import Line
    from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition, Unbounded
    from orpheus.geometry.transformation import RigidMotion

    p = RegionPartition((LevelCuts(Level.axis(0), (1.0, 3.0), Bounded(0.0), Bounded(4.0)),), Box((0.0,), (4.0,)))
    assert (p.count, p.outside) == (3, 3)
    assert (p.factors[0].below, p.factors[0].beyond) == (3, 4), "the level keeps its two codes"
    mirror_1d = RigidMotion.reflection(normal=(1.0,), offset=2.0)
    sigma = p.permutation(mirror_1d)
    assert sigma == (2, 1, 0)
    assert sorted(sigma) == list(range(p.count)), "one permutation of the regions; outside is fixed by every automorphism"
    level_image = (2, 1, 0, 4, 3)  # the chord's own codes: the regions reversed, the level's below and beyond swapped
    assert p.permutation(RigidMotion.identity(1)) == (0, 1, 2)
    with pytest.raises(ValueError):
        p.permutation(RigidMotion.translation_by((1.0,)))

    # The refusals the translation does not reach (each arm of ``permutation`` has its own witness).
    asymmetric = RegionPartition((LevelCuts(Level.axis(0), (1.0, 2.0), Bounded(0.0), Bounded(4.0)),), Box((0.0,), (4.0,)))
    assert asymmetric.permutation(RigidMotion.identity(1)) == (0, 1, 2)
    with pytest.raises(ValueError, match="cuts"):
        asymmetric.permutation(mirror_1d)  # the box is fixed, the cuts (1, 2) go to (3, 2)
    half_open = RegionPartition((LevelCuts(Level.axis(0), (2.0,), Bounded(0.0), Unbounded()),), Box((0.0,), (4.0,)))
    with pytest.raises(ValueError, match="unbounded"):
        half_open.permutation(mirror_1d)  # cuts (2) are fixed, a bounded end would meet an unbounded one
    box = Box((0.0, 0.0), (3.6, 3.6))
    quarter_turn = RigidMotion.rotation(plane=((1.0, 0.0), (0.0, 1.0)), angle=np.pi / 2).seated_at((1.8, 1.8))
    pin = RegionPartition((LevelCuts(Level.radial((0, 1), (1.8, 1.8)), (0.9, 1.1), Bounded(0.0), Unbounded()),), box)
    assert pin.permutation(quarter_turn) == (0, 1, 2), "a rotation about the cell centre fixes every shell"
    off_centre = RegionPartition((LevelCuts(Level.radial((0, 1), (1.0, 1.8)), (0.9, 1.1), Bounded(0.0), Unbounded()),), box)
    with pytest.raises(ValueError, match="centre"):
        off_centre.permutation(quarter_turn)  # the box is fixed, the centre (1, 1.8) is not
    eighth_turn = RigidMotion.rotation(plane=((1.0, 0.0), (0.0, 1.0)), angle=np.pi / 4).seated_at((1.8, 1.8))
    with pytest.raises(ValueError, match="box"):
        pin.permutation(eighth_turn)  # a radial level alone is fixed, the box is not
    # A product of two axis factors bounded on both axes: every automorphism is admitted, with one exterior code.
    q = RegionPartition(
        (
            LevelCuts(Level.axis(0), (1.0,), Bounded(0.0), Bounded(2.0)),
            LevelCuts(Level.axis(1), (1.0, 2.0), Bounded(0.0), Bounded(3.0)),
        ),
        Box((0.0, 0.0), (2.0, 3.0)),
    )
    mirror_y = RigidMotion(np.diag([1.0, -1.0]), np.array([0.0, 3.0]))
    mirror_x = RigidMotion(np.diag([-1.0, 1.0]), np.array([2.0, 0.0]))
    half_turn = RigidMotion(np.diag([-1.0, -1.0]), np.array([2.0, 3.0]))
    points = np.random.default_rng(6).uniform(-1.0, 4.0, (2000, 2))
    assert int(q.box.contains(points).sum()) == 491
    expected = {"mirror_y": (2, 1, 0, 5, 4, 3), "mirror_x": (3, 4, 5, 0, 1, 2), "half_turn": (5, 4, 3, 2, 1, 0)}
    for name, g in (("mirror_y", mirror_y), ("mirror_x", mirror_x), ("half_turn", half_turn)):
        tau = q.permutation(g)
        assert tau == expected[name], name
        assert sorted(tau) == list(range(q.count))
        table = np.array([*tau, q.outside])
        np.testing.assert_array_equal(q.locate(g.on_points(points)), table[q.locate(points)], err_msg=name)
    with pytest.raises(ValueError):
        q.permutation(RigidMotion.translation_by((1.0, 0.0)))
    # The exchange of two axis factors on the square 2 x 2 product.
    square = RegionPartition(
        (
            LevelCuts(Level.axis(0), (1.0,), Bounded(0.0), Bounded(2.0)),
            LevelCuts(Level.axis(1), (1.0,), Bounded(0.0), Bounded(2.0)),
        ),
        Box((0.0, 0.0), (2.0, 2.0)),
    )
    swap_xy = RigidMotion(np.array([[0.0, 1.0], [1.0, 0.0]]), np.array([0.0, 0.0]))
    square_points = np.random.default_rng(6).uniform(-1.0, 3.0, (2000, 2))
    rho = square.permutation(swap_xy)
    assert rho == (0, 2, 1, 3)
    table = np.array([*rho, square.outside])
    np.testing.assert_array_equal(square.locate(swap_xy.on_points(square_points)), table[square.locate(square_points)])
    assert int((square.locate(square_points) == square.outside).sum()) > 0 and int((table[square.locate(square_points)] != square.locate(square_points)).sum()) > 0
    with pytest.raises(ValueError):
        q.permutation(swap_xy)  # the 2 x 3 box is not mapped onto itself by the exchange
    # A quarter turn, (x, y) -> (2 - y, x): no involution, so it tells sigma from its inverse (1, 3, 0, 2). By hand,
    # (kx, ky) -> (1 - ky, kx).
    quarter = RigidMotion(np.array([[0.0, -1.0], [1.0, 0.0]]), np.array([2.0, 0.0]))
    assert square.permutation(quarter) == (2, 0, 3, 1)
    table = np.array([2, 0, 3, 1, square.outside])
    np.testing.assert_array_equal(square.locate(quarter.on_points(square_points)), table[square.locate(square_points)])
    # The cycle (x, y, z) -> (z, x, y) of a cube: the axis a factor is read from (a row of Q) is not the axis it goes to (a
    # column), which no signed exchange of two axes can tell. By hand, (kx, ky, kz) -> (kz, kx, ky).
    cube = RegionPartition(tuple(LevelCuts(Level.axis(a), (1.0,), Bounded(0.0), Bounded(2.0)) for a in range(3)), Box((0.0,) * 3, (2.0,) * 3))
    cycle = RigidMotion(np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]), np.zeros(3))
    assert cube.permutation(cycle) == (0, 4, 1, 5, 2, 6, 3, 7)
    cube_points = np.random.default_rng(6).uniform(-0.5, 2.5, (2000, 3))
    table = np.array([0, 4, 1, 5, 2, 6, 3, 7, cube.outside])
    np.testing.assert_array_equal(cube.locate(cycle.on_points(cube_points)), table[cube.locate(cube_points)])
    # Two equal pins in one box, exchanged by the mirror x -> 4 - x; unequal pins are not.
    def two_pins(right: float) -> RegionPartition:
        return RegionPartition(
            tuple(LevelCuts(Level.radial((0, 1), (c, 1.0)), (r,), Bounded(0.0), Unbounded()) for c, r in ((1.0, 0.5), (3.0, right))),
            Box((0.0, 0.0), (4.0, 2.0)),
        )
    exchange = RigidMotion(np.diag([-1.0, 1.0]), np.array([4.0, 0.0]))
    pins = two_pins(0.5)
    assert pins.permutation(exchange) == (0, 2, 1, 3)
    pin_points = np.random.default_rng(6).uniform((-1.0, -1.0), (5.0, 3.0), (2000, 2))
    table = np.array([0, 2, 1, 3, pins.outside])
    read = pins.locate(pin_points)
    assert set(read.tolist()) == {1, 2, 3}, "control: each pin and the moderator are met (region 0, in both pins, is empty)"
    np.testing.assert_array_equal(pins.locate(exchange.on_points(pin_points)), table[read])
    with pytest.raises(ValueError, match="one radial level onto"):
        two_pins(0.7).permutation(exchange)
    # A linear part that is not orthogonal is no rigid motion.
    class Shear:
        linear = np.array([[1.0, 0.5], [0.0, 1.0]])
        translation = np.zeros(2)
    with pytest.raises(ValueError, match="orthogonal"):
        square.permutation(Shear())
    unequal = RegionPartition(
        (
            LevelCuts(Level.axis(0), (1.0,), Bounded(0.0), Bounded(2.0)),
            LevelCuts(Level.axis(1), (0.5,), Bounded(0.0), Bounded(2.0)),
        ),
        Box((0.0, 0.0), (2.0, 2.0)),
    )
    with pytest.raises(ValueError, match="cuts"):
        unequal.permutation(swap_xy)  # the box is fixed, the factors are not exchanged onto each other

    part = ConcentricPartition.of(CoordSystem.CARTESIAN, (0.0, 1.0, 3.0, 4.0))
    g3 = RigidMotion.reflection(normal=(1.0, 0.0, 0.0), offset=2.0)
    agreeing = 0
    moved = 0
    for base in ((0.5, 0.0, 0.0), (2.0, 0.3, -0.2)):
        for direction in ((1.0, 0.0, 0.0), (-1.0, 0.0, 0.0), (0.6, 0.8, 0.0), (-0.6, 0.0, 0.8)):
            line = Line.through(np.array(base), np.array(direction))
            before = part.chord(line).crossings
            after = part.chord(line.moved_by(g3)).crossings
            entered = np.asarray(before.region_entered)[np.asarray(before.present)]
            mirrored = np.asarray(after.region_entered)[np.asarray(after.present)]
            assert entered.size > 0
            agreeing += int(np.array_equal(mirrored, np.array([level_image[int(e)] for e in entered])))
            moved += int(not np.array_equal(mirrored, entered))
    assert agreeing == 8
    assert moved > 0, "the identity permutation would not agree on every line"


@pytest.mark.rests_on(_C)
def test_g4f_the_partition_owns_a_closed_box() -> None:
    """The box is closed; an axis factor's bounded end is the box's edge; an unbounded end is legal in a box.

    ``(-1e-17) % 3.6`` is 3.6 (a periodic wrap of a point just below 0 lands on the upper edge), and it is in the box.
    Two factors on one axis, and a negative cut or end of a distance, are refused.
    Reddened by: an open box (the wrapped point reads outside); the constructor's check that a bounded end is the box's edge
    removed (the four ``match`` rows).
    """
    from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition, Unbounded

    box = Box((0.0,), (3.6,))
    wrapped = (-1e-17) % 3.6
    assert wrapped == 3.6
    assert bool(np.all(box.contains((wrapped,)))) and bool(np.all(box.contains(np.array([[wrapped]]))))
    assert bool(np.all(box.contains(np.array([[0.0], [3.6], [1.0]]))))
    assert not bool(np.any(box.contains(np.array([[-1e-9], [3.6 + 1e-9]]))))
    with pytest.raises(ValueError):
        Box((0.0, 0.0), (1.0,))
    with pytest.raises(ValueError):
        Box((1.0,), (1.0,))
    with pytest.raises(ValueError, match="lower end 0.5 .* is not the box edge 0.0"):
        RegionPartition((LevelCuts(Level.axis(0), (1.0,), Bounded(0.5), Bounded(3.6)),), box)
    with pytest.raises(ValueError, match="upper end 3.0 .* is not the box edge 3.6"):
        RegionPartition((LevelCuts(Level.axis(0), (1.0,), Bounded(0.0), Bounded(3.0)),), box)
    box_2d = Box((0.0, 1.0), (2.0, 4.0))  # the edge read is that of the factor's own axis
    with pytest.raises(ValueError, match="axis 1 is not the box edge 1.0"):
        RegionPartition((LevelCuts(Level.axis(1), (2.0,), Bounded(0.0), Bounded(4.0)),), box_2d)
    assert RegionPartition((LevelCuts(Level.axis(1), (2.0,), Bounded(1.0), Bounded(4.0)),), box_2d).count == 2
    unbounded = RegionPartition((LevelCuts(Level.axis(0), (1.0,), Unbounded(), Unbounded()),), box)
    assert unbounded.locate(np.array([[5.0], [-5.0]])).tolist() == [1, 0], "an unbounded end reads every point beyond the last cut"
    for cut in (-1.0, 0.0, 4.0, 5.0):  # beyond the box or on its edge: the region between the cut and the edge is empty
        with pytest.raises(ValueError, match="bounds an empty region"):
            RegionPartition((LevelCuts(Level.axis(0), (cut,), Unbounded(), Unbounded()),), Box((0.0,), (4.0,)))
    with pytest.raises(ValueError, match="same distance"):
        RegionPartition(
            tuple(LevelCuts(Level.radial(axes, (1.0, 1.0)), (r,), Bounded(0.0), Unbounded()) for axes, r in (((0, 1), 0.5), ((1, 0), 0.7))),
            Box((0.0, 0.0), (2.0, 2.0)),
        )
    with pytest.raises(ValueError, match="same axis"):
        RegionPartition(
            (LevelCuts(Level.axis(0), (1.0,), Unbounded(), Unbounded()), LevelCuts(Level.axis(0), (2.0,), Unbounded(), Unbounded())),
            Box((0.0,), (3.6,)),
        )
    with pytest.raises(ValueError, match="never negative; got the cuts"):
        LevelCuts(Level.radial((0,), (0.0,)), (-1.0, 1.0), Bounded(0.0), Unbounded())
    with pytest.raises(ValueError, match="never negative"):
        LevelCuts(Level.radial((0,), (0.0,)), (1.0,), Bounded(-2.0), Unbounded())
    flush = RegionPartition((LevelCuts(Level.axis(0), (1.0,), Bounded(0.0), Bounded(3.6)),), box)
    assert flush.count == 2


# ── The point form (G5g): one point asked of the same body ──────────────────

def _ulps(value: float) -> tuple[float, float, float]:
    return float(np.nextafter(value, -np.inf)), float(value), float(np.nextafter(value, np.inf))


def _cut_rows(partition: object) -> np.ndarray:
    """Points on every cut of every factor and one ulp to each side (an axis level moves its coordinate, a radial level moves
    the first coordinate of its axes to ``centre - r``), at the centre of the box on the other coordinates."""
    box = partition.box  # type: ignore[attr-defined]
    middle = 0.5 * (np.asarray(box.lower) + np.asarray(box.upper))
    rows = []
    for factor in partition.factors:  # type: ignore[attr-defined]
        for cut in factor.cuts:
            for v in _ulps(cut):
                point = middle.copy()
                if factor.level.is_axis:
                    point[factor.level.axes[0]] = v
                else:
                    point[factor.level.axes[0]] = factor.level.centre[0] - v
                    point[factor.level.axes[1]] = factor.level.centre[1]
                rows.append(point)
    return np.array(rows).reshape(-1, len(middle))


def _point_form_cases() -> list[tuple[str, object, np.ndarray]]:
    """The partitions of G4a, G4c, G4d and G5a, each with its drawn points (inside and outside the box), its cut rows, its
    corners and the points outside the box by a margin."""
    from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition, Unbounded

    def axis(a: int, cuts: tuple[float, ...], lo: float, hi: float, bounded: bool = True) -> LevelCuts:
        return LevelCuts(Level.axis(a), cuts, Bounded(lo) if bounded else Unbounded(), Bounded(hi) if bounded else Unbounded())

    pitch = 3.6
    centre = (pitch / 2.0, pitch / 2.0)
    box36 = Box((0.0, 0.0), (pitch, pitch))
    parts: list[tuple[str, RegionPartition]] = [
        ("g4a pin cell", RegionPartition.shells((0, 1), centre, (0.9, 1.1), box36)),
        ("g4c product", RegionPartition((axis(0, (1.0,), 0.0, 2.0), axis(1, (1.0, 2.0), 0.0, 3.0)), Box((0.0, 0.0), (2.0, 3.0)))),
        ("g4d square", RegionPartition((axis(0, (1.0,), 0.0, 2.0), axis(1, (1.0,), 0.0, 2.0)), Box((0.0, 0.0), (2.0, 2.0)))),
        ("g4d cube", RegionPartition(tuple(axis(a, (1.0,), 0.0, 2.0) for a in range(3)), Box((0.0,) * 3, (2.0,) * 3))),
        ("g4d two pins", RegionPartition(tuple(LevelCuts(Level.radial((0, 1), (c, 1.0)), (0.5,), Bounded(0.0), Unbounded())
                                               for c in (1.0, 3.0)), Box((0.0, 0.0), (4.0, 2.0)))),
        ("g4d slab", RegionPartition((axis(0, (1.0, 3.0), 0.0, 4.0),), Box((0.0,), (4.0,)))),
        ("g5a slab", RegionPartition((axis(0, (0.7, 0.9, 2.7, 2.9), 0.0, pitch, bounded=False),), box36)),
        ("g5a mesh", RegionPartition((axis(0, (0.5,), 0.0, 1.0, bounded=False),), Box((0.0, 0.0), (2.0, 2.0)))),
        ("hole", RegionPartition((LevelCuts(Level.radial((0, 1), centre), (1.1,), Bounded(0.5), Unbounded()),), box36)),
    ]
    cases = []
    for name, part in parts:
        lo, hi = np.asarray(part.box.lower), np.asarray(part.box.upper)
        span = hi - lo
        drawn = np.random.default_rng(6).uniform(lo - 0.25 * span, hi + 0.25 * span, (500, len(lo)))
        corners = np.array([[(lo if bit == 0 else hi)[a] for a, bit in enumerate(bits)]
                            for bits in np.ndindex(*(2,) * len(lo))])
        outside = np.array([lo - 1.0, hi + 1.0])
        cases.append((name, part, np.vstack([drawn, _cut_rows(part), corners, outside, 0.5 * (lo + hi)[None, :]])))
    return cases


def test_g5g_the_point_form_of_the_partition_reads_the_array_form() -> None:
    """G5g, the product leg: ``locate_point(p) == locate(p)`` for every point of nine partitions (the pin cell of G4a, the
    products of G4c and G4d, the three MC locators of G5a, and a hole), on 500 drawn points per partition (a quarter of the span
    outside the box on every side), on every cut and one ulp to each side, on the box corners and on points outside it; and
    the value read at a point and the box test agree with their array spellings (``Level.value_at`` against ``Level.values``,
    ``Box.contains_point`` against ``Box.contains``). A non-finite coordinate raises ``ValueError`` in both forms.
    Named red input (X1): ``locate_point`` does not exist today (import-only red).
    Mutations for the reviewers: ``locate_point`` takes the factors in reverse order (the products read differently on their
    cuts and interiors); ``interval_at`` reads a value equal to a bounded lower end as ``below`` (the pin cell, whose lower end 0
    is met at its centre, and the hole).
    """
    cases = _point_form_cases()
    assert len(cases) == 9
    total = exterior = 0
    for name, part, points in cases:
        assert np.isfinite(points).all()
        array_form = part.locate(points)
        point_form = np.array([part.locate_point(tuple(float(c) for c in p)) for p in points])
        assert point_form.dtype.kind == "i" and point_form.tobytes() == array_form.astype(point_form.dtype).tobytes(), (
            name, int((point_form != array_form).sum()))
        exterior += int((array_form == part.outside).sum())
        in_box = part.box.contains(points)
        assert [part.box.contains_point(tuple(float(c) for c in p)) for p in points] == in_box.tolist(), name
        for factor in part.factors:
            by_point = [factor.level.value_at(tuple(float(c) for c in p)) for p in points]
            assert np.array(by_point).tobytes() == np.asarray(factor.level.values(points), dtype=float).tobytes(), name
        total += len(points)
        for bad in (float("nan"), float("inf")):
            point = list(points[-1])
            point[0] = bad
            with pytest.raises(ValueError, match="non-finite"):
                part.locate_point(tuple(point))
            with pytest.raises(ValueError, match="non-finite"):
                part.locate(np.array([point]))
    assert total > 4500 and exterior > 20, "control: the exterior code is met on the bounded products and on the hole"


def test_g5g_the_level_leg_the_interval_at_a_value_is_the_interval_of_a_value() -> None:
    """G5g, the level leg: ``interval_at(v) == interval_of(v)`` on 14 values per level: the cuts, one ulp to each side of each
    cut, the two bounded ends, one ulp to each side of each end, and values beyond both ends; on a level bounded at both ends
    (``LevelCuts(Level.axis(0), (1.0, 3.0), Bounded(0.0), Bounded(4.0))``) and on one unbounded at both (the same cuts). A
    non-finite value raises ``ValueError`` in both forms.
    Named red input (X1): ``interval_at`` does not exist today (import-only red).
    Mutations for the reviewers: ``interval_at`` returns ``below`` above the upper end (the bounded level reads 4.5 as 3 and not 4); ``interval_at`` reads a value equal to a bounded lower end as ``below`` (the value 0.0).
    """
    from orpheus.geometry.region_partition import Bounded, Level, LevelCuts, Unbounded

    bounded = LevelCuts(Level.axis(0), (1.0, 3.0), Bounded(0.0), Bounded(4.0))
    open_both = LevelCuts(Level.axis(0), (1.0, 3.0), Unbounded(), Unbounded())
    values = [*_ulps(1.0), *_ulps(3.0), *_ulps(0.0), *_ulps(4.0), -2.0, 7.0]
    assert len(values) == 14 == len(set(values))
    for level in (bounded, open_both):
        by_array = level.interval_of(np.array(values))
        by_value = np.array([level.interval_at(v) for v in values])
        assert by_value.dtype.kind == "i" and by_value.tobytes() == by_array.astype(by_value.dtype).tobytes(), (level, by_value, by_array)
        for bad in (float("nan"), float("inf"), float("-inf")):
            with pytest.raises(ValueError, match="non-finite"):
                level.interval_at(bad)
            with pytest.raises(ValueError, match="non-finite"):
                level.interval_of(np.array([bad]))
    assert [bounded.interval_at(v) for v in (0.0, 4.0, 4.5, -0.5, 1.0, 3.0)] == [0, 2, 4, 3, 0, 1], "inner-owns; below = 3, beyond = 4"
    assert [open_both.interval_at(v) for v in (-9.0, 9.0)] == [0, 2], "an unbounded end has no code"


@pytest.mark.foundation
def test_a_radial_level_over_one_axis_monotone_on_the_box_is_refused() -> None:
    """A radial level over one axis whose centre is not strictly inside the box side is monotone there, so it is the axis
    level spelled a second way, and the partition refuses it, naming the axis spelling; a centre strictly inside folds the
    side (two points, one distance) and builds. First red, on the tree before the refusal: the four monotone placements
    build. Reddened by: dropping the refusal."""
    from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition, Unbounded

    box = Box((0.0,), (4.0,))
    for centre in (0.0, -1.0, 4.0, 5.5):
        with pytest.raises(ValueError, match=r"is monotone on the box: it is the axis level.*Level\.axis\(0\)"):
            RegionPartition((LevelCuts(Level.radial((0,), (centre,)), (1.0,), Bounded(0.0), Unbounded()),), box)
    folded = RegionPartition((LevelCuts(Level.radial((0,), (2.0,)), (1.0,), Bounded(0.0), Unbounded()),), box)
    assert folded.locate(np.array([[0.5], [3.5], [2.0]])).tolist() == [1, 1, 0]


@pytest.mark.foundation
def test_a_radial_cut_the_box_does_not_cross_is_refused() -> None:
    """A radial cut no point of the box lies on both sides of bounds a ring that holds no point of the box (an empty region), the twin of an axis cut outside the
    open box side, and is refused; reach is decided exactly. On the 3-4-5 box [0, 3] x [0, 4] about the origin (distances
    0 to exactly 5) the cuts 5.0 and 6.0 are refused and 4.9 builds; on [3, 4] x [4, 5] (distances exactly 5 to about 6.4)
    the cuts 5.0 and 4.0 are refused and 6.0 builds. A radial lower end ``Unbounded()`` equals ``Bounded(0.0)`` with no box
    involved, and is refused by the factor.
    Reddened by: admitting an unreached radial cut; a strict comparison at the exact boundary; an open radial lower end."""
    from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition, Unbounded

    level = Level.radial((0, 1), (0.0, 0.0))
    for box, refused, built in ((Box((0.0, 0.0), (3.0, 4.0)), (5.0, 6.0), 4.9), (Box((3.0, 4.0), (4.0, 5.0)), (5.0, 4.0), 6.0)):
        for c in refused:
            with pytest.raises(ValueError, match=rf"the ring from .*{c!r}.* holds no point of the box"):
                RegionPartition((LevelCuts(level, (c,), Bounded(0.0), Unbounded()),), box)
        assert RegionPartition((LevelCuts(level, (built,), Bounded(0.0), Unbounded()),), box).count == 2
    with pytest.raises(ValueError, match=r"lower end Unbounded\(\) reads as Bounded\(0\.0\) everywhere"):
        LevelCuts(level, (1.0,), Unbounded(), Unbounded())


@pytest.mark.foundation
def test_a_radial_end_that_leaves_the_whole_box_out_is_refused() -> None:
    """The law of the cuts read at the ends: every interval of a radial factor holds points of the box, so an upper end at or
    below the least distance and a lower end at or beyond the greatest one are refused, in the message of a cut. On
    [3, 4] x [4, 5] about the origin (distances exactly 5 to sqrt(41), about 6.40) the upper ends 0.5 and 5.0 and the lower
    ends 7.0 and sqrt(41) rounded up are refused; the upper end 5.5 and the lower end 6.0 build (each interval holds points
    of the box, and neither end is idle). With a cut, the message names the empty interval: the cut 6.5 past the box leaves (6.5, 7.0] empty.
    First red, on the tree before the law: all four builds. Reddened by: the law read at the cuts only."""
    from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition, Unbounded

    level, box = Level.radial((0, 1), (0.0, 0.0)), Box((3.0, 4.0), (4.0, 5.0))
    far = float(np.nextafter(np.sqrt(41.0), np.inf))
    for lower, upper in ((Bounded(0.0), Bounded(0.5)), (Bounded(0.0), Bounded(5.0)), (Bounded(7.0), Unbounded()), (Bounded(far), Unbounded())):
        with pytest.raises(ValueError, match=r"the ring from .* holds no point of the box \(3\.0, 4\.0\) to \(4\.0, 5\.0\)"):
            RegionPartition((LevelCuts(level, (), lower, upper),), box)
    for lower, upper in ((Bounded(0.0), Bounded(5.5)), (Bounded(6.0), Unbounded())):
        assert RegionPartition((LevelCuts(level, (), lower, upper),), box).count == 1
    with pytest.raises(ValueError, match=r"the ring from 6\.5 to 7\.0 about"):
        RegionPartition((LevelCuts(level, (6.5,), Bounded(5.5), Bounded(7.0)),), box)
