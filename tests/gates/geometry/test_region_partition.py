"""Gates of the one partition form: ``geometry/region_partition.py`` and the interval body it homes.

A region partition cuts levels (real functions on the points of the section) at interior cut values and takes the products
of the intervals in C order. The interval body is ``LevelCuts.interval_of``: inner-owns (an interface value belongs to the
lower interval), two exterior codes ``below`` and ``beyond`` at a bounded end, and a refusal of a non-finite value.
``ConcentricPartition.region_containing`` is its delegate and keeps the bytes it returned before.

The ladder, by the gate ids of the unit's specification, each rung resting on the ones below it:

* G4c, G4f: the foundations (the interval body and the product; the closed box and the partition's own box).
* G4e: the interface convention, on the cuts of the four partitions of G4b.
* G4b: the delegate against ``REGION_CONTAINING`` (a RECORD of the tree before the delegation, captured by
  ``_tables/capture_u4.py``; its kind is a record, the law it stands beside is G4e's).
* G4a: the pin cell, a radial level in a box, against the mesh's own material map.
* G4d: equivariance of the partition's permutation under a mirror, against the chord's ``region_entered``.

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


def test_g4a_the_pin_cell_is_one_radial_level_with_an_unbounded_outer_end() -> None:
    """The pin cell of ``pwr_pin_2d`` is cuts (0.9, 1.1) about the cell centre: 100 of 100 cells read the mesh's ``mat_map``.

    The upper end is unbounded, so the 68 cells whose centre lies beyond r = 1.1, the four corners among them, read the
    outer region (material 0) and not an exterior code. Of the 100 cells, 32 straddle a cut.
    Reddened by: ``locate`` reading an ``Unbounded()`` upper end as ``beyond`` (68 cells redden).
    """
    from orpheus.geometry.deck import TranslationDeck
    from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition, Unbounded
    from orpheus.mesh.factories import pwr_pin_2d

    mesh = pwr_pin_2d(role=TranslationDeck())
    ex, ey = np.asarray(mesh.edges_x, dtype=float), np.asarray(mesh.edges_y, dtype=float)
    box = Box((float(ex[0]), float(ey[0])), (float(ex[-1]), float(ey[-1])))
    centre = (0.5 * (ex[0] + ex[-1]), 0.5 * (ey[0] + ey[-1]))
    cx, cy = 0.5 * (ex[:-1] + ex[1:]), 0.5 * (ey[:-1] + ey[1:])
    gx, gy = np.meshgrid(cx, cy, indexing="ij")
    centres = np.stack([gx, gy], axis=-1)
    partition = RegionPartition((LevelCuts(Level.radial((0, 1), centre), (0.9, 1.1), Bounded(0.0), Unbounded()),), box)

    regions = partition.locate(centres)
    assert regions.shape == np.asarray(mesh.mat_map).shape == (10, 10)
    assert regions.max() == 2 and partition.count == 3, "the unbounded outer end is a region, never an exterior code"
    materials = np.array([2, 1, 0])[regions]
    np.testing.assert_array_equal(materials, np.asarray(mesh.mat_map))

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
    from orpheus.geometry.chart import Chart
    from orpheus.geometry.chord import ConcentricPartition
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.region_partition import Bounded, Level, LevelCuts

    calls: list[int] = []
    original = LevelCuts.interval_of

    def counting(self: LevelCuts, values: object) -> np.ndarray:
        calls.append(1)
        return original(self, values)

    monkeypatch.setattr(LevelCuts, "interval_of", counting)
    probe = ConcentricPartition(Chart(CoordSystem.CARTESIAN), (-1.0, 0.5, 2.0))
    assert probe.region_containing(np.array([0.25, 1.0])).tolist() == [0, 1]
    assert len(calls) == 1, "region_containing places its values through the one interval body"
    monkeypatch.undo()

    assert len(REGION_CONTAINING) == 4
    for coord_name, breakpoints, points, regions in REGION_CONTAINING:
        x = np.asarray(points, dtype=float)
        expected = np.asarray(regions)
        part = ConcentricPartition(Chart(CoordSystem[coord_name]), breakpoints)
        np.testing.assert_array_equal(part.region_containing(x), expected, err_msg=f"{coord_name} {breakpoints}")
        factor = LevelCuts(Level.axis(0), breakpoints[1:-1], Bounded(breakpoints[0]), Bounded(breakpoints[-1]))
        np.testing.assert_array_equal(factor.interval_of(x), expected, err_msg=f"{coord_name} {breakpoints} (the body itself)")


@pytest.mark.rests_on(_C)
def test_g4c_the_exterior_codes_and_the_c_order_product() -> None:
    """A bounded end has the codes ``below`` and ``beyond``; an unbounded end has none; the product is row-major.

    On cuts (1.0,) with the ends 0.5 and 2.0 the values 0.3, 0.7, 1.5, 2.5 read 2 (``below``), 0, 1, 3 (``beyond``);
    ``nan`` is refused; the upper end unbounded reads 2.5 as 1; non-increasing cuts, an end inside the cuts, and
    ``breakpoints`` of an unbounded end raise. The 2 x 3 product in ``Box((0, 0), (2, 3))`` puts (1.5, 2.5) at
    1 * 3 + 2 = 5, (1.5, 0.5) at 3, and the two outside points at ``below`` = 6 and ``beyond`` = 7.
    The point (-1, 4) is below in the first factor and beyond in the second, and reads ``below`` = 6: the first exterior
    factor in C order decides.
    Reddened by: Fortran order in ``locate`` ((1.5, 0.5) reads 1); the last exterior factor deciding ((-1, 4) reads 7).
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
    assert got.tolist() == [5, 3, 6, 7, 6]
    assert (product.count, product.below, product.beyond) == (6, 6, 7)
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
    from orpheus.geometry.chart import Chart
    from orpheus.geometry.chord import ConcentricPartition
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.region_partition import Bounded, Level, LevelCuts

    home = ConcentricPartition(Chart(CoordSystem.CARTESIAN), (-1.0, 0.5, 2.0))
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
    """A mirror automorphism permutes ``range(N + 2)``, and the chord's entered regions follow it, 8 of 8.

    ``p`` cuts (1, 3) in [0, 4]; the mirror x -> 4 - x reverses the regions and swaps ``below`` and ``beyond``, so
    ``permutation`` is (2, 1, 0, 4, 3), a bijection on the value. The region entered by the chord of the mirrored line equals
    the permuted region entered by the chord of the line, read through ``Crossings.region_entered``, for two base points and
    four directions. A translation is no automorphism of ``p``: refused.
    Reddened by: ``permutation`` returning the identity.
    """
    from orpheus.geometry.chart import Chart
    from orpheus.geometry.chord import ConcentricPartition
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.line import Line
    from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition, Unbounded
    from orpheus.geometry.transformation import RigidMotion

    p = RegionPartition((LevelCuts(Level.axis(0), (1.0, 3.0), Bounded(0.0), Bounded(4.0)),), Box((0.0,), (4.0,)))
    assert (p.count, p.below, p.beyond) == (3, 3, 4)
    mirror_1d = RigidMotion.reflection(normal=(1.0,), offset=2.0)
    sigma = p.permutation(mirror_1d)
    assert sigma == (2, 1, 0, 4, 3)
    assert sorted(sigma) == list(range(p.count + 2)), "one permutation of the regions and the two exterior codes"
    assert p.permutation(RigidMotion.identity(1)) == (0, 1, 2, 3, 4)
    with pytest.raises(ValueError):
        p.permutation(RigidMotion.translation_by((1.0,)))

    # The refusals the translation does not reach (each arm of ``permutation`` has its own witness).
    asymmetric = RegionPartition((LevelCuts(Level.axis(0), (1.0, 2.0), Bounded(0.0), Bounded(4.0)),), Box((0.0,), (4.0,)))
    assert asymmetric.permutation(RigidMotion.identity(1)) == (0, 1, 2, 3, 4)
    with pytest.raises(ValueError, match="cuts"):
        asymmetric.permutation(mirror_1d)  # the box is fixed, the cuts (1, 2) go to (3, 2)
    half_open = RegionPartition((LevelCuts(Level.axis(0), (2.0,), Bounded(0.0), Unbounded()),), Box((0.0,), (4.0,)))
    with pytest.raises(ValueError, match="unbounded"):
        half_open.permutation(mirror_1d)  # cuts (2) are fixed, a bounded end would meet an unbounded one
    box = Box((0.0, 0.0), (3.6, 3.6))
    quarter_turn = RigidMotion.rotation(plane=((1.0, 0.0), (0.0, 1.0)), angle=np.pi / 2).seated_at((1.8, 1.8))
    pin = RegionPartition((LevelCuts(Level.radial((0, 1), (1.8, 1.8)), (0.9, 1.1), Bounded(0.0), Unbounded()),), box)
    assert pin.permutation(quarter_turn) == (0, 1, 2, 3, 4), "a rotation about the cell centre fixes every shell"
    off_centre = RegionPartition((LevelCuts(Level.radial((0, 1), (1.0, 1.8)), (0.9, 1.1), Bounded(0.0), Unbounded()),), box)
    with pytest.raises(ValueError, match="centre"):
        off_centre.permutation(quarter_turn)  # the box is fixed, the centre (1, 1.8) is not
    eighth_turn = RigidMotion.rotation(plane=((1.0, 0.0), (0.0, 1.0)), angle=np.pi / 4).seated_at((1.8, 1.8))
    with pytest.raises(ValueError, match="box"):
        pin.permutation(eighth_turn)  # a radial level alone is fixed, the box is not
    mixed = RegionPartition(
        (
            LevelCuts(Level.axis(0), (1.0,), Bounded(0.0), Bounded(2.0)),
            LevelCuts(Level.axis(1), (1.5,), Bounded(0.0), Bounded(3.0)),
        ),
        Box((0.0, 0.0), (2.0, 3.0)),
    )
    with pytest.raises(ValueError, match="swaps the exterior codes"):
        mixed.permutation(RigidMotion.reflection(normal=(1.0, 0.0), offset=1.0))  # x folds, y does not

    # The product: the permutation follows the point, on a 2 x 3 product under the y mirror (the C order of both bodies);
    # the y factor is unbounded, so the mirror swaps no exterior code (with both bounded it would swap the y codes and not the x codes).
    product = RegionPartition(
        (
            LevelCuts(Level.axis(0), (1.0,), Bounded(0.0), Bounded(2.0)),
            LevelCuts(Level.axis(1), (1.0, 2.0), Unbounded(), Unbounded()),
        ),
        Box((0.0, 0.0), (2.0, 3.0)),
    )
    fold_y = RigidMotion.reflection(normal=(0.0, 1.0), offset=1.5)  # y -> 3 - y
    tau = product.permutation(fold_y)
    assert sorted(tau) == list(range(product.count + 2))
    sample = np.array([[0.5, 0.5], [0.5, 1.5], [0.5, 2.5], [1.5, 0.5], [1.5, 1.5], [1.5, 2.5], [-1.0, 1.0], [3.0, 1.0], [0.5, -2.0], [0.5, 5.0]])
    before = product.locate(sample)
    after = product.locate(fold_y.on_points(sample))
    assert after.tolist() == [tau[int(r)] for r in before], "perm[locate(x)] == locate(g x), the multi-factor layout"
    assert tau[:6] == (2, 1, 0, 5, 4, 3) and tau[6:] == (6, 7), "the fold of the second factor only"

    part = ConcentricPartition(Chart(CoordSystem.CARTESIAN), (0.0, 1.0, 3.0, 4.0))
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
            agreeing += int(np.array_equal(mirrored, np.array([sigma[int(e)] for e in entered])))
            moved += int(not np.array_equal(mirrored, entered))
    assert agreeing == 8
    assert moved > 0, "the identity permutation would not agree on every line"


@pytest.mark.rests_on(_C)
def test_g4f_the_partition_owns_a_closed_box() -> None:
    """The box is closed; an axis factor's bounded end is the box's edge; an unbounded end is legal in a box.

    ``(-1e-17) % 3.6`` is 3.6 (a periodic wrap of a point just below 0 lands on the upper edge), and it is in the box.
    Two factors on one axis, and a negative cut or end of a distance, are refused.
    Reddened by: an open box (the wrapped point reads outside).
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
    with pytest.raises(ValueError):
        RegionPartition((LevelCuts(Level.axis(0), (1.0,), Bounded(0.5), Bounded(3.6)),), box)
    with pytest.raises(ValueError):
        RegionPartition((LevelCuts(Level.axis(0), (1.0,), Bounded(0.0), Bounded(3.0)),), box)
    unbounded = RegionPartition((LevelCuts(Level.axis(0), (1.0,), Unbounded(), Unbounded()),), box)
    assert unbounded.locate(np.array([[5.0], [-5.0]])).tolist() == [1, 0], "an unbounded end reads every point beyond the last cut"
    with pytest.raises(ValueError, match="same axis"):
        RegionPartition(
            (LevelCuts(Level.axis(0), (1.0,), Unbounded(), Unbounded()), LevelCuts(Level.axis(0), (2.0,), Unbounded(), Unbounded())),
            Box((0.0,), (3.6,)),
        )
    with pytest.raises(ValueError, match="never negative"):
        LevelCuts(Level.radial((0,), (0.0,)), (-1.0, 1.0), Unbounded(), Unbounded())
    with pytest.raises(ValueError, match="never negative"):
        LevelCuts(Level.radial((0,), (0.0,)), (1.0,), Bounded(-2.0), Unbounded())
    flush = RegionPartition((LevelCuts(Level.axis(0), (1.0,), Bounded(0.0), Bounded(3.6)),), box)
    assert flush.count == 2
