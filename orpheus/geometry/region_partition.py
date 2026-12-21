r"""The one partition form: a product of level cuts in a closed box.

A *level* is a real function on the points of a space :math:`\Sigma`: one coordinate of a point, or its Euclidean distance
from a centre in some of its coordinates. A *factor* (:class:`LevelCuts`) cuts one level at interior cut values into
intervals. A :class:`RegionPartition` is the product of its factors' intervals inside a :class:`Box`, in C order (the last
factor varies fastest). A per-axis partition and concentric shells about a centre are two uses of this one form, differing
in the level and in nothing else.

**The interval body.** :meth:`LevelCuts.interval_of` is the one place a value is placed among cuts. It reads
``searchsorted(cuts, v, side="left")``, so a value lying exactly on a cut belongs to the lower interval (an interface belongs
to the inner region). A *bounded* end of a factor has an exterior code: a value below the lower end reads ``below``, the
number :math:`n` of intervals, and a value above the upper end reads ``beyond``, :math:`n + 1`. An *unbounded* end has no
code: every value past the outermost cut reads the outermost interval. A non-finite value is in no interval and is refused.
A level has two ends and so two exterior codes; a product of factors has no two ends, and a :class:`RegionPartition` has
the one exterior code :attr:`RegionPartition.outside`, the number of regions, read wherever any factor reads one of its own.

**The box is closed** (:meth:`Box.contains` reads ``lower <= x <= upper``), because the periodic wrap of a point just below
zero, ``(-1e-17) % 3.6``, is exactly ``3.6``: an open box would refuse a point that a Monte Carlo flight produces.
Whether a point is in the domain at all is asked once, of the box; the exterior codes of a factor survive only at a bounded
end, where a one-dimensional partition ends or a hole begins.

This module imports nothing from the rest of ``geometry/``: a level holds no chart, no quotient and no pose, and a motion
reaches :meth:`RegionPartition.permutation` as an object with a ``linear`` and a ``translation`` (a rigid motion).
"""
from __future__ import annotations

import functools
import math
from dataclasses import dataclass
from fractions import Fraction
from typing import TYPE_CHECKING, Any

import numpy as np

from orpheus.values.content import ContentIdentity
from orpheus.values.scalars import canonical_reals

if TYPE_CHECKING:
    from orpheus.geometry.face import Face

__all__ = ["Bounded", "Box", "End", "Level", "LevelCuts", "RegionPartition", "Unbounded"]

_ATOL = 1.0e-12  # the tolerance at which a motion is said to map a cut, an end or a corner onto another


def _reals(values: object, what: str) -> tuple[float, ...]:
    """A tuple of finite floats (``-0.0`` folded to ``0.0``), or a ``ValueError`` naming ``what``."""
    try:
        array = canonical_reals(np.asarray(values, dtype=float), what)
    except (TypeError, ValueError) as error:
        raise ValueError(f"{what} must be a sequence of finite real numbers; got {values!r}") from error
    if array.ndim != 1 or not np.all(np.isfinite(array)):
        raise ValueError(f"{what} must be a one-dimensional sequence of finite real numbers; got {values!r}")
    return tuple(float(v) for v in array)


def _finite_points(points: object, dimension: int | None, what: str) -> np.ndarray:
    """Points ``(..., d)`` as a float array, refusing a wrong trailing dimension and any non-finite entry."""
    p = np.asarray(points, dtype=float)
    if p.ndim == 0 or (dimension is not None and p.shape[-1] != dimension):
        raise ValueError(f"{what} are points of {dimension} coordinate(s) on the last axis; got shape {p.shape}")
    if not np.all(np.isfinite(p)):
        raise ValueError("a non-finite value is in no interval")
    return p


@dataclass(frozen=True, eq=False)
class Box(ContentIdentity):  # concept: regions | role: component | kind: set
    r"""The closed box :math:`\prod_i [\ell_i, u_i]` that a partition covers.

    Attributes
    ----------
    lower, upper:
        The corners, of one length, with :math:`\ell_i < u_i` on every axis.
    """

    lower: tuple[float, ...]
    upper: tuple[float, ...]

    def __post_init__(self) -> None:
        lower, upper = _reals(self.lower, "the lower corner"), _reals(self.upper, "the upper corner")
        if len(lower) != len(upper) or len(lower) == 0:
            raise ValueError(f"the corners of a box have one nonzero length; got {len(lower)} and {len(upper)} coordinates")
        if not all(low < up for low, up in zip(lower, upper)):
            raise ValueError(f"a box has lower < upper on every axis; got {lower!r} and {upper!r}")
        object.__setattr__(self, "lower", lower)
        object.__setattr__(self, "upper", upper)

    @property
    def dimension(self) -> int:
        """The number of axes."""
        return len(self.lower)

    def contains(self, points: object) -> np.ndarray:
        """Whether each point ``(..., d)`` lies in the closed box (a boundary point does): ``lower <= x <= upper`` on every axis."""
        p = np.asarray(points, dtype=float)
        if p.ndim == 0 or p.shape[-1] != self.dimension:
            raise ValueError(f"points of a {self.dimension}-dimensional box have {self.dimension} coordinates on the last axis; got shape {p.shape}")
        return np.all((p >= np.asarray(self.lower)) & (p <= np.asarray(self.upper)), axis=-1)

    def contains_point(self, point: tuple[float, ...]) -> bool:
        """Whether one point, given as floats, lies in the closed box: the float spelling of :meth:`contains`."""
        for low, x, up in zip(self.lower, point, self.upper):
            if not low <= x <= up:
                return False
        return True

    def width(self, axis: int) -> Fraction:
        """The exact width of the box along ``axis``: the difference of the exact rationals of its two corners, which a
        double rounds when the lower corner is not zero (``0.4 - 0.1`` is ``0.30000000000000004``)."""
        if not 0 <= axis < self.dimension:
            raise ValueError(f"a {self.dimension}-dimensional box has no axis {axis}")
        return Fraction(self.upper[axis]) - Fraction(self.lower[axis])

    @property
    def centre(self) -> tuple[Fraction, ...]:
        """The exact centre of the box, :math:`(\\ell_i + u_i)/2` in rationals, which a double rounds (``(0.1 + 0.8)/2``)."""
        return tuple((Fraction(low) + Fraction(up)) / 2 for low, up in zip(self.lower, self.upper))

    def _squared_reach(self, axes: tuple[int, ...], centre: tuple[float, ...]) -> tuple[Fraction, Fraction]:
        """The least and the greatest squared distance from ``centre`` (in the coordinates ``axes``) that a point of the
        closed box reaches, exact: the corners and the centre read as their rationals."""
        near2, far2 = Fraction(0), Fraction(0)
        for a, c in zip(axes, centre):
            low, up, mid = Fraction(self.lower[a]), Fraction(self.upper[a]), Fraction(c)
            far2 += max(abs(low - mid), abs(up - mid)) ** 2
            near2 += 0 if low <= mid <= up else min(abs(low - mid), abs(up - mid)) ** 2
        return near2, far2

    def reaches_below(self, axes: tuple[int, ...], centre: tuple[float, ...], distance: float) -> bool:
        """Whether a point of the closed box lies strictly nearer than ``distance`` to ``centre`` (in the coordinates
        ``axes``), decided exactly: the corners, the centre and the distance read as their rationals, compared squared."""
        return self._squared_reach(axes, centre)[0] < Fraction(distance) ** 2

    def reaches_beyond(self, axes: tuple[int, ...], centre: tuple[float, ...], distance: float) -> bool:
        """Whether a point of the closed box lies strictly farther than ``distance`` from ``centre`` (in the coordinates
        ``axes``), decided exactly as :meth:`reaches_below`."""
        return self._squared_reach(axes, centre)[1] > Fraction(distance) ** 2

    def position(self, face: "Face") -> float:
        """The coordinate of a face of the box along its own axis: the lower corner's on a ``-1`` face, the upper's on a ``+1``.

        ``face`` is read for its ``axis`` and ``sign``; :class:`~orpheus.geometry.face.Face` is imported for the annotation
        only, so at run time this module still imports nothing from the rest of ``geometry/``. Raises ``ValueError`` when the face's axis is not an axis of the box.
        """
        axis, sign = face.axis, face.sign
        if not 0 <= axis < self.dimension:
            raise ValueError(f"a {self.dimension}-dimensional box has no face on axis {axis}")
        return self.lower[axis] if sign < 0 else self.upper[axis]


@dataclass(frozen=True, eq=False)
class Level(ContentIdentity):  # concept: regions | role: component | kind: set
    r"""A real function on the points of :math:`\Sigma`, the coordinate map of a factor: :meth:`axis` or :meth:`radial`.

    Build one with :meth:`axis` or :meth:`radial`; a level holds no chart, no quotient and no pose.

    Attributes
    ----------
    axes:
        The coordinates of :math:`\Sigma` it reads: one for an axis level, one or more for a radial one; distinct, nonnegative.
    centre:
        ``None`` for an axis level; for a radial level the point, one value per axis of ``axes``, the distance is taken from.
    """

    axes: tuple[int, ...]
    centre: tuple[float, ...] | None = None

    def __post_init__(self) -> None:
        axes = tuple(self.axes)
        if len(axes) == 0 or not all(isinstance(a, (int, np.integer)) and not isinstance(a, bool) and a >= 0 for a in axes):
            raise ValueError(f"a level reads nonnegative integer axes, at least one; got {self.axes!r}")
        if len(set(axes)) != len(axes):
            raise ValueError(f"the axes of a level are distinct; got {self.axes!r}")
        centre = None if self.centre is None else _reals(self.centre, "the centre")
        if centre is None and len(axes) != 1:
            raise ValueError(f"an axis level reads one axis; got {axes!r}")
        if centre is not None and len(centre) != len(axes):
            raise ValueError(f"the centre has one value per axis; got {len(centre)} values for the axes {axes!r}")
        object.__setattr__(self, "axes", tuple(int(a) for a in axes))
        object.__setattr__(self, "centre", centre)

    @classmethod
    def axis(cls, a: int) -> "Level":
        """The ``a``-th coordinate of a point."""
        return cls((a,))

    @classmethod
    def radial(cls, axes: tuple[int, ...], centre: tuple[float, ...]) -> "Level":
        """The Euclidean distance, in the coordinates ``axes``, from the point ``centre``."""
        return cls(tuple(axes), tuple(centre))

    @property
    def is_axis(self) -> bool:
        """Whether this level is one coordinate (and not a distance)."""
        return self.centre is None

    def values(self, points: object) -> np.ndarray:
        """The level at each point ``(..., d)``, shape ``(...)``."""
        p = np.asarray(points, dtype=float)
        if p.ndim == 0 or p.shape[-1] <= max(self.axes):
            raise ValueError(f"a level reading axes {self.axes!r} needs points with more coordinates on the last axis; got shape {p.shape}")
        if self.centre is None:
            return p[..., self.axes[0]]
        return np.sqrt(self._squared([p[..., a] for a in self.axes]))

    def _squared(self, coords: "list[Any] | tuple[Any, ...]") -> Any:
        """The squared distance from the centre of the coordinates ``coords`` (floats or arrays, one per axis): the one formula
        :meth:`values` and :meth:`value_at` share."""
        if self.centre is None:
            raise ValueError("an axis level reads one coordinate and has no centre, so it has no squared distance")
        total: Any = 0.0
        for x, c in zip(coords, self.centre, strict=True):
            offset = x - c
            total = total + offset * offset
        return total

    def value_at(self, point: tuple[float, ...]) -> float:
        """The level at one point given as floats: the float spelling of :meth:`values`."""
        if self.centre is None:
            return float(point[self.axes[0]])
        return math.sqrt(self._squared([point[a] for a in self.axes]))


@dataclass(frozen=True, eq=False)
class Bounded(ContentIdentity):  # concept: regions | role: component | kind: element
    """An end of a factor at a value: the level has an exterior code beyond it."""

    value: float

    def __post_init__(self) -> None:
        (value,) = _reals((self.value,), "a bounded end")
        object.__setattr__(self, "value", value)


@dataclass(frozen=True, eq=False)
class Unbounded(ContentIdentity):  # concept: regions | role: component | kind: element
    """An end of a factor that is no end: every value past the outermost cut reads the outermost interval, with no exterior code."""


End = Bounded | Unbounded


@dataclass(frozen=True, eq=False)
class LevelCuts(ContentIdentity):  # concept: regions | role: component | kind: set
    r"""One factor of a partition: a level cut at interior values into intervals, with two ends.

    There are ``len(cuts) + 1`` intervals. Interval ``j`` is the values above cut ``j - 1`` up to and including cut ``j``
    (inner-owns). A value past a *bounded* end reads an exterior code, :attr:`below` or :attr:`beyond`.
    A *hole* is a radial level whose lower end is ``Bounded(v)`` with ``v > 0``.

    Attributes
    ----------
    level:
        The coordinate map the cuts are values of.
    cuts:
        The interior cut values, strictly increasing, possibly none.
    lower, upper:
        The two ends; a bounded end lies strictly outside the cuts.
    """

    level: Level
    cuts: tuple[float, ...]
    lower: Bounded | Unbounded
    upper: Bounded | Unbounded

    def __post_init__(self) -> None:
        if not isinstance(self.level, Level):
            raise ValueError(f"the level of a factor is a Level; got {type(self.level).__name__}")
        for end in (self.lower, self.upper):
            if not isinstance(end, (Bounded, Unbounded)):
                raise ValueError(f"an end is Bounded or Unbounded; got {type(end).__name__}")
        cuts = _reals(self.cuts, "the cuts")
        if self.level.centre is not None:
            if isinstance(self.lower, Unbounded):
                raise ValueError(
                    "a radial level is a distance, never negative, so its lower end Unbounded() reads as Bounded(0.0) "
                    "everywhere: one factor, two spellings; spell it Bounded(0.0)"
                )
            ends = [e.value for e in (self.lower, self.upper) if isinstance(e, Bounded)]
            if any(v < 0.0 for v in (*cuts, *ends)):
                raise ValueError(f"a radial level is a distance, never negative; got the cuts {cuts!r} and the bounded ends {ends!r}")
        if any(b <= a for a, b in zip(cuts, cuts[1:])):
            raise ValueError(f"the cuts increase strictly; got {cuts!r}")
        if isinstance(self.lower, Bounded) and len(cuts) > 0 and not self.lower.value < cuts[0]:
            raise ValueError(f"a bounded lower end lies strictly below the cuts; got {self.lower.value!r} and {cuts!r}")
        if isinstance(self.upper, Bounded) and len(cuts) > 0 and not self.upper.value > cuts[-1]:
            raise ValueError(f"a bounded upper end lies strictly above the cuts; got {self.upper.value!r} and {cuts!r}")
        if isinstance(self.lower, Bounded) and isinstance(self.upper, Bounded) and not self.lower.value < self.upper.value:
            raise ValueError(f"the lower end lies below the upper end; got {self.lower.value!r} and {self.upper.value!r}")
        object.__setattr__(self, "cuts", cuts)

    @property
    def count(self) -> int:
        """The number of intervals, ``len(cuts) + 1``."""
        return len(self.cuts) + 1

    @property
    def below(self) -> int:
        """The code of a value below a bounded lower end: the number of intervals."""
        return self.count

    @property
    def beyond(self) -> int:
        """The code of a value above a bounded upper end: the number of intervals plus one."""
        return self.count + 1

    @property
    def breakpoints(self) -> tuple[float, ...]:
        """``(lower, *cuts, upper)``, defined when both ends are bounded."""
        if not (isinstance(self.lower, Bounded) and isinstance(self.upper, Bounded)):
            raise ValueError("breakpoints are defined only when both ends are bounded")
        return (self.lower.value, *self.cuts, self.upper.value)

    @functools.cached_property
    def _cut_array(self) -> np.ndarray:
        """The cuts as a read-only array, built once."""
        cuts = np.asarray(self.cuts, dtype=float)
        cuts.flags.writeable = False
        return cuts

    def _search(self, values: Any) -> Any:
        """The one search of the cuts, shared by :meth:`interval_of` and :meth:`interval_at`: ``searchsorted(cuts, v, side="left")``."""
        return self._cut_array.searchsorted(values, side="left")

    def interval_at(self, value: float) -> int:
        """The interval of one value given as a float, with the rule at the ends in its float spelling (a comparison).

        It reads what :meth:`interval_of` reads on the same value and shares its search, at about a seventh of the cost on one float
        (``[M]`` 0.71 against 5.2 microseconds, min of 15 repeats, a radial level of two cuts with a bounded lower end).
        """
        if not math.isfinite(value):
            raise ValueError("a non-finite value is in no interval")
        if isinstance(self.lower, Bounded) and value < self.lower.value:
            return self.below
        if isinstance(self.upper, Bounded) and value > self.upper.value:
            return self.beyond
        return int(self._search(value))

    def interval_of(self, values: object) -> np.ndarray:
        """The interval (an integer, or an exterior code at a bounded end) of each value; the one interval body.

        ``searchsorted(cuts, v, side="left")``: a value on a cut belongs to the lower interval. A non-finite value raises.
        """
        v = np.asarray(values, dtype=float)
        if not np.all(np.isfinite(v)):
            raise ValueError("a non-finite value is in no interval")
        k = self._search(v)
        if isinstance(self.lower, Bounded):
            k = np.where(v < self.lower.value, self.below, k)
        if isinstance(self.upper, Bounded):
            k = np.where(v > self.upper.value, self.beyond, k)
        return k


@dataclass(frozen=True, eq=False)
class RegionPartition(ContentIdentity):  # concept: regions | role: head | kind: set
    r"""A finite cover of a box by regions: the product of the factors' intervals, in C order.

    For interval indices :math:`(k_1, \dots, k_m)` of factors with :math:`(n_1, \dots, n_m)` intervals the region is the
    row-major flat index (the last factor varies fastest), so a :math:`2 \times 3` product puts :math:`(1, 2)` at
    :math:`1 \cdot 3 + 2 = 5` of :attr:`count` = 6 regions. **The partition owns its box**: the bounded end of an axis
    factor is the box's edge on that axis; an unbounded end is legal and reads every point past the last cut as the last
    interval. A point outside, where any factor reads one of its exterior codes, is in the one class :attr:`outside`.

    Attributes
    ----------
    factors:
        The level cuts, at least one.
    box:
        The closed box the partition covers.
    """

    factors: tuple[LevelCuts, ...]
    box: Box

    def __post_init__(self) -> None:
        factors = tuple(self.factors)
        if len(factors) == 0 or not all(isinstance(f, LevelCuts) for f in factors):
            raise ValueError("a partition has at least one factor, each a LevelCuts")
        if not isinstance(self.box, Box):
            raise ValueError(f"the box of a partition is a Box; got {type(self.box).__name__}")
        read = [f.level.axes[0] for f in factors if f.level.is_axis]
        if len(set(read)) != len(read):
            raise ValueError(f"two factors read the same axis, and their product holds empty regions; got the axes {read!r}")
        shells = [tuple(sorted(zip(f.level.axes, f.level.centre))) for f in factors if f.level.centre is not None]
        if len(set(shells)) != len(shells):
            raise ValueError(f"two factors read the same distance, and their product holds empty regions; got (axis, centre) {shells!r}")
        # A product of factors that share an axis may still hold an empty cell (two disjoint pins: no point lies in both
        # rings), and the material on it is read by nobody. Two pins share an axis legally, so it is declared, not refused.
        # No factory builds one; deciding it needs the emptiness of an intersection of rings and slabs in a box, exactly.
        # SCOPE-BOUNDARY[empty-product-cell] machinery: the regions as the non-empty cells of the product, decided exactly;
        # ruling: the orchestrator, 2026-12-17, .claude/plans/ontology_w6_spec.md section 6.8;
        # revisit: #821, the first domain posed on a partition of two factors that share an axis.
        for f in factors:
            if max(f.level.axes) >= self.box.dimension:
                raise ValueError(f"a level reads the axes {f.level.axes!r}, beyond the {self.box.dimension} axes of the box")
            if f.level.centre is not None and len(f.level.axes) == 1:
                (a,), (c,) = f.level.axes, f.level.centre
                if not self.box.lower[a] < c < self.box.upper[a]:
                    raise ValueError(
                        f"a radial level over the one axis {a} about {c!r}, which is not strictly inside the box side "
                        f"({self.box.lower[a]!r}, {self.box.upper[a]!r}), is monotone on the box: it is the axis level, a second "
                        f"spelling of one partition; spell it LevelCuts(Level.axis({a}), ...) with the box edges as its ends"
                    )
            if f.level.centre is not None:
                self._refuse_an_empty_ring(f, f.level.centre)
            if f.level.is_axis:
                (a,) = f.level.axes
                if any(not self.box.lower[a] < c < self.box.upper[a] for c in f.cuts):
                    raise ValueError(f"a cut of the factor on axis {a} lies outside the open box side "
                                     f"({self.box.lower[a]!r}, {self.box.upper[a]!r}), and it bounds an empty region; got {f.cuts!r}")
                if isinstance(f.lower, Bounded) and f.lower.value != self.box.lower[a]:
                    raise ValueError(f"the lower end {f.lower.value!r} of the factor on axis {a} is not the box edge {self.box.lower[a]!r}")
                if isinstance(f.upper, Bounded) and f.upper.value != self.box.upper[a]:
                    raise ValueError(f"the upper end {f.upper.value!r} of the factor on axis {a} is not the box edge {self.box.upper[a]!r}")
        object.__setattr__(self, "factors", factors)

    def coarsest_under(self, colouring: "tuple[int, ...]") -> "tuple[RegionPartition, tuple[int, ...]]":
        """The coarsest product partition on which ``colouring`` (one label per region, in C order) is constant on each region, with the labels it carries.

        A cut of a factor is kept only where the labels on its two sides differ on some slice of the other factors; the result is unique, because the removal of a cut
        that no slice sees does not change which other cuts are seen. A colouring of one label is the partition with no cut.
        """
        m = np.asarray(colouring).reshape(self.shape)
        factors = list(self.factors)
        for i, f in enumerate(self.factors):
            keep = [j for j in range(len(f.cuts)) if not np.array_equal(np.take(m, j, axis=i), np.take(m, j + 1, axis=i))]
            blocks = np.split(m, [j + 1 for j in keep], axis=i)
            m = np.concatenate([np.take(b, [0], axis=i) for b in blocks], axis=i)
            factors[i] = LevelCuts(f.level, tuple(f.cuts[j] for j in keep), f.lower, f.upper)
        return RegionPartition(tuple(factors), self.box), tuple(int(x) for x in m.ravel())

    def _refuse_an_empty_ring(self, factor: LevelCuts, centre: tuple[float, ...]) -> None:
        r"""Refuse a radial factor with an interval that holds no point of the box: one law for its cuts and its ends.

        Every interval of the factor, from its lower end through its cuts to its upper end (``Unbounded()`` read as
        infinity), meets the open range :math:`(d_{\min}, d_{\max})` of the distances from the centre to the box in
        positive length, that is :math:`a < d_{\max}` and :math:`b > d_{\min}` for the interval :math:`(a, b]` (the
        partition is inner-owns); decided exactly by :meth:`Box.reaches_beyond` and :meth:`Box.reaches_below`. It refuses a
        cut the box does not cross (the ring on one side of it is empty) and an end that leaves the whole box out (an upper
        end at or below :math:`d_{\min}`, a lower end at or beyond :math:`d_{\max}`)."""
        axes = factor.level.axes
        lower = factor.lower.value if isinstance(factor.lower, Bounded) else 0.0
        upper = factor.upper.value if isinstance(factor.upper, Bounded) else None
        for a, b in zip((lower, *factor.cuts), (*factor.cuts, upper)):
            if self.box.reaches_beyond(axes, centre, a) and (b is None or self.box.reaches_below(axes, centre, b)):
                continue
            near2, far2 = self.box._squared_reach(axes, centre)
            span = f"from {a!r} outward" if b is None else f"from {a!r} to {b!r}"
            raise ValueError(
                f"the ring {span} about the centre {centre!r} (over the axes {axes!r}) holds no point of the box "
                f"{self.box.lower!r} to {self.box.upper!r}, whose distances from the centre run from {math.sqrt(near2)!r} to "
                f"{math.sqrt(far2)!r}: an empty region; every interval of a radial factor, between its cuts and its ends, "
                f"meets that range in positive length"
            )

    @property
    def count(self) -> int:
        """The number of regions, the product of the factors' interval counts."""
        return math.prod(f.count for f in self.factors)

    @property
    def shape(self) -> tuple[int, ...]:
        """The interval counts of the factors, in C order."""
        return tuple(f.count for f in self.factors)

    def _flat(self, intervals: "list[Any] | tuple[Any, ...]") -> Any:
        """The region of the interval indices, one integer or one integer array per factor: the one row-major layout, shared by
        :meth:`locate`, :meth:`locate_point` and :meth:`permutation`."""
        flat: Any = 0
        for f, k in zip(self.factors, intervals):
            flat = flat * f.count + k
        return flat

    @classmethod
    def shells(cls, axes: tuple[int, ...], centre: tuple[float, ...], cuts: tuple[float, ...], box: Box) -> "RegionPartition":
        """Concentric shells: one radial factor about ``centre`` in the coordinates ``axes``, cut at ``cuts``, in ``box``.

        The lower end is ``Bounded(0.0)`` (a distance is never negative, so no value reads ``below``) and the upper end is
        ``Unbounded()``, so every point past the last cut, a corner of the box included, reads the outermost shell.
        """
        return cls((LevelCuts(Level.radial(axes, centre), cuts, Bounded(0.0), Unbounded()),), box)

    @classmethod
    def of_edges(cls, edges: object) -> "RegionPartition":
        r"""The cells of a box cut at given edges: one axis factor per axis, in order, cut at the interior edges, its two ends the first and the last edge, and the box the product of the axes' extents.

        ``edges`` is a sequence of one-dimensional arrays, one per axis, each of at least two finite values, strictly increasing. This is the one place that spells "the cells of a
        box at these edges" (the mesh of a cell table, the upgrade of an old mesh, the one-axis domains of :class:`~orpheus.geometry.domain.Domain` and the test builders call it); it is the sibling of :meth:`shells`.
        A malformed argument is refused by name: no axis, an axis with fewer than two edges, a non-finite or non-increasing edge.
        """
        try:
            per_axis = tuple(edges)  # type: ignore[call-overload]
        except TypeError as error:
            raise ValueError(f"RegionPartition.of_edges: edges is a sequence of one array per axis; got {type(edges).__name__}") from error
        if len(per_axis) == 0:
            raise ValueError("RegionPartition.of_edges: a box has at least one axis; got no edges")
        factors = []
        for axis, given in enumerate(per_axis):
            first, *rest = _reals(given, f"RegionPartition.of_edges: the edges of axis {axis}")
            if not rest:
                raise ValueError(f"RegionPartition.of_edges: axis {axis} has at least two edges (a cell has two); got {given!r}")
            if any(b <= a for a, b in zip((first, *rest), rest)):
                raise ValueError(f"RegionPartition.of_edges: the edges of axis {axis} are strictly increasing; got {[first, *rest]}")
            *interior, last = rest
            factors.append(LevelCuts(Level.axis(axis), tuple(interior), Bounded(first), Bounded(last)))
        return cls(tuple(factors), Box(tuple(f.lower.value for f in factors), tuple(f.upper.value for f in factors)))  # type: ignore[union-attr]

    @property
    def outside(self) -> int:
        """The one exterior code of a product, ``count``: read where any factor reads one of its own exterior codes."""
        return self.count

    def locate(self, points: object) -> np.ndarray:
        """The region of each point ``(..., d)``, inner-owns; ``outside`` where any factor reads an exterior code.

        A non-finite point raises.
        """
        p = _finite_points(points, self.box.dimension, "points of the partition")
        exterior = np.zeros(p.shape[:-1], dtype=bool)
        intervals = []
        for f in self.factors:
            k = f.interval_of(f.level.values(p))
            intervals.append(k)
            exterior |= (k == f.below) | (k == f.beyond)
        return np.where(exterior, self.outside, self._flat(intervals))

    def locate_point(self, point: tuple[float, ...]) -> int:
        """The region of one point given as floats: the float spelling of :meth:`locate`, sharing its row-major index.

        ``outside`` where any factor reads an exterior code; a non-finite coordinate raises.
        """
        finite = len(point) == len(self.box.lower)
        for x in point:
            finite = finite and math.isfinite(x)
        if not finite:
            raise ValueError(f"a point of {self.box.dimension} finite coordinate(s) is located; a non-finite value is in no interval; got {point!r}")
        intervals = []
        for f in self.factors:
            k = f.interval_at(f.level.value_at(point))
            if k >= f.count:  # an exterior code: both lie past the last interval
                return self.outside
            intervals.append(k)
        return self._flat(intervals)

    def permutation(self, motion: Any) -> tuple[int, ...]:
        r"""The image of every region under a rigid motion of :math:`\Sigma` (an object with the matrix ``linear`` and the vector ``translation`` of :math:`x \mapsto Qx + t`), as one permutation of ``range(count)``.

        ``sigma[j]`` is the region that region ``j`` is carried onto, and ``outside`` is fixed, so ``locate(g x) = (sigma,
        count)[locate(x)]`` for every ``x`` on no cut that ``g`` reverses the sides of. On such a cut the law fails, because
        :meth:`locate` gives a cut to the interval below it on both sides of a reflection. A reflection that folds a partition
        bounded at both ends onto itself reverses its regions; a motion that carries one factor onto another carries its
        intervals with it. Raises ``ValueError`` unless the motion is rigid, maps the box onto itself, and carries every factor
        onto a factor of the same kind, with the cuts and the ends that go with it.
        """
        q = np.asarray(motion.linear, dtype=float)
        t = np.asarray(motion.translation, dtype=float)
        d = self.box.dimension
        if q.shape != (d, d) or t.shape != (d,):
            raise ValueError(f"a motion of the partition acts on R^{d}; got a linear part of shape {q.shape}")
        if not np.allclose(q @ q.T, np.eye(d), atol=_ATOL, rtol=0.0):
            raise ValueError("a rigid motion has an orthogonal linear part")
        self._require_box_fixed(q, t)
        images: list[np.ndarray] = []
        sources: list[int] = []
        for i, f in enumerate(self.factors):
            source, reverse = self._factor_image(i, q, t)
            n = f.count
            images.append(np.arange(n)[::-1] if reverse else np.arange(n))
            sources.append(source)
        per_factor = np.unravel_index(np.arange(self.count), self.shape)
        image = self._flat([m[per_factor[s]] for m, s in zip(images, sources)])
        return tuple(int(r) for r in image)

    def _require_box_fixed(self, q: np.ndarray, t: np.ndarray) -> None:
        lower, upper = np.asarray(self.box.lower), np.asarray(self.box.upper)
        scale = max(1.0, float(np.max(np.abs(np.concatenate([lower, upper])))))
        corners = np.array(np.meshgrid(*[(low, up) for low, up in zip(lower, upper)], indexing="ij")).reshape(self.box.dimension, -1).T
        for image in corners @ q.T + t:
            if not np.any(np.all(np.abs(corners - image) <= _ATOL * scale, axis=1)):
                raise ValueError(f"the motion does not map the box onto itself: the corner image {image.tolist()!r} is no corner")

    def _factor_image(self, index: int, q: np.ndarray, t: np.ndarray) -> tuple[int, bool]:
        """The factor the motion carries onto factor ``index``, and whether it reverses the intervals (a ``ValueError`` if none).

        A radial factor is the image of the radial factor whose axes the rows of its own axes read and whose centre goes to its
        centre: a distance is kept by the motion, so the cuts and the ends of the two are equal. An axis factor on axis ``a``
        is the image of the axis factor on the one axis ``b`` that row ``a`` of the linear part reads (with the sign ``s``): its
        cuts must be ``s * cuts_b + t_a`` and its ends of the kinds of the ends of that factor, swapped when ``s`` is negative.
        The source is unique because no two factors read the same level.
        """
        f = self.factors[index]
        if f.level.centre is not None:
            source = next((j for j, g in enumerate(self.factors) if _carries_distance(g.level, f.level, q, t)), None)
            if source is None:
                raise ValueError(f"the motion carries no radial level onto the one on the axes {f.level.axes!r} with the centre {f.level.centre!r}")
            g = self.factors[source]
            if (g.cuts, g.lower, g.upper) != (f.cuts, f.lower, f.upper):
                raise ValueError(f"the motion does not map the cuts {g.cuts!r} of one radial level onto the cuts {f.cuts!r} of another, with their ends")
            return source, False
        (a,) = f.level.axes
        b = int(np.argmax(np.abs(q[a])))
        sign = 1.0 if q[a, b] > 0.0 else -1.0
        row = np.zeros(q.shape[0])
        row[b] = sign
        if not np.allclose(q[a], row, atol=_ATOL, rtol=0.0):
            raise ValueError(f"the motion does not map one axis onto the axis {a}")
        source = next((j for j, g in enumerate(self.factors) if g.level.is_axis and g.level.axes == (b,)), None)
        if source is None:
            raise ValueError(f"the motion maps the axis {b}, which no factor reads, onto the axis {a}, which a factor reads")
        g = self.factors[source]
        cuts = np.asarray(f.cuts)
        carried = np.sort(sign * np.asarray(g.cuts) + t[a])
        scale = _ATOL * max(1.0, float(np.max(np.abs(cuts), initial=0.0)))
        if carried.shape != cuts.shape or not np.allclose(carried, cuts, atol=scale, rtol=0.0):
            raise ValueError(f"the motion does not map the cuts {g.cuts!r} of the axis {b} onto the cuts {f.cuts!r} of the axis {a}")
        reverse = sign < 0.0
        # The value of a bounded end needs no check: an axis factor's bounded end is the box edge (a constructor invariant of
        # the partition) and the motion maps the box onto itself, so it maps an edge onto an edge.
        for end_to, end_from in ((f.lower, g.upper), (f.upper, g.lower)) if reverse else ((f.lower, g.lower), (f.upper, g.upper)):
            if type(end_from) is not type(end_to):
                raise ValueError(f"the motion swaps a bounded end of the axis {a} with an unbounded one")
        return source, reverse


def _carries_distance(source: Level, image: Level, q: np.ndarray, t: np.ndarray) -> bool:
    """Whether ``image(Qx + t) == source(x)`` for two radial levels: the rows of the image's axes read the source's axes alone, and centre goes to centre."""
    if source.centre is None or image.centre is None or len(source.axes) != len(image.axes):
        return False
    rows, read = list(image.axes), list(source.axes)
    unread = [i for i in range(q.shape[0]) if i not in read]
    if np.any(np.abs(q[np.ix_(rows, unread)]) > _ATOL):
        return False
    return np.allclose(q[np.ix_(rows, read)] @ np.asarray(source.centre) + t[rows], np.asarray(image.centre), atol=_ATOL, rtol=0.0)
