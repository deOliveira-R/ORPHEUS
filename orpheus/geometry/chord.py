r"""Lines through a concentric partition: chords, crossings and point location.

A 1-D geometry partitions space by the level sets :math:`c = r_k` of its
spatial orbit space's coordinate (:class:`~orpheus.geometry.manifold.Quotient` with a one-dimensional
section): planes
:math:`x = r_k` on a slab, cylinders and spheres about the axis or centre.
A line meets that partition along its **chord**.

**The chord is solved once, in the orbit space** (:meth:`ConcentricPartition.image`).
Where the group acts as :math:`O(d)` on the kept space (the
cylinder, the sphere), the line's image is a straight line at impact
parameter :math:`b`,

.. math::

    c(t)^2 = b^2 + \bigl(|P\Omega|\,(t - t^*)\bigr)^2,

so the line crosses :math:`c = r_k` iff :math:`b < r_k` (a tangency,
:math:`b = r_k`, is not a crossing; a solid body's :math:`r_0 = 0` is the
singular stratum, never crossed), at :math:`t = t^* \pm h_k / |P\Omega|`
with the half-chord :math:`h_k = \sqrt{(r_k - b)(r_k + b)}`. Every 3-D
length is the orbit-space length over :math:`|P\Omega|`: one factor for
the orbit spaces (1 on the sphere, :math:`\sin\theta` on the cylinder). Where the
group fixes the kept space (the slab) the image is affine,
:math:`c(t) = c_{\rm foot} + \Omega_x t`, crossing :math:`x = r_k` at
:math:`t_k = (r_k - c_{\rm foot})/\Omega_x`.

**A segment's region comes from the crossing order** (the user's ruling,
2026-10-05; :eq:`geometry-crossing-order`): crossing :math:`c = r_k` with
the coordinate decreasing enters region :math:`k - 1`, increasing enters
region :math:`k`. :attr:`Crossings.region_entered` is the one home of that
rule, and the chord's slots are the stretches between consecutive
crossings, so no point on a chord is ever located.

**Codes are out of range** (ruled 2026-10-05). The regions are
:math:`0, \dots, n - 1`; the inner exterior (a hollow body's cavity, the
slab's side below :math:`r_0`) is :math:`n` and the outer exterior
:math:`n + 1`, so indexing a per-region table with an exterior raises
instead of reading a material. A line lying in a surface carries that
breakpoint's index in :attr:`Chord.interface`, and :math:`n + 1`, out of
range for the breakpoints, where it lies in none.

**Lengths are computed without cancellation.** A half-chord as
:math:`\sqrt{(r - b)(r + b)}`; a shell's segment as
:math:`(r_{k+1} - r_k)(r_{k+1} + r_k)/(h_{k+1} + h_k)`, never as a
difference of half-chords or of crossing parameters; :math:`|P\Omega|`
with scaling.

**Point location (ruled 2026-10-05).** A bare orbit coordinate is located
inner-owns on the closed domain :math:`[r_0, r_n]`: region :math:`j` is
:math:`(r_j, r_{j+1}]`, region 0 is :math:`[r_0, r_1]`.

The design and its rulings: ``.claude/plans/characteristic_reference_architecture.md``.
"""

from __future__ import annotations

from dataclasses import dataclass, field, fields, replace
from functools import cached_property
from typing import assert_never

import numpy as np

from orpheus.geometry.colouring import coordinates_agree
from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.line import Line
from orpheus.geometry.manifold import ORIENTED_LINES, FlatQuotient, LineQuotient, RealSpace
from orpheus.geometry.region_partition import Bounded, Level, LevelCuts
from orpheus.geometry.domain import orbit_space_of
from orpheus.geometry.symmetry import scaled_norm
from orpheus.geometry.transformation import RigidMotion
from orpheus.values.content import ContentIdentity
from orpheus.values.scalars import canonical_reals


__all__ = ["AxialImage", "Chord", "ConcentricPartition", "Crossings", "RadialImage", "Rays", "Transits", "half_chord", "region_half_lengths"]


def half_chord(
    radius: np.ndarray | float, level: np.ndarray | float, level_half_chord: np.ndarray | float
) -> np.ndarray:
    r"""The half-chord :math:`\sqrt{r^2 - b^2}` of a line at radius ``radius``, from its level: :math:`\sqrt{(r - r_*)(r + r_*) + y_*^2}`.

    Exact at :math:`r = r_*`, and free of the cancellation :math:`r - b` at
    every radius at or above it; 0 where the square is not positive (the
    line does not cross). Broadcast over the three arguments, scalars
    included. The one spelling of a half-chord: the chord's crossings
    (:meth:`RadialImage.half_chord_at`) read it, and so does every reference
    that forms a half-chord without minting a line.
    """
    square = (radius - level) * (radius + level) + level_half_chord * level_half_chord
    return np.sqrt(np.where(square > 0.0, square, 0.0))


@dataclass(frozen=True, eq=False)
class RadialImage:  # concept: locate | role: component | kind: morphism
    r"""A line's image where the group acts as :math:`O(d)` on the kept space.

    The image is a straight line in the kept space at impact parameter
    :math:`b`; with :math:`s` the signed position along it measured from the
    closest point,

    .. math::

        c(t)^2 = b^2 + s(t)^2, \qquad s(t) = s_0 + |P\Omega|\,(t - t_0),

    where :math:`t_0` is the parameter origin and :math:`s_0` the position
    there. The closest approach is :math:`t^* = t_0 - s_0/|P\Omega|`. Held in
    this form, every parameter the chord needs is
    :math:`t_0 + (\pm h - s_0)/|P\Omega|`: a finite numerator over one
    division, which overflows to a correctly signed infinity at a subnormal
    :math:`|P\Omega|` and never forms :math:`\infty - \infty`.

    Attributes
    ----------
    impact_parameter:
        :math:`b \ge 0`, ``(...,)``.
    origin_position:
        :math:`s_0`, ``(...,)``.
    speed:
        :math:`|P\Omega|`, ``(...,)``.
    parameter_origin:
        :math:`t_0`, ``(...,)``.
    level, level_half_chord:
        A radius :math:`r_*` and the line's exact half-chord there,
        :math:`y_* = \sqrt{r_*^2 - b^2}`, ``(...,)``: every half-chord is
        formed from them (:func:`half_chord`). :meth:`ConcentricPartition.image` sets
        :math:`r_* = b` and :math:`y_* = 0`, the half-chord formed from
        :math:`b` itself. A line's :math:`b` is known to an ulp (the line
        stores its moment), so near a tangency, where :math:`y` is below
        :math:`\sqrt{2r\,\epsilon(r)}`, it rounds the half-chord away; a
        caller that knows the exact pair passes it (:meth:`at_level`, through
        :meth:`~orpheus.geometry.chord.ConcentricPartition.chord`), and the
        chord is formed without the cancellation :math:`r - b` (#590).
    """

    impact_parameter: np.ndarray
    origin_position: np.ndarray
    speed: np.ndarray
    parameter_origin: np.ndarray
    level: np.ndarray
    level_half_chord: np.ndarray

    def at_level(self, radius: np.ndarray, half_chord: np.ndarray) -> "RadialImage":
        r"""The same image with its half-chords formed from the exact pair :math:`(r_*, y_*)`, each ``(...,)``.

        The pair and the line's current level describe one line, so they are
        held to agree: :math:`|r_*^2 - y_*^2 - (r_{\rm c}^2 - y_{\rm c}^2)|`
        at most :data:`COORDINATE_AGREEMENT_ULPS` ulp of the larger of :math:`r_*^2`
        and :math:`r_{\rm c}^2`, with :math:`(r_{\rm c}, y_{\rm c})` the
        current level, the squares compared because recomputing :math:`b`
        from a pair amplifies its rounding by :math:`r_*/b`. The default level
        is :math:`(b, 0)`, so a first level is held to the line's own
        :math:`b`; a pair formed from the current level (:meth:`half_chord_at`,
        a point advanced along the line) is held to that level, the scale its
        rounding was made on. `[M]` 2026-10-08: at most 8 ulp over about
        400 000 lines of the characteristic reference's line and point rules
        (spheres and cylinders, solid and hollow).  Held to
        :math:`b` instead, a point rule's line levelled at its point and
        re-levelled at an inner crossing disagreed by 75 to 100 ulp of the
        inner radius's square, the disagreement the point's level already
        carried at its own scale.
        """
        radius, half_chord = np.asarray(radius, dtype=float), np.asarray(half_chord, dtype=float)
        if not (np.all(np.isfinite(half_chord)) and np.all(half_chord >= 0.0) and np.all(radius >= 0.0)):
            raise ValueError("a level is a non-negative radius with a non-negative, finite half-chord there")
        radius = np.broadcast_to(radius, self.impact_parameter.shape).copy()
        half_chord = np.broadcast_to(half_chord, self.impact_parameter.shape).copy()
        current = (self.level - self.level_half_chord) * (self.level + self.level_half_chord)          # b^2, as the level holds it
        scale = np.maximum(radius * radius, self.level * self.level)
        if not np.all(coordinates_agree((radius - half_chord) * (radius + half_chord), current, scale=scale)):
            raise ValueError("a line's level disagrees with its impact parameter: r*^2 - y*^2 is not b^2")
        return replace(self, level=radius, level_half_chord=half_chord)

    def half_chord_at(self, radius: np.ndarray) -> np.ndarray:
        r"""The half-chord :math:`h = \sqrt{r^2 - b^2}` at radii ``radius`` ``(m,)`` or ``(..., m)``, ``(..., m)``; 0 where uncrossed.

        Formed as :math:`\sqrt{(r - r_*)(r + r_*) + y_*^2}` from the
        :attr:`level`: exact at :math:`r_*`, and free of the cancellation
        :math:`r - b` at every radius the line crosses at or above it. A
        radius is crossed where the square is positive and the line is not
        parallel.
        """
        h = half_chord(np.asarray(radius, dtype=float), self.level[..., None], self.level_half_chord[..., None])
        return np.where(~self.parallel[..., None], h, 0.0)

    def parameters_at(self, radius: np.ndarray, side: np.ndarray) -> np.ndarray:
        r"""The parameters at which the lines reach the radii ``radius``, on the ``side`` (:math:`\pm 1`, 0 at the closest approach) of the closest approach, ``(..., m)``."""
        return self.parameter_at(np.asarray(side, dtype=float) * self.half_chord_at(radius))

    @property
    def parallel(self) -> np.ndarray:
        """Where the line keeps one orbit coordinate (:math:`|P\\Omega| = 0`)."""
        return self.speed == 0.0

    @property
    def coordinate_of_parallel(self) -> np.ndarray:
        r"""The orbit coordinate a parallel line keeps, :math:`b`, ``(...,)``."""
        return self.impact_parameter

    @property
    def closest_approach(self) -> np.ndarray:
        r""":math:`t^* = t_0 - s_0/|P\Omega|`, ``(...,)``; :math:`t_0` on a parallel line."""
        return self.parameter_at(np.zeros_like(self.impact_parameter)[..., None])[..., 0]

    def parameter_at(self, position: np.ndarray) -> np.ndarray:
        r"""The parameters where the image is at signed positions ``position`` ``(..., m)``: :math:`t_0 + (s - s_0)/|P\Omega|`."""
        safe = np.where(self.parallel, 1.0, self.speed)[..., None]
        with np.errstate(over="ignore"):                   # a subnormal |P Omega|: a truly far parameter
            offset = (np.asarray(position, dtype=float) - self.origin_position[..., None]) / safe
        return self.parameter_origin[..., None] + np.where(self.parallel[..., None], 0.0, offset)

    def orbit_coordinate_at(self, t: np.ndarray) -> np.ndarray:
        r"""The orbit coordinate at parameters ``t`` ``(..., q)``: :math:`\sqrt{b^2 + s(t)^2}`, ``(..., q)``.

        Formed from the :attr:`level` as :math:`\sqrt{r_*^2 + (s - y_*)(s + y_*)}`
        (:func:`half_chord` with the roles of radius and position exchanged:
        :math:`b` and :math:`s` are the legs over :math:`c`), so it is exactly
        :math:`r_*` where the line is at its level, :math:`s = \pm y_*`, and
        a point read back on its own line stays on its own surface (#578:
        :math:`\sqrt{b^2 + s^2}` with :math:`b` rounded rose above the outer
        radius at the point in about one direction in ten, 2123 to 2165 of
        20 001 by how the position was formed).
        """
        position = self.origin_position[..., None] + self.speed[..., None] * (
            np.asarray(t, dtype=float) - self.parameter_origin[..., None]
        )
        return half_chord(position, self.level_half_chord[..., None], self.level[..., None])

    def shifted(self, shift: np.ndarray) -> "RadialImage":
        """The same image with every parameter increased by ``shift`` ``(...,)``."""
        return replace(self, parameter_origin=self.parameter_origin + shift)


@dataclass(frozen=True, eq=False)
class AxialImage:  # concept: locate | role: component | kind: morphism
    r"""A line's image where the group fixes the kept space: :math:`c(t) = c_0 + \dot c\,(t - t_0)`.

    Attributes
    ----------
    foot_coordinate:
        :math:`c_0`, the coordinate at the parameter origin, ``(...,)``.
    rate:
        :math:`\dot c = \Omega_x`, signed, ``(...,)``.
    parameter_origin:
        :math:`t_0`, 0 on the canonical line, ``(...,)``. A shift moves it and
        never the coordinate, as on :class:`RadialImage`, so a parameter read
        on the shifted image is the canonical one plus the shift, rounded in
        the same order as the chord's crossings (#578: shifting the coordinate
        instead put a point on a face one rounding off its crossing in 1306
        of 8000 directions).
    """

    foot_coordinate: np.ndarray
    rate: np.ndarray
    parameter_origin: np.ndarray | float = 0.0

    @property
    def speed(self) -> np.ndarray:
        r""":math:`|P\Omega| = |\dot c|`."""
        return np.abs(self.rate)

    @property
    def parallel(self) -> np.ndarray:
        """Where the line keeps one orbit coordinate (:math:`\\dot c = 0`)."""
        return self.rate == 0.0

    @property
    def coordinate_of_parallel(self) -> np.ndarray:
        r"""The orbit coordinate a parallel line keeps, :math:`c_0`, ``(...,)``."""
        return self.foot_coordinate

    def orbit_coordinate_at(self, t: np.ndarray) -> np.ndarray:
        r"""The orbit coordinate at parameters ``t`` ``(..., q)``, ``(..., q)``."""
        origin = np.asarray(self.parameter_origin, dtype=float)
        return self.foot_coordinate[..., None] + self.rate[..., None] * (np.asarray(t, dtype=float) - origin[..., None])

    def parameters_at(self, coordinate: np.ndarray, side: np.ndarray | None = None) -> np.ndarray:
        r"""The parameters at which the lines reach the orbit coordinates ``coordinate`` ``(m,)`` or ``(..., m)``: :math:`t_0 + (c - c_0)/\dot c`.

        A line meets each level once, so ``side`` is not read; a parallel
        line is given the rate 1 (it meets no level, and its crossings are
        absent).
        """
        rate = np.where(self.parallel, 1.0, self.rate)
        origin = np.asarray(self.parameter_origin, dtype=float)
        return origin[..., None] + (np.asarray(coordinate, dtype=float) - self.foot_coordinate[..., None]) / rate[..., None]

    def shifted(self, shift: np.ndarray) -> "AxialImage":
        """The same image with every parameter increased by ``shift`` ``(...,)``."""
        return replace(self, parameter_origin=np.asarray(self.parameter_origin, dtype=float) + shift)


@dataclass(frozen=True, eq=False)
class ConcentricPartition(ContentIdentity):  # concept: locate | role: component | kind: set
    r"""The level sets :math:`c = r_0 < r_1 < \dots < r_n` of a spatial orbit space's coordinate, posed in space.

    **Identity is content** (:class:`~orpheus.values.content.ContentIdentity`): the orbit space, the level cut and the
    pose.

    Attributes
    ----------
    quotient:
        The orbit space :math:`\mathbb{R}^3/G` whose one-dimensional orbit coordinate :math:`c` the level cut reads (the
        slab, the 1-D cylinder, the sphere: :func:`~orpheus.geometry.spatial_group.group_of` at section dimension 1).
    levels:
        The orbit coordinate cut at :math:`r_1 < \dots < r_{n-1}`, bounded at :math:`r_0` and :math:`r_n` (one
        :class:`~orpheus.geometry.region_partition.LevelCuts`, the one interval body); :math:`r_0 \ge 0` where the
        coordinate is a distance (a non-trivial Weyl group: :math:`r_0 = 0` is solid, the centre or axis a singular
        stratum, never a surface).  Built from the breakpoints by :meth:`of`.
    pose:
        The rigid motion carrying the canonical frame to space; the identity by default.
    """

    quotient: FlatQuotient
    levels: LevelCuts
    pose: RigidMotion = field(default_factory=lambda: RigidMotion.identity(3))

    def __post_init__(self) -> None:
        q = self.quotient
        if not (isinstance(q, FlatQuotient) and q.base == RealSpace(3) and q.section.dimension == 1):
            raise ValueError(
                f"a concentric partition cuts the one-dimensional orbit coordinate of a spatial orbit space of R^3; got "
                f"{getattr(q, 'name', q)!r}"
            )
        levels = self.levels
        if not (isinstance(levels, LevelCuts) and levels.level == Level.axis(0)
                and isinstance(levels.lower, Bounded) and isinstance(levels.upper, Bounded)):
            raise ValueError("a concentric partition's levels cut the orbit coordinate (axis 0) and are bounded at both ends")
        if self._distance and levels.lower.value < 0.0:
            raise ValueError(f"a cylinder's or sphere's breakpoints start at r_0 >= 0; got {levels.lower.value!r}")
        if self.pose.dimension != 3:
            raise ValueError(f"a partition is posed in R^3; the pose acts on R^{self.pose.dimension}")

    @classmethod
    def of(cls, coord: CoordSystem, breakpoints: "tuple[float, ...] | np.ndarray", pose: RigidMotion | None = None) -> "ConcentricPartition":
        r"""The partition of the coordinate system ``coord``'s orbit coordinate at ``breakpoints`` :math:`r_0 < \dots < r_n`.

        The one door: the coordinate word is posed once, as its orbit space at section dimension 1
        (:func:`~orpheus.geometry.domain.orbit_space_of`, the one door from a coordinate word to an orbit space), and the partition's identity is that orbit space, never the
        word.  The order and the finiteness are :class:`~orpheus.geometry.region_partition.LevelCuts`'s own law; this
        door refuses only what a level cut cannot receive, fewer than two breakpoints (a level cut has two ends).  A
        caller holding a :class:`~orpheus.geometry.domain.Domain` of one axis reads the breakpoints from its
        :meth:`~orpheus.geometry.domain.Domain.one_axis_factor` and the word from
        :func:`~orpheus.geometry.domain.coordinate_word`."""
        return cls(orbit_space_of(coord, 1), _level_cuts(breakpoints), pose or RigidMotion.identity(3))

    @property
    def _distance(self) -> bool:
        """Whether the orbit coordinate is a distance: the section is folded at its wall (the cylinder, the sphere)."""
        return self.quotient.section.is_folded

    @property
    def breakpoints(self) -> tuple[float, ...]:
        r""":math:`r_0 < \dots < r_n`: the level cut's ends and cuts."""
        return self.levels.breakpoints

    @property
    def n_regions(self) -> int:
        """The number :math:`n` of regions between the breakpoints."""
        return self.levels.count

    @property
    def inner_exterior(self) -> int:
        r"""The code :math:`n` of the inner exterior: a hollow body's cavity, the slab's side below :math:`r_0`."""
        return self.levels.below

    @property
    def outer_exterior(self) -> int:
        r"""The code :math:`n + 1` of the outer exterior, above :math:`r_n`."""
        return self.levels.beyond

    @property
    def no_interface(self) -> int:
        r"""The interface code of a line lying in no surface: :math:`n + 1`, out of range for the breakpoints."""
        return len(self.breakpoints)

    @cached_property
    def _r(self) -> np.ndarray:
        return np.asarray(self.breakpoints)

    def region_containing(self, orbit_coordinate: np.ndarray) -> np.ndarray:
        r"""The region of each orbit-coordinate value, inner-owns on :math:`[r_0, r_n]`.

        Region :math:`j` is :math:`(r_j, r_{j+1}]`, region 0 is
        :math:`[r_0, r_1]`; below :math:`r_0` is :attr:`inner_exterior`,
        above :math:`r_n` :attr:`outer_exterior`. A non-finite value, and a
        negative one on an orbit space whose coordinate is a distance, is no orbit
        coordinate and is refused. For points a producer placed (quadrature
        nodes), the producer's record of their region is preferred to
        re-locating them (ruled 2026-10-05).
        """
        c = np.asarray(orbit_coordinate, dtype=float)
        if not np.all(np.isfinite(c)):
            raise ValueError("a non-finite orbit coordinate is in no region and in neither exterior; it is refused")
        if self._distance and np.any(c < 0.0):
            raise ValueError("an orbit coordinate that is a distance is never negative; it is refused")
        return self.levels.interval_of(c)

    def refined_at(self, orbit_coordinate: float) -> "ConcentricPartition":
        r"""The same partition, posed alike, with the level ``orbit_coordinate`` among its breakpoints; itself where it is one.

        The level lies on :math:`[r_0, r_n]`, so the refinement keeps the
        ends and its regions coarsen onto these (:meth:`coarsening`). A line
        chorded through it that crosses the level does so at a slot end; a
        line tangent to it (impact parameter :math:`c`) only touches it, at
        its closest approach.
        """
        c = float(orbit_coordinate)
        if not self.breakpoints[0] <= c <= self.breakpoints[-1]:
            raise ValueError(f"a refinement keeps the ends: the level {c!r} lies outside [{self.breakpoints[0]!r}, {self.breakpoints[-1]!r}]")
        if c in self.breakpoints:
            return self
        return replace(self, levels=_level_cuts(sorted((*self.breakpoints, c))))

    def coarsening(self, coarse: "ConcentricPartition") -> np.ndarray:
        r"""The region of ``coarse`` holding each region of this partition, ``(n,)``: the map a refinement carries onto what it refines.

        Refused unless this partition refines ``coarse``: the same orbit space, the
        same ends, and every breakpoint of ``coarse`` among its own.
        """
        if coarse.quotient != self.quotient or (coarse.breakpoints[0], coarse.breakpoints[-1]) != (
            self.breakpoints[0], self.breakpoints[-1]) or not set(coarse.breakpoints) <= set(self.breakpoints):
            raise ValueError(
                f"a partition coarsens only onto one it refines, on the same orbit space with the same ends; got "
                f"{self.quotient.name} {self.breakpoints!r} onto {coarse.quotient.name} {coarse.breakpoints!r}"
            )
        return np.searchsorted(coarse._r, self._r[:-1], side="right") - 1

    def rays_from(self, orbit_coordinate: np.ndarray, directions: np.ndarray) -> "Rays":
        r"""The lines through the points :math:`c\,\hat e_x` of the canonical frame along ``directions``, read from the points (:class:`Rays`).

        ``orbit_coordinate`` is :math:`c`, ``(...,)``, broadcast against the
        unit ``directions`` ``(..., 3)`` of the canonical frame; the pose
        carries both to space. Where the group acts on the kept space
        the chord is formed from each line's exact level at the point,
        :math:`(c, c|\Omega_x|/|P\Omega|)` (#590), and the point's parameter
        from the same level, on the side of the closest approach its
        direction faces (past it where :math:`\Omega_x > 0`): a point on a
        breakpoint sits exactly on that crossing. On the slab the point's
        parameter is formed as the crossings' are, :math:`(c - c_{\rm foot})/\Omega_x`.
        """
        omega = np.asarray(directions, dtype=float)
        c = np.broadcast_to(np.asarray(orbit_coordinate, dtype=float), omega.shape[:-1])
        canonical = np.stack([c, np.zeros_like(c), np.zeros_like(c)], axis=-1)
        lines = Line.through(self.pose.on_points(canonical), self.pose.on_directions(omega))
        side = np.sign(omega[..., 0])
        if not self._distance:
            chord = self.chord(lines)
            return Rays(chord=chord, start=chord.image.parameters_at(c[..., None], side[..., None])[..., 0], side=side, orbit_coordinate=c)
        speed = self.quotient.by.projected_speed(omega)
        level = (c, c * np.abs(omega[..., 0]) / np.where(speed > 0.0, speed, 1.0))
        chord = self.chord(lines, level)
        return Rays(chord=chord, start=chord.image.parameters_at(c[..., None], side[..., None])[..., 0], side=side, orbit_coordinate=c)

    @property
    def lines(self) -> LineQuotient:
        """The oriented lines modulo the partition's group: the line orbit space whose fibres a transport method
        integrates over (:meth:`LineQuotient.over <orpheus.geometry.manifold.LineQuotient.over>`)."""
        return ORIENTED_LINES.quotient(self.quotient.by)

    def image(self, line: Line) -> "RadialImage | AxialImage":
        r"""The image of lines in the partition's orbit space, read in its canonical frame (the pose undone), with every
        parameter measured from the canonical foot.

        The transverse columns are those outside the translations :math:`U`.  Where the section is folded (the group acts
        as :math:`O(d)` on the transverse space) the image is a straight line in the transverse space at impact parameter
        :math:`b`, closest at :math:`t^*` (:class:`RadialImage`); where it is not, the orbit coordinate is affine along the
        line (:class:`AxialImage`).
        """
        return _line_image(self.quotient, line.moved_by(self.pose.inverse()))

    def chord(self, line: Line, level: tuple[np.ndarray, np.ndarray] | None = None) -> "Chord":
        r"""The chord of each line through the partition (see the module docstring).

        Solved in the canonical frame; every parameter is then the caller's:
        a rigid motion preserves length along a line, so the canonical and
        the caller's parameters differ by the caller's parameter of the
        canonical foot's image.

        ``level`` is a radius and each line's exact half-chord there, both
        ``(...,)``, for a caller that knows them better than the line's
        stored impact parameter does (:meth:`RadialImage.at_level`; #590).
        They are orbit quantities, unchanged by the pose. Refused on an orbit space
        whose group fixes the kept space: an axial image's parameters are
        formed without a half-chord.
        """
        image = self.image(line)
        match image, level:
            case RadialImage(), None:
                crossings, slot_length = _radial_chord(image, self._r)
            case RadialImage(), (radius, half_chord):
                image = image.at_level(radius, half_chord)
                crossings, slot_length = _radial_chord(image, self._r)
            case AxialImage(), None:
                crossings, slot_length = _axial_chord(image, self._r)
            case AxialImage(), _:
                raise ValueError("a level is a radius and a half-chord; a slab's lines have neither")
        shift = line.parameter_of(self.pose.on_points(line.moved_by(self.pose.inverse()).foot))
        return Chord(
            partition=self,
            line=line,
            image=image.shifted(shift),
            crossings=replace(crossings, parameter=crossings.parameter + shift[..., None]),
            traversed_length=slot_length,
        )


@dataclass(frozen=True, eq=False)
class Crossings:  # concept: locate | role: part | kind: set
    r"""The crossings of a batch of lines with a partition's surfaces, in order along each line.

    Every array is ``(..., m)``, one column per potential crossing in the
    order a line meets them; ``present`` masks the ones it makes.

    Attributes
    ----------
    parameter:
        The line parameter :math:`t` of each crossing (for an absent one,
        where it would be: the closest approach on the cylinder and the
        sphere).
    breakpoint:
        The index :math:`k` of the surface :math:`c = r_k`.
    sense:
        +1 where the orbit coordinate increases through the crossing
        (outward on the cylinder and the sphere), -1 where it decreases.
    present:
        Whether the line makes the crossing.
    n_regions:
        The partition's :math:`n`, which fixes the exterior codes.
    """

    parameter: np.ndarray
    breakpoint: np.ndarray
    sense: np.ndarray
    present: np.ndarray
    n_regions: int

    @property
    def region_entered(self) -> np.ndarray:
        r"""The region each crossing enters, from the crossing order (:eq:`geometry-crossing-order`).

        Increasing through :math:`c = r_k` enters region :math:`k`, or the
        outer exterior :math:`n + 1` at :math:`k = n`; decreasing enters
        region :math:`k - 1`, or the inner exterior :math:`n` at
        :math:`k = 0`. The one home of the ruled rule.
        """
        k, n = self.breakpoint, self.n_regions
        rising = np.where(k < n, k, n + 1)
        falling = np.where(k >= 1, k - 1, n)
        return np.where(self.sense > 0, rising, falling)


@dataclass(frozen=True, eq=False)
class Chord:  # concept: locate | role: head | kind: set
    r"""The chord of a batch of lines through a :class:`ConcentricPartition`.

    The chord is a fixed sequence of **slots**, the stretches between
    consecutive potential crossings, each in the region the first of them
    enters; a slot the line does not traverse has length 0. On the cylinder
    and the sphere the slots are the regions inbound
    (:math:`n - 1, \dots, 0`), the inner exterior (a hollow body's cavity),
    then the regions outbound (:math:`0, \dots, n - 1`); the region holding
    the closest approach is traversed in its inbound and outbound slots,
    split at :math:`t^*`. On the slab they are the regions in the order the
    line meets them.

    Every parameter is measured on the caller's :attr:`line`, from its foot.

    Attributes
    ----------
    partition:
        The partition.
    line:
        The caller's lines.
    image:
        The lines' image in the orbit space (:class:`RadialImage` or
        :class:`AxialImage`), on the caller's parameters.
    crossings:
        The :class:`Crossings`.
    traversed_length:
        The cancellation-free length of each slot a non-parallel line
        traverses, ``(..., S)``; read through :attr:`slot_length`.
    """

    partition: ConcentricPartition
    line: Line
    image: RadialImage | AxialImage
    crossings: Crossings
    traversed_length: np.ndarray

    @property
    def parallel(self) -> np.ndarray:
        r"""Where :math:`|P\Omega| = 0`: the line keeps one orbit coordinate and never crosses."""
        return self.image.parallel

    @property
    def projected_speed(self) -> np.ndarray:
        r""":math:`|P\Omega|`, ``(...,)``."""
        return self.image.speed

    @property
    def slot_region(self) -> np.ndarray:
        """The region of each slot: the region its opening crossing enters, ``(..., S)``."""
        return self.crossings.region_entered[..., :-1]

    @property
    def interface(self) -> np.ndarray:
        r"""For a parallel line lying in :math:`c = r_k`, :math:`k`; :attr:`ConcentricPartition.no_interface` otherwise.

        Decided by exact equality of the line's constant orbit coordinate
        with a breakpoint; a line rounding a hair off a surface (an axial
        line through a point computed on :math:`r = 1`; a rotated pose) is
        inside one region, which is measure-zero for every integral.
        """
        partition = self.partition
        on = self.image.coordinate_of_parallel[..., None] == partition._r
        if partition._distance and partition.breakpoints[0] == 0.0:
            on[..., 0] = False                              # a solid body's centre or axis is a stratum
        hit = on.any(axis=-1) & self.parallel
        return np.where(hit, np.argmax(on, axis=-1), partition.no_interface)

    @property
    def slot_length(self) -> np.ndarray:
        r"""The 3-D length of each slot, ``(..., S)``, without cancellation.

        A parallel line inside one region has one slot of infinite length
        in that region; one lying in a surface has every slot 0 (it is
        assigned to neither side; ruled 2026-10-05).
        """
        partition = self.partition
        home = partition.region_containing(self.image.coordinate_of_parallel)
        inside = self.parallel & (self.interface == partition.no_interface) & (home != partition.outer_exterior)
        candidate = self.slot_region == home[..., None]
        first = candidate & (np.cumsum(candidate, axis=-1) == 1)
        infinite = inside[..., None] & first
        return np.where(self.parallel[..., None], np.where(infinite, np.inf, 0.0), self.traversed_length)

    def lengths_beyond(self, start: np.ndarray) -> np.ndarray:
        r"""The length of each slot beyond the parameter ``start`` (a half-line), ``(..., S)``: :meth:`lengths_between` to :math:`+\infty`."""
        return self.lengths_between(start, np.inf)

    def lengths_between(self, start: np.ndarray | float, stop: np.ndarray | float) -> np.ndarray:
        r"""The length of each slot between the parameters ``start`` and ``stop``, each ``(...,)``, ``(..., S)``.

        A slot wholly inside :math:`[t_0, t_1]` keeps its cancellation-free
        length; only a slot containing an end is cut, as
        :math:`\min(t_{\rm end}, t_1) - \max(t_{\rm begin}, t_0)`, never above its
        own length; an empty interval (:math:`t_1 \le t_0`) has every slot 0.
        A parallel line keeps one orbit coordinate, so its home slot holds
        :math:`t_1 - t_0` (infinite to :math:`t_1 = +\infty`) and every other 0.
        """
        t0 = np.asarray(start, dtype=float)[..., None]
        t1 = np.asarray(stop, dtype=float)[..., None]
        begin = self.crossings.parameter[..., :-1]
        end = self.crossings.parameter[..., 1:]
        with np.errstate(invalid="ignore"):                  # inf - inf on an unbounded interval of a slot never reached
            cut = np.clip(np.minimum(end, t1) - np.maximum(begin, t0), 0.0, None)
        whole = (begin >= t0) & (end <= t1)
        between = np.where(whole, self.traversed_length, np.minimum(np.nan_to_num(cut, nan=0.0), self.traversed_length))
        home = np.isinf(self.slot_length)
        parallel = np.where(home, np.clip(t1 - t0, 0.0, None), 0.0)
        return np.where(self.parallel[..., None], parallel, between)

    def orbit_coordinate_at(self, t: np.ndarray) -> np.ndarray:
        r"""The orbit coordinate at the caller's parameters ``t`` ``(..., q)``, ``(..., q)``."""
        return self.image.orbit_coordinate_at(t)

    def rays_at(self, crossing: np.ndarray) -> "Rays":
        r"""The lines read from one of their crossings, the column ``crossing`` ``(...,)`` of :attr:`crossings` (:class:`Rays`).

        Each point sits exactly on its surface: its parameter, its orbit
        coordinate :math:`r_k` and its side are the crossing's own, and on the
        cylinder and the sphere the image is re-levelled at
        :math:`(r_k, y_k)`, the crossing's half-chord formed from the line's
        level, so :meth:`Rays.orbit_coordinate_at` reads :math:`r_k` at
        distance 0 and forms every distance from the wall, never through the
        parameter. Refused at a crossing the line does not make. Several
        points on one line are read from the chord of its lines repeated
        (:meth:`take`).
        """
        column = np.asarray(crossing)[..., None]
        if not np.all(np.take_along_axis(self.crossings.present, column, axis=-1)):
            raise ValueError("a line is read from a crossing it makes; this one it does not")
        start, breakpoint, sense = (np.take_along_axis(a, column, axis=-1)[..., 0] for a in (
            self.crossings.parameter, self.crossings.breakpoint, self.crossings.sense))
        radius = self.partition._r[breakpoint]
        match self.image:
            case RadialImage() as image:
                chord = replace(self, image=image.at_level(radius, image.half_chord_at(radius[..., None])[..., 0]))
            case AxialImage():
                chord = self
            case unreachable:
                assert_never(unreachable)
        return Rays(chord=chord, start=start, side=sense.astype(float), orbit_coordinate=radius)

    def rays_at_closest_approach(self) -> "Rays":
        r"""The lines read from their closest approach :math:`t^*` (:class:`Rays`).

        The point where a line turns in the orbit space, where a slot ends
        without a crossing: its orbit coordinate is :math:`b`, its side 0, and
        the image is levelled at :math:`(b, 0)`, so
        :meth:`Rays.orbit_coordinate_at` reads :math:`\sqrt{(|P\Omega|\ell)^2 + b^2}`
        with no subtraction, and a point advanced from it
        (:meth:`Rays.advanced`) near :math:`t^*` keeps its relative precision.
        Advanced from a crossing at :math:`r_k` instead, the same point forms
        :math:`r^2 - b^2` from :math:`r_k^2`, cancelling where :math:`r \ll r_k`.
        Refused on the slab, whose lines have no closest approach.
        """
        match self.image:
            case RadialImage() as image:
                b = image.impact_parameter
                levelled = replace(self, image=image.at_level(b, np.zeros_like(b)))
                return Rays(chord=levelled, start=image.closest_approach, side=np.zeros_like(b), orbit_coordinate=b)
            case AxialImage():
                raise ValueError("a slab line has no closest approach: its orbit coordinate is affine in the parameter")
            case unreachable:
                assert_never(unreachable)

    def take(self, lines: np.ndarray) -> "Chord":
        r"""The chord of the lines at flat indices ``lines`` ``(...)`` of the batch, in C order: a batch of ``lines``' shape.

        A line may be taken several times, to read several points on it
        (:meth:`rays_at`, :meth:`rays_at_closest_approach`). Every numeric
        field of the line, its image and the crossings whose rank reaches the
        batch's is the batch's and is gathered (a scalar of an unbatched line
        included), and refused if it does not lead with the batch's shape; a
        lower-rank field is shared, like the partition.
        """
        lines = np.asarray(lines, dtype=int)
        batch = self.line.direction.ndim - 1
        shape = self.line.direction.shape[:-1]

        def gathered(a: np.ndarray) -> np.ndarray:
            if a.shape[:batch] != shape:
                raise ValueError(f"a chord's field of rank >= its batch's leads with the batch {shape}; got {a.shape}")
            return a.reshape(-1, *a.shape[batch:])[lines]

        def taken(record):
            numbers = ((f.name, getattr(record, f.name)) for f in fields(record))
            return replace(record, **{
                name: gathered(np.asarray(a)) for name, a in numbers if isinstance(a, (np.ndarray, np.generic, float)) and np.ndim(a) >= batch
            })

        return replace(
            self,
            line=taken(self.line),
            image=taken(self.image),
            crossings=taken(self.crossings),
            traversed_length=gathered(self.traversed_length),
        )

    def line_integral(self, per_region: np.ndarray, lengths: np.ndarray) -> np.ndarray:
        r"""The integral :math:`\sum_{\rm slot} f_{\rm region}\,\ell_{\rm slot}` of a per-region field over slot lengths, ``lengths.shape[:-1]``.

        ``per_region`` holds one value per region, ``(n,)``, refused at any
        other shape (an extra value would fill the cavity, a missing one
        empty the outermost region). The exteriors are void, and a slot where
        the field is 0 adds 0 even at infinite length. ``lengths`` are slot
        lengths of this chord, ``(..., S)`` or ``(..., k, S)`` with ``k``
        runs per line (:attr:`slot_length`, :meth:`lengths_between`, a
        transit of them).
        """
        f = np.asarray(per_region, dtype=float)
        n = self.partition.n_regions
        if f.shape != (n,):
            raise ValueError(f"a per-region field holds one value per region, shape ({n},); got {f.shape}")
        region = self.slot_region
        value = np.where(region < n, f[np.minimum(region, n - 1)], 0.0)       # (..., S)
        length = np.asarray(lengths, dtype=float)
        runs = length.ndim - value.ndim
        value = np.expand_dims(value, axis=tuple(range(-1 - runs, -1))) if runs > 0 else value
        value, length = np.broadcast_arrays(value, length)
        return np.asarray(np.multiply(length, value, out=np.zeros(length.shape), where=value != 0.0).sum(axis=-1))

    def cosine_at(self, radius: float) -> np.ndarray:
        r"""The cosine between each line and the normal of the surface :math:`c` = ``radius`` where it crosses it, ``(...,)``.

        On the cylinder and the sphere :math:`|P\Omega|\,h/r`, with
        :math:`h` the half-chord there (0 where the line does not cross); on
        the slab :math:`|\Omega_x|`.
        """
        match self.image:
            case RadialImage() as image:
                h = image.half_chord_at(np.array([float(radius)]))[..., 0]
                return image.speed * h / float(radius)
            case AxialImage() as image:
                return image.speed
            case unreachable:
                assert_never(unreachable)

    @property
    def transits(self) -> "Transits":
        r"""The maximal runs of each line inside the domain :math:`[r_0, r_n]`, at most two (:class:`Transits`).

        A transit is a maximal run of slots in which every traversed slot
        (length :math:`> 0`) lies in a region :math:`< n`; an untraversed
        slot never breaks a run, so only a traversed exterior slot (a
        hollow body's cavity) separates two transits. Its walls are the
        breakpoints of the crossings that open its first traversed slot
        and close its last one. A parallel line, inside a region or in a
        surface, has none.
        """
        n = self.partition.n_regions
        slots = self.slot_region.shape[-1]
        traversed = (self.slot_length > 0.0) & ~self.parallel[..., None]
        run = np.cumsum(traversed & (self.slot_region >= n), axis=-1)        # traversed exterior slots so far
        inside = traversed & (self.slot_region < n)
        member = inside[..., None, :] & (run[..., None, :] == np.arange(_MAX_TRANSITS)[:, None])
        present = member.any(axis=-1)
        first = np.argmax(member, axis=-1)
        last = slots - 1 - np.argmax(member[..., ::-1], axis=-1)
        breakpoint = np.broadcast_to(self.crossings.breakpoint[..., None, :], (*present.shape, slots + 1))
        entry = np.take_along_axis(breakpoint, first[..., None], axis=-1)[..., 0]
        exit_ = np.take_along_axis(breakpoint, (last + 1)[..., None], axis=-1)[..., 0]
        absent_wall = self.partition.no_interface
        return Transits(
            first_slot=np.where(present, first, slots),
            stop_slot=np.where(present, last + 1, slots),
            entry_wall=np.where(present, entry, absent_wall),
            exit_wall=np.where(present, exit_, absent_wall),
            present=present,
        )


#: A concentric partition has one cavity at most, so a line has at most two transits.
_MAX_TRANSITS = 2


@dataclass(frozen=True, eq=False)
class Transits:  # concept: locate | role: part | kind: set
    r"""The transits of a batch of lines: the maximal runs inside the domain, in order along each line.

    Every array is ``(..., 2)``, one column per possible transit in the
    order the line meets them; ``present`` masks the ones it makes. A
    wall is named by its breakpoint index (:math:`0` or :math:`n`), never by
    position; an absent transit is the empty slot range at the end of the
    chord (``first_slot == stop_slot ==`` the slot count) and carries the
    wall code :math:`n + 1`, out of range for the breakpoints, so indexing
    a per-wall table with it raises.

    Attributes
    ----------
    first_slot:
        The first traversed slot of each transit.
    stop_slot:
        One past its last traversed slot.
    entry_wall:
        The breakpoint index of the crossing that opens ``first_slot``.
    exit_wall:
        The breakpoint index of the crossing that closes ``stop_slot - 1``.
    present:
        Whether the line makes the transit.
    """

    first_slot: np.ndarray
    stop_slot: np.ndarray
    entry_wall: np.ndarray
    exit_wall: np.ndarray
    present: np.ndarray



# ── the two images' chords ──────────────────────────────────────────────



def _level_cuts(breakpoints: "tuple[float, ...] | list[float] | np.ndarray") -> LevelCuts:
    """The orbit coordinate (axis 0) cut at the interior breakpoints and bounded at the two ends; fewer than two refused."""
    r = tuple(canonical_reals(np.asarray(breakpoints, dtype=float), "the breakpoints").tolist())  # ``-0.0`` folded: one memo key
    if len(r) < 2:
        raise ValueError(f"a concentric partition has at least two breakpoints, its two ends; got {r!r}")
    return LevelCuts(Level.axis(0), r[1:-1], Bounded(r[0]), Bounded(r[-1]))

def _line_image(quotient: FlatQuotient, line: Line) -> "RadialImage | AxialImage":
    """The body of :meth:`ConcentricPartition.image`, on lines of the canonical frame."""
    kept = list(quotient.by.transverse_axes)
    kept_foot = line.foot[..., kept]
    kept_direction = line.direction[..., kept]
    if not quotient.section.is_folded:
        return AxialImage(foot_coordinate=kept_foot[..., 0].copy(), rate=kept_direction[..., 0].copy())
    speed = quotient.by.projected_speed(line.direction)
    parallel = speed == 0.0
    # Through the unit kept direction u = P Omega/|P Omega|: the closest point is
    # foot - (foot . u) u, never an infinity times a zero; the foot sits at the
    # signed position s_0 = foot . u along the image (RadialImage).
    unit = kept_direction / np.where(parallel, 1.0, speed)[..., None]
    along = np.where(parallel, 0.0, np.sum(kept_foot * unit, axis=-1))
    closest = kept_foot - along[..., None] * unit
    b = scaled_norm(closest)
    return RadialImage(
        impact_parameter=b,
        origin_position=along,
        speed=speed,
        parameter_origin=np.zeros_like(speed),
        level=b,
        level_half_chord=np.zeros_like(b),
    )


def _radial_chord(image: RadialImage, r: np.ndarray) -> tuple[Crossings, np.ndarray]:
    n = len(r) - 1
    b = image.impact_parameter
    parallel = image.parallel
    h = image.half_chord_at(r)                            # from the image's level: exact there (#590)
    crossed = h > 0.0                                     # r_0 = 0 is never crossed: b >= 0
    with np.errstate(over="ignore"):                      # a subnormal |P Omega|: the obliquity is truly inf
        inv = 1.0 / np.where(parallel, 1.0, image.speed)

    shell = region_half_lengths(r, h)
    length = _lifted(np.concatenate([shell[..., ::-1], (2.0 * h[..., 0])[..., None], shell], axis=-1), inv)

    shape = (*b.shape, 2 * (n + 1))
    crossings = Crossings(
        parameter=image.parameter_at(np.concatenate([-h[..., ::-1], h], axis=-1)),
        breakpoint=np.broadcast_to(np.concatenate([np.arange(n, -1, -1), np.arange(n + 1)]), shape),
        sense=np.broadcast_to(np.concatenate([-np.ones(n + 1, dtype=int), np.ones(n + 1, dtype=int)]), shape),
        present=np.concatenate([crossed[..., ::-1], crossed], axis=-1),
        n_regions=n,
    )
    return crossings, length


def region_half_lengths(breakpoints: np.ndarray, half_chords: np.ndarray) -> np.ndarray:
    r"""The orbit-space length of each region on one side of a line's closest approach, ``(..., n)``.

    From the half-chords :math:`h_k` at the breakpoints :math:`r_k`,
    ``(..., n + 1)``, 0 where the line does not cross: region :math:`k` is
    :math:`(r_{k+1} - r_k)(r_{k+1} + r_k)/(h_{k+1} + h_k)`, never a
    difference of half-chords; the region of closest approach holds its
    outer half-chord :math:`h_{k+1}`; a region the line does not reach, 0.
    The chord's radial slots are these, inbound and outbound; a caller with
    the half-chords of an impact parameter and no line reads them directly.
    """
    r = np.asarray(breakpoints, dtype=float)
    h = np.asarray(half_chords, dtype=float)
    crossed = h > 0.0
    denom = h[..., 1:] + h[..., :-1]
    shell = np.where(
        crossed[..., :-1],
        (r[1:] - r[:-1]) * (r[1:] + r[:-1]) / np.where(denom > 0.0, denom, 1.0),
        h[..., 1:],
    )
    return np.where(crossed[..., 1:], shell, 0.0)


def _axial_chord(image: AxialImage, r: np.ndarray) -> tuple[Crossings, np.ndarray]:
    n = len(r) - 1
    parallel = image.parallel
    rising = image.rate > 0.0
    order = np.where(rising[..., None], np.arange(n + 1), np.arange(n, -1, -1))
    crossings = Crossings(
        parameter=image.parameters_at(r[order]),
        breakpoint=order,
        sense=np.where(rising[..., None], 1, -1) * np.ones_like(order),
        present=np.broadcast_to(~parallel[..., None], order.shape).copy(),
        n_regions=n,
    )
    with np.errstate(over="ignore"):                      # a subnormal |Omega_x|: the widths are truly inf
        widths = (r[1:] - r[:-1]) / np.where(parallel, 1.0, image.speed)[..., None]
    region = crossings.region_entered[..., :-1]              # interior regions only: 0 .. n-1
    return crossings, np.take_along_axis(np.broadcast_to(widths, region.shape), region, axis=-1)


def _lifted(orbit_length: np.ndarray, obliquity: np.ndarray) -> np.ndarray:
    r"""Orbit-space lengths ``(..., m)`` times the obliquity ``(...,)``: a zero length stays zero.

    At a subnormal :math:`|P\Omega|` the obliquity overflows to infinity,
    which is the true 3-D length of a traversed slot; an untraversed one is
    still 0, never the NaN of :math:`0 \cdot \infty`.
    """
    with np.errstate(over="ignore", invalid="ignore"):
        return np.where(orbit_length > 0.0, orbit_length * obliquity[..., None], 0.0)


@dataclass(frozen=True, eq=False)
class Rays:  # concept: locate | role: part | kind: set
    r"""The chord of the lines through points, read from the points (:meth:`ConcentricPartition.rays_from`).

    Attributes
    ----------
    chord:
        The chord of the lines.
    start:
        Each point's parameter on its line, ``(...,)``.
    side:
        The side of its line's closest approach each point is on, ``(...,)``:
        :math:`\operatorname{sign}\Omega_x`, past it (+1), before it (-1),
        at it (0).
    orbit_coordinate:
        Each point's orbit coordinate :math:`c`, ``(...,)``.
    """

    chord: Chord
    start: np.ndarray
    side: np.ndarray
    orbit_coordinate: np.ndarray

    @cached_property
    def ahead(self) -> np.ndarray:
        """The length of each slot ahead of the point, ``(..., S)``: the run to the outer surface, a cavity crossed."""
        return self.chord.lengths_beyond(self.start)

    def lengths_to(self, distance: np.ndarray) -> np.ndarray:
        """The length of each slot between the point and the distance ``distance`` ahead of it, ``(..., S)``."""
        return self.chord.lengths_between(self.start, self.start + np.asarray(distance, dtype=float))

    @cached_property
    def _transit(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """The transit each point is in: (index, present, its slots ``(..., S)``).

        The first transit the line has not left at the point, its closing
        crossing at or ahead of the point's parameter. A point on a wall
        facing out of the domain is in the transit that ends there, at
        length 0: it leaves through that wall at once.
        """
        transits = self.chord.transits
        slot = np.arange(self.chord.slot_region.shape[-1])
        closing = np.take_along_axis(self.chord.crossings.parameter, transits.stop_slot, axis=-1)   # (..., 2)
        current = transits.present & (closing >= self.start[..., None])
        index = np.asarray(np.argmax(current, axis=-1))
        present = np.asarray(current.any(axis=-1))
        first = np.take_along_axis(transits.first_slot, index[..., None], axis=-1)
        stop = np.take_along_axis(transits.stop_slot, index[..., None], axis=-1)
        slots = (slot >= first) & (slot < stop) & present[..., None]
        return index, present, slots

    @cached_property
    def to_wall(self) -> np.ndarray:
        """The length of each slot from the point to the first wall ahead of it, ``(..., S)``; 0 where it leaves the domain at once."""
        return np.where(self._transit[2], self.ahead, 0.0)

    @cached_property
    def wall(self) -> np.ndarray:
        r"""The breakpoint index of the first wall ahead of each point, ``(...,)``: :math:`n` the outer surface, 0 a hollow body's cavity (or the slab's lower face); :attr:`ConcentricPartition.no_interface` where none."""
        index, present, _ = self._transit
        exit_wall = np.take_along_axis(self.chord.transits.exit_wall, index[..., None], axis=-1)[..., 0]
        return np.where(present, exit_wall, self.chord.partition.no_interface)

    def orbit_coordinate_at(self, distance: np.ndarray) -> np.ndarray:
        r"""The orbit coordinate at the distances ``distance`` ``(..., q)`` ahead of each point, ``(..., q)``.

        Formed from the point, never through the parameter, whose round trip
        rounds: on the cylinder and the sphere from its orbit-space position,
        :math:`s = \pm y_* + |P\Omega|\,\ell`; on the slab as
        :math:`c + \Omega_x \ell`. So it is exactly the point's coordinate at
        :math:`\ell = 0`, and a point on the outer surface never reads above it.
        """
        ell = np.asarray(distance, dtype=float)
        match self.chord.image:
            case RadialImage() as image:
                position = (self.side * image.level_half_chord)[..., None] + image.speed[..., None] * ell
                return half_chord(position, image.level_half_chord[..., None], image.level[..., None])
            case AxialImage() as image:
                return self.orbit_coordinate[..., None] + image.rate[..., None] * ell
            case unreachable:
                assert_never(unreachable)

    def advanced(self, distance: np.ndarray) -> "Rays":
        r"""The same lines read from the points ``distance`` ``(...,)`` further along (behind, where negative) (:class:`Rays`).

        Each new point is anchored at its own coordinate: on the cylinder and
        the sphere the image is re-levelled at the new point's radius and
        half-chord :math:`(c', |s'|)`, :math:`s' = \pm y_* + |P\Omega|\,d`, on
        its side of the closest approach; on the slab the coordinate is
        :math:`c + \Omega_x d`. Distances from the new point are then formed
        from it. One rounding of :math:`d` is spent here, so a point on a
        surface is read from the crossing (:meth:`Chord.rays_at`) and
        advanced from there only to a point inside a slot.
        """
        d = np.asarray(distance, dtype=float)
        match self.chord.image:
            case RadialImage() as image:
                position = self.side * image.level_half_chord + image.speed * d
                radius = half_chord(position, image.level_half_chord, image.level)
                chord = replace(self.chord, image=image.at_level(radius, np.abs(position)))
                return Rays(chord=chord, start=self.start + d, side=np.sign(position), orbit_coordinate=radius)
            case AxialImage() as image:
                return Rays(chord=self.chord, start=self.start + d, side=self.side, orbit_coordinate=self.orbit_coordinate + image.rate * d)
            case unreachable:
                assert_never(unreachable)
