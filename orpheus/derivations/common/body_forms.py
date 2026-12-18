r"""The closed forms a closed reference reads of a one-dimensional body's coordinate system: its lines and its directions.

A reference of a slab, a 1-D cylinder or a sphere reads six things of its coordinate system: whether the coordinate is a
distance (:attr:`BodyForms.radial`), the singular stratum where it is (the centre, the axis), the density of the measure
in it, the projected speed :math:`|P\Omega|` of a direction, the parallel-beam density of the lines, and two boxes of
coordinates with their densities: the directions at a point modulo the point's stabiliser (:class:`DirectionBox`) and the
oriented lines modulo the body's symmetry (:class:`LineBox`).  This module holds them in closed form, on numpy, keyed on
the coordinate word: a table of three rows and no group object.

**Why a reference keeps its own table.**  A closed reference is insulated from production's numerics, so it imports
neither :mod:`orpheus.geometry.manifold` nor :mod:`orpheus.geometry.symmetry`; production derives the same quantities
from the orbit spaces of the body's group (the line quotient's fibre over a direction,
:meth:`LineQuotient.over <orpheus.geometry.manifold.LineQuotient.over>`; the speed the group answers,
:meth:`Realization.projected_speed <orpheus.geometry.symmetry.Realization.projected_speed>`; the orbit volume,
:class:`~orpheus.geometry.orbit_volume.OrbitVolume`).  The duplicate is deliberate: the gate
``tests/gates/derivations/test_body_forms_agree.py`` holds production's derived answers against these closed forms, two
derivations of one quantity.

**What the two sides share at run time**, and so what that gate is not evidence for:

- the measure coordinate :math:`T = r^d`: :attr:`~orpheus.geometry.coord.CoordSystem.measure_coordinate` here,
  :class:`~orpheus.geometry.coord.MeasureCoordinate` under the orbit volume there;
- :class:`~orpheus.geometry.line.Line`, whose foot and direction both sides read back;
- the chord: the references' line kernels read
  :meth:`ConcentricPartition.chord <orpheus.geometry.chord.ConcentricPartition.chord>` of their representative lines, as
  production's collision-probability solver does; the partition is the references' input, and it reaches the orbit
  space through :mod:`orpheus.geometry.chord` (issue #814 asks whether an input may carry it).

The table was written from the retired line and direction charts of the geometry layer, trimmed to what a reference
reads: every value it returns is bitwise theirs (``tests/gates/derivations/test_body_forms.py``).
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from functools import cached_property
from math import gamma, pi
from typing import assert_never

import numpy as np

from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.line import Line

__all__ = ["BodyForms", "DirectionBox", "DirectionShape", "LineBox", "LineShape"]


@dataclass(frozen=True)
class BodyForms:
    r"""The closed forms of one coordinate system's 1-D body, in its canonical frame (the slab's normal :math:`\hat e_x`,
    the cylinder's axis :math:`\hat e_z`, the sphere's centre the origin).

    Attributes
    ----------
    coord:
        The coordinate word; the table's key.
    """

    coord: CoordSystem

    @property
    def radial(self) -> bool:
        """Whether the coordinate is a distance (the cylinder, the sphere), so that a reflection of the first kept column
        folds it; the slab's coordinate is signed."""
        match self.coord:
            case CoordSystem.CARTESIAN:
                return False
            case CoordSystem.CYLINDRICAL | CoordSystem.SPHERICAL:
                return True
            case unreachable:
                assert_never(unreachable)

    @property
    def _kept_columns(self) -> int:
        r"""The number :math:`d` of canonical-frame columns the coordinate keeps: the exponent of :math:`T = r^d`."""
        return self.coord.measure_coordinate.exponent

    @property
    def strata(self) -> tuple[float, ...]:
        """The coordinate values of the singular stratum (the centre, the axis): 0.0 where the coordinate is a distance."""
        return (0.0,) if self.radial else ()

    def on_stratum(self, orbit_coordinate: "float | np.ndarray") -> np.ndarray:
        """Whether each orbit coordinate is on the singular stratum (a solid body's centre or axis), of the input's shape."""
        return np.isin(orbit_coordinate, self.strata)

    def measure_density(self, orbit_coordinate: np.ndarray) -> np.ndarray:
        r"""The density :math:`c\,T'(r)` of the measure in the coordinate, the area of its level set: the constant and the derivative
        of the one measure coordinate, spelled from the chart's own two members (the reference does not read production's
        :class:`~orpheus.geometry.orbit_volume.OrbitVolume`, so the gate that compares the two is an agreement)."""
        return self.coord.measure_constant * self.coord.measure_coordinate.derivative(orbit_coordinate)

    def projected_speed(self, directions: np.ndarray) -> np.ndarray:
        r"""The length :math:`|P\Omega|` of the kept components of unit directions ``(..., 3)``, ``(...,)``: the speed of a
        line's image in the kept space.  Computed with scaling, never as :math:`1 - \Omega_z^2`."""
        return _norm(_as_vectors(directions)[..., : self._kept_columns])

    def beam_density(self, impact_parameter: np.ndarray, directions: np.ndarray) -> np.ndarray:
        r"""The density over the impact parameter :math:`b \ge 0` of the parallel-beam measure on lines,
        :math:`S_{d-2}\,b^{d-2}\,|P\Omega|`: :math:`2|P\Omega|` per unit height on the cylinder, :math:`2\pi b` on
        the sphere; :math:`|\Omega_x|` per unit area on the slab, whose lines have no impact parameter."""
        speed = self.projected_speed(directions)
        if not self.radial:
            return speed
        k = self._kept_columns - 2
        sphere_area = 2.0 * pi ** ((k + 1) / 2.0) / gamma((k + 1) / 2.0)
        return sphere_area * np.asarray(impact_parameter, dtype=float) ** k * speed

    def directions_at(self, orbit_coordinate: float) -> "DirectionBox":
        r"""The directions at the point :math:`c\,\hat e_x` modulo its stabiliser (:class:`DirectionBox`).  Refused: a
        non-finite :math:`c`, and a negative one where the coordinate is a distance."""
        r = float(orbit_coordinate)
        if not np.isfinite(r) or (self.radial and r < 0.0):
            raise ValueError(
                f"a point's orbit coordinate is finite, and non-negative where it is a distance; got {orbit_coordinate!r}"
            )
        return DirectionBox(self, r)

    @cached_property
    def line_box(self) -> "LineBox":
        """The oriented lines modulo the body's symmetry, with their invariant measure (:class:`LineBox`)."""
        return LineBox(self)


class DirectionShape(Enum):
    r"""The shapes of :math:`S^2 / \mathrm{Stab}(x)` the three bodies produce, each a box of measure-uniform coordinates.

    ``WHOLE``: the stabiliser is :math:`O(3)` (the sphere's centre), one
    orbit, no coordinate. ``COSINE``: :math:`O(2)_x`, the cosine
    :math:`\Omega_x \in [-1, 1]` (Archimedes: uniform). ``AXIAL_COSINE``:
    :math:`D_{\infty h}` on the cylinder's axis, :math:`w = |\Omega_z| \in
    [0, 1]`. ``ANGLE_AXIAL``: :math:`D_{1h} = \{e, \sigma_y, \sigma_z,
    C_2(x)\}` off the cylinder's axis, the in-plane angle :math:`\alpha \in
    [0, \pi]` between :math:`P\Omega` and :math:`\hat x` times :math:`w`, with
    :math:`\mathrm{d}\Omega = \mathrm{d}w\,\mathrm{d}\alpha`.
    """

    WHOLE = ()
    COSINE = ("cosine",)
    AXIAL_COSINE = ("axial_cosine",)
    ANGLE_AXIAL = ("angle", "axial_cosine")

#: The interval of every coordinate a direction or a line box names; one table for both.
_AXIS_BOUNDS: dict[str, tuple[float, float]] = {
    "cosine": (-1.0, 1.0),
    "axial_cosine": (0.0, 1.0),
    "angle": (0.0, pi),
    "impact": (0.0, np.inf),
    "polar_angle": (0.0, pi / 2.0),
}


def _in_box(coordinates: np.ndarray, axes: tuple[str, ...]) -> np.ndarray:
    """``coordinates`` ``(..., len(axes))`` as floats; refused if of the wrong width, non-finite, or outside the box."""
    q = np.asarray(coordinates, dtype=float)
    if q.shape[-1:] != (len(axes),):
        raise ValueError(f"coordinates on the axes {axes} have shape (..., {len(axes)}); got {q.shape}")
    for j, axis in enumerate(axes):
        lo, hi = _AXIS_BOUNDS[axis]
        column = q[..., j]
        if not np.all((column >= lo) & (column <= hi) & np.isfinite(column)):
            raise ValueError(f"the {axis} coordinate lies in [{lo}, {hi}] and is finite; got values outside it or not finite")
    return q


@dataclass(frozen=True)
class DirectionBox:
    r"""The directions at the point :math:`c\,\hat e_x` of a body modulo the point's stabiliser
    (:meth:`BodyForms.directions_at`): a box in the coordinates of its :attr:`shape`, on which :math:`\mathrm{d}\Omega`
    is :attr:`density` times Lebesgue measure, and which every orbit of the stabiliser meets once (its boundary aside).

    Attributes
    ----------
    forms:
        The body's closed forms.
    orbit_coordinate:
        The point's coordinate :math:`c`.
    """

    forms: BodyForms
    orbit_coordinate: float

    @property
    def on_stratum(self) -> bool:
        """Whether the point is on the singular stratum (the sphere's centre, the cylinder's axis)."""
        return bool(self.forms.on_stratum(self.orbit_coordinate))

    @property
    def shape(self) -> DirectionShape:
        """The box's shape, from the body and whether the point is on the stratum."""
        forms = self.forms
        if not forms.radial or forms._kept_columns == 3:
            return DirectionShape.WHOLE if self.on_stratum else DirectionShape.COSINE
        return DirectionShape.AXIAL_COSINE if self.on_stratum else DirectionShape.ANGLE_AXIAL

    @property
    def axes(self) -> tuple[str, ...]:
        """The coordinate names, in order (none at the sphere's centre)."""
        return self.shape.value

    @property
    def bounds(self) -> tuple[tuple[float, float], ...]:
        """One closed interval per axis."""
        return tuple(_AXIS_BOUNDS[axis] for axis in self.axes)

    @property
    def density(self) -> float:
        r"""The constant density of :math:`\mathrm{d}\Omega`: :math:`4\pi` over the box's coordinate measure."""
        return 4.0 * pi / float(np.prod([hi - lo for lo, hi in self.bounds]))

    def direction(self, coordinates: np.ndarray) -> np.ndarray:
        r"""Representative unit directions of the canonical frame at coordinates ``(..., len(axes))``, ``(..., 3)``.
        Refused: coordinates of the wrong width, non-finite, or outside the box."""
        q = _in_box(coordinates, self.axes)
        zero = np.zeros(q.shape[:-1])
        match self.shape:
            case DirectionShape.WHOLE:
                return np.stack([zero + 1.0, zero, zero], axis=-1)
            case DirectionShape.COSINE:
                cosine = q[..., 0]
                return np.stack([cosine, _sine(cosine), zero], axis=-1)
            case DirectionShape.AXIAL_COSINE:
                w = q[..., 0]
                return np.stack([_sine(w), zero, w], axis=-1)
            case DirectionShape.ANGLE_AXIAL:
                alpha, w = q[..., 0], q[..., 1]
                return np.stack([_sine(w) * np.cos(alpha), _sine(w) * np.sin(alpha), w], axis=-1)
            case unreachable:
                assert_never(unreachable)


class LineShape(Enum):
    r"""The shapes of the orbit space of oriented lines under the three bodies' symmetries, each a box.

    ``IMPACT`` (the sphere, :math:`O(3)`): the impact parameter
    :math:`b \in [0, \infty)`; a line and its reverse are one orbit.
    ``IMPACT_POLAR`` (the cylinder, :math:`D_{\infty h}` with the axial
    translations): :math:`b` and the polar angle :math:`\theta \in [0, \pi/2]`
    between the line and the axis; the mirror normal to the axis folds
    :math:`\theta` and :math:`\pi - \theta`. ``COSINE`` (the slab,
    :math:`O(2)_x` with the transverse translations): the cosine
    :math:`\mu = \Omega_x \in [-1, 1]`; the group fixes the kept space, so
    :math:`\mu` and :math:`-\mu` are two orbits.
    """

    IMPACT = ("impact",)
    IMPACT_POLAR = ("impact", "polar_angle")
    COSINE = ("cosine",)

@dataclass(frozen=True)
class LineBox:
    r"""The oriented lines of space modulo a body's symmetry, with the invariant measure (:attr:`BodyForms.line_box`).

    A box in the coordinates of its :attr:`shape`; every orbit meets it once (its boundary aside).  The invariant measure
    on oriented lines is :math:`\mathrm{d}A_\perp\,\mathrm{d}\Omega`, counted per unit measure of the discarded
    columns; :meth:`density` is its density in the box's coordinates, and its integral of a line's chord length through
    a body is :math:`4\pi` times the body's measure (Cauchy).  The cylinder's angle is polar, not its cosine: in
    :math:`\theta` the density :math:`8\pi\sin^2\theta` is analytic, so a Gauss rule in it converges spectrally.  The box is
    unbounded in :math:`b`: which lines meet a body is the body's question.

    Attributes
    ----------
    forms:
        The body's closed forms.
    """

    forms: BodyForms

    @property
    def shape(self) -> LineShape:
        """The box's shape, from the body."""
        forms = self.forms
        if not forms.radial:
            return LineShape.COSINE
        return LineShape.IMPACT if forms._kept_columns == 3 else LineShape.IMPACT_POLAR

    @property
    def axes(self) -> tuple[str, ...]:
        """The coordinate names, in order; each lies in its interval of ``_AXIS_BOUNDS`` (the impact parameter's is
        unbounded above)."""
        return self.shape.value

    def lines(self, coordinates: np.ndarray) -> Line:
        r"""Representative oriented lines at coordinates ``(..., len(axes))``: through :math:`b\,\hat e_y` along
        :math:`\hat e_x` on the sphere; through :math:`b\,\hat e_y` along :math:`(\sin\theta, 0, \cos\theta)` on the
        cylinder; through the origin along :math:`(\mu, \sqrt{1 - \mu^2}, 0)` on the slab.  Refused outside the box."""
        q = _in_box(coordinates, self.axes)
        zero = np.zeros(q.shape[:-1])
        match self.shape:
            case LineShape.IMPACT:
                foot = np.stack([zero, q[..., 0], zero], axis=-1)
                direction = np.stack([zero + 1.0, zero, zero], axis=-1)
            case LineShape.IMPACT_POLAR:
                theta = q[..., 1]
                foot = np.stack([zero, q[..., 0], zero], axis=-1)
                direction = np.stack([np.sin(theta), zero, np.cos(theta)], axis=-1)
            case LineShape.COSINE:
                cosine = q[..., 0]
                foot = np.stack([zero, zero, zero], axis=-1)
                direction = np.stack([cosine, _sine(cosine), zero], axis=-1)
            case unreachable:
                assert_never(unreachable)
        return Line.through(foot, direction)

    def density(self, coordinates: np.ndarray) -> np.ndarray:
        r"""The density of :math:`\mathrm{d}A_\perp\,\mathrm{d}\Omega` in the box's coordinates, ``(...,)``:
        :meth:`BodyForms.beam_density` of the representative lines times the direction measure the quotient folds into
        one point of the box (:math:`4\pi`; :math:`2\pi \cdot 2\sin\theta`; :math:`2\pi`).  So :math:`8\pi^2 b`,
        :math:`8\pi\sin^2\theta` and :math:`2\pi|\mu|`."""
        q = _in_box(coordinates, self.axes)
        lines = self.lines(q)
        impact = q[..., self.axes.index("impact")] if "impact" in self.axes else np.zeros(q.shape[:-1])
        beam = self.forms.beam_density(impact, lines.direction)
        match self.shape:
            case LineShape.IMPACT:
                folded = np.full(q.shape[:-1], 4.0 * pi)
            case LineShape.IMPACT_POLAR:
                folded = 4.0 * pi * np.sin(q[..., 1])
            case LineShape.COSINE:
                folded = np.full(q.shape[:-1], 2.0 * pi)
            case unreachable:
                assert_never(unreachable)
        return beam * folded


def _sine(cosine: np.ndarray) -> np.ndarray:
    r""":math:`\sqrt{(1 - c)(1 + c)}`, without the cancellation of :math:`1 - c^2` near :math:`|c| = 1`."""
    return np.sqrt(np.clip((1.0 - cosine) * (1.0 + cosine), 0.0, None))


def _norm(vectors: np.ndarray) -> np.ndarray:
    r"""The Euclidean norm over the last axis, scaled so no square underflows or overflows."""
    scale = np.max(np.abs(vectors), axis=-1)
    safe = np.where(scale > 0.0, scale, 1.0)
    return scale * np.sqrt(np.sum((vectors / safe[..., None]) ** 2, axis=-1))


def _as_vectors(points: np.ndarray) -> np.ndarray:
    x = np.asarray(points, dtype=float)
    if x.shape[-1:] != (3,):
        raise ValueError(f"points and directions live in R^3, shape (..., 3); got shape {x.shape}")
    return x
