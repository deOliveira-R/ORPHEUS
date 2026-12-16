"""Coordinate systems and their volume / surface formulas.

This module is the **single point** where coordinate-system dependence
lives.  All mesh classes delegate to these functions.

Supported coordinate systems
-----------------------------
* **Cartesian** -- flat geometry (slab, plate, box)
* **Cylindrical** -- annular geometry (pin cell, tube)
* **Spherical** -- shell geometry (pebble, sphere)

Volume formulas (1-D)
~~~~~~~~~~~~~~~~~~~~~
=========== ==========================================
Cartesian   :math:`V_i = x_{i+1} - x_i`
Cylindrical :math:`V_i = \\pi (r_{i+1}^2 - r_i^2)`
Spherical   :math:`V_i = \\tfrac{4}{3}\\pi (r_{i+1}^3 - r_i^3)`
=========== ==========================================

Area formulas (1-D)
~~~~~~~~~~~~~~~~~~~~~~
=========== ==========================================
Cartesian   :math:`A = 1` (per unit transverse area)
Cylindrical :math:`A = 2\\pi r` (per unit height)
Spherical   :math:`A = 4\\pi r^2`
=========== ==========================================
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum

import numpy as np

#: The three axis letters, positional-by-axis: the single table of the axis↔letter crosswalk. Two readings key on it.
#: The point groups read a letter as an axis of :math:`\mathbb{R}^3`. A face reads it as the position of a coordinate
#: of the section the box lives in, never as a column of :math:`\mathbb{R}^3` (on an :math:`(r, z)` mesh ``y`` is
#: the axial coordinate, column 2), and its :math:`\mathbb{R}^3` column comes from the section's normal. Two conventions key on it.
#: The face names ``"{axis}min"`` / ``"{axis}max"`` that
#: :class:`~orpheus.numerics.coproduct_layout.CoproductLayout`, the trace space,
#: :attr:`SNProblem.bc <orpheus.sn.problem.SNProblem.bc>` and the sweep
#: schedule key on render through it, and no consumer hand-lists
#: ``("x", ...), ("y", ...)`` pairs (every face-name derivation,
#: :attr:`FaceLabel.face_name <orpheus.mesh.axis.FaceLabel.face_name>`, the
#: walk's in/outflow faces, the schedule's outgoing faces, the trace's
#: outward-normal table, renders through this tuple). The point groups of
#: :mod:`orpheus.geometry.symmetry` name an axis by its letter, every
#: realization built in this frame (principal axis along z, vertex on x); the
#: mirror family names its plane by the NORMAL, so ``AXIS_INDEX["x"]`` selects
#: the normal of :math:`\sigma_x` as well as the axis of :math:`SO(2)_x` and
#: :math:`O(2)_x`.
AXIS_NAMES: tuple[str, str, str] = ("x", "y", "z")

#: The inverse, ``AXIS_INDEX[AXIS_NAMES[i]] == i``, DERIVED from the letters so
#: the two directions cannot disagree.
AXIS_INDEX: dict[str, int] = {a: i for i, a in enumerate(AXIS_NAMES)}


@dataclass(frozen=True)
class MeasureCoordinate:  # concept: coord | role: component | kind: morphism
    r"""The coordinate :math:`T(r) = r^{p}`, :math:`p \in \{1, 2, 3\}`, and its inverse.

    A measure on the position axis that is uniform in :math:`T` gives an
    interval :math:`[a, b]` the measure :math:`c\,(T(b) - T(a))`; cells of
    equal measure are equal steps of :math:`T`. Evaluated on arrays, so
    :math:`T` is numpy's correctly-rounded power (Python's scalar ``b**2``
    calls libm ``pow``, which is not correctly rounded in about 1 case in
    1000).
    """

    exponent: int

    def __post_init__(self) -> None:
        if self.exponent not in (1, 2, 3):
            raise ValueError(
                f"a measure coordinate is r, r**2 or r**3; got the exponent {self.exponent!r}"
            )

    def __call__(self, r: np.ndarray) -> np.ndarray:
        return np.asarray(r, dtype=float) ** self.exponent

    def inverse(self, t: np.ndarray) -> np.ndarray:
        t = np.asarray(t, dtype=float)
        match self.exponent:
            case 1:
                return t.copy()
            case 2:
                return np.sqrt(t)
            case _:
                return np.cbrt(t)

    def derivative(self, r: np.ndarray) -> np.ndarray:
        r"""The derivative :math:`T'(r) = p\,r^{p-1}`."""
        r = np.asarray(r, dtype=float)
        return self.exponent * r ** (self.exponent - 1)


@dataclass(frozen=True)
class AngularChart:  # concept: coord | role: component | kind: morphism
    r"""The chart :math:`(\mu, \varphi)` on the direction sphere a coordinate system declares.

    A direction :math:`\Omega` is written in the local orthonormal frame at the
    position :math:`r` (column 0, 1, 2; the same columns a quadrature's
    ordinates carry, ``Quadrature.axis_cosines(k)``):

    .. math::

        \Omega = \mu\,\hat e_{\rm polar}
               + \sqrt{1 - \mu^2}\,\bigl(\sin\varphi\,\hat e_\perp
               + \cos\varphi\,\hat e_{\rm ref}\bigr),

    so :math:`\mu = \Omega\cdot\hat e_{\rm polar}` and :math:`\varphi` is the
    azimuth about the polar axis, measured from :math:`\hat e_{\rm ref}`
    towards the remaining column :math:`\hat e_\perp`.

    ``polar_axis`` is the column of :math:`\hat e_{\rm polar}`;
    ``azimuth_reference`` is the column of :math:`\hat e_{\rm ref}`, or
    ``None`` where no reference exists (the sphere: a reference perpendicular
    to :math:`\hat e_r` at every position would be a continuous, nowhere-zero
    tangent field on the sphere, which the hairy-ball theorem forbids). A
    function on phase space that depends on :math:`\varphi` therefore has no
    well-defined value beside a spherical geometry.

    Whether a problem can SEE the azimuth is not the chart's to say: it
    depends on the problem's symmetry (a 1-D slab cannot, a 2-D Cartesian
    mesh in the same coordinate system can), and a quadrature states it as
    the orbit space its ordinates live on.
    """

    polar_axis: int
    azimuth_reference: int | None

    def __post_init__(self) -> None:
        if self.polar_axis not in (0, 1, 2):
            raise ValueError(f"the polar axis is a frame column 0, 1 or 2; got {self.polar_axis!r}")
        if self.azimuth_reference is not None and (
            self.azimuth_reference not in (0, 1, 2) or self.azimuth_reference == self.polar_axis
        ):
            raise ValueError(
                f"the azimuth reference is a frame column other than the polar axis "
                f"{self.polar_axis}; got {self.azimuth_reference!r}"
            )


class CoordSystem(Enum):  # concept: coord | role: head | kind: morphism | welded: coord, refmeasure
    r"""Coordinate system identifier, and the measure of its position axis.

    The measure of the cells between edges :math:`r_0 < r_1 < \dots` is

    .. math::

        m_j = c\,\bigl(T(r_{j+1}) - T(r_j)\bigr), \qquad T(r) = r^{d},

    with :math:`d` the dimension the position sweeps (1 for a slab, 2 for a
    cylinder, 3 for a sphere) and :math:`c` (1, :math:`\pi`,
    :math:`\tfrac43\pi`): a slab's length per unit transverse area, a
    cylinder's area per unit height, a sphere's volume. :math:`T` is the
    :class:`MeasureCoordinate` in which the measure is uniform. This is the
    one definition of the measure: :meth:`measure` evaluates it, and an
    interval's measure is its one-cell case.
    """

    CARTESIAN = "cartesian"
    CYLINDRICAL = "cylindrical"
    SPHERICAL = "spherical"

    @property
    def measure_coordinate(self) -> MeasureCoordinate:
        r"""The coordinate :math:`T(r) = r^{d}` in which this system's measure is uniform."""
        match self:
            case CoordSystem.CARTESIAN:
                return MeasureCoordinate(1)
            case CoordSystem.CYLINDRICAL:
                return MeasureCoordinate(2)
            case CoordSystem.SPHERICAL:
                return MeasureCoordinate(3)

    @property
    def measure_constant(self) -> float:
        r"""The constant :math:`c` of :math:`m_j = c\,(T(r_{j+1}) - T(r_j))`."""
        match self:
            case CoordSystem.CARTESIAN:
                return 1.0
            case CoordSystem.CYLINDRICAL:
                return np.pi
            case CoordSystem.SPHERICAL:
                return (4.0 / 3.0) * np.pi

    @property
    def angular_chart(self) -> AngularChart:
        r"""The chart in which a function on phase space reads its direction.

        The polar axis is the one direction a 1-D position distinguishes: the
        slab's normal :math:`\hat e_x`, the radial :math:`\hat e_r` of a
        cylinder or a sphere (column 0 in every case). The azimuth is measured
        from :math:`\hat e_z` on the slab and on the cylinder (column 2, the
        cylinder's axis); the sphere declares none (:class:`AngularChart`).
        """
        match self:
            case CoordSystem.CARTESIAN:
                return AngularChart(polar_axis=0, azimuth_reference=2)
            case CoordSystem.CYLINDRICAL:
                return AngularChart(polar_axis=0, azimuth_reference=2)
            case CoordSystem.SPHERICAL:
                return AngularChart(polar_axis=0, azimuth_reference=None)

    def boundary_points(self, r_0: float, r_R: float) -> tuple[float, ...]:
        r"""The boundary points of the interval :math:`[r_0, r_R]` in this system, inner first.

        Both ends on a slab, and on a hollow cylinder or sphere
        (:math:`r_0 > 0`); only :math:`r_R` on a solid one, whose centre
        :math:`r = 0` is an interior point of the region and carries no role.
        """
        if self is CoordSystem.CARTESIAN or r_0 > 0.0:
            return (r_0, r_R)
        return (r_R,)

    def measure(self, edges: np.ndarray) -> np.ndarray:
        r"""The measures :math:`c\,(T(r_{j+1}) - T(r_j))` of the cells between ``edges``."""
        return self.measure_constant * np.diff(self.measure_coordinate(edges))

    def measure_density(self, r: np.ndarray) -> np.ndarray:
        r"""The density :math:`c\,T'(r)` of :meth:`measure` in the position :math:`r`.

        The derivative of the one definition, so the two cannot drift. It is
        also the area of the level set at :math:`r` (the coarea formula, the
        position having unit gradient): :math:`4\pi r^2` on a sphere,
        :math:`2\pi r` per unit height on a cylinder, 1 per unit transverse
        area on a slab.
        """
        return self.measure_constant * self.measure_coordinate.derivative(r)


# ── 1-D formulas ─────────────────────────────────────────────────────

def compute_areas_1d(coord: CoordSystem, edges: np.ndarray) -> np.ndarray:
    """Face areas at each 1-D edge position.

    Parameters
    ----------
    coord : CoordSystem
        Coordinate system.
    edges : ndarray
        Shape ``(N+1,)``.
        Edge positions.

    Returns
    -------
    ndarray
        Shape ``(N+1,)``.
        Face area at every edge.
    """
    match coord:
        case CoordSystem.CARTESIAN:
            return np.ones_like(edges)
        case CoordSystem.CYLINDRICAL:
            return 2.0 * np.pi * edges
        case CoordSystem.SPHERICAL:
            return 4.0 * np.pi * edges**2
        case _:
            raise ValueError(f"Unknown coordinate system: {coord}")


# ── 2-D formulas ─────────────────────────────────────────────────────

def compute_volumes_2d(
    coord: CoordSystem,
    edges_x: np.ndarray,
    edges_y: np.ndarray,
) -> np.ndarray:
    """Cell volumes from 2-D edge positions.

    Parameters
    ----------
    coord : CoordSystem
        ``CARTESIAN`` for (x, y) or ``CYLINDRICAL`` for (r, z).
    edges_x : ndarray
        Shape ``(Nx+1,)``.
        Edge positions in x (or radial) direction.
    edges_y : ndarray
        Shape ``(Ny+1,)``.
        Edge positions in y (or axial) direction.

    Returns
    -------
    ndarray
        Shape ``(Nx, Ny)``.
        Volume of each cell.
    """
    match coord:
        case CoordSystem.CARTESIAN:
            dx = np.diff(edges_x)
            dy = np.diff(edges_y)
            return dx[:, np.newaxis] * dy[np.newaxis, :]
        case CoordSystem.CYLINDRICAL:
            # r-z geometry: V = pi * (r_out^2 - r_in^2) * dz
            dr2 = np.diff(edges_x**2)  # (Nr,)
            dz = np.diff(edges_y)       # (Nz,)
            return np.pi * dr2[:, np.newaxis] * dz[np.newaxis, :]
        case _:
            raise ValueError(
                f"2-D volumes not defined for {coord}; "
                f"use CARTESIAN or CYLINDRICAL"
            )
