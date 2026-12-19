r"""The orbit volume of a group acting on space: the density of the orbit space's measure, derived from the group.

A polar group :math:`G` acting on :math:`\mathbb{R}^d` has an orbit space :math:`\Sigma / W` (a section :math:`\Sigma` with its
Weyl group :math:`W`), and Lebesgue measure on :math:`\mathbb{R}^d` pushes forward onto the closed chamber
:math:`\Sigma \cap C` with the density :math:`\rho(x) = \mathrm{vol}(G \cdot x)`, the volume of the orbit through
:math:`x` (the coarea formula: the section is orthogonal to the orbits).  The orbit through :math:`x` is a copy of the
continuous translations :math:`U` times a compact piece, so the volume is stated per unit measure of :math:`U`; the compact
piece is :math:`|W|/2` copies of a sphere :math:`S^{p-1}` of radius :math:`r` (the distance from the rotation axis, or from
the origin) when the group rotates, and :math:`|W|` points when it does not.  Both cases are one formula, the closed form of the area,

.. math:: \rho(r) = \frac{|W|}{2}\,S_{p-1}\,r^{p-1},

with :math:`p = 1 + (\text{generic orbit dimension}) - \dim U` and :math:`S_{p-1}` the area of the unit sphere :math:`S^{p-1} \subset
\mathbb{R}^p` (:math:`S_0 = 2`, :math:`S_1 = 2\pi`, :math:`S_{p-1} = S_{p-3}\,2\pi/(p-2)`): :math:`S_0 |W|/2 = |W|` counts the points.  The
density is also :math:`c\,T'(r)` with :math:`T(r) = r^p` and :math:`c = V_p\,|W|/2`, an identity (:math:`T' = p\,r^{p-1}` and
:math:`p V_p = S_{p-1}`, so :math:`V_p = S_{p-1}/p`) that is the derivation of the cell measures :math:`c\,(T(b) - T(a))`, the integral of the
area; the area itself is evaluated from the closed form.

This module imports :class:`~orpheus.geometry.coord.MeasureCoordinate` (the map :math:`T`) and nothing else from
:mod:`orpheus`; :mod:`~orpheus.geometry.coord` never imports it.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from orpheus.geometry.coord import MeasureCoordinate
from orpheus.values.scalars import parse_integer

__all__ = ["OrbitVolume", "unit_ball_volume", "unit_sphere_area"]


def unit_sphere_area(p: int) -> float:
    r"""The area :math:`S_{p-1}` of the unit sphere :math:`S^{p-1} \subset \mathbb{R}^p`: :math:`S_0 = 2` (two points), :math:`S_1 = 2\pi`,
    :math:`S_{p-1} = S_{p-3}\,2\pi/(p-2)`.

    Defined for :math:`p \ge 1`: the zero-dimensional space has no sphere (the recurrence would divide by zero), and a ball of it is its own arm
    in :func:`unit_ball_volume`. One recurrence serves the area and the volume, :math:`V_p = S_{p-1}/p`.
    """
    p = parse_integer(p, "unit_sphere_area", "the dimension p")
    if p < 1:
        raise ValueError(f"unit_sphere_area: the unit sphere S^(p-1) needs p >= 1, got {p}")
    a = 2.0 if p % 2 == 1 else 2.0 * np.pi
    for k in range(3 if p % 2 == 1 else 4, p + 1, 2):
        a = a * 2.0 * np.pi / (k - 2)
    return a


def unit_ball_volume(p: int) -> float:
    r"""The volume :math:`V_p = S_{p-1}/p` of the unit ball of :math:`\mathbb{R}^p`, from the same recurrence as :func:`unit_sphere_area`;
    :math:`V_0 = 1` is its own arm, the ball of the zero-dimensional space being one point."""
    p = parse_integer(p, "unit_ball_volume", "the dimension p")
    if p < 0:
        raise ValueError(f"the unit ball has a dimension of at least 0, got {p}")
    return 1.0 if p == 0 else unit_sphere_area(p) / p


@dataclass(frozen=True)
class OrbitVolume:  # concept: orbit | role: component | kind: element
    r"""The orbit volume :math:`\rho(r) = c\,T'(r)` of a group acting on space, per unit measure of its translations: the area of the orbit
    through the position :math:`r`, :math:`\rho(r) = (|W|/2)\,S_{p-1}\,r^{p-1}`.

    ``exponent`` is :math:`p` (1, 2 or 3), ``weyl_order`` is :math:`|W|`, and ``translation_rank`` is :math:`\dim U`, the
    dimension the volume is stated per unit measure of (per unit area on the slab, per unit height on the 1-D cylinder).
    The :attr:`constant` :math:`c = V_p |W| / 2` and the :attr:`area_constant` :math:`(|W|/2)\,S_{p-1} = p\,c` are derived from the first
    two, so a constant no group produces cannot be written.
    Data, not a callable, so that it encodes. :meth:`at` evaluates the closed form of the area; :meth:`cell_measures` integrates it through the
    one definition of :math:`T` (:class:`~orpheus.geometry.coord.MeasureCoordinate`).
    """

    exponent: int
    weyl_order: int
    translation_rank: int

    def __post_init__(self) -> None:
        MeasureCoordinate(self.exponent)
        if isinstance(self.weyl_order, bool) or not isinstance(self.weyl_order, int) or self.weyl_order < 1:
            raise ValueError(f"the order of the Weyl group is a positive integer, got {self.weyl_order!r}")
        if isinstance(self.translation_rank, bool) or not isinstance(self.translation_rank, int) or self.translation_rank < 0:
            raise ValueError(f"the translation rank is a dimension, got {self.translation_rank!r}")

    @property
    def constant(self) -> float:
        r"""The constant :math:`c = V_p\,|W|/2`."""
        return unit_ball_volume(self.exponent) * self.weyl_order / 2.0

    @property
    def area_constant(self) -> float:
        r"""The constant :math:`(|W|/2)\,S_{p-1}` of the orbit's area :math:`\rho(r) = (|W|/2)\,S_{p-1}\,r^{p-1}`; :math:`c` is this over :math:`p`."""
        return unit_sphere_area(self.exponent) * self.weyl_order / 2.0

    def at(self, r: np.ndarray) -> np.ndarray:
        r"""The density at the radii ``r``: the area of the orbit, :math:`(|W|/2)\,S_{p-1}\,r^{p-1}`.

        This is :math:`c\,T'(r)` with :math:`c = V_p|W|/2` and :math:`T' = p\,r^{p-1}` (the identity :math:`p V_p = S_{p-1}`), but it is evaluated
        from the closed form, so that the area is one rounded constant times one power and not the product of two rounded numbers.
        """
        return self.area_constant * np.asarray(r, dtype=float) ** (self.exponent - 1)

    def cell_measures(self, edges: np.ndarray) -> np.ndarray:
        r"""The measures :math:`c\,(T(b) - T(a))` of the cells between consecutive ``edges``."""
        return self.constant * np.diff(MeasureCoordinate(self.exponent)(edges))
