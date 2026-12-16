r"""The orbit volume of a group acting on space: the density of the orbit space's measure, derived from the group.

A polar group :math:`G` acting on :math:`\mathbb{R}^d` has an orbit space :math:`\Sigma / W` (a section :math:`\Sigma` with its
Weyl group :math:`W`), and Lebesgue measure on :math:`\mathbb{R}^d` pushes forward onto the closed chamber
:math:`\Sigma \cap C` with the density :math:`\rho(x) = \mathrm{vol}(G \cdot x)`, the volume of the orbit through
:math:`x` (the coarea formula: the section is orthogonal to the orbits).  The orbit through :math:`x` is a copy of the
continuous translations :math:`U` times a compact piece, so the volume is stated per unit measure of :math:`U`; the compact
piece is :math:`|W|/2` copies of a sphere :math:`S^{p-1}` of radius :math:`r` (the distance from the rotation axis, or from
the origin) when the group rotates, and :math:`|W|` points when it does not.  Both cases are one formula,

.. math:: \rho(r) = c\,T'(r), \qquad T(r) = r^p, \qquad c = V_p\,|W|/2,

with :math:`p = 1 + (\text{generic orbit dimension}) - \dim U` and :math:`V_p` the volume of the unit ball of
:math:`\mathbb{R}^p` (:math:`V_0 = 1`, :math:`V_1 = 2`, :math:`V_p = V_{p-2}\,2\pi/p`): the sphere :math:`S^{p-1}` has area
:math:`p V_p`, and :math:`V_1 |W|/2 = |W|` counts the points.

This module imports :class:`~orpheus.geometry.coord.MeasureCoordinate` (the map :math:`T`) and nothing else from
:mod:`orpheus`; :mod:`~orpheus.geometry.coord` never imports it.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from orpheus.geometry.coord import MeasureCoordinate

__all__ = ["OrbitVolume", "unit_ball_volume"]


def unit_ball_volume(p: int) -> float:
    r"""The volume :math:`V_p` of the unit ball of :math:`\mathbb{R}^p`: :math:`V_0 = 1`, :math:`V_1 = 2`,
    :math:`V_p = V_{p-2}\,2\pi/p`."""
    if p < 0:
        raise ValueError(f"the unit ball has a dimension of at least 0, got {p}")
    v = 1.0 if p % 2 == 0 else 2.0
    for k in range(2 if p % 2 == 0 else 3, p + 1, 2):
        v = v * 2.0 * np.pi / k
    return v


@dataclass(frozen=True)
class OrbitVolume:  # concept: orbit | role: component | kind: element
    r"""The orbit volume :math:`\rho(r) = c\,T'(r)` of a group acting on space, per unit measure of its translations.

    ``exponent`` is :math:`p` (1, 2 or 3), ``constant`` is :math:`c`, and ``translation_rank`` is :math:`\dim U`, the
    dimension the volume is stated per unit measure of (per unit area on the slab, per unit height on the 1-D cylinder).
    Data, not a callable, so that it encodes; :meth:`at` and :meth:`cell_measures` each call the one definition of
    :math:`T`.
    """

    exponent: int
    constant: float
    translation_rank: int

    def __post_init__(self) -> None:
        MeasureCoordinate(self.exponent)
        if isinstance(self.constant, bool) or not isinstance(self.constant, (int, float)) or not (
            np.isfinite(self.constant) and self.constant > 0.0
        ):
            raise ValueError(f"the constant of an orbit volume is a finite positive number, got {self.constant!r}")
        if isinstance(self.translation_rank, bool) or not isinstance(self.translation_rank, int) or self.translation_rank < 0:
            raise ValueError(f"the translation rank is a dimension, got {self.translation_rank!r}")

    def at(self, r: np.ndarray) -> np.ndarray:
        r"""The density :math:`c\,T'(r)` at the radii ``r``."""
        return self.constant * MeasureCoordinate(self.exponent).derivative(r)

    def cell_measures(self, edges: np.ndarray) -> np.ndarray:
        r"""The measures :math:`c\,(T(b) - T(a))` of the cells between consecutive ``edges``."""
        return self.constant * np.diff(MeasureCoordinate(self.exponent)(edges))
