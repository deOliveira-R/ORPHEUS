r"""The panel basis: the space the emission density and the flux are represented in.

Each region :math:`[r_k, r_{k+1}]` of the body is cut into **panels**, graded
geometrically toward each end that is a wall or an interface, where the flux
has its boundary layer and its derivative singularities. A singular stratum
(a solid body's centre or axis) is not graded: the flux is even and smooth
there. On each panel the basis is the :math:`p + 1` nodal Lagrange functions
through the panel's Gauss-Legendre points, so it is discontinuous across
panel ends and no node lies on one; a coefficient is a value at a node, which
is what lets the dense pencil's single-sign test read coefficients as values.

**Even at a singular stratum.** On the panel whose lower end is the centre
or the axis, the Lagrange functions are polynomials in :math:`c^2` through
the squares of the same nodes: they span :math:`1, c^2, \dots, c^{2p}`.
A smooth function invariant under the stratum's isotropy :math:`O(d)` is a
smooth function of :math:`|x|^2` (Schwarz's theorem), so the flux there has
no odd mode, and an odd mode is what the basis would add: the line integral
of :math:`c^{2m+1}` is an Abel transform carrying a :math:`b^{2m+2}\log b`
term, which held the closed sphere's centre panel to algebraic convergence
in the impact parameter (measured 2026-10-06: 3.5e-8, 1.6e-10, 7.0e-13 at 8, 16,
32 points; the user's ruling the same day).

**The panel ends are a partition.** They are posed as a
:class:`~orpheus.geometry.chord.ConcentricPartition`, a refinement of the
body's with the same ends, so the geometric kernel's chord through it yields
every piece of every line, one slot per panel crossed, with its
cancellation-free length and its panel read from the slot's region code (the
user's ruling of 2026-10-06, P1 step (b) second rung).

**The mass matrix** is :math:`W_{ij} = \int u_i u_j\,\mathrm{d}V` in the
chart's volume measure, whose density in the orbit coordinate,
:math:`c\,d\,r^{d-1}`, is the kernel's derivative of the one definition of
the measure (:meth:`~orpheus.derivations.common.body_forms.BodyForms.measure_density`). The
integrand is a polynomial of degree at most :math:`4p + d - 1` (on the even
panel), so Gauss-Legendre with :math:`2p + 2` points on every panel
integrates every entry exactly.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from functools import cached_property
import operator
from typing import NamedTuple

import numpy as np
from scipy.linalg import block_diag

from orpheus.derivations.common.body_forms import BodyForms
from orpheus.derivations.common.quadrature import composite_gauss_legendre, gauss_legendre
from orpheus.geometry.chord import ConcentricPartition
from orpheus.values.content import ContentIdentity
from orpheus.values.scalars import canonical_reals

from .grading import graded_ends


def _on_stratum(forms: BodyForms, orbit_coordinate: np.ndarray) -> np.ndarray:
    """Whether each orbit coordinate is on the body's singular stratum (a solid body's centre or axis)."""
    return np.isin(orbit_coordinate, forms.strata)


def _even_coordinate(reference: np.ndarray) -> np.ndarray:
    r"""An even panel's coordinate :math:`(c/h)^2` from the reference :math:`x = 2c/h - 1`: :math:`((x + 1)/2)^2`.

    The one map for the points and the nodes, so the basis interpolates at its own nodes.
    """
    return ((reference + 1.0) / 2.0) ** 2


class _LagrangeTables(NamedTuple):
    r"""The two panel coordinates' Lagrange tables, indexed by the coordinate: 0 the reference, 1 the even one.

    Attributes
    ----------
    nodes:
        The nodes :math:`\xi_k`, ``(2, p + 1)``.
    others:
        For each function :math:`i`, the indices :math:`k \ne i`, ``(p + 1, p)``.
    spread:
        :math:`\xi_i - \xi_k` over those :math:`k`, ``(2, p + 1, p)``.
    """

    nodes: np.ndarray
    others: np.ndarray
    spread: np.ndarray


@dataclass(frozen=True, eq=False)
class PanelBasis(ContentIdentity):
    r"""Discontinuous nodal Lagrange panels of degree :math:`p` on a concentric body.

    Built by :meth:`of`. Node :math:`i` is the :math:`m`-th Gauss-Legendre point
    of panel :math:`P`, :math:`i = P(p + 1) + m`.

    **Identity is content** (:class:`~orpheus.values.content.ContentIdentity`):
    two bases on equal bodies at one degree are one basis, so a reference
    stage memoised on a basis keys on what it is, not on which object it is.

    **The coordinate word is held once.** The body's partition (:attr:`regions`) and the panel ends' partition
    (:attr:`partition`) are derived from the one table (:attr:`forms`, keyed on the word) through the partition's one
    door, :meth:`~orpheus.geometry.chord.ConcentricPartition.of`, so two partitions on two orbit spaces cannot be
    spelled (the orchestrator's ruling on W6's U6, 2026-12-16; no caller posed a basis, 0 of 24 constructions).

    Attributes
    ----------
    forms:
        The closed forms of the body's coordinate system (:class:`~orpheus.derivations.common.body_forms.BodyForms`).
    breakpoints:
        The body's breakpoints :math:`r_0 < \dots < r_n`.
    ends:
        The panel ends, a refinement of ``breakpoints`` with the same ends.
    degree:
        The polynomial degree :math:`p` on each panel.
    """

    forms: BodyForms
    breakpoints: tuple[float, ...]
    ends: tuple[float, ...]
    degree: int

    def __post_init__(self) -> None:
        object.__setattr__(self, "degree", operator.index(self.degree))  # one degree, one memo key
        coarse = canonical_reals(np.asarray(self.breakpoints, dtype=float), "the breakpoints")
        fine = canonical_reals(np.asarray(self.ends, dtype=float), "the panel ends")
        object.__setattr__(self, "breakpoints", tuple(coarse.tolist()))
        object.__setattr__(self, "ends", tuple(fine.tolist()))
        if fine[0] != coarse[0] or fine[-1] != coarse[-1] or not np.isin(coarse, fine).all():
            raise ValueError(
                f"the panel ends refine the body's breakpoints {tuple(coarse)} with the same ends; got {tuple(fine)}"
            )
        if self.degree < 0:
            raise ValueError(f"the panel degree is non-negative; got {self.degree}")

    @cached_property
    def regions(self) -> ConcentricPartition:
        """The body's partition."""
        return ConcentricPartition.of(self.forms.coord, self.breakpoints)

    @cached_property
    def partition(self) -> ConcentricPartition:
        """The panel ends' partition, a refinement of :attr:`regions` with the same ends."""
        return ConcentricPartition.of(self.forms.coord, self.ends)

    @classmethod
    def of(cls, forms: BodyForms, breakpoints: Sequence[float], degree: int, layers: int, ratio: float) -> "PanelBasis":
        r"""Panels of degree ``degree`` on the body of ``forms`` with ``breakpoints``, graded by ``layers`` layers of ratio
        ``ratio`` toward every wall and interface."""
        if layers < 0 or not 0.0 < ratio < 1.0:
            raise ValueError(f"grading takes layers >= 0 and a ratio in (0, 1); got {layers}, {ratio}")
        r = np.asarray(breakpoints, dtype=float)
        graded = ~_on_stratum(forms, r)
        ends = [r[0]]
        for k in range(len(r) - 1):
            ends += graded_ends(r[k], r[k + 1], graded[k], graded[k + 1], layers, ratio) + [r[k + 1]]
        return cls(forms, tuple(r.tolist()), tuple(float(e) for e in ends), degree)

    # ── the nodes ────────────────────────────────────────────────────────

    @cached_property
    def region_of_panel(self) -> np.ndarray:
        """The region holding each panel, ``(P,)``."""
        return self.partition.coarsening(self.regions)

    @property
    def n_panels(self) -> int:
        """The number :math:`P` of panels."""
        return self.partition.n_regions

    @property
    def per_panel(self) -> int:
        """The number :math:`p + 1` of functions on each panel."""
        return self.degree + 1

    @property
    def size(self) -> int:
        """The dimension :math:`N = P(p + 1)` of the basis."""
        return self.n_panels * self.per_panel

    @cached_property
    def _reference_nodes(self) -> np.ndarray:
        return gauss_legendre(-1.0, 1.0, self.per_panel).pts

    @cached_property
    def even(self) -> np.ndarray:
        r"""Whether each panel's functions are polynomials in :math:`c^2`, ``(P,)``: the panel whose lower end is a singular stratum."""
        return _on_stratum(self.forms, np.asarray(self.partition.breakpoints[:-1]))

    @cached_property
    def nodes(self) -> np.ndarray:
        """The orbit coordinate of each node, ``(N,)``, in panel order."""
        return composite_gauss_legendre(self.partition.breakpoints, self.per_panel).pts

    @property
    def panel(self) -> np.ndarray:
        """The panel of each node, ``(N,)``."""
        return np.repeat(np.arange(self.n_panels), self.per_panel)

    @property
    def region(self) -> np.ndarray:
        """The region of each node, ``(N,)``."""
        return self.region_of_panel[self.panel]

    def on_panels(self, per_region: np.ndarray) -> np.ndarray:
        """A per-region table ``(n, ...)`` read on each panel, ``(P, ...)``."""
        per_region = np.asarray(per_region)
        if per_region.shape[:1] != (self.regions.n_regions,):
            raise ValueError(
                f"a per-region table has one entry per region, leading shape ({self.regions.n_regions},); "
                f"got {per_region.shape}"
            )
        return per_region[self.region_of_panel]

    def on_nodes(self, per_region: np.ndarray) -> np.ndarray:
        """A per-region table ``(n, ...)`` read at each node, ``(N, ...)``: the coefficients of a per-region constant, exactly (the basis is nodal)."""
        return self.on_panels(per_region)[self.panel]

    # ── the functions ────────────────────────────────────────────────────

    def values(self, orbit_coordinate: np.ndarray, panel: np.ndarray) -> np.ndarray:
        r"""The :math:`p + 1` functions of ``panel`` at ``orbit_coordinate``, ``(..., p + 1)``.

        The Lagrange product form in the panel's coordinate, which is exact
        at a node (one-hot) and needs no division by a node distance. The
        coordinate is the reference :math:`x \in [-1, 1]`, or on an
        :attr:`even` panel :math:`[0, h]` its square :math:`(c/h)^2`, with the
        nodes squared alike.
        """
        ends = np.asarray(self.partition.breakpoints)
        panel = np.asarray(panel)
        a, b = ends[panel], ends[panel + 1]
        x = (2.0 * np.asarray(orbit_coordinate, dtype=float) - (a + b)) / (b - a)
        even = self.even[panel]
        x = np.where(even, _even_coordinate(x), x)
        even = np.broadcast_to(even, x.shape)
        nodes, others, spread = self._lagrange
        values = np.empty(x.shape + (self.per_panel,))
        # each coordinate's table applied to its own points, never gathered per point (26 % faster, `[M]` 2026-10-14,
        # ``scratch/characteristic_architecture/p3/speed/values_kind.py``)
        for kind, chosen in enumerate((~even, even)):
            if chosen.any():
                factors = (x[chosen][:, None] - nodes[kind])[:, others] / spread[kind]               # (q, p + 1, p)
                values[chosen] = factors.prod(axis=-1)
        return values

    def bound(self, radius: np.ndarray, panel: np.ndarray) -> np.ndarray:
        r"""A majorant of :math:`|u_i(c)|` over the functions of ``panel`` and every complex :math:`c` with :math:`|c| \le` ``radius``, ``(...)``.

        In the panel's coordinate :math:`|x| \le X`, :math:`X = (2|c| + |a + b|)/(b - a)`
        (on an :attr:`even` panel :math:`((X + 1)/2)^2`), and each Lagrange
        factor is bounded alone: :math:`|u_i| \le \prod_{k \ne i} (X + |\xi_k|)/|\xi_i - \xi_k|`.
        The bound of the integrand on a Bernstein ellipse that the node count of
        a piece reads (:func:`~.grading.gauss_nodes`).
        """
        ends = np.asarray(self.partition.breakpoints)
        panel = np.asarray(panel)
        a, b = ends[panel], ends[panel + 1]
        x = (2.0 * np.asarray(radius, dtype=float) + np.abs(a + b)) / (b - a)
        even = self.even[panel]
        x = np.where(even, _even_coordinate(x), x)
        nodes, others, spread = self._lagrange
        kind = even.astype(int)
        factors = (x[..., None] + np.abs(nodes[kind]))[..., others] / np.abs(spread[kind])          # (..., p + 1, p)
        return factors.prod(axis=-1).max(axis=-1)

    @cached_property
    def _lagrange(self) -> _LagrangeTables:
        r"""The Lagrange tables of the reference and the :attr:`even` coordinate. Built once, they leave :meth:`values` one product per point, which had been
        2.4 times slower rebuilding them at every point (`[M]` 2026-10-07,
        #586: 4e5 points of a three-region cylinder's basis).
        """
        reference = self._reference_nodes
        nodes = np.stack([reference, _even_coordinate(reference)])
        n = self.per_panel
        others = np.array([[k for k in range(n) if k != i] for i in range(n)], dtype=int).reshape(n, n - 1)
        spread = nodes[:, :, None] - nodes[:, others]
        return _LagrangeTables(nodes, others, spread)

    def columns(self, panel: np.ndarray) -> np.ndarray:
        """The basis indices of the functions of ``panel``, ``(..., p + 1)``."""
        return np.asarray(panel)[..., None] * self.per_panel + np.arange(self.per_panel)

    # ── the metric ───────────────────────────────────────────────────────

    @cached_property
    def mass(self) -> np.ndarray:
        r"""The Gram matrix :math:`W_{ij} = \int u_i u_j\,\mathrm{d}V`, ``(N, N)``, block-diagonal by panel."""
        return block_diag(*self.panel_mass)

    @cached_property
    def panel_mass(self) -> np.ndarray:
        r"""The diagonal blocks of :attr:`mass`, one per panel, ``(P, p + 1, p + 1)``."""
        points = 2 * self.per_panel
        coordinate, panel, weight = self._panel_rule(points)
        shape = (self.n_panels, points)
        u = self.values(coordinate, panel).reshape(*shape, self.per_panel)
        return np.einsum("Pqi,Pq,Pqj->Pij", u, weight.reshape(shape), u)

    def _panel_rule(self, points: int, steps: Sequence[float] = ()) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        r"""Gauss-Legendre with ``points`` per piece on the panel ends and ``steps``, in the chart's measure: each point, its panel and its weight."""
        ends = np.asarray(self.partition.breakpoints)
        inside = [step for step in steps if ends[0] < step < ends[-1]]
        rule = composite_gauss_legendre(np.union1d(ends, inside), points)
        panel = np.searchsorted(ends, rule.pts, side="right") - 1
        return rule.pts, panel, rule.wts * self.forms.measure_density(rule.pts)

    def project(
        self, function: Callable[[np.ndarray], np.ndarray], points: int, steps: Sequence[float] = ()
    ) -> np.ndarray:
        r"""The L2 projection :math:`W^{-1} \langle u_i, f \rangle` of a function of the orbit coordinate, ``(..., N)``.

        ``function`` maps the coordinates ``(q,)`` to its values ``(..., q)``;
        the load is integrated by Gauss-Legendre with ``points`` per piece, on
        the panel ends and the function's ``steps`` (where it jumps), in the
        chart's measure, the rule :attr:`mass` is built on. A function of the
        panel space is returned to rounding when ``points`` is at least
        :math:`2(p + 1)`, the rule then integrating its products with the
        basis as exactly as :attr:`mass` does: every per-region polynomial
        of degree :math:`p`, except on an :attr:`even` panel, whose space is
        the polynomials in :math:`c^2`. A per-region constant is read
        exactly by :meth:`on_nodes`.
        """
        coordinate, panel, weight = self._panel_rule(points, steps)
        tests = np.zeros((self.size, coordinate.size))                                # u_i(c_q) w_q, the load's functionals
        tests[self.columns(panel), np.arange(coordinate.size)[:, None]] = self.values(coordinate, panel) * weight[:, None]
        load = np.asarray(function(coordinate), dtype=float) @ tests.T
        per_panel = load.reshape(*load.shape[:-1], self.n_panels, self.per_panel, 1)
        return np.linalg.solve(self.panel_mass, per_panel).reshape(load.shape)       # panel by panel: a zero load stays exactly zero


__all__ = ["PanelBasis"]
