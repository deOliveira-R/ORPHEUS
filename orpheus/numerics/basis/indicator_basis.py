r"""Piecewise-constant (P0) indicator basis on a tensor-product cell partition.

The second concrete :class:`~orpheus.numerics.basis.base.Basis` — the box /
characteristic-function basis whose functions are the **cell indicators**

.. math::
   :label: indicator-basis-functions

   \phi_R(x) \;=\; \mathbf{1}_R(x) \;=\;
   \begin{cases} 1 & x \in R \\ 0 & \text{otherwise,} \end{cases}

one per cell :math:`R` of a tensor-product partition given by per-axis edge
arrays.  It is the trial (synthesis) side of the **spatial / energy
homogenisation Frame**, exactly as
:class:`~orpheus.numerics.basis.spherical_harmonic_basis.SphericalHarmonicBasis`
is the trial side of the angular Frame.  Binding it to a
:class:`~orpheus.numerics.measure.DiscreteMeasure` (a coarse mesh's
``volume_measure``) in a :class:`~orpheus.numerics.frame.FrameBase` makes the
fine→coarse projection that homogenises cross sections — flux-weighted
homogenisation is the Petrov-Galerkin case
(:class:`~orpheus.numerics.frame.PetrovGalerkinFrame`); see
:meth:`orpheus.sn.solution.Solution.homogenize`.

Why a basis at all (and why the *mesh* yields it)
=================================================

Homogenisation is the :math:`L^2(\phi V)`-orthogonal (Galerkin) projection of a
fine cross-section field onto the space of functions **piecewise-constant on the
coarse cells**.  That coarse space IS the span of the cell indicators
:eq:`indicator-basis-functions` — so the coarse mesh, viewed as a basis, is the
:math:`K` of Saad's :math:`(K, L)` projection pair.  The mesh does **not inherit**
:class:`Basis` (a :class:`Basis` is the *measure-free* half of a frame, but a mesh
carries the volume measure — inheriting would conflate the two roles); instead the
mesh *yields* this view, via ``mesh.indicator_basis()``, symmetric with how it
already yields ``mesh.volume_measure``.  The basis itself holds no mesh: it
holds the per-axis edge arrays and the
:class:`~orpheus.geometry.manifold.Manifold` they partition — a point set, not a
mesh — and reads its membership table from the geometry layer's
:class:`~orpheus.geometry.region_partition.RegionPartition`, which
:mod:`orpheus.numerics` may import.  (Why the manifold is a *required* field and not derived: see the
class's "Mesh-free is not manifold-free" note.)

The membership table is n-D by construction
-------------------------------------------

:meth:`evaluate` tabulates the indicators at sample points — a ``(N, n_cells)``
one-hot **membership table** ``T[i, R] = 1`` iff fine point ``i`` lies in coarse
cell ``R``.  It is read from the
:class:`~orpheus.geometry.region_partition.RegionPartition` the edges cut (one
level per axis), whose region index is the row-major flat index, in C / ``"ij"`` order — the *same* flat-cell
ordering ``DiscreteMeasure`` uses for its nodes
(``np.meshgrid(*centres, indexing="ij").ravel()``, see
:meth:`orpheus.transport.mesh.material_mesh.MaterialMesh.volume_measure`).  So the
table column index and the measure's node/weight index agree by construction, in
any dimension — there is no 1-D special case.

The dual factor is the identity; the Gram-inverse lives in the space metric
=========================================================================

For spherical harmonics the canonical-dual factor :math:`2\ell+1` is **analytic**
(measure-free), so it is folded into :meth:`reconstruct`.  For the indicator basis
the canonical dual of :math:`\mathbf{1}_R` is :math:`\mathbf{1}_R / m_R` with the
region mass :math:`m_R = \langle \mathbf{1}_R, \mathbf{1}_R\rangle_\mu =
\sum_{i\in R} w_i` — which is **measure-dependent**.  A :class:`Basis` is the
measure-free half of a frame, so a measure-dependent factor cannot live here:
:meth:`reconstruct` therefore uses the identity dual factor (it equals
:meth:`synthesize`, the plain broadcast), and the Gram-inverse normalisation
:math:`G^{-1} = \mathrm{diag}(1/m_R)` is applied **separately** by the coefficient
space's :meth:`~orpheus.numerics.space.FunctionSpace.apply_inverse_metric` (its
Moore–Penrose pseudo-inverse zeroes empty regions for free).  The orthogonal
projector onto the coarse space is the composite
:math:`R \circ G^{-1} \circ M` — broadcast ∘ inverse-Gram ∘ analysis — with the
inverse-Gram supplied by the bound measure, never by the basis.

References
----------

* Brenner, S. C. and Scott, L. R. (2008). *The Mathematical Theory of Finite
  Element Methods*, 3rd ed. Springer. §3.4 (P0 / piecewise-constant elements as a
  Galerkin trial space).
* Christensen, O. (2016). *An Introduction to Frames and Riesz Bases*, 2nd ed.
  Birkhäuser. §1 (the analysis/synthesis pair; the canonical dual frame
  :math:`\{S^{-1}\phi_k\}` whose factor is the inverse Gram).
* Hébert, A. (2009). *Applied Reactor Physics*. Polytechnique. §6 (flux-weighted
  cross-section homogenisation — the reactor-physics consumer of this projection).
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property

import numpy as np
from numpy.typing import NDArray

from orpheus.numerics.basis.base import Basis, GramStructure
from orpheus.numerics.coefficient_layout import CellLayout
from orpheus.geometry.manifold import Manifold
from orpheus.geometry.region_partition import Box, Level, LevelCuts, RegionPartition, Unbounded


__all__ = ["IndicatorBasis"]


@dataclass(frozen=True, eq=False)
class IndicatorBasis(Basis):  # concept: basis | role: arm | kind: morphism
    r"""Piecewise-constant cell-indicator basis on a tensor-product partition.

    Parameters
    ----------
    edges_per_axis : tuple[NDArray, ...]
        One finite, strictly increasing ``(n_a + 1,)`` array of cell edges per
        axis of ``partition_of`` — spatial coordinates, energy-group indices, or bare
        indices alike.  The cells are the tensor product of the per-axis
        intervals; cell count is :math:`\prod_a n_a`.  A 1-D partition passes a
        length-1 tuple ``(edges,)``.  Held as arrays, not a mesh.
    partition_of : Manifold
        The manifold these edges partition — :class:`~orpheus.geometry.manifold.RealSpace`
        for a spatial mesh, :class:`~orpheus.numerics.index_set.EnergyGroups` for a
        group structure, :class:`~orpheus.numerics.index_set.IndexSet` for a bare
        index axis.  **Required**, because the edge arrays cannot say it: an
        energy-group partition and a spatial-cell partition are the same array of
        floats and are not the same basis.  Read back through :attr:`domain`.

    Notes
    -----
    Frozen, ``eq=False`` (identity equality): the fields are NumPy arrays, which
    have no value equality usable by a dataclass; an :class:`IndicatorBasis` is a
    transient *view* a mesh yields, not a value compared for equality.  (Contrast
    :class:`SphericalHarmonicBasis`, whose sole field ``L`` IS its value identity.)

    Mesh-free is not manifold-free
    ------------------------------
    Holding edge ARRAYS rather than a mesh keeps the basis free of any mesh
    dependency, and a :class:`~orpheus.geometry.manifold.Manifold` is a
    point-set, not a mesh.
    What the array-only design lost was the basis's *identity*, and it lost it
    silently: before ``partition_of`` existed this class named its coefficient
    space ``f"L2[coarse_cells_R{ndim}]"``, asserting a SPATIAL manifold whatever
    it was actually partitioning, so a 2-group energy space and a 2-cell spatial
    space compared ``==`` **and** hash-equal.  ⭐ Every production caller already
    had the answer in scope — each builds its
    :class:`~orpheus.numerics.measure.DiscreteMeasure` within five lines and tags
    that correctly (``support="energy"``, ``"spatial_R1"``,
    ``f"index({label})"``) — so the manifold was not unavailable, only unasked.
    """

    edges_per_axis: tuple[NDArray, ...]
    partition_of: Manifold

    def __post_init__(self) -> None:
        r"""Refuse edges that cannot cut a partition, and a rank that disagrees with the manifold's width.

        Each axis holds a one-dimensional array of at least two finite edges that increase
        strictly (a ``nan`` edge fails the comparison and is refused with them), so that
        every axis has at least one cell and the end edges bound a box.

        A ``d``-axis tensor partition partitions a manifold whose points carry
        ``d`` coordinates, so ``ndim`` and
        :attr:`~orpheus.geometry.manifold.Manifold.ambient_dim` must agree.  This is what
        stops a 2-axis spatial partition from claiming the energy axis.

        ⚠ Deliberately the AMBIENT width and not a
        :meth:`~orpheus.geometry.manifold.Manifold.contains` check on the cell
        centres, which reads stronger and is wrong: `[M]` the single-region
        index partition ``[-0.5, n - 0.5]`` that ``frame.py``'s axis marginal
        ships has centre :math:`(n-1)/2`, not an integer, and
        :class:`~orpheus.numerics.index_set.IndexSet` admits only integers — so
        the stronger invariant refuses a correct production caller.  A partition
        is a partition of the manifold, not a set of points ON it
        (``vv-principles`` #16: never assert tighter than the type promises).
        """
        for axis, edges in enumerate(self.edges_per_axis):
            e = np.asarray(edges, dtype=float)
            if e.ndim != 1 or e.shape[0] < 2 or not np.all(np.isfinite(e)) or not np.all(np.diff(e) > 0.0):
                raise ValueError(
                    f"IndicatorBasis edges on every axis are a one-dimensional array of at "
                    f"least two finite values that increase strictly; axis {axis} holds "
                    f"{np.asarray(edges).tolist()!r}."
                )
        width = self.partition_of.ambient_dim
        if self.ndim != width:
            raise ValueError(
                f"IndicatorBasis has {self.ndim} partition axis/axes but "
                f"{self.partition_of.name} carries {width} coordinate(s): a "
                f"d-axis tensor partition partitions a d-coordinate manifold. "
                f"Pass one edge array per coordinate of partition_of, or name "
                f"the manifold these edges actually partition."
            )
        self.partition  # the partition's own constructor is the last door: every refusal fires here

    # ── Gram structure: disjoint cells ⟹ diagonal Gram ────────────────────
    @property
    def gram_structure(self) -> GramStructure:
        r"""DIAGONAL — the cell indicators have disjoint support (the frame's :attr:`~orpheus.numerics.frame.FrameBase.discrete_gram`)."""
        return GramStructure.DIAGONAL

    # ── Derived cell counts ───────────────────────────────────────────────
    @cached_property
    def cells_per_axis(self) -> tuple[int, ...]:
        r"""Cell count per axis :math:`(n_0, n_1, \ldots)` — the ``"ij"`` grid shape."""
        return self.partition.shape

    @property
    def n_cells(self) -> int:
        r"""Total cell count :math:`\prod_a n_a` (the coefficient-space dimension)."""
        return int(np.prod(self.cells_per_axis)) if self.cells_per_axis else 0

    @property
    def ndim(self) -> int:
        """Number of partition axes."""
        return len(self.edges_per_axis)

    @property
    def domain(self) -> Manifold:
        r"""The manifold the indicators are defined ON — what they EAT.

        Equal to :attr:`partition_of`, and that is a **theorem about indicator
        bases** rather than a restatement: :math:`\mathbf 1_R` is defined on the
        whole of the partitioned manifold (it is the map that answers *is this
        point in cell R*), so a partition's ambient set IS its indicators'
        domain.  For a basis whose functions live on less than the partitioned
        set the two would differ, which is why the ABC asks the question
        separately.
        """
        return self.partition_of

    # ── Tabulation (the only points-consuming method) ─────────────────────
    def evaluate(self, points: NDArray, /) -> NDArray:
        r"""Tabulate the cell indicators → the ``(N, n_cells)`` membership table.

        ``T[i, R] = 1`` iff sample point ``i`` lies in coarse cell ``R`` (zero
        otherwise) — a one-hot row per point.  The cell of a point is read by
        :meth:`~orpheus.geometry.region_partition.RegionPartition.locate` on the
        partition the edges cut (one level per axis, the interior edges as cuts, both
        ends open): a point on an interior edge joins the lower cell, and a point
        beyond an end edge stays in the end cell.  The cells are numbered in C /
        ``"ij"`` order, so the column index matches the cell ordering of a
        ``DiscreteMeasure`` over the same partition.

        Parameters
        ----------
        points : NDArray, shape ``(N,)`` or ``(N, d)``
            Sample coordinates (typically the fine-mesh cell centres from a
            measure's ``nodes``).  ``d`` must equal :attr:`ndim`.

        Returns
        -------
        NDArray, shape ``(N, n_cells)``
            The one-hot membership table.

        Raises
        ------
        ValueError
            If the points have the wrong shape, or if a point is not finite
            (it lies in no cell).
        """
        pts = np.asarray(points, dtype=float)
        if pts.ndim == 1:
            pts = pts[:, None]
        if pts.ndim != 2 or pts.shape[1] != self.ndim:
            raise ValueError(
                f"IndicatorBasis.evaluate expects points of shape (N,) or "
                f"(N, {self.ndim}); got {np.asarray(points).shape}."
            )
        flat_cell = self.partition.locate(pts)
        table = np.zeros((pts.shape[0], self.n_cells))
        table[np.arange(pts.shape[0]), flat_cell] = 1.0
        return table

    @cached_property
    def partition(self) -> RegionPartition:
        r"""The partition the edges cut, derived once from the edges the basis holds.

        One level per axis, the interior edges as cuts and both ends open, inside the box of the first and last edge.
        """
        edges = [np.asarray(e, dtype=float) for e in self.edges_per_axis]
        factors = tuple(
            LevelCuts(Level.axis(a), tuple(float(c) for c in e[1:-1]), Unbounded(), Unbounded())
            for a, e in enumerate(edges)
        )
        box = Box(tuple(float(e[0]) for e in edges), tuple(float(e[-1]) for e in edges))
        return RegionPartition(factors, box)

    # ── Table contractions (the Frame caches the table, delegates here) ───
    def _synthesize(self, coefficients: NDArray, table: NDArray, /) -> NDArray:
        r"""Naked synthesis :math:`S_0(c)_i = \sum_R \mathbf{1}_R(x_i)\, c_R`.

        Broadcasts each cell's coefficient onto the points it contains — the
        piecewise-constant field.  Measure-free.
        """
        return np.einsum("nR,R...->n...", table, coefficients)

    def _analyze(
        self, values: NDArray, table: NDArray, weights: NDArray, /,
    ) -> NDArray:
        r"""Analysis :math:`(M f)_R = \sum_{i\in R} w_i\, f(x_i)` — the region integral.

        The W-weighted projection onto the indicators: each coefficient is the
        ``weights``-weighted sum of ``values`` over the cell's points.  With the
        volume measure ``weights = V_i`` this is :math:`\int_R f\,\mathrm{d}V`;
        trailing axes (group, …) ride the einsum unchanged.
        """
        return np.einsum("n,nR,n...->R...", weights, table, values)

    def _analyze_transpose(
        self, coefficients: NDArray, table: NDArray, weights: NDArray, /,
    ) -> NDArray:
        r"""Representation transpose :math:`(M^\top c)_i = w_i \sum_R \mathbf{1}_R(x_i)\, c_R`.

        The matrix transpose of :meth:`analyze` (:math:`= w_i \cdot S_0`) — the
        quadrature-weighted broadcast.  The metric-aware adjoint machinery combines
        it with the domain/codomain Gram to form the Hilbert adjoint, so the
        Frame's analysis face gets ``.H`` for free.
        """
        return np.einsum("n,nR,R...->n...", weights, table, coefficients)

    def _reconstruct(self, coefficients: NDArray, table: NDArray, /) -> NDArray:
        r"""Reconstruction :math:`R`: coefficients → values, identity dual factor.

        For the indicator basis the canonical-dual factor :math:`1/m_R` (region
        mass) is **measure-dependent**, so it cannot be folded into this
        measure-free method (see the module docstring): :meth:`reconstruct` is the
        plain broadcast (:math:`d_R = 1`), equal to :meth:`synthesize`.  The
        Gram-inverse normalisation is applied separately by the coefficient space's
        :meth:`~orpheus.numerics.space.FunctionSpace.apply_inverse_metric`; the
        coarse-space projector is the composite :math:`R \circ G^{-1} \circ M`.
        """
        return np.einsum("nR,R...->n...", table, coefficients)

    def _reconstruct_transpose(self, values: NDArray, table: NDArray, /) -> NDArray:
        r"""Representation transpose :math:`(R^\top v)_R = \sum_{i\in R} v_i`, identity dual factor.

        The matrix transpose of :meth:`reconstruct` (:math:`d_R = 1`); the naked
        analysis :math:`S_0^\top`.  Measure-free, symmetric with :meth:`reconstruct`.
        """
        return np.einsum("nR,n...->R...", table, values)

    @property
    def layout(self) -> CellLayout:
        r"""One coefficient per coarse cell, flat ``(n_cells,)``, carrying the
        partition's edges (ruling 81; the cells are the partition's atoms, so
        two partitions with shifted edges index two spaces, ruling 71)."""
        return CellLayout(self.edges_per_axis)

    @property
    def coefficient_weights(self) -> None:
        r"""``None``: the coarse coefficient space is the COUNTING measure.

        Euclidean (no intrinsic metric): the indicator basis is **measure-free**,
        so its Gram :math:`\mathrm{diag}(m_R)` exists only against a bound measure
        (the frame's :attr:`~orpheus.numerics.frame.FrameBase.discrete_gram`), not as a standalone basis property — unlike the
        analytic spherical-harmonic Gram.  The frame installs the Hilbert-adjoint
        metric itself: :func:`~orpheus.numerics.frame_faces.basis_space`
        dresses this space with the measured Parseval inverse :math:`1/m_R`
        (F-0; exactly zero on empty regions).  Other consumers install their own
        diagonals from the bound measure the same way (e.g. homogenisation's
        flux·volume region masses :math:`\Phi_R` on
        :meth:`~orpheus.numerics.frame_faces.CrossGramInverse.of`, via
        :func:`dataclasses.replace`).
        """
        return None
