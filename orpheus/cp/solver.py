"""Collision probability (CP) method for neutron transport.

Solves the multi-group neutron transport equation using the collision
probability method.  The mesh's boundary faces carry roles (a deck, or an
integer tag), and the tags are bound to exterior conditions by the
``boundary_conditions`` keyword of :class:`CPMesh` and :func:`solve_cp`; CP's
table, :data:`CP_REALIZERS`, admits the white wall at unit weight (isotropic
re-entry, the infinite lattice) and the empty network (vacuum), and the mirror
the slab kernel images at its left face.

The geometry-specific kernel is encapsulated in :class:`CPMesh`, an
augmented geometry that holds a one-axis :class:`~orpheus.mesh.structured.StructuredMesh` and
provides :meth:`~CPMesh.compute_pinf_group`.  Three coordinate systems
are supported:

* **Cartesian** (slab) — E₃ exponential-integral kernel.
* **Cylindrical** (Wigner-Seitz pin) — Ki₃/Ki₄ Bickley-Naylor kernel.
* **Spherical** (shell) — exponential kernel with y-weighted quadrature.

All share the same power iteration via :class:`CPSolver`.

Two solver modes are available:

* **Jacobi** (default) — computes the scattering source from the
  previous iteration's flux for all groups simultaneously.  Simple,
  no inner iterations.
* **Gauss-Seidel** — sweeps group-by-group from fast to thermal,
  using the updated flux from already-processed groups.  Within each
  group, inner iterations converge the within-group scattering.
  Converges faster for problems with strong thermal self-scatter.

.. seealso:: :ref:`theory-collision-probability` — Key Facts, equations, gotchas.
"""

from __future__ import annotations

import functools
import operator
import time
from dataclasses import dataclass, field
from collections.abc import Mapping, Sequence
from typing import Callable, ClassVar, assert_never

import numpy as np

from orpheus.geometry.face import Face
from orpheus.transport.kernels import N2N_MULTIPLICITY
from scipy.special import expn

from orpheus.data.macro_xs.mixture import Mixture
from orpheus.data.cell_xs import CellXS, assemble_cell_xs
from orpheus.geometry import CoordSystem
from orpheus.geometry.chord import ConcentricPartition
from orpheus.geometry.deck import DeckTransformation, FacePairing, MirrorDeck, TranslationDeck
from orpheus.geometry.manifold import Interval, ManifoldMap
from orpheus.mesh.structured import StructuredMesh
from orpheus.numerics.bickley import ki3
from orpheus.numerics.generating_measure import LEGENDRE
from orpheus.numerics.measure import DiscreteMeasure
from orpheus.transport.boundary_conditions import (
    Admission,
    BoundaryCondition,
    BoundaryConditions,
    DeckRealizer,
    DiffuseChain,
    FaceSite,
    Realized,
    RealizerTable,
    RefusalAxis,
    Refused,
    RefusingRealizer,
    ResponseRealizer,
    SiteClass,
    SpecularChain,
    StateCone,
    WallCondition,
    ZeroNetwork,
)
from orpheus.transport.method import Mesh1DMethodMesh
from orpheus.numerics.evidence import NotYet
from orpheus.numerics.convergence import (
    IterationBudget,
    IterationRecord,
    StoppingCriterion,
    warn_if_unconverged,
)
from orpheus.numerics.eigenvalue import power_iteration


# ═══════════════════════════════════════════════════════════════════════
# Parameters and result container
# ═══════════════════════════════════════════════════════════════════════

@dataclass
class CPParams:  # concept: hub | role: weld | kind: element | welded: hub, strategy, quadrature
    """Solver parameters for the collision probability method."""

    max_outer: int = 500
    keff_tol: float = 1e-6
    flux_tol: float = 1e-5
    # n_ki_table, ki_max: inert, retained for backwards compatibility (see #94); the
    # cylinder kernel is the fixed Chebyshev interpolant of orpheus.numerics.bickley,
    # whose bound is its own ``_KI3_TAU_MAX``.
    n_ki_table: int = 20000
    ki_max: float = 50.0
    n_quad_y: int = 64
    solver_mode: str = "jacobi"    # "jacobi" or "gauss_seidel"
    inner_tol: float = 1e-8        # convergence for inner iterations (GS only)
    max_inner: int = 100           # max inner iterations per group (GS only)


@dataclass
class CPResult:  # concept: solution | role: twin | kind: record
    """Results of a collision probability calculation."""

    keff: float
    keff_history: list[float]
    flux: np.ndarray
    flux_fuel: np.ndarray
    flux_clad: np.ndarray
    flux_cool: np.ndarray
    geometry: object
    eg: np.ndarray | None  # (ng+1,) energy boundaries, or None for synthetic XS
    elapsed_seconds: float

    record: IterationRecord
    """The iteration tree this solve actually ran (#340 N4).

    Ask :attr:`~orpheus.numerics.convergence.IterationRecord.fully_converged`
    to learn whether the returned eigenvalue can be trusted — it answers for
    the outer AND every inner beneath it, which a single ``converged`` flag
    structurally cannot (#340 F1).  Under Gauss-Seidel the children are the
    per-group inner solves, one per (outer, group); under the default Jacobi
    mode there is no inner level and the tree is one deep.
    """

    residual_history: list[float] = field(default_factory=list)

    # ⛔ ``n_inner`` — an ``(n_outer, ng)`` count array — was retired here on
    # 2026-08-11 (#340 N4).  It was a LOSSY projection of ``record.children``:
    # the same counts, minus the residual trajectory that produced them, minus
    # which level bound, minus what to set.  Consumers read the children
    # instead, and the group is in each child's LABEL, so nothing has to agree
    # on an axis order any more.


# ═══════════════════════════════════════════════════════════════════════
# Helper functions (module-level, used by CPMesh)
# ═══════════════════════════════════════════════════════════════════════

def _e3(x):
    """Vectorised E_3(x) = integral_0^1 mu exp(-x/mu) dmu."""
    return expn(3, np.maximum(x, 0.0))


def _composite_gauss_legendre(partition: ConcentricPartition, n_per_panel: int) -> DiscreteMeasure:
    r"""The composite Gauss-Legendre rule on the panels between consecutive ``breakpoints``: the direct sum of the panels' rules, each pushed
    forward along the inclusion of its panel into ``Interval(breakpoints[0], breakpoints[-1])``.

    The panels are those of ``partition.breakpoints`` (at least two, finite, strictly increasing, ``r_0 >= 0``: the partition's own precondition, stated by the type).
    Laws: (b) ``nodes.shape == weights.shape == ((len(breakpoints) - 1) * n_per_panel,)``; (c) the nodes are strictly increasing and panel ``k``
    lies in ``[b_k, b_{k+1}]``; (d) exact PER PANEL: for ``f`` a polynomial of degree at most ``2 * n_per_panel - 1`` on each panel,
    ``weights @ f(nodes)`` equals the integral over ``[b_0, b_last]`` to rounding.
    """
    breakpoints = partition.breakpoints
    whole = Interval(breakpoints[0], breakpoints[-1])
    panels = (LEGENDRE.on(lo, hi).gauss(n_per_panel) for lo, hi in zip(breakpoints[:-1], breakpoints[1:]))
    return functools.reduce(
        operator.add, (m.pushforward(ManifoldMap(domain=m.support, codomain=whole, apply=lambda x: x)) for m in panels)
    )


# ═══════════════════════════════════════════════════════════════════════
# CPMesh — augmented geometry for the collision probability method
# ═══════════════════════════════════════════════════════════════════════

#: What a CP boundary realizer returns: the transform :math:`P_{\rm cell} \mapsto P_\infty` of one face's closure, given the cell collision
#: probability matrix and the group's total cross section (the shape the retired string registry's factories returned).
CPClosure = Callable[[np.ndarray, np.ndarray], np.ndarray]

#: CP's realizer table. ``NONNEGATIVE_FLUX``: CP's trace is a flux, so a negative return fraction (zero flux) meets the table's unregistered-unit
#: door as a state-cone refusal. ``unregistered_issue=654``: the table holds only what the retired string registry held (``white`` and
#: ``vacuum``), and #654 tracks the rest. The realizers register below the mesh class (the white closure is a method of the mesh) and the
#: table is sealed on the last line of that block.
CP_REALIZERS: RealizerTable["CPMesh", CPClosure] = RealizerTable(
    "cp", state_cone=StateCone.NONNEGATIVE_FLUX, unregistered_issue=654,
)


class CPMesh(Mesh1DMethodMesh[CPClosure]):  # concept: hub | role: weld | kind: element | welded: hub, quadrature, inverse, realized
    r"""Augmented geometry for the collision probability method.

    Holds a one-axis :class:`~orpheus.mesh.structured.StructuredMesh` and adds the CP-specific
    kernel, quadrature, and :meth:`compute_pinf_group` method.  The
    kernel is selected automatically based on the mesh coordinate system:

    * **Cartesian** — E₃ kernel (slab), scalar computation.
    * **Cylindrical** — Ki₃ kernel, y-quadrature with chord half-lengths.
    * **Spherical** — exp(-τ) kernel, y-quadrature with y-weighted chords.

    Parameters
    ----------
    mesh : StructuredMesh or Mesh1D
        The mesh of the body; its boundary faces carry a role each (a deck, or an integer tag).
    params : CPParams, optional
        Solver parameters (quadrature order, etc.).
    boundary_conditions : BoundaryConditions or mapping of int to BoundaryCondition, optional
        The exterior condition of each tag the mesh's faces carry (keyword-only, default none: a mesh with an unbound tag is
        refused, naming the tag).

    Attributes
    ----------
    binding : Binding
        The declared conditions joined to the mesh's faces (:func:`~orpheus.transport.boundary_conditions.bind`).
    boundary_realizers : RealizerTable
        :data:`CP_REALIZERS`, the one door that admits and realizes a declaration on a face.
    bc : dict[str, CPClosure]
        Per-face realized closures, keyed by face name; the outer face's is the :math:`P_{\rm cell} \to P_\infty` transform
        :meth:`compute_pinf_group` applies.
    structured : StructuredMesh
        The mesh every read of the method goes to.
    """

    #: The method's realizer table (the ``SNProblem.boundary_realizers`` precedent).
    boundary_realizers: ClassVar[RealizerTable] = CP_REALIZERS

    def __init__(
        self,
        mesh: object,
        params: CPParams | None = None,
        *,
        boundary_conditions: BoundaryConditions | Mapping[int, BoundaryCondition] = BoundaryConditions.empty(),
    ) -> None:
        self._adopt(mesh)
        self.params = params or CPParams()

        match self.coord:
            case CoordSystem.CARTESIAN:
                self._setup_slab()
            case CoordSystem.CYLINDRICAL:
                self._setup_cylindrical()
            case CoordSystem.SPHERICAL:
                self._setup_spherical()
            case _:
                raise ValueError(f"CP not implemented for {self.coord}")

        # Join the declared conditions to the mesh's faces (its roles and colouring symmetry, read inside ``bind``), then realize the
        # binding through the ONE shared body: it admits every face (a refusal raises ``BoundaryRefused`` here, at construction).
        self._bind_and_realize(boundary_conditions)

    # ── Setup methods ─────────────────────────────────────────────────

    def _setup_slab(self) -> None:
        """Slab: E₃ kernel, no y-quadrature."""
        self._chords = None
        self._y_wts = None
        self._kernel: Callable | None = None
        self._kernel_zero = None

    def _setup_radial_quadrature(self) -> None:
        """Shared: build y-quadrature and chord half-lengths for
        cylindrical or spherical meshes."""
        p = self.params
        partition = ConcentricPartition.of(self.coord, tuple(self.structured.edges_along(0).tolist()))
        lines = partition.lines
        rule = _composite_gauss_legendre(partition, p.n_quad_y)
        pts, wts = rule.nodes, rule.weights
        # The fibre of the line space over the direction e_x, normal to the axis (|P Omega| = 1): its coordinate is the
        # impact parameter y, its density 2 on the cylinder (the two lines at +-y) and 2 pi y on the sphere (#578), and its
        # representative line at y runs along e_x through y e_y.
        fibre = lines.over(np.array([1.0, 0.0, 0.0]))
        self._y_pts = pts
        self._y_wts = wts * fibre.density(pts[:, None])
        line = fibre.lines(pts[:, None])
        n = partition.n_regions
        self._chords = partition.chord(line).slot_length[..., -n:].T  # outbound half: regions 0..n-1, shape (n, n_y)

    def _setup_cylindrical(self) -> None:
        """Cylindrical: canonical Ki_3 kernel + y-quadrature.

        The kernel is :func:`orpheus.numerics.bickley.ki3`, the Chebyshev
        interpolant of ``exp(τ)·Ki_3(τ)``; the reference derivation holds a
        twin copy of the same interpolant. Accuracy about :math:`10^{-6}`
        absolute (cf legacy cumulative-sum tabulation at about :math:`10^{-3}`)."""
        self._setup_radial_quadrature()
        n_y = len(self._y_pts)
        self._kernel = ki3
        self._kernel_zero = ki3(np.zeros(n_y))

    def _setup_spherical(self) -> None:
        """Spherical: exp(-τ) kernel + y-weighted quadrature."""
        self._setup_radial_quadrature()
        # Kernel F(τ) = exp(-τ)
        self._kernel = lambda tau: np.exp(-tau)
        self._kernel_zero = np.ones(len(self._y_pts))

    # ── P_inf computation ─────────────────────────────────────────────

    def compute_pinf_group(self, sig_t_g: np.ndarray) -> np.ndarray:
        """Compute the infinite-lattice P_inf matrix for one energy group.

        Parameters
        ----------
        sig_t_g : ndarray
            Shape ``(N,)``.
            Total macroscopic cross section per cell for this group.

        Returns
        -------
        ndarray
            Shape ``(N, N)``.
            Infinite-lattice collision probability matrix.
        """
        match self.coord:
            case CoordSystem.CARTESIAN:
                rcp = self._compute_slab_rcp(sig_t_g)
            case _:
                rcp = self._compute_radial_rcp(sig_t_g)

        P_cell = self._normalize_rcp(rcp, sig_t_g)
        return self.bc[Face(0, +1)](P_cell, sig_t_g)

    def _compute_slab_rcp(self, sig_t_g: np.ndarray) -> np.ndarray:
        """Reduced collision probabilities for slab geometry (E₃ kernel).

        Returns rcp[i,j] = Σ_t(i) · V(i) · P_cell(i,j) (un-normalized).
        """
        N = self.structured.shape[0]
        t = self.structured.widths_along(0)
        tau = sig_t_g * t

        # Optical boundary positions
        bnd_pos = np.concatenate(([0.0], np.cumsum(tau)))

        rcp = np.zeros((N, N))

        for i in range(N):
            sti = sig_t_g[i]
            tau_i = tau[i]
            if sti <= 0:
                continue

            # Self-same collision: Σ_t·V - (F(0) - F(τ_i))
            rcp[i, i] += sti * t[i] - (0.5 - _e3(tau_i))

            for j in range(N):
                tau_j = tau[j]

                # Direct path gap (optical distance between regions)
                if j > i:
                    gap_d = bnd_pos[j] - bnd_pos[i + 1]
                elif j < i:
                    gap_d = bnd_pos[i] - bnd_pos[j + 1]
                else:
                    gap_d = None

                if gap_d is not None:
                    gap_d = max(gap_d, 0.0)
                    dd = (_e3(gap_d) - _e3(gap_d + tau_i)
                          - _e3(gap_d + tau_j) + _e3(gap_d + tau_i + tau_j))
                else:
                    dd = 0.0

                # Reflected path (via centre symmetry plane)
                gap_c = bnd_pos[i] + bnd_pos[j]
                dc = (_e3(gap_c) - _e3(gap_c + tau_i)
                      - _e3(gap_c + tau_j) + _e3(gap_c + tau_i + tau_j))

                rcp[i, j] += 0.5 * (dd + dc)

        return rcp

    def _compute_radial_rcp(self, sig_t_g: np.ndarray) -> np.ndarray:
        """Reduced collision probabilities for radial geometries.

        Shared by cylindrical (Ki₃ kernel) and spherical (exp kernel).
        The kernel and y-quadrature weights are set during setup.

        Returns rcp[i,j] = Σ_t(i) · V(i) · P_cell(i,j) (un-normalized).
        """
        N = self.structured.shape[0]
        chords = self._chords
        y_wts = self._y_wts
        kernel = self._kernel
        kernel_zero = self._kernel_zero
        # Invariant: this method is reached only for cylindrical/spherical
        # meshes (see ``compute_pinf_group``'s coord match), for which
        # ``_setup_radial_quadrature`` + the radial setup populate all four
        # attributes.  The slab path sets them to None but never calls here.
        # The guard makes that invariant explicit to both readers and the
        # type checker, and raises (not dead code) if a future caller ever
        # routes a non-radial mesh through this path.
        if (chords is None or y_wts is None
                or kernel is None or kernel_zero is None):
            raise RuntimeError(
                "_compute_radial_rcp requires radial-quadrature setup "
                "(chords, y-weights, kernel); this mesh has none. It must "
                "only be called for cylindrical or spherical geometries."
            )
        n_y = len(y_wts)

        tau = sig_t_g[:, None] * chords  # (N, n_y)

        # Optical boundary positions at each y-line
        bnd_pos = np.zeros((N + 1, n_y))
        for k in range(N):
            bnd_pos[k + 1, :] = bnd_pos[k, :] + tau[k, :]

        rcp = np.zeros((N, N))

        for i in range(N):
            tau_i = tau[i, :]
            sti = sig_t_g[i]
            if sti == 0:
                continue

            # Self-same collision
            self_same = 2.0 * chords[i, :] - (2.0 / sti) * (
                kernel_zero - kernel(tau_i)
            )
            rcp[i, i] += sti * np.dot(y_wts, self_same)

            for j in range(N):
                tau_j = tau[j, :]

                # Direct path gap
                if j > i:
                    gap_d = bnd_pos[j, :] - bnd_pos[i + 1, :]
                elif j < i:
                    gap_d = bnd_pos[i, :] - bnd_pos[j + 1, :]
                else:
                    gap_d = None

                if gap_d is not None:
                    gap_d = np.maximum(gap_d, 0.0)
                    dd = (kernel(gap_d) - kernel(gap_d + tau_i)
                          - kernel(gap_d + tau_j)
                          + kernel(gap_d + tau_i + tau_j))
                else:
                    dd = np.zeros(n_y)

                # Reflected path
                gap_c = bnd_pos[i, :] + bnd_pos[j, :]
                dc = (kernel(gap_c) - kernel(gap_c + tau_i)
                      - kernel(gap_c + tau_j)
                      + kernel(gap_c + tau_i + tau_j))

                rcp[i, j] += np.dot(y_wts, dd + dc)

        return rcp

    def _normalize_rcp(
        self, rcp: np.ndarray, sig_t_g: np.ndarray,
    ) -> np.ndarray:
        """Normalize rcp to get P_cell: P_cell[i,:] = rcp[i,:] / (Σ_t·V)."""
        N = self.structured.shape[0]
        V = self.structured.volumes
        P_cell = np.zeros((N, N))
        for i in range(N):
            denom = sig_t_g[i] * V[i]
            if denom > 0:
                P_cell[i, :] = rcp[i, :] / denom
        return P_cell

    def _apply_white_bc(
        self, P_cell: np.ndarray, sig_t_g: np.ndarray,
    ) -> np.ndarray:
        """Apply white boundary condition to get P_inf.

        P_inf = P_cell + P_out ⊗ P_in / (1 - P_inout)

        Works for all coordinate systems because the mesh's volumes and
        outer area encode the geometry correctly.
        """
        V = self.structured.volumes
        S_cell = self.structured.areas[-1]

        P_out = np.maximum(1.0 - P_cell.sum(axis=1), 0.0)
        P_in = sig_t_g * V * P_out / S_cell
        P_inout = max(1.0 - P_in.sum(), 0.0)

        P_inf = P_cell.copy()
        if P_inout < 1.0:
            P_inf += np.outer(P_out, P_in) / (1.0 - P_inout)

        return P_inf


# ── CP's realizers: the table of the closures CP computes ────────────

def _vacuum_closure(P_cell: np.ndarray, sig_t_g: np.ndarray) -> np.ndarray:
    """Vacuum: escaped neutrons are lost (no re-entry); :math:`P_\\infty = P_{\\rm cell}` (rows sum to less than 1 for optically thin cells)."""
    return P_cell.copy()


def _kernel_mirror(P_cell: np.ndarray, sig_t_g: np.ndarray) -> np.ndarray:
    """The mirror at a slab's left face: the E₃ kernel's image term already puts it in :math:`P_{\\rm cell}`, so the closure is the identity."""
    return P_cell


def _is_slab_left(site: FaceSite) -> bool:
    """Whether ``site`` is a slab's left face, where CP's kernel images a mirror whatever is declared."""
    return site.site_class is SiteClass.CART and site.face == Face(0, -1)


def _dropped_face(site: FaceSite) -> Refused | None:
    r"""The refusal of the faces CP's closure never reads, or ``None`` at a face it does (#513, the migrated guard ``_refuse_a_law_cp_drops``).

    **SCOPE-BOUNDARY[guard]** — machinery: a CP transform that reads the inner / left face law (#513).
    ruling: the user, 2026-09-29, P1 step 2 of ``.claude/plans/reference_cache.md`` (spec S3.12); dissolved into admission by
    ``.claude/plans/wave2_boundary_carve.md`` section 4.2, the face-keyed CP column.
    revisit: CP's campaign (the direction of development takes CP after SN, diffusion and the baseline).

    CP resolves only the outer face. On a slab the kernel's image term puts a mirror at the left face whatever is declared there
    (``[M]`` 2026-09-25: a white, vacuum or undeclared left law gave ``k = 1.8749980808246423`` to all 16 digits; ``[M]`` 2026-09-30:
    CP declared white|white 1.212883, SN reflective|white 1.212884, SN white|white 1.212537), so the slab CP computes is the half of
    a symmetric slab and only the mirror it computes is admitted there. On a hollow cylinder or sphere what CP realizes at the inner
    surface is not established, so no inner declaration is admitted. CP does NOT call
    :func:`~orpheus.transport.boundary_conditions.hollow_inner_refusal`: that is the #511 refusal of the methods whose trace omits the
    inner face, and CP has its own inner-surface geometry.
    """
    if site.site_class is SiteClass.RAD_INNER:
        return Refused(
            RefusalAxis.PLUMBING,
            "CP reads only the outer face of a hollow body: the declared inner condition would be dropped",
            513,
        )
    if _is_slab_left(site):
        return Refused(
            RefusalAxis.PLUMBING,
            "CP's slab kernel puts a mirror at the left face whatever is declared there: the declared left condition would be "
            "replaced by a mirror (declare the left face a MirrorDeck: the slab CP computes is half of a symmetric slab)",
            513,
        )
    return None


class _CPFaces(ResponseRealizer):  # concept: realizer | role: part | kind: morphism
    """What the three CP response realizers share (an abstract base: it names no table, so it registers nothing): the faces CP drops are refused first."""

    def admit(self, unit: object, weight: float, site: FaceSite, space: CPMesh | None = None) -> Admission:
        return _dropped_face(site) or self._admit_at_outer(unit, weight)

    def _admit_at_outer(self, unit: object, weight: float) -> Admission:
        return self.status


class CPZero(_CPFaces, table=CP_REALIZERS, realizes=ZeroNetwork):  # concept: realizer | role: part | kind: morphism
    r"""The empty network (vacuum, ``specular(0)``, ``white(0)``): escaped neutrons are lost, :math:`P_\infty = P_{\rm cell}`.

    ``Realized(True)``. The eigenvalue CP computes with it omits the leakage term of the balance (#546, the defect the strict xfails of
    ``tests/gates/cp/test_cp_vacuum_not_above_white.py`` keep visible), which is the method's, not the admission's: no masking.
    """

    status = Realized(True)

    def realize(self, unit: ZeroNetwork, weight: float, site: FaceSite, space: CPMesh) -> CPClosure:
        return _vacuum_closure


class CPSpecularChain(RefusingRealizer, _CPFaces, table=CP_REALIZERS, realizes=SpecularChain):  # concept: realizer | role: annex | kind: record
    """A specular chain: not built (the retired registry held no reflective closure at the outer face; #654)."""

    status = Refused(RefusalAxis.PLUMBING, "CP's table holds the white wall and the vacuum only; a specular return is not built", 654)



class CPDiffuseChain(_CPFaces, table=CP_REALIZERS, realizes=DiffuseChain):  # concept: realizer | role: part | kind: morphism
    r"""A diffuse chain at unit weight: isotropic (white) re-entry, :math:`P_\infty = P_{\rm cell} + P_{\rm out}\otimes P_{\rm in} / (1 - P_{\rm inout})`.

    The closure is the infinite-lattice approximation, the default of CP eigenvalue problems. ``Realized(True)`` at weight 1.0 only: the
    retired registry keyed its closure by the word ``white`` whatever the albedo, so ``WhiteBoundary(albedo=0.5)`` was realized with the
    albedo dropped (``[M]`` ``_probe_admission_num.out``: ``k = 0.6 = k_inf`` on 3 of 3 geometries, against SN's 0.536). Below one it is
    ``Refused(PLUMBING, #654)``, a silent drop turned into a refusal (plan 4.3, delta 3).
    """

    status = Realized(True)

    def _admit_at_outer(self, unit: object, weight: float) -> Admission:
        if weight == 1.0:
            return self.status
        return Refused(RefusalAxis.PLUMBING, f"CP closes a wall with isotropic re-entry at unit weight only; the albedo {weight} would be dropped", 654)

    def realize(self, unit: DiffuseChain, weight: float, site: FaceSite, space: CPMesh) -> CPClosure:
        return space._apply_white_bc


class CPDecks(DeckRealizer, table=CP_REALIZERS):  # concept: realizer | role: part | kind: morphism
    """The decks: the mirror at the slab's left face is what the kernel computes there; every other deck is refused (#513 at the left face, #654 elsewhere).

    The match is exhaustive over :data:`~orpheus.geometry.deck.DeckTransformation`.
    """

    def admit(self, deck: DeckTransformation, pairing: FacePairing, site: FaceSite, space: CPMesh | None = None) -> Admission:
        at_left = _is_slab_left(site)
        match deck:
            case MirrorDeck():
                if at_left:
                    return Realized(True)
                return Refused(RefusalAxis.PLUMBING, "CP realizes a mirror only at a slab's left face, where its kernel images one", 654)
            case TranslationDeck():
                refusal = _dropped_face(site)
                return refusal or Refused(RefusalAxis.PLUMBING, "CP realizes no periodic wrap", 654)
            case _:
                assert_never(deck)

    def realize(self, deck: DeckTransformation, pairing: FacePairing, site: FaceSite, space: CPMesh) -> CPClosure:
        match deck:
            case MirrorDeck():
                return _kernel_mirror
            case TranslationDeck():
                raise AssertionError("a translation deck is refused at admission, so it is never realized")
            case _:
                assert_never(deck)


CP_REALIZERS.seal()


# ═══════════════════════════════════════════════════════════════════════
# CP solver class (satisfies EigenvalueSolver protocol)
# ═══════════════════════════════════════════════════════════════════════

class CPSolver:  # concept: driver | role: weld | kind: morphism | welded: driver, algorithm, transfer, fission, rate, xsfield
    """Geometry-independent CP eigenvalue solver.

    Once the infinite-lattice CP matrices P_inf are built (by
    :class:`CPMesh`), the eigenvalue iteration is identical for all
    geometries:

        φ_g = P_inf_g^T · (V · Q_g) / (Σ_t · V)

    where V is the cell volume array and Q is the total source
    (fission + scattering + n,2n).

    Two solver modes are supported:

    * **Jacobi** (default) — all groups updated from previous iteration's
      flux.  Simple, no inner iterations.
    * **Gauss-Seidel** — groups swept from fast to thermal; each group
      uses the latest flux from already-processed groups.  Inner
      iterations within each group converge the within-group scattering
      source.  Converges faster for thermal problems with strong
      self-scatter.
    """

    def __init__(
        self,
        P_inf: np.ndarray,
        xs: CellXS,
        volumes: np.ndarray,
        mat_ids: np.ndarray,
        materials: dict[int, Mixture],
        keff_tol: float = 1e-6,
        flux_tol: float = 1e-5,
        solver_mode: str = "jacobi",
        inner_tol: float = 1e-8,
        max_inner: int = 100,
        *,
        mesh: StructuredMesh,
    ) -> None:
        self.P_inf = P_inf        # (N, N, ng)
        self.xs = xs
        self.volumes = volumes    # (N,)
        self.mat_ids = mat_ids
        # The full mesh: the per-group rate methods wire through
        # ``mesh.volume_measure`` (Issue 9.6).  REQUIRED since #259 P1 —
        # the mesh-less ad-hoc DiscreteMeasure fallback had zero callers
        # (every constructor passes the mesh) and was retired.
        self._mesh: StructuredMesh = mesh
        self.ng = xs.sig_t.shape[1]
        self.N = xs.sig_t.shape[0]
        self.keff_tol = keff_tol
        self.flux_tol = flux_tol
        self.solver_mode = solver_mode
        self.inner_tol = inner_tol
        self.max_inner = max_inner

        # Cache scattering and (n,2n) matrices per material
        self._scat_mats = {mid: materials[mid].SigS[0] for mid in materials}
        self._n2n_mats = {mid: materials[mid].Sig2[0] for mid in materials}  # P0 block: CP's source is isotropic

        # Convergence diagnostics (populated during iteration)
        self.residual_history: list[float] = []
        # #340 N4: one record per (outer, group) inner solve, in order.
        # APPEND-ONLY across solves — ``power_iteration`` takes a high-water
        # mark before its loop and slices from it, so resetting this would
        # hand the next outer loop somebody else's children.
        self._inner_records: list[IterationRecord] = []

    @property
    def inner_records(self) -> Sequence[IterationRecord]:
        """Every inner solve this instance has run, in order (#340 N4).

        Satisfies the optional
        :class:`~orpheus.numerics.eigenvalue.RecordingSolver` member, so
        :func:`~orpheus.numerics.eigenvalue.power_iteration` splices these in
        as the outer record's children and ``fully_converged`` starts
        answering for the inners too.

        Under Gauss-Seidel there are ``ng`` entries per outer — one per group's
        within-group scattering solve.  Under the default Jacobi mode the list
        stays EMPTY, and that is the honest answer rather than an omission: the
        within-group scattering source is deliberately lagged, so no inner
        level exists to converge.  (Contrast diffusion, whose inner is an exact
        LU solve and therefore DOES record, as ``DIRECT``.)
        """
        return self._inner_records

    def initial_flux_distribution(self) -> np.ndarray:
        return np.ones((self.N, self.ng))

    def compute_fission_source(
        self, flux_distribution: np.ndarray, keff: float,
    ) -> np.ndarray:
        fission_rate = np.sum(self.xs.sig_p * flux_distribution, axis=1)
        return self.xs.chi * fission_rate[:, np.newaxis] / keff

    def solve_fixed_source(
        self, fission_source: np.ndarray, flux_distribution: np.ndarray,
    ) -> np.ndarray:
        if self.solver_mode == "gauss_seidel":
            return self._solve_fixed_source_gs(fission_source, flux_distribution)
        return self._solve_fixed_source_jacobi(fission_source, flux_distribution)

    def _solve_fixed_source_jacobi(
        self, fission_source: np.ndarray, flux_distribution: np.ndarray,
    ) -> np.ndarray:
        """Jacobi solver: all groups updated from previous iteration's flux."""
        N, ng = self.N, self.ng

        # Total source = fission + scattering + (n,2n)
        Q = fission_source.copy()
        for k in range(N):
            mid = self.mat_ids[k]
            Q[k, :] += self._scat_mats[mid].T @ flux_distribution[k, :]
            Q[k, :] += N2N_MULTIPLICITY * (
                self._n2n_mats[mid].T @ flux_distribution[k, :]
            )

        # Apply CP matrices: φ_g = P_inf_g^T · (V · Q_g) / (Σ_t · V)
        phi = np.empty((N, ng))
        for g in range(ng):
            source = self.volumes * Q[:, g]
            phi[:, g] = self.P_inf[:, :, g].T @ source

        denom = self.xs.sig_t * self.volumes[:, np.newaxis]
        pos = denom > 0
        phi[pos] = phi[pos] / denom[pos]
        phi[~pos] = 0.0

        # Numerical conditioning (prevent overflow in subsequent iterations)
        phi *= 1.0 / np.max(phi)

        return phi

    def _solve_fixed_source_gs(
        self, fission_source: np.ndarray, flux_distribution: np.ndarray,
    ) -> np.ndarray:
        """Gauss-Seidel solver with inner iterations per group.

        Sweeps groups from fast (g=0) to thermal (g=ng-1).  For each
        group, inner iterations converge the within-group scattering
        source by recomputing the scattering from the latest flux
        (which includes already-updated groups < g).

        The inner iteration count per group reveals which groups have
        strong self-scatter (typically thermal groups).
        """
        N, ng = self.N, self.ng
        phi = flux_distribution.copy()  # start from previous estimate

        for g in range(ng):
            # Bind the inner-iteration count for every path: when
            # ``max_inner <= 0`` the inner ``range`` is empty and the loop
            # body never runs, so without this the post-loop read would raise
            # NameError.  ``0`` then truthfully records "no inner iterations".
            n_in = 0
            # #340 N4: the residual below was computed, compared, and thrown
            # away.  Keeping the trajectory is what lets the record project a
            # sufficient ``max_inner`` instead of only reporting that the
            # budget ran out.
            inner_residuals: list[float] = []
            for n_in in range(1, self.max_inner + 1):
                phi_g_old = phi[:, g].copy()

                # Build total source for group g using latest phi
                Q_g = fission_source[:, g].copy()
                for k in range(N):
                    mid = self.mat_ids[k]
                    # Scattering into group g from all groups (using latest phi)
                    scat_row = np.asarray(
                        self._scat_mats[mid].T[g, :].todense()
                    ).ravel()
                    Q_g[k] += scat_row @ phi[k, :]
                    # (n,2n) into group g
                    n2n_row = np.asarray(
                        self._n2n_mats[mid].T[g, :].todense()
                    ).ravel()
                    Q_g[k] += N2N_MULTIPLICITY * (n2n_row @ phi[k, :])

                # Apply CP matrix for group g
                source_g = self.volumes * Q_g
                transported_g = self.P_inf[:, :, g].T @ source_g

                # New flux for group g
                denom_g = self.xs.sig_t[:, g] * self.volumes
                phi_g_new = np.zeros(N)
                pos = denom_g > 0
                phi_g_new[pos] = transported_g[pos] / denom_g[pos]

                phi[:, g] = phi_g_new

                # Inner convergence: relative change in group flux
                # Nonzero when within-group self-scatter Σ_s(g→g) causes
                # the source Q_g to depend on φ_g itself.
                phi_g_norm = np.linalg.norm(phi_g_new)
                res_in = (np.linalg.norm(phi_g_new - phi_g_old)
                          / max(phi_g_norm, 1e-30))
                inner_residuals.append(float(res_in))

                if res_in < self.inner_tol:
                    break

            # The group index, not the outer index: which group has strong
            # self-scatter is the actionable fact, and a label stable across
            # outers makes a repeated starvation read as ONE level failing
            # repeatedly rather than as many distinct levels.
            self._inner_records.append(IterationRecord(
                label=f"inner(within-group scatter, g={g})",
                criteria=(StoppingCriterion(
                    name="dphi_g",
                    trajectory=tuple(inner_residuals),
                    tolerance=self.inner_tol,
                ),),
                # One unit of ``max_inner`` is one within-group pass, so the
                # identity conversion is the honest statement.
                budget=IterationBudget(self.max_inner, "params.max_inner"),
                iterations_run=n_in,
            ))

        # Numerical conditioning
        phi *= 1.0 / np.max(phi)
        return phi

    def _compute_balance_residual(
        self, flux_distribution: np.ndarray, keff: float,
    ) -> float:
        """Compute the neutron balance residual ||Aφ - B1φ - (1/k)B2φ||₂.

        This is the L2 norm of the difference between the collision rate
        (Σ_t V φ) and the transported total source (P^T V Q_total) across
        all regions and groups.  At convergence, this should be zero.
        """
        N, ng = self.N, self.ng
        V = self.volumes

        # Collision rate: Σ_t(i,g) · V(i) · φ(i,g)
        collision = self.xs.sig_t * V[:, np.newaxis] * flux_distribution

        # Build total source Q = fission + scattering + (n,2n)
        fission_rate = np.sum(self.xs.sig_p * flux_distribution, axis=1)
        Q_fis = self.xs.chi * fission_rate[:, np.newaxis] / keff
        Q = Q_fis.copy()
        for k in range(N):
            mid = self.mat_ids[k]
            Q[k, :] += self._scat_mats[mid].T @ flux_distribution[k, :]
            Q[k, :] += N2N_MULTIPLICITY * (
                self._n2n_mats[mid].T @ flux_distribution[k, :]
            )

        # Transported source: P^T · (V · Q) for each group
        transported = np.empty((N, ng))
        for g in range(ng):
            transported[:, g] = self.P_inf[:, :, g].T @ (V * Q[:, g])

        return float(np.linalg.norm(collision - transported))

    def _volume_measure(self):
        """The mesh's volume measure — the single spatial-integration
        source for the per-group rate methods (Issue 9.6 wiring; the
        mesh-less ad-hoc fallback was retired at #259 P1)."""
        return self._mesh.volume_measure

    def compute_group_production_rate(
        self, flux_distribution: np.ndarray,
    ) -> np.ndarray:
        r"""Per-group volume-integrated fission-neutron production rate, shape ``(ng,)``.

        Component :math:`p_g = \int_V \nu \Sigma_{f,g}(\mathbf{r})\,\phi_g(\mathbf{r})\,dV`.

        Volume-integrated via ``mesh.volume_measure`` (Issue 9.6 wiring).
        Returned as the per-group rate vector — the natural diagnostic
        intermediate (spectral production analysis, group-collapse
        weights).  ``compute_keff`` consumes ``.sum()`` of this vector
        as the production numerator.
        """
        return self._volume_measure()(self.xs.sig_p * flux_distribution)

    def compute_group_total_rate(
        self, flux_distribution: np.ndarray,
    ) -> np.ndarray:
        r"""Per-group volume-integrated total-collision rate, shape ``(ng,)``.

        Component :math:`t_g = \int_V \Sigma_{t,g}(\mathbf{r})\,\phi_g(\mathbf{r})\,dV`.

        Volume-integrated via ``mesh.volume_measure`` (Issue 9.6 wiring).
        The eigenvalue denominator (net removal) subtracts the scattering
        and ``(n, 2n)`` rates from this; see :meth:`compute_keff`.
        """
        return self._volume_measure()(self.xs.sig_t * flux_distribution)

    def compute_keff(self, flux_distribution: np.ndarray) -> float:
        r"""Eigenvalue from the volume-weighted balance.

        .. math::

            k = \frac{\sum_g \int \nu \Sigma_{f,g}\,\phi_g \,dV}
                     {\sum_g \int (\Sigma_{t,g} - \Sigma_{s,g} - 2\Sigma_{2,g})\,\phi_g \,dV}

        Composed from per-group rate vectors so the intermediates are
        named, inspectable physical quantities.  See
        :meth:`compute_group_production_rate` and
        :meth:`compute_group_total_rate`.  Scattering and ``(n, 2n)`` are
        kept as scalar accumulators because the per-material loop runs
        ``self._scat_mats[mid].T @ flux[k, :]`` cell-by-cell and the
        material-keyed structure isn't naturally a measure operation.

        Discipline note (#259 P1 / R7, 2026-07-03): this functional IS
        the unified k estimator — fission-only numerator over net
        removal, ``Σt − Σs − 2Σ₂ ≡ Σa + L − E_{2n}`` with the leakage
        ``L`` structurally zero (``P_inf`` is the infinite-lattice
        kernel) and the (n,2n) EMISSION on the removal side — matching
        the eigenproblem the inner solve poses (only fission scaled by
        ``1/k``; the (n,2n) gain enters :meth:`solve_fixed_source`
        unscaled).  CP was already operator-consistent when SN (#291)
        and MoC were unified onto this convention; only the SUBSTRATE
        differs (group-last ``CellXS`` arrays vs the typed
        ``IntegratedReactionRate`` fields — that unification is the
        follow-up filed at #259 close-out).
        """
        production = float(self.compute_group_production_rate(flux_distribution).sum())
        total = float(self.compute_group_total_rate(flux_distribution).sum())

        scatter = 0.0
        n2n = 0.0
        for k in range(self.N):
            mid = self.mat_ids[k]
            scatter += np.sum(
                (self._scat_mats[mid].T @ flux_distribution[k, :])
                * self.volumes[k]
            )
            n2n += np.sum(
                (self._n2n_mats[mid].T @ flux_distribution[k, :])
                * self.volumes[k]
            )
        net_removal = total - scatter - N2N_MULTIPLICITY * n2n

        return float(production / net_removal)

    def measure_stopping_criteria(
        self, keff: float, keff_old: float,
        flux_distribution: np.ndarray, flux_old: np.ndarray,
    ) -> tuple[StoppingCriterion, ...]:
        r"""``|Δk|`` against ``keff_tol`` and relative ``‖Δφ‖_∞`` against
        ``flux_tol``, plus this iterate's balance residual.

        ⚠ CP judges the flux change in :math:`\ell^\infty` where SN / MoC /
        diffusion use relative :math:`\ell^2`.  That difference is exactly why
        the SOLVER reports the reading and the shared loop
        (:func:`~orpheus.numerics.eigenvalue.power_iteration`) does not
        compute it: a loop that measured the change itself would have to pick
        one metric and would then be a twin of all five realizers.

        ⛔ Was ``converged(...) -> bool`` until 2026-08-09 (#340 N2b).  Two
        things went with the rename: the ``if iteration <= 2`` head (now
        :data:`~orpheus.numerics.eigenvalue.MINIMUM_OUTER_ITERATIONS`, stated
        once) and the ``"Converged."`` announcement — a method that only
        MEASURES is not entitled to announce a verdict it no longer reaches,
        and printing one from here would have been a second, un-derived claim
        of exactly the kind #342 was about.  The per-iteration diagnostic line
        stays: it logs what was measured, which is this method's own business.
        """
        delta_k = abs(keff - keff_old)
        delta_phi = np.max(np.abs(flux_distribution - flux_old)) / \
            max(np.max(np.abs(flux_distribution)), 1e-30)

        # Compute and store the neutron balance residual.  One append per
        # call, which is what makes the count below exact — this method is
        # invoked once per outer, so the history's length IS the number of
        # outers already measured.  (CP tracks the residual as a DIAGNOSTIC;
        # it is not part of the stop test, so it is not returned as a
        # criterion — a returned criterion is one the loop stops on.)
        residual = self._compute_balance_residual(flux_distribution, keff)
        iteration = len(self.residual_history) + 1
        self.residual_history.append(residual)

        # Print diagnostics
        if iteration <= 5 or iteration % 10 == 0:
            msg = (f"    iter {iteration:4d}  keff = {keff:.6f}  "
                   f"dk = {delta_k:.2e}  dphi = {delta_phi:.2e}  "
                   f"res = {residual:.2e}")
            # The last outer's per-group inners are the final ``ng``
            # records this solver appended (Jacobi appends none).
            if self.solver_mode == "gauss_seidel" and self._inner_records:
                n_in = np.array([
                    r.n_iterations for r in self._inner_records[-self.ng:]
                ])
                msg += f"  inner(max/mean) = {n_in.max()}/{n_in.mean():.1f}"
            print(msg)

        return (
            StoppingCriterion.reading("dk", float(delta_k), self.keff_tol),
            StoppingCriterion.reading("dphi", float(delta_phi), self.flux_tol),
        )


# ═══════════════════════════════════════════════════════════════════════
# Post-processing
# ═══════════════════════════════════════════════════════════════════════

def _volume_averaged_fluxes(
    phi: np.ndarray,
    volumes: np.ndarray,
    mat_ids: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Volume-averaged flux per material (fuel=2, clad=1, cool=0)."""
    ng = phi.shape[1]
    vol_fuel = volumes[mat_ids == 2].sum()
    vol_clad = volumes[mat_ids == 1].sum()
    vol_cool = volumes[mat_ids == 0].sum()

    flux_fuel = np.zeros(ng)
    flux_clad = np.zeros(ng)
    flux_cool = np.zeros(ng)

    for k in range(len(mat_ids)):
        v = volumes[k]
        mid = mat_ids[k]
        if mid == 2:
            flux_fuel += phi[k, :] * v / vol_fuel
        elif mid == 1:
            flux_clad += phi[k, :] * v / vol_clad
        else:
            flux_cool += phi[k, :] * v / vol_cool

    return flux_fuel, flux_clad, flux_cool


# ═══════════════════════════════════════════════════════════════════════
# Public API
# ═══════════════════════════════════════════════════════════════════════

def solve_cp(
    materials: dict[int, Mixture],
    mesh: object = None,
    params: CPParams | None = None,
    *,
    boundary_conditions: BoundaryConditions | Mapping[int, BoundaryCondition] | None = None,
) -> CPResult:
    """Solve the CP eigenvalue problem for any supported geometry.

    This is the **canonical entry point** for the production CP solver.
    Production callers consume ``(materials, mesh, params)`` directly:
    materials are :class:`~orpheus.data.macro_xs.mixture.Mixture` objects
    keyed by material ID, ``mesh`` is a one-axis mesh
    (built by a :class:`~orpheus.mesh.mesher.Mesher` from a geometry), and ``params`` carries the solver
    tolerances and chord-quadrature order.

    The kernel is selected automatically based on the mesh's coordinate system:
    Cartesian (slab E₃), Cylindrical (Ki₃), or Spherical (exp).

    Parameters
    ----------
    materials : dict[int, Mixture]
        Macroscopic cross sections keyed by material ID. Keys must
        match every ``mat_id`` referenced by the mesh.
    mesh : StructuredMesh or Mesh1D, optional
        1-D mesh.  Defaults to a cylindrical PWR pin cell,
        :meth:`Domain.wigner_seitz_pin_cell <orpheus.geometry.domain.Domain.wigner_seitz_pin_cell>`
        meshed by a :class:`~orpheus.mesh.mesher.Mesher`.
        CP closes the mesh's outer face only (:data:`CP_REALIZERS`: the white
        wall at unit weight and the empty network), so a face it would drop
        is refused: a slab's left face must be a ``MirrorDeck``, the mirror
        the slab kernel computes there whatever is declared, and a hollow
        cylinder or sphere takes no inner condition (#513).
    params : CPParams, optional
        Solver parameters (tolerances, chord-quadrature
        order via ``n_quad_y``, solver mode, inner-iteration limits).
    boundary_conditions : BoundaryConditions or mapping of int to BoundaryCondition, optional
        The exterior condition of each tag the mesh's faces carry (keyword-only). With no ``mesh`` and no conditions the default
        pin cell's outer face (the tag 0) is bound to ``WallCondition.white()``, the Wigner-Seitz model's infinite-lattice closure;
        with a ``mesh`` and no conditions an unbound tag is refused, naming it.

    Returns
    -------
    CPResult
        Eigenvalue, flux distribution, convergence history, and timing.
    """
    t_start = time.perf_counter()

    if mesh is None:
        from orpheus.geometry import Domain
        from orpheus.mesh import CellsByCount as _N, Mesher as _Mesher
        mesh = _Mesher(Domain.wigner_seitz_pin_cell()).partition((
            _N.uniform_volume(10),  # fuel
            _N.uniform_volume(3),   # clad
            _N.uniform_volume(7),   # cool
        )).mesh
        if boundary_conditions is None:
            boundary_conditions = {0: WallCondition.white()}  # the Wigner-Seitz model's closure, bound where the method is known
    if params is None:
        params = CPParams()

    _any_mat = next(iter(materials.values()))
    eg = _any_mat.eg
    ng = _any_mat.ng
    # Build augmented geometry (sets up kernel + quadrature)
    cp_mesh = CPMesh(
        mesh, params,
        boundary_conditions=BoundaryConditions.empty() if boundary_conditions is None else boundary_conditions,
    )

    structured = cp_mesh.structured
    N = structured.shape[0]
    xs = assemble_cell_xs(materials, structured.cell_materials)

    # Build CP matrices for all energy groups
    print(f"  Computing CP matrices for {ng} groups, {N} regions "
          f"({cp_mesh.coord.value}) ...")
    P_inf = np.empty((N, N, ng))
    for g in range(ng):
        P_inf[:, :, g] = cp_mesh.compute_pinf_group(xs.sig_t[:, g])
        if (g + 1) % 100 == 0:
            print(f"    group {g + 1}/{ng}")
    print("  CP matrices done.")

    # Eigenvalue solve
    print(f"  Starting power iteration (mode: {params.solver_mode}) ...")
    solver = CPSolver(
        P_inf, xs, structured.volumes, structured.cell_materials, materials,
        keff_tol=params.keff_tol, flux_tol=params.flux_tol,
        solver_mode=params.solver_mode,
        inner_tol=params.inner_tol, max_inner=params.max_inner,
        mesh=structured,
    )
    # CPSolver conforms to the core EigenvalueSolver Protocol; it omits the
    # OPTIONAL ProductionRateSolver member ``compute_production_rate`` by design
    # (it conditions via ``phi *= 1/max(phi)``), and ``power_iteration`` narrows
    # with ``isinstance(solver, ProductionRateSolver)`` and falls back when absent.
    outcome = power_iteration(
        solver, max_iter=params.max_outer, budget_name="params.max_outer",
    )
    keff, keff_history, phi = (
        outcome.keff, outcome.keff_history, outcome.flux_distribution,
    )

    flux_fuel, flux_clad, flux_cool = _volume_averaged_fluxes(
        phi, structured.volumes, structured.cell_materials)

    elapsed = time.perf_counter() - t_start
    print(f"  Elapsed: {elapsed:.1f}s")

    # ⭐ #340 N4.7: CP has been able to ANSWER "can this solve be trusted?"
    # since N4 (the record carries the outer and every within-group inner);
    # this is where it finally SAYS so unasked.  Called directly from the
    # entry, one frame deep, because the helper's ``stacklevel=3`` attributes
    # the warning to whoever called ``solve_cp`` — interposing a helper here
    # would silently re-blame ``orpheus`` itself.
    #
    # No MEASURED ``balance_defect``: CP computes no equation residual for the
    # returned iterate yet, and the clause is stated as OPEN WORK rather than
    # "unavailable" — ``NotYet`` names the issue that makes it measurable
    # (#485), and an ``Evidence`` that is not ``Measured`` renders as an ABSENT
    # clause, never as a number (an empty clause cannot be misread as a
    # measurement).  The concept is not SN-specific — CP's
    # collision-probability balance is expressible — so this is a gap, not a
    # boundary.
    # The argument is passed EXPLICITLY, never defaulted: an omitted argument
    # cannot be told apart from a forgotten one, and SN's five sites do have a
    # number to pass.  Stated, so it is a claim rather than a silence.  The
    # parameter has been an ``Evidence`` since ``bcd9c83c``; the ``None`` this
    # site passed from then until #485 was a value outside the type.
    warn_if_unconverged(
        outcome.record, where="solve_cp",
        balance_defect=NotYet(485, "CP measures no collision-probability balance on the returned iterate"),
    )

    return CPResult(
        keff=keff, keff_history=keff_history, flux=phi,
        flux_fuel=flux_fuel, flux_clad=flux_clad, flux_cool=flux_cool,
        geometry=mesh, eg=eg, elapsed_seconds=elapsed,
        record=outcome.record,
        residual_history=solver.residual_history,
    )