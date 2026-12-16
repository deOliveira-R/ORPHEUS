"""Monte Carlo neutron transport solver for a PWR pin cell.

Simulates neutron histories in a 2D unit cell using Woodcock delta tracking,
analog absorption with fission weight adjustment, Russian roulette, and
splitting.  Returns keff with statistical uncertainty.

Architecture (MT-20260406-008):

- :class:`Particle` / :class:`Neutron` — per-particle state (extensible
  to gamma transport).
- :class:`NeutronBank` — population of neutrons with array-backed storage
  for performance, clean API for population control.
- Extracted functions: :func:`_precompute_xs`, :func:`_random_walk`,
  :func:`_russian_roulette`, :func:`_split_heavy`.
- :func:`solve_monte_carlo` — orchestrator (~60 lines).

Port of MATLAB ``monteCarloPWR.m``.

**The boundary table.** :data:`MC_REALIZERS` is the one door that admits and realizes the declared faces. MC wraps a particle's
position by modulo arithmetic at every face of its square unit cell, so the one declaration it realizes is the TRANSLATION of a slab's
two faces (a ``TranslationDeck`` on each, ``Realized``). A specular wall declared on a cylinder is ``Refused(TOPOLOGY, ..., #547)`` at
every weight: what MC computes there is a periodic equal-area square lattice cell (a torus wrap) that no one-dimensional declaration
describes. Every other declaration is ``Refused(PLUMBING, #654)``: the retired string registry held the one kind ``periodic``.

.. seealso:: :ref:`theory-monte-carlo` — Key Facts, equations, gotchas.
"""

from __future__ import annotations

import functools
import time
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import ClassVar, Protocol, assert_never, runtime_checkable

import numpy as np

from orpheus.transport.kernels import N2N_MULTIPLICITY

#: The (n,2n) emission multiplicity, read once from its ONE home
#: (XD-2, CS4c step 3): a float so the walker's weight arithmetic
#: keeps its dtype path exactly (the ruled MC hoist — a bare literal
#: here would be the thirteenth home again).
_N2N_MULTIPLICITY = float(N2N_MULTIPLICITY)

from orpheus.data.macro_xs.mixture import Mixture
from orpheus.geometry import CoordSystem
from orpheus.geometry.region_partition import Box, Level, LevelCuts, RegionPartition, Unbounded
from orpheus.geometry.deck import DeckTransformation, FacePairing, MirrorDeck, TranslationDeck
from orpheus.mesh import Mesh1D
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
    ZeroNetwork,
)
from orpheus.transport.method import Mesh1DMethodMesh


# ═══════════════════════════════════════════════════════════════════════
# Geometry protocol — designed for delta-tracking (no distance-to-surface)
# ═══════════════════════════════════════════════════════════════════════

@runtime_checkable
class MCGeometry(Protocol):  # concept: locate | role: interface | kind: set
    """Geometry interface for Monte Carlo delta-tracking.

    Implementations must provide:
    - ``material_id_at(x, y)`` — return the material ID at position (x, y), for a point in the closed pitch box
    - ``pitch`` — unit cell side length for periodic boundary conditions

    The delta-tracking algorithm only needs the material at the collision
    point, not distance-to-surface. This makes the interface simple and
    extensible to future CSG implementations.
    """

    @property
    def pitch(self) -> float:
        """The unit cell side length (cm), read-only: an immutable implementor satisfies it."""
        ...

    def material_id_at(self, x: float, y: float) -> int:
        """Return the material ID at position (x, y).

        Raises
        ------
        ValueError
            The point lies outside the closed pitch box ``[0, pitch]^2``.
        """
        ...


@dataclass(frozen=True)
class ConcentricPinCell:  # concept: locate | role: weld | kind: set | welded: locate, regions, mesh
    """Concentric cylindrical pin cell in a square lattice.

    Parameters
    ----------
    radii : outer radius of each annular region (innermost first).
    mat_ids : material ID for each annulus (same length as radii, which a ``ValueError`` at construction enforces).
        Regions outside the outermost radius get the last material ID.
    pitch : side length of the square unit cell (cm).

    The cell is immutable and stores its two sequences as tuples: its partition of the pitch box is read from ``radii`` and
    ``pitch`` once, so a field changed afterwards would leave two sources of truth. The radii increase strictly from a positive
    first one (the partition refuses others with a ``ValueError``, at construction).
    """

    radii: Sequence[float]
    mat_ids: Sequence[int]
    pitch: float

    def __post_init__(self) -> None:
        object.__setattr__(self, "radii", tuple(self.radii))
        object.__setattr__(self, "mat_ids", tuple(self.mat_ids))
        if len(self.radii) != len(self.mat_ids):
            raise ValueError(
                f"a pin cell has one material per annulus: {len(self.radii)} radii and {len(self.mat_ids)} material ids"
            )
        self._partition  # built here, so that a cell that cannot be partitioned is refused at construction

    @functools.cached_property
    def _partition(self) -> RegionPartition:
        """The pitch box cut into annuli about its centre; the last radius is not a cut (it is the box), so a corner beyond it
        reads the outermost region."""
        centre = self.pitch / 2.0
        return RegionPartition.shells((0, 1), (centre, centre), tuple(float(r) for r in self.radii[:-1]), _pitch_box(self.pitch))

    def material_id_at(self, x: float, y: float) -> int:
        """Return material ID at (x, y) based on distance from pin center (an interface point reads the inner region).

        Raises ``ValueError`` for a point outside the closed pitch box.
        """
        return self.mat_ids[self._partition.locate_point(_point_in_box(self._partition, x, y))]

    @classmethod
    def default_pwr(cls, pitch: float = 3.6) -> ConcentricPinCell:
        """Default PWR geometry matching the original MATLAB layout.

        Fuel:  r ≤ 0.9 cm  (material 2)
        Clad:  0.9 < r ≤ 1.1 cm  (material 1)
        Cool:  r > 1.1 cm  (material 0)
        """
        return cls(
            radii=[0.9, 1.1, pitch / np.sqrt(np.pi)],
            mat_ids=[2, 1, 0],
            pitch=pitch,
        )


@dataclass(frozen=True, eq=False)
class SlabPinCell:  # concept: locate | role: weld | kind: set | welded: locate, regions, mesh
    """1D slab geometry embedded in a 2D square cell (for MATLAB compatibility).

    Determines material based on x-coordinate only. Matches the original
    MATLAB monteCarloPWR.m hard-coded regions.

    Parameters
    ----------
    boundaries : list of x-coordinates separating regions.
    mat_ids : material ID for each region (len = len(boundaries) + 1, which a ``ValueError`` at construction enforces).
        mat_ids[0] is for x <= boundaries[0], mat_ids[-1] for x > boundaries[-1].
    pitch : unit cell side length (cm).

    The cell is immutable and stores its two sequences as tuples: its partition of the pitch box is read from ``boundaries`` and
    ``pitch`` once, so a field changed afterwards would leave two sources of truth. The boundaries increase strictly (the
    partition refuses others with a ``ValueError``, at construction).
    """

    boundaries: Sequence[float]
    mat_ids: Sequence[int]
    pitch: float

    def __post_init__(self) -> None:
        object.__setattr__(self, "boundaries", tuple(self.boundaries))
        object.__setattr__(self, "mat_ids", tuple(self.mat_ids))
        if len(self.mat_ids) != len(self.boundaries) + 1:
            raise ValueError(
                f"a slab has one material per region, one more than its boundaries: "
                f"{len(self.boundaries)} boundaries and {len(self.mat_ids)} material ids"
            )
        self._partition  # built here, so that a cell that cannot be partitioned is refused at construction

    @functools.cached_property
    def _partition(self) -> RegionPartition:
        """The pitch box cut along x at the boundaries, both ends unbounded."""
        return RegionPartition(
            (LevelCuts(Level.axis(0), tuple(float(b) for b in self.boundaries), Unbounded(), Unbounded()),), _pitch_box(self.pitch),
        )

    def material_id_at(self, x: float, y: float) -> int:
        """Return the material ID at (x, y) from x alone (an interface point reads the lower region).

        Raises ``ValueError`` for a point outside the closed pitch box.
        """
        return self.mat_ids[self._partition.locate_point(_point_in_box(self._partition, x, y))]

    @classmethod
    def default_pwr(cls, pitch: float = 3.6) -> SlabPinCell:
        """Original MATLAB slab geometry: cool|clad|fuel|clad|cool."""
        return cls(
            boundaries=[0.7, 0.9, 2.7, 2.9],
            mat_ids=[0, 1, 2, 1, 0],
            pitch=pitch,
        )


def _pitch_box(pitch: float) -> Box:
    """The closed square cell ``[0, pitch]^2`` that a flight's periodic wrap keeps every point in."""
    return Box((0.0, 0.0), (pitch, pitch))


def _point_in_box(partition: RegionPartition, x: float, y: float) -> tuple[float, float]:
    """The point ``(x, y)``, which must lie in the partition's closed box (a ``ValueError`` otherwise).

    ELEGANCE-DEBT[guard] #808: the box is asked here, once per point,
    because no domain object admits a point yet; this guard retires when ``Domain.material_at`` is the one admission and the three
    locators of this module call it.
    """
    point = (x, y)
    if not partition.box.contains_point(point):
        raise ValueError(f"the point {point!r} lies outside the pitch box {partition.box.lower!r} to {partition.box.upper!r}")
    return point


def _partition_of(mesh: Mesh1D, pitch: float) -> RegionPartition:
    """The partition of the pitch box that a 1-D mesh reads: its interior edges, cut along x (slab) or from the cell centre (cylinder).

    Both ends of the slab are unbounded, so a point past the last edge reads the last cell; the cylinder's radial level begins at
    zero and is unbounded above, so a corner of the box reads the outermost annulus.
    """
    box = _pitch_box(pitch)
    cuts = tuple(float(e) for e in mesh.edges[1:-1])
    if mesh.coord is CoordSystem.CARTESIAN:
        return RegionPartition((LevelCuts(Level.axis(0), cuts, Unbounded(), Unbounded()),), box)
    centre = pitch / 2.0
    return RegionPartition.shells((0, 1), (centre, centre), cuts, box)


def _refuse_a_mesh_mc_misreads(mesh: Mesh1D) -> None:
    """Refuse a hollow cylinder.

    **SCOPE-BOUNDARY[guard]** — machinery: a cavity region in the MC flight loop (#513).
    ruling: the user, 2026-09-29, P1 step 2 of ``.claude/plans/reference_cache.md`` (spec S3.14).
    revisit: MC's campaign, which recycles the shared machinery (the direction of development).

    The material lookup clamps a radius below the first edge to region 0, so a hollow cylinder's cavity is filled with the innermost
    material (``[M]`` 2026-09-29, qa: breakpoints (0.5, 1.0, 2.0) returned material 7 at r = 0). The other half of the guard this
    function was, a declared left or inner law that is not periodic (``[M]`` 2026-09-25: a slab with a vacuum left law and a periodic
    right law constructed and ran as periodic), dissolved into :data:`MC_REALIZERS`: each face meets the table.
    """
    if mesh.coord is CoordSystem.CYLINDRICAL and mesh.edges[0] != 0.0:
        raise NotImplementedError(
            f"MC fills a hollow cylinder's cavity (r_0 = {float(mesh.edges[0])!r}) "
            f"with its innermost material; only a solid cylinder is read (#513)."
        )


@dataclass(frozen=True)
class PeriodicWrap:  # concept: realized | role: twin | kind: morphism
    r"""What MC's translation deck realizes: the periodic wrap of a position by the unit cell's ``pitch``, :math:`x' = x \bmod p`.

    A marker with the one number that defines it. The flight loop (``_random_walk``) applies the modulo inline and does not read this
    value: the realized table is consulted at construction, where its refusals fire (the retired registry's factory returned the word
    ``periodic``, which nothing read either).
    """

    pitch: float


#: MC's realizer table. ``NONNEGATIVE_FLUX``: a particle's weight is non-negative, so a negative return fraction (zero flux) meets the
#: unregistered-unit door as a state-cone refusal. ``unregistered_issue=654``: the table holds only what the retired string registry
#: held (``periodic``), and #654 tracks the rest. The realizers register below the mesh class and the table is sealed on the last line
#: of that block.
MC_REALIZERS: RealizerTable["MCMesh", PeriodicWrap] = RealizerTable(
    "mc", state_cone=StateCone.NONNEGATIVE_FLUX, unregistered_issue=654,
)


class MCMesh(Mesh1DMethodMesh[PeriodicWrap]):  # concept: hub | role: weld | kind: element | welded: hub, locate
    """Augmented geometry for Monte Carlo delta-tracking.

    Wraps a :class:`~geometry.mesh.Mesh1D` and provides point-wise material
    lookup, following the same pattern as ``CPMesh`` and ``SNProblem``.

    Supported coordinate systems:

    * **Cartesian** — 1-D slab embedded in a 2-D square cell.
      Material determined by x-coordinate only.
    * **Cylindrical** — concentric annuli (Wigner-Seitz pin cell).
      Material determined by radial distance from cell centre.

    Parameters
    ----------
    mesh : Mesh1D
        Base geometry (from :mod:`geometry.factories`); its boundary faces carry a role each (a deck, or an integer tag).
    pitch : float
        Unit cell side length (cm) for periodic boundary conditions.
    boundary_conditions : BoundaryConditions or mapping of int to BoundaryCondition, optional
        The exterior condition of each tag the mesh's faces carry (keyword-only, default none: a mesh with an unbound tag is
        refused, naming the tag). MC realizes no tagged wall (:data:`MC_REALIZERS`); a slab of translation decks needs none.

    Attributes
    ----------
    binding : Binding
        The declared conditions joined to the mesh's faces (:func:`~orpheus.transport.boundary_conditions.bind`).
    boundary_realizers : RealizerTable
        :data:`MC_REALIZERS`, the one door that admits and realizes a declaration on a face.
    bc : dict[str, PeriodicWrap]
        Per-face realized wraps, keyed by face name.
    axes : tuple of Axis1D
        The mesh's axis tuple, the face inventory the shared :func:`~orpheus.transport.method.realize_boundary` body walks.
    """

    #: The method's realizer table (the ``SNProblem.boundary_realizers`` precedent).
    boundary_realizers: ClassVar[RealizerTable] = MC_REALIZERS

    def __init__(
        self,
        mesh: Mesh1D,
        pitch: float,
        *,
        boundary_conditions: BoundaryConditions | Mapping[int, BoundaryCondition] = BoundaryConditions.empty(),
    ) -> None:
        self.mesh = mesh
        self.pitch = pitch
        self._mat_ids = mesh.mat_ids

        # The scope guards first (a hollow cylinder is not read whatever its faces carry, and a sphere is refused for its coordinate
        # system, which is what it is, not for a wall), then the declaration: join the conditions to the mesh's faces and realize the
        # binding through the ONE shared body, which admits every face. The order is the one CP's and MoC's heads keep.
        _refuse_a_mesh_mc_misreads(mesh)
        if mesh.coord not in (CoordSystem.CARTESIAN, CoordSystem.CYLINDRICAL):
            raise ValueError(
                f"MCMesh supports CARTESIAN or CYLINDRICAL, got {mesh.coord}"
            )
        self._bind_and_realize(mesh, boundary_conditions)
        self._partition = _partition_of(mesh, pitch)
        if self._partition.count != len(mesh.mat_ids):
            raise ValueError(
                f"a mesh has one material per cell: {self._partition.count} cells and {len(mesh.mat_ids)} material ids"
            )

    def material_id_at(self, x: float, y: float) -> int:
        """Return the material ID at position (x, y); an interface point reads the inner cell.

        Raises ``ValueError`` for a point outside the closed pitch box.
        """
        return int(self._mat_ids[self._partition.locate_point(_point_in_box(self._partition, x, y))])


# ── MC's realizers: the table of the faces MC wraps ──────────────────

_TORUS = (
    "MC realizes a periodic equal-area square lattice cell (a torus wrap), not the declared cylinder; "
    "no 1-D declaration describes it"
)


class MCZero(RefusingRealizer, table=MC_REALIZERS, realizes=ZeroNetwork):  # concept: realizer | role: annex | kind: record
    """The empty network: not built (the retired registry held ``periodic`` only; #654)."""

    status = Refused(RefusalAxis.PLUMBING, "MC wraps its faces periodically; a vacuum wall is not built", 654)



class MCSpecularChain(RefusingRealizer, table=MC_REALIZERS, realizes=SpecularChain):  # concept: realizer | role: annex | kind: record
    r"""A specular chain: refused at every weight.

    On a solid cylinder it is ``Refused(TOPOLOGY, ..., #547)`` (the user's ruling): MC samples a periodic equal-area SQUARE lattice cell,
    a TRANSLATION whose opposite faces are coupled by an image lattice, and the declared cylinder has no such coupling, so the carrier MC
    answers with and the declared body differ in exactly the question the topological axis asks. The same declaration is a named
    approximation under MoC (a specular return on the square cell). At a Cartesian site the wall is plumbing (#654): the torus is a
    cylinder's problem, and the registry held nothing but ``periodic``.
    """

    status = Refused(RefusalAxis.TOPOLOGY, _TORUS, 547)

    def admit(self, unit: SpecularChain, weight: float, site: FaceSite, space: MCMesh | None = None) -> Admission:
        if site.site_class is SiteClass.RAD_OUTER:
            return self.status
        return Refused(RefusalAxis.PLUMBING, "MC wraps its faces periodically; a specular wall is not built", 654)



class MCDiffuseChain(RefusingRealizer, table=MC_REALIZERS, realizes=DiffuseChain):  # concept: realizer | role: annex | kind: record
    """A diffuse chain: not built, at any weight (the retired registry held ``periodic`` only; #654)."""

    status = Refused(RefusalAxis.PLUMBING, "MC wraps its faces periodically; a white wall is not built", 654)



class MCDecks(DeckRealizer, table=MC_REALIZERS):  # concept: realizer | role: part | kind: morphism
    """The decks: the translation wrap is what MC computes, ``Realized(True)``; a mirror is refused (#654).

    The translation's pitch is NOT compared with the declared extent (#655, a defect filed and not fixed here). The match is exhaustive
    over :data:`~orpheus.geometry.deck.DeckTransformation`.
    """

    def admit(self, deck: DeckTransformation, pairing: FacePairing, site: FaceSite, space: MCMesh | None = None) -> Admission:
        match deck:
            case TranslationDeck():
                return Realized(True)
            case MirrorDeck():
                return Refused(RefusalAxis.PLUMBING, "MC wraps its faces periodically; a mirror plane is not built", 654)
            case _:
                assert_never(deck)

    def realize(self, deck: DeckTransformation, pairing: FacePairing, site: FaceSite, space: MCMesh) -> PeriodicWrap:
        match deck:
            case TranslationDeck():
                return PeriodicWrap(space.pitch)
            case MirrorDeck():
                raise AssertionError("a mirror deck is refused at admission, so it is never realized")
            case _:
                assert_never(deck)


MC_REALIZERS.seal()


# ═══════════════════════════════════════════════════════════════════════
# Particle / Neutron — per-particle state
# ═══════════════════════════════════════════════════════════════════════

@dataclass
class Particle:  # concept: measure | role: part | kind: element
    """Base class for transported particles.

    Designed for future extension to gamma transport or other particle
    types that share position and weight but differ in energy treatment.
    """

    x: float
    y: float
    weight: float
    alive: bool = True


@dataclass
class Neutron(Particle):  # concept: measure | role: part | kind: element
    """A neutron with discrete energy group."""

    group: int = 0


# ═══════════════════════════════════════════════════════════════════════
# NeutronBank — population management
# ═══════════════════════════════════════════════════════════════════════

class NeutronBank:  # concept: measure | role: weld | kind: measure | welded: measure, algorithm
    """Array-backed population of neutrons.

    Stores parallel arrays for performance-critical inner loops while
    providing a clean population-control API (normalize, compact, grow).

    Parameters
    ----------
    x, y : ndarray — positions.
    weight : ndarray — statistical weights.
    group : ndarray — energy group indices.
    n : int — number of live neutrons (rest is buffer).
    """

    __slots__ = ("x", "y", "weight", "group", "n")

    def __init__(
        self,
        x: np.ndarray,
        y: np.ndarray,
        weight: np.ndarray,
        group: np.ndarray,
        n: int,
    ) -> None:
        self.x = x
        self.y = y
        self.weight = weight
        self.group = group
        self.n = n

    @classmethod
    def initialize(
        cls,
        n_neutrons: int,
        pitch: float,
        chi_cum: np.ndarray,
        ng: int,
        rng: np.random.Generator,
        buffer_factor: int = 4,
    ) -> NeutronBank:
        """Create an initial neutron population.

        Positions uniform in the cell, weights = 1, groups sampled from
        the fission spectrum.
        """
        max_n = n_neutrons * buffer_factor
        x = rng.random(max_n) * pitch
        y = rng.random(max_n) * pitch
        weight = np.ones(max_n)
        group = np.array(
            [np.searchsorted(chi_cum, rng.random()) for _ in range(max_n)],
            dtype=int,
        )
        group = np.clip(group, 0, ng - 1)
        return cls(x=x, y=y, weight=weight, group=group, n=n_neutrons)

    def normalize_weights(self, target: float) -> None:
        """Scale live weights so they sum to *target*."""
        total = self.weight[:self.n].sum()
        self.weight[:self.n] *= target / total

    def save_start_weights(self) -> np.ndarray:
        """Return a copy of live weights (for roulette and keff)."""
        return self.weight[:self.n].copy()

    def compact(self) -> None:
        """Remove dead neutrons (weight = 0) by compacting arrays."""
        alive = self.weight[:self.n] > 0
        n_alive = alive.sum()
        self.x[:n_alive] = self.x[:self.n][alive]
        self.y[:n_alive] = self.y[:self.n][alive]
        self.weight[:n_alive] = self.weight[:self.n][alive]
        self.group[:n_alive] = self.group[:self.n][alive]
        self.n = n_alive

    def grow(self, n_extra: int) -> None:
        """Extend arrays to accommodate *n_extra* more particles."""
        self.x = np.append(self.x, np.zeros(n_extra))
        self.y = np.append(self.y, np.zeros(n_extra))
        self.weight = np.append(self.weight, np.zeros(n_extra))
        self.group = np.append(self.group, np.zeros(n_extra, dtype=int))


# ═══════════════════════════════════════════════════════════════════════
# Cross-section preprocessing
# ═══════════════════════════════════════════════════════════════════════

@dataclass
class _PrecomputedXS:  # concept: xsfield | role: weld | kind: element | welded: xsfield, groups, algorithm
    """Cached cross-section data that doesn't change between cycles.

    The energy-grid fields (``eg``, ``eg_mid``, ``du``) are ``None`` when
    the underlying mixtures carry no physical grid (synthetic XS post
    Phase E).  In that case the MC tally is still recorded; only the
    flux-per-lethargy diagnostic is unavailable.
    """

    sig_t_max: np.ndarray       # (ng,) majorant per group
    sig_s_dense: dict           # mat_id -> (ng, ng) dense scattering
    sig_2n_dense: dict          # mat_id -> (ng, ng) dense (n,2n) matrix
    chi_cum: np.ndarray         # cumulative fission spectrum
    ng: int
    eg: np.ndarray | None       # energy group boundaries; None for synthetic XS
    eg_mid: np.ndarray | None   # mid-group energies; None for synthetic XS
    du: np.ndarray | None       # lethargy widths; None for synthetic XS


def _precompute_xs(materials: dict[int, Mixture]) -> _PrecomputedXS:
    """Build majorant, dense scattering, and energy grid from materials."""
    _any_mat = next(iter(materials.values()))
    ng = _any_mat.ng
    eg = _any_mat.eg
    if eg is None:
        eg_mid = None
        du = None
    else:
        eg_mid = 0.5 * (eg[:ng] + eg[1:ng + 1])
        du = np.log(eg[1:ng + 1] / eg[:ng])

    sig_t_max = np.zeros(ng)
    for mix in materials.values():
        sig_t_max = np.maximum(sig_t_max, mix.SigT)

    sig_s_dense = {}
    sig_2n_dense = {}
    for mat_id, mix in materials.items():
        sig_s_dense[mat_id] = np.array(mix.SigS[0].todense())
        sig_2n_dense[mat_id] = np.array(mix.Sig2[0].todense())  # P0 block: the exit direction is sampled isotropically

    chi_cum = np.cumsum(_any_mat.chi)

    return _PrecomputedXS(
        sig_t_max=sig_t_max,
        sig_s_dense=sig_s_dense,
        sig_2n_dense=sig_2n_dense,
        chi_cum=chi_cum,
        ng=ng,
        eg=eg,
        eg_mid=eg_mid,
        du=du,
    )


# ═══════════════════════════════════════════════════════════════════════
# Random walk — single neutron transport to absorption
# ═══════════════════════════════════════════════════════════════════════

def _random_walk(
    bank: NeutronBank,
    i_n: int,
    geom: MCGeometry,
    materials: dict[int, Mixture],
    xs: _PrecomputedXS,
    rng: np.random.Generator,
    tally: np.ndarray,
) -> None:
    """Transport neutron *i_n* until absorption (modifies bank in-place)."""
    ig = bank.group[i_n]
    nx_, ny_ = bank.x[i_n], bank.y[i_n]
    w = bank.weight[i_n]
    pitch = geom.pitch
    virtual_collision = False

    while True:
        free_path = -np.log(rng.random()) / xs.sig_t_max[ig]

        if not virtual_collision:
            theta = np.pi * rng.random()
            phi = 2.0 * np.pi * rng.random()
            dir_x = np.sin(theta) * np.cos(phi)
            dir_y = np.sin(theta) * np.sin(phi)

        nx_ += free_path * dir_x
        ny_ += free_path * dir_y
        nx_ = nx_ % pitch
        ny_ = ny_ % pitch

        mat_id = geom.material_id_at(nx_, ny_)
        mat = materials[mat_id]

        sig_a = mat.SigF[ig] + mat.SigC[ig] + mat.SigL[ig]
        sig_p = mat.SigP[ig]
        sig_s_row = xs.sig_s_dense[mat_id][ig, :]
        sig_s_sum = sig_s_row.sum()
        sig_2n_row = xs.sig_2n_dense[mat_id][ig, :]
        sig_2n_sum = sig_2n_row.sum()
        sig_t = sig_a + sig_s_sum + sig_2n_sum
        sig_v = xs.sig_t_max[ig] - sig_t

        if sig_v / xs.sig_t_max[ig] >= rng.random():
            virtual_collision = True
        else:
            virtual_collision = False
            # Collision estimator: tally every real collision.
            tally[ig] += w / sig_t
            r = rng.random() * sig_t
            if r < sig_s_sum:
                cum_s = np.cumsum(sig_s_row)
                ig = np.searchsorted(cum_s, rng.random() * sig_s_sum)
                ig = min(ig, xs.ng - 1)
            elif r < sig_s_sum + sig_2n_sum:
                # Analog (n,2n): one reaction sampled per Σ_2n, weight
                # doubled to represent two emitted neutrons. Exit group
                # sampled from the Sig2[0][ig, :] row — the P0 block (convention [from,to]).
                w *= _N2N_MULTIPLICITY
                cum_2 = np.cumsum(sig_2n_row)
                ig = np.searchsorted(cum_2, rng.random() * sig_2n_sum)
                ig = min(ig, xs.ng - 1)
            else:
                if sig_a > 0:
                    w *= sig_p / sig_a
                else:
                    w = 0.0
                ig = np.searchsorted(xs.chi_cum, rng.random())
                ig = min(ig, xs.ng - 1)
                break

    bank.x[i_n] = nx_
    bank.y[i_n] = ny_
    bank.weight[i_n] = w
    bank.group[i_n] = ig


# ═══════════════════════════════════════════════════════════════════════
# Population control
# ═══════════════════════════════════════════════════════════════════════

def _russian_roulette(
    bank: NeutronBank,
    weight0: np.ndarray,
    rng: np.random.Generator,
) -> None:
    """Kill low-weight neutrons or restore to start-of-cycle weight."""
    for i_n in range(bank.n):
        if weight0[i_n] > 0:
            terminate_p = 1.0 - bank.weight[i_n] / weight0[i_n]
        else:
            terminate_p = 1.0
        if terminate_p >= rng.random():
            bank.weight[i_n] = 0.0
        elif terminate_p > 0:
            bank.weight[i_n] = weight0[i_n]


def _split_heavy(bank: NeutronBank, rng: np.random.Generator) -> None:
    """Split neutrons with weight > 1 into multiple copies."""
    n_new = 0
    for i_n in range(bank.n):
        if bank.weight[i_n] > 1.0:
            N = int(np.floor(bank.weight[i_n]))
            if bank.weight[i_n] - N > rng.random():
                N += 1
            new_w = bank.weight[i_n] / N
            bank.weight[i_n] = new_w
            for _ in range(N - 1):
                idx = bank.n + n_new
                if idx >= len(bank.x):
                    bank.grow(max(len(bank.x), 100))
                bank.x[idx] = bank.x[i_n]
                bank.y[idx] = bank.y[i_n]
                bank.weight[idx] = new_w
                bank.group[idx] = bank.group[i_n]
                n_new += 1
    bank.n += n_new


# ═══════════════════════════════════════════════════════════════════════
# Parameters and results
# ═══════════════════════════════════════════════════════════════════════

@dataclass
class MCParams:  # concept: hub | role: weld | kind: element | welded: hub, strategy, locate
    """Monte Carlo simulation parameters."""

    n_neutrons: int = 100        # source neutrons per cycle
    n_inactive: int = 100        # inactive cycles (source convergence)
    n_active: int = 2000         # active cycles (tally accumulation)
    pitch: float = 3.6           # unit cell side length (cm)
    seed: int | None = None      # Rng seed (None = random)
    geometry: MCGeometry | None = None  # None → use default slab geometry


@dataclass
class MCResult:  # concept: solution | role: twin | kind: record
    """Results of a Monte Carlo calculation.

    The energy-grid fields (``eg``, ``eg_mid``, ``flux_per_lethargy``)
    are ``None`` when the materials carry no physical grid (synthetic
    Sood-style XS, post-Phase-E). The raw ``tally`` is always populated
    so downstream tests can inspect the per-group counts directly.
    """

    keff: float               # estimated k-effective
    sigma: float              # standard deviation of keff
    keff_history: np.ndarray  # (n_active,) cumulative mean keff
    sigma_history: np.ndarray  # (n_active,) cumulative sigma
    tally: np.ndarray         # (ng,) raw scattering tally (always populated)
    flux_per_lethargy: np.ndarray | None  # (ng,) tally / |du|; None if no grid
    eg_mid: np.ndarray | None  # (ng,) mid-group energies; None if no grid
    eg: np.ndarray | None     # (ng+1,) energy boundaries; None if no grid
    elapsed_seconds: float


# ═══════════════════════════════════════════════════════════════════════
# Solver orchestrator
# ═══════════════════════════════════════════════════════════════════════

def solve_monte_carlo(
    materials: dict[int, Mixture],
    params: MCParams | None = None,
) -> MCResult:
    """Run Monte Carlo neutron transport simulation.

    Parameters
    ----------
    materials : dict mapping material ID (0=cool, 1=clad, 2=fuel) to Mixture.
    params : MCParams (default: 100 neutrons, 100 inactive + 2000 active).
    """
    t_start = time.perf_counter()

    if params is None:
        params = MCParams()
    rng = np.random.default_rng(params.seed)

    geom = params.geometry
    if geom is None:
        geom = SlabPinCell.default_pwr(params.pitch)
    pitch = geom.pitch

    # Precompute cross-section data
    xs = _precompute_xs(materials)

    # Scattering detector tally
    tally = np.zeros(xs.ng)

    # Initialize neutron population
    bank = NeutronBank.initialize(
        params.n_neutrons, pitch, xs.chi_cum, xs.ng, rng,
    )

    keff_active = np.zeros(params.n_active)
    keff_history = np.zeros(params.n_active)
    sigma_history = np.zeros(params.n_active)
    total_cycles = params.n_inactive + params.n_active

    # ── Power iteration cycles ────────────────────────────────────────
    for i_cycle in range(1, total_cycles + 1):
        bank.normalize_weights(params.n_neutrons)
        weight0 = bank.save_start_weights()

        # Transport all neutrons
        for i_n in range(bank.n):
            _random_walk(bank, i_n, geom, materials, xs, rng, tally)

        # Population control
        _russian_roulette(bank, weight0, rng)
        bank.compact()
        _split_heavy(bank, rng)

        # Cycle keff
        keff_cycle = bank.weight[:bank.n].sum() / weight0.sum()

        # Accumulate statistics
        i_active = i_cycle - params.n_inactive
        if i_active <= 0:
            if i_cycle % 20 == 0 or i_cycle <= 5:
                print(f"  Inactive {i_cycle:3d}/{params.n_inactive}  "
                      f"keff_cycle = {keff_cycle:.5f}  n = {bank.n}")
        else:
            ia = i_active - 1
            keff_active[ia] = keff_cycle
            keff_history[ia] = keff_active[:i_active].mean()
            if i_active > 1:
                sigma_history[ia] = np.sqrt(
                    ((keff_active[:i_active] - keff_history[ia])**2).sum()
                    / (i_active - 1) / i_active
                )
            if i_active % 200 == 0 or i_active <= 5:
                print(f"  Active {i_active:4d}/{params.n_active}  "
                      f"keff = {keff_history[ia]:.5f} +/- {sigma_history[ia]:.5f}  "
                      f"n = {bank.n}")

    elapsed = time.perf_counter() - t_start
    print(f"  Elapsed: {elapsed:.1f}s")

    flux_per_lethargy = tally / np.abs(xs.du) if xs.du is not None else None

    return MCResult(
        keff=keff_history[-1],
        sigma=sigma_history[-1],
        keff_history=keff_history,
        sigma_history=sigma_history,
        tally=tally,
        flux_per_lethargy=flux_per_lethargy,
        eg_mid=xs.eg_mid,
        eg=xs.eg,
        elapsed_seconds=elapsed,
    )
