r"""Dimension-agnostic axis primitive for SN phase-space construction.

The S\ :sub:`N` discretisation factors as a tensor product of per-axis
1-D meshes (grand report §15.1 ``L = Σ_axis (D_axis ⊗ Ω_axis ⊗ I_g)``).
This module declares the per-axis primitive used to build that product:

* :class:`Axis1D` — the protocol any 1-D mesh axis satisfies.
* :class:`AxisMesh` — Cartesian axis. Two endpoints (``min`` / ``max``),
  both role-bearing.
* :class:`RadialAxisMesh` — radial axis (sphere / cylinder). One trace
  endpoint (``outer``); the pole at :math:`r=0` is a coordinate
  singularity treated by :class:`MorelMontryAngularSweep` (Hébert
  §3.9.4 Carlson coupled-pole inward sweep) — NOT a face role.
  Conflating the pole with a face endpoint would force every
  consumer to handle a "role that is not a role", violating Pattern 4
  (illegal states unrepresentable). A hollow body also carries
  ``role_inner``, a tag the axis holds and the trace inventory does not
  list (no inner-surface trace yet, #511).

The dim-agnostic shape primitives are exposed as **pure functions on
axis tuples** — :func:`spatial_shape`, :func:`face_labels`,
:func:`face_shape`, :func:`face_outflow_ordinates`. The :class:`~orpheus.sn.problem.SNProblem` class
delegates to these so 3-D admission gates can exercise the shape
algebra on a synthetic axis tuple without instantiating a full SN
phase space — no ``Mesh3D`` exists today, and the pure-function form
is what lets the gates run without one.

See :doc:`/theory/foundations/boundary_conditions` for the
architectural narrative — the axis tuple as the load-bearing key for
the dimension-agnostic face inventory, and why a 3-axis tuple had
nowhere to round-trip through before the mesh became dim-agnostic.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import StrEnum
from typing import TYPE_CHECKING, Literal, Protocol, runtime_checkable

import numpy as np

if TYPE_CHECKING:
    from orpheus.geometry.region_partition import Box
    from orpheus.geometry.spatial_group import Section

from orpheus.geometry import CoordSystem
from orpheus.geometry.deck import (
    FaceRole,
    check_pairings_close,
    parse_face_role,
    parse_face_role_on,
)


# ═══════════════════════════════════════════════════════════════════════
# Coordinate-system enum for an axis
# ═══════════════════════════════════════════════════════════════════════

class AxisCoord(StrEnum):  # concept: coord | role: twin | kind: set
    """Coordinate system carried by a single 1-D axis.

    Distinct from :class:`orpheus.geometry.coord.CoordSystem` (which
    describes a *whole-mesh* coordinate system) because dimension-
    agnostic construction needs to mix coordinate systems on different
    axes — e.g. an (r, z) 2-D mesh has a ``RADIAL_CYLINDRICAL`` axis
    and a ``CARTESIAN`` axis.
    """

    CARTESIAN = "cartesian"
    RADIAL_SPHERICAL = "radial_spherical"
    RADIAL_CYLINDRICAL = "radial_cylindrical"


# ═══════════════════════════════════════════════════════════════════════
# The faces of an axis tuple: typed faces, read from the axes' endpoints
# ═══════════════════════════════════════════════════════════════════════

#: Spatial axis names, positional-by-axis: the same axis order as
#: :attr:`SNProblem.axes`, ``OctantLabel.signs`` and the per-axis kernel
#: tuples, re-exported from :data:`orpheus.geometry.coord.AXIS_NAMES`.
from orpheus.geometry.coord import AXIS_NAMES  # noqa: E402
from orpheus.geometry.face import Face  # noqa: E402
from orpheus.numerics.tangential import half_range  # noqa: E402

#: The outward sign of the face an axis endpoint label stands for: a solid radial axis's single ``"outer"`` endpoint is the
#: ``+1`` face of its axis (the outer radius is ``xmax``). Any other endpoint label (an :class:`AxisMesh` with an
#: overridden ``label_low`` or ``label_high``) stands for no face and is refused by :func:`face_of_endpoint`.
_ENDPOINT_SIGN: "dict[str, Literal[-1, 1]]" = {"min": -1, "max": +1, "outer": +1}


def face_of_endpoint(axis_index: int, endpoint: str) -> Face:
    r"""The face at the endpoint ``endpoint`` of the axis ``axis_index``: the one reading of an endpoint label as a face.

    An axis mesh labels its two ends with words (``AxisMesh.label_low``, ``AxisMesh.label_high``), and this is where a
    word becomes a face; it is not a second door from a face name (that door is :meth:`Face.parse
    <orpheus.geometry.face.Face.parse>`, and an endpoint word is no face name). It retires with the endpoint words, when an
    axis mesh's ends are faces.

    Raises
    ------
    ValueError
        If ``endpoint`` is not one of the canonical labels ``"min"``, ``"max"``, ``"outer"``: an overridden endpoint label has no
        face name.
    """
    sign = _ENDPOINT_SIGN.get(endpoint)
    if sign is None:
        canonical = ", ".join(f"'{e}'" for e in _ENDPOINT_SIGN)
        raise ValueError(f"the endpoint '{endpoint}' of axis {axis_index} has no face name; canonical endpoints are {canonical}.")
    return Face(axis_index, sign)


# ═══════════════════════════════════════════════════════════════════════
# Axis1D Protocol
# ═══════════════════════════════════════════════════════════════════════

@runtime_checkable
class Axis1D(Protocol):  # concept: mesh | role: interface | kind: set
    r"""Capability contract for a 1-D mesh axis.

    Implementations declare:

    * ``edges`` — strictly monotonically increasing cell-face positions,
      shape ``(n+1,)``.
    * ``coord`` — the :class:`AxisCoord` for this axis.
    * ``has_constant_volume_element`` — whether this axis's volume-element
      factor is constant WITHIN every cell (Cartesian: yes; radial: no —
      :math:`r^2\,dr` / :math:`r\,dr` vary across a cell).  The honest
      per-axis form of "is the unit-width mass shortcut exact here?" —
      the moment-mass family keys on it instead of re-interpreting a
      whole-mesh chart tag (P4.6).
    * ``n`` — cell count along the axis (= ``len(edges) - 1``).
    * ``endpoints`` — tuple of endpoint labels that carry roles. Cartesian
      axes have two (``"min"``, ``"max"``); radial axes have one
      (``"outer"``); the pole at :math:`r=0` is intentionally NOT an
      endpoint here — it carries an angular-closure regularity
      condition, not a face role.
    * ``roles`` — mapping ``endpoint_label → FaceRole``, one declared role
      per endpoint: a deck (:class:`~orpheus.geometry.deck.MirrorDeck`,
      :class:`~orpheus.geometry.deck.TranslationDeck`) or an ``int`` tag.
      A radial endpoint is always a tag.

    Pole rationale (D3 of the ultraplan): a boundary condition is a linear
    operator ``apply(outflow) → inflow`` that closes the transport
    equation at a Dirichlet / Neumann / reflective boundary. The pole
    at :math:`r=0` has a fundamentally different mathematical structure
    — the angular redistribution coefficient :math:`1-\mu^2` vanishes
    at :math:`\mu=\pm 1`, so the streaming-collision balance decouples
    from the :math:`\alpha`-cascade and reduces to a plain DD inward
    recurrence in radius (Hébert Eq. 3.434). There is no condition
    to apply; the seed comes from a separate sweep against a
    moment-folded source at :math:`\mu=-1`. Conflating the two into a
    single ``face_buffers[label]`` interface would force every
    consumer to handle a "role that is not a role", violating Pattern 4.
    """

    # Read-only properties (not mutable attributes): implementers are frozen
    # dataclasses / expose ``coord`` as a ``@property``. A mutable Protocol
    # attribute is invariant and rejects a frozen field / read-only property
    # ("edges is not read-only in protocol"; "coord property not assignable");
    # a read-only Protocol member accepts both. Matches ``n``/``endpoints``/
    # ``roles`` below (already read-only) — this is a pure read contract.
    @property
    def edges(self) -> np.ndarray: ...

    @property
    def coord(self) -> AxisCoord: ...

    @property
    def has_constant_volume_element(self) -> bool: ...

    @property
    def n(self) -> int: ...

    @property
    def endpoints(self) -> tuple[str, ...]: ...

    @property
    def roles(self) -> "dict[str, FaceRole]": ...


# ═══════════════════════════════════════════════════════════════════════
# Concrete axis implementations
# ═══════════════════════════════════════════════════════════════════════

@dataclass(frozen=True, slots=True)
class AxisMesh:  # concept: mesh | role: twin | kind: set
    r"""Cartesian 1-D axis. Two endpoints (``min``, ``max``).

    ``edges`` is the source of truth — ``n`` is derived as
    ``len(edges) - 1``, so a mismatched cell count is unrepresentable
    (Pattern 4). The label strings (``min`` / ``max``) are kept as
    fields so a user can override them (e.g. ``"left"`` / ``"right"``
    for slab-conventional naming) without rebuilding the dataclass.

    Parameters
    ----------
    edges : ndarray
        Shape ``(n+1,)``.
        Strictly monotonically increasing cell-face positions.
    role_low : FaceRole
        Role at the low endpoint: a deck or an ``int`` tag; required, and
        ``None`` is not a role (:func:`~orpheus.geometry.deck.parse_face_role`).
    role_high : FaceRole
        Role at the high endpoint. A translation needs a translation on the
        opposite endpoint.
    label_low, label_high : str
        Endpoint labels; default ``"min"`` / ``"max"``.
    """

    edges: np.ndarray
    role_low: FaceRole
    role_high: FaceRole
    label_low: str = "min"
    label_high: str = "max"

    def __post_init__(self) -> None:
        edges = np.ascontiguousarray(self.edges, dtype=float)
        if edges.ndim != 1 or edges.size < 2:
            raise ValueError(
                f"AxisMesh.edges must be a 1-D array with ≥2 entries; "
                f"got shape {edges.shape}"
            )
        if not np.all(np.diff(edges) > 0):
            raise ValueError(
                "AxisMesh.edges must be strictly monotonically increasing"
            )
        object.__setattr__(self, "edges", edges)
        for name in ("role_low", "role_high"):
            object.__setattr__(
                self, name, parse_face_role(getattr(self, name), f"AxisMesh.{name}"),
            )
        check_pairings_close({Face(0, -1): self.role_low, Face(0, +1): self.role_high}, "AxisMesh.roles (the low face is named xmin and the high face xmax whatever its label)")

    @property
    def coord(self) -> AxisCoord:
        return AxisCoord.CARTESIAN

    @property
    def has_constant_volume_element(self) -> bool:
        # The Cartesian dx factor is constant within every cell — the
        # unit-width mass shortcut's validity condition (P4.6).
        return True

    @property
    def n(self) -> int:
        return self.edges.size - 1

    @property
    def endpoints(self) -> tuple[str, ...]:
        return (self.label_low, self.label_high)

    @property
    def roles(self) -> "dict[str, FaceRole]":
        return {self.label_low: self.role_low, self.label_high: self.role_high}


@dataclass(frozen=True, slots=True)
class RadialAxisMesh:  # concept: mesh | role: twin | kind: set
    r"""Radial 1-D axis (sphere or cylinder). One trace endpoint (``outer``).

    The pole at :math:`r=0` is **not** an endpoint in this abstraction
    — see the :class:`Axis1D` docstring for the pole-treatment
    rationale. A hollow axis (``edges[0] > 0``) has an inner surface, a tag
    carried as ``role_inner`` and not listed in :attr:`endpoints`: the
    radial axis has no inner-surface trace yet (#511).

    Parameters
    ----------
    edges : ndarray
        Shape ``(n+1,)``.
        Strictly monotonically increasing radial positions. The first
        entry MAY be 0 (solid-radial mesh that touches the pole); when
        it is, the pole carries an angular-closure regularity
        condition rather than a face role.
    coord : AxisCoord
        Must be :attr:`AxisCoord.RADIAL_SPHERICAL` or
        :attr:`AxisCoord.RADIAL_CYLINDRICAL`.
    role_outer : int
        Tag at the outer radial surface; required. No radial face is a deck:
        the quotient :math:`W = N(G_c)/G_c` of a 1-D radial chart is trivial
        (:class:`~orpheus.geometry.deck.DeckError`).
    role_inner : int or None
        Tag at the inner surface of a hollow axis: required exactly when
        ``edges[0] > 0``, and ``None`` on a solid axis (the pole is not a
        face).
    label_outer : str
        Endpoint label; default ``"outer"``.
    """

    edges: np.ndarray
    coord: AxisCoord
    role_outer: FaceRole
    role_inner: FaceRole | None = None
    label_outer: str = "outer"

    def __post_init__(self) -> None:
        edges = np.ascontiguousarray(self.edges, dtype=float)
        if edges.ndim != 1 or edges.size < 2:
            raise ValueError(
                f"RadialAxisMesh.edges must be a 1-D array with ≥2 entries; "
                f"got shape {edges.shape}"
            )
        if not np.all(np.diff(edges) > 0):
            raise ValueError(
                "RadialAxisMesh.edges must be strictly monotonically increasing"
            )
        if edges[0] < 0:
            raise ValueError(
                f"RadialAxisMesh.edges[0] must be ≥0; got {edges[0]}"
            )
        if self.coord not in (
            AxisCoord.RADIAL_SPHERICAL, AxisCoord.RADIAL_CYLINDRICAL,
        ):
            raise ValueError(
                f"RadialAxisMesh.coord must be RADIAL_SPHERICAL or "
                f"RADIAL_CYLINDRICAL; got {self.coord!r}"
            )
        object.__setattr__(self, "edges", edges)
        chart = coord_system((self,))
        object.__setattr__(
            self, "role_outer", parse_face_role_on(self.role_outer, chart, 0, "RadialAxisMesh.role_outer"),
        )
        hollow = bool(edges[0] > 0.0)
        if hollow and self.role_inner is None:
            raise ValueError(
                f"RadialAxisMesh.role_inner is required on a hollow axis (edges[0] = {edges[0]!r} > 0): "
                f"the inner surface carries a tag"
            )
        if not hollow and self.role_inner is not None:
            raise ValueError(
                f"RadialAxisMesh.role_inner must be None on a solid axis (edges[0] = 0): the pole is not a face, "
                f"got {self.role_inner!r}"
            )
        if self.role_inner is not None:
            object.__setattr__(
                self, "role_inner", parse_face_role_on(self.role_inner, chart, 0, "RadialAxisMesh.role_inner"),
            )

    @property
    def has_constant_volume_element(self) -> bool:
        # r²dr (sphere) / r dr (cylinder) vary WITHIN a cell — the
        # unit-width mass shortcut is invalid here (P4.6).
        return False

    @property
    def n(self) -> int:
        return self.edges.size - 1

    @property
    def endpoints(self) -> tuple[str, ...]:
        return (self.label_outer,)

    @property
    def roles(self) -> "dict[str, FaceRole]":
        return {self.label_outer: self.role_outer}


# ═══════════════════════════════════════════════════════════════════════
# Dim-agnostic shape primitives — pure functions on axis tuples
# ═══════════════════════════════════════════════════════════════════════

def spatial_shape(axes: tuple[Axis1D, ...]) -> tuple[int, ...]:
    """Per-axis cell counts ``(n_0, n_1, ...)``."""
    return tuple(a.n for a in axes)


def face_labels(axes: tuple[Axis1D, ...]) -> tuple[Face, ...]:
    """The faces that carry a trace, read from each axis's endpoints (:func:`face_of_endpoint`).

    The iteration order is ``(axis_index ascending, endpoint in
    axis.endpoints order)``. This order is the canonical concatenation
    order for :meth:`AngularFlux.to_flat` (C3) and the canonical
    iteration order for :attr:`AngularBoundaryFlux.face_buffers` (C4).
    """
    return tuple(
        face_of_endpoint(i, ep)
        for i, axis in enumerate(axes)
        for ep in axis.endpoints
    )


def box_of_axes(axes: tuple[Axis1D, ...]) -> "Box":
    """The box an axis tuple spans in the coordinates of its section: the first and the last edge of each axis."""
    from orpheus.geometry.region_partition import Box

    return Box(tuple(float(axis.edges[0]) for axis in axes), tuple(float(axis.edges[-1]) for axis in axes))


def roles_of_axes(axes: tuple[Axis1D, ...]) -> "dict[Face, FaceRole]":
    """The role of every boundary face of an axis tuple, keyed by the faces of the domain rule and in their order.

    The faces are :func:`~orpheus.geometry.domain.face_inventory` of the tuple's box (:func:`box_of_axes`) in the orbit space
    its coordinate system poses, the one rule of the faces of a box: the pole of a solid radial axis is on a wall and has no
    role, the inner face of a hollow one does. Each face's role is read from its axis: the inner tag of a hollow
    :class:`RadialAxisMesh` (``role_inner``, #511: the radial axis has no inner-surface trace) or the role of the endpoint
    the face is (:func:`face_of_endpoint`). An axis tuple whose declared ends are not those faces is refused.
    """
    from orpheus.geometry.domain import face_inventory, orbit_space_of

    declared: dict[Face, FaceRole] = {}
    for i, axis in enumerate(axes):
        if isinstance(axis, RadialAxisMesh) and axis.role_inner is not None:
            declared[Face(i, -1)] = axis.role_inner
        for endpoint, role in axis.roles.items():
            declared[face_of_endpoint(i, endpoint)] = role
    box = box_of_axes(axes)
    inventory = face_inventory(orbit_space_of(coord_system(axes), len(axes)), box)
    if set(declared) != set(inventory):
        raise ValueError(
            f"the axes declare roles on the faces {[f.name for f in sorted(declared)]}, not on the faces "
            f"{[f.name for f in inventory]} of their box"
        )
    return {face: declared[face] for face in inventory}


def face_shape(
    axes: tuple[Axis1D, ...], face: Face,
) -> tuple[int, ...]:
    """Spatial shape of one boundary face.

    The face on ``axes[face.axis]`` lies in the codimension-1
    hyperplane spanned by the other axes; its shape is the per-axis
    cell count of those axes in axis-index order.
    """
    return tuple(
        axes[j].n for j in range(len(axes)) if j != face.axis
    )


def trace_face_shapes(axes: tuple[Axis1D, ...]) -> tuple[tuple[Face, tuple[int, ...]], ...]:
    """Every boundary face that carries a trace, with its spatial shape, in :func:`face_labels` order.

    The one spelling of the traced-face list both trace spaces are built over, through :func:`~orpheus.transport.phase_spaces.trace_faces`: the angular trace
    (:func:`~orpheus.transport.phase_spaces.angular_trace_space`) is :func:`~orpheus.numerics.trace.trace_space` over the faces, one summand
    ``<angular, energy, spatial[, moments]>`` per face whose spatial shape is the face's shape here, and the scalar trace
    (:func:`~orpheus.transport.phase_spaces.scalar_trace_space`) is :func:`~orpheus.numerics.trace.hemispheric_trace` over the same faces, the face's measure the weights of its
    spatial factor. The pole of a radial axis is not a face and never appears.
    """
    return tuple((face, face_shape(axes, face)) for face in face_labels(axes))


def face_outflow_ordinates(section: "Section", face: Face, quad) -> np.ndarray:
    r"""Ordinate indices whose direction-cosine is OUTWARD at this face.

    The ``outflow`` part of the face's half-range
    (:func:`~orpheus.numerics.tangential.half_range`) on the ambient column and sign of the face's normal in ``section``
    (:meth:`~orpheus.geometry.spatial_group.Section.normal`): ordinates with :math:`\sigma_f\,\Omega\cdot e_{c_f} > 0` are
    outflowing. The column is the section's and never the face's axis index: on the (r, z) section the face ``ymax`` is
    normal to the column z. The comparison
    with zero is exact, so ordinates exactly tangent to the face are excluded:
    they contribute neither inflow nor outflow at the boundary and are skipped
    by every consumer (the sweep, the matvec, and the pack convention).
    """
    # The half-range reads ``mean_axis_cosine``, not ``axis_cosines`` (phase
    # 0.2): "is this ordinate outflowing at this face?" is a FLUX question, so
    # on an axis the rule has suppressed, zero is the answer — and every such
    # ordinate is then tangential: neither inflow nor outflow.
    column, sign = section.normal(face)
    half = half_range(quad, column, sign=sign)
    return half.outflow.array()


def coord_system(axes: tuple[Axis1D, ...]):
    r"""Whole-mesh :class:`~orpheus.geometry.CoordSystem` of an axis tuple.

    The single-axis coordinate map is

    * :attr:`AxisCoord.CARTESIAN` → ``CoordSystem.CARTESIAN``
    * :attr:`AxisCoord.RADIAL_SPHERICAL` → ``CoordSystem.SPHERICAL``
    * :attr:`AxisCoord.RADIAL_CYLINDRICAL` → ``CoordSystem.CYLINDRICAL``

    Multi-axis tuples must be all-Cartesian — a curvilinear axis only
    has meaning as the sole axis of a 1-D solid mesh (the reduced
    streaming operators and the angular closure are 1-D
    constructions); mixing it into a product mesh is unrepresentable.

    Raises
    ------
    NotImplementedError
        If a multi-axis tuple contains a non-Cartesian axis.
    """
    if len(axes) == 1:
        return {
            AxisCoord.CARTESIAN: CoordSystem.CARTESIAN,
            AxisCoord.RADIAL_SPHERICAL: CoordSystem.SPHERICAL,
            AxisCoord.RADIAL_CYLINDRICAL: CoordSystem.CYLINDRICAL,
        }[axes[0].coord]
    non_cartesian = [ax.coord for ax in axes if ax.coord is not AxisCoord.CARTESIAN]
    if non_cartesian:
        raise NotImplementedError(
            f"coord_system: multi-axis meshes must be all-Cartesian; "
            f"got non-Cartesian axis coords {non_cartesian!r}"
        )
    return CoordSystem.CARTESIAN
