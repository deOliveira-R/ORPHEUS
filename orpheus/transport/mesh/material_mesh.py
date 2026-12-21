r"""Mesh + materials — the method-agnostic transport data carrier.

:class:`MaterialMesh` is the "mesh + materials" middle type the codebase
was missing.  Between the geometry :class:`~orpheus.mesh.structured.Mesh1D`
/ :class:`~orpheus.mesh.structured.Mesh2D` (which carry material *ids* but
no :class:`~orpheus.data.macro_xs.mixture.Mixture` cross sections) and a
method-specific phase space such as
:class:`~orpheus.sn.problem.SNProblem` (mesh + materials + *quadrature* +
sweep machinery) there was no carrier for *just* mesh + materials.

The abstraction axis is **data vs behavior**:

* :class:`MaterialMesh` is the **method-agnostic transport state / data**
  — the axes/mesh, the per-material :class:`Mixture` dict, the material
  map, cell volumes, the uniform group count :attr:`ng`, the natural
  volume measure, and the macroscopic XS field built from them.
* The **method layer** (angular quadrature + sweep/streaming stencil +
  boundary trace + closures) is *behavior*.  A method-specific mesh
  **is a** :class:`MaterialMesh` that adds that behavior:
  ``SNProblem(MaterialMesh)`` (quadrature + sweep machinery + angular
  trace) and ``DiffusionMesh(MaterialMesh)`` (scalar trace + realized
  realized boundary operators; #290 P7a), each conforming **structurally** to the
  :class:`~orpheus.transport.method.TransportMethod` Protocol (minted
  at #290 P7b over both witnesses; the shared
  :func:`~orpheus.transport.method.realize_boundary` body
  realizes every method-mesh's bound exterior conditions through it).

This is the layer where cross-section **homogenization** lands: a
fine-mesh :class:`~orpheus.sn.solution.Solution` plus a coarse
:class:`~orpheus.mesh.structured.Mesh1D` / :class:`~orpheus.mesh.structured.Mesh2D`
produce a homogenized
:class:`MaterialMesh` (flux·volume-weighted collapse), which a transport
method can then *promote* back to a solvable phase space
(:meth:`SNProblem.from_material_mesh`).

Layer (``tests/gates/test_layer_imports.py``): L2 ``transport``.  It imports
only ``geometry`` (legacy mesh shapes), ``numerics`` (the volume
measure), ``data`` (the :class:`Mixture` type, ``TYPE_CHECKING``), and
its sibling :mod:`~orpheus.mesh.axis` /
:mod:`~orpheus.transport.mesh.material_xs_field` modules.  It imports no
L3 method package — which is exactly what let it be promoted out of
``orpheus.sn``.
"""

from __future__ import annotations

import functools

from functools import cached_property
from typing import TYPE_CHECKING, Any

from collections.abc import Mapping

import numpy as np

from orpheus.data.materials import Materials, energy_axis_of
# The SPACE-FACTOR axis vocabulary (campaign 1, CS1) — aliased because this
# module's own ``Axis1D``/``self.axes`` are GEOMETRIC axes (a different
# concept; the naming coordination is the Q3 rename issue).
from orpheus.geometry.manifold import FlatQuotient
from orpheus.numerics.axis import Axis as SpaceFactorAxis
from orpheus.numerics.metric import DiagonalMetric
from orpheus.numerics.factor import Factor, FormlessVariance, Kind, Subquotient, Variance
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.axis_marginal import AxisRetractionOperator
from orpheus.numerics.space import TensorSpace
from orpheus.geometry.colouring import UncomputedSymmetries, colouring_symmetry
from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.domain import coordinate_word
from orpheus.geometry.face import Face
from orpheus.mesh.axis import AXIS_COORD_OF_WORD, AxisCoord
from orpheus.mesh.legacy_adapter import axes_of_structured, structured_of
from orpheus.mesh.structured import StructuredMesh
from orpheus.transport.boundary_conditions.admission import FaceSite
from orpheus.transport.mesh.curvilinear_scope import refuse_curvilinear_2d
from orpheus.transport.mesh.material_xs_field import MaterialXSField

if TYPE_CHECKING:
    from orpheus.data.macro_xs.mixture import Mixture
    from orpheus.geometry.colouring import Symmetries
    from orpheus.geometry.deck import FaceRole
    from orpheus.numerics.space import Member
    from orpheus.transport.boundary_conditions.declared import BoundaryConditions


__all__ = ["MaterialMesh", "conditions_key"]


def conditions_key(declared: "BoundaryConditions") -> tuple:
    """The declared exterior conditions' contribution to a method-mesh's phase-space key, in tag order.

    A condition is a :class:`~orpheus.values.content.ContentIdentity` whose equality and hash are its content, so it keys as
    itself. A condition with no content identity (one holding an open sampler, whose profile is a callable, hence contentless)
    cannot be hashed (``hash`` raises :class:`~orpheus.values.content.ContentlessError`, a ``TypeError``) and keys by type and
    object instead: honest, because a callable has no content to compare. Two problems with the same mesh and different
    conditions are different phase spaces, because the conditions enter the key; the roles (a deck's content or an ``int`` tag)
    enter through :func:`_axis_key`.
    """
    def key(condition) -> object:
        try:
            hash(condition)
        except TypeError:
            return (type(condition).__qualname__, id(condition))
        return condition

    return tuple((tag, key(declared[tag])) for tag in sorted(declared))


#: The chart of the radial axis of a one-axis body, by coordinate word: the third member of the axis key.


def _axis_key(mesh: StructuredMesh, coord: CoordSystem, axis: int) -> tuple:
    """One axis's content, read from the mesh: its kind, edges, face ROLES (a deck's content or an ``int`` tag), end labels and chart.

    The tuple is the one the axis objects of the former axis-primary carriers spelled (a radial axis of a body of one axis: its outer and inner role, its chart; any other axis:
    its low and high role and its two end labels, which are the canonical ones: a carrier is refused a custom label at its trace), so the identity digest of a problem is the one it
    always had. ELEGANCE-DEBT[axis-key] #646: retires at step 5 of the flip of the consumers (U9b), where the key is computed from the mesh alone and its digest moves once.
    """
    edges = np.ascontiguousarray(mesh.edges_along(axis))
    roles = mesh.domain.roles
    if coord is not CoordSystem.CARTESIAN:
        return ("RadialAxisMesh", edges.tobytes(), AXIS_COORD_OF_WORD[coord], roles[Face(axis, +1)], roles.get(Face(axis, -1)), "outer")
    return ("AxisMesh", edges.tobytes(), roles[Face(axis, -1)], roles[Face(axis, +1)], "min", "max")


def trace_face_labels(mesh: StructuredMesh) -> tuple[Face, ...]:
    r"""The faces of ``mesh`` that carry a trace, axis by axis with the lower face first: the faces of its domain, less the inner face of a radial axis.

    The inner face of a hollow radial body is a tag the domain lists and the trace does not (the radial axis has no inner-surface trace, #511); the pole of a solid radial
    axis is on a wall of the orbit space and is not a face of the domain at all. A radial axis is one whose orbit volume has an exponent above 1
    (:meth:`FlatQuotient.axis_volume <orpheus.geometry.manifold.FlatQuotient.axis_volume>`). This is the order of the angular and scalar traces' summands and of the faces of
    :func:`~orpheus.transport.phase_spaces.trace_faces`.
    """
    quotient = mesh.domain.quotient
    return tuple(face for face in mesh.domain.faces if not (face.sign < 0 and quotient.axis_volume(face.axis).exponent > 1))


class MaterialMesh:  # concept: mesh | role: weld | kind: set | welded: mesh, regions, xsfield, digest, hub
    r"""Method-agnostic mesh + materials carrier.

    The carrier holds one :class:`~orpheus.mesh.structured.StructuredMesh` (its domain, its cells and the measures of its cells) and reads nothing else of the geometry: the
    shape, the volumes, the widths, the coordinate word, the face roles and the material of each cell are read off it. The material map of the carrier IS the mesh's
    :attr:`~orpheus.mesh.structured.StructuredMesh.cell_materials`, the same array and not a copy. The constructor takes the mesh through
    :func:`~orpheus.mesh.legacy_adapter.structured_of` once (an old :class:`~orpheus.mesh.structured.Mesh1D` /
    :class:`~orpheus.mesh.structured.Mesh2D` is upgraded to the structured mesh over the coarsest domain that carries it; a structured mesh is held as it is), and the
    classmethods that promote a carrier pass the held mesh on.

    Parameters
    ----------
    mesh : StructuredMesh, Mesh1D or Mesh2D
        Base geometry. Its cell materials key into ``materials``.
    materials : Materials or mapping of material id to Mixture
        The stage-1 declaration (a bare ``{id: Mixture}`` dict is parsed
        into :class:`~orpheus.data.materials.Materials` at this
        boundary). The authoritative source of truth for both cross
        sections and the group count :attr:`ng`.  All materials must
        agree on ``ng`` — heterogeneous group structures are a
        homogenization-step concern that must precede method-mesh
        construction.

    Attributes
    ----------
    structured : StructuredMesh
        The mesh the carrier reads.
    mesh : object
        The mesh the carrier was given, as it was given (``None`` for a carrier of three or more axes built from an axis tuple).
        ELEGANCE-DEBT[given-mesh] #646: an interim for the readers that still read the old members off it; retires at step 5 of the flip of the
        consumers (U9b), where the member is the structured mesh and :attr:`structured` goes. No code of the carrier reads it.
    materials : Materials
        The stage-1 declaration (parsed at construction; single source
        of truth — its mapping surface serves every dict-shaped read).
    mat_map : np.ndarray
        Material-id assignment, shape :attr:`spatial_shape`: the mesh's ``cell_materials``.
    ng : int
        Number of energy groups, derived from materials and validated
        for consistency.
    """

    def __init__(
        self,
        mesh: object,
        materials: "Materials | Mapping[int, Mixture]",
        sigma_t_cell: np.ndarray | None = None,
    ) -> None:
        self._init_data(structured=structured_of(mesh), given=mesh, materials=materials, sigma_t_cell=sigma_t_cell)

    def _init_data(
        self,
        *,
        structured: StructuredMesh,
        given: object,
        materials: "Materials | Mapping[int, Mixture]",
        sigma_t_cell: np.ndarray | None = None,
    ) -> None:
        r"""The ONE data-construction body every surface funnels into.

        Subclasses (``SNProblem``, ``DiffusionMesh``) call this from their own ``_init_core`` to populate the method-agnostic data block, then layer their behavior
        (quadrature, sweep stencil, boundary trace) on top. ``structured`` is the mesh the carrier reads; ``given`` is the object the constructor was given, held only
        to be returned by :attr:`mesh`.
        """
        refuse_curvilinear_2d(structured)
        self._structured: StructuredMesh = structured
        self._given_mesh = given
        # ``materials`` is REQUIRED: a MaterialMesh without materials has no ``ng`` and no XS field, an illegal state; it is parsed at THIS boundary into the stage-1
        # :class:`~orpheus.data.materials.Materials` declaration (a bare ``{id: Mixture}`` dict is admitted and normalized once).
        self.materials: "Materials" = Materials.of(materials)
        # ``np.diff(edges)`` is bitwise identical to the spellings it replaced; ``axis_widths`` is THE single spelling of per-axis cell widths, positional-by-axis.
        self.axis_widths: tuple[np.ndarray, ...] = tuple(structured.widths_along(a) for a in range(structured.ndim))
        self.nx: int = structured.shape[0]
        # The coordinate word is read once, here, and held for the life of the carrier: a read of it on the hot path (the sweep reads it thousands of times a solve) is the carrier's.
        self.coord: CoordSystem = coordinate_word(structured.domain)

        # Materials consistency validation (Issue #197 PR-TYPED-0), at construction and not lazily: (1) every material id of the cells has an entry in ``materials``;
        # (2) all materials agree on ``ng`` (heterogeneous ``ng`` is a homogenization-step concern that must precede method-mesh construction).
        self._validate_materials()
        # The per-cell total cross section is a DATUM of the Problem (consumers campaign step 2, O-5/O-6, 2026-09-13): derived from the materials by default, REPLACED by
        # :meth:`with_cross_sections` — one field, always present. It enters :attr:`_identity_key` and NOT :attr:`_contractibility_key`: a depletion step is another Problem
        # on the SAME phase space. Layout: the principled ``(ng, *spatial)`` every per-cell view uses (#196 PR-INDEX-3).
        self.sigma_t_cell: np.ndarray = self._admit_sigma_t_cell(sigma_t_cell)
        _ = self.ng  # trigger the consistency check of ``ng`` eagerly

    @property
    def structured(self) -> StructuredMesh:
        """The mesh this carrier reads."""
        return self._structured

    @property
    def mesh(self) -> Any:
        """The mesh this carrier was given, as it was given: a read-only view of the one slot that holds it. No code of the carrier reads it.

        ELEGANCE-DEBT[given-mesh] #646: retires with the old mesh classes at step 5 of the flip of the consumers (U9b), where the mesh is the structured mesh.
        """
        return self._given_mesh

    @property
    def mat_map(self) -> np.ndarray:
        """The material id of every cell, shape :attr:`spatial_shape`: the mesh's ``cell_materials`` itself."""
        return self._structured.cell_materials

    @functools.cached_property
    def axes(self) -> tuple:
        """The axis tuple this carrier's mesh describes, derived on first read.

        ELEGANCE-DEBT[axes-derived] #646: an interim for the readers that still take an axis tuple: ``scheme.moment_axis`` and ``scheme.trial_space`` (and the tests that
        pass them), and the production trace (``SNProblem`` hands the carrier to ``trace_faces``, which reads ``mesh.axes``; ``Mesh1DMethodMesh``, the base of CP, MoC and MC,
        reads its own ``axes``); retires at step 5 of the flip of the consumers (U9b), when those take the mesh. No other code of the carrier reads it.
        """
        return axes_of_structured(self._structured)

    # NOTE: a GENERAL axis-native ``MaterialMesh.from_axes`` (arbitrary
    # cell count / coordinate system) is still intentionally NOT provided.
    # ``SNProblem.from_axes`` already exists with a different
    # (quadrature-bearing) signature, so a base ``from_axes`` here would be
    # an incompatible override; and the base class has no axis-native
    # consumer today — the infinite-medium problem poses on its own space
    # (``HomogeneousProblem.space``, Energy ⊗ the counting point) and
    # builds no carrier at all since the CS4c coda (until then a
    # ``from_materials`` factory fabricated a mesh-less one-cell carrier
    # here whose ``[0, 1]`` edges, node and chart nothing consumed;
    # retired 2026-09-08). ``.homogenize`` still builds via the legacy
    # ``MaterialMesh(coarse_mesh, materials)`` ctor. Defer the general
    # form until a real N-cell consumer exists (defer-until-≥2-instances).

    # ── identity (consumers campaign step 1 — R-cc3 / R-cc8 / O-6) ────────
    #
    # ONE definition, at the data tier, EXTENDED by the method meshes exactly
    # as ``EnergyAxis`` extends ``Axis.content_parts``:
    #
    # * ``_contractibility_key`` — may two solutions' FIELDS be paired? The
    #   geometry (every axis: edges, face roles, labels, chart), the
    #   material assignment and the materials' CONTENT. ``SNProblem`` extends it
    #   with the quadrature and the scheme TYPE; ``same_phase_space`` compares
    #   it. This is what ``Solution.compare`` / ``homogenize`` / ``condense``
    #   ask, and it deliberately EXCLUDES the angular closure and the
    #   truncation order (R-cc8: fields from two closures or two retained
    #   orders stay contractible — do not "strengthen" it by adding them).
    # * ``_identity_key`` — is this the SAME PROBLEM? Every generating datum
    #   by content: the contractibility key plus whatever the method mesh
    #   adds (the closure class, the clamped order). ``__eq__``/``__hash__``
    #   compare it, so a saved-and-reloaded problem compares equal and a
    #   problem can key a registry. Identity is strictly finer than
    #   contractibility (``a == b ⟹ a.same_phase_space(b)``).
    #
    # Both keys are computed ONCE (the generating data is set in
    # ``_init_data``/``_init_core`` and never reassigned; every array it holds
    # is a frozen axis's read-only edges, a Mixture's read-only fields or the
    # ``mat_map`` no consumer writes). `[M]` a live key costs ~1 ms per call on
    # 421-group data and the SN geometry cache reads a problem's hash 6–10×
    # per solve, which is why caching is a design constraint, not a nicety.
    # ⚠ Until 2026-09-12 ``SNProblem.is_same_phase_space`` compared CONSTITUENT
    # identity (``mesh is``, ``quad is``, per-Mixture ``is``): vacuous at d≥3
    # (``None is None`` — different 3-D problems compared equal) and false for
    # every same-data pair built by two ``from_axes`` calls (GitHub #459).

    def _admit_sigma_t_cell(self, sigma_t_cell: np.ndarray | None) -> np.ndarray:
        """The Problem's per-cell :math:`\\sigma_t` datum, ``(ng, *spatial)``.

        ``None`` derives it from the materials through the ONE per-cell
        assembler (:func:`~orpheus.data.cell_xs.assemble_cell_xs`);
        an explicit array is the replaced datum of a σ-variant Problem
        (:meth:`with_cross_sections`) and must carry the same layout.
        """
        from orpheus.data.cell_xs import assemble_cell_xs

        shape = (self.ng, *self.spatial_shape)
        if sigma_t_cell is None:
            xs = assemble_cell_xs(self.materials, self.mat_map)
            sigma_t_cell = xs.sig_t.T.reshape(shape)
        # NORMALISED so that re-declaring the same σ_t is the SAME Problem
        # (the identity key hashes the bytes): C-contiguous float64, -0.0
        # canonicalised to +0.0 by the ``+ 0.0`` (which also copies), and
        # READ-ONLY — the key is cached from these bytes, so an in-place
        # write would desynchronise identity from content.
        arr = np.ascontiguousarray(sigma_t_cell, dtype=np.float64) + 0.0
        if arr.shape != shape:
            raise ValueError(
                f"sigma_t_cell must be the per-cell (ng, *spatial) datum "
                f"{shape}; got {arr.shape}."
            )
        arr.setflags(write=False)
        return arr

    @cached_property
    def present_materials(self) -> "Materials":
        r"""The materials some region of this carrier carries (keyed as in ``materials``): the ones a posing on it reads.

        ``materials`` may hold entries no cell maps to; every question about the
        PHYSICS of this carrier (its energy axis, its absorption-free classes)
        is asked of the present ones.
        """
        return self.materials.restrict(sorted(int(i) for i in np.unique(self.mat_map)))

    @cached_property
    def mat_xs(self) -> "MaterialXSField":
        """The macroscopic XS field of THIS Problem — minted once per hub.

        A :class:`~orpheus.transport.mesh.material_xs_field.MaterialXSField`
        built from this hub's constituents: the per-material :class:`Mixture`
        data, the ``mat_map``, the :attr:`sigma_t_cell` datum, the shared
        :attr:`cells_by_material` layout and the :attr:`bulk_space` its
        per-cell views live on. It is the single source of truth for both
        per-cell and per-material XS access used by every transport operator.
        Cached on the hub (consumers campaign step 2, O-6): every consumer of
        one Problem shares one field; a σ-variant Problem
        (:meth:`with_cross_sections`) owns another. The hub owns its field and
        the field does not know the hub, so this module imports the field's
        and not the reverse.
        """
        return MaterialXSField(
            materials=self.materials,
            mat_map=self.mat_map,
            sigma_t_cell=self.sigma_t_cell,
            cells_by_material=self.cells_by_material,
            space=self.bulk_space,
        )

    def with_cross_sections(self, sigma_t_cell: np.ndarray) -> "MaterialMesh":
        """A NEW Problem over the same phase space with the per-cell
        :math:`\\sigma_t` datum replaced (O-5, 2026-09-13).

        Same generating geometry, material assignment and materials — so
        :meth:`same_phase_space` holds and fields pair — with another
        identity (the datum enters :attr:`_identity_key`).  The base spelling
        covers the material mesh itself; subclasses re-spell it through their
        own constructors (:meth:`SNProblem.with_cross_sections`).
        """
        obj = type(self).__new__(type(self))
        obj._init_data(structured=self._structured, given=self._given_mesh, materials=self.materials, sigma_t_cell=sigma_t_cell)
        return obj

    @cached_property
    def _contractibility_key(self) -> tuple:
        return (
            tuple(_axis_key(self._structured, self.coord, a) for a in range(self.ndim)),
            (self.mat_map.shape, np.ascontiguousarray(self.mat_map).tobytes()),
            tuple((int(i), self.materials[i].content_digest) for i in sorted(self.materials.ids)),
        )

    @cached_property
    def _identity_key(self) -> tuple:
        return (self._contractibility_key, self.sigma_t_cell.tobytes())

    def same_phase_space(self, other: "MaterialMesh") -> bool:
        r"""True iff ``other`` realizes the SAME discrete phase space — the
        pairing guard for consumers that combine FIELDS from two solutions
        (:meth:`SolutionBase.compare <orpheus.sn.solution.SolutionBase.compare>`,
        the adjoint-weighted ``homogenize`` / ``condense``).

        Contractibility by CONTENT (R-cc8, 2026-09-12): the geometry, the
        material assignment and the materials' content — and, on an
        :class:`~orpheus.sn.problem.SNProblem`, the quadrature and
        the scheme TYPE. Two hubs built from equal data pair whatever objects
        they were built from. It deliberately EXCLUDES the angular closure
        (a solve-time sweep strategy near the pole changes neither the field
        layout nor the quadrature the pairings contract over) and the
        retained scattering order (`[M]` the returned carrier's shape is
        order-invariant), so a forward and an adjoint solve over the same
        phase space pair even when they are DIFFERENT problems — that
        distinction is ``==``'s (the full identity), not this method's.
        """
        if type(other) is not type(self):
            return False
        return self._contractibility_key == other._contractibility_key

    def __eq__(self, other: object) -> bool:
        if type(other) is not type(self):
            return NotImplemented
        return self._identity_key == other._identity_key  # type: ignore[attr-defined]

    def __hash__(self) -> int:
        return hash((type(self), self._identity_key))

    # ── Materials validation ──────────────────────────────────────────

    def _validate_materials(self) -> None:
        """Validate the assignment against the declaration.

        Every material id referenced in ``self.mat_map`` MUST appear in
        the declaration — discharged through the declaration's OWN
        reachable-subset constructor
        (:meth:`~orpheus.data.materials.Materials.restrict`, the
        assigned-but-undeclared guard at its one home; un-weld arc). The
        empty-declaration refusal fires even earlier, at the
        ``Materials`` admission inside ``_init_data``'s parse. Failure
        surfaces at construction time, not lazily inside a solver step.

        Raises
        ------
        ValueError
            If any ``mat_map`` id is missing from the declaration; the
            error message shows both sets so the user can see the gap.
        """
        self.materials.restrict(int(x) for x in np.unique(self.mat_map))

    # ── Properties ────────────────────────────────────────────────────

    @property
    def ng(self) -> int:
        """Number of energy groups; uniform across all materials.

        Derived from ``self.materials``; the single source of truth for
        the group count.  All materials must agree on ``ng`` — a
        method-mesh requires one uniform group structure across the mesh.

        Raises
        ------
        ~orpheus.data.materials.InconsistentMaterialsError
            If materials disagree on ``ng`` (the rule's one home is
            :meth:`~orpheus.data.materials.Materials.uniform_group_count`).  A homogenization /
            condensation step must precede method-mesh construction in
            that case.
        ValueError
            Never for emptiness here — the empty declaration is refused
            at the ``Materials`` admission inside ``_init_data``'s
            parse, so a constructed carrier always has ≥1 material.
        """
        return self.materials.uniform_group_count()

    @property
    def volumes(self) -> np.ndarray:
        """Cell volumes, shape ``spatial_shape`` (rank ``ndim``): the mesh's stored measures."""
        return self._structured.volumes

    @cached_property
    def cells_by_material(self) -> dict[int, tuple[np.ndarray, ...]]:
        r"""Per-material cell-index arrays — the mesh's material LAYOUT.

        For each declared material id, the ``np.where`` index tuple such
        that ``mat_map[indices] == mid`` everywhere — one index array PER
        MESH AXIS (``(ix,)`` on 1-D, ``(ix, iy)`` on 2-D).  A pure
        function of :attr:`mat_map`, so it lives HERE (the mesh owns its
        machinery), cached once, and is SHARED by every per-material
        field built over this mesh
        (:class:`~orpheus.transport.material_field.MaterialField` — the
        CS4c kernel fields — and the
        :class:`~orpheus.transport.mesh.material_xs_field.MaterialXSField`
        facade, which receives this object as a constituent) — no consumer
        recomputes the ``where`` partition.

        A material declared but UNUSED on the map yields empty index
        arrays — harmless to every accumulation verb (empty fancy
        index, empty einsum).

        Returns
        -------
        dict[int, tuple[np.ndarray, ...]]
            ``{mid: indices}`` for every id in :attr:`materials`; tuple
            arity is the mesh ndim.
        """
        return {
            mid: np.where(self.mat_map == mid)
            for mid in self.materials
        }

    # CS1.5 re-point: ``bulk_space`` moves to ``Medium`` (the carrier concept
    # that genuinely owns it); the property rides that carve unchanged.
    @cached_property
    def bulk_space(self) -> TensorSpace:
        r"""The scalar-bulk function space of this carrier — axis-built (CS1).

        The UNIFORM formula, honest on EVERY member of the hierarchy
        (single generic body, Cardinal Rule 2)::

            of_axes(energy_axis, SpaceFactorAxis("spatial", spatial_shape,
                                                 weights=volumes, NODAL))

        * **The quotient point** — the space the infinite-medium problem
          poses on (``HomogeneousProblem.space``: Energy ⊗ a counting
          point, shape ``(ng, 1)``) — is minted from the Mixture, not from
          a carrier, since the CS4c coda. A genuine UNIT-width one-cell
          mesh carries the same measure through this formula: ``[M]`` its
          volumes are ``[1.0]``, so the spatial factor canonicalizes to
          the COUNTING weight — the normalized "per unit volume" density
          convention (collapse doctrine, clause 1). It is NOT the pose's
          space: its spatial axis keeps its atom, the cell centre on ℝ
          (ruling 71), so the two are isometric and distinct, and the
          collapse ℝ → {*} is a map, not an identity (the user's ruling,
          2026-10-21, at S7; G2.1 pins the shared arms). Until the coda a
          fabricated ``from_materials`` carrier played this role.
        * **A genuine one-cell mesh of width ≠ 1** keeps ``V ≠ 1`` BY THE
          DATA — distinguished from the quotient point by MEASURE, hence
          (through the derived name) by space identity. ⚠ Provably
          invisible to ``.H`` (a scalar metric commutes with every
          operator — the F2 measurement); identity is the only
          instrument that carries it.
        * **A meshed carrier** (``SNProblem``/``DiffusionMesh`` inherit this)
          gets the honest scalar bulk ``(ng, *spatial)`` with cell-volume
          weights — the seed of CS2's single scalar-bulk mint. It is NOT
          the angular composite: ``SNProblem.bulk_space`` and
          ``SNProblem.full_field_space`` are different spaces with different
          jobs.

        **The energy arm** reads only materials REACHABLE from ``mat_map``
        (the leak principle: the mint consults exactly its defining data —
        a declaration may carry SPECTATOR materials no cell references
        (``Materials ⊋ reachable``), and a spectator with
        ``eg=None`` must not flip the axis identity of a problem it does
        not touch). The reachable set then goes through the ONE energy-arm
        rule, :func:`~orpheus.data.materials.energy_axis_of` (hoisted at
        CS4a K1, re-homed to data at layer_dag.md P2, so the mixture-minted
        homogeneous space and this property cannot spell the rule twice). Deterministic per
        carrier; deliberately NO new construction-time refusal — grid
        coherence across materials is a per-data-kind consistency
        concern (the data-layer overhaul, charter R22), and the mint's
        synthetic fallback is the shipped law.

        Cached: every consumer of one carrier reads the SAME instance
        (and equal carriers mint ``==`` spaces through the derived name).
        """
        energy = energy_axis_of(self.present_materials.values())
        if len(self.spatial_shape) == 1:
            # The carrier's volume measure generates the spatial axis
            # (CS5, user ruling: "the mesh is able to generate a Discrete
            # Measure of space"). ``self.volume_measure`` is the ONE
            # documented data path — nodes = cell centres, weights = THIS
            # carrier's ``volumes`` (delegated to the legacy mesh when
            # present, bit-identically) — so the minted axis has exactly
            # the structural content of the literal it replaced, plus its
            # generator.
            spatial = SpaceFactorAxis.of_measure(self.volume_measure, "spatial")
        else:
            # The measure-to-axis pairing exists at every rank (``Axis.of_measure``: the atoms tile the axis in C order), and
            # the multi-dimensional bulk arm has not been re-minted on it: the measure is FLAT (nodes ``(N, d)``, weights ``(N,)``)
            # while the axis is rank-d. This arm's axis stays on the counting set (contract G6b), and inverting that row must be deliberate.
            spatial = SpaceFactorAxis.on_finite_set("spatial", self.spatial_shape, DiagonalMetric(np.asarray(self.volumes)))
        return TensorSpace.of_axes(
            Factor(energy, FormlessVariance.MEASURE, Subquotient.whole(int(np.prod(energy.shape)))),
            Factor(spatial, Variance(Kind.MEASURE, VarianceChart.DENSITY), Subquotient.whole(int(np.prod(spatial.shape)))),
        )

    def integrate_per_group(self, density: np.ndarray) -> "Member":
        r"""Volume-integrate a per-group cell density into a per-group rate.

        .. math::

            R_g \;=\; \int_V d_g(\mathbf{r})\, dV \;=\; \sum_i V_i \, d[g, i]

        ``density`` is a principled ``(ng, *spatial_shape)`` field; the
        result is a member of the energy factor of the bulk space, ``(ng,)``.
        The integral IS the retraction along the spatial axis,
        :math:`R = m^{\mathsf T}\otimes\mathrm{id}` with :math:`m` the cell
        volumes, minted on the retraction's codomain, the energy factor.

        ⭐ **It is the INTEGRAL, deliberately not "the reaction rate".**
        :meth:`~orpheus.sn.solver.SNSolver.compute_group_production_rate`
        and its absorption sibling integrate a reaction-rate *density*
        :math:`\Sigma_x \phi` — they are the composition of a
        cross-section weighting with this.  Other consumers integrate a
        density with no cross section in it at all (the per-group balance
        defect of a residual field, #340 N6b).  Folding them onto one
        "reaction rate" name would be the [[lessons-L30]] error — same
        data, different operation.

        ⛔ Lives on :class:`MaterialMesh`, NOT on a solver, because it
        needs exactly the bulk space and the bulk space is
        the mesh's.  It shipped on ``SNSolver`` for one commit
        (`b0137171`) and moved here the same day: three of the five #340
        N6b call sites hold a mesh and no solver, and
        :class:`~orpheus.diffusion.augmented_mesh.DiffusionMesh` is the
        same base, so a solver-side home would have been a twin the
        moment a second method wanted it.
        """
        retraction = AxisRetractionOperator.of(self.bulk_space, "spatial")
        return retraction.codomain.member(retraction.apply(density))

    @property
    def volume_measure(self):
        r"""Cell-volume :class:`~orpheus.numerics.measure.DiscreteMeasure`.

        The natural integration measure :math:`\mu_V = \sum_i V_i\,\delta_{c_i}` for volume-integrated rates (keff production/absorption; the flux·volume weighting
        of homogenization): the mesh's own, atoms at the cell centres in C order, weights the stored cell volumes.
        """
        return self._structured.volume_measure

    @property
    def areas(self) -> np.ndarray:
        """Face areas at each radial edge, shape (nx+1,) (1-D meshes).

        Cartesian slab returns an array of ones; cylinder returns :math:`2\\pi r`; sphere returns :math:`4\\pi r^2` (the mesh's
        :attr:`~orpheus.mesh.structured.StructuredMesh.areas`).

        Raises
        ------
        AttributeError
            If the carrier is of two or more axes: the face areas of a product mesh are not built (the area of a face is read on a body of one axis).
        """
        if self.ndim == 2:
            raise AttributeError(
                "MaterialMesh.areas is not defined for 2-D meshes: the area of a face is read on a body of one axis "
                "(the face measures of a product mesh are not built)."
            )
        if self.ndim != 1:
            raise AttributeError(
                f"MaterialMesh.areas is not defined for the axis-native carrier of {self.ndim} axes: the area of a face is read on a body of one axis "
                "(the face measures of a product mesh are not built)."
            )
        return self._structured.areas

    @property
    def face_roles(self) -> "Mapping[Face, FaceRole]":
        r"""The role of every boundary face, keyed by face name, inner face first: a deck or an ``int`` tag.

        The carrier's face inventory for :func:`~orpheus.transport.boundary_conditions.bind`
        (:class:`~orpheus.transport.boundary_conditions.BoundaryCarrier`): the roles of the mesh's domain, the inner tag of a hollow radial body included (#511: it carries
        no trace).
        """
        return self._structured.domain.roles

    @property
    def symmetry(self) -> "Symmetries":
        r"""The colouring symmetry of this carrier: the group of the geometry's regions and end roles, read from the cell edges.

        A body of one axis passes its cell edges and the cell materials, raw, to :func:`~orpheus.geometry.colouring.colouring_symmetry`, which merges adjacent cells of one
        material itself; that merge is why a mesh and the geometry it refines give one group whatever the cell partition. A radial body gets the radial identity (a curved chart
        has no mirror in the group). A mesh of two or more axes has no computed group.

        SCOPE-BOUNDARY[guard] machinery: the wallpaper-group search over a cell's isometries (a computed group for a multi-axis carrier).
        ruling: the specification ``wave2_boundary_carve.md`` section 2.2, approved by the user 2026-10-23 (the answer is typed pessimistic).
        revisit: #658, the 2-D colouring group.
        """
        if self.ndim != 1:
            return UncomputedSymmetries(type(self).__name__)
        edges = np.asarray(self._structured.edges_along(0), dtype=float)
        roles = tuple(self.face_roles.values())
        return colouring_symmetry(
            self.coord, (float(edges[0]), float(edges[-1])), edges.tolist(), [int(i) for i in np.asarray(self.mat_map).ravel()], roles[0], roles[-1],
        )

    def face_site(self, face: "Face") -> FaceSite:
        r"""Where ``face`` sits: the face, this carrier's orbit space and its box (the admission tables' site key).

        Computable from the carrier alone, before any method space exists, so the site-level admission of a face with no trace slot
        (a hollow body's inner face) needs nothing the method has not built yet.
        """
        return FaceSite(face, self.orbit_space, self._structured.domain.box)

    @property
    def face_labels(self) -> "tuple[Face, ...]":
        r"""Canonical boundary-face inventory: the faces that carry a trace (:func:`~orpheus.transport.mesh.material_mesh.trace_face_labels`).

        Cartesian 1-D returns 2 labels; spherical / cylindrical 1-D returns 1 label (the pole is NOT a face); 2-D Cartesian returns 4 labels; 3-D Cartesian 6.
        The iteration order is the canonical concatenation order for :meth:`AngularFlux.to_flat` (C3) and the canonical iteration order for
        :attr:`AngularBoundaryFlux.face_buffers` (C4).
        """
        return trace_face_labels(self._structured)

    def face_shape(self, face: "Face") -> tuple[int, ...]:
        r"""Spatial shape of the boundary face ``face``.

        The face lies in the codimension-1 hyperplane spanned by the axes other than ``face.axis``; its shape is the per-axis cell count of those axes in axis-index order.
        """
        return tuple(n for a, n in enumerate(self._structured.shape) if a != face.axis)

    @property
    def ndim(self) -> int:
        """Number of spatial dimensions."""
        return self._structured.ndim

    @property
    def orbit_space(self) -> "FlatQuotient":
        r"""The orbit space the mesh's faces are points of: the quotient of the mesh's domain. Its section is the frame of every face
        (:meth:`~orpheus.geometry.spatial_group.Section.normal`), which the trace reads through :attr:`FaceSpec.space <orpheus.numerics.trace.FaceSpec.space>`.
        """
        return self._structured.domain.quotient

    @property
    def spatial_shape(self) -> tuple[int, ...]:
        r"""Per-axis cell counts ``(n_0, n_1, ...)``.

        The canonical dim-agnostic shape descriptor.  Every dim-agnostic
        shape reader (typed-field factories, pack convention, sweep DAG)
        reads from here. ``self.nx`` is sugar for ``spatial_shape[0]``.
        """
        return self._structured.shape

    # ── Macroscopic XS field ──────────────────────────────────────────

