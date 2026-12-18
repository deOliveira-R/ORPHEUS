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

from functools import cached_property, reduce
from typing import TYPE_CHECKING

from collections.abc import Mapping

import numpy as np

from orpheus.data.materials import Materials, energy_axis_of
from orpheus.mesh import Mesh1D, Mesh2D
# The SPACE-FACTOR axis vocabulary (campaign 1, CS1) — aliased because this
# module's own ``Axis1D``/``self.axes`` are GEOMETRIC axes (a different
# concept; the naming coordination is the Q3 rename issue).
from orpheus.geometry.manifold import FlatQuotient, RealSpace
from orpheus.numerics.axis import Axis as SpaceFactorAxis
from orpheus.numerics.metric import DiagonalMetric
from orpheus.numerics.factor import Factor, FormlessVariance, Kind, Subquotient, Variance
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.axis_marginal import AxisRetractionOperator
from orpheus.numerics.space import TensorSpace
from orpheus.mesh import (
    RadialAxisMesh,
    Axis1D,
    AxisMesh,
    axes_from_legacy_mesh,
    coord_system as _axis_coord_system,
    spatial_shape as _axis_spatial_shape,
)
from orpheus.geometry.colouring import UncomputedSymmetries, colouring_symmetry
from orpheus.mesh.axis import box_of_axes, roles_of_axes
from orpheus.transport.boundary_conditions.admission import FaceSite
from orpheus.transport.mesh.material_xs_field import MaterialXSField
from orpheus.geometry.domain import orbit_space_of
from orpheus.geometry.face import Face

if TYPE_CHECKING:
    from orpheus.data.macro_xs.mixture import Mixture
    from orpheus.geometry import CoordSystem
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


def _axis_key(ax) -> tuple:
    """One axis's content: its type, edges, face ROLES (a deck's content or an ``int`` tag), labels and chart."""
    edges = np.ascontiguousarray(ax.edges)
    if isinstance(ax, RadialAxisMesh):
        return ("RadialAxisMesh", edges.tobytes(), ax.coord, ax.role_outer, ax.role_inner, ax.label_outer)
    return (
        type(ax).__qualname__, edges.tobytes(),
        ax.role_low, ax.role_high, ax.label_low, ax.label_high,
    )


class MaterialMesh:  # concept: mesh | role: weld | kind: set | welded: mesh, regions, xsfield, digest, hub
    r"""Method-agnostic mesh + materials carrier.

    Axis-primary (C5.1, #225): the canonical spatial representation is
    :attr:`axes` — a tuple of :class:`~orpheus.mesh.axis.Axis1D`
    — from which all shape metadata derives.  Constructed either from a
    legacy :class:`~orpheus.mesh.structured.Mesh1D` /
    :class:`~orpheus.mesh.structured.Mesh2D` (converted to axes once at the
    inbound boundary; the legacy object is retained as :attr:`mesh` for
    the consumers still reading through it) or axis-natively via
    :meth:`from_axes`.

    Parameters
    ----------
    mesh : Mesh1D or Mesh2D
        Base geometry.  Its material assignment (``mat_ids`` on
        :class:`Mesh1D`, ``mat_map`` on :class:`Mesh2D`) keys into
        ``materials``.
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
    mesh : Mesh1D or Mesh2D or None
        Inbound provenance / legacy adapter (``None`` for axis-native
        d≥3 meshes).
    axes : tuple of Axis1D
        Canonical spatial representation.
    materials : Materials
        The stage-1 declaration (parsed at construction; single source
        of truth — its mapping surface serves every dict-shaped read).
    mat_map : np.ndarray
        Material-id assignment, shape :attr:`spatial_shape`.
    ng : int
        Number of energy groups, derived from materials and validated
        for consistency.
    """

    def __init__(
        self,
        mesh: Mesh1D | Mesh2D,
        materials: "Materials | Mapping[int, Mixture]",
        sigma_t_cell: np.ndarray | None = None,
    ) -> None:
        # Legacy inbound surface (C5.1 axis-primary inversion, #225):
        # convert the Mesh1D / Mesh2D declaration to the canonical axis
        # tuple ONCE at the boundary, extract the material assignment the
        # axes cannot carry (``mat_ids`` on Mesh1D, ``mat_map`` on
        # Mesh2D), and run the same data-construction body as
        # :meth:`from_axes`.
        self._init_data(
            axes=axes_from_legacy_mesh(mesh),
            mesh=mesh,
            mat_map=mesh.mat_ids if isinstance(mesh, Mesh1D) else mesh.mat_map,
            materials=materials,
            sigma_t_cell=sigma_t_cell,
        )

    def _init_data(
        self,
        *,
        axes: tuple[Axis1D, ...],
        mesh: Mesh1D | Mesh2D | None,
        mat_map: np.ndarray | None,
        materials: "Materials | Mapping[int, Mixture]",
        sigma_t_cell: np.ndarray | None = None,
    ) -> None:
        r"""The ONE data-construction body both surfaces funnel into.

        Subclasses (``SNProblem``) call this from their own ``_init_core``
        to populate the method-agnostic data block, then layer their
        behavior (quadrature, sweep stencil, boundary trace) on top.
        Every line here is bit-for-bit the data block formerly inlined
        in ``SNProblem._init_core`` (C5.1) — the split is a pure
        relocation, not a semantic change.
        """
        # ``materials`` is REQUIRED: a MaterialMesh without materials has
        # no ``ng`` and no XS field — an illegal state (coding-elegance
        # Pattern 4).  Parsed at THIS boundary into the stage-1
        # :class:`~orpheus.data.materials.Materials` declaration (un-weld
        # arc, R20/R21): a bare ``{id: Mixture}`` dict is admitted and
        # normalized once; downstream the type is ``Materials`` (its
        # mapping surface keeps every existing read working). The single
        # source of truth for the declaration lives here; every operator
        # reads materials + ``ng`` from the mesh, not from a parallel
        # argument.
        self.mesh = mesh
        self.materials: "Materials" = Materials.of(materials)
        # The axis tuple is the PRIMARY representation (C5.1): stored
        # verbatim — never round-tripped through a legacy mesh and
        # re-derived — it is the canonical dim-agnostic ground truth for
        # spatial_shape / coord / axis_widths.
        self.axes: tuple[Axis1D, ...] = tuple(axes)
        # ``np.diff(edges)`` is bitwise identical to the legacy spellings
        # it replaces (``Mesh1D.widths`` / ``Mesh2D.dx`` / ``Mesh2D.dy``).
        # ``axis_widths`` is THE single spelling of per-axis cell widths,
        # positional-by-axis.
        self.axis_widths: tuple[np.ndarray, ...] = tuple(
            np.diff(ax.edges) for ax in self.axes
        )
        # Material assignment: the one construction payload the axes do
        # not carry. ``None`` (axis-native default) → single material
        # with id 0; shape MUST match spatial_shape (parse, don't
        # validate downstream).
        if mat_map is None:
            mat_map = np.zeros(self.spatial_shape, dtype=int)
        else:
            mat_map = np.asarray(mat_map, dtype=int)
            if mat_map.shape != self.spatial_shape:
                raise ValueError(
                    f"MaterialMesh: mat_map shape {mat_map.shape} must "
                    f"match spatial_shape={self.spatial_shape}"
                )
        self.mat_map: np.ndarray = mat_map
        # Cell volumes / radial face areas stay dataclass-owned while the
        # adapter is present (preserves the Mesh1D curvilinear formulas +
        # the stored equal-volume cell measures bit-identically).
        # Axis-native (mesh-less, d≥3 — all-Cartesian by construction):
        # the cell volume is the tensor-product cell measure, the
        # iterated outer product of the per-axis widths. 2-D per-face
        # areas have a different shape and feed no matvec caller — None.
        if mesh is not None:
            self._volumes: np.ndarray = mesh.volumes
            # The type carries the dimensionality fact the old ``ndim == 1``
            # int-guard only implied: per-face areas exist on Mesh1D only.
            self._areas: np.ndarray | None = (
                mesh.areas if isinstance(mesh, Mesh1D) else None
            )
        else:
            self._volumes = reduce(np.multiply.outer, self.axis_widths)
            self._areas = None
        # ``nx`` = spatial_shape[0] sugar.
        self.nx: int = self.spatial_shape[0]
        # The whole-mesh coordinate system derives from the axes
        # (multi-axis tuples are all-Cartesian by construction).
        self.coord: "CoordSystem" = _axis_coord_system(self.axes)

        # ── Materials consistency validation (Issue #197 PR-TYPED-0) ──
        # Two checks at construction time:
        #   (1) every material id used in ``mat_map`` must have an entry
        #       in ``materials`` — otherwise downstream code would key
        #       into an undefined material.
        #   (2) all materials must agree on ``ng`` — one uniform group
        #       structure; heterogeneous ``ng`` is a homogenization-step
        #       concern that must precede method-mesh construction.
        # Both surface at construction, NOT lazily — the failure mode
        # (operators built on a bad mesh) is action-at-a-distance
        # otherwise.
        self._validate_materials()
        # The per-cell total cross section is a DATUM of the Problem
        # (consumers campaign step 2, O-5/O-6, 2026-09-13): derived from the
        # materials by default, REPLACED by :meth:`with_cross_sections` — one
        # field, always present (no ``None``-valued override a consumer could
        # branch on).  It enters :attr:`_identity_key` and NOT
        # :attr:`_contractibility_key`: a depletion step is another Problem
        # on the SAME phase space.  Layout: the principled ``(ng, *spatial)``
        # every per-cell view uses (#196 PR-INDEX-3).
        self.sigma_t_cell: np.ndarray = self._admit_sigma_t_cell(sigma_t_cell)
        # Trigger ``ng`` property's consistency check eagerly so
        # mismatched-ng materials raise at construction time.
        _ = self.ng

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
        covers a legacy-mesh-built hub; subclasses re-spell it through their
        own constructors (:meth:`SNProblem.with_cross_sections`).
        """
        if self.mesh is None:
            raise NotImplementedError(
                f"{type(self).__name__}.with_cross_sections needs the legacy "
                f"mesh surface or a subclass re-spelling."
            )
        return type(self)(self.mesh, self.materials, sigma_t_cell=sigma_t_cell)

    @cached_property
    def _contractibility_key(self) -> tuple:
        return (
            tuple(_axis_key(ax) for ax in self.axes),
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
        """Cell volumes, shape ``spatial_shape`` (rank ``ndim``)."""
        return self._volumes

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

        The natural integration measure :math:`\mu_V = \sum_i V_i\,
        \delta_{c_i}` for volume-integrated rates (keff
        production/absorption; the flux·volume weighting of
        homogenization).  Consumers read THIS property, not
        ``mesh.mesh.volume_measure`` — the legacy mesh adapter is a
        construction provenance detail, not a data path.

        Delegates to the legacy dataclass's measure while the adapter is
        present (bit-identity: same atoms, same construction — including
        the stored equal-volume cell measures and the curvilinear
        volume formulas the dataclass owns).  Axis-native
        (``self.mesh is None``, d≥3): the rank-d analogue — atoms are the
        cell-centre tuples ordered with ``np.meshgrid(..., indexing='ij')``
        (the same layout ``volumes.ravel()`` exposes), weights the
        flattened cell volumes.
        """
        if self.mesh is not None:
            return self.mesh.volume_measure
        from orpheus.numerics.measure import DiscreteMeasure
        centers = [0.5 * (ax.edges[:-1] + ax.edges[1:]) for ax in self.axes]
        grids = np.meshgrid(*centers, indexing="ij")
        nodes = np.stack([g.ravel() for g in grids], axis=-1)
        return DiscreteMeasure(
            nodes=nodes,
            weights=self.volumes.ravel(),
            support=RealSpace(self.ndim),
        )

    @property
    def areas(self) -> np.ndarray:
        """Face areas at each radial edge, shape (nx+1,) (1-D meshes).

        Sourced from :attr:`Mesh1D.areas`.  Cartesian slab returns an
        array of ones; cylinder returns :math:`2\\pi r`; sphere returns
        :math:`4\\pi r^2`.

        Raises
        ------
        AttributeError
            If the carrier holds no per-face areas — two DISTINCT arms,
            each naming its own case (S7 G7.2; pre-repair one message
            claimed "2-D meshes" for both, false on one): the 2-D legacy
            mesh (areas live on the ``Mesh2D``) and the d≥3 axis-native
            carrier (no legacy mesh at all). ``mesh is None`` has ONE
            meaning — the d≥3 axis-native carrier: every d≤2 constructor
            carries a mesh (``tests/gates/transport/test_material_mesh_admission.py``
            pins the theorem). Until the CS4c coda a third arm served the
            mesh-less infinite-medium 1-cell carrier that shared the
            sentinel (S7 G7.3 discriminated the two by ``ndim``); that
            carrier retired with its factory, 2026-09-08.
        """
        if self._areas is None:
            if self.mesh is None:
                raise AttributeError(
                    f"MaterialMesh.areas: the {self.ndim}-D axis-native "
                    "carrier holds no per-face areas (radial face areas "
                    "are a Mesh1D curvilinear concept; no matvec "
                    "consumes Cartesian face areas today)."
                )
            raise AttributeError(
                "MaterialMesh.areas is not defined for 2-D meshes; "
                "face-area data lives in the underlying Mesh2D directly."
            )
        return self._areas

    @property
    def face_roles(self) -> "Mapping[Face, FaceRole]":
        r"""The role of every boundary face, keyed by face name, inner face first: a deck or an ``int`` tag.

        The carrier's face inventory for :func:`~orpheus.transport.boundary_conditions.bind`
        (:class:`~orpheus.transport.boundary_conditions.BoundaryCarrier`). It is ``roles_of_axes(self.axes)``, the ONE reader of the
        axes' roles (public since slice S1; there is no second reader): :func:`~orpheus.mesh.axis.face_labels` names the faces that
        carry a trace, and this adds the one role a trace inventory omits, the inner tag of a hollow radial axis (#511).
        """
        return roles_of_axes(self.axes)

    @property
    def symmetry(self) -> "Symmetries":
        r"""The colouring symmetry of this carrier: the group of the geometry's regions and end roles, read from the cell edges.

        One :class:`~orpheus.mesh.axis.AxisMesh` (Cartesian) passes its cell edges and the ``mat_map`` values, raw, to
        :func:`~orpheus.geometry.colouring.colouring_symmetry`, which merges adjacent cells of one material itself; that merge is why
        a mesh and the geometry it refines give one group whatever the cell partition. A :class:`~orpheus.mesh.axis.RadialAxisMesh`
        passes the same data and gets the radial identity (a curved chart has no mirror in the group). A tuple of two or more axes
        has no computed group.

        SCOPE-BOUNDARY[guard] machinery: the wallpaper-group search over a cell's isometries (a computed group for a multi-axis carrier).
        ruling: the specification ``wave2_boundary_carve.md`` section 2.2, approved by the user 2026-10-23 (the answer is typed pessimistic).
        revisit: #658, the 2-D colouring group.
        """
        if len(self.axes) != 1:
            return UncomputedSymmetries(type(self).__name__)
        edges = np.asarray(self.axes[0].edges, dtype=float)
        roles = tuple(self.face_roles.values())
        return colouring_symmetry(
            self.coord, (float(edges[0]), float(edges[-1])), edges.tolist(), [int(i) for i in np.asarray(self.mat_map).ravel()], roles[0], roles[-1],
        )

    def face_site(self, face: "Face") -> FaceSite:
        r"""Where ``face`` sits: the face, this carrier's orbit space and its box (the admission tables' site key).

        Computable from the carrier alone, before any method space exists, so the site-level admission of a face with no trace slot
        (a hollow body's inner face) needs nothing the method has not built yet.
        """
        return FaceSite(face, self.orbit_space, box_of_axes(self.axes))

    @property
    def ndim(self) -> int:
        """Number of spatial dimensions; equals ``len(self.axes)``."""
        return len(self.axes)

    @functools.cached_property
    def orbit_space(self) -> "FlatQuotient":
        r"""The orbit space the mesh's faces are points of: :math:`\mathbb{R}^3` modulo the group of :attr:`coord` in :attr:`ndim`
        dimensions (:func:`~orpheus.geometry.domain.orbit_space_of`, the one place that quotient is formed). Its section is the frame of every face
        (:meth:`~orpheus.geometry.spatial_group.Section.normal`), which the trace reads through
        :attr:`FaceSpec.space <orpheus.numerics.trace.FaceSpec.space>`.

        SCOPE-BOUNDARY[face-adapter] the orbit space is derived here from the coordinate word and the dimension, once per mesh.
        machinery: the carrier posed on a :class:`~orpheus.geometry.domain.Domain`, whose quotient it then reads
        ruling: the orchestrator, 2026-12-18 (``.claude/plans/ontology_w6_spec.md`` section 6.9), on the condition that no row of the done-when script of the specification rises; ``orbit_space_of`` is the one door from a coordinate word and a dimension to an orbit space
        revisit: when the meshes are posed on a domain
        """
        return orbit_space_of(self.coord, self.ndim)

    @property
    def spatial_shape(self) -> tuple[int, ...]:
        r"""Per-axis cell counts ``(n_0, n_1, ...)``.

        The canonical dim-agnostic shape descriptor.  Every dim-agnostic
        shape reader (typed-field factories, pack convention, sweep DAG)
        reads from here. ``self.nx`` is sugar for ``spatial_shape[0]``.
        """
        return _axis_spatial_shape(self.axes)

    # ── Macroscopic XS field ──────────────────────────────────────────

