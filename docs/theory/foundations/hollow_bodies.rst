.. _hollow-inner-law:

=================================================================
Hollow bodies, and the roles each method reads (#511, #513, #514)
=================================================================

A hollow cylinder or sphere (:math:`r_0 > 0`) is a legal geometry:
it declares two roles, two tags and never decks (the quotient of a radial
chart is trivial), and a ``Mesher`` builds a mesh whose first edge
is :math:`r_0` and whose role on the face ``xmin`` is the inner
role. The same routing puts a slab's left role on the face ``xmin``.

The geometry never interprets a role, so what happens to the condition
bound to the first face is each method's. **No method in the tree today
reads every face a geometry can declare**: S\ :sub:`N` and diffusion
have no inner-surface trace on a curvilinear axis, collision probability
(CP) reads the outer face and a mirror at a slab's left face, Monte
Carlo (MC) applies one periodic wrap to every face of its unit cell, and
the method of characteristics (MoC) reads any mesh as a solid pin cell.
Before P1 step 2 each dropped what it did not read, silently; since step
2, each **refuses a declaration it would drop, at its own door**. Since
the wave-2 carve (2026-10-24) the refusal of a *wall* is the method's
realizer table's: one table per method answers admission and realization
together (``SN_REALIZERS``, ``DIFFUSION_REALIZERS``, ``CP_REALIZERS``,
``MOC_REALIZERS``, ``MC_REALIZERS``), so a refused wall is a
``BoundaryRefused`` (a ``ValueError`` carrying the face, the method and
the ``Refused`` admission, whose axis and issue are data), raised when
the method-mesh binds and realizes its faces
(:ref:`bc-architecture-of-record`). What stays a guard on the mesh
itself, a ``NotImplementedError``, is the body the method cannot read at
all: MoC's non-cylinder and MC's hollow cylinder, read before any role
is. Every such refusal is a **declared scope boundary**
(``SCOPE-BOUNDARY[guard]`` in the code, or a ``Refused`` row naming the
issue that tracks the missing machinery): the edge of what the method
computes, not a defect in the declaration.

.. list-table:: What each method reads, and what it refuses
   :header-rows: 1
   :widths: 14 30 30 26

   * - Method
     - Faces it reads
     - Refused
     - Where, issue
   * - S\ :sub:`N`, diffusion
     - slab: left and right; solid cylinder or sphere: the outer face;
       hollow: the outer face, and the inner tag only at the unit
       specular wall (the cavity the closure computes)
     - a hollow cylinder or sphere whose inner tag is bound to any other
       condition: ``Refused(PLUMBING, #511)`` at ``xmin``
     - ``hollow_inner_refusal`` (``orpheus/transport/boundary_conditions/admission.py``),
       called by both realizer tables, #511
   * - CP
     - the outer face; on a slab the left face is always a mirror (the
       kernel's image term), which a ``MirrorDeck`` on it declares
     - a slab whose left face is not a ``MirrorDeck`` (a tag, whatever
       is bound to it, included); any inner tag on a hollow cylinder or
       sphere: ``Refused(PLUMBING, #513)``
     - ``_dropped_face`` (``orpheus/cp/solver.py``, the migrated guard
       ``_refuse_a_law_cp_drops``), #513
   * - MoC
     - the outer face of a solid cylinder, read as the Wigner–Seitz
       cylinder of a square pin cell
     - any mesh that is not a solid cylinder: a slab, a sphere, a hollow
       cylinder (``NotImplementedError``)
     - ``_refuse_a_mesh_moc_misreads`` (``orpheus/moc/geometry.py``),
       #514
   * - MC
     - the translation deck, applied to every face of the unit cell: a
       slab with a ``TranslationDeck`` on both faces
     - a hollow cylinder (``NotImplementedError``); any other wall on a
       slab, ``Refused(PLUMBING, #654)`` (a zero-flux wall,
       ``Refused(STATE_CONE)``); white and vacuum on a cylinder,
       ``Refused(PLUMBING, #654)``; a specular wall on a cylinder,
       ``Refused(TOPOLOGY, #547)`` (MC samples a periodic equal-area
       square cell, not the declared cylinder)
     - ``_refuse_a_mesh_mc_misreads`` (``orpheus/mc/solver.py``), #513,
       and ``MC_REALIZERS``, #654, #547

Every refusal reads declared roles only: a
:class:`~orpheus.mesh.structured.Mesh1D` refuses ``None`` as a face role,
as the geometry does, so a mesh built directly from edges declares its
roles too. Until P1 step 3b an undeclared law was admitted by every
guard.

**S**\ :sub:`N` **and diffusion (#511).** Both build their spatial axis
through ``axes_from_legacy_mesh``, and the curvilinear axis it builds,
:class:`~orpheus.mesh.axis.RadialAxisMesh`, has one trace slot, the outer
surface: it has no inner-surface trace. The axis carries the declared
inner tag as ``role_inner``, which it holds and its trace inventory does
not list (required exactly when the axis is hollow), and the adapter
synthesizes no cavity. `[M]` 2026-09-25 (the P1 specification's probe
``hollow_inner_law.py``): before the guard, on a cylinder and a sphere
with :math:`r_0 = 0.5`, an inner ``vacuum`` law and an inner
``reflective`` law gave bit-identical S\ :sub:`N` fluxes, while the slab
control, whose left law has a slot, moved. `[M]` 2026-10-23 (the S3
build's probe, recorded in the docstring of
``tests/gates/diffusion/test_diffusion_hollow_inner_law.py``): ``solve_diffusion_1d`` on
a hollow sphere and cylinder, 8 cells on :math:`[0.5, 2.0]`, gave a
bit-identical :math:`k` for an inner ``vacuum()``, ``specular(1.0)`` and
``white(0.5)``, 3 of 3 conditions on 2 of 2 coordinate systems: the
stencil assembles its boundary closures from the trace inventory, which
omits the inner face, so that face's flow slot stays zero (zero net
current) whatever is declared. So both methods compute a reflective
cavity at the inner face, and the tables admit exactly that: at the inner
site a unit specular wall is ``Realized`` and every other condition
(vacuum, white, a partial specular wall, a source) is
``Refused(PLUMBING, #511)``, one definition,
``hollow_inner_refusal``, called by both tables with the method's
reason. The admission stays per table because the reason is per method.
The refusal retires when the radial axis gains an inner-surface trace,
which is the curvilinear S\ :sub:`N` build the user has deferred.

**The admitted inner wall is a void cavity, verified as if derived.**
Admitting the unit specular wall (``WallCondition.specular(1.0)``)
is correct only if what the methods compute
for it is a physical answer, and it is: in one-dimensional cylindrical
or spherical symmetry, a ray that enters a void core crosses it along
a chord and leaves at the same impact parameter with its radial
direction cosine reversed, which is exactly specular reflection at
:math:`r_0`. So a hollow body whose inner tag is bound to the unit
specular wall must equal a **solid** body whose core :math:`[0, r_0]` is
empty. The gate
``test_a_reflective_inner_law_is_a_void_cavity`` makes the core a pure
absorber of total cross section :math:`\varepsilon` (no source in the
core), measures the maximum relative gap between the two bodies' shell
scalar fluxes at :math:`\varepsilon = 10^{-6}` and :math:`10^{-4}`, and
extrapolates it linearly to :math:`\varepsilon = 0`. `[M]` 2026-10-24
(a script importing the gate's own helpers, from a worktree at the carve
tip, re-measured; the first measurement, 2026-09-29, gave the same
digits), the gate's own fixture (a 2-group material on the shell
:math:`[0.5, 2.0]` meshed 8 cells, the core 4 cells, vacuum outer wall;
Gauss–Legendre 8 on the sphere, ``folded_product(n_mu=4, n_phi=8)`` on
the cylinder):

.. list-table:: Hollow reflective body against a solid body with an absorbing core
   :header-rows: 1
   :widths: 16 18 18 22 26

   * - Geometry
     - gap / ε at ε = 1e-6
     - gap / ε at ε = 1e-4
     - gap extrapolated to ε = 0
     - control: black core, σ = 50
   * - sphere
     - 0.3263
     - 0.3263
     - :math:`2.0\times10^{-11}`
     - 0.36
   * - cylinder
     - 0.9983
     - 0.9982
     - :math:`1.4\times10^{-10}`
     - 0.55

The gap is linear in :math:`\varepsilon` (its ratio to
:math:`\varepsilon` is constant to three digits across two decades, four
on the sphere) and
extrapolates to zero at round-off, so the discrete void-cavity answer
is the hollow reflective answer; a black core, which is not a void,
differs at :math:`O(1)`. The gate asserts the growth (the larger gap
exceeds ten times the smaller), the intercept (below :math:`10^{-3}`
of the larger gap) and the control (above 0.1). The gate's docstring
records the same linearity on the sphere under Gauss–Legendre 8 and 16
and core meshes of 2 and 8 cells.

**CP (#513).** CP reads only the outer face, the outer cell surface.
On a slab its kernel computes a mirror at the left face whatever is
declared there. The slab's reduced collision probabilities carry, beside
the direct path between cells :math:`i` and :math:`j`, a reflected path
through the plane :math:`x = r_0`, whose optical length is the sum of
the two cells' optical distances from that plane (the reflected path
:eq:`dc-slab` of the slab :math:`E_3` kernel,
:doc:`/theory/methods/collision_probability`; ``gap_c = bnd_pos[i] +
bnd_pos[j]`` in ``CPMesh._compute_slab_rcp``). So the slab CP
computes is half of a slab symmetric about its left face, and a declared
left role has no slot to enter. `[M]` 2026-09-25 (the specification's
probe ``cp_slab_left_law.py``): a white, a vacuum and an undeclared left
law gave the same :math:`k = 1.8749980808246423` to all sixteen digits.
`[M]` 2026-09-30 (Census A's probe ``probe_cp_left.py``, re-measured on
the fixed tree): a one-group fuel | moderator slab on :math:`[0, 2]`
(the fuel 0.5 thick, 40 equal cells in each material; S\ :sub:`N` with Gauss–Legendre
:math:`S_{32}`), white on the right face; "flipped" puts the moderator
on the left:

.. list-table:: Which condition CP computes at a slab's left face
   :header-rows: 1
   :widths: 40 20 20

   * - Solve
     - fuel on the left
     - flipped
   * - CP, left face a mirror (bit-identical to the ``white`` left
       law CP was given before 2026-09-30)
     - 1.215476
     - 1.212883
   * - S\ :sub:`N`, reflective left, white right
     - 1.215494
     - 1.212884
   * - S\ :sub:`N`, white on both faces
     - 1.212537
     - 1.212537

CP agrees with the S\ :sub:`N` mirror to :math:`1.5\times10^{-5}` and
:math:`8\times10^{-7}` relative, and differs from the white left face by
:math:`2.4\times10^{-3}` and :math:`2.9\times10^{-4}`; and CP's value
changes when the slab is flipped, which a white left face, symmetric
under the flip, would not do. A ``MirrorDeck`` on the left face is
therefore the only declaration that means what CP computes, and it is
the one admitted; a tag on the left face, whatever condition is bound to
it (one equal to the right face's included), is refused with
``Refused(PLUMBING, #513)`` at ``xmin``. On a hollow cylinder or sphere
what CP realises at the inner surface is not established, so no inner
tag is admitted: CP does not call ``hollow_inner_refusal``, which is the
refusal of the methods whose trace omits the inner face, and has its own
inner-surface geometry.

.. dropdown:: What was admitted first, and why it was wrong
   :color: muted

   From P1 step 2 (2026-09-29) until 2026-09-30 the guard admitted a
   left law EQUAL to the right one, on the reading that equal laws are
   what CP computes, and this page recorded the left face's law as
   open, verbatim: "a fuel | moderator slab with both faces white and
   its mirror image give :math:`k` differing by :math:`5.0\times10^{-5}`
   relative, and neither equals the mirrored double slab, so the left
   face is neither the right law nor a mirror" (probe ``cp_mirror.py``).
   The inference does
   not follow. Under the mirror reading the two orientations are two
   different bodies (a mirror, then fuel, moderator and a white face;
   a mirror, then moderator, fuel and a white face), so their
   eigenvalues must differ; and a doubled slab solved by CP is itself
   mirrored at its own left face, so it is a third body, not the
   reference the comparison needed. The table above compares CP with
   S\ :sub:`N` solved under each candidate left law instead, and CP
   matches the mirror. The equal-law guard was therefore admitting a declaration
   CP replaced: a white left law was solved as a mirror (Census A, row
   G1; the guard and this page corrected 2026-09-30).

**MoC (#514).** ``MOCMesh`` reads a one-axis cylindrical
:class:`~orpheus.mesh.structured.StructuredMesh` as the Wigner–Seitz cylinder of a square pin cell: region 0 is a disk
and the pitch is ``edges[-1] * sqrt(pi)``. `[M]` 2026-09-25 (the probe
``partial_law_readers.py``): a Cartesian mesh with the cylinder's edges
gave exactly the cylinder's :math:`k`, and a hollow cylinder with
:math:`r_0 = 0.1` was realised inconsistently (the region areas read
``edges[0]`` while the tracks treat region 0 as a disk). The refusal is
on the mesh, before any role is read, and it retires with a 2-D
geometry value for MoC to read.

**MC (#513).** ``MCMesh`` applies the periodic wrap to every face of its
unit cell, so ``MC_REALIZERS`` realizes the translation deck and nothing
else: a slab admits a ``TranslationDeck`` on both faces, and any other
wall is a ``BoundaryRefused`` (``Refused(PLUMBING, #654)``, the retired
string registry having held ``periodic`` only; a specular wall on a
cylinder is ``Refused(TOPOLOGY, #547)``). A periodic right face beside a
vacuum left face, which the pre-carve MC constructed and ran as periodic
(`[M]` 2026-09-25, the probe ``partial_law_readers.py``: a slab with a
``vacuum`` left law and a ``periodic`` right law), cannot be declared
now: a lone translation face has no partner, and the geometry refuses it
with ``DeckError`` before MC sees it. A hollow cylinder is refused by the
guard: MC's material lookup clamps a radius below the first edge to
region 0, so the cavity would be filled with the innermost material
(`[M]` 2026-09-29, qa: breakpoints ``(0.5, 1.0, 2.0)`` returned material
7 at :math:`r = 0`).

The gates are ``tests/gates/sn/architecture/test_sn_hollow_inner_law.py`` (the
S\ :sub:`N` refusal of an inner vacuum, a white wall of weight 0.5 and
a specular wall of weight 0.5 on a cylinder and a sphere; the
direct-mesh route; and the void-cavity witness above),
``tests/gates/diffusion/test_diffusion_hollow_inner_law.py`` (diffusion's refusal, with its positive control
``test_diffusion_admits_the_unit_specular_cavity_at_the_inner_site``),
``tests/gates/mesh/test_hollow_inner_law.py``
(``test_an_undeclared_inner_law_is_the_reflective_one``, which until P1
step 3b recorded that an undeclared inner law and a declared reflective
one gave the same S\ :sub:`N` flux bit for bit, and now asserts that
``None`` is refused as a role, which leaves the inner tag bound to
``WallCondition.specular(1.0)`` as the one spelling of the cavity),
``tests/gates/mesh/test_radial_inner_role.py``
(the geometry and the mesher carry the inner tag; the axis carries it as
``role_inner`` and its trace inventory does not list it; the round trip
through the adapter keeps it and the adapter synthesizes no cavity; the
inner role is required exactly when the axis is hollow; no radial face is
a deck), ``tests/gates/cp/test_cp_dropped_laws_are_refused.py`` (a
slab whose left face is not a mirror refused under four conditions, an
equal white pair included, and a mirror on the left built under a white
and a vacuum right condition, a hollow cylinder and sphere with an inner
condition refused), ``tests/gates/moc/test_moc_dropped_laws_are_refused.py``
(a slab and a hollow cylinder refused, the solid pin cell and the default
mesh built), ``tests/gates/mc/test_mc_dropped_laws_are_refused.py`` (a
slab whose faces are a vacuum wall or two mirrors refused, a translation
pair built, a hollow cylinder refused). A lone translation face is a
``DeckError``, the geometry's pairing rule, pinned by
``tests/gates/geometry/test_face_roles.py::TestACurvedFaceCarriesNoDeck::test_the_slab_admits_both_decks_and_closes_the_pairing`` (a mesh copy of that row, under
``tests/gates/mesh/test_dropped_laws_are_refused.py``, was deleted as its
duplicate on 2026-10-26: making ``check_pairings_close`` a no-op reddens
both).


