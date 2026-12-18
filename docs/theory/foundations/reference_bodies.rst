.. _reference-bodies:

=====================================================================
Reference generators read one of four body shapes, and its face roles
=====================================================================

Three continuous reference generators take a geometry directly:
``Spectrum`` (singular eigenfunctions, :doc:`/theory/references/singular_eigenfunction`),
``MomentSpace`` (F\ :sub:`N`, :doc:`/theory/references/fn_method`)
and ``BasisSpace`` (Galerkin spectral, :doc:`/theory/references/galerkin_spectral`).
A fourth, ``Billiard`` (the trajectory resolvent,
:ref:`characteristic-origins-history-family`), read the same
classification until P1 step (e2) of the characteristic reference
campaign (2026-10-10) deleted it with its family; its successor, the
characteristic reference (:doc:`/theory/references/characteristic`),
does not read this classification (the paragraph after the list of
shapes below). Each of the three wraps a set of
solver functions, and each solver function solves a few body shapes:
the shapes the reference literature states its benchmarks on. A
:class:`~orpheus.geometry.domain.Domain` of one axis can
describe more than any one generator solves, in its body and in its
face roles, so a generator has to read which shape it was handed
under which roles, route what it serves to the right solver, and refuse
the rest with a stated scope. Read naively, a
geometry of several materials would be solved as its first material
alone, and a hollow cylinder or sphere, whose width :math:`r_R - r_0` is
a shell thickness, as a solid of the wrong radius, both without an
error.

**Why four shapes, and why these.** The benchmark specification the
reference generators are measured against is Sood, Forster and
Parsons :cite:`SoodForsterParsons2003`, the edition the corpus cites;
the 1999 report :cite:`SoodLA13511_1999` numbers the same problems the
same way (:ref:`sood-registry-editions`). It
specifies 75 problems, and 20 of them are multi-media: symmetric
three-region slabs (problems 4, 25, 26), a slab reflected on one side
only (3), reflected cylinders (9, 10, 27, 28), reflected spheres (16,
18, 20), a four-region Fe / U / Fe / Na slab (30), two-group reflected
slabs (58 to 61) and infinite slab lattice cells (63 to 66). `[M]`
2026-09-29, the explorer's census of the report, recorded in #536 with
the table number of each problem; the registry
(:doc:`/theory/references/sood_registry`) holds 0 of the 20. The four
shapes are the distinctions the solvers under these generators draw
over that population:

* a **homogeneous body**, which every family solves;
* a **hollow body of one material**, which the trajectory resolvent
  solved (``solve_greens_function_hollow_sphere`` and
  ``solve_greens_function_annulus``, retired) and none of the three
  generators solves;
* a **symmetric reflected slab**, which the F\ :sub:`N` reflected-slab
  solver of Neshat and Maiorino (1980) solves in one group
  (:func:`~orpheus.derivations.continuous.fn_method.slab.reflected.solve_fn_slab_reflected_critical`,
  :ref:`the F_N page's reflected-slab section <fn-method-reflected-slab>`);
  Sood's problems 4, 25 and 26 have this shape;
* a **layered body**, everything else: the reflected cylinders and
  spheres, which the trajectory resolvent's multi-region solvers
  solved when the body was solid, and the one-sided and four-region
  slabs (problems 3 and 30), which no generator under this
  classification solves.

The characteristic reference, which replaced the trajectory resolvent,
poses all four shapes and the layered slabs without reading the
classification: a body is its breakpoints and region map, and a wall is
read from its law (:ref:`characteristic-walls`), with its own refusals
(:ref:`characteristic-walls-refusals`). The classification therefore
describes what the three generators above solve, not what the tree
solves.

The reflected slab is a shape of its own, rather than a layered slab
with a predicate beside it, because it is the one layered slab a
solver takes: its input is exactly one core, one reflector material and
one reflector thickness. The discriminating neighbours are problems 3
and 30, which hold two materials in a slab and are not this shape.

The classification
------------------

:func:`~orpheus.derivations.common.reference_body.reference_body` is
the one place a geometry is read as a body. It is **total**: every
geometry is exactly one ``ReferenceBody`` (the union of the four
shape classes below), and it raises for none. First, adjacent intervals of one material are
merged into one material **run**, because an interior breakpoint
between two intervals of the same material is not a material
interface (a sphere of intervals ``(0, 1)`` and ``(1, 2.5)`` of one
material is one body of radius 2.5). Then, with :math:`n` the number
of runs:

.. list-table::
   :header-rows: 1
   :widths: 24 40 36

   * - Shape
     - The geometry
     - Fields
   * - :class:`~orpheus.derivations.common.reference_body.HomogeneousBody`
     - :math:`n = 1`; a slab, or a solid cylinder or sphere
       (:math:`r_0 = 0`)
     - ``coord``, ``extent_cm`` (the full slab width, or the radius),
       ``mat_id``
   * - :class:`~orpheus.derivations.common.reference_body.HollowBody`
     - :math:`n = 1`; a hollow cylinder (an annulus) or a hollow
       sphere (:math:`r_0 > 0`)
     - ``coord``, ``inner_radius_cm``, ``outer_radius_cm``, ``mat_id``
   * - :class:`~orpheus.derivations.common.reference_body.ReflectedSlab`
     - a slab with :math:`n = 3` whose outer runs share one material
       and one width
     - ``core_width_cm``, ``reflector_width_cm``, ``core_mat_id``,
       ``reflector_mat_id``; ``coord`` is Cartesian
   * - :class:`~orpheus.derivations.common.reference_body.LayeredBody`
     - every other geometry of :math:`n \ge 2` runs: a layered
       cylinder or sphere, solid or hollow, or a slab that is not a
       symmetric reflected slab
     - ``coord``, ``breakpoints`` (the run boundaries
       :math:`r_0 < \dots < r_n`), ``mat_ids`` (one per run);
       the property ``is_hollow``

A slab has no centre, so its :math:`r_0` is a translation: a
one-material slab on :math:`[3, 5]` is the homogeneous body of width 2,
and a slab is never hollow (a body is hollow when it is radial and its first
breakpoint is positive, read once at the classification,
:func:`~orpheus.derivations.common.reference_body.reference_body`).

**Equal widths, up to the breakpoints' rounding.** A registry states a
layered slab as thicknesses, and
:meth:`~orpheus.geometry.domain.Domain.from_thicknesses`
stores the breakpoints as a sequential sum, so the right reflector's
width :math:`r_3 - r_2` is a difference of two rounded sums and is not,
in general, bit-equal to the left one (`[M]` 2026-09-29: the
thicknesses ``(0.1, 0.5, 0.1, 0.2)`` give a last breakpoint of
``0.8999999999999999``). Each of the four breakpoints carries at most
one unit in the last place of the largest magnitude
:math:`s = \max(|r_0|, |r_3|)`, so the two widths are compared with an
absolute tolerance of :math:`4\,\mathrm{ulp}(s)`; a larger difference
is a real asymmetry, and the slab is a layered body. The gate is a
Sood-style slab built from the thicknesses ``(0.5, 0.8603, 0.5)``,
read as a reflected slab.

**Why the classification knows no solver.** The shape is a fact about
the geometry; which shapes a family serves is a fact about its
solvers. Kept apart, a solver that lands changes one owner's match,
never the classification, and the breakpoints and materials are read
in one place, so "hollow", "layered" and "symmetric" cannot be derived
four slightly different ways. The alternative the ruling rejected was
a reader per generator with no shared type: each of the four generators
of the time would
re-derive those three predicates from breakpoints and material ids,
which is the twin the shared reading exists to prevent.

The face roles: one specular albedo per boundary point
------------------------------------------------------

The body shape is half of what a generator is handed; the other half is
the role of each boundary face of the geometry, with the ``exterior``
that binds the integer tags among them to plain
:class:`~orpheus.specification.exterior.WallAmplitudes`. Every solver
under these three generators parametrises a boundary the same way, by one **specular
albedo** :math:`\alpha \in [0, 1]`: the fraction of the arriving
angular flux returned into the mirror direction, :math:`\alpha = 0` for
vacuum and :math:`\alpha = 1` for a perfect mirror. The singular
eigenfunction solvers call it :math:`R` (Atalay 1997); the retired
trajectory resolvent called it :math:`\alpha`. A role is read as that albedo in one place,
:func:`~orpheus.derivations.common.reference_body.specular_albedos`
(every boundary point of a geometry, inner first, the ``exterior``
admitted first as an exact cover of the geometry's tags):

.. list-table::
   :header-rows: 1
   :widths: 55 45

   * - The face role
     - Its specular albedo
   * - a tag bound to ``WallAmplitudes.VACUUM`` :math:`(0, 0)`
     - 0
   * - a :class:`~orpheus.geometry.deck.MirrorDeck` (a mirror is a symmetry and has no amplitude)
     - 1
   * - a tag bound to a specular wall :math:`(a, 0)`
     - ``a``
   * - any other role: a tag bound to a wall with a diffuse part (white,
       a Lambertian return), a ``TranslationDeck`` (a wrap)
     - refused through the door

A refused role returns neutrons in an angular shape a specular albedo
cannot express, so no value of :math:`\alpha` would be an honest
reading of it. `[M]` 2026-10-24, by calling the reader on each
declaration (a worktree at the carve tip, one group, a slab on
:math:`[0, 2]` or a sphere of radius 2): the tag ``0`` bound to
``WallAmplitudes.VACUUM`` reads ``(0.0, 0.0)``; two mirror decks read
``(1.0, 1.0)``; a mirror deck beside a vacuum tag reads ``(1.0, 0.0)``; a
sphere's tag bound to ``WallAmplitudes(0.3, 0.0)`` reads ``(0.3,)``; and
three declarations raise ``NotImplementedError`` through the door: a tag
bound to ``WallAmplitudes(0.0, 1.0)`` (white), a tag bound to
``WallAmplitudes(0.0, 0.3)`` (a Lambertian return) and two
``TranslationDeck`` faces (a wrap). A partially specular face is the tag
bound to ``WallAmplitudes(a, 0)`` with ``0 < a < 1``; a mirror deck has
no amplitude to read (:ref:`domain-face-role`).

**Why the face roles are part of what a generator serves.** Before the roles
were read, two generators answered a question they had not been asked,
and neither said so. ``MomentSpace`` on a reflected slab whose outer
faces were declared mirrors returned the vacuum core half-thickness, bit
for bit, because its solver has vacuum outer faces and nothing read the
declared law (the elegance review of 2026-09-29; the gate
``test_moment_space_refuses_a_reflected_slab_with_mirror_faces`` is its
witness). ``Billiard`` took its albedos from a separate ``alpha``
constructor parameter, a second declaration of the boundary law that
won over the geometry's own, so a hollow sphere declared
(reflective, vacuum) was solved with whatever ``alpha`` said (the qa
review of 2026-09-29). The ruling (the user, 2026-09-29) made the
geometry's laws the only declaration: ``Billiard``'s ``alpha``
parameter and its ``with_alpha`` copy method retired, and each
generator's served pattern names the laws as well as the shapes.

Which generator serves which shape, under which roles
-----------------------------------------------------

Each generator matches on the shape and the albedos and either routes
them or refuses them. `[M]` 2026-09-29, by constructing each generator
on each shape and law set (one group, :math:`\Sigma_t = 1`; the solid
bodies of radius or width 2, the hollow ones on :math:`[0.5, 2]`; the
laws vacuum, mirror, partial with :math:`\alpha = 0.5`, and a slab with
unequal faces):

.. list-table::
   :header-rows: 1
   :widths: 22 28 20 30

   * - Shape
     - ``Spectrum``
     - ``BasisSpace``
     - ``MomentSpace``
   * - homogeneous slab
     - served with one albedo :math:`R` on both faces; unequal faces
       refused
     - vacuum faces only
     - vacuum faces only
   * - homogeneous solid sphere
     - served with the outer albedo :math:`R`
     - vacuum only
     - vacuum only
   * - homogeneous solid cylinder
     - vacuum only (bare); a reflected cylinder refused
     - refused (out of pillar)
     - refused (out of pillar)
   * - hollow sphere, annulus
     - refused
     - refused
     - refused
   * - symmetric reflected slab
     - refused
     - refused
     - vacuum outer faces only; one group with one :math:`\Sigma_t`;
       critical core half-thickness only
   * - layered body: a solid or hollow sphere or cylinder, a slab
     - refused
     - refused
     - refused

In every column a face with no specular albedo (a white wall, a
Lambertian return, a translation deck) is refused.

**Billiard, retired.** The table measured on 2026-09-29 had a fourth
column, ``Billiard``, the trajectory resolvent's generator, deleted with
its family at P1 step (e2) of the characteristic reference campaign
(2026-10-10). It served any albedos on a homogeneous slab (equal faces
the one-surface billiard, unequal faces the two-surface billiard of
closure rank 2), any outer albedo on a homogeneous solid sphere or
cylinder and on a layered solid sphere or cylinder, and the two laws of a
hollow sphere or annulus; it refused a symmetric reflected slab, every
layered slab and every hollow layered body. Its albedos were the
geometry's laws and nothing else, read through
:func:`~orpheus.derivations.common.reference_body.specular_albedos`, and
its dispatch key, ``Billiard.geometry_kind``, chose one of the
``solve_greens_function_*`` functions. Its multi-region sphere's
fixed-source arm reported one group on a multi-group source until P1
step 2b of the reference-solution campaign (ERR-091,
:doc:`/theory/verification/error_catalog`). Every shape and law it
served is posed by the characteristic reference
(:doc:`/theory/references/characteristic`), which also serves the
hollow layered bodies, the layered slabs and the white walls that
``Billiard`` refused.

**MomentSpace.** Its bare slab and sphere solvers and the reflected-slab
solver all have vacuum outer faces, so every face must read as albedo 0
(:func:`~orpheus.derivations.common.reference_body.require_vacuum`). A
symmetric reflected slab routes to
:func:`~orpheus.derivations.continuous.fn_method.slab.reflected.solve_fn_slab_reflected_critical`.
That solver is one-group and puts the core and the reflector on one
mean-free-path scale, so ``MomentSpace`` refuses, at construction, a
reflected slab of more than one group or whose two media have
different total cross sections. Sood states 11 of its 12 one-group
multi-media problems this way (its Tables 2, 9 and 13; problem 30 is
the exception; the census is in #536). The question the solver answers
is the critical core half-thickness in mean free paths, so, as for the
bare slab, the geometry's core width is the unknown and is not read;
only the reflector width is, converted to mean free paths by the shared
:math:`\Sigma_t`. Each medium's :math:`c` is
:attr:`~orpheus.data.macro_xs.mixture.Mixture.scattering_ratio`, the
one definition of the Case–Zweifel secondaries per collision
:math:`c = (\Sigma_s + \nu\Sigma_f)/\Sigma_t`, which ``MomentSpace.c``
also reads. The result is a
:class:`~orpheus.derivations.common.solution_types.CriticalSolution`
with ``parameter_kind="core_half_thickness_mfp"``. Flux reconstruction
of a reflected slab (the two-media Peierls integral) is not built and
is refused. A cylinder is refused: the F\ :sub:`N` cylinder is out of
pillar (Westfall and Metcalf 1972), and the refusal points to the
singular-eigenfunction cylinder,
:mod:`orpheus.derivations.continuous.singular_eigenfunction.cylinder`,
and to #170.

**BasisSpace** serves a homogeneous slab or sphere with vacuum
boundaries: the Galerkin-spectral method as shipped is bare-critical.
A cylinder is refused for the same reason as in ``MomentSpace``.

**Spectrum** serves a homogeneous body, and reads the reflection
coefficient :math:`R` of Atalay (1997) from the face roles. Atalay's slab
solver puts one :math:`R` on both faces, so a slab whose two faces
declare different albedos is refused; the sphere solver takes :math:`R`
on the outer surface; the cylinder solver is bare (Westfall and Metcalf
1972), so a cylinder with a nonzero albedo is refused (the reflected
cylinder of Westfall and Metcalf 1973 :cite:`WestfallMetcalf1973` is
not built). :math:`R = 1` is admitted at construction and refused by
the slab and sphere solvers when ``solve_critical`` runs: under perfect
reflection the size drops out of the criticality condition, and Atalay
omits :math:`R = 1` from his tables. The roles are read, and refused, at
construction. Reflected slabs and spheres as two media, and the reflected
cylinder, are not built under ``Spectrum``; the refusal names them.

The one door
------------

Every refusal of a shape or a face role goes through
:func:`~orpheus.derivations.common.reference_body.refuse_unserved`
``(what, owner=, missing=)``, which raises ``NotImplementedError``
worded *"<owner> does not solve a <what>: <missing> (#536)."* ``what``
describes the refused configuration: a body shape
(:func:`~orpheus.derivations.common.reference_body.describe`), a
wall or a face role, or a precondition (for instance *"MomentSpace does not
solve a body with reflecting boundaries (specular albedos (1.0, 1.0)):
…"*). The
``MomentSpace`` and ``BasisSpace`` cylinder refusals, the reflected
slab's preconditions (one group, one :math:`\Sigma_t`) and its flux
reconstruction go through the door as well. Refusals of a material
property (a multi-group mixture where a solver is one-group, an
anisotropy order out of pillar) stay their own
``NotImplementedError``, raised where that property is read.

One door gives the refusals one spelling and one entry in the guard
ledger. The door is a ``SCOPE-BOUNDARY[guard]`` (``coding-standards``,
"A guard is elegance debt"): the machinery it stands in for is the
missing solver, which ``missing`` names per owner; the ruling is the
user's, of 2026-09-29; it moves when a solver for the refused
configuration lands in the owner's family, and #536 lists the Sood
problems that would then be reachable. The refusal is
``NotImplementedError``, not ``ValueError``, because the geometry is
well formed and the scope is the generator's.

Gates and evidence
------------------

``tests/gates/derivations/test_reference_body.py`` (50 rows, all
``foundation``; `[M]` 2026-10-24, ``pytest --collect-only``, 50 collected,
the law reader's rows having grown from 8 to 11 at the carve; 47 on
2026-10-10; the file held 59 rows, 59 passed under ``python -O -m pytest`` on
2026-09-29, until P1 step (e2) of the characteristic reference campaign
deleted ``Billiard``'s 12):

* **The classification** (13 rows): the three homogeneous solids; the
  merge of intervals of one material; the two hollow bodies; the
  reflected slab built from thicknesses (the rounding case above);
  four slabs that are layered and not reflected (unequal widths,
  different reflector materials, one-sided as in problem 3, four runs
  as in problem 30); a layered solid sphere; a layered hollow
  cylinder.
* **The shape refusals** (14 rows): every owner on every shape it does
  not serve, each asserting the refusal starts with the owner's name
  and cites #536.
* **The face reader** (11 rows): vacuum, the mirror and partial
  albedos 0.3 and 0.7 read as their albedo on a slab and on a sphere (a
  mirror is a deck on the slab and the tag bound to :math:`(1, 0)` on
  the sphere); a white wall, a partially white wall and a wrap refused.
* **The served laws** (6 rows): ``MomentSpace`` refuses a reflected
  slab with mirror faces (the witness of the silent vacuum answer
  above); ``MomentSpace`` and ``BasisSpace`` refuse a partially
  reflecting sphere; ``Spectrum`` refuses a slab with unequal faces, a
  reflected cylinder and a white wall.
* **The reflected slab's preconditions and route** (5 rows): unequal
  :math:`\Sigma_t`, two groups and flux reconstruction, each refused;
  the symmetry tolerance on the thicknesses ``(0.3, 1.1, 0.3)``, whose
  reflector widths differ by a fraction of an ulp, with a 5-ulp
  asymmetry as the control; and the cm-to-mean-free-path conversion,
  where :math:`\Sigma_t = 2` with a 0.25 cm reflector gives the
  :math:`\Sigma_t = 1`, 0.5 cm answer bit for bit.
* **The route** (1 row): ``MomentSpace`` on a reflected slab returns
  the bare solver's :math:`\tau_c` bit for bit.

The 12 rows deleted with ``Billiard`` were its shape refusals (3), its
served laws (3: a slab with unequal faces read as the two-surface
billiard, a hollow sphere's two laws read as
:math:`(\alpha_{\rm in}, \alpha_{\rm out})`, a white law refused), its
routes (4: a two-group layered solid sphere and cylinder returning the
bare multi-region solver's :math:`k` bit for bit, the done-when of #190;
a hollow sphere and an annulus picking the hollow arm, #421), the body's
material (1: cross sections from the body's material id, not key 0 of
the materials dict) and ERR-091's catcher (1). ERR-091's successor
catcher is on the characteristic reference
(:doc:`/theory/verification/error_catalog`).

The route row is a routing claim: it establishes that the facade
reaches the solver unchanged, not that the solver is right. Each
solver's own verification is on its family's page. The published
values for the reflected slab pass through the facade:
``tests/gates/cross_method/test_eigenvalue.py::test_fn_reflected_slab_matches_truth``
drives its adapter through ``MomentSpace`` over four cases, Sood's
problem 4 (:math:`\tau_c = 0.43015` mfp, the 2003 edition, tolerance
:math:`10^{-3}`) and three Neshat–Maiorino cases (`[M]` 2026-09-29: 4
passed). That tolerance cannot tell the 2003 value from the 1999
edition's 0.43014; the gate that can is on the F\ :sub:`N` page
(:ref:`fn-method-reflected-slab-facade`).

The gates were mutation-tested (`[M]` 2026-09-29, the implementation
session's battery, before the laws joined the served pattern): the
positive control, the old shared refusal of every multi-material or
hollow geometry put back, reddened all 5 route rows (4 of them
``Billiard``'s, deleted since) and 34 rows in all, and each of the
battery's five other arms reddened the row it was aimed at.

**What stays out of scope**: transcribing the 20 multi-media problems
into the registry (#536); the F\ :sub:`N` cylinder (#170); a solver
for problems 3, 30, 58 to 61 and 63 to 66 among the three generators
above. Their geometries (layered slabs between vacuum, mirror or
periodic walls) are within the characteristic reference's walls
(:ref:`characteristic-walls`), which does not read this classification;
none is posed against it yet, because none is in the registry.


