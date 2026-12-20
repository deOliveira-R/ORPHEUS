.. _mesh-contract:

============================================================================
The mesh refines the domain: the one measure, the Mesher, the interval rules
============================================================================

The step from a domain to a mesh is the one point where discretisation
enters the pipeline. Four objects take part, each in its own place:

* the **domain** (:class:`~orpheus.geometry.domain.Domain`, one axis cut at
  bounded breakpoints), whose orbit space owns the measure
  (lengths on a slab, areas per unit height on a cylinder, volumes on a
  sphere, :class:`~orpheus.geometry.orbit_volume.OrbitVolume`);
* the **interval rules** (:mod:`orpheus.mesh.partition`), each of which
  says how one material interval :math:`[r_k, r_{k+1}]` is divided into
  cells;
* the **Mesher** (:mod:`orpheus.mesh.mesher`), a meshing session on one
  domain, which applies the rules, holds the mesh it built, and refines
  it;
* the **mesh**, :class:`~orpheus.mesh.structured.Mesh1D`, which holds the
  coordinate system, the cells, the material of each cell and the role on
  each boundary face, and no geometry. The carriers of the methods
  (:class:`~orpheus.transport.mesh.material_mesh.MaterialMesh` and what is built on it)
  read the mesh as a :class:`~orpheus.mesh.structured.StructuredMesh`
  (:ref:`domain-structured-mesh`): the one door
  :func:`~orpheus.mesh.legacy_adapter.structured_of` makes it of a
  ``Mesh1D`` or ``Mesh2D``, and retires with them.

A session reads like this:

.. code-block:: python

   from orpheus.geometry import Domain
   from orpheus.geometry.face import Face
   from orpheus.mesh import CellEdges, CellsByCount, CellsByMaxWidth, EqualWidth, Mesher

   # The CP and MoC default pin cell: equal-volume cells, 10 / 3 / 7 per region.
   pin = Domain.wigner_seitz_pin_cell(r_fuel=0.9, r_clad=1.1, pitch=3.6)
   mesher = Mesher(pin).partition((
       CellsByCount.uniform_volume(10),
       CellsByCount.uniform_volume(3),
       CellsByCount.uniform_volume(7),
   ))
   coarse = mesher.mesh
   fine = mesher.refine(2).mesh           # twice the cells of every rule
   assert (coarse.N, fine.N) == (20, 40)
   assert set(coarse.edges) <= set(fine.edges)   # every coarse edge stays, bit for bit

   # One rule per interval, and the spacings may differ between intervals.
   slab = Domain.slab(
       (0.0, 0.5, 2.5, 3.0), (1, 0, 1), left=0, right=1,
   )
   mesh = Mesher(slab).partition((
       CellsByCount.uniform_width(2),
       CellsByMaxWidth(0.25, EqualWidth()),
       CellEdges([2.5, 2.6, 3.0]),
   )).mesh
   assert mesh.N == 12
   assert mesh.mat_ids.tolist() == [1, 1] + [0] * 8 + [1, 1]
   assert dict(mesh.face_roles) == {Face.parse("xmin"): 0, Face.parse("xmax"): 1}
   assert mesh.boundary_points == (0.0, 3.0)


.. _mesh-contract-one-measure:

The orbit space owns the measure, and it has one definition
-----------------------------------------------------------

The measure of the cells between edges :math:`r_0 < r_1 < \dots` is

.. math::

   m_j = c\,\bigl(T(r_{j+1}) - T(r_j)\bigr), \qquad T(r) = r^{d},

with :math:`d` the dimension the position sweeps (1 on a slab, 2 on a
cylinder, 3 on a sphere) and :math:`c` equal to 1, :math:`\pi` and
:math:`\tfrac43\pi`: a slab's length per unit transverse area, a
cylinder's area per unit height, a sphere's volume. :math:`T` is the
coordinate in which the measure is uniform, the
:class:`~orpheus.geometry.coord.MeasureCoordinate` of the coordinate
system. The orbit volume of the domain's orbit space owns the definition
(:meth:`~orpheus.geometry.orbit_volume.OrbitVolume.cell_measures`, with
:attr:`~orpheus.geometry.orbit_volume.OrbitVolume.constant` for :math:`c` and
:class:`~orpheus.geometry.coord.MeasureCoordinate` for :math:`T`), the interval rules and a two-dimensional mesh
ask it, and the measure of an interval is the one-cell case, ``cell_measures([r_k, r_{k+1}])``.
The face areas are its density, :meth:`~orpheus.geometry.orbit_volume.OrbitVolume.at`, which is the area of the orbit in closed
form, :math:`1`, :math:`2\pi r` and :math:`4\pi r^2`, and not :math:`c\,T'(r)` (:eq:`manifold-orbit-volume`):
:attr:`~orpheus.mesh.structured.Mesh1D.areas` is that density at the edges, bit for bit, and
:attr:`~orpheus.mesh.structured.Mesh2D.volumes` is the first axis' cell measures times the second axis' widths.
There is no second spelling anywhere in the mesh layer, and the functions that once computed the face areas, the 2-D volumes and
the density from the coordinate word retired onto it.

:math:`T` is evaluated on numpy arrays, whose power is correctly
rounded. Python's scalar ``b**2`` calls the C library's ``pow``, which
is not: `[M]` 2026-09-29 (the elegance review of P1 step 3a, macOS libm),
22 of 20 000 random squares differ from the correctly rounded value,
against 0 for numpy's. Adopting the one definition moved the volumes of
0 of the 414 equal-volume intervals the pre-carve capture recorded, so
bit identity with the retired subdivision helper was dropped as a
constraint rather than kept by a second spelling.

The measure belongs to the orbit space because a measure means nothing
without the group that defines it. The first design of this
step stored measures in a free-standing value and was refuted on exactly
that point (:ref:`mesh-contract-refuted`).


.. _mesh-contract-band-unit:

The band of a stored measure, at the scale of the compared quantity
-------------------------------------------------------------------

A stored cell measure is the share :math:`m/n` of its interval and not the shell between its realised edges, so the constructor checks it against the shell within
:math:`2p + 5` ulp (7 on a slab, 9 on a cylinder, 11 on a sphere; the derivation is the docstring of ``_measure_band``, one function for the one-dimensional mesh and the
structured mesh). The unit is the ulp at the scale of the quantity compared, and the scale depends on the axis. On a radial axis, a half line whose edges are never
negative, the rounding of an edge is at its own magnitude and the unit is the spacing of :math:`c\,T(r_{j+1})`. On a translation axis the edges are placed affinely, so the
rounding of an edge is at the magnitude of the interval's ends whatever the edge's own size, and the unit is the spacing of :math:`c\max(|T(r_0)|, |T(r_N)|)`. The spacing of
the cell's own right edge was the first reading and was wrong on a slab that reaches negative edges or 0 (ERR-133). `[M]` The measured gap in that
unit is at most 3.5 over wholly negative, zero-crossing and centred slabs of up to 2000 cells, 2.24 over positive slabs and 0.92 over a slab far from zero.


The mesh: cells, a region label per cell, a role per boundary face
------------------------------------------------------------------

:class:`~orpheus.mesh.structured.Mesh1D` is constructed from exactly
what a 1-D discretisation is:
``Mesh1D(coord, edges, volumes, region_ids, region_materials, face_roles)``.
It holds no geometry, and this is deliberate (the user's ruling of
2026-10-03, #405 P2 step 7b.2): a mesh imported from an external mesher
(Gmsh, Ansys) carries no originating geometry and usually no coordinate
system, but it does carry its cell labels (Gmsh's physical volume groups)
and its boundary face tags. So the mesh keeps the partition it refines as
a region label on each cell, and a region → material map beside it; the
material of each cell, ``mat_ids``, is derived from the two
(``region_materials[region_ids]``, read out through ``Mesh1D.per_cell``), never given. Before this the mesher
composed its cell → interval map with the interval → material map and
kept only the composite, so the two outer regions of an A|B|A body (one
material) were one, and a weight given per region could not be read. The
region → material map moves to the system with the posing work (#522);
the geometry, when a mesh has one, is optional provenance, never a required
field: the colouring symmetry a mesh reports is computed from its own region
edges, region labels and end roles
(:ref:`domain-colouring-symmetry`), so a mesh with no geometry
has one. Its construction laws, each a refusal with a keyed message:

* ``edges`` are at least two finite, strictly increasing positions, and
  :math:`r_0 \ge 0` on a cylinder or a sphere;
* ``volumes`` are positive, one per cell, and each is the coordinate
  system's measure of its cell (the formula above)
  within a band of :math:`2p + 5` units in the last place (ulp) of
  :math:`c\,T(r_{j+1})`, :math:`p` the exponent of :math:`T`;
* ``region_ids`` are one non-negative integer label per cell, and
  ``region_materials`` is a tuple of integer material ids indexed by label:
  every label has a material and every entry labels some cell (a spectator
  region would enter the digest and change no reading). The mesher writes
  each cell's interval as its label; the legacy axis adapter, which has no
  geometry, labels each maximal run of one material as a region. That is
  the adapter's declared loss: two adjacent intervals of one material
  become one region, so the mesher and the adapter build unequal meshes
  for such a body (``slab((0, 1, 2), (0, 0))``: labels ``[0, 1]`` against
  ``[0, 0]``), where both once stored only ``mat_ids`` ``[0, 0]``;
* ``face_roles`` are any mapping from face (a :class:`~orpheus.geometry.face.Face`) to role over exactly the
  mesh's face inventory: ``xmin`` and ``xmax`` on a slab or a hollow
  cylinder or sphere, ``xmax`` alone on a solid one. Each role is a deck
  or an ``int`` tag, a deck only where the face's axis admits one on the
  coordinate system (none on the radial first axis of a cylinder or a
  sphere); ``None`` is refused with the message the geometry gives
  (*"Mesh1D.face_roles[xmin]: a face role is a MirrorDeck, a
  TranslationDeck or an int tag, got None of type NoneType"*), because
  every declaration goes through one element parser,
  :func:`~orpheus.geometry.deck.parse_face_role_on`. The mesh stores a
  :class:`~orpheus.mesh.face_roles.FaceRoles`
  (:ref:`mesh-contract-face-laws`).

The derived quantities are ``widths``, ``centers``, ``areas``,
``boundary_points`` (the positions of the boundary faces, inner first,
in the order of ``face_roles``), ``outer_role``, which reads the role of
the face ``xmax``, ``face_roles[Face(0, +1)]`` (the role on :math:`r = r_R`, a slab's right face;
the axis adapter reads it as the outer role of a radial axis) and
``symmetry`` (:ref:`domain-colouring-symmetry`). Equality and
hash are the content identity of the six fields
(:ref:`content-identity`): two meshes with the same
coordinate system, edges, volumes, region labels, region → material map
and face roles are equal and hash alike in every process, whatever
objects built them, and the derived ``mat_ids``, ``widths``,
``centers`` and ``areas`` are not content (``init=False,
compare=False``), because they are functions of the six. The labels are
content even where two labellings give the same ``mat_ids`` (the two
outer regions of A|B|A swapped with the map beside them read different
per-region tables). The mesh's digest is the content key of the
discretisation, and it reads no material data, only the material
assignment.

**Reading a field given per region or as a function.** Two methods turn
a mesh-free weight into what a cell-average answer pairs with, and both
are the mesh's because both are mesh facts (the cells and the
coordinate system's measure):

* :meth:`~orpheus.mesh.structured.Mesh1D.per_cell` reads a per-region
  table out to the cells, row ``r`` for every cell labelled ``r``; it is
  the one readout, and ``mat_ids`` is ``per_cell(region_materials)``.
  Labels are positions, the convention of a
  :class:`~orpheus.numerics.mesh_free_function.RegionwiseConstant`'s
  rows, so no second label → row map exists.
* :meth:`~orpheus.mesh.structured.Mesh1D.cell_integrals` returns the
  ``(G, N)`` co-vector :math:`\int_{V_i} w_g\,dV` of a weight, which a
  flux integral pairs with the cell-average flux
  (:ref:`verification-reference-architecture`). A
  ``RegionwiseConstant`` is read through ``per_cell`` times the stored
  cell volumes, refused unless its region count is the mesh's; a
  :class:`~orpheus.numerics.mesh_free_function.Symbolic` weight is
  integrated exactly in :math:`r` by SymPy (one antiderivative per
  group, evaluated at the edges as the binary rationals they are,
  rounded once and scaled by :math:`c`), split at its steps
  (:meth:`~orpheus.numerics.mesh_free_function.Symbolic.steps`), and
  refused if it depends on the direction. It is the analysis of the
  weight onto the indicator basis against the continuous measure
  :math:`dV = c\,dT(r)`, not against the atoms of
  ``volume_measure`` at the cell centres, which would be the midpoint
  rule. ``Mesh2D.cell_integrals`` raises: a 2-D mesh carries no region
  labels yet (#569).

**Why the volumes are stored, and why they are checked.** An
equal-volume cell's volume is stored as the equal share :math:`m/n` of
its interval's measure, because the shell between the realised edges is
not exact: the ``sqrt`` or ``cbrt`` that places an edge and the power
that re-evaluates :math:`T` there do not round-trip (ERR-020). `[M]` on
a sphere :math:`[0, 3]` in 12 equal-volume cells, the 12 stored shares
are one value and the 12 shells recomputed from the edges are 10
distinct values. A stored volume that is not checked could be anything,
though, so the constructor checks each against the shell of its cell.
The band is derived, not chosen. Each realised edge carries at most 1
ulp from forming :math:`t_j = T(a) + f_j\,\Delta T`, at most 1 ulp from
the root (allowing a :math:`\sqrt[3]{\cdot}` that is not correctly
rounded) amplified by :math:`p` when :math:`T` is re-evaluated, and
½ ulp from that evaluation: :math:`p + 1.5` ulp per edge. Two edges,
plus the subtraction, the constant and the share (about 2 ulp together),
give :math:`2p + 5`: 7 on a slab, 9 on a cylinder, 11 on a sphere.
`[M]` The largest gap over about 46 000 random legal equal-volume
partitions is 3.05, 6.53 and 7.62 ulp (the elegance review of P1 step
3b, macOS libm), while a volume from the wrong coordinate system is
:math:`10^{15}` to :math:`10^{16}` ulp off (`[M]` 6e15 in that review;
1.9e16 for a cylinder's annuli handed to a slab mesh on :math:`[0, 2]`,
2026-09-29). The first version used one band of 8 ulp
for every coordinate system; the sphere's measured 7.62 left it 0.38 ulp
of margin, which is why the band became a function of :math:`p`. A
volume that comes with its edges (a :class:`~orpheus.mesh.partition.CellEdges`
rule, or a width-spaced cell on a curved body) is the measure itself
and sits 0 ulp from it.

**Why the mesh holds no geometry.** Before settling the constructor the
user asked what a ``Mesh1D`` needs the geometry for. The measured
answer: the coordinate system and the breakpoints only; the materials
and the laws rode along, with about 30 and about 29 production reads
going through the mesh. So the mesh stores the coordinate system, the
cells, the region label of each cell with the region → material map,
and the role of each face, and the geometry stays one layer down. The roles are **per face**, keyed by the
face's name (:ref:`mesh-contract-face-laws`): in 1-D each
boundary point is one face, and the per-face form is the seed for 2-D,
where one side of the boundary may be several faces carrying different
roles. A specialised
``(geometry, edges, volumes)`` constructor was considered and not built:
its one consumer would be the Mesher's own lift, while a relabelling
(``with_distinct_cell_ids``), an adaptation or the axis adapter starts
from a mesh or from axes.


.. _mesh-contract-face-laws:

.. _mesh-contract-mesh2d:

The face roles: one inventory rule, one value, both meshes
----------------------------------------------------------

A mesh's boundary is a finite set of faces, each carrying one role (a
deck or a tag, :ref:`domain-face-role`). Both meshes,
:class:`~orpheus.mesh.structured.Mesh1D` and
:class:`~orpheus.mesh.structured.Mesh2D`, derive the set by one rule
and store the roles in one value, :class:`~orpheus.mesh.face_roles.FaceRoles`
in :mod:`orpheus.mesh.face_roles`; the rule itself is the geometry's,
:func:`~orpheus.geometry.domain.face_inventory`, the rule of a
:class:`~orpheus.geometry.domain.Domain`'s faces read from a coordinate word,
which the mesh module imports.

**The inventory rule.**
``face_inventory(coord, box)`` names the boundary faces of a mesh whose
extent is the box ``box``, axis by axis, inner face first:

* along the first axis (:math:`x`, or :math:`r`), the coordinate
  system's boundary points of :math:`[x_0, x_{N}]`,
  :meth:`~orpheus.geometry.coord.CoordSystem.boundary_points`, the rule
  the geometry uses: both ends on a slab and on a hollow cylinder or
  sphere, the outer surface alone on a solid one, whose centre or axis
  :math:`r = 0` is interior and carries no role;
* along every further axis (the :math:`y` of :math:`(x, y)`, the
  :math:`z` of :math:`(r, z)`), both ends;
* each face is a :class:`~orpheus.geometry.face.Face` ``(axis, sign)``,
  named by :attr:`~orpheus.geometry.face.Face.name`, a solid radial axis's
  outer surface being ``xmax``.

.. list-table:: The face inventory, by mesh
   :header-rows: 1
   :widths: 34 30 36

   * - Mesh
     - Faces
     - Why
   * - ``Mesh1D``, slab
     - ``xmin``, ``xmax``
     - both ends bound the slab
   * - ``Mesh1D``, solid cylinder or sphere (:math:`r_0 = 0`)
     - ``xmax``
     - the centre is an interior point
   * - ``Mesh1D``, hollow cylinder or sphere (:math:`r_0 > 0`)
     - ``xmin``, ``xmax``
     - the inner surface :math:`r = r_0` bounds the body
   * - ``Mesh2D``, :math:`(x, y)`
     - ``xmin``, ``xmax``, ``ymin``, ``ymax``
     - both ends of both axes bound the rectangle
   * - ``Mesh2D``, solid :math:`(r, z)`
     - ``xmax``, ``ymin``, ``ymax``
     - the axis :math:`r = 0` is an interior line and carries no role
   * - ``Mesh2D``, hollow :math:`(r, z)`
     - ``xmin``, ``xmax``, ``ymin``, ``ymax``
     - the inner surface bounds the body

The faces are the keys S\ :sub:`N`'s resolved boundary table
(``SNProblem.bc``) is keyed by, and the ones the axis adapter reads and
writes (``axes_from_legacy_mesh`` reads ``face_roles[Face(0, -1)]`` and so on
into the axes' role slots; ``legacy_mesh_from_axes`` builds the
mapping from the axes' ``roles_of_axes``), so a face is one value from
its declaration to its realised operator; a name is how a face is written
and read (:attr:`Face.name <orpheus.geometry.face.Face.name>`,
:meth:`Face.parse <orpheus.geometry.face.Face.parse>`), never a key. A consumer that asks whether a
body has an inner face asks ``Face(0, -1) in mesh.face_roles``.

**The value.** :class:`~orpheus.mesh.face_roles.FaceRoles` is a frozen,
ordered, picklable mapping from face (a :class:`~orpheus.geometry.face.Face`) to role, a subclass of
:class:`~orpheus.values.content.FrozenMapping`. A mesh is given its
roles as any mapping keyed by face, and builds the value with
``FaceRoles.over(inventory, roles, where, coord=)``, whose ``coord`` is
required (a default of ``CARTESIAN`` would admit a mirror on a radial face
for a caller that omits it) and which refuses, each with a keyed message:

* a declaration whose key set is not the inventory exactly, a missing
  face and an extra face alike; the message names the inventory, and
  adds the reason when the difference is ``xmin``: the centre of a solid
  body carries no role, or a hollow body's inner surface needs its own;
* ``None``, or any object that is not a deck or an ``int`` tag, on a
  face, through the one element parser (*"Mesh2D.face_roles[xmax]: a
  face role is a MirrorDeck, a TranslationDeck or an int tag, got None of
  type NoneType"*); a string such as ``"vacuum"`` is not a tag and is
  refused too;
* a deck on a face whose axis admits none on the coordinate system (the
  radial first axis of a cylinder or a sphere), and a deck whose partner
  face carries another role: ``DeckError``;
* a declaration that is not a mapping, the retired positional tuple
  among them;
* a key that is not a face, a face name among them (``TypeError``: a name
  is read into a face by :meth:`Face.parse <orpheus.geometry.face.Face.parse>`
  before it reaches the mesh).

The value iterates the faces in inventory order, whatever the
order of the caller's mapping, so ``tuple(mesh.face_roles)`` is the
inventory; assigning to it raises. Its equality and hash are content
identity (:ref:`content-identity`): the same faces
carrying equal roles, in any order, are one value. A ``FaceRoles`` is
equal only to another ``FaceRoles``, never to a plain ``dict`` of its
items; to compare its items with a dictionary, compare
``dict(mesh.face_roles)``, as the examples below do.
It is picklable because the reference-solution cache of #405
pickles its entries, and a mesh is part of what it stores: `[M]` the
read-only view the first 2-D spelling stored, a ``MappingProxyType``,
raises ``TypeError: cannot pickle 'mappingproxy' object``. The
``tags`` property lists the tags among the roles, the decks excluded.

``Mesh1D(coord, edges, volumes, region_ids, region_materials, face_roles)`` passes
``dimension=1`` to the rule, and
``Mesh2D(edges_x, edges_y, mat_map, *, face_roles, coord=CARTESIAN)``,
whose ``face_roles`` is keyword-only with no default, passes
``dimension=2``. ``Mesh1D.boundary_points`` gives the positions of its
faces (the vocabulary of ``CoordSystem``), and ``Mesh1D.outer_role``
reads the role of the face ``xmax``.

.. code-block:: python

   import pickle

   import numpy as np
   from orpheus.geometry import CoordSystem, Domain, MirrorDeck
   from orpheus.geometry.face import Face
   from orpheus.mesh import CellsByCount, Mesh2D, Mesher

   xmin, xmax, ymin, ymax = (Face.parse(name) for name in ("xmin", "xmax", "ymin", "ymax"))

   rod1d = Mesher(Domain.cylinder((0.0, 1.0), (0,), outer=0)).partition(
       CellsByCount.uniform_volume(4)).mesh
   assert tuple(rod1d.face_roles) == (xmax,)
   assert rod1d.outer_role == 0

   box = Mesh2D(
       [0.0, 1.0, 2.0], [0.0, 1.0], np.zeros((2, 1), dtype=int),
       face_roles={ymax: 0, xmin: MirrorDeck(),
                   xmax: 0, ymin: MirrorDeck()},
   )
   assert tuple(box.face_roles) == (xmin, xmax, ymin, ymax)
   assert dict(box.face_roles) == {xmin: MirrorDeck(), xmax: 0,
                                   ymin: MirrorDeck(), ymax: 0}
   assert box.face_roles.tags == frozenset({0})

   # A solid (r, z) mesh: the axis r = 0 carries no role.
   rod = Mesh2D(
       [0.0, 0.5, 1.0], [0.0, 2.0], np.zeros((2, 1), dtype=int),
       face_roles={xmax: 0, ymin: MirrorDeck(), ymax: MirrorDeck()},
       coord=CoordSystem.CYLINDRICAL,
   )
   assert tuple(rod.face_roles) == (xmax, ymin, ymax)

   assert pickle.loads(pickle.dumps(rod.face_roles)) == rod.face_roles

`[M]` 2026-10-24, run in a worktree at the carve tip (the import
resolved to that tree's ``orpheus/__init__.py``): the block runs to its
last assertion, and each refusal named above was triggered on a
``Mesh2D`` over a solid cylinder (a missing face, an extra ``xmin``, the
string ``"vacuum"``, ``None`` and a positional tuple), with the
messages quoted. Re-run 2026-12-17 after the faces became typed values,
on the block keyed by faces: it runs to its last assertion, the five
refusals read as quoted, and a mapping keyed by the name ``"xmax"`` is
refused with *"Mesh2D.face_roles: a role is keyed by a Face, got
('xmax',); read a face name with Face.parse"*.

A ``Mesh2D`` is not built from a domain (the :class:`~orpheus.mesh.mesher.Mesher` meshes a domain of one axis), so
it is constructed directly; its ``symmetry`` is
:class:`~orpheus.geometry.colouring.UncomputedSymmetries`
(:ref:`domain-colouring-symmetry`).

The one 2-D factory, :func:`~orpheus.mesh.factories.pwr_pin_2d`, takes
a required keyword ``role`` for its four faces, because a factory does
not choose a physical boundary on the caller's behalf: a lattice cell
is a mirror or a translation, an isolated cell a tag whose condition the
problem binds.


.. _mesh-contract-no-default-law:

No boundary role is undeclared
------------------------------

Every boundary declaration in the tree passes through one element
parser, :func:`~orpheus.geometry.deck.parse_face_role_on` in
:mod:`orpheus.geometry.deck`, which accepts a deck (where the chart
admits it) or an ``int`` tag and refuses ``None`` and every other
object. The places a role is declared are five classes:

.. list-table:: Where a boundary role is declared
   :header-rows: 1
   :widths: 34 66

   * - Declaration
     - Roles
   * - ``Domain.roles``
     - one per face of the box off the walls of the orbit space, keyed by :class:`~orpheus.geometry.face.Face`
   * - ``Mesh1D.face_roles``
     - one per boundary face, keyed by face (a :class:`~orpheus.geometry.face.Face`), through
       ``FaceRoles.over``
   * - ``Mesh2D.face_roles``
     - one per boundary face, keyed by face (a :class:`~orpheus.geometry.face.Face`), through
       ``FaceRoles.over``
   * - ``AxisMesh.role_low``, ``AxisMesh.role_high``
     - both required, parsed at construction
   * - ``RadialAxisMesh.role_outer``, ``RadialAxisMesh.role_inner``
     - the outer one required; the inner one required exactly when the
       axis is hollow (``edges[0] > 0``) and refused on a solid one,
       parsed at construction

The consumers take the declaration verbatim. A method-mesh joins the
conditions it is given to its carrier's faces
(``orpheus.transport.boundary_conditions.bind``, which refuses a tag a
face carries with no declared condition and a condition declared for a
tag no face carries), and the shared body
:func:`~orpheus.transport.method.realize_boundary` realizes the binding
face by face, reading the deck a face carries or the condition its tag is
bound to, through the method's realizer table; there is no default to
fall back on. The S\ :sub:`N` entry points (``solve_sn``,
``solve_sn_adjoint``, ``solve_sn_fixed_source``,
``solve_sn_adjoint_fixed_source``, ``solve_sn_multiplying_source``) take
one keyword, ``boundary_conditions``, a mapping from tag to condition
(empty by default, which binds a carrier whose faces are all decks), and
no parameter that supplies a role or fills a face. `[M]` 2026-10-24
(``inspect.signature`` over the five entries, from a worktree at the
carve tip): 5 of 5 have ``boundary_conditions`` and 0 of 5 have a
``boundary_condition`` parameter; an ``SNProblem`` over a slab whose two
faces carry the tags 0 and 1, given no conditions, raises
``UnboundTagError: face xmin carries tag 0 and no condition is
declared for it``, and given a condition for a third tag
``UnusedConditionError: a condition is declared for tag 2 and no face
carries it (carried tags: [0, 1])``.

Two entries bind a tag for the caller, each only when called with no
mesh and no conditions: ``solve_cp`` builds the Wigner–Seitz pin cell and
binds its outer tag ``0`` to ``WallCondition.white()`` (the model's
closure, stated where the method is known), and ``solve_moc`` builds its
default pin cell and binds the tag ``0`` to ``WallCondition.specular(1.0)``,
the one wall its ray tracer links (the model's own white wall is refused by
``MOCMesh``). `[M]` 2026-10-24, ``git grep -nE
'WallCondition\.(white|specular|vacuum|uniform)\('`` over ``orpheus/`` less
``orpheus/derivations`` and the conditions package itself, each hit read:
the production sites that construct a wall are 2 (``orpheus/cp/solver.py``
and ``orpheus/moc/solver.py``, each inside the ``mesh is None`` branch of
its entry); the other 7 hits (9 in all) are docstrings and comments, and the S\ :sub:`N`,
diffusion and MC entries construct none. With a mesh and no conditions
each refuses an unbound tag, naming it.

The inner surface of a hollow radial axis has no trace slot, and the tree
supplies no role for it: :class:`~orpheus.mesh.axis.RadialAxisMesh`
carries the declared inner tag as ``role_inner``, which its trace
inventory does not list, and the adapter synthesizes no cavity. The
realizer tables of S\ :sub:`N` and diffusion then admit the inner site
only at the unit specular wall and refuse every other condition
(:ref:`hollow-inner-law`, #511). A tag bound to
``WallCondition.specular(1.0)`` is therefore the only inner declaration
that reaches an operator.

**Why there is no default.** A ``None`` that a consumer read as a law
was a behavioural default, and a behavioural default hides a
precondition no type states (lesson L19 of
:doc:`/development/evidence/lessons`: type the precondition or force an
explicit choice). Here the precondition was *which problem the caller
meant*, and the answer depended on the door the mesh went through. The
fixed-source entries filled an all-undeclared ``Mesh2D`` or axis tuple
with vacuum (their ``boundary_condition="vacuum"`` parameter); the
eigenvalue entry and a directly constructed ``SNProblem`` resolved the
same undeclared faces as reflective (the shared resolver's default);
and the fill was all-or-nothing, so a partly declared mesh kept
reflective faces even under a fixed-source entry. One mesh was two
problems, and nothing in the mesh said which. The operator algebra met
the same pattern in an operator's optional spaces, where ``None``
silently meant "Euclidean" (:ref:`bound-operator`), and removed it the
same way: the value must say what it is.

`[M]` The exposure before the retirement (the post-step-3b runtime
capture, ``-m "not slow"``, serial; the census
``scratch/reference_architecture/p1step3c/blast_set.md``): 272 tests in
36 files resolved an undeclared face through ``SNProblem``, as
face-resolutions ``xmin`` 293, ``xmax`` 295, ``ymin`` 282, ``ymax``
282, ``zmin`` 33 and ``zmax`` 33; 6 tests received an entry's fill; the
diffusion hub resolved none. Statically, 147 ``Mesh2D`` constructions
under ``tests/`` (68 of them missing a law) and 88 axis constructions
(56 missing a law, a floor: a law forwarded through a test helper's
default is invisible to the static count) had to state their laws.

Deciding what an undeclared face means is not the mesh's job, and not a
method's either: a problem whose boundary is unstated is not yet a
problem. The retirement therefore has no successor default anywhere,
except the two default pin cells' own bindings named above, each a
model's declaration and not a fill for an undeclared face.


The Mesher: a meshing session
-----------------------------

:class:`~orpheus.mesh.mesher.Mesher` loads one one-axis
:class:`~orpheus.geometry.domain.Domain` and
holds its current mesh, the way a meshing program holds the mesh it
previews:

* ``partition(rule)`` applies one interval rule to every interval, and
  ``partition((rule_0, …, rule_{R-1}))`` one rule per interval; it builds
  the current mesh and returns the mesher, so a session chains;
* ``refine(k)`` rebuilds the mesh from ``k * rule`` for each rule of the
  last partition (:math:`k` a power of two);
* ``mesh`` returns the current mesh.

Building the mesh is the **lift** of the geometry onto the cells: each
cell takes the material of the interval it lies in, and the face roles are
the geometry's, one per boundary point. The mesher
asserts that every breakpoint is a cell edge, bit for bit, because an
interval rule is an open protocol and a rule that misplaced an end edge
would produce cells straddling two materials. So every cell lies in
exactly one interval: the mesh **refines** the geometry's region
partition, which is the gate the reference-solution plan requires of
this step.

The Mesher is the only construction path, in production and in the
tests: ``Mesher(g).partition(CellsByCount.uniform_width(8)).mesh``.
There is no ``Mesh1D(geometry, rule)`` shorthand. Quality measures, a
preview, adaptive refinement on a field (a flux gradient) and a protocol
for external meshers are the next members of the session, filed as
#539; the session exists now because they need it.


Interval rules and spacing rules
--------------------------------

.. list-table:: The interval rules of :mod:`orpheus.mesh.partition`
   :header-rows: 1
   :widths: 26 44 30

   * - Rule
     - Cells it places in :math:`[a, b]`
     - Refines as
   * - ``CellsByCount(n, spacing)``, with ``CellsByCount.uniform_width(n)``
       and ``CellsByCount.uniform_volume(n)``
     - :math:`n` cells, placed by the spacing rule
     - ``k * rule`` (``Refined``)
   * - ``CellsByMaxWidth(h, spacing)``
     - the fewest cells whose nominal widest cell is no wider than
       :math:`h`
     - ``k * rule`` (``Refined``)
   * - ``Refined(rule, k)``, spelled ``k * rule``
     - :math:`k` times the cells of ``rule``, by the same spacing;
       ``k * (m * rule)`` is ``(k m) * rule``
     - ``k * rule``
   * - ``CellEdges(edges)``
     - the edges written out, the end edges being the interval's
       breakpoints bit for bit; the geometry gives the measures
     - refused (``TypeError``): it has no spacing rule to place new edges

A spacing rule is the measure coordinate whose equal steps place the
cells. With :math:`T(r) = r^{p}` it places :math:`n` cells at

.. math::

   r_j = T^{-1}\!\left(T(a) + \tfrac{j}{n}\bigl(T(b) - T(a)\bigr)\right),
   \qquad j = 0, \dots, n,

with both end edges pinned to the breakpoints. ``EqualWidth`` steps in
:math:`T(r) = r` in every coordinate system; ``EqualVolume`` steps in the
coordinate system's own measure coordinate (:math:`r`, :math:`r^2`,
:math:`r^3`), where the measure is uniform. The two are one body with
one parameter, the exponent :math:`p`. When the spacing's coordinate is
the measure coordinate, the cells are equal shares of the interval's
measure and each is stored as the share :math:`m/n`, which is ERR-020's
fix in its present spelling; otherwise each volume is the geometry's
measure of the realised cell. There is no default spacing: a count
without one is refused (the user's ruling of 2026-09-25), so
``CellsByCount(8)`` does not silently mean equal volume.

**The refinement factor is a power of two.** The fine fractions are
:math:`j\,\mathrm{fl}(1/(kn))`; for :math:`k = 2^m` that equals
:math:`(j/k)\,\mathrm{fl}(1/n)` exactly, a power-of-two scaling, so every
coarse edge is a fine edge bit for bit. For any other :math:`k` they
differ by up to 2 ulp (`[M]` 3909 of 7176 cases at :math:`k = 3`, the
docstring of ``_parse_factor``), and cells that do not nest are not a
refinement. The same reason makes ``2 * CellsByMaxWidth(h, s)`` the
refinement and ``CellsByMaxWidth(h / 2, s)`` not: halving the bound can
give an odd count.

**The width bound is nominal.** ``CellsByMaxWidth`` bounds the width of
the widest cell as the spacing places it: stepping in :math:`r`, every
cell's nominal width is :math:`\mathrm{fl}((b - a)/n)`, and a realised
width differs from it by up to 2 ulp of :math:`b`; stepping in
:math:`r^2` or :math:`r^3` the cells narrow outward and the first cell
is the widest.


.. _mesh-contract-issue-495:

#495, fixed at its root
-----------------------

The retired per-region descriptor had two spellings of an equal-width
slab: ``"equal-volume"`` stored the exact share :math:`(b - a)/n`, while
``"uniform"`` placed its edges with ``np.linspace`` and recomputed each
volume from them, so the volumes of one slab interval were not equal to
each other: `[M]` on :math:`[0, 3]`, 3, 5, 5 and 3 distinct volumes at
:math:`n = 5, 7, 9, 11` (the pre-carve reading recorded in the gate's
docstring). The two spellings described one mesh, and one of them was
wrong. The repair is not a patch to ``"uniform"``: on a slab
:math:`T(r) = r` is both the width coordinate and the measure
coordinate, so ``EqualWidth`` and ``EqualVolume`` are one body with
:math:`p = 1`, both store the share, and they give one mesh. The gate
``TestIssue495Mesh`` in ``tests/gates/mesh/test_mesher.py`` asserts that
``uniform_width(n)`` and ``uniform_volume(n)`` build equal meshes on
four slabs at every :math:`n` from 1 to 64 and at 100, 127, 255 and 1000,
and that they differ at every :math:`n \ge 2` on a cylinder and a sphere,
where the two coordinates differ.


.. _mesh-contract-refuted:

What was tried, and why it was refuted
--------------------------------------

The design went through the candidates below before the one described
above (candidates 1 to 4 for the 1-D mesh, 5 to 9 for the declared laws,
10 for what the geometry declares);
each is recorded with the structural reason it failed, so that a later
session does not re-attempt it.

1. **A free-standing measured partition.** Step 3a (``2c62f9f2``)
   shipped a ``Partition`` value holding the edges and the measures of
   each interval. `[REFUTED 2026-09-29]` by the review of that commit:
   the value held measures without the coordinate system that gives
   them meaning. `[M]` a cylinder's equal-volume partition was accepted
   by a slab with the same breakpoints, and
   ``Partition(([0, 1],), ([42.0],))`` was accepted. The fact that
   survives: no measure exists apart from its geometry. ``Partition``
   retired; the mesh stores the cells.
2. **A three-stage Mesher**, ``Mesher(geometry)``,
   ``.partition(rule)``, ``.mesh(cells)``, the user's first answer to
   that review. `[REFUTED 2026-09-29]` as a separate object in 1-D: it
   held nothing but the geometry, and the partition *is* the mesh, so
   the three stages collapse to one function of (geometry, rule).
3. **The Mesher as a session**, the user's second answer: the mesher
   builds a mesh it can check for quality, refine, and later adapt to a
   field, and ``.mesh`` returns it; it is the seam for a front end. This
   one landed. What changed is that the object now holds state (the
   current mesh) and mesh-to-mesh operations (refine, adapt) that are
   functions of neither the geometry nor the rule alone, which is what
   the second candidate lacked.
4. **A mesh that stores its geometry**, ``Mesh1D(geometry, partition)``,
   the specification's shape for this step. Superseded by the bare
   constructor, for the reason measured above: the mesh needs the
   coordinate system and the breakpoints, not the geometry.
5. **Four required fields on** ``Mesh2D``, ``bc_xmin``, ``bc_xmax``,
   ``bc_ymin`` and ``bc_ymax`` with their ``None`` defaults removed.
   `[REFUTED 2026-09-29]` by the user's ruling for step 3c: a solid
   :math:`(r, z)` mesh would then have to declare a law on its axis
   :math:`r = 0`, which is not a boundary, or keep ``None`` there
   meaning "no face here", a second meaning of ``None`` beside the
   retired "use the default". The per-face mapping has neither problem:
   the axis is simply not a key. The fact that survives: in 2-D, as in
   1-D, the set of faces is derived from the coordinate system, so the
   declaration is keyed by the derived faces, not by fixed slots.
6. **Keeping** ``None`` **on** ``Mesh2D`` **and on the axes**, with only the
   entries' ``boundary_condition=`` fill retired and the resolver's
   reflective default kept as the one convention. This was the scope
   question of step 3c. `[REFUTED 2026-09-29]` by the user's ruling
   that ``None`` retires as a boundary declaration everywhere: under
   this candidate the method, not the declaration, decides what an
   unstated face is, so a mesh cannot be read as a problem on its own
   (:ref:`mesh-contract-no-default-law`).
7. **A default law on** ``pwr_pin_2d`` (the factory used to build its
   mesh with every face ``None``, which the fixed-source entries read as
   vacuum and the eigenvalue entry as reflective). Refused in the design
   of step 3c: the factory has no knowledge of whether its cell is a
   lattice member or isolated, so its ``law`` keyword is required.
8. **A local rename of the two face-law spellings, with their
   unification filed as an issue.** Before the review of step 3c,
   ``Mesh1D.face_laws`` was a positional tuple (inner face first) and
   ``Mesh2D.face_laws`` a read-only mapping keyed by face name, and
   ``boundary_faces`` meant positions on one and names on the other
   (`[M]` the elegance review: ``zip(m2.boundary_faces, m2.face_laws)``
   paired names with names, in silence). `[REFUTED 2026-09-30]` by the
   user's ruling: a rename would leave one concept in two spellings,
   the stop signal of Cardinal Rule 2, so both meshes store one
   ``FaceLaws`` derived by one inventory rule. The 2-D mapping was also
   unpicklable, which the step-5 cache could not have stored.
9. **A law parameter on the named cells.**
   ``wigner_seitz_pin_cell`` and ``pwr_slab_half_cell`` took an
   overridable ``boundaries=`` (default white, and reflective on both
   faces). `[REFUTED 2026-09-30]` by the user's ruling that a named
   cell's law is part of its model: the Wigner–Seitz cell is the
   cylindricalised lattice cell with isotropic (white) re-entry, and
   the half-cell's two faces are symmetry planes of the lattice
   (reflective). Two alternatives were refused with it: requiring the
   law (the name already fixes it) and keeping the overridable default
   (a default a caller can inherit without seeing it). Another law is a
   different body, built with ``Domain.cylinder`` or
   ``Domain.slab``; `[M]` 2 test sites overrode the law
   before the ruling. The wave-2 carve kept the ruling and moved its
   statement: the Wigner–Seitz cell carries the tag ``0`` and the white
   closure is its consumer's binding, and the half-cell carries two
   mirror decks.
10. **A boundary model on the geometry**: a ``BC`` tag naming a kind and
    its parameters, or a typed ``BoundaryTraceLaw`` (the seven registered
    laws and their sum and scaling), declared per boundary point.
    `[REFUTED 2026-10-24]` by the wave-2 carve, for the question *what
    does a geometry declare at a face?*: the declaration mixed the two
    ways a domain closes a face. A domain that continues across a face
    (a mirror, a translation) is an isometry with no parameter, a fact
    of the shape; a domain that ends at a face needs an exterior model,
    the transport layer's affine wall condition, which the geometry layer
    may not import. The string registries that carried the declaration
    to the methods also disagreed with the realizers they fed (`[M]` the
    carve specification, section 1.6, at the base tip: SN's registry
    admitted two tags while its realizer realized six laws). The fact it
    establishes: the geometry declares
    a deck or an integer tag per face, and the model is bound to the tag
    where the method is known, with one realizer table per method that
    answers admission and realization together
    (:ref:`domain-face-role`; the retired names and their
    successors are in :ref:`bc-wave2-crosswalk`).

Two smaller decisions went the same way. Bit identity of the
equal-volume edges with the retired subdivision helper was dropped in
favour of the one measure (0 of 414 captured intervals moved). The fixed
8-ulp volume band became :math:`2p + 5` once the sphere's measured
worst case sat within 0.38 ulp of it.


What the mesh layer does not carry
----------------------------------

* The inner surface of a hollow radial axis has no trace slot on
  :class:`~orpheus.mesh.axis.RadialAxisMesh`. The axis carries the
  declared inner tag as ``role_inner`` and its trace inventory does not
  list it; the S\ :sub:`N` and diffusion realizer tables admit only the
  unit specular wall at that site, the cavity their closures compute,
  and refuse every other condition with ``Refused(PLUMBING, #511)``
  (:ref:`hollow-inner-law`).
* A ``Mesh2D`` has no geometry value to be built from, so no Mesher
  builds it.
* A cache keyed on the mesh's digest. The digest exists
  (:ref:`content-identity`); no code in the tree
  stores an entry under it, and the specification that composes it with
  the materials, the question and the source is #405's.
* Quality, preview, adaptation and external meshers are #539.


The gates
---------

``tests/gates/mesh/test_mesh1d.py`` carries the constructor's laws
(``TestConstructionLaws``, ``TestTheVolumeLaw`` with the band and the
wrong-coordinate control, ``TestTheValue`` for equality,
and ``TestTheRetirements`` for the retired fields and constructors);
``tests/gates/transport/test_realize_boundary_fills_no_default.py`` carries
the transport half of step 3c's retirement (``realize_boundary`` completes no
declaration by default); ``tests/gates/sn/solve/test_no_entry_takes_a_boundary_condition.py``
carries the S\ :sub:`N` half of that retirement: no S\ :sub:`N` entry takes
a singular ``boundary_condition`` (the declared conditions travel as the
keyword ``boundary_conditions``, keyed by tag), and the fill helper is gone.
``tests/gates/mesh/test_mesh2d_face_roles.py`` carries the face roles
(``test_the_inventory`` against hand-written 2-D inventories,
``TestRefusals``, the storage in inventory order,
``TestTheOneElementParser``, a route gate that every declaration of the
five classes calls the one element parser; ``TestTheOneInventoryRule``,
that both meshes name the same first-axis faces and both constructors
ask ``face_inventory``; and ``TestFaceRoles`` for the value's order,
immutability, content equality (equal to another ``FaceRoles`` of the
same items in any order, and not to a plain ``dict``) and pickle round
trips of the value and of both meshes).
``tests/gates/geometry/test_geometry_faces.py`` carries the geometry's
half: ``TestTheOneInventoryRule``, the rule ``face_inventory`` itself in
one, two and three dimensions, and ``TestTheNamedCells``, that the two
named cells take no role keyword and carry their model's roles: a tag on
the Wigner–Seitz cell's outer surface, two mirror decks on the half-cell.
``tests/gates/mesh/test_face_roles.py`` carries the parse
(``TestFaceRolesOver``: the inventory rule, the deck admission per axis
and chart, the pairing closure, the ``bool`` refusal), the storage of a
role in both meshes and the mesh's symmetry
(``TestTheSymmetryIsTheGeometrys``), and the structural row that
``FaceLaws`` and ``orpheus.mesh.face_laws`` no longer exist.
``tests/gates/mesh/test_axis_adapter_laws.py`` carries the axes
(``TestTheAxisRoles``: an omitted role and a non-role refused on both
axis classes, the default-filling verb gone, the role table is the roles
given; ``TestTheRoundTrip`` through the adapter in one and two
dimensions), and ``test_axes_declared_laws_are_taken_verbatim`` in
``tests/gates/sn/solve/test_d3_admission.py`` checks, face by face,
that the S\ :sub:`N` entry realises a mixed declaration (a mirror deck
beside a vacuum tag) on a 3-D axis tuple as declared.
``tests/gates/mesh/test_mesher.py`` carries the session (``TestTheLift``:
every cell in exactly one interval, one rule meaning that rule on every
interval; ``TestRefine``; ``TestEveryBreakpointIsAnEdge``, whose stub
rules miss their interval and are refused; ``TestSessionRefusals``;
``TestIssue495Mesh``). ``tests/gates/geometry/test_coord.py`` carries the
measure (``TestTheOneMeasure``: the measure is ``c * diff(T(edges))``,
the measure coordinate, a geometry
asking it) and the witness that the tests' oracle of it is written once
(``TestTheMeasureOracleHasOneHome``, the oracle being
``tests/gates/geometry/_measure.py``). ``tests/gates/mesh/test_partition.py``
carries the rules and the route of the measure through them
(``TestTheOneMeasure``, every mesh reader asks it; ``TestNesting``,
``TestSumLaw``, ``TestEqualVolume``, ``TestEqualWidth``,
``TestIssue495``, ``TestRefinement``, ``TestRefinementRefusals``,
``TestMaxWidthCount``, ``TestRuleRefusals``, ``TestCellEdges``).
``TestMeshingAGeometry`` in
``tests/gates/mesh/test_mesher.py`` meshes named
geometries the way production does, and holds four of the six tests
that catch ERR-020; the other two are
``TestEqualVolume::test_measures_are_the_interval_measure_over_n`` and
``TestEqualVolume::test_each_interval_takes_its_own_share`` in
``test_partition.py``.


