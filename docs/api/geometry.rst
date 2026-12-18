Geometry Infrastructure
========================

The :mod:`orpheus.geometry` package is the geometry layer: the shapes,
the coordinate systems and the boundary declarations of a problem, with
no discretisation. It holds four things:

* :class:`~orpheus.geometry.structured_geometry.StructuredGeometry`: the
  1-D layered geometry (a coordinate system, breakpoints, one material id
  per interval and one boundary role per boundary point), a pure shape and
  boundary description that carries no cell counts. Reference solvers
  consume it directly.
* :class:`~orpheus.geometry.coord.CoordSystem` and the volume and area
  formulas of each coordinate system (:mod:`orpheus.geometry.coord`).
* :mod:`orpheus.geometry.deck`: the face roles, a deck or an integer
  boundary tag.
* :mod:`orpheus.geometry.transformation`: rigid motions of
  :math:`\mathbb{R}^d` and permutations.

The mesh, which divides a geometry's intervals into cells, is an overlay
on the geometry and lives in its own package, :mod:`orpheus.mesh`,
documented on :doc:`/api/mesh`. The dependency runs one way:
:mod:`orpheus.mesh` imports :mod:`orpheus.geometry`, and nothing in
:mod:`orpheus.geometry` imports :mod:`orpheus.mesh`
(:file:`tests/gates/test_layer_imports.py` enforces it; the layer
assignment is :ref:`architecture-layering`).

.. contents::
   :local:
   :depth: 2


Design Principles
-----------------

**Coordinate-aware volumes and surfaces.**
All geometric quantities route through
:mod:`orpheus.geometry.coord`, which dispatches on a
:class:`~orpheus.geometry.coord.CoordSystem` enum
(``CARTESIAN``, ``CYLINDRICAL``, ``SPHERICAL``). This keeps the
physics solvers coordinate-agnostic — the same
:func:`~orpheus.sn.solver.solve_sn` entry point handles slab,
cylinder, and sphere without branching on geometry.

**Boundary role declaration and deferred binding.**
A boundary is declared in two phases: the geometry *declares* a role per
face, and a problem *binds* each tag to a condition at construction. The
geometry layer provides the roles (:ref:`geometry-face-roles` below): a deck
(:class:`~orpheus.geometry.deck.MirrorDeck`,
:class:`~orpheus.geometry.deck.TranslationDeck`), which says the domain
continues across the face, or an integer tag, which says the domain ends
there. A geometry names no response: it holds no albedo, no kind string and
no law. The meshes of :doc:`/api/mesh` store one role per boundary face:
:class:`~orpheus.mesh.structured.Mesh1D` has ``face_roles``, keyed by face
name (``xmin`` and ``xmax``, or ``xmax`` alone on a solid cylinder or
sphere); :class:`~orpheus.mesh.structured.Mesh2D` has ``face_roles`` over its
faces ``xmin``, ``xmax``, ``ymin``, ``ymax`` (no ``xmin`` on a solid
:math:`(r, z)` mesh). Both are one value,
:class:`~orpheus.mesh.face_roles.FaceRoles`. A
:class:`~orpheus.geometry.structured_geometry.StructuredGeometry`, both
meshes and the S\ :sub:`N` axis primitives refuse ``None``, through one
parser, :func:`~orpheus.geometry.deck.parse_face_roles`, because a
declaration states the problem and a default is a method's. No method fills
an unstated face (:ref:`structured-geometry-no-default-law`).

The condition of an integer tag is a
:class:`~orpheus.transport.boundary_conditions.WallCondition` (a wall's cone
coordinates, the response network of the transport layer) bound by the
problem. Each method owns a realizer table (``SN_REALIZERS``,
``DIFFUSION_REALIZERS``) that admits a declaration, realizing it as the
method's operator, or refuses it with the axis and the issue that tracks the
refusal. The admission matrix and the realization are on
:doc:`/theory/foundations/boundary_conditions`.


.. _geometry-face-roles:

Face Roles
----------

A geometry names no boundary response. Each face of a
:class:`~orpheus.geometry.structured_geometry.StructuredGeometry` carries a
*role*, a deck or an integer tag (``face_roles``). A deck
(:class:`~orpheus.geometry.deck.MirrorDeck`,
:class:`~orpheus.geometry.deck.TranslationDeck`) says the domain continues
across the face; an integer is a boundary tag whose condition a problem binds
later, in :mod:`orpheus.transport.boundary_conditions`. The boundary-condition
tag ``BC`` and the typed law package ``orpheus.geometry.boundary`` retired in
the wave-2 carve (WF2.4).

.. code-block:: python

   from orpheus.geometry import StructuredGeometry
   from orpheus.geometry.deck import MirrorDeck
   from orpheus.geometry.face import Face
   from orpheus.mesh import CellsByCount, Mesher

   # A mirror on the left face, boundary tag 0 on the right face.
   geom = StructuredGeometry.slab((0.0, 10.0), (0,), left=MirrorDeck(), right=0)
   mesh = Mesher(geom).partition(CellsByCount.uniform_width(20)).mesh
   assert dict(mesh.face_roles) == {Face.parse("xmin"): MirrorDeck(), Face.parse("xmax"): 0}
   assert mesh.outer_role == 0


Coordinate Systems
------------------

:mod:`orpheus.geometry.coord` defines the
:class:`~orpheus.geometry.coord.CoordSystem` enum and the
coordinate-aware volume / surface primitives:

* ``compute_areas_1d(coord, edges)``
* ``compute_volumes_2d(coord, edges_x, edges_y)``

All three dispatch on ``coord`` and return NumPy arrays sized to
match the mesh. The 1-D spherical volume formula,

.. math::

   V_i = \frac{4\pi}{3}\bigl(r_{i+1}^3 - r_i^3\bigr),

and the cylindrical formula,

.. math::

   V_i = \pi\bigl(r_{i+1}^2 - r_i^2\bigr),

are the standard shell / annulus expressions. The surface arrays
return :math:`4\pi r^2` (spherical) or :math:`2\pi r` (cylindrical,
per unit height) at each edge — these drive the :math:`\Delta A /
w_m` redistribution factor in the curvilinear SN sweeps (see
:ref:`theory-discrete-ordinates`).

Each coordinate system also declares the angular chart
:math:`(\mu, \varphi)` a function on phase space reads its direction in,
:attr:`CoordSystem.angular_chart
<orpheus.geometry.coord.CoordSystem.angular_chart>`, an
:class:`~orpheus.geometry.coord.AngularChart` over the columns of the local
direction frame (the theory, with why the sphere declares no azimuth
reference: :ref:`structured-geometry-angular-chart`).

.. automodule:: orpheus.geometry.coord
   :members:
   :undoc-members:
   :show-inheritance:
   :noindex:


Structured geometry
-------------------

A :class:`~orpheus.geometry.structured_geometry.StructuredGeometry`
is the pure shape of a 1-D problem: its coordinate system ``coord``
(a :class:`~orpheus.geometry.coord.CoordSystem` member), its
``breakpoints`` :math:`r_0 < \dots < r_R` (stored bit for bit as given),
one material id per interval in ``mat_ids``, and one role per boundary
point in ``face_roles`` (a deck or an integer tag; ``None`` is refused). The boundary points are derived, not
declared: two on a slab, the outer surface alone on a solid cylinder or
sphere (whose centre is an interior point and carries no role), inner
and outer on a hollow one. It carries **no** cell counts. The reasons
for each of these choices are on
:doc:`/theory/foundations/structured_geometry`. Reference solution generators (``CharacteristicDerivation``, ``MomentSpace``,
``Spectrum``, ``BasisSpace``) consume it directly, because they need no
mesh; the discrete production solvers consume the
:class:`~orpheus.mesh.structured.Mesh1D` that a
:class:`~orpheus.mesh.mesher.Mesher` builds from it (the construction
path is on :doc:`/api/mesh`). The named-face constructors
``StructuredGeometry.slab(breakpoints, mat_ids, left=, right=)``,
``cylinder`` and ``sphere`` (``outer=``, and ``inner=`` exactly when the
body is hollow), ``uniform_boundary(coord, breakpoints, mat_ids, role)``
and ``from_homogeneous(width, boundary)`` name each boundary point's role
at the call site.

A configuration published as thicknesses is built with
:meth:`StructuredGeometry.from_thicknesses
<orpheus.geometry.structured_geometry.StructuredGeometry.from_thicknesses>`,
the left fold :math:`r_{k+1} = r_k + t_k`. Two conventional PWR shapes
ship as :class:`StructuredGeometry` classmethods:

* :meth:`StructuredGeometry.pwr_slab_half_cell
  <orpheus.geometry.structured_geometry.StructuredGeometry.pwr_slab_half_cell>`
  — Cartesian 3-region (fuel / clad / coolant) half-cell starting at
  the symmetry plane :math:`x = 0`. Both faces are
  :class:`~orpheus.geometry.deck.MirrorDeck` faces, and that is part of the
  model (both are symmetry planes of the lattice), not a parameter.
* :meth:`StructuredGeometry.wigner_seitz_pin_cell
  <orpheus.geometry.structured_geometry.StructuredGeometry.wigner_seitz_pin_cell>`
  — cylindrical Wigner--Seitz equivalent pin cell. The square unit
  cell of side *pitch* is replaced by a cylinder of equal
  cross-sectional area, :math:`r_{\rm cell} = {\rm pitch} /
  \sqrt{\pi}`. The outer face is tag ``0``, and the model binds that tag
  to ``WallCondition.white()``: isotropic re-entry is what maps the lattice
  to one cylindrical cell. The geometry names no response, so the binding is
  made where the method is known, not here.

Neither named cell takes a role: the half-cell's two faces are mirror
decks, and the pin cell's outer face is tag ``0``. The same stack under other
faces is a different body, built with ``StructuredGeometry.slab`` or
``StructuredGeometry.cylinder``.

**Material ID convention:**
``2 = fuel``, ``1 = clad``, ``0 = coolant / moderator``. This
ordering matches the synthetic cross-section library used by the
L0 / L1 verification suites.

.. automodule:: orpheus.geometry.structured_geometry
   :members:
   :undoc-members:
   :show-inheritance:
   :noindex:

Orbit spaces, lines and chords
------------------------------

The geometric kernel of a 1-D geometry
(:doc:`/theory/foundations/chart_and_chord`). A coordinate system is read
as the orbit space of space by its symmetry group :math:`G_c`,
``RealSpace(3).quotient(group_of(coord, 1))``, a
:class:`~orpheus.geometry.manifold.Quotient`; every datum of the 1-D problem is derived from it and from
its group, a :class:`~orpheus.geometry.symmetry.Realization`: the orbit
coordinate, the membership of a rigid motion in :math:`G_c`
(``contains_element``), the isotropy at the singular stratum, the measure
and its density (the orbit volume, equal to
:meth:`CoordSystem.measure_density <orpheus.geometry.coord.CoordSystem.measure_density>`,
the derivative of the one measure and the area of a level set) and the
projected speed :math:`|P\Omega|`
(:meth:`~orpheus.geometry.symmetry.Realization.projected_speed`).

The G-spaces are a closed sum of two kinds:
:class:`~orpheus.geometry.manifold.PointSpace`, whose points are points of
the space the motions act on, and
:class:`~orpheus.geometry.manifold.OrientedLines`, the oriented lines of
:math:`\mathbb{R}^3` (the one instance
:data:`~orpheus.geometry.manifold.ORIENTED_LINES`), each with its own
``quotient``. Their orbit spaces share the head
:class:`~orpheus.geometry.manifold.OrbitSpace` (a base, a group and the
name ``base/by``). The orbit space of a point space is a
:class:`~orpheus.geometry.manifold.Quotient`, built by the arm its base
names once: :class:`~orpheus.geometry.manifold.FlatQuotient` on
:math:`\mathbb{R}^d` (a flat section and its chamber),
:class:`~orpheus.geometry.manifold.SphereQuotient` on the sphere (the level
set of the flat one, for every group, the trivial one included, with the
orbit barycentre), and :class:`~orpheus.geometry.manifold.TrivialQuotient`
for the trivial group on a base no derivation reads (the circle, the
interval, the ball, which it maps onto themselves). The orbit space of the lines is a
:class:`~orpheus.geometry.manifold.LineQuotient`, a bundle over the
directions whose fibre over a direction,
:meth:`~orpheus.geometry.manifold.LineQuotient.over`, is a
:class:`~orpheus.geometry.manifold.LineFibre`: the impact plane modulo the
direction's isotropy and the projected translations, with its coordinates,
its representative lines and the density of the invariant measure on
lines, read in the :class:`~orpheus.geometry.manifold.ImpactAxes` of the
plane. The fibre answers for the direction asked: the direction
quotient's :meth:`~orpheus.geometry.manifold.Quotient.carry` gives the
motion onto the chamber, and
:meth:`~orpheus.geometry.manifold.Quotient.representative` the point there.

:class:`~orpheus.geometry.line.Line` is a batch of
oriented lines in Plücker coordinates.
:class:`~orpheus.geometry.chord.ConcentricPartition` is the level sets
:math:`c = r_0 < \dots < r_n` of the orbit coordinate posed in space by a
rigid motion, built from a coordinate system and its breakpoints by
:meth:`~orpheus.geometry.chord.ConcentricPartition.of`; its
:meth:`~orpheus.geometry.chord.ConcentricPartition.image` is the image of
a line in the orbit space
(:class:`~orpheus.geometry.chord.RadialImage`, which forms every
half-chord from its exact level by
:func:`~orpheus.geometry.chord.half_chord`, or
:class:`~orpheus.geometry.chord.AxialImage`), its
:meth:`~orpheus.geometry.chord.ConcentricPartition.chord` returns a
:class:`~orpheus.geometry.chord.Chord` of each line, given each line's
exact level where the caller knows it (slots, lengths, crossings, and
:attr:`~orpheus.geometry.chord.Chord.transits`, the
:class:`~orpheus.geometry.chord.Transits` of each line, its maximal runs
inside the domain with their walls), and its
:meth:`~orpheus.geometry.chord.ConcentricPartition.region_containing`
locates a bare orbit coordinate, inner-owns on :math:`[r_0, r_n]`, with
the exteriors as the out-of-range codes :math:`n` and :math:`n + 1`. The
directions at a point and the line box with its shapes are the closed
references' own (``orpheus.derivations.common.body_forms``), not the
geometry package's.

The orbit-space classes below are rendered with explicit member lists and
without ``:show-inheritance:``: their bases are generic
(``OrbitSpace(ABC, Generic[_B])``), and the members named are the ones the
theory page cites.

.. autoclass:: orpheus.geometry.manifold.OrbitSpace
   :members: name

.. autoclass:: orpheus.geometry.manifold.PointSpace
   :members: quotient, acting_dimension

.. autoclass:: orpheus.geometry.manifold.Quotient
   :members: section, carry, representative, coordinates, isotropy, is_direction_set

.. autoclass:: orpheus.geometry.manifold.FlatQuotient
   :members: orbit_volume, angular_chart

.. autoclass:: orpheus.geometry.manifold.SphereQuotient
   :members: barycentre, orbit_barycentres

.. autoclass:: orpheus.geometry.manifold.TrivialQuotient

.. autoclass:: orpheus.geometry.manifold.OrientedLines
   :members: quotient, line, columns

.. autoclass:: orpheus.geometry.manifold.LineQuotient
   :members: over, spatial, direction_factor

.. autoclass:: orpheus.geometry.manifold.LineFibre
   :members: lines, density, coordinates

.. autoclass:: orpheus.geometry.manifold.ImpactAxes
   :members: at, carried_by

.. automodule:: orpheus.geometry.line
   :members:
   :show-inheritance:
   :exclude-members: Line

.. The ``shape`` property is excluded: indexed, it collides with
   ``Axis.shape`` for every unqualified ``shape`` cross-reference the api
   pages already carry (``more than one target found``, `[M]` 2026-10-05).

.. autoclass:: orpheus.geometry.line.Line
   :members:
   :show-inheritance:
   :exclude-members: shape

.. automodule:: orpheus.geometry.region_partition
   :members:
   :show-inheritance:

The domain
----------

:class:`~orpheus.geometry.domain.Domain` is a box in an orbit space with its region partition, one material per region and
one role per face; its faces, its deck group and its symmetry are derived from those four fields and never stored. The theory
is :ref:`domain-the-domain`.

.. automodule:: orpheus.geometry.domain
   :members:
   :show-inheritance:

.. automodule:: orpheus.geometry.chord
   :members:
   :show-inheritance:

Decks and the colouring symmetry
--------------------------------

A boundary face is either glued to a face of the same domain by a rigid
motion, a *deck transformation*, or it is a *response* face, declared by
an integer tag whose meaning the transport method supplies. The decks are a
closed sum type, :data:`~orpheus.geometry.deck.DeckTransformation`, of
:class:`~orpheus.geometry.deck.MirrorDeck` and
:class:`~orpheus.geometry.deck.TranslationDeck`; the other four isometry
classes are named, with the machinery that mints each, in
:data:`~orpheus.geometry.deck.DEFERRED_DECKS`. A deck carries no fields:
the face supplies the plane and the partner, and
:func:`~orpheus.geometry.deck.pairing_of` derives the
:class:`~orpheus.geometry.deck.FacePairing` a realizer reads.

:func:`~orpheus.geometry.colouring.colouring_symmetry` computes the
symmetry of a slab's material partition with its face roles: the face
isometries that map the breakpoints onto themselves (each compared by the
one convention :func:`~orpheus.geometry.colouring.coordinates_agree`, 64 ulp at
the partition's scale), the material ids exactly and the face roles onto
equal roles.

.. automodule:: orpheus.geometry.deck
   :members:
   :show-inheritance:

.. automodule:: orpheus.geometry.colouring
   :members:
   :show-inheritance:

The typed face
--------------

:class:`~orpheus.geometry.face.Face` is a face of an axis-aligned box, an
axis index and an outward sign, compared by value. Its axis indexes the
section's coordinates and is never a column of :math:`\mathbb{R}^3` (the frame
law is on :doc:`/theory/foundations/domain`). The axis letters it names its
faces by are ``orpheus.geometry.coord.AXIS_NAMES``.

.. automodule:: orpheus.geometry.face
   :members:
   :show-inheritance:

The group with translations and its section
-------------------------------------------

:class:`~orpheus.geometry.symmetry.Realization` is a closed subgroup of the rigid motions of dimension at most 3
(continuous translations, a lattice, a rotation part with a pitch and a finite part), refused when its action is not
polar. :class:`~orpheus.geometry.spatial_group.Section` is the flat section of such a group and its reflection group,
and :func:`~orpheus.geometry.spatial_group.group_of` reads a coordinate word into the group it names. The theory is on
:doc:`/theory/foundations/manifolds`.

.. automodule:: orpheus.geometry.spatial_group
   :members:
   :show-inheritance:

The orbit volume
----------------

:class:`~orpheus.geometry.orbit_volume.OrbitVolume` is the density :math:`c\,T'(r)` of Lebesgue measure on the orbit space
of a group acting on :math:`\mathbb{R}^d`, derived from the group by
:attr:`FlatQuotient.orbit_volume <orpheus.geometry.manifold.FlatQuotient.orbit_volume>` (the derivation is
:ref:`manifold-orbit-space-key`).

.. automodule:: orpheus.geometry.orbit_volume
   :members:
   :show-inheritance:

Rigid motions and permutations
------------------------------

:class:`~orpheus.geometry.transformation.RigidMotion` is an isometry
:math:`x \mapsto Qx + t` of :math:`\mathbb{R}^d`, a content value since
#405 P3 step 2c: equal linear parts and translations are one motion, one
hash and one memo key. :class:`~orpheus.geometry.transformation.Permutation`
is the action such a motion induces on a finite point set.

.. automodule:: orpheus.geometry.transformation
   :members:
   :show-inheritance:

The geometric extent
--------------------

:class:`~orpheus.geometry.extent.GeometryExtent` ``(interval)`` is the
coordinate of a critical-size question: the width of one interval of a
:class:`~orpheus.geometry.structured_geometry.StructuredGeometry`, in cm,
every interval outside it translated outward. It is an opaque key an
:class:`~orpheus.numerics.question.Eigen` holds, resolved against its
geometry by the reference specification; its chart (zero, physical value,
admissible range) is read by the mode law of #529. The theory is
:ref:`structured-geometry-specification-coordinates`.

.. automodule:: orpheus.geometry.extent

.. autoclass:: orpheus.geometry.extent.GeometryExtent
   :members: resolve
