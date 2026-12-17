.. _theory-chart-and-chord:

=========================================================================
Orbit spaces, lines and chords — the geometric kernel of a 1-D geometry
=========================================================================

.. contents:: Contents
   :local:
   :depth: 2


.. Machine header — the ``nexus-meta`` schema for this page (PROVISIONAL).

.. dropdown:: Machine header — ``nexus-meta`` schema (PROVISIONAL)
   :color: muted

   .. code-block:: yaml

      module: geometry
      concept: orbit space of a 1-D coordinate system, line, chord, exact level of a line's image, measure density, oriented lines as a G-space, line quotient and its fibre over a direction, line measure, Cauchy's law
      role: "the spatial geometry a 1-D problem keeps: the coordinate c of a coordinate system as the orbit coordinate of R^3 modulo its symmetry group G_c, the density of its one measure (the area of a level set), oriented lines in Plücker coordinates, the chord of a line through the level sets of c solved once in the orbit space, every half-chord formed from the image's exact level, point location, the oriented lines as a G-space of their own and their orbit space as a bundle over the directions whose fibre over a direction is an orbit space of the impact plane, the invariant measure on lines read off that fibre and gated by Cauchy's law; the references' own closed forms of the directions at a point and of the line box"
      code: [orpheus.geometry.manifold, orpheus.geometry.symmetry, orpheus.geometry.spatial_group, orpheus.geometry.orbit_volume, orpheus.geometry.line, orpheus.geometry.chord, orpheus.geometry.coord, orpheus.derivations.common.body_forms]
      depends_on: [structured_geometry, manifolds]
      related: [collision_probability, boundary_conditions, characteristic]


Key facts
=========

- **A 1-D coordinate system is an orbit space of space.** The coordinate a
  1-D problem keeps, :math:`c(x)`, is :math:`x_0` on a slab, the distance
  to the axis on a cylinder and the distance to the centre on a sphere
  (:eq:`geometry-radial-coordinate`). Its symmetry group
  :math:`G_c = \{g \in E(3) : c \circ g = c\}` is the set of rigid motions
  the problem cannot tell apart, spelled
  :func:`group_of(coord, 1) <orpheus.geometry.spatial_group.group_of>`
  (``T_yz:O2_x``, ``T_z:Dinfh``, ``O3``), and :math:`c` is the orbit
  coordinate of the orbit space ``RealSpace(3).quotient(G_c)``, a
  :class:`~orpheus.geometry.manifold.Quotient`. Everything the 1-D problem
  reads of its coordinate is derived from that quotient: the orbit
  coordinate, a motion's membership in :math:`G_c`, the kept columns (the
  axes outside the translations :math:`U`) and their number :math:`d`,
  whether the coordinate is a distance (the section is folded at a wall),
  and the isotropy at the singular stratum. "Chart" on this page means the
  coordinate map of that orbit space, the orbit coordinate; no class
  carries the name (:ref:`chart-and-chord-chart`).
- **The measure has one density, and it is the area of a level set.**
  The orbit volume :attr:`FlatQuotient.orbit_volume
  <orpheus.geometry.manifold.FlatQuotient.orbit_volume>` and
  :meth:`CoordSystem.measure_density
  <orpheus.geometry.coord.CoordSystem.measure_density>` both read the
  derivative of the one definition, :math:`c_d\,d\,r^{d-1}`
  (:eq:`geometry-measure-density`): :math:`1`, :math:`2\pi r` and
  :math:`4\pi r^2`. Because the orbit coordinate has unit gradient, the
  coarea formula makes the same number the area of the level set
  :math:`c = r`, per unit transverse area on the slab and per unit height
  on the cylinder. A basis's mass matrix and a white wall's area both read
  it (:ref:`chart-and-chord-measure-density`).
- **A line is held in Plücker coordinates** (direction :math:`\Omega`,
  moment :math:`m = p \times \Omega`), so the base point it was built from
  is not part of it; its own parameter :math:`t` is measured from its
  foot, the point closest to the origin (:ref:`chart-and-chord-lines`).
- **The chord is solved once, in the orbit space.** Along a line the orbit
  coordinate obeys
  :math:`c(t)^2 = b^2 + \bigl(|P\Omega|(t - t^*)\bigr)^2` on the cylinder
  and the sphere (:eq:`geometry-line-crossing-law`), so every crossing is
  :math:`t^* \pm h_k/|P\Omega|` with the half-chord
  :math:`h_k = \sqrt{r_k^2 - b^2}`. Every 3-D length is an
  orbit-space length times the **obliquity** :math:`1/|P\Omega|`: one
  factor for the three charts, :math:`1`, :math:`1/\sin\theta` and
  :math:`1/|\mu|` (:eq:`geometry-cylinder-axial-factor`), with
  :math:`|P\Omega|` asked of the group
  (:meth:`Realization.projected_speed
  <orpheus.geometry.symmetry.Realization.projected_speed>`). Segment
  lengths are computed without cancellation
  (:eq:`geometry-chord-segment-lengths`) (:ref:`chart-and-chord-chord`).
- **Every half-chord is formed from the image's level.** A line stores
  :math:`b` through its moment, to an ulp, and near a tangency an ulp of
  :math:`b` is the whole half-chord. So
  :class:`~orpheus.geometry.chord.RadialImage` carries a level, a radius
  :math:`r_*` and the line's exact half-chord :math:`y_*` there, and every
  half-chord is :math:`\sqrt{(r - r_*)(r + r_*) + y_*^2}`. The default level
  :math:`(b, 0)` is the plain chord bit for bit; a caller that knows the
  pair passes it to :meth:`ConcentricPartition.chord
  <orpheus.geometry.chord.ConcentricPartition.chord>`, held to agree with
  :math:`b` to 64 ulp of :math:`r_*^2` (#590,
  :ref:`chart-and-chord-level`).
- **No point on a chord is ever located.** A segment carries its region
  from the crossing order: an inward crossing of :math:`c = r_k` enters
  region :math:`k-1`, an outward one region :math:`k`
  (:eq:`geometry-crossing-order`). A tangency is not a
  crossing; the centre is a stratum, not a surface. A bare orbit
  coordinate is located inner-owns on the closed domain
  :math:`[r_0, r_n]`. The exteriors are the out-of-range codes :math:`n`
  (inner) and :math:`n + 1` (outer), so indexing a per-region table with
  them raises instead of reading a material, and a line lying in a
  surface is typed as on that interface (:ref:`chart-and-chord-location`).
- **The oriented lines are a G-space of their own, and their orbit space
  is a bundle over the directions.** A line has no position in
  :math:`\mathbb{R}^3`, so the lines
  (:data:`~orpheus.geometry.manifold.ORIENTED_LINES`, an
  :class:`~orpheus.geometry.manifold.OrientedLines`) are acted on by the
  rigid motions without being a point space. Their orbit space under
  :math:`G_c` is a :class:`~orpheus.geometry.manifold.LineQuotient`, whose
  fibre over a direction :math:`\Omega`
  (:meth:`LineQuotient.over <orpheus.geometry.manifold.LineQuotient.over>`,
  a :class:`~orpheus.geometry.manifold.LineFibre`) is the impact plane
  :math:`\Omega^\perp` modulo the isotropy of :math:`\Omega` and the
  projected translations: an orbit space of the plane with 0, 1 or 2
  coordinates (:ref:`chart-and-chord-measure`).
- **The measure on lines is** :math:`\mathrm{d}A_\perp\,\mathrm{d}\Omega`,
  and its density on the fibre over :math:`\Omega` is the plane's orbit
  volume times the speed :math:`|P_{U^\perp}\Omega|`, the Jacobian of the
  unit cell of the translations projected onto the impact plane
  (:eq:`geometry-measure-on-lines`): :math:`2\pi b` on the sphere,
  :math:`2|P\Omega|` per unit height on the cylinder, :math:`|\Omega_x|`
  per unit area on the slab. A direction in the span of the translations
  is refused by name: a translation along each such line fixes it, so its
  stabiliser is not compact and it carries no measure per unit of
  :math:`U`. Cauchy's mean chord :math:`4V/S`
  (:eq:`geometry-cauchy-mean-chord`) is reproduced on the three rows to
  :math:`10^{-15}`, and the quadrature rule stays with the consumer
  (:ref:`chart-and-chord-measure`).
- **Cauchy's law is the gate of the line measure**
  (:eq:`geometry-line-domain`): the integral of a body's chord against the
  measure is :math:`4\pi` times the body's measure per unit of :math:`U`,
  on each of the 36 line quotients of the groups the spatial law admits
  (37 groups, less :math:`E(3)`, whose every line is fixed by a
  translation), within :math:`2 \times 10^{-6}` `[M]` 2026-12-16. The
  fibre's fold and range are the test's own; three in-process controls
  redden exactly the rows they must: the fold forced to 1 everywhere, the
  fold forced to 2 everywhere, and the speed dropped (21 of 36 rows, those
  with translations) (:ref:`chart-and-chord-line-domain`).
- **A transit is a maximal run of a line inside the domain**
  :math:`[r_0, r_n]` (:eq:`geometry-transits`): the slots in which every
  traversed slot has an interior region code; an untraversed slot never
  breaks a run, so only a hollow body's traversed cavity separates two,
  and a line makes at most two. Its walls are breakpoint indices
  (:math:`0` or :math:`n`), never positions; an absent transit carries the
  out-of-range codes (slot count :math:`S`, wall :math:`n + 1`); a tangency
  is not a crossing and a parallel line has none
  (:ref:`chart-and-chord-transits`).
- **The directions at a point, and the line box, are the references'
  closed forms.** :meth:`BodyForms.directions_at
  <orpheus.derivations.common.body_forms.BodyForms.directions_at>` returns
  :math:`S^2/\mathrm{Stab}(x)` as a box of measure-uniform coordinates with
  the constant density :math:`4\pi/|B|` (:eq:`geometry-directions-at`),
  and :attr:`BodyForms.line_box
  <orpheus.derivations.common.body_forms.BodyForms.line_box>` the line
  orbits as a box with the densities :math:`8\pi^2 b`,
  :math:`8\pi\sin^2\theta` and :math:`2\pi|\mu|`, the cylinder's second
  coordinate the polar angle (the user's ruling of 2026-10-06). Production
  has no successor of the direction box; its line measure is the fibre
  above, and a gate holds the two to each other within 4 ulp
  (:ref:`chart-and-chord-directions`, :ref:`chart-and-chord-line-domain`).
- **Rays are read from the point.** :meth:`ConcentricPartition.rays_from
  <orpheus.geometry.chord.ConcentricPartition.rays_from>` forms the chord of
  the lines through points of orbit coordinate :math:`c` from each line's
  exact level at the point, :math:`(c, c|\Omega_x|/|P\Omega|)`, and the
  point's parameter from the same level, so a point on a wall sits exactly
  on its crossing. Its :class:`~orpheus.geometry.chord.Rays` read the run
  ahead, the run to a distance, the run to the first wall and that wall,
  and the orbit coordinate along the ray from the point's own position
  (exactly :math:`c` at the point). The chord adds the lengths between two
  parameters, the line integral of a per-region field (exteriors void, the
  shape refused) and the cosine at a surface; the orbit space adds the
  region lengths of an impact parameter (:ref:`chart-and-chord-rays`).
- **A partition refines at a level and coarsens back.**
  :meth:`ConcentricPartition.refined_at
  <orpheus.geometry.chord.ConcentricPartition.refined_at>` puts an orbit
  coordinate :math:`c` among the breakpoints, so every line through the
  level crosses it at a slot end, and
  :meth:`~orpheus.geometry.chord.ConcentricPartition.coarsening` maps each
  region of a refinement onto the region of the partition it refines,
  refusing a partition that does not refine it
  (:ref:`chart-and-chord-refinement`).
- **Thirteen consumers, one of them production.** `[M]` 2026-12-16, an AST
  pass over the 415 ``.py`` files of ``orpheus/`` (absolute ``import`` and
  ``from`` statements, the collision-probability solver as the positive
  control): the modules outside the kernel that import
  ``orpheus.geometry.line``, ``orpheus.geometry.chord``, the line quotient's
  names from ``orpheus.geometry.manifold`` or the references'
  ``orpheus.derivations.common.body_forms`` are the eight modules of the
  characteristic reference, the Peierls reference's geometry, the
  F\ :sub:`N` sphere reconstruction, ``orpheus.derivations.common.kernels``,
  the flat-source collision-probability reference, and production
  ``orpheus.cp.solver``, which reads the line quotient's fibre over one
  direction and the chord. Every other chord, locator and measure on lines
  production computes is still its own spelling, counted in
  :ref:`chart-and-chord-deferred`.
- **Designs that do not work** (a squared crossing law for all three
  charts, the planar measure on lines, "grazing is derived on every
  chart", a directional point locator, re-solving each 3-D line's
  quadratic, a closed :math:`[0, R]` on a hollow body, a hand-written line
  chart beside the group, a line quotient as a subclass of the point
  quotient, its base as a second constructor field) are listed with the
  structural reason each fails (:ref:`chart-and-chord-refuted`).


.. _chart-and-chord-role:

Where the kernel sits
=====================

The modules live in :mod:`orpheus.geometry`, beside
:class:`~orpheus.geometry.transformation.RigidMotion` (the Euclidean group
:math:`E(3)` acting on points and on directions), and are numpy-only: no
transport vocabulary, no cross sections, no neutrons. They answer the
geometric questions every characteristic method asks of a 1-D body (where
a straight line enters and leaves each region, how long it stays, which
region a point is in, and how lines are counted). The reference code asks
them of the kernel; production collision probability reads its measure on
lines and its chords here, and the method of characteristics and Monte
Carlo answer them separately (:ref:`chart-and-chord-deferred` has the
census).

- ``orpheus.geometry.manifold`` holds the orbit spaces
  (:doc:`manifolds`). The head :class:`~orpheus.geometry.manifold.OrbitSpace`
  (the base, the group and the name ``base/by``) has two arms:
  :class:`~orpheus.geometry.manifold.Quotient`, the orbit space of a point
  space (a flat base or the unit sphere), whose orbit coordinate is the
  chart of this page, and :class:`~orpheus.geometry.manifold.LineQuotient`,
  the orbit space of the oriented lines
  :data:`~orpheus.geometry.manifold.ORIENTED_LINES`, with its fibre over a
  direction, :class:`~orpheus.geometry.manifold.LineFibre`. The G-spaces
  they quotient are a closed sum of two kinds,
  :class:`~orpheus.geometry.manifold.PointSpace` and
  :class:`~orpheus.geometry.manifold.OrientedLines`.
- ``orpheus.geometry.symmetry`` holds the group,
  :class:`~orpheus.geometry.symmetry.Realization`, which answers a motion's
  membership (``contains_element``), its translation and transverse axes
  and the projected speed
  :meth:`~orpheus.geometry.symmetry.Realization.projected_speed`, with the
  one scaled norm :func:`~orpheus.geometry.symmetry.scaled_norm`.
  :func:`~orpheus.geometry.spatial_group.group_of` names the group of a
  coordinate word, and the orbit volume is
  :class:`~orpheus.geometry.orbit_volume.OrbitVolume`. The density of the
  measure is also :meth:`CoordSystem.measure_density
  <orpheus.geometry.coord.CoordSystem.measure_density>` in
  :mod:`orpheus.geometry.coord`, beside the measure it differentiates.
- :mod:`orpheus.geometry.line` holds :class:`~orpheus.geometry.line.Line`.
- :mod:`orpheus.geometry.chord` holds
  :class:`~orpheus.geometry.chord.ConcentricPartition` (the level sets
  :math:`c = r_0 < \dots < r_n` of a spatial orbit space's coordinate,
  posed in space), the two images of a line in the orbit space,
  :class:`~orpheus.geometry.chord.RadialImage` and
  :class:`~orpheus.geometry.chord.AxialImage` (answered by
  :meth:`ConcentricPartition.image
  <orpheus.geometry.chord.ConcentricPartition.image>`), the one spelling of
  a half-chord :func:`~orpheus.geometry.chord.half_chord`,
  :class:`~orpheus.geometry.chord.Chord` (the answer for a batch of lines),
  :class:`~orpheus.geometry.chord.Crossings`,
  :class:`~orpheus.geometry.chord.Transits`,
  :class:`~orpheus.geometry.chord.Rays` (the chord read from points) and
  :func:`~orpheus.geometry.chord.region_half_lengths` (the orbit-space
  lengths of an impact parameter).
- ``orpheus.derivations.common.body_forms`` is not the kernel: it holds the
  references' own closed forms of the three bodies,
  :class:`~orpheus.derivations.common.body_forms.BodyForms` with its
  direction box and line box, keyed on the coordinate word, numpy only, and
  importing no group object, so that a closed reference is insulated from
  production's numerics (:ref:`chart-and-chord-directions`).

**Relation to the shape of a 1-D problem.** A
:class:`~orpheus.geometry.structured_geometry.StructuredGeometry`
(:ref:`structured-geometry-value`) is a coordinate system, breakpoints,
materials and boundary laws.
:meth:`ConcentricPartition.of <orpheus.geometry.chord.ConcentricPartition.of>`
reads the first two only, ``of(geometry.coord, geometry.breakpoints)``:
it poses the coordinate word once as the orbit space of its group, and the
partition's identity is that orbit space, a level cut and a pose, never the
word. The materials and the laws are the consumer's. A geometry carries no
position; the partition is posed in space by a
:class:`~orpheus.geometry.transformation.RigidMotion` from its canonical
frame, the identity by default (the user's ruling of 2026-10-05). The
canonical frame is the one the angular chart already declares
(:ref:`structured-geometry-angular-chart`): the slab's normal is
:math:`\hat e_x`, the cylinder's axis :math:`\hat e_z`, the sphere's
centre the origin.

**Relation to the directional orbit spaces.** The corpus already carries
orbit spaces on the unit sphere of directions,
:math:`S^2/H` for a closed subgroup :math:`H` of :math:`O(3)`
(:ref:`manifold-orbit-space`). The spatial orbit space of this page is the
same construction, one :class:`~orpheus.geometry.manifold.Quotient` class,
applied to the flat base :math:`\mathbb{R}^3` under a subgroup of
:math:`E(3)`: a group, its orbit map, the strata where the isotropy jumps.
The two are tied: the isotropy of a generic point under :math:`G_c` is the
angular symmetry the problem spends (:ref:`chart-and-chord-isotropy`), and
the line quotient's base is the direction orbit space
:math:`S^2/\mathrm{lin}(G_c)`.

**Relation to architecture E.** The boundary-law ontology's architecture
E (#551) asks for the pair (coordinate system, kept coordinates),
realizing :math:`G_c` and deriving its orbit map, its measure and its
singular strata. The orbit space answers that pair: the kept coordinates
are the axes transverse to the group's translations
(:attr:`~orpheus.geometry.symmetry.Realization.transverse_axes`), and every
derived datum is the quotient's, never matched on the coordinate system.
The :math:`(r, z)` and 2-D orbit spaces are the
:func:`~orpheus.geometry.spatial_group.group_of` pairs of section dimension
2 and 3; the chord and the partition of this page read the 1-D rows.

**The import edges.** :mod:`orpheus.geometry.chord` imports, within the
geometry package, :mod:`orpheus.geometry.colouring`,
:mod:`orpheus.geometry.coord`, :mod:`orpheus.geometry.line`,
``orpheus.geometry.manifold``, :mod:`orpheus.geometry.region_partition`,
:mod:`orpheus.geometry.spatial_group`, ``orpheus.geometry.symmetry`` (for
:func:`~orpheus.geometry.symmetry.scaled_norm`) and
:mod:`orpheus.geometry.transformation`; :mod:`orpheus.geometry.line`
imports the transformation module; ``orpheus.geometry.manifold`` imports
the line module and the transformation module at module level. The references'
``body_forms`` imports :mod:`orpheus.geometry.coord` and
:mod:`orpheus.geometry.line`, and nothing that holds a group.
``orpheus.geometry.symmetry`` itself imports
``orpheus.geometry.transformation``, the package cycle documented in
``tests/gates/test_layer_imports.py``; the kernel imports submodules by
their full names, which is the form that file admits.


.. _chart-and-chord-chart:

The chart and its group
=======================

The coordinate map
------------------

Each 1-D coordinate system names one function on space, the position the
problem keeps. In the canonical frame,

.. math::
   :label: geometry-radial-coordinate

   c(x) \;=\;
   \begin{cases}
     x_0 & \text{slab (CARTESIAN), signed,} \\[2pt]
     \sqrt{x_0^2 + x_1^2} & \text{cylinder (CYLINDRICAL), the distance to the axis } \hat e_z, \\[2pt]
     |x| = \sqrt{x_0^2 + x_1^2 + x_2^2} & \text{sphere (SPHERICAL), the distance to the centre.}
   \end{cases}

:meth:`Quotient.orbit_coordinates
<orpheus.geometry.manifold.Quotient.orbit_coordinates>` of
``RealSpace(3).quotient(group_of(coord, 1))`` evaluates it on a batch of
points ``(n, 3)``. The slab's coordinate is
signed: a slab may sit across the origin (breakpoints
:math:`r_0 < 0 < r_n` are admitted), and the reflection
:math:`x_0 \mapsto -x_0` is not a symmetry of the problem. The name is
"orbit coordinate", not "radial coordinate", because on the slab it is
not a radius. This page calls :math:`c`, the coordinate map of the orbit
space, the **chart**, and "the three charts" the slab, the cylinder and
the sphere; no class carries the name, and every datum of a chart is read
from the orbit space ``RealSpace(3).quotient(group_of(coord, 1))``
(:doc:`manifolds`).

The symmetry group
------------------

The rigid motions under which the coordinate does not change form a group,

.. math::

   G_c \;=\; \{\, g \in E(3) : c \circ g = c \,\},

and :math:`c` is the quotient map :math:`\mathbb{R}^3 \to \mathbb{R}^3/G_c`:
two points have the same coordinate exactly when a motion of
:math:`G_c` carries one to the other. Write a motion as
:math:`g(x) = Qx + t` with :math:`Q` orthogonal.

**The group determines the orbit space.** :math:`G_c` is a
:class:`~orpheus.geometry.symmetry.Realization`, the value
:func:`group_of(coord, 1) <orpheus.geometry.spatial_group.group_of>`
answers, and two of its readings carry everything below: its linear part
:math:`L` (``by.linear_part()``), a closed subgroup of :math:`O(3)`, and
the span :math:`U` of its translations (``by.translation_axes``). The kept
columns are the axes outside :math:`U`
(:attr:`~orpheus.geometry.symmetry.Realization.transverse_axes`): the first
:math:`d` of the canonical frame, with :math:`d = 1, 2, 3` the exponent of
the orbit volume (``orbit_volume.exponent``) and of the measure coordinate
:math:`T = r^d`. Then :math:`G_c` is :math:`L` together with the
translations along :math:`U`, and

.. math::

   (Q, t) \in G_c \iff Q \in L \ \text{and}\ t_i = 0
   \ \text{for every kept column } i,

which is what ``Realization.contains_element`` computes on the whole
motion: the linear part in a coset of the group and the shift in
:math:`U`, at the absolute tolerance ``_ELEMENT_ATOL`` :math:`= 10^{-9}`
(the same realization machinery that decides directional symmetry). The
gates ``test_oriented_lines.py::test_g6d_the_verb_successors_on_the_three_rows``
and ``test_quotient_rows.py::test_the_row_is_derived_from_its_kept_columns_and_its_group``
hold the exponent, the linear group and the fold of each row by hand. Per
chart:

.. list-table:: The three groups and their orbit spaces
   :header-rows: 1
   :widths: 14 30 26 30

   * - Chart (:math:`G_c`)
     - :math:`d`, :math:`L`
     - :math:`g = (Q, t) \in G_c` iff
     - Orbit space, generic orbit
   * - slab (``T_yz:O2_x``)
     - 1, :math:`O(2)_x` (``O2("x")``)
     - :math:`Q\hat e_x = \hat e_x` and :math:`t_x = 0`
     - the line :math:`\mathbb{R}`; a plane
   * - cylinder (``T_z:Dinfh``)
     - 2, :math:`D_{\infty h}` (``Dinfh``), the stabiliser of the axis as a line
     - :math:`Q\hat e_z = \pm\hat e_z` and :math:`t_x = t_y = 0`
     - the half-line :math:`r \ge 0`; a cylinder surface
   * - sphere (``O3``)
     - 3, :math:`O(3)` (``O3``)
     - :math:`t = 0`
     - the half-line :math:`r \ge 0`; a sphere

**How** :math:`L` **acts on the kept space decides the rest.** :math:`L`
either fixes the kept space pointwise (the slab: :math:`O(2)_x` holds no
reflection of :math:`\hat e_x`) or acts on it as :math:`O(d)` (the
cylinder and the sphere).
The quotient's section decides which:
:attr:`Section.is_folded <orpheus.geometry.spatial_group.Section.is_folded>`
is true exactly when the section has a wall, that is when the Weyl group
holds the reflection of :math:`\hat e_x`, which happens exactly when
:math:`L` contains it. Where :math:`L` fixes the kept space the
orbit coordinate is the kept coordinate itself, signed, and the image of a
line is affine; where it acts, the coordinate is the norm of the kept
components, there is a singular stratum :math:`c = 0` with isotropy
:math:`L`, and the image of a line is a straight line at an impact
parameter (:ref:`chart-and-chord-crossing-law`).

Why each condition is necessary and sufficient, chart by chart, as a
check on the table (the realization derives them; nothing spells them):

- **Slab.** :math:`c(Qx + t) = (Qx)_0 + t_0` must equal :math:`x_0` for
  every :math:`x`. At :math:`x = 0` this gives :math:`t_0 = 0`; then
  :math:`\hat e_x^{\mathsf T} Q x = \hat e_x^{\mathsf T} x` for every
  :math:`x` gives :math:`Q^{\mathsf T}\hat e_x = \hat e_x`, which for an
  orthogonal :math:`Q` is :math:`Q\hat e_x = \hat e_x`.
- **Cylinder.** Write :math:`P = \mathrm{diag}(1, 1, 0)`, the projection
  onto the plane normal to the axis, so :math:`c(x) = |Px|`. At
  :math:`x = 0`, :math:`|Pt| = 0`, so :math:`t_x = t_y = 0`. Then
  :math:`|PQx| = |Px|` for every :math:`x`; taking :math:`x = \hat e_z`
  gives :math:`PQ\hat e_z = 0`, so :math:`Q\hat e_z = \pm\hat e_z`.
  Conversely such a :math:`Q` maps the plane normal to the axis onto
  itself isometrically, and a translation along :math:`\hat e_z` changes
  nothing.
- **Sphere.** :math:`|Qx + t| = |x|` at :math:`x = 0` gives :math:`t = 0`,
  and every orthogonal :math:`Q` preserves the norm.

The decision is closed-form, not sampled: testing :math:`c \circ g = c`
on random points (as the architecture-E attack did, on 400) decides only
what it samples (`vv-principles` anti-pattern 13), while the realization
decides the group. `[M]` 2026-10-05 (the elegance review): a five-arm
match on the coordinate system agreed with "realization of :math:`L` and no
kept translation" on 750 of 750 motions per chart, and the slab tested
against the wrong group ``O2("z")`` disagreed on 100 of 100; the match is
the refuted design of :ref:`chart-and-chord-refuted`.

The gate ``test_quotient_rows.py::test_membership_in_the_symmetry_group_is_invariance_of_the_orbit_coordinate``
holds the predicate against the orbit coordinate itself, evaluated on 200
seeded points before and after each motion (an order and predicate
compatibility law, `vv-principles` anti-pattern 15): `[M]` 2026-12-16,
``contains_element`` decides 16 of its 16 motions as the gate expects (9
members, among them the rotation about the cylinder's axis by
:math:`\sqrt 2` rad combined with a shift of 3.7 along it, two mirrors
containing the axis or normal to it, and the half turn that flips the
axis end for end; 7 non-members, among them the sphere's centre moved,
the cylinder's axis tilted by 0.4 rad and the slab's mirror
:math:`x \mapsto -x`). A rotation by
:math:`\sqrt 2` rad generates a dense subgroup of the rotations about its
axis; four right angles would generate :math:`C_4` only.

.. _chart-and-chord-isotropy:

The generic isotropy is the angular symmetry the problem spends
----------------------------------------------------------------

The stabiliser of a point under :math:`G_c`, read for its linear part, is
the set of direction maps that leave the problem at that point unchanged.
At a generic point, in the chart frame (the polar axis
:math:`\hat e_x` pointing along the orbit coordinate's gradient):

- **Sphere**, at :math:`(r, 0, 0)` with :math:`r > 0`: :math:`t = 0` and
  :math:`Q\hat e_x = \hat e_x`, so the isotropy is :math:`O(2)_x`.
- **Slab**, at any point: :math:`Q\hat e_x = \hat e_x` with :math:`t`
  chosen to fix the point, so the isotropy is :math:`O(2)_x`.
- **Cylinder**, at :math:`(r, 0, 0)` with :math:`r > 0`:
  :math:`t_x = t_y = 0` forces :math:`Q\hat e_x = \hat e_x`, and
  :math:`Q\hat e_z = \pm\hat e_z` with a translation along the axis
  restoring :math:`z`, so the isotropy is
  :math:`\{e, \sigma_y, \sigma_z, C_2^x\} = D_{1h}` about the radial
  axis.

These are the spent and unspent groups of the angular-symmetry table
``GEOMETRY_ANGULAR_SYMMETRY`` in :mod:`orpheus.numerics.quadrature.registry`
(slab and sphere: ``O2("x")`` spent; cylinder: ``Dnh(1)`` unspent), read
off the group rather than tabulated. `[M]` 2026-10-01 (the
boundary-ontology attack, ``scratch/boundary_ontology/attack_math.md``, Q1):
4 of 4 rows of that table reproduce from :math:`G_c`. The same attack
measured that the exponents :math:`d = 1, 2, 3` of the measure coordinate
:math:`T(r) = r^d` are the coarea densities of the orbits of :math:`G_c`.
The table does not read the orbit space: it is keyed by a geometry string and
consumed by the quadrature registry (re-keying it on :math:`G_c` is
the subject of #551, which is closed).

.. _chart-and-chord-strata:

The singular strata
-------------------

The generic orbit has dimension 2 (a plane, a cylinder surface, a sphere),
so the orbit space has dimension 1. Where the isotropy is larger than
generic the orbit drops dimension and the orbit coordinate is not a
submersion:

.. list-table::
   :header-rows: 1
   :widths: 14 22 18 46

   * - Chart
     - Stratum
     - Isotropy
     - Why it matters
   * - sphere
     - the centre, :math:`c = 0`
     - :math:`O(3)`
     - the orbit is a point; :math:`\nabla c = x/|x|` is undefined
   * - cylinder
     - the axis, :math:`c = 0`
     - :math:`D_{\infty h}`, the stabiliser of the axis as a line
     - the orbit is a line; :math:`\nabla c` is undefined
   * - slab
     - none
     - --
     - :math:`c = x_0` is a submersion everywhere

The stratum exists exactly when the section is folded, and its isotropy
is :meth:`Quotient.isotropy <orpheus.geometry.manifold.Quotient.isotropy>`
at the origin: the whole linear group :math:`L`, :math:`O(3)` on the sphere
and :math:`D_{\infty h}` on the cylinder
(``test_quotient_rows.py::test_the_singular_stratum_and_its_isotropy``,
which also checks that every motion the isotropy contains fixes the origin
and lies in :math:`G_c`). Production reads the fold, never the stratum's
value: the orbit value :math:`c = 0` as a number lives only in the
references' closed forms,
:attr:`BodyForms.strata <orpheus.derivations.common.body_forms.BodyForms.strata>`
and :meth:`BodyForms.on_stratum
<orpheus.derivations.common.body_forms.BodyForms.on_stratum>`, the one
spelling both reference readers take. The consequence for the chord is the
gotcha below: a level set
:math:`c = 0` is a point or a line, never a surface, so a solid body's
breakpoint :math:`r_0 = 0` is never crossed. A line through the centre
passes through the stratum; it does not cross a circle of radius zero.
The directional analogue on :math:`S^2` is the pole of
:math:`S^2/O(2)_a` (:ref:`manifold-singular-stratum`).

The measure
-----------

The measure is :meth:`CoordSystem.measure
<orpheus.geometry.coord.CoordSystem.measure>`:
:math:`m_j = c_d\,(r_{j+1}^d - r_j^d)` with
:math:`(c_d, d) = (1, 1), (\pi, 2), (\tfrac43\pi, 3)`, a slab's length per
unit transverse area, a cylinder's area per unit height, a sphere's volume
(:ref:`structured-geometry-one-measure`). The orbit space reads the same
measure coordinate: ``orbit_volume.cell_measures`` is
:math:`c\,(T(b) - T(a))` with :math:`T = r^d` from
:class:`~orpheus.geometry.coord.MeasureCoordinate` and the constant
:math:`c = V_d\,|W|/2` derived from the group (:math:`V_d` the volume of the
unit :math:`d`-ball, :math:`|W|` the order of the Weyl group), so it gives
:math:`c_d` without a table; the gate
``test_the_row_is_derived_from_its_kept_columns_and_its_group`` holds the
cylinder's and the sphere's shell measures to the closed forms.

.. _chart-and-chord-measure-density:

The measure density
-------------------

The measure is defined once, by the measure of a cell. With the measure
coordinate :math:`T(r) = r^{d}`
(:class:`~orpheus.geometry.coord.MeasureCoordinate`, its exponent the
number :math:`d` of kept columns) and the constant :math:`c_d`
(``measure_constant``), :math:`m([a, b]) = c_d\,(T(b) - T(a))`. Its density
in the orbit coordinate is the derivative of that one definition, and it
is also the area of the level set at :math:`r`:

.. math::
   :label: geometry-measure-density

   \frac{\mathrm{d}m}{\mathrm{d}r} \;=\; c_d\,T'(r) \;=\; c_d\,d\,r^{d-1}
   \;=\; \bigl|\{x : c(x) = r\}\bigr|
   \;=\;
   \begin{cases}
     1 & \text{slab, per unit transverse area,} \\
     2\pi r & \text{cylinder, per unit height,} \\
     4\pi r^{2} & \text{sphere.}
   \end{cases}

.. implements:: geometry-measure-density
   :by: orpheus.geometry.coord.CoordSystem.measure_density

   **Implemented by** ``CoordSystem.measure_density``, which returns
   :math:`c_d\,T'(r)` with :math:`T'` from
   ``MeasureCoordinate.derivative``; the orbit space's ``OrbitVolume.at``
   returns :math:`c\,T'(r)` with the group's constant, equal to it bit for
   bit on the three rows; the references' ``BodyForms.measure_density``
   delegates to ``CoordSystem.measure_density``.

.. implements:: geometry-measure-density
   :by: orpheus.geometry.coord.MeasureCoordinate.derivative

.. implements:: geometry-measure-density
   :by: orpheus.geometry.orbit_volume.OrbitVolume.at

.. implements:: geometry-measure-density
   :by: orpheus.derivations.common.body_forms.BodyForms.measure_density

**The two readings are one number.** The first equality is calculus:
:math:`m([r, r + \mathrm{d}r]) = c_d\,T'(r)\,\mathrm{d}r`. The second is
the coarea formula, :math:`\mathrm{d}V = |\nabla c|^{-1}\,\mathrm{d}A\,\mathrm{d}c`
on each level set, with :math:`|\nabla c| = 1` on all three charts away
from the singular stratum (:math:`\nabla c = \hat e_x` on the slab,
:math:`Px/|Px|` on the cylinder, :math:`x/|x|` on the sphere). So the
volume between two neighbouring level sets is the area of either times
their distance, and the density is that area: the sphere's surface
:math:`4\pi r^2`, the circumference :math:`2\pi r` of a cylinder per unit
height, and 1 for a plane per unit area. `[M]` 2026-10-07, the kernel at
:math:`r = 1.5`: 28.2743338823081 (:math:`9\pi`), 9.42477796076938
(:math:`3\pi`) and 1.

**Why the density is a kernel verb.** Two consumers read it, and before
the verb each spelled it: the characteristic reference's panel basis
derived :math:`c_d\,d\,r^{d-1}` inside itself for its mass matrix, by the
user's ruling of the second rung (2026-10-06), and the reference's white
walls need the area :math:`A_w` of each wall (the factor
:math:`D = A_w/4` of :ref:`characteristic-wall-coupling`). Two spellings of
one number agree only by construction, so the third rung's ruling of the
same day (the plan's ledger, "on P1 step (b)'s third rung", Q4) moved the
density to the kernel, as the derivative of the measure and not as a
second formula, and retired the basis's own ``PanelBasis.volume_density``
onto it. A third spelling stands in production:
``orpheus.geometry.coord.compute_areas_1d``, the face areas of a 1-D
mesh. Retiring it onto this verb moves bits on the sphere in production
S\ :sub:`N`, so it is filed separately, `#584
<https://github.com/deOliveira-R/ORPHEUS/issues/584>`_.

**The gates.** ``tests/gates/geometry/test_measure_density.py``:
``test_the_measure_density_is_each_charts_level_set_area`` compares the
density with :math:`1`, :math:`2\pi r` and :math:`4\pi r^2` typed per
chart (never from ``measure_constant``) to 4 ulp, and checks that the
orbit space's ``orbit_volume.at`` is the coordinate system's bit for bit;
``test_the_density_integrates_to_the_one_measure`` integrates the density
with two-point Gauss–Legendre (exact for its degree, at most 2) over 2000
seeded intervals and compares with the measure in mpmath at 40 digits.
That comparison needs the conditioning factor
:math:`1 + \max(|a|, |b|)/(b - a)`: the measure :math:`c_d(b^d - a^d)`
cancels on a narrow interval far from 0, so a raw ulp count is not a
statement about the density (`[M]` 2026-10-06, the test-architect's
prototype: 2568 ulp raw on the cylinder, 0.9 ulp over the factor). The
route is gated where the consumers live,
``tests/gates/derivations/test_characteristic_assembly.py::test_the_mass_and_the_wall_area_read_the_one_density``:
with ``MeasureCoordinate.derivative`` doubled in process, the basis's
mass doubles and the white wall's response halves bit for bit, so no
second spelling of the density survives on either side. Both rows of
``test_measure_density.py`` carry ``verifies("geometry-measure-density")``
at ``l0``.

The invariant-theory reading
----------------------------

The W5 cross-domain review (2026-10-05) gave the orbit coordinate a second reading,
kept here because it explains the slab's signed coordinate. The
polynomial generator of the invariants of :math:`G_c` is
:math:`\pi(x) = X^{\mathsf T} Q_0 X` with :math:`X = (x, 1)`:
:math:`|x|^2` (sphere) and :math:`x_0^2 + x_1^2` (cylinder), of degree 2,
and :math:`x_0` (slab), of degree 1. The orbit coordinate is
:math:`c = \sqrt{\pi}` on the two curved charts and :math:`c = \pi` on
the slab. A degree-2 invariant satisfies :math:`\pi \ge 0`, and its
boundary :math:`\pi = 0` is the singular stratum; a degree-1 invariant
has no such boundary, which is why the slab has no stratum and a signed
coordinate. Along a line, :math:`\pi` is a polynomial of degree at most
2 in the line parameter: that is the crossing law below. The concentric
partition is then the pencil of quadrics :math:`\pi = r_k^2` (or
:math:`\pi = r_k`), and placing it in space is a congruence of
:math:`Q_0`; `[M]` 2026-10-05 in that review, the congruence moved 600
random lines by at most :math:`4 \times 10^{-12}` in :math:`t` and the
wrong-side congruence :math:`H^{\mathsf T} Q H` differed on 522 of 600.
The kernel computes in the orbit space rather than on the pencil, for the
conditioning reasons of :ref:`chart-and-chord-conditioning`.


.. _chart-and-chord-lines:

Lines
=====

Plücker coordinates
-------------------

An oriented line is the set :math:`\{p + t\,\Omega : t \in \mathbb{R}\}`
of a point :math:`p` and a unit direction :math:`\Omega`. It does not
depend on which of its points is named, and its Plücker coordinates make
that independence explicit:

.. math::

   \bigl(\Omega,\; m\bigr), \qquad m = p \times \Omega, \qquad
   \Omega \cdot m = 0 .

Moving the base point along the line, :math:`p \to p + s\Omega`, leaves
the moment unchanged, because :math:`\Omega \times \Omega = 0`. The
**foot**, the point of the line closest to the origin, is
:math:`\Omega \times m` (expand
:math:`\Omega \times (p \times \Omega) = p - (p\cdot\Omega)\Omega` for a
unit :math:`\Omega`), and its distance from the origin is :math:`|m|`.
The line's own parameter :math:`t` is measured from the foot:
:math:`x(t) = \text{foot} + t\,\Omega` and
:math:`t = (x - \text{foot})\cdot\Omega`. The moment is the angular
momentum about the origin of a unit-speed particle on the line, which is
why the impact parameter of a sphere centred at the origin is
:math:`|m|`.

:class:`~orpheus.geometry.line.Line` holds ``direction`` and ``moment``,
each ``(..., 3)``, one line per leading index: every consumer (a
characteristic sweep over positions and directions, an oracle over a
thousand samples) asks about many lines at once, so a per-line object
would force a Python loop. The verbs:

- :meth:`Line.through <orpheus.geometry.line.Line.through>` builds lines
  from points and directions (broadcast);
- :attr:`~orpheus.geometry.line.Line.foot`,
  :meth:`~orpheus.geometry.line.Line.parameter_of` and
  :meth:`~orpheus.geometry.line.Line.at` move between points and the
  parameter;
- :meth:`~orpheus.geometry.line.Line.reversed` is :math:`(-\Omega, -m)`:
  the same set, the opposite orientation, the same foot, every parameter
  negated;
- :meth:`~orpheus.geometry.line.Line.moved_by` applies a rigid motion:
  the direction moves linearly
  (:meth:`RigidMotion.on_directions
  <orpheus.geometry.transformation.RigidMotion.on_directions>`), the foot
  affinely (:meth:`RigidMotion.on_points
  <orpheus.geometry.transformation.RigidMotion.on_points>`), and the image
  line passes through the image of the foot. The parameter is not carried
  over: the image's foot is again the point closest to the origin, not
  the image of the old foot, so ``moved_by(g).at(t)`` is not
  ``g.on_points(at(t))``. The two parameterisations differ by one shift
  per line, ``moved_by(g).parameter_of(g.on_points(foot))``, because a
  rigid motion preserves length along the line.

A ray is a line with a start parameter, not a separate type: a backward
characteristic from :math:`x` along :math:`\Omega` is the line through
:math:`x` with direction :math:`-\Omega` (or the same line read for
:math:`t \le t_x`), and :meth:`Chord.lengths_beyond
<orpheus.geometry.chord.Chord.lengths_beyond>` reads a chord from a start
parameter on. A direction is a point of the unit sphere, the manifold the
angular quadratures' ordinates live on
(:class:`~orpheus.geometry.manifold.Sphere`); the kernel holds it as the
array of its Cartesian components.

The direction is refused, never renormalised
--------------------------------------------

A direction whose norm departs from 1 by more than 8 units of the float
spacing at 1 (``_UNIT_ULPS``) is refused at construction, and so is a
non-finite direction, base point or moment. A direction computed from
angles, or normalised once, is unit to a few roundings; a vector that is
not unit is a caller error, and renormalising it would hide the error the
caller made (parse at the boundary). The unit test is written as "every
departure within the band", not "some departure beyond it", because a
NaN departure fails every comparison and only the first spelling refuses
it. The direction and the moment must share one shape ``(..., 3)``.

.. warning::

   :class:`~orpheus.geometry.line.Line` is declared with ``eq=False``: two
   lines compare by identity, not by value. "Two base points on one line
   give one line" means that their moments are equal up to the rounding
   of the cross product, which is a numerical statement about the
   coordinates; it is not ``==``, and a line is not usable as a
   content-identity cache key as it stands.


.. _chart-and-chord-chord:

The chord, solved once in the orbit space
=========================================

A :class:`~orpheus.geometry.chord.ConcentricPartition` is a spatial orbit
space (its field ``quotient``, ``RealSpace(3).quotient(group_of(coord,
1))``), a level cut of its orbit coordinate at the breakpoints :math:`r_0 < r_1 < \dots < r_n` (at least two, finite,
:math:`r_0 \ge 0` on the cylinder and the sphere; :math:`r_0 = 0` is a
solid body, :math:`r_0 > 0` a hollow one) and a pose. Region :math:`j`
lies between :math:`r_j` and :math:`r_{j+1}`. A line meets the partition
along its **chord**: the ordered crossings of the level sets
:math:`c = r_k`, and the stretches between them, each in one region.
:meth:`ConcentricPartition.chord
<orpheus.geometry.chord.ConcentricPartition.chord>` moves the line into
the canonical frame by the inverse of the pose, solves there, and reports
every parameter (the slot starts, the closest approach, the crossings) on
the caller's line, measured from the caller's foot: a rigid motion
preserves length along a line, so the two parameterisations differ by one
shift per line, the caller's parameter of the image of the canonical
foot. The chord's ``line`` field is the caller's line, and its ``image``
is the canonical image shifted onto the caller's parameters.

.. _chart-and-chord-crossing-law:

The crossing law
----------------

Let :math:`P` be the orthogonal projection onto the kept columns:
:math:`P = I` on the sphere, :math:`P = \mathrm{diag}(1, 1, 0)` on the
cylinder, :math:`P = \mathrm{diag}(1, 0, 0)` on the slab. Where
:math:`L` acts on the kept space (the cylinder, the sphere),
:math:`c(x) = |Px|`, and along the line
:math:`x(t) = f + t\,\Omega` (with :math:`f` the foot),

.. math::

   c(t)^2 = |Pf|^2 + 2t\,(Pf\cdot P\Omega) + t^2\,|P\Omega|^2 .

For :math:`|P\Omega| > 0`, completing the square gives

.. math::
   :label: geometry-line-crossing-law

   c(t)^2 \;=\; b^2 + \bigl(|P\Omega|\,(t - t^*)\bigr)^2,
   \qquad
   t^* = -\frac{Pf \cdot P\Omega}{|P\Omega|^2},
   \qquad
   b = |Pf + t^*\,P\Omega| ,

so the line crosses :math:`c = r_k` if and only if :math:`b < r_k`, at

.. math::

   t = t^* \pm \frac{h_k}{|P\Omega|},
   \qquad
   h_k = \sqrt{(r_k - b)(r_k + b)} .

:math:`b` is the **impact parameter**, the least orbit coordinate along
the line; :math:`t^*` is the parameter of closest approach; :math:`h_k` is
the half-chord of the circle (or sphere) :math:`c = r_k` in the orbit
space. Geometrically: the line's image in the orbit plane (the plane
normal to the axis, or the line's own plane through the centre) is a
straight line at distance :math:`b` from the axis or centre, traversed at
speed :math:`|P\Omega|`. On the sphere :math:`|P\Omega| = 1` and the foot
is already the closest point, so :math:`t^* = 0` and :math:`b = |m|`.

Where :math:`L` fixes the kept space (the slab) the image is affine,
:math:`c(t) = c_{\text{foot}} + \Omega_x t`, and the crossings are
:math:`t_k = (r_k - c_{\text{foot}})/\Omega_x`. There is no impact
parameter: an affine function on a line has no minimum unless it is
constant.

:meth:`ConcentricPartition.image
<orpheus.geometry.chord.ConcentricPartition.image>` computes the
push-forward once, on the line moved into the canonical frame by the
pose's inverse, and returns it as a value of one of two types, so the
question "which kind of chart" is asked at one site, the section's fold:
:class:`~orpheus.geometry.chord.RadialImage` ``(impact_parameter,
origin_position, speed, parameter_origin, level, level_half_chord)`` where
:math:`L` acts (the last two are the exact level every half-chord is
formed from, :ref:`chart-and-chord-level`), and
:class:`~orpheus.geometry.chord.AxialImage` ``(foot_coordinate, rate)``
(with ``rate`` :math:`= \Omega_x`, signed) where it does not. The kept
columns it reads are the group's transverse axes, and the speed is asked
of the group. The radial
image is held in orbit-space units: with :math:`s` the signed position
along the image from its closest point, :math:`s(t) = s_0 + |P\Omega|(t -
t_0)`, so every parameter the chord needs is :math:`t_0 + (\pm h -
s_0)/|P\Omega|`, a finite numerator over one division, and the closest
approach :math:`t^* = t_0 - s_0/|P\Omega|` is a derived property. That form
never adds two infinities at a subnormal :math:`|P\Omega|` (the
conditioning table). Each image owns ``orbit_coordinate_at``
(:math:`\sqrt{b^2 + s(t)^2}` as a ``hypot``, or :math:`c_{\text{foot}} +
\dot c\, t`), ``parallel``, ``speed``, the coordinate a parallel line keeps,
and ``shifted(s)``, the same image with every parameter increased by
:math:`s`. A :class:`~orpheus.geometry.chord.Chord` holds the
image, so it has no field that is meaningful on one kind of chart and
``None`` on the other.

.. _chart-and-chord-obliquity:

The obliquity — one factor for three charts
-------------------------------------------

The projection :math:`P` of a unit-speed point on the line moves through
the kept space :math:`\mathbb{R}^d` at speed :math:`|P\Omega|`, so a
length :math:`\ell` measured along the image line in the kept space is
the 3-D length

.. math::
   :label: geometry-cylinder-axial-factor

   \ell_{3\text{D}} \;=\; \frac{\ell_{\text{orbit}}}{|P\Omega|},
   \qquad
   |P\Omega| =
   \begin{cases}
     |\Omega_x| = |\mu| & \text{slab,} \\
     \sqrt{\Omega_x^2 + \Omega_y^2} = \sin\theta & \text{cylinder,} \\
     1 & \text{sphere,}
   \end{cases}

where :math:`\theta` is the angle between the direction and the
cylinder's axis and :math:`\mu` the cosine to the slab's normal. The
reciprocal :math:`1/|P\Omega|` is the **obliquity**, the secant of
radiative transfer: the slab's :math:`1/|\mu|`, the cylinder's axial
:math:`1/\sin\theta`, the sphere's :math:`1`.
:meth:`Realization.projected_speed
<orpheus.geometry.symmetry.Realization.projected_speed>` evaluates
:math:`|P\Omega| = |P_{U^\perp}\Omega|`, the norm of the direction's
components on the axes transverse to the translations, with
:func:`~orpheus.geometry.symmetry.scaled_norm`, scaled by their largest
magnitude so that no square underflows or overflows. The same number is
the factor the measure on lines carries per unit measure of :math:`U`
(:ref:`chart-and-chord-measure`), so the group answers it once for both. The stored quantity is the speed, not the obliquity, because
the speed is finite on a line parallel to the orbit space and the
obliquity is not.

.. note::

   :math:`|P\Omega|` is the speed in the kept space, before the quotient
   by :math:`L`; it is not the rate at which the orbit coordinate
   changes. On the sphere :math:`\mathrm{d}|x|/\mathrm{d}t` runs over
   :math:`[-1, 1]` along a line while :math:`|P\Omega| = 1`; the two
   agree only far from the closest approach.

Today the tree writes this factor three ways
in three places (the Variant-α axial lift, MoC's
``seg.length / sin_p``, and inside the Bickley–Naylor functions of the
cylinder's collision probabilities, which integrate it over the polar
angle); the label names the cylinder
because the cylinder is where the factor is not 1 and not the familiar
:math:`1/|\mu|`. On the cylinder the in-plane chord is solved once and
every axial cosine rescales it, which is the fibration the unmerged hoist
``a336bde4`` measured bit-identical to the oracles it replaced.

.. _chart-and-chord-slots:

Slots, and the segment lengths without cancellation
---------------------------------------------------

The chord of a batch of lines has a fixed shape, so that a batch is one
array: a sequence of **slots**, the stretches between consecutive
potential crossings in the order a line meets them, each in the region
the first of the two crossings enters. A slot the line does not traverse
has length 0.

- **Cylinder and sphere**: :math:`2(n + 1)` potential crossings (each
  surface inbound, then each outbound), so :math:`2n + 1` slots. The
  regions inbound :math:`n-1, \dots, 0`; the inner exterior (the cavity
  of a hollow body, code :math:`n`); the regions outbound
  :math:`0, \dots, n-1`. The region holding the closest approach is
  traversed in its inbound and its outbound slot, split at :math:`t^*`.
- **Slab**: :math:`n + 1` potential crossings and :math:`n` slots, the
  regions in the order the line meets them (ascending for
  :math:`\Omega_x > 0`, descending otherwise).

The slots are not stored beside the crossings; they are read from them.
:attr:`Chord.slot_region <orpheus.geometry.chord.Chord.slot_region>` is
the crossings' ``region_entered`` without its last column, and a slot's
start is the crossings' ``parameter`` without its last column. An absent crossing keeps the parameter where it would be
(the closest approach on the curved charts, where its half-chord is 0), so
the slot it opens has length 0 and a start that is still in order. The
one stored length array is ``traversed_length``, the cancellation-free
lengths below; :attr:`Chord.slot_length <orpheus.geometry.chord.Chord.slot_length>`
reads it, and replaces it on a parallel line (:ref:`chart-and-chord-parallel`).

The orbit-space length of region :math:`j` on one side of the closest
approach is a difference of half-chords, :math:`h_{j+1} - h_j`, and the
kernel never computes it as one. Multiplying by
:math:`(h_{j+1} + h_j)/(h_{j+1} + h_j)` and using
:math:`h_k^2 = r_k^2 - b^2`:

.. math::
   :label: geometry-chord-segment-lengths

   \ell_j \;=\; \frac{1}{|P\Omega|}\,
   \begin{cases}
     \dfrac{(r_{j+1} - r_j)(r_{j+1} + r_j)}{h_{j+1} + h_j}
       & b < r_j \quad \text{(the line crosses both surfaces)}, \\[10pt]
     h_{j+1} & r_j \le b < r_{j+1} \quad \text{(region of closest approach)}, \\[4pt]
     0 & b \ge r_{j+1},
   \end{cases}
   \qquad
   \ell_{\text{cavity}} = \frac{2h_0}{|P\Omega|},
   \qquad
   \ell_j^{\text{slab}} = \frac{r_{j+1} - r_j}{|\Omega_x|},

each for one side (inbound or outbound) on the curved charts; the
cavity length is nonzero only on a hollow body with :math:`b < r_0`. The
numerator depends on the breakpoints alone and the denominator is a sum
of positive terms, so no digits cancel however thin the shell or however
close the line passes to a surface. The slot starts, which are the
crossings, are :math:`t^* - h_{j+1}/|P\Omega|` inbound,
:math:`t^* - h_0/|P\Omega|` for the cavity, and
:math:`t^* + h_j/|P\Omega|` outbound (:math:`t^*` for the region of
closest approach). The lengths are stored, never recovered as
differences of starts (:ref:`chart-and-chord-conditioning`). The
half-chords themselves are not stored: a consumer that needs them reads
:meth:`RadialImage.half_chord_at
<orpheus.geometry.chord.RadialImage.half_chord_at>`, which forms them from
the image's level, by default :math:`\sqrt{(r_k - b)(r_k + b)}` itself
(:ref:`chart-and-chord-level`).

`[M]` 2026-10-05, the kernel on the spec's fixtures (sphere with
breakpoints :math:`(0, 0.3, 1.1, 2.0)`, line through :math:`(0, -0.5, 0)`
along :math:`\hat e_y`, so :math:`b = 0`): the traversed slots are regions
2, 1, 0, 0, 1, 2 with lengths 0.9, 0.8, 0.3, 0.3, 0.8, 0.9 and starts
:math:`-2.0, -1.1, -0.3, 0, 0.3, 1.1` (parameters from the foot, which is
the origin here). The same partition on a cylinder, the line through
:math:`(0, -0.5, 7)` along :math:`(0, 0.6, 0.8)`: lengths 1.5, 4/3, 0.5,
0.5, 4/3, 1.5, the sphere's in-plane lengths divided by
:math:`|P\Omega| = 0.6`.

.. _chart-and-chord-crossing-order:

The region of a segment comes from the crossing order
-----------------------------------------------------

**No point on a chord is ever located** (the user's ruling of
2026-10-05). A segment's interior lies in exactly one region, and the
region is read from the crossing that opened it. For a crossing of
:math:`c = r_k` with sense :math:`s = \pm 1` (the sign of the rate of
change of :math:`c` through the crossing),

.. math::
   :label: geometry-crossing-order

   \text{region entered}(k, s) \;=\;
   \begin{cases}
     k - 1 & s = -1,\ k \ge 1, \\
     n & s = -1,\ k = 0 \quad \text{(the inner exterior)}, \\
     k & s = +1,\ k \le n - 1, \\
     n + 1 & s = +1,\ k = n \quad \text{(the outer exterior)},
   \end{cases}

and the region of a segment is the region entered at the crossing that
opens it, never the region of a point located on it. On the cylinder and
the sphere an inward crossing (:math:`s = -1`) is one before the closest
approach; on the slab, :math:`s` is the sign of :math:`\Omega_x`.
:class:`~orpheus.geometry.chord.Crossings` carries, for each potential
crossing in traversal order, its ``parameter``, the ``breakpoint`` index
:math:`k`, the ``sense`` and whether the line makes it (``present``),
every array of the batch shape ``(..., m)``, and the partition's
``n_regions``. :attr:`Crossings.region_entered
<orpheus.geometry.chord.Crossings.region_entered>` is the equation above
as a function of ``(breakpoint, sense, n_regions)``, and it is the one
place in the tree where the ruled rule is written: the slots read their
regions from it, so the region of each segment and the order of the
segments cannot disagree.

**The exterior codes are out of range** (the user's ruling of
2026-10-05). The regions are :math:`0, \dots, n - 1`; the inner exterior
is :math:`n` and the outer exterior :math:`n + 1`
(:attr:`ConcentricPartition.inner_exterior
<orpheus.geometry.chord.ConcentricPartition.inner_exterior>`,
:attr:`~orpheus.geometry.chord.ConcentricPartition.outer_exterior`). A
consumer that indexes a per-region table with ``slot_region`` therefore
gets an ``IndexError`` on any chord that enters an exterior, and extends
its table on purpose, for example with a void cavity:
``np.append(sigma_t, [0.0, 0.0])[chord.slot_region]``. `[M]` 2026-10-05:
the hollow sphere :math:`(0.5, 1, 2)`, the line through the centre along
:math:`\hat e_z`, :math:`\Sigma_t = (1, 2)`: indexing raises; the
extended table gives the optical depth 5.0, the true value. Negative
codes, which numpy reads as "count from the end", gave 7.0 silently
(:ref:`chart-and-chord-refuted`).

Why not locate the segment's midpoint, as the reference oracles do today?
A computed crossing lies on :math:`c = r_k` only to within rounding, on
either side; a segment of zero or near-zero length has a midpoint that is
a computed crossing; and every ray algorithm whose answer depends on
which side such a point falls is ill-conditioned whatever the
convention. The crossing order has no convention to choose.

`[M]` 2026-10-05, the fixture above: crossings at
:math:`t = -2.0, -1.1, -0.3, 0.3, 1.1, 2.0` of breakpoints
3, 2, 1, 1, 2, 3 with senses :math:`-,-,-,+,+,+`, entering regions
2, 1, 0, 1, 2 and the outer exterior (code 4). No crossing at
:math:`r_0 = 0`.

.. _chart-and-chord-tangency:

Tangency is not a crossing; the centre is a stratum
---------------------------------------------------

The test is :math:`b < r_k`, strict. A line tangent to :math:`c = r_k`
(:math:`b = r_k`) touches it at one point and stays on the outer side on
both sides of the touch, because :math:`c(t) \ge b` along the line with
equality only at :math:`t^*`. It therefore makes no crossing there and
creates no zero-length segment. A solid body's :math:`r_0 = 0` is never
crossed (no :math:`b` is below 0): a line through the centre or the axis
passes through the singular stratum, and the region holding it is split
only at :math:`t^*`, as every region of closest approach is.

`[M]` 2026-10-05 on the sphere :math:`(0, 0.3, 1.1, 2.0)`: the line at
:math:`b = 1.1` exactly is two slots of region 2 (length
:math:`\sqrt{2.79}` each, the halves of :math:`2\sqrt{2^2 - 1.1^2}`) and
no slot of region 1; the line at :math:`b = 2.0` has an empty chord; on
the hollow sphere :math:`(0.4, 1.1, 2.0)` the line at :math:`b = 0.4` has
no cavity slot, and the line at :math:`b = 0.2` has a cavity of length
:math:`2\sqrt{0.16 - 0.04} = 0.6928`.

.. _chart-and-chord-parallel:

The degenerate parallel line, and a line lying in an interface
--------------------------------------------------------------

When :math:`|P\Omega| = 0` (a cylinder line parallel to the axis; a slab
line parallel to the planes) the crossing law has no quadratic term and
the line keeps one orbit coordinate for its whole length: :math:`b` on
the cylinder, :math:`c_{\text{foot}}` on the slab. The sphere has no such line. The
chord then records ``parallel``, makes no crossing, and is one of:

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Where the line lies
     - The chord
   * - strictly inside a region (on the axis of a solid cylinder too: the
       axis is the stratum, not a surface)
     - one slot of that region of infinite length, starting at
       :math:`-\infty`; every other slot 0
   * - in the surface :math:`c = r_k`
     - ``interface`` :math:`= k` (on the interface between regions
       :math:`k - 1` and :math:`k`); every slot 0: the line is assigned
       to neither side
   * - outside :math:`[r_0, r_n]`
     - every slot 0 (a line in a hollow cylinder's cavity: the cavity
       slot, infinite)

:attr:`Chord.interface <orpheus.geometry.chord.Chord.interface>` is the
breakpoint index :math:`k`, or :attr:`ConcentricPartition.no_interface
<orpheus.geometry.chord.ConcentricPartition.no_interface>`
:math:`= n + 1`, out of range for the breakpoints, where the line lies in
no surface; the interface code never coincides with a region or exterior
code that could be mistaken for it.

The typed interface is the user's ruling of 2026-10-05: a line lying in
a surface is on that interface, never folded into the inner-owns
convention, because no derivation picks a side there (the second-order
argument that decides a tangency needs :math:`c` to have a strict minimum
along the line, and here :math:`c` is constant). The degeneracy is
detected by exact equality, :math:`|P\Omega| = 0.0`: a nearly parallel
line is an ordinary line with a very long, finite chord. This is a
decision, recorded 2026-10-05: a line :math:`3 \times 10^{-17}` off
parallel (what a rotated pose makes of an axial line) is not parallel,
and its slot lengths of order :math:`10^{16}` are its true lengths. A
band (":math:`|P\Omega| < \epsilon` counts as parallel") would be a
tolerance the kernel had to derive, and no consumer needs one. The same
exactness decides the interface: a line whose constant coordinate rounds
a hair off a breakpoint (an axial line through a point computed on
:math:`r = 1`; `[M]` the qa review, :math:`b - 1 = -1.1 \times 10^{-16}`)
is inside one region with an infinite slot. "Never assigned to a side"
therefore holds for lines exactly in a surface; the misclassified set has
measure zero for every integral over lines.

`[M]` 2026-10-05 on the cylinder :math:`(0, 0.3, 1.1, 2.0)` along
:math:`\hat e_z`: at :math:`c = 0.7` one infinite slot of region 1; at
:math:`c = 1.1` ``interface`` 2 and every slot 0; at :math:`c = 2.5`
every slot 0. On the slab :math:`(-0.7, 0.3, 1.1, 2.0)` along
:math:`\hat e_y`: at :math:`x = 0.3` ``interface`` 1; at :math:`x = 0`
one infinite slot of region 0.

Half-lines and the coordinate along the chord
---------------------------------------------

:meth:`Chord.lengths_beyond <orpheus.geometry.chord.Chord.lengths_beyond>`
returns, per slot, the length beyond a start parameter: a backward
characteristic's first leg, or a forward one. It is
:meth:`Chord.lengths_between <orpheus.geometry.chord.Chord.lengths_between>`
to :math:`+\infty` (:ref:`chart-and-chord-rays`): a slot wholly beyond the
start keeps its cancellation-free length; only the slot containing the
start is cut, as the difference of its end and the start, the one
subtraction a cut needs. On a parallel line the home slot is infinite and
every other 0, and a batch that mixes parallel and crossing lines raises
no floating-point warning (`[M]` 2026-10-05, under warnings as errors).
`[M]` 2026-10-05: from :math:`(0, 0.7, 0)` in region 1 of the sphere
:math:`(0, 0.3, 1.1, 2.0)` along :math:`-\hat e_y`, the half-line meets
regions 1, 0, 1, 2 with lengths 0.4, 0.6 (two slots of 0.3), 0.8, 0.9.

:meth:`Chord.orbit_coordinate_at <orpheus.geometry.chord.Chord.orbit_coordinate_at>`
delegates to the chord's image, which is already on the caller's
parameters (``shifted`` by the pose's parameter shift):
:math:`\sqrt{b^2 + s^2}` with :math:`s = |P\Omega|(t - t^*)` where
:math:`L` acts, formed from the image's level as
:math:`\sqrt{r_*^2 + (s - y_*)(s + y_*)}`, so it is :math:`r_*` exactly
where the line is at its level (:ref:`chart-and-chord-rays`);
:math:`c_{\text{foot}} + \Omega_x t` where :math:`L` does not act.

.. _chart-and-chord-conditioning:

The conditioned forms, measured
-------------------------------

Every formula in the kernel is the one with no cancellation. Each row
below compares the kernel with the textbook form at the same float
inputs; the exact value is mpmath at 50 digits on those inputs.
`[M]` 2026-10-05, the archivist's probe over the kernel, seed 20261005;
the verification spec's prototype measurements
(``scratch/characteristic_architecture/seed_verification_spec.md`` §2,
§8) agree in every order of magnitude.

.. list-table::
   :header-rows: 1
   :widths: 30 26 22 22

   * - Quantity, regime
     - Draws
     - Kernel
     - Textbook form
   * - half-chord near tangency: :math:`\sqrt{(r-b)(r+b)}` against
       :math:`\sqrt{r\cdot r - b\cdot b}`
     - 2000; :math:`r \in [0.5, 3]`, :math:`b = r(1-\delta)`,
       :math:`\delta` log-uniform in :math:`[10^{-15}, 10^{-3}]`
     - :math:`\le 1` ulp
     - up to :math:`1.9 \times 10^{14}` ulp
   * - thin-shell segment: the conditioned quotient against
       :math:`h_{k+1} - h_k`
     - 2000; :math:`r_{k+1} \in [0.8, 2]`,
       :math:`r_k = r_{k+1}(1 - \epsilon)`, :math:`\epsilon` log-uniform
       in :math:`[10^{-12}, 10^{-6}]`
     - :math:`\le 4.4 \times 10^{-16}` relative (1.97 machine epsilon)
     - up to :math:`1.4 \times 10^{-4}` relative
   * - cylinder :math:`|P\Omega|`: the scaled norm of
       :math:`(\Omega_x, \Omega_y)` against :math:`\sqrt{1 - \Omega_z^2}`
     - :math:`|P\Omega| = 10^{-4}, 10^{-6}, 10^{-8}`
     - exact
     - :math:`3 \times 10^{-9}`, :math:`4.4 \times 10^{-5}`, 1 (no
       correct digit) relative
   * - impact parameter, base point far along the line: the Plücker foot
       against :math:`\sqrt{|p|^2 - (p\cdot\Omega)^2}`
     - :math:`b = 0.7`, base point :math:`10^6` and :math:`10^9` away
     - exact
     - :math:`7 \times 10^{-6}`, 0.7 absolute
   * - chord length, the same lines: stored lengths against a difference
       of base-point parameters
     - as above
     - exact
     - :math:`1.5 \times 10^{-12}`, :math:`3.2 \times 10^{-9}` relative
   * - cylinder, a line through :math:`(0.5, 0, 0)` with
       :math:`|P\Omega| = 10^{-160}` and :math:`10^{-170}` (the squares
       underflow): the scaled norm against a plain sum of squares
     - two directions
     - :math:`b = 0` exactly; not parallel
     - :math:`b = 5.6 \times 10^{-6}` at :math:`10^{-160}`; classed
       parallel, with an infinite slot, at :math:`10^{-170}` (`[M]` the qa
       review, on the kernel before the scaled norm)
   * - cylinder, the same line with a subnormal :math:`|P\Omega|`
       (:math:`10^{-310}`, :math:`5 \times 10^{-324}`): the image in
       orbit-space units (a finite numerator :math:`\pm h - s_0` over one
       division; the closest point :math:`\text{foot} - (\text{foot}\cdot u)u`
       through the unit kept direction :math:`u`), and zero lengths kept
       zero, against :math:`t^* = -(\text{foot}\cdot P\Omega)/|P\Omega|^2`
       then :math:`\text{foot} + t^* P\Omega`, and lengths times the obliquity
     - two directions (``test_a_subnormal_projected_speed_lifts_to_infinite_lengths_never_nan``)
     - :math:`b = 0`; traversed slots :math:`\infty`, untraversed 0; no NaN
     - :math:`-\infty \cdot 0`: :math:`b` NaN at :math:`10^{-310}` (`[M]`
       the archivist, 2026-10-05); :math:`0 \cdot \infty`: an untraversed slot
       NaN at :math:`5 \times 10^{-324}` (`[M]` the qa re-review); both rows
       red under the old forms

Near tangency the problem itself is ill-conditioned
(:math:`\mathrm{d}h/\mathrm{d}b = -b/h \to \infty`), so no algorithm makes
:math:`h` accurate when :math:`b` carries rounding; the first row uses the
exact :math:`b` the draw constructed, and it measures the algorithm, not
the problem. A line's own :math:`b` is not exact: it is formed from the
line's moment and carries an ulp of rounding, which is why the image can
carry an exact half-chord beside it (:ref:`chart-and-chord-level`).

.. _chart-and-chord-level:

The exact level: a half-chord carried beside the impact parameter
-----------------------------------------------------------------

**Why** :math:`b` **is not enough.** A line is held by its direction and its
moment (:ref:`chart-and-chord-lines`), and its impact parameter is computed
from them, :math:`b = |Pf + t^*P\Omega|`, to about an ulp. Near a tangency
the half-chord is ill-conditioned in :math:`b`:
:math:`h = \sqrt{r^2 - b^2}` has :math:`\mathrm dh/\mathrm db = -b/h`, so an
error :math:`\delta b \approx \epsilon b` moves :math:`h` by about
:math:`\epsilon b^2/h`, relative :math:`\epsilon b^2/h^2`. Once
:math:`r - b` is below an ulp of :math:`r`, that is once
:math:`h \lesssim \sqrt{2r\,\epsilon(r)}` (:math:`\epsilon(r)` the spacing of
the floats at :math:`r`), :math:`b` rounds to :math:`r` and the line makes no
crossing at all. This is the problem's conditioning in the variable
:math:`b`, and no formula in :math:`b` repairs it
(:ref:`chart-and-chord-conditioning`). A caller can know the half-chord
better than the line does: a quadrature over lines that places its nodes in
:math:`y = \sqrt{r_{k+1}^2 - b^2}` holds :math:`y` exactly and derives
:math:`b` from it, and a line built through a point in a given direction
knows its half-chord at the point's own level from the direction (below).

**What it does to a consumer** (#590). The characteristic reference reads
the flux on a sphere's wall under a partial mirror of amplitude :math:`a`
through the closure :math:`1/(1 - \Pi)`, :math:`\Pi = a\,e^{-2\Sigma y/s}`
for a line turning just inside the wall (:ref:`characteristic-line-rule`).
Its logarithmic derivative,

.. math::

   \frac{\mathrm d}{\mathrm dy}\ln\frac{1}{1 - \Pi}
   \;=\; -\frac{2\Sigma}{s}\,\frac{\Pi}{1 - \Pi}
   \;\xrightarrow[\;y \to 0\;]{}\; -\frac{2\Sigma}{s}\,\frac{a}{1 - a},

amplifies an error in the half-chord a line realises by :math:`1/(1 - a)`.
`[M]` 2026-10-08, qa's F3 (``scratch/characteristic_architecture/p1_step_b5b/qa/``,
``p4_near_one.log`` and ``p8_b_rounding.log``), a homogeneous sphere of
radius 2 (:math:`\Sigma` 2.4 and 0.8), the wall reading against the mpmath
route at 8 to 64 line points, with the lines chorded from :math:`b`: off by
:math:`2.8 \times 10^{-12}` to :math:`6.6 \times 10^{-12}` at
:math:`a = 0.999`, :math:`1.2 \times 10^{-10}` to :math:`2.8 \times 10^{-10}`
at :math:`0.99999`, and :math:`1.3 \times 10^{-8}` to
:math:`4.2 \times 10^{-9}` at :math:`0.999999`, about
:math:`3 \times 10^{-15}/(1 - a)` and not converging in the line points. The
per-line fluxes were exact to :math:`10^{-15}`; the rule's own sum of the
exact integrand at the rule's own :math:`y` read
:math:`2.2 \times 10^{-16}` at :math:`a = 0.999`, and the same sum at the
:math:`y' = \sqrt{(R - b)(R + b)}` the lines realised read
:math:`6.6 \times 10^{-12}`, equal to the code's error to two digits at
every :math:`a` and count; :math:`y'/y - 1` reached
:math:`1.4 \times 10^{-2}` on the finest nodes. At the extreme of the same
defect :math:`b` rounds onto :math:`R`: on a cylinder whose rule grades
:math:`y` toward its slowest polar speed (about :math:`10^{-7}`), 4 of 32 640
lines through the wall point were tangent (the test-architect's
measurement; the block dropped them silently and the reading refused them).

**The level.** :class:`~orpheus.geometry.chord.RadialImage` carries a
radius :math:`r_*` and the line's exact half-chord there,
:math:`y_* = \sqrt{r_*^2 - b^2}` (``level`` and ``level_half_chord``, each
``(...,)``). Since :math:`r^2 - b^2 = (r^2 - r_*^2) + (r_*^2 - b^2)`, every
half-chord is

.. math::

   h(r) \;=\; \sqrt{(r - r_*)(r + r_*) + y_*^2},

the kernel's one spelling of a half-chord,
:func:`~orpheus.geometry.chord.half_chord`, read by
:meth:`RadialImage.half_chord_at
<orpheus.geometry.chord.RadialImage.half_chord_at>`; a radius is crossed
where the square is positive and the line is not parallel. At
:math:`r = r_*` it returns :math:`y_*` exactly (the correctly rounded
square and root of a float whose square neither underflows nor
overflows). At every radius above the level both terms are non-negative,
so no digits cancel however close the line passes to :math:`r_*`. Below
the level the form subtracts, and is conditioned as :math:`(r - b)(r + b)`
is.

**The default is the plain chord, bit for bit.**
:meth:`ConcentricPartition.image
<orpheus.geometry.chord.ConcentricPartition.image>` sets
:math:`r_* = b` and :math:`y_* = 0`, so :math:`h(r) = \sqrt{(r - b)(r + b)}`,
the expression the chord used before the level, and every caller that
passes no level is unchanged. The gate
``test_the_default_level_is_heads_arithmetic_bit_for_bit`` holds it against
that expression copied into the test, bitwise on seeded lines, on lines
with :math:`b` on every breakpoint and an ulp below it, and on axial lines.

**A caller passes the pair.**
:meth:`ConcentricPartition.chord
<orpheus.geometry.chord.ConcentricPartition.chord>`, given
``level=(radius, half_chord)`` (each ``(...,)``), attaches the level to
the canonical image after the move by the pose's inverse: :math:`r_*` and
:math:`y_*` are orbit quantities, unchanged by a rigid motion. On an orbit
space whose section is not folded (the slab) a level is refused (*a level
is a radius and a half-chord; a slab's lines have neither*): an
:class:`~orpheus.geometry.chord.AxialImage` has no half-chord. The level is
the image's and not the line's (the user's ruling of 2026-10-08): a line
is a point of the space of oriented lines, and the level is a datum of its
image in the orbit space.

**The pair is held to agree with the line's current level.**
:meth:`RadialImage.at_level <orpheus.geometry.chord.RadialImage.at_level>`
refuses a pair that describes another line:

.. math::

   \bigl|\,(r_* - y_*)(r_* + y_*) - (r_{\rm c} - y_{\rm c})(r_{\rm c} + y_{\rm c})\,\bigr|
   \;\le\; 64\ \text{ulp of}\ \max(r_*^2,\ r_{\rm c}^2),

with :math:`(r_{\rm c}, y_{\rm c})` the image's current level (*a line's
level disagrees with its impact parameter*). The default level is
:math:`(b, 0)`, so a first level is held to the line's own :math:`b` to 64
ulp of :math:`r_*^2`. A pair formed from the current level, as
:meth:`~orpheus.geometry.chord.RadialImage.half_chord_at` at a crossing or
a point advanced along the line forms it
(:ref:`chart-and-chord-rays-at`), is held to that level, at the larger of
the two scales, which is the scale its rounding was made on. The squares
are compared, not :math:`b` with :math:`\sqrt{(r_* - y_*)(r_* + y_*)}`: the
rounding of :math:`y_*` moves :math:`r_*^2 - y_*^2` by a few ulp of
:math:`r_*^2` whatever :math:`b` is, and taking the root divides that by
:math:`2b`, which amplifies it by :math:`r_*/b` relative to :math:`b`'s
own ulp.

**Why the current level and its scale** (the user's ruling of
2026-10-13, P3 step 3f of #405). A point rule's line is levelled at its
point, a wall at :math:`c = 2` say, and the characteristic reference then
re-levels it at an inner crossing, :math:`(r_k, y_k)` with :math:`y_k`
formed from the point's level. Held to :math:`b` in ulp of :math:`r_k^2`,
the guard compared a pair that inherits the point level's rounding,
a few ulp of :math:`c^2`, against the much smaller scale :math:`r_k^2`.
`[M]` 2026-10-13: the test-architect's red, the near-tangent lines of a
point reading, disagreed by 75 to 100 ulp of the inner radius's square
(``RadialImage.at_level``'s docstring); over 4000 seeded lines through
the wall point :math:`c = 2` of the sphere :math:`(0, 0.05, 1.5, 2)` with
:math:`b` from :math:`10^{-4}` to 0.0499, re-levelled at their crossings of
0.05 and 1.5, the worst disagreement was 3702.5 ulp of :math:`r_k^2` and
2.6 ulp of :math:`\max(r_k^2, c^2)`
(``scratch/characteristic_architecture/p3/product/ta/carve/probe_level_inner.log``;
the probe measures the disagreement with :math:`b^2`, which differs from
the current level's :math:`r_{\rm c}^2 - y_{\rm c}^2` by that level's own
rounding). Both measurements are of the same mechanism at two populations:
the first is the gate's lines, the second the sweep's worst line, near
:math:`\mu = -0.99983`. `[M]`
2026-10-08, the archivist's probe
(``scratch/characteristic_architecture/p1_step_b5b/archivist_level_tol.py``,
the main agent's ``main/level_tolerance.py`` on the final API): over
1 192 112 lines of 16 line sets (each fixture's line rule and its point
rules at the first interface, at 1.1 and on the wall; a three-region
sphere under :math:`a = 0.99`, the same cylinder under vacuum, a hollow
sphere under two partial mirrors, a homogeneous cylinder under
:math:`a = 0.9`; 8 line points) the largest disagreement is 8 ulp of
:math:`r_*^2` (2 on every sphere set, 4 to 8 on the cylinders'), so the
band of 64 is 8 times it. The gate
``test_a_level_that_disagrees_with_the_impact_parameter_is_refused``
accepts the consistent pairs from :math:`y = 0.3` down to
:math:`10^{-15}` and refuses a half-chord moved by :math:`10^{-12}`
relative and a level moved to the next radius, and
``test_a_point_rules_line_re_levelled_at_an_inner_crossing_agrees_and_a_foreign_pair_is_refused``
(K7) accepts the point rule's line re-levelled at its two crossings of
0.05, read there as exactly 0.05, and refuses the half-chord of another
line (:math:`1.0001\,b`); its first red is the guard's scale put back at
:math:`r_*^2`.

**One spelling of a parameter at a level.**
``RadialImage.parameters_at(r, side)`` is the parameter at which the line
reaches the radius :math:`r` on the side :math:`\pm 1` of its closest
approach (0 at the approach itself),
``parameter_at(side * half_chord_at(r))``, and
``AxialImage.parameters_at(c)`` is :math:`(c - c_{\rm foot})/\dot c` (one
crossing per level, so the side is not read). The radial chord forms its
crossings through the same ``half_chord_at`` and ``parameter_at``, and the
axial chord through ``parameters_at`` itself, so a consumer that reads a
line at the radius of a point (the characteristic reference's reading at a
point) gets the chord's own crossing parameter bit for bit
(``test_the_parameters_at_a_level_are_the_chords_crossings``,
``test_the_axial_images_parameters_at_its_levels_are_its_chords_crossings``)
and is never refused as off the transit by an ulp.

**The evidence.** ``tests/gates/geometry/test_chord_level.py`` (7 test
functions, 12 rows, all ``foundation``): the half-chord at the level is
:math:`y_*` exactly for :math:`y_*` from :math:`10^{-150}` to 1, through
``chord``; the default is the plain chord bit for bit; a line whose
rounded :math:`b` loses its half-chord, or equals :math:`R`, crosses
:math:`R` at :math:`\pm y/|P\Omega|` from its closest approach once its
level is passed; the two ``parameters_at`` rows; the slab's refusal; the
agreement check. `[M]` 2026-10-08, qa's second round
(``qa/r2/q1_levels.log``): on 12 fixtures (spheres and cylinders, a region
of :math:`10^{-6}`, a hollow sphere of :math:`r_0 = 10^{-4}`, a panel at
:math:`0.999999`) the chord's half-chord at every crossed radius, formed
from the level, agrees with mpmath at 40 digits to
:math:`2.0 \times 10^{-16}`, and the crossed set is the plain chord's on
every line. On the reference the wall readings of qa's F3 at
:math:`a = 0.999` and :math:`0.99999` read :math:`1.1 \times 10^{-15}` and
:math:`4.4 \times 10^{-16}`.

**What it retired.** Two guards stood where the level was missing, both in
the characteristic reference: a floor on every grading distance in
:math:`y` of :math:`\sqrt{2r\,\epsilon(r)}` times a margin over the first
Gauss node's fraction (``_B_MARGIN``), so that no node rounded onto a
panel top; and a clamp :math:`\max(c - b, 0)` in the point's parameters
(``point_parameters``), for a line through a point whose :math:`b`
rounded above :math:`c`. Both went with the level. What the level does not
touch: the product :math:`(r - r_*)(r + r_*)` is still formed unscaled, so
it underflows and overflows at extreme radii (#582,
:ref:`chart-and-chord-deferred`); and the slab, whose image has no
half-chord and whose crossings are differences of absolute positions, still
refuses a direction within :math:`\sqrt\epsilon` of grazing in the
reference's angular flux, under #585, the slab's absolute-position
limit.


.. _chart-and-chord-pose:

The pose, and the invariance it makes testable
----------------------------------------------

Because the partition carries a pose, two invariances are spellable:

1. the chord does not change when the line moves by an element of
   :math:`G_c` (the partition fixed);
2. the chord does not change when the line and the partition move
   together by any rigid motion.

`[M]` 2026-10-05, 500 lines per chart (base points uniform in
:math:`[-1.5, 1.5]^3`, directions isotropic), the members and
non-members listed under :ref:`chart-and-chord-chart`, over slots longer
than :math:`10^{-3}`:

.. list-table::
   :header-rows: 1
   :widths: 16 28 28 28

   * - Chart
     - Members of :math:`G_c`: max relative slot change
     - Non-member: max relative slot change
     - Line and partition moved together (a random motion)
   * - sphere
     - :math:`2.2 \times 10^{-12}`
     - 20
     - :math:`1.5 \times 10^{-12}`
   * - cylinder
     - :math:`1.0 \times 10^{-12}`
     - 63
     - :math:`1.6 \times 10^{-12}`
   * - slab
     - 0
     - 170
     - :math:`3.5 \times 10^{-13}`

The crossing parameters are on the caller's line: `[M]` 2026-10-05, a
partition posed by a random rigid motion, 200 lines per chart, the point
:math:`\text{foot} + t_k\Omega` of every crossing the line makes (764,
908 and 800 crossings on the sphere, the cylinder and the slab) maps back
to the orbit coordinate :math:`r_k` within :math:`1.3 \times 10^{-15}`,
:math:`1.8 \times 10^{-15}` and :math:`3.5 \times 10^{-14}`.

The member columns are rounding of the moved base point propagated
through the problem's own conditioning (the error in :math:`h` is
:math:`b\,\delta b / h`, large where a slot is short); the non-member
column is the loaded control, the same instrument reading a motion
outside the group.


.. _chart-and-chord-transits:

Transits — the runs of a line inside the domain
===============================================

A characteristic that reflects at the boundary of a 1-D body does not see
the regions one by one; it sees the stretches it spends inside the domain
:math:`[r_0, r_n]` between two walls. :attr:`Chord.transits
<orpheus.geometry.chord.Chord.transits>` reads them off the chord as a
:class:`~orpheus.geometry.chord.Transits` value.

The definition
--------------

Number the slots of a chord :math:`i = 0, \dots, S - 1` in traversal order
(:ref:`chart-and-chord-slots`), with region :math:`\rho_i` (the slot's
``slot_region``) and length :math:`\ell_i` (``slot_length``), and let
:math:`k_i` be the breakpoint index of crossing :math:`i`, which opens slot
:math:`i`; crossing :math:`i + 1` closes it. The traversed slots are

.. math::
   :label: geometry-transits

   \mathcal{T} \;=\; \{\, i : \ell_i > 0 \,\}
   \quad (\text{empty on a parallel line}), \qquad
   \text{a transit is a maximal } [a, z] \text{ with } a, z \in \mathcal{T}
   \text{ and } \rho_i < n \text{ for every } i \in \mathcal{T} \cap [a, z],

.. implements:: geometry-transits
   :by: orpheus.geometry.chord.Chord.transits

   **Implemented by** ``Chord.transits``, which reads the runs from the
   chord's slot lengths, slot regions and crossing breakpoints.


with **entry wall** :math:`k_a` and **exit wall** :math:`k_{z+1}`. In
words: a transit is a maximal run of slots in which every *traversed*
slot lies in an interior region (code :math:`< n`); an untraversed slot,
of length 0, never breaks a run, so only a traversed exterior slot
separates two transits; a transit begins and ends on a traversed slot;
and a parallel line (:ref:`chart-and-chord-parallel`) has no transit,
whether it lies inside a region (one infinite slot), in a surface, or
outside the domain. The transits are ordered along the line.

The value holds five arrays, each ``(..., 2)``, one column per possible
transit in the order the line meets them: ``first_slot`` (:math:`a`),
``stop_slot`` (:math:`z + 1`, one past the last traversed slot, so the
transit is the slice ``first_slot:stop_slot``), ``entry_wall``,
``exit_wall`` and ``present``. The slice may contain untraversed slots,
of length 0: on the solid sphere at :math:`b = 0.7` the transit is slots
0 to 6, and slots 2, 3 and 4 (region 0 inbound, the cavity code, region 0
outbound) have length 0.

Why at most two
---------------

A traversed exterior slot is the only separator, and a chord has at most
one exterior slot. On the cylinder and the sphere the slots are the
regions inbound :math:`n - 1, \dots, 0`, the inner exterior (code
:math:`n`, the cavity), and the regions outbound :math:`0, \dots, n - 1`:
the outer exterior :math:`n + 1` is entered by the last crossing, which
opens no slot. On the slab the slots are the :math:`n` regions and there
is no exterior slot at all. The cavity slot is traversed exactly when the
body is hollow (:math:`r_0 > 0`) and :math:`b < r_0`; a concentric
partition has one cavity, so a line makes 0, 1 or 2 transits, and the
kernel's constant ``_MAX_TRANSITS = 2`` is that count.

Why every wall is a boundary point
----------------------------------

A run begins on the first traversed slot either at the start of the
line's stay in the domain or just after the cavity. On a curved chart the
outermost slot is traversed whenever the line meets the body
(:math:`b < r_n` gives it the length of :eq:`geometry-chord-segment-lengths`,
which is positive), and it is opened by the crossing of :math:`r_n`; the
slot after a traversed cavity is opened by the outward crossing of
:math:`r_0`. The exits mirror the entries. On the slab the first slot is
opened by the crossing of the wall the line meets first. So every wall is
:math:`0` or :math:`n`, never an interface; the gate over 1500 lines per
partition asserts it on every line it draws.

Walls are breakpoint indices, never positions
---------------------------------------------

A wall is named by the breakpoint index of its crossing, :math:`0` (the
inner wall: the cavity's surface, or the slab's :math:`r_0`) or :math:`n`
(the outer wall), and never by where it sits in the value. A position
does not name a wall: on a solid body the entry and the exit wall of the
one transit are the same wall :math:`n`; on a hollow body crossed through
its cavity, the first transit's exit and the second transit's entry are
the same wall :math:`0`; on the slab the entry is :math:`0` rising and
:math:`n` falling. The index names the same wall in every case, and it
indexes a per-boundary-point table (an albedo per wall, a boundary law per
breakpoint) directly. Reading the wall from the slot position instead
(``entry_wall = first_slot``) gives the sphere's wall 0 for 3; it is the
battery's arm T2 and the hand-counted row reds on it.

The absent codes
----------------

An absent transit, the second column of a one-transit line or both
columns of a line that misses the body, is the empty slot range at the
end of the chord, ``first_slot == stop_slot ==`` :math:`S` (the slot
count), with both walls :math:`n + 1`
(:attr:`ConcentricPartition.no_interface
<orpheus.geometry.chord.ConcentricPartition.no_interface>`). Both codes
are out of range, for the same reason as the exterior codes
(:ref:`chart-and-chord-crossing-order`): indexing a slot array with
:math:`S`, or a per-breakpoint table of length :math:`n + 1` with
:math:`n + 1`, raises ``IndexError`` instead of reading a real entry, and
the slice ``first_slot:stop_slot`` of an absent transit is empty. The slot
code is :math:`S`, not :math:`n + 1`: on a curved chart :math:`n + 1` is a
real slot (slot 4 of the 7 on the solid sphere below is region 0
outbound), and a consumer would read its length silently.

Worked cases
------------

`[M]` 2026-10-06, the kernel at the branch head, each line through the
point :math:`(b, 0, 0)` along :math:`\hat e_y` (the closest approach, so
the impact parameter is :math:`b`); a transit is written
``(first_slot, stop_slot, entry_wall, exit_wall)``:

.. list-table::
   :header-rows: 1
   :widths: 34 26 40

   * - Partition and line
     - Transits
     - Why
   * - solid sphere :math:`(0, 0.3, 1.1, 2.0)`, :math:`b = 0.7`
       (:math:`n = 3`, :math:`S = 7`)
     - one, :math:`(0, 7, 3, 3)`; the second column
       :math:`(7, 7, 4, 4)`
     - a solid body has no traversed cavity: one transit, outer wall to
       outer wall, whatever regions it misses (slots 2 to 4 are 0)
   * - the same sphere, :math:`b = 0` and :math:`b = 1.1`
     - one, :math:`(0, 7, 3, 3)`
     - the centre is a stratum, never crossed; at the interior tangency
       :math:`b = 1.1` only slots 0 and 6 are traversed (1.6703 each)
   * - the same sphere, :math:`b = 2.0`
     - none
     - a tangency is not a crossing; every slot is 0
   * - hollow sphere :math:`(0.4, 1.1, 2.0)`, :math:`b = 0.2`
       (:math:`n = 2`, :math:`S = 5`)
     - two, :math:`(0, 2, 2, 0)` and :math:`(3, 5, 0, 2)`
     - the cavity slot 2 is traversed (length 0.6928); the first transit
       ends on the inner wall, the second begins on it
   * - the same hollow sphere, :math:`b = 0.4` exactly
     - one, :math:`(0, 5, 2, 2)`
     - :math:`b = r_0` is a tangency: the cavity slot has length 0 and
       does not break the run
   * - the hollow cylinder, :math:`b = 0.2`, direction
       :math:`(0, 0.6, 0.8)`
     - two, as the sphere
     - the in-plane impact parameter decides; the axial tilt only scales
       the lengths by :math:`1/|P\Omega|`
   * - slab :math:`(-0.7, 0.3, 1.1, 2.0)`, :math:`\Omega_x = 0.6` and
       :math:`-0.6`
     - one, :math:`(0, 3, 0, 3)` rising, :math:`(0, 3, 3, 0)` falling
     - the slab's slots are its regions in the order met; the walls swap
       with the orientation
   * - cylinder :math:`(0, 0.3, 1.1, 2.0)` along :math:`\hat e_z` at
       :math:`c = 0.7`, at :math:`c = 1.1`; slab along :math:`\hat e_y` at
       :math:`x = 0.5`
     - none
     - a parallel line meets no wall: inside a region it is one infinite
       slot, in a surface every slot is 0

Why the kernel carries transits
-------------------------------

The P1 design of the characteristic references closes a reflecting
boundary with the boundary resolvent :math:`P = P_0 + E\,(I - T)^{-1} X` on the boundary
trace space (the user's ruling of 2026-10-06, P1 of the plan
``.claude/plans/characteristic_reference_architecture.md``, "P1 API
sketch", items 1 and 3). The backward characteristic from
:math:`(x, \Omega)` runs to a wall, reflects, and continues; on a
specular wall of the chart's group the reflected line has the same impact
parameter, so the unfolded path is periodic, a cycle of one or two
traversals, each a transit read forward or reversed, and the rank of the
closure per line is the length of that period, derived from the walls'
partners after the boundary laws' deck maps identify them
(:ref:`characteristic-period`). Each leg of the period carries the albedo of the wall at
which the *backward* path reflects, and that pairing is made by the wall's
breakpoint index; `[M]` 2026-10-06 (the elegance review's probe, recorded
in the plan), the other pairing moved :math:`\psi` by 0.34. The transits
are pure geometry, no albedo, no cross section, so they live in the
kernel, where the reference and production can both read them (the
ruling "Transits: in the kernel"). A line lying in a surface has no
transit, and the chord's ``interface`` field names the surface; what to
do with such a line is the consumer's decision (for the characteristic
references the plan's ruling of 2026-10-06 is to refuse it).


.. _chart-and-chord-rays:

Rays from a point, and the readings along them
==============================================

A pointwise reference asks its questions from a point: from an observer
at orbit coordinate :math:`c`, along each direction of an angular rule,
how far is the first wall, does the ray meet a hollow body's cavity, what
is the optical depth to the wall or to a distance :math:`\ell`, what is
the orbit coordinate :math:`\ell` ahead, at what angle does the ray meet
a surface. Every answer is a reading of the chord of the line through the
point. The kernel forms that chord once per point and batch of
directions, and reads every answer from the point's own exact level, so
that a point on a wall is on its crossing, not an ulp off it.

The verbs
---------

:meth:`ConcentricPartition.rays_from
<orpheus.geometry.chord.ConcentricPartition.rays_from>` takes the orbit
coordinate :math:`c` of each point, ``(...,)``, and unit directions
``(..., 3)`` of the canonical frame, broadcast together; the points are
:math:`c\,\hat e_x` and the pose carries both to space. It returns
:class:`~orpheus.geometry.chord.Rays`, which holds the chord of the lines,
each point's parameter on its line (``start``) and the side of its line's
closest approach the point is on (``side``, :math:`\operatorname{sign}\Omega_x`:
past it, :math:`+1`; before it, :math:`-1`; at it, 0). Its readings:

.. list-table::
   :header-rows: 1
   :widths: 26 38 36

   * - Reading
     - Definition
     - What it is formed from
   * - ``ahead``
     - the length of each slot ahead of the point, ``(..., S)``: the run to
       the outer surface, through a cavity it crosses
     - :meth:`Chord.lengths_beyond <orpheus.geometry.chord.Chord.lengths_beyond>`
       at ``start``
   * - ``lengths_to(d)``
     - the length of each slot between the point and the distance
       :math:`d` ahead of it
     - :meth:`Chord.lengths_between <orpheus.geometry.chord.Chord.lengths_between>`
       from ``start`` to ``start + d``
   * - ``to_wall``
     - the length of each slot from the point to the first wall ahead of
       it; 0 where the point leaves the domain at once
     - ``ahead`` restricted to the transit the point is in
   * - ``wall``
     - the breakpoint index of that first wall: :math:`n` the outer
       surface, 0 a hollow body's cavity or the slab's lower face,
       :attr:`~orpheus.geometry.chord.ConcentricPartition.no_interface`
       where there is none
     - the exit wall of the same transit (:ref:`chart-and-chord-transits`)
   * - ``orbit_coordinate_at(ell)``
     - the orbit coordinate at the distances :math:`\ell` ahead of each
       point, ``(..., q)``
     - the point's own orbit-space position, never the parameter

Three verbs of :class:`~orpheus.geometry.chord.Chord` serve these and any
other chord consumer: :meth:`~orpheus.geometry.chord.Chord.lengths_between`,
:meth:`~orpheus.geometry.chord.Chord.line_integral` and
:meth:`~orpheus.geometry.chord.Chord.cosine_at`; and one function of the
orbit space, :func:`~orpheus.geometry.chord.region_half_lengths`
(:ref:`chart-and-chord-region-half-lengths`). Four more read a chord's
lines from points the caller places on them rather than from an observer:
:meth:`Chord.rays_at <orpheus.geometry.chord.Chord.rays_at>`,
:meth:`Chord.rays_at_closest_approach <orpheus.geometry.chord.Chord.rays_at_closest_approach>`,
:meth:`Rays.advanced <orpheus.geometry.chord.Rays.advanced>` and
:meth:`Chord.take <orpheus.geometry.chord.Chord.take>`
(:ref:`chart-and-chord-rays-at`).

The point's level, and why the point sits on its crossing
---------------------------------------------------------

On the cylinder and the sphere the line through :math:`x = c\,\hat e_x`
along :math:`\Omega` has impact parameter
:math:`b^2 = c^2 - (x\cdot P\Omega)^2/|P\Omega|^2`, because the closest
approach is the foot of the perpendicular from the axis or the centre in
the kept space. The half-chord at the point's own level :math:`r_* = c` is
therefore

.. math::

   y_* \;=\; \sqrt{c^2 - b^2} \;=\; \frac{|x\cdot P\Omega|}{|P\Omega|}
       \;=\; \frac{c\,|\Omega_x|}{|P\Omega|},

a product and a quotient of the data, with no difference of squares:
:math:`c\,|\Omega_x|` on the sphere (:math:`|P\Omega| = 1`) and
:math:`c\,|\Omega_x|/\sqrt{\Omega_x^2 + \Omega_y^2}` on the cylinder. The
chord is formed at this level (:ref:`chart-and-chord-level`, #590), and
the point's parameter is the level's own parameter at radius :math:`c` on
the side :math:`\operatorname{sign}\Omega_x`, ``parameters_at(c, side)``,
which is how the chord forms its crossing of :math:`c = r_k`. So a point
on a breakpoint has the crossing's parameter bit for bit: it is on the
wall, and a ray from a wall facing out of the domain has length 0, never
an ulp. On a line with :math:`|P\Omega| = 0` (the cylinder's axial
direction) the level is :math:`(c, 0)` and the line is parallel. On the
slab, whose image has no level, the parameter is formed as the
crossings' are, :math:`(c - c_{\rm foot})/\Omega_x`.

`[M]` 2026-10-11, the archivist's probe on the working tree, a sphere of
radius 1 read on its surface (:math:`c = R`), the backward direction
:math:`-\Omega` for 20 001 cosines :math:`\mu` evenly spaced on
:math:`[-1, 1]`, of which 10 000 have :math:`\mu < 0`, so that the run back
to the wall is exactly 0. The plain route, the line through the point
(:meth:`Line.through <orpheus.geometry.line.Line.through>`), its own
:math:`b` and the point's parameter by
:meth:`Line.parameter_of <orpheus.geometry.line.Line.parameter_of>`, reads
a nonzero run on 4171 of the 10 000 (up to :math:`4.0 \times 10^{-12}`).
``rays_from``'s ``to_wall`` reads a nonzero run on 0 of them.

The run to the first wall
-------------------------

A point is in the transit whose closing crossing is at or ahead of its
parameter: the first transit of its line that it has not left. ``to_wall``
keeps ``ahead`` on that transit's slots and 0 elsewhere, and ``wall`` is
that transit's exit wall. Three cases are decided by the definition and
need no branch:

- a point inside a solid body: its one transit ends at the outer
  surface, wall :math:`n`;
- a point in a hollow body looking across the cavity: the first transit
  ends at the cavity's wall, wall 0, and ``ahead`` still holds the run
  through the cavity to the outer surface, so a consumer that wants the
  outer surface regardless of the cavity reads ``ahead`` and one that
  wants the first wall reads ``to_wall``;
- a point on a wall facing out of the domain: the transit that ends at
  the point, of length 0, so it leaves through that wall at once.

The Peierls ray layer reads the cavity's presence as ``wall == 0`` on a
hollow curvilinear body, and outward escape as ``wall == n``
(:ref:`peierls-ray-layer`).

The orbit coordinate along the ray
----------------------------------

The orbit coordinate at the distance :math:`\ell` ahead of the point is
:math:`c(\ell)^2 = b^2 + s^2` with :math:`s = \pm y_* + |P\Omega|\,\ell` the
orbit-space position from the closest approach (the sign is ``side``).
Writing :math:`b^2 = c^2 - y_*^2`,

.. math::

   c(\ell) \;=\; \sqrt{c^2 + (s - y_*)(s + y_*)},

which is :func:`~orpheus.geometry.chord.half_chord` with the roles of
radius and position exchanged: :math:`b` and :math:`s` are the legs and
:math:`c(\ell)` the hypotenuse. At :math:`\ell = 0`,
:math:`s - y_* = 0` or :math:`s + y_* = 0` exactly, so the reading is
:math:`c` exactly: a point on the outer surface never reads above it.
:meth:`RadialImage.orbit_coordinate_at
<orpheus.geometry.chord.RadialImage.orbit_coordinate_at>`, the chord's own
reading at a parameter, is formed the same way from the image's level.
The alternative, :math:`\sqrt{b^2 + s^2}` with the rounded :math:`b`, rises
above :math:`c` at the point. `[M]` 2026-10-11, the same probe: on the
20 001 directions through the surface point, ``hypot`` of the line's own
:math:`b` and its position read above :math:`R` on 2126 (position from the
level) to 2165 (position from the parameter) directions, and 2455 on the
plain route's line; ``Rays.orbit_coordinate_at(0)`` read exactly
:math:`R` on all 20 001. A consumer of the rounded form needs a clamp
:math:`\min(r', R)` before it evaluates a field defined on
:math:`[0, R]`; this one needs none.

.. _chart-and-chord-rays-at:

The lines read from a point on them
-----------------------------------

A consumer that integrates along the lines places its own points on them:
the characteristic reference's product rule holds every node as an
offset from a piece's end, and reads the orbit coordinate there
(:ref:`characteristic-anchored-nodes`). An offset is only as good as the
point it is measured from, so the kernel reads a line from three kinds of
point it knows exactly, and advances from them.

- :meth:`Chord.rays_at(crossing) <orpheus.geometry.chord.Chord.rays_at>`
  reads each line from one of its crossings, the column ``crossing``
  ``(...,)`` of the chord's ``crossings``, one per
  line. Each point's parameter, orbit coordinate :math:`r_k` and side are
  the crossing's own; on the cylinder and the sphere the image is
  re-levelled at :math:`(r_k, y_k)`, the crossing's half-chord formed from
  the line's current level, so
  :meth:`Rays.orbit_coordinate_at <orpheus.geometry.chord.Rays.orbit_coordinate_at>`
  reads :math:`r_k` exactly at distance 0 and forms every distance from
  the wall (:ref:`chart-and-chord-rays`, "The orbit coordinate along the
  ray"); on the slab the chord is unchanged and the coordinate is
  :math:`r_k + \Omega_x\ell`. A crossing the line does not make is refused
  (*a line is read from a crossing it makes*).
- :meth:`Chord.rays_at_closest_approach()
  <orpheus.geometry.chord.Chord.rays_at_closest_approach>` reads each line
  from its closest approach :math:`t^*`: orbit coordinate :math:`b`, side
  0, the image levelled at :math:`(b, 0)`, so the coordinate at the
  distance :math:`\ell` is :math:`\sqrt{(|P\Omega|\ell)^2 + b^2}`, a sum
  of squares. The slab is refused (*a slab line has no closest approach*):
  its orbit coordinate is affine in the parameter.
- :meth:`Rays.advanced(d) <orpheus.geometry.chord.Rays.advanced>` reads
  the same lines from the points :math:`d` further along (behind, where
  negative). On the cylinder and the sphere the new point's orbit-space
  position is :math:`s' = \pm y_* + |P\Omega|\,d` on its side of the
  closest approach, its coordinate
  :math:`c' = \sqrt{c^2 + (s' - y_*)(s' + y_*)}`, and the image is
  re-levelled at :math:`(c', |s'|)`, the side flipping where :math:`s'`
  changes sign; on the slab the coordinate is :math:`c + \Omega_x d`.
  Distances from the new point are then formed from it.
- :meth:`Chord.take(lines) <orpheus.geometry.chord.Chord.take>` is the
  chord of the lines at the flat indices ``lines`` ``(...)``, a batch of
  their shape, so a line taken several times is read at several points.
  Every numeric field of the line, the image and the crossings whose rank
  reaches the batch's is gathered, the numpy scalars of an unbatched line
  included, and a field that does not lead with the batch's shape is
  refused (*leads with the batch*); a lower-rank field, such as the
  partition, is shared.

**Why the point is read where it is exact.** A coordinate read through
the line parameter pays the parameter's round trip, and on the slab's
face at grazing incidence the parameter is a quotient by a small
:math:`\Omega_x`: `[M]` 2026-10-13 (KG1's arm ``param_route``), 8e13 to
4.5e15 eps on the two slab-face rows and about 0.7 eps on radial bodies.
Advancing every point from one far point by the summed distances places a
wall only to :math:`\epsilon` times the distance travelled `[R]`. So a
point on a crossing is read from the crossing, and a point inside a slot
is advanced from the nearest exact point by a short distance, spending one
rounding of :math:`s'`: the advanced coordinate is held to an absolute
:math:`4\epsilon(r_k + |d|)`, not a relative bound, because near the
closest approach :math:`|s'|` is small against the parts it was formed
from (`[M]` 2026-10-13: 6.4 eps relative at :math:`c = 0.313` on the
gate's row ``cylinder-3d-past-closest``).

**Why the closest approach is a point of its own.** A crossing at
:math:`r_k` levels the line at :math:`(r_k, y_k)`, and a point advanced
from it toward :math:`t^*` forms :math:`c'^2 = r_k^2 + (s' - y_k)(s' + y_k)`,
which cancels where :math:`c' \ll r_k`: the level form is exact only at
and above its radius (:ref:`chart-and-chord-gotchas`). Read from
:math:`(b, 0)` the same point is a sum of squares and keeps its relative
precision. The characteristic reference reads every walk end of a slot
that ends at the closest approach from there; advanced from the far
crossing instead, ``at_level`` refused the result on the cylinder (`[M]`
2026-10-13, the carve).

**Why** ``take`` **and one crossing per line** (the user's ruling of
2026-10-13, "Live ends only, through ``Chord.take``"). The reference
first read a padded ``(L, J)`` layout of points at once, ``rays_at``
taking ``(*batch, *k)`` crossings with the chord broadcast as views
(``Chord._per_point``). The padded entries then needed a crossing to be
read from, and a borrowed crossing or a foot is a point that does not
exist: a line with no crossing aborted the batch, and the broadcast
skipped an unbatched line's numpy scalars. ``take`` reads only the points
that exist, each on its own line; the broadcast form and ``Rays.where``
retired the same day.

**The gates** (``tests/gates/geometry/test_chord_level.py``, every row
``foundation``, against an mpmath reference written in the test from the
line's point and direction, comparing distances only, so the line's own
parameter origin never enters):

.. list-table::
   :header-rows: 1
   :widths: 10 50 40

   * - Row
     - What it asserts
     - First reds (in-process arms, ``kg_arms.py``)
   * - KG1
     - ``rays_at(k)`` reads exactly :math:`r_k` at 0, and within 4 eps
       relative of mpmath from :math:`\ell = -0.1` to :math:`10^{-3}`
     - ``param_route`` (the 2 slab-face rows), ``no_relevel`` (3 radial
       rows), ``b_relevel`` (the grazing row)
   * - KG2, KG2b
     - ``rays_at(k).advanced(d)`` within :math:`4\epsilon(r_k + |d|)`,
       :math:`d` of both signs and past the closest approach (the side
       flip asserted); the round trip lands on the crossing
     - ``adv_no_relevel``, ``adv_no_flip``, ``no_relevel``
   * - KG3
     - a crossing the line does not make is refused
     - ``no_refusal``
   * - KG4, KG4b
     - a line taken :math:`K` times and read at :math:`K` crossings is,
       bit for bit, each column alone; an unbatched line taken is the line
       in a batch of one
     - ``take_shifted``, ``take_arrays_only``
   * - KG5, KG5b
     - three points at :math:`t^*` read :math:`b` and side 0, and within
       4 eps relative of :math:`\sqrt{b^2 + (|P\Omega|\ell)^2}` from
       :math:`\ell = 10^{-15}` to 0.4 at :math:`b` down to :math:`10^{-8}`;
       the slab refused
     - ``param_route`` (the cylinder row at :math:`b = 10^{-6}`; the other
       three declared blind), ``no_slab_refusal``
   * - KG6
     - a field that does not lead with the batch is refused by ``take``
     - ``take_unchecked``
   * - K7
     - a point rule's line re-levelled at an inner crossing is accepted, a
       foreign pair refused (:ref:`chart-and-chord-level`)
     - ``level_scale_old``

The lengths between two parameters
----------------------------------

:meth:`Chord.lengths_between <orpheus.geometry.chord.Chord.lengths_between>`
returns, per slot, the length inside :math:`[t_0, t_1]`:

.. math::

   \ell_{\rm slot}[t_0, t_1] \;=\;
   \begin{cases}
     \ell_{\rm slot} & t_0 \le t_{\rm begin},\ t_{\rm end} \le t_1, \\
     \min\!\bigl(\ell_{\rm slot},\ \max(0,\ \min(t_{\rm end}, t_1) - \max(t_{\rm begin}, t_0))\bigr)
       & \text{otherwise},
   \end{cases}

so a slot wholly inside keeps its stored, cancellation-free length
(:eq:`geometry-chord-segment-lengths`), only a slot containing an end is
cut, by the one subtraction the cut needs, and an empty interval
(:math:`t_1 \le t_0`) has every slot 0. On a parallel line the home slot
(the one of infinite length) holds :math:`\max(0, t_1 - t_0)`, infinite to
:math:`t_1 = +\infty`, and every other slot 0.
:meth:`~orpheus.geometry.chord.Chord.lengths_beyond` is the special case
:math:`t_1 = +\infty`, bit for bit. ``start`` and ``stop`` broadcast against
the lines' batch, so several stops per line are one call on lines of
shape ``(n, 1)`` and stops of shape ``(n, q)``.

Why not ``lengths_beyond(t0) - lengths_beyond(t1)``: the difference of two
half-lines subtracts the cut slot's length from itself, cancelling, and on
a parallel line it is :math:`\infty - \infty`. The clip at the slot's
own length is not inert: when an end lies an ulp past a crossing, the
cut can exceed the stored length by an ulp. `[M]` 2026-10-11, the elegance
review: with ends one ulp inside a slot's crossings, the clip binds on 54 000
of 1 179 480 slots, by at most :math:`1.6 \times 10^{-15}` relative;
uniformly drawn ends never reach it.

The line integral of a per-region field
---------------------------------------

The optical depth of a run is
:math:`\tau = \sum_{\rm slot} \Sigma_{t,\,\rm region(slot)}\,\ell_{\rm slot}`,
and :meth:`Chord.line_integral <orpheus.geometry.chord.Chord.line_integral>`
forms it for any per-region field :math:`f` over any slot lengths of the
chord, ``(..., S)`` or ``(..., k, S)`` for :math:`k` runs per line
(``slot_length``, ``lengths_between``, a transit of them, ``to_wall``):

- **The field has one value per region, refused otherwise**
  (``ValueError``, *a per-region field holds one value per region*). The
  shape is checked because the two natural mistakes are silent: an extra
  value would be read as the cavity's (the inner exterior is code
  :math:`n`), and a missing one would make the outermost region void.
  `[M]` 2026-10-11, the elegance review, on a draft of the Peierls ray
  layer that indexed the field by slot region with no shape check: one
  value short read 2.856 for 5.914, and one value too many gave the cavity
  :math:`\Sigma = 4`, 10.72 for 7.10.
- **The exteriors are void**: codes :math:`n` and :math:`n + 1` read 0
  (:ref:`chart-and-chord-crossing-order`).
- **A slot where the field is 0 adds exactly 0**, even at infinite length:
  the product is formed only where the field is nonzero, so a void cavity
  crossed by a parallel line adds 0 rather than :math:`0 \times \infty`.

It is the one spelling of an optical depth on a chord. Its consumers:
the characteristic reference's period
(:meth:`LinePeriod.optical_depth
<orpheus.derivations.continuous.characteristic.closure.LinePeriod.optical_depth>`)
and its impact panels' depth outside each panel
(:class:`~orpheus.derivations.continuous.characteristic.lines.ImpactPanels`),
and every optical depth of the Peierls ray layer.

The cosine at a surface
-----------------------

Where a line crosses :math:`c = r` the outward normal of the surface is
:math:`Px/r` on the cylinder and the sphere (the kept-space position over
its norm), and at the crossing the kept-space position is the foot plus
:math:`\pm h(r)` along :math:`P\Omega/|P\Omega|`, the foot being normal to
:math:`P\Omega`. So

.. math::

   |\Omega\cdot\hat n| \;=\; \frac{|P\Omega\cdot Px|}{r}
     \;=\; \frac{|P\Omega|\,h(r)}{r},

with :math:`h(r)` the half-chord, formed from the image's level; on the
slab it is :math:`|\Omega_x|`.
:meth:`Chord.cosine_at <orpheus.geometry.chord.Chord.cosine_at>` returns
it, 0 where the line does not cross :math:`r`. On the sphere it is
:math:`h(r)/r`, the Peierls exit cosine :math:`\mu_{\rm exit}`; on the
cylinder it is the cosine in 3-D, and the in-plane cosine :math:`h/r` of
the Knyazev expansions is the same number only on a line normal to the
axis (:math:`|P\Omega| = 1`), which every Peierls ray is.

.. _chart-and-chord-region-half-lengths:

The orbit-space lengths of an impact parameter
----------------------------------------------

:func:`~orpheus.geometry.chord.region_half_lengths` is the orbit-space
part of :eq:`geometry-chord-segment-lengths`, before the obliquity: from
the half-chords :math:`h_k` at the breakpoints, ``(..., n + 1)``, 0 where
the line does not cross, the length of each region on one side of the
closest approach, ``(..., n)``. The radial chord reads its inbound and
outbound slots from it, and a consumer that holds an impact parameter and
no line reads it directly:
:func:`~orpheus.derivations.common.kernels.chord_half_lengths`, the
per-region half-chords of collision probability and of the Peierls
:math:`P_{ss}` and specular transmissions, is
``region_half_lengths(breakpoints, half_chord(breakpoints, y, 0))``, the
same for the cylinder and the sphere. `[M]` 2026-10-11, the archivist's
probe against mpmath at 50 digits on the three fixtures of
``tests/gates/derivations/test_chord_half_lengths.py`` (2000 uniform
impact parameters, near-tangent ones down to :math:`10^{-15}` relative,
every radius and 0): the hand-written difference of roots it replaced
lost up to :math:`7.6 \times 10^{-3}` relative near a tangency on the
three-region partition :math:`(0.3, 1.1, 2.0)`, :math:`5.0 \times 10^{-7}`
and :math:`2.0 \times 10^{-6}` on the thin shells; the kernel form is
within :math:`4.4 \times 10^{-16}` on all three, and keeps every exact 0.
The values of collision probability moved with it, toward the
cancellation-free value; no pin moved (the test-architect's red set,
``scratch/characteristic_architecture/p2/gate_spec.md`` §C: 583 passed and
0 failed over the 18 consuming targets, not-slow).

The consumers
-------------

`[M]` 2026-12-16, an AST pass over the 415 ``.py`` files under
``orpheus/`` (absolute ``import`` and ``from`` statements; a known
importer, ``orpheus.cp.solver``, as the positive control): 13 modules
outside the kernel import ``orpheus.geometry.line``,
``orpheus.geometry.chord``, the line quotient's names (``ORIENTED_LINES``,
``LineQuotient``, ``LineFibre``, ``OrientedLines``) from
``orpheus.geometry.manifold``, or the references'
``orpheus.derivations.common.body_forms``; 12 are reference code and 1 is
production. Of the eight characteristic modules, ``assembly``, ``basis``,
``lines``, ``reading``, ``reference`` and ``walls`` read ``body_forms``
(the line box, the directions at a point, the stratum predicate and the
measure density), and the Peierls geometry reads its radial flag and its
coordinate word (``BodyForms.radial``, ``BodyForms.coord``).

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Module
     - What it reads
   * - the characteristic reference, eight modules (``walls``,
       ``basis``, ``closure``, ``transport``, ``assembly``, ``lines``,
       ``reading``, ``reference``)
     - the chord, transits, levels and directions throughout
       (:ref:`theory-characteristic-reference`); ``rays_at``,
       ``rays_at_closest_approach``, ``advanced`` and ``take`` for the
       nodes of the rule along a line (:ref:`chart-and-chord-rays-at`);
       ``line_integral`` for the
       period's depth and the impact panels' outside depth;
       ``half_chord`` for the impact rule's chords, its span and the
       inverse map :math:`y \mapsto b`, each 0 ulp from the form it
       replaced; ``refined_at`` and ``coarsening`` for the
       reading at a point, the panel basis and the traversal rule on a
       chord through a refinement (:ref:`chart-and-chord-refinement`)
   * - the Peierls reference
       (``orpheus.derivations.continuous.peierls_nystrom.geometry``)
     - ``rays_from`` once per observer for every ray reading, the
       ``line_integral`` depths and ``cosine_at`` (:ref:`peierls-ray-layer`);
       ``half_chord`` for the specular sphere's exit cosine
   * - the F\ :sub:`N` sphere reconstruction
       (``orpheus.derivations.continuous.fn_method.sphere.flux_reconstruction``)
     - ``rays_from`` along the backward directions, ``to_wall`` for the
       distance back to the surface and ``orbit_coordinate_at`` for the
       radius along it (:ref:`fn-method-flux-recon-V_fn-flux-sphere-2`)
   * - ``orpheus.derivations.common.kernels``
     - ``half_chord`` and ``region_half_lengths`` for
       ``chord_half_lengths``
   * - the flat-source collision-probability reference
       (``orpheus.derivations.continuous.flat_source_cp.geometry``)
     - the references' ``BodyForms.beam_density`` as its weight over the
       impact parameter
   * - ``orpheus.cp.solver`` (production)
     - the line quotient's fibre over :math:`\hat e_x`,
       ``partition.lines.over(e_x)`` (``ConcentricPartition.lines`` is
       ``ORIENTED_LINES.quotient(partition.quotient.by)``), read
       once: its ``density`` is the weight over the impact parameter and
       its ``lines`` the representative lines
       (:ref:`chart-and-chord-measure`); ``ConcentricPartition.chord`` for
       its chords (#641, W0)

Collision probability is the only production consumer, and it reads the
density and the chord: its rule over the impact parameter stays its own
(:ref:`chart-and-chord-deferred`).


.. _chart-and-chord-location:

Point location — three questions, three answers
===============================================

"Which region owns :math:`c = r_k`?" is three questions, told apart by
what is being located (the boundary-point question of the plan, ruled by
the user on 2026-10-05).

**A segment of a line.** Answered by the crossing order
(:ref:`chart-and-chord-crossing-order`): no point is located and no
convention is involved.

**A point with a direction** (a particle on a surface after a
distance-to-boundary step). The region it is in is the region its
direction points into. The kernel answers it with the crossing that put
the particle there: the step that hits a surface produces a crossing
(the breakpoint :math:`k` and the sense), and the region entered is read
from it. A function of (point, direction) cannot do this, because a
computed point is never exactly on :math:`c = r_k`, so it cannot tell
"on the surface" from "one ulp off it" (refuted as a spelling:
:ref:`chart-and-chord-refuted`). On a tangency there is no crossing and
the particle stays on the outer side; on a line lying in a surface the
answer is the typed interface.

**A bare point** (evaluating a field, binning a tally, the region of a
quadrature node). For a field continuous across the interface every
owner gives the same value; for a discontinuous one (cross sections, an
emission density) the value at :math:`r_k` is genuinely two-valued. The
preferred answer is that the producer which places a point records its
region (the characteristic reference's panel basis carries each node's
panel), so a consumer never re-locates it. Where a bare
locator is still needed,
:meth:`ConcentricPartition.region_containing
<orpheus.geometry.chord.ConcentricPartition.region_containing>` is
**inner-owns on the closed domain** :math:`[r_0, r_n]`. A non-finite
coordinate (NaN or :math:`\pm\infty`) is refused rather than located, and
so is a negative one on a chart whose coordinate is a distance (the
cylinder, the sphere), which would otherwise land in a cavity that a
solid body does not have:

.. math::

   \text{region } 0 = [r_0, r_1], \qquad
   \text{region } j = (r_j, r_{j+1}] \quad (j \ge 1),

with the two exteriors out of range: the inner exterior :math:`n` below
:math:`r_0` (the cavity of a hollow cylinder or sphere, the half-space
:math:`x < r_0` of a slab) and the outer exterior :math:`n + 1` above
:math:`r_n`, the same codes the crossing order uses. Inner-owns puts the outer surface :math:`c = r_n` in the
last region, where the boundary condition acts, and partitions the
closed domain exactly; outer-owns would leave the outer surface outside
every region. The domain is :math:`[r_0, r_n]`, not :math:`[0, R]`: on a
hollow body the cavity belongs to no material
(:ref:`chart-and-chord-refuted`).
The interval body is one place,
:meth:`LevelCuts.interval_of <orpheus.geometry.region_partition.LevelCuts.interval_of>`
(:doc:`region_partition`); this method keeps the two refusals of an orbit
coordinate and delegates the rest. A point in space is located by moving it
into the canonical frame with the pose's inverse and taking the orbit
coordinate first.

`[M]` 2026-10-05, the 1-ulp brackets (``nextafter``) pin the comparison
operator as well as its side. Sphere :math:`(0, 0.3, 1.1, 2.0)`: at
:math:`0, 0.3, 0.3^+, 0.3^-, 1.1, 1.1^+, 2.0, 2.0^+` the regions are
0, 0, 1, 0, 1, 2, 2 and 4 (the outer exterior); at :math:`-0.3`
the call is refused. Hollow sphere :math:`(0.4, 1.1, 2.0)`: at
:math:`0.4` region 0, at :math:`0.4^-` and at 0 the inner exterior (code
2). Slab :math:`(-0.7, 0.3, 1.1, 2.0)`: at :math:`-0.7` region 0, at
:math:`-0.7^-` the inner exterior (code 3), at 0.3 region 0, at 2.0
region 2.

The reference code locates through this locator: the Peierls
reference's ``region_of`` is ``region_containing`` on its partition, and
its outer-biased ``which_annulus`` (at :math:`r = r_k` exactly it
answered :math:`k + 1`) was retired in #578. Production still spells
point location its own way, with both conventions in Monte Carlo (#596)
and a :math:`10^{-12}` band in the method of characteristics (#595);
:ref:`chart-and-chord-deferred` has the census.


.. _chart-and-chord-refinement:

Refining a partition at a level
===============================

A consumer that reads a quantity at an orbit coordinate :math:`c` often
needs :math:`c` to be a breakpoint, so that every line through the level
crosses it at a slot end and the quantity there is read at a crossing,
not inside a slot. Two verbs of
:class:`~orpheus.geometry.chord.ConcentricPartition` serve it, a
refinement and the map back:

- :meth:`ConcentricPartition.refined_at(c)
  <orpheus.geometry.chord.ConcentricPartition.refined_at>` is the same
  partition, on the same chart and pose, with :math:`c` among its
  breakpoints, and the partition itself (the same object) when :math:`c`
  already is one. The level must lie on the closed domain
  :math:`[r_0, r_n]`, so the refinement keeps the ends; outside it the
  call is refused, *a refinement keeps the ends*.
- :meth:`ConcentricPartition.coarsening(coarse)
  <orpheus.geometry.chord.ConcentricPartition.coarsening>` is the region
  of ``coarse`` holding each region of this partition, ``(n,)``: the map a
  refinement carries onto what it refines. It is refused unless this
  partition refines ``coarse``: the same chart, the same two ends, and
  every breakpoint of ``coarse`` among its own. A region of the
  refinement lies in exactly one region of ``coarse`` (its breakpoints
  include the coarse ones), so the map is the coarse region containing
  each fine region's lower end, ``searchsorted(coarse, fine[:-1],
  side="right") - 1``, with no tie to break.

`[M]` 2026-10-12 (the archivist's probe on the working tree), the sphere
:math:`(0, 0.5, 1.5, 2)`: ``refined_at(1.2)`` has the breakpoints
:math:`(0, 0.5, 1.2, 1.5, 2)` and coarsens onto the sphere as
:math:`(0, 1, 1, 2)`; ``refined_at(1.5)`` is the sphere itself; 2.5 is
refused; and the sphere's ``coarsening`` onto its own refinement is
refused, since the sphere does not refine it. The laws are gated, on the
three charts, by ``tests/gates/geometry/test_chord_refinement.py``,
written by the test-architect for P3 step 3: the inserted level with the
chart, the pose and the ends kept; the refusal outside the ends; the
coarsening against a hand loop over each fine region's midpoint; and the
refusal of a partition that is not a refinement.

**Why the kernel holds them.** "The coarse region of each fine region" was
spelled by hand three times in the characteristic reference (its panel
basis's region of each panel, its traversal rule's panel of each region,
and its reading's cross section of each split panel), and its reading
refined a partition by an inline insertion
(:ref:`theory-characteristic-reference`). The refinement is a fact about
the partition, as the locator of :ref:`chart-and-chord-location` is, so
it is the kernel's: the three spellings read ``coarsening``, and the
reading's point is inserted by ``refined_at`` (the elegance review's S2,
2026-10-12). Its consumers, the characteristic reference's reading at a
point and its traversal rule built on a chord through a refinement, are
:ref:`characteristic-target-graded-reading`.

A chord through ``refined_at(c)`` crosses the level :math:`c` wherever a
line reaches it, by the crossing law of the chord
(:ref:`chart-and-chord-level`): the point read from the level's own
parameter, ``parameters_at(c, side)``, is then that crossing's parameter
to the bit. A line tangent to the level (:math:`b = c`) does not cross it
(:ref:`chart-and-chord-tangency`), and there the point is the line's
closest approach, which is already a slot end.


.. _chart-and-chord-measure:

The measure on lines
====================

The invariant density
---------------------

The space of oriented lines in :math:`\mathbb{R}^3` carries a density
invariant under every rigid motion, unique up to a constant (the
kinematic density of integral geometry): for each direction, the area
element of the plane normal to it,

.. math::
   :label: geometry-measure-on-lines

   \mathrm{d}L = \mathrm{d}A_\perp\,\mathrm{d}\Omega,
   \qquad
   \int \ell_j(L)\, \mathrm{d}A_\perp = m_j \quad \text{for every } \Omega,

where :math:`\ell_j(L)` is the length the line :math:`L` spends in region
:math:`j` and :math:`m_j` the region's measure: slicing a region into
parallel lines of one direction and summing their lengths gives its
volume. It is the disintegration of the phase-space measure
:math:`\mathrm{d}x\,\mathrm{d}\Omega` along the streaming flow
:math:`x \mapsto x + s\Omega` (the cross-domain review's frame B).

A 1-D problem never integrates over all of these lines: a motion of
:math:`G_c` carries a line onto a line with the same chord, so the
measure it reads is :math:`\mathrm{d}L` pushed onto the orbit space of
lines under :math:`G_c`, per unit measure of the translations :math:`U`
(per unit height on the cylinder, per unit transverse area on the slab).
The subsections below build that orbit space and read the density off
it; the closed forms it gives on the three rows are

.. list-table::
   :header-rows: 1
   :widths: 14 26 60

   * - Row
     - Density for one direction
     - Why
   * - sphere
     - :math:`2\pi b\,\mathrm{d}b`
     - the lines of one direction through the annulus of radii
       :math:`b, b + \mathrm{d}b` about the centre, in the normal plane
   * - cylinder (per unit height)
     - :math:`2|P\Omega|\,\mathrm{d}b`
     - the two in-plane lines at :math:`\pm b`; a beam of in-plane width
       :math:`\mathrm{d}b` is :math:`|P\Omega|\,\mathrm{d}b` wide normal
       to :math:`\Omega`, per unit height along the axis
   * - slab (per unit area of a plane)
     - :math:`|\Omega_x|`, independent of :math:`b`
     - the lines of one direction crossing unit area of a plane
       :math:`x = \text{const}`; the slab's lines of one direction have
       no impact parameter

.. implements:: geometry-measure-on-lines
   :by: orpheus.geometry.manifold.LineFibre.density

   **Implemented by** ``LineFibre.density``, the plane's orbit volume at
   the fibre coordinate times the speed :math:`|P_{U^\perp}\Omega|` that
   ``Realization.projected_speed`` answers; the references' own closed
   form is ``BodyForms.beam_density``,
   :math:`S_{d-2}\,b^{d-2}\,|P\Omega|` by coordinate word.

.. implements:: geometry-measure-on-lines
   :by: orpheus.geometry.symmetry.Realization.projected_speed

.. implements:: geometry-measure-on-lines
   :by: orpheus.derivations.common.body_forms.BodyForms.beam_density

The lines are a G-space, not a point space
------------------------------------------

An oriented line is a direction :math:`\Omega` and its foot :math:`p`,
the point of the line closest to the origin, which lies in the impact
plane :math:`\Omega^\perp`; so a line is six numbers :math:`(\Omega, p)`
with :math:`|\Omega| = 1` and :math:`p\cdot\Omega = 0`, and the space of
oriented lines is a manifold of dimension 4 sitting in
:math:`\mathbb{R}^6`. A rigid motion :math:`(Q, t)` carries a line to a
line,

.. math::

   (Q, t)\cdot(\Omega, p) \;=\;
   \bigl(Q\Omega,\ P_{(Q\Omega)^\perp}(Qp + t)\bigr),

the image of the foot projected back onto the impact plane of the image
direction (the image line's own foot). The action is spelled once, as
:meth:`Line.moved_by <orpheus.geometry.line.Line.moved_by>`: a
:class:`~orpheus.geometry.line.Line` is the element of the line space, and
the space's image map reads its six columns as a line
(:meth:`OrientedLines.line <orpheus.geometry.manifold.OrientedLines.line>`),
moves it and writes the columns back
(:meth:`OrientedLines.columns <orpheus.geometry.manifold.OrientedLines.columns>`).
An earlier build carried a second spelling on the columns, which agreed
with ``moved_by`` on every direction bit and differed on the foot by up to
:math:`8.9 \times 10^{-15}` (`[M]` 2026-12-16, 64 seeded motions times 256
seeded lines, ``scratch/ontology/w6/open/U6/pass3/probes/q19_two_spellings.out``);
``moved_by``'s values stand, since the chord and the references read it.
Because the action has one spelling, its gates hold it to what neither
spelling provides:
``test_orbit_space.py::test_the_action_on_lines_moves_their_point_sets``
moves two points of each seeded line as points of :math:`\mathbb{R}^3`
and finds them on the image line in the order of its direction (a reversed
direction and an unprojected foot each redden it, in process), and
``test_the_action_on_lines_is_a_group_action`` checks the identity, the
composition law and the inverse. This is a group action of :math:`E(3)`.
But a line has no position in :math:`\mathbb{R}^3`: it is not a point of
the space the motions act on, it has no orbit barycentre, and none of a
point quotient's derived data (a flat section, a fold into a chamber, the
realization the section is read from) exists on it.

The G-spaces of ``orpheus.geometry.manifold`` are therefore a closed sum
of two kinds. :class:`~orpheus.geometry.manifold.PointSpace` is a space
whose points are points of an ambient Euclidean space the motions act on
(the sphere, the ball, the circle, the interval, :math:`\mathbb{R}^n`, and
a :class:`~orpheus.geometry.manifold.Quotient` of one of them), and it
names the arm of its orbit spaces once (the flat arm on
:math:`\mathbb{R}^n`, the sphere arm on the sphere, the trivial arm on a
base no derivation reads). :class:`~orpheus.geometry.manifold.OrientedLines`
is the lines, the one instance
:data:`~orpheus.geometry.manifold.ORIENTED_LINES` (name ``lines_R3``,
dimension 4, ambient dimension 6, acted on by the motions of
:math:`\mathbb{R}^3`). Both are G-spaces and both have orbit spaces,
under the one head :class:`~orpheus.geometry.manifold.OrbitSpace` (a
base, a group ``by`` and the name ``base/by``): the orbit space of a
point space is a :class:`~orpheus.geometry.manifold.Quotient`, that of the
lines a :class:`~orpheus.geometry.manifold.LineQuotient`. Asking a
``Quotient`` of the lines is refused at construction with ``TypeError``,
"an oriented line is not a point, so the lines have no Quotient: their
orbit space under <group> is ORIENTED_LINES.quotient(...), a
LineQuotient."
The gates ``test_orbit_space.py::test_every_g_space_is_a_point_space_or_the_lines``
and ``test_a_line_quotient_is_not_a_quotient`` hold the sum closed.

The line quotient is a bundle over the directions
-------------------------------------------------

Forgetting the foot maps a line onto its direction, and a motion
:math:`(Q, t)` acts on directions through its linear part :math:`Q`
alone. So the orbit map of lines under :math:`G = G_c` covers the orbit
map of directions under the linear group :math:`\mathrm{lin}(G) = L`,
and the orbit space of lines is a bundle over the direction orbit space

.. math::

   \pi:\ \text{lines}/G \;\longrightarrow\; S^2/\mathrm{lin}(G),
   \qquad [\Omega, p] \mapsto [\Omega],

whose fibre over a direction :math:`\Omega` is the set of lines along
:math:`\Omega` modulo the motions of :math:`G` that keep :math:`\Omega`.
A motion :math:`(Q, t)` keeps the direction when :math:`Q` lies in the
isotropy :math:`H_\Omega = \{Q \in L : Q\Omega = \Omega\}`, and it moves
the foot by :math:`p \mapsto P_{\Omega^\perp}(Qp + t)`, where :math:`t`
ranges over the translations :math:`U` of :math:`G` (on the three rows,
whose groups are a linear group together with the translations along
:math:`U`). Restricted to :math:`\Omega^\perp`, :math:`Q \in H_\Omega` is
an orthogonal map of the plane, and a translation :math:`u \in U` moves
the foot by its projection :math:`P_\Omega u`. The fibre is the impact
plane modulo a group of plane motions:

.. math::

   \pi^{-1}[\Omega] \;\cong\; \Omega^\perp \big/
   \bigl\langle H_\Omega|_{\Omega^\perp},\ P_\Omega U \bigr\rangle,

an orbit space of :math:`\mathbb{R}^2`, so it has 0, 1 or 2 coordinates
and its orbit volume is the flat arm's own
(:class:`~orpheus.geometry.orbit_volume.OrbitVolume`). The code reads the
two factors as the line quotient's
:attr:`~orpheus.geometry.manifold.LineQuotient.spatial`
(``RealSpace(3).quotient(by)``, whose image of a line the chord reads) and
:attr:`~orpheus.geometry.manifold.LineQuotient.direction_factor`
(``SPHERE.quotient(by.linear_part())``, the base of the bundle), and the
fibre as :meth:`LineQuotient.over
<orpheus.geometry.manifold.LineQuotient.over>`. ``ORIENTED_LINES.quotient(by)``
is memoised per group, so every consumer of one body reads one object.

The fibre over a direction
--------------------------

:meth:`~orpheus.geometry.manifold.LineQuotient.over` builds the fibre in
five steps, and returns it as a
:class:`~orpheus.geometry.manifold.LineFibre` (its quotient, the
direction asked, its impact axes, its plane and its speed). The
direction is admitted first, by the law of a line's direction,
:meth:`Line.direction_refusal <orpheus.geometry.line.Line.direction_refusal>`
(a finite unit vector to 8 ulp, refused and never renormalised), the one
law the space of oriented lines also asks: ``over`` keeps no tolerance of
its own, so a direction 1e-13 off unit length is refused at ``over`` and
not later at ``fibre.lines``
(``test_over_admits_exactly_the_directions_of_lines``).

1. **The speed** :math:`|P_{U^\perp}\Omega|` is asked of the group,
   :meth:`Realization.projected_speed
   <orpheus.geometry.symmetry.Realization.projected_speed>`, at the
   direction asked.
2. **The chamber.** The direction quotient answers the motion
   :math:`g` of its group that carries :math:`\Omega` onto its
   representative :math:`\Omega_0 = g\Omega` on the chamber,
   :meth:`Quotient.carry <orpheus.geometry.manifold.Quotient.carry>`, and
   the representative itself,
   :meth:`Quotient.representative <orpheus.geometry.manifold.Quotient.representative>`.
   Both come from the one body that folds a point onto the chamber, so the
   representative is :math:`g\Omega` to a few ulp, at any distance from
   an axis (below).
3. **The isotropy** :math:`H_{\Omega_0}` is the direction quotient's
   :meth:`Quotient.isotropy <orpheus.geometry.manifold.Quotient.isotropy>`
   at the representative, where it is coordinate-aligned.
4. **The impact axes** :math:`(e_1, e_2)` of :math:`\Omega_0^\perp`
   (:meth:`ImpactAxes.at <orpheus.geometry.manifold.ImpactAxes.at>`):
   :math:`e_2 = P_{\Omega_0} e_a / |P_{\Omega_0} e_a|` and
   :math:`e_1 = e_2 \times \Omega_0`, where :math:`a` is the translation
   axis least aligned with :math:`\Omega_0`, else the coordinate axis
   least aligned with it (the last on a tie). The choice is what gives the
   planar group a coordinate section: the projected translations lie along
   :math:`e_2` (one translation axis) or span the plane (two). The axes
   are one value with the steps of the translations
   (:class:`~orpheus.geometry.manifold.ImpactAxes`: ``columns`` and
   ``steps``, the axes the projected translations span: none, :math:`e_2`,
   or both). Until 2026-12-16 the axis :math:`a` fell back to the group's
   rotation axis before the coordinate axes; no row of
   ``test_oriented_lines.py`` reads that tier, and it went.
5. **The plane.** The planar group is generated by the elements of
   :math:`H_{\Omega_0}` read in the axes (:math:`F^\top Q F` with
   :math:`F = (e_1, e_2)`), its rotation generators read the same way, and
   the unit translations along the steps; the fibre's plane is
   ``RealSpace(2).quotient(planar.orbit_stabiliser)``, the plane modulo
   the group that point quotient is keyed by. The axes are then carried
   back to :math:`\Omega` by :math:`g^{-1}`
   (:meth:`ImpactAxes.carried_by <orpheus.geometry.manifold.ImpactAxes.carried_by>`).
   Since :math:`g` conjugates :math:`H_{\Omega_0}` onto
   :math:`H_\Omega` and fixes the span of the translations, the planar
   group read in the carried axes is the same group, so the fibre answers
   for the direction asked: its lines run along :math:`\Omega`, and its
   density is the representative's.

A line along :math:`\Omega` is its foot, and the foot read in the axes is
a point of :math:`\mathbb{R}^2`. So the fibre's three maps are the
plane's: :meth:`LineFibre.coordinates
<orpheus.geometry.manifold.LineFibre.coordinates>` reads the feet in the
axes and takes their orbit coordinates (refusing a line along another
direction), :meth:`LineFibre.lines
<orpheus.geometry.manifold.LineFibre.lines>` lifts orbit coordinates by
the plane's section, carries the lift into space by the axes and returns
the lines through it along :math:`\Omega`, and
:meth:`LineFibre.density <orpheus.geometry.manifold.LineFibre.density>`
is

.. math::

   \varrho_\Omega(q) \;=\; V\bigl(|s(q)|\bigr)\;|P_{U^\perp}\Omega|,

with :math:`s` the plane's section lift and :math:`V` the plane's orbit
volume at that radius, ``plane.orbit_volume.at``: the constant
:math:`V_k |W| / 2` times :math:`T'(r)` for a section of exponent
:math:`k` and Weyl group of order :math:`|W|`.

**Why the speed is the Jacobian.** The measure is counted per unit
measure of :math:`U`, and the orbit volume of the plane counts the feet
per unit of the projected translations :math:`P_\Omega U`. The two units
differ by the factor by which :math:`P_\Omega` shrinks a unit cell of
:math:`U`. For one translation axis :math:`u`, the projected cell has
length :math:`|P_\Omega u| = \sqrt{1 - (u\cdot\Omega)^2} = |P_{u^\perp}\Omega|`.
For two, :math:`U = \mathrm{span}(u_1, u_2)` with unit normal :math:`n`,
the projection of the unit square onto :math:`\Omega^\perp` has area
:math:`|\det(P_\Omega u_1, P_\Omega u_2)|`. The area form of the plane is
:math:`(a, b) \mapsto \Omega\cdot(a \times b)`, and since
:math:`P_\Omega u_i = u_i - (u_i\cdot\Omega)\Omega` and every cross product
with :math:`\Omega` is normal to :math:`\Omega`,
:math:`\Omega\cdot(P_\Omega u_1 \times P_\Omega u_2) = \Omega\cdot(u_1 \times u_2) = \Omega\cdot n = \Omega_n`,
so the area is :math:`|\Omega_n|`, the norm of the component of
:math:`\Omega` normal to :math:`U`, which is :math:`|P_{U^\perp}\Omega|`. In both cases the Jacobian is the norm of
:math:`\Omega`'s components on the axes transverse to the translations,
which is what ``projected_speed`` computes
(``scaled_norm(directions[..., transverse_axes])``); its docstring states
both readings, the image's speed and this Jacobian. `[M]` 2026-12-16
(the archivist's probe, 2000 seeded directions per case): the determinant
of :math:`P_\Omega` restricted to :math:`U` against
:math:`|P_{U^\perp}\Omega|` agrees to :math:`3.9 \times 10^{-16}` relative,
for :math:`\dim U = 1` and :math:`\dim U = 2`.

**The three rows.** `[M]` 2026-12-16, the archivist's probe at the
direction :math:`\hat e_x` and at one generic direction
:math:`\Omega_g \propto (0.314, 0.577, 0.755)`, density at the fibre
coordinate 0.7 where the fibre has one:

.. list-table::
   :header-rows: 1
   :widths: 14 14 14 9 9 40

   * - Row, group
     - Direction factor
     - Fibre coordinates
     - :math:`k`
     - :math:`|W|`
     - :math:`\varrho_\Omega`
   * - slab, ``T_yz:O2_x``
     - :math:`S^2/O(2)_x`
     - 0 (two projected translations span the plane)
     - 1
     - 1
     - :math:`|\Omega_x|`: 1 at :math:`\hat e_x`, 0.31389 at
       :math:`\Omega_g`
   * - cylinder, ``T_z:Dinfh``
     - :math:`S^2/D_{\infty h}`
     - 1, the impact parameter :math:`b \ge 0`
     - 1
     - 2
     - :math:`2|P\Omega|`: 2 at :math:`\hat e_x`, 1.31322 at
       :math:`\Omega_g`
   * - sphere, ``O3``
     - :math:`S^2/O(3)`
     - 1, the impact parameter :math:`b \ge 0`
     - 2
     - 2
     - :math:`2\pi b`: 4.39823 at both

At :math:`\hat e_x` the impact axes are :math:`e_1 = \hat e_y`,
:math:`e_2 = \hat e_z` on all three rows, so the representative line at
fibre coordinate :math:`b` runs along :math:`\hat e_x` through
:math:`b\,\hat e_y` (`[M]` 2026-12-16, the foot read back at
:math:`b = 0.7` on the cylinder and the sphere). On the cylinder the plane
is :math:`\mathbb{R}^2` modulo the translations along :math:`e_2` (the
projected axis) and the reflection of :math:`e_1`: one coordinate folded at a wall, :math:`|W| = 2`,
:math:`V = 2`, the two lines at :math:`\pm b`. On the sphere it is the
plane modulo :math:`O(2)`, exponent 2: :math:`V = 2\pi b`. On the slab the
two projected translations leave no coordinate: :math:`V = 1` and the
density is the speed alone. The gate
``test_oriented_lines.py::test_the_density_on_the_three_rows_by_hand``
(``l0``, ``verifies("geometry-measure-on-lines")``) types the three
closed forms by hand and holds the fibre's density to them pointwise.

A direction in the span of the translations is refused
------------------------------------------------------

Where :math:`\Omega \in U` (the slab's in-plane directions, the cylinder's
axis, every direction of :math:`E(3)`), the translation along each line
fixes it: the line's stabiliser contains a copy of :math:`\mathbb{R}` and
is not compact, the speed :math:`|P_{U^\perp}\Omega|` is zero, and
:math:`P_\Omega U` loses rank. The lines along such a direction carry no
measure per unit measure of :math:`U`, so
:meth:`~orpheus.geometry.manifold.LineQuotient.over` raises
``ValueError`` when the speed at the direction asked is at most
:math:`10^{-12}` (with no translation the speed is 1, so the test alone
says it), with the message "the
direction ... lies in the span of the translations along [...], so a
translation along each line fixes it: the stabiliser of a line is not
compact and the lines have no measure per unit measure of the
translations" (``test_a_direction_in_the_span_of_the_translations_is_refused_by_name``).
The set refused has measure zero on the sphere of directions, so the
refusal costs the line measure nothing; it is the fibre that does not
exist there, not a value that is small.

One reading stands for the generic stratum
------------------------------------------

The fibre's orbit volume is the fibre's own. At a direction whose
isotropy is larger than the generic one (on a mirror of :math:`L`, on the
rotation axis), the plane is quotiented by more, and its orbit volume is
that fibre's, which is not the density of the disintegration of the line
measure there. The directions of larger isotropy have measure zero, so the
disintegration's density on them is the generic value, and a consumer
that reads the fibre at a special direction must know that the generic
value is the one the measure wants. The gate
``test_oriented_lines.py::test_one_reading_stands_for_the_generic_stratum``
reads the fibre's orbit volume at 8 seeded generic directions per group
(``default_rng(20261216)``) and finds one value; ``test_the_cp_direction_reads_the_generic_fibre``
checks that :math:`\hat e_x`, the direction collision probability asks,
reads that generic value on the 1-D cylinder and on the sphere.

The motion that carries a direction to its representative
-----------------------------------------------------------

:meth:`Quotient.carry <orpheus.geometry.manifold.Quotient.carry>` answers,
for a point :math:`x` of the base, the element :math:`g` of the group with
:math:`gx` the representative of :math:`x`'s orbit on the chamber. It is
built by the same body that folds a point onto the chamber (the
translations dropped, the turn about an axis read from :math:`(x, y)` by
``hypot``, the turn of :math:`SO(3)` onto the ray, the reflections in the
walls the point lies behind), which returns the folded point and the
motion together; the folded point is the representative, so
:math:`gx` and the representative agree to a few ulp by construction, and
the gate holds it on 51 orbit spaces (37 flat, 14 of the sphere). Every
length in the fold is taken by the scaled norm
(:func:`~orpheus.geometry.symmetry.scaled_norm`), the Householder vector
of the turn onto the ray included, so the fold is homogeneous: for
:math:`O(3)` on :math:`\mathbb{R}^3` the representative of :math:`cx` is
:math:`c` times that of :math:`x` and the carry is the same, to 4 ulp, at
:math:`c = 10^{-170}` and :math:`10^{170}`, where the squares of the
coordinates underflow or overflow (``test_the_fold_is_homogeneous``). Where
the carrying element is not unique (a point on a wall, on an axis, at the
origin) it answers the one the fold builds: the identity on the axis, no
reflection in a wall the point lies on.

:meth:`Quotient.representative <orpheus.geometry.manifold.Quotient.representative>`
answers the point of the section that stands for each orbit, whichever
way the orbit is given: a base point is folded, a chart point (orbit
coordinates) is lifted by the section. The points are a set, read by one
rule in every verb that reads a set (``representative``,
``orbit_barycentres``, ``coordinates``, the action, and the measure's
unfolding of its nodes): an array of shape :math:`(n,)` is :math:`n`
points of one coordinate, always, and one point of :math:`d` coordinates
is spelled :math:`(1, d)`; a width that is neither the base's nor the
chart's is refused with that spelling in the message. Until 2026-12-16
the reading of :math:`(n,)` was decided per verb, so on a chart as wide
as the base ``representative`` read it as one point where
``orbit_barycentres`` read :math:`n` points and refused them.
:meth:`Quotient.carry <orpheus.geometry.manifold.Quotient.carry>` reads
one point, :math:`(d,)` or :math:`(1, d)`, and refuses more. The base
point and the chart point are told apart by width, in the one place the
chart reader also uses. Where the chart is as wide as the base, 9 of the
52 orbit spaces (on the flat base the trivial group and the seven groups
of coordinate mirrors, whose section is the whole space; on the sphere
the trivial group), the width reads every point as a base point;
there the representative of a chamber point is the point itself, so both
readings agree (``test_quotient_carry.py``).

**Why not the round trip.** Until 2026-12-16 the representative of a
direction was the section lift of its orbit coordinates. The lift loses
accuracy near an axis: on :math:`S^2/D_{\infty h}` the orbit
coordinate is :math:`\mu = \cos\theta` and the transverse component
:math:`s = \sin\theta` is recovered as :math:`\sqrt{1-\mu^2}`, whose
error is :math:`\varepsilon/s` relative, :math:`\varepsilon/s^2` in the
worst case after the cancellation (`[M]` 2026-12-16: :math:`6.66 \times
10^{-5}` relative at :math:`s = 10^{-6}`). It also takes a direction on a
mirror off that mirror by a rounding, so that the isotropy read there is
the trivial group and the fibre's fold is halved. The carried point keeps
both: ``test_the_representative_is_conditioned_near_the_axis`` holds the
transverse part to 4 ulp at :math:`s = 10^{-6}` and :math:`10^{-8}`, and
``test_a_direction_on_a_mirror_keeps_its_isotropy`` holds the isotropy on
the mirrors. The round trip put back reddens the conditioning rows, the
mirror rows, ``test_the_fibre_is_a_function_of_the_orbit`` (the fibre over
:math:`Q\Omega` is the fibre over :math:`\Omega` for seeded elements
:math:`Q` of each group) and ``test_the_fibre_over_an_asked_direction_reads_back_its_lines``
(`[M]` 2026-12-16, 27 rows red, in process).

The section lift stays where a point is built from orbit coordinates with
no point given: the representative of a chart point, the lines of a
fibre at given fibre coordinates, and the gates of the lift itself.

**The speed is read at the direction asked.** The speed is constant on a
direction's orbit, so it could be read at the chamber representative.
It is read at the direction asked, which needs no motion at all. When the
representative was the round trip through the orbit coordinates (above),
the choice was forced: `[M]` 2026-12-16 (the archivist's probe, 200
seeded directions per row on the cylinder) the speed read at that
representative departed from the speed at the direction asked by up to
:math:`4.4 \times 10^{-5}` relative at :math:`|P\Omega| = 10^{-6}`, and
by 0.49 at :math:`10^{-8}`. The carried representative no longer loses
those digits, and the speed stays where it needs nothing:
:class:`~orpheus.geometry.manifold.LineFibre` carries the speed read at
the direction asked, and the refusal of a direction in :math:`U` compares
that same speed with :math:`10^{-12}`.

The per-region identity, measured
---------------------------------

On the cylinder the density's :math:`|P\Omega|` and the chord's
obliquity :math:`1/|P\Omega|` cancel, so
:math:`\int_0^R \ell_j\,2|P\Omega|\,\mathrm{d}b = \int_0^R 2\ell_j^{\text{orbit}}\,\mathrm{d}b`
is the same annulus area for every direction. `[M]` 2026-10-05: the
per-region areas of the cylinder :math:`(0, 0.3, 1.1, 2.0)` along four
directions with :math:`|P\Omega| = 0.6, 0.28, 1, 10^{-6}` agree with
:meth:`CoordSystem.measure <orpheus.geometry.coord.CoordSystem.measure>`
to the same printed error for all four directions. The gates of
``tests/gates/geometry/test_line_measure.py`` hold this identity on
the cylinder, the spherical shells and the slab, reading the density as
``LineQuotient.over(Ω).density`` and the measure as
``orbit_volume.cell_measures``.

A second reading, measured by the elegance review of 2026-10-05: the
density of a row's lines is the measure of the coordinate system one
rank down, :math:`2\pi b\,\mathrm{d}b` being the cylindrical measure
over :math:`b` and :math:`2\,\mathrm{d}b` the Cartesian one folded onto
:math:`b \ge 0` (a sphere's
volume integrated with the cylindrical measure over :math:`b` came out
within :math:`9.2 \times 10^{-8}` at 20 000 midpoint cells; with the
Cartesian measure, :math:`-0.78`). The fibre makes the reading exact: the
fibre is the plane modulo a group, and its orbit volume is the measure of
that plane's own orbit space.

`[M]` 2026-10-05, the per-region identity on the kernel, the impact
parameter integrated by
:func:`~orpheus.derivations.common.quadrature_recipes.chord_quadrature`
with 16 nodes per panel: sphere :math:`(0, 0.3, 1.1, 2.0)`, every region
within :math:`3.7 \times 10^{-16}` of :math:`\tfrac43\pi(r_{j+1}^3 - r_j^3)`;
hollow sphere :math:`(0.4, 1.1, 2.0)`, within :math:`1.7 \times 10^{-16}`;
the same sphere with plain Gauss–Legendre panels at the radii (no
endpoint substitution), :math:`2.9 \times 10^{-5}`. The cylinder's
annulus areas with the same recipe: :math:`5.9 \times 10^{-7}` at 16
nodes per panel, :math:`1.4 \times 10^{-12}` at 32,
:math:`2.5 \times 10^{-16}` at 64. The recipe's substitution suits the
sphere's integrand :math:`b\,\ell(b)` better than the cylinder's
:math:`\ell(b)`; the verification spec's own probe
(``seed_spec_probes/p2_measure.py``, re-run 2026-10-05) reaches
:math:`2.7 \times 10^{-16}` at 16 nodes on the in-plane annuli with the
substitution :math:`b = r\sin\theta`, where plain Gauss–Legendre gives
:math:`4.1 \times 10^{-5}`. These figures were measured on the density
production then spelled by coordinate word; the fibre's density equals
that spelling, which the references keep as ``BodyForms.beam_density``,
to 1 ulp on 64 directions and 33 impact parameters per row (the agreement
gate of :ref:`chart-and-chord-line-agreement`), so they stand for the
fibre.

.. _chart-and-chord-cauchy:

Cauchy's mean chord
-------------------

Averaging the chord length over every line that meets a convex body,
weighted by :math:`\mathrm{d}L`:

.. math::
   :label: geometry-cauchy-mean-chord

   \bar\ell
   \;=\; \frac{\int \ell\,\mathrm{d}A_\perp\,\mathrm{d}\Omega}
              {\int \mathbf{1}_{\ell > 0}\,\mathrm{d}A_\perp\,\mathrm{d}\Omega}
   \;=\; \frac{4\pi V}{\int A_{\text{proj}}(\Omega)\,\mathrm{d}\Omega}
   \;=\; \frac{4\pi V}{4\pi \cdot S/4}
   \;=\; \frac{4V}{S},

the numerator by :eq:`geometry-measure-on-lines` for each direction, the
denominator by Cauchy's projection formula (the mean projected area of a
convex body is a quarter of its surface area). Per row, with the
densities above:

- **sphere** of radius :math:`R`:
  :math:`\int_0^R \ell\,2\pi b\,\mathrm{d}b \,/ \int_0^R 2\pi b\,\mathrm{d}b
  = \tfrac43\pi R^3/(\pi R^2) = \tfrac43 R`;
- **infinite cylinder**, per unit height:
  :math:`\int\!\mathrm{d}\Omega\int_0^R 2\ell^{\text{orbit}}\,\mathrm{d}b
  = 4\pi\cdot\pi R^2` and
  :math:`\int\!\mathrm{d}\Omega\int_0^R 2|P\Omega|\,\mathrm{d}b
  = 2R\cdot 2\pi\!\int_0^\pi \sin^2\theta\,\mathrm{d}\theta = 2\pi^2 R`,
  so :math:`\bar\ell = 2R = 4(\pi R^2)/(2\pi R)`;
- **slab** of width :math:`L`, per unit area:
  :math:`\int\!\mathrm{d}\Omega\,|\mu|\,(L/|\mu|) = 4\pi L` over
  :math:`\int |\mu|\,\mathrm{d}\Omega = 2\pi`, so :math:`\bar\ell = 2L`.

`[M]` 2026-10-05 on the kernel, :math:`R = L = 2`, the impact parameter
by ``chord_quadrature`` at 32 nodes, the polar angle by 64-point
Gauss–Legendre (in :math:`\theta \in [0, \pi]` for the cylinder, in
:math:`\mu \in (0, 1]` for the slab); the gate
``test_line_measure.py::test_cauchys_mean_chord_is_four_volume_over_surface``
(``verifies("geometry-cauchy-mean-chord")``) holds it on the fibre's
density:

.. list-table::
   :header-rows: 1
   :widths: 18 22 20 40

   * - Body
     - :math:`\bar\ell / R`, kernel
     - Exact
     - Control (the wrong density)
   * - sphere
     - 1.333333333333334
     - :math:`4/3`
     - 1.570796 with the planar :math:`\mathrm{d}b`: :math:`\pi/2`, the
       disc's value
   * - cylinder
     - 2.000000000000000
     - 2
     - 2.467401 without the beam factor :math:`|P\Omega|`:
       :math:`\pi^2/4`
   * - slab
     - 2.000000000000001
     - 2
     - --

The sphere's and the disc's mean chords are the per-region identity
divided by the projected area, so they are not independent of it (they
add only the count of lines that hit); the cylinder's adds the direction
average, which the per-direction identity cannot see. Of the three
classical identities of integral geometry for a convex body (the integral
of the chord is :math:`4\pi V`, the measure of the lines that hit is
:math:`\pi S`, their ratio), the surface one is not computed separately
here; it is what would check the normalisation of :math:`\mathrm{d}L` on
its own (`[R]` the cross-domain review). The theorem is stated in the
corpus beside the collision-probability surface source
(:doc:`/theory/methods/collision_probability`); the kernel is the first
place it is computed.

Why the quadrature rule is the consumer's
-----------------------------------------

The measure is a fact about lines; the rule that integrates against it is
a fact about the integrand. A chord-length integrand has a
square-root endpoint :math:`\sqrt{r_k - b}` at every radius, an optical
depth multiplies it by an exponential or a Bickley function, and the rule
that absorbs both depends on what the consumer integrates.
:func:`~orpheus.derivations.common.quadrature_recipes.chord_quadrature`
lives in :mod:`orpheus.derivations`, which imports
:mod:`orpheus.geometry`; a rule inside the geometry package would invert
that edge (the layering: :ref:`architecture-layering`). So the fibre
gives the density and its representative lines, and stops there.

**Collision probability reads the fibre.** Production
:class:`~orpheus.cp.solver.CPMesh` asks the line quotient of its partition's
group for the fibre over :math:`\hat e_x`, a direction normal to the
cylinder's axis (:math:`|P\Omega| = 1`), and reads it once: the fibre's
coordinate is the impact parameter :math:`y`, its density the weight of
its rule over :math:`y`, 2 on the cylinder (the two lines at
:math:`\pm y`) and :math:`2\pi y` on the sphere, and its representative
line at :math:`y` the line along :math:`\hat e_x` through
:math:`y\,\hat e_y`, whose chord the partition returns. From
``CPMesh._setup_radial_quadrature``, excerpted (the statements in order,
the solver's comment lines omitted)::

   partition = ConcentricPartition.of(self.mesh.coord, tuple(self.mesh.edges.tolist()))
   lines = partition.lines
   rule = _composite_gauss_legendre(partition, p.n_quad_y)
   pts, wts = rule.nodes, rule.weights
   fibre = lines.over(np.array([1.0, 0.0, 0.0]))
   self._y_pts = pts
   self._y_wts = wts * fibre.density(pts[:, None])
   line = fibre.lines(pts[:, None])
   n = partition.n_regions
   self._chords = partition.chord(line).slot_length[..., -n:].T  # outbound half: regions 0..n-1, shape (n, n_y)

`[M]` 2026-12-16 (``scratch/ontology/w6/open/U6/pass3/probes/q14_cp_bitwise.out``):
the solver's chords ``(12, 768)``, its nodes and its weights on the
cylinder and the sphere are bit for bit those of the spelling the fibre
replaced. The flat-source reference
(:meth:`FlatSourceCPGeometry.outer_y_weight
<orpheus.derivations.continuous.flat_source_cp.geometry.FlatSourceCPGeometry.outer_y_weight>`)
reads the same density from the references' own
``BodyForms.beam_density``. Each had once spelled the cylinder's
:math:`S_0 = 2` as a literal factor and the sphere's weight as :math:`y`,
so the sphere lost :math:`S_1/S_0 = \pi` and its first-collision
probabilities were :math:`1/\pi` of the truth in production and
reference alike, which agreed with each other because they shared the
spelling (ERR-107, :ref:`the sphere's measure on lines
<cp-sphere-measure-on-lines>`). The rule stays theirs: plain
Gauss–Legendre on the region edges.


.. _chart-and-chord-directions:

The directions at a point
=========================

A reading of the angular flux at a point :math:`x` integrates over the
sphere of directions, and the problem's symmetry makes most of that
sphere redundant: the stabiliser of :math:`x` in :math:`G_c` maps the
problem at :math:`x` to itself, so the angular flux at :math:`x` is
invariant under its linear part, and so is every integrand built from the
chord of the line through :math:`x` (a rigid motion of :math:`G_c` fixing
:math:`x` carries that line to a line through :math:`x` with the same
chord). The integral over :math:`S^2` is then an integral over the orbit
space :math:`S^2/\mathrm{Stab}(x)`.

**The directions at a point live in the references alone.** The closed
references (the characteristic reference's reading at a point and its
walls) read this orbit space as a box of measure-uniform coordinates,
:meth:`BodyForms.directions_at
<orpheus.derivations.common.body_forms.BodyForms.directions_at>`, which
returns a :class:`~orpheus.derivations.common.body_forms.DirectionBox` for
the representative point :math:`x = c\,\hat e_x` of the canonical frame
(every point of the orbit :math:`c` is carried there by an element of
:math:`G_c`). Production has no successor of the box: no production code
reads the directions at a point. What production does derive is the box's
two ingredients, each from the orbit spaces: the stabiliser is the
point-isotropy :meth:`Quotient.isotropy
<orpheus.geometry.manifold.Quotient.isotropy>` of the spatial quotient,
and the impact parameter of a line through the point is
:meth:`ConcentricPartition.image
<orpheus.geometry.chord.ConcentricPartition.image>`'s. The box itself is
a closed form the references keep in
``orpheus.derivations.common.body_forms``, numpy only and importing no
group object, so that a closed reference is insulated from production's
numerics; ``tests/gates/derivations/test_body_forms.py`` holds its
values to a captured table, ``tests/gates/geometry/_tables/chart_lines.py``:
the retired chart's readings recorded as values at 16 points per row,
compared within 4 ulp, and exactly where no ``sin`` or ``cos`` is
involved (the axes, the flags, the bounds). Until ruling S55 the table
held sha256 digests of the arrays' bytes, which pin one platform's libm:
three rows were red on Linux and green on macOS.

The definition
--------------

The box is a box :math:`B` in at most two coordinates :math:`q`, each
on a closed interval, with a map :math:`\omega(q)` to a representative
unit direction, such that every orbit of :math:`\mathrm{Stab}(x)` on
:math:`S^2` meets :math:`\omega(B)` once (the box's boundary aside, a set
of measure zero) and the push-forward of :math:`\mathrm{d}\Omega` to the
box is a constant multiple of Lebesgue measure:

.. math::
   :label: geometry-directions-at

   \int_{S^2} f(\Omega)\,\mathrm{d}\Omega
   \;=\; \rho \int_{B} f\bigl(\omega(q)\bigr)\,\mathrm{d}q,
   \qquad
   \rho \;=\; \frac{4\pi}{|B|},
   \qquad
   \text{for every } f \text{ with } f \circ Q = f
   \ \text{for all } Q \in \mathrm{Stab}(x),

.. implements:: geometry-directions-at
   :by: orpheus.derivations.common.body_forms.BodyForms.directions_at

   **Implemented by** ``BodyForms.directions_at``, which returns the
   ``DirectionBox`` of the point; its ``direction`` is the representative
   map :math:`\omega` and its ``density`` is :math:`\rho`.

.. implements:: geometry-directions-at
   :by: orpheus.derivations.common.body_forms.DirectionBox.direction

.. implements:: geometry-directions-at
   :by: orpheus.derivations.common.body_forms.DirectionBox.density


where :math:`|B|` is the box's coordinate measure (the product of its
widths; 1 for the empty box) and :math:`\rho` is
:attr:`DirectionBox.density
<orpheus.derivations.common.body_forms.DirectionBox.density>`. Coordinates
with a constant density are **measure-uniform**: a consumer puts any
product rule on the box with the constant weight :math:`\rho` and no
Jacobian, and splits it where the integrand has a kink (the tangencies
below). The density is the size of a generic orbit times the local
Jacobian, not the Jacobian alone: on the cylinder :math:`\mathrm{d}\Omega =
\mathrm{d}w\,\mathrm{d}\alpha` locally, and :math:`\rho = 4` because four
directions share each point of the box. The gates of
``tests/gates/derivations/test_body_forms_directions.py`` (seven of whose
rows carry ``verifies("geometry-directions-at")``) integrate an integrand
built from the stabiliser's invariants over the whole sphere by a product
rule of their own and compare it with :math:`\rho` times the box integral
through the box's own ``direction``.

The four shapes
---------------

:class:`~orpheus.derivations.common.body_forms.DirectionShape` names
them; the shape is decided from the coordinate word and whether the point
is on the singular stratum (:ref:`chart-and-chord-strata`):

.. list-table::
   :header-rows: 1
   :widths: 17 15 22 26 8 12

   * - Row and point
     - :math:`\mathrm{Stab}(x)`
     - Coordinates, box
     - Representative :math:`\omega(q)`
     - :math:`\rho`
     - :math:`b(q)`
   * - sphere, centre (``WHOLE``)
     - :math:`O(3)`
     - none; the empty box
     - :math:`\hat e_x`
     - :math:`4\pi`
     - 0
   * - sphere, :math:`c > 0`; slab, every point (``COSINE``)
     - :math:`O(2)_x`
     - ``cosine`` :math:`\mu = \Omega_x \in [-1, 1]`
     - :math:`(\mu, \sqrt{(1-\mu)(1+\mu)}, 0)`
     - :math:`2\pi`
     - :math:`c\sqrt{(1-\mu)(1+\mu)}`; none on the slab
   * - cylinder, axis (``AXIAL_COSINE``)
     - :math:`D_{\infty h}`
     - ``axial_cosine`` :math:`w = |\Omega_z| \in [0, 1]`
     - :math:`(\sqrt{(1-w)(1+w)}, 0, w)`
     - :math:`4\pi`
     - 0
   * - cylinder, :math:`c > 0` (``ANGLE_AXIAL``)
     - :math:`D_{1h}`
     - ``angle`` :math:`\alpha \in [0, \pi]`, ``axial_cosine``
       :math:`w \in [0, 1]`
     - :math:`(s\cos\alpha, s\sin\alpha, w)`,
       :math:`s = \sqrt{(1-w)(1+w)}`
     - 4
     - :math:`c\sin\alpha` (:math:`w < 1`); :math:`c` at :math:`w = 1`

`[M]` 2026-10-06, the shapes, axes, bounds and stabilisers above, with
densities :math:`4\pi`, :math:`2\pi`, :math:`4\pi` and 4 printed by
``density``. The box carries no stabiliser: the column is the law of
production's point-isotropy :meth:`Quotient.isotropy
<orpheus.geometry.manifold.Quotient.isotropy>`, gated in
``tests/gates/geometry/test_quotient_rows.py``, and the
:math:`D_{1h}` elements below are built by hand in
``test_body_forms_directions.py`` for the box's invariance rows.

**The sphere off its centre, and the slab: Archimedes.** The stabiliser
is :math:`O(2)_x` (:ref:`chart-and-chord-isotropy`); its orbits on the
sphere of directions are the circles :math:`\Omega_x = \mu`, and the
complete invariant is :math:`\mu`. In polar coordinates about
:math:`\hat e_x`, :math:`\mathrm{d}\Omega = \mathrm{d}\mu\,\mathrm{d}\varphi`,
so the zone between :math:`\mu_1` and :math:`\mu_2` has area
:math:`2\pi(\mu_2 - \mu_1)`, independent of where the zone sits:
Archimedes' hat-box theorem (the radial projection of a zone onto the
circumscribed cylinder preserves its area). The push-forward of
:math:`\mathrm{d}\Omega` to :math:`\mu` is therefore :math:`2\pi\,\mathrm{d}\mu`,
the cosine is measure-uniform, and :math:`\rho = 4\pi/2`. The
representative is the direction of the orbit in the half-plane
:math:`\Omega_y \ge 0,\ \Omega_z = 0`. The slab and the sphere off its
centre share this shape because they share the stabiliser; what differs
is the impact parameter, which the slab does not have.

**The sphere's centre.** The stabiliser is all of :math:`O(3)`, which is
transitive on directions: one orbit, no coordinate, the empty box of
measure 1, and :math:`\rho = 4\pi`, so an invariant integrand, a constant,
integrates to :math:`4\pi f(\hat e_x)`.

**The cylinder's axis.** The stabiliser is the whole linear group
:math:`D_{\infty h}` (the axis is the stratum): the rotations about
:math:`\hat e_z`, the mirrors containing it, and :math:`\sigma_z`. Its
orbits are the pairs of circles :math:`\Omega_z = \pm w`, the invariant
is :math:`w = |\Omega_z|`, and in polar coordinates about
:math:`\hat e_z`, :math:`\mathrm{d}\Omega = \mathrm{d}\Omega_z\,\mathrm{d}\varphi`
gives :math:`2 \cdot 2\pi\,\mathrm{d}w`: :math:`\rho = 4\pi` on
:math:`[0, 1]`.

**The cylinder off its axis: D**\ :sub:`1h`. At :math:`x = (c, 0, 0)` with
:math:`c > 0`, a motion :math:`(Q, t)` of :math:`G_c` has
:math:`t_x = t_y = 0` and :math:`Q\hat e_z = \pm\hat e_z`, so :math:`Q`
maps the plane normal to the axis onto itself; fixing :math:`x` then
forces :math:`t_z = 0` and :math:`Q\hat e_x = \hat e_x`, which leaves
:math:`Q\hat e_y = \pm\hat e_y` and :math:`Q\hat e_z = \pm\hat e_z`. The
stabiliser is the four diagonal sign matrices with first entry 1,

.. math::

   D_{1h} \;=\; \{\, e,\ \sigma_y,\ \sigma_z,\ C_2(x) \,\}
   \;=\; \{\mathrm{diag}(1, \pm 1, \pm 1)\},

``Realization.dnh(1)`` in the subgroup lattice. `[M]` 2026-10-06, the
realization of ``Dnh(1)`` contains :math:`e`, :math:`\sigma_y`,
:math:`\sigma_z` and :math:`C_2(x)` and refuses :math:`\sigma_x`,
:math:`C_2(z)`, :math:`C_2(y)`, the inversion and the rotation about
:math:`\hat e_x` by :math:`\sqrt 2` rad; the same nine matrices tested as
":math:`Q \in G_c` and :math:`Qx = x`" give the same nine answers. Its
orbits on directions are :math:`(\Omega_x, \pm\Omega_y, \pm\Omega_z)`,
with invariants :math:`\Omega_x`, :math:`|\Omega_y|`, :math:`|\Omega_z|`,
and the fundamental domain is the quarter sphere
:math:`\Omega_y \ge 0,\ \Omega_z \ge 0`. In polar coordinates about
:math:`\hat e_z`, with :math:`w = \Omega_z` and the azimuth :math:`\alpha`
the in-plane angle between :math:`P\Omega` and :math:`\hat e_x`,

.. math::

   \Omega = \bigl(s\cos\alpha,\ s\sin\alpha,\ w\bigr),
   \quad s = \sqrt{(1-w)(1+w)},
   \qquad
   \mathrm{d}\Omega = \mathrm{d}w\,\mathrm{d}\alpha,

and the quarter sphere is the box :math:`\alpha \in [0, \pi]`,
:math:`w \in [0, 1]`, of measure :math:`\pi`; the four copies give
:math:`\rho = 4\pi/\pi = 4`. The cylinder's generic stabiliser is smaller
than the sphere's :math:`O(2)_x` (of the rotations about :math:`\hat e_x`
it holds only the half turn), which is why its box has two coordinates
where the sphere's has one.

The impact parameter, read through the image
--------------------------------------------

The box carries no impact parameter: a reference that needs :math:`b`
builds the lines through the point in the representative directions and
reads :meth:`ConcentricPartition.image
<orpheus.geometry.chord.ConcentricPartition.image>`'s, one definition of
:math:`b` for the reading and the chord (instrument doctrine X4), never a
second closed form. The closed forms in the table follow from
:eq:`geometry-line-crossing-law`: on the sphere
:math:`b = |x \times \Omega| = c\sqrt{1 - \mu^2}`; on the cylinder the
image in the plane normal to the axis passes through :math:`c\,\hat e_x`
along :math:`(\cos\alpha, \sin\alpha)`, at distance
:math:`c\sin\alpha` from the axis, whatever :math:`w`. At :math:`w = 1`
the line is parallel to the axis and keeps :math:`c` for its whole length,
so its impact parameter is :math:`c`, not :math:`c\sin\alpha`. A slab line
has no impact parameter: its image is affine
(:class:`~orpheus.geometry.chord.AxialImage`).

How exactly the closed forms and a chord agree, `[M]` 2026-10-06 (2000
seeded directions at each of the sphere at :math:`c = 1.5` and
:math:`0.37` and the cylinder at :math:`c = 1.5` and :math:`2.0`): against
the chord of an unposed
:class:`~orpheus.geometry.chord.ConcentricPartition`, 5320 of 8000 bit for
bit and the rest within :math:`2.7\,\epsilon c`, because
``ConcentricPartition.chord`` first moves the line by the inverse of its
pose (the identity here), which recomputes the moment; against partitions
posed by a random rotation and a translation :math:`t` (:math:`|t|` from 0
to :math:`2.1 \times 10^{6}`, four poses per point, 32 000 lines), within
:math:`9.5\,\epsilon\,(c + |t|)/|P\Omega|`, the rounding of a moved base
point (the qa review measured the same growth with :math:`|t|`).

The tangencies: where the chord changes
---------------------------------------

An integrand built from the chord of the line through :math:`x` has a
kink wherever the line becomes tangent to a breakpoint's surface: the
half-chord :math:`h_k = \sqrt{(r_k - b)(r_k + b)}` has an infinite
derivative in :math:`b` at :math:`b = r_k`, and a pair of crossings
appears or disappears. A direction rule at :math:`x` is split there.
The closed form (``tangencies`` of
``tests/gates/derivations/_direction_oracles.py``, a test-side oracle that
reads a ``DirectionBox``) gives the values of the first axis where
:math:`b = \ell` for a level :math:`\ell`, sorted:

.. math::

   \text{sphere: } \mu = \pm\sqrt{\bigl(1 - \tfrac{\ell}{c}\bigr)\bigl(1 + \tfrac{\ell}{c}\bigr)},
   \qquad
   \text{cylinder: } \alpha = \arcsin\tfrac{\ell}{c},\ \ \pi - \arcsin\tfrac{\ell}{c},
   \qquad 0 < \ell \le c .

Solving :math:`b(q) = \ell` with the closed forms above gives both. For
:math:`0 < \ell < c` there are two values: directions with :math:`b < \ell`
cross :math:`c = \ell` twice, those with :math:`b > \ell` miss it. At
:math:`\ell = c`, the point's own level (the point on a surface), the two
values merge into the single grazing value, :math:`\mu = 0` or
:math:`\alpha = \pi/2`: every other line through the point crosses the
surface at the point itself, and what changes at the grazing value is the
sense of that crossing, outward for :math:`\Omega_x > 0`, so the backward
characteristic switches the side of the surface it leaves into. The user
ruled on 2026-10-06 that this value is in the break set. Elsewhere the set
is empty: for :math:`\ell > c` every line through the point has
:math:`b \le c < \ell` and crosses; for :math:`\ell \le 0` the level is the
stratum or below it, never crossed; on the slab (no impact parameter; its
one break, the parallel direction :math:`\mu = 0`, is the consumer's own);
and at a stratum, where every line has :math:`b = 0`. On the cylinder the
tangencies do not depend on :math:`w`, so they split the box along
:math:`\alpha` only. `[M]` 2026-10-06: at :math:`c = 1.5`, the level
1.1 gives :math:`\mu = \pm 0.67986927` and :math:`\alpha = 0.82321198,
2.31838068`; the level 1.5 gives :math:`\mu = 0` and
:math:`\alpha = \pi/2` alone.

**Scale-free.** The tangencies depend on :math:`\ell/c` only, and are
computed from the ratio, :math:`\sqrt{(1 - \ell/c)(1 + \ell/c)}`. The form
:math:`\sqrt{(c - \ell)(c + \ell)}/c` underflows or overflows its product:
`[M]` the qa review, at :math:`c = 10^{-200}` it gave :math:`[-0.0]` for
the half level, and at :math:`c \ge 10^{160}` it gave :math:`\pm\infty`.
The kernel's own half-chords still use the unscaled product
(:ref:`chart-and-chord-deferred`, #582).

Grazing at the point's own level is below double precision
----------------------------------------------------------

Near the grazing value at :math:`\ell = c`, a direction :math:`\delta`
off grazing has :math:`b = c\cos\delta`, so :math:`c - b \approx
c\,\delta^2/2`, second order in :math:`\delta`. Below
:math:`\delta \approx \sqrt{2\epsilon} \approx 2 \times 10^{-8}` that is
under an ulp of :math:`c`, and no double-precision :math:`b` resolves the
side: the chord reads a tangency, makes no crossing of the surface and
reports a length of 0 where the exact chord inside the surface is
:math:`2c\sin\delta/|P\Omega|`. `[M]` 2026-10-06, the kernel at
:math:`c = 2` on the partition :math:`(0, 0.3, 1.1, 2.0)`, the in-plane
direction on the cylinder: for :math:`|\delta| \le 3 \times 10^{-9}` both
rows read :math:`c - b = 0`, no transit and length 0 (exact
:math:`1.2 \times 10^{-8}` at :math:`3 \times 10^{-9}`); at
:math:`10^{-8}` the sphere resolves (:math:`c - b = 6.7 \times 10^{-16}`)
and the cylinder does not; where resolved, the length carries the
conditioning of :math:`h` near tangency (:ref:`chart-and-chord-conditioning`),
:math:`1.03 \times 10^{-7}` for the exact :math:`4 \times 10^{-8}` at
:math:`10^{-8}`, and within 1 % at :math:`10^{-7}`. The qa review's probe
found the same band: the correctly rounded :math:`b` equals :math:`c`
for :math:`|\delta| \le 10^{-8}` on both rows. This is the
problem's conditioning in the variable :math:`b`, not an algorithm's: the
cost is a lost chord of length about :math:`2c\delta/|P\Omega|` on a band
of directions of width about :math:`\sqrt\epsilon`.

**A line read at the point carries its level instead.** The measurement
above is the default image, whose half-chords are formed from :math:`b`.
A caller that builds the line through :math:`x = c\,\hat e_x` in the
direction :math:`\Omega` knows its half-chord at the point's own level
exactly: in the orbit space the point sits at the signed distance
:math:`s = Px\cdot P\Omega/|P\Omega| = c\,\Omega_x/|P\Omega|` from the
closest approach, so the level is :math:`(c,\ c|\Omega_x|/|P\Omega|)`, the
point lies on the side :math:`\operatorname{sign}\Omega_x` of the
approach, and the chord formed from that level crosses the surface at the
point however close to grazing the direction is
(:ref:`chart-and-chord-level`). The characteristic reference's angular
flux passes it: `[M]` 2026-10-08, the test-architect
(``scratch/characteristic_architecture/p1_step_b5b/ta/measure_widened.log``),
on the wall of a three-region sphere at :math:`\mu = \pm 2^{-40}`, both
branches equal the mpmath backward path to :math:`4.4 \times 10^{-16}`
(partial mirror 0.6) and :math:`7.8 \times 10^{-16}` (mirror)
(``test_a_direction_grazing_the_wall_is_read_through_its_level``), where
the default image reads a tangent line and the reading is refused.

The representative and its refusals
-----------------------------------

:meth:`DirectionBox.direction
<orpheus.derivations.common.body_forms.DirectionBox.direction>` evaluates
:math:`\omega(q)` on a batch ``(..., k)`` of coordinates. The transverse
component is :math:`\sqrt{(1 - c)(1 + c)}` for a cosine :math:`c`, never
:math:`\sqrt{1 - c^2}`, which loses about :math:`10^{-4}` relative at
:math:`c = 1 - 10^{-12}`; a near-pole representative feeds every grazing
chord, so a lost digit there is a wrong :math:`b`. The call refuses
coordinates of the wrong width, non-finite ones and ones outside the box:
a cosine of 2 would otherwise return the non-unit vector :math:`(2, 0, 0)`,
and a NaN a NaN direction whose impact parameter read :math:`c` (`[M]` the
qa review). :meth:`BodyForms.directions_at
<orpheus.derivations.common.body_forms.BodyForms.directions_at>` refuses a
non-finite orbit coordinate, and a negative one where the coordinate is a
distance (the cylinder, the sphere); the slab accepts any finite
coordinate. The direction box and the line box share one table of axis
bounds (``_AXIS_BOUNDS`` in ``body_forms``) and one validator, so the two
boxes cannot disagree on an axis they share.


.. _chart-and-chord-line-domain:

The line domain
===============

The directions at a point are the orbit space a reading at a point
integrates over (:ref:`chart-and-chord-directions`). An operator assembled
over every line of a body, such as the Galerkin block of a characteristic
method (:ref:`characteristic-galerkin-assembly-section`) or a
collision-probability matrix, integrates over the oriented lines of space
instead, against the invariant measure
:math:`\mathrm{d}A_\perp\,\mathrm{d}\Omega` of
:eq:`geometry-measure-on-lines`. A motion of :math:`G_c` carries a line to
a line with the same chord, so every integrand built from the chord is
invariant under :math:`G_c`, and the integral over lines is an integral
over the line quotient of :ref:`chart-and-chord-measure`, read fibre by
fibre.

The law
-------

For an integrand :math:`f` invariant under :math:`G`, disintegrating
:math:`\mathrm{d}L` over the directions and reading each fibre in its own
coordinates gives, per unit measure of :math:`U`,

.. math::
   :label: geometry-line-domain

   \int f(L)\,\mathrm{d}A_\perp\,\mathrm{d}\Omega
   \;=\; \int_{S^2} \int_{F_\Omega} f\bigl(\lambda_\Omega(q)\bigr)\,
         \varrho_\Omega(q)\,\mathrm{d}q\;\mathrm{d}\Omega,
   \qquad
   \varrho_\Omega(q) \;=\; V_\Omega\bigl(|s_\Omega(q)|\bigr)\,|P_{U^\perp}\Omega|,
   \qquad
   \text{for every } f \text{ with } f \circ g = f
   \ \text{for all } g \in G,

where :math:`F_\Omega` is the coordinate domain of the fibre over
:math:`\Omega`, :math:`\lambda_\Omega` its representative lines
(:meth:`LineFibre.lines <orpheus.geometry.manifold.LineFibre.lines>`),
:math:`s_\Omega` its plane's section lift and :math:`V_\Omega` the plane's
orbit volume, so that :math:`\varrho_\Omega` is :meth:`LineFibre.density
<orpheus.geometry.manifold.LineFibre.density>`. Because :math:`f` is
invariant, the outer integral folds further onto the direction quotient
:math:`S^2/L` (each orbit of directions contributes its measure), which is
how a consumer with one generic fibre, such as collision probability,
reads it. The measure is not divided by :math:`4\pi`; a consumer that
wants the scalar-flux normalisation divides itself. The fibre is
unbounded: which lines meet a body is the body's question, so a consumer
truncates at its outer radius.

.. implements:: geometry-line-domain
   :by: orpheus.geometry.manifold.LineQuotient.over

   **Implemented by** ``LineQuotient.over``, which builds the fibre over a
   direction, with ``LineFibre.density`` the fibre density and
   ``LineFibre.lines`` the representative map :math:`\lambda_\Omega`; the
   references' own closed form is the line box of
   ``BodyForms.line_box``, whose ``LineBox.density`` already folds the
   directions (:ref:`chart-and-chord-line-box`).

.. implements:: geometry-line-domain
   :by: orpheus.geometry.manifold.LineFibre.density

.. implements:: geometry-line-domain
   :by: orpheus.geometry.manifold.LineFibre.lines

.. implements:: geometry-line-domain
   :by: orpheus.derivations.common.body_forms.LineBox.density

.. implements:: geometry-line-domain
   :by: orpheus.derivations.common.body_forms.LineBox.lines

Cauchy's law is the gate
------------------------

Integrating the chord length through a body over all lines gives
:math:`4\pi` times the body's measure: by :eq:`geometry-measure-on-lines`,
for each direction the lengths of the parallel lines through the body sum
to its measure, and the directions contribute :math:`4\pi`. So with
:math:`f = \ell`, the 3-D chord length inside the body (a hollow body's
cavity is outside it), :eq:`geometry-line-domain` reads

.. math::

   \int_{S^2} \int_{F_\Omega} \ell\bigl(\lambda_\Omega(q)\bigr)\,
   \varrho_\Omega(q)\,\mathrm{d}q\;\mathrm{d}\Omega
   \;=\; 4\pi\,m(\text{body}),

per unit measure of :math:`U`. It is a law about every line quotient, not
about the three rows, and the gate
``test_oriented_lines.py::test_cauchys_law_on_every_line_quotient``
(``l1``, ``verifies("geometry-line-domain")``) holds it over the
population of the spatial law: the 37 groups the spatial law admits less
:math:`E(3)`, whose translations span space so that every direction lies
in :math:`U` and no line has a compact stabiliser, leaving 36 line
quotients. The body is the ball centred on the origin for a group with
no translation, the cylinder about the translation axis for one, and the
slab normal to the transverse axis for two.

**What is the test's and what is production's.** The fibre's range (its
coordinates and their domain) and its fold are the test's, from its own
orbit search on the group's elements; the chord is the kernel's, gated
against closed forms in ``test_chord.py``; the body's measure is the one
definition. Production contributes the fibre's orbit volume, read once
per group through ``over`` at one generic direction, and the speed, asked
of the group. The shared upstream is the group's published questions
(``translation_axes``, ``representatives``, ``rotation_subgroup``) and
``OrbitVolume.at``.

`[M]` 2026-12-16 (the archivist's probe, the gate's own rows): the 36
rows run in 6.2 s and the largest :math:`|\text{ratio} - 1|` is
:math:`1.95 \times 10^{-6}`, against the gate's tolerance
:math:`2 \times 10^{-3}`. By (translation rank, fibre coordinates,
:math:`|W|`): (1, 1, 1) 12 rows, (0, 2, 1) 8, (0, 2, 2) 6, (2, 0, 1) 6,
(1, 1, 2) 3 and (0, 1, 2) 1, the last :math:`O(3)`.

**Three controls redden exactly the rows they must** (in process, on the
production side; ``test_the_law_reddens_when_the_fold_is_wrong_in_either_direction``
and ``test_the_law_reddens_when_the_speed_is_dropped``):

- with :math:`|W| = 2` forced everywhere in ``OrbitVolume.constant`` (the
  one place :math:`|W|` enters the density), the law reddens every row
  whose fibre has no fold;
- with :math:`|W| = 1` forced everywhere, it reddens every row whose fibre
  has one;
- with ``Realization.projected_speed`` forced to 1, it reddens exactly the
  rows whose speed is not 1 on the law's sample, the 21 of 36 with
  translations, each at least 0.375 off 1, while the other 15 stay within
  :math:`2 \times 10^{-6}`, as all 36 do unmutated (`[M]` 2026-12-16,
  :math:`n = 64`,
  ``scratch/ontology/w6/open/U6/pass3/probes/q18_speed_arm.out``).

Why a line quotient is not a point quotient
-------------------------------------------

Two groups can have the same point orbits and different line orbits.
:math:`SO(2)_z` with the axial translations and :math:`O(2)_z` with them
have the same orbits on points (circles about the axis, carried along
it), but not on lines: the axial component of a line's moment
:math:`m = p \times \Omega` is invariant under the rotations and the
translations and is reversed by a mirror containing the axis, so
:math:`SO(2)_z` separates two lines that :math:`O(2)_z` identifies. The
point law therefore does not name the line orbit space. A body's group is
its own point stabiliser, the largest group with its point orbits
(``orbit_stabiliser``), and a line quotient is built for that group: a
:class:`~orpheus.geometry.manifold.LineQuotient` of any other group is
refused at construction. The refusal is a declared scope boundary
(``SCOPE-BOUNDARY[line-stabiliser]``), not a second spelling: the larger
group has other line orbits, so the line orbit space of
:math:`SO(2)_z` with the translations is another space, which the
machinery that would build it (the stabiliser of the line orbits, the
largest group with a group's line orbits) does not yet derive. The
message reads "lines_R3/SO2_z: SCOPE-BOUNDARY[line-stabiliser]: a line
quotient is built for the symmetry group of a body, which is its own point
stabiliser; SO2_z is not (its point stabiliser is O2_z), and its line
orbits are not O2_z's, so its line orbit space is another space, which is
not built." Ruled by the orchestrator on 2026-12-16 and recorded here; it
is revisited when a reader asks the lines modulo a group that is not the
symmetry group of a body.
Admission then asks the point orbit space and the direction orbit space
of the same group, so a line quotient exists exactly where both of its
factors do.

The same fact is why the class stands beside
:class:`~orpheus.geometry.manifold.Quotient` rather than under it: a
``Quotient`` is read from a flat section with a fold into a chamber and a
realization of its group on the section, and the lines have none of these;
the fibre has them, because it is a quotient of a plane. The gate
``test_orbit_space.py::test_nothing_on_the_head_raises_on_a_line_quotient``
checks that every verb the head declares answers on a line quotient, and
``test_every_quotient_verb_answers_an_orbit_space_named_by_the_head`` that
every quotient verb answers an orbit space named ``base/by``.

.. _chart-and-chord-line-box:

The references' line box
------------------------

The closed references (the characteristic reference's Galerkin assembly
and its line rule) read the line orbit space of the three rows as one box
of coordinates with a density that already folds the directions,
:attr:`BodyForms.line_box
<orpheus.derivations.common.body_forms.BodyForms.line_box>`, a
:class:`~orpheus.derivations.common.body_forms.LineBox`: per unit measure
of :math:`U`,

.. math::

   \int f(L)\,\mathrm{d}A_\perp\,\mathrm{d}\Omega
   \;=\; \int_{B} f\bigl(\lambda(q)\bigr)\,\varrho(q)\,\mathrm{d}q,
   \qquad
   \varrho(q) \;=\; w\bigl(b(q), \Omega(q)\bigr)\cdot\Omega_{\rm fold}(q),

with :math:`w` the beam density of the row
(``BodyForms.beam_density``, :math:`S_{d-2}\,b^{d-2}\,|P\Omega|`) and
:math:`\Omega_{\rm fold}` the measure of the directions the quotient folds
into one point of the box: :eq:`geometry-line-domain` with the direction
integral done in closed form. Production has no line chart: its line
measure is the fibre, and the two are compared as measures, never
coordinate for coordinate (:ref:`chart-and-chord-line-agreement`).
:class:`~orpheus.derivations.common.body_forms.LineShape` names the three
shapes, decided from the coordinate word: ``COSINE`` where the coordinate
is not a distance, otherwise ``IMPACT`` with three kept columns and
``IMPACT_POLAR`` with two.

.. list-table::
   :header-rows: 1
   :widths: 13 22 25 24 16

   * - Row (shape)
     - Coordinates, box
     - Representative :math:`\lambda(q)`, through, along
     - :math:`w \cdot \Omega_{\rm fold}`
     - :math:`\varrho(q)`
   * - sphere (``IMPACT``)
     - ``impact`` :math:`b \in [0, \infty)`
     - :math:`b\,\hat e_y`, :math:`\hat e_x`
     - :math:`2\pi b \cdot 4\pi`
     - :math:`8\pi^2 b`
   * - cylinder (``IMPACT_POLAR``)
     - ``impact`` :math:`b \in [0, \infty)`, ``polar_angle``
       :math:`\theta \in [0, \pi/2]`
     - :math:`b\,\hat e_y`, :math:`(\sin\theta, 0, \cos\theta)`
     - :math:`2\sin\theta \cdot 4\pi\sin\theta`
     - :math:`8\pi\sin^2\theta`
   * - slab (``COSINE``)
     - ``cosine`` :math:`\mu = \Omega_x \in [-1, 1]`
     - the origin, :math:`(\mu, \sqrt{(1-\mu)(1+\mu)}, 0)`
     - :math:`|\mu| \cdot 2\pi`
     - :math:`2\pi|\mu|`

`[M]` 2026-10-07: ``density`` at :math:`b = 0.3` on the sphere reads
23.6870505626145 (:math:`8\pi^2 \cdot 0.3 = 23.687050562614\ldots`), at
:math:`(b, \theta) = (0.3, 0.7)` on the cylinder 10.430500504411
(:math:`8\pi\sin^2 0.7`), and at :math:`\mu = -0.3` on the slab
1.88495559215388 (:math:`2\pi \cdot 0.3`); ``test_body_forms.py`` holds
the box's values within 4 ulp to the captured table
``tests/gates/geometry/_tables/chart_lines.py``.

**The sphere: O(3).** :math:`O(3)` is transitive on directions, and the
stabiliser of a direction is the :math:`O(2)` of rotations and
reflections of the normal plane, whose orbits there are the circles
:math:`|p| = b`: the fibre of :ref:`chart-and-chord-measure`. So the
complete invariant is :math:`b`, every direction is folded into one point
(:math:`4\pi`), and the beam density of one direction is :math:`2\pi b`.
A line and its reverse are one orbit: the reflection through the plane
normal to :math:`\Omega` containing the centre reverses :math:`\Omega` and
keeps :math:`b`.

**The cylinder: D**\ :sub:`∞h` **with the axial translations.** Write
:math:`\theta` for the angle between the line and the axis and
:math:`\varphi` for the azimuth of :math:`P\Omega`. The rotations about the
axis fold :math:`\varphi` (:math:`2\pi`), the mirror normal to the axis folds
:math:`\theta` and :math:`\pi - \theta` (a factor 2, which also identifies a
line with its reverse, since reversing sends :math:`\theta` to
:math:`\pi - \theta`), the axial translations fold the line's height, and
what is left is :math:`b` and :math:`\theta \in [0, \pi/2]`. With
:math:`\mathrm{d}\Omega = \sin\theta\,\mathrm{d}\theta\,\mathrm{d}\varphi`, the
folded direction measure is :math:`2\pi \cdot 2\sin\theta`, and the beam
density per unit height is :math:`2|P\Omega| = 2\sin\theta`:
:math:`\varrho = 8\pi\sin^2\theta`.

**The slab: O(2)**\ :sub:`x` **with the transverse translations.** The
group fixes :math:`\hat e_x`, so the cosine :math:`\mu = \Omega_x` is
invariant and its sign too: a slab line and its reverse are two orbits,
:math:`\mu` and :math:`-\mu`, and the box is :math:`[-1, 1]`. The rotations
about :math:`\hat e_x` fold the azimuth (:math:`2\pi`), the transverse
translations fold the foot, and the beam density per unit area of a plane
is :math:`|\mu|`: :math:`\varrho = 2\pi|\mu|`.

**The representative lines carry their coordinates.** Under
:meth:`ConcentricPartition.image
<orpheus.geometry.chord.ConcentricPartition.image>`, the representative's
impact parameter is :math:`b` to an ulp, not bit for bit: a
:class:`~orpheus.geometry.line.Line` stores its moment
:math:`p \times \Omega` and returns its foot as :math:`\Omega \times m`,
which rounds (`[M]` 2026-10-06, the test-architect: 1 ulp at :math:`b = 0.3`,
:math:`\theta = 0.2`; exact at :math:`\theta \in \{0, \pi/2\}`). The
cylinder representative's axial cosine is :math:`\cos\theta` and the slab
representative's :math:`\Omega_x` is :math:`\mu`, both bit for bit. A
coordinate outside its bound, a non-finite one (an infinite :math:`b`
included) or a batch of the wrong width is refused with ``ValueError``.

The references' own Cauchy gate is
``tests/gates/derivations/test_body_forms_lines.py::test_cauchys_formula_on_the_line_domain``
(``verifies("geometry-line-domain")``): it integrates the kernel's chord
lengths over the box with a rule written in the test (per piece of
:math:`b`, the substitution :math:`b = r_j\sin\phi`, which absorbs each
chord's square-root end; Gauss–Legendre in :math:`\theta` and in
:math:`\mu` on each sign; never the reference's line rule) and compares
with :math:`4\pi` times production's ``orbit_volume.cell_measures`` on
solid and hollow spheres and cylinders and on a slab. A wrong fold or a
wrong beam factor shows as an O(1) miss (`[M]` the test-architect's arms:
the sphere's fold :math:`2\pi`, :math:`-0.50`; the cylinder's fold
:math:`2\pi`, :math:`-0.50`; the cylinder's density without
:math:`|P\Omega|`, :math:`+0.53`; the slab's without :math:`|\mu|`,
:math:`+13`). Its stabiliser is declared: on the cylinder the chord
carries the obliquity :math:`1/|P\Omega|` and the density
:math:`|P\Omega|`, so their product is blind to a common error in both,
and ``test_the_density_is_the_beam_density_times_the_folded_directions``
pins the box's density pointwise against closed forms typed in the test,
under :eq:`geometry-measure-on-lines`.

Why the cylinder's coordinate is the polar angle
-------------------------------------------------

The obvious second coordinate on the cylinder is the axial cosine
:math:`\mu_z = \cos\theta`, the one the direction box uses at a point. In
it, :math:`\mathrm{d}\Omega = \mathrm{d}\mu_z\,\mathrm{d}\varphi`, the
folded measure is the constant :math:`4\pi`, and the density is the beam
density alone, :math:`8\pi\sqrt{1 - \mu_z^2}`: a square-root endpoint at
:math:`\mu_z = 1` (the line parallel to the axis, where the beam's
projected speed vanishes) in every integrand over the box. Gauss–Legendre
in :math:`\mu_z` then converges algebraically. In :math:`\theta` the
substitution :math:`\mu_z = \cos\theta` absorbs the root:
:math:`\sqrt{1 - \mu_z^2}\,\mathrm{d}\mu_z = \sin^2\theta\,\mathrm{d}\theta`,
an entire function of :math:`\theta`, and Gauss–Legendre converges
geometrically.

The measurement that decided it (`[M]` 2026-10-06, the main agent's
``scratch/characteristic_architecture/p1_step_b3/ta/m12_theta.py``): the
escape probability of a homogeneous white-walled cylinder at
:math:`\tau = 0.5`, against Bickley's closed form, missed by
:math:`5.4 \times 10^{-4}` with 8 Gauss points in :math:`\mu_z`, and by
:math:`2.0 \times 10^{-6}`, :math:`2.3 \times 10^{-9}` and
:math:`1.7 \times 10^{-12}` with 8, 16 and 32 points in :math:`\theta`, in 2
to 5 s; grading :math:`\mu_z` toward 1 instead reached
:math:`7 \times 10^{-11}` at 433 s per block. The test-architect measured the
:math:`\mu_z` rule's algebraic rate on the same escape:
:math:`4.3 \times 10^{-3}`, :math:`5.4 \times 10^{-4}` and
:math:`7.0 \times 10^{-5}` at 4, 8 and 16 points, a ratio of 8 per
doubling. The user ruled the polar angle on 2026-10-06 ("the cylinder's
line coordinate", the plan's ledger). The direction box keeps
:math:`\mu_z`: at a point the direction measure carries no beam density,
:math:`\mathrm{d}\Omega = \mathrm{d}w\,\mathrm{d}\alpha` is uniform in
:math:`w = |\Omega_z|`, and there is no endpoint to absorb. The fibre of
production needs no such choice: its coordinate is the impact parameter
alone, and the direction is the consumer's to integrate.

.. dropdown:: First got wrong: "the cylinder's axial cosine needs no grading"
   :color: muted

   The third rung's premises were measured on a closed cylinder with a
   mirror wall (``scratch/characteristic_architecture/p1_step_b3/cyl.py``):
   plain Gauss at 8 points in :math:`\mu_z` gave the same conservation,
   :math:`2.6 \times 10^{-10}`, as 16 points or 12 graded layers, and the
   premise read "no grading is needed". Under a mirror each line conserves
   on its own, so the conservation identity is satisfied line by line and
   cannot see the rule over lines at all. The test-architect's verification
   spec moved the question to a white wall, where the escape probability
   reads the rule, and the square-root end showed at once
   (:math:`5.4 \times 10^{-4}` at 8 points). The same blindness of
   conservation to every rule over lines is the hiding mechanism of
   ERR-101.

.. _chart-and-chord-line-agreement:

The fibre and the box are held to each other
--------------------------------------------

The references' table and production's fibre are two derivations of one
quantity, and ``tests/gates/derivations/test_body_forms_agree.py`` holds
them to each other on the three coordinate words:

- ``test_the_projected_speed_is_the_references``: the group's speed
  against the references' :math:`|P\Omega|` by word, bit for bit on 4001
  seeded directions per word, among them a near-axial direction
  (:math:`|P\Omega| = 10^{-6}` on the cylinder) and the cylinder's axis;
- ``test_the_line_measure_is_the_references``: the fibre's density over
  the first 64 of those directions, at 33 seeded impact parameters in
  :math:`[0, 3]`, against ``BodyForms.beam_density``, within 4 ulp
  (``_BEAM_ULPS``; `[M]` 2026-12-16, the largest departure is 1 ulp), as a
  measure and not coordinate for coordinate, since production has no line
  chart; where the direction lies in :math:`U`, production refuses by name
  and the references read 0;
- ``test_the_orbit_space_is_the_references_body``: the orbit volume
  against the references' measure density bit for bit on 4001 seeded
  coordinates, the section's fold against the references' radial flag,
  and the references' strata where the section has a chamber wall.

What the two sides share at run time, and so what these agreements are
not evidence for, is named in the file and in the ``body_forms`` module:
the measure coordinate :math:`T = r^d`, the
:class:`~orpheus.geometry.line.Line` both return their representative
lines as, and the chord both read. Everything else (the beam density, the
speed, the radial flag) is spelled twice.


Verification
============

Each of the eleven equation labels on this page is named by at least one
``verifies(...)`` marker under ``tests/`` (`[M]` 2026-12-16, ``git grep``
of each label's ``verifies("geometry-...")`` spelling: 11 of 11, in 12
files). The design of the first seven, with every fixture and the
mutation each row must redden, is
``scratch/characteristic_architecture/seed_verification_spec.md``; the
third rung's is ``scratch/characteristic_architecture/p1_step_b3/spec.md``.
Which test carries which label is the generated matrix's to say
(:doc:`/theory/verification/matrix`), so it is not copied here. By file:

- ``test_quotient_rows.py``: :eq:`geometry-radial-coordinate`,
  :eq:`geometry-line-crossing-law`, :eq:`geometry-cylinder-axial-factor`
  and the fibre densities of :eq:`geometry-measure-on-lines` at L0 (hand
  values, with every coordinate axis activated and a negative slab
  coordinate), and the group's membership, the isotropy at the singular
  stratum and the row's derivation from its group as foundation gates;
- ``test_oriented_lines.py``: :eq:`geometry-measure-on-lines` on the three
  rows by hand at L0 and :eq:`geometry-line-domain`, Cauchy's law over the
  36 line quotients, at L1, with its three in-process controls; the
  fibre's constancy on the generic stratum, its maps, the refusal of a
  direction in :math:`U` and the successors of the retired verbs
  (:ref:`chart-and-chord-measure`, :ref:`chart-and-chord-line-domain`);
- ``test_orbit_space.py``: the closed sum of the G-spaces (a point space or
  the lines), the action on lines held to the lines' point sets and the group law, every quotient verb answering an
  orbit space named by the head, and the refusal of a ``Quotient`` of the
  lines, foundation gates;
- ``test_chord.py``: :eq:`geometry-line-crossing-law`,
  :eq:`geometry-crossing-order`, :eq:`geometry-chord-segment-lengths` and
  :eq:`geometry-cylinder-axial-factor` at L0. Region labels are compared
  exactly and lengths and crossing parameters separately, because every
  concentric chord is symmetric about its closest approach (a reversed
  orientation is invisible to a full-line comparison) and a total length
  cannot see a misplaced interior crossing (it telescopes);
- ``test_line_measure.py``: :eq:`geometry-measure-on-lines` and
  :eq:`geometry-cauchy-mean-chord` at L1, integral identities whose
  agreement is a quadrature converging;
- ``test_line.py``: the line's invariances and refusals, foundation gates
  with no label;
- ``test_chord_transits.py``: :eq:`geometry-transits` at L0, by the hand
  table of walls (every chart, solid and hollow, both sides of every
  tangency, the cylinder at three axial tilts, parallel lines), the same
  table as a mixed ``(2, k)`` batch, and the definition evaluated slot by
  slot over 1500 seeded lines per partition, whose population must draw
  lines with 0, 1 and (on a hollow body) 2 transits; the absent codes are
  a foundation gate;
- ``tests/gates/derivations/test_body_forms_directions.py``:
  :eq:`geometry-directions-at` at L0 on the references' direction box: the
  shape table by hand, an invariant integrand over the box against a
  full-sphere rule about :math:`\hat e_z` that shares no coordinate with
  the box (the density is derived from the box's widths, so the
  total-measure check alone is a smoke check), the fundamental-domain
  legs against stabiliser elements built in the test, the round trip of
  the coordinates, and the tangencies against the closed form in mpmath
  and against the places where the kernel's crossing set changes. The
  refusals, the conditioning of the representative's sine and the
  scale-free tangencies are foundation gates;
- ``test_measure_density.py``: :eq:`geometry-measure-density` at L0, the
  closed forms typed per row and the density integrated back to the one
  measure under the conditioning factor (:ref:`chart-and-chord-measure-density`);
- ``tests/gates/derivations/test_body_forms_lines.py``:
  :eq:`geometry-line-domain` on the references' line box, the shape table
  by hand, the density against the beam density times the fold at L0
  under :eq:`geometry-measure-on-lines`, Cauchy's formula on the box with
  the test's own rule at L1, the representative lines and the refusals
  (:ref:`chart-and-chord-line-box`);
- ``tests/gates/derivations/test_body_forms.py``: the references' table
  by hand per coordinate word, and its readings within 4 ulp against the
  values of the captured table ``tests/gates/geometry/_tables/chart_lines.py``;
  ``test_body_forms_agree.py``: production's derived answers against the
  table (:ref:`chart-and-chord-line-agreement`);
- ``test_chart_retired.py``: the retirement held structurally: no
  production class named ``Chart``, ``DirectionDomain``, ``LineDomain``,
  ``DirectionShape`` or ``LineShape`` outside the references, no import of
  the retired module by the collision-probability solver, and a partition
  that holds the orbit space, a level cut and a pose and nothing else;
- ``test_chord_level.py``: the image's exact level
  (:ref:`chart-and-chord-level`) and the lines read from a point on them
  (:ref:`chart-and-chord-rays-at`), 17 ``foundation`` functions (`[M]`
  2026-10-13, an AST count of the file): the half-chord at the level
  exact, the default bit for bit the plain chord, a line whose rounded
  :math:`b` loses its half-chord crossing at its level, the parameters at
  a level equal to the chord's crossings on both image classes, the
  slab's refusal and the two agreement checks (K7); and KG1 to KG6 for
  ``rays_at``, ``advanced``, ``rays_at_closest_approach`` and ``take``;
- ``test_rays.py`` and ``test_chord_lengths_between.py``: the verbs of
  :ref:`chart-and-chord-rays` against mpmath oracles built from the
  ray's own quadratic, each piece's region read at its midpoint (the run
  to the first wall and the wall on every chart, solid and hollow; a
  point on a wall sitting on its crossing; the orbit coordinate at the
  point exactly :math:`c`; the line integral, its refusal of a wrong shape
  and a void slot of infinite length; the cosine at a surface; the region
  lengths; the lengths between two parameters per slot, at
  :math:`+\infty` bit for bit the half-line, on a parallel line, empty,
  additive, and broadcast over several stops), at L0 under
  :eq:`geometry-chord-segment-lengths` where they carry a label and
  ``foundation`` otherwise;
- ``test_kernel_corroboration.py``: the kernel against today's
  independent spellings, code-to-code agreement, L4, with no correctness
  content. Its value is that a migration which changes an answer shows
  it, and each row asserts by AST that its old spelling does not import
  the kernel, so a migrated row turns red and is deleted.

The gates' constants were re-measured on the kernel (seed 20261005) and
are recorded with their probes in
``scratch/characteristic_architecture/seed_gates/README.md`` (its "v2"
section is the kernel as it stands; where it and a test file disagree, the
test file is the value). `[M]` 2026-10-05 (the test-architect, on the
restructured kernel; 113 rows in the five files):

.. list-table::
   :header-rows: 1
   :widths: 46 26 28

   * - Quantity
     - Measured
     - Tolerance the gate uses
   * - invariance under :math:`G_c` and under a pose: a slot's change over
       :math:`\epsilon R(|p| + R)/(h_{\min}|P\Omega|)`
     - 4.30 (cylinder, group); 3.15 (cylinder, pose)
     - 50 (``_INVARIANCE_C``)
   * - a crossing's orbit coordinate against :math:`r_k`, over
       :math:`\epsilon(|\text{foot}| + |t| + 4)/|P\Omega|`
     - 1.25, 0.96, 0.78
     - 16 (``_SURFACE_C``)
   * - the kernel's exit distance against the Variant-α, Peierls and MoC
       spellings (L4), over :math:`\epsilon R(r + R)/h`
     - 1.80
     - 16 (``_JOIN_C`` in ``test_kernel_corroboration.py``)
   * - multi-region segments against the Variant-α oracle (L4)
     - 0 of 1000 region sequences differ; largest length difference
       :math:`5.1 \times 10^{-15}`
     - absolute :math:`10^{-13}`
   * - slot lengths against mpmath
     - within 4 ulp (8 with the obliquity)
     - 4 / 8 ulp
   * - Cauchy's mean chord, 32-point direction rules
     - :math:`3.3 \times 10^{-16}` (cylinder), :math:`1.6 \times 10^{-15}`
       (slab)
     - :math:`2 \times 10^{-14}`

Each gate's teeth were shown by a mutation battery over the five files
(``seed_gates/battery/``, every mutation in-process, in the kernel's own
algebraic class): `[M]` 2026-10-05, on the restructured kernel, 45 of 45
arms red their target row, and the positive control (every shell segment
scaled by :math:`1 + 10^{-7}`) reds 39 rows, more than any arm (the
largest, the cylinder image reading :math:`\Omega_z` for
:math:`\Omega_y`, reds 34; the crossing-order rule shifted inward reds
33, because every slot region now derives from it). The first battery
found four kernel defects before the review (a NaN direction admitted, a
NaN coordinate located as region :math:`n`, an infinite direction warning
before its refusal, and chord parameters measured on the canonical line
under a pose), and the qa review's own battery found two gaps it closed
(a half-line starting in the cavity; a half-line on a parallel line);
each is repaired and gated. The L4 harness also carries a runtime
independence leg: counting spies on the kernel's entry points must read
zero calls while an old spelling runs, because the AST precondition
misses an indirect import (`[M]` the qa review: 4 of 4 indirect shapes
missed).

The two verbs' gates (`[M]` 2026-10-06, the test-architect's battery
``scratch/characteristic_architecture/p1_step_a/battery/``, each arm an
in-process mutation of the kernel, run over both files): every arm but one
reds at least one row. The transit arms: an untraversed exterior slot
breaking a run (50 rows red), walls read by slot position (64), a parallel
line taken as a transit (8), the absent slot code :math:`n + 1` (77), the
exit wall read at the opening of the last slot (66). The direction arms:
the density's 4 dropped (14), the cylinder's stabiliser taken as
:math:`O(2)_x` (4), :math:`|P\Omega|` as :math:`\sqrt{1 - \Omega_z^2}`
(2), the sine as :math:`\sqrt{1 - c^2}` (4), the reflection
:math:`\pi - \arcsin` dropped (8), the grazing value dropped (8),
:math:`\alpha` on :math:`[0, \pi/2]` (7), a negative coordinate accepted
(2), :math:`\arccos` for :math:`\arcsin` (8), the slab's refusal removed
(1). The positive controls (no transit at all; the sine replaced by the
cosine) red 67 and 25 rows. The direction rows are
``test_body_forms_directions.py``'s, and the stabiliser's law is
production's ``Quotient.isotropy``, gated in ``test_quotient_rows.py``. The one arm green in both files, a tangency
counted as a crossing (:math:`b \le r_k`), is designed-green here: the
crossing pair it adds bounds a slot of length 0, which a transit ignores
by definition; ``test_chord.py`` catches it (`[M]` the qa review, 4 rows
red). The qa review added three rows its probes found missing (the
impact parameter at :math:`w = 1`, the box refusal, the scale-free
tangencies). 168 rows: 89 for the transits, 79 for the directions.

.. _chart-and-chord-deferred:

What the kernel does not do, and what still computes the same thing
===================================================================

**The reference code is on the kernel; production is not.** #578 moved
every reference-live chord, locator and density onto the kernel
(:ref:`chart-and-chord-rays` lists the consumers). `[M]` 2026-10-10, the
explorer's census at ``a7aeebb5``
(``scratch/characteristic_architecture/p2/census.md``, AST and text
filters with seven positive controls), outside the kernel and the SymPy
origins: 28 chord sites (22 reference-live, 2 with only withdrawn
consumers, 1 dead, 3 production, all in the method of characteristics),
14 point locators (6 production, 7 reference-live, 1 withdrawn) and 11
line-measure sites (5 density spellings, 6 quadrature rules). What still
computes the same thing, each with its reason:

- **production**, by the user's ruling of 2026-10-10 that each method's
  production moves in its own campaign: the method of characteristics'
  chords, its locator and its line density (#595, which also carries the
  :math:`10^{-12}` band that misassigns whole segments); Monte Carlo's
  three locators with two conventions (#596); collision probability's
  rule over the impact parameter (plain Gauss–Legendre on
  the edges, not the visibility-cone substitution), though its density
  (the line quotient's fibre) and its chords are the kernel's;
- **the mpmath integrands**: the chord functions inside the Peierls
  hollow transmissions and the analytical integrands of
  ``peierls_nystrom.reference``, scalar callbacks of an adaptive
  ``mpmath.quad`` evaluated beyond double precision, where a batched
  float64 chord has no place;
- **the quadrature rules** (``chord_quadrature`` and its visibility cone,
  the observer and surface-centred rules, the impact rule's grading):
  each is a change of variable that places nodes, and the kernel owns the
  density, not the rule (:ref:`chart-and-chord-measure`);
- **the Peierls sphere's surface weights** in ``compute_P_ss_sphere``
  and ``compute_T_specular_sphere``, the :math:`h`-weights: the cosine-weighted surface measure
  :math:`(2/R^2)\,h\,\mathrm dh = 2\mu\,\mathrm d\mu`, not the beam
  density;
- **the characteristic reference's point reading**
  (``reading.angular_flux``) still forms the level of its point and
  direction itself, :math:`(c, c|\Omega_x|/|P\Omega|)`, the same level
  ``rays_from`` forms;
- **the test oracles** (35 chord bodies and 16 locator sites in
  ``tests/``): re-pointing an oracle at the kernel would compare the
  kernel with itself (`retirement-audit` D.14).

The L4 corroboration harness
(``tests/gates/geometry/test_kernel_corroboration.py``) keeps one row per
production spelling not yet migrated, the MoC exit distance and the bare
locator against MoC and Monte Carlo, each asserting by AST that its old
spelling does not import the kernel, so a migrated row turns red and is
deleted. The Monte Carlo distance to boundary is #534.

**Not supported, each a named next member of the kernel:**

- a Boolean (constructive solid geometry) partition. The crossing order
  gives a region only when the partition is pulled back from a 1-D orbit
  space; a Boolean partition is not, and needs a membership query per
  segment. The root solver would be shared; the region rule would not.
  The user ruled on 2026-09-24 that general solids come from external
  meshers;
- the finite-volume metrics of unstructured meshes (centroids,
  centroid-to-face distance, non-orthogonality): #322, #335, #539;
- the chord through the level sets of an :math:`(r, z)` or 2-D orbit
  space: the partition and its chord are posed for the 1-D rows (#551,
  which posed architecture E, is closed);
- the directions at a point in production: no production code reads
  them, and the references' box is a closed form by coordinate word
  (:ref:`chart-and-chord-directions`); a production reading at a point
  would read the point-isotropy and the direction quotient, and the
  barycentre lift of :math:`S^2/D_{1h}` is not a right inverse (#581);
- a third spelling of the measure density in production,
  ``compute_areas_1d``, whose retirement onto
  :meth:`CoordSystem.measure_density <orpheus.geometry.coord.CoordSystem.measure_density>`
  moves bits on the sphere in S\ :sub:`N`
  (`#584 <https://github.com/deOliveira-R/ORPHEUS/issues/584>`_,
  :ref:`chart-and-chord-measure-density`).

**A limit at extreme radii (#582).** The chord's half-chord
:math:`\sqrt{(r_k - b)(r_k + b)}` is formed unscaled, so its product
underflows or overflows far from unit radii. `[M]` the qa review
(``scratch/characteristic_architecture/p1_step_a/qa/probe2.log``): a solid
sphere of radius :math:`10^{-200}` reports a line through its centre with
total length 0 and no transit, one of radius :math:`10^{-160}` reports
:math:`1.99999 R` for :math:`2R`, and one of radius :math:`10^{160}`
overflows. The tangencies of :ref:`chart-and-chord-directions` are
already scale-free; the chord is not. Reactor radii are far from these
limits.


.. _chart-and-chord-refuted:

Designs that do not work, and why
=================================

Each row is a design that reads as natural and is wrong, with the
structural reason it fails. The first eight were in the first-pass
design and were removed by the design review before any code (the
cross-domain attacker and the elegance enforcer,
``scratch/characteristic_architecture/w5_cross_domain.md`` and
``w5_elegance.md``); the last four were in the first built kernel and
were removed by the review of the code (qa, ``seed_qa.md``; the elegance
enforcer, ``seed_elegance.md``); the next three belong to the transits
and the directions at a point (2026-10-06), and the last to the exact
level (2026-10-08). They are kept so that no later design re-derives
them.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - The design
     - Why it fails
   * - "One crossing law :math:`\rho^2 = r_k^2` for the three charts"
     - With the slab's signed coordinate, squaring admits the mirror
       roots: on breakpoints :math:`(-1, 0.5, 2)` it finds 6 roots of
       which 3 are spurious (:math:`x = -2, -0.5, 1`) (`[M]` both
       reviewers). The slab's invariant has degree 1, the curved charts'
       degree 2; the orbit-space law (:eq:`geometry-line-crossing-law`
       and the monotone slab image) is one formula per degree, not one
       squared law.
   * - "The impact parameter is the minimum of the coordinate along the
       line", for every chart
     - On the slab the coordinate is affine along the line and has no
       minimum unless the line is parallel; the slab has no impact
       parameter (its image is an :class:`~orpheus.geometry.chord.AxialImage`,
       which has none).
   * - "The invariant measure on lines in the plane, :math:`b` times the
       line's angle"
     - It is the 2-D density. On the sphere, whose lines of one
       direction fill a disc, it drops the factor :math:`b`: Cauchy's
       mean chord reads :math:`\pi R/2` (the disc's) instead of
       :math:`4R/3`; on the cylinder the density must carry
       :math:`|P\Omega|`, without which the mean chord is
       :math:`\pi^2 R/4` instead of :math:`2R` (`[M]` the cross-domain
       review and this page's table).
   * - "Grazing goes to the outer side, derived, not conventional"
     - True on the sphere only. On a slab line parallel to the planes, or
       a cylinder line along the axis, lying in :math:`c = r_k`, every
       term of :math:`c(t) - r_k` vanishes: the line stays in the
       interface for its whole length and no order of the expansion
       picks a side (`[M]` the cross-domain review). Hence the typed
       interface.
   * - "``locate(point, direction)``" as the directional locator
     - A computed point is never exactly on a surface, so a function of
       the point cannot know it is on one; the datum belongs to the step
       that produced the point, the crossing (the elegance review, item
       3). The cross-domain review's second pass refuted its own first
       draft's shortcut, "the directional answer is the ray's first
       segment": a crossing computed at :math:`t = +10^{-17}` makes a
       sliver segment and picks the wrong side.
   * - "Solve each 3-D line's own quadratic" (leading coefficient
       :math:`1 - \mu_{\text{axial}}^2`)
     - It re-solves the in-plane chord once per axial cosine, discarding
       the fibration the hoist measured bit-identical; it computes the
       leading coefficient as :math:`1 - \Omega_z^2` (no correct digit at
       :math:`|P\Omega| = 10^{-8}`); and it divides by zero on a line
       parallel to the axis.
   * - "Inner-owns, closed on :math:`[0, R]`"
     - On a hollow body this puts the cavity in region 0, a region with
       a material; the domain is :math:`[r_0, r_n]` and the cavity is
       the typed inner exterior (the elegance review, item 4).
   * - "Point" and "Direction" as per-value classes
     - Every consumer is batched (quadratures ``(N, 3)``, a thousand to
       a million oracle samples, MoC tracks), so a per-object value
       forces a Python loop; the values are arrays, and a direction is a
       point of the existing :class:`~orpheus.geometry.manifold.Sphere`.
   * - Exterior codes as negative integers (:math:`-1` for the inner
       exterior, :math:`-2` for the outer)
     - Numpy reads a negative index as "count from the end", so the
       natural idiom ``sigma_t[chord.slot_region]`` gives a hollow body's
       cavity the cross section of the outermost region, and nothing
       raises. `[M]` the qa review: hollow sphere :math:`(0.5, 1, 2)`,
       a line through the centre, :math:`\Sigma_t = (1, 2)`, optical
       depth 7.0 where the void cavity gives 5.0; the elegance review,
       :math:`\Sigma_t = (1, 3)`, 10.0 where 7.0 is right. The interface
       code :math:`-1` also equalled the inner-exterior code. Codes out of
       range (:math:`n`, :math:`n + 1`, and :math:`n + 1` for "no
       interface") make the same idiom raise.
   * - A chart matched on the coordinate system (one ``match`` per verb)
     - Five ``match`` blocks plus a cylinder-or-sphere branch in the chord
       spelled, per verb, what two data determine: the kept columns and
       the linear group. A symmetry group is realised, never tabulated:
       the orbit space asks the group's realization, so a new chart
       (the :math:`(r, z)` one of #551) adds a pair, not an arm in every
       verb. `[M]` the elegance review: the matched ``contains`` equalled
       the realization test on 750 of 750 motions per chart.
   * - Slot starts and slot regions built beside the crossings
     - They were the crossings computed a second time by independent
       expressions (`[M]` the elegance review: equal to 0.0 on 4 of 4
       fixtures), and the crossing-order rule was written twice. Any edit
       to one (dropping the never-crossed :math:`r_0 = 0` from the
       crossings only) would break slot :math:`i` matching crossing
       :math:`i` silently. The slots now read the crossings.
   * - "The orbit coordinate moves at the projected speed", and a
       ``None`` field to say "slab"
     - :math:`|P\Omega|` is the speed in the kept space; on the sphere
       :math:`\mathrm{d}|x|/\mathrm{d}t` runs over :math:`[-1, 1]`
       while :math:`|P\Omega| = 1`. And the slab-or-curved question,
       decided once, was re-asked through ``None`` fields
       (``impact_parameter``, ``closest_approach``), so a chord rebuilt
       with one of them set to ``None`` was silently read as a slab. The
       image types answer it once.
   * - A transit split at every exterior slot, traversed or not
     - A solid body's chord has a cavity slot too (code :math:`n`, length
       0), so every line with :math:`b < r_1` would read two transits, and
       a hollow body at :math:`b = r_0` exactly, a tangency, would read
       two. `[M]` the battery's arm T1: 50 rows red. Only a traversed
       exterior slot separates.
   * - A wall named by its position (the entry and exit of a transit, the
       first and second transit)
     - The same position is a different wall in different cases (a solid
       body enters and leaves by wall :math:`n`; a hollow body's first
       exit and second entry are wall :math:`0`), and no branch on
       :math:`b` against :math:`r_0` is needed once the wall is its
       breakpoint index (the W5 elegance review, E5: the transits read off
       the P0 chord with no inner or outer tag). `[M]` arm T2, the slot
       index read as the wall: 64 rows red.
   * - The :math:`S^2/D_{1h}` orbit space, lifted by the
       orbit barycentre, as the cylinder's direction domain
     - The barycentre is a right inverse of the quotient map only for a
       chart linear in the ambient coordinates; :math:`D_{1h}`'s fixed
       subspace is the :math:`x` axis, so the barycentre
       :math:`(\Omega_x, 0, 0)` forgets :math:`\Omega_z^2` and does not
       identify the orbit (#581), and the orbit space refuses it. The
       references' box is the section, which the orbit space carries as its
       section lift.
   * - The exact half-chord stored on the line, a field of
       :class:`~orpheus.geometry.line.Line`
     - A line is a point of the space of oriented lines, and its
       Plücker coordinates are pose-covariant; a level is a radius of one
       partition and the half-chord there, an orbit quantity that a rigid
       motion leaves unchanged and that means nothing without the
       partition's radii. It belongs to the line's image in the orbit
       space, where the half-chords are formed, and is passed with the
       chord request (the user's ruling of 2026-10-08,
       :ref:`chart-and-chord-level`).

Three belong to the line quotient (W6 U6, 2026-12-16):

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - The design
     - Why it fails
   * - A line chart beside the group: a table of line shapes, boxes and
       folds per coordinate word, with the beam density spelled
       :math:`S_{d-2}\,b^{d-2}\,|P\Omega|`
     - The table is the line orbit space computed by hand for three rows,
       and a group the table does not list has no line measure at all:
       the three rows are 3 of the 36 line quotients the spatial law
       admits. The fibre over a direction derives the density from the
       group for every one of them (:ref:`chart-and-chord-measure`), and
       Cauchy's law holds the derivation on all 36. The table survives
       only as the references' closed form, held to the fibre by a gate
       (:ref:`chart-and-chord-line-agreement`).
   * - A line quotient as a subclass of
       :class:`~orpheus.geometry.manifold.Quotient`
     - A ``Quotient`` is read from a flat section with a fold into a
       chamber and a realization of its group on the section; the lines
       have none of these, so every inherited verb would either raise or
       answer about a different space. And the point law does not name
       the line orbits (:math:`SO(2)_z` and :math:`O(2)_z` with the axial
       translations share point orbits and not line orbits). The head
       :class:`~orpheus.geometry.manifold.OrbitSpace` holds what both
       share, a base, a group and the name; the fibre is the quotient of
       a plane, so the point machinery is used where it applies.
   * - The base of a line quotient as a second constructor field
     - The base of every line quotient is the one space
       :data:`~orpheus.geometry.manifold.ORIENTED_LINES`; a field the
       caller sets admits a line quotient of some other base, which the
       type then has to refuse at run time. The base is a field with a
       default and ``init=False``, so the only spelling is
       ``ORIENTED_LINES.quotient(by)`` (memoised per group) or
       ``LineQuotient(by)``, and the wrong one cannot be written.

Three more belong to the rays from a point (#578, 2026-10-11):

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - The design
     - Why it fails
   * - The lengths between two parameters as
       ``lengths_beyond(t0) - lengths_beyond(t1)``
     - It subtracts every slot beyond :math:`t_1` from itself, so a cut
       slot's length cancels, and on a parallel line it forms
       :math:`\infty - \infty`. The verb cuts only the slots containing an
       end.
   * - The point's parameter from a line built through it
       (``Line.through``, then ``parameter_of``)
     - The line's :math:`b` is rounded through its moment, so a point on
       the surface is read an ulp off its crossing: a nonzero run back to
       the wall on 4171 of 10 000 incoming directions (`[M]`, the probe of
       :ref:`chart-and-chord-rays`). The point knows its level from the
       direction; the parameter is read at that level.
   * - The orbit coordinate along a ray as
       :math:`\sqrt{b^2 + s^2}` (``hypot``)
     - With :math:`b` rounded, it reads above the outer radius at a point
       on the surface (2126 to 2165 of 20 001 directions, `[M]` the same
       probe), and a consumer then needs a clamp before it evaluates a
       field on :math:`[0, R]`. Formed from the level as
       :math:`\sqrt{c^2 + (s - y_*)(s + y_*)}` it is :math:`c` exactly at
       the point.

Frames the cross-domain review found and refuted for the kernel (each
refuted for the question "does the kernel need it?", not as
mathematics):
the geodesic and Christoffel reading (lines are straight; it is decisive
for the curvilinear S\ :sub:`N` streaming term, not here); tensor
networks (the closure rank of a line is at most 2); a Boolean algebra of
half-spaces, bounding-volume hierarchies and non-quadric surfaces (no
consumer, and the user's ruling of 2026-09-24 that general solids come
from external meshers); chain complexes and the discrete Hodge star (no
cells; decisive for the finite-volume metrics below); an invariant-theory
engine (three charts, a hand catalogue suffices); the Volterra operator
(the attenuated line integral belongs to the reference family, not to
geometry).


.. _chart-and-chord-gotchas:

Gotchas
=======

- **A per-region table indexed by** ``slot_region`` **raises on an
  exterior.** The exterior codes :math:`n` and :math:`n + 1` are out of
  range for an :math:`n`-region table on purpose; extend the table with
  the exteriors' values (``np.append(sigma_t, [0.0, 0.0])`` for a void
  cavity and outside) rather than masking.
- **There is no** ``impact_parameter`` **on the chord.** It is
  ``chord.image.impact_parameter``, present only when the image is a
  :class:`~orpheus.geometry.chord.RadialImage`; the half-chords are not
  stored, and are read by ``chord.image.half_chord_at(r)``, formed from the
  image's level (by default :math:`b` itself), never as
  :math:`\sqrt{(r - b)(r + b)}` by the consumer.
- **The region of closest approach occupies two slots** on the cylinder
  and the sphere (inbound and outbound, split at :math:`t^*`), so a
  consumer that counts segments by slot sees it twice; the verification
  spec's "five segments" through the solid sphere's centre are six slots
  here.
- **Parameters are measured from the foot of the caller's line**, not
  from the base point the line was built from and not in the partition's
  canonical frame: the slot starts, the image's ``closest_approach`` and
  the crossing parameters are :math:`t` with :math:`x = \text{foot} + t\,\Omega` on
  the line passed to ``chord``, whatever the pose. Convert a base point
  with :meth:`Line.parameter_of <orpheus.geometry.line.Line.parameter_of>`.
- **A parallel line is detected by exact zero.** :math:`|P\Omega| = 0.0`
  only; a line one ulp off parallel has a finite chord of enormous length
  and no ``parallel`` flag, and a line one ulp off a surface is inside a
  region, not on the interface.
- **The slab and the cylinder treat a parallel line outside the domain
  differently.** A cylinder line along the axis inside a hollow body's
  cavity fills the cavity slot with an infinite length; a slab line
  parallel to the planes below :math:`r_0` has no slot to fill (the slab
  has no inner-exterior slot) and its chord is all zeros (`[M]`
  2026-10-05).
- **A tangent line is not on the surface.** :math:`b = r_k` makes no
  crossing, and the line is in the outer region on both sides of the
  touch; only a line lying in a surface (:math:`|P\Omega| = 0` at a
  breakpoint) reports an ``interface``.
- **A line is not a value-equality key** (``eq=False``;
  :ref:`chart-and-chord-lines`).
- **A transit's slice holds untraversed slots.** ``first_slot:stop_slot``
  runs from the first traversed slot to the last, and every slot between
  them is in it, including regions the line misses and a solid body's
  cavity slot, all of length 0. Sum lengths over the slice; do not count
  its slots as segments.
- **Walls are breakpoint indices, and absent ones are out of range.**
  ``entry_wall`` and ``exit_wall`` are :math:`0` or :math:`n` for a
  present transit and :math:`n + 1` for an absent one; an absent
  ``first_slot`` is the slot count. Index per-wall tables with them and
  mask with ``present``, never with a sentinel test of your own.
- **A fibre read at a special direction is that fibre, not the
  measure's density.** On a mirror of :math:`L` or on the rotation axis
  the isotropy is larger and the plane is quotiented by more; the
  disintegration of the line measure wants the generic value there.
  Read the fibre at a generic direction, or at :math:`\hat e_x` on the
  cylinder and the sphere, where the gate shows it is generic
  (:ref:`chart-and-chord-measure`).
- **The fibre's lines run along the chamber representative, not along
  the direction asked.** ``over`` first carries an off-chamber direction
  onto the direction quotient's chamber; the fibre's ``direction`` says
  which, and ``coordinates`` refuses lines along any other.
- **There is no fibre over a direction in the span of the translations.**
  ``over`` raises for the slab's in-plane directions and the cylinder's
  axis; a rule over directions on those rows must not put a node there.
- **The density is not the local Jacobian.** On the cylinder off its axis
  :math:`\mathrm{d}\Omega = \mathrm{d}w\,\mathrm{d}\alpha` locally,
  and ``density`` is 4, because the box is a quarter of the sphere and an
  invariant integrand is counted four times. It is correct only for an
  integrand invariant under the point's stabiliser.
- **The cylinder's impact parameter at** :math:`w = 1` **is** :math:`c`,
  not :math:`c\sin\alpha`: the line is parallel to the axis. A rule
  with a node at :math:`w = 1` sees the parallel line.
- **Grazing at a point on a surface is unresolvable below about**
  :math:`10^{-8}` **rad from** :math:`b` **alone.** Within that band of
  the grazing direction the default chord reads a tangency and reports no
  length inside the surface (:ref:`chart-and-chord-directions`). Pass the
  line's level :math:`(c, c|\Omega_x|/|P\Omega|)` to ``chord`` and the
  direction is read; without it a direction rule should not put nodes
  there.
- **A level must describe the line it is passed with.** ``at_level``
  refuses a pair whose :math:`r_*^2 - y_*^2` misses the current level's
  by more than 64 ulp of the larger square (the default level's is
  :math:`b^2`); a level from another line (the next radius, a half-chord
  from another node) is a different line, and reading its half-chords
  would be silently wrong.
- **Read a point from the nearest exact point, never through the
  parameter.** A node or a piece end on a crossing is
  ``chord.rays_at(column)``; one inside a slot is advanced from the
  nearest crossing, or from ``rays_at_closest_approach()`` when that is
  nearer, by a short distance. Advancing toward :math:`t^*` from a far
  crossing cancels :math:`r^2 - b^2`, and ``at_level`` refuses the result
  (:ref:`chart-and-chord-rays-at`).
- **A level is exact at and above its radius.** Below :math:`r_*` the
  form :math:`(r - r_*)(r + r_*) + y_*^2` subtracts, and is no better than
  :math:`(r - b)(r + b)`. Pass the lowest radius the line is read at; the
  characteristic reference's line rule passes each node's panel top,
  which is at or below every radius its line crosses.
- **A closed form of** :math:`b` **and a posed partition's chord differ by
  a few ulp.** A :class:`~orpheus.geometry.chord.ConcentricPartition`
  moves the line by its pose's inverse first, which recomputes the
  moment, so its :math:`b` differs by a few ulp even under the identity
  pose.
- **The line measure is not divided by** :math:`4\pi`. The fibre's density
  and the line box's are the invariant measure
  :math:`\mathrm{d}A_\perp\,\mathrm{d}\Omega` itself; a consumer
  computing a scalar flux divides by :math:`4\pi`
  (:ref:`chart-and-chord-line-domain`).
- **The cylinder's line coordinate is the polar angle, its directions'
  coordinate the axial cosine.** The references' line box uses
  :math:`\theta`, where the density :math:`8\pi\sin^2\theta` is analytic;
  the direction box uses :math:`w = |\Omega_z|`, where the direction
  measure is uniform. A rule built for one is not a rule for the other.
- **A representative line's** :math:`b` **is its coordinate to an ulp,
  not bit for bit.** The kernel's line returns its foot from its moment,
  which rounds; compare impact parameters with a tolerance.
- **Read a ray from its point, never from a line built through it.**
  ``Line.through`` and ``parameter_of`` give the point's parameter from
  the line's rounded :math:`b`, so a point on a wall reads a run of an ulp
  outward and an orbit coordinate an ulp above the wall;
  ``rays_from`` reads both from the point's level, exactly.
- **The run ahead is not the run to the wall on a hollow body.** ``ahead`` runs
  through the cavity to the outer surface; ``to_wall`` stops at the first
  wall. A response that ends at the first wall reads ``to_wall``.
- **The cosine at a surface is the cosine in 3-D.** On the cylinder ``cosine_at`` is
  :math:`|P\Omega|\,h/r`, which equals the in-plane cosine :math:`h/r` only
  for a line normal to the axis.
- **The measure density is a density, and its integral over a narrow
  cell far from 0 is ill-conditioned.** Compare a density integrated over
  :math:`[a, b]` with the measure at a tolerance carrying
  :math:`1 + \max(|a|, |b|)/(b - a)`, never at a bare ulp count.


Development history
===================

.. list-table::
   :header-rows: 1
   :widths: 14 58 14 14

   * - Date
     - Decision
     - Commit
     - Issue
   * - 2026-10-05
     - The geometric kernel seed: ``orpheus.geometry.chart``,
       :mod:`orpheus.geometry.line`, :mod:`orpheus.geometry.chord`. The
       user ruled that the Variant-α chord oracles are not patched further
       ("check if there is a better way to architect the general idea
       before patching old code") and that they are "the seed of something
       bigger"; the design was reviewed (W5) before any code and revised on
       the rulings in ``.claude/plans/characteristic_reference_architecture.md``:
       crossings solved once in the orbit space, lines in Plücker
       coordinates, regions from the crossing order, the typed interface,
       the pose, and architecture E's 1-D ``Chart`` pulled forward.
     - ``fe0ca696``
     - #405, #551
   * - 2026-10-05
     - The review of the built kernel (qa, ``seed_qa.md``; the elegance
       enforcer, ``seed_elegance.md``) and the user's rulings on it. The
       exterior codes, negative integers that numpy read as valid
       indices (a hollow sphere's cavity took the outermost region's cross
       section: optical depth 7.0 for 5.0), became the out-of-range codes
       :math:`n` and :math:`n + 1`, with "no interface" :math:`n + 1`
       ("Out-of-range codes n, n+1"). The chart is derived from (kept
       columns, linear group) and returns the line's image as a
       ``RadialImage`` or an ``AxialImage`` ("Derive it now"). The slots
       read the crossings, so the crossing-order rule has one home. The
       cylinder's beam density is over :math:`b \ge 0`. :math:`|P\Omega|`
       is a scaled norm (an underflowing direction had given
       :math:`b = 5.6 \times 10^{-6}` for 0); a mixed batch of parallel and
       crossing lines no longer evaluates :math:`-\infty + \infty`; a
       negative distance coordinate is refused; ``Line.moved_by`` states
       its parameter shift.
     - ``fe0ca696``
     - #405, #551
   * - 2026-10-06
     - The two verbs P1 of the characteristic references reads first,
       each by ruling ("Transits: in the kernel", "Directions at a point:
       chart verb"): :attr:`Chord.transits <orpheus.geometry.chord.Chord.transits>`,
       with walls by breakpoint index and out-of-range absent codes, and
       ``Chart.directions_at``,
       the box of :math:`S^2/\mathrm{Stab}(x)` with its density, the
       kernel's impact parameter and the scale-free tangencies, the grazing
       value included. The :math:`S^2/D_{1h}` orbit space was not built
       when this row was written (#581); the chord's own scale limit is #582.
     - ``2b2d7703``
     - #405, #581, #582
   * - 2026-10-07
     - Two verbs for the characteristic reference's third rung, each by
       ruling ("Q2: the line domain is a kernel verb on Chart"; "Q4: the
       volume density moves to the kernel"):
       :meth:`CoordSystem.measure_density <orpheus.geometry.coord.CoordSystem.measure_density>`,
       the derivative of the one measure and the area of a level set, onto
       which the reference's ``PanelBasis.volume_density`` retired; and
       ``Chart.line_domain``,
       the oriented lines modulo :math:`G_c` with their invariant density,
       gated by Cauchy's formula. The cylinder's second coordinate is the
       polar angle (the user's ruling of 2026-10-06, after the axial
       cosine's square-root end cost the escape probability
       :math:`5.4 \times 10^{-4}` at 8 points). The production twin
       ``compute_areas_1d`` is #584.
     - ``71a207fa``
     - #405, #584
   * - 2026-10-08
     - The image of a line carries an exact level (#590): a
       line stores :math:`b` to an ulp, and near a tangency that loses the
       half-chord (qa's F3 on the characteristic reference: a wall reading
       off by about :math:`3 \times 10^{-15}/(1 - a)` at every
       resolution). :class:`~orpheus.geometry.chord.RadialImage` gained
       ``level`` and ``level_half_chord``, every half-chord is formed by
       :func:`~orpheus.geometry.chord.half_chord` from them, the default
       :math:`(b, 0)` is the plain chord bit for bit, and
       ``ConcentricPartition.chord`` takes a caller's pair, held to agree
       with :math:`b` to 64 ulp of :math:`r_*^2`. ``parameters_at`` on
       both images is the one spelling of a parameter at a level, read by
       the chord and by the reference's reading at a point;
       ``DirectionDomain.on_stratum`` names the stratum predicate. The
       level is the image's, not a field of ``Line`` (the user's ruling of
       2026-10-08).
     - ``b76b9a9d``
     - #405, #590
   * - 2026-10-11
     - P2 of the characteristic-reference campaign: the reference code's
       chords, locators and line densities onto the kernel. New verbs:
       ``ConcentricPartition.rays_from`` and
       :class:`~orpheus.geometry.chord.Rays` (the chord read from points
       on their exact level), ``Chord.lengths_between`` (with
       ``lengths_beyond`` its case :math:`t_1 = +\infty`),
       ``Chord.line_integral``, ``Chord.cosine_at`` and
       :func:`~orpheus.geometry.chord.region_half_lengths`;
       ``RadialImage.orbit_coordinate_at`` formed from the level. Moved
       onto them: the characteristic ``impact_rule`` (0 ulp), the
       F\ :sub:`N` sphere reconstruction, ``chord_half_lengths``, the
       Peierls ray layer (``rho_max``, ``rho_inner_intersections``,
       ``optical_depth_along_ray``, ``which_annulus`` and
       ``source_position`` retired), and the characteristic period's and
       impact panels' depths. Collision probability's density read from
       ``Chart.beam_density``, which fixed the sphere's missing
       :math:`\pi` (ERR-107, #283, #509). The move found the Peierls
       cylinder-3D pairing (ERR-108) and the hollow single-region shortcut
       (ERR-109). Production's chords and locators are #595 and #596, by
       the user's ruling.
     - ``124edf67``
     - #578, #419
   * - 2026-10-12
     - ``ConcentricPartition.refined_at`` and ``coarsening``: a partition
       refined at a level, and the map of its regions onto what it refines
       (:ref:`chart-and-chord-refinement`), moved into the kernel from the
       characteristic reference, where "the coarse region of each fine
       region" was spelled three times (the elegance review's S2, P3 step 3
       of #405).
     - ``c9db13e3``, docs ``1ad1f557``
     - #405
   * - 2026-10-13
     - ``Chord.rays_at(crossing)`` and ``Rays.advanced(distance)``: a line
       read from one of its crossings, exactly on its surface, and from
       points advanced along it, each re-anchored at its own coordinate
       (P3 step 3f of #405, the user's rulings: the offset's home is a
       geometry verb; a crossing is anchored exactly, a slot end advanced
       from it). Gates KG1 to KG3.
     - ``c7904de6``
     - #405
   * - 2026-10-13
     - ``Chord.rays_at_closest_approach`` (a slot ending without a
       crossing is anchored at :math:`(b, 0)`, the user's ruling "Anchor at
       the closest approach") and ``Chord.take`` (only the live points,
       each on its own line, the user's ruling that reversed the same day's
       broadcast ``rays_at`` and ``Rays.where``); ``RadialImage.at_level``
       holds a pair to the current level at the larger scale, after a point
       rule's re-levelled line read 75 to 100 ulp of the inner radius's
       square. Gates KG4 to KG6 and K7's second row.
     - ``25b0c38f``
     - #405
   * - 2026-12-16
     - The chart retires onto the orbit spaces (W6 U6 of the ontology
       chart). A 1-D coordinate system is read as
       ``RealSpace(3).quotient(group_of(coord, 1))`` and
       ``ConcentricPartition.of(coord, breakpoints)``; every verb of
       ``Chart`` has a successor on the quotient, the group or the
       partition. The oriented lines become a G-space of their own,
       :data:`~orpheus.geometry.manifold.ORIENTED_LINES`, beside the point
       spaces, and their orbit space a
       :class:`~orpheus.geometry.manifold.LineQuotient`, a bundle over the
       directions whose fibre over a direction is an orbit space of the
       impact plane; its density, the plane's orbit volume times the
       group's projected speed, replaces the hand-written beam density
       and the line box in production, and Cauchy's law gates it over the
       36 line quotients of the population, with three controls (the fold
       forced to 1, to 2, the speed dropped). The directions at a point
       and the line box move to the references' closed forms,
       ``orpheus.derivations.common.body_forms``, held to production by an
       agreement gate. Collision probability reads ``lines.over(e_x)``,
       bit for bit against the spelling it replaced. The fibre answers
       for the direction asked: the motion that carries a point to its
       representative, ``Quotient.carry``, is built by the fold and
       replaces the round trip through the orbit coordinates, which lost
       :math:`\varepsilon/s^2` near an axis and took a direction off its
       mirror.
     - ``9030e812``, ``6c61d365``, ``7edde932``
     - none (plan ``ontology_chart.md``)
