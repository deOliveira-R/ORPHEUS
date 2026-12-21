.. _theory-domain:

=====================================================================
Domain — a box in an orbit space, its faces and their frame law
=====================================================================

Key facts
=========

.. py:currentmodule:: orpheus.geometry.face

* **A domain is four data.** :class:`~orpheus.geometry.domain.Domain` is the
  orbit space :math:`\mathbb{R}^3/G = \Sigma/W` of a spatial group, a region
  partition of a box in the section :math:`\Sigma`, one material per region,
  and one role (a deck or an integer tag) per face. Every other datum is
  derived from the four (:ref:`domain-the-domain`).
* **A face of the domain is a face of the box off the walls of** :math:`W`.
  A face that lies on a wall of the chamber is a fold of space onto itself,
  not a boundary, and carries no role (:ref:`domain-faces`).
* **The deck group and the symmetry are groups moved to a point.** Each is
  generated at the origin and moved to the box by
  :meth:`Realization.about <orpheus.geometry.symmetry.Realization.about>`,
  :math:`T_c G T_c^{-1}`, with the point and the lattice lengths held as exact
  rationals; neither is stored (:ref:`domain-derived-groups`).
* **A deck is admitted iff its motion normalises** :math:`W`: then it maps the
  orbit space to itself. A face whose deck motion does not is a tag, and the
  problem binds an exterior condition to it (:ref:`domain-deck-admission`).
* **One domain, one spelling.** An end of a level that the box makes idle is
  refused, so two values never describe one domain (:ref:`one domain, one spelling <domain-one-spelling>`).
* **A one-axis domain is spelled by its factory.** ``Domain.slab``, ``Domain.cylinder`` and ``Domain.sphere`` take the breakpoints,
  one material id per region and the roles of the faces; the coordinate word is the group of the orbit space, read back by
  :func:`~orpheus.geometry.spatial_group.coord_of` where a word is still the key, and the retired one-axis geometry class has no member
  on a domain (:ref:`domain-one-axis`).
* **The measure of a domain is its orbit volume.** The face areas and the cell measures of a mesh of a domain are the density and the
  cell measures of ``domain.quotient.orbit_volume``; the density is the area of the orbit in closed form (:eq:`manifold-orbit-volume`).

* **A face is a pair of integers.** A face of an axis-aligned box in the
  orbit space :math:`\Sigma` is a codimension-1 cell of the box's cubical
  complex, and it is completely described by its outward normal
  :math:`\hat n_f = s\,\hat e_a`: the axis :math:`a` of the normal and its
  sign :math:`s = \pm 1`. :class:`~orpheus.geometry.face.Face` is that pair
  as a frozen dataclass compared by value, so two faces are equal exactly
  when their axis and sign are, and a face hashes as a key.
* **The name is a rendering, never the identity.** The canonical name of
  :math:`(a, s)` is the axis letter followed by ``min`` for :math:`s = -1`
  and ``max`` for :math:`s = +1`: ``xmin``, ``xmax``, ``ymin``, ``ymax``,
  ``zmin``, ``zmax``, in that order (:meth:`Face.all
  <orpheus.geometry.face.Face.all>`). :meth:`Face.parse
  <orpheus.geometry.face.Face.parse>` is the one input boundary for strings.
  It admits exactly those six names, and every other string, including the
  radial words ``inner`` and ``outer`` that a mesh writes as its own labels,
  raises ``ValueError`` with a message that begins ``Unknown face name``.
* **The letter is a position in the section, not a column of**
  :math:`\mathbb{R}^3`. ``x``, ``y`` and ``z`` name the first, second and
  third coordinate of the section the box lives in. On a Cartesian box in
  three dimensions they are the columns of :math:`\mathbb{R}^3`, and on an
  :math:`(r, z)` mesh the letter ``y`` names the *axial* coordinate, which
  is column 2 of :math:`\mathbb{R}^3`.
* **The letters have one home.** The table of the three letters and its
  inverse live in :mod:`orpheus.geometry.coord`
  (``orpheus.geometry.coord.AXIS_NAMES``,
  ``orpheus.geometry.coord.AXIS_INDEX``), the lowest module that every
  user of a letter already imports. The face module imports them from there
  and ``coord`` imports nothing from a face module. The string-keyed
  functions of the retired ``orpheus.geometry.faces`` (``face_name``,
  ``face_normal``, ``face_opposite``) are gone: a face is a :class:`Face`
  everywhere, and ``FACE_NAMES`` is derived from :meth:`Face.all` in ``face.py``.
* **A different thing carries the same word.** The enumeration of the two
  statements of a dense metric, ``METRIC`` and ``GRAM``, is
  :class:`~orpheus.numerics.metric.MetricSide`, and the keyword of
  :meth:`DenseMetric.of <orpheus.numerics.metric.DenseMetric.of>` is
  ``side=``. It is not a face of a box, and two production classes named
  ``Face`` would share a qualified name, which the content-identity census
  refuses.

The face
========

.. _domain-face:

Definition
----------

A box in :math:`\Sigma` is the product of intervals
:math:`\prod_a [l_a, u_a]`. Its boundary is the union of the faces
:math:`\{x_a = l_a\}` and :math:`\{x_a = u_a\}`. The outward unit normal of
the first is :math:`-\hat e_a` and of the second :math:`+\hat e_a`, so the
pair :math:`(a, s)` determines the face and the normal both,

.. math::

   \hat n_{(a,s)} = s\,\hat e_a, \qquad
   (a, s) \in \{0, 1, 2\} \times \{-1, +1\}.

The constructor of :class:`Face` raises unless the axis is an integer in
:math:`\{0, 1, 2\}` and the sign is the integer :math:`-1` or :math:`+1`. An
integer is anything ``operator.index`` accepts, so a numpy integer passes and
is stored as the ``int`` it indexes; a ``bool`` is not an integer here, and a
float or a string is refused with ``TypeError``. There is no state
of the type that is not a face.

The face across the box
-----------------------

:attr:`Face.opposite <orpheus.geometry.face.Face.opposite>` flips the sign
and keeps the axis. It is an involution without a fixed point, and the two
outward normals are opposite, :math:`\hat n_f = -\hat n_{f'}`, so a
direction outgoing at one face is incoming at the other with
:math:`|\Omega\cdot\hat n|` preserved. This is the *geometric* opposite. It
is not the partner of a face under a deck: a rotation deck's partner cannot
be derived from the face alone, so the partner is derived from the deck
group and is not a field of :class:`Face`.

Why a value and not a string
----------------------------

A face written as a string admits any text, and its axis and sign are re-parsed
at every reader (the retired ``face_normal``), so a misspelt face survives until the first
reader that parses it. The value refuses at construction, compares by value,
and makes the axis and the sign attributes that no reader recomputes. The
strings remain only at the edges that speak them: a name enters through
:meth:`Face.parse`, the one door, and leaves through :attr:`Face.name` in messages.

.. _domain-frame-law:

The frame law
=============

:attr:`Face.axis` indexes the **section's coordinates**, not the columns of
:math:`\mathbb{R}^3`. Every cosine or half-range index that derives from a
face must therefore be read through the section's map from a face to the
direction of its normal in :math:`\mathbb{R}^3`, never from the bare index.

On a Cartesian box the two coincide and the law is invisible. On an
:math:`(r, z)` mesh they do not: the face ``ymax`` has axis 1, which is the
second section coordinate, the axial one, but a reader that takes the bare
index 1 reads column 1 of the ordinate table, the :math:`y`-cosine, where
the axial direction is column 2.

The defect, measured
---------------------

Take the folded product quadrature
``Quadrature.folded_product(4, 4)``, with nodes ``q.nodes`` of shape
:math:`(8, 3)` and weights ``q.weights`` of total :math:`4\pi`. The signs of
column 1 and column 2 of the nodes differ on **4 of the 8** ordinates. The
weighted absolute cosine that a reader of the face ``ymax`` forms,

.. math::

   \sum_m w_m\,|\mu_{m,c}|,

reads :math:`7.0210` for the bare index :math:`c = 1` and :math:`6.5504` for
the axial column :math:`c = 2` (numpy ``float64``, the two sums of
``q.weights * abs(q.nodes[:, c])`` over the eight ordinates). No refusal
fires on either: both are well-formed numbers of the right shape, so a
wrong frame is a **silent wrong answer**, a face measure off by about
:math:`7\%` that nothing in the arithmetic reveals.

The readers
-----------

Four sites turn a face's own axis index into an :math:`\mathbb{R}^3` column:
the trace's mean-axis-cosine of a face specification, the trace's weighing
test of a face key, the mesh axis's half-range of a face label, and the
streaming method space's half-range after the face name is parsed. Fixing one
leaves three silent, so the law is a statement over the *readers*: the repair
is to route all four through the section, and until that is done the defect
is real and measured as above. It is the reason :attr:`Face.axis` is
documented as a section coordinate.

What the law does not say
-------------------------

The law does not give a face a column. A face is a cell of the box in
:math:`\Sigma`; which direction of :math:`\mathbb{R}^3` its normal points in
depends on the section, which the face does not know. The mapping from a
face to a column is the section's, and it is the one place that may read
:attr:`Face.axis` as a column.


.. _domain-the-domain:

The domain: a box in an orbit space
===================================

.. py:currentmodule:: orpheus.geometry.domain

Definition
----------

A problem's geometry is posed on the orbit space of its spatial symmetry. A
spatial group :math:`G` (a closed subgroup of the rigid motions of
:math:`\mathbb{R}^3` that acts polarly, :ref:`manifold-group-with-translations`)
has a flat section :math:`\Sigma`, a Weyl group
:math:`W = N_G(\Sigma)/Z_G(\Sigma)` generated by the sign changes of the walled
axes of :math:`\Sigma`, and a closed chamber :math:`C` of :math:`W` that meets
each orbit exactly once, so that :math:`\mathbb{R}^3/G = \Sigma/W \cong C`. A
slab is the group of translations in :math:`y` and :math:`z`, with section the
:math:`x` axis and :math:`W` trivial; a solid cylinder is the rotations about
:math:`z` with the translations along it, with section the ray :math:`r \ge 0`
and :math:`W = \{\pm 1\}`; a sphere is :math:`O(3)`, with the same ray and the
same :math:`W`.

A :class:`Domain` is the tuple

.. math::
   :label: domain-four-data

   D = (\mathbb{R}^3/G,\; P,\; m,\; \rho), \qquad
   m : \{\text{regions of } P\} \to \mathbb{Z}, \qquad
   \rho : \{\text{faces of } D\} \to \{\text{decks}\} \sqcup \mathbb{Z},

where :math:`P` is a :class:`~orpheus.geometry.region_partition.RegionPartition`
of a box :math:`B = \prod_a [\ell_a, u_a] \subset \Sigma` (the theory of the
partition is :doc:`region_partition`), :math:`m` gives one material id per
region in the partition's row-major order, and :math:`\rho` gives one role per
face. The fields are exactly these four, ``quotient``, ``regions``,
``materials`` and ``roles``, and they are the content of the digest. The order
in which a caller gives the roles is not content: the constructor stores them
in the order of the faces.

The constructor refuses, each with its own message and in this order, a
quotient of a base other than :math:`\mathbb{R}^3`, a box whose dimension is
not the section's, a box that leaves the closed chamber (asked of the two
corners through :meth:`Section.lift
<orpheus.geometry.spatial_group.Section.lift>`; on a radial axis the first
breakpoint is a radius :math:`r_0 \ge 0`, so a negative :math:`r_0` is refused
as a radius before any role is read), an end its box makes idle
(:ref:`one domain, one spelling <domain-one-spelling>`), a material count that is not the region count, a
role on a face that is not a face of the domain or a face without a role, and a
deck that is not admitted. The eight factories (``slab``, ``cylinder``,
``sphere``, ``uniform_boundary``, ``from_homogeneous``, ``from_thicknesses``,
``wigner_seitz_pin_cell``, ``pwr_slab_half_cell``) build the one-dimensional
domains from a coordinate word and its breakpoints through one body; their
laws, the faces read off the box, the cell measures and the face areas are
gated in ``tests/gates/geometry/test_domain_factories.py``. Each keys its roles by face
from the start: ``slab`` reads ``left`` and ``right`` as the faces
:math:`(0, -1)` and :math:`(0, +1)`, ``cylinder`` and ``sphere`` read ``outer``
and, for a hollow body, ``inner`` the same way, and ``from_thicknesses`` takes a
mapping ``roles`` from face to role where the layered geometry takes a tuple in
the order of its faces. No factory counts roles or guesses which face a
positional role meant; the constructor parses each role once and names the face
of any mismatch. An iterator of breakpoints is read once at the factory's edge,
and a factory that derives its breakpoints (``wigner_seitz_pin_cell``,
``from_thicknesses``) refuses in the names of its own arguments.

**The Wigner–Seitz factory states radii.** A pin cell is published as radii (fuel, cladding, cell), so
``wigner_seitz_pin_cell`` stores ``(0, r_fuel, r_clad, r_cell)`` as literal breakpoints, with :math:`r_{\rm cell} = {\rm pitch}/\sqrt{\pi}`.
`[M]` 2026-12-19, ``Domain.wigner_seitz_pin_cell().one_axis_factor().breakpoints`` at the default arguments ``(0.9, 1.1, 3.6)``:
``(0.0, 0.9, 1.1, 2.0310825007719226)``, so no mesh built on the default pin cell moves. The half-cell slab
(``pwr_slab_half_cell``) is published as thicknesses and uses ``from_thicknesses``, the left fold of its widths.

**The readers of one axis ask the domain.** :meth:`~orpheus.geometry.domain.Domain.one_axis_factor` returns the one factor of a domain cut
along one axis, or raises one ``ValueError``; the mesher, the reference specification and the reference door (``body_coord``,
``axis_breakpoints``) each state their own refusal around it, so a domain cut by a radial level, or along two axes, is refused where it is posed
and not by a later reader. :meth:`~orpheus.geometry.domain.Domain.interval` is the factory every named one-axis factory calls, with ``roles`` keyed
by face. A periodic cell of the plane is :meth:`~orpheus.geometry.domain.Domain.periodic_cell` (a translation on each of its four faces), and
:meth:`~orpheus.geometry.domain.Domain.periodic_pitch` answers whether a domain is the square :math:`[0, p]^2` of one; the Monte Carlo walk
admits that domain and refuses every other one. The coordinate word a one-axis domain was posed with is read back by
:func:`~orpheus.geometry.domain.coordinate_word`, the one tagged read.

.. _domain-one-spelling:

**One domain, one spelling.** A factor of the partition is a function on all of
:math:`\Sigma`, and the domain reads it on the box alone, so an end or a cut that
no point of the box reaches says nothing there, and the factor with it would be
a second value describing the same domain. Each such spelling is refused where
it first becomes a second one:

* a radial factor's lower end ``Unbounded()`` equals ``Bounded(0.0)``
  everywhere, a distance being never negative: the factor
  (:class:`~orpheus.geometry.region_partition.LevelCuts`) refuses it with no box
  involved;
* an interval of a radial factor that holds no point of the box is an empty
  region, the twin of an axis cut outside the open box side: the partition
  refuses both (:doc:`region_partition`), the radial one by one law that
  covers a cut the box does not cross and an end that leaves the whole box out
  (an upper end at or below :math:`d_{\min}`, a lower end at or beyond
  :math:`d_{\max}`);
* an end the box makes idle is refused by the domain: an axis factor's
  ``Unbounded`` end (the box edge bounds it; the message names ``Bounded`` at
  the edge), a radial upper end ``Bounded(v)`` with :math:`v \ge d_{\max}`,
  which no point of the box passes, and a radial lower end ``Bounded(v)`` with
  :math:`0 < v \le d_{\min}`, the least distance the box reaches.

The canonical radial ends are therefore ``Bounded(0.0)`` below and
``Unbounded()`` above, what :meth:`RegionPartition.shells
<orpheus.geometry.region_partition.RegionPartition.shells>` emits. Reach is
decided exactly, by :meth:`Box.reaches_below
<orpheus.geometry.region_partition.Box.reaches_below>` and
:meth:`Box.reaches_beyond
<orpheus.geometry.region_partition.Box.reaches_beyond>`, which compare squared
distances of the box's corners and the centre read as rationals, so the 3-4-5
box :math:`[0, 3] \times [0, 4]` about the origin, whose farthest distance is
exactly 5, refuses the upper end ``Bounded(5.0)``. The second spellings matter:
on the slab :math:`[0, 4]` cut at 1 and 3 with materials :math:`(0, 1, 0)`, the
spelling with an open end lost the mirror (its symmetry had one element against
two), while the radial second spellings measured on two boxes kept the symmetry
and differed only in the digest (``[M]`` 2026-12-17).

**The point orbit space has no domain.** The whole Euclidean group
:math:`E(3)` acts transitively: its orbit space is a point, its section has no
axis, and its Weyl group is the one element of :math:`O(0)`. A box has at least
one axis (a :class:`~orpheus.geometry.region_partition.Box` refuses corners
with no coordinates), so no domain is posed on that quotient, and
:attr:`Section.weyl <orpheus.geometry.spatial_group.Section.weyl>` refuses
there by name (``SCOPE-BOUNDARY[point-weyl]``), while
:attr:`~orpheus.geometry.spatial_group.Section.weyl_order` answers 1.

.. _domain-faces:

The faces
---------

The faces of the box are the :math:`2k` pairs :math:`(a, \pm 1)` of
:ref:`domain-face`. A wall of the chamber is a hyperplane :math:`x_a = 0` of
:math:`\Sigma` that :math:`W` reflects in. A face of the box that lies on such
a wall is not a boundary of the domain: the group folds space onto itself
there, and a neutron reaching it continues into the image of the domain. So
the faces of the domain are

.. math::
   :label: domain-faces-off-the-walls

   \mathcal{F}(D) = \{(a, s) : s = \pm 1\} \setminus
   \{(a, -\sigma_a) : (a, \sigma_a) \text{ a wall of } C,\; \ell_a = 0 \text{ or } u_a = 0 \text{ on that side}\},

listed axis by axis, the :math:`-1` face first (:attr:`Domain.faces`). A solid
cylinder :math:`[0, R]` has one face, its outer surface; a hollow one
:math:`[r_0, R]` with :math:`r_0 > 0` has two; a slab has two whatever its
position, since its :math:`W` has no wall.

When a declaration's faces differ from the domain's, the refusal names the
reason, one wording per mismatch, and asks nothing of which group it is: the
fact is the same for every group. A face given on a wall "lies on a wall of the
orbit space, where the group folds space onto itself, as at the centre
:math:`r = 0` of a solid body or on the plane of a mirror: it is interior and
carries no role"; a face of the domain that would be a wall face (the face
of a wall's axis on the wall's side) but lies off the wall, left without a role,
"lies off the wall of the orbit space on its axis, so it bounds
the domain, as the inner surface of a hollow body does, and needs its own
role" (:meth:`Domain.why_faces_differ`). An earlier wording chose between a
body's words and a face's words by asking the coordinate word of the group
(``coord_of``); it was withdrawn, because the coordinate word is read only at
the parse edge, where a factory reads the user's word, and the distinction it
drew was a difference of words over one fact. Over the 72 boxes of the
population, 101 wrong key sets are refused, and the 50 refusals that give a
reason each name a face that is given and is no face of the domain, or a face
of the domain that is not given. A missing face on the other side of a walled
axis (the outer surface, opposite the wall) is given no reason: the inner
surface's wording would mislead there, and 21 refusals of the population are of
that kind (``[M]`` 2026-12-17).

.. _domain-deck-admission:

Deck admission: the normaliser of :math:`W`
-------------------------------------------

A deck on a face is a rigid motion of :math:`\Sigma` that glues the domain to
its image across that face: the mirror in the face's plane for a
:class:`~orpheus.geometry.deck.MirrorDeck`, the translation that carries the
opposite face onto it for a :class:`~orpheus.geometry.deck.TranslationDeck`. A
motion :math:`g` of :math:`\Sigma` descends to the orbit space
:math:`\Sigma/W` exactly when it maps :math:`W`-orbits to :math:`W`-orbits,
that is when it normalises :math:`W`:

.. math::
   :label: domain-deck-admission

   g \text{ is admitted} \iff g W g^{-1} = W.

For :math:`g = (Q, s)` a signed permutation with a shift and :math:`W` the sign
changes of the walled axes, :math:`g` normalises :math:`W` iff :math:`Q`
permutes the walled axes among themselves and :math:`s` vanishes on them: a
shift along a walled axis moves the wall off the origin. So on the radial axis
of a cylinder or a sphere neither the mirror at :math:`r = R` nor any
translation normalises :math:`W = \{\pm 1\}`: :math:`N(W)/W` is trivial on
that axis, and a wall that reflects there is a *response* a problem binds to an
integer tag (the specular exterior condition), never a deck. On a slab every
mirror and every translation is admitted. The domain asks the question of
:attr:`Section.weyl <orpheus.geometry.spatial_group.Section.weyl>` through
:meth:`Realization.is_normalised_by
<orpheus.geometry.symmetry.Realization.is_normalised_by>`, the one normaliser
body, and the refusal says what is true of every group: the deck's motion does
not map the orbit space to itself. A ``TranslationDeck`` also needs a
``TranslationDeck`` on the opposite face, the pair law of
:func:`~orpheus.geometry.deck.check_pairings_close`.

The motion is the deck's, spelled once and exactly by
:func:`~orpheus.geometry.deck.exact_deck_motion`: on the face's axis
:math:`a` it is the map :math:`x_a \mapsto s\,x_a + t`, the pair
:math:`(-1, 2p)` for a mirror at the face's position :math:`p` and
:math:`(+1, \pm w)` for a translation by the box's exact width :math:`w`, the
sign the face's. Admission reads it rounded once
(:func:`~orpheus.geometry.deck.deck_motion`), and the deck group reads it exact.

**What the criterion leaves out.** A group that already holds a plane mirror,
say :math:`x \mapsto -x`, and a domain on its half-slab :math:`[0, 2]` with a
mirror face at :math:`x = 2`: the two mirrors generate :math:`D_\infty`, a
legitimate gluing, and the mirror at 2 does not normalise :math:`W`, so the
criterion refuses it. Admitting it needs the fundamental domain of the group
generated by :math:`G` and the lifted decks, machinery not built, a declared
scope boundary (``SCOPE-BOUNDARY[deck-lift]``). Nothing is answered wrongly and
no reader is blocked: the same problem is spelled on the group without the
mirror with two mirror decks, and :func:`~orpheus.geometry.spatial_group.group_of`
answers only such groups.

The admission is asked of the whole motion. Asked of its linear part, the
translation by the separation passes on every axis, the radial one included: the
linear part of a translation is the identity, which normalises every group.
The gate ``test_g7b_a_deck_is_admitted_iff_its_motion_normalises_w`` reddens on
that substitution, and so do the population gate of the 36 admitted groups and
the agreement with the per-coordinate table ``admitted_decks`` on the six
coordinate words.

.. _domain-derived-groups:

The deck group and the symmetry, derived
----------------------------------------

**The deck group.** The decks generate a discrete group of motions of
:math:`\Sigma`, the deck group of the domain: the domain's images under it
tile the region the decks continue the domain into. Axis-aligned decks act
axis by axis, so the group is a product over the axes of subgroups of
:math:`E(1)` from :math:`\{1,\ \mathbb{Z}_2,\ \mathbb{Z},\ D_\infty\}`:

* no deck on axis :math:`a`: the trivial factor;
* one mirror, at position :math:`p`: the reflection :math:`x_a \mapsto 2p - x_a`, a :math:`\mathbb{Z}_2`;
* a translation pair on :math:`[\ell, u]`: the lattice :math:`(u - \ell)\mathbb{Z}`;
* two mirrors at :math:`\ell` and :math:`u`: their product is the translation by
  :math:`2(u - \ell)`, so they generate the infinite dihedral group
  :math:`D_\infty`, the reflection at :math:`\ell` with the lattice
  :math:`2(u - \ell)\mathbb{Z}`; the mirror at :math:`u` is the reflection at
  :math:`\ell` followed by one lattice step, so the group does not depend on
  which of the two mirrors names it.

:attr:`Domain.deck_group` builds the product at the origin, the linear mirrors
:math:`x_a \mapsto -x_a` with the lattice lengths, and moves it to the point
:math:`p` whose coordinate on each mirrored axis is the position of one of its
mirrors (0 elsewhere):

.. math::
   :label: domain-deck-group

   \Gamma(D) = T_p\, \Gamma_0\, T_p^{-1}, \qquad
   \Gamma_0 = \bigl\langle\, \operatorname{diag}(\pm 1)_{a \in \text{mirrored}} \,\bigr\rangle \ltimes \Lambda .

**The symmetry.** The symmetry of the domain is the group of motions of the
box that normalise :math:`W` (so that they act on the orbit space) and preserve
both colourings, the material function :math:`x \mapsto m(\operatorname{locate}(x))`
and the role function on the faces. The candidates are the motions about the
box's centre :math:`c`, :math:`x \mapsto Q(x - c) + c`, for the :math:`2^k k!`
signed permutations :math:`Q`. A candidate passes four tests: it permutes the
regions of the partition, it carries each region to one of the same material,
it normalises :math:`W`, and it carries each face to one with the same role.
:attr:`Domain.symmetry` is then the group of the passing linear parts moved to
the centre,

.. math::
   :label: domain-symmetry

   H(D) = T_c\, \langle Q : Q \text{ passes} \rangle\, T_c^{-1}.

A motion that is not a signed permutation (a rotation by an angle that is not a
right angle) is not searched: the colouring group over a continuous candidate
set is machinery not built, a declared scope boundary
(``SCOPE-BOUNDARY[colouring-group]``).

**The material function, not the partition.** Two neighbouring regions of
equal material are one region of the material function, so the symmetry is
read on the coarsest product partition that carries the same function: a cut
of a factor is removed when the materials on its two sides agree on every
slice of the other factors. The slab with breakpoints
:math:`(0, 1, 2.5, 3, 4)`, materials :math:`(0, 1, 1, 0)` and the tag 0 on both
faces carries the material function of :math:`(0, 1, 3, 4)` with
:math:`(0, 1, 0)`, and its symmetry is the mirror about :math:`x = 2` (two
elements); read on the unmerged partition the mirror would carry the cut at
2.5 to 1.5, which is not a cut, and be refused. With materials
:math:`(0, 1, 2, 0)` the symmetry is the identity alone.

Why each group is moved and not spelled
---------------------------------------

Both groups are built at the origin and conjugated by a translation,
:math:`T_c G T_c^{-1}`, by :meth:`Realization.about
<orpheus.geometry.symmetry.Realization.about>`. Each representative
:math:`(Q, s)` of the group becomes

.. math::
   :label: domain-about

   (Q,\; s + (I - Q)\,c),

computed in exact rationals and reduced modulo the continuous translations and
the lattice by the one canonical-form body; the lattice and the continuous
translations do not move, since a translation commutes with a translation. Two
spellings were refused, each for a measured reason.

*The double.* A box's faces are doubles, and the quantities the groups need
are rationals a double rounds. The separation of the faces of the slab
:math:`[0.1, 0.4]` is
:math:`\tfrac{10808639105689191}{36028797018963968}` exactly, while
``0.4 - 0.1`` is the double ``0.30000000000000004``; the group of two mirrors
holds twice that separation, and with the rounded length it is another group:
a different value with a different digest, and the two mirrors spelled as
doubles do not close under the invariant I2 of
:meth:`Realization.generated_by
<orpheus.geometry.symmetry.Realization.generated_by>` (``[M]`` 2026-12-17, with
no lattice and with the rounded one alike). Membership alone does not tell
them apart: asked at its tolerance, the group of the rounded length answers that
the mirror at :math:`0.4` is an element.
Over :math:`10\,000` boxes with lower face in :math:`(0.01, 1)` and upper face
in :math:`(1, 10)`, :math:`8\,349` have a separation that no double holds. So a
:class:`~orpheus.geometry.symmetry.Lattice` length admits a
:class:`~fractions.Fraction`, stored as the double when the rational is one
(every existing lattice keeps its spelling and its digest), and the box answers
each width as the difference of the exact rationals of its faces
(:meth:`Box.width <orpheus.geometry.region_partition.Box.width>`). The
centre is the same (:attr:`Box.centre
<orpheus.geometry.region_partition.Box.centre>`): the square :math:`[0.1, 0.8] \times [0, 0.7]` has the
centre :math:`(0.45, 0.35)` that a double rounds on its first coordinate
(:math:`(0.1 + 0.8)/2` in rationals is not the double ``0.45``), and its
symmetry is the eight signed permutations moved to the exact centre, a
different group from the same eight moved to the rounded one.

*The motions about the centre.* Spelled directly, as the eight motions
:math:`x \mapsto Qx + (c - Qc)` with :math:`c` a double, the shifts
:math:`c - Qc` are doubles whose products do not close: on the square
:math:`[3.3, 3.6] \times [0, 0.3]` the eight motions so spelled are refused by
the closure invariant of :meth:`Realization.generated_by
<orpheus.geometry.symmetry.Realization.generated_by>` (invariant I2), while
moved exactly they form the group. A second door taking exact shifts beside the
motions (a ``shifts=`` keyword on ``generated_by``) was considered and refused:
it would hold one datum, the position of the group, twice, once in the motions
and once in the shifts.

**Membership in doubles, the group held exactly.** Which motions belong to the
symmetry is decided at the partition's tolerance (its one constant
``_ATOL``, :math:`10^{-12}`), in doubles: the four tests read the candidate
motion about the centre as a double motion. The group so found is then held
exactly by the move. The two are different claims, and the first is not exact:
on the slab :math:`[0.1, 0.7]` cut at 0.3 and 0.5 with materials
:math:`(0, 1, 0)`, the mirror about the centre carries the cut 0.3 to
:math:`0.1 + 0.7 - 0.3`, which as a rational differs from 0.5 by about
:math:`2.8 \times 10^{-17}`; the code finds the mirror (two elements), and an
exact oracle would find the identity alone (``[M]`` 2026-12-17). A box whose
cuts a double rounds is read as the box the caller meant.

**Neither group is stored.** :attr:`Domain.deck_group` and
:attr:`Domain.symmetry` are properties, recomputed on every read and absent
from the instance's ``__dict__`` and from the digest. A held derived value is a
second spelling that a construction or a ``dataclasses.replace`` could make
disagree with the four data, and a pickling hazard; the four data are the one
source. The face permutation a symmetry element induces is a verb,
:meth:`Domain.face_permutation`, which raises unless the motion is an element
of the symmetry and returns the image of each face, :math:`(a, s) \mapsto
(b, s\,\operatorname{sign} Q_{ba})` for the column :math:`a` of :math:`Q`. It
reads that image from the face action (the entry whose element has the motion's
linear part), so the two verbs have one source; it derives the group on each call, so a caller that walks the whole group asks
:meth:`Domain.face_action` once, which pairs every element with its permutation
from one derivation (``[M]`` 2026-12-17, a :math:`4 \times 4 \times 4` box of 48
elements: 0.46 s for the action against 0.47 s per ``face_permutation`` call).

The laws of the move
--------------------

:meth:`Realization.about <orpheus.geometry.symmetry.Realization.about>` obeys
four laws, gated on 51 groups (the 37 tabled groups of the spatial law, 12
named point groups and 2 lattice groups) in
``tests/gates/geometry/test_realization_about.py``:

#. :math:`\operatorname{about}(0) = G`, with the same digest;
#. :math:`\operatorname{about}(a).\operatorname{about}(b) = \operatorname{about}(a + b)`, in exact rationals, the points :math:`a, b` including rationals no double holds;
#. :math:`g \in G \iff T_c g T_c^{-1} \in \operatorname{about}(c)` (356 members and 352 outsiders checked);
#. :math:`\operatorname{about}(t) = G` iff the translation by :math:`t` normalises :math:`G` (199 fixed and 218 moved).

**The refusal.** A continuous rotation about an axis moved off that axis, modulo
the translations, is a twist with an axis off the origin, which the canonical
form does not hold; a named point group (whose stored form holds no shift)
moves only by a point every element fixes modulo the translations. Any other
point raises ``ValueError`` tagged ``SCOPE-BOUNDARY[off-axis-rotation]``,
never an approximation (18 refusals in the gate). Both cases are one formula:
each rotation part answers the coordinate axes all its rotations fix (every
axis for no rotation, its own axis for a rotation about one, none for every
rotation of the space), a named point group narrows them to the axes every
element fixes, and the point is refused iff a coordinate off the continuous
translations and off those fixed axes is nonzero; :attr:`Realization.fixed_axes
<orpheus.geometry.symmetry.Realization.fixed_axes>` reads the same answer. The
domain never meets the refusal: its groups are signed permutations.

The population
--------------

The faces, the deck admission and the face permutation are gated over the
admitted groups of the spatial law, the 37 tabled groups less the point orbit
space :math:`E(3)`, that is 36 groups, each on two boxes of width 1, one with
its lower corner on every wall and one off every wall, against oracles that
read only the group's elements (its representatives, its rotation subgroup and
its translation axes), never the section's chamber nor the domain's code
(``tests/gates/geometry/test_domain_population.py``). The hand-built gates of
each object, with the mutation each reddens on, are
``tests/gates/geometry/test_domain.py``.

.. _domain-one-axis:

The one-axis domain: coordinate word, breakpoints, materials, roles
===================================================================

The description of a layered body that a reference solver or a mesher reads is a :class:`~orpheus.geometry.domain.Domain` of one axis:
an interval of positions in one coordinate system, cut into material intervals, with a role at every face of its box that is a boundary.
It is the four data of the domain, spelled by the factory of the coordinate word:

.. list-table:: The four data of a one-axis domain
   :header-rows: 1
   :widths: 16 34 50

   * - Datum
     - Type and constraint
     - What it carries, and why it is spelled this way
   * - ``quotient``
     - the orbit space of :math:`\mathbb{R}^3` by the group of the coordinate word, a
       :class:`~orpheus.geometry.manifold.FlatQuotient`; any other kind of orbit space is a ``TypeError`` (an unconditional check, so a
       domain never reaches the orbit volume or the angular chart of an orbit space that has none)
     - The measure of an interval (length, annulus area, shell volume) and the topology of its boundary. The factories take the word
       from the method that names it, ``slab``, ``cylinder`` or ``sphere``, so a domain and the mesh built from it cannot disagree on the chart.
   * - ``regions``
     - a partition of the box in the section: at least two breakpoints, finite, strictly increasing, with the first at or above the
       origin on a radial word (a box that leaves the closed chamber is refused); stored as floats bit for bit as given, except that
       ``-0.0`` is stored as ``+0.0``
     - The positions :math:`r_0 < r_1 < \dots < r_R` where one material interval ends and the next begins, the first and the last being the
       ends of the box. A slab admits any :math:`r_0`, since a position on a line has no preferred origin.
   * - ``materials``
     - one ``int`` per region; a ``bool`` or a ``float`` is a ``TypeError``, a wrong count a ``ValueError``
     - The key of the material filling :math:`[r_k, r_{k+1}]`, into the ``materials`` mapping that consumers receive beside the domain.
       Inside-out on a cylinder or a sphere, left to right on a slab. Adjacent intervals may share a material.
   * - ``roles``
     - a mapping keyed by :class:`~orpheus.geometry.face.Face`, one entry for each face of the box off the walls of the orbit space,
       each a deck (:class:`~orpheus.geometry.deck.MirrorDeck`, :class:`~orpheus.geometry.deck.TranslationDeck`) or an ``int`` tag
     - The role each boundary face carries (:ref:`domain-face-role`).

The factories keep the keyword names of the class they replaced: ``Domain.slab(breakpoints, mat_ids, left=, right=)``,
``Domain.cylinder`` and ``Domain.sphere(breakpoints, mat_ids, outer=, inner=)`` (``inner`` only on a hollow body),
``Domain.uniform_boundary(coord, breakpoints, mat_ids, role)``, ``Domain.from_homogeneous(width, boundary)``,
``Domain.from_thicknesses(coord=, thicknesses=, mat_ids=, roles=, r_0=)`` and the two conventional pin-cell shapes
``Domain.wigner_seitz_pin_cell`` and ``Domain.pwr_slab_half_cell``. What a one-axis domain no longer carries as a member is
what is derived from the four: the breakpoints are ``domain.one_axis_factor().breakpoints``, the material ids ``domain.materials``,
the roles ``domain.roles`` (one per face, not one per boundary point in a tuple), the tags ``tags_of(domain.roles.values())``, the cell
measure ``domain.quotient.orbit_volume.cell_measures``, and a domain is hollow when its word is radial and its first breakpoint positive.
A coordinate string is refused at the door of the group: ``group_of reads a CoordSystem, got str``. (The retired class refused the kind
tags ``"SLB"``, ``"CYL"`` and ``"SPH"`` with a message that named the three members of ``CoordSystem`` that replaced them; the text is kept in
``tests/gates/_retired/rows_w6_u7b.py``.)

**The domain never interprets a role.** It checks that each entry is a deck or a tag, that the orbit space admits the deck and that
every face of the box off the walls has one role; what a tag means (what a white wall does to the returning flux, whether a method supports
an albedo) is the binding's, a condition per tag supplied with the problem, and each method's realizer table, which answers admission and
realization together at the method's own door (:ref:`bc-architecture-of-record`). The geometry layer cannot hold the response even if it
wanted to: the response is the transport layer's vocabulary (an affine map on a face's half-traces), and imports flow only from more
knowledge to less (:ref:`architecture-layering`).

**What is not here, and where it lives instead.** No cell counts and no discretisation rule: those are the mesh layer's, the interval rules
a ``Mesher`` applies (:ref:`mesh-contract`). No critical dimension: that is a registry's truth record. No group count: that is the
materials'. No infinite medium: an infinite medium is either a problem with no geometry or a finite domain with mirror decks.

A declaration for each shape of boundary:

.. code-block:: python

   from orpheus.geometry import Domain
   from orpheus.geometry.deck import tags_of

   # A bare sphere: one region, one role at the outer surface (the tag 0).
   sphere = Domain.sphere((0.0, 2.872), (0,), outer=0)
   assert (sphere.box.lower, sphere.box.upper) == ((0.0,), (2.872,)) and len(sphere.faces) == 1

   # A reflected slab (reflector | core | reflector): two faces, one tag.
   slab = Domain.slab((0.0, 0.5, 2.5, 3.0), (1, 0, 1), left=0, right=0)
   assert slab.one_axis_factor().breakpoints == (0.0, 0.5, 2.5, 3.0) and len(slab.faces) == 2

   # A hollow sphere: an inner and an outer role, two tags.
   shell = Domain.sphere((0.5, 1.0, 2.0), (1, 0), outer=0, inner=1)
   assert (shell.box.lower, shell.box.upper) == ((0.5,), (2.0,))
   assert tags_of(shell.roles.values()) == frozenset({0, 1})

Two faces carrying the same tag, as the slab's do, are two faces of one exterior model: the binding gives one condition to the tag, and the
symmetry of the domain (:ref:`domain-colouring-symmetry`) is what makes that a checked statement.


.. _domain-face-role:

The face role: a deck or a tag
------------------------------

A role says what the face is: a **deck** (``MirrorDeck``, ``TranslationDeck``) says the domain continues across the face, by a reflection or by
a translation, and a **tag** (an ``int``) says the domain ends there and names the exterior model the problem binds to the face. A deck on a
face of a radial orbit space is a :class:`~orpheus.geometry.deck.DeckError` (a face on the wall of the orbit space is not a boundary at all and
carries no role), and a translation needs a translation on the opposite face (:ref:`domain-deck-admission`). A tag is an integer and never a
typed function, so a domain always has content identity (:ref:`content-identity`), whatever the exterior model is, and a role is the exact twin
of a material id. The tags the faces carry, with the decks excluded, are ``tags_of(domain.roles.values())``; the exterior of a reference
specification must cover them exactly (:ref:`reference-specification`).

.. _domain-derived-boundary:

The boundary is derived, not declared
-------------------------------------

The faces of a domain are the faces of its box off the walls of the orbit space (:ref:`domain-faces`), and nothing else is stated: a slab has
two (``xmin`` and ``xmax``), a hollow cylinder or sphere has two (the inner and outer surface), and a solid one has one, the outer surface,
because the axis or the centre of a radial orbit space is a wall of its chamber and not a boundary. ``Domain.faces`` is that inventory,
``Domain.roles`` is keyed by exactly it, and a role given at the centre is refused as a face that is not one. A hollow body without a role at
its inner face and a slab with one role are refused for the same reason: the keys are not the faces.

.. _domain-colouring-symmetry:

The symmetry: read from the domain, never from the mesh
-------------------------------------------------------

The symmetry of a domain is :attr:`Domain.symmetry <orpheus.geometry.domain.Domain.symmetry>`, a
:class:`~orpheus.geometry.symmetry.Realization` generated at the origin and moved to the box (:ref:`domain-derived-groups`): the isometries
of the box that preserve the orbit space, the material colouring of its regions and the role colouring of its faces. It is derived on demand and
never stored. The colouring symmetry that a mesh carries, :class:`~orpheus.geometry.colouring.ColouringSymmetry`, is a second object with a
second reader: ``Mesh1D.symmetry`` and ``MaterialMesh.symmetry`` still compute it from the cells and the face roles of the mesh, and the two are
compared against hand-written tables of the group the body must have, never one against the call that produced the other (a slab with one
material and equal roles has the identity and the mirror that swaps its two faces; a body whose two faces carry different tags has only the
identity; three partitions of one domain have one group).

.. _domain-stored-breakpoints:

Breakpoints are stored, never re-derived
----------------------------------------

The breakpoints of a domain are floats stored bit for bit as given. A factory that builds them from thicknesses
(``Domain.from_thicknesses``) takes the left fold of the thicknesses from :math:`r_0` once, at construction, and stores the result: the
thicknesses ``(0.1, 0.5, 0.1, 0.2)`` give the last breakpoint ``0.8999999999999999``, and the width of the right reflector of a layered slab,
:math:`r_3 - r_2`, is a difference of two rounded sums that is not in general bit-equal to the left one. A reader that needs "equal widths"
therefore asks for them up to the rounding of the breakpoints and not bitwise (:ref:`reference-bodies`). Re-deriving the breakpoints
from the widths at each read would give a second spelling of one quantity.

.. _domain-structured-mesh:

The mesh: a second partition of the domain's box, with a stored measure per axis
--------------------------------------------------------------------------------

A :class:`~orpheus.mesh.structured.StructuredMesh` is a domain, a second partition of the same box (the cells) and one array of cell measures per axis.
The cells are a product of bounded intervals, one factor per axis of the box in order, so a cell is a box and a distance level (a region of a radial
orbit space, not a cell) is refused. The cells need not refine the domain's regions edge for edge: the material of a cell is the domain's material at
the cell's centre, a quantity the mesh derives once at construction (``cell_materials``, with the region of each cell, ``region_ids``) and never stores a
second time as a free map, and ``is_exact`` says whether no cell straddles a region cut (a cut of an axis is an edge of the cells, bit for bit; a distance cut is
straddled by a cell box that reaches strictly nearer and strictly farther; the bounded ends of a radial level are read too, so a cell over a hole of the domain or beyond its support makes the mesh not exact). The integral of a regionwise function over a cell is its region's value times the
cell's measure only when the cell lies in one region, so ``cell_integrals`` refuses a regionwise weight on a mesh that is not exact. A body whose
materials are a free colouring, one per cell, is the domain whose regions are its cells; a constant fill is a domain of one region.

**The measure of a cell.** :meth:`FlatQuotient.axis_volume <orpheus.geometry.manifold.FlatQuotient.axis_volume>` says what measures an interval along an axis: on
the axis whose ambient column is the radius, the measure of the cell :math:`[r_j, r_{j+1}]` is the shell :math:`c\,(T(r_{j+1}) - T(r_j))` of the orbit
volume, :math:`T(r) = r^p` (:math:`p = 1, 2, 3` on a slab, a cylinder and a sphere); on every other axis it is the width :math:`r_{j+1} - r_j` (the unit volume,
bitwise ``np.diff``). The Weyl order of the orbit space sits on the radial axis: a plane folded by one mirror measures its first axis as twice the width. The cell
volume is the outer product of the axis measures, taken left to right, so a 3-D box and the :math:`(r, z)` mesh of the cylinder (the volumes
:math:`2\pi \tfrac12 (r_{j+1}^2 - r_j^2)\,\Delta z`, summing to :math:`\pi R^2 H`) are the same construction. The weights of ``volume_measure`` are the outer
product of the weights of ``axis_measure`` of the axes, bit for bit.

**Why the measures are stored.** An equal-volume interval of a curved body stores each cell as the share :math:`m/n` of the interval's measure and not as
the shell between its realised edges: the shell goes through a root and a power and moves by an ulp, and the equal-volume invariant (every cell of the
interval is bit-identical, ERR-020) would break. The shares are therefore content and not derivable from the edges. `[M]` Of 960 meshes of the mesher
(three coordinate words, solid and hollow, four interval rules, random breakpoints), 581 store volumes that differ bitwise from the integrated shell of
their own edges. The constructor keeps what it is given and checks each stored measure against the integrated one within :math:`2p + 5` ulp, in the unit at
the scale of the compared quantity (:ref:`mesh-contract-band-unit`: the spacing of :math:`c\,T(r_{j+1})` on a radial axis, of the larger end of the axis on a
translation axis; 7 on a slab, 9 on a cylinder, 11 on a sphere); ``StructuredMesh.over(domain, cells)`` derives the measures for a mesh that no interval rule
placed. `[M]` On the mesher's meshes built from ``CellEdges`` the stored measures are the integrated ones (0 ulp), and from ``Refined`` rules the largest deviation
measured is 1.812 (slab), 5.156 (cylinder) and 6.0 (sphere) ulp in the band's own unit.

**The verbs.** ``indicator_basis`` (the cells as a piecewise-constant basis), ``volume_measure`` (atoms at the cell centres, weights the stored volumes),
``cell_integrals`` (a weight integrated against the continuous measure, not the midpoint rule), ``per_cell`` and ``with_distinct_cell_ids`` are members of
the mesh; each is checked against a hand table. The per-axis arrays are read through ``edges_along``, ``widths_along`` and ``centres_along``, methods of the axis:
no member of the mesh bears the name ``edges``, ``widths``, ``centres`` or ``centers``, which on the one-dimensional mesh were arrays and on a product are one array per axis.

**The two-dimensional curved door.** A mesh on the :math:`(r, z)` orbit space of the cylinder builds and its volumes are correct. The streaming
and diffusion operators of that geometry are not built, so
:func:`~orpheus.transport.mesh.curvilinear_scope.refuse_curvilinear_2d` states that refusal: it raises ``NotImplementedError`` (an
unconditional ``raise``, so it holds under ``python -O``) for a mesh of two axes whose orbit space is curved, and the message names the scope boundary
``rz-mesh``. A plane folded by mirrors is flat and is admitted. The data carrier of the methods (:class:`~orpheus.transport.mesh.material_mesh.MaterialMesh`, and
through it the SN problem and the diffusion mesh) calls it once, where it takes its mesh, and so does the cylindrical streaming stencil.

**What a carrier holds.** :class:`~orpheus.transport.mesh.material_mesh.MaterialMesh`, :class:`~orpheus.sn.problem.SNProblem`,
:class:`~orpheus.diffusion.augmented_mesh.DiffusionMesh` and the reduced streaming operator take the mesh they are given through
:func:`~orpheus.mesh.legacy_adapter.structured_of` once, at construction, and read the :class:`~orpheus.mesh.structured.StructuredMesh` it returns and nothing
else: the cell volumes, edges, widths and measures are the mesh's verbs; the material of each cell is the mesh's ``cell_materials`` itself (the carrier stores no second
map, and the cross-section field it mints holds that same array); the face roles are the roles of the mesh's domain; the coordinate word is read once from the
domain (:func:`~orpheus.geometry.domain.coordinate_word`). A carrier asks no class of its mesh. The method protocol
(:class:`~orpheus.transport.method.TransportMethod`) no longer declares ``axes``: the shared boundary body asks the faces that carry a trace
(:func:`~orpheus.transport.mesh.material_mesh.trace_face_labels`, the faces of the domain less the inner face of a radial axis, #511).

A region of a domain is one connected interval of its cuts, numbered in geometric order, and a regionwise field is indexed by that number. The flux integral a
solution reads (:meth:`~orpheus.sn.solution.Solution.read`) is the integral of the structured mesh the problem holds. The structured mesh does integrate a regionwise weight over a 2-D or 3-D cell, but the read
refuses a mesh of two or more axes for now, an interim guard on a capability whose verification is owed: the region labels a 2-D problem's mesh carries (#569), the
second coordinate of a symbolic weight (#824) and a hand-valued reading of a 2-D flux integral are not yet settled; the guard retires in U9b step 3. The areas of the faces of a body of one axis are derived once and read-only, so the problem and the reduced operator share one array.

Three members are interim and retire when the old mesh classes do (step 5 of the flip of the consumers): the door ``structured_of`` upgrades an old
:class:`~orpheus.mesh.structured.Mesh1D`, :class:`~orpheus.mesh.structured.Mesh2D` or an axis tuple with its cell table; the carrier's public ``mesh`` is a read-only
view of the one object it was given, which no code of the carrier reads; and the axis tuple ``axes`` of a carrier, derived from the mesh on first read, for the readers that still take one: the tests that pass one to the scheme (the carriers
pass the mesh to ``moment_axis`` and ``trial_space``) and the production trace (``trace_faces``, and the method mesh of CP, MoC and MC, which read their own ``axes``). The door refuses a ``Mesh1D`` whose region label of a
cell is not the number of its run (a permuted order, or one label on two separated runs): such a labelling colours the regions a second time beside the material, which
a domain does not carry, so a regionwise field of that mesh is re-posed per region.

.. _domain-history:

Development history
===================

Reverse-chronological (latest first) changelog of this page's subject,
the geometry value. Entries marked *(in development)* live on an
unmerged feature branch and have no landed merge-to-``main`` hash yet;
trust ``git`` over this table for merge status.

.. list-table::
   :header-rows: 1
   :widths: 10 54 10 26

   * - When
     - Milestone
     - Issue
     - Where
   * - 2026-12-18
     - **The domain replaces the structured geometry.** ``StructuredGeometry`` retired into :class:`~orpheus.geometry.domain.Domain`
       everywhere (the mesher, the specification, CP, MoC, MC, the references, the examples); its coordinate word, breakpoints, material
       ids and roles became the domain's quotient, regions, materials and roles. The orbit volume's density became the closed-form area
       of the orbit, ``(|W|/2) S_(p-1) r**(p-1)``, so the face areas and the 2-D cell volumes of the meshes read it, and
       ``compute_areas_1d``, ``compute_volumes_2d`` and ``CoordSystem.measure_density`` retired. ``SlabPinCell`` and ``ConcentricPinCell`` became
       two periodic cells of a 2-D Cartesian domain (``slab_pin_cell`` and ``concentric_pin_cell``). No numerical value moved; the two recorded
       digests that walked the class moved to the digests of the domain, computed by a second encoder written by hand.
     - —
     - not yet merged
   * - 2026-10-24
     - **The geometry declares a deck or a tag per face, never a boundary
       model.** ``StructuredGeometry.boundaries`` became ``face_roles``:
       a ``MirrorDeck`` or a ``TranslationDeck`` where the domain
       continues across a face, an ``int`` tag where it ends, the exact
       twin of a material id. The ``BC`` tag, ``BoundaryTraceLaw``, the
       seven registered laws with ``LawSum`` and ``LawScaled``, the
       ``BoundaryRealizer`` Protocol and the string registries retired
       from the geometry layer (``orpheus/geometry/boundary/``): the
       exterior model is the transport layer's one affine wall condition,
       bound to the tags where the method is known, with one realizer
       table per method answering admission and realization together.
       ``Mesh1D`` and ``Mesh2D`` store a ``FaceRoles`` (``FaceLaws``
       retired, ``outer_law`` became ``outer_role``); the axis slots
       became ``role_low``, ``role_high``, ``role_outer`` and
       ``role_inner``, the last the hollow inner tag the radial axis
       carries and its trace inventory does not list. The geometry gained
       ``symmetry``, the colouring stabiliser read from its breakpoints,
       material ids and end roles
       (:ref:`domain-colouring-symmetry`), and
       ``wigner_seitz_pin_cell`` became ``cylinder(outer=0)`` with the
       white wall bound by its consumer. The hollow-body and CP guards
       moved into the realizer tables as ``Refused`` rows. The
       fingerprint's hollow-sphere digest moved (``eea5d62f`` to
       ``42c18f89``). The retired names and their successors:
       :ref:`bc-wave2-crosswalk`; the candidate refused:
       :ref:`mesh-contract-refuted`, 10.
     - #511, #513, #514
     - the carve's range ``6b090ff9`` (slice S1) to ``471c4737``;
       specification ``.claude/plans/wave2_boundary_carve.md``
   * - 2026-10-10
     - **Three generators read the body classification.** ``Billiard``,
       the trajectory resolvent's generator, was deleted with its family
       at P1 step (e2) of the characteristic reference campaign, with 12
       of the 59 rows of the reference-body gates. Its successor, the
       characteristic reference, reads a body as breakpoints and a
       region map and a wall from its law's factors, so it serves the
       hollow and layered bodies and the white walls without the
       classification.
     - #405
     - ``5aa8cb88``
   * - 2026-10-08
     - **The eigen gauge is declared on the question.** ``Eigen`` gained
       ``gauge``, the production an eigen flux is scaled by; the
       specification resolves it, defaulting to ``EIGEN_GAUGE`` (fission
       and (n,2n) emission, S\ :sub:`N`'s functional) and to ``None``
       where nothing produces. The references read it; the production
       solvers follow in #517. Ruling: the user, 2026-10-08, after the
       characteristic reference's fission-only gauge was found to differ
       from S\ :sub:`N`'s (:ref:`question-values-gauge`).
     - #405, #517
     - ``fe977a90``
   * - 2026-10-02
     - **The reference specification: a question with its materials,
       keyed, and the layer it is posed at is its type.**
       :mod:`orpheus.specification` landed with
       ``InfiniteMediumSpecification(material_id, mixture, question)``,
       posed on energy alone, and ``GeometrySpecification(materials,
       geometry, question)``, admitted in a canonical form (spectators
       dropped, every key resolved to explicit non-zero cells, the datum
       fitted to the problem's groups, regions and readable coordinates),
       with the coordinates :class:`~orpheus.data.cells.Channel` and
       :class:`~orpheus.data.cells.CellCoefficient` in ``data`` and
       :class:`~orpheus.geometry.extent.GeometryExtent` in ``geometry``,
       :meth:`Symbolic.depends_on
       <orpheus.numerics.mesh_free_function.Symbolic.depends_on>`, and the
       group-count rule's one home, :meth:`Materials.uniform_group_count
       <orpheus.data.materials.Materials.uniform_group_count>`, with
       ``InconsistentMaterialsError`` moved from ``transport`` to
       ``data`` (no shim). Ruled the same day (the user): the cells are the
       three emission channels, an extent is one interval's width, the
       nuclide density is deferred, and the infinite medium is the point
       in phase space, so the first build's ``geometry | None`` and the
       proposed geometry value for the infinite medium were both retired
       for a second type. Record:
       :ref:`reference-specification`.
     - #405
     - ``29fe4266`` (the specification), ``eaa74163`` (the two types),
       ``2bc2e8c2`` (the re-review fixes), ``65b533fe`` (the physics docs)
   * - 2026-10-02
     - **What is asked is a physics-free value, and a real number has one
       definition.** :mod:`orpheus.numerics.question` landed with
       ``Eigen(parameter, point, mode)``, ``FixedSource(source, point)``,
       ``Response(detector, point)`` and the modes ``Fundamental`` and
       ``Nearest``, content-identity values admitted at construction.
       Ruled the same day (the user): a parameter's direction is a set of
       reaction-grid cells scaled together, the point is a frozen mapping
       of offsets from the physical value, and the adjoint fixed-source
       question is its own type, with no adjoint flag on any value. The
       2026-09-25 cases ``Eigen(k)``, ``Eigen(c)``, ``FixedSource(σ)`` and
       ``CriticalParameter``, each with a forward and an adjoint, were
       retired before any was built. ``orpheus/geometry/scalars.py``
       moved to ``orpheus.numerics.scalars`` (no shim; since 2026-10-22
       :mod:`orpheus.values.scalars`) and became the
       one conversion the parsers, the encoder and ``Mixture`` make; the
       frozen encoder refuses a ``MappingProxyType`` part. Records:
       :ref:`question-values`,
       :ref:`content-identity-one-real-parser`.
     - #405, #559, #561
     - ``6b179059``, ``31a2dc46``, ``8122abc6``, ``1fde7b59`` on ``main``
   * - 2026-10-02
     - **The source and the detector a specification states are
       mesh-free functions.** :mod:`orpheus.numerics.mesh_free_function`
       landed with ``RegionwiseConstant`` (a per-(region, group) table on
       the angle-integrated space) and ``Symbolic`` (one SymPy expression
       per group on phase space, stored as ``srepr`` text, the SymPy
       version a content part, the text parsed through an AST whitelist,
       only real scalar functions admitted, isotropy decided by
       substitution). Ruled the same day (the user): the :math:`4\pi` is
       the measure, so a table's role picks its arrow into phase space,
       the section for a source and the retraction's adjoint for a
       detector, and neither type carries a density.
       :attr:`CoordSystem.angular_chart
       <orpheus.geometry.coord.CoordSystem.angular_chart>` declares the
       chart per coordinate system (no azimuth reference on the sphere).
       Branch 1: :mod:`orpheus.derivations.common.angular_measure`. SymPy
       became a core dependency. Record:
       :ref:`mesh-free-functions`.
     - #405
     - ``61f82a18`` on ``main``
   * - 2026-10-02
     - **Equality and hash are content, through one encoder.**
       ``orpheus.numerics.content`` landed (since 2026-10-22
       :mod:`orpheus.values.content`): ``encode``,
       ``content_digest`` (blake2b-256), ``ContentlessError`` and the
       ``ContentIdentity`` mixin, with a schema tag per class (the
       user's ruling of 2026-10-01: a key covers the schema, so an
       entry written under an older schema misses) and canonical forms
       that follow ``==`` (the user's ruling of 2026-10-02). ``Mixture``,
       ``Materials`` (no longer compared by identity; ids coerced to
       ``int``; picklable), ``BC`` (hashable, read-only real-valued
       ``params``), every boundary law with ``LawSum`` and
       ``LawScaled``, ``StructuredGeometry``, ``FaceLaws`` (no longer
       equal to a plain ``dict``), ``CellEdges``, ``Mesh1D`` (hashable)
       and ``Mesh2D`` (read-only copied arrays, ``==`` works) moved onto
       it, with the ``Axis`` family and the five space-name digests.
       NaN is refused when a value is constructed. ``FrozenMapping``
       became the one frozen mapping (``Materials.mixtures``,
       ``BC.params``, and the base of ``FaceLaws``), ``name_digest`` the
       one space-name digest, and pickling goes through the constructor.
       The encoder refuses a mutable part, an identity-compared
       dataclass and a complex array. Retired:
       ``Axis._identity_key``, ``Axis._structural_bytes``, the axis's
       ``content_parts`` overrides, ``Mixture._identity_key``,
       ``Mesh1D``'s hand-written ``__eq__``, the ``MappingProxyType``
       stores and ``__reduce__`` methods of ``Materials`` and ``BC``,
       and the ``BC`` branch of ``MaterialMesh``'s law key. Gates:
       spec §1.5 of ``.claude/plans/reference_p1_spec.md``; record:
       :ref:`content-identity`.
     - #405
     - ``a5113ac0`` on ``main``
   * - 2026-09-30
     - **CP's slab left face is the mirror its kernel computes.** The
       guard ``_refuse_a_law_cp_drops`` admitted a slab whose left law
       equalled its right law, on the claim that equal laws are what CP
       computes; Census A measured a white left law solved as a mirror
       (CP 1.212883 against S\ :sub:`N` reflective | white 1.212884 and
       white | white 1.212537), so the guard now admits only a reflective
       left law, and the CP gates declare it (the test helper
       ``cp_body``). Ruling: the user, 2026-09-30,
       ``.claude/plans/boundary_law_ontology.md``, "Third exchange".
     - #513
     - ``8f9300b2`` on ``main``
   * - 2026-09-30
     - **No boundary law is undeclared.** ``None`` retired as a boundary
       declaration everywhere: ``Mesh2D``'s four ``bc_*`` fields gave
       way to ``face_laws``, a mapping from face name to law over the
       inventory the 1-D topology law derives axis by axis; the axis
       classes' laws became required and parsed; one element parser,
       ``parse_boundary_law``, replaced ``_check_boundary_declaration``
       (which admitted ``None``). The S\ :sub:`N` entries'
       ``boundary_condition=`` parameter, the ``_apply_default_bcs``
       fill, the axes' ``with_uniform_bc`` and the shared resolver's
       reflective default retired; ``pwr_pin_2d`` takes a required
       ``law``. After review, both meshes store one ``FaceLaws`` (a
       frozen, ordered, picklable mapping from face name to law) over
       one inventory rule, ``face_inventory``: ``Mesh1D``'s positional
       tuple and ``boundary_faces`` (renamed ``boundary_points``) and
       ``Mesh2D.boundary_faces`` retired; ``wigner_seitz_pin_cell`` and
       ``pwr_slab_half_cell`` lost ``boundaries=``, their laws being
       part of the model. Rulings: the user, 2026-09-29 and 2026-09-30,
       P1 step 3c of ``.claude/plans/reference_cache.md``; the refused
       candidates are 5 to 9 of :ref:`mesh-contract-refuted`.
     - #405
     - ``4318adc5``
   * - 2026-09-29
     - **The mesh refines the geometry, and a Mesher builds it.** The
       measure got one definition, ``CoordSystem.measure``, asked
       through the geometry. The interval rules (``CellsByCount``,
       ``CellsByMaxWidth``, ``Refined`` as ``k * rule`` for :math:`k` a
       power of two, ``CellEdges``) and the spacing rules
       (``EqualWidth``, ``EqualVolume``, one body in the measure
       coordinate) replaced ``RegionMesh``; one rule or one per interval,
       so mixed spacing became spellable. ``Mesh1D`` became
       ``(coord, edges, volumes, mat_ids, face_laws)`` with no geometry,
       stored volumes checked against the measure within :math:`2p + 5`
       ulp, and one declared law per boundary face; ``from_geometry``,
       ``precomputed_volumes``, ``bc_left`` / ``bc_right``, the subdivision
       helper and ``None`` as a ``Mesh1D`` face law retired. The
       ``Mesher`` session (``partition``, ``refine``, ``mesh``) became the
       only construction path. #495 was fixed at its root (on a slab the
       two spacings are one body), and ERR-020's fix became the stored
       share :math:`m/n`. The named-face geometry constructors
       (``slab``, ``cylinder``, ``sphere``, ``uniform_boundary``,
       ``from_homogeneous``) landed with it. Rulings: the user,
       2026-09-29, P1 step 3 of ``.claude/plans/reference_cache.md``;
       what was refuted on the way: :ref:`mesh-contract-refuted`.
     - #405, #495, #539
     - ``3a6468e6``
   * - 2026-09-29
     - **Each reference generator serves the bodies its solvers
       solve.** The ``homogeneous_body`` reading, which refused every
       multi-material or hollow geometry for all four generators,
       retired in favour of
       :func:`~orpheus.derivations.common.reference_body.reference_body`,
       a total classification into four shapes, and one refusal door,
       :func:`~orpheus.derivations.common.reference_body.refuse_unserved`.
       ``Billiard`` gained reachable multi-region sphere, hollow
       sphere and annulus arms, and a new multi-region cylinder arm;
       ``MomentSpace`` gained the symmetric reflected slab, and the
       cross-method adapter for Sood's problem 4 went through it
       instead of calling the solver. The boundary laws joined what a
       generator serves: one reader,
       ``specular_albedo`` (retired at the wave-2 carve, slice S5),
       turns a law into a specular albedo; ``Billiard``'s ``alpha``
       parameter and ``with_alpha`` retired, and ``Spectrum``'s
       ``_extract_R_refl`` with them. The multi-region sphere's
       fixed-source arm lost a defect on the way (ERR-091). The step
       closed #190 and #421.
       Rulings: the user, 2026-09-29, P1 step 2b of
       ``.claude/plans/reference_cache.md``.
     - #405, #190, #421, #536
     - ``1aab17a6``
   * - 2026-09-29
     - **The geometry value is (coordinate system, breakpoints,
       material per interval, law per boundary point).** The string
       kind tag (``"SLB"`` / ``"CYL"`` / ``"SPH"``), the ``Region``
       class, and the ``regions``, ``bcs`` and ``n_endpoints`` fields
       retired, with the tag maps ``_GEOMETRY_TO_COORD`` and
       ``_GEOMETRY_TO_N_ENDPOINTS``. The law count became derived from
       the topological boundary (so hollow cylinders and spheres became
       declarable, and the S\ :sub:`N` / diffusion inner-law guard of
       #511 landed with them); breakpoints became stored rather than
       re-added from thicknesses; ``Mesh1D.from_geometry`` lost its
       ``origin=`` argument (the first breakpoint is the origin); the
       four one-material reference generators gained the shared
       ``homogeneous_body`` reading, which refused the multi-material
       geometry they had read as its first region's material. CP,
       MoC and MC gained refusals of the laws they drop (#513, #514),
       and the admitted S\ :sub:`N` inner law gained its void-cavity
       witness. Rulings: the
       user, 2026-09-29, P1 step 2 of ``.claude/plans/reference_cache.md``;
       gates S2.1 to S2.5 of ``.claude/plans/reference_p1_spec.md``.
     - #405, #511, #513, #514
     - ``b91f1591``
   * - 2026-05-04
     - **Phase F: the geometry layer separates from the registry and
       mesh layers.** ``StructuredGeometry`` was then a kind tag, a
       tuple of ``Region(mat_id, outer_thickness_cm)`` and a tuple of
       endpoint ``bcs`` whose length the tag fixed (``SLB`` 2, ``CYL``
       and ``SPH`` 1, the centreline described as "implicit
       reflective"). The endpoint count was justified by the billiard's
       orbit-space rank, and hollow bodies were anticipated as new tags
       (``HSPH``, ``ANN``). Both readings were superseded on
       2026-09-29: the count follows from :math:`r_0`, not from the
       coordinate system alone, so no new tag is needed, and the centre
       of a solid body is an interior point, not a reflecting surface.
     - —
     - plan ``.claude/plans/dazzling-cuddling-boot.md``
