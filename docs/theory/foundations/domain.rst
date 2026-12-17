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
  functions of :mod:`orpheus.geometry.faces` (``face_name``,
  ``face_normal``, ``face_opposite``) delegate to :class:`Face`, and
  ``FACE_NAMES`` is derived from :meth:`Face.all` in ``face.py``.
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
float or a string is refused with ``TypeError``. The string-keyed
``face_name`` hands its arguments to the constructor unchanged, so it refuses
the same inputs. There is no state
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
at every reader (``face_normal``), so a misspelt face survives until the first
reader that parses it. The value refuses at construction, compares by value,
and makes the axis and the sign attributes that no reader recomputes. The
strings remain at the edges that speak them (boundary-condition dictionaries,
messages, the string-keyed functions of :mod:`orpheus.geometry.faces`) through
:meth:`Face.parse` and :attr:`Face.name`.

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
domains from a coordinate word and its breakpoints through one body, and they
agree member by member with the layered geometry they stand beside
(``tests/gates/geometry/test_domain_parity.py``). Each keys its roles by face
from the start: ``slab`` reads ``left`` and ``right`` as the faces
:math:`(0, -1)` and :math:`(0, +1)`, ``cylinder`` and ``sphere`` read ``outer``
and, for a hollow body, ``inner`` the same way, and ``from_thicknesses`` takes a
mapping ``roles`` from face to role where the layered geometry takes a tuple in
the order of its faces. No factory counts roles or guesses which face a
positional role meant; the constructor parses each role once and names the face
of any mismatch. An iterator of breakpoints is read once at the factory's edge,
and a factory that derives its breakpoints (``wigner_seitz_pin_cell``,
``from_thicknesses``) refuses in the names of its own arguments.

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
