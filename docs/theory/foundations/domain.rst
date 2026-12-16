.. _theory-domain:

====================================
Domain — the face and its frame law
====================================

Key facts
=========

.. py:currentmodule:: orpheus.geometry.face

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
