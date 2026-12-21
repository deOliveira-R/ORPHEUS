.. _theory-region-partition:

=====================================================================
The region partition — one product of level cuts in a closed box
=====================================================================

.. contents:: Contents
   :local:
   :depth: 2

.. dropdown:: Machine header — ``nexus-meta`` schema (PROVISIONAL)
   :color: muted

   .. code-block:: yaml

      module: geometry
      concept: region partition, level cuts, closed box, exterior codes
      role: "the one form of a finite cover of a box by regions: a product of level cuts, each factor cutting one real function of the points at interior values into intervals, with the interface convention (inner-owns), the two exterior codes of a level at a bounded end and the one exterior code of a product, the closed box, and the permutation of the regions under a rigid motion"
      code: [orpheus.geometry.region_partition]
      depends_on: [chart_and_chord]
      related: [domain]


Key facts
=========

- **There is one form.** A region partition is a product of *level cuts*. A
  per-axis partition of a box and concentric shells about a centre are two uses
  of it; they differ in the level and in nothing else, so there is no second
  type.
- **The interval body exists once**, in
  :meth:`LevelCuts.interval_of <orpheus.geometry.region_partition.LevelCuts.interval_of>`:
  ``searchsorted(cuts, v, side="left")``. A value on a cut belongs to the lower
  (inner) interval.
- **A bounded end of a level has an exterior code and an unbounded end has none.**
  The codes of a level are ``below`` (the number :math:`n` of intervals) and
  ``beyond`` (:math:`n + 1`). A product of factors has no two ends, so it has
  **one** exterior code, ``outside`` (:math:`N`, the number of regions).
- **The box is closed.** ``Box.contains`` reads :math:`\ell \le x \le u`.
- **The regions are numbered in C order**: the last factor varies fastest.


The form
========

A *level* (:class:`~orpheus.geometry.region_partition.Level`) is a real function
on the points of the space :math:`\Sigma` the partition lives in. It is one of
two things: ``Level.axis(a)``, the :math:`a`-th coordinate; or
``Level.radial(axes, centre)``, the Euclidean distance, in the coordinates
``axes``, from the point ``centre``. A level holds no chart, no quotient and no
pose: it is the data of a factor, and it is read in the coordinates of
:math:`\Sigma` itself.

A factor (:class:`~orpheus.geometry.region_partition.LevelCuts`) is a level, the
interior cut values :math:`c_1 < \dots < c_{m}` and two ends. There are
:math:`n = m + 1` intervals; interval :math:`j` is :math:`(c_j, c_{j+1}]`, with
interval 0 reaching down to the lower end and interval :math:`m` up to the upper
end. The cuts must increase strictly, and a bounded end must lie strictly
outside them; both are refused at construction, so a factor with a repeated cut
or an end among the cuts cannot be built. A *hole* is a radial level whose lower
end is ``Bounded(v)`` with :math:`v > 0`.

An end (``End = Bounded | Unbounded``) is a closed sum. ``Bounded(v)`` ends the
level at :math:`v`; a value past it reads an exterior code. ``Unbounded()``
ends nothing: every value past the outermost cut reads the outermost interval.

A partition (:class:`~orpheus.geometry.region_partition.RegionPartition`) is a
tuple of factors and the closed
:class:`~orpheus.geometry.region_partition.Box` it covers. **The partition owns
its box**: the bounded end of an axis factor must equal the box's edge on that
axis, which is refused at construction otherwise. An unbounded end is legal in a
box, and every cut of an axis factor lies strictly inside the box side it cuts, because
a cut beyond it bounds an empty region. A radial factor obeys one law for its cuts and its ends: **every interval of it
holds points of the box**, that is, the interval :math:`(a, b]` (inner-owns) from its lower end through its cuts to its upper end
(``Unbounded()`` read as infinity) meets the open range :math:`(d_{\min}, d_{\max})` of the distances from the centre to
the box in positive length, :math:`a < d_{\max}` and :math:`b > d_{\min}`. It refuses a cut the box does not cross (the
ring on one side of it is empty) and an end that leaves the whole box out (an upper end at or below :math:`d_{\min}`, a
lower end at or beyond :math:`d_{\max}`), with one message naming the empty ring, the centre and the box. Reach is decided
exactly (:meth:`Box.reaches_below <orpheus.geometry.region_partition.Box.reaches_below>` and :meth:`Box.reaches_beyond
<orpheus.geometry.region_partition.Box.reaches_beyond>` compare squared distances of the corners and the centre read as
rationals), so on the box :math:`[0, 3] \times [0, 4]` about the origin, whose farthest distance is exactly 5, the cut
5.0 is refused and 4.9 builds; on :math:`[3, 4] \times [4, 5]` (distances exactly 5 to :math:`\sqrt{41}`) the upper end
``Bounded(5.0)`` and the lower end ``Bounded(7.0)`` are refused. A product of factors may still hold an empty cell: two
pins that share an axis are legal, and no point lies in both rings. That case is declared and not refused
(``SCOPE-BOUNDARY[empty-product-cell]``, #821); no factory builds one. A radial factor refuses the lower end ``Unbounded()`` with no box involved: a distance is
never negative, so it reads as ``Bounded(0.0)`` everywhere, one factor with two spellings.

**One partition, one spelling.** A radial level over one axis :math:`a` about a centre :math:`c` reads
:math:`|x_a - c|`. When :math:`c` is not strictly inside the box side :math:`(\ell_a, u_a)`, that distance is monotone
on the box, so the level orders the points exactly as the axis level does and the factor is the axis factor spelled a
second way, with a second digest for one partition. The constructor refuses it and names the spelling to use,
``LevelCuts(Level.axis(a), ...)`` with the box edges as its ends. With :math:`c` strictly inside, the distance folds the
side about :math:`c`, the level is not the axis level, and it builds: on the box :math:`[0, 4]` the radial level about 2
locates :math:`0.5`, :math:`3.5` and :math:`2.0` in regions 1, 1 and 0, while about 0, :math:`-1`, 4 and 5.5 it is
refused (``test_a_radial_level_over_one_axis_monotone_on_the_box_is_refused``). No production builder spells a one-axis
radial level: the shells of Monte Carlo and of the characteristics geometry are radial over two axes.

**An unbounded end on an axis factor stays legal in a partition.** The partition is a function on all of the space, and
there the open end is not a second spelling of a bounded one: its box is asked whether a point is in it before any factor
reads the point, so the open end is never asked about a point the box has refused. Restricted to a box, as a domain reads
it, the open end says nothing the box edge does not, and the domain refuses it as a second spelling of itself and names
``Bounded`` at the edge (:ref:`one domain, one spelling <domain-one-spelling>`). Three production builders use it: the two slab partitions of the Monte Carlo solver
(``orpheus/mc/solver.py``) and the indicator basis's cells (``orpheus/numerics/basis/indicator_basis.py``). Concentric shells are built by ``RegionPartition.shells(axes, centre, cuts,
box)``: one radial factor with the ends ``Bounded(0.0)`` and ``Unbounded()``.
The cells of a box at given edges are built by ``RegionPartition.of_edges(edges)``: one axis factor per axis, cut at the interior edges and ``Bounded`` at the first and the last, over the box those extents span. It is the one spelling of that partition (the mesh of a cell table, the upgrade of an old mesh and every one-axis domain call it), and it refuses a malformed edge array by name, with the axis.


The interface convention
------------------------

An interface value belongs to the inner interval, the convention
:class:`~orpheus.geometry.chord.ConcentricPartition` has always had: at the
breakpoint 0.5, ``region_containing`` returns region 0. The convention keeps the
outer surface of a body in its last region, where the boundary condition acts,
and partitions the closed domain exactly. The control is the opposite choice,
``side="right"``, which differs from the shipped bytes on every interior
breakpoint and on none of the points between them. `[M]` 4 of the 8 034 points
of the four recorded partitions read differently under ``side="right"``, and
they are exactly the 4 points lying on a cut (the 4 interior breakpoints; the
points one ulp either side of a cut read the same under both).

No fixed convention is equivariant under a mirror: on the slab with cuts
:math:`(1, 3)` in :math:`[0, 4]` folded by :math:`x \mapsto 4 - x`, neither
inner-owns nor outer-owns is, because the fold maps the cut 1 onto the cut 3, a point on a cut belongs to the
region below it on both sides, and the fold reverses the regions: inner-owns
reads 1 as region 0, its image 3 as region 1, and the permutation of the
regions sends 0 to 2. The one-sided limit along a direction
:math:`u`, taken by :attr:`Crossings.region_entered
<orpheus.geometry.chord.Crossings.region_entered>`, is equivariant when the
motion also maps :math:`u`. So the point locator keeps one convention and the ray
verb is the one that already exists.


The exterior codes
------------------

For one factor with ends 0.5 and 2.0 and a cut at 1.0, the values 0.3, 0.7, 1.5
and 2.5 read 2 (``below``), 0, 1 and 3 (``beyond``). With the upper end
unbounded, 2.5 reads 1. A non-finite value is in no interval and is refused.

For a product, when any factor reads an exterior code the partition returns the
one code ``outside`` = :math:`N`, with :math:`N` regions. A level has two ends and
so two codes; a product of factors has no two ends, and its exterior is one
class, so the point :math:`(-1, 2.5)` and the point :math:`(1.5, 4)` of the
:math:`2 \times 3` product of the C-order section both read ``outside`` = 6, as
does :math:`(-1, 4)`. No reader of a product tells two exterior codes apart:
``Domain.material_at`` raises on ``outside``, and a materials tuple has :math:`N`
entries.

*What this replaces.* A product once had two exterior codes, ``below`` = :math:`N`
and ``beyond`` = :math:`N + 1`, the first factor in C order that read an exterior
deciding which. They were retired because the mirror of one axis of a product
bounded on both axes had no permutation of the two codes and was refused, though
it is an automorphism of the partition, and a two-dimensional mesh's cells are
exactly such a product.

**The pin cell shows why an end is sometimes unbounded.** The pin cell of the
:math:`10 \times 10` mesh is one radial factor about the cell centre with cuts
(0.9, 1.1), lower end ``Bounded(0.0)`` and upper end ``Unbounded()``: three
regions, the fuel, the clad and the moderator. Of the 100 cell centres, 32
straddle a cut and 68 lie beyond :math:`r = 1.1`, the four corners among them.
The corners are in the box and read the moderator; they are not exterior. A
bounded upper end would read all 68 as ``outside``, which is the mutation that
reddens the gate. The same holds for a Monte Carlo collision: a point beyond
the last radius and inside the pitch box is a legal collision in a corner
(`[M]` 9.007 % of 200 000 uniform points of the default cell, seed 0, from the
locator census of the specification; not re-run by a gate) and reads the outer region.


Membership is asked once
------------------------

Whether a point is in the domain at all is asked once, of the box. The exterior
codes survive only where a factor has a bounded end, which is where a
one-dimensional partition ends or a hole begins. A materials tuple is indexed by
region, so an exterior code is never a key.

**Why the box is closed.** A periodic wrap of a point just below 0 lands on the
upper edge: ``(-1e-17) % 3.6`` is exactly ``3.6``. An open box would refuse a
point that a Monte Carlo flight produces.


The C order
===========

For interval indices :math:`(k_1, \dots, k_m)` of factors with
:math:`(n_1, \dots, n_m)` intervals, the region is the row-major flat index

.. math::

   \bigl(\dots((k_1 n_2 + k_2) n_3 + k_3)\dots\bigr) n_m + k_m,

so a :math:`2 \times 3` product puts :math:`(1, 2)` at :math:`1 \cdot 3 + 2 = 5`
of :math:`N = 6`. The last factor varies fastest. The Fortran order puts
:math:`(1, 0)` at 1 instead of 3, which is the mutation the gate catches.


The permutation under a rigid motion
====================================

``RegionPartition.permutation(motion)`` returns one tuple, the permutation
:math:`\sigma` of ``range(N)``, the regions only, so that its bijectivity is a
fact about the value. ``outside`` is fixed by every automorphism, so for every
motion :math:`g` that maps the box and the set of factors onto themselves,

.. math::

   \mathrm{locate}(g x) = (\sigma_g, N)[\mathrm{locate}(x)]
   \qquad\text{for every } x \text{ on no cut whose sides } g \text{ reverses},

and :math:`\sigma_g(j)` is the region that region :math:`j` is carried onto, not
the region it comes from. The exception is the one stated above: a reflection
exchanges the two sides of a cut and inner-owns does not, so the law fails on the
cuts of a reversed factor, a set of measure zero. Motions that carry one factor
onto another are among these: the exchange of two axis factors with the same cuts
and the same kinds of ends, and the mirror that exchanges two equal pins. The
method raises unless the motion is rigid, maps the box onto itself, and carries
every factor onto a factor of its own kind, a radial factor onto one with its
centre at the image of the centre and the same cuts and ends, an axis factor onto
one with the cuts and the kinds of ends it maps to.

A quarter turn is the smallest motion that tells :math:`\sigma_g` from its
inverse, since a mirror, an exchange and a half turn are their own inverses. On the
square product with one cut at 1 on each axis of :math:`[0, 2]^2`, the turn
:math:`(x, y) \mapsto (2 - y, x)` carries the interval pair :math:`(k_x, k_y)` to
:math:`(1 - k_y, k_x)`, so :math:`\sigma_g = (2, 0, 3, 1)`, whose inverse is
:math:`(1, 3, 0, 2)`.

For the slab with cuts (1, 3) in :math:`[0, 4]` and the mirror
:math:`x \mapsto 4 - x`, the regions :math:`(0, 1, 2)` go to :math:`(2, 1, 0)`:
the permutation is :math:`(2, 1, 0)`. On the :math:`2 \times 3` product the mirror
of :math:`y` is :math:`(2, 1, 0, 5, 4, 3)`, the mirror of :math:`x` is
:math:`(3, 4, 5, 0, 1, 2)` and their product is :math:`(5, 4, 3, 2, 1, 0)`; on
the square :math:`2 \times 2` product the exchange of :math:`x` and :math:`y` is
:math:`(0, 2, 1, 3)`. The law holds on 2000 of 2000 points inside and outside the
box for each. A translation is no automorphism of a partition bounded at both
ends, and is refused.

The one level of the slab keeps its own two codes, ``below`` = 3 and ``beyond`` =
4, which the mirror swaps; the chord reads those, and the gate writes the swapped
codes :math:`(2, 1, 0, 4, 3)` by hand for the chord's side of the law.

The flat index of a region is computed by one body, ``_flat``, shared by
``locate`` and ``permutation``.

The equivariance law this states: for :math:`g` an automorphism of the partition
and :math:`\sigma_g` its permutation, the region entered by the chord of the
line :math:`g\ell` is :math:`\sigma_g` of the region entered by the chord of
:math:`\ell`. It was measured on 8 of 8 lines (two base points, four
directions) against the chord's ``region_entered``; and the fixed-convention
claim above fails for 2 of 2 interior breakpoints of that slab (`[M]` by a hand
locator of the design review, N5b; no gate reads this count, the gate reads the
equivariance of the ray verb).


What it replaces
================

:meth:`ConcentricPartition.region_containing
<orpheus.geometry.chord.ConcentricPartition.region_containing>` held its own
interval body, ``searchsorted`` followed by three corrections for the ends. It
is now a delegate: it keeps its two refusals (a non-finite orbit coordinate, and
a negative one on a chart whose coordinate is a distance) and calls
``interval_of`` on the factor ``LevelCuts(Level.axis(0), breakpoints[1:-1],
Bounded(breakpoints[0]), Bounded(breakpoints[-1]))``. Its returned bytes did not
move: 2009, 2011, 2009 and 2005 points of four partitions read equal to the
table captured before the change. The wrapper ``region_at``, which had no
production caller, is deleted; a point in space is located by moving it into the
canonical frame with the pose's inverse and taking the orbit coordinate first.

The point form
==============

Monte Carlo moves one neutron at a time and asks for one point per flight, so the partition answers one point, given as
a tuple of floats, beside its array form: ``RegionPartition.locate_point``, ``Box.contains_point``,
``LevelCuts.interval_at`` and ``Level.value_at``. Each formula is written once and the two forms share it. The squared
distance of a radial level is ``Level._squared``, which takes coordinates that are floats or arrays; the row-major index
is ``RegionPartition._flat``; and the search of the cuts is ``LevelCuts._search``, ``searchsorted`` over the cuts held once
as an array, which ``interval_of`` and ``interval_at`` both call and neither repeats. Two rules are spelled twice, once
for arrays and once for floats: the rule at the two ends of a level (``np.where`` over an array, a comparison on a float),
and the refusal of a non-finite value and the exterior-to-``outside`` rule of the product (``locate`` and
``locate_point``). ``interval_at`` does not call ``interval_of`` because the array form pays for ``asarray``,
``isfinite`` and two ``where`` on one float: on a radial level of two cuts with a bounded lower end, ``interval_at`` takes
0.71 microseconds and ``interval_of`` 5.2 (min of 15 repeats of 200000 calls, 2026-12-15, laptop,
``python -O``), about seven times. A whole Monte Carlo solve takes 1.24 times (slab) and 1.25 times (concentric cell) what it
took with the hand-written comparisons the partition replaced, with the eigenvalue bit-identical (min of 9 interleaved solves,
100 neutrons, 20 inactive and 60 active cycles, seed 1, 2026-12-15, the same laptop). The gate reads the two forms equal on the cuts, one ulp to each side of
them and of the ends, and on points outside the box.

The three Monte Carlo ``material_id_at`` call ``locate_point`` and the MoC ``_identify_region`` calls ``interval_at`` on
the rings it builds once per mesh (the array form ``interval_of`` is not called by MoC), so a point on an interface
belongs to the inner region in all of them.
