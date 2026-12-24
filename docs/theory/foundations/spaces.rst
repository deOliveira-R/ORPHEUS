.. _function-spaces:

==========================================================
Function Spaces: Axes, Measure, and the Collapse Doctrine
==========================================================

.. contents:: Contents
   :local:
   :depth: 2


.. Machine header — the ``nexus-meta`` schema for this page (PROVISIONAL).
.. Seeded at campaign-1 CS1 (2026-08-20) as ``field_algebra``'s sibling:
.. that page owns the ELEMENT algebra, this one owns the SPACES those
.. elements live in. The schema is provisional pending a full re-audit of
.. the corpus.

.. dropdown:: Machine header — ``nexus-meta`` schema (PROVISIONAL)
   :color: muted

   .. code-block:: yaml

      module: numerics
      concept: function_spaces
      role: "the space layer — a function space as the ordered product of its AXES (label, index shape, and one stored object, an index set with a form, from which the kind, the support, the atoms and the coefficient layout are read; nothing records what minted it), one identity key per space, the counting-measure theorem on the energy axis, and the collapse doctrine that decides which axes survive a degeneracy and why"
      depends_on: [field_algebra, frame]
      related: [manifolds, discrete_measures, operator_algebra, operator_adjoint]
      status: "seeded at campaign-1 CS1 (the Energy axis); the generator slot landed at CS5 (2026-08-29); the densifying half of the `*` product retired at CS4c step 6 item 6.2a (2026-09-07); the metric became a DERIVED object over the axes, with a dense form positioned on it as an overlay, at item 6.2c-i (2026-09-08); the Harmonic and Legendre axis subclasses landed at item 6.2c-ii (2026-09-08), so both moment heads are axis-built; the spatial-moment tail became the discretization scheme's own MODAL moment axis at item 6.2c-iii (2026-09-08), so every space that carries a tail is axis-built too; the Spatial / Quadrature subclasses stay CS2 and unscheduled; the axis gained its unit, and the marginal over a MODAL head became an integral, at S1 of the numerics untangling (2026-10-19); at S7 (2026-10-22) the generator slot became the Origin closed sum, the axis content gained support, atoms and layout, a space's identity became one key, the two head classes and the two family axis subclasses retired onto one generic coefficient axis carrying the basis's layout, and every basis's coefficient space became axis-built (FunctionSpace.of_basis); at the moment-basis carve (2026-10-25) the spatial-moment axis became the FromBasis head of the scheme's cell basis (the interval Legendre basis and its tensor product); at unit N12 of wave 1 of the ontology chart (2026-12-14, in development) the axis stored one object, an index set with a form, and the Origin sum, its five arms and the converting spellings retired"


This page develops the **space layer**: what a discrete function space
*is*, what it is made of, and what happens to it when a physical
degeneracy collapses one of its factors. It is the companion to
:doc:`/theory/foundations/field_algebra`, which types the **elements**
(a flux is a point of the positive cone :math:`K \subset V`); this page
types :math:`V` itself.

The organizing claim is one sentence: **a function space is the ordered
product of its axes, and an axis is identified by what fixes its
factor's space — its label, its index shape, its factor measure, its
kind (with the coordinates of the constant function, its unit), the
manifold its coordinates live on, the atoms a nodal factor samples and
the coefficient layout of a basis's factor — all of it read off the
axis's ORIGIN, the object that minted it, which the identity
deliberately EXCLUDES.** Everything else on this page follows from taking that
seriously: why the energy metric is the identity as a *theorem* rather
than a default, why the homogeneous solver's spatial factor survives its
own collapse while the angular factor of a scalar space does not, why an
axis can hand a consumer back the direction cosines it forgot, and why
"two copies of :math:`\mathbb{R}^n` with different inner products are
the same space" is a claim this corpus has **overturned**.

.. warning::

   **An axis is its stored object, and nothing records what minted it.**
   The axis's content is typed per subclass (an
   :class:`~orpheus.numerics.axis.EnergyAxis` is not a generic
   :class:`~orpheus.numerics.axis.Axis`) and is the content of the one
   index set with a form that the axis stores: the kind, the support, the
   atoms and the layout are read from it. The five mints
   (``of_measure``, ``of_quadrature``, ``of_basis``, ``of_frame``,
   ``on_finite_set``) build that stored object and leave no trace of
   themselves on the axis (:ref:`spaces-axis-origin`).

.. note::

   **Three unrelated things in this corpus are called an "axis". Keep
   them apart.**

   - A **space-factor axis** (:class:`~orpheus.numerics.axis.Axis`,
     :class:`~orpheus.numerics.axis.EnergyAxis`) — *this page's*
     subject. One tensor factor of a function space; it carries a
     measure, a kind, and, for a factor sampled from a measure, the
     atoms and the manifold they lie on. The rank-1 spatial factor stores
     the carrier's volume measure, so its atoms are the cell
     centres: the cell positions are part of the space (since S7,
     ruling 71), while the mesh's edges, faces and coordinate system are
     not (:ref:`spaces-axis-origin`).
   - A **geometric axis** (``Axis1D`` / ``AxisMesh`` /
     ``RadialAxisMesh`` in :mod:`orpheus.mesh.axis`) — one
     coordinate DIRECTION of a structured mesh, carrying edges, face
     labels and a coordinate system. The name is a known misnomer
     (it declares per-axis geometry and creates no mesh); the rename is
     tracked as issue **#393**, and the two vocabularies are being kept
     deliberately distinct in the meantime. Where both are in play the
     code spells the space-factor one out: ``from orpheus.numerics.axis
     import Axis as SpaceFactorAxis``
     (:mod:`orpheus.transport.mesh.material_mesh`).
   - A **symmetry axis** — the invariant line of a rotation or mirror,
     as used throughout :doc:`/theory/foundations/discrete_measures`
     and the quadrature machinery.

   ⚠ The first two collide on an attribute NAME, on one object. `[M]`
   for a carrier ``mm``, ``mm.axes`` is the GEOMETRIC tuple
   (``(AxisMesh,)`` — the mesh's coordinate directions) while
   ``mm.bulk_space.axes`` is the SPACE-FACTOR tuple
   (``(EnergyAxis, Axis)``). They are different attributes of different
   objects that happen to share a spelling; neither is derived from the
   other.

.. note::

   **Two symbols on this page look alike.** :math:`V` (italic) is the
   **function space** — the object this page is about — and
   :math:`V_{\rm cell}` is a **cell volume**, a weight on the spatial
   axis. They meet constantly here (the whole point of clause 1 is that
   a spatial factor's weight is what distinguishes two spaces), so the
   volume is always written out in full. This follows
   :doc:`/theory/foundations/field_algebra`, which draws the same
   distinction for the same reason.

.. admonition:: Key Facts (the space layer)
   :class: tip

   - **A function space is a closed sum of two arms, and the dual is a verb
     of each.** ``FunctionSpace`` is abstract
     and has exactly two ``@final`` arms:
     :class:`~orpheus.numerics.space.TensorSpace`, the tensor product of
     labelled factors, and
     :class:`~orpheus.numerics.direct_sum.DirectSumSpace`, the direct sum of
     labelled summands (``summand_labels``). A class defined as a third arm
     is refused when it is defined (``TypeError``, naming
     ``FUNCTION_SPACE_ARMS``), and code that branches on the arm reads the
     closed sum ``SpaceArms = TensorSpace | DirectSumSpace``
     (``tests/gates/numerics/w1/test_closed_on_two_arms.py``). The dual is
     ``V.dual()`` on each arm and no class: a tensor space flips the
     variance of every factor, a direct sum is the sum of its summands'
     duals, ``V.dual() is V.dual()``, ``V.dual().dual() is V`` and
     ``V.dual() != V`` (:ref:`spaces-dual-space`). A factor's variance is
     itself a closed sum, ``VarianceArms = Variance | FormlessVariance``
     (:ref:`spaces-tensor-of-factors`).
   - **A space IS its ordered tuple of factors.** Each factor is an axis, a
     variance and a subquotient. Shape is the concatenation of the axes'
     shapes; the metric is the Kronecker product of the factors' forms,
     stored PER FACTOR and never densified
     (:eq:`spaces-axis-product`;
     :meth:`TensorSpace.of_axes
     <orpheus.numerics.space.TensorSpace.of_axes>`, which takes
     :class:`~orpheus.numerics.factor.Factor` s, so every call states its
     variances).
   - ⚠ **…and a space is NOT a domain.** There are three levels — the
     manifold :math:`M`, the fields on it :math:`L^2(M)`, and the
     coefficients :math:`\mathbb{R}^K` — and a
     :class:`~orpheus.numerics.space.FunctionSpace` is the **second**.
     A basis function eats a *point* of :math:`M`, so this page's
     object can never be a basis's domain, and the frame's level-2
     arrow type-checking says nothing about the level-1 pairing (which
     is how :ref:`ERR-080 <manifold-err-080>` survived). Level 1 was a
     bare ``str`` until 2026-08-31 and now has its own type and its own
     page: :doc:`/theory/foundations/manifolds`.
   - **An axis is identified by its content** *(label, shape, restriction,
     form, kind, support, nodes, layout)*, plus the fibration of a rule that
     declares one; the kind, the support, the atoms, the layout and the form
     are read off the one stored index set with its form, never passed
     (:ref:`spaces-axis-identity`).
     The form is the closed sum ``DiagonalMetric | DenseMetric | NoForm``; an
     axis on a finite set (``Axis.on_finite_set``) carries the counting form
     unless one is given, and a
     ``form=`` or ``weights=`` keyword is a ``TypeError`` on every arm that does not take one, so a form
     that disagrees with the measure the axis stores is unspellable. An axis
     has no "unbound" state, and no space has a weights slot whose emptiness
     could be read as Euclidean (the metric fact below).
   - **The metric is an OBJECT, and a space stores none of its own.** A
     tensor space reads its pairing off the forms of its factors (the
     Kronecker product, one entry of the typed
     :class:`~orpheus.numerics.metric.HilbertMetric` family per slot,
     applied one slot at a time and never materialised), and a direct sum
     reads the block-diagonal metric of its summands, each through the
     summand's own verb. Neither arm has a field to read:
     ``inner_product_weights`` and ``metric`` raise ``AttributeError`` on a
     tensor space, on a direct sum and on both of their duals, so there is
     no empty slot to be mistaken for Euclidean (gate
     ``tests/gates/numerics/w1/test_base_and_legacy_fields_refuse.py``).
     Read a space's pairing through
     :meth:`~orpheus.numerics.space.FunctionSpace.inner_product`
     (:ref:`spaces-metric-object`).
   - **The full-field question has one home.** Whether a space is the full
     field, a direct sum whose summand labels are exactly
     ``(bulk, trace)``, is answered by
     :func:`~orpheus.numerics.direct_sum.is_full_field`, from the arm and
     the labels alone and never by arity or by the summands' own types.
     :func:`~orpheus.numerics.direct_sum.bulk_and_trace` is the one door that
     reads the two summands, and it refuses, once, a full field whose bulk
     is not a tensor space, so the interior of a full field is a
     :class:`~orpheus.numerics.space.TensorSpace` by type; a plain scalar end
     of an energy binding is refused by arm, not by a flag
     (``tests/gates/numerics/w1/test_doors_answer_for_both_arms.py``).

   - **An axis stores ONE object, an index set with a form, and a quadrature
     IS a discrete measure.** ``Axis.formed`` is a ``FormedIndexSet``: the
     index set is the closed sum ``Points | Coefficients`` and the form is the
     existing ``DiagonalMetric | DenseMetric | NoForm``; points under a
     diagonal form are a ``DiscreteMeasure``. The mint of a measure or a rule
     stores that object itself (:eq:`spaces-axis-generator-section`), so a
     consumer holding the SPACE recovers ``mu_x`` / ``eta`` / ``mu_z`` /
     ``level_indices`` from ``axis.formed`` without being handed the
     quadrature separately, and one refusal,
     :func:`~orpheus.numerics.axis.quadrature_refusal`, names the axis, the
     asker and the class of the stored object when it is not a rule
     (:ref:`spaces-axis-origin`).
   - ⛔ **Nothing is excluded from identity, because nothing but content is
     stored — a RULING.** *Two axes with the same content are the same axis*:
     the identity is the digest of the eight content parts
     (plus the fibration a rule declares), all read from the stored object; the
     slot that once recorded what minted an axis, declared ``field(compare=False)``
     (the content encoder's one spelling of "not content",
     :ref:`content-identity`), is retired. ``Axis.of_quadrature(q)`` and
     ``Axis.of_measure(q, "angular")`` are one axis
     (:ref:`spaces-generator-identity-exclusion`).
   - **The two one-line discriminators of the collapse doctrine.**
     *(i)* **Can the admissible fields be integrated over the collapsed
     domain?** — symmetry-forced constancy on infinite-measure orbits
     means no, so the collapse must NORMALIZE. *(ii)* **Is the
     surviving convention consulted INSIDE the family, or only at
     re-embedding?** — inside ⟹ the axis persists; only at re-embedding
     ⟹ the convention lives on the arrow and the axis DROPS.
   - **A collapse that DROPS an axis is realized by typed arrows built
     from the axis's unit, never by one verb.**
     :meth:`AxisRetractionOperator.of(space, label)
     <orpheus.numerics.axis_marginal.AxisRetractionOperator.of>` is fibre
     integration :math:`R = m^{\mathsf T}\otimes\mathrm{id}`, with the
     covector :math:`m`, the coordinates of the constant function :math:`1`
     in the chart opposite to the slot's (:math:`m = G_k u` where the slot
     is in the chart the axis's unit :attr:`Axis.unit
     <orpheus.numerics.axis.Axis.unit>` is written in,
     :ref:`spaces-axis-unit-chart`), so a ``MODAL`` head marginalises
     to the integral of the function it represents;
     :meth:`AxisSectionOperator.of(space, label)
     <orpheus.numerics.axis_marginal.AxisSectionOperator.of>` is its right
     inverse :math:`E = (u_s/\langle m,u_s\rangle)\otimes\mathrm{id}`
     (:math:`u_s` the constant in the slot's own chart) with
     :math:`R\circ E = \mathrm{id}`, and ``R.H`` is the pullback
     :math:`\pi^{*} = u\otimes\mathrm{id}`. The adjoint and the section
     differ by exactly the axis's mass (:math:`R^\dagger = \langle
     m,u\rangle\,E`), and they carry different TYPES so that scalar
     cannot be dropped at a call site. All three are minted at one site
     and memoized on the space (:ref:`spaces-collapse-pair`).
   - **EnergyGrid is a 1-D mesh in energy** — groups are its cells,
     group boundaries are its faces, and condensation is the
     mesh-overlap map
     (:meth:`EnergyGrid.overlap_to
     <orpheus.data.energy_grid.EnergyGrid.overlap_to>`). The one-group
     member is the one-CELL energy mesh; it keeps its edges because they
     define :math:`\bar\sigma`.
   - **The quotient point records the DENSITY CONVENTION.** The
     homogeneous solver's spatial factor is not absent and not
     measureless: it is a one-point axis whose unit weight *is* the
     normalized "per unit volume" convention, and the pairing consumes
     it. A genuine one-cell mesh is a **different** space, with
     :math:`V_{\rm cell} \neq 1` by its measure and with
     :math:`V_{\rm cell} = 1` by its atom: the mesh's spatial axis keeps
     its cell centre on :math:`\mathbb{R}`, the counting point has none.
     The two are isometric and unequal, and the collapse
     :math:`\mathbb{R} \to \{*\}` is a map, a pushforward, never an
     equality (ruling 85, :ref:`spaces-axis-identity`).
   - **The energy metric is the identity as a THEOREM.** Multigroup
     flux components are group INTEGRALS (covariant, extensive) and
     cross sections are flux-weighted group AVERAGES (contravariant,
     intensive), so :math:`\int\sigma\varphi\,\mathrm{d}E =
     \sum_g \sigma_g\varphi_g` exactly and no group widths appear
     (:eq:`energy-condensation-counting-measure`). Consequence:
     :math:`V \cong V^*` isometrically along energy and the adjoint
     there is the plain transpose. A weighted
     :class:`~orpheus.numerics.axis.EnergyAxis` is REFUSED at
     construction.
   - **NODAL vs MODAL is the coordinate-cone question.** A nodal factor
     has one (components are cell/point values); a modal factor does not
     (components are expansion coefficients). ``has_coordinate_cone`` is
     two-valued — ``True`` / ``False``, and on a direct sum the conjunction
     over its summands —
     and :meth:`Field.cone_violations
     <orpheus.numerics.field.Field.cone_violations>` consults it,
     REFUSING on ``False`` rather than manufacturing violations out of a
     basis choice.
   - **A space's identity is ONE key**,
     :meth:`FunctionSpace.identity_key()
     <orpheus.numerics.space.FunctionSpace.identity_key>`, and ``==`` and
     ``hash`` derive from it in the base class only (S7, #631). An
     axis-built space is its axes plus the content of every dense form
     positioned over them (the matrix; its inverse face is derived, not
     compared); a direct sum is its labelled summands' keys, so a full-field
     composite, a coupled system and the dual of either are their members'
     keys, tagged; and a dual tensor space is its factors with every
     variance flipped. So **metric differences, atom
     differences and domain differences all imply space differences**,
     and an axis-built space is never equal to a hand-named one wearing
     its label. `[M]` 2026-10-22, the six collisions #631 and its review
     measured each separate now: among 15 shipped rules on :math:`S^2`,
     0 of 105 measure-space pairs compare equal, where 21 did
     (:ref:`spaces-identity-key`).
   - **Membership is a parse at the verb's domain, with two legs, on
     every run** (``-O`` included). The identity leg is the space's: a
     typed member (a :class:`~orpheus.numerics.field.Field`, a
     :class:`~orpheus.numerics.space.Covector`) is compared with the space
     by content identity. The shape leg is a primitive below every
     numerics concept (:mod:`orpheus.numerics.coordinate_space`), so a
     measure, a metric block and a basis, which own a domain shape and
     cannot name a space, parse with it too; a bare array answers the
     shape leg only. It has two verbs, one per extension the mathematics
     admits: the exact parse for scalar verbs (a batch has no inner
     product) and for an engine minted with its full domain shape, and the
     leading parse for an action :math:`A\otimes I_P`; the tensor action
     on labelled axes is placed by label when the operator is built
     (``positions_spanned_by``), and a pairing over a payload is posed on
     the explicit tensor product ``V * P``. A refusal is a ``ValueError``
     (:ref:`spaces-membership`).

.. _spaces-the-axis:

The axis: its slots, and what each one decides
==============================================

An **axis** is one tensor factor of a function space — the value object
recording what fixes that factor's coordinate space: a label, a shape and ONE stored
index set with a form. It is the unit the composition
machinery reasons about: partitions, collapses, frames and (later)
:math:`\oplus`-lifts act **per axis**, never on an anonymous position of a
monolithic shape tuple. Four slots are passed (``label``, ``shape``,
``restriction`` and the stored object ``formed``), and six are read off the stored
object (``index_set``, ``form``, ``kind``, ``support``, ``nodes``,
``layout``); the unit is a property of the kind.

.. list-table:: The slots of :class:`~orpheus.numerics.axis.Axis`
   :header-rows: 1
   :widths: 14 30 56

   * - Slot
     - Type
     - What it decides
   * - ``label``
     - ``str``
     - The factor's role (``"angular"``, ``"spatial"``, ``"energy"``, a
       coefficient layout's own label such as ``"harmonic"``). Content: two
       factors that agree on everything else and play different roles are
       different axes.
   * - ``shape``
     - ``tuple[int, ...]``, rank :math:`\ge 0`
     - The factor's index set. Rank :math:`> 1` is admissible and
       deliberate: a spherical-harmonic head is :math:`(L+1, 2L+1)`, and
       a rank-:math:`d` spatial axis is a legal CS2 design choice. Rank
       0 is one point (the face-spatial factor of a 1-D face).
   * - ``formed``
     - ``FormedIndexSet``, keyword-only, no default
     - The ONE stored object: an index set (``Points`` or ``Coefficients``) with a
       form. Points under a diagonal form are a ``DiscreteMeasure``, and a
       ``Quadrature`` is one. Nothing records what minted it;
       :ref:`spaces-axis-origin` develops it.
   * - ``form``
     - ``DiagonalMetric | DenseMetric | NoForm``, the form of ``formed``
     - The **form** of the factor, read from the stored object and never passed. A
       ``DiagonalMetric`` is the factor measure the pairing consumes (the
       counting form is all ones); a ``DenseMetric`` is a Gram; ``NoForm``
       is the absence of a form. A raw partition head carries
       ``NoForm`` because a partition is measure-free until a frame binds a
       fine measure (ruling 88, :ref:`spaces-collapse-pair-frame`).
   * - ``kind``
     - ``BasisKind.NODAL`` or :class:`Modal(unit) <orpheus.numerics.axis.Modal>`,
       a closed sum; read from the stored index set
     - ``NODAL`` ⟹ the factor carries a **coordinate cone**; the modal
       arm ⟹ it does not, and it CARRIES the factor's unit. Not a
       constructor parameter: an ``Axis`` takes no ``kind`` beside its stored object.
   * - ``unit``
     - ``NDArray`` over exactly ``shape``, read-only; a property read from
       the kind (``kind.unit_over(shape)``)
     - The **coordinates of the constant function** :math:`1` in this
       factor's representation (ruling 37 and ruling 41 of the numerics
       untangling): all ones on a ``NODAL`` axis; on a modal axis the unit
       the ``Modal`` arm carries: :math:`e_0` on a continuum head, the
       moments :math:`\Phi^{\mathsf T} w` on a head a frame has dressed,
       :math:`e_0` on the LD spatial-moment axis (itself a continuum head
       since 2026-10-25, :ref:`spaces-cell-basis`), and a declared zero on
       the loss-kernel gauge's modes (rulings 86 and 87). The marginal over
       the axis integrates against the covector :math:`m`, the constant in the
       chart opposite to the slot's (:math:`m = G_k u` in a slot of the unit's
       own chart; :ref:`spaces-axis-unit`, :ref:`spaces-axis-unit-chart`).
   * - ``support``
     - a :class:`~orpheus.geometry.manifold.Manifold`, or ``None``; read
       from the stored index set
     - The manifold the factor's coordinates live on: a measure's support
       (:math:`S^2`, the orbit space :math:`S^2/O(2)_x`, a real line, or the finite
       support of a cell set, a counting set, the energy groups), a
       basis's domain. Content (ruling 71).
   * - ``nodes``
     - read-only ``NDArray`` or ``None``; read from the stored index set
     - The **atoms** a nodal factor samples (a quadrature's directions, a
       carrier's cell centres, or the derived ``arange(n)`` of a finite
       support). ``None`` on a coefficient axis. Content (ruling 71).
   * - ``layout``
     - a coefficient layout or ``None``; read from the stored index set
     - How a basis indexes its coefficients
       (:mod:`orpheus.numerics.coefficient_layout`): the rectangular
       :class:`~orpheus.numerics.coefficient_layout.HarmonicLayout`, the
       flat :class:`~orpheus.numerics.coefficient_layout.LegendreLayout`,
       the partition's :class:`~orpheus.numerics.coefficient_layout.CellLayout`
       (its edges are content), or a basis computed from data's
       :class:`~orpheus.numerics.coefficient_layout.ModeLayout`. ``None`` on
       a points axis. Content (ruling 81); an axis refuses a
       layout whose shape is not its own.
   * - identity
     - structural, **per subclass**
     - :math:`(\text{type}, \text{label}, \text{shape}, \text{restriction},
       \text{form}, \text{kind}, \text{support}, \text{nodes}, \text{layout})` plus the
       fibration a rule declares and each
       subclass's own fields (an ``EnergyAxis``'s edges), digested by the
       one content encoder. :ref:`spaces-axis-identity`
       states what each part decides and the collisions it removed.

.. _spaces-tensor-of-factors:

The tensor space of factors
---------------------------

A space is the ordered product :math:`V = F_1 \otimes \dots \otimes F_k` of its *factors*, and one
class, :class:`~orpheus.numerics.space.TensorSpace`, is that product for every number of slots and every mix of
variances. A :class:`~orpheus.numerics.factor.Factor` is an axis (the index set, its form and its origin), a *variance*
(whether the slot holds the values of a function or the weights of a measure, and whether it is read in the density chart
or the integrated chart) and a subquotient :math:`S/K`. The space's identity is its ordered factors, so the slot order,
every variance and every subquotient are part of it, and two spaces over equal axes whose variances differ in one slot are
two spaces. The constructor takes exactly the factors (and the keyword-only carrier below), so a stored shape or a second
metric cannot be passed: the shape and the readable name are derived from the factors. The labels of the slots are unique.

**The verbs.** ``of_axes(*factors)`` is the one composition, and ``of_measure``, ``of_basis`` and ``declared`` are one-factor
constructors that take the variance as an argument, so no construction leaves a variance to a default. ``a * b`` is the
concatenation of the slot lists, associative and not commutative. ``sub(*labels)`` is the sub-product on those labels in
slot order, and ``tail(k)``, ``without_axis(label)`` and the head read are calls of it. ``dual(on=L)`` flips the kind and
the chart of the slots in ``L`` and dualises their subquotients, ``riesz(on=L)`` flips the chart only, and they commute:
``dual(on=L).dual(on=M)`` is ``dual(on=L symmetric-difference M)``. ``riesz`` is refused, "riesz is not defined: ", on a
formless slot (an energy slot), whose form is ``NoForm``, because a change of chart needs a form to pass through.

**The Kronecker metric and its slot order.** The metric of the space is the Kronecker product of its factors' forms,
:math:`G = G_1 \otimes \dots \otimes G_k`, and it is applied one slot at a time in slot order, by ``flat_on(x, labels)``
(and its inverse faces, ``sharp_on``): the one body that spells the walk, of which ``apply_metric``,
``apply_inverse_metric``, ``flat`` and the pairing are calls (``integral`` is the tensor product of the factors'
covectors of integration, not a call of it: :ref:`spaces-axis-unit-chart`). The order is observable. Two applications of
diagonal factors in the two orders differ in the last bit on almost every draw (on the fixtures of the gate of the slot
order, 200 seeded draws, the reversed walk differs from the slot-order walk on 200 draws of the positive triple and on 196 of the
signed pair), so the stored bytes of the harness fix the order of the walk.
A formless slot is skipped by the walk and counts in the inner product, and a counting form is applied, as a product
with one. ``euclidean()`` and ``counting()`` are the two calls of one completion, ``completed(on=labels)``, which replaces
the forms of the slots in ``labels`` by the counting form.

**The form of a head.** A frame's moment head is a factor on an axis that a frame dressed: ``(MEASURE, INTEGRATED)``
over the subquotient whole modulo the kernel of the Gram. Its form on the integrated end is the inverse face of the Gram: on the
dense verdict the dense form with its face flipped, on the diagonal verdict the dual metric of the Gram's diagonal. The diagonal
verdict has no spelling of its own. Every diagonal factor, whatever minted its axis (a frame, a quadrature, a measure, a
given form), carries its diagonal form on the density end and the dual metric of that form on the integrated end, and the dual of
a diagonal head reads the two ends the other way round (equation :eq:`spaces-diagonal-ends`).

.. math::
   :label: spaces-diagonal-ends

   \bigl(G_{\mathrm{den}}\,x\bigr)_i = w_i\,x_i ,
   \qquad
   \bigl(G_{\mathrm{int}}\,x\bigr)_i = \begin{cases} x_i / w_i , & w_i \neq 0 ,\\ 0 , & w_i = 0 ,\end{cases}

A dead slot (:math:`w_i = 0`, a kernel direction of the Gram) is where the two ends differ in kind (equation :eq:`spaces-diagonal-ends-dead`):
the integrated end writes the literal ``+0.0``, the pseudo-inverse of a zero weight, and the density end is the plain product
:math:`0 \cdot x_i`, whose zero takes the sign of :math:`x_i`; the values agree with every other spelling and the sign of the zero is a byte
pattern that no physical answer reads.

.. math::
   :label: spaces-diagonal-ends-dead

   w_i = 0 \;\Longrightarrow\; \bigl(G_{\mathrm{int}}\,x\bigr)_i = +0 ,\qquad \bigl(G_{\mathrm{den}}\,x\bigr)_i = 0\cdot x_i = \pm 0 \;(\text{the sign of } x_i).

Why one spelling: until N10a (#756) the diagonal head alone applied its integrated end as :math:`(1/w)\,x`, with :math:`1/w` masked at
:math:`w > 0`, and its density end as the dual metric of that reciprocal; every other diagonal factor applied :math:`x / w`. The two differ
in the last bit (4378 of 20,000 random positive entries) and a single form should have a single arithmetic. The mask :math:`w > 0` protected
nothing the head can reach: a negative weight never reaches a diagonal head (a frame with a negative Gram diagonal takes the dense verdict
and ``basis_space`` refuses it, 12 of 12 cases of the gate ``test_a_negative_gram_diagonal_takes_the_dense_verdict_and_is_refused_by_the_kernel_door``),
and a zero weight gives zero under both spellings. What was tried and refused: keeping the head's :math:`(1/w)\,x` and moving every other
diagonal factor onto it (it re-inverts, so the dual would no longer be "the same arithmetic, read the other way", :ref:`spaces-dual-space`),
and shrinking ``Entry`` to ``Form`` (the dual metric is the integrated end of 771 of 2604 factors). Gotcha: ``0.0 == -0.0``, so an ``==`` or
``assert_array_equal`` cannot see the sign of a dead slot's zero; the gates compare bytes. Evidence: keff hex-identical and every flux array byte-identical on 27 of 27 solves of the harness (4 geometries, 1 to 3 groups, scattering order 0 and 1, and 3 diffusion fixtures), of which 6 (the box) reach the changed head form, so the other 21 say nothing about it;
12 of 336 harness arrays, 18 of 147 dual arrays and 14 of 1195 composite arrays move by at most 3.77e-16 relative, each held to a hand statement.

**The carrier boundary.** The class of a member follows from its space (issue #707): a member of :math:`V` is a
:class:`~orpheus.numerics.space.Member` and a member of :math:`V^*` is a :class:`~orpheus.numerics.space.Covector`, the data
side. A space holds that pair as a :class:`~orpheus.numerics.space.CarrierSpec`, a frozen pair of classes whose ``dual()``
swaps them, in a field that is not part of the space's identity. It is a declared scope boundary: two equal spaces that carry
different carriers mint different member classes, and the machinery that derives the class from the content is routed to W3.
The space's own verbs reach the boundary, not only a hand-passed carrier: a flip that lands on the space or on its all-slot dual
returns that memoised object (so ``V.dual(on=L).dual(on=M)`` with ``L`` and ``M`` partitioning the slots is not ``V.dual()`` by identity
when it passes through a partial dual, and is equal to it), a genuinely partial dual carries the default pair whichever route reached
it, and partial duals composed to the all-slot dual therefore mint a :class:`~orpheus.numerics.space.Member` where ``V.dual()`` mints a
:class:`~orpheus.numerics.space.Covector`. There are two producers of the defect: partial duals composed to the all-slot dual
(``V.dual(on=[a]).dual(on=[b, c])`` carries the default pair and equals ``V.dual()``), and the dual of an equal copy of the dual
(that copy is equal to ``V.dual()``, its dual is equal to ``V``, and it mints a :class:`~orpheus.numerics.space.Covector` where ``V``
mints a :class:`~orpheus.numerics.space.Member`). Measured on a three-slot space with one formless slot (the energy slot of the test
triple, :math:`2^3 \times 2^3` pairs :math:`(L, M)` of subsets of the slots): law L4, ``V.dual(on=L).dual(on=M) == V.dual(on=L ^ M)``,
holds on 64 of 64 pairs, and on 12 of those 64 the two equal spaces mint different member classes (``[M]`` 2026-11-25, the two sides
compared on the member class of a constant column). A product of two spaces whose carriers disagree (a dual times a primal, a mixed
tensor) is legitimate, so the product does not raise: it takes the default carrier and mints :class:`~orpheus.numerics.space.Member`
(4 of 1143 products in the numerics, transport, ``sn/primitives``, homogeneous and ``cross_method/w1`` gates disagree, all in
``tests/gates/numerics/test_dual_metric.py``; the row ``test_a_mixed_product_takes_the_default_carrier`` of
``tests/gates/numerics/w1/test_base_and_legacy_fields_refuse.py`` pins it). No production site passes a carrier or takes a partial dual (``git grep`` of
``.dual(on=`` and ``.riesz(`` outside ``space.py`` and ``factor.py`` reads 0 sites), so the defect is latent. The witness is a strict
expected failure in ``tests/gates/numerics/w1/test_n04_review_repairs.py``, which W3 turns into a pass.

**What was tried and refused.** A flag on the space that records "this space is a dual" decides the member class by a stored
tag outside the content, and ``replace(space, flag=None)`` then type-checks and changes the class; the carrier pair is the
declared boundary that replaces it. Treating every ``TensorSpace.member`` as a plain member contradicts the standing ruling on
#707 and reddens the tests that pin the class of a dual's member. A product of whole spaces, which carried two arms and a
name joined from its operands' names, is the class this one replaced.

Composition, and the metric that comes with it
----------------------------------------------

A space is the ordered product of its axes. Two things are determined by
that sentence alone, and both are what
:meth:`TensorSpace.of_axes
<orpheus.numerics.space.TensorSpace.of_axes>` implements:

.. math::
   :label: spaces-axis-product

   V \;=\; \bigotimes_{a} V_a,
   \qquad
   \mathrm{shape}(V) \;=\; \mathrm{shape}(V_1) \frown \cdots \frown
   \mathrm{shape}(V_n),
   \qquad
   G_V \;=\; \bigotimes_{a} G_a,
   \quad
   G_a = \operatorname{diag}(w_a) \ \text{ or } \ I,

.. (vv-status rationale) Structural/representational identity: it STATES
   what ``TensorSpace.of_axes`` constructs (shape = concatenation of
   the factors' shapes; metric = tensor product of the per-axis factor
   measures, applied factor-by-factor and never materialized). Not a
   solver claim — no flux, no eigenvalue, no discretization error. The
   verifiable content is the CS1 foundation battery
   (``tests/gates/numerics/test_space_of_axes.py``: shape concatenation, the
   per-axis metric against an independently-built dense reference, the
   no-densification proof, and the derived name's determinism across
   processes) plus ``tests/gates/numerics/test_axis.py`` for the factor laws.
.. vv-status: spaces-axis-product documented

where :math:`\frown` is tuple concatenation and :math:`w_a` is axis
:math:`a`'s weight array. The second half is the operational content:
the measure lives **per axis**, so composing two 2000-point weighted
axes stores :math:`2 \times 2000` weights and never the
:math:`4{,}000{,}000`-entry outer product. The metric is *applied*
factor by factor — each axis's weights broadcast into their own slot of
the element, with leading and trailing ones for the neighbouring
factors — so an interior weighted axis works exactly like a leading one.
That is a position the legacy prefix-broadcast convention could not
reach.

The transport phase spaces are instances of this product, and each is
spelled once, as a raw function of its ingredients in
:mod:`orpheus.transport.phase_spaces` (layer DAG Phase 4, 2026-11-01): the
angular bulk :math:`V_\Omega \otimes V_E \otimes V_r` is
:func:`~orpheus.transport.phase_spaces.angular_bulk_space` (the quadrature's
ordinate axis prepended to the material mesh's own scalar-bulk axes, so the
scalar bulk is that space minus axis 0); the trial space appends the scheme's
modal moment axis through
:meth:`~orpheus.transport.spatial.scheme.DiscretizationSchemeBase.trial_space`;
the two boundary traces, direct sums over faces of tensor spaces (:ref:`bc-trace-direct-sum`), are
:func:`~orpheus.transport.phase_spaces.angular_trace_space` and
:func:`~orpheus.transport.phase_spaces.scalar_trace_space`, built over the one
traced-face list :func:`~orpheus.transport.phase_spaces.trace_faces`, whose shapes are
:func:`~orpheus.mesh.axis.trace_face_shapes`. A problem's
cached property is a specialised mint of the constructor, one call with the
problem's own ingredients; the full table, and where the rule's pin is, is
:ref:`indexing-carrier-cached-mints`.

.. note::

   **One product, one type.** ``V * W`` (the ``*`` dunder) is the product
   :class:`~orpheus.numerics.space.TensorSpace` over the concatenated factor lists: it takes
   :class:`~orpheus.numerics.factor.Factor` s, never whole spaces, and builds no weight array. The
   pre-axis product of whole spaces, which derived its name by joining theirs and carried two arms (a
   densifying one, retired 2026-09-07, and a factored one), retired with the class that carried it at unit N04
   of wave W1; :ref:`spaces-tensor-of-factors` states the one that replaced it.

Canonical storage: one measure, one spelling, one identity
-----------------------------------------------------------

Because the form is part of the identity, two spellings of the *same*
form would be two identities of the same space — the exact twin the
axis layer exists to prevent. Three construction rules close it, and each is
enforced where the form is built or read
(:meth:`Axis.__post_init__ <orpheus.numerics.axis.Axis>` and
:class:`~orpheus.numerics.metric.DiagonalMetric`):

#. **The counting form has ONE spelling.** It is
   :meth:`DiagonalMetric.counting <orpheus.numerics.metric.DiagonalMetric.counting>`
   (all-ones weights over the shape), the form ``Axis.on_finite_set`` carries when it is given none, and two axes with the counting form compare equal and hash equal by
   digest, however it was spelled.
#. **Weights are canonicalized as** ``w + 0.0`` **and stored
   read-only, in** :class:`~orpheus.numerics.metric.DiagonalMetric`.
   :math:`-0.0` and :math:`+0.0` are one weight and must be one byte
   pattern — the identity digest reads the weights' bytes, so an
   un-normalized :math:`-0.0` would mint a second name for one form. The
   addition also forces a fresh allocation, so mutating the caller's array
   can never move an axis's hash after it has been used as a dictionary key.
#. **Non-finite weights are REFUSED.** A factor form has finite
   weights.

There is deliberately **no non-negativity guard** on the axis. CS2's quadrature axes
legally carry signed weights (the Lebedev rules of orders 13, 25 and 27
carry negative weights and are real, shipped objects: 3 of the 489 rules
the factories build across their supported orders, `[M]` 2026-11-24), and the axis is the wrong layer to
outlaw them. `[M]` ``Axis("x", (2,),
formed=...)`` over points with ``DiagonalMetric([-1.0, 2.0])`` (``Axis.on_finite_set("x", (2,), DiagonalMetric([-1.0, 2.0]))``) constructs, and its form reads the signature
``(1, 0, 1)`` exactly. :class:`~orpheus.numerics.metric.DiagonalMetric` admits signed weights and reads its signature; a factor on it is built where the induced form is invertible (a negative weight is admitted); of the 5 verbs that need positivity, 3 refuse a signed form (``norm`` on a space, the weighted orthonormalisation and the frame's formal door) (the list of the verbs, with the ones that do not refuse, is in :ref:`the paragraph on signed diagonal weights <spaces-signed-weights>`; the door refuses an under-resolved Gram).

.. _spaces-axis-identity:

An axis is identified by what fixes its space (ruling 71)
---------------------------------------------------------

Equality and hashing read the structural content, never object identity
and never a subset of the fields: the digest of *(type, label, shape,
restriction, form, kind, support, nodes, layout)* plus the fibration of a rule that declares one
(:ref:`spaces-generator-why-quadrature`) and each subclass's own fields,
through the one content encoder
(:class:`~orpheus.values.content.ContentIdentity`). Each part is there
because some pair of factors differs in it and nothing else, and each such
pair is two spaces:

- a **nodal** axis is fixed by its support, its atoms, its measure and its
  label. Atoms alone do not suffice: `[M]` the same Gauss–Legendre
  :math:`\mu`-rule about two poles, ``gauss_legendre_on_polar_orbit(8,
  "x")`` and ``(8, "z")``, has bit-equal nodes and weights and lies on two
  orbit spaces, :math:`S^2/O(2)_x` and :math:`S^2/O(2)_z`, and only the
  support separates the two axes;
- a **modal** (coefficient) axis is fixed by its domain, its layout, its
  kind with its unit, its measure and its label. The domain separates the
  real harmonics on :math:`S^2` from their mirror-even restriction on
  :math:`S^2/\sigma_y`, which share the rectangular layout and the
  continuum Gram, and the Legendre heads about two axes, which share the
  flat layout;
- a **partition** head is fixed by its cell edges, carried by its
  :class:`~orpheus.numerics.coefficient_layout.CellLayout`. Its masses are
  not enough: edges :math:`[0,1,2]` and :math:`[1,2,3]` have equal widths,
  equal masses and one support, and are two coefficient spaces because the
  cells are the partition's atoms (the main agent's ruling of 2026-10-21,
  an instance of ruling 71);
- an :class:`~orpheus.numerics.axis.EnergyAxis` never equals a generic
  :class:`~orpheus.numerics.axis.Axis` carrying the same field tuple (the
  class is a part), and ``EnergyAxis.synthetic(2)`` never equals
  ``EnergyAxis.of_edges(edges_2g)``: same index set, no partition data, a
  different axis.

**Nothing that minted the axis is a part, because nothing is stored** (:ref:`spaces-generator-identity-exclusion`):
``Axis.of_quadrature(q)`` and ``Axis.of_measure(q, "angular")`` are
one axis, and two content-equal rule instances mint one axis.

**A unit cell and the quotient point are distinct spaces; collapse is a
map** (ruling 85, the user, 2026-10-21). The homogeneous pose's spatial
factor is a one-point counting axis on a finite set with no atom of its own (the derived node ``0``); a one-cell
mesh of unit width is a measure axis whose atom is its cell centre
on :math:`\mathbb{R}`. `[M]` 2026-10-22, re-read at unit N12 of wave 1 of the ontology chart
(``Axis.on_finite_set("spatial", (1,))`` against ``Axis.of_measure`` of a one-atom
measure at :math:`0.5` with weight :math:`1`): both carry the counting
form (``DiagonalMetric.counting((1,))``, one spelling by digest), and they
compare unequal, through the support and the atom. They are isometric, and the collapse
:math:`\mathbb{R} \to \{*\}` that relates them is a pushforward, an
operator, never an identity of spaces (:ref:`spaces-collapse-doctrine`).
The bridge gate that compares the two asserts exactly that: they share
their arms (one energy axis, one counting measure) and differ by the atom
(``tests/gates/homogeneous/test_operator_spaces.py``
``::test_minted_space_and_a_unit_cell_carriers_bulk_space_share_their_arms``).

.. _spaces-identity-key:

A space's identity is one key (#631)
------------------------------------

:meth:`FunctionSpace.identity_key()
<orpheus.numerics.space.FunctionSpace.identity_key>` is the one
definition of what a space is, and ``==`` and ``hash`` derive from it in
the base class only (S7, finding F7 of the S6a review); no member of the
family re-states equality. The key is a tagged tuple per kind of space:

.. list-table:: The identity key
   :header-rows: 1
   :widths: 30 70

   * - space
     - key
   * - tensor space (a product of factors, of one slot or of several)
     - ``("tensor", factors)``: the ordered factors, each by content (its axis, its variance and its subquotient). A dense form's
       content is its matrix and its stated face, and the form it carries is the axis's own, so no second form is listed beside the axes.
   * - :class:`~orpheus.numerics.direct_sum.DirectSumSpace`
     - ``("dsum", ((label, summand key), …))``: the ordered labelled summands; the labels and their order are identity.

The members of a composite are required fields: a direct sum with no summand (refused, ``ValueError``) and a tensor product
without its factors cannot be constructed.

The table has no row for a dual and none for a named space, because neither is a kind of space. A dual is a tensor space whose factors
carry the flipped variances, or a direct sum of duals, so covariance is identity through the factors' variances and the summands' keys
(ruling 75), and a dual never equals a primal. The retired axes-less leaf was a third row: ``("named", class, name, shape, weights, metric)``,
the last two the content digests of its diagonal weights and its metric object, the class keeping a hand-built space from passing for
a factory leaf. Until 2026-10-30 its key was ``("named", class, name, shape)``, and ``(name, shape)`` until S7 (2026-10-22), on the premise that the
factory-built leaves fold their content into a digest name; the two digests joined it on 2026-10-30, after the U1 qa review (its finding
F2) measured that two ``AngularFaceTraceSpace`` tiers (a class deleted since) with different weights compared equal and a member of one was
admitted by the other (:ref:`spaces-membership`). The leaf and its key retired with the class at N07, and no space has a metric outside
its factors or summands, so the identity of every space carries its metric.

**The collisions the key removes.** Issue #631 measured four pairs of
spaces that compared equal while being different spaces; the design added a
fifth and the S6a review a sixth. Each separates now, beside a control pair
that must stay equal:

.. list-table:: `[M]` before (``main`` at ``dd17f678``, the S7 census and design probes) and after (2026-10-22, this tree, ``archivist_probe.py`` beside the S7 gates)
   :header-rows: 1
   :widths: 30 30 14 26

   * - pair
     - why it is two spaces
     - before
     - after, and the gate
   * - 1. the measure spaces of two rules on :math:`S^2` with different
       weights
     - the weights are the metric
     - 21 of 105 pairs equal among 15 shipped rules, 20 of them with
       different weights
     - 0 of 105; ``test_axis_identity.py`` I1, I1b
   * - 2. ``level_symmetric(4)`` against ``product(2, 12)``: equal weights
       (all :math:`4\pi/24`), different directions
     - the atoms
     - equal axes
     - unequal; I2, and I2b for one rule about two poles
   * - 3. the real harmonics against their mirror-even restriction, at
       :math:`L = 1, 2, 3`
     - the domain
     - equal heads
     - unequal; ``test_heads_on_the_axis.py`` H1
   * - 4. indicator heads on edges :math:`[0,1,2]` and :math:`[0,0.5,2]`,
       raw and frame-dressed
     - the edges
     - equal, raw and dressed (dressed metrics :math:`[1, 1]` against
       :math:`[2, 0.667]`)
     - unequal; H2, and H2b for shifted edges of equal width
   * - 5. a dense-dressed head against the same axes with another Gram
     - the dense form
     - separated only by round-off in the unit's last bits, so two heads
       whose units came out bit-identical would compare equal whatever
       their metrics
     - unequal, by the overlay; I5, I5b, and I5c for one matrix with its
       inverse supplied against derived
   * - 6. ``of_pairs(a, b).dual()`` against ``of_pairs(a*, b*)``,
       hand-named ``a*``, ``b*``
     - covariance
     - equal, with equal hashes (the composite folded member NAMES)
     - unequal; I6

Two consequences of the key are worth stating. The measure space of a
frame over a quadrature IS the :math:`S_N` angular space over the same
rule (one :math:`L^2(\mu)`, not two): :meth:`TensorSpace.of_measure <orpheus.numerics.space.TensorSpace.of_measure>` mints it through
:meth:`Axis.of_measure <orpheus.numerics.axis.Axis.of_measure>` under the
measure's :attr:`~orpheus.numerics.measure.DiscreteMeasure.axis_label`
(its phase, ``"angular"`` for a rule on the sphere or an orbit space), and
`[M]` ``measure_space(angular_frame(level_symmetric(6), 2)) ==
of_axes(Axis.of_quadrature(level_symmetric(6)))`` (gate LB-ii). Before S7
the measure space was a bare ``FunctionSpace("L2[…]",
inner_product_weights=w)`` and never equal to the angular space. And no
production number moved: `[M]` the S7 no-move baseline (100 cases:
solves, operators, heads, frames, the honesty registry) differs in 0 of
100, with its axis-weight control reddening 68 (S7b commit ``ac6c6558``).

.. _spaces-identity-bridge:

The derived name — once the identity bridge, now the readable label
-------------------------------------------------------------------

⛔ **The bridge reading was retired on 2026-09-07** by the identity flip
(structural ``__eq__``, CS4c step 6). The section keeps its label and its
history, because the bridge is why the chartered doctrine was already
true for axis-built spaces between CS1 (2026-08-20) and the flip, and
because the name derivation it describes still ships — what changed is
what that derivation is FOR.

:meth:`of_axes <orpheus.numerics.space.TensorSpace.of_axes>` computes
the name deterministically and injectively from the axes' structural
content — a length-prefixed, type-tagged content digest, never Python's
``hash()``, so it is stable across processes. The digest is
:func:`~orpheus.values.content.name_digest` over the tuple of axes,
the first 8 bytes of the one content encoder's digest in hexadecimal
(:ref:`content-identity`).

**Until the flip that injectivity WAS the identity.** Space identity was
``(name, shape)`` for every space, so the only way an axis-built space
could carry *metric differences imply space differences* was to mint a
different NAME for every different axis tuple: different axes → different
names → different spaces, with no flag day. That is the bridge.

**The identity reads the axes directly.** A tensor space's identity
key is its factors (:ref:`spaces-identity-key`), so the
doctrine holds without passing through a string. The derived name
survives as two things: the readable LABEL a human reads in a traceback,
and what keeps ``repr`` and the space-content guard messages
content-distinguishing. It no longer carries any composite's identity: a
full-field or coupled composite is keyed by its members' keys, because a
member's name does not carry covariance (#631 pair 6, finding F7 of the
S6a review; until S7 :meth:`DirectSumSpace.of_pairs
<orpheus.numerics.direct_sum.DirectSumSpace.of_pairs>`'s
digest of its members' names was that identity).

The mechanism is visible in one construction. The homogeneous problem's
quotient point and a genuine one-cell mesh with :math:`V_{\rm cell} = 2`
have the same shape :math:`(2, 1)` and the same readable prefix, and are
**unequal** spaces:

.. code-block:: text

   quotient point (volumes = [1.0])  ->  energy(2,)*spatial(1,)#<digest A>
   one-cell mesh  (volumes = [2.0])  ->  energy(2,)*spatial(1,)#<digest B>
   before the flip:  digest A != digest B  ->  UNEQUAL  (via the names)
   after  the flip:  axes differ in measure bytes  ->  UNEQUAL  (directly)

`[M]` 2026-09-07 on the landed carve, building both spaces as
``FunctionSpace.of_axes(EnergyAxis.synthetic(2), Axis("spatial", (1,),
weights=w, kind=BasisKind.NODAL))`` with ``w = [1.0]`` and ``w = [2.0]``
(the all-ones measure canonicalizes to ``None``, so the two axes differ
in their measure bytes):

.. list-table:: What the flip changed, on one pair of mints
   :header-rows: 1
   :widths: 46 18 18 18

   * - comparison
     - before
     - after
     - reads
   * - the two mints above (different measures)
     - ``False``
     - ``False``
     - unchanged — the doctrine held through the bridge, and now holds
       directly
   * - two independent mints of the SAME axes
     - ``True``
     - ``True``
     - unchanged; the hashes agree too
   * - an axis-built space vs a hand-named
       :class:`~orpheus.numerics.space.FunctionSpace` carrying its exact
       ``name`` and ``shape``
     - ``True``
     - ``False``
     - **flipped** — a label is no longer a way to spell somebody
       else's space
   * - ``A * B`` (both factors axis-built) vs
       ``FunctionSpace.of_axes(*A.axes, *B.axes)``
     - ``False``
     - ``True``
     - **flipped** — Q-T4 realized: an axis product is not a different
       *kind* of space, and the two mints derive DIFFERENT names
       (``…#a ⊗ …#b`` against one concatenated digest) while carrying
       the same axes

The last two rows are the whole content of the flip. The third says the
derived name stopped being a *credential* — before, anything that could
spell the string was that space. The fourth says the name stopped being
the *identity* — two spellings of one axis tuple were two spaces, and are
now one. `[R]` the "before" column is derivable rather than re-run: the
pre-flip body is exactly ``self.name == other.name and self.shape ==
other.shape`` (``git show 823f97dd:orpheus/numerics/space.py``), so it is
decided by the names printed above.

.. note::

   **What was overturned.** Until this campaign the
   :class:`~orpheus.numerics.space.FunctionSpace` docstring taught that
   *two copies of* :math:`\mathbb{R}^n` *are "the same" space regardless
   of which inner product is installed*. That is false in the only sense
   the operator algebra cares about: the metric defines ``.H``, so two
   spaces differing only in metric are spaces where the same symbol
   denotes **different operators**, and composing across them must be
   refused rather than silently accepted. The docstring now carries both
   halves — the chartered doctrine and the current nominal realization —
   because stating only the target would lie forward and stating only
   the present would lie backward.

.. _spaces-nodal-modal:

NODAL and MODAL: which factors have a coordinate cone
------------------------------------------------------

:doc:`/theory/foundations/field_algebra` establishes that flux lives in
the positive cone :math:`K \subset V` and that cone membership is an
**element predicate**. The space layer supplies the missing half: *on
which spaces is that predicate even meaningful?*

- A **NODAL** factor has components that are point or cell VALUES (an
  indicator-like basis). Pointwise nonnegativity of the coefficients
  **is** nonnegativity of the function, so the coordinate cone
  :math:`K = \{x \ge 0\}` is the physical positive cone. The
  discrete-ordinates axis, the spatial cell axis and the energy group
  axis are all nodal.
- A **MODAL** factor has components that are expansion COEFFICIENTS. A
  positive function may have negative coefficients, so a per-component
  sign test answers a question about the *basis*, not about the
  function. The spherical-harmonic moment axis is modal.

This dichotomy is the ray-effect / negative-source dichotomy seen from
the algebra side: positivity is native to the quadrature axis,
rotational equivariance is native to the harmonic axis, and no angular
basis has both.

:attr:`FunctionSpace.has_coordinate_cone
<orpheus.numerics.space.FunctionSpace.has_coordinate_cone>` is
a ``bool`` on both arms, and the two answers are the point:

.. list-table::
   :header-rows: 1
   :widths: 14 30 56

   * - Value
     - When
     - What consumers do
   * - ``True``
     - ALL factors ``NODAL`` (on a direct sum, every summand answers
       ``True``)
     - Answer. The sign test is meaningful.
   * - ``False``
     - ANY factor ``MODAL`` (on a direct sum, any summand answers
       ``False``)
     - **Refuse**, with a typed error naming the space and the reason.
       Answering would manufacture violations out of a basis choice.

A third answer, ``None``, belonged to the retired axes-less leaf (a space
built from a name and a shape, which had no factors to ask). It said that
the question could not be answered structurally, and the consumer left
such a space on its pre-CS1 behaviour, because collapsing ``None`` into
``False`` would have fired the refusal on every space of that kind. N07
deleted the leaf: every space is axis-built, the property is typed
``bool`` on both arms, and the one consumer,
:meth:`Field.cone_violations <orpheus.numerics.field.Field.cone_violations>`,
branches on ``False`` alone. `[M]` 2026-12-06, at the tip: ``True`` on a
diagonal tensor space and on a full-field-shaped direct sum of two such
spaces.

⛔ **This paragraph claimed** *"`[M]` the refusal has no production
witness yet, deliberately. The only axis mint in* ``orpheus/`` *today is*
``MaterialMesh.bulk_space``\ *, whose factors are both* ``NODAL``\ *…
The arm becomes production-reachable when CS2 mints the harmonic axis"*
**until 2026-09-07**, and both halves had gone false — not by item
6.2a, which touches no axis declaration, but by the CS4b axis migration
that preceded it and was never reconciled here.

`[M]` re-measured 2026-09-07, by AST over ``orpheus/**/*.py``:
:meth:`of_axes <orpheus.numerics.space.TensorSpace.of_axes>` has
**seven** production call sites, not one. And the ``False`` row now has
a production occupant: :attr:`SNProblem.angular_trial_space
<orpheus.sn.problem.SNProblem.angular_trial_space>` appends the
scheme-owned ``moment_axis`` (since layer DAG Phase 4 through the scheme's
own verb
:meth:`~orpheus.transport.spatial.scheme.DiscretizationSchemeBase.trial_space`) — declared modal (``Modal(e_0)``), because
a DG cell moment is an expansion coefficient — to an axis-built base
whenever the bound scheme is multi-moment, and `[M]`
``LinearDiscontinuous.is_multi_moment`` is ``True`` while
``DiamondDifference``'s is ``False``. So an LD carrier's trial space is
an axis-built space with a MODAL factor. ⚠ Scope: that measures the
*occupant*, not the *firing* — whether any consumer asks
``has_coordinate_cone`` of that space is a separate census this page
does not carry. The named test witness stands either way
(``tests/gates/numerics/test_field.py``, gates E1/E2 — the refusal and the
same values answered on an all-nodal space, the positive-and-negative
pair ``vv-principles`` anti-pattern #11 requires).

What survived intact is the CLOSURE ARGUMENT and its consequence for
the harmonic family. Since ``of_axes`` is the only ROOT producer of an
``axes`` record (``*`` and :meth:`dual
<orpheus.numerics.space.FunctionSpace.dual>` merely thread one through,
so both need an axis-built ancestor), and the angular head declares no
axes, every harmonic-moment space in the tree was still legacy on that
date (``axes is None``) and therefore took the ``None`` arm — `[M]`
2026-09-07 the moment product's metric is a
:class:`~orpheus.numerics.metric.FactoredMetric` while its ``axes`` is
``None``. Item **6.2a** did not move that: retiring the densifier
changed how a product carries its measure, not whether its factors
declare axes. Item **6.2c** does, by minting the harmonic axis (this
sentence said "CS2" until the 2026-09-07 ruling).


⛔ **The last reading above is dated 2026-09-07; since S7 every basis's
coefficient space is axis-built.** `[M]` 2026-10-22
(``archivist_probe.py``, :meth:`TensorSpace.of_basis <orpheus.numerics.space.TensorSpace.of_basis>` of each basis):
``SphericalHarmonicBasis(L=1)``, its mirror-even restriction and
``LegendreBasis(L=2, axis="x")`` each span one ``Modal`` head axis
(``has_coordinate_cone`` ``False``), and an ``IndicatorBasis`` on edges
:math:`[0, 1, 3]` spans one ``NODAL`` cell axis with no measure
(``has_coordinate_cone`` ``True``); the indicator head a frame dresses is
``Modal(masses)`` (unit :math:`[1, 2]`, cone ``False``; ruling 83). The
production moment product reads ``False`` too: `[M]` 2026-09-22
(``scratch/_definitions/round2/moment_space_probe.py``),
``SNProblem.moment_space(1)`` is a ``TensorSpace``
with axes (``MODAL``, ``NODAL``, ``NODAL``) and cone ``False`` on a slab,
a sphere and a 2-D Cartesian problem, where each problem's all-nodal
``bulk_space`` reads ``True`` as the control. The ``None`` arm then held
only the hand-built, axes-less spaces; it retired with them at N07.

.. _spaces-basis:

The basis: the synthesis side of a frame, and what its coefficients are
------------------------------------------------------------------------

A **basis** is a finite family of functions
:math:`\{\phi_k\}_{k=1}^{K}` on a manifold :math:`M`, carried together
with the operations that turn a coefficient vector into function values.
The manifold is what the functions **eat**
(:attr:`Basis.domain <orpheus.numerics.basis.base.Basis.domain>`: a
direction on :math:`S^2`, an orbit of a stabiliser, a point of a
partitioned spatial or energy domain, an index); the coefficients live
in :math:`\mathbb R^K`, the basis's **coefficient space**
(:meth:`TensorSpace.of_basis(basis, variance) <orpheus.numerics.space.TensorSpace.of_basis>`). Those
are two different levels of the three-level picture, the manifold and
the coefficients, with the fields on the manifold between them
(:ref:`manifold-three-levels`). This section is the corpus's one
definition of the word; the abstract class is
:class:`~orpheus.numerics.basis.base.Basis`.

**What a basis computes.** Its central operation is the **naked
synthesis**

.. math::

   S_0 : \mathbb R^{K} \to \mathbb R^{N},
   \qquad
   (S_0\,c)_n \;=\; \sum_{k=1}^{K} \phi_k(x_n)\, c_k ,

the expansion evaluated at sample points :math:`x_n`, with no weights
and no dual factor; frame theory calls it the synthesis operator,
:math:`T^{*}` in the convention ORPHEUS follows, where :math:`T` is the
analysis operator (:cite:`CasazzaLynch2016` §4.1; Christensen 2016,
*An Introduction to Frames and Riesz Bases*, 2nd ed., calls the same
operator :math:`T`; :ref:`frame-discrete-frame-definition`). A basis
tabulates :math:`\Phi_{nk} = \phi_k(x_n)` once
(:meth:`~orpheus.numerics.basis.base.Basis.evaluate`, the only method that
takes points) and every other operation contracts that cached table, so
the frame that holds the table never re-tabulates on the hot path. The
four weighted contractions are each :math:`S_0` or its transpose times
**one** diagonal family:

.. list-table:: The basis's contractions (``basis/base.py``'s module docstring is the source)
   :header-rows: 1
   :widths: 24 30 46

   * - Verb
     - Action
     - Which weight, and why
   * - ``analyze``
     - :math:`M f = S_0^{\mathsf T}(w \odot f)`
     - the **measure's** weights :math:`w_n`: analysis is the measured,
       test side
   * - ``analyze_transpose``
     - :math:`M^{\mathsf T} c = w \odot S_0 c`
     - the same :math:`w_n`; the representation transpose, NOT the
       Hilbert adjoint
   * - ``reconstruct``
     - :math:`R c = S_0(d \odot c)`
     - the basis's own **canonical-dual factor** :math:`d_k`
       (:math:`2\ell + 1` for the real spherical harmonics); no measure
   * - ``reconstruct_transpose``
     - :math:`R^{\mathsf T} f = d \odot S_0^{\mathsf T} f`
     - the same :math:`d_k`; measure-free, like ``reconstruct``

The table is the conceptual unity, and the code keeps each row as its
own fused contraction rather than ``weight ⊙ synthesize``: floating-point
non-associativity would move the factored form at the ULP level, and the
scattering kernel that consumes these rows is pinned at 0 ULP. The
discrete Gram
:math:`\sum_n w_n\,\phi_j(x_n)\,\phi_k(x_n)`
(:attr:`~orpheus.numerics.frame.FrameBase.discrete_gram`) is the matrix
of the **Gram operator** :math:`T T^{*}` on the :math:`K` coefficients,
read with the Euclidean coefficient metric in which :math:`T^{*}` is the
naked synthesis :math:`S_0`. It is not the frame operator
:math:`S = T^{*} T`, which acts on the :math:`N` sample values; the two
share their nonzero spectrum, so frame bounds read off either agree, but
they are different objects (:ref:`frame-discrete-frame-definition`). It
equals the continuum Gram when the
quadrature is exact to the basis's degree. It is the frame's
:eq:`frame-discrete-gram`, computed from the cached table; the basis
alone does not mint it, because it pairs the basis with a measure and
that pairing is the frame (the former ``Basis.mass_matrix`` was retired
onto it).

**The basis is choice-free; the frame makes the choice.** A basis knows
its functions and their normalization convention and nothing about which
points sample them. The :class:`~orpheus.numerics.measure.DiscreteMeasure`
supplies the nodes, the weights and therefore the domain's inner product;
a :class:`~orpheus.numerics.frame.FrameBase` binds a basis to a measure
and mints the two faces from the pair (:eq:`galerkin-pair`). The two
sides split as follows:

- the **basis is the synthesis (trial) side**: it owns the reconstruction
  :math:`R`, and the frame's codomain is its coefficient space;
- the **analysis side belongs to the frame**: the analysis face
  :math:`M` is minted from a test basis and the measure's weights. A
  :class:`~orpheus.numerics.frame.GalerkinFrame` binds the test basis to
  the trial basis (``test is trial``); a
  :class:`~orpheus.numerics.frame.PetrovGalerkinFrame` holds a separate
  test basis, and the shipped one,
  :class:`~orpheus.numerics.basis.weighted_indicator_basis.WeightedIndicatorBasis`
  (cell indicators times a nodal weight such as the region flux), builds
  only ``evaluate`` and ``analyze`` and refuses the other four verbs
  (``synthesize``, ``reconstruct``, ``reconstruct_transpose``,
  ``analyze_transpose``) by name: none has a consumer,
  and a Petrov–Galerkin reconstruction is trial-side.

The separation is why one basis can serve several frames: the same
basis bound to two different quadratures is two frames with two
different discrete Grams, because the Gram belongs to the pairing and
not to either half. It is also why a pairing can be wrong while each
half is right, and why the basis must answer what it eats: ERR-080 was
the full-sphere real harmonics evaluated at the ordinates of a 1-D rule,
whose :math:`\mu_y = \mu_z = 0` meant "no azimuthal information" and
were read as "azimuth zero", a pairing the level-2 spaces accepted and
only the level-1 manifolds refute (:ref:`manifold-three-levels`). The symmetry a
basis HAS is read off its domain, never stored
(:attr:`Basis.invariance_group
<orpheus.numerics.basis.base.Basis.invariance_group>`, ``@final``): a
function on a quotient :math:`M/H` is exactly an :math:`H`-invariant
function on :math:`M`.

**What the coefficient space carries.** A basis carries two values its
coefficient space is read from, with no space import on the basis side
(the concept order puts ``basis`` below ``axis``, so a basis cannot mint
its own axis; ruling 81): its **layout**
(:attr:`Basis.layout <orpheus.numerics.basis.base.Basis.layout>`, a value
from :mod:`orpheus.numerics.coefficient_layout`) and its **continuum Gram**
diagonal over that layout (:attr:`Basis.coefficient_weights
<orpheus.numerics.basis.base.Basis.coefficient_weights>`; for the real
harmonics :math:`g_C = \operatorname{diag}\bigl(4\pi/(2\ell+1)\bigr)`
spread over each degree's live columns, zero on the padding).
:meth:`TensorSpace.of_basis <orpheus.numerics.space.TensorSpace.of_basis>`
is the one coefficient-space mint: one generic axis over
:meth:`Axis.of_basis <orpheus.numerics.axis.Axis.of_basis>`, labelled and
shaped by the layout, measured by ``coefficient_weights``, on the basis's
domain, as a ``FormedIndexSet`` on ``Coefficients`` (the basis itself is not stored). The frame re-dresses that space
with the **discrete** Parseval metric (:ref:`frame-parseval-metric`), and
the dressed space, not the basis's, is the moment space the tree binds
(:ref:`frame-moment-space-single-home`). An indicator basis is
measure-free: its ``coefficient_weights`` is ``None``, because the cell
masses exist only against a bound measure (a spherical shell is
:math:`4\pi r^2\Delta r`, a coarse group counts its fine groups), so its
raw head's metric verbs stay Euclidean and its axis marginal refuses to
integrate, naming the frame (ruling 88, :ref:`spaces-collapse-pair-frame`).

**The Gram structure is a declaration the type enforces.** A trial
basis's frame normalises the projection by the cross Gram :math:`MR`,
and the frame computes that Gram with one row-sum probe,
``analysis(reconstruction(ones))``. The probe equals the required
normalisation under exactly two structural conditions, so each basis
declares which one holds
(:attr:`Basis.gram_structure <orpheus.numerics.basis.base.Basis.gram_structure>`,
a :class:`~orpheus.numerics.basis.base.GramStructure`):

- ``DIAGONAL`` — disjoint supports or orthogonal functions: :math:`MR` is
  diagonal and the row sum is the diagonal;
- ``PARTITION_OF_UNITY`` — overlapping functions whose rows sum to one:
  :math:`MR` is not diagonal, but :math:`R\mathbf 1 = \mathbf 1`
  collapses the probe to the per-region weight anyway;
- ``DENSE`` — neither: the true projection needs the dense
  :math:`(MR)^{-1}M` solve, which is not built, so
  :func:`project <orpheus.numerics.frame_faces.project>`
  REFUSES a dense trial rather than return a silently wrong coarsening.

The base class answers ``DENSE``, the safe refusal: a new basis earns the
shortcut only by declaring, having checked its Gram, that it may use it.

**The family, measured.** `[M]` 2026-10-25, every concrete ``Basis``
subclass in ``orpheus/`` (an AST census of class definitions whose
bases name a basis class, closed transitively over the bases, 395 files,
``scratch/layer_dag/moment_basis/s5/archivist_census.py``): **nine**
production members. The census of 2026-09-22 read seven, and the two
added since are the cell basis's (:ref:`spaces-cell-basis`); that census
also excluded three test doubles under ``tests/``, one of them nested
inside a test function, where a header grep anchored at column 0 misses
it, and found that a runtime ``__subclasses__`` walk reproduces the
production count once ``orpheus.sn.operators.loss_kernel_gauge`` is
imported.  The space-membership unit U3 (2026-10-31) replaced the
S\ :sub:`N` member ``LossKernelBasis`` with the numerics
:class:`~orpheus.numerics.basis.orthonormal_span_basis.OrthonormalSpanBasis`:
`[M]` 2026-10-31, the recursive ``Basis.__subclasses__()`` walk after
``import orpheus.numerics.basis`` alone reads **nine** production members,
and importing the S\ :sub:`N` module adds none. The coefficient-space column is `[M]` 2026-10-22
(``archivist_probe.py``) for the four members constructed there, `[M]`
2026-10-25 for the two cell-basis rows (the S5 probe beside the census),
and read from the code (each class's ``layout`` and
``coefficient_weights``) for the other three:

.. list-table:: The concrete bases
   :header-rows: 1
   :widths: 30 24 16 30

   * - Class
     - Domain (what it eats)
     - Gram structure
     - Coefficient space
   * - :class:`~orpheus.numerics.basis.indicator_basis.IndicatorBasis`
     - the partitioned manifold (spatial, energy, index)
     - ``DIAGONAL``
     - one ``NODAL`` cell axis, :class:`~orpheus.numerics.coefficient_layout.CellLayout`
       of the edges, no measure (cone ``True``)
   * - :class:`~orpheus.numerics.basis.overlap_basis.OverlapBasis`
       (an ``IndicatorBasis``)
     - the fine partition
     - ``PARTITION_OF_UNITY``
     - as ``IndicatorBasis``
   * - :class:`~orpheus.numerics.basis.weighted_indicator_basis.WeightedIndicatorBasis`
     - the wrapped indicator's
     - ``DENSE`` (the default)
     - the wrapped indicator's layout; a TEST basis only
   * - :class:`~orpheus.numerics.basis.spherical_harmonic_basis.SphericalHarmonicBasis`
     - :math:`S^2`
     - ``DIAGONAL``
     - one ``Modal`` axis, :class:`~orpheus.numerics.coefficient_layout.HarmonicLayout`,
       measure :math:`g_C`, support :math:`S^2` (cone ``False``)
   * - :class:`~orpheus.numerics.basis.spherical_harmonic_basis.MirrorEvenSphericalHarmonicBasis`
     - :math:`S^2/\sigma_a`, a quotient
     - ``DIAGONAL``
     - as its parent, on support :math:`S^2/\sigma_y`: a different space
   * - :class:`~orpheus.numerics.basis.legendre_basis.LegendreBasis`
     - :math:`S^2/O(2)_a`, a quotient
     - ``DIAGONAL``
     - one ``Modal`` axis, :class:`~orpheus.numerics.coefficient_layout.LegendreLayout`,
       support :math:`S^2/O(2)_a` (cone ``False``)
   * - :class:`~orpheus.numerics.basis.interval_legendre_basis.IntervalLegendreBasis`
     - the reference interval :math:`[-1, 1]`
     - ``DIAGONAL``
     - one ``Modal`` axis, :class:`~orpheus.numerics.coefficient_layout.PolynomialLayout`,
       measure :math:`1/(2k+1)` (:eq:`spaces-interval-legendre-gram`), support
       ``Interval(-1, 1)``, unit :math:`e_0`
   * - :class:`~orpheus.numerics.basis.interval_legendre_basis.TensorProductBasis`
     - the product of its factors' intervals
     - ``DIAGONAL`` (a product of orthogonal families)
     - one ``Modal`` axis, :class:`~orpheus.numerics.coefficient_layout.TensorLayout`
       of the factors' layouts, measure the Kronecker product of the factors'
       Grams, support the nested ``Product``; the LD scheme's spatial-moment
       axis (:ref:`spaces-cell-basis`)
   * - :class:`~orpheus.numerics.basis.orthonormal_span_basis.OrthonormalSpanBasis`
     - an index set named by its ``label`` (for the S\ :sub:`N` loss
       kernel, a block of trace degrees of freedom)
     - ``DIAGONAL``, a theorem: the table is :math:`G`-orthonormal
     - one ``Modal`` axis, :class:`~orpheus.numerics.coefficient_layout.ModeLayout`
       with the unit :math:`\Phi^{\mathsf T} G\,\mathbf 1`, or a declared
       zero unit (the S\ :sub:`N` kernel declares it), no measure, support
       the summand's index set (rulings 86, 87)

**Nodal and modal belong to the axis, not to the basis.**
:class:`~orpheus.numerics.axis.BasisKind` is an axis slot
(:ref:`spaces-the-axis`), and it records what one coefficient of the
factor IS: ``NODAL`` when it is a point or cell **value** (an
indicator-like basis, so a coordinate cone exists and a sign test on the
coefficients is a sign test on the function), ``MODAL`` when it is an
**expansion coefficient** (a positive function can have negative ones,
:ref:`spaces-nodal-modal`). A basis enters that slot through its layout:
the stored index set's kind is one exhaustive ``match`` on
the basis's layout (:meth:`Axis.of_basis <orpheus.numerics.axis.Axis.of_basis>`), ``NODAL`` for a cell layout (unit ones) and
``Modal(layout.unit)`` for a degree, mode, polynomial or tensor layout. So
every one of the 9 members has a kind on its coefficient axis: the three
indicator members ``NODAL``, the three harmonic members, the two cell-basis
members and the loss-kernel basis modal. The kind of a frame-dressed head is the frame's to say
(:meth:`Axis.of_frame <orpheus.numerics.axis.Axis.of_frame>`): a dressed head holds moments, so it is
``Modal`` with unit :math:`\Phi^{\mathsf T} w`, and the dressed
indicator head is ``Modal(masses)`` until S6c (ruling 83, #633).

**Two related surfaces.** The harmonic family also satisfies the
structural protocol :class:`~orpheus.numerics.basis.base.TruncatedBasis`
(a truncation order :math:`L`, a degree layout, a domain, the continuum
Gram ``coefficient_weights``; the ``at_order`` verb retired 2026-11-21), which is
what a consumer asks for when it needs "the coefficient space of order
:math:`L`" without naming one class; and
:class:`~orpheus.numerics.basis.descent.Descent` pulls a basis back along
a quotient map (:ref:`manifold-descent`).

.. _spaces-cell-basis:

The cell basis: the Legendre polynomials on an interval, and their tensor product
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A spatial discretization that carries more than the cell average expands
the flux *within* a cell in a polynomial basis on the reference cell. The
linear-discontinuous scheme (LD, :ref:`discretization-ld`) is the shipped
member: it carries the average and one slope per axis. That basis is two
numerics objects and their composition, all in
``orpheus/numerics/basis/interval_legendre_basis.py``:

- :class:`~orpheus.numerics.basis.interval_legendre_basis.IntervalLegendreBasis`
  ``(n)``, the polynomials :math:`P_0, \dots, P_{n-1}` on the reference
  interval;
- :class:`~orpheus.numerics.basis.interval_legendre_basis.TensorProductBasis`
  ``(factors, label)``, the product of one interval basis per coordinate;
- :func:`~orpheus.numerics.basis.interval_legendre_basis.spatial_moment_basis`
  ``(p, d)``, the product of :math:`d` copies of the :math:`p`-term interval
  basis, labelled ``"spatial_moment"``
  (:data:`~orpheus.numerics.basis.interval_legendre_basis.SPATIAL_MOMENT_AXIS_LABEL`).

A scheme reads its own through
:meth:`DiscretizationSchemeBase.cell_basis(d)
<orpheus.transport.spatial.scheme.DiscretizationSchemeBase.cell_basis>`,
which is ``spatial_moment_basis(spatial_basis_per_axis, d)``: :math:`p = 1`
for diamond difference and step, :math:`p = 2` for LD. Every fact the
scheme and the sweep kernels use about the within-cell moments (their count,
their order, the face traces, the mirror signs, the mass, the constant mode's
slot) is read off this object; until 2026-10-25 they were spelled as scheme
constants and as the counting functions of a layout module (#423; the
history is :ref:`sn-development-history`).

**The reference coordinate and the measure.** A cell
:math:`[x_j - h/2,\ x_j + h/2]` is mapped to :math:`\xi = 2(x - x_j)/h \in
[-1, 1]`, so :math:`\mathrm{d}x/h = \mathrm{d}\xi/2`. The basis is measured
against :math:`\mathrm{d}\xi/2`, the normalised measure of total mass 1: an
integral against it is a **per-volume** average over the cell, which is the
convention of every cell moment in the corpus
(:eq:`discretization-ld-moments`). The polynomials are generated by Bonnet's
recurrence (DLMF Eq. 18.9.1) and normalised by :math:`P_k(1) = 1` (
``IntervalLegendreBasis.evaluate`` tabulates them through
:func:`~orpheus.numerics.basis.legendre_basis.legendre_table`).

**The Gram, derived.** Rodrigues' formula (DLMF §18.5(ii)) writes
:math:`P_k = \frac{1}{2^k k!}\,\frac{\mathrm{d}^k}{\mathrm{d}\xi^k}(\xi^2-1)^k`.
The polynomial :math:`(\xi^2-1)^k` has a zero of order :math:`k` at each
end, so integrating :math:`\int_{-1}^{1} P_l\,P_k\,\mathrm{d}\xi` by parts
:math:`k` times leaves no boundary term:

.. math::

   \int_{-1}^{1} P_l\,P_k\,\mathrm{d}\xi
   \;=\; \frac{(-1)^k}{2^k k!}\int_{-1}^{1}
         \frac{\mathrm{d}^k P_l}{\mathrm{d}\xi^k}\,(\xi^2-1)^k\,\mathrm{d}\xi .

For :math:`l < k` the :math:`k`-th derivative of :math:`P_l` vanishes, so the
family is orthogonal. For :math:`l = k` the :math:`k`-th derivative is
:math:`k!` times the leading coefficient :math:`(2k)!/\bigl(2^k (k!)^2\bigr)`,
and the remaining integral is a beta integral,
:math:`\int_{-1}^{1}(1-\xi^2)^k\,\mathrm{d}\xi = 2^{2k+1}(k!)^2/(2k+1)!`:

.. math::

   \int_{-1}^{1} P_k^2\,\mathrm{d}\xi
   \;=\; \frac{(2k)!}{2^{2k}(k!)^2}\cdot\frac{2^{2k+1}(k!)^2}{(2k+1)!}
   \;=\; \frac{2}{2k+1} ,

which is DLMF Table 18.3.1's normalisation for Legendre. Halving the measure
gives the Gram of the cell basis:

.. math::
   :label: spaces-interval-legendre-gram

   G_{kl} \;=\; \int_{-1}^{1} P_k(\xi)\,P_l(\xi)\,\frac{\mathrm{d}\xi}{2}
   \;=\; \frac{\delta_{kl}}{2k+1},
   \qquad
   G = \operatorname{diag}\Bigl(1,\ \tfrac13,\ \tfrac15,\ \dots\Bigr).

.. (vv-status rationale) A definitional identity of the reference-interval
   Legendre family: the Gram against the normalised measure dξ/2. Not a
   solver claim. Its executable content is
   tests/gates/numerics/test_interval_legendre_basis.py
   ::test_the_gram_is_the_exact_integral_correctly_rounded (SymPy integrals,
   n = 1..5, compared with array_equal to the correctly rounded Fraction).
.. vv-status: spaces-interval-legendre-gram documented

The two lowest entries can be read at a glance:
:math:`\int 1\,\mathrm{d}\xi/2 = 1`, :math:`\int \xi\,\mathrm{d}\xi/2 = 0` (an
odd integrand) and :math:`\int \xi^2\,\mathrm{d}\xi/2 = [\xi^3/6]_{-1}^{1} =
1/3`. The last is LD's :math:`\theta = 1/3` (Larsen and Morel 1989,
Eqs. 4.3a-b, as :ref:`discretization-ld` transcribes them):
:attr:`LinearDiscontinuous.theta
<orpheus.transport.spatial.linear_discontinuous.LinearDiscontinuous.theta>` is a
property that reads the degree-1 entry of its cell basis's factor Gram at use
(``cell_basis(1).factors[0].coefficient_weights[1]``), so the scheme's
:math:`\theta` and the basis's Gram are one definition. The basis
stores :math:`G` as ``gram_per_degree`` (equal to ``coefficient_weights``) and
its inverse :math:`2k + 1` as ``dual_factor``, the canonical-dual factor
``reconstruct`` applies. ``[M]`` 2026-10-25
(``scratch/layer_dag/moment_basis/s5/archivist_probe.py``): ``gram_per_degree``
equals ``float(Fraction(1, 2k+1))`` bitwise for :math:`n = 1, \dots, 5`, and
``LinearDiscontinuous().theta == 1.0/3.0``.

⚠ **Not the angular Legendre basis.** The angular
:class:`~orpheus.numerics.basis.legendre_basis.LegendreBasis` is
:math:`P_\ell(\Omega\cdot e_a)` on the orbit space :math:`S^2/O(2)_a`, measured
by the pushforward of :math:`\mathrm{d}\Omega`, so its Gram is
:math:`4\pi/(2\ell+1)` (:ref:`spaces-moment-head-axis-built`). The two families
are the same polynomials on two different domains with two different measures,
and at :math:`d = 1` their coefficient shapes are both :math:`(2,)`. If the
spatial basis reused the angular one's layout, the angular head's door
(:func:`~orpheus.numerics.spaces.moment_head.head_layout`) would accept the
spatial axis. So the interval basis carries its own layout,
:class:`~orpheus.numerics.coefficient_layout.PolynomialLayout`, which has degree
structure but is not a ``DegreeLayout`` (the union of the angular heads'
layouts). The witness is
``tests/gates/numerics/test_interval_legendre_basis.py``
``::test_the_interval_layout_is_not_an_angular_moment_head``.

**The endpoint values and the parity.** Rodrigues' formula differentiates the
even polynomial :math:`(\xi^2-1)^k` :math:`k` times, so :math:`P_k` has the
parity of :math:`k`, and with the normalisation :math:`P_k(1) = 1`
(DLMF §18.6(i)):

.. math::
   :label: spaces-interval-legendre-endpoints

   P_k(-\xi) \;=\; (-1)^k\,P_k(\xi),
   \qquad
   P_k(1) = 1,
   \qquad
   P_k(-1) = (-1)^k .

.. (vv-status rationale) A definitional identity of the Legendre family (its
   parity and its values at the ends of the interval). Not a solver claim.
   Its executable content is tests/gates/numerics/test_interval_legendre_basis.py
   ::test_the_endpoint_values_are_plus_minus_one_to_the_degree and
   ::test_the_parity_is_the_mirrors_action.
.. vv-status: spaces-interval-legendre-endpoints documented

The endpoint values are the **trace** of an expansion on a cell face:
``endpoint_values(+1)`` is :math:`[1, 1]` for LD, so the outflow reconstruction
is :math:`\psi_{\rm out} = \bar\psi + \hat\psi` (:eq:`discretization-ld-face`),
and ``endpoint_values(-1)`` is :math:`[1, -1]`, the inflow-face weight. The
UBLD assembler (``orpheus/transport/spatial/_ubld.py``) reads its face terms
off these values, the outflow term from the outer product of :math:`B(+1)`
with itself and the inflow trace from :math:`B(-1)`, where it once held them
as typed tables, and its mass as :math:`h` times the factor's Gram, where it
once took a float :math:`\theta`. The assembler is transport's, so its
gates are transport rows that read this basis, in
``tests/gates/transport/spatial/test_ubld_reads_the_interval_basis.py``:
``::test_the_ubld_face_terms_are_the_hand_tables`` compares the assembled
terms with the tables they replaced. The one table still typed by hand, the
streaming table ``_GRAD_1D``, is pinned by the integration-by-parts identity
it must satisfy with the endpoint traces
(``::test_the_streaming_table_and_the_face_traces_satisfy_integration_by_parts``). The parity is the action of the mirror
:math:`\xi \mapsto -\xi` on the coefficients, which a sweep that runs
backwards along an axis applies (``IntervalLegendreBasis.parity``).

**The tensor product.** On a :math:`d`-dimensional cell the basis is

.. math::

   \phi_{(k_0, \dots, k_{d-1})}(\xi_0, \dots, \xi_{d-1})
   \;=\; \prod_{a=0}^{d-1} P^{(a)}_{k_a}(\xi_a),
   \qquad 0 \le k_a < n_a ,

flattened row-major with **factor 0 outermost**: the multi-index
:math:`(k_0, \dots, k_{d-1})` sits at
:math:`\sum_a k_a \prod_{b > a} n_b`, which is the order of
``np.kron(c_0, c_1, ...)``. For the Cartesian axes :math:`x, y, z` as factors
0, 1, 2 this is the order :eq:`spatial-moment-kronecker-order` records
(:math:`x` outer, the cell average in slot 0), and
``np.unravel_index`` over the layout's ``factor_shape`` inverts it
(``[M]`` at :math:`d = 2`: ``[(0, 0), (0, 1), (1, 0), (1, 1)]``). The
consequences, each a property of the object:

- **The dimension** is :math:`\prod_a n_a`, so :math:`p^d` for
  :func:`~orpheus.numerics.basis.interval_legendre_basis.spatial_moment_basis`
  (:eq:`spatial-moment-space-size`; ``TensorProductBasis.dimension``).
- **The Gram factorises.** The measure :math:`\prod_a \mathrm{d}\xi_a/2` and the
  integrand both factorise (Fubini), so the Gram is the Kronecker product of
  the factors' Grams, diagonal with entries :math:`\prod_a 1/(2k_a+1)`: for LD,
  :math:`[1, \theta]`, :math:`[1, \theta, \theta, \theta^2]` and the eight
  entries at :math:`d = 3`. In floating point the contract is "the Kronecker
  product of the factors' correctly rounded Grams", within :math:`(2d-1)u`
  of the exact product (:math:`u` the unit roundoff); at :math:`p = 2,\ d \le 3`
  it is bitwise the exact product rounded once, and at :math:`p = 3` it is not
  (``[M]`` 2026-10-25, the test-architect's S0 spec,
  ``scratch/layer_dag/moment_basis/gate_spec.md`` §1: 1 of 9 entries differ at
  :math:`d = 2` and 7 of 27 at :math:`d = 3`). The gate is
  ``::test_the_tensor_gram_is_the_exact_product_integral``.
- **The constant mode is slot 0.** :math:`P_0 = 1` on every factor and the
  all-zero multi-index is first, so the coefficients of the constant function
  are :math:`e_0`, the Kronecker product of the factors' units. Every moment
  buffer reads its cell average (and its face average) at
  :data:`~orpheus.numerics.basis.interval_legendre_basis.AVERAGE_MOMENT`
  :math:`= 0`, which is that slot.
- **The face basis.** On the face :math:`\xi_a = \pm 1` an expansion
  :math:`\sum_k c_k \phi_k` restricts to
  :math:`\sum_k c_k\,P_{k_a}(\pm 1)\prod_{b \ne a} P_{k_b}(\xi_b)`: factor
  :math:`a` is contracted with its endpoint values and the result is an
  expansion in the product of the **other** factors, in their order
  (:meth:`TensorProductBasis.face(a)
  <orpheus.numerics.basis.interval_legendre_basis.TensorProductBasis.face>`).
  Its dimension is :math:`\prod_{b \ne a} n_b = p^{d-1}`
  (:meth:`~orpheus.numerics.basis.interval_legendre_basis.TensorProductBasis.face_dimension`),
  the per-face transverse moment count of the boundary trace and the face
  cochain. The scheme reads it as
  :meth:`DiscretizationSchemeBase.face_moment_count(d)
  <orpheus.transport.spatial.scheme.DiscretizationSchemeBase.face_moment_count>`,
  one count for every face because the cell basis repeats one factor over the
  axes. At :math:`d = 1` the face is a point: ``face`` refuses (a point
  carries no basis), while ``face_dimension`` is total and returns the empty
  product, 1, which is the count every consumer needs. Both refuse an axis
  outside the product (``::test_an_axis_outside_the_product_is_refused``),
  and a ``TensorProductBasis`` admits only ``IntervalLegendreBasis`` factors.
- **The mirror signs.** Mirroring the axes in a set :math:`S` acts
  diagonally on the coefficients by the Kronecker product of
  :math:`(-1)^{k}` on each mirrored factor and ones on the others
  (:meth:`~orpheus.numerics.basis.interval_legendre_basis.TensorProductBasis.reflection_signs`).
  ``[M]`` at :math:`d = 2`: mirroring :math:`y` alone gives
  :math:`[1, -1, 1, -1]`, :math:`x` alone :math:`[1, 1, -1, -1]`, both
  :math:`[1, -1, -1, 1]`. This is the octant sign map
  ``orpheus.transport.spatial._ubld.octant_moment_frame_signs`` reads, which
  until this carve decoded the Kronecker index by hand. The basis's own row
  (``tests/gates/numerics/test_interval_legendre_basis.py``
  ``::test_the_reflection_signs_are_the_mirrors_action``) pins the signs as
  the mirror's action; the transport row
  ``tests/gates/transport/spatial/test_ubld_reads_the_interval_basis.py``
  ``::test_the_octant_frame_map_is_the_reflection_signs`` (at
  :math:`d = 1, 2, 3`) pins that the octant map IS those signs.

:class:`~orpheus.numerics.coefficient_layout.TensorLayout` is the product's
index: its ``factors`` (one ``PolynomialLayout`` each), its ``label``, its
``factor_shape`` and its unit. The field layer reads the per-axis count off
the axis's origin, the cell basis itself:
:meth:`BulkField.spatial_moments_per_axis_of
<orpheus.transport.fields._bases.BulkField.spatial_moments_per_axis_of>`
returns the count of the first factor and refuses an axis whose origin is
not a ``TensorProductBasis`` with one factor per spatial axis, all of one
count (the float root it replaced accepted a one-factor basis of four on a
2-D mesh; ``tests/gates/transport/spatial/test_cell_basis_head.py``
``::test_a_moment_basis_of_the_wrong_dimension_is_refused``). The refusal is
tagged elegance debt: it exists because the field layer still threads the
width as a per-axis integer, and it retires when the field layer threads the
cell basis instead (#662).

**Coefficients and moments: why the spatial-moment axis is the basis's head.**
A polynomial :math:`f = \sum_k c_k \phi_k` has two coordinate vectors. Its
**coefficients** :math:`c` (contravariant) are the expansion weights. Its
**moments** :math:`\varphi_k = \langle \phi_k, f\rangle = \sum_l G_{kl} c_l`
(covariant) are what analysis against the basis computes. The norm in each:

.. math::
   :label: spaces-cell-basis-two-coordinates

   \varphi = G\,c,
   \qquad
   \|f\|^2 = \int f^2\,\frac{\mathrm{d}\xi}{2}
   \;=\; c^{\mathsf T} G\,c \;=\; \varphi^{\mathsf T} G^{-1} \varphi .

.. (vv-status rationale) A definitional identity (the two coordinate systems
   of a finite-dimensional inner-product space and the metric each carries).
   Not a solver claim. Its executable content is
   tests/gates/numerics/test_interval_legendre_basis.py
   ::test_reconstruction_inverts_analysis_on_the_span (analysis is G c,
   reconstruction inverts it) and, for the axis that follows from it,
   tests/gates/transport/spatial/test_cell_basis_head.py
   ::test_the_moment_axis_metric_is_the_gram_not_its_inverse.
.. vv-status: spaces-cell-basis-two-coordinates documented

LD's two numbers are **coefficients**. The literature's definitions
(:eq:`discretization-ld-moments`) say so directly: the expansion is
:math:`\psi \approx \bar\psi + \xi\,\hat\psi`, and substituting
:math:`x - x_j = h\xi/2`, :math:`\mathrm{d}x = h\,\mathrm{d}\xi/2` into
:math:`\hat\psi = (6/h^2)\int (x - x_j)\,\psi\,\mathrm{d}x` gives

.. math::

   \hat\psi \;=\; \frac{6}{h^2}\cdot\frac{h^2}{2}\int \xi\,\psi\,\frac{\mathrm{d}\xi}{2}
   \;=\; 3\,\langle P_1, \psi\rangle \;=\; G_{11}^{-1}\,\varphi_1 ,
   \qquad
   \bar\psi = \langle P_0, \psi \rangle = \varphi_0 ,

so :math:`(\bar\psi, \hat\psi) = G^{-1}\varphi = c`. The per-volume energy of
the cell's linear is therefore
:math:`\int(\bar\psi + \xi\hat\psi)^2\,\mathrm{d}\xi/2 = \bar\psi^2 +
\hat\psi^2/3 = c^{\mathsf T} G c`, and the metric on the moment axis is
:math:`G`, which is the mass diagonal the bulk measure
:math:`G_{\rm bulk} = V\,w_n \otimes G` needs (#310 C2 ruling 3; an
average-only metric mis-weights the slope degrees of freedom and makes ``.H``
the wrong adjoint on the slope rows).

So the axis is the basis's **continuum head**,
:meth:`Axis.of_basis(cell_basis) <orpheus.numerics.axis.Axis.of_basis>`, stored as
``Coefficients`` under the Gram: weights :math:`G`, unit
:math:`e_0`, kind ``Modal`` (a positive function has legally signed slope
coefficients, so the factor has no coordinate cone), support the reference cell
(``Interval(-1, 1)`` or the nested ``Product`` of them), layout the tensor
layout. The user ruled it on 2026-10-25 (#423, ruling 2 of
``.claude/plans/moment_basis.md``), first as a frame-dressed head and then,
the same day, as this one, once the frame face had been read. Two measured
reasons rule out the frame:

- **The metric would invert.** The frame face
  :func:`~orpheus.numerics.frame_faces.basis_space` dresses a trial coefficient
  space with the inverse discrete Gram, the Parseval metric of COVARIANT
  moments (:ref:`frame-parseval-metric`). ``[M]`` 2026-10-25
  (``archivist_probe.py``): ``basis_space`` of a
  :class:`~orpheus.numerics.frame.GalerkinFrame` on
  ``IntervalLegendreBasis(2)`` and a 4-point Gauss–Legendre rule with halved
  weights has axis weights :math:`[1, 3]`, where the continuum head has
  :math:`[1, 1/3]`. The slope rows would read 3.
- **The bits would move.** A Gram summed by a Gauss–Legendre product rule is
  not the closed form: ``[M]`` 2026-10-25 (``archivist_probe.py``, reproducing the
  S0 spec §1), at most 5 / 12 / 13 ulp off with 4 points and 4 / 8 / 22 ulp with
  8 points at :math:`d = 1 / 2 / 3`, and the analysed unit
  :math:`\Phi^{\mathsf T} w` is off :math:`e_0` by up to :math:`2.3\times10^{-15}`
  (8 points, :math:`d = 3`). The continuum head's weights and unit are bitwise
  those of the axis it replaced (a ``Modal(e_0)`` axis on a declared index set, whose weights
  were the scheme's typed :math:`\theta` products): ``[M]`` the same probe, for
  :math:`d = 1, 2, 3` against the Kronecker products of ``[1.0, 1.0/3.0]``.

The head adds the support and the layout to the axis's content, so every
LD-widened space has a new content identity, by design; ``[M]`` the S0 spec
§1: 0 of 1262 rows over the 43 test files that reach the LD scheme turned red
under the new identity, and the traced memos were invalidated by the numerics
module skeletons, not by the LD identity (the skeleton pin was retired by the cone
store's B2, #689, for the import-time statements a run observes). The first red of that carve is
``tests/gates/transport/spatial/test_cell_basis_head.py``
``::test_the_ld_moment_axis_is_the_cell_basis_head``, red on the tree before
the carve with "the LD moment axis is still Declared".

**The unbuilt sibling: a curved cell.** On a chart whose volume element varies
across the cell (an LD scheme on a cylinder or a sphere) the per-volume Gram
depends on the cell, so no fixed reference basis carries it, and the
scheme's moment mass refuses
(``DiscretizationSchemeBase._assert_moment_mass_is_expressible``). The
machinery that retires that refusal is a frame face for contravariant
coefficients: the trial coefficient space dressed by the cell's own Gram, the
:math:`\sharp`-image of ``basis_space``. It is #612.

**What is not a basis fact.** Whether a composed space gains a trailing axis
for a factor is a rule of space composition, and it lives there:
:func:`~orpheus.numerics.space.factor_tail` returns ``()`` for a factor of
width 1 and ``(width,)`` otherwise, because a one-dimensional factor is
:math:`\mathbb R` and :math:`V \otimes \mathbb R \cong V`
(:eq:`spatial-moment-append-policy`); the scheme states it once for its bulk
buffers as :meth:`DiscretizationSchemeBase.moment_tail(d)
<orpheus.transport.spatial.scheme.DiscretizationSchemeBase.moment_tail>`,
``factor_tail(cell_basis(d).dimension)``. The rank predicates that tell a moment
buffer from a flat one test a buffer against a space and live in the field
layer (:func:`~orpheus.transport.fields._bases.is_moment_valued_by_rank`,
:func:`~orpheus.transport.fields._bases.is_moment_valued_by_flat_rank`).

**The gates.** ``tests/gates/numerics/test_interval_legendre_basis.py`` (66
rows, ``foundation``) pins the interval laws against SymPy, NumPy's Clenshaw
evaluation and ``fractions.Fraction``, and the tensor laws (dimension, order,
Gram, unit, face trace, face drop, face dimension, mirror signs) against
hand-written tables;
``tests/gates/transport/spatial/test_ubld_reads_the_interval_basis.py`` (5
rows) pins the UBLD face terms, the streaming table's integration by parts
and the octant sign map against the basis;
``tests/gates/transport/spatial/test_cell_basis_head.py`` (16 rows) pins the
scheme's axis as this head, its metric against a hand-typed :math:`\theta`
table, the route by which :math:`\theta` and the mass are read from the Gram,
and the wrong-dimension refusal. The row counts are ``[M]``
``pytest --collect-only``, 2026-11-01 for the first two (the layer DAG
Phase 2 landing, which moved the UBLD rows out of the numerics file) and
2026-10-25 for the third. The test-architect's mutation battery over the
numerics interval-basis file and the cell-basis head file (S0 spec §2, §8) reddened a row for every one of its 11 basis arms and
11 site arms; the arm that drops the wrong factor in ``face`` reddens only the
face-drop row, because on the LD basis every factor is the same.

.. _spaces-axis-generator:

.. _spaces-axis-origin:

The stored object: an index set with a form
-------------------------------------------

An axis stores ONE object, ``Axis.formed``: a ``FormedIndexSet``, an **index set** and a **form** on it. It stores nothing
about what minted it. Until unit N12 of wave 1 of the ontology chart (#794) an axis also carried a slot ``origin``, a closed sum of five
arms (``FromMeasure``, ``FromQuadrature``, ``FromBasis``, ``FromFrame``, ``Declared``), from which it read its kind, support,
atoms and layout; that slot and its five classes are retired (:ref:`spaces-development-history`), and the five mints
(:meth:`Axis.of_measure <orpheus.numerics.axis.Axis.of_measure>`, :meth:`Axis.of_quadrature <orpheus.numerics.axis.Axis.of_quadrature>`,
:meth:`Axis.of_basis <orpheus.numerics.axis.Axis.of_basis>`, :meth:`Axis.of_frame <orpheus.numerics.axis.Axis.of_frame>`,
:meth:`Axis.on_finite_set <orpheus.numerics.axis.Axis.on_finite_set>`) are the only ways to an axis: the constructor takes the stored object and
nothing converts into it (``Axis(label, shape, formed=...)`` without ``formed`` is a ``TypeError``).

**The two halves.** The two halves of the stored object are different concepts, and the axis keeps them apart.

- The **index set** names the degrees of freedom and what they are indices OF. It is finite and ordered, and it carries NO weight, NO exactness
  claim and NO invariance group. It is a closed sum of two classes.

  - ``Points`` (in ``orpheus.numerics.measure``): nodes on a support manifold. Its fields are ``given`` (the nodes of a rule or of a
    cut, ``None`` exactly when the nodes are ``arange(n)`` on a finite support), ``support`` (a sphere, an interval, a quotient, or the
    finite supports ``IndexSet(label, n)`` and ``EnergyGroups(ng)``, which ``orpheus.numerics.index_set`` defines) and ``fibration``
    (the one declaration of a rule: which polar invariant its levels fibre over, ``None`` where none is declared). A cell set, a counting set, the energy groups
    and the two hemispheres of a face are ``Points`` on a finite support; a bare axis is not a third kind of index set.
  - :class:`~orpheus.numerics.axis.Coefficients`: the coefficients of a basis head or a frame head. It holds a layout, the factor's kind
    (``NODAL`` or ``Modal(unit)``), the manifold the basis lives on, the chart its unit is written in (INTEGRATED on a frame head, DENSITY on
    every other) and the per-factor counts of a tensor-product layout. It holds no weight, no Gram and no generating object: a head that
    kept its basis or its frame could reach the old Gram after a completion.

- The **form** on the index set is the existing closed sum ``DiagonalMetric | DenseMetric | NoForm`` of :mod:`orpheus.numerics.metric`
  (a mass vector, a Gram, or none); the unit builds no second sum. Points with a ``DiagonalMetric`` form are a ``DiscreteMeasure``: **a
  discrete measure is the pair (points, mass vector) with the claims about that pair** (its exactness and its invariance group), and the one
  constructor ``FormedIndexSet.of(index_set, form)`` returns a ``DiscreteMeasure`` for exactly that pair and a plain ``FormedIndexSet``
  otherwise. The raw constructor of ``FormedIndexSet`` refuses the pair (points, diagonal form) under ``if __debug__:``, because two
  content-equal objects of two classes would be answered differently by the consumers that ask for a measure (the frame cache and
  ``HarmonicFrame.for_space`` read the measure object) and the answer would depend on provenance.

``Axis.kind``, ``Axis.support``, ``Axis.nodes``, ``Axis.layout`` and ``Axis.form`` are views of the stored object, never passed
(:ref:`spaces-the-axis`). The five mints store the following.

.. list-table:: What each mint stores (the module docstring of :mod:`orpheus.numerics.axis` is the source)
   :header-rows: 1
   :widths: 24 22 22 32

   * - mint
     - stored object
     - index set
     - form
   * - :meth:`Axis.of_measure <orpheus.numerics.axis.Axis.of_measure>` (a discrete measure :math:`\mu`)
     - :math:`\mu` itself (``axis.formed is mu``)
     - :math:`\mu`'s points
     - :math:`\mu`'s mass vector, ``DiagonalMetric``
   * - :meth:`Axis.of_quadrature <orpheus.numerics.axis.Axis.of_quadrature>` (a rule :math:`q`)
     - :math:`q` itself (``axis.formed is q``): a quadrature is a discrete measure
     - :math:`q`'s points, with the fibration the rule declares
     - :math:`q`'s weights, ``DiagonalMetric``
   * - :meth:`Axis.of_basis <orpheus.numerics.axis.Axis.of_basis>` (a basis :math:`b`)
     - ``FormedIndexSet`` on ``Coefficients``
     - the layout; kind ``NODAL`` for a cell layout and ``Modal(unit)`` for a degree, mode, polynomial or tensor layout; chart DENSITY
     - the continuum Gram of :math:`b` (``NoForm`` where the family has none)
   * - :meth:`Axis.of_frame <orpheus.numerics.axis.Axis.of_frame>` (a frame :math:`f`)
     - ``FormedIndexSet`` on ``Coefficients``
     - the trial basis's layout; kind ``Modal`` with unit :math:`\Phi^{\mathsf T} w` (a mode basis's declared unit instead); chart INTEGRATED
     - the Gram of :math:`f`: ``DenseMetric`` on the dense verdict, the diagonal on the diagonal verdict
   * - :meth:`Axis.on_finite_set <orpheus.numerics.axis.Axis.on_finite_set>` (a label, a shape)
     - ``Points`` on the finite support the label names, as a ``DiscreteMeasure``
     - ``EnergyGroups(n)`` for ``energy``, ``IndexSet(label, n)`` otherwise (or the support given); nodes ``arange(n)``, derived
     - the form given, the counting form by default (``DiagonalMetric.counting(shape)``)

The two mints that read a generating object, ``of_basis`` and ``of_frame``, keep none of it. What was the basis's or the frame's
identity is the identity of the head they mint, so a consumer that needs the frame of a dressed head builds the frame, as the frame
page does (:ref:`frame-the-one-moment-space`). The mints that read a measure (``of_measure``, ``of_quadrature``) store it, so the
quadrature a consumer recovers through the space is the object it was posed with (:ref:`spaces-generator-why-quadrature`).
``EnergyAxis`` stores the points of its ``ng`` groups under ``NoForm``, fixed at construction (an ``EnergyAxis`` carries no weights, so a
``weights=`` or ``form=`` keyword is a ``TypeError``); its boundary energies are the content that the axis class adds
(:ref:`spaces-counting-measure-theorem`).

**The views.** The axis built on a measure :math:`g = \sum_{i=1}^{n} w_i\,\delta_{x_i}` on a manifold :math:`M_g` reads, of the stored object,

.. math::
   :label: spaces-axis-forgetful-map

   \mu_g \;=\; \sum_{i=1}^{n} w_i\,\delta_{x_i},
   \qquad
   \mathcal{V}_\ell(g) \;=\;
   \bigl(\,\ell,\ (n,),\ w,\ \texttt{NODAL},\ M_g,\ x\,\bigr) ,

.. (vv-status rationale) Structural/representational identity: it STATES
   what ``Axis.of_measure`` / ``Axis.of_quadrature`` read off the measure they store — the label, the rank-1 index shape ``(n_points,)``,
   the weight vector, the NODAL kind implied by the points, the support and the atoms (ruling 71, S7). Not a solver claim — no flux, no
   eigenvalue, no discretization error. The verifiable content is
   ``tests/gates/numerics/test_axis_generator.py`` G3 (the mint-fidelity roster over all five shipped ``Quadrature`` factories) and the S7 rows
   ``tests/gates/numerics/test_axis_identity.py`` I1, I1b, I2, I2b (the weights, the atoms and the support each separate two axes).
.. vv-status: spaces-axis-forgetful-map documented

where :math:`\ell` is the factor's label. Before unit N12 this map forgot the side channels of the generating object (a quadrature's
level structure and fold, and the object itself) and an axis was the "forgetful image" of its generator. It forgets nothing now, because the
axis stores the generator: what a quadrature adds to a measure is a function of what the stored points declare
(:ref:`spaces-generator-why-quadrature`), and ``NODAL`` is not a parameter, since the components of a discrete measure are point
values with a coordinate cone (:ref:`spaces-nodal-modal`).

**The mint is a section, and the projection is the stored object.** Write :math:`p(a)` for the stored object ``a.formed``:

.. math::
   :label: spaces-axis-generator-section

   p\bigl(m_\ell(g)\bigr) \;=\; g \quad\text{for every discrete measure and every rule } g,
   \qquad
   m_{\ell(a)}\bigl(p(a)\bigr) \;=\; a \quad\text{for every axis } a \text{ minted by } m ,

.. (vv-status rationale) Structural identity (the SECTION law): it STATES that the mint stores its input (``Axis.of_quadrature(g).formed is g``
   and ``Axis.of_measure(g, label).formed is g``, identity checks) and that re-minting from the stored object reproduces the axis
   (``Axis.of_quadrature(g, a.label) == a``, a structural-equality check). Not a solver claim. The verifiable content is
   ``tests/gates/cross_method/w1/test_axis_quadrature_objects.py::test_the_axis_holds_the_quadratures_own_object`` (the stored object is the
   rule, on the rule roster), ``tests/gates/numerics/test_axis_generator.py`` G8
   (``TestG8TheMintIsASectionOfTheForgetfulMap``, the angular roster plus the measure leg) and the spatial leg in
   ``tests/gates/numerics/test_space_of_axes.py``.
.. vv-status: spaces-axis-generator-section documented

with :math:`m_\ell` one of :meth:`Axis.of_measure <orpheus.numerics.axis.Axis.of_measure>` or :meth:`Axis.of_quadrature
<orpheus.numerics.axis.Axis.of_quadrature>`. Before unit N12 the law held through a recorded ``origin``; it now holds because the stored object IS the
generator, which is also why it is an identity and not a convention that a re-mint could drift from. A basis head and a frame head satisfy
the weaker statement that the mint is a function of the basis or the frame (:ref:`spaces-moment-head-axis-built`); an axis on a
finite support has no generator to be a section of. A consumer holding only the space recovers ``mu_x``, ``eta``, ``mu_z`` and
``level_indices`` from ``axis.formed``, without being handed the quadrature separately.

**Which stored object each shipped axis has.** Each row is pinned by a named gate, cited rather than copied:

- the angular axis of every :math:`S_N` problem stores its rule (:meth:`Axis.of_quadrature <orpheus.numerics.axis.Axis.of_quadrature>`;
  ``tests/gates/numerics/test_axis_generator.py::TestG3MintFidelity``, and the identity of the stored object in
  ``tests/gates/cross_method/w1/test_axis_quadrature_objects.py``);
- the rank-1 spatial axis of a carrier stores the carrier's own volume measure (cell centres as atoms, volumes as weights;
  ``tests/gates/transport/test_material_mesh.py::test_the_spatial_axis_is_minted_through_the_carriers_own_measure``,
  whose centres and volumes are derived by hand from the edge list);
- a basis's continuum coefficient axis stores a ``FormedIndexSet`` on ``Coefficients`` (:meth:`Axis.of_basis
  <orpheus.numerics.axis.Axis.of_basis>`), and the moment head a frame dresses the same with the INTEGRATED chart and the frame's Gram
  (:func:`~orpheus.numerics.frame_faces.basis_space`; ``tests/gates/numerics/test_heads_on_the_axis.py`` H0c, H2c);
- the linear-discontinuous scheme's spatial-moment axis is the continuum head of the scheme's cell basis, with weights the Gram and unit
  :math:`e_0` (:ref:`spaces-cell-basis`;
  ``tests/gates/transport/spatial/test_cell_basis_head.py::test_the_ld_moment_axis_is_the_cell_basis_head``);
- three axes are points on a finite support because no generating object exists, or none may be imported into the numerics layer
  (ruling 82): every :class:`~orpheus.numerics.axis.EnergyAxis` (its content is its edges), the homogeneous pose's one-point counting axis,
  and the rank-:math:`d` spatial axis of a :math:`d \ge 2` carrier
  (``tests/gates/numerics/test_axis_generator.py::TestG5TheQuadratureRefusalIsOneSpelling::test_G5_6a_the_shipped_atomless_axes_are_Declared``,
  whose name keeps the retired word and whose body asserts a finite support with the derived nodes;
  ``tests/gates/transport/test_material_mesh.py::test_the_rank_d_spatial_axis_is_generator_less_BY_CONTRACT``, posed on a 2-D material mesh since layer DAG Phase 4).

The rank-:math:`d` arm is minted on a finite support by contract (G6b): a ``DiscreteMeasure`` is a flat atom list, nodes :math:`(N, d)`
and weights :math:`(N,)`, so :meth:`Axis.of_measure <orpheus.numerics.axis.Axis.of_measure>` mints at rank 1, and a rank-:math:`d` spatial axis
has shape :math:`(n_x, n_y, n_z)`. Minting it flat would be a different space for every :math:`d \ge 2` carrier. The day a rank-:math:`d`
measure-to-axis pairing exists, the contract row is inverted deliberately. A consequence the S7 review recorded (ruling 85): a 1-D slab
shifted rigidly is a different space, because its atoms move, while the same shift of a 2-D mesh leaves the space equal, because the
finite support of the rank-:math:`d` arm derives its nodes from the count and carries no atoms.

.. _spaces-generator-why-quadrature:

Why a quadrature IS a discrete measure
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``Quadrature`` is a subclass of ``DiscreteMeasure`` that adds the vocabulary of directions (cosines, octants, ordinate permutations,
the level structure its points declare) and holds no field of its own. It is a frozen dataclass (``dataclasses.fields`` is the measure's
four: the index set, the form and the two claims), and a rule is posed through the one door ``Quadrature._on_fibration(measure, structure)``,
which checks the level structure a builder computed against the one the nodes have. The question that decided this shape was what the angular consumers
read through the space. They read four names, and the table says where each one lives now.

.. list-table:: What a stored measure answers, and what a rule adds
   :header-rows: 1
   :widths: 22 30 48

   * - Name
     - On a plain ``DiscreteMeasure``?
     - Where it lives
   * - ``mu_x`` / ``mu_z``
     - the data is there
     - columns of the nodes (shape :math:`(N, d)`), read by :meth:`Quadrature.axis_cosines
       <orpheus.numerics.quadrature.directional.Quadrature.axis_cosines>`.
   * - ``eta``
     - the data is there
     - the same column 0 under its cylindrical-frame name (:math:`\eta = \hat\Omega\cdot\hat r`), an alias, not a second array.
   * - ``level_indices``
     - **no**, on a measure whose points declare no fibration
     - ``Quadrature.levels``, a ``LevelStructure`` DERIVED from ``(nodes, fibration)`` by ``LevelStructure.derive`` and cached, never stored.
       ``level_structure`` is the old name for the same read, and ``folded_by`` is ``Points.fold``, the group of the ``Quotient``
       support, so neither is a field.

**The level structure, the fibration and the platform finding.** The levels are DERIVED from the nodes and the declared polar invariant (``Quadrature.levels``), and what is not a function of the nodes is one declaration, the fibration, an identity part where a rule makes it. The derivation, its census over the 61 rules, the Lebedev counter-example and the platform finding of ruling Q34 (the level values of the level-symmetric rule differ between hosts by up to 17418 units in the last place, and the gates are posed in three arms because of it) are developed at :ref:`discrete-measures-levels-derived`; this section holds the refutations below.

**What was tried and refused, with the structural reason (each refuted FOR the question named).**

- *A quadrature that HOLDS a measure* (``Quadrature(measure=...)``, the shape of the unit before N12). Refuted for "what is a quadrature":
  the has-a split is the only reason two objects existed per rule, and so the only reason a registry was needed to make ``frame.measure is q``
  hold (a registry written into a frozen value from the constructor of another object, first registration winning, so two measures over
  the same points with different claims made the answer a function of construction order). The fact it establishes: the frame is a function of the measure
  OBJECT, so the axis stores that object; ``frame.measure is q`` on 12 of 12 shipped rules (``test_q8_4``).
- ``levels`` and ``fold`` as stored ``compare=False`` fields of the points. Refuted for "what the levels are": two equal axes could carry
  different levels while a reader (``streaming_terms``, the closure) reads them, behaviour driven by non-identity data, which is the provenance pattern the unit retires.
  The fact: ``levels`` is a function of ``(nodes, fibration)`` on 38 of 38 levelled rules, and ``fold`` of the support on 61 of 61 (14 of 61 rules carry a ``Quotient`` support and so
  a fold; the eight Gauss-Legendre rules among them had ``folded_by`` ``None`` at the base and have the group now, and no reader reads it).
- *An origin arm for the rule beside an arm for the measure* (the five-arm sum). Refuted for "the shape of the axis's generator": the
  measure is the quadrature minus its side channels only while the level structure is a stored side channel; once it is derived there is
  nothing for the second arm to carry, and the arm that exists to carry it is the provenance the identity excludes.
- *The level-merging fold of a quadrature.* ``Quadrature.quotient`` keeps the per-level mass certificate and refuses a fold that
  merges levels (the polar mirror of a ``SIGNED_MU_Z`` rule); the plain ``DiscreteMeasure.quotient`` does not, and goes through
  ``pushforward(...).consolidate()`` with no fibration. With levels derived, the fold has a well-defined derived structure on the orbit
  space, so the refusal may now be refusing a capability (#800).

.. _spaces-generator-route-gate:

Reading the stored object: one refusal, and the decoy that proves the read goes through the axis
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A consumer that needs the generating quadrature reads ``axis.formed`` and asks it to be a ``Quadrature``; on any other stored object it
raises :func:`~orpheus.numerics.axis.quadrature_refusal`, the one spelling of the message, which names the axis, the asking consumer and the
class of the object the axis stores, so a refusal is diagnosable from its text alone. `[M]` ``git grep quadrature_refusal -- orpheus``: four
consumers raise it, ``MorelMontryAngularSweep``, ``IdentityAngularClosure``, the streaming terms of
:class:`~orpheus.sn.mesh.reduced_operator.ReducedStreamingOperator` and ``HarmonicFrame.moment_space_on``. The consumers that only need to know that an axis lives on a direction
set read the type of the support instead (``isinstance(axis.support, (Sphere, Quotient))``, ``case Points(support=Sphere() | Quotient())``): the one
law of the support that :meth:`HarmonicFrame.for_space <orpheus.transport.frames.harmonic_frame.HarmonicFrame.for_space>` already read.
The census of the two spellings is ``tests/gates/numerics/test_axis_identity.py::test_O3_the_direction_reads_are_the_declared_sites``, and
the absence of a third, the match on a retired arm, is ``test_no_origin_and_no_shim_survives`` (spec 7.12-c G7).

**Proving that a consumer reads through the axis.** When a re-point changes where a consumer gets a datum and leaves the datum alone,
every before-and-after value gate compares :math:`X` with :math:`X`: the bound quadrature IS the object the consumer used to receive. The
instrument that discriminates is a **decoy**: an axis minted from a quadrature that carries different angular data, so that any movement of
the produced value can only come from a read that went through the axis to its stored object. Two decoys served two reads, and since S7 space identity sees the first:

- the **node-scale** decoy (nodes :math:`\times\,0.9`, weights kept) moves ``mu_x``. Its axis is UNEQUAL to the true one, because the atoms
  are content (#631 pair 2). `[M]` 2026-08-29: it moves 4 of 4 packets on a 4-cell slab, 4 of 4 on
  the sphere and 8 of 12 on the cylinder; the four cylinder packets that do
  not move are the :math:`\eta = 0` member of each :math:`\mu`-level, and
  :math:`0.9 \times 0 = 0`. It is the only node decoy both admission tiers
  accept on a curvilinear chart: a node roll breaks the dome's antisymmetry
  :math:`\sum_n w_n\mu_n = 0` and is refused by
  :func:`~orpheus.sn.angular.redistribution.angular_redistribution`;
  negation and reversal preserve the antisymmetry and are refused one tier
  later by the Morel–Montry closure's membership guard
  (:math:`\tau_m \in [0,1]`,
  :func:`~orpheus.sn.angular.closure.morel_montry_tau_per_level`).
- a **level-roll** decoy (the same nodes, the level list rolled by one) is not spellable: a quadrature's level order is derived from
  its nodes, so a structure that is not the derived one is refused at construction
  (``tests/gates/numerics/w1/test_levels_are_derived.py``). The ``level_indices`` read is held by the value row
  ``test_cylindrical_abs_mu_per_level`` and by the cylinder arm of the scale decoy above, whose levels are derived from the scaled nodes.

Gates: ``tests/gates/sn/mesh/test_reduced_operator.py``
``::…::test_K1_the_packet_reads_THROUGH_the_axis`` (per chart);
``tests/gates/sn/sweep/curvilinear/test_angular_closure.py``
``::TestP4RemTheClosureMintReadsThroughTheAxis``, where a weight decoy
witnesses the :math:`\Delta A/w` read. A weight decoy's admissibility
depends on the order: `[M]` 2026-08-29 on the sphere, weights
:math:`\times\,0.9` is admitted at ``gauss_legendre(2)`` and refused at
orders 4, 6 and 8 (:math:`\tau = 1.195, 1.047, 1.059`), because shrinking
every weight pushes the outermost :math:`\tau` past 1.

.. _spaces-generator-protocol:

The angular contract declares what its consumer reads
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The ``AngularMeasure`` :class:`~typing.Protocol` in
:mod:`orpheus.sn.angular.redistribution`, the structural contract the
:math:`\alpha`-dome recursion consumes, declares ``level_structure:
LevelStructure | None`` and ``axis(label="angular") -> Axis``, with
:meth:`Axis.of_quadrature <orpheus.numerics.axis.Axis.of_quadrature>` as
its concrete implementer. ``None`` is the honest reading for a slab or 2-D
rule, which still answers ``level_indices`` with one degenerate level. The
member is declared and read directly because a defaulted
``getattr(x, "level_structure", None)`` inside a guard does not raise the
day the attribute is renamed: it takes the ``None`` branch and the
admission check disappears silently (``vv-principles`` #28). On a ``Quadrature``
the member is the derived read ``Quadrature.levels`` under its old name. The label
defaults at the quadrature because a directional quadrature IS the angular
generator, so the literal ``"angular"`` appears at no mint site and a
label twin across mint sites cannot be spelled. Gate:
``tests/gates/sn/angular/test_redistribution.py``
``::TestG9TheProtocolDeclaresWhatItsConsumersRead``.

.. _spaces-generator-identity-exclusion:

.. _spaces-generator-identity-third-answer:

What is stored is the content: there is no provenance to exclude
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The identity of an axis is the content digest of the eight parts that the axis has always compared, computed from the stored object,
plus one ninth part, ``fibration``, present only where a rule declares one:
:math:`(\text{label}, \text{shape}, \text{restriction}, \text{form}, \text{kind}, \text{support}, \text{nodes}, \text{layout})`
(:ref:`spaces-axis-identity`). Before unit N12 the axis also carried the object that minted it, in a field declared ``compare=False``,
the content encoder's one spelling of "not content" (:ref:`content-identity`), and the doctrine was that *two axes with
the same content are the same axis whatever object minted them*. The doctrine stands and its exclusion is gone, because nothing is
excluded: the stored object IS the content, and an axis built on a rule and the same axis built on that rule as a measure are one axis by
construction (``Axis.of_quadrature(q) == Axis.of_measure(q, "angular")``, row I1d of ``tests/gates/numerics/test_axis_identity.py``), and two
content-equal rule instances mint one axis.

The necessity that first forced the exclusion is gone as well: until the consumers campaign's step S1b a ``Quadrature`` was unhashable, and an
identity key holding it would have made ``hash(Axis)`` raise (`[M]` 2026-10-02). Both a ``DiscreteMeasure`` and a ``Quadrature`` now compare by content (all
four fields of the dataclass compare, and `[M]` this pass, two builds of ``level_symmetric(4)`` are ``==``), so nothing about the stored object is left out of the identity for
being unable to enter it. G1c of ``tests/gates/numerics/test_axis_generator.py`` pins that two rules of equal content are one quadrature.

.. warning::

   **The rule's own node array is writeable; the axis's views are not.** The weights of a rule are stored as ``w + 0.0`` and read-only, and
   ``Axis.nodes`` is a read-only copy, so mutating the axis's atoms cannot move its hash. The nodes of the rule itself (``q.nodes``,
   the ``given`` array of its ``Points``) are not marked read-only: `[M]` probe of this pass on ``level_symmetric(4)``, ``q.nodes.flags.writeable``
   is ``True`` and ``Axis.of_quadrature(q).nodes.flags.writeable`` is ``False``, and writing into ``q.nodes`` does not reach the axis's copy. The factor measure and the atoms of
   record are ``axis.form.weights`` and ``axis.nodes``; a consumer that needs the fibration or the frame reads ``axis.formed``.

.. _spaces-axis-completion:

A completion changes the form and keeps the index set
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The completion of an axis (the verb behind ``counting()``, ``euclidean()`` and ``completed(on=...)``, :ref:`spaces-completion`) is
``Axis.with_form(form)``: the SAME index set under a new form, nothing else changed. For a discrete measure it builds a NEW measure object
over the SAME ``Points`` object with the new mass vector and no claims (``DiscreteMeasure.with_form``); the restriction, the layout, the kind and the fibration are kept.
Two statements follow, and each is a predicate of the tree.

- **The completion keeps the nodes.** A completion that re-declared the axis from its shape alone, which is what the completion did before the unit
  (a nodal axis of the counting form over ``shape``), lost the index set: the completions of two rules with equal shapes and different nodes
  were one space. `[M]` at the base of the unit (the probe of the opening, ``m2_draft_base``): 112 of 158 axes of the 13 production spaces and the restricted
  tiers of the 25 angular sums lost their index set under ``counting()``, and ``counting(S_x) == counting(S_z)`` for the polar rule about :math:`x`
  and about :math:`z`. Gates: ``test_a_completion_keeps_the_index_set`` (spec 7.12-c G2: over the 158 axes and a modal head, the completion's index set
  is the original's, ``is`` for a points axis, the form is counting, the stored object is a new object and holds no claim; at least 38 axes carry
  rule points) and ``test_counting_does_not_forget_which_nodes_it_counts`` (G4), both in ``tests/gates/numerics/w1/test_axis_index_set.py``; the
  entry is ERR-131 (ERR-131).
- **The completion drops the claims.** An exactness claim or an invariance group is a claim about the nodes and the weights together, so a measure that
  keeps the nodes and takes other weights keeps neither. G2 asserts that the completed stored object has ``exactness is None`` and
  ``invariance_group is None``, and `[M]` ``tests/gates/cross_method/w1/test_axis_quadrature_objects.py::test_no_attribute_path_from_a_counting_axis_reaches_the_rules_weights`` asserts that no
  attribute path from a counting axis reaches the rule's weights (the property the wrapper design of the opening, which kept the generating
  quadrature beside the counting form, lacked: refuted FOR "how a completion keeps the index set", because it kept the weights too, so only an AST row stood between a reader
  and the old weights).

On the 163 (rule, face) pairs of the face traces, where a direction cosine of the face is zero (73 of 163) the face factor's live dimension is :math:`n - |K|`
(:math:`K` the exact zero set of the face form, the quotiented tangential ordinates) and the live dimension of its completion is :math:`n`; where none is
(90 of 163) both are :math:`n` (`[M]` G2's last clause, green at the base and required to stay so).
A modal head's completion keeps its kind and its layout (``counting()`` of an ``IntervalLegendreBasis(3)`` head had no layout at the base,
G2's modal leg). ``EnergyAxis.with_form`` returns a generic ``Axis`` over the same groups under the form given, and drops the edges and the class, which the
unit records as follow-up D4 of N12.

.. _spaces-axis-restriction:

A restriction is keyed on its parent's index set
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A **restricted** axis (:meth:`Axis.restricted <orpheus.numerics.axis.Axis.restricted>`) is the inclusion of the kept indices :math:`J` into the parent's
index set: its nodes are ``parent.nodes[J]``, its support is the parent's, it declares no fibration (a subset of a rule is not a rule) and makes no
claim, and its form is the principal sub-form of the parent's diagonal. It records its parent in ``Axis.restriction``, a
:class:`~orpheus.numerics.axis.Restriction`: the kept indices and the parent's **index-set key**, ``Axis.index_set_key``, the content digest of
an ``IndexSetKey`` over the parent's parts but its form (:class:`~orpheus.numerics.axis.IndexSetKey`). The key names what was kept and not how it
was weighed. Restriction and completion commute because the pullback of the counting form is the counting form: ``restricted(A).with_form(counting) ==
restricted(A.with_form(counting))``, on 74 of 74 restricted tiers of the 25 angular face sums (``test_restriction_and_completion_commute``, G3;
with the key the full content digest of the parent, 0 of 74 commuted, because the parent's form is in the digest and the completion changes it).

A cut of one face offered to another face's domain is refused by ``TraceRestrictionOperator.onto``, which requires the view to equal the
summand restricted at the view's own indices (`[M]` ``test_a_cut_is_refused_on_another_faces_domain``, G20: on a 2-D box at the four tangential rules
with diamond difference, for each of the 12 ordered pairs of distinct faces and each of the two tiers, 96 of 96 offers refused, 48 by the whole-summand comparison and 48 by the factor's own
kernel refusal where the cut's rows meet the other face's zero cosine). The raw constructor's own check of the parent key, which compared a weighted
digest and so refused the 64 of 96 offers whose faces differ, admits all 96 under the index-set key: the refusal of another face's weighting is ``onto``'s, and
the debt that owns it is ``ELEGANCE-DEBT[guard] #761`` on ``TraceRestrictionOperator.onto``. A mutation that removes ``onto``'s comparison admits 48 of 96.

.. _spaces-axis-digest-record:

What moved in the digests, and how it is gated
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Four changes of unit N12 move the content digest of an axis: a bare axis is points on its finite support (and so carries a support and nodes
it did not report), the hemispheric axis of a diffusion face is points on the typed support ``IndexSet("hemispheres", 2)``, a restricted axis is
keyed on its parent's index set, and a rule that declares a fibration carries it as a ninth part. `[M]` over the 610-axis population (the 536 axes of
the 13 production spaces and the 25 angular sums, and the 74 restricted tiers), the digests of the pre-build variant against the digests of the base: **442 of 610
occurrences move**, by group: the fibration 210 (the axes whose index set declares one, 210 of 610, `[M]` counted on the built tree), bare energy 116 (116 of 116, the 116 axes whose stored object is a ``FormedIndexSet`` and no measure), restricted tiers 74 (74 of 74),
other bare 36 (the cell set and the corner set, 18 of 18 each) and hemispheric 6 (6 of 6); **13 of 13** space names move, because every space has a bare energy axis. The ruling O794-U3 was
posed on 80 moved digests, the variant that kept the bare arm; the 442 is the price of the two later rulings that removed it (Q17) and that made the declaration an identity part (Q15) (ruling Q22 of the
unit records the sizing), and no computed value moves. Which of the 610 occurrences share a digest (285 classes) is unchanged by the unit: the host-independent shadow below.

The instrument is a RECORD, ``tests/gates/numerics/w1/axis_digests_794.json``: the digest of each of the 610 axes and the 13 space names, taken from the pre-build
variant and not from the built tree (a record taken on the built tree would bake in whatever the tree produces, a left-in transitional clause included). The 74
restricted entries were regenerated from the variant with the one change the built key needs (the parent key a content digest of the parts but the form, ruling Q35): 536 of 536 non-restricted entries
unchanged bitwise, 74 of 74 restricted entries changed and equal to the built tree, and the old key patched into the built tree read 0 of 610 differing, so the key's encoding
was the sole difference. Two gates read it. ``tests/gates/numerics/w1/test_axis_digest_record_794.py`` is **host-keyed** (the record's ``host`` key, macOS arm64): the
keys read on every host, the digest values only on the recording host, because the nodes of a level-symmetric rule differ between hosts (:ref:`the level values <discrete-measures-levels-host>`);
``tests/gates/numerics/w1/test_axis_identity_parts.py::test_the_digests_partition_the_610_occurrences_as_the_record_does`` is the host-independent shadow, the partition of the 610
occurrences by digest. The mutation of the first (the support of a bare axis dropped) reddens it on 158 of 610. The typed hemispheric axis is not equal to a two-point ``cells`` axis nor
to a two-point axis of the same label and a ones form (``test_the_digests_are_the_recorded_ones_and_the_kind_separates``).

.. _spaces-generator-not-a-reverse-accessor:

What the stored object is NOT: an axis-to-measure accessor that manufactures
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

CS4b phase S6.0b refused giving :class:`~orpheus.numerics.axis.Axis` a public
accessor that produces a ``DiscreteMeasure`` for every axis
(:ref:`spaces-collapse-pair-refuted`), and the refusal stands. Such an
accessor points axis to measure and must manufacture its output for every
axis that does not store one (a coefficient head, an energy axis under ``NoForm``). ``Axis.formed``
is not that accessor: it is the stored object, whatever it is (a ``DiscreteMeasure`` on a points axis with a diagonal form, a
``FormedIndexSet`` on a coefficient head or under a dense form), and it manufactures nothing; a consumer that needs a quadrature asks the
stored object to be one and otherwise refuses (:func:`~orpheus.numerics.axis.quadrature_refusal`). The axis marginal builds no measure either: it reads
the unit :math:`u` and the metric block :math:`G_k` the axis and its space carry (:ref:`spaces-axis-unit`).

.. _spaces-generator-none-inventory:

.. _spaces-generator-seams:

.. _spaces-generator-gates:

Verification — the gates, by name
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Cite these rather than copying their numbers; each re-measures itself.

.. list-table::
   :header-rows: 1
   :widths: 24 30 46

   * - Claim
     - Gate
     - What a mutation does to it
   * - the stored object is the content, no provenance is excluded
     - ``tests/gates/numerics/test_axis_generator.py``
       ``::TestG1GeneratorIsProvenanceNotIdentity`` (the class keeps its retired name)
     - ``G1a``: two content-equal rules mint one axis. ``G1b``: the quadrature axis and the measure axis of one rule are
       one axis, and the same weights on a finite support with no atoms are another axis. ``G1c``: two rules of equal content are one quadrature.
   * - the digest does not depend on how the axis was minted
     - ``tests/gates/numerics/test_space_of_axes.py``
       ``::test_of_axes_name_is_BLIND_to_the_generator``
     - a mint-dependent part in the content moves the derived name.
   * - the mint reproduces the literal
     - ``tests/gates/numerics/test_axis_generator.py``
       ``::TestG3MintFidelity``
     - pins the threading and the canonicalization; the two sides share
       the weight values (both read the measure's weights).
   * - the four names answer through the space
     - ``tests/gates/numerics/test_axis_generator.py``
       ``::TestG4TheFourNamesAnswerThroughTheSpace``
     - over all five ``Quadrature`` classmethod factories
       (``gauss_legendre``, ``level_symmetric``, ``product``,
       ``folded_product``, ``lebedev``), with the refutation leg that a
       bare measure does not answer ``level_indices``.
   * - the mint is a section
     - ``tests/gates/numerics/test_axis_generator.py``
       ``::TestG8TheMintIsASectionOfTheForgetfulMap``;
       ``tests/gates/cross_method/w1/test_axis_quadrature_objects.py``
     - minting at another shape, or from an object that did not produce
       the axis, reds it; the axis stores the rule's own object.
   * - the one refusal
     - ``tests/gates/numerics/test_axis_generator.py``
       ``::TestG5TheQuadratureRefusalIsOneSpelling``
     - the message carries the axis label, the asker and the class of the stored
       object; its fragments are disjoint from the neighbouring
       ``"axis lookup:"`` refusal; the atomless shipped axes are points on a finite support.
   * - an axis takes no ``kind`` beside its stored object, and each mint implies its kind
     - ``tests/gates/numerics/test_axis_identity.py`` O1, O2, O5
     - an axis constructor accepting a ``kind``, or a mint reporting
       another kind, reds.
   * - the reads of the angular geometry are the declared sites; no origin and no converting spelling survives
     - ``tests/gates/numerics/test_axis_identity.py`` O3;
       ``tests/gates/numerics/w1/test_axis_index_set.py::test_no_origin_and_no_shim_survives`` (G7);
       ``tests/gates/transport/frames/test_harmonic_frame.py`` O4
     - O3 is an AST census of the two spellings (the retired ``case`` on an origin arm, which must be empty, and the support-type reads);
       G7 reads ``dataclasses.fields`` and ``inspect.signature`` of ``Axis`` (not ``hasattr``: ``origin`` was a field with no default, so
       the class never had the attribute) and the names in every file of ``orpheus/`` outside ``orpheus/memo/``, whose ``Origin`` is an unrelated alias of the traced memo. O4: ``HarmonicFrame.for_space`` refuses an axis whose
       stored object is not a direction measure, naming itself.
   * - a completion keeps the index set
     - ``tests/gates/numerics/w1/test_axis_index_set.py``
       ``::test_a_completion_keeps_the_index_set`` (G2) and ``::test_counting_does_not_forget_which_nodes_it_counts`` (G4)
     - ``_counting_factor`` restored to re-declaring the axis from its shape: G2 red on 112 of 158, G4 red.
   * - restriction and completion commute; the cut is keyed on the index set
     - ``::test_restriction_and_completion_commute`` (G3);
       ``tests/gates/cross_method/w1/test_cut_of_another_face.py`` (G20)
     - the key restored to the full content digest: G3 red on 74 of 74; ``onto`` without its comparison: G20 admits 48 of 96.
   * - levels are derived; the platform record is read by arms
     - ``tests/gates/numerics/w1/test_levels_are_derived.py`` (G18)
     - ``fibration`` left out of the content, or a derivation that groups with a tolerance, reds it; each arm has its in-process red.
   * - the digest record
     - ``tests/gates/numerics/w1/test_axis_digest_record_794.py`` (host-keyed) and ``::test_axis_identity_parts.py``
     - the support of a bare axis dropped: red on 158 of 610.
   * - the spatial chain, anchored independently
     - ``tests/gates/numerics/test_space_of_axes.py``
       ``::test_the_spatial_axis_is_minted_through_the_carriers_own_measure``
     - its volumes and centres are hand-derived from the edge list, not
       read back from the mesh.
   * - the rank-:math:`d` seam
     - ``tests/gates/numerics/test_space_of_axes.py``
       ``::test_the_rank_d_spatial_axis_is_generator_less_BY_CONTRACT``
     - the contract row; inverting it is a deliberate act.
   * - the consumers read through the axis
     - the K1 keystone and the closure-mint class named in
       :ref:`spaces-generator-route-gate` (the K2 row, which read the level index through a second route, retired with the stored level structure)
     - a consumer that reads its datum by another path stays green on the
       true axis and fails to move under the decoy.
   * - the angular contract
     - ``tests/gates/sn/angular/test_redistribution.py``
       ``::TestG9TheProtocolDeclaresWhatItsConsumersRead``
     - removing the ``level_structure`` declaration reds it.

The design record of the provenance slot before S7 (the ``generator``
field, its narrowing accessor ``generator_as``, the three answers to the
identity exclusion, the honest-``None`` inventory and the decoy catalogue)
is this page's text at ``main`` commit ``dd17f678``, lines 1002 to 2033
(``git show dd17f678:docs/theory/foundations/spaces.rst``); the design of the five-arm ``origin`` and its section law is this page's text before
unit N12 (``git log -S"spaces-axis-origin" -- docs/theory/foundations/spaces.rst``); the milestones are rows of
:ref:`spaces-development-history`.

.. _spaces-counting-measure-theorem:

The counting-measure theorem on the energy axis
===============================================

The energy factor is the one axis whose measure is not a modelling
choice. It is forced — by the multigroup convention itself — to be the
counting measure, and *that* is why the energy metric is the identity.
This section derives it, states what the derivation buys at the space
layer, and says where the claim's single source of truth lives.

.. important::

   **Single source of truth.** The counting-measure claim
   (:math:`w_g = 1`, not :math:`w_g = \Delta u_g`) is stated, derived
   from Hébert's continuous formulation, and gated on
   :doc:`/theory/foundations/frame` — see
   :eq:`energy-condensation-counting-measure` inside
   :ref:`sn-energy-condensation`, whose verifiable content is the
   rate-preservation gate (a :math:`\Delta u_g` weight breaks it). This
   page does **not** restate that equation. What it owns is the claim's
   *space-layer consequence* — the energy slot is formless and
   its Riesz pair acts with weight one, the counting form of the Euclidean completion
   (:ref:`spaces-formless-identification`), hence :math:`V \cong V^*` isometrically along energy
   and the adjoint there is the plain transpose — and the fact that the
   consequence is now enforced at construction. Edited there, consumed
   here.

Covariant and contravariant: why no width appears
--------------------------------------------------

Write the continuous pairing that every reaction rate is:

.. math::

   r \;=\; \int_0^\infty \sigma(E)\,\varphi(E)\,\mathrm{d}E .

Discretizing splits into two *different* kinds of object, and the whole
theorem is that ORPHEUS discretizes each one in its own natural
variance:

- **The flux components are group INTEGRALS** — covariant, extensive
  quantities:

  .. math::

     \varphi_g \;=\; \int_{E_{g+1}}^{E_g} \varphi(E)\,\mathrm{d}E .

  The bin width is *inside* :math:`\varphi_g`; the stored number is
  "eV-free" and is a member of :math:`V`.

- **The cross sections are flux-weighted group AVERAGES** —
  contravariant, intensive quantities:

  .. math::

     \sigma_g \;=\;
     \frac{\displaystyle\int_{E_{g+1}}^{E_g} \sigma(E)\,\varphi(E)\,
     \mathrm{d}E}
          {\displaystyle\int_{E_{g+1}}^{E_g} \varphi(E)\,\mathrm{d}E} .

  This is a co-vector: it is a functional *on* fluxes, and it lives in
  :math:`V^*`.

Substituting the second definition into a group-by-group sum and
collapsing the denominator against :math:`\varphi_g` gives the pairing
back, **exactly** and with no measure factor left over:

.. math::

   \sum_g \sigma_g\,\varphi_g
   \;=\;
   \sum_g \frac{\int_g \sigma\varphi\,\mathrm{d}E}{\int_g
   \varphi\,\mathrm{d}E}\;\int_g \varphi\,\mathrm{d}E
   \;=\;
   \sum_g \int_g \sigma\varphi\,\mathrm{d}E
   \;=\;
   \int_0^\infty \sigma(E)\varphi(E)\,\mathrm{d}E
   \;=\; r .

That identity is the theorem. The two variances were *chosen* so that
the discrete pairing is the continuous integral with **weight one**;
introducing a lethargy width :math:`\Delta u_g` would double-count the
width and break rate preservation
(:eq:`energy-condensation-counting-measure`). Lethargy is the node
*coordinate*, never the *weight*.

.. note::

   **This is the spatial axis's exact opposite, and the contrast is the
   fastest way to remember which is which.** A spatial flux
   :math:`\phi_i` **is a density** — it was never integrated over the
   cell — so pairing it against a cross section requires the geometric
   volume measure :math:`V_i`
   (:eq:`sn-homogenization-fine-rate`). An energy flux
   :math:`\varphi_g` **is already an integral**, so pairing it requires
   nothing. Same equation, opposite measures, and the difference is
   entirely in which variance the discretization chose. Getting this
   backwards is the classical missing-width / double-counted-width bug
   in group-constant generation.

What the theorem buys at the space layer
-----------------------------------------

Three statements, each a direct consequence:

#. **The energy slot has no form; its Riesz pair acts by the counting form** :math:`I_{n_g}`. Not "defaults to",
   not "is conventionally taken as" — *is*, by the argument above. In
   axis vocabulary: the energy factor's ``form`` is ``NoForm``, and the counting measure is the form of
   the completion :math:`E(V)` (``V.euclidean()``). A verb that needs the form of the energy slot
   (``flat``, ``flat_on``, ``norm``) refuses on :math:`V` and is posed on :math:`E(V)`
   (:ref:`spaces-formless-window`).
#. :math:`V \cong V^*` **isometrically along energy.** The Riesz map on
   that factor is the identity, so the distinction between a flux
   (:math:`V`) and a cross section (:math:`V^*`) is carried entirely by
   the *role*, never by a metric that would have to be applied to move
   between them.
#. **The adjoint along energy is the plain transpose.** Since
   :math:`A^\dagger = G^{-1} A^{\mathsf T} G`
   (:doc:`/theory/foundations/operator_adjoint`) and the counting form :math:`G_E = I` of the completion,
   the Hilbert adjoint and the Euclidean transpose coincide *on that
   factor*. This is why the energy-only operators of the homogeneous
   solver could be bound to a real space with **no value motion at
   all** — see :ref:`spaces-development-history`.

Construction enforces it
-------------------------

The theorem is not left as prose for a future contributor to violate.
:class:`~orpheus.numerics.axis.EnergyAxis` **carries no weights at
construction**: it stores the points of its groups under ``NoForm``, fixed at construction, so a
``weights=`` or ``form=`` keyword is a ``TypeError``; a deliberately
non-physical weighted toy must use a generic
:class:`~orpheus.numerics.axis.Axis`, which is exactly what the
``.H``-sensitivity control in the CS1 battery does. Both constructors —
:meth:`EnergyAxis.of_edges <orpheus.numerics.axis.EnergyAxis.of_edges>`
and :meth:`EnergyAxis.synthetic
<orpheus.numerics.axis.EnergyAxis.synthetic>` — mint the same ``NoForm`` origin.
``of_edges`` takes the boundary energies alone, so the numerics axis names
nothing in the data layer; a group structure is read as an axis by its own
view, :meth:`EnergyGrid.as_axis <orpheus.data.energy_grid.EnergyGrid.as_axis>`,
which lives in data beside the grid's measure and basis views (layer_dag.md
P2, 2026-10).
The axis is also ``NODAL`` and rank-1 by construction, both refused
otherwise.

.. _spaces-form-only-on-a-modal-axis:

A form is positioned only on a Modal axis
-----------------------------------------

Refusing weights on the energy axis closed one door to a second energy
measure and left another open until the space-membership unit U2a
(``[LANDED 138f7d02]``, 2026-10-30; plan
``.claude/plans/space_membership_covector_gauge.md``, the test-architect's
specification ``scratch/membership_covector/spec/spec.md`` §U2.1). An
axis-built space then admitted, beside its axes, the positioned OVERLAY of dense
forms (retired at N04, :ref:`spaces-metric-three-sources`): one entry per axis, a dense
Gram on a block whose axis carries no explicit weights. Until U2a the
door, ``_require_positioned_over`` (retired with the overlay), read
"carries no explicit weights" as "carries no measure", and the two are
different statements: a NODAL axis with the counting form carries the
counting measure, :math:`w_i = 1`, which is exactly what the theorem
above says the energy axis carries. A dense form beside it was a second
metric source on one block, and nothing refused it.

**The leak, measured.** `[M]` 2026-10-30, re-run by the archivist on the
parent of U2a (``d362f02f``, a detached worktree) and on the U2 tip: a
cross-section space of 2 synthetic groups (the counting energy axis) times
3 cells of volumes :math:`[1, 2, 3]`, with the dense form
:math:`G_E = \begin{pmatrix} 2 & 0.5 \\ 0.5 & 1 \end{pmatrix}` positioned
on the energy block, :math:`\sigma = \mathbf 1` and
:math:`\varphi = [[1, 2, 3], [4, 5, 6]]`. The construction was admitted on
the parent, and the space's own pairing read

.. math::

   \langle \sigma, \varphi\rangle_V
   \;=\; \sum_i V_i\, \sigma_{\cdot i}^{\mathsf T} G_E\, \varphi_{\cdot i}
   \;=\; 1(8.5) + 2(12.5) + 3(16.5) \;=\; 83 ,

while the reaction rate of the same cross section, which sums the groups
with weight one, read
:math:`\sum_i V_i \sum_g \sigma_{gi}\varphi_{gi} = 1(5) + 2(7) + 3(9) = 46`.
Both numbers are correct readings of a legal object, and they disagree,
because the space had two metrics on its energy block and each consumer
read a different one. No production space carried such a form (the
census below), so the defect was latent; it is catalogued as
**ERR-121** (:ref:`theory-verification-error-catalog`).

**The rule.** A form is a Gram on expansion COEFFICIENTS, so it is
positioned only on an axis whose kind is
:class:`~orpheus.numerics.axis.Modal`. On a modal axis the coordinates are
coefficients and the Gram is their metric; on a nodal axis the
coordinates are values at nodes and the axis's measure (the counting
measure when ``weights=None``) is their metric, so a form there is a
second source. The predicate is read from ``Axis.kind``, a closed sum,
and needs no new field. Production is unaffected: the production dressing
of a dense-Gram frame (``frame_faces._parseval_dressed``, reached through
:func:`~orpheus.numerics.frame_faces.basis_space`) makes the head axis
a frame head (:meth:`Axis.of_frame <orpheus.numerics.axis.Axis.of_frame>`), whose kind is Modal (:ref:`spaces-moment-head-axis-built`).
On the U2 tip the leak's construction raises ``ValueError`` naming the
counting measure (the same probe, run with and without ``-O``: the check
is a construction guard, not a ``__debug__`` one).

**The census the rule rests on.** `[M]` 2026-10-30, the test-architect's
overlay census (``battery/run_overlay.sh`` under the specification's
directory: the door wrapped by an in-process plugin over the 31 test
files that touch dense metrics plus the energy-overlay control, 1264
passed), every admitted positioned form recorded with its axis:

.. list-table:: The 137 admitted positioned forms before U2a, by axis
   :header-rows: 1
   :widths: 40 12 48

   * - Axis class / origin / kind
     - forms
     - where
   * - ``Axis`` / ``FromFrame`` / Modal
     - 108
     - production ``_dressed`` (the frame-dressed heads), through 11 test
       files and 6 module-level constructions
   * - ``Axis`` / ``Declared`` / NODAL (counting)
     - 20
     - synthetic dense-form fixtures of three test files
   * - ``Axis`` / ``Declared`` / Modal
     - 7
     - synthetic coefficient heads of three test files
   * - ``Axis`` / ``FromBasis`` / NODAL
     - 1
     - one hand-dressed test space in ``test_frame.py``
   * - ``EnergyAxis`` / ``Declared`` / NODAL
     - 1
     - the leak's control (83 against 46)

The rule reclassifies 22 of the 137 (the NODAL rows), 0 of them in
production. Two predicates were rejected, each for a structural reason:
refusing a form on ``EnergyAxis`` alone closes the observed leak and
leaves every other counting axis open to the same two-source defect (1 of
the 22); refusing every form whose axis is not ``FromFrame`` (29 of 137)
makes provenance decide admissibility, while an axis's ``origin`` was
deliberately excluded from its identity (:ref:`spaces-axis-identity`; the
census is dated, and the ``origin`` slot and its arms it names are retired).
The 20 Declared-NODAL fixtures were re-posed on a declared Modal axis
with unit :math:`e_0` (a synthetic coefficient head, which is what they
modelled); ``test_space_of_axes.py``'s three-source row inverted its
counting leg into a refusal and gained a Modal admitted leg; the
hand-dressed ``test_frame.py`` space now dresses through the production
mint. `[M]` the U2a commit: 218 rows red before the re-poses, every one a
dense-form fixture, and 1468 passed after.

**Gate.** ``tests/gates/numerics/test_overlay_is_a_form_on_a_modal_block.py``:
a form on the counting energy axis is refused (it carries
``@pytest.mark.catches("ERR-121")``), a form on a declared counting nodal
axis is refused, a form on a Modal axis is admitted and is the block's
metric (against a hand-spelled bilinear), and the production dense
dressing is admitted (the positive control: a predicate that refused
every form reddens it). `[M]` 2026-10-30, the archivist's arm: the door
re-dropped to the pre-U2a predicate in-process (``python -O``) reddens the
two refusal rows and leaves the two admission rows green.

.. _spaces-energy-grid-is-a-mesh:

EnergyGrid is a 1-D mesh in energy
-----------------------------------

The reading that makes the energy axis a *member of the same family* as
the spatial one, rather than a special case:

.. list-table::
   :header-rows: 1
   :widths: 26 34 40

   * - Mesh concept
     - In energy
     - Carrier
   * - cells
     - the groups
     - ``shape = (ng,)``
   * - faces
     - the group boundaries
     - ``edges`` (``ng + 1`` values)
   * - the mesh-overlap map
     - condensation (fine → coarse)
     - :meth:`EnergyGrid.overlap_to
       <orpheus.data.energy_grid.EnergyGrid.overlap_to>`
   * - a one-cell mesh
     - the one-group member
     - :math:`\bar\sigma` still needs its edges and its weighting
       spectrum

Edges follow the canonical fast-first convention — strictly
DESCENDING, group ``0`` the fastest
(:ref:`canonical-group-convention`). The invariant is checked once, in
:class:`~orpheus.data.energy_grid.EnergyGrid`'s own construction, and
deliberately not re-checked on the axis.

Two consequences of the faces reading are worth stating explicitly,
because both were design forks:

- **Identity is** :math:`n_g` **plus the edges' CONTENT.** Not the
  ``EnergyGrid`` object. ⚠ ``Mixture.energy_grid`` mints a FRESH
  ``eq=False`` grid on every access, so ``is`` and ``==`` are both
  ``False`` for two reads of one mixture; an axis identity keyed on grid
  object identity would make two mints from one mixture disagree inside
  a single legitimate solve. The axis reads ``edges.tobytes()``.
- **A synthetic axis is NOT a from-grid axis.** ``synthetic(ng)`` is the
  honest spelling for a fixture or library that declares a group COUNT
  with no boundary energies — `[M]` every shipped ``get_mixture`` pair
  has ``eg is None``, so this is the common case, not the exotic one.
  Same index set, no partition data: a different axis.

.. _spaces-vv-collapse-hook:

The :math:`V` / :math:`V^*` collapse hook (declared, not yet built)
-------------------------------------------------------------------

The counting theorem has a sequel the axis is *recording data for*, and
this page declares it now so the eventual implementation is checked
against a stated contract rather than invented:

- **Condensation acts as a plain SUM on** :math:`V`. Integrals add:
  :math:`\Phi_G = \sum_{g \in G}\varphi_g`
  (:eq:`energy-condensation-coarse-flux`).
- **Condensation acts as a flux-weighted AVERAGE on** :math:`V^*`.
  Averages re-weight:
  :math:`\Sigma_G = \sum_{g\in G}\varphi_g\Sigma_g \big/
  \sum_{g\in G}\varphi_g`
  (:eq:`energy-condensation-vector-collapse`).
- **Collapse adjoint-consistency IS precisely that pair being mutually
  adjoint** under the counting pairing. Rate preservation
  (:eq:`energy-condensation-rate-preservation`) is what that
  adjointness says in physics vocabulary — which is why the corpus
  reads condensation as a Petrov-Galerkin projection rather than an
  averaging recipe (:ref:`sn-energy-condensation`).

.. warning::

   **This is a DECLARATION, not shipped machinery.** The pair above is
   what the group structure recorded on
   :class:`~orpheus.numerics.axis.EnergyAxis` exists to feed; the
   morphisms themselves are scheduled for a later phase / campaign 2
   (⚠ this row read "S7" until 2026-08-24: a bare plan-internal step
   number, and it COLLIDES with campaign 1 CS4b's own step S7, which
   landed that day and built none of this — trust the tree, not the
   number), and the condensation that ships today
   (:meth:`Mixture.condense
   <orpheus.data.macro_xs.mixture.Mixture.condense>`,
   :meth:`Solution.condense <orpheus.sn.solution.Solution.condense>`)
   does not route through an axis. Do not read this section as a
   description of a code path.


.. _spaces-metric-object:

The metric is an OBJECT: three sources, one resolution
======================================================

Everything above treats a space's metric as a **measure** — a weight per
index, stored per axis, applied by broadcasting. That is the right object
for a *measure*, and it is not the general object. A discrete Hilbert
space's metric is a symmetric positive-semi-definite **bilinear form**

.. math::

   \langle x, y\rangle_G \;=\; y^{\mathsf T} G\, x ,
   \qquad G = G^{\mathsf T},\quad G \succeq 0 ,

and nothing in that definition makes :math:`G` diagonal. Until campaign 1
phase **P7** (2026-08-30) the tree could spell exactly two realizations,
both of them a thing that is *multiplied* into the element — a broadcast
weight array (the Hadamard product :math:`G\odot x`) and the per-axis
factor measures of an axis-built space — so a form with off-diagonal
structure was **unspellable at every level**, not merely unimplemented.
P7 makes the metric a thing that is **applied**: a typed
:class:`~orpheus.numerics.metric.HilbertMetric` family owned by the
space, of which the Hadamard weight is the diagonal special case it
always was.

.. admonition:: Why this is a foundations concern and not a frame detail
   :class: tip

   Two independent consumers demanded the same missing primitive, which
   is what promoted it from a loose end to a layer:

   - a **spherical-harmonic frame on a rule that does not integrate its
     products exactly**, whose measured discrete Gram couples the modes,
     so no diagonal metric satisfies Parseval on it
     (:ref:`frame-parseval-dense-arm`). `[M]` 2026-10-18 on
     ``frame_faces.angular_frame(folded_product(4, 4), 2)`` the live block's largest
     off-diagonal is 1.000 of the Cauchy–Schwarz scale. The frame that
     first demanded the primitive was the slab one, whose density was
     ERR-080's signature and went with its repair (#429); and
   - the **curvilinear multi-moment cell mass** :math:`M/V`, whose true
     value at a spherical pole cell is
     ``[[1, 0.5], [0.5, 0.4]]``
     — dense *and* cell-dependent.

   Only the first is closed by P7, and the reason is measured rather
   than asserted: see :ref:`spaces-metric-not-on-the-axis` below.

.. _spaces-metric-three-sources:

One source per arm, and the three it replaced
---------------------------------------------

Each arm of ``FunctionSpace`` has ONE source of its metric, and a space stores no metric of its own. A
:class:`~orpheus.numerics.space.TensorSpace` reads it off its factors: the Kronecker product of their forms, applied one slot at
a time in slot order and never materialised (:ref:`spaces-tensor-of-factors`). A
:class:`~orpheus.numerics.direct_sum.DirectSumSpace` reads the block-diagonal metric of its summands, and each metric verb acts summand by summand
through the summand's own verb.

.. list-table:: Where the metric lives
   :header-rows: 1
   :widths: 20 34 46

   * - Arm
     - Realization
     - What it carries
   * - :class:`~orpheus.numerics.space.TensorSpace`
     - one ``FactoredMetric`` entry per slot: the factor's induced form
       (:class:`~orpheus.numerics.metric.DiagonalMetric`, :class:`~orpheus.numerics.metric.DenseMetric`,
       :class:`~orpheus.numerics.metric.DualMetric`, or :class:`~orpheus.numerics.metric.NoForm` on a formless slot, which the walk skips), each applied
       on its own index block (CS4c step 6 item 6.2c-i, 2026-09-08, for the diagonal arm)
     - Every tensor space. A diagonal measure, a dense Gram (the frame's Parseval-dressed head on a dense-Gram frame,
       :ref:`spaces-moment-head-axis-built`; `[M]` **17 of 75** shipped (rule, :math:`L`) rows measure ``DENSE``, **2 of them at**
       :math:`L \le 2`, so this is a shipped path, not a corner) and the energy slot's absence of a form all live in the factor.
   * - :class:`~orpheus.numerics.direct_sum.DirectSumSpace`
     - the block-diagonal metric of the summands: ``apply_metric`` and ``apply_inverse_metric`` take the typed element or the flat coordinates, and
       ``inner_product`` and ``norm`` the typed element, each summand answering through its own verb
     - A dense-metric summand flows through a sum with no change at the level of the sum.

The three metric verbs, :meth:`~orpheus.numerics.space.FunctionSpace.apply_metric`,
:meth:`~orpheus.numerics.space.FunctionSpace.apply_inverse_metric` and
:meth:`~orpheus.numerics.space.FunctionSpace.inner_product`, are declared on the base and answered by each arm from its own source; no
verb resolves a source first and delegates to what it returns.

**What it replaced.** Until N07 the page resolved three sources in order: a ``metric`` object on the legacy named leaf, the leaf's
dense ``inner_product_weights`` array (resolved to a :class:`~orpheus.numerics.metric.DiagonalMetric` once per space, in ``_resolved_metric``, whose
arithmetic was operation for operation the arms that used to live inline), and the Euclidean default of a leaf holding neither. The leaf was a
space built from a name, a shape and those two optional fields, with no factors. N07 retired it for three reasons, each a measurement of the tree
before the deletion (the specification of the unit, section 6.8, and its scripts). After N06 the only class that still built a leaf was the dual
class, and the dual became a verb of each arm (:ref:`spaces-dual-space`), so nothing minted one. The three construction guards that kept the two
fields from being occupied together had no constructible witness on any space. And a leaf had no factor labels, so every verb that addresses a
factor (the flip by label, the axis verbs) had to refuse it by a branch of its own. The metric over every slot of a tensor space is now
``TensorSpace._whole_metric``, the typed :class:`~orpheus.numerics.metric.FactoredMetric` of the factors, which is what ``_resolved_metric`` returned
on a tensor space. Until N04 an axis-built space was a further source, with a positioned overlay of forms beside its axes; the factor now carries the
stated form of its axis (a dense form on an axis of a declared index set included), so the overlay, and the identity key that listed it, were gone before the leaf was.

**Exclusivity was a construction guard with three pairwise arms**
(``axes``/``weights``, ``axes``/``metric``, ``weights``/``metric``), and
the restructuring was not cosmetic; the two arms that named ``axes`` left with N04 (a tensor space carries no weights and no metric field), and the
last arm, which guarded the leaf, left with the leaf at N07, when no space had two sources to occupy at once. Before P7 the check sat *behind* an
``if self.axes is None: return`` early exit, so the
``(weights, metric)`` arm was **structurally unreachable** — a guard arm
with no possible witness (``vv-principles`` #17's granularity trap, in
its purest form: the guard would have been mutated as a unit and
certified by whichever arm the suite happened to reach). Each arm
carried its own gate when it was added.

.. warning::

   **The flip found a whole subclass family standing outside the
   construction contract.** All three
   :class:`~orpheus.numerics.space.FunctionSpace` subclasses that
   defined their own ``__post_init__`` at P7 —
   ``SphericalHarmonicSpace`` (retired at S7), the since-retired
   ``SpatialMomentSpace``, and
   ``AngularFaceTraceSpace`` (deleted since)
   — **overrode without chaining**, so *every* base construction guard
   (not only the new one) had been silently opted out of since each
   subclass was written. All three were made to call
   ``super().__post_init__()`` first, and the rule held as the family
   changed. `[M]` 2026-10-22, a runtime walk of
   ``FunctionSpace.__subclasses__`` after importing every ``orpheus``
   module: 3 of the 10 subclasses define ``__post_init__``
   (``DualSpace``, ``DirectSumSpace``, ``AngularFaceTraceSpace``), and all
   3 call ``super().__post_init__()``. `[M]` 2026-11-29, the same walk after the six legacy trace and radial
   space classes were deleted: 3 subclasses of ``FunctionSpace`` (``TensorSpace``, ``DirectSumSpace`` and the dual leaf class), and all 3 define
   ``__post_init__``. `[M]` 2026-12-06, the same walk at the N07 tip (every ``orpheus`` module outside ``derivations`` imported): 2 subclasses,
   ``TensorSpace`` and ``DirectSumSpace``, both defining ``__post_init__``, and a third class is refused when it is defined
   (``tests/gates/numerics/w1/test_closed_on_two_arms.py``). The family surfaced only because the
   first dressing attempt left the
   spherical-harmonic basis's continuum weights in the field *beside*
   the new metric object and nothing refused it — the two-source illegal
   state was representable exactly where the guard was supposed to live.
   This is the standing argument for making a guard's own arms
   individually falsifiable: the arm that has no witness is the arm that
   is not running.

.. important::

   **⚠ No space has a weights slot, so an empty one cannot be read as "Euclidean".**
   ``inner_product_weights`` and ``metric`` raise ``AttributeError`` on both arms and on their duals
   (``tests/gates/numerics/w1/test_base_and_legacy_fields_refuse.py``); a tensor space carries its metric as the forms of its factors and a
   direct sum as its summands'. Read a space's behaviour through
   :meth:`~orpheus.numerics.space.FunctionSpace.inner_product`. Until N07 the slot existed on the legacy leaf, where
   ``inner_product_weights is None`` described only the *diagonal source* of the leaf and no longer implied Euclidean, and this page
   recorded the production exposure so that the hazard was not over-read: `[M]` 2026-09-07, after item 6.2a, of the **221** lines across
   **57** files in ``orpheus/`` + ``tests/`` that named the slot, **28** carried an ``is None`` / ``is not None`` spelling (prose included)
   and only **four** were production BRANCHES, all inside ``space.py``: the two arms of the exclusivity guard, the resolution in
   ``_resolved_metric``, and, fourth since 6.2a, the dense-slot-leaf arm of the tensor product's factored builder, which positioned a
   hand-built factor's weights as a :class:`~orpheus.numerics.metric.DiagonalMetric` on that factor's block. (That count read *"198 lines across
   52 files … 20 are* ``is None`` / ``is not None`` *branches and only three are production"* until then; the fourth was a change of
   SPELLING, not of exposure: the pre-6.2a builder funnelled both a dense-slot leaf and an axis-built factor through one local ``w is not
   None`` test, the latter via the densifier, where the arms were then separate and the densifier gone.)

.. _spaces-metric-diagonal:

Is the metric diagonal? One verb, answered by each realization
--------------------------------------------------------------

A consumer that needs **node weights** cannot use a form it can only
apply: a frame's measure on a subset of the coordinates, such as the
kernel gauge's summands (:eq:`kernel-gauge-section`), needs the number
:math:`G_{nn}` on each coordinate, and that number exists only when the
form is diagonal.  :meth:`HilbertMetric.diagonal
<orpheus.numerics.metric.HilbertMetric.diagonal>` ``(shape)`` answers the
question and returns the weights in one call: :math:`G\mathbf 1` over
elements of ``shape`` when :math:`G` is diagonal, ``None`` otherwise.  A
diagonal form is determined by its action on the constant, so the
diagonal is ``apply`` of ones, exact (each entry is a product with
``1.0``).  The base answer is ``None``, meaning *not known to be
diagonal*, and each realization that is diagonal says so by overriding
it:

.. list-table:: ``diagonal(shape)`` per realization
   :header-rows: 1
   :widths: 30 70

   * - realization
     - answer
   * - :class:`~orpheus.numerics.metric.DiagonalMetric`
     - its weights extended to ``shape``
   * - :class:`~orpheus.numerics.metric.FactoredMetric`
     - :math:`G\mathbf 1` iff every block is Euclidean or diagonal, else
       ``None``
   * - :class:`~orpheus.numerics.metric.DualMetric`
     - :math:`G^{+}\mathbf 1`, the primal's pseudo-inverse (zero where
       the primal weight is zero, :ref:`spaces-metric-moore-penrose`), iff
       the primal is diagonal, else ``None``
   * - :class:`~orpheus.numerics.metric.DenseMetric`
     - ``None`` (the base answer)

:meth:`FunctionSpace.metric_diagonal
<orpheus.numerics.space.FunctionSpace.metric_diagonal>` forwards the
question to the space's resolved metric over the space's ``shape``, and
reads all ones on a Euclidean space.  The two composite spaces override
it: :class:`~orpheus.numerics.direct_sum.DirectSumSpace`
concatenates the interior's and the trace's diagonals, and
:class:`~orpheus.numerics.direct_sum.DirectSumSpace` its members', each
in its flat layout, and each returns ``None`` if any block does.  The
kernel gauge reads its metric only through this verb, so a dual space,
whose metric is a :class:`~orpheus.numerics.metric.DualMetric` over a
diagonal primal, is admitted there.

.. _spaces-metric-moore-penrose:

The Moore–Penrose doctrine, extended from a reciprocal to a matrix
-------------------------------------------------------------------

:meth:`HilbertMetric.apply_inverse
<orpheus.numerics.metric.HilbertMetric.apply_inverse>` is the
**pseudo**-inverse :math:`G^{+}` — the reciprocal on the metric's range,
zero on its kernel — for every realization. On the diagonal arm this is
the doctrine the tree has carried since the trace-metric work (a
tangential ordinate with :math:`|\Omega\cdot n| = 0` has weight zero and
must map to zero, not to infinity). The dense arm extends it unchanged,
and there it is **not a convenience: it is the only thing that exists.**

`[M]` 2026-10-18 on ``frame_faces.angular_frame(Quadrature.folded_product(4, 4), 2)``,
the mirror-even spherical harmonics on :math:`S^2/\sigma_y` and the
smallest of the three dense angular heads production builds (the
frame-bridge census of 2026-10-18), the discrete Gram is :math:`15\times15` with **6 live diagonal slots and rank 5**. Its
singular values are :math:`4\pi = 12.566,\ 4.189,\ 4.189,\ 2.513,\
2.513` and then round-off (the largest :math:`2.7\times10^{-16}`, sixteen
orders below the smallest genuine mode). The dropped mode is structural,
not small: its singular vector, a combination of two :math:`\ell = 2`
columns, annihilates the evaluation table on the rule's 8 nodes
(:math:`\|Av\|_\infty = 2.8\times10^{-16}`), so the rule cannot tell those
two harmonics apart. :func:`numpy.linalg.inv` raises there;
:class:`~orpheus.numerics.metric.DenseMetric` returns the object Parseval needs, the exact inverse with the declared kernel zeroed. The other two
dense heads are singular too: ``frame_faces.angular_frame(folded_product(4, 4), 4)``,
:math:`45\times45` with 15 live slots and rank 8, and
``frame_faces.angular_frame(product(4, 8), 4)``, :math:`45\times45` with 25 live slots
and rank 23. (Probes ``scratch/metric_docstring/probe_flagship.py``,
``probe_kernel.py`` and ``probe_theory.py``, numpy 2.4.4. Until the
ERR-080 repair of 2026-09-02 the example here was the slab
``frame_faces.angular_frame(gauss_legendre(8), 2)``, 5 live slots and rank 4; that
frame's Gram is now diagonal, :math:`3\times3` and rank 3.)

Three construction choices in
:class:`~orpheus.numerics.metric.DenseMetric` are worth their reasons:

#. **The rank is declared, never read from a cutoff.** The constructor
   takes a ``kernel`` declaration
   (:class:`~orpheus.numerics.declaration.Coord` of the form ``Coord(K, ())``
   or a :class:`~orpheus.numerics.declaration.Spanned`): ``Coord(K, ())`` for a
   full-rank form and a ``Spanned`` of the kernel's dimension otherwise,
   and the rank is :math:`K` minus that dimension. The inverse face zeroes
   exactly that many of the smallest singular values and reads no
   tolerance, so a legal Gram whose smallest eigenvalue is
   :math:`2\times10^{-12}` is inverted and the ``kernel`` it was declared
   with is part of the form's identity. The only rank *rule* in the tree is
   the frame's own, ``FRAME_GRAM_RANK_RTOL = 10^{-12}`` in
   :mod:`orpheus.numerics.frame`, which counts the singular values of
   a frame's Gram at or below that fraction of the largest and declares
   the count through ``frame_gram_kernel``. `[M]` on the frame-built Grams
   the dropped singular values are at most :math:`2.3\times10^{-16}` of the
   largest and the kept ones at least :math:`1.6\times10^{-2}`, four orders
   from the rule on both sides, so the rule separates a structural kernel
   from a genuine range with a wide margin.
#. **The inverse is one hermitian decomposition.** The body
   ``_exact_inverse`` reads :math:`G = U\Sigma V^{\mathsf T}` once through
   ``numpy.linalg.svd(..., hermitian=True)`` and returns
   :math:`V\Sigma^{+}U^{\mathsf T}`, with :math:`\Sigma^{+}` the
   reciprocals of the kept values and zero on the declared kernel. The
   decomposition is hermitian because it makes the factorisation cut on
   the symmetric eigenproblem, which keeps the inverse symmetric to
   round-off: `[M]` 2026-10-18 over six dense frames the same call
   *without* the hermitian declaration returns a matrix whose asymmetry
   :math:`\max|M - M^{\mathsf T}|` ranges from :math:`4.6\times10^{-17}` to
   :math:`1.75\times10^{-15}`, against at most :math:`6.9\times10^{-17}`
   with it. Both faces come from this one body: a form that states the
   symmetrised Gram at ``face = GRAM`` (the Parseval form of a frame) derives
   :math:`G^{+}` from it and keeps the symmetrised Gram as the ``gram`` face,
   and a form that states a matrix at ``face = METRIC`` derives the second
   face from the matrix as stored. The stated matrix and its face are content,
   so the same form stated as :math:`G^{+}` and stated as :math:`G` are two values.
#. **The Moore-Penrose identities are a property, not an admission.** No
   supplied-inverse path exists, so an inconsistent :math:`(G, G^{+})`
   pair cannot be built, and the identities
   :math:`G G^{+} G = G`, :math:`G^{+} G G^{+} = G^{+}` and the symmetry of
   :math:`G^{+}G` are asserted on the 21 Grams of the bit-identity harness
   by a gate instead of being checked at run time.

The type refuses an **asymmetric** matrix (an asymmetric form is not an
inner product: producers symmetrise, the type does not; the threshold is
the module constant ``_DENSE_METRIC_SYMMETRY_RTOL``, tagged as debt until
a Gram producer returns an exactly symmetric type), a ``kernel`` declared
on another dimension, a non-empty ``Coord`` or an ``Ann`` as the kernel
(the decomposition drops the smallest singular directions, so a named
index could disagree with them), and, in a build that keeps
``__debug__``, a kept direction whose eigenvalue is not positive. That
last check is a misuse check on the raw constructor and not a guarantee, and
it is not a rank detector: it sees the sign of a round-off eigenvalue only.
`[M]` 2026-11-24 (macOS arm64, numpy 2.4.4, Accelerate; both construction
doors read the same) over the 14 deficient Grams of the bit-identity harness,
each declared one dimension short: with ``__debug__`` 6 of 14 are refused and
8 of 14 accepted, the computed inverse reaching
:math:`\max|G^{+}| = 3.3\times10^{15}`; under ``python -O`` 14 of 14 are
accepted, 13 with a finite inverse up to :math:`1.6\times10^{32}` and 1 with
non-finite entries. Which Grams are refused is the sign of a round-off
residue and is a property of the host. A frame's Gram is positive
semi-definite by construction and its declaration comes from
``frame_gram_kernel``, so the formal path does not rely on it; under
``python -O`` a kept exact zero divides by zero.

.. _spaces-metric-parseval-theorem:

Parseval is a THEOREM for any Gram, singular or not
----------------------------------------------------

The pseudo-inverse is not a graceful degradation of the invertible
story; it is what makes the story *general*. For a band-limited field
:math:`\psi = S_0 c` the analysis face returns the **covariant** moments
:math:`\varphi = M\psi = Gc` identically
(:eq:`frame-analysis-is-the-gram`, pure algebra). Measuring those
moments under :math:`G^{+}` and using the first Penrose identity
:math:`G G^{+} G = G`:

.. math::
   :label: spaces-pseudo-inverse-parseval

   \|M\psi\|^2_{G^{+}}
   \;=\; (Gc)^{\mathsf T} G^{+} (Gc)
   \;=\; c^{\mathsf T}\bigl(G G^{+} G\bigr) c
   \;=\; c^{\mathsf T} G\, c
   \;=\; \|S_0 c\|^2_W .

.. (vv-status rationale) A representational identity: it derives the
   Parseval isometry (:eq:`frame-parseval-isometry`, whose SSOT is
   :ref:`frame-parseval-metric` on the frame page) for a SINGULAR Gram
   by substituting the first Penrose identity. No flux, no eigenvalue,
   no discretization error — the metric-object layer's statement of a
   claim the frame page owns in the frame register. The verifiable
   content is the DenseMetric law battery
   (``tests/gates/numerics/test_dense_metric.py``, hand-derived literals in
   exact binary fractions plus the range-projector leg) and, on the
   frame side, the six-mechanism dense dressing gate, the isometry
   gate's three dense rows, and the wrong-metric discriminator
   (``tests/gates/numerics/test_frame.py``).
.. vv-status: spaces-pseudo-inverse-parseval documented

.. no-implementation:: spaces-pseudo-inverse-parseval
   :kind: identity

   **Nothing implements this.** Both sides are computed — the left by
   :meth:`FunctionSpace.inner_product
   <orpheus.numerics.space.FunctionSpace.inner_product>` on the frame's
   dressed coefficient space, the right by the same verb on the measure
   space — and no line in production forms the comparison. That is the
   point: the equality is what lets the dressing be a one-line
   ``replace`` rather than a bespoke correction. It is *measured* by the
   Parseval isometry gate.

The identity holds because :math:`G G^{+} G = G` is one of the four
Penrose conditions, true by definition of the pseudo-inverse — no
hypothesis about rank, conditioning or invertibility enters. `[M]`
2026-10-18 on ``frame_faces.angular_frame(folded_product(4, 4), 2)``
(``scratch/metric_docstring/probe_theory.py``) the residual is
:math:`\max|G G^{+} G - G| = 1.78\times10^{-15}` absolute, which is
:math:`1.41\times10^{-16}` relative to :math:`\max|G| = 4\pi`, and
:math:`1.71\times10^{-16}` in the Frobenius ratio. Name the norm when
quoting it: the absolute figure is an order larger only because
:math:`\max|G|` is :math:`4\pi`.

.. _spaces-metric-one-spelling:

The metric's inner product has ONE spelling, and that is a bit-identity contract
--------------------------------------------------------------------------------

:func:`~orpheus.numerics.space.contract` applied to the flat of the first operand
is ``float(np.sum(self.apply(x) * y))`` — :math:`\sum (Gx)\odot y` — for
**every** realization: the inner product of two members of one space (``HilbertMetric.pairing`` is retired and its body is the one body of
:ref:`spaces-one-contraction`). (The contraction of a covector with a member, whose form was
applied at the covector's mint, is another body, ``Covector.evaluate``, which :ref:`spaces-pairing` pairs with the form leg; the two are different morphisms.) Two reasons,
both load-bearing:

**Bit-identity with the legacy path.** The pre-P7 diagonal spelling was
``np.sum(w * x * y)``, which Python evaluates left-to-right as
``(w*x)*y``; ``DiagonalMetric.apply(x)`` *is* ``w_b * x``, so routing
the shipped diagonal path through the family preserves the reduction
tree exactly. The obvious alternative — densify and matmul,
:math:`y^{\mathsf T}(\operatorname{diag}(w)\,x)` — is **not** the same
program. `[M]` 40 seeds :math:`\times` 500 draws at :math:`n = 15`, the
two spellings disagree bitwise on **60.4 %–69.8 %** of draws, with the
worst gap ranging over **46–16 384 ULP** (relative
:math:`9.2\times10^{-15}`–:math:`2.1\times10^{-12}`) across seeds.
Note which half of that is publishable: the *fraction* is a stable
property of the arithmetic (two different reduction trees disagree on
about two draws in three), while the *ULP gap* is unbounded wherever the
sum nearly cancels and must never be frozen into a docstring or a gate
band. What the measurement licenses is the structural claim: a matmul
pairing would move pinned numbers tree-wide, so it is deliberately
unspellable here.

**One source of truth for the adjoint.**
``AdjointOperator`` builds :math:`A^{\dagger} = G^{-1}A^{\mathsf T}G`
from ``apply_metric``/``apply_inverse_metric`` while the pairing that
*judges* it comes from ``inner_product``. Deriving the pairing from
``apply`` makes those two agree by construction — the ERR-067 family
(two spellings of one metric diverging silently) becomes unspellable
rather than merely untested.

.. _spaces-factor:

The factor: the form an axis carries, the face a dense form is stated at, and the two variances
-----------------------------------------------------------------------------------------------

An :class:`~orpheus.numerics.axis.Axis` carries one **form**, the form of its stored object
(:attr:`Axis.form <orpheus.numerics.axis.Axis.form>`): a :class:`~orpheus.numerics.metric.DiagonalMetric` (the measure of a
measure or quadrature axis, the coefficient weights of a basis, the diagonal of a diagonal frame's Gram), a
:class:`~orpheus.numerics.metric.DenseMetric` (the Gram of a dense frame) or :class:`~orpheus.numerics.metric.NoForm` (the
energy axes, and a basis family with no coefficient weights). The form is never passed: ``Axis(..., form=...)`` and
``Axis(..., weights=...)`` are ``TypeError`` on every arm, so a form that disagrees with the measure the axis stores
cannot be spelled.

**The stated face of a dense form is content.** A dense form is handed one matrix, ``stated``, and the face it is,
:attr:`~orpheus.numerics.metric.MetricSide.METRIC` (the matrix ``apply`` multiplies by) or
:attr:`~orpheus.numerics.metric.MetricSide.GRAM` (the matrix ``apply_inverse`` multiplies by). Both faces are functions of those two
fields and the declared kernel: the stated matrix is one face and its exact-count inverse (the one hermitian decomposition of the
module above) is the other. The content of the form is ``(stated, kernel, side)``, so the symmetrised Gram stated at ``GRAM``
and the metric :math:`G^{+}` stated at ``METRIC`` are two values with equal ``metric`` faces, and
:func:`dataclasses.replace` keeps both faces' bytes. The change of chart of a dense form is
:meth:`~orpheus.numerics.metric.DenseMetric.flipped`: the same stated matrix at the other face, with nothing inverted again. The stated matrix and its one exact-count inverse are a private pair
computed once at construction, ``flipped`` is :func:`dataclasses.replace` of the face (so it runs the pseudo-inverse 0 times), and
``apply``, ``apply_inverse`` and ``apply_block`` act through one body, so a form applied to a whole element and to one positioned
block is one computation in bytes on every platform (the catalogue's ERR-129 holds the history and the gate).

.. _spaces-signed-weights:

**Signed diagonal weights and where positivity is asked.** A diagonal form admits signed weights and reads its kernel (the
exact zero weights) and its signature :math:`(n_+, n_0, n_-)` from the signs. The factor requires an *invertible* induced form
on :math:`S/K` and does not require a positive one; positivity is asked by the verbs that need it. Two requirements are
distinct. A verb is *invertible-needing* when it passes through the chart change back from the density (``sharp``, ``dual``, the adjoint): it
needs :math:`G` nonsingular on the quotient. ``flat`` is not one: its body applies the metric, :math:`w \mapsto G w`, which is a product and
needs no inverse (it mints the co-vector through ``apply_metric``). A verb is *positivity-needing* when it takes a square root or
orthonormalises: :meth:`~orpheus.numerics.space.FunctionSpace.norm`, the dense kernel basis, the frame's door, the kernel projection gauge's
displacement and the weighted orthonormalisation (5 verbs). The remaining verbs only move arrays, with the one exception of the table below,
which reads a sign only incidentally: the debug sign test of ``_exact_inverse``. :meth:`~orpheus.numerics.space.FunctionSpace.norm` raises ``ValueError`` on a space whose
resolved metric reads a negative direction, naming the Krein arm, which is not built (issue #706). The reading is exact on a diagonal form, on
its dual and on its tensor products, and it is declared as 0 on a dense form, whose positivity rests on the formal path, so the sentence "in
every build" holds for a form that reads a negative direction and not for a raw indefinite dense form under ``python -O`` (the next paragraphs).

*Which verbs ask for what.* The verbs of ``FunctionSpace``, of the metric arms, of the factor and of the frame layer were read by body and run on
``diag(1, -1, 2)`` and on the dense indefinite ``[[1, 2, 0], [2, 1, 0], [0, 0, 3]]`` at the opening of N03b (the D0 audit of 2026-11-25; read
from the bodies and not re-run at this commit): 14 of 32 only move arrays, 10 of 32 need an invertible form, 5 of 32 need a positive one,
2 of 32 are positive only incidentally and 1 of 32 was a ruling and not an arithmetic need; N10a (#756) retired one of the two incidental verbs, ``_masked_reciprocal``, so 1 of the 31 live verbs reads a sign incidentally.

.. list-table::
   :header-rows: 1
   :widths: 14 46 40

   * - class
     - verbs
     - what a signed form does to it
   * - array only
     - ``apply``, ``rank``, ``kernel``, ``negative``, ``signature``, ``pairing``, ``inner_product``, ``apply_metric``, ``flat``,
       ``Covector.evaluate``, the frame analysis and reconstruction applies, the diagonal ``kernel_basis``, ``Field.cone_violations``
     - a product or a contraction, no sign read (the cone is a sign test on values, independent of the form)
   * - invertible
     - ``apply_inverse``, ``DualMetric``, ``apply_inverse_metric``, ``sharp``, ``FunctionSpace.dual``, the adjoint (``sharp`` after ``dual``
       after ``flat``), ``FactoredMetric``, the factor's induced form, ``riesz`` and ``dual``
     - correct on a signed form: the reciprocal of a nonzero weight, whatever its sign
   * - positivity needed
     - ``FunctionSpace.norm``, the dense ``kernel_basis`` (its eigenvalue split is read as the kernel), ``frame_kernel`` (the frame's door), the
       orthonormal span basis and the kernel projection gauge's displacement (a square root over the weights)
     - 3 of the 5 refuse a form that reads a negative direction: ``norm`` and the orthonormalisation ask ``HilbertMetric.positive`` of the
       form through ``_require_positive``; the door asks the same predicate of its measure's weights and then reads the signs of the
       Gram's kept directions itself, with its own message; the dense kernel basis and the displacement do not
       refuse (below)
   * - positivity incidental
     - the ``_exact_inverse`` debug sign test
     - a debug-build misuse check. (The retired ``_masked_reciprocal`` zeroed a negative weight on the diagonal frame head; after N10a a negative weight on a diagonal integrated end
       is divided, ``x / w``, and the frame heads never carry one: a negative Gram diagonal takes the dense verdict.)
   * - by ruling
     - the negative-weight refusal at the factor (retired by this unit)
     - no arithmetic needed it: the diagonal induced form and its reciprocal are the same arithmetic for either sign

*Where a positivity verb does not refuse.* The dense kernel basis does not refuse: an indefinite dense form has no producer on the formal path,
so a raise there would guard no reachable input. The kernel projection gauge's displacement takes a square root over the weights and does not
refuse: a signed rule on a reflective problem is refused upstream by the weighted orthonormalisation, which refuses a NEGATIVE weight as a verb
that needs a positive form (the message of ``norm``, naming the Krein arm and issue #706, with the count of negative rows; the gate G03u pins
the fragments) and a ZERO weight for its own reason (no minimum-norm member, a division by zero: "carry a vanishing metric"). The norm of a composite
(direct-sum) space refuses a signed summand by the same message: a direct sum answers ``negative`` as the sum of its summands' and
``norm`` is the base body over its ``inner_product`` (unit N05, issue #706). Three further sites
spelled the Riesz pseudo-inverse with ``weights > 0`` (the helper that raises the left null vectors and the one that reduces a basis modulo
:math:`\ker G` in ``near_kernel``, and the adjoint of a predicted kernel in ``fredholm``): they are verbs that need invertibility and not
positivity, so they read ``weights != 0``, bit-identical wherever no weight is negative.

*What was tried and refused.* A positivity requirement at the factor (the ruling of 2026-11-24) refused the frame's measure space on the Lebedev
orders 13, 25 and 27 at every L probed (the three orders of the five probed, 11, 13, 17, 25 and 27, whose rules carry negative weights), failed
16 frame-law lines that pass without it, and refused a vacuum-faced SN solve on ``lebedev(13)`` that converges. It was reversed on 2026-11-25. A
floating-point pivot test of the dense induced block (to refuse a singular state on a dense form) was refused as well: it is not exact, and no
tolerance decides structure (the block of the example below).

On a diagonal form invertibility is decided exactly from the signs and zeros of the weights: the kernel is the zero set, so the
weights on :math:`S \setminus K` are all nonzero exactly when :math:`S \cap \ker G \subseteq K`. On a dense form the kernel is its
declared kernel and the form is positive semi-definite where the formal path built it (a frame's Gram through the door, a Schur
complement of such a form). On a positive semi-definite form the induced form on :math:`S/K` has kernel
:math:`(S \cap \ker G + K)/K`, which is zero exactly when the kernel condition holds, so the condition already implies an invertible
induced form and the dense arm makes no test of its own: a floating-point pivot test is not exact (the block
:math:`\begin{bmatrix}0.1&0.3\\0.3&0.9\end{bmatrix}` is singular in exact arithmetic and its floating pivot is
:math:`10^{-17}`), and no tolerance decides structure. An indefinite dense form has no producer on the formal path; stated directly
it is a misuse of the raw constructor, refused in a debug build by its sign test and unchecked under ``python -O``. A frame's mint
refuses a Gram with a negative kept direction on a measure with a negative weight: the refusal is of an under-resolved basis (a Gram
block of total degree :math:`2L` exceeds the quadrature rule's exactness degree), not of a signed space. A Gram with a negative
diagonal entry takes the dense verdict, so the diagonal arm of a frame never meets one.

A dense form's signature is declared by its kernel: :attr:`~orpheus.numerics.metric.HilbertMetric.signature` of a
:class:`~orpheus.numerics.metric.DenseMetric` reads :math:`(n - \dim K, \dim K, 0)`, with no negative direction counted, and the
check that the stated matrix is positive semi-definite on the complement of the kernel runs in the raw constructor under ``__debug__`` only, a
misuse check and not a guarantee (the standing ruling of 2026-10-30). Measured on ``[[1, 2, 0], [2, 1, 0], [0, 0, 3]]`` (eigenvalues
:math:`-1, 3, 3`) with ``kernel=Coord(3, ())``: the constructor refuses it without ``-O`` (a kept eigenvalue is not positive) and builds it
under ``python -O``, where it reads ``signature == (3, 0, 0)``. The guarantee exists on the formal path only, the frame's door, which
refuses an under-resolved Gram on a measure with a negative weight. The declared reading is the one edge: ``Factor.signature`` is the
signature :math:`(n_+, 0, n_-)` of the induced form on :math:`S/K`, with :math:`n_+ + n_- = \dim S/K` (the middle zero is the invariant that the
induced form is invertible; the metric arms' own signature is on the stored index set, with the kernel in :math:`n_0`), exact on a diagonal form
and declared as :math:`(\dim, 0, 0)` on a dense one, and ``Factor.positive`` is the induced form's ``HilbertMetric.positive``, the one predicate;
both report the declared value as fact on every dense route (the whole space, a ``Spanned`` or ``Ann`` subspace, the
``Coord``-pair Schur complement and a raw matrix under ``python -O``), and the scope-boundary tag stands there with issue #706. An axis on a declared index set holding a ``DenseMetric`` is carried by its factor as the form of the slot (unit N04), so a space can now read a stated dense form.
The scope boundary of the declared signature stands with issue #706: an indefinite dense form that reaches a factor under ``python -O`` (the formal path
refuses it without ``-O``) constructs, reports its declared signature :math:`(\dim, 0, 0)`, and is caught by the one exact check left in
:meth:`~orpheus.numerics.space.FunctionSpace.norm`, a negative :math:`\langle x, x\rangle`, which raises with the issue #706 message and never returns ``nan``.

**The factor and its two variances.** A :class:`~orpheus.numerics.factor.Factor` is an axis, a variance and a subquotient
:math:`S/K` of the axis's flattened coordinates. On a formed axis the variance is a
:class:`~orpheus.numerics.factor.Variance`: the Klein four-group torsor of ``(kind, chart)`` with its two involutions,
:math:`\mathrm{dual}` (both coordinates flipped) and :math:`\mathrm{riesz}` (the chart flipped). On a formless axis it is a
:class:`~orpheus.numerics.factor.FormlessVariance`: two values and ``dual`` only, because a change of chart needs a form to pass
through, so a function that is integrated on a formless axis is not a value of either type.

The form a subquotient induces is the Schur complement of the axis form, a *stationary* value and not a minimum: on a diagonal form
the weights on :math:`S \setminus K`, whatever their signs, zero elsewhere (with :math:`K = (1)` on :math:`\mathrm{diag}(1, -1, 2)` at
:math:`x = (1, 0, 1)` the quadratic form over the coset has no minimum, it falls without bound along the negative direction of
:math:`K`, and the stationary value is :math:`3`); on a dense full-rank form the Schur complement :math:`G_{AA} - G_{AK} G_{KK}^{-1} G_{KA}`
(with :math:`A = S \setminus K`), stored on the full index set with exactly zero rows and columns on :math:`K \cup (I \setminus S)`
and stated at ``METRIC``; its signature is declared by the kernel. The integrated end is the density form with its face flipped. This is the inverse of the *restricted*
form, :math:`(G_{SS})^{-1}`, and not the restriction of the inverse, :math:`(G^{-1})_{SS}`: the two differ by the coupling of
:math:`S` to its complement.

**Constructibility is refused at construction.** A density factor needs :math:`S \cap \ker G \subseteq K`, and an integrated
factor needs its ``riesz`` image to satisfy it, so a slot on a singular form that is not quotiented by the form's kernel (on a diagonal form: a zero weight on :math:`S \setminus K`) is
refused with the kernel to quotient by, never at a later read. The meet of a coordinate subspace with a keyed subspace needs the
key's basis, which the generator owns: that case is a declared scope boundary and refuses with "subspace intersection is
undecided". The zero-dimensional quotient of a dense form is the zero form, which :class:`~orpheus.numerics.metric.DenseMetric`
does not spell, and is refused at construction.

.. _spaces-membership:

Membership is a verb of the space: one parse, two legs
------------------------------------------------------

Every verb of a space that takes an element is defined only on the
members of that space: :meth:`~orpheus.numerics.space.FunctionSpace.inner_product`,
:meth:`~orpheus.numerics.space.FunctionSpace.norm` (through the inner
product), :meth:`~orpheus.numerics.space.FunctionSpace.apply_metric` and
:meth:`~orpheus.numerics.space.FunctionSpace.apply_inverse_metric`, and,
through the last two, the Riesz legs of the next section and every
adjoint sandwich built from them. Until 2026-10-30 none of these verbs
asked whether its argument was a member. Membership was checked only on
the element side: :class:`~orpheus.numerics.field.Field` checks
``values.shape == space.shape`` at construction, and two carriers parse
their input
(:meth:`FullField.require_member
<orpheus.transport.full_field.FullField.require_member>`, tagged #457,
and
:meth:`RadialCharacteristicField.require_member
<orpheus.transport.radial_characteristic_field.RadialCharacteristicField.require_member>`).
`[M]` 2026-10-30, the explorer's census for the plan
``.claude/plans/space_membership_covector_gauge.md``: 0 space or metric
verbs checked membership, and 10 of 67 operator ``apply`` bodies checked
their input. The space now asks it of itself, through one of two verbs,
:meth:`~orpheus.numerics.space.FunctionSpace.coordinates_of` and
:meth:`~orpheus.numerics.space.FunctionSpace.leading_coordinates_of`.

**The defect that exposed the class.** At ``e42fd498`` the layer-DAG
Phase 2 specification found
:meth:`InnerProductFunctional.evaluate
<orpheus.numerics.functional.InnerProductFunctional.evaluate>` letting
numpy broadcast a flat ``(ng,)`` carrier against an ``(ng, 1)`` weight
into the outer product ``(ng, ng)``, and summing it: the integrated
production rate of the 2-group Mixture A read :math:`0.225` where the
exact :math:`\langle \nu\Sigma_f, \phi\rangle` is :math:`0.095`. That
functional is not a space verb, and it was fixed at its own site. The
same hazard sat in the space verbs, and the two shapes it takes are
measured here (`[M]` 2026-10-30, a probe on the
``refactor/space-membership`` worktree, run with and without ``-O``):

- **A non-member admitted by broadcast.** On a space of shape
  :math:`(2, 1)` with weights :math:`[[1], [2]]`, the member
  :math:`x = [[0.6], [0.4]]` pairs with itself to :math:`0.68`. The same
  numbers spelled as a flat array of shape :math:`(2,)` were admitted
  and read :math:`1.4 = (1\cdot0.6 + 2\cdot0.4)(0.6 + 0.4)`: the outer
  product, summed.
- **Two spaces a shape cannot tell apart.** :math:`V` and :math:`W` are
  both an energy axis of 2 groups times a spatial axis of 3 cells, with
  spatial weights :math:`[1, 2, 3]` and :math:`[3, 2, 1]`. The array
  :math:`X = [[1,2,3],[4,5,6]]` reads :math:`210` on :math:`V` and
  :math:`154` on :math:`W`. Both readings are a correct pairing of a
  well-shaped array; only the element's own space says which one was
  meant. Shape is necessary for membership and not sufficient: membership
  is content identity of the space (:ref:`spaces-identity-key`).

The two legs of the one parse
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

An element of :math:`V` reaches a verb as its coordinates, an array, and
two different facts make that array a member of :math:`V`. The parse asks
both, and since U1b (``ab37d078``, 2026-10-30) it asks both on every run,
``python -O`` included:

.. list-table:: The two legs of membership, and where each lives
   :header-rows: 1
   :widths: 16 28 32 24

   * - Leg
     - The question
     - The check
     - Where it lives
   * - **identity**
     - *which* space: is this the element of :math:`V`, or of an
       equal-shape :math:`W` with another metric?
     - a :class:`~orpheus.numerics.space.Member` (every
       :class:`~orpheus.numerics.field.Field`, every
       :class:`~orpheus.numerics.space.Covector`) is compared with
       :math:`V` by the identity key, ``x.space == V``, and refused with
       a ``ValueError`` ("… is not a member of …") otherwise; its
       coordinates are returned (parse, do not validate)
     - on the space,
       :meth:`~orpheus.numerics.space.FunctionSpace.coordinates_of`
   * - **shape**
     - is the array an element of the coordinate space
       :math:`\mathbb R^{\text{shape}}` at all?
     - ``np.shape(x)`` against the domain's shape, exactly or as a
       leading prefix (the two extensions below); a refusal is
       ``NotInCoordinateSpace``, a ``ValueError``
     - below every numerics concept, in
       :mod:`orpheus.numerics.coordinate_space`
       (:func:`~orpheus.numerics.coordinate_space.coordinates` and
       :func:`~orpheus.numerics.coordinate_space.leading_coordinates`)

``coordinates_of`` and ``leading_coordinates_of`` compose the two legs: a
typed member answers the identity leg (its own construction already
answered the shape leg, through the same primitive, in
``Member.__post_init__``), and a bare array answers the shape leg only.
A bare array cannot answer the identity leg, because it carries no space:
the array :math:`X` of the example above is an element of both
:math:`\mathbb R^{2\times 3}` coordinate spaces, of :math:`V` and of
:math:`W`. That is what remains of the user's ruling R1 of 2026-10-30:
*well-posed mathematics is guaranteed structurally only through the formal
machinery*. The guarantee that tells :math:`V` from :math:`W` is the typed
member's, and production is on the typed path wherever a pairing is formed
(the route gate below). R1 limits what is guaranteed; it never ruled out
parsing the bare array's shape on every run, and the user's ruling of
2026-10-30 that opened U1b says so: a root mechanism that protects raw and
typed operands alike is not a revision of R1.

The member type is declared in ``space.py``, beside the space that asks
the question, and :class:`~orpheus.numerics.field.Field` and
:class:`~orpheus.numerics.space.Covector` subclass it. Since U2b
(``[LANDED 64cc3a7a]``) it is a frozen dataclass holding ``values`` and
``space`` and the one shape check ``values.shape == space.shape``, so the
pair and its check have a single spelling for both kinds of member; since
``ab37d078`` that check is the primitive's exact parse.
The direction is forced by the concept order of the numerics package:
``field.py`` imports ``space.py``, so the space cannot name ``Field``
without a module cycle (`[M]` 2026-10-30: a first draft imported
``Field`` lazily inside the check, and ``test_concept_order`` and the
layer gate's cycle row both refused the ``field → space`` edge).

**Why the shape leg is a primitive below the space.** The design first
put the whole parse on the space and asked every object that acts on
elements to parse through ``coordinates_of``. That is unspellable for a
class of objects that own a domain and cannot name a space. The concept
order of the numerics package (``tests/gates/numerics/test_concept_order.py``,
which counts lazy imports as edges) puts ``metric``, ``basis`` and
``measure`` below ``axis`` and ``space``: a
:class:`~orpheus.numerics.measure.DiscreteMeasure` knows its nodes, a
metric block knows its block shape, and a basis contraction knows its
table's modes and nodes, but none of them may import the space. Each of
them still has a domain, the coordinate space its own shape names, and its
public verb is reachable with an operand numpy would broadcast against it
(`[M]` ``123166fb``'s record: before it, a length-1 node axis handed to
``DiscreteMeasure.integrate`` broadcast over every node). So the parse splits along its two legs: the shape leg
needs no space, no axis and no metric, and lives in a module of its own in
a new first row of the concept order (``53736b2b``); the identity leg
needs the space's identity key, and stays on the space. Each object that
owns its domain shape parses its operand with the primitive at its own
verb (``123166fb``):

- :meth:`DiscreteMeasure.integrate
  <orpheus.numerics.measure.DiscreteMeasure.integrate>`: the integrand's
  leading axis is the measure's nodes;
- ``DiagonalMetric.apply_block`` and ``DenseMetric.apply_block``, each at
  its block, and ``FactoredMetric.apply``/``apply_inverse`` at the
  concatenation of its blocks (a Euclidean block applies nothing, so no
  block alone sees the full extent);
- :meth:`InnerProductFunctional.evaluate
  <orpheus.numerics.functional.InnerProductFunctional.evaluate>`: the
  carrier at the weight's exact shape (the dyad's functional has no bound
  space, so this is its only parse);
- :class:`~orpheus.numerics.basis.Basis`: the five contractions
  (``synthesize``, ``analyze``, ``analyze_transpose``, ``reconstruct``,
  ``reconstruct_transpose``) are concrete and ``@final`` on the base, each
  parsing coefficients at the table's modes or values at its nodes, and the
  families implement only the ``_hooks`` behind them, so a new family
  cannot skip the parse.

An object that does NOT own its full domain shape is an engine, and its
owner mints it with that shape: the diagonal engine below is the one case.
A bound operator parses at its bound ends through the space's verbs
(``ef113fdd``: :class:`~orpheus.numerics.frame_faces.FrameAnalysis`,
:class:`~orpheus.numerics.frame_faces.FrameReconstruction` and
:class:`~orpheus.numerics.frame_faces.CrossGramInverse` parse ``apply`` at
the domain and ``apply_transpose`` at the codomain, so a typed member of
another space of the same shape is refused at the face, the identity leg
the basis parse one layer down cannot see).

.. dropdown:: Refuted for this question: the owners parse one frame up, the engines never
   :color: muted

   The alternative was to keep every object below the space unparsed and
   let its bound owner parse the operand before the call. The structural
   reason it fails: a public verb of an object below the space is
   callable without an owner (a test, a prototype, a reference module
   calls ``DiscreteMeasure.integrate`` directly), so the verb itself
   would stay in numpy's broadcast closure; the specification's census
   found exactly that row. The fact it establishes stands: an engine
   that does not own its domain shape is parsed through the shape its
   owner mints it with, never by reading the shape off the operand.

The two named extensions
~~~~~~~~~~~~~~~~~~~~~~~~

NumPy's ``*`` is the Hadamard product on the broadcast closure of shapes,
a larger domain than :math:`V\times V`. Handed two shapes that differ, it
silently extends one operand or both along the missing axes, and computes
one of three maps. Two of them are legitimate operations of the
mathematics when they are NAMED; the third never is.

1. **The tensor action** :math:`A \otimes I` **along the axes an operator
   does not act on.** A cross section acts on (energy, space), so on an
   angular bulk the collision acts as :math:`M_\sigma \otimes I` on the
   ordinate axis and, on a linear-discontinuous bulk, on the spatial-moment
   axis too, where :math:`(\sigma\psi)_k = \sigma\,\psi_k`. A metric block
   or a frame face acts on its own block and carries the rest:
   :math:`A \otimes I_P`. This is an identity on the operand's extra
   factor, not a pullback of the coefficient: on a modal axis the pullback
   :math:`u\otimes f` would multiply only the average slot, which is wrong.
2. **The pullback** :math:`\pi^{*} = u \otimes \mathrm{id}` **of a member
   onto a larger product**, the Hilbert adjoint of the axis retraction,
   with the axis unit :math:`u`, not ones. It exists as an operator,
   :class:`~orpheus.numerics.axis_marginal.AxisPullbackOperator`.
3. **Never legitimate:** numpy extending the operand to the stored array's
   shape, :math:`x \otimes \mathbf 1` (a different member from the one
   passed, with the wrong unit on a modal axis), or extending both operands
   at once (the outer product, ERR-122's :math:`0.225`).

The first is spelled in two ways, according to whether the axes the action
carries are labelled:

- **Placed by label, when the operator is built.** An operator whose
  coefficient spans a labelled sub-product of its domain is minted with the
  domain shape and the positions the coefficient spans. The placement is
  :meth:`TensorSpace.positions_spanned_by
  <orpheus.numerics.space.TensorSpace.positions_spanned_by>`: given a
  sub-product ``sub`` of this space's axes, in this space's order, it
  returns the ARRAY positions its factors occupy (an axis may span several,
  a 2-D spatial mesh is one axis of rank 2). It refuses a space without
  labelled axes (``TypeError``, the user's ruling of 2026-10-20: a
  positional guess would put the coefficient on the wrong axes of an LD
  bulk, ERR-119) and a sub-product whose labels run in another order
  (``ValueError``: a transposed coefficient). The engine is
  :class:`DiagonalOperator(coefficient, *, shape, spans)
  <orpheus.numerics.elementary_operators.DiagonalOperator>` (``112106eb``,
  the user's ruling N1, one placement):

  .. math::

     (D x)_{\mathbf i} \;=\; c_{\,\mathbf i|_{\rm spans}}\; x_{\mathbf i},
     \qquad \operatorname{shape}(x) = \texttt{shape},
     \quad \texttt{shape}[\texttt{spans}[j]] = \operatorname{shape}(c)_j .

  The coefficient is refused when built unless ``spans`` are increasing,
  distinct positions of ``shape``, one per coefficient axis, that it fills.
  It is stored once, expanded on the complement of ``spans``
  (``placed_coefficient``, an ``np.expand_dims`` view, no copy; the
  complement is the attribute ``broadcast_axes``), and ``apply`` and
  ``solve`` parse every operand at the exact ``shape``. The elementwise
  product and its reduction tree are those of the retired engine, so the
  change is bit-identical (`[M]` ``112106eb``'s record: the 32-key per-verb
  head capture moved 0 of 32). A weight on one axis is the placement
  ``spans=(k,)``, spelled ``DiagonalOperator(measure.weights, shape=…,
  spans=(k,))`` (the convenience ``from_measure`` retired on 2026-11-20),
  not a second mode.
  :class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`
  mints its engine as ``DiagonalOperator(f.values, shape=bulk.shape,
  spans=bulk.positions_spanned_by(f.space))`` and its assembled diagonal
  reads the same ``placed_coefficient``, so the matvec and the assembly
  cannot disagree on the placement.
- **Placed by leading position, on an unlabelled payload.** An action whose
  trailing axes are a payload with no labels (a metric leg's batch, a
  frame face's trailing axes) parses its operand with the leading parse:
  the leading axes must be the domain's, and the payload rides through.
  This is :func:`~orpheus.numerics.coordinate_space.leading_coordinates`
  below the space and
  :meth:`~orpheus.numerics.space.FunctionSpace.leading_coordinates_of` on
  it (the next subsection).

The parse therefore has exactly two verbs, one per extension it admits:
the exact parse (:func:`~orpheus.numerics.coordinate_space.coordinates`)
for a scalar verb (a pairing, a norm, a mint, an integral) and for an
engine minted with its full domain shape, and the leading parse for an
action :math:`A \otimes I_P`. Both return the operand itself, never a
copy, so no product or reduction downstream changes. The pullback is not a
parse at all: it is an operator, applied by name.

.. dropdown:: First got wrong: the engine read its placement off the operand (until U1b)
   :color: muted

   Before ``112106eb`` the engine had two modes: a rank-agnostic
   one-axis mode whose placement was read off each operand's rank, and
   an N-D ``broadcast_axes=`` mode whose check compared only the
   operand's rank. Both admitted operands numpy would broadcast: `[M]`
   the commit record, the S\ :sub:`N` collision engine took :math:`(8,
   2, 1)` and :math:`(1, 2, 12)` for :math:`(8, 2, 12)` in silence, with
   asserts on. The by-label reading lived as the multiplier's private
   helper ``_broadcast_axes``, which returned the complement of what
   ``positions_spanned_by`` returns and did not refuse a transposed
   order.

**A refusal is a ValueError, and only that.** A wrong shape is a wrong
value of the right type, so the primitive raises ``NotInCoordinateSpace``,
a subclass of ``ValueError`` and of nothing else, naming its owner (the
verb that parsed, since the raise sits one frame below it) and the
fragment ``exact shape`` or ``leading shape``. A ``TypeError`` is kept for
an operand of the wrong type: a plain binding fed something that is
neither an array nor a member, a plain binding fed the composite
``FullField``, and a space without labelled axes asked for a placement.
The tests that had pinned a ``TypeError`` for a wrong shape were re-pinned
(the user's ruling of 2026-10-30, on the specification's NEEDS).

**A plain binding admits a typed member of its end (D1).** A plain binding
(an energy binding on the scalar space, a multiplier on a bulk space)
admits its operand through
:func:`~orpheus.transport.operators.lift.admit_array`. Before ``6b4f342e``
it parsed only a bare array and refused a typed member with "pass
``.values``", so the one verb that could check a member's identity threw
the member away. By the user's ruling D1 of 2026-10-30 it is now the end's
one parse, ``space.coordinates_of(x)``: a typed member of the end is
compared by content and its coordinates returned, a member of an
equal-shape space with another metric is refused by content, and a bare
array must have the end's exact shape. Its own refusals are only the two
above, the composite (naming :class:`~orpheus.transport.operators.lift.BulkLift`,
because the composite action is the lift's) and an operand of neither
type. The return is the same bare array for a typed operand as for a bare
one: typed in, bare out, a residue owned by
`#633 <https://github.com/deOliveira-R/ORPHEUS/issues/633>`_ (the role
typing of the arrows). The gate is
``tests/gates/homogeneous/test_plain_binding_admits_typed.py`` (`[M]`
``6b4f342e``'s record: 6 of its 7 rows red on the pre-D1 ``admit_array``;
the seventh is the unchanged composite refusal). It lives in the
homogeneous layer because its fixture poses on ``orpheus.homogeneous``
(``f04c96de``).

**Every production admission routes through the one primitive**
(``4882293a``). The admissions that broadcast, reshaped or indexed an
operand without checking it now parse at the operator's domain: the
S\ :sub:`N` group production and absorption rates and ``reaction_rate_density``,
``project_through_bilinear`` on the material cross-section field, a bare
source in :class:`~orpheus.numerics.posing.SourcePosing` (parsed at the
operator's codomain), the S\ :sub:`N` partial-current operator and the
isotropic emission's transpose (leading parse), the fission moment
operator's admission, the radial characteristic reconstruction, and the
axis-marginal operators (retraction, section and pullback), which ask
their bound spaces through the action verb ``leading_coordinates_of``, so
a typed member of the space is admitted, compared by content, and a
trailing payload rides through as :math:`R \otimes I_P`. Two composite admissions are declared
exceptions: ``FullField.require_member`` and
``RadialCharacteristicField.require_member`` compare block spaces and have
no shape leg of their own, because a composite is not a flat member
(`#666 <https://github.com/deOliveira-R/ORPHEUS/issues/666>`_; a strict
``xfail`` row turns red when #666 lands).

.. dropdown:: Refuted: the homogeneous k-infinity conversion (U1b step 7)
   :color: muted

   Step 7 converted the homogeneous :math:`k_\infty` to a bare-array
   parse. The hub's ``production_rate`` is measure-carrying, so parsing
   it as a bare array moved :math:`k_\infty` under a weight-2 measure
   (``test_operator_spaces`` red). It was reverted, and the homogeneous
   :math:`k_\infty` is unchanged (the ``4882293a`` record).

.. dropdown:: First got wrong: the shape leg ran only under __debug__ (R1, until U1b)
   :color: muted

   Until U1b the shape leg ran only under ``if __debug__:``, by R1:
   production was to be the formal path, and the checks against a bare
   array's misuse were a development aid, tagged ``ELEGANCE-DEBT[guard]
   #664`` in ``space.py``. The consequence was stated at the time: the
   canonical ``python -O -m pytest`` never executed a raw refusal, and
   under ``-O`` the flat-against-column probe above read :math:`1.4`.
   The explorer's census for U1b (`[M]` 2026-10-30 at ``6aa26d00``,
   ``scratch/membership_covector/broadcast/census.md``) then measured
   the class: 48 of 61 in-scope public verbs (numerics, transport, S\
   :sub:`N`, diffusion, homogeneous) combined an operand with a stored
   array through broadcasting with no exact check on every run (9
   debug-only, 31 with none, 8 partial); 32 probe rows on production
   objects under ``-O`` were 20 silent and 12 raising; and admission was
   spelled at least eight ways. The user ruled the same day that ERR-122
   was one symptom of an operation not well defined at a deeper level,
   and that the symptom patch (an ``out=`` argument in the co-vector's
   multiply) was not to be taken. The ``__debug__`` tier and its #664
   tags retired at ``ab37d078``. What the parse cannot reach is the
   operator algebra's bare iterate, which now passes the shape leg and
   lacks only the identity leg; it is tracked by #664.

The comparison is cheap. Production spaces are interned:
``FunctionSpace.__eq__`` returns on ``other is self`` before it compares
identity keys. `[M]` 2026-10-30, the test-architect's cost probe
(``scratch/membership_covector/spec/probes/u1_cost.py``, the minimum of 15
repeats of 20 000 calls): ``inner_product`` costs 12.3 µs, the identity
comparison 0.128 µs and a bare shape comparison 0.123 µs, about 1 % per
call. The U1b specification measured the primitive's parse at 0.21 µs and
predicted about 0.3 % of an S\ :sub:`N` solve (`[R]`, not measurable end
to end). This is sizing, not a gate.

Scalar verbs take exact members; actions take a leading member
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

"Member" had two readings in the tree: the exact shape, and a prefix of
the space's shape followed by a payload of trailing axes that ride
through. The two readings belong to two kinds of verb, and the space
spells each as its own verb rather than one verb with a flag.

- **A scalar verb** (``inner_product``, ``norm``) returns a number from
  members of :math:`V`, and asks
  :meth:`~orpheus.numerics.space.FunctionSpace.coordinates_of`: a raw
  array must have exactly :math:`V`'s shape. A batch has no inner
  product.
- **An action** (``apply_metric``, ``apply_inverse_metric``, and through
  them :class:`~orpheus.numerics.operator.RieszLeg` and ``.H``) acts
  on :math:`V`'s axes, and asks
  :meth:`~orpheus.numerics.space.FunctionSpace.leading_coordinates_of`: a
  raw array's leading shape must equal :math:`V`'s, and its trailing axes
  form a batch :math:`P` that the action carries unchanged,

  .. math::

     (G \otimes I_P)\,x , \qquad
     x \in V \otimes P ,\quad
     \operatorname{shape}(x) = \operatorname{shape}(V) \,\|\, \operatorname{shape}(P) ,

  where :math:`\|` concatenates shapes. A typed member handed to an
  action is compared exactly: a field is a member of one space, and
  carries no batch. Each leg asks its own domain. The lowering leg
  :math:`\flat_V : V \to V^{*}` asks :math:`V`, through
  ``V.apply_metric``. The raising leg :math:`\sharp_V : V^{*} \to V`, the
  same class built at the partner :math:`V^{*}`, asks :math:`V^{*}`, through ``V.dual().apply_metric``, whose metric is
  :math:`G^{+}` (:ref:`spaces-dual-space`): it admits a
  :class:`~orpheus.numerics.space.Covector` and refuses a typed member of
  :math:`V`. The arithmetic is the same as ``V.apply_inverse_metric`` on
  every realization, because the dual's metric is the primal's with its
  two faces swapped.

  .. dropdown:: First got wrong: the raising leg asked V, not V* (U1)
     :color: muted

     In U1 the leg asked :math:`V`, through ``V.apply_inverse_metric``, so it admitted a
     typed member of :math:`V` and refused a typed covector, the reverse of
     its arrow (the U1 qa review, finding F1). The repair above was tried in
     U1 and reverted: `[M]` 2026-10-30, the full ``-O`` suite on the U1
     worktree, 7 rows of ``tests/gates/numerics/test_coupled_operator.py``
     crashed. The cause was a test double, not production: the fixture's
     ``_ToySpace`` types its own carrier (it overrides the metric legs to act
     on a field's ``values``), while its plain ``DualSpace`` (the dual leaf class, deleted at N07) knew
     nothing of that carrier, so the dual's metric was applied to the field
     object itself. U2b (``[LANDED 64cc3a7a]``) gave the fixture a dual that
     types its carrier too (``_ToyDualSpace``) and restored the repair; no
     production guard was added. The gate is ``TestTheRaisingLegActsOnTheDual``
     in ``tests/gates/numerics/test_covector.py``: :math:`\sharp\flat\sigma`
     returns :math:`\sigma` to two rounding units on a non-degenerate metric,
     and :math:`\sharp` refuses a member of :math:`V` (an arm that routes
     :math:`\sharp` back through ``V`` reddens it, `[M]` the U2b commit).

**A pairing over a payload is posed on the tensor product.** Before the
split, ``inner_product`` on an array of shape
:math:`\operatorname{shape}(V)\,\|\,\operatorname{shape}(P)` computed
:math:`\sum (G x)\odot y` over every axis, which weights each payload
index by 1: it pairs on :math:`V \otimes P` with the counting measure on
:math:`P`, an assumption nobody wrote down. It is right when the payload
is a bare batch, and wrong when the payload carries a measure of its own
(a quadrature weight, a cell volume), whose weights it drops in silence.
That is the class the :math:`0.225` defect belongs to: an axis the space
does not know about, contracted with unit weights. The pairing is now
posed explicitly on ``V * P``, the axis-built tensor product
(:eq:`spaces-axis-product`), with :math:`P` built from its own axes; for
a bare batch,
``TensorSpace.of_axes(Factor.whole_on(Axis.on_finite_set("payload", shape), Kind.MEASURE, VarianceChart.DENSITY))``,
whose form is the counting measure. `[M]` 2026-10-30, the
probe above: on a :math:`(2, 3, 5)` element over :math:`V` and a counting
:math:`P` of 5, ``(V * P).inner_product(x, x)`` equals
``np.sum(V.apply_metric(x) * x)`` bit for bit, so the re-pose moves no
value; a weighted :math:`P` would move it, and that is now a choice
spelled at the call site. The same raw call on :math:`V` alone is refused
on every run (the exact parse; under ``__debug__`` only, until
``ab37d078``).

Who carried a payload (the census the split rests on, `[M]` 2026-10-30):

- the explorer's runtime census over the space verbs: production carried
  0 payload-tailed elements; tests carried them in 7 functions in 4
  files, and one deliberate S\ :sub:`N` mutant did the same;
- of those, the test-architect's specification (§U1.4 of
  ``scratch/membership_covector/spec/spec.md``) found the direct
  ``inner_product`` callers in two files, and both are re-posed on
  ``V * P``: the scalar leg of
  ``tests/gates/numerics/test_axis_metric_is_a_derived_object.py`` (its
  action legs keep the payload), and
  ``tests/gates/numerics/test_moment_head_axis_built_premise.py``, where 8
  of 8 moment heads keep the axis route and the dense-slot twin equal;
- the Riesz-leg and ``.H`` callers (``test_frame.py``'s analysis and
  reconstruction adjoint rows, ``test_moment_metric_fork_premise.py``,
  the mutant in ``test_sn_adjoint_entries.py``) are actions, and keep
  their payload.

Who passes what today
~~~~~~~~~~~~~~~~~~~~~

- **Typed:** :meth:`Field.l2 <orpheus.numerics.field.Field.l2>`
  hands the space the field itself, through
  :meth:`~orpheus.numerics.space.FunctionSpace.euclidean_norm`;
  :meth:`DirectSumSpace.inner_product
  <orpheus.numerics.direct_sum.DirectSumSpace.inner_product>` hands each
  member space its member field. Since U2c (``[LANDED 36dbac9d]``) the
  reaction rates of the three sharp methods are paired with typed fluxes:
  S\ :sub:`N` types its power-iteration vector as a
  :class:`~orpheus.transport.fields.scalar_flux.ScalarFlux` on the
  problem's bulk space in one helper (``SNSolver._scalar_flux``, used by
  the production rate, ``compute_keff`` and the leakage bridge), diffusion
  hands the rate the interior field ``psi.interior``, and the homogeneous
  solve gauges a ``ScalarFlux`` on its pose. The integration co-vector
  :attr:`~orpheus.numerics.space.FunctionSpace.integral` mints from a
  typed member too (:ref:`spaces-covector`).
- **Bare, so the shape leg only:** the full-field composite
  (:class:`~orpheus.numerics.direct_sum.DirectSumSpace`)
  hands its block spaces their coordinates, in its inner product and in
  both metric legs (#666, below); the action sites of the operator
  algebra pass bare arrays, because the iterate of ``power_iteration``
  and of the inner solves is a bare array (`[M]` before the U1 carve, the
  specification's §U1.2: 14 action sites, and every production carrier
  observed at every exercised site an ``ndarray``); and the
  ``InnerProductFunctional`` inside the rank-one fission operator has no
  domain or codomain space (the homogeneous solve's
  ``fission.production_rate.evaluate(phi)`` reaches it with a bare
  array). Each of these is parsed at its domain's shape on every run since
  U1b (the fission functional at the weight's exact shape since
  ``123166fb``; a plain binding's operand through ``admit_array`` since
  ``6b4f342e``), and none carries the identity leg. Typing the bare
  iterate, so that no production action is bare, is tracked by #664.

The route gate ``tests/gates/cross_method/test_production_pairs_typed_members.py``
pins the typed half: it replaces the exact-shape verb
:meth:`~orpheus.numerics.space.FunctionSpace.coordinates_of` (the
membership verb of the scalar verbs and of every co-vector mint and
pairing) by one that refuses a bare array, and runs one eigenvalue solve
per sharp method (homogeneous, diffusion, an S\ :sub:`N` two-region
vacuum slab), each with a liveness count of the typed calls it admitted.
The action verb ``leading_coordinates_of`` is deliberately not patched:
an action legitimately carries a trailing batch, and its operand is the
operator algebra's bare iterate (tracked by #664). Since D1 (``6b4f342e``)
the exact verb has one action caller as well, the plain binding's
admission :func:`~orpheus.transport.operators.lift.admit_array`; the spy
passes a call through, uncounted, when its immediate caller is
``admit_array``, identified by the caller's code object rather than by a
name. The exemption is sound only while every production caller of
``admit_array`` is an action verb (``apply``, ``apply_transpose``,
``solve``): a pairing re-spelled through it would pass the spy unseen
(`[M]` ``6b4f342e``'s record: the gate's documented mutation, re-spelling
the homogeneous total flux as ``space.flat(space.unit)``, still reds it). `[M]` 2026-10-30, the U2c commit: before
:attr:`~orpheus.numerics.space.FunctionSpace.integral` existed, the gate's
frame probe found exactly two raw callers, one call each in diffusion and
homogeneous, both handing the space its own unit as a bare array to
``flat``; that finding is what minted ``integral``.

**What failed: typing the composite's blocks.** The specification
converted the composite's inner product to hand its blocks the member
fields. `[M]` 2026-10-30, the carve's run: the row
``sn_sweep_slab_dual`` of the adjointability honesty registry (today in
the census over every method's operators,
``tests/gates/test_adjointability_is_honest.py``) was refused. The refusal was correct, and the element was mislabelled.
The dual of a composite is the composite of the duals
(:ref:`spaces-dual-space`), so the dual space's interior block is
:math:`V_{\rm bulk}^{*}`; but a composite field on it still carries its
primal block labels, :math:`V_{\rm bulk}`, because a composite field
carries the flux role on either side of a dual arrow (the warning at the
end of :ref:`spaces-dual-space`,
`#633 <https://github.com/deOliveira-R/ORPHEUS/issues/633>`_).
:math:`V^{*} \ne V` by content identity, so the typed tier refuses the
block. The composite therefore passes coordinates, and a comment in
:meth:`DirectSumSpace.inner_product
<orpheus.numerics.direct_sum.DirectSumSpace.inner_product>`
records why, tagged ``ELEGANCE-DEBT[guard] #666``: the composite's inner
product asks no membership of its arguments
(`#666 <https://github.com/deOliveira-R/ORPHEUS/issues/666>`_). The
co-vector of :ref:`spaces-covector` does not fix it: a :class:`~orpheus.numerics.space.Covector` is a member of a tensor space's
dual, while the composite's dual blocks hold role-typed fields whose role
a dual arrow does not swap. That is #633, placed by the issue in S6c of
``.claude/plans/numerics_untangling.md`` (ruling 77, moments as
covectors).

**Gates.** Every row below runs under the canonical ``python -O -m
pytest``; no ``skipif(__debug__)`` row remains under ``tests/`` since
``123166fb`` (the commit record). The ladder, lowest rung first:

1. ``tests/gates/numerics/test_coordinate_space.py`` (L0, the
   primitive and its first consumers), one class per rung:
   ``TestThePrimitive`` (the two fragments are disjoint, the module sits
   below every concept, it has no debug tier, a member is returned as
   itself, every broadcastable non-member is refused by the exact parse, a
   payload rides the leading parse, a wrong shape is a ``ValueError``, the
   message names its owner); ``TestTheSpaceVerbsParseOnEveryRun`` (the
   space's verbs and ``Member`` reach the primitive);
   ``TestBelowTheSpaceEachObjectParsesItsDomain`` (the metric blocks, the
   legacy weights checked once when the space is built, the measure, the
   functional, the basis contractions, and every basis family inheriting
   the one parse); ``TestABoundFaceParsesAtItsEnds`` (the frame faces and
   the cross-Gram inverse, with a typed member of another space refused);
   ``TestAnEngineIsMintedWithItsDomainShape`` (the engine refuses every
   broadcastable non-member, the placement is a view and the multiply is
   unchanged, a one-position weight is the placement ``(k,)``, a
   coefficient that does not fill its positions is refused when built);
   ``TestThePlacementIsReadByLabel`` (by label, an unlabelled space
   refused, a factor out of order refused).
2. ``tests/gates/numerics/test_space_membership.py``, in three rungs: the
   identity leg (a member is admitted and reads the bare call's number,
   :math:`210` on :math:`V`; a member of the equal-shape space :math:`W` is
   refused by ``inner_product`` and by ``apply_metric``;
   ``coordinates_of`` returns the field's own coordinates, ``is``; two
   axes-less spaces of one name and shape with different weights are two
   spaces); the shape leg of a bare array (a flat carrier on a column space
   and a payload tail on a scalar verb are refused on the fragment
   ``exact shape``, a lower-rank element by an action on ``leading
   shape``, and a trailing batch rides through an action); and the
   re-pose witness (the ``V * P`` pairing with a counting :math:`P` equals
   the action-then-sum reading).
3. ``tests/gates/homogeneous/test_plain_binding_admits_typed.py`` (D1,
   above).
4. ``tests/gates/cross_method/test_one_parse_on_production.py`` (L0,
   ``rests_on`` the three primitive classes of rung 1), on production
   objects of the homogeneous, S\ :sub:`N` and diffusion families. Its
   class ``TestTheSilentRowsAreRefused`` holds the 20 rows that returned
   without raising under ``-O`` before U1b (`[M]` ``4882293a``'s record,
   the file run against a ``git archive 6aa26d00`` copy outside the
   repository: 20 of 20 ``DID NOT RAISE``): 5 outer products (ERR-122's
   input among them, the row carrying its marker), 11 implicit pullbacks
   :math:`x\otimes 1`, and 4 non-members out. Its routing gate,
   ``test_every_admission_reaches_the_one_primitive``, rebinds the
   primitive to a sentinel in every module that imported it and requires
   each of 25 admission sites to reach it FIRST, with the site's own owner
   tag, so a site keeping its own comparison, or credited by a parse
   downstream of it, reds. `[M]` the same record: the arm that makes
   ``coordinates`` a no-op reds 41 rows, and the arm that makes the
   leading parse exact reds 85 with 26 errors. The two composite sites
   are a strict ``xfail`` (#666), with a row asserting the ``xfail`` is
   strict.
5. ``tests/gates/numerics/test_matrix_carrier_membership.py`` (foundation, #683),
   the flat chart of :ref:`spaces-flat-chart` on the two matrix carriers:
   a member in and a member out, the carrier's own ``.H`` accepting its
   output, rectangular ends, the metric adjoint against
   :math:`G_V^{-1}[A]^{\mathsf T}G_W`, the payload column by column, the
   admission and its refusals (half-posed included), the unposed charts and
   the folded rank-2 payload; the detail is on :ref:`assembly-the-carrier`.

The raising leg's membership (it admits a member of :math:`V^{*}` and
refuses one of :math:`V`) is gated with the co-vector, in
``tests/gates/numerics/test_covector.py`` (:ref:`spaces-covector`).

.. _spaces-flat-chart:

The flat chart, and the matrix of a map between two spaces
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The coordinates of a member of :math:`V` are an array of shape
:math:`s = (s_1, \dots, s_r)`, ``V.shape``. Their C-order ravel is a vector
of :math:`\mathbb R^{n_V}` with

.. math::

   n_V \;=\; \prod_{k=1}^{r} s_k \;=\; \texttt{V.n\_coordinates},

and the ravel :math:`\operatorname{flat}_V : \mathbb R^{s} \to
\mathbb R^{n_V}` is the space's **flat chart**. The chart is a relabelling
of the same numbers: no weight is applied and no basis is changed, so the
metric is carried into the chart unchanged, and
:math:`\langle x, y\rangle_V = (\operatorname{flat}_V x)^{\mathsf T}\,
G\,(\operatorname{flat}_V y)` with :math:`G` the metric's matrix in the same
ordering. :attr:`~orpheus.numerics.space.FunctionSpace.n_coordinates` is the
coordinate dimension, the length of the chart. It is not
:attr:`~orpheus.numerics.space.FunctionSpace.rank`, the dimension of
:math:`V / \ker G` on which the inner product is definite
(:ref:`spaces-quotient`); the two agree on a space with no metric, where
``rank`` now reads ``n_coordinates``. A composite space
(:class:`~orpheus.numerics.direct_sum.DirectSumSpace`) has a 1-D shape,
the sum of its summands' ``n_coordinates``, so its shape is already its
flat chart, its flat coordinates are one vector, and ``member(c)`` returns the typed element; the slicing of the flat chart,
the direct-sum action (:meth:`~orpheus.numerics.direct_sum.DirectSumSpace.pack` and
:meth:`~orpheus.numerics.direct_sum.DirectSumSpace.unpack`, through the one
:class:`~orpheus.numerics.coproduct_layout.CoproductLayout`) and the
predicted kernel's chart length read the summands' ``n_coordinates``.

**The matrix of a map.** A linear map :math:`A : V \to W` is, in the two
flat charts, a matrix

.. math::

   [A] \in \mathbb R^{\,n_W \times n_V}, \qquad
   [A]_{:, j} \;=\; \operatorname{flat}_W\bigl(A\,\operatorname{unflat}_V e_j\bigr),

rows counting the codomain's coordinates and columns the domain's. This
is the shape the matrix carriers are admitted at:
:func:`~orpheus.numerics.space.admit_matrix` refuses a matrix that is not
``(codomain.n_coordinates, domain.n_coordinates)``. Acting on a member is
then three steps, read the member in the source chart, multiply, read the
result back in the target's shape, and those three steps have one
definition, :func:`~orpheus.numerics.space.act_on_flat_coordinates`:

.. math::

   x \;\mapsto\; \operatorname{unflat}_W\bigl([A]\,\operatorname{flat}_V\,x\bigr)
   \quad\text{on } V, \qquad
   X \;\mapsto\; \bigl(\operatorname{unflat}_W \otimes I_P\bigr)
   \bigl([A] \otimes I_P\bigr)\bigl(\operatorname{flat}_V \otimes I_P\bigr) X
   \quad\text{on } V \otimes P .

A matrix acting on :math:`V` is an action, so the operand is parsed by
the action verb ``leading_coordinates_of`` and a trailing payload
:math:`P` rides through; the payload is folded into one column axis, so
the multiply always sees an :math:`(n_V, |P|)` block, the shape on which a
CSR product and an LU back-substitution both act column by column (a
rank-3 block is batched over its leading axes by LAPACK and solved
wrongly; the measurement is on :ref:`assembly-the-carrier`).

**Why one definition with the ends swapped.** The Euclidean transpose
:math:`A^{\mathsf T} : W \to V` has the matrix :math:`[A]^{\mathsf T}` in
the same two charts, so its action is the same three steps from :math:`W`
to :math:`V`: ``act_on_flat_coordinates(target, source, y, Mᵀ)`` is the
forward call with its two space arguments exchanged. Written once, the
forward arm and the transpose arm cannot disagree about which space each
end is, because the only thing that differs between them is the
exchange, which IS the transposition (X4 of the instrument doctrine: one
definition per quantity). Written as two bodies, they could and did
disagree: until #683 the inverse carrier reshaped the result of BOTH its
arms to its domain's shape. The Hilbert adjoint then composes from the
Riesz legs of :ref:`spaces-riesz-legs`, in the charts
:math:`[A^{*}] = G_V^{+}\,[A]^{\mathsf T}\,G_W`, which the carrier gate
checks against a dense reference on non-degenerate weighted spaces.

**The unposed carrier is a map between coordinate spaces.** A matrix bound
to no space still maps :math:`\mathbb R^{\text{cols}}` to
:math:`\mathbb R^{\text{rows}}`, and those are spaces:
:func:`~orpheus.numerics.space.coordinate_space_of` mints the Euclidean
coordinate space :math:`\mathbb R^{s}` of a shape, and ``admit_matrix``
gives an unposed carrier those two as its charts, so a posed and an
unposed carrier act through one ``act_on_flat_coordinates``. The members
of :math:`\mathbb R^{n}` are 1-D: an operand of shape ``(3, 2)`` is not a
member of :math:`\mathbb R^{6}`, and is refused where the retired carrier
ravelled it. A carrier may declare other unposed charts:
:class:`~orpheus.numerics.matrix_inverse_operator.MatrixInverseOperator`
over an unposed operator acts on :math:`\mathbb R^{b}` at both ends,
:math:`b` the basis shape it was materialised over. The two choices are
not derived from one source, and they disagree when :math:`b \ne (n,)`
(`#692 <https://github.com/deOliveira-R/ORPHEUS/issues/692>`_).

**Half-posed is refused.** The Hilbert adjoint
:math:`A^{*} = \sharp_V\,A^{\mathsf T}\,\flat_W` needs both Riesz legs, so
it is posed exactly when both ends are declared spaces
(:func:`~orpheus.numerics.operator.posed`). A matrix carrier bound at one
end only would act between a declared space and a guessed coordinate
space, and its adjoint would be posed under neither reading. So
``admit_matrix`` requires both ends or neither, the same predicate
``posed`` applies to the adjoint, and refuses the half-posed carrier when
it is built (`[M]` 2026-11-02, the #683 census on ``56b54f76``: 0 of 936
``SparseAssembledOperator`` constructions in the gate suites it ran (named
on :ref:`assembly-the-carrier`) were half-posed, so the refusal moved no caller).

.. _spaces-riesz-legs:

The Riesz legs: the metric as two arrows, and the adjoint as their composition
------------------------------------------------------------------------------

The metric object is applied through three verbs on the space
(:meth:`~orpheus.numerics.space.FunctionSpace.apply_metric`,
:meth:`~orpheus.numerics.space.FunctionSpace.apply_inverse_metric`,
:meth:`~orpheus.numerics.space.FunctionSpace.inner_product`). Two of them
are also **arrows**: operators with a declared domain and codomain, which
the operator algebra can compose like any other operator. They are the
**Riesz legs**. This section is their one definition.

**The mathematics.** A finite-dimensional real Hilbert space :math:`V`
with symmetric positive-definite metric :math:`G` is isomorphic to its
dual :math:`V^{*}` (the space of linear functionals on :math:`V`), and
the isomorphism is fixed by the metric. The Riesz representation theorem
states it: every functional :math:`f \in V^{*}` is the pairing with
exactly one vector, :math:`f(x) = \langle v_f, x\rangle_G` for all
:math:`x` (:cite:`Kreyszig1978` §3.8, Theorem 3.8-1, p. 188). In coordinates the map from a
vector to the functional it represents multiplies by :math:`G`, and the
inverse map multiplies by :math:`G^{-1}`. Differential geometry names the
same pair the **musical isomorphisms** of a metric, :math:`\flat`
("flat", which lowers an index) and :math:`\sharp` ("sharp", which raises
one) (:cite:`Lee2018` Ch. 2, "Raising and Lowering Indices", p. 26), and
ORPHEUS adopts those names. Lee's :math:`\sharp` is the inverse of
:math:`\flat` and needs a nonsingular metric; the raising leg below
extends it to a singular one through the pseudo-inverse, which is
ORPHEUS's choice and not Lee's:

.. (V&V scope note) Definitional: it STATES what the leg applies at V and
   at V* (RieszLeg.apply delegates to V.apply_metric at V and to
   V.dual().apply_metric at V*, whose metric is G+),
   plus
   the arrow bookkeeping. Not a solver claim: no flux, no eigenvalue, no
   discretization error. Wired, L0, to the test a mutation of the
   lowering leg reddens: tests/gates/numerics/test_riesz_legs.py
   ::test_lowering_realizes_the_metric_pairing (G-H2, the defining
   pairing <flat x, y>_Euclid == <x, y>_G against a hand-spelled weight
   array, bitwise). The raising half's Moore-Penrose behaviour is pinned
   by G-H1's singular row (a 1/G raising leg reddens it and nothing else
   in the module), which is the witness of spaces-riesz-round-trip below
   and carries no marker. The dual-space admission row (G-H4,
   test_the_legs_admit_a_dual_space) reads the dual metric, not a leg's
   arithmetic, so it carries no marker either.

.. math::
   :label: spaces-riesz-lower-raise

   \flat_V : V \to V^{*}, \quad \flat_V\,x = G\,x ,
   \qquad\qquad
   \sharp_V : V^{*} \to V, \quad \sharp_V\,f = G^{+} f ,

.. implements:: spaces-riesz-lower-raise
   :by: orpheus.numerics.operator.RieszLeg.apply

   **Implemented by** the one leg class, whose ``apply`` is its pair's
   ``lower``, on the whole identification ``space.apply_metric(x)``: the leg
   contributes the ARROW (``domain`` the pair's space, ``codomain`` the
   partner) and borrows the arithmetic from the space, so the metric keeps
   one home. ``RieszLeg(V)`` is :math:`\flat_V`. ``RieszLeg(V.dual())`` is
   :math:`\sharp_V`: it applies ``V.dual().apply_metric(f)``, and the metric
   of :math:`V^{*}` is the primal's with its two faces swapped, so this is the
   Moore–Penrose pseudo-inverse of :ref:`spaces-metric-moore-penrose` on every
   metric realization, the same arithmetic as ``V.apply_inverse_metric(f)``.
   The spelling makes the leg ask its own domain :math:`V^{*}` whether
   ``f`` is a member: a :class:`~orpheus.numerics.space.Covector` is
   admitted and a typed member of :math:`V` refused
   (:ref:`spaces-membership`, :ref:`spaces-covector`).

where :math:`G^{+}` is the Moore–Penrose pseudo-inverse, the unique
matrix satisfying the four Penrose conditions :math:`G G^{+} G = G`,
:math:`G^{+} G G^{+} = G^{+}`, :math:`(G G^{+})^{\mathsf T} = G G^{+}`
and :math:`(G^{+} G)^{\mathsf T} = G^{+} G` (:cite:`Penrose1955` Theorem 1,
p. 406, stated there for the conjugate transpose; the inverse was first
defined by :cite:`Moore1920`, through conditions on column and row
spaces rather than these four equations). On an
invertible metric :math:`G^{+} = G^{-1}` and the pair is the Riesz map and
its inverse exactly. The defining property of the lowering leg is that
the Euclidean pairing of :math:`\flat x` with :math:`y` IS the metric
pairing, :math:`\langle \flat x, y\rangle = y^{\mathsf T} G x =
\langle x, y\rangle_G`, which is what the test G-H2
(``test_lowering_realizes_the_metric_pairing``) asserts bitwise.

Three facts about the dual end are load-bearing:

- **The dual space carries the inverse form.** :math:`V^{*}` has
  :math:`V`'s coordinates and the inverse Riesz form :math:`G^{+}` as its
  metric, :math:`\langle f, g\rangle_{V^{*}} = f^{\mathsf T} G^{+} g`
  (:ref:`spaces-dual-space`). That is the pairing the Riesz map induces on
  the dual: :math:`\langle \flat x, \flat y\rangle_{V^{*}} = x^{\mathsf
  T} G G^{+} G y = \langle x, y\rangle_V`. It is a distinct space,
  ``V.dual() != V``, so a composition chain tells a vector from a
  functional.
- **The legs are posed on every space, primal or dual.** On :math:`V^{*}`
  the lowering leg :math:`\flat_{V^{*}} : V^{*} \to V^{**} = V` applies
  :math:`G^{+}` and the raising leg :math:`\sharp_{V^{*}}` applies
  :math:`G`, so the double lowering is the identity on the metric's range:
  for :math:`w = [0.5, 2, 4]` and :math:`x = \mathbf 1`,
  ``RieszLeg(V.dual()).apply(RieszLeg(V).apply(x))``
  returns :math:`x` exactly (`[M]` 2026-10-21, the archivist's probe on
  the S6 worktree; gate G-H4, ``test_the_legs_admit_a_dual_space``, and
  ``test_dual_metric.py`` L1 and L2).
- **A leg's transpose has the leg's matrix at the dual ends, and the
  adjoint of a leg is the leg of the dual pair.** Every shipped metric
  realization is symmetric (a diagonal weight, or a
  :class:`~orpheus.numerics.metric.DenseMetric` admitted only through its
  symmetry guard, or a
  :class:`~orpheus.numerics.metric.FactoredMetric` built from such
  factors), so the matrices of :math:`\flat^{\mathsf T}` and
  :math:`\flat` are equal, and both legs report
  :attr:`~orpheus.numerics.operator.LinearOperator.is_adjointable`, so
  their ``.dual()`` runs. The ends are those of a transpose,
  :math:`\flat^{\mathsf T} : \mathrm{partner}(V)^{*} \to V^{*}`, so the
  transpose lowers at :math:`\mathrm{partner}(V)^{*}`
  (:meth:`~orpheus.numerics.identification.RieszPair.transpose`). That
  space is :math:`V` on the whole identification (:math:`V^{**} = V`) and
  another space on a label arm, where ``apply_transpose`` refuses a member
  of :math:`V`. Both ends of a leg are declared spaces, so its
  adjoint is :func:`~orpheus.numerics.operator.posed`, and the Hilbert
  adjoint is the law :math:`\flat_V^{*} = \sharp_V`. With
  :math:`W = V^{*}` in :eq:`spaces-adjoint-riesz-composition`,
  :math:`\flat_V^{*} = \sharp_V \circ \flat_V^{\mathsf T} \circ
  \flat_{V^{*}} = G^{+}\,G\,G^{+} = G^{+}` (the second Penrose
  condition), which is what ``RieszLeg(V.dual())`` applies (`[M]` 2026-10-21: on the weights
  above ``RieszLeg(V).H.apply(y)`` equals
  ``RieszLeg(V.dual()).apply(y)`` to the printed digits; gate
  ``test_dual_metric.py`` L3, by reciprocity).

The round trip, and the Moore–Penrose choice on the kernel
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A metric that is only positive **semi**-definite has a kernel, and the
S\ :sub:`N` boundary trace carries one: the trace metric is
:math:`|\Omega\cdot\hat n|\,w_n\,A_f`, which vanishes on the tangential
ordinates (:ref:`bc-trace-structure`; on one face the kernel is exactly
the rows neither :ref:`half-trace <bc-half-trace>` carries). Composing the
legs then does not return the identity. From the third and fourth Penrose conditions, with
:math:`G` symmetric:

.. (vv-status rationale) An identity of the pseudo-inverse, not a solver
   claim: G⁺G is the orthogonal projector onto range(G) for any symmetric
   G (Penrose conditions 1, 2 and 4). Implemented by
   the composition of the two legs (RieszLeg(V.dual()) after
   RieszLeg(V)), which forms exactly
   apply_inverse_metric(apply_metric(x)) (S6b, ruling 74; the space's
   ``project_live`` method is retired, its oracle lives in
   tests/gates/numerics/_space_oracles.py). Its measurement is
   tests/gates/numerics/test_riesz_legs.py G-H1: identity on a strictly
   positive metric (the positivity precondition asserted), the
   kernel-zeroing projector on a singular diagonal one, and non-finite
   values refused. [M] 2026-09-22 a 1/G raising leg reddens exactly the
   singular row, 1 of the module's 11 tests. The projector's own gates are
   tests/gates/numerics/test_quotient_metric.py B3, B3b and B4 (♯∘♭ = P
   bitwise).
.. vv-status: spaces-riesz-round-trip documented

.. math::
   :label: spaces-riesz-round-trip

   \sharp_V \circ \flat_V \;=\; G^{+} G \;=\; P_{\operatorname{range}(G)} ,

.. implements:: spaces-riesz-round-trip
   :by: orpheus.numerics.operator.RieszLeg.apply

   **Implemented by** the leg applied twice,
   ``(RieszLeg(V.dual()) @ RieszLeg(V)).apply(x)``: the leg at :math:`V`
   first and the leg at :math:`V^{*}` after it, the round trip of the two
   arithmetics, ``apply_inverse_metric(apply_metric(x))``, read through the
   space so a composite applies it block by block (:ref:`spaces-quotient`).
   The composite adjoint uses the legs in the other order around an operator
   (below). The identity is what makes the legs *honest* on a singular
   metric, and it is measured by G-H1.

the orthogonal projector onto the range of :math:`G`. It is the identity
exactly when :math:`G` is strictly positive. On a diagonal metric with
zero weights it zeroes those slots and keeps the others, which on a trace
block is the **tangential-zeroing projector**. On a dense singular metric
it is not diagonal at all: `[M]` 2026-09-22, a rank-2 symmetric
:math:`G = BB^{\mathsf T}` on :math:`\mathbb R^4` (``B`` a seeded
:math:`4\times 2` Gaussian draw) through
:class:`~orpheus.numerics.metric.DenseMetric`, the round trip built
column by column is symmetric, idempotent and of rank 2, and has
off-diagonal entries of order :math:`10^{-1}` (the probe is
``scratch/_definitions/riesz_probe.py``). It also equals
:math:`G^{+}G` to the last bit, which is not an independent check:
:class:`~orpheus.numerics.metric.DenseMetric` stores
the exact hermitian-decomposition inverse as its inverse face. A gate asserting
``♯∘♭ == id`` would therefore be blind to a ``1/G`` raising leg on every
strictly positive fixture and a false red on a legal trace space, which
is why G-H1 carries a singular fixture beside the positive one: `[M]`
2026-09-22, a ``1/G`` raising leg installed in-process reddens exactly
that singular row, 1 of the module's 11 tests, and the unmutated run
reads 11 of 11 green.

**Why the pseudo-inverse and not some other inverse.** The kernel is
exactly where the metric cannot see: a vector :math:`z \in \ker G`
pairs to zero with everything. So wherever :math:`\sharp` is used to
solve for a vector from its pairings, that vector is determined only up
to :math:`\ker G`, and :math:`G^{+}` picks one representative, the one
with no component in :math:`\ker G`. Because :math:`G` is symmetric,
:math:`\operatorname{range}(G)` and :math:`\ker G` are Euclidean-orthogonal,
so this is also the representative of least Euclidean norm. The next
subsection shows the choice is exact for the adjoint whenever the
operator does not carry kernel content into what the codomain metric
measures. :math:`G^{-1}` does not exist there (:func:`numpy.linalg.inv`
raises on every dense angular Gram the tree builds,
:ref:`spaces-metric-moore-penrose`),
and a reciprocal :math:`1/w` would put infinities in the tangential
slots.

The adjoint is the legs composed around the transpose
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For an operator :math:`A : V \to W` between spaces with metrics
:math:`G_V` and :math:`G_W`, the Hilbert adjoint :math:`A^{*} : W \to V`
is defined by reciprocity (:cite:`Kreyszig1978` §3.9, Definition 3.9-1,
p. 196, for genuine Hilbert spaces, where it exists and is unique):

.. math::

   \langle A x, y\rangle_W \;=\; \langle x, A^{*} y\rangle_V
   \qquad \text{for all } x \in V,\; y \in W .

Here :math:`W` is the codomain *space*, the spelling the code uses; the
subscript :math:`W` on a norm elsewhere on this page, as in
:eq:`spaces-pseudo-inverse-parseval`, names the quadrature-weighted
pairing instead. In coordinates the left side is :math:`(Ax)^{\mathsf T} G_W y =
x^{\mathsf T}\,(A^{\mathsf T} G_W y)` and the right side is
:math:`x^{\mathsf T} G_V\,(A^{*}y)`. Equal for every :math:`x` means
:math:`G_V\,(A^{*}y) = A^{\mathsf T} G_W\, y`. Solving with the
pseudo-inverse and reading the product right to left gives three arrows:

.. (V&V scope note) The arrow-typed factorization of the Hilbert
   adjoint: with V = W and G⁻¹ read as the pseudo-inverse it IS
   g-adjoint-definition, one quantity in two spellings (X4), not a
   second definition. Not a solver claim. Wired, L0, to the two tests a
   mutation of either leg reddens, both in
   tests/gates/numerics/test_riesz_legs.py (G-A1):
   ::test_adjoint_apply_is_bit_identical_to_the_inline_formula (the
   composition bit-identical to G_V⁺ Aᵀ(G_W y)) and
   ::test_adjoint_transpose_is_the_leg_theorem ((A*)ᵀ = ♭_W A ♯_V
   bit-identical to a hand-built right side, with a wrong-order negative
   leg). G-H3 (counting spies proving the composite ROUTES through the
   legs) and the dagger-dual square stay green under a leg mutation and
   carry no marker. The per-leg mutation battery
   tests/gates/sn/architecture/test_monomorphic_leaves.py
   ::test_each_riesz_leg_is_individually_load_bearing exercises the same
   legs on the SN leaves.

.. math::
   :label: spaces-adjoint-riesz-composition

   A^{*} \;=\; \sharp_V \circ A^{\mathsf T} \circ \flat_W ,
   \qquad
   W \xrightarrow{\;\flat_W\;} W^{*}
     \xrightarrow{\;A^{\mathsf T}\;} V^{*}
     \xrightarrow{\;\sharp_V\;} V ,

.. implements:: spaces-adjoint-riesz-composition
   :by: orpheus.numerics.operator.AdjointOperator

   **Implemented by** the dagger arrow, which builds the three factors AT
   CONSTRUCTION from the inner operator's two ends: the codomain's
   lowering leg, the metric-free dual arrow (the object ``inner.dual()``
   returns, constructed directly), and the domain's raising leg;
   ``apply`` is their composition and nothing else.

.. implements:: spaces-adjoint-riesz-composition
   :by: orpheus.numerics.operator.LinearOperator.dual

   **Implemented by** the middle factor's public mint: the dual arrow
   :math:`A^{\mathsf T} : W^{*} \to V^{*}` is the representation
   transpose carried between the dual spaces, and every metric lives in
   the legs, never here. The adjoint does not call this verb; it
   constructs the same class directly.

read as: lower the output-side vector to a functional on :math:`W`, pull
that functional back along :math:`A` (the metric-free transpose, between
the dual spaces), and raise the result to a vector of :math:`V`. With
:math:`V = W` and :math:`G^{-1}` read as :math:`G^{+}` this is
:eq:`g-adjoint-definition`, :math:`A^{\dagger} = G^{-1}A^{\mathsf T}G`;
the two labels are one quantity, the composite page's endomorphic
spelling and this page's arrow-typed one, and the second is the one that
generalises to :math:`V \ne W`.

.. _spaces-adjoint-kernel-condition:

**When the kernel is non-trivial the reciprocity is exact under one
condition.** Substituting the pseudo-inverse and using
:math:`G_V G_V^{+} = G_V^{+} G_V = P_{\operatorname{range}(G_V)}`,

.. math::

   \langle A x, y\rangle_W - \langle x, A^{*} y\rangle_V
   \;=\; x^{\mathsf T}\bigl(I - G_V G_V^{+}\bigr) A^{\mathsf T} G_W\, y
   \;=\; \bigl\langle A\,P_{\ker G_V}\,x,\; y\bigr\rangle_W ,

so the identity holds for every :math:`x` and :math:`y` if and only if
:math:`A` maps :math:`\ker G_V` into :math:`\ker G_W`, and it holds for
every :math:`x \in \operatorname{range}(G_V)` unconditionally. `[M]`
2026-09-22, twice. In plain numpy (``scratch/_definitions/riesz_probe.py``,
one draw), a random :math:`A : \mathbb R^4 \to \mathbb R^3` against the
rank-2 :math:`G_V` above: the defect equals the predicted
:math:`\langle A P_{\ker} x, y\rangle_W` to a relative
:math:`1.8\times10^{-15}` and vanishes to :math:`4\times10^{-15}` on
:math:`x \in \operatorname{range}(G_V)`. Through the production arrow
(``A.H`` on a space carrying a rank-2
:class:`~orpheus.numerics.metric.DenseMetric`,
``scratch/_definitions/riesz_production_probe.py``), over 200 seeds: the
defect matches the prediction to a median relative
:math:`3.5\times10^{-16}` and at most :math:`2.1\times10^{-13}`, and on
:math:`\operatorname{range}(G_V)` it is at most
:math:`7.4\times10^{-14}` of the pairing; a positive-definite control
metric reads a defect at round-off.

On the S\ :sub:`N` trace block the kernel is the tangential rows, and
the condition holds there exactly, though not only through the trace
selectors. `[M]` 2026-09-22 (#493) on a 2-D Cartesian
``Quadrature.product(4, 4)`` problem (a non-square :math:`3\times4`
mesh, two groups, two materials, posed through
:class:`~orpheus.sn.problem.SNProblem`), where 224 of the composite's
832 degrees of freedom are tangential (on every face, 8 of the 16
ordinates graze it): the loss :math:`A = (L + C) - S - N_{2n} - B` maps
each of the 224 tangential unit vectors to exactly zero and writes
nothing into a tangential row, so the predicted defect
:math:`\langle A P_{\ker} x, y\rangle_W` is bitwise zero on 20 of 20
seeds under vacuum, reflective and mixed boundaries, and the measured
reciprocity defect is at most :math:`1.5\times10^{-14}` of
:math:`|\langle A x, y\rangle_W|` (the linear-discontinuous closure
reads the same: 448 tangential columns exactly zero, defect at most
:math:`2.6\times10^{-14}`). Two mechanisms carry it. The boundary law
:math:`B` reads and writes the trace only through the selectors of
:eq:`bc-trace-restriction-pair`, whose index sets exclude the
tangential rows. The streaming operator :math:`L` writes the trace only
through the same selectors, but it does **read** the tangential rows:
the multi-dimensional sweep walk carries a grazing ordinate (one with
:math:`\mu_a = 0` along an axis :math:`a`) as if it moved in the
positive :math:`a` direction, and takes its inflow from the whole slot
of the lower :math:`a` face rather than through a selector. That read
never reaches a weighted row, because it is multiplied by the ordinate's
streaming coefficient :math:`|\mu_a|/\Delta_a`, which is exactly
``0.0``: every shipped rule's tangential cosines are exact zeros, and
the trace metric and the streaming stencil read the same cosine. A
coefficient :math:`\delta` (relative to the largest one) in its place
leaves the streaming operator a defect of about :math:`15\,\delta` of
the pairing (measured at :math:`\delta = 10^{-3}` and
:math:`10^{-13}`), so the exactness depends on that cosine being
exactly zero. Writing into a tangential row, by contrast, can never
break the identity, because the codomain metric gives those rows zero
weight: that every output of the loss is zero on the tangential rows is
true (:ref:`g-adjoint`, Key Facts), but it is not the reason for the
exactness. Two gates in
``tests/gates/sn/operators/test_g_adjoint_reciprocity.py`` pin it on the same
``product(4, 4)`` box (with mixtures of their own), under vacuum and
reflective boundaries. The
claim-level gate is the two ``cart2d_product44`` rows of
``test_g_adjoint_reciprocity_full_block``, which read the reciprocity
functional itself and, their docstring records, redden when the grazing
streaming coefficient is :math:`10^{-8}` of the largest but not at
:math:`10^{-13}`. The structural gate is
``test_tangential_trace_slots_are_a_zero_summand_of_the_loss``, which
asserts bitwise that the loss maps every tangential unit vector to zero
and writes nothing into a tangential row; it resolves the coefficient
down to :math:`10^{-13}` and also sees the two defects the functional
is blind to, a write into a tangential row and a tangential ordinate
misclassified as inflow or outflow.
`[REFUTED 2026-09-22]` for the question "what makes the
S\ :sub:`N` adjoint exact": this paragraph said until then that an
operator reaching the trace block only through the selectors "can
neither read nor write those rows"; the fact the measurement
establishes is that :math:`L` reads them and multiplies the read by an
exact zero.

**What the arrow form buys over the arithmetic.** The composition
:math:`G_V^{+}\,A^{\mathsf T}(G_W\,y)` could be, and until CS4c step 1
(2026-08-30) was, written inline. Promoting the factors to arrows is what
the operator algebra needs from them, for four reasons:

#. **The metric keeps one home.** Each leg delegates to the space's
   resolved :class:`~orpheus.numerics.metric.HilbertMetric`, so the
   adjoint serves a diagonal weight, a dense Gram and a composite
   bulk :math:`\oplus` trace metric (a singular trace block included)
   through the same three calls; G-A1 pins the leg composition
   bit-identical to the pre-leg inline formula (`[M]` 2026-09-22, the
   eleven tests of ``test_riesz_legs.py`` and the 40 rows of the per-leg
   battery pass under ``python -O -m pytest``).
#. **The dagger laws become structure.** ``A.H.H is A`` is an object
   identity (where the inner descends to the quotient,
   :ref:`operator-adjoint-descent`, the adjoint of the adjoint returns the
   inner operator), and
   the transpose of the adjoint is a theorem of the legs,
   :math:`(A^{*})^{\mathsf T} = \flat_W \circ A \circ \sharp_V`, since
   the metrics are symmetric. That theorem is what made ``A.H``
   adjointable and closed #375.
#. **Each factor is a separately mutable seam.** A mutation that drops
   the metric from both legs at once is a similarity transformation, and
   a similarity is invisible wherever the operator commutes with the
   metric; a mutation that drops one leg is not. Splitting the paired
   mutation into single legs moved the ledger battery from 9 of 20 to
   20 of 20 rows red (the SN development history's Riesz-legs entry,
   :ref:`sn-development-history`; the battery re-measures itself in
   ``test_monomorphic_leaves.py::test_each_riesz_leg_is_individually_load_bearing``).
#. **The adjoint needs both ends, so an operator without them has none.**
   The legs are built from ``inner.domain`` and ``inner.codomain``. An
   operator that has not declared its spaces therefore has no Hilbert
   adjoint to take, and :class:`~orpheus.numerics.operator.AdjointOperator`
   refuses it at construction with
   :class:`~orpheus.numerics.operator.MissingAdjoint`, rather than
   silently applying the Euclidean transpose under the adjoint's name.
   The only exemption is the metric-free stratum (the canonical maps, the
   identity and the zero, commute with every metric,
   :class:`~orpheus.numerics.operator.CanonicalMap`), whose missing
   end becomes an :class:`~orpheus.numerics.operator.IdentityOperator`
   leg. On a space whose metric has a kernel the adjoint is read modulo that
   kernel: :math:`G^{+}G x` and :math:`x` are one element, so the identity is its own adjoint
   there, and the sum :math:`2.5\,\mathrm{id}_V + B` and the sum with the adjoint of :math:`2.5\,\mathrm{id}_V` act alike.
   A field multiplier commutes only with a diagonal metric and is not
   exempt (`#625 <https://github.com/deOliveira-R/ORPHEUS/issues/625>`_). This is why
   the adjoint requires a **bound operator** (:ref:`bound-operator`).

**Where it is realised.** The leg is one operator class,
:class:`~orpheus.numerics.operator.RieszLeg`, built from a Riesz pair or,
on the whole identification, from a space: ``RieszLeg(space)`` lowers and
``RieszLeg(space.dual())`` raises. :meth:`LinearOperator.dual
<orpheus.numerics.operator.LinearOperator.dual>` mints the dual arrow.
:class:`~orpheus.numerics.operator.AdjointOperator`, reached as ``A.H``,
builds the three factors from the operator's two ends,
``RieszLeg(A.domain.dual()) ∘ A.dual() ∘ RieszLeg(A.codomain)``, and
composes them. The space carries no
leg property: the ``FunctionSpace.riesz_lower`` and
``FunctionSpace.riesz_raise`` properties, which no production code read
(`[M]` 2026-09-22, an AST census of ``orpheus/``), retired in S1 of the
numerics untangling (2026-10-19), when the space lost its operator
imports. The landing of the legs (CS4c steps 1–2, commits ``68a9c9f3``
and ``733d96f3``) is recorded in the S\ :sub:`N` development history
(:ref:`sn-development-history`).

.. _spaces-dual-space:

The dual space: the covectors, carrying the inverse form
--------------------------------------------------------

:math:`V^{*}` is the space of linear functionals on :math:`V`. In
coordinates a functional is an array of :math:`V`'s shape, so the dual has
the primal's coordinates; what makes it a different space is its metric.
The Riesz map :math:`\flat = G` is an isometry from :math:`V` onto its
dual exactly when the dual pairs functionals through the inverse form,

.. math::

   \langle f, g\rangle_{V^{*}} \;=\; f^{\mathsf T}\,G^{+}\,g ,
   \qquad
   \langle \flat x, \flat y\rangle_{V^{*}}
   \;=\; x^{\mathsf T} G\,G^{+} G\, y \;=\; \langle x, y\rangle_V ,

with :math:`G^{+}` the Moore–Penrose pseudo-inverse
(:ref:`spaces-riesz-legs`; :math:`G G^{+} G = G` is the first Penrose
condition, so the isometry holds on a singular metric too). ORPHEUS spells
this as two objects, one per side of the metric/space split.

**The metric of the dual.** :meth:`HilbertMetric.dual
<orpheus.numerics.metric.HilbertMetric.dual>` returns a
:class:`~orpheus.numerics.metric.DualMetric`, the primal metric with its
two faces swapped: its ``apply`` is the primal's ``apply_inverse`` and its
``apply_inverse`` the primal's ``apply``. Every realization already stores
both faces (a :class:`~orpheus.numerics.metric.DiagonalMetric` its weights
and their pseudo-inverse, a :class:`~orpheus.numerics.metric.DenseMetric`
:math:`G` and its stored exact inverse), so the dual
computes no new inverse and its arithmetic is the primal's, bit for bit.
That is why the dual is one wrapper over every realization rather than a
``DiagonalMetric(1/w)``: the reciprocal re-inverted differs from the
pseudo-inverse in the last bit, and :math:`1/(1/w) \ne w` in floating
point. The dual is cached per metric object and is an involution by object
identity, ``m.dual().dual() is m``, because :math:`(G^{+})^{+} = G` for a
symmetric positive semi-definite form. A
:class:`~orpheus.numerics.metric.FactoredMetric` duals each block,
:math:`(G_1\otimes G_2)^{+} = G_1^{+}\otimes G_2^{+}`, so the dual of a
product metric stays a positioned product whose entries are the blocks'
:class:`~orpheus.numerics.metric.DualMetric`\ s. Gates:
``tests/gates/numerics/test_dual_metric.py`` M1, M1b (the face swap and
its positioned block form, bitwise), M2 (the involution), M3 (a dense dual
computes no inverse: a spy on ``_exact_inverse`` counts zero calls) and M4 (the
inner product keeps its one spelling, :ref:`spaces-metric-one-spelling`).

**The dual of a space is one verb on each arm.** ``TensorSpace.dual()`` flips the variance of every factor (the kind and the chart, and the subquotient's dual), keeps the axes
and installs the carrier pair swapped; :meth:`DirectSumSpace.dual
<orpheus.numerics.direct_sum.DirectSumSpace.dual>` is the sum of its summands' duals under the same labels, with the carrier's two zero
factories swapped. Neither wraps its primal, and no class stands for "the dual of V": the dual of a space is a space of the same arm, so its identity,
its metric verbs and its member class are the arm's. Its pairing is the inverse form. `[M]` 2026-12-06, at the tip: a diagonal space with weights
:math:`[0.5, 2, 4]` and :math:`x = \mathbf 1` pairs :math:`\langle x, x\rangle_V = 6.5` and
:math:`\langle x, x\rangle_{V^{*}} = 2.75 = \sum_i w_i^{-1}`. Gates: S1 (the dual reads the inverse metric bitwise), S2, S2b and S2c
(the dual pairing is the pairing of the raises, against an exact rational inverse on the dense fixture).

.. dropdown:: First got wrong: the dual was a class that wrapped its primal (until N07)
   :color: muted

   The dual of a leaf space was an instance of a class, ``DualSpace``, whose content was its primal. It copied no axes, weights or metric object: its
   resolved metric was the primal's, dualised, and read per call through the primal; its constructor refused a shape that was not the primal's
   and any metric source of its own (``ValueError``), since such a dual would disagree with its primal. `[M]` 2026-10-21, the archivist's probe on
   the S6 worktree: on the dense fixture of ``test_dense_metric.py`` (the exact-binary
   :math:`G = [[2, 0.5, 0], [0.5, 1, 0.25], [0, 0.25, 4]]`) and :math:`x = \mathbf 1`, the primal paired :math:`\langle x, x\rangle_V = 8.5` and
   the dual :math:`\langle x, x\rangle_{V^{*}} = 1.3`, which is :math:`x^{\mathsf T}G^{+}x` to the last two bits (gates S3 and R4, the primal as
   the content and the refusals, were its own). The wrapper was retired at N07, with the leaf it was the last builder of
   (the specification of the unit, section 6.8). `[R]` The reason it could go is that the dual is the Klein action on the factors
   (:ref:`spaces-tensor-of-factors`) and needs no second object: a tensor space reaches its dual by flipping its slots and a direct sum by dualising its
   summands, and at the tip each arm answers ``dual()`` without a wrapper.

**V\* is not V** (ruling 75 of ``.claude/plans/numerics_untangling.md``).
A dual space never equals a primal space, in either order of the comparison:
``V.dual() == V`` is ``False`` and ``V == V.dual()`` is ``False``, because the variance of every factor is part of the factor, a factor is part of the
identity key of a tensor space, and a direct sum's key is its summands' keys, so covariance travels into a composite. Two duals are equal iff their
primals are. `[M]` 2026-12-06, at the tip: ``V.dual() == V`` reads ``False`` on a tensor space and on a direct sum, ``V.dual().dual() is V`` reads
``True`` on both, and the dual of a direct sum equals the sum of the duals of its summands. Covariance is therefore part of a space's identity, and the
composition guard refuses a covector where a vector is expected: ``R @ R.dual()`` and a sum joining :math:`V` and
:math:`V^{*}` raise
:class:`~orpheus.numerics.operator.IncompatibleOperatorComposition`
(gates S4, S5, G1, G2).

**One dual per space.** The dual is a function of the space alone, so
``V.dual()`` is memoised on the space: ``V.dual() is V.dual()``, and
``V.dual().dual() is V`` (the involution :math:`V^{**} = V`, by object
identity). The
memo is what bounds the dual arrows' cost: an adjoint solve rebuilds its
dual arrows on every matvec (``OperatorProduct.dual`` rebuilds a word's
dual word each call, `#632 <https://github.com/deOliveira-R/ORPHEUS/issues/632>`_),
and each arrow asks for its ends' duals. `[M]` 2026-10-21, the S6a
verification spec's probe p1 (``solve_sn_adjoint`` on the 3-region 2-group
slab, GL-8, 40 cells): without the memo one solve minted 5 645
dual spaces, and 10 965 at tight tolerances, every one from a dual
arrow's ``domain`` or ``codomain``; with it, 2 (the duals of the interior
and the trace block). The gate is ``test_dual_metric_sn.py`` K2: the mint
count is the same at two tolerance settings that run different numbers of
outer iterations, and is bounded by the number of distinct primals.

**The dual of a composite is the composite of the duals.** Duality is
additive on a direct sum and multiplicative on a tensor product, so a
composite space's dual is built from its members' duals and never wrapped
(a wrapper would have had no member metrics to read, and would have paired Euclidean):

.. math::

   (V_{\rm bulk} \oplus V_{\rm trace})^{*} = V_{\rm bulk}^{*} \oplus V_{\rm trace}^{*},
   \qquad
   (V \otimes W)^{*} = V^{*} \otimes W^{*} .

A :class:`~orpheus.numerics.direct_sum.DirectSumSpace` duals each of its
summands under the same label (the full field's bulk and trace, a coupled
system's systems) and swaps the two mints of its carrier, since this space's
cotangent zero is the zero of its dual; a
:class:`~orpheus.numerics.space.TensorSpace` duals its factors. Each arm
defines the one hook ``_make_dual``, and the memo and the involution are the
base's. The composite's metric verbs then
dispatch to the member duals' inverse forms. `[M]` 2026-10-21, the archivist's
probe: for :math:`V` with weights :math:`[0.5, 2, 4]`, :math:`W` with
weights :math:`[3, 5]` and :math:`x = \mathbf 1`,
``(V * W).dual() == V.dual() * W.dual()`` and its pairing reads
:math:`1.4\overline{6} = \sum_{ij} w_{V,i}^{-1} w_{W,j}^{-1}`. Gates:
``test_dual_metric_sn.py`` C1 (a composite dual reads the member inverse
metrics), C2 (it is the biproduct of the member duals), R2b
(the dual of the coupled carrier and of its full-field member is the
composite dual).

The tensor product reads each factor's form once, through the factor
(:ref:`spaces-tensor-of-factors`), and a dual factor's form is the inverse
form, so a product with a dual factor pairs through :math:`G^{+}` (gate
``test_dual_metric.py`` R1).

.. dropdown:: First got wrong: the product builder read the raw fields of a dual factor (until 2026-10-21)
   :color: muted

   The builder resolved each factor's metric through the factor's own
   resolution (an axis-built factor's per-axis entries, a metric object, a
   dense-slot leaf's weights, a dual's inverse form), and a dual factor of the
   retired dual class carried no ``axes``, ``metric`` or weights of its own, so a builder
   that read those raw fields saw it as Euclidean: `[M]` 2026-10-21, the S6a
   elegance review's probe P3, on ``V.dual() * W`` the pairing read
   ``385.0`` where :math:`G^{+}\otimes w` gives ``163.25``, before the
   builder was changed to read each factor's resolved metric.

**The dagger–dual square commutes, as a law.** With every dual space
carrying its inverse form, the dual arrow
:math:`A^{\mathsf T} : W^{*} \to V^{*}` is a bound operator whose ends
give Riesz legs, and its Hilbert adjoint is the base composition
:eq:`spaces-adjoint-riesz-composition` over those ends,
:math:`(A^{\mathsf T})^{*} = \sharp_{W^{*}} A \,\flat_{V^{*}} = G_W A G_V^{+}`.
The transpose of the primal adjoint is the same matrix,
:math:`(A^{*})^{\mathsf T} = (G_V^{+} A^{\mathsf T} G_W)^{\mathsf T} =
G_W A G_V^{+}`, since both metrics are symmetric. The two are computed by
different routes (the base sandwich on the dual arrow, and the primal
adjoint's ``.dual()``) and agree bitwise, because a dual metric is its
primal with the faces swapped and the two routes run the same three
delegations in the same order. Gates: ``test_dual_metric.py`` D2 and
``test_dual_metric_sn.py`` C3 (bitwise on the S\ :sub:`N` carrier), R5
(reciprocity of the dual of a sum in the dual end metrics), and
``test_riesz_legs.py``'s dagger–dual row. D1 asserts that neither the dual
arrow nor the adjoint arrow defines a route of its own (``adjoint`` is not
in ``vars(_DualOperator)``, ``dual`` is not in ``vars(AdjointOperator)``).

.. _spaces-covector:

The co-vector: a member of :math:`V^{*}`, minted only by :math:`\flat`
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The dual space has a typed element:
:class:`~orpheus.numerics.space.Covector`, a
:class:`~orpheus.numerics.space.Member` whose ``space`` is
``V.dual()`` (unit U2b of ``.claude/plans/space_membership_covector_gauge.md``,
``[LANDED 64cc3a7a]``). It is the functional "pair with a density
:math:`w`", held as the coordinates that functional has in :math:`V^{*}`.
It is declared in ``space.py`` beside ``TensorSpace``, not in
``functional.py``, because :meth:`FunctionSpace.flat
<orpheus.numerics.space.FunctionSpace.flat>` mints it and the concept
order of the numerics package runs space before functional. It conforms
to the :class:`~orpheus.numerics.functional.Functional` Protocol
structurally (it exposes ``evaluate``).

**Why** :math:`\flat` **is the mint.** Let :math:`V` carry the metric
:math:`G` and let :math:`w` be a density on :math:`V` (a cross section,
or the constant function). The functional it defines is

.. math::

   f_w(x) \;=\; \langle w, x\rangle_V \;=\; w^{\mathsf T} G\, x
   \;=\; (G w)^{\mathsf T} x \;=\; \sum_i c_i\, x_i ,
   \qquad c \;=\; G\,w \;=\; \flat_V w ,

using :math:`G = G^{\mathsf T}`. The third equality is the whole design:
the metric can be moved off the argument and onto the density, once, and
what is left is the canonical pairing of :math:`V^{*}` with :math:`V`,
:math:`\langle c, x\rangle = \sum_i c_i x_i`. The canonical pairing is
defined before any metric exists (it is evaluation of a linear functional
on a vector), so it reads no metric, and the vector :math:`c` is the
unique representative of :math:`f_w` in those coordinates: two densities
define the same functional iff their flats agree, which on a
non-degenerate metric is iff they agree. This is the Riesz map of
:ref:`spaces-riesz-legs` (:eq:`spaces-riesz-lower-raise`) read as a
constructor: ``V.flat(w)`` is ``Covector(values=V.apply_metric(w),
space=V.dual())``, the same arithmetic as
:class:`~orpheus.numerics.operator.RieszLeg`, and the density
is itself asked to be a member of :math:`V` (typed, compared by content;
or a bare array of the exact shape, on every run). A co-vector's
``evaluate(x)`` is ``float(np.sum(c * V.coordinates_of(x)))``: the dual's
primal is asked whether :math:`x` is a member, so a member of an
equal-shape space with another metric is refused on every run.

The metric therefore enters at the mint and never at the pairing. Two
consequences follow, and each was a defect class before:

- **one place reads the measure.** A consumer that pairs a co-vector
  cannot re-apply the metric, or apply a different one: the pairing has
  no metric to apply. The energy-block leak of
  :ref:`spaces-form-only-on-a-modal-axis` (83 against 46) was two readers
  of one space choosing two metrics.
- **the membership question is asked of the right space.** The raising
  leg :math:`\sharp_V : V^{*} \to V` takes a co-vector and refuses a
  member of :math:`V` (:ref:`spaces-membership`).

**One mint, not two.** A first proposal kept two mints apart: the Riesz
map ``V.flat(w)``, which reads :math:`V`'s metric, and a "measure mint"
:math:`w\,\mu` against :math:`V`'s integration measure, from which a
reaction rate :math:`R = \int \sigma\varphi\,d\mu` would be born. They
agree whenever the space's metric is its integration measure (`[M]`
2026-10-30, the explorer's census: 20 085 of 20 085 physical-flux calls),
and differed only under a dense form positioned on a counting block, the
83-against-46 leak. The proposal was refuted for the design by the Riesz
uniqueness above: on a space with a measure the metric IS the measure,
so a second mint can only disagree where the space carries two metric
sources, and the right repair is to refuse the second source (U2a,
:ref:`spaces-form-only-on-a-modal-axis`), not to add a second
constructor. A space whose metric is a frame Gram (a moment head, a
frame face) is not a measure space; a reaction-rate co-vector on it is
the pullback of the nodal one along the reconstruction, never a second
flat (the plan's ruling; no consumer of that pullback exists yet).

**The integral is the covector of integration, and it is** :math:`\flat 1`
**only where every slot is in the chart of its axis's unit.**
:attr:`FunctionSpace.integral <orpheus.numerics.space.FunctionSpace.integral>`
is the co-vector :math:`\langle 1, \cdot\rangle_V`, an abstract member that each
arm builds from its factors: the tensor product, in slot order, of the
factors' covectors of integration on a tensor space, and their concatenation
on a direct sum (:ref:`spaces-axis-unit-chart`, which derives the covector of
one slot: the constant function's coordinates in the chart opposite to the
slot's). :attr:`FunctionSpace.unit <orpheus.numerics.space.FunctionSpace.unit>`,
the tensor product of the axes' units :math:`u = u_1\otimes\dots\otimes u_n`
(:attr:`~orpheus.numerics.axis.Axis.unit`, :ref:`spaces-axis-unit`), is
written in the charts of the axes' origins and not of the slots, so
:math:`\flat_V u` is the integral exactly where each slot is in its unit's
chart: ones on a nodal axis in the density chart, the carried unit on a modal
one. On a frame-dressed head the constant function's coordinates are its
moments :math:`\Phi^{\mathsf T} w`, not ones. `[M]` 2026-10-30, the
archivist's probe: the head of the level-symmetric S\ :sub:`4` frame at
:math:`L = 1`,
``frame_faces.basis_space(frame_faces.angular_frame(Quadrature.level_symmetric(sn_order=4), 1))``,
has shape :math:`(2, 3)` and unit
:math:`[[12.57, 0, 0], [0, 1.1\times10^{-16}, 0]]`, the first entry
:math:`4\pi`. So ``V.flat(np.ones(V.shape))`` is not the integral on a
head, and the code spells the integral only as ``V.integral``. On an
all-nodal cross-section space the unit is ones and ``integral`` reads
:math:`\sum_g\sum_i \varphi_{gi} V_i`. The co-vector is defined on both
arms: on a composite (bulk :math:`\oplus` trace) space ``flat`` and
``integral`` answer a ``Covector`` (`[M]`
2026-12-06, at the tip, on the sum of two diagonal tensor spaces), and the
composite's own verbs ask no membership (`#666 <https://github.com/deOliveira-R/ORPHEUS/issues/666>`_).
A bare :class:`~orpheus.numerics.space.Member` (no
:class:`~orpheus.numerics.field.Field` role) is an element of :math:`V`
with no physical role; the constant function ``integral`` lowers is
one.

**What it replaced.** ⟨1, ·⟩ was spelled four ways before U2
(`[M]` the explorer's census), and the specification found that only two
of the four were :math:`\langle 1,\cdot\rangle_V` (refuted for "the
four spellings fold onto one", spec §U2.3):

.. list-table:: The four spellings, and what each turned out to be
   :header-rows: 1
   :widths: 30 22 48

   * - Spelling before U2
     - What it is
     - At the U2 tip
   * - homogeneous ``space.inner_product(np.ones((ng, 1)), phi)``
     - :math:`\langle 1,\cdot\rangle_V`
     - ``space.integral.evaluate(phi)``; ``==`` (the metric applied to
       the unit, then one sum, both sides), gated by
       ``test_the_homogeneous_total_flux_is_the_integral_bit_for_bit``
   * - diffusion ``DiffusionSolver._volume_integral``
     - :math:`\langle 1,\cdot\rangle_V` on the bulk
     - ``bulk.integral`` minted once per solver and paired per outer; the
       method is retired (:doc:`/theory/methods/diffusion_1d`)
   * - inside ``IntegratedReactionRate``
     - :math:`\langle\sigma,\cdot\rangle_V`, not :math:`\langle 1,\cdot\rangle`
     - the integral pulled back through the cross section's multiplier,
       ``integral_pullback_covector`` (:ref:`spaces-rate-pullback`, :ref:`functional-category`)
   * - S\ :sub:`N` ``self.volume`` in ``add_to_group_rate``
     - the per-group spatial integral, a fibre integration
     - unchanged: it is the axis marginal over ``"spatial"``
       (:ref:`spaces-axis-unit`), not :math:`\flat 1`

**Refuted: a partial application of the inner product as the
co-vector.** The Phase 2 fixture of the layer-DAG campaign spelled ⟨w, ·⟩ as
``partial(space.inner_product, w)``. It was rejected for the design
(spec §U2.3 (iii)) on two structural reasons. It is not an element of
anything: it carries no space, so a pairing with it cannot ask whether
its argument is a member of the right one, and it re-applies the metric
on every call, where the co-vector reads it once. And it inherited the
outer-product hazard of the raw path: `[M]` 2026-10-30, the elegance
review's probe1, a flat :math:`(n_g,)` carrier against an
:math:`(n_g, 1)` density was admitted and read 0.285 and 0.225 (the
second is ERR-122's number). The fact it establishes stands: a functional
held as a closure over a verb is untypable, which is why the co-vector is
a value.

**Gates.** ``tests/gates/numerics/test_covector.py`` (L0), one row per
law: the mint lands in :math:`V^{*}` and not in :math:`V`; the raw
constructor handed :math:`G w` equals ``V.flat(w)`` bit for bit (the
user's ruling R1: a raw and a specialised constructor build one object);
the pairing equals a hand triple sum
:math:`\sum_g\sum_i \sigma_{gi}\varphi_{gi} V_i` written with no
production primitive, to six rounding units; a co-vector minted on an
equal-shape space :math:`W` refuses a member of :math:`V`, and ``flat``
refuses a density from :math:`W`; :math:`\sharp\flat\sigma = \sigma` and
:math:`\sharp` refuses a member of :math:`V`; linearity in the carrier
and in the density; the unit is ones on an all-nodal space (and, until N07, on an
axes-less one); on an all-nodal space (every slot in its unit's chart)
``integral`` is ``flat(unit)`` bit for bit; on the dressed
head ``integral`` agrees with the space's own pairing
:math:`\langle u, c\rangle` (a route that builds no co-vector) and
``flat(ones)`` does not. `[M]` the U2b commit: the arms metric-twice
(``evaluate`` applies :math:`G` again), euclidean-flat (``flat`` forgets
:math:`G`), no-member, unit-ones and sharp-asks-V each redden their rows.

.. warning::

   **A dual arrow does not swap its carrier's role.** For
   :math:`S` : flux :math:`\to` source, ``S.dual()`` is typed
   :math:`W^{*} \to V^{*}` but its action still accepts a flux-classed
   field and returns a source-classed one, so ``S.dual().H`` cannot take
   ``S.dual()``'s own output. Covariance is typed on spaces, not yet on the
   carriers (`#633 <https://github.com/deOliveira-R/ORPHEUS/issues/633>`_).
   A test of a dual arrow samples the class its ``apply`` admits.

.. _spaces-quotient:

A degenerate metric is a quotient: rank and the live projector
--------------------------------------------------------------

A metric with a kernel (the S\ :sub:`N` trace's tangential ordinates,
where :math:`|\Omega\cdot\hat n| = 0`; dead moment-head slots; a
rank-deficient Parseval head) is an inner product on the quotient
:math:`V / \ker G`, not on :math:`V`. ORPHEUS keeps the coordinates and
lets the metric carry its kernel (ruling 74): the tangential values stay
where the sweep and the reflections read them, and no shape changes at any
trace, full-field or coupled carrier. `[M]` the S6 census
(``scratch/numerics_untangling/packages/S6_census/report.md``): 3 380 of
62 432 spaces built over the numerics and ``sn/operators`` suites have a
degenerate metric, in those three families.

Two readings make the quotient explicit:

- :meth:`HilbertMetric.rank(shape) <orpheus.numerics.metric.HilbertMetric.rank>`
  is the dimension of :math:`V/\ker G` on elements of ``shape``. A diagonal
  metric counts its nonzero broadcast weights; a dense metric uses
  ``matrix_rank`` at the same cutoff its stored pseudo-inverse uses, so the
  rank counts exactly the directions :math:`G^{+}` inverts; a factored
  metric multiplies its block ranks (a Euclidean block is full rank); a
  dual metric has its primal's rank, since :math:`G^{+}` and :math:`G`
  share their range. :attr:`FunctionSpace.rank
  <orpheus.numerics.space.FunctionSpace.rank>` reads its metric (the
  element size when the space is Euclidean), and a direct sum or a coupled
  space sums its members' ranks.
- The live projector (the test-side oracle ``project_live``, the space's own
  method having been retired)
  is :math:`P = G^{+}G` (:eq:`spaces-riesz-round-trip`), the orthogonal
  projector onto :math:`\operatorname{range} G = (\ker G)^{\perp}`. It is
  the identity on a non-degenerate space and zeroes the kernel
  coordinates of a diagonal degenerate one: for weights :math:`[1, 0, 2]`
  the rank is 2 and :math:`P\mathbf 1 = [1, 0, 1]` (`[M]` 2026-10-21, the
  archivist's probe). Two elements are the same element of the quotient
  iff their live projections agree, which is how a law that holds modulo
  the kernel is stated and gated.

**The adjoint is the quotient adjoint.** By the kernel condition
(:ref:`the kernel condition <spaces-adjoint-kernel-condition>`), reciprocity holds on every
:math:`x` iff the operator maps :math:`\ker G_V` into :math:`\ker G_W`.
`[M]` 2026-10-21, ruling 80 (``scratch/numerics_untangling/packages/S6bc_census/``,
probes ``p2_kernel.py`` and ``p3_leaves.py``): on the cylinder
``folded_product(2, 6)``, the sphere GL-7 and the slab GL-7, the
kernel-to-live block of every production S\ :sub:`N` operator is exactly
``0.0``, on 87 of 87 rows (the reflective and vacuum boundary, streaming,
scattering, :math:`N_{2n}`, fission, the radial-characteristic blocks and
the sweep); a control boundary operator that feeds a tangential slot into
a live one reads ``0.70``. Production ``.H`` equals
:math:`P_V A^{*} P_W` to :math:`2.1\times10^{-16}`. The adjoint laws are
therefore stated modulo the kernel:

- The door refuses an operator that does not send :math:`\ker G_V` into
  :math:`\ker G_W` (:ref:`operator-adjoint-descent`).
- ``A.H.H is A`` is a choice of representative on :math:`V/\ker G`. On the
  cylinder sweep the double adjoint computed out differs from :math:`A` by
  0.519, all of it on the kernel-to-kernel block (the sweep passes the
  tangential slots through as the identity), so the two agree after
  projection.
- Reciprocity, :math:`\flat^{*} = \sharp` and ``M @ M.inverse()`` are
  gated in the G-seminorm, never component by component on the kernel:
  :math:`M M^{-1} q = P q`, and :math:`M M^{-1} e_k = 0` on every dead
  slot :math:`k`.

Gates: ``tests/gates/numerics/test_quotient_metric.py`` (B1 the metric
rank against hand counts, B2 a Parseval head's rank against the sampled
harmonic rank, B3 and B3b the projector, B4 the round trip, B5 the
retraction closed form against the sandwich modulo the kernel) and
``tests/gates/sn/operators/test_quotient_adjoint_sn.py`` (T1 the trace
rank is the non-tangential count, K80 every degenerate-ended leaf maps
the kernel into the kernel, A1 to A3 the sweep's laws on the quotient).

.. _spaces-metric-propagation:

Composition: a dropped metric is a VALUE bug wearing a representation costume
-------------------------------------------------------------------------------

A new representation is invisible to every consumer that propagates the
old one by copying an array. Three such sites exist, and all three were
measured *silently wrong* on a dense-metric space before P7 taught them
— each failing in the flattering direction (reverting to Euclidean, or
to a plausible-looking value, with no error and no warning):

.. list-table:: The three propagation sites
   :header-rows: 1
   :widths: 26 37 37

   * - Site
     - Pre-P7 behaviour on a dense-metric operand
     - What it does now
   * - ``DualSpace.of`` (the retired dual constructor; the dual is now the verb
       ``dual()``)
     - copied ``inner_product_weights`` only, so the dual of a
       dense-metric space read the **plain Euclidean** pairing.
       `[M]` on the ``test_dense_metric`` fixture the dual read
       :math:`4.5` where the primal reads :math:`23.25`
     - the dual of a tensor space flips its factors' variances, so it
       carries the inverse form :math:`G^{+}`
       (:ref:`spaces-dual-space`) and reads
       :math:`x^{\mathsf T}G^{+}x`: there is no weights array to copy and no
       state that reads Euclidean
   * - ``TensorProductSpace.from_factors``, the product of whole spaces
       that unit N04 retired (the legacy ``*``)
     - densified the factor measures into one outer-product weight
       array — which has no slot for a matrix factor, so the dense
       factor was **dropped** and its block went Euclidean
     - **from 2026-09-07 (CS4c step 6 item 6.2a) the factored arm was
       the ONLY non-axis arm, and since N04 the product is a**
       :class:`~orpheus.numerics.space.TensorSpace` **whose metric is that
       arm alone**: a lazy
       :class:`~orpheus.numerics.metric.FactoredMetric` with one entry per
       slot, Kronecker never materialized, and the slot ``inner_product_weights``
       (deleted at N07) was never populated by a product at all.
       ⛔ This cell read *"grows a dense-factor arm: a lazy*
       ``FactoredMetric``\ *, one positioned entry per factor"* until
       then. That was true of P7 and it described an arm that was
       **inert**: `[M]` the step-6 activation census counted **0**
       entries across 11 SN runs (~450 product mints), because no factor
       reaching ``*`` on an SN path carried a metric OBJECT — the only
       production installs are the frame's
       ``DenseMetric.of(DenseMetric.symmetrised(discrete_gram), kernel=frame_gram_kernel(discrete_gram), side=MetricSide.GRAM)`` and the two ψ½ ray
       spaces, none of which enters a product. What 6.2a changed is the
       arm's REACHABILITY, not its existence: the dense arm it shared the
       dispatch with was gone, so every axes-less product took it from then on
   * - ``FrameBase.gram`` (retired 2026-09-08 → :meth:`gram_inverse <orpheus.numerics.frame_faces.CrossGramInverse.of>`)
     - ``replace(test_space, inner_product_weights=diagonal)`` on a
       dressed test space handed the **row-sum probe** a space whose
       ``apply_inverse_metric`` ignores that slot and applies its own
       matrix
     - **stripped** the metric object while installing the probe
       diagonal — the cross-Gram machinery must never inherit the
       trial-side Parseval dressing. ⭐ Item 6.2c-ii went further and made
       the state unspellable: the normalisation is now the typed arrow
       :class:`~orpheus.numerics.frame_faces.CrossGramInverse`, whose action
       reads the probe diagonal and NO space's metric
       (:ref:`frame-gram-inverse-arrow`)

The third is the sharpest, because it is not a missing feature but a
live projection error on a production path
(:func:`project <orpheus.numerics.frame_faces.project>`
is what homogenisation and condensation call). `[M]` on the overlap
frame — Gram
``[[1.25, 0.25], [0.25, 1.25]]``,
condition number :math:`1.50` — the pre-P7 spelling computes
:math:`G\,(Mf)` instead of :math:`\operatorname{diag}^{+}(Mf)` and
returns ``[7.0, 11.0]`` where the true projection is
:math:`[8/3,\,16/3]`: **162.5 %** wrong on the first component,
**106.3 %** on the second. Post-P7 that spelling is not merely wrong,
it is **unrepresentable** — the exclusivity guard refuses the
two-source space at construction, `[M]` with
``ValueError: space 'L2[coarse_cells(spatial_R1)]' carries BOTH dense
inner_product_weights and a metric object`` (the space name gained its
manifold at #429 tracker 2.1). The guard retired with the two fields at N07, because no space has a weights
field or a metric field to occupy twice, so the illegal state that
produced a 162 % value error is a state that cannot be spelled.

.. note::

   **The tensor product's laziness is the same discipline the axis path
   already follows.** :class:`~orpheus.numerics.metric.FactoredMetric`
   stores ``(block_shape, factor)`` pairs and applies them in sequence,
   each to its own index block; the Kronecker product
   :math:`G_1\otimes G_2\otimes\cdots` is never formed. The pairing is
   nonetheless exact against a densified reference: `[M]` a
   :math:`(3,)` dense-metric factor times a :math:`(2,)` weighted
   factor reads ``141.5``, bit-equal to
   :math:`y^{\mathsf T}\bigl(G\otimes\operatorname{diag}(w)\bigr)x`
   built with :func:`numpy.kron`, where dropping the dense factor would
   have read ``45.0``. On separable probes the pairing factorizes
   exactly, which is what makes a hand-derived pin possible:
   :math:`23.25 \times 2.5 = 58.125` in exact binary fractions.

.. warning::

   **This does NOT mean an axis-built product can carry a matrix.**
   :eq:`spaces-axis-product` says the metric of an ``of_axes`` product
   is :math:`\bigotimes_a G_a` with
   :math:`G_a = \operatorname{diag}(w_a)` or :math:`I`, and that
   remains exactly true — see :ref:`spaces-metric-not-on-the-axis`. The
   :class:`~orpheus.numerics.metric.FactoredMetric` arm belongs to the
   **legacy** ``*`` composition, which takes whole *spaces* as factors
   and therefore can meet one that carries a metric object. ⛔ This
   paragraph closed *"The two paths were not unified by P7 and CS2 still
   retires the second"* until **2026-09-07**. The retirement it promised
   landed as **CS4c step 6 item 6.2a** — and what retired is the
   *densifier*, not ``*``: the product's dense weights array and the
   bridge that fed it are gone, so both paths now apply their measure
   factor-by-factor. They are still not one path, and the residue is
   narrow and named: an axes-less factor makes the product axes-less, so
   ``*`` cannot answer an axis query. `[M]` 2026-09-07 the only production
   occupants are the four harmonic/moment mints; item **6.2c** axis-ifies
   the angular head and closes it.

.. _spaces-metric-dressing-evidence:

The dense dressing, and the only evidence that can adjudicate a metric
------------------------------------------------------------------------

The founding consumer installs it:
:func:`basis_space <orpheus.numerics.frame_faces.basis_space>` on a ``DENSE`` verdict
now returns the basis's space dressed with
``DenseMetric.of(DenseMetric.symmetrised(discrete_gram), kernel=frame_gram_kernel(discrete_gram), side=MetricSide.GRAM)`` — the
pseudo-inverse with the frame's declared kernel zeroed, and the exact
symmetrized Gram kept as the stated matrix
(:math:`(G^{+})^{+} = G` for a symmetric PSD form, so this is exact and
strictly better conditioned than a second pseudo-inversion) — and
**strips** the basis's continuum weights, because the dressing
*replaces* the metric on that arm exactly as the diagonal arm
overwrites it. Full account, including the pre-repair slab Gram's table:
:ref:`frame-parseval-dense-arm`.

⛔ **Reciprocity cannot adjudicate a metric, and it never will.** The
Hilbert-adjoint identity :math:`A^{\dagger} \equiv G^{-1}A^{\mathsf T}G`
holds to :math:`1.4\times10^{-16}` for **every** invertible :math:`G` —
Euclidean, random, :math:`(V\!\cdot\! w)^3` — because ``.H`` is *built
from* the space's own metric and a sandwich always reproduces the pairing it
was assembled from (ERR-039's first shield, at this layer). A
reciprocity gate therefore proves *loadedness* and carries **zero**
information about *which* metric is installed. The instrument that can
fail is one that compares the metric against a quantity defined without
it — Parseval, i.e. the field's own norm — plus hand-derived literals
with no solver, frame or quadrature in the chain.

.. list-table:: The wrong-metric discriminator — `[M]` 2026-10-18, the draw-free range of the Parseval ratio over the band-limited subspace of ``frame_faces.angular_frame(folded_product(4, 4), 2)``
   :header-rows: 1
   :widths: 40 24 36

   * - Metric on the coefficient space
     - Parseval ratio range
     - Verdict
   * - the basis's **continuum** Gram (pre-F-0, undressed)
     - :math:`[6.317,\ 157.9]`
     - the ERR-039 defect
   * - the best **diagonal** candidate, :math:`1/\operatorname{diag}(G)`
     - :math:`[1.000,\ 2.000]`
     - a diagonal metric is *provably insufficient* here, not merely
       unavailable
   * - the **matrix** pseudo-inverse :math:`G^{+}` (shipped)
     - :math:`[1.000,\ 1.000]`
     - the theorem, :eq:`spaces-pseudo-inverse-parseval`

The middle row is the whole justification for the phase, and it is the
row a diagonal-only design could never have produced. The range is the
generalized-eigenvalue range of the Rayleigh quotient
:math:`(Gc)^{\mathsf T} M (Gc) / c^{\mathsf T} G c`, so it is a property of
the frame and cannot move with a random draw
(``scratch/metric_docstring/probe_theory.py``). ⚠ It is **frame-dependent**:
`[M]` the diagonal candidate ranges over :math:`[0.707,\ 1.842]` on
``frame_faces.angular_frame(product(4, 4), 2)`` and :math:`[0.889,\ 1.111]` on
``frame_faces.angular_frame(level_symmetric(4), 3)``, so a single draw there can land
near 1. The committed discriminator,
``test_no_diagonal_metric_can_satisfy_parseval_on_a_dense_frame``, reads
``frame_faces.angular_frame(folded_product(2, 4), 3)``, where the diagonal range is
:math:`[1.000,\ 3.000]` and never drops below 1. (Until the ERR-080
repair this table read one seeded :math:`\psi` on the slab
``frame_faces.angular_frame(gauss_legendre(8), 2)``: 25.53, 1.806 and
0.999999999999999.)

**The dressing moves a production adjoint, and nothing observed it.**
This is not plumbing. The scattering operator builds
``frame_faces.angular_frame(quadrature, scattering_order)`` in production, so
dressing a ``DENSE`` frame changes the spaces every ``.H`` through the
adjoint sandwich reads. `[M]` comparing the dressed and undressed
analysis adjoints **as operators** (column by column on the coefficient
basis, so the number carries no random draw):

.. list-table:: Movement of ``FrameAnalysis.of(frame).H`` under the dressing
   :header-rows: 1
   :widths: 34 22 22 22

   * - Frame
     - :math:`\max|\Delta|`
     - relative (max-norm)
     - relative (Frobenius)
   * - ``product(4,4)``, :math:`L=2`
     - :math:`12.49`
     - :math:`0.994`
     - :math:`0.985`
   * - ``gauss_legendre(8)``, :math:`L=2`
     - :math:`12.39`
     - :math:`0.986`
     - :math:`0.980`
   * - ``level_symmetric(4)``, :math:`L=3`
     - :math:`12.49`
     - :math:`0.994`
     - :math:`0.980`

The two operators are not a small correction apart; they are
essentially unrelated, which is the correct reading of a repair whose
"before" state the tree's own docstring called *"the stored-metric
sandwich, NOT the physical Hilbert adjoint"*. ⚠ Do not freeze a
single-vector figure for this: a random-probe relative movement on
``product(4,4)`` is `[M]` **0.879–0.986** over 200 seeds, so a quoted
point value inside that band is one draw's reading, not a property of
the frame.

.. _spaces-metric-frame-square:

What does NOT ride along: the frame square's scalar closure
-------------------------------------------------------------

Installing the right metric does **not** make every identity that
mentions a metric come true, and the distinction is worth a subsection
because it is exactly where a reader will over-read the repair.

The spherical-harmonic frame square closes on one scalar,
:math:`M^{*} = R/W` and :math:`R^{*} = W M`
(:eq:`frame-square-closure-sh`), and that identity needs the per-degree
Gram :math:`G_\ell` to be **a single number for each** :math:`\ell`.
Writing :math:`d` for the addition-theorem factors
(:math:`d_\ell = 2\ell+1`) and :math:`Y` for the synthesis table, the
closure is the operator statement

.. math::

   Y\Bigl(G^{+} - \tfrac{1}{W}\operatorname{diag}(d)\Bigr) \;=\; 0 ,

i.e. the metric and the reconstruction weights need agree only **modulo
the kernel of** :math:`Y`. That makes the relation decidable and it
splits the shipped frames three ways rather than two:

.. list-table:: `[M]` 2026-08-30 — the closure residual is not implied by the metric being right
   :header-rows: 1
   :widths: 30 14 22 34

   * - Frame
     - Verdict
     - rel :math:`\|M^{*}y - Ry/W\|`
     - Why
   * - the six ``DIAGONAL`` sphere frames — LS\ :sub:`4` at
       :math:`L{=}1` and :math:`L{=}2`, and LS\ :sub:`8`, product
       :math:`8\times8`, folded :math:`8\times8` and Lebedev-13 at
       :math:`L{=}2`
     - ``DIAGONAL``
     - :math:`\le 1\times10^{-15}`
     - each live :math:`\ell` block is one constant; per-degree
       diagonal spread :math:`\le 4\times10^{-15}`
   * - ⛔ ``gauss_legendre(8)``, :math:`L=2` — **this row is HISTORY**
     - was ``DENSE``
     - was :math:`0.30`–:math:`10.2` (200 seeds)
     - the live :math:`\ell{=}2` diagonal was
       :math:`[0.4,\,0.8,\,0.8]` — no :math:`G_\ell` existed, at
       **any** metric. ⭐ Both :math:`0.8`\ s were ERR-080's fabricated
       :math:`m \ne 0` slots; since #429's fused commit (2026-09-02) a
       1-D rule binds a FLAT Legendre head and this frame is
       ``DIAGONAL`` with :math:`G_\ell = 2/(2\ell+1)` — one number per
       degree — so it moves into the **first** row of this table.
       `[M]` 2026-09-02, 200 seeds: rel :math:`\le 5.1\times10^{-16}`,
       and the same at ``gauss_legendre(4)``, ``(16)`` and at
       :math:`L = 3`
   * - ``product(4,4)`` :math:`L{=}2`; ``level_symmetric(4)``
       :math:`L{=}3`; ``folded_product(2,4)`` :math:`L{=}3`
     - ``DENSE``
     - `[M]` 2026-09-02, 200 seeds:
       :math:`7.6\times10^{-4}`–:math:`0.47`,
       :math:`4.3\times10^{-2}`–:math:`0.15`,
       :math:`0.26`–:math:`1.65`
     - same cause, milder: only the top degree's block is non-constant.
       (The third is new here — it takes over the slab's role as the
       loudest breaker, on a SHIPPED rule and a basis the repair does
       not touch)
   * - ``folded_product(4,6)``, :math:`L=3`; ``gauss_legendre(2)``,
       :math:`L=2`
     - ``DENSE``
     - :math:`\le 3\times10^{-15}` / `[M]`
       :math:`\le 1.6\times10^{-15}` (200 seeds each)
     - their coupling is a pure **rank deficiency**, so the
       disagreement lives entirely in :math:`\ker Y`. ⭐ The second is
       a 2026-09-02 addition and it is the stronger exhibit, because it
       is a **Legendre** frame and its rank deficiency has a closed
       form: :math:`P_2` vanishes identically at ``GL_2``'s two nodes,
       which ARE its roots (the dead-slot theorem —
       :math:`G_{22} \sim 10^{-33}`). Two families, one mechanism

The last row is the one that makes the statement a theorem rather than a
correlation, and it was found by measuring rather than by reasoning
(and it now has a second, independently-caused member — see the
``gauss_legendre(2)`` note in that row).
That frame's only live off-diagonal couples two :math:`\ell = 3` slots
whose :math:`2\times2` block is
``[[0.6732, 0.8691], [0.8691, 1.1220]]``
— `[M]` determinant :math:`-8.7\times10^{-17}`, **rank 1**: the two
harmonics are linearly *dependent* on that folded node set. So
:math:`G^{+}` and :math:`\operatorname{diag}(d)/W` differ by an
:math:`O(1)` amount that :math:`Y` annihilates: `[M]`
:math:`\|Y D\|_\infty = 4.4\times10^{-16}` with
:math:`\|D\|_\infty = 0.557`, against
:math:`\|Y D\|_\infty = 6.30` on the slab.

⟹ **the** ``DIAGONAL`` **verdict is sufficient for the scalar
closure, and** ``DENSE`` **does not decide it.** That is why the
frame-square gate keeps only the
diagonal parameters — not because a dense frame always breaks the
closure (one shipped frame does not), but because the verdict does not
*imply* it, and a gate must not assert what its population cannot
guarantee. The discriminator is Gram structure, never geometry: a
*sphere* rule (``product(4,4)``) is among the frames that break it.

.. _spaces-metric-not-on-the-axis:

Where the metric may NOT live, and what stays refused
-------------------------------------------------------

Three rulings bound the phase. Each is a decision with a reason, not a
scheduling accident.

**1. The axis holds one form from one home.**
A diagonal :attr:`Axis.form <orpheus.numerics.axis.Axis.form>` is a 1-D
weight vector, and :eq:`spaces-axis-product` stays literally true. The
distinction is not notation: *a measure is diagonal by nature* — it
assigns a number to each atom of an index set — whereas a Gram is a
**bilinear form** on the space the atoms span, and the two coincide only
when the basis is orthogonal on that measure. The generator induces, the
space holds: a frame that measures its own Gram dresses the *space* it
mints, and no axis is asked to carry a matrix it has no way to produce.

**2. Identity stays metric-blind** — ⛔ **OVERTURNED 2026-09-08, twice
over; the paragraph is preserved because its REASON survived while its
claim did not.** As written (P7, 2026-08-30): *"Space identity is*
:math:`(\text{name}, \text{shape})`\ *, so a dressed and an undressed
space of the same name compare equal and hash equal, and the frame's*
``basis_space == basis.space`` *invariant survives the dressing
untouched. … (The chartered doctrine that* metric differences imply
space differences *is unaffected — it flows through the axis-derived
name,* :ref:`spaces-identity-bridge`\ *, and an axis-built space cannot
carry a metric object at all.)"*

Two later steps falsified both of its clauses, in opposite directions:

* the **identity flip** (CS4c step 6, 2026-09-07) made an axis-built
  space compare by its ``axes`` tuple DIRECTLY, so the doctrine stopped
  flowing through the derived name and started being the definition; and
* item **6.2c-ii** (2026-09-08) made the moment heads axis-built, so
  ``basis_space`` and the basis's own space (``basis.space`` until S7,
  ``FunctionSpace.of_basis(basis)`` from S7, ``TensorSpace.of_basis(basis, variance)`` now) differ in their head axis's
  measure and are therefore **different spaces**. `[M]` re-measured on the same
  33 shipped (rule, :math:`L`) rows: ``basis_space(frame) ==
  frame.basis.space`` is **0 of 33** where it was 33 of 33.

Item **6.2c-i** (2026-09-08) also repealed the parenthetical's last
clause: an axis-built space CAN carry a metric object, as the positioned
overlay of forms merged into its axes-derived metric
(:ref:`spaces-metric-three-sources`) — which is how a dense Gram lives on
an axis-built head at all.

The last metric-blind identity closed on 2026-10-30 (unit U1 of
``.claude/plans/space_membership_covector_gauge.md``): an axes-less leaf's
key was still its class, name and shape, so two such spaces of one name and
shape with different weights compared equal, and once membership became
the space's verb a member of one was admitted by the other (`[M]` the U1
qa review, two ``AngularFaceTraceSpace`` tiers, a class deleted since). The key then carried the
content digests of the leaf's weights and metric object, so each kind of space in the key table carried its metric in its key. The leaf
retired at N07, and the metric of every space is now in its identity through the forms of its factors and its summands
(:ref:`spaces-identity-key`).

What survives untouched is the **reason** the ``metric`` field of the retired leaf was declared
``compare=False``, and it is worth separating from the claim it
was attached to: it was **structurally mandatory**, not a statement about
identity. An ndarray inside a dataclass-generated ``__eq__`` makes the
comparison return an array and ``hash()`` raise, so a *subclass's*
generated ``__eq__`` must never reach the field, which is why
``inner_product_weights`` and ``axes`` carried the same flag. Neither arm holds such a field now: both are
``eq=False`` dataclasses, ``==`` and ``hash`` are the base's and derive from ``identity_key`` alone, and the ``carrier`` of a tensor
space is declared ``compare=False`` and is no part of its identity.

⚠ **The consequence for any GATE over these two spellings, and it
INVERTED.** *(2026-09-02:)* a ``==`` assertion was structurally blind to
which spelling a producer bound, so it could not adjudicate between them;
`[M]` over 33 shipped (rule, :math:`L`) rows the two were ``(name,
shape)``-equal on **33 of 33** and metric-different on **33 of 33**, and
the gate that pinned #429 tracker 2.5's choice therefore had to assert
the metric ARRAY with the other spelling as its negative control
(``vv-principles`` #19). Since 6.2c-ii the metric IS the identity on
these spaces, so ``==`` is the discriminating instrument — which is what
lets the hub/frame agreement gate assert ``==`` and mean it
(``tests/gates/sn/mesh/test_hub_and_frame_agree_on_the_moment_space.py``). ⭐
The transferable half: *whether a* ``==`` *gate is blind or
discriminating is a property of the identity relation, not of the gate* —
so a re-typing that moves a field into the identity silently upgrades
every equality assertion in the corpus, and a docstring calling one of
them "metric-blind" goes stale without its file being touched. Full
account: :ref:`frame-moment-space-single-home`.

**3. Expressible is not known — the curvilinear moment mass stays
refused.** The multi-moment cell mass on a curved chart was blocked on
**two** independent things, deliberately named because they need
opposite repairs: the *machinery* (a non-Hadamard space metric,
`GitHub #409 <https://github.com/deOliveira-R/ORPHEUS/issues/409>`_) and
the *value* (which :math:`G` is right is pinned by physical functionals
and needs the cell-solve consumer of
`#158 <https://github.com/deOliveira-R/ORPHEUS/issues/158>`_). P7 lands
the machinery only. The refusal in
``DiscretizationSchemeBase._assert_moment_mass_is_expressible`` therefore
re-derives to name **#158 alone**, and nothing installs a guess: a
metric that can now be *spelled* is not a metric anyone has *chosen*.

.. note::

   **Why the axis ruling and the curvilinear refusal are the same
   measurement read twice.** The two consumers need different strengths,
   and that asymmetry is the strongest argument for an
   operator-valued metric over a "matrix weights slot on ``Axis``":

   - a dense angular frame (today ``frame_faces.angular_frame(folded_product(4, 4), 2)``;
     the slab frame before the ERR-080 repair) needs **one
     cell-independent** dense :math:`K\times K` coefficient Gram — a
     per-axis matrix could carry that;
   - the curvilinear mass is
     :math:`G_{(i,k),(i,j)} = V_i\,M_{kj}(r_i)` — dense in the moment
     index **and** varying along the spatial index, i.e.
     **non-separable** across (spatial :math:`\times` moment). No
     per-axis object of any shape, vector or matrix, can carry it.

   A design that closed the first consumer by widening ``Axis`` would
   have closed exactly one of the two and made the second harder, by
   putting the metric on the factor that cannot express it. The
   space-held object closes the first and leaves the second's *machinery*
   available for whatever chooses its value.


.. _spaces-moment-head:

The angular HEAD of a moment space — two families, one door
-----------------------------------------------------------

The metric sections above are about *what a factor measures with*. This
one is about a question that had only one answer until #429 (2026-09-02):
**what SHAPE does the leading factor of a moment space have, and who is
allowed to know?**

A moment field's space is ``<head> ⊗ cells``: the head is the
coefficient space of the basis the quadrature's frame binds, one axis
whose layout is a degree layout. Two families ship. The real spherical
harmonics' head is the rectangular :math:`(L+1, 2L+1)` table, a
:class:`~orpheus.numerics.coefficient_layout.HarmonicLayout`, with the
addition-theorem-shifted :math:`[\ell + m]` column and zero padding
outside :math:`|m| \le \ell`. The Legendre basis
:math:`\{P_\ell(\mu)\}_{\ell \le L}` on the orbit space
:math:`S^2/O(2)_a` has a **flat** head, :math:`(L+1,)`, a
:class:`~orpheus.numerics.coefficient_layout.LegendreLayout`: one
coefficient per degree, because the trivial isotypic component of the
:math:`O(2)_a` action — equivalently of its rotation half, which has the
same orbits (:ref:`manifold-orbit-space-stabiliser`) — is
one-dimensional in every degree (:ref:`manifold-descending-slots`).

Two families with different ranks make the layout a *variable*, so it
needs an owner, and the owner is the **layout value the basis carries**
(ruling 81). The basis ranks below the axis in the numerics concept order,
so it cannot mint its axis; it carries
:attr:`Basis.layout <orpheus.numerics.basis.base.Basis.layout>`, a value
from :mod:`orpheus.numerics.coefficient_layout`, and the one generic
coefficient axis carries that value as its ``layout`` slot. The family is
the layout, not a class: there is no harmonic or Legendre axis subclass and
no head space class. A consumer reads the layout through **one door**,
:func:`~orpheus.numerics.spaces.moment_head.moment_head_axis`, which
returns the head's single axis when its layout has degree structure and
otherwise raises a ``TypeError`` naming the space and the asking owner;
:func:`~orpheus.numerics.spaces.moment_head.head_layout` is that axis's
layout. `[M]` 2026-10-22, ``git grep`` over ``orpheus/``: the door's
production readers are the moment field's head check and its
``head_layout`` (:mod:`orpheus.transport.fields._bases`), the fission
moment operator (:mod:`orpheus.transport.operators.fission`) and the
transfer operators' head read (:mod:`orpheus.transport.operators.transfer`),
which spells the material field's per-degree contraction.

.. list-table:: What the layout answers, per family
   :header-rows: 1
   :widths: 30 34 36

   * - Question
     - ``HarmonicLayout(L)``
     - ``LegendreLayout(L)``
   * - ``shape``
     - :math:`(L+1,\ 2L+1)`
     - :math:`(L+1,)`
   * - ``isotropic_slot``
     - ``(0, 0)``
     - ``(0,)``
   * - ``degree_block(l)``
     - ``(l, 0:2l+1)``
     - ``(l,)``
   * - ``unit`` (the coefficients of the constant function :math:`1`)
     - :math:`e_0` at the isotropic slot (:math:`Y_{00} = 1`)
     - :math:`e_0` (:math:`P_0 = 1`)
   * - ``spread(per_degree)``
     - a per-degree value over each degree's :math:`2\ell+1` live
       columns, zero on the padding
     - the row itself
   * - rank ⟹ where the group axis is
     - 2 ⟹ ``values.shape[2]``
     - 1 ⟹ ``values.shape[1]``
   * - continuum metric (``coefficient_weights``)
     - :math:`4\pi/(2\ell+1)` per degree, spread over the live columns
     - :math:`4\pi/(2\ell+1)` per degree

Two further layouts index coefficient spaces that are not moment heads,
so the door refuses them: :class:`~orpheus.numerics.coefficient_layout.CellLayout`,
one coefficient per cell of a partition, which carries the partition's
per-axis edges because the cells are its atoms, and
:class:`~orpheus.numerics.coefficient_layout.ModeLayout`, a row of mode
amplitudes computed from data (the loss-kernel gauge's modes), whose unit
the basis declares.

.. _spaces-moment-head-axis-built:

The head is AXIS-BUILT, and the head axis's measure IS the metric
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Every head carries exactly one axis, and that axis's content carries the
whole identity of the head:

.. list-table:: The head axis, on the two spellings of a head
   :header-rows: 1
   :widths: 22 39 39

   * -
     - the basis's continuum head, ``TensorSpace.of_basis(basis, variance)``
     - the frame-dressed head, ``basis_space(frame)``
   * - stored object
     - ``Coefficients`` under the continuum Gram (:meth:`Axis.of_basis <orpheus.numerics.axis.Axis.of_basis>`)
     - ``Coefficients`` under the frame's Gram, INTEGRATED chart (:meth:`Axis.of_frame <orpheus.numerics.axis.Axis.of_frame>`)
   * - ``label``, ``shape``, ``layout``
     - the layout's (``"harmonic"`` or ``"legendre"``)
     - the frame's trial basis's layout's
   * - ``weights``
     - the continuum Gram, ``basis.coefficient_weights``
     - the frame's Parseval inverse of its discrete Gram, or ``None`` with
       :math:`G^{+}` positioned as a dense overlay where the discrete Gram
       is dense (:ref:`spaces-metric-three-sources`)
   * - ``kind``
     - ``Modal(e_0)``
     - ``Modal(Φᵀw)``, the moments of the constant function
   * - ``support``
     - the basis's domain: :math:`S^2`, :math:`S^2/\sigma_a`, or
       :math:`S^2/O(2)_a`
     - the trial basis's domain

``Modal`` because a spectral coefficient may be negative for a positive
function, so neither spelling has a coordinate cone.

⭐ **Which pole a Legendre head was folded about is its domain.** The tree
carries two poles, so the Legendre heads about :math:`x` and about
:math:`z` are two physically different spaces, and their continuum
weights are ``array_equal``. The domain :math:`S^2/O(2)_a` is a content
part of the axis (ruling 71), so the two heads separate through it (`[M]`
2026-10-22; gate ``tests/gates/numerics/test_heads_on_the_axis.py`` H6).
The same part separates the harmonics on :math:`S^2` from their mirror-even
restriction (#631 pair 3, H1). No field is added for the pole: the
domain already says it, which is why ruling 81 dissolved the separate
``spent_axis`` field the Legendre head carried before S7.

⚠ **The measure enters the identity, and that is the whole point.** Two
heads of one order that differ only in their metric are two spaces —
which is what lets the corpus's chartered doctrine (*metric differences
imply space differences*) reach the moment layer, and what forced the
choice of WHICH metric the one moment space carries. That choice was
ruled Parseval; the full account, with both ends priced, is
:ref:`frame-the-one-moment-space`.

⭐ **A head stores its content and not the object that spans it.** Until unit N12 of wave 1 of the
ontology chart a head recorded the basis that was passed to ``of_basis`` (an origin arm ``FromBasis``) or the frame that
dressed it (``FromFrame``), never a fresh family instance built from the order: a
σ-even restriction's head had to record the σ-even basis, or the record
answered a question about some other object. `[M]` 2026-09-08, a first
spelling that minted a fresh ``SphericalHarmonicBasis(L=L)`` as the
record reddened 48 gate rows asserting that the head's recorded
object is ``frame.basis``. The record is retired: the head stores ``Coefficients`` (a layout, a kind, a support,
a unit and its chart) under the Gram, and the frame that needs to re-dress it is built from the frame's own data (:ref:`frame-the-one-moment-space`).

**Truncation re-minted through the recorded object.**
Until 2026-11-20 the function ``truncated_head`` lowered a head to ``L_new``
by matching its axis's origin, and retired with its only caller. What it
read were two verbs, which retired after it on 2026-11-21 (no production
code called either): ``FromFrame``
re-posed the frame at the lower order and returned its dressed head
(``GalerkinFrame.at_order``), ``FromBasis``
re-spanned the basis (``basis.at_order(L_new)``) and returned its
``of_basis``, and any other origin was refused by ``truncated_head``. Never a slice of the parent's
dressing: the discrete Gram's verdict can flip with :math:`L` (`[M]`
``folded_product(2, 4)`` is DENSE at :math:`L = 2` and DIAGONAL at
:math:`L = 1`), so a slice is undefined there. `[M]` 2026-10-22, the
:math:`L = 1` truncation of the :math:`L = 3` dressed head of
``level_symmetric(6)`` equalled the frame's own :math:`L = 1` dressed head
(gate H7, retired with ``truncated_head``).

**A zero modal unit is legal** (ruling 86, amending ruling 41's
"nonzero"). It is the honest unit of a factor whose span is orthogonal to
the constants, and then the marginal over the factor integrates every
field to 0. A family whose span contains :math:`1` mints its unit nonzero
by construction. The loss-kernel gauge's basis DECLARES its unit zero
(ruling 87): `[M]` 2026-10-21, :math:`|\Phi^{\mathsf T} G\,1|` is at most
1.8e-16 of its scale on each of 102 blocks over six reflective boxes and
exactly 0 on only 12 of them, so a computed unit would be round-off and
the coefficient space's identity would hang on arithmetic order. The
witness is ``tests/gates/sn/operators/test_loss_kernel_gauge.py``
``::test_the_kernel_modes_are_orthogonal_to_the_constants``; the proof is
owed (#636).

⭐ **The two continuum metrics agreeing is not a coincidence and it is the
reason the descent is an ISOMETRY rather than merely an isomorphism.** The
Legendre Gram is taken against the **pushforward** of :math:`d\Omega`
along the quotient map — :math:`\pi_*\,d\Omega = 2\pi\,d\mu` by
Archimedes' hat-box, which is what
:func:`~orpheus.numerics.generating_measure.pushforward_reference`
carries — so

.. math::
   :label: spaces-legendre-pushforward-gram

   \int_{S^2/O(2)_a} P_\ell^2 \; \mathrm{d}(\pi_*\Omega)
   \;=\; \int_{-1}^{1} P_\ell(\mu)^2 \, 2\pi \,\mathrm{d}\mu
   \;=\; \frac{4\pi}{2\ell+1},

exactly the harmonics'
:attr:`metric_per_ell <orpheus.numerics.basis.spherical_harmonic_basis.SphericalHarmonicBasis.metric_per_ell>`.
`[M]` 2026-10-22, ``LegendreBasis(L=2, axis="x")``'s coefficient axis
carries :math:`[12.5664, 4.1888, 2.5133] = 4\pi\,[1, 1/3, 1/5]`.

.. warning::

   ⚠ **NOT the bare Legendre mass-2 normalisation**
   :math:`2/(2\ell+1)`, which is the Gram against :math:`\mathrm{d}\mu`
   with no :math:`2\pi`. The two differ by a factor :math:`2\pi` and the
   wrong one would move **every operator end's metric** on every 1-D
   solve. The discriminator is which measure the orbit space carries,
   and the orbit space carries the pushforward of the sphere's — a
   1-D angular rule is a rule on :math:`S^2/O(2)_a`, not on an
   abstract interval.

   ⚠ And do not confuse either with the **discrete** Gram a frame
   measures, which is against the RULE's weights: `[M]` a
   Gauss–Legendre rule sums to :math:`W = 2`, so its discrete Legendre
   Gram is :math:`2/(2\ell+1)` and its Parseval-dressed ``basis_space``
   carries the inverse, :math:`(2\ell+1)/2`. Continuum, discrete and
   Parseval-dressed are three different arrays on this space exactly as
   they are on the harmonic one (:ref:`spaces-metric-three-sources`).

.. (vv-status rationale) A normalisation identity: it states which Gram
   the Legendre head carries and why, not what a solver computes. Its
   verifiable content is ``LegendreBasis.coefficient_weights``, sourced
   from ``LegendreBasis.metric_per_ell`` so the formula has one home, and
   the bit-identity of the descent, which would fail under the mass-2
   normalisation.
.. vv-status: spaces-legendre-pushforward-gram documented

⛔ **Why the door is a repair and not decoration: on a flat head a read
of the rectangular layout returns the wrong array and raises NOTHING.** A
consumer indexing ``values[0, 0]`` on an :math:`(L+1, n_g, n_x)` tensor
gets *group 0's spatial slice* — well-shaped, silently wrong. The sites
that read the rectangular layout as if it were the contract until #429
(2026-09-02): ``scalar_flux``, the since-retired ``isotropic_part``, ``anisotropic_part``,
``l_block``, the fission :math:`\ell = 0` dyad, ``ng`` (which located the
group axis at a hard-coded index 2), ``zeros_for_problem_and_L``, and the
material field's per-degree group contraction, whose ``einsum`` spelled
the :math:`m` axis into its subscripts and would have contracted the GROUP
axis as if it were :math:`m`. All of them read the layout now, and a head
whose layout has no degree structure is refused by name rather than
contracted wrongly. The frame-side account is :ref:`frame-g0-descent-arrow`.

The spatial-moment TAIL of a widened moment space (LD,
``spatial_moments > 1``) is the discretization scheme's own :meth:`moment_axis
<orpheus.transport.spatial.scheme.DiscretizationSchemeBase.moment_axis>`, the
continuum head of its cell basis since 2026-10-25 and a declared
``Modal(e_0)`` axis before (:ref:`spaces-cell-basis`;
:ref:`the account in the SN chapter <spatial-moment-space>`). `[M]`
2026-09-08, 1-D LD under ``gauss_legendre(2)``: the widened product's
axes read ``[legendre, energy, spatial, spatial_moment]`` at :math:`L = 1`
and :math:`L = 2` alike.

The design record of the two head classes and the ``MomentHead``
protocol they satisfied until S7 is this page's text at ``main`` commit
``dd17f678``, lines 3703 to 3938; the milestone is a row of
:ref:`spaces-development-history`.


.. _spaces-collapse-doctrine:

The collapse doctrine: which axes survive a degeneracy, and why
===============================================================

This is the page's load-bearing content, and it is presented
**dialectically** — the question, then the two answers that were tried
and refuted *together with the questions that refuted them*, then the
doctrine that stands. That ordering is deliberate pedagogy, not
archaeology: the refuted versions are each *almost* right, and a reader
who meets only the final statement will re-derive one of them within a
week. The record was produced by an extended design dialogue on
2026-08-19/20 and is preserved at
``.claude/plans/cs1_energy_space_design.md`` Appendix A.


.. _spaces-collapse-the-question:

The question: two prior doctrines in tension
---------------------------------------------

The homogeneous infinite-medium solver, diffusion, S\ :sub:`N` and
P\ :sub:`N` differ in which tensor factors their spaces carry. The
architecture record that preceded this campaign stated two rules about
rank-one collapses, and they disagreed.

- **The retract rule.** Every canonical relation between spaces —
  the outflow half of a face slot, scalar inside angular, :math:`\ell=0`
  inside moments — has one shape: a projection :math:`\pi: V \to V'`, an
  embedding :math:`\iota: V' \to V`, with :math:`\pi\circ\iota =
  \mathrm{id}` and, under the right metrics, :math:`\iota = \pi^{H}` up
  to a scalar. On this reading a retract's codomain **DROPS** the
  collapsed axis: *scalar space is not angular space with a trivial
  axis*, and conflating the two is precisely the source of the classical
  :math:`4\pi` bookkeeping errors. What *is* a subspace of angular space
  is :math:`\iota(V_{\rm scal})`, the isotropic functions — a different
  object from :math:`V_{\rm scal}` itself.
- **The quotient rule.** The homogeneous solver is not measureless — it
  is maximally *quotiented*. Translation invariance quotients the
  spatial axis to a **one-point axis with unit measure**, and the "per
  unit volume" intensive convention *is* that normalized quotient
  measure. On this reading the collapsed axis **PERSISTS**.

Both collapses are rank-one. Both arguments are correct about their own
case. So the question the space layer has to answer is exactly:
**which rank-one collapses leave an axis behind, and what decides it?**


.. _spaces-collapse-version-1:

Version 1 — compactness (REFUTED)
----------------------------------

*Proposed.* A collapse over a **compact** domain integrates: the measure
is consumed by the integration, nothing problem-specific is left, and
the axis drops. That is angle — :math:`S^2` is compact, the total
:math:`4\pi` is universal. A collapse over a **non-compact** domain
cannot integrate (the integral diverges), so it must normalize, and the
normalization constant is problem data — the axis persists as the
quotient point. That is space — :math:`\mathbb{R}^d` under translations.

It reproduces both prior rules, it is a single criterion, and it is
wrong.

.. admonition:: ⛔ The refuting question — energy, and Bateman
   :class: error

   *Where does ENERGY sit?* Energy is collapsed by integration over
   intervals, so compactness would put it on the "integrate ⟹ drop"
   side. But the one-group flux manifestly **keeps** its axis — the
   shipped layout is :math:`(1, *\mathrm{spatial})`, not
   :math:`(*\mathrm{spatial})` — and it *must*: the group-averaged cross
   section :math:`\bar\sigma` is defined only relative to an interval
   and a weighting spectrum, and the Bateman / depletion pairing
   :math:`\langle\bar\sigma, \phi\rangle` consumes exactly that datum.
   Drop the axis and :math:`\bar\sigma` loses the thing that defines it.

   ⟹ **Compactness decides integrate-versus-normalize, at best. It
   cannot decide persist-versus-drop.** Those are two different
   questions, and Version 1 conflated them.


.. _spaces-collapse-version-2:

Version 2 — "energy is effectively finite-measure" (REFUTED)
-------------------------------------------------------------

*Proposed.* Patch energy in as a third case: it is *effectively*
finite-measure — the group structure is topped by a highest energy
:math:`E_0`, and the flux is integrable below it — so it behaves like a
compact domain for integration purposes while still carrying
problem-specific partition data.

.. admonition:: ⛔ The refuting question — what is the measure of :math:`(0, \infty)`?
   :class: error

   The energy domain has **infinite** Lebesgue measure. There is no
   upper limit on neutron energy; the grid top :math:`E_0` is a
   *library's* practicality, not a fact about the space. Calling energy
   "effectively finite-measure" smuggles a data-layer truncation into a
   space-layer definition, and it would make the doctrine depend on
   which library you loaded.

   The correct question is not about the domain at all. It is:
   **does the integral of that infinite tail CONVERGE?** — that is,
   is the admissible field class in :math:`L^1` over the collapsed
   domain?

   ⟹ **The discriminator is a property of the FIELDS the physics
   admits, never of the bare domain.** That reformulation is what
   unlocked the standing doctrine, and it is why the doctrine below
   talks about an *admissible field class* rather than about measures of
   sets.


.. _spaces-collapse-doctrine-standing:

The standing doctrine: two forks
---------------------------------

Version 1's real error was answering one question when there are two.
The doctrine separates them.

**Fork 1 — does the collapse INTEGRATE or NORMALIZE?** Decided by the
integrability of the **admissible field class** over the collapsed
domain. The mechanism is structural, and it runs through symmetry:

- A quotient **by a symmetry group** forces the fields to be CONSTANT
  along group orbits. If the group is **non-compact** (translations of
  :math:`\mathbb{R}^d`), its orbits carry infinite Haar measure, and a
  nonzero constant on infinite measure is never :math:`L^1`. Integration
  is impossible *structurally* — whatever the physics — and the only
  surviving functional is the normalized average, "per unit orbit
  measure".
- If the group is **compact** (rotations; :math:`S^2` is an orbit), Haar
  measure is finite, integration is always available, and the total
  (:math:`4\pi`) is canonical.
- With **no symmetry acting** — energy is the case — nothing forces
  constancy, and the *physics* decides integrability. For neutron
  spectra it holds: the fission spectrum :math:`\chi` decays
  super-exponentially above source energies and the thermal Maxwellian
  :math:`\to 0` as :math:`E \to 0`, so the tail integral converges. The
  practical grid top :math:`E_0` is the library's assertion that the
  neglected tail is below tolerance — a data-layer truncation
  statement, not a space-layer fact.

**Fork 2 — does the AXIS PERSIST?** Decided by **consultation**: the
axis survives iff the collapse leaves data that the surviving family
still consults — in its own pairing, or in its identity and guards. A
collapse that leaves only *re-embedding* conventions puts them on the
:math:`(\pi, \iota)` arrows and drops the axis; the family itself
changes.

Three clauses cover every collapse in the corpus:

.. list-table:: The three clauses
   :header-rows: 1
   :widths: 6 30 34 30

   * - #
     - Situation
     - Verdict
     - Instance
   * - **1**
     - collapse along **non-compact group orbits**
     - **NORMALIZE**; the axis **persists** as the quotient point with
       unit weight — the density convention is consulted by the
       member's OWN pairing
     - the homogeneous spatial slot (translations of
       :math:`\mathbb{R}^d`). In the modal branch the surviving datum is
       the mode parameter — buckling's :math:`B`.
   * - **2**
     - **partition-integration** of an :math:`L^1` class, no symmetry
       acting
     - **INTEGRATE** per cell; the **nodal mesh-axis persists** all the
       way down to its one-cell member — the partition (boundaries,
       weighting spectrum) is problem data consulted by identity, by
       guards and by the :math:`V`/:math:`V^*` pairing
     - energy. The one-group member is the one-CELL energy mesh, and
       :math:`\langle\bar\sigma, \phi\rangle` is exactly what consumes
       its edges. Likewise a genuine one-cell slab keeps its axis with
       weight :math:`V_{\rm cell} \neq 1`.
   * - **3**
     - **whole-domain integration** over a **compact canonical orbit**
     - the axis **DROPS** — the total is universal, so nothing
       problem-specific survives on the axis; the rebroadcast convention
       lives on the embedding :math:`\iota`, consulted only when LEAVING
       the family
     - angle. :math:`S^2` is a compact-group orbit and :math:`4\pi` is
       universal, so scalar spaces carry NO angular slot and are a
       different family.

.. admonition:: The two one-line tests
   :class: tip

   #. *Can the admissible fields be integrated over the collapsed
      domain?* — symmetry-forced constancy on infinite-measure orbits
      ⟹ **no** ⟹ normalize.
   #. *Is the surviving convention consulted INSIDE the family, or only
      at re-embedding?* — inside ⟹ **axis**; only at re-embedding ⟹
      **arrow**.

Notice what the doctrine does to the tension it was built to settle: it
does not pick a winner. **The retract rule and the quotient rule are
both right, about different clauses** — clause 3 is the retract, clause
1 is the quotient — and what was missing was the second fork, which
neither rule states.


.. _spaces-collapse-retrodictions:

Retrodictions: the doctrine against the shipped tree
------------------------------------------------------

A doctrine invented to settle one dispute is worth little if it only
settles that dispute. The rows below are layouts the doctrine was NOT
built from, and the clause column is its *prediction* of each.

⚠ **One row is not a retrodiction — read the third column.** The
buckling member is a design conclusion of the same dialogue, not
something the tree ships; it is listed because the doctrine's clause-1
modal branch is what predicts its shape, and a table of confirmations
that quietly includes an aspiration is the exact defect this corpus
otherwise catches in plans.

.. list-table::
   :header-rows: 1
   :widths: 62 14 24

   * - Fact
     - Clause
     - Status
   * - the homogeneous shape :math:`(n_g, 1)` — the spatial point is
       PRESENT, and its unit volume is consumed by the reaction-rate
       functionals inside the solve
     - 1
     - `[M]` **ships**
   * - the scalar family :math:`(n_g, *\mathrm{spatial})` — **no**
       angular slot; the :math:`4\pi` conventions live at the embeddings
     - 3
     - `[M]` **ships**
   * - the one-group layout :math:`(1, *\mathrm{spatial})` — the energy
       axis persists, with its edges
     - 2
     - `[M]` **ships**
   * - one-cell meshes keep weight :math:`V_{\rm cell} \neq 1`, and are
       therefore NOT the quotient point
     - 2
     - `[M]` **ships** (gated; see below)
   * - partial currents: a hemisphere collapse parameterized by
       :math:`\hat n` — the parameter survives on the FACE structure,
       the angular content on the arrow
     - 3 (+ a face axis)
     - `[M]` **ships**
   * - the buckling member: a size-1 **MODAL** spatial axis carrying
       :math:`B`, live angle, field :math:`\mathbb{F} = \mathbb{C}`
     - 1 (modal branch)
     - ⛔ **NOT built** — a prediction (campaign 2)

The fourth row is the one worth pausing on, because it is where the
doctrine becomes *mechanically* enforced rather than merely stated. A
quotient point and a genuine one-cell mesh have the same shape and
differ only in measure — the measure is part of axis identity, and since
the identity flip (structural ``__eq__``, CS4c step 6, 2026-09-07) a
space has been its content, and a tensor space is now its tuple of
factors (each factor an axis, a variance and a subquotient), so they are
**unequal spaces**.
Until the flip the same conclusion arrived one step later, through the
axis-derived name (:ref:`spaces-identity-bridge`). Nothing else in the
tree can see the difference: `[M]` a scalar metric commutes with every
operator, so
:math:`A^\dagger = G^{-1}A^{\mathsf T}G = A^{\mathsf T}` whenever
:math:`G = cI` — the quotient-vs-one-cell distinction is provably
invisible to ``.H``, to every norm and to every value gate. **Space
identity is the only instrument that carries it**, which is why the
CS1 battery guards it with an identity gate and pairs that with an
explicit must-stay-green proof that no value gate can.


.. _spaces-quotient-family:

Consequences: the quotient family, and what a degenerate axis stores
---------------------------------------------------------------------

Clause 1 says the homogeneous solver's spatial axis persists. The
obvious follow-up is *so what does it store, and why is that useful?*
The answer is the **density convention** — the quotient's unit
normalization weight, made a first-class, composable object rather than
an unwritten agreement. Three payoffs, in increasing order of how much
they hurt when the convention is implicit:

#. **The pairing consumes it, so rates follow automatically.** If the
   convention ever changes — per lattice cell of volume
   :math:`V_{\rm cell}`
   instead of per unit volume, say — every functional follows by
   arithmetic, because the weight is the thing they integrate against.
   `[M]` **this is live, and it is measurable — since CS4a K2, of the
   SPACE's own measure.**
   :func:`~orpheus.homogeneous.solver.solve_homogeneous_infinite`
   normalises its flux through the space's pairing
   (``space.inner_product(Σx, φ)``), which contracts against the
   posing's per-axis weights — so the quotient point's weight is
   genuinely consumed, not decorative. The separated measurement (each
   measure varied ALONE, 2026-08-21): minting the point with weight 2.0
   moves the flux and both specific rates by exactly the measure ratio
   while :math:`k_\infty` is unchanged, and doubling the CARRIER's cell
   volumes moves **nothing** — the carrier supplies cross sections, not
   the measure. (Until K2 the rates read ``mesh.volume_measure``
   instead: the same experiment then read :math:`0.225` vs :math:`0.450`
   between the quotient carrier, weights ``[1.0]``, and a one-cell slab
   of width 2, weights ``[2.0]`` — a true measurement whose two measures
   were varied TOGETHER, so it could not distinguish which one the rate
   consumed; the pre-K2 value path was in fact bit-identically inert to
   the space weight.)
#. **Family coherence.** The :math:`B = 0` fiber and the :math:`B \neq
   0` members share the slot, so fiberwise machinery — Fourier
   convergence analysis, :math:`\rho(B)` — reads a uniform signature
   across the family instead of special-casing the degenerate member.
#. **Boundary-of-family maps get a home and a Jacobian.** Pushing
   homogenized constants into a meshed context is a map between two
   members of the family; with the measure on the axis, the conversion
   is the **measure ratio** — an object with a name — instead of an
   invisible unit-convention shift. That invisible shift is the
   classical missing-volume-factor bug class in homogenization.

The quotient family, and where the modes live
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The homogeneous solver is the **terminal** member of a family, not an
isolated special case:

- **The infinite-medium member.** Translation invariance quotients the
  spatial axis to the one-point axis with unit measure; isotropy
  quotients angle to the :math:`\ell = 0` retract (clause 3 — the
  angular axis is GONE, not trivial). The spectrum problem lives on the
  energy axis tensored with the quotient point, and everything transfers
  with no special cases: the energy axis is nodal, so the coordinate
  cone, the Hilbert-metric brackets, ray normalization and the
  irreducibility gate all apply verbatim
  (:doc:`/theory/foundations/infinite_medium`).
- **The buckling / B\ :sub:`1` member is the INTERMEDIATE quotient** — a
  one-dimensional **MODAL** spatial axis parameterized by :math:`B`, on
  which streaming is multiplication by :math:`iB\mu`. It is modal
  because a Fourier mode is a coefficient, not a cell value; the field
  is :math:`\mathbb{C}`; and Fourier convergence analysis is exactly
  *the solver diagonalized over this quotient family*, computed
  fiberwise. The :math:`B = 0` fiber is the infinite-medium member, and
  it is the same slot — which is payoff 2 above, stated concretely.
- **P**\ :sub:`N` **is the ANGULAR buckling.** The two hierarchies are
  the same construction on two different groups: irreps of translations
  give the buckling ladder on the spatial axis, irreps of rotations give
  the :math:`P_N` ladder on the angular axis. The parallel also
  *predicts* clause 3's asymmetry: the trivial angular slot stays
  ABSENT on scalar-family members, exactly as the trivial spatial slot
  would if space were compact.

.. note::

   **CS1 does not build the buckling member; it only refuses to
   foreclose it.** The complex field :math:`\mathbb{F} = \mathbb{C}` and
   the modal spatial axis are scheduled work (campaign 2). What CS1
   guarantees is that ``MODAL`` exists as a first-class basis kind from
   day one, so the member can be minted later without re-typing the
   axis, and that the consumers which cannot answer on a modal factor
   (the cone predicate) refuse rather than silently answer.

.. _spaces-symmetry-monotonicity:

The symmetry-monotonicity law
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Clause 1 quotients "by the symmetry group" — but *whose* symmetry?
Symmetry lives at the **geometry**, and every arrow down the modelling
lattice at best preserves it and usually reduces it. It never increases
it:

.. math::

   G_{\rm medium} = G_{\rm geom} \cap \operatorname{Stab}(\text{material
   assignment}),
   \qquad
   G_{\rm mesh} = G_{\rm geom} \cap \operatorname{Stab}(\text{cells}),
   \qquad
   G_{\rm pullback} \subseteq G_{\rm medium} \cap G_{\rm mesh}.

A material assignment breaks the geometry's symmetry unless the
assignment is itself invariant; a uniform mesh keeps discrete
translations while an unstructured one keeps nothing.

The consequence for the collapse doctrine is precise and it settles a
"where does this belong?" question that the mesh vocabulary could not
answer: **clause 1's quotient consumes the MEDIUM's surviving symmetry,
not raw geometry's.** The infinite homogeneous medium is exactly the
member whose assignment stabilizer is *everything* — a uniform
assignment breaks nothing — so the full translation group survives to be
quotiented. Buckling then restricts to an irrep of that surviving group.

.. warning::

   **The** ``Medium`` **layer this law argues for is CHARTERED, not
   shipped.** The lattice the law is stated over —
   geometry :math:`\to` {medium, mesh} :math:`\to` the pullback that
   carries materials on cells — is a design conclusion of the same
   dialogue, scheduled as its own phase (CS1.5) between CS1 and CS2.
   Read this subsection as *why the quotient is licensed one level above
   the mesh*, not as a description of a class that exists.

   ⛔ **Corrected 2026-09-08 (CS4c coda).** This warning used to add
   that "today the homogeneous path still constructs a degenerate
   :class:`~orpheus.transport.mesh.material_mesh.MaterialMesh` through
   ``from_materials``, which is the pullback wearing a constructor story
   it does not have a mesh for." That is now history: the factory is
   deleted and the homogeneous path constructs no carrier at all — its
   problem hub
   (:class:`~orpheus.homogeneous.solver.HomogeneousProblem`) mints the
   quotient pose and every field on it straight from the
   :class:`~orpheus.data.macro_xs.mixture.Mixture`
   (:doc:`infinite_medium`). So the *misplacement* the sentence
   complained about is gone, and the ``Medium`` layer's own charter is
   untouched by that: what the infinite path has today is an
   **aggregate** over a mixture, not the stage-1 medium this law argues
   for — the lattice above still describes a class that does not
   exist.



.. _spaces-collapse-pair:

The realized machinery: the axis marginal
=========================================

The doctrine above decides **which** axes survive a degeneracy. This
section is the machinery that performs the collapse when the verdict is
"drop", and it is where the doctrine stops being a rule and becomes three
typed arrows a call site can hold.

The bridge is the retract rule's own sentence
(:ref:`spaces-collapse-the-question`): *a projection*
:math:`\pi: V \to V'`, *an embedding* :math:`\iota: V' \to V`, *with*
:math:`\pi\circ\iota = \mathrm{id}` *and, under the right metrics,*
:math:`\iota = \pi^{H}` *up to a scalar*. Everything below is that
sentence made precise and made executable:

- :math:`\pi` is the retraction
  :class:`~orpheus.numerics.axis_marginal.AxisRetractionOperator`, built by
  :meth:`AxisRetractionOperator.of(space, label)
  <orpheus.numerics.axis_marginal.AxisRetractionOperator.of>`;
- :math:`\iota` is the section
  :class:`~orpheus.numerics.axis_marginal.AxisSectionOperator`, built by
  :meth:`AxisSectionOperator.of(space, label)
  <orpheus.numerics.axis_marginal.AxisSectionOperator.of>`;
- :math:`\pi^{H}`, the Hilbert adjoint of the retraction, is the pullback
  :class:`~orpheus.numerics.axis_marginal.AxisPullbackOperator`, returned by
  ``R.H`` and minted with :math:`R` (:ref:`spaces-collapse-pair-pullback`);
- all three are built from one datum the axis owns, its **unit**
  :math:`u`, the coordinates of the constant function :math:`1` in the
  axis's own representation (:attr:`Axis.unit
  <orpheus.numerics.axis.Axis.unit>`; :ref:`spaces-axis-unit`), and from
  the axis's metric block :math:`G_k`;
- **the scalar is** :math:`\langle m, u\rangle`, the mass of the measure
  the axis carries (:math:`\Sigma w` on a nodal axis, :math:`4\pi` on a
  harmonic head), and it is not a convention: it is the integral of the
  constant function, :eq:`spaces-axis-marginal-integral` at :math:`c = u`;
- the section and the adjoint are **different types** precisely so
  that the "up to a scalar" cannot be silently dropped at a call site,
  which is the ERR-051 failure class made unspellable.

The three arrows live in :mod:`orpheus.numerics.axis_marginal`, a module
ranked after the operator module (the concept order of the numerics
layer); the space itself carries no lift verb. The constructors are
downstream of the space: ``.of(space, label)`` takes the space and the
axis label.

.. code-block:: python

   import numpy as np

   from orpheus.numerics.axis import Axis
   from orpheus.numerics.axis_marginal import (
       AxisPullbackOperator,
       AxisRetractionOperator,
       AxisSectionOperator,
   )
   from orpheus.numerics.factor import Factor, FormlessVariance, Kind, Subquotient, Variance
   from orpheus.numerics.axis import VarianceChart
   from orpheus.numerics.metric import DiagonalMetric, NoForm
   from orpheus.numerics.space import TensorSpace

   def measure_factor(axis):
       # a formed slot states its variance: the weights of a measure, read in the density chart
       return Factor(axis, Variance(Kind.MEASURE, VarianceChart.DENSITY), Subquotient.whole(axis.shape[0]))

   w = np.array([0.3, 0.7, 0.5, 0.5])
   V_cell = np.array([0.2, 0.3, 0.4, 0.7, 1.4])
   energy = Axis.on_finite_set("energy", (2,), NoForm())
   V = TensorSpace.of_axes(
       measure_factor(Axis.on_finite_set("angular", (4,), DiagonalMetric(w))),
       Factor(energy, FormlessVariance.MEASURE, Subquotient.whole(2)),
       measure_factor(Axis.on_finite_set("spatial", (5,), DiagonalMetric(V_cell))),
   )
   R = AxisRetractionOperator.of(V, "angular")  # V -> energy (x) spatial (fibre integration)
   E = AxisSectionOperator.of(V, "angular")     # energy (x) spatial -> V (the section)

   phi = np.random.default_rng(0).standard_normal(R.codomain.shape)
   np.testing.assert_array_almost_equal_nulp(R.apply(E.apply(phi)), phi, nulp=4)
   assert isinstance(R.H, AxisPullbackOperator)    # the pullback, NOT E
   assert R.H.H is R
   assert E.mass == 2.0                     # the mass <m, u> = sum(w)

The three arrows are **memoized on the space**, one mint per space per
axis label, so a carrier that caches its spaces (every solver carrier
does) gets warm operators: ``AxisRetractionOperator.of(sn.angular_bulk_space,
"angular")`` mints once and returns the same object thereafter, and the
retraction, the section and the pullback share ONE marginal-space
instance (``R.codomain is E.domain``; `[M]` identity, gated by
``test_the_constructors_memoise_one_marginal``). The memo lives in the
space instance's private slot ``"_axis_marginal"``
(:func:`orpheus.numerics.instance_cache.cached_on`), not on the axis: the
marginal is not a function of the axis alone, since its domain is the
whole product and its codomain the product minus that factor.


.. _spaces-axis-unit:

The unit, and the covector of integration
-----------------------------------------

Marginalising over an axis is integrating along it, and integrating a
function is pairing it with the constant function :math:`1`. So the one
datum the marginal needs from the axis is **the coordinates of** :math:`1`
**in the axis's own representation**, which the axis owns as its unit
:math:`u` (:attr:`Axis.unit <orpheus.numerics.axis.Axis.unit>`). Write the
axis's coordinates as a vector :math:`c \in \mathbb R^{N_k}` (one entry per
slot of the axis), the function they represent on the axis's domain
:math:`D_k` as :math:`f_c`, the measure the axis carries as
:math:`\mu_k`, and the axis's metric block as :math:`G_k`, so that
:math:`c^{\mathsf T} G_k c' = \langle c, c'\rangle_{G_k} = \int_{D_k} f_c\,
f_{c'}\,\mathrm d\mu_k`. The unit is defined by :math:`f_u = 1`. Then, for a
slot in the chart the unit is written in (the other chart reads the unit in
the opposite chart, :ref:`spaces-axis-unit-chart`), for every :math:`c`,

.. math::
   :label: spaces-axis-marginal-integral

   \langle m, c\rangle
   \;=\; m^{\mathsf T} c
   \;=\; u^{\mathsf T} G_k\, c
   \;=\; \langle u, c\rangle_{G_k}
   \;=\; \int_{D_k} 1\cdot f_c \,\mathrm d\mu_k
   \;=\; \int_{D_k} f_c \,\mathrm d\mu_k ,
   \qquad
   m \;\equiv\; G_k\, u .

.. implements:: spaces-axis-marginal-integral
   :by: py:method:orpheus.numerics.axis_marginal.AxisRetractionOperator.apply

   **Implemented by** 2 sites, for a slot in the chart the unit is written in
   (the law for the other chart is :eq:`spaces-unit-chart-covector`). The
   retraction's ``apply`` is the pairing :math:`\langle m, c\rangle` along the
   axis; the mint reads the covector :math:`m = G_k u` off the slot's factor
   (:meth:`Factor.integration_covector
   <orpheus.numerics.factor.Factor.integration_covector>`: the factor's form
   applied to the unit in the slot's own chart, or the unit itself on a
   formless slot, the counting measure), so the covector and the space's
   metric, which walk the same form, cannot disagree.

.. implements:: spaces-axis-marginal-integral
   :by: py:function:orpheus.numerics.axis_marginal._mint

The vector :math:`m` is the **covector of integration**: the axis's metric
applied to its unit. Each step of :eq:`spaces-axis-marginal-integral` is
one fact: the definition of :math:`m`; the definition of the
:math:`G_k`-inner product; the hypothesis that :math:`G_k` is the inner
product the axis's measure induces on the represented functions; and
:math:`f_u = 1`. At :math:`c = u` it reads :math:`\langle m, u\rangle =
\mu_k(D_k)`, the **mass** of the axis's measure, which is the section's
divisor below. The equation is the **modal marginal**: before the unit
existed, an axis of ``MODAL`` kind was refused at the mint, because
contracting its coefficients with its weights is not an integral of the
function they represent (:ref:`spaces-collapse-pair-refuted`). With the
unit, the contraction is :math:`m^{\mathsf T} c` with :math:`m = G_k u`,
and that is the integral on every slot in the chart its unit is written in
(a slot in the other chart reads the unit in the opposite chart,
:ref:`spaces-axis-unit-chart`). The
verifiable content is the integration family of
``tests/gates/numerics/test_axis_marginal_lift.py`` (G2,
:ref:`spaces-collapse-pair-gates`): on the coefficient heads, the
retraction against an integral computed in the test with a
:math:`40\times80` product rule on the sphere and an independent
evaluation of the basis; on the moment heads, the commuting square
below.

**The unit on every kind of axis.** The unit is set by whatever mints the
axis, like the weights (ruling 37 of the numerics-untangling plan): the
forgetful image of a stage-2 generator keeps the induced data, and the
unit is one of them (:ref:`spaces-collapse-pair-frame`).

.. list-table:: The unit, the covector and the mass, per axis kind
   :header-rows: 1
   :widths: 22 22 14 14 14 14

   * - Axis (where it is minted)
     - Coordinates
     - :math:`G_k`
     - :math:`u`
     - :math:`m = G_k u` (slot in the unit's chart)
     - mass :math:`\langle m, u\rangle`
   * - nodal, with a measure :math:`w` (an angular rule, cell volumes)
     - point values :math:`f(x_n)`
     - :math:`\operatorname{diag}(w)`
     - :math:`\mathbf 1`
     - :math:`w`
     - :math:`\Sigma w`
   * - nodal, counting measure (``weights=None``)
     - point values
     - :math:`I`
     - :math:`\mathbf 1`
     - :math:`\mathbf 1`
     - :math:`N_k`
   * - continuum Legendre head
       (:meth:`TensorSpace.of_basis <orpheus.numerics.space.TensorSpace.of_basis>` of a
       ``LegendreBasis``)
     - coefficients :math:`c_\ell` of :math:`\sum_\ell c_\ell P_\ell`
     - :math:`\operatorname{diag}\bigl(4\pi/(2\ell+1)\bigr)`
     - :math:`e_0`
     - :math:`4\pi\,e_0`
     - :math:`4\pi`
   * - continuum harmonic head
       (:meth:`TensorSpace.of_basis <orpheus.numerics.space.TensorSpace.of_basis>` of a
       ``SphericalHarmonicBasis``)
     - coefficients :math:`c_{\ell m}` of :math:`\sum c_{\ell m} Y_{\ell m}`
     - :math:`4\pi/(2\ell+1)` per :math:`\ell`
     - :math:`e_0` (slot :math:`(0,0)`)
     - :math:`4\pi\,e_0`
     - :math:`4\pi`
   * - a head a frame has dressed
       (``frame_faces._parseval_dressed``; every ``SNProblem.moment_space(L)``)
     - moments :math:`\varphi = \Phi^{\mathsf T} W \psi`
     - :math:`B^{+}`, :math:`B = \Phi^{\mathsf T} W \Phi`
     - :math:`\Phi^{\mathsf T} w = B\,e_0`
     - :math:`B^{+} B\, e_0`
     - :math:`\Sigma w` (to rounding)
   * - the LD scheme's spatial-moment axis
       (``DiscretizationSchemeBase.moment_axis``)
     - Legendre coefficients on the reference cell
     - :math:`\operatorname{diag}(1, \tfrac13, \dots)`
     - :math:`e_0`
     - :math:`e_0`
     - :math:`1` (the cell average)

The continuum heads and the moment heads use the same harmonics in the
convention where :math:`P_0 = Y_{00} = 1` (no orthonormalising prefactor;
the :math:`\ell = 0` metric entry is :math:`4\pi`,
:doc:`/theory/foundations/spherical_harmonics`), so :math:`e_0` represents
the constant function exactly. The continuum Legendre head carries the
sphere's measure pushed to :math:`\mu` (`[M]` its weights are
:math:`4\pi/(2\ell+1)`: :math:`12.566, 4.189, 2.513, 1.795` at
:math:`L = 3`), so its mass is :math:`4\pi` and not :math:`2`.

**The two variances of a modal head.** Two heads of the same order and the
same harmonics can hold different coordinates of the same function, and
the unit is what tells them apart.

- A **coefficient head** (minted from a basis) holds the *contravariant*
  expansion coefficients :math:`c` of :math:`f_c = \sum_i c_i \phi_i`, and
  its metric is the continuum Gram :math:`\int \phi_i \phi_j\,\mathrm d\mu`.
  The constant is :math:`\phi_0`, so :math:`u = e_0`.
- A **moment head** (a head a frame has dressed) holds the *covariant*
  moments :math:`\varphi_i = \sum_n w_n\,\phi_i(\Omega_n)\,\psi_n`, the
  pairings of the ordinate field :math:`\psi` with the basis, and its
  metric is the pseudo-inverse of the discrete Gram
  :math:`B = \Phi^{\mathsf T} W \Phi` (:math:`\Phi_{ni} =
  \phi_i(\Omega_n)` the frame's table, :math:`W = \operatorname{diag}(w)`;
  :ref:`frame-parseval-metric`). The coordinates of the constant on such a
  head are the moments of :math:`1`, :math:`u = \Phi^{\mathsf T} W
  \mathbf 1 = \Phi^{\mathsf T} w`, and because column 0 of :math:`\Phi`
  is :math:`\mathbf 1`, :math:`u = B\,e_0`. That vector is
  :math:`(\Sigma w)\,e_0` only on a rule that integrates every live
  harmonic of the head exactly; on ``folded_product(4, 4)`` at
  :math:`L = 4` its other entries reach 3.67 (`[M]` 2026-10-19, the unit table of
  :ref:`spaces-collapse-pair-evidence`).

The weights alone do not fix which of the two a head holds: two dense
frame-dressed heads of the same order, with ``weights=None`` and the form
positioned on the space, would be EQUAL axes with different units
(:math:`B e_0` on different rules) if the unit were not content. So the
unit lives inside the kind: the kind is the closed sum
``BasisKind.NODAL | Modal(unit)`` (ruling 41 of the numerics-untangling
plan), :class:`~orpheus.numerics.axis.Modal` is a content-identified
value carrying the unit, and the kind is part of the axis's content. On
a modal axis the unit therefore enters ``==``, ``hash`` and the digest;
on a nodal axis, whose kind is the bare enum member, there is nothing to
enter, so every nodal axis keeps the digest it had before the unit
existed (ruling 39, which an override of ``content_parts`` enforced
until ruling 41 made it a property of the type).

**Why the moment head integrates.** On a moment head,
:eq:`spaces-axis-marginal-integral` has to be checked directly, because
:math:`G_k = B^{+}` is the inner product of the frame's *analysis*, not a
Gram of represented functions. Let :math:`P = B^{+}B`, the orthogonal
projector onto :math:`\operatorname{range}(B)`. For a stored moment vector
:math:`\varphi = \Phi^{\mathsf T} W \psi`,

.. math::

   \langle m, \varphi\rangle
   \;=\; e_0^{\mathsf T} B\, B^{+} \varphi
   \;=\; e_0^{\mathsf T} P\, \varphi
   \;=\; e_0^{\mathsf T} \varphi
   \;=\; \sum_n w_n\,\phi_0(\Omega_n)\,\psi_n
   \;=\; \sum_n w_n\,\psi_n ,

where the first step is :math:`m = B^{+} B e_0` with :math:`B` and
:math:`B^{+}` symmetric, and the third needs :math:`P\varphi = \varphi`,
that is :math:`\operatorname{range}(\Phi^{\mathsf T} W) \subseteq
\operatorname{range}(B)`. With positive weights this always holds:
:math:`B = (W^{1/2}\Phi)^{\mathsf T}(W^{1/2}\Phi)`, so
:math:`\operatorname{range}(B) = \operatorname{range}(\Phi^{\mathsf T})
\supseteq \operatorname{range}(\Phi^{\mathsf T} W)`. 117 of the 120
shipped rules of the population below have only positive weights; the
other three (``lebedev(13)``, ``lebedev(25)``, ``lebedev(27)``, with 8, 6
and 18 negative weights) still satisfy it at :math:`L = 2, 4, 6`, where
`[M]` the marginal of the moments matches :math:`\sum_n w_n \psi_n` to at
most :math:`2.0\times10^{-15}` of its largest entry (the unit table of
:ref:`spaces-collapse-pair-evidence`). So the marginal over a moment
head is the marginal over the ordinates it was analysed from, the
**commuting square** :math:`R_{\rm head}(\Phi^{\mathsf T} W \psi) =
R_{\rm angular}(\psi)` that gate G2b pins with the moments computed in
the test. The mass is :math:`\langle m, u\rangle = e_0^{\mathsf T} P B
e_0 = B_{00} = \Sigma w` in exact arithmetic, and to rounding in the code
(:ref:`spaces-collapse-pair-evidence`).

.. dropdown:: First got wrong: the unit read through the generator basis
   :color: muted

   The first design (2026-10-19, before any code) delegated the unit of a
   modal axis to its generator basis, a new verb
   ``Basis.constant_coefficients()`` returning :math:`e_0` per family.
   The test-architect's specification measured it before it was built.
   On a moment head :math:`u = e_0` gives :math:`\langle m, \varphi\rangle
   = e_0^{\mathsf T} B^{+}\varphi`, which on a rule with
   :math:`B e_0 = (\Sigma w) e_0` is :math:`(1/\Sigma w)\int\psi\,\mathrm
   d\mu`: `[M]` 0.5 on Gauss–Legendre and :math:`1/(4\pi) = 0.0796` on
   the sphere rules, and on ``folded_product(4, 4)`` at :math:`L = 4`
   not a multiple of the integral at all (the ratio ranges from
   :math:`-0.11` to :math:`0.18` over 20 random columns, `[M]` 2026-10-19). The basis knows its coefficients of :math:`1`;
   it does not know whether a head built on it holds coefficients or
   moments. That fact is decided where the head is dressed, so the unit
   is minted there (ruling 37), and the reciprocity and section gates
   could never have seen the error, because they hold for every nonzero
   :math:`u` (:ref:`spaces-collapse-pair-gates`).

**A modal axis is minted with its unit, or not at all** (rulings 40 and
41). The modal arm of the kind is ``Modal(unit)``, so a modal factor
without its unit cannot be spelled. What remains to refuse is refused at
construction: a kind that is neither arm (``TypeError``, *"kind must be
BasisKind.NODAL or Modal(unit)"*; since S7 the kind is read off the
stored index set, so this arm is reached only by a hand-built ``Coefficients``), a unit that is
not finite (``ValueError``, *"a modal unit must be finite"*, in
``Modal``), and a unit over another shape than the axis's (``ValueError``,
*"must live over exactly the axis shape"*). So a modal factor that cannot
integrate is unrepresentable. A ZERO unit is legal (ruling 86, amending
ruling 41's "nonzero"): it is the honest unit of a factor whose span is
orthogonal to the constants, the marginal over it integrates every field
to 0, and its section does not exist, because the mass
:math:`\langle m, u\rangle` is 0. The section treats a mass as zero when it
is round-off of the AXIS's scale (at most :math:`64\,\varepsilon` times
:math:`\sum_i |u_i (G u)_i|` over the full axis,
:ref:`spaces-axis-unit-chart-zero-mass`), so a section never divides by a
round-off mass; the refusal is raised where the mass is read, in
``AxisSectionOperator.mass``. The one
refusal the marginal itself makes on the stored index set is the raw partition head,
which is measure-free (ruling 88, :ref:`spaces-collapse-pair-frame`). A planned refusal for a basis
that cannot represent the constant was dropped: `[M]` (the S1
specification, by reading the families) 0 of the 5 shipped
families with a synthesis lacks the constant (Legendre, the spherical
and the mirror-even harmonics carry degree 0, an indicator partition
covers its support, an overlap basis is a partition of unity).


.. _spaces-axis-unit-chart:

The chart the unit is written in
--------------------------------

Every axis writes its unit, the constant function :math:`1`, in **one** chart,
and a slot over the axis is read in **one** chart, which need not be the same.
The covector of integration over the slot, the constant the section divides
by and the constant the pullback broadcasts all depend on the unit **in the
slot's chart**, so each of them is derived from the pair (the unit's chart,
the slot's chart) and never from the bare array alone. This section states
that law, derives it, works it on three heads by hand, states what the code
returns where the form is singular, and records what was tried and failed.
:ref:`spaces-axis-unit` above is the law for a slot in the unit's own chart,
which is the half of the table where :math:`m = G_k u` is the whole answer.

**The two charts.** A slot is read in one of two charts of the same vector
space (:class:`~orpheus.numerics.axis.VarianceChart`).

- In the **density chart** (``DENSITY``) the coordinates :math:`c` are those
  of a *function*: point values, or the coefficients of an expansion
  :math:`f_c = \sum_i c_i\phi_i`. A nodal axis of cell volumes
  :math:`V = (V_1,\dots,V_n)` has :math:`f(x_i)` as its density coordinates.
- In the **integrated chart** (``INTEGRATED``) the coordinates :math:`x` are
  those of a *measure* :math:`f\,\mathrm d\mu`: the masses
  :math:`V_i f(x_i)` on the nodal axis, the moments
  :math:`\varphi_i = \sum_n w_n\phi_i(\Omega_n)\psi_n` on a frame head.

The form of the axis in the density chart, :math:`G_D`, is the map from a
function's coordinates to the coordinates of the measure it defines:
:math:`x = G_D\,c`. It is the diagonal :math:`\operatorname{diag}(V)` on the
cells, and the Gram :math:`B = \Phi^{\mathsf T} W \Phi` on a frame head (
:math:`\Phi_{ni} = \phi_i(\Omega_n)` the frame's table, :math:`W =
\operatorname{diag}(w)`). The slot's form in the other chart is its inverse
face, :math:`G_D^{-1}`. Its spelling depends on the head: on a diagonal head the
reciprocal of the diagonal (the pseudo-inverse of the diagonal, which is zero where the
entry is zero, hence the Moore-Penrose inverse of a diagonal matrix, on a
frame head with zero weights such as ``lebedev(order=7)`` at degree 3) and on a
dense head the Moore-Penrose inverse, ``DenseMetric.flipped()``, singular or
not. The pseudo-inverse of a diagonal head is not ``flipped()``. The inverse face is
the form the integrated slot carries, and
on a frame head it is the :math:`B^{+}` of :ref:`spaces-axis-unit`.

**Which chart the unit is in.** The stored index set states it
(:attr:`Axis.unit_chart <orpheus.numerics.axis.Axis.unit_chart>`: ``Coefficients.unit_chart`` on a coefficient axis, ``DENSITY`` on a points axis,
read and not stored on the axis, so no content digest depends on it beyond the index set's own):

.. list-table:: The chart of the unit, per stored index set
   :header-rows: 1
   :widths: 24 26 50

   * - Stored index set
     - ``unit_chart``
     - What the unit is
   * - ``Coefficients`` of a head a frame has dressed (:meth:`Axis.of_frame <orpheus.numerics.axis.Axis.of_frame>`)
     - ``INTEGRATED``
     - the moments of :math:`1`, :math:`u = \Phi^{\mathsf T} w = B\,e_0`
   * - ``Points`` (a measure, a rule, a finite set)
     - ``DENSITY``
     - the point values of :math:`1`, all ones
   * - ``Coefficients`` of a basis head (:meth:`Axis.of_basis <orpheus.numerics.axis.Axis.of_basis>`)
     - ``DENSITY``
     - the coefficients of :math:`1` in the basis, :math:`e_0`
   * - ``Coefficients`` declared with a ``Modal`` kind and no generator
     - ``DENSITY``
     - the declared convention of ``Modal``: coefficients

A third class of index set would redden the census row of the gate (below), so the table
cannot silently lose a class.

**Law 1: the unit in the other chart.** Write :math:`u_D` and :math:`u_I` for
the coordinates of :math:`1` in the two charts. Because :math:`G_D` carries a
function's coordinates to its measure's, and :math:`1` is both,

.. math::
   :label: spaces-unit-chart-conversion

   u_I \;=\; G_D\,u_D ,
   \qquad
   u_D \;=\; G_D^{+}\,u_I ,

the second relation read through the inverse face. On a nodal axis
:math:`u_D = \mathbf 1` is the unit and :math:`u_I = V` (the cell volumes:
the mass the constant puts on each cell). On a frame head :math:`u_I =
\Phi^{\mathsf T} w` is the unit and :math:`u_D = e_0`, because column 0 of
:math:`\Phi` is :math:`\mathbf 1` and so :math:`G_D e_0 = \Phi^{\mathsf T} W
\Phi e_0 = \Phi^{\mathsf T} w = u_I`. A formless slot (the counting measure,
no form) has no map between the charts: its unit is the same vector in both.

.. implements:: spaces-unit-chart-conversion
   :by: py:method:orpheus.numerics.factor.Factor.unit_in

   **Implemented by** 2 sites. :meth:`Factor.unit_in
   <orpheus.numerics.factor.Factor.unit_in>` returns the axis's unit in the
   chart that owns it, and the form of that chart applied to it in the other
   (:math:`G_D u_D`, or :math:`G_D^{+}u_I`); :meth:`Factor.embedded_constant
   <orpheus.numerics.factor.Factor.embedded_constant>` is its read at the
   slot's own chart.

.. implements:: spaces-unit-chart-conversion
   :by: py:method:orpheus.numerics.factor.Factor.embedded_constant

**Law 2: the covector of integration is the unit in the opposite chart.**
The pairing of a function with a measure does not depend on how either is
written, and that is the whole derivation. For a slot in the density chart,
a function of coordinates :math:`c` and :math:`G_D` symmetric,

.. math::
   :label: spaces-unit-chart-covector

   \int f_c\,\mathrm d\mu
   \;=\; \int 1\cdot f_c\,\mathrm d\mu
   \;=\; u_D^{\mathsf T} G_D\, c
   \;=\; (G_D u_D)^{\mathsf T} c
   \;=\; u_I^{\mathsf T} c ,
   \qquad
   \int x \;=\; u_D^{\mathsf T}\, x \quad\text{(an INTEGRATED slot, } x = G_D c\text{)} .

The first form is :math:`\langle u_D, c\rangle_{G_D}`, the inner product the
axis's measure induces, as in :eq:`spaces-axis-marginal-integral`. The second
follows by :math:`x = G_D c`: :math:`u_D^{\mathsf T}x = u_D^{\mathsf T}G_D c`,
the same number. So the covector :math:`m` with :math:`\int = \langle m,
\cdot\rangle` is the constant written in the chart **opposite** to the
slot's:

- a DENSITY slot: :math:`m = u_I` (the integrated unit; :math:`m = G_D u_D`,
  which is the old law when the unit is in the density chart);
- an INTEGRATED slot: :math:`m = u_D` (the density unit).

In the code this is ``unit_in(chart.flip())``, spelled once as
:meth:`Factor.integration_covector
<orpheus.numerics.factor.Factor.integration_covector>`. It is the old law
:math:`m = G_k u` only where the unit's chart is the slot's chart and
:math:`G_k` is that chart's form, which is the whole of the nodal and
continuum rows of :ref:`spaces-axis-unit` and the native frame head (unit in
the integrated chart, slot in the integrated chart, :math:`G_k = B^{+}`,
:math:`m = B^{+}B e_0 = e_0` where :math:`e_0 \perp \ker B`). It is wrong where
the charts differ: the old law applied the slot's form to a unit written in
the other chart.

.. implements:: spaces-unit-chart-covector
   :by: py:method:orpheus.numerics.factor.Factor.integration_covector

   **Implemented by** 4 sites, one definition read three times. The retraction
   caches the covector as :attr:`AxisRetractionOperator.covector
   <orpheus.numerics.axis_marginal.AxisRetractionOperator.covector>`;
   ``TensorSpace.integral``
   is the tensor product of the factors' covectors, and
   :attr:`DirectSumSpace.integral
   <orpheus.numerics.direct_sum.DirectSumSpace.integral>` is their
   concatenation.

.. implements:: spaces-unit-chart-covector
   :by: py:method:orpheus.numerics.axis_marginal.AxisRetractionOperator.covector

.. implements:: spaces-unit-chart-covector
   :by: py:method:orpheus.numerics.space.TensorSpace.integral

.. implements:: spaces-unit-chart-covector
   :by: py:method:orpheus.numerics.direct_sum.DirectSumSpace.integral

**Law 3: what the section and the pullback embed, and the mass.** The
pullback :math:`\pi^{*} = u_s\otimes\mathrm{id}` must be the Hilbert adjoint
of the retraction :math:`R = m^{\mathsf T}\otimes\mathrm{id}` for the slot's
own metric :math:`G_s` (the slot's form in its own chart), and that requires
:math:`G_s\,u_s = m`. The vector that satisfies it is the constant in the
slot's own chart, :math:`u_s = \texttt{unit\_in(chart)}`
(:meth:`Factor.embedded_constant
<orpheus.numerics.factor.Factor.embedded_constant>`): a DENSITY slot has
:math:`G_s = G_D`, :math:`u_s = u_D`, :math:`m = u_I = G_D u_D`; an INTEGRATED
slot has :math:`G_s = G_D^{-1}`, :math:`u_s = u_I`, :math:`m = u_D =
G_D^{-1}u_I`. The section :math:`E = (u_s/M)\otimes\mathrm{id}` divides by the
**mass** :math:`M = \langle m, u_s\rangle`, and the mass is chart-blind:

.. math::
   :label: spaces-unit-chart-mass

   M \;=\; \langle m, u_s\rangle
   \;=\; u_D^{\mathsf T} G_D\, u_D
   \;=\; \langle u_I, u_D\rangle
   \;=\; \int 1\,\mathrm d\mu .

Every slot whose :math:`S` contains the constant and whose :math:`K` meets
neither the constant nor the support of :math:`m` reads the same number, the
measure's total mass: :math:`\Sigma w` on a nodal axis, :math:`4\pi` on a
sphere rule, 3.8 on the four cells above. A slot whose embedded constant has
no mass (its :math:`K` contains the constant, or a head orthogonal to the
constants whose :math:`S` lacks the constant's mode) has mass zero and no
section; a slot whose :math:`S` lacks the constant on a head that is not
orthogonal to the constants reads another number, and a slot whose :math:`K`
meets the support of :math:`m` without containing the constant also does
(:ref:`spaces-axis-unit-chart-zero-mass`).
:math:`R\circ E = (m^{\mathsf T}u_s/M)\otimes\mathrm{id} = \mathrm{id}` for
**any** :math:`u_s` of non-zero mass, and the reciprocity
:math:`\langle R\psi,\phi\rangle = \langle\psi,\pi^{*}\phi\rangle` holds for
any pair :math:`(G_s, u_s)` once :math:`m = G_s u_s` is formed from them. That
is why the retraction, section and pullback gates of
:ref:`spaces-collapse-pair-gates` never saw this defect: each relation is
satisfied by the wrong unit as well as by the right one, and only a value
computed independently of the pair (the integral of a field against the
measure, the mass against :math:`\int 1\,\mathrm d\mu`) can tell them apart.

.. implements:: spaces-unit-chart-mass
   :by: py:method:orpheus.numerics.axis_marginal.AxisSectionOperator.mass

   **Implemented by** 1 site. The mass is the correctly rounded
   (``math.fsum``) pairing of the cached covector with the embedded constant,
   cached on the section; a mass below :math:`64\,\varepsilon` times the
   scale of the whole axis (``Factor.constant_scale``, :math:`\sum_i |u_i (G
   u)_i|` over the full axis) is the refusal "zero total weight", raised where
   the mass is read, and the section's ``apply`` and ``of`` read the mass before
   they divide, so a mass under that floor is never a divisor. The floor is a
   numerical threshold and is not an exact decision that the mass is zero
   (:ref:`spaces-axis-unit-chart-zero-mass`). The
   retraction over such an axis is built and legal.

**Worked examples.** Three heads, by hand; the first two are the code block
below, run.

*Four cells of volumes* :math:`V = (0.4, 1.1, 0.7, 1.6)`. The unit is in the
density chart, :math:`u_D = \mathbf 1`, so :math:`u_I = V` and the mass is
:math:`M = \Sigma V = 3.8`. In a DENSITY slot: :math:`m = V`, :math:`u_s =
\mathbf 1`. In an INTEGRATED slot (the coordinates are the cell masses):
:math:`m = \mathbf 1`, :math:`u_s = V`, and the covector pairing is the plain
sum of the masses. The old law applied the slot's form, :math:`V^{-1}`, to
:math:`\mathbf 1` there, so the retraction returned :math:`\sum\psi_i/V_i`
instead of :math:`\sum\psi_i`; `[M]` 2026-12-06, the ratio to the plain sum on
three rows was 1.158, 0.867 and 1.197 (issue #774), and the old mass is
:math:`\sum 1/V_i\cdot 1 \ne 3.8`.

*A frame head, Gauss-Legendre with 4 ordinates, degree 1* (modes
:math:`P_0, P_1`). With :math:`\sum w = 2` and :math:`\sum w\mu^2 = 2/3` the
Gram is :math:`B = \operatorname{diag}(2, 2/3)`, the unit :math:`u_I =
\Phi^{\mathsf T}w = (2, 0)` and :math:`u_D = e_0 = (1, 0)`, since :math:`B
e_0 = (2, 0)`. Native INTEGRATED slot (the moments): :math:`m = u_D = (1,
0)`, :math:`u_s = u_I = (2, 0)`, :math:`M = 2`. Re-charted to DENSITY
(``head.riesz()``, the coefficients): :math:`m = u_I = (2, 0)`, :math:`u_s =
u_D = (1, 0)`, :math:`M = 2`. The integral of a field :math:`\psi` at the four
nodes is :math:`\sum w\psi = 1.08693` for :math:`\psi = (0.3, 0.9, 0.5, 0.2)`
in both charts (the moments :math:`\Phi^{\mathsf T}W\psi` in the first, the
coefficients :math:`B^{-1}\Phi^{\mathsf T}W\psi` in the second); the old
law gave 2.17386, twice it, on the re-charted head: its covector was the
density form applied to the integrated unit, :math:`B\,u_I = (4, 0)`, where
the law is :math:`u_I = (2, 0)`.

*A dense head.* Equal weights :math:`2/8` on eight equispaced nodes of
:math:`(-1, 1)`, degree 3: the Gram is dense (off-diagonal entry 0.222),
yet :math:`G e_0 = \Phi^{\mathsf T} W\,\Phi e_0 = \Phi^{\mathsf T} w = u_I`
whatever the off-diagonal entries, so :math:`u_D = G^{-1}u_I = e_0` and
:math:`M = u_I[0] = \sum w = 2`. The integrated unit is :math:`u_I = (2, 0, -0.2222, 0)` (modes 0 to 3), not
:math:`(2, 0, 0, 0)`, since the equispaced rule integrates :math:`P_2` to :math:`-0.2222` where the exact integral is 0. The two wrong
candidates are the bare unit, whose mass is :math:`\langle u_I, u_I\rangle =
4.049`, and the form applied to it, whose mass is :math:`u_I^{\mathsf
T}Gu_I = 8.210` (`[M]` 2026-12-07, the head of the block below with equispaced nodes). On
the Gauss-Legendre rule with 8 ordinates at the same degree, whose Gram is
diagonal, :math:`u_I = (2, 0, 0, 0)` and the same two masses are 4 and 8.

.. code-block:: python

   import numpy as np

   from orpheus.geometry.manifold import RealSpace
   from orpheus.numerics import frame_faces
   from orpheus.numerics.axis import Axis, EnergyAxis, VarianceChart
   from orpheus.numerics.axis_marginal import AxisRetractionOperator, AxisSectionOperator
   from orpheus.numerics.factor import Factor, FormlessVariance, Kind, Subquotient, Variance
   from orpheus.numerics.measure import DiscreteMeasure
   from orpheus.numerics.quadrature import Quadrature
   from orpheus.numerics.space import TensorSpace

   D, I = VarianceChart.DENSITY, VarianceChart.INTEGRATED
   energy = Factor(EnergyAxis.synthetic(3), FormlessVariance.MEASURE, Subquotient.whole(3))

   # A nodal axis of four cells of volumes V: its unit (the values of 1) is written in the DENSITY chart.
   V = np.array([0.4, 1.1, 0.7, 1.6])
   cells = Axis.of_measure(DiscreteMeasure(nodes=np.arange(4.0)[:, None], weights=V, support=RealSpace(1)), "spatial")
   assert cells.unit_chart is D
   for chart, covector, constant in ((D, V, np.ones(4)), (I, np.ones(4), V)):
       slot = Factor(cells, Variance(Kind.MEASURE, chart), Subquotient.whole(4))
       mass = AxisSectionOperator.of(TensorSpace.of_axes(energy, slot), "spatial").mass
       np.testing.assert_allclose(slot.integration_covector(), covector)
       np.testing.assert_allclose(slot.embedded_constant(), constant)
       np.testing.assert_allclose(mass, V.sum())  # 3.8 in both charts

   # A frame head, Gauss-Legendre with 4 ordinates and degree 1 (modes P_0, P_1): its unit is written in the INTEGRATED chart.
   frame = frame_faces.angular_frame(Quadrature.gauss_legendre(n_ordinates=4), 1)
   head = frame_faces.basis_space(frame)
   label = head.labels[0]
   assert head.axis(label).unit_chart is I
   for space, covector, constant in ((head, [1.0, 0.0], [2.0, 0.0]), (head.riesz(), [2.0, 0.0], [1.0, 0.0])):
       slot = space.factors[0]
       np.testing.assert_allclose(slot.integration_covector().ravel(), covector, atol=1e-14)
       np.testing.assert_allclose(slot.embedded_constant().ravel(), constant, atol=1e-14)
       np.testing.assert_allclose(AxisSectionOperator.of(space * TensorSpace.of_axes(energy), label).mass, 2.0)

   # The integral of a field at the four nodes, by hand, against the retraction over the head in either chart.
   mu, w = np.asarray(frame.measure.nodes).ravel(), np.asarray(frame.measure.weights)
   psi = np.array([0.3, 0.9, 0.5, 0.2])
   moments = np.stack([np.ones_like(mu), mu]) @ (w * psi)  # Phi^T W psi, with P_0 = 1 and P_1 = mu
   for space, x in ((head, moments), (head.riesz(), np.asarray(head.flat_on(moments, (label,))))):
       got = AxisRetractionOperator.of(space * TensorSpace.of_axes(energy), label).apply(np.multiply.outer(x, np.ones(3)))
       np.testing.assert_allclose(got, np.full(3, w @ psi))  # 1.08693 in both charts

The block asserts every number of the first two examples, the integral
1.08693 included. Under the old law
(the covector the slot's form applied to the bare unit, the embedded constant
the bare unit, whatever the chart) its first assertion fails: `[M]` 2026-12-07,
the block run with ``Factor.integration_covector`` and
``Factor.embedded_constant`` replaced in process by those two spellings
reads ``Mismatched elements: 4 / 4`` (100 %) at the first ``assert_allclose``;
the integral of the re-charted head alone reads 2.17386 under it, and 1.08693 on the
native head (unchanged).
The same claims are rows of ``tests/gates/numerics/test_unit_chart.py``, each
with its hand derivation in the row's docstring (the cells, GL8 at degree 3
and GL4 at degree 1, the equispaced dense head, the Legendre and
spherical-harmonic heads at mass :math:`4\pi`, a nodal function slot at 3.8,
a formless slot by counting).

**What reaches the section and the pullback.** In an
INTEGRATED slot over a DENSITY unit the embedded constant is
:math:`G_D u_D`, the form applied once and no inverse taken. In a DENSITY
slot over an INTEGRATED unit (a frame head re-charted to density) it is
:math:`G_D^{+}u_I`, the image of the integrated unit under the inverse face of
the density form. Where the Gram has full rank the inverse is unique:
:math:`G_D e_0 = u_I` fixes :math:`e_0`, which is the constant's coefficient
vector (the page's second example). Where the Gram is singular the solutions
are a coset, and the code takes one representative of it (below); the section
and the pullback are built in every case, and the embedded constant is never
refused. The mass refuses a different condition, a zero mass
(:ref:`spaces-axis-unit-chart-zero-mass`).

**The singular case, exactly as built.** On a frame whose rule does not
resolve every mode (``gauss_legendre(n_ordinates=4)`` at degree 5 has 6 modes
and a Gram of rank 4; ``folded_product(4, 4)`` at degree 2 has 15 modes, rank
5; ``lebedev(order=7)`` at degree 3 has 28, rank 16) the Gram :math:`G_D` has
a kernel. :math:`u_I = \Phi^{\mathsf T}w` lies in :math:`\operatorname{range}
G_D` (:math:`\operatorname{range}G_D = \operatorname{range}\Phi^{\mathsf T}
\supseteq \operatorname{range}\Phi^{\mathsf T}W` for positive weights), so
:math:`G_D u_D = u_I` is solvable, and its solutions are one **coset**
:math:`u_D + \ker G_D`. The constant function is an element of the quotient
by the kernel, and "its coordinates" in the density chart are the coset, not
a vector. Four facts, each measured by the second code block below:

- every element of the coset has the same mass :math:`\langle u_I, c\rangle`
  (:math:`k^{\mathsf T}u_I = k^{\mathsf T}G_D u_D = 0` for a kernel
  :math:`k`, since :math:`G_D` is symmetric), and the same integral;
- every element synthesises to the same function at the nodes (a kernel
  vector has :math:`\Phi k = 0` at every node of positive weight, so
  :math:`\Phi(c + k) = \Phi c`);
- the **coordinates** are not the same: a representative moves by the kernel
  element added to it (all the figures of this list are the code block's, below);
- the value the code returns, :math:`G_D^{+}u_I`, is the representative
  orthogonal to :math:`\ker G_D` (the minimum-norm one), and it is the same
  vector that ``head.flat_on(unit)`` returns for the same head, so the section
  and the pullback take the representative the rest of the head already
  reads (the subsection after the code block). On the three heads above it
  equals :math:`e_0` to :math:`2\times10^{-16}` (3 of 3, all with positive
  weights), and is byte-equal to ``head.flat_on(unit)`` (6 of 6 over the
  three heads under ``riesz`` and under ``dual``).

.. code-block:: python

   import numpy as np

   from orpheus.numerics import frame_faces
   from orpheus.numerics.axis import VarianceChart
   from orpheus.numerics.quadrature import Quadrature

   frame = frame_faces.angular_frame(Quadrature.gauss_legendre(n_ordinates=4), 5)  # 6 modes, Gram of rank 4
   head = frame_faces.basis_space(frame)
   axis = head.axis(head.labels[0])
   n = int(np.prod(axis.shape))
   phi = np.stack([np.asarray(frame.basis.synthesize(np.eye(n)[k].reshape(axis.shape), frame.table)).ravel() for k in range(n)], axis=1)  # modes at the nodes
   w = np.asarray(frame.measure.weights)
   gram, u_integrated = phi.T @ (w[:, None] * phi), phi.T @ w
   u_density = np.asarray(head.riesz().factors[0].unit_in(VarianceChart.DENSITY)).ravel()  # the value the code returns

   eigenvalues, eigenvectors = np.linalg.eigh(gram)
   kernel = eigenvectors[:, np.abs(eigenvalues) < 1e-10 * eigenvalues.max()]
   assert kernel.shape[1] == 2
   shifted = u_density + kernel @ np.array([0.7, -0.4])  # another element of the same coset

   for name, c in (("code's value", u_density), ("shifted", shifted)):
       print(f"{name:13s} G c = u_I: {np.abs(gram @ c - u_integrated).max():.0e}   mass <u_I, c>: {u_integrated @ c:.15f}   max|Phi c - 1| at the nodes: {np.abs(phi @ c - 1).max():.0e}")
   print("coordinates moved by", round(float(np.abs(shifted - u_density).max()), 3), "; kernel component of the code's value:", f"{np.abs(kernel.T @ u_density).max():.0e}")
   assert np.abs(kernel.T @ u_density).max() < 1e-14 and np.abs(u_density - np.eye(n)[0]).max() < 1e-14

`[M]` 2026-12-08 (this block, run at the tip of the retirement): both rows solve :math:`G c = u_I` to
below :math:`10^{-16}`, both have the mass 2.000000000000000, the function
:math:`\Phi c` is 1 at the nodes to 0 and :math:`2\times10^{-16}`, and the
coordinates move by 0.717. With the first line replaced by
``Quadrature.folded_product(4, 4), 2`` (kernel dimension 10, shift
``np.linspace(0.7, -0.4, 10)``) and by ``Quadrature.lebedev(order=7), 3`` (kernel
dimension 12, shift ``np.linspace(0.7, -0.4, 12)``) the coordinates move by 0.69
and 0.696, the mass stays 12.566370614359172 and 12.566370614359174
(:math:`4\pi`) in both rows, the function stays 1 to :math:`2\times10^{-16}`
and :math:`7\times10^{-16}` (shifted) and the code's value stays orthogonal to the kernel to
:math:`3\times10^{-19}` and :math:`7\times10^{-32}`.

**The representative the code takes.** The value ``AxisRetractionOperator._unit`` holds,
the constant's coordinates that the section's mass and apply and the pullback's apply read (the retraction
never reads it), is :math:`u_s = G_D^{+}u_I`: the element of the coset :math:`u_D + \ker G_D` that is
orthogonal to :math:`\ker G_D` in the **Euclidean product of the basis coefficients**, the minimum-norm
element, computed through the inverse face of the density form (the Moore-Penrose inverse at the declared
rank on a dense head, the pseudo-inverse of the diagonal on a diagonal one). The section and the pullback are built over
every slot, whether the kernel meets the slot's space or not; where it does not (``lebedev(order=7)`` at
degree 3 on the 16 live coordinates, or a quotient by a named coordinate on a full-rank head) the form is
invertible on the slot, the constant is one vector, and its mass is :math:`4\pi`. The Euclidean product is
not an object of the space and cannot be: the form is singular exactly on its kernel, so every vector is
:math:`G_D`-orthogonal to the kernel and no product the space carries picks an element of the coset. The
representative therefore depends on how the modes are normalised, and the paragraphs below say where that
matters (on no head the tree ships) and what it does and does not move.

**On every shipped head it is the constant's own coefficient vector.** The first mode of each head of the
gate and of the production moment spaces is the constant function, with the value 1 at every node, so
:math:`\Phi e_0 = \mathbf 1` and :math:`G_D e_0 = \Phi^{\mathsf T}W\Phi e_0 = \Phi^{\mathsf T}w = u_I` for
every such head whatever its rule. Hence :math:`u_s = G_D^{+}G_D e_0 = e_0 - P_{\ker}e_0`: the constant's
coefficient vector with its component in the kernel removed (:math:`P_{\ker}` the Euclidean orthogonal
projector onto :math:`\ker G_D`). Where the rule integrates every mode other than the constant against 1 to
zero, :math:`u_I = (\sum_i w_i)\,e_0`, so :math:`e_0\in\operatorname{range}G_D\perp\ker G_D`, the projection
removes nothing and :math:`u_s = e_0`: no choice is involved and the normalisation of the modes does not
enter. `[M]` 2026-12-08 (a probe from outside the tree, ``python -O``, the worktree's ``orpheus`` printed
first, the kernel from an ``eigh`` of :math:`\Phi^{\mathsf T}W\Phi` with the relative cutoff
:math:`10^{-10}`; the same four fixtures as the edge below):

.. list-table::
   :header-rows: 1
   :widths: 30 10 15 15 15 15

   * - Head
     - :math:`\dim\ker G_D`
     - :math:`\lVert P_{\ker}e_0\rVert_2`
     - :math:`\lVert u_s - e_0\rVert_\infty`
     - :math:`\lVert u_s - (e_0 - P_{\ker}e_0)\rVert_\infty`
     - :math:`\lVert u_I - u_{I,0}e_0\rVert_2/\lVert u_I\rVert_2`
   * - ``gauss_legendre(n_ordinates=4)``, degree 5
     - 2
     - 4.2e-17
     - 1.4e-16
     - 1.4e-16
     - 3.4e-17
   * - ``folded_product(4, 4)``, degree 2
     - 10
     - 2.9e-17
     - 5.4e-17
     - 5.1e-17
     - 6.5e-17
   * - ``lebedev(order=7)``, degree 3
     - 12
     - 0
     - 2.0e-16
     - 2.0e-16
     - 3.9e-17
   * - ``gauss_legendre(n_ordinates=2)``, degree 5 (the edge, below)
     - 4
     - 0.362
     - 0.338
     - 2.2e-16
     - 0.362

The identity :math:`u_s = e_0 - P_{\ker}e_0` holds to round-off on all four rows (last-but-one column), and
:math:`u_s = e_0` on the three heads whose :math:`u_I` is parallel to :math:`e_0`. On the production side the
12 production moment spaces with a singular head form (the box and the cylinder at L1 to L3, each built by
``SNProblem.moment_space`` and by ``HarmonicFrame.moment_space_on``) carry 48 valid pairs
``TrialTest(S, S.dual(), node_tested)`` (the energy slot is formless, so ``node_tested`` ranges over the
subsets of the other labels), hence 96 derived spaces: 48 with the head slot in the density chart and a
non-empty ``K``, 48 in the integrated chart with none (`[M]` 2026-12-08, counted over the pair gate's fixture).
On the 48 density-chart slots the component of :math:`u_s` off :math:`e_0` is at most :math:`1.2\times10^{-16}`
of :math:`\lVert u_s\rVert` (48 of 48, ``python -O`` probe), and the pair gate asserts
:math:`u_s = e_0` to :math:`10^{-15}` on each of them.

**A kernel shift moves the mass and the function not at all, and the coordinates by the shift.** Let
:math:`k\in\ker G_D`. The mass is the pairing of the slot's covector with the representative, and the
covector of a density slot over an integrated unit is :math:`u_I`, which annihilates the kernel
(:math:`k^{\mathsf T}u_I = k^{\mathsf T}G_D u_D = 0`), so :math:`\langle u_I, u_s + k\rangle = \langle u_I, u_s\rangle`.
The function the pullback of the constant writes, :math:`\Phi u_s`, is the same at :math:`u_s + k` since
:math:`\Phi k = 0` at every node of positive weight. :math:`R\circ E = \mathrm{id}` holds for any
representative of non-zero mass. What moves is the pair the section and the pullback WRITE: the pullback's
coordinates by :math:`k` scattered over the other axes, the section's by the same over the mass. A reader of
those coordinates on such a slot therefore reads a gauge, and two codes that took different representatives
would both be right. `[M]` 2026-12-08 over the 66 slots that the guard refused at the base (60 production:
on each of the 12 spaces, ``S.dual()`` and the derived space whose head slot is in the density chart for each of the
4 valid pairs, so :math:`12\times5`; 6 gate: the three heads under ``riesz`` and ``dual``; instrument: ``python -O`` probe, the
kernel of each slot from an ``eigh`` and its dimension equal to the declared kernel's on 66 of 66):

- the representative is orthogonal to the kernel to :math:`4.0\times10^{-17}`, synthesises to 1 at the nodes to
  :math:`2.2\times10^{-16}`, has the mass :math:`\sum_i w_i` to :math:`1.4\times10^{-16}` relative (``math.fsum`` of the
  rule's weights), and :math:`R\,E\,\phi = \phi` to :math:`1.4\times10^{-16}` relative;
- 7 280 shifts (every kernel column and a random rotation of the kernel basis, at amplitudes
  :math:`10^{-3}, 0.37, 1, 10, 10^{3}`): :math:`R\,E\,\phi = \phi` still to :math:`5.5\times10^{-16}`, the
  function at the nodes moves by at most :math:`1.9\times10^{-15}` per unit of amplitude, the mass by at most
  :math:`3.2\times10^{-14}` relative, and the section's coordinates by at least :math:`3.3\times10^{-5}`;
- the mass is invariant to round-off, not to the byte at every amplitude: at the gate's amplitude 0.37, 0 of 1 248
  shifts on the 6 gate slots (every column and 200 random unit kernel directions per slot) and 0 of 680 on the
  production slots flip a byte of it; at amplitude 1, 20 of 680 on the production slots do, and at
  :math:`10^{3}`, 270 of 680; 1 080 of the 7 280 shifts move a byte of the mass.

**Who reads the coordinates.** `[M]` 2026-12-08, an AST census of ``orpheus/`` (409 files): 8 modules import
``orpheus.numerics.axis_marginal``, and 5 sites build a section or a pullback (the section in
``sn/acceleration/dsa.py``, ``sn/operators/radial_characteristic.py``,
``transport/fields/angular_source_sink.py`` and ``transport/operators/angular_lift.py``, the pullback in
``sn/solver.py``), each passing the literal label ``"angular"``. A frame head carries another label, ``harmonic`` or
``legendre`` (66 of 66 slots of the measurement above), and the 32 production moment spaces (4 problem kinds, L0 to
L3, both builders) carry no ``"angular"`` label at all (0 of 32; the control is that each of the 32 has exactly one frame head, labelled ``legendre`` on 16 and
``harmonic`` on 16). The three sites that pass the problem's ``angular_bulk_space`` (``dsa.py``,
``radial_characteristic.py``, ``solver.py``) address an axis that stores a ``Quadrature``, a nodal axis, on 4 of 4
problem kinds (slab, box, sphere, cylinder); the other two take their space as an argument. So no production
section or pullback site addresses a head slot whose representative is a choice: 0 of 5. The reach that is not production is the trial and test pair
(:ref:`spaces-trial-test`): ``S.dual()`` has a singular head form on the 12 spaces above, and each of the 96
derived spaces of the 48 valid pairs builds its section (mass the rule's total weight, ``math.fsum`` of the
frame's weights, to :math:`10^{-12}` relative), :math:`R\,E\,\phi = \phi`, and
:math:`R\,R^{\dagger}\phi = \text{mass}\cdot\phi`. The gate rows of this subsection are, in
``tests/gates/numerics/test_unit_chart.py``,
``test_the_section_and_the_pullback_over_a_singular_head_are_built``,
``test_the_representative_is_orthogonal_to_the_kernel_and_is_the_riesz_image``,
``test_a_kernel_shift_of_the_representative_moves_no_mass_and_no_function`` and
``test_on_a_head_whose_rule_integrates_every_mode_the_representative_is_the_constants_own_coefficients``
(each over the three heads under ``riesz`` and ``dual``), and the pair row of
``tests/gates/cross_method/w1/test_singular_head_pair_reach.py``.

**The edge: a head built past its rule's exactness.** The identity :math:`G_D e_0 = u_I` does not need the
rule to be exact, but :math:`e_0\perp\ker G_D` does. ``gauss_legendre(n_ordinates=2)`` at degree 5 has 6 modes
and a Gram of rank 2, and its two points do not integrate :math:`P_4` against 1 to zero, so :math:`u_I` is not
parallel to :math:`e_0` (the off-:math:`e_0` fraction is 0.362) and :math:`u_s = e_0 - P_{\ker}e_0` differs from
:math:`e_0` by 0.338 in the max norm (the table above). A rescaling of the modes (a diagonal rescale
``linspace(0.5, 3, n)`` of the basis, the same function space) moves the representative by 0.346 (2-norm) on that head,
0.386 on ``gauss_legendre(n_ordinates=2)`` at degree 6 and 0.335 on ``gauss_legendre(n_ordinates=3)`` at degree
8, all of it in the kernel (`[M]` 2026-12-08, ``python -O`` probe), against at most :math:`1.6\times10^{-16}` on
the three shipped heads. On such a head the section writes a polynomial that is 1 at
the nodes and not 1 on the continuum, legal because it is in the coset, and its coordinates are an accident of
how the modes are normalised. The edge is not gated: no head the tree ships is one, there is no production
reader of coordinates on such a slot (above), and the row that fixes :math:`u_s = e_0` on the shipped heads is
its tripwire, reddening on the first head that is not. What a reader of coordinates on such a slot needs is a
declared gauge, which the quotient of the slot does not carry (issue #776 holds the question).
.. dropdown:: First got wrong: six readings of the unit's chart that did not hold

   - *Re-chart the unit by the slot's chart for every axis* (assume the unit is
     always in the density chart, and convert): refuted for the question
     "which chart is the unit in", and the fact it establishes is that the
     unit's chart is per origin: it fixes the nodal INTEGRATED cell and breaks
     every native frame head (error 1.0 to 11.6, `[M]` 2026-12-06, issue #774).
   - *Refuse an off-native slot at the mint*: refuses the 304 mints of the
     trace's ``net_current`` (an INTEGRATED slot with the identity form, where
     the covector already equals the unit) unless an identity form is carved
     out.
   - *The embedded constant of an INTEGRATED slot as the slot's own form
     applied to the unit* (the form of a nodal INTEGRATED slot is
     :math:`V^{-1}`): the mass :math:`\sum 1/V_i`, not 3.8; the gate row
     reddens it. The right form is the density-chart one, :math:`G_D u_D`.
   - *The covector in the off-chart branch as the partner's form applied to
     the unit*: reddens every law row of the gate (11 of the 17 rows it had
     when this was measured); the unit is already in the opposite chart, and
     a second application of a form is the old defect again.
   - *The first placement of the guard*, reasoned as "the only reader whose
     output bytes show the representative". `[REFUTED 2026-12-07]` The
     covector is minted on ``space.dual()``, whose slot has the kernel in
     ``K``, so the same representative already appears unguarded in the bytes
     of the covector and of ``integral``; only the retraction's ``apply``
     hides it. The guard stayed in ``_unit`` for another reason: a refusal
     inside ``Factor.unit_in`` would also have refused the covector and
     ``integral``, which build and are correct on those slots. (The guard was
     retired later; see the next box.)
   - *A law row* :math:`G_D\cdot\texttt{unit\_in}(c) =
     \texttt{unit\_in}(c.\text{flip})`, proposed because it "can never read
     false". `[REFUTED 2026-12-07]` a bare unit, :math:`G u` and the diagonal
     reciprocal on a dense head each redden it, so it does discriminate. The
     row is still not added: where the head spans the constant, the synthesis
     row implies the law, and both flag the same wrong candidates (6 of 6
     heads probed). The row that sees every case is "the embedded constant
     synthesises to 1 at the nodes", with a head whose span lacks the constant
     as the control that reads otherwise.

.. dropdown:: First got wrong: a guard on the singular slot, retired by #776 item 1

   **The guard.** The repair of #774 shipped a refusal in ``AxisRetractionOperator._unit``, tagged
   ``SCOPE-BOUNDARY[guard]``: the section's mass, the section's apply and ``of``, and the pullback's apply raised
   ``ValueError`` ("the unit of axis ... is written in the integrated chart and the slot is in the density chart ...
   singular") when the slot was in the density chart, the axis's unit in the integrated chart, and the form's kernel
   met the slot's space (``intersect(S, ker G).dim > 0``: the slot was a quotient by a kernel direction). The
   retraction was built and integrated in every case. The reason was that the representative of the coset was not
   ruled, and a refusal made the choice visible. Its reach, `[M]` 2026-12-07 (a probe over the 32 production moment
   spaces of the SN problems, ``TrialTest(S, S.dual(), node_tested)`` for every subset of the axes, the section and
   the pullback probed over the head slot of each derived space): ``S.dual()`` reached it on 12 of the 32 spaces (the
   12 whose head form is singular); of the 128 valid pairs (the other 128 of the 256 constructions are refused by the
   pair's own invariants), the 48 on those 12 spaces had exactly one derived space on which the section and the
   pullback over the head slot were refused (the functional space in 24, when the head is not node-tested, and the
   residual space in 24, when it is), and the 80 pairs on the other 20 spaces had none. The issue's spy over six gate
   directories found 0 mints of the cell by a production caller.

   **The guard's key, corrected three times.** Each key refused a slot whose
   constant is well defined, and a gate row reddens the key before it. `[M]`
   2026-12-07, in-process arms over ``test_unit_chart.py``:

   .. list-table::
      :header-rows: 1
      :widths: 30 40 30

      * - Key
        - Slot it wrongly refused
        - Reading
      * - the axis's form has a kernel
        - ``lebedev(order=7)`` at degree 3 on the 16 live coordinates
          (``S`` avoids the kernel)
        - the arm reddens that row (42-row file, 2026-12-07: 8 failed; at its 37 rows before the zero-floor rows, 6 failed)
      * - the axis's kernel and the slot's ``K`` both nonzero
        - a quotient by a named live coordinate, on a slot whose ``S`` avoids the kernel
        - 2 of 2 rows of that kind red (42-row file: 7 failed, the other 5 red on the
          refusal's message only: 3 edge rows and 2 zero-floor rows; 5 failed at 37 rows)
      * - :math:`\ker G\cap S\ne 0` (the key the guard shipped with)
        - none: 0 of 70 slots changed from built to refused
        - 42 of 42 rows pass

   **The ruling and the alternative not taken.** Issue #776 (item 1) offered two ways to remove the refusal; the
   costs were `[R]`. (a) *Retire the guard and take the minimum-norm representative everywhere*: it is the one the
   head's own Riesz map and the covector of the dual's slot already return, the coset's mass, function and integral
   do not move, and :math:`R\circ E = \mathrm{id}` holds for any representative; the cost is that the representative is
   then a default of the code and not a property of the space, so two readers that disagree on the gauge are both
   right. (b) *Name the gauge on* ``Subquotient``: the representative of the constant would be a property of the
   quotient, declared where the slot is built, and the guard would become the absence of a declared gauge; the cost
   is a new declared field on a value that has a content identity, a declaration at every slot built on a singular
   head, and, if the default declaration is the minimum-norm one, (a) again with a longer spelling; its gain is that
   the quotient states what it quotients by. The user ruled (a) on 2026-12-07 (the ruling's own wording is
   in the session record of #776, not here), and (b) was not built. The elegance review of the change (2026-12-08)
   gave the reasons for deferring it, measured above: 0 of 5 production readers read coordinates on such a slot, and on
   every shipped head the representative is the constant's own coefficient vector, so there is no gauge to name; the
   row that fixes :math:`u_s = e_0` is the tripwire for the first head where one would be needed.

   **The retirement.** The guard, its tag, its ``Raises`` entries (``_unit``, ``AxisSectionOperator.of``,
   ``AxisSectionOperator.mass``) and the three imports only it used were deleted. `[M]` 2026-12-08, base
   ``_mint`` against the retired one, compared on the bytes of ``_unit``, ``covector``, ``mass``, the section's
   ``apply`` and the pullback's ``apply`` (and on the exceptions) over 640 slots (every non-energy label of the 32
   production spaces, of their duals and of the derived spaces of 128 valid pairs): 580 of 580 slots that the guard
   did not refuse are equal, and the other 60 are the 60 refusals the base raised (a planted 1-ULP change of
   ``_unit`` reads unequal, so the comparison sees a moved byte). The two bodies of ``_unit`` are equal as ASTs once
   the guard's ``If`` is removed.

**Numerical evidence.** The defect re-introduced in process (the covector the
slot's form applied to the bare unit, the embedded constant the bare unit,
whatever the chart) reddens 24 of the 37 rows the file had at the commit that
carried the repair and its first gates, and 0 of the 5 682 other tests of
``tests/gates/numerics`` (`[M]` 2026-12-07, ``python -O -m pytest
-p no:cacheprovider --color=no -m "not slow" tests/gates/numerics`` with an in-process
plugin that replaces the two ``Factor`` reads: 24 failed, 5 690 passed, 5 xfailed;
the unmutated run of the file reads 0 failed; the mutated reads ran 462 times). The 13 rows
that stay green are the ones that do not read either mutated method: the census of the index-set classes, the
three per-arm unit rows, the zero unit, the density slot's mass, the two formless rows, the
zero-mass refusal, the enum's home, the synthesis row (it reads ``unit_in`` itself), the
read-only row, and the DENSITY row of the nodal function slot (its charts agree, so the old
law is right there). Before the fix no gate witnessed the law: the retraction, the section
and the pullback were each satisfied by any pair :math:`(G_s, u_s)`. No production value was
wrong at the base: of 3032 mints over the numerics, transport, sn, diffusion, homogeneous and
cross-method gates, 0 were in a cell where the charts differ with a non-identity form
(`[M]` 2026-12-06, the spy recorded in issue #774). With the five rows the file had gained
by 2026-12-07 (42 rows), the same mutation reddened the same 24 and no other (24 failed, 18 passed,
`[M]` 2026-12-07, the file alone; the reading at 66 rows is the next paragraph): the rows of the zero floor
(:ref:`spaces-axis-unit-chart-zero-mass`) do not read either mutated method.

**Numerical evidence of the representative's gates.** `[M]` 2026-12-08, in-process pytest plugins (nothing on disk
changes), ``python -O -m pytest -p no:cacheprovider --color=no`` over ``tests/gates/numerics/test_unit_chart.py``
(66 rows) and the pair row of ``tests/gates/cross_method/w1/test_singular_head_pair_reach.py`` (1 row), 67 in all;
the unmutated run reads 67 passed. Rows reddened, of 67:

.. list-table::
   :header-rows: 1
   :widths: 46 10 44

   * - Mutation
     - Red
     - Rows
   * - the retired guard put back (the base's ``_unit`` loaded under another module name)
     - 28
     - built 6, orthogonal 6, :math:`e_0` 6, kernel shift 6, re-charted 3, pair 1
   * - the representative shifted by 0.37 times a unit kernel vector
     - 13
     - orthogonal 6, :math:`e_0` 6, pair 1; the kernel-shift row stays green (6 of 6), by design
   * - the representative doubled
     - 28
     - the same 28 rows as the guard put back
   * - the integration covector shifted by 0.37 times a kernel vector (it no longer annihilates the kernel)
     - 4
     - kernel shift 4 of 6
   * - the pullback scatters the covector and not the constant
     - 29
     - built 6, kernel shift 6, re-charted 3, pair 1 and 13 rows of the older laws
   * - the defect of ERR-128 as catalogued
     - 49
     - 48 of the 66 rows and the pair row (the rows are listed in the entry)

The shift of the representative is the discriminating arm of the gauge claims: it reddens the two rows that read
the representative's value (orthogonality to the kernel, the constant's own coefficients) and none of the rows that
read the gauge-free mass, so the mass is invariant by the law and not by a vacuous leg.


.. _spaces-axis-unit-chart-zero-mass:

The zero mass, and the constant of a sub-slot
---------------------------------------------

The section over a slot is :math:`E = (u_s/M)\otimes\mathrm{id}` with
:math:`M = \langle m, u_s\rangle`, and :math:`R\circ E = \mathrm{id}` for
**any** embedded constant :math:`u_s` of non-zero mass. So the section over a
slot exists exactly when the mass :math:`M` of the slot's covector :math:`m`
against the slot's embedded constant :math:`u_s` is non-zero, and the code
refuses it exactly when that mass is zero. The mass is zero in three
mathematical cases:

- a signed measure (or a modal head whose span is orthogonal to the constants)
  whose terms cancel;
- the constant inside :math:`K`: the embedded constant of the slot is then the
  zero element of :math:`S/K`, and the zero space :math:`K = S` is the extreme
  of this case;
- a head whose integrated unit is a multiple of :math:`e_0` (an orthogonal head:
  Gauss-Legendre, or Lebedev at a resolved degree) whose slot lacks the
  constant's mode: :math:`m` vanishes on :math:`S`.

The last case is not a general criterion. The constant being absent from
:math:`S` does not make the mass zero where the head is not orthogonal. `[M]`
2026-12-07 (``python -O`` probe from outside the tree, ``orpheus.__file__``
printed first): equispaced 8 nodes on :math:`(-1, 1)`, Legendre degree 3,
integrated unit :math:`u_I = (2, 0, -0.2222, 0)`, density slot :math:`S = \{2\}`
(the :math:`P_2` mode alone), :math:`K = 0`. The constant is not in the slot,
the mass is 0.1935, the section builds, and :math:`R E \phi = \phi` to round-off
(the largest difference is :math:`4.4\times10^{-16}`) for
a field :math:`\phi = (1, 2, 3)`; :math:`S = \{1, 2, 3\}` reads the same. The
two criteria, "the constant is a non-zero element of :math:`S/K`" and "the mass
is non-zero", coincide only where :math:`u_I` is a multiple of :math:`e_0`.

*What the code does, and what is open.* On a dense head the embedded constant
of a sub-slot or a quotient is the axis's unit written in the slot's chart
through the slot's induced form (:meth:`Factor.unit_in
<orpheus.numerics.factor.Factor.unit_in>`): it is the image of the axis's
constant in the slot, not a selection of the constant inside :math:`S/K`. What
the unit of a sub-slot or a quotient of a dense head should mean is open
(item 2 of issue #776 and its comment).

*The floor.* The code computes :math:`M` as a correctly rounded sum, so in the
last two cases it is not zero but round-off: :math:`u_s` of order
:math:`10^{-16}` times the covector. The read of the mass compares it with
:math:`64\,\varepsilon` times the **scale of the whole axis**,
:math:`\sum_i |u_i (G u)_i|` (``Factor.constant_scale``: the size of the terms of
the mass of the full axis, :math:`4\pi` on a sphere-rule frame head, 2 on a
Gauss-Legendre one, :math:`\sum|w|` on a nodal axis; it does not depend on the
slot's :math:`(S, K)` or its chart). The slot's own terms
:math:`|m_i u_i|` are not the scale, because they shrink with the constant:
the floor taken from them shrinks with the round-off and never fires.
`[M]` 2026-12-07, three slots read at the tip (probe from outside the tree,
``orpheus.__file__`` printed first):

.. list-table::
   :header-rows: 1
   :widths: 34 14 20 16 16

   * - Slot (density chart)
     - Mass read
     - Floor from the slot's own terms
     - Floor from the axis (scale)
     - Tip
   * - Lebedev 7, degree 3, ``S`` = the 16 live, ``K`` = {0}
     - 1.6e-31
     - 2.3e-45 (silent)
     - 1.8e-13 (12.566)
     - refused
   * - Gauss-Legendre 8, degree 3, ``S`` = whole, ``K`` = {0}
     - 1.8e-33
     - 2.6e-47 (silent)
     - 2.8e-14 (2.000)
     - refused
   * - Lebedev 7, degree 3, ``S`` = live[1:6], ``K`` = 0
     - 2.0e-32
     - 2.9e-46 (silent)
     - 1.8e-13 (12.566)
     - refused

Divided through, the embedded constant's largest entry over the mass is
:math:`1.2\times10^{15}`, :math:`2.7\times10^{16}` and :math:`4.3\times10^{15}`
on the three rows, which is the amplification a section applied through
that division would give. The refusal names its cause ("zero space" when
:math:`K = S`; on any other proper slot the two ways the mass can vanish: a
signed measure whose terms cancel, or the integration covector vanishing on
the slot's embedded constant, with the constant lying inside :math:`K` as its
example) and the retraction over the same axis stays legal. A control: nodal weights
:math:`(1, 1, 1, 10^{-9})` with :math:`K = \{0, 1, 2\}` give the mass
:math:`10^{-9}`, nine orders below the axis's scale 3, and the section is
built: the surviving weight is one exact number, not a cancellation.

*What is not built, and the limit of a floating floor.* The floor is a
numerical threshold, not an exact decision that the mass is zero; an exact
decision needs a subspace-membership test on the :math:`S` and :math:`K`
declarations. The floor is :math:`64\,\varepsilon = 1.42\times10^{-14}` of the
axis's scale. `[M]` 2026-12-07 (nodal weights :math:`(1, 1, 1, r)`, the slot
:math:`S = \{3\}`, axis scale :math:`3 + r`): masses with
:math:`r = 10^{-9}, 10^{-12}, 10^{-13}` and :math:`5\times10^{-14}` build (the
last at a ratio :math:`1.7\times10^{-14}` to the scale); :math:`r = 3\times10^{-14}`
(ratio :math:`10^{-14}`) and every smaller one, down to :math:`10^{-300}`, are
refused. Before the floor took the axis's scale, :math:`r = 10^{-14}`,
:math:`10^{-16}` and :math:`10^{-300}` built (the tree before that change,
probed the same way). A genuine mass below the floor is therefore refused, and
a round-off mass above it would be built; the second is not measured to occur.
The weights are exact numbers, so the refusal is a property of the threshold
and not of the arithmetic: no finite floor separates a tiny genuine mass from
round-off.

*A known defect, not repaired here.* A quotient by a named coordinate whose
:math:`K` meets the support of the covector without containing the constant
has a mass that is not the measure's (the same family as the sub-slot above): on equispaced 8 nodes at degree 3
(covector :math:`u_I = (2, 0, -0.2222, 0)`), ``K`` = {0} reads the mass
0.2143, where ``K`` = {3} and ``K`` = {1} read 2.0000 (`[M]` 2026-12-07). The
covector does not vanish on :math:`K` (:math:`u_I[0] = 2`), so the integral is
not a well-defined functional on :math:`S/K`, and such a slot constructs and
returns a number. The two pins that pass do so because :math:`u_I` is zero on
modes 1 and 3. Whether such a quotient should construct is a ruling; it is
item 2 of issue #776.


.. _spaces-collapse-pair-two-arrows:

Three arrows, and the mass between them
---------------------------------------

.. note::

   In this section :math:`u` and :math:`m = G_k u` are written for a slot in
   the chart its axis's unit is written in (the nodal and continuum rows of
   :ref:`spaces-axis-unit` and the native frame head). In general :math:`m` is
   the covector of the slot and :math:`u` the constant in the slot's own
   chart, :math:`u_s` of :ref:`spaces-axis-unit-chart`; every formula below
   holds with those two substitutions, because each uses only
   :math:`m = G_s u_s` for the slot's own form :math:`G_s`.

Write :math:`V = V_k \otimes V'` for the product whose first factor is
the axis being collapsed, with the product metric
:math:`G_V = G_k \otimes G_{V'}` (:eq:`spaces-axis-product`), and a field
as its slices :math:`\psi = (\psi_n)_n`, :math:`\psi_n \in V'`. The
**retraction** is fibre integration over that factor, the pushforward
:math:`\pi_*` along the projection that forgets the axis:

.. math::
   :label: spaces-collapse-retraction

   (R\,\psi)(\cdot) \;=\; \sum_{n} m_n\,\psi(n,\cdot),
   \qquad
   R \;=\; m^{\mathsf T}\otimes \mathrm{id}_{V'} ,
   \qquad
   R : V \longrightarrow V' .

On a nodal axis :math:`m = w` and this is the weighted sum over the
axis: the scalar flux :math:`\phi = \sum_n w_n \psi_n` on the angular
axis, the volume integral on a spatial one.

.. (vv-status rationale) Structural/representational identity: it STATES
   what ``AxisRetractionOperator.apply`` computes (the covector m, the constant in the chart opposite to the slot's,
   contracted over the axis's ndarray dims). Not a solver claim: no
   flux, no eigenvalue, no discretization error. The verifiable content
   is the nodal battery ``tests/gates/numerics/test_axis_marginal.py``
   (the tightness row against the single-region indicator frame's own
   analysis content; G6.5 bit-identically against a hand-spelled einsum
   on the real S_N carrier) and the G5 rows of
   ``tests/gates/numerics/test_axis_marginal_lift.py`` (array_equal with
   the hand einsum over the raw weights, 16 nodal spaces). The modal
   content of the same contraction is the separate, testable label
   spaces-axis-marginal-integral.
.. vv-status: spaces-collapse-retraction documented

.. implements:: spaces-collapse-retraction
   :by: py:method:orpheus.numerics.axis_marginal.AxisRetractionOperator.apply

   **Implemented by** 2 sites. The kernel is the operator's; the
   canonical field-level consumer re-spells nothing: since CS4b S6.2
   :meth:`AngularField._integrate_angular_values
   <orpheus.transport.fields._bases.AngularField._integrate_angular_values>`
   IS this ``apply`` on the angular axis, so the tree has one
   realization of the angular reduction and not two.

.. implements:: spaces-collapse-retraction
   :by: py:method:orpheus.transport.fields._bases.AngularField._integrate_angular_values

Its Hilbert adjoint is where the three-arrow discipline is forced. Under
the product metric the adjoint is the **pullback**, the constant function
along the axis times the marginal field, with no metric in it:

.. math::
   :label: spaces-collapse-adjoint-is-pullback

   R^{\dagger} \;=\; \pi^{*} \;=\; u \otimes \mathrm{id}_{V'},
   \qquad
   (\pi^{*}\varphi)(n,\cdot) \;=\; u_n\,\varphi(\cdot) .

.. (vv-status rationale) Structural identity: under the product metric
   G_V = G_k (x) G_V', <R psi, phi> = <psi, u (x) phi>_G for every psi
   and phi (the derivation in spaces-collapse-pair-pullback), so the
   Hilbert adjoint of fibre integration is the pullback u (x) id, with no
   inverse of G. Representational, not a solver claim (no physics
   enters; it holds for every axis on which the product condition holds,
   and it is the unique adjoint when G_V is invertible). The verifiable
   content is ``tests/gates/numerics/test_retraction_adjoint_is_the_pullback.py``
   (S6.1: the type, the involution, array_equal with the broadcast; S6.2:
   the product condition and reciprocity, the weights read from the raw
   axes; S6.4: the generic sandwich as the X4 witness), the G3 family of
   ``tests/gates/numerics/test_axis_marginal_lift.py`` (reciprocity over
   38 (space, axis) rows, modal heads with dense forms included), and the
   G6.3 row of ``tests/gates/numerics/test_axis_marginal.py`` with its vv
   #19 NEGATIVE leg (the same pairing under a deliberately stripped
   spatial measure must break at O(1)).
.. vv-status: spaces-collapse-adjoint-is-pullback documented

.. implements:: spaces-collapse-adjoint-is-pullback
   :by: py:method:orpheus.numerics.axis_marginal.AxisPullbackOperator.apply

   **Implemented by** 2 sites. The pullback's ``apply`` is the right-hand
   side, :math:`u \otimes \varphi`; the retraction's ``adjoint`` is the
   equality itself, returning that operator as :math:`R^{\dagger}` (so
   ``R.H`` is the closed form, not the generic wrapper).

.. implements:: spaces-collapse-adjoint-is-pullback
   :by: py:method:orpheus.numerics.axis_marginal.AxisRetractionOperator.adjoint

So :math:`(R, R^{\dagger}) = (\pi_*, \pi^{*})` is the discrete
realization of the fibre-integration / pullback adjunction, and the
pairing

.. math::

   \langle R\psi,\ \varphi\rangle_{V'}
   \;=\;
   \langle \psi,\ \pi^{*}\varphi\rangle_{V}

holds on the *physical* metrics with no correction factor at all
(`[M]` 2026-08-24 on nodal axes: bounded by :math:`3.7\times10^{-13}`
relative over 200 draws on the shipped S\ :sub:`N` carrier and
:math:`1.6\times10^{-13}` on the synthetic three-axis fixture, a
scalar-valued identity whose relative residual is set by cancellation in
the inner products, not by the operators; see
:ref:`spaces-collapse-pair-evidence`. Gate G3 normalises the residual by
:math:`\lVert G\psi\rVert\,\lVert\pi^{*}\varphi\rVert` instead and bounds
it at :math:`16\varepsilon` over 38 rows, modal heads included).

**The pullback is not the section.** :math:`\pi^{*}` places
:math:`\varphi` along the unit unchanged, so :math:`R\pi^{*}\varphi =
(m^{\mathsf T}u)\,\varphi = \langle m, u\rangle\,\varphi`: it is a right
inverse of :math:`R` only after division by the axis's mass. That
division is the third arrow:

.. math::
   :label: spaces-collapse-section

   (E\,\varphi)(n,\cdot) \;=\; \frac{u_n\,\varphi(\cdot)}{\langle m, u\rangle},
   \qquad
   E \;=\; \frac{u}{\langle m, u\rangle}\otimes\mathrm{id}_{V'}
   \;=\; \frac{\pi^{*}}{\langle m, u\rangle}
   \;=\; R^{\dagger}\,(R\,R^{\dagger})^{-1},
   \qquad
   R\circ E \;=\; \mathrm{id}_{V'} .

.. (vv-status rationale) Structural/representational identity: it STATES
   what ``AxisSectionOperator.apply`` computes (divide by the axis's mass
   <m, u>, then place along the unit) and identifies it as the
   Moore-Penrose right inverse of the retraction in the two spaces' own
   metrics. Not a solver claim. The verifiable content is the G4 family
   of ``tests/gates/numerics/test_axis_marginal_lift.py`` (R o E = id at
   nulp max(4, N_k) and E o R idempotent, over 38 rows), the G5 rows
   (bit identity with the nodal pair; the mass array_equal to math.fsum
   of the weights over 120 shipped rules), and the nodal battery in
   ``tests/gates/numerics/test_axis_marginal.py``: G6.1, G6.2, G6.6
   (bit-identity with the shipped isotropic-source kernel on the real
   S_N carrier).
.. vv-status: spaces-collapse-section documented

.. implements:: spaces-collapse-section
   :by: py:method:orpheus.numerics.axis_marginal.AxisSectionOperator.apply

   **Implemented by** 3 sites. The kernel is the operator's; the mint
   supplies the mass, summed correctly rounded; the canonical
   producer-side consumer re-spells nothing: since CS4b S6.2
   :meth:`AngularSourceSink.from_isotropic
   <orpheus.transport.fields.angular_source_sink.AngularSourceSink.from_isotropic>`
   IS this ``apply`` on the angular axis.

.. implements:: spaces-collapse-section
   :by: py:function:orpheus.numerics.axis_marginal._mint

.. implements:: spaces-collapse-section
   :by: py:method:orpheus.transport.fields.angular_source_sink.AngularSourceSink.from_isotropic

The three identities in :eq:`spaces-collapse-section` follow in one line
each: :math:`R E \varphi = (m^{\mathsf T}u)\,\varphi/\langle m,u\rangle =
\varphi`; :math:`R R^{\dagger} = R\pi^{*} = \langle m, u\rangle\,
\mathrm{id}`, a nonzero scalar, so :math:`(RR^{\dagger})^{-1} =
1/\langle m, u\rangle`; and :math:`E = \pi^{*}/\langle m, u\rangle`.

Since :math:`R` is rank-deficient by construction, *many* right inverses
exist. On a nodal axis, putting all the mass on one slot,
:math:`(\iota_0\varphi)(n,\cdot) = \delta_{n0}\,\varphi/w_0`, is one.
:math:`E` is distinguished among them by being the **minimum-norm** one,
which is what :math:`R^{\dagger}(RR^{\dagger})^{-1}` says: it is the
Moore–Penrose pseudo-inverse in the two spaces' own metrics. `[M]`
2026-08-24 on the synthetic fixture and one draw (``default_rng(21)``),
:math:`\lVert E\varphi\rVert_V = 1.700` against :math:`\lVert
\iota_0\varphi\rVert_V = 4.389` for the one-slot right inverse, a factor
2.6, with both satisfying :math:`R\circ(\cdot) = \mathrm{id}` at the
round-off floor.

The four arrows close into a square, and every entry is one of the
operators or one of their adjoints:

.. list-table:: The collapse square (:math:`M \equiv \langle m, u\rangle`, the mass)
   :header-rows: 1
   :widths: 22 30 48

   * - Arrow
     - What it is
     - Identity
   * - :math:`R = \pi_*`
     - fibre integration (the pairing with :math:`m` over the axis)
     - :math:`R\,R^{\dagger} = M\,\mathrm{id}`
   * - :math:`R^{\dagger} = \pi^{*}`
     - the pullback (:math:`u\otimes\varphi`; on a nodal axis the
       **plain** broadcast)
     - :math:`R^{\dagger} = M\,E`, the anti-ERR-051 scalar
   * - :math:`E`
     - the section (:math:`u\otimes\varphi` **after** dividing by
       :math:`M`)
     - :math:`R\circ E = \mathrm{id}`, and :math:`E` is minimum-norm
   * - :math:`E^{\dagger}`
     - the :math:`m`-mean (on a nodal axis the :math:`w`-average)
     - :math:`E^{\dagger} = R/M`, and :math:`E^{\dagger}\circ R^{\dagger} = \mathrm{id}`

and the composite in the other order,

.. math::

   P \;\equiv\; E\circ R,
   \qquad
   (P\psi)(n,\cdot) \;=\; \frac{u_n}{M}\sum_{n'} m_{n'}\,\psi(n',\cdot),

is the **conditional expectation onto the functions constant along the
axis**: it is idempotent and, because :math:`P^{\dagger} =
R^{\dagger}E^{\dagger} = (ME)(R/M) = P`, self-adjoint in :math:`G_V`, an
*orthogonal* projector, not merely an oblique one (`[M]` 2026-08-24 on
nodal axes, self-adjointness bounded by :math:`4.0\times10^{-14}`
relative over 200 draws, again a cancellation-limited scalar identity,
see :ref:`spaces-collapse-pair-evidence`). That is the precise sense in
which "the isotropic part of :math:`\psi`" is a well-defined object
rather than a convention.

**The mass is summed correctly rounded.** The divisor is
:math:`\langle m, u\rangle`, computed as ``math.fsum(m * u)`` over the
flattened axis (ruling 38): the correctly rounded sum of the products
:math:`m_n u_n`. On a nodal axis each product is :math:`w_n` exactly, so
the divisor is the correctly rounded :math:`\Sigma w`, a named quantity
with a platform-free value; `[M]` ``array_equal`` to ``math.fsum(w)`` on
120 of 120 shipped rules (gate G5-mass). Every other spelling of the sum
rounds differently on some rule, and the spelling the pair used before
this ruling was the least accurate of them
(:ref:`spaces-collapse-pair-evidence`, the divisor table). On a moment
head the products :math:`m_n u_n` are themselves rounded, so the divisor
is :math:`\Sigma w` to a few ULP, not exactly.

**And** :math:`R\circ E` **is not bit-exact.** :math:`R E \varphi =
\sum_n m_n\,(u_n\varphi/M)` re-associates a sum of :math:`N_k` terms, so
it reproduces :math:`\varphi` to the reduction depth and no better:
`[M]` 2026-10-19 at ``7baf444c``, at most :math:`N_k/3` ULP on each of the 120 shipped
rules (the largest count 67 ULP on ``lebedev(41)``, :math:`N_k = 590`),
and bit-exact on all 20 draws on only 2 of the 120 rules
(:ref:`spaces-collapse-pair-evidence`). The gate's tolerance is therefore
``nulp = max(4, N_k)`` (G4), and a consumer that needs :math:`R \circ E =
\mathrm{id}` (the DSA low-order map) asserts it at :math:`N_k\varepsilon`
relative.

.. warning::

   **An axis whose measure has zero mass has NO section, and the
   retraction over it is still legal.** The asymmetry is structural, not
   defensive: :math:`R` is a contraction and needs no division, while
   :math:`E` divides by :math:`\langle m, u\rangle`, and at zero mass
   (a signed measure summing to zero) no right inverse of the form
   :math:`R^{\dagger}(RR^{\dagger})^{-1}` exists. The mint therefore
   leaves that arm unminted, and :meth:`AxisSectionOperator.of
   <orpheus.numerics.axis_marginal.AxisSectionOperator.of>` refuses at
   access with a ``ValueError`` naming the cause (*"zero total weight"*);
   the same refusal covers a slot whose constant is inside :math:`K`, and an
   orthogonal head's slot that lacks the constant's mode
   (:ref:`spaces-axis-unit-chart-zero-mass`).
   Signed diagonal forms are deliberately legal on
   :class:`~orpheus.numerics.axis.Axis` (a :math:`\sigma`-folded
   quadrature can carry them, and three shipped Lebedev rules do), so
   this is a reachable state and not a theoretical one.

.. note::

   **This is where the doctrine's "up to a scalar" gets its value.**
   The retract rule said :math:`\iota = \pi^{H}` *up to a scalar* and
   left the scalar unnamed, which is exactly the gap the classical
   :math:`4\pi` bookkeeping errors live in. Here the scalar is the mass
   :math:`\langle m, u\rangle`, the integral of the constant function,
   and the arrows carry different **types**, so a call site that reaches
   for ``R.H`` where it wanted ``E`` does not silently rescale a source
   by :math:`4\pi`; it holds an object of the wrong class. `[M]` the
   gate asserts precisely that ``R.H`` is *not* an
   :class:`~orpheus.numerics.axis_marginal.AxisSectionOperator`, and that
   it *is* an :class:`~orpheus.numerics.axis_marginal.AxisPullbackOperator`.


.. _spaces-collapse-pair-pullback:

The third arrow: the adjoint is minted as the pullback
------------------------------------------------------

``R.H`` returns :class:`~orpheus.numerics.axis_marginal.AxisPullbackOperator`,
minted from the same induced data as :math:`R` and :math:`E` (the bound
spaces, the ndarray dims of the axis, the unit). Its ``apply`` is
:math:`u\otimes\varphi` (on a nodal axis the plain broadcast) and its
``apply_transpose`` the pairing with :math:`u` over the axis;
``R.H.H is R``. The identity :eq:`spaces-collapse-adjoint-is-pullback` is
the implementation, not a property the generic adjoint happens to have.

**The derivation, with the step each hypothesis enters.** Write the full
space as :math:`V = V_k\otimes V'`, a field as its slices
:math:`\psi = (\psi_n)_n` with :math:`\psi_n \in V'`, the retraction as
:math:`R\psi = \sum_n m_n\psi_n` with :math:`m = G_k u`, and let the full
metric be the **product**

.. math::

   G_V \;=\; G_k\otimes G_{V'} ,

the *product condition*. For every :math:`\psi\in V` and
:math:`\varphi\in V'`,

.. math::

   \langle R\psi,\varphi\rangle_{V'}
   &= \Bigl(\sum_n m_n\,\psi_n\Bigr)^{\!\mathsf T} G_{V'}\,\varphi
      \qquad \text{(the definition of } R\text{)} \\
   &= \sum_{n,n'} \psi_n^{\mathsf T}\,\bigl((G_k)_{nn'}\,u_{n'}\,G_{V'}\bigr)\,\varphi
      \qquad \text{(}m_n = \textstyle\sum_{n'} (G_k)_{nn'}u_{n'}\text{; linearity)} \\
   &= \psi^{\mathsf T}\,\bigl(G_k\otimes G_{V'}\bigr)
      \,(u\otimes\varphi)
      \qquad \text{(the double sum in block form)} \\
   &= \langle \psi,\ \pi^{*}\varphi\rangle_V
      \qquad \text{(the product condition; } \pi^{*}\varphi = u\otimes\varphi\text{)} .

The Hilbert adjoint is *defined* by
:math:`\langle R\psi,\varphi\rangle_{V'} = \langle\psi,
R^{\dagger}\varphi\rangle_V` for every :math:`\psi`, and the computation
above *exhibits* a vector with that property, :math:`u\otimes\varphi`.
Nothing in it inverts a metric: the covector :math:`m` was built as
:math:`G_k u`, so the :math:`G_k` the full metric carries is already the
one :math:`R` contracted with. The generic metric sandwich
:math:`\sharp_V\circ R^{\mathsf T}\circ\flat_{V'}` reaches the same
vector only by applying :math:`G_V^{+}` to :math:`m\otimes G_{V'}\varphi`,
which returns :math:`(G_k^{+}G_k u)\otimes\varphi`, equal to
:math:`u\otimes\varphi` exactly when :math:`u\in\operatorname{range}(G_k)`.
The adjoint is unique when :math:`G_V` is invertible, which under the
product condition means :math:`G_k` and :math:`G_{V'}` invertible (on a
nodal axis, every weight :math:`w_n\neq 0`); then
:math:`R^{\dagger} = \pi^{*}` exactly, with no metric in the result.

Each hypothesis has a failure, and each failure is a different object:

- **The full metric is not a product.** Then the third step fails, and
  no closed form exists. The space layer cannot spell this state on a
  tensor space: :meth:`TensorSpace.of_axes
  <orpheus.numerics.space.TensorSpace.of_axes>` takes factors and the metric
  is the Kronecker product of their forms, each on its own index block
  (:ref:`spaces-tensor-of-factors`), so a form on the whole shape has no door. `[M]`
  2026-10-19, the S1 specification's census: on 112 (space, axis) pairs
  of 39 multi-axis spaces (the angular bulk, angular trial, bulk and
  moment spaces of six S\ :sub:`N` problems, seven heads ⊗ cells, two
  synthetic spaces), :math:`\lVert G - G_k\otimes G_{\rm rest}\rVert /
  \lVert G\rVert` is 0 on 110 and :math:`6.0\times10^{-17}` on the other
  2; gate G3 built a full-shape ``DenseMetric`` on an axis-built space
  and required the refusal (*"DERIVED from its axes"*), the refusal the factor's own door replaced. The non-product
  spaces of the tree (``DirectSumSpace``, bulk ⊕ trace, and the coupled
  system's space) are axes-less, and the by-label resolver refuses them
  (*"not axis-built"*).
- **The marginal metric is not the full metric with the block
  removed.** The marginal is :meth:`TensorSpace.without_axis
  <orpheus.numerics.space.TensorSpace.without_axis>`, a call of :meth:`TensorSpace.sub
  <orpheus.numerics.space.TensorSpace.sub>` that keeps every
  other factor's form, variance and subquotient (its inverse is
  :meth:`TensorSpace.with_axis
  <orpheus.numerics.space.TensorSpace.with_axis>`, the product widened
  by one axis, which the moment-tail composer
  :meth:`BulkField.compose_spatial_moments
  <orpheus.transport.fields._bases.BulkField.compose_spatial_moments>`
  uses); both keep each factor as it is, so no form is re-stated. A marginal
  rebuilt from the other axes alone would have to re-state their variances
  and subquotients by hand, and a wrong one would make :math:`G_{V'}` wrong
  whatever the adjoint is.
- **The axis block is singular.** A zero weight, or a frame-dressed head
  of deficient rank (``folded_product(4, 4)`` at :math:`L = 2` has a
  form of rank 5 on 15 slots), makes :math:`G_V` singular. The adjoint
  is then not unique: the pullback and the sandwich are two adjoints
  that both satisfy reciprocity, and they differ by a vector in
  :math:`\ker G_k\otimes V'`. On a moment head they agree, because its
  unit :math:`B e_0` lies in :math:`\operatorname{range}(B) =
  \operatorname{range}(B^{+})`. Reciprocity is blind to a write into the
  kernel, so the reciprocity rows cannot tell two adjoints apart there;
  what pins the agreement on the moment heads is G3's sandwich row, which
  compares the closed form with ``AdjointOperator(R)`` directly on the 19
  modal rows, the singular heads among them.

The closed form is therefore the Hilbert adjoint of every retraction the
mint can produce, and ``.H`` carries no guard.

A **form on the collapsed axis's own block is** :math:`G_k`. A dense form
positioned on a measure-less axis (the one form an axis measure cannot
carry) is the metric of that block, and the covector is computed with it,
:math:`m = G_k u`. Gate G3 carries such spaces (the S6 fixture ``D2``,
and the dense frame-dressed heads, rank 5 of 15, 8 of 45 and 23 of 45)
in its reciprocity population.

**Why the closed form, and not the sandwich.** Where every weight is
non-zero the two are one operator in exact arithmetic, so the choice is
a ruling about which spelling is the law, and three measurements decide
it (`[M]` 2026-10-02, on nodal axes, before the unit existed; on a
nodal axis :math:`u = \mathbf 1`, and gate G5 pins the arrows of today
``array_equal`` to the ones measured).

#. *Re-association.* On a diagonal metric the sandwich computes
   :math:`(w\,G\,\varphi)/(w\,G)` element by element, which rounds away
   from :math:`\varphi`: ``np.array_equal`` with the broadcast failed on
   **1 178 of 1 200** draws over six spaces (worst 3 ULP, on the
   linear-discontinuous trial space), and on 297 of 300 random
   S\ :sub:`N` detectors (two slab fixtures × Gauss–Legendre 5, 8, 16 ×
   50 draws; worst relative difference :math:`2.6\times10^{-16}`). Over
   a census of 1 891 suite mints the two agreed bit for bit on 46.
#. *A dense form.* The sandwich's :math:`\sharp` applies a dense form's
   pseudo-inverse, whose rounding is :math:`\kappa(G)\,\varepsilon`
   relative to the result (:math:`\kappa` the form's condition number):
   worst :math:`2.3\,\kappa\varepsilon` on ``D1`` (:math:`\kappa = 2.18`)
   and :math:`0.8\,\kappa\varepsilon` on ``D3`` (:math:`\kappa = 5.27`)
   over 200 draws each; gate S6.4 bounds it at
   :math:`8\,\kappa\varepsilon`. The pullback reads no metric and has no
   such term.
#. *A degenerate measure.* On a three-node axis with weights
   :math:`(0.5, 0, 1)` beside a weighted spatial axis, the pullback and
   the sandwich differ by 0.64 (maximum absolute, one draw) while both
   satisfy reciprocity (residuals 0.0 and :math:`1.1\times10^{-16}`):
   the adjoint is not unique there, and the closed form is the one the
   adjunction names.

The ruling (the orchestrator, 2026-10-02, design (B) of the step-6
specification, ``.claude/plans/reference_p1_spec.md`` §1.6): the
retraction gets its closed-form adjoint, because :math:`\pi^{*}` is the
operator algebra's own law for the adjoint of fibre integration under a
product measure, the :math:`(\pi_*, \pi^*)` adjunction, and a sandwich
that rounds differently from that law is the rounding of a
re-association, not a principled choice. Rejected, design (A): re-spell
the S\ :sub:`N` detector lift (below) as the sandwich and accept the ULP
change. The sandwich keeps a job, as the independent witness of the
closed form (gate S6.4).

.. dropdown:: First got wrong: the adjoint was the sandwich, and the mint dropped kept forms
   :color: muted

   Until step 6 of the first phase of the reference-solution campaign
   (#405, 2026-10-02) the pair was two operators, and ``R.H`` returned
   ``AdjointOperator`` wrapped around :math:`R`, the sandwich. The
   identity said that the sandwich *is* the plain broadcast; nothing in
   the tree computed the broadcast as the adjoint. The retraction's
   docstring had read ``R† = π*, the plain broadcast, [M]
   np.array_equal`` since 2026-08-24, and it was false: the
   "measurement" was of a different expression. The test-architect found
   it while asking whether the S\ :sub:`N` adjoint's hand-written
   broadcast was already ``R.H``; it was not, by up to 3 ULP.

   The same step found that the mint built the marginal as
   ``FunctionSpace.of_axes(*other_axes)``, dropping every positioned form
   of a kept axis. `[M]` 2026-10-02, the test-architect's mint census (a
   pytest plugin wrapping the mint while ``tests/gates/numerics``,
   ``transport``, ``sn``, ``diffusion`` and ``homogeneous`` ran: 9 113
   passed, 4 skipped, 45 xfailed; artefacts under
   ``scratch/reference_architecture/p1step6/ta/``): 1 891 mints, the
   product condition held on 1 891 of 1 891, and 0 of 1 891 full spaces
   carried a positioned form, so no shipped result was wrong through it.
   The hand-built witnesses ``D1`` (a dense form on a kept, measure-less
   axis) and ``D3`` (the composition route ``(angular ⊗ spatial) * dense
   head``) failed the product condition by 0.80 and 0.79 relative, and
   the broadcast violated reciprocity on them by 4.05 and 3.67. Step 6
   added ``without_axis`` and ``with_axis``.

   Step 6 also **refused** ``D2``, a dense form on the collapsed axis
   itself, as "two measures on one block": the retraction then
   contracted with the axis's weights while the space's metric on that
   block was the form. That refusal retired with the unit (S1,
   2026-10-19): the covector is :math:`m = G_k u`, so a form on the
   block is the measure the retraction integrates with, and ``D2`` is a
   member of the reciprocity population.

**One object, minted once.** The pullback is constructed inside the
retraction's own constructor, so the two refer to each other and
``R.H.H is R``. That satisfies the two-inductions clause
(:ref:`spaces-collapse-pair-frame`): :math:`R` is constructed only at
the mint, so all three arrows come from one mint. A second
``AxisPullbackOperator(R)`` is refused with a ``TypeError`` (*"minted by
its retraction, once"*), so the involution holds for every pullback
that can exist, not only for the one ``R.H`` returns.

.. list-table:: The three arrows of one axis marginal, three types
   :header-rows: 1
   :widths: 18 30 22 30

   * - Arrow
     - Type
     - What ``apply`` does
     - Law, with its measured rounding
   * - :math:`R = \pi_*`
     - :class:`~orpheus.numerics.axis_marginal.AxisRetractionOperator`
     - the pairing with :math:`m` (:math:`= G_k u` in the unit's chart) over the axis
     - :math:`R\,R^{\dagger} = \langle m, u\rangle\,\mathrm{id}`
   * - :math:`E`
     - :class:`~orpheus.numerics.axis_marginal.AxisSectionOperator`
     - divide by :math:`\langle m, u\rangle`, then place along :math:`u`
     - :math:`R\circ E = \mathrm{id}` to at most :math:`N_k/3` ULP
       (`[M]` 2026-10-19, 120 shipped rules × 20 draws)
   * - :math:`R^{\dagger} = \pi^{*}`
     - :class:`~orpheus.numerics.axis_marginal.AxisPullbackOperator`
     - :math:`u\otimes\varphi`
     - ``np.array_equal`` to the broadcast on nodal axes (`[M]`
       2026-10-02, 1 600 of 1 600 draws over eight spaces, gate S6.1);
       :math:`R^{\dagger} = \langle m, u\rangle\,E` to at most 1 ULP
       there (the cylinder; 0 ULP on the 7 spaces whose
       :math:`\Sigma w = 2`)

The population of the last column is the one gate S6.1 had when it was
measured: the synthetic
three-axis product, the S\ :sub:`N` bulk spaces of a three-interval
non-uniform slab at Gauss–Legendre 5, 8 and 16, that slab's
linear-discontinuous trial space, a two-interval cylinder's bulk space
at ``folded_product(4, 8)``, and ``D1`` and ``D3``; draws
``standard_normal`` scaled by :math:`10^{k}`, :math:`k\in[-6, 6]`, seed
11. Since S1 the gate's population also carries ``D2``, a dense form on
the collapsed axis, nine spaces in all. Gate G5 pins the same three arrows ``array_equal`` against the hand
einsum, the broadcast and ``broadcast(φ / E.mass)`` on 16 nodal
spaces.

**Three arrows, three types, and ERR-051.** The section and the adjoint
differ by exactly the mass, so a single undiscriminated verb ("lift",
"embed", "broadcast") would have had to choose one convention, and a
call site re-pointed from one use to the other would have rescaled a
quantity by the mass in silence. That is the failure class of ERR-051,
where an idempotency check asserted the wrong one of two identities a
factor :math:`4\pi` apart. Each arrow is its own type, so a call site
holds the object its use needs or an object of the wrong class; gate
``test_the_two_arrows_are_different_types`` asserts that ``R.H`` is an
``AxisPullbackOperator`` and not an ``AxisSectionOperator``.

.. _spaces-collapse-pair-two-lifts:

The two lifts of an angle-integrated quantity
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

On the angular axis the two arrows into the full space are the two
ways an angle-integrated quantity enters phase space, and the quantity's
**role** picks the arrow (the user's ruling of 2026-10-02, recorded in
``.claude/plans/reference_cache.md``, "P1 step 6 opened"):

- **A source rate** :math:`Q(\vec r, g)` enters the right-hand side
  through the section, :math:`q = E\,Q`, so that the rate is kept:
  :math:`R\,q = Q`. Every bulk isotropic source in S\ :sub:`N` already
  does this
  (:meth:`AngularSourceSink.from_isotropic
  <orpheus.transport.fields.angular_source_sink.AngularSourceSink.from_isotropic>`
  is :math:`E`'s ``apply``).
- **A detector response** :math:`\Sigma_d(\vec r, g)` is the functional
  :math:`\psi \mapsto \langle\Sigma_d, R\psi\rangle_{V'}`, the reaction
  rate the detector reads from the scalar flux. Its Riesz representative
  in :math:`V` is :math:`R^{\dagger}\Sigma_d = \pi^{*}\Sigma_d`, by the
  derivation above: the detector enters phase space through the
  adjoint, with no division by anything.

The two lifts differ by :math:`R\circ R^{\dagger} = \Sigma w`, the mass
of the measure the angular axis carries, and that mass is **never
typed**: it is :math:`4\pi` for a rule on the whole sphere
(``folded_product``, ``product``, ``level_symmetric``, ``lebedev``) and
2 for a one-dimensional Gauss–Legendre rule, whose ordinates are points
of the orbit space of :math:`\mu` alone, the sphere quotiented by the
rotations and reflections about the polar axis
(:ref:`manifold-orbit-space`). A hand-written :math:`1/4\pi` is
therefore wrong on the slab and the sphere, where :math:`\Sigma w = 2`,
and a detector lifted by the source's arrow reads :math:`1/\Sigma w`
of its true response. The user's question that settled it (2026-10-02):
*"integrated over all directions is measure related, and divided by 4π
is also measure related … a defective operator"*. Both are the measure,
the operators already existed, and the convention became two typed
arrows.

The continuous counterpart, on :math:`S^2` with
:math:`\mathrm d\Omega = \mathrm d\mu\,\mathrm d\varphi`, is Branch 1's
:mod:`orpheus.derivations.common.angular_measure`, which derives the
mass :math:`4\pi` by integration and proves both lifts in SymPy
(:ref:`mesh-free-two-lifts-branch-1`).

**The first consumer: the S**\ :sub:`N` **adjoint entry.**
:func:`~orpheus.sn.solver.solve_sn_adjoint_fixed_source` lifted its
detector with a hand-written ``np.broadcast_to(sigma_d[None], …)``:
:math:`R^{\dagger}`'s content, but not :math:`R^{\dagger}`. Since step 6
it reads ``AxisRetractionOperator.of(problem.angular_bulk_space, "angular").H.apply(sigma_d)``
(:ref:`sn-adjoint-dual-lift`). The change was bit-exact: `[M]` the qa
review's capture before and after, 36 of 36 arrays ``np.array_equal``
(12 scalar adjoint fluxes and 24 angular-flux leaves; the
three-interval vacuum | reflective slab, 2 and 4 groups, diamond and
linear-discontinuous, Gauss–Legendre 6, 3 random sparse detectors
each; ``scratch/reference_architecture/p1step6/qa/p4_sn_bitexact.py``).
Bit-exactness is a consequence of the closed form: the sandwich
re-spelling would have moved 297 of 300 detectors by up to 3 ULP.

.. warning::

   **The adjoint has a second spelling still.** A composite operator that holds
   a retraction (a sum or a product with :math:`R` as a leaf) daggers through
   the generic sandwich, not through the leaf's pullback, so
   :math:`R^{\dagger}` has two spellings in the tree (#558). Neither is wrong
   in value; both are the concept spelled outside its type.

**The gates.** ``tests/gates/numerics/test_retraction_adjoint_is_the_pullback.py``
(``foundation``; the specification is
``.claude/plans/reference_p1_spec.md`` §1.6, rows S6.1 to S6.4):

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Row
     - What it pins, and the mutation that reddens it
   * - S6.1
     - ``R.H`` is an ``AxisPullbackOperator``, ``R.H.H is R``, the two
       spaces swap, and ``R.H.apply`` is ``np.array_equal`` to the
       broadcast, over nine spaces (the eight above and ``D2``) × 200
       draws. Red when ``.adjoint()`` returns the sandwich (8 of 8 in
       step 6's battery), and the involution
       leg red when the pullback's adjoint is a fresh retraction. A
       companion row asserts that a second pullback cannot be minted.
   * - S6.2
     - the product condition, with the weights read from the raw
       ``Axis`` objects and never from :math:`R`, and reciprocity at
       ``rtol=1e-13``. Red when the pullback is scaled by 2, and on
       ``D1`` and ``D3`` when the marginal drops the kept forms.
   * - S6.3
     - the marginal of ``D1`` carries ``D1``'s dense form. Red when the
       marginal drops the forms. Until S1 the row also required the mint
       to refuse ``D2``; that refusal retired with the unit, and ``D2``
       joined the S6.1, S6.2 and S6.4 population.
   * - S6.4
     - the X4 witness: the closed form against an explicitly built
       sandwich, ``nulp=4`` on a diagonal metric and
       :math:`8\,\kappa\varepsilon` on a dense form. Red when
       :math:`\pi^{*}` is replaced by :math:`E` or by
       :math:`R^{\mathsf T}`. Designed green, and said so in its
       docstring: :math:`\pi^{*} := \Sigma w\,E` is the same operator to
       0 or 1 ULP, so this row cannot tell them apart (S6.1 can).
   * - verbs
     - ``without_axis`` and ``with_axis`` keep every other axis's form,
       with ``of_axes`` over the same axes as the control that drops it.

At step 6 (2026-10-02) two rows of
``tests/gates/numerics/test_axis_marginal.py`` changed meaning
(``retirement-audit`` D.14 and D.15). The G6.3 pairing row is
**promoted**: it compared the sandwich, whose reciprocity is its own
definition, so it could not fail on any :math:`R`; it now compares the
closed form, which reciprocates only because the mint admits product
metrics. The G6.4 row's rounding sentence now describes the broadcast
against :math:`\Sigma w\,(\varphi/\Sigma w)`. Step 6's mutation battery
(``scratch/reference_architecture/p1step6/impl/mut_6a.py``, in process):
the sandwich as the adjoint reddened S6.1 on 8 of 8 spaces and the
two-arrows row; the pullback × 2 reddened S6.1, S6.2 and S6.4 on 8 of 8
each and the G6.3 and G6.4 rows; the refusal removed reddened S6.3; the
marginal dropping kept forms reddened S6.2 and S6.4 on ``D1`` and ``D3``
and S6.3's positive leg.


.. _spaces-collapse-pair-naming:

Why "retraction" and "section" — and why "embedding" was rejected
------------------------------------------------------------------

The names are canonical, and the reason is worth stating because the
first spelling shipped and was replaced within a day.

:math:`R\circ E = \mathrm{id}` makes :math:`(R, E)` a **split
epi/mono pair** in the categorical sense (Mac Lane, *Categories for the
Working Mathematician*, §I.5): a morphism with a right inverse is a
**split epimorphism** and the right inverse is called a **section**;
dually the left inverse of a split monomorphism is called a
**retraction**. The collapse doctrine's own prose already used "the
retract rule", so :math:`R` inherited the right word immediately.

The first implementation (S6.0) called the other arrow
``AxisEmbeddingOperator``. That name was retired the same day for two
independent reasons:

#. **It cannot discriminate the pair it exists to discriminate.** Any
   injective structure-preserving map is an embedding — and
   :math:`\pi^{*} = R^{\dagger}` is one too. So "embedding" names a
   property both arrows have, in a design whose entire purpose is to
   keep :math:`R^{\dagger}` and :math:`E` apart. The
   :math:`\Sigma w` weld the ERR-051 class is made of was hiding in
   the *name*.
#. **The object is defined relative to** :math:`R`. :math:`E` is not "a
   map into :math:`V` that happens to be injective"; it is *the* right
   inverse of a specific retraction — :math:`R\circ E = \mathrm{id}`
   IS its definition. The categorical name for that is **section**, and
   nothing weaker carries the relation.

"Embedding" survives in this corpus only as a generic adjective (the
doctrine's :math:`\iota`, the :math:`S^2` embedding of
:doc:`/theory/foundations/spherical_harmonics`). It is not the name of
an operator.

.. note::

   **The naming rule this instantiates** is the same one
   :ref:`the frame hierarchy <frame-discipline-as-a-type>` follows: *a
   reader of a type name knows its properties without reading the
   docstring.* ``AxisSectionOperator`` tells a reader that composing it
   after the retraction is the identity; ``AxisEmbeddingOperator`` told
   them only that it was injective, which is true of the wrong arrow
   too.


.. _spaces-collapse-pair-frame:

The marginal is induced — the axis carries the stage-2 datum
------------------------------------------------------------

The kernels above could be written by hand: an einsum and a broadcast,
six lines each. What keeps them from being a hand-written twin of the
frame machinery (:doc:`/theory/foundations/frame`) is where their two
retained numbers come from: the unit :math:`u` and the metric block
:math:`G_k`, which the axis and the space already carry, and nothing the
marginal chooses for itself.

The rule is the **stage-2 generator discipline** (user, 2026-08-24):

   A stage-2 generator induces structure on both the space and the
   operator, and the two inductions must be minted together, at one
   site. Frame: induces the harmonic head axis's metric (space side), mints
   Analysis/Synthesis (operator side) — consistency is the tightness
   gate. Scheme: induces the trace descriptor and basis kind (space
   side), mints the closure (operator side) — consistency is one
   closure serving both apply and solve, which is ERR-026's structural
   closing. Mesh and Quadrature are the degenerate cases (space side
   only). Forgetting = retaining the induced parts; accessors are
   provenance.

The unit is one of the induced parts, so it is minted where the axis is
minted, by whatever mints it (ruling 37 of the numerics-untangling plan):

- a **measure** mints a nodal axis, whose unit is all ones by the kind
  (the axis fills it in at construction);
- a **basis** spans a continuum head, and its layout carries the
  coefficients of :math:`1` in that basis, :math:`e_0` for the harmonic
  and Legendre layouts (the stored kind of a basis head is
  ``Modal(basis.layout.unit)``; :meth:`TensorSpace.of_basis <orpheus.numerics.space.TensorSpace.of_basis>`); a partition's cell
  layout is ``NODAL``, unit ones, and a mode basis declares its unit,
  zero for the loss-kernel gauge (rulings 86 and 87);
- a **frame**, when it dresses a head (``frame_faces._parseval_dressed``), writes
  the analysis of :math:`1` from its own data, :math:`u =
  \Phi^{\mathsf T} w`, as it writes the head's weights or its positioned
  form: the trial basis's ``analyze`` applied to the all-ones ordinate
  field with the frame's table and weights;
- the **LD scheme** writes :math:`e_0` when it mints the spatial-moment
  axis (``DiscretizationSchemeBase.moment_axis``).

The axis keeps the induced datum as content, and the object that minted
it is not kept.
The marginal reads the stored index set in one place only: a ``Coefficients`` axis
whose layout is a :class:`~orpheus.numerics.coefficient_layout.CellLayout`
is a partition's raw coefficient head, which is **measure-free**, so the
marginal over it refuses with a ``TypeError`` naming the frame that would
supply the fine measure (ruling 88: a cell carries volume only against
the measure a frame binds, :math:`4\pi r^2\Delta r` on a spherical shell,
the fine-group count on a coarse group). The frame-dressed head,
``Modal(masses)`` (ruling 83), integrates: `[M]` 2026-10-22, the raw head
on edges :math:`[0, 1, 3]` refuses and the dressed head maps the constant
function to :math:`3` (gate ``tests/gates/numerics/test_heads_on_the_axis.py``
H2d).

Three consequences, each visible in the code
(:mod:`orpheus.numerics.axis_marginal`):

**All three arrows at one site.** The private mint ``_mint`` constructs
the retraction (and, inside it, the pullback) and the section together
and returns them as one record, memoised per (space, label). There is no
path that produces one without the others, so they cannot disagree about
the axis, the dims or the marginal space: `[M]` the arrows share ONE
marginal-space instance (``R.codomain is E.domain``), gated.

**Forgetting means copying the induced parts out.** The operators retain
the bound spaces, the ndarray dims the axis occupies, the axis's shape,
one flat vector over the axis (the covector :math:`m` on the retraction,
the unit :math:`u` on the pullback and the section) and, on the section,
the scalar mass, and nothing else: no axis, no frame, no generator.

**Consistency is a gate, not an instance.** Nothing at runtime forces
the minted kernels to agree with any frame. On a nodal axis the
correspondence the corpus relies on is with the rank-one frame (below),
and the **tightness gate** supplies it by building that frame
independently in the test and pinning :math:`R` against its analysis
content, :math:`R^{\mathsf T}` against ``analyze_transpose``, and
:math:`E` against reconstruction composed with the inverse Gram, each
``np.array_equal``. The operator kernels are einsums over the covector
and the unit, and the frame path runs the basis's table einsums, so
these are two different float programs and the agreement is a
comparison of two implementations.

**The rank-one frame, as a mathematical fact.** On a nodal axis, the
single-region indicator basis covering the index set
:math:`\{0,\dots,n-1\}`, bound to the axis's measure in a Galerkin frame,
has one coefficient, a table of ones, and a :math:`1\times1` Gram
(:math:`G_{jk} = \sum_n w_n \phi_j(x_n)\phi_k(x_n)`) equal to the axis's
mass:

.. math::
   :label: spaces-collapse-rank-one-gram

   G \;=\; \bigl[\textstyle\sum_n w_n\bigr] \;=\; [\,\langle m, u\rangle\,],
   \qquad
   E \;=\; R_{\rm frame}\circ G^{-1},

.. (vv-status rationale) Structural: the rank-one instance of the
   Parseval theorem derived at frame-parseval-metric (the frame's
   codomain metric is the INVERSE discrete Gram), specialised to a
   single-region indicator basis on a nodal axis, where the Gram is 1x1
   and its entry is the mass. Not a solver claim, and no production code
   builds this frame: the marginal is built from the unit (u = 1, m = w
   on a nodal axis). The verifiable content is the tightness row of
   ``tests/gates/numerics/test_axis_marginal.py``
   (``TestFrameInduction``), which builds the literal frame in the test
   and pins the three arrows against its faces.
.. vv-status: spaces-collapse-rank-one-gram documented

so the section's divisor is the Parseval metric of
:ref:`frame-parseval-metric` at :math:`K = 1`, and "divide by
:math:`4\pi`" is the inverse Gram of a frame, not a convention this code
chose. The correspondence is exact in real arithmetic; in floating point
the frame's Gram entry is a three-operand einsum and the section's
divisor is the correctly rounded sum, which differ on 68 of 120 shipped
rules (:ref:`spaces-collapse-pair-evidence`), so the tightness row is
pinned on a fixture whose mass is exactly 2.0.

.. note::

   **A latent generalization, recorded and not built.** On a nodal axis
   the marginal is the pairing with :math:`m = w`, a uniform average
   against the axis's measure. A *profiled* collapse (the
   Petrov-Galerkin test side of a :math:`\chi`-class emission collapse,
   where an axis is averaged against a spectrum rather than uniformly)
   is the same construction with a different test weight. It is built
   when its consumer lands, not before; recording it here is what stops
   a future session minting a second, parallel mechanism for it.


.. _spaces-collapse-pair-clause-gate:

The clause gate: which axes admit, and why energy refuses
-----------------------------------------------------------

The mint refuses an axis the doctrine says must persist. This is the
one place in the tree where the collapse doctrine is **enforced** rather
than described, so it is worth reading the admission table against
:ref:`spaces-collapse-doctrine-standing` clause by clause. Every refusal
is raised at one site, the mint in :mod:`orpheus.numerics.axis_marginal`,
or in the space's by-label resolver it calls first.

.. list-table:: Admission at the mint
   :header-rows: 1
   :widths: 26 12 62

   * - Axis
     - Clause
     - Verdict, and why
   * - **angle** (an untyped ``NODAL`` ``Axis``)
     - 3
     - **ADMIT.** Whole-domain integration over a compact canonical
       orbit: the total is universal, nothing problem-specific survives
       on the axis, so the drop-form marginal is exactly right and the
       re-broadcast convention lives on the arrows :math:`E` /
       :math:`\pi^{*}`.
   * - a ``MODAL`` head (Legendre, harmonic, a frame-dressed moment head,
       the LD spatial-moment axis)
     - 3
     - **ADMIT.** The marginal is the integral of the represented
       function, :eq:`spaces-axis-marginal-integral`, through the axis's
       unit; on a moment head it is the integral over the ordinates the
       moments were analysed from.
   * - an axis whose block carries a positioned form (a dense form on a
       measure-less axis)
     - —
     - **ADMIT.** The form is :math:`G_k`, and the covector is
       :math:`m = G_k u` (where the slot is in the chart the unit is written
       in, as on a measure-less axis; the general law is
       :eq:`spaces-unit-chart-covector`).
   * - a typed :class:`~orpheus.numerics.axis.EnergyAxis`
     - 2
     - **REFUSE** (``TypeError``, *"condensation"*), with a pointer.
       Partition-integration of an :math:`L^1` class: the energy axis
       PERSISTS at its one-cell member, because
       :math:`\langle\bar\sigma,\varphi\rangle` consumes the partition. A
       drop-form marginal here would be a second mechanism for a
       collapse the tree already implements as **condensation**.
   * - an untyped generic axis, whatever its label
     - 3
     - **ADMIT.** The gate reads the axis's TYPE, never its label
       string.
   * - the only axis of a single-axis space
     - —
     - **REFUSE** (``ValueError``, *"bare scalar"*). Its marginal would
       be a bare scalar, which is not a
       :class:`~orpheus.numerics.space.FunctionSpace`. Contract with the
       space's inner product instead.
   * - a direct sum
     - —
     - **REFUSE** (``TypeError``, *"is a direct sum with no named factors of
       its own"*; `[M]` 2026-12-06, at the tip, on a sum of two diagonal tensor
       spaces). A sum has no ``axes`` and no named factors to marginalise over;
       the caller asks a summand (``space.summand('bulk')``). Until N07 this row
       was a space with ``axes is None`` (a hand-named leaf, or a product with an
       axes-less factor), refused *"not axis-built"* in the by-label resolver.
   * - a label naming zero or several axes
     - —
     - **REFUSE** (``ValueError``, *"names 0 axes"*, in the same
       resolver), naming the space's axis inventory.
   * - the **section** over an axis, or a slot, of zero mass (the constant
       inside its ``K`` included)
     - —
     - **REFUSE** at :meth:`AxisSectionOperator.of
       <orpheus.numerics.axis_marginal.AxisSectionOperator.of>`
       (``ValueError``, *"zero total weight"*); the retraction over the
       same axis is legal (:ref:`spaces-collapse-pair-two-arrows`).

The energy row is the load-bearing one, and it is the doctrine's
Version-1 refutation cashed out in code
(:ref:`spaces-collapse-version-1`). Energy is collapsed *by
integration*, so a compactness-flavoured reading puts it on the "drop"
side; the shipped one-group layout is :math:`(1, *\mathrm{spatial})`
and keeps its axis, because :math:`\bar\sigma` is defined only relative
to an interval and a weighting spectrum. The machinery that performs an
energy collapse correctly therefore already exists, it is
:meth:`EnergyGrid.overlap_to
<orpheus.data.energy_grid.EnergyGrid.overlap_to>` and the
Petrov-Galerkin condensation frames of
:ref:`sn-energy-condensation`, and the refusal message names it, so
a caller who reaches for the wrong tool is handed the right one rather
than a wrong answer. The energy clause is checked before the
single-axis clause, so a lone energy axis is refused toward
condensation and not as a bare scalar (gate G6, the wiring-order row).

The clause gate is not hypothetical on a shipped carrier. `[M]` 2026-10-19 at
``7baf444c``, on the :math:`S_N` fixture of :ref:`spaces-collapse-pair-evidence`
(a five-cell slab, ``gauss_legendre(4)``, 2 groups), whose
``angular_bulk_space`` axes are ``(Axis, EnergyAxis, Axis)``, and on its
moment space at :math:`L = 1`, whose head is a frame-dressed Legendre
head:

.. code-block:: text

   AxisRetractionOperator.of(sn.angular_bulk_space, "angular")  -> OK, codomain (2, 5)
   AxisRetractionOperator.of(sn.angular_bulk_space, "spatial")  -> OK, codomain (4, 2)
   AxisRetractionOperator.of(sn.angular_bulk_space, "energy")   -> TypeError: axis
       marginal: axis 'energy' is a typed EnergyAxis, which PERSISTS at its
       one-cell member (collapse doctrine clause 2 ...). The energy collapse is
       condensation: use EnergyGrid.overlap_to / the Petrov-Galerkin
       condensation frame, not a drop-form marginal.
   AxisRetractionOperator.of(sn.moment_space(1), "legendre")    -> OK, codomain (2, 5);
       the section's mass is 2.0

Three of the carrier's factors marginalise, the modal head among them;
the one the doctrine says must persist refuses, by TYPE, with the
successor named in the message.

.. warning::

   **The gate reads the TYPE, and today only energy has one.** A
   generic ``Axis(label="energy", ...)``, a synthetic test factor, is
   ADMITTED, and correctly so: refusing on the label string would be
   stringly-typed dispatch, and it would refuse a legitimate synthetic
   fixture that carries none of energy's physics. The consequence is
   that the clause gate is **structural for energy and permissive for
   everything else** until the typed spatial and quadrature axes land
   (CS2); at that point the verdict becomes axis-family polymorphism and
   each family answers for itself. Until then, do not read "the mint
   admitted it" as "the doctrine says it drops".


.. _spaces-collapse-pair-refuted:

What was tried, and what refuted it
------------------------------------

Each entry is a design the marginal does not have, with the structural
reason it does not.

**The hand-derived pair (S6.0, 2026-08-24), superseded within a day.**
The first implementation minted the two operators from the space with
hand-spelled kernels and a hand-chosen divisor (``weights.sum()``). It
was correct and it was a twin of the rank-one frame
(:eq:`spaces-collapse-rank-one-gram`), which is Cardinal Rule 2's stop
condition. The re-carve (S6.0b) kept the operator shells verbatim and
changed only where the two retained numbers came from: a single-region
indicator frame was built over the axis's index set at the mint, read
for its measure weights and its :math:`1\times1` Gram entry, and
discarded.

**The rank-one indicator frame as the mint (S6.0b), retired by the unit
(S1, 2026-10-19).** The frame read two numbers, the weights and their
sum, and the axis now supplies both directly, as the metric block and
the unit. Three reasons retired it. *(i)* It could not express a modal
marginal: built over the index set with the axis's weights, its analysis
contracts a modal axis's coefficients with its weights, which is not an
integral of the represented function, so the mint refused every
``MODAL`` axis ("the modal average is the coefficient at the average
slot; slice it"). With the unit the modal marginal is
:eq:`spaces-axis-marginal-integral`. *(ii)* It could not read a form on
the collapsed axis's block, so the mint refused that state as "two
measures on one block"; with :math:`m = G_k u` the form is the measure.
*(iii)* Its divisor, the Gram entry, a three-operand einsum, was the
least accurate spelling of the mass (up to 39 ULP off the correctly
rounded sum, :ref:`spaces-collapse-pair-evidence`). The stage-2
discipline survives the retirement, because the axis, the forgetful
image of its generator, now carries the induced datum
(:ref:`spaces-collapse-pair-frame`).

**The unit read through the generator basis, refuted before it was
built (2026-10-19).** A verb ``Basis.constant_coefficients()`` would have
returned :math:`e_0` per family; on a frame-dressed head the right unit
is :math:`B e_0`, and :math:`e_0` integrates to :math:`1/\Sigma w` of the
answer, or to no multiple of it (the dropdown in
:ref:`spaces-axis-unit`). The variance of a head's coordinates is decided
where the head is dressed, so the unit is minted there.

**Keeping the divisor's old bits, rejected (ruling 38).** Spelling the
mass as the retired frame's einsum would have kept every downstream
array bit for bit. It was rejected as an API spelling whose only purpose
is to reproduce a legacy reduction tree (``vv-principles``, bit-identity
versus principled equivalence): the correctly rounded mass is a named
quantity, its reference is platform-free, and the drift is the reduction
depth times the ULP. The moved pins were re-baselined in the S1 commit
(the section divisor on 68 of 120 shipped rules, up to 39 ULP on
``lebedev(29)``; one S\ :sub:`N` regression case,
``2d_2g_LS4_dd_8x4_het_si``, moved its :math:`k_{\rm eff}` by 1 ULP,
inside its :math:`10^{-11}` tolerance).

**An** ``Axis`` **→ measure accessor, refused (S6.0b).** The indicator
mint needed a :class:`~orpheus.numerics.measure.DiscreteMeasure` built
from the axis, and the obvious move was a public accessor on
:class:`~orpheus.numerics.axis.Axis` producing one. It was rejected under
the same ruling that governs the frame: *accessors are provenance*. An
accessor would have made a generator reachable from the axis forever,
and a pre-CS5 axis had dropped the nodes, so the only node set it could
synthesise was the index set (``nodes = arange(n)``): a synthetic
measure under a name readers would take for the generating one. The
mint built that measure with a local helper instead. Since S1 the mint
builds no measure at all; it reads the unit and the metric block. The
refusal stands, and the ``origin`` slot that followed it (retired at unit N12 of wave 1 of the ontology chart) did not overturn it, because the origin pointed **generator → axis** and
manufactured nothing: it recorded the real object at the one moment it
was in scope. The stored object that replaced it is that object itself, and manufactures nothing either (:ref:`spaces-generator-not-a-reverse-accessor`).

**Caching the marginal on the** ``Axis``, **refused.** The marginal is
not a function of the axis alone: its domain is the whole product and
its codomain the product minus that factor, so two spaces sharing an
axis have *different* marginals. The cache belongs to the space instance
(the private slot ``"_axis_marginal"``, one entry per axis label).

**Retaining the frame on the operators, refused (S6.0b).** Keeping the
indicator frame would have made consistency automatic instead of gated.
It retained a whole generator (basis, table, measure, two spaces) on
every collapse operator to secure a property a gate already secured, and
it re-opened the question of whether two operators built from *equal*
frames are the same operator. Since S1 no frame exists to retain.


.. _spaces-collapse-pair-evidence:

Numerical evidence
-------------------

`[M]` 2026-08-24, measured on the nodal pair of that day. On a nodal axis
:math:`u = \mathbf 1` and :math:`m = w`, and gate G5 pins the arrows of
today ``array_equal`` to the hand einsum and the broadcast those
measurements used, so the rows below describe today's arrows; the
divisor table and the unit table further down were measured on
2026-10-19 at ``7baf444c``. **The construction,
so the tables regenerate from this page.** The *synthetic* fixture is
the three-axis product ``angular(4, w=[0.3, 0.7, 0.5, 0.5]) ⊗
energy(2, counting) ⊗ spatial(5, V=[0.2, 0.3, 0.4, 0.7, 1.4])`` built
with :meth:`TensorSpace.of_axes
<orpheus.numerics.space.TensorSpace.of_axes>`; the weights are
non-uniform on purpose so that no cancellation flatters a law. The
:math:`S_N` fixture is the shipped carrier —
``SNProblem(Mesh1D(edges=[0, 0.2, 0.5, 0.9, 1.6, 3.0], cartesian, vacuum),
Quadrature.gauss_legendre(4), 2 groups)`` — and the operators come from
``AxisRetractionOperator.of(sn.angular_bulk_space, "angular")`` /
``AxisSectionOperator.of(sn.angular_bulk_space, "angular")``.
Inputs are ``numpy.random.default_rng(seed).standard_normal(shape)``.

Every entry below is a **bound over 200 independent draws**, not a
single reading: the residual of an exact-in-real-arithmetic identity is
a property of the numbers that happen to be involved, so one seed's
value is not reusable (:math:`\max_k \lVert a-b\rVert_\infty /
\lVert b\rVert_\infty` over ``default_rng(1000+k)``,
:math:`k = 0..199`).

.. list-table:: The square, measured (bound over 200 draws)
   :header-rows: 1
   :widths: 40 30 30

   * - Identity
     - synthetic 3-axis
     - :math:`S_N` carrier (GL4 slab)
   * - :math:`R\circ E = \mathrm{id}`
     - :math:`1.5\times10^{-16}`; ``array_equal`` on **123 of 200**
     - :math:`0.0` — ``array_equal`` on **200 of 200**
   * - :math:`P = E\circ R` idempotent
     - :math:`1.5\times10^{-16}`; ``array_equal`` on **130 of 200**
     - :math:`0.0` — ``array_equal`` on **200 of 200**
   * - :math:`R^{\dagger} = \pi^{*}` (the plain broadcast)
     - :math:`2.4\times10^{-16}`
     - :math:`2.3\times10^{-16}`
   * - :math:`R^{\dagger} = (\Sigma w)\,E`
     - :math:`2.4\times10^{-16}`
     - :math:`2.3\times10^{-16}`
   * - :math:`E^{\dagger} = R/\Sigma w`
     - :math:`3.6\times10^{-16}`
     - :math:`3.6\times10^{-16}`
   * - :math:`R\,R^{\dagger} = (\Sigma w)\,\mathrm{id}`
     - :math:`2.2\times10^{-16}`
     - :math:`2.2\times10^{-16}`
   * - the adjunction :math:`\langle R\psi,\varphi\rangle_{V'} = \langle\psi,\pi^{*}\varphi\rangle_V`
     - :math:`1.6\times10^{-13}`
     - :math:`3.7\times10^{-13}`
   * - :math:`P` self-adjoint in :math:`G_V`
     - :math:`4.0\times10^{-14}`
     - :math:`2.1\times10^{-14}`
   * - :math:`R \equiv` the shipped angular reduction
     - —
     - **bit-exact** (``np.array_equal``)
   * - :math:`E \equiv` the shipped isotropic-source kernel
     - —
     - **bit-exact** (``np.array_equal``)

⚠ The two **pairing** rows sit three orders above the others, and that
is arithmetic rather than a defect: an inner product of two random
fields can very nearly cancel, so the *relative* residual of a
scalar-valued identity is bounded by the conditioning of that
cancellation, not by the operators. Their gate row is written at
``rtol=1e-13`` for exactly this reason, and a *tighter* tolerance there
would be a latent false red (``vv-principles`` #16).

.. note::

   **Read the two** :math:`R^{\dagger}` **rows with their date.** They
   were measured on 2026-08-24, when ``R.H`` was the generic metric
   sandwich, so they record the sandwich's rounding. Since #405 P1 step 6
   (2026-10-02) ``R.H`` is the closed form
   :class:`~orpheus.numerics.axis_marginal.AxisPullbackOperator`: the row
   :math:`R^{\dagger} = \pi^{*}` is ``np.array_equal`` by construction
   (`[M]` 1 600 of 1 600 draws over eight spaces, gate S6.1), and
   :math:`R^{\dagger} = (\Sigma w)\,E` is at most 1 ULP
   (:ref:`spaces-collapse-pair-pullback`). The other rows are
   unchanged by that step, which touched neither :math:`R` nor :math:`E`.

.. warning::

   **Do not read "bit-exact" as a law — it is a property of the draw.**
   :math:`R\circ E = \mathrm{id}` is exact in real arithmetic and holds
   at the round-off floor in IEEE-754; whether the floor is *zero*
   depends on how :math:`\sum_n w_n(\varphi/\Sigma w)` happens to
   re-associate for the particular numbers involved. `[M]` on the
   synthetic fixture — the one the gate uses — ``np.array_equal``
   FAILS on **844 of 2000** seeds (worst relative deviation
   :math:`1.5\times10^{-16}`, i.e. about one ULP), and the idempotence
   row fails on **57 of 200**. The originally-shipped G6.1/G6.2 rows
   pinned ``array_equal`` on seeds that happened to land in the exact
   set — seed-fragile — and were re-pinned at ``nulp=1`` the same day
   this audit measured the fragility (their docstrings carry the
   sweep). On the shipped :math:`S_N` carrier the identity
   is bit-exact on 200 of 200 seeds — there :math:`\Sigma w = 2`
   exactly *and* the symmetric Gauss–Legendre weights re-associate
   cleanly — which is why the production-facing rows can be pinned at
   ``np.array_equal`` honestly. Two consequences worth carrying: a
   fixture whose weights are chosen "non-uniform so no cancellation
   flatters a law" buys angular discrimination at the cost of exact
   re-association, so the general tier there is
   ``assert_array_almost_equal_nulp(..., nulp=4)``; and a multi-dim
   axis is one ULP by construction, because a flattened 2-D measure
   sums more terms.

**The divisor is the correctly rounded mass, and every other spelling
rounds differently somewhere.** `[M]` 2026-10-19, re-run at
``7baf444c``
(``scratch/numerics_untangling/packages/S1_doc_probes/s1_numbers.py``, run
from outside the repository as ``PYTHONPATH=<repo> <repo>/.venv/bin/python
-O <probe>``), over the 120 shipped rules of
gate G5-mass: Gauss–Legendre 2 to 64, level-symmetric 2 to 16,
``product`` and ``folded_product`` over :math:`(2, 4, 6, 8)\times(4, 8,
12, 16)`, and 17 Lebedev orders from 3 to 41. Each spelling of
:math:`\Sigma w` is compared with ``math.fsum(w)``:

.. list-table:: Spellings of the mass against the correctly rounded sum (120 rules)
   :header-rows: 1
   :widths: 46 18 36

   * - spelling
     - rules where it differs
     - worst, in ULP of the sum
   * - ``einsum("n,nR,nS->RS", w, 1, 1)[0, 0]`` (the retired frame's
       :math:`1\times1` Gram entry, the divisor until S1)
     - 68
     - 39 (``lebedev(29)``)
   * - ``einsum("n,n->", w, 1)``
     - 41
     - 11 (``lebedev(27)``)
   * - ``w @ 1``
     - 21
     - 4 (``lebedev(35)``)
   * - ``w.sum()``
     - 29
     - 3 (``lebedev(25)``)
   * - ``AxisSectionOperator.of(V, "angular").mass``
     - 0
     - 0 (``array_equal`` on 120 of 120)

So no spelling but the correctly rounded one is the same number on every
rule, and the one the pair shipped with was the furthest from it. The
lesson for a gate: pin the divisor against ``math.fsum`` of the stored
weights, a platform-free reference, never against another reduction of
the same weights. On the rules the S\ :sub:`N` regression corpus uses,
the change of spelling moved the divisor on three: by 2 ULP on
``level_symmetric(4)``, 1 ULP on ``gauss_legendre(16)`` and 4 ULP on
``product(4, 8)`` (the S1 specification, §7; one regression case's
:math:`k_{\rm eff}` moved by 1 ULP).

**The unit on the frame-dressed heads.** `[M]` 2026-10-19 at ``7baf444c``
(``scratch/numerics_untangling/packages/S1_doc_probes/s1_heads.py``, the same invocation): each head is
``frame_faces.basis_space(frame_faces.angular_frame(quad, L))`` ⊗ a counting axis of
20 slots, :math:`\psi` is ``default_rng(7).standard_normal((N, 20))``,
the moments are the frame's own analysis :math:`\Phi^{\mathsf T}W\psi`,
and the reference is :math:`\sum_n w_n \psi_n`. The column "with
:math:`e_0`" is the marginal the refuted design would have computed,
:math:`(G_k e_0)^{\mathsf T}\varphi` divided by the reference, over the
20 columns.

.. list-table:: The unit :math:`u = B e_0` against :math:`e_0`, on moment heads
   :header-rows: 1
   :widths: 24 8 16 18 18 16

   * - rule, order
     - Gram
     - :math:`\max\lvert u - \Sigma w\,e_0\rvert`
     - :math:`\max\lvert R\varphi - \int\psi\rvert / \max\lvert\int\psi\rvert`
     - ratio with :math:`e_0`
     - mass :math:`-\ \Sigma w`
   * - ``gauss_legendre(8)``, :math:`L = 3`
     - diagonal
     - :math:`2.8\times10^{-17}`
     - :math:`2.1\times10^{-17}`
     - 0.5000
     - 0 ULP
   * - ``lebedev(7)``, :math:`L = 3`
     - diagonal
     - :math:`1.8\times10^{-15}`
     - :math:`8.7\times10^{-17}`
     - 0.0796
     - +1 ULP
   * - ``level_symmetric(4)``, :math:`L = 3`
     - dense
     - :math:`3.6\times10^{-15}`
     - :math:`5.6\times10^{-17}`
     - 0.0796
     - −2 ULP
   * - ``folded_product(4, 4)``, :math:`L = 2`
     - dense
     - :math:`6.7\times10^{-16}`
     - :math:`7.0\times10^{-17}`
     - 0.0796
     - 0 ULP
   * - ``folded_product(4, 4)``, :math:`L = 4`
     - dense
     - **3.67**
     - :math:`2.5\times10^{-16}`
     - :math:`-0.11` to :math:`0.18`
     - +1 ULP
   * - ``product(4, 8)``, :math:`L = 4`
     - dense
     - :math:`7.1\times10^{-15}`
     - :math:`7.7\times10^{-17}`
     - 0.0796
     - −4 ULP
   * - ``lebedev(13)``, :math:`L = 2, 4, 6` (8 negative weights)
     - diagonal
     - :math:`\le 2.9\times10^{-15}`
     - :math:`\le 2.0\times10^{-15}`
     - 0.0796
     - 0 ULP
   * - ``lebedev(25)``, :math:`L = 2, 4, 6` (6 negative weights)
     - diagonal
     - :math:`2.8\times10^{-14}`
     - :math:`\le 1.9\times10^{-15}`
     - 0.0796
     - −16 ULP
   * - ``lebedev(27)``, :math:`L = 2, 4, 6` (18 negative weights)
     - diagonal
     - :math:`5.7\times10^{-14}`
     - :math:`\le 2.4\times10^{-16}`
     - 0.0796
     - −32 ULP

Three readings. *(i)* With the unit the head mints, the marginal of the
moments is the ordinate integral at round-off on every row, the
signed-weight rules included. *(ii)* With :math:`e_0` it is
:math:`1/\Sigma w` of the integral (0.5 on the line, :math:`1/(4\pi) =
0.0796` on the sphere) wherever the rule integrates the head's live
harmonics exactly, and no multiple of it where it does not
(``folded_product(4, 4)`` at :math:`L = 4`, the row whose unit differs
from :math:`\Sigma w\,e_0` at O(1)). *(iii)* The mass on a moment head is
:math:`\Sigma w` to a few ULP, not exactly: the unit is the frame's
analysis of :math:`\mathbf 1`, an einsum, so :math:`u_0` already carries
that reduction's rounding (up to 32 ULP on ``lebedev(27)``); gate G2c
bounds the mass at :math:`8\varepsilon` relative on its five heads.

**The section is not bit-exact against the retraction.** `[M]` 2026-10-19 at
``7baf444c``, the 120 rules × 20 draws ``standard_normal(3)`` scaled by
:math:`10^{k}`, :math:`k\in[-6, 6]`, seed 7: the worst ULP of
:math:`R(E\varphi)` against :math:`\varphi` is at most :math:`N_k/3` on
every rule. The ratio is attained on ``lebedev(3)`` (2 ULP,
:math:`N_k = 6`), the largest count is 67 ULP on ``lebedev(41)``
(:math:`N_k = 590`), and 2 of the 120 rules are bit-exact on all 20
draws. The bound grows
with the reduction depth :math:`N_k`, which is why gate G4 is written at
``nulp = max(4, N_k)`` and not as ``array_equal``.

**The section is the harmonic frame's isotropic column — at the
measure level.** A natural question is whether the angular marginal
duplicates the spherical-harmonic frame's :math:`\ell = 0` channel.
`[M]` 2026-10-18 (``scratch/metric_docstring/probe_iso_column.py``, run
as ``PYTHONPATH=. .venv/bin/python -O <probe>``): on the :math:`S_N`
carrier above, on its spherical twin (the same edges and the same
``gauss_legendre(4)``), and on the slab carrier with dense-Gram
sphere rules, build
``HarmonicFrame.from_galerkin(frame_faces.angular_frame(sn.quad, L))``, feed a moment
field that is zero except at the :math:`(0,0)` slot, and compare both
faces with :math:`E\varphi`, :math:`E` the angular section
``AxisSectionOperator.of(sn.angular_bulk_space, "angular")``. Each entry is the worst
relative deviation over 20 draws ``default_rng(1000+k)``; "row-0
coupling" is :math:`\max_{j>0}|G_{0j}|/G_{00}`. ``SNProblem`` on the
spherical mesh refuses the 3-D rules (``ValueError``: an ordinate's
``tau_raw`` lies outside :math:`[0, 1]`), so the dense rows run on the
slab mesh; the frame reads only
``sn.quad``, so the mesh does not enter.

.. list-table:: The isotropic column against the section
   :header-rows: 1
   :widths: 24 14 14 24 24

   * - frame
     - Gram verdict, max off-diagonal
     - row-0 coupling
     - :math:`\text{face}^{\dagger}(e_0\varphi)` vs :math:`E\varphi`
     - :math:`\text{reconstruction}(e_0\varphi)/W` vs :math:`E\varphi`
   * - slab ``gauss_legendre(4)``, :math:`L=1`
     - DIAGONAL, :math:`1.4\times10^{-17}`
     - :math:`6.8\times10^{-18}`
     - :math:`2.1\times10^{-16}`
     - **0.0** (``array_equal`` 20 of 20)
   * - slab ``gauss_legendre(4)``, :math:`L=2`
     - DIAGONAL, :math:`5.6\times10^{-17}`
     - :math:`2.3\times10^{-17}`
     - :math:`2.1\times10^{-16}`
     - **0.0** (20 of 20)
   * - sphere ``gauss_legendre(4)``, :math:`L=1`
     - DIAGONAL, :math:`1.4\times10^{-17}`
     - :math:`6.8\times10^{-18}`
     - :math:`2.2\times10^{-16}`
     - **0.0** (20 of 20)
   * - sphere ``gauss_legendre(4)``, :math:`L=2`
     - DIAGONAL, :math:`5.6\times10^{-17}`
     - :math:`2.3\times10^{-17}`
     - :math:`2.2\times10^{-16}`
     - **0.0** (20 of 20)
   * - ``product(4, 4)``, :math:`L=2`
     - DENSE, :math:`1.088`
     - :math:`2.2\times10^{-17}`
     - :math:`1.7\times10^{-16}`
     - **0.0** (20 of 20)
   * - ``folded_product(4, 4)``, :math:`L=2`
     - DENSE, :math:`1.088`
     - :math:`5.3\times10^{-17}`
     - :math:`3.5\times10^{-16}`
     - **0.0** (20 of 20)
   * - ``folded_product(2, 4)``, :math:`L=3`
     - DENSE, :math:`2.793`
     - :math:`1.1\times10^{-16}`
     - :math:`2.1\times10^{-16}`
     - **0.0** (20 of 20)
   * - ``level_symmetric(4)``, :math:`L=3`
     - DENSE, :math:`0.193`
     - :math:`1.2\times10^{-16}`
     - :math:`9.0\times10^{-16}`
     - :math:`4.2\times10^{-16}` (0 of 20)
   * - ``product(4, 8)``, :math:`L=4`
     - DENSE, :math:`1.112`
     - :math:`4.7\times10^{-17}`
     - :math:`5.3\times10^{-16}`
     - :math:`6.0\times10^{-16}` (0 of 20)
   * - ``folded_product(4, 4)``, :math:`L=4`
     - DENSE, :math:`3.665`
     - :math:`0.292`
     - :math:`0.356`
     - **0.0** (20 of 20)

Two readings, and the second is the one to carry:

#. The **adjoint** correspondence — the section is the isotropic column
   of the harmonic frame's *physical* adjoint — holds exactly when the
   constant mode :math:`e_0` is an eigenvector of the discrete Gram, that
   is, when the rule integrates every other live basis function to zero
   (row-0 coupling zero). `[R]` Then :math:`G^{+}e_0 = e_0/G_{00}`, and
   the adjoint face, which synthesizes from :math:`G^{+}` applied to the
   moments, returns the constant :math:`\varphi\,Y_{00}/G_{00} =
   \varphi/W`. A DIAGONAL Gram satisfies this, but a DENSE Gram does too
   whenever only the higher modes couple: `[M]` 5 of the 6 dense rows
   above read round-off, and the one that breaks,
   ``folded_product(4, 4)`` at :math:`L=4`, is the one whose rule
   integrates a non-constant mirror-even harmonic to a nonzero value
   (row-0 coupling :math:`0.292`, deviation :math:`0.356`). ⚠ The
   discriminator is that one row of the Gram, not the geometry and not
   the Gram's diagonality: the slab and sphere rows read alike because
   the frame is built from ``sn.quad`` and knows nothing about the
   spatial coordinate system.
#. The **measure-level** correspondence —
   :math:`E = \text{reconstruction}(e_0\,\cdot)/W` — never touches a
   metric, so it holds in *every* configuration, the broken dense row
   included. It is bit-exact (``array_equal`` 20 of 20) on 8 of the 10
   rows and two to three ULP off on the other two
   (``level_symmetric(4)`` and ``product(4, 8)``). That is
   the honest statement of the relationship, and it is also the reason
   the angular marginal is built from the nodal axis's own unit and
   measure rather than lifted out of the harmonic frame: the marginal
   rides the measure, and it must keep working where the harmonic
   frame's adjoint column does not match. (The table was measured on
   2026-10-18, when the section's divisor was the rank-one frame's Gram
   entry; on ``gauss_legendre(4)`` every spelling of the mass is 2.0, and
   on the dense rows the divisor has since moved by at most a few ULP to
   the correctly rounded sum.)

Until the ERR-080 repair (#429, 2026-09-02) this table measured a 1-D
rule bound to the full spherical harmonics on a fabricated azimuth:
`[M]` 2026-08-24, the :math:`L=2` rows read a Gram off-diagonal of
:math:`1.155` and an adjoint deviation of :math:`16.17` on slab and
sphere alike (``gauss_legendre(8)`` read the same), and the reading
drawn from them, that the adjoint correspondence needs a DIAGONAL Gram,
was the sufficient condition taken for the exact one.

.. _spaces-collapse-pair-gates:

Verification — cite the gate, never copy its numbers
------------------------------------------------------

Three files, ``foundation``-tagged throughout. Each row's docstring names
the mutation that reddens it. The software invariants of the
construction carry no ``verifies(...)``; the modal marginal,
:eq:`spaces-axis-marginal-integral`, is an equation claim, and the
integration family G2 is its gate.

``tests/gates/numerics/test_axis_marginal_lift.py`` holds the six
families of the S1 specification
(``scratch/numerics_untangling/packages/S1_gate_spec.md``) and the rows
the S1 review added, 314 rows,
over a registry built from production factories (nodal axes of six
S\ :sub:`N` problems, the twelve production moment spaces, five
frame-dressed heads ⊗ energy ⊗ spatial, two continuum heads ⊗ cells, the
dense-form spaces ``D1``–``D3``, and synthetic, zero-weight and
zero-mass axes):

.. list-table::
   :header-rows: 1
   :widths: 22 10 68

   * - Family
     - Rows
     - What it pins, and what it cannot see
   * - G1, the unit is the constant
     - 37
     - nodal units are ones (``array_equal``); a coefficient head's unit
       is :math:`e_0` and the function it represents, evaluated in the
       test with numpy and scipy, is 1; a moment head's unit equals the
       moments of 1 computed in the test with an independent evaluation
       of the basis and ``math.fsum``, and represents 1 at the nodes; the
       LD spatial-moment axis's unit is :math:`e_0` and its marginal is
       slot 0, the cell average, read from the array directly.
   * - G2, integration
     - 33
     - the modal marginal :eq:`spaces-axis-marginal-integral`: on
       coefficient heads against a :math:`40\times80` product rule on the
       sphere built in the test; on the twelve production moment spaces
       the commuting square :math:`R_{\rm head}(\Phi^{\mathsf T}W\psi) =
       R_{\rm angular}(\psi)`; and the mass of a modal head, :math:`4\pi`
       or :math:`\Sigma w`. With G1, the only family that sees a wrong
       unit.
   * - G3, reciprocity
     - 58
     - the product condition from the raw axes and forms, then
       :math:`\langle R\psi,\varphi\rangle = \langle\psi,
       \pi^{*}\varphi\rangle`, over 38 (space, axis) rows, modal heads
       with dense forms included; the closed form against the generic
       sandwich ``AdjointOperator(R)`` on the 19 modal rows (to
       :math:`64\varepsilon` of the largest entry), the X4 witness that
       on a singular head the two adjoints still agree because
       :math:`u = B e_0 \in \operatorname{range}(G^{+})`; and the refusal
       of a non-product metric on an axis-built space. ⛔ Blind to the
       unit by construction: the algebra is self-consistent for every
       nonzero :math:`u`.
   * - G4, the section laws
     - 38
     - :math:`R\circ E = \mathrm{id}` at ``nulp = max(4, N_k)`` and
       :math:`E\circ R` idempotent. ⛔ Blind to the unit and the metric,
       because the divisor is built from the same :math:`m`.
   * - G5, the nodal pair and the mass
     - 136
     - on 16 nodal spaces, :math:`R`, :math:`\pi^{*}` and :math:`E`
       ``array_equal`` against the hand einsum over the raw weights, the
       broadcast and ``broadcast(φ / E.mass)``; on 120 shipped
       rules, the mass ``array_equal`` to ``math.fsum(w)``.
   * - G6, the refusals
     - 12
     - every row of the admission table above by its shortest distinctive
       message fragment, the wiring order (energy before single-axis), the
       kind's refusals (neither arm; a zero unit; a unit over another
       shape), the shape guards, the second
       pullback, and the memo (one marginal instance per (space, label)).

``tests/gates/numerics/test_retraction_adjoint_is_the_pullback.py`` holds
the closed-form adjoint, S6.1 to S6.4 (:ref:`spaces-collapse-pair-pullback`
and its gate table below the two lifts), and the two axis verbs.

``tests/gates/numerics/test_axis_marginal.py`` holds the nodal battery:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Row family
     - What it pins
   * - ``TestSectionLaws``
     - :math:`R\circ E = \mathrm{id}`, idempotence of :math:`P`, and
       that the marginal space is the remaining axes **verbatim**
       (measures intact, so the marginal's metric stays physical).
   * - ``TestAdjointPairing``
     - the adjunction on the physical metrics, **with** its vv #19
       negative leg: the same pairing under a deliberately stripped
       spatial measure must break at O(1), because a positive reading
       alone cannot discriminate metric-loaded from metric-blind.
   * - ``TestTwoArrows``
     - :math:`R^{\dagger} = (\Sigma w)E` (the anti-ERR-051 row) and the
       *type* discrimination: ``R.H`` must not be an
       :class:`~orpheus.numerics.axis_marginal.AxisSectionOperator`, and
       must be an :class:`~orpheus.numerics.axis_marginal.AxisPullbackOperator`.
   * - ``TestShippedKernelEquivalence``
     - bit-identity with the canonical angular reduction and the
       isotropic-source kernel on the real :math:`S_N` carrier, and
       that the angular marginal **is** the carrier's scalar bulk
       space. ⚠ Both equivalence rows are pinned against kernels
       hand-spelled **in the test**: the production targets route
       through the very operators under test, so a production
       comparison would be tautological.
   * - ``TestAxisGeneric``
     - the arrows are not angular-only: an untyped axis is admitted
       whatever its label, and a multi-dimensional axis contracts all
       of its dims with its own measure.
   * - ``TestAdmission``
     - the by-label refusals, the single-axis refusal, the shape guards
       in both directions, and the zero-mass asymmetry.
   * - ``TestFrameInduction``
     - the **tightness** row: the arrows against a single-region
       indicator frame built independently in the test
       (:eq:`spaces-collapse-rank-one-gram`), a comparison of two
       implementations since no production code builds that frame; the
       divisor ``array_equal`` to ``math.fsum``; the GL8 divisor as a
       1-ULP bound; the clause-2 energy refusal; and the one-mint memo.


.. _spaces-direct-sum:

The direct sum: one biproduct, labelled and typed
=================================================

The full field :math:`V_{\rm bulk} \oplus V_{\rm trace}` and the coupled system :math:`V_{\rm A} \oplus V_{\rm B}` are one object, the
:class:`~orpheus.numerics.direct_sum.DirectSumSpace`: the biproduct :math:`V = \bigoplus_l V_l` of summand spaces named by labels. A summand
is any space, including a sum, so the production coupled system nests the full field and the ray instance of System B.

**The biproduct laws.** The injection :math:`\iota_l` is :meth:`~orpheus.numerics.direct_sum.DirectSumSpace.pack` of one part and zeros, the
projection :math:`\pi_l` is :meth:`~orpheus.numerics.direct_sum.DirectSumSpace.unpack` read at the label, and

.. math::

   \pi_l \iota_m = \delta_{lm}\,\mathrm{id}, \qquad \sum_l \iota_l \pi_l = \mathrm{id}, \qquad
   \langle \pi_l x, y\rangle_{V_l} = \langle x, \iota_l y\rangle_V,

the last under the block-diagonal metric :math:`G = \mathrm{diag}(G_l)`: the extension by zero is the transpose of the restriction, which is what
makes :class:`~orpheus.numerics.coupled_system.SystemRestrictionOperator` (addressed by label) the projection onto a named summand and its
transpose the injection. ``pack`` and ``unpack`` are inverse, with or without a trailing payload (:math:`G \otimes I_P`).

**The layout.** The offsets of the flat chart are computed once, by :class:`~orpheus.numerics.coproduct_layout.CoproductLayout`
(:class:`~orpheus.numerics.coproduct_layout.LayoutBlock` per summand): the layout takes ordered ``(key, shape)`` pairs and derives every offset as the
sum of the sizes before it, so the blocks tile ``range(n)`` exactly and a layout whose offsets disagree with its sizes cannot be spelled. The layout
is the partition: ``slice_of(label)`` is the slice of the flat chart, and no second type holds the same index sets. No consumer cuts a block by its offset: it
reads ``LayoutBlock.region`` or ``slice_of``, and a quantity defined per coordinate along a block axis (the energy group of every coordinate of a trace) is
:meth:`~orpheus.numerics.coproduct_layout.CoproductLayout.axis_index`, computed once by the layout. The sum's own
:meth:`~orpheus.numerics.direct_sum.DirectSumSpace.with_coordinates` is the one place a flat chart is cut into the blocks of an element whose members carry spaces, and ``member`` and ``Composite._from_flat`` (the
``from_flat`` of ``FullField``, ``TimedFullField`` and ``RadialCharacteristicField``) are written over it. ``CoupledField.from_flat`` is the one other cut: it slices by its
members' own flat sizes and hands each piece to the member's ``from_flat``, because a member of the ravellable protocol (``to_flat`` and ``from_flat``) need not carry a space, and
the sum's verb reads each block's summand from the space (tried: the block solve's toy members in ``test_coupled_operator.py`` have no ``space``, 17 of the 128 rows of that file and ``test_timed_full_field.py`` went red).

**Identity.** A sum is its ordered ``(label, summand key)`` pairs. Two sums over isomorphic summands with different labels are unequal, so are
two sums over the same labelled summands in two orders (the offsets differ), and a nested sum is not equal to its flattening. The carrier is no part
of the identity.

**The typed chart.** An element of a sum has two charts, the flat coordinates and the typed carrier. The carrier classes of the layer above
(``FullField``, ``TimedFullField``, ``RadialCharacteristicField``, ``CoupledField``, and every concrete leaf of the ``FaceField`` family) implement three accesses, ``blocks`` (the summand elements in
label order), ``summand_labels`` (the summand labels the element is admitted by) and ``with_blocks`` (the same concrete class rebuilt, labels kept), and the sum reads and rebuilds its typed element through those three and
nothing else. The form of a block is decided by its SUMMAND, in one place (``_block_forms``): a block whose summand is a sum is a carrier and is handed to that summand's verb; a block whose summand is a tensor space is a ``Member`` whose values the summand's verb acts on,
rebuilt in one place. So the primal sum has one element form per carrier, the family's flux class; its dual has one too, a ``Covector`` of the flat chart, and a verb returns the kind it was given (a ``Covector`` in, a ``Covector`` out). The blocked covector that would make the dual a sum of covectors, and the role classes of a source or a residual, are deferred to #633, #666 and W3 (R16). A face field (a ``Member``) handed to the sum is compared with it by space, as it was before N10b: one on the dual or on a Riesz image of the sum is refused by every verb. A composite is not compared, and neither are the blocks it hands down to a summand that is a sum: the adjoint of an operator applies the dual sum's ``apply_metric`` to a composite of the primal space, which the labels admit (the #666 and #633 tag of ``_blocks_of``). `[M]` 2026-12-09, over the six directories: 1038687 typed calls carry an element whose space is not the sum; 331451 are top-level calls (a composite on another space: 331193 from ``numerics/operator.py``, 258 from tests), none of them a face field, and 707236 are the blocks those composites hand down to a summand that is a sum. The kind question of a verb is answered from what the element's type declares and does not build the blocks, and each verb call builds the blocks of its argument once. `[M]` 2026-12-09, box ng2, the minimum of 16 interleaved base and tip processes of 5 blocks of 400 calls: the typed ``apply_metric`` costs 108.2 against 90.0 microseconds (1.20 times), the typed ``inner_product`` 113.8 against 91.8 (1.24 times) and the bare ``apply_metric`` 101.2 against 97.1 (1.04 times); the remainder above the base is the price of the typed face element (five summand pairings in place of one packed one, and the face views the blocks are). A mint is typed by its annotation only: the tensor arm no longer checks at construction that a mint is a ``Member`` class (no consumer read it as a class), so a mint that returns a non-``Member`` is minted silently, and no static check (``Mint`` is ``Callable[..., Any]``) holds it. The metric verbs return a face field of the sum's own class for the face field they were given, so ``apply_metric`` of a flux is typed as a primal flux although :math:`G x` is a dual-side quantity; this is the pre-existing drift of the composites, extended to the face family, and belongs to the re-pose of the metric verbs in N11. A face field is the element of its face sum: ``summand_labels`` is the space's, ``block(key)`` is the element the face summand's own ``member`` mints from ``face_view(key)`` (a ``Member`` on a primal face, a ``Covector`` on a dual one),
a view of the one packed buffer that the field keeps, ``blocks`` is the tuple of those in label order, and ``with_blocks`` packs the blocks' values back through the layout. A block of a face field is a plain ``Member`` view and no per-face class is minted, for the reason the wavefront cochain gives for the same buffer
(:ref:`wavefront-cochain`, "Field + views, NOT per-face objects": the vectorisation, the indifference to the storage granularity and the consistency of the biproduct bind this realization too). ``with_blocks`` on a ``TimedFullField`` keeps its history depth and returns an empty history (a metric application is algebra,
not a state step). The two charts agree byte for byte. The labels are a class constant of each carrier class (``bulk`` and ``trace``; ``interior`` and
``boundary`` for the ray instance) and a required tuple of ``CoupledField``, declared once by the builder (``numerics/direct_sum.py`` and
``sn/coupled_system.py``): a default label would be a positional guess. The declared boundary is that a leaf summand cannot yet mint its own typed
member, so the helper that rebuilds a leaf block, and the mints of the carrier (:class:`~orpheus.numerics.space.CarrierSpec`, swapped
by ``dual``), wait for members typed by their space (issue #707).

**The carrier of a sum is the tensor arm's.** The carrier of a space is the section of its coordinate chart: what mints the element of the space from ``(values, space)``, for the space and for its dual.
:class:`~orpheus.numerics.space.CarrierSpec` is that object on both arms, and its mints are any callable ``(values=, space=)``: a ``Member`` subclass (a face field, a ``Covector``) or a composite's
builder (:func:`~orpheus.numerics.direct_sum.composite_mint`). A tensor space holds Member classes only; a sum holds any mint, and the default is ``NO_MINT`` (no mint installed), which refuses where a tensor space
mints the default ``Member``, because a plain ``Member`` has no blocks and the sum's verbs would cut it as coordinates and not reach its blocks. The one refusal of a sum that mints nothing is its door:
``has_zero`` and ``has_dual_zero`` ask, ``zero()``, ``dual_zero()`` and ``member()`` mint or refuse, and no consumer reads the carrier's fields. The face family's carrier is ``CarrierSpec(member=flux_class)``
with the default ``Covector`` as the dual's mint (the values of a dual element are the packed coordinates, as the sum's own ``integral`` already mints); the role classes of the other two roles of a face (the
source/sink and the residual share the flux's space) stay with W3, so ``member(coordinates_of(x))`` of a source/sink mints the flux class, and the form that keeps the class of every role is
``with_coordinates(x, coordinates_of(x))``.

The round trip is read, because a field's equality is identity, as three equalities: for :math:`x` of the carrier's own class on a space that keeps the carrier,

.. math::
   :label: spaces-direct-sum-carrier

   c(\mathrm{member}(c(x))) = c(x), \qquad \mathrm{member}(c(x)).\mathrm{space} = V, \qquad \mathrm{type}(\mathrm{member}(c(x))) = \mathrm{carrier.member},

with :math:`c` the coordinates of the chart (:meth:`~orpheus.numerics.direct_sum.DirectSumSpace.coordinates_of`) and the first equality in bytes. The class is the flux on a primal sum and a ``Covector`` on a dual one. It holds on the spaces that keep the carrier
and refuses (``RuntimeError``) on every other image.

**Admission by label.** A typed element is admitted by its labels, never by the position of its blocks: a verb of the sum, the coupled operator's block matvec, the
restriction onto a summand and its extension by zero each compare the element's ``summand_labels`` with the sum's before reading a block, and the arithmetic of two coupled fields
compares the two operands' labels (a ``ValueError`` naming both tuples), so a coupled field labelled ``(B, A)`` over the blocks
``(a, b)`` is refused where a positional read would answer on the wrong metric. The coupled states the solver mints take their labels from the sum the hub
built (``problem.system.space.summand_labels``) and never re-spell them.

**The verbs.** ``apply_metric`` and ``apply_inverse_metric`` act summand by summand through each summand's own verb, and so do ``inner_product`` and ``norm``, each taking the typed carrier or the coordinates
(the re-pose of the sum's pairing, with a covector, is the next unit's); ``rank`` and ``negative`` are sums, ``kernel_basis`` is block diagonal, ``metric_diagonal`` the concatenation (``None`` if any
summand is not diagonal). Three answers changed with the one sum, and none is a value production computes: ``unit`` is the concatenation of the summands'
units (the retired classes answered all ones, which differs from it on a summand whose unit is not ones: `[M]` 2026-11-27, on a frame-dressed angular head ``basis_space(angular_frame(Quadrature.level_symmetric(sn_order=4), 1))`` of shape ``(2, 3)`` beside a nodal summand, the sum's ``unit`` equals the concatenation and is not all ones, while on a sum of two nodal summands it is all ones), ``integral`` is the integral of that function (it raised on a full
field), and ``has_coordinate_cone`` is the conjunction over the summands. The flip by label, ``dual(on=)`` and ``riesz(on=)``, applies to
the summands that hold the labels, and a label no summand holds is a ``KeyError`` (`[M]` 2026-12-06, at the tip). A derived sum keeps the carrier through
:meth:`~orpheus.numerics.space.FunctionSpace._settled`, the one rule both arms end their derivations in: a derivation that lands on the sum returns it, one that lands on the all-slot dual returns the memoised dual (carrying
the swapped pair), and every other image, a partial flip, a Riesz image, a ``with_summand`` that lands elsewhere, is a sum with no carrier, because the swapped pair of the whole dual does not mint the elements of a half-flipped space.
`[M]` 2026-12-09, on the 40 face sums of the installed trace and radial and scalar builders (the angular trace of 25 problems, the 12 radial sums of the sphere and the cylinder at 1, 2 and 3 groups, the 3 diffusion scalar traces) and 6 images of each
(the dual, the Riesz image on the formed labels and on the first formed label, the partial dual on the first formed label, ``with_summand`` of the first summand by its dual, and the Riesz image of the dual): 88 of 280 spaces keep the carrier
(the 40 sums, their 40 duals, and 8 ``with_summand`` landings, those of the sums with one summand), and the other 192 refuse ``zero()`` and ``member()``; ``dual(on=all) is dual()`` on 40 of 40.

**The pairing of a sum is the loop over its summands.** ``inner_product`` and ``norm`` take the typed element or the coordinates, each argument cut once into the summands' operands, and

.. math::
   :label: spaces-direct-sum-pairing

   \langle x, y \rangle_V \;=\; \sum_l \langle x_l, y_l \rangle_{G_l},

with the terms added left to right in label order, in IEEE doubles; each term is the summand's own ``inner_product``. The order is the code's: the builtin ``sum`` of floats is compensated since CPython 3.12, so it
is defined by the interpreter's version, and ``math.fsum`` is order independent, so neither is the code's order. The packed chart (one ``np.sum`` over the whole coordinate vector, the retired arm that
served a flat face field) is not the pairing either: its association depends on the nesting of the sum and it bypasses each summand's own ``inner_product``.
The independent statement the loop is held to is the packed hand sum :math:`h = \sum_i (G c_x)_i (c_y)_i` over the packed coordinates, within the bound of the cause: two orders of adding the same :math:`n` floating-point
terms differ by at most :math:`2\gamma_{n-1} \sum_i |t_i|` with :math:`\gamma_k = k\varepsilon/(1-k\varepsilon)`, which is :math:`2 n \varepsilon \sum_i |t_i|` to first order, so a pairing :math:`p` of two coordinate vectors satisfies

.. math::
   :label: spaces-direct-sum-pairing-bound

   |p - h| \;\le\; 2\, n\, \varepsilon \sum_i |t_i|, \qquad t_i = (G c_x)_i (c_y)_i,\quad n = \dim V.

`[M]` 2026-12-09, on the 33 composites of the harness and the timed full fields (156 pairings of the typed and the bare door, primal and dual): the bound holds on 156 of 156 (the largest ratio of the difference to the bound is 0.021, the largest difference 1.07 :math:`\varepsilon` of :math:`\sum_i |t_i|`), and the loop differs from the packed hand sum in bytes on 96 of 156, so the statement tells the two associations apart.
The re-take of the composite record moved 32 of its 105 stored ``inner_product`` and ``norm`` keys (13 ``primal.inner_product``, 15 ``dual.inner_product``, 3 ``timed.inner_product`` and 1 ``primal.norm``), by at most 2.2e-15 relative, and no other of its 1195 arrays.
The bound cannot see a defect below :math:`2 n \varepsilon \sum_i |t_i|`, which the rows that read the record's other keys bytewise hold; it does see a dropped summand (the smallest top-level summand carries at least :math:`10^{-2}` of the pairing on every composite) and a metric applied through the wrong verb.

**What was tried and refused.** A second partition type beside the layout (the layout is the partition); the sum stored in its carriers (a twin
datum: the carrier derives its space from its blocks and labels); the label stored on the carrier with a class default (a positional guess); a flat-only
sum (it deletes the typed chart production uses); the typed element read by the space (it welds the space to the member classes); a zero derived from the
summands' (the element class of a full field is not a function of its summand spaces); one four-field carrier pair shared with the tensor space (a tensor
space cannot hold a factory and a sum cannot hold a member class; reversed at the face-carrier unit: the carrier is the section of the coordinate chart on both arms, one object, and a mint is any callable); two doors on the sum, a second
element-class field beside the pair of mints (both are the section of the chart, so six functions of the sum would read both); a per-face block class (one realization and no morphism, so a property and not a type); the sum's pairing as the packed chart, the builtin ``sum``, ``math.fsum``,
and a hand per-summand loop as the oracle (it spells the production body again).

.. _spaces-trial-test:

The trial/test pair and the four spaces of a problem
====================================================

A discretised problem :math:`A u = q` has two spaces that the rest of this page does not tell apart. The **trial space** :math:`V` is where the unknown :math:`u` lives. The
**test space** :math:`W` is the space of functions the residual :math:`A u - q` is tested against. Which functions test the residual is a decision of the method (a Galerkin
method tests with the trial's own basis, a collocation method with evaluations at nodes), and it decides in which space the residual, the source :math:`q` and an output
functional live. :class:`~orpheus.numerics.trial_test.TrialTest` is the object that carries the decision: the triple :math:`(V, W, N)` of the trial space, the test space and the
set :math:`N` of factor labels tested at their nodes. The four spaces a transport problem talks about (flux, source, importance, response) are read from that triple, by
:class:`~orpheus.transport.four_spaces.FourSpaces`.

**In brief.**

* The pair holds three data, ``trial``, ``test`` and ``node_tested``, and derives two spaces at construction, ``residual_space`` and ``functional_space``
  (:eq:`spaces-trial-test-derived`): the residual lives in the dual of the test space and the output functional in the dual of the trial space, each with the chart
  changed back on the node-tested labels.
* Each derivation is one call on the whole space, ``test.dual().riesz(on=node_tested)`` and ``trial.dual().riesz(on=node_tested)``. It works on a direct sum because ``dual``
  and ``riesz(on=)`` exist on both arms, and ``riesz(on=)`` on a sum acts on the summands that hold the label.
* A node-tested label is a label whose pairing runs through the label's form (both factors in one chart); every other label is tested by integrals and pairs canonically
  (the two factors in opposite charts). The set is a datum of the pair and no per-label enumeration of testing kinds exists.
* The pair refuses three defects at construction (:eq:`spaces-trial-test-invariants`), each a ``raise`` that survives ``python -O``, and parses ``node_tested`` through the
  space algebra's one parse of a label collection.
* ``FourSpaces`` (in ``transport``) holds the pair and nothing else; its four names are read-only properties of the pair's four spaces.
* No hub reads either class at the tip (:ref:`spaces-trial-test-limits`).
* The coarse-balance law (:eq:`spaces-trial-test-coarse-balance`) is witnessed on a toy built as a ``TrialTest``; production has no operator that merges an axis by its variance.


.. _spaces-trial-test-object:

What the pair holds and what it derives
---------------------------------------

``TrialTest`` is a frozen dataclass with three data and two derived fields.

.. list-table::
   :header-rows: 1
   :widths: 22 24 54

   * - Field
     - Type
     - Meaning
   * - ``trial``
     - ``SpaceArms``
     - The space :math:`V` of the unknown. ``SpaceArms`` is the closed sum of the two arms of a function space, :class:`~orpheus.numerics.space.TensorSpace` and
       :class:`~orpheus.numerics.direct_sum.DirectSumSpace`.
   * - ``test``
     - ``SpaceArms``
     - The space :math:`W` of the test functions, the same tree as the trial with the kinds flipped (:ref:`spaces-trial-test-checks`). Its index sets under a label may differ
       from the trial's.
   * - ``node_tested``
     - ``frozenset[str]``
     - The factor labels tested at their nodes; every other label is tested by integrals. Any collection of labels is accepted and normalised (:ref:`the parse <spaces-trial-test-parse>`).
   * - ``residual_space``
     - ``SpaceArms``
     - Derived, ``init=False`` and ``repr=False``: where the residual :math:`A u - q` and the source :math:`q` live.
   * - ``functional_space``
     - ``SpaceArms``
     - Derived, ``init=False`` and ``repr=False``: where an output functional (a response, a reaction rate) lives.

The two derived fields are assigned in ``__post_init__`` from the three data, so a pair that cannot derive them cannot be built, and they take part in comparison and hash as the
dataclass default has it. That changes no answer, because they are functions of the data: two pairs built from equal data are equal and hash equal, and two pairs that differ in
``node_tested`` alone are unequal. The class is a plain frozen dataclass and not a content-identity value, since nothing digests a pair.

**The variance of a slot, recalled.** Each slot of a space carries a variance, a pair ``(kind, chart)`` (:ref:`spaces-factor`). The kind is ``FUNCTION`` (the slot holds values) or
``MEASURE`` (the slot holds weights). The chart is ``DENSITY`` (the coordinate is the value per unit of the axis's form, read at a node) or ``INTEGRATED`` (the coordinate is the
amount the node carries, the density times its form weight). ``dual`` flips the kind and the chart of a slot, and ``riesz`` flips the chart alone, the change of chart the
slot's form induces (:ref:`spaces-dual-space`, :ref:`spaces-riesz-legs`). A slot on a formless axis (an energy axis) carries one bit, a function being a density and a measure
being integrated, so it has a ``dual`` and no ``riesz``.

**The two ways a measure and a function pair.** On one slot, a measure and a function in *opposite* charts pair by the plain coordinate sum, :math:`\sum_i x_i y_i`: this is the
**canonical leg**, which needs no form. A measure and a function in the *same* chart pair through the slot's form :math:`w` (a quadrature's weights, a cell's volume): for two
densities :math:`\sum_i w_i x_i y_i`: this is the **form leg**. The pair's vocabulary is these two legs; the object that carries them as a value is
:class:`~orpheus.numerics.pairing.DualPairing` (:ref:`spaces-pairing`), and the pair uses the legs to say what a node-tested label means.


.. _spaces-trial-test-law:

The derivation: one call each, and why one call suffices
--------------------------------------------------------

The residual :math:`r = A u - q` is tested by :math:`v \in W` as :math:`v \mapsto \langle v, r\rangle`. That is linear in :math:`v`, so the residual is a functional on :math:`W`:
it lives in the dual :math:`W^{*}`. The dual space of a function space flips the variance of every slot (:ref:`spaces-dual-space`), so each slot of :math:`W^{*}` is the
opposite kind and the opposite chart of the same slot of :math:`W`. What remains is to decide, slot by slot, in which chart the residual is read.

**A label tested by integrals.** The test function on this slot is a function in the density chart (its value :math:`v_i` at node :math:`i`) and the residual's coordinates are the
integrals :math:`r_i` of the residual over the node's cell. They pair canonically, :math:`\sum_i v_i r_i`. The dual's chart is already the one that pairs this way, so the dual
is the answer and nothing more is done.

**A node-tested label.** The test is an evaluation at the node (collocation): the equation is asked to hold at each node, and the residual's coordinate on the slot is its
density value :math:`\rho_i` there. The pairing of a test function with a density runs through the slot's form, :math:`\sum_i w_i v_i \rho_i`, which is the canonical sum
:math:`\sum_i v_i r_i` of the integrated coordinates :math:`r_i = w_i \rho_i`; the two sums are one number by the distributive law, :math:`v_i (w_i \rho_i) = w_i v_i \rho_i`. Both charts
therefore pair equally, and the chart a residual is read in is the definition of the method's test and not a consequence of the pairing: collocation reads the density. So on
this slot the dual's integrated chart is carried back through the form, :math:`\rho = G^{+} r`, which is ``riesz`` on that label.

The same argument on the trial gives the space of an output functional: a response :math:`u \mapsto \langle c, u\rangle` is a functional on :math:`V`, in :math:`V^{*}`, read in
the chart that pairs with the trial's on each slot.

.. math::
   :label: spaces-trial-test-derived

   \mathcal{R} \;=\; \mathrm{riesz}_{N}\bigl(W^{*}\bigr), \qquad \mathcal{F} \;=\; \mathrm{riesz}_{N}\bigl(V^{*}\bigr),

where :math:`\mathrm{riesz}_N` is ``riesz(on=N)``, the chart flip through the form on the slots labelled in :math:`N` and the identity on every other slot (the :math:`\mathrm{riesz}` of the
variance of a slot, :ref:`spaces-factor`; it is a change of chart, not the leg :math:`\sharp_V : V^{*} \to V` of :ref:`spaces-riesz-legs`, whose direction is fixed, while the direction of the flip depends on the chart the slot has); :math:`\mathcal R` is
``residual_space`` and :math:`\mathcal F` is ``functional_space``. Both are one call on the whole space: ``test.dual().riesz(on=node_tested)`` and
``trial.dual().riesz(on=node_tested)``. The law is a flip and not a setter: it changes the chart of the slots in :math:`N` relative to the dual and never assigns a chart, so a
trial that is already integrated on a node-tested label gives a functional that is not integrated there (:ref:`spaces-trial-test-meaning`).

.. implements:: spaces-trial-test-derived
   :by: orpheus.numerics.trial_test.TrialTest

   **Implemented by** ``TrialTest.__post_init__``, which writes the two derivations; ``dual`` and ``riesz`` of each arm of the function space compute the flips it calls
   (:ref:`spaces-dual-space`).

**Why one call derives a whole direct sum.** ``dual`` is the sum of the summands' duals under the same labels, and ``riesz(on=N)`` acts on the summands that hold a label of
:math:`N` and leaves the others unchanged (a label that no summand holds is a ``KeyError``, which the pair's parse of ``node_tested`` has already excluded, because it reads the
labels the trial holds across all summands). So a pair over a full field (bulk and trace summands, the bulk without an angular label) is derived by the same two
lines as a pair over one tensor space. A per-leaf recursion that rebuilds the derived sum (each summand replaced by its own ``dual().riesz(on=N ∩ labels)``) is a second spelling of the same value: `[M]` 2026-12-07, on the
full-field spaces of an S\ :sub:`N` problem (5 leaves) and of a diffusion mesh (3 leaves), built by ``sn_problem`` and ``diffusion_problem`` of
``tests/gates/cross_method/w1/_fixtures.py``, with the test written by flipping every kind, the recursion equals the one call for the residual and for the functional under the
empty ``node_tested`` and ``{angular}``: 8 of 8 comparisons (2 sums, 2 sets, 2 spaces).

**The carrier of a derived sum.** A sum may carry a carrier, the pair of mints of its elements (:ref:`spaces-direct-sum`, :eq:`spaces-direct-sum-carrier`). ``dual`` of a sum swaps the two mints
(the trial's member mint becomes the dual's dual-member mint), and ``riesz`` drops the carrier where it acts on a held label, because a Riesz image is neither the dual nor the primal
space and no installed pair of mints makes its elements. So a derived space keeps a carrier only where no label of ``node_tested`` is held: with an empty set the derived space
is the dual itself, and with ``test = trial.dual()`` the residual is the trial object, carrier included; with a held node-tested label the derived sum carries no mint. The carrier follows this rule through
``FunctionSpace._settled``, the one settle both arms end their derivations in (a derivation that equals the space or its all-slot dual returns that memoised object, with its carrier).
`[M]` 2026-12-07, the same two sums (read then with the former pair of zero factories, whose members are the two mints now): with the empty set the functional space carries ``CarrierSpec(None, <the trial's mint>)`` and the residual of a test built
with no carrier carries none; with ``{angular}`` both derived spaces carry ``CarrierSpec(None, None)``; with ``test = trial.dual()`` and the empty set
``residual_space is trial`` is True on both.

**The adjoint pair.** The adjoint of a problem swaps its trial and test spaces. One ``node_tested`` serves both: the adjoint pair's residual space is this pair's functional
space and its functional space is this pair's residual space, because the derivation is symmetric in the two spaces. `[M]` 2026-12-07, on the three-label pair of
:ref:`spaces-trial-test-table` (``trial3()`` and ``fn3()`` of ``tests/gates/numerics/w1/_pair_probe.py``) with :math:`N = \{\text{angular}\}`: ``TrialTest(test, trial, N).residual_space
== TrialTest(trial, test, N).functional_space`` and the converse are both True (no gate row asserts it).


.. _spaces-trial-test-meaning:

What a node-tested label means
------------------------------

On a node-tested label the pairing of the test with its data runs through the label's form (the form leg, both factors in one chart). On every other label it runs through the
canonical leg (opposite charts). The set :math:`N` does not say which chart a slot of the residual has in absolute terms; it says which leg pairs, and the derivation
(:eq:`spaces-trial-test-derived`) reads the chart off the trial or the test and flips it only where the leg is the form leg.

**The worked case: collocation in angle, Galerkin in space.** The discrete-ordinates equation is enforced at each ordinate (collocation in angle) and integrated over each cell
(a Galerkin test in space). The pair is :math:`N = \{\text{angular}\}`: the angular slot of the residual is the pointwise residual at the ordinates (density chart), the spatial
slot is the cell integral (integrated chart), and the energy slot, which has no form, is the group amount (integrated). The table of the next section computes exactly this.

**Why the set is not an absolute chart.** The tempting rule is "a label tested by integrals is read in the integrated chart, a node-tested one in the density chart". It is
refuted by the moment layout of an angular frame. The trial there is the basis's coefficient space, minted by ``basis_space`` in ``(MEASURE, INTEGRATED)`` on its label
``harmonic``; the test is ``test_space(frame).dual()``; ``node_tested`` is empty, so the label is tested by integrals. The derivation gives the residual ``(MEASURE, INTEGRATED)``
and the functional ``(FUNCTION, DENSITY)``. The rule above would give the functional ``(FUNCTION, INTEGRATED)``: the trial is already integrated, and the functional is its dual
(the flip of both coordinates), which is a density. The gate ``test_moment_and_ordinate_layouts`` asserts residual ``(MEASURE, INTEGRATED)`` and functional ``(FUNCTION, DENSITY)`` on
the label ``harmonic`` for the pair ``TrialTest(basis_space(frame), test_space(frame).dual(), frozenset())`` with ``frame = angular_frame(Quadrature.lebedev(11), 2)``, and that with
``harmonic`` node-tested the residual is ``(MEASURE, DENSITY)`` and no longer ``test_space(frame)``.

**A test written in the other chart is another pair.** On a node-tested label a test written in the integrated chart and the same test in the density chart are two values
related by ``riesz``, and the pair does not identify them. `[M]` 2026-12-07, on the three-label pair of :ref:`spaces-trial-test-table` (``trial3()`` and ``fn3()`` of ``_pair_probe.py``;
no gate row asserts it): with ``p1 = TrialTest(trial, test, N)`` and ``p2 = TrialTest(trial, test.riesz(on=N), N)``, ``p1 == p2`` is False, ``p2.test == p1.test.riesz(on=N)`` and
``p2.residual_space == p1.residual_space.riesz(on=N)`` are True, and the two functional spaces are equal. On that label the pairing runs through the form in each of the two pairs, and
``riesz(on=N)`` on the test and the residual together carries one to the other.

**What is read after construction.** Nothing reads ``node_tested`` once the two spaces are derived, so it is a datum of the pair and not a flag another verb consults; a pair is
frozen, and a different set is a different pair.


.. _spaces-trial-test-checks:

The three invariants, the parse, and what the pair does not check
-----------------------------------------------------------------

The pair raises ``ValueError`` at construction in three cases. They are the laws of the type, not a constructor's misuse check, so each is a ``raise`` that is alive under
``python -O``.

.. math::
   :label: spaces-trial-test-invariants

   \operatorname{tree}(V) = \operatorname{tree}(W), \qquad
   \operatorname{labels}_\ell(V) = \operatorname{labels}_\ell(W) \ \text{(as sequences)}, \qquad
   \operatorname{kind}_{\ell,j}(V) \ne \operatorname{kind}_{\ell,j}(W),

for every node :math:`\ell` of the tree and every label :math:`j` of the leaf there, with :math:`\operatorname{tree}(V)` the nesting of arms with the summand labels in order. In
words:

1. **The same tree** (``trial and test are not the same sum of the same labels``): the same arm at each node, and at each direct sum the same summand labels in the same
   order, at any depth. The coordinates of an element of a direct sum are its summands' coordinates in summand order, so two sums with other summand labels, or the same labels
   in another order, put different blocks at the same place. The defect is witnessed in both orientations (a tensor trial against a sum test, and the reverse) and at a nested sum, which production builds.
2. **The same label sequence at each leaf** (``trial and test leaves carry different labels or a different slot order``): the labels of a tensor leaf agree as tuples, slot
   order included. The index sets under a label may differ, so a trial and a test of different sizes on one label construct (the residual then lives on the test's index set
   and the functional on the trial's). Order is part of "the same tree" on both arms: the coordinates of an element of a tensor space are an array whose axis ``k`` is the
   ``k``-th slot, so two spaces that list the same labels in different orders have arrays whose axis ``k`` is a different axis, and a contraction axis by axis would pair
   mismatched labels. One notion of sameness, a label sequence with the legs in slot order and the summands in summand order, serves both arms, and the pair uses that notion and no
   looser one of its own. An order-free walk was refused for that reason (:ref:`spaces-trial-test-refused`).
3. **Opposite kinds at each leaf and label** (``trial and test kinds must be opposite``): a measure in one space, a function in the other. The charts are free: two slots of
   opposite kind in different charts, or in the same chart, both construct, because a node-tested label is exactly the case where the two are read in one chart.

.. implements:: spaces-trial-test-invariants
   :by: orpheus.numerics.trial_test._walk

   **Implemented by** the one walk over the two arms, ``_walk``, which matches each node as a tensor leaf or a direct sum, recurses into the summands by label (so a nested sum
   is walked) and raises at the first defect.

.. _spaces-trial-test-parse:

**The parse of the label set.** ``node_tested`` is normalised through the space algebra's one parse of a label collection,
:meth:`FunctionSpace.factor_labels_in <orpheus.numerics.space.FunctionSpace.factor_labels_in>`, applied on the trial. A ``set``, a ``list`` or a ``tuple`` of labels builds a pair
equal to the one built from the ``frozenset``; a ``str`` is ONE label, never its characters (:func:`~orpheus.numerics.space.label_set`, the one parse every entry reads), and a
label the trial does not hold is a ``KeyError`` (``unknown factor labels [...]``). The parse is not an invariant of the pair and the pair has no ``raise`` of its own for it.

**What the pair adds nothing in front of.** A node-tested label on a formless slot is ``riesz``'s refusal (``riesz is not defined: the slots ['energy'] have no form to change the
chart through``), and a whole subquotient on a singular form is the factor's (``needs the quotient by its kernel``); the pair does not check either first. The gate
``test_a_node_label_on_a_formless_slot_is_riesz_s_refusal`` asserts that ``TrialTest(trial, test, frozenset({"energy"}))`` raises ``ValueError`` with the ``riesz`` fragment.

**The walk is a declared scope boundary.** ``_walk`` refuses, so it carries ``SCOPE-BOUNDARY[guard]`` (:ref:`spaces-trial-test-limits`). Its default arm, a ``TypeError`` naming
the class, is the typed edge of the door, and it is reached by any object that is neither arm of the function space. The annotation of the fields (``SpaceArms``) forbids such an
object statically and the dataclass does not check annotations at run time, so the arm is what refuses it. `[M]` 2026-12-07 (``python -O``, a ``TrialTest`` whose trial is ``None``, ``3.0`` or ``'x'`` and whose test is the
flipped full-field space of an S\ :sub:`N` problem): 3 of 3 raise ``TypeError`` with
``neither arm of FunctionSpace``; a non-space as the test, against a space trial, raises the first invariant's ``ValueError`` instead, since the walk matches the trial first. No gate
row witnesses the arm.

**Evidence that each invariant is gated.** `[M]` 2026-12-07 (``python -O``; each mutant is a text edit of a copy of ``trial_test.py`` loaded under another module name, with the
class getter ``pair_class`` of ``tests/gates/numerics/w1/_pair_probe.py`` pointed at the copy; the 41 collected rows of the five trial/test gate files; the unedited copy reddens 0
rows): removing the tensor-arm sameness check reddens 1 row; the sum-arm check, 4 rows; the leaf-label check, 5 rows; the opposite-kind check, 6 rows; replacing the parse by
``frozenset(...)`` reddens 1 row, the ``str`` refusal of ``test_node_tested_is_parsed_by_the_spaces``; storing the value given, with no call of the parse, reddens 2 rows, that one and
``test_a_list_of_labels_is_stored_as_a_frozenset`` (a ``list`` of labels stays a ``list``). The rows of the three invariants are the 16 of ``test_each_invariant_reddens_when_removed``
(5, 5 and 6). The unknown-label row, ``test_an_unknown_label_is_the_spaces_refusal``, reddens under none of these: the refusal is the space algebra's, raised by the parse when the
pair's constructor reaches it and by ``riesz`` when it does not, so the row witnesses the refusal and no mutation of the pair's own code removes it.


.. _spaces-trial-test-table:

The worked example: the twelve cells
------------------------------------

The gates' three-label pair has an angular axis of 4 ordinates with the diagonal form :math:`\operatorname{diag}(0.7, 1.3, 0.45, 2.1)`, a formless energy axis of 3 groups and a
spatial axis of 3 cells with the form :math:`\operatorname{diag}(1.1, 0.35, 2.7)`; every factor is whole. The trial is a measure in the density chart on the two formed slots
and a measure on the formless slot, the test is the same slot by slot with the kinds flipped, and ``node_tested`` is the angular label. The four spaces of the pair, computed by
the code (the gate ``test_twelve_cells`` asserts each cell against a hand-written literal), are:

.. list-table::
   :header-rows: 1
   :widths: 18 26 14 14 14 14

   * - Space
     - Derived as
     - ``angular``
     - ``energy``
     - ``spatial``
     - Transport's name
   * - ``trial``
     - the datum
     - ``(MEASURE, DENSITY)``
     - ``(MEASURE, INTEGRATED)``
     - ``(MEASURE, DENSITY)``
     - flux
   * - ``residual_space``
     - ``test.dual().riesz(on=node_tested)``
     - ``(MEASURE, DENSITY)``
     - ``(MEASURE, INTEGRATED)``
     - ``(MEASURE, INTEGRATED)``
     - source
   * - ``test``
     - the datum
     - ``(FUNCTION, DENSITY)``
     - ``(FUNCTION, DENSITY)``
     - ``(FUNCTION, DENSITY)``
     - importance
   * - ``functional_space``
     - ``trial.dual().riesz(on=node_tested)``
     - ``(FUNCTION, DENSITY)``
     - ``(FUNCTION, DENSITY)``
     - ``(FUNCTION, INTEGRATED)``
     - response

**Hand derivation of the residual row.** The test is ``(FUNCTION, DENSITY)`` on each of the three slots.

* ``angular``: ``dual`` flips kind and chart, giving ``(MEASURE, INTEGRATED)``. The label is node-tested, so ``riesz`` flips the chart back, giving ``(MEASURE, DENSITY)``: the
  residual's coordinates are its pointwise values at the ordinates, and ``riesz`` is the raise :math:`\rho = G^{+} r` of the integrated coordinates with
  :math:`G = \operatorname{diag}(0.7, 1.3, 0.45, 2.1)`.
* ``energy``: the slot is formless, so its ``(FUNCTION, DENSITY)`` is the bit ``FUNCTION``; ``dual`` gives ``MEASURE``, which reads ``(MEASURE, INTEGRATED)``. The label is not
  node-tested (it could not be: it has no form to change a chart through), so nothing more is done.
* ``spatial``: ``dual`` gives ``(MEASURE, INTEGRATED)``. The label is tested by integrals, so ``riesz`` does not act: the residual's spatial coordinates are cell integrals.

The functional row is the same computation on the trial: ``(MEASURE, DENSITY)`` dualises to ``(FUNCTION, INTEGRATED)`` on ``angular`` and ``spatial``, and ``riesz`` on
``angular`` flips the first back to ``(FUNCTION, DENSITY)``; the energy bit ``MEASURE`` dualises to ``FUNCTION``, which reads ``(FUNCTION, DENSITY)``. On every label the kind of
each space is uniform across the four: the trial and the residual are measures, the test and the functional are functions.

**The same pair under three node-tested sets.** The set moves exactly the slots it names. `[M]` 2026-12-07 (the cells of ``TrialTest(trial3(), fn3(), N)`` of ``tests/gates/numerics/w1/_pair_probe.py`` read for each ``N``; the row of
``{angular}`` is the gate's table above, the other two are asserted by no gate row), the residual and the functional by slot (angular, energy, spatial):

.. list-table::
   :header-rows: 1
   :widths: 18 41 41

   * - ``node_tested``
     - ``residual_space``
     - ``functional_space``
   * - the empty set
     - ``(M, I)``, ``(M, I)``, ``(M, I)``
     - ``(F, I)``, ``(F, D)``, ``(F, I)``
   * - ``{angular}``
     - ``(M, D)``, ``(M, I)``, ``(M, I)``
     - ``(F, D)``, ``(F, D)``, ``(F, I)``
   * - ``{angular, spatial}``
     - ``(M, D)``, ``(M, I)``, ``(M, D)``
     - ``(F, D)``, ``(F, D)``, ``(F, D)``

Here ``M``, ``F`` are ``MEASURE``, ``FUNCTION`` and ``D``, ``I`` are ``DENSITY``, ``INTEGRATED``. Two readings follow. For this trial, the residual equals the trial only when every formed label is
node-tested: on a pair posed on an energy axis times a spatial axis, ``residual_space == trial`` is False for the empty set and True for ``{spatial}`` (`[M]` 2026-12-07, the
test written by flipping the kinds of the trial; on the hand axes of ``_pair_probe.py``, spatial dimension 3, and on ``HomogeneousProblem(get_mixture("A", "2g")).space``, spatial
dimension 1; no gate row asserts this pose). And on an ordinate layout (the measure space of an angular frame, ``test = trial.dual().riesz()``, ``node_tested = {angular}``) the
residual's ``angular`` cell is ``(MEASURE, DENSITY)`` and equals the trial (gate ``test_moment_and_ordinate_layouts``).

**Which pairs the tree builds.** `[M]` 2026-12-07, counted by reading the source of the rows of ``test_trial_test_twelve_cells.py`` and ``test_trial_test_witnesses.py``: the two files
construct 7 pairs, 3 from the production frame builders (``measure_space``, ``basis_space`` and ``test_space`` of an angular frame: the ordinate layout, the moment layout and
the moment layout with ``harmonic`` node-tested, all in ``test_moment_and_ordinate_layouts``) and 4 from hand-built spaces (the three-label pair twice, an energy-only pair, and
a pair whose trial and test differ in index set). The trace gate builds one more from a summand of the production trace builder (``trace_space``), whose angular factor is a
tangential quotient of dimension 8 of 16, with the test written by flipping the kinds of the same factors. No gate builds a pair from the full-field space of an
S\ :sub:`N` problem, a diffusion mesh or a homogeneous problem: those three problems declare no pair at the tip.


.. _spaces-trial-test-four:

FourSpaces: transport's names for the four members
--------------------------------------------------

The pair is mathematics (it names no neutron) and lives in ``numerics``; transport reads its four spaces under four names. :class:`~orpheus.transport.four_spaces.FourSpaces` is
that reading and is a class of ``transport``: a frozen dataclass whose one field is the pair, with four read-only properties.

.. list-table::
   :header-rows: 1
   :widths: 22 30 48

   * - Name
     - Member of the pair
     - What lives there
   * - ``flux``
     - ``trial``
     - the unknown, the angular flux (or any trial field)
   * - ``source``
     - ``residual_space``
     - the source :math:`q` and the residual :math:`A u - q`
   * - ``importance``
     - ``test``
     - the adjoint flux, the weight a detector's response is read with
   * - ``response``
     - ``functional_space``
     - an output functional: a reaction rate, a detector response

Each property returns the member itself (``four.flux is pair.trial`` and the three others, gated), and the class stores nothing twice: its only dataclass field is ``pair``, and
each name is a plain ``property`` (a ``cached_property`` would store a second reference in the instance; the gate reads the class dictionary for the type of each). The
two verbs that pair two of the four are the only production constructions of :class:`~orpheus.numerics.pairing.DualPairing`: ``importance_source()`` is ``DualPairing(importance, node_tested)`` and
``response_flux()`` is ``DualPairing(response, node_tested)``, and the derived partners are the source and the flux (:ref:`spaces-pairing-sites`). ``FourSpaces`` heads the concept ``four`` of the concept table, and ``TrialTest`` heads the concept ``pair``
(:doc:`/architecture/concept_table`).


.. _spaces-trial-test-merge:

The coarse-balance law and its witness
--------------------------------------

Coarsening an axis (condensing energy groups, merging cells or ordinates) replaces each slot of each of the four spaces by its image under a partition :math:`T` of the axis's
index set. The law is one sentence: **a merge preserves the pairing of each role with its partner.** The pairs are importance with source, response with flux, and the mass
of the flux (the flux paired with the constant). Writing the fine fields :math:`\psi, r, v` and their coarse images :math:`\Psi, R, V`, the law is

.. math::
   :label: spaces-trial-test-coarse-balance

   \langle V, R\rangle_{\rm coarse} \;=\; \langle v, r\rangle_{\rm fine}, \qquad
   \langle \mathbf 1, \Psi\rangle_{\rm coarse} \;=\; \langle \mathbf 1, \psi\rangle_{\rm fine}, \qquad
   A_{\rm c}\,\Psi \;=\; R,

where the third relation is the energy balance of the merge: on the energy axis the fine operator :math:`A = \operatorname{diag}(\sigma_t) - S^{T} - \chi\,(\nu\Sigma_f)^{T}` is collapsed to
:math:`A_{\rm c}` with the fine flux :math:`\psi` as the weight of each group's entries (:math:`A_{\rm c}` has :math:`\sigma_{t,J} = \sum_{g \in J} \sigma_{t,g}\psi_g / \Psi_J` on its diagonal, the same flux
weighted average for the scattering and the fission production, and :math:`\chi_J = \sum_{g \in J} \chi_g`), and the group sum of the fine balance :math:`A\psi = r` is :math:`A_{\rm c}\Psi = R` when the source is
summed (corollary 1). The first two relations are the law proper; the third is the consequence that the energy balance leg of the witness reads. The law has three corollaries, one per ``(kind, chart)`` of the slot being merged. Let :math:`J` run over the groups of the partition, :math:`w_i` be the fine form weights and
:math:`W_J = \sum_{i \in J} w_i` the merged weights.

1. **A measure in the integrated chart is summed:** :math:`R_J = \sum_{i \in J} r_i`. A function in the density chart pairs with it canonically, and the coarse pairing
   :math:`\sum_J V_J R_J` equals :math:`\sum_i v_i r_i` exactly when :math:`V_J` is the average of :math:`v_i` weighted by :math:`r_i` (corollary 3).
2. **A measure in the density chart is the form-weighted average:** :math:`\Psi_J = \sum_{i \in J} w_i \psi_i / W_J`, the sum of its integrated image divided by the merged form.
   The mass :math:`\sum_J W_J \Psi_J = \sum_i w_i \psi_i` is then preserved.
3. **A function is the average weighted by its pairing partner:** the merged function is the merged pairing divided by the merged partner,
   :math:`V_J = \sum_{i \in J} v_i r_i / R_J`. Which leg of the pairing that is, is read from the function's own cell and its partner's chart: when both are in the density
   chart (the test or the functional on a node-tested slot) the form leg applies, :math:`V_J = \sum_{i \in J} w_i v_i \rho_i / (W_J P_J)` with :math:`P_J` the merged density
   partner, and otherwise the canonical leg. So the rule of a function is selected by its own cell and its partner's chart, not by its own cell alone. The partner of the
   importance is the source and the partner of the response is the flux.

A mean over a count is a rule and not a chart: ``VarianceChart`` has two members, so a rule that averages with unit weights has no chart of its own.

**The witness.** ``test_coarse_balance_toy.py`` builds a toy as a ``TrialTest`` with three axes (``angular``, 4 ordinates of unequal weights, node-tested, merged 4 to 2;
``energy``, formless, 3 groups merged to 2; ``spatial``, 4 cells of volumes :math:`0.4, 1.1, 0.7, 1.6`, merged 4 to 2) and a uniform control (equal weights, 4 groups, unit
volumes). The four fields are merged slot by slot by a rule read from the ``(kind, chart)`` of that slot of the pair's four spaces, never from the field's name. The truth (the
two pairings and the mass) is computed from the fine fields and hand rules; the legs are the two pairings, the mass, and the energy balance equation of the merge. A leg holds
when it reads below :math:`10^{-13}` and is broken when it reads above :math:`10^{-2}`, over seeds 0 to 19 and both merges. `[M]` 2026-12-07 (``python -O``, importing the gate module and
calling its ``readings(case, pair_cells(case))`` for each of its two ``CASES``): the correct rule reads at most :math:`1.48 \times 10^{-15}` over the 160 readings (2 merges, 20 seeds,
4 legs), the largest on the balance leg of the non-uniform merge; every gate row asserts its leg below :math:`10^{-13}`.

**What the toy is, and is not.** The merge is a helper of the gate file. Production has the pieces of the law (``frame_faces.project`` reproduces the function rule, and the
overlap table's ``@T`` is the sum rule) and no operator that merges a field's axis by its variance, so the toy tests the law and no production merge: condensation of a
material field is not gated by it. Its teeth are of two kinds. The rows that red on a production pair are mutations of the pair's derivation (the table of
:ref:`the next section <spaces-trial-test-evidence>`), which change the cells the merge reads; under the two mutations that change a role's kind the four legs redden through the
helper's refusal of a cell it has no rule for, and not through a leg's assertion. The mass and balance legs have no mutation of production that only they see, so their teeth are edits of the gate's own rule map (function-summed,
mean rule, sum the density slot, form leg dropped, roles swapped, roles swapped with charts kept), each asserted by ``test_rule_map_edits_redden_their_legs`` to redden exactly
its legs above :math:`10^{-2}` and leave the others below :math:`10^{-13}`. Those are positive controls of the legs, not mutations of production.


.. _spaces-trial-test-evidence:

Numerical evidence: which rows a mutation of the derivation reddens
-------------------------------------------------------------------

`[M]` 2026-12-07 (``python -O``, text edits of a copy of ``trial_test.py`` loaded under another module name, the class getter ``pair_class`` of ``_pair_probe.py`` pointed at the copy; 41
collected rows over ``test_trial_test_twelve_cells.py``, ``test_trial_test_witnesses.py``, ``test_trial_test_trace_summand.py``, ``test_trial_test_invariants.py`` and
``test_coarse_balance_toy.py``; the unedited copy reddens 0 rows). The eight rows that verify :eq:`spaces-trial-test-derived` are ``test_twelve_cells``, ``test_round_trip``, ``test_moment_and_ordinate_layouts``, ``test_zero_d_residual_is_the_trial``,
``test_index_sets_differ_on_a_label``, ``test_trace_summand_residual_derives``, ``test_kinds_of_the_four_roles`` and ``test_a_sum_of_different_label_sets_constructs``; the four legs
of the coarse-balance law are ``test_pairing_importance_source``, ``test_pairing_response_flux``, ``test_trial_mass`` and ``test_energy_balance_equation``.

.. list-table::
   :header-rows: 1
   :widths: 40 18 18 24

   * - Mutation of the derivation
     - Rows red, of 41
     - Of the 8 rows of the derivation law
     - Coarse-balance legs red, of 4
   * - ``node_tested`` emptied (both spaces)
     - 12
     - 5
     - 2
   * - ``riesz`` dropped (both spaces)
     - 12
     - 5
     - 2
   * - residual derived from ``trial.dual()``
     - 18
     - 8
     - 4
   * - ``dual`` dropped on the residual
     - 17
     - 7
     - 4
   * - functional derived from ``test.dual()``
     - 10
     - 5
     - 1
   * - node set ``{spatial}`` in place of the given one
     - 15
     - 7
     - 2

The rows that remain green under a mutation are the ones the mutation cannot move: for instance the functional mutation leaves the residual-only trace row green, and
the two ``riesz`` mutations leave the kinds row green, since ``riesz`` keeps the kind. Three of the eight rows of the derivation law, ``test_zero_d_residual_is_the_trial``,
``test_index_sets_differ_on_a_label`` and ``test_kinds_of_the_four_roles``, redden under neither of the two mutations that change only ``riesz`` (``node_tested`` emptied, ``riesz``
dropped): they see the ``dual`` half of the derivation. The other five see both.


.. _spaces-trial-test-refused:

What was tried and refused
--------------------------

Each refusal has a structural reason, and none is refused for its size. The enumeration, the setter, deriving the test from the trial and the order-free walk also have a
counterexample that can be checked in the tree; the recursion is refused as a second spelling of equal value (8 of 8 comparisons, :ref:`spaces-trial-test-law`); the two placements
that were not built are refused on their reasons alone.

* **A per-label enumeration of testing kinds.** The pair first carried a map from each label to a ``Testing`` value (tested at the node, or by integrals). A formless label
  admits one value (``riesz`` refuses to node-test it: the gate ``test_a_node_label_on_a_formless_slot_is_riesz_s_refusal``), so on it the entry could only be refused, and on a
  formed label an enumeration of two values is membership in a set. The datum is the set of node-tested labels, and an entry exists only where there is something to choose.
* **A law that sets the chart.** "Read a node-tested label in the density chart and any other in the integrated chart", as an assignment instead of a flip, is refuted by the
  moment layout (:ref:`spaces-trial-test-meaning`): the trial's ``harmonic`` slot is ``(MEASURE, INTEGRATED)`` and tested by integrals, and the functional it determines is
  ``(FUNCTION, DENSITY)``, which no absolute rule "integrated off the nodes" reproduces.
* **Deriving the test from the trial.** A test could be the trial with its kinds flipped, with no second datum. It cannot, because the index sets under a label are free: the
  gate ``test_index_sets_differ_on_a_label`` builds a pair with 5 trial points and 3 test points on one label, and the residual then has shape ``(3,)`` and the functional shape ``(5,)``.
  What does follow the trial is the kinds, which the third invariant checks; the machinery that would return the
  tree of labels and kinds of a space (a variance skeleton), so that a pair is built with the test's kinds derived and a mismatched pair cannot be spelled, is the named
  machinery of the walk's scope boundary.
* **A per-leaf recursion for the derived sum.** Refused as a second spelling of the one call, with equal values (8 of 8 comparisons, :ref:`spaces-trial-test-law`).
* **An order-free walk.** Comparing the labels of a leaf as sets would admit a pair whose trial and test list the same labels in different slot orders, and a contraction of
  their coordinate arrays axis by axis would pair mismatched labels; it would also set one notion of "the same tree" for the summands (a sequence) beside another for the
  slots (a set). The pair compares label sequences on both arms. `[M]` 2026-12-07 (the method and the 41 rows of the previous section): comparing the slot labels of a leaf as sets reddens
  exactly the row ``[2 the test's slots permuted]`` of ``test_each_invariant_reddens_when_removed``, and comparing the summand labels as sets reddens exactly the row ``[1 the test's
  summands in another order]``.
* **Where transport reads the four spaces.** Three placements were weighed. (A, built) a class of ``transport`` that holds the pair and reads its four members under transport's
  names. (B, refused) the same class declared an annex of the concept table with the existing role class as the head of ``four``: the declaration is chosen to keep the concept
  table's tool quiet and says nothing true about the code. (C, refused) no class, with production reading ``problem.trial_test.residual_space``: production would spell
  transport's four spaces in the pair's structural names, and the pair's domain reading would live nowhere.

**First got wrong.**

.. dropdown:: The per-label enumeration and the stored derivation
   :color: muted

   The first design stored a ``testing`` map keyed by label and carried a per-summand path for the key; the trial of the S\ :sub:`N`, diffusion and zero-dimensional problems has every label in one
   (kind, chart) across the summands that hold it (:ref:`spaces-trial-test-limits`), which made the path a second spelling of the label key. The
   second design kept the map as an enumeration of two values; its formless entries could only be refused, which exposed that the information was a set. The derived spaces were
   first stored with ``compare=False``; they take the dataclass default now, since a flag with no observable consequence was not worth writing.


.. _spaces-trial-test-limits:

Limits at the tip, and gotchas
------------------------------

**Limits.**

* No hub reads the pair. `[M]` 2026-12-08 (``git grep -nE 'FourSpaces|TrialTest' -- orpheus``): outside the two defining modules the references are the ``:class:`` role in the
  docstring of ``frame_faces.test_space`` and the one in the docstring of ``DualPairing.right``, and the one import of either name is ``four_spaces.py``'s import of ``TrialTest``; the concept table page names both classes. The
  S\ :sub:`N`, diffusion and homogeneous hubs do not declare a pair, and ``FourSpaces`` has no consumer.
* The two pairing verbs of ``FourSpaces`` (``importance_source`` and ``response_flux``) have no production caller (:ref:`spaces-pairing-sites`).
* One set of labels serves the whole sum: a pair cannot test one label by nodes in one summand and by integrals in another. `[M]` 2026-12-07, over the full-field space of an
  S\ :sub:`N` problem (four configurations: ``level_symmetric(4)`` and ``product(4, 4)``, each with diamond difference and with linear discontinuous, built by
  ``angular_full_field_space`` of ``tests/gates/transport/_phase_space_cases.py``), of a diffusion mesh and of a homogeneous problem, the trial's ``(kind, chart)`` of a label is the
  same in every summand that holds the label: 21 of 21 (problem, label) rows (16, 3 and 2). `[R]` One set is therefore enough for the spaces production builds; the reading is of
  the trial's cells and not of a method's choice of test, which no production module poses.
* ``_walk`` carries ``SCOPE-BOUNDARY[guard]``: the machinery it stands for is the verb on spaces that returns the variance skeleton, and its revisit clause is the typed operator
  built on the pair (the next consumer of the pair) or a second consumer of the skeleton; its default arm retires when the summand type narrows to the two arms.
* The coarse-balance law has no production merge to verify it against (the toy's helper is the independent rule); the partition-merge operator and the group condensation are
  machinery production should own.

**Gotchas.**

* A ``str`` for ``node_tested`` is refused with a ``TypeError``, also when it is a label of one letter.
* A node-tested label on a formless slot is ``riesz``'s refusal and the pair adds none; an energy label can never be node-tested.
* The residual equals ``test_space(frame)`` only where no label is node-tested (and only on a moment layout, where the test is ``test_space(frame).dual()``): the name
  ``test_space`` is the test basis's coefficient space, and equality with the pair's residual is the identity :math:`V^{**} = V` of the dual. On the moment layout of the
  derivation above with ``harmonic`` node-tested, the residual is ``(MEASURE, DENSITY)`` and differs from ``test_space(frame)``.
* The label set is read once. A pair is frozen, so a different ``node_tested`` is a different pair, unequal to the first.
* The derived space of a sum keeps a carrier only where no label of ``node_tested`` is held: with a held node-tested label the derived sum carries the empty carrier, whatever the
  sum's carrier was (:ref:`spaces-trial-test-law`).

**Where it is verified.** ``tests/gates/numerics/w1/test_trial_test_twelve_cells.py`` (the twelve cells and the round trip), ``test_trial_test_witnesses.py`` (the ordinate
and moment layouts, the zero-dimensional pair, index sets), ``test_trial_test_trace_summand.py`` (a trace summand), ``test_trial_test_invariants.py`` (the three invariants, the
parse, equality), ``test_coarse_balance_toy.py`` (the coarse-balance law on a toy) and ``tests/gates/transport/w1/test_four_spaces.py`` (``FourSpaces``).


.. _spaces-production-typing:

Production declares the pair, and the energy window closes
==========================================================

Two questions that the sections above leave open are answered together, because each needs the other. The first is which space tests the residual of a method: the three
hubs allocate a flux, and none of them said so. The second is what a formless slot does to a pairing: the energy slot has no form, the walk of the metric skipped it, and a
pairing or a norm taken on a space with such a slot returned a number that no form defined. The two meet in one object, the space of nodal functions on the factors of a
space (the test space of a nodal method) and the Euclidean completion of that space (the space on which the form is defined), and the verbs that mint them are the two halves
of one design. This section states what the tree does. The pair, its three invariants and its four names are :ref:`spaces-trial-test`; the Riesz legs are
:ref:`spaces-riesz-legs`; the counting-measure argument is :ref:`spaces-counting-measure-theorem`; the dual pairing is :ref:`spaces-pairing`.

**In brief.**

* The test space of a nodal method is one verb of the space, :meth:`~orpheus.numerics.space.FunctionSpace.functions`: in each slot's Klein orbit the element
  ``(FUNCTION, DENSITY)``, with the subquotient that element carries (:eq:`spaces-test-space-verb`). It forgets the variance it is asked on and is idempotent.
* ``SNProblem``, ``DiffusionMesh`` and ``HomogeneousProblem`` each declare ``four_spaces``: the pair of the space the solver allocates the flux on with its nodal-function test
  space, and the labels tested at their nodes, which are method knowledge (:eq:`spaces-production-pair`).
* ``flat_on(x, L)`` and ``sharp_on(x, L)`` refuse a formless label in ``L``, and so do ``flat``, ``norm`` and ``inner_product``, which reach them. ``apply_metric`` and
  ``apply_inverse_metric`` are permanent partial verbs that pass the formed labels, and the readers of the partial form are the readers of the completion
  (:eq:`spaces-formless-refusal`).
* The completion (``euclidean()``, ``counting()``, ``completed(on=)``) is realised on both arms, keeps the carrier, and is memoised (:eq:`spaces-sum-completion`).
* The norm of a field is the norm of the completion on the stored coordinates, ``Field.l2``, and the one verb ``euclidean_norm`` of the base space spells it for every
  member class (:eq:`spaces-completion-norm`).
* The contraction of the space's form with a second operand has one body, :func:`~orpheus.numerics.space.contract` (:eq:`spaces-contraction-one-body`), and ``HilbertMetric.pairing``
  is retired.
* The reaction rate's covector is the integral pulled back through the multiplier of the cross section, by the one primitive
  :func:`~orpheus.numerics.operator.integral_pullback_covector` that the oriented current of a face also calls.

.. _spaces-test-space:

The test space of a nodal method is one verb of the space
---------------------------------------------------------

**What the test space is.** A method that tests its residual at nodes (collocation) or by integrals (a cell balance) tests it against functions on the nodes of each axis of
the trial space :math:`V`. The space of those functions is :math:`\operatorname{fn}(V)`: the same factors as :math:`V`, in each formed slot the variance
``(FUNCTION, DENSITY)`` (a function holds values, and a value at a node is a density), and in each formless slot ``FormlessVariance.FUNCTION``. It is the space of N08's hand
rule (``fn3`` of ``tests/gates/numerics/w1/_pair_probe.py``), and the only ruled precedent for a trial slot born ``(MEASURE, INTEGRATED)`` is the moment layout of
:ref:`spaces-trial-test-meaning`, whose test slot is ``(FUNCTION, DENSITY)`` as well.

**The orbit and the subquotient.** The Klein four-group generated by ``dual`` (kind and chart flipped) and ``riesz`` (chart flipped) acts simply transitively on the four
formed variances of a slot, so each formed slot has exactly one ``(FUNCTION, DENSITY)`` element. On a formless slot the orbit is the slot and its dual, and the element is
``FormlessVariance.FUNCTION``. A subquotient is relative to the chart: ``Factor.dual`` and ``Factor.riesz`` both dualise it. The element therefore carries the subquotient that the
density chart reads, ``Factor._density_partner()``: the input's on a density slot and its dual on an integrated one.
:meth:`Factor.functions <orpheus.numerics.factor.Factor.functions>` is that map on one slot, and
:meth:`FunctionSpace.functions <orpheus.numerics.space.FunctionSpace.functions>` is its per-factor extension, realised on a tensor space through ``_flip`` and on a direct sum through the
sum's ``_flip``, by the one per-summand label rule below, a partial flip that installs no carrier (:ref:`spaces-direct-sum`).

.. math::
   :label: spaces-test-space-verb

   \operatorname{fn}(V) \;=\; \operatorname{riesz}_{L}\bigl(V^{*}\bigr),
   \qquad
   L \;=\; \{\, s \text{ formed} \;:\; \text{the slot } s \text{ of } V^{*} \text{ reads INTEGRATED} \,\},
   \qquad
   \operatorname{fn}\bigl(V^{*}\bigr) \;=\; \operatorname{fn}(V) \;=\; \operatorname{fn}\bigl(\operatorname{fn}(V)\bigr).

The first equality says that the test space is the Riesz image of the dual on the labels where the dual reads integrated (``V.dual().riesz(on=L)``); the second says that the verb
forgets the variance it is asked on, because it picks one element of an orbit; the third is idempotence. The verb keeps labels, shapes and axes slot by slot. The gate rows
(``tests/gates/numerics/w1/test_test_space_verb.py``) check the three laws on the hand spaces of ``_pair_probe.py``, on the trace summand of ``test_trial_test_trace_summand.py``,
on a space with a spatial slot ``INTEGRATED`` as the moment layout, and on a slot that is integrated with a non-whole quotient, which is the fixture on which the density partner
and the kept subquotient differ.

`[M]` ``archivist_probe2.py`` (a probe run from outside the repository, ``orpheus.__file__`` printed first), on the three production bulk spaces (the SN bulk, the diffusion bulk, the 0-D
pose): ``V.functions() == V.dual().riesz(on=L)`` is True on 3 of 3, ``V.functions().functions() == V.functions()`` on 3 of 3, and ``V.dual().functions() == V.functions()`` on 3
of 3; ``L`` reads ``['angular', 'spatial']`` on the SN bulk and ``['spatial']`` on the other two.

**Why ``trial.dual().riesz(on=formed)`` is not the rule.** The expression equals the verb on SN, so it was never what chose the production spelling there. It is not the rule, because it reads the formed labels where the law reads the labels that read INTEGRATED in the dual. On the diffusion trace the
angular slot is a moment slot ``(MEASURE, INTEGRATED)``: ``trial.dual().riesz(on=formed)`` gives it the test variance ``(FUNCTION, INTEGRATED)``, against the moment layout of the
trial/test section, whose test slot is ``(FUNCTION, DENSITY)``. The rule is the verb, which does not care how the trial was written. The rebuild by hand from ``Factor``
(``_pair_probe.with_kinds``) is not the production spelling either: it exists for the tensor arm only and spells the variance by hand at each caller.

**The constructor that derives the test.** :meth:`TrialTest.nodal <orpheus.numerics.trial_test.TrialTest.nodal>` ``(trial, node_tested)`` is the pair of ``trial`` with
``trial.functions()`` as the test: the rule "the test space of a nodal pair is the trial's ``functions()``" is numerics knowledge and is spelled once, on ``TrialTest``, and the three hubs
call it (`[M]` ``git grep -n "TrialTest(\|TrialTest\.nodal(" -- orpheus``: 3 calls of ``TrialTest.nodal``, one per hub, and no other construction of a ``TrialTest`` in ``orpheus/``; the census row of ``tests/gates/cross_method/w1/test_production_pair.py`` carries a planted control). The pair built this way is legal exactly when the trial is a space of measures on every label, because the kinds of
``trial`` and ``trial.functions()`` are opposite there. The general constructor still takes any pair, among them the hand-built pairs of N08's fixtures, so ``_walk`` stays its
guard (:ref:`spaces-trial-test-checks`): its ``SCOPE-BOUNDARY[guard]`` comment names the door ``TrialTest.nodal`` and the revisit condition, the typed operator ends of W2, and
the tag word does not change.

.. _spaces-production-hubs:

The three hubs declare the pair
-------------------------------

Each hub holds a ``cached_property`` ``four_spaces`` returning ``FourSpaces(TrialTest.nodal(trial, node_tested))`` (:ref:`spaces-trial-test-four`), with ``trial`` the space the solver allocates the flux on and
``node_tested`` the labels that the method tests at their nodes. The tested labels are method knowledge, so each hub declares them.

.. math::
   :label: spaces-production-pair

   H.\mathtt{four\_spaces}.\mathrm{pair} \;=\; \bigl(V_H,\ \operatorname{fn}(V_H),\ N_H\bigr),
   \qquad
   N_{\mathrm{SN}} = \{\text{angular}\},
   \quad
   N_{\mathrm{diffusion}} = N_{\mathrm{0D}} = \varnothing ,

with :math:`V_H` the hub's flux space and the identity law ``hub.four_spaces.pair.trial is <that space>`` (identity, not a cell equality): ``full_field_space`` for ``SNProblem`` and
``DiffusionMesh``, ``space`` for ``HomogeneousProblem``.

* **SN: collocation at the ordinates.** The angular slot is tested at its nodes; the spatial slot is tested by cell integrals and the energy slot by group amounts. The hub spells the
  set from the label of its angular axis, not from a string literal.
* **Diffusion: nothing is node-tested.** The hemispheric slot of a trace is a moment slot, tested by integrals as the moment layout is; the spatial slot is tested by cell integrals.
* **0-D: nothing is node-tested.** The spatial slot is the quotient point, tested by its cell integral.

**The law of the residual's chart.** On a formed node-tested label the residual space reads ``(MEASURE, DENSITY)``; on every other label it reads ``(MEASURE, INTEGRATED)``. The
earlier wording "the residual equals the trial except on ``spatial``" is false: on ``slab_ld_p1`` the label ``spatial_moment`` and on ``2d_ld`` the label ``moments`` are not node-tested, and
there the residual is ``(MEASURE, INTEGRATED)`` against a trial that is ``(MEASURE, DENSITY)``. The restated law holds on the five SN problems of the cross-method fixtures, the diffusion
slab and the 0-D pose, and no cell violates it (``test_production_pair.py``, clause (vi): 7 of 7 spaces). With the test fixed at ``(FUNCTION, DENSITY)`` by the verb, the residual's cells depend
on ``node_tested`` and on formedness alone, so the clause checks the verb and the declared set on seven spaces and not the trial.

**The cells.** Each cell is ``(kind, chart)`` with M, F the kinds ``MEASURE`` and ``FUNCTION``, and D, I the charts ``DENSITY`` and ``INTEGRATED``; a formless cell is a ``FormlessVariance`` and
reads ``(M, I)`` or ``(F, D)``. The SN pair on the three leaves of ``slab_dd_p1`` (the bulk and the two traces) reads, on each leaf and each of its labels, the table of
:ref:`spaces-trial-test-table`; the diffusion and 0-D pairs read as follows. `[M]` ``archivist_probe2.py``: SN 36 of 36 cells (3 leaves times 4 spaces times 3 labels) and the diffusion
slab 32 of 32 cells agree with the tables below, and the 0-D pose 8 of 8; the diffusion table reads the same on every leaf that holds the label.

.. list-table:: The diffusion pair (``node_tested`` empty), per label; the bulk holds ``energy`` and ``spatial``, a trace holds ``angular``, ``energy`` and ``spatial``
   :header-rows: 1
   :widths: 24 24 24 28

   * - space
     - ``angular`` (trace)
     - ``energy``
     - ``spatial``
   * - flux (``trial``)
     - (M, I)
     - (M, I)
     - (M, D)
   * - source (``residual_space``)
     - (M, I)
     - (M, I)
     - (M, I)
   * - importance (``test``)
     - (F, D)
     - (F, D)
     - (F, D)
   * - response (``functional_space``)
     - (F, D)
     - (F, D)
     - (F, I)

.. list-table:: The 0-D pair (``node_tested`` empty), per label
   :header-rows: 1
   :widths: 40 30 30

   * - space
     - ``energy``
     - ``spatial``
   * - flux
     - (M, I)
     - (M, D)
   * - source
     - (M, I)
     - (M, I)
   * - importance
     - (F, D)
     - (F, D)
   * - response
     - (F, D)
     - (F, I)

With nothing node-tested the 0-D table is the SN bulk table without the ``angular`` column. The set :math:`\{\text{spatial}\}` would make the source and response spatial cells read
``(M, D)`` and ``(F, D)``, which is not the method: the 0-D slot is the quotient point and is tested by its integral.

**What the three fixtures do not cover.** The SN literals are those of the slab ``slab_dd_p1`` (diamond difference, P1); the other four SN problems and the two linear-discontinuous
trace labels are read as a law, not as a literal.

.. _spaces-formless-window:

The energy window closes: what refuses, and where the raise sits
----------------------------------------------------------------

**What refuses.** A form is needed to be applied. A selected label whose slot is formless (an energy slot, whose form is ``NoForm``) is refused by ``flat_on(x, L)`` and ``sharp_on(x, L)``;
whole-space ``flat`` is ``flat_on`` over every label, so it refuses on a space with a formless slot, and ``norm`` and ``inner_product`` refuse through the one body of the contraction
(:ref:`spaces-one-contraction`), because the contraction applies the forms of every slot to its first operand. ``riesz(on=L)`` refuses for the same reason, a chart is changed through a
form. The message is one for the three doors, built from the verb that raised: it begins ``<verb> is not defined: ``, names the slots, and ends
``complete the formless slots with euclidean()``. `[M]` ``archivist_probe1.py`` on the SN bulk: ``V.flat_on(x, ["energy"])`` raises
``flat_on is not defined: the slots ['energy'] have no form; complete the formless slots with euclidean()``. The fragment ``riesz is not defined`` that the earlier gates pin is
unchanged.

**One predicate and one raise.** The refusal is not a guard written at each verb. ``riesz`` already refused a selected formless label with its own predicate; the refusal of
``flat_on`` and ``sharp_on`` is the same predicate, so it is spelled once, in :meth:`TensorSpace.formed_labels_in <orpheus.numerics.space.TensorSpace.formed_labels_in>` ``(on, verb)``: it
parses the selection (the one parse of a label collection, ``None`` being every slot) and returns it, or raises the one ``ValueError`` keyed on the verb. ``riesz``, ``flat_on`` and
``sharp_on`` call it, and a selected formless label has one predicate and one ``raise`` in ``numerics/`` (gate ``test_production_refusals.py``, the ``ast`` clause).

**The partial verbs.** ``apply_metric`` and ``apply_inverse_metric`` are permanent partial verbs: on a tensor space each is ``flat_on`` (respectively ``sharp_on``) over the formed labels,
so the formless slot carries the counting form of weight one and they do not refuse. This is a fact of the algebra and not a debt: the Riesz legs apply ``apply_metric``, and the
counting form on a formless slot is the law the next paragraphs state. On a direct sum the two verbs keep their summand-wise bodies, each summand answering from its own slots.

**The readers of the partial form are the readers of the completion.** On every space :math:`V` (measured on the three production bulk spaces; on a sum by its summand-wise definition,
`[R]`), ``apply_metric``, ``apply_inverse_metric``, ``metric_diagonal``, ``rank``, ``positive``, ``negative`` and ``kernel_basis`` of :math:`V` are those of the completion
:math:`E(V)`, the space with the counting form in every formless slot. The partial form is not a third object: it is the form of the completion read under :math:`V`'s name. ``flat``,
``inner_product`` and ``norm`` mint or claim :math:`V`'s own form (a ``Covector`` of ``V.dual()``, a scalar of :math:`V`'s inner product) and so refuse; the readers say that they
read the completion's form. `[M]` ``archivist_probe4.py``: the seven readers equal those of ``V.euclidean()`` on 3 of 3 production bulk spaces, 21 of 21 readings (arrays compared with ``array_equal`` on one seeded draw).

.. math::
   :label: spaces-formless-refusal

   \flat_L,\ \sharp_L \text{ are defined} \iff L \subseteq \operatorname{formed}(V);
   \qquad
   G_V \;=\; \flat_{\operatorname{formed}(V)},
   \quad
   G_V^{+} \;=\; \sharp_{\operatorname{formed}(V)},
   \quad
   \operatorname{reader}(V) \;=\; \operatorname{reader}\bigl(E(V)\bigr),

where :math:`\flat_L` is ``flat_on`` over the labels :math:`L` and :math:`\sharp_L` its inverse faces, :math:`\operatorname{formed}(V)` the labels whose slot carries a form, and
:math:`\operatorname{reader}` any of the seven readers above. The order of refusals on ``norm`` is fixed: ``_require_positive`` reads ``negative`` first (which does not refuse), then
the formless refusal comes through the contraction, so a formless space that is also signed gives the positivity message (issue #706) and a formless positive space the formless one.

**What the counting-measure theorem says now.** The paragraph of :ref:`spaces-counting-measure-theorem` that read "the energy metric is :math:`G_E = I`" stated a form against a slot that
has none. What the theorem gives is a Riesz pair without a form: the energy factor's ``form`` is ``NoForm``, a flux component is an amount and a cross-section component is an
average, and they pair with weight one (:ref:`spaces-formless-identification`). The identity matrix is the form of the completion, not of the formless space.

**Where the raise does not sit, and why.** Three placements were measured and refused.

* **At** ``TensorSpace._metric_on`` **(the earlier ruling's site).** Refused for "one raise for the formless block": ``_whole_metric`` is ``_metric_on`` over every label, so five readers (``negative``,
  ``positive``, ``metric_diagonal``, ``rank``, ``kernel_basis``) would refuse on every production bulk space, 15 of 15 cells (3 spaces times 5 readers; the specification's probe ``draft/probe_whole_metric.py``). Those five are the readers of the
  law above, and they are the reading of ``apply_metric``. The fact it establishes: the selection of labels is where the refusal belongs, because it is the only place that knows the labels were asked for.
* **A raising walk** (the first wording of the refusal). Refused for "the walk stops skipping": ``_metric_on`` pads the unselected slots with ``NoForm()``, so a walk that raises on a blank block
  also refuses ``flat_on`` over the formed labels, on 3 of 3 production bulk spaces.
* **``_whole_metric`` as the metric of the formed labels.** Refused for "the five readers must not refuse": it moves ``rank`` and ``metric_diagonal`` on formless slots (a blank block counts its
  size in ``rank`` and is skipped in the diagonal), which a bit-identical step cannot do.

.. _spaces-formless-identification:

The energy slot's form, and the Riesz legs
------------------------------------------

``RieszLeg(WHOLE.at(V))`` has codomain ``V.dual()`` and applies the whole identification's ``lower``, which is ``apply_metric``, which on a formless slot maps a measure to a function with weight one. That counting form is legitimate where the
two legs meet, in the adjoint :math:`\sharp \circ \operatorname{dual} \circ \flat`, because the formless parts of the two legs are each other's inverse: the adjoint along a formless slot is
the coordinate transpose (the Banach dual map). The two arithmetic lines of the leg call the pair's ``lower``, which on the whole arm is ``space.apply_metric``; a raising leg is the leg at the dual space, whose metric is the pseudo-inverse form, so ``apply_inverse_metric`` is not called, and ``apply_metric`` is itself ``apply_form_on`` over the formed labels (one body with the label arm's),
so pointing the legs at ``flat_on`` would spell the same call twice. No ``ELEGANCE-DEBT`` tag is written, because the counting form is a law and not a debt (the counting-measure identification of :ref:`spaces-counting-measure-theorem`).

.. math::
   :label: spaces-adjoint-formless-slot

   \bigl(A^{\dagger}\bigr)_{\text{along a formless slot } s} \;=\; \bigl(A^{\mathsf T}\bigr)_{s},
   \qquad
   \flat_s = \sharp_s = \mathrm{id} \ \text{ on } s \text{ (weight one)} .

The law is stated for the composite, not for a leg, and it has two witnesses. An ``ast`` census of ``orpheus/`` finds 3 leg constructions, 2 inside
``AdjointOperator`` and 1 in the leg's own law (``RieszLeg._adjoint``), so no production code reads a leg alone; and ``.H`` of the energy-bearing 0-D isotropic scattering operator of the homogeneous problem, taken along the energy index, equals the coordinate transpose divided by the weights
within :math:`2 (n + k) \varepsilon` (``test_the_adjoint_along_energy_is_the_coordinate_transpose``); the ``.H`` of the ``FissionOperator`` of ``slab_dd_p1`` has the exchanged ends and returns a typed ``FullField``
(``test_the_typed_door_of_the_flux_sum_adjoint``, both in ``tests/gates/cross_method/w1/test_riesz_legs_under_the_refusal.py``). The two legs are held to the hand product of the
formed factors' diagonals within :math:`2 k \varepsilon` (:math:`k` the number of formed factors, the bound of two association orders of :math:`k` roundings), the weights read from the fixture's own
quadrature and cell volumes.

.. _spaces-completion:

The completion: both arms, one carrier
--------------------------------------

**The family.** ``completed(on=L)`` replaces the forms of the slots of ``L`` by the counting form; ``euclidean()`` is ``completed`` over the formless labels, ``counting()`` over every label
(:ref:`spaces-tensor-of-factors`). The three are declared on the base :class:`~orpheus.numerics.space.FunctionSpace` and realised on both arms; ``sharp_on`` and ``functions`` are declared there too.
`[M]` ``archivist_probe1.py``: ``len(FunctionSpace.__abstractmethods__)`` reads 26 on this tree (the 21 of the pairing unit, and ``sharp_on``, ``completed``, ``counting``, ``functions``, ``_make_euclidean``).
``euclidean_norm`` is concrete on the base. ``euclidean()`` is memoised as ``dual()`` is, one ``cached_property`` on the base (``_euclidean``) that each arm fills through its ``_make_euclidean``, so
``V.euclidean() is V.euclidean()`` and ``V.euclidean().euclidean() is V.euclidean()`` (a completion has no formless slot left); `[M]` ``archivist_probe2.py``, 3 of 3 production bulk spaces for both.

**A completion changes the form of each slot and nothing else, so it keeps each axis's index set and the carrier.** The carrier of a space is the section of its coordinate chart (:ref:`spaces-direct-sum`): a completion that dropped it
would mint no member, and ``zeros()`` would raise on a completed sum. The tensor arm's ``completed`` already kept it; the sum builds its three completions with
``carrier=self.carrier``, and a completion that changes no summand is the sum itself. What a completion keeps of an axis, its nodes, its support, its kind and its layout, and
what it drops, the claims of a measure, is :ref:`spaces-axis-completion`; that a completion which re-declared an axis from its shape alone minted a carrier that its own door refuses is ERR-131
(:doc:`/theory/verification/error_catalog`).

.. math::
   :label: spaces-sum-completion

   E\Bigl(\bigoplus_{l} V_l\Bigr) \;=\; \bigoplus_{l} E(V_l),
   \qquad
   \operatorname{carrier}\bigl(E(V)\bigr) \;=\; \operatorname{carrier}(V),
   \qquad
   E\bigl(E(V)\bigr) \;=\; E(V),

and likewise for ``counting`` and for ``completed(on=L)``, which acts on the summands that hold a label of :math:`L`.

**A carrier mints on the space it is handed.** A completion is a different space, so a carrier that ignored the space it was handed and built on a closed-over space would mint members of the
original space inside the completion. Two carriers did: the full-field carrier of SN (it closed over the problem and built its zero field on the problem's own space) and the carrier of ``Composite.space``,
the sum every ``FullField`` reports as its ``.space`` (it rebuilt the composite's own blocks), which the first census, keyed on the name ``composite_mint``, missed. Every primal mint now builds on the handed space: the SN
carrier through ``_zero_full_field(problem, space)``, the diffusion carrier, the carrier of ``Composite.space`` (``Composite._posed_on`` binds each block to the summand of the handed space that has its label), the ray's
field space, the coupled sums and the codomain of a system restriction (the parent's mint on the parent with the selected summand replaced by the summand of the handed space, the selected system taken; the guard and the body read the parent's ``has_zero``). `[M]` The census by construction site (``CarrierSpec(``, ``composite_mint(`` and ``carrier=``
under ``orpheus/``) reads every primal mint on the handed space; the gate reads each completion of the two hubs' sums and of ``x.space`` of a member minted by each
(``test_the_hub_sum_and_the_space_of_its_member_mint_their_completions_own_members``, ``E.member(c).space == E``: the two full fields only, not every sum the builders reach), and the builders' composites and restriction codomains (``test_mb6_a_completion_mints_its_own_members``), and
``E.coordinates_of`` refuses a member of :math:`V` (``test_sum_completions_production.py``). The one exception is the three dual mints (the two builders' dual mints of the coupled sum and the restriction's, which selects the parent's), whose zero lives on the primal space (issue #633, the strict xfail
``test_mb4_a_dual_coupled_member_lives_on_the_dual``); ``composite_mint`` states it. The space of a ``CoupledField`` (``x.space`` of a coupled member) is built with no carrier, so its completions mint nothing: `[M]` ``E.member(c)`` on the completion of ``x.space`` refuses on 2 of 2 coupled
members (the slab and the sphere); it is the shape of the ``FullField.space`` carrier above, one level up, and it is not repaired here: it is issue #790, and a strict xfail row (``test_mb7_a_coupled_member_space_mints_its_completions_members``) pins the refusal.

**One per-summand label rule for the verbs that take labels, summand-wise bodies for the others.** The verbs that take labels, ``flat_on``, ``sharp_on``, ``dual(on=)``, ``riesz(on=)`` and
``completed(on=)``, read the one rule ``labels & s.factor_labels()`` for each summand ``s``, spelled once (``DirectSumSpace._held``); `[M]` the ``ast`` census of ``numerics/direct_sum.py`` reads
one spelling of the rule (``test_sum_completions.py``, positive controls: a copy with a second spelling reads 2). The verbs that take no labels, ``apply_metric``, ``apply_inverse_metric``,
``euclidean``, ``counting`` and ``functions``, are summand-wise: each summand answers from its own slots. No ``formed_labels`` is minted on a sum, because a label can be formless in one summand and formed
in another: ``DirectSumSpace.of_pairs((("a", V), ("b", V.euclidean())))`` is constructible, its label ``energy`` is formless in ``a`` and formed in ``b``, and a union set would hand ``energy`` to ``a`` where
it is formless. (The sum's ``apply_metric`` and ``apply_inverse_metric`` keep their ``_cut`` door, so a typed element is still admitted and the result keeps its class; ``flat_on`` of a sum refuses a
typed element.) On the production sums this does not arise (0 of 5 labels formed in one leaf and formless in another over the seven production spaces, the specification's formedness probe), and the law above is stated for the general sum.

.. _spaces-the-completion-norm:

The norm of the completion
--------------------------

The norm that a consumer wants of a field on a space with a formless slot is the norm of the Euclidean completion on the stored coordinates, :math:`\iota_V : V \to E(V)` being the identity on the
stored coordinates (the energy amounts of a flux and the counting norm of the groups):

.. math::
   :label: spaces-completion-norm

   \lVert x \rVert_{E} \;=\; \sqrt{\bigl\langle \iota_V x,\ \iota_V x \bigr\rangle_{E(V)}},
   \qquad
   \iota_V = \text{the identity on stored coordinates, realised by } V.\texttt{coordinates\_of}.

**One verb spells it.** ``Field.l2`` is ``self.space.euclidean_norm(self)``, and the diffusion solver's two norms are ``space.euclidean_norm(x)`` on the full-field sum. The home of the composition is the
base verb :meth:`FunctionSpace.euclidean_norm <orpheus.numerics.space.FunctionSpace.euclidean_norm>` and not the member class, because the member classes of the two arms differ: a leaf member is a
``Member`` (whose subclasses are ``Field`` and ``Covector``), while a sum's member is a ``Composite`` or a ``CoupledField``, which are not ``Member`` and carry no ``l2``; putting the norm on the member would
spell it again on each class and at each consumer. The body is ``E.norm(E.member(self.coordinates_of(x)))`` with ``E = self.euclidean()``. No class ``e_V`` is minted: the map is the identity on stored
coordinates, one realisation with an identity morphism, and ``coordinates_of`` is the door that already performs it; the earlier statement that the map is an object of the algebra is restated as the
composition of ``V.coordinates_of`` with the completion's admission. This covers ``iteration.py`` (``leaf.l2``) and ``angular_residual.py`` (``.l2``) without editing them.

**The completion's own member.** The completion is another space and refuses a member of :math:`V`, so ``E.norm`` is handed ``E.member(coordinates)``: a bare array reaching a pairing from production is
the one thing the typed-member spy (``tests/gates/cross_method/test_production_pairs_typed_members.py``) forbids, and the first body of the verb, which handed a bare array to the completion's norm,
reddened it. The inclusion is spelled as the construction of the completion's member from the coordinates, the identity morphism of the type-or-property rule made explicit at the one site where a
typed argument is needed. Refused: exempting the verb in the spy (it loosens a pairing gate to fit a body).

**No verb for the inclusion, until a second consumer.** The map :math:`V \to E(V)` is spelled at one production site, so it has no name; the trigger for naming it is a second production consumer, which the
weighted-norm re-points would be (the 12 consumers of ``metric_diagonal`` that compute a weighted norm by hand are not re-pointed here).

**Bit identity and cost.** The norm of the completion equals the norm the old chain returned, byte for byte, on every call of the readings recorded at the build: 600 of 600 distinct ``l2`` calls (200 each of
``sn``, ``cross_method`` and ``cp``), 9 of 9 distinct diffusion sums and 10 of 10 seeded draws on the two full-field sums (the build and amend reports of the unit, ``build/build_report.md`` and
``amend/amend_report.md``; recorded by the builder, not re-run by the documentation pass); the solver readings, 4975 of 4975 hashed readings (the two ``k`` values, the flux bytes, the rates and the
increment-norm histories of ``IterationRecord``) over five cases, are byte-equal to the base commit (``review/qa_N11a.md``). Cost: ``l2`` per call, minimum of 15 interleaved repeats of 200 calls, SN bulk member
53.0 us before the typed member and 54.0 us after; SN full field 182.8 us against 254.1 us, diffusion full field 171.4 us against 240.7 us; the wall time of ``tests/gates/sn/test_solution_read.py`` is 7.81 s at
the base and 7.2 to 7.4 s after (``build/build_report.md``).

**The dual of a sum has no typed norm.** ``euclidean_norm`` on the dual of a sum raises (the dual of a sum mints no member, issue #788) where the base ``norm`` returned a number: 0 of the 5 production
consumer sites of ``l2`` and ``euclidean_norm`` reach it (`[M]` an ``ast`` pass over the 411 files of ``orpheus/``: 2 calls of ``euclidean_norm``, ``diffusion/solver.py`` lines 633 and 634, both on ``mesh.full_field_space``, a primal sum, and 3 reads of the ``l2`` property, ``numerics/iteration.py`` line 808 and ``transport/residuals/angular_residual.py`` lines 172 and 178, each on a field of its own primal iterate, residual or source; the body of ``l2``, ``numerics/field.py`` line 377, is the definition and not a consumer; the 0 is read from those sites, not run). It is not repaired here, because the missing machinery is #788's (the carrier of the dual of a sum); no guard and no bare-array fallback is added. The same
missing carrier is why the typed dual leg and the typed timed leg of the admission row of ``test_face_carrier.py`` read bare coordinates (the floor of that row is 3 times 33 and not 2 times 2 times 33).

.. _spaces-one-contraction:

The contraction has one body
----------------------------

The contraction of a form with a second operand is one function, :func:`~orpheus.numerics.space.contract`, on admitted coordinates: ``float(np.sum(values * coordinates))``, numpy's sum of the elementwise
product. ``Covector.evaluate`` calls it after its own admission, and the tensor arm's pairing step ``_pair(a, b)`` calls it on ``flat_on(a, every label)`` and ``b``, with no admission of its own, so each operand is admitted once
(the admission counts of ``test_face_carrier.py`` are 2 and 1). The inner product of two members of a tensor space is therefore the contraction of the forms of every slot applied to the first with the
second, and the sum's pairing stays the left-to-right sum of its summands' pairings, which is the definition of the direct sum's form (:eq:`spaces-direct-sum-pairing`); a flat re-spelling of the sum's pairing
moves a value by one ULP.

.. math::
   :label: spaces-contraction-one-body

   \langle x, y \rangle_V \;=\; \operatorname{contract}\bigl(\flat_{\text{every label}}\,x,\ y\bigr),
   \qquad
   c(y) \;=\; \operatorname{contract}\bigl(c,\ \operatorname{coordinates}(y)\bigr) \ \text{ for a covector } c \text{ of } V^{*} .

``HilbertMetric.pairing`` had the second body and is retired; ``numerics/metric.py`` holds the forms and not the pairing, and the reasons for this spelling (the bit-identity contract of
:ref:`spaces-metric-one-spelling` and the single source of the adjoint) live in the docstring of ``contract``. Refused: ``_pair`` as ``self.flat(a).evaluate(b)``, which admits each operand twice (the admission
row then reads 4 and 3 against 2 and 1), and a ``flat`` re-spelling of the sum's pairing (above). The ``ast`` census of ``numerics/`` for the product-and-sum ``np.sum(<a> * <b>)`` reads 7 bodies in 5 files before the unit;
the gate's clause reads the four files it names (``space.py``, ``direct_sum.py``, ``metric.py``, ``pairing.py``) and excludes the coordinate sums of ``posing.py`` (issue #751), of
``kernel_projection_gauge.py`` and of ``quadrature/rules_sphere.py``, which are sums of hand weights and not the contraction of a space's form (``test_one_contraction_body.py``).

.. _spaces-rate-pullback:

The reaction rate is the integral pulled back through the multiplier
--------------------------------------------------------------------

The tree already says what a cross section is: ``transport/fields/_coefficient_role.py`` calls it a coefficient, the symbol of a zeroth-order operator, :math:`M[\Sigma]`. The rate is
:math:`r(\phi) = \langle 1, M[\Sigma]\phi\rangle_V`, so its covector is the integration covector pulled back through the multiplier,

.. math::

   c \;=\; M[\Sigma]^{\mathsf T}\!\int_V \;=\; \Sigma \odot \textstyle\int_V \;\in\; V^{*},

a covector of ``V.dual()`` that touches neither ``flat`` nor ``DualPairing``, so the refusal does not reach it (``integral`` is not a refusing verb). The mint is
:func:`~orpheus.numerics.operator.integral_pullback_covector` ``(op)``, the specialisation to the integral of the one body of the pullback, :func:`~orpheus.numerics.operator.pullback_covector` ``(op, c)``: for a bound operator :math:`T` and a covector :math:`c` admitted by the dual of its
codomain, the body is :math:`T^{\mathsf T} c`, a covector of the dual of its domain whose value on :math:`x` is :math:`\langle c, Tx\rangle_{\mathrm{codomain}}`; the specialisation is :math:`T^{\mathsf T}\!\int_{\mathrm{codomain}}`, whose
value on :math:`x` is :math:`\langle 1, Tx\rangle_{\mathrm{codomain}}`. Its two callers are :func:`~orpheus.numerics.trace.oriented_current_covector` (:math:`T` the retraction against the face form,
:ref:`bc-trace-structure`) and ``IntegratedReactionRate._pullback`` (:math:`T` the multiplier of the cross section, or of the cross section with the importance folded in). The pullback has one body, ``pullback_covector``, with one raw
``Covector`` mint and one comment about issue #783, and its specialisation reads ``.integral`` once and calls the body once (``test_production_consumers.py``, the clause on the pullback), and the rate module holds one construction of ``MultiplicationOperator``,
0 reads of ``integral``, 0 constructions of ``Covector``, 0 of ``DualPairing``, 0 calls of ``.flat(``, 1 call of the primitive and 2 calls of ``_pullback``.

**Why the mint is raw.** No single typed call spells it. The dual arrow of the multiplier applies to a coordinate array of :math:`V` and refuses the typed integral of its own codomain (issue #783):
``M.dual().apply(V.integral)``, ``M.H.apply(V.integral)`` and ``M.dual().apply(V.dual().member(V.integral.values))`` each raise ``ValueError`` ("is not a member of") on 3 of 3 cross-section spaces. So the covector is
minted on ``domain.dual()`` directly from the dual arrow applied to the integral's coordinates, which is the one precedent of the tree (the oriented current), now one body. The raw mint retires with #783.

**Bit identity.** The covector equals the earlier spelling ``V.flat(Σ)`` byte for byte on the readings recorded by the amender (74 of 74: the covector, the rate, the adjoint rate and the folded covector on 3 method
fixtures times the production field and 5 seeded draws, and the 2 face-current covectors of SN; positive control: the primitive scaled by one plus two to the minus fifty reads 0 of 74 equal,
``amend/amend_report.md``). `[M]` ``archivist_probe3.py``, on the production cross sections of the three methods (the fission production of the SN and diffusion slabs, the 0-D pose's field): the covector's
bytes equal ``Σ.values * V.integral.values`` on 3 of 3, its space is ``V.dual()`` on 3 of 3, and the rate and the adjoint rate agree with the hand product sum
:math:`\sum \Sigma\,\int_V\,\phi` (with the importance folded first) to relative difference 0.0 on 3 of 3 (one seeded flux and importance each; the adjoint draw is signed).

**The importance folds into the coefficient.** The adjoint-weighted bilinear :math:`\langle \varphi^{*} \odot \Sigma, \phi\rangle_V` multiplies the density, never the carrier: the folded coefficient is
a copy of the cross section with values ``V.coordinates_of(adjoint) * Σ.values``, and its multiplier is pulled back by the same primitive. The importance is a ``ScalarFlux``, not a cross section; the
folded field is typed ``CrossSectionField`` because ``MultiplicationOperator.coefficient`` is annotated ``CrossSectionField`` (``multiplication_operator.py``), narrower than its mathematics (any multiplier
field on :math:`V`). `[M]` recorded fact, with its measurement (``amend/adjoint_fold_bytes.md``, tip ``bb62e93c1``, 3 method fixtures times 5 seeded draws of a pair importance and flux, 15 draws; the importance
alternates positive and signed): the two-multiplier spelling :math:`M[a]\,M[\Sigma]` (the importance applies last) gives the adjoint rate 15 of 15 byte-equal to today's fold, and :math:`M[\Sigma]\,M[a]` gives it
10 of 15 byte-equal, the other five moving by up to :math:`1.2 \times 10^{-15}` relative (a few units in the last place), because the two association orders differ. A ``ScalarFlux`` coefficient is not refused at run
time (0 raises on 15 of 15 draws); the refusal is the static annotation. The fold stays as it is, because a bit-identical step forbids a moved value; whether a multiplier coefficient is any field on :math:`V` or only a
cross section is a question of the coefficient typing and is not decided here.

**Where the class lives.** ``IntegratedReactionRate`` composes a multiplier with the integral, so it sits above the operators; the per-cell functional ``ReactionRateFunctional``, which
``transport/operators/fission.py`` and ``isotropic_transfer.py`` consume, sits below them. The specification expected no import cycle between the two; it was wrong: the pullback constructs a
``MultiplicationOperator``, and the operators import ``ReactionRateFunctional``, so keeping both in one module reddened
``test_every_package_module_graph_is_acyclic_but_the_listed_cycles``. ``IntegratedReactionRate`` therefore lives in its own module, :mod:`orpheus.transport.integrated_reaction_rate`, with no re-export and no entry in
``_OPEN_INTRA_PACKAGE_CYCLES``. The adjoint arm of ``evaluate`` has no production caller (0 calls of ``.evaluate(...adjoint=...)`` in ``orpheus/``); the gate holds it.

.. _spaces-production-refused:

What was tried and refused
--------------------------

Each refusal carries its structural reason; the placements of the raise are in :ref:`spaces-formless-window`, and the candidates for the pullback in :ref:`spaces-rate-pullback`.

* **``test = trial.dual().riesz(on=formed labels)`` as the rule.** Refused for "how the test space is spelled": it equals the verb on SN and so was never what chose the helper, and on the diffusion trace's
  moment slot it gives ``(FUNCTION, INTEGRATED)`` against the moment layout's ``(FUNCTION, DENSITY)``. The fact it establishes: the rule is a function of the factors, not of how the trial was written.
* **``Factor.functions()`` with the subquotient kept.** Refused for "the verb keeps the slot's data": a subquotient is relative to the chart, and the kept one fails the verb's own law on an integrated
  quotient slot (the kept subquotient reads ``Sub{0,2,3}`` against the law's whole over ``{1}``) and fails ``V.dual().functions() == V.functions()`` on the trace summand. No production value moves (0 of 70 production
  trial slots, over 5 SN problems, the diffusion slab and the 0-D pose, every leaf and label, is formed, integrated and non-whole), so the defect lived in the verb's law and in the gate's wording.
* **A law that sets the chart ("a node-tested label is density, any other integrated").** Refused for the residual: it fails on the moment labels of the linear-discontinuous SN problems
  (:ref:`spaces-production-hubs`).
* **A sum-level ``formed_labels``, and the sum's ``apply_metric`` as ``flat_on(x, formed_labels)``.** Refused for "one label set for the sum": formedness is per leaf, a mixed sum is constructible, and
  ``DirectSumSpace.flat_on`` refuses a typed element, so the re-spelling would break the door of the typed-element rows.
* **Two realisations of the sum's ``functions``** (a rebuilt sum of the summands' results, and ``_flip``). Refused: ``functions`` is the per-factor map of ``_flip``, and the rebuilt sum is for the three completions,
  which must carry the sum's carrier. The fact it establishes: a completion keeps the carrier, a flip into a different space installs none.
* **``Field.l2`` as the home of the completion's norm, with a second spelling on the sum's member classes.** Refused: a sum's member is not a ``Member`` and carries no ``l2``, so the composition would be spelled on
  each class and at each consumer.
* **A class** ``e_V`` **for the map into the completion.** Refused: the map is the identity on stored coordinates, one realisation with an identity morphism, and ``coordinates_of`` is the door that performs it.
* **``flat_on(formed)`` in the Riesz legs.** Refused: the legs act through the pair's ``lower``, whose whole arm is ``apply_metric``, which is itself ``apply_form_on`` over the formed labels.
* **An** ``ELEGANCE-DEBT[energy-absent]`` **tag.** Refused: no such tag exists in the tree (0 of 3173 tracked files outside the specification), and the window is two refusals with a permanent partial verb beside
  them, with the counting form a law.
* **``DualPairing(V, formed)`` at the reaction rate, and a re-mint of the cross section on the function space.** Refused for "the pairing of the cross section with the flux": the partner of that pairing is the
  function space and not :math:`V`, and it rejects production's typed flux on 15 of 15 draws; and a re-mint would invent a third reading of the cross section beside its typing on :math:`V` and its coefficient
  role. The fact it establishes: the cross-section field is typed on the flux space and read as a coefficient; its re-typing is not this unit's.
* **A free ``verb`` for the inclusion into the completion.** Refused until a second production consumer exists.
* **The raise at** ``_metric_on`` **and a raising walk.** See :ref:`spaces-formless-window`.

**First got wrong.**

.. dropdown:: The first bodies of the verbs that the tree refuted
   :color: muted

   The first body of ``euclidean_norm`` handed a bare coordinate array to the completion's norm; the typed-member spy of the cross-method gates forbids a bare array reaching a pairing
   from production, and one SN eigenvalue solve reddened it, so the body builds the completion's own member. The first design of the SN full-field carrier ignored the space it was handed, so the
   completion of the full-field sum minted members of the original space; the carrier now builds on the handed space. The first placement of the refusal, at ``_metric_on``, reddened five readers on every
   production bulk space. The first rule of the residual's chart, "equal to the trial except on ``spatial``", failed on the moment labels of two SN problems. The first plan for the rate placed
   ``IntegratedReactionRate`` beside ``ReactionRateFunctional`` on the claim that the two form no import cycle; the module-graph gate refused.

.. _spaces-production-limits:

Limits at the tip, and gotchas
------------------------------

**Limits.**

* Two operands are bare accumulators: the (n,2n) rate of the production rate and of the k-eigenvalue (``np.zeros(ng)`` filled in place by the writer, then minted beside the covector). Their typing waits for a
  unit that may move values (#793): the pullback of the integral through the (n,2n) operator moves the value by one unit in the last place on 1 of the 7 SN cases measured (:ref:`spaces-operands-born-typed`). The per-group production and the
  stored state of ``HomogeneousResult.read`` are born typed.
* The completion of a sum admits by arity and label what its coordinate door refuses, and the dual of a sum mints no member: the first is issue #787's (the second door of a sum) and the second is issue #788's (the carrier of the dual of a sum), and the unit does not lean on them.
* ``tests/gates/numerics/_euclidean_pairing.py`` reads coordinates through ``to_flat`` and not through ``coordinates_of``: through ``coordinates_of`` the dual of a sum refuses a primal composite on 24 of 160 composite reads, while
  the 136 admitted reads agree in bytes (``amend/amend_report.md``).
* The 12 production consumer calls that compute a weighted norm by hand from ``metric_diagonal`` (an ``ast`` census of ``orpheus/``: 14 calls named ``metric_diagonal`` or ``diagonal_metric``, 2 of them the delegations inside the definitions) read the completion's form through the readers of the law above; they are not re-pointed here, and their list is the body of the weighted-norm issue of the unit.
* The cost of the typed norm: an SN full-field ``l2`` is 254.1 us against 182.8 us before, the diffusion full field 240.7 us against 171.4 us (``amend`` and ``build`` reports; the 650,019 ``leaf.l2`` calls of the eight
  directories of the runtime census sit in the source iteration, and the wall time of one SN gate file did not move).

**Gotchas.**

* ``V.euclidean()`` is another space: a member of :math:`V` is not a member of it, and the completion's norm refuses it. A pairing on a formless space is posed on the completion with its own members, or on
  coordinates (``V.coordinates_of``).
* ``flat_on(x, ["energy", <a formed label>])`` refuses: the refusal is on any selected formless label.
* ``apply_metric`` of a space with an energy slot does not refuse and ``flat`` does: the first is the reading of the completion's form, the second claims the space's own form.
* A test that restored a patched class attribute by assignment left a shadow on the subclass for the rest of the process and made a later patch on the base never fire (the order-dependent red of the
  typed-member spy; :doc:`the evidence page of the V&V anti-patterns </development/evidence/vv-anti-patterns>` (AP39)).

**Where it is verified.** ``tests/gates/cross_method/w1/``: ``test_production_pair.py`` (G11a, ``spaces-production-pair``), ``test_riesz_legs_under_the_refusal.py`` (G11b), ``test_production_consumers.py`` (G11c),
``test_production_refusals.py`` (G11d), ``test_sum_completions_production.py`` (G11f, production rows) and ``test_one_contraction_production.py`` (G11g, production rows);
``tests/gates/numerics/w1/``: ``test_test_space_verb.py`` (G11e, ``spaces-test-space-verb``), ``test_sum_completions.py`` (G11f) and ``test_one_contraction_body.py`` (G11g). The marker names the equation each
gate asserts: ``spaces-production-pair`` on G11a, ``spaces-test-space-verb`` on G11e, ``spaces-formless-refusal`` on the refusal rows of G11b, G11c and G11d, and ``spaces-completion-norm`` on the completion-norm
rows of G11c and G11d. The laws :eq:`spaces-sum-completion`, :eq:`spaces-contraction-one-body` and :eq:`spaces-adjoint-formless-slot` are asserted by G11f, G11g and the adjoint rows of G11b, and 10 rows carry
a ``verifies`` marker for them (`[M]` ``git grep -c 'verifies("<label>"' -- tests``, summed over the files): 5 for ``spaces-sum-completion`` (3 in ``numerics/w1/test_sum_completions.py``, 2 in
``cross_method/w1/test_sum_completions_production.py``), 3 for ``spaces-contraction-one-body`` (2 in ``numerics/w1/test_one_contraction_body.py``, 1 in ``cross_method/w1/test_one_contraction_production.py``) and 2 for
``spaces-adjoint-formless-slot`` (``cross_method/w1/test_riesz_legs_under_the_refusal.py``).


.. _spaces-pairing:

The dual pairing of a space with its derived partner
====================================================

Two spaces pair when one is the other's partner under a choice, label by label, of the leg that contracts them. Before this section a pair of spaces had no value of its own:
:ref:`spaces-trial-test` derives four spaces and names two legs (the form leg and the canonical leg), and the contraction itself was spelled wherever a rate was read.
:class:`~orpheus.numerics.pairing.DualPairing` (concept ``pairing`` of the concept table, :doc:`/architecture/concept_table`) is that value: the pairing of a space ``left`` with the
space its own form leg derives from it, over a set ``on`` of factor labels. It is mathematics and names no neutron, so it lives in ``numerics``, after ``space`` in the order of the
concepts.

**Labels used in this section.** The unit's specification (W1 of the ontology chart, unit N09) names the four production contractions HP3, HP4, HP6 and HP10 (the numbers are its table of
contraction sites) and the two coordinate sums HP1 and HP2; it numbers the rows of its gate table, and "row N" below is that row (the files that hold the rows are listed in
:ref:`spaces-pairing-evidence`). A mutant (M, V, A, F, S, Q, D, E, N followed by a number) is one text edit of the production code that a gate row must redden; the table of
:ref:`spaces-pairing-evidence` lists them. ON09-U1 to U3 are the three rulings of the user of 2026-12-07 that this section records (the sites, the integrated factor, the singular-slot guard);
R1 to R17 are the unit's own rulings of the same day. ``trial3`` and ``fn3`` are the three-label test fixtures of the trial/test section (an angular, an energy and a spatial axis). The
instruments that produced the numbers (the mutation driver, the bit-identity plugin, the probes) are working files of the unit under ``scratch/ontology/w1/open/N09/`` and are not tracked: the
repository holds the gate rows and the mutation names, and a number is reproduced by re-running the row or by re-writing the named edit.

**In brief.**

* ``DualPairing(left, on)`` holds two fields. The partner is **derived**, ``right = left.riesz(on=on).dual()``, and is not a field (:eq:`spaces-pairing-derived`).
* The value is ``covector(x).evaluate(y)``, with ``covector(x) = left.flat_on(x, on)`` held as a covector of ``right.dual()`` (:eq:`spaces-pairing-value`). A label in ``on`` pairs
  through the form of its factor, a label outside ``on`` by the plain coordinate sum, and an integrated factor named in ``on`` pairs through the inverse of the form.
* A pair that does not pair cannot be written: there is no second space to disagree with the first, so there are no invariants to check and no order of checks.
* The four production reaction-rate contractions are ``covector.evaluate(member)``. ``DualPairing`` is constructed in production in exactly two places, the verbs of
  :class:`~orpheus.transport.four_spaces.FourSpaces` (:ref:`spaces-pairing-sites`).
* The unit adds ``flat_on`` to the direct sum, so the pairing has no arm test; both arms take coordinates, never a typed element.
* What is not enforced is stated, not implied (:ref:`spaces-pairing-refused`).


.. _spaces-pairing-object:

What the pairing holds, and why the partner is derived
------------------------------------------------------

``DualPairing`` is a frozen dataclass of two fields.

.. list-table::
   :header-rows: 1
   :widths: 18 26 56

   * - Member
     - Type
     - Meaning
   * - ``left``
     - ``FunctionSpace``
     - The space of the first operand. Either arm.
   * - ``on``
     - ``frozenset[str]``
     - The factor labels paired through the form. Any collection is accepted and normalised by the space algebra's one parse of a label collection
       (:meth:`FunctionSpace.factor_labels_in <orpheus.numerics.space.FunctionSpace.factor_labels_in>`): a ``str`` is a ``TypeError``, a label the space does not hold a ``KeyError``.
       The set may be empty.
   * - ``right``
     - ``FunctionSpace``
     - Derived (a ``cached_property`` evaluated once in ``__post_init__``): the partner. It is not a field.
   * - ``covector(x)``
     - ``Covector``
     - The covector of ``right.dual()`` whose values are ``left.flat_on(x, on)`` (``x`` read to coordinates first).
   * - ``p(x, y)``
     - ``float``
     - ``covector(x).evaluate(y)``: one statement.

.. math::
   :label: spaces-pairing-derived

   P \;=\; \bigl(\mathrm{riesz}_{N}\,L\bigr)^{*} \;=\; \mathrm{riesz}_{N}\bigl(L^{*}\bigr),

with :math:`P` the partner ``right`` (for ``left`` the test space it is the residual space :math:`\mathcal R` of :eq:`spaces-trial-test-derived`), :math:`L` the space ``left``, :math:`N` the set ``on`` and :math:`\mathrm{riesz}_N` the chart flip through the form on the slots labelled in :math:`N` (the notation of
:eq:`spaces-trial-test-derived`). The second equality is the Klein law of the four variance maps (``riesz(on).dual() == dual().riesz(on)``, :ref:`spaces-factor`): ``dual`` flips the
kind and the chart of a slot and ``riesz`` the chart alone, so the two compositions flip the same things in the other order. The two legs are the two textbook identifications of a space with its dual: the canonical pairing of :math:`V^{*}` with :math:`V` is the
evaluation of a functional on a vector (:cite:`Lee2018` Ch. 2, "Raising and Lowering Indices", p. 26), and the form leg is the Riesz identification of :math:`V` with :math:`V^{*}` through the
form (:cite:`Kreyszig1978` §3.8, Theorem 3.8-1, p. 188), the map :ref:`spaces-riesz-legs` builds.

.. implements:: spaces-pairing-derived
   :by: orpheus.numerics.pairing.DualPairing.right

   **Implemented by** ``DualPairing.right``, which writes the first spelling; the second is the one ``TrialTest.__post_init__`` writes for its residual space.

**Why the partner is derived.** A pairing of two spaces given as two stored fields admits pairs that do not pair: a second space whose slots are not the flip of the first's, whose
trees differ, whose kinds agree. Each such defect needs an invariant, a message and a place in an order of checks, and an invariant is a guard that a derivation makes unnecessary. With
the partner a function of ``(left, on)`` the defect cannot be spelled: `[M]` 2026-12-07, on the 32 production moment spaces, ``Spanned``, ``Ann`` and dense heads, singular heads, the flux sum
and its four spaces, each with its dual (328 cases, the prototype reading of the unit's e report), the two spellings of the partner construct and agree on 328 of 328, with 0 refusals, and 0 of 128 valid pairs are unconstructible
under the derived form; and on ``trial3`` against its dual, with ``N`` each subset of the formed labels, ``DualPairing(test, N).right == TrialTest(trial, test, N).residual_space`` and
``DualPairing(trial, N).right == functional_space`` on 8 of 8 (`[M]` 2026-12-08, the claim verification). The set ``on`` is also what every consumer already holds: ``on = pair.node_tested`` gives the importance's partner (the source)
and the response's partner (the flux) on 13 of 13 pairs, and on a direct sum the one set applies to every leaf where the label exists (uniform over the leaves on 6 of 6 and 16 of 16
pairs; the 6 of 6 is a weak reading, since every leaf of those pairs carries the same labels), which is the rule ``riesz(on=)`` and ``dual(on=)`` already have (law L6 of the unit's specification, wave W1 of the ontology chart).

**The relation to** ``TrialTest.residual_space``. The pair of :ref:`spaces-trial-test` derives its residual space as ``test.dual().riesz(on=node_tested)`` and the pairing derives its partner
as ``left.riesz(on=on).dual()``: one derivation in two word orders, equal by the Klein law. Hence ``DualPairing(test, N).right == TrialTest(trial, test, N).residual_space`` and
``DualPairing(trial, N).right == functional_space``. The law is witnessed by row 2 of the unit's gates (``test_pairing_object.py``, 64 cases of the population, and its control that the
partner depends on the label set) and by rows 16 and 17 (``importance_source().right == source``, on the real flux sum and on two ``FourSpaces``). The two derivations are not merged, because
the class of a member follows the carrier of the space (``CarrierSpec``, W3, `#707 <https://github.com/deOliveira-R/ORPHEUS/issues/707>`_) and the two spellings are one space reached by two words. Over the
Klein population (64 ``(space, on)`` cases): on a tensor space with a non-empty ``on`` (16 cases) ``right.member`` is a ``Covector`` and the other spelling's member a plain ``Member``; with ``on`` empty
(8 cases) the two spellings are one space and mint a ``Covector`` on 4 and a ``Member`` on 4; a direct sum refuses either mint on 40 of 40; and ``right.dual().member`` is a ``Member`` on 20 of the 24 tensor
cases and a ``Covector`` on the 4 with ``on`` empty (row 1b gates the whole population as a dictionary equality). That is why ``covector`` mints its element with the raw
``Covector(values=, space=)`` constructor: the space's own ``member`` mints a ``Covector`` on 8 of 16 tensor cases and refuses on 27 of 28 sum cases (one ``FullField``), so the raw mint is the one
mint for every case until the carrier follows the space.

**What the value is, in words.** The first operand lives in ``left``. Its covector is ``left.flat_on(x, on)``: the forms of the slots in ``on`` applied to ``x`` in slot order (the one body
of the forward walk of the form, which ``flat``, ``apply_metric`` and the pairing call). The second operand lives in ``right``; ``right.dual()`` is where the covector lives, and
``evaluate`` asks the dual's primal (``right``) whether ``y`` is a member, so a member of another space of the same shape is refused (:ref:`spaces-pairing-refused`).


.. _spaces-pairing-law:

The law on each kind of factor
------------------------------

.. math::
   :label: spaces-pairing-value

   \langle x, y\rangle_{L,N} \;=\; \bigl(T_N\,x\bigr)\cdot y \;=\; \sum_{i} \bigl(T_N\,x\bigr)_i\, y_i, \qquad
   T_N \;=\; \bigotimes_{\ell} T_\ell, \qquad
   T_\ell \;=\; \begin{cases} G_\ell & \ell \in N \text{ and the slot is in the density chart},\\[2pt]
   G_\ell^{+} & \ell \in N \text{ and the slot is in the integrated chart},\\[2pt] \mathbb I & \ell \notin N,\end{cases}

the tensor product taken in slot order (the bracket :math:`\langle x, y\rangle_{L,N}` is defined by this equation; it is not the inner product :math:`\langle x, y\rangle_V` of the metric of one space), :math:`\mathbb I` the identity on a slot, :math:`G_\ell` the form of the slot, :math:`G_\ell^{+}` its inverse face (the inverse of a nonsingular form, the pseudo-inverse of a diagonal
one, the pseudo-inverse of a singular dense head) and :math:`x` and :math:`y` the coordinates of the two operands. The derivation of the three cases is one sentence each.

**A formed factor in** ``on``. ``left`` has the slot in some kind and chart; ``right`` has it with the kind flipped and the chart kept (``riesz`` flips the chart, ``dual`` flips kind and chart). The two operands are in
one chart, so they pair through the form, :math:`\sum_i w_i x_i y_i` on a diagonal form of weights :math:`w` for densities (the form leg of :ref:`spaces-trial-test-object`).

**An integrated factor in** ``on``. The same two operands in the integrated chart pair through the inverse of the form, :math:`\sum_i x_i y_i / w_i`: an integrated coordinate is the density times
its form weight, so the amount pairs with the amount through the reciprocal weight. The same holds for a dense or a singular form: with :math:`c = G u` and :math:`c' = G u'` the integrated coordinates of two densities
:math:`u, u'`, :math:`c^{\mathsf T} G^{+} c' = u^{\mathsf T} G G^{+} G\, u' = u^{\mathsf T} G\, u'` because :math:`G G^{+} G = G`, so the value is the density pairing of the two amounts
whatever the kernel (the operands lie in the range of :math:`G`). ``flat_on`` computes this face, so the pairing reads it with no second body. A factor
whose form is singular reads the pseudo-inverse and the value does not move with the representative of the subquotient (`[M]` 2026-12-07: 0 of 1600 representative changes of either
operand on ``Diag(1, 2, 3, 4)`` over ``V/Coord{3}``, both kinds and both charts). The inverse-form leg is part of the law at the tip: the first design refused it
(:ref:`spaces-pairing-refused`).

**A factor outside** ``on``. ``right`` has the slot in the opposite chart, so the two coordinates pair by the plain sum with no form, :math:`\sum_i x_i y_i`. This is the canonical leg, and it is
the only leg a formless slot (an energy axis) has: a formless label named in ``on`` is refused by ``riesz`` with its own message (row 3), and the pairing adds none.

**The integral law.** Let :math:`e` be a space, :math:`N` the set of formed labels on which :math:`e` is in the density chart, and :math:`L = \mathrm{riesz}_N(e^{*})`
(on every formed slot :math:`L` is in the density chart). Then

.. math::
   :label: spaces-pairing-integral-law

   \mathrm{covector}_N\bigl(\mathbf 1_L\bigr) \;=\; \langle \mathbf 1, \cdot\rangle_e ,

the covector of the unit function :math:`\mathbf 1_L` of :math:`L` is the integration covector of :math:`e` (``e.integral``), bytewise. It is the statement that integrating is pairing with the constant one, in the
chart each slot is written in, and it holds on formed spaces as well as on a formless energy axis. The condition on :math:`N` is part of the law: for :math:`L = \mathrm{riesz}_N(e^{*})` the partner is
:math:`e` for every :math:`N`, so a condition "the set for which the partner is :math:`e`" selects nothing, and the covector equals ``e.integral`` only where :math:`L` is in the density chart on the formed slots.
`[M]` 2026-12-08, the claim verification, six spaces (``trial3``, ``fn3``, the angular slot as measure and as function in the density chart, the spatial slot as measure in the density chart, the
angular slot as measure in the integrated chart) with every subset :math:`N` of the formed labels, 16 cases: the partner equals :math:`e` on 16 of 16 and the covector equals ``e.integral`` bytewise on 6 of 16,
the 6 being those whose :math:`N` is the density-chart set above (the law as first written, with :math:`N` any set whose partner is :math:`e`, would have claimed 16). Row 9 builds exactly those cases:
``on = e.formed_labels`` on seven fixtures (the energy spaces of 2, 4 and 421 groups, ``trial3``, ``fn3``, the angular and the spatial slot alone), all in the density chart on the formed slots. The mutants that
scale the covector (M8) or put it in the wrong space (M16) redden row 9 on all 7 fixtures; the mutants that drop the partner derivation or the form leg redden it on the formed fixtures only: M1 and M17 on 4 of 4, M15 on 2 of 4 (`[M]` 2026-12-08, the claim verification's second pass).

.. implements:: spaces-pairing-value
   :by: orpheus.numerics.pairing.DualPairing.covector

   **Implemented by** ``DualPairing.covector`` and ``DualPairing.__call__``; the body of the form's walk is ``TensorSpace.flat_on`` and ``DirectSumSpace.flat_on``, and the contraction is
   ``Covector.evaluate``, the one body of the canonical contraction that the four sites and the pairing reach.

.. implements:: spaces-pairing-value
   :by: orpheus.numerics.space.TensorSpace.flat_on

.. implements:: spaces-pairing-value
   :by: orpheus.numerics.direct_sum.DirectSumSpace.flat_on

.. implements:: spaces-pairing-value
   :by: orpheus.numerics.space.Covector.evaluate

.. implements:: spaces-pairing-integral-law
   :by: orpheus.numerics.pairing.DualPairing.covector

**The direct sum's arm.** :class:`~orpheus.numerics.direct_sum.DirectSumSpace` has ``flat_on`` since this unit: it applies each summand's ``flat_on`` to the summand's block with the labels of
``on`` intersected with the summand's own factor labels (a summand does not hold every label: a trace summand has no spatial slot, a bulk summand has no face label), over the
coordinate cut of the sum (``_cut_coordinates``, the cut ``apply_metric`` makes of coordinates; ``flat_on`` refuses a typed element at its own door and reads the admitted coordinates, so it does not go through ``_act``). So the pairing treats a sum as the one packed sum of its leaves' pairings and has no arm test (row 15 gates that the module holds
no ``isinstance`` door; the ``FunctionSpace`` base declares ``flat_on`` abstract, and the count of abstract members is 21: the 20 of the first design less ``inner_product``, which the base now spells once, and plus the two steps of the pairing, ``_admit`` and ``_pair``, that each arm implements and from which the base builds ``inner_product`` and ``norm``). Rows 11 and 12 pin the packing: the value on a sum is one packed
summation over the whole flat chart, and a per-summand Python sum would differ in bytes; a one-summand sum pairs as its leaf.

**Both arms take coordinates.** ``flat_on`` acts on arrays: a typed element is refused by ``require_coordinates`` (:func:`orpheus.numerics.space.require_coordinates`) with the message
``flat_on takes coordinates (an array), not a typed Member``, and a caller reads the coordinates through the space (``coordinates_of``, ``leading_coordinates_of``) first, as
``DualPairing.covector`` does. The contract is one refusal on both arms (row 10, one test per arm): without it the tensor arm would reach an array coercion and fail with a shape
message, while the sum arm would read a typed element's blocks.

**Hand oracles.** The law is verified against values built from the weights typed by hand (``W`` on a density slot, ``1/W`` on an integrated one, 1 outside ``on``), with no space method in the
oracle. `[M]` 2026-12-07 (qa read, ``review/qa_p1_oracle.py``, ``python -O``): a three-slot space ``angular(4) ⊗ energy(3, formless) ⊗ spatial(3)`` with the energy slot in the middle and the formed spatial slot last, 32
kind and chart assignments × 4 sets ``on`` × 50 draws: the value is off the hand sum by more than 1e-14 relative on 0 of 6400 draws, worst 4.2e-16; the partner's kind and chart
is wrong on 0 of 384 slot readings. A sum of a bulk summand with a trace summand holding fewer labels, with integrated trace leaves: 0 of 300 off the hand oracle over ``on`` in
``{angular}``, ``{spatial}``, ``{angular, spatial}``, and the partner equals the sum of the leaf partners on 3 of 3. Dense and singular frame heads, against :math:`G = \Phi^{\mathsf T}\operatorname{diag}(w)\Phi`
built from the rule and its pseudo-inverse (GL4 at degree 3 and 5, a folded (4, 4) rule at degree 2 and a Lebedev rule of 7 points at degree 3, each as the head, its ``riesz`` and its ``dual``): worst relative 1.4e-15 over 100 draws each,
12 of 12 configurations, and the unit's own row 25 gates the same Gram oracle at 1e-13 relative to the absolute sum.


.. _spaces-pairing-sites:

The sites: four contractions, two verbs, two tagged sums
--------------------------------------------------------

**The four contractions are** ``covector.evaluate(member)``. The unit's ruling (the user, 2026-12-07) is that a contraction is spelled by its covector, whose ``evaluate`` is the one body, and
that ``DualPairing`` is the pairing with a form leg, which is ``flat_on`` followed by that body. At the four sites ``on`` is empty, so the pairing is bytewise ``covector.evaluate(member)``
(`[M]` 200 of 200 draws on each of two site spaces, HP6's bulk space and HP10's energy space, the elegance read of the unit; the other two sites hold one operand and equal ``integral``); a ``DualPairing`` there would be a wrapper round the same call.

.. list-table::
   :header-rows: 1
   :widths: 26 36 38

   * - Site
     - Contracts
     - Spelling
   * - ``SNSolver.compute_production_rate`` (HP3 of the gates)
     - the (n,2n) group rates with the integral over energy, added to the fission production
     - ``energy.integral.evaluate(energy.member(n2n_rate))``, ``energy = problem.bulk_space.sub("energy")``
   * - ``SNSolver.compute_keff`` (HP4)
     - the (n,2n) emission with the integral over energy, in the net-removal denominator
     - ``energy.integral.evaluate(energy.member(emission_n2n))``
   * - ``Solution.read`` of a ``FluxIntegral`` (HP6)
     - the cell integrals of the weight (a covector of the bulk space) with the scalar flux
     - ``phi.dual().member(integrals).evaluate(self.scalar_flux)``, ``phi = problem.bulk_space``
   * - ``HomogeneousResult.read`` of a ``FluxIntegral`` (HP10)
     - the group weights with the group flux
     - ``pullback_covector(spatial, pose.sub("energy").dual().member(weights)).evaluate(self.outcome.state)``, ``pose = _pose_space(mixture)``, ``spatial = AxisRetractionOperator.of(pose, "spatial")``

.. _spaces-operands-born-typed:

Which operand is typed: the producer types it
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

An operand is typed when the member the site hands to ``evaluate`` is the one its producer minted, so that ``evaluate``'s membership leg compares the covector's primal with a space that came from somewhere else. A mint beside
the covector (``energy.member(<bare accumulator>)``) takes both spaces from the same expression, so the leg compares a space with itself and the only live check is the shape. Two of the four operands are typed by their
producer. At ``Solution.read`` (HP6) the flux is the stored ``ScalarFlux``, a member of ``problem.bulk_space``; a flux of another space of the same shape is refused (the behavioural leg of the pairing-site gate, ``test_pairing_sites.py``). At
``HomogeneousResult.read`` (HP10) the operand is the stored state of the outcome, a ``ScalarFlux`` on the pose that the solve built and the outcome checks against its posing's domain at construction (a real ``raise``, which ``python -O`` keeps); the covector is
the weight pulled back through the retraction along the spatial axis (``pullback_covector``), taken from ``_pose_space(self.mixture)``, the function the solve poses with. The membership leg therefore guards the stored state
against replacement by a state of another space (a state on another energy factor and a state on another spatial slot are both refused); it does not compare two derivations. The value is the integral of the weight against the
state over the pose, :math:`\langle m\otimes w, \psi\rangle`, which on the 0-D pose (point weight 1) is :math:`\sum_g w_g\varphi_g`, byte for byte (`[M]` 200 of 200 draws at 2 and at 4 groups; 24 of 24 ``read`` readings of the 0-D problems, against the tree before the unit).

The per-group production returned by ``SNSolver.compute_group_production_rate`` is born a member of the energy factor of the bulk space: ``MaterialMesh.integrate_per_group`` is the retraction along the spatial axis applied to
the density and minted on its codomain (byte-equal to the volume measure's integral on 200 of 200 draws on each of 6 bodies), and the (n,2n) part is added into the member's values by the existing writer
(``ELEGANCE-DEBT[hand-composition] #793``: the channel's action and the retraction composed by hand; another reduction order moves 3 to 11 of the 92 byte-compared readings of the problems measured). ``compute_group_production_rate`` has no reader in production, and its return has no role class (``GroupRate`` is a concept of the layout table and no class bears the name).

Refuted spellings, each with its reason: a mint at the solver line (``energy.member(np.zeros(ng))``) types nothing, since every in-problem source of the energy factor derives from ``bulk_space`` (6 of 6 equal); a ``read`` that
mints the retraction's result between the stored state and ``evaluate`` accepts a state differing only in the spatial slot (1 of 2 aliens refused, against 2 of 2 for the pullback); a second spelling of the transpose
(``apply_transpose``) beside ``pullback_covector`` is a second body of one map; a ``flux`` returning the member breaks 29 of 31 bound reads (a member has no array interface), so ``flux`` stays the bare view of the state's
coordinates; ``euclidean_norm`` in the balance readers is not byte-equal to ``np.linalg.norm`` at 4 groups (34 of 200 random draws differ, and 0 of 200 at 2 groups).

**What waits: HP3 and HP4.** The (n,2n) rate of ``SNSolver.compute_production_rate`` and ``compute_keff`` is a bare accumulator minted beside the covector, so its operand is typed by shape only. The structural spelling is the
pullback of the integral through the (n,2n) operator, ``integral_pullback_covector(N)``, paired with the typed scalar flux: HP6's form, which needs no accumulator and refuses both aliens. It computes the same quantity in
another association, so the value moves by about one unit in the last place, which the rule of this wave (no value production moves) forbids. `[M]` on the 7 SN cases measured the HP3 value moves on 1 of 7 (relative 1.1e-16), the HP4 value on 1 of 7
(1.7e-16), the converged k of a full eigen solve on 1 of 7 (1.5e-16) and the converged flux bytes on 4 of 7; the problems with linear-discontinuous moments and the adjoint path are not measured. The typing waits for a unit that
may move values (#793).

**The two verbs.** ``FourSpaces.importance_source()`` is ``DualPairing(importance, node_tested)`` and ``FourSpaces.response_flux()`` is ``DualPairing(response, node_tested)``; their derived
partners are the source and the flux. They are the only two production constructions of ``DualPairing`` (row 21 pins it by an ``ast`` count of calls whose last name component is the
class), and they construct and evaluate on the pairs the unit read: 13 of 13 pairs of the prototype and the two of row 18, whose test (respectively trial) is integrated on a node-tested label. They have no production consumer:
``FourSpaces`` itself has none (:ref:`spaces-trial-test-limits`).

**Two sums that are not pairings, tagged.** ``posing._pair`` (the explicit-weight coordinate sum, HP1) and ``KEigenvalue.compute_production_rate`` and ``KEigenvalue.compute_keff`` of
``numerics/iteration.py`` (HP2) sum a flux against an explicit weight or an operator's image with no typed covector. They carry ``ELEGANCE-DEBT[pairing-chart]`` with the issue
`#751 <https://github.com/deOliveira-R/ORPHEUS/issues/751>`_ (W5) and the retiring change (the estimator's functional becomes a typed covector paired with the flux member). Their docstrings, and
those of ``SpectralMap`` and the module docstring of ``posing``, call them coordinate sums and no longer pairings. Row 22 pins the tags (exactly six token lines, each carrying ``#751``), and the
ledger gate reads every ``ELEGANCE-DEBT[<word>]`` and ``SCOPE-BOUNDARY[<word>]`` with any bracket content, not only ``guard`` (three planted words, one with a digit, one in uppercase and one with an underscore,
are its positive controls in both families).

**The fifth site.** ``SNSolver._boundary_leakage_rate`` contracts the face flux with the face's sign and area; it belongs to W1 unit N10, whose trace spaces make that contraction a pairing
with a form leg on the angular and the face-spatial slots.

.. math::
   :label: spaces-pairing-sites-contraction

   r \;=\; c(x) \;=\; \sum_i c_i\, x_i , \qquad c \in V^{*}\ \text{minted at the site},\ x \in V ,

the reading of each of the four sites, :math:`c` the integration covector or the weight's cell integrals and :math:`x` the rate or the flux. It is :math:`\langle c, x\rangle_{V^{*},\varnothing}`:
the pairing with the empty set is the canonical contraction.

.. implements:: spaces-pairing-sites-contraction
   :by: orpheus.numerics.space.Covector.evaluate


.. _spaces-pairing-refused:

What is refused, what is not enforced, and what was withdrawn
-------------------------------------------------------------

**Refused, and by what.**

* A label ``on`` that the space does not hold: ``KeyError`` from the one parse of a label collection; a ``str`` for ``on``: ``TypeError``.
* A formless label in ``on``: ``riesz``'s own refusal (``the slots ['energy'] have no form to change the chart through``), raised when the pairing derives its partner at construction.
  A guard of the pairing's own would change the message, and row 3 pins ``riesz``'s (the mutant M9 that adds one reddens exactly row 3).
* A typed element handed to ``flat_on``: ``TypeError`` from ``require_coordinates`` (rows 10).
* A second operand that is not a member of ``right``: ``ValueError`` from ``Covector.evaluate`` (``is not a member of``). At ``Solution.read`` a flux of the riesz space of the same shape is refused
  (row 21).
* An operand of the flat coordinate length on a multi-slot tensor: ``NotInCoordinateSpace``; no silent broadcast along the leading axis (`[M]` qa probe).
* The gates run under the canonical ``python -O`` invocation, so each refusal above is asserted with its guard compiled as a ``raise``.

**Not enforced, stated.**

* The operand of two of the four sites (HP3, HP4) is typed only by shape (:ref:`spaces-operands-born-typed`); its typing waits for a unit that may move values (#793).
* The construction pin of row 21 counts calls whose last name component is ``DualPairing``. An import under another name (``from ... import DualPairing as P``) is counted (the row's control plants it);
  an assignment alias (``P = pairing.DualPairing``) and ``getattr(m, "DualPairing")(...)`` are not (`[M]` 2026-12-08: planted files read 1, 1, 0 and 0). The type admits an empty ``on``
  by design, so the pin is the only enforcement of the ruling that production builds no pairing at the four sites.
* The class of ``right.member`` follows the carrier of the space and not the equation (the population is in :ref:`spaces-pairing-object`); no consumer of the unit reads it, and W3 closes it.
* The summation order of ``Solution.read`` is not pinned: row 23 states the contract as 4 ε of ``np.tensordot``, because the BLAS order of the old spelling was never a contract. A reversed
  summation (mutant S5) reddens row 21 only, and row 23 stays green by design.
* The contraction body is not unique in the tree. ``Covector.evaluate`` is the one that the four sites and ``DualPairing`` reach; the coordinate contractions spelled elsewhere are
  ``InnerProductFunctional.evaluate`` (``(w * x).sum(axis, keepdims=True)``, the weld the concept table lists under ``pairing``), the two tagged sums of ``posing._pair`` and ``KEigenvalue`` (above), and
  the inner product of two members of one space, the tensor arm's ``_pair`` (which calls :func:`~orpheus.numerics.space.contract`, the one body that ``Covector.evaluate`` also calls, :ref:`spaces-one-contraction`) and ``DirectSumSpace.inner_product`` (the loop over the summands, :eq:`spaces-direct-sum-pairing`); the two are different morphisms and share one contraction body since the production-typing unit.
* The Step A helper (``tests/gates/_true_ends.py::pairing_of``) builds ``DualPairing(importance, {angular})`` whose derived partner is the source space the true ends will give the operator, not today's
  codomain (the fission operator is ``V → V`` today); its five strict xfails stay xfailed.

**What was tried and withdrawn.**

.. dropdown:: First got wrong: a pairing of two stored spaces, a leg enum, and a refusal of two integrated factors
   :color: muted

   The first design of the unit held a pairing of two stored spaces with a leg enum. Its structural defect was the one the section opens with: a pair that does not pair
   was writable, so four invariants (the draft's invariants 2 to 5), their five messages and an order of checks (a gate pinned the order: 16 of 256 two-slot pairs refuse differently under the two orders, `[M]` the unit's
   draft report) had to stand guard. Deriving the partner from ``(left, on)`` removed all of them together. Each withdrawn piece, with the reason:

   * **A leg enum** (``Leg``, ON09-5, R5): the legs are the set ``on``, and an enum that encodes a set is what the trial/test pair's per-label enumeration was (:ref:`spaces-trial-test-refused`).
   * **The order of the checks** (ON09-7, R7): with one derivation there is no order.
   * **Four leaf verbs on the arms and a re-pointing of the trial/test walk** (R3, R9, R10, R11, the law number L18): the pairing walks no leaves (the sum's ``flat_on`` rides the existing walk), so it shares no
     concept with ``TrialTest``'s walk, whose tag, pin and message fragments the unit does not touch.
   * **Reading HP10's space through the pencil** (R1): ``outcome.posing.pencil.lhs.domain`` does not typecheck (``domain`` is optional and the base class has no ``sub``: 2 pyright errors),
     and the typed path did not exist until the operator ends were typed (the outcome now compares its state with the posing's domain at construction, always, and ``read`` still derives the pose from the mixture). The spelling was tried again with ``posing.domain`` annotated as a ``FunctionSpace``, and it is withdrawn a second time: the posing is not generic over its space, so its domain is a ``FunctionSpace`` to the type checker, which is not the tensor space ``AxisRetractionOperator.of`` and ``.sub`` ask for (2 pyright errors over the 411 files of ``orpheus/``); and a pose derived from the stored state would make ``evaluate``'s membership leg compare a space with itself.
   * A ``swap()`` of the two operands (R8): 0 consumers.
   * **A refusal of two integrated factors** (R14, withdrawn by the user's ruling ON09-U2, 2026-12-07). A label in ``on`` whose factor in ``left`` is in the integrated chart was refused with the fragment
     ``pairing of two integrated factors``, under a ``SCOPE-BOUNDARY[guard]`` tag, with a verb ``integrated_labels()`` to read the labels, because chart ruling R15 of the true-ends plan (the user, 2026-11-12) said an
     integrated pair reads no form. The refusal was lifted because the machinery it waited for already existed: ``flat_on`` on that slot computes the inverse form, which equals the
     hand value to 3.9e-15 and 5.8e-15 relative on 2 of 2 cells (`[M]` the unit's e report; the ruling's record carries the figure rounded to 4e-15). The consequence it would have had, that the two ``FourSpaces`` verbs raise on a pair with an integrated test on a node-tested label, is the case row 18
     gates as constructing and evaluating. The ruling amends the true-ends plan's R15 and the specification's S12 and L9.
   * **A guard on the singular slot** (the guard of `#774 <https://github.com/deOliveira-R/ORPHEUS/issues/774>`_, ON09-U3): retired as its own change (`#776 <https://github.com/deOliveira-R/ORPHEUS/issues/776>`_, :ref:`spaces-axis-unit-chart`),
     outside this unit; the pairing reads the minimum-norm representative.
   * The integral law as first written. The page's first statement of :eq:`spaces-pairing-integral-law` named :math:`N` as "the set for which the partner is :math:`e`", which selects every set, so it claimed the law
     for every :math:`N`; the claim verification of 2026-12-08 measured it on 6 of 16 (space, :math:`N`) cases, and the law was restated with :math:`N` the formed labels on which :math:`e` is in the density chart, as row 9
     and the unit's ruling R15n have it.
   * Spelling the four sites as ``DualPairing`` with an empty ``on`` (the first split of the specification, and W1-P4's count): superseded by ON09-U1, whose consequence is 0 constructions at the four sites.
     The chart cell that said ``DualPairing`` is the only spelling of a contraction is amended to the reading of :ref:`spaces-pairing-sites`.


.. _spaces-pairing-evidence:

The evidence
------------

Each number carries its instrument and the tree it was read at: the bit-identity and mutation readings at ``80c5c0e42`` or the commit before it; the qa read's at ``cef53fa87``; the readings of the
prototype (the unit's d and e reports, at ``92999da8c``); the red base of the gates at ``466650f21``; the claim verification's at ``8b48e493b``.

**Value, against independent oracles.** The hand oracles, the frame heads and the sum with a trace summand are in :ref:`spaces-pairing-law`. Both ``FourSpaces`` verbs on the real ``slab_dd_p1`` pair, against the
quadrature's own ``weights`` (bulk) and ``weights·|μ|`` (trace faces) typed from ``problem.quad`` and not from the space: worst relative 2.6e-15 (``importance_source``) and 5.4e-15 (``response_flux``) over 50 draws
(qa probe 4). The 421-group kernel (row 8): 200 of 200 draws of ``p(x, y)`` equal ``float(np.sum(x * y))`` bytewise, with the control that the reversed summation differs on some draw, so the row can tell a summation
order.

**The four sites against the code they replaced.** Instrument: a plugin that wraps each site function and runs the method of the base commit ``e03c2a741`` on the same arguments at every call, over the 68 test
files of the unit's census plus ``test_pairing_sites.py`` in one run under ``-m "not slow"`` (``build/bit_spy.py``, ``build/bits_c4.jsonl``; 1078 passed, 3 skipped, 102 xfailed, 2 failed in 25 min 49 s; the 2 failures are artefacts of the
plugin, each passes alone). Bytes against the base:

.. list-table::
   :header-rows: 1
   :widths: 22 28 50

   * - Site
     - Bytewise equal to the base
     - Reading
   * - HP3 ``compute_production_rate``
     - 3559 of 3559
     - a theorem as well as a sample: ``integral.values`` are exactly ones, ``ones * x == x`` exactly and the sum is the same ``np.sum``
   * - HP4 ``compute_keff``
     - 4714 of 4714
     - the same reason
   * - HP6 ``Solution.read``
     - 46 of 65; within 4 ε on 65 of 65
     - maximum relative difference 1.792e-16; ``4 * eps`` is 8.9e-16. The old spelling was ``np.tensordot``, a BLAS reduction whose order is unspecified and host-dependent, so 4 ε (a depth-times-ulp drift) is the contract (row 23: 18 of 18 weights)
   * - HP10 ``HomogeneousResult.read``
     - 76 of 77
     - maximum relative difference 2.007e-16; the extra hits are row 26's own 4-group draws

HP10 by group count (the qa read's item 6): ``np.dot(w, f)`` and ``float(np.sum(w * f))`` differ on 0 of 500 uniform draws at ``n = 2`` and on 198 to 287 of 500 at each ``n`` in {7, 33, 70, 172, 421}, worst 6.1e-16. Row 26's population is mixture A alone (B, C and D refuse with ``ScaleGauge`` at both group counts, asserted by message), 10 draws per group count: on the macOS host it reads 10 of 10 draws bytewise at 2 groups and 9 of 10 at 4 groups, worst 2.0e-16 (the qa read's own draws at 4 groups: 17 of 20, 2.1e-16); on the Linux runner of CI it reads 9 of 10 bytewise at 2 groups
(`[M]` run 48100905893, 2026-12-08, which reddened the row while it pinned the 2-group bytes: the order of a two-term sum against ``np.dot`` is the platform's and never a contract), so the assertion at both group counts is
``4 * eps``. HP6 on a second fixture (a slab, 4 groups, 49 cells, 24 weights, qa): 16 of 24 bytewise, worst 2.5e-16, within row 23's 4 ε. No consumer amplifies a last bit: ``test_solution_read.py``
reads at ``rel=1e-15`` and a ratio divides two readings. The 4 ε leg of row 23 off the macOS host is read by CI. HP4's value has no witness among the rows of this unit's files: its (n,2n) emission, dropped (Q12), reddens
``test_keff_estimator_gate.py::TestReportedKeffIsThePosedEigenvalue::test_reflective_n2n_convention`` (`[M]` 2026-12-08, the claim verification), a gate of the eigenvalue suite outside the unit, which carries the marker of :eq:`spaces-pairing-sites-contraction` for that reason.

**The mutation table.** Instrument: ``build/mutate.py``, each mutant a text edit of a ``git archive`` copy of the tree outside the repository (``orpheus.__file__`` asserted inside the copy before each run; each
edited file ``diff``-checked equal to HEAD afterwards: 9 of 9 pristine in the last run), control 107 passed and restored control 107 passed; the qa read re-ran the builder's battery and reproduced the rows (control 56 passed), and added
14 mutants of its own (control 109 passed). Rows by file: row 10 ``test_sum_flat_on``; rows 1, 1b, 2, 3, 5, 13, 14, 15 ``test_pairing_object``; rows 4, 6, 7, 8, 9, 11, 12, 24, 25 ``test_pairing_values``; row 16
``test_pairing_on_the_real_flux``; rows 17, 18, 19 ``test_pairing_four_spaces``; rows 21, 22, 23, 25, 26 ``test_pairing_sites``.

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Mutant
     - Rows red
   * - M1 partner without ``riesz``
     - 1, 3, 4, 9, 14, 16, 17, 19, 24
   * - M2 axis form
     - 4, 7, 18, 25
   * - M3 form on the right operand
     - 4, 6, 11, 13, 16, 18
   * - M5 per-summand sum
     - 4, 11, 13, 16
   * - M6 reversed summation
     - 4, 6, 8, 11, 13, 16, 18
   * - M7 every label but energy
     - 6, 11, 14, 16, 18
   * - M8 covector scaled by 2
     - 4, 6, 8, 9, 11, 14, 16, 18, 24, 25
   * - M9 an own formless check
     - 3
   * - M10 ``right`` a field
     - 1
   * - M11 ``on`` not parsed
     - 5
   * - M12 ``__call__`` two statements
     - 13
   * - M13 an arm test
     - 15
   * - M15 ``right`` ignores ``on``
     - 1, 3, 5, 6, 9, 11, 12, 14, 16, 17, 18, 19, 24
   * - M16 covector in the wrong space
     - 9, 14, 16, 24
   * - M17 ``sharp_on`` for ``flat_on``
     - 4, 6, 9, 11, 12, 14, 16, 18, 24, 25
   * - V1 sum ``flat_on`` without the intersection; V2 one label per leaf; V3 every label
     - 10, 11; 10; 10, 11, 12, 16
   * - A3 variance-dependent subquotient flip on a quotient
     - 2
   * - F1 to F3 the verbs with the empty set, the response on the importance, the importance reading the response
     - 17, 18
   * - F4, F5 the helper with the empty set, with ``riesz`` on angular only
     - 19
   * - S1 to S3 tag removed at HP2 or HP1, old docstring kept
     - 22 each
   * - S4 HP6 scaled by 1 + 2e-15
     - 23
   * - S5 HP6 reversed summation, S6 ``DualPairing`` built at HP6, S8 hand sum at HP3, S9 the flux re-minted at HP6
     - 21
   * - S12 HP6 on a wrong space of the same shape
     - 21 and 23, and 8 tests of ``test_solution_read.py``
   * - H10 a bare array at HP10
     - none in the first two stages of the unit (below); rows 3 and 4 of ``test_operands_are_members.py`` and the HP10 mutant of ``test_pairing_sites.py`` since
   * - S10 HP3 (n,2n) term dropped
     - 25 of ``test_pairing_sites.py``, and row 21's per-mutation row (anchor lost, not a catch)
   * - S11 HP10 flux doubled
     - 26
   * - Q9 HP6 on a same-shape wrong space (qa read, before the typed leg); Q10 HP3 and HP4 on the dual's energy
     - none of the four site files' tests (Q10 also none at ``8b48e493b``)
   * - N2a to N2c a planted bracket word without an issue (a digit, uppercase, an underscore); N4 one tag line removed
     - 22 (each also the ledger gate for N2a to N2c)
   * - N5 HP10's mixture A made to refuse
     - 26
   * - E1, E2 typed element to the tensor arm, to the sum arm
     - 10
   * - Q4 ``right = dual().riesz(on)`` (the other word order, which the equation declares equal)
     - 1 and 1b (the two pins of the spelling and of the member class; it keeps the equation true)

Every row of the unit is red under at least one mutant. One mutant of the table reddens no row of the six N09 files (H10), and two did until the unit's last row was added (A1 and A2):

* A1 and A2 (``Factor.dual``, respectively ``Factor.riesz``, keeps the subquotient) are NOT equivalent mutants and not one mutation: they change behaviour. `[M]` 2026-12-08 (the claim verification, an in-process probe on
  the 8 quotient cases of ``_pairing_probe.quotient_spaces``, both kinds, both charts, ``on`` in {empty, one label}): A1 changes ``DualPairing(...).right`` on 8 of 8, A2 on 4 of 8, and the unpatched control on 0 of 8.
  At that reading the 6 N09 files read 85 passed under each, and none of the 8 rows then marked ``spaces-pairing-derived`` saw a wrong partner subquotient: row 2 compares the two word orders of the SAME mutated maps and stays equal,
  and rows 1, 16 and 17 compare ``right`` with a space computed by the same ``dual`` and ``riesz`` (a shared upstream). Other files killed them: over the 56 files of ``tests/gates/numerics/w1`` (control 454 passed,
  2 xfailed) A1 reddens ``test_form_kernel_signature.py::test_the_signed_diagonal_population_constructs_exactly_where_the_hand_rule_says`` and ``test_trial_test_trace_summand.py::test_trace_summand_residual_derives``; A2 reddens
  those two and ``test_factor_induced_form.py::test_subquotient_normal_form_and_induced_form`` and ``test_factor_klein.py::test_the_dense_arm``. The partner's subquotient per leg (the same ``S/K`` on a label in ``on``,
  ``(Ann K)/(Ann S)`` outside it) was not asserted by a row of this unit. Row 2b of ``test_pairing_object.py`` asserts it since, against the ``(S, K)`` of the partner written by hand from the rule on the same 8 cases,
  and is the ninth row marked ``spaces-pairing-derived``: A1 reddens it on 8 of 8 cases and A2 on 4 of 8 (`[M]` 2026-12-08, the third amendment of the unit, each mutant on a copy of the tree outside the repository; the restored
  control reads 12 passed).
* The mutant of a bare array at ``HomogeneousResult.read`` (``H10`` of the table above) reddened nothing in the first stage of the unit; since the second, ``test_operands_are_members.py`` (rows 3 and 4) and the HP10 mutant of ``test_pairing_sites.py`` read it red.

S5 is not among them: it reddens row 21 and not row 23, as above (a tolerance cannot tell a summation order, and the order was never a contract).

**What a reviewer's mutant found, and the row it earned.** Before the review, mutating HP6's space to a same-shape wrong one reddened none of 64 tests (the flux was stripped and re-minted at the site); HP3's value had no witness
at all (dropping the (n,2n) term reddened no row over ``tests/gates/sn/eigenvalue/`` either, because the production rate is the renormalisation anchor and every k-valued gate is blind to a scale). Both
are rows now (row 21's behavioural leg; row 25 of ``test_pairing_sites.py``, which reads the n,2n term against the hand emission ``2 Σ_c V_c (S[0,1] φ_0c + S[1,0] φ_1c)`` and which S10 reddens). The inverse-form leg on a dense or a frame head,
which no row reached before, is row 25 of ``test_pairing_values.py``.

**Gates that hold at the base by design.** Row 2 (the Klein law holds before the unit), row 23 (production was ``np.tensordot``) and the two instrument self-tests of rows 21 and 22 (a planted construction, a
planted tag), and one test of row 16 (the Klein law on the real sum): at the base commit of the gates, 50 tests failed and 6 passed (``c0_red.log``).

**Where it is verified.** ``tests/gates/numerics/w1/test_sum_flat_on.py``, ``test_pairing_object.py``, ``test_pairing_values.py``; ``tests/gates/cross_method/w1/test_pairing_on_the_real_flux.py``,
``test_pairing_four_spaces.py``, ``test_pairing_sites.py``. The concept table has the class under ``pairing`` (:doc:`/architecture/concept_table`).


.. _spaces-trace-area:

The trace form is the surface integral: the face area in the form, the leakage as the integral of the oriented current
======================================================================================================================

The angular trace of a face is a field on three labels, the angular ordinate, the energy group and the face cell. Before unit N10c its form was the *counting* form on the face-spatial label
(every face cell weighed 1), so the discrete trace inner product was the sum :math:`\sum |c_n| w_n \psi\varphi` and not the surface integral it discretizes; the scalar trace already carried the face
measure. Unit N10c of wave W1 of the ontology chart put the face area :math:`A_f` into the form, spelled the leakage of a face as the integral of the oriented current, and made the loss-kernel gauge
read the same oriented current as a covector. This section states what the form is and why it is the right one (a summation by parts, below), why the area sits in the form and in no leg, how the
leakage and the gauge read it, which statements witness it, what moved when the form changed (the gauged members, a correction recorded as ERR-130), what was refuted, and what remains.

.. admonition:: Key facts

   - The metric diagonal of a slot of the SN angular trace is :math:`(|\Omega_n\cdot\hat n_f|\,w_n)\,A_{f,c}`: the trace inner product is the surface integral the volume measure induces on the boundary.
   - The leakage of a face is :math:`\int_f N_f\psi`, the integral of the codomain of the net-current function :math:`N_f`; the area is read once, from the form, and no physical answer moved (keff, the scalar flux and the 109 leakage calls of 8 problems are byte-equal to the base).
   - The gauge's trace weights are minus the covector :math:`J_f` of the same function. The leakage and the covector are one operator read as a function and as a covector, in two summation orders that agree to 1.5e-15; they are not one body.
   - The pair (summand, half-range) of a face is made in one place, the keyed door ``SNMethodSpace.net_current(key)``.
   - What moved is the gauged members of a singular loss (a closed box with reflective walls), by a gauge-dependent representative: the move lies in the kernel of the loss and no posed functional changes (:ref:`spaces-trace-area-movement`).

.. _spaces-trace-area-form:

The form
--------

On a face :math:`f` with outward normal :math:`\hat n_f` the angular leg is the discrete measure :math:`|\Omega_n\cdot\hat n_f|\,w_n`, the energy leg is counting, and the face-spatial leg is the measure
:math:`A_{f,c}` of the face cell (``FaceSpec.measure``, minted once by :func:`~orpheus.transport.phase_spaces.trace_faces`: the outer surface of a 1-D face, the outer product of the transverse widths for
:math:`d\ge 2`). Its inner product is the surface integral:

.. math::
   :label: spaces-trace-area-inner

   \langle\psi,\varphi\rangle_{G_f} \;=\; \sum_{n,g,c} |\Omega_n\cdot\hat n_f|\,w_n\,A_{f,c}\,\psi_{n,g,c}\,\varphi_{n,g,c}
   \;\approx\; \int_{\partial V_f}\!dA \int_{\Omega\cdot\hat n_f \gtrless 0}\!d\Omega\,|\Omega\cdot\hat n_f|\sum_g \psi\varphi .

The counting form is the surface integral only where every :math:`A_{f,c}=1`, which is the slab and two faces of one 3-D gauge row: 10 of the 74 angular summands of the 25 SN problems of the unit. `[M]`
2026-12-10, the unit's census of the 25 SN problems (untracked measurement record): :math:`A_f\ne 1` on 64 of the 74 angular summands, and the scalar trace carried the area on 14 of 14 summands. The metric diagonal of a slot is the one product
:math:`(|c_n|\,w_n)\,A_{f,c}`. The gate ``tests/gates/cross_method/w1/test_trace_area.py`` reads it bytewise against a hand area built from the raw edges and the coordinate system, never from
``FaceSpec.measure``. `[M]` at the unit tip, a probe run outside the repository: the covector :math:`J_f` of ``oriented_current_covector`` on the door's operator equals the hand product
:math:`\sigma_f(n)\,|c_n|w_n\,A_{f,c}` (``HalfRange.sign()`` times ``face_form_weights`` times ``FaceSpec.measure``) byte for byte on 74 of 74 cell-average faces of the 25 problems; the control, faces whose area is not 1,
is 64 of 74.

.. _spaces-trace-area-sbp:

Why the trace measure is the boundary measure the volume measure induces
------------------------------------------------------------------------

The statement "the trace measure is the boundary measure the volume measure induces" has a continuous form and a discrete form, and the discrete one is the derivation that fixes the form. The derivation is
for the Cartesian diamond-difference (DD) loss on a rectilinear mesh with reflective walls, and one of its steps (step 4) is an assumption about the code's rows, marked `[R]`. What the page claims beyond that scope is stated
claim by claim at the end of the derivation, with the rows that hold each claim.

**Continuous form.** For fields :math:`\psi,\varphi` on a volume :math:`V` the divergence theorem gives
:math:`\int_V \nabla\!\cdot(\Omega\,\psi\varphi)\,dV = \oint_{\partial V}(\Omega\cdot\hat n)\,\psi\varphi\,dA`, so streaming, :math:`\Omega\cdot\nabla`, is skew up to a boundary term that is an integral over the surface measure
:math:`dA` with the density :math:`\Omega\cdot\hat n`. The surface measure is the one the volume form induces: the contraction of :math:`dV` by the normal.

**Discrete form, step by step.** A rectilinear cell :math:`c` has widths :math:`h_a(c)` along each axis :math:`a`, volume :math:`V_c=\prod_a h_a`, and on each axis a low and a high face of area
:math:`A_a(c)=V_c/h_a(c)`, the product of the transverse widths (this is the measure of the face cell, ``FaceSpec.measure`` on a boundary face). For an ordinate :math:`n` with direction cosines :math:`\mu_{n,a}` the
DD unknowns are the cell average :math:`\bar\psi_c` and one value :math:`\psi_f` per face, with the closure :math:`\bar\psi_c=\tfrac12(\psi_{a,\rm lo}+\psi_{a,\rm hi})` on every axis :math:`a` (step 0).

0. *The cell balance.* With :math:`\hat n_f` the outward normal of face :math:`f` of the cell,

   .. math::
      :label: spaces-trace-area-balance-row

      \sum_{f\in\partial c} (\Omega_n\cdot\hat n_f)\,A_f\,\psi_f \;+\; V_c\,(\sigma_t\bar\psi_c - s_c) \;=\; 0 ,
      \qquad \text{that is} \qquad \sum_a \mu_{n,a}A_a\,(\psi_{a,\rm hi}-\psi_{a,\rm lo}) + V_c(\sigma_t\bar\psi_c-s_c)=0 .

   `[R]` The rows of the code's loss are these balances per unit volume, which is why the bulk half of the conservation covector below is :math:`V_c\,w_n` and not :math:`w_n`
   (``_balance_weights`` states it, and :math:`G_{\rm bulk}=V_{\rm cell}\,w_n` is the bulk metric).

1. *Sum the cells with the volume weight.* Multiply the balance of cell :math:`c` by :math:`w_n` and sum over :math:`c` and :math:`n`: the streaming part of the sum is
   :math:`\sum_n w_n\sum_c\sum_{f\in\partial c}(\Omega_n\cdot\hat n_f)A_f\psi_f`.

2. *The interior faces cancel.* An interior face :math:`f` is shared by two cells :math:`c,c'` with :math:`\hat n_f^{(c')}=-\hat n_f^{(c)}`. On a rectilinear mesh both cells have the same transverse widths on that face, so
   :math:`A_f(c)=A_f(c')`, and the face value :math:`\psi_f` is one unknown shared by both (the outflow of the upstream cell is the inflow of the downstream cell). The two terms are
   :math:`(\Omega\cdot\hat n_f)A_f\psi_f` and :math:`-(\Omega\cdot\hat n_f)A_f\psi_f`, and they cancel. `[R]` for the algebra; `[M]` 2026-12-10, a probe of this arithmetic on a graded 3x4 grid with random face values reads
   a difference of 1.1e-16 between the telescoped sum and the boundary sum (scale 4.1e-1).

3. *The boundary terms remain, with the area.* What is left is :math:`\sum_n w_n\sum_{f\subset\partial V}\sum_{\rm cells}(\Omega_n\cdot\hat n_f)\,A_{f,c}\,\psi_{n,f,c}`, and
   :math:`(\Omega_n\cdot\hat n_f)=\sigma_f(n)\,|\Omega_n\cdot\hat n_f|`, with :math:`\sigma_f(n)=\operatorname{sign}(\Omega_n\cdot\hat n_f)`. The coefficient of the boundary value is
   :math:`\sigma_f(n)\,|\Omega_n\cdot\hat n_f|\,w_n\,A_{f,c}`: the area of the face cell is in it. Without the area (the counting weights) the same sum on that probe reads -1.70 where the area-weighted boundary sum reads -0.41.

4. *The trace rows turn the boundary term into the conservation covector.* `[R]` This step is an assumption about the rows of the code's loss, read from the docstring of ``_balance_weights`` ("the closure conserves
   partial current on a mirror or a white(1.0) wall") and from the gate, and it is not derived from the operator's construction here. It assumes (a) that each bulk row is the cell balance of step 0, with the face value of
   an outgoing face extrapolated from the cell and the face value of an incoming face the trace coordinate; (b) that each trace row is the trace coordinate minus the value the closure assigns it (the cell's face value for an outgoing slot,
   the coordinate of the reflected partner for an incoming slot on a mirror or a unit-albedo wall); and (c) that the reflection pairs each incoming slot with an outgoing slot of the same :math:`|\Omega\cdot\hat n_f|`, :math:`w_n`
   and :math:`A_{f,c}`, and the opposite sign :math:`\sigma`. Granting (a) to (c), and :math:`c=1` (removal and scattering gain cancel in the volume-weighted sum), weighting the trace rows by
   :math:`-\sigma_f(n)|\Omega_n\cdot\hat n_f|\,w_n\,A_{f,c}` and the bulk rows by :math:`V_c w_n` gives the *conservation covector*

   .. math::
      :label: spaces-trace-area-conservation

      w \;=\; \bigl[\,V_c\,w_n \;;\; -\sigma_f(n)\,|\Omega_n\cdot\hat n_f|\,w_n\,A_{f,c}\,\bigr], \qquad w^{\mathsf T}A \;=\; 0 \ \text{ on the closed box at } c=1,

   the statement that the discrete loss conserves particles. This covector needs no metric, and the magnitude of its trace half is :math:`|\Omega\cdot\hat n_f|\,w_n A_f`: *the trace form is the one whose diagonal is the magnitude
   of the covector the loss's own balance induces.* The step is held by row C13 below (a hand covector against the dense loss, and the trace metric diagonal against :math:`|w_{\rm trace}|` bytewise), on 4 closed 2-D boxes in the
   gate and 3 closed 3-D boxes in a measurement record, all reflective at :math:`c=1`; it is not held by any other row, and vacuum or partially reflecting walls are outside it.

5. *Skew up to the boundary, with the same measure.* For two fields on one cell, with the DD closure for both, :math:`S\psi=\sum_a\mu_aA_a(\psi_{a,\rm hi}-\psi_{a,\rm lo})` the streaming part of the cell balance of step 0,

   .. math::
      :label: spaces-trace-area-green

      (S\psi)\,\bar\varphi \;+\; \bar\psi\,(S\varphi) \;=\; \sum_a \mu_aA_a\,\bigl(\psi_{a,\rm hi}\varphi_{a,\rm hi}-\psi_{a,\rm lo}\varphi_{a,\rm lo}\bigr) \;=\; \sum_{f\in\partial c}(\Omega\cdot\hat n_f)\,A_f\,\psi_f\varphi_f ,

   because on each axis :math:`(\psi_{\rm hi}-\psi_{\rm lo})\tfrac12(\varphi_{\rm hi}+\varphi_{\rm lo})+\tfrac12(\psi_{\rm hi}+\psi_{\rm lo})(\varphi_{\rm hi}-\varphi_{\rm lo})=\psi_{\rm hi}\varphi_{\rm hi}-\psi_{\rm lo}\varphi_{\rm lo}`
   and the closure makes :math:`\bar\varphi` the same half-sum on every axis. `[M]` 2026-12-10, 1000 random draws of two DD cells with area-weighted streaming: the largest relative defect of the identity above is 5.2e-14 (relative to the sum of
   the magnitudes of the two sides, so it is rounding on near-cancelling draws), and the control that shifts :math:`\bar\varphi` by 0.1 reads 1.0. Summed over cells with the weights :math:`V_cw_n` (the bulk metric, in which the row is
   :math:`S\psi/V_c`) the interior faces cancel as in step 2 and the boundary term is :math:`\sum_f(\Omega\cdot\hat n_f)\,w\,A_f\,\psi_f\varphi_f=\langle\psi_f,\sigma_f\varphi_f\rangle_{G_f}`: the pairing in which streaming
   is skew up to the boundary is the trace pairing with the area, and the sign :math:`\sigma_f` sits in it. This is why the :math:`G`-adjoint's trace coordinate is :math:`-\sigma` times the adjoint face flux
   (:ref:`spaces-trace-area-balance`), and why the reversal identity of row C14 carries :math:`\sigma` on the trace.

The derivation is the discrete reading of the divergence theorem: the volume weight :math:`V_c=h_aA_a` induces the face weight :math:`A_a`, and the trace form that makes the loss's boundary term a pairing is
:math:`|\Omega\cdot\hat n|\,w\,A_f`. Steps 0, 1, 3 and 5 are algebra on the cell balance, step 2 is the mesh's shared-face structure and step 4 is the assumption stated above; the code's agreement with the whole is what rows C13 and C14 measure. No step comes
from a derivation script: ``orpheus/derivations/`` holds none for this identity.

**What the page claims, and what holds each claim.**

- *Cartesian DD, reflective walls:* steps 0, 1, 2, 3 and 5 are derived; step 4 is `[R]`; C13 and C14 are the rows, both Cartesian boxes (C14 on one graded 2-D box at :math:`c=0.9`).
- *Curvilinear 1-D (sphere, cylinder) and the other spatial schemes: not derived.* Step 2 (equal areas on the two sides of an interior face) is a Cartesian fact, and the curvilinear cells' faces differ in area, so the cancellation of the
  summation by parts does not carry over as written. What holds the form there is two statements and no derivation. (i) The form's area is the analytic one: C1 and C2 read ``FaceSpec.measure`` and the form against a hand area from the raw
  edges and the coordinate system, bytewise, on every summand of the 25 SN problems. (ii) The area is the right weight and not merely a consistent one: row C10, the balance :math:`P-A-L` of converged fixed-source solves on a sphere,
  a cylinder and a 3-D box (:ref:`spaces-trace-area-balance`), which closes only if the leakage reads the surface integral. C10 is the one row that holds (ii) on the curvilinear faces. The curvilinear reciprocity rows
  (``test_g_adjoint_reciprocity`` on the sphere and the cylinder, the P14 sphere row) are closed by any consistent form, the counting form included once the oracle shares it, so they hold consistency and not the area.
- *Linear-discontinuous traces:* the oriented current refuses a face-moment tail (:ref:`spaces-trace-area-boundary`); the form of the LD trace is held by the reciprocity rows on the LD 2-D box alone, which hold consistency, and is not derived.

.. (vv-status rationale) The cell balance of step 0 is the definition of the discrete loss's streaming-plus-removal rows
   (the loss is built as these balances per unit volume); it is not a claim a test could fail. Its content is
   verified through what follows from it: the conservation covector (``spaces-trace-area-conservation``) and the
   skew-up-to-the-boundary identity (``spaces-trace-area-green``).
.. vv-status: spaces-trace-area-balance-row documented

.. _spaces-trace-area-never-a-leg:

Why the area is in the form and in no leg
-----------------------------------------

Two placements were prototyped: the area in the form, and the area in the hand reverse sweeps as a conjugation :math:`D A^{\mathsf T}D^{-1}`, :math:`D=\mathrm{diag}(1,A_f)`. Both close reciprocity, and only the first keeps the
adjoint derived.

- *The conjugation closes reciprocity and breaks the transpose.* `[M]` the prototype with the area in the legs closes reciprocity at 1.1e-16 to 1.3e-16, and the plain dot-test of the hand transpose goes from 1e-16 to 8e-2 .. 1.0, so the sweep stops being a transpose. A conjugated sweep re-realizes the counting-metric adjoint by hand, which the adjoint doctrine (the adjoint is :math:`\sharp\circ\mathrm{dual}\circ\flat` of the bound spaces) refuses. Two carriers of the effect were tried, the atom and the operator ``B``; only the atom's trace legs carry it, because ``B`` acts on the angular axis and is blind to it.
- *With the area in the form every reciprocity red is an oracle defect.* The 33 reciprocity reds the form first produced (22 rows of ``test_g_adjoint_reciprocity``, 11 of ``test_monomorphic_leaves``) were all the tests' hand inner product ``g_inner``, which had no area: against production's ``inner_product`` on both sides the defect is at most 5.4e-16 on every operator and fixture, and with the hand ``g_inner`` times a hand-spelled area at most 7.7e-16. The area-free oracle read, against the area-carrying form, a reciprocity defect of 2.1e-1 (sphere), 4.1e-2 (cylinder), 1.3e-2 (2-D box), 1.0 (linear-discontinuous 2-D box) and 1.0e-1 (product quadrature 4x4 reflective).
- *Diffusion is the precedent.* Its leakage operator carries the area once in its forward matrix and once in the scalar trace's form; reciprocity holds under the production metric at 1.75e-16 and fails at 0.81 with the area stripped from the metric.

The oracle's area is therefore a hand statement from the raw edges and the coordinate system (``g_face_area`` of ``tests/gates/sn/_test_helpers.py``), never ``FaceSpec.measure`` and never the space under test.

.. _spaces-trace-area-leakage:

The leakage is the integral of the oriented current
---------------------------------------------------

With :math:`\sigma_f(n)=\operatorname{sign}(\Omega_n\cdot\hat n_f)` (``HalfRange.sign()``) the leakage of a face is a contraction over the angular label, then an integral over the face-spatial label:

.. math::
   :label: spaces-trace-area-leakage-eq

   L_f \;=\; \int_f N_f\psi \;=\; \sum_{g,c} A_{f,c}\,(N_f\psi)_{g,c}\,, \qquad (N_f\psi)_{g,c} \;=\; \sum_n \sigma_f(n)\,|\Omega_n\cdot\hat n_f|\,w_n\,\psi_{n,g,c}\,,

with :math:`N_f` the function :func:`~orpheus.numerics.trace.net_current` of the face's summand and half-range (the angular retraction against the face form composed with the sign) and :math:`\int_f` the integral of its
codomain, whose spatial form is :math:`\mathrm{Diag}(A_f)`: the area is read once, from the form. By Fubini the composition is the pairing of the face flux with the sign function in the trace's own metric,
:math:`\langle\sigma_f,\psi_f\rangle_{G_f}`. The sign is a *function* and not a form: an orientation-blind retraction against :math:`\mathrm{Diag}(|c|w)` computes :math:`J^+ + J^-`, off by :math:`(1+\alpha)/(1-\alpha)`
on a partially reflecting face. The unit builds no :class:`~orpheus.numerics.pairing.DualPairing` for it: a pairing on one label is a scalar and cannot replace the function (the pairing on the angular label alone returns
the counting sum over energy and cells, 0.14673155548445274 on the slab fixture, and not the face function that the area must still weight). ``SNSolver._boundary_leakage_rate`` reads the face's pair from the method space's keyed door
(:ref:`spaces-trace-area-door`), which takes the summand from the problem and never off the operand, and admits the operand through ``domain.coordinates_of(trace.block(face))``, the domain read off the door's operator by the parse :func:`~orpheus.numerics.operator.bound_ends`: a block of another face is refused with a ``ValueError``
where the hand spelling accepted it and returned a wrong leakage (row C6, 65 of 65 equal-shape pairs of the population; the arm that strips the operand to its values reddens all 56 swap rows).

The gauge reads the same function as a covector. :func:`~orpheus.numerics.trace.oriented_current_covector` is :math:`N_f^{\mathsf T}` applied to the integral of the codomain, returned as a :class:`~orpheus.numerics.space.Covector` on the
summand's dual, so the trace half of the balance weights of the loss-kernel gauge is :math:`-J_f` with :math:`J_f=(\Omega\cdot\hat n_f)\,w\,A_f`.

**One operator, read as a function and as a covector.** The leakage is :math:`\int_f\circ N_f` applied to the face flux, in that order: the angular contraction first, the face integral second. The covector is :math:`N_f^{\mathsf T}` applied to the
integral's values, then dotted with the operand: the face integral first, the angular contraction second. They are the same linear functional of :math:`\psi` and two summation orders, and they agree to rounding, not bytes: the elegance review
read at most 1.5e-15 relative, and row C12 holds them by the bound :math:`2\gamma_{n+2}\sum|{\rm terms}|`. They are not one body. The leakage keeps its own order because collapsing it onto the covector would move leakage
bytes, and the unit's ruling (ON10-U5) is that no leakage byte moves (109 of 109 same-call readings are byte-equal to the base); the collapse trigger is a ruling that admits a reduction-order move of the leakage, or the typed cell-moment factor of W3.

.. _spaces-trace-area-door:

The keyed door: where the pair is made
--------------------------------------

A half-range is a partition of the ordinates and names no face, so the functions of ``numerics/trace.py`` that take a summand and a half-range accept any pairing of the two, a face's summand with another face's half-range included.
`[M]` the elegance review's probe (untracked), over the 25 SN problems: handing the summand of a face the half-range of another face, 218 of 218 such pairs were accepted and 218 of 218 gave a wrong covector (the outward sign of the other
face); the quality review re-ran the probe at the tip of the unit with the same readings. The pair (summand, half-range) of a face is therefore made in one place, the one keyed door
:meth:`~orpheus.sn.mesh.method_space.SNMethodSpace.net_current`, which takes the face key and nothing else and returns the operator :math:`N_f` of
:func:`~orpheus.numerics.trace.cell_average_net_current` on the face's own summand and its own half-range. The leakage reads the door. The gauge's balance weights read
:func:`~orpheus.numerics.trace.oriented_current_covector` of the door's operator: the covector is a function of the operator alone (it lives on the dual of the operator's domain and reads no face, summand or half-range), so it has
no pair to mismatch and needs no door of its own. `[M]` the operator's domain is the face's summand on 74 of 74 faces, and the covector read off the door's operator is the gauge's trace half bytewise on 74 of 74.

The mismatched pair stays spellable from the public surface of the numerics functions; the enforcement is a census gate, ``tests/gates/cross_method/w1/test_trace_door.py`` (D1 to D5). D1 holds that the functions of ``numerics/trace.py``
that take a half-range are called in ``orpheus/`` only inside ``sn/mesh/method_space.py``: it resolves each callee through the module's import table (a from-import with an alias, a module alias, dotted attribute access, a local
rebinding), and each of six planted spellings is caught while three look-alikes are not counted. The census covers ``orpheus/`` and not ``tests/``.

.. _spaces-trace-area-boundary:

The declared edge
-----------------

The oriented current integrates every face-moment slot with the counting form, and only the transverse-average moment (slot 0) integrates to the face integral (the higher Legendre face moments integrate to zero over each face cell). A summand with a
``moments`` factor (the linear-discontinuous trace) is therefore refused, once, by :func:`~orpheus.numerics.trace.require_cell_average_face`, which has one call site, :func:`~orpheus.numerics.trace.cell_average_net_current`, the function the
keyed door reads (the covector is a function of the door's operator). :func:`~orpheus.numerics.trace.net_current` itself does not refuse: the trace-record population acts with it on four linear-discontinuous fixtures. The refusal is a ``SCOPE-BOUNDARY[guard]`` whose machinery is the typed cell-moment factor
of the trace and whose ruling is specification section 6.7 (P2-3); the cell-moment factor retires it in W3. A linear-discontinuous solve with fission does not reach it today: it raises earlier, in the fission gather (#778).

.. _spaces-trace-area-balance:

The balance identity and the witnesses
--------------------------------------

The trace measure is the boundary measure the volume measure induces: the balance :math:`P-A-L` closes only if the leakage reads the surface integral, and it does at :math:`4.3\times10^{-10}` (sphere), :math:`1.6\times10^{-10}` (cylinder) and :math:`2.6\times10^{-10}`
(3-D box) on converged fixed-source solves, against 0.28 to 161 when the area is replaced by 1 or by :math:`A_f^2` on 7 of 7 non-slab problems (row C10, the one row that holds the area on the curvilinear faces: see the claim-by-claim scope after the derivation).
That the form is the right one, and not merely a consistent one, rests on three statements, two of which need no solve:

1. *Reciprocity of the two entries* (row S15d): the adjoint member equals :math:`S P x_{\rm fw}`, :math:`P` the ordinate reversal and :math:`S=1` on the bulk and :math:`-\sigma` on the trace. `[M]` on the prototype stack of the build record the area-carrying
   form read at most 1.7e-13 on 6 of 6 rows and the counting form 0.66 to 0.86 (graded rows 1.3e-3 to 1.1e-2 even after the area is undone by hand); the gate at the unit tip passes on 6 of 6 rows.
2. *The conservation covector* (row C13, no solve, no gauge): the hand covector :math:`w=[V w;\,-\sigma|c|\,w\,A_f]` annihilates the dense loss, in the normalisation of the gate
   :math:`\|w^{\mathsf T}A\|/(\|w\|\,\|A\|_2)`. `[M]` 2026-12-10 at the unit tip, on the closed :math:`(3,4)` boxes at :math:`c=1` (the gate's own helpers): uniform LS2 3.1e-17, graded 1.5 LS2 2.8e-17, graded 2.0 LS2 8.9e-18 and graded 1.5 LS4 2.4e-17 with the area
   (the gate's bound is :math:`4\epsilon=8.9\times10^{-16}`), against 6.5e-2, 4.7e-2, 3.3e-2 and 4.3e-2 without it; the three 3-D boxes of the quality review (:math:`(2,3,4)` graded 1.5 LS2, :math:`(3,2,2)` graded 2.0 LS4, :math:`(2,3,4)` uniform LS2)
   read 2.7e-17, 1.6e-17 and 2.6e-17 with the area, 5.7e-2, 3.2e-2 and 7.4e-2 with counting weights, and 3.9e-2, 3.6e-2 and 8.5e-2 with :math:`A_f^2`. The trace metric diagonal equals :math:`|w_{\rm trace}|` bytewise on the four
   :math:`(3,4)` rows and the three 3-D boxes, and at the unit's base ``bcc106ff8`` (the commit before the unit's first change; the tree before unit N10 began is ``1f6d87214``, the tip of unit N09's record, with the same counting form) it missed it by a maximum absolute difference of 1.33, 0.95, 0.81 and 0.95 on the four rows.
3. *The operator-level reversal identity* (row C14, no solve, no inverse, no gauge): :math:`A^{H}T=T'A` with :math:`T=P` on the bulk and :math:`-\sigma P` on the trace and :math:`T'` equal to :math:`P` on the bulk and :math:`+\sigma P` on the trace,
   in the normalisation :math:`\|A^HT-T'A\|_F/\|A\|_F`. `[M]` 2026-12-10 at the unit tip, graded 1.5 LS2 box at :math:`c=0.9`: 1.4e-16 with :math:`T'=+\sigma P`; the other three signs read 0.41 (:math:`+P`), 0.15 (:math:`-P`) and 0.44 (:math:`-\sigma P`);
   at the unit's base all four read 0.74 to 0.81. The gate's bound is :math:`64\epsilon`.

The correction of the gauged member rests on reciprocity *and* the last two; reciprocity alone cannot say which of two reciprocal members is the gauge's, because the gauge and its covector are built from the same form and the exit report's own displacement is therefore
blind to the form; the independent dense left kernel is what row S15f reads (2.19e-2 on the counting form on a graded box, at most 1e-14 on the area form). The adjoint trace's chart is stated here. The trace coordinate of the G-adjoint member is
:math:`-\sigma` times the adjoint face flux, and it lies outside the positive cone on the outgoing slots by construction (56 of 112 coordinates are negative on the forward-outgoing slots in both trees). It follows from step 5 of the derivation
(the boundary term of the Green identity carries :math:`\sigma`), it is not a defect of the operator (reciprocity holds), and the cone predicate on adjoint traces and the step of the #636 proof that reads it are filed as #782.

.. _spaces-trace-area-sawtooth:

What the counting form did to the gauge
---------------------------------------

The diamond-difference loss has a kernel mode on the trace that alternates in sign across the face cells (the sawtooth). The adjoint is derived as :math:`\sharp\circ\mathrm{dual}\circ\flat` from the bound spaces, so it is correct for whatever form the space carries;
the defect was in what the counting form *meant*. With the counting form the adjoint solve's trace coordinates were :math:`A_f` times the area-carrying form's (`[M]` the unit's S15b study (untracked): :math:`x_{\rm counting}/x_{\rm area}=A_f` on the trace to 2.5e-11, the
bulk equal to 1.2e-13), and the forward gauge, built on the same counting form, projected the primal sawtooth with that metric. The defect is *one* extra factor of :math:`A_f` on the adjoint coordinates;
":math:`A_f^2`" is the name of the double-count *mutation* of the battery and is not the defect. `[R]` (one line of the generators, not measured against the dense left kernel): the DD generators put :math:`\mathrm{checker}/(|\mu|A)` on the trace slots,
so the metric-free left trace :math:`W R=-\sigma w\,\mathrm{checker}` carries no area, and the counting-form overlap of the adjoint iterate with the checker was weighted by :math:`A_f^1` where the area form's is weighted by :math:`A_f^0`.
On a uniform mesh :math:`A_f` is constant on each face block, so the extra factor is a scalar per face and the overlap stays zero; on a graded mesh :math:`A_f` varies across the face and the sawtooth acquires an overlap.
`[M]` the area form's adjoint iterate has none of it on 8 of 8 diamond-difference fixtures of the S15b study, and 0 of 43 bulk-detector fixtures activate the DD half of the gauge on the area-carrying form (36 of 43 did on the counting form), which is why the old row that read
the gauge's displacement as a diamond-difference witness (S15b) was replaced by a form witness (S15f) and a planted witness (S15g).

.. _spaces-trace-area-movement:

What moved: readings on named fixtures
--------------------------------------

Physical answers did not move: keff (8), the scalar flux (8) and the leakage (109 calls) of the 8 leaking problems are byte-equal to the base, 125 of 125 readings, because the leakage multiplied the area by hand and the leakage now reads it from the form
in the same arithmetic. What moved are the gauged members of a *singular* loss: a closed box with reflective walls, at scattering ratio :math:`c=1`, where the fixed-source problem :math:`Ax=q` has a kernel. This is recorded as a correction (ruling ON10-U5), not as a defect of the operator. The magnitudes below are *readings on named fixtures* and carry no bound.

**Fixture.** Forward fixed-source solve on the :math:`(3,4)` LS2 mirror box (cell extents :math:`(1,2)`, level-symmetric :math:`S_2`, 1 group, all four walls reflective, ``inner_tol`` 1e-13), the cell widths graded by a stretch factor
(1.0 uniform), a balanced isotropic random source (``default_rng(5)``; at :math:`c=1` its volume-weighted mean is removed so that the singular problem is consistent), base ``bcc106ff8`` against the unit's tip before the amendment-2 commits (those leave the form, the loss and the gauge's balance weights unchanged: the 50 weight captures are byte-equal), one solve per row
(the quality review's three probe scripts, untracked, re-run at the tip by the documentation pass). :math:`x` is the full flat state (bulk of 96 and trace of 112 coordinates), :math:`d=x_{\rm tip}-x_{\rm base}`.

.. list-table::
   :header-rows: 1
   :widths: 22 13 13 13 13 13 13

   * - reading
     - :math:`c=1`, uniform
     - :math:`c=1`, stretch 1.5
     - :math:`c=1`, stretch 2.0
     - :math:`c=0.9`, uniform
     - :math:`c=0.9`, stretch 1.5
     - :math:`c=0.9`, stretch 2.0
   * - bulk byte-equal to the base
     - no
     - no
     - no
     - yes
     - yes
     - yes
   * - bulk: :math:`\max|d|/\max|{\rm bulk}|`
     - 1.49e-2
     - 7.0e-2
     - 1.29e-1
     - 0 (bytes)
     - 0 (bytes)
     - 0 (bytes)
   * - whole vector :math:`|d|/|x_{\rm base}|`
     - 2.7e-2
     - 1.16e-1
     - 2.07e-1
     - 1.2e-16
     - 2.8e-5
     - 3.4e-5
   * - residual of :math:`d` after projection on the dense right kernel
     - 1.7e-14
     - 1.9e-14
     - 3.3e-14
     - not meaningful (:math:`|d|` is rounding)
     - 2.5e-12
     - 1.6e-12
   * - :math:`|Ax_{\rm tip}-Ax_{\rm base}|/|Ax_{\rm base}|`
     - 1.3e-15
     - 1.3e-15
     - 2.1e-15
     - 7.1e-15
     - 8.6e-15
     - 1.1e-14
   * - dense loss byte-equal across the trees
     - yes
     - yes
     - yes
     - yes
     - yes
     - yes

The kernel has dimension 3 at :math:`c=1` and 2 at :math:`c=0.9`; the loss matrix is byte-equal across the two trees on 6 of 6 fixtures, so the equations did not change and only the representative of the solution coset did. The maximum of
:math:`|Ax_{\rm tip}-Ax_{\rm base}|/|Ax_{\rm base}|` is 2.1e-15 over the three :math:`c=1` rows and 1.1e-14 over all six. The whole-vector figure at :math:`c=0.9` is :math:`|d|/|x|`; normalised by the maximum norm it reads 5.4e-5 and 7.2e-5 (the
quality review's figures), and normalised by the trace alone, :math:`|d_{\rm trace}|/|x_{\rm trace}|`, 3.8e-5 and 4.6e-5: three normalisations of one move.

**Mechanism.** At :math:`c=1` the fixed-source solution of a closed pure scatterer is defined only up to the kernel of :math:`A` (a free constant level, and the sawtooth modes). The exit gauge returns the representative orthogonal to the kernel in the
metric of the space. Before this unit the metric was wrong on the trace (counting weights, not the surface integral), so the representative it picked was the :math:`G`-orthogonal projection in the wrong metric. The representative changes while every quantity the posing
fixes (:math:`Ax`, the balance, the keff, the leakage) does not. `[M]` at :math:`c=1` the move :math:`d` is, to 1.9e-14 relative on the uniform mesh and to 4.7e-3 and 3.5e-3 on the two graded ones, a uniform additive constant (the vector of ones lies in the kernel, :math:`|A\mathbf 1|/(|A||\mathbf 1|)` 4e-17 to 6e-17), and the remainder is the
diamond-difference component: the free constant level moved, with a sawtooth part under 0.5 % of :math:`|d|` on the graded rows. `[R]` The uniform mesh moves at :math:`c=1` and not at :math:`c=0.9` because the constant mode's coefficient is a :math:`G`-inner product
that weighs the trace coordinates against the bulk ones, and the face areas (1/3 and 1/2 on the uniform mesh) are not 1; the sawtooth modes of :math:`c=0.9`, on a uniform mesh, see only a constant factor per face block. The size of the change grew with the
stretch on 3 of 3 readings at :math:`c=1` (:math:`|d|/|x|` 2.7e-2, 1.16e-1, 2.07e-1), as the face areas differ more across a graded face; three stretches do not establish a law. At :math:`c=0.9` the trace move on the two graded meshes lies inside the
2-dimensional sawtooth kernel of the all-reflective diamond-difference box, to 2.5e-12 and 1.6e-12. At :math:`c=0.9` the bulk is byte-equal and the only move is the trace's sawtooth component, which the gauge projects.

**What is not a defect.** The move is not a defect of the operator (reciprocity holds on the area-carrying form), and it is not a change of any posed answer; the defect of the counting form was that the gauge's choice of representative rested on a metric that is not the boundary measure.
The adjoint keff moves by the stopping path and not by the form (born at the third prototype layer, shrinking 16 to 230 times at a tolerance 100 times tighter on 7 of 8 problems and agreeing to 4.6e-15 at 1e-14; tracked as #779), and is accepted under W1-P8.

.. _spaces-trace-area-refuted:

Refuted candidates
------------------

Each candidate is refuted *for the question stated*, and the fact it establishes is kept.

- *The area in a leg, as a conjugation of the hand reverse sweeps.* Refuted for "where does the area live so that the adjoint stays derived". Fact: the conjugation closes reciprocity and breaks the plain dot-test of the hand transpose (above).
- *A* ``DualPairing`` *for the leakage.* Refuted for "the leakage as a pairing built in ``sn/solver.py``": a pairing on one label is a scalar, and the partial pairing on the angular label is the retraction ``net_current`` already is. Fact: by Fubini the composition is the
  pairing, and the construction pin of ``test_pairing_sites`` stays at 2.
- *The sign through a metric* (``riesz`` against :math:`\mathrm{Diag}(|c|w)`). Computes :math:`J^++J^-`, off by :math:`(1+\alpha)/(1-\alpha)`; the sign must be a function.
- The hand function ``_trace_flux_weights`` *kept as a second spelling.* It used area 1 in 1-D curvilinear geometry where ``FaceSpec.measure`` is 45.36, 11.94, 201.06 and 37.70; on the four curvilinear 1-D fixtures read for the unit the hand weights missed the oriented current
  by exactly :math:`A_f-1` relative (44.4, 10.9, 200 and 36.7), with kernel dimension 0 there, so no answer reached it.
- *Retiring the keyed door* (R1 of the specification), which was built and reviewed: both consumers then spelled the pair by hand. Refuted for "the leakage and the gauge read the function directly": 218 of 218 mismatched pairs were accepted by the numerics functions and gave a wrong covector. Fact: the pair is made where the key is, in one door.
- *A second keyed door for the covector.* Refuted for "the gauge needs a door of its own": the covector is a function of the first door's operator and reads no pair. Fact: the operator's domain is the face's summand on 74 of 74 faces.
- *One body for the leakage and the covector.* Refuted for "collapse the two summation orders now": it would move leakage bytes (ON10-U5). Fact: they agree to 1.5e-15.
- *A pure* :math:`A_f` *rescale of the stored carries.* The projector is the :math:`G`-orthogonal projection onto a kernel of dimension above 1 (12, 18, 12, 2, 33 and 39 on the six carry rows), so changing :math:`G` changes the angles of the kernel and not only a scale.
- *Recapturing the pinned numbers from production.* A self-pin: the code under test is the reference. The carry rows are held by a live dense-kernel oracle (the SVD of the dense loss and the hand metric).
- *A diamond-difference-named activation row on a bulk detector (S15b).* On the area-carrying form 0 of 43 fixtures activate the DD half; the row is replaced by a form witness (S15f) and a planted witness (S15g).
- *A global change of* ``HalfRange.sign`` *as the sign mutation.* Not local to the door: the global negation refuses with ``ConvergenceClaimError`` on 4 of 8 problems and moves the other 4 by 0.57 to 3.6, and the keep-outgoing and absolute-value variants are refused at collection by the quadrature's mirror-deck certificate (``BoundaryRefused``) and read nothing. The arms of the battery act at the door.
- *The* ``__debug__`` *face-measure check in the gauge's transverse factors.* It cannot fire on a posable problem (one measure per axis on 41 of 41 axes) and is silent under ``-O``; each face placement reads its own face's measure.
- *"The c = 1 move is a defect."* Refuted for "does a posed answer move": the move lies in :math:`\ker A` and no posed functional moves.

.. _spaces-trace-area-remaining:

What remains
------------

- #685 (*One home for a boundary face's surface measure (face_measure), and the 2-D scalar trace it unblocks*) stays open. The SN side is done: the trace form carries the face area and the leakage is its integral. Diffusion still owes what its tag, ``ELEGANCE-DEBT[face-area] #685`` where ``LeakageOperator._areas`` is set, states: three hand products of the area (``apply`` on every slot, the interior assembly, and the boundary-row coefficient), the interior faces, which have no typed face space, and the side test ``label.endpoint == "min"``. The boundary slots' areas already equal the integral of the scalar trace's form (``Diag(A_f)``) byte for byte (12 of 12 arrays on 6 fixtures, one-ulp control). A read of the boundary areas from that integral was made and withdrawn, because it retired no product and added a guard; the debt retires when the faces, interior ones included, are a typed face space whose form carries the area and the flow is the integral of the oriented current, as the discrete-ordinates leakage is.
- #782 (*The trace coordinate of the G-adjoint member lies outside the positive cone on the outgoing slots; the cone predicate and the #636 proof step read it*).
- #783 (*numerics: a dual arrow refuses the covector of its own codomain*): ``oriented_current_covector`` mints the ``Covector`` on the summand's dual directly because ``N.dual().apply(integral)`` is refused on every face.
- #779 (*SN iteration: the stopping tests read unweighted Euclidean norms of packed coordinates*), the adjoint stopping path.
- #680 (*the angular trace metric is* :math:`|\Omega\cdot n|\,w_n` *with no face area*) is answered by this unit and is closed by its merge.
- The cell-moment scope boundary: a trace with a face-moment tail is refused (:ref:`spaces-trace-area-boundary`), and the typed cell-moment factor of W3 retires the refusal. #778 (*SN LD: every multiplying solve raises in the fission gather*) means no solve reaches it today.
- Not derived: the summation by parts is for the Cartesian DD loss and its step 4 is `[R]`; the curvilinear and linear-discontinuous forms are held by the rows named in the claim-by-claim scope after the derivation (the area on the curvilinear faces by row C10 alone), and a derivation script for the Cartesian identity under ``orpheus/derivations/`` is owed.

.. _spaces-trace-area-evidence:

Where it is verified
--------------------

``tests/gates/cross_method/w1/test_trace_area.py`` (rows C1, C2, C5, C6, C7, C9, C12, C13, C14), ``tests/gates/cross_method/w1/test_trace_door.py`` (D1 to D5), ``tests/gates/sn/eigenvalue/test_leakage_pairing.py`` (C3, C4, C10, C11), the re-pointed
``tests/gates/cross_method/w1/test_trace_metric_bytes.py``, the reciprocity rows of ``tests/gates/sn/operators/test_g_adjoint_reciprocity.py`` and ``tests/gates/sn/architecture/test_monomorphic_leaves.py``
(the hand oracle ``g_face_area`` of ``tests/gates/sn/_test_helpers.py``), and rows S15d to S15g of ``tests/gates/sn/solve/test_fredholm_verdict.py``. The three records of the W1 gates (the trace, composite and snapshot records) were re-taken on the macOS arm64
Accelerate host, 827 of 1781, 345 of 1195 and 36 of 336 arrays; the slab and diffusion arrays move 0. Of the 345 moved composite keys, ``tests/gates/cross_method/w1/test_composite_record_hand_oracle.py`` asserts the partition 345 = 120 + 93 + 114 + 18: 120 held by the hand diagonal (``4 eps``), 93 by hand statements of the same diagonal, 114 resting on the base record times an independent hand area (a statement of the change, weaker than the first two) and 18 regression-only (the curvilinear System B's scalar reductions).


.. _spaces-fences:

What is NOT built (the standing seams)
======================================

Stated explicitly so no reader mistakes a chartered design for shipped
machinery, and so the next phase does not re-derive a decision already
taken.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Not built
     - Where it lands, and what stands in for it today
   * - ``SpatialAxis`` / ``QuadratureAxis``
     - **CS2, unscheduled.** The coefficient families need no subclass:
       since S7 one generic coefficient axis carries the basis's layout
       (ruling 81). The only axis subclass is
       :class:`~orpheus.numerics.axis.EnergyAxis`; the spatial factor of
       :attr:`MaterialMesh.bulk_space
       <orpheus.transport.mesh.material_mesh.MaterialMesh.bulk_space>` is
       a generic :class:`~orpheus.numerics.axis.Axis` labelled
       ``"spatial"``, and the quotient point is a generic ``Axis`` on a finite
       set (``Axis.on_finite_set``).
   * - Axis-built COMPOSITE and TRACE spaces
     - ✅ **No fence remains (N05 to N07).** The composite and the trace are
       direct sums of tensor spaces, so every space is a
       :class:`~orpheus.numerics.space.TensorSpace` or a
       :class:`~orpheus.numerics.direct_sum.DirectSumSpace` and
       ``has_coordinate_cone`` answers a ``bool`` on both. ⛔ This row read, from
       its re-measure of 2026-08-24, that the *bulk* half had fallen (on a
       shipped 1-D :class:`~orpheus.sn.problem.SNProblem` the scalar bulk
       ``(energy, spatial)``, the angular bulk
       ``(angular, energy, spatial)`` and the scheme-widened
       ``angular_trial_space`` were all axis-built and reported
       ``has_coordinate_cone is True``), and that what stayed legacy
       (``axes is None``, ``has_coordinate_cone is None``) was the composite
       and the flat trace buffers, because the axis layer did not yet compose
       the block structure. That was the retired axes-less leaf, which had no
       named factors to marginalise over, and it was also why the axis collapse
       pair refused a space of that kind.

   * - :math:`\oplus` composition (direct sums of spaces)
     - ✅ **Landed as an arm, not as a dunder.** The direct sum is the
       labelled arm :class:`~orpheus.numerics.direct_sum.DirectSumSpace`: a sum
       of labelled summand spaces under the block-diagonal metric, of which the
       full field, the coupled system, the angular trace and the radial sums are
       instances. ⛔ This row read *"CS2's opener. The axis layer composes with*
       :math:`\otimes` *only; block/composite structure still rides*
       ``DirectSumSpace`` *and the coupled-block machinery"* until the sum became
       one of the two arms of ``FunctionSpace`` at N07.

   * - The rank-:math:`d` measure-to-axis pairing
     - **CS2.** A :class:`~orpheus.numerics.measure.DiscreteMeasure` is
       a flat atom list, so :meth:`Axis.of_measure
       <orpheus.numerics.axis.Axis.of_measure>` mints at rank 1;
       the rank-:math:`d` arm of :attr:`MaterialMesh.bulk_space
       <orpheus.transport.mesh.material_mesh.MaterialMesh.bulk_space>`
       therefore is an axis on a finite set (``Axis.on_finite_set``), with no atoms of its own, **by contract** (G6b),
       gated as such. Inverting that row is a deliberate CS2 act. Until
       then a rigid shift of a :math:`d \ge 2` mesh is the same space
       while a shifted 1-D slab is not (ruling 85,
       :ref:`spaces-axis-origin`).
   * - ``FunctionSpace.manifold`` — the level-1 slot
     - **#429 tracker 2.0c.** A space records the index shape of its
       DOFs and not the point set those DOFs discretise, so the
       manifold is smuggled through a NAME STRING. ✅ **Half discharged
       2026-09-01 by tracker 2.1**: ``basis/indicator_basis.py`` used to
       hard-code ``f"L2[coarse_cells_R{self.ndim}]"`` — **false** for the
       energy-grid basis, an index partition calling itself spatial, and
       ``==``/hash-equal to a same-sized spatial space — and now derives
       ``f"L2[coarse_cells({self.domain.name})]"`` from a
       :class:`~orpheus.geometry.manifold.Manifold` the caller declares.
       ⚠ **What remains is that the SPACE records only the string.**
       `[M]` both producers now interpolate a typed
       :class:`~orpheus.geometry.manifold.Manifold` — ``measure.py:371``
       is ``f"L2[{self.support.name}]"`` since tracker 2.0c retyped
       ``support``, and the indicator basis is the line above — but a
       ``FunctionSpace`` still holds the resulting *name*, so the two
       producers agree by discipline rather than by construction.
       The agreement is pinned where each producer lives:
       ``tests/gates/mesh/test_mesh_yields_an_indicator_basis.py``
       ``::test_the_mesh_frames_two_halves_name_one_manifold`` for the
       mesh's indicator basis against its volume measure,
       ``tests/gates/data/test_energy_grid.py``
       ``::test_the_energy_grids_frame_halves_name_one_manifold`` for the
       energy grid's frame, and
       ``tests/gates/numerics/test_basis_domain.py::test_d6`` for the
       numerics producers (until the layer DAG Phase 2 refresh, 2026-11-01,
       ``test_d6`` held the mesh and energy-grid pairs too).  On this
       row's date it also pinned the one pair that
       did not yet agree in spelling (``LossKernelBasis``'s bare label
       against ``IndexSet``'s ``index(...)``); 2.0c discharged it by
       having the measure read ``support=basis.domain``, and since the
       space-membership unit U3 (2026-10-31) that basis is
       ``OrthonormalSpanBasis``, built in
       ``orpheus/numerics/kernel_projection_gauge.py`` with the same
       ``support=basis.domain``, so ``test_d6`` pins only the basis's half
       (its ``domain`` is ``IndexSet(label)``, named ``index(<label>)``). ⛔ This clause read *"`[M]` ``measure.py:331``
       still derives ``f"L2[{self.support}]"`` from a ``str``"* until
       2026-09-01: true when written, and repealed hours later by 2.0c,
       which is the campaign's own step. The level-1 view of this seam,
       and the rest of that migration, is at :ref:`manifold-seams`.
   * - The identity flip (an axis-built space IS its axis tuple)
     - ✅ **LANDED 2026-09-07 — the identity flip, CS4c step 6**
       (structural ``__eq__``), and made one key at S7
       (:ref:`spaces-identity-key`): an axis-built space is its axes and
       their dense overlay; an axes-less leaf (retired at N07) was its class, name and
       shape, which for the digest-named leaf classes IS content
       identity; a composite is its members' keys; one of each is never
       the same space.
       ⛔ This row read *"S3. Until then the derived name is the bridge,
       and axes is declared compare=False"* until 2026-09-07. Its first
       half is now history
       (:ref:`spaces-identity-bridge`); its second was never the whole
       mechanism — the field stays ``compare=False`` so a subclass's
       dataclass-generated ``__eq__`` never reaches an ndarray, while the
       manual ``__eq__`` reads it. ⚠ The "S3" of that retired sentence is
       this plan-internal step, NOT the landed **CS4b S3** content-digest
       re-key that gave the composites and trace spaces their names —
       which is why the landed thing is named *the identity flip* here
       and everywhere after it.
   * - Retiring the densifying ``__mul__``
     - ✅ **LANDED 2026-09-07 — CS4c step 6 item 6.2a.** ``*`` survives
       and stopped densifying: the dense outer-product weights builder
       and the mixed-product bridge that fed it are gone, and a product
       never populates ``inner_product_weights``. What remains of the
       twin is *axes-lessness*, not densification — ✅ item **6.2c-ii**
       (2026-09-08) axis-ified both angular heads and closed that for the
       un-widened product, and ✅ item **6.2c-iii** (2026-09-08) closed
       it for the WIDENED one too, by making the tail the discretization
       scheme's own MODAL ``moment_axis`` and retiring the axes-less
       ``SpatialMomentSpace`` (:ref:`spaces-moment-head-axis-built`).
       ⛔ This clause read *"a WIDENED moment product is still axes-less,
       because its* ``SpatialMomentSpace`` *tail is"* until 6.2c-iii
       landed the same day.
       ⛔ And this row read *"CS2. The legacy* ``*`` *path is documented
       above and kept working; its own gates live in a separate test
       module so the retirement is a file-level move"* until
       **2026-09-07**. The
       first clause is now history; the **second was wrong about the
       mechanism**, and the landing says so. A gate that pins
       *behaviour* migrates with the behaviour, it does not travel with
       a file: ``test_space_algebra.py``'s two dense-slot rows
       (``test_inner_product_factorises_weighted``,
       ``test_inner_product_mixed_euclidean_and_weighted``) and
       ``test_space_of_axes.py``'s mixed-product third leg were
       **re-keyed in place** onto the factored metric's applied VALUES —
       each still asserts the same outer product, now as
       ``tp.apply_metric(...)`` rather than as a stored tensor — and the
       new arm-agreement band lives in
       ``tests/gates/numerics/test_tensor_product_metric_is_factored.py``. No
       file moved.
   * - The condensation morphisms on :math:`V` / :math:`V^*`
     - **Campaign 2.** Declared at
       :ref:`spaces-vv-collapse-hook`; the axis records the group
       structure they will consume. (This row said "S7" until
       2026-08-24 — a colliding plan-internal step number, see the
       warning at that anchor.)
   * - ``Medium`` and the mesh-conformity guard
     - **CS1.5.** See :ref:`spaces-symmetry-monotonicity`.
   * - Making the operators' ``space`` slot mandatory
     - ✅ **LANDED, in two halves.**  The *carrier* half — a
       constructor that will not build an unbound operator — landed
       for :math:`C` / :math:`S` / :math:`F` and the energy bindings
       at CS4c K2b / step 2 / step 3 / step 5 (two mandatory
       keyword-only ends on
       :class:`~orpheus.transport.operators.bound_operator.BoundOperator`).
       The
       *declaration* half — the ends a leaf ANNOTATES — landed for the
       :math:`L` and :math:`B` family at **CS4c step 6 item 6.4**
       (2026-09-07, ``550be030``): the eight ``domain`` / ``codomain``
       properties on
       :class:`~orpheus.sn.operators.streaming.StreamingOperator`,
       :class:`~orpheus.sn.operators.boundary.SNBoundaryOperator`,
       :class:`~orpheus.sn.operators.boundary.RadialCharacteristicBoundaryOperator`
       and
       :class:`~orpheus.sn.operators.boundary.SNMaskedBoundaryOperator`
       read ``FunctionSpace``, not ``Optional[FunctionSpace]``.  A
       bound leaf's ends are never ``None``.
       ⛔ This row read *"CS4. Every operator's* ``space`` *is still*
       ``FunctionSpace | None``\ *; a* ``None`` *operand makes the
       composition guard skip rather than validate"* until 2026-09-07.
       Its first clause is now history.  Its second was a claim about a
       mechanism that **had already been repaired elsewhere**: the
       composition guard's skip is keyed on the runtime VALUE, not on
       the annotation, and no L/B binding has answered ``None`` since
       the ends became mesh-derived properties; the sibling story that
       an unbound end made the ``.H`` metric branch conditional stopped
       being true at CS4c **step 1**, when
       :class:`~orpheus.numerics.operator.AdjointOperator` began
       REFUSING an unbound inner outright.  Item 6.4 is therefore
       TYPING-ONLY — no value moves — and the honest reading of the
       flip is that it makes the type system state a law the runtime
       already enforced.  ⚠ One deliberate exception survives, and it
       is not an oversight:
       :class:`~orpheus.sn.operators.boundary.RadialCharacteristicBoundaryOperator`\ 's
       CONSTRUCTOR parameter stays ``DirectSumSpace | None``, because
       the constructor **is** the narrow — its guard ("the pose carries
       no ψ½ ray") has two witnesses that pass a runtime ``None`` on
       the slab, and flipping the parameter would make a
       runtime-reachable guard statically unreachable (the harmful-stub
       trap).  The row is about the ENDS a leaf declares, not about
       every parameter that mentions a space.
   * - A CHOSEN curvilinear moment mass
     - **Not scheduled here — and the reason is a split, not a delay.**
       P7 landed the *machinery* for a non-Hadamard metric; which
       :math:`G` a curved chart's multi-moment cell wants is a
       **value** question, pinned by physical functionals and needing
       the cell-solve consumer of `#158
       <https://github.com/deOliveira-R/ORPHEUS/issues/158>`_. The
       scheme family still refuses, now naming that one blocker.
       Expressible is not known
       (:ref:`spaces-metric-not-on-the-axis`).
   * - The Riesz legs (♭ / ♯)
     - **Landed after this table was written.** The leg is one operator,
       :class:`~orpheus.numerics.operator.RieszLeg`: ``RieszLeg(space)`` (♭,
       applies :math:`G`) and ``RieszLeg(space.dual())`` (♯, applies
       :math:`G^{+}`), and
       :class:`~orpheus.numerics.operator.AdjointOperator` IS
       :math:`A^{*} = \sharp_{A.\mathrm{domain}}\circ A.\mathrm{dual}()
       \circ \flat_{A.\mathrm{codomain}}` — P7's metric family is
       the one metric arithmetic they wrap, as this row anticipated, so
       there is no third spelling of it. Their definition is
       :ref:`spaces-riesz-legs`; the landing is recorded in the SN
       development history (the Riesz-legs entry).
   * - A typed carrier for the operator algebra, and elements typed on :math:`V^{*}`
     - **Owed by** `#664 <https://github.com/deOliveira-R/ORPHEUS/issues/664>`_
       (the action sites and the fission operator's
       ``InnerProductFunctional`` pass bare arrays) and by the co-vector
       unit of ``.claude/plans/space_membership_covector_gauge.md`` with
       `#633 <https://github.com/deOliveira-R/ORPHEUS/issues/633>`_ (a
       field on a dual space still carries its primal space). What stands
       in today is the shape leg of :ref:`spaces-membership`: a bare
       array's shape is parsed on every run since U1b, but a bare array
       cannot answer which space it belongs to, and the full-field
       composite hands its blocks coordinates instead of members (#666).
   * - The consumers of the trial/test pair
     - **Not built at the tip.** The hubs (the S\ :sub:`N` problem, the diffusion mesh, the homogeneous problem) declare no pair, so
       :class:`~orpheus.transport.four_spaces.FourSpaces` has no consumer, and neither have its two pairing verbs (:ref:`spaces-pairing-sites`); and no operator merges an axis of a field by its variance, so the coarse-balance law is
       witnessed on a toy only. What stands in today is the pair built by hand in its gates (:ref:`spaces-trial-test-limits`).


.. _spaces-development-history:

Development history
===================

Reverse-chronological (latest first) changelog of the architectural
milestones of *this page's* subject — the space layer. The field
algebra's own changelog is on
:doc:`/theory/foundations/field_algebra`, the operator algebra's on
:doc:`/theory/foundations/operator_algebra`, and the S\ :sub:`N`
solver's is :ref:`sn-development-history`. Entries marked *(in
development)* live on an unmerged feature branch and have no landed
merge-to-``main`` hash yet; trust ``git`` over this table for merge
status.

.. list-table::
   :header-rows: 1
   :widths: 10 50 12 28

   * - When
     - Architectural milestone
     - Issue
     - Where
   * - 2026-12-14
     - **An axis stores one object, an index set with a form, and nothing records what minted it (N12 of wave 1 of the ontology chart).**
       The closed sum ``Axis.origin`` (``FromMeasure``, ``FromQuadrature``, ``FromBasis``, ``FromFrame``, ``Declared``) and the slot that held it are retired; ``Axis.formed`` is a ``FormedIndexSet``, the index set the closed sum
       ``Points | Coefficients`` and the form the existing ``DiagonalMetric | DenseMetric | NoForm``, and points under a diagonal form are a ``DiscreteMeasure`` (:ref:`spaces-axis-origin`). A ``Quadrature`` IS a
       discrete measure, its level structure is derived from its nodes and the polar invariant it declares, and the declaration, the ``fibration``, is the one identity part added to the eight (:ref:`spaces-generator-why-quadrature`,
       :ref:`discrete-measures-levels-derived`). A completion changes the form and keeps the index set, and a restriction is keyed on its parent's index-set key (:ref:`spaces-axis-completion`, :ref:`spaces-axis-restriction`;
       the defect the old completion carried is ERR-131). The four boundary families are admitted by one law, ``trace.carries`` (:ref:`the one door law <bc-one-door-law>`). Why: the five arms of the origin sum were one object seen five times
       (the measure was the rule minus its side channels, the rule's levels a function of its nodes and a declaration), so provenance was stored beside content that already said it, and a converting spelling had
       to forget the difference at every reader. What moved: 442 of 610 axis digests and 13 of 13 space names (the support of a bare axis, the typed hemispheric support, the restriction key, the fibration), no computed value
       (:ref:`spaces-axis-digest-record`); the level values of the level-symmetric rule differ between hosts by up to 17418 units in the last place, one ill-conditioned root-find (#550), so the gates read structure on every host
       and values on the recording host (:ref:`the level values by host <discrete-measures-levels-host>`). Refuted: the held measure, stored ``levels`` and ``fold``, a second origin arm for the rule, the wrapper that kept the rule beside the counting form
       (:ref:`spaces-generator-why-quadrature`). Open: the level-merging fold (#800), ``EnergyAxis.with_form`` dropping the edges (follow-up D4 of the unit), the cut's refusal owned by ``TraceRestrictionOperator.onto`` (#761).
     - #794
     - ``refactor/ontology-w1-794`` (in development: trust ``git`` for merge status)
   * - 2026-12-11
     - **Production declares the trial/test pair, and the energy window closes (N11a of wave 1 of the ontology chart).**
       ``FunctionSpace.functions`` is the one verb of the nodal test space, ``TrialTest.nodal`` the one door that derives the pair, and the three hubs declare ``four_spaces`` with the labels they test at nodes
       (:eq:`spaces-test-space-verb`, :eq:`spaces-production-pair`). ``flat_on``, ``sharp_on`` and so ``flat``, ``norm`` and ``inner_product`` refuse a selected formless label through the one predicate
       ``formed_labels_in``; ``apply_metric`` and its inverse are permanent partial verbs, and the seven readers of the partial form are those of the Euclidean completion (:eq:`spaces-formless-refusal`). The completion
       family is realised on the sum arm and keeps the carrier (:eq:`spaces-sum-completion`), ``euclidean_norm`` is the norm of the completion on the stored coordinates and ``Field.l2`` calls it
       (:eq:`spaces-completion-norm`), the contraction has one body (:eq:`spaces-contraction-one-body`) and ``HilbertMetric.pairing`` and ``Field.inner_product`` are retired. The reaction rate's covector is
       the integral pulled back through the cross section's multiplier by ``integral_pullback_covector``, and ``IntegratedReactionRate`` moves to its own module. Bit identity: 600 of 600 ``l2`` calls, 74 of 74 rate-covector readings, 4975 of 4975 solver readings (unit reports).
     - none
     - ``refactor/ontology-w1-n11`` (in development: trust ``git`` for merge status)
   * - 2026-12-09
     - **The carrier of a sum is the tensor arm's, and a face field is the element of its sum (N10b of wave 1 of the ontology chart).**
       ``SumCarrier`` (a pair of zero-argument factories) is deleted into :class:`~orpheus.numerics.space.CarrierSpec`, whose mints are any callable ``(values=, space=)``, so a ``Member`` subclass and a composite's builder
       are one door (:eq:`spaces-direct-sum-carrier`); ``FunctionSpace._settled`` is the one settle rule both arms end a derivation in (the carrier is kept on the space and its all-slot dual, 88 of 280 spaces of the installed face sums, and dropped on the
       other 192). Each concrete leaf of the ``FaceField`` family answers ``summand_labels``, ``block``, ``blocks`` and ``with_blocks`` over the one packed buffer, so the primal sum has one element form per carrier and the flat arm of
       ``DirectSumSpace.inner_product`` and its two debt tags are deleted. The sum's pairing is the loop over its summands in label order (:eq:`spaces-direct-sum-pairing`): 32 of the 105 stored ``inner_product`` and ``norm`` keys of the composite record move
       (13 ``primal.inner_product``, 15 ``dual.inner_product``, 3 ``timed.inner_product``, 1 ``primal.norm``; at most 2.2323549e-15 relative), no other of its 1195 arrays, and each is held to the packed hand statement within the bound of two associations
       (:eq:`spaces-direct-sum-pairing-bound`). keff, the leakage at every call and the flux and trace are byte-identical on 8 of 8 albedo problems.
     - #760
     - ``refactor/ontology-w1-n10b`` (in development: trust ``git`` for merge status); the commit ``docs(theory): the carrier of a sum (Closes #760)``
   * - 2026-12-09
     - **The diagonal form's two ends have one spelling, whatever the origin of its axis (N10a of wave 1 of the ontology chart).**
       The diagonal frame head alone applied its integrated end as ``(1/w) x`` with ``1/w`` masked at ``w > 0``; it now takes the spelling of every diagonal factor: its density end
       is ``w * x`` and its integrated end is the dual metric of the form, ``x / w``, written exactly ``0.0`` where ``w == 0`` (:ref:`spaces-tensor-of-factors`, equations
       ``spaces-diagonal-ends`` and ``spaces-diagonal-ends-dead``). ``_masked_reciprocal`` and its four debt tags are deleted; ``Entry`` keeps its dual-metric arm (771 of 2604 factors carry it).
       Why: one form, one arithmetic. The mask protected nothing a diagonal head can reach (a negative Gram diagonal takes the dense verdict). The last bit of 12 of 336 harness arrays, 18 of 147 dual
       arrays and 14 of 1195 composite arrays moves (at most 3.77e-16 relative), each held to a hand statement; keff and every flux array are byte-identical on 27 of 27 solves, 6 of which (the box) reach the changed head form; the sign of a zero at a dead slot flips.
     - #756
     - ``refactor/ontology-w1-n10a`` (in development: trust ``git`` for merge status)
   * - 2026-12-08
     - **The dual pairing of a space with its derived partner, and the four reaction-rate contractions as ``covector.evaluate(member)`` (N09 of wave 1 of the ontology chart).**
       :class:`~orpheus.numerics.pairing.DualPairing` is ``(left, on)`` with the partner derived, ``left.riesz(on=on).dual()``, and the value ``covector(x).evaluate(y)``
       (:ref:`spaces-pairing-object`); ``DirectSumSpace.flat_on`` and one operand contract (coordinates) on both arms; the two ``FourSpaces`` verbs are its only production constructions
       (:ref:`spaces-pairing-sites`). Why: a pair of stored spaces needs four invariants, five messages and an order of checks that a derivation makes unnecessary; the user ruled on 2026-12-07 that a
       contraction is spelled by its covector (the chart's "only spelling" cell is amended), that an integrated factor in ``on`` pairs through the inverse of the form (the refusal of the first
       draft is lifted), and that the singular-slot guard is retired (:ref:`spaces-pairing-refused`).
     - —
     - ``refactor/ontology-w1-n09`` (in development: trust ``git`` for merge status)
   * - 2026-12-08
     - **The singular-slot guard is retired: the section and the pullback over a density slot whose form is singular on the slot take the minimum-norm representative (#776 item 1).**
       The refusal that #774 shipped on that slot (the section's mass, apply and ``of``, and the pullback's apply)
       is deleted with its ``SCOPE-BOUNDARY[guard]`` tag; the embedded constant is :math:`G_D^{+}u_I`, the member of
       the coset orthogonal to the form's kernel in the Euclidean product of the basis coefficients, which is the
       constant's own coefficient vector on every head the tree ships. Why: the mass and the synthesized function do not
       move under a kernel shift and the coordinates, a gauge, are read by 0 of 5 production sites; the user ruled the
       retirement on 2026-12-07 and the alternative, a gauge named on ``Subquotient``, was not built. The history of
       the guard, its three keys and the ruling are the box "First got wrong: a guard on the singular slot" of
       :ref:`spaces-axis-unit-chart`; the law is that section, and ERR-128 of :ref:`theory-verification-error-catalog`
       carries the gates.
     - #776
     - ``fix/776-retire-singular-slot-guard`` (in development: trust ``git`` for merge status)
   * - 2026-12-07
     - **The trial/test pair, its derivation law and the four spaces of a transport problem (N08 of wave 1 of the ontology chart).**
       :class:`~orpheus.numerics.trial_test.TrialTest` holds ``(trial, test, node_tested)`` and derives
       ``residual_space = test.dual().riesz(on=node_tested)`` and ``functional_space = trial.dual().riesz(on=node_tested)``, each one call on the whole space
       (:ref:`spaces-trial-test-law`); its walk refuses three defects, the label set goes through the space algebra's one parse, and slot order is part of the
       tree (:ref:`spaces-trial-test-checks`). :class:`~orpheus.transport.four_spaces.FourSpaces` reads the four members as flux, source, importance and response.
       Why: the residual and the output functional live in the duals of the test and the trial spaces, with the chart carried back through the form on the node-tested
       labels; a per-label enumeration of testing kinds carried the same information with entries that could only be refused, so the datum is a set
       (:ref:`spaces-trial-test-refused`). The coarse-balance law is witnessed on a toy built as a pair (:ref:`spaces-trial-test-merge`).
     - —
     - ``refactor/ontology-w1-n08`` (in development: trust ``git`` for merge status)
   * - 2026-12-07
     - **The unit states the chart it is written in, and the covector, the section and the pullback are read from it
       (#774).** Every origin arm of the time answered
       :attr:`Axis.unit_chart <orpheus.numerics.axis.Axis.unit_chart>` (``FromFrame``: ``INTEGRATED``; the other four:
       ``DENSITY``; the index set states it since unit N12); :meth:`Factor.unit_in <orpheus.numerics.factor.Factor.unit_in>` returns the constant function's
       coordinates in a requested chart, with the two named reads
       :meth:`~orpheus.numerics.factor.Factor.integration_covector` (the chart opposite to the slot's) and
       :meth:`~orpheus.numerics.factor.Factor.embedded_constant` (the slot's own). The retraction's covector, the
       section's mass and divisor, the pullback's constant and the space's ``integral`` read them, so a slot off its
       unit's chart (a nodal axis in the integrated chart, a frame head re-charted to density) integrates correctly: the
       covector had been the slot's form applied to the bare unit whatever the chart (the retraction returned
       ``sum(psi / V)`` for the plain sum on cells, and twice the integral on a Gauss-Legendre head re-charted to density). ``FunctionSpace.integral`` became abstract (19 abstract members; each arm
       builds it), the private ``_axis_block`` retired, and ``VarianceChart`` moved from ``orpheus.numerics.factor`` to
       ``orpheus.numerics.axis`` with no alias. The row shipped one refusal, a declared scope edge: a DENSITY slot of a
       frame head whose form is singular on the slot's space, where the constant is a coset (retired by #776 item 1,
       the 2026-12-08 row). The mass's zero floor takes the scale of the whole axis, so a
       slot whose constant is quotiented out is refused (:ref:`spaces-axis-unit-chart-zero-mass`).
       See :ref:`spaces-axis-unit-chart` and ERR-128 of
       :ref:`theory-verification-error-catalog`.
     - #774
     - ``fix/axis-unit-chart`` (in development: trust ``git`` for merge status)
   * - 2026-12-06
     - **The function space is a closed sum of two arms, the dual is a verb, and the legacy leaf is deleted
       (N07 of wave 1 of the ontology chart).**
       ``FunctionSpace`` is abstract with exactly two ``@final`` arms,
       :class:`~orpheus.numerics.space.TensorSpace` and
       :class:`~orpheus.numerics.direct_sum.DirectSumSpace`; a third class is refused when it is defined
       (``FUNCTION_SPACE_ARMS`` now holds two names), and the closed sums that code branches on are
       ``SpaceArms = TensorSpace | DirectSumSpace`` and ``VarianceArms = Variance | FormlessVariance``.
       Deleted: ``DualSpace``, the last class that built a legacy leaf (a space made from a name, a shape and two
       optional stored fields, with no factors); the stored fields ``name``, ``shape``, ``inner_product_weights`` and
       ``metric`` (the name and the shape are derived by each arm); ``_resolved_metric`` (the metric over every
       slot of a tensor space is ``TensorSpace._whole_metric``); the leaf's three construction guards, which had no
       constructible witness on any space; ``_no_factors``, ``_refused_legacy_metric_field`` and ``_held``
       (the abstract verb ``factor_labels`` answers the question on both arms); and the tag ``#759``. The dual is the
       verb ``V.dual()`` of each arm (:ref:`spaces-dual-space`). The interior of a full field is a tensor space by type,
       read once in ``bulk_and_trace`` after the one predicate ``is_full_field``, and a plain scalar end of an energy
       binding is refused by arm. ``has_coordinate_cone`` lost its ``None`` answer with the leaf. Why: after N06 the dual
       class was the only builder of a leaf, and the dual needs no object of its own once each arm flips its own slots
       (:ref:`spaces-metric-three-sources`, :ref:`spaces-dual-space`). The prose that described the leaf and the
       dual class was rewritten at the tip; the censuses of its names are the commit's body.
     - #759
     - ``refactor/ontology-w1-n07`` (in development: trust ``git`` for merge status)
   * - 2026-11-20
     - **The cross-class source dunder and BulkField.CONTAINS retired; the
       angular mass single-sourced on the section.** The dunder was the
       pullback :math:`\pi^{*}` spelled outside its type, with no division
       by the mass, summing two dimensionally different rates; its only
       production caller, ``AngularLift._combine``, already divided by the
       mass first. The isotropic source enters through the section
       :math:`E` (``AngularSourceSink.from_isotropic``, and
       ``AngularLift._combine`` as the one combine); ``ScalarSourceSink +
       AngularSourceSink`` is refused by ``Field._check_partner``. The
       divisor of the producer-side :math:`1/W` is the section's mass, the
       correctly rounded sum of the stored weights, for every reader.
     - #708, #288
     - refactor/ontology, W0 sub-unit angular-mass (2026-11-21)
   * - 2026-11-02
     - **The flat chart is a concept of the space** (#683). The space
       gained :attr:`~orpheus.numerics.space.FunctionSpace.n_coordinates`,
       the length of its C-order flat chart, and three functions beside
       the membership parse: :func:`~orpheus.numerics.space.coordinate_space_of`
       (the Euclidean coordinate space an unposed carrier acts on),
       :func:`~orpheus.numerics.space.admit_matrix` (a matrix and its ends
       parsed into two charts; a matrix is
       ``(codomain.n_coordinates, domain.n_coordinates)``, posed on both ends
       or on neither) and
       :func:`~orpheus.numerics.space.act_on_flat_coordinates` (one action,
       parsed at the source's action verb, a payload folded into one column
       axis, the result in the target's exact shape; the transpose is the
       same call with the ends swapped). The hand-spelled
       ``int(np.prod(space.shape))`` of the composites, the direct-sum
       action, the predicted kernel and the S\ :sub:`N` gauge weights read
       ``n_coordinates`` (:ref:`spaces-flat-chart`).
     - #683
     - *(in development)*, branch ``fix/683-assembled-operator-membership``
   * - 2026-10-30
     - **One parse at the domain; every extension named** (unit U1b of
       ``.claude/plans/space_membership_covector_gauge.md``). Membership is
       one parse with two legs, both on every run: the identity leg on the
       space, and the shape leg in the new bottom-tier module
       :mod:`orpheus.numerics.coordinate_space` (exact, and leading for
       :math:`A\otimes I_P`), so the objects below the space (measure,
       metric blocks, basis contractions, the inner-product functional)
       parse their own domains. The ``__debug__`` tier retired. The
       diagonal engine is minted with its domain shape and the positions
       its coefficient spans, read by label through
       ``positions_spanned_by``. A plain binding admits a typed member of
       its end (D1). Every production admission routes through the
       primitive; ERR-122 is closed on every path
       (:ref:`spaces-membership`).
     - #664, #669
     - ``53736b2b``, ``ab37d078``, ``123166fb``,
       ``ef113fdd``, ``112106eb``, ``6b4f342e``, ``f04c96de``,
       ``4882293a``, merged @ ``1c1d8d1c``
   * - 2026-10-30
     - **The co-vector, and a form only on a Modal axis** (unit U2 of
       ``.claude/plans/space_membership_covector_gauge.md``). U2a: a dense
       form is positioned only on a Modal axis, because a nodal axis with
       ``weights=None`` carries the counting measure; this closes the
       energy-block overlay leak, ERR-121
       (:ref:`spaces-form-only-on-a-modal-axis`). U2b:
       :class:`~orpheus.numerics.space.Member` became the frozen pair that
       :class:`~orpheus.numerics.field.Field` and the new
       :class:`~orpheus.numerics.space.Covector` share; ``V.flat(w) = G w``
       is the co-vector's one mint, ``V.unit`` the constant function's
       coordinates, and the raising leg asks :math:`V^{*}`
       (:ref:`spaces-covector`). U2c: the reaction rate is
       ``flat(σ)`` paired with typed fluxes in S\ :sub:`N`, diffusion and
       homogeneous, ``V.integral = flat(unit)`` replaces two hand-spelled
       :math:`\langle 1,\cdot\rangle`, and the carry fixture's 36 moved
       keys are a declared delta (:ref:`integrated-reaction-rate-keff`).
     - #664
     - ``138f7d02``, ``64cc3a7a``, ``36dbac9d``,
       merged @ ``1c1d8d1c``
   * - 2026-10-30
     - **Membership is a verb of the space** (unit U1 of
       ``.claude/plans/space_membership_covector_gauge.md``). The space
       gained :meth:`~orpheus.numerics.space.FunctionSpace.coordinates_of`
       for its scalar verbs (an exact member) and
       :meth:`~orpheus.numerics.space.FunctionSpace.leading_coordinates_of`
       for its actions (a leading member, a trailing batch carried as
       :math:`A\otimes I_P`). A typed member is compared by content
       identity on every run; a bare array is shape-checked under
       ``__debug__`` only, by the user's ruling R1. An axes-less space's
       identity key gained the content of its weights and metric (the U1
       qa review). The field's ``l2`` and
       ``inner_product`` pass the field itself, and the two tests that
       paired over a payload are re-posed on ``V * P``. Routing the
       raising leg through the dual space was tried and reverted (a test
       double's dual did not type its carrier; it landed in U2b). Typing
       the full-field composite's blocks was tried and refused on a dual
       space, where the blocks carry the flux role (#633,
       :ref:`spaces-membership`).
     - #664
     - ``d362f02f``, merged @ ``1c1d8d1c``
   * - 2026-10-25
     - **The spatial-moment axis points at a basis** (layer DAG ruling 19,
       the moment-basis carve). Numerics gained the interval Legendre basis
       and the tensor product of bases, with their layouts
       ``PolynomialLayout`` and ``TensorLayout`` (which joined
       ``FromBasis.kind``'s match), and the composition rule
       :func:`~orpheus.numerics.space.factor_tail`. The linear-discontinuous
       scheme's moment axis moved from ``Declared(Modal(e_0))`` to the
       ``FromBasis`` head of its cell basis, so ``Declared`` keeps three
       shipped axes; the layout module ``orpheus.numerics.moment_layout``
       retired, its counting functions read off the basis and its rank
       predicates moved to the field layer. Why the head and not a frame:
       :ref:`spaces-cell-basis`.
     - #423
     - ``a838c31e`` (S1, S3), ``9a82e5b3`` (S4, S5 and the review
       fixes)
   * - 2026-10-22
     - **An axis is identified by what fixes its space, and a space by
       one key** (numerics untangling, package S7, halves S7a and S7b;
       rulings 58, 63, 64, 71, 81 to 88; #631). The provenance slot became
       the closed sum ``Axis.origin`` (``FromMeasure``, ``FromQuadrature``,
       ``FromBasis``, ``FromFrame``, ``Declared``), from which the kind,
       support, atoms and layout are derived; the axis content gained the
       support, the atoms and the coefficient layout; ``FunctionSpace``
       gained ``identity_key()``, the one definition of ``==`` and
       ``hash``, which separates all six measured collisions;
       ``FunctionSpace.of_measure`` and ``FunctionSpace.of_basis`` became
       the two coefficient- and sample-space mints; the basis carries its
       layout (``orpheus.numerics.coefficient_layout``), so the two head
       space classes, the two family axis subclasses, the ``MomentHead``
       protocol and ``TensorProductSpace.find_factor`` retired onto one
       generic coefficient axis and the door ``moment_head_axis``. See
       :ref:`spaces-axis-origin`, :ref:`spaces-axis-identity`,
       :ref:`spaces-identity-key` and :ref:`spaces-moment-head`; the full
       record is the row of :ref:`operator-algebra-history`.
     - #631
     - ``[LANDED e80ec738]`` (S7a ``47e7bfaa``, S7b ``ac6c6558``, the inverse-face fix ``96ec89fd``, docs ``56b3ef92``)
   * - 2026-10-19
     - **The axis owns its unit, and the marginal is built from it**
       (numerics untangling, package S1; rulings 36 to 41). Every axis
       carries :attr:`~orpheus.numerics.axis.Axis.unit`, the coordinates
       of the constant function :math:`1` in its own representation,
       minted with the axis: all ones on a ``NODAL`` axis; :math:`e_0` on
       the continuum Legendre and harmonic heads; the moments
       :math:`\Phi^{\mathsf T} w = B e_0` on a head a frame has dressed;
       :math:`e_0` on the LD spatial-moment axis. Ruling 41 makes the
       kind a closed sum, ``BasisKind.NODAL | Modal(unit)``: the modal arm
       is the value class :class:`~orpheus.numerics.axis.Modal`, which
       carries the unit, ``Axis.unit`` is read from the kind, and a modal
       factor without a unit cannot be spelled; the unit is content on
       modal axes only by that type, so every nodal digest is unchanged.
       The metric block :math:`G_k` has one answer,
       ``FunctionSpace._axis_block(k)``, shared by the space's metric and
       the covector. The three arrows
       move to :mod:`orpheus.numerics.axis_marginal` and are built as
       :math:`R = (G_k u)^{\mathsf T}\otimes\mathrm{id}`,
       :math:`\pi^{*} = u\otimes\mathrm{id}` and :math:`E = (u/\langle
       m,u\rangle)\otimes\mathrm{id}` by
       ``AxisRetractionOperator.of(space, label)`` /
       ``AxisSectionOperator.of(space, label)``, with the correctly
       rounded mass (``math.fsum``, ``AxisSectionOperator.mass``) as the
       divisor. The modal marginal
       becomes an integral (:eq:`spaces-axis-marginal-integral`), so the
       MODAL refusal and the "two measures on one block" refusal retire;
       the single-region indicator frame the mint built and discarded
       (``frame._collapse_pair``) is deleted, and so are the space's
       ``retraction``, ``section``, ``riesz_lower`` and ``riesz_raise``.
       The divisor moved on 68 of 120 shipped rules (up to 39 ULP).
       Record: :ref:`spaces-axis-unit`, :ref:`spaces-collapse-pair`.
     - —
     - ``5f850a69``, ``71896877``
   * - 2026-10-02
     - **The retraction's adjoint is minted as the pullback** (#405 P1
       step 6). :class:`~orpheus.numerics.axis_marginal.AxisPullbackOperator`,
       the plain broadcast :math:`\pi^{*}`, is minted by the retraction
       from the same induced data, ``R.H`` returns it (it was the generic
       metric sandwich, 1 to 3 ULP away), ``R.H.H is R``, and a second
       one cannot be minted. The mint admits only product metrics: the
       marginal keeps every positioned form of the axes that remain
       (it dropped them, a defect reached by 0 of 1 891 suite mints), and
       a collapsed axis carrying a form is refused. Two space verbs,
       :meth:`~orpheus.numerics.space.TensorSpace.without_axis` and
       :meth:`~orpheus.numerics.space.TensorSpace.with_axis`, over one
       overlay reader. The S\ :sub:`N` adjoint entry lifts its detector
       by :math:`R^{\dagger}`, bit-exact. Record:
       :ref:`spaces-collapse-pair-pullback`.
     - #405
     - ``61f82a18`` on ``main``
   * - 2026-10-02
     - **The axis and every space-name digest move onto the one content
       encoder** (#405 P1 step 5). :class:`~orpheus.numerics.axis.Axis`
       takes its ``==`` and ``hash`` from
       :class:`~orpheus.values.content.ContentIdentity` over its
       dataclass fields (``label``, ``shape``, ``weights``, ``kind``, the
       generator declared ``compare=False``), which replace
       the hand-written ``_identity_key`` tuple and the private
       ``_structural_bytes`` encoder (which encoded a scalar by its
       ``repr``, so ``1`` and ``1.0`` differed, and tagged the class
       without its module). ``FunctionSpace.of_axes``, the three trace
       spaces' name mints and ``DirectSumSpace.of_pairs``, four
       encoders with no type tags or length prefixes, call
       :func:`~orpheus.values.content.name_digest`, the one 8-byte
       space-name digest, and the trace spaces read their layout's
       content through ``CoproductLayout.structure``. The
       generator exclusion is answered a third time: an inclusion now
       fails for both generator types
       (:ref:`spaces-generator-identity-third-answer`). Record of the
       encoder: :ref:`content-identity`.
     - #405
     - ``a5113ac0`` on ``main``
   * - 2026-09-12
     - **A** ``Quadrature`` **is a VALUE, so the generator exclusion
       becomes a RULING** (the consumers campaign, step 1 / S1b; ruling
       R-cc3). A quadrature is a generating datum of every SN problem,
       and a save state must compare by CONTENT — so
       :class:`~orpheus.numerics.quadrature.directional.Quadrature`
       became ``eq=False`` with a hand-written ``_identity_key`` over
       nodes, weights, support, invariance group, exactness claim, level
       structure and folding (the derived frame cache is excluded — it
       is derived, not generating). ⛔ That **inverts one leg** of this
       page's own argument for keeping
       ``Axis.generator`` out
       of ``_identity_key``: `[M]` a key holding a ``Quadrature`` no
       longer raises on ``==`` or ``hash`` and no longer splits the
       ``of_axes`` digest. The exclusion is unchanged and is now carried
       by the doctrine — *two axes with identical structural content are
       the same axis whatever instance produced them* — with a
       :class:`~orpheus.numerics.measure.DiscreteMeasure` generator as
       the surviving structural leg. The ``G1c`` sub-case was re-posed in
       the landing commit to assert both halves.
       See :ref:`spaces-generator-identity-exclusion`.
     - `#459 <https://github.com/deOliveira-R/ORPHEUS/issues/459>`_
     - ``2c1667b0`` on ``main``
   * - 2026-09-08
     - **The metric becomes a DERIVED object over the axes, and both
       moment heads become AXIS-BUILT** (CS4c step 6 item 6.2c, rulings
       R-6.2c-1 / R-6.2c-2). Two commits. **6.2c-i** replaced the
       "axes win, the object is ignored" short-circuit with one
       :class:`~orpheus.numerics.metric.FactoredMetric` DERIVED from the
       axes — a :class:`~orpheus.numerics.metric.DiagonalMetric` per
       weighted axis on its own block, nothing on a counting axis — and
       admits an explicit metric object beside the axes only as the
       positioned **OVERLAY** of forms: one entry per axis, in order, a
       form ONLY on a block whose axis carries no measure, MERGED into
       the derived entries rather than substituted for them. That is the
       home a dense Gram needs (*a Gram is a FORM, positioned on the derived object*), and the
       guard refuses the three ways of spelling a second source: a bare
       object beside axes, blocks that do not follow the axes, a
       positioned ``DiagonalMetric``, and a form beside a weighted axis.
       ⭐ The overlay reading is the carve's own correction — the first
       spelling let an explicit object WIN wholesale, so a caller had to
       restate every other axis's measure inside it (a twin spelling) and
       a product would have dropped a factor's form. The inline
       ``FunctionSpace._apply_axes_weights`` loop retired into
       :meth:`DiagonalMetric.apply_block
       <orpheus.numerics.metric.DiagonalMetric.apply_block>` —
       operation-for-operation the same reshape-and-multiply, so
       bit-identical on every axis-built space. **6.2c-ii** then made
       ``SphericalHarmonicSpace``
       and
       ``LegendreSpace``
       axis-built — one ``MODAL``
       ``HarmonicAxis`` /
       ``LegendreAxis``, the latter carrying
       its spent :math:`O(2)_a` axis in the identity — so the metric
       entered the identity and the corpus's chartered doctrine reached
       the moment layer (:ref:`spaces-moment-head-axis-built`). `[M]` 17
       of 75 shipped (rule, :math:`L`) rows measure a ``DENSE`` Gram and
       2 of them sit at :math:`L \le 2`, so the positioned-form path is
       exercised, not hypothetical. Consequences elsewhere: the ONE
       moment space the tree binds became the frame's Parseval-dressed
       head (:ref:`frame-the-one-moment-space`); the ``MODAL`` arm of the
       ``Axis.generator`` slot, declared and
       unbuilt since CS5, is live (:ref:`spaces-generator-seams`); and
       ``has_coordinate_cone`` got its first production ``False``.
     - —
     - ``numerics/space.py``, ``numerics/metric.py``,
       ``numerics/axis.py``, ``numerics/spaces/``
   * - 2026-08-30
     - **The metric becomes an OBJECT — a space can carry a
       non-diagonal** :math:`G` (campaign 1, phase P7). The metric stops
       being a thing that is *multiplied* into the element (a broadcast
       weight array, or the per-axis factor measures) and becomes a
       thing that is **applied**: a typed
       :class:`~orpheus.numerics.metric.HilbertMetric` family —
       :class:`~orpheus.numerics.metric.DiagonalMetric` (the Hadamard
       realization, bit-identical to the arithmetic it replaces),
       :class:`~orpheus.numerics.metric.DenseMetric` (a symmetric matrix
       on the flattened leading block with a declared kernel,
       Moore–Penrose inverse face, refusing an asymmetric matrix or
       a kernel declared on another dimension) and
       :class:`~orpheus.numerics.metric.FactoredMetric` (a lazy
       per-block tensor product; the Kronecker product is never
       materialized). The space gains a third metric SOURCE and a
       three-arm exclusivity guard — of whose arms the
       ``(weights, metric)`` one had been structurally unreachable — and
       the three propagation sites that used to copy a weight array are
       taught: ``DualSpace.of`` (the retired dual constructor) threads the object,
       ``TensorProductSpace.from_factors`` (retired at N04 into ``TensorSpace.__mul__``) grew a dense-factor arm, and
       ``FrameBase.gram`` (retired at item 6.2c-ii in favour of the
       :meth:`gram_inverse <orpheus.numerics.frame_faces.CrossGramInverse.of>` arrow)
       **strips** it while installing the row-sum probe (`[M]` the
       pre-P7 spelling returned ``[7.0, 11.0]`` for a projection whose
       true value is :math:`[8/3,\,16/3]` — a silent value error, and
       now an unconstructible state). The founding consumer is the
       frame: a ``DENSE`` verdict is no longer a refusal but the matrix
       pseudo-inverse dressing, so **Parseval is a theorem on every
       frame** (:eq:`spaces-pseudo-inverse-parseval`), the recorded F-0
       limitation is repaired, and `[M]` a production analysis adjoint
       moves by :math:`98\,\%` in Frobenius relative — a correctness
       repair, not plumbing. What did NOT change:
       a diagonal :attr:`Axis.form <orpheus.numerics.axis.Axis.form>` stays a
       1-D measure (a measure is diagonal by nature; a Gram is a form),
       identity stays metric-blind, and the curvilinear moment mass
       stays refused on its VALUE alone
       (:ref:`spaces-metric-not-on-the-axis`). Found by the flip: all
       three :class:`~orpheus.numerics.space.FunctionSpace` subclasses
       that override ``__post_init__`` did so **without chaining**, and
       had been outside every base construction guard since they were
       written.
     - `#409 <https://github.com/deOliveira-R/ORPHEUS/issues/409>`_
     - ``6a0e0473`` (the family), ``bae73fa7`` (exclusivity + the
       factored product), ``f1f30cea`` (the dense dressing),
       ``af9f95f1`` (the curvilinear refusal names one blocker)
   * - 2026-08-29
     - **A producer binds the space factor, and reads the angular
       geometry through it** (the streaming campaign's P4-remainder) —
       the first solve-time consumer of
       ``Axis.generator``, which discharges
       CS5's third seam one day after it was declared.
       :class:`~orpheus.sn.mesh.reduced_operator.ReducedStreamingOperator`
       gains an
       :attr:`~orpheus.sn.mesh.reduced_operator.ReducedStreamingOperator.angular_axis`
       field, minted by each of the three streaming factories from the
       measure they were already handed, and
       :meth:`~orpheus.sn.mesh.reduced_operator.ReducedStreamingOperator.streaming_terms`
       recovers the radial cosine and the level fibration **through** it.
       The recovery goes via one accessor,
       ``Axis.generator_as``
       — a typed narrow whose refusal names both the axis and the asking
       consumer, and which is load-bearing rather than defensive because
       the declared union's other arm cannot answer either read.
       ⛔ dated: S7a (``47e7bfaa``, ``refactor(numerics): S7a, an axis is
       identified by what fixes its space``) retired
       ``generator_as``
       into ``Axis.origin``; the
       recovery above then read ``case FromQuadrature(quad)`` on the origin (retired at unit N12 for ``axis.formed``).
       The angular-closure family's construction contract widens to
       ``cls(angular, pairing, angular_axis)``, so both concrete members
       mint through the same narrow. In the other direction the
       **courier dies** — the field whose docstring said it was *"held
       so a consumer that needs the weights, the level partition or the
       cosines does not have to be handed the quadrature separately"*,
       which is a weld's own confession:
       :class:`~orpheus.sn.angular.redistribution.AngularRedistribution`
       sheds its ``quadrature`` field and is pure :math:`\alpha` data —
       ``coord``, ``alpha_per_level``, ``mu_start_per_level`` — pinned
       structurally by field-set equality so a re-addition reds. Two
       supporting single-source moves: ``Axis.of_quadrature``'s label
       **defaults**, making a label twin across mint sites unspellable,
       and the cylinder admission probe's defaulted ``getattr`` on
       ``level_structure`` hardened to a direct read once the contract
       declared the member. Every value comparison over this re-point is
       ``X == X``, so the acceptance evidence is a **route** gate with a
       decoy generator, not a value gate
       (:ref:`spaces-generator-route-gate`).
     - —
     - ``ac485104`` (the dead ``_weight_of`` retires), ``ad04e236`` (the
       binding, the courier's death, and the gates), ``1fb70c15`` (the
       admission probe reads the declared contract)
   * - 2026-08-29
     - **An axis can name the generator that made it** (campaign 1,
       phase CS5). The axis gains a fifth slot,
       ``Axis.generator`` — **provenance,
       never identity** — and the mint routes THROUGH the generator:
       :meth:`Axis.of_measure
       <orpheus.numerics.axis.Axis.of_measure>` (the
       axis-composed sibling of ``DiscreteMeasure.space``,
       ``NODAL`` by construction) and :meth:`Axis.of_quadrature
       <orpheus.numerics.axis.Axis.of_quadrature>`
       (delegating the structural mint down and upgrading only the
       provenance). An axis is a **forgetful map** from its generator —
       it keeps the weights and drops the nodes — and the mint is that
       map's **section**, so the forgetting is recoverable
       (:eq:`spaces-axis-generator-section`): a consumer holding only
       the SPACE recovers ``mu_x`` / ``eta`` / ``mu_z`` /
       ``level_indices``. The generator is EXCLUDED from
       ``_identity_key`` — recorded here as *structurally mandatory, not
       taste, since an inclusion makes* ``Axis.__eq__`` *and*
       ``hash(Axis)`` *RAISE*, which was true of the tree on this row's
       date. ⛔ **The quadrature half of that reason inverted on
       2026-09-12** (S1b gave ``Quadrature`` content identity); the
       exclusion survives as a RULING, with the ``DiscreteMeasure`` leg
       still raising
       (:ref:`spaces-generator-identity-exclusion`). **Two** of the
       tree's three nodal mint sites consume it, bit-identically:
       :attr:`SNProblem.angular_bulk_space
       <orpheus.sn.problem.SNProblem.angular_bulk_space>`
       collapses to ``Axis.of_quadrature(self.quad)``, and the rank-1 arm of
       :attr:`MaterialMesh.bulk_space
       <orpheus.transport.mesh.material_mesh.MaterialMesh.bulk_space>`
       mints through the carrier's own ``volume_measure``; the third,
       the homogeneous pose's counting point, keeps its literal and is
       documented as honestly generator-less. The rank-:math:`d` spatial
       arm likewise stays literal, by contract. The chartered ``DiscreteMeasure``-typed accessor
       was **refuted** by the phase's opening ground measurement — a
       bare measure answers three of the done-when's four names
       (:ref:`spaces-generator-why-quadrature`). Sibling repair: the
       ``AngularMeasure`` Protocol in
       :mod:`orpheus.sn.angular.redistribution` now declares the
       ``level_structure`` member its cylinder-factory consumer was
       already reading past the contract
       (:ref:`spaces-generator-protocol`).
     - —
     - merged @ ``cb3cd15b`` — ``4e7b8977`` (the slot, the two mints,
       the three consumers, the gates), ``b0bfc06c`` (the Protocol
       declaration), ``cb3cd15b`` (the gate-quality repairs the docs
       pass's own census found: the roster's fifth factory, the
       unmarked gate class, the module head still saying "four slots")
   * - 2026-08-24
     - **The space becomes the construction key, and it mints the
       collapse pair** (campaign 1, phase CS4b, steps S5–S7).
       *Construction goes space-primary* (S5): the carrier gains
       :attr:`SNProblem.angular_trial_space
       <orpheus.sn.problem.SNProblem.angular_trial_space>`
       (the scheme-widened angular mint), the composite allocators go
       space-keyed, and the mesh-keyed leaf **sugar tier is deleted** —
       every call site now names a space, not a carrier.
       *The axis collapse pair is minted on the space* (S6): the verbs
       ``FunctionSpace.retraction`` / ``FunctionSpace.section`` return the
       split epi/mono pair, memoized per axis label, and S6.0b re-carved
       their REALIZATION so both are the induced output of a
       single-region indicator frame built and discarded at one site —
       the **stage-2 generator discipline**, with the section's divisor
       read off the frame's :math:`1\times1` Parseval metric rather
       than chosen by hand (:ref:`spaces-collapse-pair`). The angular
       reduction and the isotropic-source projection are re-keyed onto
       that pair, so each has ONE realization tree-wide, and
       ``AxisEmbeddingOperator`` is renamed
       :class:`~orpheus.numerics.axis_marginal.AxisSectionOperator` on
       canonical-naming grounds (:ref:`spaces-collapse-pair-naming`).
       *The mesh-less carrier's two meanings un-weld* (S7): promoting
       the infinite-medium 1-cell carrier to an :math:`S_N` phase space
       raises a typed :class:`ValueError` (pre-repair a messageless
       bare ``assert`` that ``-O`` stripped into a deep
       ``AttributeError``), and
       :attr:`MaterialMesh.areas
       <orpheus.transport.mesh.material_mesh.MaterialMesh.areas>` names
       its own three cases instead of blaming a 2-D mesh for all of
       them. The homogeneous solver's reaction rates become the typed
       integrated co-vector, **re-posed onto the solver's own pose** so
       the pose stays the measure authority
       (:doc:`/theory/foundations/infinite_medium`).
       ⛔ **Both S7 halves were superseded at the CS4c coda
       (2026-09-08)** — do not go looking for either in the tree. The
       mesh-less 1-cell carrier retired with its ``from_materials``
       factory, taking the :math:`S_N`-promotion refusal and one of
       ``areas``' three arms with it (two remain, and ``mesh is None``
       carries one meaning again, so there is nothing left for S7's
       ``ndim`` discrimination to discriminate); and the rate
       co-vectors' cross-section fields are now *born* on the pose, so
       the re-posing step does not exist rather than being done
       correctly. See :ref:`homogeneous-development-history`.
     - —
     - merged @ ``55bb47b9`` —
       ``b00bf2d7`` … ``2690a434`` (space-primary construction),
       ``048144db`` (the pair), ``19b85775`` (the frame induction +
       the rename), ``ffb8f286`` (space-derived truncation),
       ``78925753`` / ``53e7d207`` (the re-keys and the packer
       re-home), ``1f8e0323`` (the S7 repairs), ``2e054bfc`` (the
       typed rate co-vector)
   * - 2026-08-20
     - **The space layer gains AXES, and the energy axis is the first
       one** (campaign 1, phase CS1). A new
       :mod:`orpheus.numerics.axis` mints
       :class:`~orpheus.numerics.axis.Axis` (frozen; structural
       per-subclass identity; canonical measure storage — all-ones
       collapses to ``None``, :math:`-0.0` normalized, non-finite
       refused, signed weights deliberately legal) and
       :class:`~orpheus.numerics.axis.EnergyAxis`
       (``from_grid`` / ``synthetic``, since layer_dag.md P2 ``of_edges`` /
       ``EnergyGrid.as_axis``; identity = :math:`n_g` + edges
       CONTENT; weighted axes refused by the counting-measure theorem).
       ``FunctionSpace.of_axes`` composes a space
       as the ordered product of its axes with a **per-axis metric
       path** (no densification) and a deterministic, injective
       **derived name** — the identity bridge that made "metric
       differences imply space differences" true from that day, three
       weeks before the identity flip made it direct
       (:ref:`spaces-identity-bridge`).
       :attr:`FunctionSpace.has_coordinate_cone
       <orpheus.numerics.space.FunctionSpace.has_coordinate_cone>` makes
       the NODAL/MODAL dichotomy machine-readable, and
       :meth:`Field.cone_violations
       <orpheus.numerics.field.Field.cone_violations>` consults it.
       :attr:`MaterialMesh.bulk_space
       <orpheus.transport.mesh.material_mesh.MaterialMesh.bulk_space>`
       mints the scalar bulk through ONE uniform formula, so the
       degenerate carrier's quotient point, a genuine one-cell mesh and
       a meshed carrier all fell out of the same body (the degenerate
       carrier retired at the CS4c coda, 2026-09-08; the uniformity
       claim is unchanged for the two survivors, and a genuine
       unit-width one-cell mesh's ``bulk_space`` is still ``==`` the
       homogeneous problem's pose — the identity-bridge gate pins it);
       the homogeneous
       solver then poses :math:`A = C - K_{\rm iso}` and
       :math:`F` on that real space, retiring both hand-written
       **production** ``basis_shape=(ng, 1)`` spellings and turning the
       ``OperatorSum`` guard from *skipped* into *validating* — `[M]`
       zero ``basis_shape=(ng, 1)`` call sites remain anywhere in
       ``orpheus/``, though the keyword survives as an explicit
       override. The four
       ``test_monomorphic_leaves`` strict-xfail rows are deleted and
       succeeded by a positive floor. The **counting-measure theorem is
       why this moved no values**: identity metrics along both factors,
       and guards that compare spaces rather than values.
     - —
     - merged @ ``55bb47b9`` —
       ``1afff47b`` (the axis), ``f4876354`` (``of_axes`` + per-axis
       metric + cone metadata), ``e8769897`` / ``24a991ba`` (the
       operators' space slot renamed and widened), ``6bd782ab`` (the
       homogeneous posing), ``6da1b23c`` (the cone consult)
   * - 2026-08-19
     - **Flux is typed into the positive cone** :math:`K \subset V`,
       which is what made *this* page's question askable: once cone
       membership is an element predicate rather than a constructor
       invariant, "on which spaces is the predicate meaningful?" becomes
       a question about the SPACE, and the answer is the basis kind of
       its factors (:ref:`spaces-nodal-modal`). See
       :doc:`/theory/foundations/field_algebra`.
     - #331
     - merged ``f9d571b5``

.. admonition:: Verification — cite the gate, never copy its numbers
   :class: note

   The CS1 battery is ``foundation``-tagged throughout: these are
   software and mathematical invariants of a *type*, not equation
   claims, so no gate carries ``verifies(...)``.

   - ``tests/gates/numerics/test_axis.py`` — the intrinsic laws of the axis
     concept: rank, measure canonicalization, the refusals, structural
     identity per subclass, and the ``synthetic`` / ``of_edges`` (until
     layer_dag.md P2, ``from_grid``) inequality.
   - ``tests/gates/numerics/test_space_of_axes.py`` — composition: shape
     concatenation, the per-axis metric against an independently built
     reference, the no-densification proof, the derived name's
     determinism across processes, and ``has_coordinate_cone``.
   - ``tests/gates/numerics/test_field.py`` (gates E1/E2) — the cone
     consult's **positive and negative pair**: a MODAL space REFUSES
     with a typed error naming the space, and the same values on an
     all-NODAL space answer exactly what the legacy path answers.
   - ``tests/gates/homogeneous/test_operator_spaces.py`` — the positive floor
     (all five homogeneous operators plus :math:`K` report the SAME
     space), the refusal witnesses (a 2g-vs-4g sum; :math:`M^{-1}(2g)
     \circ F(4g)`), the energy arm's gridded-vs-``synthetic``
     discrimination, and the ``.H`` **loaded/blind pair** required by
     ``vv-principles`` anti-pattern #19 — a bit-identity leg for the
     shipped scalar-metric case, paired with a deliberately
     non-physical per-group-weighted axis on which ``.H`` demonstrably
     MOVES.
   - ``tests/gates/homogeneous/test_kinf_exact_reference.py`` — the
     homogeneous solve's value gate: :math:`k_\infty`, the gauged flux and
     both condensed cross sections against the exact rational answer for
     their float inputs, within a forward-error bound derived per case
     (:ref:`homogeneous-exact-reference`), over every producing mixture the
     tree ships.  The evidence for the "no value motion" claim above is its
     predecessor's: the migration gate ``test_byte_stability.py`` pinned
     the solve bit-exactly (``np.array_equal`` and exact ``==``) against a
     baseline captured immediately before the wiring, and `[M]` it held
     across the rewiring on 2026-08-20.  It retired on 2026-10-01, when a
     macOS update moved the LAPACK eigen-solve under it by 1 ULP with no
     ORPHEUS change: a byte pin on a platform library's output pins the
     platform.
