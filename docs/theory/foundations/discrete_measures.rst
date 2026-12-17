.. _discrete-measures:

============================================
Discrete Measures and Quadrature Composition
============================================

.. note::

   **Stub page** — full narrative pending under Issue 18 of
   ``.claude/plans/sn_reshape.md``. This stub installs the
   load-bearing equation labels (:eq:`discrete-measure-integrate`,
   :eq:`discrete-measure-pushforward`,
   :eq:`discrete-measure-quotient`, :eq:`folded-level-arc`,
   :eq:`bundle-measure-disintegration`) and the cross-references
   that downstream theory pages and tests rely on.

Key Facts
=========

- A **quadrature rule** is a discrete measure
  :math:`\mu = \sum_i w_i \, \delta_{x_i}` on a measurable space
  :math:`(\mathcal{X}, \Sigma)`. Lebesgue integration of a test
  function against :math:`\mu` is the familiar quadrature sum
  (:eq:`discrete-measure-integrate`).
- The canonical composition operations exposed by the project's
  primitive :class:`~orpheus.numerics.measure.DiscreteMeasure`:

  - **Tensor product** ``μ * ν`` — product measure
    :math:`\mu \otimes \nu` on
    :math:`\mathcal{X} \times \mathcal{Y}`.
  - **Direct sum** ``μ + ν`` — concatenation of atoms on a shared
    space; the foundation of composite (panelled) :term:`quadrature`.
  - **Pushforward** ``μ.pushforward(φ)`` — image measure
    :math:`\varphi_* \mu` (:eq:`discrete-measure-pushforward`).
    :math:`\varphi` is a **typed arrow**
    (:class:`~orpheus.geometry.manifold.ManifoldMap`, carrying its own
    ``domain`` and ``codomain``), so the image's support is **read off
    the map** and a map out of a point set this measure does not live
    on is refused. The target was fabricated until 2026-09-01 and
    named at the call site until 2026-09-02; the arrow now carries it,
    which is what makes a forged codomain unspellable through this
    verb (:ref:`manifold-arrow-type`).
  - **Quotient** ``μ.quotient(G)`` — the fold
    :math:`\mu/G` onto the orbifold :math:`\mathcal{X}/G`
    (:eq:`discrete-measure-quotient`): pushforward onto orbit
    representatives, then :meth:`consolidate
    <orpheus.numerics.measure.DiscreteMeasure.consolidate>` of the
    collapsed atoms. Refuses unless the measure is *certified*
    :math:`G`-invariant. Mass is preserved — the discriminator
    against restriction, which drops it. Sidecar level structure
    *descends* along a fiberwise quotient by pure selection, and on
    a mirror fold each polar level becomes a single **arc** whose
    stored :math:`\eta`-order IS the fiber order in march
    orientation (:eq:`folded-level-arc`).
  - **Restriction** ``μ.restrict(E)`` — indicator-multiplication
    :math:`\mathbf{1}_E \cdot \mu`; supports half-range SN :term:`sweeps <sweep>`
    and bundle cuts.
  - **Orbit-space declaration** ``μ.on_orbit_space(M/H)`` — the *same
    atoms*, re-read as chart coordinates of an orbit space. It moves no
    node, changes no weight and preserves mass exactly, because it
    applies nothing: only what the measure KNOWS about its support
    changes (:ref:`measure-on-orbit-space`). It is how the slab's
    :math:`\mu`-rule says it lives on :math:`S^2/O(2)_x` rather than on
    the interval a chart happens to map onto. Neither a
    ``pushforward`` (no map) nor a ``quotient`` (nothing is folded).

- **Invariance is the measure's question, and so are the verbs.** Five of
  them — :meth:`~orpheus.numerics.measure.DiscreteMeasure.is_invariant_under`,
  :meth:`~orpheus.numerics.measure.DiscreteMeasure.certificate_under`,
  :meth:`~orpheus.numerics.measure.DiscreteMeasure.permutation_under`,
  :meth:`~orpheus.numerics.measure.DiscreteMeasure.singular_set_under` and
  :meth:`~orpheus.numerics.measure.DiscreteMeasure.symmetry_groups` — each a
  COMPOSITION of the measure's pushforward with its support's
  :meth:`~orpheus.geometry.manifold.GSpace.action`, through one group-free
  verb, :meth:`~orpheus.numerics.measure.DiscreteMeasure.relabelling_to`
  (S5 of the numerics untangling, 2026-10-19; from #434 R2 until then they
  delegated to a kernel module, ``invariance``, now deleted). A support
  that is not a G-space (energy groups, an index set, a product) refuses
  with ``TypeError``, as does an :math:`O(3)` question on a bare chart:
  `[M]` the old kernel zero-padded such supports into
  :math:`\mathbb{R}^3` and answered, so an energy-group measure read
  :math:`SO(2)_x`-invariant ``True`` (:ref:`manifold-gspace`). ⛔ The predicate lived on the GROUP
  (``SubgroupOfO3.is_invariant``) until 2026-09-03; #434 R2 deleted it with
  no façade, because a group carries a realization and the *nodes, weights
  and orbit space* the predicate reads are all the measure's. `[M]` the
  mathematics did not move — **0 of 330** (rule × group) answers, against a
  pinned pre-carve tree (:ref:`discrete-measure-invariance-module`).

- :class:`~orpheus.numerics.measure.BundleMeasure` carries the
  **disintegration** :eq:`bundle-measure-disintegration`: a base
  measure on :math:`\mathcal{B}` plus, for each base point, a fiber
  measure on :math:`\pi^{-1}(b)`. SN does not consume bundles in the
  Wave A campaign; MoC ray-bundle quadratures (Wave 2) will.
- The support (``μ.support``) **is the point set the atoms live on**, a
  :class:`~orpheus.geometry.manifold.Manifold` — with ``dim``,
  ``contains``, ``__mul__`` and a ``quotient``. (Distinct from
  the derived ``μ.space``, the induced discrete-:math:`L^2`
  :class:`~orpheus.numerics.space.FunctionSpace`.)

  ⛔ ~~*It was a runtime* ``str`` *— "Python generics over a
  measurable-space type are not expressive enough without runtime
  overhead, so the project uses opaque string tags for sanity checks and
  documentation only."*~~ **RETIRED 2026-09-01 (tracker 2.0c).** ⭐ The
  ruling that sentence cites was *answered, not overruled*: it rejects a
  **phantom type parameter** — erased at runtime, buying nothing — and it
  is still correct. What ships instead is a closed sum of ordinary
  **values**, which costs no generics and no runtime overhead, and which
  the tag could not do. The three support rules in the propagation table
  below were string interpolation and are now the manifold's own algebra:
  :math:`\mu \otimes \nu` multiplies the supports, the fold takes
  ``support.quotient(G)``, and the direct sum compares objects.
- A measure **generates space factors, not only whole spaces**:
  :meth:`Axis.of_measure(μ, label) <orpheus.numerics.axis.Axis.of_measure>`
  is the axis-composed sibling of ``μ.space``, minting one
  :class:`~orpheus.numerics.axis.Axis` that STORES ``μ`` itself
  (``axis.formed is μ``): its points are the index set and its weights the form, so
  nothing is dropped and nothing needs recovering.
  :meth:`Axis.of_quadrature <orpheus.numerics.axis.Axis.of_quadrature>`
  is the angular sibling and stores the RULE, which is a
  :class:`~orpheus.numerics.measure.DiscreteMeasure` (a quadrature IS a discrete
  measure, :ref:`discrete-measures-quadrature-axis`); its ``level_indices`` is a
  function of its points and the polar invariant it declares
  (:ref:`discrete-measures-levels-derived`), not a side channel. The doctrine, the identity
  and the seams live on
  :ref:`the space layer's page <spaces-axis-generator>`; ``kind`` is
  never a parameter of either mint — the stored object implies it.
- **Every Gauss rule is correctly rounded**: each node and weight is the
  float64 nearest its exact value (an exact tie to the even neighbour), computed by Newton on the orthonormal
  recurrence in arbitrary precision (seeded by the float Golub–Welsch
  eigenvalues) and rounded once, at two working precisions that must agree,
  with every value certified against its error interval.
  The rule is therefore the same bytes on every platform; a float
  eigen-solve is not (`[M]` a macOS update moved the 4-point rule by up to
  2 ULP, and Golub–Welsch weights sit up to 445 ULP from the correctly
  rounded ones at :math:`n = 64`).  A byte fingerprint of the
  Gauss–Legendre rules is the platform-independence witness
  (:ref:`gauss-rules-correctly-rounded`).


Definitions
===========

A discrete (atomic) measure on a measurable space
:math:`(\mathcal{X}, \Sigma)` is a finite sum of weighted Dirac
deltas:

.. math::
   :label: discrete-measure-definition

   \mu = \sum_{i=1}^{N} w_i \, \delta_{x_i},
   \qquad x_i \in \mathcal{X},\quad w_i \in \mathbb{R}.

.. vv-status: discrete-measure-definition documented

The Lebesgue integral of an integrable test function :math:`f`
against :math:`\mu` collapses to a finite sum,

.. math::
   :label: discrete-measure-integrate

   \int_{\mathcal{X}} f \, d\mu \;=\; \sum_{i=1}^{N} w_i \, f(x_i),

which is the **quadrature** identity. Polynomial-exact rules
(Gauss-Legendre, Gauss-Chebyshev, …) are characterised by the
maximum degree :math:`p` such that
:eq:`discrete-measure-integrate` is exact for every polynomial of
degree :math:`\le p` — the field's
:attr:`~orpheus.numerics.measure.DiscreteMeasure.degree_of_exactness`
records this.

For a measurable map
:math:`\varphi : \mathcal{X} \to \mathcal{Y}`, the **pushforward**
or image measure :math:`\varphi_* \mu` satisfies the
change-of-variables identity

.. math::
   :label: discrete-measure-pushforward

   \int_{\mathcal{Y}} g \, d(\varphi_* \mu)
   \;=\; \int_{\mathcal{X}} (g \circ \varphi) \, d\mu
   \;=\; \sum_i w_i \, g(\varphi(x_i)).

.. (vv-status rationale) discrete-measure-pushforward: Verified
   transitively by the foundation test
   ``test_pushforward_invertible_map_change_of_variables`` —
   integrates :math:`x^2` against the φ-image of an equispaced
   measure on :math:`[0, 1]` under :math:`\varphi(x) = x^2` and
   confirms convergence to :math:`\int_0^1 x^4 \, dx = 1/5`,
   exactly the change-of-variables identity in this label. Tagged
   ``foundation`` rather than carrying ``verifies(...)`` because
   the identity is a software invariant of the discrete pushforward
   operation, not a physics-equation claim with an L0..L3 ladder
   slot.
.. vv-status: discrete-measure-pushforward documented

The pushforward in
:class:`~orpheus.numerics.measure.DiscreteMeasure` is
**φ-image semantics**: weights are preserved verbatim. If the
caller wants Radon-Nikodym semantics
:math:`g(y)\,dy = h(x)\,dx`, the Jacobian
:math:`|\det D\varphi|^{-1}` must be applied to the weights
explicitly.

**And** :math:`\varphi` **is an object, not a callable** (#429 tracker
2.3, 2026-09-02). It is a
:class:`~orpheus.geometry.manifold.ManifoldMap`, a frozen value
carrying ``domain``, ``codomain`` and ``apply``, so the identity above
is typed end to end: :math:`\mathcal{X}` is the map's domain and must
equal this measure's support — the verb **raises** otherwise — and
:math:`\mathcal{Y}` is the map's codomain, which is where the image
measure is declared to live. `[M]` the refusal is by manifold *value*,
so two measures carrying byte-identical nodes on different manifolds
get different answers: ``gauss_legendre_on_polar_orbit(4, "x")`` (on
:math:`S^2/O(2)_x`) and ``gauss_legendre_on_mu(4)`` (on
:math:`[-1,1]`) are ``np.array_equal``, and only the second may be
pushed along the product embedding.

⛔ The two earlier spellings are retired and are worth recording,
because the direction of travel is the campaign's whole argument: until
2026-09-01 the target was **fabricated** by the verb itself as
``f"φ_*({μ.support})"`` — a manifold nobody had derived — and until
2026-09-02 it was **named at the call site** (``new_space=``), where a
caller who is not :math:`\varphi`'s author is unopposed. Only the map's
author knows :math:`\mathcal{Y}`, and the map is now that author's
statement (:ref:`manifold-arrow-type`).

Two derived operations build on it. **Consolidation**
(:meth:`~orpheus.numerics.measure.DiscreteMeasure.consolidate`)
merges coincident atoms by summing their weights — the reduction a
non-invertible :math:`\varphi` leaves undone. It moves no node and
changes no integral, so it is the one operation that *preserves*
both metadata claims. **Quotient**
(:meth:`~orpheus.numerics.measure.DiscreteMeasure.quotient`) is the
composite of the two, with the defining law that makes it a quotient
and not a convention:

.. math::
   :label: discrete-measure-quotient

   \mu / G \;=\; \mathrm{pushforward}(\varphi_{\mathrm{rep}})
   \texttt{.consolidate()},
   \qquad
   \int f \, d(\mu/G) \;=\; \int f \, d\mu
   \quad \text{for every } G\text{-invariant } f,

.. (vv-status rationale) discrete-measure-quotient: Verified by the
   foundation gates in ``tests/gates/numerics/test_measure.py`` — two
   independent representative sections (the verb's first-appearing
   member vs the geometric ξ → |ξ| reference) realize the same
   quotient orbit-by-orbit; the G-invariant-integral law with a
   ξ-odd knob-dependent control; orbit-stabilizer weights read off
   the certificate plus the Burnside count; T24 free-action uniform
   2w bit-exact; refusal without a certificate; and the
   consumes-the-symmetry idempotence pair. Software invariants of
   the measure composite, not a physics-equation claim with an
   L0..L3 ladder slot.
.. vv-status: discrete-measure-quotient documented

where :math:`\varphi_{\mathrm{rep}}` sends each node to its orbit's
first-appearing member (the only *group-generic* section — a
geometric section such as :math:`\xi \to |\xi|` exists only for a
mirror). Since 2026-09-02 that retraction is a typed
:class:`~orpheus.geometry.manifold.ManifoldMap` out of ``μ.support``
and onto ``μ.support.quotient(G)``, so the fold's target is the
orbit space of the fold's group **by identity** rather than a name minted
here — `[M]` ``folded_product(4, 8).support is
SPHERE.quotient(Realization.mirror("y"))`` on 5 of 5 shipped
configurations. Its image stays in the *base's* coordinates, which is
the quotient's section coordinate system
(:ref:`manifold-two-coordinate-systems`). The summed weights are the
orbit-stabilizer weights
:math:`W = w \cdot |G|/|\mathrm{Stab}(x)|`, derived rather than
chosen. The quotient is defined only on a measure whose
:math:`G`-invariance is *certified*
(:meth:`~orpheus.numerics.measure.DiscreteMeasure.certificate_under`); when the
action is **free** — empty singular set :math:`\Sigma = \varnothing`
— every orbit has length :math:`|G|` and the weights collapse to a
uniform :math:`|G| \cdot w`, which is the fold's well-posedness
condition: a rule is admissible for a fold iff it places no node on
:math:`\Sigma`.

A quadrature rule often travels with *sidecar structure* — for the
SN product rules, the per-level metadata
(:class:`~orpheus.numerics.quadrature.LevelStructure`) the
cylindrical sweep marches by. That structure **descends along the
quotient by pure selection** (:meth:`LevelStructure.quotient
<orpheus.numerics.quadrature.rules_sphere.LevelStructure.quotient>`):
a quotient never moves a node — every folded atom is an orbit
representative, a bit-copy of a parent node — so the angular charts
descend as selections and each level's order descends as a
*restriction* (a subsequence of a sorted sequence is sorted; the
sort convention is spelled once, in the producer). The descent is
defined exactly when the action is **fiberwise**: it may permute a
level's circle but must not move weight between levels, certified
per level by mass conservation. A level-merging fold such as the
:math:`\mu`-mirror :math:`\sigma_z` is refused.

On the :math:`\sigma_y` mirror fold the descent has a sharp
geometric consequence — **a level becomes an arc**. Each level's
circle meets the singular set :math:`\Sigma = \{\xi = 0\}` at
:math:`\omega \in \{0, \pi\}`, and the fold keeps a single arc
between those points, on which

.. math::
   :label: folded-level-arc

   \frac{\partial \eta}{\partial \omega}
   \;=\; -\sin\theta \, \sin\omega \;<\; 0
   \quad \text{on } \omega \in (0, \pi)
   \qquad\Longrightarrow\qquad
   \operatorname{sort}_{\uparrow \eta}
   \;=\; \operatorname{traverse}_{\downarrow \omega} .

.. (vv-status rationale) folded-level-arc: Verified by the Q5.3
   foundation gates in ``tests/gates/numerics/test_rules_sphere.py`` —
   ``test_a_folded_level_is_an_arc_in_march_order`` asserts, per
   level of four folded configs (staggered 4×8 / 2×4, staggered
   3×5 with one Σ endpoint on the arc, node-aligned 4×8 with both),
   strict η-injectivity AND strict ω-descent along the stored
   order; the selection/restriction mechanics, the fiberwise mass
   certificate, and both refusal arms are gated alongside. A
   geometry-of-the-rule invariant, not a physics-equation claim
   with an L0..L3 ladder slot.
.. vv-status: folded-level-arc documented

The :math:`\eta`-key — 2-to-1 on a full level, the mechanism behind
issue #326 — is *injective* on the arc, so the stored
:math:`\eta`-ascending order becomes a genuine ordering of the
fiber: the arc traversed in strictly decreasing :math:`\omega`,
which is the azimuthal march order. One order, seen through two
charts. The two ordering accessors that the adjudication of #326
had deliberately kept side by side merged on this theorem — the
:math:`\omega`-ascending ``fiber()`` accessor retired as the same
total order in the opposite orientation, with no consumer.

For a fibered space :math:`\pi : \mathcal{X} \to \mathcal{B}`, the
**disintegration theorem** (Bourbaki 1969, Intégration VI §3) gives

.. math::
   :label: bundle-measure-disintegration

   \int_\mathcal{X} f \, d\mu
   \;=\; \int_\mathcal{B} \!\left[ \int_{\pi^{-1}(b)} f \, d\mu_b
   \right] d\mu_\mathcal{B}(b),

.. (vv-status rationale) bundle-measure-disintegration: Verified
   transitively by the foundation tests
   ``test_bundle_measure_separable_smoke`` (independent fiber, base
   :math:`\otimes` fiber agrees with explicit nested sum) and
   ``test_bundle_measure_varying_fiber`` (fiber depends on base
   point, dispatch path is exercised). MoC's ray-bundle quadratures
   in Wave 2 of the SN-reshape campaign will provide the physics-grade
   verification once the abstraction is consumed.
.. vv-status: bundle-measure-disintegration documented

implemented in
:class:`~orpheus.numerics.measure.BundleMeasure` as a base measure
plus a lazy fiber-measure factory.


Composition algebra — metadata propagation
==========================================

The composition operations propagate the
:class:`~orpheus.numerics.measure.DiscreteMeasure` metadata as
follows. Where a field is marked **dropped**, the operation
generally cannot guarantee the field is still meaningful, and the
result carries ``None`` until the caller re-asserts it via
:meth:`~orpheus.numerics.measure.DiscreteMeasure.with_metadata`.

.. list-table::
   :header-rows: 1
   :widths: 18 18 16 16 16 16

   * - Operation
     - ``support``
     - ``n_points``
     - ``dim``
     - ``degree_of_exactness``
     - ``invariance_group``
   * - tensor product ``μ * ν``
     - ``μ.support * ν.support`` — the product manifold
     - :math:`N_\mu \cdot N_\nu`
     - :math:`d_\mu + d_\nu`
     - :math:`\min(p_\mu, p_\nu)` if both set, else dropped
     - dropped (Issue 3 may refine when both factors carry
       compatible groups)
   * - direct sum ``μ + ν``
     - shared (raises if mismatched)
     - :math:`N_\mu + N_\nu`
     - shared (raises if mismatched)
     - :math:`\min(p_\mu, p_\nu)` if both set, else dropped
     - dropped (concatenation generally breaks invariance)
   * - pushforward ``μ.pushforward(φ)``
     - ``φ.codomain`` — **read off the map** (**raises** unless
       ``φ.domain == μ.support``)
     - unchanged
     - inferred from ``φ``'s output shape
     - dropped (φ-image of a polynomial-exact rule is not
       polynomial-exact in general — undefined unless ``φ`` is
       affine)
     - dropped (φ generally does not preserve a group action)
   * - consolidate ``μ.consolidate()``
     - unchanged
     - one atom per distinct position (:math:`\leq N`)
     - unchanged
     - **preserved** (merging by position changes no integral)
     - **preserved** (a group permuting the atoms still permutes
       the merged ones)
   * - quotient ``μ.quotient(G)``
     - ``μ.support.quotient(G)`` — the orbit space of the base by the group,
       read off the retraction's codomain
     - one atom per :math:`G`-orbit
     - unchanged
     - dropped (an honest claim would be against the pushforward
       reference :math:`\varphi_* \lambda`, a type with no consumer
       yet)
     - dropped (the fold CONSUMES the symmetry: the representative
       section is not :math:`G`-equivariant, so no residual
       invariance is guaranteed)
   * - restriction ``μ.restrict(E)``
     - unchanged
     - ``mask.sum()``
     - unchanged
     - dropped (restricted rule is not Gauss on the cut domain)
     - dropped (caller may re-tag if :math:`E` is invariant)
   * - orbit-space declaration ``μ.on_orbit_space(M/H)``
     - the orbit space itself, e.g. ``S^2/O2_x`` (**raises** unless its
       ``realization`` is the current support)
     - unchanged
     - unchanged
     - **preserved** — the reference measure is a measure on the
       *chart*, and the chart is unchanged
     - dropped (a subgroup of :math:`O(3)` is a claim about an
       **embedding**, and the orbit space fixes one the chart did not;
       the adopter re-tags for the named axis)

Be honest about what is dropped: the field becoming ``None`` is the
correct behaviour, not a degradation. If a downstream consumer
needs the field, it must re-establish the claim and stamp it back
with :meth:`~orpheus.numerics.measure.DiscreteMeasure.with_metadata`.

.. _measure-on-orbit-space:

``on_orbit_space`` — declaring the point set, applying nothing
---------------------------------------------------------------

The last row of that table is the newest verb (tracker 2.4 of #429,
2026-09-01) and the odd one out: every other operation in this section
*computes* something. This one computes nothing at all.

A rule built on a manifold :math:`C` is a rule on **every** orbit space
:math:`M/H` whose invariant chart lands on :math:`C`. Declaring which
one is a statement about the measure's *type*, and there is no
arithmetic that can supply it:

.. math::

   \mu \;=\; \sum_i w_i\,\delta_{x_i} \ \text{on } C
   \qquad\longmapsto\qquad
   \mu \;=\; \sum_i w_i\,\delta_{x_i} \ \text{on } M/H,
   \qquad \text{realization}(M/H) = C .

Same :math:`x_i`, same :math:`w_i` — `[M]` literally the same arrays,
not copies (``adopted.nodes is original.nodes``). Same integral, same
mass, same exactness claim.

**Why it is neither of the two verbs it resembles.**

* Not a :meth:`~orpheus.numerics.measure.DiscreteMeasure.pushforward`:
  a pushforward applies a map :math:`\varphi` and therefore *moves the
  points*. Nothing is applied here.
* Not a :meth:`~orpheus.numerics.measure.DiscreteMeasure.quotient`: a
  fold starts from a measure on the **base** :math:`M`, identifies
  orbits, and drops the atom count. A :math:`\mu`-rule was never on
  :math:`S^2` to begin with — there is nothing to fold.

⟹ the discriminator worth remembering is *where the measure starts*.
``quotient`` walks **down** from the base; ``on_orbit_space`` stays put
and re-labels the chart it was already on.

**The one precondition.** ``on_orbit_space`` refuses unless the orbit
space's ``realization`` is this measure's current support. `[M]` handing
a :math:`\mu`-rule the mirror quotient ``S^2/sigma_y``, whose chart is
the disk :math:`D^2`:

.. code-block:: text

   a measure on '[-1,1]' cannot be read on 'S^2/sigma_y': that orbit
   space's chart is 'D^2'. A rule declares the orbit space whose CHART
   it was built on; to fold a rule on the base manifold, use quotient()

The message names the mismatch **and** the other verb, because "wrong
orbit space" and "you meant to fold" are the two ways a caller arrives
here.

**What it buys, measured.** The slab's polar rule is the first consumer.
`[M]` 2026-09-01, ``Quadrature.gauss_legendre(8)``: ``support.name``
moves ``'[-1,1]' → 'S^2/O2_x'`` and ``space.name`` moves
``'L2[[-1,1]]' → 'L2[S^2/O2_x]'``, with nodes and weights bit-identical
to ``gauss_legendre_on_mu(8)``. Before the declaration an 8-node slab
**angular** space and an 8-node **spatial** rule on :math:`[-1,1]` built
from those same arrays compared ``==`` *and* hash-equal; after it they
do not. ⛔ The names read ``'S^2/SO2_x'`` / ``'L2[S^2/SO2_x]'`` until
2026-09-02, when #432 named the entry by the axis's full **stabiliser**
:math:`O(2)_x` (:ref:`manifold-orbit-space-stabiliser`); the arrays,
the verb and this measurement are unchanged. The full argument, and why
the axis in ``O2_x`` is a parameter rather than a convention, is on
:doc:`/theory/foundations/manifolds` —
:ref:`manifold-on-orbit-space` and
:ref:`manifold-so2-axis-is-a-parameter`. **Edited there, consumed
here.**


.. _measure-has-versus-spent:

``invariance_group`` and ``quotient_group`` — what a measure HAS and what it SPENT
-----------------------------------------------------------------------------------

One of the fields in the propagation table above names a subgroup of
:math:`O(3)`, and it has a sibling that does **not** appear there —
because the sibling is not a stored field, so there is nothing for an
operation to propagate. The two are almost complementary.
:attr:`invariance_group
<orpheus.numerics.measure.DiscreteMeasure.invariance_group>` is the
stored one: a recorded subgroup under which the atoms — nodes and
weights — are closed, i.e. what the measure **HAS**. It is a
*declaration*, not a computed stabiliser, and its ``None`` means
*unspecified*, never *trivial*.
:attr:`quotient_group
<orpheus.numerics.measure.DiscreteMeasure.quotient_group>` is *derived*
and never stored (tracker 2.0c of #429): the group the measure's support
was folded by, read straight off :attr:`Quotient.by
<orpheus.geometry.manifold.Quotient.by>`, so there is no second home for
it to drift from — the same argument
:meth:`~orpheus.numerics.measure.DiscreteMeasure.restrict`,
:meth:`~orpheus.numerics.measure.DiscreteMeasure.consolidate` and
:meth:`~orpheus.numerics.measure.DiscreteMeasure.partition_by` would
otherwise each have to honour by hand, every time they rebuild a
measure.

For a **point set** the two come apart in both directions, and the
shipped angular rules demonstrate it. The denominator is every
``classmethod`` factory on
:class:`~orpheus.numerics.quadrature.directional.Quadrature`, enumerated
by ``vars(Quadrature)`` — `[M]` **five of five**, so this is the family
and not a sample (``vv-principles`` #31's finite-roster corollary):

.. list-table:: `[M]` 2026-09-01 — all five shipped ``Quadrature`` factories
   :header-rows: 1
   :widths: 26 20 27 27

   * - Rule
     - ``support.name``
     - HAS (``invariance_group``)
     - SPENT (``quotient_group``)
   * - ``Quadrature.lebedev(17)``
     - ``'S^2'``
     - ``OctahedralOh``
     - ``None``
   * - ``Quadrature.level_symmetric(8)``
     - ``'S^2'``
     - ``OctahedralOh``
     - ``None``
   * - ``Quadrature.product(4, 8)``
     - ``'S^2'``
     - ``Dnh(8)``
     - ``None``
   * - ``Quadrature.gauss_legendre(8)``
     - ``'S^2/O2_x'``
     - ``Mirror('x')``
     - ``O2('x')``
   * - ``Quadrature.folded_product(4, 8)``
     - ``'S^2/sigma_y'``
     - ``None``
     - ``Mirror('y')``

The slab's polar rule carries **two different groups in the two slots**;
and the :math:`\sigma_y` fold HAS nothing *because* it spent
:math:`\sigma_y` — a fold keeps one representative per orbit, so the
surviving set is no longer closed under the mirror it was folded by.
**Spending a symmetry destroys having it**, which is why reading either
slot as the other is ``plan-authoring`` §3's ambiguous-name hazard.

⭐ **A BASIS carries only one of these, and that asymmetry is a theorem,
not an omission.** A function on an orbit space :math:`M/H`, pulled back
to :math:`M`, is exactly an :math:`H`-invariant function — being a
function on the quotient *is* being :math:`H`-invariant — so for
functions "has" and "spent" are one property.
:attr:`Basis.invariance_group
<orpheus.numerics.basis.base.Basis.invariance_group>` is consequently a
single ``@final`` slot, named for what the basis HAS and **derived** by a
``match`` on what its :attr:`~orpheus.numerics.basis.base.Basis.domain`
SPENT (#429 tracker 2.1b). The two ``None``\ s then mean different
things for the same reason: a full-sphere rule's ``quotient_group`` is
``None`` because it spent nothing, while the full-sphere harmonics'
``invariance_group`` is ``Trivial`` because they *have* the trivial
group. The derivation, the lower-bound caveat, and the pairing verdict
it makes computable are on
:doc:`/theory/foundations/manifolds` —
:ref:`manifold-has-versus-spent` and
:ref:`manifold-invariance-pairing`. **Edited there, consumed here.**


.. _discrete-measure-partition:

Partition by labelling predicate
================================

A further composition operation (added in Wave 0 of the SN
performance plan, step C0.4) realises the **inverse** of direct sum:
given a measure :math:`\mu` and a labelling map
:math:`\ell : \mathcal{X} \to L` on the support points, recover the
disjoint decomposition

.. (vv-status rationale) Verified by
   ``tests/gates/numerics/test_measure_partition.py`` — disjoint-union
   coverage, weight conservation, generic-S² octant predicate on
   Lebedev orders 5/9/17, and the round-trip identity
   :math:`\mu = \bigoplus_\lambda \mu_\lambda`.
.. vv-status: discrete-measure-partition documented

.. math::
   :label: discrete-measure-partition

   \mu \;=\; \bigoplus_{\lambda \in L} \mu_\lambda,
   \qquad
   \mu_\lambda
   \;=\; \sum_{i : \ell(x_i) = \lambda} w_i \, \delta_{x_i}.

The decomposition is **disjoint** by construction (every node
appears in exactly one partition entry) and **preserves total
mass** (sum of partition weights equals total mass of :math:`\mu`).
The
:meth:`~orpheus.numerics.measure.DiscreteMeasure.partition_by`
method returns a tuple of
:class:`~orpheus.numerics.measure.DiscreteMeasurePartition` entries,
each carrying the partition label, the indices into the parent
measure, and the restricted measure :math:`\mu_\lambda` on the same
space as :math:`\mu`.

Round-trip identity
-------------------

For any partition predicate :math:`\ell`, the direct sum of
partition measures equals the parent modulo ordering:

.. math::
   :label: partition-round-trip

   \mu \;=\; \mu_{\lambda_1} \oplus \mu_{\lambda_2}
              \oplus \cdots \oplus \mu_{\lambda_K}.

.. vv-status: partition-round-trip documented

This is the **inverse-of-direct-sum** identity, verified by
``tests/gates/numerics/test_measure_partition.py`` on a Lebedev grid
under the octant-sign predicate. The ``invariance_group`` and
``degree_of_exactness`` fields are dropped on each partition entry
— a partition typically breaks any global invariance, and the
polynomial-exactness of the parent rule does not survive
restriction.

Octant partition — the canonical use
------------------------------------

The motivating use is the **angular octant partition** of a
spherical cubature: with the predicate

.. math::
   :label: octant-sign-predicate

   \ell(\hat\Omega)
   \;=\; \bigl(\mathrm{sign}\,\mu_x,\;
                \mathrm{sign}\,\mu_y,\;
                \mathrm{sign}\,\mu_z\bigr),

.. vv-status: octant-sign-predicate documented

the partition produces the eight octants of :math:`S^2` (or four
in 2-D, where :math:`\mu_z = 0` is degenerate and contributes a
separate ``sign=0`` entry). The
:class:`~orpheus.numerics.quadrature.Quadrature` class exposes
``octants`` as a cached property delegating to ``partition_by`` —
the SN sweep then iterates **octants** (4 in 2-D — structural)
and **anti-diagonals per octant** (sweep-DAG topology —
structural), with the :term:`ordinate` axis (:math:`N_{\text{oct}}`)
**internal** to every :meth:`apply` call within an octant.

This is the operator-algebra-level realisation of the SN
performance plan's central principle: *the metric should know its
iterative structure*. The Python ``for n in range(N)`` over
ordinates that exists in the legacy 2-D wavefront sweep is
replaced by a tensor-product action vectorised across the
octant-restricted ordinate axis.

Cross-method consumers
----------------------

The partition primitive is **infrastructure** — it is consumed by
multiple solvers wherever a measure is naturally split by a
discrete labelling predicate (per :ref:`tensorial-framing`):

.. list-table:: Cross-method consumers of partition_by
   :header-rows: 1
   :widths: 24 38 38

   * - Solver
     - Predicate
     - Source
   * - **SN 2-D sweep**
     - Octant-sign predicate
       :eq:`octant-sign-predicate` — partitions the angular
       cubature into the 4 (2-D) or 8 (3-D) sweep octants.
     - Wave 2 of SN performance plan (closed Issue #4); the SN
       sweep then iterates octants and dispatches each octant to a
       per-octant
       :class:`~orpheus.sn.loss_representation.sweep_graph.SweepDependencyGraph` —
       see :ref:`sweep-octant-dependency-graph` for the full
       architecture.
   * - **MoC track-bundle direction grouping**
     - Polar-angle bin predicate — partitions tracks by polar
       angle :math:`\theta`.
     - Future MoC consumer.
   * - **MC boundary-current scoring by hemisphere**
     - Sign-of-outward-normal predicate — partitions track-
       boundary intersections into incoming / outgoing.
     - Future MC consumer.
   * - **SN boundary realiser** (§16A.5)
     - Per-boundary-face incoming-ordinate predicate —
       partitions ordinates by which face they enter.
     - Future SN boundary-condition consumer.

Test invariants
---------------

The partition primitive carries three :math:`\mathrm{L0}` invariants
verified by
``tests/gates/numerics/test_measure_partition.py``:

1. **Disjoint union**: every parent index appears in exactly one
   partition entry's ``indices`` array.
2. **Weight conservation**: the sum of restricted measure weights
   over all partitions equals the parent's total mass.
3. **Per-partition well-formedness**: every partition's
   ``measure`` carries the same ``space`` tag as the parent and
   has consistent ``nodes.shape[0] == weights.shape[0]``.

The tests run on Lebedev orders 5, 9, and 17 under the octant-sign
predicate and on a randomised generic predicate.


.. _1-d-primitive-constructors:

1-D primitive constructors
==========================

The 1-D rules a reader meets first are:

- ``LEGENDRE.gauss(n)``
  (:meth:`~orpheus.numerics.generating_measure.GeneratingMeasure.gauss`
  on :data:`~orpheus.numerics.generating_measure.LEGENDRE`) —
  Gauss-Legendre on :math:`[-1, 1]`, exact to algebraic degree
  :math:`2n - 1` **against** ``legendre``; weights sum to 2.
- ``CHEBYSHEV_T.gauss(n)``
  (the same method on
  :data:`~orpheus.numerics.generating_measure.CHEBYSHEV_T`) —
  Gauss-Chebyshev (first kind) on :math:`[-1, 1]`, exact to algebraic
  degree :math:`2n - 1` **against** ``chebyshev_t``, whose weight is
  :math:`(1 - x^2)^{-1/2}`; weights sum to :math:`\pi`.
- ``equispaced(a, b, n)`` (a test-side fixture,
  ``tests/gates/numerics/_measure_fixtures.py``, since 2026-11-20) —
  midpoint rule on :math:`[a, b]`, exact to algebraic degree 1 against
  ``uniform([a,b])``; weights sum to :math:`b - a`.

The module once also shipped ``gauss_legendre(n)`` and
``gauss_chebyshev(n)`` as functions; each was the one-line body
``LEGENDRE.gauss(n)`` / ``CHEBYSHEV_T.gauss(n)`` under a second name, with
no production caller, and both were retired (2026-10-19, ruling 12 of
the numerics untangling) so that a generating measure is the one place a
Gauss rule is made. ``equispaced`` was the only non-Gauss rule on
an interval, and the measure-algebra tests used it as their fixture; it
moved to the test side on 2026-11-20 (wave W0, unit ``dead``), where its
fixture users read it.

.. important::

   **The first two agree on every attribute a reader would think to
   compare, and integrate differently.** ``[M]`` at :math:`n = 4` both
   carry support :math:`[-1,1]`, orthogonal system ``ALGEBRAIC`` and
   degree 7 — and on the *unweighted* :math:`\int_{-1}^{1} x^6 dx`,
   Legendre gives :math:`0.285714` (exactly :math:`2/7`) while
   Chebyshev gives :math:`0.981748`. The **reference measure** is the
   only thing that distinguishes them, which is why a degree is stored
   as half of an :class:`~orpheus.numerics.exactness.ExactnessClaim`
   rather than as a bare integer, and why the (retired) quadrature selector's V
   conjunct compared claims rather than degrees
   (:ref:`quadrature-selection-algorithm`, stage 2). A degree is an
   index into the orthogonal system *of a measure*; the integer alone
   does not say which.

Higher-dimensional rules are built by composition. The tensor product
``LEGENDRE.gauss(n_mu) * equispaced(0.0, 2*np.pi, n_phi)`` (with the test-side ``equispaced``) gives a rule
on the **parameter rectangle**
:math:`(\mu, \varphi) \in [-1,1] \times [0, 2\pi)` — the standard
polar-azimuthal split.

.. warning::

   That product is **not yet a rule on** :math:`S^2`, and this page
   claimed it was until 2026-08-02. `[M]` It carries ``nodes`` of shape
   ``(n, 2)`` on support ``"[-1,1] × [0,6.28…]"``, while the production
   sphere rule
   :func:`~orpheus.numerics.quadrature.rules_product.product_mu_phi`
   carries ``(n, 3)`` on ``"S^2"``. The missing step is the
   **pushforward** onto direction cosines,

   .. math::

      (\mu, \varphi) \;\longmapsto\;
      \bigl(\sqrt{1-\mu^2}\cos\varphi,\;
            \sqrt{1-\mu^2}\sin\varphi,\; \mu\bigr),

   which is a change of *space*, not merely of coordinates — and it is
   exactly the step under which
   :attr:`~orpheus.numerics.measure.DiscreteMeasure.degree_of_exactness`
   is dropped, because polynomial exactness in :math:`(\mu, \varphi)` is
   not polynomial exactness in the direction cosines. ``product_mu_phi``
   performs the map itself rather than composing these two primitives;
   the two differ further in the azimuthal convention
   (``equispaced`` places **midpoints**, the production rule
   **left-endpoints**).


.. _gauss-rules-correctly-rounded:

The Gauss rules are correctly rounded
-------------------------------------

**The contract.**  Every node and every weight a
:class:`~orpheus.numerics.generating_measure.GeneratingMeasure` returns from
:meth:`~orpheus.numerics.generating_measure.GeneratingMeasure.gauss` is the
float64 **nearest to its exact value**.  Where an exact value lies on the
midpoint of two adjacent floats, the nearest is not unique and the rule is the
IEEE 754 default: the even neighbour.  A correctly rounded real is unique
otherwise,
so the rule is a property of the measure and of nothing else: not of the
platform's linear-algebra library, its version or its thread count.  The
contract covers every family the module ships (Legendre, Chebyshev of the
first and second kinds, Jacobi :math:`(a, b)`, Laguerre :math:`(a)`,
Hermite) and the affine remap
:meth:`~orpheus.numerics.generating_measure.GeneratingMeasure.on`.
Production reaches the Legendre family through
:func:`~orpheus.numerics.quadrature.rules_1d.gauss_legendre_on_mu`, and every
Gauss–Legendre, product or folded angular quadrature carries its
Gauss–Legendre factor through it. ``LEGENDRE.gauss(n)`` is that one construction; the module-level
``measure.gauss_legendre`` that once repeated it under a second name is
retired. No production code reaches the other families.

**Why the floats are not the textbook's.**  A measure
:math:`d\lambda = w(x)\,dx` fixes monic orthogonal polynomials obeying
:math:`p_{k+1}(x) = (x - \alpha_k)p_k(x) - \beta_k p_{k-1}(x)`, and the
Golub–Welsch theorem (Golub and Welsch 1969) reads the :math:`n`-point Gauss
rule off the symmetric tridiagonal Jacobi matrix :math:`J_n` with diagonal
:math:`\alpha_0, \ldots, \alpha_{n-1}` and off-diagonal
:math:`\sqrt{\beta_1}, \ldots, \sqrt{\beta_{n-1}}`:

.. math::

   x_i = \lambda_i(J_n), \qquad w_i = \mu_0\,\bigl[v_i\bigr]_1^{\,2},

the eigenvalues and :math:`\mu_0 = \int d\lambda` times the squared first
components of the unit eigenvectors.  That equation *defines* the rule.  Evaluated in float64 by a symmetric
eigen-solver it does not produce the correctly rounded rule, for two
measured reasons:

- **The output is the platform's.**  `[M]` 2026-09-30, after macOS 27.0.1
  replaced Accelerate, :func:`numpy.linalg.eigh` returned a Gauss–Legendre
  4-point rule that differs from the previous release's by
  :math:`(-1, 0, +1, -2)` ULP in :math:`(x_1, x_2, w_1, w_2)` (recovered by a
  coordinate search over ULP shifts that reproduces 496 of 496 frozen
  snapshot elements), and 24 bit-level pins downstream went red on an
  unchanged tree (the evidence entry is "AP38 platform bit pin" on
  :doc:`/development/evidence/vv-anti-patterns`).
- **The output is not accurate to the last place, and the error grows with
  the order.**  `[M]` 2026-10-01, Golub–Welsch Legendre rules against the
  correctly rounded ones: nodes within 5 ULP up to :math:`n = 64` (36 at
  :math:`n = 128`); weights 7 ULP at :math:`n = 4`, 14 at 8, 75 at 16, 122 at
  32, **445 at 64** and 3428 at 128.  The weights degrade because an
  eigen-solver delivers eigenvector components to an *absolute* accuracy near
  :math:`u\,\lVert v\rVert = u` (:math:`u = 2^{-53}`), while the weights near
  the interval's ends are small, so their *relative* error grows as they
  shrink `[R]`.  For Hermite at :math:`n = 64` the tail weights have no
  correct digit at all (off by :math:`6.7\times10^{16}` ULP).

**The construction.**  The rule is computed in arbitrary precision with
``mpmath`` and rounded once:

1. **One definition of the measure.**  Each family's recurrence coefficients
   :math:`(\alpha_k, \beta_k)`, with Gautschi's storage convention
   :math:`\beta_0 = \mu_0`, are written once, as closed forms evaluated in the
   arithmetic the caller passes (``HighPrecision(digits)``, or exact rationals
   so that the exact-tie decision of step 5 reads the same definition), in the module :mod:`orpheus.numerics.recurrence`
   (one builder per family, e.g. :func:`~orpheus.numerics.recurrence.jacobi_recurrence`)
   and carried by
   :attr:`~orpheus.numerics.generating_measure.GeneratingMeasure.exact_recurrence`.
   The float coefficients
   (:meth:`~orpheus.numerics.generating_measure.GeneratingMeasure.recurrence`)
   and the mass are their rounded images, so a consumer reading coefficients
   and a consumer reading the rule read the same numbers.
2. **The orthonormal polynomials by their recurrence.**  With
   :math:`\hat p_{-1} = 0` and :math:`\hat p_0 = \beta_0^{-1/2}`,

   .. math::

      \sqrt{\beta_{k+1}}\;\hat p_{k+1}(x) \;=\; (x - \alpha_k)\,\hat p_k(x)
      \;-\; \sqrt{\beta_k}\;\hat p_{k-1}(x)

   (Gautschi 2004, Eq. 1.3.13), and its derivative by the differentiated
   recurrence,
   :math:`\sqrt{\beta_{k+1}}\,\hat p'_{k+1} = \hat p_k + (x - \alpha_k)\,\hat
   p'_k - \sqrt{\beta_k}\,\hat p'_{k-1}`.
3. **The nodes by Newton.**  The nodes are the :math:`n` zeros of
   :math:`\hat p_n`.  Each is reached by Newton's iteration
   :math:`x \leftarrow x - \hat p_n(x)/\hat p'_n(x)` from a SEED, the
   corresponding eigenvalue of the float :math:`J_n`.  The seed only selects
   which root Newton converges to; it carries about sixteen correct digits,
   Newton doubles them per step, and the iteration stops when the step is
   below :math:`10^{5-d}` relative at :math:`d` working digits.  What the
   platform's eigen-solver returns therefore cannot reach the rule `[R]`:
   every seed in a root's basin converges to the same exact root.  A seed
   that fails to converge in 50 steps, or two seeds that converge to one
   root, raise :class:`ArithmeticError` rather than return a rule with a
   missing node.
4. **The weights are Christoffel numbers.**
   :math:`w_i = 1 / \sum_{k=0}^{n-1} \hat p_k(x_i)^2` (Gautschi 2004,
   Theorem 1.46).  This is the same number Golub–Welsch reads off the
   eigenvector: the unit eigenvector of :math:`J_n` for :math:`x_i` is
   :math:`(\hat p_0(x_i), \ldots, \hat p_{n-1}(x_i))` divided by its norm, so
   :math:`\mu_0 [v_i]_1^2 = \mu_0\,\hat p_0^2 / \sum_k \hat p_k(x_i)^2 = 1 /
   \sum_k \hat p_k(x_i)^2`, because :math:`\hat p_0^2 = 1/\mu_0`.  Computed
   this way a small weight is a ratio of positive sums and keeps its relative
   accuracy.
5. **Two working precisions, one rounding each, and agreement required.**
   The rule is computed at 40 and at 60 significant digits and each value is
   rounded once to float64.  The two results must be identical bit for bit,
   or the construction raises :class:`ArithmeticError`.  A disagreement means
   that some exact value lies so close to the midpoint between two adjacent
   floats that the 40-digit approximation could land on either side: the
   construction refuses to choose rather than choose silently.  This holds for an
   APPROXIMATE value; it is the
   strategy of Ziv (1991) for correctly rounded functions.  Agreement of two
   precisions alone does not certify the rounding (a value within the
   60-digit error of a midpoint could round the same wrong way at both), so
   every value is also **certified against its error interval**: with the
   radius :math:`\rho = 10^{10-d}` relative at :math:`d` digits (generous
   against Newton's quadratic convergence below its :math:`10^{5-d}`
   stopping step and the Christoffel sum's few lost digits `[R]`), both ends
   of :math:`[v - \rho|v|, v + \rho|v|]` must round to the same float64,
   or the value is refused.  At 60 digits that radius is about 35 orders of
   magnitude below a float64 spacing.  An EXACT value on the midpoint
   involves no guess, and the interval cannot decide it (it holds the
   midpoint whatever the precision), so it is decided in rational
   arithmetic: when the error interval holds exactly one boundary
   :math:`T` (the two ends are adjacent floats), a node equals :math:`T` iff
   :math:`\pi_n(T) = 0`, and a weight equals :math:`T` iff its node is a root
   of :math:`\gcd(\pi_n,\, K_n - 1/T)` over :math:`\mathbb{Q}` (:math:`K_n`
   the sum of :math:`\pi_k^2/h_k`, so :math:`w_i = 1/K_n(x_i)`); if equal the
   value is :math:`T` rounded half to even, otherwise it is refused as
   before.  The affine pushforward of a rule makes exactly such values (the
   centre node and the rational reference weights scaled by the exact
   :math:`s`).  The adjacency test is an implementation choice, not a refusal
   the law needs: for a value known to equal :math:`T`, ``float(T)`` is
   correctly rounded whatever the interval's width.  Each refusal has a
   witness in ``tests/gates/numerics/test_generating_measure.py``:
   ``test_a_value_its_error_interval_cannot_certify_is_refused`` lowers the
   coarse precision to 16 digits, where no value of the 64-point Legendre
   rule can be certified, and requires the raise;
   ``test_a_rule_that_rounds_differently_at_the_two_precisions_is_refused``
   disarms the certification and requires the comparison to refuse the same
   rule (`[M]` 2026-10-01, removing the comparison reddens it); and
   ``test_a_node_newton_cannot_converge_is_refused`` sets the Newton step
   limit to zero and requires the non-convergence refusal of step 3;
   ``test_a_single_boundary_straddle_that_is_not_the_exact_value_is_still_refused``
   requires the refusal of a straddle of one boundary whose value is not that
   boundary; ``test_the_weight_decision_refuses_an_unequal_tie_and_has_its_domain``
   requires the ``does not isolate the node`` refusal and the decision's
   domain; and ``test_an_exact_value_on_a_rounding_tie_is_rounded_half_even``
   is the witness of the exact-tie gate itself.
6. **Symmetry is a theorem, not an imposition.**  A weight is even exactly
   when :math:`\alpha_k \equiv 0`, which
   :attr:`~orpheus.numerics.generating_measure.GeneratingMeasure.is_symmetric`
   reads off the recurrence.  For such a measure the exact rule satisfies
   :math:`x_i = -x_{n-1-i}` and :math:`w_i = w_{n-1-i}`, and round-to-nearest
   commutes with negation, so the correctly rounded rule has the symmetry bit
   for bit.  The construction therefore computes the non-negative half and
   mirrors it, with an odd rule's centre node exactly :math:`0`; nothing is
   averaged.
7. **No zeroth-moment renormalisation.**  A float Gauss routine commonly
   ends by rescaling its weights so that they sum to :math:`\mu_0` (numpy's
   and scipy's do).  Applied to correctly rounded weights that rescale would
   *un-round* them, so it is not applied.  The weight sum is a consequence:
   ``test_weight_sum_is_within_one_float_step_of_the_mass`` gates it per
   family, and the Legendre weights sum to exactly ``2.0``.
8. **Cache, without shared arrays.**  The rounded nodes and weights are
   cached per ``(measure, recurrence, n)`` as tuples, which cannot be
   mutated.  Keying on the recurrence as well as the measure's identity keeps
   two constructions of one measure (``jacobi(0, 0)`` and Legendre) computed
   separately, so their agreement stays a cross-check and not a cache read
   (`[M]` 2026-10-01, the elegance review: keyed on the measure alone, the
   Jacobi construction was never run after Legendre's).  Every
   call builds a fresh :class:`~orpheus.numerics.measure.DiscreteMeasure`
   from fresh arrays, so no caller can corrupt the next caller's rule
   (``test_a_returned_rule_cannot_corrupt_the_next_one``).  `[M]` 2026-10-01
   one Legendre rule costs about 0.08 s at :math:`n = 64` and 0.29 s at
   :math:`n = 128` at 60 digits, once per process.
9. **The affine remap stays correctly rounded.**
   :meth:`~orpheus.numerics.generating_measure.GeneratingMeasure.on`
   transforms the coefficients in the working precision and, for the
   exact-tie decision, exactly in the rationals
   (:math:`\alpha'_k = s\alpha_k + c`, :math:`\beta'_0 = s\beta_0`,
   :math:`\beta'_k = s^2\beta_k` with :math:`s = (b-a)/2`,
   :math:`c = (a+b)/2`); float endpoints are binary rationals and enter
   exactly.

A consequence worth naming: ``jacobi(0, 0)`` and ``LEGENDRE``, which reach
their coefficients by different code, agree **bit for bit**, because both
round the one exact rule.  A float construction does not give this: `[M]`
2026-10-01 under Golub–Welsch 7 of the specialisation rows
(``jacobi(-1/2, -1/2)`` against Chebyshev-1 and its siblings) read red, the
float :math:`\beta_k` of the two routes differing in the last place and the
eigen-solver amplifying the difference.

**What verifies it.**

- ``tests/gates/numerics/test_gauss_rules_correctly_rounded.py`` (277 rows)
  compares every family at :math:`n \in \{1, 2, 3, 4, 5, 8, 16, 33, 64\}`
  (and 128 for Legendre) with an independent reference computed at 80 digits
  by a route that shares nothing with production above mpmath's arithmetic
  (``instrument-doctrine`` X4): Newton on the classical polynomial in its
  standard, non-monic normalisation (DLMF §18.9 recurrences for Legendre and
  Jacobi, mpmath's hypergeometric ``laguerre`` and ``hermite``), with the
  weights from the Christoffel closed forms in the derivative
  :math:`P_n'` (Szegő 1975, Eqs. 15.3.1, 15.3.5, 15.3.6; Abramowitz and
  Stegun 25.4.29, .38, .45, .46).  The reference is itself gated: its
  recurrences against mpmath's own definitions, and its rules against the
  closed-form moments :math:`x^0, \ldots, x^{2n-1}` of each weight.  The rows
  assert the rule bit for bit, exact symmetry, the Jacobi specialisations
  bit for bit, the weight sum, and the cache's isolation.  `[M]` 2026-10-01:
  101 of 277 rows red on the pre-change tree; a battery of five mutations
  against the shipped contract (renormalisation kept: 53 red; Golub–Welsch
  without the mirror: 138; one weight off by 1 ULP: 105; a cache handing out
  its arrays: 2; the contract itself: 0).
- ``tests/gates/numerics/test_gauss_rule_fingerprint.py`` (21 rows) is the
  **producer fingerprint**: the SHA-256 of the little-endian bytes of the
  Gauss–Legendre nodes and weights for :math:`n \in \{2, 4, 8, 16, 20, 40,
  64\}`, through both ``LEGENDRE.gauss`` and ``gauss_legendre_on_mu``.  About
  100 frozen artefacts in 15 groups downstream (the S\ :sub:`N` regression
  snapshots, the walk-matvec and affine-carve baselines, ...) are bytes fed by
  one of these rules; when a rule's bytes move they all red at once with
  messages about fluxes, and this gate reds FIRST and by name, saying the
  rule moved.  The digests are computed from the 80-digit reference, never
  from production, and a second row recomputes them, so a digest re-pinned
  from a non-correctly-rounded production reds.  It is the platform
  independence WITNESS: the same digests must hold on Linux (OpenBLAS) and on
  macOS (Accelerate) alike `[R]` (the Linux reading is the continuous
  integration run).  `[M]` 2026-10-01: 12 of 21 rows red on the pre-change
  tree; :math:`n = 2` was green there because the imposed symmetry and mass
  fix both numbers exactly.

.. _discrete-measure-symmetry-groups:

Symmetry groups for quadrature invariance
=========================================

A discrete measure :math:`\mu = \sum_i w_i \, \delta_{x_i}` is
:math:`G`-**invariant** under the action of a group :math:`G` iff
every :math:`g \in G` permutes the support points among themselves
in a weight-preserving way:

.. math::
   :label: discrete-measure-g-invariance

   \forall g \in G,\;\;\;
   \exists \text{ a permutation } \pi_g \in S_N
   \text{ such that }\;
   g(x_i) = x_{\pi_g(i)}
   \;\text{ and }\;
   w_i = w_{\pi_g(i)}.

.. (vv-status rationale) discrete-measure-g-invariance: Notation definition —
   G-invariance of a discrete measure (every g permutes the support points in a
   weight-preserving way). The definition the quadrature-selection containment
   check :eq:`subgroup-of-o3-containment` builds on; its concrete instances are
   the foundation gates in :file:`tests/gates/numerics/test_invariance_verdicts.py`
   (``test_lebedev_is_octahedral_invariant`` positive +
   ``test_lebedev_is_NOT_icosahedral_invariant`` negative, via
   ``DiscreteMeasure.is_invariant_under`` — spelled
   ``SubgroupOfO3.is_invariant`` until R2 of #434 on 2026-09-03). A
   definitional identity, not a solver claim.
.. vv-status: discrete-measure-g-invariance documented

When this holds, integrating any :math:`G`-invariant integrand
:math:`f` (i.e. :math:`f \circ g = f` for all :math:`g \in G`) against
:math:`\mu` is automatically :math:`G`-symmetric in the result —
no spurious low-order asymmetry leaks from the quadrature rule into
moments where physics demands their absence.

The groups themselves carry an order relation — containment in the
:math:`O(3)` lattice. For two subgroups :math:`H, K \subseteq O(3)`,

.. math::
   :label: subgroup-of-o3-containment

   H \subseteq K
   \;\Longleftrightarrow\;
   \forall g \in H,\; g \in K.

.. (vv-status rationale) subgroup-of-o3-containment: Verified
   transitively by the foundation tests in
   :file:`tests/gates/geometry/test_symmetry.py` — every named relation the
   gates assert (``Trivial ⊂ σ_z ⊂ O_h ⊂ O(3)``,
   ``SO(2)_z ⊂ O(2)_z ⊂ D_∞h ⊂ O(3)`` with the two OTHER axes asserted
   NOT inside D_∞h and SO(2)_a inside SO(3) on all three while O(2)_a is
   inside none of them, ``C_n ⊂ SO(2)_z`` for every n, the
   ``O_h \not\subset SO(3)`` improper-rotation test, the parameterised
   ``C_n ⊂ C_m \iff n | m`` rule, and reflexivity for every named entry)
   is asserted directly. The axis-dependent rows arrived with the SO(2)
   parameterisation on 2026-09-01 and were COMPUTED from the finite
   group's realization from #432 (2026-09-02); since #434 R1
   (2026-09-03) EVERY row is, and no relation between two groups is
   tabulated anywhere (see manifold-realization on the manifolds page).
   The row this comment used to name, ``SO(2) ⊂ O(2) ⊂ O(3)``, predates
   the O(2) → D_∞h rename recorded three paragraphs below — and note
   that the chain is TRUE again under the 2026-09-02 reading, where
   ``O2`` means the axis's stabiliser rather than the D_∞h entry.
   Tagged ``foundation`` rather than carrying a verification ladder
   slot because the containment lattice is a software invariant
   (Hamermesh 1962 §2.5; Stiefel & Fässler 1979 Ch. 4) — there is
   no L0..L3 physics-equation claim to ladder against.
.. vv-status: subgroup-of-o3-containment documented

The "if and only if" is the standard set-theoretic definition of a
subgroup; what it buys is a *decidable* order over the named entries
and the parameterised families, implemented by the single verb
:meth:`~orpheus.geometry.symmetry.Realization.contains` — a
computation on the two groups' realizations
(:ref:`manifold-realization`), not a lookup.

⛔ **There was a reverse-direction synonym** ``is_subgroup_of``, and
this sentence named it until 2026-09-03. #434 R1 retired it: two
spellings of one relation is the same defect one tier down as two
spellings of one group, and `[M]` it had **zero** production callers
against 14 test sites, all of which now read ``contains``. A relation
has one direction and one name; a reader who wants
``H.is_subgroup_of(G)`` writes ``G.contains(H)``.

.. warning::

   **This relation is not the quadrature-selection gate**, and reading
   it as one is precisely the error the selector shipped until
   2026-08-02. Two things break when it is used that way. Whether a
   *rule* carries a symmetry is a question about its **nodes** —
   answered by :eq:`discrete-measure-g-invariance` through
   :meth:`~orpheus.numerics.measure.DiscreteMeasure.is_invariant_under` —
   whereas a lattice query can only consult a *declared* tag, which may
   be false or merely under-claimed. And the geometry side is not one
   group at all: it splits into the continuous half the dimensional
   reduction spends (which fixes the angular **domain**) and the
   discrete half still owed (which the nodes must realize as a
   permutation). Both corrections are set out under
   :ref:`quadrature-selection-algorithm`.

   ⛔ This paragraph read that "quadrature selection in ORPHEUS
   therefore reduces to a containment check", with the geometry side
   given as its whole natural symmetry group (slab
   :math:`\to SO(2) \times \sigma_x`, sphere :math:`\to O(3)`,
   hexagonal lattice :math:`\to D_{6h}`), and closed by claiming that
   containment "is sufficient to preserve every symmetry the geometry
   exhibits". Those readings were retired on 2026-08-02 and survived
   here until 2026-08-14, three screens above the section that
   describes what replaced them — which is the worse failure mode,
   because a page that contradicts itself can be cited for either
   sentence.

ORPHEUS's relevant sub-lattice of :math:`O(3)` is **finite and
small**. Slab, sphere, 1-D / 2-D Cartesian geometries combined with
the four shipped quadrature families (Gauss-Legendre, Lebedev,
level-symmetric, product) span the `[M]` **six** named entries encoded
in :class:`~orpheus.geometry.symmetry.Realization` — ``Trivial``,
:math:`D_{\infty h}`, ``O_h``, ``I_h``, ``SO(3)``, ``O(3)`` — plus
`[M]` **five** parameterised families :math:`C_n`, :math:`D_{nh}`,
:math:`\sigma_a`, :math:`SO(2)_a` and :math:`O(2)_a`. ⛔ That last
count read **four** until 2026-09-02, when #432 added
:class:`~orpheus.geometry.symmetry.O2` — the pointwise stabiliser of a
coordinate axis, the group an axial orbit space is NAMED by
(:ref:`manifold-orbit-space-stabiliser`).

⛔ This sentence read *"the **seven** named entries … ``Trivial``,
``SO(2)``, …"* until 2026-09-01. The axial rotation group left the enum
that day and became :class:`~orpheus.geometry.symmetry.SO2`, a frozen
dataclass parameterised by its axis — the same move the reflection had
made on 2026-08-02, for the same reason and after the same kind of
wrong answer. **The enum is now exactly the groups that have no axis to
name.** The argument is
:ref:`manifold-so2-axis-is-a-parameter`; the one-line version is that
the tree carries two polar axes at once — the real spherical-harmonic
basis and the slab's marginal are about :math:`x`, every product rule's
polar factor is about :math:`z` — so a group tag that did not name its
axis was a claim about the wrong pole in one of its two uses.

.. important::

   **A tag is a NAME; the answers come from a realization** (#434 R1,
   2026-09-03). Every entry above — named or parameterised, finite or
   continuous — is turned into the pair (identity component, one
   representative per connected component) exactly once, and every
   question this page asks of a group is one computation on that pair.
   The classification that makes the pair sufficient, its one-line proof
   (:math:`\mathfrak{so}(3) \cong (\mathbb R^3, \times)` has no
   two-dimensional subalgebra, so a connected subgroup is
   :math:`\{e\}`, a circle about a named axis, or :math:`SO(3)`), and
   the per-question bodies are derived once on the manifolds page:
   :ref:`manifold-realization`. **Edited there, mirrored here.**

   What this page owns is the measure-facing consequence, and it is the
   one that keeps ERR-072 shut: a CONTINUOUS group is never sampled,
   because its identity component is decided by CONNECTEDNESS — a
   connected orbit inside a finite point set is a point — and its
   remaining finitely many components are asked as a finite group is.
   The predicates below are those two statements read at each family.
   `[M]` 2026-09-03 the carve moved **0 of 270** ``is_invariant_under`` cells
   (10 shipped rules × 27 group spellings) and **0 of 10** walk reports,
   measured against a pinned pre-carve tree.

.. note::

   The reflection group joined the parameterised families on
   2026-08-02. It was a named, parameter-free ``Z_2`` entry realized as
   :math:`\sigma_z`, under a docstring calling the plane a convention.
   `[M]` It is not: ``product(4, 3)`` is :math:`\sigma_z`-closed and
   **not** :math:`\sigma_x`-closed, and the tag answered ``True``.
   Worse, the tag meant two different things by node shape — the 3-D
   arm tested :math:`\sigma_z`, the 1-D arm tested :math:`x \to -x`
   plane-free — so on an asymmetric :math:`\mu`-set the two arms
   disagreed, the 3-D one *certifying* a set that violates
   :math:`\mu \to -\mu`. Naming the plane is what makes the two arms
   answer one question.

   ⭐ **The axial rotation group followed on 2026-09-01, and the
   repetition is the point.** ``SO2`` was a named, parameter-free entry
   realized about :math:`z`: its exactness criterion asked whether every
   node had :math:`\rho = \sqrt{x^2 + y^2} = 0`. `[M]` run against the
   slab marginal's own embedded nodes — whose first row is
   :math:`(-0.96028\ldots,\,0,\,0)` — that criterion returns **False**,
   so the one shipped rule whose orbit space *is* :math:`S^2/O(2)_a`
   reported that it was not invariant under the group it had been
   quotiented by. Same defect shape, one axis over, one month later.
   ⟹ **a group realized on a coordinate axis carries that axis as
   data.** ``ORPHEUS`` has now reached that ruling twice by shipping a
   wrong answer first; :math:`C_n` is the remaining candidate, and it is
   deliberately un-parameterised until a second consumer appears
   (:ref:`manifold-so2-axis-is-a-parameter`).

.. note::

   Three statements in this paragraph were falsified by later work and
   are corrected above; they are recorded because each was load-bearing
   when written.

   * It named :math:`O(2)`. That entry is **realized** as axial
     rotations plus :math:`\sigma_h`, which is :math:`C_{\infty h}`,
     not :math:`O(2)` — and under either reading the asserted relation
     :math:`D_{nh} \subseteq O(2)` is false, because :math:`D_{nh}`
     carries :math:`C_2` axes lying *in* the plane. Renamed to
     :math:`D_{\infty h}`, which does contain every :math:`D_{nh}`.
     ⭐ Since 2026-09-02 the name :math:`O(2)_a` is back in the lattice
     and means the *other* group — the pointwise stabiliser of an axis,
     :math:`C_{\infty v}` — which is the group the old name should have
     meant and the one an axial orbit space is named by
     (:ref:`manifold-orbit-space-stabiliser`). :math:`D_{nh} \subseteq
     O(2)_a` remains **false** for :math:`n \ge 2` under that reading
     too, for the same reason: those :math:`C_2` axes flip
     :math:`\hat e_a`.
   * It called :math:`C_n` / :math:`D_{nh}` "reserved for forthcoming
     hex / triangular lattices". They are in **active use**: the
     product rule on :math:`S^2` is tagged :math:`D_{n_\varphi h}`,
     computed from its nodes. (It previously advertised :math:`SO(2)`
     — a claim **no** finite point set on :math:`S^2` can satisfy.)
   * It said containment "is captured exhaustively by a static dict; no
     character-table or generator-based machinery is implemented because
     none is yet needed." Both halves are now false. Containment between
     two FINITE groups is decided by **computed matrix containment** on
     their realized operator sets. ⛔ This bullet went on to say that
     *"the static table is consulted only when one side is continuous"*
     — true when written and false since #434 R1 (2026-09-03): there is
     no static table left to consult, because a continuous group is
     represented by its identity component and its coset
     representatives and is asked the same two questions a finite one is
     (:ref:`manifold-realization`). The lattice itself is a
     **computed**
     Hasse diagram of maximal-subgroup relations, walked downward from
     high symmetry to find the symmetry a node set actually has — the
     crystallographic construction. A *declared* invariance group is a
     claim with no construction behind it, and such claims shipped false
     here more than once; a computed one cannot lie about the object it
     was computed from.

Lebedev quadratures (Lebedev 1976) and level-symmetric :math:`S_N`
quadratures (Carlson & Lathrop 1968) are :math:`O_h`-invariant *by
construction*: their generating points are constrained to lie on
the orbits of the octahedral group through the choice of
free-parameter algebraic equations. The
:meth:`~orpheus.numerics.measure.DiscreteMeasure.is_invariant_under`
check therefore *confirms* what the construction
guarantees rather than *discovering* invariance — its job is to
verify that the project's wrapper code preserves the property the
literature establishes, and to reject accidental loss (e.g., a
quadrature reshaped through a non-symmetric pushforward).

The non-trivial design choice for ``is_invariant_under`` is that a finite
group is asked through **every one of its elements** — not through a
sample, and not through a fingerprint. The realization closes the
shipped generating set once and memoises it (8 sign flips × 6
coordinate permutations close to the 48 elements of :math:`O_h`; 60
proper rotations plus the inversion to the 120 of :math:`I_h`), and
the check verifies that each element's image of the node array agrees
with the input under a matching that must also be a BIJECTION
(ERR-073's guard). Closure under a generating set does imply closure
under the group it generates, so the generator-only shortcut would be
*sound* here; it is not taken, because that same soundness argument is
the one that failed for the continuous families and produced ERR-072,
and one rule that holds for every family is worth more than saving 40
matrix products on a memoised object.

⛔ **This paragraph described a "fingerprint strategy" until
2026-09-03** — a sorted :math:`(|x|, |y|, |z|)` multiset for
:math:`O_h`, and a 12-element *representative orbit* for :math:`I_h`.
Both were retired code long before the prose was: `[M]` the call chain
:meth:`~orpheus.numerics.measure.DiscreteMeasure.is_invariant_under` reaches
contains none of ``sorted`` / ``fingerprint`` / ``multiset`` /
``icosahedron`` / ``vertex``. The :math:`I_h` half is worth naming as a
near miss — a 12-vertex representative orbit is ERR-072's own shape, a
finite sample standing in for a group — and it went out with the
closure check rather than because anyone noticed the resemblance.

A **continuous** group is not sampled at all — that is ERR-072, and the
criterion is exact. A finite point set is closed under :math:`SO(2)_a`
**iff every node lies ON axis** :math:`a`, because the orbit of any
point at distance :math:`\rho > 0` from that axis is a whole circle and
no finite set can contain one. So the predicate reads
:math:`\rho_a \le \texttt{atol}`, where :math:`\rho_a` is the norm of
the two coordinates *other* than :math:`a`'s.

⭐ **The axis's full stabiliser** :math:`O(2)_a` **shares that
criterion exactly, and adds no second condition** (#432, 2026-09-02).
Axis support is already forced by the :math:`SO(2)_a` half, and a point
*on* the axis is fixed by every vertical mirror, so the reflection
component contributes nothing. ⚠ It therefore does **not** ask for
:math:`\mu \to -\mu` symmetry: `[M]` an asymmetric node set
:math:`\mu \in \{0.3, 0.5, 0.9\}` on the :math:`x`-axis is
:math:`O(2)_x`-invariant and **not** :math:`\sigma_x`-invariant, because
:math:`\sigma_x` flips :math:`\hat e_x` and so lies in no
:math:`O(2)_x` (:ref:`manifold-orbit-space-stabiliser`).

⛔ **This paragraph read** *"the 1-D case (*:math:`SO(2)`*-invariance of
a measure on* :math:`[-1,1]`*) is trivial — there is no azimuthal
coordinate to rotate"* **until 2026-09-01, and that is exactly the
reading the axis parameter refutes.** It is not trivial and it is not
free: a 1-D measure's nodes are *embedded* before the predicate runs,
and the axis they land on decides the answer. `[M]` on
``Quadrature.gauss_legendre(8)``, whose support declares
:math:`S^2/O(2)_x`, ``is_invariant_under(SO2('x'))`` is **True** while
``SO2('y')`` and ``SO2('z')`` are **False** — and `[M]` 2026-09-02 the
stabilisers answer identically, ``O2('x')`` **True** / ``O2('y')``,
``O2('z')`` **False**. One true row of three, not
a vacuous yes. The embedding is read off the support: a rule on
:math:`S^2/O(2)_a` sits at its orbit barycentre :math:`\mu\,\hat e_a`
(:meth:`~orpheus.geometry.manifold.SphereQuotient.orbit_barycentres`, the
points the measure reads for a continuous group). ⛔ This
sentence went on *"(column 0 is the convention only for a bare interval,
which names no axis)"* until S5 (2026-10-19); since S5 a bare interval is
not asked an :math:`O(3)` question at all — it is acted on by the motions
of :math:`\mathbb{R}^1`, and the verb raises ``TypeError``
(:ref:`manifold-gspace`). `[M]`
``gauss_legendre_on_polar_orbit(8, "z")`` — the same eight floats,
declared about :math:`z` — is :math:`SO(2)_z`-invariant and **not**
:math:`SO(2)_x`-invariant, the exact mirror image.

The reflection :math:`x \to -x` remains the non-trivial *discrete* 1-D
check, and it is asked in one of two places, both a G-space action. On
:math:`S^2/O(2)_x` it is :math:`\sigma_x`, not "a reflection":
:math:`\sigma_y` and :math:`\sigma_z` lie in :math:`O(2)_x` and act
trivially on the orbit space, while :math:`\sigma_x` acts as
:math:`\mu \to -\mu` and carries the whole content. On the bare chart
:math:`[-1, 1]` (the product rule's polar factor) it is the interval's own
isometry :math:`x \mapsto a + b - x` at :math:`a + b = 0`. The two are one
map on the chart, which a gate checks as a commuting square
(:ref:`manifold-gspace`). ⛔ Until S5 this paragraph read *"under the
canonical* :math:`(\mu, 0, 0)` *embedding … the 1-D and 3-D checks are the
same question asked of the same embedding"*: the embedding was the
zero-padding S5 retired.

Tensor-product propagation of invariance is **deliberately dropped**
to ``None`` (see the metadata-propagation table above):
:math:`\mu \otimes \nu` is :math:`G_\mu \times G_\nu`-invariant, but
the diagonal subgroup of :math:`G_\mu \times G_\nu` is the natural
"join" only when both factors carry compatible group actions on a
shared space. Encoding the joint-group construction is left for a
later issue if and when a consumer needs it; today the field is
re-stamped on tensor-product results via
:meth:`~orpheus.numerics.measure.DiscreteMeasure.with_metadata`
when the caller knows the result is invariant.

.. _discrete-measure-invariance-module:

The verbs are the MEASURE's — compositions of its pushforward with its support's action
------------------------------------------------------------------------------------------

Invariance is a relation between **two** operands, and until 2026-09-03
the tree asked it of the wrong one. ``SubgroupOfO3.is_invariant(measure)``
put the verb on the group; R2 of #434 moved it onto the measure and gave
the kernel a module of its own, ``orpheus.numerics.invariance``. The
mathematics did not change — `[M]` **0 of 330** (rule × group) answers
moved against a pinned pre-carve tree — and the reason for the move is not
tidiness. S5 of the numerics untangling (2026-10-19, rulings 42 to 47)
then deleted that module: each verb is now a composition of two things the
measure already had, its pushforward and its support's action, through one
group-free verb.

**A group carries a realization and nothing else.** Since #434 R1 a
:class:`~orpheus.geometry.symmetry.Realization` *is* its identity
component plus one representative per connected component
(:ref:`manifold-realization`); that is enough to answer every question
about the group, and it is enough to answer no question about a point
set. The three things the predicate actually reads — the **nodes**, the
**weights**, and the **support the question is asked on** — are all
carried by the measure. A verb whose receiver supplies one operand and
whose argument supplies three is on the wrong object, and the import
graph said so out loud: ``symmetry`` had to import ``measure`` to spell
it, which is what made ``manifold`` unable to name a group at all
(:ref:`manifold-import-cycle`).

The composition, and the one verb it adds
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

:meth:`DiscreteMeasure.relabelling_to(other)
<orpheus.numerics.measure.DiscreteMeasure.relabelling_to>` is the only new
verb, and it knows nothing about groups. For two measures :math:`\mu` and
:math:`\nu` on ONE support it returns the permutation :math:`\pi` with
:math:`\nu`'s atom :math:`i` equal to :math:`\mu`'s atom :math:`\pi(i)`,
or ``None`` if no bijection exists:

.. math::

   x^{\nu}_i \;\equiv\; x^{\mu}_{\pi(i)}
   \ \ \text{(in the support's coordinates, to the node window)},
   \qquad
   w^{\mu}_{\pi(i)} \;=\; w^{\nu}_i
   \ \ \text{(to the weight window)} .

Two atoms are equal when their points are equal in the support's
:meth:`~orpheus.geometry.manifold.Manifold.coordinates` (the point identity:
two representatives of one orbit are one point of a quotient,
:ref:`manifold-gspace`) and their weights are equal. The point match is
:func:`~orpheus.geometry.transformation.permutation_between`, so ERR-073's
bijection guard and ERR-074's no-bare-``argmin`` guard hold. It refuses
two measures on different supports with ``ValueError`` (the same numbers
on another manifold are another measure), returns ``None`` for different
atom counts, and, being group-free, is defined on EVERY support: two
permuted energy-group measures relabel onto each other (`[M]`
``Permutation([2, 0, 1])``), because the point identity is on
:class:`~orpheus.geometry.manifold.Manifold` (the user's ruling of
2026-10-19, amending ruling 43).
It is the orderless, weak grade of the measure equality #403 asks for; it
does not close #403, whose ordered content equality is another question.

Every invariance verb is then a composition (the mathematics, and the
three conjuncts of ``is_invariant_under``, are at
:ref:`manifold-one-invariance-kernel`):

* ``permutation_under(g)`` is
  :eq:`manifold-invariance-composition`,
  ``μ.relabelling_to(μ.pushforward(μ.support.action(g)))``, with
  convention :math:`g(x_i) = x_{\pi(i)}`. One spelling serves 1-D, 2-D
  and 3-D G-spaces. It matches on the KIND of
  :meth:`support.refusal(g) <orpheus.geometry.manifold.GSpace.refusal>`:
  ``DoesNotMap`` (a translation off the sphere) and ``DoesNotNormalise``
  (a non-normaliser of a fold's spent group) return ``None``, because its
  callers own their refusal messages and branch on ``None``;
  ``OutOfDimension`` raises ``TypeError`` (*"no O(d) action"*). The first
  S5 draft caught ``ValueError`` around ``action`` instead, which the
  elegance review measured reading an internal bug as "not a symmetry"
  (:ref:`manifold-gspace`).
* ``certificate_under(G)`` is ``OrbitCertificate(G.elements, the
  permutations above)``, built from every ELEMENT (a point's stabiliser
  may be generated by a non-generator, so the singular set needs them
  all), or ``None``.
* ``is_invariant_under(G)``: normalise, then the continuous component
  fixes every node's ORBIT (each one-parameter generator of the identity
  component, a rotation by the irrational angle :math:`\sqrt2` or a unit translation,
  induces the identity permutation of the atoms, read through the support's
  orbit coordinate: :ref:`manifold-orbit-space-key`), then every representative
  has a permutation.
* ``singular_set_under(G)`` reads the certificate.
* ``symmetry_groups()`` is
  :func:`symmetry.maximal_satisfying <orpheus.geometry.symmetry.maximal_satisfying>`
  with ``is_invariant_under`` as its predicate, over
  :func:`symmetry.candidate_groups <orpheus.geometry.symmetry.candidate_groups>`
  of the ambient points, at the node window.
* The fold, :meth:`~orpheus.numerics.measure.DiscreteMeasure.quotient`, is
  unchanged: pushforward along the representative map onto
  ``support.quotient(G)``, then ``consolidate``.

⭐ **F1 — the weight leg compares TWO arrays, and the obvious matcher
compared one.** The design named
``geometry.transformation.permutation_preserving(points, images, weights)``
as ``relabelling_to``'s matcher (retired after S5 with
``RigidMotion.preserves``: neither had a production caller left, and the
one-array leg is this finding). It tested :math:`w_{\pi} = w` for ONE
weight array, which assumes image :math:`i` carries weight :math:`w_i`:
true of a pushforward, false of a general ``other``. The test-architect's
gate spec measured it (finding F1): `[M]` the mutation arm that passes one
measure's weights as the single array reddens
``test_a_reordering_is_returned_in_the_stated_direction``,
``test_the_weight_leg_compares_the_OTHER_measures_weights`` and one
weight-window row, while **all 707 agreement rows stay green**, because
every invariance question the tree asks is a pushforward, where the two
spellings coincide. The one-array matcher would therefore have been right
on every shipped question and wrong on the verb's own contract, and only a
test of the contract could see it. The shipped verb is
``permutation_between`` plus the two-array weight leg
:math:`w^{\mu}_{\pi(i)} = w^{\nu}_i`.

.. list-table:: The five verbs, on :class:`~orpheus.numerics.measure.DiscreteMeasure`
   :header-rows: 1
   :widths: 26 30 44

   * - Verb
     - Returns
     - What the empty answer means
   * - :meth:`~orpheus.numerics.measure.DiscreteMeasure.is_invariant_under`
     - ``bool``
     - ``False``: the group does not normalise the group the support
       spent, or its identity component moves a node's ambient point, or
       some representative fails to permute the weighted atoms on the
       support.
   * - :meth:`~orpheus.numerics.measure.DiscreteMeasure.certificate_under`
     - ``OrbitCertificate | None``
     - ``None`` has **three** causes, and only two of them mean "not
       invariant": a CONTINUOUS group has no finite element set to
       permute nodes by (a policy, not a verdict — the measure may well
       be invariant under it), the group may not act on the support, or
       some element may fail to permute. `[M]` 2026-09-03 on the 11
       shipped rules × their candidate sets, **99** rows returned
       ``None`` for the first reason alone, **6** of them on a measure
       that IS invariant.
   * - :meth:`~orpheus.numerics.measure.DiscreteMeasure.permutation_under`
     - ``Permutation | None``
     - The single-motion face of the certificate. ``None`` means the
       motion is not a symmetry **there** — on the support (on an orbit
       space, not in the ambient space), including a motion the support's
       action refuses.
   * - :meth:`~orpheus.numerics.measure.DiscreteMeasure.singular_set_under`
     - ``np.ndarray`` of indices
     - Raises rather than returning empty: :math:`\Sigma` is defined only
       on an invariant measure, so the illegal state is unrepresentable.
       An empty array is the *free* action, which is the fold's
       well-posedness condition.
   * - :meth:`~orpheus.numerics.measure.DiscreteMeasure.symmetry_groups`
     - ``tuple[Realization, ...]``
     - The maximal expressible groups leaving the measure invariant. Never
       empty: the trivial group always survives.

Every invariance verb (not ``relabelling_to``, which needs no group)
raises ``TypeError`` before answering when the support is not
a G-space (*"is not a G-space"*: energy groups, an index set, a product,
a fundamental domain) or, for an :math:`O(3)` question, when the support
is acted on by another dimension (*"has no O(3) action"*: a bare interval,
a circle, :math:`\mathbb{R}^1`, :math:`\mathbb{R}^2`), naming the support.
That message tells the reader of a chart rule to read it on the orbit
space whose chart it is, through
:meth:`~orpheus.numerics.measure.DiscreteMeasure.on_orbit_space`. Both
guards are tagged ``ELEGANCE-DEBT[guard] #624`` and retire when a measure
is typed by its support (`#624
<https://github.com/deOliveira-R/ORPHEUS/issues/624>`_). That the chart
rule still DECLARES ``Mirror('x')``, a tag its support now refuses to be
asked about, is `#622 <https://github.com/deOliveira-R/ORPHEUS/issues/622>`_.

`[M]` 2026-10-19, by AST over ``orpheus/`` on the S5 worktree (1134
files under ``orpheus/`` and ``tests/`` parsed; the known call
``measure.py:1142``, ``relabelling_to``, found as the positive control):
outside the compositions in ``measure.py`` there are **four** production
consumers — the fold's precondition (``measure.py:1408``, inside
:meth:`~orpheus.numerics.measure.DiscreteMeasure.quotient`), the ordinate
permutation (``directional.py:518``), the registry's stage 1
(``registry.py:1118``) and the product rule's derived group
(``rules_product.py:296``, ``:304``, ``:305``, three ``permutation_under``
calls, the second door S5 closed, below). ``GSpace.action`` has exactly
**one** production call site, inside ``permutation_under``
(``measure.py:1139``). The walk has no production consumer, and that is
deliberate: it is the *instrument* that checks a declared tag, not
something a solve calls.

.. _discrete-measure-invariance-no-facade:

Why there is no façade
~~~~~~~~~~~~~~~~~~~~~~~

``SubgroupOfO3.is_invariant`` was **deleted**, not kept as a one-line
delegation, and the user ruling that said so (ruling 2 of #434,
2026-09-02) gave the reason: *a façade would keep one deferred import
alive*. A method on the group that forwards to the measure still has to
name ``DiscreteMeasure`` — in its annotation at least — and the whole
point of the carve is that ``symmetry`` reaches no other package:
`[M]` 2026-10-19 its module-scope imports are
``orpheus.geometry.transformation`` (``symmetry.py:108``) and its own
numpy-only ``roots_of_unity``, and nothing else.

`[M]` 2026-09-03 that edge is not a stylistic preference. On a renamed
shadow copy of the package, one fresh interpreter per (variant, entry
point): with ``symmetry`` reading a single name from ``manifold`` at
module scope — which is all a façade's annotation would eventually cost —
**3 of 10** entry points imported, against **10 of 10** shipped. ⚠ And
``import orpheus`` alone was one of the three survivors, so a smoke test
on the package root reports GREEN on a façade that cannot serve one
numerics entry point (:ref:`manifold-import-cycle`).

The deprecation-shim reflex is the wrong one here for a second reason
that is worth stating separately: the migration is a **spelling** change
(receiver ↔ argument), so every call site had to be visited anyway. A
façade buys nothing at a call site that is already being edited; it only
buys a second name for one answer. S5 applied the same reasoning to the
deleted module: no ``invariance`` shim remains, and
``import orpheus.numerics.invariance`` raises ``ModuleNotFoundError``
(the gate module's ``test_the_invariance_module_is_deleted``).

.. _discrete-measure-invariance-one-closure:

ONE matcher, and the call sites that enter it
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

⛔ **Until S5 this section was titled** *"ONE closure, structurally rather
than by docstring"*, and what it described was true from R2 until then:
three docstrings had claimed *"one closure"* while the tree carried two
(the kernel inlined a character-for-character copy of the closure's
lambda), and R2 made the claim checkable — ``_orbit_closure``, the
per-operator match, had exactly one call site, inside
``_orbit_space_closure``, whose ``images_of`` argument was required (its
dead default was the ambient action), and ``_orbit_space_closure`` had
exactly three call sites, one per verb. Both functions are gone with the
module. They were the composition spelled inline: match ∘ pushforward ∘
induced action, beside a :meth:`~orpheus.numerics.measure.DiscreteMeasure.pushforward`
and an induced action the tree already shipped (the X4 smell of two
spellings of one quantity).

Since S5 the claim is a call-graph fact of another shape. Every invariance
question in the tree reaches ``permutation_between`` through
``relabelling_to``, and through nothing else: the gate module's counting
spy on ``DiscreteMeasure.relabelling_to`` (it asserts its own
installation) is entered by ``ordinate_permutation``, by the fold once
per element, and by ``spherical_product``'s derived group, and
``RigidMotion.preserves`` was entered **0** times by ``spherical_product``
(the route-away leg, written while it still existed; it is now retired).
`[M]` per the gate spec, the arm that inlines the matcher inside the verb
reddens 4 of 4 of those rows and the arm that keeps the old door reddens
the route row.

⭐ **The second door, and the cross-check it demoted (F9).** Until S5
``rules_product._derived_product_group`` asked its two factors through
``RigidMotion.preserves`` directly (retired after S5; the geometry law
gates O3, O4, O6 and O8 that pinned it now ask
``DiscreteMeasure(..., RealSpace(d)).permutation_under(g)``): the
circle factor under a :math:`C_{n_\varphi}` rotation and a vertical mirror
(2-D motions), the :math:`\mu` factor under the 1-D mirror. Those were the
only production invariance questions on a non-sphere measure, and they
bypassed the kernel — the kernel would have zero-padded the circle into
:math:`\mathbb{R}^3` (`[M]` per the spec, the composition on the old
measure raised *"cannot compose rigid motions of different dimensions: 2
and 3"* on all 42 factor rows). Since S5 it asks
``azimuthal.permutation_under`` on :data:`~orpheus.geometry.manifold.CIRCLE`
and ``polar.permutation_under`` on
:data:`~orpheus.geometry.manifold.COSINE_INTERVAL`, where :math:`\mu \to
-\mu` is the interval's own isometry (:ref:`manifold-gspace`). `[M]` the
42 factor rows (the 22 registry product rules and 20 ``folded_product``
parents) give the permutations ``preserves`` gave. The function's
docstring used to credit *"the Hasse walk over the ASSEMBLED nodes"* as an
independent realisation of these checks; after S5 both go through
``relabelling_to`` and share its matcher, so their agreement is no longer
independent evidence (``retirement-audit`` D.16, the gate spec's F9). The
surviving independent pin is ``test_the_certificate_against_an_independent_matcher``,
which rebuilds every element's permutation from its raw matrix with
``scipy.optimize.linear_sum_assignment``, and the docstring now says so.

⚠ **F6 — a new refusal had to be wired FIRST.** ``spherical_product``
now refuses a polar factor whose support is not ``COSINE_INTERVAL`` at
its top, as it already refused an azimuthal factor off the circle.
Without it a polar factor already read on :math:`S^2/O(2)_x` reached the
polar-mirror question first, and that question — a 1-D motion asked of a
quotient of :math:`S^2` — raises ``TypeError``, pre-empting the
pushforward's ``ValueError`` that a pinned row expected. The row is now a
discrimination row,
``test_spherical_product_refuses_a_polar_factor_off_the_chart_FIRST``:
the new fragment *"polar factor must be a rule on"* is present and the
pushforward's *"map's domain must be the measure's support"* is absent.

⚠ **F7 — the factor checks changed window, inertly.** Until S5 the
factor checks passed ``atol`` (``1e-13``) as both the node and the weight
window; through the measure the node window is 100 times that. `[M]` per
the spec, 42 of 42 factor rows give identical permutations.

.. _discrete-measure-invariance-refuted:

What was refused, and why
~~~~~~~~~~~~~~~~~~~~~~~~~~~

Each candidate below was considered for S5 and refused, with the
structural reason; a later session should not re-attack one without
answering its reason.

* **An** ``AngularMeasure(DiscreteMeasure)`` **subtype carrying the
  verbs.** Refuted in both directions (the F6 investigation, §F6.4): the
  chart :math:`\mu`-rule is angular and has no action, and a spatial point
  set has a meaningful :math:`D_{4h}`. Whether a support is acted on is
  a property of the SUPPORT, not of the measure's phase, which is why the
  type is :class:`~orpheus.geometry.manifold.GSpace` on the manifold.
* **A lower kernel over a bare weighted node set** (F6 placement (b)).
  It would remove the concept-order gate's pending edge and keep both
  defects: the zero-padding (a bare node set has no action to ask) and the
  hand-rolled closure.
* **The verbs as free functions in a downstream** ``invariance``
  **module** (option B of ruling 42). `[M]` about 130 test calls and 9
  production calls would have been re-pointed, and the fold would have had
  to move with them, because it needs the certificate. Its only gain over
  the shipped design is that the measure would hold no group-shaped verb.
  Under the shipped design the verbs are compositions of the measure's own
  pushforward with its support's action: a measure asking its own
  support, as ``integrate`` does. Ruling 42 supersedes the concept-order
  gate's comment *"a composition the measure does not own"*, which was
  written before the caller count and the fold's dependence on the
  certificate were measured.
* **The design's interval rule,** :math:`x \to -x` **iff** :math:`a = -b`.
  Not the interval's isometry group (F4); replaced by the one law
  (ruling 47, :ref:`manifold-gspace`).
* **Walk-versus-bruteforce agreement as evidence of downward closure**
  (F6 Frame 2's proposed first test: feed a predicate that is NOT
  downward-closed, and the walk and the brute force must disagree).
  Refuted for that question (the spec's F2): the walk descends from every
  failing node through the maximal-subgroup edges, so it visits every
  candidate not below an accepted one, and
  :math:`\max(\text{accepted}) = \max(\text{true set})` for ANY predicate.
  `[M]` 2000 random predicates on LS8's 32 candidates, all 2000 not
  downward-closed, **0** disagreements. The fact it establishes: the two
  methods are one definition evaluated twice, and their agreement is an X4
  tautology. Downward closure keeps its own law gate,
  ``test_invariance_verdicts.py::test_invariance_is_downward_closed``, and the row
  ``test_walk_and_bruteforce_agree_on_a_predicate_that_is_NOT_downward_closed``
  pins the fact so the agreement is not re-credited; the
  :func:`~orpheus.geometry.symmetry.maximal_satisfying` docstring says the
  same.
* **A bit-identity pin on booleans only.** A verdict is blind to WHICH
  permutation certifies it: `[M]` the arm that inverts every relabelling
  reddens 0 of 101 verdict rows and 42 certificate rows. The baseline
  therefore records permutations.
* **Re-generating the baseline after the carve.** It would compare the new
  kernel with itself (``retirement-audit`` D.14); the generator is frozen
  at ``c27830f5``.
* **Gating the action against** ``pts @ g.linear.T``. Replaced by the
  motion's own ``g.on_points(pts)``, so a correct implementation is not a
  false red for a summation-order difference.

.. _discrete-measure-invariance-barycentres:

Why the candidate set reads the orbit BARYCENTRES — the Reynolds projector
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The walk does not test every subgroup of :math:`O(3)`; it tests the
*expressible* ones, and the parameterised families :math:`C_n` /
:math:`D_{nh}` are bounded by counting the measure's distinct azimuths (a
:math:`C_n` rotation with :math:`n > 1` fixes no azimuth, so :math:`n`
divides that count). Until R2 the count was taken on the **stored** node
array, which meant one fold had two candidate sets depending on how its
nodes happened to be spelled. From R2 it was taken on the orbit
**barycentres**, and from S5 (2026-10-19) it was spelled
:func:`symmetry.candidate_groups(points)
<orpheus.geometry.symmetry.candidate_groups>` over
``support.ambient_points(nodes)`` (ruling 46): the
candidate set is a statement about a point set in :math:`\mathbb{R}^3`
and needs no measure, so it moved below the measure with the lattice
walk. Since the orbit spaces of points were split by their base (the flat
arm, the sphere arm and the trivial arm, 2026-12-17), ``ambient_points`` is
retired, because the orbit mean of a flat orbit space does not identify its
orbits, and the point set is the measure's own, ``_unfolded_points``, by the
cases of the note below; on a fold by a finite group the candidate set grew
by the cyclic and dihedral groups of the unfolded azimuths, every one a
``False`` verdict, and no verdict of a group already offered moved.

.. note::

   An orbit space whose group is finite is read through its *unfolded* support:
   the candidate set is taken over every image of every node's section lift
   under the group's elements (the points the folded rule came from), because
   the barycentre does not identify the orbits of every orbit space (it forgets
   :math:`\Omega_z^2` on :math:`S^2/D_{1h}`). The barycentres remain the
   points read for a continuous group, where a circle's finite carrier is its
   centre on the axis.

The justification is the projector, not a convention. A fold's
barycentre map is the **Reynolds projector**
:math:`P_H = \frac{1}{|H|}\sum_{h \in H} \rho(h)`, and `[M]` 2026-09-03
:meth:`SphereQuotient.orbit_barycentres
<orpheus.geometry.manifold.SphereQuotient.orbit_barycentres>` is
``np.array_equal`` to that sum computed directly from the group's
realized matrices, on both shipped folds (:ref:`manifold-lift`). Two
properties follow, and together they are the whole argument:

* :math:`P_H` is **equivariant under the normaliser** — for
  :math:`g \in N(H)`, :math:`g P_H = P_{gHg^{-1}} g = P_H g` — so every
  isometry that can act on the orbit space carries barycentres to
  barycentres. The stored representatives have no such property: they are
  a *section*, chosen by a tie-break, and a section is not equivariant.
* The stored representatives are, by construction, **not closed** under
  the group that folded them — that is what folding means. Counting
  azimuths on them therefore measures the section, not the orbit space.

`[M]` on ``folded_product(4, 8)``: the stored representatives have **4**
distinct azimuths and their barycentres have **2**
(``max|barycentre − stored| = 8.688e-01``). The consequences, measured
against a pinned pre-carve tree over the 11 shipped rules:

.. list-table:: `[M]` 2026-09-03 — the candidate set and the walk, before → after
   :header-rows: 1
   :widths: 28 20 52

   * - Rule
     - Candidates
     - :meth:`~orpheus.numerics.measure.DiscreteMeasure.symmetry_groups`
   * - ``gauss_legendre(2)``, ``(8)``, ``(16)``
     - 15 → **18**
     - :math:`\{O(2)_x, \sigma_x\}` → :math:`\{D_{2h}, O(2)_x\}`.
       :math:`C_2`, :math:`D_{1h}`, :math:`D_{2h}` are newly offered; the
       polar marginal's barycentres are :math:`(\mu, 0, 0)`, two
       :math:`z`-azimuths, so :math:`D_{2h}` is reachable and it
       **contains** :math:`\sigma_x`. A strengthening, not a move.
   * - ``folded_product(4, 8)``
     - 20 → **18**
     - :math:`\{D_{2h}\}` → unchanged. :math:`C_4` and :math:`D_{4h}` stop
       being offered, and `[M]` neither is an invariance of that rule, so
       the walk loses two rejections and no information.
   * - ``folded_product(4, 6)``
     - 18 → **18**
     - :math:`\{D_{1h}, \sigma_x\}` → :math:`\{D_{2h}\}`. The set is the
       same size and its members changed (:math:`C_3`, :math:`D_{3h}` out;
       :math:`C_2`, :math:`D_{2h}` in), and again :math:`D_{2h}` contains
       both answers it replaces. ⚠ This row is a **third** intended move,
       beyond the two the plan named — found only by running the whole
       roster rather than the two rules the plan listed.
   * - ``product(4, 8)``, ``product(3, 5)``, ``lebedev(5)``,
       ``lebedev(11)``, ``level_symmetric(4)``, ``level_symmetric(8)``
     - unchanged
     - unchanged (:math:`\{D_{8h}\}`, :math:`\{D_{5h}\}`,
       :math:`\{O_h\}`, :math:`\{O_h\}`, :math:`\{O_h\}`,
       :math:`\{O_h\}`) — every bare-sphere rule stores its own
       barycentres.

⭐ **The invariance PREDICATE moved on none of them.** `[M]` over a fixed
30-spelling group list × the same 11 rules — 330 rows, both trees built
from the same ``(rule, group.name)`` keys — **0** cells differ. What moved
is which questions the walk thinks to ask, and in every case the new
answer contains the old one.

.. _discrete-measure-invariance-gotchas:

Two gotchas, both measured
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

**(1) The chart step is currently INERT, and the barycentre step is
not.** The kernel matches nodes in the orbit space's *chart* coordinates:
since S5, ``relabelling_to`` compares the support's
:meth:`~orpheus.geometry.manifold.Manifold.coordinates` of the measure and
of its pushforward through the motion's
:meth:`~orpheus.geometry.manifold.GSpace.action` (``induced_action`` until
S5). It is
tempting to read that as the step that fixed the fold; it is not. `[M]`
2026-09-03, over every (rule × group × element) row on the 11 shipped
rules where the element normalises the quotienting group — **1027** rows
— an ambient nearest-neighbour match performed *on the barycentres*
returns the identical permutation to the chart match on **1027 of 1027**.
The step that changes an answer is reading the **barycentres** instead of
the stored representatives: `[M]` :math:`\sigma_y` on
``folded_product(4, 8)`` is ``None`` matched against the stored
representatives and the **identity permutation** matched against the
barycentres, chart or ambient alike.

⟹ a gate written on the chart step has no shipped witness and cannot
have one until an entry ships whose Reynolds projector is *not* injective
on orbits (on :math:`S^2` a mirror's is, and an axial entry's chart is a
bijection onto :math:`[-1,1]`). That is ``vv-principles`` #19 read at the
design tier: the chart is what makes the question well-posed on a general
orbit space, and it is not what any shipped answer turns on. Say so
rather than crediting it.

**(2) The two windows are not one window.** ``atol`` throughout is the
**weight** window, and node positions are matched at
:data:`~orpheus.numerics.measure._NODE_WINDOW_FACTOR` (= 100) times
it. The asymmetry is deliberate — a node coordinate is the accumulated
result of a matrix product against a constructed direction cosine, while
a weight is usually read straight from a table — and it is spelled once,
as :data:`measure.WEIGHT_ATOL <orpheus.numerics.measure.WEIGHT_ATOL>` and
``measure._node_window(atol)`` (in ``invariance`` from R2 until S5, which
moved them to the measure that owns the match).
`[M]` 2026-09-03, by AST over the seven modules the carve touches, the
count of *executable* ``1e-13`` constants falls **9 → 3**, and the three
survivors are each a different window with its own name:
``WEIGHT_ATOL``'s own definition, ``directional._REFLECTION_ATOL`` (the
ordinate-permutation weight window, documented as the same number and
re-declared where it was consumed; retired 2026-10-19, so
``Quadrature.ordinate_permutation`` now takes ``permutation_under``'s
``WEIGHT_ATOL`` default and the window has one name) and
``rules_product.spherical_product``'s ``atol`` default (a *composition*
tolerance, not an invariance one). ⚠ Both
windows are ABSOLUTE: for a rule whose weights are :math:`O(10^{-3})` the
weight test is correspondingly stricter in relative terms. That is a
known characteristic of the check, not an accident of it.

.. _quadrature-selection-algorithm:

Quadrature selection algorithm
==============================

.. note::

   ⛔ **The selector this section narrates retired on 2026-11-20** (wave
   W0, unit ``dead``; ERR-118 is recorded as retired with its code in
   :doc:`/theory/verification/error_catalog`). It had no production
   caller (``solve_sn`` takes an explicit quadrature), and a caller names
   its rule through the
   :class:`~orpheus.numerics.quadrature.directional.Quadrature` factories.
   What survives is the **catalogue** (the four
   :class:`~orpheus.numerics.quadrature.registry.QuadratureSpec` values in
   :data:`~orpheus.numerics.quadrature.registry.quadrature_registry`) and
   the stage-0 and stage-1 legs, which are the methods of
   :class:`~orpheus.numerics.quadrature.registry.AngularSymmetry`
   (``admits_domain``, ``domain_refusal``, ``admits_symmetry``). Every
   statement below about the "selector", its "log" and its "stages 2 to
   4" is the record of that design, in the past tense.

Issue 5 of the SN reshape campaign installed a tagged registry over four
of the quadrature-rule primitives — Gauss-Legendre on :math:`\mu`,
Lebedev, level-symmetric :math:`S_N`, and the polar-times-azimuthal
product rule — plus a selector that picked the right
:class:`~orpheus.numerics.measure.DiscreteMeasure` for a
geometry-and-target-degree pair. The registry entries are the four
:class:`~orpheus.numerics.quadrature.registry.QuadratureSpec` values in
:data:`~orpheus.numerics.quadrature.registry.quadrature_registry`.

Selection was fundamentally a **five-stage filter** in priority order.
The stages are numbered here exactly as the selector numbered them, so a
rejection message read off the selector's log — which
always named its stage — pointed at the paragraph that explains it.

0. **Domain compatibility.** The rule's nodes must live on the angular
   domain the geometry's *dimensional reduction* left behind —
   :math:`\mathcal{D}_Q = S^2 / K_{\text{geom}}`, with :math:`K` the
   stabiliser the reduction SPENT — or on a **fold** of it by a symmetry
   the solution still HAS. A slab integrates the azimuth out
   analytically, so its angular variable is :math:`\mu = \cos\theta`
   alone, and a rule whose nodes are points of :math:`S^2` is the
   **wrong shape of object** — not an over-resolved one, not an
   expensive one, but a rule for a different integral. A cylinder
   retains both angular degrees of freedom and wants :math:`S^2` or a
   fold of it.

   This stage is **not** a refinement of the symmetry stage below. It
   asks about a *different fact* of the geometry (see
   :class:`~orpheus.numerics.quadrature.registry.AngularSymmetry`, and
   the subsection *The ledger: spent, unspent, owed* below), and the two
   conjuncts are logically independent: without stage 0, the symmetry
   stage alone admits a Lebedev rule for a slab, because an
   :math:`O_h`-invariant rule certainly satisfies the :math:`\sigma_x` a
   slab owes.

   ⭐ **The domain is a LATTICE relation, not an equality — #429 tracker
   2.2b, 2026-09-02.** A rule may legitimately live on a *fold* of the
   geometry's domain, :math:`X = \mathcal{D}_Q / H`, and the shipped
   cylindrical rule does: ``folded_product`` halves the sphere by
   :math:`\sigma_y`. ⭐ **And the fold needs a LICENCE, which is a third
   fact about the geometry — #434 R3, 2026-09-03.** So the stage asks
   two things, and neither is declared anywhere; both are read off the
   orbit-space catalogue and the containment lattice:

   .. math::
      :label: quadrature-stage-zero-descent

      \text{stage 0} \iff
      \bigl(S^2/K_{\text{geom}} \twoheadrightarrow X\bigr)\ \text{exists}
      \ \wedge\
      H_Q \subseteq \Gamma_{\text{geom}}\, K_{\text{geom}} .

   .. (vv-status rationale) quadrature-stage-zero-descent: The shipped
      body of ``AngularSymmetry.domain_refusal`` written as a predicate
      (``admits_domain`` is its ``is None``). A selection rule, not a
      solver claim, with no L0..L3 ladder slot; the verifiable content
      is the registry's own selection gates in
      ``tests/gates/numerics/test_registry.py`` — the class
      ``TestStageZeroIsTheDescentArrowPlusTheUnspentSymmetry`` carries a
      live witness for EACH conjunct — plus the measured (rule x
      geometry) grid recorded on the manifolds page
      (:ref:`manifold-gamma-slot`).
   .. vv-status: quadrature-stage-zero-descent documented

   where :math:`X` is the manifold the rule's nodes live on and
   :math:`H_Q` is the group :math:`X` was quotiented by
   (:attr:`DiscreteMeasure.quotient_group
   <orpheus.numerics.measure.DiscreteMeasure.quotient_group>`,
   :math:`\{e\}` for a bare rule).

   **The descent arrow** is
   :func:`~orpheus.geometry.manifold.quotient_onto` — the SAME arrow a
   frame's G0 reads (:ref:`frame-g0-descent-arrow`), of which equality
   is the identity case. It answers whether a rule's node set is even
   *addressable* from this geometry's domain.

   **The coverage test** is the fold licence. :math:`\Gamma K` is a
   SET, not a group, so this is not a lattice query; it is nonetheless
   exactly decidable in two conjuncts, and the derivation — plus why
   :math:`\Gamma` must be finite while :math:`K` need not be — is at
   :ref:`manifold-coverage-by-a-product-section`. The reading is: *a
   fold may spend only what the solution has, modulo what the reduction
   already spent.* `[M]` 2026-09-03 the four verdicts that pin it — the
   slab's own rule through :math:`O(2)_x \subseteq \{e\}\,O(2)_x`, the
   :math:`\sigma_y` fold admitted on the cylinder and REFUSED on
   ``cartesian2d``, and a :math:`\sigma_z` fold admitted on both — are
   the content of that gate class.

   ⛔ **The second conjunct read the OWED closure until 2026-09-03, and
   that was ERR-081.** From tracker 2.2b to #434 R3 it asked whether
   what the descent arrow *spends* lies in :math:`\Gamma_{\text{owed}}`,
   through a helper ``manifold.spent_group(source, target)`` that named
   the arrow's spent group and raised a ``NotImplementedError`` on the
   induced map between two quotients of one base. Two consequences, one
   of them a live defect:

   - a symmetry recorded so that a **reflecting face** is an exact
     ordinate permutation was read as evidence that the **solution** is
     even under it, and on a z-uniform Cartesian plane those differ —
     `[M]` that plane owes :math:`D_{2h}` and is even in :math:`\mu_z`
     alone, so a :math:`\sigma_y` fold was admitted and `[M]` **2 of
     the 4** :math:`(\operatorname{sign}\mu_x,
     \operatorname{sign}\mu_y)` sweep quadrants of ``folded_product(4,
     8)`` are empty;
   - it needed an equality short circuit in front of it, because
     reading the fold group against the geometry's own domain refuses
     that domain: `[M]` :math:`\sigma_x \not\supseteq O(2)_x`. The
     coverage test needs no such case — `[M]` the slab's own rule is
     :math:`O(2)_x \subseteq \{e\}\,O(2)_x` — so ``admits_domain`` is
     TOTAL: `[M]` 2026-09-03, 0 raises over 4 geometries × 7 rules —
     the five ``Quadrature`` factories, the chart-level
     ``gauss_legendre_on_mu``, and a constructed :math:`\sigma_z` fold
     (the grid is tabulated at :ref:`manifold-gamma-slot`).

   ⛔ Before that, until 2026-09-02, the stage was
   ``measure.support == self.support``, and `[M]` it refused the
   shipped cylinder configuration outright.

1. **G compatibility (symmetry).** The rule's node set must be closed
   under the closure the geometry still OWES —
   :math:`R_{\text{geom}} \subseteq \operatorname{Sym}(Q)` — the part
   of the geometry's symmetry that cannot be integrated away and must
   therefore be realized as a permutation of the ordinates. A
   quadrature with **less** symmetry imprints spurious low-order
   asymmetry on a symmetric problem (Lebedev 1976, §1; Stiefel &
   Fässler 1979 Ch. 5) and cannot represent a reflecting boundary
   exactly: the face reflection maps ordinate :math:`m` to ordinate
   :math:`m'` *exactly* only if the node set is closed under it. A
   quadrature with **more** symmetry is fine — the extra symmetry is
   unused, not violated.

   :math:`\operatorname{Sym}(Q)` is **computed from the rule's nodes**
   by :meth:`~orpheus.numerics.measure.DiscreteMeasure.is_invariant_under`
   applied to a generating set (:eq:`discrete-measure-g-invariance`),
   never read from a declared tag. ⭐ Since #429 tracker 2.2b
   (2026-09-02) that computation is made **on the rule's own support**:
   a rule on an orbit space is asked whether :math:`\Gamma` permutes its
   ORBITS, not whether it permutes the representatives that stand for
   them. ``admits_symmetry`` asks the same question it always asked, and
   it became correct for a folded rule only because that predicate moved
   (:ref:`manifold-one-invariance-kernel`). ⛔ **This passage read** *"its
   own text did not change — it is still* ``Γ.is_invariant(measure)``\ *"*
   **until 2026-09-03**: R2 of #434 changed the text and nothing else,
   the body now reading
   ``measure.is_invariant_under(self.owed)`` — the field was called
   ``discrete_residual`` until #434 R3 renamed it on 2026-09-03
   (:ref:`discrete-measure-invariance-module`). `[M]` :math:`\sigma_y` and
   :math:`D_{2h}` read ``False`` on ``folded_product(4, 8)`` before that
   step and ``True`` after, because :math:`\sigma_y` acts trivially on
   :math:`S^2/\sigma_y`; `[M]` on ``gauss_legendre(8)`` and
   ``product(4, 8)`` **0 of 15** and **0 of 23** candidate-group answers
   changed. The containment lattice
   :eq:`subgroup-of-o3-containment` is the order relation *on the
   groups*; it is not the gate, and routing the gate through it fails
   in **both** directions:

   - A declaration can be **false**, and then the gate passes on a lie.
     ``product_mu_phi`` advertised :math:`SO(2)`, which no finite point
     set on :math:`S^2` can satisfy, and that single falsehood was the
     only reason this gate admitted the product rule for a cylinder.
   - A declaration can be **true but not maximal**, and then the gate
     rejects a rule it must accept. Every measure is
     ``Trivial``-invariant, so tagging Gauss-Legendre ``Trivial`` is not
     a lie — and ``[M]`` a lattice query against that tag answers
     ``False`` for the slab's owed :math:`\sigma_x`, while
     ``admits_symmetry``, which asks the nodes, answers ``True``. The
     rule the slab must accept would be the one rejected.

   Asking the nodes cannot go wrong either way: a computed group cannot
   lie about the object it was computed from. This is pinned by
   ``test_the_symmetry_leg_asks_the_nodes_not_the_declared_tag``, which injects
   the understated-but-true declaration precisely so the gate is not
   defended by a counter-example that a later bug fix could dissolve.
   All four shipped rules now declare their maximal group honestly —
   ``[M]`` :math:`\sigma_x`, :math:`O_h`, :math:`O_h` and
   :math:`D_{n_\varphi h}` — so on today's registry the two routes
   agree. That agreement is a property of today's tags, not of the
   design, which is why the principle is stated rather than measured.

   ⛔ This stage required :math:`G_{\text{geom}} \subseteq G_Q`, the
   geometry's whole group inside the rule's **declared** group, and
   named :eq:`subgroup-of-o3-containment` as the mechanism that drove
   it, until 2026-08-14. Every clause of that was retired on
   2026-08-02. :math:`G_{\text{geom}}` recorded the **spent**
   continuous half and became the **owed** closure — written
   :math:`\Gamma_{\text{geom}}` until #434 R3 gave that letter to the
   UNSPENT symmetry on 2026-09-03, and :math:`R_{\text{geom}}` since;
   :math:`G_Q`, a declared parameter-free field
   on the spec, became :math:`\operatorname{Sym}(Q)`, computed from the
   instantiated nodes; and the lattice stopped being the mechanism. The
   retired gate was unsatisfiable by any discrete azimuthal rule and
   could only ever pass on a false declaration — see the admonition
   under *Geometry → angular-symmetry assignment* below for the
   compensating pair of errors that made it look healthy.

2. **V compatibility (exactness).** The rule's exactness **claim** must
   dominate the query's:
   :math:`\mathcal{E}(Q) \succeq (\lambda_{\text{geom}},\, d)`. One
   claim dominates another iff it is against the **same reference
   measure** *and* its degree is at least as large — the domination
   display under :eq:`quadrature-selection-criterion` states it
   formally.

   **The reference is not decoration.** A degree is an *index into the
   orthogonal system of a measure*, so the same integer means different
   things against different measures, and a rule can match on space, on
   orthogonal system **and** on degree while being exact against the
   wrong thing. That is not hypothetical, and this page's own two
   :ref:`1-D primitives <1-d-primitive-constructors>` are the witness:
   ``[M]`` ``LEGENDRE.gauss(4)`` and
   ``CHEBYSHEV_T.gauss(4)`` (:math:`n = 4`)
   agree on all three (support :math:`[-1,1]`, system ``ALGEBRAIC``,
   degree 7) and differ on the **unweighted**
   :math:`\int_{-1}^{1} x^6 \, dx` — a monomial comfortably inside that
   degree — by **0.696**: Legendre returns :math:`0.285714`, which is
   exactly :math:`2/7`, while Chebyshev returns :math:`0.981748`, about
   :math:`3.4\times` the true value. Neither rule is broken; each is
   delivering its full advertised accuracy against the measure it was
   built for.

   Transport integrates :math:`\phi = \int \psi \, d\Omega`
   **unweighted**, so :math:`\lambda_{\text{geom}}` is Lebesgue measure
   on whatever angular domain the reduction left behind — ``legendre``
   on :math:`[-1,1]`, ``uniform(S^2)`` on the sphere. It is *derived
   from the spent group*, by :attr:`AngularSymmetry.reference
   <orpheus.numerics.quadrature.registry.AngularSymmetry.reference>`,
   exactly as the domain is (see *The ledger* below) — and since
   #429 tracker 3.1 (2026-09-02) the two are derived from **one
   object**: the property reads
   :func:`~orpheus.numerics.generating_measure.pushforward_reference` of the very orbit space
   that ``support`` returns, where the measure is the measure layer's
   answer for that orbit space's group rather than a second table (:ref:`manifold-pushforward-reference`).

   Most rules have a parameter-dependent degree — :math:`2n - 1` for
   Gauss-Legendre, ``order`` for Lebedev,
   :math:`\min(2 n_\mu - 1,\, n_\phi - 1)` for the product rule — and
   the selector **inverts** it to pick the smallest parameter set
   reaching :math:`d`. ⚠ Level-symmetric :math:`S_N` has **no formula**:
   its realized degree is build-measured, and :math:`N - 1` is only the
   lower bound the inversion uses, which is why the inversion
   over-shoots (see the ⛔ blocks below for the measured table).
   Lebedev's gap structure (no rules at orders 33, 37, 39, 43, 45, 49)
   is handled by rounding up to the next tabulated order; if the target
   exceeds the table's top end (47 in scipy's tabulation), the rule is
   rejected at this stage with a clear message.

   **An inversion is a request, not evidence.** So the claim the *built*
   rule actually carries is verified, and there are three ways to fail
   it (the three gates of the selector's V stage in
   :file:`tests/gates/numerics/test_registry.py`, retired with the selector on
   2026-11-20): the rule carries **no
   claim** at all; its claim is against the **wrong reference**; or its
   degree falls **short of the target**, which is a spec whose own
   inversion over-promised and was therefore caught rather than trusted.
   Each arm is mutation-verified to bite — disabling it reddens exactly
   one gate (measured at the change, 2026-08-14; the unmutated control
   leaves 55 passing).

   ⛔ This conjunct read :math:`\deg(Q) \ge d` until 2026-08-14, and it
   was never *checked*. The stage only **inverted**: it asked each spec
   for parameters and trusted the answer, so nothing in the selector
   ever compared a built rule against the target at all. Both halves of
   that are now repaired, and they are separate defects — a bare integer
   is not a claim (it omits the measure that gives it meaning), and an
   unverified request is not a verification (a spec that over-promises
   was believed). The witness for the first half is
   ``test_gauss_chebyshev_clears_every_stage_except_the_reference``: on
   a slab query, Gauss-Chebyshev at :math:`n = 4` is **admitted by
   stages 0, 1, 2-as-degree and 3** and refused by the reference alone,
   so without this conjunct list position decides whether it wins.

   ⚠ **Level-symmetric has a top end too, and it is** :math:`S_{18}`:
   from :math:`S_{20}` the per-orbit weight solve has no *positive*
   solution **on this node seed**, so the rule does not exist and its
   inverter returns ``None`` — the same "cannot reach the target with
   any supported parameters" channel Lebedev uses past order 47. The
   frontier belongs to the seed, not to the level-symmetric shape,
   which is why it has moved once already and may move again. The
   measurements, and why positivity is not tradeable, are at
   :ref:`quadrature-ls-positivity` and are deliberately not restated
   here: the frontier is **discovered by attempting the construction**
   rather than compared against a constant, and a second copy of the
   limit — in this page, or in the inverter — is exactly the thing that
   drifts away from the node set. The ⛔ below is that drift, measured.

   ⛔ This bullet gave the level-symmetric degree as
   :math:`\max(3,\, N - 1)`, and the paragraph above it put the top end
   at :math:`S_{12}` with ``[M]`` a minimum weight of :math:`-0.027` at
   :math:`S_{14}`, until 2026-08-14. Both were true of the pre-#337
   node seed :math:`\mu_1^2 = 4/(N(N+2))` and were falsified on
   2026-08-08, when **#337** replaced it with the moment-matched root.
   ``[M]`` the measured degree is now :math:`3, 5, 7, 9, 11, 11, 15,
   15, 17` at :math:`S_2 \ldots S_{18}` — no clean formula in
   :math:`N` — so :math:`\max(3, N-1)` *under*-claims by 2 wherever it
   is wrong; and ``[M]`` the smallest weight at :math:`S_{14}` is
   :math:`+0.01299` — positive — with the first negative one appearing
   at :math:`S_{20}`. Neither number was ever mismeasured. Their
   **configuration** stopped being the shipped one, which is the
   failure mode a copied measurement has and a pointer to the producing
   gate does not.

   ⚠ **The retired formula is a spot-check trap**, which is worth
   knowing before reaching for one: :math:`\max(3, N-1)` happens to be
   *right* at :math:`S_2`, :math:`S_{12}`, :math:`S_{16}` and
   :math:`S_{18}`, and wrong at :math:`S_4`, :math:`S_6`, :math:`S_8`,
   :math:`S_{10}` and :math:`S_{14}`. Four of the nine buildable orders
   confirm it — including :math:`S_{12}`, the order the retired
   frontier made salient. Checking one order is not checking a formula;
   the gate that decides this sweeps every order against the
   closed-form monomial integral
   (``tests/gates/numerics/test_advertised_degree_is_measured.py``).

   ⛔ Earlier still, the level-symmetric entry read :math:`N - 1`
   **(conservative)** until 2026-08-06.  It was neither: ``[M]`` the
   realized degree was **3 at every order**, so the number over-claimed
   from :math:`S_6` up (by 12 at :math:`S_{16}`) *and* under-claimed at
   :math:`S_2` — the signature of a formula describing a different
   construction rather than a cautious bound on this one.  Issue
   **#327** solved the weights per :math:`O_h` orbit; the degree became
   measured against the closed-form monomial integral, and the word
   "conservative" was retired because the figure is exact.

3. **Structural compatibility.** The consumer can request boolean
   flags that the rule must satisfy:

   - ``positive_weights`` — physics consumers reject negative-weight
     rules (Newton-Cotes :math:`n \ge 9`) because they amplify
     quadrature noise.
   - ``axis_aligned`` — Cartesian-friendly: nodes lie on coordinate
     axes (or include axis-aligned orbits, in the Lebedev case).
   - ``level_structured`` — exposes per-:math:`\mu` polar levels for
     the cylindrical SN sweep's azimuthal redistribution coefficients
     (Bailey-Morel-Chang 2010 Eq. (50)), which march per level in
     the order its Eq. (52) fixes.  ⛔ Credited to a **non-existent**
     "Bailey et al. 2009" *Annals of Nuclear Energy* record until
     2026-08-27; the equation numbers were right, the record was not
     (:ref:`bmc-equation-map`).
   - ``half_range_clean`` — ``measure.restrict(lambda x: x > 0)``
     gives a valid quadrature without re-normalisation.

   Only flags passed with value ``True`` constrain the search; ``False``
   and missing keys are interpreted as "don't care."

4. **Minimum points (cost).** Among candidates passing 0-3, pick the
   smallest :math:`N`. Each ordinate is a sweep direction in the SN
   solver, and sweeps dominate the runtime — the cheapest valid rule
   wins. The sort is stable, so an exact tie in node count is broken by
   position in :data:`~orpheus.numerics.quadrature.registry.quadrature_registry`.
   The count is read off the **built** measure that stages 0 and 1
   already forced into existence, never from a parallel formula that
   could drift from it.

Formally, the selection criterion is

.. math::
   :label: quadrature-selection-criterion

   Q^{\star} \;=\; \arg\min\Bigl\{\, n(Q) \;:\;\;
   S^2 / K_{\text{geom}} \twoheadrightarrow \mathcal{D}_Q
   \;\wedge\; H_Q \subseteq \Gamma_{\text{geom}} K_{\text{geom}}
   \;\wedge\; R_{\text{geom}} \subseteq \operatorname{Sym}(Q)
   \;\wedge\; \mathcal{E}(Q) \succeq (\lambda_{\text{geom}},\, d)
   \;\wedge\; F_{\text{req}} \subseteq F_Q
   \,\Bigr\},

.. (vv-status rationale) quadrature-selection-criterion: A record of the
   selector's design; the selector retired on 2026-11-20 (wave W0, unit
   ``dead``) together with the happy-path, negative-path and V-stage
   tests that read it. What
   :file:`tests/gates/numerics/test_registry.py` still gates are the
   conjuncts that live on as the legs of ``AngularSymmetry`` and the
   catalogue: the derived domain
   (``test_support_is_derived_from_the_spent_group_not_declared``), the
   independence of the domain and symmetry legs
   (``test_the_two_stages_are_independent_and_both_load_bearing``), what the
   owed group discriminates (``test_owed_symmetry_selects_by_azimuthal_parity``),
   computed-not-declared
   (``test_the_symmetry_leg_asks_the_nodes_not_the_declared_tag``), the two
   conjuncts stage 0 acquired on 2026-09-02 and 2026-09-03 (the class
   ``TestStageZeroIsTheDescentArrowPlusTheUnspentSymmetry``, a live witness for
   EACH), the independence witness for the reference half
   (``test_gauss_chebyshev_clears_every_stage_except_the_reference``) and
   ``test_every_registered_rule_speaks_one_of_the_two_reference_measures``
   pinning the shipped registry against the two derived references. Tagged
   ``foundation`` rather than carrying a verification ladder slot: the
   predicate is a software invariant, not a physics-equation claim with an
   L0..L3 ladder slot; the ladder lives on the rules themselves
   (``test_rules_*.py``).
.. vv-status: quadrature-selection-criterion documented

where :math:`n(Q)` is the number of nodes,
:math:`\mathcal{D}_Q` is the domain the rule's nodes live on and
:math:`H_Q` the group it was folded by (:math:`\{e\}` for a bare rule),
:math:`K_{\text{geom}}`, :math:`\Gamma_{\text{geom}}` and
:math:`R_{\text{geom}}` are the three facts the geometry records — what
its reduction SPENT, what its solution keeps UNSPENT, and the closure it
still OWES (:class:`~orpheus.numerics.quadrature.registry.AngularSymmetry`;
:math:`\Omega` is the direction throughout, never a group),
:math:`\operatorname{Sym}(Q) \subseteq O(3)` is the group the rule's
nodes are **computed** to be invariant under,
:math:`\mathcal{E}(Q)` is the rule's exactness **claim**
(:class:`~orpheus.numerics.exactness.ExactnessClaim` — a reference
measure together with a degree against it),
:math:`\lambda_{\text{geom}}` is the measure the geometry integrates
against, and
:math:`F_Q \subseteq \{\text{positive\_weights}, \text{axis\_aligned},
\text{level\_structured}, \text{half\_range\_clean}\}` is the rule's
structural-flag set. **Domination** is

.. math::

   \mathcal{E}(Q) \succeq (\lambda, d)
   \quad\Longleftrightarrow\quad
   \operatorname{ref}\mathcal{E}(Q) = \lambda
   \;\wedge\;
   \deg\mathcal{E}(Q) \ge d ,

a **partial** order, not a total one: two claims against different
references are simply **incomparable**, which is the whole point.
:math:`\deg = 7` against ``chebyshev_t`` is neither better nor worse
than :math:`\deg = 7` against ``legendre`` — it is an answer to a
different question, and a selector that ranked them would be ranking
answers to two questions on one scale.

.. admonition:: The equation stated the retired predicate for twelve
                days after the prose around it had been corrected
   :class: warning

   Until 2026-08-14 the body of :eq:`quadrature-selection-criterion`
   read

   .. math::

      Q^{\star} \;=\; \arg\min\Bigl\{\, n(Q) \;:\;\;
      G_{\text{geom}} \subseteq G_Q
      \;\wedge\; \deg(Q) \ge d
      \;\wedge\; F_{\text{req}} \subseteq F_Q
      \,\Bigr\},

   that is, three conjuncts where the criterion now has five, with the
   domain half absent entirely and the symmetry conjunct in its retired
   declared-tag form. The 2026-08-02 change that split spent from owed
   rewrote the geometry table, the worked examples, the rejection
   messages **and the predicate quoted inside this equation's own
   vv-status rationale**, and left the labelled equation alone.

   ⭐ **The equation has moved twice more since, and both times WITH its
   prose** — which is the discipline this admonition exists to install.
   #429 tracker 2.2b (2026-09-02) replaced the domain EQUALITY with the
   descent arrow, and #434 R3 (2026-09-03) added the coverage conjunct
   and re-lettered the owed closure from :math:`\Gamma_{\text{geom}}` to
   :math:`R_{\text{geom}}`, so that :math:`\Gamma` could name the
   UNSPENT symmetry. Each time the "where" list, the vv-status
   rationale's quoted predicate and the geometry table were edited in
   the same pass; the tell described below is what the check is for.

   The V conjunct then moved later the same day, from
   :math:`\deg(Q) \ge d` to the claim-domination form above, for an
   unrelated reason — it was a bare integer compared across measures
   that give it different meanings, and it was never checked at all.
   That history is in the ⛔ under stage 2; the two corrections are
   separate events that happen to share a date.

   **The tell was legible without reading any code.** The "where" list
   directly beneath the equation defined :math:`\mathcal{D}_Q` and
   :math:`\operatorname{Sym}(Q)` — two symbols that did not occur in
   the equation it annotated — and did not define :math:`G_Q`, which
   did. A definition list that does not match its own equation is
   reporting a correction that stopped one line short.

   **No build could have caught it.** The label existed, so every
   :eq:`quadrature-selection-criterion` reference resolved and Sphinx
   was silent at every severity, nitpicky mode included; the V&V matrix
   listed the label as covered, because coverage is recorded against
   the *label*, not against what the label says. A labelled equation is
   an API — correcting the prose around it does not correct it, and the
   equation is where a reader in a hurry actually looks.

The ledger: spent, unspent, owed — three facts, three stages
--------------------------------------------------------------

A geometry's angular symmetry does not act on the angular variable as
one undifferentiated thing. It splits by **how the action is used**, and
since #434 R3 (2026-09-03) the registry
(:class:`~orpheus.numerics.quadrature.registry.AngularSymmetry`) records
three parts, because a quadrature is asked three different questions:

* :math:`K`, the stabiliser the dimensional reduction **spends**. A slab
  is invariant under the full stabiliser :math:`O(2)_x` of its normal —
  every rotation about it and every reflection in a plane containing it
  — so :math:`\psi` depends on :math:`\Omega` only through
  :math:`\mu = \Omega\cdot\hat e_x`; the azimuth is integrated out
  analytically and never discretised. What this part determines is the
  *domain*: the angular variable lives on the orbit space
  :math:`S^2/K`, and the reference measure is the pushforward of
  :math:`d\Omega` along that quotient map. In curvilinear geometry the
  spent part is not free — its non-trivial fiber action reappears in the
  sweep as the angular-redistribution (:math:`\alpha`) term, which is
  where the reduction is paid for.
* :math:`\Gamma`, the FINITE symmetry the solution still has
  **unspent**, in the geometry's own local frame. A z-uniform problem is
  even in :math:`\mu_z`; an axisymmetric cylinder is even under the
  local azimuthal reflection as well. What this part determines is
  which **folds** stage 0 admits: a rule on :math:`S^2/H` is admissible
  iff :math:`H \subseteq \Gamma K`, i.e. the fold spent nothing the
  solution does not have.
* :math:`R`, the reflection closure still **owed**. It cannot be
  integrated away, so a quadrature must realize it as a permutation of
  the ordinates: the face reflection :math:`\sigma_{\hat n}` maps
  ordinate :math:`m` to ordinate :math:`m'` *exactly* only if the node
  set is closed under :math:`\sigma_{\hat n}`. This is the part a
  reflecting boundary condition consumes.

.. _quadrature-symbols:

.. admonition:: Symbols — and two letters that were re-bound on 2026-09-03
   :class: important

   This vocabulary has three groups and one direction, and the angular
   corpus spells one of the four letters two ways elsewhere. Read this
   block before quoting any equation on this page.

   .. list-table::
      :header-rows: 1
      :widths: 12 16 42 30

      * - Symbol
        - Field
        - Meaning
        - Was
      * - :math:`\Omega`
        - —
        - the DIRECTION — a point of :math:`S^2`, the variable
          :math:`\phi = \int \psi \, d\Omega` integrates over. Never a
          group, anywhere in this corpus.
        - unchanged
      * - :math:`K`
        - ``spent``
        - the stabiliser the dimensional reduction integrated away;
          derives the domain :math:`S^2/K` and the reference measure
        - :math:`G^0`, ``continuous_isotropy``
      * - :math:`\Gamma`
        - ``unspent``
        - the FINITE symmetry the solution keeps in the local frame —
          the fold licence
        - **did not exist**; the letter meant the row below
      * - :math:`R`
        - ``owed``
        - the reflection closure a reflecting face needs, realized as an
          ordinate permutation
        - :math:`\Gamma = G/G^0`, ``discrete_residual``

   ⚠ **Two of those four rows moved on the same day, and one letter
   changed sides.** Until 2026-09-03 the ledger had TWO entries, written
   :math:`G^0` and :math:`\Gamma = G/G^0`, as though they were a group
   and its component quotient. Both halves of that were wrong.

   * It was never a factorisation. `[M]` the slab and the sphere spend
     :math:`O(2)_x`, which is DISCONNECTED, so it is not any group's
     identity component and there is no :math:`G` for which the two
     recorded entries are :math:`G^0` and :math:`G/G^0`. The registry's
     own comment conceded as much — under :math:`SO(2)_x` the recorded
     :math:`\sigma_x` would be half of a Klein four-group — and #432
     re-keyed the row onto the full stabiliser without re-lettering it.
   * The owed closure was doing a **second job it was never a statement
     about**: licensing folds. That is ERR-081, and it is why
     :math:`\Gamma` is now the *unspent* symmetry.

   ⚠ A page or docstring that pairs :math:`\Gamma` with :math:`G^0`, or
   that calls :math:`\Gamma` a *residual*, is describing the two-entry
   ledger and predates 2026-09-03. ⚠ And :math:`\Omega` briefly named
   the owed group in a draft of the registry module docstring; it does
   not, and a scattering kernel in
   :math:`\Omega\cdot\Omega'` on the same page is what makes that
   collision unacceptable.

The three demands are of different **kinds**, and that is the structural
reason one stage cannot carry all of them. Stage 0 is a question about
the *carrier*: is this node set even a set of points of the right space,
or of a space that one legitimately descends onto? It compares two
manifolds through the orbit-space catalogue, and its answer is a type,
not a tolerance. Stage 1 is a question about the *arrangement of the
nodes within that carrier*: given that they are points of the right
space, is the set closed under a finite group action? Its answer is a
permutation-existence check (:eq:`discrete-measure-g-invariance`) run
against the nodes. Folding the two into one predicate over one group
would require comparing :math:`K`, which is routinely continuous,
against a finite point set — and that comparison has no true instances,
which is exactly the shape the retired gate had.

**And the third fact cannot be folded into either, which is the whole
content of ERR-081.** :math:`\Gamma` and :math:`R` are both finite and
both live on the same lattice, so a two-entry ledger reads as complete
and the second entry gets asked both questions. They are different
claims: *"the node set must be closed under this"* is a demand on the
QUADRATURE, while *"the solution is even under this"* is a fact about
the PHYSICS. `[M]` on the shipped table they agree on the cylinder
(:math:`D_{1h} \subset D_{2h}`, and the :math:`\sigma_y` fold is
licensed by both readings) and disagree on the plane, where
:math:`\sigma_y \in D_{2h}` is owed while the solution is even in
:math:`\mu_z` alone. Every shipped rule lives on the cylinder side of
that disagreement, which is why the two-entry ledger looked healthy
(``vv-principles`` anti-pattern #33 — a fact recorded for one job spent
on another).

**The domain is derived, never stored — and so is the measure on it.**
:attr:`AngularSymmetry.support
<orpheus.numerics.quadrature.registry.AngularSymmetry.support>`
computes :math:`S^2/K` from the spent group rather than holding a
second, independent column, so there is no state in which the domain
and the spent group disagree — they are one fact. An unmapped quotient
raises :exc:`NotImplementedError` rather than guessing, because a wrong
domain answer silently admits a rule of the wrong dimensionality. Both
halves are pinned by
``test_support_is_derived_from_the_spent_group_not_declared``.

:attr:`AngularSymmetry.reference
<orpheus.numerics.quadrature.registry.AngularSymmetry.reference>` is
the same construction one level down, and it answers the question the
support cannot: **the support says which space, the reference says
which measure on it.** ``[M]`` an **axial rotation** spent
:math:`\to` ``legendre``; nothing spent :math:`\to` ``uniform(S^2)``;
anything else raises :exc:`NotImplementedError`.

⛔ **The PREDICATE moved on 2026-09-02, and the sentence that named it
is history.** This paragraph continued *"⭐ Note the predicate: since
2026-09-01 the reference arm keys on* :attr:`rotation_axis
<orpheus.geometry.symmetry.Realization.rotation_axis>` *being
non-*``None``\ *, not on equality with one group"*. True when written;
repealed hours later by #429 tracker 3.1, which collapsed the twin the
way tracker 2.4 collapsed ``support``. The property now keys on
**nothing**: it *reads*
:func:`~orpheus.numerics.generating_measure.pushforward_reference` of the orbit space
``support`` already returns, and ``[M]`` for a slab the two are the
same object by ``is`` identity. The axis-generality the old predicate
bought did not go away — it moved into the derivation, which reads its
axis off the group and answers ``legendre`` for all three
(:ref:`manifold-second-twin-reference`).

The **reason** it is axis-general is unchanged and is the load-bearing
half: the pushforward of :math:`d\Omega` under
:math:`\mu = \hat\Omega\cdot\hat e_a` is :math:`2\pi\,d\mu` (Archimedes'
hat-box) for **every** axis (:eq:`manifold-quotient-pushforward`). The
measure on the chart does not know which pole produced it; only the
space does. Both answers are Lebesgue measure on the domain the
reduction left, because transport integrates
:math:`\phi = \int \psi \, d\Omega` unweighted — and ``legendre``
**is** Lebesgue on :math:`[-1,1]`: its weight is :math:`w(x) = 1` and
``[M]`` its mass is exactly :math:`2`. The name records the polynomial
family the measure generates, not a weighting.

⚠ **Two things the collapse did NOT change, and both are deliberate.**
The ``uniform(S^2)`` arm is *not* a catalogue read: a geometry that
spends nothing is handed the **base**, and Lebesgue on :math:`S^2` is a
property of the base that a :class:`~orpheus.geometry.manifold.Manifold`
does not carry — so ``pushforward_reference`` of the identity quotient is
``None`` and the registry keeps its own arm (user-ruled
2026-09-02). And the refusal is now reachable for a *second* reason: a
spent group whose orbit space the admission law refuses is refused by
``support``, one call earlier, while a spent **mirror** has an entry whose ``pushforward_reference`` is
``None`` — its pushforward is the weighted disk measure
:math:`2\,du\,dv/\sqrt{1-u^2-v^2}`, which no shipped
:class:`~orpheus.numerics.exactness.ReferenceMeasure` realization
spells. ``[M]`` that arm bites no shipped geometry, since none spends a
mirror; the message names the missing **work**
(:ref:`manifold-pushforward-reference`).

A rule can get the space right and the measure wrong — that is exactly
the gap stage 2's reference conjunct exists to close, and the
Gauss-Chebyshev witness above is what it looks like. ``[M]`` on the
shipped registry the two facts happen to travel together
(``GaussLegendre1D`` claims ``legendre``; ``LebedevSphere``,
``LevelSymmetricSN`` and ``ProductQuadrature`` all claim
``uniform(S^2)``), which is *why* the witness has to be constructed
rather than found — and why a conjunct with no shipped counter-example
still earns its place.

**Neither conjunct implies the other**, measured on the shipped
registry — drop either stage and the gate admits something wrong:

.. list-table::
   :header-rows: 1
   :widths: 22 14 14 10 10 30

   * - Candidate
     - Geometry
     - Nodes live on
     - Stage 0
     - Stage 1
     - What the missing stage would have let through
   * - ``lebedev_sphere(order=5)``
     - ``"slab"``
     - :math:`S^2`
     - ✗
     - ✓
     - An :math:`S^2` cubature serving a :math:`\mu`-marginal: being
       :math:`O_h`-invariant, it is certainly
       :math:`\sigma_x`-closed.
   * - ``gauss_legendre_on_polar_orbit(n=8, axis="x")``
     - ``"cylinder"``
     - :math:`S^2/O(2)_x`
     - ✗
     - ✓
     - A polar marginal serving a geometry whose two angular degrees
       of freedom both survive.
   * - ``gauss_legendre_on_mu(n=8)``
     - ``"slab"``
     - :math:`[-1,1]`
     - ✗
     - ✓
     - ⭐ **New row, 2026-09-01.** The *chart-level* rule, refused by
       its own geometry: it names an interval, and the slab discretises
       an orbit space. This is why the registry's ``GaussLegendre1D``
       spec is ``partial(gauss_legendre_on_polar_orbit, axis="x")`` and
       the chart rule is deliberately unregistered
       (:ref:`manifold-polar-orbit-rule`).
   * - ``product_mu_phi(3, 5)``
     - ``"cylinder"``
     - :math:`S^2`
     - ✓
     - ✗
     - An odd-:math:`n_\varphi` grid, on which no reflecting
       :math:`x` or :math:`y` face is representable as an ordinate
       permutation (ERR-042, stated structurally).
   * - ``product_mu_phi(3, 6)``
     - ``"cylinder"``
     - :math:`S^2`
     - ✓
     - ✓
     - Admitted — the control row.
   * - ``folded_product(4, 8)``
     - ``"cylinder"``
     - :math:`S^2/\sigma_y`
     - ✓
     - ✓
     - ⭐ **New row, 2026-09-02 (#429 tracker 2.2b).** The shipped
       cylindrical configuration, on a FOLD of the geometry's domain:
       admitted because the descent arrow
       :math:`S^2 \to S^2/\sigma_y` exists **and** the fold group is
       covered, :math:`\sigma_y \subseteq D_{1h}\{e\}`. `[M]` both
       stages read ``False`` before that step
       (:ref:`manifold-gamma-slot`).
   * - ``folded_product(4, 8)``
     - ``"cartesian2d"``
     - :math:`S^2/\sigma_y`
     - ✗
     - ✓
     - ⭐ **New row, 2026-09-03 (#434 R3) — and the only verdict this
       table has ever had go back.** The SAME rule, one geometry over.
       The arrow exists, so stage 0 refuses on **coverage**:
       :math:`\sigma_y \not\subseteq \sigma_z\{e\}`, because a
       z-uniform plane's solution is even in :math:`\mu_z` alone. `[M]`
       admitted at both stages from 2026-09-02 to 2026-09-03 — that is
       ERR-081 — and `[M]` 2 of the 4 :math:`(\operatorname{sign}\mu_x,
       \operatorname{sign}\mu_y)` sweep quadrants of this rule are
       empty. Stage 1 stays ✓, which is the point: the OWED closure
       :math:`D_{2h}` genuinely IS realized on the fold, and reading
       that as a fold licence is what the third ledger entry ends.
   * - :math:`\sigma_z` fold of ``product(4, 8)``
     - ``"cartesian2d"``
     - :math:`S^2/\sigma_z`
     - ✓
     - ✓
     - ⭐ **New row, 2026-09-03.** The control for the row above,
       constructed rather than shipped: the fold the plane's solution
       DOES license, :math:`\sigma_z \subseteq \sigma_z\{e\}`. Without
       it the coverage leg reads as a blanket refusal of folds on this
       geometry rather than as a licence question.

`[M]` every cell above was re-measured 2026-09-01, the five
pre-existing rows were **re-measured again 2026-09-02** against a pinned
pre-change tree after stage 0 stopped being an equality — all ten
verdicts unchanged — and the whole table was **re-measured 2026-09-03**
on the live tree at #434 R3. Two of the rows are
the direct content of
``test_the_two_stages_are_independent_and_both_load_bearing`` — the
Lebedev-for-a-slab row (symmetry alone would admit it) and the
odd-:math:`n_\varphi`-for-a-cylinder row (domain alone would) — with
``test_owed_symmetry_selects_by_azimuthal_parity`` covering the parity
pair, and the three fold rows the direct content of
``TestStageZeroIsTheDescentArrowPlusTheUnspentSymmetry``. They are why
the split is not a refactor of one predicate into
two: a single "symmetry" stage is a strictly weaker gate than either of
these columns, admitting the union of both failure sets.

⚠ The two ``gauss_legendre`` rows carry no dedicated independence test
and are listed as *measurements*, not as gate content — the polar-orbit
row because it is the mirror image of the Lebedev one (a 1-D rule
offered to a 2-D geometry), and the chart-level row because the thing
it demonstrates is a **registration** decision rather than a selection
one: that rule is never presented to stage 0, because it is not in the
registry. Both reduce to the same fact, which is that stage 0 reads
*one lattice* on both sides — the geometry names the group it spends,
the rule names the group its orbit space was quotiented by, and the
stage asks for an arrow between the two orbit spaces those groups name,
plus a containment on the second group
(:eq:`quadrature-stage-zero-descent`). ⛔ This sentence read *"stage 0
compares one datum on both sides"* until 2026-09-02, when the datum
comparison became an arrow plus a containment; the containment's right
operand moved from the owed closure to the unspent symmetry at #434 R3
(2026-09-03). Neither of the two rows
it explains moved: `[M]` both are still ``✗`` at stage 0, because
``quotient_onto`` finds no arrow from :math:`S^2/O(2)_x` onto a bare
interval or onto a differently-poled axial quotient.

Why the stages do not evaluate in their own order
--------------------------------------------------

The conjunction in :eq:`quadrature-selection-criterion` is order-free —
a conjunction has no order — but the *evaluation* is not, and it splits
**one conjunct across two moments**:

* The V constraint runs **first, as an inversion**: ask each spec for
  the smallest parameters reaching :math:`d`. Then the rule is built.
  Then stages 0 and 1 interrogate its nodes.
* The V constraint runs **again, as a verification**, *after* stages 0
  and 1 — checking that the claim the built rule actually carries
  dominates :math:`(\lambda_{\text{geom}}, d)`. Then stage 3, then
  stage 4.

The first half is forced: :math:`\mathcal{E}(Q)` is a property of an
*instantiated* rule, stages 0 and 1 are questions about a rule's
*nodes*, and a rule has no nodes until its parameters are fixed — which
only the V constraint does. The order follows from what each predicate
must look at, not from a speed argument.

The second half is a *placement* choice, and it has a reason worth
stating because it looks arbitrary: :math:`\lambda_{\text{geom}}`
**encodes** :math:`\mathcal{D}_Q` — the reference and the support are
both derived from the same spent group — so a rule on the wrong space
fails the reference conjunct *and* the domain conjunct, and the domain
stage gives the better diagnosis ("your nodes live on :math:`S^2`, this
geometry discretises :math:`S^2/O(2)_x`" beats "your measure is
``uniform(S^2)``, we wanted ``legendre``"). ⭐ The domain half of that
diagnosis got strictly sharper on 2026-09-01: it used to name the chart
:math:`[-1,1]`, which is the *same* interval for all three axes and so
could not distinguish a rule about the wrong pole. Running the
verification
after stages 0 and 1 therefore reserves it for the case it *uniquely*
catches: **a rule on the right space carrying the wrong measure.** That
case has no shipped instance, which is exactly why it needs a
constructed witness and a stated reason rather than a comment.

⛔ This subsection described the V constraint as a single moment — "V
first, then instantiate, then stages 0 and 1" — until 2026-08-14,
because until then the stage genuinely was one moment: it inverted and
never verified.

The deeper reason the symmetry conjunct cannot be hoisted above the
build is that **a rule's invariance group is parameter-dependent**. The
product rule's is :math:`D_{n_\varphi h}` — ``[M]`` :math:`D_{5h}` at
``(n_mu=3, n_phi=5)`` and :math:`D_{6h}` at ``(3, 6)``, which is
precisely why the cylinder refuses the first and admits the second. No
parameter-free field on
:class:`~orpheus.numerics.quadrature.registry.QuadratureSpec` can state
that truthfully, which is why the spec deliberately carries **no**
invariance group, and why the older design that tried to had to lie.
The rule's own measure keeps its ``invariance_group`` metadata as the
single source of that tag; duplicating it on the spec was a twin source
of truth.

The domain conjunct is a weaker case of the same argument — every
shipped rule's ``support`` happens to be parameter-independent, so it
*could* have been a field — but since stage 1 forces the build anyway,
the selector reads every such fact off the one constructed object: the
support, the computed invariance group, the exactness claim, **and the
node count stage 4 sorts on**. The winning candidate's quadrature is then
carried forward rather than rebuilt. There is therefore exactly one
construction of the quadrature the selector returns, and no second,
divergence-capable one — the same single-source argument that makes the
spec carry no invariance group and no parallel node-count formula.

The cost of building a candidate before rejecting it is real and
accepted: ``[M]`` the selector had no
production consumer — ``solve_sn`` takes an explicit quadrature,
for the reasons under *Why a registry and not a hardcoded ladder*
below — so selection was not a hot path, and paying a construction to
ask an honest question is the right trade against caching a claim that
can go stale.

Geometry → angular-symmetry assignment
--------------------------------------

The selector's static geometry table
(:data:`~orpheus.numerics.quadrature.registry.GEOMETRY_ANGULAR_SYMMETRY`)
records **all three** of each geometry's angular-symmetry facts, for the
reasons set out under *The ledger* above. One row per supported
geometry; a new geometry is added here, never in the selector itself:

.. list-table::
   :header-rows: 1
   :widths: 14 10 12 10 10 44

   * - Geometry
     - :math:`K` (spent)
     - Domain :math:`S^2/K`
     - :math:`\Gamma` (unspent)
     - :math:`R` (owed)
     - Rationale
   * - ``"slab"``
     - :math:`O(2)_x`
     - :math:`S^2/O(2)_x`
     - :math:`\{e\}`
     - :math:`\sigma_x`
     - 1-D. Azimuthal rotation about the streaming axis — and every
       reflection in a plane containing it — is integrated out, leaving
       :math:`\mu = \hat\Omega\cdot\hat e_x` alone. **Nothing finite is
       left unspent:** a slab's solution is not even in :math:`\mu` for
       a general source, so no fold of its domain is licensed. Owed is
       :math:`\mu \to -\mu`, which pairs the two sweep senses;
       Gauss-Legendre nodes are symmetric (Stoer-Bulirsch §3.6), so it
       holds. ⭐ Spent and owed name the **same** axis, and so does
       the real spherical-harmonic pole — one axis, stated on every part.
   * - ``"sphere"``
     - :math:`O(2)_x`
     - :math:`S^2/O(2)_x`
     - :math:`\{e\}`
     - :math:`\sigma_x`
     - 1-D **radial** spherical SN reduces to GL on :math:`\mu_r`, the
       cosine of the angle between ordinate and radial direction
       (Lewis & Miller 1993 §4.4). The continuous problem is
       :math:`O(3)`-symmetric; the radial reduction spends the
       stabiliser of :math:`\hat r`. Here the spent part is not free —
       its fiber action reappears in the sweep as the
       angular-redistribution :math:`\alpha` term.
   * - ``"cylinder"``
     - trivial
     - :math:`S^2`
     - :math:`D_{1h}`
     - :math:`D_{2h}`
     - An axisymmetric cylinder is :math:`\phi`-independent in
       *space*, which does not reduce the *angular* domain: both
       angular degrees of freedom survive, so a rule lives on
       :math:`S^2` or on a fold of it. What the solution keeps is
       :math:`D_{1h} = \{e, \sigma_y, \sigma_z, C_2^x\}` about the
       radial axis — derived below. The shipped ``folded_product``
       spends :math:`\sigma_y`. The cylindrical SN sweep
       also requires per-:math:`\mu` polar-level structure; request it
       via ``level_structured=True``.
   * - ``"cartesian2d"``
     - trivial
     - :math:`S^2`
     - :math:`\sigma_z`
     - :math:`D_{2h}`
     - 2-D Cartesian (x-y), z-uniform: :math:`\psi` is even in
       :math:`\mu_z`, and in **nothing else** — so the
       :math:`\sigma_y` fold that is legitimate on the cylinder is not
       licensed here (ERR-081). :math:`D_{2h} \cong (\mathbb{Z}_2)^3`
       is generated by the three coordinate-plane mirrors, and its
       chambers are exactly the octants the sweep decomposes into —
       which is precisely the symmetry a reflecting :math:`x` or
       :math:`y` face needs to be representable exactly.

Deriving :math:`\Gamma` — the cylinder, in its own local frame
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The unspent column is the one that has to be *read off the transport
equation*, because it is a statement about the SOLUTION rather than
about the discretisation. The cylinder is the interesting row and its
derivation fixes the convention every other row is read in.

The 1-D radial cylindrical sweep works in a LOCAL frame that rotates
with the spatial azimuth :math:`\varphi`, and the tree's three ordinate
columns are that frame's cosines
(:attr:`Quadrature.eta
<orpheus.numerics.quadrature.directional.Quadrature.eta>`,
:attr:`~orpheus.numerics.quadrature.directional.Quadrature.xi` and
:attr:`~orpheus.numerics.quadrature.directional.Quadrature.mu_z` —
columns 0, 1, 2 of ``measure.nodes``):

.. math::

   \eta = \Omega\cdot\hat r, \qquad
   \xi  = \Omega\cdot\hat\varphi, \qquad
   \mu  = \Omega\cdot\hat z ,

so :math:`\xi` is the **azimuthal** cosine and :math:`\mu` the **axial**
one. The governing equation is
:eq:`transport-cylindrical` on
:doc:`/theory/methods/sn/index`:

.. math::

   \frac{\eta}{r}\frac{\partial (r\psi)}{\partial r}
   - \frac{1}{r}\frac{\partial (\xi\psi)}{\partial\varphi}
   + \Sigt{} \psi = \frac{Q}{W} .

Two evenness statements follow, and together they generate
:math:`D_{1h}`.

* **Even under** :math:`\sigma_y` (:math:`\xi \to -\xi`). An
  axisymmetric configuration is invariant under :math:`\varphi \to
  -\varphi`, which reverses the sense of :math:`\hat\varphi` and so
  pairs :math:`+\xi` with :math:`-\xi`; the scattering kernel depends
  on :math:`\Omega\cdot\Omega'` and is invariant under any joint
  orthogonal map. This is the reflection ``folded_product`` folds by,
  and its own factory docstring names it the same way.
* **Even under** :math:`\sigma_z` (:math:`\mu \to -\mu`). The geometry
  is z-uniform, so :math:`\partial_z` is absent from the equation
  entirely and :math:`\mu` enters only through
  :math:`\lvert\eta\rvert = \sqrt{1-\mu^2}` — an even function.

:math:`\langle \sigma_y, \sigma_z\rangle` is a Klein four-group, and
`[M]` 2026-09-03 ``Realization.dnh(1)`` has exactly the
four elements :math:`\{e,\ \sigma_y,\ \sigma_z,\ C_2^x\}` — the
:math:`D_{1h}` the table records, about the radial axis.

.. warning::

   ⚠ **Do not read** :math:`\sigma_z` **as the azimuthal fold.**
   :math:`\sigma_z` negates column 2, the AXIAL cosine :math:`\mu`;
   :math:`\sigma_y` negates column 1, the azimuthal :math:`\xi`. The
   :math:`\sqrt{1-\cdot^2}` argument belongs to :math:`\mu` and not to
   :math:`\xi`, which appears **linearly and explicitly** in the
   redistribution term :math:`-(1/r)\,\partial(\xi\psi)/\partial\varphi`.
   Getting this backwards would build a :math:`\sigma_z`-declared rule
   that folds column 1 — and stage 0 reads the DECLARED
   ``support.by``, not the nodes, so the mismatch would be admitted
   silently and the wrong half of the sphere thrown away. The same
   mislabel misdirects the r-z cylinder work, whose whole content is
   dropping exactly the z-uniformity generator.

The ``cartesian2d`` row is the same derivation with one clause removed:
z-uniformity survives, axisymmetry does not, so :math:`\Gamma =
\langle\sigma_z\rangle` alone. That single-clause difference is ERR-081
in one line.

.. note::

   ⛔ **The two 1-D rows read** :math:`SO(2)` **/ domain**
   :math:`[-1,1]` **until 2026-09-01, and** :math:`SO(2)_x` **until
   2026-09-02.** Both halves changed at tracker 2.4 and for one reason.
   The spent group names its axis, because a group realized on a
   coordinate axis carries that axis as data
   (:ref:`manifold-so2-axis-is-a-parameter`); at #432 it became the
   axis's full **stabiliser** :math:`O(2)_x`, user-ruled, because with
   :math:`O(2)_x` spent, the recorded :math:`\sigma_x` is exactly what
   the reduction leaves owed — under :math:`SO(2)_x` it would be half of
   a Klein four-group — and
   because the orbit space is named by its stabiliser either way
   (:ref:`manifold-orbit-space-stabiliser`). A slab IS symmetric under
   :math:`y \to -y`. ⛔ This paragraph argued the point as *"the recorded
   residual is exactly* :math:`G/G^0`\ *"* until 2026-09-03. The ruling
   is unchanged and the reason is: `[M]` :math:`O(2)_x` is DISCONNECTED,
   so the two recorded entries were never a group and its component
   quotient, and #434 R3 retired that framing along with the two-entry
   ledger (see the symbols block under *The ledger* above). `[M]` stage 0 is unchanged on **24 of 24**
   (geometry × rule) rows — a statement about *this* change, and one a
   later step deliberately did not preserve: #429 tracker 2.2b
   (2026-09-02) replaced the equality with a lattice relation and `[M]`
   moved 2 of 20 (constructor × geometry) pairs — one of which #434 R3
   moved back the next day, when the fold licence stopped being read off
   the owed closure (:ref:`manifold-gamma-slot`). And the domain is now
   the **orbit space** rather than its chart, because
   :attr:`AngularSymmetry.support
   <orpheus.numerics.quadrature.registry.AngularSymmetry.support>`
   derives it as ``SPHERE.quotient(spent)`` instead of returning a
   hand-written ``COSINE_INTERVAL``. `[M]` the two are not
   interchangeable: all three :math:`S^2/O(2)_a` realize onto the
   **same** interval, so taking the realization is exactly the step that
   throws the axis away — and it is the step that let a slab angular
   rule and a spatial rule on :math:`[-1,1]` be the same value.

.. admonition:: What this table looked like before 2026-08-02, and why
                it could not work
   :class: warning

   The table held a single group per geometry, and it recorded the
   **spent** half: ``slab``, ``sphere`` and ``cylinder`` all read
   :math:`SO(2)`. That is a true statement about the *geometry* and a
   useless one for *selecting a quadrature*, because **no finite point
   set on** :math:`S^2` **is** :math:`SO(2)`-**closed**. The gate
   :math:`G_{\text{geom}} \subseteq G_Q` was therefore unsatisfiable
   by any discrete azimuthal rule, and could only ever pass on a false
   declaration — which is exactly what it did: ``product_mu_phi``
   advertised :math:`SO(2)`, and that single falsehood was the only
   reason the gate admitted the product rule for a cylinder.

   ``cartesian2d`` read :math:`O_h`, an over-claim by a factor of 6:
   :math:`O_h` demands the :math:`x \leftrightarrow z` exchange and
   the diagonal mirrors, which are symmetries of a *cube* and never of
   a z-uniform problem. It rejected the even-:math:`n_\phi` product
   rule, which genuinely does carry every symmetry that geometry
   needs.

   The two errors were compensating, which is why the selector looked
   healthy: the rule-side field was doing double duty as a *domain*
   tag and a *symmetry* tag, so a wrong domain answer and a wrong
   symmetry answer cancelled. Splitting spent from owed, and computing
   :math:`\operatorname{Sym}(Q)` from the nodes instead of reading a
   declaration, makes the gate both satisfiable and discriminating.

Worked examples
---------------

The four canonical happy-path selections (the record of what the retired
selector returned; each rule is now named by its
:class:`~orpheus.numerics.quadrature.directional.Quadrature` factory):

* ``select_quadrature("slab", target_degree=15)``: the three
  :math:`S^2` rules failed the domain leg (the retired stage 0), `[M]` verbatim (re-measured
  2026-09-03) —
  ``domain mismatch: geometry 'slab' discretises S^2/O2_x, but the
  rule's nodes live on S^2, and S^2/O2_x has no descent arrow onto it``
  — leaving GL1D (n_ordinates=8 → degree 15, 8
  nodes), whose own measure `[M]` declared ``support=S^2/O2_x``.
  ⭐ The message named **one** clause, the one that actually bit; the
  same rejection for a cylinder was the OTHER clause and said so:
  `[M]` ``…the rule's nodes live on S^2/O2_x, a fold by O2_x, which is
  not a symmetry the solution has in this geometry's frame (unspent
  D_1h, spent Trivial)`` — the arrow :math:`S^2 \to S^2/O(2)_x` existed
  there and it was the coverage test that refused, because
  :math:`SO(2)_x \not\subseteq \{0\}` on the identity components.
  ⛔ Until #434 R3 (2026-09-03) the message was a **disjunction** —
  *"no descent arrow onto it, or a fold by a group outside the owed
  sigma_x"* — naming both causes on every refusal, and `[M]` on the
  28-row grid it named a SATISFIED fact 17 times out of 17.

* ``select_quadrature("sphere", target_degree=15)``: the same path as
  slab — an identical ledger row after the 1-D radial reduction.

* ``select_quadrature("cylinder", target_degree=5,
  level_structured=True)``: ``ProductQuadrature`` with
  ``n_mu=3, n_phi=6``. GL1D was rejected on *domain* (a
  :math:`\mu`-marginal could not carry two angular degrees of freedom),
  which was a stronger and earlier objection than "no level structure".

* ``select_quadrature("cylinder", target_degree=4,
  level_structured=True)``: the inversion asks for ``n_phi=5``, and an
  **odd** azimuthal count is not :math:`D_{2h}`-invariant —
  :math:`\sigma_x` sends :math:`\phi \to 180^\circ - \phi`, mapping the
  :math:`0^\circ` node onto :math:`180^\circ`, which is not a node of
  a 5-fold grid. The selector refused it and fell back to
  ``LevelSymmetricSN``. This was ERR-042 expressed structurally rather
  than as a hand-written guard, and it was the decisive behavioural
  difference from the old table.

* ``select_quadrature("cartesian2d", target_degree=5)``: Lebedev,
  LS_N and the even-:math:`n_\phi` product rule all satisfied
  :math:`D_{2h}`; Lebedev won on cost (14 nodes vs 48 and 18). Only
  GL1D was rejected, on domain. The log showed the cost losers as
  *valid candidates that lost*, not rejections — their names were
  absent from ``log.rejected``.

One rule list (ruling 32, 2026-10-19)
-------------------------------------

The registry holds the rule list :class:`~orpheus.numerics.quadrature.directional.Quadrature`
already has, not a second one. Each :class:`~orpheus.numerics.quadrature.registry.QuadratureSpec`'s
``factory`` is the classmethod (``Quadrature.gauss_legendre``, ``.lebedev``,
``.level_symmetric``, ``.product``), ``QuadratureSpec.build`` returns the
:class:`~orpheus.numerics.quadrature.directional.Quadrature` (its level
structure rides with it; the old ``build`` unpacked ``(measure, LevelStructure)``
to a bare measure and dropped the structure); the selector, which returned
``(Quadrature, SelectionLog)``, retired on 2026-11-20. A consumer reads
``quadrature`` itself where it asks the domain, symmetry and exactness
questions (the rule is the measure). The Gauss-Legendre
parameter is spelled ``n_ordinates`` in the spec, as in the classmethod
(it was ``n``).

``[M]`` 2026-10-19, ``tests/gates/numerics/test_registry_rule_list.py``: for each of the four
entries over every parameter set the degree inversion returns for targets
0 to 21 (plus the buildable orders it never picks), the classmethod's
value equals the measure the module rule function it wraps builds,
bit for bit (``np.array_equal`` on nodes and weights; ``==`` on support,
invariance group and exactness claim), and the inversion is the cheapest
set that meets the target (the built rule's ``degree_of_exactness`` is at
least the target and the next smaller set's is below it). The same file
pins that each ``factory`` IS the classmethod. A one-ulp weight change, a
wrong polar axis, an inversion that under-promises and one that
over-promises each turn it red (in-process mutations, 2026-10-19).

⛔ ``Quadrature.folded_product`` is **not** registered. The brief was to
derive its degree inversion from the built rule, and `[M]` the built rule
carries no degree: for every ``(n_mu, n_phi)`` in
``{1,2,3,4,8} x {2,4,6,8,16}``, ``Quadrature.folded_product(n_mu,
n_phi).exactness`` is ``None``, because ``DiscreteMeasure.quotient``
drops the claim when the quotient's reference measure (Lebesgue on
``S^2/sigma_y``) has no ``ReferenceMeasure`` realization. A registered spec
would carry no exactness claim for its inverter to invert (the retired selector refused it for that reason, "the rule carries no exactness claim", on every
geometry), and typing the parent product's degree onto it would be a table
that asserts nothing about the built rule. The prerequisite is that
reference measure; the guard
``TestTheFoldIsNotRegistered::test_the_fold_is_not_registered_so_no_entry_reaches_it``
is the pin that stays until then.

Explainability log
------------------

The selector returned a ``SelectionLog`` with every rejected candidate under
the stage that disqualified it (``domain mismatch``, ``symmetry mismatch``),
and raised a ``QuadratureSelectionError`` carrying that log when no rule fit.
Both retired with the selector on 2026-11-20. The stage-0 reason survives
as the string :meth:`AngularSymmetry.domain_refusal
<orpheus.numerics.quadrature.registry.AngularSymmetry.domain_refusal>`
returns (``None`` when the rule is admitted), for example, for the Gauss-Legendre
rule on the cartesian2d geometry:

.. code-block:: text

   the rule's nodes live on S^2/O2_x, a fold by O2_x, which is not a
   symmetry the solution has in this geometry's frame (unspent sigma_z,
   spent Trivial)

A refusal names its *clause*, and the clause is the diagnosis: a missing
descent arrow says the rule is the wrong shape of object for this geometry;
a fold outside the unspent group says it is the right shape but a symmetry
the solution does not have.

Why a registry and not a hardcoded ladder
------------------------------------------

``solve_sn`` keeps explicit quadrature-passing as the canonical API:
explicit is better than implicit, and a quadrature is a load-bearing
modelling choice the user must own. The registry is **opt-in
convenience** — a default for prototyping and a documentation
artifact. What the registry carries per rule is the structural-flag
*values* in the four
:class:`~orpheus.numerics.quadrature.registry.QuadratureSpec` entries,
each annotated by a one-line comment at its assignment site; the prose
explaining what the flags *mean* is the ``Attributes`` section of the
single ``QuadratureSpec`` class docstring, and stage 3 above.

⛔ This paragraph said that each ``QuadratureSpec`` docstring narrates
the trade-off in the rule's design space, until 2026-08-14. It promised
a mechanism that cannot exist. ``QuadratureSpec`` is a dataclass, so
its four *instances* share one class docstring: ``[M]``
``spec.__doc__ is type(spec).__doc__`` is ``True`` for all four, and no
instance carries a ``__doc__`` of its own. Nor does anything in
:mod:`orpheus.numerics.quadrature.registry` become a Sphinx table row,
because the module is deliberately not ``automodule``-rendered — it
carries ``.. math:: :label:`` docstrings that would collide with this
page's labels. **This page is the rendered narration**, which is why a
drift like this has to be caught by reading, never by a build.

The promise was minted twice: the module's own docstring stated it more
concretely still, as "every entry's docstring becomes a Sphinx table
row". That duplication is itself the tell — a claim about a *rendering*
mechanism had never been checked against the rendering, and the module
asserting it is the one that is not rendered.

Domain-specific quadrature: the Quadrature class
================================================

The SN solver consumes angular quadratures through ~50
attribute-access sites (``quad.mu_x``, ``quad.weights``,
``quad.ordinate_permutation(motion)``, ``frame_faces.angular_frame(quad, L)``, …)
in sweeps, operators, mesh constructors, and solvers.
Re-routing every site through
:meth:`DiscreteMeasure.integrate` would impose a per-site method-call
overhead on hot inner loops where the attribute access
costs nothing, and would needlessly couple the entire SN module to
the measure API.

The design (see ``.claude/plans/sn_reshape.md``) preserves both
worlds by layering the SN-side derived data over the mathematical
rule:

* The publication-grade quadrature *rules* live in
  :mod:`orpheus.numerics.quadrature` as free functions returning
  :class:`DiscreteMeasure` instances tagged with ``invariance_group``
  and ``exactness`` — the latter a whole
  :class:`~orpheus.numerics.exactness.ExactnessClaim` (a reference
  measure *and* a degree against it), of which ``degree_of_exactness``
  is a derived view:

  - :func:`~orpheus.numerics.quadrature.gauss_legendre_on_mu` —
    the **chart-level** 1-D rule on :math:`\mu \in [-1, 1]`,
    :math:`\sigma_x`-invariant, exact to algebraic degree
    :math:`2n - 1` against ``legendre``. It names **no** orbit space,
    on purpose: it is simultaneously the raw material of the slab's
    rule (:math:`\mu` about :math:`x`) and the polar factor of every
    product rule (:math:`\mu` about :math:`z`), so a factor declaring
    one axis inside a product about the other would be a false claim.
  - :func:`~orpheus.numerics.quadrature.gauss_legendre_on_polar_orbit`
    — the same atoms READ on :math:`S^2/O(2)_a` for a named axis, via
    :meth:`~orpheus.numerics.measure.DiscreteMeasure.on_orbit_space`
    (:ref:`measure-on-orbit-space`). This is what the SN slab solver
    consumes through :meth:`Quadrature.gauss_legendre
    <orpheus.numerics.quadrature.directional.Quadrature.gauss_legendre>`
    and what the registry builds, as
    ``partial(gauss_legendre_on_polar_orbit, axis="x")``. `[M]` its
    nodes and weights are bit-identical to the chart rule's; its
    ``support`` is ``S^2/O2_x``, its ``space`` ``L2[S^2/O2_x]``, and
    its ``invariance_group`` is re-stamped ``Mirror(axis)`` for the
    named axis.
  - :func:`~orpheus.numerics.quadrature.lebedev_sphere` —
    Lebedev rule on :math:`S^2`, :math:`O_h`-invariant, exact to
    spherical-harmonic degree ``order`` against ``uniform(S^2)``.
  - :func:`~orpheus.numerics.quadrature.level_symmetric_sn` —
    Carlson-Lathrop level-symmetric :math:`S_N` rule on
    :math:`S^2`, :math:`O_h`-invariant, against ``uniform(S^2)``;
    its degree is build-measured, with no formula in :math:`N`.

  - :func:`~orpheus.numerics.quadrature.periodic_trapezoid` — the
    :math:`n`-point rule on the circle :math:`S^1`, exact for
    *trigonometric* polynomials of degree :math:`n - 1`. The
    azimuthal factor of the product rule below.
  - :func:`~orpheus.numerics.quadrature.product_mu_phi` — the
    polar-times-azimuthal product rule used by the cylindrical SN
    sweep.

  .. note::

     ⛔ The Gauss-Legendre entry read ":math:`SO(2)`-invariant" until
     2026-08-14 — the last surviving copy on this page of the claim
     retired on 2026-08-02, that a finite point set can be closed under
     a continuous group. ``[M]``
     ``gauss_legendre_on_mu(8).invariance_group`` is :math:`\sigma_x`,
     the mirror through the plane normal to :math:`x`, which is what
     :math:`\mu \to -\mu` becomes once the polar marginal is embedded
     as :math:`(\mu, 0, 0)`. And the bare integer
     ``degree_of_exactness`` was the whole exactness tag until the
     reference joined it; reading it alone is reading half a claim,
     which is precisely the state that let a Gauss-Legendre and a
     Gauss-Chebyshev degree look interchangeable.

  The circle rule is worth reading closely even though it is
  one-dimensional, because it is where two of this page's
  distinctions become concrete rather than notional.

  **A rule on a domain is one object, and the domain decides the
  claim.** Its nodes coincide numerically with
  the test-side ``equispaced``'s on
  :math:`[0, 2\pi]` — and the two claims are incomparable: degree
  :math:`n - 1` against the Fourier basis on :math:`S^1` versus
  degree :math:`1` against polynomials on an interval. Composing a
  polar rule with an azimuthal one by taking :math:`\min` of those
  two bare integers gives **1**, where the sphere product rule's
  true degree is :math:`\min(2n_\mu - 1,\, n_\varphi - 1)`. That is
  the whole argument for
  :class:`~orpheus.numerics.exactness.ExactnessClaim`.

  **A parameter no gate can see still decides something.** The
  rule's ``shift`` — the rotation of the node lattice, in units of
  one step — provably cannot change the degree (it enters the
  aliasing sum only as a phase on an already-vanishing factor). What
  it decides instead is whether a node sits *on* a mirror axis, and
  hence whether the singular set :math:`\Sigma = \{\xi = 0\}` of a
  fold through that mirror is empty. Exactly two shifts in
  :math:`[0, 1)` leave the node set mirror-symmetric at all —
  :math:`0` and :math:`\tfrac{1}{2}` — so the pair is a
  classification rather than a choice of convention, and the shift
  is a parameter of the rule rather than a boolean flag on it.
  Because the nodes are generated as roots of unity by
  :func:`~orpheus.geometry.roots_of_unity.roots_of_unity`,
  :math:`\Sigma` is decided by ``sin == 0.0`` — an equality, not a
  tolerance whose ``eps`` would otherwise set a fold's
  well-posedness condition.

.. admonition:: The generation principle, per family (#325)
   :class: note

   **A node set defined by a symmetry group is generated by the group
   action — sign flips, coordinate swaps, index arithmetic, all exact
   on floats — never by evaluating a parameterization of it.**
   Evaluating trig at symmetric angles destroys the symmetry to
   rounding, and no downstream tolerance recovers it.  Where each
   shipped family stands:

   * ``lebedev`` — fully algebraic (:math:`O_h` orbits of
     :math:`\pm(a,b,c)` permutations): mirrors and tangential zeros
     exact by construction.
   * ``periodic_trapezoid`` / ``product`` / ``folded_product`` — the
     azimuthal nodes are roots of unity (octant fold +
     integer-arithmetic fixed points); the symmetry CHECKER's own
     :math:`C_n` operators consume the same generator, so one
     trigonometric spelling exists in the whole chain.
   * MoC azimuthal — the same roots-of-unity call at
     :math:`(2k+1)/(4n)` of a turn; the mirror is the index map
     :math:`k \mapsto n-1-k`.
   * ``level_symmetric`` — a HYBRID by nature: the eight-octant sign
     replication is exact group action (a level's :math:`\eta` values
     are bit-copied), while the orbit representative is
     float-*solved* — since #337 from the :math:`\int\mu_z^N` moment
     condition (before it, from a formula).  The exactness that
     matters (48/48 :math:`O_h` operators land bit-exactly) comes
     from reading every cosine out of the ONE level array, so the
     symmetry is an integer permutation regardless of how the
     representative was produced.

* The single :class:`~orpheus.numerics.quadrature.Quadrature` class
  IS a :class:`DiscreteMeasure` (a subclass that holds no field of its own)
  and exposes named classmethod
  factories — :meth:`Quadrature.gauss_legendre(n)
  <orpheus.numerics.quadrature.Quadrature.gauss_legendre>`,
  :meth:`Quadrature.lebedev(order)
  <orpheus.numerics.quadrature.Quadrature.lebedev>`,
  :meth:`Quadrature.level_symmetric(sn_order)
  <orpheus.numerics.quadrature.Quadrature.level_symmetric>`,
  :meth:`Quadrature.product(n_mu, n_phi)
  <orpheus.numerics.quadrature.Quadrature.product>` — each returning
  the ``Quadrature`` whose points and weights are the canonical measure produced by the rule
  function above, plus the SN-side derived data (octant partition,
  level structure) derived from those points and cached.  Reflection partners are
  no longer precomputed: the ``reflection_index`` table was retired
  (§7d.3), and a motion's ordinate permutation is derived on demand
  by :meth:`Quadrature.ordinate_permutation
  <orpheus.numerics.quadrature.Quadrature.ordinate_permutation>` —
  a certified match (bijection, equal weights, no bare
  nearest-neighbour) returning a typed permutation.  The legacy
  ``mu_x`` / ``mu_y`` / ``mu_z`` / ``weights`` / ``N`` surface
  survives as ``@property`` views over the rule's own
  ``nodes`` / ``weights``, so the ~50 consumer sites
  saw no API change.

.. note::

   **Superseded architecture (R-1 Phase A detour-C).** The original
   Issue-4 design shipped a *bridge pattern*: four SN-side adapter
   classes at ``orpheus.sn.quadrature`` (``GaussLegendre1D`` /
   ``LebedevSphere`` / ``LevelSymmetricSN`` / ``ProductQuadrature``)
   plus an ``AngularQuadrature`` Protocol, each caching denormalised
   ``mu_x`` / ``mu_y`` / ``mu_z`` / ``weights`` *fields* over the
   measure. R-1 Phase A detour-C retired all four classes and the
   Protocol, collapsing them into the named classmethod factories on
   the single :class:`Quadrature` class. The Pattern-7 hazard of the
   old design (four parallel adapter classes each with their own
   denormalised storage) is closed by construction: there is now
   exactly one producer of the ordinate data — the rule's points and weights — and
   the named accessors are derived views with no separate storage.

The named accessors keep the same :math:`O(1)` cost as the old
cached fields. Until unit N12 of wave 1 of the ontology chart the
:class:`DiscreteMeasure` was held inside the rule and exposed as
``quad``; the rule is the measure now, so the measure's own verbs are the
rule's and ``quad`` is not spelled. A caller that wants the
structurally-richer object — composability via
:meth:`~DiscreteMeasure.__mul__` /
:meth:`~DiscreteMeasure.pushforward` /
:meth:`~DiscreteMeasure.restrict`, plus the ``invariance_group``
that the quadrature registry's
:class:`~orpheus.numerics.quadrature.registry.AngularSymmetry` legs
(Issue 5; see "Quadrature selection algorithm" above) consumed for
automated rule selection, before the selector retired on 2026-11-20.

.. _discrete-measures-quadrature-axis:

``Axis.of_quadrature(quad, label)`` — the rule as a space factor
----------------------------------------------------------------

Beside the ordinate accessors sits one mint, added at campaign-1 phase
CS5 (2026-08-29) as a method of the rule; since the numerics untangling
(package M4b, ruling 11) it is a classmethod of the axis:
:meth:`Axis.of_quadrature(quad, label)
<orpheus.numerics.axis.Axis.of_quadrature>` returns the
angular :class:`~orpheus.numerics.axis.Axis` whose ONE stored object is
**this rule** (``axis.formed is quad``): its points are the index set (with
the support and the fibration the rule declares) and its weights are the form
(ruling 71 keeps the directions and the support as content).

Three properties of the mint are decisions rather than details, and
each one is load-bearing:

#. **A quadrature IS a discrete measure.** ``Quadrature`` is a frozen
   subclass of :class:`~orpheus.numerics.measure.DiscreteMeasure` and holds no
   field of its own (``dataclasses.fields`` reads the measure's four: the index set, the form and the
   two claims); what it adds is vocabulary of directions (cosines, octants, ordinate permutations) and
   the level structure its points declare (:ref:`discrete-measures-levels-derived`). Until unit N12 of wave 1 of the
   ontology chart it HELD a measure and the axis recorded the rule beside the measure, because the measure was the rule
   *minus its side-channels*; the refutation of that shape, and of the alternatives, is at
   :ref:`spaces-generator-why-quadrature`.
#. **Its content is the rule's, and there is no other.**
   ``Axis.of_quadrature(q)`` and :meth:`Axis.of_measure(q,
   "angular") <orpheus.numerics.axis.Axis.of_measure>` mint one axis,
   because both store the same object. The constructor's
   ``__post_init__`` holds every invariant: the all-ones collapse, the :math:`-0.0` normalization and the
   read-only weights and atoms.
#. ``kind`` **is not a parameter.** A quadrature's components are point
   values on the sphere, so its index set is nodal and an axis claiming another
   kind beside its stored object cannot be spelled.

The consumer-facing consequence is that a caller holding an
axis-composed space does not need the rule handed to it separately:
``axis.formed`` is the rule, and ``mu_x`` / ``eta`` / ``mu_z`` /
``level_indices`` and the rest of the ordinate surface are read from it; an axis that stores
anything else is refused through :func:`~orpheus.numerics.axis.quadrature_refusal`.
⚠ The rule's own ``nodes`` array is writeable, whereas the axis's ``nodes`` is a
read-only copy and its form's weights are read-only: write into neither, and read
``axis.nodes`` and ``axis.form.weights`` for the atoms and the factor measure of record
(:ref:`spaces-axis-origin`).

.. _discrete-measures-levels-derived:

The level structure is derived from the points and the declared polar invariant
-------------------------------------------------------------------------------

A rule that has polar levels (the level-symmetric rules, the products) answers ``level_indices`` and
the three other names a curvilinear consumer needs from a
:class:`~orpheus.numerics.quadrature.rules_sphere.LevelStructure`. The structure is not stored on the rule: ``Quadrature.levels`` is
``LevelStructure.derive(nodes, fibration)``, cached, and ``level_structure`` (its old name) and
``folded_by`` (the group of the ``Quotient`` support, ``Points.fold``) are read-only views of derived data.

**The derivation.** Write :math:`\mu_{z,i}` for the :math:`z`-cosine of ordinate :math:`i` and
:math:`v_i = \mu_{z,i}` for the invariant ``SIGNED_MU_Z`` and :math:`v_i = |\mu_{z,i}|` for ``ABS_MU_Z``
(the ``PolarInvariant`` the rule's ``Points`` declares as ``fibration``). The levels are the
distinct values of :math:`v` under exact float equality, with no tolerance, so
``level_mu`` holds those values and level :math:`p` holds the ordinates whose :math:`v` equals ``level_mu[p]``.
``hemisphere`` is :math:`\operatorname{sign}\mu_{z,i}` and ``azimuth`` is
:math:`\varphi_i = \operatorname{atan2}(\mu_{y,i}, \mu_{x,i}) \bmod 2\pi`; the order of the ordinates inside a level is the order
``LevelStructure.from_level_membership`` gives. A tolerance would merge two levels that differ by less than it, which is a
different rule (a gate mutation, below), and exact equality is safe because the producers copy a level's value bitwise to its
level-mates (the eight-octant sign replication is exact group action).

`[M]` ``tests/gates/numerics/w1/test_levels_are_derived.py`` (spec 7.12-c G18), over the 61 rules of
``tests/gates/cross_method/w1/_axis_form_population._rules`` (8 Gauss-Legendre, 15 Lebedev, 8 level-symmetric and the 30 products of
four polar orders against six azimuthal): 38 of 61 carry a level structure (30 with ``SIGNED_MU_Z`` and 8 with ``ABS_MU_Z``)
and 23 carry none (the 8 Gauss-Legendre and the 15 Lebedev rules). The derived ``n_levels``, ``level_indices``, ``hemisphere``
and ``level_mu`` equal the structure the rules stored before the unit on 38 of 38 (``azimuth`` within 1e-15: the derivation differs
from the producers' staggered value by at most 5.6e-17 on three folded rules, a difference of the derivation and not of a host;
no production code reads it beyond the equality table and its carry in ``LevelStructure.quotient``).

**What is not a function of the nodes: the fibration.** The 15 Lebedev rules derive a level structure under BOTH invariants
(`[M]` ``scratch/ontology/w1/open/794/m4_p1_levels_fold.py``, the probe of the unit), so "this rule carries levels" is a
declaration about the pair (nodes, invariant) and not a predicate of the nodes. The declaration is the value of ``fibration`` in
``{None, SIGNED_MU_Z, ABS_MU_Z}`` (23, 30 and 8 of the 61 rules, read in the pass that wrote this section). On the ``Sphere`` support (47 rules) the three
values occur 15, 24 and 8 times, so it is not a function of the support; on each ``Quotient`` support (14 rules) it is constant (``SIGNED_MU_Z`` on the six rules
on ``Mirror(y)``, ``None`` on the eight on ``O2(x)``). It is therefore an identity part, present only where declared
(:ref:`spaces-axis-identity`); no two of the 61 rules agree on nodes and support, so it separates none of them, and it moves the digests of
210 of the 610 axes of the digest record (:ref:`spaces-axis-digest-record`). `[HYPOTHESIS]` The declared value may be the largest invariant
under which the node set has the structure the angular closure needs, which would make the part derived; unmeasured.

.. _discrete-measures-levels-host:

**The level values of the level-symmetric rule depend on the host.** `[M]` ruling Q34 of unit N12: on one host the derived ``level_mu`` of the
eight level-symmetric orders :math:`S_2` to :math:`S_{16}` equals the builder's bitwise, and on the host that took the record (macOS arm64) it
equals the record; on x86-64 Linux it differs from the record by 0, 2, 40, 92, 1561, 3378, 17418 and 11589 units in the last place for
:math:`S_2, S_4, S_6, S_8, S_{10}, S_{12}, S_{14}, S_{16}`. The derivation is not the cause: on x86-64 Linux 8 of 8 orders have the recorded level count and
membership partition, level-mates are bitwise copies, and ``level_mu`` equals the builder's bitwise. The builder is the cause:
``_moment_matched_mu1_sq`` solves one ill-conditioned root-find for the representative level value, and platform libraries round it differently (#550). The gate is therefore
posed in three arms, each with its own assertion and its own in-process red (``test_each_arm_has_its_red``):

#. the STRUCTURE against the record (level count, membership partition, hemisphere signs, the order inside a level), on every host, exact, reading no float;
#. the derived ``level_mu`` against the builder's, bitwise, on the host that runs it (the claim "derived, never stored", which is host independent);
#. the VALUES against the record (``level_mu`` bitwise, ``azimuth`` within 1e-15) only on the host the record's ``host`` key names, and skipped elsewhere with the key named.

No tolerance is placed on ``level_mu``: a tolerance wide enough for 17418 ulp would admit a different rule. The first version of the gate held the derived
values to the laptop record within 1e-15 on every host, on the sentence that no host difference reaches 1e-15; the x86-64 run refuted it (``vv-principles``
anti-pattern: never pin the bits of a platform library's float output). Mutations of the gate: ``fibration`` left out of the identity (two rules that differ only in
it become equal while their levels differ), and a derivation that groups with a tolerance (red on a rule whose levels differ by less than it).

The bit-identical contract
--------------------------

The consolidation preserved the exact node/weight arrays the four
legacy adapter classes produced, pinned by two test layers:

* **Bit-identical foundation tests** at
  ``tests/gates/numerics/test_rules_1d.py`` /
  ``tests/gates/numerics/test_rules_product.py`` /
  ``tests/gates/numerics/test_rules_sphere.py`` use
  :func:`numpy.array_equal` (not :func:`numpy.allclose`) to verify
  that each rule function's nodes/weights are exact-bit equal to the
  legacy reference output.
* **Regression snapshots** rerun every SN configuration end-to-end
  through the sweep / operator / power-iteration pipeline and assert
  match against the frozen baselines at the iterative solver's
  convergence floor (``rtol=1e-12``, ``atol=1e-13``).

Both layers are required: the bit-identical match at the rule level
guarantees no node-order or floating-point drift entered the
discretisation pipeline; the snapshot match guarantees that the
pipeline's downstream consumers (sweeps, operators, solvers) still
produce the same answer they always did.

A third layer sits in front of both for every rule with a Gauss–Legendre
factor: the Gauss rules are correctly rounded, and the producer fingerprint
``tests/gates/numerics/test_gauss_rule_fingerprint.py`` pins their bytes, so
a change in the rule reds that one gate by name before the snapshot layer
reports it as a flux change (:ref:`gauss-rules-correctly-rounded`).

Forward references
==================

This page is consumed progressively. The current stub installs the
labels and the composition algebra; the following pieces will land
in subsequent issues of the SN reshape campaign:

- **Wave 2 (MoC migration)** will consume
  :class:`~orpheus.numerics.measure.BundleMeasure` for ray-bundle
  quadratures whose fibers (the parallel rays through the geometry)
  vary with the base direction. The bundle abstraction is shipped
  in Phase 0 because retrofitting it later would force a rewrite
  of MoC's quadrature handling.

Issue 5's quadrature registry landed and is documented, with the selector
it once carried (retired on 2026-11-20), in the "Quadrature selection
algorithm" section above (:eq:`quadrature-selection-criterion`).

The narrative in :ref:`theory-reference-solvers` and
:ref:`theory-discrete-ordinates` will progressively replace any
quadrature-specific wording with cross-references to
:eq:`discrete-measure-integrate` and the composition algebra
above.


References
==========

* Stoer, J. and Bulirsch, R. (2002). *Introduction to Numerical
  Analysis*, 3rd ed. Springer. §3.6 (Gauss quadrature);
  Theorem 3.6.20 (polynomial exactness).
* Golub, G.H. and Welsch, J.H. (1969). "Calculation of Gauss quadrature
  rules." *Mathematics of Computation* **23**, no. 106, 221-230. The
  eigenvalue characterisation of the Gauss rule.
* Gautschi, W. (2004). *Orthogonal Polynomials: Computation and
  Approximation*. Oxford University Press. §1.3 (the recurrence coefficients
  of the classical families), Eq. 1.3.13 (the orthonormal recurrence),
  Theorem 1.46 (the Christoffel numbers as the Gauss weights).
* Ziv, A. (1991). "Fast evaluation of elementary mathematical functions with
  correctly rounded last bit." *ACM Transactions on Mathematical Software*
  **17**, no. 3, 410-423. The two-precision strategy for correct rounding.
* Szegő, G. (1975). *Orthogonal Polynomials*, 4th ed. AMS Colloquium
  Publications 23. Eqs. 15.3.1, 15.3.5, 15.3.6 (the Christoffel closed
  forms the correct-rounding gate's reference uses).
* NIST Digital Library of Mathematical Functions, §18.9 (the three-term
  recurrences of the classical orthogonal polynomials).
* Trefethen, L.N. (2008). "Is Gauss quadrature better than
  Clenshaw-Curtis?" *SIAM Review* **50**, 67-87. The measure-theoretic
  perspective on spectral integration rules.
* Bourbaki, N. (1969). *Éléments de mathématique. Intégration*,
  Chapter VI §3 (disintegration of measures).
* Hamermesh, M. (1962). *Group Theory and Its Application to Physical
  Problems*. Addison-Wesley. §2.5 (finite point groups), §9.4
  (octahedral and icosahedral groups).
* Stiefel, E. and Fässler, A. (1979). *Group Theoretical Methods and
  Their Applications*. Birkhäuser. Chapters 4-5 (crystallographic
  point groups, invariant theory of finite groups).
* Lebedev, V.I. (1976). "Quadratures on a sphere." *USSR Computational
  Mathematics and Mathematical Physics* **16**, no. 2, 10-24. The
  octahedral-invariant construction validated by
  :meth:`~orpheus.numerics.measure.DiscreteMeasure.is_invariant_under`.
* Carlson, B.G. and Lathrop, K.D. (1968). "Transport theory: the
  method of discrete ordinates." In *Computing Methods in Reactor
  Physics*, Greenspan, Kelber, Okrent, eds., Gordon & Breach.
  Level-symmetric :math:`S_N` quadratures, also :math:`O_h`-invariant
  by construction.
* Bailey, T.S., Morel, J.E. and Chang, J.H. (2010). "The Asymptotic
  Diffusion-Limit Accuracy of :math:`S_N` Angular Differencing
  Schemes." *Nuclear Science and Engineering* **165**, no. 2, 149-169,
  doi:10.13182/NSE08-66.  **Eq. (50)** is the cylindrical (R-Z)
  :math:`\alpha`-recursion that ``level_structured`` exists to feed;
  **Eq. (52)** fixes the order of a level.  ⛔ Both were credited to a
  **non-existent** "Bailey et al. 2009", *Annals of Nuclear Energy*
  **35**, 1929-1936, until 2026-08-27 — the equation numbers were
  right, the record was not (:ref:`bmc-equation-map`).
