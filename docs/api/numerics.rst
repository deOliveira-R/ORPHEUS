Numerical Methods (``numerics``)
================================

The :mod:`orpheus.numerics` package holds the algorithm-agnostic
numerical primitives that every deterministic solver shares. Its
job is to keep one copy of "how to converge an eigenvalue
problem" in the codebase rather than replicating the loop in each
of the SN, CP, MOC, diffusion, and homogeneous drivers.

.. contents::
   :local:
   :depth: 2


Power Iteration
---------------

The criticality eigenvalue problem

.. math::

   A\,\phi \;=\; \frac{1}{k}\,F\,\phi

has a spectrum of eigenvalues
:math:`k_0 > k_1 > k_2 > \dots`. Only the **dominant eigenvalue**
:math:`k_0 = k_{\rm eff}` and its eigenvector :math:`\phi_0` are
physically meaningful: by the Perron–Frobenius theorem
:math:`\phi_0` is the unique non-negative eigenvector, while all
higher harmonics change sign in space.

:func:`~orpheus.numerics.eigenvalue.power_iteration` converges to
:math:`(k_0, \phi_0)` by repeatedly applying the transport
operator to an estimate of :math:`\phi`:

.. math::

   \phi^{(n+1)} \;=\; A^{-1}\,\frac{1}{k^{(n)}}\,F\,\phi^{(n)},
   \qquad
   k^{(n+1)} \;=\; \frac{\lVert F\,\phi^{(n+1)}\rVert}
                         {\lVert L\,\phi^{(n+1)}\rVert}.

The convergence rate is governed by the **dominance ratio**
:math:`|k_1/k_0|`; problems with a narrow spectral gap (large
lattices, near-critical systems with weakly coupled regions)
converge slowly and may benefit from Chebyshev or Wielandt
acceleration — not currently implemented in ORPHEUS.

**Normalisation.**
The returned eigenvector has *arbitrary* absolute scale. Power
iteration preserves shape but not magnitude — callers that need
absolute flux (e.g. for power calibration, dose calculations) must
post-normalise, typically by fixing the total integral fission
source or the total power deposition.

**The dense and Rayleigh-quotient siblings (retired).**
:func:`~orpheus.numerics.eigenvalue.power_iteration` is the iterative engine
for large, sweep-only operators that are never densely formed, and the only
realisation of the generalised eigenproblem that
:mod:`orpheus.numerics.eigenvalue` ships.  Two siblings once sat beside it and
were retired in W0 (2026-11-20) because no production path called them: the
dense ``direct_eigenvalue`` (the exact dominant eigenpair of the dense
resolvent :math:`\mathbf{A}^{-1}\mathbf{F}`, with the shared Perron–Frobenius
extraction ``dominant_eigenpair``) now lives on the test side as the oracle
``tests/gates/numerics/_dense_eigen_oracle.py``, and Rayleigh-quotient
iteration, which polished an eigenpair *estimate* to the NEAREST eigenpair, was
deleted with its tests.  The homogeneous :math:`k_\infty`
solve uses neither: its fission operator has rank one, so the eigenpair
is one solve and one inner product
(:ref:`homogeneous-rank-one-route`).  The full
three-engine comparison, and the pure-math verification principle that lets a
production solver and its oracle share an engine without contamination, is at
:ref:`three-eigenvalue-engines`.


The EigenvalueSolver Protocol
-----------------------------

Every deterministic solver plugs into the same power iteration
loop by implementing the
:class:`~orpheus.numerics.eigenvalue.EigenvalueSolver` protocol.
The protocol has five methods and one structural contract:

* ``initial_flux_distribution`` — return a flux guess. Most
  solvers use a flat unit array; MOC uses a cell-averaged flat
  angular flux.
* ``compute_fission_source`` — build
  :math:`Q_f = \chi\,(\nu\Sigma_f\,\phi)/k`. Pure function of the
  current flux and eigenvalue.
* ``solve_fixed_source`` — apply :math:`A^{-1}` to the fission
  source. **Scattering and (n,2n) sources are assembled *inside*
  this method** because they need to be updated between inner
  iterations (source iteration in SN, Gauss–Seidel in CP, etc.).
  This is the single most important structural decision in the
  protocol: it lets each solver manage its own inner iteration
  strategy without leaking through to the outer loop.
* ``compute_keff`` — update the eigenvalue from the current
  :math:`\phi`. For reflective lattices the leakage term is zero;
  for whole-core diffusion it is not.
* ``converged`` — stopping test. Typical tolerance
  :math:`10^{-6}` on :math:`|\Delta k|`; richer tests on flux
  L2 norm are also used.

**Reference implementations** (each satisfies the protocol and is
tested against the power-iteration loop without any solver-specific
glue):

* :class:`orpheus.cp.solver.CPSolver` — collision probability.
* :class:`orpheus.sn.solver.SNSolver` — discrete ordinates.
* :class:`orpheus.moc.solver.MOCSolver` — method of characteristics.
* :class:`orpheus.diffusion.solver.DiffusionSolver` — 1-D two-group
  diffusion.

The infinite **homogeneous** solver is the one deterministic solver
that does **not** implement this protocol: with no spatial coupling
its loss operator is a single :math:`G \times G` dense block, so
:func:`~orpheus.homogeneous.solver.solve_homogeneous_infinite` takes
the dominant eigenpair of :math:`\mathbf{A}^{-1}\mathbf{F}` **directly**,
with no power iteration and no eigen-solver.  Because the fission operator is
the rank-one dyad :math:`\chi \otimes \nu\Sigma_f`, the eigenvalue is
:math:`k_\infty = \langle\nu\Sigma_f, \mathbf{A}^{-1}\chi\rangle`: one
``MatrixInverseOperator(loss).apply(emission_spectrum)`` (the first production
consumer of
:class:`~orpheus.numerics.matrix_inverse_operator.MatrixInverseOperator`) and
one contraction with the production-rate co-vector.  See
:ref:`homogeneous-rank-one-route` and :ref:`three-eigenvalue-engines`.


Operator Algebra (Wave A)
-------------------------

The :mod:`orpheus.numerics.operator` module installs the matrix-free
operator-algebra primitives consumed by every solver. See
:ref:`operator-algebra` for the design rationale, the three-layer
operator surface (predicate / operator-returning method / realization
verb), and tensor-product algebra. The concrete leaves built on that
algebra (the zero maps, the permutation and trace-restriction index maps,
the diagonal multiplier, the rank-1 dyad and the sum of tensor products)
live in :mod:`orpheus.numerics.elementary_operators`; the algebra module
does not import them.

Tensor-product primitives (Wave 0 of SN performance plan, Wave T
consumers landed May 2026):

* :class:`~orpheus.numerics.elementary_operators.DiagonalOperator` — diagonal
  multiplication by a coefficient placed on a fixed domain shape,
  ``DiagonalOperator(coefficient, *, shape, spans)``; every operand is
  parsed at the exact ``shape`` (:ref:`spaces-membership`). The
  ``AngularWeightMatrix`` :math:`W` of Grand Report v3 §9 is
  ``DiagonalOperator(quad.weights, shape=psi.shape, spans=(0,))``,
  the one-position placement ``spans=(0,)``.
* :class:`~orpheus.numerics.operator.TensorProductOperator` —
  per-axis tensor product :math:`A \otimes B \otimes \cdots`. Built
  via the ``&`` dunder; carries axis tags and the closure laws
  :math:`(A \otimes B)^* = A^* \otimes B^*`,
  :math:`(A \otimes B) \circ (C \otimes D) = (A \circ C) \otimes
  (B \circ D)`. See :ref:`tensorial-framing`.
* :math:`\sum_k A_k \otimes B_k \otimes \cdots`, the §15.2
  *aspirational* canonical scattering / streaming form, is an
  :class:`~orpheus.numerics.operator.OperatorSum` whose words are
  :class:`~orpheus.numerics.operator.TensorProductOperator`\ s; it has no
  named type. The class ``SumOfTensorProductsOperator`` that carried it
  (zero production consumers) retired at package S2 (2026-10-20); whether
  separability earns its own type is #260. See
  :ref:`tensor-network-decomposition` for why coupled physics falls back to
  a combination over bespoke leaves (the MA-Q1 master condition).
* :class:`~orpheus.numerics.operator.OperatorSum` — the formal linear
  combination :math:`\sum_i c_i w_i` of operator words (unordered for
  equality, insertion-ordered for the floating-point fold; a one-term
  :math:`\alpha A` is one too, and :math:`1\cdot A` is :math:`A`). Wave T promoted this to load-bearing
  status (T.3 scattering kernel; the T.4 per-direction streaming split
  was retired in #238 — the fused matvec walks both directions in one
  pass); see :ref:`tensor-network-shape-table`.
* :class:`~orpheus.numerics.elementary_operators.RankOneOperator` — the rank-1 dyad
  :math:`|v\rangle\langle w|`: a reconstruction **column** ``v`` and a
  :class:`~orpheus.numerics.functional.Functional` **row** ``⟨w|``, with
  ``apply(x) = v * functional.evaluate(x)`` (the matvec routes *through*
  the functional, not a parallel reduction). Built by the free function
  :func:`~orpheus.numerics.elementary_operators.outer`\ ``(reconstruction,
  functional)``; native to the multigroup fission emission
  :math:`F = |\chi\rangle\langle\nu\Sigma_f|` (:attr:`IsotropicFission.kernel`,
  the fission energy binding's one arithmetic home since CS4c step 4;
  ``FissionOperator.kernel`` delegates to it).
  A genuine :math:`M\times K` rank-1 operator is legal (no same-shape
  constraint between column and row).
* :func:`~orpheus.numerics.elementary_operators.outer` — the universal rank-1
  constructor ``outer(reconstruction, functional)``, the readable verb
  for :math:`|v\rangle\langle w|`. Exported from
  :mod:`orpheus.numerics`.
* :class:`~orpheus.numerics.functional.InnerProductFunctional` — the
  fibre-wise contraction :math:`\langle w, \cdot\rangle` over one axis
  (``evaluate(x) = (w * x).sum(axis, keepdims=True)``), the row-factor of
  a rank-1 operator. The weight and the carrier have one exact shape,
  parsed on every run through
  :func:`~orpheus.numerics.coordinate_space.coordinates` (the dyad
  carries no spaces yet, so its row factor is not a bound co-vector, and
  the parse is the shape leg only; :ref:`spaces-membership`). The transport
  :class:`~orpheus.transport.reaction_rate_functional.ReactionRateFunctional`
  specialises it. Exported from :mod:`orpheus.numerics`.
* :class:`~orpheus.numerics.space.TensorSpace` — the tensor space of factors, the one product for every number of slots
  and every mix of variances: its identity is its ordered :class:`~orpheus.numerics.factor.Factor` s, its metric the Kronecker
  product of their forms applied in slot order by ``flat_on`` and ``sharp_on``, its verbs ``of_axes``, ``sub``, ``dual(on=)``,
  ``riesz(on=)`` and ``completed``; :class:`~orpheus.numerics.space.CarrierSpec` is the pair of member classes it mints
  (``Member``, and ``Covector`` on its dual). Exported from :mod:`orpheus.numerics` (``TensorSpace``); the theory is
  :ref:`spaces-tensor-of-factors`.
* :class:`~orpheus.numerics.space.Covector` — a member of the dual
  :math:`V^{*}`, minted only by
  :meth:`TensorSpace.flat <orpheus.numerics.space.TensorSpace.flat>`
  (``V.flat(w)`` holds :math:`G w`), whose ``evaluate(x)`` is the
  metric-free pairing :math:`\sum_i c_i x_i` with a member :math:`x` of
  :math:`V`. :attr:`TensorSpace.integral
  <orpheus.numerics.space.TensorSpace.integral>` is the covector of
  integration, the tensor product of its factors' covectors (the constant
  function in the chart opposite to each slot's), which is :math:`\flat_V 1`
  of :attr:`FunctionSpace.unit <orpheus.numerics.space.FunctionSpace.unit>`
  where every slot is in its unit's chart. Both
  :class:`~orpheus.numerics.space.Covector` and
  :class:`~orpheus.numerics.field.Field` subclass
  :class:`~orpheus.numerics.space.Member`, the typed pair (coordinates,
  space) that a space's membership verb reads. Exported from
  ``orpheus.numerics.space`` (not from :mod:`orpheus.numerics`). See
  :ref:`spaces-covector`.


Consumer matrix for tensor-product primitives (post Wave T)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The table below lists the production consumers as of Wave T close-out
(May 2026). The full architectural narrative — including the MA-Q1
master condition that decides between :class:`TensorProductOperator`,
a sum of tensor products (the retired ``SumOfTensorProductsOperator``;
since S2 an :class:`OperatorSum` of tensor-product words), and
:class:`OperatorSum`-of-bespoke-leaves — is at
:ref:`tensor-network-decomposition`.

.. list-table:: Production consumers of the tensor-product primitives
   :header-rows: 1
   :widths: 28 14 28 30

   * - Primitive
     - Consumers (count)
     - Examples
     - Notes
   * - :class:`~orpheus.numerics.operator.TensorProductOperator`
     - 6 (Wave T audit; not re-measured at the wave-2 carve)
     - 5 BC realizers (vacuum / specular / white / albedo / periodic
       via Wave T T.1 ``& IdentityOperator()`` wrap; the five per-law
       builders retired in the wave-2 carve of 2026-10-24, and the same wrap
       is now one private helper of
       ``orpheus.sn.boundary.realized_operators`` that
       ``ScaledOrdinatePermutation`` and ``RankOneReemission`` share, so the
       count of 6 predates the carve); fission kernel
       (Wave T T.2, ``IsotropicFission.kernel = outer(χ,
       ReactionRateFunctional(νΣ_f)) & IdentityOperator()`` — the
       energy binding since CS4c step 4)
     - Six clean-TP production instances. The MA-Q1 master condition
       is satisfied: each consumer factors as disjoint per-axis
       operations.
   * - ``SumOfTensorProductsOperator`` (retired at S2, 2026-10-20)
     - 0
     - (no production consumers)
     - The §15.2 SOTP form is aspirational; Wave T T.3 (scattering)
       and T.4 (streaming) both fell back to :class:`OperatorSum`
       over bespoke leaves per the MA-Q1 master condition. See
       :ref:`tensor-network-decomposition` for the per-substep rationale.
   * - :class:`~orpheus.numerics.operator.OperatorSum`
     - many (the load-bearing composer)
     - The within-group loss ``A_AA = (L+C) - S - N2N - B_a``
       (:func:`~orpheus.sn.coupled_system.build_within_group_system`
       — the ``- N2N`` term is explicit since the CS4c step-3
       extraction, :eq:`sn-within-group-with-n2n`);
       :class:`~orpheus.sn.operators.streaming.StreamingCollisionOperator`
       (a subclass, pinning the ``L + C`` legs);
       the diffusion loss ``leakage + collision - scattering - boundary``
       (:mod:`orpheus.diffusion.solver`); the shared isotropic energy
       kernel ``IsotropicScattering + IsotropicN2N``
     - Every ``+``/``-`` in the operator algebra lands here (the
       :class:`LinearOperator` dunder defaults), so the honest
       :math:`A = L + C - S - N_{2n} - B` composition IS a left-nested
       ``OperatorSum``.  It is also where the *context-dependent*
       groupings live: diffusion's ``S`` IS
       ``IsotropicScattering + IsotropicN2N``, and the S\ :sub:`N`
       builder's ``K_iso`` IS
       ``S.isotropic_energy + N2N.isotropic_energy`` — two different
       bundlings of one pair of leaves, each written at its own
       composition site rather than fixed inside an operator.  (The
       :math:`N_{2n}` accessor was ``.energy`` until #426 step 2,
       2026-09-04, when the two gains became roles of ONE binding and
       the P0 energy leaf became a member of the shared core; the
       spelling is now the same on both.)
       The T.4 streaming per-direction split
       (``M_spatial`` as an :class:`OperatorSum` of two per-direction
       summands) was retired in #238 — it had no production consumer;
       the fused matvec
       (:meth:`~orpheus.sn.loss_representation._OneDimScanWalk._apply_walk`)
       walks both directions in ONE bidirectional pass.
       See :ref:`tensor-network-orchestrated-apply`.
   * - :class:`~orpheus.numerics.elementary_operators.RankOneOperator`
     - 1
     - Wave T T.2 fission kernel
       (:attr:`IsotropicFission.kernel` first factor of the
       :class:`TensorProductOperator`); built via
       :func:`~orpheus.numerics.elementary_operators.outer`
     - The dyad :math:`|\chi\rangle\langle\nu\Sigma_f|`: encodes the
       group-axis contraction-then-broadcast
       :math:`(F\,\phi)_g = \chi_g\,\sum_{g'}\nu\Sigma_{f,g'}\,\phi_{g'}`
       as a typed primitive, with the contraction owned by the
       :class:`~orpheus.transport.reaction_rate_functional.ReactionRateFunctional`
       row-factor.

.. note::

   Wave T T.3 originally shipped a private per-ℓ leaf
   (``_PerLegendreOrderScattering``) summed into
   :attr:`ScatteringOperator.kernel` via an :class:`OperatorSum`, exposed
   as ``ScatteringOperator.kernel_summands``.  **Both were retired** in
   ``93807aa7``, which factored the anisotropic path onto the shared
   :math:`R\circ\Lambda` moment→source primitive.  Today the kernel is a
   single :class:`~orpheus.numerics.operator.OperatorProduct` —
   ``conjugate(frame, LegendreMomentTransfer(..., skip_l0=True))``, i.e.
   :math:`R \circ \Lambda_{\ell\ge1} \circ M` with **one** shared
   :math:`\Lambda` rather than a per-ℓ summand family.  (The class was
   ``LegendreMomentScattering`` until #426 step 2, 2026-09-04; it is now
   the transfer family's, over either channel's field.)

.. note::

   Wave T also shipped a per-direction streaming split (``M_spatial`` /
   ``M_angular_redist`` over ``_SpatialSweepDirection`` /
   ``_MSpatialOperatorSum`` / ``AngularRedistributionOperator``) as
   separately-applicable typed leaves to anticipate Wave-O adjoint /
   DSA consumers. **#238 retired that split**: no production code ever
   applied the leaves separately (the #240 adjoint uses the fused
   ``loss_action_transpose``), so the streaming + curvilinear
   Morel–Montry angular redistribution is computed IN-SWEEP inside the
   fused matvec
   (:meth:`~orpheus.sn.loss_representation._OneDimScanWalk._apply_walk`),
   verified end-to-end by the anisotropic curvilinear MMS
   (:ref:`sn-mms-curvilinear-aniso-verification`).

The leading-underscore primitives are intentionally private (the
public surface is via the
:attr:`~orpheus.transport.operators.transfer.TransferOperator.kernel`
and
:attr:`~orpheus.transport.operators.transfer.TransferOperator.full_transfer_kernel`
properties on the operator classes — since #426 step 2 on the shared
transfer core, so :math:`S` and :math:`N_{2n}` expose one surface).

Discrete measures and partition (Wave 0 of SN performance plan):

* :class:`~orpheus.numerics.measure.DiscreteMeasure` — atomic
  measure :math:`\mu = \sum_i w_i\,\delta_{x_i}` on a measurable
  space; carries integration, tensor product, direct sum,
  pushforward, restriction, and the new
  :meth:`~orpheus.numerics.measure.DiscreteMeasure.partition_by`
  primitive (the inverse of direct sum). See
  :ref:`discrete-measure-partition`.
* :class:`~orpheus.numerics.measure.DiscreteMeasurePartition` —
  a partition entry returned by
  :meth:`partition_by`. Carries label, indices into the parent,
  and the restricted measure.

Discrete frame, basis, and harmonic projection (Frame/Basis carve;
discipline-type hierarchy, GitHub #268):

* :class:`~orpheus.numerics.frame.FrameBase` — the abstract discrete
  frame: binds a :class:`~orpheus.numerics.basis.Basis` to a
  :class:`~orpheus.numerics.measure.DiscreteMeasure`. Carries the
  **discipline-free** data — the trial table, the discrete Gram and its
  measured structure, the test table; the single abstract hook is the
  test basis. Its **faces** are built from it downstream, in
  :mod:`orpheus.numerics.frame_faces`:
  :meth:`~orpheus.numerics.frame_faces.FrameAnalysis.of` (:math:`M = T`),
  :meth:`~orpheus.numerics.frame_faces.FrameReconstruction.of`
  (:math:`R`) as :class:`~orpheus.numerics.operator.LinearOperator`
  views, the dressed spaces
  :func:`~orpheus.numerics.frame_faces.basis_space`,
  :func:`~orpheus.numerics.frame_faces.test_space` and
  :func:`~orpheus.numerics.frame_faces.measure_space`, and
  :func:`~orpheus.numerics.frame_faces.conjugate`. The coefficient-extraction verb
  :func:`~orpheus.numerics.frame_faces.project` (:math:`G^{-1}M`, the
  homogenise / condense verb) normalises by a **row-sum** Gram probe,
  valid only for a row-sum-collapsible trial; it **refuses**
  (:class:`~orpheus.numerics.operator.NotInvertible`) a trial whose
  :attr:`~orpheus.numerics.basis.base.Basis.gram_structure` is
  :attr:`~orpheus.numerics.basis.base.GramStructure.DENSE` (the dense
  :math:`(MR)^{-1}M` least-squares solve is unbuilt — `GitHub #275
  <https://github.com/deOliveira-R/ORPHEUS/issues/275>`_).
* :class:`~orpheus.numerics.frame.PetrovGalerkinFrame` — the general
  discipline: an explicit ``test_basis`` distinct from the trial basis
  (test ≠ trial), so :math:`M^* \ne R`. Flux-weighted spatial
  homogenisation and spectrum-weighted energy condensation are the
  headline consumers.
* :class:`~orpheus.numerics.frame.GalerkinFrame` — the Galerkin
  specialisation (``test is trial``), which *strengthens* the base
  promise to :math:`\Pi^* = R` up to one scalar
  (:math:`\Pi^* = R/W`, :math:`W = \sum_n w_n`, on the spherical
  harmonics; :ref:`frame-square-closure-section`). The angular
  spherical-harmonic projection (``frame_faces.angular_frame(quadrature, L)``) is
  the canonical pure-Galerkin frame; in the production spaces' own
  metrics it is a **Parseval** frame (:math:`\Pi\,\Pi^{*} = I`), and
  the :math:`4\pi` of :math:`\Pi R = 4\pi I` is that adjoint scalar,
  not a tightness constant (`[M]` 2026-09-22,
  ``scratch/_definitions/tightness_probe2.py``;
  :ref:`frame-sh-tightness-measured`).
* :class:`~orpheus.numerics.basis.Basis` — the synthesis (trial)
  side ABC: tabulate, naked synthesis :math:`S_0`, the three
  weighted contractions, the discrete Gram, and the
  :attr:`~orpheus.numerics.basis.Basis.gram_structure` declaration
  (below). Defaults to
  :attr:`~orpheus.numerics.basis.base.GramStructure.DENSE` — the safe
  refusal (a new basis must consciously declare it row-sum-collapsible).
* :class:`~orpheus.numerics.basis.GramStructure` — the trial basis's
  **projection-validity declaration** (the precondition
  :func:`~orpheus.numerics.frame_faces.project`'s row-sum probe needs,
  carried by the *type* not a docstring):
  :attr:`~orpheus.numerics.basis.base.GramStructure.DIAGONAL`
  (disjoint-support — orthogonal harmonics, nested indicators),
  :attr:`~orpheus.numerics.basis.base.GramStructure.PARTITION_OF_UNITY`
  (overlapping rows summing to 1 — the fractional
  :class:`~orpheus.numerics.basis.OverlapBasis`; ``MR`` not diagonal but
  :math:`R\mathbf 1=\mathbf 1` still collapses the probe), or
  :attr:`~orpheus.numerics.basis.base.GramStructure.DENSE` (neither — the
  row-sum probe is wrong; ``project`` refuses it).
* :class:`~orpheus.numerics.basis.IndicatorBasis` — the
  piecewise-constant (P0) cell/group-indicator basis: a one-hot
  membership table read from the region partition its edges cut (declares
  :attr:`~orpheus.numerics.basis.base.GramStructure.DIAGONAL`). The trial
  side of spatial homogenisation and the *nested* energy-condensation
  degenerate.
* :class:`~orpheus.numerics.basis.OverlapBasis` — the
  partition-of-unity **fractional**-membership generalisation of
  :class:`~orpheus.numerics.basis.IndicatorBasis` (a straddling fine cell
  belongs *fractionally* to each coarse cell it overlaps). The trial
  side of *non-nested* energy condensation
  (:ref:`sn-condensation-fractional-overlap`); the one-hot
  :class:`~orpheus.numerics.basis.IndicatorBasis` is its nested
  degenerate. Overrides exactly one method (``evaluate``, returning the
  precomputed overlap table) — a no-op extension through the inherited
  contractions — and declares
  :attr:`~orpheus.numerics.basis.base.GramStructure.PARTITION_OF_UNITY`.
  The re-binning provenance is read off ``overlap_table`` itself: the
  ``argmax`` of each fine row is its dominant coarse column, and the
  coarse columns holding a strictly-fractional entry are those that
  leaned on the within-group model (none for a nested table); the two
  readings are oracles of the gate, not methods of the basis.
* :class:`~orpheus.numerics.basis.WeightedIndicatorBasis` — the
  Petrov-Galerkin **test**-side basis: a weight (flux / spectrum /
  production) carried as an *analysis* weight on the cell/group
  indicator. The flux-weighted test side of homogenisation and the
  spectrum-weighted test side of condensation.
* :class:`~orpheus.numerics.basis.SphericalHarmonicBasis` — the
  first concrete basis: real spherical harmonics on :math:`S^2`,
  carrying the no-:math:`4\pi/(2\ell+1)`-prefactor convention (the
  addition theorem reads
  :math:`\sum_m Y_\ell^m Y_\ell^m = P_\ell(\Omega \cdot \Omega')`),
  the :attr:`~orpheus.numerics.basis.SphericalHarmonicBasis.addition_theorem_factor`
  :math:`(2\ell+1)`, and the
  :meth:`~orpheus.numerics.basis.SphericalHarmonicBasis.evaluate`
  :math:`Y_\ell^m(\hat\Omega_n)` evaluator.

The abstract analysis / reconstruction operator **roles**
(:mod:`orpheus.numerics.projection`). These carry the operator role
only; the **discipline** (Galerkin vs Petrov-Galerkin) is the frame's
TYPE, never a marker on the role (GitHub #268 retired the
``GalerkinProjection`` / ``PetrovGalerkinProjection`` marker ABCs):

* :class:`~orpheus.numerics.projection.AnalysisOperator` — the abstract
  fine→coarse (measured) role :math:`M : V \to W`. The concrete
  realisation is a frame's ``analysis`` face.
* :class:`~orpheus.numerics.projection.ReconstructionOperator` —
  the abstract coarse→fine role :math:`R : W \to V`. The concrete
  realisation is a frame's ``reconstruction`` face.

See :ref:`galerkin-projection` for the discrete-frame narrative,
the discipline-type hierarchy, and the cross-method consumer table;
:ref:`spherical-harmonics` for the SH convention and addition theorem.


Field algebra (Depth B, step D-A)
---------------------------------

.. _field-algebra:

The :class:`~orpheus.numerics.field.Field` ABC is the L1 algebraic
base of every typed transport field — angular flux, scalar flux,
spherical-harmonic moments, boundary traces, sources, residuals. It
codifies the Grand Report v3 §5.5 / §32.5 prescription:

   *Every typed transport field is the pair ``(values, space)`` with
   closed same-CLASS, same-SPACE arithmetic.*

The ABC carries the dunder algebra (``+``, ``-``, ``-`` unary, scalar
``*``, scalar ``/``) and the diagnostics (``linf``, ``l2``,
``inner_product``) inherited unchanged by every concrete subclass.
Subclasses add domain-specific fields (``mesh``, ``boundary``,
``history``) on top of the ``(values, space)`` base; the algebra is
inherited verbatim via :func:`dataclasses.replace`. The same
hand-coded dunder skeleton that previously lived in six separate
classes (``AngularFlux``, ``ScalarFlux``, ``HarmonicMomentFlux``,
``AngularBoundaryFlux``, ``ScalarSourceSink``, ``AngularSourceSink``) is
consolidated here — Cardinal Rule 2 (single source of truth).

**Three-layer dimensional enforcement.** Dimensional consistency is
gated at three layers, each with a different cost / coverage trade-off:

* **Layer 1 — class identity.**
  :meth:`~orpheus.numerics.field.Field._check_partner` rejects
  ``type(self) is not type(other)`` before any value comparison. This
  is the *primary* gate: even when units match (an ``AngularSourceSink``
  and an ``AngularResidual`` may both carry
  :math:`1/(\mathrm{cm^2 \cdot s \cdot sr \cdot eV})`),
  cross-class arithmetic raises by construction. Same units gives
  PERMISSION to add in linear algebra; it does not give MEANING.
* **Layer 2 — construction-time dimensional check.** Solvers like
  :class:`~orpheus.numerics.iteration.SourceIteration` do a single
  :math:`O(1)` ``pint.Unit.dimensionality`` comparison per operator at
  ``__init__`` to verify the operator algebra is dimensionally sound
  before any iteration runs. Cost: microseconds per build. ALWAYS
  runs (both default ``python -O -m pytest`` and ``pytest``).
* **Layer 3 — defensive assert in dunders.** Inside
  ``_check_partner``, ``assert self.space.units == other.space.units``
  catches the rare class/units misdesign (two instances of the same
  class whose spaces nonetheless carry inconsistent unit STRINGS — e.g.
  one in :math:`1/\mathrm{cm}^2`, one in :math:`1/\mathrm{m}^2` — same
  dimensionality, different scaling). Stripped in ``-O`` mode; defense
  in depth during development.

Together these layers make dimensional-mismatch bugs unrepresentable
without paying the cost of full ``pint.Quantity`` arithmetic on every
ndarray operation.

**Class identity for cross-class same-units operations.** Two mechanisms
work together when distinct Field subclasses share a dimensional
signature (e.g. ``AngularResidual`` and ``AngularSourceSink`` both carry
``1/(cm³·s·sr)``):

* **The class gate forbids cross-class arithmetic** even when units
  match — ``angular_residual - angular_source`` RAISES. Same units grant
  permission to add in linear algebra, not meaning.
* **A role transition goes through a named composition.** The transport
  balance :math:`r = A\psi - q` differences two *same-class*
  ``AngularSourceSink`` operands (the operator output :math:`A\psi` and
  the external source :math:`q`), but the *result* is a residual (a
  defect), not a source. Bare same-class subtraction typechecks yet
  MIS-TYPES the defect; each residual leaf's ``from_balance`` factory
  makes the transition explicit and lands the result in the correct
  residual class:

  .. code-block:: python

      # same-class subtraction typechecks but MIS-TYPES the defect:
      wrong = operator_output - q_ext           # AngularSourceSink (!)

      # named composition — correctly typed as the residual role:
      residual = AngularResidual.from_balance(lhs=operator_output, rhs=q_ext)

The named-composition discipline IS what makes the Field algebra
sound under physical interpretation — ``coding-elegance`` Pattern 4
(illegal states unrepresentable) takes its strictest form here.

See the Depth B plan
(``.claude/plans/depth_b_field_on_function_space.md``) §3.2 for the
ABC spec, §3.7 for the singledispatch policy that consumes ``Field``
in operator apply, §5 for the Layer 2 construction-time check, and
§7.5 for the full CI matrix.


API Reference
-------------

.. automodule:: orpheus.numerics.axis
   :members:
   :undoc-members:
   :show-inheritance:

The stored object of an axis is defined in ``orpheus.numerics.measure``: the index set (``Points`` there and
:class:`~orpheus.numerics.axis.Coefficients` above), the form it is paired with, and the one pair (``FormedIndexSet``, whose smart constructor
``FormedIndexSet.of`` returns a ``DiscreteMeasure`` for exactly points under a diagonal form). A ``Quadrature`` is a discrete measure; the polar
invariant its points declare (``PolarInvariant``) is the one input of its derived level structure. The theory is :ref:`spaces-axis-origin` and
:ref:`discrete-measures-levels-derived`.

The factor — :mod:`orpheus.numerics.factor`, an axis with its variance (:class:`~orpheus.numerics.factor.Variance` on a
formed axis, :class:`~orpheus.numerics.factor.FormlessVariance` on a formless one) and the subquotient
(:class:`~orpheus.numerics.factor.Subquotient`) it spans; the theory is :ref:`spaces-factor`.

.. The member ``Subquotient.n`` (the dimension of the coordinate space) is
   left off this page on purpose. A documented attribute named ``n`` is a
   second target for the bare name ``n``, which Sphinx resolves by suffix
   wherever a numpy-style type field spells a shape such as ``(n, n)``; with
   two targets the strict build fails (the other is
   ``orpheus.geometry.transformation.Permutation.n``).

.. automodule:: orpheus.numerics.factor
   :members:
   :exclude-members: n
   :show-inheritance:

The axis marginal — :mod:`orpheus.numerics.axis_marginal`, the three
arrows of fibre integration over one axis of a product space: the
retraction :math:`R = m^{\mathsf T}\otimes\mathrm{id}`, its section
and its Hilbert adjoint, the pullback, built from the axis's unit
(:attr:`Axis.unit <orpheus.numerics.axis.Axis.unit>`, the coordinates of
the constant function 1 in the chart :attr:`Axis.unit_chart
<orpheus.numerics.axis.Axis.unit_chart>` names) read in the slot's chart
(:math:`m = G_k u` in a slot of the unit's own chart). The theory, with the
unit on every kind of axis, the modal marginal as an integral, the
derivation of the adjoint, the correctly rounded mass and the admission
table, is :ref:`spaces-collapse-pair` and :ref:`spaces-axis-unit`.

.. automodule:: orpheus.numerics.axis_marginal
   :members: AxisRetractionOperator, AxisSectionOperator, AxisPullbackOperator

Ordinate pairing — :mod:`orpheus.numerics.quadrature.ordinate_pairing`,
the certification that a quadrature is equivariant under a mirror.
:func:`~orpheus.numerics.quadrature.ordinate_pairing.ordinate_pairing` is
keyed on ``(quadrature, motion)`` and nothing else, and carries no boundary
vocabulary: it asks whether the ordinate permutation a rigid motion induces
(``Quadrature.ordinate_permutation``, the
single source of that permutation) is a *certified pairing*. A mirror plane
is stated once, by the motion (the axis whose diagonal entry of the linear
part is :math:`-1`), so a motion and an axis argument that disagree are
unspellable. On the returned permutation :math:`\pi` three claims are
asserted independently, because the matcher's own certificate (a bijection
with equal bare weights) subsumes none of them: the **measure** of the trace
:math:`m_n = w_n\,|\mu_{a,n}|` satisfies :math:`m_{\pi(n)} = m_n` (ERR-042),
:math:`\pi` is an **involution** (ERR-044), and every non-tangential ordinate
**crosses** to the opposite sign class on the axis (ERR-045). Each passes on
a table the other two reject, which is why none is dropped for another; a
motion that is not an axis reflection raises
:class:`~orpheus.numerics.quadrature.ordinate_pairing.OrdinatePairingError`
itself, and a quadrature with no weight- and bijection-preserving match raises
its subclass ``QuadratureNotClosedUnderMotionError``.
The consumers are the S\ :sub:`N` realizer table's mirror entries and the
typed realized operators of ``orpheus.sn.boundary.realized_operators``,
which re-check the two facts their properties rest on at construction (see
:doc:`/theory/foundations/boundary_conditions`).

.. code-block:: python

   import numpy as np
   from orpheus.geometry.transformation import RigidMotion
   from orpheus.numerics.quadrature import Quadrature
   from orpheus.numerics.quadrature.ordinate_pairing import ordinate_pairing

   quad = Quadrature.gauss_legendre(4)
   mirror_x = RigidMotion.reflection(normal=np.array([1.0, 0.0, 0.0]))
   pairing = ordinate_pairing(quad, mirror_x)
   print(pairing.indices)          # [3 2 1 0]
   assert pairing == quad.ordinate_permutation(mirror_x)

The output is ``[3 2 1 0]``: the four Gauss-Legendre ordinates pair outermost
to outermost across the plane :math:`\mu \to -\mu`. The same call on a
reflection about the diagonal ``(1, 1, 0)/sqrt(2)`` raises
``OrdinatePairingError`` ("the motion is not an axis reflection").

The quadrature package is not rendered as a whole on any API page yet: the
roles into ``orpheus.numerics.quadrature`` on :doc:`/api/discrete_ordinates`
name members of a package that has no ``automodule`` here, so only this
module is rendered.

.. automodule:: orpheus.numerics.quadrature.ordinate_pairing
   :members:
   :show-inheritance:

Mesh-free functions — :mod:`orpheus.numerics.mesh_free_function`, the
source and the detector a specification states before any mesh exists:
a per-(region, group) table on the angle-integrated space and a SymPy
function on phase space stored as text. The theory, with the two arrows
into phase space, the storage and parse rules, the isotropy predicate
and the gates, is :ref:`mesh-free-functions`; the
chart the direction is read in is
:ref:`mesh-free-angular-chart`.

.. automodule:: orpheus.numerics.mesh_free_function

.. autoclass:: orpheus.numerics.mesh_free_function.RegionwiseConstant
   :members: n_regions, n_groups

.. autoclass:: orpheus.numerics.mesh_free_function.Symbolic
   :members: of, expressions, n_groups, depends_on, is_isotropic

Question values — :mod:`orpheus.numerics.question`, what is asked of a
system with no physics in it: ``Eigen(parameter, point, mode, gauge)``,
``FixedSource(source, point)``, ``Response(detector, point)`` and the
modes ``Fundamental`` and ``Nearest``. The parameter and the point's keys
are opaque keys a specification resolves; the question's type is its
role, and no value carries an adjoint flag. The theory, with the three
questions on one family of operators, the point, the modes and what is
deferred, the rulings and the retired 2026-09-25 cases, and the gates, is
:ref:`question-values`.

.. automodule:: orpheus.numerics.question

.. autoclass:: orpheus.numerics.question.Eigen

.. autoclass:: orpheus.numerics.question.FixedSource

.. autoclass:: orpheus.numerics.question.Response

.. autoclass:: orpheus.numerics.question.Fundamental

.. autoclass:: orpheus.numerics.question.Nearest

Enclosures — :mod:`orpheus.numerics.enclosure`, a real number's
enclosure: ``Enclosure(value, bound)`` claims that the exact number lies in
the closed interval :math:`[v - b, v + b]`, a guarantee and never an
estimate; an exact value is the enclosure with bound 0, written once by
:meth:`~orpheus.numerics.enclosure.Enclosure.about` at the place it enters.
The quotient of two enclosures encloses every quotient of their members,
each floating-point step rounded outward, and a denominator whose enclosure
holds zero is refused. :func:`~orpheus.numerics.enclosure.common_part`
decides whether a family of enclosures of one exact value shares a point,
on the outward-rounded ends. It is the form of a reference's reading
(:mod:`orpheus.reference`).

.. automodule:: orpheus.numerics.enclosure

.. autoclass:: orpheus.numerics.enclosure.Enclosure
   :members: about, ends
   :special-members: __truediv__
   :undoc-members:

.. autofunction:: orpheus.numerics.enclosure.common_part

Observables — :mod:`orpheus.numerics.observable`, what is read off an
answer, with no mesh and no physics in it: the closed sum
:data:`~orpheus.numerics.observable.Observable` of
:class:`~orpheus.numerics.observable.FluxIntegral` ``(weight)``,
:class:`~orpheus.numerics.observable.Ratio` ``(numerator, denominator)``,
:class:`~orpheus.numerics.observable.Eigenvalue` ``()`` and
:class:`~orpheus.numerics.observable.PointValue` ``(position, group)``;
:data:`~orpheus.numerics.observable.Linear` is the two members linear in
the flux, the only operands a ratio takes. Whether an observable fits a
problem is decided by the specification,
:func:`~orpheus.specification.specification.admit_observable`.

.. automodule:: orpheus.numerics.observable

.. autoclass:: orpheus.numerics.observable.FluxIntegral

.. autoclass:: orpheus.numerics.observable.Ratio

.. autoclass:: orpheus.numerics.observable.Eigenvalue

.. autoclass:: orpheus.numerics.observable.PointValue

.. autodata:: orpheus.numerics.observable.Linear

.. autodata:: orpheus.numerics.observable.Observable

The kernel gauge — :mod:`orpheus.numerics.kernel_projection_gauge`, the
:math:`G`-orthogonal projector onto an explicit kernel and its section, the
minimum-:math:`G`-norm member of a coset of solutions.
:meth:`KernelProjectionGauge.direct_sum
<orpheus.numerics.kernel_projection_gauge.KernelProjectionGauge.direct_sum>`
builds it from spanning
:class:`~orpheus.numerics.kernel_projection_gauge.KernelSummand`\ s, admits
overlapping summands only when they are mutually :math:`G`-orthogonal, and
refuses a space whose metric is not diagonal. Its basis mint is
:mod:`orpheus.numerics.basis.orthonormal_span_basis`:
:meth:`OrthonormalSpanBasis.of_generators
<orpheus.numerics.basis.orthonormal_span_basis.OrthonormalSpanBasis.of_generators>`
returns the :math:`G`-orthonormal basis of the span of a set of generators by
one :math:`\sqrt G`-weighted SVD, which does the rank cut and the
orthonormalisation together. The theory, with the overlap rule, the
:math:`G`-self-adjointness, the minimum-norm proof and what is the posing's
and the method's to decide, is at :eq:`kernel-gauge-section`; the
S\ :sub:`N` consumer is :ref:`sn-loss-kernel-the-gauge`.

.. automodule:: orpheus.numerics.kernel_projection_gauge
   :members:

.. automodule:: orpheus.numerics.basis.orthonormal_span_basis
   :members:

The Fredholm verdict — :mod:`orpheus.numerics.fredholm` — decides a posed
question :math:`A\psi = q` before anything is inverted: ``Solve`` on a trivial
kernel, ``Gauge`` when every left co-vector of :math:`A` annihilates the
source, and :class:`~orpheus.numerics.fredholm.NoSolution` otherwise, from a
:class:`~orpheus.numerics.fredholm.PredictedKernel` the method supplies (the
right and left summands, from structure). The kernel's ``deflate`` is the
operator :math:`A + \Pi` a factorising method inverts. Its evidence
vocabulary is :mod:`orpheus.numerics.evidence`, the sum
``Measured | Asserted | NotApplicable | NotYet`` that the exit report
(:class:`~orpheus.numerics.outcome.ExitReport`) and the verdict share. The
theory, with the proofs and the refuted designs, is
:ref:`fredholm-posing-verdict`.

.. automodule:: orpheus.numerics.fredholm
   :members:

.. automodule:: orpheus.numerics.evidence
   :members:

The Bickley-Naylor kernel of cylindrical collision probability, :mod:`orpheus.numerics.bickley`, is a special function:

.. automodule:: orpheus.numerics.bickley
   :members:

The near-kernel witness — :mod:`orpheus.numerics.near_kernel` — measures an
operator's spectrum at zero (its right and left near-null vectors, their
count, and the gap behind them) so that a gate can check a
:class:`~orpheus.numerics.fredholm.PredictedKernel` against what the operator
has; it decides nothing in production. Its dense route takes the SVD up to
:data:`~orpheus.numerics.near_kernel.DENSE_LIMIT`; its block route iterates a
splitting's averaged map :math:`(I + M^{-1}N)/2` above it. The theory, with the
refuted matrix-free routes and the gates, is
:ref:`fredholm-near-kernel-witness`.

.. automodule:: orpheus.numerics.near_kernel
   :members:

The flattened realization — :mod:`orpheus.numerics.flat_operator` — carries a
typed-carrier operator onto bare flat vectors through the carrier's own
``to_flat``/``from_flat``. The flat chart is an isometry of coordinates, so the
adapter transposes and inverts exactly when its inner operator does; it is the
bridge through which the diffusion resolvent factorises its loss and the
near-kernel witness reaches SN's sweep. The laws are
:ref:`flattened-operator-inverse-transpose`.

.. automodule:: orpheus.numerics.flat_operator
   :members:

.. automodule:: orpheus.numerics.convergence
   :members:
   :undoc-members:
   :show-inheritance:

.. automodule:: orpheus.numerics.direct_sum
   :members:
   :show-inheritance:

.. automodule:: orpheus.numerics.trial_test
   :members:
   :show-inheritance:

The trial/test pair of :mod:`orpheus.numerics.trial_test` parses its set of node-tested labels through the one parse of a label collection of the space algebra, so the abstract
base of the two arms and that verb are rendered here, class docstring and the one method, so that the reference resolves. The pair's theory is
:ref:`spaces-trial-test`.

.. autoclass:: orpheus.numerics.space.FunctionSpace
   :no-members:

.. automethod:: orpheus.numerics.space.FunctionSpace.factor_labels_in

.. automethod:: orpheus.numerics.space.FunctionSpace.flat_on

.. automethod:: orpheus.numerics.space.FunctionSpace.inner_product

.. automethod:: orpheus.numerics.space.FunctionSpace.functions

.. automethod:: orpheus.numerics.space.FunctionSpace.completed

.. automethod:: orpheus.numerics.space.FunctionSpace.euclidean

.. automethod:: orpheus.numerics.space.FunctionSpace.counting

.. autodata:: orpheus.numerics.space.Carrier
   :no-value:

.. automethod:: orpheus.numerics.space.FunctionSpace.euclidean_norm

.. automethod:: orpheus.numerics.space.TensorSpace.formed_labels_in

.. autofunction:: orpheus.numerics.space.contract

A covector of a codomain pulled back through a bound operator, the one body of the pullback, and its specialisation to the integral of the codomain, the one mint shared by the oriented current of a face and the integrated reaction rate (theory: :ref:`spaces-rate-pullback`):

.. autofunction:: orpheus.numerics.operator.pullback_covector

.. autofunction:: orpheus.numerics.operator.integral_pullback_covector

.. autofunction:: orpheus.numerics.space.require_coordinates

.. autoclass:: orpheus.numerics.space.Covector
   :members: evaluate

The identification of a space with a partner, :class:`~orpheus.numerics.identification.Identification` (the rule), its value at one space, :class:`~orpheus.numerics.identification.RieszPair`, and the whole identification ``WHOLE`` that ``.H`` is relative to (theory: :ref:`operator-adjoint-composites`):

.. automodule:: orpheus.numerics.identification
   :members:
   :show-inheritance:

The dual pairing of a space with its derived partner, :class:`~orpheus.numerics.pairing.DualPairing`, is the value of :math:`(\mathrm{left} \otimes \mathrm{right})^{*}` that the form leg and
the canonical leg of the trial/test pair contract. It holds ``(left, on)``, derives its partner and evaluates ``covector(x).evaluate(y)``; its theory is :ref:`spaces-pairing`. The abstract
``flat_on`` of the base and the verb that refuses a typed element are rendered above, beside the one parse of a label collection.

.. automodule:: orpheus.numerics.pairing
   :members:
   :show-inheritance:

.. automodule:: orpheus.numerics.coproduct_layout
   :members:
   :show-inheritance:

.. automodule:: orpheus.numerics.coupled_system
   :members:
   :undoc-members:
   :show-inheritance:

.. automodule:: orpheus.numerics.eigenvalue
   :members:
   :undoc-members:
   :show-inheritance:

.. automodule:: orpheus.numerics.field
   :members:
   :undoc-members:
   :show-inheritance:

.. automodule:: orpheus.numerics.functional
   :members:
   :undoc-members:
   :show-inheritance:

The declaration of a subspace, :mod:`orpheus.numerics.declaration`: the
language in which a dense form states its kernel
(:class:`~orpheus.numerics.declaration.Coord`,
:class:`~orpheus.numerics.declaration.Spanned`,
:class:`~orpheus.numerics.declaration.Ann`, and the verbs
:func:`~orpheus.numerics.declaration.contains` and
:func:`~orpheus.numerics.declaration.intersect`). The theory is
:ref:`spaces-metric-object`.

.. automodule:: orpheus.numerics.declaration
   :members:
   :show-inheritance:

The boundary trace, :mod:`orpheus.numerics.trace`: the two builders of the trace as a direct sum over faces
(:func:`~orpheus.numerics.trace.trace_space`, :func:`~orpheus.numerics.trace.hemispheric_trace`), the face record
(:class:`~orpheus.numerics.trace.FaceSpec`) and the tiers of a face's ladder
(:func:`~orpheus.numerics.trace.full`, :func:`~orpheus.numerics.trace.outflow`, :func:`~orpheus.numerics.trace.inflow`,
:func:`~orpheus.numerics.trace.current`, :func:`~orpheus.numerics.trace.net_current`). The theory is :ref:`bc-trace-structure`.

.. py:module:: orpheus.numerics.trace

The module docstring of ``orpheus/numerics/trace.py`` is the short form of :ref:`bc-trace-direct-sum`. The module holds one record, the
half-range constant of the hemispheric axis, the two builders and the tier functions; each function below is rendered from its own docstring.

.. autoclass:: orpheus.numerics.trace.FaceSpec
   :members: normal

The three classes that the trace's pages cross-reference are rendered here, class docstring only, so that the references resolve:

.. autoclass:: orpheus.numerics.space.TensorSpace
   :no-members:

.. autoclass:: orpheus.numerics.operator.LinearOperator
   :no-members:

.. autoclass:: orpheus.numerics.elementary_operators.TraceRestrictionOperator
   :no-members:


.. py:data:: TraceRole

   The four tiers of a face's ladder: ``"full"``, ``"outflow"``, ``"inflow"`` and ``"current"``.

.. py:data:: HEMISPHERIC_HALF_RANGE

   The half-range of the hemispheric trace's two-point angular axis: outflow ``Coord(2, (0,))``, inflow ``Coord(2, (1,))``, no tangential point. The hemispheric trace's
   net current is :func:`~orpheus.numerics.trace.net_current` read on it.

.. autofunction:: orpheus.numerics.trace.trace_space

.. autofunction:: orpheus.numerics.trace.hemispheric_trace

.. autofunction:: orpheus.numerics.trace.full

.. autofunction:: orpheus.numerics.trace.outflow

.. autofunction:: orpheus.numerics.trace.inflow

.. autofunction:: orpheus.numerics.trace.current

.. autofunction:: orpheus.numerics.trace.net_current

.. autofunction:: orpheus.numerics.trace.require_cell_average_face

.. autofunction:: orpheus.numerics.trace.cell_average_net_current

.. autofunction:: orpheus.numerics.trace.oriented_current_covector

.. autofunction:: orpheus.numerics.trace.face_form_weights

.. autofunction:: orpheus.numerics.trace.carries

.. autofunction:: orpheus.numerics.trace.is_angular_trace

.. autofunction:: orpheus.numerics.trace.is_hemispheric_trace

.. autofunction:: orpheus.numerics.trace.is_radial_interior

.. autofunction:: orpheus.numerics.trace.is_radial_boundary

The radial characteristic spaces, the two direct sums of the ray-march seed, have no class of their own: they are built by two functions of
the module below, one summand per leg ``(level, sign)`` of the walk, labelled by
``leg_label``. The theory is :ref:`bc-trace-direct-sum` (the same construction) and
:doc:`/theory/methods/sn/curvilinear_one_group`.

.. py:module:: orpheus.numerics.spaces.radial_characteristic_space

.. autofunction:: orpheus.numerics.spaces.radial_characteristic_space.radial_interior_space

.. autofunction:: orpheus.numerics.spaces.radial_characteristic_space.radial_boundary_space

.. autofunction:: orpheus.numerics.spaces.radial_characteristic_space.leg_label

The half-range, :mod:`orpheus.numerics.tangential`: the one selector of the outflow, inflow and
tangential ordinates of a face, which compares a direction cosine with exact zero
(:func:`~orpheus.numerics.tangential.half_range`, :class:`~orpheus.numerics.tangential.HalfRange`,
:class:`~orpheus.numerics.tangential.AxisCosineSource`). The theory is :ref:`bc-trace-structure`.

.. automodule:: orpheus.numerics.tangential
   :members:
   :show-inheritance:

The dense metric, :mod:`orpheus.numerics.metric`, whose rank is the
declared kernel's complement, and the frame's one rank rule,
:func:`~orpheus.numerics.frame.frame_gram_kernel` with the constant
:data:`~orpheus.numerics.frame.FRAME_GRAM_RANK_RTOL`.

.. automodule:: orpheus.numerics.metric
   :members: DenseMetric

.. automodule:: orpheus.numerics.frame
   :members: frame_gram_kernel, FRAME_GRAM_RANK_RTOL

The :class:`~orpheus.numerics.operator.LinearOperator` Protocol,
its three-layer inverse/adjoint surface, and the composition /
tensor-product primitives are documented at :ref:`operator-algebra`
(theory page).
The :class:`~orpheus.numerics.functional.Functional` Protocol (the §5.6
suffix-law co-vector), its concrete
:class:`~orpheus.numerics.functional.InnerProductFunctional`, and the
rank-1 dyad constructor :func:`~orpheus.numerics.elementary_operators.outer`
(:math:`|v\rangle\langle w|`) are documented at
:ref:`functional-category`.
The discrete :class:`~orpheus.numerics.frame.FrameBase` hierarchy
(:class:`~orpheus.numerics.frame.PetrovGalerkinFrame` →
:class:`~orpheus.numerics.frame.GalerkinFrame`), the
:class:`~orpheus.numerics.basis.Basis` hierarchy, and the
discipline-as-type rationale are documented at
:ref:`galerkin-projection`. The :math:`Y_\ell^m` evaluator and the
no-:math:`4\pi/(2\ell+1)`-prefactor convention are documented at
:ref:`spherical-harmonics`. The
:meth:`partition_by` primitive on
:class:`~orpheus.numerics.measure.DiscreteMeasure` is documented at
:ref:`discrete-measure-partition`. The
:class:`~orpheus.numerics.metric.HilbertMetric` family
(:class:`~orpheus.numerics.metric.DiagonalMetric` /
:class:`~orpheus.numerics.metric.DenseMetric` /
:class:`~orpheus.numerics.metric.FactoredMetric`) — a space's inner
product as an object that is *applied* rather than an array that is
multiplied — is documented at :ref:`spaces-metric-object`. A dense
metric states the dimension of its kernel with a declaration from
:mod:`orpheus.numerics.declaration`
(:class:`~orpheus.numerics.declaration.Coord`,
:class:`~orpheus.numerics.declaration.Spanned` and
:class:`~orpheus.numerics.declaration.Ann`, with the verbs
:func:`~orpheus.numerics.declaration.contains` and
:func:`~orpheus.numerics.declaration.intersect`), and the frame owns the
one rank rule that produces it
(:func:`~orpheus.numerics.frame.frame_gram_kernel`). The theory
pages contain the full
mathematical narrative; per-symbol API docstrings live in the
modules themselves and are accessible via the standard
``orpheus.numerics`` import path.

Function spaces — trace and interior face cochains
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The :class:`~orpheus.numerics.space.FunctionSpace` base class is
abstract, with exactly two ``@final`` arms, and the identity of every typed
field's space is one key, the base's ``identity_key``, from which ``==`` and
``hash`` derive (S7, 2026-10-22). A :class:`~orpheus.numerics.space.TensorSpace`
compares and hashes by its factors, each by content (its axis, its variance and
its subquotient), and a :class:`~orpheus.numerics.direct_sum.DirectSumSpace` by
its labelled summands' keys, so the metric of every space is part of its
identity through the forms of its factors, and one of each arm is never the same
space (:ref:`spaces-identity-key`). The doctrine is *metric differences imply
space differences*. ⛔ This paragraph said *"carries the (name, shape,
inner_product_weights) identity"* until 2026-09-07, a third spelling that was
already wrong before the identity flip (structural ``__eq__``, CS4c step 6, 2026-09-07):
the retired slot ``inner_product_weights`` was declared ``compare=False`` and never
entered ``==``. It said until N07 that an axes-less leaf compared by its class, name,
shape and the content of its weights and metric object (its key was ``(name, shape)`` until S7
added the class, and the weights and metric joined it on 2026-10-30,
:ref:`spaces-membership`); the leaf class was deleted at N07. Two **face** spaces specialise it
for the SN sweep's
codim-1 (face) quantities:

* the **boundary** trace cochain :math:`C^1_\partial` is not a leaf class of its own. It is a
  :class:`~orpheus.numerics.direct_sum.DirectSumSpace` with one
  :class:`~orpheus.numerics.space.TensorSpace` summand per face, labelled by the face's key and built by
  :func:`~orpheus.numerics.trace.trace_space` (the angular trace, the space of
  :class:`~orpheus.transport.fields.angular_boundary_flux.AngularBoundaryFlux`) or
  :func:`~orpheus.numerics.trace.hemispheric_trace` (the diffusion trace). The inflow / outflow directional partition is the
  :class:`~orpheus.numerics.tangential.HalfRange` of a face, which the holder
  :class:`~orpheus.sn.mesh.method_space.SNMethodSpace` pairs with the face's summand. The theory is :ref:`bc-trace-structure`.
* the **interior** face cochain :math:`C^1_{\rm int}` — through S6.4
  the typed ``InteriorFaceSpace`` (the trace space *minus*
  the signed projection; flux-only, axis-parametric) carrying
  ``WavefrontFlux``; RETIRED at S6.4(f) when the walk re-layering
  dissolved the type's boundary algebra into the shared octant frame.
  The cochain concept's live realizations are the rolling front
  (``_MovingFrontier``) and the per-octant full-cochain buffers
  (``FullFieldWavefront._octant_face_cochain``).

Together the boundary and interior cochains biproduct-decompose the
full face cochain
:math:`C^1 = C^1_{\rm int} \oplus C^1_\partial` (Issue #205 Phase 5).
The full cochain frame, the :math:`\iota_*` / :math:`\iota^*` trace
operators, the flux-only-single-role rationale, and the succession
history are documented at :ref:`wavefront-flux-cochain` (theory page).
