.. _operator-algebra:

=============================
Operator Algebra Architecture
=============================

ORPHEUS' transport, eigenvalue, and Krylov solvers all act on a flux
distribution :math:`\psi` by composing a small set of linear operators,
each with a **distinct intrinsic mathematical type**:

- **collision** :math:`C = M[\sigma_t]` — a *multiplication operator*
  (diagonal; pointwise multiplication by the total cross section);
- the two **collision gains** :math:`S = R\circ\Lambda_S\circ M`
  (scattering) and :math:`N_{2n} = R\circ\Lambda_{2n}\circ M` (the
  :math:`(n,2n)` emission), and **fission**
  :math:`F = |\chi\rangle\langle\nu\Sigma_f|` — *integral kernels*
  (nonlocal: a collision gain redistributes in angle, fission is the
  rank-1 emission dyad);
- **streaming** :math:`L = \hat\Omega\cdot\nabla` and the **boundary
  law** :math:`B` — the leakage and its trace closure.

They compose into the **within-group transport operator**

.. (vv-status rationale) The governing within-group composition
   A = L+C−S−N_2n−B — the loss operator. Definitional identity; the
   assembled composite is exercised by build_within_group_system and
   the fixed-source / eigenvalue suites, matching the sentineled
   operator-fixed-source / operator-eigenvalue siblings.
.. vv-status: operator-within-group-composition documented

.. math::
   :label: operator-within-group-composition

   A \;=\; L + C - S - N_{2n} - B ,

posed either as an eigenvalue problem :math:`A\psi = \tfrac{1}{k}F\psi`
or a fixed-source problem :math:`A\psi = q`. Here :math:`A` is the
**loss operator** — removal and leakage net of the within-group gains —
against the fission **gain** :math:`F`. The realized boundary operator :math:`B` is a
**first-class sibling** (not folded into :math:`L`), and :math:`F` sits
on the **right-hand side** — never inside :math:`A`. The invertible
sub-composite :math:`L+C` — streaming leakage plus total collision — has
the transport **sweep** as its exact inverse; :math:`S`, :math:`N_{2n}`
and :math:`B` are the within-group gains the outer iteration lags.

.. _operator-algebra-two-gains:

**Two collision gains, and where a method may fuse them.** Since #426
step 2 (2026-09-04) :math:`S` and :math:`N_{2n}` are two **instances of
one binding** — the same faces, the same arms, the same transposes —
differing in the yield inside the middle factor
(:math:`\Lambda_c = y_c \sum_\ell P_\ell \otimes \Sigma_{c,\ell}` with
:math:`y_S = 1`, :math:`y_{2n} = 2`) and in the channel's own Legendre
stack, and in nothing else (:ref:`scattering-binding-cs4c`). **So every
statement this page derives for** :math:`S` **holds for** :math:`N_{2n}`
**with** :math:`y = 2`, and the pages below do not re-derive it. What is
*not* shared is the **grouping**, which each method chooses at its own
composition site, because the channel's bundling is context-dependent
(with :math:`S` when scattering anisotropy is the interesting axis, with
:math:`F` when production accounting is) and a context-dependent
bundling must not be decided at the operator level:

- the S\ :sub:`N` solver keeps the two terms **separate** —
  ``A_AA = LC - S - N2N - B_a`` in
  :func:`~orpheus.sn.coupled_system.build_within_group_system`, i.e.
  :eq:`operator-within-group-composition` verbatim;
- the 1-D **diffusion** solver **sums** the two isotropic energy leaves
  into one :math:`S` before composing
  (``IsotropicScattering.from_material_xs(...) + IsotropicN2N.from_material_xs(...)``
  in :class:`~orpheus.diffusion.solver.DiffusionSolver`), so its loss
  genuinely *is* :math:`A_{\rm diff} = L + C - S - B` with no separate
  :math:`N_{2n}` term — a solver-side
  :class:`~orpheus.numerics.operator.OperatorSum` grouping of the same
  two members, not a different member list.

A four-term :math:`A = L + C - S - B` elsewhere in the corpus is
therefore one of exactly two things: a **fused** composition like
diffusion's, or a page whose fixtures carry
:math:`\Sigma_{2n} \equiv 0`. Where it is neither, it is a bug.

.. implements:: operator-within-group-composition
   :by: orpheus.sn.coupled_system.build_within_group_system

   **Implemented by** the one production spelling of the composition.
   The assembled System-A diagonal block is
   ``A_AA = LC - S - N2N - B_a`` over
   ``LC = build_streaming_collision(problem, mat_xs)`` — i.e. :math:`A =
   L+C-S-N_{2n}-B` written as operator arithmetic, with :math:`B` a
   first-class
   sibling rather than something folded into :math:`L`. The same function
   returns the :class:`~orpheus.sn.coupled_system.WithinGroupSystem` record
   carrying that loss together with the bound leaves it is the signed sum
   of and the posed production :math:`F`
   (:ref:`coupled-block-operator`), so every SN within-group solve — SI
   and Krylov, fixed-source and eigenvalue — reads :math:`A` from here and
   there is no second assembly to drift against.  Since 2026-09-13 the
   claim is stronger than "one spelling": the builder has exactly ONE
   call site, the :func:`~functools.cached_property`
   :attr:`SNProblem.system <orpheus.sn.problem.SNProblem.system>`,
   so there is no second *build* either — ``[M]`` a counting spy over one
   forward eigenvalue solve read the outer-iteration count before that
   change and reads **1** after it
   (:ref:`sn-the-problem-poses-its-pencil`).  The splitting
   :math:`A = M - N` each driver runs is a Strategy value labelled from
   those leaves, not a member of the record
   (:ref:`sn-splitting-is-a-strategy-value`).

The :mod:`orpheus.numerics.operator` module installs these as a uniform
*matrix-free* algebra, so the eigenvalue, fixed-source, and
preconditioned-Krylov code consumes any method (S\ :sub:`N` / MoC / CP /
diffusion) without knowing which transport discretisation lives
underneath. This page is that algebra's reference: the intrinsic type of
each operator, the composition laws, the invertible :math:`L+C` and its
:term:`sweep`, and how a method extends the shared operators (S\ :sub:`N`
expands :math:`S` for anisotropy).

.. contents::
   :local:
   :depth: 2


Key Facts
=========

- **The realized boundary operator** :math:`B` **is a first-class sibling
  operator** (Issue #208): the within-group transport
  operator is :math:`A = L + C - S - N_{2n} - B` on the **two-block** transport
  state :math:`V = V_{\rm bulk} \oplus V_{\rm boundary}` (the bulk
  :term:`angular flux` :math:`\oplus` a single boundary trace — inflow and
  outflow fold into one :class:`~orpheus.transport.fields.angular_boundary_flux.AngularBoundaryFlux`),
  posed :math:`A\psi = \tfrac{1}{k}F\psi` or :math:`A\psi = q`. The
  fission gain :math:`F` **never enters** :math:`A` — it is applied on
  the right-hand side and divided by :math:`k` at the eigenvalue layer.
  The boundary reflection is **no longer re-applied inside the streaming
  sweep** (the deleted "keystone"); it is delivered as the off-diagonal
  :math:`-B` coupling, and the outer Krylov / SI loop drives the
  boundary-consistency residual to zero. See :ref:`bc-extraction`.

- **Every operator's** ``.apply`` **output boundary is a**
  :class:`~orpheus.transport.fields.angular_boundary_source_sink.AngularBoundarySourceSink`
  (Issue #208), completing
  the boundary half of the operator-output "dimensional-sin" carve (the
  bulk half — ``.apply.bulk`` →
  :class:`~orpheus.transport.fields.angular_source_sink.AngularSourceSink`).
  The governing principle: an operator output
  is :math:`A\psi` — a **source/sink**, NOT a residual; the residual
  arises ONLY from an explicit :meth:`~orpheus.transport.residuals.angular_boundary_residual.AngularBoundaryResidual.from_balance`
  of the output against a source. The completed boundary role grid
  mirrors the bulk:
  :math:`\texttt{.apply} \to \texttt{AngularBoundarySourceSink}`,
  :math:`\texttt{.solve} \to \texttt{AngularBoundaryFlux}`,
  :math:`\texttt{from\_balance} \to \texttt{AngularBoundaryResidual}`. See
  :ref:`bc-extraction-operator-output-typing`.

- **Flux lives in the positive cone** :math:`K` **of an ordered vector
  space** :math:`V`\ **; a flux difference is the same type, signed, and**
  ``flux + flux`` **is legal** (Issue #331; campaign-1 CS3). The flux
  states :class:`~orpheus.transport.fields.angular_flux.AngularFlux` /
  :class:`~orpheus.transport.fields.scalar_flux.ScalarFlux` /
  :class:`~orpheus.transport.fields.harmonic_moment_flux.HarmonicMomentFlux`
  / :class:`~orpheus.transport.fields.angular_boundary_flux.AngularBoundaryFlux` live in
  the **positive cone** :math:`K` of an ordered **vector space**
  :math:`V`. ``flux + flux`` is legal (superposition is a theorem of the
  linear operator), the source-iteration increment
  :math:`\Delta\psi = \psi^{(i)} - \psi^{(i-1)}` is the **same** leaf
  type carrying a signed value, and cone membership is an element
  **predicate** (:meth:`Field.cone_violations
  <orpheus.numerics.field.Field.cone_violations>`), never a constructor
  invariant — diamond difference does not preserve :math:`K`, so a
  :math:`\psi\ge0` type would refuse production output. What "fluxes of
  different problems don't mix" really enforces is the **fiber** — class
  identity plus space CONTENT equality on :meth:`Field._check_partner
  <orpheus.numerics.field.Field._check_partner>` (the mesh-object tier
  it carried at CS3 retired at CS4b S3;
  :ref:`cone-fiber-discipline`) — and the iterate
  diagnostics that a state structurally cannot carry live on the
  **iteration record**
  (:attr:`IterationRecord.increment_norms
  <orpheus.numerics.convergence.IterationRecord.increment_norms>`, from
  which :math:`\rho` and the :math:`c\to1` true-error estimate derive).
  The equation residual :math:`r = (L+C-S-N_{2n}-B)\psi - q` is typed via
  :func:`~orpheus.sn.solver.evaluate_residual` (the box-7 consumer of
  the previously-unconsumed ``from_balance`` mint). See
  :ref:`cone-typed-field-algebra`.

  ⛔ Until 2026-08-19 this bullet read *"flux states are an* **affine
  space** :math:`\mathbb{A}` *over a difference vector space* :math:`V`
  *… so* ``flux + flux`` *raises"*. That ontology was overturned at
  campaign-1 CS3; the six-argument adjudication and the retired design
  are at :ref:`cone-overturn-adjudication` and
  :ref:`cone-the-overturned-affine-design`.

- **The carriers form a** :math:`(\text{Representation} \times
  \text{Role})` **double category, and the operator algebra traverses
  it**. A carrier is a cell
  :math:`(\text{Representation}, \text{Role})`: **Representation**
  :math:`\in \{\text{Angular}, \text{Moment}, \text{Scalar},
  \text{Trace}\}` sets the array shape and carries the change-of-basis
  (the Frame); **Role** :math:`\in \{\text{Flux}, \text{Source},
  \text{Residual}\}` sets the arithmetic interface (the units the
  class-identity gate reads, and the cross-class containment injection
  the Source role owns). The **horizontal** 1-morphisms are the
  representation-changing frame faces :math:`M`/:math:`R` (role-generic —
  a base change that fixes the fiber); the **vertical** 1-morphisms are
  the role-changing cross sections :math:`C`/:math:`\Lambda`/:math:`F`
  (representation-generic — the role change *is* the cross-section
  physics); **scattering** :math:`S = \tfrac{1}{W}(R\circ\Lambda\circ M)
  = \texttt{conjugate}(\texttt{frame}, \Lambda)` is the **2-cell**, the vertical
  :math:`\Lambda` conjugated by the horizontal adjoint pair, and the
  bit-identical windowed-vs-full crosscheck is its **interchange-law
  coherence witness**. **A grid cell IS an operator's** ``(Domain,
  Codomain)``:
  :class:`~orpheus.numerics.operator.LinearOperator` ``[Domain,
  Codomain]`` is the typed grid traversal — the parametrization belongs
  on the *operator*, not the carrier, because a fully-typed
  ``Carrier[Representation, Role]`` is **structurally impossible** (Role
  changes ``__add__`` ⟹ Role must be a class; Representation changes
  shape ⟹ Representation must be a class; a parameterized carrier would
  break the runtime units gate via generic erasure). The flat
  multiple-inheritance leaves ``AngularFlux(AngularField)`` /
  ``CrossSectionField(CoefficientRole, ScalarField)`` are
  therefore the **unique principled normal form**, not a compromise. See
  :ref:`carrier-grid-double-category` and
  :ref:`carrier-grid-flat-leaf-normal-form`.

- **The interior cell-face angular fluxes are a 1-cochain**
  :math:`C^1_{\rm int}` (Issue #208): the 2-D wavefront sweep and matvec no
  longer carry raw ephemeral ``psi_x`` / ``psi_y`` numpy arrays. The
  interior 1-cochain :math:`C^1_{\rm int}` and the boundary trace
  :class:`~orpheus.transport.fields.angular_boundary_flux.AngularBoundaryFlux`
  (the boundary 1-cochain :math:`C^1_\partial`) **biproduct-decompose
  the full face cochain** :math:`C^1 = C^1_{\rm int} \oplus
  C^1_\partial` — the :math:`V_{\rm bulk} \oplus V_{\rm boundary}`
  shape of :eq:`bc-extraction-direct-sum-state` one locus down, at the
  *face* level. The seed/absorb the sweep applies are the typed trace
  operators :math:`\iota_*` / :math:`\iota^*`, with the "absorption =
  identity" fact the provable biproduct law :math:`\iota^* \circ
  \iota_* = \mathrm{id}`. The dedicated ``WavefrontFlux`` carrier was
  **retired** (#222): the cochain now lives in the rolling
  front (``_MovingFrontier``) and the full-cochain oracle history
  (``_octant_face_cochain``). See :ref:`wavefront-flux-cochain` for the
  succession.

- **The 2-D Cartesian SI iterate lives in moment space** — the
  within-group source-iteration fixed point
  :math:`\psi_{k+1} = (L{+}C)^{-1}(S\psi_k + B\psi_k + q)` consumes
  :math:`\psi` only through its flux moments :math:`\phi_\ell^m =
  (M\psi)_\ell^m`, so the *persistent* iterate is held as the moment
  tensor :class:`~orpheus.transport.fields.harmonic_moment_flux.HarmonicMomentFlux`
  (:math:`N \to (L{+}1)(2L{+}1)`, measured **18.3×** shrink at
  :math:`N=110`, :math:`L=1`) rather than the full :term:`per-ordinate <ordinate>`
  :class:`~orpheus.transport.fields.angular_flux.AngularFlux`. The
  source is **bit-identical** (the moment arm of
  :meth:`ScatteringOperator.apply <orpheus.transport.operators.scattering.ScatteringOperator.apply>`
  shares the :math:`R\,\Lambda` reconstruction with the full-angular
  arm); only the SI convergence test moves to the moment :math:`L^2`
  (principled-equivalence). 2-D Cartesian only (curvilinear's
  Morel–Montry Carlson seed reads the per-ordinate iterate; Krylov
  iterates the full bulk). Interior-bulk only — the trace
  :math:`C^1_\partial` stays un-reduced. See :ref:`sn-angular-windowing`.

- **2-D Cartesian eigenvalue problems solve via BOTH inner solvers**
  (Issue #208): the
  source-iteration inner
  (:meth:`SNSolver._solve_source_iteration <orpheus.sn.solver.SNSolver._solve_source_iteration>`,
  the :func:`~orpheus.sn.solver.solve_sn` default for *every* geometry)
  AND the Krylov inner
  (:meth:`SNSolver._solve_krylov <orpheus.sn.solver.SNSolver._solve_krylov>`).
  The SI inner is the **geometry-agnostic structural twin** of Krylov:
  identical composite RHS, identical loss decomposition (the invertible
  resolvent :math:`L + C` plus the three lagged coupling gains — the two
  bulk collision gains :math:`S` and :math:`N_{2n}` and the trace
  boundary reflection :math:`B` —
  delivered to the **variadic** driver per :ref:`bc-extraction-variadic-driver`;
  zero within-group fission), identical angular reduction — differing
  **only** in the iteration driver. The reflective coupling rides the **bare** 2-D
  sweep via the sibling :math:`-B` on the natively four-face
  (``xmin`` / ``xmax`` / ``ymin`` / ``ymax``)
  :class:`~orpheus.sn.operators.boundary.SNBoundaryOperator` — the same
  operator the 2-D Krylov path uses. The legacy "B1'' face block"
  (never a code symbol; a 1-D boundary-closure *name*) is retired. See
  :ref:`bc-extraction-2d-si-krylov-twin`.

- The transport eigenvalue and fixed-source problems share **one**
  operator algebra: they differ only in what sits on the right of the
  within-group transport operator :math:`A = L + C - S - N_{2n} - B`.

  .. (vv-status rationale) The within-group fixed-source form
     A ψ = q, A = L+C-S-N_2n-B. Verified by the operator-algebra assembly
     (build_within_group_system) and the fixed-source solver suites.
  .. vv-status: operator-fixed-source documented

  .. math::
     :label: operator-fixed-source

     A\,\psi \;=\; q
     \qquad \text{(fixed source)}

  .. implements:: operator-fixed-source
     :by: orpheus.sn.solver.SNSolver._solve_source_iteration

     **Implemented by** the source-iteration within-group arm — one of
     the two realizations that *pose* :math:`A\psi = q`. Its own docstring
     carries the posing verbatim: :math:`A = L+C`, :math:`S = \tfrac{1}{W}\,
     \text{full multi-group scatter}`, :math:`F = 0_{\rm wg}`, with the
     external source on the right as ``q_ext_composite``. A posing equation is
     implemented by the code that **assembles the two sides**, so the
     method-agnostic drivers
     (:meth:`SourceIteration.solve <orpheus.numerics.iteration.SourceIteration.solve>`,
     the Krylov acceleration) and the three-line dispatcher
     :meth:`~orpheus.sn.solver.SNSolver.solve_fixed_source` are consumers, not
     implementers — they solve :math:`(A - \sum\text{gains})\psi = q` without
     knowing what the leaves are.

  .. implements:: operator-fixed-source
     :by: orpheus.sn.solver.SNSolver._solve_krylov

     **Implemented by** the Krylov within-group arm, the structural twin
     of the SI arm: the same
     :func:`~orpheus.sn.coupled_system.build_within_group_system` call, the
     same implicit operator plus explicit lagged gains, the same
     ``q_ext_composite`` on the right — differing **only** in the iteration
     driver. If the posing were wrong, both arms would assemble the wrong
     problem directly, which is exactly the test for an implementer.

  .. (vv-status rationale) The k-eigenvalue form A ψ = (1/k) F ψ,
     A = L+C-S-N_2n-B, with F the right-hand-side fission gain. Verified by
     the eigenvalue engines (power iteration and K = A⁻¹F) against the
     closed-form k∞ oracle.
  .. vv-status: operator-eigenvalue documented

  .. math::
     :label: operator-eigenvalue

     A\,\psi \;=\; \tfrac{1}{k}\,F\,\psi
     \qquad \text{(eigenvalue)}

  .. implements:: operator-eigenvalue
     :by: orpheus.sn.solver.SNSolver.compute_fission_source

     **Implemented by** the :math:`\tfrac{1}{k}F\psi` right-hand side —
     which is the *only* thing distinguishing this equation from
     :eq:`operator-fixed-source` ("they differ only in what sits on the
     right"). The body is literally
     ``self.problem.fission.isotropic_energy.apply(φ) / keff``: the
     :math:`1/k` division stays at the solver level precisely because
     :math:`F` is a **linear** operator and the eigenvalue scaling is not part
     of it.

     ⭐ **The operand is the Problem's, not the solver's** (since
     2026-09-13 — the consumers campaign's step 2). It reads
     :attr:`SNProblem.fission <orpheus.sn.problem.SNProblem.fission>`,
     the ONE composite :math:`F` the hub mints, at its derived energy
     face; the adjoint entry daggers the *same* object. Until then the
     forward solver held its own ``fission_op`` — an
     :class:`~orpheus.transport.operators.isotropic_transfer.IsotropicFission`
     minted in ``__init__`` — while the adjoint minted a second
     :math:`F` on a different space, so the two sides of one pencil were
     two objects and :math:`F_{\rm adjoint} = F^{\dagger}` was not
     statable. The re-homing is bit-identical (``[M]`` ``array_equal``
     on 200/200 seeds); the full account is
     :ref:`sn-one-fission-per-problem`.

  .. implements:: operator-eigenvalue
     :by: orpheus.numerics.iteration.KEigenvalue.compute_fission_source

     **Implemented by** the same right-hand side at the operator-triple
     layer, ``self.F.apply(flux_distribution) / keff`` — the k-posing's
     eigen-operator :math:`M = F`. Two postings of one equation, one per
     tier.

  Both are built from operator addition, subtraction, scalar
  multiplication, and composition (``+``, ``-``, ``*``, ``@``) acting on
  :class:`~orpheus.numerics.operator.LinearOperator` instances; the
  fission gain :math:`F` is applied on the right and never enters
  :math:`A`.

- **The eigenvalue problem is layered into four tiers — leaves,
  posing, resolvent, algorithm**. The canonical **standard form** is the generalized
  eigenproblem :math:`A_{\rm loss}\,\psi = \lambda\,M\,\psi`, whose
  power-method realization is the dominant eigenpair of the
  **resolvent** :math:`A_{\rm loss}^{-1} M`. The **k-eigenvalue** row
  is :math:`A_{\rm loss} = L+C-S-N_{2n}-B`, :math:`M = F`, :math:`k = \mu`;
  the :math:`\alpha`-eigenvalue, adjoint, and transient rows are
  **documented future seams**.
  :func:`~orpheus.numerics.eigenvalue.power_iteration` is the
  **canonical Layer-4 algorithm** (NOT deprecated — it is the *more
  general* layer, binding the resolvent late through the opaque
  :class:`~orpheus.numerics.eigenvalue.EigenvalueSolver` Protocol so it
  admits monolithic-matrix resolvents that have no :math:`(A,S,F)`
  triple);
  :class:`~orpheus.numerics.iteration.KEigenvalue` is the
  operator-triple realization that *delegates* its loop to it (one
  loop in the codebase, Cardinal Rule 2). See
  :ref:`eigenvalue-posing`.

- **The Hilbert adjoint** ``op.H`` **is the metric-correct G-adjoint**
  :math:`A^{\dagger} = G^{-1} A^{\mathsf T} G`, NOT the Euclidean transpose. For the SN composite the
  metric :math:`G` is **block-diagonal** on :math:`V_{\rm
  bulk}\oplus V_{\rm trace}`: bulk :math:`V_{\rm cell}\,w_n` (phase-space
  measure) :math:`\oplus` trace :math:`|\Omega\cdot\hat n_f|\,w_n\,A_f`
  (partial-current surface measure, pseudo-inverted on the singular
  tangential ordinates). The carrier is
  :class:`~orpheus.numerics.direct_sum.DirectSumSpace`;
  ``L``/``C``/``S``/``N2n``/``F``/``B`` all carry it so the
  within-group :class:`~orpheus.numerics.operator.OperatorSum` guard
  VALIDATES the composition, and — because every loss leaf carries the
  composite metric — the adjoint is applied **once at the op level**
  (the ``AdjointOperator`` wrapper reads :math:`G` off the composite
  domain) and is never metric-blind. Any non-adjointable operand still
  makes its composite non-adjointable, so the recursive
  :attr:`~orpheus.numerics.operator.LinearOperator.is_adjointable`
  reports ``False`` and ``.H`` *raises*
  :class:`~orpheus.numerics.operator.MissingAdjoint` **eagerly at
  construction**, never silently goes Euclidean. ``is_adjointable``
  answers only whether a Euclidean transpose is coded (it gates
  ``.dual()``); ``.H`` also needs both ends to give Riesz legs,
  :func:`~orpheus.numerics.operator.posed` (both ends declared spaces,
  primal or dual, since a dual space carries the inverse form
  :math:`G^{+}`; or the operator is metric-free), and exists iff both
  hold. See
  :ref:`g-adjoint` and :ref:`operator-adjoint-two-questions`.

- The :class:`~orpheus.numerics.operator.LinearOperator` Protocol
  carries one mandatory method (``apply``) and, per optional axis
  (inverse, adjoint, and **assembly**,
  :ref:`operator-algebra-assembly-axis`), a **three-layer structural
  surface** (#226): a runtime **predicate**
  (:attr:`~orpheus.numerics.operator.LinearOperator.is_invertible` /
  :attr:`~orpheus.numerics.operator.LinearOperator.is_adjointable` /
  :attr:`~orpheus.numerics.operator.LinearOperator.is_assemblable`), an
  **operator-returning method** (``inverse()`` per-class /
  :attr:`~orpheus.numerics.operator.LinearOperator.H` on the base /
  the functor :func:`~orpheus.numerics.assembled_operator.assemble` →
  :class:`~orpheus.numerics.assembled_operator.SparseAssembledOperator`),
  and a **realization verb** (``solve`` / ``apply_transpose`` /
  ``assembled_matrix``) present only where a native realization exists —
  each axis refusing eagerly via its own ``TypeError`` sibling
  (:class:`~orpheus.numerics.operator.NotInvertible` /
  :class:`~orpheus.numerics.operator.MissingAdjoint` /
  :class:`~orpheus.numerics.assembled_operator.MissingAssembly`). The
  assembly axis is the one whose map and refusal live downstream of the
  algebra: :mod:`orpheus.numerics.operator` states only the predicate, and
  the functor, its laws, the narrowing Protocol, the bridge and the refusal
  are :mod:`orpheus.numerics.assembled_operator`'s. The stringly-typed
  ``capabilities: frozenset[str]`` advertisement it replaced (``CAP_*``
  tags + ``MissingCapability``) is **retired** — the surface itself is
  now the single source of truth (:ref:`capability-set-semantics`).

- **SN array-storage convention** for every operator leaf
  (:class:`~orpheus.sn.operators.streaming.StreamingOperator`, the collision
  multiplier :math:`C = M[\sigma_t]`
  (:class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`),
  :class:`~orpheus.transport.operators.scattering.ScatteringOperator`,
  :class:`~orpheus.transport.operators.fission.FissionOperator`): the
  ``apply(psi) -> psi'`` contract consumes and returns
  ``psi.shape == (N, ng, nx, ny)`` for angular flux,
  ``phi.shape == (ng, nx, ny)`` for :term:`scalar flux`.  The canonical
  statement with derivation and migration history lives at
  :ref:`theory-sn-index-convention`.

- The **operator surface itself** is the single source of truth for
  what an operator can do — a method exists (or is refused) exactly
  where the ability does, with no parallel string registry that could
  drift. Composition primitives compute their own
  :attr:`~orpheus.numerics.operator.LinearOperator.is_invertible` /
  :attr:`~orpheus.numerics.operator.LinearOperator.is_adjointable`
  recursively from the operands; mismatches fail at composition time,
  NEVER mid-iteration — an ``apply`` mismatch raises ``TypeError``
  eagerly, a non-adjointable or unposed ``.H`` raises
  :class:`~orpheus.numerics.operator.MissingAdjoint` at construction,
  and a value-dependent ``inverse()`` raises
  :class:`~orpheus.numerics.operator.NotInvertible` before any inverse
  object exists.

- **The curvilinear ψ½ ray is System B of a 2×2 coupled block operator**
  (GH #280/#282). The within-group
  augmented S\ :sub:`N` problem is posed as
  :math:`\bigl[\begin{smallmatrix} A_{AA} & A_{AB} \\ A_{BA} & A_{BB}
  \end{smallmatrix}\bigr]\bigl[\begin{smallmatrix} \psi_A \\ \psi_B
  \end{smallmatrix}\bigr] = \bigl[\begin{smallmatrix} q_A \\ q_B
  \end{smallmatrix}\bigr]` over **System A** (the transport
  :class:`~orpheus.transport.full_field.FullField`) and **System B** (the
  ψ½ radial-characteristic ray, its own
  :class:`~orpheus.transport.radial_characteristic_field.RadialCharacteristicField`
  closed by a two-point BVP). The four blocks are named operators in
  :mod:`orpheus.sn.operators.radial_characteristic` — the seed
  :math:`A_{AB}` (σ-independent), the emission
  :math:`A_{BA} = \mathrm{Fold}\circ K_{\rm iso}\circ\int d\mu`, the
  radial march :math:`A_{BB}` (its direct Carlson solve IS the inverse) —
  assembled by the N-general
  :class:`~orpheus.numerics.coupled_system.CoupledOperator` machinery. The
  one production spelling is
  :func:`~orpheus.sn.coupled_system.build_within_group_system`, which
  returns the :class:`~orpheus.sn.coupled_system.WithinGroupSystem` record
  carrying that loss and its leaves; the splitting :math:`A = M - N` the
  drivers run is derived from them by a
  :class:`~orpheus.sn.splitting.Splitting` value
  (:ref:`sn-splitting-is-a-strategy-value`), which on this arm places each
  labelled term into the block grid by its own ends: the resolvent
  :math:`M = \bigl[\begin{smallmatrix} L+C & \text{Seeding} \\ \mathbf 0
  & A_{BB}\end{smallmatrix}\bigr]` solves block-triangular (System B
  first), the emission gain rides :math:`N` (lagged). Presence is
  **structural** (R12a — System B exists iff the Problem carries a ray; a
  mismatched composite is unconstructable). The stop is the ρ-honest
  free-identity residual with a driver-level lag-death
  :class:`~orpheus.sn.solver.ConvergenceClaimError`. See
  :ref:`coupled-block-operator`.


Definitions
===========

The three primitive actions on a flux vector :math:`\psi`:

.. (vv-status rationale) Phase 0 stub label for the ``apply`` primitive
   action. Verified at the protocol level by
   ``tests/gates/numerics/test_operator.py`` (foundation-tagged software
   invariants); a per-solver Phase-1 test will check that each
   solver's ``L.apply(x)`` matches its legacy path bit-for-bit.
.. vv-status: operator-apply documented

.. math::
   :label: operator-apply

   \texttt{apply} \;:\; x \;\mapsto\; L\,x

.. implements:: operator-apply
   :by: orpheus.numerics.operator.LinearOperator.apply

   **Implemented by** the Protocol's own declaration of the verb, whose
   docstring *is* this equation. ``apply`` is the one **mandatory** member
   of :class:`~orpheus.numerics.operator.LinearOperator` — by the
   base-hosting rule below, a method lives on the base exactly when a
   universal realization exists — so the declaration site and the equation
   coincide. The concrete overrides implement their **own** equations
   (:eq:`diagonal-operator-action`, :eq:`multiplication-operator-action`,
   :eq:`tensor-product-action`, :eq:`inverse-as-operator`), not this one.

.. (vv-status rationale) Phase 0 stub label for the ``solve``
   primitive action — the algorithmic dual of ``apply``, NOT the
   matrix inverse. Verified at the protocol level by
   ``tests/gates/numerics/test_operator.py``; per-solver verification is
   queued for the BiCGSTAB-consumer migration (Issue 15).
.. vv-status: operator-solve documented

.. math::
   :label: operator-solve

   \texttt{solve} \;:\; b \;\mapsto\; L^{-1}\,b
   \quad \text{(the algorithmic dual of } \texttt{apply}\text{)}


.. no-implementation:: operator-solve
   :kind: definition

   **Nothing implements this**, and the page already says why 20 lines up:
   *"no universal realization exists — so the declaration site and the
   equation coincide. The concrete overrides implement their own equations
   … not this one."* ``solve`` is a verb the Protocol declares; every
   concrete solver implements its OWN equation
   (:eq:`diagonal-operator-action`, :eq:`inverse-as-operator`, …). A
   declaration here would have to name one of them, which would assert that
   that solver *is* the definition of the verb.

.. (vv-status rationale) Phase 0 stub label for the
   ``apply_transpose`` primitive action. Verified at the protocol
   level by ``tests/gates/numerics/test_operator.py``; per-solver adjoint
   sensitivity tests are queued for the sensitivity track (Issue 17).
.. vv-status: operator-apply-transpose documented

.. math::
   :label: operator-apply-transpose

   \texttt{apply\_transpose} \;:\; x \;\mapsto\; L^{T}\,x

.. implements:: operator-apply-transpose
   :by: orpheus.numerics.operator.SupportsAdjoint.apply_transpose

   **Implemented by** the algebra's single declaration of the raw
   **Euclidean** transpose verb. Unlike ``apply`` it is *not* base-hosted —
   no universal realization exists — so it lives on the narrowing Protocol
   :class:`~orpheus.numerics.operator.SupportsAdjoint`, and that member is
   this equation's declaration site.

   ⚠ Read the equation as written: this is :math:`L^{\mathsf T}`, the
   Euclidean transpose. The **metric Hilbert adjoint** reached through
   ``op.H`` is the different object :math:`A^{\dagger} = G^{-1}A^{\mathsf
   T}G` (:ref:`g-adjoint`), and ``apply_transpose`` is the raw ingredient
   the ``AdjointOperator`` wrapper conjugates — never the adjoint itself.

The dual relationship in :eq:`operator-solve` is **algorithmic**, not
matrix-theoretic: ``solve(L, b)`` returns whatever vector the
operator's solve algorithm produces such that
``apply(solve(b)) ≈ b`` to working precision. For a sparse direct
factorisation this is the matrix inverse; for an iterative
preconditioned solver it is an approximate inverse; for a
matrix-vector product wrapping BiCGSTAB it is the Krylov approximate
solution. The protocol does NOT require ``apply ∘ solve = I`` exactly
— only that ``solve`` realizes a meaningful approximation. Operators
without an efficient inverse action simply report
:attr:`~orpheus.numerics.operator.LinearOperator.is_invertible`
``= False`` and carry no ``solve`` verb, and downstream code declines
them at composition time (:ref:`capability-set-semantics`).


.. _bound-operator:

The bound operator — an arrow with its two spaces declared
-----------------------------------------------------------

A **bound operator** is a linear operator that carries, from its
construction, the two function spaces it maps between: its **domain**
:math:`V`, the space it consumes, and its **codomain** :math:`W`, the
space it produces,

.. math::

   A : V \to W, \qquad V = \texttt{A.domain},\quad W = \texttt{A.codomain},

each a :class:`~orpheus.numerics.space.FunctionSpace` with its own
metric. An operator whose action is known but whose spaces are not is
**unbound**. This section is the corpus's one definition of the term;
"angular-bound" or "moment-bound" elsewhere means bound with that
domain interior (:ref:`cs4c-ends-select-the-body`).

**Binding is how a law or a kernel becomes an operator.** The objects
the transport equation is made of are declared abstractly: a **law**, a
theorem imposed on the solution (a boundary law, a conservation
statement), or a **kernel**, a datum (a scattering matrix, a fission
spectrum). Realising one for a method on concrete spaces makes it an
operator bound to a domain and a codomain, and only then are its
properties concrete: its adjoint, whether it composes with a neighbour,
which body its action runs. The ruling that states this is the user's,
of 2026-08-04, recorded as the principle of #330 (verbatim, first two
sentences): *"Every operator, bulk or boundary, must know its domain,
codomain and space. Without that binding the adjoint has to be
hand-rolled instead of falling out for free from mathematical
well-posedness."*

**What the binding makes writable.** Three things follow from the two
ends, and none of them can be spelled without them:

#. **The adjoint is a composition, never a second implementation.** The
   Hilbert adjoint of :math:`A : V \to W` is
   :math:`A^{*} = \sharp_V \circ A^{\mathsf T} \circ \flat_W`
   (:eq:`spaces-adjoint-riesz-composition`), and the two Riesz legs are
   the metrics of the two ends (:ref:`spaces-riesz-legs`). ``A.H`` builds
   those legs from ``A.domain`` and ``A.codomain`` at construction, so a
   bound operator's adjoint falls out of its binding, while an unbound
   operator has no Hilbert adjoint at all:
   :class:`~orpheus.numerics.operator.AdjointOperator` refuses it with
   :class:`~orpheus.numerics.operator.MissingAdjoint`. The one exemption
   is the metric-free stratum, the canonical maps (the identity and
   the zero, :class:`~orpheus.numerics.operator.CanonicalMap`) and
   compositions of such, which commute with every metric, so their
   Euclidean transpose is their Hilbert adjoint on any space
   (:attr:`~orpheus.numerics.operator.LinearOperator.is_metric_free_adjoint`).
   A field multiplier commutes only with a diagonal metric, so it is not
   exempt (`#625 <https://github.com/deOliveira-R/ORPHEUS/issues/625>`_,
   :ref:`operator-adjoint-two-questions`).
#. **Composition is type-checked by the ends.** ``A @ B`` requires
   ``A.domain == B.codomain`` and a sum requires its operands' ends to
   agree, and both refuse a mismatch at construction with
   :class:`~orpheus.numerics.operator.IncompatibleOperatorComposition`. Because space identity is
   structural for an axis-built space (:ref:`spaces-the-axis`), two spaces
   of one shape that differ in metric are different ends, and a
   composition across them is refused rather than silently accepted. Both
   checks are skipped for an operand whose end is ``None``, which is one
   more thing an unbound operand silently switches off.
#. **The ends select the body.** An operator bound on composite ends
   admits exactly the full-field carrier and one bound on plain spaces
   exactly the bare array, decided once at construction instead of
   re-parsed at every call (:ref:`heteromorphic-apply-typing`, next).

**What an optional space was, and what replaced it.** Until 2026-08-22
an operator's ends were ``Optional[FunctionSpace]`` defaulting to
``None``, and ``None`` silently meant "assume Euclidean": ``.H`` skipped
both metric factors and returned the bare transpose under the adjoint's
name. #330 measured the exposure at 26 of 54
:class:`~orpheus.numerics.operator.LinearOperator` subclasses inheriting
the ``None`` default (2026-08-04). Since the S4 amendment (2026-08-22)
``domain`` and ``codomain`` are **abstract** on the base, so every class
must answer, in one of four ways, recorded in the base's own docstring:
**bind** (store the spaces at construction); **derive** (compute them
from the operands, as the composers do); **the pointwise law**
(:class:`~orpheus.numerics.operator.PointwiseOperator` members answer
``None`` BY LAW, because they act on whatever space their operand is
in); or a **documented Optional** naming the campaign that owns its
flip, an arm the docstring records as empty since CS4c step 6 item 6.4
(2026-09-07). `[M]` 2026-09-22, by AST over ``orpheus/`` excluding
``derivations/``: 55 classes declare ``domain``, and 9 of them are not
operators (the eight ``Basis`` classes and
:class:`~orpheus.geometry.manifold.ManifoldMap`, whose ``domain`` is a
manifold, a homonym); of the 46 operator-family classes, 18 annotate it
non-``Optional`` and 28 annotate it ``Optional`` (the base itself,
:class:`~orpheus.numerics.operator.PointwiseOperator`, nine composers and
wrappers that derive their ends from operands, and 17 others). An
annotation is the static half only; this census does not say how many of
the 17 return ``None`` at run time, and #330, still open, owns the
question (``scratch/_definitions/round2/domain_census2.py``, which
separates the homonyms).

**Where it is realised.** The contract is the two abstract properties of
:class:`~orpheus.numerics.operator.LinearOperator`. The mechanism that
stores the two ends is
:class:`~orpheus.numerics.operator.StoredEndsOperator`, an abstract
dataclass whose two ends are **keyword-only, mandatory, write-once and
spaces** (a missing end, or an end that is not a
:class:`~orpheus.numerics.space.FunctionSpace`, raises ``TypeError``).
By an AST walk over ``orpheus/`` (control: ``CrossGramInverse`` found) 20
classes are its subclasses: ``TraceRestrictionOperator``,
``PermutationOperator``, ``SparseAssembledOperator``, ``CrossGramInverse``
and ``ZeroMorphism`` of ``numerics/``, and ``BoundOperator`` with the 14
classes of the transport layer under it. Eight classes still hold their ends
by hand, by the same walk: ``OperatorSum`` (its ends are the pair agreed over
everything that entered it; it takes the mechanism in W2b, the unit that
makes *unplaced* a state), ``CoupledOperator`` and
``SystemRestrictionOperator`` (W2b, with the axis operators),
``PartialCurrentOperator`` and ``IsotropicEmissionOperator`` (named in the
ontology chart as second spellings of the axis retraction and section, units
U01 and U11), ``HarmonicAnalysisOperator`` and
``HarmonicReconstructionOperator`` (each tagged ``ELEGANCE-DEBT[ends]``) and
``BulkAnalysisOperator``, which no plan names and whose tag is owed by the
unit that owns its file. The transport layer's concrete base is
:class:`~orpheus.transport.operators.bound_operator.BoundOperator`, a
subclass of it that adds the per-end energy-extent check below.
The ends are keyword-only so that both ends are NAMED at every exact-constructor site,
which makes the domain/codomain swap (the ERR-002 / ERR-076 family, which
type-checks and yields a well-formed *reversed* arrow only a reciprocity
gate would catch) unspellable without a visible mistake; write-once so
that ``op.domain = other`` cannot re-bind an arrow after construction
(a new operator is built with the other end; the dataclass bindings of
the transport layer do it with ``dataclasses.replace``, which re-runs every
admission). The transport subclass also supplies a per-end energy-extent admission,
which the multiplication and isotropic-transfer bindings call (`[M]`
2026-09-22: 3 call sites in 2 modules; the transfer, scattering,
:math:`(n,2n)`, fission and lift bindings do not call it).
`[M]` 2026-09-22, a runtime ``__subclasses__`` walk after importing every
``orpheus.transport.operators`` module: 14 subclasses, among them
:class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`
(:math:`C`), the transfer family behind :math:`S` and :math:`N_{2n}`, the
fission bindings and the lifts
(``scratch/_definitions/bound_probe.py``). The S\ :sub:`N` streaming
operator is not yet one: its ends are derived from the Problem it is
posed on, a recorded transitional state
(:ref:`sn-p49b-operator-poses-with-closures`).

.. _heteromorphic-apply-typing:

Typing the heteromorphic ``apply`` — the ends select the body
--------------------------------------------------------------

The :eq:`operator-apply` contract is nominally an **endomorphism**
``apply(x: V) -> V`` — flux in, flux of the same type out. That is the
honest signature for the streaming, collision, and boundary leaves. The
collision gains are not endomorphisms: a gain reads a flux and emits a
*source/sink* (the §B.5.2 truth), and until 2026-09-04 it could be handed
several different carriers for the same physics — a per-ordinate flux, a
harmonic-moment iterate, a scalar flux, the composite — so its ``apply``
mapped *each input carrier to a distinct output carrier*.

**The current answer is that the question does not arise: the carrier is
a consequence of the binding, decided once at construction.** A bound
operator (:ref:`bound-operator`) is an arrow between two declared spaces
(:eq:`operator-apply`), and those two ends already say what its operand is — so an operator
constructed with composite ends admits exactly the
:class:`~orpheus.transport.full_field.FullField` riding its bound
interior, one bound on plain spaces admits exactly the bare array of its
end's shape, and *which body runs* is fixed at construction rather than
re-decided per call. The two admissions are the family's ONLY carrier
parses (:func:`!orpheus.transport.operators.lift.admit_composite` /
:func:`!admit_array`); everything else is a typed refusal naming the
operator and both spaces.

For the angular gains the selection has a second, sharper coordinate:
the retained flux-analysis face :math:`M \otimes I` has **two ends**, and
the binding's domain interior is one of them — the per-ordinate angular
space it reads, or the harmonic-moment space it writes. Which one it is
selects the interior body (:math:`\phi` by angular integration vs
:math:`\phi` as the :math:`\ell = 0` slot; ``conjugate(frame, ·)`` vs
``reconstruct_after(frame, ·)``; a per-ordinate cotangent vs a moment one).
A third interior is refused. The base that owns this is
:class:`!orpheus.transport.operators.angular_lift.AngularLift`, and the
re-binding verb is ``on_moment_domain()`` — see
:ref:`cs4c-ends-select-the-body`.

`[M]` 2026-09-04, by AST over ``orpheus/transport/operators/``: **0**
``singledispatchmethod`` decorators (was 3, 13 arms), **0** occurrences of
``_apply_impl`` anywhere in ``orpheus/``, and **2** carrier ``isinstance``
tests inside an ``apply`` / ``apply_transpose`` / ``solve`` body (was 12) —
both of them
:meth:`LegendreMomentTransfer.apply <orpheus.transport.operators.transfer.LegendreMomentTransfer.apply>`
and its transpose, the **declared exemption** of ruling R-5 (the typed
moment hatch the minted source-reconstruction face exists for).

``@overload`` survives, and it is now honest
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

What retired is the *dispatcher*, not the typed surface. Three verbs on
:class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`
(``apply`` / ``solve`` / ``apply_transpose``) still carry
:func:`typing.overload` stubs, and so does
:meth:`LegendreMomentTransfer.apply <orpheus.transport.operators.transfer.LegendreMomentTransfer.apply>`.
The difference is what sits underneath them: a **real method with a real
body**, not a ``TYPE_CHECKING`` alias of a dispatcher. The multiplier's
overloads name its two *bindings* — ``FullField -> FullField`` on a
composite binding, ``ndarray -> ndarray`` on a plain one — and the body
branches on a flag frozen in ``__post_init__`` from the DOMAIN, never on
the operand's class. That is the same information the overloads promise,
made a property of the object instead of a property of the call.

.. _pattern-m-history:

⛔ Pattern M — retired 2026-09-04 (CS4c step 5), kept as the record
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Everything below describes the shape the collision gains carried from
#257 S8c until CS4c step 5. It is preserved because the *reasons* the two
obvious spellings fail are still true of any future multi-carrier verb,
and because the question this section parked is now answered.

Python has no native multiple dispatch, and the two stdlib tools each
fell short alone:

* **A raising endomorphism base poisons the type.** The natural
  ``@singledispatchmethod`` shape has a *base* method that raises
  :class:`TypeError` for unregistered carriers. If that base is named
  ``apply`` and inherits the mixin's nominal ``apply(x: V) -> V``, the
  raising body makes pyright infer ``singledispatchmethod[NoReturn]`` —
  so every caller of ``apply`` statically sees ``NoReturn`` (a poison
  type that contaminates downstream inference), and every
  ``@apply.register`` arm errors against the inherited endomorphism
  signature.

* **An** :func:`~typing.overload` **stub cannot carry the body.**
  ``@overload`` is a type-checker fiction erased at runtime: an overload
  signature is *only* a signature, so it can never hold the
  source-assembly math (≈150 lines for scattering). And
  ``@singledispatchmethod`` *does* carry per-carrier bodies with
  automatic routing — its only failing was the homomorphic
  ``singledispatchmethod[_T]`` typing.

**Pattern M** kept ``@singledispatchmethod`` for its routing and bodies
and bolted a typed surface on top: (1) rename the dispatcher ``apply`` →
``_apply_impl`` with an ``-> Any`` base, so each ``@_apply_impl.register``
arm is a bodied, *real-typed* function (e.g. ``def _(self, phi:
ScalarFlux) -> ScalarSourceSink``) that ``.register`` accepts at its
natural indentation; (2) add the typed surface only for the type checker:

.. code-block:: python

   # RETIRED 2026-09-04 — the shape until CS4c step 5.
   if TYPE_CHECKING:
       @overload
       def apply(self, phi: ScalarFlux, /) -> ScalarSourceSink: ...
       @overload
       def apply(self, psi: FullField, /) -> FullField: ...
       # ... one overload per carrier ...
       def apply(self, x: Any, /) -> Any: ...
   else:
       apply = _apply_impl

At runtime the ``else`` branch made the public ``apply`` the **same
object** as the dispatcher — ``Type.__dict__['apply'] is
Type.__dict__['_apply_impl']`` was ``True`` — so runtime was
byte-identical to the untyped version while pyright saw the per-carrier
overloads. Pattern M was chosen over a ``TYPE_CHECKING`` / ``else``
*split* of the whole method (Pattern C — a fully-typed ``apply`` under
``if TYPE_CHECKING`` and the dispatcher under ``else``) on the
master-standard rule ordering: "code reveals intention" (Beck rule 2)
outranks "fewest elements" (rule 4), and Pattern C buried the bulk of the
source-assembly math inside an ``else:`` block.

✅ **The parked question is answered, and neither candidate won.** This
section used to close by parking the deeper *spelling* question — Pattern
M versus a thin ``@overload`` + :keyword:`match` router over shared
primitives — on #261, "to be settled together with the C / F / S core
relocation, because the sharing should dictate the form". The relocation
happened (CS4c steps 3–5: the transfer core, the two role subclasses, the
shared lift base), and it dictated a **third** form. A ``match`` router
is still a per-call parse of the operand; what the sharing actually
revealed is that the operand's kind is not free — it is *implied by the
ends the operator was constructed with*. So the router was not written
thinner; it was deleted, and its decision moved to ``__post_init__``.
The ``psi.bulk`` cast #262 tracked goes with it: the interior is reached
through the admission, which has already proved the space.

⚠ **What this cost, honestly.** The C6 gate
(``tests/gates/sn/operators/test_operators_apply_typed.py``) pinned the alias
identity and a runtime dispatch-parity check on the public ``apply``;
those rows pin a mechanism that no longer exists. Their successor is the
AST no-dispatch census (``tests/gates/transport/test_no_carrier_dispatch.py``,
which states its predicate and declares its carve-outs) plus the
ends-to-body fence in ``tests/gates/transport/test_kernels.py`` — a
per-``(operator, binding kind, carrier)`` matrix whose off-binding cells
are typed refusals. The lexical AST census cannot see a carrier parse one
frame out in a helper; that limitation is stated in the gate itself
rather than left to the reader.


.. _cs4c-ends-select-the-body:

Each binding acts through the body its ends select
----------------------------------------------------

The section above says the carrier follows from the binding. This one
says what that buys, because the payoff is larger than a tidier
signature: **a per-call parse of the operand is a decision the operator
is entitled to have already made**, and making it at construction turns a
class of silent mis-feeds into a construction-time refusal.

The two admissions, and what they refuse
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. list-table:: The transport family's two carrier parses
   :header-rows: 1
   :widths: 20 32 48

   * - Binding
     - Carrier
     - What is refused, naming the operator
   * - **composite** — both ends are
       :class:`~orpheus.numerics.direct_sum.DirectSumSpace`
     - the :class:`~orpheus.transport.full_field.FullField` whose
       interior rides the bound end's interior space (content equality,
       never object identity)
     - a bare array (*"a bare array is the PLAIN binding's carrier"*); a
       typed bulk field outside its composite (*"a typed bulk field
       rides inside a FullField"*); a composite on **another** interior
       — the moment iterate handed to an angular-bound gain, with the
       message naming ``on_moment_domain()``
   * - **plain** — the ends are ordinary
       :class:`~orpheus.numerics.space.FunctionSpace`\ s
     - the bare :class:`numpy.ndarray` of the end's exact shape (the
       model-portable contract every solver family already feeds), and,
       since the user's ruling D1 (``6b4f342e``, 2026-10-30), a typed
       member of the end, compared by content; both through the end's
       parse ``FunctionSpace.coordinates_of``
     - a composite (*"lift the binding onto the composite with
       BulkLift(...)"*) and an operand of neither type (``TypeError``); a
       member of another space (*"… is not a member of …"*) and a wrong
       shape (*"… does not match space.shape … (an element takes the
       exact shape)"*), both ``ValueError``. Until D1 a typed field was
       refused with *"pass ``.values``"*

The plain binding is the energy operators' and the multiplier's
(:class:`~orpheus.transport.operators.isotropic_transfer.IsotropicScattering`,
:class:`~orpheus.transport.operators.isotropic_transfer.IsotropicN2N`,
:class:`~orpheus.transport.operators.isotropic_transfer.IsotropicFission`,
and a hub-free
:class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`);
the composite binding is the angular gains' and of the composite
multiplier. A consumer that holds a composite and wants an energy
binding's action does not get a ``FullField`` arm on the energy binding —
it *lifts* (next subsection). That is ruling **R-4** of the step-5 design
round, and it is what keeps the array carriers where the numerics tier
(:meth:`LinearOperator.as_matrix
<orpheus.numerics.operator.LinearOperator.as_matrix>`,
:class:`~orpheus.numerics.operator.OperatorSum`, ``power_iteration``'s
protocol vector) can reach them without a typed wrapper.

The angular gains' second coordinate: which END of the analysis face
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

An angular gain retains the minted flux-analysis face :math:`M \otimes I`
(:class:`~orpheus.transport.frames.harmonic_frame.HarmonicAnalysisOperator`).
That face is an arrow, so it has two ends, and the binding's domain
interior is required to be one of them:

.. list-table:: Domain interior → interior body, fixed in ``__post_init__``
   :header-rows: 1
   :widths: 22 30 24 24

   * - Domain interior is …
     - the operand IS
     - :math:`\ell = 0` half
     - :math:`\ell \ge 1` half
   * - ``flux_analysis.domain`` — the **angular** end
     - the per-ordinate flux :math:`\psi`
     - :math:`\phi = \int \psi\,d\Omega` (the reaction-rate fast path)
     - the cached kernel :math:`R\,\Lambda_{\ell\ge1}\,M`
   * - ``flux_analysis.codomain`` — the **moment** end
     - already :math:`M\psi` (the 2-D Cartesian windowed iterate)
     - :math:`\phi` = the :math:`\ell = 0` slot (:math:`Y_0^0 = 1`)
     - :math:`R\,\Lambda_{\ell\ge1}` on the typed grid path
       (:math:`M` skipped — re-projecting would double-project)
   * - anything else
     - —
     - :class:`TypeError` at construction
     - :class:`TypeError` at construction

The transposes' cotangents follow the same selection: on the angular end
the cotangent is an
:class:`~orpheus.transport.fields.AngularSourceSink`, on the moment
end a
:class:`~orpheus.transport.fields.HarmonicMomentSourceSink`.

**Why this is not a refactor of a working thing.** Before the step the
windowed SI driver handed a *moment* composite to an operator bound
``(angular, angular)``, which then dispatched on the carrier's class per
call — `[M]` **143 such feeds per windowed solve** on a bit-exact frozen
snapshot. That is a shipped non-endomorphism: the operator's declared
domain and the operand's actual space disagreed, and nothing could say
so, because the arm that handled it was registered on the operator that
did not own that domain. The driver now binds its gains where the
iterate lives (``S.on_moment_domain()``, ``N2N.on_moment_domain()``,
built through :func:`dataclasses.replace` so every admission re-runs),
and the mismatch it used to absorb is a refusal with both spaces in the
message.

⚠ The moment binding is deliberately **not** an endomorphism — its
domain is the moment composite and its codomain the angular composite —
and that is legal here because the windowed loop consumes the gains one
by one; the ``OperatorSum`` ends guard on the within-group
:math:`(L + C) - S - N_{2n} - B` never sees it (that composition is built
from the angular-bound siblings, which are endomorphic on the posed
composite).

`[M]` on a GL8 slab, 2 groups, 20 cells, :math:`P_1` scattering,
200 seeds (``default_rng(s)``, ``s ∈ 0…199``, standard-normal
:math:`\psi`): the angular-bound gain's ``apply`` and its
``on_moment_domain()`` sibling's ``apply`` on :math:`M\psi` agree
**200 / 200 under** ``np.array_equal``, ``max |Δ| = 0.0`` — the two
routes genuinely share :math:`\Lambda` and the frame's :math:`R`. The
committed gate is
``tests/gates/sn/operators/test_scattering_kernel_crosscheck.py``, which runs
the same comparison on a 2-D :math:`P_1` heterogeneous multigroup
fixture and records its own 200-seed sweep.

A bulk action enters the composite by extension by zero
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Every volumetric operator of the algebra — the gains :math:`S`,
:math:`N_{2n}`, :math:`F`, the multiplier :math:`M[f]`, a diffusion
energy binding on its scalar composite — acts on the bulk block alone and
emits **nothing** on the trace. `[M]` that one fact was spelled **nine
times** across four modules before this step (``transfer.py`` 2,
``fission.py`` 2, ``isotropic_transfer.py`` 1,
``multiplication_operator.py`` 4), once per operator per carrier family,
each spelling naming the trace's zero class by hand.

It is now one verb,
:func:`!orpheus.transport.operators.lift.lift_bulk_action`: run the
interior body, emit the zero field of *the operand's own boundary class*
in the requested ROLE. The verb names a role, never a leaf; the leaf
comes from the operand (next subsection). Its assembly twin,
:func:`!embed_bulk_assembly`, embeds a bulk operator's sparse emission in
the composite flat layout ``[bulk C-ravel | trace]`` — index-identity on
the leading block, zero on every trace row and column, entries carried
verbatim — so ``assemble`` composes exactly the way ``apply`` does. The
operator that packages both is
:class:`!orpheus.transport.operators.lift.BulkLift`, and the 1-D
diffusion solver is its consumer: `[M]` **2** production construction
sites, both in ``orpheus/diffusion/solver.py``, lifting
``IsotropicScattering + IsotropicN2N`` and ``IsotropicFission`` from the
mesh's scalar bulk onto the scalar composite so the loss
:math:`L + C - \mathrm{lift}(K_{\rm iso}) - B` composes under the
``OperatorSum`` ends guard and assembles for the exact LU resolvent.

⭐ This was #306 item 2, and the ruling (**R-2**) is that the zero-trace
emission is **blessed**, not transitional. It is the honest composite
action of a bulk-role operator — the extension-by-zero half of the
restriction/extension pair — and the reason it looked like a shim was
that it had nine spellings, not that the mathematics was provisional.
Single-sourcing it is what closed the item.

`[M]` by AST over ``orpheus/transport/operators/``: **0** occurrences of
``AngularBoundarySourceSink.zeros`` / ``…BoundaryFlux.zeros`` — the
boundary leaf is not named in the package at all any more; it is read off
the operand's declaration.

.. _role-partner-declaration:

The carriers declare their role partners — the grid's vertical edge, once
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The verb above says *"emit the zero of the operand's family in the SOURCE
role"* and needs no ``isinstance`` to do it, because the leaves know their
own partner. On the :ref:`(Representation × Role) grid <carrier-grid-census>`
this is the **vertical edge** — flux :math:`\leftrightarrow` source/sink on
one carrier — declared once per pair rather than re-parsed at each operator
that crosses it.

The declaration is a class-statement keyword on the *source/sink* half::

    class AngularSourceSink(AngularField, flux=AngularFlux): ...

and :meth:`!__init_subclass__` registers **both** directions into one
shared mapping, so the map is a bijection *by construction*
(``coding-elegance`` Pattern 4 — the illegal state is unspellable, not
validated): a second source/sink naming an already-partnered flux is a
:class:`TypeError` at **import** time, and neither half can be re-pointed
afterwards. The source/sink side declares because the dependency already
runs that way — the source/sink leaves import the flux leaves for their
named compositions (``from_isotropic``, ``from_balance``) and the flux
leaves import no source/sink. Both halves live in
:mod:`orpheus.transport.fields` (the source/sink leaves were folded in from
the former ``transport/source_sinks`` package at the layer DAG round 3,
which closed the module cycle the two-package split had made), and its
package init imports every leaf, so the map is complete whenever the
package is.

Three consumers, and the third is the one that removes the parses:

* ``role_partner(role)`` — the leaf CLASS playing ``role`` on this leaf's
  carrier. Asking for a leaf's **own** role returns that leaf (the identity
  half), so an operator can name its output role without branching on its
  input's.
* ``role()`` — which half a leaf is.
* ``into_role(role, values, space=…)`` — *"same space, same family fields,
  the other role's class"*, spelled once. The family fields (``L``,
  ``spatial_moments``, …) ride across via :func:`dataclasses.fields`, so a
  new family field is carried without this verb learning its name. `[M]`
  this is the parse the step-5 census counted **12 times** across three
  verbs.

`[M]` 2026-09-04, re-measured 2026-10-22 after the fold, at runtime over
the loaded :mod:`orpheus.transport.fields` +
:mod:`orpheus.transport.residuals` (30 classes on the mixin): **7 declared
pairs**, and **16** carriers with no partner.

.. list-table:: The 7 role pairs (flux ↔ source/sink), enumerated
   :header-rows: 1
   :widths: 50 50

   * - Flux leaf
     - Source/sink leaf
   * - ``AngularFlux``
     - ``AngularSourceSink``
   * - ``ScalarFlux``
     - ``ScalarSourceSink``
   * - ``HarmonicMomentFlux``
     - ``HarmonicMomentSourceSink``
   * - ``AngularBoundaryFlux``
     - ``AngularBoundarySourceSink``
   * - ``ScalarBoundaryFlux``
     - ``ScalarBoundarySourceSink``
   * - ``RadialCharacteristicInteriorFlux``
     - ``RadialCharacteristicInteriorSourceSink``
   * - ``RadialCharacteristicBoundaryFlux``
     - ``RadialCharacteristicBoundarySourceSink``

⚠ **Seven, not five.** The design round enumerated the pairs the operator
tier was known to cross and counted **five**; the roster is a property of
the *carrier* package, not of the operators that traverse it, and the two
ψ½ (radial-characteristic) pairs are real members that no operator in this
step touches. This is the finite-roster rule (``vv-principles`` #31): when
the population is an enumerable shipped set, enumerate it — a ladder or a
"the ones we use" list is a sample wearing a roster's clothes.

The **16 unpaired** carriers are exactly the classes for which a partner
is meaningless, and asking raises a :class:`TypeError` naming them:
the 10 family/locus ABCs (``BulkField``, ``FaceField``, ``AngularField``,
``ScalarField``, ``MomentField``, ``BoundaryField``, and the four typed
boundary/interior bases), the **5 residual leaves** (a residual is the
*defect of a balance* — it is neither half of the flux/source pair, which
is the same argument the grid's ``(Moment, Residual)`` hole rests on), and
``CrossSectionField`` (a coefficient, not a state).

Pure-L streaming + the affine collision split
==============================================

The streaming leaf :math:`L` (:class:`~orpheus.sn.operators.streaming.StreamingOperator`)
computes **pure** :math:`\sigma`-free streaming directly: its ``apply``
is the named :math:`\sigma`-free
:meth:`~orpheus.sn.loss_representation.LossRepresentation.streaming_action`
leaf, the spatial streaming :math:`\Omega\cdot\nabla\psi` plus the
curvilinear angular redistribution, with NO collision diagonal.  The
collision diagonal :math:`C = M[\sigma_t]`
(a :class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`,
the §5.7 multiplier promotion — now literally :math:`C = M[\sigma_t]`) is
the separate shared leaf, and the composition
:math:`L + C` recovers the full within-group loss.

The discrete within-group WDD matvec is **affine in** :math:`\sigma` in
the forward direction:

.. (vv-status rationale) #257 S8b — the σ-free streaming primitive. The
   intrinsic σ-freedom of pure L (its apply reads no σ) is a SOFTWARE
   invariant pinned by the foundation catcher C1
   (``tests/gates/sn/operators/test_pure_L_sigma_free.py``, with a Mode-11
   σ-leak mutation that reddens C1); the affine relation
   ``M(σ)ψ = streaming_action(ψ) + σ⊙ψ`` and the byte-identical (L+C)
   recovery are pinned by ``test_streaming_operator_decomposition.py``
   and ``test_loss_action_convention.py``. The streaming discretization
   is single-sourced through ``loss_action`` at σ = 0.
.. vv-status: streaming-action-pure-l documented

.. math::
   :label: streaming-action-pure-l

   M(\sigma)\,\psi \;=\; \underbrace{\text{streaming\_action}(\psi)}_{L\,\psi,
       \;\sigma\text{-free}} \;+\; \sigma_t \odot \psi
   \qquad\Longleftrightarrow\qquad
   \text{streaming\_action}(\psi) \;=\; \texttt{loss\_action}(0, \psi)

so :math:`L` reads no :math:`\sigma`: the curvilinear Carlson
coupled-pole seed's :math:`\sigma`-dependence is exactly the collision
diagonal it injects, which cancels into :math:`\sigma_t\odot\psi` and
belongs to :math:`C` (ERR-058 / #195 made the seed σ-independent, which
is what licenses the carve).  The streaming discretization lives ONCE in
``loss_action``; ``streaming_action`` is single-sourced from it at
:math:`\sigma = 0` (``coding-elegance`` Pattern 2), so there is no twin
σ-free walk.

.. implements:: streaming-action-pure-l
   :by: orpheus.sn.loss_representation._LossRepresentation.streaming_action

   **Implemented by** one line — ``return
   self.loss_action(self._zero_sigma_for(psi), psi)`` — which is the
   equation's right-hand half, :math:`\texttt{streaming\_action}(\psi) =
   \texttt{loss\_action}(0, \psi)`, taken as the **definition** of the
   :math:`\sigma`-free leaf rather than as a claim about it. That is what
   makes the pure-:math:`L` walk single-sourced from the full loss walk
   instead of a twin.

   ⛔ Deliberately **not** declared:
   :meth:`StreamingOperator.apply <orpheus.sn.operators.streaming.StreamingOperator.apply>`.
   It is a pure delegation to this method — a consumer of the identity, not
   a second realization of it.

Why the matvec is affine in :math:`\sigma`
------------------------------------------

The discrete within-group cell balance is the single source of the
affine structure. In the geometry-agnostic 1-D scan
(:meth:`~orpheus.transport.spatial.scheme.DiscretizationSchemeBase.affine_scan_coefficients`)
and in the curvilinear cell update
(:func:`~orpheus.transport.spatial.cell_balance.cell_balance_for_streaming`) the
WDD cell-average solves

.. (vv-status rationale) The WDD cell-balance identity S·ψ̄ = source +
   streaming numerator, S = S_stream + σ_t V — the source of the
   σ-affine split. Definitional; the discrete sweep it feeds is verified
   downstream (dd-slab-scalar / dd-curvilinear-scalar).
.. vv-status: streaming-action-cell-balance documented

.. math::
   :label: streaming-action-cell-balance

   S\,\bar\psi \;=\; \underbrace{Q\,V \;+\; \text{(upstream-face inflow)}}_{\text{source} + \text{streaming numerator}},
   \qquad
   S \;=\; \underbrace{S_{\rm stream}}_{\text{geometric}}
       \;+\; \underbrace{\sigma_t\,V}_{\text{collision}},

where the cell-balance diagonal :math:`S` is the **sum** of a purely
geometric streaming term :math:`S_{\rm stream}` and the collision
volume term :math:`\sigma_t\,V`. In the production code
(:func:`~orpheus.transport.spatial.diamond.DiamondDifference._cartesian_streaming_diagonal`)
the Cartesian scan denominator is literally
``denom = reaction_xs + Σ_axes (2 g_axis)`` with ``reaction_xs`` the
collision term and ``2 g_axis = 2|μ_axis|/Δ_axis`` the geometric
streaming term; the curvilinear form
(:func:`~orpheus.transport.spatial.diamond.DiamondDifference.affine_scan_coefficients`)
is ``denom = geometric_streaming_term + collision_volume_term`` with
``geometric_streaming_term = 2|μ|·face_area_downstream + (ΔA/w)·c_out``. The
collision cross section enters the diagonal **purely additively** —
:math:`S` is affine in :math:`\sigma_t` with unit slope :math:`V`. That
is exactly :eq:`streaming-action-pure-l`: the forward matvec
:math:`M(\sigma)\psi` is the *application* of this diagonal (not its
inverse), so the collision contribution is the clean additive term
:math:`\sigma_t\odot\psi` that the pure-L leaf simply does not carry.

.. implements:: streaming-action-cell-balance
   :by: orpheus.transport.spatial.cell_balance.cell_balance_for_streaming

   **Implemented by** the curvilinear assembly, which returns
   ``denom, numer_upstream``: the cell-balance diagonal :math:`S` and the
   upstream-face numerator, as one named pair rather than two loose
   arrays.  Since P4.9a (2026-08-28) it is the **only** cell-balance
   assembly: the term-resolved sibling ``cell_balance_terms``, which
   returned ``denom = 2·|μ|·A_downstream + (ΔA/w)·c_out + Σ_t·V`` inside a
   ``CellBalanceTerms`` record so the geometric and collision halves
   stayed individually nameable, was retired onto this function and its
   declaration removed here.  The nameability it bought is preserved
   without the twin — the three summands of :math:`S` are
   :eq:`tensor-network-cell-balance-three-terms`, and the angular one now
   arrives as its own argument.

.. implements:: streaming-action-cell-balance
   :by: orpheus.transport.spatial.diamond.DiamondDifference._cartesian_streaming_diagonal

   **Implemented by** the Cartesian diagonal: ``denom = Σ_t + Σ_a 2 g_a``
   with ``g_a = |μ_a|/Δ_a`` the raw down-face streaming and the ``2`` the
   diamond factor. This is the equation's :math:`S = S_{\rm stream} +
   \sigma_t V` with the collision term entering **purely additively** — the
   unit-slope-in-:math:`\sigma_t` fact that :eq:`streaming-action-pure-l`
   rests on.

.. implements:: streaming-action-cell-balance
   :by: orpheus.transport.spatial.diamond.DiamondDifference.affine_scan_coefficients

   **Implemented by** the curvilinear scan's ``denom =
   geometric_streaming_term + collision_volume_term``, with
   ``geometric_streaming_term = streaming_face_term +
   angular_denom_term`` — the same additive split, with the
   angular redistribution :math:`(\Delta A/w)\,c_{\rm out}` folded into the
   geometric half where it belongs.  (The second summand was a locally
   recomputed ``curvature_redistribution_term`` until P4.9a re-posed the
   signature to take one already-assembled ``angular_denom_term``; the
   value and the association order are unchanged, and the method now
   carries no Morel--Montry name.)

.. implements:: streaming-action-cell-balance
   :by: orpheus.transport.spatial.diamond.DiamondDifference.residual_kernel_batch

   **Implemented by** the residual form of the same balance,
   :math:`r = S\bar\psi - \bigl(Q + \sum_a 2 g_a\,\psi_{\rm in}\bigr)` — the
   equation moved to one side. It shares
   ``_cartesian_streaming_diagonal`` with the sites above, which is why it
   belongs to this equation and not to :eq:`apply-solve-cell-resolvent`: it
   never divides.

The subtle part is the **curvilinear angular closure**. For sphere /
cylinder the Carlson coupled-pole seed
(``precompute_psi_state``) builds a half-angle starting flux from the
flat moment :math:`\bar\phi_0` via a recursion whose coefficients —
:math:`\bar Q = \sigma_t\,\bar\phi_0` and a per-pole denominator
:math:`\Delta r\,\sigma_t + 2` — are themselves :math:`\sigma_t`-bearing.
At face value this looks like a :math:`\sigma_t`-dependence that lives
in the *streaming* (angular-redistribution) term, which would break the
clean additive split. It does not. The seed's :math:`\sigma_t`-dependence
is **exactly the collision diagonal it injects** into the half-angle
balance; when the cell update assembles
:math:`m_{\rm full} = (S\,\bar\psi - \text{numerator})/V`, that injected
collision exactly cancels the seed's :math:`\sigma_t`-bearing
contribution, leaving the redistribution term :math:`(1-\mu^2)/r\,
\partial\psi/\partial\mu` (the genuine angular streaming) **independent of
:math:`\sigma_t`**. The net :math:`\sigma_t` that survives is the single
:math:`\sigma_t\,V` collision term in :math:`S` — and nothing else.

ERR-058 / #195 is what *licenses* writing this down as a software
invariant. Before that fix, the curvilinear Carlson seed used a
:math:`\sigma_t`-coupled angular-edge extrapolation that left a residual
:math:`\sigma_t`-dependence in the redistribution; the decomposition
test's top docstring still carried the now-stale claim that
``matvec(σ=0)`` was "3–13 % wrong for curvilinear". ERR-058 replaced the
seed with a :math:`\sigma_t`-independent ``AngularEdgeExtrapolation``,
which made the curvilinear matvec genuinely affine in :math:`\sigma_t` —
and that is the precondition the pure-L carve depends on. (Issue #282
route (a) later retired that strategy *class*, but the
:math:`\sigma_t`-affinity invariant survives — the direct
starting-direction march and the inlined ``edge_extrapolated_seed`` are
both affine in :math:`\sigma_t` exactly like the bulk walk; see
:ref:`sn-direct-seed-solve`.) The lesson
catalogued in :mod:`orpheus.sn.loss_representation` is to probe the live
behaviour rather than trust the prose: the affinity is an *empirical*
fact that must be re-verified, not a transcribed claim.

Probe evidence and the retired fold
------------------------------------

The carve does **not** duplicate the ~400-line discretization walk to
produce a separate :math:`\sigma`-free streaming kernel. ``loss_action``
is monolithic in :math:`\sigma` (the cross section is threaded into the
Cartesian ``residual_kernel_batch``, the curvilinear
``cell_balance_for_streaming``, *and* the Carlson seed
``precompute_psi_state``), so a hand-separated streaming walk would be a
twin path (Cardinal Rule 2 violation). Instead
:meth:`~orpheus.sn.loss_representation.LossRepresentation.streaming_action`
is **single-sourced** from the same walk at :math:`\sigma = 0`
(``coding-elegance`` Pattern 2 — name the primitive, do not clone the
algebra). Two in-process probes establish that this is value-correct,
not merely convenient:

.. list-table:: Pure-L σ-freedom — measured drift (#257 S8b)
   :header-rows: 1
   :widths: 46 18 18 18

   * - Probe
     - slab / Cartesian
     - sphere
     - cylinder
   * - Affine relation
       :math:`\texttt{loss\_action}(0,\psi) = \texttt{loss\_action}(\sigma,\psi)-\sigma\odot\psi`
       (bulk; boundary strict 0 ULP)
     - ≤ 32 ULP
     - ≤ 2 ULP
     - ≤ 72 ULP
   * - σ-leak test
       :math:`\texttt{streaming\_action}(\,\cdot\,;\,\sigma_a) = \texttt{streaming\_action}(\,\cdot\,;\,\sigma_b)`
       for two **wildly different** :math:`\sigma` fields
     - .. centered:: ≤ 64 ULP (rel ~1e-16), all geometries
     -
     -
   * - Pure-L leaf vs retired ``(L+C)−C`` fold
       (the matvec :math:`L\psi` the carve replaced)
     - ≤ 16 ULP
     - ≤ 16 ULP
     - ≤ 16 ULP

The σ-leak test is the decisive one: applying the streaming leaf to the
same flux under two completely different cross-section fields produces
byte-stable results (relative drift at the floating-point floor), so the
leaf demonstrably reads no :math:`\sigma`. The first row is the
quantitative form of the cancellation argument above — the difference
between the full loss and the pure stream is *exactly*
:math:`\sigma\odot\psi` to the floating-point floor, with the curvilinear
geometries (where the cancellation runs through the angular closure) the
tightest of all (sphere ≤ 2 ULP). The third row records that the carve
re-associates the floating-point reduction tree relative to the retired
``(L+C)−C`` fold (the old way of obtaining :math:`L\psi`: build the full
loss, subtract the collision diagonal) — the values agree to ≤ 16 ULP,
well inside the dimensionally-explainable single-step bound (per
``vv-principles`` § "Bit-identity vs principled-equivalence", criterion 3).

The carve is therefore **principled-equivalent, not bit-identical**, on
the *streaming-leaf* matvec — and **byte-identical** on the
:math:`(L+C)` composite matvec and the WDD sweep, which were not touched
(:meth:`~orpheus.sn.operators.streaming.StreamingCollisionOperator.apply` still computes
:math:`M(\sigma_t)\psi` through the same ``loss_action`` call). The
software invariant "pure :math:`L` reads no :math:`\sigma`" is pinned by
the foundation catcher
:func:`tests.gates.sn.operators.test_pure_L_sigma_free.test_c1_pure_L_apply_is_sigma_free`,
which carries a Mode-11 σ-leak mutation (monkeypatch a σ-leaking
``streaming_action`` stub) that reddens the gate — so the gate is
verified to be *able* to see a regression, not merely green. The affine
relation and the byte-identical :math:`(L+C)` recovery are pinned by
``test_streaming_operator_decomposition.py`` and
``test_loss_action_convention.py``.

This affine structure is the algebraic foundation of the next subsection:
because the *forward* application is affine in :math:`\sigma` (additive,
distributive), the leaves compose additively — but the *inverse* is not,
which is precisely why ``solve`` cannot live on the leaves.


.. _apply-solve-asymmetry:

apply is linear in the operator; solve is not
=============================================

The single most important structural fact about the
:math:`L+C` algebra is an **asymmetry between the two primitive actions**
of :ref:`Definitions <operator-algebra>`: forward application
(:eq:`operator-apply`) is *linear in the operator*, but inversion
(:eq:`operator-solve`) is *not*. This is why ``apply`` and ``solve`` are
**two faithful views of the same operator only for the bundled**
:class:`~orpheus.sn.operators.streaming.StreamingCollisionOperator` (:math:`= L+C`), and
**never** for the individual streaming / collision leaves. It is the
mathematical content behind the :ref:`three-layer operator surface
<capability-set-semantics>`: ``apply`` lives on the leaves; ``solve``
lives on the bundle.

The asymmetry
-------------

Forward application **distributes over the operator sum**, because
applying a sum of linear maps is the sum of the applications:

.. math::
   :label: apply-distributes

   (L + C)\,\psi \;=\; L\,\psi \;+\; C\,\psi.

.. implements:: apply-distributes
   :by: orpheus.numerics.operator.OperatorSum.apply

   **Implemented by** the left fold over the terms,
   :eq:`combination-left-fold` — "applying a sum of linear maps is the sum
   of the applications" as a body, not as a claim. (Until package S2,
   2026-10-20, the body was the binary ``a.apply(x) + b.apply(x)``; the
   fold reproduces it bit for bit on every left-nested spelling.)

   ⚠ The declaration deliberately names the **generic** sum, and only it.
   Since S2 the plain combination ``L + C`` does execute
   :math:`L\psi + C\psi`. The sweep-invertible atom built by its owner,
   :class:`~orpheus.sn.operators.streaming.StreamingCollisionOperator`,
   does **not**: its own ``apply`` computes
   ``loss_representation.loss_action(σ, ψ)`` in a single walk. Its
   expansion's leaf sum is value-equal to it only through the
   forward-direction affine-in-:math:`\sigma` coincidence of
   :eq:`streaming-action-pure-l` (`[M]` 2026-10-20, at most 2.3e-16
   relative on the LD and DD fixtures of
   ``TestTheCoefficientBroadcastsOverTheAxesItDoesNotSpan``) — so on the
   atom, distributivity holds by **theorem**, not by code path, and
   extending this declaration to ``StreamingCollisionOperator.apply`` would
   assert a route the tree does not take.

Inversion does **not** distribute:

.. math::
   :label: solve-does-not-distribute

   (L + C)^{-1} \;\neq\; L^{-1} \;+\; C^{-1}.


.. no-implementation:: solve-does-not-distribute
   :kind: law

   **Nothing implements this**, because it is enforced by an ABSENCE. The
   forbidden expression is not merely wrong — it is unspellable:
   :math:`[M]` 2026-08-18, neither
   :class:`~orpheus.sn.operators.streaming.StreamingOperator` nor
   :class:`~orpheus.numerics.operator.OperatorSum` has a ``solve`` member
   (not in ``__dict__``, not inherited), so ``L.solve(q) + C.solve(q)``
   raises rather than returning a meaningless answer. What *does* ship is
   the fused :meth:`~orpheus.sn.operators.streaming.StreamingCollisionOperator.solve`
   — the sweep, i.e. the coupled inverse — which implements
   :eq:`loss-rep-scanmarch-solve-affine`, not this inequality. An absence is
   not an implementation; declaring one here would name the very path the
   law forbids.

The inverse is a :math:`1/x`-shaped functional of the operator, and
:math:`1/x` does not distribute over :math:`+`. The crispest sanity
anchor is the scalar case: :math:`(3+5)^{-1} = 1/8 = 0.125`, whereas
:math:`3^{-1} + 5^{-1} = 0.533`. The two are not equal, not even close.
``L.solve(q) + C.solve(q)`` would be the operator version of
:math:`q/L + q/C`, which is emphatically **not** :math:`q/(L+C)`. This is
the same fact that the :ref:`composition algebra
<composition-algebra>` table encodes as "``OperatorSum`` does not
propagate ``solve``": no general algorithm exists for :math:`(A+B)^{-1}`
from :math:`A^{-1}` and :math:`B^{-1}`.

.. _smw-low-rank-exception:

The lone systematic exception is **low-rank structure**:
Sherman–Morrison–Woodbury rebuilds :math:`(A + U V^{\mathsf T})^{-1}`
from :math:`A^{-1}` at the price of one dense solve of rank size — and
that exception must be scoped honestly **per block**, not read as a
claim about the whole algebra (Issue #299). The dense collision
diagonal :math:`C` and the streaming operator :math:`L` carry no
low-rank split, so SMW buys nothing for the bulk pair. But the
boundary operator :math:`B` **is** exactly that structure: rank-1 per
face for the isotropically re-entering white/albedo laws (one
re-entry mode fed by a cosine-weighted outflow average), and an
ordinate permutation — rank :math:`N/2` on a slab face, trace-sized
rather than bulk-sized — for specular reflection (see the
:ref:`boundary-law census <bc-law-layer>` and
:ref:`bc-rank-n-algebra`). CP already exploits precisely this: its
white-boundary re-entry closes in **closed form** as the rank-1
update :math:`P_\infty = P_{\rm cell} + P_{\rm out} \otimes
P_{\rm in} / (1 - P_{\rm inout})` (``orpheus/cp/solver.py``), and
borrowing the same Woodbury closure for SN's boundary cycle — which
source iteration currently *iterates* — is Issue #300.

What each separate inverse would mean physically
------------------------------------------------

The within-group transport balance is the operator equation
:math:`(L+C)\,\psi = q`, i.e.

.. (vv-status rationale) The within-group transport balance
   Ω·∇ψ + Σ_t ψ = q. Governing equation (definitional).
.. vv-status: apply-solve-within-group-balance documented

.. math::
   :label: apply-solve-within-group-balance

   \Omega\cdot\nabla\psi \;+\; \Sigt{}\,\psi \;=\; q,

.. implements:: apply-solve-within-group-balance
   :by: orpheus.sn.operators.streaming.StreamingCollisionOperator

   **Implemented by** the class that *is* the discretised
   :math:`\hat\Omega\cdot\nabla + \Sigma_t`. Its ``apply`` computes this
   balance's left-hand side and its ``solve`` inverts that same left-hand
   side against :math:`q` by the WDD sweep — the two faithful views the
   asymmetry above says exist **only** for the bundle, never for the
   separate :math:`L` and :math:`C` leaves.

with :math:`L = \Omega\cdot\nabla` the streaming (advection) operator and
:math:`C = M[\Sigt{}]` the collision diagonal. Each *separate* inverse
solves a *different, decoupled* problem:

.. list-table:: The three inverses solve three different problems
   :header-rows: 1
   :widths: 16 30 54

   * - Inverse
     - Equation it solves
     - Physical meaning
   * - :math:`L^{-1}`
     - :math:`\Omega\cdot\nabla\psi = q`
     - **Pure advection, no absorption** — the flux if neutrons streamed
       freely and never collided. A formal inverse only: pure streaming
       is rank-deficient (see below).
   * - :math:`C^{-1}`
     - :math:`\Sigt{}\,\psi = q \;\Rightarrow\; \psi = q/\Sigt{}`
     - **Infinite-medium / no-leakage flux** — purely local, the flux at
       a point set entirely by the local collision rate, with no spatial
       coupling whatsoever.
   * - :math:`(L+C)^{-1}`
     - :math:`\Omega\cdot\nabla\psi + \Sigt{}\,\psi = q`
     - **The coupled balance** — the flux that satisfies *both* loss
       mechanisms simultaneously, everywhere. This is the true transport
       solution, and it is **not** the sum of the two decoupled problems.

The true solution :math:`(L+C)^{-1}q` is genuinely coupled: streaming
moves a neutron from cell to cell while collision removes it, and the
two compete at every point. Solving them separately and adding throws
away the competition. That is *why* a Neumann-style series is the only
honest way to express the coupled inverse through the parts (below).

.. note::

   ``L.solve`` is **not a live call** in ORPHEUS. The streaming leaf
   :class:`~orpheus.sn.operators.streaming.StreamingOperator` is
   adjointable but **not invertible** (it exposes ``apply`` and
   ``apply_transpose``, reports
   :attr:`~orpheus.numerics.operator.LinearOperator.is_invertible`
   ``= False``, and declares **no** ``inverse()`` / ``solve`` — the
   *structural* arm of the two-kinds split, Design C) — precisely
   because pure streaming is rank-deficient (without a collision term
   the within-group cell balance is singular;
   :eq:`streaming-action-cell-balance` has :math:`\sigma_t\,V = 0`, so
   :math:`S` degenerates to the geometric streaming term alone, which has
   a zero-mode the inflow boundary condition cannot pin in general). The
   :math:`L^{-1}` row above is therefore the **mathematical** advection
   inverse — "even if :math:`L` alone were inverted, it would solve pure
   advection" — not a method you can invoke (asking for it is a *static*
   error, not a runtime raise). The collision leaf
   :math:`C = M[\sigma_t]`
   (a :class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`)
   *does* report
   :attr:`~orpheus.numerics.operator.LinearOperator.is_invertible`
   ``= True`` and carry ``solve``, but **only** when
   :math:`\min|\sigma| > 0` (the multiplier spectrum law
   :math:`\mathrm{spec}(M[\sigma]) = \mathrm{ess\,range}(\sigma)`) — it
   is the *value-dependent* arm: it always declares ``inverse()`` /
   ``solve`` and refuses eagerly with
   :class:`~orpheus.numerics.operator.NotInvertible` on a zero
   coefficient. When invertible, ``C.solve(q) = q/\sigma``
   is the infinite-medium flux of the :math:`C^{-1}` row, computed as an
   element-wise division.

The crispest proof — the WDD cell denominator
---------------------------------------------

The non-separability is visible inside a **single cell**, before any
global coupling enters. The :term:`diamond-difference <diamond difference>` cell update solves the
balance :eq:`streaming-action-cell-balance` for the cell-average flux:

.. (vv-status rationale) The per-cell WDD resolvent
   ψ̄ = (Q V + inflow)/S — the single-cell shadow of the non-distributing
   inverse. Definitional restatement; the sweep it expresses is verified
   downstream via dd-slab-scalar.
.. vv-status: apply-solve-cell-resolvent documented

.. math::
   :label: apply-solve-cell-resolvent

   \bar\psi
   \;=\;
   \frac{Q\,V \;+\; \text{(upstream-face inflow)}}{S},
   \qquad
   S \;=\; S_{\rm stream} \;+\; \sigma_t\,V,

so the resolvent (the per-cell ``solve``) **divides by the SUM**
:math:`S = S_{\rm stream} + \sigma_t\,V`. In the production code this is
literally ``inverse_denom = 1.0 / denom`` with ``denom = streaming_term
+ collision_term``
(:func:`~orpheus.transport.spatial.diamond.DiamondDifference.affine_scan_coefficients`,
:func:`~orpheus.transport.spatial.diamond.DiamondDifference.cartesian_scan_coefficients`).
Now compare the three inverses on this single cell:

.. implements:: apply-solve-cell-resolvent
   :by: orpheus.transport.spatial.diamond.DiamondDifference.update

   **Implemented by** the per-visit cell resolvent, ``psi_avg = (source
   + terms.numer_upstream) / terms.denom`` — the division by the *summed*
   denominator, one cell at a time.

   The discriminator against :eq:`streaming-action-cell-balance` is which
   half of the fraction a site owns: that equation is the **assembly** of
   :math:`S`, this one is the **division** by it.

.. implements:: apply-solve-cell-resolvent
   :by: orpheus.transport.spatial.diamond.DiamondDifference.cell_kernel_batch

   **Implemented by** the vectorised form of the same division —
   ``numer / denom`` over a whole anti-hyperplane level at once, with
   ``denom`` from the shared ``_cartesian_streaming_diagonal``.

.. implements:: apply-solve-cell-resolvent
   :by: orpheus.transport.spatial.diamond.DiamondDifference.affine_scan_coefficients

   **Implemented by** the curvilinear scan form, which materialises the
   reciprocal once — ``inverse_denom = 1.0 / denom`` — so the whole scan
   multiplies by :math:`1/S` instead of dividing repeatedly.

.. implements:: apply-solve-cell-resolvent
   :by: orpheus.transport.spatial.diamond.DiamondDifference.cartesian_scan_coefficients

   **Implemented by** the Cartesian row-march scan form, the same
   ``inverse_denom = 1.0 / denom`` on the axis-aligned denominator (the
   ``×inverse_denom`` convention, deliberately not the legacy
   ``÷S``).

- :math:`L^{-1}` would divide by :math:`S_{\rm stream}` **alone**
  (set :math:`\sigma_t = 0`) — the pure-streaming denominator.
- :math:`C^{-1}` would divide by :math:`\sigma_t\,V` **alone** (no
  upstream-face coupling at all) — the local denominator.
- The coupled resolvent divides by :math:`S_{\rm stream} + \sigma_t\,V`,
  and

  .. (vv-status rationale) The single-cell non-separability
     1/(S_stream + σ_t V) ≠ 1/S_stream + 1/(σ_t V). Mathematical
     identity, matching the sentineled apply-distributes /
     solve-does-not-distribute siblings.
  .. vv-status: apply-solve-denominator-inequality documented

  .. math::
     :label: apply-solve-denominator-inequality

     \frac{1}{S_{\rm stream} + \sigma_t\,V}
     \;\neq\;
     \frac{1}{S_{\rm stream}} \;+\; \frac{1}{\sigma_t\,V}.


  .. no-implementation:: apply-solve-denominator-inequality
     :kind: identity

     **Nothing implements this** — it is the single-cell shadow of
     :eq:`solve-does-not-distribute`, and the page's own vv-status rationale
     calls it *"Mathematical identity"*. Unlike its global sibling this one is
     not enforced by an absence — both leaf denominators are perfectly
     spellable — which is exactly why it is an identity and the sibling is a
     law.

The two losses are **added before the division** (the additive structure
of :eq:`streaming-action-pure-l`); you must invert the *sum*. This is the
single-cell shadow of the global inequality
:eq:`solve-does-not-distribute`. The forward matvec, by contrast,
*multiplies* by the cell-balance diagonal :math:`S` — and multiplication
by a sum distributes (:eq:`apply-distributes`), which is exactly why
``apply`` survives on the leaves while ``solve`` does not.

The Neumann series — the only honest way through the parts
----------------------------------------------------------

If one insists on expressing :math:`(L+C)^{-1}` through the individual
inverses, the only correct expression is an **infinite operator-splitting
(Neumann) series**, not a finite sum. Splitting around the collision
diagonal :math:`C` (which is the cheap-to-invert leaf, ``C.solve(q) =
q/\sigma``):

.. (vv-status rationale) The operator-splitting (Neumann) series for
   (L+C)⁻¹ around the collision diagonal C. Mathematical identity
   (Lewis & Miller §3.2).
.. vv-status: apply-solve-neumann-series documented

.. math::
   :label: apply-solve-neumann-series

   (L+C)^{-1}
   \;=\;
   \bigl[C\,(I + C^{-1}L)\bigr]^{-1}
   \;=\;
   (I + C^{-1}L)^{-1}\,C^{-1}
   \;=\;
   \sum_{k=0}^{\infty} (-1)^{k}\,(C^{-1}L)^{k}\,C^{-1},


.. no-implementation:: apply-solve-neumann-series
   :kind: identity

   **Nothing implements this**: the series is exhibited to show what
   production does NOT do. Splitting around :math:`C` is never run — the
   sweep inverts the coupled operator directly. The page's own vv-status
   rationale: *"Mathematical identity (Lewis & Miller §3.2)."* The
   transport-native Neumann series that IS run is the source iteration
   around :math:`S`, which is a different equation on this page.

i.e.

.. (vv-status rationale) The term-by-term Neumann expansion
   C⁻¹ − C⁻¹LC⁻¹ + …. Mathematical identity (the expanded form of
   apply-solve-neumann-series).
.. vv-status: apply-solve-neumann-expansion documented

.. math::
   :label: apply-solve-neumann-expansion

   (L+C)^{-1}
   \;=\;
   C^{-1} \;-\; C^{-1}L\,C^{-1} \;+\; C^{-1}L\,C^{-1}L\,C^{-1} \;-\;\cdots,


.. no-implementation:: apply-solve-neumann-expansion
   :kind: identity

   **Nothing implements this** — it is :eq:`apply-solve-neumann-series`
   written out term by term, and the page's own vv-status rationale says
   *"Mathematical identity (the expanded form of
   apply-solve-neumann-series)."* No production path forms
   :math:`C^{-1}LC^{-1}`.

which converges when the spectral radius
:math:`\rho(C^{-1}L) < 1`. The leading term :math:`C^{-1}` is the
infinite-medium flux; every subsequent term is a streaming correction.
A *finite* truncation — and in particular the one-term sum
:math:`L^{-1} + C^{-1}` — is **never** the coupled inverse. The closest
clean closed form involving both inverses is the **parallel** (resistors
-in-parallel) identity

.. (vv-status rationale) The parallel / harmonic identity
   (L⁻¹ + C⁻¹)⁻¹ = L(L+C)⁻¹C. Mathematical identity (still not the
   coupled inverse).
.. vv-status: apply-solve-parallel-identity documented

.. math::
   :label: apply-solve-parallel-identity

   \bigl(L^{-1} + C^{-1}\bigr)^{-1}
   \;=\;
   L\,(L+C)^{-1}\,C,


.. no-implementation:: apply-solve-parallel-identity
   :kind: identity

   **Nothing implements this**, and it is here precisely because it is
   *not* the coupled inverse. The page's own vv-status rationale:
   *"Mathematical identity (still not the coupled inverse)."* It is shown so
   that the harmonic combination cannot be mistaken for
   :math:`(L+C)^{-1}`.

which is still **not** :math:`(L+C)^{-1}` — it is the harmonic
combination, related to but distinct from the coupled inverse.

This is more than an algebraic curiosity: the transport-native Neumann
series is the **source-iteration / collision-number expansion** itself.
The full within-group-plus-scattering problem
:math:`(L+C-S)\psi = q` is solved by splitting off the scattering source
:math:`S` and summing the series

.. (vv-status rationale) The source-iteration / Peierls
   collision-number series ψ = Σ_k [(L+C)⁻¹S]^k (L+C)⁻¹ q. Mathematical
   identity; its ρ = c convergence (green-scattering-ratio-bound) and the
   SI fixed point are exercised downstream by the source-iteration suites.
.. vv-status: apply-solve-source-iteration-series documented

.. math::
   :label: apply-solve-source-iteration-series

   \psi
   \;=\;
   \sum_{k=0}^{\infty}
     \bigl[(L+C)^{-1}S\bigr]^{k}\,(L+C)^{-1}\,q,

where the **sweep** :math:`(L+C)^{-1}` is the per-term inverter and the
outer source iteration sums the series. This is the Peierls
collision-number expansion (each term :math:`k` is the flux of neutrons
that have scattered exactly :math:`k` times).  The series carries **one**
gain in the exponent only because it needs no more than one: the
identity holds verbatim for any lagged gain, so the :math:`(n,2n)` gain
enters it as :math:`S \mapsto S + N_{2n}` — which is what the shipped
variadic driver lags (:ref:`the two collision gains
<operator-algebra-two-gains>`) — and the
single symbol is kept here for legibility. The series converges with
spectral radius :math:`\rho\bigl[(L+C)^{-1}S\bigr] \le \max_g
\Sigma_{s,g}/\Sigma_{t,g} = c` (the :term:`scattering ratio`;
:ref:`cone-iterate-diagnostics` documents the matching contraction
:math:`M = (L+C)^{-1}(S+N_{2n}+B)`, whose measured factor :math:`\rho` is
carried as a derived diagnostic on the SI iteration record). The sweep :math:`(L+C)^{-1}` being a *single bundled* inverse —
not :math:`L^{-1} + C^{-1}` — is exactly the point: it is the WDD
forward-substitution on :eq:`apply-solve-cell-resolvent`, dividing by the
summed denominator cell-by-cell in inflow-to-outflow order. See Lewis &
Miller, *Computational Methods of Neutron Transport* (:cite:`LewisMiller1984`,
§3.2 for the sweep as the discrete-ordinates resolvent and §4 for the
source-iteration / Neumann scattering series), and Adams & Larsen 2002
(:cite:`AdamsLarsen2002`, §II for the spectral radius :math:`\rho = c`).

.. implements:: apply-solve-source-iteration-series
   :by: orpheus.numerics.iteration.SourceIteration.solve

   **Implemented by** the loop, whose iterates *are* the partial sums.
   Each pass builds ``rhs = q_ext`` then ``rhs = rhs + g.apply(psi)`` over
   the gains, and applies ``psi = self.A_inv.apply(rhs, ...)`` — one more
   factor of :math:`(L+C)^{-1}S` on top of everything accumulated, so
   iterate :math:`k` is the flux of neutrons that have scattered exactly
   :math:`k` times. The driver never sees :math:`L` or :math:`C`
   separately; it sees one bundled inverse, which is the architectural point
   of the series.

Why this is the right architecture, not a limitation
----------------------------------------------------

Invertibility is a property of the **sum**, not of the parts. That is
exactly why :math:`L + C` is packaged as one
:class:`~orpheus.sn.operators.streaming.StreamingCollisionOperator`: the
:class:`~orpheus.numerics.operator.OperatorSum` that *carries* the
WDD sweep as its ``.solve``. The asymmetry maps cleanly onto the two
sides of the algebra:

- **apply lives on the faithful separate leaves.** Pure streaming
  :math:`L` (:class:`~orpheus.sn.operators.streaming.StreamingOperator`, the
  :math:`\sigma`-free :eq:`streaming-action-pure-l` leaf) and collision
  :math:`C = M[\sigma_t]`
  (a :class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`)
  each advertise
  ``apply``, and their applications compose additively
  (:eq:`apply-distributes`). The forward direction is affine in
  :math:`\sigma` (the previous subsection), so the leaf decomposition is
  *faithful*: :math:`(L+C)\psi = L\psi + C\psi` holds exactly.
- **solve belongs to the bundled unit.** Only
  :class:`~orpheus.sn.operators.streaming.StreamingCollisionOperator` reports
  :attr:`~orpheus.numerics.operator.LinearOperator.is_invertible`
  ``= True`` and carries a direct-sweep ``solve``; the leaves do not
  (streaming has no ``solve`` at all; collision's ``solve`` is the
  *local* :math:`q/\sigma`, which is the
  :math:`C^{-1}` of a *different* problem, never the coupled inverse).
  The :class:`~orpheus.numerics.operator.OperatorSum` deliberately
  **does not propagate** ``solve`` (:ref:`composition-algebra`); the
  :class:`~orpheus.sn.operators.streaming.StreamingCollisionOperator` *adds it back* via the
  SN-specific algebraic identity "WDD sweep :math:`\approx (L+C)^{-1}`"
  (:cite:`LewisMiller1984` §3.2). The composite owns ``apply``, ``solve``, and
  ``apply_transpose`` as three actions of **one** operator on a single
  shared
  :class:`~orpheus.sn.loss_representation.LossRepresentation` (L21 —
  "matvec ≡ sweep"); :meth:`StreamingCollisionOperator.apply` and
  :meth:`StreamingCollisionOperator.solve` single-source :math:`\sigma` from the
  collision diagonal, so they cannot disagree on which loss they invert.

The :ref:`three-layer operator surface <capability-set-semantics>` is
what makes this architecture *enforced* rather than merely *intended*: a
downstream Krylov consumer that asks for the inverse of a bare
:class:`~orpheus.sn.operators.streaming.StreamingOperator` cannot even
spell ``L.inverse()`` (the streaming leaf declares no such method — a
*static* error), and a generic sum that has not been promoted to
:class:`~orpheus.sn.operators.streaming.StreamingCollisionOperator` returns the
iterative splitting :class:`~orpheus.numerics.green_operator.GreenOperator`
rather than the direct sweep — never silently handed
:math:`L^{-1} + C^{-1}` (a meaningless answer to a problem nobody
posed). The asymmetry between :eq:`apply-distributes` and
:eq:`solve-does-not-distribute` is, in this sense, the *reason
invertibility is a per-instance predicate on the operator, not a flag in
a parallel string registry*.

.. vv-status: apply-distributes documented
.. vv-status: solve-does-not-distribute documented


.. _capability-set-semantics:

The three-layer operator surface
================================

Many transport operators have **no** efficient inverse action, and this
is a load-bearing fact, not an inconvenience:

- The scattering source operator :math:`S` has rank in the thousands
  of unknowns and is never inverted directly (the source iteration
  scheme exists precisely to avoid that inversion).
- The fission source operator :math:`F` is rank-deficient — it
  projects onto the fission spectrum :math:`\chi`. There is no
  inverse.
- A Jacobi-preconditioned matvec wrapped for BiCGSTAB has ``apply``
  but no ``solve`` (the solve is the iterative scheme itself, not
  this operator).

Subclassing or abstract methods would force these classes to provide
``solve`` stubs that raise :class:`NotImplementedError`. That is the
**harmful-stub anti-pattern**: downstream Krylov consumers would only
discover the failure mid-iteration. The honest surface for a missing
ability is **method absence**, not an advertising flag — but *how* that
honesty is enforced is the subject of this section.

.. note:: **The retired capability frozenset (#226 taxonomy step 6).**

   Through step 5 the advertisement was a stringly-typed
   ``capabilities: frozenset[str]`` class property listing the ``CAP_APPLY``
   / ``CAP_SOLVE`` / ``CAP_APPLY_TRANSPOSE`` tags an operator supported,
   plus a ``MissingCapability`` exception raised when a composition asked
   for an absent tag. **Carve P4 retired it from every operator** — leaves,
   composers, aggregators, and shims. The frozenset was a **parallel
   registry that could silently drift from the actual method surface**: a
   class could advertise ``CAP_SOLVE`` yet have a broken ``solve`` (or, as
   the collision leaf once did, a ``solve`` that produced a silent NaN), and
   nothing forced the string set to track the code. The replacement makes
   the **surface itself the single source of truth**: an ability exists
   exactly where its method exists, and a runtime predicate reads the live
   structure and values rather than a cached string. The design below is
   the user-locked "Design C + B" (2026-07-02).

The three layers, per axis
--------------------------

Each optional axis — **inverse**, **transpose** and **transposed
solve** — has exactly three layers, and each layer carries the truth it
*alone* can express:

.. list-table::
   :header-rows: 1
   :widths: 20 26 28 26

   * - Layer
     - Inverse axis
     - Transpose axis
     - Transposed-solve axis
   * - **Predicate** (runtime truth)
     - :attr:`~orpheus.numerics.operator.LinearOperator.is_invertible`
     - :attr:`~orpheus.numerics.operator.LinearOperator.is_adjointable`
     - :attr:`~orpheus.numerics.operator.LinearOperator.is_transpose_invertible`
   * - **Operator-returning method**
     - ``inverse()`` — declared *per-class*
     - :meth:`~orpheus.numerics.operator.LinearOperator.dual` and
       :attr:`~orpheus.numerics.operator.LinearOperator.H` — hosted on
       the base
     - none: it is the transpose of the inverse,
       :math:`(A^{-1})^{\mathsf T} = (A^{\mathsf T})^{-1}`
   * - **Realization verb**
     - ``solve``
     - ``apply_transpose``
     - ``solve_transpose``

The transpose axis's two methods answer different questions.
``.dual()``, the dual arrow :math:`A^{\mathsf T}`, needs only the
predicate. ``.H``, the Hilbert adjoint :math:`\sharp \circ A^{\mathsf T}
\circ \flat`, also needs :func:`~orpheus.numerics.operator.posed`, which
reads only the ends and the metric-free flag: both ends declared spaces
(a dual space carries :math:`G^{+}`, so a dual arrow is posed by its own
ends), or a metric-free operator. The dagger–dual commutation
:math:`(A^{\mathsf T})^{*} = (A^{*})^{\mathsf T}` is then a gated law,
not an override (:ref:`spaces-dual-space`).
The three predicates have checked bridges, ``invertible``,
``adjointable`` and ``transpose_invertible``, each a ``TypeGuard``
narrowing to its ``Supports*`` protocol
(:ref:`operator-adjoint-two-questions`). The ends themselves have a
parse and not a guard: an end is ``Optional`` on the base, because a
pointwise-law operator answers ``None`` by law, and a consumer that
reads a space through an operator (the integral of its codomain, a
member of its domain) takes both ends from
:func:`~orpheus.numerics.operator.bound_ends`, which returns the pair
``(domain, codomain)`` typed as spaces or raises ``ValueError`` on an
operator with an unbound end. The S\ :sub:`N` leakage and the oriented
current covector are its two consumers (:ref:`spaces-trace-area-door`).

- The **predicate** is the runtime, instance-accurate truth. Unlike an
  ``isinstance`` check — which sees only class-level method presence — it
  reads the operator's actual structure AND values: a zero-coefficient
  :class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`
  reports ``is_invertible = False``; a combination of two or more terms
  reports ``False`` in every spelling order, since it has no inverse of
  its own (:eq:`combination-inverse`); a composite derives its
  value recursively from the operands, never a cached registry. The
  default is ``False`` — an operator is invertible or adjointable only by
  explicit override.
- The **operator-returning method** is the canonical act: it returns an
  *operator*, not a vector. ``inverse()`` returns the inverse operator
  (a member of the inverse family — the sweep, the
  :class:`~orpheus.numerics.green_operator.GreenOperator`, the
  :class:`~orpheus.numerics.matrix_inverse_operator.MatrixInverseOperator`);
  :attr:`~orpheus.numerics.operator.LinearOperator.H` returns the
  metric-correct Hilbert adjoint wrapper.
- The **realization verb** is the raw numerical act — ``solve`` maps a
  right-hand side to a solution vector, ``apply_transpose`` applies the
  Euclidean transpose — present **exactly where a native realization
  exists**, never as an exists-but-raises stub. The wrap-delegate
  inverse family delegates through ``solve``; the composer transpose
  laws recurse through ``apply_transpose``.

.. _design-c-structural-value-split:

Design C — the structural-vs-value split
----------------------------------------

The load-bearing insight is that **two mathematically distinct kinds of
non-invertibility deserve two honest surfaces**, and conflating them was
a false dichotomy (see :ref:`design-c-false-dichotomy` below). The two
kinds:

.. list-table::
   :header-rows: 1
   :widths: 22 30 48

   * - Kind
     - The claim
     - Surface
   * - **Structural**
     - *This TYPE has no inverse* — the map is mathematically
       non-invertible for every instance.
     - ``inverse()`` is **not declared at all**. Asking for it is a
       *static* error (pyright reports ``reportAttributeAccessIssue`` at
       the call site); at runtime the attribute is simply absent.
   * - **Value-dependent**
     - *This TYPE supports inversion, this INSTANCE refuses* — a
       zero-coefficient diagonal, a combination of two or more terms
       (whose inverse is named by its split, ``GreenOperator(M, N)``), a
       one-term combination of a non-invertible word, a product with a
       singular factor.
     - ``inverse()`` **is declared** and raises
       :class:`~orpheus.numerics.operator.NotInvertible` **eagerly**, at
       construction of the inverse and never mid-iteration.

The structural leaves are
:class:`~orpheus.numerics.operator.ZeroOperator`, the incoming-ordinate
and periodic masks, the source dyads
(:class:`~orpheus.numerics.elementary_operators.RankOneOperator`), and the
transport source leaves —
:class:`~orpheus.sn.operators.streaming.StreamingOperator` (:math:`L`),
:class:`~orpheus.transport.operators.scattering.ScatteringOperator`
(:math:`S`),
:class:`~orpheus.transport.operators.fission.FissionOperator`
(:math:`F`), and the boundary operator
:class:`~orpheus.sn.operators.boundary.SNBoundaryOperator` (:math:`B`).
For each, ``op.inverse()`` does not type-check — the absence *is* the
honest surface, and the compiler enforces it.

The value-dependent operators are
:class:`~orpheus.numerics.elementary_operators.DiagonalOperator`,
:class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`,
and the composers when their invertibility fails a value test
(:class:`~orpheus.numerics.operator.OperatorSum` of two or more terms,
or of one term whose word is not invertible;
:class:`~orpheus.numerics.operator.OperatorProduct` with a singular
factor). They *always* declare ``inverse()`` (the type *can* invert),
and refuse loudly and eagerly when the specific values do not permit it.

.. _typeguard-bridge:

The checked bridge — a PEP-647 ``TypeGuard``
--------------------------------------------

The predicate is a *runtime* fact; ``inverse()`` living only on some
classes is a *static* fact. The bridge that converts one into the other
is a pair of free functions,
:func:`~orpheus.numerics.operator.invertible` and
:func:`~orpheus.numerics.operator.adjointable`, each a PEP-647
``TypeGuard`` narrowing a
:class:`~orpheus.numerics.operator.LinearOperator` to the
:class:`~orpheus.numerics.operator.SupportsInverse` /
:class:`~orpheus.numerics.operator.SupportsAdjoint` narrowing target:

.. code-block:: python

   if invertible(op):          # runtime check on op.is_invertible
       y = op.inverse().apply(b)   # pyright now permits .inverse() — no cast

**The runtime check IS the static permission.** You cannot obtain the
permission without executing the check, and deleting a guard un-narrows
the call so CLI pyright REDs — the guards are *type-load-bearing* (this
is verified as a static tooth: spec §39.1). This finally fulfils the
original charter of the
:class:`~orpheus.numerics.operator.SupportsInverse` /
:class:`~orpheus.numerics.operator.SupportsAdjoint` Protocols (a static
contract backed by a runtime property) through a *checked* bridge — the
carve deleted all four ``cast(SupportsInverse, …)`` sites and all ten
``solve`` / ``apply_transpose`` ``# type: ignore`` comments they used to
require.

Two subtleties fix the exact construct:

- **``TypeGuard``, deliberately NOT ``TypeIs``.** The predicate is
  value-dependent: a zero-coefficient multiplier structurally *has*
  ``inverse()`` while reporting ``is_invertible = False``. Only the
  *one-directional* promise is honest — ``True`` licenses the call;
  ``False`` makes no static claim (a ``TypeIs`` would wrongly narrow the
  negative branch too, asserting the operand is *not* a
  ``SupportsInverse`` when structurally it may still be one).
- **A free function, not a method.** PEP 647 narrowing applies only
  through a call expression, and a method form narrows its first
  *explicit* argument, never ``self`` — so there is no
  ``op.is_invertible``-style property spelling that could narrow the
  operand. The narrowing target
  :class:`~orpheus.numerics.operator.SupportsInverse` was *promoted* to
  **extend** :class:`~orpheus.numerics.operator.LinearOperator`, so a
  guarded branch keeps the whole algebra (``apply``,
  :attr:`~orpheus.numerics.operator.LinearOperator.H`, the composition
  dunders) alongside the licensed ``inverse()``.

.. _base-hosting-rule:

The base-hosting rule
---------------------

**A method lives on the base** :class:`~orpheus.numerics.operator.LinearOperator`
**iff a universal realization exists.**

- :attr:`~orpheus.numerics.operator.LinearOperator.H` **is base-hosted**:
  the Hilbert adjoint has one generic realization — the
  ``AdjointOperator`` wrapper that applies the metric once and delegates
  to ``apply_transpose`` — valid for *any* adjointable operator, so
  ``.H`` is defined once on the base with an eager
  :class:`~orpheus.numerics.operator.MissingAdjoint` gate.
- ``inverse()``, ``solve``, and ``apply_transpose`` are **NOT
  base-hosted**: there is no universal inverse (each structure inverts
  differently — a diagonal by reciprocal, a triangular sweep by
  forward-substitution, a full loss by a Neumann splitting), no universal
  transpose realization, and no universal solve. Each lives per-class,
  exactly where its realization exists.

This is why the structural non-invertibility surface *works*: because
``inverse()`` is not on the base, a class that omits it genuinely has no
such attribute, and ``ZeroOperator().inverse()`` is a static error
rather than a stub that raises.

.. _design-b-native-solve:

Design B — ``solve`` pruned to native realizations
--------------------------------------------------

The realization verb ``solve`` is now present **only where a native
realization exists** — never as an exists-but-raises stub, and never
duplicating what ``.inverse().apply`` already does. This executes the
"one public surface = predicate + operator-returning method" ruling
(taxonomy §11): *solving with an operator IS applying its inverse
object*, ``A.inverse().apply(b)``.

.. (V&V scope note) The inverse-as-operator keystone (#226 Phase 2):
   applying an operator's inverse OBJECT equals invoking its native
   realization verb ``solve``. A foundation software invariant (no
   eigenvalue / flux claim); the label is wired to the bit-identity
   gate ``tests/gates/sn/operators/test_inverse_operator_equivalence.py``
   (``(L+C).inverse().apply(b) == (L+C).solve(b)`` for the sweep-invertible
   loss operator, plus the seed-drop and returned-surface-type checks).

.. math::
   :label: inverse-as-operator

   A^{-1} b \;=\; \texttt{A.inverse().apply(b)} \;=\; \texttt{A.solve(b)}

.. implements:: inverse-as-operator
   :by: orpheus.numerics.operator.InverseOperator.apply

   **Implemented by** the keystone as a body rather than a claim:
   ``return self.inner.solve(x)``. There is no separate inverse machinery to
   drift — applying the inverse *object* runs the operator's own ``solve``,
   by construction.

.. implements:: inverse-as-operator
   :by: orpheus.sn.operators.sweep_operator.SweepOperator.apply

   **Implemented by** the same delegation on the concrete
   :math:`(L+C)` instance this equation is written for: ``return
   self.inner.solve(rhs)``, i.e. the WDD sweep. Reached through the inverse
   object or through ``solve``, the sweep is bit-identically one call.

   ⛔ Deliberately **not** declared:
   :meth:`GreenOperator.apply <orpheus.numerics.green_operator.GreenOperator.apply>`.
   Its forward :class:`~orpheus.numerics.operator.OperatorSum` carries no
   ``solve`` at all, so it is precisely the case this identity does **not**
   cover — a driver-realized inverse *action*, not a native inverse.

For the sweep-invertible loss operator :math:`(L+C)` the native ``solve``
IS the WDD sweep, so this keystone reads: applying the inverse object runs
the same sweep the operator's own ``solve`` runs — no separate inverse
machinery.

**Deleted** (the algebra-closed and driver-realized kinds):

- :class:`~orpheus.numerics.operator.OperatorSum` — a combination of two
  or more terms has no inverse of its own (:eq:`combination-inverse`); the
  inverse of a split :math:`M - N` is driver-realized by the
  :class:`~orpheus.numerics.green_operator.GreenOperator` (the
  preconditioned splitting), not a substrate verb. A one-term combination
  :math:`cA` is algebra-closed (next bullet). The sweep-invertible atom
  :class:`~orpheus.sn.operators.streaming.StreamingCollisionOperator`,
  whose expansion is :math:`L + C`, keeps its own direct-sweep ``solve`` —
  that IS a native realization.
- :class:`~orpheus.numerics.operator.IdentityOperator`,
  :class:`~orpheus.numerics.elementary_operators.PermutationOperator`, the
  one-term :class:`~orpheus.numerics.operator.OperatorSum` :math:`cA`,
  :class:`~orpheus.numerics.operator.TensorProductOperator` — the
  **algebra-closed** kinds, whose inverse is itself a first-class
  *forward* operator (a permutation's inverse is a permutation, a
  scaling's is a scaling): solving is just ``.inverse().apply``.
- the reflective boundary shim's forward.

**Kept** (the native-realization face, what the wrap-delegate inverse
family wraps): :class:`~orpheus.numerics.elementary_operators.DiagonalOperator`
(with its value guard, now raising
:class:`~orpheus.numerics.operator.NotInvertible`),
:class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`,
the sweep composites, the mixin's un-invert, and
:class:`~orpheus.numerics.operator.OperatorProduct` — whose ``solve``
**re-routes** through each factor's canonical surface:

.. (vv-status rationale) Representational identity — the factor-wise
   ``OperatorProduct.solve`` re-route (Design B), NOT a solver claim
   (no eigenvalue / flux). The verifiable content is the §40 re-route
   gate battery in ``tests/gates/numerics/test_operator.py`` (the dense
   ``np.linalg.solve`` anchor + the five-row factor-kind matrix vs the
   pre-carve baseline + the Mode-11 execution sentinel) and the §13 I2
   functoriality gate ``(AB)^{-1} = B^{-1}A^{-1}``.
.. vv-status: product-solve-reroute documented

.. math::
   :label: product-solve-reroute

   (A_1 A_2 \cdots A_n)^{-1} b
   \;=\;
   A_n^{-1}\Bigl(\cdots A_2^{-1}\bigl(A_1^{-1} b\bigr)\Bigr) ,

each :math:`A_i^{-1}` applied as ``A_i.inverse().apply``.

.. implements:: product-solve-reroute
   :by: orpheus.numerics.operator.OperatorProduct.solve

   **Implemented by** the equation transcribed: a loop over
   :attr:`~orpheus.numerics.operator.OperatorProduct.factors` from left to
   right, ``value = factor.inverse().apply(value)``. The reversal of factor
   order *is* the whole content, and it is executed rather than
   asserted. Note the recursion goes through each factor's canonical
   ``.inverse().apply`` surface and not through a factor ``solve`` — which
   is what makes the re-route total over the kinds whose own ``solve``
   Design B retired.

The re-route is **bit-identical per factor kind** — each inverse object
delegates to the same realization the factor's own ``solve`` used to —
AND **total over the solve-retired kinds**: a permutation factor, whose
own ``solve`` Design B deleted, composes through its ``.inverse().apply``
(a permutation's inverse is a first-class forward), and a scalar inside a
word moves out to the coefficient (:eq:`word-normal-form`), so
``(2.5·D2) @ D1`` is the one-term combination :math:`2.5\,(D_2 D_1)`,
solved as :math:`2.5^{-1}(D_2 D_1)^{-1}` (`[M]` 2026-10-20, the test's own
note: still bit-identical to the pre-carve baseline). A factor that is a
combination of two or more terms is not invertible, so a word holding one
is not; the baseline's sum-factor row is re-posed on the Green of the
named split, ``GreenOperator(I, −DS)`` followed by :math:`D_1^{-1}`, at the
driver's tolerance. The re-route is
gated at spec §40 by a structurally-independent dense
``np.linalg.solve(as_matrix, q)`` anchor plus a five-row factor-kind
matrix against a pre-carve baseline snapshot — with a Mode-11
counter-sentinel proving ``OperatorProduct.solve`` actually *executes*
under ``(A@B).inverse().apply`` (a value gate spelled ``b.inverse().apply
(a.inverse().apply(q))`` on both sides would be tautological).

The exception successors
------------------------

``MissingCapability`` split into **two** ``TypeError`` successors, one
per axis:

- :class:`~orpheus.numerics.operator.NotInvertible` — the inverse-axis
  refusal, raised eagerly by ``inverse()`` overrides (the
  value-dependent arm).
- :class:`~orpheus.numerics.operator.MissingAdjoint` — the adjoint-axis
  refusal, raised eagerly by
  :meth:`~orpheus.numerics.operator.LinearOperator.adjoint` /
  :attr:`~orpheus.numerics.operator.LinearOperator.H` and by the
  composer ``apply_transpose`` law bodies.

Both parent to :class:`TypeError`, carrying the retired
``MissingCapability``'s public contract forward: **no ``except`` clause
written against the old gate changes meaning**. (The migration was
staged: at wave W1 ``NotInvertible`` was born as a ``MissingCapability``
subclass so every landed ``pytest.raises(MissingCapability)`` stayed
green by inheritance while the new keystone went live; wave W2
re-parented both to ``TypeError`` and deleted the old class.)

.. _eager-adjoint-behavior-change:

The one behavior change — eager ``.H``
--------------------------------------

The carve is otherwise behavior-preserving; it has **exactly one**
observable behavior change (spec §38). Before, ``A.H`` on a
non-adjointable ``A`` *succeeded* — it constructed the wrapper
unconditionally — and the refusal was **lazy**, deferred to the
wrapper's first ``.apply``. Now
:meth:`~orpheus.numerics.operator.LinearOperator.adjoint` raises
:class:`~orpheus.numerics.operator.MissingAdjoint` **eagerly at
construction**:

.. code-block:: python

   def adjoint(self):
       if not adjointable(self):
           raise MissingAdjoint(...)   # eager — was lazy at .apply
       return AdjointOperator(self)

A wrapper that could only fail at its first ``.apply`` is precisely the
broken-stub anti-pattern this module refuses; the
:func:`~orpheus.numerics.operator.adjointable` guard doubles as the
static bridge (the wrapper's constructor consumes the narrowed
:class:`~orpheus.numerics.operator.SupportsAdjoint`). The guard in
``adjoint()`` answers the first of the adjoint's two questions (a
transpose is coded); the wrapper's constructor answers the second, and
refuses just as eagerly when the adjoint is not
:func:`~orpheus.numerics.operator.posed`
(:ref:`operator-adjoint-two-questions`).

.. _design-c-false-dichotomy:

What was tried and rejected — the per-class-casts vs base-declaration false dichotomy
-------------------------------------------------------------------------------------

The design that Design C *replaced* framed the choice as a dichotomy
between two unappealing options, and the resolution was to recognise the
dichotomy as false (taxonomy §16 record):

- **Option A — declare ``inverse()`` on the base.** Then every call site
  type-checks, but a
  :class:`~orpheus.numerics.operator.ZeroOperator` (which mathematically
  has no inverse) would inherit a method it cannot honour — demoting the
  compiler's ability to catch ``Zero.inverse()`` misuse from a *static
  error* to a *runtime raise*. The honest "this type has no inverse"
  signal is lost.
- **Option B — keep ``inverse()`` per-class and ``cast`` at every call
  site.** Then structural absence is preserved (a static error on
  ``Zero.inverse()``), but every composer body that calls ``op.inverse()``
  on a ``LinearOperator``-typed operand needs a ``cast(SupportsInverse,
  op)`` and a ``# type: ignore`` — an *unchecked* assertion that could
  drift from the runtime truth exactly as the frozenset did.

The false premise was that *structural* absence and *value-dependent*
refusal are the same phenomenon. They are not: the
:class:`~orpheus.numerics.operator.ZeroOperator` case is structural
(Option A's failure), the zero-coefficient
:class:`~orpheus.numerics.elementary_operators.DiagonalOperator` case is
value-dependent (a method that *should* exist and refuse). **Design C
splits them** — structural leaves omit the method (Option B's win,
static error), value-dependent operators declare it and raise
``NotInvertible`` (Option A's ergonomics, honest runtime refusal) — and
replaces the *unchecked* ``cast`` (Option B's cost) with the *checked*
``TypeGuard`` bridge, which certifies the narrowing at runtime. The two
false horns dissolve because the two phenomena were never one.

.. note:: **What the static layer can and cannot certify.**

   Do NOT annotate a parameter with
   :class:`~orpheus.numerics.operator.SupportsInverse` to *demand*
   invertibility: the static layer can certify only **spelling** (the
   method exists on the class), never **solvability** (the value-level
   predicate). A zero-coefficient
   :class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`
   satisfies ``SupportsInverse`` structurally yet is not invertible.
   Guard with :func:`~orpheus.numerics.operator.invertible` at the
   ``LinearOperator``-typed call site instead — and only there, since a
   ``TypeGuard`` **replaces** (does not intersect) the declared type, so
   guarding an already-concrete operand would widen it.


.. _composition-algebra:

Composition algebra
===================

The operators between two fixed spaces :math:`V \to W` form a real vector
space :math:`\mathcal L(V, W)`, and under composition they form a monoid
(associative, with the identity as unit, not commutative). Package S2 of the
numerics untangling (2026-10-20; rulings 23 and 50–54 of
``.claude/plans/numerics_untangling.md``) made the two composites of
:mod:`orpheus.numerics.operator` realise exactly those two structures and
nothing more:

* :class:`~orpheus.numerics.operator.OperatorSum` is a **formal linear
  combination**, an element of the free vector space on operator words: a
  finite map :math:`w \mapsto c_w` from words to non-zero real
  coefficients. It is unordered for equality and for hashing, and it keeps
  the order in which its terms were first inserted for one purpose only,
  the floating-point fold of ``apply``. Its terms are read through
  :attr:`~orpheus.numerics.operator.OperatorSum.terms`, a tuple of
  ``(coefficient, word)`` pairs.
* :class:`~orpheus.numerics.operator.OperatorProduct` is a **word**, an
  element of the free monoid: a flattened tuple of :math:`n \ge 2` factors,
  read through :attr:`~orpheus.numerics.operator.OperatorProduct.factors`
  (left to right, so ``A @ B`` is ``(A, B)``).
* A **word** is an atom or a product. An **atom** is any operator that is
  neither a sum nor a product: a leaf such as the collision multiplier, a
  fused atom such as the sweep-invertible
  :class:`~orpheus.sn.operators.streaming.StreamingCollisionOperator`, a
  Riesz leg, or a formal arrow (an adjoint, a dual, an inverse).

Every ``+``, ``-``, unary ``-``, ``α *`` and ``/ α`` routes through one
constructor, :func:`~orpheus.numerics.operator.linear_combination`, and
every ``@`` through one constructor,
:func:`~orpheus.numerics.operator.composition`. Both **normalise** what they
return, so each law below is an equality of the representation (``==``
between the two spellings is ``True``), not a theorem about values that a
test has to approximate.

The combination: its normal form and its laws
---------------------------------------------

The normal form of a combination is

.. math::
   :label: combination-normal-form

   A \;=\; \sum_{w \in \mathcal W} c_w\, w ,
   \qquad c_w \in \mathbb R \setminus \{0\},
   \qquad
   A + B = B + A, \quad (A + B) + C = A + (B + C),

with :math:`\mathcal W` a finite set of words, no word a sum, no word the
zero map, and no two words with the same key (below). The abelian-group
laws hold as equality because :func:`~orpheus.numerics.operator.linear_combination`
**flattens** an operand that is itself a combination (its terms enter with
their coefficients scaled) and the equality reads the multiset of terms.
So ``(A + B) + C`` and ``A + (B + C)`` are one three-term combination, and
``A + B == B + A`` with equal hashes.

.. implements:: combination-normal-form
   :by: orpheus.numerics.operator.linear_combination

   **Implemented by** the constructor: it flattens a combination operand,
   collects the terms by their key in first-insertion order, drops a zero
   coefficient and absorbs a zero operand, and only then mints the
   :class:`~orpheus.numerics.operator.OperatorSum`.

.. implements:: combination-normal-form
   :by: orpheus.numerics.operator.OperatorSum

   **Implemented by** the class's equality and hash, which read the frozen
   set of ``(key, coefficient)`` pairs and the two ends, never the order.

The scalar laws are the collection of like terms:

.. math::
   :label: combination-scalar-laws

   \alpha\,(A + B) \;=\; \alpha A + \alpha B,
   \qquad
   (\alpha + \beta)\,A \;=\; \alpha A + \beta A,
   \qquad
   A + A \;=\; 2A .

Two terms **collect** when their words have the same key, and the key is
the algebra's own (``_algebra_key`` in :mod:`orpheus.numerics.operator`):

* an atom is keyed by its **object identity**, never by its own
  ``__eq__``. The free vector space here is the free vector space on
  operator OBJECTS: two separately built collision multipliers stay two
  terms, because whether two different objects are the same operator is a
  question the algebra cannot answer. It also keeps an atom's ``__eq__``
  out of the algebra, so the mutable dataclass
  :class:`~orpheus.sn.operators.streaming.StreamingOperator`, whose
  ``__hash__`` is ``None``, sums, compares and collects like any other atom;
* a **formal arrow** (:class:`~orpheus.numerics.operator.AdjointOperator`,
  the dual arrow, :class:`~orpheus.numerics.operator.InverseOperator`) is
  keyed by its kind and its inner's key (an adjoint also by the identification it is relative to, so ``A.adjoint(d) == A.adjoint(d)`` and ``A.adjoint(d) != A.H`` for a label
  identification ``d``). ``A.H`` mints a fresh wrapper on
  every call (``A.H is A.H`` is ``False``), yet ``A.H == A.H`` is ``True``
  and ``A.H + A.H`` collects to ``2·A.H``. Memoising the wrappers was the
  rejected alternative: it would make equality depend on a cache;
* a **Riesz leg** (:class:`~orpheus.numerics.operator.RieszLeg`) is keyed by
  its Riesz pair, so two legs minted apart from one pair are equal and
  collect, and the leg that raises into :math:`V` is the lowering leg at the
  partner of :math:`V`;
* a combination is keyed by its structure (the frozen set of
  ``(key, coefficient)`` pairs and its ends), and a word by the tuple of
  its factors' keys.

.. implements:: combination-scalar-laws
   :by: orpheus.numerics.operator.linear_combination

   **Implemented by** the collection loop of the constructor, which adds the
   coefficients of terms whose keys are equal.

The zero and the unit are laws of the same constructor:

.. math::
   :label: combination-zero-and-unit

   0 \cdot A \;=\; A - A \;=\; 0_{V \to W},
   \qquad
   A + 0 \;=\; A,
   \qquad
   1 \cdot A \;=\; A .

* Every zero is **absorbed**: a zero coefficient drops its term, and a zero
  operand (:class:`~orpheus.numerics.operator.ZeroMorphism`,
  :class:`~orpheus.numerics.operator.ZeroOperator`, and the scalar ``0``
  that starts ``sum(operators)``) contributes no term.
* A term that cancels and an absorbed zero still **contribute their ends**
  to the agreement of spaces. That is what lets ``A - A`` know that it is
  the zero map :math:`V \to W` and mint
  :class:`~orpheus.numerics.operator.ZeroMorphism` on those spaces. (The
  test-architect's prototype found this law: without it ``A - A`` had no
  spaces.)
* When every operand was a spaceless
  :class:`~orpheus.numerics.operator.PointwiseOperator`, the zero is the
  pointwise :class:`~orpheus.numerics.operator.ZeroOperator`, which is an
  endomorphism at every space by the family law: ``0 · IdentityOperator()``
  is ``ZeroOperator()``. With a non-pointwise operand that declares no
  spaces, the zero cannot be minted and the constructor refuses, naming
  the operand types. That refusal is a declared edge
  (``SCOPE-BOUNDARY[guard]`` on ``_zero_of``): it cannot fire once every
  operator end is a space (ruling 26's case (1) in
  ``.claude/plans/numerics_untangling.md``), which is not yet built.
* A combination of **one** term with coefficient 1 whose own ends are the
  combination's **is** that word: ``1·A is A``, ``-(-A) is A``,
  ``(A + B) - B is B``, ``A + ZeroOperator() is A``.

.. implements:: combination-zero-and-unit
   :by: orpheus.numerics.operator.linear_combination

   **Implemented by** the absorption branch and the one-term collapse at
   the end of the constructor.

.. implements:: combination-zero-and-unit
   :by: orpheus.numerics.operator._zero_of

   **Implemented by** the choice of zero: ``ZeroMorphism`` on the agreed
   spaces, ``ZeroOperator()`` when every operand was pointwise, a refusal
   otherwise.

Applying a combination is a **left fold** over its terms, in insertion
order:

.. math::
   :label: combination-left-fold

   \Bigl(\sum_{i=1}^{n} c_i w_i\Bigr) x
   \;=\;
   \Bigl(\bigl(c_1 w_1 x + c_2 w_2 x\bigr) + c_3 w_3 x\Bigr) + \cdots + c_n w_n x .

The fold fixes the rounding of every multi-term action in one place. A
coefficient :math:`\pm 1` is applied as an addition or a subtraction (no
multiply and no negated temporary), so ``a - b`` is bit for bit
``a + (-1)·b``, and a left-nested spelling ``((A - S) - N) - B`` applies as
``((Ax - Sx) - Nx) - Bx``, bit for bit what the binary sum before S2
computed. The accumulator is mutated in place only once it is a value the
fold's own arithmetic produced, never an operand's output (which may be the
operand's input, or a buffer the operand keeps). That in-place
accumulation is what holds the allocation contract of
``tests/gates/sn/architecture/test_composition_cost.py::test_p3_peak_allocation_per_dof``
(peak at most 4 vectors per degree of freedom): `[M]` 2026-10-20, the
test-architect's prototype measured, on the 2-D Cartesian loss, 3.0102×
before S2, 4.0078× and 4.9985× for two out-of-place folds, and 3.0086× for
the owned in-place fold that shipped (``scratch/numerics_untangling/packages/S2_gate_spec.md`` finding 17).

.. implements:: combination-left-fold
   :by: orpheus.numerics.operator.OperatorSum.apply

   **Implemented by** the method, which hands the terms to the fold; a
   one-term combination instead forwards its extra arguments (see
   :eq:`combination-inverse`).

.. implements:: combination-left-fold
   :by: orpheus.numerics.operator._left_fold

   **Implemented by** the fold itself, shared by ``apply``,
   ``apply_transpose`` and ``assemble`` (the last with ``in_place=False``,
   because a sparse matrix's in-place operators are not its out-of-place
   ones).

The transpose, and the dual arrow, distribute over the terms exactly, with
no metric anywhere:

.. math::
   :label: combination-dual-distributes

   \Bigl(\sum_i c_i w_i\Bigr)^{\mathsf T} \;=\; \sum_i c_i\, w_i^{\mathsf T} .

``OperatorSum.apply_transpose`` is the left fold of the terms' transposes,
and ``OperatorSum.dual()`` is the combination of the terms' dual arrows,
carrying the dual spaces of the sum's own ends (so a sum whose every term
is spaceless keeps the spaces an absorbed zero gave it). The Hilbert
adjoint does **not** distribute in the same way; it is taken once at the
combination's ends, :eq:`composite-adjoint-at-the-ends` on
:doc:`/theory/foundations/operator_adjoint`, where the failed
distribution is recorded with its two measurements.

.. implements:: combination-dual-distributes
   :by: orpheus.numerics.operator.OperatorSum.dual

   **Implemented by** the method, which rebuilds the combination over
   ``w.dual()`` with the coefficients unchanged.

.. implements:: combination-dual-distributes
   :by: orpheus.numerics.operator.OperatorSum.apply_transpose

   **Implemented by** the left fold of the terms' ``apply_transpose``.

A combination is invertible only when it is **one** term:

.. math::
   :label: combination-inverse

   (c\,A)^{-1} \;=\; c^{-1} A^{-1},
   \qquad
   \Bigl(\sum_{i=1}^{n} c_i w_i\Bigr)^{-1}
   \text{ has no formula in the } w_i^{-1} \text{ for } n \ge 2 .

The one-term inverse is algebra-closed: ``(2A).inverse() == 0.5 *
A.inverse()``. A seed travels with it: ``initial_guess`` lives in the output
space of :math:`cA`, so the word's own solve is seeded with it divided by
:math:`c`, and :math:`(\alpha A)^{-1}` seeds :math:`A^{-1}` with
:math:`\alpha x_0` (the S2 spec's Q4). The drivers obey the same law:
``seeded_inverse`` returns a one-term inverse over a seed-accepting word
as it is, so the driver slot and the direct
``.apply(b, initial_guess=…)`` share this one seed law (ruling 67;
:ref:`green-seed-law`).

A sum of two or more terms has **no inverse of its own** (ruling 50):
``is_invertible`` is ``False`` in every spelling order, and ``inverse()``
raises :class:`~orpheus.numerics.operator.NotInvertible` with the message
*"Name its splitting A = M − N and build GreenOperator(M, N)"*. Inversion
does not distribute (:eq:`solve-does-not-distribute`), and the
preconditioned splitting that does invert a sum needs a SPLIT, which term
is implicit, that the sum does not carry: which part is implicit is the
Strategy's choice, never the spelling's. The inverse of :math:`A = M - N`
is :class:`~orpheus.numerics.green_operator.GreenOperator`\ ``(M, N)``
(:ref:`green-operator`).

.. implements:: combination-inverse
   :by: orpheus.numerics.operator.OperatorSum.inverse

   **Implemented by** the method: the one-term inverse, or the refusal.

.. implements:: combination-inverse
   :by: orpheus.numerics.operator.OperatorSum._apply_scaled

   **Implemented by** the one-term action, which forwards the extra
   arguments and divides the seed by the coefficient.

The word: its normal form and its laws
--------------------------------------

.. math::
   :label: word-normal-form

   (A B) C \;=\; A (B C) \;=\; (A, B, C),
   \qquad
   A(\alpha B) \;=\; (\alpha A) B \;=\; \alpha\,(A B) .

:func:`~orpheus.numerics.operator.composition` flattens a product operand
(associativity), and moves the coefficient of a one-term combination out
of the word into an enclosing one-term combination. Three things it does
not do, each by decision:

* It does **not distribute** composition over a sum: ``A @ (B + C)`` stays
  a word whose second factor is a sum. Distributing would change the cost
  of ``apply`` (two applications of :math:`A` instead of one), and ruling
  23 claims only the abelian-group laws and scalar distributivity.
* It does **not drop** an :class:`~orpheus.numerics.operator.IdentityOperator`
  factor: ``A @ I`` is the word ``(A, I)``. Dropping it would change what
  the word's ends infer through a pointwise neighbour, and the unit law of
  the monoid is not claimed.
* It does not collect powers: ``A @ A`` is the word ``(A, A)``.

A word applies right to left, :math:`A_1(A_2(\cdots A_n x))`. Its ends are
read from the factors that declare a space: the domain from the rightmost
non-pointwise factor, the codomain from the leftmost; a spaceless
:class:`~orpheus.numerics.operator.PointwiseOperator` passes its
neighbour's space through, and the adjacent-ends law is checked at
construction through the same pass-through.

.. implements:: word-normal-form
   :by: orpheus.numerics.operator.composition

   **Implemented by** the constructor: the flattening loop and the
   coefficient hoist.

.. implements:: word-normal-form
   :by: orpheus.numerics.operator.OperatorProduct

   **Implemented by** the class: its equality reads the tuple of its
   factors' keys, and its constructor checks the adjacent ends.

The inverse and the transpose of a word are its factors' in reverse order:

.. math::
   :label: word-reversal-laws

   (A_1 A_2 \cdots A_n)^{-1} \;=\; A_n^{-1} \cdots A_2^{-1} A_1^{-1},
   \qquad
   (A_1 A_2 \cdots A_n)^{\mathsf T} \;=\; A_n^{\mathsf T} \cdots A_2^{\mathsf T} A_1^{\mathsf T} .

``OperatorProduct.solve`` runs :math:`A_1^{-1}` first, through each
factor's canonical ``.inverse().apply`` (:eq:`product-solve-reroute`), and
``inverse()`` wraps the word in
:class:`~orpheus.numerics.operator.InverseOperator`. ``apply_transpose``
runs :math:`A_1^{\mathsf T}` first, and ``dual()`` is the reversed word of
the factors' dual arrows, exactly (ruling 53). A word holding a sum of two
or more terms is not invertible, because that factor is not.

.. implements:: word-reversal-laws
   :by: orpheus.numerics.operator.OperatorProduct.solve

   **Implemented by** the left-to-right loop over the factors' inverses.

.. implements:: word-reversal-laws
   :by: orpheus.numerics.operator.OperatorProduct.dual

   **Implemented by** the composition of the factors' dual arrows in
   reverse order; ``apply_transpose`` runs the same order on arrays.

Fused atoms: a realisation is chosen by its owner, never by a spelling
------------------------------------------------------------------------

``+``, ``-`` and ``@`` **never fuse** (ruling 52). Three operators carry an
inverse algorithm that no combination or word has, and each is an
**atom**: it has named legs, its own capabilities, and one method,
``expansion()``, that returns the plain combination or word it realises.

.. math::
   :label: fused-atom-expansion

   \mathrm{expansion}\bigl(\mathrm{SCO}(L, C)\bigr) = L + C,
   \qquad
   \mathrm{expansion}\bigl(\mathrm{SIO}(\mathrm{SCO}, B_{\rm lower})\bigr)
   = L + C - B_{\rm lower},
   \qquad
   \mathrm{expansion}\bigl(\mathrm{WS}(P, A^{-1})\bigr) = P A^{-1} .

.. list-table:: The three fused atoms
   :header-rows: 1
   :widths: 24 18 28 30

   * - Atom
     - Legs
     - What it carries that its expansion does not
     - Built by (its one owner)
   * - :class:`~orpheus.sn.operators.streaming.StreamingCollisionOperator`
       (SCO)
     - ``streaming``, ``diagonal``
     - ``inverse()`` is the WDD sweep
       (:class:`~orpheus.sn.operators.sweep_operator.SweepOperator`);
       ``apply`` is the loss representation's one-walk
       :math:`M(\sigma)\psi`
     - :func:`~orpheus.sn.coupled_system.build_streaming_collision`
   * - :class:`~orpheus.sn.operators.scheduled_invertible.ScheduledInvertibleOperator`
       (SIO)
     - ``invertible``, ``lower``
     - ``inverse()`` is the octant-group forward substitution
     - :class:`~orpheus.sn.splitting.Splitting`, when the schedule labels
       :math:`B_{\rm lower}` implicit (``_sweep_realization``)
   * - :class:`~orpheus.sn.operators.windowing.WindowedSweep` (WS)
     - ``p``, ``sweep``
     - ``apply`` is the moment-emitting sweep, which never builds the
       per-ordinate intermediate
     - :class:`~orpheus.sn.operators.windowing.AngularMomentWindow`
       (``precondition``), selected by ``_angular_representation`` in
       :mod:`orpheus.sn.solver`

The SIO expansion is flattened over the **original** atoms,
:math:`L + C - B_{\rm lower}` with coefficients :math:`1, 1, -1`, never
:math:`\mathrm{SCO} - B_{\rm lower}`: an expansion is algebraic content, and
one that held a fused atom would refer back to a realisation (the S2 spec's
finding 9). The generic algebra treats a fused atom as one term:
``sco - S`` is a two-term combination whose first word is the atom.

.. implements:: fused-atom-expansion
   :by: orpheus.sn.operators.streaming.StreamingCollisionOperator.expansion

   **Implemented by** ``self.streaming + self.diagonal``.

.. implements:: fused-atom-expansion
   :by: orpheus.sn.operators.scheduled_invertible.ScheduledInvertibleOperator.expansion

   **Implemented by** ``self.invertible.expansion() - self.lower``.

.. implements:: fused-atom-expansion
   :by: orpheus.sn.operators.windowing.WindowedSweep.expansion

   **Implemented by** ``self.p @ self.sweep``.

.. dropdown:: First got wrong — the realisation chosen by a dunder (until 2026-10-20)
   :color: muted

   Until S2 each fused class
   subclassed the binary node it specialised, and each was chosen by a type
   test inside a dunder: ``StreamingOperator.__add__`` returned the SCO when
   its right operand was a ``MultiplicationOperator``,
   ``StreamingCollisionOperator.__sub__`` returned the SIO for a masked
   boundary half, and ``BulkAnalysisOperator.__matmul__`` returned the WS for a
   sweep right factor. Two defects followed. (1) The fusion was
   one-directional: ``L + C`` fused and ``C + L`` did not, because Python asks
   the LEFT operand's ``__add__`` first and the transport-level multiplier may
   not import an S\ :sub:`N` class (the layer order). ``C + L`` then built a
   generic sum whose head-preconditioned inverse diverged. No ``__radd__`` can
   repair this: ``C + L`` returns a combination from
   ``MultiplicationOperator.__add__`` before ``StreamingOperator.__radd__`` is
   asked. (2) The realisation, which inverse algorithm runs, was chosen by the
   spelling, where ruling 20 puts it at the Strategy. The alternative
   considered, a registry keyed on the set of atom types that the combination
   would consult on every ``+``, was rejected (design D4 option (b)): it makes
   the generic sum read a realisation table on every addition. `[M]` the S2
   census (``scratch/numerics_untangling/packages/S2_gate_spec.md`` §4, a spy over 12 804 passing tests): each
   dunder had exactly one production site (``build_streaming_collision``,
   ``Splitting``'s fold, ``_maybe_window``), and 78 test sites, 75 of them
   ``L + C``. ``L + C`` is now the plain combination everywhere, equal to
   ``C + L``, and it has no inverse of its own.

**The multiplier broadcasts over every axis its coefficient does not
span.** The plain ``L + C`` applies the collision multiplier
:math:`C = M[\sigma]` by itself, where the fused atom applies
:math:`\sigma` inside its walk. So
:class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`
must act on every bulk the sweep acts on, including the
linear-discontinuous carrier :math:`(N, n_g, \text{spatial},
n_{\rm moments})`: its engine is constant over every bulk axis the
coefficient does not span, the ordinate axis, and on an LD bulk the
trailing spatial-moment axis too, where the cell-constant :math:`\sigma`
multiplies each moment alike, :math:`(\sigma\psi)_k = \sigma\,\psi_k`.
The placement is read by label off the bound spaces when the engine is
minted, ``DiagonalOperator(σ.values, shape=bulk.shape,
spans=bulk.positions_spanned_by(σ.space))``
(:meth:`~orpheus.numerics.space.TensorSpace.positions_spanned_by` returns
the positions the coefficient occupies; until U1b, ``112106eb``, the
multiplier's private helper ``_broadcast_axes`` returned their complement,
and the engine took it as ``broadcast_axes=``). Its gate is
``tests/gates/transport/test_multiplication_operator.py::TestTheCoefficientBroadcastsOverTheAxesItDoesNotSpan``
with its sweep-atom rows in
``tests/gates/sn/operators/test_multiplication_operator_on_the_problem.py`` (the class split by owner in
layer DAG Phase 4; 10 rows over the LD slab, the LD 2-D, the DD slab and the DD 2-D
fixtures, 2 groups each; the DD rows are the controls, whose bulk has no
moment axis): the multiply equals :math:`\sigma` expanded by hand, the
plain sum equals the atom's own action to :math:`8\varepsilon` relative
(`[M]` 2026-10-20 in the test's docstring: at most 2.3e-16 over three seeds
on each fixture), and the assembled diagonal reads the same broadcast bit
for bit.

.. dropdown:: First got wrong — a defect the fusion hid (until 2026-10-20)
   :color: muted

   The engine broadcast :math:`\sigma` over the LEADING ordinate axis
   only, so ``M[σ]`` refused an LD carrier outright. Nothing reached it
   while ``L + C`` fused into the sweep atom, whose walk applies
   :math:`\sigma` itself; once ``+`` stopped fusing, the plain ``L + C``
   reached it, and S2 fixed it at the root (the broadcast read by label)
   rather than re-fusing.

The capability table
--------------------

.. list-table::
   :header-rows: 1
   :widths: 22 26 26 26

   * - Composer
     - ``apply``
     - ``inverse`` / ``solve``
     - ``apply_transpose``
   * - :class:`~orpheus.numerics.operator.OperatorSum`,
       :math:`\sum_i c_i w_i`
     - Every term must have ``apply`` (refused at construction otherwise);
       the left fold :eq:`combination-left-fold`.
     - One term: :math:`(cA)^{-1} = c^{-1}A^{-1}`. Two or more terms:
       **none** (:eq:`combination-inverse`); no general algorithm exists
       for :math:`(A + B)^{-1}` from :math:`A^{-1}, B^{-1}`
       (Sherman-Morrison-Woodbury applies only under low-rank structure —
       which the boundary block :math:`B` HAS, unlike the bulk :math:`C`,
       :math:`L`; :ref:`the scoped statement <smw-low-rank-exception>`).
       The inverse of a split :math:`M - N` is
       ``GreenOperator(M, N)``.
     - Every term must have ``apply_transpose``;
       :eq:`combination-dual-distributes`.
   * - :class:`~orpheus.numerics.operator.OperatorProduct`,
       :math:`A_1 \cdots A_n`
     - Every factor must have ``apply``; right to left.
     - Every factor invertible; :math:`A_n^{-1}\cdots A_1^{-1}`
       (:eq:`word-reversal-laws`), wrapped as
       :class:`~orpheus.numerics.operator.InverseOperator`.
     - Every factor must have ``apply_transpose``; reversed.
   * - :class:`~orpheus.numerics.operator.IdentityOperator`
       (:math:`I`)
     - Trivially yes.
     - ``inverse()`` returns the same instance: :math:`I^{-1} = I`.
     - Trivially yes: :math:`I^T = I`.
   * - :class:`~orpheus.numerics.operator.ZeroOperator`
       (:math:`0`, pointwise) and
       :class:`~orpheus.numerics.operator.ZeroMorphism`
       (:math:`0_{V\to W}`)
     - Trivially yes (returns the zero of the codomain).
     - **None.** The zero map is not invertible, and neither class
       declares ``inverse()``.
     - Trivially yes (returns zero).

The closure rules above are advertised by the recursive
:attr:`~orpheus.numerics.operator.LinearOperator.is_invertible` /
:attr:`~orpheus.numerics.operator.LinearOperator.is_adjointable`
predicates and enforced by **eager guards** at composition time (an
``apply`` mismatch raises ``TypeError``, a non-adjointable ``.H`` raises
:class:`~orpheus.numerics.operator.MissingAdjoint`, a value-dependent
``inverse()`` raises :class:`~orpheus.numerics.operator.NotInvertible`),
never mid-iteration. A combination carries no ``solve`` verb at all
(Design B): solving with it IS applying its inverse object,
``.inverse().apply``, which exists for one term and is refused for two or
more. Because the zero is absorbed, ``A + 0`` is ``A`` itself, so a
consumer that spells :math:`L = A + 0` and asks for its inverse receives
:math:`A^{-1}`, never :math:`A^{-1} + 0^{-1}`.

Gotchas
-------

* **Collection is exact only where the coefficient arithmetic is.** The
  coefficients are floats, and ``__eq__`` carries no tolerance (no
  ``Fraction`` either). On dyadic coefficients the laws are exact; on
  others they are not: `[M]` 2026-10-20, ``0.1·A + 0.2·A − 0.3·A`` is the
  one-term combination :math:`5.551115123125783\times10^{-17}\cdot A`, not
  the zero, and ``(0.1A + 0.2A) + 0.3A != 0.1A + (0.2A + 0.3A)``. This is
  recorded as a RECORD row of the gate file (c05), not hidden.
* **Identity, not value, decides collection.** ``I = IdentityOperator();
  I - I`` is ``ZeroOperator()``, but ``IdentityOperator() -
  IdentityOperator()`` (two instances) is a two-term combination (`[M]`
  2026-10-20). The same holds for two separately built ``L``.
* **A collapse can hand back a shared atom.** ``(A + B) - B is B``.
  A collapsed combination hands back the one shared leaf, so a tag written
  onto a combination after construction would mutate that leaf for every
  holder; production writes no such tag (the block and system role tags
  retired with W0, with no replacement; the S2 spec's finding 8).
* **The dunders' static return type is the base type.** ``a + b`` can
  return an atom, a zero or a combination, and ``a @ b`` a word or a
  one-term combination, so each is annotated ``LinearOperator``. No
  automated gate runs pyright on ``tests/`` (the ratchet checks
  ``orpheus/`` only), so the ``assert_type`` pins in the typed-apply test
  module are a hand check.
* **Hashing a posing hashes its operators.** A pencil whose ``lhs``
  collapsed to an unhashable atom (``StreamingOperator``) raises on
  ``hash(pencil)``. `[M]` the S2 census: 0 pencil ``==`` or ``hash``
  events; a rider, not a defect.
* **Flattening moves bits where a named sum was right-nested.** The
  homogeneous loss :math:`C - K_{\rm iso}` with
  :math:`K_{\rm iso} = S + 2\Sigma_2^{\mathsf T}` (a named property) now
  folds as :math:`(Cx - Sx) - 2\Sigma_2^{\mathsf T}x`, where before S2 it
  was :math:`Cx - (Sx + 2\Sigma_2^{\mathsf T}x)`. The library mixtures
  carry :math:`\Sigma_2 = 0` and move nothing; the frozen coda record
  ``homo_2eg_n2n`` moved at :math:`A_{00}` by 1 ulp and was re-baselined,
  that row alone, under the three principled-equivalence conditions of
  ``vv-principles`` (ruling 54: the intermediates are named terms, the
  raw-mixture reference class is the independent anchor and stays green
  unchanged, the drift is one more level of addition). Keeping
  :math:`K_{\rm iso}` an atom so the bytes stay was rejected: it re-welds
  what ruling 52 removed. The S\ :sub:`N` loss
  ``LC − S − N2N − B_a`` is left-nested and does not move.

.. dropdown:: First got wrong — what S2 retired, and why (2026-10-20)
   :color: muted

   * ``ScaledOperator`` (ruling 51). :math:`\alpha A` is the one-term
     combination; its algebra-closed inverse :math:`(\alpha A)^{-1} =
     \alpha^{-1}A^{-1}` moved with it. Its constructor refused a zero scalar
     as degenerate, which is why :math:`0\cdot A` was unspellable before S2
     (the pencil's :math:`\sigma = 0` member and the boundary realizer's
     :math:`\alpha = 0` branch both worked around it); the zero is now the
     empty combination.
   * The binary node accessors ``.a`` / ``.b`` on sums and products, and
     ``ScaledOperator``'s ``.scalar`` / ``.op``: the n-ary ``terms`` and
     ``factors`` replace them.
   * The sum's **head contract**: ``OperatorSum.is_invertible`` read the
     first-spelled term, and ``OperatorSum.inverse`` built a
     ``GreenOperator`` whose preconditioner was that head, so the spelling
     chose the algorithm (``(-S) + A`` refused, ``C + L`` diverged). An
     unordered sum has no head, so the contract could not survive in any
     form. `[M]` the S2 census: production never used it (the left-spine
     walk ran 52 times, all from tests; every production inverse of a loss
     goes through ``Splitting.implicit.inverse()``), and 5 tests pinned it.
     Its replacement is the named split (:ref:`green-operator`).
   * ``SumOfTensorProductsOperator`` (design D8): an ordered :math:`n`-term
     sum of tensor products that summed its summands by hand, with no
     production consumer. A sum of tensor products is now a combination whose
     words are :class:`~orpheus.numerics.operator.TensorProductOperator`;
     whether separability earns its own type is #260.

Numerical evidence
------------------

* ``tests/gates/numerics/test_linear_combination.py``
  (``foundation``; 39 functions, 40 rows, each declaring the rows it rests
  on, at the count below; since layer DAG Phase 2 its five S\ :sub:`N`
  rows, c33, c34, c35, c37 and c40, are
  ``tests/gates/sn/operators/test_linear_combination_sn.py``): `[M]`
  2026-10-20 on the worktree, 40 of 40 pass, with the 10 LD
  broadcast rows beside them (50 of 50, ``python -O -m pytest``). On the
  tree before S2, 29 of the 40 were red and 11 green; the 11 green rows
  are the contracts the carve had to keep (the fold, the word's
  application order, the reciprocity rows).
* The mutation battery, `[M]` 2026-10-20 by the test-architect on a
  prototype of the ruled design (``scratch/numerics_untangling/packages/S2_gates/battery/``): 33 arms, a
  positive control that reddens 15 rows, and every one of the 35 modelled
  rows reddened by at least one arm. The four S\ :sub:`N` atom rows (c32 to
  c35) have no prototype arm; their mutation is named in the spec.
* The bit-identity instrument (``scratch/numerics_untangling/packages/S2_gates/s2_bit_probe.py``; seven
  fixtures, 70 entries): on the prototype, 55 entries SAME and the 10
  ``homogeneous_A2g_n2n`` entries MOVED by at most 8.8e-16 relative (the
  right-nested :math:`C - K_{\rm iso}` above, on a fixture with a
  manufactured :math:`\Sigma_2`); a right-fold control arm moved 20. The
  S\ :sub:`N` loss's fold order is invisible on every library fixture
  (:math:`N_{2n}` applies as zero and :math:`S`, :math:`B_a` have disjoint
  supports), so a bit claim about it is made on the manufactured
  (n,2n) slab, where the wrong fold moves 1.4e-16.

When a composed within-group operator meets the Krylov accelerator's
:mod:`scipy.sparse.linalg` interface, the ORPHEUS↔scipy boundary is
crossed at a **single** site internal to
:class:`~orpheus.numerics.iteration.KrylovAcceleration`: one ravel-aware
adapter ``_as_scipy_linop(carrier_matvec, template, n)`` lifts the flat
scipy vector to the typed carrier (via ``from_flat``), runs the
carrier-space matvec, and ravels the result back — so both the system
matvec and the preconditioner route through one source of truth (#257
S7; the per-operator ``build_transport_linear_operator`` scipy wrappers
it replaced are retired). The system matvec is the named carrier-space
closure ``loss_minus_gains`` — the invertible resolvent minus the lagged
coupling gains, :math:`(L{+}C)\,\psi - \sum_{\rm gains} g\,\psi`, i.e.
the honest full within-group operator :math:`A = L + C - S - N_{2n} - B`
applied (the gains are the two collision gains :math:`S` and
:math:`N_{2n}` and the boundary reflection :math:`B`) — which reads like
the operator rather than ravel plumbing.
Because it is expressed purely through the operator algebra, it is the
discretisation-agnostic form a unified cross-solver iteration driver
(SN / MoC / CP / diffusion, Issue #14) consumes without knowing which
transport discretisation produced the triple. A future consumer needing
a standalone operator→scipy adapter (e.g. a DSA preconditioner built as
an operator, Issue #2) should **generalise** ``_as_scipy_linop`` to
accept an ``op.apply`` callable, **not** resurrect the retired flat-only
``as_scipy_linop`` twin.


.. _intrinsic-operator-types:

The intrinsic operator types
============================

The maps of the algebra fall into a three-way partition by what their
action *returns* — the grand report §5.6 **suffix law**. An
**Operator** carries a field to a field: the local multiplication
:math:`C = M[\sigma_t]` (the collision diagonal, §5.7) and the
streaming leaf :math:`L` are its transport instances. A **Kernel** is
the nonlocal refinement — an Operator whose output at a point
*integrates* the input across an axis — realized by the two Boltzmann
emission kernels, scattering :math:`S = R\circ\Lambda\circ M` and
fission :math:`F = |\chi\rangle\langle\nu\Sigma_f|`. A **Functional**
is the disjoint sibling that maps a field to a **scalar** — the
reaction-rate integrals behind the :math:`k`-eigenvalue. The
discriminator between the local Operator and the nonlocal Kernel is
**locality**: multiplication is the diagonal sub-algebra, whose output
at a phase-space point reads the input only there, and the kernels are
everything off-diagonal. The three type sections below develop this
partition in order — the diagonal / multiplication Operator, then the
Functional, then the two integral Kernels — and the full codomain
partition with its type-system table is set out in
:ref:`functional-category`.

.. note::

   **Where the axis marginal sits.** Campaign 1 CS4b added a third
   kind of nonlocal map: the **axis marginal** —
   :class:`~orpheus.numerics.axis_marginal.AxisRetractionOperator` (fibre
   integration over one named axis), its
   :class:`~orpheus.numerics.axis_marginal.AxisSectionOperator` and its
   closed-form adjoint, the pullback
   :class:`~orpheus.numerics.axis_marginal.AxisPullbackOperator`, in
   their own module, :mod:`orpheus.numerics.axis_marginal`. By the
   locality discriminator these are **nonlocal**: the retraction's
   output at a point reads the input at every index of the collapsed
   axis. `[M]` they do NOT conform to the
   :class:`~orpheus.transport.operators.integral_kernel_operator.IntegralKernelOperator`
   Protocol (no ``kernel`` member) — deliberately, because the
   "kernel" they would expose is the axis's covector of integration,
   the unit read in the chart opposite to the slot's (:math:`m = G_k u` in a
   slot of the unit's own chart), built from the unit and the form the bound
   spaces already carry, and no consumer wants a second copy of it. They
   are plain :class:`~orpheus.numerics.operator.LinearOperator`\ s born
   bound, built downstream of the SPACE (``AxisRetractionOperator.of(space,
   label)``) rather than by a Problem or a materials record.
   Their admission is not an operator-algebra question at all — it is
   the collapse doctrine's — which is why the pair is developed on
   :doc:`/theory/foundations/spaces` (:ref:`spaces-collapse-pair`) and
   only pointed at from here.


.. _diagonal-operator:

Diagonal operator on a tagged axis
==================================

The simplest non-trivial operator beyond the composition primitives
is the **diagonal-on-an-axis** operator
:class:`~orpheus.numerics.elementary_operators.DiagonalOperator`. It is
minted with a fixed domain shape and the positions its coefficient
spans, ``DiagonalOperator(coefficient, *, shape, spans)``. For a 1-D
weight vector :math:`w \in \mathbb{R}^N` on one position ``k``
(``spans=(k,)``, with ``shape[k] == N``), its action on an element
:math:`x` of shape ``shape`` is elementwise multiplication along that
position:

.. (vv-status rationale) Verified by
   ``tests/gates/numerics/test_diagonal_operator.py`` — apply against
   ``np.einsum`` reference on randomised tensors, self-adjointness,
   and round-trip ``apply ↔ solve`` bit-identity.
.. vv-status: diagonal-operator-action documented

.. math::
   :label: diagonal-operator-action

   (D x)_{\ldots,\,n,\,\ldots}
   \;=\; w_n \, x_{\ldots,\,n,\,\ldots}.

.. implements:: diagonal-operator-action
   :by: orpheus.numerics.elementary_operators.DiagonalOperator.apply

   **Implemented by** ``self.placed_coefficient * coordinates(x, self.shape, ...)``:
   the coefficient was placed once, when the operator was built
   (``placed_coefficient`` is the coefficient expanded, as an
   ``np.expand_dims`` view, on every position it does not span), and the
   operand is parsed at the exact domain shape on every run before the
   multiply. The placement is what makes the equation's ``…, n, …`` index
   placement **structural** rather than a shape convention each caller has
   to honour, and the parse is what keeps numpy from extending the operand
   to the coefficient's shape instead (:ref:`spaces-membership`, "The two
   named extensions").

The equation is the one-position case of the general engine: a
coefficient :math:`c` spanning the positions ``spans`` acts as
:math:`(Dx)_{\mathbf i} = c_{\mathbf i|_{\rm spans}}\,x_{\mathbf i}`,
the tensor action :math:`M_c \otimes I` on the positions it does not
span. ``DiagonalOperator(measure.weights, shape=…, spans=(k,))`` is the
one-position mint with the measure's weights (the convenience
``from_measure`` retired on 2026-11-20), not a second
mode. Until U1b (``112106eb``, 2026-10-30) the engine had a rank-agnostic
one-axis mode, whose placement was read off each operand's rank, and an
N-D ``broadcast_axes=`` mode whose check compared only the operand's rank;
both admitted operands numpy would broadcast (`[M]` the commit record: the
S\ :sub:`N` collision engine took :math:`(8, 2, 1)` for
:math:`(8, 2, 12)` in silence, with asserts on).

All other positions of the domain pass through unchanged. This is the canonical
"diagonal in some basis" operator — the abstraction Grand Report v3
§9 names :math:`W` (``AngularWeightMatrix``) when the basis is the
discrete-ordinate set of an angular cubature, and the same primitive
any method needs for "multiply-by-weights along one axis":

.. list-table:: Cross-method consumers of DiagonalOperator
   :header-rows: 1
   :widths: 24 38 38

   * - Consumer
     - Role of the diagonal
     - Source
   * - **SN** (:math:`Y^* W` projection)
     - :math:`W` = the angular cubature weights
       :math:`w_n`; the operator multiplies the angular axis of
       :math:`\psi`.
     - This work, Wave 1 (the :math:`W` inside the SH frame's
       analysis face ``FrameAnalysis.of(frame)``).
   * - **MoC**
     - Track-weight diagonal :math:`w_t` on the track axis of an
       angular flux defined per-track.
     - Future MoC consumer.
   * - **CP**
     - Region-volume diagonal :math:`V_i` on the cell axis of a
       collision-probability matrix.
     - Future CP consumer.
   * - **MC**
     - Importance-weighting diagonal on the source / track axis of
       a tally.
     - Future MC consumer.

Self-adjointness is automatic for real-valued weights:
:meth:`apply_transpose` is the same code path as :meth:`apply`.
Invertibility is by-element: if every weight is non-zero, the
operator reports ``is_invertible = True`` and its :meth:`solve`
divides the parsed operand by the placed coefficient. If any weight is zero,
``is_invertible`` reports ``False`` and ``inverse()`` / ``solve`` raise
:class:`~orpheus.numerics.operator.NotInvertible` **eagerly** (the
value-dependent arm of Design C) — a zero weight has no inverse, and the
harmful-stub anti-pattern the three-layer surface exists to prevent (a
downstream Krylov consumer silently dividing by zero) is caught upfront.

The implementation does NOT eagerly materialise an
:math:`N \times N` diagonal matrix. The action is a single
broadcast-multiply
(``w.reshape((1, ..., -1, ..., 1)) * x``) so memory cost is
:math:`O(N)` regardless of the input tensor's shape. For the SN
angular axis this matters: an :math:`(N, n_x, n_y, n_g)` field with
:math:`N = O(10^2)` and :math:`n_x \cdot n_y \cdot n_g = O(10^7)`
does NOT need a :math:`(10^7, 10^7)` materialised diagonal.


.. _multiplication-operator-promotion:

The multiplication operator — a coefficient field promoted (§5.7)
=================================================================

The grand report §5.7 closes a loop that the rest of the operator
algebra leaves open. Throughout this page, an operator is a
:class:`~orpheus.numerics.operator.LinearOperator` — an opaque
``Generic[V]`` whose ``apply`` carries a flux to a flux, with nothing in
its type that says *what physics it carries*. For the collision
operator that opacity is a missed opportunity: the collision term
:math:`C\psi = \Sigma_t\,\psi` is **nothing but a cross section acting
by pointwise multiplication**. The cross section is not an input to the
operator; the cross section **is** the operator. §5.7 makes that
identity literal: a :class:`~orpheus.transport.fields.cross_section_field.CrossSectionField`
:math:`f` is *promoted* to the multiplication operator :math:`M[f]`, and
:math:`C = M[\sigma_t]` becomes a named instance of that promotion
rather than an anonymous broadcast-multiply buried in the operator's
``apply`` body (the action now lives once, in
:meth:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator.apply`).

The multiplier-algebra embedding
--------------------------------

The promotion is the **multiplier-algebra embedding** of measure theory:
for the Hilbert space :math:`L^2` of square-integrable flux distributions
over phase space, every bounded measurable coefficient
:math:`f \in L^\infty` defines a bounded operator on :math:`L^2` by
pointwise multiplication,

.. (vv-status rationale) Structural / definitional identity — the
   multiplier-algebra embedding M: L^∞ → B(L²). Not a solver claim; the
   verifiable content is the multiplier-algebra law-suite
   (``tests/gates/transport/test_multiplication_operator.py``) which pins the
   discrete realization :eq:`multiplication-operator-action`.
.. vv-status: multiplication-operator-embedding documented

.. math::
   :label: multiplication-operator-embedding

   M \;:\; L^\infty \;\longrightarrow\; B(L^2),
   \qquad
   (M[f]\,\psi)(\xi) \;=\; f(\xi)\,\psi(\xi),

where :math:`\xi = (\hat\Omega, g, \vec r)` ranges over the discrete
phase space (ordinate, group, cell). The map :math:`M` is the canonical
faithful unital ``*``-homomorphism of :math:`L^\infty` *onto the
diagonal subalgebra* of :math:`B(L^2)` — "diagonal" because
multiplication by :math:`f` couples no two phase-space points: the
output at :math:`\xi` reads the input only *there*. This is the algebraic
content of the §5.6 *locality* criterion that separates the §5.7
multiplication operator from the nonlocal integral kernels
(:ref:`integral-kernel-category`): :math:`M[f]` is the diagonal
sub-algebra, the kernels are everything off-diagonal.

.. implements:: multiplication-operator-embedding
   :by: orpheus.transport.operators.multiplication_operator.MultiplicationOperator

   **Implemented by** the class itself: it *is* the map :math:`f \mapsto
   M[f]`. It stores **only** a
   :class:`~orpheus.transport.fields.cross_section_field.CrossSectionField`,
   so "the cross section IS the operator" is a fact about the type and not a
   comment on it — there is no second piece of state for the embedding to
   lose or contradict.

   The division of labour with the next equation is deliberate and the two
   declarations are disjoint: the **class** realizes the embedding, its
   ``apply`` realizes the discrete **action**
   (:eq:`multiplication-operator-action`).

For the leading-ordinate broadcast on the SN per-ordinate carrier
:math:`\psi(\hat\Omega_n, g, \vec r)`, the discrete embedding is the
group-and-space-indexed broadcast over the ordinate axis:

.. (vv-status rationale) #257 S3b — the §5.7 multiplier promotion. The
   broadcast action is verified at the VALUES level against the legacy
   ``σ[None]·ψ`` (0 ULP, ``assert_array_equal`` — the generalized engine
   reduces to the same broadcast-multiply) and the multiplier-algebra
   laws are verified as intrinsic properties (``tests/gates/transport/
   test_multiplication_operator.py``). The structurally-independent
   physics backing is the k_∞ = νΣf/Σa analytical limit and the
   streaming-equilibrium ψ = Q/σ_t reference, both of which route σ_t
   through the promoted C.
.. vv-status: multiplication-operator-action documented

.. math::
   :label: multiplication-operator-action

   (M[f]\,\psi)_{n,g,\vec r} \;=\; f_{g,\vec r}\,\psi_{n,g,\vec r}.

.. implements:: multiplication-operator-action
   :by: orpheus.transport.operators.multiplication_operator.MultiplicationOperator.apply

   **Implemented by** the public verb, through the ONE multiply
   ``_run`` — :math:`f_{g,\vec r}\,\psi_{n,g,\vec r}` evaluated by the
   :class:`~orpheus.numerics.elementary_operators.DiagonalOperator` broadcast engine
   built once over the immutable coefficient, on either bulk rank. What
   the binding selects is only *how the result is packaged*: a composite
   binding lifts (the multiply on the bulk block, the implicit zero
   source/sink on the trace), a plain binding returns the bare array.
   The arithmetic is single-sourced, so the two bindings agree by
   construction and not by a copied predicate.

   ⚠ **This declaration named** ``_apply_impl`` **until CS4c step 5
   (2026-09-04)**, because the public ``apply`` then existed only under
   ``TYPE_CHECKING`` — at runtime it was an alias of a
   :func:`functools.singledispatchmethod` dispatcher with no symbol of
   its own, and the per-carrier ``.register`` arms were anonymous ``_``
   functions, so the private dispatcher was the finest **addressable**
   grain (the same held for the scattering and fission operators). That
   shape is retired: ``apply`` is a real method with a real body again,
   its :func:`typing.overload` stubs name the two *bindings* rather than
   a carrier zoo, and the retired dispatcher's rationale is preserved at
   :ref:`pattern-m-history`. The equation's finest grain is now the
   verb the caller actually names.

The action is delegated to the N-D
:class:`~orpheus.numerics.elementary_operators.DiagonalOperator` engine
(:eq:`diagonal-operator-action`, #257 S3a), minted once on the bound bulk
as ``DiagonalOperator(f.values, shape=bulk.shape,
spans=bulk.positions_spanned_by(f.space))``: the coefficient is an
:math:`(n_g, *\text{spatial})` field, placed by axis label on the energy
and spatial positions of the bulk and constant over the others (the
ordinate axis of an angular bulk, the spatial-moment axis of a
linear-discontinuous one, none of a scalar bulk), and every operand is
parsed at the bulk's exact shape (:ref:`spaces-membership`). Until U1b
(``112106eb``) the mint was ``DiagonalOperator(f.values,
broadcast_axes=…)``, whose check compared only the operand's rank. The transport-level
:class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`
does **not** re-derive the broadcast — it *builds the engine once* over
its immutable coefficient and forwards (``coding-elegance`` Pattern 2,
single source of truth), so the transport operator and the numerics
engine agree by construction rather than by a copied predicate.

The cross section IS the operator
---------------------------------

The promotion is the moment the opaque ``Generic[V]`` becomes an honest
*carrier*. Before §5.7, the collision operator stored a raw
:math:`\sigma_t` array (an ``ndarray`` with no type-level meaning) and
re-implemented the broadcast in its ``apply`` body — the type
``CollisionOperator`` said nothing, and the meaning lived in a comment.
After §5.7,
:class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`
stores **only** a :class:`~orpheus.transport.fields.cross_section_field.CrossSectionField`
(the cone-typed coefficient of #257 S1), sourced through the typed
:meth:`~orpheus.transport.fields.cross_section_field.CrossSectionField.total_of`
view of the carrier (#257 S2; until the layer DAG round 3 a
``MaterialXSField`` property). The operator's *identity* is its coefficient field;
the action follows from the embedding. The collision leaf is now a
**plain** :class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`
carrying :math:`\sigma_t` as its coefficient — :math:`C = M[\sigma_t]` is
literally true, with no SN-specific subtype at all. #261 retired the
former ``CollisionOperator`` thin subclass: once the transport base gained
an optional ``space`` binding (for the W-D composition guard — a field
CS4c step 2 superseded with the mandatory kw-only write-once
``domain``/``codomain`` ends of
:class:`~orpheus.transport.operators.bound_operator.BoundOperator`) and
the bare-array
:meth:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator.from_mesh`
constructor, the subclass added nothing the base lacked. ``L + C`` is
the plain combination in either spelling order (``L + C == C + L``); the
sweep-invertible atom
:class:`~orpheus.sn.operators.streaming.StreamingCollisionOperator` is
built explicitly by its one owner,
:func:`~orpheus.sn.coupled_system.build_streaming_collision`, and no
dunder fuses (:ref:`composition-algebra`, "Fused atoms"). The multiplier
broadcasts its coefficient over every bulk axis the coefficient does not
span, read by label off the bound space: the ordinate axis, and the
spatial-moment axis of a linear-discontinuous bulk.

The multiplier-algebra laws
---------------------------

That :math:`M` is a faithful unital ``*``-homomorphism is not decoration
— it is the set of *intrinsic properties* the promotion must satisfy, and
each is pinned as a law-suite test (the user directive: every
math-bearing type ships a test of its defining laws). The laws, verified
in ``tests/gates/transport/test_multiplication_operator.py`` on a discriminating
``nx=5 ≠ ny=3, ng=2`` carrier with asymmetric heterogeneous coefficients:

.. list-table:: Multiplier-algebra laws (faithful unital ``*``-homomorphism)
   :header-rows: 1
   :widths: 26 30 44

   * - Law
     - Statement
     - Meaning / verification
   * - **Unit**
     - :math:`M[1] = I`
     - The constant-one coefficient is the identity operator (the
       embedding is *unital*).
   * - **Zero (codomain-aware)**
     - :math:`M[0] = 0`
     - The zero coefficient is the zero operator — but its codomain is a
       **source**, not a flux: collision turns flux into a reaction rate,
       so ``M[0].apply`` emits a zeroed
       :class:`~orpheus.transport.fields.angular_source_sink.AngularSourceSink`.
   * - **Linearity**
     - :math:`M[af + bg] = a\,M[f] + b\,M[g]`
     - :math:`M` is linear in the coefficient (the embedding is a vector-
       space map). Tested on ≥2-group asymmetric heterogeneous fields.
   * - **Homomorphism**
     - :math:`M[f]\,M[g] = M[f g]`
     - Composing two multiplications multiplies the coefficients. Tested
       at the VALUES level on the raw :math:`\sigma\cdot\sigma'` product
       (which has units :math:`\mathrm{cm}^{-2}` — the units grading is
       exactly why coefficient-field ``*`` is deferred to the values
       layer rather than the typed field layer).
   * - **Self-adjointness**
     - :math:`M[f]^* = M[f]` for real :math:`f`
     - A real-valued multiplication is self-adjoint;
       ``apply_transpose`` is the same code path as ``apply``.
   * - **Spectrum**
     - :math:`\mathrm{spec}(M[f]) = \mathrm{ess\,range}(f)`
     - :math:`M[f]` is invertible **iff** :math:`f` is bounded away from
       zero; the inverse is :math:`M[1/f]`. This is the honest
       invertibility gate (below).

The spectrum law and the honest invertibility gate
--------------------------------------------------

The spectrum of a multiplication operator is the essential range of its
coefficient: :math:`M[f]` has a bounded inverse iff
:math:`\mathrm{ess\,inf}\,|f| > 0`, in which case
:math:`M[f]^{-1} = M[1/f]`. The promotion enforces this at the value
level —
:attr:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator.is_invertible`
reports ``True`` **iff** :math:`\min|f| > 0`, single-sourced from the
broadcast engine (the operator reads the engine's ``is_invertible``, so
the transport operator and the numerics engine agree by construction).
The multiplier is the *value-dependent* arm of Design C
(:ref:`design-c-structural-value-split`): it always **declares**
``inverse()`` / ``solve`` (the type *can* invert), and refuses eagerly.

This is a **behavioral strengthening**, an illegal-states-unrepresentable
hardening (``coding-elegance`` Pattern 4). The legacy ``CollisionOperator``
advertised a ``solve``
*unconditionally*; on a :math:`\sigma = 0` entry its ``solve`` divided
:math:`q/\sigma` and produced a **silent IEEE NaN** that propagated into
the iterate. The promotion refuses the inverse it does not have: a zero
coefficient has no inverse, so
:attr:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator.is_invertible`
reports ``False`` and any request for the inverse
(``inverse()`` / ``solve``) raises
:class:`~orpheus.numerics.operator.NotInvertible` **eagerly** rather than
producing a NaN at *call* time. Construction still succeeds (the gate
governs only the inverse, never blocks the object); ``apply`` is
unaffected.

.. note::

   The gate change is purely additive honesty — an audit (#257 S3b)
   confirmed **no production path** relies on a :math:`\sigma=0` collision
   ``solve``. Since B.2d d3 the within-group :math:`L + C` composition is
   spelled in **one** place — the fused-factor primitive
   :func:`~orpheus.sn.coupled_system.build_streaming_collision`, called by
   BOTH :func:`~orpheus.sn.coupled_system.build_within_group_system` (whose
   :class:`~orpheus.sn.coupled_system.WithinGroupSystem` record the
   solver's within-group inners consume) and the solver's own ``L``
   binding legs (the former per-solver ``Streaming + Collision``
   spellings — the third copy was the L-002 collapse trigger). That builder
   sources
   :math:`\sigma_t > 0` (total cross sections are bounded away from zero),
   and the removal cross section :math:`\sigma_r` ``solve`` appears only in
   a docstring, with no live caller. The bundled
   :class:`~orpheus.sn.operators.streaming.StreamingCollisionOperator` has its own
   stricter construction-time ``min σ > 0`` guard, consistent with the new
   gate.


.. _functional-category:

The functional category (the §5.6 suffix law)
=============================================

The grand report §5.6 *suffix law* partitions the maps of the algebra
by what they return: an **Operator** maps a field to a field
(:eq:`operator-apply`), a **Kernel** integrates a field against a
measure (:eq:`scattering-as-tensor-product-sum`), and a **Functional**
maps a field to a **scalar** — or, fiberwise over space, to a
scalar-*field*. The functional surface is the single method
``evaluate(x) -> R``; it deliberately carries **none** of the
:class:`~orpheus.numerics.operator.LinearOperator` surface (no
``apply``, no ``is_invertible`` / ``is_adjointable``), and that
disjointness is the category's defining property (#257 S5,
:class:`orpheus.numerics.functional.Functional`).

The category is seated at **both layers**. The generic numerics floor is
:class:`~orpheus.numerics.functional.InnerProductFunctional`\ ``(weight,
axis)`` — the co-vector :math:`\langle w, \cdot\rangle` whose ``evaluate``
is the single primitive ``(w * x).sum(axis, keepdims=True)``. The
transport leaf
:class:`~orpheus.transport.reaction_rate_functional.ReactionRateFunctional`
**specialises** it (carrying the weight as a domain-typed
:class:`~orpheus.transport.fields.cross_section_field.CrossSectionField`,
which brings ``.mesh`` and the ``1/cm`` units), exactly as
:class:`~orpheus.transport.frames.harmonic_frame.HarmonicFrame` specialises
:class:`~orpheus.numerics.frame.GalerkinFrame`. The canonical instance is
the per-cell reaction-rate **density**, contracting a reaction cross
section against the flux over the source groups:

.. math::
   :label: production-rate-functional

   r_x(\vec r) \;=\; \langle \Sigma_x, \phi\rangle
   \;=\; \sum_{g'} \Sigma_{x,g'}(\vec r)\,\phi_{g'}(\vec r),

with the group axis collapsed and **no** volume measure folded in (it
is the density, not the integral :math:`\int r_x\,dV`). The two named
instances are the **production rate** (:math:`\Sigma_x = \nu\Sigma_f`)
and the **absorption rate** (:math:`\Sigma_x = \Sigma_a`); the
Rayleigh-quotient eigenvalue is their ratio
:math:`k = \langle\nu\Sigma_f,\phi\rangle / \langle\Sigma_a,\phi\rangle`.

.. implements:: production-rate-functional
   :by: orpheus.transport.reaction_rate_functional.ReactionRateFunctional

   **Implemented by** the typed co-vector :math:`\langle\Sigma_x,\cdot
   \rangle` itself: the constructor binds ``weight = cross_section.values``
   and ``axis = 0``, so the group axis is the contracted one and the spatial
   axes survive as the per-cell **density**.

   ⛔ Deliberately **not**
   :meth:`InnerProductFunctional.evaluate <orpheus.numerics.functional.InnerProductFunctional.evaluate>`.
   That is the *generic* :math:`\langle w, \cdot\rangle` and would remain
   correct even if this equation were wrong; the reaction-rate claim — which
   weight, which axis, no volume measure — lives only in the transport
   specialisation.

This functional is not a parallel *description* of a contraction the
operator algebra performs elsewhere — it **is** the contraction. It is
the row-factor :math:`\langle\nu\Sigma_f|` of the fission rank-1 dyad
:math:`F = |\chi\rangle\langle\nu\Sigma_f|`
(:ref:`fission-as-dyad`): :meth:`RankOneOperator.apply
<orpheus.numerics.elementary_operators.RankOneOperator.apply>` routes the fission
matvec *through* ``functional.evaluate``, so there is no separate "fused"
realization to drift from the named factor (the procedural twin the
earlier S5 design carried is **dissolved** — :ref:`fission-as-dyad`
records the upgrade). Naming the contraction turns the most physically
central diagnostic in criticality into a typed, inspectable Functional.

The volume-integrated companion
:class:`~orpheus.transport.integrated_reaction_rate.IntegratedReactionRate`
returns the **scalar** :math:`R_x = \int_V \langle\Sigma_x,\phi\rangle\,dV
= \langle\Sigma_x,\phi\rangle_V` — the canonical pairing of the
co-vector :math:`\flat_V\Sigma_x` of its cross section with the flux, on
the cross section's space :math:`V`
(:ref:`integrated-reaction-rate-covector`). It does not reuse the density
above: the two are the same integral spelled at two levels, the density
contracting the group axis per cell and the co-vector pairing the whole
array against the space's metric. It is the typed object behind the
:math:`k`-eigenvalue numerator and denominator
(:ref:`integrated-reaction-rate-keff`), and the :math:`\phi^\dagger=1`
degenerate of the homogenisation Petrov–Galerkin campaign's
adjoint-weighted bilinear :math:`\langle\phi^\dagger, M[\Sigma_x]\,\phi\rangle`
(a future adjoint flux replaces the implicit :math:`\phi^\dagger = 1`).

.. vv-status: production-rate-functional documented

The §5.6 suffix law as a type-system fact
-----------------------------------------

The §5.6 *suffix law* is not a taxonomy imposed on the prose — it is a
structural fact the type system enforces by what each category's surface
*is*. Three categories partition the maps of the algebra by their
codomain:

.. list-table:: The §5.6 suffix law (the codomain partition)
   :header-rows: 1
   :widths: 18 24 24 34

   * - Category
     - Signature
     - Type relationship
     - ORPHEUS realization
   * - **Operator**
     - field :math:`\to` field
     - the base —
       :class:`~orpheus.numerics.operator.LinearOperator`
     - streaming :math:`L`, collision :math:`C = M[\sigma_t]`
       (:eq:`multiplication-operator-action`)
   * - **Kernel**
     - field :math:`\to` field, *nonlocal*
     - a **refinement** of Operator (adds ``kernel``)
     - scattering :math:`S`, fission :math:`F`
       (:ref:`integral-kernel-category`)
   * - **Functional**
     - field :math:`\to` scalar
     - a **disjoint sibling** of Operator (shares no member)
     - the reaction-rate density :math:`r_x(\vec r)`
       (:eq:`production-rate-functional`)

The asymmetry between the two non-Operator categories is the point. A
**Kernel** *is* a :class:`~orpheus.numerics.operator.LinearOperator` (it
still maps a field to a field, it still has ``apply`` and the two-axis
predicates) and merely *adds* the ``kernel`` member — so it is a
strict refinement (:ref:`integral-kernel-category`). A **Functional** is
*not* a :class:`~orpheus.numerics.operator.LinearOperator` at all: its
sole surface is ``evaluate(x) -> R``, and it deliberately carries
**none** of the operator surface — no ``apply``, no ``is_invertible`` /
``is_adjointable``, no ``solve``, no ``apply_transpose``, no ``.H``, no
``domain`` / ``codomain``.
That *disjointness* is the category's defining property, not an
omission, and it is checkable: ``isinstance(p, Functional)`` is true while
``isinstance(p, LinearOperator)`` is false, and the discriminator foils
both directions (a bare operator is not a Functional; the production-rate
functional is not an operator). The category is the
:class:`orpheus.numerics.functional.Functional` Protocol (#257 S5, the L1
numerics floor — the **co-vector companion of**
:class:`~orpheus.numerics.vector.Vector`: a ``Vector`` is what an
operator acts *on*, a ``Functional`` is what acts *on* a vector to
produce a scalar).

Variance: a Functional is contravariant in, covariant out
---------------------------------------------------------

The Functional's typevars carry a *different* variance profile than the
operator's, and the difference is structural. An operator's
``apply(x: V) -> V`` uses :math:`V` **both ways** (it consumes a flux and
produces a flux), so :math:`V` is *invariant by dual use* — and pyright
emits no variance warning. A functional's ``evaluate(x: V_contra) ->
R_co`` uses its input **only** as a consumer (contravariant) and its
result **only** as a producer (covariant). Declaring the Functional over
the operator's invariant :math:`V` would be a type error of variance;
the correct declaration is a contravariant input typevar and a
covariant, *unbounded* result typevar (the result is unbounded because
the production rate's "scalar" is fiberwise a scalar-**field** over space,
not a Python :class:`float` — a ``float | V`` union would mistype it).
This is the co-vector mirror of the invariant :math:`V` and is the
load-bearing typing lesson of S5: the variance is not cosmetic, it is the
formal statement that a functional is a co-vector.

The reaction rate is a density, not an integral
-----------------------------------------------

The :class:`~orpheus.transport.reaction_rate_functional.ReactionRateFunctional`
of :eq:`production-rate-functional` returns the per-cell reaction-rate
**density** :math:`r_x(\vec r)` — the cross section contracted against the
flux over the source groups, group axis collapsed, **no volume measure
folded in**. The "no measure" choice is a deliberate Mode-3
(missing-factor) guard turned into a *named contract*: :math:`r_x` is the
density :math:`\Sigma_x\,\phi`, not the integral :math:`\int r_x\,dV`. A
consumer that needs the *integrated* rate uses the dedicated
:class:`~orpheus.transport.integrated_reaction_rate.IntegratedReactionRate`,
the pairing of the co-vector :math:`\flat_V\Sigma_x = \Sigma_x\,dV` with
the flux (:ref:`integrated-reaction-rate-covector`); folding the measure
into :math:`r_x` itself would silently double-count it the moment a
second consumer integrated again. The split is the structural division
between the two functionals: the density is a fibre-wise contraction
over the groups, with no measure; the integrated rate is a scalar
functional on the whole space, whose measure is read once, by the space,
at the co-vector's mint.
The coefficient side is the cone-typed
:class:`~orpheus.transport.fields.cross_section_field.CrossSectionField`
(#257 S1) carrying :math:`\Sigma_x` through the typed
:meth:`~orpheus.transport.fields.cross_section_field.CrossSectionField.fission_production_of`
view of the carrier (#257 S2) for production, or ``absorption_of`` for
:math:`\Sigma_a`.

.. _integrated-reaction-rate-covector:

The integrated rate is the co-vector of its cross section
---------------------------------------------------------

Since the space-membership unit U2c (``[LANDED 36dbac9d]``, 2026-10-30;
plan ``.claude/plans/space_membership_covector_gauge.md``)
:class:`~orpheus.transport.integrated_reaction_rate.IntegratedReactionRate`
is the canonical pairing of one co-vector with the flux:

.. math::

   R_x(\phi) \;=\; \langle \Sigma_x, \phi\rangle_V
   \;=\; \Sigma_x^{\mathsf T} G\,\phi
   \;=\; \sum_i c_i\,\phi_i ,
   \qquad c \;=\; \flat_V\Sigma_x \;=\; G\,\Sigma_x ,

where :math:`V` is the cross section's space and :math:`G` its metric.
The attribute ``covector`` is the integral pulled back through the cross section's multiplier,
:math:`M[\Sigma_x]^{\mathsf T}\!\int_V = \Sigma_x\odot\int_V` (:ref:`spaces-rate-pullback`; byte-equal to
``flat(cross_section)``), a :class:`~orpheus.numerics.space.Covector` minted once per rate (a cached
property), and ``evaluate(phi)`` is ``covector.evaluate(phi)``. Why the
co-vector and not a contraction followed by a volume sum is derived on
the space page (:ref:`spaces-covector`): the metric is read once, at the
mint, and the pairing is metric-free.

**Why the metric is the volume integral here.** The cross section's space
is the product of the energy axis and the spatial axis. The energy axis
carries the counting measure, a theorem of the multigroup convention
(:ref:`spaces-counting-measure-theorem`), and the spatial axis carries
the cell volumes :math:`V_i` as its weights. The product metric is
therefore diagonal with entries :math:`1\cdot V_i`, so
:math:`c_{gi} = \Sigma_{x,gi}\,V_i` and

.. math::

   R_x(\phi) \;=\; \sum_g\sum_i \Sigma_{x,gi}\,V_i\,\phi_{gi}
   \;=\; \int_V \sum_g \Sigma_{x,g}\,\phi_g\,\mathrm{d}V .

The class reads no axis: the space answers the measure. Before U2c the
body contracted the group axis through the density
:class:`~orpheus.transport.reaction_rate_functional.ReactionRateFunctional`
and summed the result against the last axis's weights, which assumed that
the spatial measure sat on the last axis; that assumption is gone with the
retired ``density`` field. A dense form on the energy block would make
the two readings disagree (83 against 46); such a form is refused at
construction (:ref:`spaces-form-only-on-a-modal-axis`, ERR-121).

**The adjoint-weighted bilinear** is the pullback of the folded density,
:math:`\langle\varphi^*\odot\Sigma_x,\phi\rangle_V`: the importance
multiplies the density, never the carrier, and the result is minted
through the same pullback primitive; the importance is itself asked to be a member
of :math:`V` by the space's membership verb. With :math:`\varphi^* = 1` it reproduces the
unweighted rate bit for bit (``1.0 * x == x`` in IEEE arithmetic and one
mint).

**Membership.** The flux is asked to be a member of :math:`V`: a typed
member (a :class:`~orpheus.transport.fields.scalar_flux.ScalarFlux`)
is compared by content, and a bare array must have :math:`V`'s exact
shape, both on every run since U1b (``ab37d078``); a bare array answers
the shape leg only, and cannot say which of two equal-shape spaces it
belongs to (the operator algebra's bare iterate is tracked by #664). The three sharp methods hand typed members since U2c: S\ :sub:`N`
types its power-iteration vector on the problem's bulk space in one
helper, diffusion pairs ``psi.interior``, the homogeneous solve gauges a
``ScalarFlux`` on its pose; the route gate
``tests/gates/cross_method/test_production_pairs_typed_members.py`` runs
one eigenvalue solve per method with the exact membership verb refusing
bare arrays (:ref:`spaces-membership`). The defect the two legs close,
on the typed and the bare path alike, is ERR-122: a flat :math:`(n_g,)` flux on the homogeneous
:math:`(n_g, 1)` pose read the outer product,
:math:`(\sum_g\nu\Sigma_{f,g})(\sum_g\phi_g)`. `[M]` 2026-10-30, the
archivist's probe, the 2-group Mixture A with :math:`\nu\Sigma_f =
[0.025, 0.2]` and :math:`\phi = [0.6, 0.4]`: the column reads
:math:`0.095 = 0.025(0.6) + 0.2(0.4)`; a typed flat flux cannot be built
(``ValueError`` from the member's shape check, on every run); a bare flat
array is refused on every run since U1b (``NotInCoordinateSpace``, a
``ValueError``, from the space's exact parse). Until then it was refused
under ``__debug__`` only and, under ``-O``, read
:math:`0.225 = 0.225 \times 1.0`.

**The re-association, and why it is principled equivalence.** The old
and the new body compute the same integral with the products grouped and
the sums ordered differently:

.. math::

   R^{\rm old} \;=\; \sum_i V_i\Bigl(\sum_g \Sigma_{gi}\phi_{gi}\Bigr),
   \qquad
   R^{\rm new} \;=\; \sum_{(g,i)} \bigl(\Sigma_{gi}V_i\bigr)\,\phi_{gi} .

They are equal in exact arithmetic and differ in floating point by a few
rounding units: one multiplication is re-associated
(:math:`V_i(\Sigma\phi)` against :math:`(\Sigma V_i)\phi`) and the
reduction tree changes from a per-cell group sum then a cell sum to one
sum over the flattened array. The acceptance follows the three criteria
of ``vv-principles`` ("Bit-identity vs principled-equivalence"):

#. **principled at every step**: every intermediate is a named domain
   quantity, the co-vector :math:`\Sigma_x\,dV` and its pairing;
#. **verified against a structurally independent reference**:
   ``tests/gates/numerics/test_covector.py`` holds the pairing to a hand
   triple sum written with no production primitive, and
   ``tests/gates/transport/test_integrated_reaction_rate.py`` holds the
   rate to a hand double sum on a non-uniform slab (leg A) and pins
   ``covector`` to ``Σ ⊙ integral`` (equal to ``flat(cross_section)``) bit for bit;
#. **the drift is floating-point re-association, of the size it
   predicts**: a single-step reduction moves by about its depth in ULP,
   and an iterative consumer by the iteration's amplification of that.
   `[M]` 2026-10-30, the U2c commit's per-call spy on identical flux: at
   most 3 ULP for the k-quotient inside diffusion's ``compute_keff``
   (12 of 12 carry cases, 5 to 14 calls each) and at most 2 ULP for the
   S\ :sub:`N` reaction rate (4 of 4 bodies, 33 to 41 calls each). The
   specification's earlier battery on the spelling
   ``cs.space.apply_metric(σ)`` then one ``np.sum`` (14 diamond-difference
   cases, 202 rate calls): 144 of 202 bit-equal, the largest relative
   difference :math:`4.16\times10^{-16}`.

**The carried numbers it moved: a declared delta, never a re-capture.**
The regression capture ``tests/gates/transport/carry_head.npz`` (captured
at ``5d04c296`` before the wave-2 boundary carve; a capture, not a
reference, as the V&V status of :doc:`/theory/foundations/boundary_conditions`
says) pins eigenvalues and fluxes
bit for bit. U2c moved some of them, and the capture was not rewritten:
its ``meta/commit`` stays true of every key it holds. The moves are
recorded in ``tests/gates/transport/carry_rebaselines.json`` as event
``U2c``, which carries the parent commit, the cause, the three criteria
above in words, a bound of 18 ULP, and per moved key the head value, the
new value and their ULP distance. Every carry gate reads a value through
one function, ``tests/gates/transport/_carry_cases.py``'s ``expected(key)``
(the newest declared re-baseline of the key, else the head capture), so a
re-baseline is declared once and never as a second edit of a reader.
`[M]` 2026-10-30, re-derived by the archivist from the two files:

.. list-table:: Event U2c over the head capture
   :header-rows: 1
   :widths: 34 16 16 34

   * - Key family
     - keys in the capture
     - moved
     - largest move
   * - ``keff/`` (S\ :sub:`N` eigenvalue)
     - 17
     - 11
     - 5 ULP
   * - ``phi_eigen/`` (S\ :sub:`N` eigenvector, elementwise)
     - 17
     - 17
     - 9 ULP
   * - ``keff_diffusion/``
     - 12
     - 8
     - 18 ULP
   * - ``phi_fixed/`` (fixed-source fluxes)
     - 18
     - 0
     - —

36 of the 46 eigenvalue-path keys moved and 0 of the 18 fixed-source
fluxes: a fixed-source solve evaluates no k-quotient, so the pairing's
rounding never enters its answer, which is the drift's own prediction.
The other families of the capture (the CP, MoC and MC eigenvalues, the
face matrices and the seven reference images) are not re-baselinable, and
none moved.

The overlay is gated by
``tests/gates/sn/architecture/test_wave2_carry.py::test_the_rebaselines_are_declared_deltas``:
per event, a cause and the three criteria are non-empty and the bound is
within a fixed ceiling of 64 ULP (``_ULP_CEILING``: a move larger than a
re-association produces is a numerical change, owed its own
investigation, and an event cannot raise the ceiling by declaring a
larger bound); per entry, the key exists in the capture and lies on the
eigenvalue path (``keff/``, ``phi_eigen/``, ``keff_diffusion/``), the
recorded old value is the key's value before the event bit for bit (the
head value, or the previous event's new value: the events form a chain),
the value moved, and the recorded ULP distance is the one the two values
give and is within the bound; and the effective
eigenvalues keep the physical order vacuum < specular 0.3 < specular 0.7
< mirror on every body. `[M]` the U2c commit: the mutation arms
old-not-head, a ``phi_fixed`` key, over-bound, empty-cause and
overlay-ignored each redden it.

.. _integrated-reaction-rate-keff:

The eigenvalue numerator and denominator are integrated reaction rates
----------------------------------------------------------------------

The SN :math:`k`-eigenvalue is routed through
:class:`~orpheus.transport.integrated_reaction_rate.IntegratedReactionRate`
directly:

.. math::
   :label: keff-as-integrated-rates

   k \;=\; \frac{R_{\nu\Sigma_f}(\phi)}
                {R_{\Sigma_a}(\phi) \;+\; L_{\rm leak} \;-\; E_{2n}(\phi)} ,
   \qquad
   R_x(\phi) \;=\; \int_V \langle\Sigma_x,\phi\rangle\,dV .

.. implements:: keff-as-integrated-rates
   :by: orpheus.sn.solver.SNSolver.compute_keff

   **Implemented by** the only site that computes :math:`k` as a ratio of
   :class:`~orpheus.transport.integrated_reaction_rate.IntegratedReactionRate`
   values. Its denominator is assembled term-by-term — ``production /
   (absorption + leakage - energy.integral.evaluate(energy.member(emission_n2n)))`` — precisely so that no
   term *can* be silently dropped, which is the structural answer to the
   #291 omission the equation itself used to reproduce.

**The numerator is fission ONLY; the denominator is net removal.**
:math:`R_{\nu\Sigma_f}` and :math:`R_{\Sigma_a}` are the
volume-integrated reaction rates of :eq:`production-rate-functional`,
both routed through :class:`IntegratedReactionRate
<orpheus.transport.integrated_reaction_rate.IntegratedReactionRate>`,
which is what this section is about. The other two denominator terms are
**not** :math:`\langle\Sigma_x,\phi\rangle` contractions and are added
explicitly: :math:`L_{\rm leak}` is the net outflow through the
boundary faces whose law loses particles, response amplitude
:math:`\alpha_f \neq 1` (:eq:`sn-leakage-functional`; a
**structural zero** on a closed problem, which is what keeps a
lattice case bit-identical to the historical ``production /
absorption``), and :math:`E_{2n}` is the :math:`(n,2n)` emission,
*subtracted* because a gain reduces net removal.

.. important::

   **The canonical derivation is not here.** :eq:`sn-keff-update` in
   :ref:`sn-keff-estimator` is the single source of truth for this
   estimator: the divergence-telescoping cell balance it falls out of,
   the per-term definitions, the leakage functional
   :eq:`sn-leakage-functional`, and the wiring to the cross-engine
   consistency gate all live there. This page restates the formula only
   because its own label must not state a false one — the *claim* being
   made here is the **typing** claim (both ends of the ratio are the
   same typed functional), not the estimator's correctness. Any future
   change to the estimator is edited **there** and mirrored here.

.. note::

   The leakage term is spelled :math:`L_{\rm leak}` on this page **only**
   to avoid colliding with the streaming operator
   :math:`L = \hat\Omega\cdot\nabla` used everywhere else here;
   :eq:`sn-keff-update` and
   :meth:`~orpheus.sn.solver.SNSolver.compute_keff`'s own docstring both
   write it bare as :math:`L`. Same quantity, disambiguated locally.

Why the two extra terms sit where they do is a fact about the **posing**,
not about bookkeeping taste: every inner solve poses the eigenproblem
with **only** fission scaled by :math:`1/k` (:eq:`operator-eigenvalue`),
while scattering and the :math:`(n,2n)` emission are plain gains inside
the within-group problem, so the reported :math:`k` must be the
eigenvalue of exactly *that* problem.

.. note:: **Correction (2026-08-17).** Until this revision the labelled
   equation read :math:`k = \bigl(\int_V\langle\nu\Sigma_f,\phi\rangle\,dV
   + (n,2n)\bigr) \big/ \int_V\langle\Sigma_a,\phi\rangle\,dV` — the
   :math:`(n,2n)` channel in the **numerator**, and **no leakage term at
   all**. That is the pre-#291, pre-R7 convention; both were superseded on
   2026-07-03 and :meth:`~orpheus.sn.solver.SNSolver.compute_keff` has
   computed the form above ever since — so the equation had been
   present-tense false against the very method the surrounding prose named
   as its implementer. The stale numerator is not a stale *spelling* of
   :math:`k`'s numerator: :math:`\int_V\langle\nu\Sigma_f,\phi\rangle\,dV
   + (n,2n)` is exactly
   :meth:`~orpheus.sn.solver.SNSolver.compute_production_rate`, the
   **total physical production** that
   :func:`~orpheus.numerics.eigenvalue.power_iteration` uses as the
   ERR-052 renormalisation scale anchor. Two different quantities, and the
   method's own docstring contrasts them explicitly ("the k numerator …
   is fission-only, because the posed eigenproblem scales only fission by
   :math:`1/k`").

Reusing
:class:`IntegratedReactionRate
<orpheus.transport.integrated_reaction_rate.IntegratedReactionRate>` for
both production and absorption gives the eigenvalue numerator and
denominator a single typed source for the :math:`\langle\Sigma_x,\phi
\rangle` contraction and its volume integral, the
:math:`\phi^\dagger\!=\!1` degenerate of the homogenisation
Petrov–Galerkin bilinear :math:`\langle\phi^\dagger, M[\Sigma_x]\,\phi
\rangle`.

.. note::

   **Scope.** The SN :math:`k`-eigenvalue routes through
   :class:`IntegratedReactionRate
   <orpheus.transport.integrated_reaction_rate.IntegratedReactionRate>`
   for **both** its numerator and denominator. Diffusion (#290) routes
   its **production** rate through the same functional (the #270
   diffusion arm — see :doc:`/theory/methods/diffusion_1d`), but poses its
   denominator as the integrated loss-operator action
   :math:`\langle 1, (A\psi)_{\rm bulk}\rangle_V` (= absorption +
   leakage by the column-sum theorem), not a second reaction-rate
   contraction; that pairing is the bulk space's integration co-vector
   ``bulk.integral`` (:ref:`spaces-covector`). The CP and MoC eigenvalues are **not yet** routed;
   the homogeneous 0-D case has no spatial integral to fold, so it
   does not participate. Do not read this section as a claim that every
   solver's :math:`k` flows through the typed functional in the same
   way — it is the SN path, with diffusion's production numerator the
   one other current consumer.

.. (vv-status rationale) Structural / decomposition label: the SN
   eigenvalue expressed as a ratio of integrated reaction rates. Not a new
   solver claim (the SN keff value is verified by the existing eigenvalue
   gates); the verifiable content of the *routing* is the closed-form
   k∞-as-ratio gate ``tests/gates/transport/test_integrated_reaction_rate.py``.
.. vv-status: keff-as-integrated-rates documented

.. _reaction-rate-kinf-oracle-section:

Verification: the closed-form :math:`k_\infty` oracle, not a procedural twin
----------------------------------------------------------------------------

The earlier S5 design verified the functional **byte-for-byte (0 ULP)
against the rank-1 ``inner`` reduction** :math:`\chi\cdot\mathrm{evaluate}
\equiv F.\mathrm{apply}`. That cross-check was *procedurally* independent
(two code paths) but **not** *structurally* independent (both sides ran
the same NumPy ``(w * x).sum(axis, keepdims)`` primitive on the same
arrays) — by ``vv-principles`` L11 a procedural twin proves the two
spellings agree, not that either is **correct**. With the matvec now
routed *through* ``functional.evaluate`` (:ref:`fission-as-dyad`) the twin
no longer even exists to compare against: there is one contraction, not
two.

The correctness floor is therefore re-anchored on a **structurally
independent closed-form ground** — the infinite-medium decomposition

.. math::
   :label: reaction-rate-kinf-oracle

   k_\infty \;=\; \lambda_{\max}\!\bigl(\mathbf{A}^{-1}\mathbf{F}\bigr),
   \qquad
   \mathbf{A} \;=\; \mathrm{diag}(\Sigt{})
       \;-\; \bigl(\Sigma_s + 2\,\Sigma_2\bigr)^{\mathsf T},
   \qquad
   \mathbf{F} \;=\; |\chi\rangle\langle\nu\Sigma_f| ,

whose dominant eigenpair :math:`(k_\infty, \phi^*)` comes from a
:func:`numpy.linalg.eig` of the transfer matrix — a path that shares **no
primitive** with the rank-1 functional. The
:class:`~orpheus.transport.reaction_rate_functional.ReactionRateFunctional`
is pinned by evaluating production **and** absorption *independently* at
the converged spectrum :math:`\phi^*` and checking
:math:`\langle\nu\Sigma_f,\phi^*\rangle / \langle\Sigma_a,\phi^*\rangle =
k_\infty` (``tests/gates/transport/test_reaction_rate_functional.py``). Pinning
the two functionals *separately* (not just their ratio) is what gives the
gate teeth a ratio test lacks: a shared-factor error that scales both the
numerator and the denominator — a mis-scaled accessor, a spurious volume
fold on both — cancels in :math:`k` but is caught term-by-term.

This is a legal **eigenvalue claim** paired with the **closed-form**
pillar (``vv-principles``: eigenvalue claims need a closed-form or
semi-analytical reference, never MMS). It carries genuine **flux-shape
teeth** because the test uses a **4-group** mixture whose converged
:math:`\phi^*` is genuinely non-flat — the 2-group case is degenerate (its
:math:`\phi^*` is coincidentally flat ``[0.707, 0.707]``, so its flat-flux
ratio equals :math:`k_\infty` and is flux-shape-blind), so the 4-group leg
is **mandatory** (``vv-principles`` anti-pattern #3: a 1-group, or any
flat-spectrum, eigenvalue test cannot detect a flux-shape error). A
second leg pins the per-cell density against an explicit Python
double-loop (``hand_derived_production_density`` — an accumulation with no
NumPy reduction, the L11 structurally-independent reference), and a third
asserts the **no-volume-measure** contract (Mode-3). Together they replace
the retired procedural twin with a reference at the right level for each
claim.

Why :math:`\mathbf{A}` is spelled this way
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The pair above is transcribed from the algebra of record,
:func:`~orpheus.derivations.common.eigenvalue._infinite_medium_matrices`.
Two details of that spelling are load-bearing, and both are lost if
:math:`\mathbf{A}` is written the textbook way as
:math:`\mathrm{diag}(\Sigma_a) - \Sigma_s`:

* **The transpose is forced by the storage convention.** ``Mixture.SigS``
  is stored ``SigS[g_from, g_to]``
  (:ref:`scattering-matrix-convention`), so the in-scatter *into* group
  :math:`g` is :math:`\sum_{g'}\Sigma_{s,g'\to g}\,\phi_{g'} =
  (\Sigma_s^{\mathsf T}\phi)_g`. Dropping the transpose is ERR-002 — a
  Mode-2 variable swap that is **invisible** on a symmetric (1-group,
  self-scatter-only) matrix and wrong for every asymmetric down-scatter
  case. It is one of the reasons the gate that consumes this oracle is
  mandatorily multi-group.
* **The removal diagonal is** :math:`\Sigt{}`, **not** :math:`\Sigma_a`,
  because the **whole** scattering matrix — self-scatter included — is
  subtracted, rather than only the group-changing part. The
  :math:`2\,\Sigma_2` term folds the :math:`(n,2n)` transfer in as a
  doubled gain, so the oracle stays exact on a multiplying-scatter
  mixture; ``sig_2=None`` reduces it away.

.. implements:: reaction-rate-kinf-oracle
   :by: orpheus.derivations.common.eigenvalue._infinite_medium_matrices

   **Implemented by** the :math:`(\mathbf{A}, \mathbf{F})` assembly
   itself — and it is the *single* site the forward and the adjoint
   references share, because two references that disagreed about the
   operator pair would produce incomparable :math:`k`.

.. implements:: reaction-rate-kinf-oracle
   :by: orpheus.derivations.common.eigenvalue.kinf_homogeneous

   **Implemented by** the eigenvalue itself, at any group count:
   ``np.linalg.solve(A, F)`` and then the dominant real eigenvalue of
   :func:`numpy.linalg.eig`.

.. implements:: reaction-rate-kinf-oracle
   :by: orpheus.derivations.common.eigenvalue.kinf_and_spectrum_homogeneous

   **Implemented by** the same eigenvalue **plus** its dominant
   eigenvector — which is what gives the consuming gate its flux-shape
   teeth. The 4-group :math:`\phi^*` is genuinely non-flat, where the
   2-group one is coincidentally flat (``[0.707, 0.707]``) and therefore
   flux-shape-blind (``vv-principles`` anti-pattern #3).

   All three implementers live under ``orpheus/derivations/`` — **inside**
   the package, not under ``tests/`` — and the tests *import* them. That
   is what makes this a structurally-independent closed-form reference
   rather than a test-local twin.

.. (vv-status rationale) Structural / decomposition label: the closed-form
   k∞ = λ_max(A⁻¹F) identity that grounds the reaction-rate functional's
   correctness. Not itself a solver claim; the verifiable content is the
   eigenvalue/closed-form gate ``tests/gates/transport/test_reaction_rate_functional.py``
   (production AND absorption pinned independently at φ*) and the
   ``tests/gates/transport/test_integrated_reaction_rate.py`` k∞-as-ratio gate.
.. vv-status: reaction-rate-kinf-oracle documented

Why the estimators are NOT Functionals
---------------------------------------

The criticality eigenvalue and production-rate **estimators**
(:meth:`~orpheus.numerics.iteration.KEigenvalue.compute_keff` and
:meth:`~orpheus.numerics.iteration.KEigenvalue.compute_production_rate`)
are the obvious candidates to wrap as ``Functional`` objects — and they
are deliberately **not**. The eigenvalue estimator is a **ratio** of two
pencil-dependent contractions,
:math:`\sum(F\psi)\,/\,\sum\bigl((A-S)\psi\bigr)` — it consumes the
whole pencil :math:`(A - S,\; F)` (carried on the ``KEigenvalue``
instance's posing since 2026-09-14; before then, an operator triple
:math:`(A, S, F)` and a subtraction of two contractions) together with
the iterate :math:`\psi`, not a lone field acted
on by a single co-vector. That ratio-of-pencil-contractions shape is not
the ``evaluate(x) -> R`` shape of a
:class:`~orpheus.numerics.functional.Functional` (a linear co-vector on
one vector space). The category simply now *names* what their
field-to-scalar **core** is (the production-rate contraction
:math:`\sum(F\psi)`), without forcing the estimators into a wrapper that
would misrepresent their arity. They stay bare (hardwired) methods,
arithmetic bit-identical to the pre-R8 module-level defaults they
replaced (pinned by ``tests/gates/numerics/test_estimators_as_functionals.py``),
and the honesty of *not* wrapping them is itself a category-correctness
claim.  ⚠ The :math:`k` estimator's arithmetic did move once afterwards,
at the 2026-09-14 re-posing onto
:meth:`EigenPosing.rayleigh <orpheus.numerics.posing.EigenPosing.rayleigh>`
— a deliberate ULP-level re-baseline (the loss applied once), measured
and recorded; the production-rate estimator is unchanged, and the pin
above is the gate that states the new spelling.

.. note:: **Injection seam retired (R8, #259 P1, 2026-07-03).** Before
   this, these estimators were injectable *callables* — the
   ``_default_keff_estimator`` / ``_default_production_estimator`` module
   functions were the **defaults** of ``KEigenvalue``'s ``keff_estimator``
   / ``production_estimator`` kwargs, which a caller could override.  The
   kwargs, the ``KeffEstimator`` / ``ProductionEstimator`` aliases, and
   the ``_default_*`` functions are gone; the spellings moved verbatim
   onto the hardwired methods above.  The seam was dead **by design** —
   at a converged eigenpair every estimator consistent with the posed
   problem agrees, so an injected *different* estimator could only be
   inconsistent (illegal states unrepresentable).  See the full R8
   rationale — the consistency theorem and the honest-``A.apply``
   contract — in the *KEigenvalue: outer power iteration* section of
   :doc:`/theory/methods/sn/index`.

.. note::

   **Source map.** Category Protocol:
   :class:`orpheus.numerics.functional.Functional` (L1). Generic numerics
   leaf: :class:`~orpheus.numerics.functional.InnerProductFunctional`
   ``⟨w, ·⟩`` (L1). Transport leaves:
   :class:`~orpheus.transport.reaction_rate_functional.ReactionRateFunctional`
   (the per-cell density, specialising ``InnerProductFunctional``) and
   :class:`~orpheus.transport.integrated_reaction_rate.IntegratedReactionRate`
   (the volume-integrated scalar, the pairing of the co-vector
   ``Σx ⊙ V.integral``, :class:`~orpheus.numerics.space.Covector`) (L2).
   Rank-1 constructor:
   :func:`~orpheus.numerics.elementary_operators.outer`. Intrinsic-category gate:
   ``tests/gates/transport/test_functional_category.py`` (Functional ≠
   LinearOperator, both directions + discriminator foils). Correctness:
   ``tests/gates/transport/test_reaction_rate_functional.py`` (the closed-form
   :math:`k_\infty = \lambda_{\max}(A^{-1}F)` per-term oracle —
   production AND absorption pinned independently — + the hand-derived
   double-loop density reference + the no-measure guard);
   ``tests/gates/transport/test_integrated_reaction_rate.py``
   (:math:`k_\infty` as the ratio of integrated rates) and
   ``tests/gates/sn/operators/test_production_rate_counts_n2n.py`` (the
   ``(n,2n)`` term of SN's production rate). Dyad laws: ``tests/gates/numerics/test_outer_dyad.py``
   (action / rank-1 / adjointability / linearity). Estimator honesty:
   ``tests/gates/numerics/test_estimators_as_functionals.py``. The
   field-to-scalar contraction is coded in three places today
   (SN / CP / numerics) — unifying that fragmentation is tracked on #259.


.. _integral-kernel-category:

The integral-kernel category (the §5.6 Kernel suffix)
=====================================================

The §5.6 suffix law's middle term is the **Kernel**: a
:class:`~orpheus.numerics.operator.LinearOperator` whose action is
**nonlocal** — it integrates the carrier field against a measure on one
or more axes — distinct from a LOCAL / diagonal
:class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`
(:eq:`multiplication-operator-action`, the §5.7 Operator) and from a
field→scalar :class:`~orpheus.numerics.functional.Functional`
(:eq:`production-rate-functional`). The single discriminator is
**locality** (Frame 3): a multiplication operator's output at a point is
a pointwise function of the input *there*, while a Kernel's output reads
the input across an integrated axis. #257 S6 names this category as the
:class:`orpheus.transport.operators.integral_kernel_operator.IntegralKernelOperator`
Protocol — a **refinement of** LinearOperator (it still has ``apply`` +
the two-axis predicates, UNLIKE the disjoint Functional) that adds a
single ``kernel`` member exposing the integral structure as a
:class:`~orpheus.numerics.operator.LinearOperator`:

.. math::
   :label: integral-kernel-category

   (A\,\psi)(x) \;=\; \int K(x, x')\,\psi(x')\,d\mu(x') ,
   \qquad K \;=\; A.\mathrm{kernel}.

.. implements:: integral-kernel-category
   :by: orpheus.transport.operators.integral_kernel_operator.IntegralKernelOperator.kernel

   **Implemented by** the Protocol member whose declaration *is* this
   equation, verbatim in its docstring: a kernel operator is one that can
   hand you its :math:`K`, returned as the common
   :class:`~orpheus.numerics.operator.LinearOperator` supertype. This is the
   declaration-site reading again — the same one taken for
   :eq:`operator-apply`.

   The two concrete kernels carry their **own** labels
   (:eq:`fission-as-dyad` for the rank-1
   :class:`~orpheus.numerics.operator.TensorProductOperator`,
   :eq:`scattering-aniso-composite` for the :math:`R\circ\Lambda\circ M`
   :class:`~orpheus.numerics.operator.OperatorProduct`); this declaration is
   the **category**, not an instance of it.

The two named transport instances are the Boltzmann emission kernels.
**Fission** exposes the rank-1 **dyad** :math:`F = |\chi\rangle\langle
\nu\Sigma_f| = \texttt{outer}(\chi,\,\mathrm{ReactionRateFunctional}(\nu
\Sigma_f))` (a :class:`~orpheus.numerics.elementary_operators.RankOneOperator`, lifted
to a :class:`~orpheus.numerics.operator.TensorProductOperator` only to
advertise the spatial-axis broadcast). Its row co-vector
:math:`\langle\nu\Sigma_f|` is the S5 :eq:`production-rate-functional`
density, and the matvec routes *through* that functional's ``evaluate``
(:ref:`fission-as-dyad`) — there is no fused procedural twin. **Scattering**
exposes the anisotropic Legendre redistribution :math:`R \circ \Lambda
\circ M` (an :class:`~orpheus.numerics.operator.OperatorProduct` whose
middle factor is the moment-space
:eq:`scattering-as-tensor-product-sum`); the isotropic :math:`P_0`
in-scatter is the local component of the full scattering ``apply``.
(The :math:`(n,2n)` doubling stood beside it in this list until
2026-08-30; it is now a separate first-class operator entirely —
:ref:`scattering-binding-cs4c`.) Fission is the **rank-1
(single-mode) degenerate** of scattering's multi-mode spectral sum — the
polyadic/block-term view of :ref:`emission-kernels-btd` makes the
relationship precise. The matvec arms of both operators are UNCHANGED in
S6 (additive, bit-identical).

The scattering kernel :math:`R\circ\Lambda\circ M` is not an arbitrary
nonlocal operator: it is the **spectral theorem** :math:`A = U\Sigma U^*`
of a rotationally-invariant kernel. The scattering kernel
:math:`\Sigma_s(\hat\Omega\cdot\hat\Omega')` depends only on the
direction cosine — a *zonal* kernel — so by the Funk–Hecke theorem the
spherical harmonics are its eigenfunctions, with eigenvalues the
Legendre moments :math:`\Sigma_{s,\ell}` (the diagonal of
:math:`\Lambda` =
:class:`~orpheus.transport.operators.transfer.LegendreMomentTransfer`). Reading
:math:`M` = :math:`U^*` (change of basis *into* the eigenbasis),
:math:`\Lambda` = :math:`\Sigma` (the diagonal spectrum), and
:math:`R` = :math:`U` (synthesis *out of* it) is what makes the
conjugation
:math:`S = \tfrac{1}{W}\,\texttt{conjugate}(\texttt{frame}, \Lambda)` — the
scattering **2-cell** of the carrier-grid double category
(:ref:`carrier-grid-double-category`) — a *spectral* statement: the
horizontal adjoint pair :math:`(M, R)` is the unitary diagonalising the
vertical :math:`\Lambda`. This is also why the harmonic frame is
**scattering's** frame: the spherical harmonics are *scattering's*
eigenbasis, and the streaming operator — the :math:`\ell=1` direction
irrep — is the one transport operator the basis does **not**
diagonalise (it couples :math:`\ell\!\leftrightarrow\!\ell\pm1`, the Pℓ
recurrence). The full Funk–Hecke / Schur derivation, the literature
corroboration, and the unifying principle *"an operator owns its frame
iff the frame is its eigenbasis"* (which also explains why energy
condensation and spatial homogenisation are Petrov-Galerkin, not
Galerkin) are in :ref:`frame-eigenbasis-ownership`
(:doc:`/theory/foundations/frame`).  **Ownership in that sentence is
mathematical, not constructional** — which basis diagonalises which
operator — and the two came apart at CS4c step 3, where the frame
stopped being minted inside :math:`S`'s constructor and became a shared
object handed in (:ref:`scattering-binding-cs4c`).

.. vv-status: integral-kernel-category documented

The locality criterion completes the partition
-----------------------------------------------

With the Kernel category named, the §5.6 suffix-law partition is
**complete and exhaustive**: every map in the transport algebra is an
Operator, a Kernel, or a Functional, and the boundary between Operator
and Kernel is a single mathematical criterion — **locality**. A
multiplication operator (:eq:`multiplication-operator-action`) is the
**diagonal** sub-algebra: its output at a phase-space point reads the
input only *there*. An integral kernel is everything **off-diagonal**:
its output at :math:`x` integrates the input across an axis,
:math:`(A\psi)(x) = \int K(x,x')\,\psi(x')\,d\mu(x')`. The Kernel's
``kernel`` member is exactly that integrating object :math:`K`, exposed
as a :class:`~orpheus.numerics.operator.LinearOperator` in its own right.

This is why the category is a **refinement** of
:class:`~orpheus.numerics.operator.LinearOperator` and not a disjoint
sibling like the Functional. The Protocol is written
``IntegralKernelOperator(LinearOperator[V], Protocol[V])`` — a Kernel
*is-a* LinearOperator (it keeps the inherited surface: ``apply``, the
``is_invertible`` / ``is_adjointable`` predicates, ``domain`` /
``codomain``) and merely *adds* the ``kernel`` property, which the
``@runtime_checkable`` ``isinstance`` sees on top of the inherited
members. The
refinement is **strict**, which the intrinsic gate verifies in both
directions: a kernel-less LinearOperator
(:class:`~orpheus.numerics.operator.IdentityOperator`, the local
:class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`)
is **not** a Kernel, and a :class:`~orpheus.numerics.functional.Functional`
(no ``apply``, no ``kernel``) is **not** a Kernel either. Variance is
inherited verbatim from LinearOperator — a Kernel's ``apply(x: V) -> V``
is invariant by dual use (no variance warning), *unlike* the co-vector
Functional that needed contravariant input + covariant output.

The two emission kernels: fission and scattering
------------------------------------------------

The two named transport instances are the Boltzmann **emission**
kernels, living in :mod:`orpheus.transport.operators`. Each gains a
``kernel`` member that satisfies the Protocol. **Scattering** is reframed
*in place* and additively: its ``kernel`` is the semantic reading of an
existing matvec that stays byte-for-byte unchanged, a cross-check rather
than a rewrite. **Fission**, by contrast, was genuinely *re-realized* as
the dyad :math:`|\chi\rangle\langle\nu\Sigma_f|` whose ``apply`` routes
through the production-rate functional (:ref:`fission-as-dyad`) — the
earlier "fused realization vs. semantic decomposition" split is gone,
because the dyad *is* the realization. The matvec **value** is unchanged
(0 ULP, :ref:`reaction-rate-kinf-oracle-section`); the realization is no
longer a procedural twin of a separately-named decomposition.

.. list-table:: The two §5.6 emission kernels
   :header-rows: 1
   :widths: 16 38 46

   * - Operator
     - ``kernel`` shape
     - Why this shape
   * - **Fission** :math:`F`
     - rank-1 dyad
       :math:`|\chi\rangle\langle\nu\Sigma_f|`
       (:class:`~orpheus.numerics.elementary_operators.RankOneOperator` via
       :func:`~orpheus.numerics.elementary_operators.outer`, lifted to a
       :class:`~orpheus.numerics.operator.TensorProductOperator` for the
       spatial-axis broadcast)
     - Fission emits an isotropic source whose group spectrum
       :math:`\chi` is the same everywhere fission occurs — a rank-1
       outer product of the emission-spectrum column with the
       production-rate row co-vector.
   * - **Scattering** :math:`S`
     - :math:`R \circ \Lambda \circ M`
       (an :class:`~orpheus.numerics.operator.OperatorProduct`)
     - The anisotropic :math:`\ell \ge 1` Legendre redistribution: project
       the angular flux onto moments (:math:`M`), apply the per-:math:`\ell`
       group-to-group transfer (:math:`\Lambda`), reconstruct to
       ordinates (:math:`R`). Genuinely nonlocal in angle.

.. _fission-as-dyad:

Fission as the rank-1 dyad :math:`|\chi\rangle\langle\nu\Sigma_f|`
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Fission is the rank-1 dyad — a reconstruction **column** :math:`|\chi\rangle`
(the emission spectrum) tensored with a functional **row**
:math:`\langle\nu\Sigma_f|` (the production-rate co-vector):

.. (vv-status rationale) Structural / decomposition of the fission
   operator — the rank-1 dyad reading. Not a solver claim; the verifiable
   content is the closed-form k∞ = λ_max(A⁻¹F) correctness of the row
   co-vector (``tests/gates/transport/test_reaction_rate_functional.py``) and the
   0-ULP equivalence of the dyad apply to the matvec arm
   (``tests/gates/sn/operators/test_fission_kernel_crosscheck.py``).
.. vv-status: fission-as-dyad documented

.. math::
   :label: fission-as-dyad

   F \;=\; |\chi\rangle\langle\nu\Sigma_f|
     \;=\; \texttt{outer}\bigl(\chi,\;
           \mathrm{ReactionRateFunctional}(\nu\Sigma_f)\bigr),

read right-to-left as the dyad action :math:`F\,\phi = \chi \cdot
\langle\nu\Sigma_f,\phi\rangle`: the row co-vector
:math:`\langle\nu\Sigma_f|` contracts the flux over groups to the scalar
emission **density** (the S5 :eq:`production-rate-functional`, exposed as
:attr:`IsotropicFission.production_rate <orpheus.transport.operators.isotropic_transfer.IsotropicFission.production_rate>`),
and the column :math:`\chi` broadcasts it back across the emission groups.
The realization is literally that dyad — ``outer(chi,
self.production_rate) & IdentityOperator()`` — and the matvec **routes
through** the row's ``evaluate`` (``coding-elegance`` Pattern 5: build the
*right primitive*; here the right primitive *is* the contraction, not a
parallel description of one). Because there is one contraction and not
two, the "fused vs. unfolded" distinction the earlier S5 design carried
**no longer exists** — :ref:`the verification section <reaction-rate-kinf-oracle-section>`
records the resulting upgrade from the dissolved procedural twin to the
closed-form :math:`k_\infty = \lambda_{\max}(A^{-1}F)` oracle.

.. note::

   **Where the dyad lives, since CS4c step 4 (2026-08-30).**  The
   arithmetic home of this equation moved from the angular operator to
   the **energy binding**
   :class:`~orpheus.transport.operators.isotropic_transfer.IsotropicFission`,
   which is one half of the step's ruling that the fission channel is
   **two bindings of one datum**: a representation-free
   :class:`~orpheus.transport.kernels.FissionKernel` pair
   :math:`(\chi, \nu\Sigma_f)` per material, bound once on the *scalar*
   space (this dyad) and once on the *angular composite*
   (:class:`~orpheus.transport.operators.fission.FissionOperator`, the
   frame's :math:`\ell = 0` conjugation of the same dyad —
   :ref:`sn-fission-binding-adjoint`).
   :attr:`FissionOperator.kernel
   <orpheus.transport.operators.fission.FissionOperator.kernel>` and
   :attr:`FissionOperator.production_rate
   <orpheus.transport.operators.fission.FissionOperator.production_rate>`
   survive as *delegations* to that one home, so both spellings still
   read the identical object — which is why both are declared below.
   Two consequences for a reader of the transcriptions:

   * the column :math:`|\chi\rangle` is no longer "an array on the
     operator" — it is ``self.fission.gather_chi(bulk.shape[1:])``, a
     **gather** of the validated per-material kernels over the binding's
     own bulk shape (SPACE FIRST: the ends size the data);
   * the row is built from the gathered
     :math:`\nu\Sigma_f` rather than read off a facade field, because
     the operator no longer retains a ``MaterialXSField`` at all —
     ``FissionOperator.chi`` / ``.sig_p`` / ``.mat_xs`` are **retired**.

.. implements:: fission-as-dyad
   :by: orpheus.transport.operators.isotropic_transfer.IsotropicFission.kernel

   **Implemented by** the equation transcribed, in its one arithmetic
   home: ``chi = self.fission.gather_chi(tuple(bulk.shape[1:]))`` then
   ``return outer(chi, self.production_rate) & IdentityOperator()``. Both
   ``apply`` arms route the matvec **through** this kernel, and
   :meth:`RankOneOperator.apply <orpheus.numerics.elementary_operators.RankOneOperator.apply>`
   is ``recon * functional.evaluate(x)`` — so there is one contraction, not
   a fused realization sitting beside a named one.

.. implements:: fission-as-dyad
   :by: orpheus.transport.operators.isotropic_transfer.IsotropicFission.production_rate

   **Implemented by** the dyad's row co-vector
   :math:`\langle\nu\Sigma_f|`, exposed as the binding's own member:
   ``ReactionRateFunctional(CrossSectionField(values=nu_sig_f, space=bulk))``
   over the gathered ``nu_sig_f``.

.. implements:: fission-as-dyad
   :by: orpheus.transport.operators.fission.FissionOperator.kernel

   **Implemented by** the angular binding's *delegation* — ``return
   self.isotropic_energy.kernel``. It is declared because the §5.6
   integral-kernel
   Protocol and
   :class:`~orpheus.sn.operators.radial_characteristic.RadialCharacteristicEmission`
   reach the dyad through this name; the arithmetic is the energy
   binding's above, so the two can never disagree.

.. implements:: fission-as-dyad
   :by: orpheus.transport.operators.fission.FissionOperator.production_rate

   **Implemented by** the same delegation on the row factor — ``return
   self.isotropic_energy.production_rate``.

.. note::

   **What was tried and rejected — the three-factor composition** :math:`F
   = M_\chi \circ \mathrm{ProductionRate} \circ M_{\nu\Sigma_f}`. An
   earlier reading framed fission as a literal three-operator product:
   multiply by :math:`\nu\Sigma_f`, contract to the density, re-broadcast
   through :math:`\chi`. It was abandoned for two reasons. First, it is
   **dimensionally inconsistent as a composition of operators**: the
   middle factor :math:`\mathrm{ProductionRate}` is a *Functional* (field
   :math:`\to` scalar-field), not a field-:math:`\to`-field operator, so
   the three pieces do not chain as a clean
   :class:`~orpheus.numerics.operator.OperatorProduct` of
   :class:`~orpheus.numerics.operator.LinearOperator`\ s — the
   "composition" silently changed category mid-chain. Second,
   :math:`M_\chi` is **rank-changing** (it takes one scalar density per
   cell and expands it across the :math:`n_g` emission groups), not a
   diagonal
   :class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`,
   so even reading it generously it is not the multiplication operator the
   :math:`M_\bullet` notation implies. The honest form is the **two-factor
   dyad** :math:`|\chi\rangle\langle\nu\Sigma_f|`: the column and the row
   are the only two objects, and the rank-1
   :class:`~orpheus.numerics.elementary_operators.RankOneOperator` is the principled
   primitive that *is* the dyad's effect — its ``apply`` routes the matvec
   through the row functional, with no intermediate operator stages to
   materialise.

Transfer as the nonlocal-in-angle kernel
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The transfer :attr:`kernel <orpheus.transport.operators.transfer.TransferOperator.kernel>`
is the :class:`~orpheus.numerics.operator.OperatorProduct`
:math:`R \circ \Lambda \circ M` built from the SH frame's analysis
face ``FrameAnalysis.of(frame)`` (:math:`M`),
:class:`~orpheus.transport.operators.transfer.LegendreMomentTransfer` (:math:`\Lambda`),
and the frame's reconstruction face ``FrameReconstruction.of(frame)``
(:math:`R`). It is the strictly-anisotropic :math:`\ell \ge 1` part of the
full ``apply``: the isotropic :math:`P_0` in-transfer and the
per-ordinate :math:`1/W` normalisation
are the **local / separate** components that live *outside* the kernel
(a strict sub-component, pinned). The kernel reproduces the existing
anisotropic moment path :math:`R(\Lambda(M\psi))` byte-for-byte (0 ULP);
its physics L1 backing is the existing anisotropic MMS gate
``tests/gates/sn/verification/mms/test_curvilinear_aniso_scattering_p1.py``,
not a new reference.

**Both collision gains are this kernel, since #426 step 2** (2026-09-04).
The :math:`(n,2n)` doubling was an entry in the *local / separate* list
above until 2026-08-30, when the extraction gave the channel its own
operator (:ref:`scattering-binding-cs4c`) — and that operator then
carried a :math:`\Lambda` of one block, because its kernel held one
matrix and its frame was minted at :math:`L = 0`.  It now holds the
channel's whole Legendre stack at the solve's order, so
:math:`N_{2n} = \tfrac1W R\,\Lambda_{2n}\,M` is the same product as
:math:`S` over a different middle factor.  What distinguishes the two is
the yield inside :math:`\Lambda` — :math:`\Lambda_c = y_c \sum_\ell
P_\ell \otimes \Sigma_{c,\ell}` with :math:`y_S = 1`,
:math:`y_{2n} = 2` — and nothing else in this section.

.. note::

   The moment-space :math:`\ell`-sum :math:`\Lambda = \sum_\ell
   P_\ell \otimes \Sigma_{s,\ell}`
   (:eq:`scattering-as-tensor-product-sum`) is real and realized — it is
   what :class:`~orpheus.transport.operators.transfer.LegendreMomentTransfer`
   *is*. ⚠ Since 2026-09-02 (#429 / ERR-080) its per-:math:`\ell` block
   contraction is selected by the RANK of the operator's angular head
   (its coefficient layout, read through
   :func:`~orpheus.numerics.spaces.moment_head.head_layout`), because a
   1-D rule's head is FLAT and has no :math:`m` axis: the projector
   :math:`P_\ell` is ``layout.degree_block(l)``, not a hard-coded
   ``[l, :2l+1]`` (:ref:`spaces-moment-head`). Lifting that shape up to the **full** kernel
   :math:`R\circ\Lambda\circ M` was **considered and rejected**. A sum of
   tensor products (a combination whose words are
   :class:`~orpheus.numerics.operator.TensorProductOperator`) would
   require :math:`R` and :math:`M` to be tensor-product *factors* on
   independent axes, but they are rank-changing einsums that mix the
   ordinate and harmonic-coefficient axes — they are *not* valid
   tensor-product factors. Expressing the kernel as such a sum would be a
   re-derivation of the moment redistribution, not a re-presentation of
   the existing one; whether a separable sum earns its own type is
   #260. The :math:`1/W` per-ordinate normalisation lives *outside* the
   kernel (the kernel is the redistribution, not the :term:`quadrature`
   weighting).

.. _scattering-binding-cs4c:

The CS4c binding — what S retains, and what it is handed
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Everything above is about what :math:`S` *is*.  This subsection is
about what :math:`S` **holds** — the CS4c step-3 rebind (design record
``.claude/plans/cs4c_binding_design.md`` §§2, 4, 14), which changed the
constructor from *"a cross-section facade plus a quadrature plus an
optional space"* to *"representation-free data plus two minted arrows
plus two mandatory ends"*.  The arithmetic did not move; what moved is
which object is allowed to know what.

**The exact constructor retains exactly what the instance uses.**

.. list-table:: What ``ScatteringOperator(...)`` takes, and why
   :header-rows: 1
   :widths: 22 34 44

   * - Field
     - What it is
     - Why the operator retains it
   * - ``transfer``
       (positional, first)
     - a :class:`~orpheus.transport.material_field.TransferMaterialField`
       — the frozen per-material
       :class:`~orpheus.transport.kernels.TransferKernel` map (a Legendre
       stack **and its yield**) paired with the mesh's own material
       layout — **already brought to** this binding's Legendre order
     - the representation-free datum: what each material does, and
       where each material sits.  The order **is** the field's:
       :attr:`~orpheus.transport.operators.transfer.TransferOperator.legendre_order`
       is a derived read (``self.transfer.order``), so there is no
       second place an order could be stored and disagree.  (The
       accessor was ``scattering_order`` until #426 step 2 — a channel
       name on a channel-generic core; the solver *parameter* keeps that
       name, because it is the SCATTERING stack the clamp reads.)  Since #426
       step 2 (2026-09-04) the field is also what makes the operator
       channel-generic: the same constructor takes the scattering
       channel (:math:`y = 1`) or the :math:`(n,2n)` channel
       (:math:`y = 2`), and nothing else in the class knows which.
   * - ``flux_analysis``
       (kw-only)
     - the minted :math:`M\otimes I` face,
       ``AngularFlux → HarmonicMomentFlux``
     - the windowed bulk projection and the adjoint gates apply it
       directly; it also carries the frame (hence the measure, hence
       :math:`W`) without the operator storing either.
   * - ``source_reconstruction``
       (kw-only)
     - the minted :math:`R\otimes I` face,
       ``HarmonicMomentSourceSink → AngularSourceSink``
     - the windowed in-scatter arm's typed :math:`R`: it synthesises
       the per-ordinate source on its own bound codomain.
   * - ``domain``, ``codomain``
       (kw-only, **mandatory**, write-once)
     - the composite full-field space, both, for the shipped
       endomorphic binding
     - the
       :class:`~orpheus.transport.operators.bound_operator.BoundOperator`
       base's contract: a bound operator is an arrow and an arrow has
       two ends (:ref:`bound-operator`).  Naming both at every exact-ctor site is what makes
       the domain/codomain **swap** — the ERR-002 / ERR-076
       transposition family, which type-checks and yields a well-formed
       *reversed* arrow — unspellable-silently.

What is **gone** from that list is the point: no ``mat_xs`` facade, no
``quadrature``, no ``Optional`` space.  The facade was a whole
cross-section library where a scattering operator needs one channel;
the quadrature was a *second* source of the angular measure, sitting
beside the frame's own; and an optional space made "which space is this
operator on?" answerable with ``None``, which is how the energy-extent
guard came to be inert on the majority path elsewhere in this algebra.

**The frame is constructed outside and handed in.**  The tier-2
classmethod
:meth:`~orpheus.transport.operators.transfer.TransferOperator.from_solver_data`
takes ``(mat_xs, scattering_order, space)``, extracts **its role's**
channel, reaches the frame, mints the two faces, and **forgets the
frame**.  Since #426 step 2 that classmethod lives on the shared core
and the ROLE supplies only ``channel`` — the one-line answer to *which*
``Mixture`` channel to read — so :math:`S` and :math:`N_{2n}` mint
through one body, at one order, into one interned frame.  The blessed chain is one spelling, used by every consumer:

.. code-block:: text

   composite space → .summand("bulk") → axes[0]
                   → axis.formed, asked to be a Quadrature  (the stored object)
                   → frame_faces.angular_frame(Quadrature, L)        (interned per (rule, L))
                   → HarmonicFrame.from_galerkin(...)   (interned on the upstream frame)

wrapped as
:meth:`HarmonicFrame.for_space
<orpheus.transport.frames.harmonic_frame.HarmonicFrame.for_space>`.
Both hops intern, so "one frame per (axis content, :math:`L`)" is an
**object identity**, not a convention: :math:`S`, :math:`F`, and the
angular-windowing method minting from the same posed space receive the
same frame object and therefore the same cached projection table.  The
same-metric guarantee is likewise structural rather than checked — the
:class:`~orpheus.numerics.quadrature.Quadrature` is the single source of
the weights, and no copy exists that could drift from it.  This is why
the frame could not stay a constructor-owned cached property: a frame
minted *inside* :math:`S` is unreachable by :math:`F` and by the
windowing method, so sharing would have to be re-established by passing
:math:`S` around, which is exactly the coupling the shared factory
exists to remove.

**Why the faces sit on the constructor and the frame at tier 2** —
two independent reasons, and the second is the sharper one:

1. *The operator only needs the products.*  A frame is a factory; the
   operator's instance state is what the factory made.  Retaining the
   factory as well would be the stage-2 generator anti-pattern (keeping
   the generator beside the generated), and the accessor
   :attr:`~orpheus.transport.operators.scattering.ScatteringOperator.frame`
   costs no state at all — it reads ``flux_analysis.frame``, i.e. the
   provenance already riding on a retained product.  It is documented
   as provenance, kept for prototyping, and retirement-tracked.
2. *A frame-welded constructor forbids the negative controls its own
   correctness gate needs.*  The tightness gate below reds by
   constructing faces with a **deliberately wrong embedding**.  If the
   constructor took a frame and minted the faces itself, spelling that
   control would require doctoring a frame — a much larger and less
   honest fixture than handing in a hand-built pair of faces carrying
   the right spaces and the wrong measure.  The exact ctor is the
   cheap-fixture surface *because* it takes the products.

The tier-2/exact-ctor split then owes one gate, and gets it: every
extract-and-mint classmethod is pinned against the exact constructor on
the same inputs (``tests/gates/transport/test_tier2_equivalence_s_family.py``),
so the hand-built fixtures the rest of the suite uses provably stand for
what production builds — the standing hazard being that a *convenience*
factory populates a field the *composite* factory forgets, and the
test-side fixture then exercises a guard production never reaches.

**The fused composites are now built once per operator, not once per
apply.**  :attr:`~orpheus.transport.operators.transfer.TransferOperator.kernel`
and
:attr:`~orpheus.transport.operators.transfer.TransferOperator.full_transfer_kernel`
are ``cached_property``: the bound field is immutable, so the cache
cannot go stale.  The step-0 execution census measured the pre-rebind
rate at up to **911** satellite :math:`\Lambda` instances minted inside
a single Krylov :math:`k`-solve (once per ``apply``); after the rebind
it is one per construction.  The measurement is worth keeping because
the *reason* is architectural rather than a missing ``lru_cache``:
before the rebind the operator held a facade and re-derived the moment
operator from it on every call, because there was no immutable datum it
could have cached against.

**The datum's shape (the O-6 landing, and what #426 step 2 did to
it).**  :class:`~orpheus.transport.material_field.TransferMaterialField`
and its :class:`~orpheus.transport.material_field.FissionMaterialField`
sibling specialise one generic base, ``MaterialField[K]``, which owns
the pairing (per-material kernel map × mesh layout), the single
per-material dispatch loop, and the ONE gathered ``(ng, ng)``
contraction primitive — with the trailing ``...`` subscript that lets a
linear-discontinuous :math:`2^d` spatial-moment axis ride through as a
broadcast spectator.  The subclasses add the *domain* vocabulary
(:meth:`~orpheus.transport.material_field.TransferMaterialField.add_p0_source`,
:meth:`~orpheus.transport.material_field.TransferMaterialField.moment_source`,
:meth:`~orpheus.transport.material_field.TransferMaterialField.add_to_group_rate`),
and the cell-index partition itself belongs to
:class:`~orpheus.transport.mesh.material_mesh.MaterialMesh` — mesh owns
machinery, so every field over one mesh shares one ``np.where``.  This
is where the eight ``apply_*`` arms of the old cross-section facade
went: not onto the operators (which would have re-scattered them) and
not onto the kernels (which know no layout), but onto the *pairing* of
kernel and layout, which is the only object that has both.

O-6 landed **three** transfer-side subclasses where there are now one.
``ScatteringMaterialField`` and ``N2NMaterialField`` were member-for-member
twins whose only difference was that the :math:`(n,2n)` verbs multiplied
their contraction by 2 and existed for :math:`\ell = 0` alone
(``add_emission`` / ``moment_emission``).  #426 step 2 read that
difference for what it is — a **datum**, the channel's yield :math:`y`,
which the tape itself stores folded into every Legendre order
(ENDF-102 Eq. 6.1/6.3) — and collapsed both onto
:class:`~orpheus.transport.material_field.TransferMaterialField`, whose
every verb carries ``scale = self.multiplicity``.  The
:math:`y = 1` path is bit-identical by construction (the scale branch is
skipped), and the arithmetic a :math:`y > 1` channel adds on top —
production accounting :math:`(y-1)\,\Sigma_{c,0}^{T}\phi` — vanishes
for scattering by arithmetic rather than by a branch, so no verb names a
channel.  This is the type-vs-property rule applied to a *pair of
fields*: two isomorphic realizations under one morphism (scale by
:math:`y`) are one type with a property, not two types.

The tightness gate — what makes the faces the RIGHT faces
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Handing faces in raises a question a self-minting constructor could
pretend not to have: *what stops a caller binding a pair of faces that
are not adjoint to each other?*  The failure this guards against is
catalogued — **ERR-039**, a claimed :math:`\Pi^{*} = R` that was in
fact the addition-theorem reconstruction, i.e. an adjoint claim that
held under one embedding and not under the one that shipped.  The gate
(``tests/gates/transport/frames/test_binding_tightness.py``) runs three legs,
and the third is a recorded blindness rather than a claim:

.. list-table:: The three legs, and what each can see
   :header-rows: 1
   :widths: 14 42 44

   * - Leg
     - Property
     - Measured (:math:`L = 1, 2, 3`)
   * - (i) Galerkin
     - the shipped analysis face's Hilbert adjoint **is** the
       reconstruction over the measure's total weight,
       :math:`M^{\dagger} = R/W`, swept as matrices under the frame's
       OWN space metrics — no hand-derived Gram
     - shipped embedding :math:`\le 1.1\times10^{-15}`; a face re-minted
       with a **constant** embedding :math:`\Sigma w/N` reads
       :math:`3.3\times10^{-1}`, an **unweighted** one :math:`8.7` —
       the G6.3 87 %-class margin.  This leg is the ERR-039 catcher.
   * - (ii) multiplicativity
     - :math:`\mathrm{bind}(K_1 K_2) = \mathrm{bind}(K_1)\,
       \mathrm{bind}(K_2)` on Funk–Hecke eigenstacks — true iff the
       frame is **tight** on the spanned harmonics
     - tight rule :math:`\le 10^{-13}`; the equispaced-equal-weight
       control :math:`\ge 10^{-3}`.  Composition of zonal kernels is
       the elementwise product of their :math:`\ell`-stacks, so the
       product operand is built gate-side from the stacks — no kernel
       product API is minted for one consumer.
   * - (iii) :math:`\ell = 0`
     - **blindness, asserted**: at :math:`L = 0` both a tight and a
       non-tight rule read clean on both legs
     - so an :math:`\ell = 0` gate discriminates nothing; the
       :math:`\ell \ge 1` rows are the coverage, and writing the
       blindness as an assertion is what stops it silently ceasing to
       be true

.. note::

   **Two negative controls were chosen by measurement, and one earlier
   choice was refuted by it.**  The pre-carve plan warned that
   ``gauss_legendre(L)`` is maximally non-tight
   (:math:`\lVert MR - I\rVert = 1`) yet **blind** on zonal
   multiplicativity — measured :math:`\le 5.9\times10^{-16}` over 200
   draws.  Re-measured *through the shipped faces* (F-0 Parseval
   metrics, producer-side :math:`1/W`) it is **not** blind in that
   spelling (relative :math:`3.0` / :math:`4.3` at :math:`L = 2, 3`),
   so the recorded hazard was a property of the probe's raw-table
   binding rather than of the gate's construction.  The equispaced rule
   remains the shipped control, on its own measured bite.  The
   disagreement is recorded rather than quietly resolved, because the
   two numbers are answers to two different questions.

.. warning::

   **There is no kernel dagger, and there will not be one absent a
   consumer that can state its hypotheses.**  The obvious spelling for
   an adjoint leg — compare ``bind(K).H`` against an independently
   assembled ``M†K†R†`` — was **refuted at design time**:
   :math:`(RKM)^{\dagger} = M^{\dagger}K^{\dagger}R^{\dagger}` is an
   algebraic identity of the metric adjoint for *any* three maps and
   *any* nondegenerate metrics, so a wrong embedding enters both sides
   and cancels.  Measured :math:`\le 2.24\times10^{-16}` under the
   correct, the constant, AND the unweighted embedding — a reading that
   cannot change, which is not evidence.  The identity is kept as a
   documented **theorem** in the gate module, never as an assertion.

   The deeper reason is worth stating, because it decides where an
   adjoint may live at all: an adjoint is defined by
   :math:`\langle A\psi,\varphi\rangle_{G_W} = \langle\psi,
   A^{\dagger}\varphi\rangle_{G_V}`, which reads **both** metrics — so
   it is a property of the *bound operator*, not of the kernel data.  A
   metric-free involution on the data does exist (swap the transfer
   matrix's indices), and it is genuinely well-defined as data; what it
   is not is an adjoint.  ``bind(swap(K)) = bind(K)†`` is a
   *conditional* theorem of the binding whose hypotheses only the
   binding can check (counting measure on energy, a tight frame on
   angle, nondegenerate metrics).  Putting a ``.dagger`` on the kernel
   would place an adjointness claim where its hypotheses are
   unknowable.  The type system already says so on the sibling channel:
   :class:`~orpheus.transport.kernels.FissionKernel` **refuses**
   ``FissionKernel(chi=νΣf, nu_sig_f=χ)`` by its own :math:`\chi`
   simplex guard — the adjoint image of a fission datum is not a
   forward fission datum, because the simplex invariant is directional
   physics.

.. _emission-kernels-btd:

The two emission kernels as a tensor decomposition (a lens, not a type)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Seen through the vocabulary of tensor decompositions, fission and
scattering are the **same object at two ranks**, and naming the relationship
sharpens why fission is the simpler one. This subsection is a *reading* —
a lens that organises the two kernels — **not** a new type to build. The
right-grained primitives already exist (the dyad
:func:`~orpheus.numerics.elementary_operators.outer`, the
:class:`~orpheus.transport.frames.harmonic_frame.HarmonicFrame`, and the
``⊗`` / :class:`~orpheus.numerics.operator.TensorProductOperator`); the
decomposition vocabulary names what they already *are*.

.. list-table:: The emission kernels in tensor-decomposition vocabulary
   :header-rows: 1
   :widths: 18 30 52

   * - Kernel
     - Decomposition
     - Reading
   * - **Fission** :math:`F`
     - rank-1 (CP atom)
       :math:`|\chi\rangle\langle\nu\Sigma_f|`
     - A single canonical-polyadic term: one emission column
       :math:`\chi` against one production row :math:`\nu\Sigma_f`. The
       *rank-1 degenerate* of the scattering sum below — fission is the
       :math:`\ell=0`, one-mode case.
   * - **Scattering** :math:`S_{\rm aniso}`
     - orthogonal-CP / spectral sum
       :math:`\sum_\ell |Y_\ell\rangle\,\sigma_\ell\,\langle Y_\ell|`
     - A *sum* of rank-1 dyads in the spherical-harmonic eigenbasis
       (Funk–Hecke): the modes :math:`|Y_\ell\rangle` are orthogonal and
       the weights :math:`\sigma_\ell = \Sigma_{s,\ell}` are the Legendre
       moments — the spectral theorem :math:`U\Sigma U^*`, managed by the
       Frame (:math:`R\circ\Lambda\circ M`).
   * - **Full scattering** :math:`S`
     - block-term decomposition (BTD)
     - rank-1 in **angle** :math:`\otimes` a *full-rank* **energy**
       transfer :math:`\otimes` diagonal in **space**. The energy block
       is genuinely dense (group-to-group transfer is not low-rank);
       fission is its CP-rank-1 degenerate (one energy mode, one angle
       mode).

The collision operator :math:`C = M[\sigma_t]` completes the picture as
the **diagonal** term (:eq:`multiplication-operator-action`, the §5.7
multiplication operator): no decomposition, pointwise in every axis. So
the transport algebra's emission/loss structure reads as one ladder —
diagonal (collision) :math:`\to` rank-1 CP atom (fission) :math:`\to`
orthogonal-CP spectral sum (anisotropic scattering) :math:`\to` block-term
decomposition (full scattering).

.. note::

   **Since CS4c step 4 the "degenerate" reading is no longer only a
   lens — the two kernels are bound through literally the same
   faces.**  When this subsection was written, "fission is scattering's
   rank-1 degenerate" organised two operators that shared *vocabulary*
   and no code.  The step-4 rebind made the sentence structural: on the
   angular composite the two bindings are

   .. math::

      S \;=\; \tfrac{1}{W}\,R\,\Lambda_{\ell\le L}\,M ,
      \qquad
      F \;=\; \tfrac{1}{W}\,R_0\,
              \bigl(|\chi\rangle\langle\nu\Sigma_f|\bigr)\,M_0 ,

   — the **same** analysis/reconstruction faces, minted from the **same
   hub-interned** :class:`~orpheus.transport.frames.harmonic_frame.HarmonicFrame`
   (so an :math:`S` and an :math:`F` posed on one space share one
   metric by construction, not by convention), with fission taking one
   moment instead of :math:`(L{+}1)^2` and a rank-1 energy factor
   instead of a dense transfer stack.  :math:`N_{2n}` is the third
   member of the same shape, differing from :math:`F` only in that its
   :math:`\ell = 0` energy factor is a full transfer matrix
   :math:`\nu_{2n}\Sigma_{2n}^{\mathsf T}` rather than a dyad.  The
   consequence that matters is the adjoint: all three transposes are
   **one factor reversal** of the conjugated product, with no
   channel-specific :math:`w`-arithmetic anywhere
   (:ref:`sn-fission-binding-adjoint`).

   The guardrails below are unaffected — they forbid *fitting* the
   factors and *minting an umbrella type*, and neither is what the
   shared faces do.  What changed is that the "two realisations, named
   honestly" the last guardrail appeals to are now demonstrably one
   realisation used at two ranks.

.. warning::

   **The decomposition is a lens; the guardrails are load-bearing.** This
   framing must NOT be turned into machinery:

   * **Keep the energy block dense.** The group-to-group transfer is
     genuinely full-rank; do not attempt a low-rank energy factorisation.
   * **Do not import general-CP / tensor-fitting.** ALS / CP-decomposition
     *fitting* (the numerical recovery of unknown factors) is foreign to
     this algebra — the factors here are *known by physics* (:math:`\chi`,
     :math:`\nu\Sigma_f`, the :math:`Y_\ell` eigenbasis), not fitted.
   * **Do not mint a ``CPOperator`` or a polyadic umbrella type.** The dyad
     :func:`~orpheus.numerics.elementary_operators.outer`, the
     :class:`~orpheus.transport.frames.harmonic_frame.HarmonicFrame`, and
     ``⊗`` are already the right-grained primitives; an umbrella type would
     add ceremony and a conversion seam without making any illegal state
     unrepresentable (``coding-elegance`` type-vs-property: a separate type
     earns its existence only with :math:`\ge 2` non-isomorphic realisations
     under a non-identity morphism — the dyad and the Frame already *are*
     those two realisations, named honestly).

.. (vv-status rationale) Conceptual lens organising the two emission
   kernels in tensor-decomposition vocabulary; not a type and not a solver
   claim. The verifiable content is the fission dyad's closed-form k∞ gate
   and the scattering kernel's anisotropic MMS gate, both cited above.

.. _scattering-carrier-grid:

The completed carrier grid — the four leaves and the three edges
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The :math:`R \circ \Lambda \circ M` kernel above reads cleanly as an
:class:`~orpheus.numerics.operator.OperatorProduct` of three ``np.ndarray``
maps, but each factor crosses between two **typed transport carriers** —
the per-ordinate flux and its harmonic moments, in their flux and
source/sink roles. The Frame campaign's P4 phase closed those carriers
into a complete :math:`(\text{angular} \otimes \text{moment}) \times
(\text{flux} \otimes \text{source})` grid: four leaf types and the three
edges that map between them.

.. math::
   :label: scattering-carrier-grid

   \begin{array}{ccc}
     \texttt{AngularFlux}
       & \xrightarrow{\;\;M\;\;}
       & \texttt{HarmonicMomentFlux} \\[2pt]
     & & \big\downarrow{\scriptstyle\;\Lambda} \\[2pt]
     \texttt{AngularSourceSink}
       & \xleftarrow{\;\;R\;\;}
       & \texttt{HarmonicMomentSourceSink}
   \end{array}

.. implements:: scattering-carrier-grid
   :by: orpheus.transport.frames.harmonic_frame.HarmonicAnalysisOperator.apply

   **Implemented by** the diagram's top edge :math:`M` — since F-1 the
   MINTED analysis face's ``apply`` (carrier-generic over the flux/source
   columns; the flux instance is the one minted today). Role-**preserving**
   and typed as such by the face's own generics: flux in, flux out,
   representation changed.

.. implements:: scattering-carrier-grid
   :by: orpheus.transport.operators.transfer.LegendreMomentTransfer.apply

   **Implemented by** the diagram's vertical edge :math:`\Lambda` — and
   the only role-**changing** one:
   :class:`~orpheus.transport.fields.harmonic_moment_flux.HarmonicMomentFlux`
   in, ``HarmonicMomentSourceSink`` out. "Scattering turns flux into source"
   is a signature here, not a comment.

.. implements:: scattering-carrier-grid
   :by: orpheus.transport.frames.harmonic_frame.HarmonicReconstructionOperator.apply

   **Implemented by** the bottom edge :math:`R` — since F-1 the MINTED
   reconstruction face's ``apply`` (the source instance is the one minted
   today), role-preserving like :math:`M`, carrying the source leg back to
   the per-ordinate representation.

   The diagram's four **nodes** are types, not code — only the three
   **edges** have implementers, which is exactly the split
   :eq:`carrier-grid-cell` records as un-implementable.

.. (vv-status rationale) The carrier-grid layout: a named-field-typing
   identity (which carrier type sits at each node, and the role/axis
   semantics of each edge). Not a solver claim; the verifiable content is
   the role/class-identity algebra of the four leaves (the foundation
   tests ``tests/gates/sn/primitives/test_typed_source_sinks.py`` ::
   ``TestHarmonicMomentSourceSink`` and ``tests/gates/transport/frames/
   test_harmonic_frame.py``) and the 0-ULP equivalence of the typed and
   ndarray scattering arms (``test_scattering_kernel_crosscheck.py``).
.. vv-status: scattering-carrier-grid documented

The **two vertical axes** of the grid are the representation (angular ↔
moment) and the role (flux ↔ source). The four leaves and three edges:

.. list-table:: The four carriers and the three edges of the scattering grid
   :header-rows: 1
   :widths: 22 30 48

   * - Carrier / edge
     - Type
     - What it is
   * - top-left leaf
     - :class:`~orpheus.transport.fields.angular_flux.AngularFlux`
     - The per-ordinate flux :math:`\psi_n(\vec r, g)` — an element of
       the flux vector space :math:`V`, physically in its positive cone
       :math:`K` (:ref:`cone-ordered-vector-space`).
   * - top-right leaf
     - :class:`~orpheus.transport.fields.harmonic_moment_flux.HarmonicMomentFlux`
     - The flux moments :math:`\phi_\ell^m(\vec r, g)` — the same flux
       state in moment space (``(<angular head>, ng, *spatial)``:
       ``(L+1, 2L+1)`` on a rule that binds the harmonics, ``(L+1,)`` on
       a 1-D rule since 2026-09-02 — :ref:`spaces-moment-head`). A
       ``MomentField`` carrier; ``flux units`` =
       :data:`~orpheus.numerics.units.SCALAR_FLUX_UNITS` (a moment is
       angle-integrated, so the :math:`\ell=0` block **is** the scalar
       flux exactly).
   * - bottom-right leaf
     - :class:`~orpheus.transport.fields.harmonic_moment_source_sink.HarmonicMomentSourceSink`
       (bare ``MomentField``)
     - The **scattered in-scatter source** moments — the output of
       :math:`\Lambda`. A *rate density*, so it adds vectorially
       (``source + source`` is CLOSED);
       :data:`~orpheus.numerics.units.SCALAR_RATE_UNITS`. The P4 leaf that
       gave the flux→source role change a *home* (before it, the role
       change leaked to the scattering consumer as a raw ``np.ndarray``).
   * - bottom-left leaf
     - :class:`~orpheus.transport.fields.angular_source_sink.AngularSourceSink`
       (bare)
     - The per-ordinate in-scatter source :math:`Q_n(\vec r, g)` the
       sweep consumes — the bottom of the chain.
   * - :math:`M` (left edge)
     - :class:`HarmonicAnalysisOperator
       <orpheus.transport.frames.harmonic_frame.HarmonicAnalysisOperator>`
       (minted: ``S.flux_analysis``)
     - **Role-preserving, axis-changing.** Projects per-ordinate →
       moment, flux→flux *and* source→source (the minted, bound face over
       the Galerkin frame's analysis — the canonical pure-Galerkin
       :math:`\Pi`).
   * - :math:`\Lambda` (right edge)
     - :meth:`LegendreMomentTransfer.apply <orpheus.transport.operators.transfer.LegendreMomentTransfer.apply>`
     - **Role-changing, axis-preserving.** The *sole* role-changing edge:
       the per-:math:`\ell` group-transfer :math:`\Sigma_{s,\ell}` maps a
       :class:`HarmonicMomentFlux` to the
       :class:`HarmonicMomentSourceSink` it emits — flux → source, both in
       moment space.
   * - :math:`R` (bottom edge)
     - :class:`HarmonicReconstructionOperator
       <orpheus.transport.frames.harmonic_frame.HarmonicReconstructionOperator>`
       (minted: ``S.source_reconstruction``)
     - **Role-preserving, axis-changing.** Reconstructs moment →
       per-ordinate, flux→flux *and* source→source (the reconstruction
       face; the addition-theorem :math:`R`, not the Hilbert adjoint
       :math:`M^*` — under the frame's Parseval metric the two differ by
       exactly the total weight, :math:`R = W\,M^*`; see
       :ref:`frame-parseval-metric`).

The kernel of the previous subsection is the composite of these three
edges plus the producer-side normalisation,

.. (vv-status rationale) The carrier-grid composite
   S_aniso = (1/W)(R∘Λ∘M). Representational (named-field-typing)
   identity, matching the sentineled scattering-carrier-grid /
   carrier-grid-* siblings; the bit-identical composed kernel is pinned
   by test_scattering_kernel_crosscheck.
.. vv-status: scattering-aniso-composite documented

.. math::
   :label: scattering-aniso-composite

   S_{\rm aniso} \;=\; \tfrac{1}{W}\,(R \circ \Lambda \circ M)
   \;:\; \texttt{AngularFlux} \longrightarrow \texttt{AngularSourceSink},

a flux at the top-left mapped all the way round the grid to the source
at the bottom-left. The role only ever changes **once**, at :math:`\Lambda`
— that is the physical content of "scattering turns flux into source", now
visible in the type signatures rather than buried inside an ndarray chain.
The *same* :math:`M` and :math:`R` carry both the flux leg (top edge /
bottom edge, flux side) and the source leg the moment-end binding uses
below: the faces are minted per role from one interned frame, and the
role transition itself is the carriers' declared partnership
(:ref:`role-partner-declaration`) rather than a polymorphic verb.

.. implements:: scattering-aniso-composite
   :by: orpheus.transport.operators.transfer.TransferOperator._redistribute_ordinates

   **Implemented by** literally ``self.kernel.apply(bulk.values)
   / self.total_weight`` — i.e.
   :math:`\tfrac{1}{W}(R\circ\Lambda\circ M)`, the equation with its
   producer-side normalisation applied at the ``apply`` boundary.
   :math:`W` is the angular section's mass on the emitted interior
   (``AxisSectionOperator.mass``), the correctly rounded sum of the stored
   weights, so there is one place it can come from
   (:ref:`scattering-binding-cs4c`).

.. implements:: scattering-aniso-composite
   :by: orpheus.transport.operators.transfer.TransferOperator.kernel

   **Implemented by** the ``conjugate(frame, Λ)`` composite — the
   :math:`R\circ\Lambda\circ M` product **before** the :math:`1/W`, because
   the kernel is the redistribution and the :term:`quadrature` weighting
   lives outside it by design.

.. implements:: scattering-aniso-composite
   :by: orpheus.transport.operators.transfer.TransferOperator._redistribute_moments

   **Implemented by** the second, deliberately-kept realization — the
   **moment-end** binding's interior body, selected at construction
   (:ref:`cs4c-ends-select-the-body`). It spells the composite explicitly
   on the typed carriers: ``self._moment_transfer(skip_l0=True).apply(...)``
   maps flux moments to a typed
   :class:`~orpheus.transport.fields.HarmonicMomentSourceSink` (the
   role-changing edge, in the signature), then
   ``self.source_reconstruction.apply(emitted) / self.total_weight``
   synthesises the per-ordinate source on the face's own bound codomain.
   Both factors are the operator's own retained objects since the CS4c
   rebind: :math:`\Lambda` is minted on the bound kernel field, and
   :math:`R` is the **retained face**, applied on its own bound
   codomain rather than through a frame verb. Its angular-end sibling
   ``_redistribute_ordinates`` runs the fused
   :attr:`kernel <orpheus.transport.operators.transfer.TransferOperator.kernel>`
   declared above; which one exists on a given operator is fixed in
   ``__post_init__``, and neither is spelled when the binding
   :attr:`~orpheus.transport.operators.transfer.TransferOperator.is_isotropic`.

   ⛔ **This declaration named** ``TransferOperator._apply_impl`` **until
   CS4c step 5 (2026-09-04)** — the same body, then reached as a
   registered ``singledispatchmethod`` arm on the *angular*-bound
   operator when a caller happened to hand it a moment carrier. It is now
   the production body of an operator BOUND on the moment end, which is
   why the declaration can name a method instead of a dispatcher
   (:ref:`pattern-m-history`).

   Both routes are production **by design** — the moment-end binding and
   the angular-end fused kernel — and their 0-ULP agreement is the
   interchange-law coherence witness of
   :ref:`carrier-grid-double-category`, not a redundancy waiting to be
   retired.

This 2×2 scattering square is one face of a larger structure. The next
three subsections lift it to the full :math:`(\text{Representation} \times
\text{Role})` carrier grid, identify that grid as a **double category**
whose 2-cell IS :math:`\texttt{conjugate}(\texttt{frame}, \Lambda)`, and then derive
the load-bearing architectural consequence: why the flat
multiple-inheritance leaves the grid is built from are not a workaround but
the **unique principled normal form**, and why the genericity the grid
expresses belongs on the *operator* (:math:`[\textsf{Domain},
\textsf{Codomain}]`), never on the carrier.


.. _carrier-grid-double-category:

The carrier grid is a double category — two kinds of morphism, one 2-cell
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The scattering square above is not a special diagram — it is one cell of a
grid that every transport carrier and every transport operator inhabits.
A carrier is a pair

.. math::
   :label: carrier-grid-cell

   \texttt{Carrier} \;=\; (\,\text{Representation},\ \text{Role}\,),


.. no-implementation:: carrier-grid-cell
   :kind: definition

   **Nothing implements this** — it DEFINES what a carrier is. Code inhabits
   the grid; nothing computes the pair. ⚠ Note the discrimination against
   its own siblings: :eq:`carrier-grid-operator-typing` and
   :eq:`scattering-carrier-grid` carry the same *"not a solver claim"*
   rationale and ARE declarable, because a typing RULE has a materialized
   carrier (a class, a parameter list, typed methods) where a definition of
   the vocabulary does not.

and the two coordinates are **independent and orthogonal**, each governing
a different facet of the object:

* **Representation** :math:`\in \{\text{Angular},\ \text{Moment},\
  \text{Scalar},\ \text{Trace}\}` sets the **array shape** and carries the
  change-of-basis. Angular is the per-ordinate :math:`(N, n_g, *\text{spatial})`
  layout; Moment is the harmonic-coefficient
  :math:`(L{+}1, 2L{+}1, n_g, *\text{spatial})` layout; Scalar is the
  angle-integrated :math:`(n_g, *\text{spatial})` layout; Trace is the
  boundary face-cochain (the flat :math:`(\,\text{layout.total\_size}\,)`
  buffer on the direct sum of the faces' tensor spaces, :func:`~orpheus.numerics.trace.trace_space`).
  Changing representation is a change of basis between two *realisations of
  the same physical quantity* — the addition theorem :math:`M`/:math:`R`
  between per-ordinate and moment angular space, the angular integral
  between Angular and Scalar. This axis is the storage-family ABC layer of
  :mod:`orpheus.transport.fields._bases`
  (:class:`~orpheus.transport.fields._bases.AngularField` /
  :class:`~orpheus.transport.fields._bases.MomentField` /
  :class:`~orpheus.transport.fields._bases.ScalarField` /
  :class:`~orpheus.transport.fields._bases.AngularBoundaryField`).

* **Role** :math:`\in \{\text{Flux},\ \text{Source},\
  \text{Residual}\}` sets the **arithmetic interface** — the field
  algebra of :ref:`cone-typed-field-algebra`. All three are *vectors*:
  ``flux + flux``, ``source + source`` and ``residual + residual`` are
  each closed (:eq:`flux-vector-algebra`), and a flux difference is the
  flux type carrying a signed value. What the role decides is **which
  additions mean something**: the class identity *is* the units identity
  (one ``UNITS`` constant per leaf), so the runtime gate
  :meth:`Field._check_partner
  <orpheus.numerics.field.Field._check_partner>` refuses every
  cross-role pair; and the Source role additionally owns a
  *cross-representation* ``__add__`` (the isotropic→per-ordinate
  containment injection). This axis is the role-**leaf** layer — the
  concrete classes themselves, since only
  :class:`~orpheus.transport.fields._coefficient_role.CoefficientRole`
  still carries a role mixin.

  ⛔ Until 2026-08-19 this bullet read *"Flux is an affine* **point**
  *(*``flux − flux → Displacement``*, and* ``flux + flux`` *is a*
  :class:`TypeError`*)"* over a four-role set. The affine ontology was
  overturned at campaign-1 CS3 — see
  :ref:`cone-the-overturned-affine-design`.

The two axes are genuinely orthogonal: a representation change preserves
role (the addition theorem maps a flux to a flux and a source to a source
— it never turns a flux into a source), and a role change preserves
representation (scattering a moment flux to a moment source stays in
moment space). That orthogonality is exactly the structure of a **double
category**, and naming it that way is not decoration — it tells you which
generic each morphism is, and it identifies a coherence theorem the code
already pins to 0 ULP.

.. list-table:: The carrier grid as a double category
   :header-rows: 1
   :widths: 24 30 46

   * - Categorical part
     - In the carrier grid
     - Consequence for the code
   * - **Objects** (0-cells)
     - The grid cells :math:`(\text{Representation}, \text{Role})` — the
       :math:`\approx 4 \times 4` leaf types
       (:class:`~orpheus.transport.fields.angular_flux.AngularFlux`,
       :class:`~orpheus.transport.fields.harmonic_moment_source_sink.HarmonicMomentSourceSink`,
       …), each a 2-line MI binding ``Leaf(RoleMixin, RepBase)``.
     - There is **no cell-by-cell duplication** — each leaf is the
       intersection of one role mixin and one representation base. The
       grid is already its own normal form (see
       :ref:`carrier-grid-flat-leaf-normal-form`).
   * - **Horizontal 1-morphisms**
     - **Representation-changes** — the frame faces :math:`M` (analysis)
       and :math:`R` (reconstruction), built from the
       :math:`(\text{basis}, \text{measure})` pair that *is* the Frame
       (:ref:`scattering-carrier-grid`). A horizontal arrow fixes the
       Role coordinate.
     - A base change that **fixes the fiber** ⟹ :math:`M`/:math:`R` are
       **role-generic**: the *same* analysis face projects a flux to a
       flux and a source to a source. This is why the frame verbs are
       role-polymorphic, and why the role-changing edge is deliberately
       **not** a frame verb.
   * - **Vertical 1-morphisms**
     - **Role-changes** — the cross sections :math:`C = \sigma_t`
       (collision), :math:`\Lambda = \Sigma_{s,\ell}` (the per-:math:`\ell`
       group transfer), :math:`F = \chi \otimes \nu\Sigma_f` (fission). A
       vertical arrow fixes the Representation coordinate.
     - A fiber morphism **identical over every base** ⟹ the cross sections
       are **representation-generic**: the role change *is* the
       cross-section physics (flux → emitted source), and it carries the
       same meaning whether applied in angular, moment, or scalar
       representation. "Scattering turns flux into source" is a vertical
       arrow.
   * - **The 2-cell**
     - **Scattering** :math:`S_{\rm aniso} = \tfrac{1}{W}\,(R \circ
       \Lambda \circ M)` — the vertical 1-morphism :math:`\Lambda`
       **conjugated by the horizontal adjoint pair** :math:`M`/:math:`R`.
       Realised as :func:`conjugate(frame, Λ) <orpheus.numerics.frame_faces.conjugate>`
       :math:`=` the word ``R @ Λ @ M`` (factors ``(R, Λ, M)``).
     - The 2-cell fills the square: it is the canonical conjugation of a
       vertical morphism by the horizontal frame. The role change stays
       **localized at** :math:`\Lambda` (:math:`M`/:math:`R` preserve
       role), so :math:`S` is honestly an operator from the
       :math:`(\text{Angular}, \text{Flux})` cell to the
       :math:`(\text{Angular}, \text{Source})` cell.

.. (vv-status rationale) The double-category reading of the carrier grid:
   a structural / categorical identity naming which morphism class each
   operator belongs to (horizontal = representation-change, vertical =
   role-change, scattering = the 2-cell). Not a solver claim; the
   verifiable content is the 0-ULP interchange-coherence identity
   (``tests/gates/sn/operators/test_frame_conjugate_carve.py`` ::
   ``TestFrameConjugateEqualsRLambdaM`` +
   ``test_kernel_property_is_frame_conjugate_of_lambda``) plus the
   role/class-identity algebra of the leaves (the foundation tests cited
   at :eq:`scattering-carrier-grid`).
.. vv-status: carrier-grid-cell documented

The interchange law is a theorem the code already pins
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A double category's **interchange law** states that the 2-cell may be
read either way round the square and the two readings agree. For the
scattering 2-cell this is the statement that the *single composed*
operator :math:`R \circ \Lambda \circ M` and the *step-by-step* typed
evaluation (project with :math:`M`, scatter with :math:`\Lambda`,
reconstruct with :math:`R`) compute the **same** per-ordinate source —
not approximately, but to the last bit. That is exactly what
``tests/gates/sn/operators/test_scattering_kernel_crosscheck.py`` and
``tests/gates/sn/operators/test_frame_conjugate_carve.py`` assert with
``np.array_equal`` (0 ULP, **not** ``allclose``):

.. math::
   :label: carrier-grid-interchange-witness

   \underbrace{\big(\texttt{conjugate}(\texttt{frame}, \Lambda)\big).\texttt{apply}(\psi)}_{\text{single composed 2-cell}}
   \;\;\equiv\;\;
   \underbrace{R\big(\Lambda\,(M\,\psi)\big)}_{\text{step-by-step horizontal·vertical·horizontal}}
   \qquad(0\ \text{ULP}).

.. (vv-status rationale) The interchange-coherence identity: the composed
   2-cell equals the step-by-step horizontal/vertical/horizontal reading
   bit-for-bit. The verifiable content is the 0-ULP ``np.array_equal``
   crosscheck (``test_scattering_kernel_crosscheck.py``, the definitional
   identity of :attr:`ScatteringOperator.kernel`, and
   ``test_frame_conjugate_carve.py`` ::
   ``test_conjugate_equals_manual_R_A_M_nesting``). Not a solver claim —
   a structural equivalence between two evaluations of one operator.
.. vv-status: carrier-grid-interchange-witness documented

The bit-identity is the point. The two sides of
:eq:`carrier-grid-interchange-witness` share the *same* :math:`\Lambda`
kernel and the *same* frame :math:`R` face, so their agreement is a
**coherence theorem of the double category** — it holds by construction,
not by numerical coincidence — and the 0-ULP gate is its
**interchange-law coherence witness**. This is why the crosscheck is a
``np.array_equal`` *definitional* identity rather than an ``allclose``
*regression* tolerance: a tolerance would admit two genuinely different
reduction trees agreeing only to round-off, which would mean the square
does not actually commute. The 0 ULP says it commutes exactly — the mark
of a real 2-cell.

.. note::

   **An equivalent reading: a category fibered over Representation.** The
   same structure can be stated as a *fibered category* (a Grothendieck
   fibration) :math:`p : E \to B` with base :math:`B =` Representation and
   the **Role as the fiber coordinate** (:ref:`cone-typed-field-algebra`;
   until 2026-08-19 this read "carrying a **torsor on the Flux fiber**",
   which the CS3 overturn retired — the fiber is a vector space). In this
   reading a
   role-change (:math:`\Lambda`, :math:`C`, :math:`F`) is a *cartesian
   morphism within a fiber* (fixed representation), and a
   representation-change (:math:`M`, :math:`R`) is a *base change* lifting
   to the total space. :math:`M` is role-generic **because a base change
   fixes the fiber coordinate and lifts uniformly**; :math:`\Lambda` is
   representation-generic **because the fiber morphism is the same over
   every base point**. The double-category and fibration pictures describe
   the same code; the double category makes the 2-cell (scattering)
   explicit, the fibration makes the role-preservation a *theorem* (base
   change fixes the fiber) rather than a per-operator assertion.


.. _carrier-grid-domain-codomain-identity:

The key identity — a grid cell IS an operator's ``(Domain, Codomain)``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The grid has two coordinates on the *carrier*; an operator has two
coordinates too — its **domain** and its **codomain**. These are the same
two coordinates. An operator is an arrow from one grid cell to another,
and naming its endpoints names the morphism completely:

.. math::
   :label: carrier-grid-operator-typing

   \texttt{LinearOperator[Domain, Codomain]}
   \;\;\text{IS the typed traversal of the grid:}\quad
   \begin{aligned}
     M &: \texttt{LinearOperator[AngularFlux,\ HarmonicMomentFlux]}
        &&\text{(horizontal)}\\
     \Lambda &: \texttt{LinearOperator[HarmonicMomentFlux,\ HarmonicMomentSourceSink]}
        &&\text{(vertical)}\\
     S &: \texttt{LinearOperator[AngularFlux,\ AngularSourceSink]}
        &&\text{(the 2-cell)}.
   \end{aligned}

.. implements:: carrier-grid-operator-typing
   :by: orpheus.numerics.operator.LinearOperator

   **Implemented by** ``class LinearOperator(Protocol[Domain,
   Codomain])`` with ``apply(x: Domain) -> Codomain``: the typing rule
   written in code. The **operator** carries the two grid coordinates and
   the carrier does not — see :ref:`carrier-grid-flat-leaf-normal-form` for
   why a fully-typed ``Carrier[Representation, Role]`` is structurally
   impossible.

.. implements:: carrier-grid-operator-typing
   :by: py:data:orpheus.numerics.operator.Domain

   **Implemented by** the type variable that names the **domain**
   coordinate: ``Domain = TypeVar("Domain", bound=Vector)``, the operator's
   input cell.

.. implements:: carrier-grid-operator-typing
   :by: py:data:orpheus.numerics.operator.Codomain

   **Implemented by** the type variable that names the **codomain**
   coordinate: ``Codomain = TypeVar("Codomain", bound=Vector,
   default=Domain)``. The PEP-696 default is what keeps
   ``LinearOperator[V] ≡ LinearOperator[V, V]`` for the endomorphic
   majority, so making the grid's second coordinate explicit costs the
   endomorphic leaves nothing.

   ⚠ Both type variables are ``py:data`` nodes in the knowledge graph, not
   classes — hence the explicit ``py:data:`` node-id prefix on the two
   ``:by:`` targets above. A bare dotted name is resolved only against the
   function / method / class prefixes and would silently fail to bind.

.. (vv-status rationale) The operator-typing identity: an operator's two
   type parameters ARE the two grid cells it maps between. A
   representational/structural statement about where the parametrization
   lives (on the operator, not the carrier). The verifiable content is the
   static ``assert_type`` pins on the heteromorphic ``apply``
   (``tests/gates/sn/operators/test_operators_apply_typed.py``) and the
   composition-guard tests; not a solver claim.
.. vv-status: carrier-grid-operator-typing documented

The two-parameter operator type
:class:`~orpheus.numerics.operator.LinearOperator` (``Protocol[Domain,
Codomain]``, :ref:`heteromorphic-apply-typing`) is therefore the **right
and complete machinery for traversing the grid**. Its ``apply`` maps an
input carrier :data:`~orpheus.numerics.operator.Domain` to a
(possibly distinct) output carrier
:data:`~orpheus.numerics.operator.Codomain` — exactly an arrow
:math:`(\text{Rep}_{\rm in}, \text{Role}_{\rm in}) \to (\text{Rep}_{\rm
out}, \text{Role}_{\rm out})`. The endomorphic majority (collision
:math:`C`, identity, the ``np.ndarray`` serialization boundary) is the
special case :math:`\textsf{Codomain} = \textsf{Domain}`, recovered for
free by the PEP-696 default ``Codomain = TypeVar("Codomain",
default=Domain)`` so that ``LinearOperator[V]`` :math:`\equiv`
``LinearOperator[V, V]`` and the endomorphic call sites need no change.

The names are spelled in full — :data:`~orpheus.numerics.operator.Domain`
and :data:`~orpheus.numerics.operator.Codomain`, not abbreviations —
because ``Domain`` already reads as "the input" and ``Codomain`` as "the
output"; the morphism vocabulary is the domain vocabulary here.

.. important::

   **The parametrization belongs on the operator, NOT on the carrier.**
   This is the load-bearing architectural decision the grid forces. One
   could imagine pushing the :math:`(\text{Representation}, \text{Role})`
   pair *onto the carrier* as type parameters —
   ``Carrier[Representation, Role]`` — and writing operators generic in
   both axes. That design is **structurally impossible in Python** and
   would break a runtime safety gate even where it type-checks; the next
   subsection is the full argument. The realised design puts the two
   coordinates where they are expressible and where they belong: on the
   **operator's** ``[Domain, Codomain]``, with the carriers as the flat
   intersection leaves the grid cells already are.


The HarmonicFrame typed seam — and why it lives in transport, not numerics
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The casting between the generic ``np.ndarray`` frame faces and the typed
:class:`Field` carriers is the load-bearing design decision of P4, and it
is forced to live **one layer up from the frame itself**. The argument is
a layering constraint, not a preference:

* The generic angular spherical-harmonic frame is the numerics
  :class:`~orpheus.numerics.frame.GalerkinFrame` built by
  :func:`~orpheus.numerics.frame_faces.angular_frame` — its
  :meth:`~orpheus.numerics.frame_faces.FrameAnalysis.of` /
  :meth:`~orpheus.numerics.frame_faces.FrameReconstruction.of` faces are
  **carrier-agnostic** ``np.ndarray → np.ndarray`` maps. This is by
  design: the same generic faces are shared with the P3
  indicator-homogenisation frame, and keeping them ndarray-valued is what
  makes that sharing 0-ULP-safe.
* The two carriers the angular frame maps between
  (:class:`AngularFlux` ↔ :class:`HarmonicMomentFlux`, and their
  source/sink siblings) share their *deepest* primitive,
  :class:`~orpheus.numerics.field.Field`, in **numerics**.
* But the part that makes them **castable** — the concrete leaf CLASSES
  themselves, plus the moment family's keyed
  :meth:`~orpheus.transport.fields.harmonic_moment_flux.HarmonicMomentFlux.from_problem_and_L`
  factory, which is what builds the typed carrier from a raw array —
  lives in the transport
  :class:`~orpheus.transport.fields._bases.BulkField` hierarchy,
  **above** numerics. (Until CS4b S5 that clause also named a ``mesh``
  binding and a ``from_mesh`` sugar factory on the base; both retired —
  a leaf now carries ``values`` and a numerics
  :class:`~orpheus.numerics.space.FunctionSpace` and nothing else. The
  layer argument is unaffected, because it is the leaf *classes* that
  are transport-level, not the key their factories take.)
  And :func:`angular_frame <orpheus.numerics.frame_faces.angular_frame>`
  is in numerics, which *cannot* import the transport carriers without
  inverting the layer order.

So a generic numerics face **cannot** return a typed
:class:`HarmonicMomentFlux`: the cast needs the transport-layer factories,
and numerics is below transport. The clean home for the casting is
therefore the transport layer, in
:class:`~orpheus.transport.frames.harmonic_frame.HarmonicFrame`:

.. (vv-status rationale) The Liskov typing identity HarmonicFrame IS-A
   GalerkinFrame (the angular SH projection is the canonical
   pure-Galerkin frame). Structural / representational identity; the
   from_galerkin faces are bit-identical to the generic numerics frame's.
.. vv-status: harmonic-frame-is-galerkin documented

.. math::
   :label: harmonic-frame-is-galerkin

   \texttt{HarmonicFrame} \;\text{IS-A}\; \texttt{GalerkinFrame}
   \qquad(\text{Liskov — the angular SH projection is the canonical
   pure-Galerkin frame}),

constructed from the generic frame's basis + measure via
:meth:`~orpheus.transport.frames.harmonic_frame.HarmonicFrame.from_galerkin`
(``cls(frame.basis, frame.measure)`` — **zero** rebuild of the basis /
measure / projection table, so the inherited ndarray faces and the §5.6
:attr:`kernel <orpheus.transport.operators.scattering.ScatteringOperator.kernel>` stay
bit-identical), adding **only** the MINT verbs
:meth:`~orpheus.transport.frames.harmonic_frame.HarmonicFrame.flux_analysis_on`
(:math:`M`, minted) and
:meth:`~orpheus.transport.frames.harmonic_frame.HarmonicFrame.source_reconstruction_on`
(:math:`R`, minted) — since F-1 the carrier typing lives on the minted
FACES, not on frame verbs. The generic numerics faces are untouched. This is the
"shared primitive is :class:`Field` in numerics, but castability is
:class:`BulkField` in transport, so the typed seam lives in transport"
layering — the same reason a typed wrapper, not the generic frame, owns
the carrier verbs.

.. implements:: harmonic-frame-is-galerkin
   :by: orpheus.transport.frames.harmonic_frame.HarmonicFrame

   **Implemented by** ``class HarmonicFrame(GalerkinFrame)`` — the
   subtyping relation *is* the Liskov claim; there is nothing else to
   write.

.. implements:: harmonic-frame-is-galerkin
   :by: orpheus.transport.frames.harmonic_frame.HarmonicFrame.from_galerkin

   **Implemented by** the operative content — ``return cls(basis,
   frame.measure)``, after an upgrade-boundary guard that rejects a trial
   basis carrying **no truncation order** *there* rather than later, when
   a mint first reads :math:`L`. The claim is worth stating only
   because the construction rebuilds **nothing**: basis, measure and
   projection table are carried over, so the inherited ndarray faces and the
   §5.6 kernel stay bit-identical and the IS-A is substitutability in fact,
   not merely in the type checker.

   ⚠ **This clause named ONE CLASS until 2026-09-02** — it read *"rejects
   a non-*\ ``SphericalHarmonicBasis``\ * trial basis … the SH-only
   truncation order* :math:`L`\ *"*, which was an accurate description of
   the guard and a false description of the concept. #429 tracker 2.5
   replaced both ``isinstance`` doors with a demand for the
   :class:`~orpheus.numerics.basis.base.TruncatedBasis` **surface**
   (``L`` + ``space``): :math:`L` is not SH-only — it is the harmonic
   *family's* truncation order, shared by the σ-even restriction a folded
   rule binds and by the Legendre basis on :math:`S^2/O(2)_a` that
   tracker 3.4 bound on a 1-D one the same day. The same step made every operator
   end and every moment-field head READ the coefficient space off the
   FRAME instead of re-minting it from the integer, so the family the
   quadrature chooses propagates by construction. ⚠ Which of the frame's
   two coefficient spellings they read moved on 2026-09-08 (CS4c step 6
   item 6.2c-ii, ruling R-6.2c-1): tracker 2.5 bound the basis's continuum
   head (``basis.space`` then, ``FunctionSpace.of_basis(basis)`` from
   S7, ``TensorSpace.of_basis(basis, variance)`` since the tensor space of factors), and the tree now binds the frame's Parseval-dressed
   ``basis_space`` — ONE moment space, whose norm is the field's energy.
   See :ref:`frame-moment-space-single-home` for the eight-homes census
   and the ``basis.space``-vs-``basis_space`` fork with its measurements,
   :ref:`frame-the-one-moment-space` for the ruling that closed it, and
   the gates.

.. note::

   The role-changing edge :math:`\Lambda` is deliberately **not** a frame
   verb. A frame's faces are role-*preserving* changes of representation
   (flux↔flux, source↔source); the flux→source role change is *physics*
   (scattering emits a source), so it lives on the scattering operator
   (:meth:`LegendreMomentTransfer.apply <orpheus.transport.operators.transfer.LegendreMomentTransfer.apply>`),
   where the cross sections are. Putting :math:`\Lambda` on the frame would
   conflate "change of basis" with "change of physical kind".

Explicit typed path vs the fused composed kernel — one per END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The algebra deliberately keeps **two** realisations of the same
:math:`R\Lambda M` math, each chosen for what its consumer needs to see.
Since CS4c step 5 they are not two arms of one operator — they are the
interior bodies of the **two bindings**, selected at construction from
which end of the retained analysis face the domain's interior is
(:ref:`cs4c-ends-select-the-body`):

* The **angular-end** binding (every 1-D, curvilinear, Krylov and
  un-windowed iterate; :ref:`sn-angular-windowing-factoring`, the body
  ``TransferOperator._redistribute_ordinates`` — a public
  ``build_aniso_source`` wrapper stood in front of it until #448)
  consumes the §5.6 :attr:`kernel <orpheus.transport.operators.transfer.TransferOperator.kernel>`
  ``= conjugate(frame, Λ)`` — the **single composed** ``np.ndarray``
  operator. This is the 0-ULP canary: one composition, one reduction
  tree. The role change is *implicit* inside the ndarray chain; that is
  correct here, because the consumer is a tight numerical loop that never
  names the intermediate moment source.
* The **moment-end** binding (the 2-D Cartesian windowed SI driver's
  gain, built by ``S.on_moment_domain()``) takes the **explicit typed**
  edges: :math:`\Lambda` scatters the flux moments to a typed
  :class:`HarmonicMomentSourceSink` (the role-changing edge made visible
  in the signature), then the MINTED source-reconstruction face
  (:class:`~orpheus.transport.frames.harmonic_frame.HarmonicReconstructionOperator`,
  bound to the posed interior) synthesises the per-ordinate
  :class:`AngularSourceSink`, then the producer-side :math:`1/W`. Here
  :math:`M` is *already done*, so conjugating would double-project.

Both routes go through the *same* :math:`\Lambda` kernel and the *same*
frame :math:`R` face, so they agree numerically. The choice is one of
**legibility at the call site**, not of math (ruling **R-5** keeps both):
the windowed consumer holds the moments as a typed iterate and the
explicit edges make the flux→source→angular role flow read off the
signatures; the angular consumer holds a raw ndarray and the fused
operator keeps the reduction tree single and the 0-ULP canary meaningful.

⛔ **The crosscheck's second side moved UP a tier, and the private oracle
is gone.** Until CS4c step 5 the comparison was against
``ScatteringOperator._aniso_source_from_moment_values``, a private
``reconstruct_after(frame, Λ)`` chain reached by handing a moment iterate
to the ANGULAR-bound operator (`[M]` 143 such feeds per windowed solve).
That helper is **retired**: the moment operand now rides an operator
bound on the moment end, so the two sides of the crosscheck are the two
BOUND operators' own public actions rather than a private helper against
a private chain. The claim did not weaken — the second side is now the
production route instead of a fragment of it. The gate is
``tests/gates/sn/operators/test_scattering_kernel_crosscheck.py``; it records
its own 200-seed ``array_equal`` sweep, and an independent reproduction
on a 1-D GL8 :math:`P_1` slab (2 groups, 20 cells, seeds 0…199) reads
**200 / 200, max |Δ| = 0.0**.


.. _carrier-grid-census:

The full (Representation × Role) census — and its two principled holes
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The scattering square uses four cells of the grid; the whole grid is the
:math:`4 \times 4` product of the four representations against the four
roles. Most cells are realised as a concrete leaf; two are *deliberately*
empty, for reasons that are themselves part of the architecture (an empty
cell that is principled tells a future session "do not mint this", which is
as load-bearing as a populated one). The census below is the live state of
:mod:`orpheus.transport.fields` (the flux and the source/sink leaves; a
separate ``transport/source_sinks/`` package was folded into it at the layer
DAG round 3) and :mod:`orpheus.transport.residuals` (a further package,
``transport/displacements/``, retired at campaign-1 CS3 —
:ref:`cone-role-grid`).

.. list-table:: The (Representation × Role) carrier grid — leaf census
   :header-rows: 1
   :stub-columns: 1
   :widths: 22 26 26 26

   * -
     - **Flux**
     - **Source**
     - **Residual**
   * - **Angular**
     - :class:`~orpheus.transport.fields.angular_flux.AngularFlux`
     - :class:`~orpheus.transport.fields.angular_source_sink.AngularSourceSink`
     - :class:`~orpheus.transport.residuals.angular_residual.AngularResidual`
   * - **Moment**
     - :class:`~orpheus.transport.fields.harmonic_moment_flux.HarmonicMomentFlux`
     - :class:`~orpheus.transport.fields.harmonic_moment_source_sink.HarmonicMomentSourceSink`
     - — *(principled hole, below)*
   * - **Scalar**
     - :class:`~orpheus.transport.fields.scalar_flux.ScalarFlux`
     - :class:`~orpheus.transport.fields.scalar_source_sink.ScalarSourceSink`
     - :class:`~orpheus.transport.residuals.scalar_residual.ScalarResidual`
   * - **Trace**
     - :class:`~orpheus.transport.fields.angular_boundary_flux.AngularBoundaryFlux`
     - :class:`~orpheus.transport.fields.angular_boundary_source_sink.AngularBoundarySourceSink`
     - :class:`~orpheus.transport.residuals.angular_boundary_residual.AngularBoundaryResidual`

⭐ **The flux → source/sink edge of each row is now DECLARED, once, on the
row's source/sink leaf** — the bijection the operator tier reads instead of
parsing carriers (:ref:`role-partner-declaration`, CS4c step 5). `[M]` 7
such pairs ship; the residual column is deliberately outside the
partnership, for the same reason its ``(Moment, Residual)`` cell is empty.

Reading the columns confirms the two-axis structure of
:ref:`cone-typed-field-algebra`: every column is a *plain vector role*
whose arithmetic is the inherited
:class:`~orpheus.numerics.field.Field` algebra, and what separates the
columns is **class identity**, which the runtime gate reads as units
identity. The Trace (boundary) row mirrors the bulk rows exactly — the
parallel the boundary role grid completes at
:ref:`bc-extraction-operator-output-typing`.

⛔ **A fourth column, Displacement, stood here from 2026-06-08 to
2026-08-19** — ``AngularDisplacement`` / ``MomentDisplacement`` /
``ScalarDisplacement`` / ``AngularBoundaryDisplacement``, the affine
increment leaves. It retired whole with the cone overturn: a flux
difference is the flux type carrying a signed value, so the column had
nothing left to hold (:ref:`cone-role-grid`).

The role axis carries no behaviour, and that is the type-vs-property rule
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

`[M]` **no flux leaf defines** ``__add__`` **or** ``__sub__``:
:class:`~orpheus.transport.fields.angular_flux.AngularFlux`'s MRO is
``AngularField → BulkField → Field → ABC``, with the algebra inherited
whole. No leaf on the grid overrides ``__add__`` or ``__sub__`` either: the
isotropic source enters the per-ordinate one through the angular section
(:meth:`~orpheus.transport.fields.angular_source_sink.AngularSourceSink.from_isotropic`)
and the sum of a
:class:`~orpheus.transport.fields.scalar_source_sink.ScalarSourceSink` with an
:class:`~orpheus.transport.fields.angular_source_sink.AngularSourceSink` is
refused by ``Field._check_partner`` (Issue #288 is closed by that
retirement).

This is the project's type-vs-property rule (CLAUDE.md Cardinal Rule 2;
the ``coding-elegance`` "build the primitive" pattern) working: mint a
distinct **role object** only where a **non-identity morphism** lives on
that role. Under the cone ontology no role has one, so **no role carries
a mixin** — the roles are distinguished by being different *classes*,
which is exactly what the runtime units gate reads. A residual is born
only from a :meth:`~orpheus.numerics.field.Field._from_balance`, a source
from an operator ``apply``, a flux from a solve; class identity gates
every cross-role addition even where the units coincide. Giving any of
them a marker mixin "for symmetry" would be **ceremony** — a class with
no behaviour, the theatrics the rule forbids.

⛔ **Until 2026-08-19 this subsection argued the opposite asymmetry** —
*"Flux and Displacement are* **mixins** *(they add behaviour — the torsor
algebra, the contraction diagnostics), while Source and Residual carry*
**no mixin**\ *"*, with "**Flux** earns a class because ``flux + flux``
must *raise*". The CS3 overturn deleted both mixins, so the axis that
"changes the arithmetic interface" is now the *Source* axis. The
**conclusion** is unchanged and is re-derived above; only its worked
example moved. Note the type-vs-property rule is *vindicated* by the
overturn: the affine mixin was behaviour minted for a morphism that
turned out not to exist.

The two principled holes
^^^^^^^^^^^^^^^^^^^^^^^^^

Two cells are deliberately empty, and both absences are designed.

* **(Moment, Residual) —** :class:`!HarmonicMomentResidual` **is absent.**
  A residual is born only from a balance equation
  (:meth:`~orpheus.numerics.field.Field._from_balance`), and **moment space
  is never the subject of a balance**. The transport balances are the
  bulk-angular :math:`(L + C - S - N_{2n} - F)\psi - q` and the boundary
  consistency
  :math:`\psi.\text{inflow} - B\,\psi.\text{outflow} - q.\text{inflow}`
  (:ref:`bc-extraction`); neither is posed in moment coordinates, so there
  is no ``from_balance`` consumer that would produce a moment residual.
  Minting :class:`!HarmonicMomentResidual` would create a leaf no producer
  fills — an illegal state by the "build the primitive only when it has a
  consumer" rule. The hole is the rule, not an oversight. (Until 2026-08-19
  this bullet contrasted the hole with a *populated*
  **(Moment, Displacement)** cell — ``MomentDisplacement`` existed because
  the angular-windowed SI iterate *does* hold its state as a moment flux
  and *does* difference it, :ref:`sn-angular-windowing`. Under the cone
  ontology that difference **is** a
  :class:`~orpheus.transport.fields.harmonic_moment_flux.HarmonicMomentFlux`,
  so the contrast is gone and the residual hole stands alone.)

* **The isotropic source enters the per-ordinate one through the angular
  section.** The production combine has ONE home,
  ``AngularLift._combine``, the shared lift base's producer-side method: it
  applies the angular section :math:`E` (divide by the mass, then scatter
  across the ordinates) to the isotropic source and adds the anisotropic part
  within one class. Every isotropically-lifted producer routes through it:
  :math:`S`'s :math:`P_0` half, the :math:`(n,2n)` gain's, and fission's
  whole action (:ref:`cs4c-ends-select-the-body`). The producer entry for an
  external isotropic source is
  :meth:`~orpheus.transport.fields.angular_source_sink.AngularSourceSink.from_isotropic`.
  The mixed sum ``ScalarSourceSink + AngularSourceSink`` is refused by
  ``Field._check_partner``: the units differ by :math:`1/\mathrm{sr}`.


.. _carrier-grid-flat-leaf-normal-form:

Why a fully-typed ``Carrier[Representation, Role]`` is impossible
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The grid *invites* an obvious design: make the carrier itself generic in
both axes — ``Carrier[Representation, Role]`` — and write operators that
are generic in both, so that the whole grid is one parametrized type and
the leaf zoo collapses. This is the design the architecture **explored and
rejected**, because it is structurally impossible in Python and would break
a runtime safety gate even in the fragments where it type-checks. Recording
*why* it cannot work is the point of this subsection: it stops a future
session from re-attempting the "obvious" collapse and discovering the wall
the hard way. The flat multiple-inheritance leaves are not a compromise
forced by a weak type system — they are the **unique principled normal
form**, and the genericity the grid expresses has a correct home (the
operator's ``[Domain, Codomain]``) that the carrier does not.

The argument is five obstructions, each fatal on its own.

.. list-table:: Why ``Carrier[Representation, Role]`` cannot be built
   :header-rows: 1
   :widths: 8 30 62

   * - #
     - Obstruction
     - Why it is fatal
   * - **(a)**
     - **Role changes the arithmetic interface ⟹ Role MUST be a class.**
     - A phantom type parameter (``Generic[Role]``) is **erased at
       runtime**, so it cannot specialize a dunder — and it cannot be read
       by a runtime gate either. The obstruction rests on units
       identity: role identity **is** units identity
       (one ``UNITS`` class constant per leaf), and
       :meth:`Field._check_partner
       <orpheus.numerics.field.Field._check_partner>` reads it as
       ``type(self) is type(other)`` — which under erasure would compare
       equal for *every* role. A *runtime* ``role`` field that ``__add__``
       branches on is the stringly-typed anti-pattern (an illegal state is
       representable — ``replace(f, role=Source)`` would relabel a flux as
       a source without changing its units), so that escape is closed too.

       ⛔ Until 2026-08-19 this cell argued from the affine gate — *"the
       Flux role must make* ``flux + flux`` **raise** *while the Source
       role must make* ``source + source`` **succeed**\ *"*. That gate was
       retired at campaign-1 CS3 (:ref:`cone-the-overturned-affine-design`)
       and the obstruction is re-derived above from units identity. The
       conclusion is unchanged.
   * - **(b)**
     - **Representation changes the array shape ⟹ Representation MUST be a
       class.**
     - The representation sets the ``values`` / ``space`` shape
       (:math:`(N, n_g, *\text{spatial})` vs
       :math:`(L{+}1, 2L{+}1, n_g, *\text{spatial})` vs the flat trace
       buffer) and the shape validation against it (since the S4-amendment
       the direct ``values.shape == space.shape`` guard in
       :class:`~orpheus.numerics.field.Field`; the pre-S4
       ``_phase_space_shape`` hook it replaced carried the same fact).
       A phantom ``Representation`` parameter, erased, carries none of that
       — the shape check has nothing to read. This refutes the role-outer
       phantom ``Flux[Rep]``, which obstruction (a) would have spared —
       Role is the outer class there — but the shape obstacle kills it
       instead.
   * - **(c)**
     - **The only both-classes form with role-arithmetic-once and
       rep-shape-once is the flat MI leaf — which already exists.**
     - (a) forces Role to be a class; (b) forces Representation to be a
       class. The form that has *both* as classes, with the role algebra
       written once (per role mixin) and the representation shape written
       once (per storage base), and no per-cell duplication, is the
       multiple-inheritance normal form the grid is **already** built
       from — ``AngularFlux(AngularField)`` where the role needs no
       behaviour, ``CrossSectionField(CoefficientRole, ScalarField)`` where
       it does. There is no novel encoding to discover; the normal form is
       the current code.
   * - **(d)**
     - **A parameterized carrier would break the runtime units gate via
       erasure.**
     - The field algebra enforces units/meaning at runtime with a
       **class-identity** check — ``type(self) is type(other)`` in
       :meth:`~orpheus.numerics.field.Field._check_partner` (whose space-content
       check carries the mesh binding). Under a generic ``Carrier[Rep, Role]`` the
       runtime class is the *erased* ``Carrier`` for **every** cell, so the
       identity check would read all cells as the same type and **admit**
       cross-representation, cross-role addition that is physically
       meaningless (adding a moment flux to an angular source). The generic
       carrier does not merely fail to *help* — it actively **disables** a
       working safety gate. The flat leaves keep one concrete class per
       cell, so the identity check stays sharp.
   * - **(e)**
     - **Both-axes-generic operators would need higher-kinded types, which
       Python lacks.**
     - Even granting a generic carrier, an operator generic in *both* axes
       — "for any Representation :math:`X` and any Role :math:`Y`,
       :math:`\Lambda` maps ``Carrier[X, Flux]`` to ``Carrier[X,
       Source]``" — quantifies over a *type constructor* applied to a
       parameter, i.e. a higher-kinded type. Python's type system has no
       higher-kinded type variables, so this signature is unspellable.

**Conclusion.** The flat multiple-inheritance leaves are the **unique,
principled normal form** — not a workaround the language imposes, but the
one design that (i) keeps a role's own dunder (the Source role's
containment injection) expressible, (ii) keeps the per-representation
shape check expressible, (iii) keeps the runtime units gate sharp, and
(iv) avoids per-cell duplication. The
genericity the grid genuinely has — "an operator maps one cell to another"
— lives where Python *can* express it and where it belongs: on the
**operator's** :math:`[\textsf{Domain}, \textsf{Codomain}]`
(:eq:`carrier-grid-operator-typing`), as the typed traversal of the grid.
The carrier stays a flat leaf; the operator carries the two coordinates.

.. note::

   **This is a closed exploration, recorded so it is not re-opened.** The
   four candidate carrier encodings — a phantom ``Field[Representation,
   Role]``, a role-outer ``Flux[Representation]``, a representation-outer
   ``Angular[Role]``, and the current flat MI leaves — were weighed against
   the obstructions above. Only the flat MI leaves survive: the
   phantom-``Role`` forms die on (a), the role-outer form dies on (b), and
   any parameterized carrier dies on (d). The full structural verdict (the
   double-category / fibration / torsor frame attack that produced this
   conclusion) is recorded in
   ``.claude/agent-memory/cross-domain-attacker/rep_role_grid_double_category_frames.md``.
   A future session reaching for ``Carrier[Rep, Role]`` should read this
   subsection first.


Deferred relocation
-------------------

The fission and scattering operators are reframed *in place* in ``sn/``;
their carrier-agnostic, cross-section-only **cores** (the rank-1
production core, the :math:`\Lambda` group-transfer, the iso / :math:`(n,2n)`
fast paths) are the natural residents of the shared ``transport/`` layer
(L2), with only the quadrature-coupled per-ordinate angular adapters
staying in ``sn/`` (L3). That relocation — together with the CP / MoC
carrier unification that would let those solvers *consume* the shared
cores instead of reimplementing C / F / S inline on bare scalar arrays —
is tracked on #261. ✅ **The dispatch-spelling half of #261 was settled on
2026-09-04** (CS4c step 5): the relocation it waited on landed, and the
answer was neither Pattern M nor an ``@overload`` + ``match`` router — the
per-call parse is gone entirely, because the operand's kind is implied by
the ends the operator was constructed with
(:ref:`cs4c-ends-select-the-body`; the retired shape and why the two
obvious spellings failed are at :ref:`pattern-m-history`). What #261 still
tracks is the *relocation* itself and the CP / MoC carrier unification.

.. note::

   **Source map.** Category Protocol:
   :class:`orpheus.transport.operators.integral_kernel_operator.IntegralKernelOperator`
   (L2). Named kernels:
   :attr:`orpheus.transport.operators.isotropic_transfer.IsotropicFission.kernel`
   +
   :attr:`orpheus.transport.operators.isotropic_transfer.IsotropicFission.production_rate`
   (the arithmetic home since CS4c step 4; the angular binding's
   :attr:`FissionOperator.kernel
   <orpheus.transport.operators.fission.FissionOperator.kernel>` /
   :attr:`~orpheus.transport.operators.fission.FissionOperator.production_rate`
   delegate to it, and are what the Protocol gate reaches);
   :attr:`orpheus.transport.operators.scattering.ScatteringOperator.kernel`.
   Category-refinement gate:
   ``tests/gates/transport/test_integral_kernel_category.py``. Fission
   cross-check: ``tests/gates/sn/operators/test_fission_kernel_crosscheck.py``
   (hand-derived correctness reference + the
   :math:`\chi \cdot \mathrm{production\_rate} \equiv F.\mathrm{apply}`
   0-ULP de-risk). Scattering cross-check:
   ``tests/gates/sn/operators/test_scattering_kernel_crosscheck.py`` (the
   :math:`S.\mathrm{kernel}.\mathrm{apply} \equiv R\circ\Lambda\circ M`
   0-ULP equivalence). Deferred follow-up: #260 (whether a separable sum
   of tensor products earns its own type).


.. _tensorial-framing:

Tensor product algebra
======================

Streaming, scattering, and any operator on a multi-axis flux
factor naturally as a **tensor product** of per-axis operators:

* **Streaming** (Grand Report v3 §15.1, line 2044):

  .. math::
     :label: streaming-as-tensor-product-sum

     L \;=\; D_x \otimes \Omega_x \otimes I_g
            + D_y \otimes \Omega_y \otimes I_g.


  .. no-implementation:: streaming-as-tensor-product-sum
     :kind: canonical-form

     **Nothing implements this** — the factorization is exhibited to show the
     structure, and no production path takes it. :math:`[M]` 2026-08-18:
     the named type it would have used (``SumOfTensorProductsOperator``,
     retired at package S2 on 2026-10-20) had **zero** consumers outside
     its own definition module and the package re-export, so nothing in
     ``orpheus/`` ever assembled
     :math:`L = D_x \otimes \Omega_x \otimes I_g + D_y \otimes \Omega_y
     \otimes I_g`. Production streams by marching
     (:eq:`loss-rep-scanmarch-solve-affine`). ⚠ Contrast the sibling
     :eq:`scattering-as-tensor-product-sum`, which IS declared: that one is a
     statement about **moment** space, where :math:`\Lambda` genuinely is a
     sum of tensor products.

* **Pℓ moment scattering** (§15.2) — on **moment space**:

  .. math::
     :label: scattering-as-tensor-product-sum

     \Lambda \;=\; \sum_{\ell} P_\ell \otimes \Sigma_{s,\ell},

  where :math:`P_\ell` selects the :math:`\ell`-block on the
  harmonic-coefficient axis and :math:`\Sigma_{s,\ell}` is the
  per-:math:`\ell` group-to-group transfer matrix.

  ⭐ **Since #426 step 2 (2026-09-04) this** :math:`\Lambda` **is the
  TRANSFER FAMILY's, not scattering's**, and the generalisation is one
  scalar: the class carries the channel's **yield** :math:`y_c`, so the
  shipped form is

  .. math::

     \Lambda_c \;=\; y_c \sum_{\ell} P_\ell \otimes \Sigma_{c,\ell} ,
     \qquad y_S = 1, \quad y_{2n} = 2 ,

  and the :math:`(n,2n)` gain is the SAME
  :math:`\tfrac1W R\,\Lambda_c\,M` conjugation as :math:`S`
  (:eq:`sn-n2n-transfer-binding`).  The tensor-product structure is
  untouched — a scalar multiple of a sum of tensor products is a sum of
  tensor products — which is why the label, the equation and both
  declarations below survived the collapse unchanged.  The label keeps
  its ``scattering-`` prefix because it is a citation target with
  citers; the object it names is wider than the name.

  .. implements:: scattering-as-tensor-product-sum
     :by: orpheus.transport.operators.transfer.LegendreMomentTransfer

     **Implemented by** the class — whose own docstring cites this label
     for itself. It is block-diagonal on the harmonic-coefficient axis by
     construction, and that is the structural content of the
     :math:`P_\ell\,\otimes` factorisation: it is why
     :math:`\Lambda`, unlike the full :math:`S`, genuinely *is* a sum of
     tensor products.

  .. implements:: scattering-as-tensor-product-sum
     :by: orpheus.transport.operators.transfer.LegendreMomentTransfer.apply

     **Implemented by** the action — per-:math:`\ell` block, per-group
     transfer, :math:`(\Lambda\phi)_\ell^m\big|_g = \sum_{g'}
     \Sigma_{s,\ell}(g'\!\to\!g)\,\phi_\ell^m\big|_{g'}`, dispatched
     per-material through the cell axis. Production's default
     ``skip_l0=True`` omits the :math:`\ell = 0` block, which the separate
     :math:`P_0` in-transfer fast path carries — the energy binding
     :attr:`~orpheus.transport.operators.transfer.TransferOperator.isotropic_energy`
     over
     :meth:`~orpheus.transport.material_field.TransferMaterialField.add_p0_source`
     (a ``TransferOperator.add_iso_source`` delegator fronted it until
     #448); ``skip_l0=False`` restores the full sum for the
     :math:`R\Lambda M\psi` composition.

  .. warning:: **The left side is** :math:`\Lambda`, **not** :math:`S`.

     This equation is a statement about **moment space**, and as such it
     *is* realized. The full per-ordinate scattering operator
     :math:`S = \tfrac{1}{W}(R\circ\Lambda\circ M)` has **no** such form:
     a sum of tensor products would need :math:`R` and :math:`M` to be
     tensor-product factors on
     independent axes, and they are rank-changing einsums that *mix* the
     ordinate and harmonic-coefficient axes. That lift was considered and
     rejected — see the note in :ref:`integral-kernel-category` and #260.
     ⛔ Until 2026-08-17 this equation wrote :math:`S`, which put it in
     direct contradiction with that rejection ~900 lines further up the
     same page. :math:`[M]` it was the only site that did: every other
     page in the corpus that names this :math:`\ell`-sum already called
     it :math:`\Lambda` — :doc:`/theory/foundations/frame` (which cites
     this very label while writing :math:`\Lambda`),
     :doc:`/theory/methods/sn/slab_multigroup` and
     :doc:`/theory/methods/sn/cartesian_multid` — as does
     :class:`~orpheus.transport.operators.transfer.LegendreMomentTransfer`'s
     own docstring.

.. vv-status: streaming-as-tensor-product-sum documented
.. vv-status: scattering-as-tensor-product-sum documented

These canonical forms motivate the
:class:`~orpheus.numerics.operator.TensorProductOperator` type, and a sum
of them is a formal linear combination
(:class:`~orpheus.numerics.operator.OperatorSum`) whose words are tensor
products. The user's architectural correction that drove their
introduction:

  *"Is there any tensorial machinery to be brought in support of
  this?"*

The answer is yes, and the cost of NOT having it is that
:math:`M`, :math:`R`, :math:`\Lambda` would be three named
operators that *happen* to be expressible via
:func:`numpy.einsum`, with the axis structure implicit inside each
op. With the tensor-product types, the §9 literal statement
:math:`S_{\text{SN}} = R \Lambda M` becomes the operator-algebra
type signature, and the multi-axis structure is **structural**
rather than buried in einsum subscripts.


Definition
----------

For operators :math:`A_1, A_2, \ldots, A_k` acting on
**independent** tensor axes (each carries an ``axis`` attribute and
broadcasts on the rest), the tensor-product operator's action is
the sequential per-axis application

.. (vv-status rationale) Verified by
   ``tests/gates/numerics/test_tensor_product_operator.py`` — Kronecker-
   product reference on small concrete factors, the
   ``is_invertible`` / ``is_adjointable`` predicate meet, and the
   algebraic laws below.
.. vv-status: tensor-product-action documented

.. math::
   :label: tensor-product-action

   (A_1 \otimes A_2 \otimes \cdots \otimes A_k)\,x
   \;=\; A_k\bigl(\cdots A_2(A_1\,x) \cdots\bigr).

.. implements:: tensor-product-action
   :by: orpheus.numerics.operator.TensorProductOperator.apply

   **Implemented by** the sequential per-factor loop, ``out = x`` then
   ``for op in self.ops: out = op.apply(out)``. Because the factors act on
   disjoint axes the order does not matter — which is why a *sequential*
   loop is a faithful realization of a *commutative* product.

Because the constituents act on disjoint axes, the order does not
matter — the operators commute on the joint tensor. The two-axis
predicates are the **meet** (recursive ``and``) over the
constituents: the tensor product is invertible iff every factor is
invertible, adjointable iff every factor is adjointable (``apply`` is
universal).


Algebraic laws
--------------

The
:class:`~orpheus.numerics.operator.TensorProductOperator` carries
three algebraic laws verified by tests
(:file:`tests/gates/numerics/test_tensor_product_operator.py`):

.. math::
   :label: tensor-product-adjoint-distributivity

   (A \otimes B)^*
   \;=\; A^* \otimes B^*.

.. implements:: tensor-product-adjoint-distributivity
   :by: orpheus.numerics.operator.TensorProductOperator.apply_transpose

   **Implemented by** the law executed rather than asserted: the body
   loops ``op.apply_transpose`` over the factors, so
   :math:`(A\otimes B)^{*} = A^{*}\otimes B^{*}` is the *shape of the loop*.
   Each iteration guard-narrows on
   :attr:`~orpheus.numerics.operator.LinearOperator.is_adjointable` and
   raises :class:`~orpheus.numerics.operator.MissingAdjoint` naming the
   offending factor, so the law cannot be applied where it does not
   hold.

.. math::
   :label: tensor-product-axis-wise-composition

   (A \otimes B) \circ (C \otimes D)
   \;=\; (A \circ C) \otimes (B \circ D)
   \quad
   \text{when } A, C \text{ share an axis and } B, D \text{ share
   an axis}.

.. math::
   :label: tensor-product-inverse

   (A \otimes B)^{-1}
   \;=\; A^{-1} \otimes B^{-1}
   \quad
   \text{when both factors are invertible}.

.. implements:: tensor-product-inverse
   :by: orpheus.numerics.operator.TensorProductOperator.inverse

   **Implemented by** the law constructed: ``return
   TensorProductOperator(tuple(factor_inverses))``, factor order preserved.
   The per-factor
   :attr:`~orpheus.numerics.operator.LinearOperator.is_invertible` check
   raises :class:`~orpheus.numerics.operator.NotInvertible` before any
   inverse object exists, so the composite cannot be built unless every
   factor's inverse does.

.. vv-status: tensor-product-adjoint-distributivity documented
.. vv-status: tensor-product-axis-wise-composition documented
.. vv-status: tensor-product-inverse documented

.. _tensor-product-spaces:

The spaces: a commutative composite resolves them by AGREEMENT
---------------------------------------------------------------

The three laws above are about the *action*. There is a fourth, about
the *typing*, and it is forced by the first sentence of the definition
above — **the factors commute**.

A composite has to answer ``domain`` and ``codomain`` from its
operands, and there are only two ways to do it. The non-commutative
composite :math:`A \circ B` answers **by position**: the input space is
:math:`B`'s, the output space is :math:`A`'s, and that is exactly right
because swapping the operands makes a different operator. Apply the
same rule to :math:`A \otimes B` and it produces a contradiction —
:math:`A \otimes I` would be bound at the domain and unbound at the
codomain while :math:`I \otimes A` is the reverse, so an
order-INDEPENDENT operator would carry order-DEPENDENT spaces.

So the commutative composites — the sum and the tensor product —
answer **by agreement** instead:

.. math::
   :label: tensor-product-space-agreement

   \operatorname{dom}(A_1 \otimes \cdots \otimes A_k)
   \;=\;
   \begin{cases}
     V & \text{if every factor that declares a domain declares } V \\
     \text{undeclared} & \text{if no factor declares one} \\
     \text{REFUSED} & \text{otherwise,}
   \end{cases}

and identically for the codomain. Silence is not disagreement: a factor
that declares nothing contributes nothing, which is how
:math:`K_\omega \otimes I` — every shipped SN boundary operator, with the
group factor an identity — is bound exactly where :math:`K_\omega` is.

.. implements:: tensor-product-space-agreement
   :by: orpheus.numerics.operator._agreed_space

   **Implemented by** the three-way law itself, written **once**: agree
   ⟹ that space, all silent ⟹ ``None`` (silence is not disagreement), any
   disagreement ⟹
   :class:`~orpheus.numerics.operator.IncompatibleOperatorComposition`. It
   is shared with :class:`~orpheus.numerics.operator.OperatorSum`, which is
   what stops the two commutative composites from drifting into two
   spellings of one rule.

.. implements:: tensor-product-space-agreement
   :by: orpheus.numerics.operator.TensorProductOperator.domain

   **Implemented by** the equation's named subject on the left-hand
   side: the composite's ``domain``, answered by delegating to the shared
   law instead of by position.

.. implements:: tensor-product-space-agreement
   :by: orpheus.numerics.operator.TensorProductOperator.codomain

   **Implemented by** the "and identically for the codomain" half —
   the same delegation, so the two ends cannot be resolved by two different
   rules.

.. vv-status: tensor-product-space-agreement documented

**Why agreement suffices, and where it would stop.** A factor's binding
in this module is a WHOLE-space binding, not a per-leg one: a
:class:`~orpheus.numerics.elementary_operators.PermutationOperator` tagged
``axis=0`` acting on a :math:`(4, 3)` trace declares
``domain.shape == (4, 3)`` — both axes — because it broadcasts on the
rest. The factors are therefore not describing separate legs to be
multiplied together; each bound factor describes the WHOLE space, and
at most one of them can be non-trivial. Should genuine per-leg bindings
ever arrive (an energy-dependent group kernel bound on its own axis),
agreement becomes the wrong law and a **product-space constructor** is
what has to be built — which is what the refusal says, rather than
silently electing one leg.

.. admonition:: Development history — G6.3 step 8.0, 2026-08-06
   :class: note

   Until 2026-08-06 the tensor product derived **nothing** from its
   factors, inheriting the base class's ``None``. Two consequences, and
   the second was live:

   1. A binding real at the inner factor was **invisible at the object a
      realizer hands out**, so the composability check
      :math:`A.\mathrm{domain} = B.\mathrm{codomain}` — which skips
      whenever either side is ``None`` — could not fire on it. ``[M]``
      4941 bindings measured across the suite with **zero** failures:
      a green that meant nothing.
   2. ``[M]`` because
      :meth:`AdjointOperator.apply <orpheus.numerics.operator.AdjointOperator.apply>`
      reads the spaces to decide whether to apply the metrics,
      :math:`(K_\omega \otimes I)^{*}` silently degraded to the
      **Euclidean transpose** — not a weaker adjoint, a different
      operator. On a 3-group
      ``gauss_legendre(8)`` xmin face it was **87 % relative** away
      from the partial-current Hilbert adjoint for the Lambertian.

   ⭐ **The specular mirror is exactly blind to (2)**, and that is why no
   gate saw it: :math:`G_{\Gamma_-} = G_{\Gamma_+} \circ \pi`
   bit-exactly, because a mirror preserves
   :math:`|\Omega\cdot\hat n|\,w_n`, so the two metrics cancel and the
   weighted and unweighted adjoints agree to **0.0**. A
   reflective-only fixture certifies a Lambertian defect. The gate that
   closed it therefore parametrizes both laws AND asserts that the
   Lambertian fixture can still tell a weighted adjoint from a bare one
   (:ref:`verification-anti-patterns`, Mode 12 — the measured
   functional's invariance group contained the error class).

   Gated by ``TestTensorProductSpaces`` /
   ``TestSumOfTensorProductsSpaces`` in
   :file:`tests/gates/numerics/test_tensor_product_operator.py` (the law) and
   ``TestTheRealizedLawIsMETRICCorrect`` in
   :file:`tests/gates/sn/operators/test_sn_boundary_realizer.py` (the
   consequence, at the tier the physics lives in). ``[M]`` the mutation
   battery: dropping the derivation reddens **18**, swapping
   ``domain`` ↔ ``codomain`` reddens **8**, replacing agreement with the
   position rule reddens **7**, and removing the disagreement refusal
   reddens exactly the **3** refusal gates.


Relation to numpy primitives
-----------------------------

This is the load-bearing distinction the user explicitly asked
about:
:func:`numpy.kron`, :func:`numpy.tensordot`, and
:func:`numpy.einsum` are **array primitives** — the
*implementation* layer.
:class:`TensorProductOperator` is the **operator-algebra type** —
a layer above.

.. list-table:: Two abstraction layers
   :header-rows: 1
   :widths: 26 36 38

   * - Layer
     - Carrier
     - Examples
   * - **Implementation** (numpy)
     - Untyped multi-axis arrays; subscript strings encode axis
       structure; algebra is in the programmer's head.
     - ``np.einsum("nlm,n,n...->lm...", Y, w, psi)`` — the axes
       ``n``, ``l``, ``m``, and ``...`` are conventions only;
       nothing in the type system prevents passing a wrong-shaped
       ``Y`` or a wrong-axis ``w``.
   * - **Operator algebra** (this module)
     - Typed operators; ``axis`` attribute on each factor; the two-axis
       predicate meet; algebraic laws checked at composition.
     - ``frame_faces.angular_frame(quad, L).analysis & IdentityOperator()`` —
       the type signal carries the axis structure; mismatched axes
       raise at composition; the :meth:`apply` routes through
       ``np.einsum`` internally with the correct subscripts.

The two layers are **complementary**, not competitive. The
operator-algebra layer routes through the array layer for
performance — every :meth:`apply` call eventually calls
``np.einsum`` or a broadcast-multiply, because numpy's einsum
backend is more optimised than anything Python-level the project
could write. The advantage of the operator-algebra layer is in the
**composition language**:

* ``A & B & C`` reads as :math:`A \otimes B \otimes C`.
* ``(A & B) @ (C & D)`` automatically reduces to
  ``(A @ C) & (B @ D)`` (the axis-wise composition law).
* ``(A & B).H`` is ``A.H & B.H`` (adjoint distributivity).
* The ``is_invertible`` / ``is_adjointable`` predicates are computed
  automatically; a composition mismatch raises at composition, not at
  the first :func:`numpy.einsum` call mid-iteration.

.. note::

   :func:`numpy.kron` constructs a **dense** Kronecker product
   matrix — the explicit :math:`(N_A N_B) \times (N_A N_B)` entry
   table. This is the wrong abstraction for transport: an SN
   sweep's effective tensor-product operator
   :math:`L = D_x \otimes \Omega_x \otimes I_g` would be a
   :math:`(N N_x N_y N_g)^2` matrix — never materialised in
   practice because the action is matrix-free. The
   :class:`TensorProductOperator` carries the algebra without
   the materialisation, just as
   :class:`scipy.sparse.linalg.LinearOperator` carries dense-matrix
   algebra without the dense matrix.


Sums of tensor products
-----------------------

When several tensor products are summed, the result is the §15.2
canonical scattering / streaming form:

.. math::
   :label: sum-of-tensor-products

   T \;=\; \sum_{k=1}^{K} A_k \otimes B_k \otimes C_k.

.. vv-status: sum-of-tensor-products documented

It is a formal linear combination (:ref:`composition-algebra`) whose words
are :class:`~orpheus.numerics.operator.TensorProductOperator` instances,
spelled ``(A & B & C) + (A2 & B2 & C2)``; its laws, its transpose and its
spaces are the combination's, with no separate implementation. There is no
named type for it: whether separability (every word a tensor product,
shared-axis-factor refactoring, the TT-compression entry point of §15.3)
earns one is #260. Its gates are
``TestSumOfTensorProductsSpaces`` and the §15.2 algebra rows of
:file:`tests/gates/numerics/test_tensor_product_operator.py`, re-posed on
the combination.

.. dropdown:: The retired named type (until 2026-10-20)
   :color: muted

   ``SumOfTensorProductsOperator`` was an ordered :math:`n`-term sum of
   tensor products that summed its summands' actions by hand and called a
   private agreement helper of the operator module, so the sum's algebra
   (its adjoint law, its capability intersection) was not inherited, and
   its ``assert_separable`` validated what its constructor already
   enforced. It had no production consumer. Package S2 of the numerics
   untangling (design D8) retired it and re-pointed its 8 tests at the
   combination.


Tensor product as the inverse of partition
-------------------------------------------

The :class:`~orpheus.numerics.measure.DiscreteMeasure`'s
:meth:`partition_by` method (see :ref:`discrete-measures`) realises
the **direct sum**
:math:`\mu_{S^2} = \bigoplus_\lambda \mu_\lambda`. When the
predicate is the octant-sign label
:math:`\lambda(\hat\Omega) =
(\mathrm{sign}\,\mu_x, \mathrm{sign}\,\mu_y, \mathrm{sign}\,\mu_z)`,
the partition recovers the eight octants of :math:`S^2` (or four
in 2-D where :math:`\mu_z = 0` is a degenerate case).

For per-octant operators (e.g. the SN sweep's :math:`A_{oct}^{-1}`
acting on
:math:`(\text{octant\_ordinates} \times \text{cells} \times
\text{groups})`), the **tensor product** factors the per-axis
structure within an octant while the **direct sum** assembles the
octants into the global angular cubature:

.. math::
   :label: octant-direct-sum-tensor-product

   A^{-1} \;=\; \bigoplus_{\text{oct}}\,
                A_{oct}^{-1}, \qquad
   A_{oct}^{-1} \;=\; \text{(per-axis tensor product within an octant)}.

.. vv-status: octant-direct-sum-tensor-product documented

This is the operator-algebra type signature behind Wave 2 of the
SN performance plan: the 2-D Cartesian sweep iterates
:math:`\bigoplus_{oct}` (4 octants — structural) and per-octant
anti-diagonals (sweep-DAG topology — structural), with no Python
loop over the ordinate axis (which is **internal** to every
:meth:`apply` call within an octant, vectorised by the tensor-
product structure).


.. _field-type-vs-property-criterion:

When a moment representation earns a type (#263)
================================================

The tensor-product algebra above raises a recurring design question whenever
a new moment representation appears: should it be a first-class **field type**
(a sibling of
:class:`~orpheus.transport.fields.harmonic_moment_flux.HarmonicMomentFlux`),
or merely a **property** — a moment axis riding on an existing field?  The
question surfaced sharpest in the SN linear-discontinuous (LD) boundary work
(:ref:`ld-cartesian-2d-coherent-promise`, Issue #257 S9), which had to decide
whether the transverse boundary moment deserved a ``BoundaryMomentField`` type.
This section records the criterion that answers it, because the answer is a
durable design invariant, not a one-off call.

The criterion: a non-canonical dual must coexist
------------------------------------------------

   A representation earns a distinct first-class **type** if and only if there
   exist **two bases that are NOT canonically isomorphic** (the isomorphism
   depends on a quadrature or node choice), connected by a **change-of-basis
   operator that is itself modelled and applied** — it carries truncation
   error, has an adjoint, and participates in the operator algebra.

All three clauses must hold.  This is the sharp form of "a dual must coexist
and not mix", and it is decidable by inspection: count the within-axis
representations and count the applied, non-identity morphisms between them.  If
there is one representation, or the only morphism is the identity, the
representation is a **property**; a type would add no behaviour beyond class
identity — type-theatrics by the project's own standard (a type hint that does
not prevent a bug by construction earns nothing).

The criterion is the field-type analogue of the tensor-product algebra's own
discipline (a typed operator is justified when it carries an ``axis`` attribute,
the two-axis inverse/adjoint predicates, and algebraic laws checked at
composition — not merely a name):
a typed field is justified when it carries a *dual* whose mixing must be
forbidden, not merely a name.

Angular order PASSES; spatial order FAILS (today)
-------------------------------------------------

**Angular order is correctly TWO types.** The ordinate basis
(:class:`~orpheus.transport.fields.angular_flux.AngularFlux`, :math:`N`
collocation directions on :math:`S^2`) and the harmonic-modal basis
(:class:`~orpheus.transport.fields.harmonic_moment_flux.HarmonicMomentFlux`,
:math:`(L+1)(2L+1)` real-spherical-harmonic coefficients) are NOT canonically
isomorphic — the isomorphism depends on the quadrature
:math:`Y_\ell^m(\hat\Omega_n)`.  They are bridged by the APPLIED
projection / reconstruction pair :math:`M` / :math:`R`
(:eq:`harmonic-moment-projection` and its reconstruction inverse), which carry
truncation content and have adjoints and live in the operator algebra.  All
three clauses hold, so the two field types are load-bearing: a ``flux +
moments`` addition is type-rejected by construction (the field-layer partner
gate), exactly as it should be — the ordinate and modal representations must
not silently mix.

**Spatial order is correctly a PROPERTY (today).** There is ONE within-cell
spatial basis — the tensor-Legendre DG tower, ``per_axis**ndim``
coefficients, carried by the discretization scheme's own MODAL
:meth:`moment_axis
<orpheus.transport.spatial.scheme.DiscretizationSchemeBase.moment_axis>`.
The only change-of-basis within it is the identity (and a truncation /
inclusion, which stay within the same family and return the same tower;
the retired ``HarmonicMomentFlux.truncate`` was one).
Clause 1 fails: no non-canonical dual coexists.  So
the spatial moment rides as a property — a trailing AXIS on the bulk
leaf's SPACE (minted by
:attr:`~orpheus.sn.problem.SNProblem.angular_trial_space`, the
scheme-widened sibling of
:attr:`~orpheus.sn.problem.SNProblem.angular_bulk_space`; before
CS4b S5 the same factor was composed on by an explicit
``spatial_moments=`` factory argument through
:meth:`BulkField.compose_spatial_moments
<orpheus.transport.fields._bases.BulkField.compose_spatial_moments>`,
which is the one composer every widened space rides — the angular and
scalar mints, and, since CS4c step 6 item 6.2c-iii, the carrier's
harmonic-moment product too), and the flat face-buffer moment tail minted by
:func:`~orpheus.transport.phase_spaces.angular_trace_space` (its layout read back as
``SNProblem.angular_trace.layout``) on
the boundary — rather than as its own field type.  A ``BoundaryMomentField`` leaf whose
partner-check added nothing beyond class identity would be the vacuous naming
leaf the criterion warns against; the transverse boundary moment is therefore a
PROPERTY of the boundary field, the call S9 made.

The defer-with-trigger decision (#263)
--------------------------------------

The first-class spatial ``SpatialMomentField`` type is DEFERRED, with an
explicit trigger, under Issue #263.  The trigger is the arrival of a
**non-canonical spatial dual**: a nodal / point-value within-cell (or
face-current) representation enters production AND a modelled, applied
nodal↔modal morphism is written between it and the existing modal tower
(the scheme's :meth:`moment_axis
<orpheus.transport.spatial.scheme.DiscretizationSchemeBase.moment_axis>`).
Two concrete arrivals would supply it:

* **Nodal discontinuous Galerkin SN** — nodal Lagrange point-values coexist
  with the modal Legendre coefficients, bridged by the applied Vandermonde
  matrix (truncation content, adjoint, in the algebra).  The
  Hesthaven–Warburton nodal-DG construction is the canonical instance.
  (The modal side already declares itself as such: the moment axis's
  :class:`~orpheus.numerics.axis.BasisKind` is ``MODAL``, which is why a
  widened space answers ``has_coordinate_cone = False`` — see
  :ref:`spaces-nodal-modal`.  A nodal dual would arrive as a ``NODAL``
  axis of the same width, and the two would be *different axes*, hence
  different spaces, under the structural identity.)
* **Nodal diffusion (NEM / SANM / ANM)** — transverse-Legendre moments coexist
  with face partial currents, bridged by the coupling coefficients (a modelled
  morphism).  This is the strongest spatial for-case, though it is not on the
  current roadmap.

Until such a dual exists, every order-expansion in the codebase is a
PARAMETER within one tower (the ``per_axis = 2 → 3`` widening for higher-order
SN, hierarchical-Legendre / hp-FEM degree :math:`p`, p-multigrid — all single
hierarchical towers where prolong is inclusion and restrict is its adjoint,
WITHIN one representation), not a new type.  When the dual arrives, the right
move is to lift ``SpatialMomentField`` and its nodal dual into the
:class:`~orpheus.transport.fields._bases.MomentField` family ABC, mirroring the
:math:`M` / :math:`R` pair — the ABC already exists as a thin family marker
anticipating exactly this second instance.  p-adaptivity that needs modelled
``prolong`` / ``restrict`` operators flips toward typed OPERATORS within one
family (as the retired ``HarmonicMomentFlux.truncate`` was), not a new field type, because those morphisms are
canonical within one Legendre tower.


Boundary conditions as operators
================================

Every *realised* boundary condition IS a Wave-0
:class:`~orpheus.numerics.operator.LinearOperator`, composable with the
streaming / collision / scattering / fission operators through the same
algebra dunders — which is why the boundary operator :math:`B` enters
:math:`A = L + C - S - N_{2n} - B` as a first-class sibling rather than
being folded into streaming. An exterior *condition*
(:class:`~orpheus.transport.boundary_conditions.WallCondition`) is a pure
descriptor with **no** ``apply``; only its *realisation* through the
method's realizer table (for S\ :sub:`N`, ``SN_REALIZERS`` in
``orpheus.sn.boundary.realizer``, whose images are the typed
``RealizedBoundary`` operators of
``orpheus.sn.boundary.realized_operators``) is a Wave-0 operator.

Realisation is a functor on the condition's response network: the image of
the empty network is the method's zero map, the image of one chain is that
chain's realizer's operator, and the image of a sum is the sum of the images
(``RealizedSum``, summed in the fixed chain order, so the operator does not
depend on how the wall was built). A combination of conditions is arithmetic
on the sub-Markov simplex :math:`K` (a sum that leaves :math:`K` is a
:class:`~orpheus.transport.boundary_conditions.WallDisplacement`, which is
not bindable), and the descriptor-versus-operator type separation survives as
the line between ``WallCondition`` and ``RealizedBoundary``: a condition has
no ``apply``, and an operator is never handed back to the cone, so mixing the
two algebras is a type error (`[M]` 2026-10-24: ``WallCondition.white(0.5) +
IdentityOperator()`` and ``IdentityOperator() + WallCondition.white(0.5)`` each
raise ``TypeError``, run in a script against the worktree's import).

The retired architecture realised the same separation with a descriptor tree
(``LawSum`` and ``LawScaled``) walked by ``realize_recursively``; that record,
the §15.2 :math:`G_\alpha` geometric realisation primitives (permutation,
mask, average, wrap, source) and the extraction narrative are on the
boundary-condition page: see the :ref:`extraction narrative
<bc-extraction>`, the :ref:`primitive realisation map
<bc-tensor-primitives>` and the :ref:`recursive realiser
<bc-realize-recursively>` in
:doc:`/theory/foundations/boundary_conditions`, whose present architecture is
:ref:`bc-architecture-of-record` and whose retired-name map is
:ref:`bc-wave2-crosswalk`.

Tensor-network decomposition
============================

The factored / tensor-network shape decomposition of the S\ :sub:`N`
operators — *which* algebraic shape (tensor product, sum-of-tensor-products,
or an irreducible sequential walk) each operator leaf takes, the MA-Q1
admissibility condition, and why streaming resists a clean factorisation —
is developed in :doc:`/theory/foundations/operator_tensor_network`.


The cone-typed field algebra
============================

The S\ :sub:`N` **field** algebra — the recognition that
flux lives in the **positive cone** :math:`K` of an ordered vector
space :math:`V`, with membership an element predicate and preservation a
property of the realization — is developed in full on its own page,
:doc:`/theory/foundations/field_algebra`. That page types the **fields**
(flux / source / residual) that the operators of this page act on; it
also wires the typed equation residual
:math:`r = (L + C - S - N_{2n} - B)\,\psi - q` to its ``from_balance`` consumer,
and it carries the six-argument adjudication that overturned the 2026-06
affine ontology (⛔ until 2026-08-19 this paragraph read *"flux* **states**
*form an affine space* :math:`\mathbb{A}` *(points, no origin) over a
difference vector space* :math:`V`, *with the field-role grid completed
by a* **displacement** *column"*).

The composite metric adjoint
============================

The **metric-correct Hilbert adjoint** ``op.H`` of the composed loss
operator :math:`A = L + C - S - N_{2n} - B` — the **G-adjoint**
:math:`A^{\dagger} = G^{-1} A^{\mathsf T} G` over the block-diagonal
:class:`~orpheus.numerics.direct_sum.DirectSumSpace` metric,
with the singular trace block inverted by a Moore–Penrose pseudo-inverse
— is developed on its own page, :doc:`/theory/foundations/operator_adjoint`.
That page derives it from the reciprocity identity :math:`\langle A\psi,
\varphi\rangle_G = \langle \psi, A^{\dagger}\varphi\rangle_G`, shows why
the metric applies once at the operator level, and pins reciprocity to
round-off against a structurally-independent dense-probe oracle. It is the
adjoint face of the operator algebra on this page — distinct from the
frame's Petrov–Galerkin test-space adjoint in
:doc:`/theory/foundations/frame`.


The interior face-flux cochain
==============================

The **interior face-flux cochain** :math:`C^1_{\rm int}` — the
sweep-internal record of angular flux on interior faces, its biproduct
decomposition :math:`C^1 = C^1_{\rm int} \oplus C^1_\partial` and trace
algebra, and the succession note on why the typed ``WavefrontFlux``
carrier retired (the concept survives in its two native realizations) —
is developed in full on its own page,
:doc:`/theory/foundations/wavefront_cochain`.

The inverse family
==================

How the composed operator's inverse is realized and materialized — the
driver-applied sweep, the Green preconditioned inverse, the dense
materialising inverse, and the sparse assembly axis — is developed in
:doc:`/theory/foundations/operator_inverse_family`.

The coupled block operator
==========================

The **coupled block operator** — the 2×2 block system in which the
curvilinear starting-direction flux :math:`\psi_{1/2}` (the ψ½ ray)
becomes a first-class **System B** alongside the angular-flux System A,
its four named blocks (:math:`A_{AA}` the within-group loss composite,
plus the seed / emission / march couplings), the N-general block
machinery, and the structure-keyed block solve — is developed in full
on its own page, :doc:`/theory/foundations/coupled_block_operator`.

.. _trace-spaces-doc:

Trace spaces — :math:`\Gamma_-` and :math:`\Gamma_+`
====================================================

Boundary conditions act on the **directional half** of the
transport equation's boundary trace. Per Grand Report v3 §5.3 and
§16A.5, the trace splits into two pieces by the sign of
:math:`\Omega \cdot \hat n`:

.. math::
   :label: trace-half-decomposition

   \Gamma_- \;=\; \{(\mathbf{r}, \Omega) \in \partial\Omega \times S^d
                  : \Omega \cdot \hat n(\mathbf{r}) < 0\},
   \qquad
   \Gamma_+ \;=\; \{(\mathbf{r}, \Omega) : \Omega \cdot \hat n > 0\}.

.. implements:: trace-half-decomposition
   :by: orpheus.numerics.trace.inflow

   **Implemented by** the :math:`\Gamma_-` tier — the face's summand
   restricted to the ordinates of the **inflow** part of the face's
   half-range, those with :math:`\Omega\cdot\hat n_f < 0`, i.e. the
   strictly **inward** half. The tier reads the half-range's part; the
   comparison with zero is made once, in
   :func:`~orpheus.numerics.tangential.half_range`, and no comparison lives
   in ``trace.py``.

.. implements:: trace-half-decomposition
   :by: orpheus.numerics.trace.outflow

   **Implemented by** the :math:`\Gamma_+` tier, the same restriction onto
   the **outflow** part of the half-range, :math:`\Omega\cdot\hat n_f > 0`.

   Between them the two tiers realize exactly the property the
   surrounding prose insists on: **disjoint but not exhaustive**. Each
   part of the half-range excludes the tangential set independently, so
   "not inflow" is never "outflow" — a fact no single mask could carry.

.. vv-status: trace-half-decomposition documented

The two halves are two restrictions of a face's summand of the **one** boundary trace, the direct sum
:math:`\bigoplus_f \Gamma(f)` of :func:`~orpheus.numerics.trace.trace_space` (the per-face
``InflowTraceSpace`` / ``OutflowTraceSpace`` classes were first consolidated into the selectors
``inflow_indices_for_face`` / ``outflow_indices_for_face`` of a single class, and that class is itself replaced:
:ref:`bc-trace-direct-sum`), cut at the parts of the face's **half-range**, which carries a **per-face directional mask**:

.. math::
   :label: per-face-inflow-mask

   \mathrm{inflow\_mask}[f, n]
   \;=\;
   \bigl(\Omega_n \cdot \hat n_f < 0\bigr).

.. implements:: per-face-inflow-mask
   :by: orpheus.numerics.tangential.half_range

   **Implemented by** the half-range selector, which reads the quadrature's
   direction cosines along the face's axis (``mean_axis_cosine``), takes the
   sign of the face's outward normal, and compares with zero exactly.

.. implements:: per-face-inflow-mask
   :by: orpheus.numerics.trace.inflow

   **Implemented by** the inflow tier, which reads the predicate itself — the ``inflow`` part of the face's
   half-range (:func:`~orpheus.numerics.tangential.half_range`), which the problem builds
   once per face from the quadrature's cosines along the face's axis by exact comparisons with zero.

.. vv-status: per-face-inflow-mask documented

The mask, one boolean array of ``n_ordinates`` entries per face, is held as the index sets of the face's half-range; the
tangential set :math:`\Omega_n \cdot \hat n_f = 0`
(decided by exact comparison in :func:`~orpheus.numerics.tangential.half_range`) is in neither half — so **"not
inflow" is never "outflow"**, and the two index sets are disjoint but
NOT exhaustive.

Three consumers read the mask today:

* The SN realizer reads **both** halves of a face's trace from the method space's
  doors (``method.inflow(face)`` is a realized operator's codomain
  :math:`\Gamma_-`, and ``method.outflow(face)`` its **domain**
  :math:`\Gamma_+`), whose half-spaces are the summand cut at the two parts of the half-range, and a
  gathered ordinate is placed through the row remap of the restricted angular axis
  (:meth:`Restriction.positions_of <orpheus.numerics.axis.Restriction.positions_of>`); the
  narrowing is the one of campaign phase B3.2 (see
  :ref:`bc-domain-narrowing`).
* The SN source realizer's placement (ERR-047), which replaced the retired
  ``BoundaryTraceLaw.assert_source_is_placeable``: the source verb takes the
  method space and ``SNSource.sample`` samples on ``method_space.inflow(face)``,
  so a source sampled on any other tier, which would write into slots the sweep
  silently discards, cannot be spelled. (Until campaign phase **P6** the retired check was a *presence*
  check that first probed the source's values — and a source could decline it
  by answering the probe with zeros. A sampler now receives
  :math:`\Gamma_-(f)` itself, so :math:`q \in \Gamma_-` holds by
  construction and the signature carries the structural precondition.) Where the face
  CAN name it, the delivery is structural — since campaign phase B3.4a the
  realizer sizes the source's block from :math:`|\Gamma_-|`, so
  :math:`q \in \Gamma_-` holds by typing rather than by masking a
  full-face evaluation.
* The SN curvilinear sweep (1-D spherical / cylindrical) consumes
  the same realizer-routed mask as the slab and 2-D Cartesian
  paths (Issue #188 + #176, closed 2026-05-11).

Construction goes through the function
:func:`~orpheus.numerics.trace.trace_space`,
which (since Issue #225 / C5.3 for its predecessor) is **geometry-blind**: it builds the
per-face summands from the face records, the angular quadrature's
direction-cosine arrays and the energy factor, the
``"{axis}{min|max}"`` face keys implying axis-aligned outward
normals, and the half-range of a face is
:func:`~orpheus.numerics.tangential.half_range` of the same cosines — no spatial mesh is consulted. Every :class:`Mesh1D` coord
system (``CARTESIAN`` / ``SPHERICAL`` / ``CYLINDRICAL``) shares the
same ``("xmin", "xmax")`` radial-axis face structure —
:meth:`~orpheus.numerics.quadrature.Quadrature.gauss_legendre` is the
shared quadrature, with ``mu_x`` as the
direction cosine along that axis — and 2-D / 3-D Cartesian add the
``y`` / ``z`` faces from the same convention. The 2-D cylindrical
(axisymmetric :math:`(r, z)`) case never reaches the factory: such a
:class:`Mesh2D` cannot become an :class:`SNProblem` (no 2-D cylindrical SN
sweep exists), so the refusal lives at the :class:`SNProblem` construction
surface, not the trace factory. See :ref:`sn-c5-geometry-blind-trace`.

The two trace spaces and the inflow terms
(:class:`~orpheus.transport.boundary_conditions.InflowTerms`, which retired
the ``InflowSourceSpec`` Protocol) together close the §16A.1 affine boundary
form :math:`\gamma_- \psi = R\,\gamma_+ \psi + q` documented in detail at
:ref:`affine-bc-form`.


.. _eigenvalue-posing:

Eigenvalue posing and the power-iteration algorithm
===================================================

The operator leaves :math:`L, C, S, F, B` documented above are the raw
material; this section is the **assembly instruction** that turns them
into a criticality eigenproblem and runs it. The architecture is
**layered into four tiers**, and the layering is the load-bearing
design decision: it is what makes the :math:`\alpha`-eigenvalue,
adjoint, and transient problems land later as *pure additions* (new
posing data) rather than new solver engines. The corrected layering
was confirmed by an independent structural analysis (the
``cross-domain-attacker`` ``eigenvalue_posing_layering_frames`` and
``power_iteration_vs_keigenvalue_morphism`` memos, 2026-06-04) and
realized in commits ``650032e`` / ``7603c8e`` (2026-06-05).

.. admonition:: Key Facts (eigenvalue posing)
   :class: tip

   - **Standard form:** the generalized eigenproblem
     :math:`A_{\rm loss}\,\psi = \lambda\,M\,\psi`. Its power-method
     realization is the dominant eigenpair of the **resolvent**
     :math:`A_{\rm loss}^{-1} M`.
   - **Krein–Rutman / Perron–Frobenius:** for a compact, positive
     :math:`A_{\rm loss}^{-1} M` the fundamental mode is the *unique*
     non-negative eigenvector and the dominant eigenvalue is real and
     positive — the only physically meaningful steady state. All
     higher harmonics change sign in space.
   - **k-eigenvalue (LIVE):** :math:`A_{\rm loss} = L+C-S-N_{2n}-B`,
     :math:`M = F`, :math:`k = \mu`. The dominant eigenvalue of
     :math:`A_{\rm loss}^{-1} F` is :math:`k_{\rm eff}`.
   - **Four layers:** operator leaves (method-specific) → problem
     posing (bifurcated 2a/2b) → resolvent :math:`A_{\rm loss}^{-1}`
     (method-specific) → solution algorithm (general over the standard
     form).
   - **What the answer carries** (2026-09-17, not a fifth layer): a
     kind-typed **outcome** fusing the posing with the state, the
     eigenvalue and the **gauge**; plus an **exit report** whose
     members are typed EVIDENCE rather than nullable floats. A ray's
     representative is a *choice*, and the gauge is the record of which
     choice was made — ``[M]`` the tree applied FOUR different
     "production rate" functionals under that one name and recorded
     none of them (:ref:`the-solution-outcome`).
   - **The invariant:** the Layer-4 algorithm sees ONLY a
     normalized-source fixed-point procedure — *apply* :math:`M`,
     *solve* :math:`A_{\rm loss}^{-1}`, *normalize*, *estimate* the
     dominant :math:`\mu`. It never touches the method's operators or
     sweeps.
   - :func:`~orpheus.numerics.eigenvalue.power_iteration` is the
     **canonical** Layer-4 algorithm (the *more general* layer);
     :class:`~orpheus.numerics.iteration.KEigenvalue` is one Layer-2b
     implementer that delegates its loop to it. **One loop.**


.. _eigen-standard-form-and-resolvent:

The standard form and its resolvent
------------------------------------

Discretizing the steady-state transport (or diffusion) equation
produces a balance between **loss** (streaming + collision − in-group
scattering − boundary in-scatter) and **production** (fission). Group
every loss term into a single operator :math:`A_{\rm loss}` and every
production term into a single **eigen-operator** :math:`M`. The
criticality condition — that a self-sustaining flux distribution
exists when production is scaled by :math:`1/\lambda` — is the
**generalized eigenproblem**

.. (vv-status rationale) The generalized-eigenproblem standard form.
   The verifiable claim — that the dominant eigenvalue of
   A_loss⁻¹ M equals k_eff for the k-posing — is anchored against the
   homogeneous closed-form algebra-of-record
   (orpheus.derivations.common.eigenvalue.kinf_and_spectrum_homogeneous,
   k = λ_max(A⁻¹F)); the production iteration is the L1/L2 chain of the
   five family solvers.
.. vv-status: eigen-standard-form documented

.. math::
   :label: eigen-standard-form

   A_{\rm loss}\,\psi \;=\; \lambda\,M\,\psi .

Inverting the loss operator turns the generalized eigenproblem into a
standard one for the **resolvent operator**
:math:`K_{\rm pm} \equiv A_{\rm loss}^{-1} M`:

.. (vv-status rationale) The resolvent standard form
   K_pm ≡ A_loss⁻¹ M with K_pm ψ = (1/λ)ψ. Definitional / posing
   identity, matching the sentineled eigen-standard-form; the
   k = λ_max(A⁻¹F) claim is anchored by the homogeneous closed-form
   algebra-of-record (kinf_and_spectrum_homogeneous).
.. vv-status: eigen-resolvent documented

.. math::
   :label: eigen-resolvent

   K_{\rm pm}\,\psi \;=\; \tfrac{1}{\lambda}\,\psi ,
   \qquad
   K_{\rm pm} \;\equiv\; A_{\rm loss}^{-1} M .

This is the form every power-method realization actually iterates: one
outer step is *apply* :math:`M`, then *invert* :math:`A_{\rm loss}`
(the fixed-source solve), then *renormalize*, then *estimate*
:math:`\lambda`. The reason the dominant eigenpair is the one the
iteration converges to — and the reason it is the *physical* one — is
the **Krein–Rutman theorem** (the infinite-dimensional Perron–Frobenius
statement): for a compact, positive :math:`K_{\rm pm}`,

* the dominant eigenvalue :math:`\rho(K_{\rm pm})` is real, positive,
  and simple;
* its eigenvector is the *unique* eigenvector with no sign changes —
  i.e. a physically realizable non-negative flux distribution;
* every higher harmonic changes sign in space and is therefore not a
  steady reactor state.

Power iteration converges to exactly this fundamental mode, at a rate
governed by the **dominance ratio** :math:`|\lambda_1/\lambda_0| =
|k_1/k_0|` (Trefethen & Bau 1997, §27). The dominant K and
:math:`\alpha` eigenvalues are *extreme* eigenvalues of
:math:`A_{\rm loss}^{-1} M`, reachable by plain power iteration;
**shift-invert** :math:`(A_{\rm loss} - \sigma M)^{-1}` is the strict
generalization needed only for *interior* eigenvalues (higher
harmonics, FEAST/Arnoldi–Schur), and is a documented future seam, not
a present need.

.. note::

   The standard form :eq:`eigen-standard-form` is the discrete twin of
   the algebra-of-record in
   :func:`~orpheus.derivations.common.eigenvalue.kinf_and_spectrum_homogeneous`,
   which solves :math:`k = \lambda_{\max}(\mathbf{A}^{-1}\mathbf{F})`
   with :math:`\mathbf{A} = \mathrm{diag}(\Sigma_t) - (\Sigma_s +
   2\Sigma_2)^{T}` and :math:`\mathbf{F} = \chi \otimes \nu\Sigma_f`
   for the homogeneous infinite medium. That closed-form reference is
   the **structurally-independent** ground (a closed-form analytical
   pillar, exact in the homogeneous limit; reducing to the 1-group
   :math:`k = \nu\Sigma_f/\Sigma_a`) against which the production
   power iteration's converged eigenvalue is verified. The agreement
   of two ORPHEUS solvers is cross-implementation agreement, not
   correctness evidence; the closed-form ratio is the anchor.


The four layers
---------------

.. list-table:: The four-tier eigenvalue architecture
   :header-rows: 1
   :widths: 6 22 16 56

   * - Layer
     - Name
     - Specificity
     - What lives here
   * - 1
     - Operator leaves
     - method-specific
     - :math:`L, C, S, N_{2n}, F, B` (+ future :math:`T = 1/v`). The
       block-diagonal :math:`G`-metric (codomain inner product of
       :math:`L`'s composite :math:`V_{\rm bulk}\oplus V_{\rm trace}`
       space: bulk :math:`V\,w_n` :math:`\oplus` trace
       :math:`|\Omega\cdot\hat n|\,w_n\,A_f`) lives HERE and is reused by
       every posing (step O.2b R5, :ref:`g-adjoint`).
   * - 2
     - Problem posing
     - **bifurcated**
     - **2a** (method-agnostic): role assignment + the :math:`\mu \to`
       physical-eigenvalue map — which leaves play :math:`A_{\rm loss}`
       vs :math:`M`, and how :math:`\mu` maps to :math:`k` / :math:`\alpha`.
       **2b** (method-specific): how the method **assembles** the
       concrete :math:`A_{\rm loss}` object — and *only* assembles it
       (see 2c).

       ⭐ Since 2026-09-13 this layer is an **object**, not a discipline
       (:ref:`the-operator-pencil`).  2a is
       :class:`~orpheus.numerics.posing.EigenPosing` over an
       :class:`~orpheus.numerics.pencil.OperatorPencil` — the pair
       :math:`(A_{\rm loss}, M)` on one space, plus the
       :class:`~orpheus.numerics.posing.SpectralMap` that carries
       :math:`\mu \to k` / :math:`\alpha`; the source-driven sibling is
       :class:`~orpheus.numerics.posing.SourcePosing`.  2b is the hub
       member that mints it —
       :attr:`SNProblem.system <orpheus.sn.problem.SNProblem.system>`
       → :attr:`~orpheus.sn.problem.SNProblem.pencil` →
       :attr:`~orpheus.sn.problem.SNProblem.eigen_posing` for
       S\ :sub:`N`, and
       :attr:`HomogeneousProblem.pencil <orpheus.homogeneous.solver.HomogeneousProblem.pencil>`
       → :attr:`~orpheus.homogeneous.solver.HomogeneousProblem.eigen_posing`
       for the infinite medium.  The bifurcation survives the reification
       unchanged: the pencil TYPE is method-agnostic, and only its
       operands are method-specific.

       ⭐ And since 2026-09-17 the posing is also the datum the ANSWER
       carries: an outcome holds the question it answered, so the
       problem's KIND is read off a Solution's type rather than inferred
       from ``keff is not None`` (:ref:`the-solution-outcome`).
   * - 2c
     - Strategic partitioning
     - method-specific, **Strategy-owned**
     - How the assembled :math:`A_{\rm loss}` is decomposed for the
       solve — the stage the pipeline calls *strategic partitioning*: a
       carrier partition induces a block grid, an assignment labels each
       block (or a **piece** of one) implicit or explicit, and the
       schedule follows from that assignment.  This is where a
       :class:`~orpheus.sn.splitting.Splitting` value lives
       (:ref:`sn-splitting-is-a-strategy-value`): SN's Jacobi and
       boundary-Gauss-Seidel labellings are two values at this tier over
       one layer-2b object, and each certifies itself against that
       object by :math:`M - N = A`.  Methods with no separable
       decomposition — CP's monolithic matrix, diffusion's fused direct
       :math:`A` — occupy this tier **trivially**, with the whole
       operator implicit and no explicit part.
   * - 3
     - Resolvent :math:`A_{\rm loss}^{-1}`
     - method-specific
     - the fixed-source inner solve. SN:
       :class:`~orpheus.numerics.iteration.SourceIteration` /
       :class:`~orpheus.numerics.iteration.KrylovAcceleration`. CP:
       BiCGSTAB. Diffusion: direct FD inverse (exact LU of the fused
       :math:`A`, no inner iteration — #290). Inverts *whatever*
       :math:`A_{\rm loss}` the posing produced; independent of problem
       type.
   * - 4
     - Solution algorithm
     - general over the standard form
     - eigenvalue-finders (power iteration | full-spectrum Arnoldi /
       Krylov–Schur | shift-invert / FEAST) over
       :math:`(A_{\rm loss}^{-1}, M)`; time-integrators (transient)
       over :math:`(A_{\rm loss}, T, q(t))`.

       What this layer RETURNS is itself three objects since 2026-09-17 —
       the kind-typed **outcome**, the **gauge** that picked the
       representative, and the **exit report**
       (:ref:`the-solution-outcome`).  They are **not a fifth tier**:
       this table decomposes the *computation*, and those are what the
       computation hands back.  A layer-4 algorithm still sees only a
       normalized-source fixed point; the normalization it applies is
       now a value it can record rather than a rescale nobody wrote
       down.

**Why posing bifurcates (2a vs 2b).** The first-draft architecture
treated posing as wholly method-agnostic — "just arrange the leaves."
That is false: the *role assignment* is agnostic, but the *loss-operator
realization* is method-specific. SN realises its loss operator as the
invertible resolvent :math:`L + C` (the WDD sweep) plus the lagged
coupling gains :math:`S` (bulk scattering), :math:`N_{2n}` (the bulk
:math:`(n,2n)` emission) and :math:`B` (boundary
reflection), handed to the **variadic** within-group driver as
:math:`(L+C,\,S,\,N_{2n},\,B)` (:ref:`bc-extraction-variadic-driver`).
CP has
**no** :math:`(A, S, F)` split at all — its
:meth:`solve_fixed_source <orpheus.numerics.eigenvalue.EigenvalueSolver.solve_fixed_source>`
is one BiCGSTAB on a *monolithic* collision-probability matrix; the
factor :math:`(A-S)^{-1}` does not exist as a separable object.
Splitting the posing into

* **2a — role assignment + μ-map** (pure data: a posing-table row), and
* **2b — loss-operator realization** (the method's concrete assembly),

lets :math:`2a \circ 2b \circ 3 \circ 4` compose cleanly across every
family. The key consequence:
:class:`~orpheus.numerics.iteration.KEigenvalue` (built from the
``(A, S, F)`` triple) is the
operator-triple **2b realization** — NOT a problem-type layer. Treating
the operator triple as a "problem type" was the conflation the
bifurcation removes.

**And why 2b bifurcated again (2b vs 2c), 2026-09-13.** The row above
read *"how the method assembles **and inverts** the concrete*
:math:`A_{\rm loss}` *object"* until the consumers campaign's step 2,
and that conjunction was two decisions welded into one clause.
*Assembling* :math:`A_{\rm loss}` is fixed by the problem: the leaves,
their signs, the carrier.  *Deciding which part of it to invert* is
fixed by the solver, and the same assembled object is legitimately
decomposed two ways — SN poses one :math:`A` and splits it either
Jacobi or boundary-Gauss-Seidel, which are not two posings but two
strategies.  Welded, the split showed up as a defect with a name: the
posed record advertised one :math:`M`/:math:`N` pair while the
Gauss-Seidel driver ran another, derived behind it
(:ref:`sn-splitting-is-a-strategy-value`).  Un-welding gives 2c its own
object — a value, with a law certifying it against the 2b object it was
minted from — and it is the same move, one level down, that separating
2a from 2b was: *a decision that varies while its neighbour is fixed
does not belong in its neighbour's layer*.

⚠ The architecture is still **four layers**, and every "Layer-3" /
"Layer-4" reference in this corpus still means what it did: 2c is a
sub-tier of the posing layer in exactly the sense 2a and 2b are, not a
renumbering.

**The variadic driver IS the posing/resolvent boundary made explicit.**
The Layer-3 SN resolvent
(:class:`~orpheus.numerics.iteration.SourceIteration` /
:class:`~orpheus.numerics.iteration.KrylovAcceleration`) is now
**problem-type-agnostic**: it consumes
:math:`\text{Driver}(A_{\rm resolvent},\,*\text{gains})` and never asks
which gain plays which posing role. *Which* leaves are gains is the
2a decision — for the SN k-row the gains are exactly the
:math:`A_{\rm loss}` couplings :math:`S` and :math:`B` (fission
:math:`F` is the eigen-operator :math:`M`, not a within-group gain; it
enters as :math:`q_{\rm ext}`). The retired fixed :math:`(A, S, F)`
triple had baked a 2a role distinction into the Layer-3 resolvent,
where it does not belong — the variadic generalisation pushes the
distinction back up to the posing layer (:ref:`bc-extraction-variadic-driver`).

**The invariant (Layer-4 sees only a fixed point).** Layer 4 consumes
the method-agnostic
:class:`~orpheus.numerics.eigenvalue.EigenvalueSolver` boundary — a
normalized-source fixed-point procedure with exactly these moves:
build the eigen-source from the current flux, solve the resolvent,
renormalize to unit production rate, estimate the dominant eigenvalue,
test convergence. It never sees SN sweeps, CP matrices,
:class:`~orpheus.transport.timed_full_field.TimedFullField` carriers,
or angular state — those live at Layers 1–3, *below* the boundary. This
is the abstraction that makes a new problem type a posing-row addition
rather than an engine rewrite.


.. _the-problem-hub:

The hub — the one object that owns what a Problem poses
--------------------------------------------------------

A **Problem** is the question its generating data fixes: the materials,
the geometry, the mesh, the state fields and the method's own choices,
committed stage by stage until every axis of phase space is resolved
(the posing filtration, :ref:`architecture-conceptual-view`). A **hub**
is the object that realises a Problem in the code: the one place where
everything the Problem determines, and a solve or a domain operation
later consumes, lives. It owns the Problem's **spaces**, its **fields**
and its **bound operators** (:ref:`bound-operator`), and its last step is
the **operator pencil** :math:`(A, F)` of the next section. This section
is the corpus's one definition of the word, and the word is
method-agnostic: the S\ :sub:`N` sub-book, the infinite-medium page and
the diffusion page each describe one realisation of it.

**Three realisations, and no shared type yet.**

.. list-table:: The hubs in the tree
   :header-rows: 1
   :widths: 22 26 52

   * - Hub
     - Generating data
     - What it owns
   * - :class:`~orpheus.sn.problem.SNProblem`
     - a material mesh, plus the quadrature, the spatial scheme, the
       angular closure, the retained scattering order and the boundary
       laws
     - the bulk, trial, trace and full-field spaces and the moment space
       of the angular frame; :math:`\sigma` as a datum
       (:ref:`sn-sigma-is-a-problem-datum`); the posed within-group
       record ``system``; the Problem's one fission operator
       (:ref:`sn-one-fission-per-problem`); the pencil, the eigen posing
       and ``source_posing(q)`` (:ref:`sn-the-problem-poses-its-pencil`);
       the loss-kernel gauge; the identity keys
   * - :class:`~orpheus.diffusion.augmented_mesh.DiffusionMesh`
     - a material mesh plus the boundary declarations
     - the scalar trace space, the realised albedo laws and the
       full-field space; it mints neither a pencil nor a posing, and the
       diffusion solver assembles its loss, its fission and an exact
       resolvent itself (recorded in the conceptual view's debt list)
   * - :class:`~orpheus.homogeneous.solver.HomogeneousProblem`
     - one :class:`~orpheus.data.macro_xs.mixture.Mixture`
     - the pose (the energy axis tensored with the quotient point), the
       material and cross-section fields born on it, the bound operators
       (collision, isotropic transfer, the loss :math:`C - K_{\rm iso}`
       and the production dyad), the pencil and the eigen posing, and the
       reaction-rate co-vectors

`[M]` 2026-09-22, by AST over the three class bodies and a runtime walk
of each class's MRO (``scratch/_definitions/hub_probe.py``,
``scratch/_definitions/round2/hub_mro_probe.py``): ``SNProblem`` defines 17
``cached_property`` members, two of which override the inherited
identity keys, and keeps 3 of the 5 it inherits from
:class:`~orpheus.transport.mesh.material_mesh.MaterialMesh`, 20 in all;
``DiffusionMesh`` defines 1 and inherits the 5, 6 in all; and
``HomogeneousProblem`` defines 18 and has no base. ``pencil``
and ``eigen_posing`` are defined on 2 of the 3 hubs and ``source_posing``
on 1. There is no ``Problem`` base class or protocol:
:class:`~orpheus.transport.method.TransportMethod` covers the two
material-mesh hubs, and only for boundary-law resolution, and the
homogeneous hub lives in its solver's module until the Problem is carved
out with a thin solver beside it (the debt list of
:ref:`architecture-conceptual-view`).

**What makes an object a hub rather than a helper.** Three properties,
each the answer to a defect the tree had:

#. **It owns; it does not merely mint.** Every consumed object is a
   per-instance ``cached_property``: minted once from the generating data
   and then ``is``-identical on every read, so "the same object" means
   ``is`` within the owner. A free function or a classmethod that mints
   the same object is a helper, and a helper re-creates the seam the hub
   closes, where each consumer re-derives its space and two derivations
   can disagree: the S\ :sub:`N` angular moment space had eight homes
   until #429 tracker 2.5 (2026-09-02), seven production mints beside the
   frame that already carried it (:ref:`frame-moment-space-single-home`).
#. **It is a save state.** Operators are **posed** on the hub and compute
   from their own fields thereafter, so an operator already built cannot
   change its discretisation because someone rebound a hub attribute
   underneath it (:ref:`sn-p49b-operator-poses-with-closures`). What a
   save state holds is the answer side: the posed objects. A cost-side
   cache does not belong on it. The 1-D scan's :math:`\sigma`-bound
   collision table was memoised on the hub and read back with no
   :math:`\sigma` check, so a second :math:`\sigma` marched the first
   one's table (ERR-085); it now binds :math:`\sigma` once, at the
   operator that owns it (:ref:`sn-sigma-bound-once-at-the-operator`).
   Likewise the splitting :math:`A = M - N` and the resolvent are the
   Strategy's, not the hub's (:ref:`sn-splitting-is-a-strategy-value`).
#. **Its identity is the content of its generating data.** Two hubs built
   from equal data compare equal and hash equal whatever objects they
   were built from (ruling R-cc3, 2026-09-12). A second, coarser key,
   ``same_phase_space``, answers whether two hubs realise the same
   discrete phase space, which is the condition for pairing fields from
   two solutions (ruling R-cc8, the same day). Both replaced a predicate
   that compared constituent objects by ``is``, which paired every two
   3-D problems (``None is None``) and refused two same-data
   ``from_axes`` builds at :math:`d \le 2` (#459).

**Its last step is the pencil.** The pair :math:`(A, F)` on one space is
the terminal object a hub mints, and the two questions of the next
section are typed on it. The hub holds no inverse and no resolvent,
because how the pencil is inverted is the Strategy's choice.

**The ruling that names the concept** (the user, 2026-09-08, ruling
R-c1 of the CS4c coda, verbatim): *"The homogeneous
problem needs a hub, just like the function SNMesh (future SNProblem)
currently fulfills, to act as the place the consumed objects live (and a
save state). This might go into the homogeneous solver at the moment, but
the long-term solution is probably to carve the solver to create the
HomogeneousProblem object (and save state), leaving a thin solver that
outputs an Homogeneous solution or whatever we decide that takes the
problem and solves it."* ``SNMesh`` became
:class:`~orpheus.sn.problem.SNProblem` at #412 (2026-09-18), whose title
records the same reading: the class was a misnomer, "the SN save-state /
data hub, not a mesh".

.. _the-operator-pencil:

The pencil and the posings — layers 1 and 2 as objects
-------------------------------------------------------

The four-tier table above is an *architecture*: until 2026-09-13 layers 1
and 2 were a **discipline** that call sites followed, not objects a type
could hold.  A Problem's leaves were assembled into a loss operator, a
fission operator was minted somewhere else, and the fact that the two
form a **pair** — that this is what an eigenvalue problem *is* — lived
only in the prose of this page and in the argument order of
:class:`~orpheus.numerics.iteration.KEigenvalue`.

The consumers campaign's step 2 reified them, in two layers and three
types, with **zero** ``Optional`` fields:

* **Layer 1 — the pencil.**  :class:`~orpheus.numerics.pencil.OperatorPencil`
  (:mod:`orpheus.numerics.pencil`) is the pair :math:`(A, M)` on ONE
  space, and nothing else: no physics, no inverse, no resolvent method.
* **Layer 2 — the posing.**  :class:`~orpheus.numerics.posing.EigenPosing`
  and :class:`~orpheus.numerics.posing.SourcePosing`
  (:mod:`orpheus.numerics.posing`) are the two **questions** one can ask —
  *find the spectrum* and *solve for this source*.

A Problem's LAST step is its layer-1 object, and its layer-2 members are
the questions its own generating data fixes.  The S\ :sub:`N` hub poses
:attr:`SNProblem.pencil <orpheus.sn.problem.SNProblem.pencil>` over
its own record and
:attr:`SNProblem.eigen_posing <orpheus.sn.problem.SNProblem.eigen_posing>`
over that pencil; the infinite-medium hub poses
:attr:`HomogeneousProblem.pencil <orpheus.homogeneous.solver.HomogeneousProblem.pencil>`
and
:attr:`HomogeneousProblem.eigen_posing <orpheus.homogeneous.solver.HomogeneousProblem.eigen_posing>`
over its two dense operators — **two hubs, one type**, which is the
whole point of putting the type in :mod:`orpheus.numerics` rather than in
either method's package.

What a source-driven system IS, as a pencil
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The affine system :math:`A\,\psi = q`, with :math:`A \in
\operatorname{Hom}(V,V)` and :math:`q \in V`.  Read as a pencil it is the
**zero-parameter** case: the family is the constant map
:math:`\mathcal{A} \equiv A`, and the parameter set is a single point.

Its unknown is a **coset**, not a ray: if :math:`\psi_0` solves the
system then so does every member of :math:`\psi_0 + \ker A`, and
well-posedness is the **Fredholm alternative**, whose two kernels govern
two different halves.

* :math:`\ker A` governs **uniqueness** — the gauge.  ORPHEUS computes
  it, because this kernel is not hypothetical: the all-reflective
  diamond-difference box is exactly singular, ``[M]``
  :math:`\dim\ker A = 12` at :math:`d = 2` on a level-symmetric
  :math:`S_4` with two groups.  The gauge ships
  (:ref:`sn-loss-kernel-gauge`) and the solver applies it to the
  returned iterate.
* :math:`\ker A^{\dagger}` governs **solvability** — a solution exists
  only when :math:`q \in \operatorname{range} A = (\ker
  A^{\dagger})^{\perp}`.  This half is **absent**: nothing in the tree
  computes :math:`\ker A^{\dagger}` and nothing tests :math:`q` against
  it.  On an all-reflective box with :math:`\Sigma_a = 0` and
  :math:`\Sigma_{2n} = 0` the condition collapses to :math:`\langle 1_g,
  q\rangle = 0` — so a net source with no sink has **no** steady
  solution, and a Problem could refuse it at posing time instead of
  exhausting an iteration budget.  ``admits(q)`` is a named follow-up,
  not a shipped verb.

Two further properties are the source kind's alone.  The equation is
inhomogeneous, so solutions **superpose in** :math:`q`.  And its adjoint
is **unary**: :math:`A^{\dagger}\psi^{\dagger} = R` needs a **detector**
:math:`R`, which is extra data the generating data does not carry —
which is why
:meth:`SourcePosing.H <orpheus.numerics.posing.SourcePosing.H>` takes an
argument and
:func:`~orpheus.sn.solver.solve_sn_adjoint_fixed_source` takes its own
:math:`q^{*}`.

What an eigenvalue system IS, as a pencil
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The homogeneous system :math:`A\,\psi = \mu\,M\,\psi`.  The object here
is genuinely the **pair** :math:`(A, M)` — neither operator alone is the
problem — and the family it generates is the **degree-1 operator
pencil**

.. (vv-status rationale) The definition of the pencil family — what the
   OperatorPencil type IS.  Structural / representational: a definitional
   identity of a numerics type, not a solver claim.  Its verifiable
   content is the type's own foundation suite
   (tests/gates/numerics/test_pencil.py: at(0) is the lhs object, at(σ) is the
   affine combination bit-identically in matrix form, .H is the pair of
   adjoints on the counting pose AND G⁻¹(A − σF)ᵀG on a weighted one-axis
   space whose Gram is not a scalar).  The closed form k_inf ==
   trace(A⁻¹F) is not a row of this suite: the k_inf pin is
   tests/gates/homogeneous/test_kinf_exact_reference.py
   (test_kinf_is_the_exact_eigenvalue_within_the_derived_bound), the
   homogeneous k_inf against its exact rational value, which a 1e-12
   relative offset on k_inf reddens in 8 of 8 cases.  A trace row against
   kinf_and_spectrum_homogeneous was retired as dominated (History, layer
   DAG Phase 2): of the three battery arms that reddened its 3 ids (that
   offset, a transposed as_matrix, an ends check that always refuses),
   the first reddens the exact-reference row and the other two redden
   surviving numerics law rows (the layer DAG Phase 2 spec's
   battery/table.txt).
.. vv-status: pencil-family documented

.. math::
   :label: pencil-family

   \mathcal{A}(\sigma) \;=\; A \;-\; \sigma\,M ,
   \qquad \sigma \in \Lambda .

:eq:`pencil-family` is a **map**, where :eq:`eigen-standard-form` is an
**equation**: the eigenproblem is the question *for which* :math:`\mu` is
:math:`\mathcal{A}(\mu)` singular, and the spectrum is exactly the set of
**poles of the resolvent** :math:`R(\sigma) =
\mathcal{A}(\sigma)^{-1}`.  The pencil is **regular** iff
:math:`\det(A - \mu M) \not\equiv 0`; the transport pencils are, because
:math:`\mathcal{A}(0) = A` is the very operator the sweep inverts, which
is the sufficient condition (the invertibility of ``at(0)``), which the
pencil once certified through an accessor, ``is_regular``, since retired.

The consequence that matters numerically is **Weierstrass–Kronecker**:
when :math:`M` is rank-deficient the pencil has exactly
:math:`\operatorname{rank} M` **finite** eigenvalues, the rest being
infinite.  So the k-problem is not an :math:`n`-dimensional eigenproblem
at all — it is an :math:`r`-dimensional one on :math:`\operatorname{range}
F`, and the rank of ``rhs`` reports
:math:`r` (an accessor, ``rhs_rank``, read it until it was retired).  Measured on the shipped 0-D fixtures: :math:`r = 1` for every
group count of the fissile ``A`` family (the energy dyad :math:`|\chi\rangle
\langle\nu\Sigma_f|` is rank one) and :math:`r = 0` for ``B``/``C``/``D``,
which carry no :math:`\nu\Sigma_f`.  The rank law itself (``rhs_rank`` counts the finite spectrum, gated over
8 cases of ranks 0, 1 and 2 on numerics data, a rank-2 pencil included) was
retired with its accessor in W0 (2026-11-20): no production consumer read it,
and the rank of the dense ``rhs`` is one ``numpy`` call where a test wants it.
The rank-one case has a closed form,

.. math::

   k_\infty \;=\; \operatorname{tr}\!\bigl(A^{-1}F\bigr)
   \;=\; \langle \nu\Sigma_f,\; A^{-1}\chi\rangle ,

which agrees with
:func:`~orpheus.derivations.common.eigenvalue.kinf_and_spectrum_homogeneous`
bit for bit at 1g and 2g and to **one ulp** at 4g (``[M]`` at the
consumers campaign's step 2: absolute :math:`2.2\times10^{-16}` on
:math:`k_\infty = 1.4878`, relative :math:`1.5\times10^{-16}`).  The
pencil gate does not carry that comparison.  The :math:`k_\infty` pin is
``tests/gates/homogeneous/test_kinf_exact_reference.py::test_kinf_is_the_exact_eigenvalue_within_the_derived_bound``,
which holds the homogeneous :math:`k_\infty` to its exact rational value
within a derived forward-error bound (``[M]`` layer DAG Phase 2 spec:
:math:`k_\infty \times (1 + 10^{-12})` reddens it in 8 of 8 cases, and
a trace row pinned at ``rtol=1e-13`` in 3 of 3).  On a
meshed S\ :sub:`N` Problem the same query is the
count of **fissile cells**: ``[M]`` the seedless two-region slab anchor
(four fuel cells of mixture ``A``, four of the non-fissile ``B``, 160
degrees of freedom) read ``4`` as the finite-eigenvalue count of the pencil (the accessor ``rhs_rank`` is retired).

The eigenvalue kind's remaining properties mirror the source kind's point
for point.  Its unknown is a **ray** — Krein–Rutman gives a unique
eigenvector in the positive cone, up to scale — plus a scalar, so the
problem is scale-invariant and a **normalization gauge** is a choice
somebody has to record.  And its adjoint is **nullary**: the adjoint
pencil :math:`(A^{\dagger}, M^{\dagger})` shares the spectrum, so
:math:`k^{\dagger} = k` and
:meth:`EigenPosing.H <orpheus.numerics.posing.EigenPosing.H>` takes no
argument at all.

What the two share, and where they part
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

They share more than the difference suggests, which is why one layer-1
type serves both: one carrier space :math:`V` with one metric :math:`G`
and one positive cone :math:`K`; one factor set; a family
:math:`\mathcal{A}(\sigma)` **affine** in :math:`\sigma`; an adjoint
determined by :math:`(\mathcal{A}, G)` alone; a residual; and **one**
balance functional.  One resolvent consumes both.

.. list-table:: The two kinds, axis by axis
   :header-rows: 1
   :widths: 22 39 39

   * - axis
     - source-driven
     - eigenvalue
   * - the unknown
     - a coset :math:`\psi_0 + \ker A`
     - a ray in :math:`\mathbb{P}(K)`, plus a scalar
   * - the second datum
     - a **vector** :math:`q \in V`
     - an **operator** :math:`M \in \operatorname{Hom}(V,V)`
   * - the parameter's role
     - :math:`\sigma` is an INPUT (chosen)
     - :math:`\mu` is an OUTPUT (sought)
   * - the equation
     - inhomogeneous — superposition in :math:`q`
     - homogeneous — scale-invariant
   * - well-posedness
     - :math:`q \perp \ker A^{\dagger}`, plus :math:`\dim \ker A`
     - regularity, plus Krein–Rutman
   * - the adjoint
     - UNARY — needs a detector
     - NULLARY — :math:`k^{\dagger} = k`
   * - conditioning
     - :math:`\kappa(A)`
     - the dominance ratio
   * - normalization
     - none — fixed by :math:`q`
     - a GAUGE, which somebody must record
   * - what a Solution carries
     - :math:`\psi`, a residual, a gauge if :math:`\ker A \neq 0`
     - a ray, :math:`\lambda`, a gauge, a trajectory
   * - does :math:`\operatorname{rank} M` matter
     - no
     - yes — it IS the finite-spectrum count

The four cells, and why :math:`(M, q)` is a composition
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Presence of the second operator :math:`M` and presence of the source
:math:`q` are independent, so there are four cells — and they are **not**
exclusive, which is the fact the type shape has to survive.

.. list-table:: The :math:`(M?,\,q?)` cells
   :header-rows: 1
   :widths: 12 52 36

   * - cell
     - the object
     - what type
   * - (no, no)
     - :math:`A` alone — a
       :class:`~orpheus.numerics.operator.LinearOperator`, which already
       ships.  :math:`\ker A` is a **property** of that operator, not a
       problem kind
     - none needed
   * - (no, yes)
     - :math:`A\psi = q` —
       :class:`~orpheus.numerics.posing.SourcePosing`
     - layer 2
   * - (yes, no)
     - :math:`A\psi = \mu M\psi` —
       :class:`~orpheus.numerics.posing.EigenPosing` over an
       :class:`~orpheus.numerics.pencil.OperatorPencil`
     - layers 1 + 2
   * - (yes, yes)
     - ``SourcePosing(pencil.at(σ), q(σ))`` — the subcritical multiplying
       source at the physical :math:`\sigma = 1`; a Laplace/noise family
       is a PATH of such posings over ONE pencil
     - **a composition**, no new type

The fourth cell is the load-bearing one.  A subcritical multiplying
medium driven by a fixed source solves :math:`(A - F)\psi = q`, which is
:math:`\mathcal{A}(1)` handed to a source posing; the Laplace form
:math:`(A + sT)\hat\psi = \hat{q}(s) + T\psi_0` has both **and couples
them**, because its source is built out of :math:`M`.  A shape with three
independent fields :math:`(A, M, q)` cannot state that coupling.  A
composition over a **family** can.

⭐ **And since 2026-09-14 the fourth cell has a production witness**, so
the argument above is no longer only an argument.  S\ :sub:`N` poses it
through :meth:`SNProblem.source_posing
<orpheus.sn.problem.SNProblem.source_posing>` and solves it
through :func:`~orpheus.sn.solver.solve_sn_multiplying_source` — a fixed
source in a multiplying medium, lowered by lagging the production as one
more explicit gain.  Two properties of that entry are the cell's
argument, checked rather than asserted:

* the composition **is** the difference of the two posed operators:
  ``[M]`` ``SourcePosing(pencil.at(1), q).operator.apply(x)`` equals
  ``loss.apply(x) − production.apply(x)`` **bit-identically** on a
  randomly seeded coupled state (with a positive control asserting the
  state is non-trivial);
* its **admissibility is the pencil's spectrum**, not the operator's
  invertibility.  :math:`\mathcal{A}(1) = A - F` stays invertible past
  criticality and merely stops being positive: ``[M]`` on a 0-D
  two-group medium scaled to :math:`k_\infty = 0.75`,
  :math:`(A-F)^{-1}\mathbf{1} = [60, 70]`, and at
  :math:`k_\infty = 1.125` the same solve returns
  :math:`[-146.667, -136.667]` — a vector, and not a flux.  So the
  well-posedness condition of this cell is
  :math:`\rho(A^{-1}M) < 1`, which is a question about the *pencil*, and
  the driver answers it by solving the (yes, no) cell first.

That second property is why the cell is a composition and not a wider
type: what makes it well posed is a fact about :math:`(A, M)`, which the
layer-1 object already owns.  The full S\ :sub:`N` account —
the lowering, the convergence-claim check's re-posing, and the witness's six
rows — is :ref:`sn-subcritical-multiplying-source`.

Which cells the generating data occupies is the **Problem's** to decide;
which functional of the resolvent is computed within a cell — find the
poles, evaluate at a point, integrate on a contour — is the
**Strategy's**.  That boundary is what makes :math:`\alpha` and noise one
Problem with two Strategies (same cells) while :math:`k` and fixed-source
are two Problems (different cells).  ⛔ **Until step 3 the tree derived the kind
from the ANSWER** — ``keff is not None`` on the returned Solution — which
is one tier too late: a multiplying-source Solution was indistinguishable
from a pure-transport one by its data, and the eigen gauge was recorded
nowhere.  Step 3 closed that on 2026-09-17 — U1 at the numerics and
infinite-medium tiers, U2 on the S\ :sub:`N`
:class:`~orpheus.sn.solution.Solution` — so the kind is the posing's TYPE
carried inside the answer at every tier that has one
(:ref:`the-solution-outcome`).  ``is_eigenvalue()`` and
``is_fixed_source()`` are retired, not deprecated.

Why the two alternative shapes lost
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

**Shape (A) — one type with Optionals**, ``Pencil(lhs, rhs=None,
source=None)``, kind derived from presence.  ⛔ REFUTED: at least four
verbs change meaning or arity per cell.  ``at(σ)`` is a lie when there is
no ``rhs``; ``residual`` is unary for a source and binary for an
eigenproblem; the solution-set TYPE is a coset in one cell and a ray in
another; and ``.H`` is nullary in one and unary in the other.  That is
stringly-typed dispatch wearing ``None`` — and the tree carried a
**measured instance of exactly this defect** to learn from
(``ProblemSpec(external_source: … | None, is_eigenvalue: bool)`` in
:mod:`orpheus.derivations.common.continuous_reference`, inconsistently
spellable at 22 sites across 9 files — until step 3 U7 of the consumers
campaign, 2026-09-17, deleted the ``external_source`` half, which ``[M]``
0 of its 19 writers had ever populated; ``is_eigenvalue: bool`` remains
as the kind-by-value half, its retype to a two-record kind being #418's).
Its two degenerate cells also
re-mint types that already exist: with ``rhs=None`` it is a
:class:`~orpheus.numerics.operator.LinearOperator`, and with
``source=None`` it is the pencil.

**Shape (C) — two unrelated types**, one per kind, no shared layer.
⛔ REFUTED: it cannot express the :math:`(M, q)` cell without a third
hand-rolled type, because it has no family to evaluate at
:math:`\sigma`.  Shape (B)'s fourth cell is a composition precisely
because layer 1 exists.

**And the near miss — one layer-2 type per kind holding the pair
directly, with no layer 1.**  ⛔ REFUTED by the subcritical source and by
noise: both need :math:`\mathcal{A}(\sigma)` without being
eigenproblems.

.. note:: **Retraction in place — the R-cc7 realization is WITHDRAWN
   (2026-09-13).**

   An earlier ruling of this campaign (R-cc7, adopted from an attack
   memo) said *one Problem class per method, one terminal-object TYPE*,
   and **realized** that as shape (A): ``LinearPencil(A, M=None, q=None)``
   with :math:`\Lambda` and the kind derived from presence.  The
   realization is withdrawn on two grounds.  Its supporting evidence —
   *"all four cells are occupied, so one type must hold all four"* —
   mis-classified :math:`\ker A` as a problem KIND when it is a property
   of an operator, so the (no, no) cell was never a fourth object; and
   its verbs change meaning per cell, as above.

   The ruling's **intent survives intact** in shape (B): one Problem
   class per method, the pencil as the Problem's last step, and
   kind-typed Solutions.  What changed is only the realization — from
   one type with two ``Optional``\ s to three types with none.  The
   earlier text is kept rather than deleted, because a future session
   reading *"one terminal-object type"* needs to find out **why** the
   obvious realization of it was a trap.

   A second naming ruling is reconciled the same way: the 2026-08-19
   ``GeneralizedEigenPencil`` name over-commits to the eigen kind for an
   object the source and noise cells also use, so it maps onto the PAIR
   :class:`~orpheus.numerics.pencil.OperatorPencil` +
   :class:`~orpheus.numerics.posing.EigenPosing` rather than being
   dropped.

The degree contract
~~~~~~~~~~~~~~~~~~~~

:eq:`pencil-family` is **affine** in :math:`\sigma`, and the type says so
in its own docstring rather than leaving it as an assumption a later
problem silently breaks.  Three checkable consequences:

* :meth:`at(0) <orpheus.numerics.pencil.OperatorPencil.at>` returns the
  ``lhs`` **object itself**, by identity — not a rebuilt copy.  The
  algebra absorbs the zero (:eq:`combination-zero-and-unit`), so
  ``lhs - 0 * rhs`` EQUALS ``lhs`` as a combination; but when ``lhs`` is a
  combination of several terms, the normalising constructor rebuilds it
  from its terms, and the result is equal without being the same object.
  The :math:`\sigma = 0` branch keeps it the same object, which is what
  the identity gate pins.
* :math:`\mathcal{A}(\sigma)` is the affine combination
  :math:`A - \sigma M` — ``[M]`` ``array_equal``, :math:`\max|\Delta| =
  0` in matrix form at :math:`\sigma \in \{0.5,\, 1,\, 1.875,\, 2\}`.
* The increment is the **whole** of the parameter dependence:

  .. (vv-status rationale) The affine-increment identity — the degree-1
     contract's checkable form.  Structural: a definitional property of
     the OperatorPencil type.  Its verifiable content is the foundation
     row tests/gates/numerics/test_pencil.py::TestLawTheAffineFamily::
     test_law_the_increment_is_minus_tau_M (300 random draws, gated at
     8·eps·scale) plus the matrix-form bit-identity row beside it.
  .. vv-status: pencil-affine-increment documented

  .. math::
     :label: pencil-affine-increment

     \mathcal{A}(\sigma + \tau) \;-\; \mathcal{A}(\sigma)
     \;=\; -\,\tau\,M
     \qquad\text{for all }\sigma,\tau .

  ⚠ In **matrix** form this is bit-identical; in **applied** form it is
  not, and the gate says so rather than pretending otherwise.  ``[M]``
  144 of 200 random draws differ in the last bits — the two sides
  associate their sums differently — with a draw-stable bound of
  :math:`9.470\times10^{-16}` over 300 draws, about :math:`4.3\,\epsilon`.
  The row is therefore gated at :math:`8\,\epsilon\cdot\text{scale}`, not
  at ``array_equal``: a bit claim there would be a property of the seed,
  not of the identity.

**Where the contract ends.**  A delayed-neutron :math:`\alpha`
eigenproblem is **rational** in :math:`\alpha`, not affine — the
precursor groups contribute terms :math:`\propto \lambda_i/(\alpha +
\lambda_i)`.  It is therefore NOT a degree-1 pencil, and the honest
answer is a ``linearize()`` seam (a companion pencil on an enlarged
space carrying the precursor concentrations), never a silent assumption
that :meth:`~orpheus.numerics.pencil.OperatorPencil.at` is enough.  The
prompt-:math:`\alpha` problem, by contrast, IS degree 1: it is
:math:`(A, T)` with :math:`T = 1/v` and the map :math:`\alpha = -1/\mu`
(:math:`\mu` the eigenvalue of :math:`A^{-1}T`, as in the posing table
below; in the pencil's own eigenvalue :math:`\lambda = 1/\mu` the same
α is :math:`-\lambda`, which is what
:data:`~orpheus.numerics.posing.ALPHA_MAP` reads, ERR-089), which is
exactly the α-row of the posing table below and is why
:data:`~orpheus.numerics.posing.ALPHA_MAP` is already written even though
no solver consumes it yet.

.. _eigen-resolvent-is-the-strategys:

No inverse: the resolvent is the Strategy's composition
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

:class:`~orpheus.numerics.pencil.OperatorPencil` has **no** ``inverse``
and **no** ``resolvent`` method, deliberately.  Inverting is Layer 3 of
the table above, and *how* it is done is the most method-specific choice
in the codebase:

* S\ :sub:`N` never forms :math:`A^{-1}`.  It splits the Problem's
  factors into a :class:`~orpheus.sn.splitting.Splitting` and iterates
  :math:`M^{-1}` — the transport sweep — against the lagged gains
  (:ref:`sn-splitting-is-a-strategy-value`).
* Diffusion and the infinite medium form
  ``MatrixInverseOperator(pencil.at(σ))``: one eager LU at construction,
  materialized through the operator's own ``as_matrix``.  ⛔ Never
  ``A.inverse()`` — and note that **every** ``at(σ)`` invalidates a
  factorization the Strategy is holding, which is precisely the kind of
  staleness a Problem-side ``resolvent`` property would hide.
* CP inverts its monolithic matrix directly; its pencil is the pair
  :math:`(I - K,\, F)` over two **opaque** operators, which the
  constructor admits because it reaches for no ``.factors`` and compares
  only the ends an operand actually declares.

⚠ **And one method is exempt.**  Monte Carlo cannot consume a pencil at
all: it samples the Neumann series of the transport kernel and holds no
operator pair to pose.  This is stated rather than papered over — "the
problem expressed as a pencil" is a claim with a scope, and MC is outside
it.

⛔ A limit of the SN arm worth knowing before writing a gate: ``[M]``
:meth:`at(σ) <orpheus.numerics.pencil.OperatorPencil.at>`\ ``.as_matrix()``
**raises** on the S\ :sub:`N` composite —
``TypeError: CoupledOperator.apply: the block matvec is the only spelling
— expected a CoupledField …``, because ``OperatorSum.as_matrix`` probes
with bare arrays and the block operator refuses them.  The matrix-form
laws of :eq:`pencil-affine-increment` are therefore **0-D-only**; the
S\ :sub:`N` arm is gated by the ends law, the architectural chain gate,
and the reciprocity suite instead.

The ends law, and what it refuses
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A pencil is a pair of operators **on one space**, so the constructor
compares domain and codomain and refuses a mismatched pair.  Ends an
operator does not declare (``None``) are not compared — that is the
opaque-pair admission above, granted on the caller's word and said in the
docstring rather than spelled as a flag.

The witness is the defect the campaign removed.  Before step 2, S\
:sub:`N`'s forward :math:`F` lived on the hub's bulk space while the
loss lived on the coupled space, so there was no pair to construct:
``[M]`` ``OperatorPencil(record.loss, hub.fission)`` raises the ends law,
and the two spaces have **equal shape** (both ``(160,)`` on the slab
anchor) — a shape-keyed check would have admitted it.  The posed pair
``(loss, production)`` is admitted, because
:attr:`~orpheus.sn.coupled_system.WithinGroupSystem.production` is the
same :math:`F` posed on the loss's own carrier
(:ref:`sn-one-fission-per-problem`).

One balance functional
~~~~~~~~~~~~~~~~~~~~~~~~

Both kinds evaluate the same thing.  Write

.. (vv-status rationale) The balance functional shared by both posing
   kinds.  Structural / representational: it names which functional the
   two layer-2 types single-source, not a solver claim.  Its verifiable
   content is the foundation row
   tests/gates/numerics/test_posing.py::TestLawTheEigenPosing::
   test_law_the_balance_functional_is_ONE_functional (the eigen and
   source spellings agree bit-identically) together with the
   Rayleigh-at-the-exact-eigenpair row; the physical k claim itself is
   anchored by the homogeneous closed form, not here.
.. vv-status: posing-balance-functional documented

.. math::
   :label: posing-balance-functional

   \beta(\psi, \lambda) \;=\;
   \bigl\langle w,\; \mathcal{A}(\mu(\lambda))\,\psi - q \bigr\rangle .

The **eigen** kind SOLVES :math:`\beta = 0` for :math:`\lambda` — that is
what a Rayleigh quotient is, and
:meth:`~orpheus.numerics.posing.EigenPosing.rayleigh` with the constant
weight :math:`w = 1` is exactly that member.  The **source** kind
EVALUATES it, and the number is the exit balance defect.  Until step 2
those were two bodies in two files; they are one functional now, and the
gate that says so compares the eigen spelling against the source spelling
on the same input and requires them **bit-identical**.

Since 2026-09-14 that member is also the **operator-tier estimator**:
:meth:`KEigenvalue.compute_keff
<orpheus.numerics.iteration.KEigenvalue.compute_keff>` is
``posing.rayleigh(ψ, w=1)``
and nothing else, so the number the power iteration converges on is
literally :eq:`posing-balance-functional`'s zero rather than a
hand-spelled ratio that agrees with it.  Two implementation facts had to
be designed in for that to be a *bit-identical* fold rather than an
approximate one, and both are properties of IEEE-754 rather than of the
algebra:

* **the pairing reduces with** :func:`numpy.sum`, **not a BLAS dot.**
  ``[M]`` on a 4096-entry vector ``np.vdot(1, y)`` = ``2047.5331122904424``
  and ``np.sum(1 * y)`` = ``2047.5331122904417`` — pairwise summation is
  not the dot product's accumulation order, and the coordinate sum is
  what the method-tier estimators take;
* **the spectral map states** :math:`\lambda` **as ONE division.**
  :attr:`SpectralMap.of_quotient
  <orpheus.numerics.posing.SpectralMap.of_quotient>` exists beside
  ``forward`` for exactly this: ``[M]`` ``1/(41/6)`` =
  ``0.14634146341463417`` while ``6/41`` = ``0.14634146341463414``, so
  ``forward(a / m)`` rounds twice where ``of_quotient(a, m) = m / a``
  rounds once.  A spectral map that only knew :math:`\mu \mapsto
  \lambda` could not express the difference.

.. important:: The numerics primitives take the weight **explicitly**.
   A method's volume-weighted member — S\ :sub:`N`'s
   :meth:`~orpheus.sn.solver.SNSolver.compute_keff`, which pairs with the
   space's own measure — is that same quotient with a different :math:`w`,
   and the relationship between them is a **reference-class agreement**,
   not one body called twice.

   ``[M]`` on a converged S\ :sub:`N` slab solve, ``rayleigh(ψ, w=1)`` and
   :meth:`~orpheus.sn.solver.SNSolver.compute_keff` differ by
   :math:`7.2\times10^{-10}` relative at the default tolerances and by
   :math:`6.6\times10^{-14}` when the outer count is raised — i.e. **the
   gap IS the convergence residual**.  They are one functional *at the
   solution*; on an un-converged iterate they are two different estimates
   and neither is wrong.  Reading that :math:`7.2\times10^{-10}` as a
   discrepancy would be a category error.

   ⚠ Those two figures are a **recorded** measurement, not a gated one —
   they come from the C3b verification design (§D.3 of its C3 delta), and
   this page is their only tracked carrier: the posing gate
   ``tests/gates/numerics/test_posing.py`` is posed on numerics data alone
   and does not restate them.  No row asserts
   them, precisely because a residual is a property of mesh × quadrature ×
   tolerance; what IS gated is the theorem underneath, that the Rayleigh
   quotient at the **exact** eigenpair equals the eigenvalue for *any*
   weight.  If you need the numbers, re-measure them with your own
   tolerances rather than quoting these.

Where the objects live, and what is gated
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The layer-1 and layer-2 types sit **below** the
:class:`~orpheus.numerics.eigenvalue.EigenvalueSolver` protocol boundary,
so adopting them costs that boundary nothing.  ``[M]`` the protocol
declares five members, and **three of them are meaningless without an**
``rhs`` — ``compute_fission_source``, ``compute_keff`` and
``measure_stopping_criteria`` all presuppose a production operator, while
only ``initial_flux_distribution`` and ``solve_fixed_source`` do not.
That is, incidentally, one more argument against shape (A): a
``rhs=None`` object would hand the boundary an operand for which most of
the protocol is undefined.

.. list-table:: The Problem-side members, per hub
   :header-rows: 1
   :widths: 30 32 38

   * - hub
     - member
     - what it holds
   * - :class:`~orpheus.sn.problem.SNProblem`
     - :attr:`~orpheus.sn.problem.SNProblem.system`
     - the posed record — ``(space, factors, loss, production)`` — built
       ONCE per hub through
       :func:`~orpheus.sn.coupled_system.build_within_group_system`, the
       builder's one call site
   * -
     - :attr:`~orpheus.sn.problem.SNProblem.pencil`
     - ``OperatorPencil(system.loss, system.production)``
   * -
     - :attr:`~orpheus.sn.problem.SNProblem.eigen_posing`
     - ``EigenPosing(pencil, K_MAP)``
   * - :class:`~orpheus.homogeneous.solver.HomogeneousProblem`
     - :attr:`~orpheus.homogeneous.solver.HomogeneousProblem.pencil`
     - ``OperatorPencil(loss, production)`` over the dense 0-D pair
   * -
     - :attr:`~orpheus.homogeneous.solver.HomogeneousProblem.eigen_posing`
     - ``EigenPosing(pencil, K_MAP)`` — the same type, the same map

The build-count claim is the one that moved.  ``[M]`` a counting spy on
:func:`~orpheus.sn.coupled_system.build_within_group_system` over one
forward eigenvalue solve read **the outer-iteration count** before this
step and reads **1** after it, on both inner solvers; the adjoint and
fixed-source paths already read 1, which is why the defect was invisible
from two of the three entry points.  The forward :math:`k` path is
**bit-identical** across the change — the escalated regression set is
unchanged, and ``[M]`` the anchors' slab reads
:math:`k = 0.4351952142580926` before and after.

The gates, and what each one can see:

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - gate
     - what it pins
   * - ``tests/gates/numerics/test_pencil.py``
     - on a pencil built from numerics objects alone
       (``tests/gates/numerics/_energy_pencil.py``, the energy axis with
       no S\ :sub:`N` or homogeneous object): the ends law (both the
       coarse and the **sharp** equal-shape pair), ``at(0) is lhs``, the
       affine combination, the affine increment, ``.H`` as the pair of
       adjoints, ``.H`` reading the metric on a weighted space
       (``test_law_H_reads_the_metric_on_a_weighted_space``:
       :math:`\mathcal{A}(1)^{\dagger} = G^{-1}(A - F)^{\mathsf T}G \ne
       (A - F)^{\mathsf T}` on a non-scalar diagonal Gram), and the opaque (CP-shaped) pair.
       The closed-form :math:`k_\infty` pin is
       ``tests/gates/homogeneous/test_kinf_exact_reference.py``; the hub
       identity ``hub.pencil.lhs is hub.system.loss`` is the S\ :sub:`N`
       row below
   * - ``tests/gates/numerics/test_posing.py``
     - the Rayleigh quotient at the **exact** eigenpair with two weights
       (a theorem at the solution, not a tolerance), the vanishing
       residual, ONE balance functional spelled two ways bit-identically,
       and the adjoint **arity** pair (nullary vs unary)
   * - ``tests/gates/sn/architecture/test_posing.py``
     - AC-a — no Strategy token (``inner_solver``, ``inner_schedule``,
       ``max_iter``, ``tol``, …) appears on any callable of the chain
       ``SNProblem(...) → .system → .pencil → .eigen_posing``, over a chain
       held as an explicit LIST of nine callables so a rename cannot
       silently empty the loop; plus the identity half — two content-equal
       hubs pose equal records, and each hub's members are its own; and
       the coupled state's space (``TestLawTheCoupledStateKnowsItsSpace``):
       a source lives on the pencil's domain on a slab and on a carrying
       sphere, and a source from another hub is refused at the posing
   * - ``tests/gates/numerics/test_estimators_as_functionals.py``
     - (since 2026-09-14) that
       :meth:`~orpheus.numerics.iteration.KEigenvalue.compute_keff` **is**
       the pencil's own spelling :math:`\sum(F\psi)/\sum((A-S)\psi)`,
       bit-for-bit against the formula recomputed inline, plus the
       ``S = ZeroOperator`` row — which is bit-identical to the retired
       association **by construction**, there being nothing to
       re-associate when :math:`\sum(S\psi) = 0`
   * - ``tests/gates/sn/solve/test_subcritical_multiplying_source.py``
     - (since 2026-09-14) the :math:`(M, q)` cell in production — the
       composition law ``SourcePosing(pencil.at(1), q).operator`` ≡
       ``loss − production`` bit-identically on a seeded coupled state,
       the 0-D closed form with its sign flip, the cone-monotonicity leg
       against the pure-transport solve, and the supercritical refusal

⚠ Two declared blindnesses travel with these rows, both worth reading
before trusting a green.  The 0-D pose is a rank-1 (point) spatial axis,
so every metric weight is a **scalar** and a scalar Gram commutes with
everything — the ``.H`` row there **cannot** see a metric error, and the
metric-loaded partner is the S\ :sub:`N` composite's reciprocity suite
(:ref:`g-adjoint`).  And the adjoint row is an **arity** gate, not an
adjoint-correctness gate: :math:`k^{\dagger} = k` puts the whole
factor-order family inside the shared spectrum's stabiliser
(``vv-principles`` Mode 12), so a value row there could not catch it.

.. note:: **What the FIRST commit did not land — and what the second
   one did.**

   This note read *"What this commit did NOT land"* and listed four
   pieces of the design as written-but-not-shipped, so a reader would not
   go looking for them.  All four landed on 2026-09-14, in the same
   unit's second commit.  They are kept here, in the same order, because
   *which* of them needed its own commit and *why* is part of the design
   record.

   * :class:`~orpheus.numerics.iteration.KEigenvalue` **consumed the
     posing** from then on: ``KEigenvalue(posing, implicit, explicit, …)``
     (the operator pair became the Strategy's Green at package S4, so the
     signature is ``KEigenvalue(posing, green, …)``), with
     :meth:`~orpheus.numerics.iteration.KEigenvalue.compute_keff` =
     ``posing.rayleigh(ψ, w=1)`` and the other two estimators reading
     ``posing.pencil.rhs``.  It needed its own commit for the reason the
     deferral gave: the estimator's arithmetic changes, because
     :math:`\sum(A\psi) - \sum(S\psi) \neq \sum((A-S)\psi)` in
     floating point (``[M]`` 1 of 40 draws bit-identical).  ``[M]`` the
     measured consequence on the path that carries it — the adjoint
     :math:`k` on the anchors' two-group slab — is a drift of
     :math:`1.22\times10^{-15}` absolute, about 5 ulp, with
     :math:`|k^\dagger - k|` unmoved at ``4.15e-12``
     (:ref:`sn-the-pencil-reaches-production`).
   * ``source_posing(q)`` **is** a hub member, and it poses
     ``pencil.at(1)`` **always** — on a non-fissile hub the production is
     the zero dyad, so that member is the pure transport operator in
     value and no discrimination on the datum is needed.
   * The subcritical multiplying source **is** built
     (:func:`~orpheus.sn.solver.solve_sn_multiplying_source`), so the
     four-cell table now reads *four cells ship*; the composition law and
     the 0-D closed form are quoted at the table itself.
   * The collision cache no longer stashes itself on the hub.  The
     resolution was **not** the re-homing this note predicted: σ became a
     **bound stratum** the walk consumes, so a walk cannot be handed a
     second σ at all
     (:ref:`sn-sigma-bound-once-at-the-operator`).  ⭐ Worth keeping as
     written: the *defect* was correctly identified here and the
     *mechanism* was not, which is the usual split.


.. _the-solution-outcome:

What a solve RETURNS — the outcome, the gauge, the exit report
----------------------------------------------------------------

Everything above is about the **question**.  This section is about the
**answer**, and it exists because an answer is not one object: a converged
solve produces a state, a claim about that state, a *choice* nobody had
written down, and a bundle of things that were measured on the way out.
The consumers campaign's step 3 gives each of those a type, and the chain
they form is

.. math::

   \text{Problem} \;\longrightarrow\; \text{pencil}
   \;\longrightarrow\; \text{posing}
   \;\xrightarrow{\ \text{Strategy}\ }\;
   \text{outcome} \;+\; \text{exit report} \;+\; \text{record}
   \;\longrightarrow\; \text{Solution} .

⚠ **These are not a fifth architectural layer.**  The four-tier table
decomposes the *computation*; the outcome, the gauge and the exit report
are what the Layer-4 algorithm hands **back**.  The distinction is not
pedantry — it is what keeps "Layer 3" and "Layer 4" meaning in this
corpus exactly what they meant before, the same discipline the 2a/2b/2c
split needed (the ⚠ under the table).

⭐ **Landing status (2026-09-17).**  Both units are in.  U1 landed the
types and their first consumer: :mod:`orpheus.numerics.gauge`,
:mod:`orpheus.numerics.outcome`, the derived ``CoupledField.space``, and
:class:`~orpheus.homogeneous.solver.HomogeneousResult` carrying an
:class:`~orpheus.numerics.outcome.EigenOutcome`.  U2 landed the
S\ :sub:`N` :class:`~orpheus.sn.solution.Solution`'s own reshape — the
five members, the one mint for all five entries, the exit-report
evaluators, and the state stored whole — and its S\ :sub:`N`-side account
is :ref:`sn-solution-carries-its-posing`.  The realization subsection
below records what the S\ :sub:`N` tier actually produces for each member
of the sums this page defines, because a sum whose members have no
reachable producer is a branch nothing exercises.

The kind is the posing's TYPE, and fusion makes the rest unspellable
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Two outcomes, one per kind, each **fused** — the question, the state, the
kind's own answer and the gauge in ONE frozen value:

.. list-table:: The two outcomes (:mod:`orpheus.numerics.outcome`)
   :header-rows: 1
   :widths: 22 39 39

   * - member
     - :class:`~orpheus.numerics.outcome.EigenOutcome`
     - :class:`~orpheus.numerics.outcome.SourceOutcome`
   * - the question
     - ``posing: EigenPosing``
     - ``posing: SourcePosing``
   * - the state
     - ``state`` — the returned representative of the **ray**
     - ``state`` — the returned representative of the **coset**
   * - the kind's answer
     - ``lam`` (the physical eigenvalue) and ``trajectory``
     - — none; a source problem has no eigenvalue
   * - the gauge
     - ``gauge: ScaleGauge``
     - ``gauge: KernelGauge``
   * - the adjoint
     - ``adjoint_posing`` — NULLARY (:math:`k^{\dagger} = k`)
     - — absent; the dual needs a **detector**, so it stays the unary
       :meth:`SourcePosing.H <orpheus.numerics.posing.SourcePosing.H>`
   * - shared verbs
     - ``residual()``, ``balance(w)``, ``rayleigh(w)``, ``keff``,
       ``dominance_ratio()``
     - ``residual()``, ``balance(w)``

Both are ``Generic`` in the tree's deliberately **unbounded**
:data:`~orpheus.numerics.vector.Carrier` — numpy's stubs cannot prove
``ndarray ⊨ Vector``, and the 0-D family's state IS an ndarray column, so
a bound would statically reject the very carrier the first consumer uses.

**Why FUSED, and not a free triple.**  The obvious shape is one Solution
holding a kind-typed ``posing`` beside a free ``gauge`` and a free
``answer``.  ⛔ REFUTED: the cross-product is then *spellable*.  Four
pairings have no meaning, and a free triple can express all four —

* an eigen question beside a **kernel** gauge (a ray has no coset to fix);
* a source question beside a **λ** (there is no eigenvalue to carry);
* a source question beside a **scale** gauge (the coset is already fixed
  by :math:`q`; rescaling changes the equation);
* a state beside a question of the other kind.

Fusing them makes every one of those **unconstructible** rather than
merely refused, which is ``coding-elegance`` Pattern 4 in its strict
form: the type system, not a guard, is what says no.  What remains is one
refusal at the boundary — each outcome's ``__post_init__`` parses its
posing's type once (*parse, don't validate*), so the untyped path raises a
``TypeError`` naming the other outcome, and the field's annotation makes
the same mistake a static type error.  And the kind-specific verbs exist **only on the kind that
has them**: ``SourceOutcome.keff`` is an ``AttributeError`` — a type
error, not a ``None``.

**Why ONE generic Solution, and not two kind classes.**  The tempting
second move is a class per kind at the Solution tier too.  ⛔ REFUTED, and
the reason is measurable rather than aesthetic: **the verb set does not
vary by kind — the ROLE's does.**  ``homogenize``, ``condense`` and
``reaction_rate_density`` are the forward Solution's; ``importance`` is
the adjoint's; *both* kinds support all of them.  So the kind belongs in a
**type parameter** (``SolutionBase[O]``, with ``O`` the outcome) and the
role stays what it already is — two leaves, ``Solution`` and
``AdjointSolution`` (the #276 A5 role axis).  Two kinds × two roles would
be four classes carrying two copies of each role's verb set — the
duplication a type parameter costs nothing to avoid.  ``[M]`` that shape
is what shipped at U2: ``SolutionBase[O]`` with ``O`` a **constrained**
``TypeVar`` over exactly the two outcomes — constrained rather than
bounded so a ``Solution[Any]`` cannot smuggle a third kind in, and so a
type checker resolves ``sol.outcome.keff`` to a ``float`` on the eigen
kind and to an error on the source kind.

Three laws the eigen outcome enforces at construction, each closing a
specific leak:

#. **the kind parse** — the posing must be an
   :class:`~orpheus.numerics.posing.EigenPosing`;
#. **trajectory co-indexing** — ``trajectory[-1] == lam`` when the
   trajectory is non-empty, so the λ a consumer reads and the λ the
   trajectory ends on cannot disagree.  A direct solve records
   ``(lam,)``, not an empty tuple: one point IS the trajectory of a
   solve that took one step;
#. **the map guard** — ``keff`` raises unless the posing's spectral map is
   :data:`~orpheus.numerics.posing.K_MAP`.  Under
   :data:`~orpheus.numerics.posing.ALPHA_MAP` the same field is α and
   calling it ``keff`` would be a unit error, so the α problem lands as
   the *same type* with a different map rather than as a new one.

⚠ **A returned null that is a VALUE, not a leak.**
:meth:`~orpheus.numerics.outcome.EigenOutcome.dominance_ratio` returns
``None`` for a single-point trajectory.  That is not the nullable-float
discipline the exit report below retires: the ratio
:math:`|\lambda_n - \lambda_{n-1}|/|\lambda_{n-1}|` is **undefined** with
one point (and with a zero predecessor), where the exit's ``None``
used to mean five different *unmeasured* things.  Undefined-by-arity has
exactly one meaning, which is the test a nullable return has to pass.

⭐ **One residual sign across both kinds, since U1.**
:meth:`SourcePosing.residual
<orpheus.numerics.posing.SourcePosing.residual>` returns the LOSS-signed
:math:`A\psi - q`, matching the eigen kind's :math:`A\psi - \mu M\psi`
and the S\ :sub:`N` tier's own ``evaluate_residual`` and exit balance
projection (:ref:`sn-exit-balance-projection`).  ``[M]`` 2026-09-17, on a
two-region 2-group slab (``gauss_legendre(8)``, 8 cells, a seeded
non-solution :math:`\psi`): ``SourcePosing(pencil.at(0), q).residual(ψ)``
is ``np.array_equal`` to ``evaluate_residual(system, ψ, q)`` and **not**
to its negative, and ``balance(ψ, w=1)`` (``-172.4808989229954``) is
exactly the flat sum of that vector.

⛔ **Until step 3 U1 it returned** :math:`q - A\psi` — the sign twin of
the S\ :sub:`N` spelling, bit-exactly its negative on both arms — while
:meth:`~orpheus.numerics.posing.SourcePosing.balance` already reported
:math:`\langle w, A\psi - q\rangle`.  So one object shipped **two
conventions**, and the rule a reader had to carry was "never subtract or
compare a source residual against an eigen residual without normalising
the sign first".  The flip retires that rule rather than documenting it
(``coding-elegance`` Pattern 7 — one convention, at the source), and it
is what lets the exit report below read the posing's residual directly:
the evaluator and the typed full-system residual now agree with no sign
to remember.  The **scalar** :math:`\beta` of
:eq:`posing-balance-functional` was always one functional across both
kinds; it is the vectors that had needed care, and no longer do.

.. _the-gauge-section:

The gauge — the section that picked the representative
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Start from what a solve actually produces.  A converged solve does not
return *the* answer; it returns **one member of the answer's solution
set** :math:`S`, and for both kinds that set carries a group
:math:`\Gamma` acting **freely and transitively** on it — i.e. :math:`S`
is a :math:`\Gamma`-**torsor**: an affine copy of :math:`\Gamma` with no
distinguished origin.

.. list-table:: The two torsors
   :header-rows: 1
   :widths: 18 30 30 22

   * - kind
     - the solution set :math:`S`
     - the group :math:`\Gamma`
     - is it ever non-trivial?
   * - eigen
     - the ray :math:`\{c\,\psi : c > 0\}` in the positive cone
     - :math:`(\mathbb{R}_+, \times)`, with a :math:`\mathbb{Z}/2` sign
       leg on the dense engines
     - **always** — Krein–Rutman fixes the ray, never the scale
   * - source
     - the coset :math:`\psi_0 + \ker A`
     - :math:`(\ker A, +)`
     - whenever :math:`\ker A \neq 0` — ``[M]``
       :math:`\dim \ker A = 12` on the all-reflective diamond-difference
       :math:`d = 2` box (:ref:`sn-loss-kernel-gauge`)

Choosing which member to return is therefore choosing a **section** of
the quotient map :math:`\pi : S \to S/\Gamma` — a map
:math:`\sigma : S/\Gamma \to S` with :math:`\pi\circ\sigma =
\mathrm{id}`.  What a solver actually calls is the composite
:math:`r = \sigma\circ\pi : S \to S`, which takes the member it happens to
hold to the canonical one, and a section is *exactly* a
:math:`\Gamma`-invariant **retraction**:

.. math::

   r \circ r \;=\; r
   \qquad\text{and}\qquad
   r(\gamma \cdot \psi) \;=\; r(\psi)
   \quad \text{for all } \gamma \in \Gamma ,
   \;\psi \in S .

Those two equations are not commentary — they are precisely the two laws
each realization below ships a test of (``apply`` is :math:`r`;
``displacement`` is the group element carrying :math:`\psi` to
:math:`r(\psi)`), and between them they characterise a section: the first
says the answer is already canonical, the second says the answer does not
depend on which member you started from.

This is the reason a gauge is **data** rather than a step: a section is a
*choice* made from a set with no canonical member, so two solves of one
problem under two sections return states that differ by a group element —
and a consumer holding only the state cannot recover which.  Until step 3
no result type in the tree recorded it.

The scale gauge, and why the functional is an OBJECT
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Fix a functional :math:`n` that is **homogeneous of degree 1** —
:math:`n(c\,\psi) = c\,n(\psi)` for all real :math:`c` — and a target
:math:`t`.  The section is

.. (vv-status rationale) The scale gauge's section — what the ScaleGauge
   type IS.  Structural / representational: a definitional identity of a
   numerics type, in the family of pencil-family and
   posing-balance-functional above, not a solver claim.  Its verifiable
   content is the type's own foundation suite
   (tests/gates/numerics/test_gauge.py::TestLawTheScaleGauge — the section lands
   on its target, idempotence to allclose, Γ-invariance over
   c ∈ {0.1, 0.5, 2, 10}, the sign leg, the zero-reading refusal, and the
   two-functionals negative leg), plus its first production witness, the
   infinite medium's νΣf·φ = 100 rescale, held to the exact rational
   gauged flux within a derived bound by
   tests/gates/homogeneous/test_kinf_exact_reference.py (a gauge target
   off by 2^-40 reds its flux rows in all eight cases).
.. vv-status: scale-gauge-section documented

.. math::
   :label: scale-gauge-section

   \sigma(\psi) \;=\; \psi \cdot \frac{t}{n(\psi)} ,
   \qquad
   \text{displacement} \;=\; \frac{t}{n(\psi)} \in \Gamma .

Four properties follow in one line each, and each is a shipped law rather
than an assumption:

* **it lands on the target.**  :math:`n(\sigma(\psi)) = n(\psi)\cdot
  t/n(\psi) = t` by degree-1 homogeneity.
* **it is** :math:`\Gamma`-**invariant.**  :math:`\sigma(c\psi) = c\psi
  \cdot t/(c\,n(\psi)) = \psi\cdot t/n(\psi) = \sigma(\psi)` — the
  :math:`c` cancels identically, which is why invariance is a *theorem*
  about degree-1 functionals and not a tolerance the fixture happens to
  meet.
* **it is idempotent** — but only to ``allclose``, and the law says so.
  In exact arithmetic :math:`n(\sigma(\psi)) = t` makes the next
  displacement exactly :math:`1`; in floating point the functional reads
  :math:`t(1\pm\varepsilon)` and the next displacement is
  :math:`1/(1\pm\varepsilon)`.  ``[M]`` on the 4-group infinite medium the
  functional reads ``99.99999999999999`` on the section rather than
  ``100.0``, so re-gauging multiplies by ``1.0000000000000002`` — a real,
  measurable departure from the identity.  That the resulting array then
  happens to come back bit-identical on this fixture is a property of the
  draw, not of the section (``vv-principles`` #31), which is why the
  shipped row is ``rtol=1e-14`` and not ``np.array_equal``.
* **the sign leg is subsumed, not a second convention.**  Degree-1
  homogeneity holds over :math:`\mathbb{R}`, so :math:`n(-\psi) =
  -n(\psi)`, the displacement is negative, and :math:`\sigma(-\psi) =
  \sigma(\psi)`.  The dense oracle's hand-written :math:`\mathbb{Z}/2`
  fix (``_sign_normalised`` of the test-side ``_dense_eigen_oracle``, the ``v.sum() >= 0`` convention) is **one
  case** of :eq:`scale-gauge-section`, which is the elegance argument for
  the type: one object absorbs a convention that was a separate helper.

⚠ **A zero reading has NO section**, and this is one of two places the type
is *stricter* than the tree it replaces.  :math:`n(\psi) = 0` means the
state is orthogonal to the gauge functional, so no member of the ray
satisfies :math:`n = t` and the quotient has nothing to pick;
:meth:`ScaleGauge.displacement
<orpheus.numerics.gauge.ScaleGauge.displacement>` raises a ``ValueError``
naming the functional.  ``[M]`` today
:func:`~orpheus.numerics.eigenvalue.power_iteration` guards the same
division with ``if p > 0.0`` and **skips the rescale silently** when it
fails — which folds together two different situations: a zero reading
(no section exists) and a negative one (a section exists, and it flips
the sign).

The second refusal: a reading of complex dtype (a NumPy complex scalar, a
Python ``complex``, a 0-d complex array) is refused with a ``ValueError``
(fragment ``complex reading``) whatever its imaginary part, because the
section is over the nonzero reals; the refusal precedes the ``float`` call, so
no ``ComplexWarning`` is emitted (issue #725).

**Why the functional is stored as the OBJECT that ran, never as a label.**
This is the finding that motivated the type.  ``[M]`` the tree applies
**four different functionals** under the single name "production rate",
and until step 3 no result type recorded which one had been used.  All
three iterated ones satisfy the same
``ProductionRateSolver`` protocol, so they reach
:func:`~orpheus.numerics.eigenvalue.power_iteration` through one branch
and are indistinguishable there:

.. list-table:: The four "production rate" functionals
   :header-rows: 1
   :widths: 30 34 12 24

   * - where
     - what it integrates
     - target
     - applied by
   * - :meth:`SNSolver.compute_production_rate
       <orpheus.sn.solver.SNSolver.compute_production_rate>`
     - :math:`\int\nu\Sigma_f\varphi\,dV + 2\int\Sigma_{2}\varphi\,dV` —
       **including** the :math:`(n,2n)` emission
     - :math:`1`
     - :func:`~orpheus.numerics.eigenvalue.power_iteration`, but only
       ``if isinstance(solver, ProductionRateSolver)``
   * - :meth:`KEigenvalue.compute_production_rate
       <orpheus.numerics.iteration.KEigenvalue.compute_production_rate>`
     - :math:`\sum(F\psi)` — fission ONLY.  ``[M]`` exactly ONE
       construction site in ``orpheus/``, inside
       :func:`~orpheus.sn.solver.solve_sn_adjoint`, so this is the
       **daggered** path's functional
     - :math:`1`
     - the same call site
   * - ``DiffusionSolver.compute_production_rate``
     - :math:`\int\langle\nu\Sigma_f,\varphi\rangle\,dV` — fission only
     - :math:`1`
     - the same call site
   * - :attr:`HomogeneousProblem.production_rate
       <orpheus.homogeneous.solver.HomogeneousProblem.production_rate>`
     - :math:`\langle\nu\Sigma_f, \varphi\rangle` on the 0-D pose
     - :math:`100`
     - the homogeneous solver directly (no power iteration)

The first two differ by a **physical term**, not a spelling: SN's total
production counts the :math:`(n,2n)` neutrons and the daggered one does
not, so two states both described as "normalized to unit production rate"
can differ by a factor no consumer can compute from the state alone.  A
``gauge: str = "production_rate"`` field would therefore record a
**falsehood**, and it would record it in the most durable form — a label
that reads correct.  Storing the callable means the recorded value carries
the very object that produced the number, and — because
:class:`~orpheus.numerics.gauge.ScaleGauge` is a frozen dataclass —
equality is decided by ``(functional, target)``, so two sections of one
ray under two functionals are **distinguishable values** by construction.
That is exactly the negative law the type ships
(``test_negative_two_sections_under_two_functionals_are_distinguishable``).

⚠ One constraint on the field's type is architectural, not stylistic:
``ScaleGauge.functional`` is annotated ``Callable[[Any], float]`` and must
stay so.  The layer contract forbids ``numerics → transport``
(``FORBIDDEN_EDGES["numerics"] = L2 | L3`` in
``tests/gates/test_layer_imports.py``), so the numerics tier may **not** import
:class:`~orpheus.transport.integrated_reaction_rate.IntegratedReactionRate`
even though that is what the first witness passes it.

The kernel gauge: a G-orthogonal projector and its section
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For the source kind the group is :math:`(\ker A, +)` and the section is
built from the :math:`G`-orthogonal projector :math:`\Pi` onto that
kernel:

.. (vv-status rationale) The kernel gauge's section — what the KernelGauge
   Protocol IS and what its numerics realization computes.  Structural /
   representational: a definitional identity of a numerics contract,
   sibling to scale-gauge-section above.  Whether the minimum-norm member
   is the PHYSICAL answer is a method's claim, not this identity's: for
   S_N's diamond-difference kernel it is the #344 result documented at
   sn-loss-kernel-gauge (every kernel mode is mirror-odd, so the exact
   solution is G-orthogonal to ker A).  Its verifiable content here is
   tests/gates/numerics/test_kernel_projection_gauge.py on a 9-dof space
   with a non-uniform metric (idempotence of Π and of σ, G-self-adjointness,
   the Euclidean transpose differing from Π, range = span, σ ⊥_G ker,
   minimum norm, residual neutrality with its off-kernel negative control,
   the overlap rule), plus the S_N production instance, the hub's
   pencil kernel projector, ``problem.pencil.kernel.projector`` (a KernelProjectionGauge whose generators S_N
   supplies), in tests/gates/sn/operators/test_loss_kernel_gauge.py:
   test_it_is_an_idempotent_G_self_adjoint_projector,
   test_gauging_cannot_move_any_convergence_check, and
   test_the_rebuilt_gauge_agrees_with_the_retired_class_within_the_declared_rebaseline
   (which also asserts the instance IS a KernelProjectionGauge).
   Γ-invariance, σ(x + v) = σ(x) for v in range Π, is not a separate row:
   σ(x + v) − σ(x) = v − Πv, so it holds exactly when Π fixes its range,
   which the numerics row
   test_the_range_is_the_span_of_the_given_columns_and_the_dimension_is_its_rank
   asserts.
.. vv-status: kernel-gauge-section documented

.. math::
   :label: kernel-gauge-section

   \sigma(\psi) \;=\; \psi - \Pi\psi ,
   \qquad
   \Pi = \Pi^2 , \quad
   \operatorname{range}\Pi = \ker A ,
   \quad \Pi = \Pi^{\dagger_G} .

The projector is a numerics object, because nothing in it knows a
neutron:
:class:`~orpheus.numerics.kernel_projection_gauge.KernelProjectionGauge`
is an endomorphism of one space :math:`V` whose metric :math:`G` is
diagonal, and it is minted by
:meth:`KernelProjectionGauge.direct_sum
<orpheus.numerics.kernel_projection_gauge.KernelProjectionGauge.direct_sum>`
from a tuple of
:class:`~orpheus.numerics.kernel_projection_gauge.KernelSummand`\ s.  A
summand is a **spanning set** of the kernel over a finite support: its
``support`` is a sorted, unique array of non-negative integer flat indices
into :math:`V`, its ``generators`` are a ``(support.size, k)`` array of
columns spanning its part of the kernel (an over-complete or
non-orthogonal set is legal input), its ``label`` names the support, and
``orthogonal_to_constants`` is the caller's declaration that the span is
:math:`G`-orthogonal to the constant function.  The summand parses its
own fields at construction and refuses any other shape, and
``direct_sum`` refuses two summands with the same label (each label names
its support's manifold, so two equal labels would make two coefficient
spaces compare equal) and a support index outside :math:`V`.  :math:`V`
is addressed through its C-order flat chart, because a support is flat
indices: a one-dimensional space is its own chart, a composite space
qualifies through its flat layout, and a multi-axis tensor space (the
infinite medium's pose, shaped :math:`(n_g, 1)`) is ravelled in and
reshaped out (since the space-membership unit U0, 2026-10-31; until then a
multi-axis space was refused).  Which columns span the kernel is the
method's knowledge, handed over inside a
:class:`~orpheus.numerics.fredholm.PredictedKernel`
(:ref:`fredholm-posing-verdict`): S\ :sub:`N` supplies its
diamond-difference pair generators
(:func:`~orpheus.sn.operators.loss_kernel_gauge.predicted_discretization_kernel`)
and one constant mode per absorption-free closed energy class
(:func:`~orpheus.sn.operators.loss_kernel_gauge.predicted_physical_kernel`),
summed by
:func:`~orpheus.sn.operators.loss_kernel_gauge.predicted_loss_kernel`
(:ref:`sn-loss-kernel-the-gauge`); diffusion and the infinite medium read
their class modes off the assembled loss with
:meth:`PredictedKernel.of_closed_blocks
<orpheus.numerics.fredholm.PredictedKernel.of_closed_blocks>`.

**The summand projector is the frame's.**  Let :math:`\gamma_b` be the
:class:`~orpheus.numerics.elementary_operators.TraceRestrictionOperator`
gather onto summand :math:`b`'s support, :math:`W_b` the diagonal of
:math:`G` on that support, and :math:`\Phi_b` the :math:`G`-orthonormal
basis of the summand's span (next paragraph).  The basis and the measure
with weights :math:`W_b` make a
:class:`~orpheus.numerics.frame.GalerkinFrame`, whose reconstruction face
is :math:`R_b = \Phi_b` (coefficients to values on the support) and whose
analysis face is :math:`M_b = \Phi_b^{\mathsf T} W_b` (the measured
moments).  The frame's Gram is :math:`M_b R_b = \Phi_b^{\mathsf T} W_b
\Phi_b = I`, so the projector the frame conjugates,
``frame_faces.conjugate(frame, CrossGramInverse.of(frame))``, is

.. math::

   \Pi_b \;=\; R_b\, (M_b R_b)^{-1} M_b \;=\; \Phi_b \Phi_b^{\mathsf T} W_b ,
   \qquad
   \Pi \;=\; \sum_b \gamma_b^{\mathsf T}\, \Pi_b\, \gamma_b ,

which is the one spelling of "project onto a span" in the package; the
gauge adds the sum over summands and nothing else.  The sum is spelled in
the operator algebra, ``sum(s.gather.H @ s.projector @ s.gather)`` over
the summands (an operator sum of compositions), and the empty sum is the
:class:`~orpheus.numerics.operator.ZeroMorphism` on :math:`V`.
``apply`` and ``apply_transpose`` delegate to that one expression, so
the transpose and the adjoint follow from the algebra's laws for
:math:`\sum`, :math:`\circ` and ``.H`` rather than from a hand-written
loop.

**The basis: one** :math:`\sqrt G`-**weighted SVD.**
:meth:`OrthonormalSpanBasis.of_generators
<orpheus.numerics.basis.orthonormal_span_basis.OrthonormalSpanBasis.of_generators>`
takes the generators :math:`B` (``(n_support, n_generators)``) and the
metric's diagonal :math:`w` on the support and factors

.. math::

   W^{1/2} B \;=\; U S V^{\mathsf T} ,
   \qquad
   r \;=\; \#\{\, i : s_i > \varepsilon_{\rm rank}\, s_0 \,\} ,
   \qquad
   \Phi \;=\; W^{-1/2}\, U_{:,\,:r} .

The column space of :math:`U_{:,:r}` is that of :math:`W^{1/2}B` once the
round-off directions are cut, so :math:`\operatorname{span}\Phi =
\operatorname{span}B`; and :math:`\Phi^{\mathsf T} W \Phi =
U_{:,:r}^{\mathsf T} U_{:,:r} = I` exactly.  One factorisation does both
jobs a derivation would otherwise spell twice: the rank reduction and the
:math:`G`-orthonormalisation.  The orthonormalisation is not cosmetic.
:class:`~orpheus.numerics.frame_faces.CrossGramInverse` reads a
``DIAGONAL`` Gram by the row-sum probe ``analysis(reconstruction(ones))``,
which equals the true diagonal only when the Gram is diagonal, and
generators that share support are not :math:`G`-orthogonal (``[M]`` the
S\ :sub:`N` pair generators read
:math:`\max|\text{off-diagonal}|/\max|\text{diagonal}|` of
:math:`B^{\mathsf T} G B` at ``1.72e-01`` on a :math:`(2,2,2)` box and
``4.05e-01`` on :math:`(3,4,5)`, the module docstring of
:mod:`~orpheus.sn.operators.loss_kernel_gauge`).  Declaring ``DIAGONAL``
on raw generators would normalise every coefficient by the wrong number,
silently; on :math:`\Phi` it is a theorem, and the frame's
:math:`G_b^{-1}` is the identity.  Three rules complete the mint:

* **the rank cut is not a tuning knob.**
  :math:`\varepsilon_{\rm rank}` is ``SPAN_RANK_RTOL = 1e-10``.  ``[M]`` 2026-10-30
  (``scratch/membership_covector/u3/rank_gap.py``): the S\ :sub:`N` loss
  kernel's 50 blocks over six reflective boxes keep singular-value ratios
  of at least ``3.68e-1`` and discard at most ``5.5e-16``, and the
  over-complete numerics fixtures keep ``0.598`` and ``0.727`` and discard
  ``2.9e-17`` and ``2.0e-17``; any cut in :math:`[10^{-14}, 10^{-2}]`
  returns the same rank on all of them.  S\ :sub:`N`'s rank is also
  checked against its counting law
  (:eq:`dd-null-counting-law`), which is computed without building a
  vector.
* **a zero-metric row is refused.**  Every value on such a row has the
  same, zero, :math:`G`-norm, so there is no minimum-norm member to
  choose, and the :math:`W^{-1/2}` division would fail.  A summand of
  rank 0 contributes nothing and is dropped.
* **the unit.**  The basis's coordinates of the constant function are
  :math:`\Phi^{\mathsf T} W \mathbf 1`, and ``of_generators`` always
  computes them.  When a summand declares its span orthogonal to the
  constants, ``direct_sum`` CHECKS the declaration before honouring it:
  the computed unit divided by :math:`\lVert\mathbf 1\rVert_G` is a
  :math:`G`-cosine, held to the same ``SUMMAND_ORTHOGONALITY_TOL = 1e-12``
  as an overlap; a declaration the measurement contradicts is refused,
  and one it confirms stores the exact zero, so the coefficient space's
  identity does not hang on round-off (ruling 87,
  :ref:`spaces-moment-head`).  S\ :sub:`N` declares it.

**When a sum of projectors is a projector.**  Let :math:`\Pi_1` and
:math:`\Pi_2` be idempotent.  Then

.. math::

   (\Pi_1 + \Pi_2)^2 \;=\; \Pi_1 + \Pi_2 + \Pi_1\Pi_2 + \Pi_2\Pi_1 ,

so the sum is idempotent iff :math:`\Pi_1\Pi_2 + \Pi_2\Pi_1 = 0`.
Multiply that condition by :math:`\Pi_1` on the left, and separately on
the right:

.. math::

   \Pi_1\Pi_2 + \Pi_1\Pi_2\Pi_1 = 0 ,
   \qquad
   \Pi_1\Pi_2\Pi_1 + \Pi_2\Pi_1 = 0 .

Subtracting gives :math:`\Pi_1\Pi_2 = \Pi_2\Pi_1`, and the condition then
reads :math:`2\,\Pi_1\Pi_2 = 0`.  So a sum of two projectors is a
projector iff :math:`\Pi_1\Pi_2 = \Pi_2\Pi_1 = 0`.  For
:math:`G`-orthogonal projectors (:math:`G`-self-adjoint, below)
:math:`\ker\Pi_1 = (\operatorname{range}\Pi_1)^{\perp_G}`, so
:math:`\Pi_1\Pi_2 = 0` says :math:`\operatorname{range}\Pi_2 \perp_G
\operatorname{range}\Pi_1`: **the sum is a projector iff the ranges are
mutually** :math:`G`-**orthogonal**.  With more than two summands,
pairwise mutual :math:`G`-orthogonality makes every cross product
vanish, so the sum is again a projector, and ``direct_sum`` checks it
pair by pair.

* **Disjoint supports give it for free**, and only because :math:`G` is
  diagonal: the :math:`G`-inner product of two modes is
  :math:`\sum_n w_n\,\phi_a(n)\,\phi_b(n)`, a sum over the rows the two
  supports share, which is empty.  A non-diagonal metric couples rows
  across supports, and then a summand frame's measure (a weight vector)
  cannot carry it.  The gauge reads the metric only through
  :meth:`FunctionSpace.metric_diagonal
  <orpheus.numerics.space.FunctionSpace.metric_diagonal>`, which returns
  :math:`G\mathbf 1` when the metric is diagonal and ``None`` otherwise
  (:ref:`spaces-metric-object`), and it refuses ``None`` with a
  ``ValueError`` (a ``SCOPE-BOUNDARY`` guard: the machinery it waits for
  is a summand frame over a dense-metric measure).  A dual space, whose
  metric is the pseudo-inverse of a diagonal primal, is diagonal and
  is admitted.
* **Overlapping supports are admitted iff the summands are mutually**
  :math:`G`-**orthogonal.**  ``direct_sum`` finds every pair that shares
  a row and computes the cross-Gram of their orthonormal modes on the
  shared rows, :math:`\Phi_a[\text{common}]^{\mathsf T}\,
  W_{\text{common}}\,\Phi_b[\text{common}]`; a largest entry above
  ``SUMMAND_ORTHOGONALITY_TOL = 1e-12`` is refused with a ``ValueError``
  that names both labels and says *merge them into one summand*.  The
  case that needs the admission is the space-membership plan's ruling R3
  (``.claude/plans/space_membership_covector_gauge.md``): on a closed
  diamond-difference box with an absorption-free medium the kernel is the
  UNION of the diamond-difference trace modes and the physical constant
  mode, and the two overlap on the trace.  ``[M]`` 2026-10-30
  (``scratch/membership_covector/u3/union_orthogonality.py``, run at
  ``1b2a6a14`` against the pre-U3 class, which it imports, so it does not
  run on the present tree; the
  :math:`(3,4)` box at :math:`c = 1`, ``level_symmetric`` :math:`S_2`
  1-group and :math:`S_4` 2-group): their largest :math:`G`-cosine is
  ``1e-17``.  Orthogonal-by-theory summands read round-off and
  non-orthogonal ones read :math:`O(1)`, so the tolerance is not a knob
  either: the gate's verdict is the same for any cut between about
  :math:`10^{-14}` and :math:`10^{-8}`.  Since the space-membership unit U0 (2026-10-31) the
  union kernel is posed in production, and the overlap check is
  load-bearing there: S\ :sub:`N`'s predicted kernel sums its
  diamond-difference summands (disjoint among themselves,
  ``tests/gates/sn/operators/test_loss_kernel_gauge.py::test_the_summands_have_DISJOINT_supports``)
  with one physical summand per absorption-free class, whose support is
  every bulk and trace degree of freedom of the class's groups, so the two
  families share the trace rows.  ``[M]`` the union on the :math:`(3,4)`
  ``level_symmetric`` :math:`S_2` box at :math:`c = 1` gauges with
  dimension 3 = 2 + 1, and the :math:`S_4` 2-group box with 14 = 12 + 2
  (``tests/gates/sn/operators/test_predicted_loss_kernel.py::test_S8_the_union_count_and_spans``,
  ``tests/gates/sn/solve/test_fredholm_verdict.py::test_S7_the_union_kernel_gauges_a_source_balanced_against_its_bulk_covector``).
  Until U0 this item read "No production caller passes overlapping
  summands at HEAD", which was true then.

**G-self-adjoint, and not symmetric.**  The :math:`G`-adjoint of a
summand projector is

.. math::

   \Pi_b^{\dagger_G} \;=\; W_b^{-1}\, \Pi_b^{\mathsf T}\, W_b
   \;=\; W_b^{-1}\, W_b \Phi_b \Phi_b^{\mathsf T}\, W_b
   \;=\; \Phi_b \Phi_b^{\mathsf T} W_b \;=\; \Pi_b ,

so :math:`\Pi = \Pi^{\dagger_G}`, the last clause of
:eq:`kernel-gauge-section`.  Its Euclidean transpose is
:math:`\Pi_b^{\mathsf T} = W_b \Phi_b \Phi_b^{\mathsf T}`, a different
matrix unless :math:`W_b` is a multiple of the identity.  So
``apply_transpose`` returns
:math:`\sum_b \gamma_b^{\mathsf T}\, \Pi_b^{\mathsf T}\, \gamma_b`, each
summand projector's own transpose, and never :math:`\Pi`.  ``[M]``
2026-10-31 on the S\ :sub:`N` gauge of the all-reflective
``level_symmetric`` :math:`S_4` 2-group box (trace metric, with the counting form of that date,
:math:`\max/\min = 2.48`; the probe
``scratch/membership_covector/u3/archivist_transpose_probe.py``, matrices built
column by column from ``apply`` and ``apply_transpose``):

.. list-table:: The S\ :sub:`N` gauge: G-self-adjoint, not symmetric
   :header-rows: 1
   :widths: 22 14 22 22 20

   * - box
     - :math:`\dim\Pi`
     - :math:`\lVert G\Pi - \Pi^{\mathsf T}G\rVert_F / \lVert G\Pi\rVert_F`
     - :math:`\lVert \Pi - \Pi^{\mathsf T}\rVert_F / \lVert \Pi\rVert_F`
     - ``apply_transpose`` against :math:`\Pi^{\mathsf T}`
   * - :math:`d=2`, :math:`(3,4)`
     - 12
     - ``6.8e-17``
     - ``0.458``
     - ``1.4e-16``
   * - :math:`d=3`, :math:`(3,4,5)`
     - 138
     - ``1.6e-16``
     - ``0.456``
     - ``1.9e-16``

The numerics gate holds both facts on a 9-dof space whose metric has
:math:`\max/\min = 16`
(``test_G_self_adjointness``,
``test_the_euclidean_transpose_is_not_the_projector``); its metric is
non-uniform on purpose, since a uniform :math:`G` makes the Euclidean
projector :math:`G`-orthogonal and its transpose equal to :math:`\Pi`, a
stabiliser that would blind both rows.

.. dropdown:: First got wrong — the transpose returned the projector (until 2026-10-31)
   :color: muted

   The S\ :sub:`N` predecessor, the class ``LossKernelGauge`` in
   ``orpheus/sn/operators/loss_kernel_gauge.py``, returned ``apply`` from
   ``apply_transpose``, and this page argued for it: the
   :math:`G_b^{-1}` factor of each block collapses to the identity on a
   :math:`G`-orthonormal span, *"so the shipped realization's
   apply_transpose is literally apply, and the Euclidean transpose and the
   G-adjoint coincide here rather than by accident"*, verbatim.  The
   argument confused the coefficient-space Gram, which is :math:`I`, with
   the state-space metric :math:`W_b`, which stays in the analysis face
   :math:`M_b = \Phi_b^{\mathsf T} W_b`; the table above measures the
   resulting error at 46 % of :math:`\lVert\Pi\rVert_F` on both boxes.
   No production code read the transpose: ``[M]`` 2026-10-31,
   ``git grep -nE 'gauge\)?\.(apply_transpose|H\b|adjoint)' -- orpheus tests``
   finds one line, the U3 routing row of
   ``tests/gates/cross_method/test_one_parse_on_production.py``, so no
   answer moved.  The space-membership plan's unit U3
   (``2431e2f0``) fixed it when the projector moved to numerics; the
   mutation that re-introduces it (the battery arm ``transpose_is_apply``)
   reddens ``test_the_euclidean_transpose_is_not_the_projector``.

**The section is the minimum-norm member of the coset**, in the norm of
:math:`G`.
:meth:`KernelProjectionGauge.gauge
<orpheus.numerics.kernel_projection_gauge.KernelProjectionGauge.gauge>`
returns :math:`\sigma(\psi) = (I - \Pi)\psi`.  For any :math:`y`,

.. math::

   \langle (I-\Pi)\psi,\; \Pi y \rangle_G
   \;=\; \langle \Pi^{\dagger_G}(I-\Pi)\psi,\; y \rangle_G
   \;=\; \langle (\Pi - \Pi^2)\psi,\; y \rangle_G \;=\; 0 ,

so :math:`\sigma(\psi) \perp_G \ker A`.  Every member of the coset is
:math:`\sigma(\psi) + k` with :math:`k \in \ker A`, and by Pythagoras

.. math::

   \lVert \sigma(\psi) + k \rVert_G^2
   \;=\; \lVert \sigma(\psi) \rVert_G^2 + \lVert k \rVert_G^2
   \;\ge\; \lVert \sigma(\psi) \rVert_G^2 ,

with equality iff :math:`k = 0` (the metric is positive on every support
row, which the zero-metric refusal guarantees).  So :math:`\sigma(\psi)`
is the unique minimum-norm member, and it depends only on the coset:
:math:`\sigma(\psi + k) = \sigma(\psi)` because :math:`\Pi k = k`.  That is
the :math:`\Gamma`-invariance law of a section, read off the algebra.
``[M]`` on the two S\ :sub:`N` boxes above, a random state's section and a
random kernel element have a :math:`G`-cosine of ``4.8e-17`` and
``2.3e-17``.  :attr:`~orpheus.numerics.kernel_projection_gauge.KernelProjectionGauge.dimension`
is the projector's rank; the empty direct sum has dimension 0 and its
section is the identity, so no caller needs a ``None`` branch.  Two
consequences:

* **residual neutrality.**  :math:`A\sigma(\psi) = A\psi - A\Pi\psi =
  A\psi`, since :math:`\Pi\psi \in \ker A`, so applying the gauge
  **cannot move the residual any convergence check reads**.  The gauge
  mutates the answer and is still safe to apply at the exit, which is
  what makes it an exit step rather than a reported diagnostic.
* **the group element must be drawn from** :math:`\Pi`'s **own range, on
  the gauge's own space.**  For S\ :sub:`N` that space was the boundary
  trace until the space-membership unit U0 and is the full field since
  (below).  ⛔ A first draft of the design's frame pass claimed the gauge
  "acts on the boundary only, so interior kernel modes survive" and
  expected the Γ-invariance leg to RED.  That was REFUTED: the
  S\ :sub:`N` kernel **is** a trace object, and the S\ :sub:`N` gauge is
  an endomorphism of the boundary-trace space
  (:attr:`SNProblem.angular_trace
  <orpheus.sn.problem.SNProblem.angular_trace>`), so gauging the trace
  *is* gauging the state and the bulk is untouched by construction rather
  than by a zero block.  An interior perturbation is therefore **not a
  group element**, and using one as the test's :math:`\gamma` would
  measure nothing.  The refuted version is kept here because the mistake
  is the natural one: "the projector only touches the boundary" and "the
  kernel has an interior part" sound compatible, and they are not.
  Since U0 (2026-10-31) the S\ :sub:`N` kernel does have an interior
  part, the constant mode of an absorption-free closed class, and the
  S\ :sub:`N` gauge is accordingly an endomorphism of the full field,
  bulk :math:`\oplus` trace (``_exit_gauge`` projects the whole state on
  the full field's flat chart).  The law is unchanged, the element is
  still drawn from :math:`\Pi`'s own range, and the refutation stands for
  the diamond-difference half, which is still a trace object.

**Whether to gauge is the posing's decision, and canonicality is the
method's claim.**  The projector answers *which member of a coset*; it
does not answer *is there a coset*, nor *is the chosen member the
physical one*.  The first question is the Fredholm alternative for a
square :math:`A`, and since the space-membership unit U0 (2026-10-31)
every posing on the three sharp methods computes it before anything is
inverted, from a kernel the method predicts and the pencil carries.  The
decision, its proof, the factorisation it licenses and the refuted
designs are the next section, :ref:`fredholm-posing-verdict`; the
projector above is only its second branch's tool.

.. dropdown:: First got wrong — the decision was not computed (until 2026-10-31)
   :color: muted

   Until U0 this paragraph said, in the present tense, that the decision
   was not computed: :class:`~orpheus.numerics.posing.SourcePosing` had no
   solvability test (GitHub #460), and the S\ :sub:`N` entries gauged
   whenever :func:`~orpheus.sn.operators.loss_kernel_gauge.gauge_freedom`
   read present.  It argued, marked ``[R]``, that this was sound for the
   diamond-difference kernel alone, because that kernel's left null
   vectors live on trace rows only (``[M]`` 2026-10-30, the
   :math:`(3,4)` ``level_symmetric`` :math:`S_2` 1-group box at
   :math:`c = 0.9`: 100 % of their mass on trace rows, and a uniform bulk
   source pairing at ``2.4e-15``), so a bulk source with no inflow on a
   mirror face pairs to zero structurally.  Two cases were outside the
   argument and were named as such: a declared inflow on a closed wall
   (a ``white(1.0)`` wall carrying a source), and the physical kernel of
   an absorption-free closed class, which no S\ :sub:`N` summand spanned.
   Both were live.  ``[M]`` 2026-10-31 (the U0 specification, fact F9):
   a one-group pure scatterer on a 1-D slab between a mirror and a
   ``white(1.0)`` wall carrying a uniform inflow returned a flux of 20.5
   with ``max_inner`` exhausted, where the verdict now refuses at a
   pairing of 0.092; the general physical-kernel case is ERR-123.  The
   argument for the bulk source is now a measurement the verdict makes on
   every posing.

The second question, *is the minimum-norm member the physical answer*,
is a claim only the method can make, because it is a statement about the
continuous problem the discretisation approximates.  For S\ :sub:`N`'s
diamond-difference kernel it is a theorem: every kernel mode is a
mirror-odd face sawtooth, the exact solution is mirror-even, so it is
itself :math:`G`-orthogonal to :math:`\ker A` and the minimum-norm member
is where it sits (:ref:`sn-loss-kernel-gauge`).  For a physical kernel,
such as the constant mode of a closed pure scatterer under a balanced
source, no member is preferred by the physics, and the minimum-norm
member is a normalisation the posing chooses.

:class:`~orpheus.numerics.gauge.KernelGauge` is a
``runtime_checkable`` **Protocol** with two members, ``gauge(state)``
and ``dimension``.
:class:`~orpheus.numerics.kernel_projection_gauge.KernelProjectionGauge`
satisfies it structurally, with no inheritance, for two reasons:
:mod:`orpheus.numerics.gauge` ranks below the realization in the
numerics concept order and never imports it, so the protocol is the
contract a result type
(:class:`~orpheus.numerics.outcome.SourceOutcome`) names.  No test
double stands in for it: a configuration with no freedom carries the
trivial prediction
:meth:`PredictedKernel.trivial(space, because)
<orpheus.numerics.fredholm.PredictedKernel.trivial>` on its posing (the
pencil's ``kernel``, which ``SourcePosing.of_pencil`` reads), and
``SourceOutcome.gauge`` reads the posing's kernel's projector, a
``KernelProjectionGauge`` over the empty direct sum.  Its
``dimension == 0`` is the honest answer: the empty direct sum makes
``gauge`` the identity, so **no caller needs a null branch**, which is
the same "a value, not an absence" move the exit report makes below.
The numerics outcome gate exercises this case: its fixture's pencil
predicts a trivial kernel for a reason the fixture checks on its own data
(the loss is lower-triangular with a positive diagonal), and the
source-outcome row of ``tests/gates/numerics/test_outcome.py`` asserts
``out.gauge.dimension == 0``.

.. _fredholm-posing-verdict:

The Fredholm verdict: the posing decides, from the pencil's predicted kernel
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A posed linear question :math:`A\psi = q` on a finite-dimensional space
has one of three answers, and which one is decidable before anything is
inverted.  This section is the decision as it ships since the
space-membership campaign's unit U0 (2026-10-31; the plan is
``.claude/plans/space_membership_covector_gauge.md``, section U0): the
mathematics, the object that carries it
(:class:`~orpheus.numerics.fredholm.PredictedKernel`), the verdict
(:func:`~orpheus.numerics.fredholm.fredholm_alternative` and the two
posings' ``solvability``), the factorisation a direct method may then
use, and the designs that were tried first and refuted.  The kernels
themselves are each method's: S\ :sub:`N`'s are derived at
:ref:`sn-loss-kernel-predicted`, diffusion's at
:ref:`diffusion-fredholm-verdict`, the infinite medium's at
:ref:`homogeneous-fredholm-verdict`; the defect the decision closes is
ERR-123 in :doc:`/theory/verification/error_catalog`.

**Key facts.**

* The decision rule is the Fredholm alternative on the posing
  :math:`(A, q)`: a trivial kernel is ``Solve``; a source annihilated by
  every left co-vector of :math:`A` is ``Gauge`` (a coset of solutions,
  and the minimum-:math:`G`-norm member is returned); any other source
  raises :class:`~orpheus.numerics.fredholm.NoSolution` before any
  inversion.  The user's ruling R3 (2026-10-30): *"Fredholm as the
  decision rule, kernel measurement as witness."*  The witness is
  :class:`~orpheus.numerics.near_kernel.NearKernel`
  (:ref:`fredholm-near-kernel-witness`).
* The kernel is predicted from structure (which classes, which faces,
  which closure), never measured at run time; its claim is checked
  in the gates against a dense SVD and against the near-kernel witness
  (:ref:`fredholm-near-kernel-witness`).  The prediction rides on the pencil
  (``OperatorPencil(lhs, rhs, kernel=...)``), so every question posed
  over the pencil derives its verdict from one object, and ``.H`` daggers
  it.
* An eigen question is solvable on a singular loss iff the kernel is the
  WHOLE pencil's: :math:`M` annihilates the kernel modes and the left
  kernel annihilates the range of :math:`M`.  The condition is symmetric
  under the adjoint, so the forward and adjoint eigen questions refuse
  together.
* A direct method factorises :math:`A + \Pi` (:math:`\Pi` the
  :math:`G`-orthogonal kernel projector of :eq:`kernel-gauge-section`),
  which is nonsingular iff the kernel's zero eigenvalue is semisimple, and
  whose inverse returns the minimum-:math:`G`-norm member of a consistent
  posing.  S\ :sub:`N`'s diamond-difference kernel is not semisimple, so
  S\ :sub:`N` iterates and then projects.
* The verdict is recorded with every answer:
  :class:`~orpheus.numerics.outcome.ExitReport` gained the member
  ``solvability: Solve | Gauge`` (a refused posing never reaches an
  outcome), and the two result types without an exit report (diffusion's
  eigen result, the infinite medium's) carry it as a field, with the
  factorisation's reciprocal-condition estimate where there is one.
* Honest scope: the verdict is exactly as good as the prediction.  A
  posing whose kernel no predictor covers is not measured at run time:
  the measured near-kernel,
  :class:`~orpheus.numerics.near_kernel.NearKernel`, checks predictions
  in the gates and decides nothing in production
  (:ref:`fredholm-near-kernel-witness`); the S\ :sub:`N` closed forms
  refuse the configurations they were not derived for at one declared
  door (:ref:`sn-loss-kernel-predicted`).

**The alternative, and why the left kernel is the test.**  For a square
:math:`A`, :math:`\operatorname{range} A` is the annihilator of
:math:`\ker A^{\mathsf T}` in the canonical pairing:
:math:`q \in \operatorname{range} A` iff :math:`\langle w, q\rangle = 0`
for every :math:`w` with :math:`A^{\mathsf T} w = 0`.  One direction is
immediate: :math:`\langle w, A\psi\rangle = \langle A^{\mathsf T} w,
\psi\rangle = 0`.  The other is a dimension count: the annihilator of
:math:`\ker A^{\mathsf T}` has dimension :math:`n - \dim\ker A^{\mathsf
T} = \operatorname{rank} A^{\mathsf T} = \operatorname{rank} A =
\dim\operatorname{range} A`, and it contains the range, so the two are
equal.  The pairing is the canonical one, a co-vector of :math:`V^*`
against a vector of :math:`V`, with no metric
(:ref:`spaces-covector`): the left null vectors are the annihilators of
the range, and they are co-vectors, not vectors of :math:`V`.  So

.. math::
   :label: fredholm-posing-alternative

   A\psi = q \;\text{ is }\;
   \begin{cases}
   \texttt{Solve} & \ker A = \{0\}, \\
   \texttt{Gauge} & \ker A \neq \{0\} \text{ and } \langle w, q\rangle = 0
     \;\; \forall\, w \in \ker A^{\mathsf T}, \\
   \text{refused (}\texttt{NoSolution}\text{)} & \text{otherwise.}
   \end{cases}

In the ``Gauge`` case the solutions are the coset :math:`\psi_0 + \ker A`,
and the section of :eq:`kernel-gauge-section` returns its
minimum-:math:`G`-norm member.  :math:`\dim\ker A = \dim\ker A^{\mathsf T}`
for every square matrix (the Fredholm index of an endomorphism of a
finite-dimensional space is 0), and
:class:`~orpheus.numerics.fredholm.PredictedKernel` refuses at
construction a prediction whose right and left counts differ: a predictor
that lost or invented a mode is caught before it decides anything.

**The physics of each branch.**  On a closed domain whose loss has an
absorption-free closed energy class (every face a deck or a wall
returning all of its current, and a final class of the group-transfer
graph whose every group has zero net removal in every present material;
:func:`~orpheus.transport.absorbing_chain.absorption_free_closed_classes`),
a neutron that reaches the class is never lost, so :math:`A` is singular.
The left co-vector of that kernel is the absorbing-chain probability of
reaching the class: 1 on the class's own degrees of freedom and, on a
feeder group :math:`f`, the probability that a neutron in :math:`f` is
eventually transferred into the class rather than removed.  A positive
source puts neutrons into the class at the rate :math:`\langle w,
q\rangle > 0` that no process removes, so the population grows without
bound and there is no steady state: the refusal is the physics.  A
balanced source (zero net emission into the class, :math:`\langle w,
q\rangle = 0`) has a steady state whose level the equation does not fix:
the gauge picks one member and says so.  S\ :sub:`N`'s
diamond-difference face modes are the other kernel: a discretization
artefact with no physical content, whose left co-vectors live on the
boundary trace only.

**The statistic: the coordinate cosine on each annihilator's declared
support.**  The verdict reads

.. math::

   c(w, q) \;=\; \frac{\lVert B_S^{\mathsf T}\, q_S\rVert_2}{\lVert q_S\rVert_2} ,

per left summand, where :math:`S` is the summand's declared support,
:math:`q_S` the source restricted to it and :math:`B_S` an orthonormal
(Euclidean) basis of the summand's generator span; the verdict takes the
largest over the summands, and reads 0 for a source that vanishes on
every support.  The cut is
:data:`~orpheus.numerics.fredholm.CONSISTENCY_RTOL` :math:`= 10^{-10}`.
It is not a tuning knob: ``[M]`` 2026-10-31 (the test-architect,
``scratch/membership_covector/u0/probes/p_cosine.py``) the 10 gauged
cases (diffusion one- and two-group, S\ :sub:`N` 1-D and 2-D, the
S\ :sub:`N` adjoint detector) read at most :math:`2.4\times10^{-15}`
and the 6 refused ones at least 0.092 (a uniform inflow on a closed
``white(1.0)`` wall, the smallest because the inflow is trace-only and
the physical support is every degree of freedom); the cut sits at least
4.6 decades inside each side.  Two properties make the cosine the right
statistic.  Restricting to the support means a source living off it (a
bulk source against S\ :sub:`N`'s trace-only diamond-difference
annihilators) cannot dilute the reading, and the pairing it reports is
exactly zero there.  Normalising inside the support means round-off in a
co-vector's entries enters the cosine as a small additive term, not as a
ratio of two small numbers (the refuted cancellation ratio, below).

.. (verification note, no vv-status: the markers are owed) The alternative itself is linear algebra (range A
   is the annihilator of ker A^T, by the dimension count above); the
   shipped claim it supports, that the verdict computes it, is a
   NUMERICS contract gated in tests/gates/numerics/test_fredholm_verdict.py
   (V1 trivial kernel, V2 consistent source and the canonical pairing, V3
   refusal naming the co-vector, V4 the minimum-G-norm member against a
   bordered dense solve, V5/V5b the cut, V6 the index-0 refusal), whose
   functions carry no verifies marker for this label yet.

**The eigen question: the kernel must be the whole pencil's.**  An
eigen posing :math:`A\psi = \mu M\psi` (the pencil :math:`(A, M)`,
:ref:`the-operator-pencil`) has no single source to pair; its
"source" is the range of :math:`M`.  Let :math:`R` span
:math:`\ker A` and :math:`L` span :math:`\ker A^{\mathsf T}`.  Then

.. math::
   :label: fredholm-eigen-whole-pencil

   M R = 0 \quad\text{and}\quad M^{\mathsf T} L = 0
   \;\;\Longrightarrow\;\;
   (A - \mu M) R = 0 ,
   \quad (A - \mu M)^{\mathsf T} L = 0
   \quad \forall\,\mu ,

so :math:`\ker A` is in the kernel of every member of the pencil with the
same annihilators: the eigen question is a solvable family on it, any
eigenvector is determined modulo :math:`\ker A`, and the gauge is
residual-neutral at every :math:`\mu`, since
:math:`(A - \mu M)\Pi\psi = 0`.  When either condition fails the kernel
is not the pencil's.  :math:`M^{\mathsf T} w \neq 0` for a left co-vector
means fission emits into a class the loss never removes from (the
eigenvalue problem then has no steady fundamental mode: every
iteration's emission accumulates in the class).  :math:`M r \neq 0` for a
kernel mode means the class carries fission:
:math:`(A - \mu M) r = -\mu M r \neq 0`, so the mode is no longer in the
kernel of the members and gauging it out would change the equation's
residual.  Both are realisable.  The first is the ``FIS_FEEDS`` mixture
of the gates (group 1 fissile and absorbing, scattering into an
absorption-free group 2); the second is an absorption-free class whose
(n,2n) gain offsets its fission exactly
(``FISSILE_N2N_BALANCED`` in ``tests/gates/sn/solve/test_fredholm_verdict.py``:
removal :math:`0.5 - 0.375 - 2\times0.0625 = 0` in floats).

The statistic is the private helper ``_pencil_annihilation`` of
:mod:`orpheus.numerics.posing`: the largest of
:math:`\lVert M^{\mathsf T} w\rVert / \lVert M^{\mathsf T}|w|\rVert` over
the annihilators and :math:`\lVert M r\rVert / \lVert M|r|\rVert` over
the kernel modes, each relative to the same action on the entrywise
absolute value, held to the same
:data:`~orpheus.numerics.fredholm.CONSISTENCY_RTOL`.  The relative scale
needs :math:`M \ge 0` entrywise, so that the absolute pass bounds the
signed one with no cancellation.  Every production pencil's rhs is a
fission emission :math:`\chi \otimes \nu\Sigma_f`, non-negative because
the mixture parses its spectrum as a probability simplex at construction
(:func:`~orpheus.data.emission_spectrum.enforce_emission_spectrum`
refuses a negative entry); ``[M]`` 2026-10-31 (qa's re-review) the
assembled S\ :sub:`N` rhs, forward and daggered, has smallest entry 0.0
on 4 of 4 fixtures with fission and (n,2n).  :math:`M^{\mathsf T}` is the
coordinate transpose: the canonical pairing again, no metric.
:meth:`EigenPosing.solvability <orpheus.numerics.posing.EigenPosing.solvability>`
returns ``Solve`` on a trivial kernel, ``Gauge`` when the reading is at
or below the cut, and raises ``NoSolution`` otherwise.

**The condition is symmetric under the adjoint, so the two eigen
questions refuse together.**  The adjoint pencil is
:math:`(A^{\mathsf H}, M^{\mathsf H})` with
:math:`X^{\mathsf H} = G^{-1}X^{\mathsf T}G`.  Its kernel and
annihilators are

.. math::

   \ker A^{\mathsf H} = G^{-1}\ker A^{\mathsf T} ,
   \qquad
   \ker\bigl(A^{\mathsf H}\bigr)^{\mathsf T} = G\,\ker A ,

because :math:`A^{\mathsf H}x = 0 \iff A^{\mathsf T}(Gx) = 0` and
:math:`(A^{\mathsf H})^{\mathsf T}y = G A G^{-1}y = 0 \iff G^{-1}y \in
\ker A`.  The adjoint's two conditions are then

.. math::

   M^{\mathsf H}\bigl(G^{-1}w\bigr) = G^{-1}M^{\mathsf T}w = 0
   \iff M^{\mathsf T}w = 0 ,
   \qquad
   \bigl(M^{\mathsf H}\bigr)^{\mathsf T}(G r) = G M G^{-1} G r = G M r = 0
   \iff M r = 0 :

the forward conditions with their roles swapped.  The adjoint eigen
question is solvable exactly where the forward one is, which is the
statement :math:`k^\dagger = k` makes about the pencil.
:attr:`PredictedKernel.H <orpheus.numerics.fredholm.PredictedKernel.H>`
realises the two maps on the generators: the left summands become the
adjoint's right ones through :math:`\sharp` (multiplication by
:math:`G^{-1}` on each support) and the right summands its annihilators
through :math:`\flat` (multiplication by :math:`G`).  A zero-metric slot
(a tangential trace slot) takes the pseudo-inverse there, 0 rather than
:math:`1/0`; :attr:`OperatorPencil.H <orpheus.numerics.pencil.OperatorPencil.H>`
and :meth:`SourcePosing.H <orpheus.numerics.posing.SourcePosing.H>`
dagger the kernel with the operators, so an adjoint posing gauges with
the adjoint kernel and never with the forward projector.  ``[M]``
2026-10-31 (qa, ``scratch/membership_covector/u0/review/qa.md``, second
pass): the production ``pencil.H.lhs``, densified column by column,
equals :math:`G^{-1}A^{\mathsf T}G` to :math:`1.8\times10^{-16}` on 4 of
4 fixtures, and the ``.H`` left and right spans match the dense
:math:`G^{-1}A^{\mathsf T}G` kernels on 5 of 5 (to
:math:`1.2\times10^{-14}`).

.. (verification note, no vv-status: the markers are owed) A linear-algebra identity (the kernel of every
   pencil member contains ker A when M respects it) whose shipped use is
   gated end to end: tests/gates/sn/solve/test_fredholm_verdict.py S9,
   S11, S11b (both eigen entries refuse where the forward does; arm
   adjoint_reads_its_own_range reddens S11b), S10 (an isolated class is
   gauged, k = 1.25 closed form), the diffusion D6/D8 and homogeneous
   H1/H2 rows.  None carries a verifies marker for this label yet.

**The source question over a pencil member.**
:meth:`SourcePosing.of_pencil(pencil, sigma, q)
<orpheus.numerics.posing.SourcePosing.of_pencil>` poses
:math:`(A - \sigma M)\psi = q` and carries the pencil's kernel.  At
:math:`\sigma = 0` the operator is :math:`A` and its kernel is the
pencil's.  At :math:`\sigma \neq 0` the pencil's kernel is the member's
only when :math:`M` respects it (:eq:`fredholm-eigen-whole-pencil`), so
``of_pencil`` checks that condition and refuses otherwise; a kernel the
member gains at a spectral coincidence (:math:`\sigma` an eigenvalue) is
a value question, which the multiplying-source entry answers separately
by its subcriticality check.
:meth:`SourcePosing.solvability <orpheus.numerics.posing.SourcePosing.solvability>`
then runs :func:`~orpheus.numerics.fredholm.fredholm_alternative` on the
posing's own source.  :attr:`SourceOutcome.gauge
<orpheus.numerics.outcome.SourceOutcome.gauge>` is a property read off
the posing's kernel, never a slot stored beside it: one projector per
question.

**The deflated factorisation.**  A direct method cannot factorise an
exactly singular :math:`A`.  It factorises

.. math::
   :label: fredholm-deflated-loss

   A + \Pi ,
   \qquad
   \Pi = \text{the } G\text{-orthogonal projector onto } \ker A ,

(:math:`\Pi` is the projector of :eq:`kernel-gauge-section`), which :meth:`PredictedKernel.deflate <orpheus.numerics.fredholm.PredictedKernel.deflate>`
returns (the loss itself, unchanged, on a trivial kernel, so a regular
posing's arithmetic is bit-identical).  Two facts make it the right
operator.

*It is nonsingular iff the zero eigenvalue of* :math:`A` *is semisimple*,
that is, iff :math:`\ker A \cap \operatorname{range} A = \{0\}`
(equivalently :math:`L^{\mathsf T} R` is nonsingular, with :math:`L` and
:math:`R` bases of :math:`\ker A^{\mathsf T}` and :math:`\ker A`; the
equivalence is the alternative above, since
:math:`R c \in \operatorname{range} A` iff :math:`L^{\mathsf T} R c = 0`).

* If the zero eigenvalue is semisimple, let :math:`(A + \Pi)x = 0`.  Then
  :math:`A x = -\Pi x`; the left side is in :math:`\operatorname{range}
  A` and the right side in :math:`\ker A`, so both vanish.  So
  :math:`\Pi x = 0` and :math:`A x = 0`, which puts :math:`x` in
  :math:`\ker A = \operatorname{range}\Pi`, where :math:`x = \Pi x = 0`.
* If it is not, some :math:`k = R c \neq 0` lies in
  :math:`\ker A \cap \operatorname{range} A`, say :math:`k = A z`.  Put
  :math:`x = (I - \Pi) z - k`.  Then :math:`(A + \Pi)x = A z - 0 + 0 - k
  = 0` (using :math:`A\Pi = 0`, :math:`\Pi(I - \Pi) = 0`, :math:`A k = 0`,
  :math:`\Pi k = k`), and :math:`x \neq 0`, since :math:`x = 0` would put
  :math:`(I - \Pi)z = k` in both :math:`\ker A` and its
  :math:`G`-orthogonal complement.  So :math:`A + \Pi` is singular.

*On a consistent source its inverse returns the minimum-*:math:`G`*-norm
member.*  Let :math:`q \in \operatorname{range} A` and
:math:`x = (A + \Pi)^{-1} q`.  Pair the equation with every left
co-vector: :math:`L^{\mathsf T} A x + L^{\mathsf T}\Pi x = L^{\mathsf T}
q = 0`, and :math:`L^{\mathsf T} A = 0`, so :math:`L^{\mathsf T}\Pi x =
0`.  :math:`\Pi x = R c` for some :math:`c`, and :math:`L^{\mathsf T} R`
is nonsingular, so :math:`c = 0`: :math:`\Pi x = 0`.  Then :math:`A x =
q`, and :math:`\Pi x = 0` says :math:`x \perp_G \ker A`, which is the
section of :eq:`kernel-gauge-section`: the minimum-:math:`G`-norm member,
returned by one back-substitution with no projection afterwards.

``[M]`` 2026-10-31 (the orchestrator,
``scratch/membership_covector/u0/deflated_probe.py``, three singular
diffusion losses): :math:`\operatorname{cond}(A + \Pi)` 35 to 42 against
:math:`10^{17}` for :math:`A`; relative residual at most
:math:`5.8\times10^{-16}`; agreement with the bordered dense oracle
:math:`\begin{pmatrix} A & R \\ (GR)^{\mathsf T} & 0\end{pmatrix}` at most
:math:`9.9\times10^{-16}`; :math:`|L^{\mathsf T} R|` 0.68 to 0.96.
Re-measured for this page (2026-10-31, ``-O``, the worktree at
``119383f9``): the 8-cell mirror slab with the one-group pure scatterer
reads :math:`\operatorname{cond}(A) = 1.01\times10^{17}`,
:math:`\operatorname{cond}(A + \Pi) = 35.3`, a reciprocal-condition
estimate 0.0145 and a smallest singular value of :math:`L^{\mathsf T}R`
of 0.960; the two-group ``g2_only`` mixture reads
:math:`6.60\times10^{16}`, 38.5 and 0.859.  The semisimplicity test is
:attr:`PredictedKernel.is_semisimple
<orpheus.numerics.fredholm.PredictedKernel.is_semisimple>`, the smallest
principal cosine between the two spans against
:data:`~orpheus.numerics.fredholm.SEMISIMPLE_RTOL` :math:`= 10^{-10}`;
``deflate`` refuses a non-semisimple kernel by name.

**Why S**\ :sub:`N` **iterates instead.**  S\ :sub:`N`'s
diamond-difference kernel is a Jordan chain: its left co-vectors are
:math:`J\Phi` with :math:`J = -(\Omega\cdot\hat n_f)A_f` on the trace
(:ref:`sn-loss-kernel-predicted`), and

.. math::

   (J\Phi)^{\mathsf T}\Phi \;=\; -\sum_{\text{trace slots}}
   (\Omega_n\cdot\hat n_f)\,A_f\,\varphi^2 \;=\; 0 ,

because every mode's inflow and outflow values have equal magnitude (the
sawtooth and the mirror pair them), so the net boundary current of
:math:`\varphi^2` vanishes.  ``[M]`` (the numerics-investigator,
``scratch/membership_covector/u0/left_basis/MEMO.md``)
:math:`\max|(J\Phi)^{\mathsf T}\Phi| \le 4.8\times10^{-16}` on 9 of 9
cases.  :math:`L^{\mathsf T}R = 0` puts :math:`\ker A` inside
:math:`\operatorname{range} A`, so :math:`A + \Pi` is singular and no
oblique spectral projector exists.  S\ :sub:`N` never factorises its loss
anyway: it inverts by sweeps, solves to its tolerance, and projects the
returned state with :math:`I - \Pi`, which is residual-neutral and needs
no semisimplicity.  Its verdicts record
``NotApplicable("SN inverts its loss by sweeps, never a factorisation: no condition estimate")``
as their conditioning.  The physical (absorbing-chain) kernels of
diffusion and the infinite medium are semisimple (the
:math:`|L^{\mathsf T}R|` above), which is what lets those two methods
factorise.

.. (verification note, no vv-status: the markers are owed) The two theorems above are linear algebra; the
   shipped realisation is gated by tests/gates/numerics/test_fredholm_verdict.py
   V7a (the deflated inverse equals the bordered dense oracle; arm
   deflate_euclidean, R R^T in place of Pi, reddens it) and V7b (a Jordan
   fixture is refused by the fragment "semisimple"), and end to end by the
   diffusion D2 and homogeneous H2 rows.  None carries a verifies marker
   for this label yet.

**The kernel is predicted modulo** :math:`\ker G`.  The question is
posed on the Hilbert space whose metric is :math:`G`.  A coordinate the
metric does not weigh (a tangential slot of a trace space,
:math:`\Omega\cdot\hat n = 0`) is in :math:`\ker G`: no norm, pairing or
source sees it, and when the loss also leaves its row and column at zero
it is a dimension of :math:`\ker A` that is not a freedom of the answer.
A prediction is therefore the kernel modulo :math:`\ker G`, and a
``Solve`` beside such slots is honest.  ``[M]`` 2026-10-31 (qa): the
``product(4,4)`` quadrature on a 2-D all-mirror :math:`(3,4)` box has a
dense nullity of 112, all of it tangential, and its every reflection
orbit has a tangential ordinate, so the diamond-difference predictor
returns the trivial kernel with that reason (``119383f9``).  The
tangential component and the genuine one are separated exactly by the
metric's zero set (:ref:`sn-loss-kernel-the-gauge`).

**What every answer records.**  :class:`~orpheus.numerics.outcome.ExitReport`
carries the verdict as ``solvability`` (and ``DiffusionResult`` and
``HomogeneousResult``, which have no exit report, carry it as a field of
the same name): ``Solve(because, conditioning)``
or ``Gauge(projector, pairing, because, conditioning)``
(:class:`~orpheus.numerics.fredholm.Solve`,
:class:`~orpheus.numerics.fredholm.Gauge`).  ``because`` is the
predictor's witness in words (the absorption-free classes, the reflective
axes); ``pairing`` the measured cosine; ``conditioning`` an
:class:`~orpheus.numerics.evidence.Evidence` member, ``Measured`` with
LAPACK's reciprocal-condition estimate
(:attr:`MatrixInverseOperator.reciprocal_condition
<orpheus.numerics.matrix_inverse_operator.MatrixInverseOperator.reciprocal_condition>`:
``gecon`` on the ``getrf`` factors with :math:`\lVert A\rVert_1` read
before ``lu_factor(overwrite_a=True)`` destroys :math:`A`,
:math:`O(n^2)` on top of the factorisation) on diffusion and the infinite
medium, ``NotApplicable`` on S\ :sub:`N`.  A near-singular posing (a
small but non-zero removal, :math:`\Sigma_a = 10^{-14}`) is regular by
the predicate, which reads exact zeros of declared data: it is solved,
and its conditioning is recorded, never judged (the plan's ruling R3.4).
The evidence sum moved from :mod:`orpheus.numerics.outcome` to
:mod:`orpheus.numerics.evidence` in U0, because the verdict, which ranks
below the outcome in the numerics concept order, carries it too.

**Where each piece lives.**

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - object
     - what it is
   * - :class:`~orpheus.numerics.fredholm.PredictedKernel`
     - ``space``, ``right`` (summands spanning :math:`\ker A`), ``left``
       (summands spanning :math:`\ker A^{\mathsf T}`, co-vectors),
       ``because``; ``projector``, ``dimension``, ``consistency``,
       ``is_semisimple``, ``deflate``, ``rebased`` (onto a coupled space
       whose flat chart begins with this one), ``H``, ``+`` (two kernels
       on one space).  ``of_closed_blocks`` mints one mode per closed
       block of an assembled matrix: the block's null vector by one SVD,
       the left co-vector by :math:`w_C^{\mathsf T}A_{CC} = 0` and one
       transposed solve on the feeders, :math:`A_{TT}^{\mathsf T} w_T =
       -A_{CT}^{\mathsf T} w_C`, refusing a block whose nullity is not one
   * - :func:`~orpheus.numerics.fredholm.fredholm_alternative`
     - :eq:`fredholm-posing-alternative` on a kernel and a source
   * - :class:`~orpheus.numerics.fredholm.NoSolution`
     - a ``ValueError``; its message names the annihilator that read and
       says "the posing has no steady solution"
   * - ``OperatorPencil(lhs, rhs, kernel=...)``
     - the loss's predicted kernel on the pencil; ``None`` for a pencil
       whose kernel was not predicted (a fixture, an opaque pair), whose
       questions then refuse to give a verdict
   * - :meth:`EigenPosing.solvability <orpheus.numerics.posing.EigenPosing.solvability>`,
       :meth:`SourcePosing.solvability <orpheus.numerics.posing.SourcePosing.solvability>`,
       :meth:`SourcePosing.of_pencil <orpheus.numerics.posing.SourcePosing.of_pencil>`
     - the two questions' verdicts, derived from the pencil's kernel
   * - :func:`~orpheus.transport.absorbing_chain.absorption_free_closed_classes`
     - the structural predicate on declared data (transport):
       :class:`~orpheus.transport.absorbing_chain.ClosedClass` ``(members,
       feeders)`` with ``energy_vectors(mixture)``, and the removal
       :func:`~orpheus.transport.absorbing_chain.removal_matrix`
       :math:`K = \operatorname{diag}\Sigma_t - S_0^{\mathsf T} - 2S_2^{\mathsf T}`
       (the multiplicity named
       :data:`~orpheus.transport.kernels.N2N_MULTIPLICITY`).  A face
       conserves iff it is a deck or its condition's ``return_fraction``
       is exactly 1.0; net removal is summed with ``math.fsum`` from the
       declared channels

**What was tried first, and why each was refuted.**

* **R2, "the method decides by whether its kernel is physical"** (the
  plan's ruling of 2026-10-30, before R3): S\ :sub:`N` gauges its
  discretization kernel, diffusion and the infinite medium refuse their
  physical one.  Refuted for the question *which posings have a
  solution* by R3: the split is a heuristic about the kernel's origin,
  and the answer depends on the source.  A closed pure scatterer with a
  balanced source (:math:`\int q = 0` against the class's co-vector) has
  a steady solution that R2 refuses (``[M]`` 2026-10-30, the plan's R3
  battery on the diffusion 8-cell mirror slab: a pairing of
  :math:`1.5\times10^{-17}`, the gauged member agreeing with a bordered
  solve to :math:`2.6\times10^{-14}`), and whether a posing is solvable
  depends on its source, which the split never reads.  The FACT R2
  establishes survives inside R3: physical and discretization kernels
  differ in their left co-vectors (bulk-carrying against trace-only),
  which is what makes a bulk source consistent with the second and not
  the first.
* **The cancellation ratio** :math:`|\langle w, q\rangle| / \langle |w|,
  |q|\rangle` **as the consistency statistic.**  Refuted for the question
  *does this statistic separate consistent from inconsistent sources*:
  it divides noise by noise when a co-vector carries round-off where it
  should be zero.  ``[M]`` (the test-architect, spec section 7) on a
  dense-SVD diamond-difference basis, whose vectors carry about
  :math:`10^{-15}` on the bulk, a bulk-only source read 0.70 at
  :math:`c = 0.9` and 0.29 on a balanced :math:`c = 1` source, both
  consistent; the cosine on the declared support reads
  :math:`2.4\times10^{-15}` and :math:`1.1\times10^{-15}` there.
* **LU, then project.**  Refuted for the question *can a factorising
  method solve a singular posing and gauge afterwards*: on an exactly
  singular :math:`A` the factorisation's behaviour is pivot luck.
  ``[M]`` 2026-10-30, diffusion on the 8-cell mirror slab: the last pivot
  was :math:`10^{-17}`, not zero, the exact-zero refusal never fired, and
  the resolvent returned :math:`\max|A^{-1}q| = 1.73\times10^{17}` in
  silence; the infinite medium's :math:`2\times2` loss ``diag(0.1, 0)``
  hit an exact zero pivot and raised ``LinAlgError``.  The same posing
  answered three ways depending on round-off is not a decision.
  :math:`A + \Pi` has no such dependence (condition 35 to 42).
* **Per-entry emission probes for the eigen verdict** (the first U0
  wiring, uncommitted, reviewed 2026-10-31).  Each eigen entry built a
  probe of the range of :math:`F` (a uniform flux's fission emission) and
  the adjoint entries a probe of the range of :math:`F^{\mathsf H}`, and
  paired it with the posing's own annihilators.  Refuted for the question
  *does the adjoint eigen verdict refuse where it must*: the daggered
  annihilators are :math:`G e` for :math:`e \in \ker A`, and
  :math:`\langle Ge, G^{-1}F^{\mathsf T}Gx\rangle = (Fe)^{\mathsf T}Gx =
  0` for every :math:`x` whenever the class carries no fission, so the
  adjoint reading was identically zero and could never refuse.  ``[M]``
  qa (``scratch/membership_covector/u0/review/qa.md``, F1), a 2-group
  mirror slab whose fission emits into an absorption-free group:
  ``solve_sn`` refused, ``solve_sn_adjoint`` returned
  :math:`\lambda = 0.9999999999999987` at every ``max_outer`` (5, 20,
  200), a value fixed by the start, with a Rayleigh gap of 0.769 after
  gauging against 0.0 without.  The elegance review found the verdict
  decided at 9 entry sites, one of them on a different operator than the
  one its posing inverts (the multiplying source's verdict computed on
  :math:`A` while its posing is :math:`A - F`, correct only under an
  unstated lemma), and the outcome's gauge stored apart from the posing's
  kernel.  The user's ruling the same day: the posing derives the
  verdict from the pencil, and the condition
  :eq:`fredholm-eigen-whole-pencil` replaces the probes; the row
  ``test_S11b_the_adjoint_refuses_exactly_where_the_forward_does``
  reddens under the arm that restores the adjoint-only reading.
* **A flat-unit left co-vector** :math:`w = \flat(\mathbf 1_C)` (the
  integral of the class) **for diffusion.**  Refuted for the question *is
  the left kernel the class integral*: the trace rows and the feeder
  groups carry the absorbing-chain probability, not 0 or 1.  ``[M]``
  (spec fact F1) :math:`\cos(w, \flat(\mathbf 1)) = 0.937`, and a trace
  source paired through it is wrong by 0.26
  (:ref:`diffusion-fredholm-verdict`).

.. _fredholm-near-kernel-witness:

The near-kernel witness: the predicted kernel, checked by measurement
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The verdict of :ref:`fredholm-posing-verdict` reads a kernel each method
PREDICTS from declared structure.  This section is the instrument that
checks the prediction: :class:`~orpheus.numerics.near_kernel.NearKernel`
measures an operator's spectrum at zero (its right and left near-null
vectors, their count, and the gap that separates them from the rest of
the spectrum), and the gates assert that what it measures is what the
method predicted.  It is the space-membership campaign's unit U3b
(2026-10-31; the plan is ``.claude/plans/space_membership_covector_gauge.md``,
sections "U3b — route measurements" and "U3b — rulings and design"; the
gate specification is
``scratch/membership_covector/u3b/gate_spec.md``, section 2).

**Key facts.**

* The witness CHECKS; it never decides.  No production code path reads
  it.  The user's ruling R3 (2026-10-30) is *"Fredholm as the decision
  rule, kernel measurement as witness."*
* Two routes return one result type.  The **dense route**
  (:meth:`NearKernel.dense <orpheus.numerics.near_kernel.NearKernel.dense>`)
  takes the singular value decomposition of the assembled operator and
  counts the singular values at or below
  :data:`~orpheus.numerics.near_kernel.RANK_RTOL` :math:`= 10^{-10}` times
  the largest.  The **block route**
  (:meth:`NearKernel.of_splitting <orpheus.numerics.near_kernel.NearKernel.of_splitting>`)
  runs block subspace iteration on the averaged splitting map
  :math:`P = (I + M^{-1}N)/2`, whose eigenvalue-1 space is exactly
  :math:`\ker A`.  :meth:`NearKernel.measure
  <orpheus.numerics.near_kernel.NearKernel.measure>` takes the dense route
  up to :data:`~orpheus.numerics.near_kernel.DENSE_LIMIT` :math:`= 3000`
  degrees of freedom and the block route above it.
* The left vectors are the fixed points of the DUAL split's averaged map
  :math:`(I + M^{-\mathsf T}N^{\mathsf T})/2`, which are
  :math:`\ker A^{\mathsf T}` itself.  The transpose of the forward map has
  different fixed points.
* Both counts are taken modulo :math:`\ker G`, and the left vectors are
  returned as their Riesz representatives :math:`G^{+}\ker A^{\mathsf T}`,
  the coordinates
  :attr:`PredictedKernel.H <orpheus.numerics.fredholm.PredictedKernel.H>`
  holds.  A containment check against a prediction is then a plain span
  comparison.
* The witness is PREDICTOR-BLIND: no parameter names a dimension, a
  projector or a kernel; the block sizes itself, and :math:`\sigma_{\max}`
  comes from the witness's own power iteration.
* ``[M]`` 2026-10-31, against numpy's dense SVD of the production loss:
  the S\ :sub:`N` mirror boxes have kernels of dimension 2, 3, 12 and 14,
  and the witness counts each one on both routes.

Why the verdict is predicted and the witness only checks
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

A measured rank is a threshold decision.  A singular value of
:math:`10^{-15}\sigma_{\max}` is zero in exact arithmetic or is a small
genuine singular value, and nothing in the matrix says which; the answer
depends on a cut chosen against round-off.  A production verdict that
depended on such a cut would change with the mesh, the quadrature and
the floating-point reduction order.  The prediction has no cut: it reads
exact zeros of declared data (the absorption-free closed classes, the
conserving faces, the diamond-difference sawtooth), so the same posing
always receives the same verdict.  What a prediction cannot do is notice
that it is wrong.  A predictor that loses a mode decides ``Solve`` on a
singular operator, and one that invents a mode gauges away a freedom the
answer does not have.  The witness is the measurement that would see
both, run in the gates where a threshold is an instrument's setting and
not a production decision.  The cut is safe there because every measured
case separates by many decades (the gaps below).

The witness must not be sized by the prediction it checks (the
instrument doctrine's X4: two spellings of one quantity agree
tautologically).  A block route started with :math:`k` vectors, where
:math:`k` is the predicted dimension, would return :math:`k` whatever the
operator holds, and a witness that projected out the predicted kernel
first could only confirm it.  So no argument of the witness carries a
dimension, a projector or a kernel: the row
``test_W4_the_block_route_is_predictor_blind_by_signature`` asserts this
on the signature of ``of_splitting``, and the row
``test_SW2_the_witness_is_predictor_blind`` mutates the S\ :sub:`N`
predictor and asserts that the witness's answer does not move (below).

The dense route
"""""""""""""""

:meth:`NearKernel.dense <orpheus.numerics.near_kernel.NearKernel.dense>`
assembles the operator on its flat chart (the assembly functor's
``dense``, :ref:`assembly-why-matrix-inverse-chooses-dense`) and takes
:math:`A = U\Sigma V^{\mathsf T}`.  With
:math:`\sigma_1 \ge \dots \ge \sigma_n`, the near-null set is

.. math::

   \mathcal N = \{\, i : \sigma_i \le \texttt{RANK\_RTOL}\;\sigma_1 \,\},
   \qquad k = |\mathcal N| ,

the right near-null vectors are the last :math:`k` columns of :math:`V`
and the left ones the last :math:`k` columns of :math:`U`.  The route
reports two singular-value statistics.  ``singular_gap`` is
:math:`\sigma_{n-k}/\sigma_{n-k+1}`, the ratio of the smallest singular
value above the cut to the largest one below it (``inf`` when the null
singular values are exactly zero, ``None`` with no kernel).
``sigma_min`` is :math:`\sigma_{n-k}`, the smallest singular value
ABOVE the kernel: the operator's conditioning on the kernel's complement
is :math:`\sigma_{n-k}/\sigma_1`.  The route's own reading of how null its
vectors are, ``stop_residual``, is
:math:`\max_z \lVert A z\rVert/\sigma_1` over the returned right vectors.

The threshold :math:`10^{-10}` is a cut between two measured populations,
not a tuning knob.  ``[M]`` 2026-10-31 (the test-architect,
``scratch/membership_covector/u3b/ta/p2_dense_family.py``): on the four
S\ :sub:`N` mirror boxes the null cluster lies at
:math:`\sigma_k/\sigma_1 \le 4.44\times10^{-16}` and the next singular
value at :math:`\sigma_{k+1}/\sigma_1 \ge 1.02\times10^{-3}`; on the three
singular diffusion posings at :math:`\le 3.63\times10^{-17}` and
:math:`\ge 2.37\times10^{-2}`.  The cut sits more than five decades
inside each side.

Because the dense route and the gates' oracle both call
``np.linalg.svd``, the dense rows are near-tautological in their
arithmetic.  They pin what the route ADDS to the decomposition: the rank
cut, the quotient by :math:`\ker G`, the coordinates of the left vectors
and the gap statistic.  Every mutation arm of the battery (below) is
aimed at one of those.

The cost bounds the route.  ``[M]`` 2026-10-31 (the plan's route
measurements, on the thick S\ :sub:`N` boxes): assembly plus SVD takes
14 s at :math:`n = 2304` (10.9 s assembly, 3.2 s SVD) and 217 s at
:math:`n = 7680` (66.9 s and 150 s).  ``DENSE_LIMIT = 3000`` is set from
those two points; above it a gate takes the block route.

The block route: the eigenvalue-1 space of the averaged splitting map
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

At scale the operator is not assembled.  What S\ :sub:`N` does have is a
splitting :math:`A = M - N` whose implicit part inverts cheaply:
:math:`M^{-1}` is the sweep (the Strategy's ``Splitting``, which labels
each loss term implicit or explicit).  Source iteration is the
map :math:`x \mapsto M^{-1}Nx`.  Its fixed points are the kernel:

.. math::

   M^{-1}N x = x
   \iff N x = M x
   \iff (M - N)x = 0
   \iff A x = 0 ,

using only that :math:`M` is invertible.  So :math:`\ker A` is the
eigenvalue-1 space of :math:`M^{-1}N`, and finding the kernel is finding
that eigenspace by iterating the sweep, which is what a matrix-free
method can afford.

**The averaging, and the** :math:`\lambda = -1` **modes.**  Iterating
:math:`M^{-1}N` itself does not isolate the kernel.  A power or subspace
iteration converges to the eigenvalues of largest MODULUS, and on the
Jacobi splitting of a mirror box :math:`M^{-1}N` has eigenvalues at
:math:`-1`, the Jacobi boundary's mirror-odd modes.  They have modulus 1 and are not in the
kernel.  ``[M]`` (the explorer's blast set,
``scratch/membership_covector/u3b/blast_set.md``) the Jacobi splitting
has 12 eigenvalues at :math:`-1` on the LS4 :math:`n_g = 2` box and the
Gauss–Seidel splitting has none.  The witness therefore iterates the
averaged map

.. math::

   P = \tfrac12\bigl(I + M^{-1}N\bigr) .

If :math:`M^{-1}N v = \lambda v` then :math:`Pv = \tfrac{1+\lambda}{2}v`:
:math:`P` has the same eigenvectors, with eigenvalue :math:`1` exactly
where :math:`\lambda = 1` (so :math:`Px = x \iff Ax = 0`), eigenvalue
:math:`0` where :math:`\lambda = -1`, and
:math:`|(1+\lambda)/2| < 1` for every other :math:`\lambda` in the
closed unit disc (the disc :math:`|(1+\lambda)/2 - \tfrac12| \le
\tfrac12` touches the unit circle only at 1).  When the source iteration
is a contraction off its kernel, the eigenvalue 1 of :math:`P` is
therefore isolated, every other eigenvalue lies strictly inside the unit
disc, and subspace iteration on :math:`P` converges to :math:`\ker A`
whatever the schedule.  The averaging is not a convergence accelerator
(it slows the decay of the modes near :math:`\lambda = 1`); it moves the
spurious unit-modulus modes to the centre of the disc.

``[R]`` One more condition is implicit.  Subspace iteration converges to
an eigenspace when the eigenvalue is semisimple.  The eigenvalue 1 of
:math:`P` is the eigenvalue 0 of :math:`M^{-1}A`, whose left null vectors
are :math:`M^{\mathsf T}\ker A^{\mathsf T}`, so it is semisimple iff
:math:`L^{\mathsf T}MR` is nonsingular (with :math:`R`, :math:`L` bases of
:math:`\ker A`, :math:`\ker A^{\mathsf T}`).  This is a different
condition from the semisimplicity of :math:`A` itself
(:math:`L^{\mathsf T}R`, which fails for S\ :sub:`N`'s diamond-difference
kernel, "Why S\ :sub:`N` iterates instead" above).  No gate asserts it
directly.  Two measurements bear on it on the S\ :sub:`N` boxes.  The
block route converges on every case below, diamond-difference kernels
included.  And the dense eigenvalues of :math:`M^{-1}N` at 1 sit within
about :math:`10^{-14}` of it in the full multiplicity (``[M]`` 2026-10-31,
``scratch/membership_covector/u3b/route_probe.py``: 2, 3, 12 and 14 of
them on the LS2 and LS4 boxes, the next one at least :math:`0.048` away),
where a Jordan pair at 1 would split under round-off by about
:math:`\sqrt{\varepsilon} \approx 10^{-8}`.

**Why a block, and why the block grows.**  The kernel's eigenvalue is
REPEATED (14 copies on the LS4 :math:`n_g = 2`, :math:`c = 1` box).  In
exact arithmetic a single Krylov vector holds one component in each
eigenvector of a repeated eigenvalue, so a single-vector method sees one
copy of it per run and recovers more only through round-off.  ``[M]``
(the plan's route measurements) ARPACK on :math:`P` found 7 of the 14.  The
witness iterates a BLOCK of :math:`b` orthonormal vectors,
:math:`X \leftarrow \operatorname{qr}(PX)`, and every 10 applications
performs a Rayleigh–Ritz step: the eigenpairs :math:`(w_j, y_j)` of the
:math:`b\times b` matrix :math:`X^{\mathsf T}PX`, the Ritz vectors
:math:`Xy_j`, and their residuals
:math:`\lVert PXy_j - w_jXy_j\rVert/\lVert Xy_j\rVert`.  A Ritz pair is
counted when :math:`|w_j - 1| \le 10^{-8}`.  The block starts at
:math:`b = 8` and doubles (with fresh random columns) whenever the count
exceeds :math:`b - 4`: a block that is nearly filled by the eigenvalue 1
cannot show whether more copies remain, so the block, not the caller,
decides its size.  On the 14-dimensional kernel the block grows
:math:`8 \to 16 \to 32`.

**The stop, and its separation certificate.**  The iteration stops when
three things hold at one Rayleigh–Ritz step: the count equals the count
at the previous step; every counted pair's residual is at most
:math:`10^{-12}`; and the largest UNCOUNTED Ritz value is separated from
1, meaning its residual is at most half its distance from 1,

.. math::

   r_j \;\le\; \tfrac12\,\bigl(1 - |w_j|\bigr) ,
   \qquad j = \text{the uncounted Ritz value of largest modulus.}

The certificate is what makes "the count stopped changing" a statement
about :math:`P` rather than about the iteration's progress.  For a normal
map a Ritz value :math:`w` with residual :math:`r` lies within :math:`r`
of an eigenvalue, so a residual below half the distance to 1 says the
eigenvalue it approximates is not 1, and no copy of the eigenvalue 1 is
hiding among the uncounted values.  ``[R]`` :math:`P` is not normal, and
for a non-normal map the bound carries the eigenvector condition number
(Bauer–Fike), so the certificate is a separation test calibrated on the
measured cases, not a proof.  Without it the
stop is vacuous at count 0 (the first of the two defects below).  The
returned basis is real: the eigenvalue 1 is real, so a complex Ritz
vector of it spans its eigenspace through its real and imaginary parts,
and the basis is the range of those parts (an SVD with a rank cut, never
a truncation to the first :math:`k` columns).  The route also reports
``splitting_gap`` :math:`= 1 - |w_{k+1}|`, the distance from 1 to the
rest of :math:`P`'s spectrum, and :math:`\sigma_{\max}` by its own power
iteration on :math:`A^{\mathsf T}A` (at most 500 steps, stopping at a
relative change of :math:`10^{-10}`).  ``[M]`` (spec section 2.1, W5, the test-architect's p3 on three
S\ :sub:`N` slabs) :math:`\sigma_{\max}` read as the spectral radius of
:math:`A` is 2 to 5 times low (13.7 against 27.6, 24.2 against 92.3,
60.6 against 324.6), which is why the power iteration
runs on :math:`A^{\mathsf T}A`.

**Two gaps, two names.**  ``singular_gap``
(:math:`\sigma_{k+1}/\sigma_k`, dense route) is a property of :math:`A`.
``splitting_gap`` (:math:`1 - |w_{k+1}|`, block route) is a property of
the splitting as well: the Jacobi and Gauss–Seidel schedules of one
posing give different values (0.02543 against 0.03199 on LS4
:math:`n_g = 2`, :math:`c = 0.9`).  It measures how fast the averaged source iteration converges once its
kernel is deflated, which is a fact about the Strategy, and it is recorded only on the witness's result: the
``IterationRecord`` gains no field (the record already carries the
observed ``contraction_ratios``), and the verdict's ``conditioning`` slot
never holds it.  One field per question (anti-pattern 33).

**The left vectors: the dual split's map, never the transpose of the
forward one.**  The left null vectors are :math:`\ker A^{\mathsf T}`, and
the transpose of the splitting is a splitting of :math:`A^{\mathsf T}`:
:math:`A^{\mathsf T} = M^{\mathsf T} - N^{\mathsf T}`.  Its averaged map
is

.. math::

   P_{\mathrm{dual}} = \tfrac12\bigl(I + M^{-\mathsf T}N^{\mathsf T}\bigr) ,
   \qquad
   P_{\mathrm{dual}}\,y = y
   \iff M^{\mathsf T}y = N^{\mathsf T}y
   \iff A^{\mathsf T}y = 0 ,

so its fixed points are the left kernel itself.  The transpose of the
forward map is a different operator,
:math:`P^{\mathsf T} = \tfrac12(I + N^{\mathsf T}M^{-\mathsf T})`, and its
fixed points are :math:`z` with :math:`N^{\mathsf T}M^{-\mathsf T}z = z`;
writing :math:`z = M^{\mathsf T}y` turns that into
:math:`A^{\mathsf T}y = 0`, so the fixed points of :math:`P^{\mathsf T}`
are :math:`M^{\mathsf T}\ker A^{\mathsf T}`, not :math:`\ker A^{\mathsf T}`.
``[M]`` (spec section 2.1, the arm ``adjoint_order``) the left containment
under the transposed forward map reads 0.70 on the S\ :sub:`N` feeder slab
and 0.30 on the thick slab, against :math:`2\times10^{-13}` and
:math:`1.6\times10^{-9}` with the dual split's map.  The route builds the
dual map from ``inverse.dual()`` and ``lagged.dual()``, the algebra's
transpose door, so on S\ :sub:`N` it reads the transposed sweep
:math:`(L+C)^{-\mathsf T}` (#616, :ref:`loss-rep-multid-transposed-sweep`),
which before 2026-10-31 existed in one dimension only.  That dependency is
why #616 was built first.

The route requires that ``implicit`` inverts and that both parts
transpose; ``of_splitting`` refuses an implicit part that does not
invert, by name.  The S\ :sub:`N` operators act on the full-field
carrier, so a gate passes them through ``FlattenedOperator``, which
inverts and transposes exactly when its inner operator does
(:ref:`flattened-operator-inverse-transpose`).

``[M]`` 2026-10-31 (the plan's route measurements, a prototype of the
route in ``scratch/membership_covector/u3b/block_probe.py`` and
``thick_probe.py``; the stop there is :math:`\lVert Az\rVert/\sigma_{\max}
< 10^{-12}`): on the LS4 :math:`n_g = 2`, :math:`c = 1` box the block
iteration finds 14 of 14 right and 14 of 14 left vectors, contained in
the dense kernels to :math:`\le 4.4\times10^{-12}`, in about 4,500 sweep
applications.  On the thick boxes:

.. list-table::
   :header-rows: 1
   :widths: 30 12 10 18 16 14

   * - box (LS4, :math:`c = 1`, mirror on every face)
     - :math:`n`
     - :math:`\dim\ker A`
     - sweep applications
     - containment
     - :math:`P`'s gap
   * - 3.2 mean free paths, :math:`8\times8`
     - 2,304
     - 7
     - 3,380
     - :math:`1.2\times10^{-10}`
     -
   * - 12.8 mean free paths, :math:`16\times16`
     - 7,680
     - 7
     - 7,410
     - :math:`2.5\times10^{-10}`
     - 0.0087

The 12.8-mean-free-path box is above ``DENSE_LIMIT`` and its dense
oracle costs 217 s, so it is evidence recorded here and not a gate row;
the 3.2-mean-free-path box carries the thick regime in the gates, with a
dense oracle.

The two quotients
"""""""""""""""""

**Modulo** :math:`\ker G`.  A coordinate whose metric weight is zero
(the tangential trace slots of a closed face, :math:`\Omega\cdot\hat n =
0`) lies outside the Hilbert space the question is posed on
(:ref:`fredholm-posing-verdict`, "The kernel is predicted modulo
:math:`\ker G`").  A near-null vector supported only there is not an
element of that space, so both counts are taken on the :math:`G > 0`
coordinates: of an orthonormal basis :math:`B` of the raw near-null
space, the route keeps the directions along which :math:`B` restricted to
:math:`G > 0` has a singular value above :math:`10^{-8}`, and
re-orthonormalises them.  The tolerance is absolute because it is judged
on an orthonormal basis.  ``[M]`` (the test-architect's probe p1) the
``product(4,4)`` quadrature on a 2-D mirror :math:`(3,4)` box has 112
tangential trace slots with zero metric and zero rows and columns of
:math:`A`, so the raw nullity is at least 112.  The block route must
quotient on its OUTPUT as well: the production sweep writes into the
:math:`\ker G` slots (``[M]`` p1b, values up to 1.75), so a route that
assumed they stay zero would miscount.

**The left coordinates.**  A left null vector :math:`y` of :math:`A` is a
co-vector (:ref:`spaces-covector`); its Riesz representative is
:math:`G^{+}y`, which is what
:attr:`PredictedKernel.H <orpheus.numerics.fredholm.PredictedKernel.H>`
holds as its right summands (:math:`\ker A^{\mathsf H} =
G^{-1}\ker A^{\mathsf T}`, above).  ``NearKernel.left`` is returned in
those coordinates, an orthonormal basis of :math:`G^{+}\ker
A^{\mathsf T}` modulo :math:`\ker G`, so checking a prediction's left
half is a span comparison with ``kernel.H.right`` and no metric
arithmetic in the gate.  The order matters: the quotient is judged on
the orthonormal, UNRAISED basis, and only then are the kept directions
multiplied by :math:`G^{+}` and re-orthonormalised (the second defect
below).  The metric must be diagonal: the witness reads it through the
kernel gauge's one declared door,
:func:`~orpheus.numerics.kernel_projection_gauge.diagonal_metric`.

The result type
"""""""""""""""

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - field
     - what it holds
   * - ``right``
     - :math:`(n, k)`, an orthonormal basis of the measured
       :math:`\ker A` modulo :math:`\ker G`; ``dimension`` is :math:`k`
   * - ``left``
     - an orthonormal basis of :math:`G^{+}\ker A^{\mathsf T}` modulo
       :math:`\ker G` (the coordinates of ``PredictedKernel.H``)
   * - ``sigma_max``
     - :math:`\sigma_1`: the SVD's on the dense route, the power
       iteration's on the block route
   * - ``sigma_min``
     - dense route: :math:`\sigma_{k+1}`, the smallest singular value
       above the kernel; ``None`` on the block route
   * - ``singular_gap``
     - dense route: :math:`\sigma_{k+1}/\sigma_k`
   * - ``splitting_gap``
     - block route: :math:`1 - |w_{k+1}|` of :math:`P`
   * - ``stop_residual``
     - :math:`\max\lVert Az\rVert/\sigma_{\max}` over the right vectors
   * - ``route``
     - ``"dense"`` or ``"block"``

What the gates measure
""""""""""""""""""""""

Three files, ordered as a ladder: the primitive on domain-free matrices,
then the two methods' production operators, each row declaring the rows
it rests on.

* **The primitive** (``tests/gates/numerics/test_near_kernel.py``,
  level L0).  The witness is pinned against matrices with CHOSEN singular
  structure (a verified primitive is trusted against a domain-free closed
  form, never only against an in-domain solver).  W1:
  :math:`A = U\operatorname{diag}(s)V^{\mathsf T}` with seeded orthogonal
  :math:`U, V` (:math:`n = 40`), :math:`s` geometric from 10 to 0.05 then
  :math:`k \in \{0, 1, 3, 7\}` exact zeros; the dense route returns
  dimension :math:`k`, the spans of the last :math:`k` columns of
  :math:`V` and :math:`U`, and a gap :math:`\ge 10^{10}`.  W2: a diagonal
  :math:`G` (entries 0.5 to 4) with three exact zeros, whose rows and
  columns of :math:`A` are zeroed: three raw null vectors supported on
  :math:`\ker G` are not counted, and the left vectors are the
  :math:`G^{+}` images.  W3: a splitting whose :math:`M^{-1}N` has a
  chosen spectrum, :math:`k \in \{1, 3, 14\}` eigenvalues at 1, three at
  :math:`-1`, the rest in :math:`|\lambda| \le 0.9` (:math:`n = 60`); the
  block route returns exactly :math:`k`, not :math:`k + 3`, the right span
  of the chosen eigenvectors, the left span of :math:`\ker A^{\mathsf T}`,
  and ``splitting_gap`` :math:`= 1 - \max|(1+\lambda_j)/2|` over the rest
  (relative :math:`10^{-6}`); :math:`k = 14` from a starting block of 8
  exercises the growth.  W4: the signature of ``of_splitting`` names no
  dimension, kernel, projector or block size.  W5: the block route's
  :math:`\sigma_{\max}` within 1 % of the SVD's.  W6, W6b: ``measure``
  takes each route on its side of ``DENSE_LIMIT`` (a counting spy per
  route, the limit read from the module).
* **Diffusion** (``tests/gates/diffusion/test_near_kernel_witness.py``,
  L1, dense route on the solver's ``pencil.lhs``).  Five posings
  covering the absorbing-chain predicate's shapes: a one-group closed
  class, a two-group class, a class with a feeder (``g2_only``, whose left
  co-vector reads the feeder's absorbing-chain probability), up-scatter
  that closes no class, and a ``white(0.999)`` wall that leaks.
  Measured dimension :math:`=` the dense SVD's :math:`=` the predicted
  (1, 1, 1, 0, 0); with a kernel the predicted right and ``.H`` spans
  contain the measured ones to :math:`10^{-12}` and the gap is
  :math:`\ge 10^{10}` (``[M]`` p2: :math:`2.87\times10^{15}`,
  :math:`6.54\times10^{14}`, :math:`1.71\times10^{15}`); without one,
  :math:`\sigma_{\min}/\sigma_{\max}` equals the dense value
  (:math:`9.86\times10^{-3}` and :math:`2.37\times10^{-5}`, the second a
  near-singular control).
* **S**\ :sub:`N` (``tests/gates/sn/operators/test_near_kernel_witness.py``,
  L1).  The production splitting
  ``Splitting.from_schedule(system, resolve_schedule(problem, schedule))``,
  implicit part and summed lagged parts, each in a ``FlattenedOperator``.

  - **S-W1**, dense route, the four mirror boxes of
    :ref:`sn-loss-kernel-predicted` (``T._mesh((3, 4), mirror², ...)``):

    .. list-table::
       :header-rows: 1
       :widths: 30 12 10 16 16 16

       * - case
         - :math:`n`
         - :math:`k`
         - :math:`\sigma_k/\sigma_1`
         - :math:`\sigma_{k+1}/\sigma_1`
         - gap
       * - LS2 :math:`n_g = 1`, :math:`c = 0.9`
         - 208
         - 2
         - :math:`3.22\times10^{-17}`
         - :math:`1.16\times10^{-3}`
         - :math:`3.59\times10^{13}`
       * - LS2 :math:`n_g = 1`, :math:`c = 1`
         - 208
         - 3
         - :math:`2.14\times10^{-16}`
         - :math:`2.18\times10^{-3}`
         - :math:`1.02\times10^{13}`
       * - LS4 :math:`n_g = 2`, :math:`c = 0.9`
         - 1,248
         - 12
         - :math:`4.44\times10^{-16}`
         - :math:`1.02\times10^{-3}`
         - :math:`2.29\times10^{12}`
       * - LS4 :math:`n_g = 2`, :math:`c = 1`
         - 1,248
         - 14
         - :math:`4.44\times10^{-16}`
         - :math:`3.70\times10^{-3}`
         - :math:`8.32\times10^{12}`

    ``[M]`` (the test-architect's p2).  Measured dimension :math:`=`
    dense :math:`=` predicted; the predicted right span equals the
    measured one both ways to :math:`10^{-12}`; ``kernel.H.right``
    contains the measured left vectors (measured
    :math:`\le 7.1\times10^{-14}`).  The LS4 boxes have 1,248 degrees of
    freedom; the specification's earlier figure of 672 was wrong.  At
    :math:`c = 1` the physical kernel adds its modes to the
    diamond-difference ones (3 against 2, 14 against 12).
  - **S-W2**, predictor-blindness.  The physical predictor is replaced
    by a trivial one in every module that binds it (the rebind count is
    asserted), so ``problem.predicted_kernel.dimension`` reads 12 on the
    LS4 :math:`c = 1` box (the activation leg); both routes still measure
    14, and the comparison S-W1 makes would red on this input.
  - **S-W3**, the quotient on a production loss.  ``product(4,4)`` on the
    mirror box, :math:`n_g = 1`: the raw nullity is at least 112, and
    modulo :math:`\ker G` it is 0 at :math:`c = 0.9` and 1 at
    :math:`c = 1`, on both routes.  At :math:`c = 1` the predictor refuses
    today (the scope door's tangential entry,
    :ref:`sn-loss-kernel-predicted`), so the witness measures alone; the
    row is the quotient's only gate on a production loss.
  - **B-W**, the block route against the dense route, right AND left
    spans, within the tolerance derived from the route's own stopping
    residual by the Davis–Kahan / Wedin bound
    :math:`\sin\theta \le r\,\sigma_1/\sigma_{k+1}` (asserted with a
    factor 10, never a fixed :math:`10^{-10}`: ``[M]`` the thick 1-D slab
    needs :math:`1.58\times10^{-9}`); every right vector null to that
    residual; ``splitting_gap`` equal to the dense :math:`P`'s to relative
    :math:`10^{-3}`:

    .. list-table::
       :header-rows: 1
       :widths: 34 14 8 16 28

       * - case
         - schedule
         - :math:`k`
         - :math:`1 - |w_{k+1}|`
         - status
       * - LS4 :math:`n_g = 2`, :math:`c = 0.9`
         - Jacobi
         - 12
         - 0.02543
         - runs
       * - LS4 :math:`n_g = 2`, :math:`c = 0.9`
         - Gauss–Seidel
         - 12
         - 0.03199
         - strict xfail, #681
       * - LS4 :math:`n_g = 2`, :math:`c = 1`
         - Jacobi
         - 14
         - 0.07729
         - runs
       * - LS4 :math:`n_g = 2`, :math:`c = 1`
         - Gauss–Seidel
         - 14
         - 0.08726
         - strict xfail, #681
       * - 1-D feeder class, GL8, 6 cells
         - Jacobi
         - 1
         - 0.2019
         - runs
       * - 1-D thick slab, 25.6 mean free paths, GL16, 64 cells, :math:`c = 1`
         - Jacobi
         - 1
         - 0.002395
         - ``slow``
       * - 2-D thick box, 3.2 mean free paths, LS4
         - Jacobi
         - 7
         - not asserted
         - ``slow``

    The gap column is ``[M]`` (the test-architect's p7 and p9, from the
    dense :math:`P` built from production ``M.inverse()`` columns).

**The Gauss–Seidel rows are strict xfails on #681.**  On the
Gauss–Seidel schedule the implicit part is
:math:`M = (L+C) - B_{\mathrm{lower}}`, a different operator from the
bare :math:`L + C`, and its transposed solve is not built
(`#681 <https://github.com/deOliveira-R/ORPHEUS/issues/681>`_; #616
built the Jacobi arm only).  The dual split's map needs
:math:`M^{-\mathsf T}`, so the block route's left half raises
``MissingAdjoint``.  The two rows are
marked ``xfail(strict=True, raises=MissingAdjoint)``: they turn green
when #681 lands, and a strict xfail that passed would red the run, so
the deferral cannot be forgotten.  The right half needs no transpose and
the averaged map handles the Gauss–Seidel spectrum (no :math:`-1` modes),
but the row measures both halves together.

**What the merge-deciding run sees.**  The two thick rows are ``slow``
and are deselected by ``-m "not slow"``; the 1,248-degree-of-freedom LS4
rows are the block route's catchers in that run.

**The mutation battery.**  ``[M]`` 2026-10-31 (the orchestrator,
``scratch/membership_covector/u3b/carve/witness_arms.sh``, under ``-O``
and ``-m "not slow"``, over ``tests/gates/numerics/test_near_kernel.py``
and ``tests/gates/sn/operators/test_near_kernel_witness.py``; each arm
collected 26 rows, of which 22 run, 2 are deselected as ``slow`` and 2
are the Gauss–Seidel strict xfails; the witness module was restored byte
for byte after the run):

.. list-table::
   :header-rows: 1
   :widths: 22 48 30

   * - arm
     - mutation
     - red rows (of 22 running)
   * - ``no_averaging``
     - the block route iterates :math:`M^{-1}N` instead of :math:`P`
     - 9
   * - ``wrong_left_map``
     - the left route iterates :math:`P^{\mathsf T}`, the transpose of
       the forward map, instead of the dual split's map
     - 6
   * - ``fixed_block``
     - the block never grows
     - 4
   * - ``no_quotient``
     - every direction is kept, whatever its weight on :math:`G > 0`
     - 3

Every arm reddens rows, and each is aimed at one property the route adds
to the decomposition it calls (the averaging, the dual map, the adaptive
block, the quotient).

.. (verification note, no vv-status: no labelled equation here) The rows
   above are l0 (numerics) and l1 (diffusion, SN); none carries a
   verifies marker, because this section labels no equation.  The
   predicted kernels they check are derived at sn-loss-kernel-predicted
   and diffusion-fredholm-verdict.

What was tried and failed
"""""""""""""""""""""""""

Each matrix-free route below was refuted FOR the question *find the
near-kernel of the loss at scale, with its multiplicity*; the FACT each
establishes is stated beside it.  ``[M]`` 2026-10-31 on the LS4
:math:`n_g = 2`, :math:`c = 1` mirror box (14-dimensional kernel,
:math:`n = 1248`), probes
``scratch/membership_covector/u3b/{route,iterative}_probe.py``:

* **Lanczos on** :math:`A^{\mathsf T}A` (``scipy.sparse.linalg.eigsh``,
  smallest eigenvalues) did not converge in 20,000 iterations.  ``[R]``
  The reason: squaring the operator squares the condition; the bottom of
  :math:`A^{\mathsf T}A`'s spectrum is a 14-fold cluster at about
  :math:`10^{-31}\sigma_1^2` beside :math:`\sigma_{k+1}^2 \approx
  10^{-5}\sigma_1^2`, and a Krylov method aimed at the smallest
  eigenvalues of a matrix whose spectrum spans :math:`[0, \sigma_1^2]`
  reaches them only through a shift-invert the matrix-free setting does
  not have.
* **LOBPCG on** :math:`A^{\mathsf T}A` stalled at the
  :math:`\sqrt{\varepsilon}` floor (about :math:`10^{-6}` in :math:`\sigma`),
  so its gap read about :math:`10^{5}`, not the :math:`10^{10}` and more
  the dense SVD reads.  The fact: through the normal equations a singular
  value below :math:`\sqrt{\varepsilon}\,\sigma_1` is unresolvable.
* **PROPACK** (the Lanczos bidiagonalisation of :math:`A`) returned 7 of
  the 14 clustered vectors.
* **Single-vector ARPACK on the sweep operator.**  On :math:`M^{-1}N` it
  returned the :math:`\lambda = -1` modes, which have modulus 1 and are
  not in the kernel; on the averaged :math:`P` it found 7 of the 14,
  because one Krylov vector holds one copy of a repeated eigenvalue.  The
  facts: the averaging is necessary (it fixed the first failure) and not
  sufficient (it did not fix the second); together they are the block
  route's design.

**Two defects the drafted rows caught in the first implementation.**
Both were caught by the test-architect's rows, drafted from the
specification before the code (``[M]`` 2026-10-31, the orchestrator,
``-O``).

* **The quotient judged after raising.**  The first draft multiplied the
  left vectors by :math:`G^{+}` and then judged the :math:`\ker G`
  quotient on the raised columns, with a keep test relative to their
  norms (its first version effectively ``sv > 0``).  On W2's fixture,
  whose three raw null vectors are all supported on :math:`\ker G`, the
  :math:`G > 0` parts are round-off (about :math:`10^{-17}`), so the
  raised columns were tiny and not zero, and both stages kept them: the
  witness returned 3 left vectors where the quotient kernel is empty, and
  W2's span residual read 1.0 against its :math:`10^{-12}` band.  The fix
  judges the quotient on the unraised orthonormal basis with the absolute
  tolerance :math:`10^{-8}`, then raises and re-orthonormalises.
* **The vacuous stop at count 0.**  The first stop was "the count is
  unchanged over two Rayleigh–Ritz steps and every counted pair has
  converged".  With no Ritz value yet within :math:`10^{-8}` of 1, the
  count was 0 at both steps and "every counted pair" ranged over nothing,
  so the stop was true at the second check, before anything had
  converged.  W3 with :math:`k = 1, 3, 14` and W6b returned dimension 0
  against 1, 3, 14 and 3, with ``splitting_gap`` readings of
  :math:`1.85\times10^{-4}`, :math:`5.5\times10^{-5}`,
  :math:`-9.9\times10^{-6}` and :math:`-1.2\times10^{-4}`; a negative gap
  means the largest Ritz value was still above 1 in modulus, unconverged.
  The fix is the separation certificate above.

**Honest scope.**  The witness measures; it does not lift the
S\ :sub:`N` scope door (:ref:`sn-loss-kernel-predicted`).  The
class-block null-vector solve through the sweep, which would derive the
door's entries instead of refusing them, and S\ :sub:`N`'s lazy
1-norm conditioning reading, which would replace its ``NotApplicable``,
are the plan's next steps in U3b and are not built.  The block route's
cost is one sweep and one lagged action per vector per application, and
its count rests on the cut :math:`|w - 1| \le 10^{-8}`, a gate setting
like the dense route's.

The exit report — evidence, not a nullable number
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The exit measures things about the returned state, and sometimes it
measures nothing.  Before step 3 the "nothing" was a ``None``: ``[M]``
``IterationHistory.balance_defect: float | None`` carried **five**
documented meanings and ``gauge_correction`` three.  A ``None`` with five
meanings is stringly-typed dispatch wearing an absence — the consumer has
to re-derive which one applies, from context the type does not carry.

⚠ That flat type survived ONE cycle as a **view** over the Solution's
record, outcome and exit report — its two magnitudes still coming back as
``float | None`` there, which is exactly the leak the sum retires,
confined to the one property that existed to let the established readers
migrate by concept rather than on a flag day.  It was **retired at step 3's
unit U6 on 2026-09-17**, the leak with it: ``[M]`` **19**
``gauge_correction`` and **10** ``balance_defect`` reads across five files
were re-keyed onto ``exit_report.gauge`` / ``exit_report.balance`` — or
retired with the view's own test rows — and now match on the
:class:`~orpheus.numerics.evidence.Evidence` member instead of on ``is
None``.  The largest block is the SN entry-ledger gate
(``tests/gates/sn/solve/test_every_entry_gauges_its_trace.py``: five gate
functions, 11 reads), and each of them now says *which* of the
``Measured``-versus-absent states it is asserting.  The exit report is the
only surface.

:class:`~orpheus.numerics.outcome.ExitReport` replaces it with a
closed sum, one member per reason:

.. list-table:: ``Evidence = Measured | Asserted | NotApplicable | NotYet``
   :header-rows: 1
   :widths: 22 42 36

   * - member
     - what it says
     - carries
   * - :class:`~orpheus.numerics.evidence.Measured`
     - a number was measured on the returned state
     - ``value``
   * - :class:`~orpheus.numerics.evidence.Asserted`
     - no number was needed — the convergence-claim check **asserted** the
       bound, raising on a defect beyond it
     - ``bound``, ``by``
   * - :class:`~orpheus.numerics.evidence.NotApplicable`
     - the question does not arise for this posing or configuration
     - ``reason``
   * - :class:`~orpheus.numerics.evidence.NotYet`
     - open work, named by issue
     - ``issue``, ``reason``

and five members (four until the space-membership unit U0 added
``solvability``), one per thing the exit can learn.  The type's own
acceptance criterion is that **every member of the sum has a reachable
witness** — an ``Evidence`` member no entry can produce would be a branch
nothing exercises — and the right-hand column below is what the
S\ :sub:`N` evaluators shipped at U2, read off the code rather than the
design:

.. list-table:: ``ExitReport`` members
   :header-rows: 1
   :widths: 22 46 32

   * - member
     - what it records
     - which ``Evidence`` the S\ :sub:`N` entries produce
   * - ``balance``
     - the per-group balance-defect ratio :math:`\lVert R_g(A\psi -
       q)\rVert / \lVert R_g(q)\rVert` (:ref:`sn-exit-balance-projection`)
     - ``Measured`` (truncated exit); ``Asserted`` (fully converged —
       the convergence-claim check already ASSERTED the bound, so
       no forward apply is spent); ``NotApplicable`` (the source
       integrates to zero per group — the ratio is undefined);
       ``NotYet(310)`` (a moment-tailed LD interior the residual mint
       cannot express); ``NotYet(353)`` (the daggered eigen exit)
   * - ``gauge``
     - the kernel-gauge displacement :math:`\lVert\Pi\psi\rVert_G /
       \lVert\psi\rVert_G`, in the gauge space's own norm
       (:ref:`sn-exit-gauge`)
     - ``Measured`` (the state was projected; the trace only, until U0); ``NotApplicable`` twice
       over, with the reason distinguishing them — *no kernel freedom on
       this configuration* versus *the closure is unclassifiable, so the
       trace was NOT gauged* (that second one also warns loudly; it is a
       third state, never merged into "no freedom")
   * - ``rayleigh_gap``
     - :math:`\lvert \lambda - \lambda_{\rm Rayleigh}(\psi)\rvert` — the
       reference-class agreement between the method-tier estimator and
       the posing's own quotient
     - ``Measured`` on the eigen kind; ``NotApplicable`` on a source
       outcome (which carries no eigenvalue)
   * - ``admissibility``
     - the multiplying-source problem's admissibility — the hub's own
       :math:`k_{\rm eff} < 1`, **with the tolerance it was measured at**
     - ``Asserted(k, "the hub's k-solve at keff_tol=…")``;
       ``NotApplicable`` for a pure-transport or eigen posing
   * - ``solvability`` (since U0)
     - the Fredholm verdict on the posing
       (:ref:`fredholm-posing-verdict`): ``Solve`` or ``Gauge``, with
       the predictor's reason and the conditioning; a refused posing
       raises ``NoSolution`` at the entry and never reaches an outcome
     - ``Solve`` or ``Gauge`` with ``conditioning =
       NotApplicable("SN inverts its loss by sweeps, never a
       factorisation: no condition estimate")`` on every S\ :sub:`N`
       entry; ``Measured`` (LAPACK's reciprocal-condition estimate) on
       diffusion's fixed-source entry.  Diffusion's eigen result and the
       infinite medium's carry the same verdict as a field of their own
       result types (``DiffusionResult.solvability``,
       ``HomogeneousResult.solvability``), which have no exit report

Two deliberate absences are worth stating, because both are the kind of
convenience that would quietly undo the type.  There is **no**
``value_or_none()`` accessor — it would re-import exactly the leak the
sum retires, in one line, with a name that sounds helpful.  And the sum
is asserted **closed** by an exhaustive ``match`` under ``assert_never``,
so adding a fifth member without handling it is a type error rather than
a silently-skipped branch.

⚠ **Why the Rayleigh gap is RECORDED and never asserted at
construction.**  The tempting spelling is ``assert abs(lam -
posing.rayleigh(state)) <= r`` in ``__post_init__``.  It is wrong twice
over, for two *independent* reasons:

#. **a bare assert statement is inert in the suite that matters.**  The
   canonical invocation is ``python -O -m pytest``, and ``-O`` removes
   ``assert`` statements at compile time, so a contract written that way
   in production code does not run (``coding-standards``).  The honest
   spelling of a real contract is a ``raise`` — which brings the second
   reason.
#. **a raise on a MAGNITUDE is the refuted #340 N5.**  An exit threshold
   on the size of a residual-like quantity is not a correctness gate: a
   starved inner solve degrades the *rate*, not the *limit*, so the error
   is non-monotone in the budget and **no budget certifies a tolerance**.
   The balance defect carries the same status for the same reason — a
   DIAGNOSTIC, never a gate.

What the gap positively *is*, though, is a reference-class agreement
between two estimators of one quantity, and it is worth reading at both
ends of its range.  ``[M]`` on the 0-D infinite medium (a direct dense
solve, no iteration) the gap is **one ulp of** :math:`k` at both group
counts — :math:`2.220446\times10^{-16}` against
:math:`k_\infty = 1.8750000000000009` (2-group) and against
:math:`1.4877619047619042` (4-group).  On a converged S\ :sub:`N` slab
the same pair is the *convergence residual* instead, which is a different
statement about the same quantity; the measurement and its
re-measure-don't-quote caveat are in the ``.. important::`` under
:ref:`the-operator-pencil`'s balance-functional discussion above.  A gap
of that size is not a discrepancy to chase — reading it as one would be
the category error that note warns about.

Where the new types live, and what U1 landed
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The outcome and gauge types live in :mod:`orpheus.numerics` for the same
reason the pencil and the posings do: **they know nothing of**
S\ :sub:`N`.  An :class:`~orpheus.numerics.outcome.EigenOutcome` is what
:class:`~orpheus.homogeneous.solver.HomogeneousResult` carries **and**
what the meshed k-solve returns — two hubs, one type, which is the
placement argument checked rather than asserted — and the layer contract
makes the placement checkable
rather than stylistic: ``numerics`` may import neither ``transport`` nor
any method package, which is why ``ScaleGauge.functional`` is a bare
callable.  ``KernelGauge`` is a Protocol rather than a base class for
the reasons given with the kernel gauge above: its realization
:class:`~orpheus.numerics.kernel_projection_gauge.KernelProjectionGauge`
ranks above it in the numerics concept order, and test doubles stand in
for it.
Both new modules are in the cold-interpreter entry-point gate
(``tests/gates/test_layer_imports.py``), so a cycle that resolves only because
something else was imported first fails there.

⭐ **The coupled field's derived space — a member that turned an inert
guard live.**  :class:`~orpheus.numerics.posing.SourcePosing` has carried an
ends law since step 2: *the source lives on the operator's codomain*.
``[M]`` it refused **nothing** on any S\ :sub:`N` source, because every
such source is lifted into a one-system ``CoupledField`` and that class
had no ``.space`` at all — the guard's ``getattr(source, "space", None)``
read ``None`` and the check was skipped, on the whole of the traffic.
This is the ``vv-principles`` #28 shape exactly: a guard that is loaded
where fixtures are hand-built and inert where production runs.  U1 gives
:class:`~orpheus.numerics.coupled_system.CoupledField` a **derived**
``space`` — ``DirectSumSpace.of_pairs(member.space, …)`` in system
order, computed from the members and never stored, because a coupled
field *is* its member fields — and the law now refuses a cross-hub
source.  The member contract
(:class:`~orpheus.numerics.coupled_system.SystemField`) gained ``space``
alongside it.

The infinite medium is U1's first consumer and the only shipped witness
of a **deliberately-named** gauge target:
:class:`~orpheus.homogeneous.solver.HomogeneousResult` now carries an
:class:`~orpheus.numerics.outcome.EigenOutcome` as its first field, and
``k_inf`` and ``flux`` are **properties read off it** rather than stored
twice.  The rescale that was a hand-spelled line is now
``ScaleGauge(problem.production_rate.evaluate, 100.0).apply(phi_column)``
— the same two operations in the same order, with the section recorded:
``[M]`` re-running the retired expression beside the shipped one gives
``np.array_equal`` flux on **3 of 3** group counts of the fissile ``A``
family, with :math:`k_\infty` and both condensed rates comparing ``==``.  The
full account, including the shape gotcha that makes the state the posed
:math:`(n_g, 1)` column, is at
:ref:`homogeneous-rates-and-normalisation`.

.. list-table:: What the gauge and outcome gates pin
   :header-rows: 1
   :widths: 36 64

   * - gate
     - what it pins
   * - ``tests/gates/numerics/test_gauge.py``
     - the scale gauge's defining laws, on the numerics energy pencil with
       the rate functional a co-vector's ``evaluate`` — lands-on-target,
       idempotence (``allclose``, deliberately not bit-equal),
       Γ-invariance under the scale group, the sign leg, the zero-reading
       refusal, and the negative law that two functionals give
       distinguishable sections
   * - ``tests/gates/numerics/test_kernel_projection_gauge.py`` and
       ``tests/gates/sn/operators/test_loss_kernel_gauge.py``
     - the kernel gauge's defining laws: the numerics realization on a
       non-uniform metric (idempotence, :math:`G`-self-adjointness,
       range = span, :math:`\sigma \perp_G \ker`, minimum norm,
       residual neutrality with an off-kernel negative control), and the
       S\ :sub:`N` hub's production instance (an idempotent
       :math:`G`-self-adjoint projector, residual neutrality over every
       convergence check, agreement with the retired class within the
       declared re-baseline)
   * - ``tests/gates/numerics/test_outcome.py``
     - the kind parse in both directions, the trajectory co-indexing law,
       the absence of ``keff``/``lam``/``adjoint_posing`` on a
       ``SourceOutcome`` and its gauge read off the posing's predicted
       kernel, the ``Evidence`` sum's closedness under ``assert_never``,
       and the ends law of a source (``TestLawTheSourceLivesOnTheOperatorsEnds``:
       a source on the codomain is admitted, one on an equal-shape foreign
       energy space is refused at the posing)
   * - ``tests/gates/sn/architecture/test_posing.py``
     - ``CoupledField.space`` (``TestLawTheCoupledStateKnowsItsSpace``):
       the coupled state's space is the pencil's domain, and a source from
       another hub is refused at the posing
   * - ``tests/gates/homogeneous/test_homogeneous_outcome.py``
     - the infinite medium's outcome — ``k_inf`` IS the outcome's λ, the
       flux is a **view** of the posed column, the recorded section lands
       on :math:`100`, and the Rayleigh quotient reproduces
       :math:`k_\infty`.  ≥ 2 groups on purpose (see the gotcha above)
   * - ``tests/gates/homogeneous/test_byte_stability.py``
     - that the rescale's arithmetic did not move — the same bit-identity
       wall that licensed calling the CS4c coda a re-source.  Retired
       2026-10-01: its bytes pinned the platform's LAPACK as well (a macOS
       update moved the eigen-solve's :math:`k_\infty` by 1 ULP), and
       ``tests/gates/homogeneous/test_kinf_exact_reference.py`` holds the
       gauged flux to the exact rational answer within a derived bound
       (:ref:`homogeneous-exact-reference`)

.. _the-outcome-sn-realization:

The S\ :sub:`N` realization — which producer mints which member
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Everything above is the tier-agnostic shape.  This subsection records
what the S\ :sub:`N` tier actually *produces* for each member, because
the sums above earn their keep only if every branch has a producer, and
because two of the producers are corrections rather than transcriptions.
The method-side narrative — the five entries, the one mint, the retired
helpers — is :ref:`sn-solution-carries-its-posing`; what belongs here is
the mapping from this page's types to the objects that fill them.

**The state, whole.**  ``outcome.state`` is the returned iterate as one
:class:`~orpheus.numerics.coupled_system.CoupledField`: the one-system
coupled field on a seedless Problem, the two-system one on a carrying
(ray-bearing) Problem.  Every entry stores it the same way, through one
constructor, so the state's **arity** answers "is there a
:math:`\psi_{1/2}` member?" and no biconditional against the Problem is
needed to keep an optional field honest.  That is also what makes the
state-on-Problem law spellable as a single check: the state lives on the
Problem's coupled space.  The outcome carries the companion law at its
own construction, the state-on-domain law: the state lives on the space
the recorded question is posed on.

**The section is APPLIED, not merely recorded.**  The S\ :sub:`N` eigen
entries call ``gauge.apply(state)`` at the mint, so
:math:`n(\psi) = t` is a **law of the returned answer** rather than an
approximation a consumer has to re-check.  It matters because the
driver's rescale acts on the SCALAR iterate each outer, while the
returned :math:`\psi` is polished one step past it
(:ref:`sn-finalize-one-step`), so the polished state sits off the section
by the iteration's own residual.  ``[M]`` 2026-09-17 on a two-region
2-group slab (``gauss_legendre(8)``, 8 cells), measuring
:math:`n(\psi)` on the polished state *before* the section:

.. list-table::
   :header-rows: 1
   :widths: 46 27 27

   * - tolerances
     - :math:`\lvert n(\psi) - t\rvert` before
     - :math:`n` after
   * - ``solve_sn`` defaults (``keff_tol`` 1e-7, ``flux_tol`` 1e-6,
       ``inner_tol`` 1e-8)
     - :math:`3.93\times10^{-8}`
     - ``0.9999999999999999``
   * - the finalize gates' (1e-10 / 1e-9 / 1e-11)
     - :math:`1.07\times10^{-10}`
     - ``1.0``

The displacement **tracks the residual**, three orders down for three
orders of tolerance — which is the honest reading of the number, and the
reason a single figure quoted without its tolerances would be
meaningless.  Applying the section costs one scalar multiply and buys the
law.

**Four functionals, and now each one is recorded as the object that
ran.**  The four-functional table above is the reason the gauge stores a
callable; the S\ :sub:`N` tier is where two of the four are applied, to
*different* physics, on paths a consumer cannot tell apart from the
state:

.. list-table::
   :header-rows: 1
   :widths: 26 40 34

   * - entry
     - the section it records
     - what that functional integrates
   * - :func:`~orpheus.sn.solver.solve_sn` (forward eigen)
     - ``ScaleGauge(_StateProductionRate(solver), 1.0)`` — a functional
       of the **state**, spelled as the object that ran
     - :meth:`SNSolver.compute_production_rate
       <orpheus.sn.solver.SNSolver.compute_production_rate>` of the
       state's cell-average scalar flux — fission **plus** the
       :math:`(n,2n)` emission
   * - :func:`~orpheus.sn.solver.solve_sn_adjoint` (daggered eigen)
     - ``ScaleGauge(ke.compute_production_rate, 1.0)``
     - :math:`\sum(F^\dagger\psi^*)` — **fission only**
   * - the three source entries
     - the hub's :class:`~orpheus.numerics.gauge.KernelGauge` —
       ``problem.pencil.kernel.projector``
     - nothing; it is a projector, and its group element comes from the
       trace

⭐ The forward/adjoint pair is the four-functional finding at its
sharpest: two eigen solves of one Problem, both truthfully described as
"normalized to unit production rate", whose states differ by whatever the
:math:`(n,2n)` channel contributes.  ``[M]`` a ``Sig2``-free deck hides
it completely — every library mixture ships :math:`\Sigma_2 = 0`, so the
two functionals read *the same number* — and on a
:math:`\Sigma_2`-carrying deck they differ by rel :math:`1.2\times
10^{-1}` (both populations are pinned, one row each, by
``tests/gates/sn/architecture/test_step3_solution_anchors.py`` →
``TestRecordTheFourProductionRateFunctionals``).  A
``gauge: str = "production_rate"`` field would have recorded a falsehood
on both paths, and no library fixture could ever have caught it — which
is the ``vv-principles`` #24(e) REGIME check at the gauge tier: the deck
that makes a claim look settled is the one whose physics puts the
discriminating mechanism out of play.

**The exit report's evaluators read the OUTCOME, and that fixed two
things.**  The S\ :sub:`N` balance evaluator takes the posing's own
residual and the equation's own right-hand side rather than a
hand-rebuilt source, which changes two entries' answers:

* the **carrying eigen arm** is measurable.  It used to report nothing,
  because a bare System-A residual on a carrying mesh silently omits
  :math:`r_B` — the ``vv-principles`` Mode-12 blindness the split-residual
  mint exists to prevent — and assembling the coupled right-hand side by
  hand was the open work of `#354
  <https://github.com/deOliveira-R/ORPHEUS/issues/354>`_.  Once the
  question is the **coupled pencil**, the rhs is
  :math:`\mu(\lambda)\,M\psi` on the coupled space and there is nothing
  left to assemble;
* the **multiplying-source entry** stopped measuring the wrong equation.
  It solves :math:`(A - F)\psi = q`, and its defect was being computed
  against :math:`A` — the residual of a *pure-transport* problem the
  entry does not pose.  ``[M]`` 2026-09-17, on a truncated subcritical
  slab (``L = 4``, hub :math:`k = 0.907457573`, ``inner_tol = 1e-12``,
  ``max_inner = 5``): :math:`0.8294593510371534` against :math:`A`
  :math:`\to` :math:`0.8758249879057027` against :math:`A - F`, a
  :math:`+5.6\,\%` **repair**.  The other four entries pose
  ``pencil.at(0)``, which ``is`` the loss operator by object identity, so
  their numbers are bit-identical across the change.

⚠ Read that pair together with the sum's whole point.  Neither number is
a gate — the balance defect is a DIAGNOSTIC (#340 N5: the benign and
corrupting populations overlap :math:`4.64\times` even after the
projection) — so what the repair buys is not a tighter threshold but a
number that *means* what its name says.

The posing table
-----------------

Each row assigns the leaves to roles, gives the eigen-operator, and
gives the :math:`\mu \to` physical-eigenvalue map. **The k-row is LIVE;
the rest are documented future seams** — recorded here so a future
session lands them as pure additions.

.. list-table:: Eigenvalue posing rows (2a — method-agnostic)
   :header-rows: 1
   :widths: 16 30 14 26 14

   * - Problem type
     - :math:`A_{\rm loss}`
     - eigen-operator :math:`M`
     - :math:`\mu \to` physical map
     - Status
   * - **k-eigenvalue**
     - :math:`L + C - S - N_{2n} - B`
     - :math:`F`
     - :math:`k = \mu`
     - **LIVE**
   * - :math:`\alpha`-eigenvalue
     - :math:`L + C - S - N_{2n} - F - B`
     - :math:`T = 1/v`
     - :math:`\alpha = -1/\mu`
     - future seam
   * - adjoint
     - :math:`A_{\rm loss}^{\dagger}` (daggered row)
     - :math:`M^{\dagger}`
     - same :math:`\lambda` as the forward row
     - future seam
   * - transient
     - :math:`A_{\rm loss} + T/\Delta t` (per implicit step)
     - — (source-driven, not eigen)
     - — (time integration)
     - future seam

**The k-row, in full.** For k-eigenvalue criticality the fission
production is the eigen-operator and *everything else* is loss. The
resolvent's dominant eigenvalue is :math:`k_{\rm eff}` directly
(:math:`k = \mu`):

.. (vv-status rationale) The k-row posing (L+C−S−N_2n−B)ψ = (1/k)Fψ ⟺
   [(L+C−S−N_2n−B)⁻¹F]ψ = kψ — eigen-standard-form specialized to the
   LIVE k-row. Definitional / posing identity; k_eff is anchored by the
   homogeneous closed-form oracle (kinf_and_spectrum_homogeneous).
.. vv-status: eigen-k-posing documented

.. math::
   :label: eigen-k-posing

   (L + C - S - N_{2n} - B)\,\psi \;=\; \tfrac{1}{k}\,F\,\psi
   \qquad\Longleftrightarrow\qquad
   \bigl[(L+C-S-N_{2n}-B)^{-1} F\bigr]\,\psi \;=\; k\,\psi .

This is exactly :eq:`operator-eigenvalue` with the boundary in-scatter
:math:`B` made explicit (Wave O step O.4a.2 promoted :math:`B` to a
first-class sibling leaf; see :ref:`bc-extraction`). In production the
within-group loss :math:`L+C-S-N_{2n}-B` is realised honestly:
:math:`S`, :math:`N_{2n}` and :math:`B` are three separate coupling
gains handed to the variadic driver (Wave O step O.2a —
:ref:`bc-extraction-variadic-driver`; the third joined them at CS4c
step 3, :ref:`the two collision gains <operator-algebra-two-gains>`), so
the matvec is
:math:`(L+C).\text{apply} - S.\text{apply} - N_{2n}.\text{apply} -
B.\text{apply}`.  The transitional :math:`S + B` driver fold is
retired.

**The α-row (future seam).** The :math:`\alpha`-eigenvalue (the
time-eigenvalue, governing the asymptotic exponential time behaviour)
follows from the ansatz :math:`\psi(\mathbf r, \Omega, t) \propto
e^{\alpha t}\,\psi(\mathbf r, \Omega)`. Substituting into the
time-dependent transport equation, the time derivative
:math:`\frac1v \partial_t \psi` becomes :math:`\frac{\alpha}{v}\psi`,
so the steady balance reads

.. (vv-status rationale) The α-eigenvalue derivation (the e^{αt} ansatz
   → (L+C−S−N_2n−F−B)ψ = −α T ψ). Definitional derivation of a documented
   future seam — the α-row is Not built (only the k-row exists;
   unify-after-two).
.. vv-status: eigen-alpha-derivation documented

.. math::
   :label: eigen-alpha-derivation

   \tfrac{\alpha}{v}\,\psi + (L + C - S - N_{2n} - F)\,\psi \;=\; 0
   \qquad\Longleftrightarrow\qquad
   (L + C - S - N_{2n} - F - B)\,\psi \;=\; -\alpha\,T\,\psi ,
   \quad T \equiv \tfrac1v .

Matching to the standard form :eq:`eigen-standard-form` gives
:math:`A_{\rm loss} = L+C-S-N_{2n}-F-B` (fission now joins the *loss*
side, because it is no longer the eigen-operator), :math:`M = T = 1/v`,
and :math:`\mu = -1/\alpha`, i.e. :math:`\alpha = -1/\mu`. The only new
machinery the :math:`\alpha`-row needs is a seventh leaf — a
:class:`~orpheus.numerics.elementary_operators.DiagonalOperator` realizing
:math:`T = 1/v` — joining :math:`L, C, S, N_{2n}, F, B`. The posing, resolvent,
and algorithm layers are unchanged; this is the cleanest possible fit
and is why the layering was designed this way. **Not built** (only K
exists; *unify-after-two*).

**The adjoint row (LIVE — #276 A4/A5).** The adjoint eigenproblem
:math:`A_{\rm loss}^{\dagger}\,\psi^{\dagger} = \lambda\,M^{\dagger}\,
\psi^{\dagger}` is **just another posing row** whose role-operators are
the daggers of the forward leaves — and it now RUNS in production: the
daggered pencil
``EigenPosing(OperatorPencil((L+C).H − (S+N2N+B).H, F.H), K_MAP)``
handed to ``KEigenvalue`` (the *operator-triple* spelling this sentence
carried until 2026-09-14) through the unchanged
:func:`~orpheus.numerics.eigenvalue.power_iteration`
(:func:`~orpheus.sn.solver.solve_sn_adjoint`; the full chapter is
:ref:`sn-adjoint`). The dagger is *free* from the
dagger-biproduct category already documented on this page (the ``.H``
adjoint propagates through ``+`` / ``&`` / ``@`` — see
:eq:`tensor-product-adjoint-distributivity`) and, crucially, from the
**composite metric-correct G-adjoint** that step O.2b R5 made concrete:
``op.H`` is the metric-correct :math:`A^{\dagger} = G^{-1} A^{\mathsf T}
G` over the :math:`V_{\rm bulk}\oplus V_{\rm trace}` carrier
(:ref:`g-adjoint`), dense-oracle-verified to round-off.
Because forward and adjoint share the spectrum, :math:`\lambda` — and
therefore the :math:`\mu \to` physical map — is **unchanged**; only the
operators are daggered. The adjoint slots in at 2a with **zero new
engine machinery**: it is a row, not a layer, and its loss-operator
dagger is *already built and verified* by R5. (The first-draft
architecture's instinct to make adjoint a separate "mode" is the same
conflation the 2a/2b split removes.)

**The transient row (future seam).** Backward-Euler time stepping
:math:`(T/\Delta t + A_{\rm loss})\,\psi^{n+1} = (T/\Delta t)\,\psi^{n}
+ q^{n+1}` is a fixed-source solve with a **shifted** loss operator
:math:`A_{\rm loss} + T/\Delta t`. It **shares the Layer-3 resolvent**:
:meth:`solve_fixed_source <orpheus.numerics.eigenvalue.EigenvalueSolver.solve_fixed_source>`
inverts whatever loss operator the posing hands it, and the shifted
operator is still a streaming-plus-collision-like invertible object the
same sweep / BiCGSTAB handles. Transient therefore needs only (a) a
transient posing row and (b) a *time-integrator* Layer-4 sibling of
:func:`~orpheus.numerics.eigenvalue.power_iteration` that loops the
fixed-source solve in time and advances delayed-neutron precursors.
**No new resolvent, no new leaves** beyond the :math:`T` leaf the
:math:`\alpha`-row already introduces.


Why ``power_iteration`` is canonical, not deprecated
----------------------------------------------------

An earlier framing carried a :class:`DeprecationWarning` on
:func:`~orpheus.numerics.eigenvalue.power_iteration`, intending to
migrate all five solver families onto
:class:`~orpheus.numerics.iteration.KEigenvalue`. **The deprecation
arrow pointed the wrong way** and was removed in ``650032e`` /
``7603c8e``. The two are the **same fixed-point combinator** — one
power-method loop (the five-step *build source → solve resolvent →
renormalize → estimate → converge?* body) — instantiated at two
different layers:

* :func:`~orpheus.numerics.eigenvalue.power_iteration` exposes the
  inner resolvent **late**, behind the opaque
  :meth:`EigenvalueSolver.solve_fixed_source <orpheus.numerics.eigenvalue.EigenvalueSolver.solve_fixed_source>`
  Protocol method — a morphism the solver owns.
* :class:`~orpheus.numerics.iteration.KEigenvalue` binds the resolvent
  **early**, building it as :math:`(A-S)^{-1}` from the ``implicit`` and
  ``explicit`` operands it is handed beside the posing, via an inner
  :class:`~orpheus.numerics.iteration.SourceIteration`.

The late-bound layer is **strictly more general**: it admits *both* the
sweep-posed operator-triple resolvent (SN, MoC — where the inner
:math:`(A-S)^{-1}` is a source iteration over the sweep :math:`A^{-1}`)
*and* the **monolithic-matrix resolvent** (CP, diffusion, homogeneous —
a single direct inverse). The early-bound layer can only express
methods whose resolvent factors as :math:`(A-S)^{-1}` from a triple via
that inner sweep — strictly narrower. Diffusion is the instructive case:
it *does* now carry an in-algebra :math:`(L, C, S, F)` family (#290;
:doc:`/theory/methods/diffusion_1d`), yet it still belongs to the monolithic
camp, because it has **no sweep** — its resolvent is the explicit
:class:`~orpheus.numerics.matrix_inverse_operator.MatrixInverseOperator`
of the *fused* :math:`A = L + C - S - B` (the scattering already
subtracted in — and the four-term spelling is exact here, because
diffusion sums its two isotropic energy leaves into that one :math:`S`
at its own composition site, so there is no separate :math:`N_{2n}`
term; :ref:`the two collision gains <operator-algebra-two-gains>`), not
an :math:`(A-S)^{-1}`
iterated over a within-group solve. Forcing CP or diffusion into the narrow layer would mean
manufacturing a fictitious sweep they do not have. Therefore the
**Protocol layer is canonical** and the **triple layer is a
specialization that adapts into it**.

.. list-table:: ``power_iteration`` vs ``KEigenvalue`` — same morphism, two layers
   :header-rows: 1
   :widths: 22 39 39

   * -
     - :func:`~orpheus.numerics.eigenvalue.power_iteration`
     - :class:`~orpheus.numerics.iteration.KEigenvalue`
   * - Layer
     - 4 (algorithm) over the 2-boundary
     - 2b (operator-triple posing realization)
   * - Resolvent binding
     - **late** — opaque ``solve_fixed_source``
     - **early** — :math:`(A-S)^{-1}` from the triple
   * - Admits
     - SN, MoC, CP, diffusion, homogeneous (any Protocol implementer)
     - SN / MoC only (needs an :math:`(A,S,F)` triple)
   * - The loop
     - **owns** the single power-iteration loop body
     - **delegates** to ``power_iteration``
   * - Role
     - the canonical engine
     - one implementer of the boundary

After the fix, the loop body lives in **one place**
(:func:`~orpheus.numerics.eigenvalue.power_iteration`).
:class:`~orpheus.numerics.iteration.KEigenvalue` realizes the
:class:`~orpheus.numerics.eigenvalue.EigenvalueSolver` boundary from its
triple — :meth:`compute_fission_source <orpheus.numerics.iteration.KEigenvalue.compute_fission_source>`
:math:`= F\psi/k`,
:meth:`solve_fixed_source <orpheus.numerics.iteration.KEigenvalue.solve_fixed_source>`
:math:`= (A-S)^{-1} q` via the warm-started inner
:class:`~orpheus.numerics.iteration.SourceIteration`, the **hardwired**
:math:`k`- and production-estimators
(:meth:`~orpheus.numerics.iteration.KEigenvalue.compute_keff` /
:meth:`~orpheus.numerics.iteration.KEigenvalue.compute_production_rate`;
the pre-R8 injection kwargs retired at #259 P1), and the
:math:`\ge 3`-iteration :math:`dk`/:math:`d\phi` convergence test — then
:meth:`solve <orpheus.numerics.iteration.KEigenvalue.solve>` simply
calls ``power_iteration(self, max_iter=self.max_outer)``. SN production
(:func:`~orpheus.sn.solver.solve_sn`), CP, diffusion, MoC, and
homogeneous all drive the same loop directly via the Protocol; the
``KEigenvalue`` adapter is for callers who *have* a natural
:math:`(A,S,F)` triple and want to skip writing a full solver class.

.. note::

   The "``KEigenvalue`` regresses :math:`P_\ell` (anisotropic
   scattering)" objection from the migration era dissolves under this
   framing: :class:`~orpheus.numerics.iteration.SourceIteration` is
   type-agnostic and **angular-capable** — it routes the RHS through
   the ravellable protocol, so a typed
   :class:`~orpheus.transport.operators.scattering.ScatteringOperator` acting on a
   :class:`~orpheus.transport.full_field.FullField` (the history-blind
   operator carrier; the driver feeds its
   :class:`~orpheus.transport.timed_full_field.TimedFullField` iterate, which
   reaches the arm via MRO and carries the full angular flux on its bulk)
   carries :math:`P_\ell` correctly. The observed regression was a property of
   an L1 *test adapter* that collapsed angular flux to scalar between
   outer iterations (dropping the angular moments), not of
   ``KEigenvalue``. The decisive — and sufficient — reason
   ``KEigenvalue`` cannot be the universal engine is the
   CP/diffusion/homogeneous **monolithic-resolvent (no-sweep)** fact
   alone.


The metric lives at the leaf, not the posing
---------------------------------------------

The :math:`G`-metric is the *codomain inner product* of :math:`L`'s
composite :math:`V_{\rm bulk}\oplus V_{\rm trace}` space (step O.2b R5,
:ref:`g-adjoint`): a block-diagonal Hilbert metric with a
bulk phase-space block :math:`V_{\rm cell}\,w_n` and a partial-current
trace block :math:`|\Omega\cdot\hat n|\,w_n\,A_f`. It is **intrinsic to the
streaming leaf** — :math:`L` carries its ``domain`` / ``codomain``
:class:`~orpheus.numerics.direct_sum.DirectSumSpace` with
the per-block metric (the forms of the bulk factors and of the trace summands' factors), and the ``.H`` adjoint reads
them via the unchanged
:class:`~orpheus.numerics.operator.AdjointOperator` wrapper. It is
**NOT a posing-layer concern**: posing *arranges* leaves; the leaves
already *know* their metric through their composite space. The
:math:`G`-weighting is applied **once at the op level** — the
:class:`~orpheus.numerics.operator.AdjointOperator` wrapper reads
:math:`G` off the composite ``domain`` / ``codomain`` of the *summed*
operator and conjugates the whole sum
:math:`G^{-1}(\cdot)^{\mathsf T} G`, never re-applying it per leaf
(:ref:`g-adjoint`). Since P4.5 W-D the bulk leaves
:math:`C, S, F` advertise the same composite ``full_field_space`` as
:math:`L` / :math:`B` (so the *forward* within-group guard validates),
but their own ``apply_transpose``, where defined, is the metric-blind
Euclidean transpose — the metric is layered on once by the sum's
adjoint wrapper, so a leaf carrying the composite domain is no
double-application risk. Consequently the adjoint posing row gets the
correct :math:`G`-weighted transpose for free — the dagger functor
applied to a composite that already carries the metric — which is
precisely why the adjoint row adds no new machinery.


Honest scope — what is agnostic today, and what is not
------------------------------------------------------

The architecture is realized **minimally**: only the k-row and
:func:`~orpheus.numerics.eigenvalue.power_iteration` exist. Two honest
caveats record where the present code stops short of the ideal so a
future session does not mistake intent for fact.

* **The Layer-4 loop is not yet *literally* K/α-agnostic.** Today the
  eigenvalue scaling lives in the K-specific
  :meth:`compute_keff <orpheus.numerics.eigenvalue.EigenvalueSolver.compute_keff>`
  (production/absorption ratio) and the :math:`/k` placement in
  :meth:`compute_fission_source <orpheus.numerics.eigenvalue.EigenvalueSolver.compute_fission_source>`.
  :func:`~orpheus.numerics.eigenvalue.power_iteration` is agnostic only
  by *delegating* the estimate to the problem's ``compute_keff``.
  Making the loop literally agnostic (relocating the scaling into the
  algorithm as a Rayleigh-quotient update on
  :math:`A_{\rm loss}^{-1} M`, adding an ``apply_loss`` method, and
  renaming the K-flavoured Protocol methods to ``eigen_operator`` /
  ``mu_to_eigenvalue``) touches all five families' Protocol surface and
  is **the first step of the α-wave**, snapshot-bit-identity-gated. It
  is deferred because only K exists (premature to unify;
  *unify-after-two*).

* **The full-spectrum / shift-invert seam is reserved, not built.**
  The ``eigenvalue_method`` constructor selector on
  :class:`~orpheus.numerics.iteration.KEigenvalue`
  picks the Layer-4 algorithm. Only ``"power"`` is implemented; any
  other value raises :class:`NotImplementedError` at construction time.
  Full-spectrum Arnoldi / Krylov–Schur and shift-invert / FEAST (for
  interior eigenvalues — higher spatial harmonics) slot in at this
  exact dispatch point, consuming the same
  :math:`(A_{\rm loss}^{-1}, M)` boundary.

.. warning::

   The :math:`\alpha`-eigenvalue, adjoint, transient, and full-spectrum
   rows are **documented future seams, not implemented features**.
   There is zero :math:`\alpha` / transient / Arnoldi / shift-invert
   scaffolding in production transport today (the
   :mod:`orpheus.kinetics` solver is 0-D point kinetics, not a
   deterministic-transport :math:`\alpha`/transient solver). The
   layering exists so each lands as a pure addition — a new posing row
   (α / adjoint), a new leaf (:math:`T = 1/v`), and at most a new
   Layer-4 sibling (the transient time-integrator) — never a rewrite of
   the engine, the resolvent, or the existing leaves.


Verification status
--------------------

The discriminating gate for the canonical-loop refactor is
``tests/gates/sn/eigenvalue/test_keigenvalue_on_the_sn_triple.py::test_keigenvalue_matches_solve_sn_2g_slab``
(an S\ :sub:`N` row, so it lives with the S\ :sub:`N` eigenvalue gates):
it stays green after
:class:`~orpheus.numerics.iteration.KEigenvalue` delegates to
:func:`~orpheus.numerics.eigenvalue.power_iteration`. This is the
**same-morphism evidence** — if the two had been different algorithms,
routing ``KEigenvalue``'s loop through ``power_iteration`` would change
the converged answer; bit-stable agreement on a **2-group** slab (≥2
groups is mandatory — a 1-group eigenvalue is the flux-shape-independent
ratio :math:`k = \nu\Sigma_f/\Sigma_a` and detects no operator error)
confirms they are one combinator at two layers. Because the
:class:`~orpheus.numerics.eigenvalue.EigenvalueSolver` Protocol and the
five family solvers are untouched by the refactor, **every** family's
eigenvalue snapshot is trivially bit-identical across the change.

The converged *eigenvalue* (a solver-level claim) is verified against
the closed-form algebra-of-record
:func:`~orpheus.derivations.common.eigenvalue.kinf_and_spectrum_homogeneous`
(:math:`k = \lambda_{\max}(\mathbf{A}^{-1}\mathbf{F})`) for the
homogeneous reflective limit — a structurally-independent closed-form
pillar, not a code-to-code comparison.

.. _operator-algebra-declaration-contract:

The declaration contract — which equations can have implementers at all
=======================================================================

Most of this page's labelled equations now carry one or more
``.. implements::`` blocks naming the production symbol that realizes
them. Eight do **not**, and their emptiness is a *finding*, not a
backlog: each states something **about** the algebra rather than
computing something **in** it. This section records the distinction,
because it is not recoverable from a label and nothing in the toolchain
can currently see it.

Why the declarations exist
--------------------------

Nexus links code to equations two ways. A ``.. implements::`` directive
writes a **declared** edge at ``confidence = 1.0``; absent any
declaration, an inference heuristic mints **guessed** edges wherever a
symbol's name shares a token with an equation's label. Declaring *any*
implementer of an equation stands the guessing down for **that whole
equation** — so one directive silences every guess pointing at that
label.

The page's own graph shows the trade, and shows it as a *measurement*
rather than a projection. The graph happened to be rebuilt while this
pass was in flight, with three equations already declared and the other
37 not — so one snapshot holds both sides of the comparison:

* the **37 undeclared** equations carried **771** inferred
  ``implements`` edges between them — a median of **11** guesses each
  and a maximum of **58**, on :eq:`operator-apply-transpose`;
* the **3 declared** ones carried **zero**.

After the pass, on the rebuilt graph: the **32** declared equations
carry **57** directive edges and **zero** inferred ones — the stand-down
is total, not partial. **166** inferred edges remain, and every one of
them lands on the **8** equations that cannot be declared at all. That
residue is the subject of the next two subsections.

How coarse the guessing is deserves one concrete look.
:eq:`operator-solve` alone attracts **60** of the 166 — and only **5**
of those 60 symbols are named ``solve`` at all. The rest are matched by
the label's *other* token: five ``apply`` methods, three
``solve_fixed_source``, ``is_invertible``, ``is_adjointable``,
:func:`~orpheus.numerics.elementary_operators.outer`, and whole classes such as
:class:`~orpheus.numerics.operator.ZeroOperator` and
:class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`.
A two-token label over a module named ``operator`` matches most of the
module.

(:math:`[M]` 2026-08-17, counting ``implements`` edges into
``math:equation:*`` for this page's labels and splitting them by the
edge's ``source`` attribute.)

⚠ The corollary is a contract on whoever edits this page: **declare
every implementer of an equation, or none of them.** A single directive
on an equation implemented in two places leaves the second one unlinked,
because the guess that used to cover it has stood down. **15 of the 32**
declared equations here have more than one implementer —
:eq:`streaming-action-cell-balance` has five,
:eq:`apply-solve-cell-resolvent` four, five more have three each — and
every one is declared exhaustively rather than representatively. In the
other direction, three symbols legitimately implement **two** equations
each
(:meth:`~orpheus.transport.spatial.diamond.DiamondDifference.affine_scan_coefficients`
assembles the balance diagonal *and* divides by it;
:meth:`LegendreMomentTransfer.apply <orpheus.transport.operators.transfer.LegendreMomentTransfer.apply>`
is both the :math:`\ell`-sum and the carrier grid's role-changing edge;
the tier function :func:`~orpheus.numerics.trace.inflow`
is both the :math:`\Gamma_-` half and the inflow predicate) — so the
directive count exceeds the symbol count by design.

.. note::

   Two of the ``:by:`` targets on this page carry an explicit
   ``py:data:`` node-id prefix (the ``Domain`` / ``Codomain`` type
   variables of :eq:`carrier-grid-operator-typing`). A bare dotted name
   is resolved against the function / method / class prefixes only, so a
   type variable — a ``py:data`` node — has to be named by its full node
   id, or the directive binds nothing and says so only in the build log.

The eight equations with no implementer, by kind
------------------------------------------------

No symbol can be pointed at for any of these without asserting a
falsehood at ``confidence = 1.0``.

.. list-table:: Equations that no code implements, and why
   :header-rows: 1
   :widths: 26 18 56

   * - Equation
     - Kind
     - Why nothing can implement it
   * - :eq:`apply-solve-parallel-identity`
     - Identity
     - The harmonic combination :math:`(L^{-1}+C^{-1})^{-1} =
       L(L+C)^{-1}C`, stated precisely to exhibit what is **not** the
       coupled inverse. It is unspellable in production:
       :class:`~orpheus.sn.operators.streaming.StreamingOperator`
       declares no ``inverse()`` and no ``solve``, so :math:`L^{-1}`
       does not exist as an object to compose.
   * - :eq:`apply-solve-neumann-series`
     - Identity
     - The splitting around :math:`C`, with :math:`C^{-1}L`, is never
       run. :class:`~orpheus.numerics.green_operator.GreenOperator` *is*
       a Neumann/splitting iteration — but around the sum's **leading
       term**, not around the collision diagonal; production always
       spells :math:`L + C` and promotes it to the direct-sweep
       :class:`~orpheus.sn.operators.streaming.StreamingCollisionOperator`.
       Declaring ``GreenOperator`` here would be a *wrong* declaration,
       not a generous one.
   * - :eq:`apply-solve-neumann-expansion`
     - Identity
     - The term-by-term expansion of the row above; same reason.
   * - :eq:`apply-solve-denominator-inequality`
     - Identity (an inequality)
     - Nothing computes a non-equality.
   * - :eq:`solve-does-not-distribute`
     - Law, enforced by **absence**
     - Enforced structurally rather than checked:
       :class:`~orpheus.numerics.operator.OperatorSum` carries no
       ``solve`` verb, and
       :class:`~orpheus.sn.operators.streaming.StreamingOperator`
       declares no ``inverse()``. An absence is not an implementation —
       there is no symbol to point at, which is precisely why the
       guessing engine attaches unrelated ones.
   * - :eq:`streaming-as-tensor-product-sum`
     - Canonical form, deliberately not realized
     - Nothing in ``orpheus/`` builds the streaming operator as a sum of
       tensor products (`[M]` 2026-08-18: the named type then provided
       for it, ``SumOfTensorProductsOperator``, had zero production
       consumers; it retired at package S2, 2026-10-20).
       Streaming is realized as a sequential walk, and
       :doc:`/theory/foundations/operator_tensor_network` records why it
       resists a clean factorisation.
   * - :eq:`operator-solve`
     - Definition — a verb with no declaration site
     - The base-hosting rule forbids one. :math:`[M]`
       :class:`~orpheus.numerics.operator.LinearOperator` declares only
       ``apply``, and the four narrowing Protocols declare
       ``inverse()``
       (:class:`~orpheus.numerics.operator.SupportsInverse`),
       ``apply_transpose``
       (:class:`~orpheus.numerics.operator.SupportsAdjoint`),
       ``solve_transpose``
       (:class:`~orpheus.numerics.operator.SupportsTransposeSolve`) and
       ``assembled_matrix``
       (:class:`~orpheus.numerics.assembled_operator.SupportsAssembly`) — never
       ``solve``; no ``SupportsSolve`` exists. Contrast
       :eq:`operator-apply` and :eq:`operator-apply-transpose`, whose
       declaration sites *do* exist and are declared. The asymmetry
       among the three verb equations is **predicted** by the page's own
       base-hosting rule, not arbitrary.
   * - :eq:`carrier-grid-cell`
     - Definition — a taxonomy
     - :math:`\texttt{Carrier} = (\text{Representation}, \text{Role})`
       neither computes a quantity nor performs an operation. Its code
       counterpart is the flat multiple-inheritance leaf grid
       (:ref:`carrier-grid-flat-leaf-normal-form`) — a *structure*.
       Related but **not** implementing:
       :mod:`orpheus.transport.fields._bases` (the Representation ABCs)
       and the concrete role leaves themselves (the two Role mixins this
       entry once named, ``FluxRole`` and ``Displacement``, retired at
       campaign-1 CS3 — :ref:`cone-role-grid`). By contrast the *three
       edges* of
       :eq:`scattering-carrier-grid` are materialized methods and are
       declared — a diagram's arrows can have implementers where its
       nodes cannot.

What the kind predicts, and what the page's own prose does not
--------------------------------------------------------------

The eight kinds above sort cleanly, and the sort is the transferable
output of this audit:

.. list-table:: The kind of a statement predicts whether code can implement it
   :header-rows: 1
   :widths: 34 20 46

   * - Kind of statement
     - Implementable?
     - Reason
   * - Identity · Law · Canonical form
     - **No**
     - An identity between *quantities* has no carrier; a law enforced
       by absence has no symbol; a canonical form the tree declines to
       realize has no realization. There is nothing to point at.
   * - Typing rule · Definition
     - **Look for a declaration site**
     - A typing rule *can* have a materialized carrier — a class
       declaration, a Protocol parameter list, a set of typed methods —
       and where it does, that carrier is the implementer. A definition
       may or may not: :eq:`operator-apply` has a declaration site,
       :eq:`operator-solve` does not.

.. warning:: **The page's existing rationale prose is not a classifier —
   measured.**

   It is tempting to read the machine-readable ``.. (vv-status
   rationale)`` comment above each equation as already carrying this
   distinction, because the un-implementable rows do tend to say
   *"Mathematical identity"* while implementable ones tend to name a
   verb, a value, or a test file. :math:`[M]` across the 40 equations
   audited here, that reading does **not** survive contact:

   * only **28 of 40** carry a rationale block at all (**6** of the 8
     un-implementable rows, **22** of the 32 implementable ones), so a
     third of the page is silent either way;
   * the word *identity* appears in **5 of 6** rationale-bearing
     un-implementable rows — and in **11 of 22** implementable ones,
     i.e. half of them;
   * *"not a solver claim"* appears in **1 of 6** un-implementable rows
     and **5 of 22** implementable ones — pointing the wrong way;
   * a reference to a ``tests/`` file — the supposed implementable
     signal — appears in **2 of 6** un-implementable rows, including
     :eq:`operator-solve`, which has no implementer at all.

   The reason is a genuine ambiguity in the word, not sloppy writing: an
   **identity between quantities** (:eq:`apply-solve-parallel-identity`)
   cannot have a carrier, while an **identity between types**
   (:eq:`carrier-grid-operator-typing`,
   :eq:`harmonic-frame-is-galerkin`, :eq:`product-solve-reroute`) is
   *exactly* a claim about a class declaration and therefore can. Both
   are honestly called identities. So the useful narrowing feature for
   an inference engine is the **kind**, stated as a kind — not a
   keyword mined out of the rationale prose.

A last asymmetry, because it bounds what any amount of authoring can
achieve here: an equation that legitimately has **no** implementer still
attracts guesses, since the stand-down is triggered by a *declaration*
and there is no way to declare an absence. The eight rows above are the
part of this page's guessing load that cannot be retired by writing
directives — which is the case the kind taxonomy exists to solve.

Coverage of this pass
---------------------

The audit behind these declarations covered **40** of this page's
labelled equations: **32** declarable, realized by **57**
``.. implements::`` directives over **54** distinct symbols, plus the
**8** above.

Eight further labelled equations on this page were **outside** that
audit and carry no declaration yet:
``carrier-grid-interchange-witness``,
``tensor-product-axis-wise-composition``, ``sum-of-tensor-products``,
``octant-direct-sum-tensor-product``, ``eigen-standard-form``,
``eigen-resolvent``, ``eigen-k-posing`` and ``eigen-alpha-derivation``.
:math:`[M]` all eight attract **zero** edges of either kind today — no
guess and no declaration — so nothing is currently mis-attributed to
them; they are unfinished rather than wrong. The four ``eigen-*`` labels are the proper home of
:func:`~orpheus.numerics.eigenvalue.power_iteration` and the eigenvalue
tiers of :ref:`eigenvalue-posing` — declaring ``power_iteration``
against :eq:`operator-eigenvalue` instead would poach them, which is why
:eq:`operator-eigenvalue` names only the two ``compute_fission_source``
postings that build its right-hand side.



.. _canonical-maps:

Canonical maps and fields
=========================

Two kinds of map were once filed together as pointwise. A *field* :math:`M_f` is multiplication by a function :math:`f` on one space; it
is an element of that space's function algebra, so it names its space (:class:`~orpheus.numerics.elementary_operators.DiagonalOperator`
takes ``space``, and a field built without one is the interim, skipped by sums and products). A *canonical map*
(:class:`~orpheus.numerics.operator.CanonicalMap`) is determined by its ends alone: the identity :math:`\mathrm{id}_V : V \to V` of a
space and the zero :math:`0_{V,W} : V \to W` of a pair of spaces. It names no space of its own, so it is *unplaced* until a neighbour
places it, and one class each (:class:`~orpheus.numerics.operator.IdentityOperator`, :class:`~orpheus.numerics.operator.ZeroOperator`)
holds both states.

A sum or a product REPLACES an unplaced canonical map by its component on the spaces its neighbours already hold; no space is built
for it. The identity is placed as soon as one space is determined and the zero when both are; with less it stays unplaced, and that state
folds through sums, products, scalars, the dual, the adjoint and the inverse, so no wrapper lets an identity through where it does not
fit: the fused atom is read through its expansion, and the tensor product through its factors: one that awaits its ends (every factor an
unplaced canonical map) is refused beside an operand that fixes an end, since placing inside a tensor product or a fused atom is W2b's. Because :math:`\mathrm{id}_V` maps :math:`V` to itself, :math:`I + A` for :math:`A : V \to W` with :math:`V \ne W`, and
:math:`A_b + I` for :math:`A_b : V \to V^{*}`, are refused with
:class:`~orpheus.numerics.operator.IncompatibleOperatorComposition`, by the one law of placement, which refuses a word of identities
alone on two unequal spaces wherever it is met. Placement is total: a word that holds a placed leaf beside an unplaced one is placed
through, so :math:`0\,A + C` for :math:`A : V \to W` and :math:`C : V \to U` is :math:`0_{W,U} A + C`. The adjoint is linear on the canonical
maps, so :math:`(c\,\mathrm{id}_V)^{*} = c\,\mathrm{id}_V` and a sum of canonical maps takes its adjoint term by term; the adjoint
of a general sum stays a wrapper. The zero is asymmetric: a product
:math:`0\,A` has no neighbour for the codomain of the zero, so that end stays undetermined and the adjoint of the word is not posed, while
a sum absorbs the zero. :class:`~orpheus.numerics.operator.ZeroMorphism` is the same mathematical object as the placed zero and stays
for now as its declared twin. The scalar multiple of the identity is the one-term sum with that coefficient, so there is no class for
:math:`cI`.

.. _ends-census:

The ends census
===============

What it measures
----------------

An operator is a map between two spaces, and the mathematics assigns it those spaces: the ends of an operator are the space
where its input lives (the domain) and the space where its output lives (the codomain). The ends census asks, for every
concrete class of :class:`~orpheus.numerics.operator.LinearOperator`, whether its objects declare both ends and whether the
ends they declare are the ones the mathematics assigns. It is read by one script, ``tools/ontology/w2_donewhen.py``, on the
instruments of ``tests/_harness/operator_ends.py``: one walker, one verdict function, one ledger (a row per class holding the
end pattern the class declares and the verdict it reads) with one law per wrapper, and one table of the stored shortcuts.

The end pattern of a class is a typed value with five forms. ``Arrow`` is declared ``a -> b`` on two of the four spaces of a
hub (flux, source, importance, response); ``Same`` keeps the role; ``Partner`` is a Riesz leg; ``Free`` is any two ends (the
identity, the zero, a scalar read ``Free``: there is no scalar form); ``Outside`` is a role off the square, a head space of a
frame, a moment or a window. A wrapper has no row of its own pattern; it has a law. For :math:`A: V \to W` the inverse of
:math:`A` goes :math:`W \to V`, its adjoint ``.H`` (the composite of a Riesz leg, the dual and a second Riesz leg) goes
:math:`W \to V` as well, the ends swapping and nothing being dualised, and its dual goes :math:`W^{*} \to V^{*}`, each dual
end read from the spaces' own ``dual()`` and never from a table of the hub. A product chains its factors and refuses a middle
that does not match; a sum reads as its first ``Arrow`` term and, with none, as its first term.

The verdict of one object is one of seven words, ordered worst first, and the order of the checks is the order of the words
once the question can be put (an object with an end that is ``None`` reads *no ends*, or *unplaced*; one with no hub reads
*undecided*; one of a class with no row in the ledger reads *undecided*; these three are answered first). *off-square*: an
end has a leaf on an axis the hub's four spaces do not carry (a Legendre or harmonic head, a ``cells`` and ``corner`` index);
it is read first and for every pattern. *wrong space*: the ends are on the axes of the square but no space of the hub carries
them. *wrong variance*: the ends are spaces of the hub but not the ones the pattern asks. *no
ends*, *undecided* and *unplaced* as above, the last read only for a class under the canonical-map head
(:class:`~orpheus.numerics.operator.CanonicalMap`). *FITS*. The verdict is read per axis label, kind and chart, not per space: the hub's table says which roles carry each
(kind, chart) on each label, and an end reads the roles consistent with all its leaves. A Riesz leg that fails its own law reads *wrong variance*. A Riesz leg is judged by its own law,
``codomain == domain.dual()``, and not by the table. The dual is an
involution and no space says which of a space and its dual is the primal one, so the leg that raises into a space satisfies the same relation and a leg bound the wrong
way round also reads FITS: the direction of a leg is a limit of the instrument. A ``Free`` pattern reads FITS vacuously: any two ends fit it.

The population
--------------

The population is a walk. It starts from the seeds, follows every attribute of an ``orpheus`` object and every container, and
collects each :class:`~orpheus.numerics.operator.LinearOperator` once, by ``id()``: 62 of the 79 operator classes define no
equality, and the identity of the object is also the guard against a cycle, so what is counted are objects and not distinct
operators (34 identity objects stand on a few pairs of ends, ``None`` and ``None`` for the unplaced ones). It then asks each object found for its adjoint, its inverse and its
dual, and walks the answers (one pass; the walk reports it if its node cap is hit, and reports the walks stopped at its depth
cap of 14, and the number of derived forms the operators refuse, by reason). The classes are the mechanical walk of the
subclasses of ``LinearOperator`` under ``orpheus/``: 79 classes, 65 of them concrete, 29 of those defined in ``numerics/``. The
walk reaches 65 of the 65 concrete classes.

A seed carries the hub whose spaces it is built on, and that is a fact the gates assert for the seeds the harness builds from spaces: every
object such a seed holds has its ends among the end spaces the hub's own fixture builds (the assertion cannot fail for a seed the fixture
builds, which defines those end spaces). The seeds are the problems of the W1 fixtures (which call mesh constructors, ``Mesher``,
``Mesh2D`` and ``DiffusionMesh``, themselves), the solver and the splitting built from them, the frame operators, and a few operators that no
production path builds. The realized-sum seed is made of the slab fixture's own boundary operators and the two ``direct_`` seeds (a transfer
and an isotropic transfer) are built on the slab's spaces, so all three are keyed to the slab hub. A seed that
belongs to no hub is keyed to none: its objects are counted beside their class and set no verdict, and a class reads *undecided* only when it
has no object on a hub. 38 objects of 11 classes are built outside every hub; two classes are judged only through such seeds
(``CrossGramInverse`` and ``PointwiseOperator``). The restriction seed is the outflow restriction of a face of the box hub, on the hub's own bulk and trace spaces. The hubs that a mesh rewrite will add
(the box with a mixed wall, the slab with both faces reflective, the diffusion slab with albedo-one walls) are not seeded until the mesh
rewrite lands; the opening of the wave measured their object counts on 2026-12-19 in a walk outside the tracked tree, and that figure is not
reproduced here. The population, read on the ``orpheus/`` tree after the canonical-maps unit (A2), has 3098 objects,
520 structural and 2578 reached through a derived form; the realized-sum seed contributes 22 objects to the 3076 of the fixtures alone.

The object counts are a record and not a law: the fixtures the instruments read are rewritten by later units, so each count is
the reading of the tip it was taken at. The script prints them, the literal ``RECORD`` of the harness holds them, and one command
re-records them in place and prints the lines that moved::

    ORPHEUS_TREE=<tree root> <python> -I <tree root>/tools/ontology/w2_donewhen.py --record

What is pinned hard is what survives a change of fixtures: the classes the walk reaches, the ledger (the pattern and the verdict
of each class), the planted controls of the verdict function (a negative and a positive for every branch that can read a
verdict, among them a Riesz leg that obeys its law and one that does not), the planted law of the wrappers (a correctly bound
atom and its adjoint, inverse and dual all read FITS, and each law replaced by another's reddens the reading), and the leaking
set of the shortcut table below.

The readings today
------------------

A class reads as a pair: the worst verdict over its objects on the square that stand on a hub, and ``k of N`` objects off the square; it
reads *off-square* alone only when every one of its hub-keyed objects is off. Objects built outside every hub are counted beside the class and
do not set its verdict. On the ``orpheus/`` tree after unit A5a, of the 65 concrete classes, 15 read FITS, 23 wrong variance, 4 wrong space,
14 off-square, 5 no ends and 2 undecided (and 2 unplaced); of the 29 defined in ``numerics/``, 8 read FITS, 5 wrong variance, 4 wrong space, 4 off-square, 4 no
ends and 2 undecided (and 2 unplaced). Twenty-six classes have objects off the square (960 objects), because an end of the object carries an axis the hub's
square lacks: a Legendre or harmonic moment axis (the frame, harmonic, Legendre and window classes, whose role is off the square by
definition, and the moment-space objects of the fission, scattering, N2N, Riesz-leg, adjoint and dual classes) or a ``cells`` and ``corner``
index (the coupled, Green, matrix-inverse and radial-characteristic classes and the objects of the operator sum, product, adjoint, inverse
and dual on them). The wrapper classes (the operator sum, the operator product, the adjoint, the inverse and the dual) are the operator
algebra: their laws are pinned by the planted atoms. The classes that read wrong variance are the transport, diffusion, streaming and sweep atoms, the two ``direct_``
seeds' classes, the flattened operator and the adjoint and the inverse wrappers; this page does not count the atoms as a defect of the operator
algebra. An end that stands on a restricted trace space (the boundary operators) or a moment space is judged by its labels, kinds and charts and
not by equality with a space of the hub. Five classes read no ends:
``DiagonalOperator`` and ``PointwiseOperator``, whose ends are the space of a field, and ``RadialCharacteristicReconstruction``,
``RankOneOperator`` and ``TensorProductOperator``, which await ends from no neighbour; the last three are the ones the
script counts as awaiting no ends. ``IdentityOperator`` and ``ZeroOperator`` read *unplaced*: the objects of the population that
are placed (the identity inside ``frame.conjugate``) are components with ends, and the rest await a neighbour. ``TraceRestrictionOperator`` takes both ends as required keywords and reads *undecided*, being built outside every hub.

One measurement is printed beside the rows and is not a verdict on any leg. On six of the eight hubs (every SN hub: the slab, the
sphere, the cylinder, the box and the two variants of scattering order one) ``flux.dual()`` is not the hub's response space: on the slab the
angular factor of the dual of the flux is function-integrated where the response is function-density, so the Riesz leg of the
flux does not land on the response. The Riesz legs are judged by their own law, which they pass; the measurement says that 808 of
the 842 Riesz-leg objects stand on those six hubs. It is an input to the question of kinds of wave W3. On the diffusion and the
homogeneous hub the duals are the partners.

Three more rows are read from the tree. Three classes assign ``self._domain`` or ``self._codomain`` by hand
(read by parsing the sources): ``CoupledOperator`` and ``SystemRestrictionOperator``, which wave W2b re-spells, and ``OperatorSum``, whose ends are stored because
they are the pair agreed over everything that entered the sum, an absorbed zero included, and not a function of its surviving terms. The five
other classes that held their ends by hand, ``CrossGramInverse``, ``PermutationOperator``, ``SparseAssembledOperator``, ``TraceRestrictionOperator`` and
``ZeroMorphism``, are subclasses of :class:`~orpheus.numerics.operator.StoredEndsOperator`, the one mechanism: two required keyword-only ends, each write-once. The sum of the identity
with an operator that is not an endomorphism is refused: ``I + A`` for ``A`` from one space to a different one, and ``Ab + I`` for an
operator from a space to its dual, raise :class:`~orpheus.numerics.operator.IncompatibleOperatorComposition`
(:ref:`canonical-maps`). ``ConstantMultiplier`` has no definition and no reader. The concept of the canonical maps,
``canonical-map``, has one head and two arms.

The shortcut table
------------------

A shortcut returns a stored object where a round trip would compute it: ``A.H.H`` is ``A`` where ``A`` descends
(:ref:`operator-adjoint-descent`). It is exact when the stored object
and the computed one agree on the live coordinates of the codomain, for every input (the codomain-side block), which is what the
leak :math:`P_W A (I - P_V)` of an operator that sends a kernel direction into the live outputs measures. Twenty-seven sites of
the code are read, each on a space of full rank and on singular spaces. Seventeen of the 27 compare two matrices and are read on
three blocks by one function (a further site reads a round-trip residual on the same three blocks, one reads a definition
defect, and one, the face pairing's inverse, is read nowhere): the whole chart, the two-sided live block (inputs and outputs restricted to the coordinates the
metric sees) and the codomain-side live block; the projectors are those of each end's subquotient. The two-sided block cannot
see a leak, because it restricts the input too, so the computed double adjoint equals the operator there whether or not the
operator leaks; the codomain-side block does. Seven sites have no space to restrict or no object built, and read one residual, which stands in all three columns.
On the singular space five sites hold no reading, because the door refuses their operand, which does not descend
(:ref:`operator-adjoint-descent`): the double adjoint, the swap of the adjoint and the inverse, and the three posings that
inherit the double adjoint. No site reads inexact. The stored pullback pair of the axis retraction is read and
recorded and is excluded from every target.

What it cannot see
------------------

The census reads the ends an object declares, and not whether the operator acts as its ends say; the apply test of the
exploratory instrument is not ported. A class reads FITS if every object that was found reads FITS, so a class that the seeds
reach only through a well-formed object reads FITS whatever the other objects of the same class would read. The ledger is an input
and not a finding: a class missing from it reads undecided. The walk reaches what the seeds reach and the derived forms of what it
reaches in one pass, so an operator that only a mesh-built hub holds is not in the population, and an object that only a
derivation of a derivation holds is not found; the derived forms an operator refuses are counted and not walked. The role of an
object is judged against the four spaces of the hub its seed names, so an object built outside every hub is undecided and says
nothing about its ends.


.. _operator-algebra-history:

Development history
===================

This is a reverse-chronological (latest first) changelog of the major
**architectural** milestones in the operator algebra. Iteration-rate
work, gate counts, and intermediate replans are deliberately omitted —
see the GitHub issues and the per-phase plan files for that granularity.
⚠ **Read the** *When* **column, not the position.**  Four rows sit out of
date order: the three that were floated to the top while marked *in
development* (now dated — see below) and the 2026-08-19 cone entry, which
was appended where its subject belongs rather than where its date does.
Entries marked *(in development)* live on an unmerged feature branch and
have no landed merge-to-``main`` hash yet; trust ``git`` over this table
for merge status.  ⚠ **That marker is a snapshot and it rots.**  ``[M]``
2026-09-13: all **three** rows still carrying it had merged — two of them
said so in their own *Where* column while the *When* column still read
*in dev*, and the third named a branch that no longer exists.  All three
are now dated.  Re-run ``git merge-base --is-ancestor`` on every such row
before quoting it; a row that contradicts itself across two columns is
the cheapest tell.

.. list-table::
   :header-rows: 1
   :widths: 10 50 12 28

   * - When
     - Architectural milestone
     - Issue
     - Where
   * - 2026-12-10
     - **The angular trace form carries the face area.** The face-spatial factor of every angular trace summand is :math:`\mathrm{Diag}(A_f)` and the leakage of a face is the integral of the codomain of the net-current function, so the trace metric is the surface integral. The full account is :ref:`spaces-trace-area`; ERR-130.
     - #685
     - ``refactor/ontology-w1-n10c`` (in development: trust ``git`` for merge status)
   * - 2026-12-09
     - **The carrier of a sum is the tensor arm's, and a face field is the element of its sum.** The carrier of a sum, formerly a pair of zero factories, is the tensor arm's ``CarrierSpec`` (any callable mint), a derived sum keeps it through one settle rule, each
       concrete ``FaceField`` leaf is a carrier of its face sum (``summand_labels``, ``block``, ``blocks``, ``with_blocks``), the sum's pairing is the loop over its summands (32 of 105 stored ``inner_product`` and ``norm`` keys of the composite record move; no physical answer moves),
       and the flat arm of the sum's ``inner_product`` with its debt tags is deleted. The full account is the development-history row of :ref:`spaces-direct-sum`.
     - #760
     - ``refactor/ontology-w1-n10b`` (in development: trust ``git`` for merge status); the commit ``docs(theory): the carrier of a sum (Closes #760)``
   * - 2026-12-09
     - **The diagonal form's two ends have one spelling.** The diagonal frame head's integrated end is the dual metric of its Gram's diagonal, ``x / w`` (zero where ``w`` is), as for every
       other diagonal factor; the reciprocal product ``(1/w) x`` (``_masked_reciprocal``) is deleted. The metric bytes of the moment heads of the slab and the sphere move in the last bit; no physical answer moves. The full
       account is the development-history row of :ref:`spaces-tensor-of-factors`.
     - #756
     - ``refactor/ontology-w1-n10a`` (in development: trust ``git`` for merge status)
   * - 2026-11-29
     - **The boundary trace of this section is a direct sum over faces of tensor spaces.** The class this section named as the one
       unified trace space, its per-face tier class and the scalar twin are deleted; the trace is the sum
       :func:`~orpheus.numerics.trace.trace_space` builds, the tiers of a face are functions of its summand and half-range, and the
       method space holds the pairing (:ref:`bc-trace-direct-sum`, the full account and its development-history row at
       :ref:`bc-history`).
     - #685 #759 #760
     - ``4a0f8cdb4`` on ``refactor/ontology-w1-n06``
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
   * - 2026-11-01
     - **The transport phase spaces have raw constructors, and the transport
       tests are posed on them** (Phase 4 of ``.claude/plans/layer_dag.md``,
       ruling 24). :mod:`orpheus.transport.phase_spaces` spells each space's
       rule once, as a function of a material mesh and the method's
       generators: ``angular_bulk_space`` and
       ``angular_trace_space`` (and ``angular_face_layout``, retired when the trace became a direct sum whose layout is its own), and ``scalar_trace_space``, which then refused a
       mesh of two or more axes (a declared scope boundary, #685; the builder refuses nothing now, and ``DiffusionMesh`` refuses a
       mesh of two or more axes where it is built). The trial
       widening is the scheme's verb ``trial_space(space, axes)``, which
       refuses axes that disagree with the space, and the traced faces are
       one list, ``orpheus.mesh.trace_face_shapes``, which retires the face
       inventory ``SNProblem`` and ``DiffusionMesh`` each spelled.
       ``SNProblem`` and ``DiffusionMesh`` mint their spaces by one call each
       and keep them cached (:ref:`indexing-carrier-cached-mints`). Two
       space-keyed entries replace carrier-keyed ones for a caller holding
       only a space: ``BoundaryField.from_face_arrays_on`` and
       ``AngularBoundarySourceSink.prescribed_inflow_on``. The latter writes
       the projector :math:`\iota_-\circ\gamma_-` through
       ``trace.inflow_restriction(face)`` (a method retired since: the restriction is
       ``method_space.restriction(face, "inflow")``), and ``from_method`` places its
       samples with the scatter :math:`\iota_-`, so the two hand-written
       inflow masks that covered for each other on the declared route are
       gone (qa finding F1; ERR-047 names each route's catchers).
       Tests: ``[M]`` the open list of test-layer violations,
       ``OPEN_TEST_LAYER_VIOLATIONS`` in ``tests/gates/test_test_layers.py``,
       goes from 139 rows to 39; the 100 rows cleared are 77 transport and
       23 numerics (the census of ``scratch/layer_dag/phase4/census.md``).
       Six new gate files pin the constructors against hand-built
       references and the hub mints against the constructors. Over eight
       test directories and the layer gate file, ``--collect-only`` gave 13191 ids
       before and 13276 after: 126 moved, 85 added, 0 lost
       (``[M]`` 2026-11-01, ``scratch/layer_dag/phase4/landing_report.md``,
       section 3); the review round added 7 more, 92 in all.
     - #685, #686
     - ``705c7a25``
   * - 2026-11-01
     - **The numerics law gates are posed on numerics data alone**
       (Phase 2 of ``.claude/plans/layer_dag.md``, ruling 40). The pencil,
       posing, outcome and gauge gates stay in ``tests/gates/numerics/``
       and are re-based on ``tests/gates/numerics/_energy_pencil.py``, a
       pencil on the energy axis alone whose predicted kernel is trivial
       for a reason it checks on its data; their S\ :sub:`N` rows went to
       the S\ :sub:`N` gates. Retired as dominated, each with its twin
       measured by the spec's mutation battery: the five
       ``TestLawTheKernelGauge`` rows on the S\ :sub:`N` hub's
       gauge (twins in ``tests/gates/numerics/test_kernel_projection_gauge.py``
       and ``tests/gates/sn/operators/test_loss_kernel_gauge.py``); the
       three :math:`k_\infty = \operatorname{tr}(A^{-1}F)` rows against
       ``kinf_and_spectrum_homogeneous`` (twin
       ``tests/gates/homogeneous/test_kinf_exact_reference.py``); and six
       copies in the rank grid, whose three non-fissile mixtures were one
       input to the rank law (12 ids became 8, adding rank 2). Added: the
       metric-reading adjoint row on a weighted space, and the source's
       ends law. The adjointability census over every method's operators
       moved to ``tests/gates/test_adjointability_is_honest.py``, the
       numerics operators' rows staying in the numerics file. The
       verification of :eq:`kernel-gauge-section` and :eq:`pencil-family`
       is re-cited accordingly at each equation.
     - —
     - ``8c36a887``
   * - 2026-10-31
     - **The predicted kernel is checked by a measured near-kernel**
       (unit U3b of ``.claude/plans/space_membership_covector_gauge.md``,
       its witness step). New: :mod:`orpheus.numerics.near_kernel`,
       ``NearKernel`` with a dense route (the SVD, the cut
       ``RANK_RTOL``, up to ``DENSE_LIMIT``) and a predictor-blind block
       route (block subspace iteration on the averaged splitting map
       :math:`(I + M^{-1}N)/2`, the left vectors from the dual split's
       map), both quotiented by :math:`\ker G` and returning the left
       vectors in ``PredictedKernel.H``'s coordinates.
       ``FlattenedOperator`` gains ``inverse()`` (the flattened inverse).
       It checks and never decides
       (:ref:`fredholm-near-kernel-witness`, with the refuted
       matrix-free routes and the two defects its rows caught).
     - #616, #681
     - ``01d889f7``, merged @ ``1c1d8d1c``
   * - 2026-10-31
     - **Every posing derives its Fredholm verdict from the pencil's
       predicted kernel** (unit U0 of
       ``.claude/plans/space_membership_covector_gauge.md``, the user's
       rulings R3 of 2026-10-30 and of 2026-10-31). A posing
       :math:`A\psi = q` is decided before anything is inverted:
       ``Solve`` on a trivial kernel, ``Gauge`` when the source is
       annihilated by the left kernel (the minimum-:math:`G`-norm member is
       returned), ``NoSolution`` otherwise
       (:eq:`fredholm-posing-alternative`). New:
       :mod:`orpheus.numerics.fredholm` (``PredictedKernel`` with the right
       and left summands, its ``.H``, ``deflate`` and ``of_closed_blocks``;
       the verdict types; the cut ``CONSISTENCY_RTOL``, the coordinate
       cosine on each annihilator's declared support);
       :mod:`orpheus.numerics.evidence` (the evidence sum, moved out of the
       outcome module so the verdict can carry it);
       :mod:`orpheus.transport.absorbing_chain` (the absorption-free closed
       classes from declared data); ``OperatorPencil(kernel=...)``,
       ``EigenPosing.solvability`` (the kernel must be the whole pencil's,
       :eq:`fredholm-eigen-whole-pencil`, symmetric under ``.H``),
       ``SourcePosing.of_pencil`` and ``SourcePosing.solvability``;
       ``ExitReport.solvability``; ``SourceOutcome.gauge`` read off the
       posing (its slot retired); ``MatrixInverseOperator.reciprocal_condition``
       (``c2a88dfc``). Direct methods factorise :math:`A + \Pi`
       (:eq:`fredholm-deflated-loss`, nonsingular iff the kernel is
       semisimple). A composite space's metric acts on its flat
       coordinates (``5ce66815``, #666's flat half), so a kernel gauge on
       a ``DirectSumSpace`` works; the gauge admits a multi-axis leaf
       space on its flat chart. S\ :sub:`N`'s
       ``build_loss_kernel_gauge`` and ``_exit_gauge_trace`` retired for
       the predictors of :ref:`sn-loss-kernel-predicted` and the
       full-field ``_exit_gauge``. Refuted on the way, with their reasons
       in :ref:`fredholm-posing-verdict`: R2's physical-versus-discretization
       split, the cancellation ratio, LU-then-project, and per-entry
       emission probes (the adjoint could never refuse). Closes the defect
       ERR-123.
     - #666, #665
     - ``5ce66815``, ``54aef2ca``, ``c2a88dfc``,
       ``ef5eea29``, ``119383f9``, merged @ ``1c1d8d1c``
   * - 2026-10-31
     - **The kernel gauge is a numerics projector; a method supplies only
       its generators** (unit U3 of
       ``.claude/plans/space_membership_covector_gauge.md``). The
       :math:`G`-orthogonal projector onto an explicit kernel and its
       minimum-:math:`G`-norm section moved from S\ :sub:`N` into
       :class:`~orpheus.numerics.kernel_projection_gauge.KernelProjectionGauge`,
       a direct sum of spanning summands, with
       :meth:`OrthonormalSpanBasis.of_generators
       <orpheus.numerics.basis.orthonormal_span_basis.OrthonormalSpanBasis.of_generators>`
       doing the rank cut and the :math:`G`-orthonormalisation in one
       :math:`\sqrt G`-weighted SVD. :math:`\Pi` is spelled in the
       operator algebra (an operator sum of ``gather.H @ projector @
       gather``, the zero morphism when empty), so its transpose follows by
       law. Overlapping summands are admitted iff mutually
       :math:`G`-orthogonal (the union kernel of ruling R3); the metric is
       read through the new verb :meth:`HilbertMetric.diagonal
       <orpheus.numerics.metric.HilbertMetric.diagonal>`
       (:ref:`spaces-metric-diagonal`), and a non-diagonal metric is a
       declared scope boundary; a declared zero unit is checked before it
       is stored. The S\ :sub:`N`
       classes ``LossKernelGauge`` and ``LossKernelBasis`` retired, and
       ``build_loss_kernel_gauge`` (itself retired at U0, the row above)
       hands the pair generators over. ``apply_transpose`` became the
       Euclidean transpose; the predecessor returned :math:`\Pi`, which is
       :math:`G`-self-adjoint and not symmetric (``[M]`` 46 % apart on the
       S\ :sub:`N` boxes; nothing read it). The exit reports the correction
       in the trace's :math:`G`-norm (:ref:`sn-exit-gauge`). The
       ``KernelGauge`` protocol's parameter is ``state``. See
       :eq:`kernel-gauge-section`.
     - #664
     - ``2431e2f0``, merged @ ``1c1d8d1c``
   * - 2026-10-22
     - **An axis is identified by what fixes its space, and a space by
       one key** (package S7 of the numerics untangling, halves S7a and
       S7b, landed as one merge; rulings 58, 63, 64, 71, 81 to 88).
       S7a: ``Axis.generator`` and its narrowing accessor
       ``generator_as`` became ``Axis.origin`` (retired at unit N12 of
       wave 1 of the ontology chart, :ref:`spaces-development-history`), the closed sum
       ``FromMeasure | FromQuadrature | FromBasis | FromFrame |
       Declared`` read by exhaustive ``match``, from which the axis
       derives its kind, its support, its atoms and its coefficient
       layout; ``Axis(kind=...)`` is gone, and the five quadrature
       consumers refuse any other arm through
       :func:`~orpheus.numerics.axis.quadrature_refusal`. The axis content
       gained the support and the atoms (a nodal axis is fixed by its
       manifold, atoms, measure and label), and
       :meth:`FunctionSpace.identity_key
       <orpheus.numerics.space.FunctionSpace.identity_key>` became the one
       definition of space ``==`` and ``hash`` (axes plus the dense
       overlay's matrix; a named leaf's class, name and shape; a
       composite's members' keys), retiring 12 subclass equality pairs.
       ``FunctionSpace.of_measure(measure, label)`` and
       ``DiscreteMeasure.axis_label`` replaced ``DiscreteMeasure.space``,
       so a frame's measure space IS the :math:`S_N` angular space over
       the same rule; ``test_space`` reads ``frame.test is frame.basis``
       (ruling 58); ``Quotient``'s SymPy fields left its comparison so an
       orbit-space support can be keyed. S7b: each basis carries its
       coefficient layout (:mod:`orpheus.numerics.coefficient_layout`:
       ``HarmonicLayout``, ``LegendreLayout``, ``CellLayout``,
       ``ModeLayout``) and its continuum Gram ``coefficient_weights``;
       :meth:`TensorSpace.of_basis <orpheus.numerics.space.TensorSpace.of_basis>` over the one
       generic coefficient axis replaced ``Basis.space``, so
       ``SphericalHarmonicSpace``, ``LegendreSpace``, ``HarmonicAxis``,
       ``LegendreAxis`` (with ``spent_axis``), the ``MomentHead`` protocol,
       ``TensorProductSpace.find_factor`` and ``_padded_metric_tensor``
       retired, and the four head doors read
       :func:`~orpheus.numerics.spaces.moment_head.moment_head_axis` /
       :func:`~orpheus.numerics.spaces.moment_head.head_layout`. The
       user's rulings in implementation: a zero modal unit is legal
       (86), the loss-kernel gauge's unit is declared zero with a witness
       gate (87, proof owed in #636), a partition's raw coefficient head is
       measure-free and its marginal refuses (88), and a unit cell and the
       quotient point are distinct spaces related by a map (85). The six
       measured identity collisions of #631 separate; `[M]` the no-move
       baseline (100 cases) differs in 0 of 100. Pinned by
       ``tests/gates/numerics/test_axis_identity.py`` and
       ``tests/gates/numerics/test_heads_on_the_axis.py``. See
       :ref:`spaces-axis-origin`, :ref:`spaces-axis-identity`,
       :ref:`spaces-identity-key` and :ref:`spaces-moment-head`; the
       pre-S7 design record of the provenance slot and the head classes
       is the function-spaces page at ``dd17f678``.
     - #631, #636
     - ``[LANDED e80ec738]`` (S7a ``47e7bfaa``, S7b ``ac6c6558``, the inverse-face fix ``96ec89fd``, docs ``56b3ef92``)
   * - 2026-10-21
     - **The dual space carries the inverse Riesz form, and a degenerate
       metric is a quotient** (package S6 of the numerics untangling,
       halves S6a and S6b, landed as one commit; rulings 26, 74, 75, 76
       and 80). S6a: a metric
       has a dual, :meth:`HilbertMetric.dual
       <orpheus.numerics.metric.HilbertMetric.dual>`, the face swap
       :class:`~orpheus.numerics.metric.DualMetric` (bit-identical,
       cached, an involution by ``is``; a ``FactoredMetric`` duals its
       blocks). ``DualSpace`` (a class deleted at N07; the dual is the verb ``V.dual()`` of each arm now) carried :math:`G^{+}` through its primal,
       copied nothing, refused a mismatched shape or a metric source of
       its own, and never equalled its primal, so the composition guard
       refused ``R @ R.dual()``, as it still does. ``V.dual()`` is memoised per space (one
       slab adjoint solve minted 5 645 duals before, 2 after); a
       full-field, coupled or tensor-product space's dual is the composite
       of its members' duals, and the product builder resolves each
       factor's metric once. The Riesz legs admit dual spaces
       (:math:`\flat^{*} = \sharp`) and ``posed`` reads only the ends and
       the metric-free flag; both ``is_adjoint_posed`` definitions,
       ``_DualOperator.adjoint`` and ``AdjointOperator.dual`` retired, and
       the dagger–dual commutation is a gated law. Only the constant
       multipliers (the canonical maps ``IdentityOperator``,
       ``ZeroOperator``) are metric-free; a field multiplier commutes only
       with a diagonal metric, so a spaceless ``DiagonalOperator.H``
       refuses (#625). S6b: ``HilbertMetric.rank(shape)``,
       ``FunctionSpace.rank`` (a composite sums its members') and
       the live projector :math:`= G^{+}G` (then ``FunctionSpace.project_live``, since moved to the test side); today's adjoint is
       already the quotient adjoint (87 of 87 production rows map the
       kernel into the kernel), and its laws are gated modulo the kernel.
       No production number moves. Pinned by
       ``tests/gates/numerics/test_dual_metric.py``,
       ``tests/gates/sn/operators/test_dual_metric_sn.py``,
       ``tests/gates/numerics/test_quotient_metric.py`` and
       ``tests/gates/sn/operators/test_quotient_adjoint_sn.py``. See
       :ref:`spaces-dual-space` and :ref:`spaces-quotient`.
     - #617, #625
     - ``[LANDED ff06d5ab]``
   * - 2026-10-21
     - **The Strategy mints the Green, and the Green owns its
       realisation** (package S4 of the numerics untangling; rulings
       65–70). ``Splitting.green(realisation, extra_gains=…)`` mints
       ``GreenOperator(M, N, realisation=…)``, and every production
       within-group solve, the ``KEigenvalue`` inner and the adjoint
       entries read that Green instead of a hand-built
       ``SourceIteration(seeded_inverse(M), N)`` or ``KrylovAcceleration``.
       The Green has three faces: ``apply`` the promise, ``driver`` the
       relaxation (constructed in one place, and ``apply`` is written over
       it), ``step`` the splitting map, which retired the free function
       ``fixed_point_step``. The realisation is a value:
       ``Richardson(*, representation, corrector)`` derives its
       preconditioner from :math:`M^{-1}` through the ``Representation``
       (four maps: ``precondition``, ``rebind``, ``analyse``,
       ``reconstruct``; the 2-D window is ``AngularMomentWindow``, which
       replaced ``_maybe_window``), and ``Krylov(P, restart)`` keeps a free
       left preconditioner. The driven gains are derived from :math:`N`'s
       terms, a scaled lift re-bound then scaled. ``KEigenvalue(posing,
       implicit, explicit)`` became ``KEigenvalue(posing, green)``.
       ``seeded_inverse`` keys on one predicate, ``accepts_seed``, so a
       scaled inverse obeys one seed law in the driver slot and on its
       direct face. ``G.H`` stays the base ``♯ ∘ dual ∘ ♭``. Pinned by
       ``tests/gates/numerics/test_strategy_mints_green.py`` and
       ``tests/gates/sn/solve/test_strategy_mints_green_sn.py``. See
       :ref:`green-strategy-mints`.
     - —
     - ``[LANDED fb034da3]``
   * - 2026-10-20
     - **Assembly is a homomorphism out of the algebra, downstream of it**
       (package S3 of the numerics untangling; rulings 24 and 60–62). The
       composites' ``assemble()`` methods retired into one functor,
       :func:`~orpheus.numerics.assembled_operator.assemble`, whose arms
       realise :eq:`matrix-functor-homomorphism`: a combination folds left
       in insertion order (the fold of ``apply``), a word multiplies, a
       fused atom assembles its expansion, and a leaf's emission is
       converted to CSR before any coefficient touches it. Each emitter
       implements ``assembled_matrix(emit)`` and returns a raw sparse
       matrix; only the functor wraps it. The domain composites
       (``CoupledOperator``, ``BulkLift``, ``FlattenedOperator``) keep their
       laws in their own modules and recurse through ``emit``.
       ``SupportsAssembly``, ``assemblable`` and ``MissingAssembly`` moved
       from ``operator`` to ``assembled_operator``, which removes the
       import cycle between the two; ``operator`` keeps only the flag
       ``is_assemblable``. ``as_matrix`` became the probe alone (the
       matrix is fixed by the spaces, the algorithm by the consumer): the
       delegation to assembly and the private ``_as_matrix_by_probing``
       retired, ``dense`` is the structural densification, and
       ``MatrixInverseOperator`` factors ``dense(inner)``. Pinned by
       ``tests/gates/numerics/test_assembly_functor.py`` and the
       concept-order gate. See :ref:`operator-algebra-assembly-axis`.
     - —
     - ``[LANDED 6f256ea6]``
   * - 2026-10-20
     - **A sum is a formal linear combination, a product a flattened
       word** (package S2 of the numerics untangling; rulings 23 and
       50–54). ``OperatorSum`` is ``{word ↦ coefficient}``, unordered for
       equality and insertion-ordered only for the left fold of ``apply``;
       ``OperatorProduct`` is a flattened word of :math:`n \ge 2` factors.
       ``ScaledOperator`` and ``SumOfTensorProductsOperator`` retired into
       the combination; every zero is absorbed, so :math:`0\cdot A` is the
       zero map. A sum of two or more terms has no inverse of its own: its
       inverse is named by its split, ``GreenOperator(M, N)``, and the
       left-spine head contract retired. ``+``, ``-`` and ``@`` never
       fuse: the three fused composites are atoms with an ``expansion()``,
       built by their owners. The dual distributes over terms and factors;
       the Hilbert adjoint is taken once at the composite's ends. Pinned
       by ``tests/gates/numerics/test_linear_combination.py``. See
       :ref:`composition-algebra`.
     - #617, #625
     - ``[LANDED 4e5ee36b]``
   * - 2026-10-18
     - **The adjointability flag asks one question, and** ``.H`` **asks
       two.** ``is_adjointable`` had answered both "a Euclidean transpose
       is coded" and "the Hilbert adjoint is posed", and was wrong in both
       directions (``True`` on the 2-D sweeps whose reverse scan raised
       until #616,
       ``False`` on the inverses, the Green, the masked boundary half and
       the bulk analysis whose transposes exist). It now answers the first
       and gates ``.dual()``; :func:`~orpheus.numerics.operator.posed`
       answers the second, and ``.H`` exists iff both hold. A third
       forward capability, ``is_transpose_invertible`` /
       ``solve_transpose``, carries the inverse family's one transpose law
       :math:`(A^{-1})^{\mathsf T} = (A^{\mathsf T})^{-1}` on
       ``InverseWrapMixin``; the Green's dual is the Green of the dual
       sum, and its ``.H`` is the base's (no override). A first attempt that kept one flag broke every
       fission adjoint and was caught in review (ERR-117). Pinned by
       ``tests/gates/numerics/test_adjointability_is_honest.py`` (its
       census over every method's operators is, since layer DAG Phase 2,
       ``tests/gates/test_adjointability_is_honest.py``). See
       :ref:`operator-adjoint-two-questions`.
     - #614, #616
     - ``[LANDED 31f14c93]``
   * - 2026-08-28
     - **A discretization scheme closes ONE axis — the angular closure
       owns its march, and the operator composes the two** (un-weld
       campaign, phase P4.9a).  The Morel--Montry angular march had a
       second, inline spelling inside
       :meth:`~orpheus.transport.spatial.diamond.DiamondDifference.update`,
       and the twin was **forced**: ``transport`` is an L2 package and
       ``sn`` an L3 one, so ``FORBIDDEN_EDGES["transport"]`` (gated per
       module in ``tests/gates/test_layer_imports.py``) made it impossible for
       the scheme to *call* the closure that owns the relation — it could
       only re-spell it.  P4.9a moves the responsibility up to the site
       that already sees both packages: the march has one production
       spelling
       (:func:`~orpheus.sn.angular.closure.march_psi_half_step`, with the
       batch kernel delegating to it and
       :meth:`~orpheus.sn.angular.closure.AngularClosureBase.advance_psi_half`
       as the per-cell entry), and the SN walk applies it.  The scheme
       now receives the angular axis's effect on the balance as two
       **assembled** contributions, ``angular_denom_term`` and
       ``angular_numer_upstream``, whose slab values are the neutral
       elements of the sums they enter — so the L2 layer names no
       Morel--Montry quantity at all.  Four consequences: the scalar
       twin ``cell_balance_terms`` retires onto
       :func:`~orpheus.transport.spatial.cell_balance.cell_balance_for_streaming`;
       the visit family goes purely spatial (``UpstreamState`` loses
       ``angular_upstream``, ``CellResult`` loses
       ``outgoing_angular_state``, ``CellVisit`` loses the closure stamp
       and with it ``SNProblem._make_cell_visit``); the closure **mints**
       its own scan constants instead of the cache deriving them; and
       Linear-Discontinuous's curvilinear refusal is re-keyed from a
       retired field's presence onto two value signals, which is a
       guard reachable without a Problem.  The two arithmetic forms of the
       march are welded by gate rather than unified by spelling — `[M]`
       they agree bitwise on only :math:`46`–:math:`51\,\%` of inputs
       (:math:`\max|\Delta| = 1.776\times10^{-15}`), and on
       :math:`100\,\%` exactly where :math:`\tau` is bitwise
       :math:`\tfrac12`.  See
       :ref:`sn-p49a-closure-owns-the-march`.  ⭐ Its sequel **P4.9b**
       (2026-08-28) finishes the arc one level up: the streaming operator
       is **posed** with both closures — three required fields, no
       defaults and no guards, with a ``pose`` classmethod reading the
       hub — so the walk consumes what it was handed instead of reaching
       back into the hub, and the fused scan table becomes the solution
       strategy's lazily-resolved artifact rather than the operator's or
       the hub's.  See :ref:`sn-p49b-operator-poses-with-closures` and
       the S\ :sub:`N` :doc:`/theory/methods/sn/history` entry.
     - #407
     - merged to ``main`` (branch
       ``refactor/unweld-p49a-closure-owns-march``, deleted post-merge;
       ``[M]`` 2026-09-13 the landing record ``6b111493`` is an ancestor
       of ``main``)
   * - 2026-07-12
     - **The curvilinear ψ½ ray is System B of a 2×2 coupled block
       operator** — the augmented S\ :sub:`N` within-group problem is
       posed as a 2×2 block system over **System A** (the transport
       :class:`~orpheus.transport.full_field.FullField`) and **System B**
       (the ψ½ radial-characteristic ray). The four blocks — the seed
       :math:`A_{AB}`, the emission :math:`A_{BA}`, the radial march
       :math:`A_{BB}` (its direct Carlson solve IS the inverse) — are
       named operators assembled by the N-general
       :class:`~orpheus.numerics.coupled_system.CoupledOperator`
       machinery; :func:`~orpheus.sn.coupled_system.build_within_group_system`
       is the one production spelling, and System B's presence is
       **structural** (it exists iff the Problem carries a ray). See
       :ref:`coupled-block-operator`.
     - #280 / #282
     - ``main`` (``6732778a``)
   * - 2026-07-04
     - **The assembly axis — structural sparse emission as the third
       Mat-functor realization** (stencil-assembly campaign, Phase 2b).
       ``as_matrix`` gains a second realization beside apply-to-basis
       probing: leaves that know their stencil emit a
       :class:`~orpheus.numerics.assembled_operator.SparseAssembledOperator`
       (a :mod:`scipy.sparse` serialization of the operator, not a new
       COO-builder algebra), and the axis carries the full three-layer
       surface minted like inverse/adjoint —
       :attr:`~orpheus.numerics.operator.LinearOperator.is_assemblable`
       predicate, ``operator.SupportsAssembly``
       narrowing Protocol, ``operator.assemblable``
       ``TypeGuard`` bridge, and the eager
       ``operator.MissingAssembly`` refusal. The
       composers recurse through the homomorphism laws (Sum → ``+``,
       Product → ``@``, Scaled → scalar ``·``; TensorProduct → ``kron``
       deferred, no consumer), and ``as_matrix`` **delegates** to the
       densified emission when ``operator.assemblable``
       (ruling R2), with the probing loop retained as
       ``_as_matrix_by_probing`` — the fallback AND the anti-tautology
       oracle the probed≡assembled gates force. First production consumer:
       the diffusion resolvent
       ``MatrixInverseOperator(FlattenedOperator(A, template))`` now
       LU-factors the **assembled** matrix automatically (probed↔assembled
       measured bit-identical, max :math:`|\Delta| = 0`; a Mode-11 sentinel
       proves the delegation executes). See
       :ref:`operator-algebra-assembly-axis`.
     - #272
     - merged to ``main`` (branch ``refactor/spatial-promotion-assembly``,
       deleted post-merge; first assembly commit ``83a0db7b``)
   * - 2026-06-25
     - **The carrier grid recognised as a double category, and the
       operator type made two-parameter** (Frame-projection campaign,
       P4.5). The transport carriers are identified as the cells of a
       :math:`(\text{Representation} \times \text{Role})` **double
       category** — horizontal 1-morphisms are the representation-changing
       frame faces :math:`M`/:math:`R` (role-generic), vertical
       1-morphisms are the role-changing cross sections :math:`C`,
       :math:`\Lambda`, :math:`F` (representation-generic), and scattering
       :math:`S = \tfrac{1}{W}(R\circ\Lambda\circ M) =
       \texttt{conjugate}(\texttt{frame}, \Lambda)` is the **2-cell**, with the
       existing 0-ULP windowed-vs-full crosscheck recognised as its
       interchange-law coherence witness (:ref:`carrier-grid-double-category`).
       The operator Protocol is widened to the honest two-parameter
       :class:`~orpheus.numerics.operator.LinearOperator` ``Protocol[Domain,
       Codomain]`` (``apply(x: Domain) -> Codomain``; the PEP-696 default
       ``Codomain = Domain`` keeps ``[V] ≡ [V, V]`` for the endomorphic
       majority; requires-python raised to ``>=3.13``) — **a grid cell IS an
       operator's** ``(Domain, Codomain)`` (:eq:`carrier-grid-operator-typing`).
       The accompanying structural finding — that a fully-typed
       ``Carrier[Representation, Role]`` is impossible (Role-arithmetic and
       Representation-shape each force a class; a parameterized carrier
       breaks the runtime units gate via erasure), so the flat MI leaves
       are the unique normal form — is documented at
       :ref:`carrier-grid-flat-leaf-normal-form`. **Realisation status:**
       the two-parameter operator type and the double-category framing have
       **landed on the branch**, and W-C/W-F have **confined the composite
       operator carrier to the timeless** :class:`~orpheus.transport.full_field.FullField`:
       the ``apply`` dispatch arms register on ``FullField`` (a driver's
       :class:`~orpheus.transport.timed_full_field.TimedFullField` iterate
       reaches them via MRO), and W-F realigned the
       heteromorphic-``apply`` ``@overload`` stubs
       (:ref:`heteromorphic-apply-typing`) for scattering/fission from
       ``TimedFullField`` to ``FullField`` to match that registration
       (typing-only; runtime byte-identical). The ``@overload`` confessions
       themselves are **kept** — they are the honest per-carrier surface, not
       a wart to retire; their deeper *dissolution* into a thin ``match``
       router over single-sourced primitives is parked on #261 (the
       Pattern M-vs-``match`` spelling question, :ref:`heteromorphic-apply-typing`).
       The secondary-carrier ``ScalarFlux`` arm is likewise **kept** as the
       typed entry-point for the #205 cross-method scalar consumers; the bare-
       ``ndarray`` arm is K-eigenvalue-live. The deeper *secondary-carrier-arm*
       collapse couples to the C/F/S core relocation and CP / MoC carrier
       unification (#261).

       ⛔ **Both "kept" verdicts were overturned on 2026-09-04 (CS4c step
       5), and the #261 spelling question was answered by neither
       candidate.** The relocation those verdicts waited on happened, and
       what it revealed is that the operand's kind is *implied by the ends
       the operator was constructed with* — so the router was not written
       thinner, it was deleted, and its decision moved to
       ``__post_init__`` (:ref:`cs4c-ends-select-the-body`). The
       ``ScalarFlux`` arm retired with it (ruling **R-3**): the typed
       scalar entry point #205 asked for already exists as the **energy
       binding** ``S.isotropic_energy``, so the arm was a Pattern-2 twin
       of it at one hop. The ``@overload`` confessions survive, but over
       real methods naming the two *bindings* rather than a carrier zoo
       (:ref:`pattern-m-history`).
     - #65 / #268 / #261
     - merged ``574cff81`` (branch ``refactor/operator-inverse-algebra`` —
       ``[M]`` 2026-08-19 an ancestor of ``main``)
   * - 2026-08-19
     - **Flux lives in the positive cone** :math:`K \subset V` — the
       affine field algebra is overturned. ``flux + flux`` becomes legal,
       a flux difference is the **same** leaf type carrying a signed
       value, cone membership becomes an element predicate and cone
       preservation stays the realization's flag; the ``FluxRole`` mixin
       and the whole ``transport/displacements/`` package retire, and the
       iterate diagnostics move onto
       :class:`~orpheus.numerics.convergence.IterationRecord`. Closes #331
       (operators are linear on :math:`V`). Full treatment, including the
       six-argument adjudication:
       :ref:`cone-overturn-adjudication`.
     - #331
     - merged ``f9d571b5`` (branch ``refactor/cone-field-algebra``)
   * - 2026-06-08
     - **Flux states typed as an affine space; the iterate increment is a
       typed displacement.** ``flux − flux`` minted a ``Displacement``,
       ``flux ⊕ displacement`` was the torsor update, and ``flux + flux``
       was a :class:`TypeError` — the #201 dimensional gate as a *type*
       consequence. The Role axis of the carrier grid.
       ⛔ **OVERTURNED 2026-08-19** — see the row above and
       :ref:`cone-the-overturned-affine-design`.
     - #208 / #201
     - ``main`` (Wave O step O.2)
   * - 2026-06-07
     - **The 2-D Cartesian SI iterate lives in moment space** — the
       within-group source-iteration fixed point consumes :math:`\psi`
       only through its flux moments, so the *persistent* iterate is held
       as the moment tensor
       :class:`~orpheus.transport.fields.harmonic_moment_flux.HarmonicMomentFlux`
       rather than the full per-ordinate
       :class:`~orpheus.transport.fields.angular_flux.AngularFlux`; the
       source stays bit-identical (shared :math:`R\,\Lambda`
       reconstruction), only the SI convergence test moves to the moment
       :math:`L^2` (principled-equivalence). 2-D Cartesian, interior-bulk
       only. See :ref:`sn-angular-windowing`.
     - #205
     - ``main`` (Phase 5a, ``93807aa`` / ``b97d4f9`` / ``13ca001``)
   * - 2026-06-05
     - **The eigenvalue problem is layered into four tiers** (leaves /
       posing / resolvent / algorithm): the generalized eigenproblem
       :math:`A_{\rm loss}\,\psi = \lambda\,M\,\psi` (k-row
       :math:`A_{\rm loss} = L+C-S-B`, :math:`M = F`) has its power-method
       realization as the dominant eigenpair of the resolvent
       :math:`A_{\rm loss}^{-1} M`;
       :func:`~orpheus.numerics.eigenvalue.power_iteration` is the
       canonical Layer-4 algorithm and
       :class:`~orpheus.numerics.iteration.KEigenvalue` delegates its loop
       to it (one loop, Cardinal Rule 2). See :ref:`eigenvalue-posing`.
     - —
     - ``main`` (``650032e`` / ``7603c8e``)
   * - 2026-06-05
     - **The Hilbert adjoint** ``op.H`` **is the metric-correct
       G-adjoint** :math:`A^{\dagger} = G^{-1} A^{\mathsf T} G` over the
       block-diagonal
       :class:`~orpheus.numerics.direct_sum.DirectSumSpace`
       metric (:math:`V_{\rm bulk} \oplus V_{\rm trace}`; singular trace
       block pseudo-inverted) — NOT the Euclidean transpose; applied
       **once at the operator level** and raising
       :class:`~orpheus.numerics.operator.MissingAdjoint` eagerly rather
       than silently going Euclidean. See :ref:`g-adjoint`.
     - —
     - ``main`` (Wave O step O.2b R5, ``5c06196``)
   * - 2026-06-04
     - **2-D Cartesian eigenvalue problems solve via BOTH inner solvers**
       — the source-iteration inner is the geometry-agnostic structural
       twin of the Krylov inner: identical composite RHS, identical loss
       decomposition (the invertible resolvent :math:`L + C` plus the two
       lagged coupling gains — scattering :math:`S`, boundary reflection
       :math:`B` — on the variadic driver), differing **only** in the
       iteration driver. See :ref:`bc-extraction-2d-si-krylov-twin`.
     - #208
     - ``main`` (Wave O 2-D SI Phase A)
   * - 2026-06-04
     - **The interior cell-face angular fluxes are a 1-cochain**
       :math:`C^1_{\rm int}` — with the boundary trace
       (:math:`C^1_\partial`) it biproduct-decomposes the full face
       cochain :math:`C^1 = C^1_{\rm int} \oplus C^1_\partial`; the
       sweep's seed/absorb are the typed trace operators :math:`\iota_*`
       / :math:`\iota^*` (``absorption = identity`` is the biproduct law
       :math:`\iota^* \circ \iota_* = \mathrm{id}`). The ``WavefrontFlux``
       carrier retired at S6.4(f). See :ref:`wavefront-flux-cochain`.
     - #208 / #222
     - ``main`` (Wave O #205 Phase 5)
   * - 2026-06-03
     - **The boundary law** :math:`B` **becomes a first-class sibling
       operator** and every operator's ``.apply`` output is typed as a
       *source/sink* (the bulk → :class:`~orpheus.transport.fields.angular_source_sink.AngularSourceSink`,
       the boundary → :class:`~orpheus.transport.fields.angular_boundary_source_sink.AngularBoundarySourceSink`),
       completing the operator-output role typing
       (:ref:`bc-extraction-operator-output-typing`).
     - #208
     - ``main`` (Wave O steps O.4a.2 / B.5.2)

