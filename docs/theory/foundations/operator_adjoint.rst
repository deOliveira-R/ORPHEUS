.. _operator-adjoint:

============================
The Composite Metric Adjoint
============================

.. contents:: Contents
   :local:
   :depth: 2


.. Machine header — the ``nexus-meta`` schema for this page (PROVISIONAL).
.. This page was extracted verbatim from ``operator_algebra.rst``; the schema
.. is provisional pending a full re-audit of the split corpus (#231).

.. dropdown:: Machine header — ``nexus-meta`` schema (PROVISIONAL)
   :color: muted

   .. code-block:: yaml

      module: transport
      concept: operator_adjoint
      role: "the operator algebra's metric-correct Hilbert adjoint op.H = G⁻¹AᵀG over DirectSumSpace (block-diagonal metric; singular-trace pseudo-inverse)"
      depends_on: [operator_algebra]
      related: [frame]
      status: "extracted from operator_algebra.rst; content verbatim, provisional header"


This page develops the **metric-correct Hilbert adjoint** ``op.H`` of a
composed S\ :sub:`N` transport operator — the **G-adjoint**
:math:`A^{\dagger} = G^{-1} A^{\mathsf T} G`, defined by the reciprocity
identity :math:`\langle A\psi, \varphi\rangle_G = \langle \psi,
A^{\dagger}\varphi\rangle_G` over the block-diagonal
:class:`~orpheus.numerics.direct_sum.DirectSumSpace` metric
(bulk block :math:`V_{\rm cell}\,w_n`; singular trace block
:math:`|\Omega\cdot\hat n_f|\,w_n\,A_f`, inverted by its Moore–Penrose
pseudo-inverse). It is the adjoint face of the operator algebra developed
in :doc:`/theory/foundations/operator_algebra`.

.. important::

   This is the **operator's** composite adjoint — the Hilbert adjoint
   ``op.H`` of a whole loss composite
   :math:`A = L + C - S - N_{2n} - B`, taken
   over the *physical* phase-space inner product. It is **distinct** from
   the **frame's** ``R.H`` / Petrov–Galerkin **test-space** adjoint
   developed in :doc:`/theory/foundations/frame`: the frame adjoint
   turns a reconstruction into an analysis across a *trial/test* pair,
   whereas the G-adjoint here turns an operator over on the *same* inner
   product. Different level, different object.


.. _g-adjoint:

The composite metric-correct G-adjoint — ``op.H`` over ``DirectSumSpace``
=========================================================================

This section completes the boundary-condition extraction narrative
documented at :ref:`bc-extraction` in
:doc:`/theory/foundations/boundary_conditions`.

Wave O step **O.2b R5** (`Issue #208
<https://github.com/deOliveira-R/ORPHEUS/issues/208>`_, commits
``89b2f62`` / ``0efd233`` / ``5c06196``, 2026-06-05) discharges the
second open item of :ref:`bc-extraction-operator-output-o2`: it makes
``op.H`` — the Hilbert adjoint of an SN operator composite — the
**metric-correct G-adjoint**

.. (vv-status rationale) The G-adjoint defining identity. The
   verifiable claim is the reciprocity ⟨Aψ,φ⟩_G = ⟨ψ,A†φ⟩_G plus the
   block-diagonal G-fold op.H = G⁻¹AᵀG, both checked at landing against a
   structurally-independent dense-transpose-plus-explicit-diagonal-G
   oracle (the probe diag_p42_adjoint_oracle.py, not preserved in git;
   the standing gate is tests/gates/sn/operators/test_g_adjoint_reciprocity.py)
   — NOT a code-to-code comparison against another ORPHEUS adjoint path. This
   is the algebra-of-record ground for the equation.
.. vv-status: g-adjoint-definition documented

.. math::
   :label: g-adjoint-definition

   A^{\dagger} \;=\; G^{-1}\,A^{\mathsf T}\,G ,

acting on a composite ``bulk ⊕ boundary`` field (the timeless operator
carrier :class:`~orpheus.transport.full_field.FullField`; a driver's
history-bearing
:class:`~orpheus.transport.timed_full_field.TimedFullField` iterate reaches
``op.H`` via MRO, as in the reciprocity gate). Before
R5, ``op.H`` silently reduced to the plain **Euclidean** transpose
:math:`A^{\mathsf T}` because the SN operators advertised no
metric-bearing ``domain`` / ``codomain``; the wrapper had no metric to
read, so :math:`G` defaulted to the identity. R5 supplies the metric by
giving the FULL streaming leaf a direct-sum function space, and the
already-existing :class:`~orpheus.numerics.operator.AdjointOperator`
wrapper turns that into the correct G-adjoint **with no change to the
wrapper**.

Its arrow-typed form, which generalises to :math:`V \ne W`, is
:eq:`spaces-adjoint-riesz-composition`,
:math:`A^{*} = \sharp_V \circ A^{\mathsf T} \circ \flat_W`; with
:math:`V = W` and :math:`G^{-1}` read as the pseudo-inverse
:math:`G^{+}`, the two labels are one quantity (:ref:`spaces-riesz-legs`,
where the Riesz legs :math:`\flat` and :math:`\sharp` are defined).

.. admonition:: Key Facts (composite G-adjoint)
   :class: tip

   - **The Hilbert adjoint is the G-adjoint** :math:`A^{\dagger} =
     G^{-1} A^{\mathsf T} G`, NOT the Euclidean transpose. The
     reciprocity identity it satisfies is :math:`\langle A\psi,
     \varphi\rangle_G = \langle \psi, A^{\dagger}\varphi\rangle_G`.
   - **G is block-diagonal** on :math:`V = V_{\rm bulk}\oplus
     V_{\rm trace}`: bulk block :math:`G_{\rm bulk} = V_{\rm cell}\,w_n`
     (the full phase-space measure :math:`\mathrm dV\,\mathrm d\Omega`);
     trace block :math:`G_{\rm trace} = |\Omega\cdot\hat n_f|\,w_n\,A_f` (the
     partial-current surface measure). Both carry :math:`w_n`; they
     differ only in the spatial measure (cell volume vs. oriented face).
   - **The carrier is** :class:`~orpheus.numerics.direct_sum.DirectSumSpace`
     — a direct sum that dispatches the metric **per block** to its
     summand spaces (a pure composition, no new metric arithmetic).
   - **The metric-blind adjoint is unrepresentable — the metric lives
     on the shared space, NOT any leaf's domain.** Since P4.5 W-D, ``C``
     / ``S`` / ``F`` carry the SAME composite ``full_field_space`` as
     ``L`` / ``B`` (so the within-group
     :class:`~orpheus.numerics.operator.OperatorSum` guard *validates*
     the loss composition); the metric applies **once at the op level**
     because the :class:`~orpheus.numerics.operator.AdjointOperator`
     wrapper reads it off the *composite* ``domain`` / ``codomain`` of
     the summed operator, never per-leaf. Because every loss leaf now
     carries the composite metric, no composite adjoint is metric-blind,
     and a non-adjointable operand still makes the recursive
     :attr:`~orpheus.numerics.operator.LinearOperator.is_adjointable`
     report ``False``, so ``.H`` **raises**
     :class:`~orpheus.numerics.operator.MissingAdjoint` **eagerly at**
     ``.H`` **construction** — it never silently goes Euclidean.
   - ``.H`` **asks two questions**: a Euclidean transpose is coded
     (``is_adjointable``, which gates ``.dual()``), and both ends give
     Riesz legs (:func:`~orpheus.numerics.operator.posed`: declared
     spaces, primal or dual, or metric-free). ``.H`` exists iff both hold
     (:ref:`operator-adjoint-two-questions`). (The
     **Supersession note below** records the retirement of an earlier
     ``S`` / ``F`` no-``apply_transpose`` mechanism that predated the
     #112 / #118 / #276 adjoint work.)
   - **The trace metric is singular** on tangential :term:`ordinates <ordinate>`
     (:math:`|\Omega\cdot\hat n| = 0`), so :math:`G^{-1}` is the
     **Moore–Penrose pseudo-inverse** (zero on the null space). This is
     **exact** for the adjoint (`[M]` 2026-09-22, #493) because no
     operator carries a tangential slot into a weighted row: the boundary
     law reads the trace only through the inflow / outflow selectors,
     which exclude tangential ordinates, and the streaming operator,
     which does read a grazing ordinate's slot, multiplies it by that
     ordinate's streaming coefficient, which is exactly zero. The
     tangential slots are also zero in every matvec output, but that is
     not the reason: a write into a tangential row carries zero weight
     and cannot break reciprocity
     (:ref:`the kernel condition <spaces-adjoint-kernel-condition>`).
   - **Discriminating gate:** the L11 wrong-metric control (drop
     :math:`|\Omega\cdot\hat n|` from the trace block) breaks
     reciprocity by :math:`6.4\times10^{-2}` (slab) /
     :math:`8.3\times10^{-1}` (sphere) / :math:`1.9\times10^{-3}` (cyl)
     — all :math:`\gg 10^{-3}`, proving the weighting is load-bearing.


The G-adjoint, derived from reciprocity
---------------------------------------

The Hilbert adjoint :math:`A^{\dagger}` of a linear operator on a space
with inner product :math:`\langle\cdot,\cdot\rangle_G` is *defined* by
the reciprocity (turn-over) identity

.. (vv-status rationale) The DEFINING adjoint reciprocity
   ⟨Aψ,φ⟩_G = ⟨ψ,A†φ⟩_G. Pinned by the foundation-tagged
   tests/gates/sn/operators/test_g_adjoint_reciprocity.py, which by design
   carries no verifies() (an algebraic identity over the operator-algebra
   ground truth, anchored to the structurally-independent dense-transpose-
   plus-explicit-diagonal-G oracle), matching the sentineled
   g-adjoint-definition.
.. vv-status: g-adjoint-reciprocity documented

.. math::
   :label: g-adjoint-reciprocity

   \langle A\psi,\,\varphi\rangle_G
   \;=\;
   \langle \psi,\,A^{\dagger}\varphi\rangle_G
   \qquad\forall\,\psi,\varphi \in V .

The diagonal metric is represented by a (block-diagonal) Gram matrix
:math:`G`, so the inner product is :math:`\langle a,b\rangle_G = a^{\mathsf
T} G\, b`. Substituting into :eq:`g-adjoint-reciprocity` and solving for
:math:`A^{\dagger}` recovers :eq:`g-adjoint-definition` in three steps:

.. (vv-status rationale) The three-step algebra deriving
   A† = G⁻¹AᵀG from reciprocity. Derivation step; its terminal result is
   g-adjoint-definition (sentineled), pinned by the foundation-tagged
   reciprocity oracle.
.. vv-status: g-adjoint-derivation documented

.. math::
   :label: g-adjoint-derivation

   \langle A\psi, \varphi\rangle_G
   = (A\psi)^{\mathsf T} G\, \varphi
   = \psi^{\mathsf T}\,(A^{\mathsf T} G)\,\varphi
   \;\overset{!}{=}\;
   \psi^{\mathsf T} G\, (A^{\dagger}\varphi)
   = \langle \psi, A^{\dagger}\varphi\rangle_G ,

so :math:`A^{\mathsf T} G = G\,A^{\dagger}` and therefore
:math:`A^{\dagger} = G^{-1} A^{\mathsf T} G`. When :math:`G = I` (the
Euclidean default) this collapses to the bare transpose
:math:`A^{\dagger} = A^{\mathsf T}` — which is precisely the
**wrong** adjoint for the SN composite, because the bulk and boundary
blocks are integrated against *non-uniform* measures (a cell of twice
the volume contributes twice the inner-product weight; a grazing
ordinate contributes :math:`|\Omega\cdot\hat n|` less surface current).
The whole point of R5 is to supply the correct :math:`G` so the
reciprocity holds under the *physical* measure, not the counting
measure of array indices.

This is the discrete twin of the continuous transport reciprocity
:math:`\int \mathrm dV\!\int \mathrm d\Omega\; \varphi\,(A\psi) = \int
\mathrm dV\!\int \mathrm d\Omega\; \psi\,(A^{\dagger}\varphi)` (Lewis &
Miller 1993, §3.7) — the phase-space integral :math:`\mathrm
dV\,\mathrm d\Omega` is what the bulk metric :math:`V_{\rm cell}\,w_n`
discretizes, and the surface partial-current integral :math:`\int_\Gamma
|\Omega\cdot\hat n|\,\mathrm dA\,\mathrm d\Omega` is what the trace
metric :math:`|\Omega\cdot\hat n_f|\,w_n\,A_f` discretizes (the face-cell area :math:`A_f` is in the form since N10c; :ref:`spaces-trace-area`).


The block-diagonal metric — why each block carries its measure
--------------------------------------------------------------

The composite lives on the **direct sum** :math:`V = V_{\rm bulk}\oplus
V_{\rm trace}`, so its Gram matrix is **block-diagonal** (the bulk and
trace degrees of freedom are distinct coordinates — there is no
cross-term, the two integrals are over different domains):

.. (vv-status rationale) The block-diagonal metric
   G = diag(G_bulk, G_trace), G_bulk = V_cell w_n,
   G_trace = |Ω·n_f| w_n A_f. Definitional structure; the |Ω·n_f| weighting
   is proven load-bearing by the L11 wrong-metric control in the
   foundation-tagged reciprocity suite, and the face-cell area A_f by the
   conservation covector and the reversal identity of N10c (rows C13, C14
   of test_trace_area.py), neither of which solves.
.. vv-status: g-adjoint-block-metric documented

.. math::
   :label: g-adjoint-block-metric

   G \;=\;
   \begin{pmatrix} G_{\rm bulk} & 0 \\ 0 & G_{\rm trace} \end{pmatrix},
   \qquad
   G_{\rm bulk} = V_{\rm cell}\,w_n ,
   \qquad
   G_{\rm trace} = |\Omega\cdot\hat n_f|\,w_n\,A_f .

**The bulk block** :math:`G_{\rm bulk} = V_{\rm cell}\,w_n`. The bulk
inner product is the discretization of the full phase-space integral

.. (vv-status rationale) The bulk inner-product discretization
   ∫dV∫dΩ ab → Σ_i V_i Σ_n w_n a b. Definitional (notation of the
   phase-space measure); pinned by the foundation-tagged
   metric-population cross-check.
.. vv-status: g-adjoint-bulk-inner-product documented

.. math::
   :label: g-adjoint-bulk-inner-product

   \langle a, b\rangle_{G_{\rm bulk}}
   \;=\;
   \int_{\mathcal D}\!\mathrm dV
   \int_{4\pi}\!\mathrm d\Omega \; a\,b
   \;\longrightarrow\;
   \sum_{i\in\text{cells}} V_i
   \sum_{n\in\text{ordinates}} w_n \; a_{n,i}\,b_{n,i} .

The two :term:`quadratures <quadrature>` factor: the **cell volume** :math:`V_i`
discretizes :math:`\mathrm dV` and the **angular quadrature weight**
:math:`w_n` discretizes :math:`\mathrm d\Omega`. The product
:math:`V_i\,w_n` is therefore the diagonal phase-space measure
:math:`\mathrm dV\,\mathrm d\Omega`. In code
(:meth:`SNProblem.full_field_space <orpheus.sn.problem.SNProblem.full_field_space>`)
it is built as

.. code-block:: python

   g_bulk = w_n[:, None, None, None] * V[None, None, :, :]   # (N, 1, nx, ny)

— a ``(N, 1, nx, ny)`` array. The leading axis carries the per-ordinate
:math:`w_n`; the two spatial axes carry the per-cell :math:`V`; the
**energy-group axis is a singleton** because the phase-space measure is
**group-independent** (a group does not change a cell's volume or an
ordinate's solid angle). The singleton broadcasts over the energy axis
of the ``(N, ng, nx, ny)`` bulk tensor at metric-application time, so
the same :math:`(N,1,nx,ny)` weight serves every group with no
duplication. This is exactly the tree's **leading-aligned** metric
convention, and since CS4c step 6 item 6.2a (2026-09-07) it has exactly
one home: :func:`~orpheus.numerics.metric._broadcast_leading`, the pad
that :class:`~orpheus.numerics.metric.DiagonalMetric` applies. (This
sentence named ``FunctionSpace._broadcast_metric`` until then; that
helper delegated to ``_broadcast_leading`` from P7 onward and retired
with the densifier — one home, one door.)

**The trace block** :math:`G_{\rm trace} = |\Omega\cdot\hat n_f|\,w_n\,A_f`.
The boundary inner product is the discretization of the **partial-current
surface** integral

.. (vv-status rationale) The trace partial-current inner-product
   discretization ∫dA∫dΩ |Ω·n_f| ab → Σ_f Σ_{n,c} |Ω·n_f| w_n A_{f,c} a b.
   Definitional; the cosine weighting is the L11 discriminating control
   in the foundation-tagged reciprocity suite.
.. vv-status: g-adjoint-trace-inner-product documented

.. math::
   :label: g-adjoint-trace-inner-product

   \langle a, b\rangle_{G_{\rm trace}}
   \;=\;
   \int_{\Gamma}\!\mathrm dA
   \int_{4\pi}\!\mathrm d\Omega \; |\Omega\cdot\hat n_f| \; a\,b
   \;\longrightarrow\;
   \sum_{f\in\text{faces}}
   \sum_{n,c} |\Omega_n\cdot\hat n_f|\,w_n\,A_{f,c} \; a_{n,f,c}\,b_{n,f,c} .

The boundary degrees of freedom are :term:`angular fluxes <angular flux>` *on a surface*, and
the physically meaningful surface functional is the **partial current**
:math:`J^{\pm} = \int_{\Omega\cdot\hat n \gtrless 0} |\Omega\cdot\hat
n|\,\psi\,\mathrm d\Omega`, so the surface measure carries the
**cosine factor** :math:`|\Omega\cdot\hat n_f|`. This is the same
:math:`|\Omega\cdot\hat n|`-weighted inner product under which the
reflective / white boundary operators are self-adjoint (see
:ref:`bc-extraction` and :ref:`bc-trace-direct-sum`: the face form of the trace summand),
already populated in sub-step 4.1 (commit ``89b2f62``). R5 reuses it
verbatim as the trace block — it does **not** re-derive it.

**Both blocks carry** :math:`w_n` **— they differ only in the spatial
measure.** This is the structural symmetry that makes the direct-sum
metric a clean composition rather than two unrelated weightings: angular
integration is identical on both blocks (the same quadrature
discretizes :math:`\mathrm d\Omega` everywhere), and the spatial measure
specializes — a 3-D **volume** :math:`V_{\rm cell}` for bulk degrees of
freedom that live *in* a cell, a 2-D **oriented surface**
:math:`|\Omega\cdot\hat n_f|\,\mathrm dA` for trace degrees of freedom
that live *on* a face.


The carrier — :class:`DirectSumSpace`, a per-block metric dispatcher
--------------------------------------------------------------------

The metric :eq:`g-adjoint-block-metric` is carried by a new function
space :class:`~orpheus.numerics.direct_sum.DirectSumSpace`
(``orpheus/numerics/direct_sum.py``). It holds the two
spaces — a bulk :class:`~orpheus.numerics.space.TensorSpace` whose
factors' forms give :math:`G_{\rm bulk}`, and the angular trace, itself a direct sum over faces of tensor
spaces (:ref:`bc-trace-direct-sum`), whose metric is :math:`G_{\rm trace}` — and **overrides**
the three metric primitives to dispatch **per block**:

.. code-block:: python

   def apply_metric(self, x):            # G ⊙ x
       return self._act(self._cut(x, "apply_metric"), "apply_metric", lambda s, v: s.apply_metric(v))

The same leg serves both charts, from one cut of the argument (``_cut``, the door of the verb: it reads the argument's kind and admits the argument once, and the body never asks the space again): the flat coordinates are cut by the layout, the typed element by its own blocks, and the
summands' answers are rebuilt as the argument's own kind (``_act``). On the typed chart
each override splits the composite field into its blocks (``blocks``, in label order),
routes each to its summand's metric method, and rebuilds the composite
(``with_blocks``). This is a **pure Pattern-2 composition**: the
direct-sum space owns only the *structure* (how to split and recombine);
it introduces **no new metric arithmetic** — the per-axis broadcast and
the pseudo-inverse already live in
:class:`~orpheus.numerics.space.FunctionSpace`. The inner product is
correspondingly the **sum of block inner products**
:math:`\langle a, b\rangle_G = \langle a_{\rm bulk}, b_{\rm
bulk}\rangle_{G_{\rm bulk}} + \langle a_{\rm trace}, b_{\rm
trace}\rangle_{G_{\rm trace}}` — the defining property of a direct-sum
Hilbert space.

The space is **duck-typed** on the typed element's three accesses, ``blocks``, ``summand_labels`` and
``with_blocks`` (a leaf block is rebuilt by ``with_values``, a
:func:`dataclasses.replace`), so that the
``numerics`` layer never imports the ``transport`` layer — an
architectural firewall that keeps the operator-algebra primitives
domain-agnostic. The identity is the members' keys,
``("dsum", (("bulk", bulk key), ("trace", trace key)))`` (:ref:`spaces-identity-key`;
since S7, 2026-10-22), with ``shape = (n_bulk + n_trace,)``, so two
composites are equal iff their blocks are, metrics included. Until S7 the
identity was the inherited ``(name, shape)`` tuple, made content-bearing
by :meth:`DirectSumSpace.of_pairs
<orpheus.numerics.direct_sum.DirectSumSpace.of_pairs>`
deriving ``name = "full_field#<digest>"`` from each member's
``(name, shape)`` pair. ⛔ This sentence read *"``name = "full_field"``
… so two composites over meshes of the same total dimension compare
equal"* until 2026-09-07: that bare name is what made any two composites
of equal flat dimension identical — the R2 block-blindness the landed
**CS4b S3** re-key retired. Two composites compare equal iff their
MEMBERS do, and the
:class:`~orpheus.numerics.operator.OperatorSum` composition guard
accepts the full within-group loss ``L + C - S - N_2n - B`` (every
operand — :math:`L`, :math:`C`, :math:`S`, :math:`N_{2n}` and :math:`B`
— reports the same
composite domain; P4.5 W-D gave the previously ``None``-spaced
:math:`C`/:math:`S`/:math:`F` real spaces and de-SN-ified the name from
``"sn_full_field"``).
The Problem exposes it as the cached property
:meth:`SNProblem.full_field_space <orpheus.sn.problem.SNProblem.full_field_space>`.

**The wrapper is unchanged.** The whole apparatus plugs into the
**pre-existing** :class:`~orpheus.numerics.operator.AdjointOperator`,
which realizes ``A.H`` as

.. (vv-status rationale) The AdjointOperator realization
   (A†φ) = G_V⁺ ⊙ Aᵀ(G_W ⊙ φ). Structural identity of the wrapper code;
   pinned end-to-end by the foundation-tagged reciprocity oracle
   (op.H vs the explicit block-diagonal G-fold).
.. vv-status: g-adjoint-wrapper-action documented

.. math::
   :label: g-adjoint-wrapper-action

   (A^{\dagger}\varphi)
   \;=\;
   \underbrace{G_V^{+}}_{\substack{\text{domain}\\\text{inverse-metric}}}
   \;\odot\;
   A^{\mathsf T}\!\Bigl(
   \underbrace{G_W}_{\substack{\text{codomain}\\\text{metric}}}\!\odot\,\varphi
   \Bigr) ,

calling ``codomain.apply_metric`` *before* the transpose and
``domain.apply_inverse_metric`` *after* (operator.py, ``AdjointOperator.apply``).
The wrapper is metric-*representation*-agnostic: the SAME code path
serves the flat-ndarray spherical-harmonic :math:`(L+1, 2L+1)`
leading-axis metric AND the composite ``bulk ⊕ trace`` metric on a
structured field. R5 added a function space, not a line of adjoint
logic — the cleanest possible realization of the
:ref:`metric-lives-at-the-leaf <eigenvalue-posing>` principle.


The G-adjoint applies the metric once at the op level — the adjoint-axis predicate
----------------------------------------------------------------------------------

The subtle architectural point of R5 is **where** the metric lives in
the adjoint, and it survives the P4.5 W-D change to the bulk leaves'
domains. Since W-D, all six operators — :math:`L`
(:class:`~orpheus.sn.operators.streaming.StreamingOperator`), the collision
multiplier :math:`C = M[\sigma_t]`
(:class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`),
:class:`~orpheus.transport.operators.scattering.ScatteringOperator` (``S``),
:class:`~orpheus.transport.operators.n2n.N2NOperator` (:math:`N_{2n}`,
which joined at CS4c step 3 — see the note below),
:class:`~orpheus.transport.operators.fission.FissionOperator` (``F``), and
:math:`B` (:class:`~orpheus.sn.operators.boundary.SNBoundaryOperator`) —
carry the **same** composite ``full_field_space`` (threaded through
``from_solver_data`` / ``problem.full_field_space``), so the
within-group :class:`~orpheus.numerics.operator.OperatorSum` guard
*validates* the loss composition (``domain = None`` survives only on
the bare / test constructor).

.. note::

   **Precision on the** :math:`F` **row since CS4c step 4
   (2026-08-30).**  The sentence above is about the operators the
   *composite* posings compose, and it remains exactly true of them:
   :class:`~orpheus.transport.operators.fission.FissionOperator` carries
   ``problem.full_field_space`` on both ends, so the daggered pencil's
   ends validate natively — and :math:`N_{2n}`
   (:class:`~orpheus.transport.operators.n2n.N2NOperator`) joined the
   list at step 3 on the same space.  What changed is that the
   **k-outer** does not apply that operator: it feeds bare
   :math:`(n_g, *\text{spatial})` scalar arrays, so it consumes the
   fission **energy** binding
   :class:`~orpheus.transport.operators.isotropic_transfer.IsotropicFission`
   on the Problem's *scalar bulk* space instead.  That is the binding-arity
   table made honest rather than a weakening: an operator's ends now
   name the space its consumer actually feeds it, and reading "every
   fission operator in the tree carries ``full_field_space``" off this
   paragraph would be wrong for that one.  See
   :ref:`sn-fission-binding-adjoint`.

   ⭐ **Where it is MINTED moved again at the consumers campaign's step
   2 (2026-09-13), and the two halves above are now one object.**  The
   composite is minted ONCE per Problem, on the hub
   (:attr:`SNProblem.fission <orpheus.sn.problem.SNProblem.fission>`),
   and the eigen-:math:`M` posing *reads* it rather than building its
   own; the energy binding the k-outer consumes is that composite's own
   derived ``isotropic_energy`` face, not a separate mint.  So the two
   spaces in this note are still two spaces — that part is the arity
   table and it stands — but they are now two **faces of one operator**
   rather than two operators, which is what makes
   :math:`F_{\rm adjoint} = F^{\dagger}` statable at all
   (:ref:`sn-one-fission-per-problem`).

The architecturally interesting fact is
that this domain plumbing does **not** change where the metric is
applied in the adjoint, and that the metric-blind adjoint is made
**unrepresentable by the recursive** ``is_adjointable`` **predicate, not
by any leaf's domain**. Two mechanisms.

**(1) The metric applies ONCE at the op level — never per leaf.** The
:class:`~orpheus.numerics.operator.AdjointOperator` wrapper realizes
``op.H`` as :math:`G_V^{+}\odot(\cdot)^{\mathsf T}\!\bigl(G_W\odot(\cdot)\bigr)`,
reading :math:`G` off the **wrapped operator's** ``domain`` /
``codomain``. When the wrapped operator is the *sum* :math:`(L+C-B)`,
that is the sum's composite ``full_field_space`` (the
:class:`~orpheus.numerics.operator.OperatorSum` ``domain`` is the space its
terms agree on, checked at construction).
:eq:`composite-adjoint-at-the-ends` is the general statement. The adjoint therefore applies the metric
**once on the composite**:

.. (vv-status rationale) The sum-conjugation distribution
   (L+C−B)† = G⁻¹(L+C−B)ᵀG = Σ G⁻¹(·)ᵀG. Structural identity (the metric
   is applied once at the op level, never per leaf); pinned by the
   foundation-tagged reciprocity suite on the (L+C−B) composite.
.. vv-status: g-adjoint-sum-conjugation documented

.. math::
   :label: g-adjoint-sum-conjugation

   (L + C - B)^{\dagger}
   \;=\;
   G^{-1}\,(L + C - B)^{\mathsf T}\,G
   \;=\;
   G^{-1} L^{\mathsf T} G
   + G^{-1} C^{\mathsf T} G
   - G^{-1} B^{\mathsf T} G ,

distributing the **same** :math:`G^{-1}(\cdot)^{\mathsf T} G`
conjugation across every leaf in the sum. Although each leaf now
*advertises* the composite domain, the
:class:`~orpheus.numerics.operator.AdjointOperator` applies :math:`G`
at the **sum** level, never re-applying it per summand — the metric
weighting belongs to the *space*, applied once where the composite
enters and leaves, so a leaf carrying the composite domain is **not** a
double-application risk (the leaves' own ``apply_transpose``, where
defined, is the metric-blind Euclidean transpose; the metric is layered
on once by the sum's adjoint wrapper). The bulk leaves are pure
:math:`(N,ng,nx,ny)\to(N,ng,nx,ny)` endomorphisms whose transpose is
well-defined Euclidean-wise.

**(2) Every loss leaf carries the metric, so no composite adjoint is
metric-blind.** The concern the original design guarded against was an
adjoint taken over a sum that does **not** contain ``L`` and therefore,
under the *pre*-W-D design, carried no metric :math:`G`. That concern is
now **moot**: since P4.5 W-D every loss leaf — ``L``, ``C``, ``S``,
``F``, ``B`` — carries the SAME composite ``full_field_space``, whose
metric the :class:`~orpheus.numerics.operator.AdjointOperator` reads off
the composite domain. Every composite adjoint that constructs is
therefore metric-correct, whichever leaves it contains. The **surviving**
guard is general and lives on the adjoint axis: any operator with a
non-adjointable operand reports
:attr:`~orpheus.numerics.operator.LinearOperator.is_adjointable`
``= False``, and its :attr:`~orpheus.numerics.operator.LinearOperator.H`
raises :class:`~orpheus.numerics.operator.MissingAdjoint` **eagerly at
construction** — never silently Euclidean. An operator whose ends give
no Riesz legs (an unbound end) is refused at the
same door by the second question,
:func:`~orpheus.numerics.operator.posed`
(:ref:`operator-adjoint-two-questions`). This is
**illegal-states-unrepresentable** (Cardinal Rule 2) realized through the
recursive predicate, orthogonal to the W-D domain plumbing (which serves
the *forward* composition guard).

.. note:: **Supersession — the S/F adjointability update.** An earlier
   version of this section made the full prompt-loss adjoint
   :math:`(L + C - S - N_{2n} - F - B)^{\dagger}` *intentionally
   unreachable* by
   having ``S`` and ``F`` carry **no** ``apply_transpose`` — a
   non-adjointable operand blocked the composite. **That mechanism is
   retired.** The #112 fission dyad-swap :math:`F^{\mathsf T}` and the
   #118 / #276 scattering Euclidean transpose :math:`S^{\mathsf T}`
   (via
   :attr:`~orpheus.transport.operators.transfer.TransferOperator.full_transfer_kernel`,
   named ``ScatteringOperator.full_scatter_kernel`` until #426 step 2)
   gave both leaves a working ``apply_transpose``, so
   :class:`~orpheus.transport.operators.scattering.ScatteringOperator`
   and :class:`~orpheus.transport.operators.fission.FissionOperator` now
   report ``is_adjointable = True`` (``is_invertible`` still ``False`` —
   a source operator is not invertible). The metric-blindness concern is
   moot regardless, for two reasons: **(a)** every leaf carries the
   composite ``full_field_space`` metric (above); and **(b)** the
   within-group loss is never fused into a single
   :math:`(L + C - S - N_{2n} - F - B)` operator —
   :func:`~orpheus.sn.coupled_system.build_within_group_system` returns the
   :class:`~orpheus.sn.coupled_system.WithinGroupSystem` record, from whose
   leaves the Jacobi
   :class:`~orpheus.sn.splitting.Splitting` labels
   :math:`M = (L+C)` and :math:`N = (S, N_{2n}, B_a)`
   (:ref:`sn-splitting-is-a-strategy-value`), keeping ``S`` /
   :math:`N_{2n}` / ``B`` as **lagged gains** and
   ``F`` handled at the eigenvalue / DSA **outer** layer (where the
   adjoint posing row daggers :math:`M = F` as :math:`M^{\dagger}`; see
   :ref:`eigenvalue-posing`), not via a within-group composite adjoint.


.. _operator-adjoint-composites:

The adjoint of a composite is taken once, at its ends
-----------------------------------------------------

A sum is a formal linear combination and a product a flattened word
(:ref:`composition-algebra`). Their **dual arrows** distribute over the
terms and the factors exactly, with no metric anywhere
(:eq:`combination-dual-distributes`, :eq:`word-reversal-laws`). Their
**Hilbert adjoints** do not distribute; each is the base's
``♯ ∘ dual ∘ ♭``, taken once, at the composite's own ends:

.. math::
   :label: composite-adjoint-at-the-ends

   \Bigl(\sum_i c_i w_i\Bigr)^{*}
   \;=\; \sharp_V \circ \Bigl(\sum_i c_i\, w_i^{\mathsf T}\Bigr) \circ \flat_W ,
   \qquad
   (A_1 \cdots A_n)^{*}
   \;=\; \sharp_V \circ A_n^{\mathsf T} \cdots A_1^{\mathsf T} \circ \flat_W ,

for a combination or a word :math:`V \to W` (ruling 53 of
``.claude/plans/numerics_untangling.md``, in its precise form). The
metric enters twice, at the two ends, and never at a term or a middle
space. This is the :eq:`g-adjoint-sum-conjugation` statement made general:
the conjugation by :math:`G^{-1}(\cdot)^{\mathsf T}G` is applied to the
whole composite. ``(A + B).H`` and ``(A @ B).H`` are therefore one
:class:`~orpheus.numerics.operator.AdjointOperator` over the composite, and
its involution is an object identity where the inner descends
(:ref:`operator-adjoint-descent`): ``S.H.H is S`` holds on a
combination as on a leaf (`[M]` 2026-10-20, the archivist's probe on the
worktree). Two adjoints built separately compare equal, ``A.H == A.H``,
because a formal arrow is keyed by its kind, the identification it is
relative to and its inner (:ref:`composition-algebra`).

**The adjoint is relative to an identification** (W2a, unit A3). The
bare :math:`\sharp \circ \mathsf T \circ \flat` above is the case of the whole
identification, ``WHOLE``, whose partner of a space is its dual. In general an
:class:`~orpheus.numerics.identification.Identification` :math:`d` names, for
every space, the partner :math:`d(V)` and the form action ``lower`` from the
space to its partner; its value at one space is a
:class:`~orpheus.numerics.identification.RieszPair`. The adjoint relative to
:math:`d` of an operator :math:`A : V \to W` is

.. math::

   A^{d} \;=\; \operatorname{lower}_{d.\mathrm{at}(V^{*})} \circ A^{\mathsf T} \circ
   \operatorname{lower}_{d.\mathrm{at}(d(W^{*}))} \;:\; d(W^{*}) \to d(V^{*}),

two Riesz pairs of :math:`d`, one at each end, where :math:`d(X)` is the
partner of :math:`X`: the action back into :math:`W^{*}` is ``lower`` of the pair at
that space's partner, not a second action. For ``WHOLE`` this is
:math:`G_V^{+} A^{\mathsf T} G_W`, bit for bit the formula of
:eq:`composite-adjoint-at-the-ends`. ``DualPairing(left, on).adjoint(A)`` is
``A.adjoint(LabelIdentification(on))``: the transport pairing's adjoint is the
same class under another key.

**An operator across the pairing has an adjoint like any other.** When the
codomain of ``A`` is the partner of its domain (:math:`A : V \to V^{*}`, a
form), the formula reads each end's own Riesz pair and returns
:math:`A^{d} : d(W^{*}) \to d(V^{*}) = V^{*} \to V`, which satisfies the
defining identity :math:`\langle A\psi,\varphi\rangle_W =
\langle\psi,A^{d}\varphi\rangle_V` with each end's own pairing. It is a
different map from the dual arrow :math:`A^{\mathsf T} : W^{*} \to V^{*}`, which
is what a reader of :math:`A` as a bilinear form wants; the two are told apart
by their ends, so composition and sum refuse the wrong one. A consumer of a
specific space checks it: each adjoint entry poses its flux on the Problem's
state space, and the outcome and the Solution refuse a state of another space.
On both arms the adjoint takes a typed member of its own domain and refuses
one of the dual's, so a typed member tells them apart at the operator's own
door (a zero and an identity take anything, and refuse neither). A bare array does not, and a composite member is admitted by its block
labels and not by its space (#664, #666); neither does the state-on-domain
law read the strategy's own pair, which is W4's. The product law
:math:`(AB)^{d}=B^{d}A^{d}` holds on a regular metric; on a singular one it
needs :math:`A` to descend through the middle kernel, a separate question.

.. implements:: composite-adjoint-at-the-ends
   :by: orpheus.numerics.operator.AdjointOperator

   **Implemented by** the class, relative to an identification ``d``
   (default ``WHOLE``): its three legs, built at construction, are
   ``RieszLeg(d.at(d.adjoint_end(inner.codomain)))``, the dual arrow of the
   whole inner, and ``RieszLeg(d.at(inner.domain.dual()))``; the dual
   arrow's action is the inner's ``apply_transpose``, which on a combination is
   the left fold of the terms' transposes and on a word the reversed chain of
   the factors'. The refusal is one predicate, ``adjoint_refusal``, read by
   exactly three functions: ``posed``, the one public door
   ``LinearOperator.adjoint(d)`` and the constructor.

**The door and the value rules.** ``LinearOperator.adjoint(d)`` is the only
public door: it reads the predicate, raises what it names, and then calls the
class's value rule ``_adjoint(d)``. The classes override ``_adjoint``; the only
other ``adjoint`` definitions are typed faces that are exactly the door's call,
so an override cannot bypass a refusal: ``AdjointOperator`` (the involution when
``d`` is its own identification, else the generic wrapper), ``OperatorSum`` (the
distribution of the D10 rule, when every term is a canonical map),
``CanonicalMap`` and ``ZeroMorphism`` (a canonical map commutes with every
metric, so the adjoint is the same map at the ends the identification names), the
two axis marginals (their shortcut, for the whole identification only), and
``RieszLeg``: relative to its own identification ``d``, the adjoint of the leg of
``d`` at ``V`` is the leg of the dual pair, ``d`` at ``V*`` (the one leg class in both
directions, with no test on the ends).
A leg is its pair, so legs are keyed and ``leg.adjoint(d).adjoint(d)`` equals
``leg``. ``A.H`` is ``A.adjoint(WHOLE)``,
``DualPairing(left, on).adjoint(A)`` is ``A.adjoint(LabelIdentification(on))``
(with an empty ``on`` the legs are the identity and, on an operator with both
ends declared, it is the dual arrow by value), and ``AdjointOperator(A, d)`` is built through the same predicate, so the three doors
agree on every operator: on the A0 population of 520 structural instances
the doors build on 480, read ``Unbound`` on 30 and ``MissingAdjoint`` on 10,
with 0 of 520 disagreements (`[M]`, ``test_g3a_the_three_doors_agree_over_the_population``).

**What the predicate reads, in order.** (1) The operator has no adjoint kind: a
``MissingAdjoint``. (2) An end is unbound: ``Unbound``. (3) The
identification does not meet an end of the operator ITSELF, an
unknown label or a formless slot: ``UnmetIdentification`` (a
``NotIdentifiable`` and a ``MissingAdjoint``), read through
``Identification.meets``, which is the space's own parse of the labels as a
value; the value ``lower . A^T . lower`` reads only the operator's own ends, so
a middle space of a word without the label is legal. (4) The operator does not
descend to the quotient by its domain's form kernel: ``NotDescending``, on a
``LEAKS`` verdict alone (:ref:`operator-adjoint-descent`). An operator whose
codomain is the partner of its domain is not refused.
A Riesz pair's construction (``Identification.at(V)``, or ``RieszPair(V, d)``) refuses
such a space with ``NotIdentifiable``, so the predicate never meets a ``KeyError``
or a ``ValueError``.

Where the refusals sit with respect to ``python -O`` (SQ64.4): the refusals
of an identification at a space (``meets``, ``at``, the predicate's arms) are
semantics and not a check on a caller, so none is under ``if __debug__:``: they
decide which adjoints exist, and ``meets`` answers the same in both interpreters.
The parse of a label set by a space (``factor_labels_in``, ``formed_labels_in``)
stays unconditional for the same reason. The end of an adjoint is named once,
``Identification.adjoint_end(E) = d.at(E.dual()).partner``, by
``AdjointOperator.domain`` and ``codomain``, by the canonical map's and the
zero's adjoint and by the placing of an adjoint's inner. One parse,
:func:`~orpheus.numerics.space.label_set`, reads a label set at every entry
(``LabelIdentification``, ``factor_labels_in``, ``riesz(on=)``,
``DualPairing``): a bare string is one label, never its characters. The empty
set is the neutral identification: it lowers and raises nothing, so the adjoint
of an operator with both ends declared, relative to it, is the dual arrow by
value, and ``DualPairing`` with no labels reads it. An identification is read
at the ends, so an operator with an undeclared end is refused ``Unbound``
relative to every identification, the empty one included; its dual arrow is
``A.dual()``.

**Why not distribute the adjoint.** The two literal distributions,

.. math::

   \Bigl(\sum_i c_i w_i\Bigr)^{*} \;\overset{?}{=}\; \sum_i c_i\, w_i^{*},
   \qquad
   (A B)^{*} \;\overset{?}{=}\; B^{*} A^{*},

are theorems only when every term, and every middle space of a word, is
bound to a **non-degenerate** metric. Two cases in the tree break that,
and in each the distributed form is wrong while the once-at-the-ends form
is exact:

#. **A term with no spaces on a dense metric.** A
   :class:`~orpheus.numerics.operator.PointwiseOperator` declares no
   spaces. A field multiplier
   (:class:`~orpheus.numerics.elementary_operators.DiagonalOperator`)
   commutes with a diagonal metric and not with a dense one, so reading
   its adjoint as itself is correct only on a diagonal metric; a spaceless
   field multiplier therefore has no ``.H`` of its own (it refuses as
   unbound, :ref:`operator-adjoint-two-questions`). On the exact-binary
   dense metric of ``test_dense_metric.py``, with :math:`A` bound and
   :math:`D` the pointwise ``DiagonalOperator([1, 2, 3])``, the reciprocity
   :math:`\langle (D + A)x, y\rangle = \langle x, (D+A)^{*} y\rangle`
   holds to 2.1e-16 relative on the once-at-the-ends route and misses by
   **1.26e-3** under :math:`D + A^{*}`, the distribution with
   :math:`D^{*}` read as :math:`D`.
#. **A word through a singular middle metric.** :math:`B^{*} A^{*}`
   inserts :math:`\flat_U \sharp_U = G_U G_U^{+}` at the middle space
   :math:`U`, which is a projector, not the identity, when :math:`G_U` is
   singular (the S\ :sub:`N` partial-current trace's tangential slots,
   the section on the singular trace metric, below). With middle
   weights :math:`[1, 0, 2]` the whole-word route is exact (relative
   error 0.0) and the distributed route misses by **6.4e-2**.

`[M]` 2026-10-20, re-run by the archivist on the landed worktree code
from outside the repository, the test-architect's two probes
``scratch/numerics_untangling/packages/S2_gates/probes/p1_pointwise_dense.py``
(the first case: 2.10e-16 against 1.2615e-3) and
``p2_word_adjoint_singular_middle.py`` beside it (the second: 0.0 against
6.36e-2). Even on a non-singular middle the
word's distributed form moves bits: the carrying sphere's
``pencil.H.at(2.5)`` moved 1.8e-19 relative under it, because the sphere's
fission operator is the word ``CoupledOperator @ SystemRestrictionOperator``
(the S2 spec's finding 2).

A third witness, taken at the ends and not distributed through a leaking
middle (A3's gate G3c): with the singular metric :math:`[1, 1, 0]` and a
middle map :math:`C` whose third row carries the leak
:math:`(0.5, 0.3, 0)`, :math:`(A C)^{*}` at the ends is
:math:`G^{+}(AC)^{\mathsf T}G` and the distributed
:math:`(G^{+}C^{\mathsf T}G)(G^{+}A^{\mathsf T}G)` differs from it by **0.35**
(`[M]` 2026-12, ``test_one_adjoint.py``, G3c).

The second case is a law modulo the kernel: :math:`\flat_U \sharp_U` is
the live projector of :math:`U` (:ref:`spaces-quotient`), so
:math:`B^{*}A^{*}` and :math:`(AB)^{*}` agree on the quotient whenever
:math:`A` maps :math:`\ker G_U` into the kernel of its codomain, which
every production S\ :sub:`N` operator does (ruling 80, 87 of 87 rows).
The first case is not a law at all for a field multiplier on a dense
metric: :math:`D^{*} = G^{+} D G \ne D` there
(`#625 <https://github.com/deOliveira-R/ORPHEUS/issues/625>`_). The code
keeps the composite's adjoint at its ends either way, so neither case
reaches a value.

The gates, in ``tests/gates/numerics/test_linear_combination.py``: c21
(the sum's dual distributes; ``S.H`` is bit for bit
:math:`\sharp(2A^{\mathsf T}\flat y + (-0.5)B^{\mathsf T}\flat y)`; the
theorem :math:`S^{*} \approx 2A^{*} - 0.5B^{*}` in value on non-degenerate
spaces), c22 (the word's), c24 (reciprocity of a sum on two weighted
spaces), c25 (the first case above), c36 (the second) and c26 (the
involution); and c37, an S\ :sub:`N` row and so in
``tests/gates/sn/operators/test_linear_combination_sn.py``
(the carrying sphere's ``pencil.H.at(2.5)`` is bit for bit the
once-at-the-ends route over 16 seeds; one seed was not enough, because the
moved bits depend on the draw).

.. dropdown:: First got wrong — the adjoint distributed by the design (2026-10-20)
   :color: muted

   The S2 design (D5) wrote ``(Σ cᵢwᵢ).H = Σ cᵢwᵢ.H`` and
   ``(A₁…Aₙ).H = Aₙ.H … A₁.H``, and expected ``A.H.H`` on a sum to become a
   new object equal to ``A``. The test-architect's two probes above
   refuted both distributions before any code was written, and the
   orchestrator's reading of ruling 53 became the precise form: the DUAL
   distributes, the ADJOINT is taken once at the ends. Under that form
   today's whole-composite adjoint was already exact, so its bits did not
   move, and ``A.H.H is A`` survived on sums.


.. _operator-adjoint-descent:

Descent: when the adjoint exists on a singular form
---------------------------------------------------

On a space whose form has a kernel (the tangential slots of the
S\ :sub:`N` trace) the Riesz formula :math:`\sharp_V A^{\mathsf T}\flat_W`
returns an operator for every :math:`A`, and it is the adjoint only for
some. With :math:`P_V, P_W` the projectors off the two form kernels, the
condition is that :math:`A` *descends* to the quotient:

.. math::
   :label: adjoint-descent-condition

   P_W\,A\,(I - P_V) \;=\; 0 .

.. (vv-status rationale) The condition is the definition the door decides,
   not a numerical claim; its gates are foundation tests, which carry no
   ``verifies`` marker.
.. vv-status: adjoint-descent-condition documented

.. implements:: adjoint-descent-condition
   :by: orpheus.numerics.operator.descent_verdict

Where it fails no operator satisfies the adjoint identity: at a kernel
direction :math:`x = r` the pairing :math:`\langle r, A^{d}y\rangle_V` is
zero for every candidate and :math:`\langle A r, y\rangle_W` is not
(:ref:`the kernel condition <spaces-adjoint-kernel-condition>`). The adjoint
of :math:`A P_V` exists and is not returned in its place, because its value
depends on the chart.

The kernel is that of the identification the adjoint is taken under:
``Identification.kernel_basis(V)`` is ``V.kernel_basis()`` for ``WHOLE`` and
``V.kernel_basis_on`` of the labels of ``on`` that ``V`` holds for a label arm. At a space that holds only some of
the labels, such as one summand of a direct sum, the identification is the identification on the labels held there;
its kernel is empty only where the space holds none of them. ``meets`` answers the other question, whether the whole
identification applies at a space, and is what the door refuses on. Reading the whole-or-nothing kernel at a summand
proved a descent on coupled grids that leak (ERR-134).

**The verdict.** :func:`~orpheus.numerics.operator.descent_verdict` returns
``DESCENDS``, ``LEAKS`` or ``UNDECIDED``, from the first of five steps that
answers:

#. the adjoint is metric-free (a canonical map, identity and zero among
   them, and any composite of such operators), so it descends whatever the
   forms: no law restates it;
#. the domain's form has no kernel;
#. the operator's own law,
   :meth:`~orpheus.numerics.operator.LinearOperator.descends_by_law`;
#. an operator holding a promise to a tolerance
   (``promises_to_tolerance``) and no law is ``UNDECIDED``, since an exact
   test would read the tolerance as a leak;
#. the exact test on the operator as a whole: each kernel column is applied,
   the image is projected by :math:`P_W`, and every codomain summand of it
   is compared with
   :math:`64\,\varepsilon\,\max(\kappa(V_j), \kappa(W_i))\,g_i(A)`,
   where :math:`\kappa` is the condition of a dense form on its live block
   and :math:`g_i(A)` the gain of :math:`A` into summand :math:`i`.

The verdict is held per operator object and per identification.

**A law composes over laws only.** A law reads of a part nothing but a proof
(steps 1 to 3): a verdict the exact test decided is a measurement with a
floor, and it is never an input to a proof.

.. list-table:: The laws
   :header-rows: 1
   :widths: 40 60

   * - Operator
     - ``DESCENDS`` by law where
   * - Riesz legs
     - always
   * - the adjoint relative to ``d``
     - the verdict is asked relative to the same ``d``
   * - sum, word, fused atom
     - every part is proven
   * - coupled grid
     - every block is proven at the grid's summands; a block proven to leak
       makes the grid ``LEAKS``
   * - system restriction :math:`r_i`
     - always: the codomain keeps the labels of summand :math:`i`, so
       :math:`r_i` sends that summand's kernel into the codomain's kernel
       and every other summand to zero
   * - inverse operator, and the coupled substitution
     - what the forward states of its inverse (the table below)
   * - streaming operator and its sweep
     - no kernel ordinate of a face carries a nonzero streaming coefficient
   * - scattering, :math:`(n,2n)`, fission, composite multiplier, radial
       emission
     - the bulk form has no kernel
   * - boundary operator
     - no kernel ordinate of a face is one it reads
   * - gather (:class:`~orpheus.numerics.elementary_operators.TraceRestrictionOperator`),
       permutation
       (:class:`~orpheus.numerics.elementary_operators.PermutationOperator`)
       and their scatters
     - below

**The inverse.** The statement of an inverse belongs to the operator whose
inverse it is:
:meth:`~orpheus.numerics.operator.LinearOperator.inverse_descends_by_law`.
No law builds an inverse or applies an operator to answer it. Its readers go
through :func:`~orpheus.numerics.operator.inverse_descent_proof`, which
answers ``DESCENDS`` first where the forward is metric-free or the
codomain's form has no kernel. The member does not say that an inverse
exists (``is_invertible`` does); it speaks only where one does.

.. list-table:: What an operator states of its inverse
   :header-rows: 1
   :widths: 40 60

   * - Operator :math:`A : V \to W`
     - statement
   * - any operator proven injective, the base statement (kernel dimensions
       :math:`k_V, k_W`)
     - equal dimensions: the proof of :math:`A`. :math:`k_W > k_V` reads
       ``LEAKS`` with no solve. Otherwise none
   * - adjoint relative to ``d``
     - ``DESCENDS`` when asked relative to ``d``
   * - word
     - ``DESCENDS`` where every factor's inverse is proven
   * - one-term combination :math:`cA`, :math:`c \neq 0`
     - the statement of :math:`A`
   * - inverse :math:`A^{-1}`
     - the proof of :math:`A`
   * - permutation
     - the gather law of :math:`\pi^{-1}`
   * - coupled grid with a substitution route
     - its diagonal blocks' inverses and its coupling blocks, all proven
   * - streaming-collision operator, scheduled invertible
     - the law of what its sweep reads

**The gather.** A gather :math:`R` takes the slots :math:`I` of one axis, so
:math:`(Rx)_s = x_{\sigma(s)}` with :math:`\sigma` injective; a permutation is
the gather with :math:`\sigma = \pi`. Let each end's form declare its kernel as a coordinate set, :math:`D_V, D_W` the sets of dead coordinates it states (read factor by factor, so a product of weights that underflows is not a dead coordinate). Then :math:`R` descends iff every dead
coordinate of the domain that it gathers lands on a dead one:
:math:`\sigma(s) \in D_V \Rightarrow s \in D_W`. Its transpose is the scatter
onto the dual spaces and descends iff
:math:`s \in D_{W^*} \Rightarrow \sigma(s) \in D_{V^*}`. A kernel unit vector
:math:`e_j`, :math:`j \in D_V`, is sent to :math:`e_{\sigma^{-1}(j)}` or to zero,
which proves the first; the second is the same argument on :math:`R^{\mathsf T}`.
An end whose kernel is not a coordinate set gets no law. This law is what keeps the reflective,
white, mixed and prescribed-inflow walls of an S\ :sub:`N` solve, whose
closures are gathers, off the exact test: ``[M]`` 2026-12-23, 253 of 253
solves on seven wall kinds over a slab, a cylinder, a 2-D box and two 2x2
boxes apply the operator for a descent verdict 0 times.

**What the door and the inverse do with the verdict.**

* ``LEAKS`` refuses with :class:`~orpheus.numerics.operator.NotDescending`.
* ``UNDECIDED`` is admitted, and the value returned is then the adjoint of
  :math:`P_W A P_V`.
* ``A.H.H is A`` where :math:`A` descends or its adjoint is metric-free.
  Elsewhere the double adjoint is a formal arrow.
* ``(A.H).inverse()`` is ``A.inverse().H`` where :math:`A` and
  :math:`A^{-1}` both read ``DESCENDS``; ``is_invertible`` is ``False``
  otherwise, including a pair with an ``UNDECIDED`` member.
* ``is_invertible`` means invertible on the quotient, never a bijection of
  the chart: :math:`L+C` answers ``True`` and sends the whole trace kernel to
  zero.

**Limits.** An operator that takes neither the typed member of its domain nor
bare coordinates is ``UNDECIDED``. The exact test has a floor: a leak below
the bound, in particular one small beside a large block inside a single
summand, is read as descending.

One production operator is admitted with a failing identity today, a known open
limit (issue #707, remedy R7: the moment head becomes two spaces). Where the
scattering order is at or above what the angular rule resolves, the kernel of
the moment head mixes degrees, and ``scattering.on_moment_domain()`` leaks and
cannot be fed. `[M]` 2026-12-28, on a slab with a Gauss-Legendre rule of 2
ordinates at scattering order 3: the verdict is ``UNDECIDED``, ``.H`` is posed,
and the adjoint identity is missed by 0.037 relative. No solve asks for that
arrow: the quality review's 20 adjoint solves at such orders asked no
``UNDECIDED`` verdict.

``tests/gates/numerics/test_one_adjoint.py`` (the ``g4`` and ``g5n`` rows)
gates the fold, the door and the numerics laws,
``tests/gates/sn/operators/test_descent_laws_sn.py`` the S\ :sub:`N` laws
against the exact test and the number of exact tests a solve runs.


.. _operator-adjoint-two-questions:

Two questions behind ``.H``: a coded transpose, and a posed adjoint
-------------------------------------------------------------------

The arrow form of the adjoint, :eq:`spaces-adjoint-riesz-composition`,

.. math::

   A^{*} \;=\; \sharp_V \circ A^{\mathsf T} \circ \flat_W ,
   \qquad A : V \to W ,

is a composition of three arrows, and each arrow is a separate fact about
the operator. The middle arrow :math:`A^{\mathsf T} : W^{*} \to V^{*}` is
the **dual arrow**, the Euclidean transpose on the flat coordinates. The
two outer arrows are the **Riesz legs** of the two ends
(:ref:`spaces-riesz-legs`): :math:`\flat_W` multiplies by the codomain's
metric :math:`G_W`, :math:`\sharp_V` by the (pseudo-)inverse of the
domain's metric :math:`G_V`. The adjoint machinery therefore asks **two
questions**, and the code answers each with its own predicate.

1. **Is a Euclidean transpose coded?**
   :attr:`~orpheus.numerics.operator.LinearOperator.is_adjointable` is
   ``True`` iff the operator's ``apply_transpose`` runs on every input of
   this instance. It gates
   :meth:`~orpheus.numerics.operator.LinearOperator.dual`, which returns
   the dual arrow as an operator.
2. **Is the Hilbert adjoint posed?** The free function
   :func:`~orpheus.numerics.operator.posed` reads two things and nothing
   else: it is ``True`` iff the operator's adjoint needs no metric
   (:attr:`~orpheus.numerics.operator.LinearOperator.is_metric_free_adjoint`),
   or both ends are declared spaces. A declared space always gives Riesz
   legs, a dual space included, because a dual space carries the inverse
   form :math:`G^{+}` (:ref:`spaces-dual-space`). No class overrides the
   posing: the dual arrow :math:`A^{\mathsf T}` is posed by its own dual
   ends, and its adjoint is the base composition over them.

``.H`` = ``♯ ∘ dual ∘ ♭`` exists **iff both hold**. The one door is
:class:`~orpheus.numerics.operator.AdjointOperator`: ``op.H`` refuses
eagerly, at construction, with
:class:`~orpheus.numerics.operator.MissingAdjoint` when either answer is
no, and its message names which (``is UNBOUND`` for a missing end, or
the missing transpose).

Why the dual arrow needs no posing, and the adjoint does
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The dual arrow is defined by the Euclidean pairing of flat coordinates,

.. math::

   \langle A x, y\rangle \;=\; y^{\mathsf T} A x
   \;=\; (A^{\mathsf T} y)^{\mathsf T} x
   \;=\; \langle x, A^{\mathsf T} y\rangle
   \qquad \forall\, x \in V,\; y \in W^{*} ,

which mentions no metric: every matrix has a transpose, so the question
"does :math:`A^{\mathsf T}` exist" is only "is it coded". The Hilbert
adjoint is defined by the two **metric** pairings,

.. math::

   \langle A x, y\rangle_W \;=\; \langle x, A^{*} y\rangle_V
   \;\Longleftrightarrow\;
   y^{\mathsf T} G_W A x \;=\; (A^{*} y)^{\mathsf T} G_V x
   \quad \forall\, x
   \;\Longleftrightarrow\;
   G_V A^{*} \;=\; A^{\mathsf T} G_W ,

so (with :math:`G_V` symmetric) :math:`A^{*} = G_V^{-1} A^{\mathsf T}
G_W`, the pseudo-inverse :math:`G_V^{+}` standing in for
:math:`G_V^{-1}` on a singular metric (:ref:`spaces-riesz-legs`). The
right-hand side needs both metrics. An operator with an unbound end has
no metric to read there, and answering with :math:`G = I` would return
the Euclidean transpose under the adjoint's name: the silent reduction
this page's opening section records for the S\ :sub:`N` composite before
R5. The door refuses instead.

A dual end needs no refusal. A dual space carries the inverse Riesz form,
:math:`\langle f, g\rangle_{V^{*}} = f^{\mathsf T} G^{+} g`
(:ref:`spaces-dual-space`), so its legs are the inverse maps of the
primal's: :math:`\flat_{V^{*}}` applies :math:`G^{+}` and
:math:`\sharp_{V^{*}}` applies :math:`G`. The two Riesz legs themselves,
:math:`\flat : V \to V^{*}` and :math:`\sharp : V^{*} \to V`, are
therefore posed, and their adjoints are each other,
:math:`\flat_V^{*} = G^{+} G\, G^{+} = G^{+} = \sharp_V`. The dual arrow
:math:`A^{\mathsf T} : W^{*} \to V^{*}` is posed by its own ends, and its
adjoint, the base composition over them, is
:math:`\sharp_{W^{*}} A\, \flat_{V^{*}} = G_W A G_V^{+}`, the transpose of
the primal adjoint :math:`G_V^{+} A^{\mathsf T} G_W`. The dagger–dual
commutation :math:`(A^{\mathsf T})^{*} = (A^{*})^{\mathsf T}` is thus a
theorem of the definitions, computed by two routes and gated as a law
(``tests/gates/numerics/test_dual_metric.py`` D2 and
``tests/gates/sn/operators/test_dual_metric_sn.py`` C3, bitwise), never a
second route of the code.

.. dropdown:: First got wrong — the dual space carried the primal's metric (until 2026-10-21)
   :color: muted

   Until package S6a of the numerics untangling a ``DualSpace`` (the
   dual's wrapper class, deleted at N07; the dual is the verb ``V.dual()`` of each arm now) threaded
   its primal's metric :math:`G` (the "L²-Riesz identification"), where
   the dual side needs :math:`G^{+}`. A lowering leg on :math:`V^{*}`
   would then have applied :math:`G` twice (the **G² trap**: `[M]`
   2026-08-30, ``lower_{V*}(lower_V(x)) = [0.25, 4, 16]`` for
   :math:`w = [0.5, 2, 4]` and :math:`x = \mathbf 1`). The design worked
   around the wrong metric instead of fixing it: both leg constructors
   refused a ``DualSpace``, the posing predicate refused a ``DualSpace``
   end, so the legs' own ``.H`` refused, and a dual-side adjoint was routed
   through the commutation as an override, ``_DualOperator.adjoint``
   returning ``self.inner.adjoint().dual()``, with a per-type flag
   ``is_adjoint_posed`` that the dual arrow overrode with its inner's.
   Nothing then computed the commutation's left side independently, so the
   gate that compared the two sides compared one route with itself. The
   composite duals were worse than wrong-metric: a ``DualSpace`` over a
   ``DirectSumSpace`` carried no member metrics and paired Euclidean (`[M]`
   the S6 census, a probe the full-field metric moved by 20.0 moved its
   dual by 0.0), and an axis-built space compared equal to its dual, so
   the composition guard accepted ``R @ R.dual()``. S6a gave the dual its
   own metric (#617), and the refusals, the override, the flag and the
   duplicate ``AdjointOperator.dual`` retired with the reason for them.

The metric-free exception is a short computation. If :math:`A` commutes
with every metric, then for any :math:`G_V = G_W = G`,
:math:`G^{+} A^{\mathsf T} G = A^{\mathsf T} G^{+} G = A^{\mathsf T}` on
the metric's range: the adjoint is the transpose whatever the metric, so
it is posed with no ends at all. The operators that commute with every
metric are the constant multipliers :math:`cI`, and those are the
metric-free family, the canonical maps
(:class:`~orpheus.numerics.operator.CanonicalMap`:
:class:`~orpheus.numerics.operator.IdentityOperator`,
:class:`~orpheus.numerics.operator.ZeroOperator`), whose ``adjoint()``
returns the canonical map of the swapped ends (the operator itself where it
awaits its ends), and the adjoint is linear on them: the adjoint of a scalar multiple, or of a sum, of canonical maps is the
same combination of their adjoints, so ``(2.5 * I).H`` is ``2.5 * I`` and no wrapper stands between a canonical map and its
combination. On a space whose metric has a kernel the identity is its own adjoint modulo that kernel
(:math:`G^{+}G x` and :math:`x` are one element). The adjoint does not distribute over a general sum.
:class:`~orpheus.numerics.operator.ZeroMorphism`
(the swapped zero map) is metric-free too, and a composite of metric-free
operands is metric-free. A field multiplier is not:
:class:`~orpheus.numerics.elementary_operators.DiagonalOperator` and
:class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`
commute with a diagonal metric and not with a dense one. `[M]` 2026-10-20
(#625, probe ``scratch/numerics_untangling/packages/S2_gates/probes/p1_pointwise_dense.py``):
on the exact-binary dense metric of ``test_dense_metric.py`` and
:math:`D = \mathrm{diag}(1, 2, 3)`,
:math:`\langle Dx, y\rangle_G = -3.7240` against
:math:`\langle x, Dy\rangle_G = -3.7187`, a relative miss of
:math:`1.4\times10^{-3}`. So a spaceless field multiplier's ``.H``
refuses as unbound, its transpose stays available as ``.dual()``, and a
bound one (``MultiplicationOperator`` always has its ends) takes the
sandwich at those ends, which on the shipped diagonal metrics returns the
multiplier's own values. The inverse family inherits the flag from its
forward (``InverseWrapMixin.is_metric_free_adjoint``), since the inverse
of a constant multiplier is one: ``IdentityOperator().inverse().H`` is
posed with no spaces, and an :class:`~orpheus.numerics.operator.InverseOperator`
over an unbound :class:`~orpheus.numerics.elementary_operators.DiagonalOperator`
refuses ``.H`` and opens ``.dual()``. Gates: ``test_dual_metric.py`` Q1 (a
bound composite with a pointwise term on a dense metric), Q2 (a constant
multiplier is its own adjoint on any metric), Q2b (a field multiplier has
no spaceless adjoint).

.. list-table:: The four states of the two predicates, and the two doors
   :header-rows: 1
   :widths: 14 10 12 12 52

   * - ``is_adjointable``
     - ``posed``
     - ``.dual()``
     - ``.H``
     - Shipped instances (rows of the honesty gate's registry)
   * - ``True``
     - ``True``
     - opens
     - opens
     - the S\ :sub:`N` loss leaves and sums, the 1-D sweeps (DD, LD, the
       product-quadrature cylinder) and the dual arrow of the slab sweep,
       the 2-D DD and LD sweeps and the 2-D coupled substitution (since
       #616), the fission composite, the frame faces, the bound inverses,
       the 1-D and 2-D Greens, the two Riesz legs and the dual arrow of
       the lowering leg
   * - ``True``
     - ``False``
     - opens
     - refuses
     - the rank-one dyad :func:`~orpheus.numerics.elementary_operators.outer`
       and the tensor product it builds, the inverse of an unbound
       diagonal and the inverse of :math:`D\,(2D)` over it: every one has
       ``None`` ends and is not metric-free
   * - ``False``
     - ``True``
     - refuses
     - refuses
     - the diffusion leaf operators and their sum (the flat carrier,
       `#614 <https://github.com/deOliveira-R/ORPHEUS/issues/614>`_), the
       DSA correction
   * - ``False``
     - ``False``
     - refuses
     - refuses
     - no registry row

`[M]` 2026-10-21, the 51 rows of the honesty registry (then all in
``tests/gates/numerics/test_adjointability_is_honest.py``; its census over
every method's operators is now
``tests/gates/test_adjointability_is_honest.py``)
built on the S6 worktree and their two predicates read (the archivist's
probe): 38 rows read ``True``, ``True``, 4 read ``True``, ``False`` and 9
read ``False``, ``True``. Of the 38, 2 read ``True``, ``True`` while
``.H.apply`` fails. The S6a change moved the 3 Riesz-leg rows from
``True``, ``False`` to ``True``, ``True`` and the 2 unbound field-multiplier
inverses the other way (the gate's door-by-door measurement of
2026-10-19 read 35, 5, 9 and 2 before it). The last 2
(the assembled diffusion leakage and the diffusion resolvent) and 4 of
the 9 (the diffusion leaf operators, whose
transpose the assembled matrix realises while their flag reads
``False``) are the diffusion carrier defect, `#614
<https://github.com/deOliveira-R/ORPHEUS/issues/614>`_: composite-ended
operators that speak flat arrays. The gate carries those 6 rows as
strict ``xfail``, so each turns red the day its carrier is fixed.

`[M]` 2026-10-31, the same 51 rows built on the #616 worktree and their
flag and doors read (the archivist's probe, ``.H`` and ``.dual()``
constructed, not applied): 42 rows read ``is_adjointable`` ``True``
with both doors opening, 4 read ``True`` with ``.H`` refusing (the four
unbound rows of the second table row), and 5 read ``False`` with both
refusing (the 4 diffusion leaf rows and the DSA correction). The 4 rows
that moved from ``False`` to ``True`` are the 2-D DD and LD sweeps, the
2-D coupled substitution and the Green over a 2-D implicit part: the
multi-D transposed sweep of #616 (:ref:`loss-rep-multid-transposed-sweep`)
gave the 2-D :math:`(L+C)` a transposed solve, and each of the four
reads that capability. The 2026-10-21 statement that 2 of the
``True``, ``True`` rows fail at ``.H.apply`` (the diffusion pair, #614)
was not re-measured; this probe did not apply.

The inverse family's transpose is one law
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Transposing :math:`A A^{-1} = I` gives :math:`(A^{-1})^{\mathsf T}
A^{\mathsf T} = I`, so

.. math::

   (A^{-1})^{\mathsf T} \;=\; (A^{\mathsf T})^{-1} :

the transpose of an inverse is the **transposed solve** of its forward.
That is a third capability of a forward, beside ``solve``
(:attr:`~orpheus.numerics.operator.LinearOperator.is_invertible`) and
``apply_transpose`` (``is_adjointable``):
:attr:`~orpheus.numerics.operator.LinearOperator.is_transpose_invertible`,
``True`` iff ``solve_transpose`` exists and runs on every input. Its
checked bridge is :func:`~orpheus.numerics.operator.transpose_invertible`,
a ``TypeGuard`` narrowing to
:class:`~orpheus.numerics.operator.SupportsTransposeSolve`, the sibling of
``invertible`` / ``adjointable``.

The law lives once, on ``InverseWrapMixin``: an inverse transposes iff its
forward is transpose-invertible, and its ``apply_transpose`` is the
forward's ``solve_transpose``. Read the other way,
:math:`\bigl((A^{-1})^{\mathsf T}\bigr)^{-1} = A^{\mathsf T}`, so the
inverse's own transposed solve is the forward's ``apply_transpose`` and
its ``is_transpose_invertible`` is the forward's ``is_adjointable``.
:class:`~orpheus.numerics.operator.InverseOperator` and the S\ :sub:`N`
:class:`~orpheus.sn.operators.sweep_operator.SweepOperator` inherit it,
and the coupled block substitution
(:class:`~orpheus.numerics.coupled_system.CoupledSubstitutionOperator`)
inherits it too, so its transpose is the grid's transposed block
substitution ``CoupledOperator.solve_transpose`` and its flag the grid's
``is_transpose_invertible``.
:class:`~orpheus.numerics.matrix_inverse_operator.MatrixInverseOperator`
overrides it (its transpose is the ``trans=1`` backsolve on its own LU
factors), and so does the Green below. The dual arrow carries the same
swap law: the dual of :math:`A` is invertible iff :math:`A` is and
:math:`A`'s inverse transposes, and its ``inverse()`` is
``A.inverse().dual()`` (the private ``_DualOperator``, the Euclidean twin
of :meth:`AdjointOperator.inverse
<orpheus.numerics.operator.AdjointOperator.inverse>`).

A product's transposed solve reaches its factors through their inverse
**objects**, not their native ``solve_transpose``:
:math:`((AB)^{\mathsf T})^{-1} = (A^{-1})^{\mathsf T}(B^{-1})^{\mathsf T}`,
and ``OperatorProduct.is_transpose_invertible`` asks of each factor that
it is invertible and its inverse transposes (the private
``_inverse_transposes``, which the dual arrow's swap law reads too; the adjoint's swap law asks the same two questions and
both descents, :ref:`operator-adjoint-descent`). A
factor whose inverse is a first-class forward, a scaled operator or a
permutation, therefore qualifies although it has no native transposed
solve: `[M]` 2026-10-19, the gate row ``(D @ 2D)⁻¹`` over an unbound
diagonal opens ``.dual()`` (its ``.H`` refuses as unbound, because a field
multiplier is not metric-free). A one-term combination :math:`cA` itself has
no native ``solve_transpose``; one is owed when a scaled block first sits
on a coupled grid's diagonal, which reads the native predicate.

Neither of the forward's other two flags answers the third question. A
multi-dimensional :math:`(L+C)` transposes its **action** (the
``loss_action_transpose`` grid is complete over every registered scheme
and representation, :ref:`loss-rep-orientation-two-frames`) and, since
#616, transposes its **sweep** as well: ``sweep_transpose`` is the 1-D
reverse scan on :class:`~orpheus.sn.loss_representation.CumprodScan`
and the mirror walk on the three multi-D representations
(:ref:`loss-rep-multid-transposed-sweep`), and the representation says
so through ``has_transpose_sweep``, a capability separate from the
matvec transpose's.
:class:`~orpheus.sn.operators.streaming.StreamingCollisionOperator`'s
``is_transpose_invertible`` reads both factors, the matvec transpose and
the reverse sweep. `[M]` 2026-10-18, before #616: on the 2-D Cartesian
fixture (``ScanMarch``) the leaf read ``is_adjointable = True`` and
``is_transpose_invertible = False``, so ``(L+C).H`` constructed and
``(L+C).H.inverse()`` refused with
:class:`~orpheus.numerics.operator.NotInvertible`; on the slab, the LD
slab and the product-quadrature cylinder (``CumprodScan``) both read
``True`` and the inverse constructed. Since #616 both read ``True`` on
every multi-D fixture of
``tests/gates/sn/operators/test_transpose_sweep_multid.py`` (row T1, 18
of 18 multi-D cells, `[M]` 2026-10-31). The two flags remain different
questions: a representation or scheme registered without the transposed
solve would read ``True`` and ``False`` again. The coupled substitution reads the
same predicate per diagonal block; a ``callable(solve_transpose)`` test
would pass a 2-D block whose method raises.

The Green of the transposed split
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The :class:`~orpheus.numerics.green_operator.GreenOperator`
:math:`G = (M - N)^{-1}` of a named split (:eq:`green-split-inverse`) is
realised by a splitting iteration, so it has no transposed solve to
delegate to, and it overrides the mixin. Both of its transposes are
Greens of the transposed split:

.. math::

   \bigl((M - N)^{-1}\bigr)^{*} \;=\; (M^{*} - N^{*})^{-1},
   \qquad
   \bigl((M - N)^{-1}\bigr)^{\mathsf T} \;=\; (M^{\mathsf T} - N^{\mathsf T})^{-1} .

The code builds only the second. ``GreenOperator.dual()`` is
``GreenOperator(M.dual(), N.dual())``, the Green of the two parts' dual
arrows, with the same budget and tolerance; ``apply_transpose`` is ``dual().apply``. The dual records the
Green it is the dual of, so ``G.dual().dual() is G`` (the involution as
object identity, `[M]` 2026-10-19 on the gate's slab Green). The
transposed Green's preconditioner is the implicit part's dual inverse,
:math:`(M^{\mathsf T})^{-1} = (M^{-1})^{\mathsf T}`, so it exists exactly
where :math:`M`'s inverse transposes. Hence ``GreenOperator.is_adjointable``
is: both parts transpose, and the dual of :math:`M` is invertible.

The Green does **not** override the Hilbert adjoint. ``G.H`` is the
base's ``♯ ∘ G.dual() ∘ ♭`` through the one door, posed by the Green's own
ends. The first identity, :math:`((M - N)^{-1})^{*} = (M^{*} - N^{*})^{-1}`,
holds as a theorem modulo the kernel of a degenerate end metric (ruling
76 of ``.claude/plans/numerics_untangling.md``; :ref:`spaces-quotient`),
and it is what the honesty gate uses as its **independent**
witness for the Green row: a Green built over the parts' ``.H``, compared
with ``G.H`` by reciprocity. When the Green carried an ``adjoint()``
override built from that same formula, the witness was the override's
own body, a tautology that agreed to exactly ``0.0``.

The Green's cold start is part of the same repair. With
``initial_guess=None`` the Neumann series starts at its first partial
sum :math:`A^{-1}q`, which is one splitting step from zero,
:math:`A^{-1}(q + B\cdot 0)`, and is counted as one step; that partial
sum is checked against the promise before it is driven, as the driver
checks its own first iterate. The zero itself is never formed: it would
live in the iterate's class (a flux), while the only template at hand is
the right-hand side's (a source), and the scattering gain refuses a
source-classed input. This seed is a workaround for the driver, which
mints its zero in the source's class (`#618 <https://github.com/deOliveira-R/ORPHEUS/issues/618>`_). The budget is exact:
the driver is built per refinement call with what remains of the Green's
**total** ``max_iter``. `[M]` 2026-10-19, the gate's heterogeneous
2-group slab Green: the cold start and an explicit flux-classed zero seed
give bit-identical results (``array_equal``, 3 of 3 seeds); and, by the
orchestrator (``scratch/adjoint_honesty/split/probe_coldstart_exact.py``),
the old and new loops give the same apply count on 30 of 30
configurations and bit-identical results on the 20 of 20 that
converge.

Gotchas
~~~~~~~

* ``is_adjointable is True`` does **not** mean ``.H`` exists. It means
  ``.dual()`` exists; ``.H`` also needs
  :func:`~orpheus.numerics.operator.posed`. An operator with unbound
  ends (a bare rank-one dyad) answers through ``.dual()``.
* A composite's ``is_adjointable`` is the conjunction over its operands'
  transposes, and :class:`~orpheus.numerics.operator.TensorProductOperator`
  refuses a factor whose flag is ``False``. Turning a leaf's flag
  ``False`` because its ``.H`` refuses therefore breaks every transpose
  built over it, even where the composite is posed; that is the failure
  recorded in the box below.
* A coded transpose can still have no admissible input. The collision
  multiplier :math:`C` accepts a source-classed input in ``apply``, so its
  transpose keeps the forward's carrier roles, and the product
  ``C @ B`` has no input its transpose accepts (`#619 <https://github.com/deOliveira-R/ORPHEUS/issues/619>`_).
  The flags do not see this: they read capabilities, not carrier roles.
* A method's presence is not a capability:
  ``callable(op.solve_transpose)`` is ``True`` on every
  :math:`(L+C)`, including one whose representation or scheme realises
  no transposed sweep (until #616, every 2-D :math:`(L+C)`), where the
  method raises. Read
  :func:`~orpheus.numerics.operator.transpose_invertible`.

.. dropdown:: First got wrong — one flag for two questions (2026-10-18)
   :color: muted

   Until 2026-10-18 one flag, ``is_adjointable``, answered both
   questions, and it was wrong in both directions. `[M]` 2026-10-18, the
   same 47-row registry probed on the tree at ``37dc85e0`` (the commit
   before the fix):

   * **True while a door failed (5 rows).** The 2-D DD and LD sweeps and
     the 2-D coupled substitution read ``True``, and both doors failed
     at ``apply`` (``NotImplementedError`` from the multi-D reverse scan):
     the sweep's flag read the forward's matvec factors, which transpose,
     and the substitution's read ``callable(solve_transpose)``, a method
     that raises. The two Riesz legs read ``True``, and ``.H`` raised a
     ``TypeError`` from the leg constructor on the ``DualSpace`` end,
     not a ``MissingAdjoint``.
   * **False while the transpose was realisable.** All 5 non-diffusion
     rows that carry a witness route read ``False``: the masked boundary
     half (whose transpose :math:`B^{\mathsf T}P_{\rm rows}` is the
     whole-trace operator's rows branch), the bulk analysis
     :math:`M \oplus \mathrm{Id}`, the generic inverse of the pointwise
     collision leaf, the generic inverse of the product
     :math:`(L+C)\,C`, and the Green. Two rows built over them read
     ``False`` with them: a product holding the Green, and the inverse of
     an unbound diagonal.
   * **True while** ``.H`` **refused, under the one-flag reading (2
     rows).** The rank-one dyad and the tensor product built over it read
     ``True`` while ``.H`` refused with ``MissingAdjoint`` (``is
     UNBOUND``). These are honest under the two-question reading (the
     transpose is coded; the adjoint is not posed), and they are the rows
     the first attempt below turned ``False``.

   The first attempt at the fix kept one flag and made it mean "``.H``
   works": it set ``RankOneOperator.is_adjointable`` to ``False``
   because the dyad's ends are unbound. The dyad's transpose was coded
   and correct, and every fission operator is built over it
   (``outer(χ, νΣ_f) & I`` through
   :class:`~orpheus.numerics.operator.TensorProductOperator`, which
   refuses a ``False`` factor), so ``F.H.apply`` raised in all 7 fission
   builders a review censused, 2 of the 13 tests of
   ``tests/gates/sn/solve/test_sn_adjoint_entries.py`` failed
   (``solve_sn_adjoint`` among them), and
   :class:`~orpheus.transport.operators.fission.FissionOperator`'s own
   flag, still ``True``, became a new lie one level up. The review
   (qa, 2026-10-18) caught it before it reached ``main``. Splitting the
   flag into the two predicates above is the repair: the dyad keeps
   ``is_adjointable = True`` (its ``.dual()`` runs), and its ``.H``
   refuses through ``posed``. The catalogue entry is ERR-117 in
   :doc:`/theory/verification/error_catalog`.

   The split itself first read posing off the ENDS only, so
   every dual arrow, whose ends were then ``DualSpace`` ends, read unposed. Its
   ``.H`` opened anyway, through the dagger–dual commutation
   :math:`(A^{\mathsf T})^{*} = (A^{*})^{\mathsf T}`: `[M]` 2026-10-18,
   qa's census, 52 of 308 rows were dual arrows whose ``.H`` opened while
   the end-reading predicate said unposed. Posing became a predicate on
   the type, ``is_adjoint_posed``, which the dual arrow overrode with its
   inner's. Both definitions retired on 2026-10-21 (S6a), when the dual
   space came to carry :math:`G^{+}`: the dual arrow's ends then give Riesz
   legs of their own, and ``posed`` reads only the ends and the
   metric-free flag.

The honesty gate (``foundation``) pins both directions over the registry,
in two files because the registry has two halves. The numerics operators'
rows (the Riesz legs, the rank-one dyad, the sparse assembled operator, the
two unbound inverses and the four frame faces) and the door check live in
``tests/gates/numerics/test_adjointability_is_honest.py``, which runs leg 1
on them alone; the census over every method's operators (fission,
diffusion and S\ :sub:`N`) is ``tests/gates/test_adjointability_is_honest.py``
at the ``tests/gates/`` root, which builds the consumers' rows, runs leg 1
on them through the numerics door check, and runs leg 2 and the
registry's reach on the union. ``[M]`` 2026-11-01,
``pytest --collect-only``: leg 1 has 11 numerics ids and 41 root ids, leg
2 has 10 root ids.
``test_each_transpose_door_opens_iff_predicted`` asserts that
``.dual()`` constructs and applies exactly when ``is_adjointable``, that
``.H`` does exactly when ``is_adjointable`` and ``posed``, that a refused
door raises ``MissingAdjoint`` at construction and never another
exception, and, where a door opens, a reciprocity sanity leg (Euclidean
for ``.dual()``, the operator's own end metrics for ``.H``).
``test_a_realisable_transpose_is_advertised`` covers the other direction:
for 10 rows it builds a witness of the adjoint from the algebra's own laws
or from the assembled matrix (never a second hand-written transpose),
checks the witness by reciprocity against the forward, and then requires
the flag to read ``True``. A row with no coded route (the 2-D sweep, the
DSA correction) carries no witness, and ``False`` is legal there.
``test_the_registry_reaches_every_lying_class`` is the gate's input
count and positive control: at least 45 rows of the union build (52 at
the count above), and each class the census named is present. The reciprocity legs are a sanity check, not
the adjoint's correctness evidence: that is the structurally independent
reciprocity gates the module declares it ``rests_on``
(``test_g_adjoint_reciprocity.py``, ``test_riesz_legs.py``, below).


The singular trace metric and the pseudo-inverse — exactness
------------------------------------------------------------

The trace block :math:`G_{\rm trace} = |\Omega\cdot\hat n_f|\,w_n\,A_f` is
**singular**: on a **tangential** ordinate (one with
:math:`\Omega\cdot\hat n_f = 0`, grazing the face) the cosine factor
vanishes, so that diagonal entry of :math:`G` is zero. A literal
:math:`G^{-1}` does not exist. R5 uses the **Moore–Penrose
pseudo-inverse** :math:`G^{+}` — :math:`1/G` where :math:`G \neq 0`, and
:math:`0` on the null space (:meth:`FunctionSpace.apply_inverse_metric
<orpheus.numerics.space.FunctionSpace>`):

.. code-block:: python

   nonzero = wb != 0.0
   return np.where(nonzero, x / np.where(nonzero, wb, 1.0), 0.0)

This is not an approximation — it is **exact** for the adjoint, and the
reason is a condition on what the operator READS. With the
pseudo-inverse, the reciprocity defect is

.. math::

   \langle A\psi, \varphi\rangle_G - \langle \psi, A^{\dagger}\varphi\rangle_G
   \;=\; \bigl\langle A\,P_{\ker G}\,\psi,\; \varphi\bigr\rangle_G ,

derived on the spaces page (:ref:`the kernel condition
<spaces-adjoint-kernel-condition>`): the identity is exact if and only if
:math:`A` carries no tangential component of its input into a row the
metric weights. A WRITE into a tangential row cannot break it, since
:math:`G_{\rm trace} = 0` there and the pairing never sees that row; a
READ of a tangential slot into a weighted row can. Two facts rule the
second out on the S\ :sub:`N` loss:

* **The boundary law reads the trace only through the selectors.** The
  inflow / outflow selectors
  (the outflow and inflow parts of a face's half-range, :func:`~orpheus.numerics.tangential.half_range`)
  classify an ordinate as inflow
  (:math:`\Omega\cdot\hat n < 0`), outflow
  (:math:`> 0`), or **tangential**
  (:math:`= 0`, all three by exact comparison), and the boundary operators read and
  write **only** the inflow and outflow slots.
* **The streaming operator reads a grazing slot and annihilates it.**
  The multi-dimensional sweep walk carries a grazing ordinate as if it
  moved in the positive direction of the axis it grazes and takes that
  ordinate's inflow from the whole slot of the lower face, not through a
  selector; the read is multiplied by the ordinate's streaming
  coefficient :math:`|\mu_a|/\Delta_a`, which is exactly ``0.0``
  because every shipped rule's tangential cosines are exact zeros.

Until 2026-09-22 this section gave the output side as the reason
(*"the tangential slots are never sourced"*, and reciprocity *"would fail
only if a matvec ever sourced a tangential slot — which the selectors
forbid"*). `[REFUTED 2026-09-22]` for the question "why is the adjoint
exact" (#493): a write into a tangential row is invisible to the
reciprocity functional (`[M]` a mutation that writes the bulk into a
tangential row leaves the defect at round-off), and the selectors do not
govern the streaming operator's read. The facts that argument stated
about the outputs remain true, and are consequences rather than the
reason:

* the tangential components of :math:`A\psi` are zero (`[M]` 2026-09-22,
  #493: the loss writes exactly zero into every tangential row), so they
  carry **zero weight** in :math:`\langle\cdot,\cdot\rangle_G` anyway
  (:math:`G_{\rm trace} = 0` there);
* the pseudo-inverse returns zero on exactly those components, so the
  reconstructed adjoint output :math:`G^{+} A^{\mathsf T}(G\varphi)`
  is zero on the tangential null space, the Moore–Penrose choice of the
  adjoint's value there, and agrees with the G-adjoint on the inflow
  :math:`\oplus` outflow subspace.

The measurement is on the spaces page (:ref:`the kernel condition
<spaces-adjoint-kernel-condition>`): on a 2-D Cartesian
``product(4, 4)`` problem the predicted defect is bitwise zero on 20 of
20 seeds and the measured one at most :math:`1.5\times10^{-14}` of the
pairing. The trace-block residuals in the verification table below
(:math:`\le 3.6\times10^{-15}`) confirm there is no measurable
contamination from the null space.


Numerical evidence
------------------

The defining ground is the dense-probe oracle
``validate_composite_adjoint``
(committed in ``tests/gates/sn/operators/test_g_adjoint_reciprocity.py``). It is
**structurally independent** of the production path: it assembles the
operator's dense matrix by probing :math:`op.\text{apply}` on unit
vectors, builds the diagonal metric :math:`G` **explicitly** from
:math:`V`, :math:`w_n`, and the hand-built table of the signed direction
cosines of the quadrature through each traced face (it never
calls :meth:`DirectSumSpace.apply_metric
<orpheus.numerics.direct_sum.DirectSumSpace>`), and
compares ``op.H.apply(φ)`` against the explicit fold :math:`G^{+}\bigl(
op_{\rm dense}^{\mathsf T}\,(G\cdot\varphi)\bigr)` for
:math:`op = (L + C - B)`.

.. list-table:: ``op.H`` vs. the explicit block-diagonal G-fold :math:`G^{+}(op^{\mathsf T}(G\varphi))`, :math:`op = L + C - B`
   :header-rows: 1
   :widths: 20 22 22 36

   * - Geometry
     - bulk block :math:`|\Delta|_\infty`
     - trace block :math:`|\Delta|_\infty`
     - G-reciprocity :math:`\langle op\,\psi,\varphi\rangle_G = \langle\psi, op.H\,\varphi\rangle_G` (rel)
   * - slab (2-group)
     - :math:`7.1\times10^{-15}`
     - :math:`2.5\times10^{-16}`
     - :math:`6.5\times10^{-17}`
   * - sphere (2-group)
     - :math:`1.7\times10^{-13}`
     - :math:`3.6\times10^{-15}`
     - :math:`1.6\times10^{-15}`
   * - cylinder
     - :math:`2.8\times10^{-14}`
     - :math:`1.8\times10^{-15}`
     - :math:`6.8\times10^{-17}`

Both blocks match the explicit fold to round-off, and the defining
reciprocity holds to :math:`\le 1.6\times10^{-15}` across all three
geometries. Because the oracle's :math:`G` is built from raw mesh
quantities while production's :math:`G` is built by
:class:`DirectSumSpace`, the agreement also cross-validates the **metric
population** (a wrong :math:`V` or a transposed :math:`w_n` would shift
the bulk residual off round-off).

**The L11 wrong-metric negative control** is the discriminating gate
that proves the :math:`|\Omega\cdot\hat n|` weighting is **load-bearing**
and not an inert decoration. The control re-evaluates reciprocity under
a *deliberately wrong* trace metric — the angular weight :math:`w_n`
alone, with the :math:`|\Omega\cdot\hat n|` cosine factor dropped — while
``op.H`` is still the adjoint built for the **true** metric. A
correct-but-redundant weighting would leave reciprocity intact; a
load-bearing one must break it:

.. list-table:: L11 control — drop :math:`|\Omega\cdot\hat n|` from the trace metric (must break reciprocity, :math:`\gg 10^{-3}`)
   :header-rows: 1
   :widths: 30 35 35

   * - Geometry
     - reciprocity residual (rel)
     - verdict
   * - slab
     - :math:`6.4\times10^{-2}`
     - **broken** (:math:`\gg 10^{-3}`)
   * - sphere
     - :math:`8.3\times10^{-1}`
     - **broken** (:math:`\gg 10^{-3}`)
   * - cylinder
     - :math:`1.9\times10^{-3}`
     - **broken** (:math:`> 10^{-3}`)

All three break by orders of magnitude relative to the round-off
reciprocity of the correct metric — the cosine factor is doing real
work. (The cylinder margin is the smallest because its single curved
face has the narrowest spread of :math:`|\Omega\cdot\hat n|` over the
ordinate set; the slab and sphere carry the decisive controls, which is
why the L11 test gates on slab and sphere specifically.)

These results are pinned by two foundation-tagged test files:

* ``tests/gates/sn/operators/test_g_adjoint_reciprocity.py`` —
  the G-adjoint reciprocity on slab / sphere / cylinder / slab-2g /
  sphere-2g (5), a metric-population cross-check that
  ``op.codomain.inner_product`` matches an independent reference built
  directly from a hand-built signed-projection table (the test's ``face_omega_dot_n``) and ``volumes`` (5), and the L11
  wrong-metric control on slab / sphere (2). The reciprocity inner
  products are evaluated with an **independent** Gram fold so a wrong
  *metric* cannot mask a wrong *adjoint*.
* ``tests/gates/numerics/test_direct_sum_space.py`` — pins the
  :class:`DirectSumSpace` structure (flat direct-sum ``shape``,
  inequality on a different total dimension, dict-key usability, the
  composite's own ``inner_product_weights`` raising ``AttributeError``, as no space has the slot), and its
  identity: ``test_identity_is_the_members_content`` asserts that
  composites over equal blocks are equal and that composites whose blocks
  differ only in metric are not (:ref:`spaces-identity-key`). Until the
  space-membership unit (2026-10-30) the row asserted the pre-S7
  ``(name, shape)`` identity, under which those two composites compared
  equal.

Both files are ``@pytest.mark.foundation`` (software invariants over the
operator-algebra ground truth — they carry **no** ``verifies()`` label
because there is no solver-level theory equation being checked; the
defining identity is the algebra of :eq:`g-adjoint-definition` itself,
anchored to the structurally-independent oracle, not to a discretization
claim). The **forward path is bit-identical**: the :term:`diamond-difference <diamond difference>`
regression suite (69 passed) confirms the adjoint addition does not
perturb the forward matvec — R5 added a *new* capability (``.H``), it
did not touch ``apply``.

.. note::

   This section discharges the **adjoint-metric** half of the "what
   remains for O.2" list in :ref:`bc-extraction-operator-output-o2`
   together with **Gate-1.3** (the O.2 adjoint verification gate). The
   remaining open item is the **residual column** —
   :meth:`AngularBoundaryResidual.from_balance
   <orpheus.transport.residuals.angular_boundary_residual.AngularBoundaryResidual.from_balance>`
   has no operator-output consumer until the O.2 named-composition
   driver types the affine boundary balance at the solver level. The
   G-adjoint of this section is what gives the
   :ref:`adjoint posing row <eigenvalue-posing>` its
   :math:`G`-weighted transpose for free — the daggered eigenvalue
   problem :math:`A_{\rm loss}^{\dagger}\psi^{\dagger} = \lambda
   M^{\dagger}\psi^{\dagger}` now has a concrete, verified ``.H`` to
   build on.
