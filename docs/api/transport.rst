Transport Operator Algebra (``transport``)
==========================================

Reference for the method-agnostic **transport operator-algebra** layer —
the L2 operators and functionals shared across the SN / CP / MoC solvers
(:mod:`orpheus.transport.operators` and the reaction-rate functionals).
These are the concrete :class:`~orpheus.numerics.operator.LinearOperator`
and :class:`~orpheus.numerics.functional.Functional` leaves of the §5.6
suffix law; the full mathematical narrative — the integral-kernel /
multiplication / functional partition, the fission rank-1 dyad, and the
scattering spectral sum — lives at :ref:`operator-algebra` (theory page).

The TransportMethod Protocol
----------------------------

The structural Protocol over the **method-mesh layer** (#290 P7b):
``SNProblem`` and ``DiffusionMesh`` conform without importing it, and the
ONE shared :func:`~orpheus.transport.method.realize_boundary` body turns
each conformer's binding (the declared exterior conditions joined to the
carrier's tagged faces, with its decks) into realized boundary operators
through the method's realizer table, by the per-method
``realize_boundary_role`` hook.  ⚠ The layer keeps the name *method-mesh*, and only half of it is
still a mesh: #412 (2026-09-18) renamed the SN conformer ``SNMesh`` →
``SNProblem`` on the ruling that the SN hub had outgrown "a mesh
carrying a method's machinery", while ``DiffusionMesh`` (a genuinely
mesh-shaped hub) keeps its name and its module
:mod:`orpheus.diffusion.augmented_mesh`. The module docstring carries the
full design record (the
two-witness genesis, the instance-surface-only ruling, and what the
wave-2 carve of 2026-10-24 changed: the string registry, the tag-parse
helper and the per-axis ``BC`` declarations it walked were retired for the
binding and the realizer tables of the next section); the
boundary-architecture narrative lives at
:doc:`/theory/foundations/boundary_conditions`.

.. automodule:: orpheus.transport.method
   :members:
   :undoc-members:
   :show-inheritance:

The phase spaces (``transport.phase_spaces``)
---------------------------------------------

The raw constructors of the transport phase spaces, each a function of its
ingredients (a :class:`~orpheus.transport.mesh.material_mesh.MaterialMesh`, a
quadrature, a spatial scheme) and of nothing method-specific: the angular bulk
:math:`V_\Omega \otimes V_E \otimes V_r`, the angular face layout and trace,
and the scalar :math:`(J^+, J^-)` trace. ``SNProblem`` and ``DiffusionMesh``
own these spaces as cached properties, each one call to the function here
(layer DAG Phase 4, 2026-11-01). Where each space's rule lives, and why the
mint-equals-constructor gates are not the rule's pin, is
:ref:`indexing-carrier-cached-mints`.

.. automodule:: orpheus.transport.phase_spaces
   :members:

The four spaces of a problem (``transport.four_spaces``)
--------------------------------------------------------

:class:`~orpheus.transport.four_spaces.FourSpaces` reads the four spaces of a
:class:`~orpheus.numerics.trial_test.TrialTest` under transport's names: the flux in the trial
space, the source in the residual space, the importance in the test space and the response in the functional space. It
holds the pair and nothing else, each name being a read-only property of one member of the pair. It reads spaces and is
not the role pair of the field classes below (``FieldRole`` and ``RolePair``, which map a field class to its partner on one
carrier). The derivation of the four spaces, the meaning of a node-tested label and the worked table of cells are at
:ref:`spaces-trial-test`.

.. automodule:: orpheus.transport.four_spaces
   :members:
   :show-inheritance:

The exterior conditions (``transport.boundary_conditions``)
-----------------------------------------------------------

A face that ends the domain closes the transport equation with the affine
trace map :math:`\gamma_-\psi|_f = R\,\gamma_+\psi|_f + q`. The package
:mod:`orpheus.transport.boundary_conditions` holds the one shared type that
spells it, and the machinery that joins it to a problem and to a method:

* :class:`~orpheus.transport.boundary_conditions.WallCondition` is the affine
  pair of a response network :math:`R` (a point :math:`(s, d)` of the convex
  cone :math:`s, d \ge 0,\ s + d \le 1`: the weights of the specular chain
  and of the diffuse chain, each a tensor network of typed factors on the
  rungs of the face's trace ladder) and an inflow :math:`q \ge 0`
  (:class:`~orpheus.transport.boundary_conditions.InflowTerms`). Vacuum,
  white, specular and inflow (``vacuum``, ``white``, ``specular``,
  ``uniform``, ``framed``, ``from_amplitudes``) are facade classmethods that return an *equal*
  ``WallCondition``, never a second type, because :math:`R = 0` is one point
  of the cone however it is reached. The cone is a value predicate: a
  combination that leaves it is a
  :class:`~orpheus.transport.boundary_conditions.WallDisplacement` (a
  direction of a sensitivity study, not a wall), which a problem cannot bind.
* :class:`~orpheus.transport.boundary_conditions.BoundaryConditions` is the twin
  of the material table: a mapping from an integer tag to a condition.
  :func:`~orpheus.transport.boundary_conditions.bind` joins it to a carrier
  once, refusing a tag no condition covers, a condition no face carries and a
  condition the carrier's colouring symmetry does not fix, and returns a
  :class:`~orpheus.transport.boundary_conditions.Binding`.
* :class:`~orpheus.transport.boundary_conditions.RealizerTable` is a method's
  ONE door: it answers "is this declaration admitted on this face" (an
  :class:`~orpheus.transport.boundary_conditions.Admission`: realized,
  approximated or refused on a named axis) and "realize it" together, so the
  query and the realization cannot disagree. The tables are
  ``SN_REALIZERS`` (``orpheus.sn.boundary.realizer``),
  ``DIFFUSION_REALIZERS`` (:mod:`orpheus.diffusion.boundary_realizer`),
  ``CP_REALIZERS`` (``orpheus.cp.solver``), ``MOC_REALIZERS``
  (``orpheus.moc.geometry``) and ``MC_REALIZERS`` (``orpheus.mc.solver``). A
  table is keyed by exact type and is sealed once all its realizers have
  registered (the last line of the module, or of the registering block in cp
  and mc).

.. code-block:: python

   from orpheus.transport.boundary_conditions import (
       BoundaryConditions, WallCondition, WallDisplacement,
   )

   mixed = WallCondition.specular(0.5) + WallCondition.white(0.3)
   assert isinstance(mixed, WallCondition) and mixed.return_fraction == 0.8
   assert WallCondition.specular(0.0) == WallCondition.vacuum() == WallCondition.white(0.0)
   step = WallCondition.white(0.3) - WallCondition.specular(0.5)
   assert isinstance(step, WallDisplacement)        # outside the cone: not a wall
   try:
       BoundaryConditions({0: step})
   except TypeError:
       pass                                        # a displacement is unbindable

The package is rendered by the package-level ``automodule`` (the names of its
``__all__`` are indexed under ``orpheus.transport.boundary_conditions``), and
each of its modules by an ``automodule`` without members, so that the module
docstring, which holds that module's mathematics and its gotchas, is on the
page. The admission matrix and the realization are on
:doc:`/theory/foundations/boundary_conditions`.

.. automodule:: orpheus.transport.boundary_conditions
   :members:
   :show-inheritance:

.. automodule:: orpheus.transport.boundary_conditions.network

.. automodule:: orpheus.transport.boundary_conditions.inflow

.. automodule:: orpheus.transport.boundary_conditions.condition

.. automodule:: orpheus.transport.boundary_conditions.errors

.. automodule:: orpheus.transport.boundary_conditions.declared

.. automodule:: orpheus.transport.boundary_conditions.binding

.. automodule:: orpheus.transport.boundary_conditions.admission

.. automodule:: orpheus.transport.boundary_conditions.realization

The absorbing chain
-------------------

Which energy classes of a closed domain can never lose a neutron, decided
from declared data alone (the present mixtures and the binding): the
structural predicate behind every method's predicted loss kernel, and the
class's energy right and left vectors. Its consumers are the Fredholm
verdicts of :ref:`fredholm-posing-verdict`.

.. automodule:: orpheus.transport.absorbing_chain
   :members:

The reaction-rate functionals
-----------------------------

The §5.6 reaction-rate co-vector :math:`\langle\Sigma_x,\cdot\rangle` and
its volume-integrated companion. ``ReactionRateFunctional`` is the
per-cell density (fission's rank-1 row-factor; see :ref:`fission-as-dyad`);
``IntegratedReactionRate`` is the scalar total behind the SN
:math:`k`-eigenvalue (:ref:`integrated-reaction-rate-keff`).
``ReactionRateFunctional`` specialises the generic numerics
:class:`~orpheus.numerics.functional.InnerProductFunctional`;
``IntegratedReactionRate`` (its own module, above the operators) does not: it is the canonical contraction of the
integral co-vector pulled back through the multiplier of the cross section, a
:class:`~orpheus.numerics.space.Covector` cached as its ``covector``
attribute, with a member of the cross section's space
(:ref:`integrated-reaction-rate-covector`).

.. automodule:: orpheus.transport.reaction_rate_functional
   :members:
   :undoc-members:
   :show-inheritance:

.. automodule:: orpheus.transport.integrated_reaction_rate
   :members:
   :undoc-members:
   :show-inheritance:

The integral-kernel operators
-----------------------------

The §5.6 **Kernel** refinement and the two emission kernels carry rich
``.. math::`` docstrings written for in-prose cross-reference; their
mathematical narrative lives in the theory page rather than being
``automodule``-rendered here (matching the
:mod:`orpheus.numerics.operator` convention). Per-symbol API docstrings
are accessible via the standard import path.

* :class:`~orpheus.transport.operators.integral_kernel_operator.IntegralKernelOperator`
  — the §5.6 Kernel Protocol (a refinement of
  :class:`~orpheus.numerics.operator.LinearOperator` adding a ``kernel``
  member). See :ref:`integral-kernel-category`.
* :class:`~orpheus.transport.operators.isotropic_transfer.IsotropicFission`
  — the multigroup fission source :math:`F` in its **energy** binding,
  realized as the rank-1 dyad
  :math:`|\chi\rangle\langle\nu\Sigma_f| = \texttt{outer}(\chi,\,
  \mathrm{ReactionRateFunctional}(\nu\Sigma_f))` whose matvec routes
  through the production-rate functional (:ref:`fission-as-dyad`).  This
  is the class the S\ :sub:`N` k-outer, the 1-D diffusion solver and the
  infinite-medium solver all consume.
* :class:`~orpheus.transport.operators.fission.FissionOperator` — the
  same datum's **angular** binding: the harmonic frame's
  :math:`\ell = 0` conjugation of that dyad on a posed angular
  composite, built on the shared ``AngularLift`` base below.  Since CS4c
  step 4 its Euclidean transpose is factor reversal of the cached
  conjugated product, with no fission-side :math:`w`-arithmetic
  (:ref:`sn-fission-binding-adjoint`).  Since CS4c step 5 (#450) its
  exact constructor holds the
  :class:`~orpheus.transport.material_field.FissionMaterialField`, the
  two minted :math:`L = 0` faces and its two ends — and **derives** the
  energy binding (``F.isotropic_energy``) from that one datum rather
  than being handed it, so the two bindings cannot be wired
  inconsistently.
* :class:`~orpheus.transport.operators.transfer.TransferOperator` — the
  **collision-gain core**, and since #426 step 2 (2026-09-04) the one
  home of both gains' arithmetic: the angular binding
  :math:`T_c = \tfrac1W R\,\Lambda_c\,M` of a channel's Legendre
  transfer stack with its yield, exposing the
  :math:`R\circ\Lambda\circ M` spectral kernel (the spherical-harmonic
  eigenbasis of the zonal kernel, Funk–Hecke) plus the local :math:`P_0`
  fast path.  Since CS4c step 3 its exact constructor retains a
  per-material kernel FIELD, the two minted frame faces, and its two
  mandatory ends — no cross-section facade and no quadrature
  (:ref:`scattering-binding-cs4c`).  Since CS4c step 5 the
  :math:`\ell \ge 1` body is selected ONCE, at construction, from which
  end of the retained analysis face the domain's interior is: none when
  the bound datum carries no moment above :math:`\ell = 0`, the fused
  :math:`R\,\Lambda\,M` kernel on the angular end, the explicit typed
  grid path on the moment end (:ref:`cs4c-ends-select-the-body`).
* :class:`~orpheus.transport.operators.scattering.ScatteringOperator` and
  :class:`~orpheus.transport.operators.n2n.N2NOperator` — the two
  **terms** of the within-group algebra
  :math:`A = L + C - S - N_{2n} - B`, as thin ROLE subclasses of that
  core.  ⭐ **A role is two class constants and no code**: ``channel``
  (a ``ClassVar`` holding the
  :class:`~orpheus.transport.material_field.TransferMaterialField`
  constructor for its channel) and ``isotropic_binding`` (the P0 energy
  binding it lifts).  An AST gate
  (``tests/gates/transport/test_transfer_roles.py``) refuses **any** method on
  a role — no ``apply``, no ``apply_transpose``, no classmethod, no
  field — so the twin path the collapse removed cannot regrow one
  override at a time.  The tier-2 mint
  (:meth:`~orpheus.transport.operators.transfer.TransferOperator.from_solver_data`)
  and the exact constructor are both the CORE's, and read the role's
  two constants.  They differ in the **yield** :math:`y` alone —
  :math:`y_S = 1`, :math:`y_{2n} = 2`
  (:data:`~orpheus.transport.kernels.N2N_MULTIPLICITY`) — and
  ``N2N.apply(ψ) == 2·S'.apply(ψ)`` over the same stack is bit-exact.
  :math:`N_{2n}` was extracted from :math:`S` at CS4c step 3 because
  the channel's bundling (scattering-like vs production-like) is
  context-dependent and must not be decided at the operator level; the
  kernel tier names the mathematical OBJECT and the operator tier names
  the TERM (:ref:`sn-n2n-adjoint`).

  ⛔ Until 2026-09-04 :math:`N_{2n}` was described here as *"the
  isotropic lift of its own energy binding"*.  That was a truthful
  description of a :math:`P_0` MODEL imposed at this tier, and the
  model was a defect (ERR-082): the tape stores seven Legendre moments
  for MT=16, the same order as elastic.
* :class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`
  — the §5.7 collision operator :math:`C = M[\sigma_t]`, diagonal
  (pointwise) in every axis (:eq:`multiplication-operator-action`).

The lift — how a binding meets its carrier
------------------------------------------

Two modules landed at CS4c step 5 (2026-09-04) carrying the machinery
that makes *"each binding acts through the body its ends select"* a
structural fact rather than a convention.  Neither is
``automodule``-rendered here (the operator convention above); the theory
is at :ref:`cs4c-ends-select-the-body`.

* ``orpheus.transport.operators.lift`` — the family's ONLY two carrier
  parses and the composite-entry verb.  ``admit_composite(op, x,
  end=...)`` admits the :class:`~orpheus.transport.full_field.FullField`
  riding the bound end's interior space; ``admit_array`` admits the bare
  :class:`numpy.ndarray` of a plain end's shape; every other operand is a
  typed refusal naming the operator, both spaces, and the way out
  (``on_moment_domain()`` for a moment iterate, ``BulkLift`` for a
  composite fed to a plain binding).  ``lift_bulk_action`` is *a bulk
  action enters the composite by extension by zero on the trace*, spelled
  once for the whole family; ``embed_bulk_assembly`` is its assembly twin
  (index-identity on the bulk block of the flat ``[bulk C-ravel | trace]``
  layout, zero trace rows and columns).  ``lift_pointwise`` is the ONE
  spelling of *admit the composite on an end, act on its bulk block,
  extend by zero on the trace, emit the operand's role partner* that the
  multiplication operator and the angular lift both call (the elegance
  round of 2026-09-05; before it each spelled the four steps itself), and
  ``CompositeBound`` is the shared base of every operator bound on the
  composite.  ``BulkLift`` packages the lift as an operator, and is what
  the 1-D diffusion solver builds over its plain-bound energy bindings.
* ``orpheus.transport.operators.angular_lift`` — ``AngularLift``, the
  :math:`\ell = 0` lift :math:`R_0\,E\,M_0/W` of an ENERGY binding onto
  the angular composite, and the shared base of ``TransferOperator``
  (→ :math:`S`, :math:`N_{2n}`) and ``FissionOperator`` (ruling R-1:
  ``{S, N₂ₙ} | {F}`` share the base and differ by the datum, the energy
  binding they derive, and whether an :math:`\ell \ge 1` part exists).
  Its subclass contract is two members and no verbs — ``_bind_energy``,
  ``_frame_form`` (the ``data_ng`` accessor of the first landing retired
  with the review round: the eager ``isotropic_energy`` binding IS the
  energy-extent admission) — and its public surface is
  ``apply(FullField) -> FullField``, ``apply_transpose`` likewise, plus
  ``isotropic_energy`` (the derived middle factor every scalar consumer
  reads) and ``on_moment_domain()`` (the same datum and faces re-bound to
  consume the moment composite).  Its two END classes, ``AngularEnd`` and
  ``MomentEnd``, are exported beside it: *which end of the retained
  analysis face the domain interior is* — the construction-time selection
  of the body — and the ℓ ≥ 1 route map of ``TransferOperator`` is keyed
  on the end CLASS, never on a name.

The role pair — flux ↔ source/sink, declared once
-------------------------------------------------

``orpheus.transport.fields._bases`` gained two names at the same step,
and they are what let the lift verb above name a ROLE instead of a leaf:

* ``FieldRole`` — the two roles a transport field can play on one carrier
  space (``FLUX``, ``SOURCE_SINK``).  A flux is a state; a source/sink is
  a signed rate density.
* ``RolePair`` — the mixin that carries the partnership.  It is declared
  once per pair, on the source/sink leaf's class statement
  (``class AngularSourceSink(AngularField, flux=AngularFlux)``), and
  ``__init_subclass__`` registers BOTH directions into one shared
  mapping — so the map is a bijection by construction and a second
  source/sink naming an already-partnered flux is a :class:`TypeError` at
  import time.  Consumers: ``role_partner(role)`` (the leaf class playing
  a role on this carrier; asking for a leaf's own role returns that leaf),
  ``role()``, and ``into_role(role, values, space=...)`` — *"same space,
  same family fields, the other role's class"*, with the family fields
  carried across via :func:`dataclasses.fields`.

`[M]` 2026-09-04: **7** declared pairs; **16** carriers with no partner
(the 10 family/locus ABCs, the 5 residual leaves, and
``CrossSectionField``), for which asking raises a :class:`TypeError`
naming them.  The full roster and the reason the residual column is
outside the partnership are at :ref:`role-partner-declaration`.
