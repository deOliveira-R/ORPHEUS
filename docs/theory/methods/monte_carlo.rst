.. _theory-monte-carlo:

====================================
Monte Carlo Neutron Transport
====================================

.. contents:: Contents
   :local:
   :depth: 3


Key Facts
=========

**Read this before modifying the MC solver.**

- Power iteration MC: inactive cycles (source convergence) + active cycles (tallying)
- Woodcock delta-tracking: sample distance with :math:`\Sigma_{\max}`, reject with :math:`1 - \Sigma_t(r)/\Sigma_{\max}`
- Analog absorption: on absorption, weight × :math:`\nu\Sigma_f/\Sigma_a`, reborn from :math:`\chi`
- Russian roulette (w < threshold) and splitting (w > threshold) for population control
- keff estimator: :math:`k = \sum w_{\text{end}} / \sum w_{\text{start}}` per cycle
- Statistical: :math:`\sigma \sim 1/\sqrt{N_{\text{active}}}` (CLT). Use z-score for verification.
- Geometry: ``concentric_pin_cell`` (cylindrical) and ``slab_pin_cell``, two-dimensional ``Domain`` values on the pitch box with periodic BC
- **Gotcha**: 1G homogeneous has σ = 0 (all neutrons see identical XS) — not a useful test
- **Gotcha**: pitch formula is ``2 * r_outer``, NOT ``4 * area`` (ERR-017: 24% error + NaN)
- Direction sampling must be truly isotropic: ``cos(θ) = 1 - 2ξ``, ``φ = 2πξ`` (ERR-018)
- Weight ratio keff = ``sum(w_end) / sum(w_start)`` must equal cycle keff (consistency check)
- Verification uses :ref:`synthetic cross sections <synthetic-xs-library>`, not real nuclear data

.. admonition:: Conventions

   - Scattering matrix: :ref:`scattering-matrix-convention` — ``SigS[g_from, g_to]``
   - Multi-group balance: :eq:`mg-balance` in :ref:`theory-homogeneous`
   - Cross sections: :ref:`theory-cross-section-data`
   - Verification: :ref:`synthetic-xs-library` — regions A/B/C/D
   - Eigenvalue: stochastic :ref:`power iteration <power-iteration-algorithm>` (distinct from deterministic)


Overview
========

The Monte Carlo (MC) method solves the neutron transport equation by
**simulating individual neutron histories** stochastically.  Rather than
discretising the phase space (angle, energy, space) as deterministic methods
do, MC tracks particles through a geometry, sampling collision events from
probability distributions derived from the underlying cross sections.
The classical textbook treatment is :cite:`Lux1991`; a more recent pedagogical
overview aimed at reactor-physics practitioners is :cite:`Brown2005`.

ORPHEUS implements a **power iteration Monte Carlo** solver for the
:math:`k`-eigenvalue problem in a 2-D unit cell with periodic boundary
conditions.  Unlike the deterministic :ref:`power-iteration-algorithm`,
MC power iteration uses stochastic sampling of neutron histories rather
than matrix operations on discretised flux vectors.
The key algorithmic features are:

- **Woodcock delta-tracking** --- virtual-collision rejection that avoids
  distance-to-surface calculations, enabling simple geometry interfaces.
- **Analog absorption with fission weight adjustment** --- on absorption,
  the neutron weight is multiplied by :math:`\nu\Sigma_f / \Sigma_a` and
  reborn from the fission spectrum.
- **Russian roulette and splitting** --- population control to maintain
  a stable neutron count across power iteration cycles.
- **Batch statistics** --- the :math:`k`-effective is estimated from the
  cycle-to-cycle weight ratio with Central Limit Theorem uncertainty.

**Derivation sources.**  The analytical eigenvalues used for verification
are computed independently by the derivation scripts.  These are the
**source of truth** for all equations in this chapter:

- ``orpheus/derivations/continuous/cases/mc.py`` --- homogeneous eigenvalues from random walk
  probability (:func:`~orpheus.derivations.common.eigenvalue.kinf_homogeneous`),
  heterogeneous eigenvalues from CP cylinder reference
  (:func:`~orpheus.derivations.common.eigenvalue.kinf_from_cp`).
- ``orpheus/data/macro_xs/synthetic.py`` --- synthetic cross-section library
  (regions A/B/C/D in {1G, 2G, 4G}).

Every numerical value cited in this chapter was produced by these scripts.


Solver Architecture
====================

The MC solver is structured as a modular pipeline with five layers
(MT-20260406-008), following the same separation-of-concerns pattern as
the CP (:class:`CPMesh` → :class:`CPSolver` → :func:`solve_cp`) and
SN (:class:`SNProblem` → :class:`SNSolver` → :func:`solve_sn`) solvers.

.. code-block:: text

   StructuredMesh (edges, cell materials)  ← base geometry
       |
       v
   MCMesh (point-wise material_id_at)      ← augmented geometry
       |
       v
   Particle → Neutron                      ← per-particle state
       |
       v
   NeutronBank                             ← population management
       |
       v
   solve_monte_carlo()                     ← orchestrator
   ├── _precompute_xs()                       XS cache
   ├── for cycle:
   │   ├── _random_walk()                     transport kernel
   │   ├── _russian_roulette()                population control
   │   └── _split_heavy()                     population control
   └── MCResult


Layer 1: Geometry
------------------

The MC solver follows the same three-layer geometry pattern as CP and SN:

1. **Base geometry** --- a mesh of one axis, a
   :class:`~orpheus.mesh.structured.StructuredMesh` or a
   :class:`~orpheus.mesh.structured.Mesh1D` from a mesher: cell edges, the
   material of each cell and the coordinate system.

2. **Augmented geometry** --- :class:`MCMesh` holds the structured mesh (a
   ``Mesh1D`` handed to it is converted at construction) and adds
   the MC-specific **point-wise material lookup** needed by delta-tracking.

   - **Cartesian** --- ``x`` position mapped to cell index by
     ``RegionPartition.locate_point`` (a point on an interior edge belongs to
     the inner cell; see *The locator is the partition's point form* under
     Design Decisions).
   - **Cylindrical** --- radial distance
     :math:`r = \sqrt{(x - x_c)^2 + (y - y_c)^2}` from the cell centre,
     then mapped to cell index by the same ``RegionPartition.locate_point``
     (a point on a circle belongs to the inner annulus).

3. **Solver** --- :func:`solve_monte_carlo` receives a pin-cell
   :class:`~orpheus.geometry.domain.Domain` (from ``concentric_pin_cell`` or
   ``slab_pin_cell``) or an :class:`MCMesh`. The domain is admitted only as the periodic square cell :math:`[0, p]^2` of the
   Cartesian plane with a translation on each face (:meth:`~orpheus.geometry.domain.Domain.periodic_cell`); any other domain is refused.

**Design rationale (MT-20260406-001).**  Delta-tracking only needs the
material at the collision point --- no distance-to-surface calculation.
This makes the geometry interface minimal: the walk reads the pitch and the material id at a point, from a pin-cell
:class:`~orpheus.geometry.domain.Domain` (``Domain.material_at_point``) or from an :class:`MCMesh` (which reads its structured mesh).

**MCMesh vs standalone geometry classes.**  The standalone classes
predate the unified geometry module.  :class:`MCMesh` takes the meshed
bodies that CP and SN take (e.g.,
:meth:`~orpheus.geometry.domain.Domain.wigner_seitz_pin_cell`), enabling cross-method
comparisons on identical base geometry.  Verified:
``test_mc_properties.py::test_mcmesh_cylindrical_matches_concentric``
shows zero mismatches over 10,000 random sample points.


Layer 2: Particle Hierarchy
----------------------------

Each transported particle carries its own phase-space state.  The two-level
hierarchy separates particle-type-independent state (position, weight) from
neutron-specific state (energy group):

.. code-block:: python

   @dataclass
   class Particle:
       """Base class for transported particles."""
       x: float
       y: float
       weight: float
       alive: bool = True

   @dataclass
   class Neutron(Particle):
       """A neutron with discrete energy group."""
       group: int = 0

**Extensibility.**  Future gamma-ray transport would subclass
:class:`Particle` without ``group`` (photons may use continuous energy or
a different discretization).  The :class:`NeutronBank` and population
control functions operate on the particle arrays, so generalizing to a
``ParticleBank`` would require minimal changes.


Layer 3: NeutronBank
---------------------

:class:`NeutronBank` encapsulates the neutron population as **parallel
arrays** (``x``, ``y``, ``weight``, ``group``) with an integer ``n``
tracking the number of live particles.  This design balances two goals:

1. **Clean API** --- methods like :meth:`~NeutronBank.normalize_weights`,
   :meth:`~NeutronBank.compact`, :meth:`~NeutronBank.grow` replace inline
   array manipulation scattered throughout the solver.
2. **Performance** --- the inner transport loop accesses ``bank.x[i_n]``,
   ``bank.weight[i_n]`` directly (same speed as raw array indexing).
   Per-particle object creation is avoided in the hot path.

.. code-block:: python

   class NeutronBank:
       x: np.ndarray           # positions
       y: np.ndarray
       weight: np.ndarray      # statistical weights
       group: np.ndarray       # energy group indices
       n: int                  # number of live neutrons

       @classmethod
       def initialize(cls, n_neutrons, pitch, chi_cum, ng, rng): ...
       def normalize_weights(self, target): ...
       def save_start_weights(self) -> np.ndarray: ...
       def compact(self): ...           # remove dead (w=0) neutrons
       def grow(self, n_extra): ...     # extend arrays for splitting


Layer 4: Cross-Section Cache
------------------------------

:class:`_PrecomputedXS` groups data that is constant across cycles::

    @dataclass
    class _PrecomputedXS:
        sig_t_max: np.ndarray       # (ng,) majorant per group
        sig_s_dense: dict           # mat_id -> (ng, ng) dense P0 scattering
        chi_cum: np.ndarray         # cumulative fission spectrum
        ng: int
        eg: np.ndarray | None       # energy group boundaries; None for synthetic XS
        eg_mid: np.ndarray | None   # mid-group energies; None for synthetic XS
        du: np.ndarray | None       # lethargy widths; None for synthetic XS

The ``eg`` / ``eg_mid`` / ``du`` fields are optional because synthetic
verification mixtures (Sood-style abstract XS) carry no physical
energy grid. The :class:`MCResult` flux-per-lethargy diagnostic is
computed only when these fields are populated; otherwise it is
``None`` and the raw ``tally`` field carries the per-group
collision counts.

Built by :func:`_precompute_xs`, which:

- Computes the **majorant** :math:`\Sigma_{\text{maj},g} = \max_m
  \Sigma_{t,m,g}` (verified by ``test_majorant_computation``).
- Converts sparse ``SigS[0]`` to dense arrays (P0 isotropic scattering
  only).
- Builds the cumulative fission spectrum for group sampling.


Layer 5: Orchestrator
----------------------

:func:`solve_monte_carlo` is a ~60-line orchestrator that wires the
layers together:

.. code-block:: python

   def solve_monte_carlo(materials, params) -> MCResult:
       xs = _precompute_xs(materials)
       bank = NeutronBank.initialize(...)

       for i_cycle in range(total_cycles):
           bank.normalize_weights(params.n_neutrons)
           w0 = bank.save_start_weights()

           for i_n in range(bank.n):
               _random_walk(bank, i_n, geom, materials, xs, rng, tally)

           _russian_roulette(bank, w0, rng)
           bank.compact()
           _split_heavy(bank, rng)
           keff_cycle = bank.weight[:bank.n].sum() / w0.sum()
           # ... accumulate statistics ...

       return MCResult(...)

**Comparison with deterministic solvers.**  The deterministic solvers
(SN, CP, MoC, diffusion, homogeneous) drive the shared
:func:`~numerics.eigenvalue.power_iteration` loop through the
:class:`~numerics.eigenvalue.EigenvalueSolver` protocol (five methods:
``initial_flux_distribution``, ``compute_fission_source``,
``solve_fixed_source``, ``compute_keff``, ``converged``).  Since #259 the
protocol's ``compute_keff`` member is the **unified balance-law
estimator** — fission production over net removal,

.. math::

   k \;=\; \frac{\text{fission production}}
                {\text{absorption} \;+\; \text{leakage} \;-\;
                 (n,2n)\ \text{emission}},

the eigenvalue of the fixed-source map that scales only fission by
:math:`1/k` (derived in :ref:`sn-keff-estimator` in
:doc:`/theory/methods/sn/solver`).

The MC solver (:mod:`orpheus.mc`) has **no** ``compute_keff`` member and
does not implement this deterministic protocol: its
:math:`k_{\text{eff}}` emerges **stochastically** from the cycle-to-cycle
weight ratio :math:`k_{\text{cycle}} = \sum w_{\text{end}} / \sum
w_{\text{start}}` (the pseudocode above), and the orchestrator runs its
own cycle loop with population control (roulette, splitting) that has no
deterministic analogue.  The two estimate the **same** neutron-balance
eigenvalue: the deterministic ``compute_keff`` assembles it term by term
from reaction-rate integrals, while the MC weight ratio tallies it in
expectation (at criticality, production balances net removal).  Were an
MC k-eigenvalue mode ever to expose ``compute_keff`` for cross-
comparison, it would report that *same* unified balance from its
collision-estimator tallies — the protocol contract such a mode *would*
implement, not a member the MC solver carries today.


.. _mc-geometry-mismatch:

Geometry Mismatch: Square Cell vs Wigner-Seitz Cylinder (ERR-017)
------------------------------------------------------------------

When comparing MC (square cell, periodic BCs) against CP (Wigner-Seitz
cylinder, white BCs), the cell areas must match:

.. math::
   :label: ws-pitch

   p^2 = \pi R_{\text{cell}}^2
   \quad \Longrightarrow \quad
   p = R_{\text{cell}} \sqrt{\pi}


.. implements:: ws-pitch
   :by: orpheus.geometry.domain.Domain.wigner_seitz_pin_cell

   **Implemented by** 2 sites. Every symbol that executes this
   equation's arithmetic is declared, not only the canonical one: a
   test is adjudicated against the transcription it actually ran, so
   declaring a single site would refute the tests that exercise the
   others.

.. implements:: ws-pitch
   :by: orpheus.mc.solver.default_concentric_pin_cell

This is the convention used by :meth:`~orpheus.geometry.domain.Domain.wigner_seitz_pin_cell`
(``r_cell = pitch / sqrt(pi)``).

**ERR-017 investigation history.**  The pre-existing heterogeneous tests
used the formula ``pitch = r_cell * sqrt(pi) * 2``, which gives **four
times** the correct cell area.  The extra area was all moderator, which:

- For 1G 2-region: :math:`k_{\text{MC}} = 0.757` vs
  :math:`k_{\text{ref}} = 0.990` (24% systematic error).
- For 2G 2-region: the neutron population collapsed to zero (NaN) because
  the subcritical system with 4× moderator could not sustain 200
  neutrons/cycle.

**How it hid.**  All homogeneous tests passed (single material --- pitch
is irrelevant).  The heterogeneous tests were marked ``@pytest.mark.slow``
and may not have been run regularly.  The NaN z-scores failed the
``< 5.0`` assertion without indicating the error direction.

**Fix.**  Corrected to ``pitch = r_cell * sqrt(pi)``.  Even with matched
areas, the square corners contain extra moderator not present in the
circle, introducing a ~3--6% systematic bias.  The heterogeneous test
tolerance accounts for this:

.. math::
   :label: hetero-tolerance

   |k_{\text{MC}} - k_{\text{ref}}|
   < 5\sigma_{\text{MC}} + 0.06 \, k_{\text{ref}}


.. no-implementation:: hetero-tolerance
   :kind: definition

   **Nothing implements this** — it fixes the tolerance a heterogeneous
   comparison is judged against, and its only sites in the tree are
   inside the test that also claims it. Declaring those would make the
   claim adjudicate against itself: a vacuous green, which is worse
   than an honest gap.

**Lesson (meta-lesson 8):**  When constructing geometry for cross-method
comparison, verify the cell area/volume matches between the two methods.
A factor-of-2 in a linear dimension is a factor-of-4 in area --- large
enough to change supercritical to subcritical.


The Monte Carlo Random Walk
============================

The random walk is the heart of the MC solver.  Each neutron undergoes a
sequence of free flights and collisions until it is absorbed.  The
implementation in :func:`solve_monte_carlo` (the power-iteration cycle loop at lines 589--623 of
``orpheus/mc/solver.py``) is annotated below.


Free-Flight Distance (Delta-Tracking)
--------------------------------------

Standard Monte Carlo tracks a neutron to the nearest material boundary,
then samples a collision within the current region.  **Woodcock
delta-tracking** :cite:`Woodcock1965` eliminates the distance-to-surface
calculation by introducing a fictitious **majorant** cross section:

.. math::
   :label: majorant

   \Sigma_{\text{maj},g} = \max_m \Sigma_{t,m,g}


.. implements:: majorant
   :by: orpheus.mc.solver._precompute_xs

   **Implemented by** the one site in the tree that executes this
   equation's arithmetic.

where the maximum is over all materials :math:`m` for energy group
:math:`g`.  In the code::

    sig_t_max = np.zeros(ng)
    for mix in materials.values():
        sig_t_max = np.maximum(sig_t_max, mix.SigT)

Verified by ``test_mc_properties.py::test_majorant_computation``:
for 2G materials A (:math:`\Sigma_t = [0.50, 1.00]`) and B
(:math:`\Sigma_t = [0.60, 2.00]`), the majorant is :math:`[0.60, 2.00]`.

The free-flight distance is sampled from an exponential distribution with
rate :math:`\Sigma_{\text{maj},g}`:

.. math::
   :label: free-flight

   s = -\frac{\ln \xi}{\Sigma_{\text{maj},g}},
   \qquad \xi \sim U(0,1)


.. implements:: free-flight
   :by: orpheus.mc.solver._random_walk

   **Implemented by** the one site in the tree that executes this
   equation's arithmetic.

This gives :math:`E[s] = 1/\Sigma_{\text{maj},g}` and
:math:`\text{Var}[s] = 1/\Sigma_{\text{maj},g}^2`.  Both moments are
verified by ``test_mc_gaps.py::test_free_path_exponential``.

In the code::

    free_path = -np.log(rng.random()) / sig_t_max[ig]

Delta-Tracking Equivalence Proof
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

**Claim:**  Sampling free flights from the majorant and rejecting virtual
collisions recovers the correct transport kernel.

**Proof.**  Decompose the total cross section at each point as real +
virtual:

.. math::
   :label: decompose

   \Sigma_{\text{maj},g}
   = \Sigma_{t,g}(\mathbf{r}) + \Sigma_{\text{virtual},g}(\mathbf{r})


.. implements:: decompose
   :by: orpheus.mc.solver._random_walk

   **Implemented by** the one site in the tree that executes this
   equation's arithmetic.

The probability of a neutron at :math:`\mathbf{r}_0` reaching distance
:math:`s` without any (real or virtual) collision is:

.. math::
   :label: majorant-no-collision

   P(\text{no collision up to } s)
   = e^{-\Sigma_{\text{maj},g} \, s}

.. (vv-status rationale) derivation step: the majorant free-flight survival
.. function, the same exponential the free-flight sampler draws from. Its
.. rate is pinned by ``tests/gates/mc/test_gaps.py::test_free_path_exponential``
.. (mean/variance of the sampled path length, the wired ``free-flight``
.. label); the delta-tracking pdf it composes into is
.. :eq:`delta-tracking-collision-pdf`.
.. vv-status: majorant-no-collision documented

At each collision site :math:`\mathbf{r}_0 + s\hat{\Omega}`, the collision
is real with probability:

.. math::
   :label: majorant-real-collision

   P(\text{real} | \text{collision at } s)
   = \frac{\Sigma_{t,g}(\mathbf{r}_0 + s\hat{\Omega})}{\Sigma_{\text{maj},g}}

.. (vv-status rationale) derivation step: the accept (real) probability at a
.. sampled collision, the complement of the wired
.. :eq:`virtual-collision-probability` (``P_real = 1 - P_virtual``). Its
.. complement is explicitly asserted in
.. ``tests/gates/mc/test_properties.py::test_delta_tracking_virtual_probability``.
.. vv-status: majorant-real-collision documented

The joint probability of first real collision at distance :math:`s` is:

.. math::
   :label: delta-tracking-collision-pdf

   p(s) \, ds
   = \Sigma_{\text{maj},g} \, e^{-\Sigma_{\text{maj},g} \, s}
     \cdot \frac{\Sigma_{t,g}(\mathbf{r}(s))}{\Sigma_{\text{maj},g}} \, ds
   = \Sigma_{t,g}(\mathbf{r}(s)) \, e^{-\Sigma_{\text{maj},g} \, s} \, ds

.. (vv-status rationale) derivation terminal: the delta-tracking equivalence
.. identity, the algebraic product of the two documented component
.. probabilities (:eq:`majorant-no-collision` and
.. :eq:`majorant-real-collision`). Its two factors are pinned by the
.. free-flight and virtual-probability gates, and the direction-preservation
.. it relies on by ``test_virtual_collision_preserves_direction``; the
.. equivalence is exercised end-to-end by the heterogeneous MC suite.
.. vv-status: delta-tracking-collision-pdf documented

For a homogeneous medium (:math:`\Sigma_{t,g}` constant along the path),
this simplifies to the familiar exponential attenuation
:math:`\Sigma_t e^{-\Sigma_t s}` since the virtual collisions (which
preserve direction and continue the flight) effectively reduce the rate
from :math:`\Sigma_{\text{maj}}` to :math:`\Sigma_t`.

**Key property:**  Virtual collisions preserve the flight direction.  This
is essential --- if direction were resampled on virtual collisions, the
path would become a random walk instead of a straight line, and the
exponential attenuation would be violated.  Verified by
``test_mc_gaps.py::test_virtual_collision_preserves_direction``.

In the code::

    # Virtual or real collision?
    if sig_v / sig_t_max[ig] >= rng.random():
        virtual_collision = True    # direction unchanged
    else:
        virtual_collision = False   # process real collision

The virtual collision probability at the collision site is:

.. math::
   :label: virtual-collision-probability

   P_{\text{virtual}} = \frac{\Sigma_{\text{maj},g} - \Sigma_{t,g}}
                              {\Sigma_{\text{maj},g}}


.. implements:: virtual-collision-probability
   :by: orpheus.mc.solver._random_walk

   **Implemented by** the one site in the tree that executes this
   equation's arithmetic.

Verified by ``test_mc_properties.py::test_delta_tracking_virtual_probability``
and ``test_mc_properties.py::test_delta_tracking_homogeneous_no_virtual``
(homogeneous medium → zero virtual collisions).

**Efficiency.**  The virtual collision fraction in material :math:`m` is
:math:`1 - \Sigma_{t,m,g}/\Sigma_{\text{maj},g}`.  For the 2G library
with materials A and B: in the fast group, B has
:math:`\Sigma_t = 0.60 = \Sigma_{\text{maj}}` (0% virtual), while A has
:math:`\Sigma_t = 0.50` (17% virtual).  In the thermal group, A has
:math:`\Sigma_t = 1.00` (50% virtual).  High virtual rates waste
computation; see MT-20260403-006.


Direction Sampling
------------------

At each **real** collision that results in scattering, a new flight
direction is sampled.  The solver uses a 2-D projection:

.. math::
   :label: direction-sampling

   \theta &= \pi \, \xi_1, \qquad
   \phi = 2\pi \, \xi_2 \\
   \Omega_x &= \sin\theta \, \cos\phi, \qquad
   \Omega_y = \sin\theta \, \sin\phi


.. implements:: direction-sampling
   :by: orpheus.mc.solver._random_walk

   **Implemented by** the one site in the tree that executes this
   equation's arithmetic.

where :math:`\xi_1, \xi_2 \sim U(0,1)`.  In the code::

    theta = np.pi * rng.random()
    phi = 2.0 * np.pi * rng.random()
    dir_x = np.sin(theta) * np.cos(phi)
    dir_y = np.sin(theta) * np.sin(phi)

.. _mc-direction-sampling-err018:

Direction Sampling Limitation (ERR-018)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

**This is NOT isotropic sampling on the unit sphere.**  True isotropic
sampling requires :math:`\theta = \arccos(1 - 2\xi_1)` to account for the
solid-angle Jacobian :math:`\sin\theta \, d\theta \, d\phi`.

**Mathematical analysis.**  For uniform :math:`\theta`:

.. math::

   E[\sin^2\theta]
   = \frac{1}{\pi} \int_0^{\pi} \sin^2\theta \, d\theta
   = \frac{1}{2}

For true isotropic sampling:

.. math::

   E[\sin^2\theta]_{\text{iso}}
   = \frac{1}{2} \int_0^{\pi} \sin^3\theta \, d\theta
   = \frac{2}{3}

Therefore:

.. math::

   E[\Omega_x^2]
   = E[\sin^2\theta] \cdot E[\cos^2\phi]
   = \frac{1}{2} \cdot \frac{1}{2}
   = \frac{1}{4}
   \qquad\text{(uniform } \theta\text{)}

vs :math:`1/3` for isotropic.  The uniform-:math:`\theta` formula
shortens the average 2-D step length by :math:`\sqrt{1/4} / \sqrt{1/3}
= \sqrt{3/4} \approx 0.87`, i.e., ~13% shorter.

**Why it's retained.**  The formula matches the original MATLAB
``monteCarloPWR.m``.  Since the solver tracks only the 2-D projection
:math:`(\Omega_x, \Omega_y)` and uses periodic BCs on a square cell,
the non-isotropic sampling changes the effective mean free path but does
not invalidate the eigenvalue --- the bias is absorbed into the geometry
scaling.  Fixing would break MATLAB compatibility and require
re-establishing all reference values (MT-20260406-006).

Verified by ``test_mc_properties.py::test_direction_sampling``:
:math:`E[\Omega_x^2] = 0.25 \pm z < 5`.


Periodic Boundary Conditions
-----------------------------

The MC solver realizes its faces through the realizer table
:data:`~orpheus.mc.solver.MC_REALIZERS`.  The geometry carries a role on
each face (a deck, or an integer tag); the conditions bound to tags are
declared as the keyword ``boundary_conditions`` of :class:`MCMesh`, joined
to the faces by :func:`~orpheus.transport.boundary_conditions.bind` and
realized by the shared body
:func:`~orpheus.transport.method.realize_boundary`.  The one thing the
table realizes is the periodic wrap, a ``TranslationDeck()`` on each face
of a slab (``Realized``, the pitch is not compared with the extent,
#655).  On a solid cylinder MC samples a periodic equal-area square
lattice cell (a torus wrap) that no one-dimensional declaration describes,
so a specular wall declared there is ``Refused(TOPOLOGY, #547)`` at every
weight; every other wall and a mirror deck are ``Refused(PLUMBING,
#654)``.  A hollow cylinder is refused at :class:`MCMesh` construction,
whose cavity MC's material lookup would fill with the innermost material,
and so is a mesh that is neither Cartesian nor cylindrical, before any
condition is read.  The table of what each method reads is
:ref:`hollow-inner-law`.

The unit cell is a square of side length :math:`p` (``pitch``).  When a
neutron exits the cell, its position wraps via the modulo operation:

.. math::
   :label: periodic-bc

   x \leftarrow x \bmod p, \qquad y \leftarrow y \bmod p


.. implements:: periodic-bc
   :by: orpheus.mc.solver.MCDecks.realize

   **Implemented by** 2 sites. Every symbol that executes this
   equation's arithmetic is declared, not only the canonical one: a
   test is adjudicated against the transcription it actually ran, so
   declaring a single site would refute the tests that exercise the
   others.

.. implements:: periodic-bc
   :by: orpheus.mc.solver._random_walk

In the code::

    nx_ = nx_ % pitch
    ny_ = ny_ % pitch

Python's modulo returns non-negative for positive ``pitch``.  Verified by
``test_mc_properties.py::test_periodic_bc_wrapping`` with edge cases
including negative positions and exact-boundary positions.


Collision Physics
==================

At each **real** collision site, three outcomes are possible: ordinary
scattering, an (n,2n) reaction, or absorption.  The reaction is sampled
from the full branching ratio

.. math::
   :label: branching

   P(\text{scatter}) = \frac{\Sigma_{s,g}}{\Sigma_{t,g}}, \quad
   P(\text{(n,2n)}) = \frac{\Sigma_{2n,g}}{\Sigma_{t,g}}, \quad
   P(\text{absorb}) = \frac{\Sigma_{a,g}}{\Sigma_{t,g}}


.. implements:: branching
   :by: orpheus.mc.solver._precompute_xs

   **Implemented by** 2 sites. Every symbol that executes this
   equation's arithmetic is declared, not only the canonical one: a
   test is adjudicated against the transcription it actually ran, so
   declaring a single site would refute the tests that exercise the
   others.

.. implements:: branching
   :by: orpheus.mc.solver._random_walk

where :math:`\Sigma_{a,g} = \Sigma_{f,g} + \Sigma_{c,g} + \Sigma_{L,g}`
and :math:`\Sigma_{2n,g} = \sum_{g'} \Sigma_{2n}(g \to g')`.  The real
total is the sum of the three terms::

    sig_a = mat.SigF[ig] + mat.SigC[ig] + mat.SigL[ig]
    sig_s_row = sig_s_dense[mat_id][ig, :]
    sig_s_sum = sig_s_row.sum()
    sig_2n_row = sig_2n_dense[mat_id][ig, :]
    sig_2n_sum = sig_2n_row.sum()
    sig_t = sig_a + sig_s_sum + sig_2n_sum

Note the project convention (:mod:`orpheus.data.macro_xs.mixture`)
stores :math:`\Sigma_T` with :math:`\Sigma_{2n}` counted **once**, so
the majorant seeded from ``mix.SigT`` needs no ``2·`` factor.  The
doubled-neutron nature of (n,2n) is handled inside the collision branch
below (**weight doubling**, not majorant inflation).

Verified by ``test_mc_properties.py::test_scattering_branching_ratio``:
for region A (1G), :math:`P(\text{scatter}) = 0.5/1.0 = 0.5`, confirmed
by 100k samples.  XS consistency (:math:`\Sigma_t = \Sigma_a + \Sigma_s
+ \Sigma_{2n}`) verified for all 12 materials by
``test_mc_gaps.py::test_xs_consistency_in_solver``.

The three-way branch is sampled by a single scaled uniform::

    r = rng.random() * sig_t
    if r < sig_s_sum:
        # ordinary downscatter — sample exit from Sig_s row
        ...
    elif r < sig_s_sum + sig_2n_sum:
        # (n,2n): analog weight doubling, exit from Sig_2n row
        w *= 2.0
        ...
    else:
        # absorption / fission
        ...

The **weight doubling** convention (``w *= 2.0``) represents the two
emitted neutrons of an (n,2n) reaction without spawning a second
particle: one sample of a reaction whose rate is :math:`\Sigma_{2n}\phi`
already carries weight two, so the total expected source into any exit
group :math:`g'` is :math:`2\,\Sigma_{2n}(g \to g')\phi_g`, matching the
CP/SN treatment (:ref:`theory-collision-probability`, anti-ERR-015).
This is documented as **ERR-023** in ``docs/theory/verification/error_catalog.rst`` and
pinned by
``tests/gates/mc/test_gaps.py::test_mc_n2n_keff_matches_analytical``.

**Cross-section preprocessing.**  The solver precomputes dense scattering
rows for all materials::

    sig_s_dense = {}
    for mat_id, mix in materials.items():
        rows = np.array(mix.SigS[0].todense())  # (ng, ng)
        sig_s_dense[mat_id] = rows

The ``SigS[0]`` index selects the **isotropic (P0) scattering matrix**.
Higher-order anisotropy (P1, etc.) is not used by the MC solver.  The
``todense()`` conversion is necessary because the source storage is sparse
(:class:`scipy.sparse.csr_matrix`).


Scattering: Group Transfer
--------------------------

On scattering, the outgoing energy group :math:`g'` is sampled from the
cumulative distribution of the scattering row:

.. math::
   :label: scattering-cdf

   P(g' \le G \mid \text{scatter from } g)
   = \frac{\sum_{g'=0}^{G} \Sigma_{s,g \to g'}}
          {\sum_{g'} \Sigma_{s,g \to g'}}


.. implements:: scattering-cdf
   :by: orpheus.mc.solver._precompute_xs

   **Implemented by** 2 sites. Every symbol that executes this
   equation's arithmetic is declared, not only the canonical one: a
   test is adjudicated against the transcription it actually ran, so
   declaring a single site would refute the tests that exercise the
   others.

.. implements:: scattering-cdf
   :by: orpheus.mc.solver._random_walk

In the code::

    cum_s = np.cumsum(sig_s_row)
    ig = np.searchsorted(cum_s, rng.random() * sig_s_sum)
    ig = min(ig, ng - 1)

.. note::

   **Convention (anti-ERR-002):**  The code uses ``sig_s_dense[mat_id][ig, :]``
   which is **row** ``ig`` of the scattering matrix.  The codebase convention
   is :math:`\Sigma_s[\text{from}, \text{to}]`, so row ``ig`` gives transfer
   *from* group ``ig`` to all groups.

   For an asymmetric 2G matrix with zero upscatter
   (:math:`\Sigma_s[1,0] = 0`), a neutron in group 1 can only scatter to
   group 1.  If the code used the column (transpose), upscatter would appear.
   Verified by ``test_mc_properties.py::test_scattering_convention_no_upscatter``:
   10,000 samples from group 1, zero upscatter events.

   Scattering fractions verified by ``test_mc_properties.py::test_scattering_cdf_sampling``:
   for region A (2G), the expected fast-to-fast fraction is
   :math:`0.38/0.48 = 79.2\%`, confirmed by 100k samples within :math:`z < 5`.


Absorption: Fission Weight Adjustment
--------------------------------------

On absorption, rather than killing the neutron and sampling a new fission
site, the solver uses **analog absorption with weight adjustment**.  The
neutron's weight is multiplied by the expected number of fission neutrons
per absorption:

.. math::
   :label: fission-weight

   w \leftarrow w \cdot \frac{\nu\Sigma_{f,g}}{\Sigma_{a,g}}


.. implements:: fission-weight
   :by: orpheus.mc.solver._random_walk

   **Implemented by** the one site in the tree that executes this
   equation's arithmetic.

In the code::

    sig_p = mat.SigP[ig]           # = nu * Sigma_f
    sig_a = mat.SigF[ig] + mat.SigC[ig] + mat.SigL[ig]
    w *= sig_p / sig_a

**1-group derivation from random walk probability.**  Consider a neutron
undergoing a random walk in a homogeneous 1G infinite medium.  At each
collision:

1. The neutron scatters with probability :math:`c = \Sigma_s / \Sigma_t`.
2. After :math:`n` scattering events, it is absorbed with probability
   :math:`(1-c)`.
3. On absorption, it produces :math:`\nu\Sigma_f / \Sigma_a` fission
   neutrons.

The probability of reaching the :math:`n`-th collision is :math:`c^n`.
The expected multiplication per generation is:

.. math::
   :label: mc-analog-multiplication

   k = (1-c) \cdot \frac{\nu\Sigma_f}{\Sigma_a} \cdot \sum_{n=0}^{\infty} c^n
     = (1-c) \cdot \frac{\nu\Sigma_f}{\Sigma_a} \cdot \frac{1}{1-c}
     = \frac{\nu\Sigma_f}{\Sigma_a}

.. (vv-status rationale) definition: a pedagogical random-walk derivation of
.. the 1-group infinite-medium multiplication identity ``k = nuSigf/Siga``
.. (flux-shape-independent, vv-principles anti-pattern #3 — NOT a solver
.. claim). The numerical value is produced by ``kinf_homogeneous`` and the
.. fission-weight factor it derives is verified by
.. ``tests/gates/mc/test_properties.py::test_fission_weight_adjustment`` (the wired
.. ``fission-weight`` label).
.. vv-status: mc-analog-multiplication documented

This is exact for 1G and equals the weight factor applied at each
absorption.  For region A (1G): :math:`\Sigma_a = 0.2 + 0.3 = 0.5`,
:math:`\nu\Sigma_f = 2.5 \times 0.3 = 0.75`, so :math:`k = 1.5`.
The numerical value is produced by ``orpheus/derivations/continuous/cases/mc.py`` via
:func:`~orpheus.derivations.common.eigenvalue.kinf_homogeneous`; the derivation above
is presented for pedagogical context.

Verified by ``test_mc_properties.py::test_fission_weight_adjustment``
(hand-calculated weight factor = 1.5) and
``test_mc_properties.py::test_1g_homogeneous_deterministic``
(:math:`\sigma = 0` because every neutron sees identical XS).

**Non-fissile materials.**  When :math:`\nu\Sigma_f = 0` (materials B, C,
D), the weight goes to zero: :math:`w \leftarrow 0`.  Russian roulette
then terminates the neutron.  Verified by
``test_mc_properties.py::test_fission_weight_non_fissile`` and
``test_mc_gaps.py::test_absorption_nonfissile_zeroes_weight``.

**Fission spectrum resampling.**  After weight adjustment, the neutron is
reborn in a new energy group from the fission spectrum CDF:

.. math::
   :label: chi-sampling

   g_{\text{new}} = \text{searchsorted}\!\bigl(
     \text{cumsum}(\chi), \, \xi \bigr),
   \qquad \xi \sim U(0,1)


.. implements:: chi-sampling
   :by: orpheus.mc.solver.NeutronBank.initialize

   **Implemented by** 3 sites. Every symbol that executes this
   equation's arithmetic is declared, not only the canonical one: a
   test is adjudicated against the transcription it actually ran, so
   declaring a single site would refute the tests that exercise the
   others.

.. implements:: chi-sampling
   :by: orpheus.mc.solver._precompute_xs

.. implements:: chi-sampling
   :by: orpheus.mc.solver._random_walk

For 4G region A: :math:`\chi = [0.60, 0.35, 0.05, 0.00]`.  Verified by
``test_mc_properties.py::test_chi_spectrum_sampling``: 100k samples match
expected group fractions within :math:`z < 5` per group.  Group 3 gets
exactly zero samples.

**Limitation:** The fission spectrum :math:`\chi` is taken from a single
material (``_any_mat``), not the material at the absorption site.  For
heterogeneous problems with different :math:`\chi` vectors, this is a
simplification.  All test materials use the same :math:`\chi`.


Population Control
===================

Russian Roulette
-----------------

After a complete random walk (free flights until absorption), neutrons with
reduced weight are subjected to Russian roulette.

.. math::
   :label: roulette-prob

   P_{\text{kill}} = 1 - \frac{w}{w_0}


.. implements:: roulette-prob
   :by: orpheus.mc.solver.NeutronBank.save_start_weights

   **Implemented by** 2 sites. Every symbol that executes this
   equation's arithmetic is declared, not only the canonical one: a
   test is adjudicated against the transcription it actually ran, so
   declaring a single site would refute the tests that exercise the
   others.

.. implements:: roulette-prob
   :by: orpheus.mc.solver._russian_roulette

where :math:`w` is the post-walk weight and :math:`w_0` is the weight at
cycle start.  The outcome is:

.. math::
   :label: roulette-restore

   w_{\text{after}} = \begin{cases}
   0   & \text{with probability } P_{\text{kill}} \\
   w_0 & \text{with probability } 1 - P_{\text{kill}}
   \end{cases}


.. implements:: roulette-restore
   :by: orpheus.mc.solver._russian_roulette

   **Implemented by** the one site in the tree that executes this
   equation's arithmetic.

In the code::

    terminate_p = 1.0 - weight[i_n] / weight0[i_n]
    if terminate_p >= rng.random():
        weight[i_n] = 0.0
    elif terminate_p > 0:
        weight[i_n] = weight0[i_n]

Weight Conservation Proof
~~~~~~~~~~~~~~~~~~~~~~~~~~

The expected weight after roulette equals the weight before:

.. math::
   :label: roulette-conservation

   E[w_{\text{after}}]
   = (1 - P_{\text{kill}}) \cdot w_0 + P_{\text{kill}} \cdot 0
   = \frac{w}{w_0} \cdot w_0
   = w
   = w_{\text{before}}


.. implements:: roulette-conservation
   :by: orpheus.mc.solver._russian_roulette

   **Implemented by** the one site in the tree that executes this
   equation's arithmetic.

Verified statistically by
``test_mc_properties.py::test_roulette_weight_conservation`` (100k neutrons
with :math:`w/w_0 = 0.3`, mean weight after roulette matches :math:`0.3`
within :math:`z < 5`) and by
``test_mc_properties.py::test_roulette_restore_weight`` (surviving neutrons
have weight exactly :math:`w_0`).

**Supercritical edge case.**  When :math:`w > w_0` (fission weight
adjustment in supercritical system, e.g., :math:`\nu\Sigma_f/\Sigma_a =
1.5`), then :math:`P_{\text{kill}} = 1 - w/w_0 < 0`.  The ``terminate_p
>= rng.random()`` condition is never true (rng returns :math:`[0,1)`), and
``terminate_p > 0`` is also false, so the weight is **unchanged** at
:math:`w`.  This is correct --- supercritical neutrons should not be
rouletted.  Verified by
``test_mc_gaps.py::test_roulette_supercritical_preserves_weight``.


Splitting
---------

Neutrons with weight :math:`w > 1` are split into :math:`N` copies, each
with weight :math:`w/N`.  The number of copies is:

.. math::
   :label: splitting

   N = \begin{cases}
   \lfloor w \rfloor + 1 & \text{with probability } w - \lfloor w \rfloor \\
   \lfloor w \rfloor     & \text{with probability }
                           \lfloor w \rfloor + 1 - w
   \end{cases}


.. implements:: splitting
   :by: orpheus.mc.solver._split_heavy

   **Implemented by** the one site in the tree that executes this
   equation's arithmetic.

Splitting Weight Conservation Proof
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

**Exact conservation:**  Each copy gets weight :math:`w/N`, so total
weight = :math:`N \cdot (w/N) = w`.  No stochastic noise.

**Expected copies:**  The stochastic rounding gives:

.. math::

   E[N] = \lfloor w \rfloor \cdot (1 - (w - \lfloor w \rfloor))
        + (\lfloor w \rfloor + 1) \cdot (w - \lfloor w \rfloor)

Let :math:`f = w - \lfloor w \rfloor` and :math:`n = \lfloor w \rfloor`:

.. math::
   :label: splitting-weight-conservation

   E[N] = n(1-f) + (n+1)f = n + f = w


.. implements:: splitting-weight-conservation
   :by: orpheus.mc.solver._split_heavy

   **Implemented by** the one site in the tree that executes this
   equation's arithmetic.

So :math:`E[N] = w`, and total weight per copy is :math:`w/N`, meaning
the expected number of particles times weight per particle equals :math:`w`.

Verified by ``test_mc_properties.py::test_splitting_weight_conservation``
(exact total weight) and ``test_mc_gaps.py::test_splitting_copy_count``
(statistical: :math:`P(N=4) = 0.7` for :math:`w = 3.7`).


Eigenvalue Estimation
======================

keff from Weight Ratio
-----------------------

The :math:`k`-effective for each cycle is estimated as:

.. math::
   :label: keff-cycle

   k_{\text{cycle}} = \frac{\sum_{n} w_n^{\text{end}}}{\sum_{n} w_n^{0}}


.. implements:: keff-cycle
   :by: orpheus.mc.solver.NeutronBank.normalize_weights

   **Implemented by** 3 sites. Every symbol that executes this
   equation's arithmetic is declared, not only the canonical one: a
   test is adjudicated against the transcription it actually ran, so
   declaring a single site would refute the tests that exercise the
   others.

.. implements:: keff-cycle
   :by: orpheus.mc.solver.NeutronBank.save_start_weights

.. implements:: keff-cycle
   :by: orpheus.mc.solver.solve_monte_carlo

where :math:`w_n^{0}` are the normalised starting weights and
:math:`w_n^{\text{end}}` are the weights after the random walk, roulette,
and splitting.  In the code::

    keff_cycle = weight[:n_neutrons].sum() / weight0.sum()

Verified by ``test_mc_gaps.py::test_keff_cycle_estimator``:
:math:`[1.5, 0.0, 1.2, 0.8, 2.0] / [1,1,1,1,1] = 5.5/5.0 = 1.1`.

**Weight normalisation.**  At the start of each cycle, weights are
rescaled so that :math:`\sum w_n = N_{\text{source}}`::

    total_weight = weight[:n_neutrons].sum()
    weight[:n_neutrons] *= params.n_neutrons / total_weight

Verified by ``test_mc_gaps.py::test_weight_normalization_consistency``.


Batch Statistics
----------------

The final :math:`k`-effective is the **cumulative mean** of
:math:`M` active cycle values:

.. math::
   :label: keff-mean

   \bar{k}_M = \frac{1}{M} \sum_{m=1}^{M} k_m


.. implements:: keff-mean
   :by: orpheus.mc.solver.solve_monte_carlo

   **Implemented by** the one site in the tree that executes this
   equation's arithmetic.

The standard deviation of the mean:

.. math::
   :label: sigma-keff

   \sigma_M = \sqrt{\frac{1}{M(M-1)} \sum_{m=1}^{M} (k_m - \bar{k}_M)^2}


.. implements:: sigma-keff
   :by: orpheus.mc.solver.solve_monte_carlo

   **Implemented by** the one site in the tree that executes this
   equation's arithmetic.

By the **Central Limit Theorem**, :math:`\sigma_M \sim 1/\sqrt{M}`.
Verified by ``test_mc_convergence.py::test_sigma_scales_with_sqrt_n``:
the ratio :math:`\sigma(400)/\sigma(100)` is within [0.25, 0.75] of the
theoretical 0.5.

Verified term-by-term by
``test_mc_properties.py::test_batch_statistics_formula``: for
:math:`k_{\text{active}} = [1.0, 1.1, 0.9, 1.05]`, the hand-calculated
cumulative means and sigmas match the solver's formula to machine precision.

**Source convergence.**  The first :math:`N_{\text{inactive}}` cycles are
discarded to allow the fission source to converge from the initial
(uniform) guess.  Only :math:`N_{\text{active}}` cycles contribute.
Verified by ``test_mc_convergence.py::test_inactive_cycles_reduce_bias``.


Flux Tally (Collision Estimator)
--------------------------------

The :term:`scalar flux` in each energy group is accumulated with the standard
**collision estimator**

.. math::
   :label: collision-estimator

   \phi_g \;\approx\; \frac{1}{N_{\text{act}} V}
       \sum_{\text{real coll.\ in } g} \frac{w}{\Sigma_{t,g}}


.. implements:: collision-estimator
   :by: orpheus.mc.solver._random_walk

   **Implemented by** the one site in the tree that executes this
   equation's arithmetic.

applied at **every** real collision site (scatter, (n,2n), or
absorption), inside the random walk and **before** the three-way
branching decision of :eq:`branching`.  In the code::

    if not virtual_collision:
        tally[ig] += w / sig_t   # <-- collision estimator, ERR-024 fix
        r = rng.random() * sig_t
        ...

The collision estimator is unbiased for any combination of reactions
sampled at the collision site, which is why moving the accumulation
*before* the branching (rather than counting only scatters) is both
necessary and sufficient.  The eigenvalue :math:`k_{\text{eff}}` is
still computed from the weight ratio :eq:`keff-cycle` and does **not**
depend on this tally — the fix therefore affects only the flux
spectrum output, not keff.

.. note::

   The code previously used a *scattering* estimator
   ``tally[ig] += w / sig_s_sum`` on scatters only.  It is unbiased
   for a Σ\\ :sub:`s`\\ -weighted response but **not** for the scalar
   flux, and the resulting shape distortion is visible at the ~10 %
   level for Region A (2 G).  The design bug is documented as
   **ERR-024** in ``docs/theory/verification/error_catalog.rst`` and closed by issue
   #25 together with this change.

.. note::

   A separate sign-of-:math:`\Delta u` bug used to flip every
   ``flux_per_lethargy`` entry through :math:`y = 0`. ORPHEUS orders
   energy groups **fastest-first**, so the group-boundary array ``eg`` is
   strictly **descending** (:ref:`canonical-group-convention`):
   :math:`\mathrm{eg}[g+1] < \mathrm{eg}[g]`. The :term:`lethargy` width per
   group is therefore negative,

   .. math::
      :label: mc-lethargy-width-sign

      \Delta u_g = \ln\!\frac{E_{g+1}}{E_g}
                 = \ln\frac{\mathrm{eg}[g+1]}{\mathrm{eg}[g]} < 0,


   .. implements:: mc-lethargy-width-sign
      :by: orpheus.mc.solver._precompute_xs

      **Implemented by** 2 sites. Every symbol that executes this
      equation's arithmetic is declared, not only the canonical one: a
      test is adjudicated against the transcription it actually ran, so
      declaring a single site would refute the tests that exercise the
      others.

   .. implements:: mc-lethargy-width-sign
      :by: orpheus.mc.solver.solve_monte_carlo

   so dividing the group tally by a raw (signed) :math:`\Delta u` flipped
   the spectrum below zero. The bug is documented as **ERR-022** and was
   fixed by taking :math:`|\Delta u_g|` at the definition site (the code
   computes ``flux_per_lethargy = tally / np.abs(xs.du)``). The
   regression test
   ``tests/gates/mc/test_gaps.py::test_flux_per_lethargy_nonnegative`` pins
   the invariant.  The spectral shape is now additionally pinned by
   ``test_2g_flux_ratio_homogeneous`` which compares the MC spectrum
   against the analytical 2 G eigenvector at 10 % rtol.


Solver Parameters and Results
===============================

.. list-table:: :class:`MCParams` fields
   :header-rows: 1
   :widths: 20 15 45

   * - Field
     - Default
     - Description
   * - ``n_neutrons``
     - 100
     - Source neutrons per cycle
   * - ``n_inactive``
     - 100
     - Inactive cycles (source convergence, not tallied)
   * - ``n_active``
     - 2000
     - Active cycles (tallied for :math:`k_{\text{eff}}`)
   * - ``pitch``
     - 3.6
     - Unit cell side length (cm)
   * - ``seed``
     - None
     - RNG seed (None = random)
   * - ``geometry``
     - None
     - :class:`~orpheus.geometry.domain.Domain` or :class:`MCMesh` (None → default slab)

.. list-table:: :class:`MCResult` fields
   :header-rows: 1
   :widths: 20 20 40

   * - Field
     - Shape
     - Description
   * - ``keff``
     - scalar
     - Final cumulative mean :math:`\bar{k}_M`
   * - ``sigma``
     - scalar
     - Standard deviation of the mean :math:`\sigma_M`
   * - ``keff_history``
     - ``(n_active,)``
     - Cumulative mean at each active cycle
   * - ``sigma_history``
     - ``(n_active,)``
     - Cumulative sigma at each active cycle
   * - ``tally``
     - ``(ng,)``
     - Raw scattering-collision counts per group (always populated)
   * - ``flux_per_lethargy``
     - ``(ng,)`` or None
     - Scattering detector / :math:`|\Delta u|` (non-negative; see
       collision-estimator limitation above). ``None`` when the
       mixture has no physical energy grid (synthetic XS).
   * - ``eg_mid``
     - ``(ng,)`` or None
     - Mid-group energies (eV); ``None`` for synthetic XS.
   * - ``eg``
     - ``(ng+1,)`` or None
     - Energy boundaries; ``None`` for synthetic XS.
   * - ``elapsed_seconds``
     - scalar
     - Wall-clock time


.. _mc-verification-pins:

Verification — what pins this chapter
=====================================

The verification evidence for the MC solver — the analytical
homogeneous eigenvalues, the CP-referenced heterogeneous pin-cell
cases, the 55-test four-level suite, and the failure-mode coverage
map — lives in the verification part:
:doc:`/theory/verification/monte_carlo`.  The auto-generated
:doc:`/theory/verification/matrix` reports per-equation test
coverage; :ref:`theory-verification` carries the part-wide
principles and harness contracts.


Design Decisions
=================

**Delta-tracking vs surface-tracking (MT-20260403-001).**  Delta-tracking
eliminates distance-to-surface calculations, simplifying the geometry
interface to ``material_id_at(x, y)``.  The cost is virtual collisions in
low-density regions.

**The locator is the partition's point form.**  The three locators (the concentric pin cell, the slab and the
one-dimensional mesh) hold a :class:`~orpheus.geometry.region_partition.RegionPartition` of the closed pitch box and call
its ``locate_point``, so an interface point belongs to the inner region in all three.  the slab cell and ``MCMesh`` read
the outer region there before; a flight lands on an interface with probability zero, so no estimate changes.  A point
beyond the last radius and inside the box (a corner of the cell, 9.007 % of 200000 uniform points of the default cell, seed 0) is a legal
collision and reads the outermost region.  The box is closed, because the periodic wrap of a point just below zero lands
exactly on the pitch, and a point outside it raises ``ValueError``.  The MoC ray tracer's region lookup calls the same
interval body (through ``interval_at``, one float at a time), and the ``1e-12`` it once added to every radius is gone: a track passing within that distance outside a
circle no longer has its middle segment assigned to the inner region.

**Analog absorption vs implicit capture (MT-20260403-002).**  Implicit
capture reduces weight at every collision (:math:`w \leftarrow w \cdot
\Sigma_s/\Sigma_t`).  Analog absorption terminates the walk at each
absorption event, producing exactly one surviving particle with weight
:math:`w \cdot \nu\Sigma_f/\Sigma_a`.  Combined with roulette and
splitting, this maintains a stable population.

**Uniform theta sampling (ERR-018, MT-20260406-006).**  Retained from
MATLAB original.  See :ref:`mc-direction-sampling-err018`.

**1-group is degenerate.** :math:`k = \nu\Sigma_f/\Sigma_a` regardless of
code correctness.  The suite tests at 1, 2, AND 4 groups.

**Particle/Neutron/Bank decomposition (MT-20260406-008).**  The solver was
originally a single monolithic function (~220 lines).  The restructuring
separates concerns into five layers (see :ref:`theory-monte-carlo`
architecture section) following the same pattern as the CP and SN solvers.
The :class:`Particle` → :class:`Neutron` hierarchy enables future
gamma-ray transport without modifying the bank or population control code.
The :class:`NeutronBank` uses parallel arrays (not per-particle objects)
in the hot path for performance parity with the original implementation.
Verified: ``test_seed_reproducibility`` proves identical RNG sequences
before and after restructuring.

**Array-backed bank vs object-per-neutron.**  Each neutron's random walk
is inherently serial (next collision depends on current outcome), so
per-particle Python overhead matters.  The bank stores parallel arrays and
the inner loop indexes them directly (``bank.x[i_n]``), giving the same
performance as raw arrays.  The :class:`Particle`/:class:`Neutron`
dataclasses serve as the conceptual model and API documentation, not as
the runtime representation in the hot path.


Limitations and Future Work
=============================

.. list-table::
   :header-rows: 1
   :widths: 20 50

   * - Tracking ID
     - Description
   * - MT-20260403-004
     - Python neutron loop performance (inner loop not vectorised)
   * - MT-20260403-005
     - Heterogeneous independent reference (high-statistics MC)
   * - MT-20260403-006
     - Per-region majorant for efficiency
   * - MT-20260406-005
     - ⛔ **RESOLVED** (#23) — "Solver ignores Sig2 (n,2n) reactions" was
       true until the third collision branch landed; the row is kept so
       the tracking ID resolves.  The walk samples the channel and
       doubles the weight (see the collision-sampling section above),
       the defect record is **ERR-023**, and the treatment is measured
       unbiased against the closed-form 2-group :math:`k_\infty` at
       :ref:`n2n-handled`.
   * - MT-20260406-006
     - Direction sampling not isotropic (ERR-018)
   * - MT-20260406-007
     - Flux tally is not a proper estimator
   * - MT-20260406-009
     - Event-based vectorised transport (process all neutrons per
       collision step using numpy batch operations; expected 10--50×
       speedup)
   * - MT-20260406-010
     - Parallel neutron transport (``multiprocessing`` with per-worker
       RNG via ``SeedSequence.spawn``)
