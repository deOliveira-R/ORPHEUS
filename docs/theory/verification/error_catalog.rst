.. _theory-verification-error-catalog:

The L0 Error Catalog
====================

Every bug caught during development by term-level verification.
Each entry records the error, how it hid from higher-level tests,
the test that catches it, and the lesson — and each is a graph node
(``vv:error:ERR-NNN``), so *which catalogued defect has no catcher*
is a query rather than a grep. See :ref:`verification-error-catalog-vocabulary`
for the contract these entries are written to, and
:ref:`verification-failure-modes` for the failure-mode taxonomy the
older entries classify against.

.. note::

   Ported from ``.claude/skills/vv-principles/error_catalog.md`` on
   2026-08-17 (#308). The bodies are carried over verbatim, including
   their two different field vocabularies — normalising the schema is
   a separate, per-entry pass.

.. error-entry:: ERR-001
   :title: Z-ordinate weight loss in 2D Lebedev sweep


   | **Failure mode:** #3 Missing factor — missing contribution
   | **Date:** 2026-04-03
   | **Solver:** SN (Cartesian 2D)


   **Bug:** In ``_sweep_2d_wavefront``, ordinates with ``mu_x = mu_y = 0``
   (z-directed) were skipped with ``continue``.  Their quadrature weights
   (0.77% of total) were lost from scalar flux integration.

   **Impact:** Multi-group eigenvalue error of ~0.4% (2G: 1.867 vs 1.875).

   **How it hid from higher-level tests:**

   - 1-group keff = νΣ_f/Σ_a is independent of weight loss (cancels)
   - Spatial convergence showed the scheme converged — to the wrong value
   - "Reasonable numbers" — 0.4% looks like discretization error

   **L0 test that catches it:** L0-SN-001 (streaming equilibrium) — the
   volume-averaged φ would deviate from Q/Σ_t by the missing weight
   fraction.

   **Lesson:** 1-group eigenvalue tests are degenerate.  Always verify
   with ≥2 groups.

.. error-entry:: ERR-002
   :title: Scattering matrix transpose in vectorization


   | **Failure mode:** #2 Variable swap — ``SigS`` vs ``SigS^T``
   | **Date:** 2026-04-03
   | **Solver:** SN (all geometries)


   **Bug:** Vectorized ``_add_scattering_source`` used ``phi @ SigS^T``
   (double-transposed) instead of ``phi @ SigS``.

   **Impact:** keff = 2.06 (catastrophically wrong) — caught immediately.

   **How it could hide:** For symmetric scattering matrices (1-group
   self-scatter), SigS = SigS^T and the bug is invisible.

   **L0 test that catches it:** L0-SN-009 (scattering source magnitude)
   — hand-calculated SigS^T @ φ vs code output with asymmetric 2G matrix.

   **Lesson:** Always test with asymmetric inputs.  The identity
   ``(A^T v) = (v^T A)^T`` means the transpose moves sides, not into
   a pre-transposed matrix.

.. error-entry:: ERR-003
   :title: Octant batching breaks reflective BC ordering


   | **Failure mode:** #6 Convention drift — implicit ordinate ordering
   | **Date:** 2026-04-03
   | **Solver:** SN (Cartesian 2D)


   **Bug:** Batching ordinates by sweep direction changed the order in
   which reflective BC boundary fluxes were updated.  A group reads
   boundary fluxes that its reflected group hasn't updated yet.

   **Impact:** 2G convergence test failed (keff diffs grew).

   **How it hid:** 1G converged; the optimization gave 2× speedup
   on the passing test.

   **L0 test that catches it:** Not directly an L0 problem (this is
   a coupling issue between ordinates).  Caught by L1: eigenvalue
   convergence with mesh refinement.

   **Lesson:** Sequential processing order is part of the interface
   contract for reflective BCs.  Don't parallelize without verifying
   the data dependency.

.. error-entry:: ERR-004
   :title: Hardcoded 4π in BiCGSTAB RHS normalization


   | **Failure mode:** #4 Factor error — wrong normalization constant
   | **Date:** 2026-04-03
   | **Solver:** SN BiCGSTAB (spherical)


   **Bug:** ``build_rhs`` hardcoded ``4π`` for angular normalization.
   Correct for Lebedev (sum(w) = 4π), wrong for GL (sum(w) = 2).

   **Impact:** BiCGSTAB on GL diverged (keff oscillating).

   **How it hid:** All initial BiCGSTAB testing used Lebedev where
   4π is correct.

   **L0 test that catches it:** L0-SN-001 (streaming equilibrium)
   with BiCGSTAB solver — φ would not converge to Q/Σ_t with wrong
   normalization.

   **Lesson:** Never hardcode quadrature-dependent constants.

.. error-entry:: ERR-005
   :title: DD recurrence rewrite breaks multi-group convergence


   | **Failure mode:** #4 Factor error — numerically unstable rewrite
   | **Date:** 2026-04-04
   | **Solver:** SN (Cartesian 1D)


   **Bug:** Algebraically equivalent rewrite of ``_solve_recurrence``
   introduced catastrophic cancellation: ``2*(…) − psi_in`` subtracts
   nearly-equal large numbers.

   **Impact:** Multi-group scattering iteration diverged (~1e34/iter).

   **How it hid:** 1-group unaffected; formulas are algebraically
   identical; 2D wavefront (different code path) still passed.

   **L0 test that catches it:** Not a single-term issue; caught by
   L1 (multi-group eigenvalue convergence).

   **Lesson:** "Algebraically equivalent" ≠ "numerically equivalent".
   The stable form ``0.5*(psi_in + psi_out)`` averages known quantities;
   the unstable form subtracts large numbers.

.. error-entry:: ERR-006
   :title: Wrong α recursion + missing ΔA/w in curvilinear sweep


   | **Failure mode:** #2 Variable swap + #3 Missing factor
   | **Date:** 2026-04-04
   | **Solver:** SN (cylindrical, spherical)


   **Bug:** Two simultaneous bugs:

   1. α recursion used ``cumsum(+w·ξ)`` with azimuthal cosine mu_y
      instead of ``cumsum(−w·η)`` with radial cosine mu_x
   2. Missing ``ΔA_i/w_m`` geometry factor on the redistribution term

   **Impact:** Heterogeneous keff diverged with mesh refinement
   (1.15 → 0.90 → 0.52 → 0.25).  Spherical had flux spike 5.1× at r=0.

   **How it hid from 20 passing tests:**

   - Homogeneous eigenvalue: exact (redistribution cancels for flat flux)
   - 1-group: degenerate (keff = material ratio)
   - Particle balance: exact (telescoping is by construction)
   - Conservation: exact (total is correct; per-ordinate is wrong)
   - Flux non-negativity: no negatives produced
   - Single sweep finite: fluxes are finite, just wrong

   **L0 tests that catch it:**

   - L0-SN-003 (per-ordinate flat-flux) — streaming + redistribution ≠ 0
     per ordinate without ΔA/w.  This is the definitive L0 diagnostic.
   - L0-SN-001 (streaming equilibrium) — flux spike at r=0 visible
   - L0-SN-008 (contamination β) — β ≈ 2.0 instead of ~0

   **Investigation history:** 6 approaches failed before root cause found:
   reverse sweep, step closure, starting direction, bidirectional sweep,
   scaled α, zero redistribution.  Full details in
   ``docs/theory/methods/sn/index.rst`` §Investigation History.

   **Lesson:** Per-ordinate flat-flux consistency (L0-SN-003) is the
   FUNDAMENTAL correctness criterion for curvilinear SN.  It should be
   the first test written for any curvilinear transport implementation.

.. error-entry:: ERR-007
   :title: Multi-group BiCGSTAB unstable for spherical geometry


   | **Failure mode:** #3 Missing factor — same as ERR-006
   | **Date:** 2026-04-05
   | **Solver:** SN BiCGSTAB (spherical, cylindrical)


   **Bug:** The explicit FD transport operator was missing the same
   ΔA/w geometry factor as the sweep (ERR-006).

   **Impact:** Multi-group BiCGSTAB diverged for spherical (keff → NaN).
   Previously documented as "BiCGSTAB is unreliable for curvilinear"
   when the real issue was a missing geometry factor.

   **L0 test that catches it:** L0-SN-003 applied to the operator output.

   **Lesson:** When a bug is found in one code path (sweep), check ALL
   code paths that implement the same physics (BiCGSTAB operator).

.. error-entry:: ERR-008
   :title: Boundary volume halving in SN keff computation


   | **Failure mode:** #6 Convention drift — geometry vs solver disagree
   | **Date:** 2026-04-03
   | **Solver:** SN (unified solver, CartesianMesh)


   **Bug:** ``CartesianMesh.volume`` halved first/last cell volumes (matching
   the old ``PinCellGeometry`` convention from the 2D MATLAB port).  The SN
   solver used these volumes in the keff computation: ``k = Σ(νΣf·φ·V) / Σ(Σa·φ·V)``.
   With reflective BCs, boundary cells are at the symmetry plane and should
   have full volume, not half.

   **Impact:** ~1e-4 systematic error in keff for heterogeneous problems.
   Homogeneous problems unaffected (uniform flux × uniform XS → volume
   cancels in the ratio).

   **How it hid:** Homogeneous verification tests all passed to machine
   precision.  The error only appeared when comparing the unified solver
   against the old ``sn_1d.py`` solver (which correctly used full ``dx`` as
   volume, not the geometry's ``volume`` property).

   **L0 test that catches it:** Direct comparison of keff between old and
   new solver on the same heterogeneous problem.  A dedicated test would
   verify ``Σ(νΣf·φ·V) / Σ(Σa·φ·V) = keff_reported`` with known volumes.

   **Lesson:** Volume conventions (half-cell vs full-cell) must be
   explicit and documented.  The same geometry object should not be used
   for both "mesh for sweeping" (where boundary halving might make sense
   for source normalization) and "volumes for integral quantities" (where
   the full cell contributes).

.. error-entry:: ERR-009
   :title: CP neutron balance transpose


   | **Failure mode:** #2 Variable swap — P vs P.T
   | **Date:** 2026-04-05
   | **Solver:** CP (slab and cylindrical)


   **Bug:** The CP power iteration computed ``phi = P_inf @ source`` instead
   of ``phi = P_inf.T @ source``.  With the convention ``P[i,j]`` =
   P(birth_i → collision_j), the neutron balance for collision target ``j``
   sums over birth regions: ``Σ_i P[i,j] · V_i · Q_i = P.T @ source``.

   **Impact:** Wrong eigenvalue for ALL heterogeneous problems.  For the
   1G 2-region slab benchmark: solver gave k=1.373 vs analytical k=1.272
   (8% error).  keff was systematically too high because the flux
   redistribution between fuel and moderator was incorrect.

   **How it hid:** Homogeneous benchmarks passed to machine precision
   because P is symmetric when all regions have identical cross sections
   (P = P.T).  The 1-group homogeneous case is doubly degenerate: no
   spatial redistribution AND k = νΣ_f/Σ_a regardless of P.  The bug
   only appeared when running 2-region heterogeneous benchmarks with the
   formal verification suite.

   **L0 test that catches it:** The synthetic 1G 2-region slab benchmark
   (``benchmark_1g_slab``) with analytical eigenvalue from the CP matrix.
   The analytical k is computed independently by solving the 2×2 matrix
   eigenvalue problem ``det(A - (1/k)B) = 0``.  Any transpose error in the
   solver causes immediate disagreement.

   **Lesson:** The CP matrix convention (birth-first vs collision-first
   indexing) propagates through the entire solver.  Document the convention
   explicitly (now in ``collision_probability.rst`` §Flat-Source Approximation)
   and verify with heterogeneous multi-region benchmarks.  Homogeneous
   verification is *necessary but not sufficient* — it only tests the
   diagonal of the CP matrix.

.. error-entry:: ERR-010
   :title: pyXSteam viscosity cutoff at 900 °C causes NaN cascade


   | **Failure mode:** #4 Factor error — library-imposed validity limit
   | **Date:** 2026-04-05
   | **Solver:** Thermal Hydraulics (Module 07)


   **Bug:** pyXSteam's ``my_AllRegions_ph`` returns NaN for T > 900 °C due
   to an artificial guard (``if T > 900 + 273.15: return NaN``).  The IAPWS
   2008 viscosity correlation itself is well-defined beyond this limit.
   During post-failure LOCA blowdown, coolant reaches ~901 °C in the
   outlet node.  NaN viscosity → NaN kinematic viscosity → NaN friction
   factor → NaN pressure → solver crash.

   **Impact:** Integration stopped at t ≈ 395 s (of 600 s target).

   **How it hid from higher-level tests:**

   - Pre-failure phase (t < 287 s) coolant stays well below 900 °C
   - Post-failure code path was never exercised until event detection was
     implemented (TH-20260401-001)
   - The NaN manifested as ``cool_p = [NaN, NaN]``, suggesting a pressure
     bug rather than a viscosity bug — required tracing through two levels
     of function calls to find the root cause

   **L0 test that catches it:** Direct property evaluation:
   ``assert not np.isnan(h2o_properties(0.33, 4399e3)[0].mu)`` — tests
   that viscosity is returned for high-enthalpy states reachable during
   LOCA.

   **Fix:** ``_iapws_viscosity(T_K, rho)`` — same formula without cutoff.

   **Lesson:** Third-party library validity limits are not always physical
   limits.  When a library returns NaN, check whether the underlying
   correlation is actually invalid or just conservatively guarded.

.. error-entry:: ERR-011
   :title: MATLAB gap geometry mixes radius with axial height


   | **Failure mode:** #2 Variable swap — ``fuel.r`` vs ``fuel.dz``
   | **Date:** 2026-04-05
   | **Solver:** Thermal Hydraulics (MATLAB reference, ``funRHS.m`` line 272)


   **Bug:** ``gap.r_ = (clad.r(1) + fuel.dz)/2`` adds a cladding inner
   radius (~4.22 mm) to the fuel axial node height (~1.5 m), producing a
   "gap radius" of 0.752 m instead of the correct ~4.17 mm.  The gap heat
   transfer area becomes 180× too large.

   **Impact:** MATLAB fuel centre temperature is 808 °C instead of the
   correct 1140 °C at steady state.  This artificially keeps coolant below
   pyXSteam's 900 °C viscosity limit and delays clad failure by ~138 s.

   **How it hid:**

   - MATLAB ran to completion because the wrong gap area prevented the
     coolant from ever reaching the viscosity cutoff
   - All MATLAB results are self-consistent — temperatures, stresses, and
     failure time are plausible for a LOCA scenario, just based on wrong
     gap thermal resistance
   - The bug is in a deformable geometry update section where ``clad.r``,
     ``fuel.r``, ``fuel.dz``, ``clad.dz`` all appear nearby — easy to grab the
     wrong variable

   **L0 test that catches it:** Steady-state fuel centre temperature check:
   at 69 kW total power, T_fuel_centre should be ~1100-1200 °C, not ~800 °C.
   A simple analytical estimate: ΔT ≈ LHGR/(4πk) ≈ 567 °C above the fuel
   surface.

   **Lesson:** Variable names that differ only in the last character
   (``fuel.r`` vs ``fuel.dz``) are a maintenance hazard, especially in code
   with mixed scalar/vector indexing (MATLAB's ``fuel.dz`` is a vector, but
   ``clad.r(1)`` extracts a scalar via linear indexing of a 2D array).

.. error-entry:: ERR-012
   :title: Static heat transfer areas in deformable TH/RK modules


   | **Failure mode:** #3 Missing factor — missing geometry update
   | **Date:** 2026-04-01
   | **Solver:** Thermal Hydraulics (Module 07), Reactor Kinetics (Module 08)


   **Bug:** Gap and clad radial heat transfer areas (``gap_a_bnd``, ``clad_a_bnd``)
   were computed once at initialization from fabrication geometry and never
   updated with deformed radii/heights.  MATLAB's ``funRHS.m`` recomputes
   ``gap.a_`` and ``clad.a_`` every RHS call from the current deformed geometry
   (``clad.r``, ``clad.dz``, ``fuel.r``, ``fuel.dz``).

   **Impact:** During LOCA/RIA transients, fuel thermal expansion changes the
   gap geometry by ~0.5–3%.  Using stale fabrication areas introduces a
   systematic bias in the radial heat transfer.  The impact is small at steady
   state but compounds during transients with large deformations.

   **How it hid from higher-level tests:**

   - At t=0 and during early transient, deformations are negligible (< 0.1%)
     so static areas produce identical results
   - Steady-state eigenvalue tests don't exercise the deformable geometry path
   - The ``clad_a_bnd_def`` variable WAS computed in the RHS (line 791 of TH)
     but never used — a classic "dead code" pattern

   **L0 test that catches it:** Compare fuel surface temperature with static
   vs deformed areas during a LOCA at t > 300 s.  The static version over-
   estimates gap heat transfer when the gap narrows (area decreases with
   thermal expansion).

   **Fix:** Replace ``p["gap_a_bnd"]`` and ``p["clad_a_bnd"]`` with locally
   computed deformed values.  Fuel areas kept static (MATLAB convention —
   fuel boundary areas are not recomputed in ``funRHS.m``).

   **Lesson:** When initializing geometry parameters for an ODE RHS, document
   explicitly which quantities are "frozen at fabrication" vs "updated each
   call".  The MATLAB code doesn't distinguish these — it uses globals that
   are silently overwritten.

.. error-entry:: ERR-013
   :title: Closed-gap stress BC uses fabrication gap width instead of roughness


   | **Failure mode:** #4 Factor error — wrong denominator
   | **Date:** 2026-04-01
   | **Solver:** Fuel Behaviour (Module 06)


   **Bug:** In ``_solve_stress()``, the closed-gap boundary conditions (BC3 and BC4)
   divided stress/strain gradients across the gap by ``params["gap_dr0"]`` (fabrication
   gap width = 100 μm) instead of the effective contact gap thickness (~6 μm roughness).
   The MATLAB DAE uses the current deformed gap width, which converges to roughness
   after closure.

   **Impact:** Contact pressure was 40.5 MPa vs MATLAB's 39.8 MPa with the correct
   fix, but was systematically wrong by a factor related to (100/6) ≈ 17× in the
   stress gradient term before the fix.  The initial fix used ``gap_dr0`` → the contact
   pressure was exactly 10× too high compared to the MATLAB reference value reported
   at a different timestep.

   **How it hid from higher-level tests:**

   - The open-gap phase (before 2.85 years) was unaffected — BC3/BC4 use the
     pressure BCs, not the gap gradient form
   - The closed-gap phase stress values were "reasonable" (~40 MPa) even though
     they were wrong — no analytical reference exists for the full closed-gap
     coupled system
   - The 10× discrepancy was initially attributed to MATLAB's contact pressure
     being at a different timestep (it was — but the BC was also wrong)

   **L0 test that catches it:** Compare contact pressure at a fixed time after
   closure against an independent analytical estimate: for a thin-walled tube
   under internal pressure (p_gas - p_cool) with contact, σ_r(inner) ≈ -p_contact
   ≈ -(p_gas - p_cool) × geometry_factor.

   **Fix:** BC4 rewritten as a displacement-based gap constraint:
   ``r_clad_in_deformed - r_fuel_out_deformed = roughness``.  This is linear in
   stresses, physically transparent, and avoids any division by gap width.

   **Lesson:** When converting DAE residuals to algebraic equations for a linear
   solve, the effective "thickness" used in finite-difference gradients across
   interfaces must match the physical gap state.  A fabrication-time value is
   wrong after gap closure because the physics has fundamentally changed.

.. error-entry:: ERR-014
   :title: sigT truncation inconsistency in .m data files


   | **Failure mode:** #4 Factor error — truncated intermediate vs stored total
   | **Date:** 2026-04-05
   | **Solver:** Cross-section data pipeline (all solvers affected via sigma-zero iteration)


   **Bug:** The MATLAB ``convertCSVtoM.m`` script computes ``sigT = sigC + sigF + sigL + sum(sigS)`` from full-precision intermediates, then writes ALL quantities (sigC, sigF, sigS, sigT) independently truncated to ``%13.6e`` format.  The stored ``sigT`` is the once-truncated full-precision sum, while recomputing ``sigT`` from the stored (doubly-truncated) components gives a different value.  For U-238 at 600K: stored sigT[0,0] = 108.14, recomputed from components = 77.87, offset = 30.27 barns.

   **Impact:** When the GXS→HDF5 converter computed sigT from components (the physically correct approach), the sigma-zero iterations converged to different values, shifting PWR k_inf by 0.4% (1.01771 vs 1.01357).

   **How it hid from higher-level tests:**

   - The aqueous reactor (H-1 + O-16 + U-235 at 294K) was unaffected because H-1 has only 1 sigma-zero (no interpolation needed) and O-16 has negligible offset
   - All ``.m`` file components matched the GXS parser exactly (sigC, sigF, sigS diffs = 0) — the discrepancy only appeared in the stored sigT which was precomputed from higher-precision intermediates
   - The 0.4% k_inf shift is within the range of "plausible" numerical differences between implementations

   **L0 test that catches it:** Direct comparison: ``assert max(|sigT_stored - (sigC + sigF + sigL + sigS_rowsum)|) < 1e-3`` for each isotope.  This immediately reveals the 30-barn offset.

   **Lesson:** When porting a data pipeline, verify not just individual components but also **derived quantities** that were computed from those components.  The same truncation format applied to inputs and outputs does not guarantee consistency between stored outputs and recomputed-from-stored-inputs.

.. error-entry:: ERR-015
   :title: compute_keff ignores (n,2n) net neutron production


   | **Failure mode:** #3 Missing factor — missing (n,2n) contribution in eigenvalue estimate
   | **Date:** 2026-04-05
   | **Solver:** CP (all geometries)


   **Bug:** ``CPSolver.compute_keff`` computed ``k = νΣf·φ·V / Σa·φ·V`` where
   ``Σa = Σc + Σf + ΣL + Σ₂_out``.  Each (n,2n) reaction produces one
   *extra* neutron (one in, two out), but neither the extra neutron
   production nor the removal accounting reflected this.  The correct
   eigenvalue balance is:

       k = νΣf·φ·V / (Σt − Σs − 2Σ₂)·φ·V

   The denominator is the *net* removal after all scattering and (n,2n)
   production is subtracted from the total.  When Σ₂ = 0, this reduces to
   ``νΣf / Σa`` (no change to existing tests).

   **Impact:** With ``Sig2[0,0] = 0.01`` on region A (2G), the solver
   converged to k = 1.793 instead of the analytical k = 2.045 — a 12%
   error.  The transport solve (``solve_fixed_source``) correctly included
   ``2·Σ₂·φ`` in the source, so the flux shape was right, but the eigenvalue
   estimate was biased low by the missing production term.

   **How it hid from higher-level tests:**

   - ALL test materials have ``Sig2 = 0`` (zero sparse matrix).  The formula
     is correct when Sig2 = 0 because ``total - scatter - 0 = absorption``.
   - The ``make_mixture`` function hardcoded ``Sig2 = csr_matrix((ng, ng))``
     with no parameter to override it, so it was impossible to construct
     a test material with nonzero (n,2n) through the standard API.
   - The error only appeared when a custom ``Mixture`` with nonzero ``Sig2``
     was constructed directly and compared against the dense eigensolver.

   **First wrong fix attempt:** Added ``n2n_production`` to the numerator:
   ``k = (νΣf + Σ₂_production) / Σa``.  This gives 1.808, still wrong.  The
   issue is that ``Σa`` already includes ``Σ₂_out`` as removal, but for the
   eigenvalue balance the (n,2n) appears as a *source* (2 neutrons out), not
   a removal.  The correct denominator is ``Σt - Σs - 2Σ₂``, not ``Σa``.

   **L0 test that catches it:** ``test_cp_verification.py::TestN2N::
   test_n2n_solver_keff_matches_analytical`` — constructs a 2G material with
   ``Sig2[0,0] = 0.01``, computes the analytical eigenvalue via
   ``kinf_from_cp(..., sig_2_mats=[sig_2])``, and compares against the
   solver.  Tolerance: 1e-5.

   **Lesson:** The eigenvalue estimate formula ``production / absorption``
   hides the implicit assumption Σ₂ = 0.  When adding a new reaction type,
   trace it through BOTH the transport solve (where it's a source) AND the
   eigenvalue estimate (where it changes the production/removal balance).
   The two must be consistent.  Testing with zero cross sections hides the
   inconsistency — need at least one test with the term nonzero.

.. error-entry:: ERR-016
   :title: Tautological inner-iteration convergence residual


   | **Failure mode:** #6 Convention drift — convergence check tests identity, not convergence
   | **Date:** 2026-04-05
   | **Solver:** CP Gauss-Seidel mode


   **Bug:** The GS inner convergence check computed:

       phi_g_new = transported_g / denom_g
       collision_rate_g = denom_g * phi_g_new
       res = \|\|collision_rate_g - transported_g\|\|

   Substituting the first line into the third: ``denom_g * (transported_g /
   denom_g) - transported_g = 0``.  The residual is identically zero
   regardless of whether the within-group scattering has converged.  The
   inner loop always exited after exactly 1 iteration.

   **Impact:** The GS solver mode was functionally identical to a
   sequential-group Jacobi update.  Groups with strong within-group
   self-scatter (thermal groups where Σs(g→g)/Σt(g) is large) were NOT
   iterating to convergence.  The outer power iteration still converged to
   the correct eigenvalue (because it does its own convergence check), but
   the GS mode provided no acceleration benefit from inner iterations.

   **How it hid from higher-level tests:**

   - All 27 eigenvalue tests passed because the outer iteration converged
     to the correct answer regardless of inner iteration count
   - The diagnostic ``n_inner`` array showed values of 1 everywhere, which
     was interpreted as "fast convergence" rather than "broken residual"
   - The ``test_thermal_group_needs_more_inner_iterations`` test used ``>=``
     (thermal ≥ fast), which passed vacuously since all values were 1
   - The AI QA review initially concluded that inner iterations are
     *fundamentally unnecessary* for the CP method (wrong — the source
     depends on the flux through self-scatter)

   **L0 test that catches it:** ``tests/gates/cp/test_verification.py::
   TestGSInnerIterations::test_no_self_scatter_one_inner`` — material with zero
   diagonal in Σs should converge in ≤ 2 inner iterations (no self-consistency
   needed). ``test_thermal_needs_more_inner_than_fast`` — with the corrected
   residual, thermal groups genuinely need more inner iterations than fast
   groups. (⛔ this pointer read ``test_cp_verification.py`` until 2026-08-11 —
   a path that never existed, so an audit following it found nothing.)

   ⚠ **Both gates were rewired on 2026-08-11 (#340 N4)** when ``CPResult.n_inner``
   retired onto ``result.record``. Their ``catches("ERR-016")`` markers travelled
   with them, so the coverage edge survives — and both got STRONGER in the move:
   each now also asserts the **residual trajectory** behind the count, which is
   the quantity ERR-016 was about. The retired count array could assert only
   ``>= 1``, i.e. the very thing that "passed vacuously since all values were 1".

   **Fix:** Changed residual to relative flux change:
   ``||φ_new - φ_old|| / ||φ_new||``.  This is nonzero when within-group
   self-scatter changes the source between iterations, and zero when the
   source doesn't depend on the current group's flux.

   **Lesson:** A convergence check that compares quantities derived from
   each other by construction tests nothing.  The residual must compare
   *independent* quantities: the old flux vs the new flux, or the old
   source vs the recomputed source.  When a "convergence diagnostic" shows
   all 1s, that's a red flag — it could mean instant convergence OR a
   tautological check.  Distinguish the two by testing with a problem that
   *should* require multiple iterations (strong self-scatter).

.. error-entry:: ERR-017
   :title: Wigner-Seitz pitch formula doubled in MC heterogeneous tests


   | **Failure mode:** #3 Missing factor — extra factor of 2
   | **Date:** 2026-04-06
   | **Solver:** Monte Carlo (test suite)


   **Bug:** The MC heterogeneous test computed the square unit cell pitch as
   ``pitch = r_cell * sqrt(pi) * 2`` instead of ``pitch = r_cell * sqrt(pi)``.
   The correct formula equates the square cell area to the Wigner-Seitz
   circle area: ``pitch^2 = pi * r_cell^2``, giving ``pitch = r_cell * sqrt(pi)``.
   The factor of 2 quadrupled the cell area.

   **Impact:** The extra area was all moderator, which drastically changed the
   neutron economy.  For the 1G 2-region case: k_mc = 0.757 vs k_ref = 0.990
   (24% systematic error).  For the 2G 2-region case, the population collapsed
   to zero (NaN) because the subcritical system with 4× moderator couldn't
   sustain a neutron population at 200 neutrons/cycle.

   **How it hid from higher-level tests:**

   - All homogeneous tests passed (single material everywhere — pitch is
     irrelevant for delta-tracking in a homogeneous medium)
   - The tests were all marked ``@pytest.mark.slow`` and may not have been
     run regularly
   - The z-scores were NaN (0/0 from collapsed population) which fails
     the ``< 5.0`` assertion but doesn't indicate which direction the error is
   - The error looked like "MC can't handle subcritical systems" rather than
     "the geometry is wrong"

   **L0 test that catches it:** Direct comparison of pitch against the factory
   convention: ``pwr_pin_equivalent`` uses ``r_cell = pitch / sqrt(pi)``, so
   inverting gives ``pitch = r_cell * sqrt(pi)``.  A unit test asserting
   ``pitch**2 == pi * r_cell**2`` would immediately flag the factor of 2.

   **Lesson:** When constructing geometry for cross-method comparison, verify
   the cell area/volume matches between the two methods.  A factor-of-2 error
   in a linear dimension is a factor-of-4 in area — large enough to change
   the qualitative physics (supercritical → subcritical), yet small enough to
   be invisible in the code review because ``* 2`` looks like it "corrects for
   a half-cell to full-cell conversion" or "accounts for the diameter vs
   radius convention".

.. error-entry:: ERR-018
   :title: Direction sampling uses uniform theta instead of isotropic


   | **Failure mode:** #4 Factor error — wrong PDF for spherical sampling
   | **Date:** 2026-04-06 (identified during L0 test design)
   | **Solver:** Monte Carlo


   **Bug:** The solver samples the polar angle as ``theta = pi * rng.random()``
   (uniform in [0, π]) instead of ``theta = arccos(1 - 2*xi)`` (uniform on the
   unit sphere).  True isotropic sampling requires the PDF ``p(theta) =
   sin(theta)/2`` to account for the solid angle Jacobian.

   **Impact:** The uniform-theta sampling overweights the poles (theta ≈ 0 and
   theta ≈ π) where ``sin(theta)`` is small.  For the 2D projection used by the
   solver: ``E[sin^2(theta)] = 1/2`` (uniform) vs ``2/3`` (isotropic).  This
   systematically shortens the average 2D step length by ~19%.

   **Classification:** Known simplification, not a bug to fix.  The formula
   matches the original MATLAB ``monteCarloPWR.m`` implementation.  Since the
   solver only tracks 2D projections (x, y) and uses periodic BCs on a square
   cell, the non-isotropic sampling affects the effective mean free path but
   does not invalidate the eigenvalue calculation (it changes the effective
   geometry scaling, which is absorbed into the keff estimate).

   **L0 test that documents it:** ``test_mc_properties.py::test_direction_sampling``
   verifies ``E[dir_x^2] = 1/4`` (the formula's prediction, not the isotropic
   1/3), confirming the code matches the INTENDED formula.

   **Lesson:** When porting from MATLAB, document which simplifications are
   intentional vs accidental.  A sampling formula that "looks wrong" may be
   a deliberate approximation that the original author validated empirically.
   The L0 test should verify the INTENDED formula, not the physically correct
   one, and the documentation should explain the distinction.

.. error-entry:: ERR-019
   :title: Missing 4π·sin(θ) weight factor in MOC scalar flux update


   | **Failure mode:** #3 Missing factor — incomplete angular integration weight
   | **Date:** 2026-04-06
   | **Solver:** MOC (2D pin cell)


   **Bug:** The MOC transport sweep accumulated ``delta_phi`` with weight
   ``omega_a * omega_p * t_s`` instead of the correct
   ``4*pi * omega_a * omega_p * t_s * sin(theta_p)``.  Two factors were
   missing: (1) the ``4*pi`` from the angular flux → scalar flux integral
   (``phi = integral_{4pi} psi dOmega``), and (2) the ``sin(theta_p)`` that
   arises because the 2D segment-averaged angular flux ``bar_psi`` relates
   to the 3D path integral via ``bar_psi = Q/Sig_t + delta_psi * sin(theta) / (Sig_t * ell)``.

   The scalar flux update formula (Boyd et al. 2014, Eq. 45) is:

       phi_i = (4*pi / Sig_t_i) * [Q_i + (1/A_i) * sum omega_a * omega_p * t_s * sin(theta_p) * delta_psi]

   The ``4*pi`` factor multiplies the entire bracket. When delta_phi is defined
   as ``sum(4*pi * omega_a * omega_p * t_s * sin_p * delta_psi)``, the update
   becomes ``phi = (4*pi*Q + delta_phi/A) / Sig_t``.

   **Impact:** Heterogeneous keff was completely wrong: MOC gave 1.344 vs
   CP reference of 0.902 for a 2-region fuel+coolant pin cell (1G).  The
   homogeneous case was UNAFFECTED because ``delta_psi = 0`` when the angular
   flux is spatially uniform (all boundary fluxes equal ``Q/Sig_t``).

   **How it hid from homogeneous tests:**

   - For homogeneous material with converged boundary fluxes,
     ``psi_in = Q/Sig_t`` everywhere → ``delta_psi = 0`` → ``delta_phi = 0``
   - ``phi = 4*pi*Q/Sig_t`` regardless of the weight factor
   - 1G: k = nu*SigF/SigA (weight-independent)
   - 2G/4G: matrix eigenvalue (still weight-independent for uniform medium)
   - All 3 homogeneous eigenvalue tests passed to machine precision

   **L0 test that catches it:** ``test_moc_verification.py::TestL0EquilibriumFlux::
   test_pure_scatterer_equilibrium_single_sweep`` — injects a non-trivial
   boundary flux and checks that the resulting scalar flux matches the
   analytical value.  With wrong weights, the correction term ``delta_phi/A``
   has the wrong magnitude and the flux deviates.  The heterogeneous
   particle balance test also catches it immediately (production/absorption ≠ keff).

   **Lesson:** The angular integration weight in MOC contains problem-specific
   factors (``4*pi`` from the full-sphere integral, ``sin(theta_p)`` from the
   2D→3D projection) that cancel out for spatially uniform solutions.  This
   makes the missing factor invisible to homogeneous tests.  ALWAYS test the
   transport sweep with a heterogeneous problem before declaring the weight
   formula correct.  The Boyd Eq. 45 formula should be verified term-by-term
   against the derivation, not just checked for self-consistency on the
   homogeneous case.

.. error-entry:: ERR-020
   :title: ULP-noisy cell volumes from cbrt → **3 round trip


   **Failure mode:** #3 Missing factor — numerical round-trip through a
   non-bijective float64 operation destroys a structural invariant.
   **Date:** 2026-04-13
   **Solver:** ``orpheus.geometry`` (all consumers via ``Mesh1D.volumes``)

   **Bug:** ``_subdivide_zone`` constructed equal-volume spherical edges via
   ``r_k = cbrt(inner^3 + k/n * (outer^3 - inner^3))``, and ``compute_volumes_1d``
   then re-derived cell volumes as ``(4/3) π · diff(edges**3)``. Because
   ``cbrt(x) ** 3 != x`` at the ULP level in float64, the reconstructed
   ``edges**3`` values drifted ~1 ULP per cell, so cells in a zone that were
   *supposed* to have identical volume by construction drifted by up to
   ~2.2e-14 relative error. The cylindrical path (``sqrt → **2``) had the
   same bug but at ~6.7e-15 — just under the common ``rtol=1e-14`` threshold,
   which is why only the spherical case failed visibly.

   The specific failing tests, as they were named then — the
   ``TestZoneSubdivision`` class of the geometry test module, which
   ``81b083be`` deleted on 2026-05-05 with the ``GeometrySpec`` factories
   it exercised:

       TestZoneSubdivision::test_equal_volume_single_zone[SPHERICAL]
       TestZoneSubdivision::test_equal_volume_multi_zone[SPHERICAL]

   reported volumes of ``7.260569688296488`` vs reference ``7.260569688296414``
   — a relative difference of ``1.03e-14`` against an ``rtol=1e-14`` assertion.

   **Impact:** None observed in solver eigenvalues (the relative drift is
   well below every physics tolerance in the repo), but the assertion
   ``"all cells in an equal-volume zone are bit-identical"`` was broken,
   masking an invariant a future bug could violate more seriously without
   detection. Fixing it also tightens the cylindrical path from ~7e-15 to
   bit-exact, eliminating a hidden source of noise in CP/SN/MOC
   quadrature-weighted integrals over spherical/cylindrical meshes.

   **How it hid:** Every downstream consumer tolerates ULP-level volume
   drift (physics tolerances are ≥1e-10 for eigenvalues, ≥1e-8 for flux
   shapes). The only test that asserted bit-exactness was the geometry
   invariant test itself, and it was introduced late enough that the
   spherical path had never been pushed to ``rtol=1e-14``. The cylindrical
   path accidentally passed.

   **Fix:** Compute cell volumes **from the algebraic invariant** at
   subdivision time, not from the edges after the fact. In 2026-04 the fix
   made ``_subdivide_zone`` return ``(edges, volumes)``; for each coordinate
   system:

   * Cartesian:   ``V_cell = (outer - inner) / n``
   * Cylindrical: ``V_cell = π · (outer² - inner²) / n``
   * Spherical:   ``V_cell = (4/3) π · (outer³ - inner³) / n``

   One scalar per zone, broadcast to every cell — no round trip through
   ``sqrt``/``cbrt``, so every cell in an equal-volume zone is bit-identical
   by construction. ``Mesh1D`` gained an optional
   ``precomputed_volumes`` field that overrode the edge-derived default,
   which ``mesh1d_from_zones`` (later ``Mesh1D.from_geometry``) populated,
   and a mesh built from arbitrary edges fell back to
   ``compute_volumes_1d``.

   **The fix as it stands (P1 step 3b of #405, 2026-09-29).** The helper,
   the field and the fallback retired together. The invariant is now the
   **stored equal share** :math:`m/n`: a spacing rule whose coordinate is
   the coordinate system's measure coordinate (``EqualVolume``, and on a
   slab ``EqualWidth`` too) stores each cell's volume as its interval's
   measure over :math:`n`, one scalar per interval, and every other cell's
   volume is the geometry's measure of the realised cell
   (``Spacing.cells`` in ``orpheus/mesh/partition.py``). ``Mesh1D`` takes
   ``volumes`` as a required field, never recomputes them, and checks each
   against the measure of its cell within :math:`2p + 5` ulp, so a stored
   volume can be exact without being unchecked. The measure itself has
   one definition, ``CoordSystem.measure``
   (:ref:`mesh-contract`).

   **Test that catches it:**
   ``tests/gates/mesh/test_mesher.py::TestMeshingAGeometry::test_equal_volume_multi_region_invariant``
   (parametrised over the coordinate systems, ids ``cartesian``,
   ``cylindrical`` and ``spherical``),
   ``tests/gates/mesh/test_mesher.py::TestMeshingAGeometry::test_multi_region_cylinder_equal_volume``
   and
   ``tests/gates/mesh/test_mesher.py::TestMeshingAGeometry::test_equal_volume_{cylindrical,spherical}_invariant``
   (``@pytest.mark.foundation`` at module level + ``@pytest.mark.catches("ERR-020")``;
   the class was named ``TestMesh1DFromGeometry`` until P1 step 3b), and, at
   the rule level,
   ``tests/gates/mesh/test_partition.py::TestEqualVolume::test_measures_are_the_interval_measure_over_n``
   and ``::TestEqualVolume::test_each_interval_takes_its_own_share``.
   The four in ``test_mesher.py`` build their mesh through a
   a one-axis ``Domain`` (then ``StructuredGeometry``) and a ``Mesher`` (``Mesh1D.from_geometry`` until
   P1 step 3b), as production does, and assert region by region
   that the cell volumes are EXACTLY equal (``==``, not a tolerance) and sum to
   the closed-form region volume at ``rtol=1e-14``. The multi-region meshes are
   three regions with radii 0, 0.5, 1.5 and 2.0 cm meshed 5 / 7 / 11, and the
   Wigner-Seitz pin cell that is the collision-probability and characteristics
   solvers' default mesh, meshed 10 / 3 / 7: a subdivision boundary sits at
   every region interface, where the inner radius of the round trip changes.
   Re-introducing the defect in process under ``python -O`` (volumes re-derived
   from the edges through ``compute_volumes_1d``) reddens all six rows, and
   beside them only the untagged single-region sphere row that asserts the
   same invariant, of the 733 tests under ``tests/gates/geometry`` that pass
   unmutated (4 skipped and 1 xfailed besides); re-introducing it only on the
   regions that do not start at the origin reddens the four multi-region rows and
   leaves both single-region rows green, because a single-region mesh has no
   such region (2026-09-22, #489). The total leg is blind to this defect, since
   the re-derived differences telescope; its own witness is a per-cell volume
   that drops the region's inner radius, which only a region beyond the first
   can show.

   The slab row is meaningful although a slab volume involves no ``sqrt`` or
   ``cbrt``: re-deriving it as ``np.diff(edges)`` subtracts two rounded edge
   positions, the same volume-to-edge-to-volume round trip, and the pre-fix
   code did so for every coordinate system. The rounding is invisible on a
   power-of-two subdivision of these dyadic thicknesses (0 of 16 cells differ
   at 4 / 8 / 4) and visible otherwise (3 of 5, 3 of 7 and 2 of 11 cells at
   5 / 7 / 11), which is why the rows use cell counts that are not powers of
   two.  The gate these succeed,
   ``TestZoneSubdivision::test_equal_volume_{single,multi}_zone`` over every
   ``CoordSystem``, was retired with its class on 2026-05-05 (``81b083be``)
   when ``StructuredGeometry`` replaced the zone factories (``b5e85c2d``, same
   day); it compared at ``rtol=1e-14``, which is why the cylindrical drift of
   about 6.7e-15 passed it. Until #489 the successors were narrower than it:
   they pinned the single-region curvilinear paths only, and
   ``test_multi_region_cylinder_equal_volume`` checked cell counts, edges and
   material ids but not volumes, despite its name.

   **Lesson:** Non-bijective float operations (``sqrt``, ``cbrt``, ``exp``,
   ``log``) do not survive a round trip, and invariants that *should* hold
   algebraically are not free — they must be preserved by design. When
   an invariant of the form "X_i == X_j for all i, j" exists, compute X
   once and broadcast, don't compute it N times and hope for the best.
   Fishbone: whenever you see ``op(op_inverse(x))`` in the code, ask
   whether the inverse is bit-exact, and if not, refactor to avoid the
   round trip.

.. error-entry:: ERR-021
   :title: Degenerate ray tangent to pin-cell corner raises IndexError


   **Failure mode:** #5 Index error — unchecked assumption that the
   intersection list always has ≥2 entries.
   **Date:** 2026-04-14
   **Solver:** MOC (``orpheus.moc.geometry._ray_box_intersections``)

   **Bug:** ``_ray_box_intersections`` walks the four walls of the square
   pin cell ``[0, pitch]^2``, collects every wall crossing whose hit point
   lies inside the wall segment, deduplicates by ``s``-tolerance, and then
   indexed ``s_vals[0]`` and ``s_vals[1]`` as entry/exit. If the ray grazes a
   *corner* of the box, the two adjacent wall solutions collapse to the
   same ``s`` value; after the ``1e-12`` dedup pass only **one** entry
   remains, and ``s_vals[1]`` raises ``IndexError``. The same failure mode
   triggers if the ray is parallel to one axis and offset so neither
   orthogonal wall yields an in-range hit — the list can even start
   empty. The half-step offset in the track generator makes an exact
   corner hit vanishingly unlikely in normal use, but the guard was
   missing.

   **Impact:** None observed in production (no test ever seeded a ray
   exactly through a corner). A seeded pitch or azimuthal angle that
   aligned a ray with a corner would crash ray tracing before any flux
   solve, masking the degeneracy as a random ``IndexError`` rather than a
   skippable geometric edge case.

   **Fix:** ``_ray_box_intersections`` now returns
   ``tuple | None``: ``None`` signals a degenerate ray (empty ``s_vals``, or
   fewer than two distinct entries after dedup). ``_trace_single_ray``
   short-circuits a ``None`` to ``([], (x0, y0), (x0, y0), -1, -1)``, and
   ``MOCMesh._trace_all_rays`` already skips tracks with ``if not
   segments: continue``, so a degenerate ray is now silently dropped
   instead of aborting the trace.

   **L0 tests that catch it** (module-level ``@pytest.mark.l0``, each
   ``@pytest.mark.catches("ERR-021")``): both seed a ray at
   ``(x0, y0) = (0, 0)`` with ``phi = π/4``, so the entry point is exactly
   the ``(0, 0)`` corner.

   - ``tests/gates/moc/test_ray_tracing.py::test_degenerate_corner_ray_box_returns_none``
     asserts ``_ray_box_intersections`` returns ``None`` OR a valid
     distinct pair (``result[0] < result[1]``) — the contract is "does not
     crash", not "returns ``None``".
   - ``tests/gates/moc/test_ray_tracing.py::test_degenerate_corner_ray_trace_short_circuits``
     asserts ``_trace_single_ray`` does not raise and, when it returns no
     segments, reports ``entry_surf == exit_surf == -1``.

   (This entry used to cite a single ``test_degenerate_corner_ray``; no
   test of that name ever existed — the fix commit ``c0c16d32``
   (2026-04-14) shipped the two above.)

   **Lesson:** Whenever a function indexes a collection by a fixed
   position (``list[0]``, ``list[1]``), the *precondition* that the
   collection has that many entries must be either enforced by
   construction or checked explicitly. Geometric primitives in
   particular must handle degenerate inputs (tangent, parallel,
   coincident) as first-class cases, not crashes — in a ray tracer,
   "this ray contributes nothing" is a valid outcome.

.. error-entry:: ERR-022
   :title: Negative lethargy bin width flips flux-per-lethargy sign


   **Failure mode:** #6 Convention drift — sign of ``du`` depends on the
   energy-grid ordering convention, which the callers silently relied on.
   **Date:** 2026-04-14
   **Solver:** MC (``orpheus.mc.solver.solve_monte_carlo``), homogeneous
   spectrum solver (``orpheus.homogeneous.solver``), MOC plotting helper
   (``orpheus.plotting.plot_moc_spectra``).

   **Bug:** Group boundaries in ORPHEUS follow the standard nuclear-data
   convention of *descending* energy (``eg[0]`` = fast edge, ``eg[-1]`` =
   thermal edge), so the lethargy widths
   ``du[g] = log(eg[g+1] / eg[g])`` are **negative**. Three call sites
   divided the (non-negative) group tally by this signed ``du`` to get
   ``flux_per_lethargy``, producing uniformly negative values:

   * ``orpheus.mc.solver.solve_monte_carlo``:
     ``flux_per_lethargy = tally / xs.du``
   * ``orpheus.homogeneous.solver.HomogeneousResult.flux_per_lethargy``:
     ``self.flux / self.du`` (where ``du`` was stored signed)
   * ``orpheus.plotting.plot_moc_spectra``: ``flux / du`` for fuel, clad,
     coolant spectra

   The homogeneous solver also stored ``de = eg[1:] - eg[:-1]`` as a
   signed value, so ``flux_per_energy`` had the same sign flip.

   **Impact:** None on eigenvalues — ``flux_per_lethargy`` is used only
   for spectrum visualization, never fed back into a solver. The
   visual output of every MC / MOC / homogeneous spectrum plot was
   mirror-flipped through ``y = 0``, which readers were silently
   compensating for by reading the magnitudes and ignoring the sign.

   **Fix:** Take the absolute value at the *definition* site of
   ``du`` / ``de``, not at the consumer site, so "lethargy bin width" and
   "energy bin width" are non-negative by construction regardless of
   grid ordering:

       du = np.abs(np.log(eg[1:] / eg[:-1]))
       de = np.abs(eg[1:] - eg[:-1])

   Applied in ``orpheus.mc.solver`` (MCResult assignment),
   ``orpheus.homogeneous.solver._spectrum_result``, and
   ``orpheus.plotting.plot_moc_spectra``.

   **L0 test that catches it:**
   ``tests/gates/mc/test_gaps.py::test_flux_per_lethargy_nonnegative`` — runs a
   small MC with a descending two-group grid, asserts
   ``result.flux_per_lethargy >= 0`` element-wise.

   **Lesson:** "Width" quantities should be non-negative by convention,
   and sign should be a property of a *direction*, not of a *measure*.
   When the same quantity is computed at three different call sites, fix
   it at the *definition* site — the code equivalent of normalizing at
   the source rather than patching every consumer. Every consumer is an
   opportunity for the bug to resurface.

   This also reinforces ERR-006 / Meta-Lesson 6: convention-dependent
   values (like "is ``eg`` ascending or descending?") must be pinned down
   at a single source of truth, and every helper must be robust to the
   convention, not assume it.

   **Scope note:** This does *not* address the separate design question
   in issue #25 about whether the MC tally should be a scattering
   estimator (``w/Σ_s`` on scatters, current behavior) or a collision
   estimator (``w/Σ_t`` on all collisions). That is a choice, not a bug —
   both are unbiased estimators of the scalar flux. The sign-flip was
   the genuine bug.

.. error-entry:: ERR-023
   :title: MC solver silently ignores Sig2 (n,2n) reactions


   **Failure mode:** #6 Untested code path — every existing MC test
   material had ``Sig2 = 0``, so the missing branch was invisible.
   **Date:** 2026-04-15
   **Solver:** MC (``orpheus.mc.solver._random_walk``,
   ``orpheus.mc.solver._precompute_xs``).

   **Bug:** The random walk only computed ``sig_t = sig_a + sig_s_sum``
   and used a two-way branch between absorption and scatter. The ``mat.Sig2``
   matrix was never touched — no reaction was sampled and no weight
   doubling occurred. At the same time ``_precompute_xs`` seeded the
   majorant with ``mix.SigT``, which by the project's convention
   (``orpheus.data.macro_xs.mixture._compute_mixture``, line 142) already
   includes one copy of ``Sig2.sum(axis=1)``. The mismatch meant the Σ_2n
   fraction of the majorant was effectively *always* rejected as a
   virtual collision: the particle free-flighted past (n,2n) sites
   without ever sampling them. Net effect: zero (n,2n) contribution to
   the scattering kernel, whereas the CP solver correctly includes
   ``2·Sig2·φ`` as a source (anti-ERR-015).

   **Impact:** Bias on ``keff`` whenever a material has nonzero (n,2n).
   For the 2 G Region-A fixture with ``Sig2[0,0] = 0.01``, the
   analytical ``k_inf`` is 0.817 vs 0.800 with Sig2 = 0 — a 2 % shift
   that the MC was unable to reproduce.

   **Fix:** In ``_random_walk``, compute ``sig_2n_row = Sig2[ig, :]`` and
   ``sig_2n_sum = sig_2n_row.sum()``, set
   ``sig_t = sig_a + sig_s_sum + sig_2n_sum``, and add a third branch in
   the collision decision:

   .. code-block:: text

       r = rng.random() * sig_t
       if r < sig_s_sum:            ... # scatter
       elif r < sig_s_sum+sig_2n:   w *= 2.0; sample exit from Sig2 row
       else:                        ... # absorb / fission

   The majorant stays as ``mix.SigT`` (unchanged) — because mixture.SigT
   already carries ``Σ_2n.sum`` once, no ``2·`` factor is needed at the
   majorant level. The weight doubling inside the (n,2n) branch is the
   analog-MC convention for "one reaction, two neutrons emitted."

   **L1 test that catches it:**
   ``tests/gates/mc/test_gaps.py::test_mc_n2n_keff_matches_analytical`` — builds
   the 2 G Region-A mixture with ``Sig2[0,0] = 0.01``, solves a scipy
   generalised eigenvalue problem with effective loss
   ``SigT − Σ_s^T − 2·Σ_2n^T``, and checks that the MC keff matches to
   ``5σ + 5·10⁻³``. Also checks that the MC has moved at least halfway
   from the Sig2 = 0 baseline toward the (n,2n) reference.

   **Lesson:** Reinforces Meta-Lesson 6 (zero cross sections hide bugs).
   A structurally correct-looking ``sig_t = sig_a + sig_s_sum`` is only
   correct if *every* term in the project's total-XS definition is
   accounted for. When a mixture field (here ``Sig2``) is **never read**
   inside a transport kernel, that field is silently dropped on the
   floor — and every downstream test that happens to use a zero value
   for it gives false confidence.

.. error-entry:: ERR-024
   :title: MC flux tally: scattering estimator instead of collision estimator


   **Failure mode:** #3 Design error rather than term error — the tally
   was a well-defined *scattering* estimator but the output field
   ``flux_per_lethargy`` claimed to represent the scalar flux.
   **Date:** 2026-04-15
   **Solver:** MC (``orpheus.mc.solver._random_walk`` tally accumulation).

   **Bug:** On each real scattering event the solver accumulated
   ``tally[ig] += w / sig_s_sum``. This is the textbook *scattering*
   estimator for a response-like integral weighted by Σ_s, but the
   ``MCResult.flux_per_lethargy`` field was divided only by ``|du|`` and
   treated as a scalar flux by plotting and by
   ``tests/gates/mc/test_gaps.py::test_2g_flux_ratio_homogeneous``. Absorption
   events contributed nothing, and the per-event weighting was
   ``1/Σ_s`` instead of the ``1/Σ_t`` required by a collision estimator.
   The existing spectral test had to be loosened to ``ratio > 0.1`` to
   accommodate the bias (issue #25).

   **Impact:** None on keff (the eigenvalue is computed from the
   weight ratio in :eq:`keff-cycle` and never touches the tally). Bias
   on every flux-spectrum plot, proportional to the relative shape
   difference between Σ_s and Σ_t across groups. For Region A the
   shape distortion is visible at the ~10 % level.

   **Fix:** Move the tally inside the "real collision" branch
   *before* the scatter-vs-(n,2n)-vs-absorb decision and use

       tally[ig] += w / sig_t

   where ``sig_t`` is the real total (not the majorant). This is the
   standard collision estimator and is unbiased for any combination of
   reactions being sampled.

   **L1 test that catches it:**
   ``tests/gates/mc/test_gaps.py::test_2g_flux_ratio_homogeneous`` — now
   compares the MC flux shape (per-group, normalised) against the
   analytical eigenvector from
   ``scipy.linalg.eig(F, diag(SigT) - Σ_s^T - 2·Σ_2n^T)`` with
   ``rtol = 10 %``. The previous scattering-estimator bias cannot satisfy
   this tolerance because the ``Σ_s / Σ_t`` ratio differs across groups.

   **Lesson:** Unbiasedness alone is not a specification. A scattering
   estimator and a collision estimator are *both* unbiased for their
   respective integrals, but only one of them estimates the *flux*. If
   a result field is labelled ``flux_*``, the code that produces it must
   be a flux estimator — and that contract should be enforced by a
   spectral test, not a marginal ``> 0.1`` placeholder.

.. error-entry:: ERR-025
   :title: Diamond-difference cumprod recurrence: missing −Σ_t in numerator and missing 1/W source normalization


   **Failure mode:** #3 Missing factor + #4 Factor error (two
   compensating factor-of-two errors that cancel for homogeneous
   problems)
   **Date:** 2026-04-16
   **Solver:** SN (``orpheus.sn.sweep._sweep_1d_cumprod``, 1D Cartesian
   Gauss-Legendre fast path).

   **Bug:** The precomputed face-flux recurrence coefficients were

       a = 2μ / (2μ + Δx·Σ_t)           # WRONG — missing −Σ_t in numerator
       b = 0.5·Δx·Q / (2μ + Δx·Σ_t)     # WRONG — missing 1/W, extra factor 0.5

   instead of the canonical diamond-difference (DD) recurrence derived
   symbolically in ``orpheus.derivations.sn_balance.derive_cumprod_recurrence``:

       a = (2μ − Δx·Σ_t) / (2μ + Δx·Σ_t)
       b = 2·Δx·(Q/W) / (2μ + Δx·Σ_t)

   where ``W = Σ w_n`` is the quadrature weight sum. The ``1/W`` factor is
   needed because the P0 scattering emission (then
   ``SNSolver._add_scattering_source``; today the collision gain's
   :math:`\ell = 0` energy binding, over
   ``TransferMaterialField.add_p0_source``) produces ``Q`` in
   scalar-flux units while the per-ordinate transport equation sees
   ``Q/W`` on the right-hand side — the same normalization
   ``_sweep_2d_wavefront`` already applied via its ``weight_norm = 1/W``
   factor (``Q_scaled = Q * weight_norm``). The 1D fast path had been
   independently derived without that normalization, and its ``a``
   formula had an additional sign error in the numerator.

   **Why the two errors cancel for homogeneous problems:** the fixed
   point of the buggy recurrence is ``ψ = Q/(2Σ_t)``, half the correct
   ``ψ = Q/Σ_t``. The missing ``1/W = 1/2`` for Gauss-Legendre on ``[−1, 1]``
   rescales by exactly 2, turning ``Q/(2Σ_t)`` back into ``Q/Σ_t`` per
   ordinate. The resulting scalar flux is correct up to a uniform
   rescaling by ``Σ_t(x)``. For eigenvalue problems with a single
   material this is invisible, because the Rayleigh quotient
   ``k = νΣ_f·φ / Σ_a·φ`` is invariant under a uniform rescaling of φ.
   At a material interface the rescale factor depends on which side
   of the interface you are on, so the cancellation breaks and k_eff
   shifts.

   **Impact:** ~1.48 × 10⁻² error in k_eff on the ORPHEUS Phase 2.1b
   2-region A+B reflective slab (fuel Σ_t=1, Σ_s=0.5, νΣ_f=0.75; mod
   Σ_t=2, Σ_s=1.9, νΣ_f=0; reflective BCs). Case
   singular-eigenfunction reference and CP slab E₃ kernel both give
   k ≈ 1.27461, while the buggy solver converged to ≈ 1.25988.

   **How it hid from higher-level tests:**

   - Homogeneous single-region k_inf tests: exact to machine precision
     (uniform rescaling of φ is eigenvalue-invariant).
   - Same-material two-region tests: exact for the same reason.
   - Smooth-Σ MMS verification (Phase 2.1a): passed cleanly because
     the MMS consumer test uses ``solve_sn_fixed_source``, which goes
     through the ``_sweep_2d_wavefront`` path with the correct
     ``weight_norm = 1/W``.
   - Self-referencing Richardson convergence tests on heterogeneous
     problems: saw clean O(h) convergence **to the wrong asymptote**,
     because the Richardson reference was built from the same buggy
     solver. This is exactly the T3 dead-end pattern documented in
     ``docs/theory/methods/diffusion_1d.rst`` "Investigation history".

   **Fix:** ``orpheus/sn/sweep.py:119-140`` — replaced the wrong
   coefficients with the canonical DD recurrence, added a
   source-of-truth comment pointing at ``derive_cumprod_recurrence``.
   One-formula correction; nothing downstream of the coefficients
   needed changes.

   **Evidence after fix:**


   .. list-table::
      :header-rows: 1

      * - Method
        - k_eff
      * - Case singular-eigenfunction (S8)
        - 1.27461604
      * - CP slab E₃ kernel (converged)
        - 1.27442847
      * - solve_sn S8 @ n_per=320 post-fix
        - 1.27461601


   Case ↔ solve_sn agreement at matching quadrature order improved
   from 1.48 × 10⁻² to 3.4 × 10⁻⁸.

   **L1 test that catches it:**
   ``tests/gates/sn/eigenvalue/test_keff_slab.py::test_heterogeneous_absolute_keff``
   (``@pytest.mark.l1`` + ``@pytest.mark.catches("ERR-025")``) — pins
   the 2-region A+B reflective slab against the Case singular-eigenfunction
   reference to 5 × 10⁻⁴. Without a material interface the bug is
   invisible (the Rayleigh quotient's rescale invariance hides it), so
   this test is the minimal configuration that exposes it.  (The gate was
   authored in the ``test_cartesian`` module, then directly under
   ``tests/gates/sn/``.  The 2026-06-01 split removed that module
   (``390b9e4d``) and landed its slab-keff half at the present address
   (``bc8d68f9``).  The fixture, the reference and the 5 × 10⁻⁴
   tolerance carried over verbatim; the only change to the body since
   is the accessor, ``result.keff`` → ``result.outcome.keff``, from the
   later typed-``Solution`` carve.)

.. error-entry:: ERR-026
   :title: Curvilinear sweep WDD angular closure converges to wrong fixed-source solution


   **Failure mode:** #6 Wrong answer accepted — sweep converges to a
   stable, balance-satisfying solution that is NOT the correct discrete
   transport solution
   **Date:** 2026-04-17
   **Solver:** SN (``orpheus.sn.sweep._sweep_1d_spherical``,
   ``_sweep_1d_cylindrical``).

   **Bug:** The curvilinear sweeps use a one-directional WDD angular
   face-flux closure:

       ψ_{n+1/2} = (ψ_n − (1−τ)·ψ_{n−1/2}) / τ

   while the BiCGSTAB transport operator
   (``build_transport_linear_operator_spherical``) uses a symmetric closure:

       ψ_{n+1/2} = τ·ψ_{n+1} + (1−τ)·ψ_n

   Both are consistent for flat flux analytically. But the sweep's
   one-directional WDD, combined with the zero-area face at r=0
   (which eliminates spatial coupling at the innermost cell), creates
   a system where the iterative sweep converges to a NON-FLAT solution
   that still satisfies the discrete balance equation.

   **Impact:** ``solve_sn_fixed_source`` on spherical / cylindrical meshes
   produces 35–50% error at cell 0, **growing** with mesh refinement
   (divergent, not convergent). MMS verification (Phase 3.3–3.4) is
   blocked. Global conservation is exact despite the wrong spatial profile.

   **How it hid from higher-level tests:**

   - Eigenvalue solver routes to BiCGSTAB for curvilinear geometry — the
     sweep is never exercised by the eigenvalue path
   - 1-group k_eff is shape-independent (Rayleigh quotient invariance)
   - Multi-group eigenvalue tests use 2% tolerance that absorbs the sweep
     error
   - No fixed-source tests existed for curvilinear geometry until the
     Phase 3.3 MMS attempt

   **Evidence:**


   .. list-table::
      :header-rows: 1

      * - Test (constant source, reflective BCs)
        - Sweep
        - BiCGSTAB
      * - φ at cell 0 (nx=20)
        - 0.64
        - 1.000
      * - Error vs refinement
        - Diverges
        - Zero
      * - Conservation (volume-weighted average)
        - Exact
        - Exact
      * - Cartesian sweep (same test)
        - Exact
        - N/A


   **Fix:** Route ``solve_sn_fixed_source`` through BiCGSTAB for curvilinear
   geometry, adding an external-source slot to ``build_rhs_spherical`` /
   ``build_rhs_cylindrical``. GitHub Issue #98 tracks the fix, Issue #99
   tracks the blocked MMS verification.

   **L0 test that catches it (post-closure evidence):**
   ``tests/gates/sn/sweep/curvilinear/test_streaming_equilibrium_curvilinear.py::test_homogeneous_streaming_equilibrium_sphere``
   — parametrized over ``inner_solver ∈ {"source_iteration", "krylov"}``,
   ``n_cells ∈ {20, 40, 80}``, ``n_ord ∈ {8, 16}``.  Both inner solvers must
   reach the closed-form analytical streaming-equilibrium answer
   ``φ = Q/(Σ_t(1-c))`` with per-ordinate ``ψ_n = φ/Σw`` at ``rtol = 1e-9``.
   Carries ``@pytest.mark.catches("ERR-026", "ERR-048")`` since the
   PR-CLEANUP-CODE retirement of the historical evidence ledger
   ``test_sweep_operator_inconsistency`` — deleted from ``tests/gates/sn/`` on
   2026-05-16 in ``293e097a``, recoverable with ``git show``.  The
   canonical SI-vs-Krylov three-way standoff that documented the WDD
   fixed-point bias has been superseded by this L0 test (which now PASSES
   on both solvers — the cleanest possible evidence of ERR-026 closure).

   Additional ERR-026-tagged tests:
   ``tests/gates/sn/sweep/core/test_phase_c_gates.py``,
   ``tests/gates/sn/verification/mms/test_curvilinear_aniso_convergence.py``,
   ``tests/gates/sn/sweep/curvilinear/test_psi_half_angle_seed.py``,
   ``tests/gates/sn/sweep/core/test_sweep_vs_apply_consistency.py``,
   ``tests/gates/sn/sweep/curvilinear/test_apply_matvec_cylinder_invariants.py`` —
   collectively the post-closure regression net.  (The second entry was
   the ``test_phase_c_mms`` module, then directly under ``tests/gates/sn/``,
   until ``bc8d68f9`` consolidated it on 2026-06-01 with the duplicate
   ``l1_analytical`` aniso-MMS module into the single
   ``test_curvilinear_aniso_convergence`` gate set.)

   A cheaper L0 alternative — a direct unit test of the fixed-point
   of the 1D cumprod recurrence on a 1-cell uniform-material slab
   that would catch the factor-of-2 in milliseconds without needing
   any reference solver — is tracked for a future commit as part of
   the broader derivation-implementation audit (issue #95).

   **Lesson:** When a symbolic derivation module exists
   (``orpheus.derivations.sn_balance.derive_cumprod_recurrence``), its
   output is the source of truth and the implementation must visibly
   match. A comment in the implementation pointing back at the
   derivation function would have caught this at review time. Two
   opposite-sign factor-of-two errors cancelled exactly for eigenvalue
   problems because the only thing that matters to
   ``k = νΣ_f·φ / Σ_a·φ`` is the *shape* of φ, not its scale — and
   factor-of-Σ_t(x) cancellations hide everywhere except at material
   interfaces. Phase 1.2 learned the same lesson for diffusion
   (hardcoded tolerances masking quadratic convergence); Phase 2.1b
   is the same pattern repeated for SN. See GitHub issue #95 for the
   follow-up audit work checking every solver implementation against
   its derivation.

   **Status:** **PARTIAL CLOSURE** by Wave E Round 3 (SN reshape
   campaign; GitHub Issues #98, #99, #164).

   .. note::

      **The narrative below is project archaeology — the names in it are
      literals, not cross-references.**

      An entry's body records the code *as it then was*, while a
      cross-reference role is a present-tense claim that the named symbol
      exists *now, at that path*.  Combining the two guarantees a false
      claim, because the premise of this whole catalogue is that the code
      moved on — and the falsehood is silent, since an unresolvable
      Python-domain role renders as plain text and warns at no build
      severity.  A name therefore appears here as a ``literal`` whenever
      the sentence around it describes the code as it then was; a role is
      used only where the sentence is a present-tense claim about
      something that exists now.  *Which* tests catch ERR-026 is likewise
      never prose: it is the ``@pytest.mark.catches("ERR-026")`` marker
      set, read with ``nexus errors`` or ``context('vv:error:ERR-026')``.

      Where the named objects went, so a reader is not stranded: of the
      three Phase-B closure strategies only
      :class:`~orpheus.sn.angular.closure.MorelMontryAngularSweep`
      survives, and it is now the *curvilinear* default (Cartesian meshes
      get
      :class:`~orpheus.sn.angular.closure.IdentityAngularClosure`)
      under the
      :class:`~orpheus.sn.angular.closure.AngularClosureBase`
      ABC that replaced the ``PoleAngularClosure`` Protocol; ``SNMesh``
      lives at :class:`~orpheus.sn.problem.SNProblem`; and
      ``SNStreamingOperator`` was re-layered rather than renamed, its
      streaming and collision halves now separate leaves of the SN
      operator algebra
      (:class:`~orpheus.sn.operators.streaming.StreamingOperator` and a
      :class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`
      carrying the collision diagonal).  The ``solution_to_angular_flux*``
      codec and the ``transport_operator_matvec*`` helpers have no
      successor at all: once every operator leaf took a typed field there
      was nothing left to pack, and no remaining call site.

   What Round 3 closed (BC infrastructure layer):

   The vacuum-BC equation-map gap that blocked Round 2 was closed by
   extending ``solution_to_angular_flux*`` and
   ``transport_operator_matvec*`` to consume the ``BoundaryOperator``
   instances on the ``SNMesh`` (Wave B Issue 7 BC algebra).
   Each function then dispatched through ``bc.apply_to_incoming(out, quad)``
   so vacuum, reflective, white, periodic, albedo, and mixed BCs were all
   honoured uniformly. Bit-identity to the pre-Round-3 reflective-only
   fill was preserved for ``SpecularBoundaryOperator`` (the standard
   ``BC.reflective`` factory), which was the load-bearing condition for
   the 11 frozen regression snapshots to stay green. (None of the four names survives, and they retired at different
   times. ``BoundaryOperator`` was merged into ``BoundaryTraceLaw`` at Wave 7
   (C7.1, 2026-05-11, ``fa3e38a0``), and ``SpecularBoundaryOperator`` and
   ``apply_to_incoming`` were gone from the code with that refactor, by
   May 2026. The ``BC`` registry and the whole trace-law family retired in the
   wave-2 carve of 2026-10-24, which replaced them by the affine
   ``WallCondition`` and the SN realizer table, :ref:`bc-architecture-of-record`;
   each retired name maps to its successor in :ref:`bc-wave2-crosswalk`.)

   This BC plumbing was then the load-bearing infrastructure for any future
   ERR-026 closure on fixed-source MMS: the
   ``SNStreamingOperator`` then solved the *correct* operator
   equation for any BC family, so a Krylov-on-``apply`` solve can give
   the right answer if the operator's discretization is otherwise
   2nd-order accurate. The constant-source flat-flux test in the
   Round-3-era ``test_sweep_operator_inconsistency`` ledger (deleted from
   ``tests/gates/sn/`` on 2026-05-16, ``293e097a``) confirmed this at the time:
   ``inner_solver="krylov"`` produced the analytical flat flux to
   round-off where the sweep produced the documented ERR-026 deviation.
   The live successor for that claim is
   ``tests/gates/sn/sweep/curvilinear/test_streaming_equilibrium_curvilinear.py``,
   on which BOTH inner solvers now reach the closed form.

   What Round 3 left open (FD operator boundary truncation):

   Empirically the symmetric-closure FD operator at the curvilinear
   outer face uses cell-center as a face-flux approximation
   (``psi_right = fi[:, n, i, 0]`` at ``i = nx-1`` for outgoing μ > 0).
   This is exact for *constant* solutions but only first-order accurate
   on non-constant solutions like the manufactured ``A(r) = sin(πr/R)``
   ansatz used by the curvilinear MMS test suite. Switching the
   ``solve_sn_fixed_source`` curvilinear default from
   ``"source_iteration"`` to ``"krylov"`` therefore *regresses* the
   MMS convergence rate from the WDD sweep's ~\ :math:`\mathcal{O}(h^{1.3})`
   (ERR-026-affected, but a benign volumetric-error mode for these MMS)
   to ~\ :math:`\mathcal{O}(h^{1})` (FD operator's boundary truncation).
   Round 3 therefore *keeps* ``inner_solver="source_iteration"`` as the
   default for all geometries; ``"krylov"`` is opt-in and correct for
   constant-source problems but not the right default for MMS.

   Full ERR-026 closure on MMS depends on a follow-up that extrapolates
   the curvilinear outer-face flux at second order (DD diamond relation
   at the boundary, or an analogous ghost-cell technique).

   The two MMS xfail-strict tripwires (the anisotropic spherical and
   cylindrical cases, then in the ``test_mms_curvilinear_aniso_dd_convergence``
   module under ``tests/gates/sn/l1_analytical/``) therefore stayed
   xfail through Round 3 with updated reason strings reflecting the
   partial closure.  Both rows live in
   ``tests/gates/sn/verification/mms/test_curvilinear_aniso_convergence.py``
   today (consolidated 2026-06-01, ``bc8d68f9``) and are no longer
   xfail — see the Phase C and #229 notes below.

   What Wave H Phase A added (commit ``d73ef68``, GH #168 Phase A):

   The cell-center / BC-face storage conflation in
   ``solution_to_angular_flux*`` (Defect 2 of GH #168) was closed by
   a structural rewrite — ``solution_to_angular_flux*`` now returns
   ``(fi, boundary_face_flux)`` with separate storage for cell-centre
   values and BC face values, and the matvec uses the new
   ``BoundaryFaceFlux`` Protocol
   (``orpheus.sn.spatial.boundary_face_flux``) for the outgoing outer
   face flux. The default strategy
   ``DDExtrapolation`` uses
   ``psi_face_out = 1.5·psi[N-1] − 0.5·psi[N-2]`` (one-sided
   second-order; closes Defect 1 of GH #168).
   ``CellCenter`` reproduces the legacy first-order substitution
   for ablation tests. Phase A regenerated the regression snapshot
   contract: the 5 Cartesian snapshots stay bit-identical, the 6
   curvilinear snapshots were intentionally invalidated and now skip
   gracefully via ``if not snapshot_file.exists(): pytest.skip(...)``
   pending the Wave H Phase C regeneration.

   What Wave H Phase B added (Architecture only, GH #168 Phase B):

   The angular-redistribution closure was lifted from inlined matvec
   math to a new ``PoleAngularClosure`` Protocol
   (``orpheus.sn.spatial.pole_angular_closure``) with three concrete
   strategies:

   - ``LegacyTauSymmetricInterpolation`` (default) — bit-for-bit
     reproduction of the pre-Phase-B inlined τ-symmetric form on
     arbitrary input. Preserves the regression contract under Phase B.
   - ``BaileyFlatFluxRedist`` — algebraic flat-flux collapse
     ``redist = -μ_n·ΔA_i·ψ_n,i / V_i``. Equivalent to the legacy form
     on flat ψ; differs per-ordinate on angularly-varying ψ
     (the Defect 3 disagreement).
   - ``MorelMontryAngularSweep`` (opt-in) — canonical Hébert §3.9.4
     per-cell M-M weighted DD recurrence (Eqs. 3.428, 3.432–3.439). The
     per-ordinate redistribution is
     ``(α_{n+1/2}·ψ_{n+1/2} − α_{n-1/2}·ψ_{n-1/2}) · ΔS_i / (2·𝒲_n·V_i)``
     with starting condition ``ψ_{1/2}=0`` and DD closure
     ``ψ_{n+1/2} = 2·ψ_n − ψ_{n-1/2}``.

   The α-recursion normalisation between ORPHEUS and Hébert was pinned
   explicitly: ORPHEUS uses ``α^O[n+1] = α^O[n] − 𝒲_n·μ_n`` with
   divisor ``ΔA_i / 𝒲_n``; Hébert uses ``α^H_{n+1/2} = α^H_{n-1/2} −
   2·𝒲_n·μ_n`` with divisor ``ΔS_i / (2·𝒲_n)``. The factor of 2 is
   absorbed into the recurrence normalisation: ``α^O = α^H / 2``. Both
   forms are mathematically equivalent. Documented in
   :mod:`orpheus.sn.angular.redistribution`,
   :mod:`orpheus.sn.angular.closure`, and
   :doc:`/theory/methods/sn/index`.

   Phase B did NOT close ERR-026.  The empirical finding was pinned at
   the time by
   ``test_apply_spherical_constant_flux_under_morel_montry_canonical_form``,
   in the ``test_snstreamingoperator`` module then directly under
   ``tests/gates/sn/`` — a test that no longer exists, its module having been
   deleted on 2026-05-29 (``05864bf6``); what survives is the finding,
   not the pin.  It is that pairing ``MorelMontryAngularSweep`` with the apply
   matvec's existing **spatial** closure (interior arithmetic average
   ``0.5·(ψ_i + ψ_{i+1})`` + outer DD extrapolation) gives a *worse*
   operator than the legacy form on flat ψ:
   ``test_spherical_sweep_vs_bicgstab_flat_flux`` regresses (φ ranges
   0.6–1.004 instead of analytical 1.0); MMS probes diverge to
   ~10^14 at nc=10. The DD angular recurrence on flat ψ produces
   oscillating half-angle face fluxes ``0, 2c, 0, 2c, …``, which
   combined with the symmetric spatial average gives garbage.
   Mechanically: the apply matvec must use the same WDD spatial closure
   the sweep uses (``ψ_face_out = 2·ψ_avg − ψ_face_in``) for the
   canonical angular closure to be consistent. That's Phase C scope.

   Phase B citation correction:
   ``orpheus.geometry.reduced_operator`` (since dissolved; references now
   in :mod:`orpheus.sn.angular.redistribution`) previously cited Bailey,
   Adams, Yang & Zika (2009) JCP 227 — a piecewise-linear FE diffusion
   paper unrelated to curvilinear S\ :sub:`N`. Corrected to **Bailey,
   Morel & Chang (2010), NSE 165(2):149-169** (LLNL-JRNL-420356, OA at
   https://www.osti.gov/servlets/purl/1020346). Hébert (2009) §3.9.4
   is the primary source; Bailey-Morel-Chang 2010 is the auxiliary
   asymptotic-diffusion-limit τ-clamp justification. Citations updated
   in ``orpheus.geometry.reduced_operator`` (since dissolved),
   :mod:`orpheus.sn.sweep`, :mod:`orpheus.transport.spatial.diamond`.

   Phase C scope (full ERR-026 closure):

   1. **Spatial-closure alignment**: rewrite the apply matvec's
      interior face-flux closure from arithmetic average
      ``0.5·(ψ_i + ψ_{i+1})`` to the sweep's WDD form
      ``ψ_face_out = 2·ψ_avg − ψ_face_in`` (design memo §6.4 / §11).
      The Phase A ``BoundaryFaceFlux`` Protocol stays; the
      interior face closure receives a parallel reformulation.
   2. **Default flips**: once spatial closures are aligned, flip
      ``SNMesh.pole_angular_closure`` default
      ``LegacyTauSymmetricInterpolation`` →
      ``MorelMontryAngularSweep``; flip curvilinear
      ``solve_sn_fixed_source`` default ``"source_iteration"`` →
      ``"krylov"``.
   3. **Snapshot regeneration**: regenerate the 6 deleted curvilinear
      regression snapshots with the Phase-C-corrected operator AND
      verify each via FN-method cross-check on the closest Sood
      registry case (per :mod:`orpheus.derivations.continuous.sood_registry`).
   4. **Marker removal**: the four xfail-strict ERR-026 tripwires
      (the two anisotropic + two isotropic curvilinear MMS tests)
      come off. ERR-026 status: PARTIAL CLOSURE → CLOSED.

   Tests as Phase B left them (2026-05-10).  Each module is named by the
   address it carried THEN, with its fate since; only a full
   ``tests/…`` path in this inventory is a live address today:

   - ``test_sweep_operator_inconsistency`` — pinned as the ERR-026
     evidence ledger; the sweep still produced the documented WDD
     deviation when explicitly invoked, the krylov path gave the
     correct answer for constant-source problems under the Phase B
     default ``LegacyTauSymmetricInterpolation``.  RETIRED outright on
     2026-05-16 (``293e097a``); the successor carrying the claim is
     ``tests/gates/sn/sweep/curvilinear/test_streaming_equilibrium_curvilinear.py``.
   - ``test_pole_angular_closure`` (NEW at Phase B) — 28
     foundation tests pinning Protocol contract, α-recursion identity
     (Hébert Eqs. 3.423-3.424), 2-ordinate hand-calcs, and the
     BFF↔MMS Defect-3 disagreement on angularly-varying ψ.  ALIVE at
     ``tests/gates/sn/sweep/curvilinear/test_angular_closure.py`` — the
     taxonomy reorg moved it (``105ce125``, 2026-06-01) and P4.9b
     dropped "pole" from the angular-closure vocabulary (2026-08-28).
   - ``test_pole_closure_flat_flux_identity`` (NEW at Phase B) —
     5 L1 tests pinning flat-flux invariants (Legacy↔BFF bit-for-bit
     on flat ψ; MMS preserves angular-integrated invariant by
     α-telescoping).  RETIRED outright on 2026-05-18 (``2f24ae4a``)
     together with the LegacyTau and ``BoundaryFaceFlux`` objects whose
     parity it existed to pin — the claim went with its subjects.
   - ``test_mms_curvilinear_aniso_dd_convergence`` — xfail-strict,
     awaiting Phase C spatial-closure alignment.  CONSOLIDATED on
     2026-06-01 (``bc8d68f9``) into
     ``tests/gates/sn/verification/mms/test_curvilinear_aniso_convergence.py``,
     which carries the six aniso equation labels today.
   - ``tests/gates/sn/verification/mms/test_mms_curvilinear.py`` (legacy
     isotropic ansatz) — failed with order ≈ 0 on the WDD sweep,
     awaiting Phase C.  ALIVE at that address.

   What Wave H Phase C added (commits ``eae6f05``..., GH #168 Phase C):

   Phase C (2026-05-12) shipped the **sweep-frame apply matvec rewrite**
   that aligns the apply matvec's spatial closure with the sweep's WDD
   form. The architectural changes:

   1. ``transport_operator_matvec_spherical`` and ``_cylindrical``
      rewritten as one sweep iteration semantically — WDD diamond
      ``psi_face_out = 2*psi_cell - psi_face_in`` cell-by-cell along
      the DAG-ordered cell sequence
      (``SNMesh.iter_cells_by_direction(±1)``, added in Phase C); BC
      trace law applied ONCE at the boundary edge on the
      WDD-propagated outflow face values (the §16A.3 contract).
      Vectorised across ordinates via outgoing_mask / incoming_mask.

   2. ``solution_to_angular_flux_spherical`` (+ cylindrical alias)
      simplified to return only ``fi`` (the Phase A
      ``(fi, boundary_face_flux)`` companion array retires).

   3. Phase A's ``BoundaryFaceFlux`` Protocol RETIRED entirely:
      ``orpheus/sn/spatial/boundary_face_flux.py`` deleted, the 21
      foundation tests of the ``test_boundary_face_flux`` module deleted
      with it (``3fd1302f``, 2026-05-12), the
      ``SNMesh.boundary_face_flux`` field removed,
      ``boundary_face_flux_closure`` kwarg removed from the matvec
      signatures.

   Empirical Gate 1.1 outcome (the load-bearing decision point):

   Phase C's Gate 1.1 probe (per-ordinate flat-flux residual on
   reflective curvilinear) with ``MorelMontryAngularSweep`` as the
   candidate default FAILED on sphere. Cylindrical-MMS passes
   (per-level α-telescoping happens to align with the WDD pole-face
   initial condition ``ψ_face_in(pole) = ψ_cell[0]`` used in the
   sweep-frame rewrite); spherical-MMS does NOT (the pole-face
   initial condition interacts with the canonical Hébert §3.9.4
   angular recurrence in a way that breaks the per-ordinate flat-flux
   invariant). Per user constraint 7, the curvilinear default stays
   ``LegacyTauSymmetricInterpolation``; the default flip is **DEFERRED
   to Phase D**.

   What Phase C ships (architectural):

   - Sweep-frame matvec rewrite with WDD spatial closure
     cell-by-cell across the DAG-ordered cell sequence.
   - BC trace law applied at the boundary edge on the WDD-propagated
     outflow face — honours the §16A.3 contract structurally.
   - Phase A BoundaryFaceFlux Protocol retired entirely.
   - All 6 curvilinear regression snapshots regenerated against the
     Phase C operator (commit ``7497cec`` completed the
     ``sphere_2g_p1_aniso`` regen after the catalog narrative landed in
     ``d445a8f``).

   What Phase C leaves open (Phase D scope):

   The four ``xfail-strict`` curvilinear MMS tripwires stayed xfail
   through Phase C.  They are listed at TODAY's addresses; the two
   anisotropic rows then lived in the
   ``test_mms_curvilinear_aniso_dd_convergence`` module under
   ``tests/gates/sn/l1_analytical/``, consolidated into the module below on
   2026-06-01 (``bc8d68f9``):

   - ``tests/gates/sn/verification/mms/test_mms_curvilinear.py::test_sn_spherical_mms_converges_second_order``
   - ``tests/gates/sn/verification/mms/test_mms_curvilinear.py::test_sn_cylindrical_mms_converges_second_order``
   - ``tests/gates/sn/verification/mms/test_curvilinear_aniso_convergence.py::test_sn_spherical_aniso_mms_converges_second_order``
   - ``tests/gates/sn/verification/mms/test_curvilinear_aniso_convergence.py::test_sn_cylindrical_aniso_mms_converges_second_order``

   Phase C expected them to close once the pole-face spatial closure
   refinement let MorelMontryAngularSweep become the natural default.
   All four xfails were removed later, but not by that route: the
   isotropic pair on 2026-06-12 with the ERR-058 closure-seed fix
   (Issue #195), and the anisotropic pair on 2026-06-13 with the #229
   retune (post-W1-unclamp ``b2d8a6d``), which re-scoped the two rows to
   the claims that actually hold — a coarse rate plus a magnitude band
   on sphere, a floor band on cylinder, the spatial-rate claim moving to
   the W1 sphere ladder.

   Tests added in Phase C (the ``test_phase_c_*`` modules, then directly
   under ``tests/gates/sn/``):

   - ``test_phase_c_gates.py`` — Gate 1.1 (parametrised over 3 pole
     closures × 2 Σ_t × 2 geometries; sphere-MMS marked xfail per
     the empirical finding), Gate 1.2 (apply determinism via
     ``np.array_equal``), Gate 1.3 (apply ↔ apply_transpose
     reciprocity), Gate 1.4 (linearity), Gate 1.5 (BC trace
     contract).
   - ``test_phase_c_mms.py`` — Gate 3.1 / 3.2 (spatial MMS, both
     marked xfail with ERR-026 PARTIAL CLOSURE rationale) + Gate 3.3
     (angular convergence at fixed nx — passes).
   - ``test_phase_c_crosscheck.py`` — Gate 4.1 (k_∞ recovery PASSES)
     and Gate 4.2 placeholder (SKIP for Phase D follow-up).

   Phase C ships ERR-026 status: still **PARTIAL CLOSURE** (the
   sweep-frame matvec aligns the spatial-closure architecture — the
   Phase B load-bearing precondition — but the angular default flip

   + pole-face spatial closure refinement is Phase D's scope).

   What Wave H Phase D added (commits ``9512459``..``c44fe9b``, GH #168 +
   #192, 2026-05-12):

   Phase D (2026-05-12) shipped the canonical Hébert §3.9.4 Eqs.
   (3.432)-(3.435) **Carlson coupled-pole inward μ=−1 sweep** as the
   half-angle face flux seed for the M-M angular recurrence. Architecture:

   1. New module ``orpheus/sn/spatial/psi_half_angle_seed.py`` introduces
      the ``PsiHalfAngleSeed`` Protocol family with two strategies:

      - ``ZeroSeed`` (key=\ ``"zero"``): reproduces Phase B's hardcoded
        ``psi_half_left = 0`` behaviour bit-identically (regression-safety
        ablation knob).
      - ``CarlsonInwardSweep`` (key=\ ``"carlson_inward_sweep"``): canonical
        Hébert §3.9.4 inward zero-weight sweep at μ=−1. Returns the
        per-cell half-angle profile ``(ng, nx)`` the M-M α-cascade
        consumes via the redistribution coefficient.

   2. ``MorelMontryAngularSweep`` gains a ``psi_half_seed: PsiHalfAngleSeed
      = field(default_factory=CarlsonInwardSweep)`` dataclass field
      (Option α — composition into the M-M closure rather than a
      sibling Protocol on SNMesh; the seed is M-M-specific because
      Legacy and Bailey closures have no ``psi_half_left`` variable).

   3. ``transport_operator_matvec_spherical`` and ``_cylindrical`` build a
      ``CarlsonSweepContext`` bundling ``(sigma_t, dr, mu_quad, weights,
      bc_outer_value)`` and pass it to ``pole_angular_closure`` via an
      optional ``carlson_context`` kwarg. Legacy and BFF ignore the
      kwarg; M-M consumes it via its ``psi_half_seed`` strategy.

   4. **Default flips**: ``SNMesh.pole_angular_closure`` default flipped
      ``LegacyTauSymmetricInterpolation`` → ``MorelMontryAngularSweep``
      (which itself defaults to ``CarlsonInwardSweep`` for its seed).
      ``solve_sn_fixed_source`` curvilinear default ``inner_solver`` flipped
      ``"source_iteration"`` → ``"krylov"``.

   5. Gate 1.5 strengthened: BC trace contract test upgraded from
      ``apply(0)=0`` probe to capture-and-compare, asserting BOTH BC
      apply calls per matvec (Phase D Carlson context + Phase C trace
      law) match independently-reconstructed references at
      ``rtol=atol=1e-14``. Parametrised over vacuum + reflective BCs.

   The corrected injection-point (the load-bearing structural
   finding):

   Phase D's Step 2 diagnostic memo at
   ``.claude/agent-memory/numerics-investigator/phase_d_gate_1_1_sphere_mms_diagnosis.md``
   empirically established that the Phase D plan's original Protocol
   injection point (``operator.py:734-740``'s ``psi_face_in`` for the WDD
   outward sweep) is a **no-op on flat ψ** — the spatial pole-face IC
   already coincides with the cell-centred value on flat ψ. The
   load-bearing site is the M-M angular recurrence at
   ``orpheus/sn/spatial/pole_angular_closure.py:411``'s hardcoded
   ``psi_half_left = np.zeros(...)``. Replacing the zero seed with the
   Carlson sweep's ``φ̄_{1/2,i}`` profile closes the per-ordinate
   residual to ≤ 1e-15 on the Gate 1.1 sphere MMS probe.

   Empirical evidence of partial closure:

   - **Gate 1.1 sphere MMS (per-ordinate identity)**: 4 parametrised
     cases (sphere × Σ_t∈{0, 0.5} + cylinder × Σ_t∈{0, 0.5}) now
     XPASS under ``MorelMontryAngularSweep`` — residual collapses from
     O(10) (Phase C baseline, max \|r\| ≈ 18.88) to O(1e-15) (post-
     Phase-D). Identity-manifestation of ERR-026 CLOSED.
   - **Convergence rate (L1 MMS magnitude)**: empirical probe on the
     L1 sphere isotropic ansatz at nx ∈ {20, 40, 80} under
     Krylov+Carlson gives L2 errors [6.39, 0.63, 0.11] with orders
     [3.33, 2.46] — PASSES O(h²). Under SI+Carlson the errors
     plateau at [0.083, 0.095, 0.098] with orders [-0.19, -0.04] —
     PLATEAUS (Krylov-flip is the correct default). Rate-manifestation
     of ERR-026 CLOSED.
   - **Convergence magnitude (L1 MMS absolute bound)**: the four
     L1 MMS xfail-strict markers still XFAIL because the test's
     absolute-magnitude check ``errors[-1] < 1e-3`` fails at nx≤160
     (the Krylov+Carlson path's error at nx=80 is ~0.11; extrapolating
     with order 2.46 to nx=160 gives ~0.02 — still > 1e-3).
     Magnitude-manifestation of ERR-026 stays open: tracked as
     Issue #195.

   Tests added or updated in Phase D
   (``tests/gates/sn/sweep/curvilinear/test_psi_half_angle_seed.py``,
   ``tests/gates/sn/sweep/core/test_phase_c_gates.py``, and the
   ``test_snstreamingoperator`` module, since deleted from ``tests/gates/sn/``
   on 2026-05-29 in ``05864bf6``):

   - ``test_psi_half_angle_seed.py`` (NEW) — 25 foundation + L0 + L1
     tests covering Protocol conformance, registry, immutability,
     shape contract, bit-identity for ZeroSeed, flat-ψ algebraic
     identity (reflective + varying C + vacuum nx=3 hand-calc),
     multi-region σ_t step, linearity for both seeds, structural
     independence (Carlson vs ZeroSeed on vacuum-BC probe), M-M
     default seed pinning.
   - ``test_phase_c_gates.py`` — Gate 1.5 strengthened to capture-and-
     compare with positional discrimination of the two BC apply calls.
   - ``test_snstreamingoperator.py`` — 3 tests updated: 1 docstring +
     threshold rewrite (now pins Phase D fix), 2 bit-identity tests
     threaded with ``sn_mesh.pole_angular_closure``, 1 linearity
     tolerance relaxed ``rtol=1e-13 → 1e-12`` (principled per
     vv-principles §"Bit-identity vs principled-equivalence": new
     named intermediates, structurally-independent reference, drift
     bounded by ~25 × ULP).

   Phase D status after Step 3 ships: ERR-026 **PARTIAL CLOSURE**
   (narrowed scope — the per-ordinate identity AND convergence rate
   manifestations are CLOSED; the L1 magnitude manifestation is
   deferred to Issue #195 which will investigate whether the pre-
   asymptotic transient is benign or hides a coefficient bug). Marker
   removal blocked on #195; the marker reason strings updated to
   attribute the failure to the magnitude check (not the rate or
   identity, which Phase D restored).

   Phase D follow-up issues:

   - **#193** — BC-realizer level-locality invariant test (forward-
     looking risk for future tilted-BC kinds; cylindrical Carlson
     context commutativity assumption).
   - **#194** — Wire ``verifies('hebert-3-43X')`` decorators on the L0
     algebraic identity tests OR remove orphan label declarations.
   - **#195** — L1 curvilinear MMS magnitude check pre-asymptotic
     transient investigation + marker removal trigger.

   What Wave H Phase E added (commits ``2d3e7f2``..``6708a4a``,
   GH #168 Phase E, 2026-05-12):

   Phase E focused on tightening the Gate 4.2 SN-vs-Variant-α cross-
   check on heterogeneous MR by fixing a documented prototype TODO in
   ``orpheus/derivations/continuous/trajectory_resolvent/greens_function.py``.
   The Variant α MR solvers (sphere + cylinder) had been deployed with
   single-domain Gauss-Legendre quadrature on (0, R) — an inline
   ``follow-on improvement`` comment flagged it. Single-domain GL on a
   piecewise-constant σ_t domain cannot resolve material kinks; this
   manifested as non-monotone k_eff convergence under refinement
   (n_r=24 → 7% off SN; n_r=32 → 22.7% off; n_r=64 → 14.7% off).

   Phase E shipped composite per-region GL (helper
   ``_composite_per_region_gl``), wired into all three MR entry points.
   Each region's GL is exact for polynomials of degree 2·n_k − 1 on
   that region. Empirical post-Phase-E heterogeneous MR k_eff gap:
   **1.99e-4 (sphere) / 1.75e-2 (cylinder)** at production quadrature,
   down from 7–9%. Gate 4.2 rtol tightened 1e-1 → 2e-2 (sphere) /
   3e-2 (cylinder). The pre-Phase-E ceilings on
   ``test_mr_interface_continuity_3region`` (cylinder) and
   ``test_garcia_case1_phi_matches_at_point[r=7.0]`` (sphere outer
   surface) were re-calibrated since composite-GL nodes sit strictly
   INSIDE regions (the spline must now extrapolate to the boundary,
   trading interior accuracy for boundary artifact).

   Phase E ALSO built a flux-shape comparison sentinel
   (``test_phase_e_trajectory_resolvent_flux_shape_crosscheck``) which
   discovered a separate finding: SN and Variant α agree on the
   eigenVALUE (2e-4) but DISAGREE on the eigenVECTOR shape (65% per-
   cell on sphere). Xfailed-strict pending Phase F investigation.

   Phase E status: ERR-026 manifestation #4 (trajectory_resolvent
   MR quadrature instability) **CLOSED**. NEW manifestation surfaced:
   #6 (heterogeneous eigenvector shape) **OPEN** pending Phase F.

   What Wave H Phase F added (commits ``<TBD>``,
   GH #168 Phase F, 2026-05-12):

   Phase F closed the structural twin of the Phase D bug: ``CarlsonInwardSweep``
   (Hébert §3.9.4 Eqs. 3.432-3.435) was wired into the apply-matvec
   path by Phase D Step 3, but the SI/sweep path
   (``orpheus/sn/sweep.py::_sweep_1d_spherical`` and
   ``_sweep_1d_cylindrical``) still initialized the M-M angular
   recurrence half-angle face flux to **zero**. That meant the snapshot
   generator (which uses SI by default) produced fixed points under
   the wrong seed, while the apply path (used by Krylov) produced
   the right seed. The two paths solved DIFFERENT equations on the
   same problem (n=40 sphere_2g_3reg: SI k_eff 1.38070, Krylov 1.38464,
   2% disagreement diverging under refinement on per-cell shape).

   Phase F factored a NEW helper
   ``orpheus/sn/spatial/psi_half_angle_seed.carlson_inward_sweep_from_source``
   that runs the same Hébert inward sweep but driven by source
   (``Q̄_i = Q_1d[i]/Σw``) instead of by the apply-path's current
   ``φ_0``. The SI/sweep dispatch sites at ``sweep.py:474`` (spherical,
   ``psi_angle = np.zeros((nx, ng))``) and ``sweep.py:634`` (cylindrical
   per-level zero init) replaced with calls to this helper. The
   apply-path math is unchanged (refactor at the helper level).

   Empirical post-Phase-F:

   - ``sf[0]/sf[1]`` on ``sphere_2g_3reg`` n=40: 0.522 → **0.778**;
     STABLE under refinement (was DIVERGING to 0.473 at n=320).
   - ``cv(ψ@i=0)``: 0.520 → **0.404**; max/min(ψ) 6.4× → 1.16× (per-
     ordinate quasi-isotropy substantially restored, Pomraning 1989
     prediction approached).
   - ``sf[-1]/sf[-2]`` (outer-reflective): 0.887 → **0.997** (outer-
     cell defect essentially CLOSED).
   - SI-vs-Krylov k_eff gap converges **O(h)** (0.286% at n=40 →
     0.065% at n=160); both methods now converge to the same value.

   NEW tests added:

   - ``tests/gates/sn/sweep/core/test_phase_c_gates.py::test_sweep_curvilinear_per_ordinate_flat_flux_residual``
     — Gate 1.6, the DUAL of Phase D Gate 1.1 for the SI/sweep path.
   - ``tests/gates/sn/sweep/core/test_sweep_vs_apply_consistency.py`` — 57
     foundation tests pinning apply-vs-sweep Carlson seed equivalence.

   Phase F status: ERR-026 manifestation #6 (heterogeneous eigenvector
   shape, structural pole-cell defect) **CLOSED**. The Phase E flux-
   shape sentinel still xfails due to residual O(h) WDD spatial-closure
   asymmetry between SI and Krylov paths; **reclassified as a new
   manifestation #7 (convergence-rate of SI-vs-Krylov per-cell agreement)
   PARTIAL** — tracked separately, the structural divergence is gone.

   Updated ERR-026 manifestation table:


   .. list-table::
      :header-rows: 1

      * - #
        - Manifestation
        - Status
      * - 1
        - Spatial closure inconsistency
        - CLOSED by Phase C
      * - 2
        - Per-ordinate identity (apply-path Gate 1.1)
        - CLOSED by Phase D
      * - 3
        - Convergence rate (L1 MMS rate)
        - CLOSED by Phase D Krylov flip
      * - 4
        - trajectory_resolvent MR quadrature instability
        - CLOSED by Phase E
      * - 5
        - L1 absolute magnitude (errors[-1] < 1e-3)
        - **CLOSED by ERR-058 (#195)** — curvilinear isotropic MMS collapses O(h²) into the band (sphere 5.74e-5 @ nx=320, cyl 3.37e-5 @ nx=160)
      * - 6
        - Heterogeneous eigenvector shape (sweep-path Carlson seed)
        - **CLOSED by Phase F** (full closure via Phase G Step 2 ERR-048 pole-face IC + Carlson seed source fixes)
      * - 7
        - SI-vs-Krylov per-cell agreement (residual O(h) WDD asymmetry)
        - **CLOSED by ERR-058 (#195), verified + pinned by #196 (2026-06-12).** Phase G Step 2 (ERR-048) closed only the *L0 flat-field* twin-agreement (SI sweep ≡ apply-matvec on the streaming-equilibrium gauntlet); the *L1 heterogeneous eigenvalue* O(h) asymmetry this row names PERSISTED — hence #196 stayed open — because the shared closure seeds were still exact-on-flat / O(1)-wrong-on-non-flat (the ERR-058 defect). ERR-058's correct shared seeds (coupled-pole spatial + ``AngularEdgeExtrapolation``) closed it at the eigenvalue level: SI ≡ Krylov to ~1.9e-11 k_eff / ~2.4e-10 flux-shape on sphere_2g_3reg n=40 (bug-era 3.9e-3 / ~30 %), pinned by ``tests/gates/sn/eigenvalue/test_keff_curvilinear.py::test_si_krylov_eigenvalue_equivalence_{sphere,cylinder}``


   Phase F follow-up (DONE 2026-06-12): the new issue tracking
   manifestation #7 was filed as **#196** and is now **CLOSED**.
   Neither Phase-F closure option was needed — option (a) "make SI
   bit-identical to Krylov" and option (b) "flip the curvilinear
   default to ``krylov``" both presupposed the sweep fixed point was
   CORRECT and only the SI-vs-matvec arithmetic differed.  The
   terminal diagnosis (ERR-058, #195) showed the shared fixed point
   itself was WRONG on non-flat fields; fixing the closure seeds made
   SI ≡ Krylov to the iteration floor on the SAME (now correct)
   operator, so the curvilinear default stays ``source_iteration``
   (reverted from the Phase-D Krylov flip — SI is ~10²× faster and now
   bit-equivalent in fixed-source, floor-equivalent in eigenvalue).
   The canary ``test_phase_e_trajectory_resolvent_flux_shape_crosscheck``
   then ran as a plain L1 test (xfail removed; split on 2026-09-26 into a
   certified sphere row and a cylinder row that is a strict xfail on #516,
   ERR-090); the permanent
   manifestation-#7 catcher is
   ``tests/gates/sn/eigenvalue/test_keff_curvilinear.py::test_si_krylov_eigenvalue_equivalence_{sphere,cylinder}``.

   **Anti-pattern surfaced by Phase F (proposed addition to
   ``vv-principles/SKILL.md``)**:

   > Whenever a fix is applied to one of two structurally-mirrored
   > production paths (apply-matvec vs SI/sweep, etc.), MUST audit
   > the OTHER path for the same defect. Mode 3 wrong-term-
   > initialization defects often appear in pairs; fixing one path
   > without auditing its sister is a Cardinal Rule 2 (architecture)
   > violation that ERR-026 instantiated twice.


   .. rubric:: CLOSED 2026-06-12 (ERR-058 / Issue #195)


   **Status: CLOSED.** The wrong-fixed-point family this entry opened
   (2026-04-17, the 35–50% r=0 deviation that grows under refinement) is
   terminally closed by the ERR-058 closure-seed fix — see the ERR-058
   entry for the full mechanism: (a) the pole-face CELL-CENTRE spatial
   seed → Carlson coupled-pole seed ψ(0,+μ) = ψ(0,−μ); (b) the M-M
   half-angle thread's proxy-source Carlson seed (Q̄ = Σ_t·φ₀/Σw, exact
   only at flat-flux equilibrium) → ``AngularEdgeExtrapolation``.
   Post-fix the curvilinear isotropic MMS collapses O(h²) into the
   absolute-magnitude band (sphere orders 2.00–2.01 to 5.74e-5 at
   nx=320; cylinder 2.00 to 3.37e-5 at nx=160), SI ≡ Krylov
   bit-identical, and the 2 isotropic xfail-strict tripwires in
   ``tests/gates/sn/verification/mms/test_mms_curvilinear.py`` are REMOVED
   (now plain tests carrying ``catches("ERR-058")``).  The 4 anisotropic
   xfail markers were REMOVED by W3 (Issue #229, commit ``679a1e6``,
   2026-06-13) — they covered a DIFFERENT, non-ERR-026 reason (the
   fixed-quadrature angular half-angle-thread INTERPOLATION floor of the
   per-ordinate-imposed aniso ansatz), and the gates were retuned to
   assert what is TRUE (sphere coarse O(h²) window + magnitude band;
   cylinder verified floor-scaling, no rate claim — the cylinder has no
   pre-floor O(h²) window at any practical quadrature).  Phase A–D
   narrative above preserved as history.  Closes #98 → #99 → #168 → #195.

   **Surviving manifestation (distinct root, NOT the wrong-fixed-point
   class).**  ERR-026 was the curvilinear *wrong-fixed-point* family
   (closure-seed bias, terminally closed by ERR-058 / #195 / #196).  What
   SURVIVES the curvilinear-aniso program (W1–W5, 2026-06-13) is a
   DIFFERENT, inherent defect: the central-cell (r → 0) scalar flux is
   first-order O(h) in the pointwise / L∞ norm because plain diamond is
   inconsistent at the zero-area inner face — see **ERR-059** (Issue #233,
   DOCUMENTED INHERENT LIMITATION, WONTFIX-for-DD).  It is NOT a residual
   instance of ERR-026 (the fixed point is now CORRECT; the limitation is
   the spatial *order* at the singular cell, invisible to the L2 / k_eff
   gates that ERR-026 ever blocked).  The W1 ``τ``-clamp mis-citation
   finding (sphere unclamp, commit ``b2d8a6d``) is the other W1–W5 leg of
   this family's clean-up — see the ``τ-clamp mis-citation finding``
   entry at the end of this catalog.

.. error-entry:: ERR-027
   :title: Peierls slab K-matrix: naive GL collocation for cross-panel entries

   **Status:** dormant — every catcher is withdrawn under #506

   **Failure mode:** #3 Missing factor — missing quadrature resolution
   (one-point rule where adaptive is required)
   **Date:** 2026-04-19
   **Solver:** CP / Peierls (``orpheus.derivations.peierls_slab._build_kernel_matrix``).

   **Bug:** For cross-panel entries ``K[i, j]`` (observer node *i* and
   source node *j* in different panels) the assembly used the one-point
   collocation rule

       K[i, j] = (1/2) * E_1(σ_t * \|x_i - x_j\|) * w_j

   i.e. the integral ∫_panel E_1(σ_t\|x_i - x'\|) L_j(x') dx' was
   approximated by evaluating the kernel at the single node x_j and
   multiplying by the GL weight w_j. This is only exact when the
   integrand R(σ_t\|x_i - x'\|) × L_j(x') is polynomial of degree ≤ 2p−1.
   E_1 is transcendental with a near-log spike at x' → x_i; the one-point
   rule leaves ~1% quadrature error even for panel pairs with modest
   optical separation, worst when x_i is within a small optical distance
   of the source panel boundary (where the near-log spike sits just
   outside the panel).

   **Impact:** K[i, j] cross-panel entries wrong by 0.5–1.5% at 2 panels
   × p=4; refining panels reduces this only at O(h) rate (non-spectral).
   Downstream: slab k-eff tests showed ~0.4% tie-point offsets in the
   Sanchez R≈1.98 case.

   **How it hid from higher-level tests:**

   - Row-sum K·[1, 1, …] is exact to O(1e-15) even with buggy cross-panel
     entries because ∑_j L_j(x') = 1 (partition of unity) kills the kink
     in the summed integrand. Every existing row-sum test was blind.
   - k-eff test tolerance was 2% — absorbed the ~0.4% propagated error.
   - 1-group and uniform-source tests also cancel the bug via partition
     of unity.

   **L1 test that catches it:**
   ``tests/gates/derivations/test_peierls_reference.py::TestSlabKMatrixElementwiseVsReference::test_cross_panel_boundary_neighbour_elementwise``
   — element-wise ``K[4, 3]`` at n_panels=2, p=4 vs the adaptive
   ``slab_K_vol_element`` reference at 1e-10.

   **Fix:** Unified basis-aware Nyström assembly — every ``K[i, j]`` is
   ``(1/2) ∫_panel E_1(τ(x_i, x')) L_j(x') dx'`` evaluated via adaptive
   ``mpmath.quad``. Mirrors the adaptive reference
   ``peierls_reference.slab_K_vol_element``. See issue #113.

   **Lesson:** "Row-sum conservation" tests are systematically blind to
   basis-individual quadrature errors that happen to sum to zero under
   partition-of-unity of the Lagrange basis. Element-wise K[i, j]
   verification against an adaptive reference is the only reliable
   L0/L1 gate for Nyström kernel assembly.

.. error-entry:: ERR-028
   :title: Peierls slab K-matrix: GL collocation of remainder R(τ) has unresolved kink at x'=x_i

   **Status:** dormant — every catcher is withdrawn under #506

   **Failure mode:** #3 Missing factor — missing subdivision hint
   **Date:** 2026-04-19
   **Solver:** CP / Peierls (``orpheus.derivations.peierls_slab._build_kernel_matrix``).

   **Bug:** The same-panel singularity-subtraction branch split the kernel
   into ``E_1(τ) = R(τ) − ln τ − γ`` with ``R(τ) = E_1(τ) + ln τ + γ``
   the smooth remainder, then used GL collocation for the ``R`` integral
   and exact product-integration weights for the ``−ln`` integral. The
   flaw: ``R(σ_t|x_i - x'|)`` is smooth in τ but its argument ``|x_i - x'|``
   has a C⁰ kink in x' at x'=x_i. GL cannot integrate a function with a
   derivative discontinuity in the interior of the interval — produces
   ~1% error on the diagonal panel.

   **Impact:** Diagonal-panel entries (~40% of all K entries for p=4,
   n_panels=8) wrong by ~1% relative. The row-sum identity survives by
   partition of unity (see ERR-027), but element-wise K[i, i] deviates
   by ~1.2e-2 at n=2, p=4.

   **How it hid from higher-level tests:** Same cause as ERR-027 —
   partition-of-unity of the Lagrange basis cancels the kink in the
   row-sum, hiding from every conservation-style test.

   **L1 test that catches it:**
   ``tests/gates/derivations/test_peierls_reference.py::TestSlabKMatrixElementwiseVsReference::test_small_case_elementwise_agreement``
   — element-wise K[i, j] including diagonal entries vs the adaptive
   ``slab_K_vol_element`` reference at 1e-10.

   **Fix:** Unified with ERR-027: adaptive ``mpmath.quad`` with the
   subdivision hint ``[panel_a, x_i, panel_b]`` for same-panel entries.
   mpmath handles both the log singularity and the derivative kink
   natively. See issue #113.

   **Lesson:** Singularity subtraction splits a kernel into "smooth" and
   "singular" parts — but "smooth in τ" is not the same as "smooth in x'".
   A change of variables that folds the singularity into a kink instead
   of removing it merely trades one unresolved feature for another. The
   adaptive-with-hint approach is more robust and unifies all cases.

.. error-entry:: ERR-029
   :title: Peierls curvilinear K-matrix: ρ/ω integration does not subdivide at ray-panel crossings or tangent angles

   **Status:** dormant — every catcher is withdrawn under #506

   **Failure mode:** #3 Missing factor — missing subdivision hint
   **Date:** 2026-04-19
   **Solver:** CP / Peierls curvilinear
   (``orpheus.derivations.peierls_geometry.build_volume_kernel``).

   **Bug:** The unified polar-form Nyström assembly for sphere and cylinder
   used fixed-order Gauss–Legendre on both the angular (ω) and radial (ρ)
   integration domains with no subdivision. Two independent sources of
   non-smoothness went unresolved:

   1. **ρ-integration:** along a ray, the source position
      ``r'(ρ) = sqrt(r_i² + 2 r_i ρ cos ω + ρ²)`` crosses spatial panel
      boundaries at specific ρ values; the Lagrange basis L_j(r') has a
      derivative discontinuity at each crossing. Fixed GL cannot
      integrate across these kinks — produces 0.5–5% per-entry error
      that decays only as O(h) in n_ρ under refinement, and
      non-monotonically (GL nodes straddle kinks differently at each
      order).

   2. **ω-integration:** for observers strictly outside an interior
      panel boundary ``r_b`` (``r_i > r_b``), there is a critical angle
      ``ω_c = arcsin(r_b/r_i)`` at which the ray is *tangent* to the
      boundary. Just below ω_c the ray crosses r_b twice; just above,
      zero crossings. At ω_c the ρ-crossing breakpoint structure bifurcates
      and the integrand L_j(r'(ρ)) acquires a C¹-discontinuous quadratic
      kink at the tangent ρ. Without subdivision at ω_c the outer GL on
      ω plateaus at ~1e-3 even with n_ang=128.

   **Impact:** K[i, j] entries for observers near interior panel boundaries
   wrong by 0.5–5%; downstream k_eff affected at the ~0.4% level
   (Sanchez cylinder R≈1.98 tie-point). The rank-N investigation's
   "K·[1] = 1 error 3%→7% for sphere R=10 at N=2" is consistent with
   this bug: the row-sum K·[1] is exact even with buggy entries due to
   ``∑_j L_j(r') = 1`` (partition of unity) cancelling the kinks, but
   non-uniform rank-N closures break this cancellation.

   **How it hid from higher-level tests:**

   - Row-sum K·[1] conservation passes at 1e-15 because partition of
     unity cancels the L_j kinks in the summed integrand. Every existing
     row-sum test was blind (``test_peierls_sphere_white_bc``, etc.).
   - 1-group k_eff ∝ Rayleigh quotient of K — the shape independence
     (ERR-002 lesson) masks ~1% K errors.
   - Multi-group eigenvalue tolerances were 2% — absorbed the error.

   **L1 test that catches it:**
   ``tests/gates/derivations/test_peierls_reference.py::TestSphereKMatrixElementwise``
   — element-wise K[i, j] vs an independent shell-average reference at
   n_ang=64, n_rho=32, p=3 with n_panels=2; all diagonal-entry rel diffs
   gate at 1e-5. Companion test asserts monotone non-oscillating
   convergence under (n_ang, n_rho) refinement.

   **Fix:** Two new geometry methods on ``CurvilinearGeometry`` —
   ``rho_crossings_for_ray`` (panel-boundary crossings along a ray) and
   ``omega_tangent_angles`` (tangent critical angles per observer).
   ``build_volume_kernel`` now subdivides the ρ integration at each
   crossing *and* the ω integration at each tangent angle, applying
   independent GL rules on each sub-interval. See issue #114.

   **Lesson:** Row-sum conservation tests are systematically blind to
   basis-individual quadrature errors that cancel under partition of
   unity. Element-wise K[i, j] verification with at least two
   *mathematically-independent* references (shell-average + polar-form)
   is required for curvilinear Peierls assembly. Multi-dimensional
   Nyström also needs *each* integration dimension audited for kinks —
   ρ-crossings were the obvious candidate, but the ω-tangent bifurcation
   is equally load-bearing and easy to miss.

.. error-entry:: ERR-030
   :title: Peierls rank-N white-BC: mode-0/mode-n≥1 normalization mismatch

   **Status:** dormant — every catcher is withdrawn under #506

   **Failure mode:** #1 Wrong formula — inconsistent normalization
   between two integrand factors that look like the same partial-current
   moment but are not.
   **Date:** 2026-04-25
   **Solver:** CP / Peierls curvilinear rank-N closure
   (``orpheus.derivations.peierls_geometry.build_closure_operator``,
   peierls_geometry.py:3618-3642).

   **Bug:** The rank-N Marshak white-BC closure routes mode 0 through
   the legacy ``compute_P_esc / compute_G_bc`` (no surface Jacobian,
   the isotropic-escape-probability form) while modes ``n ≥ 1`` use
   ``compute_P_esc_mode / compute_G_bc_mode`` (with the canonical
   ``(ρ_max/R)²`` surface-to-observer Jacobian). The two forms live in
   **different normalization spaces** for the partial-current expansion
   moment ``J_n = ∫ μ·P̃_n(μ) ψ⁺ dμ`` and therefore cannot be summed
   into a single rank-N ``K_bc = Σ_n u_n ⊗ v_n`` consistently.

   The mismatch was introduced as a deliberate compromise (documented
   in the function docstring as "for bit-exact rank-1 regression") so
   that ``n_bc_modes = 1`` would reproduce the existing rank-1 Mark
   behavior bit-exactly. In single-region solid cells the mismatch is
   hidden because the legacy mode-0 was historically calibrated to make
   the rank-1 Mark closure approximately right; adding mode-1 then
   adds a small *Marshak* correction that lands the 1R rank-2 within
   1 % of ``k_inf``. The published 2026-04-18 1G/1R rank-N table at
   ``peierls_geometry.py`` lines 3934-3961 records this as a "rank-N
   converges" claim — but those numbers were achieved by the
   legacy/canonical hybrid that is now demonstrably wrong in MR.

   **Impact:** Sphere 1G/2R fuel-A inner / moderator-B outer
   (``LAYOUTS=["A","B"]``, ``radii=[0.5, 1.0]``, ``σ_t=[1, 2]``) gives:

   - rank-1 Mark: ``k_eff = 0.551`` vs ``k_inf = 0.648`` → -15 %
     (acceptable Mark closure floor)
   - **rank-2 Marshak: ``k_eff = 1.015`` → +57 % (sign flip)**
   - rank-3..8: ``k_eff`` plateaus at 1.08 → +67 %, NOT converging

   Cylinder 1G/2R rank-2 also degrades to +18 % (smaller because Issue
   #112 Phase C cyl Ki_{k+2} normalization adds a separate floor that
   masks the underlying mode-0 mismatch).

   Replacing legacy mode-0 with the canonical ``compute_P_esc_mode(n=0)``
   gives a uniformly *worse* result in 1R (rank-2 = -29 %) — the proper
   fix requires re-derivation of the rank-N partial-current expansion
   end-to-end so mode 0 and mode ``n ≥ 1`` live in the same basis.
   Tracked in Issue #132.

   **How it hid from higher-level tests:**

   - All existing rank-N tests in ``tests/gates/derivations/test_peierls_rank_n_bc.py``
     exercise 1G × 1R only. The 1R control gives rank-2 = -1.10 % on
     sphere — a deceptive "convergence" that masked the mismatch.
   - The conservation row-sum test
     (``tests/gates/derivations/test_peierls_rank_n_conservation.py``) uses
     uniform Σ_t = 1, where ``K · 1 = 1`` holds by construction. The
     identity does NOT generalize to piecewise Σ_t (it becomes an
     integrated identity, not pointwise), so the test is structurally
     blind to MR mismatches.
   - The 2026-04-22 falsification of the rank-N per-face hollow Class A
     closure (research log L21) closed the rank-N path against the F.4
     reference, but explicitly never audited Class B (solid). The
     N=1 ``boundary="white_f4"`` collapse for solid cells was treated
     as the "shipped" Class B closure — except the rank-N branch was
     still callable through ``boundary="white_rank1_mark"`` with
     ``n_bc_modes ≥ 2`` and silently broken.

   **L1 tests that catch it:**

   - ``tests/gates/derivations/test_peierls_rank_n_class_b_mr_mg.py::test_class_b_mr_catastrophe_sphere_1g_2r_rank2``
     (XFAIL, strict=True) — pins the +57 % sphere catastrophe
   - ``::test_class_b_mr_catastrophe_cylinder_1g_2r_rank2`` (XFAIL,
     strict=True) — pins the +18 % cylinder analog
   - ``::test_class_b_mr_routing_invariance_uniform_sigma`` — passes
     today, regression gate against accidental introduction of an
     ``len(radii) > 1`` routing divergence even at uniform σ_t

   **Fix:** Pending. Issue #132 tracks the re-derivation work.
   Candidate paths: (a) a canonical mode-0 partial-current
   normalization that reduces to Mark at ``n_bc_modes = 1``, OR (b)
   replacing rank-N with the Sanchez & McCormick 1982 §III.F.1
   partial-current-moment basis end-to-end (Eqs. 165-169), OR (c)
   the Knyazev 1993 Ki_{2+k} polynomial expansion for cylinder
   (Issue #112 Phase C, may share root).

   **Lesson:** A "rank-N converges" claim must be verified at MR×MG —
   single-region single-group passing rates are degenerate evidence
   because two structurally-different normalizations can produce the
   same ``k_eff`` by historical calibration. For any partial-current-
   moment closure, the rank-1 → rank-2 step must hold across
   ``radii=[1.0]`` AND ``radii=[0.5, 1.0]`` with non-trivial Σ_t
   breakpoints. The Issue #131 anti-pattern audit ("does the multi-
   region branch silently differ from the single-region branch?")
   must be performed for every closure primitive, not just the volume
   kernel.

.. error-entry:: ERR-031
   :title: Test calls compute_P_ss_cylinder with radii/sig_t arguments swapped


   **Failure mode:** #1 Wrong formula — positional argument inversion;
   masked by the function not validating its inputs at the time the test
   was written.
   **Date:** 2026-04-29
   **Solver:** CP / Peierls cylinder P_ss
   (``orpheus.derivations.peierls_geometry.compute_P_ss_cylinder``,
   test ``tests/gates/cp/test_cylinder_pss.py::test_pss_multiregion_layer_order_matters_for_grazing_chords``).

   **Bug:** ``compute_P_ss_cylinder`` has signature ``(radii, sig_t, *,
   n_quad, dps)``. The test was passing ``compute_P_ss_cylinder(sig_t,
   radii, n_quad=64)`` — first arg the cross-section vector, second arg
   the radii. Pre-Issue #134, this silently produced a numerically
   wrong P_ss because:

   - ``radii = np.array([0.1, 2.0])`` (the intended ``sig_t``) — happened
     to be strictly increasing, so neither the "strictly increasing" nor
     "all positive" guards triggered;
   - ``sig_t = np.array([0.5, 1.0])`` (the intended ``radii``) — used as
     per-region cross sections in the τ build.

   The test compared two such broken calls against each other. Because
   both were broken in the same way (same argument inversion), the
   **ratio** ``p_thick_inner / p_thin_inner`` was still order-of-
   magnitude consistent with the test's qualitative claim ("> 5×
   asymmetry under sig_t swap"), so the assertion passed. The test
   was numerically meaningless — every value in the ratio was computed
   on a permuted-input integrand — but the ratio test held by accident.

   **Impact:** None on production code (production callers all pass
   keyword args or correct positional order). Test reported PASS for
   months while exercising a wrong code path. Caught at Issue #134
   when the chord_quadrature recipe migration introduced an upstream
   ``radii must be strictly increasing`` validation that triggered on
   ``[2.0, 0.1]`` (the second test call's intended-sig_t now decreasing
   from positional inversion).

   **How it hid from higher-level tests:**

   - The test imports ``compute_P_ss_cylinder`` directly and exercises
     it in isolation; no integration test covered this specific call.
   - The function had no upstream validation that ``radii`` was
     strictly increasing — so non-monotone "radii" silently flowed
     through ``chord_half_lengths`` to produce nonsense chord lengths
     rather than raising.
   - The qualitative-ratio assertion ``> 5×`` is loose enough that
     even a mis-permuted integrand can satisfy it.

   **L0/L1 tests that catch it:**

   - After Issue #134 migration: the test now raises
     ``ValueError: radii must be strictly increasing, got [2. 0.1]``
     at the ``chord_quadrature`` contract.
   - After test-bug fix (this commit): the test passes with the right
     args and verifies the qualitative ratio claim properly.

   **Fix:** ``tests/gates/cp/test_cylinder_pss.py:164-170`` — swap the
   positional args to match ``compute_P_ss_cylinder(radii, sig_t, ...)``.

   **Lesson:** Contract validation upstream of consumers catches bugs
   that loose qualitative tests miss. Recipes that validate inputs at
   construction (this is the ``Quadrature1D`` contract pattern) push
   errors leftward — into clear failures at the test boundary instead
   of silent numerical drift in the integrand. The Issue #134 migration
   caught a year-old test bug as a side effect of routing CP through
   the recipe.

.. error-entry:: ERR-032
   :title: Slab white-BC analytical reference: wrong ∫E₂ antiderivative (factor-of-two algebra bug)


   **Failure mode:** #1 Wrong formula — wrong exponential-integral
   antiderivative used to evaluate the partial-current balance for the
   slab white-BC closed form.
   **Date:** 2026-04-20 introduced (commit ``2538cfe``); caught
   shortly after when the first-order ``K_bc`` row-sum identity was
   exercised against the new analytical reference.
   **Solver:** Peierls slab, white-BC analytical reference
   (``orpheus.derivations.continuous.peierls_nystrom.reference.slab_uniform_source_white_bc_analytical``).

   **Bug:** Commit ``2538cfe`` shipped the closed form

   .. code-block::

       φ_wrong(x) = (1/(2 Σ_t)) · [2 + (2β − 1) · (E_2(τ) + E_2(τ'))]
       β = (1 − E_3(Σ_t L)) / (1 − 2 · E_3(Σ_t L))

   obtained from ``J^+(L)|_vol = (1/(2 Σ_t)) · (1 − E_3(τ_L))`` — which
   uses the wrong antiderivative identity ``∫E_2 = 1 − E_3``. The correct
   identity is ``∫E_2 = ½ − E_3``, and the algebraic simplification
   ``(½ − E_3)/(1 − 2 E_3) = ½`` collapses ``J^-`` to the constant
   ``1/(4 Σ_t)``, giving ``φ ≡ 1/Σ_t`` exactly (the Wigner-Seitz identity
   for a uniform absorber cell).

   **Why two "independent" derivations agreed at 1e-39:** A fixed-point
   diagnostic of the partial-current balance was used as the
   "independent" cross-check for the analytical formula. Both the
   analytical derivation **and** the fixed-point iteration applied the
   same wrong antiderivative when reducing volume integrals of ``E_2`` to
   ``E_3``. They converged to the same wrong number to machine precision
   because they shared a factor-of-two algebra mistake — not because
   either was right. **Lesson generalises beyond this bug:** "two
   independent derivations agreeing at 1e-39" is worthless evidence if
   both derivations share an upstream identity.

   **Impact:** No production code consumed ``φ_wrong`` (it was a fresh
   analytical reference, not a solver). The bug was caught before any
   downstream rank-N or MR code was wired to it.

   **How it hid from higher-level tests:** The reference was new — there
   were no upstream consumers to drive it through a regression. The
   fixed-point cross-check that "should have" caught it was structurally
   unable to catch it (same factor-of-two error in both branches). Only
   exercising the row-sum identity ``Σ_j K_{ij} · 1 = ∫_0^L ½ E_1(Σ_t |
   x_i − x'|) dx' = (1/(2 Σ_t)) [2 − E_2(τ_i) − E_2(τ_i')]`` — a
   *different* analytical identity, derived from a *different* integrand
   (the kernel itself, not its volume integral) — exposed the
   disagreement: factor ``~ 2.2`` between row-sum from ``K`` and
   ``φ_wrong``.

   **Tests that catch it** (re-pointed 2026-09-25, #405 / #506). The
   catchers are adjudicated by re-introducing the documented defect: a
   pytest plugin rebinds ``slab_uniform_source_white_bc_analytical`` to
   ``φ_wrong`` in every module binding (2 rebinds) and the suite is run
   under ``python -O -m pytest``.

   - ``tests/gates/derivations/test_peierls_reference.py::TestSlabWhiteBCInfiniteMediumIdentity``
     (``l0``, ``catches("ERR-032")``): the closed form against the
     Wigner–Seitz infinite-medium balance ``Σ_t φ = S``, which shares no
     antiderivative with it. Red 4 of 4 under the defect.
   - ``tests/gates/derivations/test_peierls_reference.py::TestSlabWhiteBCPartialCurrentBalance``
     (``l1``, ``catches("ERR-032")``): the closed form against the
     Peierls equation plus the Mark partial-current balance, every volume
     integral by ``mpmath.quad`` (no antiderivative identity anywhere),
     pointwise over 4 ``(L, Σ_t)`` cells × 5 positions, dps 30, relative
     bound ``1e-24``. Red 20 of 20 under the defect; the weakest signal
     is ``5.2e-13`` (the ``(L, Σ_t) = (100, 0.5)`` interior), against an
     honest floor of ``3.9e-31``.

   The identity itself is proven symbolically by
   ``tests/gates/derivations/test_peierls_white_slab_symbolic.py``
   (``foundation``, SymPy origin
   ``orpheus.derivations.continuous.peierls_nystrom.origins.white_slab``):
   ``½ − E_3`` and ``1 − E_3`` have the same derivative ``E_2``, and only
   the first vanishes at ``τ = 0``. It evaluates no code, so it carries
   no ``catches`` marker.

   Until 2026-09-25 this paragraph credited
   ``TestSlabKernelRowSum::test_row_sum_matches_analytical_uniform_source``.
   That row calls the *vacuum-BC* closed form
   (``slab_uniform_source_analytical``), never the white one, and it
   stayed green with the defect re-introduced: its marker was a phantom
   and was removed. The row-sum disagreement it records was the
   historical first fingerprint, not a standing catcher.

   **Fix:** Re-derive ``J^-`` with the correct antiderivative; the result
   collapses algebraically to ``φ ≡ 1/Σ_t`` (uniform Wigner-Seitz). The
   shipped function in
   ``orpheus.derivations.continuous.peierls_nystrom.reference.slab_uniform_source_white_bc_analytical``
   returns this constant. See ``docs/theory/references/peierls_nystrom.rst``
   ``§White-BC analytical flux — slab`` (the canonical derivation; the
   "History of the algebra bug" subsection in that page now points at
   this catalog entry).

   **Lesson:** Cross-checks must be *structurally* independent, not just
   *procedurally* independent. A fixed-point iteration written in
   parallel with an analytical derivation is procedurally independent
   (different code paths) but structurally coupled (both reduce the same
   class of integrals using the same antiderivative table from the same
   human's working memory). The most reliable cross-checks come from a
   different integrand or a different identity — not the same identity
   written in two ways. Apply at every analytical-reference shipping
   point: pick the cross-check from the *kernel* (row-sum, balance) and
   the *closed form* (eigenvalue, asymptotic limit) — not two
   derivations of the same closed form.

.. error-entry:: ERR-033
   :title: Peierls slab single-surface aggregate: finite-N GL fall-through where ½·E₂(τ) closed form applies


   **Failure mode:** #3 Missing factor — finite-N Gauss–Legendre branch
   left in place where a closed-form exponential-integral identity reduces
   the integrand exactly.
   **Date:** 2026-04-23 (audit; Issue #131 follow-up).
   **Solver:** CP / Peierls slab single-surface aggregate
   (``orpheus.derivations.peierls_geometry.compute_P_esc`` /
   ``compute_G_bc``, peierls_geometry.py around lines 1350 and 1448).

   **Bug:** Issue #131 (commit ``3b0b2c9``) replaced finite-N GL with
   the closed form ``½·E_2(τ_total)`` in the per-face primitives
   ``compute_P_esc_outer`` / ``compute_P_esc_inner`` /
   ``compute_G_bc_outer`` / ``compute_G_bc_inner`` for slab-polar at
   ``len(radii) > 1``. The legacy single-surface aggregates
   ``compute_P_esc`` / ``compute_G_bc`` — which are still reachable
   from ``build_white_bc_correction`` and from
   ``build_closure_operator(reflection="marshak")`` mode-0 on the
   ``boundary="white_rank1_mark"`` legacy rank-1 single-surface layout
   — retained the original finite-N GL branch on the
   ``len(radii) > 1`` path. The slab angular integral has the form
   ``∫_0^1 f(µ)·exp(-τ/µ) dµ`` with τ piecewise-constant in σ_t (and
   therefore µ-independent), so it IS closed-form as ``E_n``
   regardless of ``n_regions``. Finite-N GL leaves a
   ~4 × 10⁻³ to 6 × 10⁻⁵ relative error that decays only as O(N⁻²)
   in the GL node count.

   **Impact:** None on the shipped 2026-04-23 ``peierls_slab_2eg_2rg``
   reference (it routes through ``white_f4`` and bypasses the legacy
   aggregates entirely). Any user selecting
   ``boundary="white_rank1_mark"`` on a multi-region slab hits the
   same residual GL artefact that Issue #131 patched on the per-face
   primitives.

   **How it hid from higher-level tests:**

   - The shipped ``peierls_slab_2eg_2rg`` reference uses ``white_f4``,
     so the entire ``boundary="white_rank1_mark"`` × multi-region path
     was untested.
   - The per-face Issue #131 fix landed alongside an ``len(radii) == 1``
     guard test, but the audit did not extend to the legacy
     ``compute_P_esc`` / ``compute_G_bc`` callers — they share the
     ``slab-polar`` dispatch but not the same branch.

   **Test that catches it:**
   ``tests/gates/derivations/test_peierls_slab_legacy_aggregate.py::TestSlabSingleSurfaceVsPerFaceAggregate``
   (``@pytest.mark.foundation`` + ``@pytest.mark.catches("ERR-033")``,
   promoted 2026-04-30 from
   ``derivations/diagnostics/diag_l131a_single_surface_slab_multi_region.py``).
   Its two methods — ``test_compute_P_esc_matches_per_face_sum`` and
   ``test_compute_G_bc_matches_per_face_sum`` — assert the structural
   per-face decomposition ``compute_P_esc == compute_P_esc_outer +
   compute_P_esc_inner`` (and the ``compute_G_bc`` twin) on multi-region
   slabs at ``rel_err < 1e-12``: the identity that holds once both legs
   share the closed-form route, and that reproduces the
   4 × 10⁻³ → 6 × 10⁻⁵ bit-deficit on the legacy aggregates without the
   fix.  The marker is ``foundation``, NOT an L-level: the claim is an
   algebraic identity between two primitives, not a claim about a
   solver's answer.  (An earlier draft of this entry pointed at an
   ``Issue #131 multi-region slab test`` in a
   ``test_peierls_slab_multiregion`` module under ``tests/gates/derivations/``.
   No such file was ever committed — ``git log`` knows no such path —
   so that pointer was aspirational, never a record; the gate that
   shipped is the one above.)

   **Fix:** Replace the ``len(radii) > 1`` branch in
   ``compute_P_esc`` / ``compute_G_bc`` with the closed form
   ``½·(E_2(τ_inner) + E_2(τ_outer))`` (and the corresponding ``2·`` form
   for ``compute_G_bc``) using the same ``_slab_tau_to_{inner,outer}_face``
   primitive as the per-face fix — identical math, identical precision,
   no new quadrature.

   **Lesson:** When a closed-form identity has been applied to one of
   several call sites that share the same integrand class, treat the
   remaining call sites as suspects until each one is audited. The
   ``compute_P_esc`` / ``compute_G_bc`` aggregates and the
   ``compute_P_esc_outer`` / ``compute_P_esc_inner`` per-face forms
   both dispatch on ``kind == "slab-polar"`` and both compute
   ``∫_0^1 f(µ)·exp(-τ/µ) dµ`` with µ-independent τ — they should have
   been fixed in the same commit. Generalises Probe-Cascade rule
   "closed-form detection" (Issue #131 Sphinx ``§theory-peierls-slab-polar-g5-diagnosis``):
   **any slab angular integral with µ-independent τ is closed-form as
   E_n regardless of n_regions, and finite-N GL on such an integrand
   is a bug, not a tolerance choice.** Curvilinear angular integrals
   (τ depends on µ through the chord ρ_max) remain irreducible —
   this rule applies ONLY to slab-polar.

   **Related-pattern audit:** The 19 finite-N GL call sites in
   ``peierls_geometry.py`` for curvilinear angular integrals
   (lines 1378, 1476, 1504, 1528, 1675, 1763, 1838, 1918, 1997, 2021,
   2096, 2120, 2188, 2265, 2516, 2582, 2751, 2839, 2867) are
   correctly finite-N because τ = σ_t · ρ_max(r_i, cos Ω, R) depends
   on Ω. ``build_volume_kernel`` finite-N is explicitly exempted on
   the same grounds. W transmission integrals use adaptive
   ``mpmath.quad`` and are correct by design.

.. error-entry:: ERR-034
   :title: Slab Variant α first-leg trajectory: missing µ factor in x_traj parametrisation


   **Failure mode:** #6 Convention drift — the chord arclength
   parameter ``s`` was used to advance the position with NO direction-
   cosine factor (``x_traj = x - s`` instead of ``x_traj = x - μ·s``),
   silent for any uniform-source test.
   **Date:** 2026-05-02 (Phase-3B method-of-images dispatch).
   **Solver:** Slab Variant α Green's function reference, both
   Phase-3A symmetric (``greens_function_slab.py::_apply_operator_slab``)
   and the inherited Phase-3B asymmetric-slab module
   (``greens_function_slab_asymmetric.py::_apply_operator_slab_asymmetric``),
   both under ``orpheus/derivations/continuous/trajectory_resolvent/``.
   The family was retired at P1 step (e2) of the characteristic reference
   campaign (#405, 2026-10-10); its successor is the characteristic
   reference (:doc:`/theory/references/characteristic`).

   **Bug:** The first-leg backward chord parametrisation per the
   transport equation's formal solution along characteristics is
   ``x_back(s) = x - μ·s`` (1D slab, μ = direction cosine). The Phase-3A
   code wrote ``x_traj = x - s_pts_first`` (no μ factor), incorrectly
   treating arclength ``s`` as x-distance. The exponential factor
   ``exp(-σ_t · s_pts_first)`` IS arclength-correct (σ_t × arclength is
   the correct optical depth weighting), so the bug is purely in the
   position-lookup of the source ``q(x_traj(s))`` — INVISIBLE for any
   spatially uniform ``q``.

   **Impact:** For non-uniform source profiles (which arise during
   the eigenvalue iteration on a non-uniform flux), the F integral
   evaluates ``q`` at the wrong positions along the chord, producing a
   biased operator with a different fixed point than the correct
   operator. Phase-3A vacuum α=0 k_eff was off by ~21% relative
   (0.130 vs corrected 0.157 at fuel-A τ_L=5). The asymmetric Phase-3B
   method-of-images test caught the bug because it requires the
   asymmetric eigenmode to peak AT the reflective wall x=0 — the
   buggy parametrisation gave a peak at x≈0.16, ~5% relative k_eff
   error vs the symmetric vacuum reference, neither of which Phase-3A
   exercised.

   **How it hid from higher-level tests:**

   - Phase-3A V_α1_slab (closed slab α=1) uses constant source ``q =
     Σ_s`` — ``q(x_traj)`` is the same value regardless of x_traj
     parametrisation. The bug is invisible.
   - Phase-3A vacuum α=0 self-consistency test only checked
     ``0.45 < k_eff/k_inf < 0.85`` (a wide band). The 21% systematic
     offset was within the band.
   - The vacuum slow-convergence floor (5e-4 between (24,40,96) and
     (32,56,128) grids) was REINTERPRETED as a quadrature limitation
     in the Phase-3A closeout memo. With the fix, vacuum converges
     faster (the slow floor was the bug's spatial bias being slowly
     resolved as the Spline interpolation got finer).

   **Which test catches it.** The defect's code is retired, so the
   catchers are the characteristic reference's method-of-images pair (the
   step (e1b) successors of the old row):
   ``tests/gates/derivations/test_characteristic_albedos.py::test_a_mirror_is_the_symmetry_plane_of_the_doubled_vacuum_slab``
   (k of the slab [0, 1] under a mirror at 0 and vacuum at 1 equals k of
   the vacuum slab [0, 2], to 1e-8) and
   ``tests/gates/derivations/test_characteristic_albedos.py::test_the_mirrored_slabs_flux_is_twice_the_doubled_slabs_right_half``
   (:math:`\phi_{\rm half}(x) = 2\,\phi_{\rm doubled}(1 + x)` at four
   points, every group, to 1e-4), both tagged
   ``@pytest.mark.catches("ERR-034")``. The defect re-dropped into the
   characteristic reference's slab line (``[M]`` 2026-10-10, the step
   (e1b) battery, ``scratch/characteristic_architecture/p1_step_e/ta_e1b/``)
   reddens them three ways. As catalogued (:math:`x - s`), positions leave
   the body and every row reds through a singular loss form, a red for a
   structural reason. In class (:math:`x - \mu|\mu|s`), 2 of 4 rows red by
   value (the two-group rows: k 4.68 against 13.96) and 2 of 4 by
   ``NoFundamentalMode`` (the one-group rows). With the position advanced
   by :math:`0.999\,\mu s`, the value witness, 4 of 4 red by value (the
   two-group k 0.66648 against 0.66662). Unlike the old family's
   collocation, the characteristic reference's Galerkin assembly transports
   each basis function, so a flat emission no longer hides the defect: the
   closed slabs of the :math:`k_\infty` floor red under the in-class arm
   too (6 of 6).

   The original catcher was
   ``test_method_of_images_reflective_vacuum_equals_double_vacuum`` in the
   ``test_peierls_greens_function_slab_asymmetric_solver`` module, then
   under ``tests/gates/derivations/``, retired with the family. It required
   the asymmetric [0,1] reflective-vacuum eigenvalue to equal the symmetric
   [0,2] vacuum-vacuum eigenvalue to ≤ 1e-7; the buggy version differed by
   ~5 % relative. That identity compares two posings of one reference, so
   it is blind to any error the two posings share: ``[M]`` 2026-10-10
   (``probes/probe_pred_succ.log`` of the same record), the old family's
   one-group mirror-vacuum slab at its row's resolution
   (:math:`n_x = 32`, :math:`n_\mu = 32`, 64 trajectory points) read
   k = 0.0584228 against the characteristic reference's 0.0584537, a
   5.3e-4 relative difference, while the identity held to 1e-7. The
   Peierls–Nyström slab [0, 2], an E\ :sub:`1` kernel with no lines,
   converges onto the characteristic value (0.05845381 at 8 panels of
   order 6, 0.05845368 at 12 of order 8), a probe and not a gate. The
   successor pair carries the same blindness by construction. No gate pins
   this fixture's value; the nearest value gate is the withdrawn (#506)
   Nyström row on the one-group vacuum slab [0, 10],
   ``tests/gates/derivations/test_characteristic_nystrom_withdrawn.py::test_the_vacuum_slabs_k_is_the_nystrom_slabs``.

   **Fix:** Replace ``x_traj = x - s_pts_first`` with ``x_traj = x - mu *
   s_pts_first`` for μ > 0, and ``x_traj = x + abs_mu * s_pts_first``
   for μ < 0. Applied to both Phase-3A and Phase-3B modules in the
   Phase-3B integration commit.

   **Lesson:** The transport equation's characteristic parametrisation
   along arclength s in direction Ω̂ has Δr = s·Ω̂ (vector). In 1D, this
   means Δx = s·μ — NOT Δx = s·sign(μ). The factor of μ matters for
   ANY non-uniform source / non-trivial flux profile. **A test
   exercising non-trivial spatial profiles (mesh-refinement on a
   heterogeneous problem, or a method-of-images consistency check)
   catches this immediately; uniform-source-only tests are blind by
   construction.**

   This is a slab-specific instance of the same "trajectory
   parametrisation must respect the direction-cosine chain rule"
   pattern as ERR-006 (curvilinear sphere α-recursion + ΔA/w bug).

.. error-entry:: ERR-035
   :title: Slab Variant α symmetric closure: heuristic α·B_period/(1-α²·e^{-2τ}) is wrong at intermediate α


   **Status:** **FIXED 2026-05-02** by delegating Phase-3A symmetric
   slab to the Phase-3B rank-2 path at :math:`\alpha_L = \alpha_R =
   \alpha`. See "Fix" section below.

   **Failure mode:** #1 Sign flip / convention drift — the symmetric
   rank-1 closure was constructed by analogy with sphere/cylinder
   (applying ``alpha_per_period = α²`` for the 2-bounce-per-period
   geometry) without re-deriving from first principles. The
   analogical formula coincides with the correct closure ONLY at
   α∈{0, 1} corners.
   **Date discovered:** 2026-05-02 (Phase-3B reduce-to-symmetric
   consistency check).
   **Date fixed:** 2026-05-02 (delegation refactor, same day).
   **Solver:** Slab Variant α Green's function reference, Phase-3A
   symmetric (``greens_function_slab.py::_apply_operator_slab`` calling
   ``apply_variant_alpha_closure(... alpha_per_period=α²)`` with the
   full out-and-back bounce-period B integral), under
   ``orpheus/derivations/continuous/trajectory_resolvent/``. The family was
   retired at P1 step (e2) of the characteristic reference campaign (#405,
   2026-10-10); its successor is the characteristic reference, whose
   closure is derived once for every wall pair
   (:doc:`/theory/references/characteristic`).

   **Bug:** The Phase-3A heuristic closure

       ψ_surf = α · B_period / (1 - α² · e^{-2τ})
       where B_period = ∫_0^{2L/\|μ\|} q · e^{-σ_t · s} ds (no α factor)

   does NOT match the first-principles rank-2-at-symmetric closure

       ψ_surf = α · B / (1 - α · e^{-τ})
       where B = ∫_0^{L/\|μ\|} q · e^{-σ_t · s} ds (single transit)

   — EXCEPT at α=1 (closed slab, where (1-e^{-τ})(1+e^{-τ}) =
   1-e^{-2τ} collapses both forms to q/Σ_t for constant source) and
   α=0 (vacuum, where both reduce to F). The first-principles
   derivation is documented in the Phase-3B closeout memo: starting
   from ``ψ_L^+ = α_L · ψ(0, -μ̂)`` and tracing the trajectory
   explicitly through both walls yields the correct rank-2 closure,
   which under symmetric BC reduces to ``α · B / (1 - α · e^{-τ})``
   when the two one-transit outflows are equal (B_LR = B_RL, a source
   symmetric about the mid-plane); otherwise the symmetric slab's inflow
   is the general rank-2 cycle (``peierls-greens-slab-asym-closure``,
   :doc:`/theory/references/characteristic_origins`).

   **Impact:** For 0 < α < 1 (partial-reflection BCs that are common
   in real reactor problems), Phase-3A k_eff is off by ~1.3e-4 relative
   at α=0.5 (fuel-A τ_L=5). Phase-3B's Branch-1 SymPy V_α2_slab_asym
   proves the discrepancy algebraically: rank-2 at α_L=α_R=α gives
   ``(T_11 + T_12) = 1/(1 - α·e^{-τ})``, NOT ``(1 + e^{-τ})/(1 - α²·e^{-2τ})``
   that the Phase-3A formula encodes.

   **How it hid from higher-level tests:**

   - Phase-3A V_α1_slab uses constant source — both formulas reduce
     to q/Σ_t, agreement at machine precision masks the heuristic.
   - Phase-3A vacuum-only and closed-only tests exercise α∈{0,1}
     corners only; intermediate α was never tested.
   - Phase-3A's MG-2G-asymmetric test uses α=1 (closed asymmetric
     scattering matrix detector); α<1 path was never multi-group
     tested.
   - The 22 Phase-3A tests are all blind to the discrepancy by
     construction — none of them stress the closure formula at
     intermediate α with a spatially non-uniform eigenmode.

   **Which test catches it.** The defect's code is retired, so the
   catchers are two rows of the characteristic reference, tagged
   ``@pytest.mark.catches("ERR-035")``:
   ``tests/gates/derivations/test_characteristic_closure.py::test_the_inflow_is_the_unfolded_wall_by_wall_sum``
   (the closed cycle of a line's walls equals the backward path unfolded
   wall by wall, on seeded abstract optical depths and source integrals,
   nine amplitude pairs including the equal pair (0.5, 0.5)) and
   ``tests/gates/derivations/test_characteristic_transport.py::test_the_closed_angular_flux_is_the_unfolded_backward_path``
   (the angular flux on a closed line against an mpmath march through each
   wall; its ``slab_symmetric_half`` case is this entry's regime, the
   symmetric slab at albedo 0.5 on both walls under a non-symmetric
   source). The defect re-dropped (``[M]`` 2026-10-10, arm ``err035`` of
   the step (e1b) battery, ``scratch/characteristic_architecture/p1_step_e/ta_e1b/``:
   the once-around term of a rank-2 line read without the inner wall's
   amplitude, over the same denominator) reddens 8 of the first test's 9
   rank-2 rows (every amplitude pair but the vacuum pair) and none of its
   9 rank-1 rows, and every rank-2 case of the second (5 of its 7 cases
   after step (e1b) added the cylinder's two). The rank-1 rows stay green
   because the old rank-1 closure was honest.

   The original catcher was
   ``test_rank1_path_now_agrees_with_rank2_via_delegation_after_ERR035_fix``
   in the ``test_peierls_greens_function_slab_asymmetric_solver`` module,
   then under ``tests/gates/derivations/``, retired with the family. It was
   originally ``test_rank2_vs_rank1_at_intermediate_alpha_documented_discrepancy``
   with a ``[5e-5, 5e-4]`` disagreement gate; after the fix it asserted
   ≤ 1e-12 relative agreement at α = 0.5 between the symmetric and the
   asymmetric slab paths.

   **Fix (applied 2026-05-02):** Refactored
   ``solve_greens_function_slab`` and ``solve_greens_function_slab_mg``
   into thin wrappers that delegate to
   ``solve_greens_function_slab_asymmetric{,_mg}`` at α_L=α_R=α. The
   heuristic ``_apply_operator_slab``, ``_first_leg_chord_slab``, and
   ``_bounce_period_chord_slab`` helpers were deleted (dead code after
   delegation — keeping them as "alternative paths" would re-create
   the very pattern this fix removes). The Phase-3A public API
   (``SlabGreensResult``, ``SlabGreensMGResult``, the two solver
   entrypoints) is preserved via re-wrap of the asymmetric result
   into the original dataclass shape. Net effect: all Phase-3A code
   paths now use the first-principles single-transit closure
   :math:`\alpha\cdot B/(1-\alpha\,e^{-\tau})`.

   **Side effects of the fix:**

   - The Phase-3A vacuum α=0 convergence floor improved
     dramatically: pre-fix the floor was ~5e-4 between (24,40,96)
     and (32,56,128) grids and was misattributed to slow GL
     quadrature; post-fix the same finest pair self-consistency
     is ~8.85e-6. The improvement comes from ERR-034 (the dominant
     fix at α=0; ERR-035's closure isn't load-bearing at α=0 since
     the closure is bypassed) plus the rank-2 path's single-transit
     B integrals having less integrand variation than the full-
     period integrals. The floor gate in
     ``test_alpha_zero_convergence_floor`` was retightened from 1e-3
     to 5e-5 to match.
   - Phase-3A V_α1_slab k_inf-exactness preserved bit-equal
     (closed slab, constant source — the closure formula difference
     cancels).
   - Phase-3A 2G asymmetric scattering at α=1 → k_inf preserved at
     1e-9 rtol.
   - Sphere and cylinder solvers untouched (they live in separate
     modules and continue to use the rank-1 ``apply_variant_alpha_closure``
     with ``alpha_per_period=alpha``).

   **Lesson:** **Analogical generalisation of a closure formula
   across geometries is an algebraic claim that requires a proof,
   not a substitution.** Phase-3A took the sphere/cylinder rank-1
   form ``α · B_period / (1 - α^N · e^{-N·τ})`` and applied it with
   ``N=2`` to slab on the strength of "slab has 2 bounces per period",
   WITHOUT re-deriving from first principles for the slab geometry.
   The derivation actually requires careful tracking of α factors
   inside the bounce-period source integral — a single α factor does
   appear inside the second-leg term, NOT just as a denominator α².
   **Every Variant α generalisation to a new geometry must include a
   first-principles derivation of the closure on a non-uniform
   source, with the result cross-checked against the rank-2 closure
   at the symmetric corner.**

   This is a meta-instance of ERR-032's "structural-independence
   illusion": Phase-3A had the V_α1_slab algebraic identity AND the
   vacuum α=0 sanity check, both of which agreed with the
   implementation by construction (constant source / α=0). The bug
   hid in the algebraic interpolation between those two corners that
   no test exercised — exactly as ERR-032 hid in the algebraic step
   that two procedurally-independent derivations both inherited from
   the same identity.

.. error-entry:: ERR-036
   :title: Slab Peierls Path A.i: log-singular kernel diagonal truncation in plain GL


   **Status:** **DOCUMENTED 2026-05-03**, with a structurally-distinct
   fix path (Atkinson product-Nyström) implemented and tested. The
   legacy plain-GL path (``slab_scalar_flux_fn_projection``) is left in
   place at its honest 5–7 % tolerance — it is the *plain* baseline;
   the Atkinson path
   (``slab_scalar_flux_fn_projection_atkinson``) is the singularity-aware
   replacement that hits the F_N moment floor.

   **Failure mode:** #3 Missing factor / #4 Factor error — silent
   truncation of the divergent log-singular kernel at the diagonal.
   **Date discovered:** 2026-05-03 (Wave 2-A Path A.i convergence-rate
   investigation).
   **Solver:** ``orpheus.derivations.continuous.fn_method.slab.flux_reconstruction.slab_scalar_flux_fn_projection``
   (Path A.i — power-iterates the Peierls integral operator with plain
   Gauss–Legendre on the (z, μ) tensor product).

   **Bug:** The Path A.i discrete operator builds

       K[i, j] = (c/2) Σ_k (w_μ_k / μ_k) exp(-\|z_i - z_j\| / μ_k)

   with all-positive ``w_μ_k``. After the μ-integral, this should equal
   ``(c/2) E_1(|z_i - z_j|)``, where ``E_1(0+) = +∞`` (logarithmic
   divergence). Off-diagonal (``|z_i - z_j| > 0.05`` mfp) the
   μ-quadrature converges to E_1 at machine precision. **At the
   diagonal** (``z_i = z_j``), the integrand ``(1/μ) exp(0) = 1/μ`` is
   itself singular at μ → 0+; with finite-N Gauss-Legendre nodes on
   (0, 1) the smallest node is ``μ_min ~ 1/n_μ²``, and the sum saturates
   at the *finite* value ``Σ_k w_k / μ_k ≈ −log(μ_min) ≈ 2 log(n_μ)``.
   The discrete kernel is therefore qualitatively wrong at the
   diagonal: a finite truncation of the true ``+∞``. This matches
   Atkinson 1972 §III's textbook scenario for log-singular kernels.

   **Impact:** On the bare-critical 1G isotropic slab (Wave 2-A cases
   Ua-1-0-SL c=1.30, PUa-1-0-SL c=1.50, PUb-1-0-SL c=1.40), the
   discrete eigenmode ``φ(z)/φ(0)`` deviates from the KLL Path B
   reference (Wiener–Hopf factorisation, converged to 1e-10) by:


   .. list-table::
      :header-rows: 1

      * - ``z/a``
        - rel err at ``n_quad_z=128``
      * - 0.0
        - 0 (by normalization)
      * - 0.5
        - 2.0 %
      * - 0.9
        - 3.4 %
      * - 0.99
        - 4.0 %


   The error PEAKS at the slab edges (where the eigenmode's local
   spatial structure is most sensitive to short-range kernel
   contributions) and is roughly UNIFORM across ``c`` in 1.3–1.5.

   **How it hid from higher-level tests:**

   - The existing
     ``test_l1_path_ai_vs_path_b_flux_ratios`` was authored with an
     "honest" tolerance of 5 × 10⁻², which the legacy plain-GL Path
     A.i passes by ~ 2× margin (~ 7e-2 worst-case at n=128). The
     test design admitted the gap as expected ("singularity-aware
     quadrature out of scope"), so the discrepancy was *known but
     unrepaired* rather than missed.
   - The companion ``test_l1_path_ai_convergence_under_refinement``
     only checks ``ratio > 1.2`` for n-doubling (i.e., error decreases
     by any amount), which is consistent with the empirical -0.9
     rate — and would also be consistent with -0.5, -2, or -4
     rates. It cannot distinguish the failure mode.
   - Path A.i was originally pitched as "structurally independent"
     of Path B (KLL): the procedural divergence (BTE power
     iteration in ``(z, μ)`` vs Wiener–Hopf factorisation in
     ν-space) is real, but procedural independence is not the
     same as structural independence (``vv-principles`` §three pillars,
     §6 reference contamination). The true issue is that BOTH
     paths share the underlying integral kernel ``(c/2) E_1``; what
     Path A.i mis-discretises is exactly what Path B
     reconstructs analytically. Saying they "agree to ~ 5 %" is
     cross-implementation agreement at L4 — it carries no
     *correctness* information beyond "both paths see the same
     eigenmode topology".
   - The empirical convergence-rate slope is **−0.9 (close to first
     order with log correction)**, not the literature-predicted **−1/2**
     (Atkinson–Schneider C^{(0,1)} endpoint singularity). The
     ``err·n/log(n)`` doubling-ratio attribution shows the dominant
     rate-limiting factor is the *kernel* diagonal-truncation bug,
     not the *solution* endpoint singularity. The literature memo
     (``scratch/derivations/peierls_log_singular/atkinson_product_nystrom.md``)
     emphasised the latter; the diagnostic cascade (Phase 1.1–1.5)
     established the former is dominant.

   **L1 tests that catch it:**

   - ``tests/gates/derivations/test_atkinson_product_nystrom.py::test_l1_atkinson_vs_kll_5e_minus_4``
     (parametrised over the three Wave 2-A cases) — asserts
     ``sup |err| ≤ 5e-4`` at ``n_panels=64``, ~100× tighter than the
     legacy 5e-2 threshold.
   - ``test_l1_atkinson_high_n_hits_fn_moment_floor`` — asserts
     ``sup |err| ≤ 5e-5`` at ``n_panels=256``, hitting the F_N moment
     reference floor.
   - ``test_l1_atkinson_convergence_rate_better_than_first_order`` —
     asserts the n-doubling error ratio is ``> 2.5`` (i.e. faster than
     first order). The legacy plain-GL would give ~ 1.7–2.0.

   All three are tagged ``@pytest.mark.catches("ERR-036")``.

   **Fix (applied 2026-05-03):** New module
   ``orpheus.derivations.continuous.fn_method.peierls_atkinson_nystrom``
   implementing Atkinson 1972 / 1997 §4.2 product-Simpson rule. The
   log-singular kernel piece is integrated *analytically* against the
   piecewise-quadratic Lagrange basis on each Simpson panel via
   closed-form antiderivatives ``∫ s^k log|t-s| ds`` for ``k ∈ {0, 1, 2}``
   (verified L0 against scipy.integrate.quad with explicit
   singularity points). The ``C^∞`` smooth remainder ``R(τ) = E_1(τ) +
   log τ`` is integrated with standard Simpson. New entrypoints:
   ``slab_scalar_flux_fn_projection_atkinson(...)`` and its ``_ratio``
   companion. The legacy ``slab_scalar_flux_fn_projection`` is
   preserved unchanged for backward compatibility with the existing
   tolerance-explicit tests.

   **Mechanism of the fix:** Product-Nyström replaces the discrete
   operator's qualitatively-wrong diagonal entry (a truncation of
   +∞) with a *correct* one — namely the integral
   ``∫_panel (c/2) (-log|z_i - z'|) L_l(z') dz'`` evaluated in closed
   form, where ``L_l`` is the Lagrange basis. This is exact for the
   log-singular factor against any quadratic trial function. The
   discrete operator therefore reproduces the *integrable* log
   singularity faithfully, and the eigenmode converges at the
   operator's natural Simpson rate (de Hoog–Weiss 1973: ``O(h⁴ log h)``
   on operator norm; on flux ratios the empirical doubling ratios
   are 4×–10× per n-doubling at moderate n, until the F_N moment
   floor is hit at ~ 1e-5).

   **Lesson:** When a discrete kernel is built from a singular
   integrand, the "natural" finite-N quadrature truncation is
   silently incorrect at the singularity. The smoking-gun fingerprint
   is: error converges at "first order with log correction" — ``err *
   n / log(n) ≈ const`` — instead of either (a) machine precision
   (everything's fine), (b) ``1/sqrt(n)`` (Schneider endpoint
   singularity), or (c) ``1/n²`` (Simpson on a smooth integrand). The
   correct fix is product-Nyström — integrate the singular kernel
   analytically against the trial basis, never sample it at zero.
   This pattern WILL recur for the sphere Peierls kernel
   (``r r' / |r-r'|``-style structure also has a log singularity after
   the angular reduction); the new
   ``peierls_atkinson_nystrom`` module is structured to be
   sphere-extensible.

   → numerical-bug-signatures Signature: "log-singular kernel diagonal
   truncation in plain quadrature"; convergence-rate fingerprint
   **``err ~ log(n) / n``**, NOT ``err ~ 1/sqrt(n)``.

.. error-entry:: ERR-037
   :title: Atalay Eq 42 z_0 quadrature endpoint at μ=1: bracket pole 1/(1-μ²) cancels algebraically but slowly under plain mp.quad


   **Status:** **FIXED 2026-05-03**, with a permanent regression test
   (11 cases × Atalay Table 1) that pins z_0(c, f₁=0) to 1e-5 absolute.

   **Failure mode:** #4 Factor error — slow numerical cancellation of an
   endpoint pole misdiagnosed in the Wave 2-B closeout as a "convention
   drift / completeness-sum normalisation discrepancy" with Atalay's
   published form. The actual cause is quadrature endpoint convergence,
   not convention drift.
   **Date discovered:** 2026-05-02 (Wave 2-B parallel waves close;
   1.5% gap on Atalay Table 1).
   **Date diagnosed and fixed:** 2026-05-03 (numerics-investigator
   follow-up cascade).
   **Solver:** ``orpheus.derivations.continuous.case_method.core.extrapolated_endpoint.atalay_z0``
   (Atalay 1997 Prog. Nucl. Energy 31(3), 229-252, Eq 42 — Milne
   extrapolated endpoint for linearly-anisotropic scattering).

   **Bug:** The Atalay Eq 42 integrand is
   $(c/4) \nu_0 g_1(\nu) [d^2(\nu^2)(1+c\nu^2/(1-\nu^2))+3 f_1(1-c)^2 \nu^2 d(-\nu^2)] \ln((\nu_0+\nu)/(\nu_0-\nu))$
   on $\nu \in (0, 1)$. The bracket carries a factor $1/(1-\nu^2)$
   that becomes singular at $\nu = 1$; this pole is algebraically
   cancelled by the $\lambda^2 \sim \ln^2(1-\nu)$ growth in $g_1(\nu)$
   (making the integrand integrable), but the cancellation is
   **inefficient under direct ``mp.quad`` over [0, 1]**. Even at dps=35
   the integral is under-evaluated by 1.5% relative.

   The fix substitutes $\mu = \tanh(t)$, mapping $(0, 1) \to (0, \infty)$
   with a Jacobian $\mathrm{sech}^2(t) = 1 - \mu^2$ that **cancels the
   pole exactly**. The transformed integrand is exponentially decaying
   at $t \to \infty$ ($g_1 \sim 1/t^2$) and ``mp.quad`` resolves it to
   6-7 digits at dps=25 in <1 ms.

   **Impact:**


   .. list-table::
      :header-rows: 1

      * - Output
        - Pre-fix
        - Post-fix
        - Reduction
      * - z_0(c=1.30, f₁=0)
        - 0.535568
        - 0.547144
        - 1.5% → 1e-7
      * - z_0(c=1.10..2.00, f₁=0)
        - 1.5-2% relative
        - 6-7 digit absolute
        - 1e5×
      * - Slab 2d_c, R=0, c=1.30, f₁=0
        - 1.12% relative
        - 0.12% relative
        - 10×
      * - Slab 2d_c, R=0, c=1.50, f₁=0
        - 1.23% relative
        - 0.43% relative
        - 3×
      * - Sphere R_c, c=1.30, f₁=0
        - 0.48% relative
        - 0.001% relative
        - 480×
      * - Slab 2d_c, R=0, c=1.30, f₁=0.10
        - 1.12%
        - 0.14%
        - 8×


   The reflected (R>0) and high-c anisotropic cases retain a residual
   1-4% gap.

   **2026-05-03 update — extended-fix hypothesis FALSIFIED.** The Wave 2-B
   closeout speculated the same μ=tanh(t) substitution should fix the K_j
   moments (``half_range.py::_atalay_K_or_L_moment_value``). A follow-up
   investigation tested this directly:

   - K_j outer scipy.quad CONVERGES fine (rel drift ~1e-11 between
     baseline epsabs=1e-10 and tight epsabs=1e-13). NOT Signature 7 at
     the K_j level.
   - Bottleneck is X(-ν) accuracy: scipy backend has ~1e-3 relative
     error vs mpmath dps=30, propagated as X² into K_j.
   - Atalay Eq 40's X-function integrand carries the same ``1/(1-ν²)``
     bracket pole and cancelling factor ``g_1 ~ 1/log²(1-ν)``. BUT the
     product is **logarithmically divergent** at ν → 1 (primitive
     ∝ -1/log(1-ν), bounded but truncation-dependent).
   - mpmath dps 15→60: X(-0.55) drifts 0.866 → 0.860 (drift 6e-3,
     monotone, slow). Both ``(0,1)`` and ``(0,∞)`` substituted forms give
     finite values that depend on the algorithm's stopping point near
     the endpoint.
   - Implementing μ=tanh(t) in ``_atalay_X_function_scipy`` AND ``_atalay_
     X_function_mpmath`` shifted the gap from 4.40% → 4.44% on R=0.75
     (marginal degradation). Reverted.

   **Conclusion**: this is NOT Signature 7. The residual gap originates
   in the X-function's algorithm-dependent regularisation of a divergent
   integrand. Atalay's Eq 40 is either (a) missing a factor lost in
   typesetting, (b) interpreted under a specific regularisation
   (Cauchy PV or implicit via the Eq 26 definition path), or (c) needs
   the closed-form Case-Plazcek-Hofmann 1961 X-function for isotropic.
   Tracked as separate investigation, regression-pinned by
   ``tests/gates/derivations/test_case_method_x_function.py``; the probe that
   first measured it, ``diag_kj_x_function_divergent_integrand.py``, was
   not preserved in git.

   **How it hid from higher-level tests:**

   1. **L0 tests for z_0 didn't exist.** The Atalay implementation was
      verified at the **derivative level** (V_case.7 SymPy: integrand
      bracket structure matches Eq 42) but not at the **value level**
      against Atalay Table 1.
   2. **The Wave 2-B closeout misdiagnosed the cause** as a
      "Case-Zweifel completeness-sum normalisation discrepancy"
      (citing 1% gap in ``(c/2)·∫g_1·bracket·dν vs 1`` — a separate
      issue, since the Case-Zweifel sum is ``discrete + continuum = 1``
      and the continuum-only integral is supposed to be < 1).
   3. **The slab/sphere critical-thickness tests were tagged as
      ``assert err < 5e-2`` "loose tolerances commensurate with
      implementation accuracy"** — accepting the 1.5% gap as a
      feature rather than investigating.
   4. **The convergence-with-dps signature was buried:**
      z_0 at dps=15 was 0.529, at dps=25 was 0.535, at dps=35 was 0.539
      (slow monotone increase toward 0.547). This screamed
      "quadrature unconverged" but was attributed to "Atalay's
      published form has a different convention."

   **Fingerprint:** Sign-pattern + magnitude scaling: error is
   **uniformly negative** across c (output low by ~1.5-2%), with
   magnitude weakly dependent on c (1.0-2.5% rel), and **decreasing
   with dps but not converging at engineering speed**. This is the
   fingerprint of a slow-convergent endpoint, not a structural error.

   **L1 tests that catch it:**

   - ``tests/gates/derivations/test_case_method_z0.py::test_atalay_z0_table1_isotropic``
     (parametrised over Atalay Table 1's 10 c values) — asserts
     ``abs(z_0 - z_0_atalay) < 1e-5`` at f₁=0. **Tagged**
     ``@pytest.mark.catches("ERR-037")`` for permanent regression
     binding. Promoted from the probe
     ``diag_05_z0_regression_atalay_table1.py``, which was not preserved
     in git.
   - ``test_atalay_z0_consistent_with_milne_form_at_c130`` — cross-checks
     z_0 against Davison's Milne form $z_0 = (\pi/2) u_0 - a_c$
     using Atalay's own Table 2 row. This pin is structurally
     independent of Eq 42 — it only requires that Eq 42 reproduce
     the Milne extrapolated endpoint.

   **Lesson:** When an integrand carries an endpoint pole that
   "algebraically cancels" against another factor, **plain adaptive
   quadrature is NOT sufficient**. The substitution $\mu = \tanh(t)$
   or analogous (Atkinson product-Nyström, Gauss-Jacobi with weight
   matching the singularity) is mandatory. Watch for the fingerprint:
   **slow monotone convergence with dps that fails to converge at
   engineering rate** is a red flag for endpoint behaviour, NOT a
   "different convention." See ERR-036 for the analogous lesson on
   log-singular Peierls kernel.

   **Anti-pattern caught:**

   - Pillar diagnosis: a quadrature accuracy gap masquerading as a
     convention drift makes the convention-bridge investigation a
     red herring. The Wave 2-B closeout asserted "1.5% z_0 gap is
     a normalisation issue, deferred — multi-day fix" — but the
     actual fix was a 1-line variable substitution.

   → numerical-bug-signatures Signature: "Endpoint pole that
   algebraically cancels but slow under plain mp.quad";
   fingerprint: error fixed-sign, weakly c-dependent, slow-convergent
   with dps. Diagnostic probe: substitute the problematic variable
   to push the pole to infinity (tanh, log, or domain-mapping) and
   compare convergence speed.

.. error-entry:: ERR-038
   :title: Atalay 1997 Tables 2-5 first-order Fredholm precision floor at small slab thicknesses


   **Status:** **PAPER LIMITATION CHARACTERISED 2026-05-03** — NOT a code bug.
   This entry documents a *reference* limitation, not a solver defect, and
   exists so future investigators don't re-chase the gap as a bug.

   **Failure mode:** Reference contamination — an apparent 5% gap to a
   published reference (Atalay 1997 Table 2, R=0.99 column) was investigated
   as a solver bug across two earlier closeouts (Wave 2-B and the Front-3
   follow-up). The actual cause is the published reference's own
   documented first-order approximation, which Atalay explicitly states
   "we expect some improvement in the accuracy especially for the small
   slab thicknesses."
   **Date discovered:** 2026-05-03 (Front-3 R=0.99 numerics-investigator
   cascade).
   **Solver:** ``orpheus.derivations.continuous.singular_eigenfunction.slab.solve_case_method_slab_critical``
   (Atalay 1997 Eq 46).

   **Mechanism:** Atalay 1997 §2 (p.236) derives Eq 46 from the full
   Fredholm equation Eq 32 by the explicit step "we here skip the zeroth
   order and proceed directly with the first order approximation. This
   provides us the required optimum accuracy. **The first order
   approximation necessitates that we omit the integral term in Eq.(32)**."
   Tables 2-5 are then computed from Eq 46 with first-order accuracy.
   Atalay (p.246) further states that "as in the work of Kaper et al.
   (1974) for isotropic scattering, one may consider to iterate further
   until a better convergence is obtained… **we expect some improvement
   in the accuracy especially for the small slab thicknesses**."

   Empirical fingerprint (Front-3 cascade, c=1.30 f₁=0):


   .. list-table::
      :header-rows: 1

      * - 2d_atalay (mfp)
        - Our 2d (mfp)
        - Rel error
      * - 20.0
        - 19.99961
        - 0.002%
      * - 2.0
        - 2.00071
        - 0.036%
      * - 0.20
        - 0.20641
        - 3.2%
      * - 0.01456 (R=0.99)
        - 0.01529
        - 5.0%


   The error scales monotonically with ``1/d_crit`` — the signature of an
   omitted-higher-order term that vanishes at large d (where ``T(R,μ)→ -1``
   saturates and the omitted Fredholm integral contributes negligibly to
   the boundary residue) and dominates at small d.

   **Cascade evidence ruling out alternative mechanisms:**

   1. **Conditioning / cancellation (mechanism 1)**: ruled out — K_j moments
      are dps-independent at bit-identical level across dps 15→40.
   2. **Singular asymptotic R→1 (mechanism 2)**: ruled out — error is smooth
      in R; at R=0.99 c=1.024 with 2d=0.20 (Atalay Table 6) the same 3.2%
      error appears, demonstrating the gap is in ``1/d_crit`` not in ``1/(1-R)``.
   3. **Different quadrature pole (mechanism 3)**: ruled out — Phase 1.5
      built a μ=tanh(t) substituted X-function (mpmath) that gives 1.2%
      different X(-0.99) values, but Phase 2.2 confirmed this changes
      K_j by 0.3-0.6% and 2d_crit by <0.1% across all 15 Table 2 cells.
   4. **X-function singular branch (mechanism 4)**: ruled out by the same
      evidence as 3.
   5. **Atalay paper limitation (mechanism 5)**: confirmed by:

      - Atalay's explicit text on p.236 ("first order approximation
        necessitates that we omit the integral term")
      - Atalay's explicit text on p.246 ("expect some improvement…
        especially for small slab thicknesses")
      - Empirical 1/d_crit error scaling
      - Self-consistency: at moderate d our solver agrees with Atalay
        to machine precision

   **X-function endpoint pole — separate, real, but non-load-bearing:**

   The X-function integrand (Atalay Eq 40) carries the same ``1/(1-ν²)``
   bracket pole that ERR-037 fixed for z_0. Phase 1.5 of this cascade
   demonstrated a μ=tanh(t) substitution gives an X-function value 1.2%
   different from the legacy mpmath path. **However, this 1.2% X-function
   shift propagates to 0.3-0.6% in K_j and <0.1% in 2d_crit at all R/c
   in Atalay Table 2.** The X-function tanh-fix is a robustness
   improvement, NOT a fix for the Table 2 R=0.99 gap. Tracked as
   follow-up; not shipped in this session because production results
   unchanged.

   **Mode-bracketing artefact — separate sub-front, deferred:**

   At R=0.99 c=1.30 the bracket-scan in ``solve_case_method_slab_critical``
   returns mode=1's value (0.01529) when asked for mode=2 (Atalay Table 2:
   5.95846). The ``sin(diff_wrapped)`` residual is π-periodic and produces
   spurious sign-changes that contaminate the mode index at high R. This
   is a real bug but does not affect the fundamental-mode results (which
   all unit tests target); deferred to a separate Issue.

   **How it hid from earlier triage:**

   1. The Wave 2-B closeout left "case_method R=0.99 perfect reflector
      limit" as Open Follow-up #2 with the description "Atalay's last
      column (R=0.99) is still 10%+ off". The "10%+" was an overestimate
      from a stale n_bracket; with proper bracketing the actual gap is
      2-5%, not 10%+.
   2. The Wave 2 cascade strongly oriented around Signature 7 (endpoint
      pole-cancellation) which had been the cause of ERR-037. Phase 1.2
      of this cascade pointed to a similar K_j endpoint, but the
      fingerprint (dps-independent K_j) immediately ruled it out — saving
      a multi-day false trail.
   3. The Wave 2-B "extended-fix hypothesis FALSIFIED" subsection of
      ERR-037 already noted that scipy.quad on K_j converges fine and
      that the gap originates in X(-ν) accuracy. This Front-3 cascade
      confirmed and quantified that finding, then identified the residual
      gap as a paper-precision-floor effect.

   **Fingerprint:** Sign-pattern + magnitude scaling: error is
   **positive** (our 2d_crit > Atalay's, indicating Atalay's first-order
   approximation under-predicts critical thickness at small d), **scaling
   as 1/d_crit**, **insensitive to dps and quadrature precision tightening**.
   This is the fingerprint of a reference-side approximation, not a code-side
   quadrature failure. Distinguishing test: verify the solver's value at
   moderate d (where the omitted higher-order term is negligible) — if
   machine-precision agreement, the small-d gap is paper-side.

   **L1 tests that pin it:**

   - ``tests/gates/derivations/test_case_method_slab.py::test_slab_reflected_isotropic_atalay_table2``
     — tightened from old "10%+" hand-wave to the documented 5e-2 floor
     for R∈[0.25, 0.75] and 7e-2 for R=0.99.
   - New regression test: ``test_slab_atalay_table2_first_order_floor_at_r099``
     pinning the 5e-2 floor at R=0.99 with the docstring documenting that
     this is the PAPER's first-order approximation floor, not the SOLVER's.
   - New consistency test: ``test_solver_machine_precision_at_moderate_d``
     pinning that at 2d=20 (where higher-order Fredholm contributions are
     negligible) the solver agrees with Atalay's eigenvalue table to
     1e-4 relative across multiple R values — the structural-independent
     ground for the verdict.

   **Lesson:** When investigating a numerical disagreement with a
   published reference, **read the paper's stated approximation level
   explicitly before assuming the gap is a code bug**. Atalay's text
   (p.236, p.246) twice explicitly states the published values are
   first-order approximations with degraded precision at small slab
   thicknesses. The diagnostic that resolves "code bug vs paper floor"
   is **scaling the same physical problem to a regime where the paper's
   approximation is exact** (here: large d) and verifying machine
   precision there.

   **Anti-pattern caught:**

   - Reference contamination by under-reading the reference's own
     caveats: the Wave 2-B closeout listed R=0.99 as "still 10%+ off,
     needs careful analysis of the singular limit 2d→0", treating it as
     a **mathematical** singular-limit problem requiring multi-day
     asymptotic analysis. The actual issue is **Atalay's first-order
     approximation precision floor**, fully documented in Atalay's text,
     with no analytic limit needed and nothing to fix in our solver.
   - Cross-reference grounding: ERR-037 was the CORRECT diagnosis of
     the z_0 problem (real Signature 7); ERR-038 is the CORRECT
     *non-diagnosis* — same family of solver, similar-shaped error,
     but a fundamentally different cause.

   → This is NOT a numerical-bug-signature entry. The fingerprint
   "error scales with 1/d_crit, insensitive to all numerical
   precision parameters, paper text states first-order approximation"
   is the fingerprint of **a reference precision floor**, which lives
   in ``vv-principles`` reference.md §reference-contamination, not in
   ``numerical-bug-signatures``.


   ## Meta-Lessons

   1. **1-group is degenerate.** k = νΣ_f/Σ_a regardless of flux shape.
      Every solver MUST be verified at ≥2 groups.

   2. **Homogeneous is degenerate.** Redistribution cancels for flat flux.
      Every curvilinear solver MUST be verified on heterogeneous problems.

   3. **Per-ordinate consistency is fundamental.** L0-SN-003 would have
      caught ERR-006 (the most expensive bug) immediately.

   4. **20 passing tests don't mean correct.** The cylindrical sweep
      passed 20 tests including homogeneous exact, particle balance, and
      conservation.  The bug survived because none tested what mattered:
      heterogeneous eigenvalue convergence with mesh refinement.

   5. **Test with the pathological case.** Every physics feature has a
      regime where bugs are exposed.  For curvilinear: test near r=0 with
      mesh refinement.  For scattering: test with asymmetric matrices.
      For normalization: test with multiple quadrature types.

   6. **Zero cross sections hide bugs.** If a reaction type (n,2n,
      upscatter) is zero in all test materials, every code path touching
      it is untested.  ERR-015 survived because ``Sig2 = 0`` everywhere.
      For every XS term, there must be at least one test where it's nonzero.

   7. **A tautological residual proves nothing.** If the convergence
      check computes ``f(x) - g(f(x))`` where ``g`` is the inverse of the
      step that produced ``f(x)``, the residual is identically zero.
      ERR-016 survived because "all inner iterations = 1" was mistaken
      for fast convergence.  Always verify with a problem that SHOULD
      require multiple iterations.

   8. **Geometry area/volume must match across methods.** When
      comparing solvers with different geometry representations (e.g.,
      MC square cell vs CP Wigner-Seitz cylinder), verify that the
      cell area/volume is equal.  A factor-of-2 in a linear dimension
      is a factor-of-4 in area — enough to change supercritical to
      subcritical.  ERR-017 survived because all homogeneous tests
      passed and the heterogeneous tests were ``@pytest.mark.slow``.

   9. **Angular integration weights have hidden factors.** In MOC,
      the weight ``omega_a * omega_p * t_s`` is the spatial/angular
      discretization weight, but the scalar flux integral also requires
      ``4*pi`` (full-sphere normalization) and ``sin(theta_p)`` (2D→3D
      projection).  These factors cancel for spatially uniform solutions,
      making them invisible to homogeneous tests.  ERR-019 survived
      three homogeneous tests at machine precision because delta_psi = 0
      for uniform media.  Derive the weight formula from first principles
      and verify against a heterogeneous problem BEFORE trusting the
      homogeneous result.

.. error-entry:: ERR-039
   :title: HarmonicMomentProjection.apply_transpose claimed Π* = R but used the addition-theorem reconstruction (with (2ℓ+1) factor)


   **Status:** **CAUGHT IN QA REVIEW 2026-05-10**, fixed in same commit as
   introduction (Wave 0 / C0.5 of SN performance plan).

   **Failure mode:** **#6 (convention drift)** — definition site (docstring
   claiming "Π* = R, the addition-theorem reconstruction") and the
   mathematical adjoint identity ⟨Πψ, c⟩_C = ⟨ψ, Π* c⟩_V disagreed by
   the factor (2ℓ+1) summed over ℓ. The author drafted apply_transpose
   as a delegation to HarmonicMomentReconstruction.apply, which is the
   addition-theorem reconstruction used by the SN scattering source —
   not the W-weighted Hilbert adjoint.

   **Date discovered:** 2026-05-10 (Wave 0 V&V audit by qa agent).
   **Module:** ``orpheus.numerics.projection.HarmonicMomentProjection``.

   **Mechanism:** Under the V-inner-product
   ⟨ψ, φ⟩_V = Σ_n w_n ψ_n φ_n (which absorbs the quadrature weights as
   part of the inner product, NOT as part of the operator), the adjoint
   of Π = Y* W satisfies

       ⟨Π ψ, c⟩_C  =  Σ_n ψ_n w_n (Σ_lm Y_lm(n) c_lm)  =  ⟨ψ, Π* c⟩_V

   so (Π* c)_n = Σ_lm Y_lm(n) c_lm — the **naked** reconstruction with
   NO (2ℓ+1) factor. The original implementation built a transient
   HarmonicMomentReconstruction (with (2ℓ+1) factor for the addition
   theorem) and called its apply, returning a vector that is (2ℓ+1)·Π*c
   on each ℓ-block. Numerical fingerprint:


   .. list-table::
      :header-rows: 1

      * - L
        - quadrature
        - ⟨Π ψ, c⟩_C
        - ⟨ψ, R c⟩_V (with factor)
        - ⟨ψ, Π*c⟩_V (no factor, correct)
      * - 3
        - Lebedev 13
        - 4.7488
        - 27.6468
        - 4.7488


   The factor-of-(sum over ℓ of (2ℓ+1)) discrepancy is exactly the
   fingerprint of the (2ℓ+1) addition-theorem factor wrongly applied to
   the adjoint side.

   **How it hid:** The capability set advertised CAP_APPLY_TRANSPOSE, but
   the only test of apply_transpose was ``test_projection_advertises_apply_and_apply_transpose``
   which checked the capability set is non-empty — NOT that the method
   works. The Galerkin adjoint-pairing test ``TestGalerkinAdjointPairing``
   hand-coded the einsum reference but never crossed the boundary into
   the production apply_transpose path. The bug was hidden by missing
   test coverage of the production code path, not by an algorithmic
   near-cancellation.

   **How caught:** ``qa`` agent's V&V review of Wave 0 detected the
   capability dishonesty by reading the implementation against the
   docstring claim, then numerically checked ⟨Πψ, c⟩_C vs
   ⟨ψ, R c⟩_V (with factor) on a Lebedev-13 / L=3 instance — found
   the (2ℓ+1)-summed discrepancy.

   **Fix:** apply_transpose now computes

       Π* c = Σ_lm Y_lm(n) c_lm   (single np.einsum, no factor)

   matching the true W-weighted adjoint identity. Direct test
   ``TestApplyTransposeIsWWeightedAdjoint`` added to gate the production
   code path against the adjoint identity (lhs == rhs to 1e-12) AND
   against the distinction Π* ≠ R (the (2ℓ+1) factor must NOT appear on
   the adjoint side).

   **Lesson:** **Every capability that an operator advertises MUST be
   tested by a check that crosses the production boundary, not by a
   hand-coded reference of the same math.** Capability-set advertisement
   is a contract; the contract is hollow if the only test is "caps is
   non-empty." The Wave 0 V&V audit caught this by reading for
   discipline-vs-implementation drift, but only because qa specifically
   looked at apply_transpose. Going forward, every new LinearOperator
   that advertises CAP_APPLY_TRANSPOSE or CAP_SOLVE MUST ship with a
   direct test of that method against an independent reference (the
   adjoint identity, or the solve round-trip on a non-trivial input).

   **Test reference (Wave 0 / Round 1):** ``TestApplyTransposeIsWWeightedAdjoint::test_adjoint_identity_matches_production`` and ``::test_apply_transpose_no_2l_plus_1_factor``, then in the ``test_projection_operators`` module under ``tests/gates/numerics/``. Tagged ``@pytest.mark.l1`` and ``@pytest.mark.catches("ERR-039")``. *(Neither module nor class exists any more: the Frame campaign retired ``test_projection_operators`` on 2026-06-23 in ``501d4431`` when ``MomentProjection`` / ``HarmonicMomentReconstruction`` were absorbed into the Frame. The live catchers are the Round-2 reference below.)*


   **2026-05-26 Phase 1 update (refactor/moment-space-and-layering):**

   The Wave 0 fix made ``apply_transpose`` return the naked :math:`S_0(c)`
   — but the Phase 1 audit revealed this was ALSO mislabeled. The bare
   :math:`S_0` is **neither** the representation transpose **nor** the
   Hilbert adjoint; both are :math:`S_0` post-multiplied by a different
   diagonal:

   - :math:`\Pi^\top = w_n \cdot S_0` (representation transpose) —
     ``MomentProjection.apply_transpose`` post-P1.4
   - :math:`\Pi^* = g_C \cdot S_0` (Hilbert adjoint) — ``MomentProjection.H``
     composed by the generic ``AdjointOperator`` machinery using the
     codomain's SH-Gram metric
     — ⛔ **superseded 2026-08-23; see the F-0 chapter below.** The
     composition machinery was right and the metric it read was the
     wrong SIDE: the shipped adjoint is
     :math:`\Pi^* = S_0 \circ G^{-1} = R/W`.
   - :math:`R = (2\ell+1) \cdot S_0 = 4\pi \cdot g_C^{-1} \cdot S_0`
     (addition-theorem reconstruction) — ``HarmonicMomentReconstruction``

   All four operators (:math:`S_0, \Pi^\top, \Pi^*, R`) now have
   separately-typed homes; conflating any pair is structurally
   prevented. The :math:`(2\ell+1)` literal lives in exactly one place:
   ``SphericalHarmonicBasis.addition_theorem_factor``; the :math:`g_C =
   \mathrm{diag}(4\pi/(2\ell+1))` metric on
   ``SphericalHarmonicSpace.inner_product_weights``. ⚠ That last home
   is history: CS4c step 6 item 6.2c-ii (2026-09-08) made the space
   AXIS-BUILT, with :math:`g_C` the MEASURE of its single head axis, and
   S7 of the numerics untangling (2026-10-22) retired the class: :math:`g_C`
   is :attr:`SphericalHarmonicBasis.coefficient_weights
   <orpheus.numerics.basis.spherical_harmonic_basis.SphericalHarmonicBasis.coefficient_weights>`,
   which ``TensorSpace.of_basis`` installs (``FunctionSpace.of_basis`` until the tensor space of
   factors replaced it) as the measure of the basis's one coefficient axis.

   The Wave 0 test ``TestApplyTransposeIsWWeightedAdjoint`` was renamed to
   ``TestApplyTransposeIsRepresentationTranspose`` (still
   ``@pytest.mark.catches("ERR-039")``); a new class
   ``TestHilbertAdjointViaGenericMachinery`` covers the :math:`g_C \cdot
   S_0` identity. The new file
   ``tests/gates/numerics/test_spherical_harmonic_space.py`` (13 tests, all
   ``@pytest.mark.catches("ERR-039")`` on the math-identity tests) carries
   the Phase 1 endpoint.

   **Lesson generalised:** When a bug is fixed by "removing the wrong
   operator", verify that the replacement is the **right** operator under
   the discipline's metric, not just "different from the wrong one". The
   Wave 0 fix removed the (2ℓ+1) factor but did not install the W metric
   that the W-weighted adjoint identity demands. The pattern was
   "fix-the-symptom-not-the-cause" applied to a convention-drift root —
   a deeper fix would have asked: "what IS the right adjoint?" rather
   than "what was wrong about the old one?". See ERR-051 for the related
   discipline failure on the validation-method side.

   **Phase 1 test reference (Round 2; synced 2026-07-21):** ``tests/gates/numerics/test_spherical_harmonic_space.py`` — the live catcher set (8 tests marked ``@pytest.mark.catches("ERR-039")``). The adjoint endpoint was ``test_H_equals_g_C_times_S0`` (pinned ``M.H ≡ g_C · S₀``, the metric times the naked synthesis) — ⛔ renamed and re-keyed at F-0 (below) to ``test_H_equals_parseval_metric_times_S0``; ``test_R_equals_2l_plus_1_times_S0`` pins the complementary (2ℓ+1)-lives-in-R side. The ``test_projection_operators`` module (with its ``TestApplyTransposeIsRepresentationTranspose`` / ``TestHilbertAdjointViaGenericMachinery`` classes) was retired tree-wide by the Frame campaign on 2026-06-23 (``501d4431``); its coverage lives in ``tests/gates/numerics/test_spherical_harmonic_space.py``. Phase 1 commits: 0eb9cf3..c5be4b0 on ``refactor/moment-space-and-layering``.


   **2026-08-23 F-0 chapter — right Gram, WRONG SIDE (the metric truth):**

   **Status:** **CAUGHT 2026-08-23** during the frame-square re-carve
   design session (``.claude/plans/frame_square_recarve.md``, step
   F-0), fixed in the same branch. Same defect family as the two
   chapters above — a metric / transpose / adjoint conflation on the
   same operator pair — one level deeper, which is why it extends this
   entry rather than taking a new ERR number: the catching tests keep
   ``@pytest.mark.catches("ERR-039")``.

   **Failure mode:** **#6 (convention drift)**, between a *storage*
   site and a *mathematical* requirement. Phase 1 asked "what IS the
   right adjoint?" and answered it correctly *given* the metric on the
   codomain. Nobody asked whether that metric was the right one. The
   coefficient codomain carried the basis's **continuum Gram**
   :math:`g_C = \mathrm{diag}(4\pi/(2\ell+1))` — the Gram, where the
   quantity it pairs needs the Gram's **inverse**.

   **Mechanism.** For a band-limited field :math:`\psi = S_0 c` the
   analysis face returns, *identically* (three matrix products
   re-associated; no exactness hypothesis, every quadrature order),

       φ = Πψ = Yᵀ·diag(w)·(Y c) = (Yᵀ·diag(w)·Y) c = G c

   i.e. the **covariant** moments, not the coefficients. The inner
   product under which a covariant vector has the same length as the
   field it came from is :math:`G^{-1}`, not :math:`G` — Parseval:
   :math:`\|\varphi\|^2_{G^{-1}} = c^{\mathsf T}Gc = \|\psi\|^2_W`.
   Storing :math:`g_C` put the metric on the wrong side, so the
   generically-composed ``FrameAnalysis.of(frame).H`` came out
   :math:`(4\pi/(2\ell+1))^2` per :math:`\ell` away from the physical
   adjoint — :math:`157.9\times` on the scalar moment,
   :math:`17.5\times` on the current, :math:`6.3\times` at
   :math:`\ell=2`.

   Numerical fingerprint — the **isometry ratio**
   :math:`\|\Pi\psi\|^2_{\rm codomain} / \|\psi\|^2_W`, whose exact
   value is 1 (`[M]` 2026-08-23, level-symmetric :math:`S_4`,
   band-limited :math:`\psi = S_0c` with
   :math:`c \sim` ``default_rng(1234)``; the pre-F-0 rows are produced
   in-process by pre-seeding the frame's cached ``basis_space`` /
   ``test_space`` slots with the undressed
   ``SphericalHarmonicSpace.from_L(L)``):


   .. list-table::
      :header-rows: 1

      * - :math:`L`
        - codomain metric
        - Parseval ratio
        - ``analysis.H`` vs the physical adjoint
      * - 1
        - stored :math:`g_C` (pre-F-0)
        - 81.4
        - off by :math:`(4\pi/(2\ell+1))^2` per :math:`\ell`
      * - 1
        - :math:`G^{-1}` (shipped)
        - 1.000000000
        - :math:`\Pi^* = R/W` to :math:`5.4\times10^{-16}` relative
      * - 2
        - stored :math:`g_C` (pre-F-0)
        - 65.2
        - off by :math:`(4\pi/(2\ell+1))^2` per :math:`\ell`
      * - 2
        - :math:`G^{-1}` (shipped)
        - 1.000000000
        - :math:`\Pi^* = R/W` to :math:`2.7\times10^{-16}` relative


   The pre-F-0 ratio is a moment-energy-weighted average of the
   per-:math:`\ell` factors, so its numeric value depends on the
   coefficient draw; what is draw-independent is that it lies between
   the extreme factors present at that :math:`L` (17.5 … 157.9 at
   :math:`L=1`, 6.3 … 157.9 at :math:`L=2`) and can therefore never be
   1. The per-:math:`\ell` factor itself is exact: `[M]` the ratio of
   the pre-F-0 ``analysis.H`` to the shipped one on a
   single-:math:`\ell` unit input reproduces
   :math:`(4\pi/(2\ell+1))^2` to :math:`\le 2.8\times10^{-16}`
   relative at every :math:`\ell`.

   **How it hid.** Three independent shields, and they are the
   reusable content of this chapter:

   1. **Consistency is not correctness — and every existing gate
      measured consistency.** The defining adjoint identity
      :math:`\langle \Pi\psi, c\rangle_{g_C} = \langle\psi, \Pi^*
      c\rangle_W` held at the round-off floor throughout (`[M]`
      2026-08-23, LS\ :sub:`4`: relative residual
      :math:`9.5\times10^{-16}` at :math:`L=1`, **exactly** :math:`0.0`
      at :math:`L=2`), because
      ``.H`` is *built from* the stored metric by the generic sandwich.
      A sandwich always reproduces the pairing it was assembled from,
      whatever that pairing is; the identity is true for **every**
      symmetric positive-definite metric and therefore carries zero
      information about which one is installed.
   2. **Composed chains are immune.** Interior metrics cancel in a
      product, so the production kernel :math:`R\Lambda\Pi` — where
      every angular moment in this code actually goes — never reads a
      face's ``.H``. The 0-ULP anisotropic-scattering canary is green
      before and after the repair by construction.
   3. **Only end-of-chain adjoints are exposed, and there were none.**
      `[M]` ``grep -rn "analysis\.H\|reconstruction\.H" orpheus/``
      returns exactly one hit and it is a docstring: no production
      consumer of a face's ``.H`` existed. The defect was latent, and
      would have become live with the first adjoint consumer.

   **What catches it.** The **isometry**, which compares the codomain
   metric against something outside it (the field's own norm) and
   which no consistency identity implies:
   :math:`\|\Pi\psi\|_{\rm codomain} = \|\psi\|_W` on band-limited
   input, over six sphere quadrature families, plus the closure
   :math:`\Pi^* = R/W` / :math:`R^* = W\,\Pi`, the indicator frame's
   :math:`1/m_R` instance of the same theorem, and — the load-bearing
   one — a **loaded-not-blind negative leg** that re-installs the
   pre-F-0 continuum metric in-process and asserts the ratio is
   :math:`\gg 1`. Without that leg the isometry's green would be
   compatible with a gate merely *blind* to the metric
   (``vv-principles`` #19). The two Phase-1 adjoint gates were renamed
   and re-keyed to the Parseval form in the same change.

   **Fix.** The metric moved to its correct owner. ``FrameBase`` gained
   ``discrete_gram`` (the cached :math:`K\times K` trial Gram
   :math:`Y^{\mathsf T}WY`), ``discrete_gram_structure`` (a **measured**
   diagonality verdict, distinct from the basis's **declared**
   ``gram_structure``, which is about the *cross* Gram :math:`MR` that
   ``project`` inverts), and a ``basis_space`` that returns
   ``replace(basis.space, inner_product_weights=1/diag(G))`` when the
   verdict is DIAGONAL — exactly ``0.0`` on structurally dead slots
   (layout padding, a folded rule's σ-odd columns, an empty indicator
   region) — and, *as F-0 shipped it*, the **undressed** space when the
   verdict is DENSE. (⭐ That last clause is history: campaign 1 P7
   dresses the DENSE arm too — see the chapter below. ⭐ So is the
   ``inner_product_weights=`` spelling: since item 6.2c-ii the dressing
   RE-WEIGHTS the space's single head axis, and the frame becomes that
   axis's generator — chapter 4.) The basis keeps
   :math:`g_C`: it is the continuum Gram and the cross-Gram vocabulary
   of ``project``/``gram_inverse``, a genuinely different object.

   **The refusal arm was part of the fix, not a gap** — and it has
   since been repaired rather than merely tolerated. On the slab
   Gauss–Legendre measure the discrete Gram then was not diagonal at all
   (it is diagonal since the ERR-080 repair)
   (`[M]` total weight 2 rather than :math:`4\pi`; live slots
   :math:`[1,1,3]` per degree; three genuine off-diagonal couplings,
   the largest at :math:`0.93` of :math:`\sqrt{G_{jj}G_{kk}}`), so **no
   diagonal metric satisfies Parseval there** — a structural
   impossibility, not a tolerance. That diagnosis stands unchanged. What
   F-0 did with it was refuse: the frame withheld the dressing, recorded
   the verdict, and the Parseval gate **skipped** such a frame with a
   named reason, the matrix home being deferred to the CS4c Riesz-leg
   machinery as a recorded debt. ⛔ Both of those sentences are now
   history — the skip mark is gone and the dressing is installed; see
   the P7 chapter below.

   **Chapter 3 — campaign 1 phase P7 (2026-08-30): the DENSE arm is
   dressed, and the refusal era closes.** The reason F-0 refused was
   never that the metric was unknown; it was that the space layer could
   not *express* it. ``FunctionSpace``'s metric was Hadamard by
   construction — a broadcast weight array, or the per-axis measures of
   an axis-built space — so a form with off-diagonal structure had no
   slot at any level. P7 made the metric a typed object that is
   **applied** rather than multiplied
   (:ref:`spaces-metric-object`), and the frame's ``DENSE`` arm now
   installed ``DenseMetric.inverse_of(discrete_gram)``: the Moore–Penrose
   pseudo-inverse of the symmetrized measured Gram at a pinned cutoff,
   with the exact Gram kept as the inverse face (the cutoff retired at
   ``[REMEDIED 2026-11-24 @d481637c]``, in the Penrose-guard finding of the dense-metric entry
   later in this catalogue: the
   arm now passes the frame's declared kernel and no cutoff is read). The pseudo-inverse was
   forced rather than chosen — `[M]` the slab Gram then was
   :math:`15\times15` with 5 live slots and **rank 4**, so
   ``np.linalg.inv`` raised (that Gram is diagonal since the ERR-080
   repair; the dense Grams the tree builds today are singular too,
   :ref:`spaces-metric-moore-penrose`) — and it is exactly right, because
   :math:`G G^{+} G = G` makes Parseval a theorem for any Gram, singular
   or not.

   **What the new evidence is, and why the old evidence could not have
   produced it.** ERR-039's shield 1 (*consistency is not correctness*)
   applies with full force to the *choice* of metric: the Hilbert-adjoint
   identity :math:`A^{\dagger} \equiv G^{-1}A^{\mathsf T}G` holds to
   :math:`1.4\times10^{-16}` for **every** invertible :math:`G`, so no
   reciprocity gate can ever adjudicate one. The instrument that can is
   the **wrong-metric discriminator**, which then read one band-limited
   :math:`\psi` on the slab frame under three metrics (since the ERR-080
   repair it reads ``frame_faces.angular_frame(folded_product(2, 4), 3)``, draw-free)
   — `[M]` 2026-08-30: :math:`25.53` undressed (the original ERR-039 defect),
   :math:`1.806` under the best *diagonal* candidate
   :math:`1/\operatorname{diag}(G)`, and :math:`0.999999999999999`
   under the matrix :math:`G^{+}`. The middle reading is the one that
   could not be taken before: it upgrades *"no diagonal metric is
   available"* to *"no diagonal metric is sufficient"*, measured.

   ⚠ **Two boundaries on the repair, both worth stating so the chapter
   is not over-read.** (i) It is *behavioural*, not plumbing: `[M]` 10
   of the 30 shipped angular frame constructions (nine quadrature
   families :math:`\times` :math:`L \le 3`, plus Lebedev-13) measure
   ``DENSE`` and are newly dressed — as is the non-angular overlap
   frame — one of them on the production scattering path, and `[M]` the
   analysis adjoint moves by :math:`98\,\%` in Frobenius relative on
   all three ``DENSE`` angular frames measured. The phase's design
   pre-flight injected the dressing on unmodified production over four
   test trees (4371 tests) and reddened **two** gates, *neither of
   which observes the adjoint* — which is why the phase landed the gate
   that does rather than an announcement. (ii) The
   spherical-harmonic frame square's scalar collapse does **not** ride
   along: it needs each live :math:`\ell` block of :math:`G` to be one
   number, which is a strictly stronger property than the metric being
   right, so the closure gate keeps only the ``DIAGONAL`` frames and a
   positive gate states why (:ref:`spaces-metric-frame-square`).

   **Lesson:** **A "the adjoint is X" claim is meaningless until the
   metric on BOTH spaces is named, and a self-consistency identity can
   never adjudicate which metric is installed.** The generalisation of
   the Phase-1 lesson one turn further: that one said "verify the
   replacement is the right operator *under the discipline's metric*";
   this one says **verify the metric**. The instrument that can
   discriminate is one that compares the metric to a quantity defined
   without it — here Parseval, i.e. the field's own norm. And the
   corollary for review: when a defect can only be seen at the END of a
   chain, the absence of any end-of-chain consumer is not safety, it is
   *latency* — the clock starts when the first consumer lands.

   **Chapter 4 — CS4c step 6 item 6.2c-ii (2026-09-08): the Parseval
   metric becomes the metric of the ONE moment space, and the seam that
   let two of them coexist is gone.** Chapters 1–3 got the metric right
   *on the frame's codomain*. They left a second object standing: the
   moment FIELD's space and every moment-domain operator END were bound
   to the basis's continuum ``basis.space``, kept ``(name,
   shape)``-equal to the dressed codomain so the frame's faces would
   admit the field's operands. Two spaces, two metrics, one equality —
   the metric-blind seam. Item 6.2c-ii made both moment heads AXIS-BUILT,
   which puts the measure into the identity and makes the two heads
   structurally UNEQUAL, so one had to be chosen; ruling R-6.2c-1 chose
   **Parseval**, and the whole tree now reads
   ``basis_space(frame)``.

   ⭐ **Why this belongs to ERR-039 rather than to a new ERR number: it
   is the same defect one consumer further out, and the same shield
   failed.** The defect class is *"a metric was installed by whoever
   happened to mint the object, and nothing could compare the two."*
   Chapter 2 found it between the basis and the frame; chapter 4 finds
   it between the frame and the carrier. And the reason it survived is
   again that **no gate could see it**: ``==`` was metric-blind, so the
   admission check the faces run
   (``operand.space != space``) waved through a field carrying the wrong
   metric — `[M]` the analysis face STAMPED its returned moment flux with
   its dressed codomain while the sweep's iterate wrap and the boundary
   guard compared against the carrier's continuum space, and both passed.

   ⛔ **Two inherited ``[M]`` claims that had to be retracted, and the
   shape of the error is worth more than either.** The gate that pinned
   the 2026-09-02 binding recorded, in prose, that the dressed end *"would
   move* :math:`\Lambda`\ *'s Hilbert adjoint on 10 of 33 rows (the
   dense-Gram rows)"* and that the dressed metric *"would move
   ``apply_metric`` by 96–161 %"*. Re-measured 2026-09-07 on ``main`` @
   ``79d2944a``:

   * the adjoint moves on **5 of 33** rows, and **3 of the 5 are
     DIAGONAL-Gram** — the mechanism is the Parseval metric's
     Moore–Penrose PROJECTION of the σ-odd slots a folded rule cannot
     see, not Gram density, so the count and its attribution were both
     wrong;
   * on a PHYSICAL moment :math:`\varphi = M\psi` — the only kind a
     solver can hold — it moves on **0 of 33** (all :math:`\le
     1.9\times10^{-16}`); and
   * **no statistic reproduces 161 %.** The draw-free per-element
     movement spans 0.5 %…100.0 % over the 33 rows and 0.5 %…222 % over
     60 rows at :math:`L \le 4`; no row lands in :math:`[155\,\%,
     170\,\%]`.

   **Lesson (chapter 4):** *a figure with no statistic, no fixture and no
   denominator is not a measurement, and it is most dangerous when it is
   the reason for a design.* Both retracted claims sat in a shipped gate's
   docstring, where they read as evidence; the surviving one had also
   never been paired with the other arm's price — `[M]` the continuum end
   breaks Parseval on **33 of 33** rows by a factor
   :math:`3.41\ldots157.91`, i.e. it un-does chapters 1–3, and that leg
   was never on the table. ⟹ when a claim ranks two DESIGNS, it owes
   both legs and the population each was measured over
   (``vv-principles`` #24). Catchers:
   ``tests/gates/transport/frames/test_moment_metric_fork_premise.py`` (the
   three facts, each with the other candidate as its negative control)
   and ``tests/gates/sn/mesh/test_hub_and_frame_agree_on_the_moment_space.py``
   (one space, two owners).

.. error-entry:: ERR-040
   :title: Tangential ordinate silently classified as inflow OR outflow at a face requiring strict partition


   **Status:** **TYPE SHIPPED Wave 3 2026-05-11** (refactor/sn-operator-algebra
   → feature/bc-trace-law-abc); **the error type retired in WF2.4 and the invariant is
   carried by the trace ladder** (see "Catching test" below). The entry was written to pin the error
   TYPE, with a catching test promised for a Wave 7 concrete; the marker now sits on the ladder's own gate.

   **Failure mode:** **#5 (index error)** — an ordinate with
   ``|Ω · n_f| <= eps`` (a quadrature node that grazes the face within
   floating-point tolerance) is inappropriately included in either the
   inflow or the outflow half. The Wave 2 ``_TANGENTIAL_EPS=1e-12``
   excluded such ordinates from BOTH masks in the since-retired
   ``InflowTraceSpace`` / ``OutflowTraceSpace`` (the half-range now excludes the exactly tangential set by exact comparison), but a downstream consumer
   that assumes the inflow + outflow partition is a strict cover of the
   ordinate set will silently miscount the tangential ordinate.

   **Module:** ``IncomingOutgoingTraceClassificationError`` of the retired ``orpheus.geometry.boundary._errors`` (the law
   package retired in WF2.4 with the carve of wave 2; the classification is carried by the trace ladder,
   the tiers ``outflow`` and ``inflow`` of ``orpheus.numerics.trace`` over a face's ``HalfRange``, whose half-spaces exclude the
   tangential ordinates from both halves).

   **Mechanism:** Reflective BCs require a clean inflow→outflow
   involution: every inflow ordinate at the face must have an outflow
   partner under reflection. If a tangential ordinate (Lebedev
   ``(0, 0, ±1)`` on the perpendicular face is the canonical case) is
   treated as either inflow or outflow, the reflection partnership is
   ill-defined — the partner is the tangential ordinate ITSELF. The
   ``IncomingOutgoingTraceClassificationError`` is the typed signal
   that the face contract requires a strict cover and one is missing.

   **How it hides:** A flat-flux test with uniform ψ across all
   ordinates makes the tangential count irrelevant (its contribution
   cancels). The ERR fires only under non-trivial angular dependence
   AND a reflective BC contract. Caught today by the trace ladder's gate (below).

   **Catching test (as it stands):**
   ``tests/gates/cross_method/w1/test_trace_selectors.py::test_axis_aligned_ordinates_excluded_from_both_selectors``,
   tagged ``@pytest.mark.catches("ERR-040")``. It builds the trace ladder on ``Quadrature.lebedev(11)``, finds the
   ``(0, 0, ±1)`` ordinates (asserting there are at least two, so the fixture holds the tangential nodes) and requires
   them in NEITHER the inflow tier NOR the outflow tier of the face ``xmin`` (the ordinates each tier of its summand keeps). The law-side
   test this entry originally promised (a concrete ``ReflectiveBoundary`` raising
   ``IncomingOutgoingTraceClassificationError`` on a Lebedev-13 quadrature) went with the law family; the ladder's
   gate is the catcher the marker names.

   **Lesson:** A strict-partition contract is part of the boundary's TYPE
   SIGNATURE. As written in Wave 3: the trace-space layer (Wave 2) excludes
   tangential ordinates from both masks, and the law layer had to raise when
   its contract required a strict cover; the two layers' contracts composed.
   Today the law layer has retired (wave 2, 2026-10-24) and the strict
   partition is carried by the trace half-spaces alone, which the ladder's gate
   pins.

.. error-entry:: ERR-041
   :title: Vacuum BC constructed against an outgoing trace (Γ_+ instead of Γ_-)


   **Status:** **TYPE SHIPPED Wave 3 2026-05-11**; the concrete realiser shipped in Wave 5. Both retired in WF2.4
   (see "Catching test" below).

   **Failure mode:** **#6 (convention drift)** — a vacuum BC defined as
   "set γ\_- ψ = 0 on the INCOMING trace" gets constructed against an
   outgoing-trace metadata object (typically because a Wave 5 realiser
   swapped the face's ``(inflow, outflow)`` annotation by mistake). The
   resulting operator zeroes the outgoing flux — geometrically
   meaningless and provably wrong.

   **Module:** ``VacuumAppliedToOutgoingTraceError`` of the retired ``orpheus.geometry.boundary._errors``, which the realizer
   guard raised; both retired in WF2.4 (see "Catching test" below). The invariant is now carried by the trace ladder,
   the tiers of a face's summand over its half-range.

   **Mechanism:** Vacuum is the rank-0 case of the affine form
   ``γ_- ψ = R G γ_+ ψ + q`` with ``R = 0``, ``G = 0``, ``q = 0``. The
   operator's DOMAIN is the outgoing-trace space ``Γ_+``; the RANGE is
   the inflow-trace space ``Γ_-``. Constructing the operator with
   domain = ``Γ_-`` would make the apply path zero the inflow we just
   computed.

   **How it hides:** Bit-identical legacy tests (``apply`` returns
   ``np.zeros_like(psi_out)`` regardless of trace orientation) pass —
   the bug only surfaces when the trace metadata is consumed by
   Wave 5+ realiser logic that asserts ``domain == outflow_trace``.

   **Catching test — carried by the ladder (WF2.4 of the wave-2 carve, 2026-10-24):** the invariant went production-live at the
   coupled-block campaign task #52 (``51c22396``, 2026-07-12) as a realizer-seam guard in the vacuum arm of the SN realizer: a
   hand-supplied ``inflow_indices`` array was cross-checked against the orientation the FACE NAME alone implies. The typed
   realized operators of the carve read their half-spaces off the trace ladder (then ``trace.inflow_space(face)``, now ``method.inflow(face)``), so the method
   space no longer holds an index set, the guard checked an array the zero map never consumed, and the guard, its error class
   and the two index fields (``SNMethodSpace.inflow_indices``, ``outflow_indices``) retired together. What the guard protected
   is now a claim about the object the operators read: ``method.inflow(face)`` holds exactly the ordinates with
   :math:`\Omega\cdot n_f < 0` on that face, and the outflow space exactly those with :math:`> 0`, and the realized zero map runs
   from the outflow space to the inflow space of its own face. The marker ``@pytest.mark.catches("ERR-041")`` is on TWO witnesses,
   one per side of the defect:

   * the LADDER side, ``tests/gates/cross_method/w1/test_trace_selectors.py::TestTheInflowHalfSpaceIsTheIncomingOrdinates`` (the
     per-face predicate is written out from the quadrature's own direction cosines, a route that shares no code with
     the reading of the face's normal (``face_normal`` at the time, the section's
     :meth:`~orpheus.geometry.spatial_group.Section.normal` since the face strings retired); `[M]` 2026-11-29, the half-range returning its two tiers swapped, the ladder form of the swapped
     ``(inflow, outflow)`` annotation, reddens 3 of 3 inflow rows and 3 of 3 outflow rows; flipping the sign in ``face_normal``
     reddens 0 of the class's 9 rows, because the class reads the sign through its own written-out table, and the inflow door returning
     the outflow tier reddens the 3 inflow rows only);
   * the REALIZER side,
     ``tests/gates/sn/operators/test_sn_boundary_realizer.py::TestVacuumRealizesOnTheTrace::test_the_zero_map_runs_outflow_to_inflow_of_its_own_face``
     (realizes vacuum through ``SN_REALIZERS`` on ``xmin`` and ``xmax`` and asserts the operator's domain and codomain against the
     ladder's outflow and inflow spaces and the codomain's ordinates against the written-out incoming set). The ladder witness
     cannot see the catalogued mechanism, a realizer that swaps the face's ``(inflow, outflow)`` annotation, because the ladder is
     still right when the zero map's own spaces are swapped; `[M]` 2026-10-24, swapping the domain and codomain of
     ``ZeroMap._derive_inner`` left the ladder witness green and reddened the realizer-side row.

   The unknown-face refusal of the zero map is the sibling guarantee (``ZeroMap`` reads both half-traces at construction, so a face
   the trace does not hold is refused at ``realize``, as every other arm refuses it).

   **Lesson:** Trace orientation is part of the boundary's type signature.
   As written in Wave 5, the realiser layer had to assert that the orientation
   matched the contract, since a silent misorientation produces a silent zero
   where flux belongs. Today the operators read their half-spaces off the
   ladder, so the invariant is carried by the trace types and the
   realizer-side witness named above.

.. error-entry:: ERR-042
   :title: Reflection-index table inconsistent with quadrature weights (measure-non-preserving G)


   **Status:** **TYPE SHIPPED Wave 3 2026-05-11.** The catching test then
   promised on a ``ReflectiveBoundary`` law went with the law family (retired
   2026-10-24); the catcher is the one named under "Catching test" below.

   **Failure mode:** **#5 (index error)** + **#6 (convention drift)**
   — a reflection table built against ``mu_x`` but applied to a
   quadrature whose ordering treats ``mu_x = -mu_y`` (or any other
   permutation drift) fails to preserve the direction-cosine measure
   ``w(Ω) · |Ω · n|``.

   **Module:** ``orpheus.numerics.quadrature.ordinate_pairing.PairingNotMeasurePreservingError`` (the successor of
   ``BoundaryGeometryMapNotMeasurePreservingError`` of the retired ``orpheus.geometry.boundary._errors``).

   **Mechanism:** A reflection that does not preserve the measure
   means the reflected current at the face differs from the incident
   current — physically impossible for an isometry (specular reflection
   is an isometry). The bug shows up as a small but persistent net
   current at a face where there should be none (zero leakage from a
   purely reflective boundary).

   **How it hides:** A homogeneous problem with uniform Σ_t hides
   the measure mismatch because the imbalance is small (a few ULP per
   ordinate times the weight). Heterogeneous problems amplify the
   imbalance by the contrast in Σ_t.

   **Catching test (WF2.4 of the wave-2 carve):** the check lived as ``assert_geometry_map_measure_preserving`` of the law
   family until the coupled-block campaign task #52 (``51c22396``, 2026-07-12) gave it its REAL body: the trace measure
   ``m = w·|μ_axis|`` must satisfy ``m[π] ≈ m`` (rtol 1e-12), INDEPENDENT of involution (the pre-#52 delegation, "weight
   equality implied by construction", left the involutive-unequal-weight-pairing hole open, and the GL-8 neighbor-pair mutant
   passes involution while redding measure: independence measured, both directions). The law family retired in WF2.4 and the
   check lives once, in :func:`~orpheus.numerics.quadrature.ordinate_pairing.ordinate_pairing`, which every SN realization
   of a mirror certifies through. Catchers tagged ``@pytest.mark.catches("ERR-042", "ERR-044", "ERR-045")`` in
   ``tests/gates/numerics/test_ordinate_pairing.py::test_the_three_errors_keep_their_teeth`` (each broken table is wrong in
   exactly ONE invariant and must raise exactly its own class) and
   ``tests/gates/numerics/test_ordinate_pairing.py::test_a_poisoned_quadrature_pairing_reddens_at_use_time`` (the same tables
   poisoned into the quadrature's own permutation).

   **Lesson:** Geometric maps ``G`` carry a measure-preservation
   contract. The contract must be CHECKED at construction, not only
   verified by downstream global-current balance — by then the
   miscount has propagated.

.. error-entry:: ERR-043
   :title: Boundary response kernel produces negative output (e.g. negative albedo via sign-flipped construction)


   **Status:** **TYPE SHIPPED Wave 3 2026-05-11.** Catching test ships
   with Wave 7 White / Albedo concretes.

   **Failure mode:** **#1 (sign flip)** — the response kernel ``R`` is
   constructed with a sign error (e.g. ``-1.0 * G_diff`` because of a
   wrong unit-conversion factor), producing negative reflected current
   from positive incident current.

   **Module:** ``orpheus.transport.boundary_conditions.errors.BoundaryResponseNotPositiveError`` (the successor of the class
   of the retired ``orpheus.geometry.boundary._errors``).

   **Mechanism:** Physically meaningful BCs (white, albedo) have
   non-negative response kernels — the reflected flux is a fraction
   (0 ≤ α ≤ 1) of the incident, never opposite-signed. A negative R
   produces negative ψ at the inflow trace, which propagates through
   the sweep as locally negative flux. The bug masquerades as
   "negative-flux artifact"; root cause is the sign of R.

   **How it hides:** Eigenvalue solves can mask sign errors by
   normalising the dominant eigenvector to be non-negative — the
   sweep's local negative-flux artifact looks like a "discretisation
   artifact" and is silently fixed.

   **Catching test (WF2.4 of the wave-2 carve):** the sign is a parse of the wall's cone, not an assertion on an
   operator: ``WallCondition.white(-0.1)`` and ``WallCondition.specular(-0.1)`` raise ``BoundaryResponseNotPositiveError`` at
   construction, a negative inflow weight is refused the same way, and a ``WallCondition`` outside the cone is unconstructible.
   Tagged ``@pytest.mark.catches("ERR-043", "ERR-046")`` on
   ``tests/gates/transport/test_wall_condition.py::test_wall_condition_parse``.

   **Lesson:** Sign invariants on response kernels MUST be asserted at
   construction. Downstream consumers (sweeps, Krylov) cannot
   distinguish a wrong-sign R from a discretisation artifact.

.. error-entry:: ERR-044
   :title: Reflection permutation is not an involution (perm ∘ perm ≠ id)


   **Status:** **TYPE SHIPPED Wave 3 2026-05-11.** The catching test then
   promised on a ``ReflectiveBoundary`` law went with the law family (retired
   2026-10-24); the catcher is the one named under "Catching test" below.

   **Failure mode:** **#5 (index error)** — the reflection-index
   construction produces a permutation that, applied twice, does NOT
   return every ordinate to itself. Typically a row-order vs
   column-order bug or a partial table (some ordinates missing from
   the reflection map).

   **Module:** ``orpheus.numerics.quadrature.ordinate_pairing.PairingNotInvolutiveError`` (the successor of
   ``ReflectionNotInvolutiveError`` of the retired ``orpheus.geometry.boundary._errors``).

   **Mechanism:** An axis reflection is its own inverse by
   definition (apply twice → identity). The
   ``PermutationOperator.is_involution`` flag (Wave 0) detects this at
   construction. If the involution check fails, the BC's
   ``apply_transpose`` returns a different permutation than ``apply``,
   breaking the adjoint identity that sensitivity-analysis pipelines
   depend on.

   **How it hides:** Forward-only solves never exercise
   ``apply_transpose``. A non-involutive reflection table passes every
   forward eigenvalue test and only fails when an adjoint pipeline
   (generalised perturbation theory, sensitivity coefficients) is
   introduced.

   **Catching test (WF2.4 of the wave-2 carve):** a deliberately broken reflection table (drop a row, swap two indices) is
   passed through :func:`~orpheus.numerics.quadrature.ordinate_pairing.ordinate_pairing` and must raise exactly
   ``PairingNotInvolutiveError``, and neither of the other two classes. Tagged
   ``@pytest.mark.catches("ERR-042", "ERR-044", "ERR-045")`` on
   ``tests/gates/numerics/test_ordinate_pairing.py::test_the_three_errors_keep_their_teeth``.

   **Lesson:** Involution is a constructional invariant on the
   reflection table. The Wave 0 ``PermutationOperator.is_involution``
   flag exists for this purpose; the BC layer must consult it and
   raise on failure rather than silently allowing a non-involutive
   permutation.

.. error-entry:: ERR-045
   :title: Reflection maps an inflow ordinate to itself rather than to its outflow partner


   **Status:** **TYPE SHIPPED Wave 3 2026-05-11.** The catching test then
   promised on a ``ReflectiveBoundary`` law went with the law family (retired
   2026-10-24); the catcher is the one named under "Catching test" below.

   **Failure mode:** **#5 (index error)** — for a non-axis-aligned
   reflection (or an axis-aligned reflection on a quadrature node
   near the axis), an inflow ordinate at the face is mapped back to
   itself, not to its outflow partner.

   **Module:** ``orpheus.numerics.quadrature.ordinate_pairing.PairingDoesNotCrossError`` (the successor of
   ``ReflectionDidNotMapInflowToOutflowError`` of the retired ``orpheus.geometry.boundary._errors``).

   **Mechanism:** Specular reflection's geometric contract is
   "every inflow Ω_n at the face has a partner Ω_n' with
   Ω_n · n = -Ω_n' · n". A reflection that maps inflow to inflow
   sets up a self-loop in the sweep dependency graph that the
   ``creates_sweep_cycle`` flag was meant to flag — but the cycle is
   TRIVIAL (length 1) and degenerates the sweep convergence theory.

   **How it hides:** Self-loops at a tangential ordinate (or a
   nearly-tangential one) look like a benign quadrature artifact and
   don't surface until per-ordinate flat-flux residual tests stress
   the redistribution path (cf. ERR-006 / Signature 1).

   **Catching test (WF2.4 of the wave-2 carve):** the invariant is the third check of
   :func:`~orpheus.numerics.quadrature.ordinate_pairing.ordinate_pairing`: every non-tangential ordinate's partner must be
   non-tangential with OPPOSITE sign on the mirror's axis (the tangential exemption rides the one shared
   half-range, :func:`~orpheus.numerics.tangential.half_range`), and a violation raises ``PairingDoesNotCrossError``. It was born as the law-side
   ``assert_reflection_maps_inflow_to_outflow`` at the coupled-block campaign task #52 (``51c22396``, 2026-07-12). The
   identity-table mutant passes involution AND measure and reds ONLY here: the three-independent-invariants lesson, realized
   as three MEASURED independent checks. Catchers tagged ``@pytest.mark.catches("ERR-042", "ERR-044", "ERR-045")`` on
   ``tests/gates/numerics/test_ordinate_pairing.py::test_the_three_errors_keep_their_teeth`` and
   ``tests/gates/numerics/test_ordinate_pairing.py::test_a_poisoned_quadrature_pairing_reddens_at_use_time`` (the identity
   table poisoned into ``quad.ordinate_permutation``).

   ⭐ **The refusal learned to name a FOLD, 2026-09-03 (#434 R2).** The
   guard's message used to end *"(ERR-045: wrong pairing, or a
   non-axis-aligned reflection that needs a different BC type)"* on
   **every** failure, and on one shipped family that diagnosis is simply
   wrong. A rule whose orbit space SPENT the mirror — ``folded_product(4,
   8)``, whose support is :math:`S^2/\sigma_y` — has no specular partner
   on that face **by construction**: the reflection acts trivially on the
   fold, so the outflow half of the pairing is not stored at all. `[M]`
   2026-09-03, ``folded_product(4, 8).measure.permutation_under(σ_y)`` is
   the **identity permutation** on the orbit space, while the same match
   against the stored representatives is ``None``; and
   ``support.by.contains(Mirror('y'))`` is ``True``. The message now says
   which symmetry was spent and that the outflow half is not stored,
   instead of sending the reader to look for a wrong table.

   ⭐ Two properties of *how* it asks are worth more than the message.
   It is asked of the support's **type**
   (``isinstance(support, Quotient)``) and of the group's own
   **containment** predicate (``support.by.contains(Mirror(axis))``) —
   not of a name, and not of a tag — so a rule folded by a group that
   merely CONTAINS the mirror (:math:`D_{2h}`, :math:`O_h`) is diagnosed
   the same way, and a group tag this module has never heard of needs no
   new arm. That is the ERR-074 lesson applied to a *diagnosis* rather
   than to a map: a message that names a group action is a claim, and the
   claim is checkable.

   **Lesson:** Reflection contracts compose: the inflow partition,
   the involution property, and the inflow → outflow image are three
   independent invariants. All three must hold; checking only one or
   two leaves a hole. ⭐ And a guard's *diagnosis* is a fourth claim,
   with its own failure mode: a message that names ONE cause on every
   red is right exactly as often as that cause is the only one.

.. error-entry:: ERR-046
   :title: Albedo / white kernel with α > 1 (sub-Markov violation)


   **Status:** **TYPE SHIPPED Wave 3 2026-05-11.** Catching test
   ships with Wave 7 Albedo / White concretes.

   **Failure mode:** **#4 (factor error)** — an albedo value
   greater than 1 is admitted by the constructor. A row-sum of the
   response kernel ``R`` strictly exceeds 1, violating the sub-Markov
   property that physically describes a non-amplifying boundary.

   **Module:** ``orpheus.transport.boundary_conditions.errors.SubmarkovViolationError`` (the successor of the class of the
   retired ``orpheus.geometry.boundary._errors``).

   **Mechanism:** ``∫ R dy ≤ 1`` is the canonical sub-Markov condition
   on a stochastic kernel (cf. Bell & Glasstone 1970 §1.5). An
   albedo greater than 1 implies a source on the boundary surface,
   which the BC framework does NOT model (sources live in ``q``, not
   in ``R``). Admitting α > 1 can drive the eigenvalue iteration to a
   spurious supercritical state where the source comes from the
   boundary, not the volumetric fission.

   **How it hides:** k-eigenvalue iteration rescales the flux to
   the dominant eigenvector regardless of where the "source" lives;
   the wrong-α run produces a higher k and a flux profile peaked
   near the boundary — both look physically plausible to anyone not
   checking the input data.

   **Catching test (WF2.4 of the wave-2 carve):** ``WallCondition.specular(1.2)`` and ``WallCondition.white(1.2)`` (and
   the one-ulp case ``1 + 2**-52``) raise ``SubmarkovViolationError`` at construction: the return fraction of the network,
   the correctly rounded ``math.fsum`` of its weights, is at most one. Tagged ``@pytest.mark.catches("ERR-043", "ERR-046")``
   on ``tests/gates/transport/test_wall_condition.py::test_wall_condition_parse``.

   **Lesson:** Range constraints on physical parameters MUST be
   enforced at construction. "α is a float" is not a contract; "α ∈
   [0, 1]" is. The typed error makes the contract grep-able and
   testable.

.. error-entry:: ERR-047
   :title: Boundary source q has nonzero entries on the outflow trace (q ∉ Γ_-)


   **Status:** **TYPE SHIPPED Wave 3 2026-05-11; the placement is unspellable since 2026-11-29**: the
   source verb of the realizer table takes the METHOD space and ``SNSource.sample`` samples on ``method_space.inflow(face)``, so
   no caller names the space a source is sampled on and the run-time check, with its class, is retired. The catching tests are the
   ones named under "Catching tests" below (the Wave 7 prescribed-inflow BC it was promised with retired with the law family in
   WF2.4).

   **Failure mode:** **#6 (convention drift)** — the source ``q`` in
   the affine form ``γ_- ψ = R G γ_+ ψ + q`` is constructed with
   nonzero entries on outflow-trace ordinates. The downstream
   realiser then writes a positive flux into outflow slots that the
   sweep will OVERWRITE — silently dropping the source contribution.

   **Module:** ``orpheus.sn.boundary.realizer.SNSource.sample`` (the class ``BoundarySourceNotOnIncomingTraceError``, which was the
   successor of the class of the retired ``orpheus.geometry.boundary._errors``, is retired on 2026-11-29).

   **Mechanism:** The affine form's ``q`` lives on ``Γ_-`` by definition.
   If the user passes an array shaped like the full ordinate set but
   populated uniformly (then, e.g. via ``ConstantInflowSource(value=2.0)`` of the retired law family, without
   masking; the present spelling of a uniform inflow is ``WallCondition.uniform(2.0)``, whose recipe lands on the
   inflow slots only), the outflow ordinates get spurious ``+2.0``
   entries that the sweep then discards. The total inflow current is
   SHORT by the masked-out fraction — a missing-source bug that
   masquerades as "boundary source is weaker than expected".

   **How it hides:** A test that imposes a uniform inflow on EVERY
   ordinate (including outflow) sums to the right total only because
   the sweep silently zeroes the outflow side. A finer test that
   sums per-ordinate inflow against the expected ``q(Ω)`` profile
   catches it.

   **Catching tests (WF2.4 of the wave-2 carve; re-scoped at layer DAG Phase 4, 2026-11-01).** The hazard was first
   caught at the coupled-block campaign task #52 (``51c22396``, 2026-07-12), where the law-side probe and the realizer's
   masked delivery of ``q`` to :math:`\Gamma_-` were pinned end to end (delivered q = the source value on inflow slots,
   exactly 0 on outflow AND tangential slots). The law family retired in WF2.4. Two kinds of catcher carry
   ``@pytest.mark.catches("ERR-047")`` today, and each sees a different defect:

   - **The direct path: a dropped inflow projector.** ``prescribed_inflow_on``, the packing rule, writes each named face
     through the projector :math:`\iota_-\circ\gamma_-` onto that face's inflow rows (:ref:`bc-domain-narrowing`).
     ``tests/gates/transport/fields/test_angular_boundary_source_sink_residual.py::TestPrescribedInflowGenerator``, rows
     ``test_inflow_written_outflow_masked_absent_face_vacuum`` (a slab, every ordinate of the supplied slot non-zero on
     purpose) and ``test_sphere_single_face`` (the one traced face of a solid sphere), call ``prescribed_inflow_on``
     with a full face slot and assert the outflow rows read exactly zero. ``[M]`` the landing's in-process arm that
     replaces the projector with the identity reddens exactly these 2 of 41 rows (this file plus
     ``tests/gates/sn/operators/test_boundary_source_from_specs.py``; ``scratch/layer_dag/phase4/landing_report.md``,
     item 5).
   - **The declared route: values on the wrong rows, and a source sampled on the wrong space.** The class
     ``tests/gates/sn/operators/test_boundary_source_from_specs.py::TestTheRecipeLandsOnTheInflowSlotsOnly`` (moved from
     ``tests/gates/transport/`` by layer DAG Phase 4: every row samples through S\ :sub:`N`'s realizer table) carries the
     marker on all its rows. ``test_every_other_row_of_that_face_is_zero`` catches values written to the wrong rows
     (``[M]`` qa's ``mask_to_outflow`` arm, ``outflow_restriction`` substituted for ``inflow_restriction`` on both
     routes, reddened 2 of the class's 6 ids, this row and ``test_the_inflow_rows_carry_the_recipes_value``, and both
     direct-path rows; re-run on the operator spelling, 2026-11-01). ``test_a_source_is_sampled_on_the_inflow_tier_of_every_face`` catches a source sampled on the wrong tier, as a
     value: the source the table's verb returns on the method space equals the terms sampled on ``method.inflow(face)``, on
     every face of the fixture, with a tier-probing sampler (``3`` on a space equal to the inflow half-trace, ``-7`` on any other),
     so a source sampled on the face's OUTFLOW half-trace, a real space of the same size that no shape check could tell
     apart, reads ``-7`` (``[M]`` 2026-11-27: an in-process mutation making ``SNSource.sample`` sample on
     ``method_space.outflow(face)`` reddens this 1 row of the module's 12; the run-time refusal and its row
     ``test_a_source_sampled_off_the_inflow_tier_is_refused`` are retired). A sampler that returns a
     whole face slot cannot reach either row: ``sample_terms`` refuses any sample whose shape is not exactly
     :math:`\Gamma_-(f)`'s, the row of ``TestTheContractIsEnforced``, which is the mechanism and not an ERR-047 catcher.

   **Why the direct path needed its own catchers (qa finding F1 of layer DAG Phase 4).** Before Phase 4 the declared
   route masked twice: ``from_method`` scattered each sample into a zero slot at
   ``trace.inflow_indices_for_face(face)``, and the packing rule (then the private ``_pack_inflow``, whose comment
   claimed it was "the only code that knows where inflow rows live") masked again with ``view[inflow] = arr[inflow]``.
   Each mask dominated the other on the only production route, so a single dropped mask was invisible there: ``[M]``
   qa's ``mask_dropped`` arm reddened 0 of the 6 ids then carrying the marker, and the only rows it reddened were the
   two direct-path rows above, which carried no marker (``scratch/layer_dag/phase4/qa_report.md``, F1). Phase 4 changed
   two things. The two hand-written index lists became two typed operators read off one object,
   ``trace.inflow_restriction(face)`` (:math:`\gamma_-`; ``method_space.restriction(face, "inflow")`` since 2026-11-29): ``from_method`` places the :math:`\Gamma_-(f)` sample with
   the scatter :math:`\iota_-`, and ``prescribed_inflow_on`` applies the projector :math:`\iota_-\circ\gamma_-`, so
   a defect in the inflow-row set reaches both paths through one operator. And the two direct-path rows carry the
   marker, so a dropped projector has a catcher. On the declared route a dropped projector stays invisible by
   construction, and that is correct rather than a gap: the image of :math:`\iota_-` already lies in
   :math:`\Gamma_-`, where the projector is the identity. The docstring of ``test_every_other_row_of_that_face_is_zero``
   states this scope.

   **Lesson:** The affine form's three terms (``G``, ``R``, ``q``) each
   live on a SPECIFIC trace space. The trace-space type tag (Wave 2)
   + the typed error (Wave 3) together encode this; future Waves
   must respect the trace-space contracts rather than treating
   ``q`` as "just a float vector".

.. error-entry:: ERR-048
   :title: Curvilinear SI sweep: pole-face WDD IC + Carlson seed source convention drift between SI and apply-matvec paths


   **Date:** 2026-05-13 (Issue #196 Phase G Step 2 Path C).

   **Status:** **CLOSED.** Two surgical patches landed in
   ``orpheus/sn/sweep.py::_sweep_1d_spherical`` and ``_sweep_1d_cylindrical``;
   catching test ``tests/gates/sn/sweep/curvilinear/test_streaming_equilibrium_curvilinear.py``
   (L0 streaming-equilibrium gauntlet, sphere + cylinder) ships
   green; 5 curvilinear regression snapshots regenerated under the
   corrected SI with three-pillar attestation; Phase E flux-shape
   sentinel xfail-strict marker removed.

   **Failure mode:** **#6 (convention drift)** — TWO simultaneous
   convention disagreements between the SI sweep
   (``_sweep_1d_spherical/cylindrical``) and the apply-matvec
   (``transport_operator_matvec_spherical/cylindrical``).  Both
   production paths converged to *their own* fixed point to machine
   precision; the two fixed points differed by ~22% L0 on the
   homogeneous reflective sphere streaming-equilibrium test.

   **Module:** ``orpheus.sn.sweep``.

   **Mechanism:**

   1. **Pole-face WDD IC (DOMINANT, ~95% of the L0 error).**
      For outward sweeps (μ ≥ 0) starting at the pole/axis cell
      i=0, the SI sweep initialised ``ψ_face_in = 0`` (``sweep.py:559``
      pre-fix).  The apply-matvec uses ``ψ_face_in = ψ_cell[i=0]``
      per Lewis-Miller §4.5 Carlson starting-direction convention
      (``operator.py:781-786``).  At the pole face A[0] = 4π·0² = 0,
      so the streaming-IN term ``|μ|·A[0]·ψ_face_in`` is identically
      zero either choice — but the WDD diamond recurrence
      ``ψ_face_out = 2·ψ_cell − ψ_face_in`` propagates the choice
      downstream.  Setting ``ψ_face_in = ψ_cell`` preserves
      ``ψ_face_out = ψ_cell`` on a flat ψ field, hence Pomraning
      isotropy at the pole.  The SI choice ``ψ_face_in = 0`` produces
      ``ψ_face_out = 2·ψ_cell`` which destroys flat-field invariance
      from cell 0 onward.

   2. **Carlson seed ``Q_bar`` source (sub-dominant, ~3% rel residual
      after fix 1 alone).**  The SI sweep built the Carlson coupled-
      pole seed source as ``Q̄ = 0.5 · Q_within_group``
      (``sweep.py:514`` pre-fix, where ``Q_within_group`` is scattering
      + fission/k + external).  The apply-matvec builds
      ``Q̄ = 0.5 · Σ_t · φ_0(ψ_input)`` (``psi_half_angle_seed.py:569``).
      At the within-group fixed point ``Σ_t · φ_0 = Q_within_group``
      exactly, so the two conventions AGREE there; off the fixed
      point during Picard iteration they DIFFER.  Driving the SI's
      Carlson seed from the previous-iter scalar flux makes the SI
      Picard recursion consume the same seed as the apply-matvec.

   **Both fixes carry previous-Picard-iter state through the
   ``psi_bc`` dict** (existing infrastructure):

   - ``psi_bc["psi_pole"]`` (sphere) / ``psi_bc["psi_pole_cyl"]``
     (cylinder): ``(N, ng)`` cell-centre ψ at i=0 from the previous
     outer iteration; carries the pole-face IC.
   - ``psi_bc["phi_0_prev"]`` (sphere) / ``psi_bc["phi_0_prev_cyl"]``
     (cylinder): ``(nx, ng)`` scalar flux from the previous outer
     iteration; carries the Carlson seed source.

   **Cold-start safety net:** on the first outer iteration neither
   key exists, so both fixes degrade gracefully to the legacy
   Phase F values (zero pole IC, ``Q̄ = 0.5 · Q_within_group``).
   Subsequent iterations use the apply-matvec conventions and
   Picard converges to the apply-matvec fixed point.

   **How it hid:**

   - **Phase F's diagnostic compared SI-vs-Krylov k_eff** (agreed to
     0.286% at n=40, decaying as O(h)); the absolute magnitude of
     the convergence gap looked like "discretisation error
     approaching zero" rather than a convention bug.
   - **Phase F regression snapshots were generated by the buggy SI**
     (``_generate_snapshots.py`` uses default ``inner_solver``); bit-
     identity preserved the wrong fixed point as the "regression
     truth" for 6 curvilinear snapshots.
   - **L0 streaming-equilibrium was not tested**; the canonical
     Pomraning isotropy test ``ψ_n(r=0) = Q/(Σ_t·Σw·(1−c))`` was
     missing from the SN suite for the SI/sweep path.  The L1
     Gate 1.1 sphere MMS test had been adapted in Phase D for an
     isotropic-flat trial that masks the redistribution path
     (``vv-principles`` §"Mode 7 — MMS simplification bias").
   - **The legacy SI SOURCE iterates** (the Picard loop is on the
     scattering source, not the angular flux), so the Picard
     residual norm reaches machine precision on the wrong fixed
     point with no observable divergence.

   **Which test catches it:**
   ``tests/gates/sn/sweep/curvilinear/test_streaming_equilibrium_curvilinear.py`` —
   26 parametrised cases (sphere/cylinder × {20,40,80} cells ×
   {4,8 or 8,16} ordinates × ``{source_iteration, krylov}``) +
   Pomraning pole isotropy gate (cv < 0.01).  Tagged
   ``@pytest.mark.l0 @pytest.mark.catches("ERR-048")
   @pytest.mark.verifies("hebert-3-432")``.

   **Lesson:** In curvilinear SN with pole/axis geometry, the
   pole-face WDD initial condition for outward sweeps at i=0 MUST
   mirror the cell-centre value (Lewis-Miller §4.5 Carlson
   starting-direction); the Carlson coupled-pole seed ``Q̄`` MUST be
   built as ``0.5 · Σ_t · φ_0(ψ_prev)``, not ``0.5 · Q_within_group``.
   The apply-matvec used the correct conventions since Phase D
   (Issue #168); the SI sweep used different conventions for both,
   and the discrepancy manifested as mesh-independent 22% L0 pole
   error.

   **This is also a Pattern 2 (single source of truth) anti-pattern
   instance:** the SI sweep and apply-matvec are TWO implementations
   of the SAME continuous operator.  Twin paths drift; Phase D's
   Carlson backport into the apply-matvec produced the
   manifestation #6 pair that Phase F partially closed and Phase G
   Step 2 surgically completes.  The architectural fix — one
   shared per-cell operator (``SNCellOperator``) composed in both
   call sites — lands in Phase G Steps 3+.

   → ``numerical-bug-signatures`` Signature 1 (curvilinear sweep
   divergence under refinement) catalogues the manifestation
   fingerprint family; ERR-026 (the original Phase D fix on the
   apply-matvec) is this defect's twin.


   .. rubric:: Manifestation #3 — cylinder per-level Carlson seed Q_bar normalisation hardcoded for sphere Σw=2


   **Date:** 2026-05-13 (Issue #196 Phase G Step 2 cylinder fix).

   **Failure mode:** **#6 (convention drift)** — sphere quadrature
   normalisation ``Σw_sphere = 2`` was hardcoded as the literal ``0.5``
   into the Carlson seed kernel ``Q_bar = 0.5 · Σ_t · φ_0``.  For
   sphere this literal happens to equal ``1/Σw_full`` and produces
   the correct seed; for any 3D quadrature (ProductQuadrature,
   LevelSymmetric, Lebedev — all with ``Σw_full = 4π``) the literal
   is wrong by factor ``2π``, producing a divergent residual.

   **Module:** ``orpheus.sn.spatial.psi_half_angle_seed`` (apply-matvec
   path), ``orpheus.sn.sweep`` (SI sphere + cylinder paths).

   **Mechanism:** The Hébert §3.9.4 (3.432)-(3.435) coupled-pole
   inward μ = −1 sweep computes the half-angle seed from a cell-
   averaged source ``Q̄ = (2ℓ+1)/2 · Σ_t · φ_0 · P_0(−1)`` for the
   ``ℓ = 0`` (isotropic) Legendre moment.  The factor ``(2ℓ+1)/2``
   is the sphere-1D angular measure ``∫P_0² dμ / 2 = 1/2`` valid
   on ``dμ`` over ``[−1, 1]``.  For 3D quadratures the
   normalisation that preserves Pomraning isotropy is
   ``1/Σw_level`` (apply-matvec, where ``φ_0`` is the per-level
   moment) or ``1/Σw_full`` (SI sweep, where ``phi_0_prev`` is the
   full scalar flux); for sphere these coincide at ``1/2`` and the
   sphere-only literal is bit-identical to either.  For cylinder
   ProductQuadrature the per-level azimuthal weight sum is
   ``2π`` ≠ ``2``, and the literal ``0.5`` produces a seed
   overshooting by ``2π × 0.5 = π``.

   **Empirical pre-fix evidence:** ``L · ψ_flat − Σ_t · ψ_flat`` on
   homogeneous reflective cylinder mixture B 1G:


   .. code-block:: text

      n_mu=2, n_phi=2:  n_cells=20: ||res|| = 6.03   → n_cells=160: 17.2 (GROWS)
      n_mu=4, n_phi=4:  n_cells=20: ||res|| = 3.40   → n_cells=160: 9.71 (GROWS)


   End-to-end fixed-source error: 580 % at ``[source_iteration-4-20]``
   gauntlet case.  Signature 1 (curvilinear sweep divergence under
   refinement) fingerprint.

   **How it hid:**

   - The Phase D Carlson seed was developed on sphere first; the
     literal ``0.5`` was correct for sphere's GL-N quadrature and
     the implementation was carried forward to cylinder unchanged.
   - The cylinder per-level loop introduced
     ``CarlsonSweepContext.weights = weights_level`` (per-level
     weight sub-array) — but ``CarlsonInwardSweep.__call__`` kept
     the sphere literal instead of consuming
     ``1/context.weights.sum()``.  The defect lived on a single
     shared file:line (``psi_half_angle_seed.py:569``).
   - Phase G Step 2 Path C **claimed** "12/12 cylinder PASS"
     in its closeout memo without running the cylinder test; the
     empirical run (this manifestation's catching test) shows
     12/12 FAILURE with up to 580 % rel error at the smallest case.

   **Empirical post-fix evidence:**


   .. code-block:: text

      Cylinder L0 streaming-equilibrium gauntlet (12 cases):
        source_iteration, n_mu=4/8, n_cells=20/40/80:  all PASS at rtol=1e-9
        krylov,           n_mu=4/8, n_cells=20/40/80:  all PASS at rtol=1e-9

      Convergence under refinement (post-fix, production solver):
        n_cells=20→160, n_mu=2/4, n_phi=2/4:  err ~ 1.5e-11 (mesh-INDEPENDENT)
        Krylov ≡ SI ≡ analytical to ~2e-12 on every grid

      Sphere streaming-equilibrium gauntlet (12 cases):  all PASS  (no regression)
      Apply-matvec invariant ``L·ψ_flat = Σ_t·ψ_flat`` (12 cases):  PASS at FP-noise
      Phase E flux-shape sentinel (2 heterogeneous MR cases):  PASS
      SN regression suite (11 snapshots, including regen'd cylinder):  all PASS


   **Which test catches it:**

   - ``tests/gates/sn/sweep/curvilinear/test_streaming_equilibrium_curvilinear.py::test_homogeneous_streaming_equilibrium_cylinder``
     — the canonical L0 streaming-equilibrium gauntlet (12 cases).
   - ``tests/gates/sn/sweep/curvilinear/test_apply_matvec_cylinder_invariants.py``
     — Promoted from the numerics-investigator's diagnostic
     ``diag_phase_g_step2_cyl_residual_pytest.py`` (retired 2026-08-09, #347,
     together with the rest of the Phase G Step 2 probe cluster — the
     promotion was the trigger its own docstring named).
     Covers (a) the apply-matvec flat-flux invariant (12 cases) +
     (b) the 4-leg 3-way standoff (12 cases): Krylov vs analytical,
     SI vs analytical, Krylov ≡ SI at machine precision.

   **Defect sites (now fixed):**

   - ``orpheus/sn/spatial/psi_half_angle_seed.py:569`` (apply-matvec
     Carlson seed kernel): ``0.5 · Σ_t · φ_0`` →
     ``Σ_t · φ_0 / weights.sum()``.
   - ``orpheus/sn/sweep.py:543/547`` (sphere SI sweep): ``0.5 · …`` →
     ``… / weights.sum()`` (bit-identical for sphere; hygiene fix
     per ``coding-elegance`` Pattern 7).
   - ``orpheus/sn/sweep.py:754/756`` (cylinder SI sweep): same form.

   **Three-pillar attestation for regenerated cylinder snapshot
   (``cyl_1g_homogeneous_product_dd_n20``):**

   1. **L0 streaming-equilibrium**: regenerated keff = 1.5 (exact
      k_∞ = νΣ_f/Σ_a for mixture A 1G), scalar_flux = 1.5 flat
      (std = 1.6e-11, cv = 1.0e-11) — Pomraning isotropy + reflective
      symmetry on homogeneous infinite medium.
   2. **Pomraning pole isotropy**: cv(ψ@i=0) ≪ 0.01 (gate by ~9
      orders of magnitude).
   3. **Variant α cross-check (structurally independent reference)**:
      ``test_phase_e_trajectory_resolvent_flux_shape_crosscheck`` 2/2
      PASS at Phase E rtols (``cyl_2g_3reg_LS4_dd_n40`` heterogeneous
      MR cylinder geometry passes — the new SI fixed point matches
      the bouncing-characteristic Variant α reference shape).  Read
      with ERR-090: those rtols (8 % / 12 %) were not derived, the
      reference then carried a 2 % one-spline error and was compared at
      the wrong radii, so this pass bounded gross errors only.

   **Lesson:** Numerical literals that LOOK like ``0.5`` may be
   encoding a quadrature-dependent normalisation
   ``1/Σw_quadrature``.  Replace all such literals with
   ``1.0/weights.sum()`` from the quadrature-in-scope per
   ``coding-elegance`` Pattern 7 (normalise at the definition site,
   not at every consumer).  The literal worked for sphere by
   coincidence (Σw=2) and broke silently on cylinder
   (Σw_level=2π).  This is a Pattern 7 failure that the original
   Phase D implementation should have avoided by construction.

   **Operating principle reaffirmed:** verification claims **MUST**
   be backed by VERBATIM paste-back from a real test run.  The
   prior Phase G Step 2 Path C closeout's "12/12 cylinder PASS"
   claim was unverified; the cylinder test was never actually run
   during that step.  Hallucinated test results are a session
   failure per Cardinal Rule 1 (correctness is CRITICAL).

   → ``numerical-bug-signatures`` Signature 1 (curvilinear sweep
   divergence under refinement) catalogues this fingerprint;
   ERR-026 manifestations #6 + #7 are this defect's twins on
   sphere (closed by Phase F+Phase G Step 2 Path C).

.. error-entry:: ERR-049
   :title: Convention drift between operator-algebra and transport_sweep — per-ordinate vs iso magnitude on the typed AngularFlux carrier


   **Date:** 2026-05-19 (R-1 Step 4 session 1 Step E — SI carve onto
   ``SourceIteration`` + typed ``AngularFlux`` diagnostic).

   **Status:** **CLOSED.**  Architectural fix landed in Phase 1.1 / A1
   commit ``de8822d`` (2026-05-22) on
   ``refactor/sn-operator-algebra``: producer-side ``/sum_w``
   normalisation at every site that emits a per-ordinate value
   (``ScatteringOperator.apply`` AngularFlux variant,
   ``FissionOperator.apply`` AngularFlux variant,
   ``PerOrdinateSource.from_isotropic`` factory).  The legacy ``×W``
   bridge in ``StreamingCollisionOperator.solve`` and the ``/W`` rescales in
   ``_solve_krylov`` / ``_solve_source_iteration`` /
   ``_make_sweep_preconditioner`` all dissolved.

   **Failure mode:** **#6 (convention drift)** — the operator-algebra
   layer (``StreamingCollisionOperator``, ``ScatteringOperator``,
   ``FissionOperator``) carried values in **per-ordinate units**
   (``ψ_n``, ``q_n = q_iso/Σw``); ``transport_sweep`` consumed an
   ``aniso_source`` argument in **iso magnitude** and applied an internal
   ``weight_norm = 1/W`` (``sweep.py:432`` pre-fix).  The carve in R-1
   Step E threaded per-ordinate ``rhs.values`` directly through
   ``StreamingCollisionOperator.solve`` to ``transport_sweep``: the per-ord
   ``q_n`` got divided by ``W`` a second time, planting the converged
   fixed point at ``k_inf/W`` instead of ``k_inf``.

   **Module:** ``orpheus.sn.operator.StreamingCollisionOperator.solve`` (the
   consumer-side bridge site); root cause is the convention asymmetry
   between ``orpheus.sn.scattering.ScatteringOperator.apply`` (typed
   producer; pre-A1 emitted iso magnitude on the AngularFlux variant)
   and ``orpheus.sn.sweep.transport_sweep`` (consumer; pre-A1 expected
   iso magnitude and applied internal ``/W``).

   **Mechanism:** the operator-algebra factorisation
   ``(L + C − S)·ψ = q_ext`` is unit-stable at the typed level — every
   operand carries the per-ordinate magnitude ``ψ_n`` and the per-
   ordinate source ``q_n = q_iso/Σw``.  The pre-A1 ``transport_sweep``
   took the iso-magnitude scalar source ``q_iso`` and applied
   ``weight_norm = 1/Σw`` internally as part of the within-cell balance
   ``q_iso/Σw + Σ_t · ψ_n``.  The two conventions are individually
   correct; the bug is at the **boundary** where the operator-algebra
   hands its per-ordinate source to the sweep, expecting "this is
   already per-ord" and the sweep applying ``/Σw`` anyway.

   For a homogeneous reflective uniform-source problem
   ``Σ_t · ψ_n = q_n``, the *correct* fixed point is
   ``ψ_n = q_n/Σ_t = (q_iso/Σw)/Σ_t``.  Pre-fix the SI carve produced
   ``ψ_n = q_n/(Σw · Σ_t) = q_iso/(Σw² · Σ_t)`` — a factor of ``Σw``
   too small.  For an eigenvalue problem the same factor propagates to
   ``k_eff = (νΣ_f·φ) / (Σ_a·φ)`` indirectly via the within-group SI
   recursion's source magnitude; the empirical drift was
   ``k_recovered/k_ref ≈ 1/(Σw·c_s)`` where ``c_s = Σ_s/Σ_t`` is the
   group's scattering ratio.  For Gauss-Legendre N=8 (``Σw = 2``) and a
   typical scattering-dominated thermal group ``c_s ≈ 0.9``, the
   observed ratio was ``1/(2·0.9) = 0.556`` — consistent with the
   ``1.4844/1.875 = 0.7917`` slab-2eg signature once the eigenvalue
   power-iteration's group-source mixing is accounted for.

   **How it hid:**

   - **Krylov inner solver was unaffected.**  The Krylov path
     (``_solve_krylov``) called the sweep ONLY as a preconditioner
     (``preconditioner=lambda q: q`` per session 1 Step D's explicit
     identity), so the convention bridge was a no-op.  The eigenvalue
     outer iteration converged for the Krylov path on every
     ``homogeneous_kinf`` case at rtol ≤ 1e-8.  Slab-2eg-SI was the
     failing leg.

   - **Slab-1eg-SI passed by accident.**  One-group problems are
     flux-shape independent (``k_inf = νΣ_f/Σ_a`` doesn't depend on
     ``φ`` shape per the ``vv-principles`` 1-group-degeneracy rule).  The
     convention drift left the relative shape of ``φ`` unchanged on
     homogeneous-1g; the keff ratio between corrected and drifted
     paths cancels.  Multi-group eigenvalue is where the bug surfaces.

   - **L0 streaming-equilibrium tests were missing for the SI path**
     in the pre-Phase-1.1 suite.  The L1 ``test_kinf_homogeneous.py``
     was the only multi-group gate; its first failing case
     (``slab-2eg-source_iteration``, ``keff=1.4844`` vs
     ``ref=1.875``) was the diagnostic trigger.

   - **Pre-A1 the consumer-side ``×W`` bridge in
     ``StreamingCollisionOperator.solve`` had been added in R-1 Step C to
     paper over the asymmetry**; Step E's principled carve removed
     the bridge and exposed the underlying convention drift.

   **Empirical pre-fix evidence (R-1 Step E pre-Phase-1.1):**


   .. code-block:: text

      Slab GL-N=8 (Σw = 2.0):
        source_iteration:  keff = 1.4844  ref = 1.8750  rel_err ≈ 21%
        krylov:            keff = 1.8750  ref = 1.8750  rel_err ≈ 0% (unaffected)

      Sphere GL-N=8:
        source_iteration:  keff = 1.4844  ref = 1.8750  rel_err ≈ 21%

      Cylinder ProductQuadrature (Σw_full = 8.0):
        source_iteration:  keff scaled by similar factor

      Streaming-equilibrium fixed-source on slab:
        pre-fix:   ψ_n = q_iso / (W² · Σ_t)   (factor W too small)
        post-fix:  ψ_n = q_iso / (W · Σ_t)    (correct)


   **Empirical post-fix evidence (Phase 1.1 A1):**


   .. code-block:: text

      L1 kinf_homogeneous suite (8 coords × 2 inner_solvers × 3 ng_keys + 6 cyl):
        35 passed + 5 xfailed (xfails pre-existing per #200)

      L1 bridge-regression suite (Phase 1.3,
      TestInvertibleSolveBridgeRegression):
        10/10 PASS — including all 3 coords × {2eg, 4eg} SI carve k_inf at rtol < 1e-9.

      L0 streaming-equilibrium curvilinear:
        77 pass + 1 skip on the spatial/ slow gate


   **Which test catches it:**

   ``tests/gates/sn/operators/test_streaming_collision_operator.py::TestStreamingCollisionSolveBridgeRegression``
   (R-1 Step 4 Phase 1.3 promotion from
   ``derivations/diagnostics/diag_r1_step_e_invertible_solve_w_bridge.py``).
   The gate was authored as ``TestInvertibleSolveBridgeRegression`` in
   the ``test_invertible_operator`` module, then directly under
   ``tests/gates/sn/``; the SN taxonomy reorg moved
   that module to ``tests/gates/sn/operators/`` on 2026-06-01 (``105ce125``)
   and the ``InvertibleOperator → StreamingCollisionOperator`` rename
   re-spelled both module and class on 2026-07-28 (``8367346f``).
   Three test methods, each carrying ``@pytest.mark.l1
   @pytest.mark.catches("ERR-049")
   @pytest.mark.verifies("transport-cartesian",
   "sn-curvilinear-homogeneous-kinf-recovery")``:

   1. ``test_slab_uniform_roundtrip_composite`` — slab
      ``(L+C).solve((L+C).apply(ψ=1)) == ψ=1`` to machine zero
      (streaming-free check; pre-fix gave ``1/W``).
   2. ``test_fixed_source_homogeneous_reflective_recovers_q_over_sigma_composite``
      — parametrised over slab/sphere/cylinder; converges to
      ``ψ_n = q_n/Σ_t`` per ordinate (pre-fix gave ``q_n/(W·Σ_t)``).
   3. ``test_si_carve_recovers_analytical_kinf`` — parametrised over
      {slab, sphere, cylinder} × {2eg, 4eg}; end-to-end SI inner
      solver on homogeneous reflective converges to analytical
      ``k_inf`` at rtol < 1e-9 (pre-fix failed every ng≥2 case at
      ~21% drift).

   Methods 1 and 2 gained the ``_composite`` suffix when the
   ``TimedFullField`` dispatch arm became the only surviving arm; the
   unsuffixed twins they mate with no longer exist.

   The N5 unit pin
   ``tests/gates/sn/operators/test_streaming_collision_operator.py::TestSolve::test_solve_consumes_per_ordinate_rhs``
   (``@pytest.mark.l0``) structurally pins the new contract:
   ``StreamingCollisionOperator.solve`` forwards ``rhs.values`` to
   ``transport_sweep`` bit-equal — no ``×W`` or ``/W`` rescaling on the
   hot path.

   **Lesson** (cf. ``.claude/lessons.md`` L17 + L18): a carve that crosses
   subsystem boundaries (operator algebra ↔ sweep, scalar ↔ per-ord,
   packed ↔ typed) MUST start with a written convention crosswalk
   table.  When the producer and consumer disagree, fix the
   **producer** (Pattern 7 per ``coding-elegance``): place the
   ``/Σw`` normalisation at the producer boundary, not at every
   consumer.  Consumer-side bridges multiply with every new consumer;
   producer-side normalisation costs once and dissolves the bridge
   class entirely.

   **Why a capability-style fix wouldn't have worked:** during R-1
   session 1 a brief flirtation considered "the convention is part of
   the value's type — wrap ``q`` in a ``PerOrdinateSource`` vs
   ``IsotropicSource`` and let dispatch decide".  The implementation
   sketch ran into the dispatch-on-magnitude trap: the underlying ψ
   values are still floats, so the type tag only documents the
   expected magnitude, doesn't enforce it.  The principled fix is
   to normalise at the producer — once at the boundary, never again
   downstream.

   → ``numerical-bug-signatures`` Signature TBD (multi-group SI keff
   drift by factor ``1/(Σw·c_s)`` while Krylov passes) catalogues
   the fingerprint family; ERR-048 (curvilinear SI sweep convention
   drift) is the structural sibling on a different convention axis
   (Carlson seed source vs WDD pole-face IC, not per-ord magnitude).

.. error-entry:: ERR-050
   :title: Silent preconditioner fallback breaks stateful-inverse contract — KrylovAcceleration(preconditioner=None) defaulted to L.solve which read history from GMRES residual vectors


   **Date:** 2026-05-19 (R-1 Step 4 session 1 Step D — Probe B sphere
   identity-precond diagnostic).

   **Status:** **CLOSED via structural supersession.**  The original
   session-1 plan A2 proposed advertising a ``CAP_STATELESS_INVERSE``
   capability and gating ``KrylovAcceleration`` on it (issue #203).
   On 2026-05-22 the user-led architectural read identified the
   deeper cause: 1D ``transport_sweep`` was duplicating the M-M
   Carlson coupled-pole seed inline (calling
   ``carlson_inward_sweep_from_source`` directly + computing
   ``Q_bar`` inline) while the matvec already routed through
   ``MorelMontryAngularSweep.psi_half_seed``.  Phase 1.2
   (commit ``c93355c``) unified both consumers through M-M's
   ``psi_half_seed`` strategy: ``StreamingCollisionOperator.solve(rhs, *,
   initial_guess=None)`` is now a pure function — the Carlson seed
   travels through the explicit ``initial_guess`` kwarg, not through
   the lag-1 frame ``rhs(1)``.  From then on ``KrylovAcceleration``'s
   ``preconditioner=None`` default invoked ``L.solve(q)`` with
   ``initial_guess=None``, which the M-M closure interprets as
   **explicit cold start** (deterministic zero seed via
   ``psi_half_seed`` cold-path).  The silent-fallback path no longer
   existed; the capability-flag patch was unnecessary.  Issue #203
   closed by supersession.

   **The default itself retired on 2026-10-05** (``c1dc0c3d``, the #200
   follow-up): :class:`~orpheus.numerics.iteration.KrylovAcceleration`
   takes its left preconditioner as a keyword-only
   :class:`~orpheus.numerics.operator.LinearOperator` with no default,
   checked for ``apply`` at construction, and plain GMRES is written
   ``preconditioner=IdentityOperator()`` at the call site.  So
   ``KrylovAcceleration(..., preconditioner=None)`` is now unspellable:
   it raises ``TypeError`` at construction, and omitting the keyword
   raises the interpreter's missing-argument ``TypeError``.  This entry's
   bug class, a default that falls back silently to a primitive whose
   precondition the caller does not know, has no default left to live in
   (the lesson's second option below, "require explicit caller choice").
   The user's reasons for no default (2026-10-04): no preconditioner is
   right for every model (:math:`A^{-1}` is the sweep for SN and the whole
   solve for diffusion), and a silent identity default would hand the
   next model's Krylov path the failure of #200, an iteration count
   growing with the mesh.  They are recorded on
   :ref:`sn-krylov-sweep-preconditioner`.

   **Failure mode:** **#4 (wrong recursion / state)** — a "stateless"
   fallback path silently coupled to caller state that GMRES residual
   inputs did not carry.  The bug class is "the default invokes a
   primitive whose precondition (stateful caller) is not advertised
   in the type system".

   **Module:** ``orpheus.sn.operator.StreamingCollisionOperator.solve`` (pre-fix
   read ``previous = rhs(1)`` to seed the M-M Carlson closure) +
   ``orpheus.numerics.iteration.KrylovAcceleration`` (pre-fix
   ``preconditioner=None`` silently defaulted to invoking ``L.solve``
   on each GMRES residual).

   **Mechanism:** the curvilinear M-M closure
   (Hébert §3.9.4 Eqs. 3.432-3.435) needs a half-angle ψ seed to start
   the inward (``μ=−1``) sweep.  Pre-Phase-1.2 the seed came from the
   lag-1 frame of the iterate via ``rhs(1)`` on the ``AngularFlux``
   history machinery — adequate for the source-iteration loop where
   each call passes a true ψ iterate with valid history.  GMRES feeds
   **residual vectors** into the preconditioner; residuals have no
   history (``rhs.history_depth == 0``); ``rhs(1)`` then returned the
   ``AngularFlux`` default (zeros via the cold-frame fallback).  The
   M-M closure with a zero half-angle seed is a **poor preconditioner
   for curvilinear** geometries — the Krylov polynomial
   ``M⁻¹·A·δ`` is non-identity-like and destabilises GMRES.  Slab
   sweeps use no M-M closure (no curvilinear pole), so the slab
   default-sweep precond worked correctly.  Sphere/cylinder
   default-sweep precond exhibited 470× iteration-count blowup and
   keff oscillation around the wrong fixed point.

   **How it hid:**

   - **Slab default-sweep worked.**  The M-M closure is curvilinear-
     only; slab sweeps never read the half-angle seed.  Step D's
     probe A (slab) converged in 1-2 outer iterations under either
     precond choice.  The diagnostic only surfaced when probe B
     exercised sphere.

   - **The capability advertisement (``CAP_SOLVE``) was uniform across
     L+C operands**; the type system gave no signal that "this
     ``L.solve`` reads ``rhs(1)``" was a precondition any caller had
     to satisfy.  Stateful coupling was implicit in the source-
     iteration loop's design but not enforced anywhere.

   - **The fallback path was implicit.**
     ``KrylovAcceleration(preconditioner=None)`` invoked
     ``self.L.solve(q)`` for every GMRES residual — there was no
     log, no warning, no type signal that the precondition (``q``
     must be a valid iterate with history) was being violated.
     Residual vectors had ``history_depth=0`` and ``rhs(1)`` silently
     returned the cold-frame default (zeros).

   - **The slab cross-check ``passed`` for the wrong reason.**  The
     slab Krylov leg of every ``test_kinf_homogeneous`` case
     converged because slab doesn't trigger the M-M closure.  The
     sphere/cylinder Krylov legs failed; that was the diagnostic
     trigger.

   **Empirical pre-fix evidence (R-1 Step D Probe B, 2026-05-19):**


   .. code-block:: text

      sphere-2eg-krylov, 5 outer iterations:
        default (None) precond:  keff = 0.7..1.5..1.3..1.7..1.4  (oscillating)
        identity precond:        keff = 1.8750 (converges)

      slab-2eg-krylov, 3 outer iterations:
        default (None) precond:  keff = 1.8750 (converges in 1 outer)
        identity precond:        keff = 1.8750 (converges in 1 outer)

      Inner iteration count on sphere default-precond:  ~470× the count
      on identity-precond (GMRES restarted repeatedly without progress).


   **Empirical post-fix evidence (Phase 1.2, 2026-05-22):**


   .. code-block:: text

      Phase 1.2 made StreamingCollisionOperator.solve a pure function:
        signature pre-fix:   solve(rhs)  →  read rhs(1) for Carlson seed
        signature post-fix:  solve(rhs, *, initial_guess=None)  →  seed
                             reads initial_guess explicitly; rhs(1) no
                             longer touched.

      KrylovAcceleration(preconditioner=None) on a residual vector now
      invokes LC.solve(residual) — initial_guess=None → cold-start M-M
      seed (deterministic zero).  The M-M closure was then still a poor
      preconditioner for curvilinear under cold-start (tracked then by
      #200), but the path was no longer silent and no longer
      stateful.  Identity-precond stayed the production choice until
      #200 (2026-10-04) made the sweep the preconditioner.

      L1 kinf_homogeneous suite:           35 passed + 5 xfailed (unchanged)
      L1 bridge-regression (Phase 1.3):   10/10 PASS
      L1 precond-safety (Phase 1.3):       4/4 PASS


   **Which test catches it:**

   ``tests/gates/sn/solve/test_krylov_curvilinear_precond_safety.py`` (R-1 Step 4
   Phase 1.3 promotion from
   ``derivations/diagnostics/diag_r1_step_d_probe_b_identity_precond.py``).
   The marks are module-level, ``pytestmark = [pytest.mark.l1,
   pytest.mark.verifies("transport-cartesian",
   "sn-curvilinear-homogeneous-kinf-recovery"),
   pytest.mark.catches("ERR-050")]``, so every row of the file carries the
   ERR-050 claim; the two functions that bear it are:

   1. ``test_identity_preconditioner_recovers_kinf`` — parametrised
      over {slab, sphere, cylinder}.  Pins the unpreconditioned arm:
      the typed Krylov inner solver with an explicit identity
      preconditioner converges to analytical ``k_inf`` at rtol < 1e-8.
      It was the production contract until #200 (2026-10-04).

   2. ``test_production_preconditioner_recovers_kinf`` — parametrised
      over {slab, sphere, cylinder}.  The production driver's
      preconditioner, the sweep (#200, ``splitting.implicit.inverse()``
      stated by ``orpheus.sn.solver._within_group_green_krylov`` as the
      left preconditioner of the Green's ``Krylov`` realisation), converges to the
      analytical ``k_inf`` at rtol < 1e-8 on every coordinate system.
      Its ``[slab]`` row is the **structural-fix sentinel** for the
      silent-fallback bug class: slab is the geometry where
      preconditioner quality (curvilinear M-M cold-start convergence) is
      NOT the confound.  If the structural fix is reverted (e.g. a
      stateful ``rhs(1)`` read re-introduced inside ``L.solve``), the
      slab sweep would destabilise on residual inputs because a residual
      carries no valid history, while the unpreconditioned slab row of
      item 1 stays green, which points directly at a stateful
      preconditioner.

   The companion structural pin WAS
   ``TestSolve::test_solve_forwards_explicit_initial_guess_to_sweep``
   (``@pytest.mark.foundation``, in the module now at
   ``tests/gates/sn/operators/test_streaming_collision_operator.py``): it
   spied on the sweep and verified the seed came from the explicit
   ``initial_guess`` kwarg, NOT from any ``rhs(1)`` history lookup.  It
   was retired on 2026-07-05 (``8cf52153``) together with the channel it
   pinned — #280 step 2.5c removed the vestigial ``initial_guess`` seed
   threading, so ``StreamingCollisionOperator.solve`` now accepts the
   kwarg only to satisfy ``SupportsSeededApply`` and DROPS it.  The
   surviving pin on the same invariant is
   ``tests/gates/sn/operators/test_streaming_collision_operator.py::TestSolveTimedFullField::test_rhs_boundary_seeds_the_sweep_inflow``
   (``@pytest.mark.foundation``), which patches ``CumprodScan.sweep``
   and asserts the sweep's inflow trace comes from the explicit
   ``rhs.boundary`` argument.  That is the stronger statement: there is
   no longer a seed channel with history semantics for a silent
   fallback to read.

   Until 2026-10-05 a third function,
   ``test_default_sweep_preconditioner_recovers_kinf_on_slab``, ran the
   slab through the ``preconditioner=None`` default as the sentinel of
   that path.  From #200 on, the default and the production driver built
   bit for bit the same sweep, so the two slab rows tested one object;
   the elegance review of #200 merged the default row into the
   ``[slab]`` row of ``test_production_preconditioner_recovers_kinf``,
   keeping its argument (``c1dc0c3d``), and the default it exercised was
   retired in the same commit.

   **Why the curvilinear sweep is pinned through the production rows:**
   the curvilinear sweep is a correct preconditioner since the direct
   curvilinear inverse (#282, #280) made it a single-pass exact inverse,
   and the production driver hands it to GMRES
   (:ref:`sn-krylov-sweep-preconditioner`).  Until #200 the curvilinear
   sweep-preconditioned case was deliberately unpinned, because the
   cold-start M-M closure of that time was a poor preconditioner and the
   production choice was the identity.

   **Lesson** (cf. ``.claude/lessons.md`` L19 + L21): default values for
   behavioural parameters MUST either advertise their preconditions in
   the type system (``CAP_STATELESS_INVERSE``-style capability gating)
   OR require explicit caller choice (no default at all).  When you
   catch a "default fell back silently to a stateful primitive" bug,
   the **first** fix to consider is **structural unification**: are
   the two consumers actually different applications of the same
   operator?  If yes (here: sweep and matvec both apply the same
   ``(L+C)`` operator, only differing in which ψ they feed the M-M
   closure as the seed), unify them through one strategy.  Reduce
   strategies; don't add alternatives.  The structural fix (Phase
   1.2) eliminated the bug class without needing a capability flag —
   a stronger result than the original A2 plan because
   ``StreamingCollisionOperator.solve`` is now a pure function with no
   silent paths to deprecate.

   → ERR-049 (convention drift) is the sibling defect — both arose
   during the R-1 Step 4 carve when the operator-algebra layer met
   the legacy sweep implementation; both closed by Phase 1.1 + Phase
   1.2 of the consolidation plan.

.. error-entry:: ERR-051
   :title: GalerkinProjection.assert_galerkin_idempotency asserted :math:\Pi R = I instead of :math:\Pi R = 4\pi \cdot I (no-prefactor SH convention)


   **Status:** **CAUGHT IN PHASE 1 P1.6 (2026-05-26, moment-space + layering plan).** Method deleted; sole caller deleted alongside.

   **Failure mode:** **#6 (convention drift)** — the method's docstring named the discipline ("Galerkin idempotency :math:`\Pi R c = c`") but the no-prefactor SH basis convention installs a :math:`4\pi` factor that the addition-theorem reconstruction carries (:math:`R = (2\ell+1) \cdot S_0`, and the discrete Gram diagonal is :math:`4\pi/(2\ell+1)`, so the composition :math:`\Pi R = 4\pi \cdot I`, not :math:`I`). The discipline-statement was generic; the SH convention demanded a :math:`4\pi` correction the method did not apply.

   **Date discovered:** 2026-05-26 Phase 1 audit while designing the V&V test suite for the ERR-039 endpoint (``tests/gates/numerics/test_spherical_harmonic_space.py``).
   **Module:** ``orpheus.numerics.projection.GalerkinProjection.assert_galerkin_idempotency`` (now deleted).

   **Mechanism:** The method was added during Wave 0 alongside the ``ProjectionOperator`` ABC. The implementer drafted the assertion from the abstract Galerkin-idempotency statement ":math:`\Pi R = I` on the coefficient space", forgetting that the convention-bearing SH basis carries an implicit metric (the :math:`4\pi/(2\ell+1)` Gram diagonal) which modifies the discrete identity by a factor of :math:`4\pi`. The method called ``np.testing.assert_allclose(self.apply(reconstruction.apply(c)), c)`` — directly asserting :math:`\Pi R c = c`, not :math:`\Pi R c = 4\pi c`.

   **How it hid:** **The method was never called against the production (Π, R) pair.** Its sole call site — lines 368-381 of the ``test_projection_operators`` module, then under ``tests/gates/numerics/`` (the call site deleted in P1.6, the module itself retired on 2026-06-23 in ``501d4431``) — deliberately built a **non-orthogonal Y matrix** so the method would raise:


   .. code-block:: python

      def test_method_signals_violation(self):
          # Construct a deliberately-broken Galerkin pair: use a
          # non-orthogonal Y matrix so Π R ≠ I.
          Y = rng.standard_normal((N, L + 1, 2 * L + 1))   # ← random Y, NOT a quadrature basis
          M = MomentProjection(weights=weights, Y=Y, L=L)
          R = HarmonicMomentReconstruction.from_Y(Y)
          with pytest.raises(AssertionError, match="Galerkin idempotency"):
              M.assert_galerkin_idempotency(R, c, atol=1e-10)


   The test pattern is: "construct a broken pair → call the method → assert it raises." The method's docstring claim — that it would NOT raise on a correct pair — was never tested. Net effect: the method shipped with a wrong-identity error AND the test silently agreed because no one verified what "correct" should look like.

   **How caught:** Phase 1 P1.5 designed ``test_pi_R_is_4pi_identity_on_band_limited`` for the ERR-039 endpoint. The test built the genuine :math:`(\Pi, R)` pair on a Lebedev-13 / :math:`L=3` quadrature and discovered :math:`\Pi R = 4\pi \cdot I`, NOT :math:`I`. Audit traced back to ``assert_galerkin_idempotency``'s docstring; the discrepancy was the smoking gun. The sole caller's deliberately-broken-Y construction confirmed the test pattern was negative-only.

   **Fix:** Delete the method and its sole caller (P1.6). The genuine identity is now pinned by:

   - ``tests/gates/numerics/test_spherical_harmonic_space.py::test_pi_R_is_4pi_identity_on_band_limited`` (uses ``@pytest.mark.verifies("pi-r-equals-4pi-i")`` — the existing Sphinx equation label).
   - ``TestGalerkinIdempotencyOnLebedev::test_pi_R_is_identity_on_band_limited``, then in the ``test_projection_operators`` module under ``tests/gates/numerics/`` (the sibling test that already pinned :math:`\Pi R = 4\pi \cdot I` correctly — pre-existed; was orphaned by the wrong-identity method's coexistence). *(That sibling module was retired by the Frame campaign on 2026-06-23 in ``501d4431``; the surviving pin is the ``tests/gates/numerics/test_spherical_harmonic_space.py`` test above.)*

   **Lesson:** **Every contract-validation method (``assert_X``, ``check_X``, ``verify_X``) MUST be tested against AT LEAST one correct instance where it must NOT raise AND AT LEAST one broken instance where it MUST raise.** Negative-only testing ("we fed it a broken case and it raised") validates the method's *raising behavior* but NOT its *invariant claim*. The bug surface in this defect was the TEST, not the method per se — the test never asked "does the method correctly distinguish correct from broken?", only "does it raise on broken?". Both halves are needed; either alone is a discipline failure that hides wrong-invariant claims indefinitely.

   This generalizes the L11 lesson ("cross-checks must be structurally independent"): the cross-check here was not even procedural — it was *self-referential* (the broken Y was constructed precisely to make the wrong assertion succeed at raising). The structural-independence requirement applies to ALL test design, not just numerical cross-checks.

   **Test reference:** ``tests/gates/numerics/test_spherical_harmonic_space.py::test_pi_R_is_4pi_identity_on_band_limited``. Tagged ``@pytest.mark.l1`` and ``@pytest.mark.catches("ERR-039", "ERR-051")`` — the follow-up landed, so the test carries both ids: it was authored for the ERR-039 endpoint and ERR-051 surfaced as a side effect of writing it. It is this entry's sole catcher.

   → ERR-039 is the sibling: both are convention-drift failures of the SH Galerkin discipline that conflated the discrete metric with the abstract identity. ERR-039 was the operator-side conflation (``Π* = R``); ERR-051 was the verification-method-side conflation (``Π R = I``). Both closed by Phase 1 of the moment-space + layering plan (refactor/moment-space-and-layering, commits 0eb9cf3..c5be4b0).

.. error-entry:: ERR-052
   :title: Power iteration without per-step flux renormalisation: subcritical cases underflow to denormalised FP and converge to a meaningless keff ratio


   **Status:** **CAUGHT 2026-05-26** while resolving pre-existing failures inherited from ``refactor/sn-operator-algebra@62994ad`` before starting Phase 3 of the moment-space + layering plan. Fixed in the same session.

   **Failure mode:** **#3 (missing factor)** — the textbook power-iteration formula ``ψ_{n+1} = (1/k_n) A^{-1} F ψ_n`` requires an explicit renormalisation step ``ψ_{n+1} /= ||ψ_{n+1}||`` to prevent the iterate from growing (supercritical, ``k > 1``) or decaying (subcritical, ``k < 1``) geometrically. The codebase's two implementations — ``orpheus.numerics.eigenvalue.power_iteration`` (legacy) and ``orpheus.numerics.iteration.KEigenvalue.solve`` (canonical going forward, per P3.4 of the moment-space + layering plan) — **both** omitted the renormalisation.

   **Date discovered:** 2026-05-26 during pre-Phase-3 baseline verification. The failing test (``tests/gates/sn/operators/test_boundary_conditions.py::TestSNBCSweepBehavior::test_vacuum_keff_lower_than_reflective``) was inherited unchanged from the ``refactor/sn-operator-algebra`` base; verified to fail identically there (commit 62994ad), confirming the bug pre-dates Phase 1.

   **Module:** ``orpheus.numerics.eigenvalue.power_iteration`` (legacy, currently the ``solve_sn`` outer path) and ``orpheus.numerics.iteration.KEigenvalue.solve`` (canonical, will replace ``power_iteration`` in P3.4). Both have the same structural omission.

   **Mechanism.** Inside the outer loop both implementations did:


   .. code-block:: python

      for n in range(1, max_iter + 1):
          flux_old = flux.copy()
          keff_old = keff
          q = solver.compute_fission_source(flux, keff)   # F·ψ / k
          flux = solver.solve_fixed_source(q, flux)       # (L+C-S)^{-1} · q
          keff = solver.compute_keff(flux)                # ratio of integrals
          if solver.converged(...): break


   Without renormalisation, the iterate scales by approximately ``keff`` per step (the power-method ratio). For a 2cm slab with the 2-group SN benchmark material (``k_inf = 1.875``):

   - **Reflective BCs** (no leakage, physically ``k = k_inf = 1.875 > 1``): flux grows ~1.875× per outer step, but converges in 3-4 outers — the growth never reaches FP overflow. Test passes **accidentally**.
   - **Vacuum BCs** (the slab is supercritical with ``k ≈ 1.67 < k_inf``, but the test only needs ``k_vac < k_refl``, which is the physically correct ordering): flux decays each step if the leakage is enough to push the operator's spectral radius below unity in the iterate's working magnitude. After ~30-60 outer steps the flux saturates at IEEE-754 **denormalised** magnitude (``~1e-39`` to ``1e-43``); both ``compute_keff = ∫νΣ_f φ / ∫Σ_a φ`` and the convergence-test residual become ``0/0`` ratios that round to spurious values. The legacy ``converged()`` method's ``max(||ψ||, 1e-30)`` floor magnifies the false-positive (the floor caps the denominator and produces a deceptively-small ``dphi``); the iteration claims ``converged=True`` at a meaningless fixed point. The two inner solvers (``source_iteration`` vs ``krylov``) project onto different residual modes during the collapse, hence each reports a different bogus keff (SI: 1.94 ≈ k_g1_pure = 2.00 — degenerated to the thermal-only spectral shape; Krylov: 1.67 — close to the physical answer but with denormalised flux).

   The keff ratio ``(F·φ, φ) / (A·φ, φ)`` is scale-invariant in φ, so per-step renormalisation ``ψ /= ||ψ||`` preserves keff while keeping the iterate at unit norm — the textbook power-iteration form. Post-fix all paths converge to **keff = 1.6693** (slab is subcritically supercritical: k_inf=1.875 reduced by leakage to 1.67, still > 1), with **psi_max = 0.089** (well-conditioned, not denormalised), in **n_outer = 6** (not the 64-step cap), with **SI and Krylov agreeing** to 1e-9.

   **How it hid.** Every existing L1 eigenvalue test in ``tests/gates/sn/verification/analytical/test_kinf_homogeneous.py`` (and the in-suite ``test_invertible_operator.py`` regression matrix) uses **reflective** BCs. Reflective always gives ``keff = k_inf > 1``, where the flux grows but the iteration terminates before the growth blows up. The vacuum-eigenvalue path had **zero L1 coverage**; the only test exercising vacuum + power iteration was ``test_vacuum_keff_lower_than_reflective``, which has been failing on the base branch since at least the ``refactor/sn-operator-algebra`` cut (verified at commit 62994ad). The failure pre-existed Phase 1 — Phase 1 inherited and did not introduce it.

   Compounding the gap: ``solve_sn`` (``orpheus/sn/solver.py:992-996``) hardcodes ``IterationHistory(..., converged=True)`` regardless of the solver's actual ``converged()`` return value, masking the convergence-state defect from any caller that only inspects the history.

   **How caught.** Pre-Phase-3 baseline run: progressive-chunk pytest exposed 2 failures on the moment-space-and-layering branch. The user (per ``feedback_fix_bugs_immediately``) directed fix-on-this-branch-before-Phase-3. Static analysis by ``numerics-investigator`` narrowed the suspect set; probe-cascade discrimination (``source_iteration`` vs ``krylov``, isolated subprocesses, ``python -c`` vs ``python script.py`` path differences) pinned the failure to the iteration loop; reading ``power_iteration`` source revealed the missing ``flux /= ||flux||``.

   **Fix.** Add the standard power-method renormalisation at the end of each outer step, before the keff update:


   .. code-block:: python

      norm = float(np.linalg.norm(flux))
      if norm > 0.0:
          flux = flux / norm
      keff = solver.compute_keff(flux)


   Applied identically in:

   - ``orpheus/numerics/eigenvalue.py:power_iteration`` (legacy; retires in P3.4)
   - ``orpheus/numerics/iteration.py:KEigenvalue.solve`` (canonical going forward)

   Both call sites annotated with an ``ERR-052`` reference in the inline comment so future readers see the load-bearing reason.

   **Lesson.** **Every BC type needs its own L1 eigenvalue test at multi-group.** "Reflective passes" does NOT generalise — reflective is the easy case for power iteration (flux growth is bounded by the small iteration count needed for ``k > 1`` cases); vacuum, white, and albedo BCs exercise the subcritical regime where the growth ratio is ``< 1`` and the iterate decays. Coverage by BC type is a separate axis from coverage by mesh / multigroup / scattering order. The moment-space + layering plan's P3.4 verification programme will install an ``L1`` test matrix indexed by ``(BC, geometry, group count)`` — that matrix would have caught ERR-052 the first time vacuum BCs were exercised on a multiplying medium.

   **Secondary surface — Krylov inner-iteration budget.** The unit-production-rate normalisation alters the GMRES initial guess at each outer step (the previous un-normalised trajectory inherited a warmed-up subspace; the normalised trajectory does not). On ``sphere-2eg-krylov`` this raised the per-outer-iter GMRES count from ~50 to ~600 — and the L1 test ``_TIGHT_KW`` budget of ``max_inner=300`` was no longer sufficient. The inner solve was hitting the cap, returning an under-converged result, and the outer iteration accumulated ~2.4e-7 keff drift before claiming convergence. The fix was ``max_inner=300 → 1000`` in ``tests/gates/sn/verification/analytical/test_kinf_homogeneous.py::_TIGHT_KW``, restoring FP-precision keff for all 28 ``(coord, ng, inner_solver)`` variants. Issue #200 then tracked the longer-term reduction; it landed on 2026-10-04 as the sweep preconditioner (:ref:`sn-krylov-sweep-preconditioner`), which removes the growth of the GMRES count with the mesh (on the Krylov path the ``max_inner`` budget counts restart cycles, ERR-053). The production ``solve_sn`` default (``max_inner=200``) is unaffected — this is purely an L1 verification budget for the tightest reference-comparison gate.

   Secondary lesson: **``IterationHistory.converged=True`` was hardcoded** in ``orpheus/sn/solver.py:992-996``, decoupled from the solver's actual convergence flag. This is a latent bug worth a follow-up fix (low severity — the keff value is correct post-ERR-052; only the ``converged`` field is misleading). Tracked as P3.4 close-out work.

   **Test reference:** ``tests/gates/sn/operators/test_boundary_conditions.py::TestSNBCSweepBehavior::test_power_iteration_renormalises_to_unit_production_rate`` (parametrised over ``tol`` ∈ {1e-7, 1e-12}) — tagged ``@pytest.mark.catches("ERR-052")``. It asserts the fix's documented output convention, unit production rate :math:`P(\phi) = 1` at ``rtol=1e-12`` on both the reflective and the vacuum leg; re-introducing the bug moves it to 0.844 (reflective) and 0.0740 (vacuum). The marker first sat on ``test_vacuum_keff_lower_than_reflective``, and was moved at B0.3 because that ordering assertion (reflective ``k`` above vacuum ``k``, a ~10× margin) stays green with the bug re-introduced once the fixture converges in 6 outers; the test's own docstring records the measurement.

   A companion diagnostic, ``diag_vacuum_bc_eigenvalue_divergence.py``, ran the three discriminating probes (reflective baseline, vacuum + SI, vacuum + Krylov) and confirmed SI/Krylov agreement after the fix; it was retired at ``f36572c8`` (``git show f36572c8^:derivations/diagnostics/diag_vacuum_bc_eigenvalue_divergence.py``). It also recorded a session-level gotcha that still applies to any standalone script: prepend the worktree root to ``sys.path`` (or run from outside the repository with ``PYTHONPATH`` set) to load the worktree's ``orpheus``; otherwise the venv's ``pip install -e .`` silently resolves to the main checkout and gives stale-fix false negatives.

   → Probe path: see ``.claude/agent-memory/numerics-investigator/vacuum_bc_eigenvalue_divergence.md`` for the full hypothesis cascade.

.. error-entry:: ERR-053
   :title: Hardcoded GMRES restart=min(50, full_size) clamp + discarded scipy info flag silently truncate the Krylov subspace and consume the unconverged iterate as the inverse


   **Status:** **CAUGHT 2026-05-28** during the D-H.1 (TimedFullField composite carrier) trunk migration close-out — surfaced by ``tests/gates/sn/sweep/core/test_sweep_vs_apply_consistency.py::test_solve_sn_si_vs_krylov_consistency_homogeneous_sphere`` failing in the post-Stage-4 envelope. The bug pre-dates D-H.1 entirely; verified to fail identically on commit ``9d02ade`` (the D-G consolidation, well before D-H.1b.1).

   **Failure mode:** **#3 (missing factor)** + **#7 (test-design failure / MMS simplification bias)** in superposition. The structural defect is a SUBSPACE-DIMENSION undershoot at the GMRES call site; the test-coverage defect is that no existing L1 anchor probed a homogeneous-reflective Krylov-eigenvalue case at ``n_unknowns > 50`` with a strict ``keff_tol``. The two together let the bug ship under "all gates green" while quietly producing keff errors up to **47.3%** on curvilinear meshes.

   **Date discovered:** 2026-05-28. The failure surfaced when the D-H.1c stage-4 envelope expanded to include the ``tests/gates/sn/spatial/`` suite (previously excluded for wall-clock per L16). The numerics-investigator promotion + restart-sweep diagnostic pinned the root cause.

   **Module:** ``orpheus.sn.solver`` (lines 716 and 1477 — the ``_solve_krylov`` method on ``SNSolver`` and the module-level ``_solve_curvilinear_krylov`` helper) and ``orpheus.numerics.iteration.KrylovAcceleration.solve`` (lines 735, 746 — both scipy.gmres call branches).

   **Mechanism.** Two defects in superposition, mutually concealing.

   **Defect 1 — Subspace truncation at the call site** (``orpheus/sn/solver.py:716``, ``:1477``):


   .. code-block:: python

      krylov = KrylovAcceleration(
          LC, scattering_op, ZeroOperator(),
          preconditioner=lambda q: q,
          tol=inner_tol, max_iter=max_inner,
          restart=min(50, N * ng * nx * ny),   # ← THE BUG
      )


   GMRES with ``restart=R`` truncates the Krylov subspace to dimension ``R``; any direction outside that subspace cannot be represented in the iterate, regardless of ``maxiter``. The clamp ``min(50, full_size)`` is dimensionless intent (presumably "don't waste memory on tiny problems") but the threshold ``50`` is small enough that EVERY non-trivial curvilinear problem trips it: a sphere with N=8 ordinates × 2 groups × 20 cells × 1 ny = 320 unknowns, plus 8 boundary trace ordinates × 2 groups = 16 face slots = **328 unknowns total**. Restart=50 vs full=328 ⇒ GMRES is structurally unable to reach the true ``(L − S − F)⁻¹ q`` from any non-trivial initial guess.

   **Defect 2 — Discarded convergence flag** (``orpheus/numerics/iteration.py:735`` and ``:746``, both scipy branches):


   .. code-block:: python

      solution, _info = spla.gmres(...)


   scipy.gmres returns ``(solution, info)`` where ``info > 0`` signals "did not converge within ``maxiter``" and the returned ``solution`` is the best-effort iterate. The underscore-prefix discards the flag. Without the warning, ``KrylovAcceleration.solve`` returns the unconverged iterate as if it were the inverse; the consumer (the eigenvalue outer loop) computes a ``keff`` from a flux that doesn't satisfy ``(L − S − F) ψ = q_ext`` even to its claimed tolerance.

   **Why "tighter inner_tol" did NOT rescue the test** (the misleading first hypothesis): scipy's ``rtol`` controls the EXIT criterion (relative residual < rtol), not the SUBSPACE dimension. With restart=50, no value of ``rtol`` can produce convergence — the subspace simply doesn't contain the solution direction. The investigator's repro (``/tmp/repro_krylov_sphere.py``) showed keff = 1.4019239124 identically for ``inner_tol ∈ {1e-8, 1e-10, 1e-12}`` — a clean tolerance-isn't-it falsification.

   **Error growth with refinement** (the load-bearing diagnostic): mesh-refinement table from the investigator's step-5 diagnostic (``derivations/diagnostics/diag_krylov_si_homogeneous_sphere_step5_mesh_scaling.py``, retired at ``f36572c8`` after its promotion to ``tests/gates/sn/solve/test_krylov_restart_signature.py``):


   .. code-block:: text

      n_cells   SI_keff         SI_err     KR_keff         KR_err
         5      1.8750000000   1.069e-11   1.8750000004   4.103e-10
         10     1.8750000000   1.097e-11   1.9152507886   4.025e-02
         16     1.8750000000   1.104e-11   1.5987097760   2.763e-01
         20     1.8750000000   1.106e-11   1.4019239124   4.731e-01


   The signature is unmistakable: SI is correct at machine precision across the refinement series; Krylov is correct only when ``n_unknowns ≤ 50`` (the n_cells=5 row), then diverges as the mesh refines and the natural subspace dimension grows past the hardcoded clamp. **Error growing with refinement** is the canonical structural-defect signature — a tolerance issue would produce uniform error or monotone-decreasing error with refinement, not divergence.

   **Restart sweep — direct scipy** (step-8a):


   .. code-block:: text

      restart=  50  info=200  true_||r||=1.273e+00         ← unconverged, info ignored upstream
      restart= 100  info=  0  true_||r||=1.421e-12
      restart= 200  info=  0  true_||r||=1.421e-12
      restart= 320  info=  0  true_||r||=1.251e-12


   ``info=200`` at restart=50 == "did not converge in 200 outer iterations of the restarted scheme"; the iterate's true residual is **O(1)**, not O(rtol). The discarded ``info`` flag (Defect 2) is what let this slip into the keff calculation.

   **End-to-end fix verification** (step-8b — manual outer loop, no production-rate rescale, no ``_psi_typed`` cache):


   .. code-block:: text

      restart  keff           err         last_res
         50    1.5498783237   3.251e-01    5.677e+00   ← production hardcode
        100    1.8750000000   6.395e-14    9.193e-13   ← bug dissolves
        200    1.8750000000   6.972e-14    9.988e-13


   Once the subspace is large enough to span the solution direction, GMRES converges to floating-point precision.

   **How it hid.** Three reasons:

   1. **L1 anchor uses tight ``inner_tol=1e-12`` AND a small mesh** (``tests/gates/sn/solve/test_krylov_curvilinear_precond_safety.py::test_identity_preconditioner_recovers_kinf``, n_cells=10). For n_cells=10, the natural subspace happens to fit within the 50-dimension clamp on the dominant eigenmode for this test's specific operator; the iteration coincidentally projects correctly. Mesh refinement past n_cells≈16 was not in the L1 matrix.

   2. **The failing test (``test_solve_sn_si_vs_krylov_consistency_homogeneous_sphere``) was a ``tests/gates/sn/spatial/`` member**, and the spatial suite was excluded from the leaf envelope during D-H.1b/c (per L16, wall-clock constraint — full-suite execution was hitting 70 minutes). The bug had been failing on every base commit since ``refactor/sn-operator-algebra@62994ad`` was cut, but no agent had run the spatial suite in any prior session.

   3. **Discarded ``info`` flag silently consumes the unconverged iterate**. Without Defect 2, scipy would have surfaced the failure as a ``LinAlgWarning`` at the consumer; with Defect 2, the failure is invisible to every consumer including the eigenvalue outer loop.

   The interaction of #1+#2+#3 is the test-design failure (Mode #7 — the existing L1 coverage's parameter range did not stress-test the bug-rich corner of the parameter space).

   **How caught.** Post-Stage-4 of D-H.1c (the trunk migration to TimedFullField composite carrier), the leaf-envelope retest expanded to include ``tests/gates/sn/spatial/`` for the first time. ``test_solve_sn_si_vs_krylov_consistency_homogeneous_sphere`` failed with ``SI keff = 1.875, Krylov keff = 1.4019`` — a 25% drift that was immediately suspicious (vs. the L1 anchor's rtol < 1e-8 result on the same operator). Pre-D-H.1 bisection on commit ``9d02ade`` confirmed the bug pre-dated the migration. Static analysis surfaced the ``restart=min(50, ...)`` clamp; numerics-investigator's step-8 restart-sweep diagnostic pinned the mechanism by direct scipy invocation, isolating the subspace truncation from the ``info`` discard.

   **Fix.** Two single-line changes preserving the public-API contract (``inner_tol``, ``max_inner``, ``keff_tol``, ``flux_tol`` semantics unchanged):

   1. ``orpheus/sn/solver.py:716`` (``SNSolver._solve_krylov``) and ``:1477`` (``_solve_curvilinear_krylov`` module helper):


   .. code-block:: python

      # Before:
      restart=min(50, N * ng * nx * ny),
      # After:
      restart=N * ng * nx * ny,


   Restart at the full problem size disables subspace truncation; GMRES converges from any well-defined initial guess.

   2. ``orpheus/numerics/iteration.py:735, 746`` (both scipy branches in ``KrylovAcceleration.solve``):


   .. code-block:: python

      # Before:
      solution, _info = spla.gmres(...)
      # After:
      solution, info = spla.gmres(...)
      if info != 0:
          warnings.warn(
              f"KrylovAcceleration.solve: scipy.sparse.linalg.gmres returned info={info} "
              f"(not converged within maxiter={self.max_iter}; restart={...}; rtol={self.tol}).  "
              f"Returning best-effort iterate; residual_history tail = ...  "
              f"Tighten ``restart`` to ``n`` (full size) if the Krylov subspace is being "
              f"truncated; see ERR-053.",
              RuntimeWarning, stacklevel=2,
          )


   Surfaces non-convergence so the consumer can choose to retry / raise / proceed. RuntimeWarning rather than raise preserves call-site compatibility for callers that legitimately tolerate non-convergence (e.g., diagnostic probes).

   **Verification.** Post-fix:


   .. code-block:: text

      inner_tol=1e-08: keff=1.8749999997     ← was 1.4019239124
      inner_tol=1e-10: keff=1.8750000000
      inner_tol=1e-12: keff=1.8750000000


   ``test_solve_sn_si_vs_krylov_consistency_homogeneous_sphere`` — 1 passed in 2.32s (was failing with ``abs(diff) = 4.73e-01 > 1e-6``).

   **Lesson.** **Subspace-dimension caps are SILENT failure modes for iterative linear solvers.** Unlike tolerance caps (which fail with a residual signal), subspace truncation produces a structurally-wrong answer with no observable signal at the call site. The compounding bug (``_info`` discard) created a silent failure of a silent failure. The defense is twofold: (a) NEVER discard the convergence flag of a scipy iterative solver — promote it to at least a warning; (b) NEVER hardcode a subspace size below the natural problem dimension without an explicit MAX_INNER-shape verification gate.

   **Secondary defense at the test level**: mesh-refinement convergence is the canonical structural signature for distinguishing tolerance defects from subspace-dimension defects. Tolerance defects produce uniform or monotone-decreasing error with refinement; subspace defects produce DIVERGING error with refinement (because the natural subspace grows past the cap). The new permanent regression test (``tests/gates/sn/solve/test_krylov_restart_signature.py``, promoted from ``diag_krylov_si_homogeneous_sphere_step5_mesh_scaling.py`` per the investigator's recommendation) pinned this signature at L1 until #200; the sweep preconditioner made its rows blind to the clamp (below).

   **Which tests catch it** (re-gated 2026-10-05, ``90d7c337``). The defect has two halves, and each has its own catchers:

   * **the discarded** ``info`` **flag**: ``tests/gates/numerics/test_iteration.py::test_info_warning_fires_on_genuine_nonconvergence`` and ``::test_the_gmres_nonconvergence_warning_is_ESCALATABLE``, which stub scipy's ``gmres`` to return ``info > 0`` with a non-zero residual tail and require the warning (the second requires it to be a :class:`~orpheus.numerics.convergence.ConvergenceWarning`, so ``-W error`` can make it fatal);
   * **the restart clamp, at the call sites**: ``tests/gates/sn/solve/test_krylov_curvilinear_precond_safety.py::test_g_d3_3_production_sites_size_restart_from_the_coupled_ravel`` (``[eigenvalue]`` and ``[fixed_source]``: a spy on ``KrylovAcceleration`` captures the ``restart`` each production driver passes and requires it to equal the coupled ravel's size) and ``::test_g_d3_3_site_gate_has_teeth`` (the spy's own control: it forces the bulk-only degree count through ``_within_group_krylov`` and requires the captured ``restart`` to land on it exactly, so the clamp, which makes the capture read 50, reddens it too);
   * **the restart clamp, by value**: ``tests/gates/sn/solve/test_krylov_restart_signature.py::test_one_full_restart_cycle_solves_a_diffusive_infinite_medium``. One group, scattering ratio :math:`c = 0.9999`, a reflective slab 100 cm thick in 100 cells, GL :math:`S_8`, a flat source, and one restart cycle (``max_inner = 1``): the honest solve needs 56 Arnoldi steps and reaches the closed form :math:`\phi = W q/\Sigma_a` (:math:`W` the quadrature's weight sum) to :math:`4.9\times10^{-13}` relative; the clamp stops the cycle at 50 steps with ``info = 1`` and an error of :math:`1.28\times10^{-3}`. The row also fails if the honest solve ever needs 50 steps or fewer, the condition under which a clamp at 50 would not bite.

   `[M]` 2026-10-05 (``scratch/reference_architecture/p3/gates200b/README.md``, item 2; textual mutants of the live source, each refused when its target text is absent): re-dropping the clamp reddens the three ``test_g_d3_3_*`` rows and the value row; discarding ``info`` reddens the two warning rows; both together redden all six.

   **Rows that no longer catch it, and why.** Issue #200 (``ca7d9c21``, 2026-10-04) made the sweep the left preconditioner of every within-group GMRES solve, and the preconditioned solve needs 15 to 25 Arnoldi steps on these fixtures at every mesh, so a restart of 50 is never reached. With the clamp re-dropped the following rows stay green, and their ``catches("ERR-053")`` markers were removed on 2026-10-05 with the reason in each docstring (`[M]` qa 2026-10-04, ``scratch/reference_architecture/p3/qa200/m1_restart50_full.log``; again in the README above):

   * the six rows of ``tests/gates/sn/solve/test_krylov_restart_signature.py::test_krylov_kinf_independent_of_mesh_refinement``, the mesh-refinement signature promoted from the step-5 diagnostic; they keep the :math:`k_\infty` recovery claim;
   * ``tests/gates/sn/sweep/core/test_sweep_vs_apply_consistency.py::test_solve_sn_si_vs_krylov_consistency_homogeneous_sphere``, the row that first surfaced the defect; it keeps its ERR-026 marker;
   * ``tests/gates/numerics/test_iteration.py::test_singular_consistent_exact_breakdown_solves_clean`` and ``::test_exact_breakdown_guard_suppresses_the_info_warning``, which guard the opposite direction (a warning on a solve that converged by exact breakdown) and stay green under both halves of the defect.

   ``tests/gates/sn/solve/test_krylov_curvilinear_precond_safety.py::test_krylov_restart_covers_augmented_composite`` (``[5, 10, 20]``) asserts the premise of the restart sizing from the spaces and constructs no Krylov driver; it carries no ERR-053 marker. Under the default cycle budget the clamped, sweep-preconditioned solve still converges (25 to 978 steps on diffusive slabs, ``info = 0``, the flux moved by at most :math:`6.5\times10^{-9}`, inside ``inner_tol = 1e-8``): with the sweep the clamp costs iterations and changes no value, which is why the value row spends exactly one restart cycle.

   The marking until 2026-10-05, kept as history: the consistency row above (pinned by inheritance), the mesh-refinement catcher of ``test_krylov_restart_signature.py``, and the restart-sweep direct-scipy diagnostic each carried ``@pytest.mark.catches("ERR-053")``, and they caught the defect while the within-group GMRES ran with the identity preconditioner.

   → Probe path: the bisection cascade ``diag_krylov_si_homogeneous_sphere_step{1..8}_*.py`` is no longer in the tree. ``step1``, ``step2``, ``step5`` and ``step6`` were retired at ``f36572c8`` (recover with ``git show f36572c8^:derivations/diagnostics/<file>``); ``step3``, ``step4``, ``step7`` and ``step8`` were deleted at ``d8843ba9`` (recover with ``git show d8843ba9^:derivations/diagnostics/<file>``; the #347 audit of 2026-08-09 read them as never tracked, which ``git log --all`` refutes). Step 5 survives as ``tests/gates/sn/solve/test_krylov_restart_signature.py``; the other rungs' findings live in this entry and in the investigator's memo.

.. error-entry:: ERR-054
   :title: ordinate_scan Blelloch closed-form cumprod_a · (psi_0 + cumsum(b/cumprod_a)) produces NaN when any chain entry of a is exactly 0 (cylindrical pole-cell algebraic resonance)


   **Date:** 2026-05-29
   **Module:** ``sn`` (``orpheus/sn/spatial/scan.py``)
   **GitHub issue:** `#209 <https://github.com/deOliveira-R/ORPHEUS/issues/209>`_
   **Failure mode:** #4 (wrong recursion — closed-form numerically catastrophic in a documented but unenforced regime)

   **Symptom.** ``solve_sn(inner_solver="source_iteration")`` on a 1-D cylindrical reflective mesh at the EXACT configuration ``(thickness=2.0 cm, n_cells=20, LevelSymmetric S8, mixture A 2G)`` returns ``keff = NaN`` and times out at 475 s under default ``max_outer=500 × max_inner=500`` caps. The same problem solved via ``inner_solver="krylov"`` converges to ``keff = 1.875`` (the analytical ``k_inf = νΣ_f / Σ_a``) in 0.03 s. Neither ``n_cells = 19`` nor ``n_cells = 21`` triggers the failure; only the sharp algebraic resonance at the exact ``(thick=2, n=20, μ_x=-1/√20, Σ_t=1)`` point.

   **Root cause.** ``orpheus/sn/spatial/scan.py:138`` evaluates the per-ordinate first-order linear recurrence ``ψ[i+1] = a[i]·ψ[i] + b[i]`` via the Blelloch closed form


   .. code-block:: text

      cumprod_a = np.cumprod(a, axis=0)
      return cumprod_a * (psi_0 + np.cumsum(b / cumprod_a, axis=0))


   This is correct in real arithmetic but numerically catastrophic in IEEE-754 when any chain entry ``a[i] = 0`` exactly. The cumprod then collapses to zero from cell ``i`` onward; the divide ``b / cumprod_a`` produces ``±Inf`` or NaN; ``np.cumsum`` propagates the NaN forward; and the final ``cumprod_a · (...) = 0 · NaN = NaN``, not zero as the math would suggest. The mathematically equivalent explicit recurrence is FINITE at the same chain: at ``a[i] = 0``, the per-cell update degenerates to ``ψ[i+1] = b[i]``, which is a physically meaningful "fully attenuated" exit flux.

   The cache (``orpheus/sn/spatial/sweep_cache.py:444-449``) produces ``a`` via


   .. code-block:: text

      a = 2|μ| · A_total / (2|μ| · A_down + dA_w · c_out + Σ_t · V) − 1


   At the **cylindrical pole cell** the inner radial face has zero area, so ``A_down = 0``. The formula reduces to ``a = 2|μ|·A_total / (dA_w·c_out + Σ_t·V) − 1``, and ``a = 0`` ⇔ ``2|μ|·A_total = dA_w·c_out + Σ_t·V``. At ``μ_x = -1/√20`` (smallest \|μ\| in LS-S8), ``dr = 0.1``, ``Σ_t = 1.0`` (mixture A group 1), the identity holds **bit-exactly** at ``2π/5 = 1.2566370614359172``. ``cache.a_attenuation[ord=72, g=1, chain_pos=19] == 0.0`` is the smoking-gun cache entry.

   **How it hid.**

   1. **Existing scan-form tests cover the wrong regime.** ``tests/gates/sn/sweep/core/test_ordinate_scan.py::TestNumericalStability::test_ordinate_scan_small_attenuation`` uses ``a ∈ [0.05, 0.2]`` (positive, bounded away from 0). ``TestAffineStructure::test_ordinate_scan_zero_attenuation`` uses ``a ≡ 1`` (the opposite limit). No existing test covers ``a ∋ 0`` — the exact pole-cell pathology.

   2. **The docstring acknowledged the regime but did not enforce it.** ``scan.py`` lines 126–135 explicitly noted "requires ``cumprod_a`` to stay finite and bounded away from zero ... For ``a → 0`` ... outside DD's normal operating envelope, consult the test catalog". The caveat lived in prose; no positive contract test pinned it. Anti-pattern #10 in ``vv-principles`` ("docstring caveat without enforcement").

   3. **Production SI cylindrical tests miss the resonance.** Integration suites use ``n_cells ∈ {40, 80, 160}`` (dr ∈ {0.05, 0.025, 0.0125}); none lands on ``dr = 0.1`` with ``μ_x = -1/√20, Σ_t = 1``. The L1 standoff suite (cited in the bug report as "slowed by the bug") uses ``thickness=2.0, n_cells=40`` and does NOT actually hit this resonance.

   4. **1-G eigenvalue degeneracy + homogeneous-reflective shape invariance.** Even when the bug is active, ``k = νΣ_f / Σ_a`` is independent of the angular flux shape; a converged SI returns ``k_inf`` regardless of internal redistribution errors. NaN is the ONE failure that cannot be smuggled past the eigenvalue identity — it propagates.

   5. **Krylov bypassed the buggy code path entirely.** ``transport_operator_matvec_unified`` and the per-geometry matvec helpers in the then-extant ``orpheus/sn/operator.py`` did NOT import ``ordinate_scan``; only ``_sweep_1d_unified`` (the SI sweep path) did. ⛔ **That asymmetry no longer exists and MUST NOT be re-asserted** (#347 audit, 2026-08-09): Phase G / ``[[lessons-L21]]`` made the matvec and the sweep two applications of ONE operator, so both now reach the scan through ``loss_representation`` (``[M]`` ``'ordinate_scan' in orpheus.sn.loss_representation.__dict__`` is ``True``). The diagnostic that pinned the old invariant (``diag_si_cyl_20cell_nan_step5_root_cause.py::test_krylov_avoids_ordinate_scan_path``) was retired with it. The bug-class defence is now backend-level, not path-level — ``orpheus/sn/sweep/scan.py``'s division-free pair-monoid fallback protects *every* consumer.

   **Which test catches it.** Permanent regression catcher: ``tests/gates/sn/sweep/curvilinear/test_si_cyl_20cell_nan_regression.py``. Pre-fix this test FAILS on:

   * ``test_si_returns_finite_keff`` (SI returns NaN — the bug class signature).
   * ``test_ordinate_scan_at_a_zero_returns_finite_via_loop`` (the scan-form contract test, structurally independent of any solver).

   Post-fix (when the Blelloch closed form is replaced with a numerically-stable pair-monoid scan), both pass; ``test_si_agrees_with_kinf_at_resonance`` (currently ``@pytest.mark.slow``) becomes the L1 correctness pin.

   Diagnostic scripts:

   * ``derivations/diagnostics/diag_si_cyl_20cell_nan_step1_characterize.py`` — **RETIRED at** ``f36572c8``. Its tests pinned the sharp-resonance fingerprint (``n_cells = 20`` only; Krylov worked on the same problem) by asserting ``isnan(keff)``, the bug itself; the division-free scan no longer produces the NaN, and its level-symmetric :math:`S_8` cylinder fixture is now refused as non-carrying, so all of them were red. Recover with ``git show f36572c8^:derivations/diagnostics/diag_si_cyl_20cell_nan_step1_characterize.py``. Successors are the two tests named in the step-5 bullet below.
   * ``derivations/diagnostics/diag_si_cyl_20cell_nan_step5_root_cause.py`` — **RETIRED 2026-08-09 (#347).** It pinned the cache-level ``a = 0`` identity, the ``ordinate_scan`` NaN, the explicit-loop finiteness, and the Krylov-bypass invariant. Three of the four are now false or unreachable: the division-free backend inverted the NaN assertion (its own docstring named that as the retirement trigger), Phase G dissolved the Krylov-bypass invariant (see point 5 above), and its ``μ_x = 1/√20`` resonance node belongs to the retired pre-#337 seed. Successors, both live: ``tests/gates/sn/sweep/core/test_ordinate_scan_reset.py`` (scan-form contract + reachability tripwire) and ``tests/gates/sn/sweep/curvilinear/test_si_cyl_20cell_nan_regression.py``.

   The fix landed on 2026-06-08 (``5c373517``, the division-free
   ``ordinate_scan``), but the ``@pytest.mark.catches("ERR-054")`` marker
   did NOT go on the two regression tests above — the
   ``test_si_cyl_20cell_nan_regression`` module carries only
   ``regression`` + ``foundation``.  It went on the new
   ``test_ordinate_scan_reset`` suite, deduplicated against this module
   the same day (``da8f8c9f``).  Today's sole ERR-054 catcher is
   ``tests/gates/sn/sweep/core/test_ordinate_scan_reset.py::TestOrdinateScanReset::test_ordinate_scan_multiple_and_consecutive_resets``
   (``@pytest.mark.l0``).

   **Fix family.** Replace the Blelloch closed form with a numerically-stable Blelloch variant. Three viable options:

   1. **Pair-monoid prefix scan.** Compose ``(α, β) ⊕ (α', β') = (α·α', α'·β + β')`` via an explicit associative prefix scan. The existing ``tests/gates/sn/sweep/core/test_ordinate_scan.py::TestPairMonoidTheorems::test_pair_monoid_associativity`` already verifies the algebra. No division anywhere; vectorises across ``(K, ng)`` identically. **Preferred — cleanest path.**

   2. **Fallback to explicit loop** at chain cells where ``|a| < ε``. Hybrid; loses the all-numpy uniformity.

   3. **Brent blocked scan** with bounded condition number per block. Over-engineered for 1-D SN.

   Coordination: the fix lives in ``orpheus/sn/spatial/scan.py:80-138``; it is orthogonal to the D-H.2-C5 ``angular_flux.py`` retirement. It can land independently or alongside.

   **Lesson.**

   1. **Closed-form algorithms with regime caveats need positive contract tests at the regime boundary.** A docstring claiming "stable when ``a`` is bounded away from 0" is NOT a contract; only an executable test that constructs a chain with ``a = 0`` and asserts finiteness is. ERR-054 demonstrates that documented-but-untested regime limits are silent-failure waiting to happen.

   2. **``vv-principles`` Anti-pattern #10 ("convergence rate is correct" ≠ "result is correct") generalises to algorithmic stability:** a closed-form's correctness in real arithmetic is not the same as its correctness in IEEE-754. Real-arithmetic equivalence is not numerical equivalence. The pair-monoid SCAN proof on paper does not save the IEEE-754 cumprod_a from collapsing to zero.

   3. **Sharp algebraic resonances (single-point failures) are an under-tested bug class.** Mesh-refinement convergence tests (n=10, 40, 80, 160) implicitly assume the bug is a smooth function of mesh; but a clean algebraic identity like ``2|μ|·A_total = dA_w·c_out + Σ_t·V`` is single-point and can be missed by any refinement sweep that doesn't probe the exact point. The defense is dimensional-analysis-derived corner probes: for every closed-form ``f / g − 1`` numerator-denominator structure, write a test that constructs the exact (g, f) coincidence and asserts the resulting value is finite. Catalogue this for follow-up: there is no ``numerical-bug-signatures`` Signature 8 for "closed-form-divides-by-zero-at-algebraic-resonance"; the catalog gap is itself a finding.

   4. **Krylov-versus-SI structural divergence is a load-bearing cross-check.** When two solver paths share the same operator construction but differ in execution algorithm, agreement is information; disagreement at the SAME problem is a diagnostic localiser. Issue #209 was localised in <2 hours because Krylov-vs-SI disagreement was already in the user's empirical table.

   **Test reference:** ``tests/gates/sn/sweep/core/test_ordinate_scan_reset.py::TestOrdinateScanReset::test_ordinate_scan_multiple_and_consecutive_resets`` (``@pytest.mark.l0`` + ``@pytest.mark.catches("ERR-054")``, the sole catcher), beside the solver-level regression gate ``tests/gates/sn/sweep/curvilinear/test_si_cyl_20cell_nan_regression.py``, which carries no ``catches`` marker (see "Which test catches it" above).

   → Probe path: the cascade ``diag_si_cyl_20cell_nan_step{1,5}_*.py`` is retired (step 1 at ``f36572c8``, step 5 at ``977615f7``); recover a file with ``git show <hash>^:derivations/diagnostics/<file>``. The cascade is two-step (no need for step 2/3/4 isolation because the failing path was named directly by the FP-warning traceback at step 1); the methodology is a degenerate case of the standard 8-step cascade where step 1's traceback short-circuits the isolation.

.. error-entry:: ERR-055
   :title: Curvilinear sweep regression tests fed sig_t / Q in the obsolete (nx, ng, ny) layout after the production contract flipped to PR-INDEX-5 (ng, nx, ny) / (N, ng, nx, ny) — IndexError at CollisionCache.from_geometry


   **Date:** 2026-06-01
   **Module:** ``sn`` / ``tests`` (the ``test_spherical`` and ``test_cylindrical`` modules, then directly under ``tests/gates/sn/`` and redistributed by the 2026-06-01 taxonomy reorg — today's addresses are in the test reference below; crash surfaces at ``orpheus/sn/spatial/sweep_cache.py:431``)
   **Failure mode:** #6 (convention drift — definition site vs usage site disagree), residing in the TEST fixtures, NOT in production code.

   **Symptom.** Six SN curvilinear sweep-regression tests crash with ``IndexError: index 9 is out of bounds for axis 1 with size 1`` at ``sweep_cache.py:431`` (``sig_t[:, geom.chain_idx].transpose(1, 0, 2)``). Affected: ``test_spherical.py::TestSphericalSweepRegression::{test_uniform_source_converges_to_Q_over_sigt, test_single_sweep_all_finite}``, ``::TestMultiGroupMultiRegionSpherical::test_fixed_source_flux_bounded``, ``test_cylindrical.py::TestCylindricalSweepRegression::test_single_sweep_all_finite``, ``::TestMultiGroupMultiRegion::{test_redistribution_telescoping_conservation, test_single_cell_uniform_source_equilibrium}``.

   **Root cause.** Each test calls the internal ``_sweep_1d_unified(Q, sig_t, sn_mesh, boundary_flux)`` directly with bare ndarrays in the **obsolete** ``(nx, ng, ny)`` layout — e.g. ``sig_t = np.full((10, 1, 1), 0.5)``, ``Q = np.ones((10, 1, 1))`` for a 10-cell ng=1 mesh. The production contract (``sweep.py:167-168``, ``sweep.py:164``) is ``sig_t (ng, nx, ny)`` and source ``(N, ng, nx, ny)``. With ng=1 these are NOT interchangeable: ``_ensure_coll_cache`` slices ``sig_t[:, :, 0]`` → ``(10, 1)``, and ``from_geometry`` reads axis 0 as ``ng=10``, axis 1 as ``nx=1``; ``geom.chain_idx`` then indexes the 10-cell chain into a size-1 axis → ``IndexError``. The bug was introduced when commit ``6cfdfd4`` (Issue #196 PR-INDEX-2) flipped ``CollisionCache`` to the ``(ng, nx)`` layout and the principled ``(N, ng, nx, ny)`` source / ``(ng, nx, ny)`` sig_t contract landed; the production producers (``solver.py``, ``operator.py``, ``material_xs_field.py:372`` ``xs.sig_t.T.reshape(ng, nx, ny)``) were migrated but these six direct-call tests were not. ``_sweep_1d_unified`` is **production** (the sole 1-D sweep body, reached by ``transport_sweep`` from ``solver.py:970`` and ``operator.py:1946``); it is NOT a dying path — so the principled fix is a test migration, not a helper retirement.

   **How it hid.**

   1. **The crash is deterministic but only on the DIRECT-call tests.** Every production sweep flows through ``transport_sweep`` → ``PerOrdinateSource.from_isotropic(..., sn_mesh)``, which builds the source in the principled ``(N, ng, nx, ny)`` layout by construction. Only ad-hoc tests that bypass the producer and hand-build bare arrays could carry the obsolete layout — these six did. The green matvec twin (``test_unified_matvec_cylinder.py``) constructs ``sigma_t = np.full((ng, n_cells, 1), 2.0)`` (correct layout) and never crashed, masking the test-side drift.

   2. **The degenerate ng=1 layout aliasing.** ``(nx=10, ng=1, ny=1)`` and ``(ng=1, nx=10, ny=1)`` have the same total element count and look superficially similar; only the trailing-slice + chain-index step exposes the axis swap. An ng≥2 test would have failed louder/earlier (axis-1 size 2 vs nx mismatch), but these six are all ng=1.

   3. **Pattern 7 violation in the test layer.** The tests re-applied the array-layout convention at the consumer (hand-built bare arrays) instead of routing through the producer. A future layout flip re-opens the drift silently because nothing pins the test inputs to the production convention.

   **Which test catches it.** The fix migrates all six tests onto the production producer: ``sig_t`` shaped ``(ng, nx, ny)`` and source built via ``PerOrdinateSource.from_isotropic(Q_iso(ng,nx,ny), sn_mesh)``, swept through ``transport_sweep``. Output indexing updated ``phi[:, 0, 0] → phi[0, :, 0]`` and angular ``ang[n, :, 0, 0] → ang[n, 0, :, 0]`` to match ``(ng, nx, ny)`` / ``(N, ng, nx, ny)``. The six migrated tests ARE the permanent regression gates (they now exercise the same convention production obeys; a future re-flip fails them).

   **Lesson.**

   1. **``coding-elegance`` Pattern 7 applies to test fixtures, not just production.** When a test bypasses the production producer to hand-build inputs, it re-applies a layout/normalisation convention at the consumer — an independent opportunity for drift. Route tests through the SAME producer the solver uses (``PerOrdinateSource.from_isotropic``, ``transport_sweep``) so layout drift cannot silently re-open. A test that calls an internal ``_helper`` directly with bare arrays is a Pattern-7 landmine.

   2. **A layout/convention migration is incomplete until the direct-call tests are migrated too.** PR-INDEX-2/PR-INDEX-5 migrated the production producers but left six direct ``_sweep_1d_unified`` callers on the old layout. Per ``feedback_retirement_means_test_migration``, flipping a convention means rewiring its tests to the new convention — and the test inputs must match the producer the new code expects.

   3. **ng=1 degeneracy hides axis-swap convention drift.** ``(nx, ng, ny)`` with ng=1 aliases against ``(ng, nx, ny)`` in element count and shape-rank; the swap only declares itself at an index/slice that distinguishes the two axes. ≥2 groups would have surfaced it sooner — another instance of cross-cutting hygiene rule H1 (1-group degeneracy) operating at the data-layout level.

   **Test reference:** all six migrated tests are alive.  The 2026-06-01 split deleted the two host modules (``390b9e4d``) and redistributed their contents across three curvilinear modules (``0241df70``); three of the four host classes kept their names, and the cylinder multi-group class was divided — its azimuthal-redistribution half became ``TestAzimuthalRedistribution``, its eigenvalue half ``TestCylinderMultiGroupMultiRegion``.  Today's addresses:

   - ``tests/gates/sn/sweep/curvilinear/test_sph_sweep_regression.py::TestSphericalSweepRegression::{test_uniform_source_converges_to_Q_over_sigt, test_single_sweep_all_finite}`` (``@pytest.mark.l0``)
   - ``tests/gates/sn/eigenvalue/test_keff_curvilinear.py::TestMultiGroupMultiRegionSpherical::test_fixed_source_flux_bounded`` (``@pytest.mark.l2``)
   - ``tests/gates/sn/sweep/curvilinear/test_cyl_sweep_regression.py::TestCylindricalSweepRegression::test_single_sweep_all_finite`` (``@pytest.mark.l0``)
   - ``tests/gates/sn/sweep/curvilinear/test_cyl_sweep_regression.py::TestAzimuthalRedistribution::{test_redistribution_telescoping_conservation, test_single_cell_uniform_source_equilibrium}`` (``@pytest.mark.l2``; the class was ``TestMultiGroupMultiRegion`` in the pre-split ``test_cylindrical`` module)

   None of the six carries ``@pytest.mark.catches`` — the bug was in the test fixtures, not a production code path; the migrated tests gate the production convention by routing through the producer.  The explicit catcher added afterwards is ``tests/gates/sn/sweep/core/test_sweep_ng2_layout_guard.py`` (module-level ``pytestmark = [pytest.mark.foundation, pytest.mark.catches("ERR-055")]``), which runs the same sweep at **ng=2** so the ``(nx, ng, ny)`` / ``(ng, nx, ny)`` aliasing that hid this bug at ng=1 cannot recur silently.

.. error-entry:: ERR-056
   :title: Octant-group Gauss-Seidel schedule reflected a boundary face after only the FIRST octant group outflowing it, absorbing the not-yet-swept octants' SEED value instead of their outflow → wrong fixed point on diagonal/spherical cubatures


   **Date:** 2026-06-05
   **Module:** ``sn`` (``orpheus/sn/sweep_schedule.py::SweepSchedule.gauss_seidel``; surfaces via ``orpheus/sn/solver.py::_GaussSeidelResolvent`` on the 2-D fixed-source SI path)
   **Failure mode:** a scheduling / data-dependency bug (premature read of stale ephemeral data) — adjacent to mode #4 (wrong recursion / index drift), but at the octant-SCHEDULE level rather than the cell recurrence.

   **Symptom.** With the Phase 3 boundary Gauss-Seidel default (``inner_schedule="gauss_seidel"``), two 2-D fixed-source tests using a ``Quadrature.lebedev(order=17)`` cubature converged to the WRONG flux: ``test_2d_octant_sweep_closed_form_anchor`` (all-reflective uniform → should be flat ``5.882``) gave a non-flat ``~3.4`` (max \|diff\| 13.6); ``test_2d_heterogeneous_si_krylov_equivalence`` (fuel\|moderator, vacuum-x) gave a FLAT ``2.748`` where Krylov gave the correct spatially-varying ``2.43/2.40/...`` (max rel-diff 1.23). The G-S iteration CONVERGED (the iterate stabilised) — to a wrong fixed point.

   **Root cause.** ``SweepSchedule.gauss_seidel`` originally assigned each in-plane octant group its OWN outgoing reflective faces (``reflect_faces = _outgoing_faces(label) ∩ reflective``), reflecting each face right after its octant group swept. On an AXIS-ALIGNED quadrature (``product`` — single-face octants) each reflective face is outflowed by exactly one octant group, so this is correct. But on a DIAGONAL / spherical cubature (``lebedev``, ``level_symmetric`` — each octant outflows TWO faces) a face is SHARED by ≥2 octant groups (e.g. ``xmax`` ← every +x octant: ``(+1,0)``, ``(+1,+1)``, ``(+1,−1)``). Reflecting ``xmax`` after only the FIRST +x group absorbed the wavefront's ``xmax`` edge while the OTHER +x octants were still unswept — and because the ``WavefrontFlux`` is rebuilt + ι_*-seeded each ``.solve``, those unswept octants' ``xmax``-outflow slots still held the INFLOW SEED, not real outflow. The reflect (``R · seed``) produced garbage inflow, and the iteration converged to a fixed point of the WRONG operator. The seed contamination does NOT self-correct at convergence (unlike a stale-but-real lag) because the ephemeral wavefront never contains the unswept octants' outflow until they are swept.

   **How it hid.**

   1. **Axis-aligned quadratures are immune.** The first-built diagnostics + the production verify all used ``product(n_mu=2, n_phi=4)`` (4 single-face in-plane octants — each face has exactly ONE outflowing group), where "reflect after the octant" == "reflect after the LAST octant outflowing the face". G-S gave the correct fixed point (rel-Linf 4.86e-8 vs Jacobi). The bug is INVISIBLE on axis-aligned quads — it requires a cubature where a face is shared by multiple octant groups.

   2. **The discriminating signal was a closed-form anchor on a DIAGONAL cubature.** The all-reflective flat-flux anchor (``5.882``) is not invariant under the corrupted reflect, so it caught it (``3.4 ≠ 5.882``); a non-flat het case showed the opposite symptom (collapsed TO flat).

   3. **The default flip exposed it.** The bug only reaches production when ``inner_schedule="gauss_seidel"`` is the 2-D default; the two lebedev tests had been green under the (pre-3c) Jacobi path. Wiring the selector + flipping the default surfaced both immediately — a worked instance of "a convention/default flip is the moment latent path-divergence declares itself".

   **The fix.** Assign each reflective face to the LAST in-plane octant group (in sweep order) that outflows it (``last_group_for_face``), so the inter-group reflect fires only when the face's outflow is COMPLETE (every octant streaming out through it has been swept this pass). Octants reading the face that are swept BEFORE its reflect keep the lagged seed (the cyclic back-edge → partial one-pass G-S — always valid). Axis-aligned quads are unchanged (last == only). Restores the correct fixed point on lebedev (flat ``5.882``; het ≡ Krylov).

   **Which test catches it.** ``tests/gates/sn/sweep/core/test_sweep_schedule.py::test_gs_diagonal_quadrature_shared_face_assigned_to_last_group_only`` (NEW, ``@pytest.mark.catches("ERR-056")``) — a lebedev cubature schedule must assign each reflective face to EXACTLY ONE group, the LAST that outflows it (a direct structural pin). End-to-end: ``test_2d_octant_sweep_closed_form_anchor`` (lebedev all-reflective ≡ flat closed form) + ``test_2d_heterogeneous_si_krylov_equivalence`` (lebedev het SI ≡ Krylov) both gate the converged fixed point.

   **Lesson.**

   1. **A face shared by multiple work-units must be reduced only after the LAST contributing unit completes.** The boundary reflect is a REDUCTION over all octants outflowing a face; firing it after a partial contribution reads incomplete data. Whenever a schedule fans work over units that share an output slot, the slot's downstream consumer must be gated on the LAST writer, not the first. Generalises to any wavefront / fan-in scheduling (KBA, multigroup Gauss-Seidel over shared down-scatter targets, CP surface-current pairing).

   2. **Ephemeral buffers make "stale" mean "garbage", not "last iterate".** A lagged (Jacobi) coupling reads the PREVIOUS iterate's real value, which is self-consistent at convergence. But a coupling that reads a REBUILT-each-solve buffer before the producer has run reads the SEED (an unrelated quantity) — and that error does NOT vanish at convergence. Distinguish "lagged but real" from "premature on ephemeral storage"; only the former is a valid splitting.

   3. **A splitting/scheduling change MUST be gated on a structure that breaks the schedule's symmetry — here a DIAGONAL cubature.** Axis-aligned quadratures cannot see shared-face bugs (every face has one outflowing octant). The verification regime for any octant-schedule feature must include a cubature where octants outflow multiple faces (``lebedev`` / ``level_symmetric``), exactly as multi-group + heterogeneous is mandatory for scattering bugs. See ``[[vv-principles]]`` Mode 9 (synthetic-acceleration / splitting changes verified to the SAME fixed point on a stressing config).

   **Test reference:** ``tests/gates/sn/sweep/core/test_sweep_schedule.py::test_gs_diagonal_quadrature_shared_face_assigned_to_last_group_only`` (``@pytest.mark.catches("ERR-056")``); end-to-end gates ``tests/gates/sn/sweep/cartesian_2d/test_2d_octant_sweep_equivalence.py::test_2d_octant_sweep_closed_form_anchor`` + ``tests/gates/sn/solve/test_fixed_source_2d_equivalence.py::test_2d_heterogeneous_si_krylov_equivalence``. Fixed in ``orpheus/sn/sweep_schedule.py`` (commit ``a39905a``).

.. error-entry:: ERR-057
   :title: ordinate_scan conditioning guard tested the cumprod_a[-1] == 0 PROXY (exact reset) instead of the true non-finite condition, so a denormal-but-nonzero cumprod leaked a NaN through the Blelloch closed form


   **Date:** 2026-06-10
   **Module:** ``sn`` (``orpheus/sn/spatial/scan.py::ordinate_scan``; consumed by the 1-D sweep ``_sweep_1d_unified`` and — imminently — the S5 scan-march, one call per transverse line)
   **Failure mode:** guard-predicate-incompleteness — a conditioning dispatch tested a PROXY for ONE cause of a failure instead of the failure CONDITION itself. Mechanically distinct from modes #1–#6: the code is not wrong on its own terms, the GUARD under-covers its own dispatch predicate.

   **Symptom.** For a long, optically-thick chain with no exact reset (``a = 0.1``, ``b = 1.0``, ``nx = 312``, ``|a| < 1`` throughout), ``ordinate_scan`` returns NaN, while the mathematically-equivalent explicit serial fold stays finite (converging to the fixed point ``b/(1−a) = 1.111…``). Demonstrated by the test-architect S5 probe: ``cumprod_a[-1] = 1e-312`` (a denormal, ``!= 0.0``), ``b / cumprod_a[-1] = inf``, ``cumprod_a · inf = NaN``; the NaN then propagates wherever the scan output is consumed.

   **Root cause.** ``ordinate_scan`` dispatches between the Blelloch closed form ``cumprod_a · (psi_0 + cumsum(b / cumprod_a))`` (fast, division-based) and the division-free pair-monoid backend (``_pair_monoid_scan``, exact + finite by construction). The guard was ``if np.any(cumprod_a[-1] == 0.0)``, which tests for an EXACT reset (``a[i] = 0``, the cylindrical pole cell, ERR-054). But the closed form is ALSO invalid in a second regime the guard never covered: a long contractive chain decays ``cumprod_a`` into the IEEE-754 denormal band ``(5e-324, 2.23e-308)`` WITHOUT hitting exact zero, so ``b / cumprod_a`` overflows to ``inf`` and ``cumprod_a · inf = NaN``. The ``== 0.0`` predicate is a PROXY for "the division will fail"; it under-covers, missing the denormal band where the division overflows but the divisor is not exactly zero.

   **How it hid.**

   1. **The exact-reset cause (ERR-054) was the only regime ever probed.** The reset suite drives ``a[i] = 0`` exactly (the pole-cell resonance), which the ``== 0.0`` guard DOES catch → pair-monoid → finite. The denormal band (``cumprod`` small-but-nonzero) was never constructed in a test, so the gap was invisible.
   2. **The fast-path bit-identity test uses short chains.** ``test_fast_path_bit_identical`` runs ``nx ≤ 40`` — far above the ``cumprod[-1]`` denormal threshold (``~0.1^308``), so the closed form stays well-conditioned and the gap never triggers.
   3. **Production SN configs rarely reach ``nx ~ 312`` of near-constant attenuation.** Well-resolved DD keeps ``|a| < 1`` but typically not for ~300 cells of uniform thick attenuation on a single ordinate line — so the bug is reachable-in-principle but not yet observed in a production solve. The imminent S5 scan-march MULTIPLIES the exposure (one ``ordinate_scan`` call per transverse line × octant × group × iteration), which is why it was fixed BEFORE the carve built on top of it (Cardinal Rule 1, "fix bugs immediately").

   **The fix.** Dispatch on the TRUE failure condition: compute the closed form (under an ``np.errstate`` that suppresses the expected intermediate inf/NaN), and fall to the pair-monoid iff ``not np.all(np.isfinite(closed_form))``. This catches the exact reset AND the denormal underflow AND any cumsum overflow with one honest predicate, is bit-identical on every finite (i.e. all currently-passing) input, and costs one extra O(N) reduction over an array the closed form already materialised. ``orpheus/sn/spatial/scan.py``.

   **Which test catches it.** ``tests/gates/sn/sweep/core/test_ordinate_scan_reset.py::TestOrdinateScanDenormalUnderflow::test_denormal_cumprod_underflow_stays_finite`` (``@pytest.mark.catches("ERR-057")``) — drives the chain into the denormal band (with a ``pytest.fail`` precondition asserting ``cumprod[-1] ∈ (0, tiny)`` so the regime cannot pass vacuously, ``-O``-safe per Mode 8) and pins ``ordinate_scan`` finite + equal to the explicit serial loop. The bit-identity half stays pinned by ``::TestOrdinateScanReset::test_fast_path_bit_identical``.

   **Lesson.** A conditioning guard must test the failure CONDITION, not a PROXY for one of its causes. ``cumprod == 0`` is a proxy for "the division ``b/cumprod`` will produce a non-finite result"; the proxy under-covered the denormal band where the divisor is nonzero but the quotient still overflows. When a fast path is gated by a fallback condition, gate on the fast path's actual output validity (``np.all(np.isfinite(result))``), not on a hand-enumerated subset of the inputs that would invalidate it — the enumeration is an open set and will miss a case. Generalises to every backend-dispatch-by-conditioning (MOC optical-depth ``exp`` underflow, CP escape-probability small-τ series cutoff, any cumprod/cumsum closed form vs its stable rearrangement).

   **Test reference:** ``tests/gates/sn/sweep/core/test_ordinate_scan_reset.py::TestOrdinateScanDenormalUnderflow::test_denormal_cumprod_underflow_stays_finite`` (``@pytest.mark.catches("ERR-057")``); bit-identity guard ``::TestOrdinateScanReset::test_fast_path_bit_identical``. Fixed in ``orpheus/sn/spatial/scan.py`` (issue #222, S5.0).

.. error-entry:: ERR-058
   :title: Curvilinear within-group closure SEEDS were self-referential / proxy-sourced: exact on flat ψ (every gate green), O(1)-wrong on every non-flat field — solution error floored mesh-independently


   **Date:** 2026-06-12
   **Module:** ``sn`` (``orpheus/sn/operator.py`` ``_compute_LpC`` / ``_compute_decomposition`` / ``_compute_LpC_transpose``; ``orpheus/sn/loss_representation.py`` curvilinear per-ordinate sweep; ``orpheus/sn/spatial/psi_half_angle_seed.py``)
   **Failure mode:** closure-seed inconsistency — two independent closure SEEDS in the curvilinear within-group operator were constructed so that they are EXACT on spatially/angularly flat fields and O(1)-wrong on every other field. Both pre-date the #195 investigation; both hid behind the flat-field exactness (vv-principles Mode 7 at the level of operator internals).

   **Symptom.** The curvilinear isotropic L1 MMS L2 error PLATEAUS mesh-independently (sphere ~0.0413, cylinder ~0.0494, nx 20→640, orders → 0) on ``main``, with SI ≡ Krylov bit-identical (post-unification: one discrete system, no independent inner to disagree). The pre-asymptotic-transient framing of issue #195 was empirically refuted: no refinement helps.

   **Two manifestations (one class).**

   **(a) Spatial pole-face seed (the +μ chain's r=0 inflow).** The matvec and sweep read the innermost CELL-CENTRE flux ψ(Δr/2) as the pole-FACE (r=0) value — a half-cell offset, O(h)-wrong on non-flat radial profiles, exact on flat ψ. The DD face chain propagates the seed error as an undamped odd–even alternation and the area-weighted streaming amplifies it by ~A/V. **Fix:** the Carlson coupled-pole seed — at r=0 the outward characteristic CONTINUES the inward one, ψ(0, +μ) = ψ(0, −μ), so the −1 sweep runs FIRST and its pole-face outflow at the mirror ordinate (``quad.reflection_index("x")``) seeds the +1 sweep. Data, not self-reference; lower-triangular; flat-flux exact; the #192-deferred "inward-determines-outward" pole condition. Adjoint: the +1 seed cotangent routes into the −1 reversal's initial outflow cotangent at the mirrored ordinates.

   **(b) Angular half-angle thread seed (the M-M recurrence's φ̄₁/₂).** ``CarlsonInwardSweep`` solved the Hébert §3.9.4 starting-direction ODE with the PROXY source Q̄ = Σ_t·φ₀/Σw — equal to the true within-group source ONLY at flat-flux equilibrium (Σ_t φ₀ = Q̄). On any non-equilibrium field the seed solves the wrong ODE: measured φ̄ = 0.5777 where the isotropic input value is 0.5000; per-ordinate redistribution residual up to ±55 at the pole, ±13 in the bulk (vs continuous ±0.31). **This was the dominant defect.** **Fix:** ``AngularEdgeExtrapolation`` — the half-angle seed is, definitionally, the INPUT FIELD's value at the level's angular edge μ_start (sphere −1; cylinder −√(1−ξ²), single-sourced from the α/τ construction site in ``reduced_operator.py`` and threaded via ``CarlsonSweepContext.mu_start``, a REQUIRED field — ⚠ **that threading is HISTORY**: ``CarlsonSweepContext`` was retired, and on 2026-08-26 the un-weld gave μ_start one owner, ``AngularRedistribution.mu_start_per_level``, after which the ``StreamingTerms`` → ``StreamingCoefficientCache`` links were measured dead (zero readers at the terminal) and retired.  The ERR-058 property is unchanged and now rests on a single non-optional owner rather than on a no-default convention). Two-point linear extrapolation in μ through the level's two most-inward distinct-μ ordinates: exact on angle-flat fields, exact on linear-in-μ fields (and the M-M recurrence with unclamped τ then threads the whole half-angle grid exactly), O(Δμ²) generally, linear in the input, no σ_t/source/BC dependence. The seed strategy now OWNS its adjoint (``seed_adjoint``) so ``angular_adjoint`` delegates instead of hardcoding a twin.

   **How it hid (both manifestations).**

   1. **Flat-field exactness.** Cell-centre = face value on flat ψ; Σ_tφ₀ = true source at flat-flux equilibrium. Every per-ordinate flat-flux identity gate, every streaming-equilibrium L0 gate, and every reflective-equilibrium configuration sits EXACTLY in the blind regime — Mode 7 operating on operator internals rather than on an MMS ansatz.
   2. **α-dome telescoping made scalar checks blind to (b).** Σ_n w_n of the M-M redistribution telescopes to zero REGARDLESS of the half-angle values, so any weight-summed (scalar/balance) residual cannot see a wrong half-angle thread — anti-pattern #8 instantiated inside a diagnostic: the #195 probe-3 scalar residual went O(h²) after fixing (a) alone while the per-ordinate residual was still O(10), which mis-supported a "near-singular operator" hypothesis until the per-ordinate check (σ_min ≈ 0.9 — never near-singular).
   3. **Historical compensation.** The Phase-D-era apply path measured O(h²) under Krylov (issue #195's premise) — its closure internals compensated differently; the Depth-B/Wave-T matvec rebuild (window ``c4fa030..90e7d4e``) changed the redistribution assembly and surfaced the latent seed inconsistency. SI (the sweep) had ALWAYS plateaued (#195's own data) — the wrong fixed point was the SWEEP's all along (#98's original 35%-at-r=0 finding is this same class).

   **Post-fix evidence (2026-06-12).** Sphere isotropic MMS: errors [1.49e-2, 3.73e-3, 9.28e-4, 2.31e-4, 5.74e-5] at nx ∈ {20..320}, orders 2.00–2.01; cylinder [2.16e-3 … 3.37e-5], orders 2.00; SI ≡ Krylov bit-identical; magnitude band ``1e-8 < err < 1e-3`` satisfied (sphere nx ≥ 80, cylinder nx ≥ 40). Per-ordinate volume-weighted operator residual on ψ_ref decays (sphere order ~1.5 — the pole-adjacent bounded band under the r²dr volume weight; cylinder order 2.0, pointwise O(h²) everywhere). Anisotropic cases dropped ~50× and are now limited by the fixed-quadrature angular floor of the half-angle thread interpolation — a test-design retune tracked at #229, NOT a residual instance of this class.

   **Which tests catch it.** ``tests/gates/sn/verification/mms/test_curvilinear_operator_admits_mms.py::test_operator_admits_isotropic_mms_per_ordinate`` (``@pytest.mark.catches("ERR-058")`` — the fast per-ordinate volume-weighted admission gate, the structurally decisive check); ``tests/gates/sn/verification/mms/test_mms_curvilinear.py::test_sn_{spherical,cylindrical}_mms_converges_second_order`` (``catches("ERR-058")`` — the end-to-end L1 ladders whose xfail markers came off with this fix); the flat-flux and streaming-equilibrium gates pin the flat-field exactness both fixes preserve; ``tests/gates/sn/operators/test_g_adjoint_reciprocity.py`` pins the strategy-owned seed adjoints.

   **Lesson.** A discrete CLOSURE SEED is part of the operator and must be verified per-ordinate on a NON-FLAT field: (i) any seed that is a self-referential read of the unknown family it seeds (cell-centre-as-face) or a proxy-sourced auxiliary solve (Σ_tφ₀ for the true source) should be treated as wrong-until-proven on non-equilibrium data; (ii) scalar/balance residuals are structurally blind to redistribution-thread defects (the telescoping is BY CONSTRUCTION) — residual audits of angular closures MUST be per-ordinate; (iii) "every gate is green" is evidence about the gates' regime, not about the operator: enumerate which fields each closure seed is exact on, and place at least one gate outside that set.

   **Test reference:** ``tests/gates/sn/verification/mms/test_curvilinear_operator_admits_mms.py`` (``catches("ERR-058")``), ``tests/gates/sn/verification/mms/test_mms_curvilinear.py`` (both ladders, ``catches("ERR-058")``). Fixed in ``orpheus/sn/operator.py``, ``orpheus/sn/loss_representation.py``, ``orpheus/sn/spatial/psi_half_angle_seed.py`` (+ ``mu_start`` threading through ``orpheus/geometry/reduced_operator.py`` → ``StreamingTerms`` → ``StreamingCoefficientCache`` / closure binding). Issues #195/#168/#99/#98; follow-up #229.

.. error-entry:: ERR-059
   :title: Curvilinear central-cell (r→0) scalar flux is first-order O(h): inherent to plain diamond difference, invisible to the volume-weighted L2 / k_eff gates (documented limitation, WONTFIX-for-DD)


   **Date:** 2026-06-13 (W2 of the curvilinear-aniso program, Issue #233)
   **Module:** ``sn`` (the curvilinear diamond-difference cell update — ``orpheus/sn/spatial/diamond.py`` / ``cell_balance.py`` central-cell branch; the ``dd-curvilinear-scalar`` cell-update closure).
   **Failure mode:** #5 Index/closure error at a coordinate singularity — the diamond closure ``ψ̄ = ½(ψ_in + ψ_out)`` is inconsistent at the zero-area inner face A(0) = 0, giving first-order spatial accuracy at the single central cell. NOT a wrong-answer-accepted bug (ERR-026 was that, now CLOSED) — this is an INHERENT property of the standard scheme.

   **The defect.** At the r → 0 central cell the inner radial face has zero area (A(0) = 0). The diamond spatial closure then gives ``ψ_out = 2ψ̄``, which **over-predicts the pole outer face by exactly +50 %** (mesh-independent rel. error 0.5000) relative to the true face value ``A(h)`` vs the volume-average ``2⟨A⟩_vol = 2·¾A(h) = 1.5·A(h)``. Deeper: the conservative *balance itself* is inconsistent at the pole — fed the EXACT cell average and EXACT inflow it solves for an outer face −46 % wrong, and the residual-per-volume plateaus mesh-independently, because ``A_in = 0`` degenerates the streaming surface integral while ``V ~ h³``. Result: the central-cell scalar flux converges at O(h^0.95) (pointwise / L∞), not O(h²), while the interior converges clean O(h²).

   **Decomposition (W2 numerics-investigator, diag_16..31).** The apparent error is ~75 % a comparison artifact + ~25 % genuine inherent residual:

   1. **~75 % MMS comparison artifact.** The production spherical MMS evaluates the source at the cell MIDPOINT and compares ``phi_solver`` against ``phi_exact(midpoint)``. But the spherical DD discrete unknown IS the cell-VOLUME average ``(4π/V)∫r²φ dr`` (Hébert 2009 Eq. 3.430 — the unknown is *defined* as the shell average, not a point value). Under r²dr weighting the volume-average and the midpoint differ by O(h) at the pole (volume-centroid at ¾h, not ½h). Using the shell-averaged source AND the shell-volume-average reference drops the pole error ~4× (0.0212 → 0.00497).
   2. **~25 % genuine but LITERATURE-ACCEPTED INHERENT first order.** Even the fully-consistent FV-MMS (shell-avg source + shell-avg ref) leaves the pole at clean O(h^1.00) — the diamond-at-zero-inner-area inconsistency above. Hébert §3.9.4 and Stacey §9.9 BOTH use this plain-diamond + Carlson-starting-direction + symmetry scheme at the central cell with NO special O(h²) closure and NEITHER flags reduced order there (literature-researcher: Tier-2 search found no paper on a special O(h²) central-cell closure).
   3. **NOT cleanly fixable by a local closure.** The volume-weighted linear reconstruction ``ψ̄ = β·ψ_out + (1−β)·ψ_in`` with β = ¾ at the pole (the value O(h³)-consistent vs ⟨A⟩_vol at exact faces) was validated end-to-end (faithful production-sweep monkeypatch + β=½-identity guard to 3e-16): β = ¾ does NOT restore O(h²) — pole stays O(h), magnitude slightly worse, full-mesh β degrades the interior. A genuine fix needs a non-local higher-order central-cell scheme: linear-discontinuous (#6), cell-updates (#158), or nodal (Wu-Xie-Fischer 1999 NSE 133).

   **Why it hid (and why it needed a new probe to surface).** It is INVISIBLE to the production volume-weighted L2 norm AND to k_eff:

   - The production ``test_sn_spherical_mms_converges_second_order`` uses the volume-weighted L2 ``√Σ V·diff²``. The pole O(h) at ONE cell of V ~ h³ contributes √V ~ h^1.5 → ~h^2.5 to L2 — subdominant to the interior O(h²). Both midpoint AND volume-average L2 references converge clean O(h^2.00); only L∞ (pole) is O(h).
   - k_eff is shape-blind: reflective sphere = k_inf = 1.875 EXACT mesh-independent; vacuum sphere converges monotone to ~1.78590 at O(h^1.48), increments 2e-5 at nx=160 (far below engineering tolerance).
   - This is the SECOND time a curvilinear defect hid behind a norm choice: ERR-058 hid behind flat-field exactness; ERR-059 hides behind the L2 volume weight + the midpoint comparison. The decisive surfacing probe was a per-cell pointwise/L∞ rate decomposition (``E_test = E_artifact(midpoint−volavg) + E_true(solver−volavg)``).

   **Cylinder shares the same defect, MASKED.** Cyl pole vs MIDPOINT is O(h²) (1.94/1.97/1.98) but vs the VOLUME-AVERAGE is O(h) (0.99/0.99/1.00) — the SAME diamond inconsistency, accidentally hidden by the midpoint comparison (the cyl r dr linear weight puts the volume-centroid where diamond's ½A(h) ≈ midpoint A(h/2)). So the cylinder pole is NOT "clean O(h²)" — it is the same O(h) volume-average defect.

   **Which test catches it.** ``tests/gates/sn/verification/mms/test_curvilinear_pole_cell_characterization.py`` (W2, commit ``255eba4``) — a CHARACTERIZATION gate (``@pytest.mark.l1``, ``@pytest.mark.catches("ERR-059")``). It pins the limitation WITHOUT calcifying it: the pole L∞ order is **lower-bounded only** (> 0.8, "at least first order, does not regress"), the pole is the L∞-dominant cell (fraction > 0.99), and the interior is clean O(h²) (> 1.8) — NO upper bound on the pole order, so a future LD/nodal fix that lifts the pole to O(h²) keeps the gate green (vv anti-patterns #5/#17). The GUARANTEE half (carrying ``verifies("dd-curvilinear-scalar", ...)``) asserts the global volume-weighted L2 is O(h²) under BOTH a midpoint AND a Hébert-3.430 shell-volume-average reference (built from ``scipy.integrate.quad`` — a trusted-library integrator structurally independent of the solver); agreement on the order across two structurally-different references proves the L2 order is REAL, not a midpoint artifact.

   **Status: DOCUMENTED INHERENT LIMITATION 2026-06-13 (WONTFIX-for-DD).** Issue #233 stays **OPEN** to track the future higher-order central-cell scheme (LD #6 / cell-updates #158 / nodal). NOT a code bug in the diamond-difference scheme; it is the accepted, literature-unflagged behaviour of plain diamond at a coordinate singularity. Distinct from #168 (outer face, CLOSED), ERR-058 / #195 (the closure seed, CLOSED), and the angular floors (#229). Full theory treatment: ``docs/theory/methods/sn/index.rst`` §``sn-pole-cell-spatial-closure``.

   **Lesson.** A convergence-rate gate on a volume-weighted L2 norm is structurally blind to an error concentrated at a measure-zero-in-the-limit cell (the pole, V ~ h³). When verifying a curvilinear / coordinate-singularity scheme, ADD a pointwise / L∞ per-cell probe alongside the integral-norm gate — and choose the MMS reference quantity to MATCH the scheme's discrete unknown (the cell-VOLUME average per Hébert 3.430, NOT a midpoint point-value), or the comparison itself injects a spurious O(h) at the singular cell. The shell-volume-average reference is the structurally-independent ground that separates the comparison artifact from the genuine residual.


   ## τ-clamp mis-citation finding (W1, 2026-06-13) — a correctness-of-design finding, not a bug-class instance

   **Date:** 2026-06-13 (W1 of the curvilinear-aniso program; companion to ERR-059).
   **Module:** ``sn`` / ``geometry`` (``orpheus/sn/mesh/reduced_operator.py`` ``spherical_streaming``; ``orpheus/geometry/reduced_operator.py`` until the 2026-08-28 un-weld).
   **Class:** correctness-of-DESIGN finding (a mis-cited, over-conservative patch that was 100 % spurious on physical fields) — NOT a new wrong-answer instance, so it carries no ``catches("ERR-NNN")`` of its own. It is the W1 leg of the ERR-026-family clean-up.

   **Finding.** The spherical Morel--Montry weighted-diamond weight ``τ_n = (μ_n − μ_{n-1/2})/(μ_{n+1/2} − μ_{n-1/2})`` had been wrapped in a ``[½, 1]`` clamp, cited to Lewis & Miller §4.5. Triple-confirmed mis-citation:

   1. **Literature.** Bailey-Morel-Chang (2010) NSE 165 **Eq. 43** give exactly this UNCLAMPED ``τ_raw`` as the unique weight exact for a flux linear in μ, admissible range τ ∈ [0, 1]; Hébert §3.9.4 uses pure diamond (τ = ½), no clamp; Lewis & Miller §4.5 does NOT prescribe the ``[½, 1]`` clamp — the citation was wrong.
   2. **Positivity never needed.** On every realistic converged solve (smooth MMS, homogeneous k_eff = 1, thick absorber) there are ZERO negative half-angle fluxes, clamped or unclamped; every clamp activation is spurious (160/320/80/240 activations across stress configs, 0 protective). On GL quadrature ``τ_raw ∈ [0.39, 0.61]`` (never 0), always interior to [0,1].
   3. **Stability without it.** Unclamped sphere SI converges with strictly positive, finite scalar flux on every stress config (thick absorber, near-vacuum, c = 0.999, S64).

   **Fix (W1, commit ``b2d8a6d``).** Drop the clamp for the SPHERE only (use raw ``τ_raw``); CYLINDER keeps it (product/LS quadratures put the most-inward azimuthal ordinate exactly on η = −sinθ → ``τ_raw = 0`` exactly, a structural ÷0 block needing a 2-D (η,φ) closure, #229). The removal is STATIC (config-time), so the operator stays linear and the SI ≡ Krylov twin identity holds — a *dynamic* (ψ-dependent) negative-flux fixup would make the operator nonlinear and break the twin.

   **Mixed accuracy signature (the gotcha worth recording).** Unclamping cleans the coarse rate (sphere S16 coarse orders 1.978 → 1.995) but RAISES the S16 fine floor (7.3e-4 → 1.2e-3): the lower clamped floor was a *fortuitous cancellation* (the clamp's constant bias partly offset the #229 angular-thread interpolation floor), not a genuine accuracy gain. Iso solves are unchanged in real arithmetic but NOT bit-identical at IEEE-754 (the τ-bearing reduction returns ψ exactly only ~81 % of the time, ≤1 ULP else; converged drift \|Δk\| = 2.3e-13 on homogeneous-reflective sphere — an FP-tail anchored to k_inf = 1.875).

   **Which gate.** ``tests/gates/sn/sweep/curvilinear/test_w1_clamp_silent_on_flat.py`` (closure-unit τ-independence on flat fields; converged iso anchored to k_inf; unclamped positivity) + the W1 ``@slow`` aniso discriminators in ``tests/gates/sn/verification/mms/test_curvilinear_aniso_convergence.py``.

   **Lesson.** A positivity clamp on a discretisation weight is a tax, not a safeguard, UNTIL you have measured that the negativity it guards against actually arises on physical (converged, smooth) fields — and traced the clamp to a primary source. A clamp justified only by "it keeps the closure positive" against fields the physics never produces should be treated as wrong-until-the-negativity-is-demonstrated. (Companion to ERR-058's "every gate green is evidence about the gates' regime, not the operator" — here: every clamp activation is evidence about pathological roughness, not physical solves.)

.. error-entry:: ERR-060
   :title: d-generic UBLD symbolic inflow assembler dropped the |μ_axis| streaming factor: passed the d=1 reduction oracle, FAILED exact-on-bilinear (Oracle ii)


   **Date:** 2026-06-16 (D5b-S1 Branch 1, the d-generic UBLD algebra-of-record; #240/#38/#37).
   **Module:** ``sn`` derivations (``orpheus/derivations/discrete/sn/ld_ubld.py`` — ``assemble_inflow_axis``).
   **Class:** caught-at-derivation (Mode-3 missing factor) — the bug never reached production; the symbolic oracle caught it.

   **Failure mode:** #3 missing factor. The first draft of ``assemble_inflow_axis`` dropped the ``|μ_axis|`` streaming factor on the inflow RHS of the d-generic UBLD cell system. The d=1 reduction oracles build the d=1 inflow RHS INLINE (not through ``assemble_inflow_axis``), so they were structurally blind to the dropped factor.

   **Impact.** None in production (caught in the Branch-1 symbolic reference before any numpy code consumed the assembler). Had it shipped, the d≥2 UBLD cell inflow would have been under-weighted by ``1/|μ_axis|`` per axis.

   **How it hid.** All three d=1 oracles passed (d=1 RHS built inline). The d=2 exact-on-bilinear gate (Oracle ii) is the FIRST consumer of the multi-axis inflow assembler — it manufactured a known bilinear ``a+bx+cy+dxy``, derived ``Q = Ω·∇ψ + Σ_t ψ`` via SymPy, solved the 4 cell moments, compared to the exact bilinear; the dropped ``|μ_axis|`` made the solved moments differ (the xy coupling is active, ``d≠0``).

   **Fix.** ``return mu_axis * sp.Matrix(...)``. Mutation-verified ``-O``-safe: re-dropping the factor makes ``test_d2_exact_on_bilinear`` FAIL (returncode 1, via ``pytest.fail``) while the d=1 oracles stay GREEN.

   **Which test catches it.** ``tests/gates/transport/spatial/test_ld_ubld_symbolic.py::TestOracleIIBilinearExactness::test_d2_exact_on_bilinear`` (Branch 1) + ``tests/gates/transport/spatial/test_ld_ubld_primitive.py::TestPrimitiveMatchesSymbolic::test_d2_exact_on_bilinear`` (Branch 2 numpy), both ``@pytest.mark.foundation @pytest.mark.catches("ERR-060")``, Mode-8-safe (``pytest.fail``). NOTE (history, 2026-06-16): the d=2 cell-assembly pin ``tests/gates/transport/spatial/test_ld_ubld_primitive.py::TestPrimitiveMatchesSymbolic::test_d2_assembled_matrices_match_symbolic`` — which this entry used to place in ``test_linear_discontinuous.py``, where it never lived — carried ``catches("ERR-060")`` in draft but is BLIND to it: it checks ``assemble_ubld``'s A/M/G/F_out, which carry no inflow factor, and PASSES under the \|μ_axis\| drop. qa's review of the landing commit ``495af604`` dropped the misattributed marker before commit (qa L-031), and the pin's own docstring now records why it carries none. Only the exact-on-bilinear gates are genuine catchers.

   **Lesson.** A reduction oracle that builds its own reduced-case RHS inline is blind to the general assembler's higher-d terms — ship the exact-on-bilinear (d≥2) gate WITH the d=1 reduction oracle, never the d=1 reduction alone. The d=1-blind / d≥2-caught split is the H2 signature lifted to dimension. → numerical-bug-signatures Signature 4 family at the symbolic-derivation layer.

.. error-entry:: ERR-061
   :title: LD slope moment stored in the per-ordinate SWEEP frame, not the GLOBAL-x frame: the angular reduction φ̂ = Σ_n w_n ψ̂_n cancels forward against backward ordinates → the diffusion-limit slope source Σ_s·φ̂ is ~6× under-driven → LD loses the thick-cell diffusion limit


   **Date:** 2026-06-17 (D5b-S3, the Increment-C moment-iterate fold; #240/#38/#37).
   **Module:** ``sn`` (``orpheus/sn/sweep_graph.py`` ``_CellSolve`` / ``_CellResidual``; ``orpheus/sn/loss_representation.py`` the d=1 matvec ``_apply_walk``).
   **Class:** wrong-answer — the operator was internally self-consistent (matvec≡sweep round-trip 1e-16, SI≡Krylov on the SAME operator) but converged to a DIFFUSION-INCONSISTENT fixed point.

   **Failure mode:** #1 sign flip + #6 convention drift. The per-cell LD kernel produces/consumes the ``2^d`` moment vector in the per-ordinate SWEEP frame (each axis oriented so the downstream face is at local ``+1``). For an ordinate sweeping in the NEGATIVE global direction on axis ``a`` (``octant_signs[a] == -1``) the sweep coordinate is the REVERSE of the global coordinate, so the slope (``P₁``) moment on that axis is sign-FLIPPED relative to the global-x slope. The iterate ``φ̂`` + its isotropic scattering source ``Σ_s·φ̂`` live in the GLOBAL frame: ``φ̂ = Σ_n w_n ψ̂_n`` sums slopes across ordinates of BOTH sweep directions. The producer (``_CellSolve.cell`` emit) stored the raw sweep-frame slope and the consumer (``integrate_angular`` / ``S.apply``) summed it as if global-frame — so the backward ordinates' opposite-signed slopes partially CANCELLED the forward ones.

   **Impact.** On a thick scattering slab (σ_t=40, c=0.99, σ_t·h=10/cell, vacuum) at nx=4, LD gave 1.4717 vs DD 2.4069 (rel 38.9%) and vs the analytic diffusion solution 2.31 (rel 36%). The converged scalar slope ``φ̂`` was ~6× too small to satisfy the LM-1989 discrete diffusion continuity (Eq 4.9b, ``φ̄_j + φ̂_j = φ̄_{j+1} − φ̂_{j+1}``); the per-ordinate ``ψ̂_n`` at a cell with a positive global-x gradient had ``+0.048`` (forward) but ``−0.028`` (backward) — opposite signs, the smoking gun. The error did NOT grow with refinement (it shrank as cells thinned and the slope source mattered less) — the classic flat-source-LD signature persisting THROUGH the slope-source thread.

   **How it hid (the instructive part).** Every component was individually CORRECT: the per-cell LD 2×2 matched LM-1989 Eq (4.3) exactly; the dense UBLD solve matched the analytic 2×2; the scattering produced ``Σ_s·φ̂/W`` at full strength on the slope row (ratio 1.0); the matvec round-trip vanished to 1e-16; SI≡Krylov on the SAME operator (D5b-S3 GATE 3, the genuine Mode-9). The bug was the FRAME-CONSISTENCY between two correct components — a wrong-fixed-point that the matvec-self-consistency gate is structurally BLIND to (it proves SI and Krylov solve the SAME operator; it CANNOT prove that operator is diffusion-consistent — vv-principles §5, "O(h²) to the wrong limit is still O(h²)"). The decisive evidence was a STRUCTURALLY-INDEPENDENT from-scratch LD-SN solver (a direct LM-1989 2×2 + source iteration, NO ORPHEUS kernel) that reproduced ORPHEUS's WRONG value bit-for-bit when it summed sweep-frame slopes, and RECOVERED the diffusion limit (nx=4 rel 2.3%) when it stored global-frame slopes — pinning the root cause to the slope-moment frame independent of ORPHEUS's code.

   **Fix.** A single-sourced ``2^d`` moment-frame involution ``octant_moment_frame_signs(octant_signs, per_axis)`` = ``∏_a (octant_sign_a)^{o_a}`` (average moment sign-invariant; per-axis slope flips once if that axis sweeps backward; the d=2 cross moment ``x̂y`` flips when an ODD number of its axes reverse). Applied via the ``_reframe`` helper at both cell ops: the source/probe is mapped global→sweep on INPUT and the emitted moment/residual sweep→global on OUTPUT (the map is its own inverse). The OUTGOING FACE (``psi_out``) stays sweep-frame — it propagates along the wavefront and never crosses into the global-frame iterate. DD/Step (``per_axis == 1`` → ``None``) are byte-identical (the negative control: GATE 4 = 513 pass / 1 skip / 4 xfail, zero drift). The flat scalar source (matvec zero / flat external — only the sign-invariant average moment) is frame-invariant and skipped by the ``arr.shape[-1] != frame_signs.shape[0]`` guard, so it is never broadcast into a spurious moment axis. Post-fix: nx=4 LD vs DD rel 38.9% → 4.1%; nx=16 7.9% → 0.2%; nx=64 0.9% → 0.0%. The 2-D analog converges 8.4% → 1.7% → 0.4% across n=4/8/16.

   **Which test catches it.** ``tests/gates/sn/verification/mms/test_mms_ld_slab.py::test_ld_thick_diffusive_limit`` (1G) + ``::test_ld_thick_diffusive_limit_2g`` (2G-het, Mode-6 group-coupled slope source) — both ``@pytest.mark.l1 @pytest.mark.catches("ERR-061")``, both Mode-8-safe (``np.testing.assert_array_less``, fires under ``-O``). The slope-frame fingerprint was established by the probe ``diag_240_d5b_s3_probe_11_root_cause.py`` (forward and backward ordinate slopes must share sign in the global frame) and the structurally-independent confirmation by ``diag_240_d5b_s3_probe_08_independent_ld.py`` (from-scratch LD recovers diffusion only with the global-frame correction); neither probe was preserved in git, so the two thick-cell tests are the standing catchers.

   **Lesson.** A per-ordinate spatial-moment quantity (an LD slope, an Pℓ anisotropic moment) that is produced in a direction-dependent SWEEP frame MUST be lifted to the global frame BEFORE the angular reduction that sums it across ordinates — the producer and the consumer must agree on the frame, or forward and backward ordinates cancel a quantity that should reinforce. The matvec-self-consistency gate (SI≡Krylov, round-trip≈0) is necessary but NEVER sufficient for a moment-iterate fold: it proves the operator is internally consistent, not that its fixed point is the physically correct one — gate the converged VALUE against a structurally-independent reference (here: the continuous diffusion solution + an independent from-scratch LD kernel), never the round-trip. → numerical-bug-signatures: a NEW frame-convention class (sweep-frame vs global-frame for direction-dependent moments) adjacent to Signature 3 (scattering transpose) and Signature 4 (quadrature normalization) — the common thread is a per-ordinate convention that is invisible until a quantity is summed across ordinates of opposite sweep direction (the angular reduction is the discriminator, exactly as H2/H3 predict: flat flux nulls the slope, and conservation/round-trip are telescoping-degenerate to the frame error).

.. error-entry:: ERR-062
   :title: LD matvec pure-z arm (L+C)ψ̄ = σ·ψ̄ lacked the moment-axis broadcast guard its sweep twin ψ̄ = Q/σ_t already had → inner_solver="krylov" on a 2-D LD mesh with a pure-z-bearing quadrature broadcast-crashed


   **Date:** 2026-06-17 (D5b-S3, closing the two review findings before commit; #240/#38/#37).
   **Module:** ``sn`` (``orpheus/sn/loss_representation.py`` — the ``loss_action`` matvec ``pure_z`` arm vs the ``octant_jacobi`` sweep ``pure_z`` arm).
   **Class:** crash (Mode-2 / Mode-3) — ``ValueError: operands could not be broadcast together with shapes (ng,nx,ny) (1,ng,nx,ny,2^d)``; not a wrong-answer, a hard failure on a live config.

   **Failure mode:** #2 variable/path swap (the L21 twin-path asymmetry) + #3 missing factor (the moment-broadcast reshape, present in one twin, absent in the other). The pure-z degenerate ordinates (μ_x = μ_y = 0, the ±z poles) have no in-plane streaming, so the cell is collision-only: the SOLVE balance is ``ψ̄ = Q/σ_t`` and its matvec twin is ``(L+C)ψ̄ = σ_t·ψ̄``. At a multi-moment closure (LD, #240 D5b-S3) the source ``Q`` / probe ``ψ̄`` carry a trailing ``2^d`` spatial-moment axis that ``σ_t`` ``(ng, *spatial)`` lacks, so ``σ_t`` must gain a length-1 trailing axis to broadcast. The SWEEP arm HAD the guard (``if q.ndim > sig.ndim + 1: sig = sig[..., None]``); the MATVEC arm wrote the bare ``sigma * probe[oct_idx]`` — so a moment-valued probe broadcast-FAILED.

   **Impact.** ``solve_sn_fixed_source(scheme=LinearDiscontinuous(), inner_solver="krylov")`` on ANY 2-D Cartesian LD mesh whose quadrature carries pure-z ordinates raised ``ValueError`` at the FIRST Krylov matvec. The production 2-D Cartesian MMS uses ``Quadrature.lebedev(order=17)`` (N=110) which has exactly 2 pure-z ordinates; ``level_symmetric`` has NONE, which is why the bug hid through the whole D5b-S3 development (every committed 2-D LD test used ``level_symmetric``). The SI path was unaffected (its sweep arm had the guard); only the Krylov/matvec path crashed.

   **How it hid (the instructive part).** It is the canonical L21 twin-path asymmetry: the sweep ``Q/σ_t`` and the matvec ``σ_t·ψ̄`` are two applications of the SAME collision-only operator, but they were written as separate ``pure_z`` closures, so the moment-broadcast convention was added to one and forgotten on the other when the ``2^d`` axis landed (D5b-S3 OWED-2 / the unified matvec). The matvec needed a COMMITTED gate, not a round-trip — the round-trip and the FFW≡MFW gates ran on ``level_symmetric`` and never exercised the pure-z arm at all. (Recurring a THIRD time per the L14/L18/L21 note: "the matvec needs a committed gate.")

   **Fix.** Single-source the moment-broadcast through ``_moment_broadcast_sigma(sig, moment_valued)`` (= ``sig[..., None] if moment_valued.ndim > sig.ndim + 1 else sig``), called by BOTH the sweep arm (``Q / _moment_broadcast_sigma(sig_t, q)``) and the matvec arm (``_moment_broadcast_sigma(sigma, probe_oct) * probe_oct``). The two twins now CANNOT diverge on the moment-axis reshape (Pattern 2 / L21 — sweep ≡ matvec are two applications of the same collision-only operator). DD/Step (no moment axis) → ``sig`` unchanged, byte-identical (the negative control: GATE 4 = 513 pass / 1 skip / 4 xfail, zero drift).

   **Which test catches it.** ``tests/gates/sn/verification/mms/test_mms_ld_2d.py::test_ld_2d_krylov_equals_si_pure_z_quadrature`` (``@pytest.mark.foundation @pytest.mark.catches("ERR-062")``, Mode-8-safe — ``np.testing.assert_allclose`` / ``pytest.fail``). Mode-9 degeneracy-break config: a pure-z-bearing **Lebedev order 5** quadrature (N=14, genuine ``mu_y`` + the 2 ±z poles), **heterogeneous** 2-material map (A/B), **2-group asymmetric** XS with **non-zero self-scatter**, **NON-SQUARE** 5×4, vacuum edges. Mutation-verified: re-introducing the bare ``sigma * probe[oct_idx]`` makes the gate FAIL with the exact ``ValueError`` (shapes ``(2,5,4)`` vs ``(1,2,5,4,4)``); with the fix Krylov ≡ SI to ~1e-11 (the same ``(L+C−S_full)`` fixed point).

   **Lesson.** When a per-cell quantity gains a new axis (here the ``2^d`` spatial-moment axis), every TWIN that touches it — the sweep solve AND its matvec apply — must learn the new broadcast convention at the SAME single-source site, or the twin that was edited diverges from the twin that was forgotten. The L21 rule "sweep and matvec are two applications of the same operator" is not just a correctness aesthetic: a collision-only ``Q/σ_t`` ↔ ``σ_t·ψ̄`` pair that does not share its σ-reshape helper is a crash waiting for the first quadrature that exercises the degenerate arm. And the matvec ALWAYS needs a committed gate on the bug's exact habitat (a pure-z-bearing quadrature here), never a round-trip on a degenerate config — the round-trip is structurally blind to an arm it never runs. → coding-elegance Pattern 2 (single source) + the recurring L14/L18/L21 "the matvec needs a committed gate."

.. error-entry:: ERR-063
   :title: "zeroing χ on non-fissile materials is inert" assumed the SN/compute_macro_xs fission contract (χ gated by the SAME region's νΣf) and was FALSE for solve_peierls_mg, whose fission operator weights source-region νΣf by the SINK-region χ → zeroing region-B/C/D χ silently changed 7 L1 Class-B heterogeneous k_eff pins

   **Status:** dormant — every catcher is withdrawn under #506

   **Date:** 2026-06-21 (#257 S10a QA validation; branch ``feature/field-typed-operator-algebra``, HEAD ``c6e21c0``, NOT committed).
   **Module:** ``data`` + ``derivations`` (the ``xs_library.py`` non-fissile-χ precursor vs the ``peierls_nystrom/geometry.py::solve_peierls_mg`` MG fission operator).
   **Class:** silent wrong-answer (Mode-3 missing-factor analog) — a behavior-neutrality premise that held for ONE fission contract and failed for ANOTHER consumer of the same ``chi`` field.

   **Failure mode:** an unverified behavior-neutrality assumption. The S10a precursor zeroed the (placeholder, non-zero) χ on the NON-fissile xs_library regions B/C/D so the new ``Mixture/Isotope.__post_init__`` ``assert_null()`` guard would not reject them. The stated justification: "the fission source ``χ·(νΣf·φ)`` is zero regardless of χ because νΣf≡0 on a non-fissile material." TRUE for the SN ``FissionOperator`` and ``compute_macro_xs`` (χ is applied to the SAME material's νΣf). FALSE for ``solve_peierls_mg``, whose multi-region fission operator is ``B[i·ng+ge, j·ng+gs] += K[i,j] · chi[i,ge] · nu_sigma_f[j,gs]`` — the emission spectrum is the SINK node ``i``'s χ, the production is the SOURCE node ``j``'s νΣf. A fission neutron born in fissile region A (node ``j``) and emitted INTO non-fissile region B (node ``i``) is weighted by χ_B. Zeroing χ_B removes that emission path, so k_eff moves O(1).

   **Impact.** Direct behavior-neutrality probe on ``solve_peierls_mg`` (2R cylinder, ``white_hebert``, ``n_bc_modes=1``): region-B χ ``[1,0]→[0,0]`` moves k_eff ``1.0985→0.5563`` (1G/2R) and ``1.1008→0.3856`` (2G/2R). 7 L1 tests in ``tests/gates/derivations/test_peierls_rank_n_class_b_mr_mg.py`` (cylinder hebert overshoot 1G/2R + 2G/2R; sphere hebert overshoot; ``recovers_kinf[2G_2R]`` + RICH; ``2g_2r_rank1_mark_floor_pinned[cylinder-1d]`` + ``[sphere-1d]``) FAIL under S10a (errors swing to −44%…−75%, opposite sign from the expected +10%/+45% overshoot pins) but PASS at clean HEAD (proven via a ``git worktree add c6e21c0`` run: 4 + 4 passed). Only the RICH variant is ``@slow``; the other 6 are plain ``@pytest.mark.l1`` and run in any ``not slow`` L1 suite. NOT a guard ValueError — a silent numerical regression.

   **How it hid (the instructive part).** The closeout's behavior-neutrality evidence was (a) the DD-regression snapshots "did not move" and (b) a full-suite run with "0 EmissionSpectrum reds." Both are blind to this bug: (a) the DD regression only builds SN solves (the SN fission contract IS χ-gated-by-same-region, genuinely inert — my direct byte-identical re-solve confirmed keff ``1.2298233055738448`` bit-for-bit with χ_B = 0 vs [1,0]); (b) "0 EmissionSpectrum reds" counts only ``assert_null``/``assert_normalized`` ValueErrors — a silent accuracy-band regression in a DIFFERENT solver raises no EmissionSpectrum error. The slow Class-B peierls suite (494 s) was never run. The xs_library region dicts are a SHARED source consumed by BOTH the χ-gated SN path AND the sink-region-χ peierls path; a behavior-neutrality claim proven for one consumer was assumed for all. (The test authors had already flagged this exact χ-dependence in commit ``76b11e8``: "chi-dependence of Hébert error reframes 2G/2R near-exact claim, Issue #132".)

   **Fix (recommended; not applied at QA time).** Do NOT zero the shared xs_library B/C/D χ. The χ value on a non-fissile region is a LEGITIMATE input to the sink-region peierls fission operator. Options: (i) give the peierls MG cases their own χ source decoupled from the guarded library, or fix ``solve_peierls_mg`` to use the SOURCE region's χ (the physically-correct emission convention — a separate correctness question, file an issue); (ii) make the S10a guard key on production (``SigP`` / ``nu*sig_f``) rather than ``SigF``, AND only apply ``assert_null`` to fields that are genuinely consumed as same-region χ·νΣf; (iii) narrowest: leave the library χ intact and restrict the guard so it does not force ``assert_null`` on placeholder library regions. The S10a TYPE + guard + SN-path behavior-neutrality are sound; only the "zero the shared library χ" precursor is unsafe.

   **Which test catches it.** Existing ``tests/gates/derivations/test_peierls_rank_n_class_b_mr_mg.py::test_class_b_cylinder_hebert_heterogeneous_overshoot_known`` (+ the 6 sibling Class-B heterogeneous pins) — they go red under the precursor and green at clean HEAD. The decisive structurally-independent probe is the direct ``solve_peierls_mg`` k_eff comparison (region-B χ ``0`` vs ``[1,0]``), which shows an O(1) move (NOT a ULP drift) — the unambiguous behavior-neutrality violation.

   **Lesson.** A "behavior-neutral" claim about zeroing a field is only as good as the SINGLE fission/emission contract it was proven against — when the field is a SHARED source feeding multiple consumers with DIFFERENT contracts (here: same-region χ·νΣf for SN vs sink-region-χ × source-region-νΣf for peierls MG), the inertness must be re-proven for EVERY consumer, not assumed. "Snapshots didn't move" + "no guard ValueErrors" is necessary but NEVER sufficient for behavior-neutrality of a shared data edit: the snapshot suite may exercise only the consumer where the field IS inert, and a guard-error count is blind to silent accuracy regressions in a different solver. Prove behavior-neutrality with a DIRECT old-vs-new value comparison on EACH consuming code path (O(1) move = not neutral), and run the (possibly slow) accuracy-band suites that consume the edited field — do not rely on a fast proxy. → numerical-bug-signatures cross-cutting: H5 (test count is not coverage) + the L20 shared-source hazard (a guard-at-source edit's blast radius includes every consumer of the source, each with its own contract).

   **ROOT-CAUSE CORRECTNESS FIX (numerics-investigator, 2026-06-21, branch ``feature/field-typed-operator-algebra``, NOT committed).** The QA entry's option (i) — "fix ``solve_peierls_mg`` to use the SOURCE region's χ" — is the physically-correct resolution and has now been made. The sink-indexed χ was a genuine correctness bug (Mode-2 variable swap: sink index ``i`` where source index ``j`` belongs), not just a behavior-neutrality hazard. **Physics ground (structurally independent of the ORPHEUS theory page, which documented the SAME wrong convention — reference contamination, vv §6):** Hébert (2009) *Applied Reactor Physics* Ch.3 Eq. 3.57/3.58 — the fission emission density ``Q_fiss(r) = χ_g(r)·Σ_g' νΣ_f,g'(r)·φ(r)`` is a single LOCAL quantity at the fission point r; χ shares the source argument with νΣf and φ. The transport kernel ``K(r_i,r_j)`` is the sole carrier of spatial coupling and never touches χ. **Independent structural witness:** the sibling Variant-α ``trajectory_resolvent`` solver family already source-indexes χ correctly (``chi_nodes = chi[region_at_node]``, local product ``chi_nodes·F_r``), confirming source-indexing is right by a structurally-distinct kernel. **Twin sites fixed (3, all ``chi[i]→chi[j]``):** ``peierls_nystrom/geometry.py:6416/6426`` (``solve_peierls_mg``, all curvilinear: slab-polar/cyl/sph delegate here), ``peierls_nystrom/slab.py:313`` (native ``_build_system_matrices`` interior loop), ``slab.py:368`` (white-BC re-entry). **No re-baseline needed:** the fix is byte-identical (Δ = 0.000e+00) on uniform-χ data — proven by stash-vs-fix on HEAD's equal-χ library; the bug was masked because HEAD gave every region (fissile A + non-fissile B/C/D) IDENTICAL χ (``[1,0]`` 2G, ``[0.6,0.35,0.05,0]`` 4G), so χ_i≡χ_j everywhere. The S10a precursor zeroing B/C/D χ broke that equality and exposed it. **Which test catches it (root-cause level):** the intrinsic-property gate "a non-fissile region's χ must not affect k_eff" — ``tests/gates/derivations/`` (promoted from ``derivations/diagnostics/diag_err063_probe_e_intrinsic_property.py``, ``@pytest.mark.l1 @pytest.mark.catches("ERR-063")``, cylinder+sphere negative legs + a positive non-degeneracy leg; Mode-8-safe ``np.testing.assert_array_less``). Mutation-verified teeth: reverting ``chi[j]→chi[i]`` reddens both negative legs (4.7% k_eff move on a non-fissile χ flip) while the positive leg stays green. **Documentation debt (archivist):** ``docs/theory/references/peierls_nystrom.rst`` Eq. ``peierls-mg-operator`` (~line 1116) + ``tilde B`` (~1134) + ``solve_peierls_mg`` docstring math (geometry.py:6273) all still write the sink-indexed ``χ_g(r_i)`` and must be corrected to ``χ_g(r_j)``; the promoted test's ``verifies("peierls-mg-operator")`` edge should only be trusted after that correction.

.. error-entry:: ERR-064
   :title: SN compute_keff omitted the boundary-leakage term: the reported k on a vacuum-bounded eigenproblem was P/A, not the posed problem's eigenvalue — +87% on a leaky slab, +22% on the het vacuum sphere — while the flux converged CORRECTLY, so every flux-based and reflective anchor stayed green


   **Date:** 2026-07-03 (#291 symptom of the #259 estimator fragmentation; branch ``refactor/k-estimator-unification``; filed at #290 P5 when diffusion's loss-derived denominator made the SN copy's omission visible).
   **Module:** ``sn`` (``orpheus/sn/solver.py::compute_keff``).
   **Class:** silent wrong-answer in a REPORTED functional — the iteration converges cleanly to the right eigenvector, then labels it with a non-eigenvalue.

   **Failure mode:** #3 missing term (leakage), structurally protected from every existing gate by the estimator-independence of the flux fixed point. ``power_iteration`` renormalizes the iterate to unit production each outer step, so the k estimate enters only as the ``Fφ/k`` scaling that renormalization cancels — the flux trajectory and its fixed point are IDENTICAL under any estimator, and ``converged()`` consumes dk of a (biased but converging) sequence. The wrong k is therefore invisible to: all flux/shape assertions, all reflective k anchors (leakage ≡ 0 ⟹ P/A degenerates correctly), all estimator-shift-invariant equivalence gates (SI≡Krylov, 1-D≡2-D — both legs share the functional), and the particle-balance tests (they recompute P/A and compare TO the reported k — same functional, anti-pattern #8's telescoping cousin). Measured (map-ratio ground truth, noise ≤2e-11): homogeneous 2G vacuum slab w=8 reported **1.8377** vs true **0.9816** (+87.2%, L/A=0.872 — a near-critical leaky slab reported strongly supercritical); het vacuum sphere P0 0.8648 vs 0.7060 (+22.5%); reflective control bias 1.2e-10.

   **How it hid.** No vacuum ABSOLUTE-k anchor existed anywhere in tests/gates/sn — the only vacuum-k consumers asserted orderings and banded DIFFERENCES of the reported k (``test_p1_lowers_heterogeneous_keff`` band, ``test_vacuum_keff_lower_than_reflective`` ordering), all of which the biased functional satisfies. The protocol docstring (``numerics/eigenvalue.py``) had stated ``k = production/(absorption + leakage)`` all along — the implementation violated its own contract, and nothing compared reported-k to an independently posed eigenvalue.

   **Fix.** The unified estimator discipline (#259 P1): ``k = R_νΣf/(R_Σa + L − E_2n)`` with ``L`` the net outflow through vacuum faces — the face-area integral of the NEW ``AngularBoundaryFlux.net_current(face)`` (the ``Σ_m (Ω·n̂)w_m ψ_m`` contraction, single-sourced from the trace space's ``omega_dot_n`` + partial-current metric; both the method and the table are deleted, and the contraction is now the functional ``net_current(summand, half_range)`` of ``orpheus.numerics.trace``, read on the summand and the half-range of the face, through the solver's problem: ``SNMethodSpace.net_current`` was retired at N10c), read from the solver-held trace of the last inner solve with a fission-production scale bridge. Reflective faces are a STRUCTURAL zero (skipped, never accumulated) so all-reflective Σ₂=0 problems remain BITWISE the historical P/A — zero re-baseline blast radius outside vacuum problems. vv decision: principled re-baseline (the two P1-effect sphere docstring values re-measured; the band survived — Δ doubled to 2.73e-2, still in (1e-3, 5e-2)).

   **Which test catches it.** ``tests/gates/sn/eigenvalue/test_keff_estimator_gate.py::TestReportedKeffIsThePosedEigenvalue`` — reported k ≡ the converged-fixed-point map ratio ``k* = P(Mφ*)/P(φ*)`` (structurally independent: consumes only the iteration map + a linear functional, never the A/L/E decomposition), across {vacuum slab, vacuum sphere (pins the 4πR² face-area convention against ``volume_measure``), reflective bitwise pin, Σ₂≠0}. Teeth mutation-verified in-file: the leakage-drop mutant re-opens the 87% bias on vacuum AND leaves reflective bitwise green (that asymmetry IS the catcher); the sign-flip mutant is caught by the scale-bridge guard (crash-RED).

   **Lesson.** A REPORTED functional whose consumer cancels it (renormalized power iteration) is a class of its own: the solver can be perfectly correct in every state variable while labeling the answer wrongly, and every self-referential or difference/ordering assertion stays green. The committed catcher must compare the functional against the POSED problem's definition (here the iteration map's own Rayleigh quotient at the fixed point) — not against the functional itself in another guise. Corollary of Mode 12: the flux fixed point's estimator-invariance group contains every estimator error; only a gate OUTSIDE that group (functional vs map) sees it.

.. error-entry:: ERR-065
   :title: SN/MoC put the (n,2n) emission in the k numerator while every inner solve scales only FISSION by 1/k: the reported ratio equals the posed problem's eigenvalue only when Σ₂=0 or k=1 — −26% at zero leakage on a Σ₂-bearing reflective slab — and MoC's L0 pinned the wrong convention as intended


   **Date:** 2026-07-03 (#259 P1 recon finding, ruled R7; sibling of ERR-064 — same "estimator disagrees with its own posed problem" class, different term).
   **Module:** ``sn`` (``compute_keff`` numerator ``+2Σ₂``) + ``moc`` (``core.py::compute_keff`` same spelling + the L0 ``test_n2n_1g_analytical_keff`` pinning ``(νΣf+2Σ₂)/(ΣC+ΣF+Σ₂)`` as the expected value).
   **Class:** convention mismatch between estimator and posed problem, plus a self-referential test reference (the L0's "analytical" value was derived FROM the estimator's own convention, not from the eigenproblem's balance — anti-pattern #7/#11 family).

   **Failure mode:** #6 convention drift. All four solvers' ``solve_fixed_source`` treat the (n,2n) emission as a plain (UNSCALED) gain; only fission carries 1/k. The 1G reflective balance is then ``(1/k)νΣf + 2Σ₂ + Σs = Σt`` ⟹ ``k* = νΣf/(ΣC+ΣF−Σ₂)``. The SN/MoC functional ``(νΣf+2Σ₂)φ/Σa_xs φ`` evaluates to ``k* + 2s₂(1−k*)/Σa`` — exact only when s₂=0 or k*=1. Measured: reflective slab with the #269 asymmetric-Σ₂ fixture, reported **1.92857** vs true **2.61278** (−26.2%; the closed form ``0.78/(0.5185−0.2200)`` checks the map-ratio exactly). CP and diffusion were already operator-consistent (CP: ``Σt−Σs−2Σ₂`` denominator, L1-pinned against a dense eigensolver with ``SigS_eff = SigS+2Σ₂``; diffusion: n2n inside the loss action via ``IsotropicN2N``).

   **How it hid.** Every tight SN k-anchor uses Σ₂=0 library mixtures (the #269 Mode-10 observation — the term contributes exactly 0 on library data), and MoC's lone Σ₂≠0 value test derived its expected k from the SAME convention it was testing — a reference that cannot disagree with the code by construction. The estimator fragmentation (#259) let two conventions coexist because no cross-method law said which was right; the diffusion template's loss-derived denominator (where n2n lands on the removal side automatically) exposed the fork.

   **Fix.** R7: operator-consistent everywhere — νΣf-only numerator; the emission ``E_2n`` enters the denominator NEGATIVELY (``R_Σa + L − E_2n``; ``absorption_xs`` counts the collision once, the emission is a gain). MoC's L0 expected value re-derived from the posed balance (1.125 → 1.25; principled re-baseline — the old reference encoded the estimator, not the eigenproblem). ``compute_production_rate`` deliberately KEEPS total physical production (fission + emission) — it is the ERR-052 renormalization scale anchor, a different role from the k numerator (role split documented at both sites). Σ₂=0 arithmetic bitwise unchanged (adding/subtracting exact zeros).

   **Which test catches it.** ``tests/gates/sn/eigenvalue/test_keff_estimator_gate.py::TestReportedKeffIsThePosedEigenvalue::test_reflective_n2n_convention`` (``@pytest.mark.foundation`` at module level + ``@pytest.mark.catches("ERR-065")``; reported ≡ map-ratio k* on the Σ₂≠0 fixture; the old convention mutant reds at −26% via ``TestGateTeeth::test_old_convention_reds_n2n_leg``) + the re-derived ``tests/gates/moc/test_verification.py::TestL0N2nReaction::test_n2n_1g_analytical_keff`` (now posed-problem-derived, k=1.25 exact for any flux shape; it carries no ``catches`` marker).

   **Lesson.** The k functional is DEFINED by what the inner solve scales by 1/k — estimator and posed problem may not disagree, and "which terms sit in the numerator" is not a style choice. A reference value derived from the code's own convention is self-referential (the L11 structural-independence requirement applies to the DERIVATION of the expected value, not just to solver cross-checks): derive test references from the posed problem's balance. When a term is zero on all library data (Σ₂), its convention errors are Mode-10 invisible — the catcher needs the term genuinely activated (the #269 fixture idiom) AND a reference outside the estimator's own algebra (the map ratio).

.. error-entry:: ERR-066
   :title: the SN 1-D adjoint matvec DROPPED the degenerate pure-azimuthal rows: loss_action_transpose had no volumetric branch, so (L+C)ᵀ on any cylinder quadrature with |μ_x| < eps ordinates (the DEFAULT product(8,8) included — 4 | n_phi samples φ = π/2, 3π/2) was silently wrong, while every cylinder gate rode level_symmetric, whose point sets have no such ordinate


   **Date:** 2026-07-04 (#280 Phase 2.5a — found by code-reading the fold target during the apply-loop unification, instrument-confirmed red before the fix).
   **Module:** ``sn`` (``loss_representation/__init__.py::_OneDimScanWalk.loss_action_transpose``).
   **Class:** incomplete transpose — the reverse-mode program omitted an entire branch of its primal (the forward matvec's degenerate volumetric branch), so the coded "transpose" was not the transpose of the coded forward on the degenerate subspace.

   **Failure mode:** a missing-branch sibling of #3 (whole rows of Mᵀ absent, not a factor wrong within a row); the blindness mechanism is Mode 7 **in the quadrature dimension** — the nulling ansatz was the RULE CHOICE, not the flux ansatz. The forward writes ``m[deg,i] = (denom·ψ − angular_numer)/V`` through its degenerate branch (A_downstream = 0, zero faces, no march); the adjoint accumulated neither the ``denom·ō/V`` diagonal into ``psi_bar`` nor the ``−ō/V`` angular-numerator cotangent into ``numer_bar``. Measured: G-reciprocity ⟨Aψ,φ⟩_G = 6.923011e+01 vs a mismatched ⟨ψ,Aᵀφ⟩_G — an O(1) relative defect on a 4-cell 2G product-quad cylinder.

   **How it hid.** Every cylinder row in the adjoint gate chain — ``test_g_adjoint_reciprocity``, the frozen ``walk_matvec_cyl_2g`` baseline, the removal-form transpose canary — builds on ``level_symmetric(4)``, whose direction cosines are bounded away from zero: the degenerate class was EMPTY in every gate, so the missing reverse branch contributed exactly zero everywhere it was tested. Equispaced product rules populate the class whenever 4 \| n_phi (φ = 2πk/n_phi hits π/2 iff n_phi/4 is an integer — the default ``product(8,8)`` qualifies), so production ``.H.apply`` on a standard product-quad cylinder was reachable-wrong.

   **Fix.** The degenerate reversal block in the 2.5a loop-walk frame (a consumer of the shared ``_degenerate_positions`` trichotomy): slot-local ``psi_bar[:, deg, i] += denom·ō/V`` and ``numer_bar[level][:, within, i] += −ō/V`` per degenerate position; ``closure.angular_adjoint`` reverses the M-M thread's ψ-dependence exactly as for leg ordinates. No face terms (the primal branch has none). Zero participation when the degenerate class is empty — all pre-existing gates bit-identical.

   **Which test catches it.** ``tests/gates/sn/operators/test_g_adjoint_reciprocity.py::test_g_adjoint_reciprocity_full_block[cyl_product_2g]`` (the ``_make_cyl_product`` builder — red pre-fix at O(1), green post-fix at rel < 1e-12, dev-verified in that order) + the structural trichotomy pin ``tests/gates/sn/sweep/core/test_one_dim_loop_walk.py::test_legs_and_degenerates_partition_the_quadrature`` (legs ∪ degenerates partition the ordinate set — a two-threshold drift cannot silently re-empty the class).

   **Lesson.** A transpose is complete only with respect to EVERY branch of its primal: enumerate the forward's branches (leg march, degenerate volumetric, boundary writeback) and demand a reverse arm per branch — reverse-mode completeness is a per-branch checklist, not a per-function one. Mode 7's "declare what the ansatz nulls" discipline extends to QUADRATURE selection: a gate family whose every row uses one rule family silently nulls the classes that family never populates; the cheap catcher is one builder on the activating rule (here product with 4 \| n_phi), not a new oracle. The G-reciprocity gate sees any dropped branch the moment one activating row exists — tolerance tightness was never the issue, coverage of the input lattice was.

.. error-entry:: ERR-067
   :title: the SN curvilinear starting-direction (ψ½) block Hilbert metric was G_sd ≡ 0 (the "ghost metric") — an OPERATOR coefficient mis-installed as the STATE metric, so A.H = G⁻¹AᵀG SEVERED the seed→bulk coupling and was a WRONG adjoint for any nonzero seed, while every reciprocity gate fed a present-but-ZERO seed and stayed green


   **Date:** 2026-07-06 (the FaceField codim-1 design session; the ghost framing was authored 2026-07-04 in the #280 2.5d carrier work and refuted here — derived by numerics-investigator via the adjoint constraint ``AᵀG = GA†`` on the dense augmented sphere operator).
   **Module:** ``numerics`` (``spaces/starting_direction_space.py::for_levels`` built ``np.zeros``; the same rename of 2026-07-07 carried that file to ``orpheus/numerics/spaces/radial_characteristic_space.py``, where the ``cell_volumes`` precondition now lives in ``_validate_ray_space_inputs``) / ``sn`` (the augmented loss composite's G-adjoint).
   **Class:** Mode 12 (invariant-functional gate blindness) — a state's inner-product metric conflated with an angular-integration weight.

   **Failure mode.** THREE quantities all vanish at the pole μ=±1 for DIFFERENT reasons, in DIFFERENT objects, and the bug welded them: **M1** the moment/output weight ``w_moment = 0`` (open Gauss–Legendre has no node at the pole — correctly excludes ψ½ from ``φ = Σ wₙψₙ``); **M2** the angular through-flux ``(1−μ²)|_pole = 0`` (the α-dome endpoint ``α_{1/2}=0`` — an OPERATOR coefficient in the angular-derivative term, governing the straight-characteristic/triangular structure); **M3** the STATE metric ``G_sd`` — the inner product, governing the G-adjoint. Installing M2 (=0) as M3 put the seed in ``ker G``, so ``A.H = G⁻¹AᵀG`` (with ``G⁺_sd = 0``) zeroed the adjoint seed block ``A†_sb = G⁺_sd A_bsᵀ G_b`` — the seed→bulk coupling ``A_bs ≠ 0`` (the Morel–Montry recurrence) went unmatched. Measured production ``A.H`` reciprocity: **4.6e-16 on a zero seed, 1.3e-2 on a random seed** — a wrong adjoint the instant ψ½ carries data. ψ½ is a first-class radial STATE field (its self-block ``A_ss`` is a banded radial transport operator ``μ∂_r + σ_t``, off-diag ‖71‖ vs the trace's reflection-map ‖2‖), so its Hilbert metric is the bulk's spatial measure restricted to the ray: ``G_sd = V_cell``.

   **How it hid.** Every G-adjoint reciprocity gate (``test_g_adjoint_reciprocity``, the #282 seed gates, the ``full_field_space`` metric tests) fed a present-but-**ZERO** ψ½ block — and with a zero seed the coupling term ``ψ½ᵀ A_bsᵀ G_b φ_b`` is identically zero regardless of ``G_sd``, so the seed rows sat inside the reciprocity functional's invariance group: **designed-green at every tolerance, in every regime** (the exact Mode-12 mechanism — annihilation, not sub-floor). The blindness was even DOCUMENTED as correct (a "Mode-12 honest-scope note"), which is how a wrong adjoint shipped behind a green wall. Reachable-wrong the moment the #276/#281 adjoint work routes φ* through ``A.H`` on a curvilinear (nonzero-seed) problem.

   **Fix.** ``G_sd = V_cell`` (radial cell volume, SPD), installed in ``StartingDirectionSpace.for_levels`` (a class deleted since: the metric is now the ``cell_volumes`` argument of the two radial builders, one source for both radial sums; mirroring ``G_bulk = V_cell·w_n``; the angular factor ``w`` is a free gauge — a single pole ray has no canonical quadrature weight — gauge-fixed to ``V_cell`` so the adjoint seed block is the physical backward radial march and bulk/trace observables are bitwise gauge-invariant). The metric is pinned only up to SPD by ``AᵀG = GA†`` (since ``apply_transpose`` is the EXACT Euclidean transpose, ``‖T−Aᵀ‖ ≈ 3e-16``); ``0`` is the single forbidden value (the boundary of the SPD cone). **Forward path bit-identical** (the metric is read only by ``A.H`` + ``inner_product``, never the forward sweep/matvec — the #208 trace-metric-install precedent).

   **Which test catches it.** ``tests/gates/sn/operators/test_radial_characteristic_metric.py::test_derive_gsd_and_close_mode12`` (``@pytest.mark.foundation`` at module level + ``@pytest.mark.catches("ERR-067")``; the module was ``test_starting_direction_metric.py`` until the ``StartingDirection → RadialCharacteristic`` rename of 2026-07-07, ``b015e362``, which moved the whole family — the test function name is unchanged) — the dense structurally-independent ``G⁺TG`` sweep over {0, id, V_cell, V·w} × {zero-seed, random-seed, seed-row-flip}, proving ``g_sd=0`` is blind AND ``V_cell`` closes; corroborated on the production path by ``tests/gates/sn/sweep/curvilinear/test_282_direct_seed_fixed_point.py::test_mode12_g_reciprocity_catches_a_seed_row_flip``. Mutation-verified teeth: revert ``G_sd → 0`` reds both; a seed-row sign-flip reds; the corner-gauge ``V[-1] → 2·V[-1]`` leaves reciprocity + bulk observables green (gauge inert). **Critical gate-design note:** the closure gate carries a **control leg** (unmutated nonzero-seed reciprocity ``< 1e-12``) so the red is attributable to the flip — without it, a broken ``G_sd=0`` baseline (also ``> tol`` on a random seed) mimics "caught."

   **Lesson.** A state DOF's Hilbert metric is set by its OPERATOR ROLE (it must be SPD so the adjoint is non-degenerate), NOT by its output/integration weight — a DOF that is zero-weight in the output functional (``φ``, ``k``) can still require a nonzero metric for its adjoint (``output-functional weight ≠ state inner-product metric``). Corollary for Mode-12-closure gates: the blindness is exact precisely on the input the old gate fed (the zero seed), so closing it REQUIRES exercising the previously-nulled input (a nonzero seed) AND a control leg that pins the honest baseline — else the closure test cannot distinguish "the metric now catches it" from "the baseline is broken too." The three-quantities-conflated pattern (integration weight / operator coefficient / state metric all vanishing at one geometric locus) generalises to any augmented block on a measure-degenerate face.

.. error-entry:: ERR-068
   :title: B_a.apply_transpose output-projected lawᵀ onto the outflow rows: the transpose of the row-projected forward B_face = P_inflow ∘ law was spelled P_outflow ∘ lawᵀ, extracting the vacuum mask law's harmless identity-on-outflow block into a spurious +1 diagonal exactly where the forward is the ZERO map — while every reciprocity fixture rode permutation laws, on which both spellings are bit-identical


   **Date:** 2026-07-11 (B.2d d3 — caught by the NEW A2a grid-reciprocity arm on its FIRST run, defect 2.6e-4 on the het-VACUUM coherence sphere; localized by dense discriminator to exactly 4 diagonal trace entries of the (A,A) quadrant — expected ``G⁻¹AᵀG`` −1 vs ``grid.H`` −2 = LC's honest −1 PLUS the spurious +1; fixed same session @ ``1de9592``).
   **Module:** ``sn`` (``orpheus/sn/operators/boundary.py::SNBoundaryOperator._reflect_trace``, the Euclidean transpose arm).
   **Class:** Mode 2 (composition-order swap on a transpose: ``(P ∘ law)ᵀ`` spelled as ``P′ ∘ lawᵀ`` instead of ``lawᵀ ∘ P``) — hidden by the ERR-063 masking family (a fixture regime on which the wrong and right spellings coincide) and PINNED green by anti-pattern #12.

   **Failure mode.** The forward boundary action is row-projected: ``B_face = P_inflow ∘ law`` — the law maps the full face trace, and only the inflow rows are written. The honest Euclidean transpose is ``B_faceᵀ = lawᵀ ∘ P_inflow``: restrict the INPUT to the forward's codomain rows, write the FULL ``lawᵀ`` image. The implementation instead computed the full ``lawᵀ`` image and wrote only the OUTFLOW rows (``P_outflow ∘ lawᵀ``). Output projection extracts a law's DIAGONAL block: the realized VACUUM law is the full-face mask (zero-on-inflow ⊕ identity-on-outflow), whose identity block is harmless in the forward (the row projection annihilates it) but leaked under the wrong transpose as a spurious ``+1`` on every outflow diagonal slot — ``B_aᵀ`` was ``+1`` exactly where ``B_a`` is the ZERO map. Forward solves never call ``B_aᵀ``, so no k/flux anchor could ever see it; it was reachable-wrong for every transpose consumer (``grid.H``, reciprocity, the future φ* adjoint chain).

   **How it hid.** Off-diagonal permutation laws (reflective, albedo) have NO diagonal block — both spellings select the same entries bit-identically, so every reflective-fixture reciprocity gate was green over the wrong arm (the ERR-063 masking family: neutrality proven on one law-contract is silently false on another). Worse, ``test_adjointable_when_all_faces_support`` had PINNED the output-projected behaviour as a green snapshot (anti-pattern #12 in its purest form — a pin on an arm no production consumer exercised, certifying the masked regime and actively defending the bug).

   **Fix.** (``1de9592``) ``_reflect_trace``'s transpose arm masks the input and writes the full image (``masked[sel] = face_in[sel]; out[...] = law.apply_transpose(masked)`` — the ``(P_sel ∘ law)ᵀ = lawᵀ ∘ P_sel`` spelling), with the raw verb licensed by the ``adjointable()`` TypeGuard + a loud per-face ``MissingAdjoint`` (spec §39.1; ratchet-clean where the old ``getattr`` was pyright-invisible). ``test_adjointable_when_all_faces_support`` rewired onto the defining law (``got = lawᵀ(P_inflow·ψ)``). Forward path untouched BY CONSTRUCTION (the arm has no forward callers) — the wall's kinf gates confirm; ``B_b`` audited clean (KIND-dispatched, vacuum zero both directions).

   **Which test catches it.** ``tests/gates/sn/operators/test_psi_half_coupling.py::TestBoundaryUnweld::test_b_a_vacuum_transpose_is_the_honest_zero`` (``@pytest.mark.catches("ERR-068")``) — densified vacuum ``F ≡ 0`` AND ``T ≡ 0`` on the masking-free regime; born RED against the pre-fix tree, green post-fix, dev-verified in that order. Companions: ``test_b_a_transpose_is_the_dense_euclidean_transpose`` (the defining law ``dense(B_aᵀ) ≡ dense(B_a)ᵀ``, bit-equal on the non-trivial reflective arm) and the end-to-end catcher that found it live — the A2a grid ``.H`` reciprocity arm in ``tests/gates/sn/operators/test_inverse_adjoint_coherence.py`` (< 1e-12 + the metric-strip tooth).

   **Lesson.** Transpose the COMPOSITION, not the pieces around the wrong side: a row-projected forward ``P ∘ law`` transposes to ``lawᵀ ∘ P`` (input restriction, full image written), never ``P′ ∘ lawᵀ`` (output projection) — and the two coincide exactly on laws with no diagonal block, so a fixture family of permutation laws CANNOT distinguish them. Before crediting a transpose/neutrality gate, enumerate the law/contract classes and check the fixture activates one on which the candidate wrong spellings DIFFER (here one vacuum-fixture row was the whole cost — the third ERR-063-family instance). And a snapshot pin on an arm with zero production consumers certifies the masked regime, not the claim: retire or rewire such pins onto the defining law.

.. error-entry:: ERR-069
   :title: the d3 direct-seed carve wired the ψ½ r=R corner datum for vacuum(0) and reflective(B_b) only: a PRESCRIBED inflow's corner went silently ZERO, and the sphere prescribed-inflow solve converged to a wrong fixed point (L2 ≈ 0.21 vs the 2.4e-3 floor) for nine days — because the change was verified exactly on the two regimes where the missing arm is accidentally exact, and the one committed catcher was slow-marked


   **Date:** introduced 2026-07-04 (``a29ab2df``, #282 route (a) d3 — the direct starting-direction seed); caught + fixed 2026-07-13 (coupled-block campaign step 7, ``1a5e5dc5``) by the tier's FIRST patient slow run since d3.
   **Module:** ``sn`` (``solver._build_fixed_source_rhs``) / ``sn`` (``operators.radial_characteristic.radial_characteristic_source_from_angular``; at the fix it was the ``transport`` classmethod ``RadialCharacteristicField.source_from_angular``, moved to ``sn`` at layer-DAG P3).
   **Class:** Mode 9 (verified only in the degenerate/coincident regime) compounded by a slow-marked-only catcher — five not-slow walls (6371, 6388, 6385, …) ran green over the wrong fixed point.

   **What happened.** Pre-d3, the lagged seed march started its r=R inward
   leg from ``bc_outer_value = inflow_full[most_inward_global, :]`` — the
   boundary trace's most-negative-μ ordinate, an O(Δμ) nearest-node proxy
   for the seed BVP's Dirichlet datum ψ_in(μ=−1, R) that served ALL three
   BC families through one read. d3 retired that read and re-posed the
   corner as an explicit given-data slot with per-family arms: vacuum ⇒ 0
   (the factory's zero corners), reflective ⇒ the ``B_b`` corner GAIN
   (iterate-side, in the splitting's N). A prescribed inflow is NEITHER —
   it is a SOURCE, and no source-side arm existed: the corner stayed the
   factory's zero, System B marched from a wrong Dirichlet datum, and the
   seed thread fed the wrong ψ½ into every level's Morel–Montry
   recurrence.

   **Why every gate stayed green.** The §16.D acceptance matrix (sphere
   cold-residual, seed-insensitivity, coarse-LS, pure-absorber) was
   vacuum/reflective-only — the exact regimes where the missing arm is
   zero-exact (vacuum: 0 IS the datum; reflective: B_b supplies it).
   Mode-9's signature precisely: the formulation change was FP-invariant
   on the verified class and wrong outside it. The one committed catcher
   (``test_mms_prescribed_inflow_sphere_activates_redistribution``, whose
   band was DESIGNED for this dropped-q.boundary class) is slow-marked, so
   the canonical not-slow walls never executed it; the not-slow structural
   sibling (``test_sphere_nonvacuum_inflow_honoured_and_redistribution_live``)
   checks inflow-honoured + redistribution-live but not the corner datum,
   so it stayed green over the wrong converged value.

   **Fix.** (``1a5e5dc5``) The inflow-corner law completed to THREE arms,
   each datum through its own system channel:
   ``source_from_angular(..., boundary_trace=)`` (today
   ``radial_characteristic_source_from_angular``) — the SAME composite rhs's
   boundary member — populates each carrying level's inflow corner with
   the trace's most-inward ``xmax`` row (the pre-d3 proxy restored through
   the source channel; the half-range Legendre fold to μ=−1 is the named
   upgrade seam); ``_build_fixed_source_rhs`` threads its own boundary
   member in. Dormant by DATA off the prescribed class (vacuum/reflective
   rhs traces are zero): the 257/0 dormancy battery (byte-compare
   walk_matvec / affine-carve / bc_extraction stores, the regression
   floor, the r1 reflective-corner row) passed with ZERO re-baselines.

   **Which test catches it.**
   ``tests/gates/sn/operators/test_psi_half_coupling.py::TestPrescribedCornerDatum``
   (``@pytest.mark.catches("ERR-069")``) — the NOT-SLOW wiring pin: the
   prescribed arm (a random ordinate-asymmetric trace must land on every
   carrying level's inflow corner as the most-inward row; the outflow
   defect corner stays zero) + the vacuum control (bare-ndarray rhs keeps
   zero corners — the dormancy leg). Teeth mutation-verified in-process:
   the factory reverted to the d3 state (drop ``boundary_trace``) ⟹ RED in
   0.14 s; restored ⟹ green. The value-level catcher remains the slow
   MMS gate (red→green at the fix, 4/4 file).

   **Lesson.** A refactor that re-poses one shared read as per-family
   arms MUST enumerate the family — the BC lattice here is
   {vacuum, reflective, albedo, prescribed}, and "the two arms my
   acceptance matrix exercises" is not an enumeration. Mode-9 discipline
   applies to BC-family coverage exactly as to splittings: verify on a
   config where the arms DIFFER (a nonzero prescribed trace), not only
   where the missing one is accidentally exact. And a bug class whose
   only catcher is slow-marked is invisible to every routine wall — when
   a slow gate is the designed catcher for a regression class, give the
   class a not-slow WIRING pin (the value gate stays slow; the wiring pin
   runs everywhere), and run the patient slow tier at every merge gate.

.. error-entry:: ERR-070
   :title: the σ_r-fold: realizing the within-group scattering gain as a diagonal σ_r-sweep (A_wg.solve with removal σ_t − σ_s0^{g→g} and the isotropic self-scatter gain dropped) treats Σ_s0·P_iso as Σ_s0·I — exact for isotropic flux, a measured 43% fixed-point error on anisotropic flux, while every isotropic-regime test stays green


   **Date:** class identified 2026-06 (#215 investigation — the fold was
   never wired into production; the guard docstrings at
   ``scattering.py:968-971`` date from it); formally re-caught and filed
   2026-07-26 by the #2 DSA battery's seeded mutation (Phase 3c).
   **Module:** ``sn`` / ``transport`` (the within-group solve's operator
   spelling — the trap any "fold σ_s into the removal" optimization
   springs).
   **Class:** Mode 9 (exact on the degenerate isotropic-flux regime,
   value-wrong outside it) — vv-principles' canonical splitting instance
   (test-design mode 9(a)).

   **What it is.** The isotropic within-group gain is the rank-structured
   ``Σ_s0^{g→g}·P_iso`` (scatter INTO isotropy from the angular MEAN). The
   fold rewrites the within-group solve as a pure-attenuation sweep with
   removal ``σ_r = σ_t − σ_s0^{g→g}`` — algebraically ``Σ_s0·I`` (scatter
   into isotropy from EACH ORDINATE separately). The two coincide iff the
   angular flux is isotropic (``P_iso ψ = ψ``); the difference operator
   ``σ_s0(I − P_iso)`` annihilates exactly the isotropic subspace.

   **Measured (the seeded reproduction, 3c).** Heterogeneous 2-zone
   (A\|B) 2g slab, K = 40, S4, vacuum walls, isotropic scattering — flux
   anisotropy from the vacuum boundary layers alone: max relative
   scalar-flux shift **43.2%** (group 0: 11.4%, group 1: 43.2%) —
   4.3e+06× above the D3 FP-identity band (1e-7). #215's own configs
   measured 46–56%. On the fully-reflective isotropic box the shift is
   IDENTICALLY zero — the designed-green degeneracy that made the fold
   look safe.

   **Why it never shipped.** The #215 investigation fenced the accessors
   (``MaterialXSField.foldable_sigma`` / ``residual_sig_s``) behind guard
   docstrings before any consumer wired them into a sweep; the DSA
   low-order build (#2) is their FIRST production consumer — legitimate
   there and only there, because the correction→0 property makes the
   low-order operator value-safe by construction (a wrong low-order
   degrades the rate, never the answer).

   **Which tests catch it.**

   - ``tests/gates/sn/acceleration/test_dsa_rate.py::TestSigmaRFoldCaught``
     (``catches("ERR-070")``) — the seeded fold (realized as folded
     Mixtures: ``σ_t − diag Σ_s0``, diagonal zeroed, balance preserved)
     moves the FP 43% ⟹ D3's ``ψ_DSA ≡ ψ_SI`` band reds on any wiring of
     the fold into the accelerated path; the companion leg proves DSA
     faithfully accelerates even the folded operator (no laundering —
     only the comparison against the TRUE plain FP exposes it).
   - ``tests/gates/sn/acceleration/test_dsa_rate.py::TestD10RoutingSentinel``
     (``catches("ERR-070")``) — the structural fence: an AST sweep of
     ``orpheus/`` confirms the foldable accessors' consumers are exactly
     {the definition site ``material_xs_field.py``, the DSA low-order build ``dsa.py``};
     a new consumer reds at design time, before numerics can be wrong.
     Tooth: a planted ``mat_xs.foldable_sigma()`` module is flagged.
   - ``tests/gates/sn/architecture/test_stage_separation.py::
     test_the_sigma_r_fold_is_a_splitting_only_with_its_anisotropic_remainder``
     (``catches("ERR-070")``, added 2026-07-29 @ ``9a546640``) — the **algebraic**
     catcher, and the earliest of the three: it constructs the fold's splitting
     ``M = (L+C) − Σ_s0·𝕀`` and gates the splitting law ``A = M − N``, so the defect
     reds at CONSTRUCTION, before any solve runs. Three legs, all measured:
     the honest complement ``N = −Σ_s0(𝕀 − P_iso) + B`` satisfies the law
     (2.93e-17); ``N = 0`` reds on an anisotropic state (5.43e-03 relative, 2.63
     absolute); ``N = 0`` is machine-invisible on an angularly-flat state
     (3.57e-18) — the Mode-9 degeneracy, shipped as a permanent control leg so
     the anisotropic leg's claim to be *what caught it* stays falsifiable. The
     fixture is vacuum-both-faces so ``B ψ ≡ 0`` (measured 0.0) and the legs
     isolate the projection mechanism alone. A companion test asserts the
     mechanism directly (``Σ_s0·P_iso ≡ Σ_s0·𝕀`` on a flat flux, both 2.045) and
     deliberately carries NO marker — it characterises the degeneracy without
     detecting the defect, so a marker there would be a phantom coverage edge.

   **Lesson.** A splitting that is exact on a degenerate subspace needs
   its FP-invariance gate run on a config that EXITS the subspace
   (vacuum/heterogeneous ⟹ anisotropic flux — scattering anisotropy not
   required), and the data path that makes the wrong spelling convenient
   deserves a structural tripwire alongside the numerical gate: the
   fold's 43% is invisible to every isotropic fixture, every balance
   check, and every convergence-order study.

.. error-entry:: ERR-071
   :title: the composite sweep inverse dropped the rhs's OUTFLOW-trace rows: (L+C)⁻¹ seeded its boundary buffer from rhs.boundary, then let the march clobber the outflow slots — an inverse exact on every physical rhs (outflow rows ≡ 0 there) and SINGULAR on the full composite space, discovered when the P1-DSA GMRES preconditioner stalled at an O(1) true residual with a machine-zero preconditioned residual


   **Date:** latent since the composite-carrier sweep (the #208/W-C era);
   caught and fixed 2026-07-26 (#2 Phase 3c — the P1-DSA d₁ Krylov
   posture excited the kernel deterministically; the end-of-solve
   ConvergenceClaimError made the catch).
   **Module:** ``sn`` (``operators/streaming.py::StreamingCollisionOperator.
   _solve_timed_full_field``).
   **Class:** Mode 9 in its purest structural form — the operator was
   EXACT on the degenerate subspace every physical path lives in (rhs
   outflow-trace rows are 0 = 0 defect identities at every builder), and
   WRONG on its complement, which only a Krylov iteration's residual
   vectors ever visit. No physical fixture could have caught it.

   **What happened.** The composite forward ``(L+C)`` carries the boundary
   as a sibling block: inflow rows are identities on the given inflow;
   outflow rows are the self-consistency defect ``streamed − ψ_out``. The
   exact inverse must therefore emit ``ψ_out = streamed − rhs_out``. The
   sweep seeded its mutable boundary buffer per-face from ``rhs.boundary``
   (consuming the INFLOW rows correctly — the ERR-069 fix), but the march
   then overwrote the outflow slots with the marched outflow, silently
   dropping ``rhs_out``: ``(L+C)⁻¹`` mapped every pure-outflow-row rhs to
   (essentially) zero.

   **How it surfaced.** The DSA-preconditioned GMRES posture (#2) builds
   ``M = (I + 𝒞)∘(L+C)⁻¹``. With the ℓ≥1 gain active (the P1-DSA arm), the
   Krylov residual acquired a pure outflow-row component; measured
   ``‖M q‖/‖q‖ = 1.07e-15`` on that vector — M singular — so full-restart
   GMRES stalled at an O(1) TRUE residual while its preconditioned
   residual sat at 1e-31, scipy reported not-converged, and the
   **end-of-solve certificate** (``_check_convergence_claim``) refused
   the claimed convergence: "the honest equation residual is 1.49" — the
   #290-era certificate machinery catching a genuinely new class. The
   same singular M existed under the 3b P0 posture and in the era when
   the production Krylov preconditioner was the identity (before #200);
   nothing excited the kernel until so ≥ 1.

   **The diagnosis chain (recorded because the instrument order
   mattered).** (1) The corrector was probed directly — linear, healthy;
   (2) ``(I + 𝒞)`` was materialized — smallest \|eig\| = 1.0, NO kernel;
   (3) a per-call spy on the production preconditioner found
   ``min ‖M q‖/‖q‖ = 1e-15``; (4) capturing THAT q showed a pure
   outflow-trace vector with ``sweep(q) ≈ 0`` — the sweep, not the
   corrector. A healthy-component-by-component proof chain that
   converged on the one composition seam nobody had gated.

   **The fix (the root fix, user-ruled R6 2026-07-27 — four parts).**
   (1) *Solve half*: one restore in ``_solve_timed_full_field`` — after the
   march, ``boundary_buf[outflow rows] −= seed_boundary[outflow rows]``
   (the sign pinned by the round-trip gate — the forward's row is
   ``streamed − ψ_out``). Bit-inert on every physical path (``−= 0``);
   nonsingular M for Krylov. Measured: 2G heterogeneous ℓ≥1 Krylov+DSA
   converges 287→12 (vacuum) / 305→16 (reflective). (2) *Transpose
   half*: the restore's matrix ``E_out`` is a diagonal partial identity ⟹
   symmetric, so ``(Aᵀ)⁻¹ = (S_old)ᵀ − E_out`` — the SAME one-site restore
   in ``solve_transpose``'s output-boundary assembly (the G3 full-composite
   reciprocity gates red its absence). (3) *Call-site role conversions*:
   every caller that passed an ITERATE trace (stale outflow rows) as
   ``rhs.boundary`` — the ``solve_sn`` eigenvalue-finalize reconstruction and
   the ``sweep_once`` test helper — was routed through the EXISTING
   ``AngularBoundarySourceSink.prescribed_inflow`` factory (inflow slots
   only; outflow rows unrepresentable by construction — the Pattern-4
   projection already in the tree, bypassed by raw ``from_mesh`` casts).
   ⛔ The finalize's own call site is MOOT since #448 (2026-09-06): the
   finalize passes no trace at all — its external boundary source is zero
   and ``B`` arrives as a gain — so the role confusion this defect names is
   now unspellable there rather than projected away (ERR-083). The factory,
   the solve/transpose halves of this fix and the test helper's use are
   untouched.
   The finalize conflation was invisible to every keff gate (interior
   marches off inflow slots only) and caught ONLY by the 2-D reflective
   trace-balance gate (defect 8.8e-2 at exact keff — a Mode-12 lesson:
   the balance functional sees what the eigenvalue cannot). (4) *Honest
   scope*: on a cylinder product quadrature the degenerate pure-azimuthal
   rows (``μ_r = 0``, excluded from both selectors) are FREE DOFs of the
   composite — the forward is a structural zero row there and the
   inverse completes with the identity (seed passthrough); the gate
   asserts both halves of that pair explicitly (#284's free-DOF slots,
   not a partial-inverse regression). (5) *The SCHEDULED sibling stays
   source-subspace-scoped*: ``ScheduledInvertibleOperator`` (the G-S
   ``M = (L+C) − B_lower``) interleaves mid-march reflects that consume
   the buffer's streamed outflow values BEFORE the end-of-march restore
   fires, so its inverse is exact only on ``{y : y_out = 0}`` (every
   production rhs; FP-dust round-trips fine). The full-space completion
   needs the restore interleaved per-group with the schedule — deferred
   until a full-space consumer exists (a G-S-preconditioned Krylov). No
   value-guard (a threshold is arbitrary; exact-zero rejects legitimate
   FP-dust ``M.apply`` images): the honest-scope witness is the W2
   off-domain characterization pin (``test_gauss_seidel_reification.py``,
   the tripwire that REDS when the completion lands), and the production
   catcher for a future off-domain consumer is the same
   convergence-claim check that caught ERR-071. The W2 fixture itself was a hidden
   consumer of the old clobber (``LC.solve(random-full-trace)`` was only
   "trace-consistent" because the drop erased the rhs's outflow rows) —
   fixed to build from an inflow-only rhs.

   **Which test catches it.**
   ``tests/gates/sn/operators/test_sweep_inverse_identity.py``
   (``catches("ERR-071")``) — the composite round-trip identity
   ``(L+C)∘(L+C)⁻¹ ≡ I`` on a RANDOM composite with every block populated,
   parametrized over {vacuum slab, reflective slab, product-quadrature
   cylinder}, plus the pure-outflow-row leg (the exact singular subspace:
   the old sweep mapped it to zero), plus the in-process mutation tooth
   (an emptied outflow selector reproduces the pre-fix annihilation).
   The transpose half:
   ``tests/gates/sn/operators/test_loss_transpose_solve.py::test_g3_full_field_solve_reciprocity``.
   The call-site conflations: the 2-D reflective trace-balance gate
   (``test_bc_extraction_2d.py::TestBoundaryResidual2DDrivesToZero``) and
   the Q/Σt component-iteration gate (``test_solver_components.py``).

   **Lesson.** An inverse operator's contract is the identity on the
   WHOLE space, not on the subspace physical data happens to span — and
   the round-trip gate ``A∘A⁻¹ ≡ I`` on a random full-space vector is
   cheap, total, and catches every partial-inverse class at once. Wire
   it the day the inverse is born, not the day a Krylov method wanders
   into the kernel. (And: a convergence-claim check that re-measures the honest
   equation residual converts a silent wrong-answer stall into a loud
   refusal — it is the reason this entry exists.) The root-fix corollary:
   the drop survived because callers CONFLATED roles — an iterate trace
   (state) cast raw into a source slot (given data) — and the correct
   projection (``prescribed_inflow``, outflow rows unrepresentable) already
   existed; a hand-rolled ``from_mesh(trace.values.copy())`` beside a
   Pattern-4 factory is the same smell as a hand-rolled loop beside an
   operator: the cast site is where role errors live, so spell role
   conversions through the typed factory, never through raw values.

.. error-entry:: ERR-072
   :title: SubgroupOfO3.SO2.is_invariant certifies a NON-SO(2)-invariant rule: the "representative orbit" of a CONTINUOUS group is four rotations {0°, 90°, 180°, 270°}, which generate only C_4, so every product quadrature with n_phi ≡ 0 (mod 4) passes


   **Date:** filed 2026-08-02 (pre-carve audit of
   ``orpheus/numerics/symmetry.py``, ahead of widening ``_orbit_closure`` to
   return its orbit permutation).
   **Module:** ``numerics`` (``symmetry.py:769-779`` the generator;
   ``:665-670`` the ``SO2`` dispatch; ``:672-675`` the ``O2`` dispatch, which
   inherits it).
   **Class:** Mode 12 (invariant-functional / designed-green) in its
   group-theoretic spelling — the *checked group* is a proper subgroup of
   the *claimed group*, so every measure in the gap is annihilated before
   any assertion sees it.

   **What it is.** ``_orbit_closure`` is a **generator-set** check: closure
   under every listed matrix implies closure under every product, i.e.
   under the group the listed set *generates*. That makes the strategy
   sound for ``C_n``, ``D_nh``, ``O_h``, ``I_h`` — each listed set generates its
   group. ``_so2_representatives()`` returns ``[rot_z(kπ/2) for k in
   range(4)]``; the first is the **identity** (a vacuous check) and the
   group generated is ``C_4``, not ``SO(2)``. Any ``C_4``-invariant rule
   therefore certifies as ``SO(2)``-invariant.

   **Measured.** ``Quadrature.product(n_mu=4, n_phi=8)``:
   ``SO2.is_invariant → True``, while closure under ``rot_z(22.5°)`` (half
   the azimuthal spacing) is ``False`` and closure under ``rot_z(1°)`` is
   ``False`` — the rule is exactly ``C_8``-invariant. Same ``True`` for
   ``n_phi ∈ {4, 8, 12, 16}``; ``False`` for ``n_phi ∈ {2, 3, 5, 6, 7}``, so
   the answer is a function of ``n_phi mod 4`` rather than of the rule's
   actual symmetry. The self-inconsistency is visible without any
   external reference: the (sound) ``C_n`` sibling correctly REJECTS
   ``Cn(16)`` on the same measure while ``SO2 ⊋ C_16`` is accepted —
   violating ``A ⊆ B`` ∧ ``B``-invariant ⟹ ``A``-invariant.

   **How it hid.** Three layers. (1) The docstring pre-authorises the
   gap — "*necessary but not sufficient* for general measures, but
   **sufficient by construction** for the rules ORPHEUS ships" — which is
   FALSE for the product family, one of the four rules shipped. A caveat
   that names the risk reads as if the risk had been assessed. (2) The
   only ``SO2`` test in the suite feeds a **1-D** measure, which takes the
   ``_check_invariance_1d`` short-circuit and never reaches the 3-D path:
   an instrumented whole-suite run measured ``_so2_representatives`` called
   **0 times across 182 tests**. (3) ``is_invariant`` returns a bare
   ``bool``, so a ``True`` from a ``C_4`` sample is indistinguishable from a
   ``True`` from the real group — the return type cannot carry the evidence
   that would expose it.

   **Which test catches it.** ⛔ This block read *"None today (the defect
   is filed, not yet fixed)"*, which was true when the entry was filed and
   is not true now. `[M]` 2026-09-01, three gates carry
   ``catches("ERR-072")`` in ``tests/gates/numerics/test_invariance_verdicts.py``
   (in ``tests/gates/geometry/test_symmetry.py`` until the 2026-10-25 re-filing of
   the measure claims; the four methods of
   ``TestR1AConnectedGroupIsDecidedByItsLieAlgebra``, which carry the same marker on
   ``IdentityComponent.fixes``, stay in geometry; since 2026-10-26 two of them build
   their product directions from ``roots_of_unity`` instead of a quadrature, so
   these rows ask no numerics verdict, though the file still imports
   ``orpheus.numerics`` for its ``SphericalHarmonicBasis`` row):
   ``test_no_discrete_cubature_is_so2_invariant`` (every shipped sphere
   rule must answer ``False``, because an off-axis orbit is a circle),
   ``test_so2_verdict_is_not_a_function_of_n_phi_mod_4`` (the signature
   itself: the verdict must be **constant** across
   ``n_phi ∈ {2,3,4,5,6,7,8,12,16}``, where the sampled criterion gave
   ``True`` at the multiples of 4), and
   ``test_icosahedral_vertex_set_is_not_so3_invariant``. The fix that made
   them green is the **exact** criterion: a finite point set is
   :math:`SO(2)`-closed iff every node lies ON the axis, which the last
   clause of this entry's Lesson had already stated.

   Since the 2026-10-26 re-pose, the four geometry methods ask
   ``IdentityComponent.fixes`` directly (``tests/gates/geometry/test_symmetry.py``
   names ``is_invariant_under`` 0 times, `[M]` 2026-10-26 ``grep``), so
   they no longer exercise the
   ``component.fixes`` clause of :meth:`DiscreteMeasure.is_invariant_under
   <orpheus.numerics.measure.DiscreteMeasure.is_invariant_under>`; that
   path's guard is the three numerics catchers just named. `[M]`
   2026-10-26, the qa review of the re-filing (arm
   ``drop_component_in_measure`` in
   ``scratch/layer_dag/refiling/specs_1b/qa_mesh-geom_probes/qa_arms.py``,
   the clause skipped): the re-posed geometry class stays green, and
   ``tests/gates/numerics/test_invariance_verdicts.py`` reads 20 failed,
   77 passed, the three catchers among the reds.

   ⭐ **The live defence, since 2026-09-03 (#434 R1), is one method.**
   That criterion is now spelled once, as :meth:`IdentityComponent.fixes
   <orpheus.geometry.symmetry.IdentityComponent.fixes>`: the condition
   :math:`Xp = 0` for every generator :math:`X` of the identity
   component and every node :math:`p`, which reads *"on the axis"* for a
   torus (:math:`|\hat a \times p| = 0` is the distance from the axis)
   and *"at the origin"* for :math:`SO(3)`. It replaced two helpers that
   spelled the two cases apart (``_is_axis_supported`` and
   ``_is_origin_supported``), and it is what the invariance kernel calls:
   the three gates named above are its witnesses, and `[M]` the shipped
   predicate is unchanged by the carve — **0 of 270** ``is_invariant``
   cells moved against a pinned pre-carve tree.

   ⭐ **The kernel that calls it moved house on 2026-09-03 (#434 R2), and
   the defence is again unchanged.** It now lives in
   ``orpheus.numerics.invariance`` — a module below ``measure``, so
   ``symmetry`` reaches no package but ``geometry.transformation`` (and
   its own numpy-only ``roots_of_unity``) — and the
   verb is :meth:`DiscreteMeasure.is_invariant_under
   <orpheus.numerics.measure.DiscreteMeasure.is_invariant_under>`;
   ``SubgroupOfO3.is_invariant`` is deleted, with no façade
   (:ref:`discrete-measure-invariance-module`). Two of that carve's three
   deletions are worth reading against **this** entry, because both are
   the *shape* it warns about and neither is an instance of it. (a) The
   ``G ⊆ H ⟹ True`` short circuit went, and it could go because the
   closure re-proves it: `[M]` it would have fired on **28** (rule ×
   group) rows with **0** disagreements. (b) The normaliser check did
   **not** go, and the asymmetry is exactly ERR-072's: for a finite
   :math:`G` the closure's per-motion guard re-proves normalisation,
   because the representatives it iterates ARE the elements — but for a
   CONTINUOUS :math:`G` they cover only the components, so deleting the
   check would certify :math:`G` from a finite sample of it, which is
   this entry's own defect one predicate over.

   ⭐ **Re-scoped 2026-09-01 (tracker 2.4 of #429), and the re-scoping is
   ``vv-principles`` #13's finite-roster corollary applied to the gates
   themselves.** The axial rotation group became ``SO2(axis)``, so
   ``test_no_discrete_cubature_is_so2_invariant`` now loops over **all
   three axes** per rule rather than the one the retired member happened
   to be realized about. That matters for this entry specifically: the
   defect was a criterion answering about :math:`z` regardless of what was
   asked, and a single-axis gate is the shape that cannot see it.

   The gate that catches it *by construction* remains the **compatibility
   law** — for every asserted lattice edge ``A ⊆ B`` and every measure
   ``m``, ``m.is_invariant_under(B) ⟹ m.is_invariant_under(A)`` (spelled
   ``B.is_invariant(m) ⟹ A.is_invariant(m)`` until #434 R2) — which flagged 68
   violations on 11 measures × 19 groups in one loop when this entry was
   filed, of which 48 trace here. `[M]` re-run 2026-09-01 over 15 groups ×
   6 fixtures (including two polar marginals declared about *different*
   axes): **0 violations over 342 (edge × fixture) pairs**; `[M]` re-run
   2026-09-02 with the three axial STABILISERS :math:`O(2)_a` added
   (#432), 18 groups × the same 6 fixtures, **57 → 75 edges** and **0
   violations over 450 pairs**, with the 15-group control reproducing
   342/0 in the same script; `[M]` re-run again 2026-09-02 after #429
   tracker 2.2b moved the invariance question onto the orbit space,
   **0 violations at both denominators, unchanged**. The companion
   was a return-shape change: once ``_orbit_closure`` returns its
   per-operator permutations, ``len(perms) == 4`` for a group of infinite
   order is visibly wrong.

   ⭐ **2026-09-02 — the same mechanism recurs in a NEW predicate, and
   this time it was caught at design time.** #429 tracker 2.2b needed a
   second question about a continuous group: does :math:`G` NORMALISE
   :math:`H`, i.e. does it act on the orbit space :math:`M/H` at all?
   The tempting implementation is the one this entry indicts — sample
   :math:`G` and conjugate. `[M]` 2026-09-02, over eight
   :math:`(G, H)` pairs with :math:`G` continuous, the four-right-angle
   sample :math:`\{0, \pi/2, \pi, 3\pi/2\}` answers ``True`` on **2 of
   8** where the exact criterion answers ``False``:
   :math:`(SO(2)_x, D_{2h})` and :math:`(SO(2)_z, D_{2h})`, because the
   quarter turns permute :math:`\{\sigma_y, \sigma_z\}` and land back
   inside :math:`D_{2h}` while a generic angle does not — the same
   ``n mod 4`` signature, one predicate over. The shipped answer is
   exact instead: conjugation by a CONNECTED group is continuous, hence
   constant into a finite group, so the identity component is decided
   through its **Lie algebra** and the finitely many coset
   representatives are asked one by one. `[M]` a ten-angle
   incommensurate sample agrees with the exact criterion on **8 of 8**
   pairs, which is the positive control that a ``False`` is a refusal
   rather than a broken filter. See
   :ref:`manifold-normaliser-sampling-control`.

   ⭐ **2026-09-03 (#434 R1) — five per-family arms became ONE body, and
   the defence is unchanged.** This paragraph named
   ``symmetry._identity_component_normalises``, a five-arm dispatch of
   which `[M]` one arm was invoked exactly ONCE across 670 tests.
   :meth:`IdentityComponent.normalises
   <orpheus.geometry.symmetry.IdentityComponent.normalises>` replaces
   it with the criterion :math:`[X, \mathfrak h] \subseteq \mathfrak h`
   and :math:`X - \mathrm{Ad}_s X \in \mathfrak h` for every generator
   :math:`X` and every coset representative :math:`s` of :math:`H`,
   carried with its proof at
   :ref:`manifold-normaliser-lie-criterion-section`. On a finite
   :math:`H` that expression **is** the commutator against
   :math:`[\hat e_a]_\times`, so the retired arm's answer was right;
   what it was not is *derived* — and four of its five branches had no
   witness that could have said otherwise, which is
   ``vv-principles`` #17's multi-arm granularity trap in production
   code rather than in a gate. `[M]` the two implementations agree on
   **729 of 729** ordered pairs over the 27 shipped spellings, and the
   2-of-8 over-certification above re-measures unchanged.

   **Lesson.** A finite "representative orbit" certifies **only the group
   the sample generates** — compute that group and compare it to the
   claimed one, never sample-and-hope. For a CONTINUOUS group the honest
   discrete statement is usually a different predicate entirely: a finite
   node set on ``S²`` is ``SO(2)``-invariant iff every node lies on the axis
   (an off-axis orbit is a circle), so the correct answer is ``False`` for
   every genuine ``S²`` rule and the ``invariance_group=SO2`` tags then
   carried by the product/GL rules were a claim about the **continuum
   measure being discretised**, not about the discrete measure. Two
   different claims must not share a predicate name.
   → ``numerical-bug-signatures`` Signature 4 (a quadrature-dependent
   constant baked into a check) in its group-theoretic form.

   ⭐ **Two later corrections to this Lesson's own vocabulary, each
   dated, and each forced by shipping a further wrong answer.**

   1. **2026-08-03** — the ``invariance_group=SO2`` tags this paragraph
      names were **retired**. The spent group moved off the invariance
      tag (a claim about node-set *closure*) and onto the geometry
      table's spent slot (a claim about the *reduction*), which is where
      the two-claims-one-name split is actually resolved. ⚠ That slot
      was called ``continuous_isotropy`` until #434 R3 renamed it
      ``spent`` on 2026-09-03, when the ledger grew a third entry —
      and the split this bullet celebrates turned out to be
      **incomplete** in exactly this entry's own shape: the OTHER slot
      was carrying two claims under one name, which is ERR-081.
   2. **2026-09-01 (tracker 2.4 of #429)** — *"every node lies on the
      axis"* was itself under-specified, because **which** axis is not a
      convention in this tree: `[M]` ``_evaluate_real_sh`` takes
      ``cos θ = mu_x`` while every product rule's polar factor is
      :math:`\mu_z`, and one Gauss–Legendre rule serves both. The
      predicate is now :math:`\rho_a \le \texttt{atol}` for a **named**
      ``a``, carried by ``SubgroupOfO3.SO2(axis)``.
   3. **2026-09-02 (#432)** — the same exact predicate answers for the
      axis's full **stabiliser** ``SubgroupOfO3.O2(axis)``, and adds no
      second condition: axis support is already forced by the rotation
      half, and a point *on* the axis is fixed by every vertical mirror.
      ⚠ It therefore does NOT ask for :math:`\mu \to -\mu` symmetry —
      `[M]` an asymmetric :math:`\mu`-set on the :math:`x`-axis is
      :math:`O(2)_x`-invariant and **not** :math:`\sigma_x`-invariant.
      The sampling hazard this entry is about is unchanged and doubles:
      ``O2(a).generic_images`` must reach BOTH components, so `[M]` it
      returns **12** images to ``SO2(a)``'s **6**
      (:ref:`manifold-orbit-space-stabiliser`).

   ⭐ The measured symptom of the *unnamed* version is the sharpest
   restatement of this entry's own lesson, one level up: `[M]` the
   retired ``hypot(x, y)`` criterion returns **False** on the slab's own
   polar marginal — the one shipped rule whose orbit space *is*
   :math:`S^2/O(2)_x` — because it asks about :math:`z` while the nodes
   sit on :math:`x`. The 2026-08-02 fix replaced a *sampled* predicate
   with an *exact* one; it did not notice that the exact one still named
   the wrong axis. ⟹ **making a predicate exact does not make it the
   right predicate.** See :ref:`manifold-so2-axis-is-a-parameter`.

.. error-entry:: ERR-073
   :title: _orbit_closure documents "find a permutation π such that M(nodes)_i = nodes_{π(i)}" but only ever finds SOME same-weight partner per node: the map is never checked for injectivity, so duplicating one node of an O_h-invariant rule yields a measure with M#µ ≠ µ that certifies invariant


   **Date:** filed 2026-08-02 (same pre-carve audit as ERR-072).
   **Module:** ``numerics`` (``orpheus/numerics/symmetry.py:904-954``;
   the same defect in ``_is_reflection_invariant_1d:619-648``).
   ⭐ **The guard's home since 2026-09-03 (#434 R2) is**
   ``orpheus.numerics.invariance._orbit_closure``, and the move made
   the "one closure" claim structural rather than asserted: `[M]` that
   function has exactly **one** call site tree-wide, and its
   ``images_of`` argument — the induced action on the orbit space — is
   now REQUIRED rather than defaulting to the ambient action, so no
   caller can reach a second matching path
   (:ref:`discrete-measure-invariance-one-closure`).
   **Class:** Mode 12 — the measured functional ("does every image have a
   same-weight partner?") has the many-to-one maps inside its invariance
   group, so the multiplicity error is annihilated exactly, at every
   tolerance, on every input.

   **What it is.** Invariance is ``M#µ = µ`` as **measures**. The loop
   computes, for each ``i``, some ``j`` with ``‖nodes[j] − M·nodes[i]‖ ≤
   100·atol`` and ``|w_j − w_i| ≤ atol``, and never asserts that ``i ↦ j`` is
   injective (hence, on an equal-size set, bijective). A many-to-one
   match satisfies every assertion in the body while certifying a measure
   whose pushforward carries different **multiplicities**.

   **Measured.** Take ``level_symmetric(sn_order=4)`` (24 nodes, genuinely
   ``O_h``-invariant) and append an **exact duplicate** of node 0 (25
   nodes, total mass 12.566 → 13.090). ``is_invariant(O_h)`` returns
   ``True``. The match map is non-injective for **48 of 48** operators (24
   distinct targets from 25 sources). The measure is demonstrably not
   invariant: for the first non-identity ``M``, ``mass at p0 in µ = 1.0472``
   vs ``mass at p0 in M#µ = 0.5236`` — a factor of two. **No tolerance
   games are involved**: the duplicate is bit-identical, so no loosening
   of ``atol`` could rescue the check.

   **How it hid.** The docstring asserts the strong claim ("find a
   permutation π") while the body implements the weak one, and the
   ``-> bool`` return makes the two indistinguishable to every caller and
   every test. No test in the suite builds a duplicated-node measure —
   the negative cases are a 2-point asymmetric set and a Lebedev-vs-``I_h``
   rejection, both of which fail on **partner absence**, never on
   **multiplicity**. The bug is also invisible to the four shipped rules,
   which are honest permutations: adding the injectivity check leaves
   ``lebedev(7/17/23)``, ``LS(2/4/6/8)`` and ``product(4,8)`` all ``True``, so
   the fix costs nothing and buys nothing *until* a caller consumes the
   permutation — which is exactly what the pending carve does.

   **Which test catches it.** ⛔ This block read *"None today"*, which was
   true when the entry was filed and is not true now. `[M]` 2026-10-26, two
   gates carry ``catches("ERR-073")``:
   ``tests/gates/numerics/test_invariance_verdicts.py::test_duplicated_node_breaks_oh_invariance``
   (the duplicate construction above on ``level_symmetric(sn_order=4)``: the
   invariance verdict must reject it, with the mass at ``p0`` and at its
   mirror image as the independent ground truth) and
   ``tests/gates/geometry/test_transformation.py::test_o4_a_duplicated_point_is_refused_and_guard_two_is_the_one_that_fires``
   (a duplicated cube vertex, with guard isolation: the bijection guard, not
   the partner guard, is the one that refuses). The guard itself now lives in
   :func:`~orpheus.geometry.transformation.permutation_between`, which RETURNS the
   permutation (the method ``RigidMotion.permutes``, retired to the test side on
   2026-11-20, called it) (``None`` when the match is not a bijection), so the
   ``-> bool`` that hid the defect is gone from the primitive; the measure's
   verdict, :meth:`DiscreteMeasure.is_invariant_under
   <orpheus.numerics.measure.DiscreteMeasure.is_invariant_under>`, composes
   it. The ``_orbit_closure`` home named above (2026-09-03) has since been
   retired.

   **Lesson.** "Every image has a matching partner" is **not** "the map
   is a bijection" — the second is what invariance means, the first is
   what a nearest-neighbour loop computes, and on a ``-> bool`` return they
   are the same green. Whenever a docstring names a **structure**
   (permutation, bijection, isomorphism, partition) that the body only
   *implies*, either assert the structure or weaken the docstring; and
   prefer **returning the structure** over returning a bit about it,
   because a returned permutation makes its own bijectivity assertable
   while a ``bool`` makes it unfalsifiable. (Corollary for orbifold /
   stabiliser work: the fixed-point set that makes a node *singular* is
   ``{i : perm[i] == i}`` — derivable from the returned permutation and
   underivable from the ``bool``, so the structure was load-bearing all
   along.)

.. error-entry:: ERR-074
   :title: _find_reflections computed a reflection partner map by bare argmin and never checked that the reflection PERMUTES the nodes: on an odd-n_φ product rule the stored σ_x map was wrong by 0.58 in the direction cosines and was still an involution, so the one committed check passed on it, and that map feeds the cylindrical r = 0 pole continuation


   **Date:** filed 2026-08-02 (quadrature-machinery campaign, Q5.0.1 —
   found while establishing the fold's preconditions, not by a failing test).

   **Where:** ``orpheus/numerics/quadrature/directional.py::_find_reflections``
   (retired at ``a7695148``), consumed via ``Quadrature.reflection_index`` by
   ``orpheus/sn/loss_representation/__init__.py`` (the ``r = 0`` pole seed) and
   by the specular / reflective BC realizers.

   **The bug.** The partner map was


   .. code-block:: text

      ref[i] = np.argmin( ||R x_i - x_k||²  over k )


   with **no distance threshold, no injectivity check, and no weight
   comparison**. It therefore *asserted* a structure — "these are the
   reflection partners" — that it never verified. On a node set the
   reflection does not preserve, ``argmin`` still returns an index: the
   nearest node to a point which is **not in the set at all**.

   **Why it was reachable.** A product rule's mirror planes sit at
   ``kπ/n_φ``. ``σ_x`` is ``φ → π − φ``, i.e. a plane at ``π/2``, which needs
   ``k = n_φ/2`` — an **integer only for even ``n_φ``**. So every odd-``n_φ``
   product rule is *not* ``σ_x``-closed. ``[M]`` at ``n_φ = 5 / 7 / 9`` the
   stored axis-0 map was wrong by **0.58 / 0.42 / 0.33** in the direction
   cosines. (``σ_y`` is the ``k = 0`` plane and survives at every ``n_φ``,
   which is why the azimuthal fold is unconditional while the centreline
   map is not.)

   **Why nothing caught it — the load-bearing part.** The only committed
   check was ``test_q4_2_reflection_is_an_involution``, asserting
   ``ref[ref[i]] == i``. ``[M]`` **the garbage map satisfies it.** A
   nearest-neighbour match on a nearly-mirror-symmetric set produces a
   self-consistent pairing, so the map is a genuine involution that is
   simply not *the reflection*. The test also ran only on even-``n_φ``
   products, where the map is correct anyway — so it was doubly blind.

   This is the **same failure mode as ERR-042**, one layer down.
   ``orpheus/geometry/boundary/_specular.py`` had already ratified the
   lesson for specular BC pairings: it requires **three** independent
   checks (involution, measure preservation, inflow→outflow) *because each
   passes a table the other two reject*, and its own prose says "the
   involution does not [catch it] (it can still be its own inverse)". The
   quadrature layer carried **none** of the three.

   **Which test catches it.** ``tests/gates/numerics/test_quadrature_directional.py``:
   ``test_q4_5_every_stored_partner_map_really_is_its_reflection`` (all three
   checks on every stored map), ``test_q4_7_odd_n_phi_product_has_NO_x_reflection``
   (the axis is absent and the call raises), and
   ``test_q4_8_certification_drops_an_axis_when_closure_actually_breaks`` (a
   perturbed node must drop its axis). Teeth proven by monkeypatching back to
   the legacy body: **6 red**, with a positive control confirming the mutation
   bit first.

   ⚠ **A gate-design trap this exposed, worth more than the bug.** With only
   **even-``n_φ``** rules in its parametrization, the new three-check gate stayed
   **GREEN** under the legacy body — every map it inspected happened to be
   correct. A gate over "all the rules we ship" is *not* a gate over "the cases
   that can break"; the discriminating parameter has to be in the list on
   purpose. The odd rows are what give it teeth.

   **The fix, and why it cost nothing.** ``_orbit_closure`` (in
   ``symmetry`` when this was written, in
   ``orpheus.numerics.invariance`` since #434 R2, 2026-09-03) already
   computes the permutation while proving closure, and already requires a
   **bijection** with matched positions *and* equal weights (that requirement
   is ERR-073's fix). So routing the partner map through it supplies all three
   checks for free, and the permutation it returns **is** the partner map. An
   axis the measure is not closed under is now omitted, so ``reflection_index``
   raises rather than returning a wrong answer.

   **Lesson.** A map named for a *group action* ("reflection partners",
   "rotation index", "octant image") is a claim that some ``g ∈ G`` **permutes**
   the set. Nearest-neighbour matching computes a map; it does not compute that
   claim, and the two are indistinguishable on the sets where the claim happens
   to hold. Verify the action, or do not name the map after it. And note the
   asymmetry that made this survive: an **involution check is cheap and
   reassuring and nearly worthless here** — the wrong map was self-inverse. The
   check that bites is the one against the *definition* (``R x_i == x_{ref[i]}``),
   which is exactly the check nobody writes because it looks tautological.

   Cross-refs: **ERR-042** (the same failure for specular BC pairings, one layer
   up, already carrying the three-check discipline), **ERR-073** (the bijection
   requirement in ``_orbit_closure`` that this fix consumes), **ERR-072** (the
   sibling "a certification claimed and never computed" in the same module).

.. error-entry:: ERR-075
   :title: the SN realizer returned an AFFINE operator for prescribed inflow and withheld the BlockRole.BOUNDARY stamp on the reasoning that the stamp's absence fenced it out of the B block: SNBoundaryOperator._face_laws never filtered on the stamp, so the source was delivered through −B as well as through q_∂ — a 2× inflow on source iteration and a hard ConvergenceClaimError on Krylov, both invisible because the law is not a registered BC kind and no test ran a full solve with a DECLARED law


   **Date:** filed 2026-08-05 (affine-boundary-source campaign, P3 — found by
   asking ``B.apply(0)`` while auditing a *different* claim, not by a failing test).

   **Where:** ``orpheus/sn/boundary/realizer.py`` (the ``PrescribedInflow`` arm, retired with the law family in the
   wave-2 carve) and ``orpheus/sn/boundary/angular.py::IncomingSourceOperator`` (retired at P3);
   the un-filtering consumer was ``SNBoundaryOperator._face_laws``, a method of
   ``orpheus/sn/operators/boundary.py`` that no longer exists.

   **The bug.** The affine boundary law is ``γ₋ψ = L γ₊ψ + q``. The realizer tier's
   contract is to realize ``L``. For prescribed inflow ``L = 0`` and the whole content
   is ``q`` — but the arm returned an operator whose ``apply`` **ignored its input and
   returned ``q``**:


   .. code-block:: python

      def apply(self, psi_out):
          return self.source.evaluate((self.n_inflow,) + psi_out.shape[1:])


   That is an affine map declared as a ``LinearOperator``. ``[M]`` at ``q = 2.5``:
   ``A(0) = 2.5`` and ``A(2x) − 2A(x) = 2.5``.

   **The load-bearing error is not the affine operator — it is the FENCE ARGUMENT.**
   Three docstrings (``numerics/operator.py``, ``geometry/boundary/_realizer.py``,
   ``geometry/boundary/_bound_compat.py``) stated as the design of record that the
   rank-0 affine source "is deliberately NOT stamped ``BlockRole.BOUNDARY`` — it is
   the boundary *source* ``q.boundary``, not a linear boundary operator ``B``", and the
   campaign plan drew the conclusion that it therefore could not reach ``B``. It
   could. ``_face_laws`` is:


   .. code-block:: text

      return {face: self.sn_mesh.bc[face]
              for face in self.sn_mesh.angular_trace.layout.blocks}


   — every face, no ``block_role`` test anywhere. ``SNBoundaryOperator`` carries the
   stamp *itself* and applies all of its face laws, so an unstamped leaf is not
   excluded from anything. **The stamp is a classification consumers may query; it
   was never a gate.**

   **Measured consequences** (heterogeneous 2-group scattering slab, GL-8, identical
   composite bulk on every leg; ``γ₋(xmin)`` read off the converged answer, 12 dp):


   .. list-table::
      :header-rows: 1

      * - configuration
        - SI
        - Krylov
      * - declared inflow, both channels live
        - ``5.000000000000``
        - ⛔ raises
      * - declared inflow, source channel disabled
        - ``2.500000000000``
        - ⛔ raises
      * - vacuum mesh + hand-supplied ``q_∂``
        - ``2.500000000000``
        - ``2.500000000000``
      * - vacuum control
        - ``0.000000000000``
        - ``0.000000000000``


   ``|φ_double − φ_vac| / |φ_single − φ_vac| = 2.000000`` exactly. On Krylov it is
   worse and older: an affine ``A(x) = A_lin(x) − c`` breaks the Arnoldi relation
   ``A V_k = V_{k+1} H_k``, so GMRES's tracked residual is meaningless and
   ``_check_convergence_claim`` raises ``‖Aψ − q‖/‖q‖ = 1.718``. That path had been
   UNUSABLE with a declared prescribed inflow since long before the source channel
   existed.

   **Why it survived.** One real fence, misread as two. ``prescribed_inflow`` is not a
   registered ``BC`` kind (``sn/problem.py``, #189; the ``BC`` registry retired in the wave-2 carve), so no production driver
   could install the law and only tests construct it — and **no test ran a full solve
   with a declared law.** The gates that existed stopped at
   ``_build_fixed_source_rhs``: they correctly verified the RHS receives ``q`` and were
   structurally blind to ``B`` also delivering it. This is ``verification-user-path``
   (``docs/theory/verification/principles.rst``) failing one commit after that
   doctrine landed — the gates travelled part of the user's path and stopped short
   of the solve.

   **The catchers.** **Six** ``catches("ERR-075")`` test functions across **three**
   tiers — solve, operator, and MMS — collecting **eight** rows (the two
   solve-tier functions are each parametrized over both inner solvers).

   Five of the six were mutation-verified against the EXACT documented bug: a
   pytest plugin that wraps the realizer's prescribed arm so it returns
   ``apply(x) = 0·x + 2.5`` (reproducing the recorded ``|B(0)| = 2.5``) reddens
   **19 of 69** rows over the battery's three modules, and all six of those rows
   are among them. ⚠ The sixth —
   ``tests/gates/sn/verification/analytical/test_mms_declared_inflow.py::
   test_the_declared_manufactured_trace_holds_on_the_answer`` (campaign phase P4) —
   is **outside the battery's module set** and is therefore claimed on its own
   construction, not on a measured red. Re-run the battery over four modules before
   citing it as mutation-verified.

   *Keystone (solve tier).* ``tests/gates/sn/solve/test_declared_inflow_reaches_the_rhs.py::
   test_the_declared_boundary_law_holds_on_the_answer[source_iteration|krylov]`` —
   asserts ``γ₋ψ|_f == q_f`` on the converged answer. The boundary condition is a
   DEFINITION, so the gate needs no reference solver and no discretization
   assumption, and it separates the three outcomes exactly
   (``5.0`` / ``2.5`` / ``0.0``). Exactness is path-dependent and measured: SI copies the
   source into the slot (bit-exact); Krylov reaches the trace through its iterate
   (18 ULP at 2.5, gated by ``assert_array_almost_equal_nulp(nulp=64)`` — a ULP budget
   rather than an ``rtol``, so it cannot quietly widen into the 1×/2× gap).

   *Operator tier (added by campaign phase P5, 2026-08-06)* —
   ``tests/gates/sn/operators/test_declared_law_is_linear.py``, on a het-2G GL-8 slab
   declaring the prescribed inflow (``PrescribedInflow`` when the row was written, ``WallCondition.uniform`` now) at
   ``xmin`` and **reflective** at ``xmax`` (the partner
   is load-bearing: on an all-prescribed mesh ``B`` is identically the zero morphism
   and every linearity row is a Mode-8 tautology — measured ``|B(x)|_inf = 0.0``
   exactly there).

   * ``test_an_all_prescribed_mesh_makes_B_the_zero_morphism`` — the module's own
     PREMISE, committed rather than left as prose. On the all-prescribed het-2G
     slab both blocks read exactly ``0.0`` and ``B.is_adjointable is True``. It exists
     because the failure is a JOINT one no single module sees: a re-armed
     prescribed face would give the P4 MMS back its double delivery *and* falsify
     the operator-tier module's stated reason for using a different fixture, while
     that module — which deliberately avoids the MMS fixture — stayed green.
   * ``test_B_vanishes_at_zero`` — ``B(0) = 0``. Reads the affine term *directly*,
     where the keystone reads it only through a converged solve. **The cheapest
     catcher in the tree**: operator tier, no solve, no iteration budget, the whole
     module in **0.7 s**. This is the row to re-run first on any realizer edit.
   * ``test_the_full_matvec_vanishes_at_zero`` — ``A(0) = 0`` for
     ``A = (L+C) − S − B`` off ``build_within_group_system``. Adds the *composition*:
     a leaf's affineness only becomes the solver's problem through ``OperatorSum``,
     and this is the algebraic precondition for GMRES being applicable at all
     (an affine ``A`` breaks Arnoldi's ``A V_k = V_{k+1} H_k``, which is why the bug
     raised ``ConvergenceClaimError`` at ``‖Aψ − q‖/‖q‖ = 1.718`` rather than
     returning a wrong answer).
   * ``test_declaring_prescribed_moves_q_and_leaves_the_operator_untouched`` — the
     campaign theorem at the assembled tier: prescribed and vacuum give
     **bit-identical** ``B`` *and* ``A`` (``|Δ|_inf = 0.0`` at ``|A(ψ)|_inf = 42.685``)
     while ``q_∂`` reads ``2.5`` against vacuum's ``0.0``. Both halves are required —
     without the source half, a channel that dropped the declaration entirely
     satisfies the first perfectly, which is the campaign's own pre-P2′ state.

   **⚠ The honest limit — the shape rows are blind to ``L := Identity``.** The
   realizer arm could return a *perfectly linear* wrong operator (identity instead
   of the zero morphism) and ``B(0) = 0``, homogeneity, ``A(0) = 0`` and every
   base-point row stay **green** by construction. Measured: that mutation reddens
   only **6 of 69** rows — the all-prescribed premise row, the fixture's activation
   guard, the theorem row above (which sees it because prescribed then differs from
   vacuum), the two keystone rows, and
   ``test_the_two_user_paths_reach_the_same_fixed_point`` in the keystone's module.
   **That is why the solve-tier keystone stays the keystone**: it pins the *value*
   the law must deliver, where the operator-tier rows pin the *shape* the operator
   must have. Cite the operator-tier rows for the affine regression and the fast
   feedback loop; cite the keystone for the law.

   **⭐ The generalizable lesson — a "it is fenced, so it cannot happen" argument is
   a claim about a CONSUMER and must be measured at the consumer.** Both fences here
   were read off the PRODUCER: the realizer returns an unstamped operator, the ``BC``
   registry had no key. One of those (the registry) happened to be a genuine
   consumer-side fact. The other was an *inference* about what ``SNBoundaryOperator``
   would do with an unstamped leaf, and the code it was an inference about is
   fourteen lines long and was never opened. The check costs one line —
   ``B.apply(zero)`` — and a linear operator's answer is ``0`` by definition, so the
   probe needs no oracle. **Whenever a design note says "X is excluded because it
   lacks Y", grep for who reads Y.** If nobody does, X is not excluded; and the
   absent-``Y`` note will read, to every later reader, exactly like a safety argument.

   **⭐ Mutation-classification corollary (anti-pattern #18, measured here).** The
   obvious mutation — reinstate the affine operator — reddened 17 gates, but it
   breaks LINEARITY, so most of those reds see the broken law rather than the
   delivery count and must not be credited. The in-class mutations are ``q → 2q`` in
   the source channel (6 reds) and ``L := IdentityOperator`` (10 reds), both perfectly
   linear. The second is the discriminator: ``B(0) == 0`` still HOLDS under it, so a
   leaf-linearity gate is blind and only the converged-trace gate bites. A
   superposition gate ("φ is affine in ``q``") is a *provable* non-catcher — a doubled
   delivery is ``q → 2q``, which is still exactly affine in ``q`` (Mode 12).

   Cross-refs: **ERR-069** (the sibling prescribed-inflow delivery bug — the d3
   corner datum went silently zero, and also survived because it was verified only
   on the regimes where the missing arm is accidentally exact), **ERR-068** (the same
   ``B_a`` block, a transpose-side projection error that rode fixtures where two
   spellings coincide), **ERR-047** (the ``q ∈ Γ₋`` contract this campaign's source
   channel now carries), **ERR-063** (a "this change is inert" claim that held for
   the contract it was proven against and failed for a second consumer).

.. error-entry:: ERR-076
   :title: TensorProductOperator derived NO spaces from its factors, so (K_ω ⊗ I).H silently degraded from the partial-current Hilbert adjoint to the Euclidean transpose: 87 % relative error on the realized white boundary law, and exactly 0.0 on the specular mirror whose metric cancels — so the reflective fixture certifies the Lambertian defect


   **Date:** filed 2026-08-06 (campaign G6.3 step 8.0 — found by asking "what does
   binding this CHANGE?" about a step the plan had scoped as pure plumbing).

   **Where:** ``orpheus/numerics/operator.py::TensorProductOperator`` (no
   ``domain``/``codomain``, inheriting the base's ``None``) and
   ``SumOfTensorProductsOperator`` (the same). The consumer that turns the absence
   into a numerical difference is ``AdjointOperator.apply``.

   **The bug.** ``AdjointOperator.apply`` BRANCHES on the spaces:


   .. code-block:: python

      z = inner_codomain.apply_metric(y) if inner_codomain is not None else y
      result = self.inner.apply_transpose(z)
      if inner_domain is not None:
          result = inner_domain.apply_inverse_metric(result)


   So an unbound operator's ``.H`` is not a *weaker* adjoint — it is a **different
   operator**, the unweighted transpose, produced with no error and no warning.
   Every SN boundary law realizes to ``K_ω ⊗ IdentityOperator()``; the ordinate
   factor was bound ``Γ₊(f) → Γ₋(f)`` at G6.3 step 5, and the ``⊗ I`` wrapper dropped
   it. ``[M]`` on a 3-group ``gauss_legendre(8)`` face:


   .. list-table::
      :header-rows: 1

      * - realized law
        - ‖unbound ``.H`` − bound ``.H``‖ / ‖bound‖
      * - specular (reflective)
        - **0.0** (bit-identical)
      * - Lambertian (white)
        - **0.866**


   **Why no test caught it, and it is a Mode-12 stabiliser, not a coverage gap.**
   The mirror's metric cancels *exactly*: ``G_{Γ₋} = G_{Γ₊}∘π`` bit-exactly, because
   a reflection permutes the ordinates and preserves ``|Ω·n|·w_n``. So on the
   specular arm the weighted and unweighted adjoints are the same array, and any
   fixture built from a reflective face confirms the weighted adjoint law while
   being blind to whether the metric was applied at all. The suite's binding
   coverage was concentrated exactly there — the step-5 gates are a specular deck
   chain. The Lambertian's own factored gates (``test_lambertian_factored.py``) DO
   test the weighted law, but on the **chain** (``B @ C``), which was bound; the
   ``⊗ I`` wrapper the realizer puts around it is what dropped the binding, and no
   gate asked the realizer's OUTPUT.

   **The second, structural half.** The composability check
   ``A.domain == B.codomain`` skips whenever either side is ``None``, so a dropped
   binding also disables the very refusal the binding exists to produce. ``[M]``
   4941 bindings across the suite, **zero** failures — a green that means nothing.

   **Fix.** The commutative composites (``+``, ``⊗``) resolve their spaces by
   **agreement** — one shared law, ``_agreed_space``: every operand that declares a
   space must declare the same one, silence contributes nothing, disagreement
   raises. Position-based resolution (correct for the non-commutative ``A @ B``) is
   *structurally* wrong here: it would give an order-independent operator
   order-dependent spaces.

   **Catches / gates.** ``TestTensorProductSpaces``,
   ``TestSumOfTensorProductsSpaces`` (``tests/gates/numerics/test_tensor_product_operator.py``)
   and ``TestTheRealizedLawIsMETRICCorrect``
   (``tests/gates/sn/operators/test_sn_boundary_realizer.py``) — the latter parametrizes
   BOTH laws and carries a discrimination row asserting the Lambertian fixture can
   still tell a weighted adjoint from a bare one, plus a negative row pinning the
   specular coincidence as the documented blind case rather than a property of
   boundary operators. ``[M]`` mutation battery on a 199-test slice: dropping the
   derivation reddens **18**, swapping ``domain``↔``codomain`` **8**, the position
   rule **7**, removing the refusal exactly the **3** refusal gates.

   **Family.** **ERR-063** (a "this change is inert" claim true for the one
   contract it was proven against and false for a second consumer — same shape,
   one tier up: here the inert claim was true of the *composability check* and
   false of the *adjoint*), **ERR-067** (a metric that no eigenvalue gate can see),
   **ERR-051** (a contract-validation method whose sole fixture was built so the
   wrong invariant passed). The generalisation is ``vv-principles`` anti-pattern
   **#12** plus a new plan-side clause (``plan-authoring`` §8): *a field a consumer
   branches on is an INPUT, not metadata.*

.. error-entry:: ERR-077
   :title: relocating to_local from the restriction operator to the half-trace space (G6.5) turned an implicitly-closed membership check into TWO arrays cross-checked only by EXTENT: a hand-built method space whose outflow_indices diverge from the trace's declared ordinate_indices was ACCEPTED by the deck kernel, which emitted local_perm = [0, 1, 2, 3] against a gather row order the restriction never produces, where the pre-G6.5 operator-side to_local refused with the crossed-set message


   - **Where**: ``orpheus/numerics/elementary_operators.py`` (``TraceRestrictionOperator._check_codomain_rows``) ×
     ``orpheus/sn/boundary/realizer.py`` (``_deck_kernel`` post-``0d99140c``; ``_deck_kernel`` retired with the
     isinstance ladder in the wave-2 carve, one body per builder).
   - **Class**: guard DEMOTION by relocation — the moved function's precondition
     (membership over the GATHER's own rows) was satisfied *by construction* at the old
     host and became a separate, uncheckable-at-the-call-site fact at the new one. The
     sibling of the rewire-demotion (a re-pointed comparison silently weakening its claim
     class), at the guard tier.
   - **Found by**: qa's adversarial review of the G6.5 carve (dimension "F2"), 2026-08-07,
     by hand-building the divergent pair the extent guard cannot see. Not reachable from
     the canonical ``SNMethodSpace.for_face(trace=...)`` path (both arrays derive from one
     trace computation — measured equal on every canonical build); reachable from the
     hand-built method space ``realizer.py`` explicitly supports.
   - **Compounding**: the one gate that LOOKED like a cross-check
     (``test_deck_kernel.py::test_the_LOCAL_remap_is_not_arange``) round-trips through the
     same array (``searchsorted(sort(idx), idx[perm])`` returns ``perm`` for ANY perm) — a
     self-referential reference (the L11/ERR-051 family).
   - **Fix**: ``_check_codomain_rows`` compares ``indices`` elementwise against the rows a bound codomain's angular axis declares
     (``codomain.axis("angular").restriction``; a codomain with no restricted angular axis is
     checked by its extent alone, in ``_checked_space``) and the restriction's parent digest against the domain's angular axis — one place, every call site. The parent
     comparison reads the angular axis alone, so it detects a view cut from ANOTHER ANGULAR AXIS (another rule, another cosine weighting), not a view of
     another face whose angular axis is equal (the slab's ``xmin`` and ``xmax``): that pair is refused by ``TraceRestrictionOperator.onto``, which compares the
     whole summand. Gated, each row by its own comparison, by
     ``tests/gates/cross_method/w1/test_trace_restriction_laws.py::test_the_index_constructor_refuses_a_gather_whose_rows_differ_from_the_codomains_in_one_row`` (the rows),
     ``...::test_the_index_constructor_refuses_a_codomain_view_of_another_face`` (the rows of another face's view, refused by the rows comparison),
     ``...::test_the_index_constructor_refuses_a_view_cut_from_another_angular_axis_with_the_same_indices`` (the parent comparison, the one pair the rows comparison passes) and
     ``...::test_a_codomain_of_the_wrong_extent_is_refused`` (the extent leg).
   - **Lesson**: when a METHOD moves between hosts, re-derive its PRECONDITIONS at the new
     host — a precondition the old host satisfied by construction does not travel with the
     function; it must be re-established (checked) where the two objects meet.

.. error-entry:: ERR-078
   :title: RadialCharacteristicOperator.solve set the outflow corner to the marched value and never read the rhs's own outflow slot, so the ψ½ System-B block's "exact inverse" was silently non-inverse on one slot per level — ERR-071's mechanism reproduced verbatim one system down, 13 days after the System-A fix


   - **Where**: ``orpheus/sn/operators/radial_characteristic.py`` (``solve`` — the
     outflow-corner write; ``solve_transpose`` — the missing ``−I`` into the source
     outflow cotangent, plus a docstring that ASSERTED the hole as a contract:
     "the μ=+1 corner is unused by the march … so it stays zero").
   - **Class**: dropped-rhs-row on a free-sign defect slot. The forward's outflow
     row is the self-consistency defect ``streamed − stored`` (single-sourced in
     ``radial_characteristic_forward_residual``), so the exact inverse owes
     ``ψ_out = streamed − q_out``; the solve emitted ``ψ_out = streamed``. The
     ``apply ∘ solve`` closure then read ``streamed − streamed = 0`` **bit-exactly
     on itself** — a closure gate green BECAUSE of the bug, not despite it (the
     L11 self-referential-reference family).
   - **Why invisible**: every PHYSICAL rhs carries q_out = 0 (builders populate
     inflow + cells only; the defect row reads 0 = 0 at any fixed point), so all
     SI/eigenvalue/L0 paths — including the whole 6.2b folded-cylinder battery —
     were structurally blind (Mode 12: the physical subspace is inside the
     defect's invariance group). Three gates PINNED the wrong contract:
     ``test_psi_half_coupling``'s apply∘solve bit-zero closure + the
     adjoint-consistency zero-corner assertion (adjoint-CONSISTENTLY wrong: both
     sides dropped the row, so reciprocity held), and
     ``test_loss_transpose_solve._source_carried_mask`` excluded the slot from the
     dense-M⁻ᵀ oracle as "the outflow corner (free DOF)".
   - **Found by**: the 6.3 flip's migration (2026-08-08) — the first
     random-composite round-trip gate over the COUPLED (bulk ⊕ ψ½) space
     (``test_sweep_inverse_identity``, cyl_folded row): back-vs-rhs mismatched on
     exactly the per-level outflow slots with ``back = 0.0`` exact, which
     discriminates "solve dropped q_out" from "forward is a zero row" in one
     probe.
   - **Fix**: ``ψ_out = corner_out − q_out`` in solve; ``−corner_out_bar`` into the
     source outflow cotangent in solve_transpose. Production bit-unchanged
     (``[M]`` regression + walk + folded-arm + transport batteries green,
     q_out ≡ 0 on every physical path). Gates re-posed to the honest algebra:
     apply∘solve returns the rhs's OWN outflow datum (the identity, bit-exact);
     the adjoint corner carries −v̄_out bit-exact; the G2 mask exclusion RETIRED
     (the dense M⁻ᵀ oracle now checks every slot); the coupled round-trip gate
     runs cyl_folded AND sphere_gl (the previously-deferred sphere seed
     reciprocity corner).
   - **Family**: **ERR-071** (the identical dropped-outflow-rhs mechanism in the
     System-A sweep, fixed 2026-07-26 — the fix was NOT propagated to the
     sibling block built around the same row convention), **ERR-051**/L11 (the
     closure gate that verified the bug against itself).
   - **Lesson**: when a defect class is fixed in one block of a coupled system,
     grep the SIBLING blocks for the same row convention before closing — a
     convention shared across systems shares its failure modes, and the sibling's
     own gates may pin the wrong contract in the same stroke. And a "the slot
     stays zero" contract line in a docstring is a tripwire: zero-by-design and
     zero-because-dropped are indistinguishable until a random-composite gate
     separates them.

.. error-entry:: ERR-079
   :title: IterationRecord.exhausted_budget compared a scipy GMRES restart-cycle budget against an Arnoldi-step trajectory, so a healthy converged Krylov solve reported that it had run out — and the actionable advice would have handed the reader a step count to type into a cycle knob


   - **Where**: ``orpheus/numerics/convergence.py`` (``IterationRecord.budget: int``
     beside ``budget_name: str``; ``exhausted_budget = self.budget > 0 and
     self.n_iterations >= self.budget``; the ``report()`` line printing the raw
     pair; the advice ``set {budget_name}={projected}``) and
     ``orpheus/numerics/iteration.py`` (``KrylovAcceleration.solve``, which passed
     ``budget=self.max_iter`` alongside ``iterations_run=len(residual_history)``).
   - **Class**: **units mismatch between two ints that no invariant related.**
     scipy's ``gmres(maxiter=m, restart=r)`` runs ``m`` OUTER restart cycles, each an
     INNER Arnoldi loop of up to ``r`` steps, and ``callback_type='pr_norm'`` fires
     the callback **per inner step**. So the record stored a cycle cap and a step
     count and compared them directly. ``[M]`` 2026-08-13, scipy 1.17.1, 12 of 12
     non-converging rows over ``m ∈ {1,2,3,5} × r ∈ {4,7,20}``:
     ``callbacks == m*r`` exactly (and ``info == m``); both converging rows fall
     short. The exchange rate is ``r``, and on the SN path
     ``restart=n_dof`` (``sn/solver.py:721``, the ERR-053 fix) — so the factor is the
     full composite dimension, not the nominal 50.
   - **Why invisible**: ``[M]`` **zero** tests asserted ``budget`` / ``n_iterations`` /
     ``exhausted_budget`` on a record produced by a real ``KrylovAcceleration.solve``
     — every one of the 58 test records was hand-built, including the one
     labelled ``inner(gmres)``, which omits ``iterations_run`` and so does not even
     reproduce the producer's shape. ``truncated`` MASKED it end-to-end
     (``exhausted_budget and not converged``, and these solves converge), and
     ``status`` checks ``converged`` before ``truncated``, so the tree still printed
     ``CONVERGED``. The lie surfaced only in ``exhausted_budget`` itself and in
     ``report()``'s ``(91/5 iterations)``. It had not yet corrupted an advice string
     because ``[M]`` all 20 currently-truncating inners in the suite are
     ``inner(source-iteration)``; zero are ``inner(gmres)``.
   - **Three docstrings actively argued AGAINST suspecting it**, all
     present-tense-false and none of them wrong about what they claimed:
     ``iteration.py`` ``max_iter : Maximum GMRES iterations`` (it is cycles — the
     likeliest ORIGIN); ``convergence.py``'s ``projected_iterations`` — *"counted
     from iteration zero, so it is directly comparable to
     ``IterationRecord.budget``"* — which is the sentence the advice rests on; and
     the ``iterations_run`` docstring's *"KrylovAcceleration gets one callback per
     iteration,* **so its counts match**\ *"*, true of count-vs-trajectory and read
     as true of count-vs-budget. The last is the sharpest: a reader who wonders
     about GMRES units finds a sentence that answers a DIFFERENT pair and stops.
   - **Found by**: reading the #340 N6 advice path while gating it — not by any
     test. Reproduced 2026-08-13 at ``7b1618ab``: 1-group ``nx=16`` GL(8) vacuum
     slab, ``inner_solver="krylov", max_inner=5`` → ``budget=5, n_iterations=91,
     status=CONVERGED, exhausted_budget=True``, with the ``pr_residual`` criterion
     genuinely cleared at ``9.4465e-11 < 1e-10`` and zero warnings. Raising the
     knob 10× to ``max_inner=50`` did not fix it — the numbers were never
     commensurable.
   - **Fix**: mint ``IterationBudget(limit, name, iterations_per_unit)``, absorbing
     the retired ``budget: int`` + ``budget_name: str`` pair, and own the conversion:
     ``in_iterations`` spends the rate, ``exhausted_by`` is the only comparison, and
     ``covering`` is its **inverse** — the number the advice must print, which did
     not exist anywhere before. GMRES states ``iterations_per_unit=min(restart,n)``;
     the other five producers take the identity default and are byte-identical in
     every message. ``[M]`` post-fix the same fixture reads
     ``exhausted_budget=False``, and ``report()`` reads
     ``CONVERGED (91/720 iterations [max_inner=5 x 144])``.
   - **Family**: **ERR-053** (the ``restart=min(50, n)`` clamp that structurally
     truncated GMRES — the same ``restart`` parameter, one layer down, and its fix
     is what makes this factor ``n_dof``); the #340 N6 ``budget_name`` field, which
     is the same "only the producer knows" argument applied to the knob's NAME
     and which this entry's fix absorbs into the budget.
   - **Lesson**: **two ints that are compared owe an invariant relating them, and
     a dataclass that stores both without one will eventually store them in
     different units.** ``IterationRecord.__post_init__`` tied ``iterations_run`` to
     the trajectory length ("a loop cannot measure more often than it iterates")
     and said *nothing* about ``budget`` — the one pair that was actually
     compared. The tell is generic and greppable: a derived property of the shape
     ``a >= b`` over two independently-supplied fields, where no constructor
     argument forces ``a`` and ``b`` to count the same thing. And the corollary for
     the fix: the conversion's INVERSE is the load-bearing half, because that is
     what a diagnostic hands back to the user — a fix that only repairs the
     comparison leaves the advice wrong.

.. error-entry:: ERR-080
   :title: A 1-D quadrature supplies mu_y = mu_z = 0 meaning "there is no azimuthal information" and the real-spherical-harmonic basis reads it as "the azimuth is 0", so every m > 0 harmonic degenerates to a non-zero constant — and P_L scattering at L >= 2 returns a wrong answer, with the wrong sign, from a public unguarded entry point


   - ✅ **FIXED 2026-09-02 — #429's fused commit (0.1b + 0.6 + 2.2 + 3.4 +
     3.4b). Everything below this bullet is HISTORY; read it in the past
     tense.** The repair is not a special case and not a guard: **a 1-D
     rule's frame now binds the basis its own orbit space admits.** The
     measure is the rule's own — the forged :math:`(\mu,0,0)`
     construction (``Quadrature._harmonic_frame_measure``) is DELETED —
     its support is the catalogue entry :math:`S^2/O(2)_x`
     (named ``'S^2/SO2_x'`` until #432 re-keyed the entry onto the
     axis's full stabiliser on 2026-09-02,
     :ref:`manifold-orbit-space-stabiliser`), and the
     functions on that orbit space are the :math:`O(2)_x`-action's
     **trivial isotypic component**, one-dimensional in every degree and
     spanned downstairs by :math:`\{P_\ell(\mu)\}`
     (:class:`~orpheus.numerics.basis.legendre_basis.LegendreBasis`,
     :math:`L+1` members, a FLAT coefficient space, no fabricated slots
     to zero). ⭐ The numbers were never wrong: a MEAN — the orbit
     barycentre — had been handed to a basis that needs a POINT.

     `[M]` 2026-09-02, this entry's own fixture (1-group infinite medium,
     ``gauss_legendre(8)``, reflective slab, ``inner_tol=1e-13``,
     ``inner_solver="krylov"``), post-repair against a pinned pre-repair
     tree (``git archive HEAD`` in a separate interpreter with the
     editable finder stripped and ``orpheus.__file__`` asserted):

     .. list-table:: ERR-080, before and after
        :header-rows: 1
        :widths: 8 28 28 18 18

        * - :math:`L`
          - pre-repair :math:`\phi`
          - post-repair :math:`\phi`
          - ``array_equal``?
          - :math:`\max\lvert\Delta\rvert`
        * - 0
          - ``+4.000000000000``
          - ``+4.000000000000``
          - **yes**
          - ``0.000e+00``
        * - 1
          - ``+4.000000000000``
          - ``+4.000000000000``
          - **yes**
          - ``0.000e+00``
        * - 2
          - ``-3.7647058824`` (194 % error, wrong sign)
          - ``+4.000000000000``
          - no
          - ``7.765e+00``
        * - 3
          - ``+0.4541646`` (89 % low)
          - ``+4.000000000000``
          - no
          - ``3.546e+00``

     ⭐ **The bit-identity at** :math:`L \le 1` **is a result, not an
     absence of one**: the repair changed nothing where the old basis was
     already right, so the two rows that were the gate's positive
     controls are still reaching the analytic answer by the same float
     program. ⚠ The pre-repair :math:`L = 3` value is quoted to **seven**
     significant figures here and to twelve elsewhere in this entry; only
     seven reproduce (`[M]` ``0.454164584953462`` on the pinned tree
     against the recorded ``0.454164575725``). It is a garbage value
     converged by GMRES — the residual pins the answer, not the digits —
     so do not read the trailing digits as data.

     The **second** public symptom is closed with it: `[M]`
     ``solve_sn_fixed_source(gauss_legendre(16), scattering_order=4)``
     raised ``ValueError: DenseMetric was handed an inconsistent inverse
     face: max|G G+ G - G| = 7.117e-04`` on the pinned pre-repair tree and
     returns ``+4.000000000000`` (rel. 2.22e-16) after. The crash is gone
     for the structural reason predicted in the Fix bullet below and not
     by any change to ``DenseMetric``: with no fabricated azimuth a 1-D
     Gauss–Legendre rule carries only the Legendre polynomials it
     integrates exactly, so its Gram is DIAGONAL — `[M]`
     ``frame_faces.angular_frame(gauss_legendre(8), 2).discrete_gram_structure`` is
     ``GramStructure.DIAGONAL``, off-diagonal **exactly** ``0.0``,
     diagonal :math:`2/(2\ell+1) = [2,\ 2/3,\ 2/5]`. That was written here
     as *"the falsifiable check on the day it lands"*; it lands true.

     ⭐ **The residual coarse-rule rows are labelled, not swept.** `[M]`
     2026-09-02, over the 13 shipped ``(constructor, order)`` rules ×
     :math:`L \in \{1,2,3,4\}`, feeding an isotropic :math:`\psi \equiv 1`
     through each frame's own analysis face, the largest
     :math:`\ell \ge 1` moment relative to :math:`\phi_0` is
     :math:`\le 4.3\times10^{-16}` on **49 of 52** rows. The three
     exceptions are all at :math:`L = 4` and each has a closed-form
     cause, none of them this defect:

     * ``gauss_legendre(2)`` :math:`= 3.9\times10^{-1}` — the **dead-slot
       theorem** (below): ``GL_2`` cannot resolve degree 2, let alone 4;
     * ``product(4,4)`` :math:`= 2.9\times10^{-1}` and
       ``folded_product(2,4)`` :math:`= 3.9\times10^{-1}` — the two-pole
       aliasing of an under-resolved azimuthal factor, **pre-existing**
       under the spherical-harmonic basis and untouched by this repair
       (both are full-sphere/fold rules whose frames the fix does not
       reach).

     ⭐ **The dead-slot theorem** (user-ruled 2026-09-02). `[M]` 12 of 12
     rows (``GL_n``, :math:`n \in \{2,4,8,16\}`,
     :math:`L \in \{n-1, n, n+1\}`): ``GL_n``'s Legendre Gram is diagonal
     and exact for :math:`L \le n-1` (off-diagonal
     :math:`\le 1.5\times10^{-15}`, diagonal :math:`2/(2\ell+1)`), and at
     :math:`\ell = n` acquires a **structurally dead slot** —
     :math:`P_n` vanishes identically at ``GL_n``'s nodes, because those
     nodes ARE its roots (`[M]` :math:`G_{nn} \sim 10^{-31}`). At
     :math:`L \ge n+1` the off-diagonal becomes :math:`O(10^{-1})` as
     well. ⟹ **no 1-D Gauss–Legendre frame can be both dense and
     full-rank**, so every post-repair slab dense arm is the degenerate
     one, and it takes the ``DenseMetric`` pseudo-inverse for the same
     reason an over-resolved sphere frame does. That is a *resolution*
     statement about the rule, not a fabrication.

     ⛔ **What is NOT closed by this fix, stated so nothing reads as
     more than it is.** (a) The membership predicate still does not run
     at measure construction — `[M]` a ``DiscreteMeasure`` with
     :math:`(\mu,0,0)` nodes and ``support=SPHERE`` is **still
     constructible** (tracker 2.0b). What is now impossible is reaching a
     basis with it: :meth:`SphericalHarmonicBasis.evaluate
     <orpheus.numerics.basis.spherical_harmonic_basis.SphericalHarmonicBasis.evaluate>`
     REFUSES a non-unit direction (tracker 0.6), and the frame's G0
     refuses the pairing one level up. (b) ⛔ This clause read,
     verbatim, "G0 is a **lower-bound** verdict and refuses one
     mathematically admissible pairing — :math:`P_\ell(\Omega\cdot\hat
     e_x)` on a :math:`\sigma_y`-fold … which the derived ``SO2('x')``
     cannot declare. Inert today (no dispatch selects it) and tracked as
     **GitHub #432**" — true when written and **repealed the same
     day**. #432 landed: an orbit space is named by its STABILISER, so
     the entry is :math:`S^2/O(2)_x`, the derived ``invariance_group``
     is the full :math:`O(2)_x`, and `[M]` 2026-09-02 the frame ADMITS
     ``LegendreBasis(L)`` on ``folded_product(4, 8)`` with a
     :math:`(16, L{+}1)` table — while the negative leg
     ``LegendreBasis(axis="y")`` on the same fold stays refused
     (:ref:`manifold-orbit-space-stabiliser`,
     :ref:`frame-g0-descent-arrow`). G0 is not a lower-bound verdict any
     more; it is the arrow, and the declaration it reads is exact.

     **Gate**: the same module, now the repair's witness —
     ``tests/gates/sn/solve/test_pl_order_does_not_move_the_infinite_medium_flux.py``.
     Its three ``xfail(strict=True)`` rows XPASSed under the fix, which
     under ``strict`` is a failure, so the markers were deleted with the
     fix — the self-retirement they were written for. The rows keep their
     ``catches("ERR-080")`` markers and are now the regression gate.
     See :ref:`manifold-descending-slots`, :ref:`manifold-descent`,
     :ref:`manifold-g0-descent-arrow` and
     :ref:`frame-g0-descent-arrow`.

   - **Where**: ``orpheus/numerics/basis/spherical_harmonic_basis.py``
     (``_evaluate_real_sh``, the :math:`\ell \ge 2` spherical branch:
     ``cos_phi = mu_y / sin_theta``, ``sin_phi = mu_z / sin_theta``,
     ``phi = arctan2(sin_phi, cos_phi)``), reached from
     ``orpheus/numerics/quadrature/directional.py``
     (``Quadrature._harmonic_frame_measure``, whose 1-D arm padded the polar
     nodes with two zero columns and declared the result
     ``support=SPHERE`` — ``SPACE_SPHERE`` until 2026-09-01, when tracker
     2.0c retired the string tags; **only the spelling moved, the forgery
     did not**, until the method was DELETED with the fix on 2026-09-02).
     ⚠ **Re-spelled 2026-09-01** (phase 0.2): that padding used to be
     ``column_stack``\ ing ``axis_cosines(0..2)``, i.e. it obtained its zeros
     from an accessor named *"direction cosine along axis i"*, which is what
     let the invention read as a lookup. The zeros are now written at the site
     that commits them, and ``axis_cosines`` REFUSES a suppressed axis — so
     the fiction can no longer be spelled anywhere else in the tree. The flux
     question those zeros were ALSO answering moved to
     ``Quadrature.mean_axis_cosine``, where the zero is the orbit mean
     :math:`\langle\Omega_i\rangle` and is therefore derived rather than
     defaulted.

     ✅ **Progress 2026-09-02 (tracker 2.5) — the angular moment space
     now has ONE home, so the repair's blast radius fell from eight
     sites to one. The defect is unchanged.** The level-2 half of the
     Fix below binds a basis whose domain is :math:`S^2/O(2)_a` — a
     class that is not a
     :class:`~orpheus.numerics.basis.SphericalHarmonicBasis`. `[M]`
     2026-09-02 the tree could not have absorbed it: the harmonic frame
     had **two** ``isinstance(basis, SphericalHarmonicBasis)`` doors,
     and **seven** production sites re-minted the angular coefficient
     space from the integer :math:`L` as
     ``SphericalHarmonicSpace.from_L(L)`` beside the frame that already
     carried it — the :math:`\Lambda` ends in three spellings, the
     fission and :math:`(n,2n)` :math:`\ell = 0` ends, the moment
     field's head, and ``truncate``. Every copy silently chose the
     full-sphere family, so the day a 1-D rule binds its Legendre basis
     each copy disagrees with the frame at the ``(name, shape)``
     composability guard — and because fission and :math:`(n,2n)` mint
     at :math:`\ell = 0`, the **first** disagreement is at
     :math:`L = 0`, on an isotropic solve, in a channel unrelated to
     anisotropic scattering.

     ⟹ **What that buys ERR-080 is a clean landing surface for the
     repair, and nothing else.** Both doors now demand the
     :class:`~orpheus.numerics.basis.base.TruncatedBasis` *surface*
     (``L`` + ``space`` then; ``L``, ``layout``, ``domain``,
     ``coefficient_weights`` and, from S7 until 2026-11-21, ``at_order``) rather than a
     class, and every one of the seven
     sites READS ``frame.basis.space``, so the family a quadrature
     chooses propagates by construction. `[M]` 2026-09-02 over 33 rows
     (the eleven shipped ``Quadrature`` constructions ×
     :math:`L \in \{0,1,2\}`) the space now read is ``(name, shape)``-equal
     AND ``array_equal`` on its metric to the ``from_L(L)`` mint it
     replaces, **33 of 33**; :math:`\Lambda`'s ``.H`` is bit-identical on
     **33 of 33**; and end-to-end on **this entry's own gate fixture**
     the converged scalar flux is ``np.array_equal`` pre/post at
     :math:`L = 0, 1, 2` **and** :math:`3`, ``max|Δ| = 0.0``.

     ⚠ **The SPELLING in the paragraph above changed on 2026-09-08 and
     the finding did not.** CS4c step 6 item 6.2c-ii re-bound the seven
     sites from ``frame.basis.space`` to ``basis_space(frame)`` (ruling
     R-6.2c-1 — the Parseval metric; ERR-039 chapter 4), so "READS the
     frame" is still exactly what they do and *which of the frame's two
     coefficient spellings* is what moved. The 2026-09-02 numbers are
     unchanged as a record of that tree; on this one the two spellings
     are no longer interchangeable — `[M]` ``basis_space(frame) ==
     frame.basis.space`` is **0 of 33**, because the heads became
     axis-built and their measure entered the identity.

     ⛔ **Nothing here repairs the defect, and the bit-identity at the
     two DEFECTIVE orders is the POINT, not a disappointment.** A pre-step
     that moved those two numbers would have flipped an
     ``xfail(strict=True)`` row without repairing anything, which is the
     one failure mode a self-retiring gate cannot survive. `[M]` at 2.5
     the **Gate** below still declared **three** ``xfail(strict=True)``
     rows and 2.5 edited none of them; the forged :math:`(\mu, 0, 0)`
     measure was still constructible; and the basis 2.5 made bindable did
     not yet exist — `[M]` the surface's shipped implementors are **2 of the 5**
     :class:`~orpheus.numerics.basis.Basis` subclasses (the full
     harmonics and their σ-even restriction), the third being tracker
     3.4. See :ref:`frame-moment-space-single-home` for the census, the
     ``basis.space``-vs-``basis_space`` fork and the three gates.

     ✅ **Progress 2026-09-02 (tracker 3.1) — the honest map is now a
     FIELD of the orbit space, and so is the measure it pushes
     forward. The defect is unchanged.** Tracker 2.3 gave the point-set
     layer arrows; 3.1 gives the catalogue **entry** the one arrow it
     owns, :math:`\pi : M \to M/H`.
     :attr:`~orpheus.geometry.manifold.Quotient.orbit_coordinates`
     stores the quotient map's action on the base's ambient coordinates
     (for :math:`S^2/O(2)_a` it is the single surviving invariant
     :math:`p_1 = \Omega\cdot\hat e_a`) and
     :attr:`Quotient.quotient_map
     <orpheus.geometry.manifold.Quotient.quotient_map>` derives the typed
     arrow, whose **codomain is the entry** and never the
     ``realization``. `[M]` 2026-09-02 the map is
     :math:`H`-invariant bit-exactly with a negative leg,
     :math:`\pi_a\circ\varphi_a = \mathrm{pr}_1` on **12 of 12**, and
     :math:`\beta_a\circ\pi_a` is the axial projection on **3 of 3** —
     so the honest barycentre map this entry names, the Archimedes
     parametrisation and the quotient map now form one commuting
     triangle, all three typed.

     ⚠ **The barycentre is the map this entry forges, and after #434 R4
     the FORGERY has a sharper statement still.** The defect was never
     "the wrong family's map": it was :math:`P_H` — a canonical point of
     the **ambient** space, the mean of an orbit — declared to be a
     point of :math:`S^2`. Now that every entry's lift is that same
     projector, the one-sentence restatement covers the whole catalogue
     rather than one family, and the type that refuses it is
     the codomain of :attr:`~orpheus.geometry.manifold.SphereQuotient.barycentre`
     (once a stored field ``lift_codomain``, now derived from the base: the ball on a sphere base),
     read by the consumer, rather than a literal a call site asserts
     (:ref:`manifold-lift`).

     ⟹ **What that buys ERR-080 is the second half of its restatement.**
     2.3 said the defect is the barycentre map with a forged codomain.
     3.1 says what the forged arm was *reaching for* and could not
     spell: a rule on a 1-D chart is a rule on
     :math:`S^2/O(2)_x`, and moving it to :math:`S^2` is a **pushforward
     along a map** — which is now an operation with an owner, a domain
     and a codomain, and which `[M]` REFUSES a measure whose support is
     not the map's domain. The forgery is still spellable only because
     it is a raw constructor and does not go through any of it.

     ⛔ **Nothing here repairs the defect, and 3.1's two halves differ in
     consumption.** `[M]` 2026-09-02 over ``orpheus/``:
     :func:`~orpheus.numerics.generating_measure.pushforward_reference` — the second
     new output (a field of the entry until 2026-10-19), carrying :math:`\pi_*\,d\Omega` as a
     :class:`~orpheus.numerics.exactness.ReferenceMeasure`, ``LEGENDRE``
     on the three axial entries by Archimedes' hat-box and ``None`` on
     the mirrors and on :math:`M/\{e\}` — has **one** production reader,
     :attr:`AngularSymmetry.reference
     <orpheus.numerics.quadrature.registry.AngularSymmetry.reference>`,
     which now reads it instead of tabulating a twin. But
     ``quotient_map`` and ``orbit_coordinates`` have **zero** production
     readers outside their own module: at 3.1 nothing in production
     pushed a measure along :math:`\pi`, the ``angular_frame`` 1-D arm
     still wrote ``support=SPHERE`` over non-unit rows, no membership
     check ran on the way into a measure, and `[M]` the **Gate** below
     still declared **three** ``xfail(strict=True)`` rows, none of which
     3.1 touched. ⚠ Both of 3.1's fields have production readers after
     the fused commit: `[M]` ``quotient_map`` is read by
     :meth:`LegendreBasis.evaluate
     <orpheus.numerics.basis.legendre_basis.LegendreBasis.evaluate>`
     (pulling a full-sphere rule's directions back to :math:`\mu`) and by
     :class:`~orpheus.numerics.basis.descent.Descent`, and
     :func:`~orpheus.geometry.manifold.quotient_onto` returns it as the
     frame's G0 arrow. ⚠ Nor does 3.1 supply a **section**: `[M]`
     ``fundamental_domain`` is still ``None`` on every
     :math:`S^2/O(2)_a` entry, deliberately, because a section is a
     *choice* while a quotient map is a derivation *output* — and this
     entry's level-1 half is precisely a fabricated section
     (:ref:`manifold-err-080-is-a-section`). See
     :ref:`manifold-quotient-map` and
     :ref:`manifold-pushforward-reference`.

     ✅ **Progress 2026-09-02 (tracker 2.3) — the forged map now has ONE
     honest typed spelling, and this entry gets a one-sentence
     statement.** :class:`~orpheus.geometry.manifold.ManifoldMap` gives
     the point-set layer its **arrows**: a frozen value carrying
     ``domain``, ``codomain`` and ``apply``, so a map's target is a
     *field* rather than something a call site asserts. Three arrows
     were typed, and one of them is exactly this defect's:
     ``barycentre`` (since retired in favour of
     :attr:`SphereQuotient.barycentre <orpheus.geometry.manifold.SphereQuotient.barycentre>`, then called ``lift``), the orbit-barycentre
     map :math:`\mu \mapsto \mu\,\hat e_a` out of
     :math:`S^2/O(2)_a`, whose codomain is
     :class:`~orpheus.geometry.manifold.Ball`\ ``(3)`` — because
     :math:`1 - \lVert\mu\hat e_a\rVert^2 = 1 - \mu^2 = \tfrac14\det P`,
     the squared orbit radius, so the image lies ON :math:`S^2` only at
     the two poles and strictly inside the ball elsewhere.

     ⟹ **ERR-080, restated in that vocabulary: it was the barycentre map
     with a forged codomain.** `[M]` 2026-09-02, before the fix, on
     ``gauss_legendre(8)``, ``_harmonic_frame_measure()``'s nodes were
     ``np.array_equal`` to ``barycentre(measure.support)(measure.nodes)``
     — the arithmetic was never wrong. What was false is a **type**:
     ``Ball(3).contains`` is ``True`` on those nodes and
     ``Sphere().contains`` is ``False`` (norms
     :math:`0.1834\ldots0.9603`). That is why no tolerance and no
     arithmetic check has ever reached this defect. The *honest*
     spelling of the same map, ``_embedded_nodes`` (in ``symmetry`` when
     this was measured, in ``orpheus.numerics.invariance`` since #434 R2
     on 2026-09-03), READ
     ``barycentre`` from that step on
     (`[M]` bit-identical on 12 rows), so the Pattern-2 twin was
     collapsed and only the forgery remained. ⚠ Since #429 tracker 2.2b
     (2026-09-02) that read goes one hop further, through the entry's
     own :attr:`SphereQuotient.barycentre
     <orpheus.geometry.manifold.SphereQuotient.barycentre>` (then ``lift``) — and since #434 R4
     (2026-09-03) that lift is a stored **field** rather than a branch
     on the group's tag, and it is the barycentre on **every**
     catalogued entry rather than on the axial family alone: one
     formula, the Reynolds projector :math:`P_H` onto :math:`H`'s fixed
     subspace (:ref:`manifold-lift`). ⛔ This clause read *"the axial
     family's lift IS the barycentre"* until then — true, and narrower
     than the thing it was describing, because the mirror family's lift
     was a hemisphere SECTION and the sentence had no reason to mention
     it. `[M]` the identity is unmoved across both steps:
     ``array_equal`` on the same 12 rows, on a pinned pre-change tree,
     on the 2.2b tree and after R4 alike; and the ENTRY POINT is now
     :meth:`~orpheus.geometry.manifold.SphereQuotient.orbit_barycentres`,
     renamed from ``ambient_representatives`` because on the ambient
     width it no longer passes points through as representatives — it
     projects them, which is what makes the name true on both arms
     rather than on one.

     ⛔ **Nothing here repairs the defect, and the forgery arm was left
     alone ON PURPOSE.** It stays a raw
     :class:`~orpheus.numerics.measure.DiscreteMeasure` constructor —
     with a comment naming the map it forges — because routing it
     through :meth:`~orpheus.numerics.measure.DiscreteMeasure.pushforward`
     would force it to name ``Ball(3)``, i.e. would repair this entry's
     level-1 half inside a step whose subject is the type system. No
     membership check runs inside a map either: that refusal is tracker
     2.0b, at measure construction. `[M]` at 2.3 the **Gate** below
     still declared **three** ``xfail(strict=True)`` rows and 2.3 edited
     none of them. ⚠ The one thing that *is* now unspellable is the move via
     the verb: ``pushforward`` retired ``new_space=`` and reads its
     target off the map, refusing a map out of the wrong point set — so
     "apply :math:`\beta_a` and declare the result on :math:`S^2`" has
     no spelling through it. See :ref:`manifold-arrows` and
     :ref:`manifold-barycentre`.

     ✅ **Progress 2026-09-01 (tracker 2.4) — the SPACE is now named, and
     the defect is unchanged.** Two things landed. (a) The axial rotation
     group carries its **axis**: ``SubgroupOfO3.SO2(axis)`` replaced the
     parameter-free enum member (and, at #432 on 2026-09-02, the ENTRY
     moved up to the axis's full stabiliser ``SubgroupOfO3.O2(axis)``),
     for the reason this entry itself
     demonstrates — the tree runs **two poles at once**, `[M]`
     ``_evaluate_real_sh`` takes ``cos θ = mu_x`` while every product
     rule's polar factor is :math:`\mu_z`, and one Gauss–Legendre rule
     serves both. (b) The slab's polar quadrature **declares** its orbit
     space: `[M]` ``Quadrature.gauss_legendre(8).measure.support.name`` is
     ``'S^2/O2_x'`` (was ``'[-1,1]'``, and ``'S^2/SO2_x'`` between
     2026-09-01 and #432), via the new verb
     ``DiscreteMeasure.on_orbit_space``. `[M]` measured consequence: an
     8-node slab ANGULAR space and an 8-node SPATIAL rule on
     :math:`[-1,1]` built from the same arrays were ``==`` **and**
     hash-equal before this and are unequal after — a real collision,
     closed. ⛔ **None of that repaired ERR-080.** The forged
     :math:`(\mu, 0, 0)` measure was still constructible; the level-1
     refusal was tracker 2.0b plus the fused fix step, and the honest
     **section** — for which 2.4 supplies only the axis-general spelling
     :math:`\mu \mapsto \mu\,\hat e_a + \sqrt{1-\mu^2}\,\hat e_b` — is
     tracker 2.3. See
     :ref:`manifold-orbit-space-declaration` and
     :ref:`manifold-the-axis-convention-for-a-section`.

     ✅ **Progress 2026-09-01 (tracker 2.1b) — the pairing has its SECOND
     operand, and is now a computable VERDICT rather than a story.**
     Tracker 2.1 gave a :class:`~orpheus.numerics.basis.base.Basis` a
     ``domain``; 2.1b read the group off it.
     :attr:`Basis.invariance_group
     <orpheus.numerics.basis.base.Basis.invariance_group>` is **derived**
     by a ``match`` on the domain's TYPE — a quotient of the sphere gives
     its ``by``, the sphere gives ``Trivial``, anything else gives
     ``None`` — because a function on :math:`M/H`, pulled back to
     :math:`M`, *is* an :math:`H`-invariant function. `[M]` **6 of 6**
     shipped bases answer, the property is ``@final``, and it cost
     **zero** subclass edits and no new field. So the pairing the Fix
     bullet below calls for — *"``Basis`` must be able to declare its
     ``domain`` so the pairing is checkable where the two objects meet"*
     — now has a predicate to be checked WITH, the containment
     :math:`G_{\text{spent}} \subseteq G_{\text{have}}` in the subgroup
     lattice, and it evaluates on shipping objects: `[M]`
     ``gauss_legendre(8).measure.quotient_group`` is ``O2('x')``
     (``SO2('x')`` until #432) while
     the ``SphericalHarmonicBasis(L=2)`` its frame binds has ``Trivial``,
     and ``Trivial.contains(O2('x'))`` is **False** — ERR-080, stated as
     a lattice verdict for the first time. For contrast the shipped
     :math:`\sigma_y` fold reads **True** with the two halves the *same
     object* (``basis.invariance_group is measure.quotient_group``,
     because ``basis.domain is measure.support``).
     ⛔ **Nothing refuses on that verdict, and this does not repair the
     defect.** The frame's pairing gate is tracker 2.2, fused with its
     siblings; `[M]` a gate written on the *frame's* measure would be
     inert today, because ``frame_faces.angular_frame(gauss_legendre(8), 2)``'s
     measure still declares ``support.name == 'S^2'`` while the
     quadrature's own measure declares ``'S^2/O2_x'``. That is why the
     witness — ``test_e1_the_folds_two_halves_read_ONE_group_and_the_slabs_pairing_is_refusable``
     as it was named then (``9b4a4d9c``) — read the verdict off the
     **quadrature's** measure, and why its negative leg was a
     *measurement made spellable* rather than a refusal
     (``plan-authoring`` §6c).  The repair inverted that leg and renamed
     the test on 2026-09-02 (``5436184e``): it is
     ``tests/gates/numerics/test_basis_domain.py::test_e1_the_folds_two_halves_read_ONE_group_and_the_slab_now_does_too``
     today, and the slab verdict reads **True**. The **Gate** bullet below
     was unchanged at the time:
     the ``xfail(strict=True)`` rows still hold this entry open. See
     :ref:`manifold-basis-invariance-group` and
     :ref:`manifold-invariance-pairing`.

     ⚠ **Narrowed 2026-09-01** (phase 0.1a of
     ``.claude/plans/angular_spaces_derived_from_symmetry.md``): that
     ``column_stack`` used to run for **every** rule, inside ``angular_frame``
     itself. It now runs **only on the 1-D arm** — a rule whose nodes already
     are three-component directions hands the frame its own measure, `[M]` 10
     of the 12 shipped rules — so the forgery is scoped to exactly the rules
     this entry is about, named, and carries its retirement trigger. It was
     pinned as a fiction by ``test_q8_4_the_1d_lift_is_still_a_FICTION_and_says_so``,
     designed to go RED when phase 3.4 removed the branch.  It did: the
     fused repair (``5436184e``, 2026-09-02) deleted the branch and replaced
     the fiction pin with
     ``tests/gates/numerics/test_quadrature_directional.py::test_q8_4_the_1d_rule_ROUTES_its_own_measure_and_binds_the_legendre_basis``
     (``@pytest.mark.catches("ERR-080")``). Public surface at the time:
     ``solve_sn(..., scattering_order>=2)`` and
     ``solve_sn_fixed_source(..., scattering_order>=2)`` on any 1-D chart.
   - **Class**: **convention drift at a type boundary — two meanings, one set
     of zeros.** ``Quadrature`` writes ``mu_y = mu_z = 0`` as *"this rule has no
     azimuthal content"*; ``_evaluate_real_sh`` reads it as *"this direction's
     azimuth is 0"*. The second reading makes :math:`\cos(m\varphi) = 1` at
     every ordinate, so :math:`Y_\ell^{m>0}` becomes a constant across the node
     set rather than being absent. The retained harmonics are then linearly
     DEPENDENT on the slab nodes, the discrete Gram is rank-deficient, and the
     per-mode scattering multiplier
     ``reconstruct . multiply . analyze`` is no longer a function of the flux
     (well-posedness needs :math:`\ker(\text{synthesis})` invariant under the
     multiplier — a property of the (basis, measure, operator) TRIPLE, which
     nothing in the tree states).
   - ``[M]`` **the redundant direction has a closed form, and it is not
     roundoff.** The degenerate harmonic is
     :math:`Y_2^{+2} \propto (1-\mu^2)`, which is exactly
     :math:`\det P = 4(1-\mu^2)`, the squared orbit radius of the
     :math:`SO(2)` action on :math:`S^2`. The predicted null direction
     :math:`[-0.447214,\,0,\,+0.447214,\,0,\,+0.774597]` over the live slots
     :math:`\{(0,0),(1,0),(2,0),(2,1),(2,2)\}` IS the SVD-measured one:
     ``[M]`` 2026-08-31 on ``frame_faces.angular_frame(gauss_legendre(8), 2)``, alignment
     :math:`\bigl|1-|\cos\theta|\bigr| =` **2.75e-14**, over a Gram whose
     singular values read ``2.7075 / 1.4192 / 4.9245e-01 / 4.7447e-02 /
     1.8968e-17`` — 5 live slots, ``matrix_rank`` **4**. ⚠ The component-wise
     agreement is only 1.5e-07 and measures the six digits the prediction was
     transcribed to, not the physics; the alignment is the
     transcription-independent statistic and is the one to quote. So the rank
     deficiency is a theorem about the quotient :math:`S^2/O(2)_a`, not a
     numerical curiosity.
   - ⛔ **A SECOND public symptom, found 2026-08-31 while re-deriving
     ``_DENSE_METRIC_RCOND``: at higher (order, :math:`L`) it is not a wrong
     answer, it is a CRASH — and the message blames the wrong layer.** The
     fabricated columns make the discrete Gram inconsistent enough that
     :class:`~orpheus.numerics.metric.DenseMetric`'s Penrose guard refuses it,
     so the public entry point raises. ``[M]`` verified end-to-end:
     ``solve_sn_fixed_source(gauss_legendre(16), scattering_order=4)`` →
     ``ValueError: DenseMetric was handed an inconsistent inverse face:
     max|G G+ G - G| = 7.117e-04``. ``[REMEDIED 2026-11-24 @d481637c, N01 of wave
     W1]`` the Penrose guard no longer exists: ``DenseMetric`` builds its
     inverse face from a declared kernel and admits no inverse by a
     tolerance, so this refusal cannot occur (issue 634 is closed by that
     change). ``[M]`` census over **105 slab rows**
     (``gauss_legendre`` orders 2–33 × :math:`L \in \{0..5,7\}`): **20 RAISE,
     11 breach the Parseval gate — 31 affected (30 %), minimum affected
     `L = 3`**, and one of the raising rows is the DEFAULT order. Over **196
     3-D rows** (``level_symmetric`` 2–16, ``product`` incl. odd factors,
     ``folded_product``, ``lebedev`` 5–29): **0 affected**, worst headroom 6.5
     decades. ⭐ The mechanism is not the kernel rising to meet the pin — the
     fabricated azimuth mints :math:`\sim L^2/2` phantom columns against a
     fixed node count, the odd-:math:`m` ones carry a non-polynomial
     :math:`\sqrt{1-\mu^2}`, and the LIVE spectrum descends continuously
     THROUGH ``1e-12``. There is no cutoff that is right, which is the tell
     that the cutoff was never the problem. ⚠ Diagnostic hazard: the exception
     names ``DenseMetric``, **three hops downstream** of the fabrication, so
     the obvious repair (retune the ``rcond``) is the one that cannot work.
   - **Why invisible**: ``[M]`` the corpus uses ``scattering_order`` 0 (74
     sites), 1 (46 sites) and 3 (2 sites), and **both** :math:`L = 3` sites are
     ``Quadrature.lebedev(17)`` on a 2-D mesh — a 3-D rule, where no azimuth is
     fabricated. :math:`P_{\ge 2}` on a 1-D chart had **zero** witnesses tree-wide.
     Three further maskings compounded it:

     * :math:`\ell = 1` is CLEAN, because ``_evaluate_real_sh`` hard-codes
       :math:`\ell = 1` in Cartesian form
       (:math:`Y_1 \propto (\mu_z, \mu_x, \mu_y)`) and never enters the
       spherical branch. So the defect reads as an ":math:`L \ge 2` problem"
       rather than as a basis/measure mismatch present at every order.
     * The ``on_axis`` guard *anticipated the case and aimed at the wrong one*:
       it fires when :math:`\sin\theta \approx 0` (a direction ALONG the polar
       axis). The slab's situation is the opposite — the TRANSVERSE part is
       zero while :math:`\sin\theta` is large. ``[M]`` over 10 shipped rules the
       guard fires on **2 nodes of 1 rule** (the Lebedev poles) while the case it
       misses is **100 % of the ordinates on every slab rule**. It is written
       with ``np.where``, not ``if``, so no coverage tool can report the branch
       unexercised.
     * ``Quadrature.spherical_harmonics``'s own docstring stated the
       invariant that would make the code correct — *"only the*
       :math:`m = 0` *harmonics carry non-zero values; the other slots are
       filled with zeros"* — so a reader checking the contract found it
       AFFIRMED in prose while the code implemented the opposite.
       ✅ Since 2026-09-02 that sentence is not merely true but
       unnecessary: a 1-D rule has **no** :math:`m \ne 0` slots to fill,
       because its frame's table is the FLAT :math:`(N, L+1)` Legendre
       table. The docstring's *"shape* :math:`(N, L+1, 2L+1)`\ *"* now
       describes the rules that bind the harmonics — the sphere rules and
       the fold — and says so.

   - **A green test PINNED it.** ``tests/gates/numerics/test_frame.py:906`` asserted the
     live :math:`\ell = 2` Gram diagonal is ``[0.4, 0.8, 0.8]`` at
     ``rtol=1e-12`` — and the two ``0.8``\ s ARE the fabricated slots. ``[M]``
     12 sites repo-wide consumed the slab-GL-:math:`L{=}2` frame as a fixture
     (7 tests, 4 docs, 1 production comment). Migration, not deletion, was owed
     to all 12, and it is what the fix's re-pin performs.
     ⚠ **The pin was two-thirds honest and the migration must keep the
     honest third**: `[M]` the pre-repair :math:`\ell = 2` Gram row is
     ``[0, 0, 0.4, 0.8, 0.8]``, and ``0.4`` :math:`= 2/5` is the CORRECT
     :math:`m = 0` entry — it is the only one that survives, and `[M]` it
     survives *exactly*, as the third entry of the post-repair diagonal
     :math:`2/(2\ell+1) = [2,\ 2/3,\ 2/5]`. A re-pin that deletes all
     three loses a real datum.
   - ⛔ **The mechanism had been MEASURED one day earlier and mis-read as
     noise.** Campaign 1's P7 (2026-08-30) recorded the slab Gram's singular
     values in ``orpheus/numerics/metric.py`` as *"2.71 / 1.42 / 4.92e-1 /
     4.74e-2 live, one ~1e-16 noise mode"* and pinned ``_DENSE_METRIC_RCOND``
     to discard the small one. The measurement was right and the
     interpretation was inverted: the discarded direction is not roundoff, it
     is the exact null vector above. The same campaign installed the dense
     pseudo-inverse Parseval metric *because* the Gram is not diagonal —
     i.e. the tree already knew the frame was degenerate and treated the
     symptom as a conditioning nuisance.
   - **Found by**: building #426's missing (n,2n) Legendre-moment measurement
     (CS4c Campaign 2), which needed :math:`\ell \ge 1` scattering on a slab
     and produced an obviously-impossible flux. Reproduced end-to-end on a
     1-group infinite medium: ``[M]`` :math:`\phi = +4.000000000000` at
     :math:`L = 0, 1`; :math:`-3.764705882353` at :math:`L = 2` (194 % error,
     wrong sign); :math:`+0.454164575725` at :math:`L = 3` (89 % low). On real
     data — 421-group pure-Be slab (BE009, :math:`N = 0.1236`), 20 cm, vacuum,
     fission-spectrum source, S8 — ``sum(phi)`` reads ``2.149e3`` / ``1.978e3``
     / ``2.267e4`` at :math:`L = 0/1/2`: the :math:`L = 2` answer is 10.6x the
     :math:`L = 0` one.
   - **Scope** ``[M]``, over every shipped ``(constructor, order)`` row, via the
     :math:`\ell \ge 1` moment of an isotropic flux (which must be 0):
     ``gauss_legendre(2,4,6,8,16)`` spurious at :math:`\ell \ge 2` at exactly
     :math:`1/\sqrt3`; ``folded_product(2,4),(4,8)`` spurious at
     :math:`\ell \ge 1` from the KNOWN :math:`\sigma_y` fold (a different cause,
     listed so the denominator is honest); ``level_symmetric(4,8,12)``,
     ``lebedev(11,17)`` and ``product(4,4),(8,8),(4,6)`` all clean
     (:math:`\le` 1.2e-16). 7 of 15 rows non-zero, 5 of them this defect.
     ⚠ The FABRICATION is universal — it happens on every slab solve including
     :math:`L = 0` — while the SYMPTOM is not; it is harmless at
     :math:`L \le 1` for the two independent reasons above.
   - **Fix** — ✅ **LANDED 2026-09-02, #429's fused commit** (this bullet is
     the plan as it stood; each of its three legs is marked with what
     actually shipped): not a special case. A 1-D angular quadrature is a quadrature on
     the orbit space :math:`S^2/O(2)_a`, and the harmonics that survive the
     quotient are its **trivial isotypic component**
     :math:`\{Y_\ell^0\} \cong \{P_\ell\}` — derived by probing the group
     action, not hand-listed. The three structural repairs it decomposes into:
     ``angular_frame`` must stop writing ``support=SPHERE`` over nodes
     with :math:`\lVert\Omega\rVert \ne 1` — ✅ **LANDED 2026-09-02,
     tracker 0.1b**: ``_harmonic_frame_measure`` is DELETED and
     ``angular_frame`` binds the rule's own measure on `[M]` **12 of 12**
     shipped rules, ``frame.measure is q.measure``; the symbol was
     ``SPACE_SPHERE`` until tracker 2.0c retired the string tags on
     2026-09-01, and only the spelling had moved until then; ✅ ``Basis`` must
     be able to declare its ``domain`` so the pairing is checkable where the
     two objects meet — **LANDED 2026-09-01, tracker 2.1**, with the
     symmetry operand following the same day at **tracker 2.1b**
     (``invariance_group``, DERIVED from that ``domain``), so the pairing
     is now *computable*; ✅ **the CONSUMER that refuses on the verdict
     LANDED 2026-09-02 (tracker 2.2)** — and it is one predicate rather
     than the containment this bullet anticipated: the frame demands that
     a quotient map ``measure.support -> basis.domain`` EXIST
     (:func:`~orpheus.geometry.manifold.quotient_onto`), which subsumes
     the containment as its :math:`K \subseteq H` arm and additionally
     admits the two pairings a bare containment test cannot express
     (:ref:`frame-g0-descent-arrow`); and
     ``_evaluate_real_sh`` must REFUSE a non-unit direction vector rather than
     inventing an azimuth for it — ✅ **LANDED 2026-09-02, tracker 0.6**:
     the refusal is in
     :meth:`SphericalHarmonicBasis.evaluate
     <orpheus.numerics.basis.spherical_harmonic_basis.SphericalHarmonicBasis.evaluate>`,
     a real ``raise`` naming the count of off-sphere rows and pointing at
     the Legendre basis. ⭐ The first two both need
     an object for the point set, which the tree did not have — ✅ it does now
     (:mod:`orpheus.geometry.manifold`, minted 2026-08-31 and wired
     2026-09-01), so what remains is the REFUSAL, not the vocabulary: the
     :class:`~orpheus.geometry.manifold.Manifold` type minted 2026-08-31
     supplies the membership predicate that refuses the forgery at
     construction (``[M]`` ``Sphere().contains`` on this very measure) and
     the three-level argument for why a ``FunctionSpace`` cannot BE the
     ``domain`` — :doc:`/theory/foundations/manifolds`,
     :ref:`manifold-err-080` and :ref:`manifold-three-levels`. ✅ **All
     three items landed together on 2026-09-02 and the defect is
     repaired.** (This clause read *"That type has no production consumer
     yet — it is a capability"* until 2026-09-01, when the campaign's own
     next three steps repealed the first half; it then read *"…and this
     defect is still unrepaired, because none of them is the REFUSAL"*
     until 2026-09-02, when the fused commit supplied the refusal.
     ⚠ Its literal residue survives and is worth keeping: `[M]` a forged
     measure is **still constructible** — what is gone is every path from
     one to a basis.) Plan:
     ``.claude/plans/angular_spaces_derived_from_symmetry.md``.
     ``[M]`` the repair also closes the crash by removing the need for a dense
     metric on a slab at all: with no fabricated azimuth a 1-D rule carries
     only its :math:`m = 0` columns — the Legendre polynomials, which
     Gauss–Legendre integrates exactly to degree :math:`2N-1` — so the Gram
     becomes DIAGONAL, exactly :math:`2/(2\ell+1)`, with
     :math:`\mathrm{cond} = 2L+1`. The falsifiable check on the day it lands:
     ``frame_faces.angular_frame(gauss_legendre(8), 2).discrete_gram_structure is
     GramStructure.DIAGONAL``.
     ``[M]`` an in-process candidate patch is bit-identical at :math:`L \le 1`
     (:math:`\Delta = +0.000\mathrm{e}{+}00`), returns
     :math:`+4.000000000000` at :math:`L \ge 2`, and is *exactly inert* on 3-D
     rules (:math:`\max|\Delta Y| = 0.0`).
     ✅ **All four predictions held on the shipped fix** — the Gram is
     ``DIAGONAL`` with off-diagonal exactly ``0.0``, the bit-identity at
     :math:`L \le 1` is ``array_equal``, and the 3-D inertness is now a
     *theorem* rather than a sample: a full-sphere rule binds the same
     basis class to the same measure OBJECT, and G0's arrow for it is the
     identity (``_all_coordinates``, ``np.asarray(points)``), so the
     frame's table is the same float program.
   - **Gate**:
     ``tests/gates/sn/solve/test_pl_order_does_not_move_the_infinite_medium_flux.py``
     — it carried ``xfail(strict=True)`` at :math:`L = 2` and :math:`L = 3`,
     with :math:`L = 0, 1` as GREEN positive controls proving the fixture
     reaches the analytic answer. ✅ **The strict marker self-retired as
     designed**: the fix made those rows XPASS, which under ``strict`` is a
     failure, so the markers were deleted in the same commit — the repair
     could not land while the gate still claimed the defect. The rows keep
     their ``catches("ERR-080")`` markers and are the regression gate now.
     ⚠ The two control rows are the arm that separates *"the fix works"*
     from *"the fixture stopped discriminating"*, and they are the reason
     the :math:`L \le 1` bit-identity above is worth measuring.
   - **Family**: **ERR-004 / ERR-025** (quadrature normalisation read through
     the total weight only — the same blindness of a :math:`\Sigma w` gate to
     node PLACEMENT); **ERR-051** (``assert_galerkin_idempotency`` asserting the
     wrong invariant under an SH convention — the neighbouring convention seam);
     **ERR-072** (a sampled generator set certifying a continuous group — the
     same "the tag describes the CONTINUUM object, not the discrete one" defect,
     one layer over).
   - **Lesson**: **a zero that means "absent" and a zero that means "the value
     is zero" are different values, and a float array cannot tell them apart —
     so the distinction has to live in a TYPE, not in a convention.** The
     producer here was right, the consumer was right, and the contract between
     them was never written down anywhere that could be checked: the basis has
     no ``domain`` to state that it needs points on :math:`S^2`, the measure's
     ``support`` tag was FORGED to match, and the binder validated neither. The
     greppable tell is a constructor that writes a membership claim
     (``support=``, ``space=``, ``units=``) as a **literal** while its
     neighbours derive theirs — the worked example being
     ``spherical_product``, where ``support=SPHERE`` (``SPACE_SPHERE``
     before 2026-09-01; a typed literal is still a literal) sat between
     ``invariance_group`` (*"COMPUTED from the factors ... never a declared
     literal"*) and ``exactness`` (*"DERIVED from the two factors' own
     claims"*).
     ⛔ **That exemplar was REMEDIED on 2026-09-02 (tracker 2.3), and the
     lesson is unchanged — read the sentence above in the past tense.**
     ``spherical_product`` is now
     ``(polar * azimuthal).pushforward(archimedes("z"))``, so the third
     claim is derived exactly like its two neighbours: the support is the
     typed chart's ``codomain``. `[M]` both quoted comments still sit
     verbatim in the source and now annotate **consecutive** keyword
     arguments, with the literal that used to divide them gone.
     The tell survives its own worked example. ⛔ **And then the fix
     deleted the census's own counter-example — read the next sentence in
     the past tense.** `[M]` 2026-09-02 *before* the fused commit,
     ``grep -rn "support=SPHERE" orpheus/`` returned **four** live
     constructions: three honest tabulations whose nodes really are on
     :math:`S^2` (the ``UNIFORM_ON_SPHERE`` reference measure, and the
     Lebedev and level-symmetric rules), and a fourth that was the one
     this entry is about — ``Quadrature._harmonic_frame_measure``'s 1-D
     arm, kept literal by design. `[M]` after the commit the same grep
     returns **three**, all honest. So the tell is intact and its
     shipped counter-example is gone: *a literal is a tell, not a
     verdict*, and what made that one a forgery was that
     ``Sphere().contains`` refused its nodes. ⭐ The transferable form —
     **a retirement can delete the corpus's own worked EXAMPLE of a rule
     that survives, and no symbol grep sees it**, because the sentence
     names the retired construct in a role rather than by name.
     ⭐ And the corollary the ``metric.py`` reading makes vivid: a
     rank-deficiency discovered while TUNING A TOLERANCE is a structural fact
     wearing a numerical costume — before pinning an ``rcond`` that discards a
     mode, identify the mode.

.. error-entry:: ERR-081
   :title: The quadrature registry recorded ONE finite group per geometry — the reflection closure a reflecting FACE is owed — and stage 0 read it as a FOLD LICENCE, so a sigma_y-folded rule was admitted for a z-uniform Cartesian plane whose solution is even in mu_z alone, leaving 2 of the 4 (sign mu_x, sign mu_y) sweep quadrants empty


   **Status:** ✅ **FIXED 2026-09-03 — #434 R3.** The ledger carries a
   THIRD field, ``unspent``, and stage 0's coverage test reads that one.
   Bounded while it was live: `[M]` ``folded_product`` is not in
   ``quadrature_registry``, so ``select_quadrature`` never presented the
   rule to stage 0 — the admission was reachable only by calling
   ``AngularSymmetry.admits_domain`` directly, which is what a consumer
   registering the fold would have done next.

   **Failure mode:** **#6 (convention drift)** — the definition site and
   the usage site disagreed about what the recorded group MEANT. It is
   also the first catalogued instance of ``vv-principles`` anti-pattern
   **#33**: a fact recorded for one job spent on another.

   **Module:**
   :class:`~orpheus.numerics.quadrature.registry.AngularSymmetry`, stage
   0 (``admits_domain``) and the
   :data:`~orpheus.numerics.quadrature.registry.GEOMETRY_ANGULAR_SYMMETRY`
   table.

   **Mechanism.** From 2026-08-02 the registry recorded two facts per
   geometry: the continuous part the dimensional reduction SPENT, and
   one finite group. That finite group's job is stated in its own
   docstring and is unambiguous — a reflecting face maps ordinate
   :math:`m` to ordinate :math:`m'` *exactly* only if the node set is
   closed under the face reflection, so the quadrature OWES that
   closure. Then #429 tracker 2.2b (2026-09-02) taught stage 0 to admit
   a rule living on a FOLD of the geometry's domain, and it needed a
   bound on which folds. The only finite group on hand was the owed
   closure, so the new conjunct asked whether what the fold spends lies
   inside it.

   Those are two different questions:

   - *"the node set must be closed under* :math:`\sigma` *"* is a demand
     on the QUADRATURE, made so that a boundary condition is exact;
   - *"the solution is even under* :math:`\sigma` *"* is a fact about
     the PHYSICS, and it is what licenses throwing half the sphere away.

   On an axisymmetric cylinder they agree, because the solution really
   is even under the local azimuthal reflection. On a z-uniform
   Cartesian plane they do not: `[M]` 2026-09-03 that geometry owes
   :math:`D_{2h}` — the three coordinate mirrors, whose chambers are the
   octants the sweep decomposes into — while its solution is even in
   :math:`\mu_z` **alone**. :math:`\sigma_y \in D_{2h}`, so a
   :math:`\sigma_y` fold passed.

   **Symptom, measured.** `[M]` 2026-09-03 on
   ``Quadrature.folded_product(4, 8)``, the shipped :math:`\sigma_y`
   fold: all 16 nodes carry :math:`\mu_y \in [+0.1945, +0.8688]`, so
   the :math:`(\operatorname{sign}\mu_x, \operatorname{sign}\mu_y)`
   populations are :math:`(-,+) : 8` and :math:`(+,+) : 8` — **2 of the
   4 quadrants are empty**, and 4 of the 8 strictly-signed octants. A
   2-D Cartesian sweep decomposes by exactly those quadrants, so half of
   them would have had no ordinates to march. Compare the unfolded
   ``product(4, 8)``: `[M]` each of the four quadrants carries 4 of its
   32 nodes, all 8 strictly-signed octants carry 2, and the remaining
   16 nodes lie ON a coordinate plane (:math:`\mu_x` or :math:`\mu_y`
   exactly :math:`0`).

   **How it hid.** Three things, and the third is the general lesson.

   1. **No shipped rule sat on the disagreeing side.** `[M]` the fold is
      unregistered, so the selector never asked. Of the four registered
      specs three are bare (:math:`H = \{e\}` — Lebedev,
      level-symmetric, product), which every ledger spelling admits;
      the fourth, ``GaussLegendre1D``, IS a fold
      (:math:`H = O(2)_x`) and IS refused for the 2-D geometries by the
      coverage leg — but for a reason the two ledgers agree on, since
      :math:`O(2)_x` is infinite and lies inside neither
      :math:`D_{2h}` nor :math:`\Gamma K`. `[M]` neutering the coverage
      leg in-process moves that rejection from stage 0 to stage 2's
      V conjunct (*"exact against legendre, but geometry 'cylinder'
      integrates against uniform(S^2)"*) and leaves the CHOICE
      unchanged.
   2. **Stage 1 is GREEN on the offending rule, correctly.** `[M]`
      2026-09-03 ``cartesian2d.admits_symmetry(folded_product(4, 8))``
      is ``True``: the owed :math:`D_{2h}` genuinely IS realized as an
      ordinate permutation on the orbit space, because
      :math:`\sigma_y` acts trivially there. So the pair of stages read
      ✓/✓ and looked like a well-supported admission.
   3. **The refusal message could not have said otherwise.** Stage 0's
      text was a DISJUNCTION — *"no descent arrow onto it, or a fold by
      a group outside the owed sigma_x"* — naming both causes on every
      refusal while the predicate had already decided which one bit and
      discarded the answer. `[M]` over 4 geometries × 7 rules, the 17
      stage-0 refusals split **14 arrow-only / 3 coverage-only / 0
      both**, so the message named a *satisfied* fact on all 17. A
      reader of a genuine licence refusal was sent to look for a missing
      arrow.

   **Fix.** Three fields, three jobs
   (:class:`~orpheus.numerics.quadrature.registry.AngularSymmetry`):
   ``spent`` :math:`K` derives the domain and the reference measure;
   ``unspent`` :math:`\Gamma` is the finite symmetry the solution still
   has in the geometry's local frame and is the ONLY thing stage 0 reads
   as a fold licence; ``owed`` :math:`R` is stage 1's, unchanged. The
   coverage test is
   :math:`H \subseteq \Gamma K` on the group :math:`H` the rule's
   support was folded by
   (:meth:`Realization.is_subset_of_product
   <orpheus.geometry.symmetry.Realization.is_subset_of_product>`,
   derived at :ref:`manifold-coverage-by-a-product-section`). `[M]`
   2026-09-03 the cylinder reads :math:`(\{e\},\ D_{1h},\ D_{2h})` and
   the plane :math:`(\{e\},\ \sigma_z,\ D_{2h})`, so the
   :math:`\sigma_y` fold is admitted on the first
   (:math:`\sigma_y \subseteq D_{1h}\{e\}`) and REFUSED on the second
   (:math:`\sigma_y \not\subseteq \sigma_z\{e\}`), while a
   :math:`\sigma_z` fold is admitted on both.
   ``AngularSymmetry.domain_refusal`` now returns the ONE failing clause
   and the selector appends it, so the licence refusal says
   *"a fold by sigma_y, which is not a symmetry the solution has in this
   geometry's frame (unspent sigma_z, spent Trivial)"* and does not
   mention arrows.

   **Nothing selected moved.** `[M]` 2026-09-03 against the frozen
   baseline at ``tests/gates/numerics/data/r2_selection_baseline.json``, all
   **48** (geometry × target degree) rows keep their chosen spec name,
   parameters and node count; **96** ``domain mismatch`` strings were
   re-worded and **8 of 8** ``symmetry mismatch`` strings are
   byte-identical.

   **Catching test — SHIPPED (#434 R3, 2026-09-03):**
   ``tests/gates/numerics/test_registry.py``, class
   ``TestStageZeroIsTheDescentArrowPlusTheUnspentSymmetry``. Its
   ``test_a_z_fold_is_admitted_iff_its_mirror_lies_in_the_unspent_symmetry``
   is the direct witness: it asserts the plane REFUSES the
   :math:`\sigma_y` fold, ADMITS the :math:`\sigma_z` fold, and that the
   refusal reason names ``unspent sigma_z`` and ``fold by sigma_y`` and
   does **not** contain ``descent arrow``. The sibling rows pin the
   other conjunct (a 1-D rule refused for a 2-D geometry by the
   identity-component leg, with the arrow present) and the row a naive
   spelling breaks (the slab's own rule, admitted with no equality short
   circuit).

   ⚠ **The 14 / 3 / 0 split's denominator, stated so it re-runs.** The
   seven rules are ``gauss_legendre(8)``, ``gauss_legendre_on_mu(8)``,
   ``product(4, 8)``, ``folded_product(4, 8)``, ``lebedev(5)``,
   ``level_symmetric(4)`` and ``product(4, 8).quotient(Mirror("z"))`` —
   the last CONSTRUCTED rather than shipped, because it is the only
   input that separates the cylinder's :math:`\Gamma` from the plane's.
   `[M]` on the five ``Quadrature`` factories alone the same grid reads
   9 admitted / 8 arrow / 3 coverage of 20.

   ⛔ **The marker is a REQUIRED companion edit, and the tree enforces
   it.** The gate above is named in prose here; a
   ``@pytest.mark.catches("ERR-081")`` on that class is what turns the
   claim into a graph edge. Until it lands,
   ``tests/gates/test_error_catalogue_reconciles.py::test_every_declared_entry_has_a_catching_test``
   is RED (*"1 catalogued defect(s) have no @pytest.mark.catches"*) and
   the generated index lists ERR-081 under **Uncaught** — by design, on
   both counts: `vv-principles` defines a ``catches`` marker as a
   coverage CLAIM, so its absence is the honest signal that the claim
   was never made, and the arm has no machine-readable exemption.

   **Lesson.** A group is not a fact about a geometry; a group *in a
   named slot* is. When a second consumer needs "a finite symmetry of
   this geometry", it will find the one that is already recorded and use
   it — and the two questions will agree on every shipped input, because
   the shipped inputs are what the first slot was chosen for. ⟹ give
   each job its own field, name the field by the JOB rather than by the
   mathematics (``owed`` and ``unspent``, not ``residual``), and when
   two predicates read one field, ask whether the second one can say
   *why* the first one's answer is also its answer. Here it could not.
   → ``vv-principles`` anti-pattern #33; and the review that found it
   also produced #34 (a "brute-force control" credited on its name —
   check independence by α-normalised AST, because a copied body is a
   tautology wearing two names).

.. error-entry:: ERR-082
   :title: The (n,2n) emission was truncated to P0 at the OPERATOR tier while the tape and (since #426 step 1) the data layer carried seven Legendre moments, so the whole anisotropy of a neutron-multiplying transfer channel was discarded — worth -413.55 dk*1e5 on a Be-reflected fast slab, with the theory page calling the truncation physics


   **Status:** ✅ **FIXED 2026-09-04 — #426 step 2** (``1a3b78ec``, the
   transfer family).  The two collision gains of
   :math:`A = L + C - S - N_{2n} - B` are now two instances of ONE
   binding — a Legendre transfer stack with a yield, bound to the frame
   at the solve's ``scattering_order`` — so :math:`N_{2n}` reads what
   :math:`S` reads and by the same code.

   **Failure mode:** **#6 (convention drift)**, in its widest form: the
   DATA site and the CONSUMING site disagreed about how many Legendre
   orders the :math:`(n,2n)` channel has.  It is also the catalogue's
   first instance of a **model imposed at one tier on data another tier
   carries** — a defect class with no code smell, because every line
   involved is individually correct.

   **Module:** ``orpheus/transport/kernels.py`` (``N2NKernel``, retired)
   and ``orpheus/transport/operators/n2n.py``
   (``N2NOperator.from_solver_data``, re-signatured).

   **Mechanism.**  GENDF MF=6 stores, for every channel, the same
   object: :math:`\sigma_{c,\ell}(g'\!\to\!g) = \sigma_c(g')\,y_c(g')\,
   f_{c,\ell}(g'\!\to\!g)` — ENDF-102 Eqs. (6.1)/(6.3) with NJOY
   Eq. (242) — a Legendre transfer stack carrying the reaction's yield.
   Elastic scattering has :math:`y = 1`; :math:`(n,2n)` has
   :math:`y = 2`.  **They differ in the yield and in nothing else**:
   same record type, same parser loop, same
   :math:`(2\ell+1)`-on-reconstruction convention, same non-separable
   :math:`g'\!\to\!g` structure.

   ORPHEUS read only :math:`\ell = 0` of the :math:`(n,2n)` stack.  Two
   lines did it, and neither looked like a truncation:

   * ``N2NKernel.from_mixture`` densified ``mixture.Sig2[0]`` into a
     single ``matrix``, where its ``ScatteringKernel`` sibling held a
     list over :math:`\ell`;
   * ``N2NOperator.from_solver_data`` minted the binding frame at
     ``HarmonicFrame.for_space(interior, 0)``, where
     ``ScatteringOperator`` passed the solve's ``scattering_order``.

   Every downstream verb then behaved correctly on the one block it was
   given.  The operator's ``apply`` returned an isotropic lift; its
   transpose was that lift's exact reversal; the reciprocity gate
   passed; the frame conjugation it was pinned against was the
   :math:`\ell = 0` one.  Nothing was inconsistent — the model was
   consistent, and wrong.

   **How it hid.  Five ways, and the fifth is the general lesson.**

   1. **A truncation is not a bug at any single line.**  Both lines
      above are correct code with correct docstrings.  There is no sign
      flip, no index drift, no dropped factor — the defect is a
      *modelling* decision, expressible only as a comparison between a
      tier and its data.
   2. **The theory page called it physics, and then called it a model,
      and both readings were available.**  ``adjoint.rst`` carried the
      sentence *"ORPHEUS models* :math:`(n,2n)` *emission as isotropic.
      The reaction is not"* — an honest warning — beside equations that
      derived the :math:`\ell = 0` lift as though it were the operator's
      definition.  A reader wanting the operator's algebra found the
      equations; a reader wanting the caveat found the warning; nothing
      forced the two together.
   3. **Every gate was on the** :math:`\ell = 0` **object.**  The lift's
      catcher pinned ``N2N.apply(ψ)`` against
      ``(1/W)·conjugate(frame, N2NMomentOperator).apply(ψ)`` — a
      genuinely independent float program, and a genuinely correct
      cross-check *of the P0 model*.  ``vv-principles`` Mode 12 at the
      fixture: no tolerance, refinement or regime change could have
      exposed a moment the SUT and its oracle both declined to read.
   4. **The tree's own** :math:`(n,2n)` **corpus was P0-only.**  Every
      shipped fixture with a non-zero ``Sig2`` carried one block, so a
      per-\ :math:`\ell` regression had nothing to regress against and
      an activation leg would have read exactly ``0.0``.
   5. ⭐ **The two operators' CODE SIMILARITY read as evidence for the
      model rather than against it.**  ``N2NOperator`` was
      ``ScatteringOperator``'s arms with ``aniso = None``; ``[M]`` AST
      similarity 0.85–1.0 member for member.  That looked like a small,
      well-factored special case.  It was the *truncation itself*
      wearing a class: the two classes were similar **because** one had
      been cut down to the other's :math:`\ell = 0` block, and the right
      reading of the similarity was that they should be one object with
      a yield.

   **Symptom, measured.**  ``[M]`` 2026-09-03 on ``main`` ``1e02f6b1``
   (pre-carve probe) and reproduced by the shipped library on
   ``1a3b78ec``.  Fixture: 1-D slab, Be 3 cm | U-235 metal 4 cm
   (:math:`N = 0.04894`) | Be 3 cm, 12/16/12 cells, vacuum both sides,
   ``gauss_legendre(8)``, 421 groups, ``keff_tol = 1e-9``,
   ``flux_tol = 1e-8``, ``inner_tol = 1e-10``, every arm
   ``fully_converged``; the ELASTIC stacks held at :math:`P_2` in every
   arm, so the ladder isolates the :math:`(n,2n)` anisotropy alone.

   .. list-table:: ERR-082 — what the P0 model was worth
      :header-rows: 1
      :widths: 26 30 15 15 14

      * - arm
        - :math:`k`
        - :math:`\Delta k\cdot10^{5}`
        - :math:`\frac{\Delta k}{k_0}\cdot10^{5}`
        - :math:`\Delta\rho\cdot10^{5}`
      * - :math:`(n,2n)` at :math:`P_0` (the defect)
        - ``1.0953221881419453``
        - —
        - —
        - —
      * - :math:`\ell \le 1`
        - ``1.0911866898558749``
        - **−413.55**
        - **−377.56**
        - **−346.01**
      * - :math:`\ell \le 2`
        - ``1.0911996566537725``
        - **−412.25**
        - **−376.38**
        - **−344.92**

   ⚠ **Three conventions, because** ``pcm`` **is** :math:`10^{-5}` **and
   says nothing about what was divided by what** (``vv-principles``
   #35).  On the wider fixture set the choice inverts a comparison: a
   10 cm reflector reads :math:`-529.26` in :math:`\Delta k` (worse than
   the 3 cm's :math:`-413.55`) and :math:`-228.00` in
   :math:`\Delta\rho` (better than :math:`-346.01`).

   **Reading.**  The ladder converges by :math:`\ell = 1` —
   :math:`\ell\le2` adds :math:`1.30\cdot10^{-5}` — which is what a
   forward-peaked emission should do.  The SIGN is the physics and is
   the only part of the claim with a reference: ``[M]``
   :math:`\bar\mu = \mathrm{rowsum}(\Sigma_1)/\mathrm{rowsum}(\Sigma_0)`
   for Be-9's MT=16 is **positive on 50 of 50 live incident groups**
   (:math:`+0.2524 \ldots +0.4348`, mean :math:`+0.3031`), so the
   emitted pair continues OUTWARD; the P0 model emitted isotropically
   and therefore over-estimated the reflector's return current, so
   restoring the peak must LOWER :math:`k`.  ``[M]`` **99.93 %** of the
   effect is the Be-9 reflector's (Be-only :math:`-377.30` vs U-only
   :math:`-0.26` in :math:`\Delta k/k_0\cdot10^{5}` on the
   :math:`\ell = 1` arm, summing to that arm's :math:`-377.56`
   exactly).

   **Controls, all as designed.**  The pre-carve probe's :math:`\ell = 0`
   product equals the shipped ``Mixture.Sig2`` **bit-exactly**
   (``0.000e+00``) on every material of every fixture; zero-padding the
   shipped mixtures to :math:`L = 6` without adding moments moves
   :math:`k` by **0.00**; flipping the sign of the injected moments
   moves :math:`k` the other way by a comparable magnitude — linear, as
   a first-order perturbation must be — reading :math:`+409.77` against
   the :math:`-412.25` of the SAME (:math:`\ell \le 2`) arm, ⚠ which is
   the arm to compare it with and not the :math:`\ell = 1` row of the
   table above; and the whole effect was independently
   reproduced by a second agent on its own instrument and own pipeline,
   to every published digit, with the two conventions the two probes
   SHARE closed against **physics** rather than against either probe —
   strict upper-triangularity of the energy-losing transfer matrix
   (8195 of 8195 entries) and the entrywise bound
   :math:`|\Sigma_\ell|/\Sigma_0 = |\langle P_\ell\rangle| \le 1`, where
   a stray :math:`(2\ell+1)` on :math:`\ell = 1` would read 2.9.

   **What is truncated is not small, and it is a property of the TAPE.**
   ``[M]`` over the 13 shipped GENDF files, MF=6/MT=16 stores
   **NL = 7** Legendre moments — the same order as elastic, which
   stores 7 in 13 of 13 — on 10 of the 11 files that carry the section.
   On Be-9 all 8195 transfer entries are non-zero at **every**
   :math:`\ell = 1\ldots6`, with
   :math:`\lVert P_1\rVert_\infty/\lVert P_0\rVert_\infty = 0.690` and
   :math:`\bar\mu = +0.278` summed over the 50 live groups.  Be-9
   carries no inelastic MF=6 section at all, so ``elastic + 2·(n,2n)``
   is its complete fast emission source and the share is exact:
   :math:`(n,2n)` supplies a **median 62 %** of the :math:`P_0` emission
   source and a **median 45 %** of the :math:`P_1` source.

   **Which test catches it.**
   ``tests/gates/sn/verification/analytical/test_be_reflected_n2n_anisotropy.py``
   (``@pytest.mark.l2``) — five rows: the :math:`P_0` control against
   the frozen pre-carve :math:`k`, the post-carve value against the
   measured record with a band, the sign of :math:`\Delta` against the
   physics, the ladder's convergence by :math:`\ell = 1`, and the
   :math:`L = 0` bit-identity leg.  ⛔ It is deliberately **NOT**
   ``slow`` (25 s inside a ≥90-minute gate): ``vv-principles`` #36, and
   ERR-023 is the measured precedent — its only catcher carries
   ``@pytest.mark.slow``, so under the canonical ``-m "not slow"``
   invocation the MC tree reads *39 passed / 0 red* with the
   multiplicity mutated.  The FAST companions, so a future session
   cannot demote this file and lose the whole claim: the term tier is
   pinned by ``tests/gates/transport/test_transfer_kernel.py`` and
   ``tests/gates/transport/test_material_field.py`` (ms), the binding by
   ``tests/gates/sn/operators/test_n2n_operator.py`` (the activation leg and
   the yield law), and the role-thinness by an AST gate,
   ``tests/gates/transport/test_transfer_roles.py``.

   ⛔ **The marker is a REQUIRED companion edit.** A
   ``@pytest.mark.catches("ERR-082")`` on the flagship gate is what
   turns the prose above into a graph edge; until it lands,
   ``tests/gates/test_error_catalogue_reconciles.py::test_every_declared_entry_has_a_catching_test``
   is RED and the generated index lists ERR-082 under **Uncaught** — by
   design, on both counts.

   **Related entries.**  **ERR-065** is the same channel's *k*-convention
   defect (the :math:`(n,2n)` emission in the :math:`k` numerator while
   every inner solve scales only fission by :math:`1/k`) and is
   unaffected: a reaction rate is a :math:`P_0` quantity.  **ERR-023**
   is Monte Carlo ignoring ``Sig2`` outright, and its fix is complete —
   MC's emission is isotropic **by construction**, so its ``Sig2[0]``
   read is correct and must not be "fixed" with this one.  **ERR-080**
   is the prerequisite rather than a relative: until a 1-D rule's frame
   bound the basis its own orbit space admits, :math:`P_L` scattering at
   :math:`L \ge 2` returned a wrong answer on exactly the quadrature
   family this fixture uses, so no per-\ :math:`\ell` :math:`(n,2n)`
   result would have been trustworthy before it landed.

   **Lesson.**  A truncation that is *stated* is not thereby *assessed*.
   This one was documented, warned about, dated and cross-referenced for
   four months, and none of that measured it — the honest scope note
   (*"the 62 % / 45 % figures are cross-section shares, not an error in
   any flux or eigenvalue"*) was true, and it was also the reason nobody
   ran the solve.  ⟹ when a doc says *"X is a model, not the physics"*,
   the owed next step is a NUMBER: one converged solve on a fixture where
   the modelled term is active, in three conventions.  Here it took 25
   seconds and turned a documentable approximation into a defect.
   ⭐ And the structural half: when two operators are *suspiciously
   similar*, ask which direction the similarity points.  A special case
   that is a strict truncation of its sibling is not a well-factored
   special case — it is the truncation, and the repair is to make them
   one object with the datum that actually differs.

.. error-entry:: ERR-083
   :title: The SN eigenvalue finalize reconstructed Solution.angular_flux from a P0-only source it built by hand, so at every scattering_order >= 1 the returned angular flux solved a different equation from the one the power iteration converged and did not reduce to the scalar_flux shipped beside it — 8.8e-2 on a 421-group production fixture, with the shipped exit diagnostic structurally silent exactly where the defect lived


   **Status:** ✅ **FIXED 2026-09-06 — #448** (the finalize is ONE
   source-iteration step).  :func:`~orpheus.sn.solver.solve_sn` now
   reconstructs the returned flux by evaluating the splitting iteration's
   own map once, at the converged iterate, with the converged fission
   source — the splitting map
   :meth:`GreenOperator.step <orpheus.numerics.green_operator.GreenOperator.step>`
   of the Green the :class:`~orpheus.sn.solver.InnerSolve` record of the
   last within-group solve carries (the free function ``fixed_point_step``
   until package S4 of the numerics untangling) — so the source the reconstruction sees IS the source
   the iteration converged against, by construction rather than by
   agreement.

   **Failure mode:** **#3 (missing factor)** at the *assembly* tier: the
   :math:`\ell \ge 1` half of BOTH collision channels was absent from one
   right-hand side.  Its hiding mechanism is **Mode 11**
   (gate-never-executes-the-rewired-path) read on the *existing* gates:
   every :math:`P_\ell` gate in the tree is real, fires, and reddens for a
   genuine :math:`\ell \ge 1` defect — and not one of them is on the
   finalize's call graph, because they all exercise the DRIVER's source
   assembly.  The correct code and the correct gates were both present;
   the finalize simply did not call either.

   **Module:** ``orpheus/sn/solver.py`` (:func:`~orpheus.sn.solver.solve_sn`,
   the reconstruction block) and the three retired P0 delegators it drove
   (``SNSolver._add_scattering_source``, ``SNSolver._build_aniso_scattering``,
   ``SNSolver._add_n2n_source``, over
   ``TransferOperator.add_iso_source`` / ``TransferOperator.build_aniso_source``).

   **Mechanism.**  ``solve_sn`` returns two members of one object:
   :attr:`Solution.scalar_flux <orpheus.sn.solution.Solution.scalar_flux>`,
   which is the power iteration's converged :math:`\phi`, and
   :attr:`Solution.angular_flux <orpheus.sn.solution.Solution.angular_flux>`,
   which is *reconstructed* by one final within-group solve.  The
   reconstruction needs a right-hand side, and until #448 it built one by
   hand:

   .. code-block:: python

      Q_final = solver.compute_fission_source(scalar_flux, keff)
      solver._add_scattering_source(Q_final, scalar_flux)   # P0 only
      solver._add_n2n_source(Q_final, scalar_flux)          # P0 only
      # ... then lifted ISOTROPICALLY through AngularSourceSink.from_isotropic

   Every line was correct for what it said.  ``_add_scattering_source``
   delegated to the P0 in-transfer fast path, which is exactly the
   :math:`\ell = 0` row of :eq:`pn-scatter`; ``_add_n2n_source`` did the
   same for :eq:`n2n-source`.  What was missing had no line at all: the
   :math:`\ell \ge 1` redistribution :math:`\tfrac{1}{W}R\,\Lambda\,M\,\psi`
   (:eq:`pn-scatter-rlm`), which the within-group drivers deliver as the
   :math:`S` and :math:`N_{2n}` *gains* and which no hand-built scalar
   source can carry, because it is not a function of :math:`\phi` at all —
   it is a function of the angular flux.

   So the iteration converged against
   :math:`A\psi = (L+C-S-N_{2n}-B)\psi = F\phi/k`
   (:eq:`sn-within-group-with-n2n`) and the reconstruction then solved
   :math:`(L+C)\psi = F\phi/k + S_0\phi + N_{2n,0}\phi` — the same equation
   only when :math:`L = 0`, which is the default and was therefore the case
   every reader had in mind.

   **How it hid.  Four ways, all measured.**

   1. ⭐ **The two affected members are not the two reported ones.**
      :math:`k` and :math:`\phi` come from the power iteration and are
      untouched — ``[M]`` bit-identical across the fix on every arm (below).
      Every eigenvalue-value gate, every frozen :math:`k` anchor and every
      :math:`\phi` snapshot in the tree is therefore *structurally* blind:
      not under-tolerance, not sub-floor — measuring a different object.
   2. **The eigenvalue path had no self-consistency gate on** ``angular_flux``.
      Its fixed-source twin exists and passes
      (``tests/gates/sn/solve/test_2d_anisotropic_windowing.py`` →
      ``test_2d_windowed_si_full_angular_flux_self_consistent``) precisely because *that* entry's
      windowed reconstruction already re-evaluated ``q + Σ gains·ψ``.  The
      two entries' reconstructions were twin paths, and only one of them
      had drifted.
   3. **The shipped exit diagnostic is silent on exactly the exits that
      matter.** The exit balance defect — the one quantity in the tree
      that evaluates the object the caller RECEIVES — reported nothing on
      any converged solve by design (it is the complement of the
      convergence-claim check, :ref:`sn-exit-balance-projection`), and
      its partner, the check, fires on the converged ITERATE inside
      the inner solves.  ``[M]`` on the 2-group slab below, at
      ``keff_tol = flux_tol = 1e-12``: no defect reported and **zero**
      warnings at :math:`L = 0` and :math:`L = 1` alike, on the defective
      tree and on the fixed one.  **Between the two guards, nothing ever
      evaluated the returned flux** — which is the hole this defect lived
      in for its whole life.

      ⚠ Reading note for the present tree: that "nothing" was a literal
      ``None`` on ``IterationHistory.balance_defect`` when this entry was
      written.  Since 2026-09-17 it is a typed
      :class:`~orpheus.numerics.evidence.Evidence` on
      :attr:`ExitReport.balance
      <orpheus.numerics.outcome.ExitReport.balance>`, and the
      converged case is :class:`~orpheus.numerics.evidence.Asserted` —
      which *says* that the convergence-claim check asserted the bound,
      rather than leaving a reader to infer it from an absence.  The
      structural point above is unchanged: a ``Asserted`` on the
      converged exit is still a statement about the ITERATE, not about
      the returned flux.
   4. **At** :math:`L = 0` **the reconstruction is correct, and** :math:`L = 0`
      **is the default.**  When ``scattering_order = 0`` the hand-built
      source and the driven one are the same quantity, so the defect is
      unspellable at the setting most fixtures use.

   **Symptom, measured — before and after, same probe, same fixtures.**

   ``[M]`` 2026-09-06.  **The probe, so the tables regenerate from this
   page:** build the fixture below, call
   :func:`~orpheus.sn.solver.solve_sn`, capture the ``SNSolver`` instance
   (a wrapped ``__init__``), and compare three fields in the max-norm,
   relative to the second — the returned ``sol.angular_flux``, the
   converged iterate (``solver._inner.iterate``, System A's member,
   cell-averaged), and an independently assembled one-step
   reconstruction ``M⁻¹(q_F(φ, k) + Σ gains·ψ)`` built from a freshly
   posed ``build_within_group_system`` — plus ``∫ψ dΩ`` against
   ``sol.scalar_flux``.  The *before* column is the same script run
   against a detached worktree at the pre-fix commit, with
   ``orpheus.__file__`` printed as proof the import resolved there (the
   venv's editable install hooks ``sys.meta_path`` and outranks
   ``sys.path``, so the finder must be stripped first).

   *Production data* — the ERR-082 fixture: 1-D slab, Be 3 cm | U-235 metal
   4 cm (:math:`N = 0.04894`) | Be 3 cm, 12/16/12 cells, vacuum both sides,
   ``gauss_legendre(8)``, **421 groups**, ``keff_tol = 1e-9``,
   ``flux_tol = 1e-8``, ``inner_tol = 1e-10``, every arm
   ``fully_converged``.

   .. list-table:: ERR-083 — the returned angular flux, before and after
      :header-rows: 1
      :widths: 30 18 18 18 16

      * - quantity (relative, max-norm)
        - :math:`L = 0` before
        - :math:`L = 0` after
        - :math:`L = 2` before
        - :math:`L = 2` after
      * - returned :math:`\psi` vs the converged iterate
        - 3.329e-10
        - 1.679e-10
        - **8.776e-02**
        - **1.236e-10**
      * - :math:`\int\psi_{\rm returned}\,d\Omega` vs the reported :math:`\phi`
        - 1.558e-10
        - 3.532e-10
        - **3.405e-02**
        - **3.170e-10**
      * - reported :math:`k`
        - ``1.158712037137``
        - ``1.158712037137``
        - ``1.091199656654``
        - ``1.091199656654``

   The :math:`L = 2` error is not uniform and not small anywhere it
   matters: ``[M]`` per group it reaches **1.76e-01** in the fast groups,
   and per ordinate the deviation is **4–9 %** of the field's own maximum
   (``[0.09, 0.07, 0.05, 0.04, 0.04, 0.05, 0.07, 0.09]`` across the eight
   :math:`\mu_n` — even in :math:`\mu`, which this symmetric Be|U|Be slab
   requires and is therefore a fixture check rather than a finding).  The
   :math:`L = 0` row is the **control**:
   both readings sit at the inner-tolerance floor, and they are not
   bit-identical because the fix changes the reduction order of a source
   whose *content* is unchanged there.

   ⚠ **After the fix the returned flux is bit-identical to an independently
   assembled one-step reconstruction** (``0.000e+00`` on both orders) — and
   that number is evidence of *single-sourcing*, not of independence: the
   two spellings are now one float program.  The independence claim is
   carried by the **cross-route** row instead: the *fixed-source* entry's
   own reconstruction, re-solving the converged fission source, read
   ``[M]`` **1.4728e-01** against the pre-fix eigenvalue flux at
   :math:`L = 1` and ``2.59e-12`` at :math:`L = 0` — with its scalar
   companion green in both (``1.7e-12`` / ``1.67e-11``), which is the
   control proving the two entries agree on :math:`\phi` and disagreed
   only on :math:`\psi`.

   The gate module's own pre/post table generalises the single fixture
   above: pre-carve every :math:`L \ge 1` row was red by
   :math:`1.6\times10^{6}\ldots3.6\times10^{6}` times its ``1e-8`` band
   while every :math:`L = 0` row was green with :math:`\ge 316\times`
   headroom (the control that proves the band and the identity sound);
   post-carve all eight arms read ``1.4e-11 … 6.5e-11`` at BOTH orders.

   **Second consequence — the truncated-exit diagnostic was pinned at a
   #448 floor.**  ``[M]`` same script, 2-group A|B|A slab
   (``get_mixture("A"/"B", "2g")``, 2/6/2 cm, 6/8/6 cells, vacuum,
   ``gauss_legendre(8)``, ``keff_tol = flux_tol = 1e-12``,
   ``inner_tol = 1e-11``), sweeping the outer budget:

   .. list-table:: ERR-083 — ``history.balance_defect`` on a TRUNCATED exit
      :header-rows: 1
      :widths: 8 12 20 20 20 20

      * - :math:`L`
        - ``max_outer``
        - defect, before
        - defect, after
        - :math:`\lvert\int\psi d\Omega-\phi\rvert/\lvert\phi\rvert`, before
        - … after
      * - 0
        - 3
        - 1.2497e-05
        - 1.7108e-04
        - 1.372e-04
        - 4.848e-04
      * - 0
        - 6
        - 1.3151e-08
        - 1.7887e-07
        - 1.450e-07
        - 5.081e-07
      * - 0
        - 12
        - 8.5933e-12
        - 1.1977e-11
        - 3.002e-12
        - 1.038e-11
      * - **1**
        - 3
        - **7.48654e-02**
        - 4.0250e-04
        - **2.817e-02**
        - 1.094e-03
      * - **1**
        - 6
        - **7.48474e-02**
        - 4.7622e-07
        - **2.815e-02**
        - 1.298e-06
      * - **1**
        - 12
        - **7.48474e-02**
        - 1.1622e-11
        - **2.815e-02**
        - 1.065e-11

   ⚠ **Read the RATIO down each column, not the value in any one row** —
   the two trees compute the returned flux by different constructions, so
   their absolute defects at a given budget are not comparable, while their
   *response to the budget* is exactly the property the diagnostic
   advertises.  Before: :math:`L = 0` falls by **1.45 × 10⁶** over
   ``max_outer`` 3 → 12 and :math:`L = 1` by **1.0002 ×** — the number a
   user is shown as *"how truncated was I"* was reading the reconstruction
   instead of the truncation, and no budget could move it.  After: **1.43 ×
   10⁷** and **3.46 × 10⁷** — the response is order-independent, which is
   what a truncation diagnostic must be.  ``[M]`` :math:`k` is bit-identical
   row for row across the two trees (``1.1267055851836145`` /
   ``0.9560822632303554`` at ``max_outer = 3``, and so on), which is the
   control: the carve does not touch the power iteration.

   **The fix, and why it is** ``coding-elegance`` **Pattern 2 (single
   source of truth) followed by Pattern 4 (make illegal states
   unrepresentable).**  The finalize now
   evaluates the map the drivers iterate:

   .. math::

      \psi_{\rm returned}
      \;=\; G(\psi_{\rm conv})
      \;=\; M^{-1}\Bigl(q_F(\phi_{\rm conv}, k_{\rm conv})
            + \sum_i N_i\,\psi_{\rm conv}\Bigr) ,

   with :math:`M`, :math:`\{N_i\}` and :math:`\psi_{\rm conv}` all read off
   the :class:`~orpheus.sn.solver.InnerSolve` record the last within-group
   solve wrote — not re-selected, not rebuilt.  At a fixed point
   :math:`G(\psi^*) = \psi^*`, so one application reconstructs the iterate;
   what the caller gains is that the reconstruction now solves the equation
   the *reported* :math:`(k, \phi)` pose, which is the exit balance's own
   question.  Two single-sourcings make the drift **unspellable** rather
   than merely fixed: :func:`~orpheus.numerics.iteration.lagged_source` is
   the one assembly of :math:`q + \sum N_i\psi` (shared with
   :meth:`SourceIteration.solve <orpheus.numerics.iteration.SourceIteration.solve>`),
   and :func:`~orpheus.sn.solver._eigenvalue_driver_source` is the one
   construction of the eigenvalue right-hand side — ``[M]`` **3** call
   sites, the SI inner, the Krylov inner and the finalize.  A future
   scattering order cannot be dropped from the reconstruction without being
   dropped from the iteration too.

   **Which tests catch it.**
   ``tests/gates/sn/solve/test_eigenvalue_finalize_reconstruction.py``, four
   rows carrying ``@pytest.mark.catches("ERR-083")``:

   * ``TestTheReturnedFluxIsSelfConsistent`` →
     ``test_returned_angular_flux_integrates_to_the_reported_scalar_flux``
     (``l1``) — the load-bearing
     row, over every arm of the module's registry ×
     :math:`\{L = 0\text{ control}, L \ge 1\}` (``[M]`` **8** arms on
     2026-09-06: slab vacuum and reflective, a slab with a live
     :math:`\ell \ge 1` :math:`(n,2n)` moment, a reflective sphere and a
     vacuum cylinder — both coupled — 2-D Cartesian windowed under Jacobi
     and under boundary Gauss-Seidel, and a Krylov slab).  It
     needs no external reference: :math:`\phi = \int\psi\,d\Omega` is the
     *definition* of the scalar flux, and ``Solution`` ships both members,
     so if the angular one does not reduce to the scalar one at least one
     of the two is wrong whatever any reference says.  The claim layer is
     **flux-shape**, not eigenvalue — which is what lets this be an L1 gate
     on a 421-group heterogeneous eigenproblem for which no
     structurally-independent reference exists.
   * ``TestAgainstAnIndependentRoute`` →
     ``test_returned_flux_equals_an_independent_fixed_source_resolve``
     (``l1``) — the cross-route row:
     the *fixed-source* entry's own reconstruction, a different production
     entry point, resolving the converged fission source.
   * ``TestTheShippedDiagnostic`` →
     ``test_the_balance_defect_responds_to_the_outer_budget``
     (``l1``) — the second-consequence row, asserting the
     RATE above rather than any threshold (the diagnostic's docstring
     forbids branching on its magnitude, and this row does not).
   * ``TestOnProductionData`` →
     ``test_be_reflected_returned_flux_integrates_to_its_scalar_flux``
     (``l2``) — the same identity on the 421-group
     Be-reflected fixture, i.e. on data rather than on a manufactured
     mixture.

   Companion rows in the same module pin what the fix must NOT move:
   ``TestKAndPhiAreNotAffected`` (the pre-carve :math:`k`/:math:`\phi`
   capture), ``TestTheReturnedTrace`` (the reflective law on the returned
   trace, and that the trace IS the converged iterate's),
   ``TestTheLGe1TermIsLive`` (the activation leg — the operator really is
   anisotropic on the arms that claim to be), and
   ``TestTheGaussSeidelArmPosesItsOwnSplitting``.

   ⛔ **None of the four carries** ``@pytest.mark.slow``, and that is
   deliberate: ``vv-principles`` #36 — a catcher the canonical
   ``-m "not slow"`` invocation deselects is a gate that cannot RUN, and
   ERR-023 is the measured precedent in this catalogue.

   **Related entries.**  **ERR-082** is the same anisotropy one tier down —
   the :math:`(n,2n)` channel's Legendre stack truncated at the OPERATOR
   tier — and it is this entry's prerequisite in a precise sense: until it
   landed, the :math:`(n,2n)` gain had no :math:`\ell \ge 1` part for the
   finalize to drop, so ERR-083's :math:`(n,2n)` half became reachable
   only on 2026-09-04.  **ERR-071** is the finalize's *other* role-confusion
   defect (an iterate trace passed as ``rhs.boundary``); its call-site half
   is now moot, because the finalize passes no trace at all — the
   reflective coupling arrives as the :math:`B` gain, exactly as in every
   inner solve.  **ERR-052** is why the returned flux and the reported
   :math:`\phi` can be at different scales at a truncated exit at all: the
   power iteration renormalises :math:`\phi` to unit production *between*
   the inner solve and the :math:`k`-update.  ``[R]`` that, together with
   the fact that the post-fix reconstruction steps the map from an
   unconverged ITERATE where the pre-fix one re-solved a source built from
   :math:`\phi`, is the plausible reason the :math:`L = 0` truncated rows
   above are LARGER after the fix; it is stated as a hypothesis because
   nothing here measured the decomposition — what is measured is the
   ratio down each column, and it improves at both orders.

   **Lesson.**  ⭐ **A solver's RETURN is a claim, and a claim needs a
   guard whose complement is covered.**  This tree had two honest
   instruments pointed at within-group convergence — a certificate that
   fires when a solve *claims* to have converged, and a defect reporter
   that fires when it *admits* it did not — and their complements did not
   cover the exit: the certificate reads the ITERATE, the reporter returns
   ``None`` on the converged path, and the object the caller is actually
   handed was evaluated by neither.  ⟹ when a routine reports a value it
   did not iterate on — a reconstruction, a post-processing step, a
   projection — ask what evaluates *that object*, and if the answer is
   "the guard that runs when things went wrong", the answer is nothing.
   ⭐ And the structural half: a reconstruction that **re-derives** its
   own source is a twin of the iteration's, with no gate on the seam; a
   reconstruction that **re-evaluates the iteration's own map** cannot
   drift, because there is one source assembly and one map.

.. error-entry:: ERR-084
   :title: One pairing predicate answered two questions with a constituent-identity comparison, so a sentinel ``None is None`` made every pair of 3-D problems equal while every same-data ``from_axes`` pair compared unequal — and the retained Legendre order had three disagreeing spellings, one of them unclamped

   **Status:** ✅ **FIXED 2026-09-12 — consumers campaign step 1, #459**
   (``deacd897`` / ``2c1667b0`` / ``7b4d2b78``).  A Problem's identity is
   the CONTENT of its generating data — one definition at
   :meth:`MaterialMesh._identity_key
   <orpheus.transport.mesh.material_mesh.MaterialMesh>` extended by
   :class:`~orpheus.sn.problem.SNProblem` — and the pairing
   question is a SEPARATE predicate,
   :meth:`~orpheus.transport.mesh.material_mesh.MaterialMesh.same_phase_space`
   (contractibility by content); the retained scattering order is a
   constructor datum of the hub, clamped once, read by every consumer.

   **Failure mode:** **#6 (convention drift)**, twice in one object.
   (a) ``SNMesh.is_same_phase_space`` compared CONSTITUENTS by ``is`` —
   ``mesh is other.mesh``, ``quad is other.quad``, per-mixture ``is`` — so
   at :math:`d \ge 3`, where the legacy mesh adapter is ``None`` on every
   hub, the spatial leg read ``None is None`` and two 3-D problems with
   different cells and extents compared as ONE phase space; at
   :math:`d \le 2` every same-data pair built by two ``from_axes`` calls
   compared as DIFFERENT (each call minted a fresh adapter).  ``[M]``
   ``tests/gates/sn/mesh/test_problem_identity_anchors.py`` recorded both on the
   pre-carve tree.  (b) The retained Legendre order lived on the SOLVER
   (``SNSolver.__init__`` clamped ``min(L, len(SigS) − 1)``), while the two
   adjoint entries bypassed the solver and zero-padded above the stored
   order, and the fixed-source entry handed DSA the raw request:
   ``[M]`` ``solve_sn(3)`` served ``at_order {0, 1}`` while
   ``solve_sn_adjoint(3)`` served ``{0, 1, 3}`` on identical data, with
   :math:`k` agreeing to 1.1e-11 because the padding is exact zeros.
   (c) The leaf datum, :class:`~orpheus.data.macro_xs.mixture.Mixture`,
   had a dataclass-generated ``__eq__`` that RAISED over its arrays at
   :math:`n_g \ge 2` and read ``True`` at :math:`n_g = 1` (a one-element
   array is a bool — a false green on every 1-group fixture), and was
   unhashable and mutable.

   **Hiding mechanism.**  The vacuous leg is reachable only at
   :math:`d \ge 3` (the adapter slot is ``None`` nowhere else), the order
   divergence moves :math:`k` by 1.1e-11 (a value gate is a provable
   non-catcher — only a ROUTE spy on ``TransferKernel.at_order`` can see
   it), and the 1-group false green made the natural first fixture prove
   nothing.  ``[M]`` every generating datum — ``Mixture``, ``Quadrature``,
   ``DiscreteMeasure``, ``AxisMesh``, ``Mesh1D`` — raised on ``==`` and
   ``hash``, so a content key could not have been written without first
   making the data VALUES (frozen, read-only arrays, cached keys).

   **Module:** ``orpheus/sn/problem.py`` (the predicate; the
   order's new home), ``orpheus/transport/mesh/material_mesh.py`` (the ONE
   definition), ``orpheus/data/macro_xs/mixture.py`` (the leaf),
   ``orpheus/numerics/quadrature/directional.py``, ``orpheus/sn/solver.py``
   (``SNSolver.__init__`` and the four entries), ``orpheus/sn/coupled_system.py``,
   ``orpheus/sn/acceleration/dsa.py``, ``orpheus/sn/loss_representation/__init__.py``
   (the interned geometry cache, re-keyed on content and validated on the
   closure CLASS — an instance validation would have rebuilt the σ-free
   table 2 → 6 times per content-equal pair).

   **Caught by:** ``tests/gates/sn/mesh/test_problem_identity_anchors.py`` —
   the positive control at :math:`d = 1, 2, 3` over hubs sharing NOTHING by
   ``is``; per-datum negative legs for both predicates; the closure pair
   that pairs but is not one problem (identity strictly finer than
   contractibility, with a non-vacuity guard); the clamp table
   ``(0, 1, 3, 5) → (0, 1, 1, 1)`` with the P1-library premise asserted so
   the table cannot decay into a ``1 != 1`` false green; the Mode-11 route
   spy on the adjoint entry; the interned cache's ONE-table row — and
   ``tests/gates/data/test_mixture_identity_anchors.py`` (content equality per
   field with an :math:`n_g = 1` negative control; the freeze).

   **Lesson.**  ⭐ **Two questions were hiding under one predicate — *may
   these fields be paired* and *is this the same problem* — and a
   predicate that answers one with the other's evidence is wrong in BOTH
   directions at once.**  Constituent identity (``is``) is the tier that
   lets a save-and-reload never be "the same" and a sentinel be "always
   the same".  ⟹ identity is CONTENT, computed once over immutable data
   (a cached key over a mutable datum is a silent lie the first time a
   test mutates one — ``[M]`` 33 test sites did), and a datum with three
   spellings is a datum with no owner: give it ONE home on the Problem
   and make every consumer READ it.

.. error-entry:: ERR-085
   :title: The 1-D scan sweep memoised its σ-bound collision table on the MESH and read it back with an unvalidated ``getattr``, so a second σ handed to the same strategy was marched with the FIRST σ's tables — the answer was bit-identical to the first sweep's and max-entrywise 3.6× wrong

   **Status:** ✅ **FIXED 2026-09-14 — consumers campaign step 2, unit
   C3b-2** (fork 1, option (ii)).  :math:`\sigma` is no longer an
   *argument of the walk*: it is bound ONCE into a
   :class:`~orpheus.sn.loss_representation.SigmaStratum` that every
   ``sweep`` / ``sweep_transpose`` consumes, and the operator that owns
   :math:`\sigma` holds the binding
   (:attr:`StreamingCollisionOperator.sigma_stratum
   <orpheus.sn.operators.streaming.StreamingCollisionOperator.sigma_stratum>`).
   The hub memo ``_coll_cache`` and the walk's ``_ensure_coll_cache`` /
   ``_ensure_geom_cache`` are **deleted**.  Full account:
   :ref:`sn-sigma-bound-once-at-the-operator`.

   **Failure mode:** **#6 (convention drift)** — definition site versus
   usage site.  The memo was *produced* under an implicit key, "this mesh
   has one :math:`\sigma`", and *consumed* through a door whose signature
   says the opposite, ``sweep(Q, sig_t, …)`` — :math:`\sigma` is an
   argument, so any :math:`\sigma` may arrive.  Nothing reconciled the
   two: ``_OneDimScanWalk._ensure_coll_cache`` read
   ``getattr(self.mesh, "_coll_cache", None)`` and returned it with **no**
   :math:`\sigma` comparison of any kind.  A second σ therefore marched
   the first σ's attenuation and source chains.

   **Root cause.**  The two-stratum sweep cache is a genuine and
   well-founded split — a :math:`\sigma`-free geometry table
   (:class:`~orpheus.sn.sweep.cache.StreamingCoefficientCache`, Stratum 1)
   and a :math:`\sigma`-bound one
   (:class:`~orpheus.sn.sweep.cache.CollisionCache`, Stratum 2) — and
   Stratum 1's memo is correct on a mesh, because the geometry *is* the
   mesh's.  Stratum 2's was written the same way, by analogy, and its key
   is not the mesh: it is the mesh **and** :math:`\sigma`.  The defect is
   one stratum's lifetime borrowed from its sibling's.

   **Measured, on the witness's fixture** (a 4-cell 2-group vacuum slab
   at ``gauss_legendre(4)``, unit source): two sweeps at
   :math:`\sigma_t = 1.0` then :math:`\sigma_t = 5.0` on ONE strategy
   returned ``array_equal`` arrays — the second answer was *identically*
   the first's, which is the statistic-free statement of the bug.
   Against a freshly posed strategy's :math:`\sigma_t = 5` answer the
   error is **3.597** max-entrywise relative, **3.288** in
   :math:`\|\cdot\|_\infty`, **2.378** in :math:`L_2`.  (The C3
   verification delta recorded ``3.573e+00``; that is the first of the
   three statistics, which is why the other two do not reproduce it.)

   **Hiding mechanism.**  Three layers, and the third is the instructive
   one.  (a) No production path ever handed one strategy two
   :math:`\sigma`: every solve poses a fresh
   :class:`~orpheus.sn.loss_representation.LossRepresentation`, so the
   hazard was *unreached* rather than *absent* — a latent defect one
   caller away.  (b) The one path that would have reached it,
   ``SNSolver.rebind_cross_sections``, was deleted at C3a when
   :math:`\sigma_t` became a Problem datum, which **removed the
   trigger and left the mechanism**; the theory page correctly recorded
   the memo as "safe today only because a σ-variant is a different hub",
   i.e. safe by an accident of the caller.  (c) ⚠ The cache gates that
   *do* exist are **count** gates
   (``test_geometry_cache_builds_exactly_once_per_mesh``), and a count
   gate is structurally blind to this class: a stale hit **is** a hit, so
   the instrument that proves the memo is working is the same instrument
   that cannot tell whether it is working *correctly*.  No value gate
   anywhere could see it either — the wrong table produces a wrong flux,
   not an exception, and no shipped fixture compared two σ.

   **Module:** ``orpheus/sn/loss_representation/__init__.py``
   (``_OneDimScanWalk._ensure_coll_cache`` / ``_ensure_geom_cache``, both
   deleted; the ``SigmaStratum`` protocol, ``RawSigmaStratum`` /
   ``ScanStratum`` and the polymorphic ``bind_sigma`` that replace them),
   ``orpheus/sn/operators/streaming.py``
   (``StreamingCollisionOperator.sigma_stratum``), ``orpheus/sn/solver.py``
   (the ``SNSolver.__init__`` cache block and the ``sn_mesh._coll_cache``
   stash, both retired).

   **Caught by:**
   ``tests/gates/sn/sweep/core/test_cache.py::test_two_sigmas_on_one_strategy_give_two_answers``
   — two sweeps at two :math:`\sigma` on ONE strategy, asserting (a) the
   two answers **differ** and (b) the second equals a freshly posed
   strategy's, ``array_equal``.  Leg (a) is the leg that was red
   pre-carve; leg (b) is what makes it a correctness gate rather than a
   "something changed" gate.  The same module's intern row additionally
   asserts ``not hasattr(hub, "_coll_cache")``, so the retired memo
   cannot return by accident.

   **Lesson.**  ⭐ **A memo whose key is IMPLICIT is a contract nobody
   wrote down, and the door's signature is the place the contradiction
   shows.**  ``_coll_cache`` was keyed "per mesh" while it was consumed
   through a parameter that says "per call"; the two statements cannot
   both be true, and no test can be written for a key that was never
   stated.  ⟹ when a cached quantity depends on an **argument**, do not
   validate the argument against the cache — **invert the dependency**:
   make the caller bind the argument into an object and hand it in, so
   the mismatch is not detected but **unspellable** (``coding-elegance``
   Pattern 4).  The corollary for the audit is the sharper half: a
   **count** gate over a cache proves the cache is *used* and is
   structurally incapable of proving it is *right*; a cache whose key has
   a datum in it owes a second gate that varies that datum.

.. error-entry:: ERR-086
   :title: The fifth SN public entry returned truncated and gauge-singular solves in SILENCE — it bypassed the hoisted warning site its four siblings share, and the emission-site count gate pinned the inventory that excluded it

   **Status:** ✅ **FIXED 2026-09-17 — consumers campaign step 3, unit
   U2.**  :func:`~orpheus.sn.solver.solve_sn_multiplying_source` now calls
   :func:`~orpheus.numerics.convergence.warn_if_unconverged` and
   :func:`~orpheus.sn.operators.loss_kernel_gauge.warn_if_gauge_freedom`
   from its own public frame, like its four siblings, and the count gate
   that had pinned the old inventory reads **8** emission sites rather
   than 7.  Full account:
   :ref:`sn-subcritical-multiplying-source`.

   **Failure mode:** **#6 (convention drift)** — definition site versus
   usage site.  The convention was authored, measured and documented at
   #340 N4.7 (2026-08-11): *the emission lives in the PUBLIC entry, never
   in the private arm it dispatches to*, because
   :func:`~orpheus.numerics.convergence.warn_if_unconverged` uses
   ``stacklevel=3`` and from inside an arm frame 3 is ``sn/solver.py``'s
   own dispatch line — the warning would name a file the caller did not
   write.  The fifth entry was added afterwards, and it did not adopt the
   convention: it returned the private SI arm's
   :class:`~orpheus.sn.solution.Solution` **directly**, so no emission
   site existed on that path at all.

   **Root cause.**  The entry is genuinely a *lowering* of
   :func:`~orpheus.sn.solver.solve_sn_fixed_source` — same splitting,
   same exits, the production added as one more lagged gain — and it was
   built by calling the same private arm.  Everything that lives **in the
   arm** was therefore inherited correctly, including the exit gauge's
   mutation.  Everything hoisted **out of the arm into the public entry**
   was not, and the two halves are invisible to each other: the arm's
   correctness and the entry's audibility are separate properties of one
   call chain, and "this entry IS that lowering" is a true sentence about
   the first that says nothing about the second.

   **Measured, on the step-3 anchors** (each row a sibling pair over ONE
   hub, so the contrast is the measurement and not a fixture difference):

   * **truncated solve** — a two-region 2-group slab (:math:`L = 4`,
     ``gauss_legendre(8)``, 8 cells, hub :math:`k = 0.907457573`,
     ``inner_tol = 1e-12``, ``max_inner = 5``, so ``fully_converged`` is
     ``False``): the multiplying entry emitted **0 warnings** while
     :func:`~orpheus.sn.solver.solve_sn_fixed_source` on the same deck
     emitted :class:`~orpheus.numerics.convergence.ConvergenceWarning`.
     ``[M]`` post-fix the same call emits ``ConvergenceWarning``.
   * **gauge-singular solve** — an all-reflective :math:`(3, 4)` Cartesian
     box at ``level_symmetric(sn_order=4)`` carrying a **dilute fissile**
     mixture, which is the only way to satisfy both preconditions at once
     (``gauge_freedom(hub).present`` needs :math:`\ge 2` reflective axis
     pairs; the entry REFUSES a supercritical hub before it could warn,
     and an all-reflective box of any library mixture is supercritical —
     ``[M]`` :math:`k_\infty = 1.875` for mixture ``A``).  The multiplying
     entry **gauged 6.08e-02 of its trace and emitted 0 warnings**, while
     the fixed-source sibling on the identical hub gauged the same
     fraction and emitted
     :class:`~orpheus.sn.operators.loss_kernel_gauge.GaugeFreedomWarning`.
     ``[M]`` 2026-09-17, post-fix, both entries emit ``GaugeFreedomWarning``
     and both certificates read ``Measured`` —
     ``6.080482952830886e-02`` (multiplying) against
     ``6.080482952830706e-02`` (fixed-source) at ``inner_tol = 1e-11``,
     ``inner_schedule="gauss_seidel"``.

   **Hiding mechanism.**  Three layers, and the second is the instructive
   one.

   (a) **No value was wrong.**  The returned flux, :math:`k` and the
   certificate's own numbers were all correct; what was missing was the
   *statement that the solve had not converged*.  A defect whose symptom
   is silence has no value gate anywhere that can fail on it.

   (b) ⚠ **The silence was GATED AS CORRECT.**
   ``tests/gates/cross_method/test_family_convergence_contract.py``'s
   ``test_every_call_site_is_public_and_states_its_balance`` is an AST
   census of ``warn_if_unconverged`` call sites across the four families,
   and it asserted ``len(sites) == 7`` with the comment *"4 SN
   entries"* — the inventory that existed when the gate was written.  A
   **count gate over an inventory pins whatever inventory it was written
   against**, so a new member that forgets the convention leaves the
   count right and the tree wrong; worse, the gate's own message named
   the four entries explicitly, so the fifth's absence read as
   intentional to every later reader.  Its *other* assertion — that no
   call site is private — was live and correct throughout, which is the
   ``vv-principles`` #17 granularity shape one tier up: a gate carrying
   two assertions is two claims, and a green reading reports the one that
   bites.  Read the assertions separately, or the sound half vouches for
   the stale one.

   (c) **The entry ledger's declared inheritance covered the wrong
   half.**  ``tests/gates/sn/solve/test_every_entry_gauges_its_trace.py``
   *does* derive its entry list from the module, so the fifth entry could
   not hide from it — but its ledger row says the entry "gauges its trace
   on that same exit path, which the fixed-source rows above exercise",
   which is true of the **mutation** (the gauge lives in the arm) and
   says nothing about the **warning** (which does not).  A declared
   inheritance is only as narrow as the property it names.

   **Module:** ``orpheus/sn/solver.py``
   (:func:`~orpheus.sn.solver.solve_sn_multiplying_source` — the two
   hoisted calls, reading
   :attr:`ExitReport.balance
   <orpheus.numerics.outcome.ExitReport.balance>` and
   :attr:`ExitReport.gauge
   <orpheus.numerics.outcome.ExitReport.gauge>` off the Solution
   about to be returned, so "the warning and the returned object describe
   the same solve" stays a theorem).

   **Caught by:**
   ``tests/gates/sn/solve/test_subcritical_multiplying_source.py::test_a_truncated_multiplying_solve_is_AUDIBLE_like_its_sibling``
   (``@pytest.mark.catches("ERR-086")``) — the truncated slab above,
   asserting the multiplying entry emits ``ConvergenceWarning`` *and*
   that the sibling does, so the row is a contrast rather than a bare
   existence claim; and its gauge companion
   ``::test_a_gauge_singular_multiplying_solve_is_AUDIBLE_like_its_sibling``
   on the dilute-fissile :math:`(3,4)` box, which is the only fixture
   where both preconditions hold at once.  The emission-site census
   (``tests/gates/cross_method/test_family_convergence_contract.py``) is the
   *structural* companion, and its count now reads 8.

   ⚠ Neither catcher may assert on the balance defect's **magnitude**: it
   is a diagnostic, never a threshold (#340 N5 — the benign and
   corrupting populations overlap :math:`4.64\times`).  What is
   assertable is that a warning was emitted, by which category, and from
   which frame.

   **Lesson.**  ⭐ **A cross-cutting concern hoisted OUT of a shared
   helper is exactly the thing a new caller of that helper will not
   inherit — and a COUNT gate over the emission sites certifies the
   omission instead of catching it.**  Hoisting was the right repair for
   #340 N4.7's ``stacklevel`` defect (a frame count asserted at a call
   site rots the moment a helper is interposed), and it moved the
   obligation from the arm, where it was automatic, to every public
   entry, where it is a thing to remember.  ⟹ two corollaries, both
   cheap.  **Assert the PROPERTY, not the count**: a census gate over a
   family should derive its expected set from the same predicate that
   discovers the family (as
   ``test_every_entry_gauges_its_trace.py::test_no_public_entry_is_unaccounted_for``
   does — it compares a *discovered* set against a ledger, so a new entry
   fails the gate until someone writes its row), never from a literal
   that was correct once.  And **when a ledger row declares an
   inheritance, it must name the property inherited**: "it shares the
   exit path" is not "it warns", and the difference is the whole of this
   entry.

.. error-entry:: ERR-087
   :title: A per-material cell index spelled ``(Ellipsis, *idx)`` let ``Ellipsis`` absorb the leading axes greedily, so under a trailing spatial-moment axis the cell arrays landed on the last axes — bit-identical for every scalar-moment tensor, an ``IndexError`` on a rectangular grid, a silent wrong value on a small square one

   **Status:** ✅ **FIXED 2026-06-28** (``0b3275d``, #276 A2) in the four
   ``MaterialXSField`` moment-scatter verbs, which pinned the leading
   axes explicitly, ``(slice(None), slice(None), *idx)``; the verbs
   retired into the ONE per-material loop of
   :class:`~orpheus.transport.material_field.TransferMaterialField`
   (``_moment_blocks``) at step 3c (``81e9e7e1``, 2026-08-30), where the
   count of leading axes is a property of the angular head, read off it:
   ``(slice(None),) * rank + tuple(idx)``.  Catalogued 2026-09-22, fifteen
   weeks after the fix, from the memory distillation's uplift queue: the
   fix commit called the defect "latent" and shipped it beside a feature,
   so no investigation closed on it and no entry was written.

   **Date:** latent since the moment-scatter verbs were written; fixed
   2026-06-28; catalogued 2026-09-22.
   **Module:** ``transport`` (``material_field.py``,
   ``TransferMaterialField._moment_blocks``; formerly
   ``mesh/material_xs_field.py``'s ``apply_legendre_scattering_moments``,
   its ``_transpose``, ``apply_n2n_moments`` and its ``_transpose``).
   **Failure mode:** **#2 (variable/axis swap)**, gated by the PRESENCE
   of a spectator axis rather than by any value.

   **What happened.**  numpy expands ``Ellipsis`` to as many full slices
   as the array has axes left over, counted from the FRONT, so in
   ``x[(Ellipsis, ix, iy)]`` the two index arrays are applied to the LAST
   two axes.  For a moments block ``(2ℓ+1, ng, nx, ny)`` those are the
   spatial axes, the intended target.  Add the linear-discontinuous
   scheme's trailing per-cell spatial-moment axis,
   ``(2ℓ+1, ng, nx, ny, 2^d)``, and the last two axes are ``(ny, 2^d)``:
   the x-cell array indexes the y axis and the y-cell array indexes the
   moment axis.  On a rectangular grid some x-cell index exceeds ``ny``
   and numpy raises; on a grid where every x-cell index is below ``ny``
   and every y-cell index below ``2^d`` (a :math:`4 \times 4` grid under
   2-D LD) the gather succeeds on the wrong cells and the verb returns a
   wrong value in silence (``[M]`` 2026-06-28, the investigator's probe:
   43 % relative error on an asymmetric two-material map).

   **How it hid.**  Every scalar-moment test is structurally blind: with
   no trailing axis ``Ellipsis`` expands to exactly the two spatial
   slices, the two spellings are bit-identical, and the whole non-LD
   battery — the 0-ULP scattering canary included — passed on both.  The
   LD path that carries the axis was not yet routed through the frame
   transpose when the verbs were written, so nothing exercised the
   defective branch; it was found by READING, while building
   ``full_scatter_kernel`` (#276 A2), not by a red.

   **Caught by:**
   ``tests/gates/transport/test_material_field.py::TestIndependentReference::test_moment_source``
   (``@pytest.mark.catches("ERR-087")``).  Its ``LD-2^d=4`` rows hand a
   ``(L+1, 2L+1, ng, 6, 1, 4)`` moments tensor over the :math:`(6, 1)`
   two-material grid, so the greedy spelling lands the x-cell array on the
   y axis of size 1 and raises.  ``[M]`` 2026-09-22, re-dropping
   ``cells = (Ellipsis, *idx)`` at ``_moment_blocks`` under ``python -O``:
   **4 failed** (``IndexError: index 1 is out of bounds for axis 2 with
   size 1`` — the two ``LD-2^d=4`` rows of this test and the two of
   ``TestFlatAngularHead::test_moment_source_on_a_flat_head``), **11
   passed** (every scalar row: the blind class, measured).  The transpose
   verb rides the same ``_moment_blocks`` body, so the one catcher covers
   both verbs.

   **Lesson.**  ⭐ ``Ellipsis`` is greedy from the front and silent about
   how many axes it took; a fancy index that must land on NAMED axes pins
   every leading axis explicitly, and the number of leading axes is a
   property of the tensor's HEAD, read off it, never a literal.  A test
   battery whose tensors never carry the spectator axis certifies nothing
   about the indexing under it: every verb's gate carries one
   trailing-axis row (the ``sm`` parametrization here), and a fix commit
   that calls a defect "latent" owes the catalogue its entry in the same
   commit.  → numerical-bug-signatures Signature 11.

.. error-entry:: ERR-088
   :title: The first face-transmission algebra of record built its step "control" with diamond's weights, so its step transmission was 2/(2+τ) at d = 1 instead of 1/(1+τ) — a proof about a matrix that is not step, while the page beside it stated step correctly

   **Status:** ✅ **FIXED 2026-09-23** at ``8ff942f9``, by retirement.  The module
   ``derivations/sn_dd_face_transmission.py`` is deleted, together with
   the repository-root ``derivations/`` it was the last file of.  Its
   successor,
   :mod:`orpheus.derivations.discrete.sn.face_transmission`, types no
   closed form: every closure's cell is integrated from its
   Petrov--Galerkin weak form, and the page's closed forms are checked
   against the derived transmission
   (:func:`~orpheus.derivations.discrete.sn.face_transmission.derive_page_closed_form`).
   Full account: :ref:`sn-face-transmission`.

   **Date:** written 2026-08-09 (``adc887d6``, for #341); found and
   retired 2026-09-23, while its successor was being written.
   **Module:** ``derivations`` (the retired
   ``derivations/sn_dd_face_transmission.py``; the successor is
   ``orpheus/derivations/discrete/sn/face_transmission.py``).
   **Failure mode:** **#6 (convention drift)**.  The weight
   :math:`w_a = 2|\mu_a|A_a` is diamond's: its factor 2 comes from the
   diamond closure, :math:`\psi^{\rm out} - \psi^{\rm in} = 2(\psi_c -
   \psi^{\rm in})`.  The module defined it once and reused it at a usage
   site whose closure needs :math:`w'_a = |\mu_a| A_a`.  It is not #3
   (missing factor): no factor that belongs in step's formula was
   dropped; a factor that belongs to another closure's convention was
   carried in.

   **What happened.**  The module proved two claims about a single
   Cartesian cell in :math:`d` dimensions.  Claim 1, diamond's
   transmission :math:`\Sigma_{\rm DD} = (2/D)\,\mathbf 1 w^{\mathsf T} -
   I` with :math:`D = \Sigt{}V + \sum_b w_b`, and its spectrum
   :math:`\{1 - 2\Sigt{}V/D\} \cup \{-1\}^{d-1}`, is correct.  Claim 2, the
   step control, built :math:`\Sigma_{\rm step} = (1/D)\,\mathbf 1
   w^{\mathsf T}` with the same :math:`w` and :math:`D`.  Step's own
   balance, :math:`\sum_a |\mu_a| A_a(\psi_c - \psi^{\rm in}_a) +
   \Sigt{}V\psi_c = 0`, gives :math:`(1/D')\,\mathbf 1 w'^{\mathsf T}` with
   :math:`w'_a = |\mu_a| A_a` and :math:`D' = \Sigt{}V + \sum_b w'_b`.  Per
   unit volume at :math:`\Sigt{} = 1`, with :math:`g_a =
   |\mu_a|/\Delta_a = 1/\tau_a`, the module's matrix is
   :math:`2g_b/(1 + 2G)` where step's is :math:`g_b/(1 + G)`; at
   :math:`d = 1` that is :math:`2/(2 + \tau)` against :math:`1/(1 + \tau)`.
   So the lead eigenvalue the module published for step,
   :math:`(D - \Sigt{}V)/D = 2G/(1 + 2G)`, is not step's
   :math:`G/(1 + G)`.  The qualitative claim survived: the matrix is still
   rank one with no :math:`-I`, so :math:`\{0\}^{d-1}` and the absence of
   :math:`-1` hold for any positive weights.  No production code or
   published number consumed the wrong formula.

   **How it hid.**  Four layers, each sufficient on its own.
   (1) *Nothing ran it.*  The repository-root ``derivations/`` had no
   ``__init__.py`` and pytest did not collect it; the one gate that read
   the file checked only that its imports resolve, statically.  Its
   checks were bare ``assert`` statements, which ``python -O`` strips,
   and the page's label for the claim carried a ``documented`` sentinel
   and no ``verifies`` edge.
   (2) *Its three instruments shared one construction* (instrument
   doctrine X4): the structural proof, the characteristic-polynomial
   cross-check and the numeric spot check each built
   :math:`(1/D)\,\mathbf 1 w^{\mathsf T}` from the same :math:`w`, so
   their agreement certified the algebra of the matrix, never that the
   matrix was step.
   (3) *The claim it was cited for is inside the defect's stabiliser.*
   The page used step to show that the :math:`d - 1` undamped modes belong
   to diamond, and "rank one, no :math:`-I`, so :math:`\{0\}^{d-1}`" is
   invariant under any rescaling of :math:`w`.  Flat-flux preservation is
   blind to it as well: the wrong step still passes a uniform flux
   through unchanged.
   (4) *The page stated step correctly* (with :math:`w'` and :math:`D'`),
   so a reader of the page saw the right formula while the algebra of
   record proved a different one: a single-source divergence between the
   two surfaces that were supposed to be one.  It was found by reading,
   when the successor derived step from its weak form and its 1-D
   transmission came out :math:`1/(1 + \tau)`.

   **Caught by:**
   ``tests/gates/transport/spatial/test_face_transmission_symbolic.py::test_step_1d_is_one_over_one_plus_tau_not_the_predecessors_two_over_two_plus_tau``
   (``@pytest.mark.catches("ERR-088")``): step's :math:`d = 1`
   transmission at four optical thicknesses against the balance solved by
   hand in :class:`fractions.Fraction`, with a first leg asserting the
   hand value differs from :math:`2/(2+\tau)`, so the row can tell the two
   apart.  ``[M]`` 2026-09-23, re-dropping the predecessor's step
   (:math:`A = 1 + 2G`, :math:`E = 2g`, :math:`R = \mathbf 1`,
   :math:`D = 0`) into the module's cell response in-process under
   ``python -O``: **17 of the file's 107 rows red**, all four rows of this
   test among them; the other 13 are step rows of the realization, the
   conserved mode, the stability function, the particle balance and the
   page closed form.  Every diamond and LD row stays green, and so do
   step's flat-flux rows and its A-stability certificate row, since the
   predecessor's :math:`2/(2+\tau)` is itself an A-stable function that
   passes a flat flux.  The unmutated control reads 107 of 107 passed.

   **Lesson.**  ⭐ A control computed from the case it controls for is
   not a control: when an algebra of record contrasts two closures, derive
   each from its own balance, never by editing one closure's formula into
   the other's, and check the result against the published page by a
   test, because a module and the page that cites it are two surfaces and
   drift apart silently.

.. error-entry:: ERR-089
   :title: ALPHA_MAP read the pencil's eigenvalue with the power iteration's convention: it returned α = −1/μ where the pencil's μ is −α

   **Status:** ✅ **FIXED 2026-09-25** (#405 step 2, P1; found by the
   elegance review of the posing sequence,
   ``.claude/plans/posing_sequence.md``).  No hub mints an α posing yet, so
   no solve ever returned the wrong value; the defect sat in the shipped map
   that the first α posing would have used.

   **Failure mode:** **#6 (convention drift)**.  The corpus writes
   :math:`\mu` for two different eigenvalues.  The theory tables
   (the posing table beside :eq:`eigen-alpha-derivation`) use
   the eigenvalue of :math:`A^{-1}M`, the power iteration's, where
   :math:`k = \mu` and :math:`\alpha = -1/\mu`.
   :class:`~orpheus.numerics.posing.SpectralMap` uses the eigenvalue of the
   PENCIL, :math:`A\psi = \mu M\psi` (the point where
   :meth:`~orpheus.numerics.pencil.OperatorPencil.at` is singular), where
   :math:`k = 1/\mu` and, for the prompt-α pencil
   :math:`(L+C-S-N_{2n}-F-B,\ T = 1/v)`, :math:`\alpha = -\mu`.
   :data:`~orpheus.numerics.posing.K_MAP` was written in the pencil's
   convention; :data:`~orpheus.numerics.posing.ALPHA_MAP` copied the
   table's formula.

   **Measured:** on the 0-D prompt-α pencil of mixture ``A`` 2-group with
   :math:`1/v = (1/3, 1)`, the old map's residual
   :math:`(A - \mu(\alpha)\,T)\psi` at the physical α does not vanish and
   its Rayleigh quotient is not α; the fixed map's residual is at rounding
   and its Rayleigh quotient equals α to :math:`10^{-12}` relative
   (``[M]`` 2026-09-25).  The elegance review's 1×1 probe read α = −1.5
   true against −0.667 from the old map.

   **Hiding mechanism.**  (a) **No producer:** nothing minted an α
   posing, so no value anywhere could be wrong.  (b) **The map's internal
   laws hold for a wrong map:** its round trip
   ``inverse(forward(μ)) == μ`` and the agreement of ``of_quotient`` with
   ``forward(a/m)`` are satisfied by the ``−1/μ`` map too; only the
   physical equation the map names can refute it, and no test posed that
   equation.  (c) The one test that used ``ALPHA_MAP``
   (``tests/gates/numerics/test_outcome.py``) checks that ``keff`` is
   refused under a non-k map, which any map passes.

   **Module:** ``orpheus/numerics/posing.py`` (``ALPHA_MAP``:
   ``forward = −μ``, ``inverse = −α``, ``of_quotient = −a/m``).

   **Caught by:**
   ``tests/gates/numerics/test_posing.py::TestLawEachSpectralMapReadsThePencilsEigenvalue::test_law_the_alpha_map_solves_the_alpha_equation``
   (``@pytest.mark.catches("ERR-089")``): α is computed from the physical
   equation alone, :math:`\alpha = -(A\psi)_g/(T\psi)_g`, never from the
   map, and the posing's residual and Rayleigh quotient must agree with it.
   Re-installing the old map in process reddens exactly this row; its k
   sibling stays green.

   **Lesson.**  A symbol that names two eigenvalues (here :math:`\mu`)
   makes every formula copied across the two conventions look right.  A
   spectral map is pinned only by the physical equation it names, never by
   its own round trip; each shipped map carries a gate that solves that
   equation from its definition.

.. error-entry:: ERR-090
   :title: The multi-region trajectory-resolvent references fitted ONE cubic spline to the emission density across the material interfaces, so they converged in n_r at about first order and non-monotonically; the cross-checks built on them read 2 % of reference error as agreement

   **Status:** ✅ **FIXED 2026-09-26** (W2 on the red
   ``test_phase_e_trajectory_resolvent_flux_shape_crosscheck[cyl_2g_3reg_folded_4x8_dd_n40]``;
   #516 holds the part that remains, the angular rules' tangency kinks).

   **Failure mode:** none of the six AI modes: a numerical-method defect in
   a **reference** (``vv-principles`` anti-pattern #6, reference
   contamination).  The isotropic emission density of a
   piecewise-homogeneous medium jumps at every material interface, because
   the cross sections do.
   ``MultiRegionSphereChordOracle`` and ``MultiRegionCylinderChordOracle``
   (in ``trajectory_resolvent/chord_oracle.py``, retired at P1 step (e2) of
   the characteristic reference campaign) reconstructed it along each chord with one ``CubicSpline`` through every
   radial node.  A smooth cubic fitted across a jump overshoots on both
   sides; refining the grid narrows the overshoot and leaves its amplitude,
   so the chord integrals converge only as the width.

   **Measured** (``[M]`` 2026-09-26, the heterogeneous closed problems of
   ``test_phase_c_crosscheck.py``: fuel A | moderator B | fuel A at 0.5,
   1.5, 2.0 cm, 2 groups, reflective).  Sphere, :math:`n_\mu = 24`,
   :math:`n_r` = 12, 24, 36, 48, 72: one spline 1.350151, 1.358083,
   1.361371, 1.379031, 1.380103; one spline per region 1.378110, 1.383737,
   1.381917, 1.381293, 1.381381.  Cylinder at a 4 by 8 angular grid: one
   spline 1.10928, 1.15547, 1.16212, 1.16557, 1.16541; per region 1.16881,
   1.16994, 1.16987, 1.16944, 1.16966.  At the resolutions the
   cross-checks used, the cylinder's eigenvalue moved from 1.20693 to
   1.23104 (the discrete-ordinates solve converges to 1.23175) and the
   sphere's from 1.35808 to 1.38374 (discrete ordinates: 1.38108, the recorded 1.381079639…).  Against
   the published Garcia 2021 Table 5 fixed-source sphere the largest
   interior error fell from 6.9e-3 to 1.05e-3.

   **Hiding mechanism.**  (a) **No radial ladder.**  The cylinder
   reference's Gate 6 refined the chord, azimuthal and axial rules, never
   :math:`n_r`, and the sphere's had no refinement gate at all.  The theory
   page recorded the interpolation as a "known prototype limitation" with
   a follow-on fix, and no one measured what it did to the eigenvalue.
   (b) **Loose bounds absorbed it.**  The Garcia 2021 rows carried a 15 %
   band within 2 cm of an interface; the cylinder reference's own
   interface-continuity gate (Gate 4) had its ceiling relaxed from 1e-2 to
   5e-2 on 2026-05-12 to absorb a 2.85e-2 jump it called the
   "spline-extrapolation floor" (it was this defect; the gate still cannot
   catch it, because the honest jump is not converged in :math:`n_r`:
   2.0e-2, 1.9e-3, 1.9e-2, 1.3e-2 at 24, 36, 48, 72); the SN cross-checks carried 2 %
   (sphere) and 3 % (cylinder) on k and 8 % / 12 % on the shape, none
   derived from a measured reference error.  (c) **Two test defects
   agreed with it.**  The Phase D sphere row compared the reference with a
   hand-typed SN eigenvalue, 1.3578153, frozen at 718f5680 on 2026-05-12
   and stale since e30d8d14 ten hours later (the snapshot has held
   1.3816447 since); the one-spline reference at :math:`(24, 24)` read
   1.35808, so the row reported 2e-4 agreement between two wrong numbers.
   The Phase E rows evaluated the reference at uniformly spaced cell
   centres, while the snapshot meshes are equal-volume (sphere) and
   equal-area (cylinder), the default of ``RegionMesh`` (retired at P1
   step 3b of #405) since b5e85c2d; that
   put a persistent 4 % (sphere) and 2 % (cylinder) error into the shape
   metric that no refinement could remove, and it read as the SN solve's.
   (d) The red that surfaced it was the cylinder Phase E row, which reddened
   at 3dda18ca (2026-08-11) for a real reason (the discrete-ordinates
   solve's 4 by 8 angular error doubled under the ω partition) and was not
   re-run because it is ``slow``.

   **Module:** ``orpheus/derivations/continuous/trajectory_resolvent/chord_oracle.py``
   (retired with its family at P1 step (e2), 2026-10-10). The fix was
   ``_regionwise_cubic_spline``, one spline per region, called by both
   multi-region oracles, each chord segment reading its own region's
   piece.

   **Caught by**, since the family's retirement:
   ``tests/gates/derivations/test_characteristic_transport.py::test_the_outflow_of_a_per_region_polynomial_is_its_line_integral_attenuated_to_the_exit``
   (T1: a line's outflow against an mpmath line integral of a per-region
   cubic that jumps at both interfaces, 1e-13 relative) and
   ``tests/gates/derivations/test_characteristic_reading.py::test_garcias_case_1_per_point``
   (Garcia 2021 Case 1 per point of Table 5, within the table's rounding
   plus ten times the reference's own ladder step). On the characteristic
   reference the defect class is unspellable: the emission is a
   per-panel polynomial and ``PanelBasis`` refuses panel ends that do not
   refine the body's breakpoints. ``[M]`` 2026-10-10 (the step (e1b)
   battery, ``scratch/characteristic_architecture/p1_step_e/ta_e1b/``): with
   the interior interfaces not made panel ends, 24 of 24 T1 rows red by
   that refusal; with the panels' region assignment shifted so that one
   piece straddles an interface (arm ``err090-panel-region-shifted``), 22
   of 24 red by value, the two green rows the declared b = 1.7 sphere
   lines.

   The catchers before the retirement were
   ``test_mr_oracle_first_leg_matches_the_line_integral`` (the
   ``test_trajectory_resolvent_regionwise_source`` module; the oracle at
   zero reflectivity against an independent ``scipy.integrate.quad`` line
   integral of a piecewise-cubic density: honest 3.0e-10 / 8.0e-10, one
   spline 5.3e-2 / 6.7e-2), ``test_mr_sphere_k_converges_in_n_r`` (the
   ``test_peierls_greens_function_mr`` module; the increment ratio on
   :math:`n_r = 24, 36, 48`: 0.34 per region, 5.4 with one spline, against
   the first-order 0.5) and ``test_garcia_case1_phi_matches_at_point``
   (the ``test_peierls_greens_function_garcia2021`` module; at r = 5.0 and
   5.5 cm under the re-derived 3e-3), all then under
   ``tests/gates/derivations/`` and retired with the family. Each
   re-installation of the one-spline interpolant in process reddened them.

   **Lesson.**  A reference is a discretisation with its own convergence,
   and a "known limitation" recorded without its measured effect on the
   compared quantity is an unbounded reference error.  A reference that
   enters a gate first shows, on every axis it discretises, a ladder whose
   rate and remaining error are measured; the gate's tolerance is then
   derived from that error (at least ten times it), never from the
   reading.  The SN side of a comparison is read from the artefact that
   pins it, and the comparison is made on the SUT's own cells.

   **Since #405 P2 step 7b.2.3** (2026-10-03, ``a21b6f8e``, branch
   ``feature/reference-uncertified-reading``).  The rows this entry's
   hiding mechanism names are re-posed on the reference architecture
   (:ref:`verification-reference-architecture`): the multi-region sphere
   and cylinder are reference solutions with no certificate, because the
   family derives no bound on its own error (#566; the cylinder also
   #516).  The phase C sphere k and shape rows are explicit
   ``compare_uncertified`` comparisons at their 2026-09-26 tolerances, the
   shape row reading the reference's natural extension
   (:ref:`characteristic-origins-history-reading`) instead of the nodal
   spline; the cylinder rows are strict xfails on the verification verbs'
   refusal (``ReferenceNotValid``).  None is a verification claim.  The
   lesson's ladder is re-scoped by the user's ruling of 2026-10-03 that no
   ladder certifies: a measured ladder is the documented provenance of a
   tolerance and falsifying evidence against a reference, never a bound,
   and the tenth-of-the-tolerance floor binds a derived bound only.
   `[M]` (the step-7b.2.3 battery) re-installing the one-spline reference
   still reddens the sphere k row (reference k 1.3702), while the shape
   row stays green (2.38e-3 against its 4.98e-3), as recorded on
   2026-09-26.

   **Since P1 step (d)** of the characteristic reference campaign
   (``d9425977``, 2026-10-10) the phase C, standoff and unified rows
   compare against the characteristic reference
   (:ref:`characteristic-sn-rows`), so a re-installed one-spline
   interpolant no longer reaches them. Step (e2) (2026-10-10) deleted the
   trajectory-resolvent family and the three gates that caught the defect
   in it; the characteristic reference's catchers are named above.


.. error-entry:: ERR-091
   :title: Billiard's multi-region-sphere fixed-source arm reported one group and returned group 0 as the scalar flux, on every multi-group source

   **Status:** ✅ **FIXED 2026-09-29, P1 step 2b** of the reference-solution
   campaign (``.claude/plans/reference_cache.md``), found by the qa review
   of that step.

   **Module:** ``orpheus/derivations/continuous/trajectory_resolvent/billiard.py``
   (``_dispatch_fixed_source``, the ``sphere_mr`` arm), retired with its
   family at P1 step (e2) of the characteristic reference campaign (#405,
   2026-10-10).

   **Failure mode:** **#3 (missing factor)**, in its reduction form: a sum
   over the group axis replaced by one of its terms.

   **What happened.**  The arm read the group count as
   ``np.asarray(external_source).reshape(-1, 1).shape[1]``, which is 1 for
   every array: reshaping to one column fixes the second dimension at 1.
   It then filled the shared :class:`~orpheus.derivations.common.solution_types.FluxSolution`'s
   one-dimensional ``scalar_flux`` with ``phi_g[0]``, the first group's
   flux. On a two-group source the result claimed one group, and its
   scalar flux was the fast flux alone. The per-group fluxes were
   correct, in the metadata.

   **How it hid.**  The arm was unreachable: ``Billiard`` inferred only a
   slab, a sphere or a cylinder from its geometry, so no constructor could
   produce the ``sphere_mr`` kind (#421), and ``solve_fixed_source`` could
   only raise. P1 step 2b made the multi-region sphere reachable, and
   exposed the arm's first successful path to review. A one-group source
   was also blind: ``n_groups = 1`` and ``phi_g[0]`` are both right there.

   **Fix.**  The group count is the solution's own,
   ``np.atleast_2d(res.phi_g).shape[0]``, and the scalar flux is the TOTAL
   scalar flux, the sum over groups. The schema carries one scalar flux,
   and the total is the named quantity it can carry; the per-group fluxes
   stay in the metadata (``phi_g``).

   **Caught by**, since the family's retirement:
   ``tests/gates/derivations/test_characteristic_reference.py::test_a_multigroup_source_answers_every_group``
   (the old row's two-region sphere and two-group source, posed on the
   characteristic reference). Three exact legs: the answer's flux holds one
   row per group; the flux integral of a weight in both groups is the sum
   of the two groups' integrals, and the two differ; a source in group 1
   alone, on a body without upscatter, leaves group 0 exactly 0 at points
   and integrated. ``[M]`` 2026-10-10 (the step (e1b) battery,
   ``scratch/characteristic_architecture/p1_step_e/ta_e1b/``): group 0's
   point reading returned for every group reddens it (1 of the 5 rows in
   the run, this row alone); the flux integral reduced to its
   group-0 term reddens it and the four rows of the reference's source door
   (5 of 5).

   The catcher before the retirement was
   ``test_billiard_sphere_mr_fixed_source_reports_every_group`` (the
   ``test_reference_body`` module under ``tests/gates/derivations/``; a
   two-group fuel / moderator sphere), deleted with ``Billiard``. Its
   mutation witness: restoring ``phi_g[0]`` as the scalar flux reddened it
   (P1 step 2b's battery,
   ``scratch/reference_architecture/p1step2b/mut/mut_laws.py``, arm
   ``err087``).

   **Lesson.**  ⭐ **An arm no constructor can reach is untested code,
   whatever it looks like: making it reachable is the moment its first
   success path is reviewed, not a routing change that inherits a working
   body.** A reshape that sets the dimension it then reads is a constant,
   and a reduction replaced by its first term is invisible on the one-term
   case every smoke test uses.

.. error-entry:: ERR-092
   :title: V_fn2.1 certified a typo in Sood's Eq 28 (2003 Eq (A.11)) by comparing the derivation with a mis-transcription of the equation

   **Status:** ✅ **FIXED 2026-09-29, P1 step 2b** of the reference-solution
   campaign (``.claude/plans/reference_cache.md``), found while re-citing
   the Sood registry to the 2003 edition.

   **Module:** ``orpheus/derivations/continuous/fn_method/origins/k_inf_derivations.py``
   (``derive_kinf_2g_general_from_matrix``, V_fn2.1), with the claim
   repeated in ``fn_method/multi_group/k_inf.py`` (``compute_kinf_2g_general``),
   the registry note on ``PU-2-0-IN``, and the theory pages
   :doc:`/theory/references/fn_method` and
   :doc:`/theory/references/sood_registry`.

   **Failure mode:** **#2 (variable swap)**, in the transcription of a
   published equation: the two :math:`\Sigma_g^{\rm rem}` factors of
   Sood's two-group :math:`k_\infty` (1999 Eq 28, 2003 Eq (A.11)) were
   exchanged between the :math:`\chi_1` and :math:`\chi_2` terms.

   **What happened.**  The module typed "Eq 28 as printed" (2003 Eq (A.11)) with
   :math:`\chi_1` paired to :math:`\Sigma_1^{\rm rem}\,\nu_1\Sigma_{1f}` and
   :math:`\chi_2` to :math:`\Sigma_2^{\rm rem}\,\nu_2\Sigma_{2f}`. The report
   prints :math:`\chi_1` with :math:`\Sigma_2^{\rm rem}\,\nu_1\Sigma_{1f}` and
   :math:`\chi_2` with :math:`\Sigma_1^{\rm rem}\,\nu_2\Sigma_{2f}`, which is
   exactly the non-trivial root of :math:`\det M(k) = 0`. The gate derived
   that root, found it different from the mis-transcription, and recorded
   ``pass_eq28_typo_confirmed``. The code, a docstring, a registry note and
   two theory pages then reported a typo in the report that does not
   exist. On PU-2-0-IN the mis-transcribed form gives 2.862 and the printed
   form gives the published 2.683767.

   **How it hid.**  The gate asserted that two expressions DIFFER. A
   difference is what every wrong transcription produces, so the check
   could not fail on the defect it was written for: it read "typo
   confirmed" for the swapped form and would have read the same for any
   other error. The numbers were never affected: the Branch-2 formula is
   the derived root, which is the printed equation. Nobody re-read the
   page, because the gate said the page had already been checked.

   **Fix.**  V_fn2.1 transcribes Eq 28 (2003 Eq (A.11)) as printed (checked against the
   1999 page image, 2026-09-29; the 2003 text prints the same body) and
   asserts that it EQUALS the derived root, besides the existing
   reduction to Eq 29 (2003 Eq (A.12)). The typo claim is removed from every site, and the
   theory page records it as a refuted claim.

   **Caught by:**
   ``tests/gates/derivations/test_fn_sood2003_kinf.py::test_v_fn2_1_kinf_2g_general_from_matrix``.
   Mutation witness: restoring the swapped transcription reddens it
   (P1 step 2b's battery,
   ``scratch/reference_architecture/p1step2b/mut/mut_eq28.py``).

   **Lesson.**  ⭐ **A gate that asserts two expressions differ certifies
   nothing about either: a transcription error passes it. A claim that a
   published equation is wrong is verified against the page image, and
   its gate asserts the equality the corrected reading satisfies.** When
   a derivation disagrees with a transcribed equation, the transcription
   is the first suspect, before the paper.

.. error-entry:: ERR-093
   :title: solve_moc's default mesh was the Wigner–Seitz pin cell, whose outer law is white, and MoC links reflective only: solve_moc(materials) with no mesh raised before tracing a ray

   **Status:** ✅ **FIXED 2026-09-30, P1 step 3c** of the reference-solution
   campaign (``.claude/plans/reference_cache.md``), at ``4318adc5``.

   **Module:** ``orpheus/moc/solver.py`` (``solve_moc``, its ``mesh=None``
   default).

   **Failure mode:** **#6 (convention drift)**: the definition site (the
   Wigner–Seitz cell declares a white outer law, the isotropic re-entry
   of its model) and the usage site (:class:`MOCMesh`'s registry, which
   links ``"reflective"`` only) disagreed about which law the default
   pin cell carries.

   **What happened.**  With no mesh, ``solve_moc`` built
   ``Domain.wigner_seitz_pin_cell()`` and meshed it with a
   ``Mesher`` (10, 3 and 7 equal-volume cells). That cell's outer law is
   ``BC("white")``, and ``MOCMesh`` resolves the outer law against a
   registry holding only ``"reflective"``, so ``solve_moc(materials)``
   raised *"MOC solver does not support boundary condition 'white'.
   Supported: 'reflective'."* before a single ray was traced. The defect
   predates step 3b: the earlier default built the same geometry through
   ``Mesh1D.from_geometry``, whose right-face law was the geometry's
   white.

   **How it hid.**  No test called ``solve_moc`` with its default mesh:
   every MoC gate passes a mesh it builds with a reflective law. A default
   argument that nothing exercises is a code path with no test, however
   short. It surfaced when the named cells' laws became part of their
   models (step 3c) and the MoC documentation was re-read against the
   cell's law.

   **Fix.**  :func:`~orpheus.moc.solver.default_pin_cell_mesh`: the
   Wigner–Seitz radii and materials under a reflective outer law, built
   with ``Domain.cylinder`` and the same 10 / 3 / 7 rule.
   `[M]` 2026-09-30: ``solve_moc`` with every default argument runs, and
   returns :math:`k = 1.1267968960885864` on ``get_mixture`` A / A / B,
   one group (111 s).

   **Caught by:**
   ``tests/gates/moc/test_moc_dropped_laws_are_refused.py::TestMOC::test_the_default_mesh_builds``
   (builds :class:`MOCMesh` on the default mesh). First red measured on
   the old default, in process.

   **Lesson.**  ⭐ **A default argument is a call site: it owes a test
   that calls the function without it.** And a named model's law is
   its own, so a method that cannot realise that law cannot borrow the
   model whole; it borrows the geometry and declares its own law.

.. error-entry:: ERR-094
   :title: A partially reflecting boundary law reached SN as a typed law and was read as a perfect mirror in three places: the eigenvalue omitted its leakage (k came out k∞ whatever α), the curvilinear μ = ±1 corner returned the full outflow, and DSA built the mirror's low-order row and diverged

   **Status:** ✅ **FIXED 2026-09-30** at ``8f9300b2`` (branch
   ``fix/boundary-law-wrong-answers``). Found by Census A of the
   boundary-law ontology discussion
   (``.claude/plans/boundary_law_ontology.md``, "Census A's findings").

   **Root retired 2026-10-01** at ``65f1dc7a`` (branch
   ``refactor/reflective-is-a-mirror``).
   The first spelling of a partial reflector below,
   ``ReflectiveBoundary(axis, α)``, no longer exists: the mirror is the
   parameter-free deck law (``axis`` its only field, :math:`R` the
   identity), a second positional argument is a ``TypeError``, and the
   composition nodes refuse ``α * ReflectiveBoundary(axis)``, the same
   costume rebuilt through the descriptor algebra
   (:ref:`bc-deck-law-not-an-operand`). A partially specular face had one
   spelling until the wave-2 carve, ``AlbedoBoundary(α, SpecularReturn(axis))``, and the catchers
   below were re-spelled onto it with their frozen values bit-identical.
   The tables in this entry record the measurement as it was made, under
   the retired spelling.

   **Wave-2 carve 2026-10-24.** ``AlbedoBoundary``, ``SpecularReturn``,
   ``IsotropicReturn``, ``WhiteBoundary`` and the ``BC`` tag registry retired
   with the whole law family. A partially reflecting wall is now one affine
   wall condition, ``WallCondition.specular(α)`` (a mirror response network
   of return fraction :math:`\alpha`, :class:`~orpheus.transport.boundary_conditions.WallCondition`),
   and the eigenvalue's leakage term, the curvilinear corner and the DSA
   admission read the facts of the *realized* boundary (``RealizedBoundary.return_fraction``,
   ``permutes_ordinates`` and ``closes_axis``, in ``orpheus/sn/boundary/realized_operators.py``),
   which the SN realizer table derives from the wall condition; none of them reads the wall
   condition or its response network directly. Each spelling
   below under the retired names is a measurement as it was made; the
   catchers named under "Caught by" were re-spelled onto ``WallCondition``.
   The map of every retired name is :ref:`bc-wave2-crosswalk`.

   **Module:** ``orpheus/sn/solver.py`` (``SNSolver._boundary_leakage_rate``,
   the eigenvalue's leakage term), ``orpheus/sn/operators/boundary.py``
   (``RadialCharacteristicBoundaryOperator._reflect_corner``, the
   curvilinear corner action) and ``orpheus/sn/acceleration/dsa.py``
   (``DSALowOrderSystem.from_problem``, the DSA admission).

   **Failure mode:** **#3 (missing factor)**, three times over one law: the
   factor :math:`\alpha` of a partially reflecting law, read by three
   consumers through predicates written for the only two laws a ``BC``
   tag could declare, vacuum (:math:`R = 0`) and the perfect mirror
   (:math:`G` a permutation, :math:`R = 1`). The ERR-064 family: the same
   leakage term, omitted for a law the ERR-064 fix did not foresee.

   **What happened.**  A partially reflecting law is
   ``ReflectiveBoundary(axis, α)`` with :math:`\alpha < 1` (a mirror
   :math:`G` with the response :math:`R = \alpha`),
   ``AlbedoBoundary(α, SpecularReturn(axis))`` (the same matrix, with the
   specular pairing in :math:`R`), or ``AlbedoBoundary(α,
   IsotropicReturn(…))`` and ``WhiteBoundary(axis, sign, α)`` (an
   isotropic return of the fraction :math:`\alpha`). No tag S\ :sub:`N`
   admits can spell one (the tag parser builds the reflective law with
   :math:`\alpha = 1`), but since ``985497b5`` (2026-08-05) a geometry or
   a mesh declares a typed law where it declares a tag, and S\ :sub:`N`
   realizes what is declared. Three consumers then read it as a mirror:

   (a) *The eigenvalue.*
       :math:`k = R_{\nu\Sigma_f} / (R_{\Sigma_a} + L - E_{2n})` sums the
       leakage :math:`L` over the faces that lose
       particles (:ref:`sn-keff-estimator`). The face list was
       ``response_kernel.is_zero``, the faces whose law returns nothing,
       so a partial reflector, which returns the fraction :math:`\alpha`
       and loses the net current :math:`(1-\alpha)J^+`, was skipped.
       Renormalised power iteration converges to the same flux whatever
       the estimator (ERR-064's mechanism), so the flux was right and the
       reported :math:`k` was the leakage-free ratio
       :math:`R_{\nu\Sigma_f}/R_{\Sigma_a}`. On a one-group homogeneous
       body that ratio is :math:`\nu\Sigma_f/\Sigma_a = k_\infty` for any
       flux shape, so :math:`k` came out exactly :math:`k_\infty` for every
       :math:`\alpha`.

   (b) *The curvilinear corner.*  On a sphere or a cylinder the outer
       face's inflow at the off-quadrature ray :math:`\mu = -1` is set
       from the outflow at :math:`\mu = +1` by a direct swap, because the
       law's operator acts on the quadrature ordinates only. The swap
       copied the outflow without the factor :math:`\alpha`, so a partial
       reflector re-emitted its full corner outflow. The defect was known
       and recorded in a ``.. warning::`` on the method (*"exact for the
       α = 1 reflector every BC tag can declare … and WRONG for a
       directly-constructed partially-reflecting law"*), to be closed by
       campaign phase B4.

   (c) *DSA.*  The DSA low-order system (:ref:`sn-dsa-honest-scope`)
       admitted a law whose response is zero (the Marshak row, Eq. (38)
       of Larsen's derivation as the DSA page cites it) or whose pairing
       permutes the ordinates (the reflecting row, Eq. (39), zero net
       current). A partial specular reflector
       permutes the ordinates, so it was admitted and given the mirror's
       row, although its net current is :math:`(1-\alpha)J^+`. The
       low-order operator was then inconsistent with the transport sweep
       it accelerates, and the accelerated iteration diverged.

   `[M]` 2026-09-30, the census material (one group,
   :math:`\Sigma_t = 1`, :math:`\Sigma_s = 0.5`,
   :math:`\nu\Sigma_f = 0.48`, :math:`k_\infty = 0.96`), slab width 2 and
   sphere radius 2, 80 equal cells, Gauss–Legendre :math:`S_{16}`, the
   same law on every face; before = the tree at ``5a5ffa7b`` in a
   detached worktree, after = the working tree; the reference is the
   trajectory resolvent (:ref:`characteristic-origins-history-family`,
   ``solve_greens_function_slab`` / ``solve_greens_function_sphere`` at
   their defaults; the family was retired at P1 step (e2) of the
   characteristic reference campaign, 2026-10-10, and the characteristic
   reference succeeds it), a continuous solution structurally independent
   of S\ :sub:`N`:

   .. list-table:: The reported eigenvalue on a partially reflecting body
      :header-rows: 1
      :widths: 36 16 16 16

      * - Body and law
        - before
        - after
        - trajectory resolvent
      * - slab, vacuum (control)
        - 0.617360
        - 0.617360
        - 0.617553
      * - sphere, vacuum (control)
        - 0.536098
        - 0.536098
        - 0.535792
      * - slab, ``ReflectiveBoundary('x', 0.7)``
        - 0.960000
        - 0.830465
        - 0.830636
      * - slab, ``AlbedoBoundary(0.7, SpecularReturn('x'))``
        - 0.960000
        - 0.830465
        - (the same matrix)
      * - slab, ``ReflectiveBoundary('x', 0.3)``
        - 0.960000
        - 0.695985
        - 0.696212
      * - slab, ``WhiteBoundary('x', ∓1, 0.7)`` (isotropic return)
        - 0.960000
        - 0.830424
        - (not a specular law)
      * - sphere, ``ReflectiveBoundary('x', 0.7)``
        - 0.960000
        - 0.781685
        - 0.781511
      * - slab and sphere, the mirror (control)
        - 0.960000
        - 0.960000
        - 0.960000

   Refining both sides closes the slab's gap: `[M]` S\ :sub:`N` at
   :math:`S_{16}`/80, :math:`S_{32}`/160 and :math:`S_{64}`/320 cells gives
   0.8304654, 0.8306898, 0.8307466, and the trajectory resolvent at one,
   two and four times its default resolution gives 0.8306362, 0.8307324,
   0.8307573, so the finest pair agrees to :math:`1.3\times10^{-5}`
   relative, against the 16 % of the pre-fix value.

   The corner half is a different kind of defect: a consistency error of
   the discrete operator that vanishes with angular refinement, so a
   comparison with a continuous reference cannot adjudicate it at the
   resolutions a test runs. `[M]` the same sphere, the corner scaled (the
   fix) and unscaled (the old swap, restored in process):

   .. list-table:: The sphere's eigenvalue with the corner scaled and unscaled
      :header-rows: 1
      :widths: 24 19 19 19 19

      * - Resolution
        - scaled (fix)
        - unscaled (old)
        - difference
        - trajectory resolvent
      * - :math:`S_{16}`, 80 cells
        - 0.7816847
        - 0.7815066
        - :math:`1.8\times10^{-4}`
        - 0.7815112 (default)
      * - :math:`S_{32}`, 160 cells
        - 0.7815470
        - 0.7815308
        - :math:`1.6\times10^{-5}`
        - 0.7814901 (×2)
      * - :math:`S_{64}`, 320 cells
        - 0.7815037
        - 0.7815028
        - :math:`9\times10^{-7}`
        - 0.7814883 (×3)

   Both arms converge to one limit, and the difference vanishes under
   refinement. At the coarsest rung the unscaled value happens to sit
   closer to the reference than the scaled one; that is the discretization
   error, which is of the same size there (the vacuum sphere's
   S\ :sub:`N` :math:`k` is 0.5360977 against the reference's 0.5357923).
   The scaled swap is right because it is the law: the response returns
   the fraction :math:`\alpha` of the outflow in every direction, the ray
   :math:`\mu = \pm 1` included. An exact edge does see the corner in the
   eigenvalue, because it compares two problems in one discretization: a
   specular law with :math:`\alpha = 0` returns nothing, so it poses the
   vacuum problem, and the unscaled corner breaks that identity. `[M]`
   2026-09-30, two groups (mixture A), sphere of radius 4, 20 cells,
   :math:`S_8`: vacuum 0.343057, ``ReflectiveBoundary('x', 0.0)`` 0.343057
   with the fix and 0.341797 with the unscaled corner (:math:`3.7\times
   10^{-3}` relative).

   The L1 row's own fixture shows the same thing at a band the corner's
   size. `[M]` 2026-10-10 (qa, ``scratch/characteristic_architecture/p1_step_d/qa_d/``,
   ``corner_reading.py``, re-run by the archivist the same day): on the
   sphere row of ``test_partial_reflector_resolvent.py`` (two groups,
   mixture A at P0, radius 4 cm, the specular wall of amplitude 0.7, 40
   cells, Gauss–Legendre :math:`S_{16}`), S\ :sub:`N` with the fix reads
   :math:`k` = 0.8825984, :math:`6.54\times10^{-4}` above the
   characteristic reference's 0.8820217 at :math:`p = 5`. Re-dropping the
   unscaled corner (``alpha = 1.0`` in ``_reflect_corner``, 1465
   activations counted in the row's run) moves :math:`k` by
   :math:`9.4\times10^{-4}` to 0.8817692, :math:`2.86\times10^{-4}`
   below the reference: TOWARD it, inside the row's
   :math:`7\times10^{-4}` band. The band cannot see the corner at this
   fixture; the corner's catchers are the operator-level gate and the
   :math:`\alpha = 0` edge named under *Caught by*.

   The DSA half, `[M]` the same date, a one-group scatterer
   (:math:`c = 0.99`, :math:`\Sigma_t = 1`), a slab of 40 cells of unit
   optical thickness, :math:`S_8`, a uniform source, vacuum on the right,
   inner tolerance :math:`10^{-11}`, the tree at ``5a5ffa7b``:

   .. list-table:: DSA on a partial reflector, before the fix
      :header-rows: 1
      :widths: 34 14 18 34

      * - Left law, acceleration
        - status
        - inner iterations
        - mean scalar flux
      * - mirror, none
        - converged
        - 2425
        - 174.303
      * - mirror, DSA
        - converged
        - 22
        - 174.303
      * - ``ReflectiveBoundary('x', 0.7)``, none
        - converged
        - 2159
        - 156.98
      * - ``ReflectiveBoundary('x', 0.7)``, DSA
        - truncated
        - 4000 (the budget)
        - :math:`-6.4\times10^{156}`, with numpy overflow warnings

   **How it hid.**  The code documented (a) and (b) as unreachable. The
   leakage predicate's comment read "It is unreachable because
   ``_law_from_tag`` hard-codes albedo = 1.0 for reflective … The honest
   predicate is 'R != 1', and it becomes reachable the moment #189 admits
   partial reflectors", and the corner's warning is quoted under (b)
   above. Both arguments rested on
   the tag parser, and the typed-law channel bypasses it: the defects
   were reachable from ``985497b5`` on. Issue #367, reconciled against
   the tree on 2026-08-14, nine days later, recorded both as defects owed
   to campaign phase B4 and the leakage one as reachable only "the moment
   #189 admits partial reflectors" (#189 is the tag registry). Nothing
   re-checked the notes when the channel landed, because the channel's
   commit touched neither file. Then every gate was blind for its own reason:

   * no S\ :sub:`N` solve declared a partial reflector: `[M]` 2026-09-30,
     before the catchers below landed, 0 of the 13 files under ``tests/``
     that constructed one called an S\ :sub:`N` solve entry (101 files
     did); those 13 tested the realized boundary operator, the factor
     tier, diffusion and the reference generators. On every
     other law the old predicate (:math:`R = 0`) and the corrected one
     (amplitude not 1) agree: they differ exactly when the amplitude is
     neither 0 nor 1, which among the laws S\ :sub:`N` admits is a
     partial reflector;
   * the flux was right (ERR-064's mechanism), so every fixed-source and
     flux-shape gate was green, and the boundary operator itself was
     correct on a slab (`[M]` a uniform-source slab's mean scalar flux is
     1.852442 under ``ReflectiveBoundary('x', 0.7)`` and under
     ``AlbedoBoundary(0.7, SpecularReturn('x'))``, between vacuum's
     1.528589 and the mirror's 2.000000);
   * on a one-group homogeneous body the wrong :math:`k` was exactly
     :math:`k_\infty`, a value that reads as plausible;
   * the corner's error shrinks with :math:`\Delta\mu` and sits inside
     the discretization error, so no comparison with a continuous
     reference sees it, and no gate posed the :math:`\alpha = 0` edge
     against the vacuum problem, which does;
   * the DSA divergence is audible (the record reads truncated, numpy
     warns of overflow), but no gate built DSA on a partial specular
     reflector: the DSA refusal test's albedo row,
     ``AlbedoBoundary(albedo=0.3)``, carries no re-emission closure, so
     it neither permutes the ordinates nor was ever admitted.

   **Fix.**  Each consumer reads the factor :math:`\alpha`:

   * the leakage term sums every face whose law's response amplitude
     (the partial-current return ratio :math:`J^-/J^+`) is not 1: vacuum
     and prescribed inflow (:math:`R = 0`) and a partial reflector. A
     face that returns every particle (the mirror, a white or unit-albedo
     wall, a periodic face) is still skipped, so closed problems keep
     their bit-identical lattice arithmetic (:eq:`sn-leakage-functional`);
   * the corner swap is :math:`R \circ G`: the mirror's swap times
     :math:`\alpha`, forward and transpose;
   * DSA admits the reflecting row only for a permuting law of amplitude
     1, and refuses a partial reflector with ``NotImplementedError``
     ("albedo walls need the Marshak-albedo generalization of Larsen
     (38)") instead of building a row for a different law.

   **Caught by:** nine tests marked ``catches("ERR-094")``, by half.

   * The leakage term:
     ``tests/gates/sn/eigenvalue/test_keff_estimator_gate.py::TestPartialReturnLeakage::test_reported_k_is_the_posed_eigenvalue``
     (6 rows: a two-group fuel | moderator slab under the specular and
     the diffuse return and a two-group sphere under the specular one, at
     :math:`\alpha = 0.3` and 0.7; 10 rows when the measurement was made,
     before the attenuated-mirror spelling retired; the reported :math:`k` against the
     map-ratio eigenvalue, which never reads the leakage term; first red
     with the old predicate +42 % to +276 %),
     ``tests/gates/sn/eigenvalue/test_keff_estimator_gate.py::TestPartialReturnLeakage::test_two_faces_returning_different_fractions``
     (two walls of different amplitudes on one slab, +72 %), and
     ``tests/gates/sn/eigenvalue/test_keff_estimator_gate.py::TestPartialReturnLeakage::test_k_rises_with_the_returned_fraction``
     (the ordering :math:`k(0) < k(0.3) < k(0.7) < k(1)`; its slab rows
     red under the defect, its sphere rows are measured blind to it).
     These rows share the realized boundary operator with the solver;
     the eigenvalue against a semi-analytical reference whose solve
     shares nothing with S\ :sub:`N` above the trusted-library line is
     ``tests/gates/sn/verification/analytical/test_partial_reflector_resolvent.py::test_slab_with_two_partial_reflectors``
     and
     ``tests/gates/sn/verification/analytical/test_partial_reflector_resolvent.py::test_sphere_with_a_partial_reflector``
     (L1, two groups). Since P1 step (d) of the characteristic reference
     campaign (``d9425977``, 2026-10-10) the reference is the
     characteristic reference at :math:`p = 5`
     (:ref:`characteristic-sn-rows`); until then it was the trajectory
     resolvent, and the band was :math:`10^{-3}` on both rows. Each band
     is the sum of S\ :sub:`N`'s error at its fixture
     (:math:`3.0\times10^{-4}` on the slab, :math:`6.0\times10^{-4}` on
     the sphere, measured against the joint limit of both methods'
     ladders) and the reference's ladder estimate
     (:math:`1.1\times10^{-9}` and :math:`6.1\times10^{-8}`), rounded up:
     :math:`4\times10^{-4}` and :math:`7\times10^{-4}`. `[M]` 2026-10-09
     the rows read :math:`3.2\times10^{-4}` and
     :math:`6.5\times10^{-4}` (the sphere's margin is 1.07). With the
     leakage predicate re-dropped both rows red, at +118 % and +107 %
     (`[M]` 2026-10-10, qa, ``p1_step_d/qa_d/err094_mutant.log``: S\ :sub:`N`
     reads 1.82 on both bodies). One datum is shared, not independent:
     both sides read the wall's response factor from one object, the
     law's ``SpecularReturn.kernel`` of the retired law family (S\ :sub:`N`
     through its leakage predicate and its corner, the reference through
     ``law.response_kernel`` in its walls; the successor datum is the wall
     condition's response network). It is part of the posed
     problem; halving it moves both sides' :math:`k` together and the slab
     row stays green (`[M]` 2026-10-10, qa), so its pin is external,
     ``tests/gates/derivations/test_characteristic_walls.py``, red three
     times under that mutation.
   * The corner:
     ``tests/gates/sn/operators/test_psi_half_coupling.py::TestB_b_RayBoundary::test_partial_specular_corner_is_alpha_times_the_mirror``
     (6 rows, the specular wall's: the corner block of amplitude
     :math:`\alpha` equals :math:`\alpha` times the mirror's, forward and
     transpose, bit for bit, on a sphere and a folded cylinder,
     :math:`\alpha \in \{1, 0.7, 0\}`; 12 rows, two spellings, when
     the measurement was made; the :math:`\alpha = 0.7` and 0 rows red under the unscaled
     swap), and end to end
     ``tests/gates/sn/eigenvalue/test_keff_estimator_gate.py::TestPartialReturnLeakage::test_alpha_zero_is_the_vacuum_problem``
     (:math:`\alpha = 0` poses the vacuum problem exactly; its sphere and
     cylinder rows red under the unscaled corner by :math:`3.7\times
     10^{-3}` and :math:`1.9\times10^{-3}`, and its slab rows, which have
     no corner, are the control).
   * DSA:
     ``tests/gates/sn/acceleration/test_dsa_low_order.py::TestAdmissionTeeth::test_a_partial_specular_reflector_is_refused``
     (the specular wall of amplitude 0.7 on either face of a real
     ``SNProblem``, 2 rows; with the amplitude condition removed, all
     four rows of the then two-spelling table built a system) and
     ``tests/gates/sn/acceleration/test_dsa_low_order.py::TestAdmissionTeeth::test_the_dsa_entry_refuses_a_partial_reflector``
     (the public route, ``solve_sn_fixed_source(..., acceleration="dsa")``).
     The divergence depends on the regime, as the first catcher's
     docstring records: on a one-group slab with
     ``ReflectiveBoundary('x', 0.7)`` (the retired spelling; now
     ``WallCondition.specular(0.7)``) on both faces, DSA converged to the
     right fixed point at :math:`c = 0.9` and unit cell optical
     thickness, diverged at :math:`c = 0.99` and cell optical thickness
     5, and raised on a NaN at 20; the table above, with the partial
     reflector on the left face only, diverged at :math:`c = 0.99` and
     unit cell optical thickness.

   **Lesson.**  ⭐ **A defect recorded beside the code as "unreachable" is
   a claim about the admission surface, not about the code, and it
   becomes false, with no test reddening, when a second channel reaches
   that code: the commit that opens a channel owes a search for every
   "unreachable" note in the code the channel now reaches.**

.. error-entry:: ERR-095
   :title: The S\ :sub:`N` eigenvalue entries answered the source-free problem when a face declared a prescribed inflow, dropping the declared source in silence

   **Status:** ✅ **FIXED 2026-09-30** on branch
   ``fix/boundary-law-wrong-answers``, at ``8f9300b2``. Found
   by the qa review of ERR-094.

   **Module:** ``orpheus/sn/solver.py`` (``solve_sn``,
   ``solve_sn_adjoint``; the refusal is ``_refuse_a_boundary_source``).

   **Failure mode:** **#6 (convention drift)**: an eigenvalue question is
   the homogeneous pencil :math:`A\psi = \mu F\psi`, and the boundary
   source :math:`q` of a
   :class:`~orpheus.transport.boundary_conditions.WallCondition` inflow (formerly ``PrescribedInflow``) travels in the
   source channel, never in the realized operator (vacuum and prescribed
   inflow realize to the same operator,
   :ref:`bc-affine-source-channel`). So an eigenvalue entry handed a
   declaration with :math:`q \neq 0` solved the pencil, which is right
   for the spectrum, and returned it as the answer to the declared
   problem, which has a source and no eigenvalue at all.

   **How it hid.** The answer is a valid eigenvalue: the vacuum
   problem's. ``[M]`` 2026-09-30, a 2-group slab of 2 cm with a
   prescribed inflow of q = 1 on its left face and vacuum on its right:
   k = 0.17808816009631356, bitwise the vacuum slab's; q = 50 gave the
   same. No test declared a source and asked for k.

   **Fix.** Both eigenvalue entries refuse a declaration whose face laws
   carry a source, naming the faces and pointing to the source
   questions (``solve_sn_fixed_source``, ``solve_sn_multiplying_source``).
   The multiplying-source entry's own admissibility k-solve reads the
   homogeneous pencil on purpose and does not pass through the refusal.

   **Caught by:**
   ``tests/gates/sn/solve/test_eigen_entries_refuse_a_boundary_source.py::test_a_declared_boundary_source_is_refused``
   (both entries; first red measured in process with the refusal
   removed: the vacuum k returned for q = 1).

   **Lesson.**  ⭐ **A question type that cannot hold part of a
   declaration refuses the declaration; it never answers the part it
   can hold.**

.. error-entry:: ERR-096
   :title: Symbolic.without simplified each expression before substituting, and SymPy's simplify rewrote a periodic step as its first period alone, so every later period read 0

   **Status:** ✅ **FIXED 2026-10-03** at ``c861970c``, on branch
   ``feature/reference-uncertified-reading`` (#405 P2 step 7b.2). Found by
   the qa review of step 7b.2.1, before the cell integrals that would
   have consumed it landed.

   **Module:** ``orpheus/numerics/mesh_free_function.py``
   (:meth:`~orpheus.numerics.mesh_free_function.Symbolic.without`).

   **Failure mode:** none of the six AI modes: a library transformation
   trusted to keep a contract it does not keep. ``without(*coordinates)``
   is the constructive face of "independent of these coordinates"
   (:meth:`~orpheus.numerics.mesh_free_function.Symbolic.depends_on` is the
   one definition): it may drop only a coordinate the function does not
   depend on, and it must return the same function. It called
   ``sympy.simplify`` on each group's expression and then set the dropped
   coordinates to 0. Setting a coordinate the function does not depend on
   is the identity on its values; ``simplify`` is not. `[M]` (SymPy
   1.14.0, 2026-10-03) it rewrites ``Piecewise((1, sin(3r) > 0), (0, True))``
   as ``Piecewise((1, (r > 0) & (r < pi/3)), (0, True))``: the first period
   of the step and none of the later ones, so the value at
   :math:`r = 2.5` (inside the second period) went from 1 to 0, while the
   values at 0.3, 1.1 and 4.0 were unchanged.

   **How it hid.** (a) The docstring stated the contract ("changes no
   value") and nothing asserted it (``instrument-doctrine`` X3): `[M]` 85 of
   85 gates passed on both sides of the fix (qa, recorded in the witness's
   docstring). (b) ``simplify`` kept the values of every expression those
   gates used; the activating shape is a condition whose sign changes
   repeat (`[R]`), and a sample inside its first period reads the same
   either way. (c) The readers that
   eliminate the position as well (the infinite medium's,
   :func:`~orpheus.numerics.mesh_free_function.values_without_position`)
   refuse a step in :math:`r` before its value matters, because the weight
   depends on :math:`r`; only a reader that keeps :math:`r` and drops the
   direction could read the wrong value, and the first one, the cell
   integrals of step 7b.2.1, was in review when qa found it.

   **Fix.** The elimination is a substitution alone,
   ``q.subs({c: 0 for c in coordinates}, simultaneous=True)``: no
   simplification is needed, because the function does not depend on the
   coordinates being set. A periodic step is now refused by the readers
   that integrate it (:meth:`~orpheus.numerics.mesh_free_function.Symbolic.steps`
   locates a step only where its argument is polynomial in :math:`r`), so
   the witness lives on ``without`` itself.

   **Caught by:**
   ``tests/gates/numerics/test_symbolic_without_values.py::test_r7b2_10_without_preserves_a_periodic_step``
   (the step's value before and after ``without`` at five radii, one of
   them inside the second period). `[M]` 2026-10-03, re-dropped in process
   under ``python -O -m pytest`` (``simplify`` restored in ``without``):
   that row is red (``0.0 == 1.0`` at :math:`r = 2.5`) and its sibling, the
   cancelling direction dependence, stays green.

   **Lesson.** ⭐ **A transformation that must preserve a function's values
   is a substitution, never a simplification:** ``simplify`` is free to
   return any expression it judges equal on the domain it assumes, and a
   gate that samples only the first period of a periodic function cannot
   tell the two apart.

.. error-entry:: ERR-097
   :title: The inner GMRES IterationRecord judged scipy's pr_norm callback, the preconditioned residual over the UNpreconditioned source norm, against the tolerance: relative only while the preconditioner was the identity, so from #200 on solves scipy had accepted read unconverged

   **Status:** ✅ **FIXED 2026-10-05** at ``90d7c337`` and ``acca2416``, on branch
   ``fix/krylov-sweep-preconditioner`` (the #200 follow-up). Found by the
   qa review of #200 (``scratch/reference_architecture/p3/qa200/``).

   **Module:** ``orpheus/numerics/iteration.py``
   (:meth:`~orpheus.numerics.iteration.KrylovAcceleration.solve`, the
   ``pr_residual`` criterion of the ``inner(gmres)`` record); its readers
   are the record's ``converged`` verdict, the SN budget warning
   ("inner(gmres) hit max_inner"), ``fully_converged`` on the exit report,
   and the end-of-solve convergence-claim check
   (``orpheus.sn.solver._check_convergence_claim``), which runs only on a
   record that claims convergence.

   **Failure mode:** **#6 (convention drift)**: one quantity, two
   normalisations, at two sites. Write :math:`P` for the left
   preconditioner, :math:`b` for the right-hand side and
   :math:`r_k = b - A x_k` for the residual at GMRES step :math:`k`.
   scipy's ``gmres`` (``scipy/sparse/linalg/_isolve/iterative.py``,
   read at scipy 1.17.1) uses the preconditioned residual in three places
   with two different denominators:

   * its inner Arnoldi loop **stops**, in the first restart cycle, on
     :math:`\lVert P r_k\rVert \le \mathrm{rtol}\,\lVert P b\rVert`
     (``ptol = Mb_nrm2 * min(ptol_max_factor, atol / bnrm2)``, with
     ``atol = rtol * bnrm2``); a later cycle stops on a threshold scipy
     rescales from the previous cycle's preconditioned and true residuals
     (``ptol = presid * min(ptol_max_factor, atol / rnorm)``);
   * its ``callback_type='pr_norm'`` callback **reports**
     :math:`\lVert P r_k\rVert / \lVert b\rVert` (``callback(presid / bnrm2)``);
   * the solve is **accepted** on the true residual,
     :math:`\lVert b - A x\rVert \le \mathrm{rtol}\,\lVert b\rVert`
     (``info = 0 if rnorm <= atol``); when the inner test passes and the
     true one does not, scipy tightens the inner threshold and runs
     another restart cycle.

   The record stored the callback reading and compared it with ``tol``.
   That comparison is the loop's own test only when
   :math:`\lVert P b\rVert = \lVert b\rVert`. The reading is off by the
   factor :math:`\lVert P b\rVert / \lVert b\rVert`, in either direction:
   a factor above 1 makes a solve scipy accepted read unconverged, and a
   factor below 1 makes the record read converged before scipy's own loop
   would stop.

   **What it did** (`[M]` 2026-10-04, qa's reproducer
   ``scratch/reference_architecture/p3/qa200/q1b.py``: two-group slabs with
   upscatter, ``inner_solver="krylov"``, ``inner_tol = 1e-8``; log
   ``qa200/q1b_sweep.log``, with the sweep as the preconditioner):

   .. list-table:: The raw reading against scipy's verdict, per slab
      :header-rows: 1
      :widths: 22 16 22 20 20

      * - Slab, faces
        - :math:`\lVert P b\rVert/\lVert b\rVert`
        - inner records reading converged
        - scipy ``info = 0``; largest true :math:`\lVert r\rVert/\lVert b\rVert`
        - ``fully_converged``
      * - thin, vacuum
        - 21.7 to 21.8
        - 3 of 7
        - 7 of 7; :math:`9.54\times10^{-9}`
        - False, with a false "inner(gmres) hit max_inner=1308" warning
      * - thin, reflective
        - 21.7
        - 2 of 3
        - 3 of 3; :math:`2.48\times10^{-9}`
        - False, with the same warning
      * - unit, vacuum
        - 1.15 to 1.19
        - 26 of 26
        - 26 of 26; :math:`9.46\times10^{-9}`
        - True
      * - thick, reflective
        - 0.0426
        - 3 of 3 (largest reading :math:`9.5\times10^{-11}`)
        - 3 of 3; :math:`4.07\times10^{-9}`
        - True

   On the thin slabs every inner solve scipy accepted with a true relative
   residual at most :math:`9.54\times10^{-9}`, and the record still read
   four of seven (vacuum) and one of three (reflective) as not converged,
   because their readings sat between ``tol`` and about
   :math:`21.8\,\mathrm{tol}` (largest :math:`7.49\times10^{-8}`). On the
   thick slab the factor is 0.0426, the opposite direction: the raw reading
   was about 24 times smaller than scipy's stopping quantity (largest
   :math:`3.2\times10^{-10}` raw against :math:`7.7\times10^{-9}` after the
   fix, on the thick vacuum slab). That direction reads converged early;
   the dense L0 fixture below shows it reading a budget-exhausted solve
   (``info = 1``) as converged, :math:`2.6\times10^{-5} < 10^{-3}`, at
   :math:`\lVert P b\rVert/\lVert b\rVert \approx 1/1024`. The thick vacuum
   row ran out of OUTER iterations (``max_outer = 300``) under every
   preconditioner, the identity included, and is not part of this defect.

   The identity control (``qa200/q1b_identity.log``): the same six slabs
   with ``preconditioner=IdentityOperator()`` read
   :math:`\lVert P b\rVert/\lVert b\rVert = 1.00` and every inner record
   converged, with the record's last reading equal to the true relative
   residual (thin vacuum: :math:`1.00\times10^{-8}` both).

   **How it hid.** (a) The reading was measured once and was right when
   measured: on 2026-08-09 (``3d076023``, the commit that made the drivers
   return an ``IterationRecord``) the callback value was compared with
   :math:`\lVert b - Ax\rVert/\lVert b\rVert` at three source scales and
   matched exactly, and the record's comment and docstring said the
   callback was "RELATIVE to ``‖b‖``". Every production SN Krylov solve
   without a corrector then ran with the identity preconditioner, where
   :math:`P r = r`; the measurement was true of the fixture and was written
   as true of the quantity. (b) Issue #200 (``ca7d9c21``, 2026-10-04) made
   the sweep the preconditioner of every Krylov solve, which changed the
   factor from 1 to anything from 0.04 to 21.8 on qa's slabs and touched no
   line of the record. (c) The consistent-DSA Krylov posture (the
   fixed-source entry with ``acceleration="dsa"``) already ran with
   :math:`P = (I + \mathcal{C})(L+C)^{-1}` since its landing
   (``ab78a15f``), so it carried the defect before #200 (`[R]`, qa's
   reading in the plan ``.claude/plans/test_runtime_405.md``, item 3);
   its gates assert the fixed point and the iteration count, never the
   inner record's verdict. (d) The defect is in a verdict, not in an
   answer: scipy accepted on the true residual whatever the record read,
   so :math:`k` and the flux were correct (the thin vacuum slab's
   :math:`k = 0.039316754404` before and after the fix), and no value gate
   could redden. Its symptoms were a warning and a ``False`` flag, both on
   solves that ended correctly.

   **Fix, part 1** (``90d7c337``). The record holds scipy's stopping quantity,
   :math:`\lVert P r_k\rVert / \lVert P b\rVert`: each callback reading is
   multiplied by :math:`\lVert b\rVert / \lVert P b\rVert`, computed once
   per solve at the cost of one preconditioner apply. The criterion keeps
   its name, ``pr_residual``, and its tolerance. The true residual is not
   recorded here, by the user's ruling of 2026-10-04: its one home is the
   SN end-of-solve claim check, which re-measures
   :math:`\lVert A\psi - q\rVert / \lVert q\rVert` for every record that
   claims convergence and raises beyond
   ``_CONVERGENCE_CLAIM_SAFETY`` :math:`= 10` times the tolerance, so a
   second computation of :math:`\lVert b - Ax\rVert` inside
   ``KrylovAcceleration`` would be a second spelling of that quantity.
   A first ruling of the same day, a second criterion holding the true
   residual at exit beside the scaled trajectory, was refuted before it
   was built: :class:`~orpheus.numerics.convergence.IterationRecord`
   requires its criteria to be co-indexed (every trajectory the same
   length), and scipy forms the true residual once per restart cycle, so a
   one-point criterion beside a per-step trajectory cannot be stated.
   After the fix (``scratch/reference_architecture/p3/operator_contract/q1b_after.log``):
   7 of 7 and 3 of 3 inner records converged on the thin slabs, no budget
   warning, ``fully_converged`` True, :math:`k` unchanged to the twelve
   printed digits on all six slabs.

   **Fix, part 2: scipy's acceptance vetoes the record's verdict**
   (``acca2416``, 2026-10-05, the user's ruling of the same day). Part 1
   left two verdicts on one solve. The record's predicate,
   :math:`\lVert P r\rVert/\lVert P b\rVert \le \mathrm{tol}`, is scipy's
   inner test only in the first restart cycle, and scipy's acceptance,
   :math:`\lVert r\rVert/\lVert b\rVert \le \mathrm{tol}`, is a different
   quantity, so the criterion could clear on a solve scipy refused. Both
   reviews of ``90d7c337`` measured it (qa F1, elegance S1): `[M]`
   2026-10-05, the elegance probe
   (``scratch/reference_architecture/p3/elegance200b/probe1.py``: 400
   random 30-unknown tridiagonal systems, a Jacobi preconditioner shrunk by
   a factor between :math:`10^{-6}` and 1 on a random leading block,
   restart 2 to 11, 1 to 5 cycles, tolerance :math:`10^{-10}` to
   :math:`10^{-3}`) found 60 of 400 solves whose record read converged
   while scipy returned ``info`` :math:`\ne 0`, true relative residual up
   to 0.84, and 0 of 400 the other way; qa's anisotropic rows
   (:math:`P = \mathrm{diag}(10^{-3}, \dots, 10^{3})`) read converged at a
   true residual of :math:`2\times10^{-4}` to :math:`7\times10^{-4}`. On the
   SN slabs the gap was small but present: over 72 slab configurations the
   true relative residual at a GMRES exit was at most 9.88 times the
   recorded one, and a 20-cell GL4 slab under one restart cycle returned
   ``info = 1`` with the record converged
   (``scratch/reference_architecture/p3/gates200b/README.md``, item 3).

   :class:`~orpheus.numerics.convergence.IterationRecord` now carries
   ``accepted: bool | None = None``, the producer's own acceptance verdict
   when it runs a test separate from its criteria.
   ``KrylovAcceleration.solve`` sets it to ``info == 0`` or a confirmed
   exact breakdown (ERR-098). ``accepted = False`` vetoes ``converged``
   whatever the criteria read, and the report prints the refusal;
   ``None``, which every other producer leaves, changes nothing. The field
   is an observation like the iteration count, so the verdict stays
   derived. The SN end-of-solve claim check keeps its role for what scipy
   cannot see, an equation residual assembled by the SN layer (the #282
   lag class), and SN is the only production consumer (`[M]` 2026-10-05,
   ``git grep "KrylovAcceleration(" -- orpheus``: 1 construction,
   ``orpheus.sn.solver._within_group_krylov``). The claim check is skipped
   for the moment-tailed (LD) schemes, as it is for source iteration
   (``_residual_is_expressible``).

   **Caught by.** `[M]` 2026-10-05, at ``acca2416``, re-dropped in process
   under ``python -O -m pytest`` over the 17 rows of the record, warning
   and breakdown families in ``test_iteration.py`` and ``test_p200_5``, three
   arms: the original defect (the raw callback reading and no acceptance
   veto) reddens 11 rows, the ten below and the ERR-098 row; the raw reading
   alone reddens 9 (the ``[exhausted_s1_1024]`` row is then saved by the
   veto, and the four fold rows red on their own premise check, because
   their criterion no longer clears); the veto removed alone reddens the
   four fold rows and the ERR-098 row. The control reddens none.

   * ``tests/gates/numerics/test_iteration.py::test_krylov_record_is_invariant_under_preconditioner_scaling``
     (the recorded trajectory is bit-identical under a scaling of
     :math:`P` by 1/16, 1 and 16; the raw reading scales with it);
   * ``tests/gates/numerics/test_iteration.py::test_krylov_record_last_is_the_preconditioned_relative_residual``
     (both rows, ``[0.0625]`` and ``[16.0]``: the last reading equals
     :math:`\lVert P(b - Ax)\rVert/\lVert P b\rVert` recomputed by dense
     numpy at the returned iterate, :math:`|\Delta| = 3.7\times10^{-17}`
     against a derived rounding bound of :math:`5.2\times10^{-14}`);
   * ``tests/gates/numerics/test_iteration.py::test_krylov_record_verdict_agrees_with_scipy_acceptance[accepted_s16]``
     (the false "not converged": :math:`3.4\times10^{-8} > 10^{-8}` with
     ``info = 0``) and ``[exhausted_s1_1024]`` (the false "converged":
     :math:`2.6\times10^{-5} < 10^{-3}` with ``info = 1``); the rows
     ``[accepted_s1_16]`` and ``[exhausted_s1024]`` are controls that read
     the same under either reading and carry no marker;
   * ``tests/gates/numerics/test_iteration.py::test_krylov_record_is_not_converged_when_scipy_refuses_a_cleared_criterion``
     (four seeds, part 2: a 60-unknown system, :math:`P =
     \mathrm{diag}(10^{-3}, \dots, 10^{3})`, one full-size cycle; the row
     asserts its premise, criterion cleared and true residual above
     :math:`10\,\mathrm{tol}` with scipy refusing, then that the record
     reads ``accepted`` False and not converged);
   * ``tests/gates/sn/solve/test_krylov_sweep_preconditioner.py::test_p200_5_no_inner_record_reads_unconverged_when_scipy_accepted``
     (the SN thin slab, :math:`\lVert P b\rVert/\lVert b\rVert \approx 26`:
     under the raw reading inner solves 3 to 6 of 8 read not converged
     while scipy accepted each).

   No test that existed before part 1 reddens under its re-drop: of the
   198 rows in the test-architect's scope
   (``test_iteration.py``, ``test_iteration_record.py`` and the
   sweep-preconditioner gate file, without its two solve rows), the 6
   reds are all new rows.

   **Lesson.** ⭐ **A measurement that a library's reading equals a
   quantity is a measurement on its fixture: when the reading's formula
   has a factor the fixture held at 1 (here the preconditioner, the
   identity on every solve measured), record the formula, not the
   coincidence, and gate the reading where the factor is far from 1 in
   both directions.**

.. error-entry:: ERR-098
   :title: The GMRES exact-breakdown carve-out trusted a final preconditioned residual of literal 0.0, which scipy writes at EVERY Arnoldi breakdown, so a solve of an inconsistent singular system read converged and silent at a true relative residual of 0.71

   **Status:** ✅ **FIXED 2026-10-05** at ``acca2416``, on branch
   ``fix/krylov-sweep-preconditioner``. Found by the qa review of
   ``90d7c337`` (finding F2, ``scratch/reference_architecture/p3/qa200b/``).
   The defect predates #200: the carve-out was introduced at
   ``c0f23f65`` (2026-07-11, B.2d-d1).

   **Module:** ``orpheus/numerics/iteration.py``
   (:meth:`~orpheus.numerics.iteration.KrylovAcceleration.solve`, the
   exact-breakdown carve-out that decides whether ``info > 0`` warns and,
   since ``acca2416``, whether the record is ``accepted``).

   **Failure mode:** **#6 (convention drift)**: one reading, two meanings.
   The carve-out exists for a real case: when the Krylov space collapses
   AT the solution (a warm-started solve of a singular but consistent
   system), scipy's ``gmres`` stagnates to ``maxiter`` and returns
   ``info > 0`` on a solve that converged, and that must not warn as a
   restart truncation (ERR-053). The carve-out recognised the case by its
   last preconditioned-residual reading being literal 0.0. But scipy
   writes that value at every breakdown, not only at a solution: when the
   Arnoldi step produces a zero subdiagonal entry it sets
   ``h[col, col+1] = 0`` and flags the breakdown, and the Givens rotation
   that follows maps that column's residual estimate ``presid`` to 0
   (``scipy/sparse/linalg/_isolve/iterative.py``, ``gmres``, read at
   scipy 1.17.1). A breakdown means the Krylov space is invariant under
   the operator; it says the least-squares problem on that space is
   solved, not that :math:`Ax = b` is. On an inconsistent system,
   where :math:`b` has a component outside the range of :math:`A`, the
   space can collapse with that component still in the residual.

   **What it did.** :math:`A = \mathrm{diag}(1, 0)`, :math:`b = (1, 1)`,
   the identity preconditioner, ``tol = 1e-8``, restart 2, 5 cycles:
   `[M]` 2026-10-05 (scipy 1.17.1, called directly) the callback reads
   0.707 and then 0.0, the breakdown, and scipy returns ``info = 5`` with
   :math:`x = (1,\ 1.27\times10^{16})`, the second component the
   unbounded result of a singular triangular solve. The second row of
   :math:`A` is zero, so the true residual is :math:`(0, 1)` whatever
   :math:`x_2` is, and its relative norm is
   :math:`1/\sqrt{2} \approx 0.71`. The carve-out read the 0.0 tail as
   convergence, so no warning fired and the record read converged, on an
   iterate with an entry of order :math:`10^{16}`.

   **How it hid.** (a) The case that motivated the carve-out, the
   transitional coupled matvec of B.2d with dead padding rows, was
   consistent, so the 0.0 tail and the solution coincided on every solve
   that reached it; the code comment named the consistent case and the
   test rows exercised it alone
   (``test_singular_consistent_exact_breakdown_solves_clean``,
   ``test_exact_breakdown_guard_suppresses_the_info_warning``). (b) The
   reading is the preconditioned residual, and a reading of 0.0 looks
   like the strongest possible evidence; the inference "0.0 means
   :math:`Ax = b`" needs the system to be consistent, which nothing
   checked. (c) No production SN system is singular (`[R]`: the
   within-group loss is invertible on every admitted problem), so the
   defect had no production trigger; it was a hole in the
   numerics-layer contract, reachable by any future consumer with a
   singular operator.

   **Fix.** The carve-out confirms the breakdown against the true
   residual with scipy's own acceptance test: an ``info > 0`` solve is an
   exact breakdown only if its last reading is 0.0 **and**
   :math:`\lVert b - Ax\rVert \le \mathrm{tol}\,\lVert b\rVert`, one
   matvec on that rare path only. Otherwise it warns, and the record's
   ``accepted`` field (ERR-097, part 2) is False, which vetoes
   ``converged``. The rescaling of ERR-097 part 1 is not involved: it
   multiplies the readings by a positive factor and leaves a 0.0 at 0.0.

   **Caught by:**
   ``tests/gates/numerics/test_iteration.py::test_breakdown_on_an_inconsistent_system_warns_and_is_not_accepted``
   (the system above; it asserts its premise, a literal-0.0 tail and a
   true relative residual above 0.5, then a ``RuntimeWarning`` and a
   record that is neither accepted nor converged). `[M]` 2026-10-05,
   re-dropped in process under ``python -O -m pytest`` (the true-residual
   condition removed from the carve-out): that row is the only red of the
   17 rows in the record, warning and breakdown families of
   ``test_iteration.py`` and ``test_p200_5``; the two consistent-breakdown
   rows stay green, as they must.

   **Lesson.** ⭐ **A sentinel value a library writes is evidence only of
   the event that writes it: before reading "the residual estimate is 0"
   as "solved", find every code path that sets it to 0, and confirm the
   claim with the quantity the claim is about.**

.. error-entry:: ERR-099
   :title: The characteristic reference resolved the orbit coordinate's branch points only on slots ending at a line's closest approach, so a slot starting at the crossing of a small radius kept them c/|PΩ| from its end and its source integrals converged to about 1e-7 instead of to rounding

   **Status:** ✅ **FIXED 2026-10-06** in review, before the second rung
   of the characteristic reference was first committed (branch
   ``feature/characteristic-basis-transport``); no commit carries the
   defect. Found by the qa review (``probe_branch.py`` under
   ``scratch/characteristic_architecture/p1_step_b2/qa/``) after the
   test-architect's turning-slot probes.

   **Module:** ``orpheus/derivations/continuous/characteristic/transport.py``
   (:class:`~orpheus.derivations.continuous.characteristic.transport.TraversalRule`:
   the near end and branch distance of each slot, and the grading toward
   it, then the private ``_branch_edges`` and since P3 step 3f the
   closed-form walk
   :func:`~orpheus.derivations.continuous.characteristic.grading.branch_walk`). Theory:
   :ref:`characteristic-branch-grading`.

   **Failure mode:** none of the six AI modes: a numerical-method defect in
   a **reference**, a quadrature aimed at a singularity it located at one
   distinguished point instead of where the singularity is. On a cylinder
   or a sphere the orbit coordinate along a line is
   :math:`c(t) = \sqrt{b^2 + |P\Omega|^2 (t - t^*)^2}`
   (:eq:`geometry-line-crossing-law`), with branch points at
   :math:`t^* \pm i\,b/|P\Omega|`, a distance :math:`c(t)/|P\Omega|` from
   every real point of the line. Gauss–Legendre in arc length converges at
   the rate set by the nearest singularity of the integrand
   :cite:`Trefethen2008` (Theorem 4.5), and the singularity is nearest
   each slot at its end of smaller orbit coordinate, the closest approach
   on a turning slot and the crossing of a radius :math:`r_k` on a slot
   that starts there. The step's design treated the turning slots alone,
   first by the change of variable :math:`c = b + (c_{\rm far} - b)u^2`,
   then by pieces halving toward the closest approach; a slot beyond the
   crossing of a small cavity surface or a small inner region was one
   Gauss rule with the branch points :math:`r_k/|P\Omega|` from its end.

   **What it did.** qa measured a miss of :math:`8.5 \times 10^{-7}` in a
   traversal's source integral on a hollow sphere of cavity radius 0.01
   crossed through the cavity. `[M]` 2026-10-06, the exact defect
   re-dropped in process on the present code (the grading restricted to
   slots whose near end is the closest approach), :math:`B_k \cdot q` for
   :math:`q = c` against mpmath: with one panel per region the misses are
   :math:`4.1 \times 10^{-9}` (cavity 0.01), :math:`1.9 \times 10^{-8}`
   (cavity 0.001), :math:`1.1 \times 10^{-7}` (a solid sphere whose inner
   region has radius 0.01) and :math:`7.4 \times 10^{-9}` (a cylinder of
   cavity 0.01); at the gates' resolution, :math:`5.3 \times 10^{-12}` at
   cavity 0.001 and at most :math:`2.3 \times 10^{-14}` on the others. The
   gates' band is :math:`10^{-13}`.

   **How it hid.** (a) Every turning-slot gate placed the small distance
   at the closest approach (:math:`b = 10^{-4}`, a tangency just outside a
   shell), the one place the treatment covered; no gate had a small cavity
   or a small inner region until qa's probe. (b) The basis grades its
   panels toward every wall and interface, so the slot next to a small
   radius is short, and the miss shows only where the radius is well
   below the innermost panel's width: at the gates' resolution one of the
   four small-radius rows sees it. (c) The gates run at 16 points per
   piece, where a branch point a fraction of a piece away still converges
   to about :math:`10^{-12}`, so even the turning slots' first treatment
   read as nearly right (:math:`2.5 \times 10^{-12}` at
   :math:`b = 10^{-4}`).

   **Fix.** Each radial slot records its near end (the end of smaller
   orbit coordinate) and the branch distance
   :math:`c_{\rm near}/|P\Omega|`, and the pieces halve toward the near end
   until a piece is no deeper than that distance, on every slot, turning
   or not; the change of variable was retired. Every piece then sees the
   branch points at a fixed multiple of its own width, and its ellipse
   parameter is at least :math:`3 + 2\sqrt 2` whatever :math:`b` or
   :math:`r_k` (:ref:`characteristic-branch-grading`). Since P3 step 3f
   (2026-10-13) the halving is a walk in closed form,
   :math:`a_{k+1} = a_k + D(a_k)/c` at the tightness :math:`c = 2`, with
   the distance :math:`D` formed from exact quantities at every step, and
   each piece's node count is derived from its own ellipse; the near end
   it walks from is the same.

   **Caught by:**
   ``tests/gates/derivations/test_characteristic_transport.py::test_a_slot_starting_at_a_small_radius_integrates_its_branch_point``,
   five rows: four small-radius lines with one panel per region and the
   cavity of radius 0.001 at the gates' resolution. `[M]` 2026-10-06, the
   defect re-dropped in process under ``python -O -m pytest`` (battery arm
   T17): every one of the five rows red. The three lines it leaves green at
   the gates' resolution, for reason (b), are the declared controls,
   ``test_a_small_radius_hidden_by_a_panel_end_is_the_err099_control``.

   **Lesson.** ⭐ **A singularity of an integrand along a line is located
   from its analytic structure (here, the zeros of the squared orbit
   coordinate), and its distance is a function of the point, not a
   property of one distinguished point: grade every piece toward where the singularity is
   nearest to it, and gate a configuration where that place is not the
   one the design had in mind.**

.. error-entry:: ERR-100
   :title: The characteristic reference integrated each piece's attenuated source integral on the piece's own Gauss nodes, so the integral carried out of a wide middle piece of an optically thick slot, which lives in that piece's last mean free path, was missed at order one: the flux just past it was off by 0.54 at 1000 mean free paths

   **Status:** ✅ **FIXED 2026-10-06** in review, before the second rung
   of the characteristic reference was first committed (branch
   ``feature/characteristic-basis-transport``); no commit carries the
   defect. Found by the qa review (finding 3, ``probe_thick_psi.py`` and
   ``probe_thick_volterra.py`` under
   ``scratch/characteristic_architecture/p1_step_b2/qa/``).

   **Module:** ``orpheus/derivations/continuous/characteristic/transport.py``
   (:class:`~orpheus.derivations.continuous.characteristic.transport.TraversalRule`:
   the piece integrals attenuated to a piece's end and to its start, which
   the outflow, the entry response, the carried flux, the Volterra block
   and the angular flux are built from). Theory:
   :ref:`characteristic-attenuated-integral`.

   **Failure mode:** none of the six AI modes: a numerical-method defect in
   a **reference**, a rule graded for one reading and reused for another.
   The pieces of a slot are graded toward the slot's ends (1 to 64 mean
   free paths), and the rest of each half of a thick slot is one middle
   piece, hundreds of mean free paths wide at 1000 mean free paths. The
   piece's integral attenuated to its own end,
   :math:`\int u(c(s))\,e^{-\Sigma(s_{\rm hi} - s)}\,\mathrm{d}s`, is
   concentrated in the piece's last mean free path, which ``points``
   Gauss–Legendre nodes spread over the whole piece do not resolve. Only
   the integral from a piece's start to a point inside it used the graded
   rule.

   **What it did.** qa, on that code (`[M]` 2026-10-06): the angular flux
   just past the middle piece of a 1000-mean-free-path slab slot off by
   0.54 relative, :math:`5.2 \times 10^{-6}` at 200 mean free paths, and
   :math:`f \cdot V g` off by :math:`2.4 \times 10^{-3}`. `[M]` 2026-10-06,
   the same defect re-dropped on the present piece layout (battery arm
   T14, qa's ``probe_thick_psi.py``): at 1000 mean free paths
   :math:`\psi` off by 0.25 half a mean free path past a piece start and
   :math:`f \cdot V g` by :math:`1.3 \times 10^{-3}`; at 200,
   :math:`9.0 \times 10^{-11}` and :math:`1.6 \times 10^{-12}`; at 100 and
   fewer, at most :math:`3 \times 10^{-14}`.

   **How it hid.** (a) The outflow and the entry response at a slot's
   ends were right: a middle piece's contribution reaches the exit
   attenuated by :math:`e^{-64}` or more, so the 1000-mean-free-path gate
   on :math:`B \cdot 1` and :math:`A \cdot 1` held at 4 ulp. Only a
   reading inside the slot, the flux past the middle piece or the Volterra
   block at the next piece's nodes, carries that integral at full weight.
   (b) A middle piece exists only on a half wider than 64 mean free paths,
   a slot wider than 128, and no gate read the flux or the Volterra block
   on a slot that thick; the thickest triangle row reached about 20.

   **Fix.** The fix of 2026-10-06 made one body, ``TraversalRule._attenuated``,
   integrate a panel's functions between two distances along a slot
   attenuated to the second, on a rule graded exponentially toward the
   second; a piece's integral to its end, to its start and to a point
   inside it were three uses of it. Since P3 step 3f (route B, 2026-10-13)
   the defect is unspellable a second way: every integral over a piece is
   integrated by the Gauss rule of its attenuation weight
   (:class:`~orpheus.derivations.continuous.characteristic.attenuation_rule.AttenuationRule`),
   positive weights exact on the factor's polynomials of degree
   :math:`2m - 1` at every optical width, so a wide middle piece's
   integral to its end is exact to the rule's band however much of it
   lies in its last mean free path, and the Volterra block reads each
   piece's triangle by the same rule
   (``AttenuationRule.triangle``; :ref:`characteristic-attenuated-integral`,
   :ref:`characteristic-volterra`). ``_attenuated`` and its graded inner
   rule are retired.

   **Caught by:**
   ``tests/gates/derivations/test_characteristic_transport.py::test_a_thick_slot_is_read_by_the_triangle_and_by_psi_in_closed_form``
   (one panel over a slab of width 1 at :math:`\mu = 1`, 200 and 1000 mean
   free paths, every reference a closed form in mpmath). `[M]` 2026-10-06,
   re-dropped in process under ``python -O -m pytest`` over the transport
   file without its six slow triangle rows (91 rows): 2 red, both rows of
   that function and no other.

   **Lesson.** ⭐ **A quadrature graded for the reading that motivated it
   (the outflow at a slot's exit) is ungraded for every other reading of
   the same integrals: when one integral is consumed at several points,
   grade it toward the point it is attenuated to, in one body, and gate
   the reading that weights it most, not the one that attenuates it
   away.**

.. error-entry:: ERR-101
   :title: The characteristic reference's rule over lines used fixed resolutions that did not follow the group's optical scale (12 halvings toward the slab's grazing cosine, plain Gauss in the cylinder's polar angle, an impact rule ungraded at a thick rim and beside a small radius, a grazing halving stopped at the thinnest panel's width), so a near-void slab's collision probability was off by up to 0.5 and a thick sphere's surface-to-surface probability by 0.73 while every closed-body gate passed

   **Status:** ✅ **FIXED 2026-10-06** in review, before the third rung of
   the characteristic reference was first committed (branch
   ``feature/characteristic-rung3``; ``71a207fa`` carries the fix and no
   commit carries the defect). Found by the qa review (its findings F1 to
   F3b, probes under ``scratch/characteristic_architecture/p1_step_b3/qa/``)
   and, after the fix, by its re-review (N1, ``q3``).

   **Module:** ``orpheus/derivations/continuous/characteristic/assembly.py``
   (:class:`~orpheus.derivations.continuous.characteristic.assembly.LineRule`:
   ``LineRule.of`` and its private ``_impact_rule`` and ``_grazing_ends``;
   since rung 5b the impact rule and the direction gradings live in
   ``characteristic/lines.py``) and the gradings they call,
   :mod:`orpheus.derivations.continuous.characteristic.grading`. Theory:
   :ref:`characteristic-line-rule`.

   **Failure mode:** none of the six AI modes: a numerical-method defect in
   a **reference**, a quadrature resolution chosen once, at the working
   point, for features whose scale the input sets. The integrand over lines
   has a feature at every optical scale of the body: a line grazing a panel
   of optical width :math:`\tau_P` is optically thick in it once its
   projected speed falls to about :math:`\tau_P`, a line grazing the rim of
   an optically thick body carries its attenuation in the last few mean
   free paths of its chord half-length, and a line through a small radius
   meets that radius's branch point (and the next radius's) at a distance
   set by the radii. A rule fixed in the number of halvings or points
   resolves these only for the bodies it was tuned on.

   **What it did.** Before and after, `[M]` 2026-10-06 (qa's probes, the
   main agent's re-measurement; references in mpmath at 60 digits with the
   subtractions done there):

   - the slab's grazing cosine at 12 fixed halvings, on a slab
     :math:`(0, 0.9, 2.3)` of :math:`\Sigma` from :math:`10^{-4}` to
     :math:`10^{-12}`: the collision probability off by
     :math:`4 \times 10^{-2}` to :math:`5 \times 10^{-1}` (qa's ``p12``,
     ``p13``); on a basis graded 10 layers deep, a block entry off by 21 %
     (qa's ``p14``); after, at most :math:`7.5 \times 10^{-13}` at 8 points;
   - the cylinder's polar angle in plain Gauss: the escape probability off by
     :math:`3.2 \times 10^{-4}` at :math:`\tau = 0.01`; after,
     :math:`2.9 \times 10^{-14}` at 8 points;
   - the impact parameter in ``chord_quadrature`` with no grading toward
     the rim: the sphere's :math:`P_{ss}` off by :math:`4.6 \times 10^{-3}`
     at :math:`\tau = 100` and :math:`7.3 \times 10^{-1}` at
     :math:`\tau = 1000`; after, :math:`2.1 \times 10^{-13}` and
     :math:`6.4 \times 10^{-11}` at 16 points;
   - the impact parameter beside a small first region (radius
     :math:`10^{-3}`): conservation off by :math:`1.1 \times 10^{-8}` at 16
     points, from the next radius's branch point (Gauss in :math:`b` on the
     panel :math:`[0.52, 0.88]` left :math:`10^{-6}` at 8 points); after,
     :math:`8.8 \times 10^{-11}` at 8 points and :math:`2.9 \times 10^{-13}`
     at 16;
   - the grazing halving stopped at the thinnest absorbing panel's width
     :math:`\tau_{\min}` rather than :math:`\tau_{\min}/64` (the re-review's
     N1, a basis graded 6 layers at :math:`\Sigma = 0.01`): a block entry off
     by :math:`2.0 \times 10^{-6}` at 8 points while every total was exact
     to :math:`5 \times 10^{-16}`; 2 more halvings gave
     :math:`2.6 \times 10^{-10}`, 6 gave :math:`9.1 \times 10^{-13}`.

   **How it hid.** (a) Closed-body conservation, the assembly's alarm,
   holds line by line: under a mirror or a white wall of amplitude 1 every
   line conserves whatever weight the rule gives it, so it cannot see any
   rule over lines (the test-architect had measured it: 33 of 33 slab
   runs to :math:`2.5 \times 10^{-15}` under plain 4-point cosine rules).
   (b) The closed-form gates of the walls, which do read the rule, ran at
   :math:`\tau` from 0.5 to 8, the band in which the fixed rules had been
   tuned. (c) The margin study that set the grazing depth read totals only,
   over bodies up to :math:`\tau = 2.3`; a total integrates every entry and
   could not show the one entry of N1. (d) The small-radius miss read as
   the :math:`b = 0` singularity; its cause was a different radius's.

   **Fix.** The user's ruling of 2026-10-06: every grading is derived from
   the group's optical scale, by the law the traversal rule follows along a
   line, and ``LineRule`` is built per group. The slab's cosine and the
   cylinder's polar angle are halved toward grazing to
   :math:`\tau_{\min}/64`, with 64 the vanishing depth; the impact
   parameter is integrated in the chord half-length, hp-graded toward the
   next radius's branch point and toward :math:`b = 0` and exponentially
   at the rim. The three laws live once, in ``grading.py``
   (:ref:`characteristic-line-rule`).

   **Caught by:** no ``catches`` marker yet: the test-architect places it
   after re-dropping each arm under ``python -O -m pytest``. The candidate
   catchers, by the battery arm that re-drops each rule
   (``scratch/characteristic_architecture/p1_step_b3/gates/battery/``),
   all in ``tests/gates/derivations/test_characteristic_assembly.py``:
   ``test_the_slabs_derived_grading_converges_and_beats_twelve_fixed_halvings``
   and ``test_a_near_void_slab_with_open_walls_meets_its_closed_forms``
   (arm A18, 12 fixed halvings);
   ``test_the_escape_and_transmission_probabilities_are_the_closed_forms``
   at sphere :math:`\tau = 100` and 1000 (arm A16, the rim ungraded, and arm
   A20, the old ``chord_quadrature`` rule in :math:`b`);
   ``test_a_tiny_cavity_assembles_and_conserves`` and the small-radius rows
   of ``test_a_closed_body_conserves_its_emission`` (arms A17 and A20);
   ``test_a_wide_panel_before_a_thin_one_conserves_at_eight_points`` (arm
   A19); ``test_the_cylinders_direction_rule_is_gauss_in_the_polar_angle``
   (arm A21, the only red outside ``slow``); and
   ``test_every_block_entry_of_a_thin_panel_slab_is_resolved_at_eight_points``
   (arms A18 and A23, ``slow``: N1's grazing depth has no catcher outside
   ``slow``).

   **Lesson.** ⭐ **A quadrature whose integrand has features at the
   input's own scales is graded from those scales, never fixed at a
   working point; and its gate is an observable that reads the rule (here
   the walls' closed forms, entry by entry), on inputs outside the band the
   rule was tuned in, because an identity that holds line by line is
   blind to every rule over lines.**

.. error-entry:: ERR-102
   :title: The characteristic reference formed the white walls' I − Tα by subtraction, so the rounding of a transmission near 1 was amplified by the inverse of the absorption: closed-body conservation of a white-walled body was off by 1.3e-4 at Σ_t = 1e-12, and a body that absorbs nothing returned a flux of order 1e16 instead of a refusal

   **Status:** ✅ **FIXED 2026-10-06** in review, before the third rung of
   the characteristic reference was first committed (branch
   ``feature/characteristic-rung3``; ``71a207fa`` carries the fix and no
   commit carries the defect). Found by the elegance review; the user
   ruled the fix into the rung.

   **Module:** ``orpheus/derivations/continuous/characteristic/closure.py``
   (:class:`~orpheus.derivations.continuous.characteristic.closure.WallCoupling`:
   ``returning`` and ``update``) and the loss tally of
   ``LineRule.transport`` in ``assembly.py``. Theory:
   :ref:`characteristic-wall-coupling`.

   **Failure mode:** none of the six AI modes: a numerical-method defect in
   a **reference**, an algebraically exact expression evaluated as a
   difference of nearly equal numbers. Near void the walls exchange almost
   every neutron, the transmission :math:`T_{ww}` is within the absorption
   of 1, and :math:`1 - \alpha_w T_{ww}` keeps only the digits of
   :math:`T_{ww}` that differ from 1. The total-current mode of
   :math:`I - T\alpha`, whose eigenvalue is about what the body loses, is
   then fixed by rounding. On a body that loses nothing the matrix is
   exactly singular, and the subtraction moves the singularity by a
   rounding, so the solve returns a number.

   **What it did.** `[M]` 2026-10-06, the elegance review, a closed white
   sphere: conservation off by :math:`1.7 \times 10^{-7}` at
   :math:`\Sigma_t = 10^{-9}` and :math:`1.3 \times 10^{-4}` at
   :math:`10^{-12}`; a body absorbing nothing, the computed transmission
   missing 1 by :math:`1.1 \times 10^{-16}` and a block of
   :math:`2 \times 10^{16}`. `[M]` 2026-10-07, the archivist, the defect re-formed on the
   built tallies (the subtraction with the stored diagonal, 16 points):
   :math:`2.5 \times 10^{-7}` and :math:`1.3 \times 10^{-4}` at
   :math:`\Sigma_t = 10^{-9}` and :math:`10^{-12}` on the white sphere
   :math:`(0, 0.6, 1)`, :math:`1.8 \times 10^{-7}` and
   :math:`1.3 \times 10^{-4}` on the hollow sphere white inside and out,
   :math:`1.3 \times 10^{-7}` and :math:`1.9 \times 10^{-4}` on the slab
   between white walls, against :math:`10^{-15}` flat for the built
   coupling; and on a void sphere behind a white wall of amplitude 1 a
   block reaching :math:`1.1 \times 10^{16}`. With the diagonal formed from
   the loss but no balance row, the two bodies with two white walls still
   missed by :math:`7.7 \times 10^{-6}` and :math:`2.2 \times 10^{-5}` at
   :math:`10^{-12}` (the main agent).

   **How it hid.** (a) The gates' cross sections were of order 1, where
   the subtraction loses nothing: at :math:`\Sigma_t = 1` the subtraction
   and the built coupling agree to :math:`10^{-15}`. (b) The error grows
   only as the absorption falls, three decades of error for three decades
   of :math:`\Sigma_t`, so nothing near the gates' data hinted at it. (c)
   The lossless case's refusal was first an input predicate in
   ``LineRule.transport``, a second spelling of a condition the coupling
   itself determines, which the ruling moved into ``update`` with the
   balance row.

   **Fix.** The diagonal of :math:`I - T\alpha` is formed from the loss,
   :math:`(1 - \alpha_w) + \alpha_w(\ell_w + \sum_{w' \ne w}T_{w'w})`, every term
   a sum of non-negative parts with the absorbed fraction by ``expm1``; the
   last row of the system is replaced by the sum of all rows, the balance
   :math:`(1 - \alpha) + \alpha\ell`, so the nearly singular total-current
   mode is read from what the body loses; and a body with every
   :math:`\alpha = 1` and every :math:`\ell = 0` is refused exactly
   (``TrappedSource``) when a source reaches its walls, and gives the zero
   update when none does.

   **Caught by:** no ``catches`` marker yet: the test-architect places it
   after re-dropping the defect under ``python -O -m pytest``. The candidate
   catchers, by battery arm, in
   ``tests/gates/derivations/test_characteristic_assembly.py``:
   ``test_a_nearly_void_closed_body_conserves_its_emission`` at
   :math:`\Sigma_t = 10^{-6}`, :math:`10^{-9}` and :math:`10^{-12}`, the twelve
   rows arm N12 reddens (the subtraction's diagonal and no balance row, the
   defect as it stood; arm N2, the balance row alone removed, reddens the
   six rows of the two bodies with two white walls; arm N1, the diagonal
   alone, is blind, masked by the balance row);
   ``test_a_source_behind_walls_that_return_everything_in_a_lossless_body_is_refused``
   (arm A4, the refusal deleted); and
   ``test_a_lossless_body_with_no_source_has_an_empty_block`` (arm A15).

   **Lesson.** ⭐ **When a matrix is nearly singular in a mode whose
   eigenvalue is a physical quantity (here the fraction lost), form it from
   that quantity, tallied without cancellation, and fix the mode from the
   balance it satisfies; and refuse its exact singularity by the predicate
   that makes it exact, never by a determinant that rounding has already
   moved.**

.. error-entry:: ERR-103
   :title: The characteristic reference's direction rules were graded toward grazing and not toward the normal direction, where a thick body's attenuation e^{-τ/μ} is a layer of width 1/τ in 1/μ, so the slab's face-to-face transmission at τ = 30 missed 2E_3(τ) by 1.8e-4 at 8 points

   **Status:** ✅ **FIXED 2026-10-06** in review, before the third rung of
   the characteristic reference was first committed (branch
   ``feature/characteristic-rung3``; ``71a207fa`` carries the fix and no
   commit carries the defect). Found by the test-architect's re-review of
   the optical-scale fix (``scratch/characteristic_architecture/p1_step_b3/gates/slab_tw.py``).

   **Module:** ``orpheus/derivations/continuous/characteristic/assembly.py``
   (the private ``_grazing_ends`` of
   :class:`~orpheus.derivations.continuous.characteristic.assembly.LineRule`;
   since rung 5b in ``characteristic/lines.py``).
   Theory: :ref:`characteristic-line-rule`.

   **Failure mode:** none of the six AI modes: a numerical-method defect in
   a **reference**, a quadrature graded toward one end of its interval
   where the integrand has a feature at both. The direction rules run from
   the grazing direction to the normal one; the fix of ERR-101 graded them
   toward grazing. At the normal end the integrand is smooth in the
   cosine, but a line's attenuation through a body of normal optical depth
   :math:`\tau` is :math:`e^{-\tau s}` with :math:`s = 1/\mu \in [1, \infty)`,
   an exponential layer of width :math:`1/\tau` in :math:`s`, which on a
   thick body is narrower than one Gauss panel.

   **What it did.** `[M]` 2026-10-06, the test-architect: the slab's wall
   transmission against :math:`2E_3(\tau)` at 8 points missed by
   :math:`4.1 \times 10^{-11}` at :math:`\tau = 8` and
   :math:`1.8 \times 10^{-4}` at :math:`\tau = 30`. With the exponential ends
   on :math:`s \in [1, 2]` only, :math:`3.8 \times 10^{-11}` remained at
   :math:`\tau = 8`, from the layer's tail below :math:`\mu = 1/2`. After the
   fix, :math:`1.2 \times 10^{-15}` and :math:`2.2 \times 10^{-15}` (the main
   agent); `[M]` 2026-10-07, the archivist's probe on the built code,
   :math:`4.4 \times 10^{-16}` and :math:`2.2 \times 10^{-15}`.

   **How it hid.** (a) The normal end was taken for the easy end: the
   integrand is smooth there in the cosine, and the layer exists only in
   the variable :math:`1/\mu` that the attenuation is exponential in. (b)
   The margin study read bodies up to :math:`\tau = 2.3`, where the layer is
   wider than the interval. (c) The slab's closed-form rows reached
   :math:`\tau = 8`, where the miss was :math:`4 \times 10^{-11}`, four decades
   below the :math:`\tau = 30` value; a gate reads a feature of width
   :math:`1/\tau` only at a :math:`\tau` large enough for it to be narrow.

   **Fix.** The direction coordinate is graded toward the normal direction
   too: the exponential ends of the traversal rule at :math:`2^k` over the
   body's normal optical depth, placed on :math:`s \in [1, \infty)` and mapped
   back to :math:`\mu = 1/s` (the cylinder's polar angle alike, with the
   diameter's depth) (:ref:`characteristic-line-rule`).

   **Caught by:** no ``catches`` marker yet: the test-architect places it
   after re-dropping the defect under ``python -O -m pytest``. The candidate
   catcher, by battery arm A22 (the normal ends dropped), is the one row it
   reddens in ``tests/gates/derivations/test_characteristic_assembly.py``:
   ``test_the_escape_and_transmission_probabilities_are_the_closed_forms``
   at the slab's :math:`\tau = 30`.

   **Lesson.** ⭐ **Grade a quadrature toward every end where the integrand
   concentrates, in the variable it concentrates in (an attenuation
   exponential in the optical depth over the cosine is a layer in the
   reciprocal of the cosine, not in the cosine), and gate it at an input
   thick enough for the layer to be narrower than a panel.**

.. error-entry:: ERR-104
   :title: The characteristic reference's line rule did not grade the impact parameter toward the partial mirror's closure pole, which sits a distance (s(−ln a) + τ_out)/(2Σ_k) beyond every impact-panel top, so a sphere's wall reading under a = 0.99 was off by 2.8e-4 and, under a void outer shell, an interface reading by 5.1e-4 and the block's total by 2.6e-6, at 8 line points

   **Status:** ✅ **FIXED 2026-10-08** in ``b76b9a9d`` (branch
   ``feature/characteristic-point-reading``, P1 step (b) rung 5b). The
   defect was committed in the third rung's line rule (``71a207fa``) and
   found by the fifth rung's reading at a point: by the test-architect on a
   partial mirror's wall, then, after a first fix graded the outermost
   panel only, by qa's review at interior tangencies (its F1,
   ``scratch/characteristic_architecture/p1_step_b5b/qa/p1_hidden_pole.py``,
   ``p2_block_and_cyl.py``).

   **Module:** ``orpheus/derivations/continuous/characteristic/lines.py``
   (:class:`~orpheus.derivations.continuous.characteristic.lines.ImpactPanels`,
   whose ``distances`` carries the pole term and is read by
   :func:`~orpheus.derivations.continuous.characteristic.lines.impact_rule`;
   at the defect, the private ``_impact_rule`` of ``assembly.py``; at the
   fix, ``tangency_distances``, which #587 split into ``ImpactPanels``).
   Theory: :ref:`characteristic-grading-law`.

   **Failure mode:** none of the six AI modes: a numerical-method defect in
   a **reference**, a quadrature graded toward one feature of its integrand
   (the next radius's branch point) and not toward another that the input
   moves next to the interval. A line turning just inside the impact-panel
   top :math:`r_{k+1}` at the half-chord :math:`y \to 0` carries the cycle
   product :math:`\Pi = a\,e^{-(\tau_{\rm out} + 2\Sigma_k y)/s}` of its
   period, and the closure :math:`1/(1 - \Pi)` has a pole at
   :math:`y = -(s(-\ln a) + \tau_{\rm out})/(2\Sigma_k)`. On the outermost
   panel (:math:`\tau_{\rm out} = 0`) it is :math:`-\ln a/(2\Sigma)` from
   the rim, 0.002 at :math:`a = 0.99` and :math:`\Sigma = 2.4`; below a void
   or optically thin outer shell it is as close to an interior tangency.

   **What it did.** `[M]` 2026-10-08, the test-architect
   (``ta/measure_wall.log``, ``ta/measure_rim_block.log``), a sphere of
   radius 2 behind a partial mirror, the reading on the wall at 8 line
   points against the mpmath route: :math:`1.3 \times 10^{-8}`
   (:math:`a = 0.6`), :math:`1.6 \times 10^{-5}` (0.9),
   :math:`2.8 \times 10^{-4}` (0.99), converging algebraically
   (:math:`3.1 \times 10^{-6}` at 24); the block's
   :math:`\mathbf 1^{\mathsf T}K\mathbf 1` at :math:`a = 0.99`
   :math:`1.6 \times 10^{-9}` at 8 line points and
   :math:`2.1 \times 10^{-12}` at 32. After a first fix that graded the
   outermost panel only (a rim law), qa (``qa/p1_hidden_pole.log``,
   ``p2_block.log``): a void outer region under :math:`a = 0.99` off by
   :math:`5.1 \times 10^{-4}`, :math:`2.6 \times 10^{-5}` and
   :math:`5.8 \times 10^{-8}` at the interface at 8, 16 and 32 line points,
   :math:`3.0 \times 10^{-6}` on the wall, and the block's total by
   :math:`2.6 \times 10^{-6}` at 8; an optically thin outer region
   :math:`1.0 \times 10^{-6}` at its interface.

   **How it hid.** (a) The third rung's closed-form row for a specular
   wall, ``test_the_white_and_specular_laws_are_their_closed_forms_and_differ``,
   read the total :math:`\mathbf 1^{\mathsf T}K\mathbf 1` at amplitudes 0,
   0.5 and 1 and 16 line points (`[M]` ``git show a5492017``), where the
   pole is at least :math:`\ln 2/(2\Sigma)` from the rim or absent; the
   fix moved the gates' blocks by :math:`10^{-16}`, except at
   :math:`a = 0.6`, where the total moved by :math:`1.0 \times 10^{-10}`
   (qa's ``p12``). (b) Closed-body conservation holds line by line, so it
   cannot see a rule over lines (the lesson of ERR-101). (c) The wall
   reading is the first observable that weights the rim's lines most: the
   reading at a point's measure on the wall is :math:`\mathrm dy` at
   :math:`y \to 0`. (d) The first fix carried the pole's distance for one
   panel, the outermost, and declared a void outer panel inert ("a void
   outer panel changes nothing"), which is true of the rim and false of
   the tangency below it.

   **Fix.** The grading law at every impact-panel top
   (:ref:`characteristic-grading-law`): toward :math:`y = 0` on panel
   :math:`k`, the distance to the nearest of the next radius's branch
   point, the turning slot's layer and the closure's pole, with
   :math:`\tau_{\rm out}` read from the kernel's chord of the tangent line.
   `[M]` qa's second round: the void outer region
   :math:`7.1 \times 10^{-15}` at the interface and
   :math:`\le 4.4 \times 10^{-16}` on the wall at 8 line points; the block's
   total :math:`\le 3.3 \times 10^{-16}`.

   **Caught by:** the rows reddened by the pole term's removal under
   ``python -O -m pytest``, every row of each function:
   ``tests/gates/derivations/test_characteristic_reading.py::test_a_void_or_thin_outer_shell_under_a_near_one_mirror_is_read_to_the_bar``
   (the void and thin outer shells, interface and wall) and
   ``tests/gates/derivations/test_characteristic_reading.py::test_the_blocks_total_under_a_void_or_thin_outer_shell_is_the_closed_form``.
   `[M]` 2026-10-08: the test-architect's arm grading the outermost panel
   top only reddens their 6 rows (``ta/battery/verdicts.md``); the
   archivist's arm removing the pole term reddens the same 6 and 12 more,
   the partial mirror's wall rows at 0.6, 0.9 and 0.99 and its blocks at
   0.9 and 0.99 among them, whose functions also hold rows the arm leaves
   green and so carry no marker.

   **Lesson.** ⭐ **A quadrature over lines is graded toward every
   singularity of the line's transport, and the closure's pole is one:
   derive its distance at every place a line can turn, not at the one
   place the first failure was seen.**

.. error-entry:: ERR-105
   :title: The characteristic reference's cylinder rule did not grade the impact parameter toward the turning slot's exponential layer e^{−2Σy/sinθ}, which at the slowest polar angle the rule samples (sinθ ≈ 1e-7) is far narrower than a piece, so a three-region cylinder read at an interface was off by 1.0e-6 and on its vacuum wall by 7.9e-8, at 8 line points

   **Status:** ✅ **FIXED 2026-10-08** in ``b76b9a9d`` (branch
   ``feature/characteristic-point-reading``, P1 step (b) rung 5b). The
   defect was committed in the third rung's line rule (``71a207fa``) and
   found by the fifth rung's reading at a point: on the cylinder's wall by
   the test-architect (the verification spec's finding 6), at an interface
   by qa (its F2, ``scratch/characteristic_architecture/p1_step_b5b/qa/p2_block_and_cyl.py``).

   **Module:** ``orpheus/derivations/continuous/characteristic/lines.py``
   (:meth:`ImpactPanels.distances
   <orpheus.derivations.continuous.characteristic.lines.ImpactPanels.distances>`,
   the layer term, and
   :meth:`ImpactPanels.lifted_rule
   <orpheus.derivations.continuous.characteristic.lines.ImpactPanels.lifted_rule>`,
   which grades the cylinder's one impact rule at the smallest
   :math:`\sin\theta`; at the defect, the private ``_impact_rule`` of
   ``assembly.py``; at the fix, ``tangency_distances``, retired in #587;
   from #587 to the axial lift, ``impact_per_polar``, which graded each
   polar angle at its own speed). Theory:
   :ref:`characteristic-grading-law`,
   :ref:`characteristic-axial-lift`.

   **Failure mode:** none of the six AI modes: a numerical-method defect in
   a **reference**, a feature in one coordinate whose width is set by
   another coordinate. A line turning just inside :math:`r_{k+1}` crosses
   the turning slot, in-plane length :math:`2y`, with transmission
   :math:`e^{-2\Sigma_k y/s}`, an exponential layer of width
   :math:`s/(2\Sigma_k)` in :math:`y`. On the sphere :math:`s = 1` and the
   exponential rim grading resolves it; on the cylinder
   :math:`s = \sin\theta`, down to :math:`\sin\theta_{\min} \approx
   10^{-7}` on the gates' bodies. The rule was then a tensor product,
   which applied one impact rule at every polar angle, so the layer could
   be graded at the slowest speed or not at all.

   **What it did.** `[M]` 2026-10-08, the three-region vacuum cylinder at
   8 line points against Bickley's :math:`\mathrm{Ki}_2` route: on the wall
   :math:`7.9 \times 10^{-8}` with basis layers 0 (:math:`1.4 \times 10^{-9}`
   at 16; the test-architect, ``ta/measure_cyl_vac_wall.log``); at the
   interface :math:`x = 1.5`, :math:`1.0 \times 10^{-6}` and
   :math:`1.8 \times 10^{-8}` at 8 and 16 (qa, ``qa/p2_cyl.log``).

   **How it hid.** (a) The sphere has :math:`s = 1`, and its exponential
   rim grading covers the layer; the third rung's cylinder rows are
   ``slow`` and read totals. (b) Before the reading no gate read a point,
   and the reading's first cylinder rows sat at :math:`x = 1.1` and on the
   wall, none on an interior radius, where a point's measure is
   :math:`\mathrm dy` at the tangency (qa's F2). (c) A first fix graded the layer at
   the wall only, and a floor placed on every grading distance at the same
   time (so that no impact node rounded onto a panel top, ERR-106) set the
   cylinder's grading whatever the layer term said: the elegance review's
   probe found the rule with the computed rim identical to the rule with
   rim 0 on 2 of 2 cylinder fixtures, so the wall's improvement was the
   floor's and the layer term went unexercised.

   **Fix.** The grading law's layer term at every impact-panel top
   (:ref:`characteristic-grading-law`), first in ``b76b9a9d`` at the
   slowest projected speed the tensor rule sampled. `[M]` qa's second
   round: the interface :math:`1.4 \times 10^{-15}` and
   :math:`2.2 \times 10^{-16}` at 8 and 16 line points, at 2.3 and 2.6 times
   the ungraded rule's cost of the reading there. #587 made the rule
   iterated (``200b4233``): each polar angle's impact rule was graded at its own
   :math:`\sin\theta`.
   `[M]` 2026-10-08: the ``ABA`` cylinder's block went from 308 480 lines to
   102 320 for the same k to :math:`8.3 \times 10^{-15}`, and qa measured
   the readings above unchanged within :math:`2 \times 10^{-15}`. The axial
   lift (P3 step 3, 2026-10-11) grades one impact rule at the smallest
   :math:`\sin\theta` again, read on in-plane lines at every polar node's
   speed (:ref:`characteristic-axial-lift`); the layer term is unchanged,
   and per polar node that rule is no worse than the node's own rule times
   1.5 plus :math:`10^{-14}` on 384 of 384 nodes (`[M]` the test-architect,
   ``p3/step3/ta/per_polar_probe.log``).

   **Caught by:**
   ``tests/gates/derivations/test_characteristic_reading.py::test_a_small_cylinders_layer_is_graded_outside_slow``,
   whose ``catches`` marker sits on the function and so covers both of its
   rows: ``[interface]``, outside ``slow``, read in process, and ``[wall]``
   (``slow``), read through the door
   (``CharacteristicDerivation.evaluate(PointValue)``, a traced-memo
   client) since #405 P3 concept 2 (``94143ecd``,
   :ref:`verification-reference-cache-clients`). The two rows reach a
   re-drop differently. An in-process mutation reaches ``[interface]``
   only: `[M]` 2026-10-17, qa's review of concept 2 (its M5, on the landed
   tree, without ``bypass()``), the arm removing the layer term reddens
   ``[interface]`` at :math:`1.1 \times 10^{-8}` against the band
   :math:`10^{-12}`, and ``[wall]`` stays green, because the store serves
   the reading that the unmutated source computed. ``[wall]`` reddens only
   when the mutation reaches the generation, under ``bypass()`` entered at
   ``pytest_configure`` or on a mutated copy of the tree: `[M]` 2026-10-17,
   the test-architect under ``bypass()`` (the concept-2 specification's
   section 6,
   ``scratch/characteristic_architecture/p3/c3/concept2/ta/runs/err105_q4.log``),
   ``[wall]`` :math:`4.8 \times 10^{-7}` and ``[interface]``
   :math:`1.1 \times 10^{-8}`, both red. The catcher in the default tier is
   therefore ``[interface]``, and it needs no bypass. Before concept 2 both
   rows read in process: `[M]` 2026-10-08, the test-architect's arm
   removing the layer term reddened the interface row, the one row outside
   ``slow`` it reddens (``ta/battery/verdicts.md``), and the archivist's
   re-drop of the same arm on the function alone reddened both rows
   (37 s). The three-region cylinder's interface row,
   ``test_a_cylinders_interface_point_is_read_to_the_bar`` (``slow``, read
   through the door since concept 2), was written as a catcher and has not
   been re-dropped with this arm.

   **Lesson.** ⭐ **When a feature's width in one coordinate is set by
   another coordinate, integrate iteratively and grade the inner rule at
   each outer node's own value (a tensor rule must grade at the extreme
   value the other coordinate samples, and pays for it at every other
   node: 3.0 times the lines on the ABA cylinder); and gate the feature
   where the point's measure weights it, at every radius, not only the
   wall.**

   **The lesson, amended 2026-10-11.** The axial lift returned to the
   tensor rule graded at the extreme value: once one in-plane chord serves
   every polar node, the finer impact rule is paid once per in-plane line,
   not once per 3-D line, and the per-polar rule's distinct impact nodes
   prevented the sharing. What stands: grade the feature where its width
   is set, at every radius, and gate it where the point's measure weights
   it. Whether to iterate is a cost question that depends on whether the
   inner object can be shared across the outer nodes.

.. error-entry:: ERR-106
   :title: The characteristic reference chorded each line from its stored impact parameter b, known to an ulp, which near a tangency loses the half-chord: a sphere's wall reading under a partial mirror drifted as about 3e-15/(1 − a) at every resolution (6.6e-12 at a = 0.999), and nodes graded below b's resolution made tangent lines the block dropped silently

   **Status:** ✅ **FIXED 2026-10-08** in ``b76b9a9d`` (branch
   ``feature/characteristic-point-reading``, P1 step (b) rung 5b; #590).
   The defect was committed in the third rung's line rule (``71a207fa``)
   and found by the fifth rung: tangent lines on a cylinder by the
   test-architect, the drift by qa (its F3,
   ``scratch/characteristic_architecture/p1_step_b5b/qa/p4_near_one.py``,
   ``p8_b_rounding.py``).

   **Module:** ``orpheus/geometry/chord.py``
   (:class:`~orpheus.geometry.chord.RadialImage`, its level and
   :func:`~orpheus.geometry.chord.half_chord`, in
   ``orpheus/geometry/chart.py`` when the entry was written; and
   :meth:`ConcentricPartition.chord
   <orpheus.geometry.chord.ConcentricPartition.chord>`'s ``level``) and
   ``orpheus/derivations/continuous/characteristic/lines.py``
   (:class:`~orpheus.derivations.continuous.characteristic.lines.Lines`,
   which carries each line's level). Theory: :ref:`chart-and-chord-level`.

   **Failure mode:** none of the six AI modes: a representation defect,
   a quantity known exactly at one stage and rebuilt from a rounded proxy
   at the next. The impact rule places its nodes in the half-chord
   :math:`y = \sqrt{r_{k+1}^2 - b^2}` and knows :math:`y` exactly; it
   derived :math:`b` from :math:`y`, built a line from :math:`b`, and the
   chord re-formed :math:`\sqrt{(r - b)(r + b)}` from the line's :math:`b`,
   rounded through the line's moment. Near the tangency
   :math:`\mathrm dh/\mathrm db = -b/h`, so an ulp of :math:`b` moves the
   half-chord by about :math:`\epsilon b^2/h`; below
   :math:`h \approx \sqrt{2r\,\epsilon(r)}`, :math:`b` rounds onto :math:`r`
   and the line makes no crossing at all.

   **What it did.** `[M]` 2026-10-08, qa (``qa/p4_near_one.log``,
   ``p8_b_rounding.log``), a homogeneous sphere of radius 2 read on its
   wall at 8 to 64 line points: :math:`2.8 \times 10^{-12}` to
   :math:`6.6 \times 10^{-12}` at :math:`a = 0.999`,
   :math:`1.2 \times 10^{-10}` to :math:`2.8 \times 10^{-10}` at 0.99999,
   :math:`1.3 \times 10^{-8}` to :math:`4.2 \times 10^{-9}` at 0.999999,
   not converging in the line points; the rule's own sum of the exact
   integrand at the exact :math:`y` read :math:`2.2 \times 10^{-16}`, and at
   the realised :math:`y'` the code's error to two digits;
   :math:`y'/y - 1` reached :math:`1.4 \times 10^{-2}`. The closure
   amplifies the half-chord's error by :math:`1/(1 - a)` near the
   tangency. At the extreme, the test-architect
   (``ta/measure_cylinder_rim_floor0.log``): on a cylinder under
   :math:`a = 0.9` and 0.99 graded toward its slowest polar speed, 4 and
   52 impact nodes rounded onto the wall; their lines were tangent, the
   block dropped them silently, and the reading refused them.

   **How it hid.** (a) At the gates' albedos the drift is below every band
   (:math:`3 \times 10^{-15}/(1 - a)` is :math:`7.5 \times 10^{-15}` at
   0.6). (b) The verification spec attributed the growth with :math:`a`
   to the closure's rounding amplified by :math:`1/(1 - a)`
   (`[REFUTED 2026-10-08]` by qa's ``p6`` and ``p8``: :math:`1 - \Pi` by
   ``expm1`` is exact; the drift is the coordinate). (c) The extreme case
   was patched first: a floor on every grading distance at
   :math:`\sqrt{2r\,\epsilon(r)}` times a margin over the first Gauss
   node's fraction (``_B_MARGIN``) kept nodes off the panel top, and a
   clamp :math:`\max(c - b, 0)` kept a point's parameters finite. The floor
   coarsened as the points grew and left the drift (qa's ``p7``: removing
   it left the drift unchanged).

   **Fix.** A radial line's image carries an exact level, a radius and
   the half-chord there, and every half-chord is
   :math:`\sqrt{(r - r_*)(r + r_*) + y_*^2}` (:ref:`chart-and-chord-level`);
   each node of the impact rule passes its panel top and its own
   :math:`y`, and a line through a point in a given direction passes
   :math:`(c, c|\Omega_x|/|P\Omega|)`. The floor, its margin and the clamp
   are retired. `[M]` 2026-10-08 (``ta/measure_widened.log``): the wall at
   :math:`a = 0.999` and 0.99999 :math:`1.1 \times 10^{-15}` and
   :math:`4.4 \times 10^{-16}`; the grazing directions
   :math:`\mu = \pm 2^{-40}` on the wall, refused before, read to
   :math:`7.8 \times 10^{-16}`.

   **Caught by:** the rows reddened by the level's removal from the chord
   (``ta/battery/verdicts.md``, arm ``level-dropped``, every row of each
   function):
   ``tests/gates/derivations/test_characteristic_reading.py::test_the_wall_reading_as_the_mirror_tends_to_one_holds_the_bar``,
   ``tests/gates/derivations/test_characteristic_reading.py::test_a_direction_grazing_the_wall_is_read_through_its_level``,
   ``tests/gates/geometry/test_chord_level.py::test_a_line_whose_rounded_b_is_the_level_still_crosses_it``
   and
   ``tests/gates/geometry/test_chord_level.py::test_the_half_chord_at_the_level_is_the_level_half_chord_exactly``.
   The same arm reddens the wall row of
   ``test_the_angular_flux_integrated_over_the_box_is_the_reading``, whose
   other rows it leaves green, so that function carries no marker.

   **Lesson.** ⭐ **Never rebuild an exact quantity from a rounded proxy
   of it: when a rule knows a coordinate exactly, carry that coordinate
   to the consumer, because near a singularity of the map back one ulp of
   the proxy is the whole quantity.** Here the map back is the half-chord
   of :math:`b`, with :math:`\mathrm dh/\mathrm db \to \infty` at the
   tangency.

.. error-entry:: ERR-107
   :title: Collision probability weighted the sphere's rule over the impact parameter by y with the cylinder's literal 2, where the measure on lines is 2πy dy, so every sphere first-collision probability was 1/π of the truth, in production CPMesh and in the flat_source_cp reference alike; the root of #283 and #509

   **Status:** ✅ **FIXED 2026-10-11** on branch
   ``refactor/kernel-p2-reference`` (#578, P2 group D: the density is read
   from the geometric kernel). Found 2026-10-10 by the test-architect,
   whose first-collision gate (D1) read a ratio of 3.1416 on the tree it
   was written against; diagnosed by the numerics investigator
   (``scratch/characteristic_architecture/p2/cp_pi_investigation/memo.md``,
   probes A to I). Its symptoms were filed as #283 (the sphere's row sums
   saturating at :math:`1/\pi`, amplified by the white closure) and #509
   (the white sphere not flat at large optical radius).

   **Module:** ``orpheus/cp/solver.py``
   (:class:`~orpheus.cp.solver.CPMesh`, ``_setup_spherical`` and
   ``_compute_radial_rcp``) and
   ``orpheus/derivations/continuous/flat_source_cp/geometry.py``
   (:meth:`FlatSourceCPGeometry.outer_y_weight
   <orpheus.derivations.continuous.flat_source_cp.geometry.FlatSourceCPGeometry.outer_y_weight>`
   and :func:`~orpheus.derivations.continuous.flat_source_cp.geometry.build_cp_matrix`).
   Theory: :ref:`the sphere's measure on lines <cp-sphere-measure-on-lines>`,
   :ref:`chart-and-chord-measure`.

   **Failure mode:** #3 Missing factor, by #6 Convention drift. The
   density of the measure on lines over the impact parameter is
   :math:`S_{d-2}\,y^{d-2}`: :math:`S_0 = 2` on the cylinder (the two lines
   at :math:`\pm y`) and :math:`S_1 y = 2\pi y` on the sphere (the ring of
   radius :math:`y`). Both codes wrote the cylinder's 2 as a literal
   factor of every collision rate, ``2.0 * np.dot(y_wts, ...)``, and gave
   the sphere the extra weight :math:`y`, so the sphere's density was
   :math:`2y`. The weight's docstring explained the missing :math:`2\pi` as
   "absorbed into ``surface_area``", which is false: the surface area enters
   only the white closure, and the volumes are the true
   :math:`\tfrac43\pi(R_i^3 - R_{i-1}^3)`. In the thick limit the self term
   tended to :math:`\Sigma_t V/\pi` instead of :math:`\Sigma_t V`.

   **What it did.** `[M]` 2026-10-10 (the memo, probes A and B): the
   sphere's :math:`P_c` read 0.02265129, 0.15048030 and 0.27151786 at
   :math:`\tau = 0.1, 1, 5` against 0.07116111, 0.47274781 and 0.85299850
   (the closed form and a point-based 3-D escape integral, which share no
   chord and agree with each other to :math:`4 \times 10^{-14}`): a ratio of
   3.141593 at each, in production and in the reference; with the weights
   times :math:`\pi`, within :math:`1.1 \times 10^{-10}`. The cylinder agreed
   with its own point integral to :math:`10^{-4}`. Under a white boundary
   the closure renormalised most of it away: on a two-group A|B sphere
   (0.5 cm, 1.0 cm; 10 + 10 cells) :math:`k` moved from 0.41401712 to
   0.41408140 (:math:`\Delta k = 6.4 \times 10^{-5}`) and the
   max-normalised flux by up to 13.6 %. At large optical radius the white
   closure clamped (:math:`\sum P_{\rm in} = 1.21 > 1` at
   :math:`\Sigma R = 5`, three regions; the test-architect), and the
   homogeneous white sphere was not flat: :math:`k/k_\infty - 1 = 4.7 \times 10^{-2}`
   at :math:`R = 10` with two groups (#509, measured 2026-09-25).

   **How it hid.** (a) A homogeneous one-region cell under a white
   boundary has :math:`P^\infty = 1` whatever :math:`P^{\rm cell}` is, so
   every white homogeneous gate read :math:`k = k_\infty` exactly. (b)
   Production and the reference were compared with each other, and they
   shared the spelling (X4). (c) The heterogeneous S\ :sub:`N`-against-CP
   rows carried a tolerance of 0.10 against a :math:`\Delta k` of
   :math:`6.4 \times 10^{-5}`. (d) Under vacuum the :math:`\pi` is a uniform
   scale of the transport operator, which lies in the stabiliser of the
   :math:`k` that ``solve_cp`` reports (ERR-110): the vacuum probe read the
   same :math:`k` with and without the fix. (e) The docstring's "absorbed"
   gave the missing factor a reason, and nobody measured an absolute
   :math:`P^{\rm cell}` against an independent ground. #509 recorded the
   symptom as strict expected failures for two weeks.

   **Fix.** Both codes weight their rule by the in-plane density of the
   measure on lines, then spelled ``Chart.beam_density`` and now the line
   quotient's fibre in production
   (:meth:`LineFibre.density <orpheus.geometry.manifold.LineFibre.density>`)
   and ``BodyForms.beam_density`` in the reference
   (2 on the cylinder, :math:`2\pi y` on the sphere), and the literal
   ``2.0 *`` is gone from both collision-rate lines; the factor 2 that
   turns a half chord into a full chord stays. The reference's slab weight
   became 0.5 to keep the slab unchanged. The labelled equations
   :eq:`second-diff-sph`, :eq:`self-sph` and
   :eq:`cp-unified-outer-integration` carry :math:`2\pi y\,dy`. The three
   white sphere cells that were strict xfails citing #509 pass.

   **Caught by:**
   ``tests/gates/cp/test_cp_first_collision.py::test_the_first_collision_probability_is_the_closed_form``
   (the sphere rows of both routes; it reads :math:`P^{\rm cell}` with no
   closure, against the closed forms of
   ``tests/gates/derivations/_characteristic_mp.py``), and the sphere cells
   of ``tests/gates/cp/test_white_boundary_infinite_medium.py`` at large
   optical radius (qa, 2026-10-11: removing the :math:`\pi` reddens 18
   rows).

   **Lesson.** ⭐ **A density spelled as "the cylinder's constant times the
   sphere's extra factor" is an analogy, not a derivation: read the measure
   from the one place that derives it per chart, and gate an absolute
   probability against a closed form, because a closure renormalisation, a
   shared-spelling comparison and a scale-invariant eigenvalue are all
   blind to a uniform factor.**

.. error-entry:: ERR-108
   :title: The Peierls cylinder-3D surface response (compute_G_bc_cylinder_3d, and compute_G_bc_cylinder_3d_mode through the Knyazev helper with direction_sign = -1) paired the exit distance of the ray along +cos ω with the optical depth of the ray along -cos ω, which agree only on a homogeneous cylinder: 1.2 % to 11 % off on a three-region cylinder

   **Status:** ✅ **FIXED 2026-10-11** on branch
   ``refactor/kernel-p2-reference`` (#578, P2 group P: the Peierls ray
   layer on the geometric kernel). Found by the main agent while moving the
   consumers onto one ray per observer
   (``scratch/characteristic_architecture/p2/p_baseline/cyl3d_oracle.py``),
   confirmed by qa against an independent 3-D ray trace
   (``scratch/characteristic_architecture/p2/qa/q1_cyl3d_oracle.py``).

   **Module:** ``orpheus/derivations/continuous/peierls_nystrom/geometry.py``
   (:func:`~orpheus.derivations.continuous.peierls_nystrom.geometry.compute_G_bc_cylinder_3d`
   and the Knyazev mode integrand that
   :func:`~orpheus.derivations.continuous.peierls_nystrom.geometry.compute_G_bc_cylinder_3d_mode`
   reads). Theory: :ref:`peierls-ray-layer`.

   **Failure mode:** #1 Sign flip. The in-plane distance to the outer
   surface, :math:`d_{2D} = -r\cos\omega + \sqrt{R^2 - r^2\sin^2\omega}`,
   is the distance along the direction of cosine :math:`+\cos\omega`; the
   optical depth over it was read along :math:`-\cos\omega`
   (``optical_depth_along_ray(r, direction_sign * c, d, ...)`` with
   ``direction_sign = -1`` for the response, and ``-cos_psi`` in
   ``compute_G_bc_cylinder_3d``). The escape consumer
   (:func:`~orpheus.derivations.continuous.peierls_nystrom.geometry.compute_P_esc_cylinder_3d_mode`,
   ``direction_sign = +1``) was consistent. The exit cosine
   :math:`\mu_{2D} = (r\cos\omega + d_{2D})/R` was formed along
   :math:`+\cos\omega` too.

   **What it did.** `[M]` 2026-10-11, the archivist's re-run of qa's oracle
   (the uncollided scalar flux at :math:`(r, 0, 0)` from an isotropic
   incident flux on the outer cylinder,
   :math:`G(r) = \tfrac1\pi\int_{4\pi} e^{-\tau_{3D}(\Omega)}\,\mathrm d\Omega`
   by a 3-D ray trace in ``scipy``, with no Bickley function and no
   reduction), radii :math:`(0.5, 1.1, 2.0)`, :math:`\Sigma_t = (0.7, 3.1, 0.2)`,
   observers at :math:`r = 0.3, 0.8, 1.5, 1.95`: the old pairing off by
   1.19 %, 0.92 %, 10.9 % and 10.3 % at ``n_surf_quad = 8`` (1.19 %, 1.06 %,
   11.0 %, 10.3 % at 16); the one-ray reading within
   :math:`5.0 \times 10^{-12}` to :math:`2.3 \times 10^{-5}` at 16, the
   remainder the angular rule's. On a homogeneous cylinder the two agree
   to :math:`3.6 \times 10^{-15}`.

   **How it hid.** (a) On one region the depth over a distance is
   :math:`\Sigma_t d` whatever the direction, and the module short-circuited
   one region to exactly that, so the direction argument was never read.
   (b) Every gate of these responses was single-region: `[M]` 2026-10-10
   (the test-architect's spy), 0 of the 16 936 calls the not-slow suite made
   into the depth walker were multi-region. (c) The symbolic gates verify
   the one-region origin of the expansion
   (``tests/gates/derivations/test_peierls_cylinder_g_bc_3d_symbolic.py``),
   where the pairing cannot matter. (d) The distance and the depth came from
   two calls, each with its own direction argument, so nothing tied them to
   one ray.

   **Fix.** One ray carries the distance, the depth and the exit cosine:
   :meth:`CurvilinearGeometry.rays_from
   <orpheus.derivations.continuous.peierls_nystrom.geometry.CurvilinearGeometry.rays_from>`
   along the cosine :math:`\cos\omega`, the depth
   ``rays.chord.line_integral(sig_t, rays.ahead)`` and the cosine
   ``rays.chord.cosine_at(R)``. ``direction_sign`` is gone.

   **Caught by:**
   ``tests/gates/derivations/test_peierls_ray.py::test_the_cylinder_3d_responses_are_their_characteristic_integrals``
   (both rows: the response at four observers on the three-region cylinder
   against its characteristic integral evaluated entirely in mpmath, one
   ray per direction, Bickley's function by quadrature; first red, the old
   pairing restored).

   **Lesson.** ⭐ **Read every quantity of one ray from one ray object: a
   distance and a depth computed by two calls, each with a direction
   argument, can disagree in direction, and a homogeneous fixture makes the
   disagreement exact.**

.. error-entry:: ERR-109
   :title: The Peierls consumers short-circuited one region to τ = Σ_t ρ without reading inner_radius, so on a hollow single-region body a ray that crossed the cavity counted it as material: 1.4 % to 22 % on 13 (function, geometry, mode) rows over 7 response functions

   **Status:** ✅ **FIXED 2026-10-11** on branch
   ``refactor/kernel-p2-reference`` (#578, P2 group P), by the move of the
   ray layer onto the geometric kernel, which has no single-region branch.
   The change in value was found by qa's review of the move (its F2,
   ``scratch/characteristic_architecture/p2/qa/q7_hollow_single.py`` and
   ``q8_hollow_single_oracle.py``); the main agent's own old-against-new
   probe had covered three-region bodies only.

   **Module:** ``orpheus/derivations/continuous/peierls_nystrom/geometry.py``
   (the ``if len(radii) == 1: tau = sig_t[0] * rho`` branches of the
   response and escape integrands; 14 such sites at ``HEAD`` of the branch,
   2 of which also tested ``inner_radius == 0``). Theory:
   :ref:`peierls-ray-layer`.

   **Failure mode:** #6 Convention drift. The shortcut's premise, "one
   region, so the ray's depth is :math:`\Sigma_t` times its length", holds
   where it was written, on a solid body. A hollow body
   (``inner_radius > 0``) with one region has two segments on a ray that
   crosses the cavity, the material and the void, and the count of
   ``radii`` does not see the cavity.

   **What it did.** `[M]` 2026-10-11, the archivist's re-run of qa's ``q7``
   (hollow, :math:`r_0 = 0.3`, :math:`R = 2`, :math:`\Sigma_t = 0.8`, observers
   at 0.4, 0.9, 1.5, 1.95, 8 angular points, 15 digits),
   :math:`\max|{\rm new} - {\rm old}|/\max|{\rm old}|`: ``compute_G_bc``
   :math:`1.9 \times 10^{-2}` (sphere) and :math:`1.4 \times 10^{-2}`
   (cylinder); ``compute_G_bc_mode`` :math:`1.9 \times 10^{-2}` and
   :math:`5.2 \times 10^{-2}` (sphere, modes 0 and 1), :math:`1.4 \times 10^{-2}`
   and :math:`5.9 \times 10^{-2}` (cylinder); ``compute_G_bc_inner`` and
   ``compute_G_bc_inner_mode`` (mode 0) 0.218 (cylinder);
   ``compute_G_bc_cylinder_3d`` and both cylinder-3D mode functions at mode
   0 :math:`2.9 \times 10^{-2}`, at mode 1 :math:`8.7 \times 10^{-2}`. The
   other consumers the probe ran agreed to :math:`10^{-12}`. qa's ``q8`` read the new values
   against the consumers run on an independent oracle of the rays with a
   void cavity: within :math:`4.4 \times 10^{-16}`, where the old ones were
   off by :math:`1.4 \times 10^{-2}` to 0.18 (`[M]` qa, 2026-10-11).
   These are measured against the consumers' own definitions as they then
   stood; the cylinder's ``compute_G_bc_inner`` and ``compute_G_bc_outer``
   were themselves wrong in definition (ERR-111, ERR-112) and have since
   changed form, so their rows here record the cavity defect only.

   **How it hid.** (a) The single-region consumer rows were solid, where
   the shortcut is exact, and the multi-region ones never entered it; no
   row ran a hollow body with one region.
   (b) The theory page advertised the shortcut as a speed-up ("about
   :math:`2\times` faster than the multi-region path"), so it read as an
   optimisation of a correct form. (c) Fixing it changed no gate: the
   difference was a value nothing pinned.

   **Fix.** There is no single-region branch: every depth is the kernel's
   line integral over the ray's slots, the cavity is the partition's inner
   exterior, and the exteriors are void
   (:meth:`Chord.line_integral <orpheus.geometry.chord.Chord.line_integral>`).

   **Caught by:**
   ``tests/gates/derivations/test_peierls_ray.py::test_a_hollow_single_region_body_has_a_void_cavity_in_each_consumer``
   (each consumer the shortcut got wrong, on the hollow single-region body
   above, against its integral written in mpmath with the cavity void; first
   red, the cavity filled with the region's :math:`\Sigma_t`).

   **Lesson.** ⭐ **A fast path keyed on a count inherits the premise of the
   object it was written for; when the object gains a field the count does
   not see (here the inner radius), the fast path is wrong on exactly the
   new cases. A fast path whose general path costs nothing measurable is
   deleted, not guarded.**

.. error-entry:: ERR-110
   :title: CPSolver.compute_keff divides production by net removal with no leakage term, a premise ("L structurally zero") true only under a white boundary, so solve_cp's k under a vacuum outer law is not the eigenvalue of the CP pencil it iterates, off by factors of 2.4 to 32 in every geometry

   **Status:** ⛔ **OPEN**, #546 (the user's ruling of 2026-10-10: CP's
   operator pencil is a later campaign). Found by the numerics
   investigator while diagnosing ERR-107
   (``scratch/characteristic_architecture/p2/cp_pi_investigation/memo.md``,
   §2, probes C, E, G and H). The CP twin of ERR-064.

   **Module:** ``orpheus/cp/solver.py``
   (:meth:`CPSolver.compute_keff <orpheus.cp.solver.CPSolver.compute_keff>`).
   Theory: :doc:`/theory/methods/collision_probability`.

   **Failure mode:** #3 Missing factor and #6 Convention drift. The
   functional is :math:`k = \langle V, \chi\nu\Sigma_f\phi\rangle /
   \langle V, (\Sigma_t - \Sigma_s - 2\Sigma_{2n})\phi\rangle`, the balance
   with the leakage term omitted (#3); its docstring states the premise,
   "the leakage :math:`L` structurally zero (:math:`P^\infty` is the
   infinite-lattice ...)", which holds where :math:`P^\infty` closes the
   cell (white) and is never checked at a vacuum law, where it is false (#6).

   **What it does.** `[M]` 2026-10-10, the memo's table: ``solve_cp``'s
   :math:`k` against the dominant eigenvalue of
   :math:`(I - TS)^{-1}TF` built densely from the same :math:`P^\infty`
   matrices, and an S\ :sub:`N` reference:

   .. list-table::
      :header-rows: 1
      :widths: 34 22 22 22

      * - Case
        - ``solve_cp`` :math:`k`
        - CP pencil eigenvalue
        - S\ :sub:`N` reference
      * - slab, 4 + 4 cells, vacuum on the right
        - 1.230176
        - 0.501609
        - 0.519760 (GL-32)
      * - slab, 32 + 32 cells
        - 1.231759
        - 0.519709
        - 0.520037 (GL-32)
      * - cylinder, Jacobi / Gauss–Seidel
        - 0.938053 / 0.807750
        - 0.041542
        - 0.041847
      * - sphere, density :math:`2\pi y` (ERR-107 fixed)
        - 0.591297
        - 0.018380 to 0.018456 (10 to 40 cells)
        - 0.018470 (GL-32, 40 + 40 cells)

   The Jacobi and Gauss–Seidel modes disagree with each other by 14 % on
   the cylinder.

   **How it hides.** (a) Every CP eigenvalue gate runs a white boundary,
   where the premise holds. (b) Under vacuum the iteration
   :math:`\phi \leftarrow T(S\phi + F\phi/k)/\max` is invariant under a
   uniform scale of :math:`T`, and the functional reads only the flux
   shape, so a scale defect of :math:`T` (ERR-107) lies in its stabiliser
   (Mode 12) and the vacuum probe of ERR-107 was inconclusive. (c) A
   docstring recorded the wrong value as the expected one: the retired row
   ``test_the_slab_kernel_drops_the_left_law`` recorded 1.2301755431553738,
   where the eigenvalue is 0.5016, and asserted only that two left laws
   gave the same :math:`k`, so it was green. Its record is kept, with this
   correction beside it, in the docstring of
   ``tests/gates/cp/test_cp_dropped_laws_are_refused.py``.

   **Repair, validated and not landed.** The balance with the escape term,
   :math:`r_{ig} = \sum_j P^\infty_{ij,g}` the row sum:

   .. math::

      k \;=\; \frac{\langle V r,\ \chi\,\nu\Sigma_f\,\phi\rangle}
                  {\langle V,\ (\Sigma_t - \Sigma_s - 2\Sigma_{2n})\phi\rangle
                   + \langle V(1 - r),\ (S + 2N_{2n})\phi\rangle},

   which reduces to today's functional at :math:`r \equiv 1` (white).
   Monkeypatched into ``compute_keff`` (probe H): the slab under vacuum on
   the right 0.50160852, the pencil eigenvalue to :math:`1.4 \times 10^{-10}`
   (Jacobi) and :math:`3.5 \times 10^{-10}` (Gauss–Seidel); the cylinder
   under vacuum 0.04154242, equal to it; the cylinder under white
   unchanged, 0.73927625.

   **Caught by:** no ``catches`` marker. The defect is documented by the
   strict xfail rows of
   ``tests/gates/cp/test_cp_first_collision.py::test_the_vacuum_k_is_the_eigenvalue_of_the_cp_pencil``
   (slab, cylinder and sphere; the reason names #546). Under the defect
   those rows are green (expected failures), so they do not catch it in
   the catalogue's sense: a catcher reddens when the defect is re-dropped.
   The catcher lands with #546's fix, when the xfail mark is deleted and
   the rows become plain gates.

   **Lesson.** ⭐ **An eigenvalue functional is a balance: write every term
   of it, and check a premise that removes a term ("L structurally zero")
   against every boundary law the solver accepts, not the one its gates
   run.**

.. error-entry:: ERR-111
   :title: The hollow outer-face response compute_G_bc_outer counted the rays that meet the cavity first while its escape compute_P_esc_outer skips them, so the response was 5.20 times the escape at the inner observer where reciprocity requires 4, and the per-face closure missed the flat-flux identity by 6.4e-2 and 1.28e-1 on the sphere

   **Status:** ✅ **FIXED 2026-10-11** on branch
   ``refactor/kernel-p2-reference`` (#578, P2). Found by the
   test-architect's reciprocity rows, which had to exclude this pair;
   diagnosed by the numerics investigator
   (``scratch/characteristic_architecture/p2/hollow_investigation/memo.md``,
   probes A and B).

   **Module:** ``orpheus/derivations/continuous/peierls_nystrom/geometry.py``
   (:func:`~orpheus.derivations.continuous.peierls_nystrom.geometry.compute_G_bc_outer`;
   the sphere's integrand and the cylinder's surface-centred branch).
   Theory: :ref:`peierls-ray-layer`.

   **Failure mode:** #6 Convention drift. Two definitions of "the rays of
   the outer face" existed for one face. The volume kernel stops each ray
   at its first wall, so a neutron crosses the cavity only through the
   closure (annulus, inner face, cavity, inner face), and every per-face
   primitive must count a ray for the face it meets first. The escape did
   (``_escapes_outward``); the response counted every ray that reaches
   the outer surface, through the cavity or not (the sphere masked with
   ``rays.ahead.sum(-1) > 0``; the cylinder's surface-centred form had no
   visibility rule). The cavity-crossing particles were counted twice.

   **What it did.** `[M]` 2026-10-11, the memo. Reciprocity, the response
   to a unit isotropic current equal to 4 times the escape over the same
   directions, holds to :math:`10^{-15}` in each definition separately on
   an independent 3-D reference; production's mixture gave
   :math:`G/P = 5.20` at the inner observer. On three regions
   (:math:`r_0 = 0.25`, radii :math:`(0.6, 1.3, 2.0)`) the response matched
   the through-the-cavity reference to :math:`4 \times 10^{-7}` and the
   escape the first-wall reference to :math:`10^{-16}`. The closure
   identity (a pure absorber with a uniform source, a white outer face and
   a void cavity, exact solution :math:`\varphi \equiv Q/\Sigma_t`, where
   the per-face closure is exact) missed by :math:`6.4 \times 10^{-2}`
   (:math:`r_0 = 0.25`) and :math:`1.28 \times 10^{-1}` (:math:`r_0 = 1.0`)
   on the sphere.

   **How it hid.** (a) On a solid body there is no cavity and the two
   definitions coincide. (b) The hollow closure's gates are withdrawn
   under #506 or compare rank-2 with rank-1 Mark at a ceiling, which a
   wrong response can meet; the page explained the residual as the scalar
   closure's limit on curved surfaces. (c) The rank-N branch already
   skipped the rays (mode :math:`n \ge 1`), so the two branches disagreed
   at mode 0 only.

   **Fix.** ``compute_G_bc_outer`` is :math:`4\,P_{\rm esc,outer}` on a
   hollow curvilinear body: one integrand per face, its first-wall rule
   the escape's.

   **Caught by:** the rows the test-architect adds in
   ``tests/gates/derivations/test_peierls_ray.py`` (reciprocity of the
   outer pair on a hollow body, the 3-D reference and the closure
   identity); the exact names are reconciled at commit.

   **Lesson.** ⭐ **A response and its escape are one integral read twice:
   spell the response as the escape times its constant, so the two cannot
   disagree about which rays a face owns.**

.. error-entry:: ERR-112
   :title: The hollow cylinder's compute_G_bc_inner integrated the surface-centred Ki_1/d form over φ ∈ [0, π], which counts the cavity's far side (49 % to 50 % of the value) and uses a kernel that is off on its own (0.59 to 1.34 of the reference on a solid cylinder), so the cylinder's per-face closure missed the flat-flux identity by 1.08 and 1.48

   **Status:** ✅ **FIXED 2026-10-11** on branch
   ``refactor/kernel-p2-reference`` (#578, P2), with ERR-111. Diagnosed by
   the numerics investigator (the same memo, probes C and D). qa's ERR-109
   row had encoded the old form as its expected value for this function;
   that oracle moves with the fix.

   **Module:** ``orpheus/derivations/continuous/peierls_nystrom/geometry.py``
   (:func:`~orpheus.derivations.continuous.peierls_nystrom.geometry.compute_G_bc_inner`,
   the cylinder branch, and through it ``compute_G_bc_inner_mode`` at mode
   0). Theory: :ref:`peierls-ray-layer`.

   **Failure mode:** #6 Convention drift. The response integrated over
   every point of the inner circle, :math:`\phi \in [0, \pi]`, with weight
   1. A point on the cavity's far side is reached only through the cavity,
   which is the closure's to carry; in the 3-D reference the far side's
   contribution equals the near side's (the void cavity makes the two
   crossing points of each line equivalent), so the form doubled the count
   of every direction pointing at the cavity. On top of that the
   :math:`\mathrm{Ki}_1(\tau)/d` kernel lacks the Lambertian projection the
   observer-centred :math:`\mathrm{Ki}_2` form carries (the #112 defect).

   **What it did.** `[M]` 2026-10-11, the memo (:math:`r_0 = 0.3`,
   :math:`R = 2`, :math:`\Sigma_t = 0.8`): the far side held 0.504, 0.490 and
   0.499 of the integral at :math:`r = 0.4, 0.9, 1.95`; the near side alone
   was still 1.15, 0.99 and 0.89 times the reference. On a solid cylinder
   the legacy kernel gives 0.586, 0.624 and 1.340 times the reference. The
   cylinder's closure identity missed by 1.08 (:math:`r_0 = 0.3`) and 1.48
   (:math:`r_0 = 1.0`); with the fix, :math:`2.0 \times 10^{-5}` and
   :math:`5.5 \times 10^{-6}`.

   **How it hid.** (a) The surface-centred form is the corpus's documented
   rank-1 Mark form, kept for regression, so it read as an accepted
   approximation, not a defect. (b) The closure's residual on the cylinder
   (13 % at :math:`r_0 = 0.3 R`) was attributed to the scalar closure's
   omitted angular moments and recorded as a structural limit. (c) Every
   live gate of the function compared it with itself or with a sibling of
   the same form.

   **Fix.** ``compute_G_bc_inner`` is :math:`4\,P_{\rm esc,inner}` on a
   hollow curvilinear body: the observer-centred integrand over the rays
   whose first wall is the cavity, the near side of the convex inner
   surface.

   **Caught by:** the rows the test-architect adds in
   ``tests/gates/derivations/test_peierls_ray.py`` (reciprocity, the 3-D
   reference and the closure identity); the exact names are reconciled at
   commit.

   **Lesson.** ⭐ **A surface integral over a face of a convex cavity owns
   only the near side: the far side is reached through the cavity, and a
   closure that also carries the cavity counts it twice.**

.. error-entry:: ERR-113
   :title: compute_hollow_cyl_transmission returned W_oo = −inf for every Σ_t > 0, because the argument 2Σ_t R cos α of Ki_3 rounds to about −3e-26 at the quadrature nodes next to α = π/2 and ki_n_mp of a negative argument is infinite; its only gate ran at Σ_t = 0, where the argument is −0.0

   **Status:** ✅ **FIXED 2026-10-11** on branch
   ``refactor/kernel-p2-reference`` (#578, P2). Found by the numerics
   investigator while building the cylinder's closure identity (the same
   memo, probe D: production's :math:`W` gave NaN). The function body is
   unchanged by the branch before the fix: the defect predates P2.

   **Module:** ``orpheus/derivations/continuous/peierls_nystrom/geometry.py``
   (:func:`~orpheus.derivations.continuous.peierls_nystrom.geometry.compute_hollow_cyl_transmission`,
   its :math:`W_{\rm oo}` integrand under ``mpmath.quad``).

   **Failure mode:** #1 Sign flip, of the rounding kind. At
   :math:`\alpha \to \pi/2` the exact argument tends to :math:`0^+`; the
   tanh-sinh nodes next to ``mpmath.pi/2`` give :math:`\cos\alpha` a
   negative rounding, and :math:`\mathrm{Ki}_3` of a negative argument is
   :math:`+\infty` in ``ki_n_mp`` (where ``ki_n_float`` refuses it).

   **What it did.** `[M]` 2026-10-11, the memo: :math:`W_{\rm oo} = -\infty`
   on 6 of 6 fixtures (:math:`\Sigma_t \in \{0.5, 0.8, 1, 2\}`), so every
   hollow-cylinder rank-2 closure with absorption read NaN.

   **How it hid.** Its only gate,
   ``test_hollow_cyl_transmission_zero_absorption_conservation``, runs at
   :math:`\Sigma_t = 0`, where the argument is :math:`-0.0` and
   :math:`\mathrm{Ki}_3(-0.0)` is finite: the defect lies in that gate's
   stabiliser (Mode 12). The hollow-cylinder closure's consumers are
   withdrawn under #506.

   **Fix.** :math:`\cos\alpha` is clipped at 0 inside the integrand.

   **Caught by:** the :math:`W_{\rm oo}` row the test-architect adds (a
   transmission with :math:`\Sigma_t > 0` against an independent value);
   the exact name is reconciled at commit.

   **Lesson.** ⭐ **A conservation gate at zero absorption cannot see an
   attenuation kernel: run a transmission gate where the kernel's argument
   is nonzero, and clip an argument whose exact value is non-negative
   before a function that is singular for negative ones.**

.. error-entry:: ERR-114
   :title: The rank-1 Peierls compute_G_bc on the cylinder used the surface-centred Ki_1/d form, which reads 0.59 to 1.34 of an independent 3-D reference on a solid cylinder and, once ERR-111 and ERR-112 were fixed, disagreed with compute_G_bc_outer on the same body by a factor of 0.78 to 1.72; the corrected form built under #112 had never been wired in

   **Status:** ✅ **FIXED 2026-10-11** on branch
   ``refactor/kernel-p2-reference`` (#578, P2). The rank-:math:`N` half of
   #112 stays open: the cylinder branch of ``compute_G_bc_mode`` at
   :math:`n \ge 1` still reads the surface-centred form. Found by the
   disagreement with ``compute_G_bc_outer`` after ERR-111 and ERR-112; the
   reference is the hollow memo's ``ref3d.py``
   (``scratch/characteristic_architecture/p2/hollow_investigation/``).

   **Module:** ``orpheus/derivations/continuous/peierls_nystrom/geometry.py``
   (:func:`~orpheus.derivations.continuous.peierls_nystrom.geometry.compute_G_bc`,
   the cylinder branch). Theory: :ref:`peierls-ray-layer`.

   **Failure mode:** #6 Convention drift. One quantity, the uncollided
   flux at :math:`r` from a unit isotropic current on the outer surface,
   had two definitions in the module: the corrected observer-centred
   :math:`(4/\pi)\int\mathrm{Ki}_2(\tau)\,\mathrm d\psi`
   (:func:`~orpheus.derivations.continuous.peierls_nystrom.geometry.compute_G_bc_cylinder_3d`,
   equal to :math:`4P_{\rm esc}` by reciprocity) and the legacy
   surface-centred :math:`\mathrm{Ki}_1(\tau)/d`, which lacks the
   Lambertian projection :math:`(R - r\cos\phi)/d`. The rank-1 path kept
   the second.

   **What it did.** `[M]` 2026-10-11, the hollow memo: on a solid cylinder
   the legacy :math:`G` is 0.586, 0.624 and 1.340 times the 3-D reference
   at three observers, where ``compute_G_bc_cylinder_3d`` equals
   :math:`4P` to :math:`10^{-10}`. After ERR-111 and ERR-112 the solid
   body's ``compute_G_bc`` and ``compute_G_bc_outer`` differed by a factor
   of 0.78 to 1.72 (the main agent). The sphere's ``compute_G_bc`` was
   already :math:`4P` (unchanged by the fix to :math:`2.8 \times 10^{-17}`).

   **How it hid.** (a) #112 recorded in April 2026 that the cylinder's
   response missed the :math:`G = 4P` identity (row sum 0.89 against
   0.9996), and ``compute_G_bc_cylinder_3d`` was built as its fix and wired
   into the ``white_hebert`` path only; the rank-1 Mark path was kept
   "for backward compatibility", so the defect was documented as a legacy
   form, not as a wrong answer. (b) The rank-1 Mark tests pinned the
   legacy values (regression, not reference). (c) Until ERR-111 and
   ERR-112 the per-face responses shared the same wrong form, so no two
   responses on one body disagreed.

   **Fix.** ``compute_G_bc`` is :math:`4\,P_{\rm esc}` on the cylinder and
   the sphere, one integrand; on the cylinder it now equals
   ``compute_G_bc_cylinder_3d`` bit for bit.

   **Caught by:** the rows the test-architect adds in
   ``tests/gates/derivations/test_peierls_ray.py`` (reciprocity of the
   rank-1 pair on the cylinder and the 3-D reference); the exact names are
   reconciled at commit.

   **Lesson.** ⭐ **A correction built beside a wrong form is not a fix
   until every path reads it: retire the old form at the moment the new
   one is verified, or the corpus records the wrong answer as "legacy".**

.. error-entry:: ERR-115
   :title: A regenerated traced-memo entry held the OLD answer and validated: the generating process ran the bytecode CPython validates by a whole-second mtime and a size, while the manifest re-read the source after the run and pinned the NEW bytes (4.5 served where 6.0 is right)

   **Status:** ✅ **FIXED 2026-10-15** in ``e666e58d`` on branch
   ``perf/traced-memo-miss-cost`` (#602, round two). Found by the
   test-architect while specifying #602's second round (the probe
   ``scratch/characteristic_architecture/p3/m602/ta/p8_pyc_through_memo.py``).
   The defect predates #602: the memo's first commit, ``99897d10``
   (2026-10-04), already pinned a first-party source by
   ``_source_text(Path(real).read_bytes())`` after the run (`[M]`
   ``git show 99897d10:orpheus/numerics/traced_memo.py``, line 495).
   Full account: :ref:`verification-reference-cache-pinned-source-loader`.

   **Failure mode:** **#6 (convention drift)**, definition site against
   usage site. Two components each held a definition of "the source of
   the code that ran", and they disagreed. The import system defined it
   as whatever bytecode passed CPython's validation of a timestamp
   ``.pyc``; the manifest defined it as the file's bytes when the manifest
   was written, after the run. Nothing reconciled the two, so an entry
   could pair an answer computed from one text with a pin of another.

   **Root cause.** CPython accepts a timestamp ``.pyc`` (the default
   form, PEP 552) when two fields of its header match the source file:
   the source's modification time truncated to whole seconds, and its
   size (each taken modulo :math:`2^{32}`). A same-size edit whose
   modification time falls in the same whole second as the write the
   ``.pyc`` recorded therefore passes the check, and the interpreter runs
   the bytecode of the text before the edit. In the traced memo, the
   parent's own import writes that ``.pyc``; the generating process,
   started for the miss the edit causes, imports the module, finds the
   ``.pyc`` valid and runs the old code. The manifest then re-read the
   file, parsed the new text and pinned its def and skeleton digests. The
   entry so held the old answer under the new pins: it validated against
   the edited file, and every later lookup was a ``Hit``.

   The same re-read had a second exposure that needs no ``.pyc`` at all:
   an edit landing while a generation runs (after the module was imported
   and before the manifest was written). The generation ran the text it
   had compiled, and the manifest pinned the text on disk at the end
   (row P2 of the round-two specification; `[R]` before the fix, since no
   probe ran it on the unfixed tree, and reddened by the battery arms
   below). A cold pass generates for minutes, so an edit to a source file
   during one is an ordinary event `[R]`.

   **Measured** (`[M]` 2026-10-15):

   * through the memo (``ta/p8_pyc_through_memo.py``, log beside it): a
     generator returns ``x * SCALE`` with ``SCALE = 3.0``; the edit
     ``SCALE = 3.0`` to ``SCALE = 4.0`` keeps the file's size, and
     ``os.utime`` puts its modification time back to the original
     nanosecond, the state a scripted edit within one second produces. The
     lookup after the edit is ``Stale``; the regeneration returns **4.5**
     for ``generate(1.5)``, where **6.0** is right; the next lookup is a
     ``Hit``, so the wrong answer is served from then on;
   * without the memo (``ta/p1_pyc_and_pass.py``, re-run by the
     archivist): a module ``VALUE = 111`` imported by a fresh interpreter,
     edited to ``VALUE = 222`` with its size and modification time kept,
     and imported again by another fresh interpreter, prints **111**.

   **Hiding mechanism.** Three layers.

   (a) **A miss took longer than the window.** The gate that should have
   seen it, M3.2's row ``constant-read``
   (``tests/gates/memo/test_traced_memo_process.py``), edits
   ``SCALE = 3.0`` to ``SCALE = 4.0`` after one generation and asserts the
   regeneration returns the new answer. Its edit lands one whole
   generation after the module's previous write, and before #602 a cheap
   miss took 2.65 to 2.88 s, so the edit always fell in a later second and
   the ``.pyc`` was rejected. The row was green for that reason only.
   #602's first round brought a miss to 1.14 to 1.32 s; in the round-two
   battery with the loader removed (arm P-a) the row is red. It was green
   in ``8e02236f``'s own gate run (142 passed), so on today's tree its
   reading depends on how long a miss takes, and it is not a catcher.
   Each further cut to the price of a miss would have shrunk the margin
   again.

   (b) **The forced state is rare by hand and common by script.** A
   human edit rarely keeps a file's size and lands within a second of the
   previous write; an agent or a test applying edits does both routinely.

   (c) **The re-read looked like the conservative choice.** Pinning the
   file as it stands after the run reads as "pin what is there now", and
   for a data file it is right: a data file's bytes are what the run read
   (``DataPin``). For source code it is wrong, because the code that ran
   was compiled earlier, from bytes the manifest never saw. (That reading
   of a data file was itself wrong whenever the file changed during the
   run: ERR-116, fixed 2026-10-16 by a digest at the first open.)

   **Module:** ``orpheus/memo/_traced_memo_boot.py`` (the pinned-source
   loader ``_PinnedSourceLoader``, the finder ``_PinnedSourceFinder`` at
   ``sys.meta_path[0]``, ``_install_pinned_sources``, the field
   ``Recording.sources``), ``orpheus/memo/traced_memo.py``
   (``_compiled_bytes``, which ``_manifest`` now reads in place of the
   file).

   **Fix.** Before any ``orpheus`` code is imported, the boot script of a
   generating process installs a finder at ``sys.meta_path[0]`` that
   delegates to every other finder and gives each first-party source module
   (outside the standard library and the site-packages directories) a
   loader that compiles from the bytes it read and records those bytes on
   the recording. The manifest pins exactly those bytes; a code object of a
   source file the loader did not compile is refused as
   ``Unpinnable``. The bytecode cache sits apart from ``__pycache__`` and
   is keyed on the source bytes, never on a timestamp.

   **Caught by:**
   ``tests/gates/memo/test_traced_memo_compiled_bytes.py::test_p1_a_same_size_edit_in_the_same_second_regenerates_the_new_answer``
   (the probe as a gate: the edit with the size and the modification time
   kept; the regeneration must return 6.0 and then validate) and
   ``::test_p2_an_edit_landing_during_a_generation_leaves_the_entry_stale``
   (a generator that waits on a barrier file after its import; the test
   edits the module and releases it; the entry must be ``Stale``). Both
   carry ``@pytest.mark.catches("ERR-115")``. `[M]` 2026-10-15, the
   round-two battery
   (``scratch/characteristic_architecture/p3/m602/ta/battery0/``, every
   arm a textual edit on a copy of the tree, 125 rows of the six
   traced-memo gate files under ``-O``): arm P-a, the loader not
   installed, which is the unfixed defect, reddens both P1 and P2; arm
   P-b, the bytes re-read after the run with the loader installed,
   reddens P2 (and P7) and not P1. P-a also reddens P5, P6, P7 and the
   five P9 rows, but those assert the fix's own machinery (the bytecode
   cache's place, key and corruption handling, the exec refusal), which
   is absent rather than wrong under the arm, so they carry no marker.

   **Lesson.** ⭐ **Pin the bytes that were compiled, never the file as it
   stands after the run: a pin of source code is a claim about what ran,
   and only the process that compiled the code can make it.**

.. error-entry:: ERR-116
   :title: A traced-memo entry pinned its file-system inputs (a data file's bytes, a probed path's presence, a listed directory's names) by a state other than the one the run read: observed AFTER the run, or, for a file opened both to read and to write, never, so an input changed while the generation ran was pinned at its new state beside an answer computed from the old one; the entry validated and served the stale answer (1.0 served after the file became 2.0)

   **Status:** ✅ **FIXED 2026-10-16** on branch
   ``perf/traced-memo-fork-template`` (#602, cut E; the commit is the one
   that lands this entry). Found by qa's review of cut E. Catalogued as
   pre-existing: it predates cut E and was on the fresh route too. The
   memo's first commit, ``99897d10`` (2026-10-04), already pinned an opened
   file by ``_digest(Path(real).read_bytes())`` when the manifest was
   written (`[M]` ``git show 99897d10:orpheus/numerics/traced_memo.py``,
   line 475), and the tree before cut E did the same through
   ``_file_digest(opened)`` in ``_manifest``, and observed a probed path's
   presence (``_presence(probed)``) and a listed directory's names
   (``_listing_digest(listed)``) there too (`[M]` ``git show
   HEAD:orpheus/numerics/traced_memo.py`` on ``f0d47585``). Full account:
   :ref:`verification-reference-cache-manifest`, "Every input at its first
   touch".

   **Failure mode:** **#6 (convention drift)**, definition site against
   usage site, the same shape as ERR-115. The generator's use of a data
   file defined "the bytes the run depended on" as the bytes it read when
   it opened the file; the manifest defined them as the bytes on disk when
   the manifest was written, after the run. Between the two moments lies
   the whole generation, so this is a time-of-check against time-of-use
   window: the check (the pin) and the use (the read) were taken at
   different times.

   **Root cause.** A generating process records every path opened for
   reading, every path probed and every directory listed. Before the fix
   it recorded the paths only, and ``_manifest`` observed them afterwards:
   the file's digest, the path's presence, the directory's names. The
   data file is the measured case; a flag file created or a file added to
   a listed directory during the run is the same window (qa's third
   review, finding F2).

   A second hole of the same family, found by the elegance review of cut
   E and also pre-existing (the classification by mode string is in
   ``99897d10`` and in ``f0d47585``): an ``open`` was classified as a read
   or as a write by its mode string, never as both, so an ``"r+"`` open,
   which reads and writes, was recorded as a write only and what it read
   was never pinned (an ``os.open``, which has no mode string, was taken
   for a read before cut E, and an ``os.open`` with ``O_RDWR`` for a write
   only in E's review rounds before the fix) (`[M]` 2026-10-16,
   ``scratch/characteristic_architecture/p3/m602/elegance4/probe_rplus.py``:
   0 data pins). Its mechanism is the one above: an input pinned by a
   state other than the one the run read (here, by none). A file rewritten after the generator read
   it and before the manifest was written was therefore pinned at its new
   bytes, while the answer had been computed from the old ones. A later
   lookup compared the pin with the file on disk, found them equal, and
   served the old answer as a ``Hit``, from then on.

   **Measured** (`[M]` 2026-10-16, qa's review of cut E): a generator reads
   ``1.0`` from a data file and waits on a barrier file; the file is then
   rewritten to ``2.0`` and the barrier released. The entry validated and
   ``1.0`` was served, where a generation run against the file as it now
   stands returns ``2.0``.

   **Hiding mechanism.** Three layers.

   (a) **No gate changed a file during a generation.** Gate M3.17 edits a
   data file BETWEEN two generations, where a pin taken after the run and
   a pin taken at the read agree, so it was green under both definitions.
   ERR-115's gate P2 does land an edit during a generation, but on a
   source module, which the pinned-source loader pins by its compiled
   bytes, not on a data file.

   (b) **The after-run read was argued to be right for data.** ERR-115's
   own account (its hiding mechanism (c), written 2026-10-15) said that
   pinning the file as it stands after the run "for a data file is right:
   a data file's bytes are what the run read". That holds only when
   nothing writes the file while the run uses it.

   (c) **No client reads a data file.** In P3, 0 of the 3 clients read a
   nuclear-data file (`[M]` the AST census of 2026-10-04 in
   :ref:`verification-reference-cache-manifest`), so no served entry was
   exposed; the defect waited for P4's generators.

   **Module:** ``orpheus/memo/_traced_memo_boot.py`` (``Observation``
   and its kinds ``CONTENT``, ``PRESENCE``, ``LISTING``, ``_observe``,
   ``_access``, ``file_digest``, ``presence``, ``listing_digest``,
   ``_note_written``,
   the fields ``Recording.opened``, ``probed``, ``listed`` and
   ``written``), ``orpheus/memo/traced_memo.py`` (``_manifest`` and
   ``_unchanged_by_the_run``).

   **Fix.** Every input is observed at the run's first touch, by one
   function (``_observe``), and the manifest pins those observations. An
   input changed during the run leaves the entry born ``Stale``: the call
   raises "does not validate" and the next call regenerates from the new
   state. An ``open`` is decoded from its ``O_*`` flags (``_access``): it
   reads when its access mode is not ``O_WRONLY`` and neither ``O_TRUNC``
   nor ``O_EXCL`` is set, and writes when its access mode is not
   ``O_RDONLY`` or ``O_CREAT``, ``O_TRUNC`` or ``O_APPEND`` is set; one
   that does both is observed first and noted as written second. A path
   the run touches only after it has written it (by such an open, or by
   ``os.remove``, ``os.rename`` or ``os.truncate``) is the run's own
   output and is not observed (qa's second review, finding
   N1: a scratch file written, read back and deleted was born stale on
   every miss). A path the run observed and THEN changed (for a listing,
   also a path written directly inside the listed directory) is refused
   as ``Unpinnable``, "the run observed it and then changed it": the state it saw no longer exists, so no state pins the
   answer. An intermediate rule, pinning such a path by what the run left
   at its end, served a counter's old value ``n`` as a ``Hit`` where a
   cold run returned ``n + 1`` (qa's third review, finding F1, `[M]`
   2026-10-16) and was retired. The refusal also turns away a cache file
   read absent and then created (finding N2), deliberately; no generator
   in the tree does that. ``file_digest`` reads a regular file only; a
   device such as ``/dev/urandom`` digests as ``"absent"`` and is never
   read to its end (finding N3: the miss hung). A file rewritten and
   restored within one run is not seen (a declared limit of the
   chapter).

   **Caught by:**
   ``tests/gates/memo/test_traced_memo_template.py::test_qa2_a_data_file_rewritten_during_the_run_leaves_the_entry_stale``,
   both rows (``[fresh]`` and ``[forked]``): the generator reads the file,
   touches a ready file and waits; the test rewrites the data file and
   releases it; the call must raise "does not validate" and the lookup
   must read ``Stale``. Both rows carry ``@pytest.mark.catches("ERR-116")``.
   `[M]` 2026-10-16, battery F
   (``scratch/characteristic_architecture/p3/m602/ta/batteryF/``, every arm
   a textual edit on a copy of the tree, 196 traced-memo gate rows under
   ``-O``, on the tree of the first fix): arm R-2, the manifest pinning
   ``_file_digest(opened)`` after the run in place of the first-open
   digest, which is the unfixed defect for data files, reddens exactly
   those 2 rows and no other; the arm with no mutation reddens none. The
   arm predates the first-touch rule for presence and listings, and no
   row named here is yet shown to redden on those two halves.

   **Lesson.** ⭐ **Pin an input at the moment it is read (opened,
   probed or listed): a pin taken
   later is a claim about a file, not about the run, and every second
   between the read and the pin is a window in which the two differ.**

.. error-entry:: ERR-117
   :title: One adjointability predicate answered two questions, "a Euclidean transpose is coded" and "the Hilbert adjoint is posed", so is_adjointable lied in both directions: True on the 2-D sweeps and the 2-D coupled substitution whose reverse scan raises and on the Riesz legs whose .H raised TypeError, False on the inverses, the Green, the masked boundary half and the bulk analysis whose transposes exist

   **Status:** ✅ **FIXED 2026-10-18** on branch
   ``fix/adjointability-honest`` (ruling 27 of
   ``.claude/plans/numerics_untangling.md``; the commit is the one that
   lands this entry). Found by an adjointability census while the numerics
   untangling was checking whether the adjoint is always posed. The defect
   predates the census: every lying flag below reads the same on
   ``37dc85e0``. Full account: :ref:`operator-adjoint-two-questions`.

   **Failure mode:** **#6 (convention drift)**, definition site against
   usage site. ``LinearOperator.is_adjointable`` was documented as "this
   operator exposes a Hilbert adjoint (``.H`` / transpose)", one predicate
   for two facts. Its implementers each defined it by one of the two, and
   by a third proxy where neither was at hand: the sweep by its forward's
   matvec-transpose factors, the coupled substitution by
   ``callable(solve_transpose)``, the inverse family and the Green by the
   base default ``False``, the Riesz legs and the rank-one dyad by "the
   transpose is coded". The adjoint door, ``AdjointOperator``, read a
   fourth definition, the ends' posedness, and refused unbound ends on its
   own. Nothing reconciled them.

   **Root cause.** The adjoint :math:`A^{*} = \sharp_V A^{\mathsf T}
   \flat_W` is a composition of three arrows. The middle one, the dual
   arrow, exists iff ``apply_transpose`` is coded; the two outer ones,
   the Riesz legs, exist iff both ends are declared spaces (at the time,
   spaces that were not a ``DualSpace``, which then carried the primal's
   metric), or the operator is metric-free. A boolean that must
   answer both is wrong wherever they differ, and the inverse family adds
   a third fact, the transposed solve :math:`(A^{\mathsf T})^{-1}`, which
   neither answers: a 2-D :math:`(L+C)` transposed its action and had no
   reverse scan (until #616, 2026-10-31, which added the multi-dimensional
   transposed sweep and left the predicates as they are).

   **Measured** (`[M]` 2026-10-18, the 47-row registry of
   ``tests/gates/numerics/test_adjointability_is_honest.py``, whose census
   half is today ``tests/gates/test_adjointability_is_honest.py``, every row
   built and both doors probed, on the tree at ``37dc85e0``):

   * ``True`` while a door failed: the 2-D DD and LD sweeps and the 2-D
     coupled substitution (both doors raised ``NotImplementedError`` at
     ``apply``, from the multi-D reverse scan, which did not exist until
     #616); the two Riesz legs
     (``.H`` raises ``TypeError`` from the leg constructor on the
     ``DualSpace`` end);
   * ``False`` while the transpose was realisable: 5 of the 5
     non-diffusion rows carrying a witness route (the masked boundary
     half, the bulk analysis, the inverse of the collision leaf, the
     inverse of :math:`(L+C)C`, the Green), and two rows built over them
     (a product holding the Green, the inverse of an unbound diagonal).

   The six diffusion rows that also lie are a different defect, the flat
   carrier of composite-ended diffusion operators (#614), and stay strict
   ``xfail``.

   **The first repair repeated the defect.** It kept one flag and made it
   mean "``.H`` works", turning ``RankOneOperator.is_adjointable`` to
   ``False`` because the dyad's ends are unbound. Every fission operator is
   built over that dyad (``outer(χ, νΣ_f) & I`` through
   ``TensorProductOperator``, which refuses a ``False`` factor), so
   ``F.H.apply`` raised in all 7 fission builders the review censused and
   2 of the 13 tests of ``tests/gates/sn/solve/test_sn_adjoint_entries.py``
   failed (``solve_sn_adjoint`` among them), while ``FissionOperator``'s
   own hard-coded ``True`` became a new lie one level up (`[M]` qa,
   2026-10-18). It never reached ``main``.

   **Hiding mechanism.** No test compared any flag with the behaviour of
   the door it advertises. The flag-reading gates asserted flag values
   (the keystone ``test_inverse_adjoint_contract_keystone_v2`` pinned the
   inverse and the Green at ``False``, the old wrong value), and the
   adjoint gates exercise ``.H`` on 1-D fixtures, where the sweep's flag
   is right (`[R]`, not censused). A ``False`` flag fails safe-looking: ``.H`` refuses with
   ``MissingAdjoint``, which reads as an honest limitation.

   **Module:** ``orpheus/numerics/operator.py`` (``posed``,
   ``is_transpose_invertible``, ``transpose_invertible``,
   ``SupportsTransposeSolve``, ``InverseWrapMixin``'s transpose law,
   ``_DualOperator``'s swap law, ``AdjointOperator.__init__``),
   ``orpheus/numerics/green_operator.py`` (``dual``, ``apply_transpose``,
   the cold start and the exact budget), ``orpheus/numerics/coupled_system.py``,
   ``orpheus/sn/operators/{sweep_operator,streaming,radial_characteristic,boundary,windowing}.py``,
   ``orpheus/sn/loss_representation/__init__.py`` (``has_transpose_sweep``),
   ``orpheus/transport/operators/multiplication_operator.py``.

   **Fix.** Two predicates for two questions: ``is_adjointable`` answers
   "a Euclidean transpose is coded" and gates ``.dual()``;
   ``is_adjoint_posed`` (read by ``posed``) answered "the adjoint is
   posed" and was the adjoint door's one reading, at the base "both ends
   give Riesz legs", on the dual arrow "the inner is posed"; ``.H``
   exists iff both hold. (Since 2026-10-21, package S6a, that flag is
   retired: a dual space carries :math:`G^{+}`, so a dual arrow's own
   ends give Riesz legs, and ``posed`` reads only the ends and the
   metric-free flag.) A first version read posing off the ends only
   and called every dual arrow unposed while its ``.H`` opened (`[M]`
   qa, 2026-10-18: 52 of 308 census rows). A third forward capability,
   ``is_transpose_invertible`` / ``solve_transpose``, carries the inverse
   family's law :math:`(A^{-1})^{\mathsf T} = (A^{\mathsf T})^{-1}` once,
   on ``InverseWrapMixin``. The Green's dual is the Green of the dual
   sum, and its ``.H`` is the base's ``♯ ∘ dual ∘ ♭`` (the ``adjoint()``
   override was deleted: the gate's witness for the Green row had been
   that override's own body, agreeing to exactly ``0.0``). The rank-one dyad and the Riesz legs keep ``True``.

   **Caught by:** the two legs of the census over every method's operators,
   ``tests/gates/test_adjointability_is_honest.py`` (at the
   ``tests/gates/`` root), and leg 1 of
   ``tests/gates/numerics/test_adjointability_is_honest.py``, which runs
   the same door check on the numerics operators' own 11 rows (the Riesz
   legs, the rank-one dyad, the sparse assembled operator, the two unbound
   inverses and the four frame faces); all three tests carry
   ``catches("ERR-117")``. Leg 2 is the root's alone.
   ``test_each_transpose_door_opens_iff_predicted`` (``.dual()`` works iff
   ``is_adjointable``; ``.H`` works iff ``is_adjointable`` and ``posed``;
   a refusal is ``MissingAdjoint`` at construction) catches the first
   direction; ``test_a_realisable_transpose_is_advertised`` (a witness
   built from the algebra's laws, checked by reciprocity, then the flag
   must read ``True``) catches the second. `[M]` 2026-10-19, by the
   archivist, each arm an in-process patch, both legs called directly over
   their 49 and 5 non-``xfail`` rows (one file then): no mutation, 0 and 0 red; the sweep
   flag reading the forward's matvec factors (the old body), leg 1 red on
   ``sn_sweep_cart2d``, ``sn_sweep_ld_2d`` and ``sn_green_cart2d``; the
   inverse family's flag ``False`` (the old default), leg 2 red on 3 of 5
   (the two inverses and the Green) and leg 1 on 3; the rank-one flag
   ``False`` (the first repair), leg 1 red on the three fission rows; the
   base posing always ``True`` (ends ignored), leg 1 red on the two Riesz
   legs and the dual of one; the control after the arms, 0 and 0.

   **Lesson.** ⭐ **A capability flag answers one question, and each door
   it opens is gated against it by a test that walks through the door:
   a flag no test compares with behaviour drifts into as many meanings as
   it has implementers.**

.. error-entry:: ERR-118
   :title: The quadrature registry typed "positive weights" on the Lebedev family, and the selector returned an order with a negative weight when positive weights were required

   **Status:** ✅ **FIXED 2026-10-19 — numerics untangling, wave 4 review.**
   :class:`~orpheus.numerics.quadrature.registry.QuadratureSpec` no longer
   carries ``positive_weights`` or ``level_structured`` as fields: an
   accessor on the spec read them off the rule the spec built (every
   weight :math:`> 0`; a ``LevelStructure`` present); it retired with the
   selector on 2026-11-20.

   **Retired:** with its code: orpheus/numerics/quadrature/registry.py:select_quadrature, orpheus/numerics/quadrature/registry.py:QuadratureSpec.structural_flags

   The selector and its flags accessor were removed on 2026-11-20 (wave W0,
   unit ``dead``): the selector had no production caller, and the
   typed-flag defect it caught is unspellable without the selector and its
   flags accessor.

   **Failure mode:** **#6 (convention drift)** — a property of each built
   rule was stated once, for the whole family, at the definition site of
   the family.

   **The defect.** ``positive_weights=True`` was typed on the Lebedev spec.
   `[M]` 2026-10-19 (the wave-4 elegance review, at ``c27830f5``): 3 of
   the 32 Lebedev orders SciPy serves (13, 25, 27) have a non-positive
   weight, and ``select_quadrature("cartesian2d", 12,
   positive_weights=True)`` returned order 13 (74 nodes), whose weights
   include :math:`-0.372`. ``"cylinder"`` returned the same rule. Over
   every parameter set the four registered specs' degree inversions reach
   for degrees 1 to 21, the typed and the built flags disagree on exactly
   this one row; ``level_structured`` agrees everywhere.

   **How it hid.** Three things together.

   - The selector already held the built rule at stage 3, and read the
     spec's field instead.
   - No production path called ``select_quadrature``, so no solve met the
     rule (it retired with its code on 2026-11-20).
   - The registry gates checked the degree column against the built rule,
     not the flag columns. The flags were a table nothing compared with
     behaviour.

   **Catching tests.** None since 2026-11-20 (retired with its code). The
   catcher, a test of the registry module under ``tests/gates/numerics``
   (past tense), asked every degree from 0 to 21 on three geometries for a
   positive-weight rule through the selector and required every chosen
   rule's weights to be positive; `[M]` with the typed flag restored
   in-process, 3 of its 4 tests reddened. Its witness survives without a
   marker, rewired to the built rule:
   ``tests/gates/numerics/test_registry.py::test_lebedev_order_13_is_not_positive_weighted``
   pins the order-13 fact the population rested on.

   **Lesson.** ⭐ **A flag that a parameter decides is a property of the
   built object, never a field of the family: read it off the thing you
   already hold.**

.. error-entry:: ERR-119
   :title: The transport multiplier broadcast σ over the leading ordinate axis only, so on a linear-discontinuous bulk C refused to apply alone; it hid because L + C always fused into the sweep atom, which applies σ through its own walk

   **Status:** ✅ **FIXED 2026-10-20 — numerics untangling, S2 (``[LANDED 4e5ee36b]``).** The multiplier reads the axes its
   coefficient does not span by label off the bound spaces, and refuses a
   space built without labelled axes (ruling 56 of
   ``.claude/plans/numerics_untangling.md``).

   **Module:** ``transport``
   (``orpheus/transport/operators/multiplication_operator.py``, the
   ``MultiplicationOperator`` engine and its assembled diagonal).

   **Failure mode:** **#6 (convention drift).** The definition site of the
   angular bulk layout, ``(N, ng, *spatial, n_moments)`` on a
   linear-discontinuous (LD) mesh, puts an axis the cross section does not
   span AFTER the axes it spans. The usage site, the multiplier, encoded the
   older layout ``(N, ng, *spatial)``, in which every axis σ does not span is
   in front of the axes it spans. The arithmetic was not missing a factor
   (mode #3) and no index was off by one (mode #5): one statement about which
   axes σ is constant over held for the diamond-difference (DD) layout and was
   false for the LD layout, which is the shape of mode #6.

   **The defect.** ``MultiplicationOperator`` built its ``DiagonalOperator``
   engine with ``broadcast_axes=(0,)``: it expanded the per-cell, per-group
   σ over the ordinate axis and nowhere else. For a cell-constant σ the LD
   collision is moment-wise, :math:`(\sigma\psi)_k = \sigma\,\psi_k` for each
   spatial moment :math:`k`, so σ must also be constant over the trailing
   ``spatial_moment`` axis. On an LD bulk the engine refused at once:
   ``ValueError: DiagonalOperator(broadcast_axes=(0,)) expects a rank-4
   coefficient for a 5-D carrier; got rank-3 coefficient of shape (2, 4, 3)``
   (2-D LD, two groups). The assembled form, ``_bulk_assembly``, expanded σ
   with ``np.broadcast_to(values, bulk_shape)``, which PREPENDS axes, so on an
   LD bulk it would have placed σ on the wrong axes or refused the same way.

   **How it hid.** Nothing applied C by itself on an LD bulk. The sum
   ``L + C`` fused into ``StreamingCollisionOperator``, the sweep atom, whose
   walk applies σ through the loss representation and never calls the
   multiplier's engine. Production builds that fused atom, so the defect was
   latent in production; the multiplier's own gates ran on DD fixtures, whose
   bulk has no moment axis, where "broadcast over the leading axis" and
   "broadcast over every axis σ does not span" are the same tuple. It surfaced
   when S2 (ruling 52 of ``.claude/plans/numerics_untangling.md``) stopped
   ``+`` from fusing, so a plain ``L + C`` applied C on its own.

   **Fix.** ``_broadcast_axes(bulk, coefficient)`` reads, BY LABEL, the bulk
   axes absent from the coefficient's space (the ordinate axis and the
   ``spatial_moment`` axis), counting every array dimension of a
   multi-dimensional axis (a 2-D spatial mesh is one axis of two dimensions).
   The engine and the assembled diagonal both read that one tuple, so the two
   faces of the multiplier cannot disagree on the broadcast. A space without
   labelled axes is refused with a ``TypeError`` rather than guessed
   positionally.

   **Since U1b** (``112106eb``, 2026-10-30, merged @ ``1c1d8d1c``), the paragraph above is the fix's history:
   the private helper ``_broadcast_axes`` and the engine's ``broadcast_axes=``
   argument are retired. The by-label reading moved into numerics as
   :meth:`TensorSpace.positions_spanned_by
   <orpheus.numerics.space.TensorSpace.positions_spanned_by>`, which returns
   the array positions a sub-product's axes occupy (the complement of the old
   tuple) and also refuses a sub-space whose labels run in another order (a
   transposed coefficient). The multiplier mints its engine as
   ``DiagonalOperator(f.values, shape=bulk.shape,
   spans=bulk.positions_spanned_by(f.space))``, and the assembled diagonal
   reads the engine's one ``placed_coefficient``, so the two faces still share
   one placement (:ref:`spaces-membership`, "The two named extensions"). The
   catching rows below are unchanged and still carry the marker. The re-drop
   recipe recorded under them (``_broadcast_axes`` monkeypatched) was run
   against the retired helper and cannot be run as written. The successor
   site to mutate is ``TensorSpace.positions_spanned_by``, the one
   placement the engine and the assembled diagonal read; a re-drop recipe
   in that spelling has not been written or run since U1b.

   **Catching tests.** Five LD rows of the class
   ``TestTheCoefficientBroadcastsOverTheAxesItDoesNotSpan`` carry
   ``@pytest.mark.catches("ERR-119")``; since layer DAG Phase 4 (2026-11-01)
   the class is split by owner: the multiply and assembled-diagonal rows stay in
   ``tests/gates/transport/test_multiplication_operator.py`` (posed on material
   meshes and the raw constructors), and the sweep-atom rows, which compare with
   SN's streaming operator, are in
   ``tests/gates/sn/operators/test_multiplication_operator_on_the_problem.py``:

   - ``test_the_multiply_is_sigma_expanded_on_the_ordinate_and_moment_axes[ld_slab_2g]``
     and ``[ld_2d_2g]``: ``C.apply`` against σ expanded by hand, bit for bit;
   - ``test_the_plain_sum_applies_like_the_sweep_atom[ld_slab_2g]`` and
     ``[ld_2d_2g]``: the plain ``(L + C)ψ`` against the sweep atom's fused
     ``M(σ)ψ`` to ``8ε`` relative (the atom is the independent side: its σ
     enters through the walk, never through this multiplier);
   - ``test_the_assembled_diagonal_reads_the_same_broadcast[ld_slab_2g]``:
     the assembled bulk block against ``apply``, bit for bit.

   `[M]` 2026-10-20, ``python -O -m pytest`` on the class (11 rows), with
   ``_broadcast_axes`` monkeypatched in-process at ``pytest_configure``.
   Re-drop A, the original ``(0,)``: the four ``apply`` rows red with the
   ``DiagonalOperator`` rank message quoted above, and the assembled row reds
   with a numpy broadcast error. Re-drop B, every leading axis,
   ``tuple(range(len(bulk.shape) - coefficient.values.ndim))``: the same five
   rows red, with numpy broadcast errors. Under both, the five DD rows (the
   controls, no moment axis) stay green. The sixth red under both,
   ``test_a_space_without_labelled_axes_is_refused``, reds because the
   re-drop removes the refusal, a different claim (ruling 56), so it carries
   no marker.

   **Cross-reference.** **ERR-062** is the same defect class one layer down:
   the LD matvec's pure-z arm in the loss representation multiplied σ into a
   moment-valued probe without the trailing-axis reshape its sweep twin
   already had. There the fix single-sourced the reshape between two twins;
   here the multiplier now reads which axes σ spans from the spaces instead
   of assuming their positions.

   **Lesson.** A coefficient's broadcast is a statement about which axes it
   spans, so read it by label off the bound spaces: a positional tuple is
   right only for the layout it was written against, and a fused path that
   never calls the operator alone hides the error until the fusion is taken
   away.

.. error-entry:: ERR-120
   :title: A hollow cylinder's or sphere's declared inner boundary condition was dropped in silence, because the radial axis has one trace slot and a method assembled on the axes computed a reflective cavity whatever the inner face declared (SN until the P1 guard, diffusion again in the S3 draft)

   **Status:** ✅ **GUARDED, NOT FIXED: the capability is owed under #511.** SN refused the declaration from P1
   step 2 of the reference-architecture campaign (#405, ruling of 2026-09-29); the wave-2 carve (2026-10-24) re-homed
   that refusal into the realizer tables, and the diffusion table refuses it since the S3 integration (2026-10-23).
   The refusal is a declared scope boundary, ``SCOPE-BOUNDARY[guard]``, whose removing machinery is an inner-surface
   trace on the radial axis (issue #511, still unresolved).

   **Module:** ``transport`` and the two methods that read the axes' trace inventory: the single refusal constructor
   :func:`~orpheus.transport.boundary_conditions.hollow_inner_refusal`
   (``orpheus/transport/boundary_conditions/admission.py``), called by the SN table
   (``orpheus/sn/boundary/realizer.py``) and the diffusion table (``orpheus/diffusion/boundary_realizer.py``).

   **Failure mode:** **#6 (convention drift).** The declaration site says a boundary carries one condition per real
   boundary, and a hollow shell has two surfaces; the usage site, the radial axis
   (:class:`~orpheus.mesh.axis.RadialAxisMesh`), has one trace slot, the outer surface, and reads nothing else. No
   arithmetic is missing and no index is off by one: a statement about how many surfaces carry a law held for the solid
   body and was false for the hollow one.

   **The defect.** On a hollow body, a method assembled on the axes' trace inventory has nowhere to put an inner
   condition, so it computes the reflective cavity (a unit specular return, the void core's own answer) whatever the
   inner face declares. Two independent measurements:

   - **SN.** `[M]` 2026-09-25 (the test-architect's P1 probe ``scratch/reference_architecture/p1probe/hollow_inner_law.py``,
     recorded in ``.claude/plans/wave2_boundary_carve.md`` section 11.1): on a cylinder and a sphere with inner radius
     :math:`r_0 = 0.5`, an inner vacuum and an inner reflective law gave bit-identical SN fluxes; the slab control, the
     same change of its left law, moved the flux. The cause in the code of that date was the geometry adapter
     ``axes_from_legacy_mesh``, which mapped ``bc_right`` onto the radial axis's outer slot and read ``bc_left`` nowhere.
   - **Diffusion.** `[M]` 2026-10-23 (the S3 build's probe, plan section 11.4): ``solve_diffusion_1d`` on a hollow
     sphere and a hollow cylinder, material A in two groups, 8 cells on [0.5, 2.0], outer tag vacuum, returned a
     bit-identical eigenvalue for an inner ``vacuum()``, ``specular(1.0)`` and ``white(0.5)``, 3 of 3 conditions on each of
     2 of 2 coordinate systems. The stencil assembles its boundary closures from the trace inventory, which omits the inner
     face, so that face's flow slot stays zero (zero net current, :math:`J^- = J^+`). The section-4.2 draft of the carve
     had admitted diffusion at every site and so re-opened the defect the retired guard had closed.

   **How it hid.** Two ways, one per method.

   - In SN the only declared inner laws on record were reflective, the law the closure computes anyway: #511 counted
     5 test sites that built a hollow curvilinear mesh with an inner law, and all 5 passed ``BC("reflective")``. A
     wrong answer needed a declaration no test made.
   - Diffusion's draft column admitted every site; the geometry-adapter guard that had refused the case was retired by
     the carve, and nothing compared the column with the stencil's trace inventory until the S3 build probed it.

   **Fix (the guard, and what it admits).** One refusal, ``hollow_inner_refusal(reason)``, returns
   ``Refused(PLUMBING, reason, 511)``. Each table calls it at the hollow inner site with its own reason, so the admission
   stays per method while the refusal has one definition. SN admits the inner site only at a unit specular return, the
   perfect mirror ``WallCondition.specular(1.0)``, because that is what the closure computes (verified by
   ``test_a_reflective_inner_law_is_a_void_cavity``: the hollow reflective body against a solid body whose core absorbs
   :math:`\varepsilon`, the gap linear in :math:`\varepsilon` and its intercept at :math:`\varepsilon = 0` of order
   :math:`10^{-10}`). Diffusion's table admits the same single condition and refuses every other inner declaration. CP
   refuses every unit at a hollow inner face on its own guard (#513) and does not call the shared constructor, since the
   reason for refusing is the method's.

   **Catching tests.**

   - ``tests/gates/sn/architecture/test_sn_hollow_inner_law.py::test_sn_refuses_a_declared_inner_law_it_would_drop`` (6 rows: vacuum, white(0.5) and specular(0.5) on a cylinder
     and a sphere): ``SNProblem`` raises ``BoundaryRefused`` whose admission is ``RefusalAxis.PLUMBING`` with issue 511, on
     the face ``"xmin"``;
   - ``tests/gates/diffusion/test_diffusion_hollow_inner_law.py::test_diffusion_refuses_it_too`` (3 rows, a sphere): ``DiffusionMesh`` raises ``BoundaryRefused`` citing 511.

   Both carry ``@pytest.mark.catches("ERR-120")``. The positive controls beside them are
   ``test_diffusion_admits_the_unit_specular_cavity_at_the_inner_site`` (the one admitted condition constructs, so the
   refusal is the inner site's and the fixture is not broken) and ``test_a_reflective_inner_law_is_a_void_cavity``.
   `[M]` 2026-10-24, the shared refusal replaced in-process by ``Realized(True)`` in both realizer modules at
   ``pytest_configure`` (``python -O -m pytest`` on the module): 11 of 16 rows red, which are the 6 SN rows, the 3
   diffusion rows and the 2 rows of ``test_a_direct_mesh_is_refused_too``; the 5 other rows stay green. The two
   bit-identity measurements above (SN, diffusion) are the plan's records and the probes' outputs, relayed with their
   dates: they cannot be re-run on this tree, because the refusal that guards the declaration now stands in the way
   of the measurement (the in-process mutation above is what lifts it).

   **Lesson.** ⭐ **A column of an admission table is a claim about what the method's assembly reads, so it is written
   from the assembly's inventory and never by analogy with a sibling method's column.** A silent drop is the failure a
   refusal is for: the cheapest check is to vary the declared condition and require the answer to move, one bit-identity
   probe per (method, site class), and where the answer cannot move because the machinery is absent, refuse the
   declaration and cite the issue that owns the machinery.

.. error-entry:: ERR-121
   :title: A dense form could be positioned on a counting-measure axis, so a cross-section space carried two metrics on its energy block and its own pairing read 83 where the reaction rate, which counts groups, read 46

   **Status:** ✅ **FIXED 2026-10-30, space-membership unit U2a** (``[LANDED 138f7d02]``,
   merged @ ``1c1d8d1c``). Latent: no production space carried such a form.

   **Module:** ``numerics`` (``orpheus/numerics/space.py``, ``_require_positioned_over``, the door every axis-built
   space's explicit metric object passed; retired with the overlay at N04).

   **Failure mode:** **#6 (convention drift).** The definition site, the counting-measure theorem
   (:ref:`spaces-counting-measure-theorem`), says a nodal axis with ``weights=None`` carries the counting measure,
   :math:`w_i = 1`. The usage site, the overlay door, read ``weights is None`` as "this axis carries no measure" and
   admitted a dense form there. One statement about what ``None`` means held at one site and was false at the other.

   **The defect.** An axis-built space admits beside its axes a positioned overlay of dense forms, one entry per axis,
   for the one case no axis measure can spell: a dense Gram on a moment head. The door refused a form on an axis with
   explicit weights and admitted it on every axis without them, the counting energy axis included. The space then had
   two metric sources on the energy block, and its consumers read different ones. `[M]` 2026-10-30 (the explorer's probe
   ``scratch/layer_dag/ipf_fix/explorer_energy_overlay_probe.py``, re-run by the archivist on ``d362f02f``, the parent
   of U2a): 2 synthetic groups times 3 cells of volumes :math:`[1, 2, 3]`, the form
   :math:`G_E = [[2, 0.5], [0.5, 1]]` on the energy block, :math:`\sigma = \mathbf 1`,
   :math:`\varphi = [[1, 2, 3], [4, 5, 6]]`. The construction was admitted; the space's pairing read
   :math:`\sum_i V_i\,\sigma_{\cdot i}^{\mathsf T} G_E\,\varphi_{\cdot i} = 8.5 + 25 + 49.5 = 83`, and the reaction
   rate's group-counting contraction read :math:`\sum_i V_i \sum_g \varphi_{gi} = 5 + 14 + 27 = 46`.

   **How it hid.** Every production form is positioned on a frame-dressed head, whose axis is Modal, so no production
   space reached the case: `[M]` 2026-10-30, the test-architect's overlay census (31 test files, 1264 passed), 137 forms
   admitted, 108 on production frame-dressed heads, and 0 of the 22 on nodal axes in production. The 20 test fixtures
   with a form on a declared nodal axis paired consistently because each read the space's one pairing; the two readings
   diverge only when a second consumer counts the block by itself, and the reaction rate did so only on cross-section
   spaces, which never carried a form. The explorer found it while mapping the space verbs for the space-membership plan.

   **Fix.** A form is a Gram on expansion coefficients, so the door admits it only on an axis whose kind is
   :class:`~orpheus.numerics.axis.Modal` (read from ``Axis.kind``, a closed sum), and refuses it on a NODAL axis with a
   ``ValueError`` naming the counting measure. The refusal is a construction guard and runs under ``-O`` too. The 20
   nodal fixtures were re-posed on a declared Modal axis, and one hand-dressed test space now dresses through the
   production mint (:ref:`spaces-form-only-on-a-modal-axis`). A second remedy was refuted: two co-vector mints (a Riesz
   mint reading the metric and a measure mint reading the measure) would have given the two readings two names instead
   of removing the second metric source (:ref:`spaces-covector`).

   **Catching tests.** ``tests/gates/numerics/test_overlay_is_a_form_on_a_modal_block.py::test_a_form_on_the_counting_energy_axis_is_REFUSED``
   carries ``@pytest.mark.catches("ERR-121")``. `[M]` 2026-10-30, ``python -O -m pytest`` on that module and the
   co-vector rows of the reaction-rate gates (then one class in ``tests/gates/transport/test_integrated_reaction_rate.py``,
   since split with ``tests/gates/homogeneous/test_reaction_rate_on_the_pose.py``; 7 rows run, 1 ``__debug__`` row
   skipped), with ``_require_positioned_over`` wrapped in-process at ``pytest_configure`` to swallow exactly its NODAL
   refusal (the pre-U2a predicate): the catcher and its sibling
   ``test_a_form_on_a_counting_nodal_axis_is_REFUSED`` red; the Modal admission row and the production-dressing positive
   control stay green. The null arm (no patch) is 7 of 7 green.

   **Cross-reference.** **ERR-067** is the same shape one layer over: two spellings of one metric that diverge in
   silence. ERR-122 is the other defect the space-membership plan closed on the formal path.

   **Lesson.** ``None`` in a measure slot is a value, the counting measure, and never the absence of a measure: a guard
   that reads it as "free to fill" admits a second metric source exactly where the theorem says the first one is.

.. error-entry:: ERR-122
   :title: The integrated production rate read 0.225 for the exact 0.095 when a flat (ng,) flux met the homogeneous (ng, 1) cross section, because the contraction let numpy broadcast the pair into their outer product and summed it

   **Status:** ✅ **CLOSED ON EVERY PATH, ON EVERY RUN** (``-O`` included), by U1b of the space-membership plan
   (merged @ ``1c1d8d1c``: the primitive ``53736b2b``, the space's parse
   ``ab37d078``, the objects below the space ``123166fb``, the frame faces ``ef113fdd``, the engine ``112106eb``, the
   plain bindings ``6b4f342e`` and ``f04c96de``, the production admissions ``4882293a``). The history: the broadcast
   was first refused at ``e42fd498`` (the carrier must host the weight's shape); U2b (``64cc3a7a``) made the raw-path
   check the exact shape under ``__debug__`` only, by the user's ruling R1; U2c (``36dbac9d``) made the reaction rate
   a co-vector paired with typed members, so a production solve cannot spell the input. Until U1b a bare flat array
   handed to the rate under ``python -O`` still returned 0.225; since ``ab37d078`` the space's parse refuses it on
   every run (``NotInCoordinateSpace``, a ``ValueError``). What a bare array still cannot be told is WHICH space it
   belongs to: an equal-shape array of another space passes the shape leg, and only a typed member carries the
   identity leg; the operator algebra's bare iterate is tracked by #664 (:ref:`spaces-membership`). Latent in
   production: the homogeneous solver always posed the :math:`(n_g, 1)` column.

   **Module:** ``numerics`` (``orpheus/numerics/functional.py``, ``InnerProductFunctional.evaluate``, which the
   reaction rate routed through until U2c) and ``transport``
   (:class:`~orpheus.transport.integrated_reaction_rate.IntegratedReactionRate`).

   **Failure mode:** **#3 (missing factor), in its structural form**: no factor was dropped from a formula; a shape
   check was missing, and numpy's broadcast supplied an operation (the outer product) that the equation does not contain.
   The reading is the product of two sums where the equation is a sum of products.

   **The defect.** The rate contracted ``(w * x).sum(...)`` after any numpy broadcast. The homogeneous cross section has
   shape :math:`(n_g, 1)` (the pose's one-point spatial axis); a flat :math:`(n_g,)` flux broadcast against it to
   :math:`(n_g, n_g)`, and the sum read :math:`(\sum_g \nu\Sigma_{f,g})(\sum_g \phi_g)`. `[M]` 2026-10-30, the
   archivist's probe on the U2 tip under ``-O``, 2-group Mixture A with :math:`\nu\Sigma_f = [0.025, 0.2]` and
   :math:`\phi = [0.6, 0.4]`: the column reads :math:`0.095 = 0.025(0.6) + 0.2(0.4)` and the flat array reads
   :math:`0.225 = (0.025 + 0.2)(0.6 + 0.4)`. On the gauged eigenvector the flat read is 200.0 at 2 groups and
   411.27292513523037 at 4 (:ref:`homogeneous-rates-and-normalisation`), and at 1 group the two coincide.

   **How it hid.** Production posed the column, so the wrong number needed an input no solver passed; the homogeneous
   solver carried a comment warning of it, which is prose and asserts nothing. At 1 group the outer product is
   :math:`1 \times 1` and equals the product, so a 1-group fixture is green under either shape. The layer-DAG Phase 2
   specification found it (``scratch/layer_dag/refiling/specs_2/numerics_laws.md`` §5c) while writing a numerics law
   over the functional.

   **Fix.** One parse at the domain, with two legs, both on every run (:ref:`spaces-membership`). The identity leg:
   the reaction rate is the pairing of the co-vector ``V.flat(σ)`` with a member of :math:`V`, and the three sharp
   methods hand it a typed :class:`~orpheus.transport.fields.scalar_flux.ScalarFlux`, whose construction refuses a
   shape that is not its space's (:ref:`integrated-reaction-rate-covector`). The shape leg: a bare array must be an
   element of the coordinate space :math:`\mathbb R^{(n_g, 1)}`, parsed by
   :func:`~orpheus.numerics.coordinate_space.coordinates` inside
   :meth:`~orpheus.numerics.space.FunctionSpace.coordinates_of`; the same primitive parses the operand of every
   object that owns its domain shape below the space (a measure, a metric block, a basis contraction, the
   ``InnerProductFunctional`` of the fission dyad, the diagonal engine), so no verb on the path is left to numpy's
   broadcast closure. Until U2b the functional's check was the carrier-hosts-the-weight test of ``e42fd498``, and
   from U2b to U1b the exact-shape check ran under ``__debug__`` only.

   **Catching tests.** Two rows carry ``@pytest.mark.catches("ERR-122")``, one per leg, both on every run:

   - ``tests/gates/homogeneous/test_reaction_rate_on_the_pose.py::TestTheReactionRateOnThePose::test_a_typed_flat_carrier_cannot_be_built``,
     the typed path: a :math:`(2,)` scalar flux on the :math:`(2, 1)` pose is refused at construction. `[M]`
     2026-10-30, ``python -O -m pytest`` on that class and the overlay module, with the member's shape check removed
     in-process at ``pytest_configure``: the catcher reds, alone; the null arm is green.
   - ``tests/gates/cross_method/test_one_parse_on_production.py::TestTheSilentRowsAreRefused::test_the_reaction_rate_refuses_a_flat_carrier``,
     the bare path: ``production_rate.evaluate`` on the flat :math:`(2,)` array raises on the fragment
     ``exact shape``. `[M]` ``4882293a``'s commit record: the 20 rows of that class (this one among them) each
     returned without raising under ``-O`` at a ``git archive`` copy of ``6aa26d00``, the last commit before U1b, 20 of
     20; and the routing gate of the same file, which rebinds the primitive to a sentinel, reaches it from 25 of 25
     admission sites.

   The companion ``test_a_flat_carrier_on_the_homogeneous_column_space_is_REFUSED`` in the first file pins the same bare
   refusal through the space and carries no marker. It ran under ``__debug__`` only until ``ab37d078``, which removed
   its skip; since ``123166fb`` no ``skipif(__debug__)`` row remains under ``tests/`` (the commit record).

   **Cross-reference.** **ERR-121**, the other defect the space-membership plan closed: there two metric sources on one
   block, here an axis the contraction did not know about, contracted with unit weights.

   **Lesson.** A contraction that accepts any broadcastable pair computes an operation its equation does not contain
   whenever the shapes differ. Membership is a parse at the verb's domain, with a shape leg every operand owes on every
   run and an identity leg only a typed member can answer; a check kept for development mode leaves the release build
   computing the outer product.

.. error-entry:: ERR-123
   :title: A structurally singular loss was inverted in silence: diffusion returned a flux of 1.7e17, SN a best-effort answer stamped "A is invertible", and homogeneous refused only by pivot luck

   **Status:** ✅ **CLOSED** by U0 of the space-membership plan (merged @ ``1c1d8d1c``): the Fredholm verdict ``54aef2ca``, the LU's condition estimate ``c2a88dfc``, the
   method doors and the posing-derived verdict ``ef5eea29``, and the re-review fixes ``119383f9``. Every posing on the
   three sharp methods is now decided by the Fredholm alternative on the loss's PREDICTED kernel before anything is
   inverted (:mod:`orpheus.numerics.fredholm`; the user's ruling R3, 2026-10-30: "Fredholm as the decision rule, kernel
   measurement as witness"). The theory is :ref:`fredholm-posing-verdict`; the per-method kernels are
   :ref:`sn-loss-kernel-predicted`, :ref:`diffusion-fredholm-verdict` and :ref:`homogeneous-fredholm-verdict`.

   **Module:** ``diffusion`` (``DiffusionSolver``'s eager LU), ``homogeneous`` (``solve_homogeneous_infinite``'s loss
   inversion), ``sn`` (every entry), and ``transport``/``numerics`` (the predicate and the verdict that close it).

   **Failure mode:** an unchecked precondition, outside the numbered substitution modes: an inverse was applied to an
   operator with a nontrivial kernel, and the source was never asked whether it lies in the range.

   **The defect.** On a closed domain (every face a deck or a wall returning exactly all of its current) the loss
   :math:`A` is singular whenever some final communicating class of the energy-transfer graph has exactly zero net
   removal in every present material: a neutron that reaches the class is never lost. `[M]` 2026-10-30 (the spec's
   ``probes/u0_singular.py``, 8-cell mirror slab): diffusion with a one-group pure scatterer and a positive source
   returned :math:`\max|A^{-1}q| = 1.73\times10^{17}` with no warning (the LU's last pivot was :math:`10^{-17}`, not
   zero, so the exact-zero refusal never fired); two-group variants read 3.51e17 and 1.73e17. The control at
   :math:`\Sigma_a = 0.1` read 13.2. SN's fixed-source entry exhausted ``max_inner`` and returned a flux of 727 whose
   exit report recorded the admissibility ``NotApplicable("the pure-transport question is always admitted: A is
   invertible")``, false on that posing; its Krylov arm returned 1.71e16 after 67.5 s. The homogeneous solver raised a
   ``LinAlgError`` ("exactly singular (zero LU pivot)") only because its 0-D pivot happened to be exactly zero. The
   eigen entries did the same with the fission emission: a medium whose fission feeds an absorption-free closed class
   has no steady fundamental mode, and ``solve_sn`` returned :math:`k = 1.25` with ``max_inner`` exhausted,
   ``solve_sn_adjoint`` :math:`k = 1.125` in silence, diffusion :math:`k = 74.39` after ``max_outer`` ran out, and
   ``solve_sn_multiplying_source`` spent 288.9 s on a k-solve before refusing for the wrong reason
   (``SupercriticalSourceProblem``).

   **How it hid.** Every shipped fixture has absorption somewhere, and the test tree poses no singular loss (`[M]`
   the spec's census: 0 of the posings in five suites, once the predicate reads the loss's own removal and not
   ``absorption_xs``). The LU's zero-pivot refusal reads as a guard against singularity, but it fires only on an EXACT
   zero, which round-off almost never leaves. In S\ :sub:`N` the defect had a second cover: the solve did not blow up,
   it exhausted its inner budget and returned a finite best-effort answer, and the exit report recorded an
   admissibility that ASSERTED invertibility for every pure-transport posing (a prose claim with no check behind it,
   instrument-doctrine X3), so the report read as a clean answer.

   **A second defect in the first fix, caught at review.** The first wiring decided the eigen verdict at each entry by a
   hand-built probe of the range of the fission operator. On the adjoint entries the probe paired the range of
   :math:`F^{\mathsf H}` with the daggered annihilators :math:`G e`, :math:`e \in \ker A`, which reads
   :math:`(F e)^{\mathsf T} G x = 0` for every :math:`x` whenever the class carries no fission: the adjoint could never
   refuse. `[M]` qa (``scratch/membership_covector/u0/review/qa.md``, F1): where ``solve_sn`` refused,
   ``solve_sn_adjoint`` returned :math:`\lambda = 0.9999999999999987` at every ``max_outer`` with a Rayleigh gap of
   0.769. It never reached a commit: the user ruled that the posing derives the verdict from the pencil (the kernel must
   be the whole pencil's, a condition symmetric under the adjoint), and
   ``tests/gates/sn/solve/test_fredholm_verdict.py::test_S11b_the_adjoint_refuses_exactly_where_the_forward_does``
   reddens under the arm that restores the adjoint-only reading.

   **Fix.** The structure of the kernel is predicted from declared data
   (:func:`~orpheus.transport.absorbing_chain.absorption_free_closed_classes`: the classes, from the mixtures and the
   binding; SN's diamond-difference face modes, from the scheme), and its values from the method's own loss. The
   posing :math:`A\psi = q` is then decided: a trivial kernel is solved; a source annihilated by the left kernel (a
   balanced source, with zero net emission into the class) is gauged to its minimum-:math:`G`-norm member; any other
   source raises :class:`~orpheus.numerics.fredholm.NoSolution` ("the posing has no steady solution") before any
   inversion. The eigen entries ask the same of the fission emission: a posing whose fission emits into an
   absorption-free closed class is refused. Diffusion and homogeneous factorise :math:`A + \Pi` (nonsingular on a
   semisimple kernel), and every outcome records the verdict in ``ExitReport.solvability``, with the LU's
   reciprocal-condition estimate where there is a factorisation. A near-singular loss (:math:`\Sigma_a = 10^{-14}`) is
   regular: it is solved, and its conditioning is recorded, never judged.

   **Catching tests.** Five test functions (eight rows: D1 runs three mixtures, S1 two inner solvers) carry
   ``@pytest.mark.catches("ERR-123")``, none ``slow``. `[M]` 2026-10-31, re-dropped on the committed tree
   (``119383f9``, ``python -O``, an in-process ``-p`` plugin per arm): the honest run passes 8 of 8; the arm that
   makes :func:`~orpheus.numerics.fredholm.fredholm_alternative` always return ``Solve`` (2 bindings rebound) reddens
   the 5 source rows (D1 ×3, S1 ×2) and none of the eigen rows; the arm that makes ``EigenPosing.solvability`` always
   return ``Solve`` reddens the 3 eigen rows (D6, H1, S9) and none of the source rows. The test-architect's earlier
   battery (``scratch/membership_covector/u0/battery/u0_verdict_arms.py``, arm ``no_verdict``) ran on the per-entry
   wiring before the posing-derived redesign, so it no longer reaches the eigen rows:

   - ``tests/gates/diffusion/test_fixed_source_verdict.py::test_D1_a_positive_source_on_a_closed_absorption_free_class_is_refused``;
   - ``tests/gates/diffusion/test_fixed_source_verdict.py::test_D6_the_eigen_entry_refuses_emission_into_the_class``;
   - ``tests/gates/homogeneous/test_eigen_verdict.py::test_H1_emission_into_an_absorption_free_class_is_refused_by_the_verdict_not_the_pivot``;
   - ``tests/gates/sn/solve/test_fredholm_verdict.py::test_S1_a_positive_source_on_a_closed_pure_scatterer_is_refused``;
   - ``tests/gates/sn/solve/test_fredholm_verdict.py::test_S9_solve_sn_refuses_emission_into_the_class``.

   **Lesson.** A refusal keyed on an exact zero of a computed quantity (a pivot) is not a test of singularity; the
   structure that makes an operator singular is known before it is assembled, and the question to ask is the Fredholm
   alternative on the posing, not whether the factorisation happened to break.

.. error-entry:: ERR-124
   :title: The traced memo's recording kept its code objects in a set, and code objects compare equal across files, so of two empty modules, or two identical defs at one line in two files, only one file was pinned and an edit to the other left an entry valid

   **Status:** ✅ **FIXED 2026-11-01**, merged @ ``7fdc7474`` (the cone store's first increment, B1). Found by the cone store's builder while its first increment was built: a
   fixture with two empty package ``__init__`` modules lost one of them from every cone. The defect is as old as the
   memo: its first commit, ``99897d10`` (2026-10-04), collected the started code objects in a local ``set``, and the
   review round, ``39ee20f2``, moved that set onto ``Recording.codes``. Full account:
   :ref:`verification-reference-cache-codes-by-file`.

   **Module:** ``memo`` (``Recording`` in :mod:`orpheus.memo._traced_memo_boot`, read by
   :func:`~orpheus.memo.traced_memo.collect_pins`).

   **Failure mode:** outside the numbered substitution modes: a container's equivalence relation was coarser than
   the identity its reader needed. The recording means "each code object that started, with the file it came
   from"; a Python ``set`` keys its members by ``==`` and ``hash``, and a code object's ``==`` and ``hash`` compare its name, its first line,
   its bytecode, its constants and its names, but not ``co_filename``.

   **The defect.** The monitoring callback (``sys.monitoring`` ``PY_START``) added each started code object to
   ``Recording.codes``, a ``set``. Two code objects compiled from the same text at the same line in two different
   files compare equal, and an empty module is the extreme case: every empty ``__init__.py`` compiles to one equal
   code object. The set kept whichever arrived first; the manifest walks the recorded code objects, groups them by
   ``co_filename`` and pins each file's skeleton and each def, so the other file had no code in the record and no
   pin. An edit to that file (an import added to an empty ``__init__.py``, a body change to the twin def) moved
   nothing the entry pinned, and the entry stayed a ``Hit``.

   **How it hid.** The memo's generations import ``orpheus`` only, where the collision is nearly absent: `[M]`
   2026-11-01 (the archivist's census, every code object compiled from every ``.py`` under ``orpheus/``, module
   bodies and nested defs, grouped by ``==``): 11 524 code objects in 403 files hold 1 group equal across files,
   the ``__annotate__`` of ``FixedSource`` (``orpheus/numerics/question.py``) and of ``PointValue``
   (``orpheus/numerics/observable.py``), both at line 132; an ``__annotate__`` was then pinned through its module's
   skeleton (since B2, #689, through the import-time statement of its def) and never as a def, and both modules' own bodies differ, so no ``orpheus`` file lost its pins (`[R]`
   from that census: no real entry was left valid by this defect). 0 of the 77 ``__init__.py`` under ``orpheus/``
   is empty, so the extreme case never arose there. Under ``tests/`` the same census finds 12 groups over 34 files,
   24 of the 35 ``__init__.py`` being empty: the cone store, which records ``tests/`` as first-party code, met the
   defect on its first fixture. No memo gate imported two files with equal code.

   **Fix.** ``Recording.codes`` is a ``dict`` keyed by ``(co_filename, code)``, so two equal code objects of two
   files are two entries; :func:`~orpheus.memo.traced_memo.collect_pins` reads its values. The fix touches
   ``_traced_memo_boot.py``, one of the memo's three pinned sources, so every stored entry's memo pin moved and
   every entry regenerates once.

   **Catching test.** ``tests/gates/memo/test_traced_memo_records_each_file.py::test_both_files_of_an_equal_pair_are_pinned``
   carries ``@pytest.mark.catches("ERR-124")`` (not ``slow``; it rests on the premise row
   ``test_the_premise_equal_code_objects_from_two_files``, which fails if CPython ever makes code objects of two
   files unequal). `[M]` 2026-11-01, ``python -O -m pytest`` on the file: the honest tree passes 2 of 2; an
   in-process ``-p`` plugin that keys ``Recording.codes`` by the code object alone (the set's semantics) reddens the
   catcher with "module pins lost to code equality: missing ['twin_left/__init__.py', 'twin_left/mod.py']" and
   leaves the premise row green. qa's review re-dropped it independently (a plugin keying ``codes`` by the code
   alone: 1 failed, 1 passed).

   **Lesson.** A set of objects is a set of their equivalence classes under ``==``: before collecting values in a
   set, ask whether ``==`` on that type compares every field the reader will read back. A code object's does not
   compare the file it came from.

.. error-entry:: ERR-125
   :title: A no-edit select of the cone store listed 229 numerics tests where 149 were owed: 70 readers of a memo store under their own tmp_path held a ChildPin judged against the default store, and 10 source-walking tests held the listing of a __pycache__ directory

   **Status:** ✅ **FIXED 2026-11-03**, merged @ ``b65674fc``. Found by the acceptance of the cone store's increment
   B3 (plan row X1.3, 2026-11-03, #358). The T3 ground-truth gate that measured the fix needed a predicate of its own,
   ``f78085d8``, recorded in :ref:`verification-cone-store-gotchas`. Full account: the paragraph "A ``ChildPin`` names
   no store" in :ref:`verification-cone-store-cone`, and the ``ChildPin`` row and "Directory listings" of
   :ref:`verification-reference-cache-manifest`.

   **Module:** ``memo`` (:func:`~orpheus.memo.traced_memo.collect_pins` and the lookup's
   :class:`~orpheus.memo.traced_memo.Hit`; ``Recording`` and the listing observation in
   :mod:`orpheus.memo._traced_memo_boot`) and ``tools`` (the cone store's recorder, ``tools/cone_store/``).

   **Failure mode:** outside the numbered substitution modes: two dependency records judged against a context other
   than the one they were recorded in. Both halves fail in the safe direction, over-selection: a test is re-run that
   need not be, and none is skipped that should run.

   **The defect.** The cone store selects, after an edit, the tests whose recorded dependencies (their pins) no
   longer validate; with no edit it owes exactly the tests it cannot judge (cone-unknown) and the tests that did not
   pass at capture. `[M]` 2026-11-03 (X1.3, the numerics layer): a no-edit ``select`` listed 229 tests where 149 were
   owed (147 cone-unknown, 2 not passed). The 80 extra are two recorder defects.

   - **70 readers of a foreign store.** A test that reads a traced-memo entry from a store of its own (a
     ``cache_root`` under pytest's ``tmp_path``, as the memo's own gates do) recorded the read as a ``ChildPin``: the
     function id, the key and the payload digest, with no store. ``select`` judges every ``ChildPin`` against the
     store it validates with, the memo's default one, where that entry does not exist, so the pin read ``Absent`` on
     every ``select`` and its 70 readers were selected with no edit.
   - **10 source-walking tests.** A run that walks a tree (``os.walk``, ``Path.rglob``) lists each directory it
     enters, ``__pycache__`` included. The memo already left ``__pycache__`` out of every listing digest
     (``_LISTING_IGNORED``), but the listing of a ``__pycache__`` directory itself was still recorded as a
     ``ListingPin``, and that directory's names change whenever bytecode is written, so the 10 tests that walk a
     source tree were stale on every ``select``.

   **How it hid.** The two halves hid differently. The foreign-store half was known and accepted: the B1
   specification recorded that a ``ChildPin`` carries no store root, so that "children read from a test's own tmp
   store are therefore always stale" (its finding 4), and the page's Limits section listed it until ``b65674fc`` as a
   correct over-selection. Nobody had counted the tests it reached; 70 on one layer turned an accepted limit into
   the larger share of a no-edit selection. The listing half was not known. Both over-select, and every gate before the
   acceptance either asserts containment (the store's cone holds at least what the test reads alone), which is green
   for every superset (:ref:`verification-cone-store-gotchas`), or bounds the selection on fixture trees whose memo
   readers use the default store (control P2) and whose tests walk no tree (`[M]` 0 calls of ``os.walk``,
   ``listdir``, ``scandir`` or ``glob`` in ``tests/gates/tools/_cone_store_fixture.py`` at ``9195dcf5``). The defect
   showed only when a no-edit ``select`` was counted against the population it owes on a real layer.

   **Two obvious fixes, both wrong.**

   1. *Drop the* ``ChildPin`` *of a foreign store.* That under-selects. A warm read runs no generator code in the
      test's process; the generator ran in the generating process, whose code the test's recording never sees. The
      ``ChildPin`` is the only route by which an edit to the generator reaches the reader, so without it an edit to
      the generator selects nothing.
   2. *Name the store in the* ``ChildPin``. A store under ``tmp_path`` is deleted when pytest cleans up, which is
      before ``select`` runs, so a pin naming it cannot be judged at all.

   **A second defect in the fix, caught at review (qa's F1).** The first form of the fix pinned a foreign child by its
   entry's own pins as recorded. Those name each source relative to the ``sys.path`` of the generating process, which
   was the reader's, and the memo's gates put their generator package on ``sys.path`` and take it off again at fixture
   teardown, which runs before the cone store collects the test's pins. Left relative, the child's
   ``ImportOutcomePin`` (the outcome of importing the run's first-party modules, re-measured when a byte of one of
   them changes) found no file for the package's modules, measured the import again with no root for them, read a
   failed import, and was stale with no edit. `[M]` 2026-11-03, qa (a probe on a scratch copy of the tree with the
   fix's diff applied): the relocated pin still held the two temporary-package rows unchanged and its staleness read
   "importing the run's 51 first-party modules gives another outcome"; the same rows relocated to their absolute
   real paths read not stale. Gate S23 could not see it, because its fixture package sits under the repository root;
   T2 could not either, because it reads ``orpheus`` code. Caught by
   ``test_a_foreign_childs_pins_are_placed_where_the_read_found_them`` (below), which removes the package from
   ``sys.path`` before collection; it never reached a commit.

   **Fix.** ``b65674fc``, in two halves.

   - *The foreign child.* The memo's lookup returns, with a :class:`~orpheus.memo.traced_memo.Hit`, the pins it
     validated the entry on, each child replaced by its own entry's pins (``Hit.pins``, flattened by the validation),
     and the read is recorded with them as a :class:`~orpheus.memo._traced_memo_boot.ReadChild`: the real path of
     the store's root, the key, the payload digest, the pins, and the reader's ``sys.path`` and working directory.
     :func:`~orpheus.memo.traced_memo.collect_pins` keeps the ``ChildPin`` for a child of the collecting store and
     pins a child of any other store by those pins, reading no store a second time. Each source path is resolved
     against the ``sys.path`` recorded with the read (``_as_read``; an ``ImportOutcomePin``'s rows through
     ``_relocated_rows``, which the cone store's ``relocated_rows`` delegates to), and a source no entry holds a file
     at any more is the refusal :class:`~orpheus.memo.traced_memo.SourceGone` (the cone is then unknown), never a
     pin dropped in silence. The cone store records the identity of a file only the child's generation read, instead
     of writing it as missing (qa's F3, which had turned off the store's first freshness stage for that file).
   - *The listing.* An ``Observation`` carries ``ignored_names``; a path whose own name is in it is not observed, so
     a walk records the listing of each directory it enters except a ``__pycache__``, while the listing of the
     directory that holds the cache is still recorded.

   Both halves change the memo's source, so every traced-memo entry regenerates once and the cone store's environment
   key moves. That the 80 are no longer selected is `[R]` 2026-11-04: the numerics layer's recapture that re-measures
   X1.3 was running.

   **Catching tests.** `[M]` 2026-11-03, the review's mutation battery, re-run by the archivist on 2026-11-04 over
   ``f78085d8`` with the same counts (an in-process ``-p`` plugin per arm, no tracked file edited;
   ``python -O -m pytest`` over the five gates below): the honest tree reddens 0 of 5; the arm
   that treats every child as the collecting store's (the pre-fix ``ChildPin``) reddens the four foreign-child gates;
   the arm that leaves ``_as_read``'s paths as recorded (qa's F1) reddens the same four; the arm that keeps a gone
   source's relative pin instead of refusing it reddens the source-gone gate alone; the arm that empties the listing's
   ``ignored_names`` reddens the walk gate alone. None is ``slow``.

   - ``tests/gates/memo/test_traced_memo_findings.py::test_a_child_read_from_another_store_is_pinned_by_what_its_entry_depended_on``;
   - ``tests/gates/memo/test_traced_memo_findings.py::test_a_child_of_another_store_is_pinned_by_what_was_validated_when_it_was_read``;
   - ``tests/gates/memo/test_traced_memo_findings.py::test_a_foreign_childs_pins_are_placed_where_the_read_found_them``
     (qa's F1);
   - ``tests/gates/memo/test_traced_memo_findings.py::test_a_foreign_childs_source_gone_at_collection_is_refused_never_dropped``;
   - ``tests/gates/memo/test_traced_memo_listing_ignores_bytecode.py::test_a_walk_records_no_listing_of_a_bytecode_cache``.

   On the cone store's side, ``tests/gates/tools/test_cone_store_selection.py::test_s23_a_reader_of_its_own_stores_entry_is_selected_by_the_generated_code_only``
   asserts the whole path on a fixture tree (no ``ChildPin``, the generation-only file's identity recorded, no
   selection with no edit, selection by an edit to the generated code), and
   ``tests/gates/tools/test_cone_store_ground_truth.py::test_t2_a_real_memo_reader_holds_what_its_own_stores_entries_depended_on``
   asserts it on a real reader, two children deep. Their docstrings name their first reds; neither was in the
   battery above, so neither carries the marker.

   **Lesson.** A reference recorded without the context that resolves it (a key without its store, a path relative to
   a ``sys.path`` without that ``sys.path``) is judged later against whatever context the judge has. Record the
   reference's resolution at the moment of the read, while the context still exists; and count a no-edit selection
   against the population it owes, because a containment gate is green for every superset.

.. error-entry:: ERR-126
   :title: A zero-length traced-memo entry file escaped the lookup as an EOFError instead of reading Corrupt, so a memoised call on an emptied entry raised where it should have regenerated

   **Status:** ✅ **FIXED 2026-11-09**, merged @ ``502d0158``. Found by the test-architect on 2026-11-09 while proving
   the teeth of the reader leg of finding q10 (``test_q10_a_reader_never_sees_a_half_written_entry``): a mutant
   writer that rewrites the entry in place, instead of through a temporary file and one ``os.replace``, was the first
   input any gate had produced that leaves an entry of zero bytes, and the reader's ``lookup`` raised on it. Full
   account: the ``Corrupt`` verdict in :ref:`verification-reference-cache-validation`.

   **Module:** ``memo`` (``Store._lookup`` in :mod:`orpheus.memo.traced_memo`).

   **Failure mode:** outside the numbered substitution modes: an exception tuple narrower than the set of errors its
   guarded block raises. The block's contract is "any failure to parse the entry's bytes is ``Corrupt``"; the tuple
   enumerated the failures as ``OSError``, ``ValueError``, ``KeyError``, ``TypeError`` and
   ``zipfile.BadZipFile``, and the one ``np.load`` raises on no bytes at all is none of them.

   **The defect.** ``Store._lookup`` reads the entry file's bytes, opens them with ``np.load`` as an ``.npz``,
   decodes the entry's JSON, checks the payload against its digest and parses the manifest, and turns any error of
   that block into the verdict :class:`~orpheus.memo.traced_memo.Corrupt`, on which the memo regenerates the
   entry and overwrites it. ``np.load(io.BytesIO(b""))`` raises ``EOFError("No data left in file")``, and
   ``EOFError`` derives from ``Exception`` directly, not from ``OSError`` or ``ValueError``, so it was not caught: a
   zero-length ``<key>.npz`` made ``lookup`` raise. The memoised call (which looks the key up before deciding to
   generate) then raised ``EOFError`` to its caller instead of regenerating, and a parent entry holding that entry as
   a child raised during its own validation instead of reading ``Stale``.

   **How it hid.** The store writes every entry through ``write_atomically`` (a temporary file beside the entry,
   then one ``os.replace``), so no writer of the store, concurrent or not, ever leaves a zero-length entry: a
   reader sees the old file or the new one. An empty entry arises only from outside the store: a file truncated by a
   full disk or a killed copy, or emptied by hand (``: > <key>.npz``). Every gate on the store's reading wrote its
   entries through the store, so none produced the input; the reader leg of q10 runs four atomic writers. The
   in-place-write mutant used to prove that leg's teeth opens the entry itself for writing, which truncates it to
   zero bytes before the first byte lands, so a reader can meet the file empty; that mutant was the first input to
   produce an empty entry.

   **Fix.** ``502d0158``: ``EOFError`` joins the caught tuple, now
   ``(OSError, EOFError, ValueError, KeyError, TypeError, zipfile.BadZipFile)``, and the verdict reads
   ``Corrupt("EOFError: No data left in file")``. qa checked that every statement in the guarded block parses the
   entry's bytes (the file read is outside it, and its ``FileNotFoundError`` is the verdict ``Absent``), so an
   ``EOFError`` there can only mean a truncated entry and catching it hides no other defect.

   **Catching test.** ``tests/gates/memo/test_traced_memo_findings.py::test_q10_an_empty_entry_is_corrupt_never_raised``
   carries ``@pytest.mark.catches("ERR-126")`` (not ``slow``): it writes a zero-length file at the entry's path and
   asserts that ``lookup`` returns ``Corrupt``. `[M]` 2026-11-09, ``python -O -m pytest -p no:cacheprovider`` on the
   test: red before the fix with ``EOFError``; re-dropped by the archivist with an in-process ``-p`` plugin that
   recompiles ``Store._lookup`` with ``EOFError`` removed from the tuple (no tracked file edited), 1 failed with
   ``EOFError: No data left in file``; the honest tree, 1 passed.

   **Lesson.** An ``except`` tuple that stands for "the input could not be parsed" is a census of a library's
   errors, and the census is checked on the degenerate input (zero bytes, an empty container), which is the one a
   writer that is correct by construction never produces and so no gate built on that writer reaches.

.. error-entry:: ERR-127
   :title: A rounding certificate correct for approximate values refused an exact value on a float64 tie, so GeneratingMeasure.on(a, b).gauss(n) raised, for every family on [-1, 1], on a panel whose centre or width is a tie

   **Status:** ✅ **FIXED**, integrated on refactor/ontology, W0 unit quadrature-ties (2026-11-21). Stub: the full text (the defect, how it hid, the fix,
   the lesson) is the archivist's at the wave's documentation pass.

   **Module:** ``numerics`` (``_certified_float`` in :mod:`orpheus.numerics.generating_measure`).

   **Failure mode:** a certificate correct for approximate values (a Newton root, a Christoffel number) applied to an exact
   rational that sits on the midpoint of two adjacent floats, where there is no guess to refuse (failure modes 4 and 6, hybrid).

   **Caught by:** ``tests/gates/numerics/test_generating_measure.py::test_an_exact_value_on_a_rounding_tie_is_rounded_half_even``, ``tests/gates/numerics/test_generating_measure.py::test_every_family_rounds_its_exact_tie_half_even``

.. error-entry:: ERR-128
   :title: An axis writes its unit in one chart and the code read it as if every axis wrote it in the density chart, so the covector of integration, the section's mass, the pullback's constant and the space's integral were wrong on every formed slot off the unit's chart (every slot off it whose form is not the identity), and every relation among the three arrows held anyway

   **Status:** ✅ **FIXED 2026-12-07**, on the branch ``fix/axis-unit-chart`` (unmerged when this was written: trust ``git`` for merge status). Found 2026-12-06 by the investigation of the retraction, while the trial and test pairing of the function-space arms was being built, filed as #774. Full account: :ref:`spaces-axis-unit-chart`.

   **Module:** ``numerics`` (``Factor.unit_in``, ``Factor.integration_covector`` and ``Factor.embedded_constant`` in :mod:`orpheus.numerics.factor`; the covector of :class:`~orpheus.numerics.axis_marginal.AxisRetractionOperator`, the mass of :class:`~orpheus.numerics.axis_marginal.AxisSectionOperator`, and ``integral`` of :class:`~orpheus.numerics.space.TensorSpace` and :class:`~orpheus.numerics.direct_sum.DirectSumSpace`).

   **Failure mode:** #6 Convention drift (the definition site and the usage site disagree), hidden by Mode 12 (:ref:`verification-test-design-modes`): a coordinate vector, the axis's unit, carries a chart (the density chart, the coordinates of a function, or the integrated chart, the coordinates of a measure) that is stated nowhere, and the covector read it in the chart of the slot.

   **The defect.** The mint of the marginal built the covector of integration as :math:`m = G_k u`, with :math:`u` the axis's unit and :math:`G_k` the slot's form, and the section and the pullback embedded the bare :math:`u`. That is the integral where the slot is in the chart the unit is written in. A nodal axis writes the unit in the density chart (the values of the constant) and a frame head writes it in the integrated chart (the moments of the constant), and a slot can be in either chart, so two cells were wrong: a nodal axis read in the integrated chart (the coordinates are masses), where the retraction returned ``sum(psi / V)`` for the plain sum of the masses; and a frame head re-charted to density, where the integral came out twice the value on Gauss-Legendre and :math:`4\pi` times it on two sphere rules (:ref:`spaces-axis-unit-chart` works both). The same bare unit made the section's mass wrong in an integrated slot over a density unit (the mass :math:`\sum 1/V_i` against 3.8 on four cells) and the pullback's constant wrong in a density slot over an integrated unit. ``FunctionSpace.integral``, which formed the flat of the unit, was wrong on the same cells.

   **How it hid.** Two things.

   - *The relations the retraction, section and pullback must satisfy hold for any pair.* :math:`R\circ E = \mathrm{id}`, the reciprocity :math:`\langle R\psi,\phi\rangle = \langle\psi,\pi^{*}\phi\rangle` and the identity of ``R.H`` with the metric sandwich hold for every pair :math:`(G_s, u_s)` of a slot's form and a non-zero constant, so they held to :math:`8\times10^{-16}` on all 8 fixtures *including the defective cells* (`[M]` 2026-12-06, issue #774): the gate measured a functional whose invariance group contains the error (Mode 12). A mutated covector reddened all three, so the gates were not blind to a changed covector; they were blind to the covector being the wrong one of a consistent family.
   - *No fixture put a formed slot off its unit's chart.* Of 3032 mints over the numerics, transport, sn, diffusion, homogeneous and cross-method gates, 2691 were the control cell (a measure slot in the density chart), 304 an integrated slot with the identity form (where the covector equals the unit), 18 native frame heads, and 0 an integrated slot with a non-identity form, a function slot, or a frame head in the density chart (`[M]` 2026-12-06, the spy recorded in issue #774). No production value was wrong at the base; the cell becomes reachable when production declares the four spaces of the trial and test pairing, which is why the defect was caught at its source and not by a wrong number.

   **Two obvious fixes, both wrong.**

   1. *Re-chart the unit by the slot's chart for every axis.* Assuming the unit is always in the density chart fixes the nodal integrated cell and breaks every native frame head (error 1.0 to 11.6, `[M]` 2026-12-06, issue #774): the unit's chart is a property of its origin.
   2. *Refuse an off-native slot at the mint.* It refuses the 304 mints of the trace's integrated slot with the identity form, where the covector is correct.

   **A second site of the same defect, found while the repair was built.** The first form of the repair corrected the covector only. Building it showed that the section's mass and the pullback's constant read the same bare unit and are the same defect, so they are fixed with it: each needs the constant in the slot's own chart, where the covector needs it in the opposite chart.

   **Fix.** Each origin arm of the axis (the arms retired at unit N12 of wave 1 of the ontology chart; the index set states the chart now) answered ``unit_chart`` (derived from the origin, never stored, so no content digest moved); ``Factor.unit_in(chart)`` returns the constant's coordinates in a requested chart (the unit itself in its own chart, the form of that chart applied to it in the other), and the covector of integration and the embedded constant are its two named reads. The section and the pullback embed the constant in the slot's own chart; the mass is the correctly rounded pairing of the two, and a zero mass, read against the scale of the whole axis, is refused where it is read (a signed measure that cancels, the constant inside ``K``, or a slot that lacks the constant's mode on a head orthogonal to the constants). A density slot of a frame head whose form is singular on the slot's space, where the constant is a coset of the form's kernel, takes the representative orthogonal to the kernel in the Euclidean product of the basis coefficients (the minimum-norm one, the constant's own coefficient vector on every shipped head): the section and the pullback are built there, the mass and the synthesized function do not depend on the choice, and the coordinates they write are a gauge. The repair first shipped a refusal on that slot, retired by #776 item 1 on the user's ruling of 2026-12-07 (the history and the alternative not taken are in :ref:`spaces-axis-unit-chart`). The law with its derivation is that section.

   **Catching tests.** `[M]` 2026-12-08, ``python -O -m pytest -p no:cacheprovider --color=no -m "not slow" tests/gates/numerics`` with an in-process ``-p`` plugin that re-introduces the defect (``Factor.integration_covector`` returns the slot's form applied to the bare unit, the unit itself on a formless slot; ``Factor.embedded_constant`` returns the bare unit, whatever the chart): the control run reads 0 failed, 5 784 passed, 5 xfailed; the mutated run reads 48 failed, 5 736 passed, 5 xfailed, all 48 in ``test_unit_chart.py`` (of its 66 rows) and 0 of the other 5 723 tests of the directory. With the pair-reach row of ``tests/gates/cross_method/w1/test_singular_head_pair_reach.py`` the plugin reddens 49 of the 67 rows of the two files (control 0 of 67). 47 of the 48 rows belong to the 22 test functions of the file listed below, each of which reddens on every row of its parametrization and carries the marker, and the pair row is the 23rd catcher. One more function of the file reddens under the defect and carries no function-level ``catches`` marker: ``test_a_nodal_function_slot_has_the_mass_of_the_measure`` (its integrated row, 1 of 2; its density row is a control, where the charts agree).

   - ``tests/gates/numerics/test_unit_chart.py::test_nodal_axis_integrated_slot_reads_the_coordinates_as_masses``;
   - ``tests/gates/numerics/test_unit_chart.py::test_the_retraction_is_chart_invariant_on_a_nodal_axis``;
   - ``tests/gates/numerics/test_unit_chart.py::test_frame_head_recharted_to_density_integrates``;
   - ``tests/gates/numerics/test_unit_chart.py::test_legendre_head_in_the_integrated_slot``;
   - ``tests/gates/numerics/test_unit_chart.py::test_spherical_harmonic_head_on_its_kernel_quotient``;
   - ``tests/gates/numerics/test_unit_chart.py::test_integral_of_a_tensor_space_with_a_slot_off_the_unit_chart``;
   - ``tests/gates/numerics/test_unit_chart.py::test_integral_of_a_recharted_frame_head_times_cells``;
   - ``tests/gates/numerics/test_unit_chart.py::test_integral_of_a_direct_sum_is_the_concatenation_of_the_summands``;
   - ``tests/gates/numerics/test_unit_chart.py::test_deficient_head_integrates_in_either_chart``;
   - ``tests/gates/numerics/test_unit_chart.py::test_section_mass_and_pullback_constant_on_a_nodal_integrated_slot``;
   - ``tests/gates/numerics/test_unit_chart.py::test_a_singular_head_re_charted_to_density_integrates_and_builds_its_section_and_its_pullback``;
   - ``tests/gates/numerics/test_unit_chart.py::test_a_full_rank_head_in_the_density_chart_embeds_the_coefficients_of_one``;
   - ``tests/gates/numerics/test_unit_chart.py::test_a_legendre_head_in_the_integrated_slot_has_the_mass_of_the_sphere``;
   - ``tests/gates/numerics/test_unit_chart.py::test_a_spherical_harmonic_head_on_its_kernel_quotient_has_the_mass_of_the_sphere``;
   - ``tests/gates/numerics/test_unit_chart.py::test_a_slot_without_a_kernel_on_a_singular_head_embeds_the_unique_constant``;
   - ``tests/gates/numerics/test_unit_chart.py::test_a_quotient_by_a_named_coordinate_on_a_full_rank_head_is_built``;
   - ``tests/gates/numerics/test_unit_chart.py::test_a_dense_full_rank_head_in_the_density_chart_embeds_the_coefficients_of_one``;
   - ``tests/gates/numerics/test_unit_chart.py::test_a_named_coordinate_quotient_on_a_singular_head_is_built_like_the_full_rank_pins``;
   - ``tests/gates/numerics/test_unit_chart.py::test_the_section_and_the_pullback_over_a_singular_head_are_built``;
   - ``tests/gates/numerics/test_unit_chart.py::test_the_representative_is_orthogonal_to_the_kernel_and_is_the_riesz_image``;
   - ``tests/gates/numerics/test_unit_chart.py::test_a_kernel_shift_of_the_representative_moves_no_mass_and_no_function``;
   - ``tests/gates/numerics/test_unit_chart.py::test_on_a_head_whose_rule_integrates_every_mode_the_representative_is_the_constants_own_coefficients``;
   - ``tests/gates/cross_method/w1/test_singular_head_pair_reach.py::test_every_derived_space_of_every_valid_pair_on_a_singular_production_space_builds_its_section``.

   The rows of the mass's zero floor are green under the plugin, 0 of 6 rows over 5 functions, and carry no ``catches`` marker: ``test_a_zero_mass_is_refused_where_the_mass_is_read`` (0 of 1), ``test_a_slot_whose_quotient_removes_the_constant_has_no_section`` (0 of 2), ``test_the_zero_space_refuses_with_its_own_cause`` (0 of 1), ``test_the_zero_floor_is_in_the_axis_scale_not_its_square`` (0 of 1) and ``test_a_small_but_genuine_mass_is_built`` (0 of 1). Of them only the small-mass control carries a ``verifies`` marker; it reddened under a mutation of the mass law and of the other two laws (the ``mass``, ``conv`` and ``cov`` arms, `[M]` 2026-12-07, not re-taken here), and the floor rows that refuse redden only under a mutation of the floor. The representative of a singular head's density slot is gated by the four rows added by #776 item 1 (the section and the pullback built, the representative orthogonal to the kernel and the Riesz image, the kernel shift moving no mass and no function, the representative the constant's own coefficients on a rule exact against 1) and by the pair row; the same plugin's other arms read there (`[M]` 2026-12-08, rows reddened of the 67): the retired refusal put back 28, the representative shifted by 0.37 times a unit kernel vector 13 (the orthogonality row 6 of 6, the constant's-own-coefficients row 6 of 6, the pair row), the representative doubled 28, the pullback scattering the covector 29 (:ref:`spaces-axis-unit-chart`).

   **Lesson.** A coordinate vector has a chart, and a reader that applies a form to it is asserting which chart it is in. Where the same vector is written in a chart per producer, state the chart where the vector is defined and derive every reader from the pair (the vector's chart, the reader's chart); and a gate over a family of relations that hold for every member (the right-inverse law, the adjoint law, a norm) must be paired with one value computed from outside the family, the integral of a field against the measure.

.. error-entry:: ERR-129
   :title: One dense bilinear form had two spellings of its action (a BLAS matmul in the whole-element verbs, an einsum in the block verb) and re-ran its pseudo-inverse on every flip, so a gate that compared two routes to one vector in bytes read green on macOS and red on the Linux runner, and was blind to the defect on the host where it was green

   **Status:** ✅ **FIXED 2026-12-10**, on the branch ``fix/w1-n10a-linux`` (trust ``git`` for merge status), commits ``bbb443a3c`` (one body for the three verbs), ``9a0ab3e6f`` (a flip carries the inverse the form already holds) and ``db9f6e0eb`` (the pair is one private value). Found by the CI run 48452454947 of ``aefe3ab6b``, the push whose Linux run read the W1 step N10a red.

   **Module:** ``numerics`` (:class:`~orpheus.numerics.metric.DenseMetric` and its helper ``_dense_block_action`` in :mod:`orpheus.numerics.metric`; the consumers are ``Factor.unit_in`` and ``Factor.flat_on`` in :mod:`orpheus.numerics.factor`).

   **Failure mode:** #6 Convention drift (two spellings of one action, and two executions of one inverse, each correct alone), hidden by Mode 8 (a gate that fires but cannot fail, class: a byte comparison between two routes that are not one body, green on the host whose arithmetic agrees by accident) and by the platform-bit-pin anti-pattern (``vv-principles`` #38).

   **The defect.** Three things in :mod:`orpheus.numerics.metric` at ``aefe3ab6b``.

   - The whole-element verbs ``DenseMetric.apply`` and ``apply_inverse`` computed the action as a BLAS ``matmul`` on a ``(K, rest)`` reshape of the element, where ``K`` is the form's flattened slot count.
   - The block verb ``DenseMetric.apply_block`` (one positioned block of a ``FactoredMetric``) computed the same action as an ``einsum`` on a ``(lead, K, trail)`` reshape. The two spellings are equal in exact arithmetic and sum in different orders in floating point.
   - ``DenseMetric.flipped()`` rebuilt the form from its stated matrix, so it re-ran the pseudo-inverse on every flip, although the docstring said nothing is inverted again. Two routes that each flip a head's form therefore read two executions of one pseudo-inverse, held in two buffers.

   **How it hid.** The gate ``tests/gates/numerics/test_unit_chart.py::test_the_representative_is_orthogonal_to_the_kernel_and_is_the_riesz_image`` compares in bytes two routes to one vector: the embedded constant of a singular frame head (``Factor.unit_in``, a whole-element verb on a flipped form) and the head's Riesz image of its unit (``flat_on``, the block verb).

   - *Green on macOS, with the defect present.* `[M]` numpy 2.4.4 with Accelerate, a probe of two spellings of one form on random operands (a script, not kept): they differ on 155 of 200 random ``6 x 6`` probes and on 200 of 200 ``15 x 15`` probes, and agreed on the gate's two fixture operands by accident. A byte row on two routes that are different arithmetic is a coincidence on the host whose fixtures it was written against (the anti-pattern of ``vv-principles`` #38 and Mode 8).
   - *Red on Linux.* `[M]` the ``ubuntu`` runner, numpy 2.5.5 with OpenBLAS, CI run 48452454947 of ``aefe3ab6b``: 4 nodes of that row failed (``GL4 L5`` and ``folded(4,4) L2``, each in the ``riesz`` and ``dual`` views). The same row was green on Linux at the previous tip (run 48104809210), on the same image and numpy; why is unexplained. `[HYPOTHESIS]` a different runner CPU dispatching different OpenBLAS kernels.
   - *Which leg caused the Linux red is not separated.* `[M]` the two candidate legs were both closed before the next Linux reading: the summation order of the two spellings, and the two executions of the pseudo-inverse (in the ``riesz`` view each route executed it once, and the buffers differed in 4 of 4 slots). Run 48480298903 of ``9a0ab3e6f`` reads the W1 step at 969 passed, 2 xfailed. Neither leg can be named the cause of the runner's red; both are defects of the same kind, an equality asserted between routes that are not one computation.

   **A second platform pin, same push.** ``tests/gates/numerics/w1/test_riesz_leg_is_the_spaces_verb.py`` asserted non-vacuity, that the retired hand reciprocal ``(1/(1/g)) * y`` differs from the verb ``g * y``, on Gram entries computed by the host's BLAS. `[M]` it differed on 1 of 9, 1 of 16 and 1 of 8 live entries of the three moment heads on macOS, and on 0 of the live entries of ``level_symmetric(4)`` at ``L = 2`` on the runner. Non-vacuity is now asserted on two hand fixtures whose weights are exact binary literals, and only reported on the moment heads. No marker of this entry is placed on that row, because no mutation of production code reddens it: it is a gate on the other gate's fixture.

   **Obvious fixes, not taken.**

   1. *Loosen the byte comparison to a tolerance.* It would pass on both hosts and would leave two spellings of one action, which is the defect; a tolerance gate cannot say that the routes are one computation.
   2. *Make the whole-element verbs the ``matmul`` and the block verb a ``matmul`` too.* Refuted for the question of which body to keep: `[M]` the stored W1 records move under a ``matmul`` body, 10 of 336 snapshot arrays and 10 of 147 dual-probe arrays, and under the ``einsum`` none. The ``einsum`` is kept because the records read its bytes.

   **Fix.** Three production commits (the others of the branch are tests, this entry and the regenerated pages).

   - ``bbb443a3c``: one body, ``metric._dense_block_action(matrix, x3)``, the ``einsum`` on ``(lead, K, trail)``, called by ``apply``, ``apply_inverse`` (through ``DenseMetric._leading``, the ``start = 0`` case with ``lead = 1``) and ``apply_block``. A form applied to a whole element and to one positioned block is then one computation.
   - ``9a0ab3e6f`` and ``db9f6e0eb``: the face-independent pair ``(stated, kernel)`` with its one inverse is a private value ``_DenseForm``, computed once at construction (every law that depends on the stated matrix and the kernel alone runs there). ``DenseMetric`` holds ``(form, face)``, ``DenseMetric.of(stated, kernel=..., face=...)`` is the one constructor, and ``flipped()`` is :func:`dataclasses.replace` of the face, so a flip runs the pseudo-inverse 0 times and every face of one stated matrix reads the same two arrays. A subclass stays its class under a flip.

   **Catching tests.** ``tests/gates/numerics/w1/test_dense_form_one_action_body.py``, three functions, each carrying ``@pytest.mark.catches("ERR-129")``. The rows assert structure, which holds on every platform, and never the bytes of one spelling against a stored value.

   - ``test_both_routes_to_the_riesz_image_of_the_unit_are_one_body`` (4 rows): a spy on ``_dense_block_action`` records, for each route, the face array, its bytes, the operand's bytes, shape and strides, and the output; the rows assert that each route reaches the one body exactly once, with the same face buffer (one execution of the pseudo-inverse), the same operand and the same output bytes.
   - ``test_a_flip_reads_the_inverse_the_form_already_holds`` (1 row): a spy on ``_inverse_on_live_block`` counts 1 execution at construction (the positive control) and 0 at ``flipped()``, ``dataclasses.replace`` and the flip of a subclass instance.
   - ``test_the_whole_element_verb_is_the_block_verb_at_start_zero`` (1 row): 120 probes, ``K`` in ``{3, 6, 15}``, trail in ``{1, 4}``, 10 draws, both faces, equal in bytes.

   **Mutations.** `[M]` 2026-12-10, in-process ``-p`` plugins (no tracked file edited), ``python -O -m pytest -p no:cacheprovider --color=no`` over the catcher file and ``tests/gates/numerics/test_unit_chart.py`` together (72 rows; control: 72 passed):

   .. list-table::
      :header-rows: 1
      :widths: 40 20 40

      * - mutation
        - rows red
        - which
      * - ``DenseMetric._leading`` restored to ``m @ x.reshape(dim, -1)``
        - 5 of 72
        - the 4 spy rows and the ``start = 0`` row
      * - ``DenseMetric.flipped`` restored to rebuild from the stated matrix
        - 5 of 72
        - the 4 spy rows and the flip row

   The byte row of ``test_unit_chart.py`` is green under both mutations on macOS (0 of its 66 rows red), which is the finding: on the host where the two spellings differ in the last bits, the byte comparison cannot see either defect, because it was written against fixtures where they agree. The structural row, a spy on the one body, is the platform-independent catcher.

   **Related open issues.** #780 (the other face of a dense form has two content-unequal spellings, ``DualMetric(D)`` from ``HilbertMetric.dual`` and ``D.flipped()`` from ``Factor._face_of``) and #781 (a dense form's whole-element verb reads any array whose size is a multiple of ``K``; the form is never bound to its block shape). Neither is closed by this fix.

   **Lesson.** Byte equality is asserted only between routes that are one body on one array, or against a host-keyed record. A byte row that is green on one BLAS is not evidence that two routes are one computation, because the arithmetic of two spellings can agree on the fixtures and the host it was written against. Where two routes must be one computation, spy on the one body and assert that both reach it with the same operand; the spy reddens on every host.


.. error-entry:: ERR-130
   :title: The SN angular trace carried the counting measure and not the boundary measure the volume measure induces, so the adjoint's trace coordinates carried one extra factor of the face area and the diamond-difference gauge removed a component it should not have, while every physical answer was right and the reciprocity gates agreed with the defect

   **Status:** ✅ **FIXED 2026-12-10**, on the branch ``refactor/ontology-w1-n10c`` (trust ``git`` for merge status; the hashes are those of the branch after its rebase onto ``be795b9a4``, and a later rewrite is re-found by subject). The red gates ``fa0973ba2``; the form carries the face area ``961ad4045``; the leakage is the integral of the oriented current ``841056e0c``; the gauge reads the oriented current ``479acc9e3``; the door ``SNMethodSpace.net_current`` retired ``bac1ae262`` and, on the review, restored as the one keyed door (``79c85507e`` red gate, ``e4e2ed29e``) whose covector is a function of its operator (``353699dde``); the covector is a ``Covector`` ``1e8175855``; each gauge placement reads its own face's measure ``34f75c749``; the hand-oracle gate of the moved composite keys ``5edada9e9``, its partition asserted ``10916ed38``; the battery ``3b01e664a``, with the arms of the gauge's third clause re-read ``942512bec``; the diffusion read of the trace integral tried and withdrawn ``e79535174``. Opened by unit N10c of wave W1. The unit answers #680 and leaves #685 open: the SN side is done and what diffusion still owes is tagged where it is owed.

   **Module:** ``numerics`` (:func:`~orpheus.numerics.trace.trace_space`, which handed ``np.ones`` to the face-summand builder where it now hands ``face.measure``; :func:`~orpheus.numerics.trace.cell_average_net_current` and :func:`~orpheus.numerics.trace.oriented_current_covector`), ``sn`` (``SNSolver._boundary_leakage_rate``, the keyed door ``SNMethodSpace.net_current`` and the loss-kernel gauge).

   **Failure mode:** #6 Convention drift (the trace form counted face cells where the surface integral measures them, while the scalar trace and the leakage already carried the area), hidden by an oracle that restated the convention under test (the reciprocity gates' hand inner product had no area; ``vv-principles`` anti-pattern #7 and X4) and by an instrument inside its own stabiliser (the gauge's displacement is built from the same form as the gauge: Mode 12).

   **The defect.** The trace measure was the counting measure on the face cells and not the boundary measure the volume measure induces. In ``orpheus/numerics/trace.py`` at ``bcc106ff8`` the face-spatial factor of every angular trace summand was the counting form: the metric diagonal of a slot was ``|c| w`` and not ``|c| w A_f``. `[M]` 2026-12-10, over the 25 SN problems of the unit, 64 of 74 angular summands had a face area different from 1 (the other 10 are the slab faces and two faces of one 3-D gauge row); the scalar trace carried the area on 14 of 14 summands. The trace inner product was the sum :math:`\sum |c| w\,\psi\varphi` and not the surface integral it discretizes, and the summation by parts of the diamond-difference loss shows that the surface integral is the pairing in which streaming is skew up to the boundary (:ref:`spaces-trace-area-sbp`). Two consequences.

   - The adjoint is derived as ``sharp o dual o flat`` of the bound spaces, so it is correct for whatever form the space carries; the form changed what it meant. With the counting form the adjoint solve's trace coordinates were ``A_f`` times the corrected ones, one extra factor, and the diamond-difference gauge built on the same form weighted its overlap with the sawtooth by it; the gauged members of a singular loss moved when the form was corrected (:ref:`spaces-trace-area-movement`, and the readings below).
   - The balance weights of the gauge (``_trace_flux_weights``) were a hand current with the area read from the mesh edges and, in 1-D curvilinear geometry, area 1: on the four curvilinear 1-D fixtures read for the unit (harness sphere and cylinder, keff sphere and cylinder) they missed the oriented current by the relative amounts 44.4, 10.9, 200 and 36.7, which are ``A_f - 1`` for ``A_f`` = 45.36, 11.94, 201.06 and 37.70. The kernel dimension of those four is 0, so no answer reached the error.

   **How it hid.** The leakage multiplied the area by hand (``net_current * FaceSpec.measure``), so keff and every leakage were right: `[M]` keff (8), the scalar flux (8) and the leakage (109 calls) of the 8 leaking problems are byte-equal to the base, 125 of 125 readings. The reciprocity gates' hand ``g_inner`` had no area, so it agreed with the area-free form: `[M]` the area-free oracle read, against the area-carrying form, a reciprocity defect of 2.1e-1 (sphere), 4.1e-2 (cylinder), 1.3e-2 (2-D box), 1.0 (linear-discontinuous 2-D box) and 1.0e-1 (product quadrature 4x4 reflective), and the gates, which used that oracle against the counting form, were green. The gauge's displacement on the adjoint was blind to the form: the gauge and its covector are built from the same form, so the exit report's own displacement cannot see which form is right, and the independent reading (the dense left kernel, row S15f) read 2.19e-2 on the counting form on a graded box and at most 1e-14 on the area form. A correction of the gauged member cannot rest on reciprocity alone, which any consistent form closes.

   **The evidence that the new form is the right one, and not merely a consistent one.** Reciprocity of the two returned members (row S15d), plus two witnesses that need no solve. Each number is a reading on the named fixture.

   - *Reciprocity* (row S15d, six rows, :math:`c=0.9`): the adjoint member equals ``S P x_fw``, ``P`` the ordinate reversal and ``S`` equal to 1 on the bulk and ``-sigma`` on the trace. `[M]` on the prototype stack of the build record the area-carrying form read at most 1.7e-13 on 6 of 6 rows and the counting form 0.66 to 0.86 (graded rows 1.3e-3 to 1.1e-2 even after the area was undone by hand). It is a statement about two returned members and cannot say which of two reciprocal members is the gauge's.
   - *The conservation covector* (row C13, no solve, no gauge, no reciprocity): the hand covector ``w = [V w ; -sigma |c| w A_f]`` annihilates the dense loss. `[M]` 2026-12-10 at the unit tip, the gate's own helpers, normalisation :math:`\|w^{\mathsf T}A\|/(\|w\|\,\|A\|_2)`, closed ``(3,4)`` boxes at ``c = 1``: with the area 3.1e-17 (uniform, LS2), 2.8e-17 (graded 1.5, LS2), 8.9e-18 (graded 2.0, LS2) and 2.4e-17 (graded 1.5, LS4); without it 6.5e-2, 4.7e-2, 3.3e-2 and 4.3e-2; three 3-D boxes (``(2,3,4)`` graded 1.5 LS2, ``(3,2,2)`` graded 2.0 LS4, ``(2,3,4)`` uniform LS2) 2.7e-17, 1.6e-17 and 2.6e-17 with the area. The second leg: the trace metric diagonal equals :math:`|w_{\rm trace}|` bytewise on those seven boxes; at the unit's base ``bcc106ff8`` it missed by a maximum absolute difference of 1.33, 0.95, 0.81 and 0.95 on the four ``(3,4)`` rows. The covector is metric-free, so it reads identically on both trees; it witnesses the trace form the operator's own balance induces and does not say which gauged member is right.
   - *The operator-level reversal identity* (row C14, no solve, no inverse, no gauge): ``A^H T = T' A`` with ``T`` equal to ``P`` on the bulk and ``-sigma P`` on the trace (the unknowns) and ``T'`` equal to ``P`` on the bulk and ``+sigma P`` on the trace (the equations). `[M]` 2026-12-10 at the unit tip, graded 1.5 LS2 box, ``c = 0.9``, normalisation :math:`\|A^HT-T'A\|_F/\|A\|_F`: 1.4e-16 for ``T' = +sigma P`` and 0.41, 0.15 and 0.44 for ``+P``, ``-P`` and ``-sigma P``; at the unit's base all four read 0.74 to 0.81. The gate bound is 64 eps. The normalisation of C13 is the spectral norm of ``A``, and the readings above are the gate's.

   The correction of the gauged member rests on all three: reciprocity, the conservation covector and the reversal identity. The unit's base is ``bcc106ff8``; the tree before unit N10 began is ``1f6d87214``, the tip of unit N09's record, and the trace form is the counting form on both (``trace_space`` hands ``np.ones`` to the face-summand builder).

   **What moved: readings on named fixtures.** The movement of the gauged forward member is a reading on a fixture and carries no bound. Fixture: forward fixed-source solve on the ``(3,4)`` LS2 mirror box (cell extents ``(1,2)``, 1 group, all four walls reflective, ``inner_tol`` 1e-13), a balanced isotropic random source (``default_rng(5)``, with its volume-weighted mean removed at ``c = 1``), the cell widths graded by a stretch factor, base ``bcc106ff8`` against the unit's tip before the amendment-2 commits (those commits leave the form, the loss and the gauge's balance weights unchanged: the 50 weight captures are byte-equal), one solve per row. `[M]` 2026-12-10, the quality review's three scripts (untracked) re-run at that tip:

   .. list-table::
      :header-rows: 1
      :widths: 28 12 12 12 12 12 12

      * - reading
        - c = 1, uniform
        - c = 1, stretch 1.5
        - c = 1, stretch 2.0
        - c = 0.9, uniform
        - c = 0.9, stretch 1.5
        - c = 0.9, stretch 2.0
      * - bulk, max move over max bulk
        - 1.49e-2
        - 7.0e-2
        - 1.29e-1
        - byte-equal
        - byte-equal
        - byte-equal
      * - whole vector, norm of the move over norm of the base
        - 2.7e-2
        - 1.16e-1
        - 2.07e-1
        - 1.2e-16
        - 2.8e-5
        - 3.4e-5
      * - residual of the move after projection on the dense right kernel
        - 1.7e-14
        - 1.9e-14
        - 3.3e-14
        - rounding
        - 2.5e-12
        - 1.6e-12
      * - relative move of ``A x``
        - 1.3e-15
        - 1.3e-15
        - 2.1e-15
        - 7.1e-15
        - 8.6e-15
        - 1.1e-14

   The dense loss is byte-equal across the two trees on 6 of 6 fixtures. At ``c = 0.9`` the whole-vector figure normalised by the maximum norm reads 5.4e-5 and 7.2e-5 (the review's figures), and by the trace alone 3.8e-5 and 4.6e-5: three normalisations of one move.

   **The mechanism.** At ``c = 1`` the fixed-source solution of a closed pure scatterer is defined up to the kernel of the loss. The exit gauge returns the representative orthogonal to the kernel in the metric of the space. The metric was wrong on the trace, so the representative changes while every quantity the posing fixes (``A x``, the balance, keff, the leakage) does not. `[M]` the move at ``c = 1`` is a uniform additive constant to 1.9e-14 relative on the uniform mesh and to 4.7e-3 and 3.5e-3 on the two graded ones (the vector of ones is in the kernel), the rest being the diamond-difference sawtooth; at ``c = 0.9`` the bulk is byte-equal and the trace move lies inside the 2-dimensional sawtooth kernel of the all-reflective diamond-difference box. The size of the change grew with the mesh grading on 3 of 3 readings at ``c = 1`` (the face areas differ more across a graded face); three stretches are not a law.

   **Obvious fixes, not taken.**

   1. *Put the area in the hand reverse sweeps as a conjugation* ``D A^T D^-1``. It closes reciprocity at 1.3e-16 and breaks the plain dot-test of the hand transpose (1e-16 to 8e-2 .. 1.0): the hand "transpose" stops being a transpose, which the adjoint doctrine refuses (:ref:`spaces-trace-area-never-a-leg`).
   2. *Spell the leakage as a* ``DualPairing`` *on the face flux and the sign.* A pairing on one label is a scalar and cannot replace the net-current function; by Fubini the composition of the function and the integral of its codomain equals the pairing, so the leakage is the composition and the construction pin of ``test_pairing_sites`` stays at 2.
   3. *Retire the keyed door* ``SNMethodSpace.net_current`` *because no caller used it.* The unit did, and the elegance review found that each consumer then built its own pair of a summand and a half-range: `[M]` 218 of 218 pairs of the summand of one face with the half-range of another were accepted by the numerics functions and gave a wrong covector (the elegance review's probe; the checker's verification run re-ran it at the tip, 218 of 218 again). The door is restored, keyed by the face alone (:ref:`spaces-trace-area-door`).
   4. *A second keyed door for the covector.* The covector is a function of the first door's operator (``oriented_current_covector(N)``, which reads no face, summand or half-range), so it has no pair to mismatch: `[M]` the operator's domain is the face's summand on 74 of 74 faces and the covector read off the door's operator is the gauge's trace half bytewise on 74 of 74.

   **Fix.** ``trace_space`` hands ``face.measure`` to the builder. The leakage is ``codomain.integral.evaluate(current(flux))`` with ``current = SNMethodSpace.net_current(face)``: the one keyed door, which makes the pair of the face's own summand and half-range, reads :func:`~orpheus.numerics.trace.cell_average_net_current`, and admits the operand through the domain of that summand (a block of another face is refused). The gauge's trace weights are minus ``oriented_current_covector(method.net_current(face))``, a :class:`~orpheus.numerics.space.Covector` on the summand's dual that is a function of the operator alone. ``require_cell_average_face`` is called at one site, ``cell_average_net_current``: the one refusal of a face-moment tail (:ref:`spaces-trace-area-boundary`). The leakage and the covector are two summation orders of one operator and agree to 1.5e-15 (row C12 holds them by the bound ``2 gamma_(n+2) sum|terms|``); they are not one body, and the leakage keeps its own order so that no leakage byte moves. The three stored records were re-taken on the macOS arm64 Accelerate host (trace 827 of 1781 arrays, composite 345 of 1195, snapshots 36 of 336; the slab and diffusion arrays move 0). `[M]` the gate ``test_composite_record_hand_oracle.py`` asserts the partition of the 345 moved composite keys into four classes, each with its control (the same statement with the counting-form diagonal, or the ratio 1 only, holds on none of the class's keys): 120 are held by the hand diagonal (the metric diagonal and the chart applications of ``full_field_space``, 90, and of the box ``system.space``, 30; ``4 eps``, the hand built from the raw edges, the quadrature and the cell volumes, never from production); 93 are held by hand statements of the same diagonal (the two-column payload charts 48, the inner products and norms 36, the timed frames 9); 114 rest on the base record times an independent hand area (the lifted full field, 30, and the curvilinear System B's diagonal-linear keys, 84: the ratio of the tip's array to the base's is, element by element, 1 or a hand face area or its reciprocal, to ``8 eps``), which is a statement of the change and weaker than the two above, since it reads the base's production values; and 18 are regression only (System B's scalar reductions on the curvilinear fixtures, where the record's own diagonal has the ray blocks' size and no hand diagonal applies; they are named key by key in ``composite_partition/regression_only.txt``). The six carry rows of the gauge are held by a live dense-kernel oracle, not by a stored value.

   **Catching tests.** Each carries ``@pytest.mark.catches("ERR-130")``; 13 functions in 6 files.

   - ``tests/gates/cross_method/w1/test_trace_area.py::test_the_trace_form_carries_the_area``: the metric diagonal of every angular summand equals the hand ``(|c| w) * g_face_area`` bytewise (64 of 74 summands differ at the base).
   - ``tests/gates/cross_method/w1/test_trace_metric_bytes.py::test_the_flat_weight_of_each_face_slot_is_the_cosine_weighted_form_with_the_angular_slot_leading``: the flat weight of each face slot, 10 rows.
   - ``tests/gates/cross_method/w1/test_trace_area.py::test_the_loss_conserves_through_the_trace_form``: row C13, four rows; no solve, no gauge.
   - ``tests/gates/cross_method/w1/test_trace_area.py::test_the_adjoint_reverses_the_operator``: row C14; no solve, no inverse, no gauge.
   - ``tests/gates/sn/solve/test_fredholm_verdict.py::test_S15d_the_gauged_members_reverse_each_other``: the reciprocity of the two returned members, six rows; at most 1.7e-13 on the prototype stack against 0.66 to 0.86 at the base.
   - The reciprocity rows whose hand oracle now carries the area (``g_inner`` times ``g_face_area``): in ``tests/gates/sn/operators/test_g_adjoint_reciprocity.py`` ``test_g_adjoint_reciprocity_full_block``, ``test_full_loss_g_adjoint_reciprocity``, ``test_full_loss_reciprocity_per_group_one_hot`` and ``test_full_field_space_metric_matches_independent_reference``; in ``tests/gates/sn/architecture/test_monomorphic_leaves.py`` ``test_hilbert_adjoint_reciprocity``, ``test_each_riesz_leg_is_individually_load_bearing`` and ``test_reciprocity_metric_is_load_bearing``; and ``tests/gates/sn/solve/test_sn_adjoint_certification.py::TestP14SphereAdjointVector::test_coupled_defining_law_residual``. With that oracle at the base, 34 of these rows were red.

   Other gates of the unit hold the leakage, the keyed doors and the declared edge and carry no ``catches`` marker for this entry: ``test_leakage_pairing.py`` (C3, C4, C10, C11), ``test_trace_door.py`` (D1 to D6) and the rows C2, C5, C6, C7, C9 and C12 of ``test_trace_area.py``. `[M]` 2026-12-10, at the unit tip before the amendment-2 commits, with the counting form in ``_face_summand`` the 13 catcher functions read 76 of 150 rows red (form 21, metric bytes 10, C13 4, C14 1, S15d 6, ``test_g_adjoint_reciprocity`` 22, ``test_monomorphic_leaves`` 11, the P14 certification row 1), and each of the 13 has at least one red row.

   **Mutations.** `[M]` 2026-12-10, an in-process plugin (no tracked file edited), ``python -O -m pytest -p no:cacheprovider --color=no``, one run per arm with a junit file, each failing row classed by its failure: *red* is an assertion that fails, *crash* is an exception that is not an assertion. A crash is not a reading, because the row never reached its assertion, and no crash is counted below as a red. The arms were re-run at the tip of the unit's second amendment and read again by ``classify.py`` over the junit files for this entry. Three row sets: the form set (``test_trace_area.py``, ``test_trace_door.py``, ``test_leakage_pairing.py``, ``test_trace_metric_bytes.py``: 216 rows, control 216 passed), the door set (the first three files and ``test_loss_kernel_gauge.py``: 283 rows, control 283 passed) and the gauge set (rows S15d to S15g of ``test_fredholm_verdict.py``: 13 rows, control 13 passed).

   .. list-table::
      :header-rows: 1
      :widths: 30 12 12 46

      * - arm (row set)
        - red
        - crash
        - what it reddens, and what it does not
      * - ``ones``, the counting form in ``_face_summand`` (form set)
        - 77 of 216
        - 0
        - the trace form 21, the balance weights 21, the metric bytes 10, C13 4, C14 1, the leakage 7, the balance 3, the sign function 5, the vacuum leakage 3, C5 2
      * - ``sq``, the double count ``A_f**2`` (form set)
        - 75 of 216
        - 0
        - the same rows as ``ones`` except C5's two
      * - ``neg``, the oriented current negated at the door (door set)
        - 2 of 283
        - 77
        - the 77 are ``RuntimeError``: the solve refuses a negated leakage at its scale bridge before the leakage rows assert, so they read nothing. The 2 reds are D2 (the door is the face's own pair) and D4 (the covector). No leakage row is red by assertion under this arm
      * - ``outonly`` (keep the outgoing half of the sign) and ``abs`` (its absolute value), at the door (door set)
        - 66 of 283 each
        - 0
        - the leakage 8 (C3) and the sign function 5 (C11), the balance weights 25 (C9), the three spellings 25 (C12), D2 1, and C7 and D5 (the arm's door spells the current without the refusal, so these two redden for a reason that is not the sign). The vacuum-sphere rows stay green by design: a vacuum face has no inflow
      * - ``strip``, the operand reduced to its values (door set)
        - 57 of 283
        - 0
        - C6's 56 swap rows and D2
      * - ``noguard``, ``require_cell_average_face`` made a no-op (door set)
        - 2 of 283
        - 0
        - C7 and D5, the two rows that pin the refusal
      * - ``gsign``, the sign of the gauge's trace half dropped (door set)
        - 50 of 283
        - 0
        - C9 25 and C12 25: the gauge's trace weights against the hand form
      * - ``astdel_cov`` and ``astmove_cov``, the refusal deleted from the covector path, or moved after the current (the 3 refusal rows)
        - 2 and 1 of 3
        - 0
        - the order of the refusal (C7) and D3
      * - ``astarea_gs``, ``astblockspace``, ``astpairing`` (the one ``ast`` row of C6: control 1 passed)
        - 1 of 1 each
        - 0
        - a ``face_measures`` name, a ``block.space`` read, a ``DualPairing`` name in the leakage
      * - ``gauge_off`` (gauge set)
        - 8 of 13
        - 0
        - S15d 6 (the trace sum) and S15e 2, at clause (ii) (the exit report is ``NotApplicable``, so clause (iii) is not reached)
      * - ``fwdproj``, the posing's kernel replaced by its adjoint (gauge set)
        - 8 of 13
        - 0
        - S15d 6 and S15e 2, at clause (i) only (the residual reads 0.13 and 0.064 against ``10 tau``; (ii) and (iii) are not reached)
      * - ``reflect``, the gauge returns ``x_g + (x_g - x)``, built through the flat chart (gauge set)
        - 8 of 13
        - 0
        - S15d 6 and S15e 2, at clause (iii) alone: ``|w x|`` reads 1.0e-2 and 1.5e-2 against bounds of 2.5e-9 and 1.8e-9, and clauses (i) and (ii) pass. S15f and S15g stay green, as designed (a form witness and a planted witness). ``reflect`` is the only arm with a tooth at clause (iii)

   The checker's verification runs ran ``reflect`` independently on rows S15d to S15g (7 rows): 2 red, both S15e at clause (iii), control 7 passed. The leakage-local sign arms ``outonly`` and ``abs`` are arms of the door and so redden the covector rows too; no arm negates the leakage alone and reaches an assertion, since ``neg`` crashes the solve. The arms ``astarea`` (a ``read_text`` of the source, which cannot match ``inspect.getsource``), ``astdel_leak`` and ``astmove_leak`` (the call they target no longer exists in the solver), and the global ``outonly``, ``abs`` and ``gsign`` (patched on ``HalfRange.sign`` itself, which the quadrature's mirror-deck certificate refuses at collection with ``BoundaryRefused``, so they read nothing) are retired.

   **Related open issues.** #685 (stays open: the face area is read once from the SN trace form and the SN leakage is its integral; what diffusion still owes is tagged ``ELEGANCE-DEBT[face-area] #685`` on ``LeakageOperator._areas``: three hand products of the area, the interior faces that have no typed face space, and the side test ``label.endpoint == "min"``. A read of the boundary slots' areas from the scalar trace form's integral was made and withdrawn, because the boundary areas already equal that integral byte for byte, 12 of 12 arrays on 6 fixtures, so the read retired no product and added a guard), #680 (answered by this unit, closed on merge), #782 (the trace coordinate of the G-adjoint member lies outside the positive cone on the outgoing slots; the cone predicate on adjoint traces and the step of the #636 proof that reads it), #783 (a dual arrow refuses the covector of its own codomain) and #779 (the adjoint stopping tests read unweighted Euclidean norms of packed coordinates).

   **Lesson.** A hand oracle that restates the convention of the code under test agrees with the defect. Where two members are reciprocal, reciprocity cannot say which is the gauge's: pair it with statements that need no solve (the conservation covector of the loss, the operator-level reversal identity), and build the oracle's area from the raw edges and the coordinate system, never from the object under test. A correction that moves a gauged member is recorded as the readings on named fixtures with their mechanism, and never as a range: the representative the gauge returns depends on the metric, and the size of the change depends on the mesh.


.. error-entry:: ERR-131
   :title: A completion re-declared a formed axis from its shape alone, so it lost the index set the axis counted, the carrier the completion kept minted a flux its own door refuses, and the completions of two different rules were one space, while the canonical -O suite read green because it strips the doors

   **Status:** ✅ **FIXED 2026-12-14**, on the branch ``refactor/ontology-w1-794`` (unit N12 of wave 1 of the ontology chart; in development when this was written: trust ``git`` for merge status, and re-find a rewritten hash by commit subject). The gates were written red before the build (``4ed251e14``, ``29981e41a``); the axis stores one index set with its form and a completion goes through ``Axis.with_form`` (``e7e55c438``); the one door law (``2d820d2dc``). The defect was found by the opening of the unit (the probes ``m2_draft_base`` and ``m2_p6``), not by a solve.

   **Module:** ``numerics`` (``orpheus.numerics.space._counting_factor``, the slot map behind ``counting()``, ``euclidean()`` and ``completed(on=)``; :meth:`Axis.with_form <orpheus.numerics.axis.Axis.with_form>`; the four door predicates of :mod:`orpheus.numerics.trace`), ``transport`` (the role classes that read the doors, ``orpheus/transport/fields/_bases.py``).

   **Failure mode:** outside the numbered substitution modes: a map that is documented to change one part of a value (the form) rebuilt the value from a coarser description of it (its shape) and so changed the parts it was not meant to touch (the nodes, the support, the kind, the layout); hidden by an instrument that could not change its reading in the canonical invocation (``instrument-doctrine`` X1): the guards that would have refused the result are ``if __debug__:`` blocks, and the canonical suite runs under ``python -O``.

   **The defect.** The completion of a space (``counting()``, ``euclidean()``, ``completed(on=)``, :ref:`spaces-completion`) replaces the form of a slot by the counting form. For a formed axis the replacement declared a new axis of the counting form over the old axis's shape, a nodal axis with no atoms, no support and no layout. Two things followed.

   - The completion lost the index set. `[M]` ``scratch/ontology/w1/open/794/m2_draft_base.out`` at the base of the unit (``fa3add5ba``, the probe run as ``test_a_completion_keeps_the_node_set``): 112 of the 158 axes of the 13 production spaces and the restricted tiers of the 25 angular face sums lost their node set or kept a measure under ``counting()``; and two spaces over the polar Gauss-Legendre rule about :math:`x` and about :math:`z` (equal nodes and weights, two orbit spaces) were two spaces while ``counting(S_x) == counting(S_z)`` held (``test_counting_does_not_forget_which_nodes_it_counts``).
   - The carrier a completion keeps (:ref:`spaces-completion`) was minted over the lossy axes, so a flux built on a completed trace was refused by the door of its own role class: `[M]` the one door law's gate at the base, ``test_the_one_door_law_on_the_twenty_cells_and_the_twenty_first``, read 7 of 20 cells disagreeing with the law (the angular ``dual``, ``counting`` and ``functions``, and the radial interior and boundary ``dual`` and ``functions``) and the twenty-first cell (the scalar class offered the two-ordinate angular face trace) admitting (:ref:`the one door law <bc-one-door-law>`).

   **How it hid.** No production solve calls ``counting()``, so no answer moved. The doors that refuse the lossy result are ``if __debug__:`` blocks, and the canonical invocation is ``python -O``, which strips them: `[M]` ``scratch/ontology/w1/open/794/m2_ci_plain_4.log``, the four CI gate lists (143 files) run under the PLAIN interpreter at the base read 9 failed and 1652 passed, while the same files under ``-O`` read green, and no CI job ran the plain interpreter at the time (the ``gates-plain`` job was added with the unit). The rows that would have caught it by value, without a door, did not exist.

   **The fix.** The axis stores one index set with a form, and a completion is the verb that changes the form alone: ``Axis.with_form(form)`` builds the same index set under the new form (:ref:`spaces-axis-completion`). `[M]` ``tests/gates/numerics/w1/test_axis_index_set.py::test_a_completion_keeps_the_index_set`` reads the 158 axes and a modal head after the fix: the completion's index set is the original's (the same object for a points axis), its form is the counting form, its stored object is a new object that holds no exactness claim and no invariance group, and the live dimension of a face factor is :math:`n - |K|` where a cosine is zero (73 of 163 (rule, face) pairs) and :math:`n` after the completion, and :math:`n` before and after where none is (90 of 163).

   **Catching tests.** The value rows G2 (``test_a_completion_keeps_the_index_set``) and G4 (``test_counting_does_not_forget_which_nodes_it_counts``) of ``tests/gates/numerics/w1/test_axis_index_set.py`` assert by value, so they are red under ``-O`` at the base; G6 (``tests/gates/cross_method/w1/test_one_door_law.py::test_the_one_door_law_on_the_twenty_cells_and_the_twenty_first``) reads the doors in a plain child interpreter, so it is red from the canonical ``-O`` invocation too. Mutation, `[M]` re-run on a copy of the amended tree (N12 amendment, 2026-12-14): ``_counting_factor`` re-declaring the counting axis from the label and the shape alone (``Axis.on_finite_set(label, shape, counting)``), which is the defect itself; the three tests carry ``@pytest.mark.catches("ERR-131")`` because each reddens under it, with ``python -O -m pytest``. G2 reads "117 of 158 axes lose their index set or keep a measure under counting()" (158 of 158 points axes do not keep the index-set object) and the modal head's counting axis is ``NODAL`` with no layout; G4 reads "counting(S_x) == counting(S_z): the completion forgot the nodes"; G6 reads 2 of 20 cells disagreeing with the law (the angular and the scalar ``counting`` cells). The counts differ from the base's (112 of 158 and 7 of 20) because the base's re-declaration also differed in the form it chose; the defect class is the same, and each test reddens.

   **What the door decides, and what it does not (the N12 amendment).** The one door law reads content. The angular door (:func:`~orpheus.numerics.trace.is_angular_trace`) decides that the legs are on a direction set, share one point set, and are the face forms of one rule (the form of a leg vanishes where the cosine of its key's normal does, and :math:`f/|c|` is one vector across legs); `[M]` it refuses a leg weighted by the bulk weights beside an honest leg, a leg keyed by another face, and a sum of two rules, in 10 of 10 spellings, in the plain interpreter and under ``-O`` (``tests/gates/cross_method/w1/test_angular_door_misuse.py``; all 10 were admitted at the first build of the unit, the review's probes ``p6`` and ``p13``). It does not decide, and cannot, a sum all of whose legs carry the same form on a rule with no zero cosine: by content that sum is the face trace of the rule with the weights :math:`f/|c|`, equal to it, hash-equal and with one digest (``test_the_all_bulk_sum_is_the_honest_trace_of_the_rescaled_rule``), so a door that refused it would answer one object differently under two descriptions. `[M]` Over the 25 angular sums, one bulk-weighted leg is refused on 66 of 74 legs (the 8 admitted are the sums with a single leg) and every leg bulk-weighted is admitted on 16 of 25. The role class that calls the predicate is an ``if __debug__:`` block, so it refuses in the plain interpreter only (:ref:`the one door law <bc-one-door-law>`).

   **Lesson.** A map that is specified to change one part of a value is a function of that value, never of a description of it: rebuilding from the shape is a different function that agrees on every fixture whose other parts are the default. Two instruments missed the defect for the same reason, and both were instruments that could not change their reading under the invocation that runs: a guard under ``if __debug__:`` is read only by a run that keeps assertions, so the gate that reads it runs a plain child interpreter, and a value row beside it does not need the guard at all. Spell the completion as the verb of one part (``with_form``) and the other parts cannot be lost.

.. error-entry:: ERR-132
   :title: linear_part of a named point group returned the group itself, so the linear part of a group with translations kept its translations, and a name built from it recursed without end

   **Status:** ✅ **FIXED 2026-12-16**, on the branch ``refactor/ontology-w6-u3a`` (unit U3a of wave C1 of the geometry chapter of the ontology chart; in development when this was written: trust ``git`` for merge status, and re-find a rewritten hash by commit subject). The defect was found by the name of a group with translations, which asks the linear part, not by a solve.

   **Module:** ``geometry`` (:meth:`Realization.linear_part <orpheus.geometry.symmetry.Realization.linear_part>`, the arm for a group whose finite part is a ``NamedPointGroup``).

   **Failure mode:** outside the numbered substitution modes: a verb whose documented answer is a different object (the group of linear parts, with no translation) answered the receiver itself on one arm, so the answer kept exactly the part the verb exists to drop.

   **The defect.** ``linear_part`` is documented to return the group of linear parts of :math:`1 \to T \to G \to P \to 1`, a group with no translation, no lattice and no shift. On the arm for a finite part that is a named point group (:math:`C_n`, :math:`D_{nh}`, :math:`I_h`) it returned ``self``. `[M]` at the base of the unit, for :math:`C_3` about :math:`z` with the translations along :math:`z`: ``linear_part().component.translations.axes`` is ``(2,)`` and ``linear_part() == g`` is ``True``, against the docstring. Nothing read the wrong answer at the base, because no name asked it; the name of a group with translations is ``T_<axes>:<name of its linear part>``, so the new name verb recursed without end on this group (``RecursionError``, measured before the fix).

   **How it hid.** The groups that reach ``linear_part`` in production are the six rows of the catalogue and the finite groups, none of which has both a translation and a named-point-group finite part, so the arm was reached only with an empty translation set, where ``self`` is the right answer. No fixture built :math:`C_n` with a translation.

   **The fix.** The arm builds the group of its rotation part (a pitch set to 0), its finite part and the empty lattice, with no translation: ``Realization(IdentityComponent(CoordinateSubspace(d, ()), rotation), self.finite, Lattice(CoordinateSubspace(d, ()), ()))``.

   **Catching tests.** ``tests/gates/geometry/test_group_encoding.py::test_the_linear_part_of_a_cyclic_group_with_a_translation_drops_the_translation`` and ``::test_a_cyclic_group_with_a_translation_is_named_by_its_translation_and_its_linear_part``, both carrying ``@pytest.mark.catches("ERR-132")``. Mutation, `[M]` 2026-12-16, in process (``Realization.linear_part`` replaced by ``lambda self: self``, plain interpreter): the first reads ``AssertionError`` (the linear part is not :math:`C_3`), the second ``RecursionError``; the same two mutations under the targeted tests are green at the commit before the gate was added, 0 reds in 1825 rows of the geometry, values and group files.

   **Lesson.** A verb that is defined as dropping a part is gated on a receiver that HAS the part: a gate on the receivers a verb is reached with in production cannot tell "drops it" from "returns self" when none of them has it. The new name verb made the arm reachable; the fixture that reaches it is the group with the part to drop.

.. error-entry:: ERR-133
   :title: The band of a stored cell measure was read in the unit of a signed number at the cell's right edge, so every positive measure was admitted on a cell with a negative right edge and a legal cell ending at 0 was refused

   **Status:** ✅ **FIXED 2026-12-19**, on the branch ``refactor/ontology-w6-u9a`` (unit U9a of wave G of the ontology chart; in development when this was written: trust ``git`` for merge status, and re-find a rewritten hash by commit subject). The gates were written red before the fix; the one function ``_measure_band`` states the band for ``Mesh1D`` and ``StructuredMesh`` (:ref:`the unit of the band <mesh-contract-band-unit>`). The defect was found by the quality review of the structured mesh, which read the band on a slab that crosses the origin, not by a solve.

   **Module:** ``mesh`` (``orpheus.mesh.structured``: the constructor check of ``Mesh1D.volumes`` and of ``StructuredMesh.measures``).

   **Failure mode:** outside the numbered substitution modes: a tolerance expressed in ulp took its unit from a quantity that is not the scale of the compared one (a signed edge), so the tolerance collapsed to nothing at 0 and changed sign below it.

   **The defect.** The constructor compares a stored measure with the integrated one of its cell in units of ``np.spacing(c T(r_{j+1}))``, the spacing of the cell's right edge. The spacing of a negative number is negative, so the deviation was non-positive and every positive measure sat inside the band, and the spacing of 0 is :math:`5\cdot 10^{-324}`, so a stored equal share one ulp off was a gap of :math:`10^{300}` units.

   - `[M]` the slab :math:`[-2, -1]` in 4 cells with measures 100 times their widths was admitted by ``Mesh1D`` (the total volume 100 over a box of length 1), and a centred plane box :math:`[-0.63, 0.63]^2` with one measure of 5.0 where the width is 0.42 was admitted by ``StructuredMesh`` (``scratch/ontology/w6/open/U9/build_a/qa/p7_negative_band.out``).
   - `[M]` the slab :math:`[-3, 3]` in 10 equal cells, as the interval rule stores them, was refused at the cell :math:`[-0.6, 0]` (``p6_negative_slab.out``).

   **How it hid.** The band was written for radii :math:`r \ge 0` and slabs that start at 0: the populations that measured it (about 46 000 equal-volume partitions, the 960 meshes of the mesher) hold no negative edge, and the exclusion was not stated. The one-dimensional mesh carried the line for as long as no mesh was centred on the origin.

   **The fix.** One function, ``_measure_band(edges, exponent, constant)``, returns the unit per cell and the band :math:`2p + 5`. The unit is the ulp at the scale of the compared quantity, which depends on the axis. On a radial axis (a half line, an edge never negative) the edges carry their rounding at their own magnitude, so the unit is the spacing of :math:`c T(r_{j+1})`, unchanged (`[M]` 640 of 640 curved meshes of the 960 have the unit bitwise as before). On a translation axis the edges are placed affinely in the interval, so an edge's error is at the magnitude of the interval's ends whatever the edge's own size: the unit is the spacing of :math:`c \max(|T(r_0)|, |T(r_N)|)`. `[M]` Over 300 slabs (wholly negative, across zero, centred) of up to 2000 cells in four rules the largest stored-to-integrated gap in that unit is 3.5 (band 7); over positive slabs 2.24; over :math:`[10^6, 10^6 + 1]` and its mirror 0.92 (``band_axis_probe.py``). A slab's unit is looser than the cell's own edge: `[M]` over the 3671 cells of the 960 the factor has a median of 2 and a largest value of 32, which is the largest measured and not a bound (a slab that starts at 0 has a cell edge next to 0 whose own spacing is arbitrarily small). The admitted case: the cell :math:`[0, 10^{-14}]` of the slab :math:`[0, 20]` holds a stored measure 1.5 times its width, because the band is 7 ulp of the end 20 in absolute terms; the relative error admitted is :math:`7\,\mathrm{spacing}(\max|r|)/w`. The band itself, :math:`2p + 5`, is unchanged.

   **Catching tests.** ``tests/gates/mesh/test_structured_mesh.py::test_a_wrong_measure_on_a_wholly_negative_slab_refuses_on_both_classes``, ``::test_a_legal_equal_volume_slab_across_zero_builds_on_both_classes``, ``::test_a_wrong_measure_on_a_box_centred_on_the_origin_refuses_and_the_right_ones_build``, ``::test_the_band_on_a_translated_slab_is_two_p_plus_five_ulp_of_the_ends_magnitude_and_is_two_edged`` and ``::test_the_band_has_one_function_that_both_classes_call``, each carrying ``@pytest.mark.catches("ERR-133")``. Mutation: the unit read at the cell's own right edge (the line as it was) reddens the four value rows under both interpreters; the one-function row reddens when a second function states the band.

   **Lesson.** A tolerance in ulp is stated at the scale of the quantity it compares, and a gate for it holds a population that crosses 0 and goes negative: the unit of a signed number is signed, and the unit at 0 is the smallest denormal. A band measured on the producers' own outputs says nothing about the inputs the producers do not make.

.. error-entry:: ERR-134
   :title: An identification restricted to the empty set at a space holding only some of its labels, so the descent law of a coupled grid proved a descent on an operator that leaks and the door posed a wrong adjoint

   **Status:** ✅ **FIXED 2026-12-24**, on the branch ``refactor/ontology-w2a-a5b`` (unit A5b of wave 2 of the ontology chart, before its merge; trust ``git`` for merge status, and re-find a rewritten hash by commit subject). The defect was found by the quality review of the unit, not by a solve.

   **Module:** ``numerics`` (:meth:`LabelIdentification.kernel_basis <orpheus.numerics.identification.LabelIdentification>`, read by the descent verdict and by the descent law of a coupled grid at its summands).

   **Failure mode:** outside the numbered substitution modes: a predicate that answers "does the whole identification apply at this space" was read as "which part of it lives at this space", so the absent part and the empty part gave one answer, the empty kernel, and an empty kernel is a proof.

   **The defect.** A label identification over ``{alpha, beta}`` met a space holding only ``alpha`` as not meeting it, and returned an empty kernel. A grid's law asks each block for a proof at the grid's summands, and a block whose domain has an empty kernel descends with no further question. `[M]` on the three coupled toy grids of ``tests/gates/numerics/test_coupled_operator.py`` with one zero weight in each summand, under ``{alpha, beta}``: 3 of 3 patterns read ``DESCENDS`` by law while the exact image leaves the codomain's kernel, the door posed the adjoint, and the adjoint identity missed by 0.82 relative (the review's probe ``q7``). The same early return was read by the dead-coordinate fact of the gather's law.

   **How it hid.** Every production solve takes the adjoint under the whole identification, where the two questions have one answer; the gates read partial label sets on operators of one space, never on a direct sum whose summands hold the labels severally.

   **The fix.** One member, ``Identification.labels_held(space)``, states the restriction, and the kernel and the dead coordinates read it; ``meets`` keeps its own question. At a space that holds no label of the set the kernel is empty.

   **What the fix does not do.** It withdraws the false proof; the refusal of the witness grids is the exact test's. As first built, the toy members carried no ``space``, so their images could not be read: the verdict
   was ``UNDECIDED``, which the door admits by design, and the arrow it built missed the adjoint identity of :math:`A` by 0.82, being the adjoint of :math:`P_W A P_V` (:ref:`operator-adjoint-descent`). With the
   ``space`` every production member has, the grids read ``LEAKS`` and are refused, 6 of 6 (3 patterns, 2 identifications). An operator that cannot be fed is still admitted as ``UNDECIDED``, one production operator
   with a failing identity among them (the same section, "Limits", issue #707). Every adjoint the wall census builds is decided ``DESCENDS``; of the 94 singular objects of the construction census, 32 read ``UNDECIDED``.

   **Catching tests.** ``tests/gates/numerics/test_descent_restriction.py::test_a_grid_that_leaks_over_summands_holding_the_labels_in_part_is_refused`` (3 patterns under 2 identifications), ``::test_an_identification_at_a_summand_keeps_the_labels_the_summand_holds`` and ``::test_a_word_through_a_restriction_is_not_proven_under_both_labels``, each carrying ``@pytest.mark.catches("ERR-134")``. Mutation, `[M]` 2026-12-28, in process: the restriction read through ``meets`` (the labels held replaced by the whole set or nothing) reddens 5 rows, the grid rows under the label set and the two other tests; under the whole identification the two questions have one answer.

   **Lesson.** A query that can be absent and a query that can be empty are two queries. A law that reads an empty set as a proof needs the set to be the one that lives at the space it asks about, and its gate needs a fixture where the labels are divided between summands.
