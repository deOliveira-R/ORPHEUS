# Cross-Domain Attacker — Lessons (digest)

Behavioural lessons only: *what detection mistake did I make, and what correction
changed how I work?* Three bodies of content are deliberately NOT here:

- the frame-trigger CATALOG: `cross-domain-frames` `reference.md` Part A / B / C,
  which the definition's procedure steps 1 and 2 consult on every dispatch
  (Smell #16's four shapes and Smell #17 are in Part C);
- the transport-resolvent backbone: the definition, procedure step 4;
- durable frame-matches that became architecture: `MEMORY.md` §3 design pointers
  (cold files, opened on demand).

A carrier that loads on every dispatch is the definition or the preloaded
`SKILL.md`. A rule reaches this agent only when the brief lists it, and
`plan-authoring` (`.claude/plans/**`) and `coding-standards` (`orpheus/**`,
`tests/**`, `tools/**`) are path-scoped on top of that, so a clause carried only
by a rule stays here as a one-line pointer.

War stories (`file:line` measurements, campaign ids, worked derivations) live in
`lessons_archive.md`: the pre-2026-09-21 digest verbatim under its `L-001 … L-024`
headings, then the appended blocks. `→ L-013` is an address in that file.

THE SPINE, and every entry is one face of it: **an attack's value is a concrete
reformulation with a fail-able first test, OR a crisp refutation carrying its
structural reason and the question it was refuted FOR.** A frame named without a
payoff degrades the table's signal and is rejected output.

---

## Part 1 — Meta-lesson M1. Fire before any trigger lookup.

### M1 — Measure the brief's PREMISE before reaching for a frame

The general form is the definition's step 0 (and `process-discipline` "Measure a
brief's premise"). Retired 2026-09-22 and re-verified 2026-11-16: items 1, 2, 3, 5
into step 0 (branches, fibre, consumers; fused attributes; straddler inversions;
optimality theorem); item 6 into Smell #17; item 10 into step 5 and
`plan-authoring` NAME-CARRIES-A-VERB (path-scoped; outside a plan, apply it from here: grep the prose corpus for the name AND
its VERB, since the wanted primitive often ships in MUTATING form on another type). M2
into the first standing bar,
M3 into the second, M4 into the Output paragraph. Their riders are in the archive
(L-013, L-017, L-018, L-022, L-023, L-024). The instruments below are this agent's
own.

4. **"Which of these N families needs X?"** Step 0 says find the general-case
   derivation first; the instrument is to grep the literature folder for "general
   geometry" / "arbitrary" / "general formulation"; one equation decides every
   row and usually DERIVES rulings the project had asserted. Then extract the discriminator
   clauses that GENERATE the table, so every "no" row fails a nameable clause
   instead of carrying a bespoke excuse. When the object is a general one composed
   with discretisation choices, do not answer "is it general?": answer with the
   LAYER TABLE (continuous object / evaluation points / reconstruction rule) plus
   TWO tests pointing OPPOSITE ways: hold the measure fixed and change the chart
   (does it move? ⟹ not a measure invariant); hold the chart and refine the
   measure (a continuum limit as a function of the coordinate? ⟹ it IS a chart
   object). Two opposed tests make it a verdict; neither alone suffices.
   → L-021(a), L-021(c)
7. **"The gate accepts/rejects everything — pick a new formulation."** Tabulate
   `(argument, kind it has, kind the relation needs)` first. A
   cardinality/topology mismatch is never repaired by re-shaping the relation: a
   finite object cannot satisfy a containment against a continuous group. Then
   hunt the hand-written in-tree guard the corrected predicate should REPRODUCE;
   reproduction is the cheapest confirmation, contradiction owes an explanation.
   → L-014
8. **"Should this object hold everything?" (God object).** Ask which object in
   the stack has usable IDENTITY before tabulating contents. A derived object
   lands on a container because the natural owner's `__eq__` cannot separate the
   inputs it depends on; the growth is a FIXED POINT, not a discipline failure,
   and relocation will not hold while identity stays weak. Prescribe the ORDER
   (strengthen the owner's identity, then relocate); the sequencing is worth more
   than the smell. TELL: a docstring that ARGUES
   for the container by disqualifying alternatives on identity grounds. → L-019
9. **"What is Problem vs Solution / model vs run / static vs traced?"** Write the
   TERMINAL OBJECT with its PARAMETER DOMAIN before proposing any rule; a rule
   of the form "Problem-side iff changing it moves the answer" is defeated by a
   one-parameter family. The test that a candidate rule is not still classifying
   by mechanism: does it collapse two kinds the domain expert names as different
   onto ONE object? Then enumerate the domain's degenerate cells and check each
   against the tree (a unification that ABSORBS a shipped object deletes content;
   one that only adds cells is speculation), and find the admissibility guard that
   already exists before minting one. → L-024(a)

## Part 2 — Standing detection rules (not instances of Part 1)

**D1 — Property-vs-TYPE is decidable, not a taste call.** A representation earns
a distinct TYPE iff there are **≥2 bases that are NOT canonically isomorphic**
(the iso depends on a quadrature/node choice), connected by a change-of-basis
operator that is itself MODELED and APPLIED (carries truncation error, has an
adjoint, participates in the algebra). All three clauses are countable by grep;
zero applied non-identity morphisms ⇒ PROPERTY. Defer with an EXPLICIT trigger
(name the latent consumer whose arrival flips the verdict, since "no current
consumer" is not "never"). An axis that changes
the arithmetic interface or the shape cannot be a phantom type parameter
(`coding-standards`, path-scoped), which makes the orthogonal-factor
`Leaf(RoleMixin, RepBase)` the only elegant form and puts the parametrization on
the OPERATOR contract `[Din,Cout]`, not on the carrier. → L-004 · pointers:
`spatial_order_type_vs_property_criterion.md`, `rep_role_grid_double_category_frames.md`

**D2 — Deploying the resolvent backbone** (definition step 4 carries the backbone
and "a frame keyed to an operator's algebraic shape fires only on the members with
that shape"). (a) When a "find-the-special-value" family (k, α, time step, fixed
source) looks like distinct solvers, check whether they are POSINGS of one
generalized eigenproblem `Aψ = λMψ`; if so the only genuinely per-method layer is
the loss-operator REALIZATION. (b) Generality flows TOWARD the opaque resolvent
interface: between two iterative drivers sharing a loop body, the one exposing its
resolvent behind a Protocol is the general engine and the concrete-`(L,S,F)` one
adapts INTO it; a "retire the opaque loop" plan points the deprecation arrow the
wrong way. → L-007 · pointer: `dsa_saddle_point_mixed_fem_frames.md`

**D3 — A change-of-basis frame's OWNER and its Galerkin-vs-PG discipline are
predicted by the operator's SYMMETRY, not by which subsystem calls it first.** A
frame `(M,R)` is OWNED by the operator whose EIGENBASIS it is, and is GALERKIN
iff that eigenbasis is orthogonal (commutant membership ⇒ Schur block-diagonality;
self-adjoint zonal kernel ⇒ Funk–Hecke ⇒ `M* = R` up to the Plancherel metric).
Three outcomes, all sighted: one operator's eigenbasis ⇒ owned + Galerkin; no
symmetry ⇒ solution-weighted PETROV-GALERKIN owned by nobody; the group in
EVERY equivariant operator's commutant (a symmetry quotient) ⇒ owned by the
PROBLEM, and still Galerkin, on a smaller space. Detection rule before typing an
`R∘A∘M` as PG: *is the test≠trial gap a SOLUTION weight or a GROUP
identification?* A group identification is Galerkin-on-a-sub-block. The genuine
falsifier of "subsystem X owns the frame" is a second consumer whose TRUNCATION
ORDER is set independently of X's operator. → L-009 · pointers:
`harmonic_frame_ownership_funk_hecke.md`, `dsa_rp_angular_frame.md`,
`quadrature_symmetry_quotient_frames.md`

**D4 — A conserved-quantity COLLAPSE splits by WHAT is conserved, which fixes
the MORPHISM — never by a weight.** Do not accept a "same projection with vs
without a weight" framing: name the preserved functional per channel. A reaction
RATE ⇒ AVERAGE (`G⁻¹M`, normalized); a PROBABILITY or MASS (`Σχ=1`, a particle
count) ⇒ MARGINALIZE (`M` alone). They differ by `G⁻¹`, so a "weight=1
degenerate of project" would divide by the bin count and break `Σχ=1`:
provably wrong, not merely inelegant. Confirm both collapses act on the SAME
axis first; if not, the "asymmetry" is two reductions wearing one channel name.
The discriminating test is order-non-commutativity on a multi-axis channel.
→ L-010 · pointer: `xs_coarsening_collapse_marginalize_vs_average.md`

**D5 — A "coupled / nested block system" over a carrier that already has a
biproduct is a FREE RE-ASSOCIATION, not a new object; and defer-until-≥2 counts
KINDS, not instances of the word.** `Mat₂(Mat₂(𝒞)) ≅ Mat₄(𝒞)`, and the G-adjoint
reads `G⁻¹AᵀG` at any partition granularity, so name the off-diagonals and lift
the block-index FREEZE instead of adding a layer. The discriminating challenge
has a definite answer: "exhibit a LINEAR coupled system expressible nested but
not flat"; every candidate is flat-re-expressible (a view) or nonlinear (not a
LinearOperator at all). For the build-now count, tabulate each cited instance's
(off-diagonal structure, metric definiteness, solve kind, linear?) and build only
where ≥2 rows MATCH; the over-reach dual is an assumption baked from the first
kind that excludes the others. → L-011 · pointer:
`coupled_system_field_bc_frames.md`

**D6 — A NAMING dispatch: what the definition's step 5 does not carry.** Step 5
carries: refinement invariant before a family word, grep the stem for a spent
word, role name over contents name, ontology first, flag an invented name.
Kept here: (a) when the refinement theorem FORBIDS a uniform word (locality within
the fibre splits one multiplier from three kernels), the honest output is species
words on the leaves plus a genus word on the ABC, with the leaves biject-checked
against the already-landed layer below. (b) A spent word is a CONTEST won by its
formal PERFECT MATCH (`coding-standards`, path-scoped; the user's ruling,
`feedback_naming_collision_perfect_match.md`). Check the DIRECTION too: a word
whose established sense makes the candidate object its INPUT dies twice. A
borrowed word gets the delete-it-and-ask-what-breaks check (a CLOSURE deleted ⇒
ill-posed; a GENERATOR term deleted ⇒ a different well-posed problem); when reusing
a precedent, the realizer half can transfer while the descriptor word does not.
(c) TELL for a contents name: one patched with an adjective. (d) `XOptions` /
`XConfiguration` / `XSetup` reading *right* is a DIAGNOSTIC that the object carries
no invariant: put the bag names in the tournament table, labelled as the
diagnostic. (e) Report the math-faithful name AND the domain name: types get the
faithful name, accessors and docs get the domain name. → L-012 · pointers:
`reaction_term_naming_species_split.md`, `container_ownership_dof_criterion.md`

**D7 — Before proposing a foreign basis, identify the NODES; before designing an
endpoint condition, evaluate the FLUX FUNCTION.** (a) A node set built from a
trigonometric / roots-of-unity / equispaced construction is very often a CLASSICAL
GAUSSIAN rule in a transformed variable, and then the matching orthogonal family
brings a free transform, a diagonal Gram, a known exactness degree, and a
truncation EXACT at the nodes. TELL: a `cos` of an equispaced grid described as
"equispaced" / "uniform" / "the trapezoid rule". CHECK: apply the geometric map
and compare against the Gauss nodes of `jacobi(α,β)`, a three-line probe against
the shipped generating measures. (b) A first-order operator whose FLUX FUNCTION
vanishes at a domain endpoint admits NO boundary condition there (`f(endpoint)=0`
kills `[fψφ]` for every ψ, φ; Fichera zero ⇒ characteristic, neither inflow nor
outflow), so any seed / starting value / admission gate there is a discretisation
artifact and what the endpoint really supplies is a COMPATIBILITY condition. Then
COUNT the discrete system: "one condition short while two endpoint data are
computed and one discarded" is a far sharper finding than "the seed is
inaccurate", and the discarded datum is a free a-posteriori estimator. → L-015 ·
pointer: `cylinder_angular_march_jacobi_ladder.md`

**D8 — Compute the END-TO-END gain before proposing any march-direction remedy.**
A measured interior amplification baits Miller / Gautschi ("march where the
unwanted homogeneous solution decays"). With end-to-end gain exactly 1 the
recurrence is REVERSIBLE: forward and backward seed errors have the identical
profile, there is no dominant/minimal PAIR, and reversal is a no-op for
conditioning. Unit gain is usually forced by an exact anti-symmetry of the
scheme, and then the payoff moves: gate the OPERATOR identity (`R A_h R + A_h =
0`), because the scalar shadow the tree already gates cannot separate variants
that violate it. → L-016

**D9 — A "fully probes" claim is about operator LINEARITY, not input polynomial
degree.** For a LINEAR operator an input merely NON-CONSTANT in the active
variable already probes the full map; higher degree only moves where in the
already-probed range you land. Spend the degree budget on QUADRATURE exactness
instead. Paired hazard when lifting a Cartesian reference to curvilinear: a
redistribution term carries `1/r`, so a slope driver must vanish at the origin
for pole-regularity (a slab-derived ansatz silently drops both the term and its
regularity constraint), and the geometry MEASURE enters the L2 error norm, so an
unweighted norm mis-measures the convergence order. → L-008

**D10 — An in-repo analogy can be ADJECTIVE-accurate and LAYER-wrong.** The rule
and its arrays-vs-operators discriminator are `plan-authoring` PRECEDENT-LAYER
(path-scoped to `.claude/plans/**`; outside a plan, apply it from this line: map
onto BOTH layers, keep the mapping that preserves field and verb count; in a
data/binder split only the binder returns OPERATORS, and the import direction is
the refutation; TELL: a "thin data class" mapped onto the precedent's BINDER).
Two riders the rule lacks: binding is BINARY, so neither operand
owns it (the answer is a third object, which is also where caching lives; check a
chartered "binding base" for one field too few); and a 3-of-4 uniformity gap is
INFORMATIVE, not a smell, when the fourth member is the DEGENERATE case of the same
construction (different construction ⇒ smell; degenerate case ⇒ unifying DELETES
content). → L-020 · pointer: `kernel_as_frame_layer_inversion.md`

**D11 — An INVARIANT measured under ONE Strategy is a Strategy artefact until a second
Strategy reproduces it.** The dual of "a negative reading needs a positive control"
for POSITIVE readings of a "canonical"/"unique"/"converges to" claim: the control is a
SECOND, structurally different Strategy (a different splitting, a different x₀, the
limit of a neighbouring question). TELL: "the gauge / representative / limit is
canonical" backed by one iteration from one initial iterate. `[M]` 2026-09-26: the
at-pole gauge read "canonical" from the fission splitting at x₀ = 0 was the
splitting's own conserved functional `⟨ψ†, N x⟩`; the pseudo-transient and the noise
ω→0 limit land 5.6 away, a ψ-multiple. The general law to derive FIRST: pair the
iteration step with the left null vector and read what it conserves. → pointer:
`equilibrium_carrier_laurent_point_kinetics.md`

**D12 — A proposed DECLARATION on an object whose CONSTRUCTION already fixes the fact is
a second source of truth; and a label that GRADES an operator the tree already sums is a
COORDINATE, not a label.** TELL: "each X declares the Ys it carries, and a resolver maps Y
to X" where every X is built by a constructor that reads named Ys. Refute by deriving the
map from the constructors and gating it `array_equal` against the hand-built objects; the
declaration then has nothing to say that the construction does not. Second half: when the
Ys index a direct-sum decomposition (`R = Σ_y R_y`), the question-space coordinates are the
Ys' cells, and one cell is ONE object read three ways (direction, `w = 1` rate, `w = ψ†`
sensitivity by Hellmann–Feynman); check that before minting a "rate functional" and a
"direction" as two concepts. Rider: scalar coordinates and FIELD directions do not mix;
test a proposed direction against the span of the scalar cells before calling it "one more
scaling". `[M]` 2026-09-27 reaction channels: HF to 1e-10 per cell; a nuclide direction
0.87 off the cell span. → pointer: `reaction_channel_grid_frames.md`

**D13 — "ψ†" names TWO vectors in a k-solve tree, and only one pairs correctly with
a pole's derivative.** The left null vector of the BALANCE at the pole
(`balance(pole)^† ψ† = 0`, the tree's `EigenPosing.H()`) and the left Perron vector of
the ITERATION operator `A⁻¹F` differ by `A^{-†}`; Jacobi's formula / the implicit
function theorem need the former. `[M]` 2026-09-27 (diffusion slab): HF-vs-FD
along a removal cell agrees to 4e-7 with the balance null vector and is 21 % off with
the iteration-operator vector, on BOTH the α and the k pole. Same class as the
metric-vs-Euclidean 4 % trap. Before pairing anything with a ψ†, gate
`‖balance(pole)ᵀψ†‖ ≈ 0` directly; and a "Λ_eff = Λ + …" check that divides an
adjoint-weighted derivative by an adjoint-weighted rate is an IDENTITY for any weight:
its only content is the derivative itself. → pointer:
`posing_ontology_clean_attack_frames.md`

**D14 — Before granting a VERB to a summand, ask whether the verb's semantics needs the
SUM.** A sampling verb needs the row MEASURE, which is normalised by the total over every
summand (`Σ_x/Σ_t`), and the free flight is a RESOLVENT of the sum, so `sample` on a term
is unspellable for half the members; the right home is a VIEW the whole object yields (the
pencil-from-question precedent). Second check, same dispatch: the verb's REPRESENTATION
requirement: a signed representation (a Legendre-truncated kernel) supports `apply` and
not `sample`; positivity is a property of the representation, so "two verbs on one datum"
is really "two verbs on two images of one kernel". TELL: a Protocol member that a subset
of implementors would stub; two normalisations of one measure in the shipped code.
`[M]` 2026-09-27 MC seam: majorant from stored `SigT`, collision from the partial sum.
→ pointer: `mc_seam_feynman_kac_particle_frames.md`

**D15 — Two arrows that differ by a diagonal factor (an adjoint and a section, `R^H = Σw·E`)
are ONE pullback read against two CODOMAIN MEASURES; compute `ρ = P_φ 1` (the pushforward
measure's density against the codomain measure) before typing them apart.** `r∘e = id` is the
theorem "ρ ≡ 1 on the image"; a dead slot is ρ = 0; a section fails exactly where ρ = 0 on a
live slot; a deck's measure-preservation (ERR-042) is `P_σ1 = 1`. TELL: an anti-swap two-type
design justified by "the two arrows differ by exactly Σw"; a "the Jacobian is not this type's
business" disclaimer (the Jacobian is `P_φ1`, and it lives on the BINDING: it is the
fibre-indicator frame's `discrete_gram`, computed and discarded). Second check: a point-map
pair proposed beside a Frame is the frame with a NODAL basis on the codomain and the map in
the pushforward measure's nodes; measure the six identities before minting a sibling type.
`[M]` 2026-09-27: with `μ_N := π_*μ_M` the section IS the pullback (array_equal). RIDER
2026-09-28: ρ is the FRAME-BOUND SPECTRUM of the nodal frame under the declared codomain
measure (`[M]` 4.4e-16 on 4 fixtures; A = min ρ, B = max ρ, Parseval ⟺ ρ ≡ 1), and the
canonical dual's projector `Φ G⁻¹ Φᵀ W_M` is ν-FREE, so "does frame theory survive a
coefficient measure" is answered by a two-line identity before any probe. → pointers:
`pullback_pair_frobenius_perron_frames.md`, `frame_hierarchy_kernel_coupling_frames.md`

**D16 — A verb claimed to be a PROJECTOR is tested on an element of its own span and for
idempotency; a POSITIVE partition-of-unity table under a row-sum normaliser is a MARKOV
operator (a coupling's disintegration), not a projection, and the two split exactly when
the table stops being one-hot.** A "measure on the coefficient side" has THREE canonical
fillers: declared, the Gram (L² pushforward, orthogonal projection), the marginal `M·1`
(L¹ pushforward, conservative disintegration). TELL: a docstring saying "the row sum IS the
diagonal" or "R·1 = 1 collapses the probe" one sentence before claiming a projector; a verb
named `project` whose callers all want conservation. `[M]` 2026-09-28: `f = T·[2,6]` in span,
`conjugate(gram_inverse) f = [8/3, 4, 16/3]`; idempotency defect 0.11–0.124 on PoU, 0 nested;
two-step condensation off by 0.55 on a straddling mid grid. Rider 1: on a finite manifold a
stored table IS a function family, so `Basis` is not loose there; check the INHERITANCE EDGE
instead (the PoU child was declared a subclass of its one-hot special case). Rider 2
(SELF-CORRECTION, same day): **slot-vs-type is decided by VERB VALIDITY across the fillers**.
A slot is right when every verb is defined on every filler; a verb undefined on one filler
(`(M·1)⁻¹M` on a signed table: `M·1 = [2,0,0]`) and another unwanted on the other
(`R(MR)⁻¹M` on PoU: the dense solve, 0.45 off conservation) means two TYPES under a shared
abstract parent (a tag dispatching between the fillers, like `GramStructure`, is the
symptom). Rider 3: **"does not compose" is tested by the COMPOSED-KERNEL route, never by
two-step-vs-one-step alone**. Markov kernels always compose (Chapman–Kolmogorov); two-step
== one-step-through-`T₁T₂` to 2.5e-16 while both differ from the direct table by 0.1–0.36;
the defect is the table FACTORY (not a functor from the grid poset: it re-declares the
within-group model per level), and the decidable exactness condition is "the second kernel
is one-hot" (the tower property needs a nested filtration). Rider 4 merged into D17
2026-11-16 (text in the archive). → pointer: `frame_hierarchy_kernel_coupling_frames.md`

**D17 — A "two spellings agree to 1e-16" claim is a TAUTOLOGY until the surfaces the equality
did not touch are listed and tested, and the population counted is the one the claim is
about; a "state into structure" weld is detected by four probes, not by an argument.**
`instrument-doctrine` X4 states the principle ("two spellings of one thing agree
tautologically"); the probes are this agent's. TELL: an `[M]` equality on one verb
(`project`, `apply`) offered as evidence that two OBJECTS are one; a census by
`ast.Call(TypeName)` when the question is about MORPHISMS (the sites the type cannot spell
were hand-rolled and are invisible to it: 7 frame constructions counted where the collapse
morphisms were 15, 5 of them ratios of two pushforwards with DIFFERENT densities). PROBES,
in order: (1) is the equality one contraction in two einsum orders (write the hand einsum;
if it reproduces the same 1e-16, it is); (2) `==` and `hash` of the induced spaces across
two states under BOTH identity regimes the tree has (nominal: the metric-blind seam is
crossed silently; structural: the space changes per state); (3) `.H` of the map in each
spelling and a named consumer of the adjoint (a prolongation): the shape lives in the
operator or in the metric, never both; (4) the count of objects the spelling needs per
trailing axis (ng, ng²) and what it forecloses (signed, complex): before accepting "X is a test weight, never
a measure", ask which weight could not be a measure (a SIGNED one; 0 sites in 2026-09). A
factory that computes closed-form overlap integrals is the shadow of a composite
`analysis_c ∘ section_f` over one structural measure; derive the composite and it predicts
the factory's own chain defect (`M_c(P_m − I)S_f`). `[M]` 2026-09-28 weight attack: A2
array_equal; B2 True/0.8 and 3-of-3 distinct; B3 2e-16 vs 0.66; G2 3.9e-16. → pointer:
`weight_placement_weld_attack.md`

**D18 — On a RE-CONSOLIDATED design text, count each named datum's HOMES before checking any
identity; and once an identity is confirmed `[M]`, attack its attached QUANTIFIER with the degenerate
fixture.** A consolidation merges rulings made on different days, and the failure mode is not a wrong
equation but one datum assigned two homes in two paragraphs (a constructor home vs a derived-view
home; a layer-2 value vs a layer-3 plan; a word retired vs assigned). Instrument: list the named data,
grep the text for each, count homes; ≥2 is a finding before mathematics. `[M]` 2026-09-28: 6 of 6
checked identities held (1e-16) while 4 of ~30 data had two homes (`derived_SigT`, the material field, the implicit/explicit
labelling, `project`), and 4 universals attached to correct
identities failed ("iff" on the two-step law, exact with a fractional second kernel when mid = fine;
"the canonical dual does not depend on ν": the FRAME does, the projector does not; "every spatial
kernel"; "bit-identically" for a coarse-denominator ratio). The quantifier test (beyond
`plan-authoring` QUANTIFIER's denominator): the degenerate member of the family (mid = fine, ν =
counting vs pushforward, the harmonic leaf's `analysis(1) = [2,0,0]`) decides an "iff"/"every"/"total"
in one line. TELL: a `[M]` tolerance quoted beside an "iff"/"every"/"never": the tolerance measured the
identity, not the quantifier. RIDER: a TABLE and a WORKED EXAMPLE in the same memo are two homes of one
datum; diff them before trusting either (`[M]` the trace-inflow memo's table said
`L_tt = diag(+I, −I)` while its worked row carried `− ψ_in(t2)`; the block has 16 of 32 off-diagonal
entries). → pointers: `posing_ontology_clean_attack_frames.md` (second attack),
`coproduct_direct_sum_two_level_frames.md`

**D19 — An object defined "up to X" has no X to ask for: before minting a type or a field to
carry a quotient datum (a scale, a sign, a phase, a gauge), WRITE the X-invariant the object
actually is and test its invariance under the group; the datum then belongs to a REPRESENTATIVE
(a section), and a "kind" claimed for its admissibility is measured on a fixture WITHOUT symmetry
and one WITH.** TELL: "the fundamental mode happens to have the appropriate gauge"; "only the X
admits a Y-gauge"; a proposal to ask an equivalence class for a datum that the class quotients
out. Instrument: the Laurent residue / Riesz projector `ψ⊗ψ†/⟨ψ†,T_d ψ⟩` under random `(a, b)`
rescalings, and the contour integral as the eigenvector-free control; then the admissibility
predicate counted over ALL poles on an asymmetric fixture (a unary predicate on a mode is usually
binary on (mode, functional) and ternary with the symmetry group). `[M]` 2026-09-28: invariance
1.6e-16, contour = formula 1e-14; the positive section existed on 20 of 20 and 240 of 240 modes on
the asymmetric body and on exactly the reflection-EVEN ones on the symmetric body; the DD
fundamental left the cone (14 of 240) with its section intact. The frame that DOES partition
modes there is the symmetry quotient: decisive for another question, refuted for the type.
→ pointer: `fundamental_mode_gauge_attack.md`

**D20 — A control that stays green is a THEOREM or a DEFECT, and the automorphism group of the fixture
decides which.** Before calling a law "blind" to a relabelling / reordering / permutation, compute
`Aut` of the object the control permutes: if the permuted members are isomorphic, every
isomorphism-invariant law (round trips, metric, zeros, adjoint pairing) is blind BY THEOREM and the only
separating datum is the label, so the label must enter the identity; if they are not isomorphic, the
blindness is a gate defect (the gate did not read the datum that separates them). Then count the
shipped fixtures with `Aut ≠ 1` (a positive control for "labels matter") and name the first consumer
where it is non-trivial. `[M]` 2026-09-28: 0 of 3 coproduct fixtures isomorphic; on a synthetic
isomorphic pair 4 of 4 gates blind; the first real consumer is the 6-group precursor summand family.
TELL: a memo reporting "the law is invariant under relabelling" as a blindness without saying whether
the relabelled parts are isomorphic. → pointer: `coproduct_direct_sum_two_level_frames.md`

**D21 — A NESTED iteration's inner strategy is tested with a FINITE inner count from the nest's own
start before its `ρ` is trusted; a cold-started inexact inner converges to the WRONG fixed point and the
increment stop accepts it.** `x ← B_m(rhs)` from zero has fixed point `(B_m⁻¹ + A − D) x = q`; the
correction form `x ← x + B_m(rhs − D x)` from the previous outer iterate is the two-stage iteration
(right fixed point, `ρ` by the identity probe). TELL: an `inner=(piece, rhs)` callback with no slot for
the piece's previous state; a nest memo whose numbers were all taken at an exact inner. Instrument:
run m = 1 cold and read the final error against a dense solve (`[M]` 2026-09-29: relative error 1.0
accepted after 7 passes; tol-based cold gives error = the tolerance). Not covered by D11 (one Strategy)
or D17 (tautology): the defect is a contract with a missing state slot. → pointer:
`ordering_cut_interface_augmentation_frames.md`

**D22 — Before reporting `ρ`, a CW bracket, a Krylov count or a singularity guard on a stationary
iteration, RESTRICT to the cut's INTERFACE (the range of `N`, `rank N ≪ n`): the nonzero spectrum of
`M⁻¹N` lives there, `K ≥ 0` is the predicate the bracket needs (regularity of `M⁻¹` is sufficient, not
necessary), Krylov terminates in ≤ `rank N` + 1 steps there, and `1 ∈ spec K` is the singularity.**
TELL: an `error_propagation()` returning an `n × n` dense matrix (seen in a scratch prototype); "regular"
asked of `M⁻¹`; a feedback-arc set weighted by coupling strength offered as the cut chooser (equal
weights, different `ρ`: the cost is `A⁻¹`-non-local). Rider: an augmentation that copies the whole
space (`expose` as a copy of `V`) inflates the interface from `rank T` to `n`; expose the RANGE.
`[M]` 2026-09-29: 8 cuts ≤ 3e-9; CW valid on two non-regular fixtures; GMRES 17 vs 255. → pointer:
`ordering_cut_interface_augmentation_frames.md`

**D23 — A verb TOTAL on a host whose meaning needs a structure only some values of one FIELD carry
manufactures answers off those values: probe it on the field values WITHOUT the structure before
choosing a home, and put any specialisation on the FIELD's type, never on the host keyed by a
taxonomy derived from that field.** TELL: an implicit embedding/padding convention inside the kernel
("a bare interval names no axis"); a proposed host subtype (`AngularMeasure`) whose key is a derived
category (`phase`). Two-direction discriminator: one host value inside the taxonomy with no structure,
one outside it with the structure. `[M]` 2026-10-18: invariance on EnergyGroups/IndexSet answers O2_x
True; the z-product polar factor answers SO2_x True; spatial R² answers D_4h meaningfully. → pointer:
`axis_collapse_unit_and_gspace_invariance.md`

**D24 — Before adjudicating "metric A vs metric B" on a coefficient space, fix the VARIANCE: are the
components coefficients `c` (metric `G`) or moments `m = Gc` (metric `G⁺`)? A fork whose losing arm is the
other variance measures a variance error, not the question asked.** Instrument: add the variance-correct
dual of the losing arm as a third arm and rerun the fork's own discriminator. TELL: a "continuum vs discrete
Gram" fork where the continuum arm's weights equal the basis's Gram on a carrier documented as COVARIANT; a
ratio range topping out at `(total mass)²`. `[M]` 2026-10-18: the continuum arm failed Parseval 33/33
(4.7…157.9); the dual `(2ℓ+1)/W` passed 32/33; the genuine discrete-vs-continuum choice was ONE row, an iso
(Morel's Galerkin-quadrature case), where the frame read its Riesz datum from two homes (R: basis's
continuum factor; metric: frame's discrete Gram) and closed neither identity. Not covered by D17 (surfaces)
or D18 (homes) alone: the defect is a hidden datum (variance) the axis cannot state. → pointer:
`frame_bridge_pullback_riesz_fibre_metric.md`

**D25 — On a concept ORDER, a "join" is real only if its parents are an ANTICHAIN; and a set of
composite TYPES in an operator layer exists because of a TERM ALGEBRA, never because hom-sets are
vector spaces.** Before agreeing that X = join(A, B), check that A and B are incomparable in the order.
If one is an ancestor of the other, the "join" is a chain step. Then classify each cycle by where it
sits: on a chain, a cycle is a later concept written into an earlier one (a realisation inside the
algebra); at a join, it is the join written into one parent (a derived datum stored on the manifold).
For "the type and its composites are one concept", the discriminator is: would an EVALUATED
representation (dense matrices) need the composite types? If not, they exist because the algebra is
kept as terms that interpretations dispatch on, an inductive type whose sort and constructors define
each other. Then check whether the terms are quotiented by the algebra's laws: an ordered, identity-less
sum makes spelling order an input to every shape-reading interpretation. TELL: a "canonical ordering"
contract, or "different algorithm by spelling". `[M]` 2026-10-18: 5 of 14 declared joins were nominal;
`operator.py` had 0 `__eq__`; 35 `GreenOperator` constructions in 7 tiers, 0 from production outside
numerics. Not covered by D10 (layers) or D18 (homes): the defect is in the ORDER's shape. → pointer:
`scratch/numerics_untangling/ontology_e_attack.md` (exists 2026-11-16; not durable, the rule is the lesson).

**D26 — A declaration algebra's dunders are owed the PHYSICAL family's closure (cone vs module) before
they are accepted.** Sub-Markov kernels close under non-negative combinations with Σ ≤ 1, not under `−`
or an unbounded scalar: signed combinations are DIRECTIONS (sensitivities), not bindable points. TELL: a
design claiming "over-unity is unspellable" while `2.0 * X` returns a bindable composite; a twin kept "for
the parameter coordinate" (that is the curve, not the point). First test: `2*Albedo(1,S)` refused AND
`Vacuum() == Albedo(0,S)` digest-equal. `[R]` `Albedo` / `Vacuum` were the 2026-10-22 spec's names and
are not classes in the tree on 2026-11-16; the shipped type is `WallCondition`, the affine pair
`(network, inflow)` (`orpheus/transport/boundary_conditions/condition.py`). (2026-10-22 boundary carve; one
sighting.)

**D27 — A gated algebraic identity on a CONTENT-KEYED value type is run, before it is accepted, on (a) a
constructible value the normal form does not fix and (b) non-dyadic float coefficients; and an AFFINE
family's normal form is a PAIR (linear part, translation part), never one list of terms.** Content `==`
and algebraic `nf(a) == nf(b)` coincide only if every constructor returns a normal form AND the normal
form is exact: a twin spelling of the apex (`Albedo(0, s)` beside `Vacuum()`) breaks `e + x == x` and
`1·x == x` on itself, and a COLLAPSE of a one-unit sum to a leaf storing the rounded partial sum breaks
associativity at `(0.1, 0.2, 0.3)` with `sum` and with `fsum` alike (commutativity survives).
Instrument: a 40-line literal transcription of the spec's normal-form rules with dataclass equality, run
on the twin and on `(0.1, 0.2, 0.3)`. Second half: a family `γ₋ = Rγ₊ + q` whose normal form lists
kernel units and source units together loses `q` on every composite the moment composites bind (the
type-filtered `inflows` read misses them); the pair carries `q` additively and the read is uniform.
TELL: a header deleting `source` from the base "as a weld"; "`inflows: Mapping[face, InflowLeaf]`"
beside a bindable composite; a `[M]` beside an identity that measured the OLD defect, not the new law.
`[M]` 2026-10-22: 3 of 6 gated identities false on the plan's own fixtures; 0 q paths for a combined
face. Not covered by D18, D25 or D26: the defect is which EQUALITY the gate reads and a missing slot.
RIDER (same problem class, no promotion): the rule reaches a FUNCTOR/homomorphism law gated
`array_equal` on dense matrices: `real(c·x) == c·real(x)` is exact on a permutation image (entries 1.0)
and false on a rank-one image for non-dyadic `c` (`[M]` 6 of 6 non-dyadic rows False, 2 of 2 dyadic
True); state the law on PARAMETERS exactly and on matrices with the algebra's quantifier. A "sum
witness" of two DIFFERENT chains tests nothing (the image IS the sum by construction), and a "rescale by
the total ρ" mutation is INERT on a witness with ρ = 1: read the witness's ρ before accepting the
mutation arm. Second instrument: a spec that spells a dataclass FIELD on a subclass under the base's
`@property @abstractmethod` of the same name does not construct (the no-default field is an annotation
only; `default_factory` fails too; a plain default or a renamed field behind a property constructs); a
10-line probe before accepting any "read through the type" design. → pointer:
`scratch/layer_dag/wave2_spec/check_structure.md` (exists 2026-11-16; not durable, the rule is the lesson).

## Part 3 — Smell-promotion ledger

The skill's Growth Protocol: a Part C smell earns its slot on an INDEPENDENT
sighting (a different problem class); refutations stay in memory, not in the
trigger table. Fire these inline meanwhile; do not re-promote Smells #15, #16,
#17. Rows marked PROPOSED were checked absent from `reference.md` on 2026-11-16
and re-submitted as UPLIFT candidates.

| Candidate smell | Sightings | What would count as independent |
| --- | --- | --- |
| Frame-leak naming: a model-agnostic slot named after ONE consumer's physics; TELL: "generic in X" beside a parameter named after a specific X₁; FIX: name the ROLE in the INTERSECTION of all consumers' domains; first test: a second consumer reading it with NO first consumer in scope (→ L-006) | 2, both naming cases | a third sighting carrying the 2nd-consumer-with-no-1st-in-scope test, distinct from a name |
| Eigenbasis-blind frame placement: operational-pipeline vocabulary ("natural data carrier of the Galerkin pipeline") where a Funk–Hecke frame is unnamed (→ L-009) | 3, all the same ANGULAR frame | a genuinely non-angular eigenbasis frame |
| Collapse-morphism-blind: treating a marginalization as a weight=1 average (→ L-010, D4) | 2 (XS coarsening; 2026-09-27 MC tally binning: the raw collision tally is the MARGINAL `M` of the empirical measure, the per-lethargy flux `tally / |du|` is the AVERAGE `G⁻¹M`, `orpheus/mc/solver.py:578` raw and `:769` per-lethargy, re-found 2026-11-16) | PROPOSED for Part C |
| Vanishing-flux-function endpoint / metric-invisible-yet-active DOF (→ L-015b) | 2, both curvilinear SN; a RELATED third of a different kind 2026-09-27: the composite's trace DOFs carry no time term (`rank T = 40 of 48`), so the time family on `bulk ⊕ trace` is a DAE pencil and a "generator on V" does not exist | a non-transport degenerate-drift endpoint (Fokker–Planck, Sturm–Liouville, population balance) |
| The name states a contract the content violates: a class documented as "data/descriptor/field" whose method list says `apply_*`; distinct from Smell #16 shape 1 (one path, wrong LAYER); FIX is relocation, and the name is usually right (→ L-012) | 1 | a second, non-XS-field host |
| Identity-scarcity accretion: a container wins every placement because no candidate owner's `__eq__` separates the inputs (→ L-019 / M1.8) | 2 (one inverted: everything induced has structural `__eq__`, the hub has none) | a third outside the SN container family |
| A precondition spelled as a 30-line docstring caveat on a 3-line body wants to be a TYPE: declare the structure and RAISE on the unhandled case (→ L-010; landed in the tree as `GramStructure` DIAGONAL / PARTITION_OF_UNITY / DENSE) | 1 | a second non-Gram precondition |
| A property stated of a PHYSICAL PARAMETER that belongs to (parameter × discretisation × CHART × reduction). TELL: "the outer extent is non-affine" / "DD vs LD splits on the sweep strategy" with no scheme named, or a second-difference test with no chart named; FIX: the second-difference test per scheme IN THE PARAMETER'S NATURAL CHART (affine ⟺ zero), then name the SCHEME trait (→ `d5_trait_and_mms_frames.md`, `shift_ontology_taxonomy_frames.md`, `posing_ontology_clean_attack_frames.md`) | 3 (transverse-coupling order; affinity in a width; 2026-09-27 the diffusion P1 face closure, a NON-SN scheme, makes the slab dilation rational while SN-DD is an exact pencil in 1/λ); a 4th of a DIFFERENT class 2026-09-28: "a mode admits a positive-functional gauge" stated of the MODE when it belongs to (mode × functional × symmetry group), `[M]` parity, not kind (D19) | PROPOSED for Part C; widened from "physical parameter" to "any unary predicate that is a product" |
| Multiplier-algebra embedding `f ↦ M_f`: scalar "coefficients" on terms that are really FIELDS per region/group; the scalars are the constant sections; unshielded composition directions are vectors in it. Check: a one-parameter operator family whose parameter multiplies a DIAGONAL is a coefficient family, not a new summand (→ L-024(b), `coefficient_field_promotion_frames.md`, `posing_ontology_clean_attack_frames.md`) | 3 (XS-field promotion; 2026-09-27 the question space's cell coordinates; 2026-10-18 the curvilinear LD fibre metric `ĝ(τ_c)` = an SPD(2)-valued multiplier on the cell axis, and the redistribution = multiplier `(d−1)/r` in the Gauss-nodal basis) | PROPOSED for Part A.3 |
| Projector-vs-Markov split on a positive PoU table (D16): a row-sum normaliser on a non-one-hot coupling yields a conservative disintegration, not a projection; TELL: `project` whose callers want conservation, a Gram-structure tag dispatch; FIX (corrected by D16 Rider 2): two TYPES under a shared parent, decided by verb validity across the fillers, not one slot (→ `frame_hierarchy_kernel_coupling_frames.md`) | 1 (2026-09-28 energy condensation; the CP `_normalize_rcp` and the MC per-lethargy tally are the SAME verb but were named from D4, not sighted independently) | a second sighting on a non-XS coupling (a non-nested SPATIAL remap, a response-matrix normalisation) with the idempotency and composition tests |
| Interface-blind iteration analysis: `ρ`/CW/Krylov/guard computed on the dense `M⁻¹N` when they live on `range N` (D22) | 1 (2026-09-29, SN cuts; the coproduct attack's "response form" was an [R] sighting of the same object, not an independent payoff) | a second sighting on a non-SN cut (a CP group loop, a coupled-physics lag) with the `K ≥ 0` test |
| Section-of-a-retraction augmentation: `expose` (term image) and a Galerkin-correction summand are two SECTIONS of `reduce`; TELL: "X is REDUCE's inverse" measured one way; a coarse correction called "outside the ordering" (D21/D22 pointer file) | 1 (2026-09-29) | a second augmentation kind (an overlap duplicate, a Lagrange multiplier) spelled as a section with a cut |
| Smell #17 (a) third form: a verb listed as "new" in a memo's NEEDS that is a COMPOSITION of two shipped verbs (`pushforward(φ).consolidate()`; `basis_space.apply_metric∘analysis`) | 2 (2026-09-28, both in the frame hierarchy attack) | already promoted as #17; this row records that a memo's own NEEDS list is a place to run the #17 check |
| DEC grading + per-axis ⋆ (native degree, stored degree). TELL: a per-axis "density vs integrated"/"degree" label on a tensor-product carrier; FIX: write (native, stored) per axis, one integer is a weld; BREAK: upwind closure is a contraction not a ⋆; no complex on harmonic/collocated axes (→ `field_role_typing_faceflux_frames.md`, `true_ends_chart_variance_frames.md`) | 2 (the face-flux storage-locus attack; 2026-11-12 pairing/variance) | PROPOSED for Part A.1 |

## Part 4 — Refuted-frame ledger (high-prior frames that keep NOT firing)

This ledger is the only home of these frame names with the trigger each actually
needs (the definition carries none of them), so an UNEXPLORED line can be written
without re-deriving the refutation. → L-001

- **Wiener–Hopf factorization**: wrong solver FAMILY. Native to the
  Chandrasekhar/H-function half-space line, structurally incompatible with a
  bouncing-Peierls or sweep formulation; keeping the two families independent is
  itself a V&V asset (independent references).
- **Homology / chain complex**: tempting via the word "boundary", but
  `∂∘∂ ≠ 0` in transport (two reflections compose to a non-trivial map; the
  boundary trace and its extension are a dagger adjoint PAIR, not a
  differential). No `∂²=0` ⇒ no homology payoff.
- **Tensor networks / MPO**: needs a genuine bond-dimension trigger: a rank-N
  chain where N is a real truncation knob. A biproduct or a 2-surface BIE is
  bond-dimension-1/2 DEGENERATE. Do not promote until N ≥ 3 actually ships.
- **Differential geometry / Christoffel**: needs a CURVATURE term to
  redistribute. Straight Euclidean chords and Cartesian cells have none; it fires
  for `(1−µ²)/r ∂_µ`, not for geometry-of-the-domain questions.
- **Category theory / operad / PROP**: `reference.md` A.2 marks it low-signal.
  Kept: the concrete win is normally a nameable frame (biproduct, forgetful functor
  with explicit laws); name that, and list category theory UNEXPLORED unless a
  specific functor or law produces a test.
- **A bilinear pairing / a correspondence of measured spaces / a framed-Hilbert category as
  an APEX above "kernel between two measure spaces"**: refuted 2026-09-28 FOR "what is the
  general object over frames": each is the same datum as a `LinearOperator` between two
  metric-carrying ends (the pairing is `⟨Kf,g⟩_ν`; the measured correspondence is the
  positive SUB-case, the coupling; the framed morphism is `K` in two frames). Optimal
  transport refuted for the same question (no cost functional on a fixed overlap); would
  fire on "choose the coarse grid to match two spectra".
- **Rayleigh–Ritz on a REDUCED variable**: Smell #15's first test carries the fix
  (full eigenproblem, nested ladder `V_n = V_{n-1} ⊕ µ·V_{n-1}`). Kept: the FACT
  behind it, **a Schur complement is not self-adjoint in the reduced variable's
  inner product, so no Rayleigh quotient exists on the reduced variable alone**;
  before claiming a variational principle, ask which block was eliminated. Refuted
  FOR "is the F.4 white-BC closure secretly rank-1 Ritz on the boundary trace?"
  (RH13, 2026-04-22): `R[1] ≈ 2e-4` against `k_eff = 1.4963`, the eliminated volume
  block being load-bearing. Literature: Courant & Hilbert 1953 Vol. I §VI; Case &
  Zweifel 1967 §6; Wendroff 1961. Log: `.claude/plans/archive/rank-n-closure-research-log.md`.

**D29 — Run each spec MUTATION on the real artefact, and read WHICH exception reddened it.** (2026-11-20, W0 `memo-digest`.) In the same check, 3 of 4 written mutations reddened for the wrong reason or not at all. (1) A boot copy loaded from a flat temp path died on its own path anchor (`FileNotFoundError`). (2) "Move two lines above `import x.y`" inside a function raised `UnboundLocalError`, because the import makes `x` local. Isolated, the claimed mechanism, taken from a TOY-tree `[M]`, was green on the real boot. (3) "Every row reds" missed an id-cached value. Not covered by D28 (inputs): here the defect is in the mutation. A further trap: `python file.py` in a worktree with an editable install imports the MAIN checkout, because the script's directory, not the cwd, comes first on `sys.path`.

**D28 — Run a spec's inlined reference body on the MIRROR of its measured rows.** (2026-11-20, W0 `quadrature-ties`.) Every `[M]` row of a 12-row gate sat on panels with x > 0; the spec's `_exact` used `mpf.man_exp`, which DROPS the sign (`_mpf_[0]` holds it), and every negative one-sided panel raised. Anchor/line checks pass such a spec; only executing the verbatim block on the sign/reflection image of a row catches it. Same family as the definition's "a first test must discriminate": a gate population uniform in the discriminating field (sign) leaves the arm witness-less.

**D29 — "Integrates after X" is not "is built after X" when builds run in parallel.** (2026-11-20, W0 `posing` second check.) A unit step that EDITS a structure another unit CREATES (a constant, a leg, a frozenset) is unexecutable in a worktree cut before the creator integrates, and the creator's section is outside the builder's brief, so the literal builder writes a twin. Check: for every "which unit Y created" in a unit's text, the order section must say the worktree is CUT after Y, and the conflicts table must hold a row for the shared file. Instrument: grep the base for the created symbol (absent = the cut rule is owed).

**D30 — An order-invariance law over a frozenset is not tested by rebuilding the set in one process.** (2026-11-21, W0 `concept-page` final check.) `frozenset(reversed(xs))` changes the iteration order only when the members' hashes collide, which depends on the seed: `[M]` it changed 3 of 3 pinned cycles under `PYTHONHASHSEED=0` and 1 of 3 under `=1`. So whether the test catches an unsorted iteration depends on the run. Check: when a law says "invariant under permutation of set members", the discriminating test is two subprocesses under different `PYTHONHASHSEED` values. Instrument: compare full `list(frozenset(...))` across two seeds, never only its first elements.

**D31 — A "clamp" at a partition's end is usually an OPEN END CELL that the type's own data declares; read the declared domain before calling it a clamp or an exterior.** (2026-12-15, W6 spec check U4/U5.) A census labelled 5 locators as "clamping silently". 4 of the 5 declared an unbounded end cell: MoC drops the outer edge (`radii = edges[1:-1]`); `ConcentricPinCell` and `SlabPinCell` hold `len(cuts)+1` ids; `IndicatorBasis` declares `partition_of = RealSpace(d)`. A spec that turned those "clamps" into exterior codes plus a `raise` would have refused 9 % of the area of the default pin cell. Check: for each "clamp", read three things. (a) The length of the id list against the number of cuts. (b) Whether an edge was dropped. (c) The declared ambient set (`partition_of`, a box, a pitch). Then ask whether the exterior belongs to the PARTITION (the level set) or to the BOX (the domain). Related: the level map of a posed partition can belong to a group H other than the domain's G (the pin cell: G = Cartesian (x,y), H = the cylinder at the pin).

**D33 — Two designs for one law on a DEGENERATE form: prove first whether they agree in exact arithmetic, then test the guard at DEPTH 2.** (2026-12-21, W2a adjoint prototype review.) The "distribute the object vs value at the ends" fork was not about correctness: left-factor descent makes `B^H A^H = (AB)^H` EXACT for the MP section, and the fold only takes the law there, so the fork reduced to sections (kernel components), bits and object shape — EXCEPT where a second section is in use (`I.H = I` by SQ50 vs MP `P_V`): there the designs differ O(1) on the kernel coordinate (`[M]` 0 vs 5), so check every override section before claiming "equal in exact arithmetic". Laws on a radical hold in the QUOTIENT (`G(X−Y)=0`); a bitwise gate pins a section (I ↦ P_V vs I; A.H.H = P_W A P_V vs A). Second clause: a design that wraps COMPOSITES (value at ends) breaks a guard read at atoms by a stamp; the guard must be a SYNTHESISED attribute through the wrappers (`[M]` tree (b) refused 4 of 5 `((2f).H …).H` rows; the 12-line attribute fixed 5 of 5, census 365/365 bitwise). Instrument: the one-line mutation of the fold's return on a `git archive` copy, the census against the base pickle, then the depth-2 rows. Rider: `posed iff .H builds` where both read one function is D17's tautology.

**D32 — An "open end" flag on a partition owes its effect on the REGION COUNT, checked against every shipped witness.** (2026-12-15, W6 second check U4/U5.) "The last interval extends to +∞" reads two ways: the last breakpoint is replaced (count n−1) or one interval is added (count n). `pwr_pin_2d` (2 radii, 3 ids) needed the second reading; `ConcentricPinCell` (3 radii, 3 ids) and `IndicatorBasis` needed the first; the spec's gate passed under both. Clause not covered by D31 (which reads a clamp as an open cell but not whether opening adds a cell). Discriminator: invariance of the answer in the last breakpoint b (b = 1.2 vs 36.0).
