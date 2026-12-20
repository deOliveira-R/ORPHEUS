# W2a specification: operators on true ends, first half (ontology chart, wave W2; draft 2, 2026-12-20)

Status: SPECIFICATION, redrafted (draft 1 is `59c8b107a`) after the elegance cold read (11 MUST) and the structural check (10 MUST-FIX), under the orchestrator's rulings SQ1 to SQ16 and the maintainer's rulings W2-U7, W2-U8, W2-U9. Written on `refactor/ontology` at `4879442f3`; `git diff --stat 942b11844 HEAD -- orpheus tests tools` prints nothing `[M]` 2026-12-20, so every reading of the W2 dossier and the three instruments taken at `942b11844` holds at this tip, and the readings that matter for a done-when were re-run today (commands in section 3). Binding inputs: the plan `.claude/plans/ontology_chart.md` section "W2, opened 2026-12-19" (W2-U1 to W2-U9, W2-R1 to W2-R8); `scratch/ontology/w2/spec/rulings_spec.md` (SQ1 to SQ13; SQ14 to SQ16 are written into section 4); the two checks `scratch/ontology/w2/spec/review_elegance.md` and `scratch/ontology/w2/spec/check/report.md`; the real file sets of W6's tail, `scratch/ontology/w2/spec/check/c3_sets.json` (U9 439 files, U10 321 files `[M]` `check/c3_sets.out`). Probes of this draft: `/Users/rodrigo/git/nuclear/ORPHEUS/scratch/ontology/w2/spec/` (this draft's new ones: `p_across2.py`, `p_unified.py`, `plug2/unified_plug.py`, `p_census_redraft.py`, `p_census2.py`, `p_handheld.py`, `p_sets_redraft.py`).

**What W2a is.** The half of wave W2 whose units edit no test file in U9 or U10 (SQ10). It builds the operator mechanism the rest of the chart stands on: operators that store their two spaces, the identity and the zero as maps placed by their neighbours, the one adjoint relative to an identification, shortcuts that are exact because only descending operators reach them, and the tensor product of operators. It writes no transport atom's ends (W4, W2-R1) and no block operator, pullback pair, inverse, splitting or nullspace (W2b). The capability declaration (old unit A6) is not here (SQ11); it is W2b's, section 13.

**Markers** (`articulation` section 5). `[M]` measured, with the command or file; `[R]` reasoned, not measured; `[HYPOTHESIS]`; `[REFUTED YYYY-MM-DD]`. A bare number is measured. A gate's "first red" is `[M]` only where an input that exists in today's tree was run and read red; where the only red is that a name does not exist the text says "import-only red" and names the mutation that gives the gate teeth. No `[M]` stands on an absence without the positive control beside it. `W2-Un` is a ruling of the plan's W2 section, `W2-Rn` an orchestrator ruling of the same section, `SQn` a ruling in `rulings_spec.md` or section 4, `On` a ruling of the plan's first section.

**What a builder may read, and what a gate may open.** A builder works in a worktree without `scratch/` and reads the main checkout `/Users/rodrigo/git/nuclear/ORPHEUS` read-only by absolute path. No gate opens a file under `scratch/`: every population, seed and expected table is a tracked module under `tests/_harness/` or inside the gate file (unit A0).

**Words defined once.**

- **Ends.** The two spaces an operator maps between: domain (where its input lives) and codomain (where its output lives). An operator has *true ends* when both are declared and are the spaces the mathematics assigns it.
- **Variance.** The two labels a space carries per axis: the *kind* (M, a measure; F, a function) and the *chart* (d, density; i, integrated). `V.dual()` flips kind and chart; `V.riesz(on)` flips the chart on the labels `on` only.
- **Endomorphism.** An operator whose domain and codomain are the same space.
- **Placed, unplaced.** (W2-U7.) The identity and the zero act on every space by the same rule, so alone they name no space: an *unplaced* identity or zero has undetermined ends. A *placed* one has ends: `id_V : V -> V` (an ordinary endomorphism) and `0_{V,W} : V -> W`. Placement comes from a neighbour in a sum or a product, or is an explicit step (`placed_on`). The identity maps a space to itself only, so it cannot be placed on `V -> W` with `V != W`; the zero can be placed on any two spaces. One class each, before and after placement.
- **Identification.** A map between two different spaces that leaves the numbers unchanged and is a named object, never the identity (the albedo's outflow-to-inflow map). The Riesz maps are identifications: a space with a metric is identified with a partner space, the whole Riesz map `V -> V.dual()` or a partial one `V -> V.riesz(on)`; a pair of mutually inverse maps `(flat, sharp)`.
- **Kernel, quotient, live block, descent.** A space whose metric has zero weights has a kernel `K` of directions no pairing sees; the space is then the quotient `S/K`; the live block is the image of the projector `P = G^+ G`. An operator `A : S -> S'` *descends* to `A : S/K -> S'/K'` iff `A K` is contained in `K'` (W2-U8); it then maps the quotient to the quotient and nothing else is asked of it.
- **Adjoint relative to an identification.** (W2-U9.) For `A : V -> W` and identifications of each end with a partner space, `A^iota = sharp_iota . A^T . flat_iota`, defined iff `A` descends. `.H` is iota the whole Riesz map; the pairing adjoint is iota the partial maps.
- **Shortcut.** A method returning a stored object where a round trip would compute it (`A.H.H is A`). It is *exact* when the stored object and the computed round trip agree on the quotient.
- **Store, derive, delegate, unplaced.** The four ways an operator answers its ends: it *stores* them (a leaf), it *derives* them from operands or from one datum (a sum, a product, a leg), it *delegates* them to another object, or it is *unplaced* by law (the placeable classes of W2-U7).
- **Wave, unit, U9, U10.** `A0` to `A5` are this specification's units; U9 and U10 are W6's two remaining units (the mesh and the geometry rewrite) whose real file sets bound this wave.

---

## 1. Outcome and done-when

**Outcome.** Every concrete operator class defined in `numerics/` answers its ends by exactly one of store, derive, delegate or unplaced-by-law, and the classes that store do so through one mechanism; the identity and the zero are placed by their neighbours and `I + A` is refused for a non-endomorphism as the consequence; there is one adjoint, relative to an identification, whose single predicate (`posed`) refuses an operator with undeclared ends, one that lies across the pairing, and (A5) one that does not descend; shortcuts are taken only past that predicate and are exact by the law of a descending map; and `A (x) B` is one operator on `V (x) W`.

**The instrument.** One tracked script `tools/ontology/w2_donewhen.py` (unit A0) on the pattern of `tools/ontology/w6_donewhen.py`, run from a directory outside the repository as `ORPHEUS_TREE=<tree root> /Users/rodrigo/git/nuclear/ORPHEUS/.venv/bin/python -I <tree root>/tools/ontology/w2_donewhen.py`; it asserts `orpheus.__file__` lies under the tree and exits 0 (every target met), 1 (a target missed) or 2 (`CONTROL FAILED`: a planted positive control was not found by its predicate). Population: the mechanical walk of the subclasses of `LinearOperator` over `orpheus/` (79 classes, 69 concrete `[M]` `inst/m6_classes_O.json`), the instances reached on `tests/gates/cross_method/w1/_fixtures.py` plus the direct seeds (including the mesh-free `RealizedSum` seed, section 6.0). **The done-when counts the 31 concrete classes defined in `numerics/` (W2-R2, SQ12) and prints the 69 beside them.**

| id | predicate (what it counts) | reading today `[M]` | target after W2a | planted positive control |
|---|---|---|---|---|
| DW-A1 | end verdict per concrete class (worst over its instances: wrong space, wrong variance, no ends, undecided, FITS), over A0's population | script absent (import-only red). Scratch instrument, `ORPHEUS_TREE=$PWD .venv/bin/python -O scratch/ontology/w2/spec/inst/p_m6.py`, identical under plain: 69 classes FITS 15, wrong variance 22, wrong space 10, no ends 9, undecided 13; the 31 `numerics/` classes FITS 8, no ends 8, wrong variance 6, wrong space 6, undecided 3 (`inst/m6_O.log`, `inst/m6_plain.log`). Fixtures-only population: 68 of 69 reached (`RealizedSum` lost), FITS 14 | the verdict counts are pinned as a RECORD (section 6.0), and each later unit states the delta it moves (section 7): after A2 the `no ends` reading of a placeable class is read `unplaced`; the 22 wrong-variance classes are W4's and do not move | a synthetic `A : V -> W` declaring `(W, V)` is read `wrong space`; `(V, V.dual())` read `wrong variance`; literal `None` ends read `no ends`; 3 of 3 |
| DW-A2 | concrete classes whose instances read `no ends` and that are not subclasses of `PointwiseOperator` | 4 of 9 no-ends classes: `RadialCharacteristicReconstruction`, `RankOneOperator`, `TensorProductOperator`, `TraceRestrictionOperator` (the other five are `ConstantMultiplier`, `DiagonalOperator`, `IdentityOperator`, `PointwiseOperator`, `ZeroOperator`) `[M]` `m6_O.log` and the runtime `issubclass` reading of section 3.4 (the five: `ConstantMultiplier`, `DiagonalOperator`, `IdentityOperator`, `PointwiseOperator`, `ZeroOperator`) | 1 (`RadialCharacteristicReconstruction`, a U10 file, W2b); `TensorProductOperator` reads FITS once its factors do `[R]` | a planted operator with literal `None` ends that is not a `PointwiseOperator` is found as the 5th |
| DW-A3 | `numerics/` classes whose body assigns `self._domain` or `self._codomain` by hand (AST) | 8 of 8: `SparseAssembledOperator`, `CoupledOperator`, `SystemRestrictionOperator`, `PermutationOperator`, `TraceRestrictionOperator`, `CrossGramInverse`, `OperatorSum`, `ZeroMorphism` `[M]` `p_handheld.py` (planted control class found 1 of 1) | 2 of 8: `CoupledOperator`, `SystemRestrictionOperator`, named, W2b's; and the classes that hold the stored-ends mechanism (`issubclass(cls, StoredEndsOperator)`, 0 today because the class does not exist) are the 5 storing leaves `SparseAssembledOperator`, `PermutationOperator`, `TraceRestrictionOperator`, `CrossGramInverse`, `ZeroMorphism` plus `RankOneOperator`: 6; `OperatorSum` derives its ends | the planted class of `p_handheld.py`, found as the 9th |
| DW-A4 | the sum law: `I + A` for `A : V -> W`, `Ab + I` for `Ab : V -> V*`, `0 + A`, `I + B` for an endomorphism `B` | `I + A` builds as `OperatorSum` and its apply raises `ValueError`; `Ab + I` builds and applies silently; `0 + A` and `I + B` build `[M]` `inst/disc_O.log` lines 18, 19, 46, plain identical | the first two refused at construction (`IncompatibleOperatorComposition`), the last two build | the first two inputs, both must be refused |
| DW-A5 | definitions of `ConstantMultiplier`; its `isinstance` readers | 1 class definition, 0 constructions, 2 readers (`tests/gates/numerics/test_dual_metric.py:608,624`, a file in neither U9 nor U10) `[M]` AST `p_census_redraft.py` (calls and `isinstance` arguments; subclass relations by runtime `issubclass`, section 3.4) | 0 and 0 outside the history paragraph of `operator_algebra.rst` | a planted `ConstantMultiplier` in a fixture module is found |
| DW-A6 | SA-6 (3 atoms) and NM-3 (with its control NM-3c), strict xfail | `hasattr(DualPairing, 'adjoint')` False; SA-6 and NM-3 strict xfail; with a prototype adjoint the SA-6 body passes 3 of 3 and with the prototype refusal the NM-3 body passes, both interpreters `[M]` `check/small1.log`, `small2.log` | the 4 markers removed, 4 rows green, both interpreters | the prototype itself; mutation in 6.3 |
| DW-A7 | across-pairing refusal: instances (all, structural plus derived) whose `.H` the unified predicate refuses | the 4171 instances of the instrument's population (696 structural, 3475 derived), 1118 have `codomain == domain.dual()` (`RieszLowerOperator` 559, `RieszRaiseOperator` 559); the door-only refusal would refuse all 1118 `[M]` `p_unified.py`, both modes | 0 of the 1118 refused, 1 of 1 planted generic `V -> V*` operator refused; `posed` True and `.H` raises on 0 of 4149 adjointable instances `[M]`; `posed` False and `.H` builds on 0 (today 2 of 4149, section 3.1) | the planted `V -> V*` operator |
| DW-A8 | `tests/gates/numerics/test_dual_metric.py` (84 rows; legs, `.H` of legs, dual of a leg) under the unified predicate patched into `posed` | 84 of 84 pass with the patch, `-O` and plain `[M]` `plug2/unified_plug.py`, `pytest tests/gates/numerics/test_dual_metric.py`; the refusal that tests `codomain == domain.dual()` at the door alone reddens 7 of 84 `[M]` `check/c4_refusal_blast.out` | 84 of 84 | the 7-red plug of the checker |
| DW-A9 | the shortcut table S1 to S27 on a singular space | whole chart 7 inexact; live block 1 inexact (S4, 6.41e-2, the two-sided reading); full rank 25 of 27 exact `[M]` `inst/p_m5.py` `-O`, `m5_O.log` | every S-row is exact or refused at the one door, read by A0's codomain-side column, whose today-reading is owed to A0's first measurement (section 3.2) `[R]` | the #705 operator |
| DW-A10 | the #705 control | `A.H` builds, `A.H.H is A`, double adjoint differs 1.0032139 whole chart (both interpreters) `[M]` `inst/p_705.py`; its two-sided live-block deviation is 0 and its codomain-side deviation 0.7 (`review_elegance.md` M5, `/private/tmp/claude-501/ee/p705b.py`) | `A.H` refuses with `MissingAdjoint` (the operator does not descend) | the same operator |
| DW-A11 | ported shortcut gate | 13 of 92 pass `[M]` `check/ported_red.out` (79 fail: `project_live` 14 functions, `_resolved_metric` 2, `DenseMetric(side=)` 3) | 92 of 92 green, both interpreters | the branch file's own D-rows |
| DW-A12 | tensor product of operators on distinct spaces | `A & B` refused `requires equal domains` `[M]` `p_a4_red.py` | built, with the law `(A (x) B)(x (x) y) = Ax (x) By` to 64 eps | factors swapped; one matrix transposed |

Rows DW-A4, DW-A5, DW-A6 and DW-A12 are designed red: each moves by one unit and none is pinned by a non-goal. The transport classes reading `wrong variance` (22 of 69) are W4's; the plan's "64 of 64 FIT" is not an acceptance test of W2a (section 10.2).

---

## 2. The concepts

### 2.1 Stored ends: a property of leaves (W2-U1; elegance M1, M2)

An operator answers its ends in one of four ways (words above). Today `numerics/` has 8 classes that assign `self._domain`/`self._codomain` by hand (DW-A3) and `transport/operators/bound_operator.py::BoundOperator` holds the mechanism for transport atoms: a keyword-only dataclass with `domain` and `codomain` realized as write-once properties, plus an energy-extent check `_assert_energy_extent_both_ends`.

The mechanism is a class `StoredEndsOperator` defined **in `numerics/operator.py`, directly after `LinearOperator`** (M1: `operator.py` already holds the contract, and the classes defined there (`ZeroMorphism`, the legs) subclass the mechanism, so a separate module would be imported by `operator.py` at load and itself import `operator.py`, a cycle that is order-dependent). It holds the two ends as keyword-only, write-once data (the `_write_once_end` of the transport class, moved), required at construction. `LinearOperator` stays the contract and does not become a base class. Only the leaves that store use it: `SparseAssembledOperator`, `PermutationOperator`, `TraceRestrictionOperator`, `CrossGramInverse`, `ZeroMorphism`, and `RankOneOperator` (which stores none today). Sums, products, tensor products, adjoints and the Riesz legs derive their ends (sums and products from operands, legs from the identification that mints them); `OperatorSum`, which hand-holds the agreed ends today, derives them on read like `OperatorProduct`. `IdentityOperator`, `ZeroOperator` and the unplaced field are the fourth category.

The transport class stays, as `class BoundOperator(StoredEndsOperator)` in its present module, holding only what is transport's (the extent check). It adds no storage and no spelling of the ends (SQ15; gate G1b asserts it by AST). Its concept comment becomes `role: arm` of concept `ends`, whose head moves to `StoredEndsOperator` (one head, no twin). The retirement of the subclass waits for U9b because `tests/gates/transport/test_bulk_lift.py` (a U9 file) imports it from that path and subclasses it twice (`[M]` `grep -n BoundOperator` on the file: lines 54, 240, 266); it is tagged `ELEGANCE-DEBT[ends] W2b`.

### 2.2 The identity, the zero and the field: maps placed by neighbours (W2-U7, W2-U8; elegance M8, M11)

`PointwiseOperator` is read as what it is mathematically: multiplication by a function. The constant functions 1 and 0 live on every space, so `IdentityOperator` and `ZeroOperator` are unplaced until a neighbour or an explicit `placed_on` gives them a space; a coefficient field `f` lives on one space (W2-U6), so a `DiagonalOperator` names its space, and its space stays optional in W2a only as the tagged interim of SQ5. `PointwiseOperator` is therefore the one class of the concept `multiplier` (its head), with `IdentityOperator`, `ZeroOperator` and `DiagonalOperator` its members; `ConstantMultiplier` (0 constructions, 1 definition, `IdentityOperator` and `ZeroOperator` its subclasses `[M]` `p_census_redraft.py`) retires, because `c I` is the sum `OperatorSum` of one identity term with coefficient `c` (what `2.5 * IdentityOperator()` builds today).

One predicate answers "is this a placeable operator whose space is still undetermined": `unplaced(op)`, a module function in `operator.py` (true iff the operator is a `PointwiseOperator` and its ends are `None`). It replaces the four `isinstance(..., PointwiseOperator)` readers of `operator.py` (`_zero_of` at 1719, `OperatorProduct`'s adjacency loop at 2055 and its two end properties at 2075 and 2082 `[M]` AST `p_census_redraft.py`) and the sum law, so a placed `DiagonalOperator` is no longer skipped in a product while an unplaced one is. Each placeable class owns `placed_on(domain, codomain)`: `IdentityOperator` refuses `domain != codomain` (the identity maps a space to itself only); `ZeroOperator` accepts any pair; `DiagonalOperator` accepts an endomorphism of the space its coefficient lives on. A sum asks each unplaced operand to place itself on the ends the placed operands agree on; a product's unplaced factor takes the space its placed neighbours already agree on (composition adjacency, existing); the operands themselves are not rewritten (a rewrite would change the content key that `_KeyedEquality` hashes). The product law adds no refusal beyond the adjacency check that exists: of the 68 `OperatorProduct` instances of the 4171, 1 holds an unplaced `PointwiseOperator` factor and its placed neighbours disagree on that factor's space in 0 of 1, and 0 of the 64 `PointwiseOperator` instances declare ends today, so switching the four readers from `isinstance` to `unplaced` changes no reading of today's population `[M]` `p_checks.py` (a) (planted `A @ IdentityOperator()` found as a product with an unplaced factor, 1 of 1). `I + A` for `A : V -> W` is then refused as a consequence of `id` being `V -> V`, and `Ab + I` for `Ab : V -> V*` likewise; there is no separate guard.

`ZeroMorphism` is the zero placed on two spaces (today it is a `LinearOperator` and not a `PointwiseOperator`, where `IdentityOperator` and `ZeroOperator` are subclasses of `ConstantMultiplier` `[M]` runtime `issubclass`, section 3.4); it is `ZeroOperator`'s placed state. Whether a zero placed on `V -> W` with `V != W` still belongs under `multiplier` (it is multiplication by a function only when `V = W`) is section 10, Q4; A2 changes nothing about where the unplaced zero stands. Both names have readers in U9 and U10 test files (section 13), so W2a gives `ZeroOperator` the placed form (`ZeroOperator.between(V, W)`; the class holds one placement datum and derives both ends from it, as `IdentityOperator` does) and leaves `ZeroMorphism` standing under `ELEGANCE-DEBT[zero] W2b`, naming the unit that deletes it; its 5 production call sites (`operator.py` 3, `kernel_projection_gauge.py` 1, `sn/boundary/realized_operators.py` 1) and 10 test calls (`test_linear_combination.py` 4, `test_zero_operator_spaces.py` 6) become `ZeroOperator.between(...)` there. `.H` of `c I` after `ConstantMultiplier` retires: `OperatorSum.is_metric_free_adjoint` folds its terms, so `(2.5 I).H` builds an `AdjointOperator` wrapper rather than the sum (S12); `I.H is I` holds `[M]` `/private/tmp/claude-501/ee/prod.py` (elegance). The unit law `I . A = A` is not normalised by `composition` (it keeps `I` as a factor where `linear_combination` absorbs 0); this is stated, not changed.

### 2.3 One adjoint, relative to an identification (W2-U9, SQ1; elegance M3, M4, M6, M7, S2, S3)

`A^iota = sharp_iota . A^T . flat_iota` is one object. The class is `AdjointOperator`, parameterised by the identification of each end; nothing is minted beside it (no `PairingAdjoint`, no second class with a second involution shortcut), and no new concept head. `.H` is iota the whole Riesz map; the pairing adjoint `DualPairing.adjoint(op)` is iota the partial maps `Lower(V*, on)`, `Raise(W*, on)`, and equals `A.dual()` with the partial legs. The legs `RieszLowerOperator` and `RieszRaiseOperator` are the identification's two faces; they derive their second end from the identification (a leg is `V -> partner`), the whole identification having the partner `V.dual()` and a partial one `V.riesz(on)` (SQ1; W1's law L10, "two morphisms with different codomains", read forward). The legs are not parameterised by an optional `on` (`on=None` would mean "the other morphism" and `on=all labels` would give `riesz()`, not `dual()`, S3): a leg is built from an identification value, and the whole and partial identifications are two constructors of it.

**One predicate.** The adjoint door and the capability read the same function. Today `posed(op)` is true iff both ends are declared or `is_metric_free_adjoint`; `AdjointOperator.__init__` reads it. The redraft extends `posed` to return its reason, `adjoint_refusal(op) -> Optional[Refusal]`, `posed(op) = adjoint_refusal(op) is None`, and the door raises the refusal's message, so `posed` cannot read True while `.H` raises (M4). The refusals, in order: (1) an end undeclared and the adjoint not metric-free; (2) the operator lies *across the pairing*: its codomain is the partner of its domain under the identification asked (`codomain == domain.dual()` for `.H`, and per label `codomain.riesz(on)`-partner for the partial one, SQ2) and the operator is not itself that identification, in which case the pairing owns the adjoint (`A^T`, no legs) and the message names `DualPairing`; (3) (A5) the operator does not descend. The exemption in (2) is the derived fact that a leg or an identification is its own identification: `identifies(op)` is true for the legs and is folded through `_DualOperator`, `InverseOperator` and `AdjointOperator` (the dual, the inverse and the adjoint of an identification identify: `♭.H = ♯`), by the same fold as `is_metric_free_adjoint`. A Riesz leg's adjoint is the other leg by definition, so true-ends R11 ("`.H` refuses on `V -> V*`") is amended by this derived exception and not by a table (W2-U9).

**What this is not.** The refusal is not `codomain == domain.dual()` at the door alone, which reddens 7 of 84 rows of `test_dual_metric.py` and refuses the 1118 leg instances the first count skipped (section 3.1). Whether `identifies` is the right shape (a class-declared capability folded through wrappers, as built) or a typed object that stamps the operators it mints is section 10, Q1.

**The kernel condition is descent and has one door.** (W2-U8, A5.) The check lives in refusal (3), where the adjoint relative to a form-bearing identification is formed. `_DualOperator` gets no door (M6): the plain transpose is metric-free and exact on every row of the shortcut table, leaking operators included (`m5_O.log` S2, S5). The leaf test is exact (apply `A` to each column of the domain's kernel basis and require the image's codomain-side live part to vanish: `P_W A (I - P_V) = 0`); for a word in sums, products and tensors the derived verdict is an IMPLICATION, gated as `derived True => exact True` on every row, with a witness row where the derived verdict is False and the exact test True (a leaking `A` against a zero factor, or two separately built operators summing to the zero map), and a derived False falls back to the exact test (M7). Every shortcut is exact by the law of a descending map: `A.H.H is A`, `A.dual().dual() is A` and the swap `(A*)^-1 = (A^-1)*` are taken only past the door, and S4's swap, which today returns a stored object that differs from the computed one by 6.41e-2, refuses when `inner.inverse()` does not descend.

### 2.4 The tensor product of operators (W2-U4; elegance M9)

For `A : V1 -> W1` and `B : V2 -> W2` over distinct factors, `A (x) B : V1 (x) V2 -> W1 (x) W2`, `(A (x) B)(x (x) y) = Ax (x) By`; ends indexed by factor in factor order. A whole-space axis operator (`PermutationOperator(axis=...)`, `DiagonalOperator(axis=...)`, `TraceRestrictionOperator(..., axis, ...)`: ends the whole space, acting on one axis) is `A_k (x) id_rest`, where the identity factors are placed identities (W2-U7). Today `TensorProductOperator` is that case only: it applies the factors sequentially and its ends are the one space all factors agree on (`_agreed_space`, `operator.py:158`; 2783 onwards). W2a builds the product form (factors on distinct spaces) beside the axis form under one class and states the identity that connects them: for factors on one whole space, the sequential application equals the application of the lifted product (a gate, 6.5). That the class holds two forms dispatched by whether the factor ends agree or are disjoint is a conditional the redraft names and tags `ELEGANCE-DEBT[ends] W2b`; its retirement is the re-spelling of the `axis=` operators as lifts, which touches 136 `DiagonalOperator(` calls in 19 files (Q3). An unplaced factor in the axis form is accepted as today (it contributes nothing and takes its ends from a neighbour), because six U9/U10 test files pin `X & IdentityOperator()` (section 13); in the product form a factor must be placed (a factor with no space cannot make `V1 (x) V2`), refused at construction. A direct-sum factor is refused by name under `SCOPE-BOUNDARY[guard]` naming W2b's block operator (SQ4), at the one door of the product; `_agreed_space`, shared with the sum, is not a second door (N4).

---

## 3. What the measurements forced into the design

All readings at `4879442f3` (orpheus, tests and tools unchanged since `942b11844`), run 2026-12-20 unless a row says otherwise; both interpreters (`-O` and plain) unless stated.

### 3.1 The across-pairing refusal and the legs

- Spaces `[M]` `p_spaces.py`: `V.riesz() == V.dual()` False; the Klein law `V.riesz(on).dual() == V.dual().riesz(on)` True; `DualPairing(left, on).right = left.riesz(on).dual()`.
- The first count, "0 of 606 structural instances with both ends have `codomain == domain.dual()`" (`p_across.py`), walked `derive=False` and so skipped the whole-space legs that live inside every `AdjointOperator`: 1118 instances, every one `V -> V.dual()` `[M]` `check/c4_riesz_h.py`. The population here is the instrument's (the structural walk `Walker(derive=False)` then one derived pass `.H`, `.inverse()`, `.dual()` per instance: 4171 instances, 696 structural, 3475 derived, `inst/p_m6.py`); a first attempt with `Walker(derive=True)` (derivations of derivations) hit the walker's 20000-node cap, 20001 instances of which 11021 had the codomain the dual of the domain (`RieszLowerOperator` 2258, `RieszRaiseOperator` 2257, `AdjointOperator` 2887, `_DualOperator` 3619) and `.H` built on all 11021, `[M]` `p_across2.py`; it is recorded as a truncated population, not a denominator, and it shows that the exemption must fold through the adjoint of a leg too (`♭.H = ♯`). On the instrument's population: 1118 of 4171 have the codomain the dual of the domain, all legs (559 and 559).
- The redrafted predicate (`posed_new(op) = posed(op) and (not across(op) or identifies(op))`) on the same 4171 instances, with the planted generic `V -> V*` operator as the positive control: across 1118, refused 0 of 1118 (all identifications); of 4149 adjointable instances, `posed_new` True while `.H` raises 0, `posed_new` False while `.H` builds 2 (both are `AdjointOperator` instances with ends `None` over an `OperatorSum` with ends `None` whose `is_metric_free_adjoint` is True; `.H` is the stored inner; `posed` without the new clause reads False on them too, so the mismatch is today's: the wrapper does not inherit its inner's metric-freeness. A3 makes `AdjointOperator.is_metric_free_adjoint` fold its inner's, a declaration of the family of the existing folds, so `posed` reads True on them and no refusal is added `[M]` `p_checks.py` (d), both modes; gate G3g); the planted operator is refused (`MissingAdjoint`, `posed_new` False) 1 of 1 `[M]` `p_unified.py` (`unified_-O.log`, `unified_plain.log`, identical).
- `tests/gates/numerics/test_dual_metric.py`, 84 rows (legs, `.H` of legs, `H2` the dual of a lowering), with the predicate patched into `posed` and the door's refusal message naming `DualPairing`: 84 passed, `-O` and plain `[M]` `PYTHONPATH=scratch/ontology/w2/spec/plug2 .venv/bin/python [-O] -m pytest -p no:cacheprovider --color=no -p unified_plug tests/gates/numerics/test_dual_metric.py`. A first plug that raised its own message failed `test_Q2b_a_field_multiplier_has_no_spaceless_adjoint` (a regex on the message) and was corrected: a plug artefact, recorded because it shows the door must reuse the existing refusal text for the cases it does not change.
- The exemption's fold is active: on two legs, every word of length 1 to 3 over `.H`, `.dual()`, `.inverse()` that builds (28 words) has codomain the dual of its domain, is identifying by the fold, and its `.H` builds under the patched predicate (0 across-but-not-identifying, 0 raising) `[M]` `p_checks.py` (c). In the instrument's 4171 the only across instances are the bare legs, so the fold activates 0 times there; it activates on words, which the 20001-instance deep walk reached.
- SA-6's body with the plug imported: 3 of 3 pass, `-O` and plain `[M]` `proto/p_a3_sa6.py` run through `runpy` after `import unified_plug`.
- NM-3 under the same plug: `test_nm3_hilbert_adjoint_refuses_across_sides` prints `XPASS(strict)` (`-rxX`) and so fails as a flip, 1 of 1, both modes, with the plug; without the plug 2 passed, 3 xfailed, both modes `[M]` `tests/gates/numerics/test_true_ends_member_seam.py`. A plug whose message does not contain `DualPairing` leaves NM-3 xfailed (the row asserts the fragment `H_REFUSAL_FRAGMENT`), so the refusal text is part of the specification.
- SA-6 body under the prototype `DualPairing.adjoint`: 3 of 3 pass, both modes `[M]` `proto/p_a3_sa6.py`; the checker reproduced it (`check/small1.log`, `check/small2.log`).
- `.H` rows on the fixtures: 425 built, 409 with a label shared by the two ends and 0 differing in kind or chart on it, 16 with no shared label `[M]` `check/c1_H425.out` (the checker's regex `(\w+)\[[\dx]+\]:([MF][di])`; the draft's own regex was not recorded). The 16 are 14 frame analysis and reconstruction adjoints between `angular` and a `legendre` or `harmonic` head, and 2 with `None` ends: they are not refused by the across predicate (their ends are not each other's partner), and a gate row pins their admission *by that reason* (the codomain is not the partner), not by the absence of a shared label (N5).

### 3.2 The shortcut table and the live-block instrument

`inst/p_m5.py` (S1 to S27 on three spaces plus a contracted-axis one): full rank 25 of 27 exact (S19, S26 not testable); singular whole chart 7 inexact (S1, S4, S9, S10, S21, S22, S23); live block 1 inexact (S4, 6.41e-2) `[M]` `m5_O.log`, plain identical. The instrument's live block restricts both inputs and outputs (`p_m5.py` `live_idx`), so the computed double adjoint `P_W A P_V` always equals `A` there, leak or not (`review_elegance.md` M5: `diag(1,1,0)` for #705's operator, two-sided deviation 0.0, codomain-side `|P (M - A)|` 0.7, equal to the leak `|P A (I-P)|`). The reading DW-A9 should use is the codomain-side one, `|P_W (computed - stored)|`, a single definition written once in A0 and used before and after. The 6.41e-2 of S4 quoted throughout is the instrument's two-sided reading; S4 is the inverse swap, not the double adjoint, so it need not be zero on the two-sided block and is not; whether the codomain-side column reads the same is not measured and is the first measurement of A0 (`p_m5.py` has no such column) `[R]`. The shortcut is exact for every descending operator (S4's "A keeps the kernel" reads 1.11e-16), so the refusal at the door is the whole condition (W2-U8).

### 3.3 The Step A rows and the ported gate

`pytest --collect-only -q -m xfail <file>` per file, `-O`: 130 collected xfail items in the five files that carry the reason `#707 Step A` (`sn/test_true_ends_step_a.py` 100, `cross_method/test_source_chart_law.py` 22, `numerics/test_true_ends_member_seam.py` 3, `cross_method/test_member_seam_builders.py` 3, `diffusion/test_true_ends_step_a.py` 2) `[M]` `check/c4_collect.out`; 11 tracked files carry the string, 6 of them collect none. W2a flips 4 (SA-6 x3, NM-3). SA-5 (25 rows) waits on W4's atoms; SA-7, SA-8 call `pairing` on members of a direct sum (W5). The ported gate `fix/predicted-shortcuts:tests/gates/numerics/test_shortcut_prediction.py` (734 lines, byte-equal copy) collects 92 rows here: 13 pass, 79 fail (19 of 29 functions: `project_live` 14, `_resolved_metric` 2, `DenseMetric(side=)` 3) `[M]` `check/ported_red.out`. The branch's other hunks: `numerics/metric.py` +91, `numerics/spaces/full_field_space.py` +51, `diffusion/augmented_mesh.py` +11, `sn/problem.py` +12, `numerics/coupled_system.py` +22, `transport/full_field.py` +1, and deltas in `test_dual_metric.py`, `test_linear_combination.py`, `test_operator_capability_predicates.py`, `test_riesz_legs.py` `[M]` `git diff --stat a00539f40 fix/predicted-shortcuts` (checker). A5 takes `metric.py`'s verb and the gate file; `full_field_space.py` and the three hub files (U9/U10 or W2b) are left to W2b.

### 3.4 Call sites and readers (AST, `p_census_redraft.py`, `p_census2.py`, `census2.out`)

Constructions in `orpheus/`, `tests/`, `tools/`: `ZeroOperator(` 36 calls in 11 files (1 production, `operator.py`), `ZeroMorphism(` 15 in 5 files (5 production), `IdentityOperator(` 101 in 24 files (7 production calls in 5 files: `diffusion/boundary_realizer.py`, `operator.py` x3, `sn/boundary/realized_operators.py`, `sn/solver.py`, `transport/operators/isotropic_transfer.py`), `ConstantMultiplier(` 0, `PointwiseOperator(` 0, `DiagonalOperator(` 136 in 19 files (production: `numerics/trace.py`, `transport/operators/multiplication_operator.py`), `TensorProductOperator(` 8 in 5 files (production: 2, inside `operator.py`). `isinstance`/`issubclass` readers: `PointwiseOperator` 5 (4 in `operator.py`, 1 in `test_zero_operator_spaces.py:196`), `ZeroOperator` 3, `ZeroMorphism` 7, `IdentityOperator` 7, `ConstantMultiplier` 2, `TensorProductOperator` 15. The AST subclass line of `p_census_redraft.py` prints `[]` for `ConstantMultiplier` because the bases are written subscripted (`ConstantMultiplier[Domain]`), so the subclass relations are read at runtime: `issubclass(IdentityOperator, ConstantMultiplier)` True, `issubclass(ZeroOperator, ConstantMultiplier)` True, `issubclass(ConstantMultiplier, PointwiseOperator)` True, `issubclass(DiagonalOperator, PointwiseOperator)` True, `issubclass(ZeroMorphism, PointwiseOperator)` False `[M]` one interpreter run outside the repository. `ConstantMultiplier` has 1 instance in the instrument's population, built by the instrument's own `seeds.py` (no `orpheus/`, `tests/` or `tools/` call: AST 0); A0's tracked seeds do not build it, since A2 retires the class.

### 3.5 Import layout

The stored-ends mechanism sits in the module that already holds the contract, so no new `numerics/` edge exists. The two-line probe of the proposed layout, run in the builder's tree before the merge, imports each of `orpheus.numerics.operator`, `elementary_operators`, `assembled_operator`, `frame_faces`, `pairing` and `orpheus.transport.operators.bound_operator` first in a fresh interpreter (`python -c "import <module>"`); today all six import first without error `[M]` `/tmp` run, 6 of 6. That reading is not evidence for the layout by itself (the layout does not exist yet), so the layout is modelled in a scratch package (`scratch/ontology/w2/spec/m1pkg/ok/layout`: the contract, the mechanism and a hand-`__init__` leaf `ZeroMorphism` in one module `operator.py`; a leaf module `elementary.py`; a transport-like subclass module `transport.py`): each of the three imports first without error, 3 of 3, `-O` and plain; the review's cyclic layout (`m1pkg/cyc/layout`: the mechanism in `bound.py` importing the contract, `operator.py` importing it mid-module) imports with `layout.operator` first and raises `ImportError ... partially initialized module` with `layout.bound` first, in both modes, which is the positive control `[M]`. Gate G1c plants the cyclic two-module model of the review as its positive control (importing the contract-side module first succeeds and the base-side module first raises `ImportError ... partially initialized module` `[M]` `review_elegance.md` M1, plain `python3`).

---

## 4. The rulings, as they bind the units

| ruling | binds | where |
|---|---|---|
| W2-U1 stored ends one mechanism in `numerics/`; `LinearOperator` stays the contract | A1 | 2.1, 6.1 |
| W2-U2 capability one declaration | not W2a (SQ11): W2b | 13 |
| W2-U3 a space with a kernel is the quotient; restated by W2-U8 | A5 | 2.3, 6.4 |
| W2-U4 `A (x) B` on `V (x) W`; per-axis form its case | A4 | 2.4, 6.5 |
| W2-U5 `InnerProductFunctional` onto the retraction family | W2b | 13 |
| W2-U6 field declares its space; albedo named by W2, built by W7; three omissions declare ends | A1 (omissions), A2 (field interim, albedo named) | 2.2, 6.2 |
| W2-U7 one identity, one zero, placed by neighbours; an identification is a named object | A2 | 2.2, 6.2 |
| W2-U8 an operator between spaces with kernels must descend; shortcut exactness a consequence | A5 | 2.3, 6.4 |
| W2-U9 one adjoint relative to an identification; a leg is its own identification | A3 | 2.3, 6.3 |
| W2-R1 transport atoms re-bound in W4 | A1 edits `transport/operators/bound_operator.py` and `isotropic_transfer.py:523` only | 6.1 |
| W2-R2 done-when against an instrument; the `numerics/` classes | section 1 | 1 |
| W2-R3 no unit edits a U9 or U10 file before that unit merges | sections 7, 13 | 7 |
| W2-R4 shared ledgers, the second-merging lane rebuilds | section 9 | 9 |
| SQ1 two families of legs; SQ2 across-pairing predicate, 0 refused of today's mints, flips NM-3 and SA-6, SA-5 waits on W4 | A3 | 2.3, 6.3 |
| SQ3 an unplaced factor is refused; SQ4 one `TensorSpace`, direct-sum factor refused by name; SQ5 field space optional as tagged debt; SQ6 albedo named in the theory page, tag by W2b | A4 (SQ4), A2 (SQ5, SQ6); SQ3 staged to W2b by SQ16 | 6.5, 6.2, 13 |
| SQ10 a W2a unit edits no test file in U9 or U10 (theory pages allowed); SQ11 capability out; SQ12 instruments merge first and alone, DW-A1 population the 31 | whole document | 7 |
| SQ14 the pinned counts inside `tests/gates/test_concept_table.py` are ledger content under W2-R4: a unit may change the pinned number on its own line, no other line of that file | every unit that moves a head | 9, 11 |
| SQ15 the stored-ends mechanism in `numerics/operator.py`; the transport class is a subclass holding only the extent check, `ELEGANCE-DEBT[ends] W2b`, no second storage (gate by AST); two heads of one concept would be a twin row | A1 | 2.1, 6.1 |
| SQ16 `ZeroOperator` gains the placed form now; `ZeroMorphism`'s retirement and the refusal of an unplaced factor go to W2b after U9b, tagged, each listed with its blocking test file; the interim is on the path, never a structure W2b tears out | A2, A4 | 2.2, 13 |
| O18 `derivations/` closed; O21 O34 acyclic concept graph; O22 O30 O36 one head per concept; O37 O38 the `operator` sub-kind | A1, A2, A3 | 9 |
| W1 ruling 2026-11-24: verbs recurse over the arms | A3, A4 | 2.3, 2.4 |

---

## 5. Obligations that cross units

1. **Both interpreters.** Every gate runs under `-O` and plain; each G-row says class U (unconditional) or class D (verdict branches on `__debug__`). A refusal of a malformed construction under `if __debug__:` is class D with both readings stated.
2. **No gate compares a thing with itself.** The oracle of a law is built by a different derivation (a dense matrix from `apply` on unit vectors, a numpy closed form from the quadrature's weights read in numpy). Where two sides share an upstream the gate names it and is rejected (X4). A derived verdict is gated as IMPLYING the exact test, never as equal to it (M7).
3. **Hand-encoded pins are never produced by the code under test.** A0's expected sets are literals; a pin is labelled RECORD (the value is the tip's reading) or LAW (a derivation states it); only the ledgers of section 9 have a regeneration tool.
4. **The test-builder rule** (maintainer 2026-12-19; R35 of `scratch/ontology/w6/open/U9/rulings_U9.md`). New and re-pointed construction goes through builders in `tests/_harness/operator_spaces.py` (minted by A1; imported by A2 to A4), never repeated constructor calls; a test whose subject is the constructor spells it. A0's `tests/_harness/operator_ends.py` holds the instruments and imports no builder. No W2a builder calls a mesh constructor.
5. **Ledger rule (W2-R4, SQ14).** `concept_table.toml`, `concept_debt.toml`, `concept_seed.toml`, `tools/ci/gate_lists/*.txt`, `SIZES`/`N_PATHS` in `tests/gates/tools/test_gate_lists.py`, and the pinned head count `len(heads) == 66` in `tests/gates/test_concept_table.py:190` are edited by a unit on its own line and regenerated by tool; the lane merging second reconciles at its rebase. The three `.toml` files are in both U9 and U10, and `test_concept_table.py` is in U9 `[M]` `p_sets_redraft.py`.
6. **A prototype is not a witness.** The probes of section 3 measure that a design passes; the unit is gated by the rows themselves with their markers removed, and by its mutation battery.
7. **A gate opens nothing under `scratch/`**; the reading of `_fixtures.py` by A0 is by import.
8. **Harness rule `rests_on`:** a new gate row whose truth rests on another gate declares it as the Step A rows do.
9. **No unit edits a test file in U9 or U10** (SQ10). A unit that would break one stops and reports (`NEEDS:`); it does not patch it. The builder runs `p_sets_redraft.py` on its own file list at its opening and on its diff before it returns.

---

## 6. The units

Six units: **A0** the instruments; **A1** stored ends and the three omissions; **A2** the identity, the zero and the sum law; **A3** the one adjoint (the identification, the across-pairing refusal, SA-6, NM-3); **A5** descent and shortcuts (the kernel door, the port, #705, S4); **A4** the tensor product. (A5 keeps its number from draft 1; the build order is A0, A1, A2, A3, A5, A4; the old A6 left, SQ11.) Each file list is checked against the real U9 and U10 sets by `scratch/ontology/w2/spec/p_sets_redraft.py` (output `sets_final.out`); the per-unit result is section 7.

### 6.0 A0 `ends-instruments` (wave 1, alone; SQ12)

**Outcome.** The measurements of the W2 opening become tracked code: one walker, one verdict function, one end-pattern table, one shortcut table with its codomain-side reading, one pinned set of readings, and one script that prints the rows of section 1.

**Depends on.** Nothing. Merges first and alone; every later unit depends on it and edits its files serially (SQ12).

**Files.** New: `tools/ontology/w2_donewhen.py`, `tests/_harness/operator_ends.py`, `tests/gates/numerics/test_operator_ends.py`, `tests/gates/tools/test_w2_donewhen.py`. Edited ledgers: `tools/ci/gate_lists/generators.txt`, `tools/ci/gate_lists/space_algebra.txt`, `tests/gates/tools/test_gate_lists.py` (pins). Read by import, edited by none: `tests/gates/cross_method/w1/_fixtures.py` (U9, U10), `tests/gates/sn/architecture/_realized_boundary_helpers.py` (U10). Docs: `docs/theory/foundations/operator_algebra.rst` (U9: prose merges at the rebase, SQ10), section "The ends census". Head delta 0.

**Design.**
- Population: the mechanical walk of `LinearOperator`'s subclasses (79, 69 concrete); the registry cross-check: 94 class-comment lines read exactly `kind: morphism.operator` (a one-line regex), 6 more classes carry multi-line headers so a header-line regex reads 88; 15 of the 94 are not reached by the walk (protocols, algorithm classes, private helpers) `[M]` `check/report.md` check 1 (the draft's "6 carry another sub-kind" was false; none does). The script prints "N of M concrete classes reached, not reached: <names>" and the two lists.
- The per-class **end pattern** (`arrow`, `same`, `partner`, `free`, `outside`, `scalar`; `role:` is the registry's word) is a literal `END_PATTERN` in `operator_ends.py`; the `scalar` value is renamed `placeable` by A2.
- The walker is the scratch `Walker` (`inst/common.py`) ported without change: structural reach through operands, then derived reach through `.H`, `.inverse()`, `.dual()`; each instance once by content identity.
- The verdict function is `inst/p_m6.py`'s `end_roles` and `verdict`; the shortcut table is the 27 sites of `inst/p_m5.py`, each on a full-rank, a singular, a singular-with-kernel-kept and a contracted-axis space, read at the codomain-side live block (section 3.2) beside the whole chart.
- Seeds: the fixtures only, plus the direct seeds, plus **row A0-3**: `realized_sum_seed()` builds `RealizedSum(terms=(a, b))` from `ScaledOrdinatePermutation` and `RankOneReemission` on one face of a quadrature's trace, as `tests/gates/sn/architecture/test_realized_boundary.py::_build("sum","gl8",Face(0,-1))` does; no mesh constructor `[M]` `p_realizedsum_seed.py`, both interpreters. With it the reach is 69 of 69 (68 of 69 on the fixtures alone; the one class lost is `RealizedSum`, 1098 instances lost of 4171 `[M]` `inst/m6_fx_O.log`). The mixed-wall box, the reflective slab and the albedo-one slab are owed after U9b (section 13).

**Rows.** A0-1 the walker and verdict reproduce the scratch instrument: 4171 instances (696 structural, 3475 derived) on the full seed set and 3073 on the fixtures-only (513 structural) `[M]` `inst/m6_O.log`, `inst/m6_fx_O.log`. A0-2 the 69 verdicts as a RECORD literal, with the 31 `numerics/` class verdicts as its subset. A0-3 the `RealizedSum` seed. A0-4 the script runs the rows of section 1 and exits 0, 1 or 2.

**Gates.** (class U unless stated)
- G0a three planted controls found by the verdict function (the DW-A1 column). First red: import-only (the module does not exist); teeth by mutation (1).
- G0b the script by `subprocess` with `-I` from a temp directory: exit 0 where every target is met (the tip after the units; before them the script exits 1 and G0b asserts exactly that reading), exit 2 when a control is made invisible (a monkeypatch in a temp copy), `orpheus.__file__` under `ORPHEUS_TREE`.
- G0c the script and harness name no path containing `scratch` (AST over string constants; planted control, 1 of 1). Teeth by mutation.
- G0d the end-pattern table's keys equal the walk's concrete classes. Not "none today": the table is absent, so this is import-only red; it reddens on each later unit that adds or deletes a class unless that unit edits the table in its own commit (stated per unit in section 7).
- G0e the pinned verdict table is read under both interpreters by `subprocess` (a row of class U; a G0e that read the two interpreters in one process cannot exist).
- G0f the shortcut table: every S-row within the tolerance written beside it on the codomain-side live block; S4 pinned `xfail(strict=True)` until A5.

**Mutations.** (1) the verdict function returns FITS for all: G0a red 3 of 3, A0-2's RECORD red. (2) the walker skips `.H`: derived count 3475 falls, the pin red. (3) delete the `RealizedSum` seed: reach 68 of 69, the pin red (G0e does not read this: a verdict function that returns FITS everywhere prints the same in both interpreters, which is why mutation (1) names A0-2 and not G0e, S7). (4) widen the S-table tolerance: G0f red where S4 turns XPASS.

**Not in this unit.** No class changes. A0-2 is labelled RECORD (S8): its only law is G0a.

### 6.1 A1 `stored-ends` (wave 2; W2-U1)

**Outcome.** `StoredEndsOperator` exists in `numerics/operator.py`; the 5 storing leaves and `RankOneOperator` hold it; `OperatorSum` derives its ends; the transport `BoundOperator` is its thin subclass; `RankOneOperator` and `TraceRestrictionOperator` declare ends.

**Depends on.** A0.

**Files.** New: `tests/_harness/operator_spaces.py` (builders), `tests/gates/numerics/test_stored_ends_operator.py`. Edited: `orpheus/numerics/operator.py` (the mechanism after `LinearOperator`; `OperatorSum`, `ZeroMorphism`), `orpheus/numerics/elementary_operators.py` (`PermutationOperator`, `TraceRestrictionOperator`, `RankOneOperator`), `orpheus/numerics/assembled_operator.py` (`SparseAssembledOperator`), `orpheus/numerics/frame_faces.py` (`CrossGramInverse`), `orpheus/transport/operators/bound_operator.py` (becomes the subclass), `orpheus/transport/operators/isotropic_transfer.py` (line 523: the production dyad passes its energy-axis spaces); tests re-pointed through the builders: `tests/gates/numerics/test_trace_restriction_operator.py` (18 bare calls), `tests/gates/cross_method/w1/test_trace_tiers.py` (1), `tests/gates/numerics/test_outer_dyad.py` (10 `outer(` calls, 1 `RankOneOperator(`), `tests/gates/numerics/_adjointability.py` (1), `tests/gates/transport/test_functional_category.py` (1), `tests/gates/numerics/test_tensor_product_operator.py` (4 `outer(` and 5 `RankOneOperator(`; shared with A4, serial); `tests/_harness/operator_ends.py` (A0's RECORD rows of the classes it moves). Docs: `operator_algebra.rst` sections `bound-operator`, `cs4c-ends-select-the-body`. Not edited: `tests/gates/transport/test_bulk_lift.py` (U9): it imports `orpheus.transport.operators.bound_operator.BoundOperator`, which survives (SQ15); the six transport files that import it are unchanged. The four doc references that spell the dotted module (`operator_algebra.rst:707,3389,4624`, `spaces.rst:10656`) stay true because the module survives (they were in no list in draft 1).

**Design.**
- The mechanism is the keyword-only write-once pair of the transport class moved into `numerics/operator.py`; the class comment is `# concept: ends | role: head | kind: morphism.operator`, and the transport class's becomes `role: arm`. Head delta of A1: 0 (`ends`'s head moves, count unchanged), so `len(heads) == 66` is unchanged. No twin row (one head).
- The transport subclass holds only `_assert_energy_extent_both_ends`; it assigns neither `_domain` nor `_codomain` and spells neither `domain` nor `codomain` (G1b by AST). Tag `ELEGANCE-DEBT[ends] W2b` in its docstring with the sentence "retires when `tests/gates/transport/test_bulk_lift.py` imports the numerics class and the extent check is a free function of `_energy_conformity.py`".
- `RankOneOperator(reconstruction, functional, *, domain, codomain)` and `TraceRestrictionOperator(indices, n_total, axis, *, domain, codomain)` take the ends as required keywords (the first parameter of `RankOneOperator` is `reconstruction`, not `ell`). Call-site census, AST `p_callsites.py` and `p_census_redraft.py`: `TraceRestrictionOperator(` 19 bare calls in 2 test files (already accepting optional `domain=`/`codomain=`), 11 calls with both ends (1 production, `numerics/kernel_projection_gauge.py:250`); `RankOneOperator(` 7 bare calls (1 production in `elementary_operators.py`, 1 in `test_outer_dyad.py`, 5 in `test_tensor_product_operator.py`); `outer(<column>, <functional>)` 16 bare test calls (`test_outer_dyad.py` 10, `test_tensor_product_operator.py` 4, `_adjointability.py` 1, `test_functional_category.py` 1; the draft's 12 was wrong, check 1) and 1 production (`isotropic_transfer.py:523`). The production dyad must name the energy-axis spaces, read from the atom's own domain (`TensorSpace.factor(label)`, `without_axis`, `numerics/space.py:906,952`); whether they are available there without W4's re-binding is the first measurement of this unit, and if not the builder stops with `NEEDS:` (no end-free production dyad behind a tag is a ruling not given).
- `RadialCharacteristicReconstruction` (`sn/operators/radial_characteristic.py`, U10) is not touched (W2b).

**Gates.**
- G1a (`test_stored_ends_operator.py`): DW-A3's second half: the 6 leaves hold the mechanism; first red import-only (class absent); `ends_ast.json` (`scratch/ontology/w2/open/ends_ast.json`) read the 5 storing leaves as `stored:self._domain` today.
- G1b the transport subclass adds no storage and no spelling of the ends, by AST (SQ15); first red: planted subclass that assigns `self._domain`, found 1 of 1.
- G1c import order: each of the six modules listed in section 3.5 imports first in a fresh interpreter without error, and the planted two-module cyclic model of the review (`review_elegance.md` M1) is found red 1 of 1 (positive control); this replaces draft 1's G1d.
- G1d `RankOneOperator(...).domain/.codomain` equal the spaces passed, and `TraceRestrictionOperator` likewise, construction without the keywords raises `TypeError`; first red `[M]` both read `None None` today (`proto/p_reds.py` is the file `scratch/ontology/w2/spec/p_reds.py`; draft 1 cited a wrong path). Class U.
- G1e the apply of each moved class is unchanged: the existing suites (`test_assembled_operator.py`, `test_riesz_legs.py`) edited by nothing, `test_trace_restriction_operator.py` edited only at construction with every assertion unchanged (S13). 
- G1f no write-once gate stands alone: "domain has no setter" is green for 9 of 9 classes today (`c4_writeonce.py`) and so has no first red; it is a row of G1a ("the 6 leaves hold the mechanism, and the mechanism's ends are write-once"), whose first red is the missing class.

**Mutations.** (1) the extent check moved back into the numerics class (an import of `transport`): `tests/gates/test_layer_imports.py` red. (2) a leaf reverts to hand-held `self._domain`: G1a red 1 of 6. (3) `RankOneOperator.codomain` returns `domain`: G1d red. (4) the transport subclass assigns `self._domain`: G1b red.

**Concept-table and debt edits.** `ends`: head moves; `concept_debt.toml`: the `misplaced` entry `orpheus/transport/operators/bound_operator.py::BoundOperator` leaves (it says the class sits in the wrong layer, and an arm in transport of a numerics head is the right layer; the `ELEGANCE-DEBT[ends] W2b` tag is a different ledger and names the subclass's retirement, not a misplacement); `twin` `RankOneOperator` and `CrossGramInverse` re-read, kept or removed with the reason; `concept_seed.toml` regenerated.

**Not in this unit.** Transport atoms' ends (W4); `Axis*`, `CoupledOperator`, `SystemRestrictionOperator`, `KernelProjectionGauge`, `RadialCharacteristicReconstruction` (W2b); `InnerProductFunctional` (W2b).

### 6.2 A2 `placed-identity-and-zero` (wave 3; W2-U6, W2-U7)

**Outcome.** `IdentityOperator` and `ZeroOperator` have an unplaced and a placed state, `placed_on`/`between` store the placement through the mechanism; the sum and the product ask each unplaced operand to place itself; `I + A` and `Ab + I` are refused; `ConstantMultiplier` is gone; `PointwiseOperator` is the `multiplier` head with the one predicate `unplaced`; the albedo identification is named.

**Depends on.** A1.

**Files.** `orpheus/numerics/operator.py` (`PointwiseOperator` 2247, `ConstantMultiplier` 2318, `IdentityOperator` 2338, `ZeroOperator` 2366, `ZeroMorphism` 2408, `_agreed_space` 158, `linear_combination` 1634, `_zero_of` 1700, `OperatorProduct` 2055, 2075, 2082), `orpheus/numerics/elementary_operators.py` (`DiagonalOperator` 615: `placed_on`, the `space=None` interim parameter tagged `ELEGANCE-DEBT[ends] W2b`), `orpheus/numerics/__init__.py`; tests: new `tests/gates/numerics/test_placed_maps.py`; `tests/gates/numerics/test_linear_combination.py` (the `ZeroMorphism(` calls become `ZeroOperator.between(`), `tests/gates/numerics/test_zero_operator_spaces.py`, `tests/gates/numerics/test_dual_metric.py` (the two `ConstantMultiplier` readers at 608, 624). None is in U9 or U10 (section 7). Docs: `operator_algebra.rst` "Placement"; the albedo paragraph. `orpheus/transport/operators/multiplication_operator.py:262` (the `DiagonalOperator(` site passing the atom's space) is edited only if the first measurement shows the space is available there; otherwise the site stays under the interim tag. Head delta: 0 (`multiplier`'s head stays `PointwiseOperator`; `ConstantMultiplier` is a non-head).

**Design.**
- `IdentityOperator()` stays valid; `IdentityOperator.placed_on(V)` returns an identity carrying `(V, V)`; `ZeroOperator()` stays valid; `ZeroOperator.between(V, W)` returns a placed zero. Both classes derive `domain`/`codomain` from one placement datum. `unplaced(op)` is the one predicate, asked by the four `operator.py` readers and the sum law (M11 lists them: `_zero_of`, the product's adjacency loop, `OperatorProduct.domain`, `OperatorProduct.codomain`).
- The sum law lives in the existing `_agreed_space`/`linear_combination` path: the placed operands agree on the ends; each unplaced operand `placed_on(*agreed)` or the construction raises `IncompatibleOperatorComposition`. `ZeroOperator` accepts any pair; `IdentityOperator` and an unplaced `DiagonalOperator` accept an endomorphism only. So `0 + A` for `A : V -> W` builds; `I + A` does not. This departs from W2-U6's wording ("the identity and the zero must be an endomorphism"), which W2-U7 replaces (the zero exists between any two spaces).
- `ConstantMultiplier` is deleted with its `adjoint` shortcut; `(c I)^* = c I` is then the sum's own metric-free fold (S12).
- The field: `DiagonalOperator(coefficient, *, shape, spans, space=None)`: with `space` it stores `(space, space)` and its adjoint is the generic `sharp . A^T . flat` (on a dense metric the self-adjoint reading misses by 0.64 `[M]` `inst/disc_O.log` E3); without it it is unplaced and, as today, `.H` is refused ("UNBOUND"). The flip to required is W2b's first unit after U10.
- Albedo: `diffusion/boundary_realizer.py:166` (`albedo * IdentityOperator()`, a U9 file) maps the outflow half-trace to the inflow half-trace, two unequal spaces (`outflow == inflow` False `[M]` `pointwise/albedo.log`, read, not re-run), an identification used as a scalar; named in the theory page by this unit (SQ6) and the tag placed in the file by W2b's first unit after U9b.

**Gates.**
- G2a `I + A` refused for `A : V -> W` (extents 4, 5): first red `[M]` builds as `OperatorSum`, apply raises `ValueError` (`disc_O.log`), both modes.
- G2b `Ab + I` refused for `Ab : V -> V*`: first red `[M]` builds and applies.
- G2c `0 + A` builds with `A`'s ends; `I + B` for an endomorphism `B` builds (controls: the law is not "refuse every unit"). Green today and after; they are the controls of G2a and G2b, not a red gate.
- G2d blast of the sum law on the 177 `OperatorSum` instances of the full seed set (structural walk): 4 hold an identity term, all scalar-only, 0 refused `[M]` `p_a2_blast.py`, both modes. The control the check asked for: the filter refuses a planted `I + (V -> V*)` sum (it builds today as `OperatorSum`) 1 of 1 and refuses 0 of 177 population sums `[M]` `p_checks.py` (b), both modes. The same count is pinned in the gate.
- G2j the product law, blast: 0 of 68 `OperatorProduct` instances change their ends, 1 holds an unplaced factor (section 2.2, `p_checks.py` (a)); no first red today (the reader switch changes nothing), so the gate is a pin, class U, with teeth by mutation (the unplaced predicate returns True for a placed field: G2i red).
- G2e `ZeroOperator.between(V, W)` equals `ZeroMorphism(V, W)` on ends, apply, transpose, and `.H` for the 10 test constructions of `ZeroMorphism` (RECORD of the tip); first red import-only.
- G2f `DiagonalOperator(..., space=S).H` equals `sharp A^T flat` against a dense reference built from `apply` on unit vectors with `S`'s metric; first red `[M]` refused today.
- G2g a field does not commute with a mixing operator (relative commutator >= 1e-2; control 2.02e-01 against 1.25e-16 for a constant, `disc_O.log` E2) and a constant does: the population is 11 `MultiplicationOperator`s against endomorphic partners, 392 pairs `[M]` `pointwise/report.md:45` (read, not re-run, and the draft's "hub pairs" mis-stated it); the gate counts its own pairs. These are documentation rows of arithmetic facts (N1): each names the mutation that reddens it (replacing the constant by a field).
- G2h retirement: `ConstantMultiplier` named by 0 symbols (AST plus `dead_references`).
- G2i the four readers: a placed `DiagonalOperator` in a product is not skipped, an unplaced one is; first red: today both are skipped (the `isinstance` readers see the class, not the placement).

**Mutations.** (1) the law skipped: G2a, G2b red. (2) `ZeroOperator.placed_on` demands an endomorphism: G2c red. (3) `unplaced` returns True for any `PointwiseOperator`: G2i red. (4) the field's `.H` returns itself: G2f red on a dense metric.

**Concept-table and debt edits.** `multiplier` (wave W4): head `PointwiseOperator` unchanged, definition re-read (multiplication by a function); `ZeroMorphism`: a `twin` debt row naming `ZeroOperator`, retirement wave W2b (SQ15, stated in section 9, told to the maintainer in section 10.3). `EXPECTED_VERDICT` of A0: `ConstantMultiplier` row leaves, placeable classes read `unplaced`.

**Not in this unit.** `ZeroMorphism`'s deletion and the albedo's tag (W2b); the flip of the field's `space` to required; `numerics/trace.py:337` (U10); `diffusion/boundary_realizer.py` (U9); the 136 `DiagonalOperator(` call sites (they move with the flip).

### 6.3 A3 `one-adjoint` (wave 4; W2-U9, SQ1, SQ2)

**Outcome.** `adjoint_refusal` is the single predicate behind `posed` and the adjoint door; the identification is an object whose two faces are the legs; `DualPairing.adjoint(op)` is `AdjointOperator` relative to the partial identification; an operator across the pairing is refused with a message naming `DualPairing` unless it is itself the identification; SA-6 (3 rows) and NM-3 are green.

**Depends on.** A2 (serial on `operator.py`; the unplaced operand has no ends to be across).

**Files.** `orpheus/numerics/operator.py` (`posed` 1074, `AdjointOperator` 1369, `RieszLowerOperator` 1175, `RieszRaiseOperator` 1233, `_DualOperator` 1287 and `InverseOperator` for the `identifies` fold), `orpheus/numerics/pairing.py` (`DualPairing.adjoint`), tests: `tests/gates/sn/test_true_ends_step_a.py` (the three SA-6 markers removed), `tests/gates/_true_ends.py` (docstring), `tests/gates/numerics/test_true_ends_member_seam.py` (NM-3 marker), `tests/gates/numerics/test_riesz_legs.py`, `tests/gates/numerics/test_dual_metric.py` (blast set: edited only if a message regex needs the existing text, as the plug showed), new `tests/gates/numerics/test_one_adjoint.py`. None in U9 or U10 (section 7). Docs: `spaces.rst` (U9: prose merge) `spaces-riesz-legs`; `operator_adjoint.rst`. Head delta 0 (`adjoint`'s head stays `AdjointOperator`; no `PairingAdjoint`).

**Design.** Section 2.3. The leg is built from an identification (two constructors, whole and partial); the partial legs recurse over the two arms of a direct sum through `flat_on`/`sharp_on` (`direct_sum.py:273,281`). `identifies(op)` is true for the two leg classes and folded through `_DualOperator`, `InverseOperator` and `AdjointOperator`; it is the declared edge of 10.1 Q1, tagged `ELEGANCE-DEBT[adjoint] W3` ("retires when the identification is a typed value that stamps the operators it mints, W3's question of kind on the space or on the identification"). The involution `(A^iota)^iota` is one shortcut in the one class and is gated by the computed double adjoint on the live block, not by the bitwise stored return alone (S4). The 16 `.H` mints with no shared label are admitted by the reason that their codomain is not the partner of their domain, with a pinning row (N5).

**Gates.**
- G3a SA-6 x3 green with the markers off. First red: `hasattr(DualPairing,'adjoint')` False and strict xfail `[M]` `proto/p_reds.py` (`scratch/ontology/w2/spec/p_reds.py`); the prototype passes 3 of 3 both modes (section 3.1). The plain-interpreter run is done and passes.
- G3b reciprocity `<Ax, y>_W = <x, A^iota y>_V` on an asymmetric pair with different `b` forms to 64 eps (prototype 2.66e-15 against scale 1.43 `[M]` `p_partial_riesz.py`). The oracle is `P_V^-1 A^T P_W` with `P` the angular weights read from the quadrature in numpy, not `flat_on`/`sharp_on` (S1: reciprocity holds for any consistent form, so the oracle must not share them).
- G3c legs inverse: `Raise . Lower = id` and the reverse on a nonsymmetric weight. G3d the two families agree: partial legs with `on` = all labels and the whole legs share the matrix on formed slots and differ in codomain (`riesz()` against `dual()`), pinned in one row (S11).
- G3e NM-3 green and NM-3c green: first red `[M]` strict xfail; with the unified predicate patched in, NM-3 reads XPASS(strict) 1 of 1 and the control stays (section 3.1).
- G3f the identification keeps `.H`: for the legs, the dual of a leg and the inverse of a leg, `posed` is True and `.H` builds (the 84 rows of `test_dual_metric.py` stay green: 84 of 84 with the plug, 0 of 84 red `[M]` section 3.1); first red: the checker's door-only refusal reddens 7 of 84. A planted generic `V -> V*` operator is refused, `posed` False.
- G3g `posed` True iff `.H` builds, over A0's adjointable population: 2 of 4149 mismatches today (`posed` False, `.H` builds: the two wrappers of section 3.1), target 0 after `AdjointOperator.is_metric_free_adjoint` folds its inner's; and a planted operator whose predicate reads True while its door raises is read as a mismatch (control, M4).
- G3h the 16 mints with no shared label are admitted by the stated reason (N5).
- G3i the rows A3 does NOT flip stay strict xfail with their reasons: SA-5 25, SA-7 2, SA-8 1, SA-8b 1, NM-2 2 (a premature flip reads XPASS red).

**Mutations.** (0) the refusal predicate False: G3e red. (1) `adjoint` returns `A.dual()`: G3a, G3b red. (2) `Raise` skips the inverse metric: G3c red. (3) the legs on all factors, not `on`: G3a red. (4) `identifies` returns False: G3f red on the legs (the control that the exemption is the thing keeping them).

**Concept-table and debt edits.** `adjoint` and `transpose` theory references; `concept_debt.toml` unchanged. The `ELEGANCE-DEBT[adjoint] W3` tag is its own ledger (the `coding-standards` test reads the token).

**Not in this unit.** The descent condition (A5). SA-5, SA-7, SA-8. Whether kind belongs on the space or on its identification (W3, section 8).

### 6.4 A5 `descent-and-shortcuts` (wave 5; W2-U3, W2-U8, #705)

**Outcome.** The one predicate gains refusal (3): an operator that does not descend to the quotients its identification sees is refused at the door; every shortcut behind the door is exact; S4's swap law refuses where the inverse does not descend; the 92 rows of the port are green.

**Depends on.** A3 (the predicate and the identification it reads).

**Files.** `orpheus/numerics/operator.py` (the refusal in `adjoint_refusal`; `AdjointOperator.inverse`; `InverseWrapMixin` 2559; `InverseOperator` 2709), `orpheus/numerics/space.py` (the live projector verb, if W1's per-factor `Subquotient.live` at `numerics/factor.py:175` does not already compose to it: the unit's first measurement), `orpheus/numerics/metric.py` (only if the projector is a metric verb), tests: new `tests/gates/numerics/test_shortcut_prediction.py` (the port), `tests/gates/numerics/test_outcome.py`, `tests/gates/sn/operators/test_inverse_adjoint_coherence.py` (its 76-line branch delta), `tests/_harness/operator_ends.py` (G0f's S4 xfail comes off). None in U9 or U10. Docs: `spaces.rst` `spaces-adjoint-kernel-condition` (U9: prose merge); `operator_adjoint.rst`. Head delta 0.

**Design.** The exact leaf test: apply `A` to each column of the domain's kernel basis and require the codomain-side live part to vanish to `64 eps ||A r||`; full-rank domains and metric-free-adjoint operators satisfy it without an application. The cost claim "at most 4 matvecs on the production carriers" is `[R]` (the branch's docstring and a log of carriers this tree does not build); the unit re-measures it on its tip. For a word in sums, products and tensors the derived verdict is an implication (M7). There is no door on `_DualOperator` (M6). The part of the old `ELEGANCE-DEBT[guard] #705` that is debt: the check at every mint because the type does not carry descent (retires when A4's tensor law and the sum and product laws derive it for every word); the part that is an input boundary: for a leaf (assembled matrix, diagonal, permutation) descent is a property of the data checked once where the leaf meets a quotient end, and is not debt (S9). The blast of the door on production mints: A5's opening measurement counts the 20 constructible `AdjointOperator` instances with a singular end and the `_DualOperator` mints (1296 of 1365 on the order-1 box have a singular end, but no door stands on them) `[M]` `instruments/report.md:307-308` (read, not re-run: it was a production solve); a nonzero refusal count is a stop reported under `NEEDS:`, not an edit of a U9 or U10 file. The branch hunks not taken (section 3.3) are W2b's.

**Gates.**
- G4a the port: 92 of 92 rows green in both interpreters at the final path; first red 13 of 92.
- G4b S4: `AdjointOperator.inverse` on a singular space refuses where the operator leaks and holds to 64 eps where it descends; first red `[M]` residual 6.41e-2 (`m5_O.log` S4, two-sided reading); A0's codomain-side column reads before and after, and the unit's red is shown on that column first (`[R]` until A0 prints it).
- G4c #705: the control operator's `A.H` raises `MissingAdjoint` (DW-A10); first red `[M]` it builds. DW-A10's old "or the computed double adjoint equals `A` on the live block" arm is dropped (it is met with no work on the two-sided live block, M5); both halves are read by one instrument.
- G4d every S-row of the shortcut table is exact or refused at the one door; first red S4.
- G4e `test_e1`: no application on a full-rank domain (the port's counting operator).
- G4f derived-implies-exact: `derived True => exact True` on every row of a table of word operators, one witness row where derived is False and exact True (the leaking `A` against a zero factor); first red import-only, teeth by mutation (the derived verdict returns True always: the leaking row red).
- G4g no door on `_DualOperator`: a leaking operator's `.dual()` and `.dual().dual() is A` build (S2, S5 read 0 deviation); first red: none today (it builds); this row is the mutation guard against a future door (add a door: G4g red 1 of 1).

**Mutations.** (1) the predicate returns True: G4a D-rows, G4b, G4c red. (2) tolerance `64 eps` replaced by `1e6 eps`: the port's D2 row (a 1e-6 relative leak must be refused) red. (3) the swap law skips the inverse's check: G4b red. (4) `kernel_basis` empty: the K-rows red. (5) a door on `_DualOperator`: G4g red.

**Concept-table and debt edits.** `adjoint` unchanged in wave; `twin` `_KeyedEquality`: read, stated whether the quotient equality of W2-U8 belongs there (first measurement). `ELEGANCE-DEBT[guard] #705` retained in the new place.

**Not in this unit.** The hubs' singular carriers and `zeros_factory` (W2b); S9 and S10 (the stored pullback pair, W2b).

### 6.5 A4 `operator-tensor-product` (wave 6; W2-U4, SQ4)

**Outcome.** `A & B` on factors over distinct spaces builds `A (x) B : V1 (x) V2 -> W1 (x) W2`; the axis form is its case by the stated identity; a direct-sum factor is refused by name; descent propagates by implication.

**Depends on.** A5 (the descent predicate it propagates), A2 (the placed identity as a factor).

**Files.** `orpheus/numerics/operator.py` (`TensorProductOperator` 2783, `__and__`, `_build`), tests: `tests/gates/numerics/test_tensor_product_operator.py` (33 rows; not in U9 or U10), new `tests/gates/numerics/test_operator_tensor_law.py`, `tests/_harness/operator_ends.py`. Not edited (they sit in U9 or U10): `isotropic_transfer.py:523` and `realized_operators.py:154` (production, untouched here because the six test files that pin their two-factor kernel are in U9 or U10: `test_fission_operator.py:382-385`, `test_isotropic_fission.py:321`, `test_fission_adjoint.py:244-260` (it monkeypatches `TensorProductOperator.apply_transpose` and requires the call), `test_snmesh_realizer_wiring.py:84`, `test_operators_apply_typed.py:697`, `test_sn_boundary_realizer.py:225-421`); section 13 lists them. Docs: `operator_algebra.rst` `otensor`. Head delta 0 (`otensor`'s head stays).

**Design.** Section 2.4. The product form dispatches on one typed fact, the relation of the factor ends (equal whole space: axis form; disjoint factors: product form; mixed: refused), tagged `ELEGANCE-DEBT[ends] W2b` for the retirement through lifts (Q3). The sum's `_agreed_space` is not a second door. First red `[M]`: `A & B` with `A : V1 -> W1`, `B : V2 -> W2` refused `requires equal domains` `p_a4_red.py`, both modes (the retirement blast for the dead identity at the two production sites is not this unit's, so G6f of draft 1 is gone).

**Gates.**
- G5a the law `(A (x) B)(x (x) y) = Ax (x) By` on random nonsymmetric `A`, `B` of different extents, both orders, 64 eps; the oracle is `np.kron(A_dense, B_dense) @ np.kron(x, y)` against the product operator's `apply` on the Kronecker-flattened input, one side being the operator (the check found draft 1's oracle numpy against numpy). First red as above.
- G5b ends `(A & B).domain == V1 (x) V2`, `.codomain == W1 (x) W2`, order-sensitive (control: `B & A` differs).
- G5c the axis form equals the lifted product: for factors on one whole space the sequential application equals the application of the lift `A_k (x) id_rest` with placed identities, 33 rows' worth; this row is the identity that justifies keeping the axis form beside the product form.
- G5d adjoint distributivity `(A (x) B).H = A.H (x) B.H` on two dense-metric spaces to 64 eps (oracle: the dense `kron` adjoint through the metrics).
- G5e descent: `derived True => exact True` on a table of pairs, a witness where derived is False and exact True (`A` leaking, `B = 0`), as G4f.
- G5f a direct-sum factor is refused by name with the `SCOPE-BOUNDARY[guard]` tag naming W2b's block operator (SQ4); an unplaced factor in the product form is refused; in the axis form it is accepted exactly as today (a pinning row so the interim is explicit); first red for the refusals: both build or fail with another message today.

**Mutations.** (1) swap the Kronecker order of the codomain: G5a, G5b red. (2) the adjoint of the product returns `(A.H) (x) B`: G5d red. (3) propagation `or` for `and`: G5e red on the leaking pair. (4) the axis form skipped: G5c red.

**Not in this unit.** The retirement of the dead identity factor and the refusal of an unplaced factor (W2b, SQ16); the `axis=` re-spelling as lifts (Q3); the tensor over a direct sum (W2b's block operator).

---

## 7. File-disjointness against the real U9 and U10, and the build waves

Sets: U9 439 files, U10 321 files (`check/c3_sets.json`: 6.11's Files with globs expanded (51 explicit plus 3 new), files naming the 8 retiring symbols (274), the diff of the unmerged `refactor/ontology-w6-u9a` (21), U9b's readers over `orpheus/` and `tests/` (384); U10: 6.12's Files (39) plus files naming `CoordSystem`, `GEOMETRY_ANGULAR_SYMMETRY`, `is_cartesian` (314); positive controls found: `sn/problem.py`, `tests/gates/mesh/test_mesh1d.py`, `docs/theory/foundations/operator_algebra.rst` in U9, `geometry/coord.py` in U10 `[M]` `check/c3_sets.out`). W6's own counts are 439 and 321 in the plan; draft 1's 268 and 326 are obsolete. The tests building through `Mesher(` number 269.

Per unit, the final file lists of section 6 (code, tests, docs and the ledgers each unit says it edits) against the sets:

| unit | files (new) | code and test files in U9 | in U10 | docs and ledgers in U9 or U10 | `Mesher(` test files |
|---|---|---|---|---|---|
| A0 | 8 (4) | none | none | `operator_algebra.rst` | none |
| A1 | 21 (3) | none | none | `operator_algebra.rst`; `concept_table.toml`, `concept_debt.toml`, `concept_seed.toml` (also U10) | none |
| A2 | 15 (2) | none | none | `operator_algebra.rst`; the three `.toml` (also U10) | none |
| A3 | 14 (1) | none | none | `spaces.rst`; `concept_table.toml`, `concept_seed.toml` (also U10) | none |
| A5 | 12 (3) | none | none | `spaces.rst` | none |
| A4 | 7 (2) | none | none | `operator_algebra.rst` | none |

`[M]` `scratch/ontology/w2/spec/p_units_final.py` (output `sets_final.out`; controls: `orpheus/sn/problem.py` found in U9, `orpheus/numerics/operator.py` found in neither set). Every unit shares `orpheus/numerics/operator.py` with every other, so the chain is serial; the shared test and harness files are named in the pairwise list below.

**Docs and ledgers** (allowed by SQ10 and W2-R4, and said so): `operator_algebra.rst` (U9) is edited by A0, A1, A2, A4; `spaces.rst` (U9) by A3, A5; `concept_table.toml`, `concept_debt.toml`, `concept_seed.toml` (U9 and U10) by A1, A2, A3; `tests/gates/test_concept_table.py:190` (U9; the pin) by none of them because every head delta is 0 (SQ14). Prose merges at the rebase of the lane that lands second.

**Pairwise between W2a units.** Every unit edits `orpheus/numerics/operator.py`, so the chain is serial; A0 and A1 share `tests/_harness/operator_ends.py`, `tools/ci/gate_lists/space_algebra.txt`, `tests/gates/tools/test_gate_lists.py`; A1 and A4 share `tests/gates/numerics/test_tensor_product_operator.py`; A2 and A5 each edit A0's table; A5 edits A0's `test_operator_ends.py` (S4). Draft 1's claim that wave 1 was file-disjoint was false (check 5).

**Build waves** (SQ12: the instruments merge first and alone).

| wave | unit | on whose tip | head delta (pin 66) | `numerics/` verdict delta it moves |
|---|---|---|---|---|
| 1 | A0 | the branch tip | 0 (66) | none; pins the reading |
| 2 | A1 | A0 | 0 (66) | `RankOneOperator`, `TraceRestrictionOperator`: no ends to FITS `[R]` |
| 3 | A2 | A1 | 0 (66) | `ConstantMultiplier` leaves the 69 (68 concrete); the placeable classes read `unplaced` |
| 4 | A3 | A2 | 0 (66) | none (the wrong-space classes inherit W4's) |
| 5 | A5 | A3 | 0 (66) | none |
| 6 | A4 | A5 | 0 (66) | `TensorProductOperator`: no ends to FITS `[R]` |

U9a moves the pin from 66 to 67 (SQ13); W2a's lane contributes 0 to it, so the lane that lands second reconciles only the other lane's number (SQ14).

---

## 8. What W2b, W3, W4 and W7 read from W2a, and may not spell

**Read.** `StoredEndsOperator` (the stored-ends mechanism; head of `ends`); `unplaced(op)`, `placed_on`, `ZeroOperator.between`; the law of the sum; `adjoint_refusal`/`posed` and `identifies`; the identification (whole and partial) and `DualPairing.adjoint`; the descent test; `A & B` as `A (x) B`; the instruments of A0.

**May not spell.** W2b and W4: a second stored-ends mechanism or a hand-held `self._domain` in a class that can take `StoredEndsOperator`; `ConstantMultiplier`; a sum that adds an unplaced identity to a non-endomorphism. W2b: a `DiagonalOperator` built without its space (after the flip); a round-trip shortcut past the one door; a block operator's `.H` that does not recurse over the arms. W4: `.H` of an atom `V -> V*` (it refuses, naming `DualPairing`); a hand adjoint beside `DualPairing.adjoint`; a transport loss operator whose codomain is its domain. W7: `float * IdentityOperator()` for a map between two distinct half-traces (the albedo's identification); an identity standing for a map that changes space. W3 ("Members follow spaces"): reads the identification's partner (the importance and response spaces) and the ends of a stored-ends operator (a member is minted by `domain.member`); the question W3 receives is **whether kind belongs to the space or to its identification** (SQ1); it may not spell a member template beside an operator whose ends declare the member's space. The `FlattenedOperator` of NM-2 exists as `numerics/flat_operator.py:86` `[M]` (check 7) and is not built here.

**Obligations on units before and after.** (8.4) U9b keeps `FX.sn_problem(kind, ng)` and `FX.diffusion_problem(ng)` in `tests/gates/cross_method/w1/_fixtures.py`, and U10 keeps the helpers `method_of`, `scaled_ordinate_permutation`, `mirror_pairing`, `ro`, `QUADRATURES` of `tests/gates/sn/architecture/_realized_boundary_helpers.py`, callable with today's signatures, because A0's population depends on them; a renamer re-points A0's harness import and nothing else of A0. That helper file names no mesh constructor (`/usr/bin/grep -c "Mesh\|Mesher\|CellsBy\|AxisMesh"` prints 0 `[M]`; the same pattern prints 7 on `tests/gates/transport/test_bulk_lift.py`, the positive control). (8.5) W2b pins DW-A3's second half to 11 of 11 when it lands.

---

## 9. The concept-table and debt-file edits, per unit

Files: `concept_table.toml` (90 rows; `[[concept]]` keys `id name definition kind phase layer wave ruling`, optional `theory functions arms sum missing`, plus `functions_head` on 2 rows; `phase` and `wave` are required while present on 88 and 81 of 90 `[M]` check 6), `concept_debt.toml` (sections `twin weld role_test misplaced edge cycle kind_law operator_off_algebra covector_off_lineage`), `concept_seed.toml` (regenerated by `tools/concept_table`). All three are in U9 and U10: shared ledgers under W2-R4.

| unit | concept rows | debt entries | gate-list lines and pins | head delta |
|---|---|---|---|---|
| A0 | none | none | `generators.txt` gains `test_w2_donewhen.py`, `space_algebra.txt` gains `test_operator_ends.py`; `N_PATHS` +2 | 0 |
| A1 | `ends`: head to `StoredEndsOperator`, the transport class an arm; `theory` refs | `misplaced` `BoundOperator` removed; `twin` `RankOneOperator`, `CrossGramInverse` read | `space_algebra.txt` + `test_stored_ends_operator.py` | 0 |
| A2 | `multiplier` definition re-read (head unchanged) | `twin` `ZeroMorphism` -> `ZeroOperator`, wave W2b (interim, told to the maintainer) | + `test_placed_maps.py` | 0 |
| A3 | `adjoint`, `transpose` theory refs | none (the `ELEGANCE-DEBT[adjoint] W3` tag is its own ledger) | + `test_one_adjoint.py` | 0 |
| A5 | `adjoint` theory refs | the tag `ELEGANCE-DEBT[guard] #705` moved, not a row; `_KeyedEquality` read | + `test_shortcut_prediction.py` | 0 |
| A4 | `otensor` unchanged in wave (closes when W2b retires the dispatch) | none | + `test_operator_tensor_law.py` | 0 |

Pins at this tip `[M]` `tests/gates/tools/test_gate_lists.py:28-29`: `SIZES = {"generators":17,"gauss":3,"digests":8,"space_algebra":168}`, `N_PATHS = 196`. W2a adds 7 gate files (A0 2, A1 1, A2 1, A3 1, A5 1, A4 1; A0's `test_w2_donewhen.py` is in `generators`, the other six in `space_algebra`): `generators` 18, `space_algebra` 174, `N_PATHS` 203 `[R]`; each builder re-reads the pins at its tip. Each unit that adds or deletes a concrete operator class edits A0's `END_PATTERN` and `EXPECTED_VERDICT` in its own commit (G0d reddens otherwise).

The debt entries whose class's concept is wave W2: 46 by the stated predicate (class-comment concept of the entry's class `[M]` `p_debt51.py`, `debt51.out`); the dossier's 51 is unreconciled until its five extra entries are named, and the dossier is not available to this draft. Seven tagged `SCOPE-BOUNDARY[guard]` doors name W2 (`isotropic_transfer.py:141`, `multiplication_operator.py:227`, `direct_sum.py:630`, `axis_marginal.py:496`, `spaces/moment_head.py:58`, `trial_test.py:33`, `kernel_projection_gauge.py:172`): five name "W2 of the chart" in their machinery sentence; the first two sit in transport atoms (W4 by W2-R1) and their tags are stale for W4 to repair (SQ8); no W2a unit retires any of the seven.

---

## 10. For the maintainer

Only what the rulings W2-U1 to W2-U9 and SQ1 to SQ16 leave open, and what disagrees with the tree.

### 10.1 Questions with options

**Q1. Is "being an identification" a predicate on classes or a typed object?** W2-U9 says a leg is its own identification, so its adjoint is the other leg. The unified predicate needs to know that. Measured: it is satisfied by two classes (the legs) folded through `_DualOperator` and `InverseOperator`; with it the 84 rows of `test_dual_metric.py` pass and 0 of the non-identification instances are refused (1118 of 4171 instances of the instrument's population (696 structural plus 3475 derived) have `codomain == domain.dual()`, all 1118 legs (`RieszLowerOperator` 559, `RieszRaiseOperator` 559), refused by the unified predicate 0 of 1118 `[M]` `scratch/ontology/w2/spec/p_unified.py`, `-O` and plain). Options: (a) the class-declared capability `identifies` with the fold, as built in A3, tagged `ELEGANCE-DEBT[adjoint] W3`: it is a per-class override of the same family as `is_metric_free_adjoint`, so it is a table of two classes plus two folds, which W2-U9 forbids as the permanent state; (b) the identification as a typed value (`Identification(space, partner)`) that mints its legs and stamps each with it, so `identifies(op)` reads a field and no class is named; this is the object W3's question (kind on the space or on the identification) is about, so its design belongs with W3. A3 builds (a) because W2a cannot answer W3's question; recommended, `[R]`: (b) in W3 and the tag retires there.

**Q2. The axis form and `&` (elegance M9).** Today every factor is bound to the WHOLE space and acts on one axis through `axis=`. Under the new product `A_k` acts as `A_k (x) id_rest`. Options: (a) keep the axis operators whole-space and the class holding two forms dispatched by the factor ends (built in A4, tagged); (b) re-spell every `axis=` operator as a factor operator lifted by `(x) id_rest`, retiring the `axis=` parameter, which touches 136 `DiagonalOperator(` calls in 19 files and the whole-space ends A1 gives `TraceRestrictionOperator`; (c) two classes. A4 builds (a) with the lift identity gated (G5c). Recommended, `[R]`: (b) once U9b and U10 have landed, as the unit that removes the interim.

**Q3. An unplaced `DiagonalOperator` in W2a.** W2-U6 says a field declares its space, required; SQ5 keeps it optional for one interim. With W2-U7's placement an unplaced field is the same state as an unplaced identity, so it is placed by a neighbour (an endomorphism only). Is an unplaced field legitimate at all once W2b flips the parameter, or is placement reserved for the constants 0 and 1? Options: (a) reserved for constants (the field is placed at construction, the flip makes it so); (b) the field may be placed by a neighbour like a constant. Recommended (a), `[R]`: a function is an element of one space's function algebra, a constant is not. This does not block A2; the interim holds both.

**Q4. Where does a zero placed on two different spaces live?** W2-U7 says one zero concept, placed by neighbours. `PointwiseOperator` is read as multiplication by a function, which a placed zero `V -> W` with `V != W` is not (there is no function on a space that maps to another). Today `ZeroMorphism` is outside `multiplier` (a `LinearOperator` directly) and `ZeroOperator` is inside it. Options: (a) `ZeroOperator` stays a member of `multiplier` in both states and the concept's definition widens to "the constants 0 and 1 and the fields", the placed zero between two spaces being the one non-endomorphic case; (b) the zero leaves `multiplier` for a concept of its own (the zero of a hom-set), minting a head (the pin of 66 moves by +1, ledger content under SQ14) and leaving the identity and the field in `multiplier`; (c) the identity and the zero both leave for a concept `unit` of maps placed by neighbours, the field alone staying in `multiplier`. A2 builds (a) as today's placement of the unplaced classes and records the disagreement in the concept's definition; recommended, `[R]`: (c), because "placed by a neighbour" is the property the two share and the field does not.

### 10.2 What disagrees with the tree

- **True-ends R11** ("`.H` refuses on `V -> V*`", `.claude/plans/true_ends.md:54`) has no carve-out; the Riesz legs are `V -> V.dual()` and their adjoint is the other leg (the module states it: `RieszLowerOperator.is_adjointable`, "the law ♭ᴴ = ♯", numerics_untangling ruling 26), and 84 rows of `test_dual_metric.py` pin it. W2-U9 amends R11 by the derived exception; the plan's R11 text is to be re-read by the maintainer.
- **"64 of 64 operator classes FIT"** has no instrument and cannot be reached in W2a (22 of 69 classes read wrong variance, on atoms W4 re-binds); the plan's B12 already moves it to W4.
- **"118 red gates"**: the five files carrying `#707 Step A` collect 130 xfail items; W2a flips 4 (SQ8).
- **`ELEGANCE-DEBT[retraction] W2`** has 0 sites `[M]` `p_reds.py` R-A5 (`/usr/bin/grep -rn "ELEGANCE-DEBT\[retraction" orpheus` 0; the same grep with `guard` finds 57, the positive control); W2-U5 is W2b's.
- **W2-U6's sentence** "the identity and the zero must be an endomorphism" is replaced by W2-U7; the zero is placed on any pair (11.5 of draft 1 is now ruled).
- **The real file sets** force three interims: the transport `BoundOperator` subclass, `ZeroMorphism`, the unplaced tensor factor (SQ15, SQ16); each is on the path to the end state and none is a structure W2b tears out. The remainder is smaller than what each landed in A1, A2 and A4; A4's landed part (the product form with its law and descent propagation) is larger than its remainder (the retirement of the dispatch), so no unit moves whole to W2b.

### 10.3 Interim debt the maintainer is told about

1. `transport/operators/bound_operator.py::BoundOperator` survives as a subclass of `StoredEndsOperator` (`ELEGANCE-DEBT[ends] W2b`; blocker `tests/gates/transport/test_bulk_lift.py`, U9).
2. `ZeroMorphism` stands beside `ZeroOperator`'s placed form (`twin` row, `ELEGANCE-DEBT[zero] W2b`; blockers `test_sn_boundary_realizer.py` U10, `test_snmesh_realizer_wiring.py` U9).
3. An unplaced tensor factor is accepted in the axis form (`ELEGANCE-DEBT[ends] W2b`; blockers six U9/U10 test files).
4. `DiagonalOperator`'s `space` is optional (SQ5).
5. `identifies` is a class-declared fold (Q1, `ELEGANCE-DEBT[adjoint] W3`).
6. The tensor class holds two forms by dispatch (Q2).

### 10.4 The finding that matters for correctness

On a singular space `AdjointOperator.inverse` returns a stored `inner.inverse().H` differing from the computed round trip by 6.41e-2 on the instrument's two-sided live block (S4). The first count "0 of 27 mints in three adjoint solves used a singular end" is carried and is not the population: 20 `AdjointOperator` instances with a singular end are constructible and 1296 of 1365 `_DualOperator` mints on the order-1 box have one `[M]` `instruments/report.md:307-308` (read), so the defect is latent only for the measured solves. A5 closes it.

---

## 11. Decisions where no ruling decides, and the answers to the SHOULD and NOTE findings

1. **The end-pattern table is a literal** in `tests/_harness/operator_ends.py` with the completeness gate G0d (a registry field would change the concept-table tooling for an `[R]` reading).
2. **A0's population is the fixtures plus direct seeds plus the mesh-free `RealizedSum` seed.**
3. **Class verdict is the worst over instances** (order wrong space, wrong variance, no ends, undecided, FITS); the dossier's per-class-and-hub aggregation agrees on FITS and no ends.
4. **The stored-ends class is in `operator.py`** (M1), not a new module, and is named `StoredEndsOperator`, by what it is. Alternative: move the contract below it: rejected, it moves `LinearOperator` and its 69 subclasses' import root.
5. **The transport `BoundOperator` is a subclass, not a re-export**: a re-export is a shim; the subclass holds the extent check that really is transport's.
6. **`c I` stays a one-term sum with coefficient `c`** (the ring action); no typed `Scalar`.
7. **Under the pin I would have chosen the same heads** (SQ14 asks): `PointwiseOperator` stays the head of `multiplier` on merit (multiplication by a function is the concept; the constants and the field are its members), `adjoint` keeps `AdjointOperator` as its one head, `ends` moves its head 1 to 1. The pin and the merit agree, so the pin constrained nothing.
8. **A5 predicate placement:** the leaf test is exact and the oracle; derivation by law is an implication; no flag on classes (a declared flag is prose, X3).
9. **A3 before A5:** the descent refusal is one more clause of the predicate A3 mints.
10. **W2-U5 is W2b's**; so is the capability declaration (SQ11, `is_<cap>` is defined 88 times in 26 production files, a fifth predicate `is_metric_free_adjoint` has no Protocol, and two of the defining files are in U10 and one is W2b's).

**The SHOULD and NOTE findings of the two checks** (each applied, or answered here):

| finding | answer |
|---|---|
| S1 G5b oracle shares its upstream | applied: oracle `P_V^-1 A^T P_W` from the weights in numpy (G3b) |
| S2 two adjoint classes | applied: one class (2.3) |
| S3 `RieszLowerOperator(space, on=...)` | applied: built from an identification, two constructors |
| S4 SA-6's bitwise involution is the shortcut | applied: G3 also gates the computed double adjoint on the live block |
| S5 sum law keyed on scalar | applied: keyed on `unplaced`/placement (2.2) |
| S6 DW-A1 target contradicts DW-A2 | applied: DW-A1's target is the RECORD plus per-unit deltas (section 7) |
| S7 G0e as the red row | applied: mutations (1), (3) name A0-2 and the pin; G0e is a subprocess row |
| S8 A0-2 from an `[R]` table | applied: labelled RECORD |
| S9 #705 tag overstated | applied: debt part and input-boundary part separated (6.4) |
| S10 `DualPairing.adjoint(op)` takes one pairing for a map needing two | answered: the method stays (SA-6 pins the name, follow-up if W3 changes it); it forms the partner pairing from `(op.codomain, self.on)` and refuses `op.domain != self.left`, a guard on an input boundary |
| S11 no gate relates the two families | applied: G3d |
| S12 `.H` of a scalar | applied: stated (2.2): `I.H is I`, `(2.5 I).H` a wrapper |
| S13 G1e contradicts A1's list | applied: edited only at construction |
| N1 G3d/G3e arithmetic rows | applied: documentation rows with their mutation (G2g) |
| N2 the operator tensor product has 0 production consumers after the dead `& I` retires | answered: the latent consumer is W4's per-leg kernels; named in 2.4 |
| N3 zero-weight trace carriers | applied: A5's opening measurement includes them (32 of 64 tangential slots per the `RieszRaiseOperator` docstring); "0 of 44 hub four-space members have a kernel" is the fixtures' reading `[M]` `inst/p_hubranks.py`, control rank 2 of 3 |
| N4 `_agreed_space` is not a second door | stated (2.4) |
| N5 the 16 mints admitted by a named reason | applied: G3h |
| N6 order | A0, A1, A2, A3, A5, A4 |
| checker S1 door blast on singular mints | applied: 6.4 opening measurement |
| checker S2 G1c no first red | applied: removed, folded into G1a (G1f) |
| checker S3 G6a oracle | applied: G5a |
| checker S4 DW-A1 target | applied |
| checker S5 zeros without control | applied: every zero has its control (G2d, 10.2, 8.4); the "wrong variance" `git grep` zero is dropped (the string is the verdict's own name) |
| checker S6 `outer(` 16 test calls | applied (6.1) |
| checker S7 registry census | applied (6.0) |
| checker S8 the branch's other hunks | applied (3.3) |
| checker S9 "at most 4 matvecs" | marked `[R]` (6.4) |
| checker S10 G3d population | applied (G2g) |
| checker S11 head pin and `concept_seed.toml` | applied (sections 7, 9) |
| checker S12 zero takes any ends, not put to the maintainer | ruled by W2-U7 |
| checker NOTE 1 to 8 | U6 11 and U11 3 shared files are edits on landed code; the three wrong paths fixed (6.1 `p_reds.py`; `tests/gates/sn/operators/test_quotient_adjoint_sn.py`; `test_adjoint_k_on_singular_carriers.py` exists only on `fix/predicted-shortcuts`); `ends_ast` partition: 23 stored, 9 computed, 6 delegated, 3 None, 37 inherit, 1 `field` = 79; `TraceRestrictionOperator` is a storing leaf with optional ends today (not an omission and a hand-store both); W6's counts are at `ontology_w6_spec.md:1412-1413`; `RankOneOperator`'s first parameter is `reconstruction`; G5a's plain run passes; marker misuse fixed (G0a, G0d) |

---

## 12. Refuted candidates, each with its reason and the question it was refuted for

- **A new module `numerics/bound_operator.py` for the mechanism.** Refuted FOR "can the mechanism sit in its own module?": `operator.py` must subclass it for `ZeroMorphism` and the legs, so `operator.py` imports it at load and it imports `LinearOperator` from `operator.py`: an order-dependent cycle (M1). The fact: the contract and the mechanism are one module.
- **Move the transport class and re-export from its old path.** Refuted FOR SQ15: a re-export is a shim; `test_bulk_lift.py` (U9) pins the path and the subclassing.
- **`BoundOperator` as the base of every class that answers its ends.** Refuted FOR W2-U1: four ways of answering (`ends_ast.json`, 79 classes: 23 store, 9 compute, 6 delegate, 3 None, 37 inherit, 1 `field`); the mechanism is the store case only.
- **A second adjoint class `PairingAdjoint` with its own involution.** Refuted FOR W2-U9: the same structure `sharp_iota . dual . flat_iota` for two identifications; the refutation in draft 1 ("one class cannot carry both codomains") was false once the codomain derives from the legs.
- **Refuse `.H` whenever `codomain == domain.dual()` at the door.** Refuted FOR "does the refusal keep the legs?": reddens 7 of 84 rows of `test_dual_metric.py` and refuses 1118 leg instances (`check/c4_refusal_blast.out`, `c4_riesz_h.py`); the fact: the exemption is the identification, derived.
- **A descent door on `_DualOperator`.** Refuted FOR the kernel condition: the transpose is metric-free and exact on every row (S2, S5 read 0), leaking operators included; a door would refuse correct output (M6); the branch has no such door either `[M]` (`git show fix/predicted-shortcuts:orpheus/numerics/operator.py`, `preserves_kernel` at 3 call sites, none in `_DualOperator`).
- **A separate bound identity class `id_V`.** Refuted FOR W2-U7: no second identity concept; one class in two states.
- **`PointwiseOperator` deleted.** Refuted FOR the concept (SQ14: the pin is not a reason): it is the head of `multiplier`, multiplication by a function, whose members are the constants and the field; what its four readers need is a predicate on placement, not the class's deletion.
- **A shortcut flag declared per class (`preserves_kernel = True`).** Refuted FOR "how is exactness predicted?": prose (X3); the exact test is the oracle.
- **A one-vector probe for the kernel condition.** Refuted: a structured leak passes deterministically (the true-ends plan's list).
- **Take `fix/predicted-shortcuts` as a merge or cherry-pick.** Refuted FOR "can the dossier's conflicts be resolved?": 79 of 92 rows fail on the API drift and its hub hunks sit in U9, U10 and W2b files.
- **A6 (the capability declaration) in W2a.** Refuted FOR SQ7's condition: 88 `is_<cap>` definitions in 26 files (SQ11).
- **Refuse an unplaced tensor factor now.** Refuted FOR SQ10: six U9/U10 test files pin `X & IdentityOperator()` (SQ16).

---

## 13. Left to W2b, as a checklist with the file that blocks it

| item | blocker (U9/U10 file, or the owner) | tag |
|---|---|---|
| retire `transport/operators/bound_operator.py::BoundOperator` (the extent check becomes a free function of `_energy_conformity.py`; test re-import) | `tests/gates/transport/test_bulk_lift.py` (U9) | `ELEGANCE-DEBT[ends] W2b` |
| delete `ZeroMorphism`, re-point its 5 production calls (`operator.py` x3, `kernel_projection_gauge.py`, `realized_operators.py`) and 10 test calls | `tests/gates/sn/operators/test_sn_boundary_realizer.py:179` (U10), `tests/gates/sn/operators/test_snmesh_realizer_wiring.py:393` (U9) | `ELEGANCE-DEBT[zero] W2b` |
| refuse an unplaced tensor factor; retire the dead `& IdentityOperator()` at `isotropic_transfer.py:523` and `realized_operators.py:154` | `test_fission_operator.py:382-385`, `test_isotropic_fission.py:321`, `test_fission_adjoint.py:244-260`, `test_snmesh_realizer_wiring.py:84`, `test_operators_apply_typed.py:697` (all U9; the last also U10), `test_sn_boundary_realizer.py:225-421` (U10) | `ELEGANCE-DEBT[ends] W2b` |
| retire the dispatch of the tensor class by re-spelling `axis=` as lifts | `numerics/trace.py:337` (U10), `tests/gates/transport/test_multiplication_operator.py` (U9, U10), 136 `DiagonalOperator(` calls | Q2 |
| flip `DiagonalOperator`'s `space` to required; `RadialCharacteristicReconstruction`'s ends | `numerics/trace.py:337`, `sn/operators/radial_characteristic.py` (U10) | `ELEGANCE-DEBT[ends] W2b` |
| the albedo's `ELEGANCE-DEBT[ends] W7` tag in the file | `diffusion/boundary_realizer.py` (U9) | SQ6 |
| capability declaration (the old A6) | design not settled by W2-U2 alone: 88 `is_<cap>` definitions in 26 files; includes `sn/operators/radial_characteristic.py`, `sn/operators/windowing.py` (U10) and `numerics/coupled_system.py` (W2b); a fifth predicate `is_metric_free_adjoint` without a Protocol | SQ11 |
| W2-U5: `InnerProductFunctional` onto the retraction family; `RankOneOperator.is_adjointable`'s `isinstance`; `ELEGANCE-DEBT[retraction] W2` (0 sites) | `numerics/functional.py`; the retraction family generalised to a given covector is the pullback pair | W2b |
| re-spelling `AxisRetractionOperator`, `AxisSectionOperator`, `AxisPullbackOperator`, `CoupledOperator`, `SystemRestrictionOperator`, `KernelProjectionGauge` onto `StoredEndsOperator` (2 of them still assign `_domain` by hand) | W2b rewrites their files | DW-A3 |
| S9, S10 (stored pullback pair); the branch's hub hunks (`zeros_factory` in `sn/problem.py` U9, U10 and `diffusion/augmented_mesh.py` U9; `full_field_space.py`; `coupled_system.py` `kernel_basis`/`member`/`coordinates_of`); `test_adjoint_k_on_singular_carriers.py` (exists only on the branch); the SN-hub deltas of `test_quotient_adjoint_sn.py` | U9, U10 and W2b files | W2b |
| the tensor over a direct sum's summands; the block operator's `.H` | W2b's block operator (SQ4) | `SCOPE-BOUNDARY[guard]` |
| NM-2, SA-5 (25), SA-7, SA-8 | SA-5 waits on W4's atoms; SA-7, SA-8 on W5's solver path | |
| `SpacePartition`, `Ordering`, #741, #743 | W2-R7, R8 | W2b |
| seeds needing U9b's mesh builders: the reflective slab, the mixed-wall box, the albedo-one diffusion slab | 1098 instances and no class; builders `tests/_harness/meshes.py` | section 3.1 of draft 1 |
| the two stale `SCOPE-BOUNDARY` tags for W4: `isotropic_transfer.py:141`, `multiplication_operator.py:227` | W2-R1 | SQ8 |

---

## 14. Amendment record

**Elegance cold read (11 MUST).**

| id | finding | where answered |
|---|---|---|
| M1 | import cycle in the new module | 2.1, 3.5, 6.1 G1c (the mechanism is in `operator.py`; two-order probe with a planted cyclic model); section 12 |
| M2 | stored-ends forced on derived classes | 2.1 (store, derive, delegate, unplaced; 6 leaves store, `OperatorSum` and the legs derive), DW-A3 (8 hand-held today, 2 W2b's after, the 31 and 69 printed) |
| M3 | `.H` refusal refuses the legs | 2.3, 3.1 (84 of 84, the 1118 leg instances), DW-A7, DW-A8, G3f; Q1 for the shape |
| M4 | the refusal added beside `posed` | 2.3 (`adjoint_refusal`, `posed` its derived verdict), G3g |
| M5 | exactness stated as equality on the two-sided live block | 2.3, 3.2 (codomain-side reading, one instrument), G4c |
| M6 | a door on `_DualOperator` | 2.3, G4g, section 12 (no door) |
| M7 | derived verdict gated equal to the exact test | 2.3, G4f, G5e (implication plus a witness row) |
| M8 | bound identity absent while A2 makes `IdentityOperator` end-free | 2.2 (one class, two states, W2-U7), 6.2 |
| M9 | `&` has two meanings | 2.4, 6.5 G5c, Q2 |
| M10 | A6's design not settled | A6 leaves W2a (SQ11), section 13 |
| M11 | `PointwiseOperator` readers not censused | 2.2 (4 readers in `operator.py` and the 1 test reader listed, one predicate `unplaced`), 3.4, G2i |

**Structural check (10 MUST-FIX).**

| id | finding | where answered |
|---|---|---|
| 1 | across refusal refuses the legs, the 1118 skipped | 3.1, DW-A7, DW-A8, 2.3 |
| 2 | A4's retirement reddens U9/U10 tests | 6.5 Files, 13 (the retirement is W2b's, with the six blocking files) |
| 3 | disjointness counted only `.py` Files | 7 (docs and ledgers named, the theory pages allowed by SQ10, ledgers under W2-R4) |
| 4 | A1 lists `test_bulk_lift.py` | 6.1 (not edited; the transport class and path survive, SQ15) |
| 5 | wave 1 not file-disjoint | 7 (A0 first and alone, SQ12; pairwise shared files named) |
| 6 | A6 | out of W2a (SQ11), 13 |
| 7 | `multiplier`'s head, the pin 66 | 2.2, 7, 9, 11.7 (head unchanged, delta 0 per unit, SQ14) |
| 8 | the NM-3 contradiction | one reading throughout: NM-3 flips in A3 (DW-A6, 3.1, 6.3, 13 carries no NM-3 row) |
| 9 | "bound identity" names no class | 2.2 (the placed identity of W2-U7) |
| 10 | W2-R2's 31 classes | section 1 (31 counted, 69 printed beside) |

**The checker's twelve flagged `[M]`** (8 that differ, 4 that did not answer their sentence): registry 88 against 94 and the six multi-line headers (6.0); `ends_ast` 78 against 79 (section 12); `outer(` 16 test calls (6.1); the branch's other hunks (3.3); U6 11 and U11 3 shared files (7); W6's counts at `ontology_w6_spec.md:1412-1413` (7); the "at most 4 matvecs" now `[R]` (6.4); G5a's plain run done (6.3); `[M]` on absences G0a and G0d removed (6.0); "hub pairs" restated as 392 pairs of 11 `MultiplicationOperator`s (G2g); the 0 of 177 filter given its planted control (G2d); the refusal blast population extended to the legs (3.1).
