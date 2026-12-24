# W2a unit A5b `descent` (wave 5; W2-U3, W2-U8, #705)

Replaces section 6.4 and the A5 hand-off. Base: `refactor/ontology` @ `f04836c18`, which holds unit A5a (`.claude/plans/ontology_w2a_a5a.md`) merged. Rulings: SQ50, SQ51, SQ55 to SQ58, SQ72 to SQ105 (section 12 gives each its line; the texts are in `scratch/ontology/w2/spec/rulings_spec.md`). #831 is not in this unit: it is A5c (SQ100.1), notes in `scratch/ontology/w2/spec/a5_reverify/a5c_lift_invertibility_notes.md`, built next.

**Markers.** `[M]` measured on a tree without descent code; a count that A5a could move was re-read at `f04836c18` ("re-base", `a5_review/qa/rebase/`), and the directories below are under `scratch/ontology/w2/spec/`. `[sim]` or `[M replica]` is a reading of a simulation of this design, because the tree has no descent code: "elegance" is `a5_review/elegance/` (`fold2.py`, `p1` to `p29`), "qa" is `a5_review/qa/` (`a5sim.py`, `v*.py`), "mine" is `a5_reverify/`. The older replicas call the retired `raise_` and read `UNDECIDED` everywhere on this tree without an error; the ones that run are in `a5_review/qa/rebase/rep/`. **The builder re-reads every such count on built code; none is a pin until then.** `[R]` reasoned, not run.

**What A5a left, which this text uses** (`[M re-base]` 2026-12-23). `RieszLeg` is `@final` and holds its `riesz_pair` alone. The transpose of a leg is the action of the leg of `RieszPair.transpose()`, the pair at `partner(V).dual()`. `RieszPair` refuses an unmet identification at construction with `NotIdentifiable`; the doors of the adjoint refuse it with `UnmetIdentification`. `leg.dual()` is a `_DualOperator`. The mutation that drops one leg of a built adjoint, by position, is `with_one_leg_dropped` of `tests/_harness/one_leg.py` (positions `domain_leg`, `codomain_leg`).

## 1. Outcome

- `A : V → W` has a three-valued verdict relative to an identification `d`, `DescentVerdict = DESCENDS | LEAKS | UNDECIDED`. **A verdict is a proof or it is not given** (SQ82).
- Production operators are decided by laws read from their structure, with 0 applications (SQ86, SQ95). The exact test is the oracle of each law and the path of an atom that has none.
- `adjoint_refusal` gains a fourth arm, `NotDescending`, after `adjointable`, `Unbound` and `UnmetIdentification`, on `LEAKS` only (SQ72). `UNDECIDED` is admitted.
- `A.H` is invertible iff `A` is invertible and both `A` and `A.inverse()` read `DESCENDS`, each by its own verdict (SQ83).
- The involution returns the stored inner only where it reads `DESCENDS` or the inner is metric-free (SQ58).
- DW-A9, DW-A10, DW-A11 become build rows (SQ75).

## 2. The mathematics

`A` descends relative to `d` iff `P_W A (I − P_V) = 0`, `P` the projectors of `d`'s kernels. `Identification.kernel_basis(V)` answers on both arms: the whole arm `V.kernel_basis()`, a label arm `V.kernel_basis_on(on)`, and **at a space the identification does not meet its form is the identity on every slot, so the basis is empty** (SQ85, SQ93). `kernel_basis()` is `kernel_basis_on(every label)`, one body. No `KeyError` path remains. (`Identification.meets(V)` returns the reason, a string, when the space is NOT met and `None` when it is.)

For a leaking `A` no operator satisfies `<A x, y>_W = <x, A^d y>_V`: at `x = r` in the kernel the right side is 0 and the left is `<P_W A r, y>_W`. `[M]` `item2.log`: 0.70 at `y = e_1` on the planted leaker; 12 of 17 G3w members leak per singular family, residuals 0.44 to 51; the 5 others read 0.0. Production holds 0 leakers.

**What `is_invertible` means in this tree** (SQ99.1): invertible on the quotient by the form's kernel. `L + C` answers True and sends its whole trace kernel to 0 (`[M elegance p24]` 224 of 224 kernel vectors on 2-D diamond difference, 320 of 320 linear discontinuous, 8 of 8 cylinder). It never says "bijection", and no law below reads it as that. The property's docstring states this.

**The injectivity fact** (minted here). `LinearOperator.is_injective`: injective on the WHOLE space; False on the base, so an unproven class is never taken for injective. True on `DiagonalOperator` with no zero entry and on a `MultiplicationOperator` on a plain (not composite) binding whose engine is True, both derived from the engine's own scan; never on `L + C`, the scheduled implicit part or a coupled grid. `MatrixInverseOperator` proves it for its own forward by construction.

## 3. The fold

One function, `descent_verdict(op, d) -> DescentVerdict`, in `orpheus/numerics/operator.py`, four steps:

1. **Empty kernel:** `d.kernel_basis(op.domain)` has 0 columns → `DESCENDS`.
2. **The law:** `op.descends_by_law(d) -> DescentVerdict | None`. A value rule on every class that has one; the base returns `None`, as `_adjoint` does. No `isinstance` ladder in the fold.
3. **The promise rule** (SQ99.5, SQ100.4): an operator that carries a promise tolerance, or holds one as a part (scalar multiple, sum, word, block, dual, adjoint), and is not proven by step 2, is `UNDECIDED`. The probe does not run: the exact test would read the tolerance as a leak (`[sim qa v5_green.py]` `LEAKS` at tolerances 1e-6, 1e-9 and 1e-12 on `G`, `2 G`, `D @ G`, `D + G`, `G.dual()`, 15 of 15, on a system that descends). The fact is typed on the operator, `promises_to_tolerance`, and derived, not dispatched: the base property is `any(p.promises_to_tolerance for p in self.operands)`, **one definition** (SQ102.2); `GreenOperator` alone answers True for itself (`[M re-base]` `census2.py`: 1 of 80 `LinearOperator` subclasses under `orpheus/` stores a tolerance). **`operands` is the one walk over the operators an operator holds as its parts** (SQ104.1): a member of `LinearOperator`, `()` on the base, stated by each class that has parts. The families of the algebra state what the ladder `_parts` (`operator.py:2609`) says of them today: `OperatorSum` (its terms' operators), `OperatorProduct` (`factors`), `_DualOperator` and `AdjointOperator` (`inner`), `FusedAtom` (`expanded`), `TensorProductOperator` (`ops`), and `InverseWrapMixin` (`inner`, so the five inverse wrappers). The holders state theirs: `CoupledOperator` (its present blocks), `FlattenedOperator` and `BulkLift` (`inner`), `KernelProjectionGauge` (`_projector`), `DiffusionBoundaryOperator` (the values of `face_laws`). `_parts` retires onto it: every fold that read `_parts(op)` reads `op.operands`; what that does to the placement is section 3.0. `[M re-base]` `holders2.py`: 30 of 80 classes declare an operator-typed field; 17 state `operands`; the other 13 declare a type to which neither `GreenOperator` nor a covered class can be assigned; 0 are open. A class that forgets is caught by G4hold.
4. **The probe:** the exact test on the operator as a whole.

A part with an end `None` proves nothing: it is not read as `DESCENDS`; a composite holding one gets no law and is decided by steps 3 and 4 on the whole (SQ82). An operator whose own end is `None` never reaches the fold (`Unbound`, or metric-free).

**A law composes over laws only** (SQ101.1). Inside a law a part is *proven* when step 1 or step 2 decides it: its kernel is empty, or its own `descends_by_law(d)` answers. One helper, `_proof(op, d) -> DescentVerdict | None`, runs those two steps (a part with an end `None` that is not metric-free answers `None`); it is the first half of `descent_verdict` and the only thing a law calls on a part. A law never calls `descent_verdict` and never reads its memo, because that verdict may be one the exact test decided, which is a measurement with a floor and never an input to a proof. A part whose `_proof` is `None` makes the law answer `None`, and the whole goes to steps 3 and 4 on the whole. Step 1 belongs to `_proof`: `[sim qa fin/run.py]` with it, 0 applications and `k` and flux bit-identical on 6 of 6 adjoint solves, and 0 of 94 population verdicts move; with `descends_by_law` alone, both cylinder eigen solves are refused (the substitution reads `UNDECIDED`). Outside the laws, "reads `DESCENDS`" means the verdict of `descent_verdict`, by law or by test.

**Memo** (SQ90, SQ99.2). Keyed by operator IDENTITY and `d`, covering composites; it holds verdicts of `descent_verdict` and no law reads it (SQ101.1). Store: a module-level dictionary keyed `(id(operator), d)`, each entry removed by a `weakref.finalize` when the operator dies; it works for frozen and slotted classes (`[M]` `weak.py`: 65 of 65 classes of the population support weak references, re-base). A `StoredEndsOperator` is not judged before its ends are set. It is not keyed by content: `StreamingOperator` is unhashable, two mints of a sweep or substitution inverse compare unequal, and a planted pair that compares equal reads `LEAKS` and `UNDECIDED` (`[M elegance p23, p27]`). That equal operators have equal ends is kept as a row (G4eq) and is not a premise of the memo.

`undecided_atoms(population) -> Counter[class]` lives in `tools/ontology/w2_adjoint_census.py` (SQ90, SQ94).

### 3.0 The placement over `operands` (SQ104.1, SQ105)

`_parts` held two facts in one list: what a node is built of, and that its ends are DERIVED from those parts, so that a neighbour may place an unplaced map inside it. A holder has the first and not the second: it states its ends, and an unplaced identity inside it is placed by the holder, never by a neighbour. **Retiring `_parts` with the folds unchanged breaks diffusion.** The mirror law of a diffusion wall is `albedo * IdentityOperator()`, unplaced (`boundary_realizer.py`), so the walk now meets it inside `DiffusionBoundaryOperator`. `[M]` `sq104/folds.py`, `moved.py`, 3098 objects, before against after:

| fold | identical | moved |
|---|---|---|
| `is_metric_free_adjoint` | 3098 | 0 |
| `_unplaced_leaves` | 3097 | the boundary operator `diffusion.loss._terms[3][1]` reads as unplaced although it states both ends |
| `_holds_unplaced` | 3091 | 7: `diffusion.loss`, its boundary operator, `diffusion.pencil.lhs`, `diffusion.resolvent`, `diffusion.resolvent.H`, `diffusion.resolvent.H._dual`, `diffusion.resolvent.dual()` |
| `_placed` | 3091 | the same 7 raise `TypeError: no placement law` |

`[M]` `plug_literal.log`: on `tests/gates/diffusion` and three operator files, 96 failed, 304 passed; with the rule below, 400 passed. Today's answers are the right ones: all 7 state both ends. With a mirror on both walls the unchanged walk is worse than loud: `passes_ends` reads True, so a product ignores the ends the operator states (`mirrors.py`).

**The rule** (SQ105), in the same commit as the retirement:
- `_unplaced_leaves`: a node that states an end of its own is not unplaced. This is today's clause of the sum, said of every node, and it is ONE predicate, `states_an_end`, which `_placed` reads too.
- `_placed`: a node with no placement law is returned as it is in two cases: it has no operands (nothing to place), or it states an end of its own (it is placed by its own statement). **A node that has operands, states no end and has no law still raises the `TypeError`**: that refusal tells a new family of the algebra that it owes a law. A node none of whose operands changed is returned itself, not rebuilt. `_holds_unplaced`, whose one reader is `_placed`, then has no work and retires.
- **The law of the inverse is the family's.** Four of the five inverse wrappers (`SweepOperator`, `GreenOperator`, `MatrixInverseOperator`, `CoupledSubstitutionOperator`) derive their ends from `inner` through `InverseWrapMixin` and have no branch today. Over an operator that declares no ends they would now reach the raise, where today `A @ M.inverse()` composes (`[M]` `sq105/ends.py`, `MatrixInverseOperator` and `SweepOperator`; no object of the population and no test does it). So the branch reads `InverseWrapMixin` in place of `InverseOperator`: place the inner on the exchanged pair, return the wrapper itself where the inner did not change, else `n.inverse()`. `[M]` `ends_mixin.py`, `cmp_mixin.py`: both compose again, and the population reads as without it.
- **Known limit.** A family that derives one end and leaves the other undetermined reads as stating an end and would pass with no law. The class walk of G4law covers it: every class that states `operands` and derives an end from them has a branch in `_placed`. `[M]` `walk_ast.py`: of the 12 classes that state `operands`, 7 derive (`OperatorProduct`, `_DualOperator`, `AdjointOperator`, `FusedAtom`, `TensorProductOperator`, `InverseWrapMixin`, `FlattenedOperator`); with the branch above, 6 have one. `FlattenedOperator` is pinned by name as the one exception: `operator.py` cannot import it, its three production mints flatten operators that declare their ends, and over one that does not it raises.

`[M]` `sq105/cmp.py`, the rule over `operands` against today: `_unplaced_leaves` and `passes_ends` 3098 of 3098 identical; `_placed` on four pairs of ends places the same objects, with the same result (40 on a pair of foreign ends). The one difference: today it rebuilds an already placed word as an equal new one (97 objects on their own ends; 4 of them, duals of a scaled tensor product, with the scalar moved outside the dual), and the rule returns the word itself. No map changes. Nothing raises over the population. `[M]` `narrow_a.log`, `narrow_b.log`, `narrow_nk.log`, the rule with today's branches: 400 passed and 4 xfailed on the selection above; 10258 passed, 3 skipped, 39 xfailed over the not-slow tests of `numerics`, `transport`, `sn/operators`, `homogeneous` and `cross_method/w1`; 11 passed and 2 xfailed in `test_near_kernel_witness.py`; no test reached the raise. With the inverse family's branch (`mixin_a.log`): 400 passed, 4 xfailed.

### 3.1 The laws

Each law states its premise, the premise is asserted where the fact lives (SQ95), and each has the gate "law equals exact test" (G5n for the numerics classes, G5s for the rest) with the construction that falsifies the premise. `None` sends the operator to steps 3 and 4.

| class | law | premise, and where it is asserted | falsifier |
|---|---|---|---|
| `CanonicalMap`, `ZeroMorphism`, `ZeroOperator`, `IdentityOperator` | `DESCENDS` | metric-free | none: L4 |
| `RieszLeg` | `DESCENDS` under **every** `d` (SQ89) | the leg acts slot by slot; `RieszLeg` is final, so no subclass can break it | a leg that adds a kernel component (M5-16) |
| `AdjointOperator` relative to `d` | `DESCENDS` (T1) | built only by the door | relative to another `d'`: `None` |
| `_DualOperator` | its inner's answer to `dual_descends_by_law(d)`. **`LinearOperator.dual_descends_by_law(d) -> DescentVerdict \| None`** (named here, SQ104.2) is the law of the operator's dual relative to `d`, `d` read on the dual's own ends; `None` on the base: no law, the exact test decides. It is a second fact of every operator beside `descends_by_law`, because the dual reads the rows where the operator reads the columns. Two classes state it: `RieszLeg` answers `DESCENDS`, and `_DualOperator` answers its inner's `descends_by_law(d)`, since the dual of a dual is the operator. The dual of a leg has the action and the ends of the leg of `riesz_pair.transpose()`, so it is a leg in value (SQ89, SQ103); it is not returned as a leg because `A.dual().dual() is A` would break on a label arm. **`descends_by_law` of the dual never reads the inner's `descends_by_law`:** `A` descends iff its columns on `N_V` land in `N_W`, its dual iff its rows on `N_W` vanish off `N_V`, and neither gives the other | stated by the leg, on the leg; no type test in the wrapper (`RieszLeg` is final, so no subclass inherits the answer wrongly) | a law that reads the inner's verdict: `[M re-base]` `legdual.py`, of 200 dense maps on a singular space 60 descend and have a dual that leaks, 76 leak and have a dual that descends |
| `OperatorSum`, `OperatorProduct` | `DESCENDS` if every part is proven `DESCENDS`, else `None` | every part has both ends | a part with an end `None` |
| `FusedAtom` | `_proof` of `expanded` | the typed `expanded` | inherits its parts' |
| `CoupledOperator` | equivalence: `_proof` of every present block, read at the grid's summands; a codomain summand with no kernel requires annihilation. All proven `DESCENDS` → `DESCENDS`; a block proven `LEAKS` → `LEAKS`; otherwise `None`, also where a block was decided by the exact test. **A grid holding a block with an end `None` gets `None`** | the grid's summands (typed) | one leaking block |
| `SystemRestrictionOperator` | `DESCENDS` (one identity block) | `domain.summands` | none `[R]` |
| `CoupledSubstitutionOperator` | `DESCENDS` if every diagonal block's inverse and every coupling block is proven `DESCENDS`; else `None` | `inner.blocks` | a leaking coupling |
| `InverseOperator` over a **word** | `DESCENDS` if the inverse of every factor is proven `DESCENDS`; else `None`. Composition only: needs neither injectivity nor dimensions (SQ99.1) | `inner` is an `OperatorProduct`; its factors | `Y @ (L+C)` with `Y` identity plus a leaking rank-one, and `(L+C) @ X` with `X` leaking on a direction the sweep never returns: both `None`, the exact test reading `LEAKS` and `DESCENDS` (`[sim elegance p24, p28]` 0.48, 0.67, 0.079 on the first) |
| `InverseOperator` over an **atom** | only where `inner.is_injective`: `k_W > k_V` → `LEAKS`, 0 solves; `k_W = k_V` → `_proof` of the forward, `LEAKS` included (SQ98.3), so `None` where the forward has no law and only the exact test decided it (SQ101.1); `k_W < k_V` → `None`. Otherwise the atom's own law, or `None`. `k_V`, `k_W` are the kernel dimensions of the forward's domain and codomain | `inner.is_injective`, never `inner.is_invertible`. SQ98.3's proof goes in the docstring: if `A^-1 N_W` lies in `N_V`, injectivity and equal dimensions make it equal `N_V`, so `A N_V = N_W` | a planted forward with `is_invertible` True and `is_injective` False gets `None`; a forward whose law says `LEAKS` gives `LEAKS`; the same matrix without a law gives `None` |
| `MatrixInverseOperator` | `k_W > k_V` → `LEAKS`; equal kernel dimensions: `_proof` of the forward, `LEAKS` included, `None` where the forward has no law (SQ101.1); `k_W < k_V` → `None` | proven by its own construction: it materialises the forward and refuses a zero LU pivot (`matrix_inverse_operator.py:170-193`) | a forward whose law says `LEAKS`: `LEAKS`; a forward the exact test decided: `None`. Rounding-singular forwards agree in verdict (`[sim elegance p25]` 400 of 400) |
| an injective atom itself (`DiagonalOperator`, plain `MultiplicationOperator`) | `k_V > k_W` → `LEAKS`, 0 applications; otherwise its ordinary law or `None` | `is_injective` | a diagonal placed between spaces with `k_V > k_W` |
| `StreamingOperator` | no kernel ordinate of a face carries a nonzero streaming **coefficient** (bulk form definite) | the coefficient `problem.streaming(a)` (1-D: the walk's own cosines); mint one member of the loss representation answering "the trace ordinates I read on face f" | one tangential coefficient at 1e-13 of the maximum |
| `SweepOperator` | the same law on the same object. No inverse property is assumed (SQ87). **Where the sweep's `loss_representation` and the streaming operator's are not one object the law returns `None`** (a value test, not an `assert`, which `-O` removes) | the identity of the two representations | as above; a trace kernel enlarged by one slot; a sweep given a second representation object |
| `ScatteringOperator`, `N2NOperator`, `FissionOperator`, composite-bound `MultiplicationOperator`, `RadialCharacteristicEmission` | `DESCENDS` if the bulk summand's form has no kernel | one function beside `lift_bulk_action`, called by all five ("reads the bulk alone") | a kernel inside the bulk form `[R]` (a dense stand-in only; no production lift was run) |
| `SNBoundaryOperator` and the masked halves | `DESCENDS` if no kernel ordinate of a face is one it reads (outflow) | `method_space.kept(face, "outflow")`, `_face_domains` | the enlarged trace kernel |
| everything else (a `_DualOperator` whose inner states no `dual_descends_by_law`, `TensorProductOperator`, `CrossGramInverse`, `FrameReconstruction`, `HarmonicReconstructionOperator`, `LegendreMomentTransfer`, `GreenOperator`, dense atoms, other identifications' adjoints) | `None` | | |

The streaming law reads the coefficient and not the half-range because on the 2-D box the tangential slot IS read and is annihilated only since `|mu_a|/Delta_a` is exactly 0.0.

`GreenOperator` takes no law (SQ98.1): on a singular carrier step 3 makes it `UNDECIDED`. The five subclasses of `InverseWrapMixin` (by AST) are covered above: `InverseOperator`, `MatrixInverseOperator`, `SweepOperator`, `CoupledSubstitutionOperator`, `GreenOperator`. `[sim elegance p29]` with the word and atom rules in place of the old flag-read rule: 0 descent applications, 0 refusals, `k` and flux bit-identical on 6 of 6 adjoint solves (P0 and P1 on the cylinder and the 4x6 box, the 2-D fixed source); no `InverseOperator` over a kernel is reached.

**`FullFieldWavefront` under the streaming law** (SQ97, owed): `[sim mine]` `mom18.py`, the representation forced on the 2-D vacuum and reflective boxes (k = 224), a control applying both representations (difference 1.8e-15): law `DESCENDS` and exact `DESCENDS` with worst leak 0 on `L`, `L + C`, `M` and `M^-1` under Jacobi and Gauss-Seidel, 12 of 12. Not run: a d = 3 problem, where it is the default.

**The moment-domain bindings** (SQ97, owed): `[sim mine]` 18 bindings (S, N2N, F on six problems). By law: 18 of 18 (the bulk law; their bulk form has no kernel). By the exact test: `UNDECIDED` 18 of 18 (their direct sum mints no member). Fed typed composites by hand: 17 read, leak exactly 0.0 on 17, of which 9 are vacuous (gain 0); 1 unread (fission under linear discontinuous: the gather refuses a moment axis). On the three live materials (P1, (n,2n), fission) law and hand reading agree on 3 of 3. **The population's two moment bindings** (`sn_box_p1` scattering and (n,2n)) have a singular moment bulk (k = 16): no law, probe refused, `UNDECIDED` (`[sim]` `p19_rerun.log`).

### 3.2 The probe

`_probe(op, space, coordinates)`, one function, tagged `SCOPE-BOUNDARY[guard] CarrierSpec (W3)` (SQ79). `UNDECIDED` has two producers: this function and the promise rule of step 3.

- The space is **asked** whether it mints a member (a value, not an exception), and no new predicate is minted (SQ99.4, amending SQ98.5): on a `DirectSumSpace` the fact is the existing `has_zero` (the builder installed the mint); a `TensorSpace` always mints. These are the two subclasses of `FunctionSpace`. `[M]` `mintsplit.py`: the double partner of a tensor space mints too, 154 of 154 (107 label arm, where it mints another class than `V`; 47 whole, the same class). `[M qa v12_mint.py]` over 354 population spaces: `has_zero` True 25, all mint; False 49, all refuse; tensor spaces 280, all mint.
- The input form is chosen **once**, on the gain vector: the typed member first where the space mints one, coordinates if the operator refuses it (SQ84, SQ92).
- After the gain probe succeeds, every exception of a later application propagates. The algebra's own refusals (`Unbound`, `MissingAdjoint`, `NotInvertible`, `NotIdentifiable`, `IncompatibleOperatorComposition`, `MatrixTooLarge`) propagate always, at the gain probe too.
- On a label arm the raising leg's codomain is `partner(partner(V))`, equal to `V` and not the same object (SQ98.4); THAT space is asked whether it mints, so a verdict there may move between a decision and `UNDECIDED`. G4v(i) counts it.
- `UNDECIDED` is a gain probe that raised `TypeError`, `ValueError`, `AttributeError` or `RuntimeError` in every available form.

**Applications.** An atom without a law: at most `k + 2` (gain, at most one refused form, `k` columns). A composite decided on the whole also reads the gains of its leaf parts, one application each `[R]`.

**Columns and bound** (SQ90, SQ96). `kernel_basis()` returns orthonormal columns; the test rescales each to unit max norm. For a column `r` in domain summand `j` and each codomain summand `i`:

```text
|P_{W_i} (A r)_i|_inf  <=  64 eps * max(kappa(V_j), kappa(W_i)) * g_i(A)
g_i(atom) = |(A x)_i|_inf / |x|_inf        on the seeded Gaussian x (seed 705)
g_i(sum c_m w_m) = sum |c_m| g_i(w_m)
g_i(A_1 ... A_q) = g_i(A_1) * prod_{m>1} max_l g_l(A_m)
```

`kappa(X)` is the product over the **dense** factors of `X` of the ratio of largest to smallest live singular value, 1 where there is none. Mint it on `_DenseForm` (`metric.py:561`), where `_exact_inverse` computes the singular values once. `[sim elegance p18]` against the old bound: false refusals 445 → 1 of 851, false admissions 142 → 150 of 900, 0 of 94 population verdicts move; the largest `kappa` in the tree is 8.16. The docstring states the floor: 100 of the 150 are leaks of 1e-9 at `kappa >= 1e6`, 50 are a unit leak beside 1e14 inside one summand. The one false refusal is the map accurate to 1e-9, which the promise rule takes out of the exact test. **The floor of a forward is not the floor of its inverse** (SQ101.1): `M = [[1,0,1],[0,s,0],[0,0,1]]` at `s = 1e14` leaks 1.0 below its floor and reads `DESCENDS`, and its inverse leaks 1.0 at gain 0.55. So the inverse of a tested forward goes to its own exact test, which reads `LEAKS` (`[sim qa fin/mut.py]`); G4y holds the row.

**What `UNDECIDED` admits.** For an undecided leaker `.H` returns the adjoint of `P_W A P_V`. The tag says so, and says that an error raised on the gain vector in every form reads `UNDECIDED` and is admitted, and that `CarrierSpec` (W3) closes it (SQ98.6).

## 4. The door, the inverse, the involution

- `NotDescending(..., MissingAdjoint)`, built only in `_descent_refusal`, which only `adjoint_refusal` calls (the existing G3e row, `test_one_adjoint.py::test_g3e_the_descent_arm_has_one_site`, pins both names): the message says no operator satisfies the identity on all of `W`, names "kernel condition", and names the spellable object it does not return: the adjoint of the part that descends, `(A @ P_V).H`, whose value depends on the chart (`[sim elegance p8]` it moves by 0.674 under a non-orthogonal chart change).
- One function answers the refusal of the quotient inverse or `None`; `AdjointOperator.is_invertible` and `.inverse()` both read it (SQ74, SQ83). It refuses with `NotInvertible` and the quotient message unless `inner` and `inner.inverse()` both read `DESCENDS`; then `inverse()` is `inner.inverse().adjoint(d)`. Tag `SCOPE-BOUNDARY[guard] quotient-inverse (W3)`. An adjoint of a `LEAKS` inner cannot be constructed, so `inverse()` never sees one. `inner.inverse()` mints a new object each call and is judged again; with the laws this costs no application.
- `AdjointOperator._adjoint` returns `inner` only where `inner` reads `DESCENDS` or metric-free; else `AdjointOperator(self, d)`, value `P_W A P_V`.
- The docstrings of `posed` and `adjoint_refusal` stop saying "total" (they apply the operator); `is_invertible` is listed as a flag that applies (SQ90).
- `.dual()` has no door.

## 5. Not here: #831

The multiplier bound on a composite reports `is_invertible = True` while it is zero on live trace slots. No law of this unit reads that flag (SQ99.1), so the fix is unit A5c (SQ100.1). **The counts in this file are read WITHOUT A5c.** If A5c lands first, the A0 population is 3091 and not 3098, the inverse wrappers of G4c are 68 and not 75, and `InverseOperator` is 11 and not 18 (`[M mutant831]`); the adjoint and undecided counts are re-read in either case. `InverseOperator(C)` gets `None` here because `C.is_injective` is False on a composite binding.

## 6. Gates

Every gate runs plain and under `-O`. A first red that names a mutant marks a guard: it is green when written and that mutant is its red.

| id | file | assertion | positive / negative pair | first red |
|---|---|---|---|---|
| G4n, kernels | `tests/gates/numerics/test_one_adjoint.py`; `numerics/w1/test_closed_on_two_arms.py` | `kernel_basis_on` on both arms; `kernel_basis()` equals it on every label; in `ABSTRACT_MEMBERS` `kernel_basis_on` enters and `kernel_basis` leaves (it is now one body on the base), so the count stays 27; at an unmet space `d.kernel_basis(V)` has 0 columns | positive: a singular space has k > 0; negative: a definite space has 0 columns | member absent |
| G4inj, injectivity | `test_one_adjoint.py`; `tests/gates/transport/test_multiplication_operator.py` | `is_injective` True on a diagonal and a plain multiplier with no zero entry; False on the composite binding, on a diagonal with a zero, on the base | the True and False rows are the pair; negative: a planted atom with `is_invertible` True that kills a vector reads False | member absent |
| G4x, unmet middle | `test_one_adjoint.py` | under `L{a}`, `Cp @ B` through a space without `a` gets a verdict and no exception (label arm) | positive: it reads `DESCENDS`; negative: the same word under WHOLE with a leaking `Cp` reads `LEAKS` | `descent_verdict` absent |
| G4f, exceptions | `test_one_adjoint.py` | from a later application `ZeroDivisionError`, `Unbound` and a misspelled attribute propagate; `Unbound` on the gain probe propagates; a two-form refuser (an atom that takes only a carrier type of its own, so neither the typed member nor coordinates) reads `UNDECIDED`, and the row asserts that verdict first | positive: a descending atom through the same path reads `DESCENDS`; negative: the refuser | `descent_verdict` absent |
| G4q, two producers | `test_one_adjoint.py` | AST: `UNDECIDED` is produced in `_probe` and in the promise rule of the fold, nowhere else; where the space mints a member the typed form is tried first | positive: the two are found; negative: a planted third producer is counted | `_probe` absent |
| G4e, T1 | `test_one_adjoint.py` | an adjoint relative to `d` reads `DESCENDS` with 0 applications, whole and label arms, over 8 adjoints of leaking maps (`[sim elegance p10]` 8 of 8) | positive: the 8; negative: the dual of a map whose TRANSPOSE leaks (a full matrix) reads `LEAKS`; the dual of the 0.70 witness descends and is no control (`[M re-base]` `rep/red.py`) | `descent_verdict` absent |
| G4t, legs | fixtures: `test_one_adjoint.py`; population: `tests/gates/tools/test_one_adjoint_census.py` | for every leg and every `d` of the fixtures, and every leg of the population: the law says `DESCENDS` with 0 applications and the exact test says the same; the row states how many it read (`[M re-base]` 28 of the 850 legs have a singular domain) | positive: the legs; negative: with `RieszPair.lower` patched to add a kernel component (the class is final, so no subclass is planted) the exact test reads `LEAKS` | `descent_verdict` absent |
| G4dl, the dual of a leg | `test_one_adjoint.py` | for legs built on singular fixtures, whole and label arms, and every `d` that meets their duals: the law of `leg.dual()` says `DESCENDS` with 0 applications and the exact test agrees (`[M re-base]` `legdual.py`: on the duals of the 850 census legs the exact test reads 56 of 56 with a kernel, whole 28 and label 28, all `DESCENDS`; 0 duals of the census hold a leg, so the gate builds its own) | positive: those; negative: a dense map that descends and whose dual leaks (kernel column zero, kernel row not): its dual gets `None` from the law and `LEAKS` from the exact test; `leg.dual().dual_descends_by_law(d)` equals `leg.descends_by_law(d)`, and on the dual of that dense map it is the map's own `None` | `dual_descends_by_law` absent |
| G5n, law equals exact, numerics | `test_one_adjoint.py` | each law of the numerics classes on planted operators: where law and exact test both decide they agree, and the oracle decided; inverses of planted forwards that HAVE a law (a test class whose `descends_by_law` states the truth of its matrix), leaking and descending, in both directions, with condition number at most 1e3; the same matrices without a law give the inverse law `None`; the row counts both | per law the falsifier of section 3.1 | `descends_by_law` absent |
| G5s, law equals exact, transport and SN | new `tests/gates/sn/operators/test_descent_laws_sn.py` | every node of loss, production, M, N and inverses, both labellings, 3 cylinders and 3 two-dimensional problems with the materials of `_balanced_2g_mixtures`: they agree and the oracle decided (inverses fed source-role columns, moment bindings typed composites); `[sim elegance p17]` 0 disagreements. The two words `Y @ (L+C)` and `(L+C) @ X`: law `None`, exact `LEAKS` and `DESCENDS` | per law the falsifier: exact `LEAKS`, law not `DESCENDS` (`[sim p17]` 12 of 12; `[sim p22]` 19 of 19 on the enlarged kernel) | the transport and SN laws absent |
| G4b, inverse solves | `test_one_adjoint.py`; twin `test_inverse_adjoint_coherence.py::test_gate4_…[cyl_degenerate]` (not edited) | on `cyl_degenerate`, `.H` of the sweep performs 0 solves at construction; apply performs 0 `solve`, 1 `solve_transpose` | positive: the construction with 0 solves; negative: with the sweep's law replaced by `None` the same construction counts 9 (`[sim qa p11]`) | M5-3 (green on the base: a guard) |
| G4c, the inverse of an atom | `test_one_adjoint.py` | `MatrixInverseOperator` over planted dense forwards and `InverseOperator` over diagonals placed between spaces with different kernels: `k_W > k_V` reads `LEAKS`, 0 solves; equal dimensions over a forward WITH a law that says `LEAKS` reads `LEAKS`, 0 solves, and equals the exact test; equal dimensions over a forward without a law gets `None` from the law and is decided by its own exact test, matching numpy; `k_W < k_V` takes the exact test and matches numpy (`[sim]` `p_unequal.py` 100 and 148 maps, re-read on these fixtures) | positive: a descending forward with a law reads `DESCENDS`, 0 solves (`[sim qa fin/mut.py]`); negative: a planted forward with `k_W > k_V`, `is_invertible` True and `is_injective` False gets `None` from this law. The docstring says production holds no unequal pair (`[M]` 75 wrappers, 0 with a kernel; `cyl_degenerate` 8 = 8) | `descends_by_law` absent |
| G4k, composites | `test_one_adjoint.py` | `A_leak @ C` reads `DESCENDS` on the whole; `A_leak − B` (B a distinct object with the same matrix) reads `DESCENDS`; three composites with a part of undeclared end, `MK + U`, `MKI @ U @ MKI` and a space-less `DiagonalOperator @ B` on a dense singular metric, read `LEAKS` (`[sim elegance p1]` 0.70, 0.99, 1.67) | positive: each of the three has a descending twin read `DESCENDS`; negative: `A_leak − C` with a different leak reads `LEAKS` | `descent_verdict` absent |
| G4g2, the promise rule | `test_one_adjoint.py` | on a singular carrier `G`, `2 G`, `D @ G`, `D + G`, `G.dual()` and a grid with `G` as a block, over a `GreenOperator` `G`, read `UNDECIDED`, and `_probe` is not called on any | positive: `A^-1` of the same system, solved exactly, reads `DESCENDS`; negative: a planted leaker with no tolerance reads `LEAKS`; the grid row fails if `CoupledOperator` does not state its `operands` | `descent_verdict` absent |
| G4hold, no holder is forgotten | `test_one_adjoint.py` | AST over `orpheus/`: every `LinearOperator` subclass with an operator-typed constructor parameter, class-level field or `self` annotation, own or inherited, states `operands` in its own body or an ancestor's below `LinearOperator`, or declares a type to which no class that states `operands` can be assigned; the last list is pinned by name (13), the first counted (17 of 30). No function `_parts` is left in `operator.py`. `promises_to_tolerance` is defined in 2 places: the base and `GreenOperator`. **What the annotations cannot see is read at run time:** over the population 37 classes hold an operator in an attribute or a container; the 8 the AST reader misses (`AxisRetractionOperator`, `DSACorrection`, `IsotropicFission`, `RadialCharacteristicEmission`, `RankOneReemission`, `ScaledOrdinatePermutation`, `TensorProductOperator`, `ZeroMap`) are pinned by name (`[M re-base]` `holders2.py`) | positive: `CoupledOperator` is found and states `operands`; negative: a planted class `Holder(LinearOperator)` with `inner: LinearOperator` and no `operands` is reported | `operands` absent; with the member on the base alone, the 17 are reported |
| G4place, the placement over `operands` | `test_canonical_maps.py`; `test_one_adjoint_census.py` for the population | over the A0 population: `_unplaced_leaves` finds unplaced leaves on 40 objects (31 identities, 1 zero, 8 sums of them) and on no object that states an end; `_placed(op, op.domain, op.codomain) is op` on each of the 7 diffusion objects of section 3.0 | positive: `(2 I) @ A` still takes its ends from `A`, and `0 A` is still placed by its neighbour; negative: a planted holder that states its ends over an unplaced identity is kept as it is, and the same identity in a sum is placed | with `_parts` retired and the folds unchanged: `TypeError` on the 7 |
| G4law, a family owes its law | `test_canonical_maps.py` | `_placed` on a planted class that states `operands`, states no end and has no law raises `TypeError`, alone and as a factor of a word; the class walk by AST over `orpheus/`: every class that states `operands` and reads one of them in `domain` or `codomain` is named, itself or by an ancestor, in a branch of `_placed`, except `FlattenedOperator`, pinned by name | positive: the same planted class with its ends stated is returned as it is, and a `SweepOperator` over an operator with no declared ends composes; negative: a planted class with a derived end and no branch is reported by the walk | with the raise removed the planted class passes; before the branch reads `InverseWrapMixin` the walk reports it |
| G4mirror, two mirrors | `tests/gates/diffusion/test_diffusion_boundary_carry.py` | a `DiffusionBoundaryOperator` with a mirror law on both walls is not `passes_ends` and not `contributes_no_ends`, and a word that begins or ends with it has its stated ends (`[M]` `mirrors.py`: with the clause False, without it True) | positive: the scaled identity that is its face law is `passes_ends`; negative: the operator with a mirror on one wall reads the same | the clause of `_unplaced_leaves` kept for the sum alone |
| G4l, duals | `test_one_adjoint.py` | a leaker's `.dual()` builds and `.dual().dual() is A` | positive: the dual of a leaker builds; negative: `descent_verdict` of the leaker reads `LEAKS`, so the row is not vacuous | M5-10 (a guard) |
| G4m, uniform scale | `test_one_adjoint.py` | the leak verdict and its descending control are equal at `s = 1, 1e-6, 1e-12, 1e-200, 1e12` (uniform scale only). Fixture: G14 of `scratch/ontology/w2/proto_adjoint/report.md`, written as two planted maps | positive: the descending control; negative: `s * A_leak` | `descent_verdict` absent |
| G4y, the floor and `kappa` | `test_one_adjoint.py` | `_DenseForm`'s `kappa` equals the ratio of its planted singular values; a leak just above the bound is `LEAKS`; the unresolvable families are asserted `DESCENDS` and named as the floor; a descending map at form condition 1e6 on the domain only, and one on the codomain only, read `DESCENDS`; a unit leak in one codomain summand beside 1e14 in another reads `LEAKS`. **The inverse of a tested forward:** `M = [[1,0,1],[0,s,0],[0,0,1]]` on weights (1,1,0), `s = 1e14`: `M` reads `DESCENDS`, the law of `MatrixInverseOperator(M)` answers `None`, and the inverse reads `LEAKS` by its own exact test | positive: the leak above, and at `s = 1` both `M` and its inverse read `LEAKS`; negative: the leak below | `kappa` absent |
| G4v, two probe forms | (i) `test_one_adjoint_census.py`; (ii) `test_one_adjoint.py` | (i) over the objects both forms read, 0 verdicts differ and all outputs are bitwise equal, counts pinned (`[sim]` 35 of 35 of 94 objects; 299 of 299 outputs; 490 of 490 admissions of the numerics gates); on a label arm the raising leg's codomain is asked whether it mints and the verdicts that move are counted; (ii) a planted leaker that takes typed and coordinates reads `LEAKS` in both | (i) a planted two-body operator is reported as a disagreement; (ii) the descending twin | `_probe` absent |
| G4memo, memo by identity | `test_one_adjoint.py` | two operators built apart that compare equal each get their own verdict (the pair of `[M elegance p27]`: `LEAKS` and `UNDECIDED`); an entry is gone after its operator dies; a second judgement of one object applies nothing | positive: the same object judged twice; negative: the equal twin is judged anew | `descent_verdict` absent |
| G4eq, equal operators have equal ends | `test_one_adjoint_census.py` | over the population, operators that compare equal have equal ends, k of N per class (`[M elegance p23]` 0 of 8075 pairs unequal; 10 of 65 classes have a pair, re-base) | positive: the count of pairs read is nonzero; negative: a planted pair with equal keys and unequal ends is reported | the census function absent |
| G4d, the undecided set | `test_one_adjoint_census.py` | `undecided_atoms(A0 population)` is pinned by class. `[sim]` 32: `HarmonicReconstructionOperator` 2, `LegendreMomentTransfer` 7, `ScatteringOperator` 1, `N2NOperator` 1, `_DualOperator` 21 | positive: the law-decided count beside it, nonzero; negative: a planted refuser added to the population moves the count by 1 | `undecided_atoms` absent |
| G4a, the port | `test_shortcut_prediction.py` | 92 of 92 nodes green; `test_e2`'s bound re-posed from `k + 1` to **`k + 2`** (memo required: `[sim qa p12]` 3 with, 5 without); 29 functions, 5 marker sites off, 27 nodes turn | positive: the 65 value nodes stay green; negative: the 27 are red with the markers off today | `[M]` 27 of 92 |
| G4s, the witness | `test_one_adjoint.py` | on the planted leaker the identity's residual equals the leak, 0.70 at `y = e_1`; `A.H` is refused, message contains "kernel condition" | positive: `(A @ P_V).H` builds and equals today's value; negative: `A.H` refused | `[M]` `A.H` builds today |
| G4p, the quotient inverse | `test_one_adjoint.py` | two-form refusers (atom and control, asserted `UNDECIDED` first): `A.H.inverse()` raises `NotInvertible` and `A.H.is_invertible` is False. An invertible composite that descends while holding a leaking atom takes the swap, equal to the numpy quotient inverse on the live block (`[sim qa p13]` 5.6e-17). Unequal kernel dimensions, both directions: inverse leaks → `.H` builds, `.inverse()` refuses; forward leaks → `.H` refused | positive: an atom that reads `DESCENDS`, and whose inverse does, returns `A.inverse().adjoint(d)`; negative: the refusers | on the base `A.H.is_invertible` is True on the refuser (`[M]` `qa/fin/red.py`) (`[M]` on the `e4` atom, whose swap is off by 6.010e-2) |
| G4r, the involution | `test_one_adjoint.py`; counts in `test_one_adjoint_census.py` | `A.H.H is A` where `A` reads `DESCENDS` or is metric-free; elsewhere an `AdjointOperator` whose value is `P_W A P_V`. Over the undecided set and the objects of one `solve_sn_adjoint` on a singular trace (the A0 population holds 0 composites): how many `.H.H` are no longer `A`, and how many values move. An object with a nonzero image is read; each of the 11 zero objects is classed "zero by its data" from the cross-section field (`Sig2` identically zero) and its class is read on the companion problem (SQ91) | positive: a descending atom, `A.H.H is A`; negative: the two-form refuser, asserted `UNDECIDED` first, is not returned (`[M]` `item5.log` pre-reading: 26 read, 15 nonzero, 0 moved, 6 unread) | `[M]` `A.H.H is A` on the refuser today (`qa/fin/red.py`) |
| G4u, the feeder | `tools/ontology/w2_adjoint_feeder.py` (from `a5_reverify/n2_merged.py`); `tests/gates/tools/test_w2_adjoint_feeder.py` | reads all 32 objects of G4d plus the 20 moment kernels (`[M]` 675 of 722 built adjoints read and satisfy the identity); reads a companion of `sn_box_p1` with nonzero `Sig2` at orders 0 and 1; an unread object, or a class with no nonzero instance, is named and fails | positive: the objects read; negative: a planted object whose image is 0 on the first seeds is not counted as read | the instrument is absent |
| G4w, no applications | `test_descent_laws_sn.py` | `_probe` applications during one `solve_sn_adjoint` on a singular trace are **0**: cylinder 3 and 12 cells (k = 8), 2-D 4x6 (k = 320) and 16x16 (k = 1024), P0 and P1 with (n,2n); `solve_sn_adjoint_fixed_source` 2-D at two sizes (it raises `NotImplementedError` on the cylinder) | positive: the 0; negative: each law removed in turn reads nonzero (`[sim elegance p19]` bulk 54 and 1284, fused 9 and 321, sweep 18 and 642, streaming 9 and 321, trace 9 and 321, restriction 9 cylinder, substitution 642 in 2-D and a refusal on the cylinder) | `_probe` absent on the base; after the door its teeth are the positive control, a law removed |
| G4g, DW-A10 | `tools/ontology/w2_donewhen.py` (`scan_a10`, `render_a10`, `control_a10`, the target at `build_rows`), reading `w2_adjoint_feeder.py` | row `DW-A10 \| the #705 control: A.H of a leaking operator is refused (refused NotDescending); involution: N stored inners no longer returned, M values moved \| MET`, `N` and `M` from the feeder over G4r's set; the target is pinned once G4r is read; `M > 0` stops the merge (SQ98.2) | control: the matrix-read leak, 0.00 clean and 0.70 leaking, and a planted object whose value moves makes `M = 1` | `[M]` the row reads "builds", `OWNED` |
| G4h, DW-A9 | `w2_donewhen.py` (`scan_a9`, `render_a9`, `control_a9`, the target at `build_rows`) and `operator_ends.shortcut_table` | the table gains the state "refused `NotDescending`", distinct from "not testable"; row `DW-A9 \| shortcut table, codomain-side live block, singular space: refused NotDescending S1, S4, S21, S22, S23; inexact none; S9, S10 (the stored pullback pair) recorded and excluded \| MET` | control: a planted refused row is read as refused; negative: a planted leaking row is read as inexact | `[M]` "inexact S1, S4, S21, S22, S23", `OWNED` |
| DW-A11 | `w2_donewhen.py` (`render_a11`, the target at `build_rows`) | row `DW-A11 \| the ported shortcut gate, test_shortcut_prediction.py: 29 test functions, 0 xfail marker sites 'A5: descent' on 0 of them \| MET`; the suffix "(strict xfail until A5)" goes; the A5 marker of `test_g3e_the_descent_arm_has_one_site` comes off too | positive: `control_a11` reads a planted marker; negative: the tree reads 0 | `[M]` 5 sites |

### 6.1 Existing gates re-posed in the door commit (SQ72, SQ80; qa C7, C8)

- G3w, the five family-parametrised functions on both singular families (10 nodes). The descending members `lower`, `raise`, `raise@lower`, `2*lower`, `lower+lower` keep their value rows; the 12 leaking members move to a refusal row with its planted positive. **New descending dense members `X0, Z0, Y0, X20`** (the matrices of `X, Z, Y, X2` with the kernel columns of the domain's form zeroed), each against `hand_adjoint` (`[M qa]` leak 0.0 on 4 of 4, oracle nonzero 4 of 4). The pinned counts `(17, 12, 129, 104)` are split by metric. Red for the new members: the oracle against an adjoint with one leg removed (`with_one_leg_dropped`) differs on each of the four `[R]`, to be read when the members are written.
- `test_the_dual_of_a_built_adjoint_admits_the_members_of_its_own_domain` (new in A5a, 3 of its 4 arms: its random `A` leaks), `test_g3r_the_three_doors_agree…` (rows `dense T -> T / label arm`, `dense T -> partner / label arm`), `test_g3t_the_inverse_of_a_label_arm_adjoint…`, `test_g3t_the_label_arm_value…`, `test_g3t_an_identification_adjoint_composes…`, `test_g3u_a_word_through_a_space_without_the_label…`: zero the kernel columns, keep one leaking twin of each as a refusal row.
- `test_dual_metric.py`, the `singular_to_dense` fixture: kernel columns zeroed; the file stays 84 of 84.
- `[sim re-base]` the door over the replica of the laws (`rep/simlaws.py`), on `tests/gates/numerics` and 9 more files (the two leg files of `cross_method/w1`, five of `sn/`, `test_adjointability_is_honest.py`, the census file): 43 failed, 6663 passed. The 43 are 24 port nodes, 10 G3w nodes, 5 of the bullet above, the 3 of A5a's gate and the `singular_to_dense` one: 0 outside this list.
- **The census of leg constructions** (stage 1). `_leg_constructions` (`test_one_adjoint.py`) and `_constructions` (`tests/gates/cross_method/w1/test_riesz_legs_under_the_refusal.py`) are two readers of one fact: one function in `tests/_harness/one_leg.py`, imported by both. It resolves a name assigned or imported from `RieszLeg`, so it also counts `space_route(V)` of `test_g3f_a_leg_carries…`; `RATCHET` goes 47 → 48 once, a correction of the reader and not a new construction (`[M re-base]` `ratchet.py`: 47 by spelling, 1 by a local name, 28 in stamp form). Control: a planted alias is counted.
- **G3e's reader of the door** (stage 1). `_g3e_census` (`test_one_adjoint.py`) asserts that `adjoint_refusal` reads no part of a composite by the absence of the NAME `_parts`. With `_parts` retired that arm could not fail: it reads the attribute `operands` instead (`ast.Attribute`), and its control is a planted fold that reads `op.operands`.
- `test_operator_ends.py`: `LEAKING_ROWS` and `NOT_TESTABLE` split by the new state; the strict xfails of G0f (5 rows) come off; `test_a_wide_tolerance_turns_the_leaking_rows_into_passes` would pass vacuously, so re-aim it at a planted row whose reading lies between `TOL` and 1e3; **`S21` and `S22` would also be refused on the space "singular, A keeps the kernel"**, because the second member `_MB` of their pencil leaks there (`[sim re-base]` 7 refused rows, not 5): in `pencil_like`, under `keep`, `_MB` takes its kernel column zeroed, and the refused rows are the 5 (`keepb.py`; S21, S22, S23 then read 0.0); the codomain-side rows of S1, S21, S22, S23 read the refusal.
- `test_w2_donewhen.py`: the pinned table, the non-owned list of `test_each_row_has_a_control…` (DW-A9 to A11 leave `OWNED`), and the pinned-table mutation row.
- The six re-pins at the values the built tree prints (`[sim re-base]` 5 of the 6 redden in process; the sixth, the printed literal, runs a subprocess the simulation does not reach): `test_operator_ends.py::test_the_rows_that_cannot_be_built_are_the_pinned_ones`, `::test_the_leaking_set_is_exactly_the_pinned_one`, `::test_the_two_sided_live_block_cannot_see_a_leak_but_the_whole_chart_and_the_codomain_side_do`, `::test_the_codomain_side_of_a_leak_is_the_leak`; `test_w2_donewhen.py::test_the_printed_table_is_the_pinned_literal`, `::test_a_script_that_prints_missed_for_a_met_row_is_not_the_pinned_table`.

## 7. Stages, the suite green after each

| stage | code it adds | gates that land with it |
|---|---|---|
| 1, facts | `kernel_basis_on`, `Identification.kernel_basis`, `is_injective`, `operands` (with `_parts` and `_holds_unplaced` retired and the rule of 3.0, one commit) and `promises_to_tolerance`, `kappa` on `_DenseForm`; the one census of leg constructions in `tests/_harness/one_leg.py` | G4n, G4inj, G4hold, G4place, G4law, G4mirror; the re-posed G3e reader and the re-posed G3p ratchet (6.1) |
| 2, verdict and numerics laws | `DescentVerdict` **with the regenerated concept page and the class-walk pin** (SQ99.3), the fold with `_proof`, the memo, the probe, the laws of the `numerics` classes, `dual_descends_by_law` with them; nothing is refused yet | G4x, G4f, G4q, G4e, G4t (fixtures), G4dl, G5n, G4c, G4k, G4g2, G4l, G4m, G4y, G4v(ii), G4memo |
| 3, transport and SN laws | the bulk rule, the streaming, sweep and boundary laws, the read-set member | G5s |
| 4, instruments | `w2_adjoint_feeder.py`, `undecided_atoms`, the equal-ends count; all read the pre-door tree; the feeder's gate file enters `tools/ci/gate_lists/generators.txt`, with the two counts of `test_gate_lists.py` | G4u, G4d, G4v(i), G4eq, G4t (population) |
| 5, the door (one commit) | the fourth arm, `_descent_refusal`; `NotDescending` **with its concept page and pin**; the conditioned involution; the quotient-inverse refusal | G4a, G4s, G4p, G4r, G4w, G4b, G4g, G4h, DW-A11; every re-pose of 6.1; `--record`; the `_ends-census` section of `operator_algebra.rst` for what the record moves |
| 6, prose | `spaces.rst` `spaces-adjoint-kernel-condition`, `operator_adjoint.rst`, the strict build, `dead_references` | none new |

Stage 1 needs nothing later. Stage 2 uses only stage 1 and planted fixtures. Stage 3 uses the fold of stage 2. Stage 4 uses the fold and the laws of stages 2 and 3. Stage 5 uses the feeder of stage 4. No gate needs code of a later stage. Every stage that edits a class of `docs/architecture/concept_seed.toml` re-runs `python -m tools.concept_table seed` in the same commit (gate: `test_concept_table.py::test_seed_fingerprints_reproduce_on_the_tree`); `LinearOperator`, `FunctionSpace`, `CoupledOperator`, `SweepOperator` and ten more of the classes edited here are in it. Nothing in stage 5 can land alone: each reddens without the arm.

**Before stage 5 (SQ98.1).** A spy counts `.H` and `.H.inverse()` on a `GreenOperator` over a singular carrier in every production adjoint entry; a nonzero count comes back for a ruling and stops the stage. First readings: 0 (`[sim elegance p13]`); `[M qa]` `.H` of a `GreenOperator` 0 in 27 of 27 production solves of the base tree.

**Stop rule (SQ58, SQ76).** A moved production value in G4r, or an object the feeder cannot read, is reported and stops the merge.

## 8. Mutations

| # | mutation | red gate | status |
|---|---|---|---|
| M5-1 | verdict always `DESCENDS` | G4a (27), G4s, G4h | `[M]` the base tree is this state for G4a |
| M5-2 | injectivity read from `is_invertible` | G4c (the planted forward with `k_W > k_V`) | `[R]` |
| M5-3 | the sweep's law removed | G4b (9 solves), G4w | `[sim qa p11, elegance p19]` |
| M5-4 | `64 eps` → `1e6 eps` | port `test_d2[1e-10]` | `[sim]` |
| M5-5 | the except clause widened to `Exception` | G4f | `[sim]` |
| M5-6 | `UNDECIDED` refused | G4d (reads 25), G3a's type gate (11 newly refused) | `[sim qa]` |
| M5-7 | T1 removed | G4d (32 → 41) | `[sim re-base]` |
| M5-8 | one `LEAKS` part decides a composite | G4k (not `test_c36`: its word's outer spaces are regular, so step 1 decides before the mutated step) | `[sim]` |
| M5-9 | the whole arm's `kernel_basis` empty | G4a (27), G4h | `[sim]` |
| M5-10 | a door on `_DualOperator` | G4l | `[R]` |
| M5-11 | gain dropped from the bound | G4m | `[sim]` |
| M5-12 | swap taken on `UNDECIDED` | G4p | `[R]` (`[M]` on the `e4` atom the base swap is off by 6.010e-2) |
| M5-13 | the `LEAKS`-by-dimension half removed | G4c (the unequal pairs cost solves) | `[R]` |
| M5-14 | involution unconditional | G4r | `[R]` (`[M]` on the `e4` leaker) |
| M5-15 | `is_invertible` True where unproven | G4p | `[R]` |
| M5-16 | the leg's action (`RieszPair.lower`) adds a kernel component | G4t | `[R]` |
| M5-17 | the typed form of `_probe` scales its column by `1 + 1e-12` | G4v(i), the bitwise half | `[R]` |
| M5-18 | the streaming law reads the half-range, not the coefficient | G5s (tangential coefficient 1e-13) | `[sim p17]` |
| M5-19 | `kappa` of the domain only; of the codomain only | G4y | `[sim p18]` 50 of 50 each |
| M5-20 | one global gain | G4y | `[sim p18]` |
| M5-21 | the bulk law ignores the bulk kernel | G4d: the two `sn_box_p1` moment bindings (singular moment bulk) leave the undecided set, 32 → 30 | `[sim re-base]` |
| M5-22 | `is_injective` True on a composite binding | G4inj | `[R]` |
| M5-23 | a part with end `None` read as `DESCENDS` | G4k, the three composites | `[sim elegance p1]` |
| M5-24 | the promise rule removed | G4g2 (15 of 15 read `LEAKS`) | `[sim qa v5]` |
| M5-25 | the memo keyed by content | G4memo | `[sim elegance p27]` |
| M5-26 | a law reads `descent_verdict` of a part in place of `_proof` | G4y, the inverse of the tested forward (`M^-1` reads `DESCENDS`) | `[sim re-base]` |
| M5-27 | `_DualOperator.descends_by_law` returns `inner.descends_by_law(d)` | G4dl, the negative | `[M re-base]` 60 of 200 maps |
| M5-28 | `CoupledOperator` does not state its `operands` | G4hold; G4g2, the grid | `[R]` |
| M5-29 | `_placed` raises on every class with no branch, one that states its ends included, as today | G4place, the 7 diffusion objects | `[M]` `plug_literal.log`: 96 failed |
| M5-30 | `_unplaced_leaves` keeps its clause for the sum alone | G4mirror | `[M]` `mirrors.py`: `passes_ends` True |
| M5-31 | `_placed` returns every class with no law as it is | G4law, the planted class | `[M]` `sq104/rule.py` is this mutant: nothing raises |
| M5-32 | the branch reads `InverseOperator` alone | G4law, the walk and the bare sweep | `[M]` `sq105/ends.py`: `TypeError` |

## 8b. Pins moved, rows left strict xfail, and one carried measurement

- **Pins (old → new), on the merged tree.** `undecided_atoms`: new (32 `[sim]`). Class walk 711 → 713 `[R]` (`DescentVerdict`, `NotDescending`; `test_concept_table_page.py`). `RATCHET` 47 → 48. `test_gate_lists.py`: `generators` 20 → 21, `N_PATHS` 203 → 204. The operator classes stay 79, 65 concrete, 62 without equality. The six re-pins and the others of 6.1, at the values the built tree prints. G4r's two counts: new. `ABSTRACT_MEMBERS`: 27, with `kernel_basis_on` in place of `kernel_basis`. The population stays 3098, per class too (`[sim re-base]` `popsim.py`, the harness walked with the door in; A5c moves it).
- **Done-when rows.** DW-A6 unchanged (0 of 4 marked). DW-A7 unchanged (850 built, 0 refused, `OWNED`). DW-A8 unchanged (32 functions, 0 markers; 84 nodes). DW-A9, A10, A11: G4h, G4g, DW-A11.
- **Left strict xfail, none of them this unit's** (`[M]` `stepa_O.log`): SA-7 2, SA-8 1, SA-8b 1, NM-2 2; the step-A rows SA-1 to SA-4 and the LDF rows are unchanged. G0f's 5 leaking rows come off.
- **The product law** (`[M]` `product_law.py`): on a singular metric `(AB)^d = B^d A^d` fails on 61 of 87 composable pairs where `A` leaks the middle kernel and on 0 of 38 where it descends. After this unit a leaking `A` has no adjoint, so the law is left unposed exactly there `[R]`.

## 9. Files

**Production.** `orpheus/numerics/operator.py` (`operands` on the seven statements of the algebra; `_parts`, `_holds_unplaced` retired; `dual_descends_by_law`); `identification.py`; `kernel_projection_gauge.py` (`operands`); `space.py`; `direct_sum.py`; `metric.py` (`kappa`); `coupled_system.py` (`CoupledOperator.operands`; block, restriction, substitution laws); `matrix_inverse_operator.py` (its law); `green_operator.py` (`GreenOperator`'s rule); `orpheus/transport/operators/lift.py` (the bulk rule, on `CompositeBound`, which S, N2N and F inherit; `BulkLift.operands`), `multiplication_operator.py` (the bulk law and `is_injective`); `elementary_operators.py` (`DiagonalOperator.is_injective`); `orpheus/sn/operators/{streaming,sweep_operator,boundary,radial_characteristic}.py`; `orpheus/sn/loss_representation/__init__.py` (the read-set member); `orpheus/numerics/flat_operator.py` (`FlattenedOperator.operands`); `orpheus/diffusion/operators.py` (`DiffusionBoundaryOperator.operands`).

**Tools and tests.** `tools/ontology/{w2_donewhen.py, w2_adjoint_census.py, w2_adjoint_feeder.py (new)}`; `tools/ci/gate_lists/generators.txt`; `tests/_harness/one_leg.py`, `tests/_harness/operator_ends.py` and `operator_ends_record.json`; `tests/gates/tools/{test_operator_ends.py, test_w2_donewhen.py, test_one_adjoint_census.py, test_w2_adjoint_feeder.py (new), test_gate_lists.py}`; `tests/gates/cross_method/w1/test_riesz_legs_under_the_refusal.py`; `tests/gates/numerics/{test_one_adjoint.py, test_canonical_maps.py, test_shortcut_prediction.py, test_dual_metric.py, w1/test_closed_on_two_arms.py}`; `tests/gates/sn/operators/test_descent_laws_sn.py` (new); `tests/gates/diffusion/test_diffusion_boundary_carry.py`; `tests/gates/transport/test_multiplication_operator.py` (G4inj); `tests/gates/test_concept_table_page.py`. Listed, not edited: `test_inverse_adjoint_coherence.py`, `test_linear_combination.py`, `tests/gates/test_layer_imports.py`.

**Docs.** `spaces.rst`, `operator_adjoint.rst`, `operator_algebra.rst`, `docs/architecture/concept_table.rst` (generated), `docs/architecture/concept_seed.toml` (rewritten by its tool), `docs/theory/verification/matrix.rst` (generated).

### 9.1 Overlap with the U9b branch

`[M re-base]` `overlap.py`, `refactor/ontology...refactor/ontology-w6-u9b` at `eb402cd4c` (332 files): 6 of the 48 files above, and 0 of the files of `orpheus/sn/` and `orpheus/transport/` that this unit edits. No hand-written hunk of the two units touches the same lines except the two gate-list files.

| file | U9b's lines | this unit's lines | same lines | stage |
|---|---|---|---|---|
| `orpheus/diffusion/operators.py` | 152, 326 (`LeakageOperator`) | in `DiffusionBoundaryOperator` (539 on) | no | 1 |
| `tests/gates/transport/test_multiplication_operator.py` | imports, 97 to 139, 790 to 819 | new rows of G4inj, new imports | no; the imports are adjacent | 1 |
| `docs/architecture/concept_seed.toml` | 9 fingerprints | other classes' fingerprints | no; the tool rewrites the file | 1, 2, 3, 5 |
| `tools/ci/gate_lists/generators.txt` | one line at the end | one line at the end | yes; the merge conflicts there already without this unit | 4 |
| `tests/gates/tools/test_gate_lists.py` | `SIZES`, `N_PATHS` | the same two lines | yes; the merge conflicts there already | 4 |
| `docs/theory/verification/matrix.rst` | generated | generated | yes; regenerate it | 6 |

The three files that conflict already are resolved at U9b's integration merge, the two generated ones by regenerating them; this unit does not wait for U9b (SQ104.3). U9b also moves the test tree's meshes to the builders of `tests/_harness/meshes.py`, which this tree does not have. The new files of this unit (`test_descent_laws_sn.py`, the companion problem of the feeder) build their problems through the helpers of `test_g_adjoint_reciprocity.py` and the W1 fixtures where these suffice, and any mesh they build themselves is moved to the builders by whichever unit merges second.

## 10. Debts and tags

- `SCOPE-BOUNDARY[guard] CarrierSpec (W3)` at `_probe`. Tag text includes: an error raised on the gain vector in every form reads `UNDECIDED` and is admitted; `CarrierSpec` closes it. A new debt row, to the user with: 35 of 35 production objects agree, 299 of 299 outputs bitwise, 490 of 490 both-decided admissions (`[sim]`).
- `SCOPE-BOUNDARY[guard] quotient-inverse (W3)` at the inverse refusal.
- `ELEGANCE-DEBT[guard] #705` at the exact test of an atom without a law. It retires with W2b's tensor law and laws for the moment-space atoms. A leaf whose descent is a property of its data is an input boundary and not debt.

**Not in this unit.** The hubs' singular carriers and `zeros_factory`, shortcut rows S9 and S10 (the stored pullback pair still returns its stored inner), and the bare-space leg route: all W2b.

## 11. Checks before returning

Every file above under both interpreters, one pytest session at a time; M5-1 to M5-32 each red on its gate; A3's type and value gates unchanged; the census `w2_adjoint_census.py` against `f04836c18` (365 of 365 values); `test_inverse_adjoint_coherence.py` 19 of 19; the four lists of `tools/ci/gate_lists/`; pyright; `sphinx-build -W`; `dead_references`.

## 12. Rulings coverage

Line numbers are of this file.

| ruling | implemented at |
|---|---|
| SQ72 the refusal stands | line 126 |
| SQ73 legs descend by law | line 73 (amended by SQ89) |
| SQ74 refused inverse raises `NotInvertible` | line 127 |
| SQ75 DW-A9 to A11 build rows | line 173, line 174, line 175 |
| SQ76 the feeder | line 171 |
| SQ77 one leg | A5a |
| SQ78 probe forms open | superseded by SQ79 |
| SQ79 typed then coordinates, tag | line 101, line 163 |
| SQ80 dense G3w members | line 179 |
| SQ81 zero image is not a reading | line 170 (amended by SQ91) |
| SQ82 a verdict is a proof; the fold | line 30, line 37 |
| SQ83 both proven | line 127 |
| SQ84 the probe's exceptions | line 101, line 105 |
| SQ85 unmet space | line 20 |
| SQ86 laws from structure | line 66, line 172 |
| SQ87 the sweep, no inverse property | line 86 (the premise amended by SQ99.1) |
| SQ88 the bound, promise tolerance | line 111, line 34 (amended by SQ96, SQ99.5, SQ102.2) |
| SQ89 legs under every `d` | line 73, line 75; the leg's class is A5a |
| SQ90 memo, docstrings, message, tags | line 41, line 129, line 126, line 122 |
| SQ91 zero objects, companion | line 170, line 171 |
| SQ92 form fixed once, k+2 | line 109, line 167 |
| SQ93 unmet space, label gate | line 20, line 144 |
| SQ94 `DescentVerdict`, `undecided_atoms` | line 30, line 43 |
| SQ95 laws and the split | line 66 (the inverse row amended by SQ99.1) |
| SQ96 the bound per summand | line 111 |
| SQ97 #831 here; FullFieldWavefront and moment readings owed | #831 superseded by SQ100.1 (A5c); readings at line 95, line 97 |
| SQ98.1 Green takes no law; spy | line 93, line 202 |
| SQ98.2 DW-A10 counts | line 173 |
| SQ98.3 leaking forward leaks | line 82 (restricted by SQ99.1) |
| SQ98.4 raising codomain | A5a; its effect on the probe at line 106 |
| SQ98.5 mint predicate | superseded by SQ99.4 |
| SQ98.6 tag text | line 122 |
| SQ98.7 `GreenOperator(C, -L)` | A5c (SQ100.2) |
| SQ98.8 content-keyed memo | superseded by SQ99.2 |
| SQ99.1 word and atom inverse | line 81, line 82, line 24 |
| SQ99.2 memo by identity | line 41, line 165 |
| SQ99.3 concept page with each class | line 194, line 197 |
| SQ99.4 `has_zero` | line 103 |
| SQ99.5 composite with a promise tolerance | line 34 |
| SQ99.6 `solve` verbs refuse | A5c |
| SQ100.1 #831 leaves | line 132; A5c |
| SQ100.2 witness | A5c |
| SQ100.3 inverse text | line 81, line 82 |
| SQ100.4 composite or dual | line 34, line 155 |
| SQ100.5 DW-A10 control, G4g2 staged | line 173, line 194 |
| SQ101.1 a law composes over laws only | line 39, line 82, line 83, line 162, line 235 |
| SQ101.2 A5b before A5c, counts without it | line 134 |
| SQ101.3 count of SQ100.1 corrected | A5c |
| SQ102.1 an empty kernel is a proof | line 39 |
| SQ102.2 one definition of `promises_to_tolerance`, a gate for the holders | line 34, line 156; one walk by SQ104.1 |
| SQ102.3 the specifications of record | line 3 |
| SQ103.1 the transpose of a leg starts at `partner(V).dual()` | A5a; read at line 7, line 75 |
| SQ103.2 a leg is keyed by its pair alone | A5a; line 7 |
| SQ103.3 the shared helper, the typed refusal, the retired direction census; three follow-ups here | A5a; line 7; the follow-ups at line 75, line 183 |
| SQ104.1 one walk, `operands`; `_parts` retires; each fold measured | line 34, line 45, line 156, line 157 |
| SQ104.2 the law of the dual is the operator's own fact | line 75, line 149 |
| SQ104.3 the overlaps with U9b are resolved at its merge | line 271 |
| SQ105.1 a node that states an end is not unplaced | line 58, line 159 |
| SQ105.2 an unchanged node is returned itself; `_holds_unplaced` retires | line 58, line 157 |
| SQ105.3 the narrowed return, the raise, its witness and the class walk | line 58, line 158 |
| SQ105.4 the measurement stands at the build; two mirrors | line 58, line 159 |

## 13. Simulation readings the builder re-reads

Line 5 defines the markers.

| lines | re-read | stage |
|---|---|---|
| 34 | the 15 of 15 `LEAKS` readings on `G`, `2 G`, `D @ G`, `D + G`, `G.dual()` | 2 |
| 39, 81, 83 | the replica of `_proof` (0 of 94 verdicts moved; the 6 solves in stage 5); the two leaking words; 400 of 400 rounding-singular forwards | 2, 3 |
| 75, 149 | the 60, 76 and 64 of 200 dense maps; the 56 duals of legs with a kernel | 2 |
| 156, 34 | the 30 holders, 17 covered, 13 closed; the 37 of the run-time walk; the four rows of the table at 3.0 on built code, 0 moved under the rule | 1 |
| 93 | 0 applications, bit-identical `k` and flux on 6 adjoint solves | 5 |
| 95, 97 | law against exact test under `FullFieldWavefront` and on the moment bindings | 3 |
| 120 | 445 to 1 of 851, 142 to 150 of 900, 0 of 94; the 1e14 inverse, at G4y (162) | 2 |
| 126 | the 0.674 chart move | 5 |
| 147, 154 | 8 adjoints and the dual that leaks; the three undeclared-end composites | 2 |
| 151 | 0 disagreements; 12 of 12; 19 of 19 | 3 |
| 152 | 9 solves with the law removed | 5 |
| 153 | 100 and 148 maps, and the four lawed and lawless inverses, on the new fixtures | 2 |
| 163 | 35 of 35, 299 of 299, 490 of 490, the label-arm movers | 4 |
| 166 | the 32 and its split | 4 |
| 167 | 3 applications with the memo, 5 without | 5 |
| 169 | the swap against numpy on the descending composite | 5 |
| 172 | each law-removed count | 5 |
| 182 | the re-posed node list (43 with the replica): run the directory with the arm in | 5 |
| 202 | the `.H` spy on `GreenOperator` | before 5 |
| 212, 213, 214, 215, 216, 217, 218, 220, 227, 228, 229, 230, 232, 233, 234, 235, 236 | each mutant's red and its count | with its gate |
| 245, 275 | the 32; the three agreement counts of the debt row | 4, 5 |
