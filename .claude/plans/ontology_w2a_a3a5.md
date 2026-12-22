# Draft: sections 2.3, 6H, 6.3 and 6.4 of `ontology_w2a_spec.md`, specified from the prototype (design (c))

Draft 3 (the final amend round), 2026-12-21. This file replaces sections 6H, 6.3 and 6.4 of `.claude/plans/ontology_w2a_spec.md` and amends its section 2.3. It is written from the prototype worktree `.claude/worktrees/w2-adjoint-proto`, tip `70764724a` (design (c)), measured against the A2 tip `f4970cfb2`, under rulings SQ23, SQ24, SQ42, SQ50, SQ51, SQ54 to SQ59 (`scratch/ontology/w2/spec/rulings_spec.md`). Draft 3 folds SQ58 and SQ59 and the checker's "Round 2" into the text and ends with two hand-off lists, one per unit; draft 2 answered the structural check `a3a5_review/structure/check.md` and the elegance review `a3a5_review/elegance/review_elegance.md`; the table "Review findings and where each is answered" at the end maps each finding to its paragraph. Every measurement a changed claim rests on was re-run in this round, on the design as now written; a reading taken from a reviewer's log names that log.

**Amend 3, 2026-12-22 (SQ65 to SQ67).** `[REFUTED 2026-12-22]` every statement below that an operator lying across an identification is refused (`AcrossPairing`, `_lies_across`, the across fold, its mutations M3-1 and M3-9, the DW-A7 planted refusal, the strict rows that flip on it). SQ67.1 overturns SQ51 (1): `.H` is `sharp . dual . flat` at the operator's own ends for every operator; the fold has three arms (not adjointable, unbound, unmet identification); a Riesz leg returns its partner leg where the ends coincide. SA-5 is re-posed at the consumers (the outcome's state-on-domain law and the Solution's state-on-Problem law), tagged `SCOPE-BOUNDARY[W4]`. A bare string names one label. Lines carrying the tag below are kept as the record of what was built before.

**Where the evidence lives.** Every probe named below is in `scratch/ontology/w2/spec/a3a5_probes/`, with three exceptions: `p_sets_redraft.py` is in `scratch/ontology/w2/spec/`, `m5_O.log` is `scratch/ontology/w2/spec/inst/m5_O.log`, and a log marked `[M review]` is in the reviewer's directory it names. `blast.py` was copied into the probes directory in this round (`blast_{proto,base}.log`). Each probe prints `orpheus.__file__` first, and each was run under `python -O` and plain Python. The two logs agree after the header line unless a row says otherwise. Each probe ran against one of five trees:

| tree | what it is |
|---|---|
| `proto` | the prototype tip `70764724a` |
| `base_tree` | `git archive f4970cfb2` (the A2 tip) |
| `tree_nodesc` | the prototype with `_descends` returning True, edited by `edit_nodesc.py`: the shape A3 has before A5 lands |
| `tree_ad96` | `git archive ad96d47fd` (`orpheus/`, `tests/` and, from this round, `tools/`): the prototype before the inverse law |
| `tree_9766` | `git archive 9766e75ab`: design (a), the distributed adjoint, kept as the positive control of the census |

A number marked `[M]` names its log. A number marked `[M report_c]` or `[M report.md]` is quoted from the prototype's reports and was not re-run here: it is history, not evidence for a gate of this section, and no gate or mutation row below rests on one alone.

---

## 2.3 (amended) One adjoint at the composite's ends, relative to an identification (W2-U9; SQ1, SQ17, SQ42, SQ50, SQ51, SQ55, SQ56)

### The setting

The setting is a space `V` with a symmetric positive semi-definite form `G_V`, read from the metrics of its axes. The form has kernel `N_V = ker G_V`, and `P_V = G_V^+ G_V` projects onto the live block. The quotient `V/N_V` is where the form is an inner product. The metric-free dual `V*` holds the covectors. `V.riesz(S)` is the partner of `V` under the Riesz map on the label set `S`: it flips the chart of the slots in `S` and leaves the kind alone. `V.dual()` flips both kind and chart.

### The identification and its Riesz pair

An *identification* `d` (SQ23, SQ56: the concept `identification`, a sum type with two arms) says, for any space `V`, which partner `V` is identified with and by which form. It has two arms:

- **The whole arm, `WHOLE`.** The partner is `V.dual()`. The leg `flat` is `G_V` and the leg `sharp` is `G_V^+`. The kernel is `N_V`.
- **The label arm asks two questions, and they are two (SQ64.1).** "Does the identification apply to THIS adjoint?" is asked of the operator's OWN two ends only, because the value `lower ∘ A^T ∘ raise` reads only them: an own end that carries none of the labels of `S` is `UnmetIdentification`. "Does a part lie across the pairing?" is the fold over the parts, and a part with an end the identification does not meet does not cross it there: a middle space of a word without the label is legal. So `C @ B : T → U → T` with `U` holding no slot of `S`, `P @ R` and `I − P @ R` build under `S` when their own ends carry it, and the same matrix written as one operator or as a product gives the same verdict and the same value. `[M]` at `06a8aac85`, the 174 operators of the population with an angular-labelled end under `{angular}`: 76 refused at an own end, 25 refused at an interior atom with both own ends met (the defect), 73 built; after the repair 76 and 98 built, 0 of 174 refused at an interior atom. `Identification.at(V)` refuses a space the identification does not meet (`NotIdentifiable`), so no Riesz leg exists at such a space. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
- **The label arm, `on = S`.** The partner is `V.riesz(S)`. The legs act with the form on the slots in `S` and as the identity on the other slots. The kernel is the kernel of the form on `S`. This is N-M4: on a partial label set, the round trip of the two legs is `P_{V,S}`, not `P_V`.

A *Riesz pair* `ι = RieszPair(V, d)` is the identification `d` evaluated at one space. It is made by one constructor, `d.at(V)`, so that the pair `(space, identification)` is never assembled by hand. It holds the space, the identification and the derived `partner = d.partner(V)`, and `dual() = d.at(V*)`. It names the two actions `flat : V → partner` and `sharp : partner → V` as the arm's `lower` and `raise_` at `V`; it mints no operator (D2). The two leg operators are built from it and carry it as their stamp. (The prototype called it `Identification(space, duality)` and called the two-arm type `Duality`; SQ56 renames the two-arm type to `Identification`, and SQ57 names the space-bound value `RieszPair`.)

**What an adjoint is relative to is the space-free identification, as SQ56 says.** An adjoint relative to `d` reads two Riesz pairs of `d`, one at each end. `[M]` `p_ends_differ.py` on proto: of the 425 census `.H` results that are an `AdjointOperator`, 167 have inner domain ≠ inner codomain. On those 167 no single space-bound value could be what the adjoint is relative to. This confirms SQ56's two names:

- the **identification** (two arms, space-free) is what an adjoint is relative to;
- the **Riesz pair** (space-bound) is what a leg is stamped with.

(Section 6.3, "Names", and open item O1.)

**The label arm on all labels is not the whole arm** (SQ57). They are one fact: the same legs, a different element of the kind group. `[M]` `p_mine.py` (1), proto, both interpreters:

- **The legs are the same.** On an all-formed space, `lower` of `LabelIdentification(all labels)` differs from `lower` of `WHOLE` by 0.0, and the kernel bases are equal. On a space with a formless energy slot (`hand_energy_factor(2)` ⊗ a formed axis), `lower` of `LabelIdentification(formed labels)` differs from `lower` of `WHOLE` by 0.0. The reviewer's `e2_all_labels.py` reads the same bitwise equality on both spaces `[M review]` `elegance/e2_proto_*`.
- **The partners differ.** `V.riesz(all) == V.riesz()` is True, while `V.riesz() == V.dual()` is False: the whole arm flips kind and chart on every slot, and the label arm flips the chart on the slots of `S` only. So `ALL.partner == WHOLE.partner` is False, `ALL == WHOLE` is False, and the hashes differ.
- **The formless slot is the space's question, not the identification's.** `LabelIdentification(all labels).partner` on the formless space raises `ValueError` ("riesz is not defined: the slots ['energy'] have no form"); that refusal is the policy of `FunctionSpace.riesz`, while `apply_metric` reads a formless slot as the counting form (`spaces.rst`, section `spaces-formless-identification`). The disagreement goes to W3 (SQ1).

The sum type keeps both arms. A collapse would be a ruling (whether the kind flip belongs to the space or to the identification), and that ruling is W3's.

### The one formula (SQ55, ruling 53 of `numerics_untangling.md`)

Take `A : V → W` and an identification `d`. The adjoint of `A` relative to `d` is

```
A^d = lower_{ι(V*)} ∘ A^T ∘ raise_{ι(W*)}   :   d.partner(W*) ──raise──▶ W* ──A^T──▶ V* ──lower──▶ d.partner(V*)
```

On the whole arm:

- `d.partner(W*) = W** = W` and `d.partner(V*) = V`;
- `raise_{ι(W*)}` is `G_W` read as a map `W → W*`;
- `lower_{ι(V*)}` is `G_V^+` read as a map `V* → V`;
- so `A^d = G_V^+ A^T G_W`, which is the Moore–Penrose section `s(A)` of the attack review.

The dual distributes *inside* the value: `A^T` is the metric-free transpose `_DualOperator`, and it distributes over sums and words by law. The legs stand only at the composite's own two ends. That is what "one adjoint at the ends" means: `(A + B)^d` is ONE `AdjointOperator` whose inner is `A + B`, not the sum `A^d + B^d` (SQ55). The equality key is `("adjoint", d, key(inner))`.

**Which object the value holds.** The value holds the wrapper `_DualOperator(inner)`, whose action is `inner.apply_transpose`. It does not hold the distributed object `inner.dual()`, which normalises a sum or a word into another word (the same at the A2 tip, `operator.py` line 1540, and in the prototype). "The dual distributes inside the value" is a law of the two spellings (L7), not the code path of `apply`.

### The laws and their conditions

The quotient category `Desc` has as morphisms the maps that *descend*, `A N_V ⊆ N_W`. It is closed under `+`, under scalars and under `∘`. It is closed under the inverse when `dim N_V = dim N_W` (law L6). `.H` is a *section* of the dagger on `Desc/≡`, where `A ≡ B` iff `P_W (A − B) P_V = 0`. The laws:

| law | condition | holds | proof sketch or witness |
|---|---|---|---|
| L1 linearity `(aA + bB)^d = a A^d + b B^d` | none for the equality; "A, B descend" is the condition for the right-hand side to be POSED under A5 | exact as values on any terms; as objects False | `G_V^+ (aA+bB)^T G_W` is linear in the operator. `[M]` `m6_depth2.py`: `(2A+B).H == 2A.H + B.H` False as objects. The attack review's MP sum law: exact on any terms, 1.0e-15 in floats. |
| L2 composition `(AB)^d = B^d A^d` | the LEFT factor A descends | exact | `G_V^+ B^T A^T G_W = (G_V^+ B^T G_U)(G_U^+ A^T G_W)` holds iff `G_U G_U^+ = P_U` acts as the identity on the range of `A^T G_W`: the gap is `G_V^+ B^T (I − P_U) A^T G_W`, and `(I − P_U) A^T G_W = 0` iff A descends. B needs no condition. Witness of failure without descent: `[M]` `p_mine.py` (2): with `A_leak` leaking 0.70, the distributed numpy law differs from the value at the ends by 0.3500; the prototype's value differs from the ends by 0.0. |
| L3 involution `(A^d)^d = A` | modulo the kernel: none (`(A^d)^d = P_W A P_V ≡ A` for every A); as the object `A`: A descends | the formula's double adjoint is `P_W A P_V`; the stored inner `A` is a representative of it only when A descends (SQ58 O10) | `[M]` `m6_depth2.py`: `S.H.H is S` True. The shortcut `AdjointOperator.adjoint(d) is inner` is A5's: in A3 it stands unconditionally (today's object, today's bits); in A5 it fires where descent is proven or the composite is metric-free, and elsewhere the double adjoint is built by the formula (6.4, G4r). |
| L4 canonical maps `id_V^d ≡ id_V`, `0^d = 0` | none | `0` exactly; `id` modulo the kernel (SQ50) | `G_V^+ I G_V = P_V`. `[M]` `m7_kernel_coord.py`: `(2.5 I + B).H x` reads 0 on the kernel coordinate, against 5 from the hand law `2.5x + Bx`; the two agree on the live block. |
| L5 swap `(A^{-1})^d = (A^d)^{-1}` | A invertible and its descent PROVEN (`DESCENDS`), `dim N_V = dim N_W` | modulo the kernel | `AdjointOperator.inverse` returns `inner.inverse().adjoint(d)` only on `DESCENDS`; on `UNDECIDED` or `LEAKS` it is REFUSED by name (SQ58 O9), because no applying object exists for the quotient inverse of an adjoint. Without descent the stored swap misses by 6.41e-2 (S4, `[M]` `spec/inst/m5_O.log`); on an UNDECIDED leaking atom by 6.010e-2, against 0.0 on the undecided descending control `[M]` `p_e4_swap_{O,plain}.log`. |
| L6 inverse descent | A invertible | exact | With `k_V = dim N_V = k_W = dim N_W`: a bijection maps `N_V` into `N_W` with equal dimensions, so `A N_V = N_W`, so `A^{-1}` descends iff A does. With `k_V > k_W`, A never descends (it is injective), so the inverse `A^{-1} : W → V` has `dim N(dom) = k_W < k_V = dim N(cod)` and only the exact test decides it. With `k_V < k_W`, `A^{-1}` LEAKS by law, with no solve (elegance A5-S2). `[M]` `p_inverse_law.py`: the equal-dimension law equals the exact test on 392 of 392 maps. `[M]` `p_unequal.py`: on 148 of 148 maps with `k = 1 → 2` the inverse leaks, as the law says. |
| T1 an adjoint descends | `A^d` relative to `d`, in the identification `d` reads | exact | `A^d : W → V` applies `G_W` first, and `G_W x = 0` for `x ∈ N_W`, so `A^d N_W = 0 ⊆ N_V`. `[M]` `p_undecidable.py`: 5 of 5 decided adjoint wrappers descend, witness 0.0. On the label arm T1 is `[R]`. |
| L7 the dual distributes | none | exact in exact arithmetic; in floats the two spellings differ by up to 5.6e-17 on 4 census rows | `(A+B)^T = A^T + B^T` and `(AB)^T = B^T A^T` are metric-free. In floats, `inner.dual()` re-associates a sum (a one-term coefficient is hoisted), so its value is not bitwise that of `_DualOperator(inner)` `[M]` `p_g3a.py`. There is no door on `_DualOperator` (M6). |
| L8 metric-free adjoint | `is_metric_free_adjoint(A)` | exact | The value needs no legs. The fold reads the inner's flag through `AdjointOperator` (closes 2 of 4149, section 3.1). |

Not a law (SQ42): `.H` distributes over nothing except a sum of canonical maps. That one is SQ42's own term, and with SQ50 it is read modulo the kernel. Two laws are lost as *object* identities and kept as *value* identities (exact, L1): L1 (`(2A+B).H == 2A.H + B.H` False) and the scalar law (`(2f).H == 2 f.H` False) `[M]` `m6_depth2.py`. They are pinned as False (G3n), so that a future distribution is a decision and not a drift.

### The verdict: one fold, one door (SQ51 (1), M2)

`adjoint_refusal(op, d) -> Refusal | None` is one fold over the node kinds of `_parts`. Three doors read it and nothing else:

- `posed(op, d)`;
- `op.adjoint(d)`, where `.H` is `adjoint(WHOLE)`;
- the direct constructor `AdjointOperator(inner, d)`.

The order of the fold:

1. **`Unbound`.** An end is undeclared and the adjoint is not metric-free.
2. **`AcrossPairing`.** An atom lies across `d` (`codomain == d.partner(domain)`) and carries no stamp of `d`. The message names `DualPairing`, which owns the adjoint there. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
3. **`NotDescending`** (A5). The descent value of `op` is `LEAKS`. `UNDECIDED` is admitted at the door; it takes no shortcut: its `.inverse()` is refused by name and its `.H.H` is built by the formula (SQ57, SQ58; 6.4).

The fold table is in 6.3 (the across part) and 6.4 (descent). The refusals are subclasses of `MissingAdjoint`, so every existing `except MissingAdjoint` still catches them. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]

---

## 6H. (retired) A3 and A5 were prototyped; the record of the prototype

The hypothesis of drafts 1 to 8 was prototyped twice:

- design (a) distributed `.H`: tip `9766e75ab`;
- design (c) puts one adjoint at the ends: tip `70764724a`.

Design (c) was ruled (SQ55, "I accept the better reading of the adjoint"), and SQ56 split it into two units. The four MUSTs of the second elegance read are answered as follows:

- **N-M1:** the formula uses the identifications of the dual ends (2.3).
- **N-M2:** the across verdict is a synthesised attribute through sums and words, so `(2♭).H` builds (G3b). [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
- **N-M3:** `AdjointOperator(inner, relative_to: Identification)` with the key `("adjoint", d, key(inner))` (G3o).
- **N-M4:** the label arm's kernel is the kernel on `S` (2.3).

The prototype's two reviews and the attack review are the source of the laws above. Their findings appear below by tag: elegance M1 to M4, S1 to S4 and C1 to C3; attack E9.

---

## 6.3 A3 `one-adjoint` (wave 4; W2-U9, SQ1, SQ2, SQ17, SQ23, SQ24, SQ42, SQ50, SQ51 (1), SQ55, SQ56, SQ57), on the A2 tip `f4970cfb2`

**Outcome.**

- `Identification` is a two-arm sum type (`WholeIdentification`, `LabelIdentification(on)`) in its own module.
- `RieszPair(space, identification)`, made by `identification.at(space)`, is the stamp a Riesz leg carries; the two legs share the base `RieszLeg`, and no other operator carries a stamp.
- `AdjointOperator(inner, relative_to)` is the one adjoint value, at the composite's own ends, and it never distributes.
- `adjoint_refusal(op, identification)` is the one fold read by the three doors, with the refusals `Unbound` and `AcrossPairing`. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
- `DualPairing.adjoint(op)` is `op.adjoint(LabelIdentification(on))`.
- SA-6 (3 rows) and NM-3 flip green.
- Descent is not in this unit. Its 27 rows of the port (24 refusal rows and 3 activation-count rows) are strict xfail, and 6 of the 7 pinned records stay at the A2 reading.

**Depends on.** A2 (serial on `operator.py`).

### Names (SQ23, SQ56; measured)

- **The concept `identification`** is the two-arm, space-free sum type `Identification`, with the arms `WholeIdentification` and `LabelIdentification(on)` and the singleton `WHOLE`. It is the prototype's `Duality`, `WholeDuality`, `LabelDuality` and `WHOLE`, renamed as SQ56 directs. Its head is `Identification`, so the head delta is +1. Its module, `orpheus/numerics/identification.py`, sits in the concept order between `space` and `pairing`.
- **The measurement agrees with the rename.** `[M]` `p_ends_differ.py`: 167 of 425 census adjoints have inner domain ≠ inner codomain, so what an adjoint is relative to must be space-free, which the two-arm type is.
- **The stamp** is the space-bound value, the prototype's `Identification(space, duality)`. SQ57 names it `RieszPair(space, identification)`. It is a `role: component` row of the concept `identification` (a component of the head, carried as a class declaration, not a separate head; `[M]` as built, ruled SQ60.10 2026-12). The adjoint's value rules call `super()._adjoint(relative_to)` with no `type: ignore`: the door `LinearOperator.adjoint` reads the fold and calls `_adjoint`, and the classes override `_adjoint` only (SQ60.10, deviation 4).
- **The concept's definition must disambiguate the word.** The corpus already uses "identification" for two other things. `ontology_chart.md` W2-U7 calls the albedo's outflow-to-inflow map "an identification", a map between two different spaces that leaves the numbers unchanged. `spaces.rst` at the A2 tip uses the word 15 times (`git grep -cw`), with the label `spaces-formless-identification` ("the energy slot's identification is the counting form"), where it means the space-bound form. The concept row reads: "an identification is a rule that, for every space, names the partner space and the form that identifies the space with it; at one space it is a `RieszPair`". The 15 uses in `spaces.rst` are re-worded in A3's U9 prose merge: a use that means the form at one space becomes "the Riesz pair" or "the form"; the label is kept, because it is cited. The albedo's map is W7's and keeps the chart's wording, with a sentence in the concept row naming it as a different object.
- **"Pair" beside `DualPairing`.** The next module of the concept order holds `DualPairing`. The two names are read differently (a pair of maps at one space, against a bilinear pairing of two spaces); the concept row says so in one sentence. This is a reader hazard, not a defect (elegance A3-S2).
- **Two fields of different roles.** A leg's stamp field is `riesz_pair`. An adjoint's parameter and field is `relative_to: Identification`.
- **The arm on all labels is kept distinct** (2.3; G3m).

### Design

- **D1, the identification** (`identification.py`). A frozen sum type with two arms.
  - `WholeIdentification`: `partner(V) = V.dual()`, `lower(V, x) = V.apply_metric(x)`, `raise_(V, y) = V.apply_inverse_metric(y)`.
  - `LabelIdentification(on: frozenset[str])`: `partner(V) = V.riesz(on)`, `lower` and `raise_` through `V.apply_form_on(x, on)` and `V.apply_inverse_form_on(y, on)`.
  - `at(V) -> RieszPair`, the one constructor of the stamp, on the base.
  - **`kernel_basis` is absent in A3 on both arms.** A3 has no reader of it (descent is A5's). A5 adds it to both arms in one hunk: `WholeIdentification.kernel_basis(V) = V.kernel_basis()` and `LabelIdentification.kernel_basis(V) = V.kernel_basis_on(on)`, with `kernel_basis_on` (structure C5, elegance A3-S3).
  - The key is the arm and `on`. The module imports `space` only.
- **D2, the Riesz pair** (`identification.py`). A frozen `RieszPair(space, identification)`, constructed by `identification.at(space)`, with `partner` (derived) and `dual() = identification.at(space.dual())`. It mints no operator: the legs are built from it by their constructors, `RieszLowerOperator(ι)` and `RieszRaiseOperator(ι)`, in `operator.py`, which is the module that knows operators. This departs from the prototype, where `Identification.lower()` and `.raise_()` constructed the legs inside `operator.py`. `[R]`: the concept order puts `identification` below `operator`, so the value cannot construct operators. The AST row G3p reads "in `orpheus/`, constructed only inside `AdjointOperator`".
- **D3, the legs and their base.** `RieszLeg` is a nominal base of the two leg classes, in `operator.py`, with one field, `riesz_pair: RieszPair`. `RieszLowerOperator(RieszLeg)` built from `ι` has domain `ι.space` and codomain `ι.partner`, and acts by `ι.identification.lower`. `RieszRaiseOperator(RieszLeg)` is the same with the ends exchanged. The fold's atom row tests `isinstance(atom, RieszLeg)` and reads the field; no other operator has the attribute, so there is no `riesz_pair = None` on every operator (the optional-attribute weld, elegance A3-M3). [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
  - The two SQ24 routes `RieszLowerOperator(space)` and `RieszRaiseOperator(space)` mint `WHOLE.at(space)` in one line, tagged `ELEGANCE-DEBT[ends] W2b`. Its blocker population is the 47 space-form constructions in 11 test files `[M]` `p_legcalls_{proto,base}_{O,plain}.log` (this round; the reviewers read the same 49 = 2 + 47): `test_dual_metric.py` 15, `test_riesz_legs.py` 14, `test_linear_combination.py` 4, `_adjointability` 3, `test_covector.py` 2, `test_quotient_metric.py` 2, the cross-method Riesz file 2, `test_linear_combination_sn.py` 2, `test_canonical_maps.py` 1, `test_pullback_covector.py` 1 and `test_g_adjoint_reciprocity.py` 1 (U9 and U10). It retires in W2b when G3p's ratchet row reads 0 (SQ57).
- **D4, the stamp lives on the legs only (SQ57).**
  - **No stamp on the dual wrapper.** The prototype stamps `_DualOperator` by `inner.riesz_pair.dual()`. Nothing reads it: `_across_offender` recurses through `_DualOperator` before it reads a stamp. `[M]` this round, `dualstamp_plugin.py` (the dual's stamp always `None`) over 7 files (`test_dual_metric.py`, `test_riesz_legs.py`, `test_true_ends_member_seam.py`, `w1/test_riesz_legs_under_the_refusal.py`, `test_shortcut_prediction.py`, `test_linear_combination.py`, `test_canonical_maps.py`): 300 of 300 passed (and 3 xfailed) in both interpreters, as unmutated (`300 passed, 3 xfailed` without the plugin); the planted control `test_ctrl_dualstamp.py` is red without the plugin and green with it, so the plugin is active `dualstamp_{O,plain}.log`; `m6_depth2.py` prints the same 27 lines `m6_dualstamp_{O,plain}.log`. The reviewers read 0 of 418 over 14 files `[M review]`. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
  - **No stamp on an inverse.** No inverse of a leg is constructible: `[M]` `p_invstamp.py`, `InverseOperator(f)` raises `NotInvertible`, and both legs read `is_invertible` False.
  - **No stamp on an adjoint.** `[M]` `m6_depth2.py`: stamp False on `(2f).H`. Its across verdict comes from its inner. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
  - I3 ("the dual of a leg's adjoint is the other leg's") remains a law of the VALUE: `AdjointOperator` builds the legs of `d.at(V*)` and `d.at(W*)` at its two ends. G3b gates it through `(2f).H.dual().H`.
- **D5, the value** (SQ55).
  - `AdjointOperator(inner, relative_to: Identification = WHOLE)`. The key is `("adjoint", relative_to, key(inner))`.
  - The ends: `domain = relative_to.partner(inner.codomain.dual())` and `codomain = relative_to.partner(inner.domain.dual())`.
  - `apply` is `lower_{ι(V*)} ∘ inner.apply_transpose ∘ raise_{ι(W*)}`.
  - `adjoint(d')`: in A3, returns `inner` iff `d' == relative_to` (the prototype's shortcut, unchanged: today's object, today's bits); otherwise it goes through the fold, so `f.adjoint(L).H` is refused (G3o). A5 conditions the shortcut on proven descent or a metric-free inner (SQ58 O10; G4r). [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
  - `inverse()`: in A3, the prototype's swap `inner.inverse().adjoint(relative_to)` with no condition (descent is absent). A5 returns it on `DESCENDS` only and refuses by name otherwise (SQ58 O9; G4p).
  - `is_metric_free_adjoint` folds the inner's.
  - **O4 (b), ruled by SQ59.** `adjoint(d)` lives on `LinearOperator` and is `AdjointOperator(self, d)`, whose constructor raises the fold; the mixin `DistributesAdjoint` is not built (it exists in the prototype only), nor `_adjoint_parts`, `_distributes_linearly` or `_distribute`. This is the A2 tip's own shape, kept: at `f4970cfb2` `LinearOperator.adjoint` (line 739) is the door, `OperatorProduct` has no `adjoint` override, and `OperatorSum.adjoint` (line 1961) already states D10's law; A3 adds the parameter `relative_to: Identification = WHOLE` to each. The one distributed case (D10) is that `OperatorSum` law: `OperatorSum.adjoint(d)` returns `linear_combination(c_i, t_i.adjoint(d))` when every term is a `CanonicalMap`, and `LinearOperator.adjoint(self, d)` otherwise. A canonical map's own `adjoint` (the A2 override) needs no fold: it is metric-free and never across. The other overrides of `adjoint` that return a stored object are unchanged: `AdjointOperator.adjoint` (the involution, D5), `CanonicalMap.adjoint`, `ZeroMorphism.adjoint`, and the two `axis_marginal.py` overrides (the stored pair S9, S10, W2b). [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
- **D6, the fold** (SQ51 (1), M2). This is `adjoint_refusal(op, identification)`. The across offender is a synthesised attribute. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
  - For the kinds it recurses into (sum, word, dual, adjoint relative to the same identification), it reads the children through `_parts`, the ONE definition of a node's parts (A2, SQ44). There is no second `_adjoint_parts` (elegance S1; SQ59).
  - The three other `_parts` kinds (`InverseOperator`, `FusedAtom`, `TensorProductOperator`) are judged as atoms, each by its own row of the table. This is the prototype's recursion set, on which the 365 of 365 census was measured.
  - **Classes `_parts` does not open are atoms.** Over the structural walk, 22 classes hold a child operator; 6 are `_parts` kinds and 16 are not (for example `CoupledOperator`, `GreenOperator`, `FissionOperator`) `[M review]` `structure/p5b_kinds_O.log`. A further 47 leaf classes hold an operator-valued attribute (for example `RealizedSum.terms`) `[M review]` `elegance/e3_kinds.py`. Both folds judge all of them as atoms, which is correct for the exact test and for the across test (each has its own ends). The gap is pre-existing and not widened here. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
  - **Descent's inverse row dispatches on a member, not on `_parts`.** `InverseWrapMixin.descends_by_law(d)` is polymorphism over 5 mixin classes, of which `_parts` opens only `InverseOperator`; `_parts` is not consulted for it (elegance C2, structure C1).
- **D7, no `None` default** (elegance S2).
  - Every `relative_to` and `identification` parameter has the default `WHOLE`, never `None`. This covers the 5 signatures in `operator.py` and the two overrides in `axis_marginal.py`, whose `relative_to: Any = None` and function-scope import go away.
  - `[M]` `blast.py` (`blast_{proto,base}.log`; the structure check re-read it with `p3_ast.py`): `def adjoint` occurs 10 times in the prototype over `orpheus/`, `tests/` and `tools/`. 7 take `relative_to`. `[M]` `p_amend_{O,plain}.log` (this round, AST, planted control +1): 7 parameters named `relative_to` or `duality` in `orpheus/numerics/` have a `None` default or an `Any` annotation, 5 in `operator.py` and 2 in `axis_marginal.py`. `DualPairing.adjoint(op)` is a different verb. `DensePencil.adjoint(self)` (derivations) and `EndPattern.adjoint(self)` (the A0 harness) are nullary and are not operators. No test file overrides `adjoint` on an operator.
- **D8, the pairing.** `DualPairing(left, on).adjoint(op)` is `op.adjoint(LabelIdentification(on))`. In the prototype, `DualPairing.on` and `LabelDuality.on` hold one label set twice (elegance C2), so the pairing holds the identification, `DualPairing.identification`, and `on` becomes its read.
- **D9, the form actions.** `FunctionSpace.apply_form_on(x, labels)` and `apply_inverse_form_on(y, labels)` keep the prototype's argument order (the carrier first, the label set second, `space.py:382`, `:387`, the order of `apply_metric(x)` with one more argument): they act on the leading coordinates of the slots in `labels` (concrete, in `space.py`). `DirectSumSpace` acts summand by summand (`_act_held`, `direct_sum.py:297`, `:301`), and SA-6 needs this. `kernel_basis_on(labels)` is A5's.
- **D10, the one distributed adjoint (SQ42).** A sum whose terms are all canonical maps distributes: `(Σ c_i I).H = Σ c_i I.H`, read modulo the kernel (SQ50). `[M]` `p_g3a.py` on proto: of 80 composite inners whose `.H` builds, 78 give an `AdjointOperator` and 2 give an `OperatorSum` of `IdentityOperator`. The two are `diffusion.mesh.bc[Face(axis=0, sign=1)]` and `scalar_multiple`. They are gated by G3q.
  - **A syntactic choice of representative (elegance C1, accepted as ruled).** The class of the inner (all canonical, or mixed) chooses between two value paths, so the representative on a kernel coordinate depends on whether a non-canonical term is present. `[M]` `p_amend_{O,plain}.log` (this round), on `W = (4, 0, 1, 2)` with `x = (1, 2, 3, 4)`: `(2.5I + 3I).H` is an `OperatorSum` and reads `[5.5, 11, 16.5, 22]`, so `5.5·x_k = 11` on the kernel coordinate; `(2.5I + B).H` is an `AdjointOperator` and reads 0 there. The two are equal modulo the kernel, which SQ50 rules. The collapse trigger is a quotient type on singular metrics (W3); it is recorded beside the `W2b-tensor-law` boundary as `SCOPE-BOUNDARY[guard] quotient (W3)` at D10's branch.

### Departures from the prototype, each with the line that fails

| departure | where | gate or mutation |
|---|---|---|
| the two-arm type named `Identification`, the stamp `RieszPair` | D1, D2 | G3l (the concept row and head 69); G3f (`f.riesz_pair == WHOLE.at(V)`) |
| the legs built by their constructors, not by the value | D2 | G3p (AST over `orpheus/`: constructions only in `AdjointOperator`; a planted call in `identification.py` +1) |
| the stamp on the legs only, through `RieszLeg`; none on the dual, the inverse or the adjoint | D3, D4 | M3-9 (the fold's atom row stops reading the field: 8 existing rows and G3b red, run this round); refuted candidates 16 and 20 [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds] |
| the fold reads `_parts`; no `DistributesAdjoint`, no `_adjoint_parts`; `adjoint` on `LinearOperator`, D10 on `OperatorSum` | D5, D6 | AST rows in G3e: `_across_offender` calls `_parts`; no class `DistributesAdjoint` and no function `_adjoint_parts` exists in `operator.py` [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds] |
| `WHOLE` default, no `None` | D7 | AST row in G3e: 0 parameters named `relative_to` or `identification` with default `None` or annotation `Any` over `orpheus/numerics/` (the prototype reads 7: `blast.py` plus the grep of section D7) |
| the pairing holds the identification | D8 | G3g (SA-6) and an equality row: `DualPairing(V, on).identification == LabelIdentification(on)` |
| descent three-valued, T1 by law, the inverse law a member, the record a function | 6.4 | G4d (pin 32), G4e (0 applications), M5-3 and M5-7, and an AST row: no module-level `Counter` or `dict` named `DESCENT_*` in `operator.py` |

### The across fold, by node kind (A3) [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]

`across(atom, d)` means `atom.codomain == d.partner(atom.domain)`. "Stamped by d" means `isinstance(atom, RieszLeg)` and `atom.riesz_pair.identification == d`. The four recursing rows read their children through `_parts`; the last three rows are `_parts` kinds judged as atoms (D6). [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]

| node kind (`_parts`) | across offender (synthesised) | source [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds] |
|---|---|---|
| atom (a leaf, `CanonicalMap` excluded) | the atom itself iff `across(atom, d)` and not stamped by `d`; else none | SQ51 (1) [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds] |
| `CanonicalMap` (identity, zero), placed | none: canonical maps are never across (their codomain is their domain) | A2, SQ42 [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds] |
| `OperatorSum` | the first offender among its terms | `[M]` `m6_depth2.py`: `(2f).H` builds, `(2X).H` refused [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds] |
| `OperatorProduct` | the first offender among its factors | `[M]`: `((2f).H @ X).H` refused; `((f@I).H + f.H).H` builds [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds] |
| `_DualOperator` | the offender of its inner (`_parts`) | `[M]` `m6c_controls.py`: `X.dual().H` and `(2 X.dual()).H` refused [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds] |
| `AdjointOperator` relative to the same `d` | the offender of its inner (`_parts`); the adjoint itself carries no stamp (`m6_depth2.py`: stamp False on `(2f).H`) | `[M]`: `(2(2f).H).H` builds, because the inner `2f` has no offender [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds] |
| `AdjointOperator` relative to another `d'` | the node itself (an atom for `d`) | `[M]`: `f.adjoint(L).H`, `(2f).adjoint(L).H`, `X.adjoint(L).H` refused |
| `InverseOperator` (any `InverseWrapMixin`) | treated as an atom: the node itself iff `across(inv, d)`; it carries no stamp (D4) | `[R]`; no inverse of a leg is constructible (`p_invstamp.py`), so no admitted across inverse exists [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds] |
| any class `_parts` does not open (16 child-holding classes, 47 leaf classes with an operator attribute) | an atom | D6 |
| `FusedAtom` | treated as an atom | `[R]`; the prototype does not walk the expansion. Walking it is W2b's with the tensor law |
| `TensorProductOperator` | treated as an atom | SQ18: the tensor law is W2b's. Tagged `SCOPE-BOUNDARY[guard] W2b-tensor-law` at the fold's row |

### Gates

Every gate runs under `python -O` and plain Python. The new files are `tests/gates/numerics/test_one_adjoint.py` and, for the rows that read A0's population, `tests/gates/tools/test_one_adjoint_census.py` (G3l).

- **G3a, the census: the adjoint of a composite is one value at its ends** (SQ57: no 64 eps, no self-comparison). Three parts: a type gate, a value gate against an independent oracle, and an acceptance measurement.
  - *The type gate (exact).* Over A0's 520 structural instances, the `.H` of every inner that is a sum or a word is an `AdjointOperator`, except the sums of canonical maps (D10). `[M]` `p_g3a.py` on proto: composite inners give `AdjointOperator` 78 (27 words, 51 sums) and `OperatorSum` 2 (D10). The gate prints the drop breakdown and asserts it: population 3098 instances, 520 structural; drops `.H` domain None 33, `.H` refused 40, `apply` raised `ValueError` 64, `TypeError` 14, `AttributeError` 4 (the census's own spelling, `p_census.py`; the in-process probe `p_g3a.py` reaches the same 4 rows through another member and reads `RuntimeError`, so the gate names `AttributeError`, from the instrument it ports). First red: `tree_9766`, design (a): 80 of 80 composite inners give a distributed `OperatorSum` (53) or `OperatorProduct` (27) `[M]` `p_g3a_9766_O.log`.
  - *The value gate (an independent numpy oracle; SQ58, SQ59).* For each `AdjointOperator` row whose ends carry a diagonal metric: the dense matrix `M` of the inner is assembled column by column from `inner.apply` on unit members, the metric diagonals `g_V` and `g_W` are read from `metric_diagonal()`, and `y_oracle = diag(g_V)^+ M^T diag(g_W) x` is computed in numpy, `x` seeded by `crc32` of the instance path. No `apply_transpose`, no `apply_metric` and no leg enters the oracle; it shares with the value under test only the inner's forward `apply`.
    - *The bound, derived from the arithmetic (SQ59).* `max|y − y_oracle| ≤ max(n, m) · eps · max_i S_i`, with `S = |G_V^+| |M^T| |G_W| |x|` taken componentwise (`n`, `m` the coordinate counts of the two ends). This is the standard forward-error bound of the product, `γ_k ≈ k · eps` times the product of the absolute values: it scales with the legs and the operand, not with the result, so a row with cancellation (`|y_oracle| ≪ S`) keeps its correct scale. The simpler `max(n, m) · eps · max|y_oracle|` of draft 2 is never looser than it (`S_i ≥ |y_oracle,i|`) and is withdrawn: it would redden a correct row with cancellation.
    - *The population, pinned (SQ59).* The gate asserts 213 compared rows and the drop breakdown, so that a mutation moving rows into the drops reddens it: of the 520 structural instances, `.H` not an `AdjointOperator` 55, `.H` refused 40, no diagonal metric 3, and 209 whose unit members cannot be minted or applied (`TypeError` 54, `IndexError` 50, `AttributeError` 38, `NotInCoordinateSpace` 25, `RuntimeError` 22, `ValueError` 20). The gate mints members exactly as `p_g3a_oracle.py` does; its drop causes are the probe's, and widening the minting (to reach the census's 365) is a later re-pin, not a builder's choice.
    - `[M]` `p_g3a_oracle_r3_{O,plain}.log` (this round, identical): 213 compared, 50 with a composite inner (47 `OperatorSum`, 3 `OperatorProduct`); 49 bitwise; the largest ratio to the derived bound is 0.493 (`homog.loss`, n = m = 2); 0 of 213 exceed it. 25 rows have an oracle output of exactly 0 (S = 0), and their deviation is 0.0. On the other 188 rows `S ≥ max|y_oracle|`, and the largest `S / max|y_oracle|` is 7.91.
    - *What would break it.* An operator whose `apply` sums in an order whose error exceeds `k · eps` per term (a compensated or a blocked reduction is inside it; an iterative or approximate inner, a Krylov or truncated series, is not), or an oracle whose `M` is itself inexact (an inner whose forward apply is approximate). None is among the 213.
    - *Teeth: M3-12* (the whole arm's `raise_` applies the metric instead of its pseudo-inverse), run to completion against the gate as now written `[M]` `p_g3a_oracle_mut_r3_{O,plain}.log` (this round, identical): the pin reads 140 compared, not 213 (73 rows move into the drops as `ValueError`, 20 → 93), so the gate is red on the population; and 133 of the 140 rows exceed the derived bound (largest ratio 9.2e15). The gate prints `RED` on both clauses. The 7 rows that stay within the bound are `[R]` unit-metric rows (`G = G^+` there); their classes were not printed.
  - *What the value holds.* `apply` composes `lower`, `_DualOperator(inner)` and `raise_` (2.3, "Which object the value holds"). The in-process composition `RieszLowerOperator(ι(V*)) @ inner.dual() @ RieszRaiseOperator(ι(W*))` is NOT a gate: it re-normalises 6 of 51 sum inners into another word (`[M review]` `structure/p5_kinds_O.log`) and differs from the value by up to 5.6e-17 on 4 rows (L7 in floats), and with `_DualOperator(inner)` in its place it is the body of `apply` (343 of 343 bitwise over six readings, `[M review]` `structure/p2_H_*.log`). No process state enters (the same 343 of 343).
  - *The acceptance measurement (bitwise, across trees; SQ57).* Run once at build and once at verify, and recorded in the plan's "As built". The instrument becomes a tracked file of A3, `tools/ontology/w2_adjoint_census.py` (the merge of `p_census.py` and `p_compare.py`), run on the A3 tip and on `git archive f4970cfb2`. It must read 365 of 365 bitwise, 0 newly refused, 0 newly built, 0 shape moves, and exactly 30 type moves `MissingAdjoint` → `Unbound`: `RankOneOperator` 9, `TensorProductOperator` 8, `DiagonalOperator` 8, `RadialCharacteristicReconstruction` 4, `PointwiseOperator` 1.
    - `[M]` `p_compare.py` at the prototype: exactly that reading. The structure check re-measured it (`[M review]` `structure/compare_O.log`).
    - First red: `tree_9766`, with 108 of 520 type moves and 332 of 365 bitwise (max relative deviation 1.11e-15) `[M]` `p_compare.py p_census_base_O.pkl p_census_9766_O.pkl`.
    - Bitwise is meaningful here because both trees run on one machine and in the same arithmetic order. It is not a CI gate, because a stored census would carry a platform dependence.
- **G3b, depth-2 composites over a leg.**
  - *Asserts.* `(2f).H`, `(2(2f).H).H`, `((f+f').H @ I).H`, `(2f).H.dual().H` and `((f@I).H + f.H).H` build as `AdjointOperator` with `posed` True. `(2f).H` has domain `V*` and codomain `V`, and its value equals the numpy `G^+(2G)^T G^+` modulo the kernel to `64 eps` relative to the oracle's max norm. The controls `(2X).H` and `((2f).H @ X).H` are refused `AcrossPairing`. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
  - *Readings.* `[M]` `m6_depth2.py`: 5 of 5 build and 2 of 2 controls are refused. `[M]` `p_mine.py` (3): the value deviates 0.0.
  - *Modulo the kernel* because the comparison is against the hand law on the legs, whose `G^+ G` is `P` (L4), not because of L1, which is exact as values (structure S6).
  - *First red.* Import-only at A2 (`AcrossPairing` does not exist), and mutation M3-1. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
- **G3c, the 0.35 witness.**
  - *Asserts.* `(A_leak @ C).H`, where C carries the range of `A_leak^T G` off the middle kernel, equals the value at the ends `G^+ (A_leak C)^T G` modulo the kernel to `64 eps` relative to the oracle's max norm, and differs from the distributed law by 0.35.
  - *Readings.* `[M]` `p_mine.py` (2): the prototype deviates 0.00 from the ends and 0.3500 from the law. `[M]` `p_witness.py`: `A_leak @ C` deviates 0.00 by all three routes.
  - *First red.* `tree_9766`, the admitted route: an `OperatorProduct` deviating 3.50e-1 `[M]` `p_witness_9766_O.log`.
  - *Note.* This row needs no descent. In A3, `A_leak @ C` builds by the across fold alone; in A5 it is decided by the exact test on the whole, and it descends. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
- **G3d, `(2.5 I + B).H` on the kernel coordinate.**
  - *Asserts.* The result's kernel coordinate (index 1) is exactly 0.0: the first leg `G^+` writes exact zeros on kernel rows, so the check is bitwise. The value equals the hand law `2.5x + Bx` on the live block to `64 eps` relative to the hand law's max norm, modulo the kernel by L4.
  - *Readings.* `[M]` `m7_kernel_coord.py`: `[7.7857, 0, 31.9286, 25.7857]`. The hand law gives `[6.0714, 5, 22.2143, 30.2857]`, and the dense spelling dependence is 8.9e-16 modulo the kernel.
  - *First red.* Mutation M3-3 (the identity term of a MIXED sum distributed as `I.H = I`, extending D10 beyond sums of canonical maps only): the kernel coordinate reads 5 `[M]` `m7_kernel_coord.py` (the SQ42 pin `(2.5 I).H + B`). The A2 base also reads 0, so the row is a mutation guard and not a flip.
- **G3e, the one door (elegance M2; SQ59: only what exists in A3).**
  - *Asserts, behaviour.* For an across `X`, all three doors refuse with `AcrossPairing` and the same message: `posed(X)` is False, `X.H` raises, and `AdjointOperator(X)` raises. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
  - *Asserts, AST over `orpheus/numerics/operator.py`.*
    - `posed` returns `adjoint_refusal(...) is None`.
    - `AdjointOperator.__init__` raises `adjoint_refusal(...)`.
    - `LinearOperator.adjoint` constructs `AdjointOperator`, and `OperatorSum.adjoint` calls either `LinearOperator.adjoint` or the terms' `adjoint` (D5).
    - **The caller list, re-derived from D5.** `adjoint_refusal` is called by exactly 2 functions, `posed` (the predicate) and `AdjointOperator.__init__` (the one raising site); it is the one caller SQ59 names, because every `.H` and `.adjoint(d)` that is not a stored-object override reaches the fold through that constructor.
    - **No third predicate.** `Unbound(` is instantiated only in `_unbound_refusal`, and `AcrossPairing(` only in `adjoint_refusal` (the prototype builds it inline there, `operator.py:1456`; no `_across_refusal` helper is built). [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
    - No class `DistributesAdjoint`, no function `_adjoint_parts` (D5, SQ59); `_across_offender` reads `_parts`. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
    - 0 parameters named `relative_to` or `identification` in `orpheus/numerics/` with default `None` or annotation `Any` (prototype: 7, `p_amend_*`).
    - Controls: a planted `raise AcrossPairing(...)` in another function, a planted call of `adjoint_refusal` in another function, a planted `def _adjoint_parts` and a planted `relative_to: Any = None` each count +1. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
  - *The A5 arm, a strict-xfail row in A3* (reason "A5: descent"): `NotDescending(` is instantiated only in `_descent_refusal`, which only `adjoint_refusal` calls. It xfails in A3 because neither symbol exists (an `ImportError`/lookup failure is the expected failure); A5 removes the marker.
  - This replaces the old G3g "posed iff `.H` builds", which elegance S4 found to be a tautology once `posed` reads the fold.
  - *First red.* Mutation M3-4 (the constructor skips the fold: probe red and 30 existing rows red `[M review]`). History: tip `b5e972f93`, where the direct constructor built an across operator `[M report_c]`. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
- **G3f, the leg stamp (D3, D4).**
  - *Asserts.* A leg built from `ι` is a `RieszLeg` with `riesz_pair == ι`, and its `.H` and `(2f).H` build (the stamp is read: this is the clause M3-9 reddens); `RieszLowerOperator(V).riesz_pair == WHOLE.at(V)` on the route; `_DualOperator`, `InverseOperator` and `AdjointOperator` have no attribute `riesz_pair` (`hasattr` False). A planted generic `V → V*` operator is not a `RieszLeg` and is refused `AcrossPairing`. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
  - *Readings.* `[M]` `p_invstamp.py`, in the prototype's names: a leg's stamp equals `Identification(V, WHOLE)`. The prototype stamps the dual too, which this row refuses (D4).
  - *First red.* Import-only (`RieszPair` and `RieszLeg` do not exist at A2), and on the prototype the `hasattr` clause (its `_DualOperator` has the property). Teeth: mutation M3-9. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
- **G3g, SA-6 ×3 and NM-3 flip.**
  - *Asserts.* `tests/gates/sn/test_true_ends_step_a.py::test_sa6_pairing_adjoint_is_angular_legs_only` ×3 and `tests/gates/numerics/test_true_ends_member_seam.py::test_nm3_hilbert_adjoint_refuses_across_sides` pass with their markers removed (DW-A6). [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
  - *Readings.* `[M]` proto: SA-6 6 passed under `-k sa6` (3 rows and their 3 record rows). `test_true_ends_member_seam.py`: 3 passed and 2 xfailed (NM-2), with NM-3 passing.
  - *First red.* The strict xfails at A2.
- **G3h, `test_dual_metric.py` 84 of 84** (DW-A8). The fixture edit of `singular_to_dense` is A5's (it exists for descent, SQ51 (2)). In A3 the file is unchanged and must stay 84 of 84. `[M]` `g3h_nodesc_A2file_{O,plain}.log`: the A2 file on the A3 shape (`tree_nodesc`) gives 84 passed in both interpreters. `[M]` proto, with the A5 fixture: 104 passed and 2 xfailed over `test_dual_metric.py` (84), `test_riesz_legs.py` (17) and `test_true_ends_member_seam.py` (5).
- **G3i, the strict xfail rows A3 leaves.**
  - Step A: SA-5 25 collected (24 strict xfail and 1 skipped, `[sphere_dd-FissionOperator]`, "FissionOperator is not on sphere_dd's pencil"), SA-7 2, SA-8 1, SA-8b 1, NM-2 2. `[M]` this round, `pytest --collect-only` and `-k sa5 -rs` on `tests/gates/sn/test_true_ends_step_a.py`: 25 collected, 24 xfailed and 1 skipped, the same on the A2 tree and on proto, under `-O` and plain. The plan's 25 is right; draft 1's "24, the plan's 25 is stale" was wrong (structure S1).
  - The port's descent rows: `test_shortcut_prediction.py` lands in A3 with 27 rows strict xfail, reason "A5: descent". 24 are refusal rows (`test_d1` 15, `test_d2` 2, `test_g2` 6, `test_p1` 1) and 3 are activation-count rows (`test_e2` 3: the predicate applies `A` at least once on a degenerate domain). The other 65 pass in A3.
  - `[M]` `port_base_{O,plain}.log`: the ported file run on the A2 tree gives 27 failed and 65 passed. 24 of the 27 fail "DID NOT RAISE MissingAdjoint", and 3 fail "applied A 0 times" (e2).
  - `[M]` `keys.sh` on `tree_nodesc` gives the same 27, so the A3 shape does not move them.
- **G3j, the record line re-pinned in A3.**
  - `tests/gates/tools/test_w2_donewhen.py::test_the_record_lines_are_the_recorded_counts` is re-pinned. `[M]` `pins_nodesc_{O,plain}.log`: on the A3 shape it is the one red of 126 collected (1 failed, 120 passed, 5 xfailed). On proto the same two files collect 119 (7 failed, 112 passed): the 5 strict xfails of G0f's leaking rows and 2 more rows leave the parametrisation when the rows are refused. The 7-row difference is `[M]` as counts and not decomposed further.
  - The three lines that move, `[M]` `diff donewhen_base.log donewhen_nodesc.log`:
    - `REC-depth`: 408 → 450;
    - `REC-refused`: `H MissingAdjoint 40` → `H MissingAdjoint 10, H Unbound 30`;
    - `REC-class`: `RieszLowerOperator` 110 → 120 off the square and `RieszRaiseOperator` 120 → 110 (elegance C1: the legs exchange their off-square counts, because the leg classes now name `ι(V*)`'s legs at each end).
  - *First red.* The A3 tree itself.
- **G3k, DW-A7 re-posed.** [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
  - *The problem.* The row prints "the adjoint builds on every one of them, no refusal exists" on both the A2 and the prototype trees `[M]` `donewhen_{base,proto}.log`, so it cannot turn.
  - *Asserts.* `scan_a7` plants an unstamped across operator and reads its refusal type (`AcrossPairing`). This needs one edit of `tests/_harness/operator_ends.py`: `across_pairing` today swallows every exception (`except Exception: continue`, line 1529 at the prototype, the same at `f4970cfb2`) and returns `h_built` only; it gains `refused_by`, a `Counter` of the refusal class names, and the bare `except Exception` narrows to `except MissingAdjoint` (any other exception propagates). The row lists the 850 leg instances (425 `RieszLowerOperator` and 425 `RieszRaiseOperator`) as stamped and admitted (`refused_by` empty), and the planted one as refused `AcrossPairing`. `[M]` `p_amend_{O,plain}.log`: `across_pairing` reads `n` 850 and `h_built` 850, 425 per leg class. So `operator_ends.py` is in A3's files (and `test_operator_ends.py` if it pins the reader's keys: the builder runs it). [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
  - *First red.* A2 (the planted operator builds).
- **G3l, the concept ledger.**
  - `EXPECTED_CONCEPTS`: 91 → 92. The head pin `len(heads) == 68` becomes 69 (`tests/gates/test_concept_table.py:36,190` at `f4970cfb2`; the plan's 6H "67 to 68" is stale after A2).
  - **The class walk.** `tests/gates/test_concept_table_page.py:272` pins `len(walked) == 705` (every class of `orpheus/` outside `derivations/`). A3 adds 7 classes: `Identification`, `WholeIdentification`, `LabelIdentification`, `RieszPair` (`identification.py`), and `RieszLeg`, `Unbound`, `AcrossPairing` (`operator.py`); so 705 → 712, with a comment clause. A5 adds `NotDescending` and `Descent`: 712 → 714. Each new class carries its `# concept: … | role: … | kind: …` declaration (the page raises `PageError: … has no parsable declaration` otherwise): `[M]` `concept_proto_O.log`, the two concept files on the prototype read 32 failed, 49 passed, every failure that `PageError` on `DistributesAdjoint` (the prototype maintained no ledger). The prototype's class delta is +8 `[M]` `p_classdiff.log` (`AcrossPairing`, `DistributesAdjoint`, `Identification`, `NotDescending`, `Unbound`, `Duality`, `LabelDuality`, `WholeDuality`); the spec's differs by the rename, `RieszLeg` and `RieszPair` added, `DistributesAdjoint` not built, and `NotDescending` moved to A5. No new concrete operator class, so A0's `CLASS_LEDGER` is unchanged `[R]` (`RieszLeg` is an abstract base; the builder runs `test_operator_ends.py`). [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
  - `test_concept_order.py`: `("identification",)` is inserted between `("space",)` and `("pairing",)`. The control is that `identification` importing `operator` reddens the order gate.
  - Concept row: `identification`, kind `element`, phase `structure`, layer `numerics`, wave `W2`, ruling `O23`. Theory: `ref:operator-adjoint-composites`, `eq:composite-adjoint-at-the-ends`. The `adjoint` row's theory list gains the same two.
  - **Two homes.** The rows that read A0's population (`build_population()`, about 13 s in `p_g3a_oracle.py`, built from SN, diffusion and other method objects) cannot sit in the layered `tests/gates/numerics/`: A0 moved `test_operator_ends.py` out of it for that reason (the `N_PATHS` comment at `f4970cfb2`) into `tests/gates/tools/` and the `generators` list. So G3a (type and value gates) and G4d live in a new `tests/gates/tools/test_one_adjoint_census.py` (`generators` list), and the population-free rows (G3b to G3g, G3m to G3q, G4b, G4c, G4e to G4q) in `tests/gates/numerics/test_one_adjoint.py` (`space_algebra` list). The port `test_shortcut_prediction.py` imports only `orpheus.numerics` and `tests.gates` helpers (read at the prototype) and joins `space_algebra`.
  - `[M]` `git show f4970cfb2:tests/gates/tools/test_gate_lists.py` and the two list files: `SIZES` `generators` 19 → 20 and `space_algebra` 170 → 172, `N_PATHS` 200 → 203, with the comment on line 29 extended by "+ 3 of W2a's A3 (test_one_adjoint.py, test_shortcut_prediction.py, test_one_adjoint_census.py)". A5 adds no gate file (its rows join the two A3 files).
- **G3m, the twin arms are pinned distinct, with the same legs.** On an all-formed space and on the formless-slot space, the `lower` and `raise_` actions of `WHOLE` and of `LabelIdentification(formed labels)` are bitwise equal, and the kernel bases are equal; the partners differ (`ALL.partner == WHOLE.partner` False), and `ALL != WHOLE`. `[M]` `p_mine.py` (1). This makes a collapse a decision. The refusal of the label arm on a formless slot is NOT pinned here: it belongs to `FunctionSpace.riesz` and goes to W3 (2.3; SQ57).
- **G3n, two object laws are pinned False.** `(2A+B).H == 2A.H + B.H` and `(2f).H == 2 f.H` are both False as objects and equal modulo the kernel as values. The first red is mutation M3-2 (distribution makes them True).
- **G3o, relative-to is in the key.**
  - `A.adjoint(L) == A.H` is False and their ends differ, while their values differ by 0.0 on the formed slots. `[M]` `m8_twin.py`.
  - `X.adjoint(L).H` is refused `AcrossPairing`, and `S.H.H is S` is True. `[M]` `m6c_controls.py`, `m6_depth2.py`. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
  - First red: mutations M3-6 and M3-7.
- **G3p, where legs are built (SQ57).** Two rows, both AST (`p_legcalls.py` is the instrument; it reads source only).
  - *The gate, over `orpheus/`.* `RieszLowerOperator(` and `RieszRaiseOperator(` are constructed only inside `AdjointOperator` (2 sites), and 0 constructions in `orpheus/` pass a space. This is the re-posed form of the cross-method row `test_each_leg_is_constructed_once_inside_the_adjoint`, which already scans `orpheus/` only. `[M]` `p_legcalls_{proto,base}_{O,plain}.log` (this round): the prototype has its 2 `orpheus/` constructions inside `Identification.lower` and `.raise_` (D2 moves them into `AdjointOperator`); the A2 tip has them inside `AdjointOperator.__init__`. Control: a planted call in another class counts +1 (asserted in the probe).
  - *The ratchet, over `tests/` and `tools/`.* The count of space-form constructions may only fall; it is 47 in 11 files today (D3). The discriminator is syntactic: a construction is stamp-form iff its one argument is a call of `.at(...)` (`RieszLowerOperator(WHOLE.at(V))`), and space-form otherwise. New code, `test_one_adjoint.py` included, writes the stamp form, so the ratchet does not rise when A3 lands. `[M]`: today 0 of 47 test constructions are stamp-form (the probe prints each argument; every one is a space expression). The row's pinned literal is 47, and it retires in W2b at 0 (SQ24's debt).
- **G3q, the one distributed adjoint (D10, SQ42).** The `.H` of a sum of canonical maps is the sum of their adjoints: the two census rows `diffusion.mesh.bc[Face(axis=0, sign=1)]` and `scalar_multiple` give an `OperatorSum` of `IdentityOperator` `[M]` `p_g3a.py`. The value equals the `AdjointOperator` spelling modulo the kernel, and on the kernel coordinate `(2.5I + 3I).H` reads `5.5·x_k` where `(2.5I + B).H` reads 0 (D10, `p_amend`). First red: mutation M3-10; the existing `test_canonical_maps.py` rows g2v and g2x ×2 also redden `[M review]` `elegance/keys_mut_M3-10_O.log`.

### Mutations (A3; the reviewer runs each and records the red)

The status column says where the red was read: "this round" is a run of this draft (both interpreters); "[M review]" names the reviewer's log, run on the prototype; "[R]" is not yet run. A probe stands for its gate until `test_one_adjoint.py` exists.

| # | mutation | gate expected red | status |
|---|---|---|---|
| M3-1 | the across fold reads stamps at atoms only (sums and words are treated as atoms) | G3b (`(2f).H` refused) | [M review] probe red 5 of 5 (`elegance/mut_M3-1_*`); 0 existing rows [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds] |
| M3-2 | `AdjointOperator` distributes over sums and words (design (a)) | G3a type gate (80 of 80 composite inners distributed `[M]` `p_g3a_9766_O.log`), G3c (0.35), G3n | the design (a) tip stands for the mutant (`tree_9766`) |
| M3-3 | the identity term of a mixed sum distributes as `I.H = I` | G3d (kernel coordinate 5) | `[M]` `m7_kernel_coord.py` (the SQ42 pin) |
| M3-4 | `AdjointOperator.__init__` skips the fold | G3e | [M review] probe red, 30 existing rows red |
| M3-5 | `posed` reads only `is_metric_free_adjoint` and the ends (the A2 predicate) | G3e (posed True on an across X) | [M review] probe red; the existing `test_P2` red is confounded (an AST read of `posed`'s source) [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds] |
| M3-6 | the key omits `relative_to` | G3o (`A.adjoint(L) == A.H` True) | [M review] probe red |
| M3-7 | `AdjointOperator.adjoint(d')` returns the inner for any `d'` | G3o (`f.adjoint(L).H` builds) | [M review] probe red |
| M3-8 | `LabelIdentification(all labels)` normalised to `WHOLE` | G3m | [R] |
| M3-9 | re-aimed (SQ57): the fold's atom row stops reading the leg's field (every stamp read as absent) | G3b (5 of 5 depth-2 composites refused `AcrossPairing`), G3f's "builds" clause (`(2f).H` refused in `m6_legstamp_*`), and 8 existing rows | this round: `legstamp_plugin.py`; `m6_legstamp_{O,plain}.log` (all 6 composites refused); `mut_M3-9_legstamp_{O,plain}.log`: 8 failed, 113 passed, 2 xfailed over `test_dual_metric.py`, `test_riesz_legs.py`, `test_true_ends_member_seam.py` and `w1/test_riesz_legs_under_the_refusal.py` (`test_L3` ×3, `test_P1`, `test_H1` ×3, `test_H2`) [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds] |
| M3-10 | D10 removed: a sum of canonical maps goes to `AdjointOperator` | G3q; existing `test_canonical_maps.py` g2v, g2x ×2 | [M review] `elegance/keys_mut_M3-10_O.log` |
| M3-11 | a leg is constructed in `pairing.py` | G3p (the `orpheus/` row) | the probe's planted control (+1) |
| M3-12 | the whole arm's `raise_` applies the metric, not its pseudo-inverse | G3a value gate (133 of 140 rows red) | this round: `p_g3a_oracle_mut_{O,plain}.log` |

Draft 1's M3-9 (the dual wrapper's stamp set to `None`) is dropped: it reddens nothing, `[M]` `dualstamp_{O,plain}.log` (D4), and its named reds were carried from the prototype's `DROP_WRAPPER` plug of an earlier design. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]

### Files

- **Production.**
  - `orpheus/numerics/identification.py` (new: `Identification` with its two arms, and `RieszPair`).
  - `orpheus/numerics/operator.py`: `RieszLeg` and the two legs, `AdjointOperator`, `adjoint_refusal` and `_unbound_refusal`, `posed`, and the parameter `relative_to` on `LinearOperator.adjoint`, `OperatorSum.adjoint` and the other overrides (D5, D7); no mixin is ported.
  - `orpheus/numerics/pairing.py` (`DualPairing.identification`, `DualPairing.adjoint`; the prototype's `Duality` family leaves this file).
  - `orpheus/numerics/space.py` and `orpheus/numerics/direct_sum.py` (`apply_form_on`, `apply_inverse_form_on`, `_act_held`).
  - `orpheus/numerics/axis_marginal.py` (the two `adjoint(relative_to = WHOLE)`).
  - `orpheus/numerics/__init__.py` if it exports.
- **Tests.**
  - `tests/gates/numerics/test_one_adjoint.py` and `tests/gates/tools/test_one_adjoint_census.py` (new; G3l).
  - `tests/gates/numerics/test_shortcut_prediction.py` (new: the 92-row port, 27 rows strict xfail).
  - `tests/gates/sn/test_true_ends_step_a.py` (3 SA-6 markers) and `tests/gates/numerics/test_true_ends_member_seam.py` (NM-3 marker).
  - `tests/gates/cross_method/w1/test_riesz_legs_under_the_refusal.py` (2 AST rows re-posed).
  - `tests/gates/numerics/test_concept_order.py`, `tests/gates/test_concept_table.py` (lines 36 and 190 only) and `tests/gates/test_concept_table_page.py` (line 272).
  - `tests/_harness/operator_ends.py` (`across_pairing`, G3k). [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
  - `tests/gates/tools/test_w2_donewhen.py` and `tools/ontology/w2_donewhen.py` (G3j, G3k, DW-A6 and DW-A8 measured).
  - `tools/ontology/w2_adjoint_census.py` (new: G3a's acceptance instrument, the tracked merge of `p_census.py` and `p_compare.py`).
  - `tools/ci/gate_lists/space_algebra.txt` and `tests/gates/tools/test_gate_lists.py`.
- **Docs.**
  - `docs/theory/foundations/operator_adjoint.rst`: the `implements` text of `composite-adjoint-at-the-ends` still names `RieszRaiseOperator(inner.domain)` and `RieszLowerOperator(inner.codomain)`, and is re-spelled to the identification legs and `relative_to`; "Why not distribute" gains the 0.35 witness.
  - `docs/theory/foundations/spaces.rst` (U9: prose merge).
  - The concept ledger files.
- **The sets.** `[M]` `p_sets_redraft.py` against `check/c3_sets.json`; the control `orpheus/sn/problem.py` is in U9 (True). Every production and test file above is in neither U9 nor U10, except:
  - `tests/gates/test_concept_table.py` (U9);
  - `spaces.rst` (U9);
  - the four `docs/architecture/concept_*` files (U9 and U10).

  These are ledger and prose files, edited under section 9's per-unit ledger rule. Section 9 admits the U9 file `test_concept_table.py`: SQ14 and SQ27 make its two pinned lines (36, `EXPECTED_CONCEPTS`, and 190, `len(heads)`) ledger content that a unit moving a head edits on its own line, and no other line (`ontology_w2a_spec.md` 2.x rows SQ14, SQ27 and section 9's A2 row, which edited the same two lines). A3 edits those two lines only. `test_concept_table_page.py` is not in U9 or U10 (A1 edited it, section 9).
- **Reconciled with the prototype.** `git diff --name-only f4970cfb2..70764724a` lists 11 files. A3 takes 9 of them: all except `test_dual_metric.py` and `w1/test_closed_on_two_arms.py`, which are A5's. Three of the 9 carry hunks of both units, split by symbol:
  - `operator.py`: A3 takes the legs, `RieszLeg`, `AdjointOperator` (with the unconditional swap and the unconditional involution), the fold with `Unbound` and `AcrossPairing`, `posed`, `adjoint` on `LinearOperator`, `OperatorSum.adjoint` (D10), `DualPairing`'s use; it does not take `DistributesAdjoint`. A5 takes `Descent`, `_descends` and its probe (`_CANNOT_PROBE`, `_apply_to`, `_coordinates`, collapsed into `_probe`), `NotDescending` and `_descent_refusal`, `InverseWrapMixin.descends_by_law`, the refusal of `.inverse()` where descent is not proven, and the condition on the involution. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
  - `space.py` and `direct_sum.py`: A3 takes `apply_form_on`, `apply_inverse_form_on` and `_act_held`; A5 takes `kernel_basis_on`.
  - The prototype's `pairing.py` hunk (the `Duality` family) moves to `identification.py` in A3. A3's partial `test_shortcut_prediction.py` carries the 27 markers. Every other file above is a specification addition with its gate named: `identification.py` (D1, D2), `test_one_adjoint.py`, the concept files (G3l), the done-when files (G3j, G3k), the gate lists, the docs, `tests/_harness/operator_ends.py` (G3k) and `tests/gates/test_concept_table_page.py` (G3l).

### What A3 leaves for A5

- the 27 port rows (strict xfail);
- 6 of the 7 pinned records, at the A2 reading (`[M]` `pins_nodesc`: green on the A3 shape);
- DW-A9, DW-A10 and DW-A11;
- the leaking rows of G0f, still strict xfail;
- L5 and L3 remain unconditional in A3: a leaking `A` still has `A.H.H is A`, and `AdjointOperator.inverse()` takes the swap. This is the #705 defect, already known and pinned; A5 refuses the inverse where descent is not proven and conditions the involution (SQ58).

### Debts and tags added

- `ELEGANCE-DEBT[ends] W2b` on the two leg routes (SQ24). Its blocker population is 47 space-form constructions in 11 test files (D3), held by G3p's ratchet; it retires in W2b when the ratchet reads 0 (SQ57).
- `ELEGANCE-DEBT[guard] R11 (SQ51 (1))` on the across refusal (the prototype's tag at `operator.py:1455`, carried): the refusal is a policy at atoms, not a non-existence, and it retires when the kind question is ruled (W3) (elegance A3-S4). [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
- `SCOPE-BOUNDARY[guard] quotient (W3)` at D10's branch (elegance C1).
- `SCOPE-BOUNDARY[guard] W2b-tensor-law` at the fold's `TensorProductOperator` and `FusedAtom` rows. It retires with W2b's tensor law (SQ18).

**Not in this unit.** Descent, the inverse law, `kernel_basis_on`, the `CarrierSpec` boundary, and the kind question (W3).

---

## 6.4 A5 `descent` (wave 5; W2-U3, W2-U8, #705; SQ50, SQ51 (2), SQ56, SQ57), on the A3 tip

SQ57: this text is re-verified on the A3 tree after A3 merges; the readings below were taken on the prototype and on `tree_nodesc`.

**Outcome.**

- Descent is a three-valued value, `Descent = DESCENDS | LEAKS | UNDECIDED`, decided once per atom by the exact test and by law for composites.
- The fold gains the refusal `NotDescending`, on `LEAKS` only. `UNDECIDED` is admitted at the door, tagged at the one boundary site that produces it, and pinned by class; it takes no shortcut (SQ57, SQ58).
- `AdjointOperator.inverse()` returns the swap `inner.inverse().adjoint(d)` only on a proven `DESCENDS`; on `UNDECIDED` or `LEAKS` it is REFUSED by name, tagged `SCOPE-BOUNDARY[guard] quotient-inverse (W3)`: the inverse on the quotient is machinery not built (SQ58 O9).
- The involution `AdjointOperator.adjoint(d) is inner` fires only where descent is proven or the inner is metric-free; elsewhere the double adjoint is built by the formula, `AdjointOperator(A.H, d)`, whose value is `P_W A P_V` (SQ58 O10). A5 measures every production `.H.H` that changes and every value that moves (G4r); if any production value moves, it goes to the orchestrator before the unit merges.
- The inverse law is a member of the inverse: the forward's verdict with equal kernel dimensions, `LEAKS` by dimension where the inverse's domain kernel is the larger, the exact test otherwise.
- The probe applies an atom once per application (the two-try weld collapses into the boundary site).
- The port is 92 of 92, and the 6 pinned records are re-pinned.
- DW-A9, DW-A10 and DW-A11 turn.

**Depends on.** A3.

### The mathematics

`A : V → W` descends relative to `d` iff `P_W A (I − P_V) = 0` (with `P` the projectors of `d`'s kernels). The exact test applies `A` to each column `r` of `d.kernel_basis(V)` (unit max norm) and requires `|P_W A r|_∞ ≤ 64 eps · gain(A)`, where `gain(A) = |A g|_∞ / |g|_∞` is read on a Gaussian probe `g` (seed 705). The 64 eps is therefore RELATIVE to the operator's gain, not absolute. The bound is scale-invariant `[M]` `p_mut_scale_none_{O,plain}.log` (this round): the leaking fixture is refused and its descending control admitted at `s = 1, 1e-6, 1e-12, 1e-200, 1e12`. It is checked once per atom (SQ51 (2)) and memoised on the atom.

### The descent fold, by node kind

| node kind | verdict rule | applications (solves for an inverse) |
|---|---|---|
| a full-rank domain under `d` (empty kernel basis) | `DESCENDS` | 0 (`skipped_full_rank` 333 in the census) |
| a part or node with an end `None` | `DESCENDS` for descent (the prototype's `_descends` returns True there); the node is refused `Unbound` by the fold's first row before descent is read, so this row decides only a part inside a composite whose own ends are declared (structure C9: the faithful mutant M5-8f keeps it) | 0 |
| `is_metric_free_adjoint` | `DESCENDS` | 0 (3) |
| `CanonicalMap` | `DESCENDS` (L4) | 0 |
| `OperatorSum`, `OperatorProduct` | all parts `DESCENDS` → `DESCENDS`; any part `UNDECIDED` → `UNDECIDED`; otherwise (some part `LEAKS`) the exact test on the whole | law, or the exact test on the whole |
| `AdjointOperator` relative to `d` | `DESCENDS` (T1) | 0 |
| `AdjointOperator` relative to another `d'` | an atom for `d`: the exact test (its ends are `d'`'s partners, and T1 speaks of `d'`'s kernels) | k + 1 |
| an inverse (`InverseWrapMixin`; dispatched on the member, not on `_parts`) | `descends_by_law(d)`: with `dim N(dom) == dim N(cod)`, the forward's verdict (L6); with `dim N(dom) > dim N(cod)`, `LEAKS` by L6; with `dim N(dom) < dim N(cod)`, the exact test on the inverse | 0 by law; k + 1 applications and k + 1 solves by the exact test |
| `_DualOperator` | the exact test (an atom) | k + 1 |
| atom | the exact test; a probe that raises one of `_CANNOT_PROBE = (TypeError, ValueError, AttributeError, RuntimeError)` → `UNDECIDED` at the one boundary site; any other exception propagates (M3) | k + 1 at most, one apply each |
| `TensorProductOperator`, `FusedAtom`, and every class `_parts` does not open | an atom (W2b's tensor law) | k + 1 |

`k` is the kernel dimension of the domain under `d`; the `+ 1` is the gain probe.

**One boundary site, one apply per application (elegance A5-S3, structure C2).** The prototype catches `_CANNOT_PROBE` at three sites: `_apply_to` (which applies to bare coordinates, catches, and retries on a typed member), `_coordinates`, and `_descends`. On a carrier that refuses coordinates only after it has computed, every application is paid twice: on `cyl_degenerate` the exact test on the sweep is 9 applications and 18 solves `[M review]` `structure/p1b_ad96_O.log`, `elegance/e7_ad96_O.log`. A5 collapses the three catches into one function, `_probe(op, space, coordinates)`, tagged `SCOPE-BOUNDARY[guard] CarrierSpec (W3)`, which mints the input once in the form the domain's carrier takes (a typed member where the space mints one, coordinates otherwise) and applies once; `UNDECIDED` is produced there and nowhere else. `[R]` until G4q runs: the one-form choice is the prototype's second try made first, and whether every one of the 53 decided singular-domain objects takes the typed member is the builder's first measurement.

The prototype differs from this table in three places, each `[R]` until its gate runs on the A5 tip:

- **The verdict is three-valued.** The prototype's `_descends` returns a bool and counts undecided atoms in a module global; the swap and the involution read nothing, so an undecided atom takes both shortcuts (A5-M1, SQ58).
- **T1 is decided by law.** In the prototype, 9 `AdjointOperator` objects were undecided (`p_undecidable.py`).
- **The inverse law is a member** on `InverseWrapMixin`, not an `isinstance` branch in `_descends` (SQ56), and it decides the `LEAKS`-by-dimension half without a solve.
- **One probe site** instead of three catches (above).

The undecided record is a function, `undecided_atoms(population) -> Counter[class]`, not the module-global counters `DESCENT_APPLICATIONS` and `DESCENT_UNDECIDABLE` (elegance S3). Counters used for instrumentation are a test spy.

### Gates

- **G4a, the port: 92 of 92 green** in both interpreters. The 27 strict-xfail markers of A3 come off. First red: 27 of 92 on A3, with the other 65 controls green (`[M]` `port_base_*.log`, `keys.sh` `tree_nodesc`).
- **G4b, the inverse-law solve count** (the Mode-11 sentinel, report_c's gate4b re-posed). Its tree twin is the existing `tests/gates/sn/operators/test_inverse_adjoint_coherence.py::test_gate4_reverse_scan_executes_forward_solve_untouched[cyl_degenerate]` (structure S4, elegance A5-S1), which A5 lists and does not edit. It is a mutation guard, not a flip: `[M]` this round, the file reads 19 passed on the A2 tree and on proto, and 1 failed (that row), 18 passed on `tree_ad96`, under `-O` and plain. At A2 no descent test runs, so no solve happens; the row reddens only where descent runs without the law (`tree_ad96`, M5-3). SQ58 records the correction (SQ57's "red on the A2 tip" was the first prototype's tree).
  - *Asserts.* `.H` of an inverse over a descending forward performs 0 solves at construction. Apply performs 0 `solve` and 1 `solve_transpose`.
  - *Readings.* `[M]` `p_gate4b.py`: proto 0 at construction (descent tests 2, applications 9, `skipped_inverse_law` 1); `tree_ad96` 18.
  - *The census form.* `[M]` `p_inverse_law.py`, 392 random invertible maps on the singular fixture: the law equals the exact test on 392 of 392. 195 forwards descend and 195 inverses descend. There are 0 solves at the prototype, against 784 on `tree_ad96` (`p_inverse_law_ad96_O.log`; this confirms report_c's 784).
  - *First red.* `tree_ad96` (18 and 784), and mutation M5-3 (`[M review]` `elegance/mut_M5-3_*`: `gate4` red).
- **G4c, unequal kernel dimensions, on a planted pair (SQ57).**
  - *Asserts.* With `k_V ≠ k_W`, the equal-dimension law is not taken. Where the inverse's domain kernel is the larger, the inverse is `LEAKS` by L6 with 0 solves; otherwise the exact test decides, matching ground truth.
  - *Input.* A dense forward and its production `InverseOperator`, planted in the test (seed 705). No production object has unequal kernel dimensions: `[M]` `p_inv_census.py`, 0 of 75 inverse wrappers of A0's population (both ends declared) have a kernel at either end; the one singular inverse carrier in the tree, `cyl_degenerate`, has 8 = 8 (G4b). The gate says so in its docstring, and SQ56's "production object" is withdrawn for this case (SQ57).
  - *Readings.* `[M]` `p_unequal.py`, proto, seed 705:
    - forward `k = 2 → 1` (the inverse's domain kernel is the smaller): 100 maps; the verdict equals the truth on 100 of 100; the forward descends on 0 (L6: never) and the inverse on 50; 200 solves.
    - forward `k = 1 → 2` (the inverse's domain kernel is the larger): 148 maps; 148 of 148; the forward descends on 99 and the inverse on 0. Under A5's member these 148 are `LEAKS` by dimension with 0 solves, against 296 at the prototype `[R]` (the member is new).
  - *Teeth.* Mutation M5-2 (premise dropped: the inverse takes the forward's verdict) misjudges 149 of 248 (50 + 99) `[M review]` `structure/` (149 of 248) and `elegance/mut_M5-2_*` (75 of 125 at half the population).
- **G4d, the undecided set is pinned by class.**
  - *Asserts.* `undecided_atoms(A0 population)` equals 32 `[R]` (pin of 41 less the 9 adjoints T1 decides). The atoms are `HarmonicReconstruction` 2, `LegendreMomentTransfer` 7, `ScatteringOperator` 1 and `N2NOperator` 1, which make 11. The duals are `_Dual(LegendreMomentTransfer)` 17, `_Dual(BulkAnalysis)` 2 and `_Dual(WindowedSweep)` 2, which make 21.
  - *Readings.* `[M]` `p_undecidable.py` on proto: 2990 distinct bound objects, of which 94 have a singular domain: 53 descend, 41 are undecided and 0 leak. The 9 that leave the set are 7 `Adjoint(LMT)`, 1 `Adjoint(BulkAnalysis)` and 1 `Adjoint(WindowedSweep)`, all decided by T1. So 32 = 41 − 9 is `[R]` arithmetic.
  - *First red.* The prototype reads 41. Mutation M5-7 restores it.
- **G4e, T1.**
  - *Asserts.* `AdjointOperator` relative to `d` reads `DESCENDS` with 0 applications. On the whole arm, the witness is `|P (A^d)(I−P)| = 0.0` on 5 of 5 decided wrappers `[M]` `p_undecidable.py`, with the control that the transpose of a leaker is decided `LEAKS`.
  - On the label arm: a planted adjoint relative to `LabelIdentification(on)` over a leaking operator, exact test against law. This is `[R]` until it runs (open item O5).
- **G4f, named exceptions (elegance M3).** A `ZeroDivisionError` raised by an atom's apply propagates out of `.H`; a `TypeError` yields `UNDECIDED`. Teeth: mutation M5-5 (`[M review]` `elegance/mut_M5-5_*`: `ZeroDivisionError` admitted). History: tip `b5e972f93` used `except Exception` `[M report_c]`.
- **G4g, DW-A10, re-worded to the `.H.H` reading (SQ58).**
  - *Asserts.* `A_leak.H` is refused `NotDescending`, with a message containing "kernel condition"; and the row prints the count of production objects whose `.H.H` is no longer the object `A` (G4r) and the count of values that moved. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
  - *Readings.* `[M]` `donewhen_proto.log`: "the #705 control: A.H of a leaking operator is refused (refused NotDescending)". The `.H.H` count is `[R]` until A5 runs G4r.
  - *First red.* A3 and A2: it builds, `A.H.H is A` True, leak 0.70 (`donewhen_base.log`).
- **G4h, DW-A9 re-posed.**
  - *The problem.* The prototype prints "inexact ; S9, S10 ... | OWNED, the reading differs from the hypothesis" `[M]` `donewhen_proto.log`. The instrument reads an empty inexact set and cannot tell "exact" from "refused".
  - *Asserts.* `scan_a9` reads each row's verdict as one of three: exact, refused `NotDescending`, or excluded (S9, S10). Target: S1, S4, S21, S22 and S23 are refused on the singular space, the others are exact, and S9 and S10 are excluded.
  - *First red.* A3 (the five rows are inexact).
- **G4i, the six re-pins.**
  - The rows:
    - `tests/gates/tools/test_operator_ends.py::test_the_rows_that_cannot_be_built_are_the_pinned_ones`
    - `::test_the_leaking_set_is_exactly_the_pinned_one`
    - `::test_the_two_sided_live_block_cannot_see_a_leak_but_the_whole_chart_and_the_codomain_side_do`
    - `::test_the_codomain_side_of_a_leak_is_the_leak` (today `TypeError NoneType - float`: the instrument subtracts a refused `.H`; it must read the refusal)
    - `tests/gates/tools/test_w2_donewhen.py::test_the_printed_table_is_the_pinned_literal`
    - `::test_a_script_that_prints_missed_for_a_met_row_is_not_the_pinned_table`
  - *Readings.* `[M]` `pins_{O,plain}.log` on proto: these 6 plus the A3 record line are the 7 failed of 119, the same set in both interpreters. On the A3 shape only the record line fails (`pins_nodesc`).
  - The G0f strict xfails for the leaking rows come off, because the rows become refused. The builder re-reads the leaking-set pins after G4r: a leaking object is refused at `.H`, so its `.H.H` is never formed, and the pins read refusals, not double adjoints `[R]`.
- **G4j, descent refuses; whether it moves a value is G4r's count.** With descent disabled (`tree_nodesc`), 27 rows fail: 24 refusal rows and 3 activation-count rows (e2), and 0 value rows `[M]` `keys.sh nodesc`, `port_base_*.log`. Together with G3a (365 of 365 values unchanged), this shows the REFUSAL arm changes no value. SQ58 adds two value changes A5 may make: the involution built by the formula where descent is not proven (G4r), and the inverse refused there (G4p). "A5 changes no value" holds iff G4r reads 0 moved values; otherwise the moved values go to the orchestrator before merge.
- **G4k, the derived verdict on a leak.** A sum or word with one `LEAKS` part falls to the exact test. Witnesses: `A_leak @ C` is decided `DESCENDS` by the exact test on the whole (`p_witness.py`), and `A_leak − A_leak` is `DESCENDS`. First red: mutation M5-8.
- **G4l, no door on `_DualOperator`.** A leaking operator's `.dual()` builds, and `.dual().dual() is A` (S2, S5 deviate 0). A mutation guard: M5-10.
- **G4m, scale invariance.** The prototype's G14 is ported: the leak verdict and its descending control are the same at `s = 1, 1e-6, 1e-12, 1e-200, 1e12` `[M]` `p_mut_scale_none_*.log`.
- **G4n, `kernel_basis_on` on both arms.** `kernel_basis_on` is abstract on `FunctionSpace` and defined on its 2 arms. `[M]` `blast.py`: `TensorSpace` and `DirectSumSpace`, with no other subclass in `orpheus/`, `tests/` or `tools/`; the test hits are planted strings. `test_closed_on_two_arms.py`'s `ABSTRACT_MEMBERS` gains it.
- **G4o, `test_dual_metric.py` stays 84 of 84** with the `singular_to_dense` fixture's kernel columns zeroed (SQ51 (2): on a singular domain `.H` is posed for a descending operator only). `[M]` proto, with the A5 fixture: 104 passed and 2 xfailed over `test_dual_metric.py`, `test_riesz_legs.py` and `test_true_ends_member_seam.py` (G3h).
- **G4p, the inverse of an adjoint is refused where descent is not proven (SQ57, SQ58 O9, elegance A5-M1).**
  - *Fixture.* The reviewer's `e4`: an invertible leaking atom on `W_SING` whose first apply raises `TypeError` (so it is `UNDECIDED`), and its control, an undecided DESCENDING atom (kernel columns zeroed). Copied as `p_e4_swap.py`. Planted, because no production object reaches this row (below).
  - *Asserts.* For both undecided atoms and for a leaking atom reached through an admitted composite, `A.H.inverse()` raises the named refusal (a `MissingAdjoint` subclass whose message names the quotient inverse as machinery not built, and the verdict, `UNDECIDED` or `LEAKS`); for an atom decided `DESCENDS`, `A.H.inverse()` is the swap object `A.inverse().adjoint(d)`. The refusal site carries `SCOPE-BOUNDARY[guard] quotient-inverse (W3)`.
  - *Readings.* `[M]` `p_e4_swap_{O,plain}.log`: through the swap the undecided leaker deviates 6.010e-2 on the live block, the control 0.0: the witness of what the refusal prevents. `[M]` `p_e4_exact_{O,plain}.log`: `InverseOperator(A.H)` builds and its `apply` raises `AttributeError` (no `solve`): no applying object exists, which is why the row refuses rather than routes.
  - *Production cost.* `[M]` `p_und_inv_{O,plain}.log`: of the 41 undecided singular-domain objects of A0's population, 0 are invertible (`is_invertible` False on all 41), so the refusal removes no production value.
  - *First red.* The prototype (the swap is taken: 6.010e-2), and mutation M5-12.
- **G4q, one apply per application (elegance A5-S3).** On `cyl_degenerate` with the inverse law removed (M5-3 shape), the exact test on the sweep performs 9 applications and 9 solves `[R]` (the target), against 18 measured at `tree_ad96` `[M review]` `structure/p1b_ad96_O.log`. On the prototype with the law in place, 0 solves (G4b). First red: the two-try `_apply_to` (the prototype's weld).
- **G4r, the involution's shortcut only on proven descent (SQ58 O10).**
  - *Asserts.* `A.H.H is A` where `A` is decided `DESCENDS` or is metric-free; elsewhere `A.H.H` is an `AdjointOperator` built by the formula, whose value equals `P_W A P_V` (numpy) to the G3a derived bound, and equals `A` on the live block.
  - *The count, over the production population.* The population is the 32 undecided objects of G4d and every admitted object that leaks (A5 refuses a leaking atom at `.H`, so a leaking object reaches `.H.H` only inside a composite decided `DESCENDS` by the exact test on the whole, like `A_leak @ C`). The gate prints and pins: how many `.H.H` are no longer the object `A`, and over those, how many values move (`max|A.H.H x − A x|` over a seeded member, above the derived bound). `[R]` until it runs on the A5 tree; the prototype has no condition, so the count there is 0 by construction.
  - *Stop rule.* A moved production value is reported to the orchestrator before A5 merges (SQ58).
  - *Planted fixture.* The `e4` undecided leaker: `A.H.H` is an `AdjointOperator`, its value is `P A P` and differs from `A` off the live block; the undecided descending control: `A.H.H` differs from `A` by 0.0 on every coordinate `[R]` (`P A P = A` on a descending `A` only on the live block; the builder measures the off-block reading).
  - *First red.* The prototype (`A.H.H is A` True on the undecided leaker, `p_e4_swap_*`), and mutation M5-14.

### Mutations (A5)

| # | mutation | gate expected red | status |
|---|---|---|---|
| M5-1 | descent always `DESCENDS` | G4a (27 port rows), G4g, G4h, G4i | `[M]` `tree_nodesc`: 27 of 92 red (`port_base_*`, `keys.sh`) |
| M5-2 | the inverse law drops its dimension premise | G4c (149 of 248) | [M review] `structure/`, `elegance/mut_M5-2_*` |
| M5-3 | the inverse law removed (always the exact test) | G4b (18 solves), its twin `gate4[cyl_degenerate]` | this round: `tree_ad96` reads `gate4` red in both interpreters; [M review] `elegance/mut_M5-3_*` |
| M5-4 | tolerance `64 eps` → `1e6 eps` | the existing `d2[1e-10]` port row | [M review] `structure/` |
| M5-5 | `_CANNOT_PROBE` widened to `Exception` | G4f | [M review] `elegance/mut_M5-5_*` |
| M5-6 | `UNDECIDED` refused instead of admitted (refuted candidate 11) | G4d, and the type gate of G3a (11 production `.H` newly refused `NotDescending`: `LegendreMomentTransfer` 7, `HarmonicReconstructionOperator` 2, `ScatteringOperator` 1, `N2NOperator` 1) | this round: `p_mut_census_M5-6_{O,plain}.log` (built 480 → 469); draft 1's 14 was quoted from `report.md` and is replaced |
| M5-7 | T1 removed | G4d (32 → 41) | `[M]` the prototype reads 41 (`p_undecidable.py`) |
| M5-8 | a composite with one `LEAKS` part decided `LEAKS` by law | G4k (`A_leak @ C` refused); the existing `c36` | [M review] `structure/` (M5-8f) and `elegance/m58b_*` |
| M5-9 | the whole arm's `kernel_basis` returns an empty basis | G4a: all 27 port rows (`d1` 15, `d2` 2, `e2` 3, `g2` 6, `p1` 1), G4h | this round: `mut_M5-9_port_{O,plain}.log`, 27 failed and 65 passed |
| M5-10 | a door on `_DualOperator` | G4l | [R] |
| M5-11 | the gain dropped: the bound is `64 eps` absolute | G4m (the leaker admitted at `s = 1e-200`) | this round: `p_mut_scale_M5-11_{O,plain}.log`, red at 1 of 5 scales |
| M5-12 | `.inverse()` takes the swap on `UNDECIDED` (the prototype) | G4p (6.010e-2 instead of the refusal) | this round: `p_e4_swap_*` reads the swap's deviation; the refusal row itself is `[R]` |
| M5-13 | the inverse law's `LEAKS`-by-dimension half removed | G4c (148 maps back to 296 solves) | [R] |
| M5-14 | the involution shortcut unconditional (the prototype) | G4r (the `e4` leaker's `.H.H is A`) | `[M]` `p_e4_swap_*`: `A.H.H is A` True at the prototype |

### Files

- **Production.**
  - `orpheus/numerics/operator.py`: `Descent`, `NotDescending` and `_descent_refusal` (the fold's refusal (3)), `InverseWrapMixin.descends_by_law`, `AdjointOperator.inverse` (the swap on `DESCENDS`, the named refusal otherwise), `AdjointOperator.adjoint` (the involution conditioned), and the one `CarrierSpec` boundary site `_probe` (replacing `_apply_to`'s two tries and the two other catches).
  - `orpheus/numerics/identification.py` (`kernel_basis` on both arms, absent in A3).
  - `orpheus/numerics/space.py` and `direct_sum.py` (`kernel_basis_on`).
- **Tests.**
  - `tests/gates/numerics/test_shortcut_prediction.py` (27 markers off).
  - `tests/gates/numerics/test_dual_metric.py` (one fixture).
  - `tests/gates/numerics/w1/test_closed_on_two_arms.py`.
  - `tests/gates/tools/test_operator_ends.py` and `tests/_harness/operator_ends.py`, with its record (4 pins, G0f).
  - `tests/gates/tools/test_w2_donewhen.py` and `tools/ontology/w2_donewhen.py` (2 pins, DW-A9, DW-A10, DW-A11).
  - `test_one_adjoint.py` (G4b to G4f, G4k to G4n).
  - `tests/gates/sn/operators/test_inverse_adjoint_coherence.py`: not edited; its `gate4[cyl_degenerate]` is G4b's tree twin and is listed among A5's gates (O7 closed).
- **Docs.** `spaces.rst` `spaces-adjoint-kernel-condition` (U9: prose merge) and `operator_adjoint.rst`.
- **The sets.** Every file is outside U9 and U10 except `spaces.rst` and the ledger files, as in A3 (`[M]` `p_sets_redraft.py`).

### Debts and tags

- `SCOPE-BOUNDARY[guard] CarrierSpec (W3)`, at the one probe site `_probe`, which produces `UNDECIDED` and mints the probe's input once. The prototype carries the tag at two lines (`operator.py:1321`, `:1391`) for three catch sites. It retires when a carrier declares its probe space (W3).
- `SCOPE-BOUNDARY[guard] quotient-inverse (W3)`, at the refusal of `AdjointOperator.inverse()` where descent is not proven (SQ58 O9). It retires when the inverse on the quotient is built (an applying object for `(A^d)^{-1}` on `Desc/≡`).
- `ELEGANCE-DEBT[guard] #705` is split. The per-atom check, standing where the type does not carry descent, is debt; it retires with W2b's tensor law and descent-carrying leaves. A leaf whose descent is a property of its data (an assembled matrix, a diagonal, a permutation) is an input boundary and not debt (S9).

**Not in this unit.** The hubs' singular carriers and `zeros_factory` (W2b), and S9 and S10 (W2b).

---

## Done-when rows DW-A6 to DW-A11

The instrument is `tools/ontology/w2_donewhen.py`, run against each tree. Its logs are `donewhen_{base,nodesc,proto}.log`.

| row | today (A2 `f4970cfb2`) `[M]` | after A3 | after A5 |
|---|---|---|---|
| DW-A6 | text row, OWNED: "SA-6 and NM-3: the strict xfail rows that the one adjoint flips" | measured: SA-6 3 of 3 and NM-3 1 of 1 pass, with the markers gone | unchanged |
| DW-A7 | "classes RieszLowerOperator, RieszRaiseOperator; the adjoint builds on every one of them, no refusal exists", the same on both trees, so it cannot turn | re-posed (G3k): 850 leg instances (425 per leg class) stamped and admitted; a planted unstamped across operator refused `AcrossPairing` | unchanged [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds] |
| DW-A8 | text row: "test_dual_metric.py under the unified refusal predicate" | measured: 84 of 84 | 84 of 84 with the A5 fixture |
| DW-A9 | "inexact S1, S4, S21, S22, S23; S9, S10 ... excluded" | unchanged (descent absent) `[M]` `donewhen_nodesc.log` | re-posed (G4h): S1, S4, S21, S22, S23 refused `NotDescending`; the rest exact; S9, S10 excluded |
| DW-A10 | "A.H of a leaking operator builds, A.H.H is A: True, ... leak 0.70" | unchanged | re-worded (SQ58): "refused NotDescending" `[M]` `donewhen_proto.log`, plus the count of production `.H.H` that are no longer `A` and of values that moved (G4r) `[R]` |
| DW-A11 | text row: "the ported shortcut gate" | measured: 65 of 92 pass, 27 strict xfail | 92 of 92 |

The plan's section 1 OWNED texts become measured rows in the unit that turns them.

---

## Refuted candidates

Each entry has the form "refuted FOR <question>; the fact it establishes is <fact>".

1. **Design (a), `.H` distributed as objects over sums and words** (prototype tip `9766e75ab`). Refuted FOR "what the adjoint of a composite is" (SQ55). The fact: the distributed object differs from the value at the ends by 0.35 on a leaking middle factor, and on 33 of 365 census values by up to 1.11e-15. The distributed law needs descent at every middle space, while the value at the ends needs it nowhere. `[M]` `p_compare.py` `tree_9766`, `p_witness_9766`.
2. **The legs override `adjoint`.** Refuted FOR "where a leg's adjoint comes from". The fact: `test_L3` reddens, and the leg's adjoint is the other leg by the stamp (I3) through the one value. `[M report.md]`.
3. **Distribution through the transpose to decide verdicts.** Refuted FOR "how the across verdict is computed". The fact: it gives wrong verdicts on words over duals. `[M report.md]`. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
4. **Distribution through the inverse.** Refuted FOR "the inverse's adjoint". The fact: it recurses. The swap is `inner.inverse().adjoint(d)` behind the door (L5). `[M report.md]`.
5. **`Identification(space, on=None)`.** Refuted FOR "the identification's form". The fact: it is the `Optional` weld; the arm is a sum type (D1). Elegance S2.
6. **`posed` reading only the across test.** Refuted FOR "one door". The fact: `Unbound` and descent are skipped, and `posed` reads True while `.H` raises. `[M report.md]`. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
7. **`posed` reading the atom predicate on composites.** Refuted FOR the across verdict of words. The fact: 3 of 3 words are misjudged. `[M report.md]`. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
8. **The two-arm type in `operator.py`.** Refuted FOR the module home. The fact: the concept order reddens, because `pairing` needs the type and sits below `operator`. `[M report.md]`.
9. **`apply_form_on` abstract per arm.** Refuted FOR the form actions. The fact: it re-spells the label rule per arm. The concrete action on leading coordinates is one definition (D9). `[M report.md]`.
10. **Keeping the `CanonicalMap` branch of `.H`.** Refuted FOR SQ42. The fact: `id.H = id` holds only modulo the kernel, and the kernel coordinate reads 5 instead of 0 (G3d). `[M]` `m7_kernel_coord_9766`.
11. **Refusing `UNDECIDED` atoms.** Refuted FOR "what an atom that cannot be probed does at the door". The fact: 11 production `.H` are newly refused `[M]` `p_mut_census_M5-6_*` (this round; `report.md` quoted 14). What SQ57 adds: admitted at the door, an undecided atom takes no shortcut (G4p).
12. **A `hash(path)` seed for the census.** Refuted FOR reproducibility. The fact: 322 false moves, because `hash` is salted per process. `crc32` is used. `[M report.md]`.
13. **A space-bound value as what an adjoint is relative to** (the prototype's `Identification(space, duality)` used as `relative_to`). Refuted FOR "what `relative_to` is". The fact: 167 of 425 census adjoints have inner domain ≠ codomain and read two Riesz pairs of one identification. So `relative_to` is the space-free two-arm type, as SQ56 names it. `[M]` `p_ends_differ.py`.
14. **`LabelIdentification(all labels) ≡ WHOLE`.** Refuted FOR "are the two arms one object". The fact: the legs are bitwise the same and the partners differ by an element of the kind group; the formless-slot refusal is `riesz`'s policy, not a second fact about the arms (SQ57). `[M]` `p_mine.py` (1).
15. **The inverse law without the equal-dimension premise.** Refuted FOR the law's domain. The fact: 149 of 248 dense pairs with `k_V ≠ k_W` would be misjudged `[R]`, by arithmetic from `[M]` `p_unequal.py` (inverse descends on 50 where the forward never does, and the forward on 99 where the inverse never does).
16. **`InverseOperator.riesz_pair` (the stamp through an inverse).** Refuted FOR "does an inverse carry a stamp". The fact: no inverse of a leg is constructible (`NotInvertible`), so the property has no activation. `[M]` `p_invstamp.py`.
20. **`_DualOperator.riesz_pair` (the stamp through the dual wrapper; draft 1's D4).** Refuted FOR "does the dual carry a stamp". The fact: the fold recurses through the dual before it reads a stamp, so deleting it reddens 0 of 300 rows in 7 files `[M]` `dualstamp_*` (0 of 418 in 14 files `[M review]`). I3 is kept as a law of the value (D4). [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
21. **The swap at the inverse on `UNDECIDED`** (the prototype; SQ56's "an undecided atom cannot change a value"). Refuted FOR "may an undecided atom take a shortcut" (SQ57). The fact: 6.010e-2 on the live block `[M]` `p_e4_swap_*`. **An "exact route" in its place** is refuted too FOR "what `.inverse()` returns without descent" (SQ58): no applying object exists (`p_e4_exact_*`), so the inverse is refused by name.
22. **A 64 eps value clause against `lower @ inner.dual() @ raise_`** (draft 1's G3a). Refuted FOR "what evidence a value gate is". The fact: the comparator is a second spelling of the formula (X4), re-normalised on 6 of 51 sum inners; the independent numpy oracle replaces it (G3a).
23. **G3p over `tests/` with a one-site allowance** (draft 1). Refuted FOR "where legs may be built". The fact: 47 test-side space-form constructions in 11 files `[M]` `p_legcalls_*`; the gate is scoped to `orpheus/` and the 47 become a ratchet (SQ57).
17. **A three-valued `posed`** (report_c option 3 (c)). Ruled out by SQ56, not by measurement: `posed` stays "`.H` builds", and descent carries the three values.
18. **The inverse law as an `isinstance` branch in `_descends`.** Ruled out by SQ56: it becomes a member on the inverse.
19. **"Duality is the concept; `Identification(space, duality)` derived"** (elegance review). Not refuted in substance: SQ56's rename keeps it, with the space-free type named `Identification` (the head, SQ23) and the space-bound value its part (`RieszPair`). What is refuted is only the name `Duality` for the head, by SQ23 and SQ56.

---

## Open items (options; recommendation first)

- **O1, the stamp's name.** Ruled by SQ57: `RieszPair`, field `riesz_pair`, constructor `identification.at(space)`. Closed.
- **O2, the head count.** It assumes one head (`Identification`), with `RieszPair` as a component. If the maintainer rules the stamp a head too, the counts are 93 and 70.
- **O3, the unequal-dimension input.** Ruled by SQ57: a planted dense pair (G4c). Closed.
- **O4, `DistributesAdjoint`.** Ruled by SQ59: (b). `adjoint` on `LinearOperator`, the mixin and `_adjoint_parts` not built, D10 as `OperatorSum`'s own law (D5). Closed.
- **O5, T1 on the label arm.** It is `[R]`, and the gate's planted input is untested. Recommendation: A5 runs it before the pin of 32 is written. If it fails, the pin is 32 plus the label-arm adjoints in the set. `[R]`: the census reads `.H`, which is relative to `WHOLE`, so the 9 are taken to be on the whole arm; this is not counted.
- **O7, `test_inverse_adjoint_coherence.py`.** Closed: its `gate4[cyl_degenerate]` is G4b's tree twin, listed and not edited (6.4).
- **O8, the full suite, pyright and the docs build** were not run on the prototype, and neither was the derived census (report_c "Not run"). They are the builders' gates.
- **O9, the inverse of an adjoint without proven descent.** Ruled by SQ58: refused by name, tagged `SCOPE-BOUNDARY[guard] quotient-inverse (W3)` (G4p). Closed.
- **O10, the involution on `UNDECIDED`.** Ruled by SQ58: the same kind of shortcut; A3 unchanged, A5 conditions it on proven descent or a metric-free inner and counts what moves (G4r). Closed.

---

## Numbers in this draft that differ from the reports

- The census, witness, solve-count and undecided numbers agree with report_c. All were re-run in both interpreters, except the M2 and M3 tips, which are quoted as history.
- Differs from report_c: its "27 refusal rows" are 24 refusal rows and 3 activation-count rows (e2) `[M]` `port_base_*.log`.
- SA-5 is 25 collected (24 strict xfail, 1 skipped), as the plan says; draft 1's "24, the plan's 25 is stale" is withdrawn `[M]` this round.
- DW-A7's population is 850 (425 per leg class), not draft 1's "425 leg instances" `[M]` `p_amend_*`. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
- M5-6 refuses 11 production `.H`, not `report.md`'s 14 `[M]` `p_mut_census_M5-6_*`.
- M5-9 reddens all 27 port rows, not only `e2` `[M]` `mut_M5-9_port_*`.
- G3a: the value gate is an independent numpy oracle with the derived bound `max(n,m)·eps·|G_V^+||M^T||G_W||x|` (SQ59) and a pinned population of 213 rows; draft 1's 64 eps clause and draft 2's result-scaled bound are withdrawn. 2 of 80 composite inners distribute by SQ42 (D10).
- G3p: 49 leg constructions, 2 in `orpheus/` and 47 in 11 test files; draft 1's one-site allowance is withdrawn.
- The dual's stamp: 0 of 300 rows red when deleted; draft 1's M3-9 reds were carried from an earlier design. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
- `gate4[cyl_degenerate]` is green on the A2 tree (19 of 19) and red only on `tree_ad96`; SQ58 records the correction of SQ57.
- The undecided pin is 32 after A5 (T1 decided in the unit), against 41 at the prototype.
- The head pin moves 68 → 69, against the plan's stale "67 to 68". The gate lists move `generators` 19 → 20, `space_algebra` 170 → 172, `N_PATHS` 200 → 203.
- The 7 pins split 1 (A3) + 6 (A5), measured on `tree_nodesc`.
- New findings:
  - 167 of 425 adjoints span two spaces;
  - 0 of 75 population inverses have a kernel, and 0 of 41 undecided objects are invertible;
  - the unequal-dimension rows (248 of 248 exact; 148 decidable by dimension with 0 solves);
  - DW-A7 cannot turn as written; [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
  - DW-A9's empty reading cannot distinguish exact from refused;
  - the quotient inverse of an adjoint has no applying object today, so it is refused (O9, SQ58);
  - G3a's derived bound reads 0.493 at most over 213 rows, and M3-12 reddens both its pin (140 of 213) and 133 of 140 values;
  - the class walk moves 705 → 712 in A3 and → 714 in A5.
- Process notes: in draft 1, several short single-file pytest runs overlapped the background `tree_nodesc` pin session; no `job-slot:` line appeared. In this round, pytest sessions ran one at a time. `p_legcalls.py` reads source by AST and imports nothing, so it prints no `orpheus.__file__`. `tree_ad96` lacked `tools/` (its conftest imports `tools.jobs`); `tools/` was extracted from `ad96d47fd` into it this round.

---

## Review findings and where each is answered

Verdicts: **accepted** (the text changed as the finding asks), **accepted, re-measured** (the text changed and the reading is this round's own), **partly** (the substance accepted, a part declined with the reason), **disagree** (with the measurement). Structure check: 2 MUST, 6 SHOULD, 10 CONCERN and 1 NEEDS. Elegance review: 4 MUST, 9 SHOULD (A3-S1 to S4, A5-S1 to S3, the SQ24 SHOULD inside A3-M2, and the "Prior reviews" bullet under "SHOULD, added after the first draft"), 2 CONCERN plus one CONCERN inside A3-S2, and 2 NITs; the list "What is missing from the section" repeats items answered below.

| finding | verdict | where answered |
|---|---|---|
| structure M1 (G3p red as scoped) | accepted, re-measured | G3p (two rows); D3; Debts; refuted candidate 23 |
| structure M2 (M3-9 reddens nothing; the dual's stamp unread) | accepted, re-measured | D4; G3f; A3 mutations (M3-9 re-aimed, run); refuted candidate 20 [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds] |
| structure S1 (SA-5 is 25 = 24 + 1) | accepted, re-measured | G3i; Numbers |
| structure S2 (850, not 425) | accepted, re-measured | G3k; DW-A7; Numbers [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds] |
| structure S3 (G3a's in-process clause is X4) | accepted | G3a, "What the value holds"; refuted candidate 22 |
| structure S4 (narrow "no production input" to the unequal case; cite `gate4`) | accepted, re-measured; SQ58 corrects SQ57 | G4b (19 of 19 green at A2, red at `tree_ad96`); G4c; O3 |
| structure S5 (evidence paths) | accepted | "Where the evidence lives"; D7; `blast.py` copied in |
| structure S6 (L1 exact on any terms; L2 exact once the left factor descends) | accepted | laws table L1, L2; the "Not a law" paragraph; G3b |
| structure C1 (adjoint relative to `d'`; inverse dispatch on the mixin) | accepted | descent table (two rows); D6 |
| structure C2 (applications hide the doubled solve) | accepted | descent table column; "One boundary site"; G4q |
| structure C3 (16 non-`_parts` classes judged as atoms) | accepted | D6; across table (last row); descent table (last row) |
| structure C4 (hunk split per unit) | accepted | Files, "Reconciled with the prototype" |
| structure C5 (`LabelIdentification.kernel_basis` in A3) | accepted: absent on both arms in A3 | D1; A5 Files |
| structure C6 (the name "identification" used for two other things) | accepted | Names (the concept definition; `spaces.rst` 15 uses; W2-U7 albedo) |
| structure C7 (G3e "no third predicate" has no criterion) | accepted | G3e (the instantiation and call-site criterion with a planted control) |
| structure C8 (G3l leaves `SIZES` and `N_PATHS` to the builder) | accepted, re-measured | G3l (two homes; 19 → 20, 170 → 172, 200 → 203; the port joins `space_algebra`) |
| structure C9 (no descent row for a part with an end `None`) | accepted | descent table (second row) |
| structure C10 (the drop label spelled two ways) | accepted | G3a type gate (`AttributeError`, from `p_census.py`) |
| structure NEEDS (the blocker population is 47 sites) | answered by SQ57 | D3; G3p ratchet; Debts |
| elegance A3-M1 (G3a compares two spellings; 64 eps) | partly | G3a: type gate, independent numpy oracle, cross-tree acceptance in "As built"; the `_DualOperator(inner)` sentence (2.3); L7 floats. Declined: remedy (3), keeping an in-process `_DualOperator` row as a declared structural check, because it is `apply`'s own body (343 of 343) and asserts nothing the oracle does not |
| elegance A3-M2 (G3p red as written) | accepted, re-measured | G3p |
| elegance A3-M2's SHOULD to the maintainer (SQ24's trigger names 1 of 47) | answered by SQ57 | D3; Debts |
| elegance A3-M3 (the dual's stamp has no reader; `RieszLeg`) | accepted, re-measured | D3 (`RieszLeg`), D4, G3f, M3-9 re-aimed (8 existing rows and G3b red) [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds] |
| elegance A5-M1 (an UNDECIDED atom changes a value through L5) | accepted (SQ58 O9: refused by name) | L5; 6.4 Outcome; G4p; M5-12; Debts (`quotient-inverse`) |
| elegance "Prior reviews" (A5-M1 is new; the S4 swap miss 6.41e-2 is the same mechanism) | accepted | L5 (both 6.41e-2 and 6.010e-2) |
| elegance A3-S1 (`on = all labels`: one fact, not two) | accepted | 2.3; G3m; refuted candidate 14 |
| elegance A3-S2 (the head's name already has a meaning; `RieszPair` one constructor; "holds the two legs") | accepted | Names; 2.3 (Riesz pair); D1, D2 (`at`) |
| elegance A3-S3 (places a builder must guess) | accepted | D5 (`OperatorSum.adjoint` is D10's law, SQ59); D1 (`kernel_basis` absent in A3); 6.4 mathematics (64 eps relative to the gain); Files (`tools/ontology/w2_adjoint_census.py`); evidence paths; G3i |
| elegance A3-S4 (the across-refusal debt `R11`) | accepted | Debts and tags added [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds] |
| elegance A5-S1 (close O7; the population of "0 of 75"; the planted case to the maintainer) | accepted (SQ57 ruled the planted case) | G4b; G4c; O3; O7 |
| elegance A5-S2 (L6 decides `LEAKS` by dimension) | accepted | L6; descent table (inverse row); G4c; M5-13 |
| elegance A5-S3 (the two tries belong to the boundary) | accepted | "One boundary site"; G4q; Debts (6.4) |
| elegance C1 (D10 chooses a representative syntactically) | accepted as ruled, re-measured | D10 (`(2.5I+3I).H` 5.5·x_k against 0); G3q; Debts (`quotient (W3)`) |
| elegance C2 (the mixin dispatch beside `_parts`; 47 leaf classes) | accepted | D6; descent table |
| elegance CONCERN in A3-S2 ("Pair" beside `DualPairing`) | accepted | Names |
| elegance NIT (the involution on an undecided leaker) | accepted (SQ58 O10: A5's shortcut) | L3; D5; G4r; M5-14 |
| elegance NIT (`m6c_controls.py` quote correct) | no change needed | across table, `_DualOperator` row |

**Round 2 of the structure check (draft 2) and SQ58, SQ59.**

| finding | verdict | where answered |
|---|---|---|
| C7 PARTLY: G3e names A5 symbols, an unbuilt helper, and omits the D10 caller | accepted (SQ59) | G3e (A3 symbols only; callers re-derived: `posed`, `AdjointOperator.__init__`; the A5 arm a strict xfail) |
| A3-M1 PARTLY: the value gate's population is not asserted (M3-12 hides 73 rows) | accepted, re-measured | G3a value gate (213 pinned with drops; M3-12 red on the pin, 140 of 213, and on 133 of 140 values) |
| CONCERN: the bound is not the derived forward-error bound | accepted, re-measured (SQ59) | G3a, "The bound" (0.493 max; never tighter than the draft-2 bound; what would break it) |
| guess 1, G3e | closed | G3e |
| guess 2, G3a's population | closed | G3a (213) |
| guess 3, O4 | closed (SQ59 (b)) | D5; O4 |
| guess 4, G3k's harness edit | closed | G3k (`across_pairing.refused_by`); A3 Files [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds] |
| guess 5, section 9 and `test_concept_table.py` | closed | Files, "The sets" (SQ14, SQ27: lines 36 and 190) |
| guess 6, the argument order of `apply_form_on` | closed | D1, D9 (`(x, labels)`, the prototype's order) |
| SQ58 O9, O10, the `gate4` correction | folded | L3, L5, "The verdict", D5, 6.4 Outcome, G4b, G4g, G4i, G4j, G4p, G4r, M5-12, M5-14, Files, Debts, DW-A10, refuted 21, O9, O10, Numbers |
| new, found in this round: the class walk `len(walked) == 705` and the concept declarations | added | G3l "The class walk" (705 → 712 → 714) |

---

## A3 hand-off (base `f4970cfb2`; a builder reads this list and the paragraphs it names)

**Files touched.**

- Production (7): `orpheus/numerics/identification.py` (new: `Identification`, `WholeIdentification`, `LabelIdentification`, `WHOLE`, `RieszPair`; D1, D2), `orpheus/numerics/operator.py` (D3 to D6, D10; the A3 hunks listed under Files, "Reconciled"), `orpheus/numerics/pairing.py` (D8), `orpheus/numerics/space.py` and `orpheus/numerics/direct_sum.py` (D9: `apply_form_on(x, labels)`, `apply_inverse_form_on(y, labels)`, `_act_held`), `orpheus/numerics/axis_marginal.py` (D7), `orpheus/numerics/__init__.py` (exports).
- Tests and tools (16): `tests/gates/numerics/test_one_adjoint.py` (new), `tests/gates/tools/test_one_adjoint_census.py` (new), `tests/gates/numerics/test_shortcut_prediction.py` (new, the 92-row port), `tests/gates/sn/test_true_ends_step_a.py` (3 SA-6 markers), `tests/gates/numerics/test_true_ends_member_seam.py` (NM-3 marker), `tests/gates/cross_method/w1/test_riesz_legs_under_the_refusal.py` (2 AST rows), `tests/gates/numerics/test_concept_order.py`, `tests/gates/test_concept_table.py` (lines 36 and 190 only), `tests/gates/test_concept_table_page.py` (line 272), `tests/_harness/operator_ends.py` (`across_pairing`), `tests/gates/tools/test_w2_donewhen.py`, `tools/ontology/w2_donewhen.py`, `tools/ontology/w2_adjoint_census.py` (new), `tools/ci/gate_lists/space_algebra.txt`, `tools/ci/gate_lists/generators.txt`, `tests/gates/tools/test_gate_lists.py`. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
- Docs and ledgers: `docs/theory/foundations/operator_adjoint.rst`, `docs/theory/foundations/spaces.rst` (U9 prose merge; the 15 uses of "identification" re-worded, Names), `docs/architecture/concept_table.toml`, `concept_debt.toml`, `concept_seed.toml` and `concept_table.rst` (regenerated). Each new class carries its concept declaration comment.

**Gates, in the order to write them, each red before the code (the first red named in its paragraph).**

1. G3l (the ledger: order, table, page walk, gate lists) — red on the moved pins.
2. G3e (the one door; its A5 arm as a strict xfail) — red: `AcrossPairing` does not exist. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
3. G3f (the leg stamp, `RieszLeg`) — red: import.
4. G3b (depth-2 composites over a leg) — red: import.
5. G3o (relative-to in the key) — red: import.
6. G3m (the twin arms, same legs) — red: import.
7. G3c (the 0.35 witness) and G3d (the kernel coordinate) — mutation guards (A2 also reads them; teeth M3-2, M3-3).
8. G3q (D10) and G3n (two object laws pinned False) — G3q a mutation guard (M3-10), G3n red under M3-2.
9. G3p (the `orpheus/` row and the ratchet of 47) — red: the prototype shape builds legs in `Identification` (the `orpheus/` row's planted control).
10. G3g (SA-6 ×3 and NM-3: markers off) — red: the strict xfails at A2.
11. G3i (the port with its 27 strict xfails; the step-A xfails left) — red: the port's file is absent at A2.
12. G3a (the type gate and the value gate, in `test_one_adjoint_census.py`) — red: the type gate at `tree_9766` design, the value gate under M3-12.
13. G3k (DW-A7 re-posed, `across_pairing.refused_by`) — red: the planted operator builds at A2. [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
14. G3j (the record line) and G3h (`test_dual_metric.py` 84 of 84, unchanged file) — G3j red on the A3 tree itself.

**Rows left strict xfail.** The port's 27 (`d1` 15, `d2` 2, `e2` 3, `g2` 6, `p1` 1; reason "A5: descent"); G0f's 5 leaking rows; G3e's A5 arm (1); and, not A5's, SA-5 24 (plus 1 skipped), SA-7 2, SA-8 1, SA-8b 1, NM-2 2.

**Pins moved (old → new).**

- `test_concept_table.py`: `EXPECTED_CONCEPTS` 91 → 92 (line 36); `len(heads)` 68 → 69 (line 190).
- `test_concept_table_page.py:272`: `len(walked)` 705 → 712.
- `test_gate_lists.py`: `SIZES["generators"]` 19 → 20, `SIZES["space_algebra"]` 170 → 172, `N_PATHS` 200 → 203, one comment clause.
- `test_w2_donewhen.py::test_the_record_lines_are_the_recorded_counts`: `REC-depth` 408 → 450; `REC-refused` `H MissingAdjoint 40` → `H MissingAdjoint 10, H Unbound 30`; `REC-class` `RieszLowerOperator` 110 → 120 and `RieszRaiseOperator` 120 → 110 off the square.
- New pins: G3a type gate (78 `AdjointOperator`, 2 `OperatorSum`, the drop breakdown of 365); G3a value gate (213 rows and its drop breakdown); G3p (2 in `orpheus/`, ratchet 47).

**Done-when rows.** DW-A6 (SA-6 3 of 3, NM-3 1 of 1), DW-A7 (850 admitted, the planted operator refused `AcrossPairing`), DW-A8 (84 of 84), DW-A11 (65 of 92, 27 strict xfail). [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]

**Checks before returning.**

- Every file above under `python -O -m pytest` and plain, one pytest session at a time.
- The acceptance census: `tools/ontology/w2_adjoint_census.py` on the A3 tip and on `git archive f4970cfb2`: 365 of 365 bitwise, exactly the 30 type moves; recorded in "As built".
- The mutations M3-1 to M3-12, each red on its named gate (the A3 mutations table). [REFUTED 2026-12-22, SQ67: the across refusal is retired, Amend 3; `.H` builds]
- The regression files: `test_dual_metric.py`, `test_riesz_legs.py`, `test_canonical_maps.py`, `test_linear_combination.py`, `tests/gates/sn/operators/test_inverse_adjoint_coherence.py` (19 of 19), `tests/gates/tools/test_operator_ends.py`, `tests/gates/test_layer_imports.py`, and the U9 and U10 files of the plan's section 9 rows. A red there that the unit did not cause is `NEEDS:`.
- pyright (`npx pyright`) on the touched files; `sphinx-build -W`; Nexus `dead_references` after the renames.

---

## A5 hand-off (on the A3 tip; SQ57: re-verify this section on the A3 tree before building)

**Files touched.**

- Production (4): `orpheus/numerics/operator.py` (the A5 hunks under Files, "Reconciled", and 6.4 Files), `orpheus/numerics/identification.py` (`kernel_basis` on both arms), `orpheus/numerics/space.py` and `orpheus/numerics/direct_sum.py` (`kernel_basis_on(labels)`).
- Tests and tools (10): `tests/gates/numerics/test_shortcut_prediction.py` (27 markers off), `tests/gates/numerics/test_dual_metric.py` (the `singular_to_dense` fixture), `tests/gates/numerics/w1/test_closed_on_two_arms.py` (`ABSTRACT_MEMBERS` gains `kernel_basis_on`), `tests/gates/numerics/test_one_adjoint.py` and `tests/gates/tools/test_one_adjoint_census.py` (the G4 rows; G3e's A5 arm marker off), `tests/_harness/operator_ends.py`, `tests/_harness/operator_ends_record.json` and `tests/gates/tools/test_operator_ends.py` (4 pins, G0f), `tests/gates/tools/test_w2_donewhen.py` and `tools/ontology/w2_donewhen.py` (2 pins, DW-A9 to DW-A11), `tests/gates/test_concept_table_page.py` (line 272).
- Not edited, listed: `tests/gates/sn/operators/test_inverse_adjoint_coherence.py` (`gate4[cyl_degenerate]`, G4b's twin).
- Docs: `spaces.rst` `spaces-adjoint-kernel-condition` (U9 prose merge), `operator_adjoint.rst`; the ledgers for `NotDescending` and `Descent` (declarations; no new head `[R]`).

**Gates, in the order to write them, red first.**

1. G4a (the 27 port markers off) — red on the A3 tree (27 of 92).
2. G4n (`kernel_basis_on` on both arms) and G4m (scale invariance, red under M5-11) — G4n red: abstract member absent.
3. G4f (named exceptions) and G4e (T1) — G4f red under M5-5; G4e red: `Descent` absent.
4. G4d (the undecided pin 32) — red at the prototype shape (41).
5. G4k (a leak in a composite falls to the exact test) and G4l (no door on the dual) — mutation guards (M5-8, M5-10).
6. G4b (0 solves; twin `gate4[cyl_degenerate]`) and G4c (planted unequal pair, `LEAKS` by dimension) — G4b a mutation guard (M5-3); G4c red: 296 solves where 0 by law.
7. G4q (one apply per application) — red: the two-try `_apply_to`.
8. G4p (the inverse refused where descent is not proven) — red: the swap is taken (6.010e-2).
9. G4r (the involution conditioned; the production count) — red: `A.H.H is A` on the `e4` leaker.
10. G4g (DW-A10 re-worded), G4h (DW-A9 re-posed), G4i (the six re-pins), G4o (`test_dual_metric.py` 84 of 84 with the A5 fixture), G4j (the refusal arm changes no value).

**Rows left strict xfail.** SA-5 24 (plus 1 skipped), SA-7 2, SA-8 1, SA-8b 1, NM-2 2 (none A5's). G0f's 5 leaking rows come off.

**Pins moved (old → new).**

- G4d: the undecided set 41 → 32 (`HarmonicReconstruction` 2, `LegendreMomentTransfer` 7, `ScatteringOperator` 1, `N2NOperator` 1, `_Dual(LegendreMomentTransfer)` 17, `_Dual(BulkAnalysis)` 2, `_Dual(WindowedSweep)` 2).
- `test_concept_table_page.py:272`: 712 → 714.
- The six re-pins of G4i, at the values the A5 tree prints (`pins_{O,plain}.log` on the prototype is the preview).
- New: G4r's two counts (`.H.H` no longer `A`; values moved).

**Done-when rows.** DW-A9 (S1, S4, S21, S22, S23 refused; the rest exact; S9, S10 excluded), DW-A10 (refused `NotDescending`, and G4r's counts), DW-A11 (92 of 92).

**Checks before returning.**

- Every file above under `-O` and plain, one pytest session at a time.
- The mutations M5-1 to M5-14, each red on its named gate.
- G3a re-run on the A5 tree: the type gate and the 213-row value gate unchanged (A5 changes no value through the refusal arm); the acceptance census against the A3 tip.
- **Stop rule (SQ58):** if G4r reports any moved production value, report it to the orchestrator before the unit merges.
- The regression files of the A3 list; pyright; `sphinx-build -W`; `dead_references`.
