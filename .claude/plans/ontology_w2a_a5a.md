# W2a unit A5a `one-leg` (#829): one Riesz leg class, keyed by its pair

Base: `refactor/ontology` @ `8f37b4bcf` (the A3 merge `afc947921` plus one plan commit). Rulings: SQ71.3, SQ77, SQ89, SQ95 in `scratch/ontology/w2/spec/rulings_spec.md`. This file is complete on its own. The descent unit A5b is built on it and is not part of it.

**Paths.** `S` is `scratch/ontology/w2/spec/a5_reverify/` (untracked). `PY` is `/Users/rodrigo/git/nuclear/ORPHEUS/.venv/bin/python`.

**Markers.** `[M]` measured on the base tree. `[M mutant77]` measured on `S/mut77_tree/`, a scratch copy of the base with the design below applied crudely (`S/mut77.py`: one class, the two construction sites, the harness ledger, its two selectors and its planted rows renamed). The builder re-reads every `[M mutant77]` number on the built tree. `[R]` reasoned, not run.

## 1. What is built

`A : V → V*` and its like show that "lower" and "raise" are one map seen from two ends: the raising leg at `V` is the lowering leg at `partner(V)`. `[M]` `S/item3.log`: the partner is involutive, and the two spellings have equal ends and apply and transpose bitwise, on 66 of 66 census pairs (all whole identification) and on 138 of 138 label pairs constructed on the same spaces; singular and dense-metric pairs included; 0 unread.

**The class** (in `orpheus/numerics/operator.py`):

```text
RieszLeg(pair)                      keyed by ("riesz", pair) only; no direction tag
    domain     pair.space
    codomain   pair.partner
    apply      pair.lower(x)
    apply_transpose   pair.lower(x)          (one body; the forms are symmetric)
    is_adjointable    True                   (one definition)
    _adjoint(d)  relative to pair.identification:  RieszLeg(pair.dual())
                 relative to another identification: the generic value rule, as today
```

- The raising leg at `V` is spelled `RieszLeg(d.at(d.partner(V)))`. There is no constructor or helper that says "raise".
- `AdjointOperator.__init__`: the codomain leg is `RieszLeg(d.at(d.partner(inner_codomain.dual())))`; the domain leg is `RieszLeg(d.at(inner_domain.dual()))`. The annotations read `RieszLeg | IdentityOperator`.
- `RieszLeg._adjoint` is one line, `RieszLeg(self.riesz_pair.dual())`, under its own identification (SQ89, I3 as written on `RieszPair.dual`). `[M]` elegance review `a5_review/elegance/p10.log`: ends and bits agree with the adjoint on 382 of 382 pairs `[M replica]` of that review's population; the builder's gate G3 re-reads it.
- The bare-space constructor route `RieszLeg(space)` = `RieszLeg(WHOLE.at(space))` **stays** (SQ24's debt is W2b's). Its `ELEGANCE-DEBT[ends]` tag moves to the one class. A raising space-form call `RieszRaiseOperator(V)` is respelled `RieszLeg(V.dual())`: same value and ends on the whole identification (`V.dual().dual() is V`, `[M]` 66 of 66 census pairs).
- `RieszPair` **stays**. Write on it why: it and `RieszLeg` are in bijection, and it exists because `identification.py` may not know operators (SQ89, N6).

**Retired, by the retirement audit:** `RieszLowerOperator`, `RieszRaiseOperator`, the classvar `_kind`, `_opposite` (both), the abstract-base status of `RieszLeg`, `Identification.raise_`, `RieszPair.raise_`, and the harness's direction-by-name selectors. `lower` stays on both.

**Carriers (S8).** The raising leg's codomain becomes `partner(partner(V))`. It is equal to `V`. On the whole identification it is the object `V` (`[M]` `S/raisetypes.log`: 66 of 66). On label identifications it is never the object `V` (0 of 138), and its `member` mints another class than `V`'s, or refuses where `V` does not, on 107 of 138. Applications are unaffected: the leg acts through its pair's space, and the output type equals today's on every typed input read (60 of 60 whole, 107 of 107 label). This is a **type change to list in the unit's report**. Census instances of label legs: 0.

**Equality that newly holds.** Two legs that were unequal (`raise` at `V`, `lower` at `partner(V)`) are now equal and collect in sums. No production module builds a sum of legs `[R]` (`orpheus/` constructs legs only inside the adjoint).

## 2. Every reader of what retires

`[M]` text census with `re` over the tracked files (`git ls-files`, `scratch/` excluded), names `RieszLowerOperator|RieszRaiseOperator|\bRieszLeg\b|\braise_\b|\b_opposite\b|\b_kind\b`. (`git grep -E` has no `\b`; do not use it here.) `_kind` in `test_traced_memo_findings.py`, `test_question.py` and `test_content_identity_census.py` is an unrelated name.

**Production (5).**
- `orpheus/numerics/operator.py`: the classes; `__all__`; the two constructions; `_algebra_key` docstring lines that say "its kind and its Riesz pair"; the comment near line 1246 (`raise_{d.at(W*)}`); the docstrings of `AdjointOperator` that name either class.
- `orpheus/numerics/identification.py`: both `raise_` methods (lines 47 and 140); the module docstring lines 9 and 12; the layering sentence on `RieszPair`.
- `orpheus/numerics/pairing.py:59` (docstring, `raise_{i(W*)}`).
- `orpheus/numerics/metric.py:105-127` (docstring).
- `orpheus/transport/operators/fission.py:80-81` (docstring).

**Tests and harness (22).**

| file | what reads |
|---|---|
| `tests/_harness/operator_ends.py` | `CLASS_LEDGER` two rows → one (`'RieszLeg': (Partner(True), Verdict.FITS)`); **two selectors that would silently find nothing**: `riesz_direction` (near line 998) and `riesz_census` (near line 1012) filter `i.cls in ("RieszLowerOperator", "RieszRaiseOperator")`; the planted control rows near 972-974; the module docstring's class counts |
| `tests/_harness/operator_ends_record.json` | re-recorded by `--record` (section 5) |
| `tests/gates/tools/test_operator_ends.py` | `DERIVED_ONLY`, `ONLY_THROUGH_H` (lines 38-39), 458, 513-514 |
| `tests/gates/tools/test_w2_donewhen.py` | the pinned table (line 44) and `test_the_docs_carry_the_recorded_counts_and_the_verdict_counts` (line 297), which also hard-codes the word `Twenty-seven` |
| `tests/gates/tools/test_one_adjoint_census.py` | a docstring naming the whole arm's `raise_` |
| `tests/gates/numerics/test_one_adjoint.py` | G3f, G3m (two rows), G3p (both), G3v, G3w's leg row, the SQ69.1 `raise_` row near line 1135, `_LEGS` at 451 |
| `tests/gates/numerics/test_dual_metric.py` | 12 lowering, 9 raising, 3 local variables named `raise_` |
| `tests/gates/numerics/test_riesz_legs.py`, `test_linear_combination.py`, `test_quotient_metric.py`, `test_canonical_maps.py`, `test_covector.py`, `_adjointability.py`, `w1/test_pullback_covector.py` | imports and constructions |
| `tests/gates/cross_method/w1/test_riesz_legs_under_the_refusal.py` | the body check per class and verb (line 115), the `Identification.raise_` row (125-126), `_LEGS` (159-160) |
| `tests/gates/cross_method/w1/test_face_carrier.py:525` | one raising construction and its comment |
| `tests/gates/sn/architecture/test_monomorphic_leaves.py:909-912` | the per-leg battery (section 3, G8) |
| `tests/gates/sn/operators/test_g_adjoint_reciprocity.py` (U9 and U10), `test_linear_combination_sn.py` | imports and constructions |
| `tests/gates/sn/test_true_ends_step_a.py:230,237` | constructions |
| `tests/gates/test_adjointability_is_honest.py` (U10) | the registry names (759-760) and lines 48-49. `tests/gates/numerics/test_adjointability_is_honest.py` names no leg |
| `tests/gates/test_concept_table_page.py:272` | `len(walked) == 713` → `711` |

SQ10 is waived for these (SQ77). `[M]` `S/item6.log`: against `refactor/ontology-w6-u9b` @ `78ee965b7`, 0 of 17 test modules have a hunk within 3 lines of a leg line; u9b changes one of them (`test_g_adjoint_reciprocity.py`) elsewhere.

**Docs (6 edited, 1 read).** `docs/architecture/concept_table.rst` (regenerated: `PY -m tools.concept_table.page`), `docs/architecture/conceptual_view.rst:353-355`, `docs/theory/foundations/frame.rst:972-975`, `operator_adjoint.rst` (both names and `raise_` near line 634), `operator_algebra.rst` (the keyed-leg bullet near line 2530 and the pinned census counts in the `_ends-census` section), `spaces.rst` (16 lowering, 13 raising, 3 `raise_`). `docs/theory/methods/sn/history.rst` names them in the past tense in literals and stays. A `:class:` role to a retired name is a dead reference: run `dead_references` before the unit closes.

**`.claude/` and `docs/development/`.** `[M]` 0 of 108 files under `.claude/{agents,skills,rules}` and `docs/development/` name a leg class (control: 50 of them contain "operator"). `.claude/agent-memory/elegance-enforcer/lessons.md` quotes `raise_` in a dated lesson; it is that agent's memory and is not edited. `.claude/plans/` are records.

**Prose that says "lowering leg" or "raising leg" without a class name.** `[M]` a Python regex over tracked `docs/`, `tests/`, `tools/`, `orpheus/` (`(lowering|raising)[ -](leg|law)|legs? (up|down)|(lowering|raising) one`): 59 lines in 14 files. 12 of the files are in the lists above; the two others are `orpheus/numerics/space.py` (2) and `orpheus/numerics/direct_sum.py` (1). The words stay true as descriptions of a leg at `V` or at `partner(V)`; the builder reads each line and rewrites those that speak of two classes (`operator_algebra.rst` near line 11166 and the harness's `Partner` docstring do).

**The harness's law.** `Partner(lowering: bool)` states `codomain == domain.dual()` for one direction and `domain == codomain.dual()` for the other. The dual is an involution, so the two are one relation (the page already says so). With one class the field and its flip in `inverse()` retire; the law is `codomain == domain.dual()`. `CENSUS-riesz-direction` (612 of 850 judged, 612 both ways) keeps its meaning, direction not judged. `[M mutant77]` the one ledger row `Partner(True)` leaves every verdict unchanged; removing the field itself was not run `[R]`.

**Files a builder touches: 33** (5 production, 22 tests and harness, 6 docs), 35 if the two prose lines in `space.py` and `direct_sum.py` are rewritten.

## 3. Gates

Every gate runs plain and under `-O`. Each names its first red on the base tree.

| id | file | assertion | planted positive / negative | first red |
|---|---|---|---|---|
| G1, one class | `test_one_adjoint.py` (G3f re-posed) | `O.RieszLeg(d.at(d.partner(V)))` has `domain == d.partner(V)`, `codomain == V`, for `d` in WHOLE and each label arm of the fixture; `not hasattr(O, "RieszLowerOperator")` and `not hasattr(O, "RieszRaiseOperator")` | positive: `hasattr(O, "RieszLeg")` and a generic `V → V*` operator is no `RieszLeg` | `RieszLeg` is abstract today: `TypeError` |
| G2, the twin is gone | `test_one_adjoint.py` | for an across operator `A : V → V*`, `h = A.H` has `h._domain_leg == h._codomain_leg` | negative: for `B : V → V` on a non-flat metric the two legs are unequal | today the two have different classes, so the across assertion is False |
| G3, the leg's law | `test_one_adjoint.py` (G3w leg row, G3f) | for each `d` of the fixtures (whole, each label set, the empty set) and each leg `l`: `l.adjoint(d_of_l) == RieszLeg(l.riesz_pair.dual())`, its ends are `d.adjoint_end` of the leg's ends, and its matrix equals the hand matrix from the numpy forms | negative: relative to another identification the result is an `AdjointOperator`; positive: relative to its own it is a `RieszLeg` | today: `TypeError` at construction of the fixture leg |
| G4, the retirement | `test_one_adjoint.py` (G3e, AST) | over `orpheus/`: 0 `def raise_` in `identification.py`, 0 `_kind` or `_opposite` in any class whose name starts `Riesz` | planted source containing each name is counted once | today 2, 3 and 2 |
| G5, construction sites | `test_one_adjoint.py` (G3p, both rows) | in `orpheus/`: exactly `RieszLeg` in `AdjointOperator` twice (from `.at(...)`) and in `RieszLeg` once (from a pair); the space-form ratchet over `tests/` and `tools/` stays 47 | planted: a space-form call in another class counts +1 | today the rows name two classes |
| G6, the leg-aware acceptance | script `S/legs_capture.py` (untracked; run once, result recorded) | per census leg instance: ends equal, `apply` and `apply_transpose` bytes and output types equal | positive control `[M]`: one perturbed byte reads 849 of 850 | `[M mutant77]` `S/legs_capture.log`: 850 of 850 paths, 850 bytes equal for both verbs, 425 + 425 → 850 of class `RieszLeg` |
| G7, the carrier | `test_one_adjoint.py` | for a label arm `d` and the raising leg at `V`: `leg.codomain == V` and `leg.codomain is not V` | positive: on the whole identification `leg.codomain is V` | today the label arm's raising codomain `is V` |
| G8, the battery by position | `test_monomorphic_leaves.py` | 40 nodes, `leaf × geometry × leg`, the leg ids renamed `lower` → `domain_leg`, `raise` → `codomain_leg`. The mutation wraps `AdjointOperator.__init__` and, after the original, sets `self._domain_leg` or `self._codomain_leg` to `IdentityOperator()`; `.H` mints a fresh adjoint per call, so patching a built object would not reach it. The old `lower` patch (on the lowering class) is the **domain** leg and `raise` the **codomain** leg, whatever the two stubs' docstrings say | the reason row, in `test_one_adjoint.py`: for the across operator the two legs are equal, so a mutation selected by pair moves both, and one by position moves one | the reason row fails today (G2's reason). The battery passes before and after: `[M]` `S/g8_position.py`, on the base, residuals bit-equal to today's class patch on 40 of 40 nodes and red on 40 of 40 |
| G9, the body check | `test_riesz_legs_under_the_refusal.py` | `RieszLeg.apply` and `.apply_transpose` call the pair's `lower` and name none of `flat_on`, `sharp_on`, `apply_metric`; `WholeIdentification.lower` calls `apply_metric`; `Identification` has no `raise_` | control: `lower` is found by the same reader | today `raise_` exists |

**Gates that must stay green and unedited** `[R]`: `test_inverse_adjoint_coherence.py`, `test_shortcut_prediction.py` (its 27 strict xfails stay: A5b's), `tests/gates/test_layer_imports.py`, `test_concept_table.py` (`[M mutant77]` 45 of 45).

## 4. Acceptance

1. `tools/ontology/w2_adjoint_census.py`, both interpreters. Capture the base before editing (or from `git archive afc947921` into a scratch directory): `TREE=<root> OUT=<pkl> PY -O tools/ontology/w2_adjoint_census.py capture`, then `compare base.pkl after.pkl`. Required: 365 of 365 bitwise, `.H` type changed on 0 of 520, 0 newly refused, 0 newly built, 0 shape moves. `[M mutant77]` `S/census_cmp77.log` reads exactly this. **This instrument names no leg class**, so it cannot see the change by itself.
2. The legs are read by G6 (850 of 850) and by the `REC-` and `DW-` lines of section 5.
3. The type changes, listed in the report: the leg class (425 + 425 → 850 instances of `RieszLeg`) and the label-arm raising codomain (section 1).

## 5. Lines that move, and the `--record` step

After the edit run `ORPHEUS_TREE=<root> PY -I <root>/tools/ontology/w2_donewhen.py --record` (it rewrites `operator_ends_record.json` and prints the moved lines), then run the script without the option.

`--record` `[M mutant77]` `S/record_mut77.log`: `hubless[RieszLeg] None → 8`, the two 4s → None; `off_square[RieszLeg] → 230`, 120 and 110 → None; `per_class[RieszLeg] → 850`, the two 425s → None.

The script's lines that differ `[M mutant77]` `S/donewhen_mut77.log` (exit 0; every other line is byte-identical, `CENSUS-riesz-duals` 808 of 842 and `CENSUS-riesz-direction` 612 of 850 included):

```text
DW-A1 | 65 of 65 concrete classes reached, not reached: none; all 65: off-square 14, wrong space 4, wrong variance 23, no ends 5, undecided 2, unplaced 2, FITS 15; numerics/ 29: off-square 4, wrong space 4, wrong variance 5, no ends 4, undecided 2, unplaced 2, FITS 8; on-square verdicts, off-square alone when no object is on the square; 26 classes have objects off the square (960 objects); 38 objects of 11 classes are built outside every hub and set no verdict | MET
DW-A7 | 850 across-pairing objects (codomain == domain.dual()) of the classes RieszLeg, each a Riesz leg; the adjoint builds on 850 and is refused on 0 | OWNED
REC-off-square | 960 objects of 26 classes are off the square | RECORD
REC-hubless | 38 objects of 11 classes are built outside every hub | RECORD
REC-class | RieszLeg 850 (230 off the square) | RECORD
```

(`REC-class` replaces the two lines of 425.) DW-A7 stays `OWNED`. The two census rows are part of the acceptance because the two silent selectors would make them read `0 of 0` with no error `[R]`; `test_the_docs_carry_...` compares them with the page and reddens.

**`operator_algebra.rst`, `_ends-census` section:** "38 objects of 12 classes" → 11; "of the 66 concrete classes, 16 read FITS" → 65 and 15; "of the 30 defined in `numerics/`, 9 read FITS" → 29 and 8; "Twenty-seven classes have objects off the square" → Twenty-six, and the test's `.replace("Twenty-seven", "27")` with it.

**Class walk:** `[M mutant77]` 711 (from 713). The regenerated page also moves three of its own counts (130 → 128, 200 → 198, "part 3" → "part 1") and drops the two member bullets. `EXPECTED_CONCEPTS` 92 and `len(heads)` 69 do not move.

**Harness class counts** `[M mutant77]` `S/clscount.py`: `LinearOperator` subclasses under `orpheus/` 81 → 79, concrete 66 → 65, `numerics/` concrete 30 → 29. (The harness docstring prints 80 for the first; re-read it.)

## 6. Mutations

None was run; the battery is new in this unit.

| # | mutation | gate expected red |
|---|---|---|
| A-M1 | `_adjoint` returns `RieszLeg(self.riesz_pair)`, not the dual | G3 (ends and value on a non-flat metric) |
| A-M2 | the codomain leg built at `d.at(inner_codomain.dual())` (lower where raise is meant) | the G3w value rows, `test_dual_metric.py` reciprocity |
| A-M3 | a direction tag put back in `_algebra_key` | G2 |
| A-M4 | `raise_` left defined | G4, G9 |
| A-M5 | one of the two harness selectors left naming the old strings | the two census rows of `test_the_docs_carry_...` |
| A-M6 | the battery selects its leg by pair | G8's reason row |
| A-M7 | a fourth construction of `RieszLeg` in `pairing.py` | G5 |
| A-M8 | the label arm's raising codomain forced to `V` itself (carry `V` on the leg) | G7 |

## 7. Order of commits, the suite green after each

1. **The battery by position.** `test_monomorphic_leaves.py` wraps `AdjointOperator.__init__` (G8). It passes on the base (`[M]` 40 of 40). No production change.
2. **The carve, atomic.** `operator.py` (one class, the constructions, `_adjoint`), every importer and constructor in section 2, the harness ledger and selectors, `--record`, the docs census counts, the regenerated concept table, the class-walk pin, gates G1 to G3, G5, G7, G9 and the G3w leg row. `Identification.raise_` and `RieszPair.raise_` still exist, unused by operators.
3. **`raise_` retires.** `identification.py`, `pairing.py`'s docstring, G3m, G3v and the SQ69.1 row re-posed on `lower` at the partner, G4.
4. **Prose.** The theory and architecture pages, `metric.py` and `fission.py` docstrings, strict docs build, `dead_references`.

Checks before returning: the numerics gate directory, `tests/gates/tools/`, the cross-method Riesz files, the four SN files and `test_adjointability_is_honest.py`, both interpreters; pyright; `sphinx-build -W`.

## As built (unit A5a, merged `f04836c18` on `refactor/ontology`, 2026-12-23)

This paragraph governs wherever the sections above say otherwise.

**The class.** `RieszLeg(pair)` is final and holds its pair alone: domain `pair.space`, codomain `pair.partner`, action `pair.lower`. It has no `.space` attribute (section 1 gave it one; deleted in the amend pass). The raising direction is the leg of the partner's pair, so `Identification.raise_`, `RieszPair.raise_`, `RieszLowerOperator`, `RieszRaiseOperator`, `_kind`, `_opposite`, `Partner.lowering`, the harness's `riesz_direction` and the done-when row `CENSUS-riesz-direction` are retired. The adjoint's codomain leg is spelled `relative_to.at(relative_to.adjoint_end(inner_codomain))`.

**Three things the specification did not have (ruling SQ103).**
1. *The transpose starts at the dual of the partner.* The leg's `apply_transpose` lowered at `V`, an inherited defect: on a label arm the transpose's domain is `partner(V).dual()`, not `V`. `RieszPair.transpose()` is `identification.at(partner.dual())`, and the leg's transpose is that pair's leg. Effect: a typed member of `codomain.dual()` is admitted on the 496 of 496 constructed label legs where it was refused before; no output byte changed.
2. *A pair refuses an unmet identification at construction*, with `NotIdentifiable`, through the one function that also builds `Identification.at`'s message. `UnmetIdentification` stays in `operator.py` (the pair's module cannot import it).
3. *The dual of a leg is a `_DualOperator`, never a leg*, and `leg.dual().dual() is leg`. Its law for descent is carried to unit A5b.

**Instruments that changed.** The battery's mutation wraps `AdjointOperator.__init__`; 40 test ids were renamed from `lower`/`raise` to `domain_leg`/`codomain_leg`. A shared helper `tests/_harness/one_leg.py` holds the census of leg constructions. The theory page reads "34 identity objects", pinned in `tests/gates/tools/test_w2_donewhen.py`.

**Measurements, each with the tree it read.**
- At `cde1fdd7b` (before the amend pass), the independent review, base `8f37b4bcf` against tip: leg outputs bit-identical on 850 of 850 census legs (a one-ulp mutant: 0 of 850); `.H` outputs identical on 1230 of 1230 applied, 898 not fed; the SN composite's leaves 224 of 224; 1028 constructed legs symmetric to 1.1e-16.
- At the final tip `c6c7da9e6`, the builder: legs 850 of 850, the adjoint census 365 of 365 bitwise; the elegance verify: own members admitted 780 of 780, `leg.dual().dual() is leg` 1060 of 1060, 0 of 1 production sites newly refuse.
- At `c6c7da9e6`, Compute Engine, both interpreters: quick tier 23596 passed, 0 new red, 0 gone, 0 absent against `c3_not_slow.json` and `c3_not_slow_plain.json`; slow tier of numerics, transport, sn, diffusion, homogeneous and cross_method 113 passed, 0 failed, 7 skipped.
- On the merged tree `f04836c18` against base `8f37b4bcf`, the independent review re-run after the amend pass: census legs 850 of 850 bit-identical; constructed legs 1028 of 1028 equal in bytes, the transpose being the leg of `pair.transpose()` on 1028 of 1028; `.H` outputs identical on 2056 of 2056 applied (`-O` only; 306 of them output only zeros, so they are weak evidence; a one-ulp mutant changes 1369), the SN composite's leaves 224 of 224. What moved is the carrier the transpose accepts, on 542 legs: 496 label legs now admit a typed member of `codomain.dual()`, and 46 direct-sum label legs can no longer mint one (the dual of a direct sum carries no carrier, #788; known as SQ98.4). 72 `.H` stay unfed, at base as at tip: adjoints of duals of the harmonic analysis and reconstruction faces, where the leg returns a bare array (#615).
- On the merged tree: strict Sphinx exit 0; `dead-references` 3 (the three known `_boundary_conditions_helpers.bc` names); the done-when script exit 0, DW-A7 "850 across-pairing objects of the classes RieszLeg".

The merge commit's message cites the review's 850 and 1230 without saying they were read before the amend pass; the list above is the correct attribution.

**Open at the merge.** #829 closes when this reaches `main`. Follow-ups are section "Carried from unit A5a's reviews" of the A5b specification.
