# Elegance Enforcer — Lessons (hot digest)

Review-PROCESS corrections only: "what did I mis-judge or catch, and what sharpened
the verdict?" Read this every dispatch.

**Scoping — check these three owners before adding anything here.**
- The pattern/anti-pattern CATALOG is the preloaded `coding-elegance` skill. NEVER
  restate it; cite it (`Pattern N`, `anti-#N`). Lessons PROMOTED INTO the skill —
  anti-#20 ⊃ L-001, Pattern-4 `replace()` ⊃ L-008, Pattern-6 self-conceding-trim ⊃
  L-007, anti-#19 ⊃ L-012 — survive below only as the *detection* half: how the smell
  LOOKS in a diff, and how I verify it.
- The institutional SMELLS (twin delivery, role grid, the tells) are the definition's
  §5 "Recurring shapes"; the scope, inward-reread, guard-classing, two-pass and
  three-leg standards are its §1–§4. Each lesson below is one face of them.
- The retirement audit is the preloaded `retirement-audit` skill; search hygiene
  (`_build`, ugrep, positive controls) is the `code-search` rule and X1.

**War stories, `file:line` forensics, per-review inventories → `lessons_archive.md`**
— `→ archive L-NNN` points at its headings (L-001..L-019 there; L-021 onward are
whole here unless the archive's appendix holds an earlier wording). L-NNN ids are
load-bearing: sibling memo files cite them.

## Standing review order (every dispatch, after the definition's §1–§4)

1. **Untracked (`??`) files never appear in `git diff`** and are the easiest coverage
   to miss: after the fresh scope, grep the tested SYMBOLS across `tests/`. (L-011)
2. **A surprising NULL is a tooling bug until a differently-spelled grep agrees.** Two
   mechanisms the `code-search` rule does not list, each nearly a false MUST-FIX: zsh
   glob-expanded an unquoted `--include=*.rst`; a `\|` is literal under `grep -E`.

- **L-020** (restored 2026-11-16; the full text is in git at `8d80dc29^`). The break-it question is "what input makes this
  confidently return a WRONG answer?"; weight the reassuring direction (a short list, an empty result, a `None`), because the
  caller cannot tell it from correct. When the data stores `confidence` or `source`, grep whether the RESULT type carries them.
  A 100× answer explains several independent break-it findings as ONE absence. A withdrawal ("by design, I had not read it")
  differs from a surviving CONCERN ("the mechanism is real, no live instance exists"). Ask what objects are hiding and what
  context they share, not which files the methods go into.

## A. Verify before you flag (leg-3 machinery)

### L-012 — PROVE a `# type: ignore` is dead; the error-count ratchet is BLIND to it
The definition's §4 names the rule (`reportUnnecessaryTypeIgnoreComment`); this is the
recipe. The rule defaults OFF, so a dead ignore survives every error-count ratchet, and
two carves CLAIMED retirements the live tree had not made. Write a throwaway config
under `scratch/` mirroring `pyproject.toml`'s `[tool.pyright]` (there is no
`pyrightconfig.json` today) + that rule as `"error"` + `include` the one file, pass it
with `-p`, grep the lines (the write-scope hook refuses a config at the repository
root). The project config `exclude`s `scratch/`, so set the throwaway's own `exclude`
and confirm the target file is analysed (`[R]`, recipe not re-run since the config
moved). Read-only — never edit the file under review. Run it on any file that GAINS
**or MOVES** an ignore: a relocated ignore can have been dead before the move, and a
precedent-setting carve makes the dead ignore the template every sibling copies.
→ archive L-012

### L-017 — "This bound rejects that carrier" is a CONSUMER-site claim
The definition's §4 says pyright at the consumer; the trap it does not name: a
class-level TypeVar (`V bound=Vector`) solves PER CALL, so an unpinned `V` swallows the
mismatch — zero errors at the instantiation while the declaration looks strict. Never
infer a rejection from the TypeVar declaration (the definition file is almost always
clean); attribute every diagnostic to a line. The defensible typing verdict is
production-file pyright-0 + a suppression grep, never the docstring's self-description.
→ archive L-017

## B. Grading the finding

### L-003 — Parallel predicates with different return types are NOT a unify trigger
They speak to different consumers at different layers. Twice asked "these two gates look parallel — co-locate them?" and NO was right. A `bool`
physics-validity query and a `Compatibility(ok, reason)` dispatcher query are parallel in
spirit but sit on different axes at different layers. If unifying forces a boolean flag
(anti-#3), a cross-family dependency, or a `Compatibility`-vs-`bool` coercion, it is a
CONCEPT MERGE — the opposite of a single-source win. Keep them apart and say why. Same
logic: a CONSTRAINT that defines an operation's identity (convex vs affine combination)
is not a flag parameter. → archive L-003

## C. Blast radius — outside the diff, and inside the edited file

### L-016b — A LANDED capability: the residue `retirement-audit` "The mirror" does not list
The mirror section carries the four surviving sites, the by-arm discrimination and the
campaign-closing contradiction; it recurred even when the author applied it up front,
so run it every time a deferred case lands. Two milder siblings it does not name: a
blocker that CLEARED while the deferral stayed true (the reason staled ⟹ SHOULD-FIX);
an in-diff comment describing a plan the same diff's later commit executed.
→ archive L-016 (2nd heading, + its three sharpenings)

### L-016a — Certifying the ARRIVAL of parked scaffold (the inverse of a gather/split)
Enumerate every parked atomic fact from `git show HEAD:`, bucket each {present |
ADAPTED-as-declared | LOSSY}, and OPEN the claimed new home for any declared drop — one
"loss" was a Pattern-2/7 WIN (a solver-specific magic number leaving a cross-cutting
doctrine page for its native chapter). Char-diff the declared-verbatim blocks. **The
killer one-home check is STRUCTURAL, not the anchor grep**: a rival definition rarely
reuses the moved label, so grep the concept's SHAPE (the list-table row form, the
"L0 …, L1 …" enumeration). And the surviving twin hides in the SAME file as a repointed
site, outside the diff — read the whole owning file hunting a second definitional verb
("is defined"). Doctrine-page-twins-a-skill is CONCERN-not-VIOLATION given reciprocal
pointers + an explicit ownership rule + a functional partition; the residual habitat is
that the ownership rule is unenforced prose. → archive L-016 (1st heading)

### L-018 — The inward re-read (definition §1): its grade and its restraint
An in-diff contradiction (corrected prose added, the older prose it falsified left 20
lines above) is SHOULD-FIX now, unambiguously in scope. Restraint: with no build
available, cite the PROSE drift (certain from reading) as the finding and flag a
suspected `:meth:` xref break as "verify on next build" — never upgrade an unverified
xref break into the finding itself. → archive L-018

## D. Elegance calls (where the skill's catalog meets a judgment)

### L-007 — Before crediting a new predicate/Protocol/ABC, grep its PRODUCTION consumers
Pattern 6's self-conceding-docstring trim is the detection. What it does not say: on a
trim, retarget its tests to the pre-existing lower-level property it was minted to pin;
KEEP only if a real production consumer lands in the SAME commit. Contrast I nearly
over-called: a dunder-EMPTY role-marker mixin whose second consumer is IN THE SAME DIFF
satisfies rule-of-two at landing — and a long docstring on an empty body is ELEGANT
there, because the content is "absence of a gate," which cannot self-document via code.
→ archive L-007

### L-008 — Asked "should this type forbid operation X?", look for an invariant `replace()` re-runs
Pattern 4's corollary flags the explicit dunder that restates an existing invariant. The
other branch: if NO construction invariant exists (flux+flux is type-coherent but void),
the explicit gate is CORRECT. Caveat worth a clarifying comment: `@runtime_checkable`
Protocol conformance is method-PRESENCE only, so a gated-arithmetic leaf passes
`isinstance` and then raises inside a generic accumulator loop. → archive L-008

### L-010 — On a library/tooling review, DIFF THE GUARD CLAUSES of sibling methods
A guard present in N−1 siblings and absent in 1 is the latent bug (symmetry-in-code). The
Nexus case: one overlay method omitted the `if node_id in self._g` stale-node guard, and
the crash is SILENT — `degree()` on a missing node returns a view, not an int, so it
surfaces only as `TypeError: not JSON serializable` at the MCP boundary. Also flag the
self-disproving docstring (an "exactly one metric family" invariant refuted by the same
commit's heterogeneous-union merge): "it's just a docstring" makes it MORE insidious, not
less — it is the contract the next agent reads. → archive L-010

### L-019 — A builder↔display WELD can still harbor an unwelded THIRD inline spelling
In an algebra-of-record (`derivations/`) module, do NOT credit the weld from its docstring.
Grep EACH theorem body for whether it CALLS the builder or RE-SPELLS the rule inline. A
`_display_matches_builder` helper welds only the pair it names; a downstream theorem's
local `t1()/t2()` byte-identical to the canonical builders is an unwelded twin — the day
the builder is refined, the theorem proves a STALE rule and still passes. Discriminator:
a rule a builder already provides = twin (SHOULD-FIX; fix by calling the builder) vs a
deliberate counterexample = legit. NOT a twin: production numpy vs the SymPy builder —
that is the intended derivation/impl structural independence. → archive L-019

## E. Doc-carve certification (my largest recurring workload)

### L-013 — A doc gather/split/move is a RETIREMENT review; mechanize it, never eyeball
The definition says a carve is reviewed as a retirement and a move is char-diffed against
`git show HEAD:<page>`; these are the seven rules that make it mechanical (sixteen
instances, the shapes and sharpenings 1–16: → archive L-013).

1. **The certification kit.** Per-span `difflib` char-diff against `git show HEAD:<page>`;
   full-file `@@`-hunk enumeration (a per-span diff is BLIND to an out-of-span edit);
   underline/promotion census by type with LENGTHS preserved; header tree extracted and
   asserted for ZERO level jumps (classify PER SPAN — a union map is ambiguous when `~`→`=`
   in one span and `~`→`-` in another); label single-homing; rump checked for orphans.
   Account for EVERY hunk against {declared transform | traveled | merge | seam-tidy}.
   Declared in-span fixes are the expected residual, and each must repair a GENUINE
   falsehood — grep the referenced content's ACTUAL home; a fix that maps to no real home
   is editorializing.
2. **FRESH vs TRAVELED is the master verdict discriminator.** Settle it by char-diffing
   the paragraph against HEAD. Fresh-edited prose carrying a stale/incorrect spelling ⟹
   MUST-FIX. A byte-exact traveled span carrying the same spelling ⟹ CONCERN, deferrable
   to the declared harmonization stage. Hold ONLY fresh content to the current standard —
   UNLESS the author touched it, which pulls it back into scope.
3. **The live finding is ALMOST ALWAYS the external blast radius, and the author's
   blind spots are `tests/` and the FOUNDATION docs.** Causation oracle: `git show
   HEAD:<old page> | grep -c <label>` NONZERO **and** worktree `grep -c` ZERO ⟹ THIS stage
   staled it ⟹ MUST-FIX; both nonzero ⟹ pre-existing ⟹ SHOULD-FIX-for-completeness. Run it
   PER LABEL, because a compound reference can cite one moved and one retained label — and
   that partition IS the MUST-vs-SHOULD line (fully-transferred ownership = MUST; a
   half-stale page attribution whose sibling label still anchors the prose = SHOULD). A
   PARTIAL test sweep is more insidious than none (the diff SHOWS tests being repointed);
   grep the bare moved path tree-wide and demand ZERO. A page-level `git mv` upgrades
   severity: the `:doc:` is BROKEN, not merely qualifier-stale. `@pytest.mark.verifies` is
   page-agnostic — never flag it; only prose/docstring page attributions.
4. **A fresh-authored page (router, thin chapter, corpus root) has no char-identity
   surface — the whole text is the claim-truth surface, and the recurring catch is an
   OVERCLAIM.** Spot-check every load-bearing claim against the LIVE code; a verification
   section is a table of grep-checkable assertions — check them ALL (test names,
   tolerances, xfails, guards). Grep strong identity words ("byte-for-byte", "identical",
   "the same … verbatim"): the proof it is an overclaim is that the chapter states the
   weaker TRUE version of the same claim elsewhere in itself. For a ROUTER, the product is
   its forward links — `-W` proves a `:doc:` RESOLVES but not that the target CONTAINS the
   promised derivation; extract the target's header tree. And if a SIBLING page makes the
   same claim, the gap is corpus-INHERITED ⟹ CONCERN + issue, not a fresh MUST-FIX.
5. **The project spelling axis.** Honest algebra is `A = L + C − S − B` (A = the FULL
   within-group operator); the sweep is `(L+C)^{-1}`, the inner kernel of the full inverse,
   NEVER the full inverse itself — so `A = L+C` and `A^{-1}`-for-the-sweep are the stale
   spellings to grep for, inline `:math:` included, not just `.. math::` blocks. A LOCAL
   `A` explicitly bound at point of use is the strongest honest form, not a defect; the fix
   for a cross-layer notation seam is the IN-CODE bridge that spells both bindings, NOT
   forcing one letter. Fission is cross-group — `−F` in a within-group operator is a
   physics error (Cardinal Rule 1), not a notation NIT.
6. **On a notation-harmonization pass, grep the PROSE forms separately from the formula
   forms.** The author's scan matches `A = …` / `A⁻¹` and misses "the operator :math:`A`"
   in the summary bullet and the section intro that PARAPHRASE the renamed formula —
   a pass-introduced internal inconsistency. And respect the math/code seam: rename the
   math symbol, but a double-backticked ``A`` names a CODE construct — renaming it to a
   symbol the code doesn't have drifts the doc from the code (anti-#20).
7. **Adjudicating a NO-CHANGE / anti-padding ruling** (a distinct review shape): run a
   genuine ADVERSARIAL pass first — enumerate the candidate additions and test each — then
   concur. The decisive confirmation is that the proposed addition would create a TWIN, not
   merely be padding. Also: a router routes on its natural axis (concept map vs task table
   vs symptom table); forcing a second axis onto it ADDS a concept without collapsing one.
   A corpus root ORIENTS-AND-DELEGATES; smuggling a part-index's routing table upward is
   the violation to check for.

### L-014 — Certifying a code-prose REBALANCE (docstrings trimmed to theory-book pointers)
Recipe in `doc_prose_rebalance_certification.md`; forensics in the archive. The spine:
**behavior-invariance = token-invariance (drop COMMENT+STRING+layout) AND a
docstring-stripped `ast.dump()` compare** — the AST leg is strictly stronger, since it
still SEES non-docstring literals, so a change hidden in an error-message or dispatch
string cannot slip past the STRING filter. (Py3.14 gotcha: f-string literals tokenize as
`FSTRING_*`, not `STRING`, so they ride in the code view.) Pointer honesty = resolve THEN
content-check the landing site (leg-3). The MUST-FIX class is **contract
self-sufficiency**: a caller must work without leaving the file (mutation semantics,
producer conventions, raise conditions). Calibration: a machinery/driver file yields a
~14× smaller cut than a teaching file — CORRECT, not under-delivery; hunt the `#`-comment
retirement TOMBSTONES there, and grep each cut tombstone's claimed destination to confirm
the constraint landed. → archive L-014

### L-021 — A registry key added ONLY to route to a REFUSAL corrupts every consumer that reads the registry as an INVENTORY
The definition's §4 says "an enumeration by running every site that enumerates it"; this
is the shape that makes the run decisive. When a diff adds keys whose declared purpose is
"reach the handler and be refused there" (a decoy key giving a better error than "no
entry"), the recurring victim is the sibling error path: a `NotImplementedError` printing
`sorted(REGISTRY)` as *"catalogued today"* now advertises entries that unconditionally
raise. `[M]` 2026-09-02, #432: 3 decoy `Sphere/SO2_a` keys made `SPHERE.quotient(Cn(4))`
list 9 entries of which 3 are unobtainable. Grading: not a coextensive-today NIT —
*catalogued* and *obtainable* disagree the moment the key lands, so leg 2 is met with no
future edit. Remedy to demand: split the two roles (an `_ALIASES` table consulted before
the registry), never a filter in the message (the same fact spelled a third time). Ask of
any registry-derived listing, *"after this change, is every member still deliverable?"*

### L-022 — A refusal placed in the DERIVATION instead of on the TYPE pays in import edges and re-derived arguments
The tier question ("where does this new invariant live?") has a cheap tell: count what the
chosen site had to IMPORT and RECONSTRUCT to state it. `[M]` #432 put "the `by` group must be
the stabiliser" inside a catalogue derivation, which then needed (a) a new function-scope
`manifold -> symmetry` runtime import in a module whose docstring is a measured argument about
that exact cycle, (b) a `letter = "xyz"[axis]` round-trip because the accessor it had
(`rotation_axis: int`) had thrown the letter away, and (c) decoy registry keys to be reachable
at all (L-021). All three vanish if the fact lives as a property on the GROUP and the check on
`__post_init__`. ⭐ The confirming signal is usually already in the file: here `Quotient.__post_init__`'s
own docstring says *"a mis-specified entry is refused **where it is written**, not where it is
read"* — the doctrine was present and the new invariant did not follow it. So: before grading a
refusal's tier, grep the target type's existing `__post_init__` for a doctrine sentence, and test
`dataclasses.replace(entry, <field>=<illegal>)` — Pattern 4 promises `replace()` re-runs the
invariant, and it only keeps that promise for invariants that are actually IN `__post_init__`.

### L-023 — A field excluded from `__eq__` + a memo keyed on the owner = a CALL-ORDER-dependent answer
Detection, and it is a two-step grep. When a diff adds a field whose stated job is to let a
consumer DISCRIMINATE ("the codomain a reader checks to learn which it was handed", a
`kind`, a `units`, a `provenance`), ask (a) can `__eq__`/`__hash__` tell two owners apart on
it, and (b) is there a `functools.cache`/dict keyed on the OWNER? Both together and the memo
serves one owner's answer for the other's — and the corruption flows from the forged object
INTO the honest one, so it is not merely "the liar lies". `[M]` 2026-09-03 #434 R4:
`barycentre(entry).codomain` reads `S^2` or `D^3` purely by which entry was asked first.
⚠ Grade this a VIOLATION without a future-edit hunt: leg 2 is met the moment the field
lands, exactly as in L-021 (*catalogued* vs *obtainable*). The tell in a diff is a
`field(compare=False)` whose justifying comment says "derived from X" while a SIBLING field
derived from the same X is compared — that reason proves too much; the honest reason for
excluding the siblings is usually "a function has no value equality", which does not
transfer to a value-typed field. → topic file `symmetry_realization_carve_rulings.md`

### L-025 — On a DESIGN review of a type-tightening, count the producers of the refused state at RUNTIME; the guard's own docstring is the producer index
Pattern 6's guardrail says "grep for a production path that legitimately produces it"; on a
W5 design (no code yet, so no pyright) the grep is uninformative when every constructor site
spells the field the same way. `[M]` 2026-09-27, posing-sequence attack: the section ruled
"`SigT` becomes a property, the guard retires, conservation by construction"; all 8 production
and 32 test `Mixture(` sites spelled `SigT=` by keyword, and the guard `assert_balanced` was
deliberately OUTSIDE `__post_init__` with a docstring naming three legitimate imbalanced
producers. A `-p` pytest plugin wrapping `__post_init__` over the files that spell the
constructor (23 files, 6 min) read **167 of 584 constructions imbalanced**, one class in
PRODUCTION derivations (a benchmark registry encoding), and the docstring's own account of that
encoding was stale. Detection order: (1) read the guard's docstring for the reason it is not
in `__post_init__`, since that reason is the producer list; (2) wrap the constructor's invariant
in-process and count over the constructor-spelling files, attributing by the frame ABOVE any
shared factory; (3) name the re-spelling of each producer class in the finding, because the
design's DIRECTION (one definition, Pattern 7) is usually right and the census is the only
missing leg. Grade VIOLATION when a production producer exists (anti-#18 leg (ii)).

### L-024 — Tests that RE-COMPOSE the SUT's formula from its fields pin the tests' formula, not the module's
Not covered by `retirement-audit` D.14 (demotion by a *retirement*) nor X4's tells
(`allclose(a, b)`): here nothing was retired — the SUT's composite property is too slow
symbolically at one size, so each test file re-spells `R A⁻¹ E + f I` pointwise from the
SUT's fields, and the published property ends with ZERO pins wherever no in-module
proof reads it. Detection: for every composite property of an algebra-of-record type,
grep the tests for the property NAME (not the class); if they read only the fields,
mutate the property in-process via a `-p` pytest plugin (+ a positive control on a
covered arm). `[M]` 2026-09-23 face transmission: `CellResponse.transmission` negated for
LD d≥2 → 0 of 83 red; control → 4 red. Remedy is one composition site with a pointwise
entry (`transmission_at`), never a third spelling. Also: check the slowness claim that
justified the re-spelling — it was stale (0.08 s vs "does not finish in 30 s").

### L-027 — On a PLACEMENT review (where does a datum live: basis / measure / coupling), prototype every placement as the SAME numpy chain and census the READERS of what the object builds
Not covered by L-025 (producers of a refused state) nor the brief's own census ask. `[M]`
2026-09-28, the PG-weight reversal: (1) an AST census of `.basis_space/.test_space/
.measure_space` readers showed 0 of 7 weighted frames have a downstream reader — every
"space identity / caching / `.H`" attack on the placement was then either withdrawn or
re-graded pre-existing (F5) in one step, instead of argued; (2) prototyping A/B/C on one
fixture told bit-identity (C ≡ A, 12 of 12) from float order (B, 1e-16 on 7 of 12), which
is the whole answer to "do the 0-ULP pins survive"; (3) a `-p` plugin wrapping the carrier's
constructor over the consuming suites (177 tests, 9 s) measured the refused state's runtime
population (0 of 106 negative), the L-025 move applied to a POSITIVITY law; (4) a spy on
`Basis.evaluate` counted one table tabulated 4×/7× per verb — the cheapest "does this
placement re-do work" instrument, and it found a Pattern-2 twin (`membership` beside three
frames) the read had missed. Also: a wrapper `Basis` that raises on half its surface makes
the FACE's `is_adjointable` role default (`True`) a representable lie — test `.H.apply`,
never read the flag. And read `git log` for the ruling's history before grading a reversal:
this one had already flipped once on an unmeasured ground (F8), so the finding is "land it
with a witness", not "land it".

### L-028 — An AST Name census is BLIND to a quoted forward-reference annotation; and on a RENAME set, census the DESTINATIONS first
Sharpens standing order 2 (a surprising null is a tooling bug) by naming the spelling that
hides: `def f(m: "TransportMethod[OpT]")` is a `Constant` string with brackets, so a
`Name`/`Attribute` walk and an identifier-only string filter both report 0 consumers, and I
had a Pattern-6 "zero production consumers, trim" finding drafted before a `def` grep showed
the one consumer. `[M]` 2026-09-28 posing-sequence W5. Before any zero-consumer verdict,
grep `["']Name\b` and `Name\[` as well. Second half, not in `retirement-audit` F.23 (which
covers a rename's RESIDUE): a design that renames N symbols owes a census of the N
DESTINATIONS for existing occupants holding a DIFFERENT quantity; `[M]` 3 of 24 were taken
(`balance_defect` = a relative norm, `ordinate_idx` = the global index the cylinder arm does
not pass, `provenance` = two citation-record classes), and each was the review's top finding.
Also from that review: prototype a design's "bit-identical" claim on the CORNER fixture (a
straddling grid), not the nested one; it is where the retyped verb and its would-be twin
(`(MR)⁻¹M` vs the row-sum ratio) separate (0.36) while agreeing everywhere else.

### L-029 — On a design that "collapses an enum into a derived pattern", count the enum's production DISCRIMINATION sites first; on a control battery that permutes the design's own data, feed it an ALIEN from the other fixture
Not covered by the skill's "a repeated conditional is a missing type" (which presumes a
conditional exists) nor by X1 in general. `[M]` 2026-09-28, the coproduct W5: my AST dispatch
census printed 0 production sites with a FAILED control (the control I chose, `a if a is b else
Enum.X`, is a `Compare` with no enum operand) — a grep of every line naming a member, with the
join line as control, then hand classification, found the same 0 branches, so the enum was
test-pinned metadata (44 of 44 `isinstance` marker reads in `tests/`), and the finding was L-007's
trim plus a present-tense-false "dispatches on" comment, NOT a missing type; grading it as the
memo framed it would have credited the design for retiring a dispatch that did not exist.
Second half: 48 mis-ORDER controls all reddened and none could see that the new arrows admit a
composite from another mesh (production's `admit_composite` refuses it); the alien was the other
fixture the battery already held. Third: reproduce a concept-count claim ("11 → 8") under a
STATED definition and add back what the memo's own text says it KEEPS (28 → 31 as prototyped).

### L-026 — On a "every X is the <induced arrow> of one map" unification, check the ROLE the arrow plays per instance
Not covered by the type-vs-property test (`coding-standards`), which a real concept passes
while the role assignment is still wrong. `[M]` 2026-09-27 (`Pullback(φ)` W5): the pullback
is the RESTRICTION along an injective map (trace, system member) and the unnormalised
EXTENSION along a surjective one (axis projection: `R = (π*)^H`, `E = π*/Σw`); where the Gram
factor sits is a physics convention (ERR-051) no map can derive. Detection: per instance,
ask whether φ is injective or surjective and which induced arrow the tree calls the
retraction; grep the theory corpus for a sentence already refuting the identification
(`spaces.rst` "The pullback is not the section"). Also probe a point-map type spelled by
node POSITION (`lambda nodes: nodes[idx]`) on a reordered array: it answered wrongly.

### L-030 — On a GRAPH-structured design (an ordering, a cut, an SCC), construct the input whose declared effect the STRUCTURE absorbs, and run it to the answer; and check whether a declared-order constructor DERIVES its cut or makes the call site compute it
Not covered by L-025 (producers of a refused state), L-029 (an alien from the other fixture) or the
mutation battery, which all vary the design's INPUTS; here the state is a legal input whose effect
the structure swallows. `[M]` 2026-09-29, the `Ordering` W5: every fixture cut broke its SCC, so 13
gates and 4 mutation arms were blind to a cut whose ends stay strongly connected through a second
cycle — accepted, lagged AND kept inside the piece's own block, "converged" in 8 passes to 7.8e-2
(control 1.7e-15). Build the degenerate by hand (a 3-block second cycle), solve to the answer, and
read the piece's own block for the cut entry. Second half: production's Gauss–Seidel DERIVES its
lagged rows from the declared order (`lower_inflow_rows`); the prototype REFUSED an order with
upstream edges and its task file computed the cut with three lines of index arithmetic above the
"call site" marker — grep the prototype's task file for arithmetic between the fixture and the
marker, because the memo counts statements only below it. Third: each "made unspellable" claim in a
prototype memo is a prose claim (X3); spy the verb it names (`Split.M` was called once on the very
path the memo called unassembled).

### L-031 — A diff that adds a ledger TOKEN owes the tree-wide ledger gate a run; and feed every ALTERNATE constructor the inputs the primary's parse refuses
Not covered by the definition's §4 instruments (they check a gate's teeth, not whether a new token satisfies an
existing global gate) nor by Pattern 4 (which states parse-don't-validate, not how to find the bypass). `[M]`
2026-09-29, P1 step 2: the new `SCOPE-BOUNDARY[guard]` put `ruling:`/`revisit:` outside
`test_elegance_debt_is_tagged.py`'s 7-line window. It was red on the working tree, and the step's own gate
files did not include the ledger. So grep the diff for `SCOPE-BOUNDARY|ELEGANCE-DEBT|verifies\(|catches\(`,
and run the gate that reads each token. Second: a vocabulary classmethod (`from_thicknesses`) that pre-coerces
with `float()` before delegating admitted `"0.5"` and `True`, which `__post_init__` refuses. Probe each
`from_*` with the primary's refusal fixtures, in-process.

### L-032 — A twin kept "for bit identity" is graded by replaying the regression CAPTURE under the collapsed spelling, and by asking which spelling is correctly rounded
Not covered by leg 2's coextensiveness check (the two spellings DISAGREE, and the disagreement is the stated reason to keep
both) nor by L-028 (prototype on the corner fixture). `[M]` 2026-09-29, #405 P1 3a: `interval_measure` (Python `b**2` = libm
`pow`) was kept beside `compute_volumes_1d` (numpy square) "for ERR-020 bit identity". Against a `Fraction` oracle, the kept
spelling was the INEXACT one (22 of 20 000 against 0), and replaying the pre-carve capture's 414 curvilinear equal-volume
intervals under the array spelling moved 0 (control: the re-association moved 6). The identity protected only a gate against a
function retiring next step. So: find the capture the identity claims to protect, replay it with a positive control, and
test both spellings against an exact oracle before crediting "kept for bit identity".

### L-033 — An admission keyed on a family TAG: read the tag's definition first, then feed the guard every PARAMETER of the family, using a sibling method's realizer as the oracle of what is ill-posed
Not covered by L-031 (an alternate constructor of ONE type against its primary's refusals) nor the skill's anti-#4 (which
names the smell, not the probe). `[M]` 2026-09-30, ERR-094 review: I had "CP's `kind == "reflective"` guard re-admits a
partial reflector" drafted; `ReflectiveBoundary.kind` returns `"partial"` at α ≠ 1 (a hidden fourth `albedo == 1.0`), so it
was refuted by one read. The real hole was the parameter the bug report did NOT name: `ReflectiveBoundary("y")` on an
x-face was admitted by CP (k bit-equal to the x-mirror) while SN's realizer refuses it as "not a boundary law at all".
So: (1) read the tag property's body before grading what a string guard admits; (2) enumerate the family's parameters
(axis, sign, amplitude) and run each through the guard AND through a sibling method that realizes the law, whose
refusals are the free catalogue of ill-posed members; (3) the remedy is value equality with the law the method computes,
not a structural predicate (`law_permutes_ordinates` also answers True for the wrong-axis mirror).

### L-034 — When a design RE-HOMES a type to a new consumer, feed the new consumer the values the type stores today; guards written for the old consumer's blindness strip what the new one needs
Not covered by L-031 (alternate constructors against one type's refusals) nor the skill's Pattern 4 (which asks what a type
admits, not whether its stored data suffices for a different reader). `[M]` 2026-10-01, orbifold prototypes W5: decks were
to move from the face law (read by the realizer, which sees only the linear part) to the geometry (which must generate the
deck group). `SelfPairedDeck` refuses a mirror's offset and `PairedDeck` stores a unit wrap, both correctly, as Mode-12
closures for the realizer. Fed to the geometry's consumer, `close_group` of a both-faces-mirrored slab's stored decks
returned order 2 (Z2) for the true D-infinity, and the two decks were equal values. So: name the new consumer's verb,
run it on the stored values from a shipped fixture, and expect the data model to invert (store the located object; derive
the old consumer's view from it).

### L-035 — A design claiming "the key covers every class's SCHEMA" is graded by diffing, at runtime, each class's emitted part names against its declared fields; a hand-enumerated part list is a second schema the claim and its gate are both blind to
Not covered by L-028 (a census blind to quoted annotations) nor Pattern 2 as stated (it names the twin, not the probe that
finds it). `[M]` 2026-10-02, #405 P1 step 5: the encoder's schema tag is the part NAMES, and `Axis` overrode
`content_parts` to drop `generator` by omission while `Mesh1D` used `field(compare=False)`. So a field added to any of 4 of 22
classes entered neither the digest nor the tag, and the S5.3 "a part added later reds" gate read the same override. So:
(1) list `dataclasses.fields` against `content_parts()` names for every subclass (walk `__subclasses__`); (2) any exclusion
spelled by omission rather than at the field declaration is a VIOLATION, remedied with `compare=False`; (3) ask which
ladder-order dependence the override was hiding (here: ContentIdentity-before-dataclass).

### L-036 — A verdict built from several PAIRWISE consistency checks over enclosures of ONE exact quantity is graded by Helly (1-D): build the state where the UNCHECKED pair is disjoint; and an "exact" value evaluated by `evalf` is probed with a cancellation-to-zero expression
Not covered by Pattern 2 as stated (the twin here is a missing LAW, not a duplicated body) nor by L-030 (graph absorption).
`[M]` 2026-10-03, #405 P2 step 5: `ReferenceCertificate.state` checked claim∩anchor, refinement members together, and
claim∩common part; anchor∩refinement was never asked, so a 0.50 anchor and refinement members at [9.2, 10] read `Valid`.
A family of intervals shares a point iff every pair meets, so the law is ONE intersection over all enclosures per
observable. Same review: `Exact` of `cos(π/7)−cos(2π/7)+cos(3π/7)−1/2` (exactly 0, not auto-simplified) enclosed
−1.4e−191 ± 1.4e−250, excluding 0; `evalf(n, strict=True)` raises `PrecisionExhausted` instead. So: list the pairs a
consistency verdict checks against all pairs of its inputs; feed an "exact" evaluator an identity that cancels to zero.

### L-037 — A fallback `except E` around a constructor is graded by feeding it EVERY reason the constructor raises `E`, through an admitted input; a refusal that names a sibling verb is graded by building the state and calling that verb

Not covered by L-031 (alternate constructors' parse) or L-036 (cancellation probe): those find the TARGET refusal; this hunts the NON-target refusals the broad catch swallows. `[M]` 2026-10-03, #405 P2 7b.1: `evaluate` caught every `ValueError` of `Exact(...)` to read `Uncertified`; `Symbolic.of(acos(2))` is admitted, `Exact` refuses it "not real", the fallback's `float()` then raised `TypeError: complex` (HEAD named the reason). Remedy shape: the target refusal gets its own exception class at its one raise site. Second half: `ReadingCertified` said "verify it with verify_agreement"; a certificate-less reference reading an enclosure is refused by BOTH verbs — two predicates that are not complements. check: for every "use X instead" message, construct the refused state and call X.

### L-038 — A guard that ENUMERATES the members of a class it refuses (a deny-list of non-smooth constructs) is graded by feeding it a member OUTSIDE the enumeration that the downstream evaluator still accepts; one the evaluator also refuses masks the hole
Clause not covered: L-033/L-037 feed a guard the family's parameters or the constructor's raise reasons; neither says that an enumerating door's completeness is graded through the READER that runs after it. `[M]` 2026-10-03, #405 P2 7b.2.2, `Symbolic.steps`: `Contains(r, Interval)` returns `()` but is caught by accident (SymPy leaves an unevaluated `Integral`; lambdify cannot print `Contains`), which looks like a green control; `arg(r - 1)` and `atan2(r - 1, 0)` are admitted, return `steps == ()`, and lambdify evaluates them, so a float quadrature integrates across the jump with no error. Check: choose the probe so the evaluator after the door prints it (numpy-printable heads); the remedy is an allow-list of smooth heads plus the located step constructs.

### L-039 — A "retirement witness" that asserts a deleted module stays unimportable is not `retirement-audit` D.18's witness; grade it by asking WHICH two copies it keeps equal
Clause not covered: D.18 says what a witness protects (the mechanism that kept two copies equal); it does not say how to recognise a row that borrows the name. `[M]` 2026-10-03, #405 P2 7b.2.3: `test_the_retired_harness_is_gone` asserted `ModuleNotFoundError` and a renamed function's absence, and its docstring claimed "a row cannot compare outside the verbs", which is false (a hand `abs(k_ref - k_sn)` is still spellable). Check: name the equality the row protects; if there is none, it tests retired machinery only.

### L-040 — A singular case refused by an EXACT predicate on the inputs (`Σ_t == 0`, amplitude `== 1`) beside a computation whose singular quantity carries a rounding floor is graded by sweeping the parameter TOWARD the predicate's edge; the conditioning cliff the predicate cannot see is the measured cost
Clause not covered: Section 2's guard classing asks whether the machinery exists, and L-036 probes an exact evaluator with a cancellation to zero; neither says that an exact door leaves the NEAR-singular band open. `[M]` 2026-10-06, characteristic rung 3, `LineRule.transport`'s white trapped refusal: on a closed white sphere, conservation K·1 = W·1/Σ_t missed by 2e-9 at Σ_t = 1, 1.7e-7 at 1e-9, 1.3e-4 at 1e-12, 9.2e-3 at 1e-14, never refused (`I − αT` formed as 1 minus a line sum). Remedy shape: form the complement in its own digits (the loss, through `-expm1`, as the specular cycle already does), so the matrix is exactly singular at the edge and the refusal reads off it at one door. Also from that review: a type a NEW consumer reaches (`Wall`) can admit an unphysical member its old reader never produced (specular + diffuse = 2 gave negative block entries); feed the new consumer the type's admitted extremes.

### L-041 — A grading law clamped by a floor (`max(law, floor)`) is graded by replacing the law in-process by 0 and by inf; a rule identical to the rim-0 rule means the law is inert there and the floor does the work its docstring credits to the law
Clause not covered: L-040 sweeps toward a refusal's edge; X1 asks what would change a reading, but not that a clamp can silently own a law's whole range on one chart. `[M]` 2026-10-08, characteristic rung 5b: `rim_distance` on the cylinder (scaled by the slowest polar speed, about 1e-7) gave a rule identical to rim = 0 on 2 of 2 fixtures, so the y-floor `_B_MARGIN` set the grading the plan attributed to the layer. Check: monkeypatch the law's function to 0 and inf and compare node arrays per chart.

### L-042 — When a carve adds an EXACT datum beside a stored rounded one (a level pair beside b), feed the door an inconsistent pair: one value holding a quantity twice with no consistency parse is X4 inside one type
Clause not covered: Section 2 constructs illegal states of NEW fields, but does not name the "more exact second copy" shape, where every producer is consistent by construction and so no gate ever sends an inconsistent pair. `[M]` 2026-10-08, rung 5b round 2: `ConcentricPartition.chord(line_b0, level=(2, 0.5))` was admitted and the traversed length went from 4.0 to 1.0. The levels were also parallel arrays, permuted by hand in `ordered()`. Remedy shape: a consistency parse at `at_level`, to the stored copy's resolution.

### L-043 — A carve that moves a body from one method to another (a property's body into a memoised method, the property now a one-line read) owes a census of `.. implements:: :by:` directives and prose naming the OLD holder; the graph keeps the equation on the shell
Clause not covered: `retirement-audit` B.9 greps `:eq:` citers of a labelled equation; it does not name the `:by:` target of an `implements` directive, which resolves silently when the old method survives as a shell, so no build warning and no `dead_references` hit fires. `[M]` 2026-10-10, #592: `characteristic-door-gauge`'s `:by:` still named `CharacteristicDerivation.answer` after the gauge arithmetic moved into `solve`; `provenance_chain(solve)` would return no equation. Check: `git grep -n ':by:.*<Class>\.<old>'` and the prose "the ``<old>`` property resolves …" after any body move.

### L-044 — A tolerance constant keyed on a STRUCTURAL label ("one-level needs ratio √2, two-level holds at 2") is graded by asking what numerical variable actually sets the error, then running the "safe" label's path at that variable's low values
Clause not covered: L-041 swaps a law for 0/inf; X1 asks what changes a reading; neither says that a constant's rationale can attach it to the wrong axis while every shipped resolution hides it. `[M]` 2026-10-12, P3 step 3e: `ONE_LEVEL_RATIO` was keyed on "one level", but the two-level inner rule is the same Gauss-on-graded-intervals construction, so its error is set by node count: `_to_end` at inner_points 8 missed 5.8e-13, at 4 missed 1.0e-6 (the tree ships `TransportResolution(4,4,4)`). Also from that review: a family axis told from a per-line axis by SHAPE alone (`speed` (V,) vs (V,1)) is admitted when V equals the line count; construct V == L.

### L-046 — A memo that moves a cached_property downstream but keeps writing `instance.__dict__[<old attribute name>]` resurrects the retired spelling, and whether it works depends on call order; probe `hasattr(obj, old)` before and after the first build
Clause not covered: `retirement-audit` A to E searches text and graph for surviving REFERENCES. None of them says that the retirement mechanism itself can keep the old ATTRIBUTE alive. On an interned object it then reads green suite-wide. `[M]` 2026-10-19, E′ wave 2 M3: `frame.analysis` was absent before `FrameAnalysis.of(frame)` and present (the same object) after; `angular_frame(L)` is interned per (rule, L). Remedy shape: a namespaced slot, as `HarmonicFrame._UPGRADE_SLOT` already does.

### L-045 — An independence gate written as a SUBTRACTION (`modules(oracle) − modules(allowed import)`) is graded by measuring the subtracted closure and injecting a code-under-test module that lies INSIDE it; a control outside the closure proves nothing about the blind set
Clause not covered: L-038 probes an enumerating deny-list with a member outside its list, and X1 demands a positive control, but neither says that an allow-by-subtraction gate is blind to everything the allowed module drags in, so the author's control (chosen outside) reds while the shared upstream passes. `[M]` 2026-10-17, #405 P3 concept 1: `orpheus.numerics.traced_memo` loads 76 orpheus modules (the whole eager `orpheus.numerics.__init__` plus `geometry.boundary.*`), so an oracle copy importing `orpheus.numerics.quadrature` or `geometry.boundary.SpecularReturn` added 0 modules; `_corroboration.references_in` (AST, own source) caught both. Rider: the same closure is the oracle's invalidation cone (79 pinned files), so a "no edit to the code under test regenerates it" claim is falsified by the same count.

### L-047 — A carve that mints an intermediate class (`GSpace` between `Manifold` and its families) is graded by asking, for each method placed on it, whether the method is TRUE of the broader class; a group-free verb that calls it then refuses legal input outside the new class
Clause not covered: L-033 feeds a tag-guard every family PARAMETER and AP18 (ii) asks whether a type refuses correct output, but neither says that the placement of a helper on a narrowed class silently narrows every verb that reads it, including verbs with no stake in the narrowing. `[M]` 2026-10-19, S5: `coordinates` (point identity, a fact of every manifold) sat on `GSpace`, so the group-free `relabelling_to` raised `TypeError ... not a G-space` on two permuted `EnergyGroups` measures. Probe: feed each group-free verb a measure on a non-member of the new class.

### L-048 — A contract a carve keeps on a value type through a RUNTIME-ONLY channel (a `**kwargs` forward, a keyword known by its string) is graded by routing the same object through the production ADAPTER that consumes that contract and comparing; the two can disagree while each one's own gate is green
Clause not covered: L-037 builds the refused state and calls the suggested door, and X4 asks for the shared upstream, but neither says that a side channel invisible to the type system has a second decider downstream (an adapter that classifies the object by type and never asks the channel). `[M]` 2026-10-20, S2: `(2A).inverse().apply(b, initial_guess=x0)` seeded the inner solve with `2·x0` (gate c30 green, typed `Any`), while `seeded_inverse(2A)` classed the one-term combination as an exact closed inverse and dropped the seed (`None`). Probe: grep the keyword's consumers in the driver layer, then feed one object to both doors and record what reaches the inner. Rider: a SECOND normaliser that unwraps the same shape (`composition` unwrapping a one-term combination) must share the first normaliser's collapse predicate. Probe it with a spaceless term bound by an absorbed zero: `A @ (I + Z_W)` was accepted on V.

### L-049 — A carve that moves a homomorphism (a `match` over the algebra's constructors) downstream but leaves its capability FLAG's recursion upstream has two spellings of one structural induction; probe with a subclass that overrides the flag at a node the `match` intercepts first
Clause not covered: L-048's rider asks a second normaliser to share the first one's collapse predicate, and Section 2 constructs illegal states, but neither says that a dispatcher keyed on TYPE, sitting beside a flag that subclasses may override, answers differently from that flag. `[M]` 2026-10-20, S3: `FusedAtom` subclass with `is_assemblable → False` reported False, while `assemble()` emitted anyway (the arm matched the type and read a fresh `expansion()`, 3 builds against 1 cached); an atom's own `assembled_matrix` was unreachable. Probe: for each `case T():` arm, subclass T, flip the flag, and call both the flag-routed door (`dense`) and the type-routed one (`assemble`).

### L-050 — When a ruling DERIVES one field of a value to make it unspellable (the realisation's gains), apply the same test to every SIBLING field of that value; a sibling still handed in freely is the same defect the ruling just closed, and is graded on the face that does not check it
Clause not covered: Section 2 constructs illegal states one type at a time, but nothing says that a derivation ruling on one field is the template for its siblings, or that a value with two faces (one promising, one best-effort) is probed on the best-effort face, where nothing checks it. `[M]` 2026-10-20, S4: gains were ruled derived, while `Richardson(preconditioner)` stayed free; `GreenOperator(D, N, Richardson(seeded_inverse(D2)))` gave a `driver()` record with `converged=True` and a 15.5 % error, while `apply` raised. Probe: build the realisation from a neighbouring split, then read both faces. Check whether the math lets the field be free (a Krylov left preconditioner is free; a Richardson P must represent M⁻¹).

### L-051 — A subclass that re-sources a value by overriding the DERIVED accessor (`_resolved_metric`) rather than its storage fields is graded by censusing every reader of those raw fields and composing the subclass through each one; a sibling builder that reads storage bypasses the override silently
Clause not covered: Section 2 spells illegal states one type at a time, and L-034 feeds a re-homed consumer the stored values, but neither says that an override placed on the accessor leaves every raw-field reader (a product builder, a serializer) answering from the now-empty storage. `[M]` 2026-10-21, S6a: `DualSpace` carried G⁺ only in `_resolved_metric`; `_tensor_product_factored_metric` read `f.axes/f.metric/f.inner_product_weights`, so `V.dual() * W` paired 385.0 against 163.25 (the dual factor read Euclidean). Probe: `grep '\.<field>\b'` excluding `self.`, then build the composition. Rider: a cached involution seeded through `__dict__` beside a second public constructor is overwritten by the stray instance; call the second door, then test `V.dual() is d1`.

### L-052 — A SPECIFICATION that lists algebraic identities as gates (`e + x == x`, `1·x == x`, `(a+b)+c == a+(b+c)`) and ALSO keeps a non-normal spelling of a value (two digests, one realization; a leaf with no content identity) is graded by instantiating every listed identity on exactly the kept spelling, before any code exists; a normal form that canonicalises on `+` falsifies the identities on the value it canonicalises away
- `[M]` 2026-10-22, wave-2 cold read: the normal form dropped zero weights, so `Vacuum + AlbedoBoundary(0, S)` normalised to `Vacuum` while decision 4 kept two digests, and the digest SORT raised `ContentlessError` on the open-sampler inflow the same section admitted as an "irreducible" term; both were in the spec's own gate list. Neither the drafts nor the two attacks had run the identities on the edge value.
- check: for each identity the spec lists, substitute the value the spec deliberately keeps outside the normal form (the twin, the contentless leaf, the α = 0 point) and the value with no content identity; read `ContentIdentity.__eq__` (`NotImplemented` across types; `ContentlessError` on a callable field) before believing "sorts by digest" or "merges equal units" is executable. Then ask whether ADMISSION also splits on the twin (a certification run at the degenerate parameter).
- tell: "two digests, one realization" beside an identity gate written with `==` on declarations; a section that records a value's contentlessness and an algebra two sections later that sorts by content.

### L-053 — A spec's "the new type builds with the EXISTING builders" is graded by diffing each builder's live SIGNATURE against the new type's parameter list; a builder keyed on the UPSTREAM datum re-derives the downstream one the new type holds, and a "retained helpers" list beside types that re-spell them is the twin's permanent home
- Clause not covered: L-034 feeds a re-homed consumer the stored VALUES, L-050 probes sibling FIELDS, and `retirement-audit` audits what is DELETED; none says to read the signature of what a spec says it will REUSE, nor to check the retention list against the new types. `[M]` 2026-10-22, wave-2 recheck: 2.6 said `ScaledOrdinatePermutation(permutation, ...)` builds through `_deck_kernel`, whose live signature takes `motion` and derives the permutation inside, so "one computation, not a certification beside a second derivation" (2.5) and "reuse the builder" (2.6) could not both hold; the L4 brief said "copy their bodies", and 2.6 listed the same three builders as RETAINED at S2b with no 7.2 row, so the divisor change the carve itself makes (R-11) would land in one of two Lambertians.
- check: `sed -n` each named builder's `def` line; for each new-type parameter ask whether the builder TAKES it or RE-DERIVES it from something upstream; then grep the retirement table for every "retained" name and ask what body it keeps beside the new type. Prototype the reuse on the live object the new type would read (here `outflow_space(face).inner_product_weights` against the re-derived `cos_w`: bit-equal 14 of 14), so the remedy carries its carry proof.
- tell: a brief saying "copy their bodies, do not edit X" beside a section saying "builds with the existing builders"; a helper listed as retained whose docstring describes the exact arrow the new type now owns.

### L-054 — A field PARSED in `__post_init__` into a richer type than its annotation (`face_roles: Mapping` stored as `FaceRoles`) is graded by running pyright against the downstream Protocol the PLAN already names, before the slice that writes the Protocol; the runtime gates are blind to it by construction
- Clause not covered: section 4's typing instrument is "pyright at the consumer", but on a slice review the consumer does not exist yet, so nothing prompts the check. `[M]` 2026-10-23, wave-2 S1: every runtime gate green, `mesh.face_roles.tags` a pyright error, and `Mesh1D` rejected by a scratch `BoundaryCarrier` Protocol (`face_roles -> FaceRoles`, plan decision 51) that S2 would have written against it.
- check: for each new attribute a later slice names in a Protocol or signature, write that Protocol in a scratch file and pass the slice's carrier to it under pyright, with `extraPaths` set to the worktree. An `unnecessary type: ignore` on a keyword only the worktree defines proves pyright resolved the worktree.
- tell: a `.method` reached on a field whose annotation is the input type; a plan sentence "X already holds Y (after S1)".

### L-055 — A closed `Union` of named classes replaced by a structural `Protocol` (to break an import cycle) is graded by passing a NON-member to the constructor under pyright, with the HEAD union as the positive control; a Protocol of generic members (`domain`/`apply`/`solve`) admits every conformer, so the static refusal the union carried is gone while the docstring still names the family
- Clause not covered: section 4's "a typing claim by pyright run at the consumer" grades claims the diff MAKES; it does not say a re-typing that keeps the code green can silently WIDEN what the old type refused. `[M]` 2026-10-25, nested-cycles review: HEAD's `SweepInvertible` union rejected `SweepOperator(DiagonalOperator)`; the new `ScheduleTriangularForward` Protocol accepted it and `InverseOperator(...)`, 0 errors, while the module docstring said "its ctor guard is the protocol".
- check: probe file OUTSIDE any pyright-excluded tree (`scratch/` is excluded here: an in-tree probe prints a clean 0 on everything, including `x: int = "s"`); `extraPaths` to the repo; one non-member call against the HEAD copy (must redden) and against the new type. Then ask whether the Protocol has a member that only the family carries; if not, the remedy is a nominal marker base the members inherit.
- tell: a Protocol named for a property (triangular, invertible, positive) whose members are all generic verbs.

### L-056 — A tool that "reuses" an owner's guarded parts is graded by asking whether it calls the owner's DOOR or re-assembles the door from the parts; a name-presence gate ("tools/ names `FORK_MEASURED` and `_fork_unsafe`") certifies the re-assembly and reddens on the remedy. A consumer that classifies the producer's refusals by message text is graded by feeding it one refusal with its path spelled both ways
- Clause not covered: section 4 names an instrument per claim kind but not for "X is reused, never re-spelled"; and an AST shingle sweep (the stand-in when the graph predates new files) sees only TEXTUAL twins. `[M]` 2026-11-01, cone store B1: the shingle sweep's top pair was 0.40 (a checkout twin); the fork door, the settled predicate (same comparison, different reference time) and two pin decoders (already disagreeing on `DataPin` paths) all scored below 0.2 and were found by reading. `cone._unknown_reason` dropped a non-first-party refusal with an absolute path and kept the same refusal as "unknown" with the relative path the producer actually emits.
- check: for each ruling phrase "reused, never re-spelled", find the owner's single function for the composition; none means the owner must mint it, and every gate asserting the PARTS' names is rewritten to assert the door. For a string-returned refusal or reason, list the producer's raise sites and feed the parser each message, path relative and absolute.
- tell: a gate that passes on an import nobody calls (`__all__` re-exporting the owner's function "so it is visible").

### L-057 — A centralised act/admit primitive whose CALLERS each choose the fallback for an absent end has centralised only the bound half; grade it by composing two consumers across an unbound end (`A⁻¹(A v)`) and the forward/transpose pair of each
- Clause not covered: section 2 builds illegal states per type and section 4 runs "every site that enumerates it", but neither says that the DEFAULT for a missing argument is itself a spelling of the concept. `[M]` 2026-11-02, #683 review: `SparseAssembledOperator` defaulted an unbound end to `R^n` (1-D), `MatrixInverseOperator` to `R^basis_shape`; with `domain=V(2,2)` and codomain unbound, `A.apply(v)` returned `(4,)` and `A⁻¹.apply` of it raised `NotInCoordinateSpace`, while `A⁻¹.T` returned `(2,2)` where `A`'s codomain is `(4,)`. Every gate was green.
- check: grep each `X if end is not None else <default>` beside a call to the new primitive; build one operator with exactly one end unbound and run `inverse(forward(x))` and `transpose(forward(x))`.
- tell: two consumers each with a `#: the charts ... else ℝ^…` comment, worded differently.

### L-058 — A DESIGN that re-declares an operator's ends (no code yet) is graded by building the re-declared operator from today's objects, calling today's doors (`.H`, `.dual()`) and reading the matrix; then by checking the functor's distribution over any new space object (its `.dual()` must be a space whose own dual is the object)
- Clause not covered: section 4 verifies remedies "against the live tree" for an artefact that exists; it says nothing about a design whose subject is a future type signature. `[M]` 2026-11-11, #707 W5: re-declaring a condensed `V → V` atom's codomain as `V.dual()` made `.H` compute G⁺AᵀG⁺ (8 % off) and `.dual()` bare Aᵀ (59 % off), so no door computed the transport adjoint and the design named none; a ten-line probe (`scratch/true_ends/review/elegance_probe_h.py`) showed it. The first remedy I wrote ("the density chart D; `D.dual()` is V") broke the involution, because `OperatorProduct.dual` distributes and its intermediate is `D.dual()`: a chart on one side forces its mirror chart on the other.
- check: (1) a stand-in `LinearOperator` with the proposed ends, every door called, its matrix compared with `allclose` to the intended formula; (2) for every new space object X, compute `X.dual().dual() is X` on paper through `_make_dual`, and the intermediate space of `(κ ∘ A).dual()`.
- tell: a design sentence "the X map, with conversions" that names no site for the conversions.

### L-059 — A homonym guard on a retirement leg that asks "does the owner STILL bind this name to the retired object" is graded by running the leg on a PARTIAL retirement (definition and re-export deleted, one consumer left): the guard's premise is false in exactly the state the leg exists to catch
- Clause not covered: section 2 constructs illegal states of the code under review and L-045 probes the blind set of a subtraction, but neither says that a guard conditioned on the presence of the thing being retired is self-disabling after the retirement. `[M]` 2026-11-20, ontology W0 engine (final4): 1.5's ancestor-import leg counted `from <package> import NAME` only when the package `__init__` still bound NAME to the row's module; with the re-export deleted, 4 of 4 leftover ancestor imports of `compute_volumes_1d` went unread (`scratch/ontology/w0/spec/final4/elegance_engine_roles/copy2/`).
- check: for every leg with a "counts only when" condition, build the post-retirement mutant and require the leg's own findings to survive; the homonym test is "binds a DIFFERENT object", never "still binds this one".
- tell: a guard whose condition names the object the gate is retiring.

### L-061 — A call-site mint `space.member(np.asarray(x.values))` is graded by asking whether `x` was ALREADY a typed member of that space; a structural gate "the argument is a `.member(` call" certifies the strip-and-re-mint
- Clause not covered: section 2 constructs illegal states and L-060 calls verbs with typed elements, but neither says that a "typed operand" retype can throw away a type the producer already returned. `[M]` 2026-12-08, N09 HP6: `Solution.read` did `flux = np.asarray(self.scalar_flux.values)` then `phi.member(flux)`; `scalar_flux.space == bulk_space`, `evaluate(self.scalar_flux)` bit-equal 18 of 18, and only the typed path refused a same-shape member of `phi.dual()`.
- check: for each `.member(` at a consumer, trace the argument one hop up; if it is `.values` of a typed object, compare the object's `.space` with the minting space and evaluate the typed object directly, then feed a same-shape alien member to both paths.
- Tool rider (L-012's recipe), measured with two variables changed at once: ABSOLUTE `include` paths into `.claude/worktrees/...` read "No source files found"; a symlink of the worktree into the config's directory with RELATIVE includes through it read the files (a control file in the include proves it). Which variable mattered is unmeasured. The session scratchpad is SHARED with parallel reads: use a dir named for this read, never a generic one (`pr/` was another agent's).

### L-063 — A ruling that KEEPS a carrier on a derived space (a completion, a restriction) is graded by minting on the derived space at EVERY hub and reading `derived.member(c).space == derived`; a closure carrier that ignores the space it is handed mints into the parent
- Clause not covered: L-061 traces a `.member(` argument one hop up, but not the minting space of the result; a "keeps the carrier" ruling reads true ("mints the members its sum minted") while the members are the parent's. `[M]` 2026-12-11, N11a build review: SN's `composite_mint(lambda space: _zero_full_field(self))` made `V.euclidean().member(c).space == V` (diffusion's carrier used `space`: `== E`), so R48's "inclusion" was the identity into `V`, and the sum's `norm` admitted `V`'s member while `coordinates_of` refused it.
- check: per hub, `type`, `.space`, and each block's space against the derived space's leaves; then feed the parent's own member to the derived space's `norm` and `coordinates_of` (two doors that disagree is the tell).

### L-060 — When a base becomes abstract over arms, call every CONCRETE base member with each arm's own TYPED element, never only with bare arrays; an identity leg keyed on a nominal class one arm's element does not inherit is a tensor-only body hiding on the base
- Clause not covered: section 2 builds illegal states, and L-047 asks whether a method placed on a narrowed class is true of the broader one, but neither says that a verb probe written with bare arrays sees only the shape leg. `[M]` 2026-12-06, N07 c5: 23 base verbs probed with `np.ones(shape)` all answered on both arms. `leading_coordinates_of` keys its identity leg on `isinstance(x, Member)`, and the sum's typed element (`FullField`) is no `Member`, so `V.zero()` was refused as "an array of shape ()" while `coordinates_of` (which the sum overrides) admitted it.
- check: for each concrete base member taking an element, build each arm's production element (`space.zero()` on a production full field, not a fixture sum without a carrier) and call both membership verbs and one consumer (`act_on_flat_coordinates`).

### L-062 — A design that re-sets one coordinate of a structured value by hand (a slot's variance) is graded by listing every sibling field defined RELATIVE to that coordinate (the subquotient is chart-relative) and building the input where "kept" and the group law disagree; a production census of 0 such slots certifies nothing about the law
- Clause not covered: section 2 builds illegal states, and L-050 asks a derived field's siblings to be derived too, but neither says that a field can be legal and still wrong after a sibling it is relative to moves. `[M]` 2026-12-11, N11 opening: "axis and subquotient kept" in `Factor.functions()` failed the specification's own idempotence-under-dual row on its own trace fixture; production had 0 of 70 integrated quotient slots, so every production probe was green.
- check: express the hand map as an element of the group's orbit (here the Klein orbit's `(FUNCTION, DENSITY)` element, i.e. `_density_partner()`), and run "kept" against it on one input per chart.
- Rider: a sum-level label set (`formed_labels` as a union) fed back to the summands is the same shape: a per-leaf fact projected onto a lossy set. Build the sum whose summands disagree on the label.

### L-064 — A claim that a membership check's SCOPE is "a mathematical fact" (it refuses alien A, accepts alien B "correctly") is graded by building the OTHER factorisation of the same quantity, the one that pairs before it integrates, and running both aliens through it
- Clause not covered: the definition's §2 builds illegal states, and X3 rejects prose that the code does not assert, but neither says that an acceptance can be produced by the ORDER of the composition (integrate, then pair) and by a bare input door, and then be written up as mathematics. `[M]` 2026-12-11, N11b opening: `<1_E, R N phi>` computed through a per-group member accepts an operator bound on the spatial alien; `integral_pullback_covector(N)` applied to the typed flux is the same number to 2.5e-16 and refuses that alien.
- check: move the operators across the pairing (`<w, T x> = <T^T w, x>`) and call the existing pullback primitive. If the transposed form refuses what the design accepts, the acceptance is a residue of the design's factorisation, and the doc text and any gate that pins it as "correct" are MUST-FIX.
- Rider: count the instrument leaves that no control moves, per edit (`r1`-style set difference over the stored mode outputs). A byte-identity "92 of 92" over leaves that no control in the edit's class has moved is not evidence for that edit.

### L-065 — When identity is CONTENT and a stored object has subclasses, mint the same content through two constructors (the specialised factory and the base's raw/pair constructor, plus the identity completion `with_form(form)`) and offer both equal values to every reader that gates on `isinstance(stored, Subclass)`
- Clause not covered: §2 builds illegal states and L-060 checks identity legs keyed on a nominal class, but neither says that equal values whose stored objects differ in CLASS make a content-keyed cache answer by insertion order. `[M]` 2026-12-14, N12 #794: `Axis.of_quadrature(q) == Axis.of_measure(<plain DiscreteMeasure, same pair>)` and `A.with_form(A.form) == A` on 3 of 3 rules, while two sweep readers refuse the plain one (`isinstance(formed, Quadrature)`).
- check: AST-census `isinstance`/`match` on the stored object's subclasses; for each, build the equal-content twin by the other constructor and call the reader. Remedy shape: the class is a function of content at the one constructor.

### L-066 — When a carve WIDENS a population (a law admits members a table refused), re-run every shape-keyed discriminator and every remaining admission door on the new members
- Clause not covered: §2 classes a guard as debt when its machinery exists, but does not say how to measure that when the same diff makes the machinery generic, and no clause asks whether a width- or shape-keyed dispatch still tells its cases apart on the members the carve has just admitted. `[M]` 2026-12-16, U3b: the "told apart by width" chart/base dispatch went from 0 to 7 of 46 colliding entries. The sphere admission table refused 5 groups whose chart, with `_admit` bypassed in process, derived exactly (pi of s = id, 0 invariance error), and two different domains shared the name "D^2|half".
- check: (a) for every `width ==`/`shape` dispatch in the edited class, count the collisions over the new population; (b) monkeypatch the admission door to a no-op in process and run the derived maps on the members it refuses. If they answer correctly, the door is a second door for the edge that the derived verb's own refusal already guards.
- Rider (U9a, 2026-12-19): the same widening applies to a NUMERIC band carried over from the old class. `Mesh1D`'s `np.spacing(c·T(r))` unit assumed `r >= 0`; once applied to every axis of a box, a cell with a negative upper edge has a negative unit and admits any measure (5.0 against 0.42, `[M]`), and a cell ending at 0 has a denormal unit and refuses 1 ulp. check: feed every carried-over tolerance the sign and zero range that the old population never had.

### L-067 — A "redundant branch" verdict is checked shape-exact and against provenance before it is graded
- Clause not covered: §4 leg 3 asks for the remedy to be verified against the live tree, but nothing says that the equivalence probe of a "delete this special case" remedy must compare SHAPES as well as values, or that "the unit left it" must be checked against `git show <base>` before it becomes "the unit wrote it".
- Case (U3d, 2026-12-17): my first identity probe of the head's `by.is_trivial` branches reshaped its outputs (`.reshape(1, -1)`) and reported "only one value moves"; the advisor caught that my own earlier probe showed a shape move on every 1-D trivial base. A shape-exact rerun (pristine vs mutant, `(n,)` and `(n, w)` inputs) found 5 of 10 quotients move shape, bitwise-equal values. The same draft called an ordering bug a "regression" from reading the base source only; a `git archive` run confirmed it.
- check: a branch-deletion probe prints `shape:hash` per output for each input rank, on both trees, and is diffed; a "regression" or "the unit wrote" claim carries a run or a `git show <base>` grep.

### L-068 — An interim that keeps an "upgrade door" (old type to new) and a "given-object" member is graded by posing ONE problem both ways (old object, and the door's output) and reading every consumer that still reads the given object; feed the door the old type's labellings the new type cannot represent
- Clause not covered: L-065 mints equal content through two constructors for `isinstance` readers, and the oracle and an unchanged suite certify the old input path only; neither says that a consumer left on the given object MASKS a non-injective upgrade, which surfaces only when the same problem is posed through the door's output. `[M]` 2026-12-20, U9b step 1: a `Mesh1D` with labels `[1,1,0,0]` read 77.89 given old and 90.09 given `structured_of` of it (the door renumbers labels; `Solution.read` read the given mesh). A region in two runs became 3 regions, and the 2-D and 3-D refusals flipped to values.
- check: for each consumer that reads the given object, solve once with the old object and once with `door(old)`, then compare the reads. The old type's labellings to feed: out of order, disconnected, and repeated material.

### L-069 — A carve that places a "metric-free" object (identity, zero) on metric spaces is graded by comparing `(c·X).H` with `c·(X.H)` on a SINGULAR-metric space, through the path the ruling names, on the tip and a base copy, and reading the space's norm of the difference
- Clause not covered: L-058 calls an operator's doors on a re-declared op; neither it nor §4 says that `.H` linearity breaks where one node short-circuits (`adjoint` returns `self`) and its sum does not (it goes through `♯∘dual∘♭`), which is invisible on an invertible metric. `[M]` 2026-12-20, W2a A2: `((2.5 I).H + B).apply` read 4 where the base read 9 on the kernel slot of `DiagonalMetric([4,0,1,2])`, with space norm 0. Probe the explicitly placed object AND the ruling's own path, because the advisor caught that I had probed only the first. Separately, D4's content identity failed even on a Euclidean space (`(2.5I).H + B != 2.5 id_V + B`).
- check: the norm of the difference decides whether this is a change of representative (lead with the identity leg) or a change of element (MUST on value).

### L-070 — When a VERDICT selects between two VALUE paths (law or door), feed the verdict's admit-by-boundary state into the value path; and probe an inverse-descent law with the structure forced on EACH side
- Clause not covered: §2 classes a guard as a scope boundary and checks only that its edge is well formed; it does not say that a boundary admitting in a verdict becomes a VALUE hole once that verdict picks the arithmetic. `[M]` 2026-12-21, W2a A3/A5 prototype: an undecidable leaking left factor was admitted, so the fold took the product law, and the result was wrong by 0.35 through the real route and by 9.26 on a partial identification. Taking the value at the ends gave 0.0, and 365 of 365 census values were bitwise.
- check: for every "admit and count" leg, build an admitted atom that violates the property, put it where the verdict chooses a value path, and compare the value with the oracle. For a law like `Desc(A^-1) <=> Desc(A)`, generate random maps with the structure forced on the forward AND on the inverse, for both inequality directions of the kernel dimensions (the advisor caught that I had run one direction only).

### L-071 — A gate that compares a value with a hand composition "to k eps because the in-process composition is not bitwise" is graded by rebuilding the comparator in the value's own normal form; and a wrapper property that a fold recurses past is graded by deleting it and counting reds
- Clause not covered: §4 leg 3 asks for the remedy to be verified against the live tree, and X4 flags a self-comparison, but neither says that the operator algebra NORMALISES a hand-built comparator, for example by hoisting a one-term coefficient out of a word, so that "not bitwise" is a property of the comparator's normal form and not of the process. Nothing says either that a stamp placed on a wrapper is dead when the fold that reads stamps recurses into that wrapper first.
- `[M]` 2026-12-21, W2a A3/A5 specification: 4 of 365 rows differed by up to 5.6e-17. The cause was `lo @ (0.3 W).dual() @ ra`, normalised to `0.3·(lo Wᵀ ra)`, against the adjoint's `lo(0.3·Wᵀ ra x)`. A rebuild of the population plus a reversed order moved 0 of 365. The `_DualOperator` stamp deletion reddened 0 of 418 key rows. The "2 rows" the specification claimed came from a superseded design's measurement.
- check: (1) print the comparator's normal form (`type`, `terms`, `factors`); (2) recompute the value on a rebuilt population in reversed order; (3) for each property a design adds to a wrapper, mutate it to `None` under a pytest plugin, with a control test that proves the plugin is active.

### L-072 — A "one fold, one door" claim is graded by tabulating every OVERRIDE of the verb against every door (predicate, method, direct constructor), per arm, including the concept's `twin`-role classes; a nominal row (`isinstance(op, CanonicalMap)`) misses the twin
- Clause not covered: L-049 compares a type-keyed dispatcher with an overridable flag; it does not say that the overrides of the verb ARE doors that bypass the fold, nor to look for the twin class outside the nominal lineage. `[M]` 2026-12-21, W2a A3: `ZeroMorphism` (role `twin`, not a `CanonicalMap`) from `f - f` read posed False, `.H` built, the constructor raised `AcrossPairing`; at base all three agreed. The gate's only fixture was one atom kind.
- check: `def <verb>` census; for each override and each arm, build a reachable instance (arithmetic on a production leg: `f - f`) and print the three doors side by side; run the same script on a `git archive` of the base to separate new from inherited.

### L-073 — A boundary tag whose measurement reads "X is refused on 0 of N" is graded by measuring the COMPLEMENT (is the wrong operand admitted?) and by reading the sibling arm's body for the machinery the tag says is missing
- Clause not covered: §2 classes a guard by the machinery it names, but takes the tag's measurement as given; a one-sided reading (own member refused) hides an inverted door (alien member admitted). `[M]` 2026-12-22, W2a A3 amend 3: `SCOPE-BOUNDARY[W4]` said the label arm "does not tell the two adjoints apart" (own member taken 0 of 13); `LabelIdentification.raise_` asked membership of `space` where its input lives in `partner(space)`, so the wrong member was taken 24 of 24. The whole arm's body, ten lines above, already asked the partner, with a comment saying why.
- check: for every tagged gap, tabulate {own, alien} x {arm}; then diff the arms' bodies and ask whether one derives from the other (`raise_(V) = lower(partner(V))`), which removes the arm instead of patching it.
- Rider (W2a A5a, 2026-12-22): tabulate {own, alien} x {arm} x {VERB}. The repair of `raise_` left the same inverted door on `apply_transpose` (label arms: own refused 4 of 4, alien admitted 4 of 4), one unit later and under a docstring that proves "transpose is apply" by `V** = V`, true on the whole arm only. The advisor caught that my probes had used bare arrays (L-060 already says not to). And after two classes merge into one, re-read every law sentence whose subject was "the leg": its silent referent was the OPPOSITE class.
- Rider: a value rule guarded by "where the ends coincide" is a law missing its general end: solve for the space that makes the ends coincide always (`adjoint_end(V)`) before accepting the fallback.

### L-074 — A specified VERDICT that is not built yet is graded by writing its table as a replica fold and patching it over the PRODUCTION driver, reading verdict and application count at two mesh sizes; and a law's premise is read on the production object that uses it, not on random maps
- Clause not covered: L-070 feeds the verdict's admitted states into the value paths; it says nothing of the verdict's cost, nor that a law can agree with the exact test on every random map while its premise is false on the one production class it serves. `[M]` 2026-12-22, W2a A5: the kernel test at `k + 1` applications was measured at `k <= 16` and read 5125 applications in one 16x16 adjoint solve (`k = 1024`); the inverse law held on 216 of 216 maps, and the SN sweep is its forward's inverse on the quotient only (round trip off by 3.9 on the zero-weight slots).
- check: also run each table row that says "no data -> the good verdict" (an undeclared end) on a composite whose own data IS declared; and test a "relative to another X it is not a law" mutant for whether the law is true there too (then the mutant cannot redden).

### L-075 — A theorem's premise that a spec "asserts" by a FLAG is graded on every class that answers the flag True, and on the composites the algebra mints from them; proposing the theorem yourself does not exempt it
- Clause not covered: L-074 reads the premise on the production object the law serves; it does not say to enumerate who can REACH the law through the flag. `[M]` 2026-12-22, W2a A5b: my own rule "exact inverse: forward descends + equal ranks" was accepted and written with `is_invertible` as its injectivity; `L + C` answers True with 224 kernel vectors sent to 0, and `OperatorProduct.inverse()` wraps any word of flagged factors, so `(Y @ (L+C)).inverse()` is proven to descend and leaks 0.48.
- check: list `def is_X` bodies that `return True`; build a word of one of them with an injective leaker on each side; run law and oracle in both directions. For a memo or an equality claim: hash every object, mint the same thing twice, drop the first, and vary what `==` ignores (`compare=False` fields).
