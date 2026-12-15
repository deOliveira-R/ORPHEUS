# Workflows — phases, briefs, and the return contract

The always-on core ([rules/workflows](rules/workflows.md)) carries the roles,
the six invariants and the seven workflows as one-liners. This page carries
what an agent needs when it is inside one: the phases in detail, the brief
template, and the return contract. It replaces the retired
`subagent-handoff-protocol` skill, which was written for a harness in which a
sub-agent could not dispatch another; since at least Claude Code 2.1.261 (measured; see History) a sub-agent
can, up to three layers deep, so inter-agent coordination is a tool grant, not
a relay protocol. The relay's block formats survive only as the `NEEDS:` return
contract below.

## W1 — Build a capability

| phase | key agent | supports | gate | on failure |
|---|---|---|---|---|
| P0 context | orchestrator | explorer; literature-researcher when the formulation is published | the theory page's Key Facts read; the Nexus briefing run | — |
| P1 verification design | **test-architect** | explorer | a spec whose every gate names the input in today's tree that it rejects (its first red) | redesign before P2 |
| P2 build | **method-implementer**, or the main agent for a surgical carve | explorer, literature-researcher, numerics-investigator when a probe is needed; cross-domain-attacker after the first pass | scope suite green; the spec's gates land with the code | the implementer fixes; a second probe is a new dispatch, not a re-brief |
| P3 review, in parallel | **qa** and **elegance-enforcer**, dispatched by the parent on the artefact | explorer | qa: the implementation attacked in hindsight, each landed attack classed NUMERICAL, ARCHITECTURAL or BOTH; elegance: structure, and the illegal states the types still let it spell; every violation with its three legs (what, which pattern, the remedy). The parent merges: qa's ARCHITECTURAL findings resume the elegance-enforcer by name for the type that closes each; the enforcer's constructed illegal states go to qa or the test-architect as boundaries to test | any red resumes the implementer by name with the findings |
| P4 documentation | **archivist** | explorer | theory page, derivations, changelog; `sphinx -W` clean; `dead_references` 0 | archivist iterates |
| P5 close-out | orchestrator | — | the four lists of `tools/ci/gate_lists/` green in both interpreters, `-O` and plain, before the branch is integrated (a refusal under `if __debug__:` is stripped by `-O` and raised in CI's plain job; measured 2026-12-15, unit N12 of #794: every `-O` run green, three rows red in CI); issues closed or filed; retirement audit run; one commit per landed unit | — |

## W2 — Wrong answer

**numerics-investigator** starts from the failing node of the test graph (the
brief names its pytest id, and the campaign's verification spec when one
exists) and returns it LOCALISED or surfaces the hidden node or edge the graph
lacks, by the probe cascade (drop one complication at a time to the minimal
reproducer); it may call test-architect for the permanent
test and literature-researcher for the reference formulation. The fix lands
(implementer or main agent). **qa** and **elegance-enforcer** review the fix in
parallel, dispatched by the parent: qa with a mutation that re-introduces the
defect and requires a red, classing the defect NUMERICAL or ARCHITECTURAL; the
enforcer because a fix is where a patch replaces the structural repair, and an
ARCHITECTURAL defect is closed by a type, not a guard. The parent merges the two
as in W1-P3. **archivist** writes the ERR entry
and the theory-page note. Close-out as W1.

## W3 — Surgical carve

The main agent writes, with the user steering step by step; `method-implementer`
is not dispatched. explorer enumerates the blast set by contract (every site
that depends on the interface, most of which spell no symbol). **test-architect**
designs the gates and re-baselines per `vv-principles`' three criteria. Review
as W1-P3; **archivist** for the changelog.

## W4 — Documentation campaign

**archivist** is the key agent; qa verifies claims against the tree; explorer
answers structural questions. Gates: `sphinx -W`, `dead_references`, `staleness`.

## W5 — Design review

**cross-domain-attacker** (does the formulation match the problem's native
structure?) and **elegance-enforcer** (does the design meet the elegance
standard?) on a first-pass design, in parallel; the output feeds W1-P2.

## W6 — Tree-wide census

`general-purpose` haiku categorisers, each with a fixed output schema and a
bounded slice of the tree; the orchestrator aggregates. Low-freedom briefs: the
schema, the predicate, the slice, the positive control. No nesting.

## W7 — Literature acquisition

**literature-researcher**: `scratch/literature/` first, then the OCR sidecars
(`scratch/literature_ocr/`), then online. The brief spells out the exact path
and, when the paper is known to be local, is phrased as "extract equations from
the local PDF at `<full path>`" rather than "find and acquire paper X": the
first is unambiguous and cheap. The user maintains the folder actively. A
freely published source that is not local (an open-access paper, a standard's
manual, an OSTI report) the agent downloads into `scratch/literature/` and
OCRs; a paywalled paper, or the substitution of a secondary source for the
primary, is a question to the user ("acquire it, or will you add it?"), never
a unilateral pivot: a pivot is a structural decision (a different math path,
possibly a weaker verification claim) that needs the user's approval (the
user's ruling of 2026-09-22, `.claude/plans/archive/agent_definitions.md` R13). The sidecar-first search, the scan as the
source of truth for every load-bearing equation, the paraphrase-and-page-cite
output discipline and the incremental write of the memo (the 2026-07-22
content-filter deaths: two agents killed mid-generation lost everything,
zero bytes written) are the agent's own procedure, carried by its AGENT.md,
not by the brief.

**Zotero liveness: 0 hits is not "empty".** A Zotero MCP server returning 0
hits on a known-present item together with connection-refused on port 23119 is
BROKEN, not a library that lacks the paper; the misreading is silent and burns
turns on repeated 0-hit queries. Stop querying, record "Zotero down — no
annotations checked", and proceed on the local folder and the web tier. This
applies to any agent briefed to consult Zotero, not only literature-researcher.

## The brief

Every brief carries, in this order:

```
Workflow: W<n> — phase P<k>
Artefacts from the previous phase: <paths>
Ask: <one paragraph, self-contained; assume zero context from this session>
Rules that apply to you: <for the three `omitClaudeMd` Support agents, which see no
  project rule and no project memory index — only their AGENT.md, their own
  agent memory and their preloaded skills — this line is the only place a
  project rule reaches them; a `general-purpose` categoriser inherits the rules
  and needs only its schema. One fixed sentence precedes the list: *every
  datum this brief states (a hash's date, a count, an exemplar's behaviour,
  a `Class.attr (file:line)`) is a claim; verify it by one command before
  building on it, and report the discrepancy as a finding.* Paste the
  generated list below, then the task-specific items: what the agent may
  edit. Read-only means no edit to a tracked file; in-process mutation (a
  monkeypatch, a mutated copy under the temporary directory), a scratch file
  and the agent's own memory stay allowed. For the five agents whose front
  matter carries a `write-scope` hook (qa, elegance-enforcer, explorer,
  cross-domain-attacker, literature-researcher) the harness already confines
  writes to `scratch/`, the temporary directory and the agent's memory, so a
  brief to one of them does not repeat it; a brief to a builder names what it
  may edit (a census is read-only); if another agent is editing the tree meanwhile, what,
  where and until when (L38), and the agent then opens with `git status
  --short` and `git diff --stat`, closes by re-running every search whose
  emptiness is a finding, and tags every cited file as at HEAD or in flight;
  any negative you assert about the tree ("X has
  no gate") marked `[R]` for the agent to re-verify (L50). For literature: W7
  above, in full — `scratch/literature/` first, spelled out, then the OCR
  sidecars; "not in the local folder" is a question to the user, never a
  pivot, and a freely published source is downloaded, not asked for;
  Zotero at 0 hits plus connection refused is down, not empty. For a
  design review (cross-domain-attacker): the artefact's path; the return is
  structural detection, no critique. For any review (qa, elegance-enforcer,
  cross-domain-attacker on a design): two passes in order. First the
  adversarial pass, no hedging: *how would I break this* (the input that makes
  it silently wrong, the reassuring direction first) and *how would I make it
  100× better* (a reframing of what the thing is for, not a tidier dataclass),
  with reshaping proposed wherever there is a reason (future-proofing,
  tightening, consolidating data and functions that share a context into
  objects; "it works" and "the layering is sound" are not defences). Second,
  written separately, the re-evaluation: each attack survives or is withdrawn
  with the reason the design had, and "well-factored, do not touch" appears
  only there, as a withdrawn attack. A second-pass verdict is never an input
  to the first (`[M]` 2026-08-16: a brief that told the adversarial pass "not
  the rearrangement you already rejected" could not reach the conclusion that
  mattered, a 56-method class with one shared field and 28 methods calling no
  sibling, a procedural module wearing a class; the same day the gentle
  question "what is misplaced?" found a mis-typed field where "how would I
  break this?" found, in one probe, a runtime overlay that never checks it is
  bound to the graph it was captured against). `[R]` the user, 2026-08-16.
  For a review (P3, qa): every gate the
  plan promised, each with the plan's clause beside the path of the shipped
  assertion, so the reviewer reads the clause against the assertion and not
  only the assertion against the tree; a gate that ships fewer clauses than
  its plan row promised is a finding even when the tree is clean (`[M]`
  2026-09-20: a census gate shipped three of its row's four clauses and read
  green; the record is `.claude/plans/harness_context_budget.md`, "T6
  executed", finding F-8). If the task depends on Nexus: what to do
  when it is missing (a sub-agent has no `ToolSearch`). Any campaign pointer
  the agent needs, verbatim — it has no project memory index.>
Return contract: report under <N> words; the file(s) at <paths> carry the
  detail; a verification claim pastes the pytest summary line verbatim, in a code fence (L12);
  end with a NEEDS: block (see below), empty if nothing is missing.
```

The generated list, one item per rule that declares a `brief:` in its
`harness:` block (`tools/harness/brief.py` assembles it; a hand edit here is
drift):

<!-- BEGIN GENERATED brief rules — source: the harness.brief of every page under docs/development/rules/; edit the source, not this block -->
- `articulation`: a report is complete sentences; `[M]` measured with its command, `[R]` reasoned, `[HYPOTHESIS]` proposed; a bare number is read as measured; `[M]` on an inherited claim certifies that some measurement answered some question, so a `[M]` on a negative (absent, discarded, no consumers) is re-measured against the question at hand before it is built on.
- `code-search`: `grep` is ugrep, and an anchor inside an alternation group can match nothing, silently: use `\b…\b` or `-P` with a lookbehind; a sub-agent has no `ToolSearch`, so if Nexus is missing say so in NEEDS: and fall back to Bash.
- `coding-standards`: tests run as `python -O -m pytest`; a bare `assert` outside a collected test module is stripped under `-O`, so a contract is a `raise` and a test-side check is `np.testing.assert_*`.
- `instrument-doctrine`: a zero from a filter is evidence only after a positive control of each shape it must find (X1); every count states its predicate, its tree and its exclusions, a universal is `k of N`, and a completeness claim is re-run in Python (`re` + `pathlib.rglob`) so its denominator is stated (X2); a membership or consumer question is answered by an AST pass, a line grep reported only as the prose column, since a public name's docstring fame reads as consumption.
- `plan-authoring`: a cited precedent's adjectives are verified by reading it, at the layer (data or binder) that preserves arity; a proposed name is grepped in the prose corpus with the verb it would own; a step that adds a gate lands with the case it catches, an `⟺` checked in both directions and every symbol on a law's RHS checked against the datum's methods.
- `process-discipline`: never `git checkout`, `git restore` or `git stash` a path that carries uncommitted edits: they revert to HEAD and destroy the work (L28); revert a mutation by monkeypatching in-process or by mutating a copy; a brief's framing is a claim, so take the count it presumes (branches, fibre, consumers by AST, fused attributes) before arguing its scope and report the smaller answer plainly; a rejected candidate carries its structural reason AND the question it was refuted for.
- `workflows`: a question you cannot settle from this brief (a scope, a path, a premise, what was meant) goes to the orchestrator by `SendMessage` to `main`, and you continue the work that does not depend on the answer, which arrives at your next tool call; if nothing is independent of it, return with the question in `NEEDS:`; your own agent memory is always yours to write, and a lesson you write names the rule or skill clause that does not already cover it, or is not written.
<!-- END GENERATED brief rules -->

For an Opus-pinned agent the word cap is not optional: Opus 5 writes longer
responses and longer files by default, and every unbounded report lands in the
parent's context. Never pre-filter a reviewer's severity ("only report
high-severity issues" is followed literally and under-reports); ask for
everything and filter at the parent.

## The return contract

```
<report, under the cap>

NEEDS:
- <thing the agent could not obtain, and from whom: a file, a ruling, a
   dispatch it lacks the tool for> — or "none"
```

The parent acts on `NEEDS:` and resumes the agent by name with the answer. This
is the whole of what remains of the former `DISPATCH_REQUEST` /
`DISPATCH_RESULT` relay: an agent that holds `Agent` dispatches for itself; an
agent that does not (Support) asks in `NEEDS:`.

## The stages of a workflow template: model and agent

What each stage of the templates in `.claude/workflows/` runs as, and the
measurement behind it (the harness evaluation, closed 2026-11-16:
`.claude/plans/harness_eval.md`; what it left unmeasured is issue #715). The
units measured were three additive carves of the 2026-10-23 boundary work, five
runs per arm, scored blind against the findings of the historical review.

| stage | model | agent | loads | basis |
|---|---|---|---|---|
| specification check (`spec-check` with `units` and `check_only`) | Opus | elegance-enforcer and cross-domain-attacker (the structure lens), once per unit, on the final text, before the gates stage | as each is defined | `[M]` the pair named 66%, 80% and 68% of the defects the later code review found on three units; the elegance lens carries most of it |
| gates | Sonnet | test-architect | as defined | no cheaper arm was credited: 2 of 5 bare runs on one unit wrote a gate asserting a value both builds contradict |
| build | Sonnet | builder | the brief and the template's rules block; no CLAUDE.md, no rule, no skill | `[M]` gates green and inside the file list in 10 of 10 bare builds; with the builder's two obligations it refuses the malformed input an Opus build refuses, at a fifth to a tenth of the cost |
| amend, measure, draft | Sonnet | executor | CLAUDE.md and the rules | not measured without them |
| review | Opus | qa (its five skills; `qa_passes: 2` where recall matters) and elegance-enforcer, in parallel | as defined | `[M]` qa with its skills 4.60 against 2.60 of 8 findings; a second pass adds 0.80 to 1.25 |
| verify | Opus | checker | CLAUDE.md and the rules | not measured |
| fixed-schema categorising | Haiku | `general-purpose` with a schema; never commits | | `[M]` it lost the code spans of a commit message in 1 of 5 and reported success |

What stays with the review whatever the builder: the invariants that relate
one field to another, or a constructor to the factory that calls it (met by
0 of 15 builds on six probed rows), and the structural findings, which only
an Opus review with its skills reached. No stage was measured on Fable: the
user closed the evaluation on 2026-11-16 with the workflows on Sonnet and
Opus, which the orchestrator reads `[R]` as the ladder ending there.

## History

Until 2026-09 the `subagent-handoff-protocol` skill (retired 2026-09-20) carried
a relay protocol built on the belief that "subagents cannot spawn other
subagents" was an Anthropic platform constraint. Measured 2026-09-05 and again
2026-09-20 (Claude Code 2.1.261 and 2.1.278): a depth-1 agent spawned a depth-2
agent which spawned a depth-3 agent that answered; the depth-3 agent had no
`Agent` tool, exactly the documented cap. The constraint was this project's own
`tools:` allowlists. The plan that made the change is
`.claude/plans/harness_context_budget.md` (Groups E and H). Measured 2026-09-20
and 2026-09-21 (2.1.278): a finished agent resumes on a message from its parent
with its full history, so a reviewer is resumed by name rather than re-briefed;
a sub-agent holds `SendMessage`, and addresses a named sibling with it, only
when its `tools:` allowlist admits it (the `general-purpose` agent does, `qa`
with its explicit list does not), and an agent's `tools:` allowlist is read when the harness starts, so an
edit to it reaches a dispatch only after a restart (`[M]` 2026-09-21: qa and
method-implementer, with `Skill` added to their lists, held no `Skill` tool
until Claude Code was restarted, then held it and loaded a skill on demand),
while an edit to `skills:` or to the role block reaches the next dispatch.
Measured 2026-09-22: a background sub-agent holding `SendMessage` messaged
`main` before it returned, and the orchestrator's reply reached it at its next
tool call (six seconds later, on the sixth of eight polling calls); it held no
`AskUserQuestion`, which the harness removes from every sub-agent. So a
sub-agent can ask the orchestrator mid-dispatch, never the user, and the
channel is open exactly when its allowlist names `SendMessage`.

Measured 2026-11-14 (the harness evaluation, `.claude/plans/harness_eval.md`):
the build stage runs without CLAUDE.md and the rules, as the `builder` agent.
Ten headless Sonnet builds of two units of the 2026-10-23 boundary carve (an
ordinate pairing in `numerics/`, the deck family in `geometry/`; five each),
with no CLAUDE.md, no rule and no skill loaded, turned the unit's gates green
in 10 of 10 and stayed inside the brief's file list in 10 of 10; read blind
against the review's findings they carried no more of them than the build the
full harness produced (4.67 of 9 against 9 on the first unit, 7.80 of 8
against 8 on the second), and adding `coding-elegance` changed neither. What
a bare build missed is what the template's rules block names: the literal
brief carried no ledger line, and 13 of 15 builds of the first unit (all
arms) left the package-cycle gate of `tests/gates/test_layer_imports.py` red.
The amend, measure and draft stages were not measured bare and stay on the
`executor`, which loads CLAUDE.md and the rules.

The builder's body also states two obligations (a new value type states its
invariants at construction; a new function parses its raw input). Measured
2026-11-14 and 2026-11-15 on the second unit above and on the conditions
package `orpheus/transport/boundary_conditions/`, five builds per arm: where
a bare Sonnet build left malformed input accepted and an Opus build refused
it (4 of 4 probed inputs on the second unit, 3 of 13 on the package), Sonnet with these two sentences refused
it in 5 of 5 builds, at Sonnet's cost. The invariants that relate one field
to another, or a constructor to the factory that calls it, were met by no
builder (0 of 15 builds on six probed rows) and stay with the review.
