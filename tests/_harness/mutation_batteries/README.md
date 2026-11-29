# Hand-written mutation batteries

A **battery** is a small set of hand-authored, *named*, hazard-specific
mutations — each one the plausible transcription of a real bug — installed by
monkeypatching production **in process** and run against a chosen slice of the
suite. It answers one question: **do these gates actually have teeth, and which
gate catches which hazard?**

## ⛔ This is NOT `tests/gates/_mutation/`

The two directories exist for different questions and their recipes are not
interchangeable.

| | `tests/gates/_mutation/` | here |
|---|---|---|
| mechanism | **cosmic-ray**: automatic AST mutation of a whole module | hand-authored named mutations |
| question | *what fraction* of mutants does the sentinel set kill? | *does gate X redden for hazard N?* |
| output | a mutation **score** (a percentage) | a per-hazard, per-gate colour |
| reverts by | `git checkout -- <module>` (its README, step 5) | **nothing** — it never writes to disk |

⚠ **The `git checkout` in the cosmic-ray recipe is exactly the practice these
batteries exist to avoid.** A `git checkout` / `restore` / `stash` / `clean` on
a path you hold uncommitted edits in destroys them irrecoverably
(`.claude/rules/process-discipline.md`). Every battery here monkeypatches in
process precisely so that reverting is *not an operation* — when the process
exits, the tree is untouched because it was never touched.

## Why these live in the repo at all

`[M]` The failure this directory prevents has happened **twice**, and the
evidence is still on disk:

- The B3 plan's acceptance gate names a **31-mutation harness** ("the sweep
  still catches 30/31"). It lived only in a job-scratch directory and
  **evaporated with the session**.
- `tests/gates/sn/operators/__pycache__/` still contains
  `conftest_mutate_kernel.*.pyo` and `conftest_mutate_pr.*.pyo` — but
  `git log --all -- 'tests/gates/sn/operators/conftest_mutate*'` is **empty**. Two
  more hand-written plugins were written into `tests/`, used, and lost,
  leaving only bytecode.

A battery that cannot be re-run is not evidence. It is a claim.

## Running one

Batteries are pytest **plugins**, loaded with `-p`, and selected by an
environment variable named in the module's docstring. Canonical invocation is
`-O` and **SERIAL** (xdist is unstable on this interpreter): a CONTROL leg with
the variable unset, which patches nothing and must be GREEN, then one leg per
mutation, which must be RED, read with `-rf` for WHICH gates went red.

**Always run the CONTROL leg first.** A battery whose control is red is
measuring its own breakage, and `vv-principles` #17 is explicit that the
harness lies before the code does — and lies in the *safe-looking* direction.

## The inventory

No battery is kept. The one this directory held, `b3_2_boundary.py`, transcribed the body of `SNBoundaryOperator._reflect_trace` and
called members the trace refactor retired (`outflow_restriction`, `inflow_restriction`, `to_local`), so its legs broke the code they were
measuring (`[M]` 2026-11-29: `ORPHEUS_B32=N1` over `tests/gates/sn/operators` read 258 failed, against the 66 of its own record, and nothing
in `tests/`, `tools/`, `.github/` or the docs imported or ran it). It was removed rather than repaired; a gate shows its teeth by an in-process mutation reported with the gate.

## Not yet migrated

These belong here and are still in `scratch/`. Each needs its **own CONTROL-leg
verification at HEAD** before it moves — a battery that no longer runs should be
repaired or retired, not relocated:

- `scratch/b3_4a_mutations.py`
- `scratch/mutate_angular_closure_seam.py`
- `scratch/mutate_convergence_contract.py`

## Wanted: make these run in CI

Today a battery is a manual run, so nothing stops it rotting. The honest fix
lifts each gate's assertion into a callable helper, so a fast meta-test can
monkeypatch and call it directly — seconds rather than 140 s a leg.

⛔ **Do not implement that as pytest-inside-pytest.** `vv-principles` #17
records the measured failure: monkeypatching the parent while a child process
re-imports a clean module reads **GREEN for every mutation**, which is a
mutation harness failing in the direction that looks like success.
