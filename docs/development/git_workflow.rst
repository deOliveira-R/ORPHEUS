Development Workflow
====================

ORPHEUS is developed in an **AI-heavy, solo-maintainer, Sphinx-as-brain**
style. This page formalizes the git workflow, commit conventions, and
branching discipline so that every session — human or AI — starts with
the same ground rules.

.. contents::
   :local:
   :depth: 2


Core principles
---------------

1. **``main`` is always green.** Always buildable, always Nexus-reloadable,
   tests passing. The Nexus MCP server reads the knowledge graph live —
   from wherever ``.nexus/config.toml`` declares it, which ``nexus config db``
   prints — so a broken ``main`` poisons every future agent session until
   it is fixed. Never commit directly to ``main``.

2. **History tells a story.** Commits within a branch should be
   granular enough to explain *why* each change happened. We preserve
   that story on merge by fast-forwarding, not squashing. Your future
   self (and every AI agent running ``git log``) reads the commit
   messages as documentation of *how the project got here*.

3. **No ceremony without value.** We do NOT use Git Flow
   (develop/release/hotfix branches), pull requests, code review, or
   protected branches. Those earn their keep in multi-developer teams.
   Solo AI-heavy development optimizes differently: the feedback loop
   is *human-agent*, not *human-human*. The one automation kept is the
   CI workflow (`Continuous integration`_ below), which runs the cheap
   gates on every push so that "``main`` is always green" is a claim
   someone reads.

4. **Sphinx is the contract.** Documentation changes and code changes
   are one commit, not two PRs. A feature is not DONE until the
   theory page, the test, and the Nexus graph all agree.


Branch model
------------

We use a **lightweight GitHub Flow** with a single permanent branch:

- ``main`` — the trunk; everything eventually lands here
- ``<type>/<topic>`` — short-lived feature branches, deleted on merge

Branch types follow the same vocabulary as commit prefixes (below):

.. csv-table::
   :header: Branch prefix, Used for, Example
   :widths: 15, 35, 50

   ``feature/``, new capability, ``feature/mms-solver``
   ``fix/``, bug or regression fix, ``fix/moc-attenuation-sign``
   ``docs/``, documentation-only work, ``docs/development-workflow``
   ``refactor/``, structural change with no behavior change, ``refactor/geometry-factories``
   ``test/``, test-only additions (rare; tests usually ride with feat/fix), ``test/err-catcher-retrofit``
   ``chore/``, tooling / dependencies / build config, ``chore/bump-nexus-0.9.0``

**Branch lifetime**: hours to days, not weeks. A branch that lives
longer than a week should be split or rebased against ``main``.

**Creating a branch**::

   git checkout main
   git pull --ff-only
   git checkout -b feature/<topic>


Commit message convention
-------------------------

We use **Conventional Commits** with optional scope. This makes
``git log --grep`` work as a queryable history, and unlocks automated
changelog generation if we ever want it.

**Format**::

   <type>(<scope>): <summary>

   <optional body — WHY, not WHAT>

   <optional trailer: Closes #NN, Co-Authored-By: ...>

**Types**:

.. csv-table::
   :header: Type, Meaning
   :widths: 15, 85

   ``feat``, "New user-visible capability (solver, method, data pipeline)"
   ``fix``, Bug fix for incorrect behavior
   ``docs``, Sphinx/RST/docstring/README changes only
   ``test``, Test-only additions or fixes
   ``refactor``, Structural change with no behavior change
   ``chore``, "Tooling, dependencies, build config, environment"
   ``perf``, Performance optimization without behavior change

**Scopes** (optional, one per commit): ``cp``, ``sn``, ``moc``, ``mc``,
``diffusion``, ``geometry``, ``data``, ``derivations``, ``kinetics``,
``fuel``, ``th``, ``numerics``, ``harness``, ``nexus``.

**Examples**::

   feat(cp): add interface current method for multi-cell lattice

   Closes #56.

   fix(moc): restore tau/sin_p factor in characteristic ODE

   ERR-007 reproduces under FM-07 (missing sine projection).
   L0 hand-calc test_attenuation_vacuum_source now catches it.

   docs(cp): document 9-case CP matrices in collision_probability.rst

   Closes #65.

   test(harness): retrofit @pytest.mark.catches for ERR-001..ERR-020

   refactor(geometry): extract zone-subdivision strategies

**Body** is optional for trivial changes. For non-trivial work,
explain **why** (what motivated the change, what alternatives were
considered, what failure mode this catches). The **what** is already
in the diff.

**Trailers**:

- ``Closes #NN`` auto-closes the GitHub issue on merge
- ``Co-Authored-By:`` lists AI co-authors when the work was
  agent-generated; it names the model of the committing session, read
  from that session's own environment, never copied from an older brief,
  memory or directive (the user's ruling, 2026-07-03: a trailer written by
  an earlier model was truthful for that model and is not for this one)


Merging to ``main``
-------------------

Only one merge strategy: **fast-forward**.

::

   git checkout main
   git pull --ff-only
   git merge --ff-only <branch>
   git push origin main

If fast-forward fails (``main`` moved while you were working), rebase
the branch first::

   git checkout <branch>
   git rebase main
   # resolve conflicts, re-run tests
   git checkout main && git merge --ff-only <branch>

**Never merge-commit.** Never squash-merge. The linear history is
load-bearing: it lets ``git bisect`` pinpoint regressions to a single
commit, and it preserves the *chapter structure* that commits within a
branch naturally provide.

**After merging**, delete the branch (local + remote)::

   git branch -d <branch>
   git push origin --delete <branch>


Continuous integration
----------------------

One GitHub Actions workflow, ``.github/workflows/gates.yml``, runs on every
push and every pull request (landed 2026-09-21). It is the cheap,
deterministic half of the project's acceptance, in this order:

1. ``python -m tools.harness --check`` — the harness view (``CLAUDE.md``,
   ``.claude/``) is generated from ``docs/development/`` and current. A hand
   edit inside a generated file, or a source edited without regeneration,
   reds here.
2. ``python -O -m pytest tests/gates/tools/test_harness_generator.py
   tests/gates/tools/test_write_guards.py tests/gates/tools/test_job_slot.py tests/gates/tools/test_job_guard.py
   tests/gates/test_harness_generated.py tests/gates/test_layer_imports.py
   tests/gates/test_error_catalogue_reconciles.py tests/gates/test_elegance_debt_is_tagged.py
   tests/gates/test_vv_harness_audit.py`` — the generator's own tests and
   its write guards, the job slot's own gates and its hook's, the generated-tree gate, the layer contract, and the three text ledgers: the
   error catalogue against its markers, its generated index and the tests its
   entries cite; the elegance-debt tags; the V&V harness audit (444 tests;
   [M] 2026-09-22: 9.9 s locally). The ledgers joined on 2026-09-22 because
   the catalogue test had read red on ``main`` for two days with CI green:
   a pure-text gate that only the ninety-minute local suite runs is a gate
   nobody runs between campaigns.
3. ``python -O -m pytest tests/gates/test_pyright_ratchet.py`` — the type gate as
   the #226 ratchet: pyright 1.1.410 (installed globally in the job) over
   ``orpheus/``, its per-module error counts compared with the committed
   baseline ``tests/_harness/pyright_baseline.json`` (0 errors). Pyright
   reads ``pyproject.toml``'s ``[tool.pyright]``, which names ``.venv``; the
   workflow installs into a ``.venv`` of its own for that reason, so CI and a
   developer's machine read one configuration. The scope is ``orpheus/``
   only: ``tests/`` and ``tools/`` are outside the gate today (about 1 400
   pre-existing errors in ``tests/``, #226's burn-down), and a bare
   ``pyright`` over the whole tree is not a gate anywhere (it walks
   ``scratch/`` and every worktree; [M] 2026-09-06 it exhausts node's heap
   locally, and [M] 2026-09-21 the first CI run read 1 674 errors from it).
4. ``sphinx-build -E -W --keep-going docs docs/_build/html`` — the strict
   build, which also regenerates every generated file and the Nexus graph
   ([M] 2026-09-21: 77 s locally). Two of its ``.. plot::`` directives solve
   real-library mixes, so the build needs the HDF5 cross-section store: the
   workflow restores it from a cache keyed on the GENDF tapes' Git LFS
   object ids and the store's sources, and on a miss pulls the tapes from
   LFS (411 MB, the repository's only LFS objects) and lets the loader
   materialise each isotope on first use (the cross-section page,
   "Conversion Script").
5. ``git diff --exit-code`` — the build changed no tracked file, so every
   generated artefact committed to the tree was current.

The full pytest suite is NOT in CI. It is serial within a session (at most three pytest
sessions at once on a machine, by kernel file locks; see "The job slot" in
:doc:`the harness page <harness>`) and takes over ninety
minutes per tier, and it stays the local gate run before a merge (the
canonical invocation is ``python -O -m pytest``).

A second workflow, ``.github/workflows/test-durations.yml`` (landed
2026-09-23 for #405), measures instead of gating. It runs by hand only
(``gh workflow run test-durations``, or the Actions tab); it deals every
tracked ``test_*.py`` under ``tests/gates/`` into shards (40 by default) with ``tools/test_durations.py shard``. Each
shard runs its files serially under ``-O``, the slow tier included unless a
``-m`` expression is given, with ``pytest-timeout`` stopping any single
test after 3000 s by default and recording it as a timeout. A final job
merges the shards' JUnit XML into one per-test duration table
(``tools/test_durations.py aggregate``), stamped with the runner's
configuration, and writes the slowest tests to the run's summary page. A
failing test does not fail this workflow, because its product is the
table, and timing is never a gate (:ref:`vv-test-suite-layout`). Some gates
read the raw GENDF tapes, not only the HDF5 store, so the first job fetches
the tapes from Git LFS once, on a cache miss, and saves them to the Actions
cache keyed on their LFS pointer files; every shard only restores that cache
and refuses to run without it. Pulling in every shard would spend the LFS
bandwidth quota twenty times over, and restoring only the store left the
tapes as pointer files: 83 tests read them as data on the first run
(35940553034). At most 16 shards run at once, which leaves job slots for
``gates``. The table
is an artifact of the run, not a committed file: two tables are comparable
only when their runner stamps match. The campaign it serves, removing slow
verification at its source, is ``.claude/plans/test_runtime_405.md``. A bare invocation collects
``tests/gates/`` and nothing else, because ``pyproject.toml`` sets
``testpaths = ["tests/gates"]``: the pass/fail gates are one regimen under
``tests/``, and the measured regimens (performance, validation) have runners
and cadences of their own and are not in this workflow
(:ref:`vv-test-suite-layout`). The workflow exists so
that the ``process-discipline`` clause "after pushing, look at CI" has an
instrument to read. After ``git push origin main``::

   gh run list --branch main --limit 3
   gh run watch            # follows the latest run to completion

A red run on ``main`` is fixed before anything else lands, and a run that
was already red before your push is baselined first (the rule's baseline
clause). The workflow landed with its first red: a deliberate hand edit
inside a generated rule, pushed on the workflow's branch and removed, so
that the green run after it is a baseline and not an untested instrument
(instrument doctrine X1). The record, 2026-09-21, on ``chore/ci-gates``:
run 35584292900 red at pyright (a bare run over the whole tree, 1 674
errors; the step became the ratchet); 35586844023 red at the ratchet
(``numerics: 0 -> 4``, pint 0.26 on the runner against 0.25 locally; the
unit signatures re-spelled through the registry parser, the ratchet made
to list its diagnostics); 35587900491 and 35589071056 red at the strict
build (the HDF5 store absent, then the tapes present as LFS pointers; the
loader materialises the store, the workflow caches it and pulls the tapes
on a miss); 35589799145 the first green (15 min 37 s, the store built on
a cache miss); 35591258188 the deliberate drift, red at the harness check
with ``DRIFT: .claude/rules/cardinal.md differs from its source`` and
every later step skipped. The green run on the merged tip of ``main`` is
the baseline; the harness plan's R6 record carries the run numbers after
these.


.. _running-the-gates-on-a-rented-runtime:

Running the gates on a rented runtime
-------------------------------------

The full gate tree takes over ninety minutes on one laptop session and the
laptop cannot do other work meanwhile. A run longer than a few minutes goes
to a rented CPU runtime through the login node's ``job`` tool, driven by the
gate launcher ``python -m tools.jobs gate`` (``tools/jobs/gate.py``, issue
#799). Every measurement below is ``[M]`` 2026-12-14 and is recorded in the
comments of issue #799.

**What the launcher is.** One ``--collect-only`` pytest session names the
test files and the node ids the run must account for. The files are planned
into batches: longest first, a file with no recorded duration treated as the
longest, and files shorter than the threshold (30 s by default) grouped until
a batch's estimated time reaches it, because one pytest session costs about
1 s to start. ``--workers`` units of weight run at once, each batch being one
serial pytest session in its own process group, with one thread per process
(``OMP_NUM_THREADS`` and the other BLAS variables set to 1 where unset). The
verdict is complete or failed: it is ok only when every batch ended with
pytest's code 0 or 5, no JUnit case failed, the node ids in the JUnit files
equal the collected set (``missing`` and ``unexpected`` both empty) and the
selection was not empty; a killed child, a session that exited 0 without
reporting its tests, or a batch past ``--batch-timeout`` is a failure named
in ``summary.json``. ``--out`` must be absent or empty. ``--shard K/N`` runs
the K-th of N balanced shards of the files (1-based), so several runtimes
split the tree, and ``gate merge <shard dirs> --out <dir>`` joins their
output directories into one verdict: it demands that the shards agree on N,
on the commit and tree stamps, on the interpreter, on the marker expression,
the targets and the durations file, that every shard appears once, and that the union of the
collected ids is the whole collection. ``--plain`` runs the collection and
every batch under the plain interpreter instead of ``-O`` (one function,
:func:`tools.jobs.gate.pytest_command`, decides both command lines), because
the role classes refuse a misuse only under ``if __debug__:`` and an ``-O``
run cannot see a refusal that the plain interpreter raises; ``summary.json``
records the choice as ``interpreter`` (``optimised`` or ``plain``), and a
summary or baseline without the field was made before it existed and is
``optimised``. ``--durations`` reads a
``durations.json`` of an earlier run to order and balance by;
``tools/jobs/durations_colab.json`` is the one built from the first
whole-tree run on a Colab runtime (587 files). The balance is in CPU seconds
of the machine that produced the table.

**Why ``--workers auto`` is the physical core count.** A Colab
``--high-mem`` runtime reports 8 CPUs, which are 4 physical cores of 2
threads each (AMD EPYC 7B12, ``lscpu``). Past the physical core count every
process slows. The calibration set was 250 files and 8284 tests
(``tests/gates/{numerics,tools,values,memo,geometry}``, ``-m "not slow"``),
the same per-file durations ordering every row, run
``20261214-104834-orpheus-gate-calib2-73d13f08``:

.. list-table::
   :header-rows: 1

   * - workers
     - wall (s)
     - summed CPU (s)
   * - 4
     - 302
     - 1066
   * - 6
     - 308
     - 1409
   * - 8
     - 340
     - 1680
   * - 10
     - 345
     - 1712
   * - 12
     - 341
     - 1631

The single file ``tests/gates/memo/test_traced_memo_source_index.py`` took
230 s beside 3 neighbours (4 workers) and 340 s beside 7 (8 workers), and the
summed CPU seconds for identical work rose 58 % from 4 to 8 workers. Wall
time did not fall with more workers on that set because one file was the
critical path: a file is the unit of work, so the longest file bounds every
shard. ``--workers auto`` is :func:`tools.jobs.gate.physical_cores`, never
more than the CPUs the process may use.

**The submit line.** From a checkout whose newest commit is pushed (a pushed
ancestor is enough)::

   job submit --project auto-git --worktree . --name <name> --array <N> --retry --high-mem --time-cap <minutes> --checkpoint 10 --data orpheus-micro-xs-h5:src/orpheus/data/micro_xs --setup 'uv python install 3.14' --setup 'uv venv --python 3.14 .venv' --setup 'uv pip install --python .venv/bin/python -e ".[dev]" "pytest==9.0.2"' -- '.venv/bin/python -m tools.jobs gate --shard $JOB_TASK/$JOB_TASKS --workers auto --batch-timeout 3000 --durations tools/jobs/durations_colab.json --out $JOB_OUT/gate -m "not slow" tests/gates > $JOB_OUT/gate.log 2>&1; rc=$?; tail -3 $JOB_OUT/gate.log; exit $rc'

The submit line above spells every option out and is the Colab shard form.
The repository root holds a ``.job-profiles`` file whose ``[gate]`` profile
stands for the options of the pinned host (``--backend gce --machine
c3-highcpu-22 --retry --time-cap 90 --checkpoint 10``, the ``--data`` and the
three ``--setup`` steps below), so one run on it, with the comparison chained
so that the job's exit code is the comparison's, is::

   job submit --project auto-git --profile gate --worktree . --name <name> --fetch <folder> -- '.venv/bin/python -m tools.jobs gate --workers auto --batch-timeout 3000 --durations tools/jobs/durations_colab.json --out $JOB_OUT/gate -m "not slow" tests/gates > $JOB_OUT/gate.log 2>&1; tail -3 $JOB_OUT/gate.log; .venv/bin/python -m tools.jobs gate compare $JOB_OUT/gate --baseline tools/jobs/baselines/c3_not_slow.json'

The gate's own exit code is dropped on purpose: a red set is expected on this
platform, and the exit code of the last command, ``gate compare``, is 0 when
no red is new and no gap is open, 1 for a new red or an incomplete run and 2
for a refusal. ``job submit`` reads ``.job-profiles`` from the ``--worktree``
(``job profiles`` prints what it parsed); an option given after ``--profile``
wins, and the file holds options only, no command and no other profile.

The same line with ``--plain`` after ``tools.jobs gate`` (and
``--out $JOB_OUT/gate`` unchanged) runs the tree under the plain
interpreter, the one the CI plain job uses, and compares against
``tools/jobs/baselines/c3_not_slow_plain.json``: 182 red of 23,122 collected
(run ``20261217-020309-gate-waveC3-plain``, 2026-12-16).
``gate compare`` refuses a run against a baseline of the other interpreter and
names both.

The parts of the long form, in order:

- ``--project auto-git`` names the project of the run after the repository
  (``orpheus``). ``job cancel`` and ``job extend`` read the same name from
  ``JOB_PROJECT=auto-git``, so they can tell the run from another project's.
- ``--worktree .`` runs the working tree as it stands: the newest pushed
  ancestor of ``HEAD`` is the revision, and everything after it (uncommitted
  changes and untracked, not-ignored files included) travels as a patch.
  Nothing is pushed and the tree is not touched. A symlink that points
  outside the tree (a worktree's ``.venv`` linked to the main checkout's) is
  left out of the patch, so the setup steps build the environment from
  nothing.
- ``--name`` is the label of the run; ``--array N`` starts N tasks, one per
  shard, and each task reads its own ``$JOB_TASK`` out of ``$JOB_TASKS``.
- ``--retry`` lets the tool resubmit a task whose runtime was lost.
- ``--high-mem`` selects the 8-CPU, 52 GB runtime shape (0.26 compute units
  per hour at the time of writing); the standard shape has 2 CPUs.
- ``--time-cap <minutes>`` is always given. At the cap the login node writes
  to the session that submitted the run, and stops the run when as long again
  has passed (at least 15 and at most 60 minutes), keeping its output;
  ``job extend <id> <minutes>`` moves the cap while the run goes on.
- ``--checkpoint 10`` copies ``$JOB_OUT`` to the job bucket every 10 minutes,
  so a lost runtime leaves its last checkpoint and ``job peek <id>`` shows
  the files of a running job.
- ``--data orpheus-micro-xs-h5:src/orpheus/data/micro_xs`` restores the
  stored dataset holding the git-ignored HDF5 cross-section store into the
  clone, which has none.
- The three ``--setup`` steps install CPython 3.14 with ``uv`` (the
  runtime's own 3.13 cannot create a venv), create ``.venv`` and install the
  package with its ``dev`` extra and ``pytest==9.0.2``. pytest is pinned
  because nothing is locked yet and a fresh environment resolved
  pytest 9.2.0, which removed a private method the cone-store gates wrap
  (#801); the laptop holds 9.0.2. A runtime exports ``MPLBACKEND`` as a notebook backend the
  venv does not hold; the launcher's children default it to ``Agg``.
- After ``--`` is the command, run inside the checkout. The gate's own output
  goes to ``$JOB_OUT/gate``, the log to ``$JOB_OUT/gate.log``; the line ends
  with the last three log lines and the launcher's exit code, so the run's
  exit code is the gate's verdict.
  ``--batch-timeout 3000`` kills a batch past 3000 s and fails it by name.

Then read the run::

   job wait <id>                 # blocks; exits with the run's exit code
   job fetch <id> <dest>         # log, result.json and out/ into <dest>/<id>/
   python -m tools.jobs gate merge <shard dirs> --out <dir>

where the shard directories are the ``gate`` directories each task wrote
under its fetched ``out/``, and ``<dir>`` is new. The merge prints every
cause it finds and writes ``summary.json`` in either case.
``job status <id>`` and ``job log <id>`` read a run in progress.

**What a cloud red means.** The runtime is x86-64 Linux and the laptop is
arm64 macOS, so a red set from a runtime is read as a difference against a
recorded baseline, never as an absolute. About 182 node ids of 22574 are red
on the not-slow tree for platform reasons. The Colab baseline of 2026-12-14
was 183 red node ids of 22574 collected (run
``20261214-134909-orpheus-gate-pinned-049de48e``, two shards, 0 missing, 0
unexpected); it holds only for the AMD EPYC runtimes it was read on, because
the red set depends on the CPU model at the last bit (a Colab AMD EPYC run and
a Compute Engine Xeon Platinum 8481C run of the same tree differ by 4 new and
5 gone). Pinning numpy 2.4.4 and scipy 1.17.1, the laptop's versions, moved 0
of them (the setup log of both shards prints ``2.4.4 1.17.1``; the unpinned
run, three shards, 22570 ids, read 185, and the 2 that left were launcher
defects fixed since), so numpy and scipy are ruled out. No other dependency is
locked, so the platform is the leading explanation and not a proven one:
last-bit differences at the seams issue #550 names (a platform's libm or
LAPACK; for example ``np.cbrt`` in ``orpheus/geometry/coord.py``, 13.7 ulp
against a stated band of 11), records keyed on the host with no Linux entry,
24 tests of ``data/test_n2n_yield_convention`` that need GENDF tapes a clone
lacks (Git LFS pointers), and 6 cone-store gates under ``tests/gates/tools``
that read the route ``fresh`` where they expect ``fork`` or find no stored
share (issue #802; this is not the pytest 9.2 cause of #801, since the run
pinned pytest 9.0.2). The per-cause classification of that list is in the
comments of issue #799.

**The pinned host and the baseline.** The pinned host is the Compute Engine
``c3`` family (Intel Xeon Platinum 8481C), asked for with ``--backend gce
--machine c3-highcpu-22`` on a spot instance; it is used only on the
maintainer's word, since it spends credit that is scarce. The first run on it,
``20261215-005927-orpheus-gate-c3hc22-fa3add5b`` (commit ``fa3add5ba``, 11
workers), took 1274 s of gate wall and cost $0.13 (``[M]`` 2026-12-15). Its
red set is the tracked baseline ``tools/jobs/baselines/c3_not_slow.json``: 182
red node ids of 22574 collected, written by ``gate baseline``.

**Comparing a run.** After ``job fetch <id> <dest>``::

   python -m tools.jobs gate compare <dest>/<id>/out/gate --baseline tools/jobs/baselines/c3_not_slow.json --out verdict.json

With shards, give every shard's ``gate`` directory: they must pass the checks
``gate merge`` makes (the same commit and tree, the host, the marker, the
targets, each shard once, the union of the collected ids equal to the whole
collection), except that red cases are allowed. The first printed line is the
verdict as a sentence, for example ``gate compare: 3 new red, 1 gone, 0 absent
against baseline <file> (182 red, host <cpu>)``, and each node id follows under
its set's name. The sets, each also in ``--out`` as a count and sorted ids:

- ``new``: red in the run, not in the baseline's ``red``, not declared
  ``unstable``. This is the news.
- ``gone``: in the baseline's ``red``, collected by the run, not red in it,
  not ``unstable``. Reported, never a failure: a fix, or a flip to read.
- ``unstable_red`` and ``unstable_green``: the baseline's declared unstable ids
  as the run read them. One id is declared,
  ``tests/gates/memo/test_traced_memo_validation.py::test_m2_3i_a_data_file_and_a_listing_changed_between_two_validations_are_reasons``,
  which flipped between runs on one host.
- ``absent``: in the baseline's ``red`` but not collected by the run (a test
  removed or renamed since the baseline's commit). Reported, never a failure.
- ``incomplete``: the run's own gaps: a collected id never reported, a
  reported id never collected, a batch that never started, a batch that failed
  with no failed case (a timeout or a killed session).

The exit code is 0 when ``new`` and ``incomplete`` are empty, 1 when either is
not, and 2 for a refusal: another CPU model than the baseline's, another
marker expression or targets, or an unreadable input. A node id's identity is
the string pytest reports, parametrisation included. A run recorded before the
launcher wrote the ``host`` block (``summary.json['host']``: ``cpu_model``,
``machine``, ``system``) has no model and is refused; ``--any-host`` compares
it anyway and says nothing of its host.

**A baseline belongs to one CPU model.** ``gate compare`` refuses a run read
on another model, because the red set moves at the last bit. The pinned
``c3`` host exists so that the model stays one. A Colab run is compared only
with a Colab baseline of its own model, never with the c3 file.

**Refreshing the baseline** is a deliberate act: run the gate on the pinned
host from the integration branch's tip, then
``python -m tools.jobs gate baseline <run dirs> --out tools/jobs/baselines/c3_not_slow.json --unstable <id> ... --about "<run id, machine type, date>"``
and commit the file with the reason. ``gate baseline`` refuses a run with a
missing or unexpected node id, a batch that never started, or a batch that
failed with no failed case, because its red set is partial; ``--unstable``
declares an id that flips between runs on one host, and ``--cpu-model``
supplies the model of a run recorded before the host block existed (and is
refused when the run records another).

**Limits measured.**

- Colab opens three sessions at once across every consumer of the login
  node; a fourth waits. Do not plan a run of more shards than the number of
  free sessions.
- The CPU model differs between runtimes. In the pinned run one shard landed
  on an AMD EPYC 7B12 and took 1728 s wall (6500 CPU seconds), the other on
  an Intel Xeon at 2.20 GHz and took 3233 s (12118 CPU seconds) for a share
  balanced on the first machine's durations. Shard walls are therefore not
  comparable, and a timing taken on a runtime is not a measurement of the
  code. A pinned CPU needs Compute Engine, which spends credit that is
  scarce and is used only on the maintainer's word.
- A shard of a whole not-slow run took 1399 to 1878 s wall on the three
  unpinned shards (4 workers each, peak machine memory 2.7 and 3.7 GB where
  read).

**Prohibitions.** The login node is shared by several projects.

- Use only ``job submit``, ``job wait``, ``job fetch``, ``job peek``,
  ``job log``, ``job status`` and ``job ls``; ``job cancel`` and
  ``job extend`` only on an id you submitted.
- Never ``ssh`` to the node, and never call ``colab`` or ``pueue`` directly.
- Never cancel or delete another project's run.
- Never use ``--cache-save``, ``job cache rm`` or ``job sweep --unknown``.
- Put no secret in ``--env``, ``--setup`` or the command: they are logged.
- After a failure of kind ``infrastructure`` do not resubmit in a loop; read
  the log and report.
- At most two jobs at a time per agent.
- Always give ``--time-cap``, and always ``--project auto-git``.
- The repository is public, so a scratch branch pushed to run a job is
  public.

**On the laptop** the launcher is a wide job: ``--slots all`` (the default)
holds every ``tests`` slot for the whole run, so no other pytest session
starts meanwhile. A run longer than a few minutes goes to a runtime; on a
shared machine pass ``--slots 1`` and size ``--workers`` for what the machine
bears.


Release tagging
---------------

Tag ``main`` at meaningful V&V milestones::

   git tag -a v0.2 -m "v0.2: full SN + CP + MOC verification ladder"
   git push origin v0.2

Tags let Nexus snapshot "the state of the graph when equation X was
first verified" and give humans a referenceable point for teaching
material. No strict semver yet — ORPHEUS is pre-1.0, so minor-version
bumps are meaningful-milestone markers, not API-stability promises.


When to branch and when not to
------------------------------

**Branch** for anything that:

- touches more than one file, OR
- takes more than one commit, OR
- might not work on the first try and needs rollback safety, OR
- spans more than one conversational turn

**Don't branch** for:

- typo fixes
- adding a single test
- updating a single reference in an existing doc
- emergency ``main`` fixes that are smaller than a branch roundtrip

These can go straight on ``main`` — but they are rare. When in
doubt, branch. The cost of a branch is one ``git checkout``; the
cost of a polluted ``main`` is a broken Nexus graph for every
subsequent session.


AI-agent workflow
-----------------

When a Claude Code session starts a non-trivial task:

1. **Read** the ``CLAUDE.md`` session-start protocol at the repo root.
2. **Check issues** relevant to the module.
3. **Plan** the work (use plan mode for 3+ steps).
4. **Branch** before the first edit: ``git checkout -b <type>/<topic>``.
5. **Implement** — code + tests + docs + Sphinx, one commit per
   logical step.
6. **Verify** — run ``python -O -m pytest``, rebuild Sphinx strictly
   (``sphinx-build -E -W --keep-going docs docs/_build/html``), run
   ``python -m tests._harness.audit``.
7. **Merge** — ``git merge --ff-only`` to ``main``, push, delete branch,
   then read the CI run (``gh run watch``; `Continuous integration`_).
8. **Close** linked issues via commit trailers or explicit
   ``gh issue close``.

Sub-agents inherit this workflow implicitly: the CLAUDE.md session
protocol anchors them to the same rules, and the Nexus graph indexes
this page so ``nexus-exploring`` queries surface it automatically.


Quick command reference
-----------------------

**Start a branch**::

   git checkout main && git pull --ff-only && git checkout -b feature/<topic>

**Commit with prefix** — through ``-F`` from a quoted heredoc, never ``-m``: zsh
command-substitutes backticks inside ``-m "…"`` and the words vanish silently; read
the message back with ``git log -1 --format=%B``::

   git commit -F - <<'MSG'
   feat(cp): add interface current method
   MSG

**Merge and clean up**::

   git checkout main && git merge --ff-only feature/<topic> && git push origin main
   git branch -d feature/<topic>
   git push origin --delete feature/<topic>

**Query history**::

   git log --grep '^feat'        # every feature
   git log --grep '^fix'         # every bug fix
   git log --grep '^docs'        # every doc-only change
   git log --grep '(cp)'         # every CP-module change

**Verify before merge**::

   python -O -m pytest -q
   sphinx-build -E -W --keep-going docs docs/_build/html
   python -m tests._harness.audit

**Read the CI after a push**::

   gh run list --branch main --limit 3
   gh run watch


Related pages
-------------

- :doc:`/theory/verification/harness` — V&V test harness conventions
- :doc:`/theory/verification/index` — the verification part, with the
  auto-generated V&V matrix
- ``CLAUDE.md`` — session-start protocol and cardinal rules
- ``docs/theory/verification/error_catalog.rst`` — caught-bug publication artifact
