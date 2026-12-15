"""The gate launcher (``tools/jobs/gate.py``, #799): the gate tree as N concurrent serial pytest
sessions, one batch of test files each, loading a rented machine to its limit without overloading it.

Every gate drives the module with FAKE batch commands (``sys.executable -O -c ...``), never the real
suite; the three gates of ``main`` run a three-file mini project built under ``tmp_path`` (no repository
conftest, one second per pytest session). Each test imports the module through ``launcher()``, so with
the module absent every test is red for its own reason (``ModuleNotFoundError``), not one collection error.
Helpers raise or return, since ``python -O`` strips a bare ``assert`` outside a collected test.

Interface points the gates read (fixed by the brief): ``plan_batches(files=, seconds=, weights=,
threshold=)``; ``run_batches(batches=, workers=, command_for=, out=, environ=)`` returns the results in the
batch list's order and starts batches strictly in list order; ``child_environment``; ``verdict``; ``main``.
A file absent from ``weights`` is not relied on: every ``weights`` mapping here is complete.

Ladder (declared per test by ``rests_on``): ``plan_batches`` order and grouping are the foundation; the
partition and the property gates rest on it. ``run_batches`` rests on nothing but itself (its children are
fake); the held-slot gate, the environment gate and the accounting gate rest on its order gate. ``verdict``
is pure. ``main`` rests on ``run_batches``, ``verdict`` and ``child_environment``.
"""
from __future__ import annotations

import importlib
import json
import math
import os
import pathlib
import random
import signal
import subprocess
import sys
import textwrap
import time
from collections.abc import Callable, Sequence
from types import ModuleType

import pytest

pytestmark = pytest.mark.foundation

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
ME = "tests/gates/tools/test_gate_launcher.py::"
PLAN_ORDER = ME + "test_plan_orders_longest_first_groups_to_the_threshold_and_isolates_heavy_unknown_and_weighted"
WEIGHT_CAP = ME + "test_the_running_weight_never_exceeds_workers_and_does_reach_it"
LIST_ORDER = ME + "test_a_batch_starts_only_after_the_batches_before_it_in_the_list"
VERDICT_CODES = ME + "test_verdict_failed_is_every_code_but_0_and_5"
VERDICT_NODES = ME + "test_a_missing_or_unexpected_node_id_fails_the_verdict_and_is_named"
ENV_PURE = ME + "test_child_environment_sets_each_variable_only_where_the_caller_did_not"
BOUND = 60.0
THREADS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")


def launcher() -> ModuleType:
    return importlib.import_module("tools.jobs.gate")


def py(code: str) -> list[str]:
    return [sys.executable, "-O", "-c", code]


def sleeper(seconds: float, code: int = 0) -> list[str]:
    return py(f"import sys, time\ntime.sleep({seconds})\nsys.exit({code})")


def batches_of(gate: ModuleType, spec: Sequence[tuple[int, float]]) -> list:
    """One batch per ``(weight, seconds)``; the file name carries the index, the estimate the duration."""
    return [gate.Batch(files=(f"f{i}.py",), estimate=float(sec), weight=w) for i, (w, sec) in enumerate(spec)]


def run(gate: ModuleType, batches: list, workers: int, out: pathlib.Path,
        command_for: Callable, environ: dict[str, str] | None = None) -> list:
    out.mkdir(exist_ok=True)
    return gate.run_batches(batches=batches, workers=workers, command_for=command_for, out=out,
                            environ={"GATE_PROBE": "1", **gate.child_environment({})} if environ is None else environ)


def weight_at(results: Sequence, t: float, skip: int | None = None) -> int:
    return sum(r.batch.weight for r in results if r.index != skip and r.started <= t < r.ended)


def peak_weight(results: Sequence, skip: int | None = None) -> int:
    """Largest summed weight of simultaneously running batches, read at every start (a maximum is at a start)."""
    return max(weight_at(results, r.started, skip) for r in results if r.index != skip)


def result(gate: ModuleType, index: int, code: int) -> object:
    batch = gate.Batch(files=(f"f{index}.py",), estimate=1.0, weight=1)
    return gate.BatchResult(batch=batch, index=index, returncode=code, wall=1.0, cpu_seconds=1.0,
                            peak_rss=1, started=0.0, ended=1.0)


# --------------------------------------------------------------------------- 1: plan_batches


def test_plan_orders_longest_first_groups_to_the_threshold_and_isolates_heavy_unknown_and_weighted() -> None:
    """Foundation. Threshold 60: ``a`` (100) and ``g`` (exactly 60: reaching, not exceeding, isolates)
    are alone; ``u`` has no record (estimate inf) and is alone and first; ``w`` (10 s, weight 2) is alone
    with weight 2; the light files b50 c30 d30 e20 f5 group longest first, a group closing when its
    estimate reaches 60: (b, c) = 80, then (d, e, f) = 55 as the leftover. The list is ordered by
    estimate, infinite first. Mutations: sort ascending; ``>`` for ``>=`` against the threshold; treat a
    missing file as 0 s; ignore the weight; close a group after adding a second file whatever the sum."""
    gate = launcher()
    seconds = {"a": 100.0, "b": 50.0, "c": 30.0, "d": 30.0, "e": 20.0, "f": 5.0, "g": 60.0, "w": 10.0}
    weights = {k: 1 for k in [*seconds, "u"]}
    weights["w"] = 2
    plan = gate.plan_batches(files=["f", "w", "u", "c", "a", "e", "g", "b", "d"], seconds=seconds,
                             weights=weights, threshold=60.0)
    assert [b.files for b in plan] == [("u",), ("a",), ("b", "c"), ("g",), ("d", "e", "f"), ("w",)], plan
    by = {b.files: b for b in plan}
    assert math.isinf(by[("u",)].estimate)
    assert [by[k].estimate for k in [("a",), ("b", "c"), ("g",), ("d", "e", "f"), ("w",)]] == [
        100.0, 80.0, 60.0, 55.0, 10.0]
    assert by[("w",)].weight == 2
    assert all(b.weight == 1 for b in plan if b.files != ("w",))


def test_a_group_closes_exactly_when_its_estimate_reaches_the_threshold() -> None:
    """The boundary of the grouping. x40 + z20 reaches 60 exactly and closes; y10 starts the next group.
    Mutation: close on ``>`` instead of ``>=``, so y joins and the plan is one batch of 70."""
    gate = launcher()
    plan = gate.plan_batches(files=["y", "x", "z"], seconds={"x": 40.0, "y": 10.0, "z": 20.0},
                             weights={"x": 1, "y": 1, "z": 1}, threshold=60.0)
    assert [(b.files, b.estimate) for b in plan] == [(("x", "z"), 60.0), (("y",), 10.0)]


@pytest.mark.rests_on(PLAN_ORDER)
@pytest.mark.parametrize("seed", [0, 1, 2, 3])
def test_plan_is_a_partition_with_the_grouping_invariants(seed: int) -> None:
    """Every input file appears in exactly one batch; the list is non-increasing in estimate; a
    multi-file batch holds only known, light, weight-1 files; a batch's estimate is the sum of its
    files' seconds (inf when unknown) and its weight the file's own when alone, else 1; a group was
    still under the threshold before its last file joined; at most one batch of light files stays under
    the threshold (the leftover). Mutations: drop the leftover group (a file lost); emit a file twice;
    group an unknown or weighted file; keep adding after the threshold is reached."""
    gate = launcher()
    rng = random.Random(seed)
    threshold = 90.0
    files = [f"t{i:02d}.py" for i in range(30)]
    seconds = {f: round(rng.uniform(1.0, 200.0), 3) for f in files if rng.random() < 0.8}
    weights = {f: (rng.choice([2, 3]) if rng.random() < 0.12 else 1) for f in files}
    plan = gate.plan_batches(files=list(files), seconds=dict(seconds), weights=dict(weights), threshold=threshold)
    assert sorted(f for b in plan for f in b.files) == sorted(files), "not a partition"
    estimates = [b.estimate for b in plan]
    assert estimates == sorted(estimates, reverse=True), estimates

    def light(f: str) -> bool:
        return f in seconds and seconds[f] < threshold and weights[f] == 1

    under = 0
    for b in plan:
        known = all(f in seconds for f in b.files)
        want = sum(seconds[f] for f in b.files) if known else math.inf
        assert b.estimate == want or math.isclose(b.estimate, want), (b, want)
        if len(b.files) > 1:
            assert all(light(f) for f in b.files), b
            assert b.weight == 1, b
            assert b.estimate - seconds[b.files[-1]] < threshold, f"{b} was already full before its last file"
        else:
            assert b.weight == weights[b.files[0]], b
        if all(light(f) for f in b.files) and b.estimate < threshold:
            under += 1
    assert under <= 1, f"{under} light batches under the threshold"
    assert any(len(b.files) > 1 for b in plan) and any(math.isinf(b.estimate) for b in plan), (
        "control: this seed must exercise grouping and an unknown file")


# --------------------------------------------------------------------------- 2: run_batches


def test_the_running_weight_never_exceeds_workers_and_does_reach_it(tmp_path: pathlib.Path) -> None:
    """The cap, from the concurrency profile rebuilt from ``started``/``ended``. Seven batches of weights
    2 1 1 2 1 4 1 (0.3 s each), workers 3: the summed weight at every start is at most 3 apart from the
    weight-4 batch, which runs alone (no other interval overlaps it); the profile REACHES 3 (positive
    control: the machine is filled, not only protected). Mutations: the admission test ``<`` for ``<=``
    (the peak falls to 2, the control reddens); ignore the weights and count batches (the peak passes
    3); start a batch heavier than ``workers`` beside others."""
    gate = launcher()
    spec = [(2, 0.3), (1, 0.3), (1, 0.3), (2, 0.3), (1, 0.3), (4, 0.3), (1, 0.3)]
    batches = batches_of(gate, spec)
    results = run(gate, batches, 3, tmp_path / "out", lambda b, i: sleeper(spec[i][1]))
    assert [r.index for r in results] == list(range(len(batches)))
    assert [r.returncode for r in results] == [0] * len(batches)
    heavy = 5
    others = [r for r in results if r.index != heavy and r.started < results[heavy].ended
              and results[heavy].started < r.ended]
    assert not others, f"the weight-4 batch overlapped {[r.index for r in others]}"
    assert peak_weight(results, skip=heavy) == 3, "the cap was exceeded or never reached"


@pytest.mark.rests_on(WEIGHT_CAP)
def test_a_batch_starts_only_after_the_batches_before_it_in_the_list(tmp_path: pathlib.Path) -> None:
    """The queue is first in, first out. Weights 1, 3, 1 with workers 3: batch 1 (weight 3) waits for
    batch 0 to end although batch 2 (weight 1) would fit beside batch 0, and batch 2 must not start
    before batch 1 does. Mutation: scan the list for the first batch that fits (skip ahead), so batch 2
    starts at once."""
    gate = launcher()
    spec = [(1, 0.5), (3, 0.2), (1, 0.2)]
    results = run(gate, batches_of(gate, spec), 3, tmp_path / "out", lambda b, i: sleeper(spec[i][1]))
    starts = [r.started for r in results]
    assert starts == sorted(starts), f"batches started out of list order: {starts}"
    assert results[1].started >= results[0].ended, "the weight-3 batch started beside batch 0"
    assert results[2].started >= results[1].started


@pytest.mark.rests_on(WEIGHT_CAP)
def test_children_log_to_their_own_file_and_get_the_batch_and_its_index(tmp_path: pathlib.Path) -> None:
    """``command_for(batch, index)`` is called with the batch object and its list index, and the child's
    stdout and stderr both land in ``out/batch-<index>.log``. Mutations: number the logs from 1 or by
    pid; send stderr to the parent's; call ``command_for`` with a copy or the wrong index."""
    gate = launcher()
    batches = batches_of(gate, [(1, 0.1), (1, 0.1), (1, 0.1)])
    calls: list[tuple[object, int]] = []

    def command_for(batch: object, index: int) -> list[str]:
        calls.append((batch, index))
        return py(f"import sys\nprint('OUT-{index}')\nprint('ERR-{index}', file=sys.stderr)")

    out = tmp_path / "out"
    run(gate, batches, 2, out, command_for)
    assert sorted(i for _, i in calls) == [0, 1, 2]
    assert all(batches[i] is b for b, i in calls)
    for i in range(3):
        log = (out / f"batch-{i}.log").read_text()
        assert f"OUT-{i}" in log and f"ERR-{i}" in log and f"-{(i + 1) % 3}" not in log, (i, log)


@pytest.mark.rests_on(LIST_ORDER)
def test_children_of_a_held_wide_slot_take_no_slot(tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Five children run AT ONCE under a wide ``tests`` hold (a private lock directory, three slots, all
    held here), and each ``slot.acquire("tests")`` in the child returns ``None`` (it inherited the
    token), so none waits. Control: the same child with the token stripped gives up (``SlotBusy``, exit
    7), so the hold is real. Mutation: build the child environment without ``ORPHEUS_JOB_SLOT`` (the
    five children wait and exit 7), or run them one at a time (the concurrency leg reddens)."""
    from tools.jobs import slot
    gate = launcher()
    for name in ("ORPHEUS_JOB_WAIT", "ORPHEUS_JOB_WIDTH", "ORPHEUS_JOB_PRIORITY"):
        monkeypatch.delenv(name, raising=False)
    monkeypatch.setenv("ORPHEUS_JOB_SLOT", "")  # this session's own token must not cover the private directory
    monkeypatch.setenv("ORPHEUS_JOB_DIR", str(tmp_path / "jobs"))
    monkeypatch.setenv("ORPHEUS_JOB_LIMIT", "3")
    child = textwrap.dedent(f"""
        import sys, time
        sys.path.insert(0, {str(REPO_ROOT)!r})
        from tools.jobs import slot
        try:
            held = slot.acquire("tests", wait=1.0)
        except slot.SlotBusy:
            print("BUSY"); raise SystemExit(7)
        print("NONE" if held is None else "SLOT")
        time.sleep(0.6)
        raise SystemExit(0 if held is None else 8)
    """)
    wide = slot.acquire("tests", width=3, wait=BOUND)
    if wide is None or wide.width != 3:
        raise RuntimeError("the control hold of three slots was not taken")
    try:
        env = dict(os.environ)
        stripped = subprocess.run([sys.executable, "-O", "-c", child], cwd=REPO_ROOT, capture_output=True,
                                  text=True, timeout=BOUND, check=False,
                                  env={k: v for k, v in env.items() if k != "ORPHEUS_JOB_SLOT"})
        results = run(gate, batches_of(gate, [(1, 1.0)] * 5), 5, tmp_path / "out", lambda b, i: py(child), env)
    finally:
        wide.release()
    assert stripped.returncode == 7 and "BUSY" in stripped.stdout, (stripped.returncode, stripped.stdout, stripped.stderr)
    assert [r.returncode for r in results] == [0] * 5, [r.returncode for r in results]
    assert all("NONE" in (tmp_path / "out" / f"batch-{r.index}.log").read_text() for r in results)
    assert peak_weight(results) == 5, "the five children did not run at once"


def test_a_sigkilled_child_gives_a_negative_code_and_a_failed_verdict_naming_its_index(
        tmp_path: pathlib.Path) -> None:
    """A child killed by a signal. Batch 1 sends ``SIGKILL`` to itself, batch 2 exits 5 (nothing
    selected: acceptable), batch 3 exits 1. The result code of batch 1 is ``-9`` (the ``subprocess``
    convention), and the verdict is not ok with ``failed == [1, 3]``. Mutations: map a signal death to
    0 or to ``abs(code)``; treat 5 as a failure; report only the first failure."""
    gate = launcher()
    kill = py("import os, signal\nos.kill(os.getpid(), signal.SIGKILL)")
    commands = [sleeper(0.1), kill, sleeper(0.1, 5), sleeper(0.1, 1)]
    results = run(gate, batches_of(gate, [(1, 0.1)] * 4), 4, tmp_path / "out", lambda b, i: commands[i])
    assert [r.returncode for r in results] == [0, -9, 5, 1]
    v = gate.verdict(results, collected=set(), reported=set())
    assert v.ok is False and sorted(v.failed) == [1, 3], v
    assert not v.missing and not v.unexpected


# --------------------------------------------------------------------------- 3: verdict (pure)


def test_verdict_failed_is_every_code_but_0_and_5() -> None:
    """Codes 0 and 5 pass; 1, 2, 3, 4, 75 and any negative code fail, each named by its index; with
    every id accounted for the verdict is ok exactly when none failed. Mutations: ``returncode > 0`` as
    the test (a signal death passes); drop 5 from the allowed set; allow 1."""
    gate = launcher()
    ok = gate.verdict([result(gate, 0, 0), result(gate, 1, 5)], collected={"a::t"}, reported={"a::t"})
    assert ok.ok is True and not ok.failed and not ok.missing and not ok.unexpected, ok
    codes = [0, 5, 1, 2, 3, 4, 75, -9, -15]
    bad = gate.verdict([result(gate, i, c) for i, c in enumerate(codes)], collected=set(), reported=set())
    assert bad.ok is False and sorted(bad.failed) == [2, 3, 4, 5, 6, 7, 8], bad


def test_a_missing_or_unexpected_node_id_fails_the_verdict_and_is_named() -> None:
    """Completeness. All batches exit 0 here. ``missing = collected - reported`` is named and fails;
    ``unexpected = reported - collected`` is named and fails; the equal sets pass. Mutations: drop the
    completeness check (the first two reading ok); compute ``missing`` from the symmetric difference;
    swap the two names."""
    gate = launcher()
    results = [result(gate, 0, 0), result(gate, 1, 0)]
    collected = {"a.py::t1", "a.py::t2", "b.py::t1"}
    same = gate.verdict(results, collected=collected, reported=set(collected))
    assert same.ok is True and not same.missing and not same.unexpected
    lost = gate.verdict(results, collected=collected, reported=collected - {"a.py::t2"})
    assert lost.ok is False and set(lost.missing) == {"a.py::t2"} and not lost.unexpected and not lost.failed, lost
    extra = gate.verdict(results, collected=collected, reported=collected | {"c.py::x"})
    assert extra.ok is False and set(extra.unexpected) == {"c.py::x"} and not extra.missing and not extra.failed, extra
    both = gate.verdict(results, collected=collected, reported={"a.py::t1", "b.py::t1", "c.py::x"})
    assert set(both.missing) == {"a.py::t2"} and set(both.unexpected) == {"c.py::x"} and both.ok is False


# --------------------------------------------------------------------------- 4: environment


def test_child_environment_sets_each_variable_only_where_the_caller_did_not() -> None:
    """Pure: the four thread variables become ``"1"`` and ``MPLBACKEND`` ``"Agg"`` where absent; the
    caller's ``OMP_NUM_THREADS=4`` and ``MPLBACKEND=svg`` stay; other keys are kept; the argument is
    not mutated and the result is a new dict. Mutations: assign unconditionally; mutate the argument;
    drop one of the five names (``VECLIB_MAXIMUM_THREADS`` is the likeliest)."""
    gate = launcher()
    given = {"PATH": "/x", "OMP_NUM_THREADS": "4", "MPLBACKEND": "svg"}
    copy = dict(given)
    got = gate.child_environment(given)
    assert given == copy and got is not given
    assert got["OMP_NUM_THREADS"] == "4" and got["MPLBACKEND"] == "svg" and got["PATH"] == "/x"
    assert [got[k] for k in THREADS[1:]] == ["1", "1", "1"]
    bare = gate.child_environment({})
    assert [bare[k] for k in THREADS] == ["1"] * 4 and bare["MPLBACKEND"] == "Agg"


@pytest.mark.rests_on(ENV_PURE, LIST_ORDER)
def test_the_child_receives_the_environment_it_is_given(tmp_path: pathlib.Path) -> None:
    """Through ``run_batches``: a child prints its five variables and a probe set only in the ``environ``
    argument (absent from this process). The caller's ``OPENBLAS_NUM_THREADS=2`` arrives, the rest are
    defaulted, the probe arrives. Mutations: pass the parent's ``os.environ`` instead of the argument
    (the probe is missing); apply ``child_environment`` over the caller's value."""
    gate = launcher()
    if "GATE_PROBE" in os.environ:
        raise RuntimeError("the probe must be absent from this process")
    environ = {"GATE_PROBE": "seen", **gate.child_environment({"OPENBLAS_NUM_THREADS": "2"})}
    code = py("import json, os\nprint(json.dumps({k: os.environ.get(k) for k in "
              "('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', "
              "'MPLBACKEND', 'GATE_PROBE')}))")
    out = tmp_path / "out"
    run(gate, batches_of(gate, [(1, 0.1)]), 1, out, lambda b, i: code, environ)
    seen = json.loads((out / "batch-0.log").read_text().strip().splitlines()[-1])
    assert seen == {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "1",
                    "VECLIB_MAXIMUM_THREADS": "1", "MPLBACKEND": "Agg", "GATE_PROBE": "seen"}, seen


# --------------------------------------------------------------------------- 5: accounting


@pytest.mark.rests_on(LIST_ORDER)
def test_wait4_accounting_reports_cpu_seconds_peak_memory_and_monotonic_times(tmp_path: pathlib.Path) -> None:
    """Child resources come from ``os.wait4``. A child that burns CPU until its ``process_time`` is 0.3 s
    and holds 1024 MB reports ``cpu_seconds`` above 0.2 and a ``peak_rss`` of at least 900 MiB in itself and 200 MiB above a
    trivial child's (on Linux ``ru_maxrss`` has the size of the forking process as a floor under both children, and
    that floor is this pytest session's own size, which is not controlled: two runtimes read 172 MB and 240 MB under a
    400 MB child, so the child is sized well above any floor a session reaches); a child that SLEEPS 0.4 s reports ``cpu_seconds``
    below 0.2 although its wall time is 0.4 s; ``started``/``ended`` are ``time.monotonic()`` readings
    inside the call and ``wall`` agrees with them. Mutations: use wall time as the CPU time; report the
    parent's own resources (``RUSAGE_SELF``); a constant ``peak_rss``; stamp with ``time.time()``."""
    gate = launcher()
    burn = py("import time\nblock = b'\\x01' * (1024 * 1024 * 1024)\n"
              "while time.process_time() < 0.3:\n    pass\nprint(len(block))")
    commands = [burn, sleeper(0.4), py("pass")]
    t0 = time.monotonic()
    results = run(gate, batches_of(gate, [(1, 0.3)] * 3), 3, tmp_path / "out", lambda b, i: commands[i])
    t1 = time.monotonic()
    spin, nap, trivial = results
    assert spin.cpu_seconds > 0.2, spin.cpu_seconds
    assert nap.cpu_seconds < 0.2 and nap.wall >= 0.35, (nap.cpu_seconds, nap.wall)
    mib = 1024 * 1024
    assert spin.peak_rss >= 900 * mib and spin.peak_rss - trivial.peak_rss >= 200 * mib and trivial.peak_rss > 0, (
        spin.peak_rss, trivial.peak_rss)
    for r in results:
        assert t0 <= r.started <= r.ended <= t1, (t0, r.started, r.ended, t1)
        assert abs(r.wall - (r.ended - r.started)) < 0.05, (r.wall, r.ended - r.started)


# --------------------------------------------------------------------------- 6: main

MINI = {
    "test_a.py": """
        import json, os, pathlib
        from tools.jobs import slot

        def test_the_wide_hold_is_inherited_and_visible():
            report = slot.status()["tests"]
            pathlib.Path(os.environ["GATE_PROBE_OUT"]).write_text(json.dumps(
                {"taken": report["taken"], "token": os.environ.get("ORPHEUS_JOB_SLOT", "")}))

        def test_other():
            pass
    """,
    "test_b.py": """
        import pytest

        def test_ok():
            pass

        @pytest.mark.slow
        def test_slow_and_wrong():
            raise AssertionError("a slow test ran although the expression deselects it")
    """,
}
DIES = """
    import os

    def test_before():
        pass

    def test_dies_with_code_zero():
        os._exit(0)

    def test_after():
        pass
"""


def mini_project(root: pathlib.Path, files: dict[str, str]) -> pathlib.Path:
    project = root / "mini"
    project.mkdir()
    for name, body in files.items():
        (project / name).write_text(textwrap.dedent(body))
    return project


def job_env(tmp: pathlib.Path, extra: dict[str, str] | None = None) -> dict[str, str]:
    """A clean job environment on a private lock directory, so the launcher under test never meets this session's slot."""
    drop = ("ORPHEUS_JOB_SLOT", "ORPHEUS_JOB_WAIT", "ORPHEUS_JOB_PRIORITY", "ORPHEUS_JOB_WIDTH",
            "ORPHEUS_JOB_LIMIT", "PYTEST_XDIST_WORKER", "GITHUB_SHA")
    env = {k: v for k, v in os.environ.items() if k not in drop}
    env["ORPHEUS_JOB_DIR"] = str(tmp / "jobs")
    env["GATE_PROBE_OUT"] = str(tmp / "probe.json")
    env.update(extra or {})
    return env


def run_main(tmp: pathlib.Path, project: pathlib.Path, *extra: str, out_name: str = "gate-out",
             env_extra: dict[str, str] | None = None) -> tuple[subprocess.CompletedProcess[str], pathlib.Path]:
    out = tmp / out_name
    done = subprocess.run([sys.executable, "-O", "-m", "tools.jobs", "gate", "--workers", "2", "--out", str(out),
                           *extra, str(project)], cwd=REPO_ROOT, env=job_env(tmp, env_extra), capture_output=True,
                          text=True, timeout=BOUND, check=False)
    return done, out


@pytest.mark.rests_on(WEIGHT_CAP, VERDICT_CODES, VERDICT_NODES, ENV_PURE)
def test_main_runs_a_mini_project_complete_under_a_wide_hold_and_honours_the_marker_expression(
        tmp_path: pathlib.Path) -> None:
    """``python -m tools.jobs gate --workers 2 --out DIR -m "not slow" PROJECT`` exits 0 on a project whose
    only failing test is marked ``slow``; the out directory (not created beforehand) holds a parsable
    ``summary.json``; and a test inside a child session sees all three ``tests`` slots taken (the
    launcher holds the kind at full width) and the token. Mutations: acquire one slot (``taken`` is 1);
    leave the token out of the child environment; pass no ``-m`` to the children or the collection
    (the slow test runs and the exit is not 0, or the id sets differ)."""
    project = mini_project(tmp_path, MINI)
    done, out = run_main(tmp_path, project, "-m", "not slow")
    assert done.returncode == 0, (done.returncode, done.stdout[-800:], done.stderr[-800:])
    json.loads((out / "summary.json").read_text())
    probe = json.loads((tmp_path / "probe.json").read_text())
    assert probe["taken"] == 3 and probe["token"].startswith("tests:"), probe


@pytest.mark.rests_on(VERDICT_CODES)
def test_main_fails_when_a_test_fails(tmp_path: pathlib.Path) -> None:
    """The same project without the expression: the slow test fails, ``main`` exits non-zero and still
    writes ``summary.json``. Mutations: return 0 whatever the verdict; exit 1 before writing the summary."""
    project = mini_project(tmp_path, MINI)
    done, out = run_main(tmp_path, project)
    assert done.returncode not in (0, 75), (done.returncode, done.stdout[-800:], done.stderr[-800:])
    json.loads((out / "summary.json").read_text())


@pytest.mark.rests_on(VERDICT_NODES)
def test_main_fails_when_a_batch_exits_zero_with_node_ids_unreported(tmp_path: pathlib.Path) -> None:
    """Completeness end to end. One test calls ``os._exit(0)``: its session ends with code 0 and writes
    no JUnit file, so three collected ids are never reported. ``main`` must exit non-zero. Mutation:
    drop the completeness comparison (the exit codes are all 0, so ``main`` returns 0)."""
    project = mini_project(tmp_path, {"test_dies.py": DIES})
    done, out = run_main(tmp_path, project)
    assert done.returncode not in (0, 75), (done.returncode, done.stdout[-800:], done.stderr[-800:])
    json.loads((out / "summary.json").read_text())


# --------------------------------------------------------------------------- 7: shards across machines (#799)

SHARD_FILE = """
    import os

    def test_one():
        if os.environ.get("GATE_FAIL") == "1":
            raise AssertionError("this shard was told to fail")
"""
SHARD_NAMES = {f"test_s{i}.py" for i in range(4)}
SHARD_ID = ME + "test_shard_files_is_a_balanced_deterministic_partition"


def shard_files_of(gate: ModuleType, files: list[str], seconds: dict[str, float], shards: int) -> list[list[str]]:
    return gate.shard_files(files=files, seconds=seconds, shards=shards)


def test_shard_files_is_a_balanced_deterministic_partition() -> None:
    """Greedy longest-first into the least-loaded shard (ties to the lowest index). a10 b9 c5 d3 e2 on two
    shards: a->0, b->1, c->1 (14), d->0 (13), e->0 (15), so ``[{a,d,e},{b,c}]``. Mutations: ascending
    order (gives ``[{e,c,a},{d,b}]``); the most-loaded shard instead of the least; round-robin dealing
    (the launcher's old ``shard``); drop a file; return fewer or more than ``shards`` lists."""
    gate = launcher()
    got = shard_files_of(gate, ["c", "e", "a", "d", "b"], {"a": 10.0, "b": 9.0, "c": 5.0, "d": 3.0, "e": 2.0}, 2)
    assert [set(g) for g in got] == [{"a", "d", "e"}, {"b", "c"}], got
    assert sorted(f for g in got for f in g) == ["a", "b", "c", "d", "e"]


@pytest.mark.rests_on(SHARD_ID)
def test_an_unrecorded_file_counts_as_the_mean_of_the_recorded_ones() -> None:
    """a10 b6 c6 recorded, ``u`` not: it counts 22/3 = 7.33, so the order is a, u, b, c and the shards are
    ``[{a,c},{u,b}]``. Counted as 1.0 it would sort last and give ``[{a,u},{b,c}]``; counted as 0 it
    ties with nothing. With no record at all every file counts 1.0 and three files on two shards split
    2 and 1. Mutations: unrecorded as 0 or as 1.0 whatever the others; the mean of all files, not the
    recorded ones; a crash on an empty table."""
    gate = launcher()
    got = shard_files_of(gate, ["u", "a", "b", "c"], {"a": 10.0, "b": 6.0, "c": 6.0}, 2)
    assert [set(g) for g in got] == [{"a", "c"}, {"u", "b"}], got
    bare = shard_files_of(gate, ["x", "y", "z"], {}, 2)
    assert sorted(len(g) for g in bare) == [1, 2] and sorted(f for g in bare for f in g) == ["x", "y", "z"], bare


@pytest.mark.rests_on(SHARD_ID)
@pytest.mark.parametrize("seed", [0, 1, 2])
def test_shard_files_gives_the_same_partition_whatever_the_input_order_and_bounds_the_imbalance(seed: int) -> None:
    """Equal seconds are in the data on purpose (ties must break by name, not by input position). Twenty
    shuffles of the input give the identical list of lists; every file is in exactly one of ``shards``
    lists; and the spread between the heaviest and lightest shard is at most the longest single file
    (the bound of the greedy rule). Mutations: break ties by input position; use a set's iteration
    order; assign by hash of the name."""
    gate = launcher()
    rng = random.Random(seed)
    files = [f"t{i:02d}.py" for i in range(24)]
    seconds = {f: float(rng.choice([5, 5, 5, 10, 20, 40, 80])) for f in files[:20]}
    first = shard_files_of(gate, list(files), seconds, 4)
    assert len(first) == 4 and sorted(f for g in first for f in g) == sorted(files)
    for _ in range(20):
        shuffled = list(files)
        rng.shuffle(shuffled)
        assert shard_files_of(gate, shuffled, dict(seconds), 4) == first
    mean = sum(seconds.values()) / len(seconds)
    load = [sum(seconds.get(f, mean) for f in g) for g in first]
    assert max(load) - min(load) <= max(seconds.values()) + 1e-9, load


@pytest.mark.rests_on(SHARD_ID)
def test_more_shards_than_files_leaves_empty_shards_not_missing_ones() -> None:
    """Two files on four shards: four lists, two of them empty, each file once. Mutation: return only the
    non-empty shards (a runtime would then be asked for a shard that does not exist)."""
    gate = launcher()
    got = shard_files_of(gate, ["a", "b"], {"a": 3.0, "b": 2.0}, 4)
    assert len(got) == 4 and sorted(f for g in got for f in g) == ["a", "b"]
    assert sorted(len(g) for g in got) == [0, 0, 1, 1]


@pytest.fixture(scope="module")
def shard_runs(tmp_path_factory: pytest.TempPathFactory) -> dict[str, tuple[subprocess.CompletedProcess[str], pathlib.Path]]:
    """Four ``main`` runs over a four-file project: shard 1/2, shard 2/2, shard 2/2 with every test failing,
    and shard 2/2 stamped with another commit (``GITHUB_SHA``, read by ``runner_stamp``)."""
    root = tmp_path_factory.mktemp("shards")
    project = mini_project(root, {f"test_s{i}.py": SHARD_FILE for i in range(4)})
    plan = [("one", "1/2", {}), ("two", "2/2", {}), ("two_failed", "2/2", {"GATE_FAIL": "1"}),
            ("two_other", "2/2", {"GITHUB_SHA": "0123abcd-other-commit"})]
    runs = {name: run_main(root, project, "--shard", shard, out_name=name, env_extra=env) for name, shard, env in plan}
    return runs


def summary_of(out: pathlib.Path) -> dict:
    return json.loads((out / "summary.json").read_text())


def names(paths: Sequence[str]) -> set[str]:
    return {pathlib.PurePosixPath(p.split("::", 1)[0]).name for p in paths}


@pytest.mark.rests_on(SHARD_ID, VERDICT_NODES)
def test_main_shard_runs_and_accounts_for_its_own_files_only(shard_runs: dict) -> None:
    """``--shard K/N`` (1-based): each summary records ``shard``, ``shards``, its ``files`` and the
    ``collected`` node ids of those files only; the two shards' file lists are disjoint, cover the four
    files (the partition was computed on the WHOLE collection) and hold two each; the batches that ran
    are the shard's files. Mutations: ignore ``--shard`` (every file in both); collect only the shard's
    files and partition those; record the whole collection in ``collected``; run files outside the shard."""
    for name in ("one", "two", "two_other"):
        done = shard_runs[name][0]
        assert done.returncode == 0, (name, done.returncode, done.stdout[-600:], done.stderr[-600:])
    s1, s2 = summary_of(shard_runs["one"][1]), summary_of(shard_runs["two"][1])
    assert (s1["shard"], s1["shards"], s2["shard"], s2["shards"]) == (1, 2, 2, 2)
    f1, f2 = names(s1["files"]), names(s2["files"])
    assert not (f1 & f2) and f1 | f2 == SHARD_NAMES and len(f1) == len(f2) == 2, (f1, f2)
    for s, mine in ((s1, f1), (s2, f2)):
        assert names(s["collected"]) == mine and len(s["collected"]) == 2, s["collected"]
        assert names(f for b in s["batches"] for f in b["files"]) == mine
        assert s["verdict"] == "ok" and s["missing"] == [] and s["unexpected"] == []


def test_main_refuses_a_malformed_shard_before_running(tmp_path: pathlib.Path) -> None:
    """``K/N`` needs ``1 <= K <= N``. Control first: ``--shard 1/1`` runs the whole project and exits 0 (so
    an unknown option cannot pass this gate). Then ``0/2``, ``3/2``, ``1/0`` and ``abc`` each exit non-zero
    and leave no ``summary.json``. Mutations: accept ``0/2`` as the whole tree; accept ``K > N`` as an
    empty shard that reports ok (a runtime billed for nothing and a green verdict)."""
    project = mini_project(tmp_path, {"test_s0.py": SHARD_FILE})
    done, out = run_main(tmp_path, project, "--shard", "1/1", out_name="control")
    assert done.returncode == 0 and summary_of(out)["shards"] == 1, (done.returncode, done.stdout, done.stderr)
    for bad in ("0/2", "3/2", "1/0", "abc"):
        done, out = run_main(tmp_path, project, "--shard", bad, out_name="bad")
        assert done.returncode != 0 and not (out / "summary.json").exists(), (bad, done.returncode, done.stdout, done.stderr)


def merge_runs(tmp: pathlib.Path, *dirs: pathlib.Path, out_name: str = "merged") -> tuple[subprocess.CompletedProcess[str], pathlib.Path, str]:
    out = tmp / out_name
    done = subprocess.run([sys.executable, "-O", "-m", "tools.jobs", "gate", "merge", *map(str, dirs), "--out", str(out)],
                          cwd=REPO_ROOT, env=job_env(tmp), capture_output=True, text=True, timeout=BOUND, check=False)
    return done, out, (done.stdout + done.stderr).lower()


def copy_of(src: pathlib.Path, tmp: pathlib.Path, name: str) -> pathlib.Path:
    import shutil
    dst = tmp / name
    shutil.copytree(src, dst)
    return dst


@pytest.mark.rests_on(ME + "test_main_shard_runs_and_accounts_for_its_own_files_only")
def test_merge_of_two_complete_shards_is_ok_in_either_order(tmp_path: pathlib.Path, shard_runs: dict) -> None:
    """The positive leg of every merge gate. ``gate merge ONE TWO --out DIR`` exits 0 and writes a
    parsable merged ``summary.json`` (verdict ok, ``shards`` 2) and a ``durations.json`` whose ``seconds``
    name the four files; the order of the directories does not matter. Mutations: require ``N`` to be
    passed; write no durations; sort failures by directory order."""
    one, two = shard_runs["one"][1], shard_runs["two"][1]
    for order, name in (((one, two), "m1"), ((two, one), "m2")):
        done, out, text = merge_runs(tmp_path, *order, out_name=name)
        assert done.returncode == 0, (done.returncode, text[-800:])
        merged = summary_of(out)
        assert merged["verdict"] == "ok" and merged["shards"] == 2, merged
        assert names(json.loads((out / "durations.json").read_text())["seconds"]) == SHARD_NAMES


@pytest.mark.rests_on(ME + "test_merge_of_two_complete_shards_is_ok_in_either_order")
@pytest.mark.parametrize("case", ["missing", "duplicate", "commit", "failed"])
def test_merge_refuses_each_incomplete_set_of_shards_and_names_the_cause(tmp_path: pathlib.Path, shard_runs: dict, case: str) -> None:
    """Each case exits non-zero with its cause in the output: ``missing`` (only shard 1 given: names
    ``missing`` and shard 2), ``duplicate`` (shard 1 twice), ``commit`` (shard 2 stamped with another
    commit), ``failed`` (shard 2 whose own verdict is failed). Mutations, one per case: treat N as the
    number of directories; key shards by directory (a copy counts as another shard); drop the stamp
    comparison; read only the union of ids and not each shard's verdict."""
    one, two = shard_runs["one"][1], shard_runs["two"][1]
    if case == "failed":
        if shard_runs["two_failed"][0].returncode == 0:
            raise RuntimeError("control: the failing shard must itself exit non-zero")
    dirs = {"missing": (one,), "duplicate": (one, copy_of(one, tmp_path, "one_again")),
            "commit": (one, shard_runs["two_other"][1]), "failed": (one, shard_runs["two_failed"][1])}[case]
    done, out, text = merge_runs(tmp_path, *dirs)
    assert done.returncode != 0, (case, done.returncode, text[-600:])
    needed = {"missing": ("missing", "2"), "duplicate": ("duplicate",), "commit": ("commit",), "failed": ("failed",)}[case]
    assert all(word in text for word in needed), (case, needed, text[-600:])
    assert not (out / "summary.json").exists() or summary_of(out).get("verdict") != "ok"


@pytest.mark.rests_on(ME + "test_merge_of_two_complete_shards_is_ok_in_either_order")
@pytest.mark.parametrize("case", ["id_in_two_shards", "shards_count", "unreported_id"])
def test_merge_checks_the_union_of_node_ids_and_the_shard_count(tmp_path: pathlib.Path, shard_runs: dict, case: str) -> None:
    """Tampered copies of good shards. ``id_in_two_shards``: shard 2's ``collected`` also lists one of
    shard 1's ids; the output names that id. ``shards_count``: shard 2 claims ``shards`` 3 against shard
    1's 2; the output says ``shards``. ``unreported_id``: shard 1's JUnit files are deleted, so its ids
    were collected and never reported; the output names one. Mutations: compare the union sizes only;
    skip the count comparison; read reported ids from ``collected`` instead of the JUnit files."""
    one, two = copy_of(shard_runs["one"][1], tmp_path, "one"), copy_of(shard_runs["two"][1], tmp_path, "two")
    s1, s2 = summary_of(one), summary_of(two)
    probe = s1["collected"][0]
    if case == "id_in_two_shards":
        s2["collected"] = [*s2["collected"], probe]
        (two / "summary.json").write_text(json.dumps(s2))
        word = probe.lower()
    elif case == "shards_count":
        s2["shards"] = 3
        (two / "summary.json").write_text(json.dumps(s2))
        word = "shards"
    else:
        for xml in one.glob("batch-*.xml"):
            xml.unlink()
        word = probe.lower()
    done, _, text = merge_runs(tmp_path, one, two)
    assert done.returncode != 0 and word in text, (case, done.returncode, word, text[-600:])


# --------------------------------------------------------------------------- 8: how many slots the launcher takes


@pytest.mark.rests_on(ME + "test_main_runs_a_mini_project_complete_under_a_wide_hold_and_honours_the_marker_expression")
def test_main_slots_one_takes_a_single_slot_and_the_default_takes_all(tmp_path: pathlib.Path) -> None:
    """``--slots 1`` holds one ``tests`` slot and ``--slots 2`` two (a test inside a child session sees ``taken`` 1) and still
    passes the token; an unknown value is refused before anything runs. The control is the same project
    without the option, which sees ``taken`` 3 (the wide-hold gate above pins it too, so a launcher that
    ignores the option reddens here). On a shared laptop the wide hold starves every other session while
    it waits for the last slot; ``one`` is the spelling that does not. Mutations: ignore the option
    (``taken`` 3); take no slot (``taken`` 0 and no token)."""
    project = mini_project(tmp_path, MINI)
    done, _ = run_main(tmp_path, project, "-m", "not slow", "--slots", "1", out_name="one")
    assert done.returncode == 0, (done.returncode, done.stdout[-600:], done.stderr[-600:])
    probe = json.loads((tmp_path / "probe.json").read_text())
    assert probe["taken"] == 1 and probe["token"].startswith("tests:"), probe
    two, _ = run_main(tmp_path, project, "-m", "not slow", "--slots", "2", out_name="two")
    assert two.returncode == 0 and json.loads((tmp_path / "probe.json").read_text())["taken"] == 2
    bad, out = run_main(tmp_path, project, "--slots", "two", out_name="bad")
    assert bad.returncode != 0 and not (out / "summary.json").exists(), (bad.returncode, bad.stdout, bad.stderr)


# --------------------------------------------------------------------------- 9: the amend pass (qa review, #799)

SLEEPER = """
    import os, pathlib, time

    def test_sleeps():
        pathlib.Path(os.environ["GATE_PID_OUT"]).write_text(str(os.getpid()))
        time.sleep(60)
"""
MAIN_RUN = ME + "test_main_runs_a_mini_project_complete_under_a_wide_hold_and_honours_the_marker_expression"
MERGE_OK = ME + "test_merge_of_two_complete_shards_is_ok_in_either_order"


def text_of(done: subprocess.CompletedProcess[str]) -> str:
    return (done.stdout + done.stderr).lower()


@pytest.mark.rests_on(MAIN_RUN)
def test_main_refuses_a_nonempty_out_and_leaves_it_untouched(tmp_path: pathlib.Path) -> None:
    """B1/B2. An existing empty ``--out`` is accepted; a second run into the same directory exits non-zero
    naming it and changes nothing (the old ``summary.json`` bytes are kept, no old JUnit file is read as
    the new run's). Mutation: ``mkdir(exist_ok=True)`` with no emptiness check (the second run exits 0)."""
    project = mini_project(tmp_path, {"test_s0.py": SHARD_FILE})
    (tmp_path / "reused").mkdir()
    first, out = run_main(tmp_path, project, out_name="reused")
    assert first.returncode == 0, (first.stdout, first.stderr)
    before = (out / "summary.json").read_bytes()
    again, _ = run_main(tmp_path, project, out_name="reused")
    assert again.returncode != 0 and str(out).lower() in text_of(again), (again.returncode, again.stdout, again.stderr)
    assert (out / "summary.json").read_bytes() == before


@pytest.mark.rests_on(MERGE_OK)
def test_merge_refuses_a_nonempty_out(tmp_path: pathlib.Path, shard_runs: dict) -> None:
    """The merge directory follows the same rule. Mutation: write into an existing directory."""
    one, two = shard_runs["one"][1], shard_runs["two"][1]
    first, out, _ = merge_runs(tmp_path, one, two, out_name="m")
    assert first.returncode == 0
    again, _, text = merge_runs(tmp_path, one, two, out_name="m")
    assert again.returncode != 0 and str(out).lower() in text, (again.returncode, text[-400:])


@pytest.mark.rests_on(MERGE_OK)
@pytest.mark.parametrize("field,word", [("marker", "marker"), ("targets", "targets"),
                                        ("durations_digest", "durations"), ("collection_digest", "collection")])
def test_merge_requires_the_shards_to_share_the_collection_marker_targets_and_durations(
        tmp_path: pathlib.Path, shard_runs: dict, field: str, word: str) -> None:
    """B3. Shard 2's copy records another value of one shared field; the merge refuses and names the field.
    Mutations: drop the comparison of that field."""
    one, two = copy_of(shard_runs["one"][1], tmp_path, "one"), copy_of(shard_runs["two"][1], tmp_path, "two")
    s2 = summary_of(two)
    s2[field] = ["tampered"] if isinstance(s2[field], list) else "tampered"
    (two / "summary.json").write_text(json.dumps(s2))
    done, _, text = merge_runs(tmp_path, one, two)
    assert done.returncode != 0 and word in text, (field, done.returncode, text[-600:])


@pytest.mark.rests_on(MERGE_OK)
def test_merge_requires_the_union_of_the_shards_to_be_the_whole_collection(tmp_path: pathlib.Path, shard_runs: dict) -> None:
    """B3. A shard that forgets a file it should have run: shard 2's ``collected`` loses one id while the
    digest of the whole collection stays; the output says ``union``. Mutation: skip the hash comparison."""
    one, two = copy_of(shard_runs["one"][1], tmp_path, "one"), copy_of(shard_runs["two"][1], tmp_path, "two")
    s2 = summary_of(two)
    s2["collected"] = s2["collected"][1:]
    (two / "summary.json").write_text(json.dumps(s2))
    done, _, text = merge_runs(tmp_path, one, two)
    assert done.returncode != 0 and "union" in text, (done.returncode, text[-600:])


@pytest.mark.rests_on(SHARD_ID, MERGE_OK)
def test_shards_run_with_and_without_a_durations_file_are_not_mergeable(tmp_path: pathlib.Path) -> None:
    """B3 end to end, and ``--durations`` through ``main``. Shard 1/2 is given a table that puts
    ``test_s0.py`` alone in shard 1 (its files are exactly that, so the table was read); shard 2/2 is not,
    so it partitions otherwise and the two runs overlap or leave a file out. Both exit 0 on their own; the
    merge refuses and names the durations. Mutation: ignore ``--durations``; do not compare its digest."""
    project = mini_project(tmp_path, {f"test_s{i}.py": SHARD_FILE for i in range(4)})
    table = tmp_path / "table.json"
    table.write_text(json.dumps({"seconds": {"test_s0.py": 100.0, "test_s1.py": 1.0, "test_s2.py": 1.0, "test_s3.py": 1.0}}))
    first, one = run_main(tmp_path, project, "--shard", "1/2", "--durations", str(table), out_name="d1")
    second, two = run_main(tmp_path, project, "--shard", "2/2", out_name="d2")
    assert first.returncode == 0 and second.returncode == 0, (first.stderr, second.stderr)
    s1 = summary_of(one)
    assert s1["files"] == ["test_s0.py"] and s1["peak_rss_floor_bytes"] > 0, s1
    done, _, text = merge_runs(tmp_path, one, two)
    assert done.returncode != 0 and "durations" in text, (done.returncode, text[-600:])


@pytest.mark.rests_on(LIST_ORDER)
def test_a_sigterm_while_a_child_has_exited_unreaped_does_not_crash_the_launcher(tmp_path: pathlib.Path) -> None:
    """B4. Two children, the first exits at once and is not looked at again for a second (``POLL`` set to
    1.0), the second sleeps; a ``SIGTERM`` to this process arrives at 0.5 s. The launcher forwards it with
    ``os.kill`` (never ``Popen.send_signal``, which reaps an exited child and breaks the next ``wait4``) and
    returns ``[0, -15]``. Run in a child interpreter so the mutation 'no handler installed' kills a
    scratch process and not this session. Mutation: ``send_signal`` in the forwarder (``ChildProcessError``)."""
    script = textwrap.dedent(f"""
        import json, os, pathlib, signal, sys, threading
        sys.path.insert(0, {str(REPO_ROOT)!r})
        from tools.jobs import gate
        gate.POLL = 1.0
        threading.Timer(0.5, lambda: os.kill(os.getpid(), signal.SIGTERM)).start()
        batches = [gate.Batch(("a",), 1.0, 1), gate.Batch(("b",), 1.0, 1)]
        commands = [[sys.executable, "-O", "-c", "pass"], [sys.executable, "-O", "-c", "import time; time.sleep(30)"]]
        out = pathlib.Path(sys.argv[1]); out.mkdir()
        results = gate.run_batches(batches=batches, workers=2, command_for=lambda b, i: commands[i], out=out,
                                   environ=dict(os.environ))
        print(json.dumps([r.returncode for r in results]))
    """)
    done = subprocess.run([sys.executable, "-O", "-c", script, str(tmp_path / "race")], cwd=REPO_ROOT,
                          capture_output=True, text=True, timeout=BOUND, check=False)
    assert done.returncode == 0 and json.loads(done.stdout.strip().splitlines()[-1]) == [0, -15], (
        done.returncode, done.stdout, done.stderr[-800:])


@pytest.mark.rests_on(MAIN_RUN, VERDICT_CODES)
@pytest.mark.parametrize("signum", [signal.SIGTERM, signal.SIGINT, signal.SIGHUP])
def test_a_signal_to_the_launcher_ends_its_children_and_leaves_a_failed_summary(
        tmp_path: pathlib.Path, signum: signal.Signals) -> None:
    """B4/V1 end to end, for ``SIGTERM``, ``SIGINT`` and ``SIGHUP`` (children lead their own process groups, so
    none reaches them unforwarded). One worker, two files; the first test records its pid and sleeps. The signal to the
    launcher ends that session (the pid is gone when the launcher exits), starts no second batch, writes a
    ``summary.json`` whose verdict is failed with batch 0 in ``failed_batches`` and batch 1 in
    ``unstarted_batches``, and exits non-zero. Mutation: the handler is never installed (the launcher dies
    by the signal with no summary and the child is orphaned)."""
    project = mini_project(tmp_path, {"test_a.py": SLEEPER, "test_b.py": "def test_b():\n    pass\n"})
    pidfile, out = tmp_path / "child.pid", tmp_path / "term-out"
    env = job_env(tmp_path, {"GATE_PID_OUT": str(pidfile)})
    proc = subprocess.Popen([sys.executable, "-O", "-m", "tools.jobs", "gate", "--workers", "1", "--slots", "1",
                             "--out", str(out), str(project)], cwd=REPO_ROOT, env=env, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, text=True)
    try:
        deadline = time.monotonic() + BOUND
        while not (pidfile.exists() and pidfile.read_text().strip()):
            if time.monotonic() > deadline or proc.poll() is not None:
                raise RuntimeError("the sleeping test never started")
            time.sleep(0.1)
        child = int(pidfile.read_text())
        proc.send_signal(signum)
        stdout, stderr = proc.communicate(timeout=BOUND)
    finally:
        if proc.poll() is None:
            proc.kill()
    assert proc.returncode != 0, (proc.returncode, stdout[-400:], stderr[-400:])
    summary = summary_of(out)
    assert summary["verdict"] == "failed" and summary["failed_batches"] == [0, 1] and summary["unstarted_batches"] == [1], summary
    try:
        os.kill(child, 0)
    except ProcessLookupError:
        return
    raise RuntimeError(f"the child session {child} outlived the launcher")


@pytest.mark.rests_on(MAIN_RUN)
def test_an_empty_selection_fails_unless_allowed(tmp_path: pathlib.Path) -> None:
    """S1. ``-m nomatch_zz`` selects nothing: the run exits non-zero with verdict failed; with
    ``--allow-empty`` it exits 0. Mutation: treat an empty collection as complete."""
    project = mini_project(tmp_path, {"test_s0.py": SHARD_FILE})
    done, out = run_main(tmp_path, project, "-m", "nomatch_zz", out_name="e1")
    assert done.returncode != 0 and summary_of(out)["verdict"] == "failed", (done.returncode, done.stdout, done.stderr)
    allowed, _ = run_main(tmp_path, project, "-m", "nomatch_zz", "--allow-empty", out_name="e2")
    assert allowed.returncode == 0, (allowed.stdout, allowed.stderr)


def test_the_tree_stamp_moves_with_the_commit_the_tracked_diff_and_the_untracked_files(
        tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """S2. In a scratch repository: the stamp is stable between two reads; an ignored file does not move
    it; an untracked file under ``scratch/`` does not move it (only ``orpheus/``, ``tests/`` and ``tools/`` are read);
    a tracked edit moves ``tree`` and not ``commit``; a new untracked file under ``tools/`` moves it; changing that
    file's content moves it again; a directory that is no checkout stamps ``local``; ``GITHUB_SHA`` wins
    for the commit. Mutations: hash only the file names of untracked files; skip ``git diff HEAD``."""
    gate = launcher()
    monkeypatch.delenv("GITHUB_SHA", raising=False)
    repo = tmp_path / "r"
    repo.mkdir()

    def git(*args: str) -> None:
        subprocess.run(["git", "-c", "user.email=a@b", "-c", "user.name=n", *args], cwd=repo, check=True, capture_output=True)

    git("init", "-q")
    (repo / "tools").mkdir()
    (repo / "scratch").mkdir()
    (repo / "tools" / "a.txt").write_text("1\n")
    (repo / ".gitignore").write_text("junk\n")
    git("add", ".")
    git("commit", "-q", "-m", "x")
    base = gate.tree_stamp(repo)
    assert len(base["commit"]) == 40 and gate.tree_stamp(repo) == base
    (repo / "tools" / "junk").write_text("ignored")
    assert gate.tree_stamp(repo) == base
    (repo / "scratch" / "big.log").write_text("not read: the main checkout holds 131 GB of these")
    assert gate.tree_stamp(repo) == base
    (repo / "tools" / "a.txt").write_text("2\n")
    edited = gate.tree_stamp(repo)
    assert edited["commit"] == base["commit"] and edited["tree"] != base["tree"]
    (repo / "tools" / "new.txt").write_text("u1")
    added = gate.tree_stamp(repo)
    assert added["tree"] != edited["tree"]
    (repo / "tools" / "new.txt").write_text("u2")
    assert gate.tree_stamp(repo)["tree"] != added["tree"]
    plain = tmp_path / "plain"
    plain.mkdir()
    assert gate.tree_stamp(plain)["commit"] == "local"
    monkeypatch.setenv("GITHUB_SHA", "abc123")
    assert gate.tree_stamp(repo)["commit"] == "abc123"


@pytest.mark.rests_on(MERGE_OK)
@pytest.mark.parametrize("case", ["local", "tree", "none"])
def test_merge_refuses_an_unstamped_or_differently_patched_tree(tmp_path: pathlib.Path, shard_runs: dict, case: str) -> None:
    """S2. ``local`` as the commit of both shards (no checkout, no ``GITHUB_SHA``) is refused, the output
    saying ``local``; shards with the same commit and another ``tree`` stamp are refused, the output
    saying ``tree``. Mutations: accept ``local``; compare the commit only."""
    one, two = copy_of(shard_runs["one"][1], tmp_path, "one"), copy_of(shard_runs["two"][1], tmp_path, "two")
    for directory in (one, two):
        s = summary_of(directory)
        if case == "local":
            s["runner"]["commit"] = "local"
        elif case == "none":
            s["runner"]["tree"] = "none"
        elif directory == two:
            s["runner"]["tree"] = "another-patch"
        (directory / "summary.json").write_text(json.dumps(s))
    done, _, text = merge_runs(tmp_path, one, two)
    assert done.returncode != 0 and case in text, (case, done.returncode, text[-600:])


@pytest.mark.rests_on(LIST_ORDER)
def test_a_batch_over_its_timeout_is_killed_with_its_process_group_and_named(tmp_path: pathlib.Path) -> None:
    """S3. Batch 0 starts a grandchild (its pid recorded) and sleeps; with ``timeout=2.0`` it is killed
    (code ``-9``, ``timed_out`` true) together with the grandchild; batch 1 finishes normally and is not
    marked. Mutations: kill the child only (the grandchild survives); never time out."""
    gate = launcher()
    pidfile = tmp_path / "grand.pid"
    parent = py("import subprocess, sys, time\n"
                "p = subprocess.Popen([sys.executable, '-O', '-c', 'import time; time.sleep(60)'])\n"
                f"open({str(pidfile)!r}, 'w').write(str(p.pid))\ntime.sleep(60)")
    commands = [parent, py("pass")]
    out = tmp_path / "out"
    out.mkdir()
    t0 = time.monotonic()
    results = gate.run_batches(batches=batches_of(gate, [(1, 1.0), (1, 1.0)]), workers=2,
                               command_for=lambda b, i: commands[i], out=out, environ=dict(os.environ), timeout=2.0)
    assert time.monotonic() - t0 < 30
    assert results[0].timed_out and results[0].returncode == -signal.SIGKILL, results[0]
    assert not results[1].timed_out and results[1].returncode == 0, results[1]
    grand = int(pidfile.read_text())
    for _ in range(100):
        try:
            os.kill(grand, 0)
        except ProcessLookupError:
            return
        time.sleep(0.05)
    os.kill(grand, signal.SIGKILL)
    raise RuntimeError(f"the grandchild {grand} outlived its batch's kill")


@pytest.mark.rests_on(MAIN_RUN)
def test_main_batch_timeout_fails_the_run_and_names_the_timeout(tmp_path: pathlib.Path) -> None:
    """S3 through ``main``: ``--batch-timeout 2`` on a test that sleeps exits non-zero, says it timed out,
    and the summary's batch is marked ``timed_out``. Mutation: ignore the option."""
    project = mini_project(tmp_path, {"test_a.py": SLEEPER})
    done, out = run_main(tmp_path, project, "--batch-timeout", "2", env_extra={"GATE_PID_OUT": str(tmp_path / "p.pid")})
    assert done.returncode != 0 and "timed out" in text_of(done), (done.returncode, done.stdout, done.stderr)
    assert summary_of(out)["batches"][0]["timed_out"] is True


@pytest.mark.rests_on(VERDICT_CODES)
def test_the_verdict_fails_on_a_failed_case_whatever_the_exit_codes(tmp_path: pathlib.Path) -> None:
    """S4. Pure: every batch exits 0 and a failed case is named, so the verdict fails and names it. End to
    end: a ``conftest.py`` rewrites pytest's exit status to 0 while the test fails; the summary shows the
    batch code 0 and ``main`` still exits non-zero. Mutation: ignore the cases' outcomes."""
    gate = launcher()
    v = gate.verdict([result(gate, 0, 0)], collected={"a::t"}, reported={"a::t"}, failed_cases=("a::t",))
    assert v.ok is False and v.failed_cases == ("a::t",) and not v.failed, v
    project = mini_project(tmp_path, {
        "conftest.py": "def pytest_sessionfinish(session, exitstatus):\n    session.exitstatus = 0\n",
        "test_f.py": "def test_f():\n    raise AssertionError('wrong')\n"})
    done, out = run_main(tmp_path, project)
    summary = summary_of(out)
    assert summary["batches"][0]["returncode"] == 0, "control: the batch must exit 0"
    assert done.returncode != 0 and summary["verdict"] == "failed", (done.returncode, done.stdout[-400:])


@pytest.mark.rests_on(LIST_ORDER, VERDICT_CODES)
def test_a_batch_whose_command_cannot_start_reports_127_and_the_rest_still_run(tmp_path: pathlib.Path) -> None:
    """S5. A command that does not exist is code 127, ``ran`` false, a failed verdict naming it; the next
    batch runs. Mutation: let the ``OSError`` escape (the launcher dies and orphans the running batches)."""
    gate = launcher()
    commands = [["/nonexistent/binary-zz"], sleeper(0.1)]
    results = run(gate, batches_of(gate, [(1, 0.1)] * 2), 2, tmp_path / "out", lambda b, i: commands[i])
    assert [r.returncode for r in results] == [127, 0] and [r.ran for r in results] == [False, True]
    v = gate.verdict(results, collected=set(), reported=set())
    assert v.ok is False and v.failed == (0,)


def cpuinfo(pairs: Sequence[tuple[int, int]]) -> str:
    return "".join(f"processor\t: {i}\nphysical id\t: {p}\ncore id\t\t: {c}\n\n" for i, (p, c) in enumerate(pairs))


def test_physical_cores_are_counted_from_distinct_physical_and_core_ids() -> None:
    """C1. Four cores with two threads each (eight processors) are 4; two sockets that reuse core ids 0 and
    1 are 4 (counting core ids alone gives 2); text with no ``physical id`` line (an ARM board) is unknown;
    the siblings fallback counts distinct sibling lists (``0,4`` and ``0,4`` are one core). Mutations:
    count processors; count core ids only."""
    gate = launcher()
    assert gate.cores_from_cpuinfo(cpuinfo([(0, c) for c in range(4)] * 2)) == 4
    assert gate.cores_from_cpuinfo(cpuinfo([(0, 0), (0, 1), (1, 0), (1, 1)])) == 4
    assert gate.cores_from_cpuinfo("processor\t: 0\nmodel name\t: ARM\n\nprocessor\t: 1\n") is None
    assert gate.cores_from_siblings(["0,4", "1,5", "2,6", "3,7", "0,4", "1,5"]) == 4
    assert gate.cores_from_siblings([]) is None


def test_workers_auto_is_the_physical_core_count_and_never_more_than_the_available_cpus(
        monkeypatch: pytest.MonkeyPatch) -> None:
    """C1. The system's physical count is clamped to ``process_cpu_count``; unknown falls back to it; a
    smaller physical count wins. Mutation: return the logical count whatever the system says."""
    gate = launcher()
    logical = getattr(os, "process_cpu_count", os.cpu_count)() or 1
    monkeypatch.setattr(gate, "system_physical_cores", lambda: logical + 90)
    assert gate.physical_cores() == logical
    monkeypatch.setattr(gate, "system_physical_cores", lambda: None)
    assert gate.physical_cores() == logical
    monkeypatch.setattr(gate, "system_physical_cores", lambda: 1)
    assert gate.physical_cores() == 1


@pytest.mark.rests_on(MAIN_RUN)
def test_main_workers_auto_uses_the_physical_core_count(tmp_path: pathlib.Path) -> None:
    """S5/C1 through ``main``: ``--workers auto`` records the workers it used, between 1 and the logical
    count. Mutation: a parser that rejects ``auto``."""
    project = mini_project(tmp_path, {"test_s0.py": SHARD_FILE})
    done, out = run_main(tmp_path, project, "--workers", "auto")
    assert done.returncode == 0, (done.stdout, done.stderr)
    assert 1 <= summary_of(out)["workers"] <= (os.cpu_count() or 1)


@pytest.mark.rests_on(MERGE_OK)
def test_merge_names_a_directory_without_a_summary_and_the_digest_is_over_the_set_of_ids(
        tmp_path: pathlib.Path, shard_runs: dict) -> None:
    """V3. A directory that holds no ``summary.json`` is named in the refusal (no traceback); the collection
    digest does not depend on order or repetition of ids. Mutations: read the file unguarded; digest the list."""
    gate = launcher()
    empty = tmp_path / "empty"
    empty.mkdir()
    done, _, text = merge_runs(tmp_path, shard_runs["one"][1], empty)
    assert done.returncode != 0 and "traceback" not in text and str(empty).lower() in text and "summary.json" in text, text[-600:]
    assert gate._digest(["b", "a", "a"]) == gate._digest({"a", "b"}) != gate._digest({"a"})


# --------------------------------------------------------------------------- the interpreter (``--plain``)
FLAGS_PROJECT = """
    import json, os, sys

    with open(os.environ["GATE_FLAGS_OUT"], "a") as handle:
        handle.write(json.dumps({"session": "collect" if "--collect-only" in sys.argv else "run",
                                 "optimize": sys.flags.optimize, "debug": __debug__}) + "\\n")

    def test_x():
        pass
"""


def flag_lines(tmp: pathlib.Path) -> list[dict]:
    return [json.loads(line) for line in (tmp / "flags.jsonl").read_text().splitlines()]


@pytest.mark.parametrize("plain", [False, True])
def test_the_collection_and_the_batches_run_under_one_interpreter_and_the_summary_names_it(
        tmp_path: pathlib.Path, plain: bool) -> None:
    """Without ``--plain`` the collection session and the batch both run under ``-O`` (``__debug__`` False in
    the child), with it neither does (``__debug__`` True in a real child); ``summary.json['interpreter']`` is
    ``optimised`` or ``plain``. Mutations: ``-O`` kept in the collection only, or in the batches only."""
    project = mini_project(tmp_path, {"test_f.py": FLAGS_PROJECT})
    done, out = run_main(tmp_path, project, *(("--plain",) if plain else ()),
                         env_extra={"GATE_FLAGS_OUT": str(tmp_path / "flags.jsonl")})
    if done.returncode != 0:
        raise AssertionError((done.returncode, done.stdout[-600:], done.stderr[-600:]))
    lines = flag_lines(tmp_path)
    want = {"optimize": 0, "debug": True} if plain else {"optimize": 1, "debug": False}
    if {line["session"] for line in lines} != {"collect", "run"}:
        raise AssertionError(lines)
    if any({"optimize": line["optimize"], "debug": line["debug"]} != want for line in lines):
        raise AssertionError((plain, lines))
    if summary_of(out)["interpreter"] != ("plain" if plain else "optimised"):
        raise AssertionError(summary_of(out))


def test_a_summary_without_the_field_is_optimised() -> None:
    """One function reads the field and defaults to ``optimised``; another value is refused by name."""
    gate = launcher()
    if gate.interpreter_of({}) != "optimised" or gate.interpreter_of({"interpreter": "plain"}) != "plain":
        raise AssertionError("the default or the field is not read")
    with pytest.raises(ValueError, match="turbo"):
        gate.interpreter_of({"interpreter": "turbo"})


@pytest.mark.rests_on(MERGE_OK)
def test_merge_refuses_shards_of_two_interpreters_and_names_both(tmp_path: pathlib.Path, shard_runs: dict) -> None:
    """Shard 2's copy records ``plain`` while shard 1 records ``optimised``: refused, both named."""
    one, two = copy_of(shard_runs["one"][1], tmp_path, "one"), copy_of(shard_runs["two"][1], tmp_path, "two")
    s2 = summary_of(two)
    s2["interpreter"] = "plain"
    (two / "summary.json").write_text(json.dumps(s2))
    done, _, text = merge_runs(tmp_path, one, two)
    if done.returncode == 0 or "optimised" not in text or "plain" not in text:
        raise AssertionError((done.returncode, text[-600:]))
