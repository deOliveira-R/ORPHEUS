"""The gate launcher's host block and its two baseline verbs (``tools/jobs/gate.py``, #799).

A run on a rented Linux machine is never all green (about 182 node ids of 22574 are red for platform
reasons), so a run is judged as a DIFFERENCE against a recorded baseline: ``gate baseline RUN... --out
FILE`` records the red set of one complete run, ``gate compare RUN... --baseline FILE`` reads a run
against it. A baseline is valid for the CPU model it was read on (a Colab AMD EPYC and a Compute Engine
Xeon of the same tree differ by 4 new and 5 gone), so ``summary.json`` carries a ``host`` block.

Every gate drives the verbs in process on SYNTHETIC run directories built under ``tmp_path`` by
``make_run`` (a summary and one JUnit file per batch, as ``main`` writes them), so no pytest session runs
except in the one gate that reads the real ``main``. Helpers raise explicitly: the suite runs under
``python -O``, which compiles out a bare ``assert`` outside a collected test.

Ladder: the host block is the foundation (the other gates read ``host`` from a summary), ``baseline``
and ``compare`` rest on the run reader both share, and the tracked baseline file rests on ``baseline``.
"""
from __future__ import annotations

import importlib
import json
import os
import pathlib
import subprocess
import sys
import textwrap
import xml.etree.ElementTree as ET
from collections.abc import Iterable, Sequence
from types import ModuleType

import pytest

pytestmark = pytest.mark.foundation

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
TRACKED_BASELINE = REPO_ROOT / "tools" / "jobs" / "baselines" / "c3_not_slow.json"
BOUND = 120.0
CPU_A = "Test CPU A"
CPU_B = "Test CPU B"
A = "tests/f_a.py::test_one[1-2]"
B = "tests/f_a.py::test_two"
C = "tests/f_b.py::test_three"
D = "tests/f_c.py::test_four"
U = "tests/f_b.py::test_flips"
EVERYTHING = frozenset({A, B, C, D, U})


def gate_module() -> ModuleType:
    return importlib.import_module("tools.jobs.gate")


def host_of(cpu: str) -> dict[str, str]:
    return {"cpu_model": cpu, "machine": "x86_64", "system": "Linux"}


def file_of(node: str) -> str:
    return node.split("::", 1)[0]


def make_run(tmp: pathlib.Path, name: str, *, collected: Iterable[str] = EVERYTHING, red: Iterable[str] = (),
             missing: Iterable[str] = (), unexpected: Iterable[str] = (), codes: dict[str, int] | None = None,
             timed_out: Iterable[str] = (), unstarted: Iterable[str] = (), host: dict[str, str] | None = host_of(CPU_A),
             marker: str = "not slow", targets: Sequence[str] = ("tests/gates",), shard: int = 1, shards: int = 1,
             whole: Iterable[str] | None = None, commit: str = "a" * 40,
             interpreter: str | None = None) -> pathlib.Path:
    """A run directory as ``main`` writes it: one batch per test file, its JUnit file, ``summary.json``.

    ``red`` are the failing cases; ``missing`` are collected ids left out of the JUnit file; ``unexpected``
    are reported ids that were never collected; ``codes`` maps a file to its batch's exit code (default 1
    where a case failed, else 0); the batch of a ``timed_out`` or ``unstarted`` file writes no JUnit file.
    """
    gate = gate_module()
    out = tmp / name
    root = tmp / (name + "-root")
    out.mkdir()
    collected_set, red_set = set(collected), set(red)
    reported_extra, hidden = set(unexpected), set(missing)
    files = sorted({file_of(n) for n in collected_set | reported_extra})
    for file in files:
        (root / file).parent.mkdir(parents=True, exist_ok=True)
        (root / file).write_text("")
    no_xml = set(timed_out) | set(unstarted)
    reported: set[str] = set()
    batches: list[dict] = []
    for index, file in enumerate(files):
        if file in unstarted:
            code, ran = -15, False
        elif file in timed_out:
            code, ran = -9, True
        else:
            code, ran = (codes or {}).get(file, 1 if any(file_of(n) == file for n in red_set) else 0), True
        if file not in no_xml:
            suite = ET.Element("testsuite")
            for node in sorted(n for n in (collected_set | reported_extra) - hidden if file_of(n) == file):
                _, _, test = node.partition("::")
                case = ET.SubElement(suite, "testcase", classname=file[:-3].replace("/", "."), name=test, time="0.1")
                if node in red_set:
                    ET.SubElement(case, "failure", message="boom")
                reported.add(node)
            ET.ElementTree(suite).write(out / f"batch-{index}.xml")
        batches.append({"index": index, "files": [file], "weight": 1, "estimate": None, "returncode": code, "ran": ran,
                        "timed_out": file in timed_out, "wall_seconds": 1.0, "cpu_seconds": 1.0, "peak_rss_bytes": 1})
    failed_batches = [b["index"] for b in batches if b["returncode"] not in gate.OK_CODES]
    never = sorted(collected_set - reported)
    extra = sorted(reported - collected_set)
    failing = sorted(red_set & reported)
    summary = {"verdict": "ok" if not (failed_batches or never or extra or failing) else "failed", "empty_selection": False,
               "shard": shard, "shards": shards, "root": str(root), "files": files, "collected": sorted(collected_set),
               "collection_digest": gate._digest(collected_set if whole is None else whole), "marker": marker,
               "targets": list(targets), "durations_digest": "none", "failed_batches": failed_batches,
               "unstarted_batches": [b["index"] for b in batches if not b["ran"]], "failed_cases": failing,
               "missing": never, "unexpected": extra, "runner": {"commit": commit, "tree": "t" * 16, "machine": "x86_64",
                                                                 "runner_os": "Linux"},
               "workers": 1, "wall_seconds": 1.0, "cpu_seconds": 1.0, "batches": batches}
    if host is not None:
        summary["host"] = host
    if interpreter is not None:  # a summary made before the field existed has none, and is "optimised"
        summary["interpreter"] = interpreter
    (out / "summary.json").write_text(json.dumps(summary))
    return out


def baseline_file(path: pathlib.Path, *, red: Iterable[str], unstable: Iterable[str] = (), cpu: str = CPU_A,
                  marker: str = "not slow", targets: Sequence[str] = ("tests/gates",),
                  interpreter: str | None = None) -> pathlib.Path:
    body = {"about": "synthetic", "host": host_of(cpu), "commit": "b" * 40, "marker": marker,
            "targets": list(targets), "collected_count": len(EVERYTHING), "red": sorted(red),
            "unstable": sorted(unstable)}
    if interpreter is not None:
        body["interpreter"] = interpreter
    path.write_text(json.dumps(body))
    return path


def drive(capsys: pytest.CaptureFixture[str], *argv: object) -> tuple[int, str]:
    """``gate.main`` in process: its exit code (a ``SystemExit`` included) and everything it printed."""
    gate = gate_module()
    capsys.readouterr()
    try:
        code = gate.main([str(a) for a in argv])
    except SystemExit as stop:
        code = stop.code if isinstance(stop.code, int) else 1
    seen = capsys.readouterr()
    return code, seen.out + seen.err


def compare(capsys: pytest.CaptureFixture[str], tmp: pathlib.Path, runs: Sequence[pathlib.Path], base: pathlib.Path,
            *extra: str) -> tuple[int, str, dict]:
    report = tmp / f"verdict-{len(list(tmp.glob('verdict-*.json')))}.json"
    code, text = drive(capsys, "compare", *runs, "--baseline", base, "--out", report, *extra)
    return code, text, json.loads(report.read_text()) if report.is_file() else {}


def ids_of(report: dict, name: str) -> list[str]:
    return report[name]["ids"]


# --------------------------------------------------------------------------- 1: the host block


def test_cpu_model_is_the_first_model_name_of_a_cpuinfo_and_none_when_it_names_none() -> None:
    """Pure reading of ``/proc/cpuinfo``. Mutation: read the ``vendor_id`` or the last line, or return ``""`` where
    an arm64 cpuinfo (no ``model name``) names none (the caller then writes the literal ``unknown``)."""
    gate = gate_module()
    text = "processor\t: 0\nvendor_id\t: GenuineIntel\nmodel name\t: Intel(R) Xeon(R) Platinum 8481C CPU @ 2.70GHz\n\n" \
           "processor\t: 1\nmodel name\t: Second\n"
    assert gate.cpu_model_from_cpuinfo(text) == "Intel(R) Xeon(R) Platinum 8481C CPU @ 2.70GHz"
    assert gate.cpu_model_from_cpuinfo("processor\t: 0\nCPU part\t: 0xd0c\n") is None


def test_main_writes_the_host_block_beside_and_not_inside_the_runner_stamp(tmp_path: pathlib.Path) -> None:
    """A real ``main`` run over one passing test: ``summary.json['host']`` has ``cpu_model`` (a non-empty string),
    ``machine`` and ``system`` equal to ``platform``'s, and ``runner`` has none of those three keys (the
    stamp is compared elsewhere). Mutations: write the block inside ``runner``; omit ``system``; write ``None``
    for an unreadable model instead of the literal ``unknown``."""
    import platform
    project = tmp_path / "mini"
    project.mkdir()
    (project / "test_x.py").write_text(textwrap.dedent("def test_x():\n    pass\n"))
    drop = ("ORPHEUS_JOB_SLOT", "ORPHEUS_JOB_WAIT", "ORPHEUS_JOB_PRIORITY", "ORPHEUS_JOB_WIDTH", "ORPHEUS_JOB_LIMIT",
            "PYTEST_XDIST_WORKER", "GITHUB_SHA")
    env = {k: v for k, v in os.environ.items() if k not in drop}
    env["ORPHEUS_JOB_DIR"] = str(tmp_path / "jobs")
    done = subprocess.run([sys.executable, "-O", "-m", "tools.jobs", "gate", "--workers", "1", "--out",
                           str(tmp_path / "out"), str(project)], cwd=REPO_ROOT, env=env, capture_output=True, text=True,
                          timeout=BOUND, check=False)
    if done.returncode != 0:
        raise AssertionError((done.returncode, done.stdout[-600:], done.stderr[-600:]))
    summary = json.loads((tmp_path / "out" / "summary.json").read_text())
    host = summary["host"]
    if set(host) != {"cpu_model", "machine", "system"} or not isinstance(host["cpu_model"], str) or not host["cpu_model"]:
        raise AssertionError(host)
    if (host["machine"], host["system"]) != (platform.machine(), platform.system()):
        raise AssertionError(host)
    if {"cpu_model", "system", "host"} & set(summary["runner"]):
        raise AssertionError(summary["runner"])


def two_shards(tmp: pathlib.Path, hosts: tuple[dict | None, dict | None]) -> list[pathlib.Path]:
    first, second = [A, B], [C, D, U]
    return [make_run(tmp, "s1", collected=first, whole=EVERYTHING, shard=1, shards=2, host=hosts[0]),
            make_run(tmp, "s2", collected=second, whole=EVERYTHING, shard=2, shards=2, host=hosts[1])]


def test_merge_carries_the_host_and_refuses_shards_of_different_hosts(tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str]) -> None:
    """Control: two shards of one host merge ok and the merged ``summary.json`` carries that ``host``. Then a shard
    on another CPU model: exit 1 and the problem names the host. Mutations: drop ``host`` from the merged
    summary; leave ``host`` out of the fields the shards must agree on."""
    same = two_shards(tmp_path / "same", (host_of(CPU_A), host_of(CPU_A))) if (tmp_path / "same").mkdir() is None else []
    code, text = drive(capsys, "merge", *same, "--out", tmp_path / "merged")
    if code != 0:
        raise AssertionError(text)
    if json.loads((tmp_path / "merged" / "summary.json").read_text())["host"] != host_of(CPU_A):
        raise AssertionError("the merged summary does not carry the host")
    (tmp_path / "mixed").mkdir()
    mixed = two_shards(tmp_path / "mixed", (host_of(CPU_A), host_of(CPU_B)))
    code, text = drive(capsys, "merge", *mixed, "--out", tmp_path / "merged2")
    if code != 1 or "host" not in text.lower():
        raise AssertionError((code, text))


# --------------------------------------------------------------------------- 2: gate compare


def test_a_new_red_fails_with_exit_1_and_is_named_and_a_baselined_red_does_not(tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str]) -> None:
    """Baseline red {A}. The run reds {A, C}: C is new, so exit 1, the first line is the sentence
    ``gate compare: 1 new red, 0 gone, 0 absent against baseline <file> (1 red, host Test CPU A)`` and the verdict
    file lists exactly ``[C]``. Control: the same run against a baseline that holds {A, C} exits 0 with no new.
    Parametrised ids are kept verbatim (A carries ``[1-2]``). Mutations: skip the subtraction of the
    baseline's red (A is new too); exit 0 on a new red; normalise the parametrisation."""
    base = baseline_file(tmp_path / "base.json", red=[A])
    run = make_run(tmp_path, "run", red=[A, C])
    code, text, report = compare(capsys, tmp_path, [run], base)
    first = text.splitlines()[0]
    if code != 1 or not first.startswith("gate compare: 1 new red, 0 gone, 0 absent against baseline ") \
            or not first.endswith("(1 red, host Test CPU A)"):
        raise AssertionError((code, text))
    if ids_of(report, "new") != [C] or report["new"]["count"] != 1 or C not in text:
        raise AssertionError(report)
    both = baseline_file(tmp_path / "both.json", red=[A, C])
    code, text, report = compare(capsys, tmp_path, [run], both)
    if code != 0 or ids_of(report, "new") != [] or report["gone"]["count"] != 0:
        raise AssertionError((code, text, report))
    verbatim = make_run(tmp_path, "verbatim", red=[A])
    if ids_of(compare(capsys, tmp_path, [verbatim], baseline_file(tmp_path / "none.json", red=[]))[2], "new") != [A]:
        raise AssertionError("a parametrised node id was not kept verbatim")


def test_an_unstable_id_changes_nothing_red_or_green(tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str]) -> None:
    """Baseline red {A, U} with U unstable. Run 1 reds U and A: exit 0, ``unstable_red`` is [U], no new. Run 2
    has U green and A green: exit 0, ``unstable_green`` is [U], ``gone`` is [A] only (U is not gone). Run 3
    reds an unstable U that is NOT in the baseline's red: still no new. Mutations: count an unstable red as
    new; count an unstable id leaving the red set as gone; leave the unstable ids out of both reports."""
    base = baseline_file(tmp_path / "base.json", red=[A, U], unstable=[U])
    code, text, report = compare(capsys, tmp_path, [make_run(tmp_path, "r1", red=[A, U])], base)
    if code != 0 or ids_of(report, "unstable_red") != [U] or ids_of(report, "new") or ids_of(report, "unstable_green"):
        raise AssertionError((code, text, report))
    code, text, report = compare(capsys, tmp_path, [make_run(tmp_path, "r2")], base)
    if code != 0 or ids_of(report, "unstable_green") != [U] or ids_of(report, "gone") != [A] or ids_of(report, "unstable_red"):
        raise AssertionError((code, text, report))
    only = baseline_file(tmp_path / "only.json", red=[A], unstable=[U])
    code, text, report = compare(capsys, tmp_path, [make_run(tmp_path, "r3", red=[A, U])], only)
    if code != 0 or ids_of(report, "new") or ids_of(report, "unstable_red") != [U]:
        raise AssertionError((code, text, report))


def test_a_baseline_red_that_turns_green_is_gone_and_does_not_fail_and_one_not_collected_is_absent(
        tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str]) -> None:
    """Baseline red {A, B, D}. The run reds B, turns A green, and does not collect D (a removed or renamed
    test): ``gone`` is [A], ``absent`` is [D], ``new`` is empty, exit 0, and the first line says
    ``0 new red, 1 gone, 1 absent``. Mutations: report an uncollected red as gone; fail the verdict on gone
    or on absent; drop the collected-by-the-run condition from ``gone``."""
    base = baseline_file(tmp_path / "base.json", red=[A, B, D])
    run = make_run(tmp_path, "run", collected=EVERYTHING - {D}, red=[B])
    code, text, report = compare(capsys, tmp_path, [run], base)
    if code != 0 or ids_of(report, "gone") != [A] or ids_of(report, "absent") != [D] or ids_of(report, "new"):
        raise AssertionError((code, text, report))
    if not text.splitlines()[0].startswith("gate compare: 0 new red, 1 gone, 1 absent against baseline "):
        raise AssertionError(text)


@pytest.mark.parametrize("case", ["missing", "unexpected", "timed_out", "failed_without_case", "unstarted"])
def test_an_incomplete_run_fails_with_exit_1_even_when_no_red_is_new(tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str],
                                                                    case: str) -> None:
    """The run reds only {A}, which the baseline has, so ``new`` is empty; each case makes the run itself
    incomplete: a collected id never reported, an id reported that was never collected, a batch killed at
    its timeout, a batch that exited 2 with every case passing, a batch that never started. Each is exit 1
    with ``new`` empty and ``incomplete`` non-empty. Control: the same run without the defect is exit 0.
    Mutations: build ``incomplete`` from the failed cases only; leave a defect kind out of it; exit 0 when
    ``new`` is empty."""
    base = baseline_file(tmp_path / "base.json", red=[A])
    clean = make_run(tmp_path, "clean", red=[A])
    if compare(capsys, tmp_path, [clean], base)[0] != 0:
        raise AssertionError("the control run is not clean")
    defects = {"missing": {"missing": [D]}, "unexpected": {"unexpected": ["tests/f_c.py::test_extra"]},
               "timed_out": {"timed_out": [file_of(D)]}, "failed_without_case": {"codes": {file_of(D): 2}},
               "unstarted": {"unstarted": [file_of(D)]}}[case]
    code, text, report = compare(capsys, tmp_path, [make_run(tmp_path, "run", red=[A], **defects)], base)
    if code != 1 or ids_of(report, "new") or not ids_of(report, "incomplete") or report["incomplete"]["count"] < 1:
        raise AssertionError((code, text, report))


def test_a_different_cpu_model_is_refused_with_exit_2_unless_any_host_and_a_run_without_a_host_is_refused(
        tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str]) -> None:
    """A baseline read on CPU A and a run on CPU B: exit 2 naming both models, no verdict file. ``--any-host``
    admits it (exit 0 here). A run recorded before the host block existed has no model: exit 2 as well.
    Mutations: compare ``machine`` instead of ``cpu_model``; let ``--any-host`` skip the marker check; treat a
    missing host as equal."""
    base = baseline_file(tmp_path / "base.json", red=[A])
    other = make_run(tmp_path, "other", red=[A], host=host_of(CPU_B))
    code, text, report = compare(capsys, tmp_path, [other], base)
    if code != 2 or CPU_A not in text or CPU_B not in text or report:
        raise AssertionError((code, text, report))
    code, text, report = compare(capsys, tmp_path, [other], base, "--any-host")
    if code != 0 or ids_of(report, "new"):
        raise AssertionError((code, text))
    old = make_run(tmp_path, "old", red=[A], host=None)
    if compare(capsys, tmp_path, [old], base)[0] != 2:
        raise AssertionError("a run with no host block was compared")


@pytest.mark.parametrize("field", ["marker", "targets"])
def test_a_different_marker_or_targets_is_refused_with_exit_2_whatever_the_host_flag(
        tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str], field: str) -> None:
    """Two runs of different questions have no difference. The run's ``marker`` (or ``targets``) differs
    from the baseline's: exit 2, with or without ``--any-host``. Mutation: omit the check of that field."""
    base = baseline_file(tmp_path / "base.json", red=[A])
    changed = {"marker": {"marker": ""}, "targets": {"targets": ("tests/gates/sn",)}}[field]
    if compare(capsys, tmp_path, [make_run(tmp_path, "control", red=[A])], base)[0] != 0:
        raise AssertionError("the control run was refused")
    run = make_run(tmp_path, "run", red=[A], **changed)
    for flags in ((), ("--any-host",)):
        code, text, _ = compare(capsys, tmp_path, [run], base, *flags)
        if code != 2 or field not in text:
            raise AssertionError((flags, code, text))


def test_an_unreadable_input_is_refused_with_exit_2(tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str]) -> None:
    """A run directory with no ``summary.json``, a baseline that is not JSON, and a baseline missing a key are each
    exit 2. Mutation: let the exception escape (a traceback and exit 1, indistinguishable from a red verdict)."""
    base = baseline_file(tmp_path / "base.json", red=[A])
    run = make_run(tmp_path, "run", red=[A])
    if compare(capsys, tmp_path, [run], base)[0] != 0:
        raise AssertionError("the control run was refused")
    (tmp_path / "empty").mkdir()
    if compare(capsys, tmp_path, [tmp_path / "empty"], base)[0] != 2:
        raise AssertionError("an empty run directory was read")
    (tmp_path / "junk.json").write_text("{not json")
    (tmp_path / "short.json").write_text(json.dumps({"red": []}))
    for bad in ("junk.json", "short.json", "absent.json"):
        if compare(capsys, tmp_path, [run], tmp_path / bad)[0] != 2:
            raise AssertionError(bad)


# --------------------------------------------------------------------------- 3: gate baseline


def test_baseline_records_the_red_set_of_one_complete_run(tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str]) -> None:
    """From a run that reds {C, A} and a ``--unstable U --unstable B``: the file holds ``about``, ``host``, ``commit``,
    ``marker``, ``targets``, ``collected_count`` (5) and ``red`` and ``unstable`` both SORTED. And the run read
    against its own baseline has no new, no gone, no absent, exit 0. Mutations: write the red set in
    collection order; take ``collected_count`` from the red set; omit ``unstable``; record the wrong commit."""
    run = make_run(tmp_path, "run", red=[C, A])
    out = tmp_path / "base.json"
    code, text = drive(capsys, "baseline", run, "--out", out, "--unstable", U, "--unstable", B, "--about", "a synthetic run")
    if code != 0:
        raise AssertionError(text)
    got = json.loads(out.read_text())
    want = {"about": "a synthetic run", "host": host_of(CPU_A), "commit": "a" * 40, "marker": "not slow",
            "targets": ["tests/gates"], "collected_count": 5, "red": sorted([A, C]), "unstable": sorted([B, U]),
            "interpreter": "optimised"}
    if got != want:
        raise AssertionError((got, want))
    code, text, report = compare(capsys, tmp_path, [run], out)
    if code != 0 or any(report[k]["count"] for k in ("new", "gone", "absent", "incomplete")):
        raise AssertionError((code, text, report))


@pytest.mark.parametrize("case", ["missing", "unexpected", "timed_out", "failed_without_case", "unstarted"])
def test_baseline_refuses_a_run_with_no_trustworthy_red_set(tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str], case: str) -> None:
    """Control: the run without the defect is recorded (exit 0). The five defects of the compare gate each give exit 2 and write no file. Mutation: write the baseline
    of a run whose red set is partial (it would later report the unreached tests as gone)."""
    defects = {"missing": {"missing": [D]}, "unexpected": {"unexpected": ["tests/f_c.py::test_extra"]},
               "timed_out": {"timed_out": [file_of(D)]}, "failed_without_case": {"codes": {file_of(D): 2}},
               "unstarted": {"unstarted": [file_of(D)]}}[case]
    control = make_run(tmp_path, "control", red=[A])
    if drive(capsys, "baseline", control, "--out", tmp_path / "control.json")[0] != 0:
        raise AssertionError("the control run was refused")
    run = make_run(tmp_path, "run", red=[A], **defects)
    code, text = drive(capsys, "baseline", run, "--out", tmp_path / "base.json")
    if code != 2 or (tmp_path / "base.json").exists():
        raise AssertionError((code, text))


def test_baseline_cpu_model_supplies_a_missing_host_and_is_refused_when_it_contradicts_one(
        tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str]) -> None:
    """A run with no host block and no ``--cpu-model``: exit 2. With ``--cpu-model``: the host is written with that
    model. A run WITH a host and a differing ``--cpu-model``: exit 2; the same model: exit 0. Mutations: let the
    flag override a recorded host; require the flag even where the host is recorded."""
    old = make_run(tmp_path, "old", red=[A], host=None)
    if drive(capsys, "baseline", old, "--out", tmp_path / "x.json")[0] != 2:
        raise AssertionError("a run with no host was recorded")
    code, text = drive(capsys, "baseline", old, "--out", tmp_path / "ok.json", "--cpu-model", CPU_B)
    if code != 0 or json.loads((tmp_path / "ok.json").read_text())["host"]["cpu_model"] != CPU_B:
        raise AssertionError((code, text))
    new = make_run(tmp_path, "new", red=[A])
    code, text = drive(capsys, "baseline", new, "--out", tmp_path / "bad.json", "--cpu-model", CPU_B)
    if code != 2 or (tmp_path / "bad.json").exists():
        raise AssertionError((code, text))
    if drive(capsys, "baseline", new, "--out", tmp_path / "same.json", "--cpu-model", CPU_A)[0] != 0:
        raise AssertionError("the model the host already records was refused")


def test_baseline_and_compare_take_shard_directories_under_the_checks_merge_makes(
        tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str]) -> None:
    """Two shards of one run (A red in shard 1) give the same baseline as the whole run, and compare reads them
    together. Shards that ran different commits are refused by both verbs (exit 2): the checks are merge's.
    Mutations: read only the first directory; skip the join checks for ``baseline``."""
    (tmp_path / "ok").mkdir()
    shards = [make_run(tmp_path / "ok", "s1", collected=[A, B], whole=EVERYTHING, shard=1, shards=2, red=[A]),
              make_run(tmp_path / "ok", "s2", collected=[C, D, U], whole=EVERYTHING, shard=2, shards=2)]
    code, text = drive(capsys, "baseline", *shards, "--out", tmp_path / "base.json")
    got = json.loads((tmp_path / "base.json").read_text()) if code == 0 else {}
    if code != 0 or got["red"] != [A] or got["collected_count"] == 0 or got["collected_count"] != 5:
        raise AssertionError((code, text, got))
    code, text, report = compare(capsys, tmp_path, shards, tmp_path / "base.json")
    if code != 0 or report["new"]["count"]:
        raise AssertionError((code, text))
    (tmp_path / "bad").mkdir()
    split = [make_run(tmp_path / "bad", "s1", collected=[A, B], whole=EVERYTHING, shard=1, shards=2, red=[A]),
             make_run(tmp_path / "bad", "s2", collected=[C, D, U], whole=EVERYTHING, shard=2, shards=2, commit="c" * 40)]
    if drive(capsys, "baseline", *split, "--out", tmp_path / "base2.json")[0] != 2 or (tmp_path / "base2.json").exists():
        raise AssertionError("shards of different commits were recorded")
    if compare(capsys, tmp_path, split, tmp_path / "base.json")[0] != 2:
        raise AssertionError("shards of different commits were compared")


# --------------------------------------------------------------------------- 4: the tracked baseline


def test_the_tracked_baseline_parses_and_its_red_ids_are_unique_and_sorted() -> None:
    """``tools/jobs/baselines/c3_not_slow.json`` is the file a compare reads: it parses, has the recorded keys, a
    host that names a CPU model, ``red`` and ``unstable`` sorted without repetition, and a count of
    collected tests above the red count. Mutation: hand-edit an id twice or out of order (a recorded set is
    written by ``gate baseline``, never by hand)."""
    got = json.loads(TRACKED_BASELINE.read_text())
    keys = {"about", "host", "commit", "marker", "targets", "collected_count", "red", "unstable"}
    if set(got) != keys:
        raise AssertionError(sorted(set(got) ^ keys))
    if not got["host"]["cpu_model"] or got["host"]["cpu_model"] == "unknown":
        raise AssertionError(got["host"])
    for name in ("red", "unstable"):
        if got[name] != sorted(set(got[name])):
            raise AssertionError(f"{name} is not unique and sorted")
    if not got["red"] or got["collected_count"] <= len(got["red"]) or not set(got["unstable"]) <= set(got["red"]) | set(got["unstable"]):
        raise AssertionError((len(got["red"]), got["collected_count"]))


# --------------------------------------------------------------------------- 4: the interpreter


def test_merge_refuses_shards_of_two_interpreters_and_names_both(tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str]) -> None:
    """A shard run under ``-O`` and a shard run plain are not one run: exit 1, both interpreters named. A shard with
    no field is ``optimised``, so it merges with one that says so. Mutation: leave the field out of the join."""
    for name in ("same", "mixed"):
        (tmp_path / name).mkdir()
    first, second = two_shards(tmp_path / "same", (host_of(CPU_A), host_of(CPU_A)))
    s2 = json.loads((second / "summary.json").read_text())
    s2["interpreter"] = "optimised"
    (second / "summary.json").write_text(json.dumps(s2))
    code, text = drive(capsys, "merge", first, second, "--out", tmp_path / "merged")
    if code != 0:
        raise AssertionError(text)
    mixed = two_shards(tmp_path / "mixed", (host_of(CPU_A), host_of(CPU_A)))
    s2 = json.loads((mixed[1] / "summary.json").read_text())
    s2["interpreter"] = "plain"
    (mixed[1] / "summary.json").write_text(json.dumps(s2))
    code, text = drive(capsys, "merge", *mixed, "--out", tmp_path / "merged2")
    if code != 1 or "optimised" not in text or "plain" not in text:
        raise AssertionError((code, text))


def test_compare_refuses_another_interpreter_than_the_baselines_with_exit_2_and_names_both(
        tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str]) -> None:
    """A baseline without the field is ``optimised``: a run without it compares (control), a ``plain`` run is refused
    with exit 2 naming both, with or without ``--any-host``; a ``plain`` baseline refuses an ``optimised`` run.
    Mutation: omit the check, or default the missing field to ``plain``."""
    legacy = baseline_file(tmp_path / "legacy.json", red=[A])
    if compare(capsys, tmp_path, [make_run(tmp_path, "control", red=[A])], legacy)[0] != 0:
        raise AssertionError("the control run was refused")
    plain_run = make_run(tmp_path, "plain", red=[A], interpreter="plain")
    for flags in ((), ("--any-host",)):
        code, text, report = compare(capsys, tmp_path, [plain_run], legacy, *flags)
        if code != 2 or "optimised" not in text or "plain" not in text or report:
            raise AssertionError((flags, code, text))
    plain_base = baseline_file(tmp_path / "plain.json", red=[A], interpreter="plain")
    if compare(capsys, tmp_path, [plain_run], plain_base)[0] != 0:
        raise AssertionError("a plain run against a plain baseline was refused")
    code, text, _ = compare(capsys, tmp_path, [make_run(tmp_path, "opt", red=[A], interpreter="optimised")], plain_base)
    if code != 2 or "optimised" not in text or "plain" not in text:
        raise AssertionError((code, text))


def test_baseline_copies_the_interpreter_of_the_run(tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str]) -> None:
    """A ``plain`` run makes a ``plain`` baseline, a run without the field an ``optimised`` one."""
    for name, field, want in (("a", "plain", "plain"), ("b", None, "optimised")):
        out = tmp_path / f"{name}.json"
        code, text = drive(capsys, "baseline", make_run(tmp_path, name, red=[A], interpreter=field), "--out", out)
        if code != 0 or json.loads(out.read_text())["interpreter"] != want:
            raise AssertionError((name, code, text))
