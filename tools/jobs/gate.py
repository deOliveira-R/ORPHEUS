"""``python -m tools.jobs gate``: the gate tree as concurrent serial pytest sessions (#799).

A rented runtime is billed by the hour whether its cores work or not, and the suite is serial, so one
launcher fills the machine: one ``--collect-only`` session names the test files and the node ids the run
must account for, the files are planned into batches (longest first, light files grouped until a batch's
estimated time reaches a threshold), and ``--workers`` units of weight run at once, each batch one
serial ``pytest`` session in its own process group. The launcher holds the ``tests`` slots for the whole
run (every slot by default, ``--slots N`` fewer), so its children inherit the token and take none
(``slot.py`` is unchanged). ``--shard K/N`` runs one balanced shard of the files, so several machines
split the tree; ``gate merge`` joins their output directories into one verdict.

The verdict is complete or failed. It is ok only when every batch ended with pytest's code 0 or 5
(nothing selected), no JUnit case failed, the node ids in the JUnit files equal the collected set, and
the selection was not empty (unless ``--allow-empty``). A killed child, a session that exited 0 without
reporting its tests, a timed-out batch (``--batch-timeout``) or an unexpected id is a failure named in
``summary.json``. ``--out`` must be absent or empty, so no earlier run's file is ever read as this one's.

Measured on a rented runtime (4 physical cores, 2 threads each; issue #799, comment of 2026-12-14):
- past the physical core count every process slows (the same file took 230 s at 4 workers and 340 s at
  8), so ``--workers auto`` is the physical core count (:func:`physical_cores`);
- one pytest session costs about 1 s to start, so a 30 s grouping threshold keeps start-up near 3 %.

Assumptions and the regime where each fails:
- A batch is as fast as the sum of its files' recorded seconds. A file with no record is treated as the
  longest, so it starts first; with no ``--durations`` every file is alone, one session per file.
- Two sessions may share state a test writes (a disk memo, a temporary directory). Measured: three
  shards of the whole not-slow tree, 22570 node ids, 4 sessions per machine, 0 missing, and no red traced
  to state shared between sessions (issue #799, comment of 2026-12-14).
- ``peak_rss_bytes`` of a batch is ``ru_maxrss`` of its session. On Linux ``exec`` does not reset it, so
  the launcher's own resident size at the fork is a floor under every batch's value (recorded as
  ``peak_rss_floor_bytes``); the launcher is kept lean (numpy and scipy are imported only after the
  children are done), and only differences between batches are meaningful there. macOS reports bytes,
  Linux kilobytes; both are normalised to bytes.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import pathlib
import resource
import signal
import statistics
import subprocess
import sys
import threading
import time
import xml.etree.ElementTree as ET
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass
from types import FrameType
from typing import Any

from orpheus.values.digest import digest, hexdigest
from tools import test_durations
from tools.jobs import slot

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
DEFAULT_TARGET = REPO_ROOT / test_durations.GATES
DEFAULT_THRESHOLD = 30.0  # seconds; [M] about 1 s of start-up per session (issue #799, 2026-12-14)
POLL = 0.02  # seconds between looks at the running children
OK_CODES = (0, 5)  # pytest: all passed, nothing selected
THREAD_VARIABLES = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")

STAMPED_TREES = ("orpheus", "tests", "tools")  # the untracked files a tree stamp reads; the rest (scratch/) is not

# A file that itself starts child pytest sessions or worker processes counts for more than one worker.
# An entry is added only with the measurement that justifies it (its peak simultaneous processes).
WEIGHTS: dict[str, int] = {}


@dataclass(frozen=True)
class Batch:
    """Test files run in one serial session: their estimated seconds (inf when any is unrecorded) and weight."""

    files: tuple[str, ...]
    estimate: float
    weight: int


@dataclass(frozen=True)
class BatchResult:
    """One batch's outcome: exit code (negative for a signal), wall and CPU seconds, peak resident bytes, times.

    ``ran`` is false for a batch whose session never started (a signal stopped the queue, or the command
    could not be executed); ``timed_out`` is true for a batch killed at ``--batch-timeout``.
    """

    batch: Batch
    index: int
    returncode: int
    wall: float
    cpu_seconds: float
    peak_rss: int
    started: float
    ended: float
    ran: bool = True
    timed_out: bool = False


@dataclass(frozen=True)
class Verdict:
    """``ok`` only if no batch failed, no case failed, and ``missing`` and ``unexpected`` node ids are empty."""

    ok: bool
    failed: tuple[int, ...]
    missing: tuple[str, ...]
    unexpected: tuple[str, ...]
    failed_cases: tuple[str, ...] = ()


def plan_batches(*, files: Sequence[str], seconds: Mapping[str, float], weights: Mapping[str, int],
                 threshold: float) -> list[Batch]:
    """Batches ordered by estimate, longest (and unrecorded) first.

    A file is alone when it has no recorded seconds, takes at least ``threshold`` seconds, or weighs
    more than 1. The other files are dealt longest first into a group that closes when its estimate
    reaches ``threshold``; the leftover group closes the list of light files.
    """
    solo: list[Batch] = []
    light: list[tuple[str, float]] = []
    for name in files:
        weight = weights.get(name, 1)
        known = seconds.get(name, math.inf)
        if known >= threshold or weight > 1:
            solo.append(Batch((name,), known, weight))
        else:
            light.append((name, known))
    light.sort(key=lambda entry: -entry[1])
    groups: list[Batch] = []
    members: list[str] = []
    total = 0.0
    for name, known in light:
        members.append(name)
        total += known
        if total >= threshold:
            groups.append(Batch(tuple(members), total, 1))
            members, total = [], 0.0
    if members:
        groups.append(Batch(tuple(members), total, 1))
    return sorted(solo + groups, key=lambda batch: -batch.estimate)


def child_environment(environ: Mapping[str, str]) -> dict[str, str]:
    """A copy of ``environ`` with one thread per process and a headless plotting backend, where unset."""
    child = dict(environ)
    for name in THREAD_VARIABLES:
        child.setdefault(name, "1")
    child.setdefault("MPLBACKEND", "Agg")
    return child


def _peak_rss_bytes(usage: resource.struct_rusage) -> int:
    """``ru_maxrss`` in bytes: the unit is kilobytes on Linux and bytes on macOS."""
    return int(usage.ru_maxrss) * (1 if sys.platform == "darwin" else 1024)


def _signal_group(process: subprocess.Popen[bytes], signum: int) -> None:
    """Send ``signum`` to the child's process group (the child leads its own session).

    ``os.killpg`` and never ``Popen.send_signal``: the latter polls and so reaps an exited child, and the
    loop's own ``wait4`` on it then fails.
    """
    try:
        os.killpg(process.pid, signum)
    except (ProcessLookupError, PermissionError):  # a group of one exited, unreaped child: no process left to signal (macOS says EPERM)
        pass


def run_batches(*, batches: Sequence[Batch], workers: int, command_for: Callable[[Batch, int], list[str]],
                out: pathlib.Path, environ: Mapping[str, str], timeout: float | None = None) -> list[BatchResult]:
    """Run the batches, at most ``workers`` units of weight at once, starting them strictly in list order.

    A batch heavier than ``workers`` runs alone. Each child leads its own process group; its output goes
    to ``out/batch-<index>.log``; its exit code, CPU seconds and peak memory come from ``os.wait4``. A
    batch still running ``timeout`` seconds after it started is killed with its group and reported
    ``timed_out``. A ``SIGTERM``, ``SIGINT`` or ``SIGHUP`` to this process is forwarded to every running group and
    starts no further batch; the batches never started report the negated signal number and ``ran``
    false. The results are in the batch list's order.
    """
    results: dict[int, BatchResult] = {}
    running: dict[int, tuple[int, subprocess.Popen[bytes], float]] = {}
    timed_out: set[int] = set()
    received: list[int] = []

    def forward(signum: int, _frame: FrameType | None) -> None:
        received.append(signum)
        for _, process, _ in running.values():
            _signal_group(process, signum)

    previous: dict[int, Any] = {}
    if threading.current_thread() is threading.main_thread():
        for signum in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP):
            previous[signum] = signal.signal(signum, forward)
    try:
        following = 0
        while following < len(batches) or running:
            while following < len(batches) and not received:
                batch = batches[following]
                if running and sum(batches[i].weight for i, _, _ in running.values()) + batch.weight > workers:
                    break
                started = time.monotonic()
                try:
                    with open(out / f"batch-{following}.log", "wb") as log:
                        process = subprocess.Popen(command_for(batch, following), stdout=log, stderr=subprocess.STDOUT,
                                                   env=dict(environ), start_new_session=True)
                except OSError:
                    results[following] = BatchResult(batch, following, 127, 0.0, 0.0, 0, started, started, ran=False)
                else:
                    running[process.pid] = (following, process, started)
                following += 1
            reaped = False
            for pid, (index, process, started) in list(running.items()):
                found, status, usage = os.wait4(pid, os.WNOHANG)
                if found == 0:
                    if timeout is not None and index not in timed_out and time.monotonic() - started > timeout:
                        timed_out.add(index)
                        _signal_group(process, signal.SIGKILL)
                    continue
                reaped = True
                ended = time.monotonic()
                process.returncode = os.waitstatus_to_exitcode(status)
                del running[pid]
                results[index] = BatchResult(batches[index], index, process.returncode, ended - started,
                                             usage.ru_utime + usage.ru_stime, _peak_rss_bytes(usage), started, ended,
                                             timed_out=index in timed_out)
            if not reaped and (running or following < len(batches)):
                time.sleep(POLL)
            if received and not running:
                break
        now = time.monotonic()
        for index, batch in enumerate(batches):
            if index not in results:
                results[index] = BatchResult(batch, index, -received[0], 0.0, 0.0, 0, now, now, ran=False)
    finally:
        for _, process, _ in running.values():  # only on an exception: never leave a session running
            _signal_group(process, signal.SIGKILL)
        for signum, handler in previous.items():
            signal.signal(signum, handler)
    return [results[index] for index in range(len(batches))]


def verdict(results: Sequence[BatchResult], *, collected: set[str], reported: set[str],
            failed_cases: Sequence[str] = ()) -> Verdict:
    """Failed batches (any code but 0 and 5) by index, the node ids collected but never reported, or the reverse, and failed cases."""
    failed = tuple(sorted(r.index for r in results if r.returncode not in OK_CODES))
    missing = tuple(sorted(collected - reported))
    unexpected = tuple(sorted(reported - collected))
    cases = tuple(sorted(failed_cases))
    return Verdict(not (failed or missing or unexpected or cases), failed, missing, unexpected, cases)


def shard_files(*, files: Sequence[str], seconds: Mapping[str, float], shards: int) -> list[list[str]]:
    """Deal ``files`` into exactly ``shards`` lists (some possibly empty), balanced by recorded seconds.

    Greedy, longest first, each file to the least-loaded shard, ties to the lowest index; files of equal
    seconds are taken in name order, so the partition does not depend on the input order. A file with no
    record counts as the mean of the recorded ones (1.0 when none is recorded).
    """
    recorded = [seconds[name] for name in files if name in seconds]
    fill = statistics.fmean(recorded) if recorded else 1.0
    weight = {name: seconds.get(name, fill) for name in files}
    dealt: list[list[str]] = [[] for _ in range(shards)]
    load = [0.0] * shards
    for name in sorted(files, key=lambda name: (-weight[name], name)):
        target = min(range(shards), key=lambda k: (load[k], k))
        dealt[target].append(name)
        load[target] += weight[name]
    return dealt


def cores_from_cpuinfo(text: str) -> int | None:
    """Distinct (physical id, core id) pairs of a Linux ``/proc/cpuinfo``, or ``None`` when it names none."""
    pairs: set[tuple[str, str]] = set()
    for block in text.split("\n\n"):
        fields = {key.strip(): value.strip() for key, value in (line.split(":", 1) for line in block.splitlines() if ":" in line)}
        if "physical id" in fields and "core id" in fields:
            pairs.add((fields["physical id"], fields["core id"]))
    return len(pairs) or None


def cores_from_siblings(lists: Iterable[str]) -> int | None:
    """Distinct ``thread_siblings_list`` contents (the threads of one core are listed together), or ``None``."""
    return len({line.strip() for line in lists if line.strip()}) or None


def system_physical_cores() -> int | None:
    """The machine's physical core count, as the platform reports it, or ``None`` when it does not."""
    try:
        if sys.platform.startswith("linux"):
            found = cores_from_cpuinfo(pathlib.Path("/proc/cpuinfo").read_text())
            if found is None:
                siblings = pathlib.Path("/sys/devices/system/cpu").glob("cpu[0-9]*/topology/thread_siblings_list")
                found = cores_from_siblings(path.read_text() for path in siblings)
            return found
        if sys.platform == "darwin":
            done = subprocess.run(["sysctl", "-n", "hw.physicalcpu"], capture_output=True, text=True, check=True)
            return int(done.stdout.strip())
    except (OSError, ValueError, subprocess.CalledProcessError):
        return None
    return None


def physical_cores() -> int:
    """Physical cores (past them every process slows), never more than the CPUs this process may use."""
    logical = getattr(os, "process_cpu_count", os.cpu_count)() or 1
    return max(1, min(system_physical_cores() or logical, logical))


def tree_stamp(root: pathlib.Path) -> dict[str, str]:
    """The tree a run read: its commit (``GITHUB_SHA``, else ``git rev-parse HEAD``, else ``local``) and a
    digest of the tracked diff against HEAD and of every untracked, not ignored file under ``orpheus/``,
    ``tests/`` and ``tools/`` (name and content; ``scratch/`` and the rest are not read)."""
    def git(*args: str) -> bytes | None:
        done = subprocess.run(["git", *args], cwd=root, capture_output=True, check=False)
        return done.stdout if done.returncode == 0 else None

    head = git("rev-parse", "HEAD")
    commit = os.environ.get("GITHUB_SHA") or (head.decode().strip() if head else "local")
    if head is None:
        return {"commit": commit, "tree": "none"}
    parts = [git("diff", "HEAD", "--binary") or b""]
    listed = git("ls-files", "-o", "--exclude-standard", "-z", "--", *STAMPED_TREES) or b""
    for raw in sorted(name for name in listed.split(b"\0") if name):
        path = root / raw.decode()
        content = os.readlink(path).encode() if path.is_symlink() else digest(path.read_bytes()) if path.is_file() else b""
        parts.append(raw + b"\0" + content)
    return {"commit": commit, "tree": hexdigest(b"\0".join(parts))}


def _read_durations(path: pathlib.Path) -> dict[str, float]:
    """Seconds per file from a ``durations.json`` this launcher wrote."""
    return {name: float(value) for name, value in json.loads(path.read_text())["seconds"].items()}


def _root_of(targets: Sequence[pathlib.Path]) -> pathlib.Path:
    """The pytest rootdir the node ids are relative to: the repository when every target is inside it."""
    if all(target.is_relative_to(REPO_ROOT) for target in targets):
        return REPO_ROOT
    common = pathlib.Path(os.path.commonpath([str(t) for t in targets]))
    return common if common.is_dir() else common.parent


def _relative(path: pathlib.Path) -> str:
    """``path`` as the summary records it: relative to the repository when inside it, else absolute."""
    return str(path.relative_to(REPO_ROOT)) if path.is_relative_to(REPO_ROOT) else str(path)


def _collect(targets: Sequence[pathlib.Path], root: pathlib.Path, marker: str,
             environ: Mapping[str, str]) -> tuple[int, list[str]]:
    """One ``--collect-only -q`` session: its exit code and the node ids it listed."""
    done = subprocess.run([sys.executable, "-O", "-m", "pytest", "-p", "no:cacheprovider", "--color=no",
                           f"--rootdir={root}", "--collect-only", "-q", *map(str, targets), "-m", marker],
                          capture_output=True, text=True, env=dict(environ), check=False)
    if done.returncode not in OK_CODES:
        print(done.stdout[-2000:] + done.stderr[-2000:], file=sys.stderr)
    return done.returncode, [line for line in done.stdout.splitlines() if "::" in line and " " not in line.split("::", 1)[0]]


def _read_cases(xmls: Iterable[pathlib.Path], root: pathlib.Path) -> tuple[list[test_durations.CaseTiming], list[pathlib.Path]]:
    """The cases of every readable JUnit file, and the files that could not be read."""
    cases: list[test_durations.CaseTiming] = []
    unreadable: list[pathlib.Path] = []
    for xml in xmls:
        try:
            cases += test_durations.read_junit(xml, root)
        except (OSError, ET.ParseError, ValueError):
            unreadable.append(xml)
    return cases, unreadable


def _digest(ids: Iterable[str]) -> str:
    """The digest of a SET of node ids (order and repetition do not matter)."""
    return hexdigest("\n".join(sorted(set(ids))).encode())


def _workers(text: str) -> int:
    return physical_cores() if text == "auto" else int(text)


def _shard(text: str) -> tuple[int, int]:
    """``K/N`` with ``1 <= K <= N``, as (K, N)."""
    try:
        index, count = (int(part) for part in text.split("/"))
    except ValueError:
        raise argparse.ArgumentTypeError(f"{text!r} is not K/N") from None
    if not 1 <= index <= count:
        raise argparse.ArgumentTypeError(f"shard {text} needs 1 <= K <= N")
    return index, count


def _width(text: str) -> int:
    """``all`` or a number of ``tests`` slots, the vocabulary of ``slot.acquire(width=)``."""
    if text == "all":
        return slot.SLOTS["tests"]
    try:
        width = int(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"{text!r} is not a number or `all`") from None
    if width < 1:
        raise argparse.ArgumentTypeError("the slot width must be at least 1")
    return width


def main(argv: Sequence[str] | None = None) -> int:
    arguments = list(sys.argv[1:] if argv is None else argv)
    if arguments[:1] == ["merge"]:
        return merge(arguments[1:])
    parser = argparse.ArgumentParser(prog="python -m tools.jobs gate", description=__doc__)
    parser.add_argument("targets", nargs="*", type=pathlib.Path, default=[DEFAULT_TARGET],
                        help="files or directories to run (default tests/gates)")
    parser.add_argument("--workers", required=True, help="units of weight run at once, or `auto` (physical cores)")
    parser.add_argument("--out", type=pathlib.Path, required=True, help="absent or empty directory for logs, JUnit, summary.json")
    parser.add_argument("-m", dest="marker", default="", help="pytest marker expression")
    parser.add_argument("--durations", type=pathlib.Path, help="a durations.json of an earlier run, to order by")
    parser.add_argument("--threshold", type=float, default=DEFAULT_THRESHOLD,
                        help="estimated seconds at which a group of light files closes")
    parser.add_argument("--shard", type=_shard, default=(1, 1), metavar="K/N",
                        help="run only the K-th of N balanced shards of the collected files (1-based)")
    parser.add_argument("--slots", type=_width, default="all", metavar="N|all",
                        help="`tests` slots to hold: `all` (a rented machine) or N; on a shared machine take 1, as "
                             "any pytest session does, and size --workers for what the machine can bear")
    parser.add_argument("--batch-timeout", type=float, metavar="SECONDS",
                        help="kill a batch (with its process group) that runs longer; it fails, named as a timeout")
    parser.add_argument("--allow-empty", action="store_true", help="accept a selection of zero tests as complete")
    args = parser.parse_args(arguments)
    workers = _workers(args.workers)
    if workers < 1:
        parser.error("--workers must be at least 1")
    out: pathlib.Path = args.out
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        parser.exit(2, f"gate: {out} is not empty: a run needs a fresh --out, or an old run's files would be read as its own\n")
    shard, shards = args.shard
    targets = [target.resolve() for target in args.targets]
    root = _root_of(targets)
    recorded = _read_durations(args.durations) if args.durations else {}
    durations_digest = hexdigest(args.durations.read_bytes()) if args.durations else "none"
    out.mkdir(parents=True, exist_ok=True)
    stamp = tree_stamp(REPO_ROOT)

    held = slot.acquire("tests", width=args.slots, command="gate " + " ".join(map(str, targets)))
    try:
        environ = child_environment(os.environ)  # after acquire: it carries the token
        code, collected_list = _collect(targets, root, args.marker, environ)
        if code not in OK_CODES:
            print(f"gate: collection failed (pytest exit {code})", file=sys.stderr)
            return 2
        every_file = sorted({test_durations.file_of(node) for node in collected_list})
        files = sorted(shard_files(files=every_file, seconds=recorded, shards=shards)[shard - 1])
        mine = set(files)
        collected = {node for node in collected_list if test_durations.file_of(node) in mine}
        batches = plan_batches(files=files, seconds=recorded, weights={f: WEIGHTS.get(f, 1) for f in files},
                               threshold=args.threshold)

        def command_for(batch: Batch, index: int) -> list[str]:
            return [sys.executable, "-O", "-m", "pytest", "-p", "no:cacheprovider", "--color=no",
                    f"--rootdir={root}", *(str(root / f) for f in batch.files), "-m", args.marker, "-q", "-rfE",
                    f"--junitxml={out}/batch-{index}.xml"]

        floor = _peak_rss_bytes(resource.getrusage(resource.RUSAGE_SELF))
        begun = time.monotonic()
        results = run_batches(batches=batches, workers=workers, command_for=command_for, out=out, environ=environ,
                              timeout=args.batch_timeout)
        wall = time.monotonic() - begun
    finally:
        if held is not None:
            held.release()

    cases, _ = _read_cases((out / f"batch-{r.index}.xml" for r in results if (out / f"batch-{r.index}.xml").exists()), root)
    failing = sorted(c.node_id for c in cases if c.outcome not in ("passed", "skipped"))
    final = verdict(results, collected=collected, reported={case.node_id for case in cases}, failed_cases=failing)
    empty = not collected_list and not args.allow_empty
    ok = final.ok and not empty
    runner = {**test_durations.runner_stamp(), **stamp}  # numpy and scipy load here, after the children are done
    (out / "durations.json").write_text(json.dumps({"runner": runner, "seconds": test_durations.seconds_per_file(cases)}, indent=1))
    cpu = sum(r.cpu_seconds for r in results)
    (out / "summary.json").write_text(json.dumps({
        "verdict": "ok" if ok else "failed", "empty_selection": empty,
        "shard": shard, "shards": shards, "root": "." if root == REPO_ROOT else str(root), "files": files,
        "collected": sorted(collected), "collection_digest": _digest(collected_list), "marker": args.marker,
        "targets": [_relative(t) for t in targets], "durations_digest": durations_digest,
        "failed_batches": list(final.failed), "unstarted_batches": [r.index for r in results if not r.ran],
        "failed_cases": list(final.failed_cases), "missing": list(final.missing), "unexpected": list(final.unexpected),
        "runner": runner, "workers": workers, "wall_seconds": wall, "cpu_seconds": cpu,
        "utilisation": cpu / (workers * wall) if wall > 0 else 0.0, "peak_rss_floor_bytes": floor,
        "batches": [{"index": r.index, "files": list(r.batch.files), "weight": r.batch.weight,
                     "estimate": None if math.isinf(r.batch.estimate) else r.batch.estimate,
                     "returncode": r.returncode, "ran": r.ran, "timed_out": r.timed_out, "wall_seconds": r.wall,
                     "cpu_seconds": r.cpu_seconds, "peak_rss_bytes": r.peak_rss} for r in results],
    }, indent=1))
    counts = {k: sum(c.outcome == k for c in cases) for k in ("passed", "skipped")}
    for node in failing:
        print(f"FAILED {node}")
    for r in results:
        if r.timed_out:
            print(f"batch {r.index} timed out after {args.batch_timeout:g} s: {out}/batch-{r.index}.log")
        elif r.index in final.failed:
            print(f"batch {r.index} exited {r.returncode}: {out}/batch-{r.index}.log")
    if empty:
        print("gate: the selection is empty: no test was collected (--allow-empty accepts that)")
    print(f"gate: {'ok' if ok else 'FAILED'}: shard {shard}/{shards}: {counts['passed']} passed, "
          f"{len(failing)} failed, {counts['skipped']} skipped, {len(final.missing)} missing, "
          f"{len(final.unexpected)} unexpected, {len(final.failed)} failed batches, "
          f"{wall:.0f} s on {workers} workers")
    return 0 if ok else 1


def merge(argv: Sequence[str]) -> int:
    """``gate merge DIR... --out DIR``: the shards' run directories as one verdict, complete or refused.

    The merge is ok only when the shards agree on N, the commit and tree stamps (never ``local``), the
    marker expression, the targets, the durations file and the digest of the whole collection; shards
    1..N each appear once; every shard's own verdict is ok; no node id is collected by two shards; the
    union of the shards' collected ids hashes to the whole collection's digest; and the ids in each
    directory's ``batch-*.xml`` equal that union. Every cause found is printed; ``--out`` (absent or
    empty) receives ``summary.json`` and ``durations.json`` in either case.
    """
    parser = argparse.ArgumentParser(prog="python -m tools.jobs gate merge", description=merge.__doc__)
    parser.add_argument("dirs", nargs="+", type=pathlib.Path, help="the --out directory of each shard")
    parser.add_argument("--out", type=pathlib.Path, required=True)
    args = parser.parse_args(list(argv))
    if args.out.exists() and (not args.out.is_dir() or any(args.out.iterdir())):
        parser.exit(2, f"gate merge: {args.out} is not empty: a merge needs a fresh --out\n")
    lacking = [d for d in args.dirs if not (d / "summary.json").is_file()]
    if lacking:
        parser.exit(2, "".join(f"gate merge: {d} holds no summary.json: not a finished shard run\n" for d in lacking))
    summaries = [json.loads((d / "summary.json").read_text()) for d in args.dirs]
    problems: list[str] = []
    counts = {s["shards"] for s in summaries}
    if len(counts) > 1:
        problems.append(f"the shards disagree on the number of shards: {sorted(counts)}")
    count = max(counts)
    indexes = [s["shard"] for s in summaries]
    problems += [f"duplicate shard {k}" for k in sorted({k for k in indexes if indexes.count(k) > 1})]
    absent = [k for k in range(1, count + 1) if k not in indexes]
    if absent:
        problems.append(f"missing shard {', '.join(map(str, absent))} of {count}")
    commits = {s["runner"]["commit"] for s in summaries}
    if len(commits) > 1:
        problems.append(f"the shards ran different commits: {sorted(commits)}")
    if "local" in commits:
        problems.append("the commit stamp is 'local' (no checkout and no GITHUB_SHA): the shards cannot be told to share a tree")
    if "none" in {s["runner"].get("tree") for s in summaries}:
        problems.append("the tree stamp is 'none' (no checkout): the shards cannot be told to share a tree")
    if len({s["runner"].get("tree") for s in summaries}) > 1:
        problems.append("the shards ran different trees (a different patch or untracked file)")
    for field, name in (("marker", "marker expression"), ("targets", "targets"),
                        ("durations_digest", "durations file"), ("collection_digest", "collection")):
        if len({json.dumps(s[field]) for s in summaries}) > 1:
            problems.append(f"the shards disagree on the {name}")
    problems += [f"shard {s['shard']} failed: its own verdict is {s['verdict']}" for s in summaries if s["verdict"] != "ok"]
    owner: dict[str, int] = {}
    for s in summaries:
        for node in s["collected"]:
            if node in owner and owner[node] != s["shard"]:
                problems.append(f"{node} is collected by shard {owner[node]} and shard {s['shard']}")
            owner.setdefault(node, s["shard"])
    if any(s["collection_digest"] != _digest(owner) for s in summaries):
        problems.append("the union of the shards' collected ids is not the whole collection (its digest differs)")
    cases: list[test_durations.CaseTiming] = []
    for directory, s in zip(args.dirs, summaries, strict=True):
        root = REPO_ROOT / s["root"]  # an absolute ``root`` replaces the repository
        found, unreadable = _read_cases(sorted(directory.glob("batch-*.xml")), root)
        cases += found
        problems += [f"{xml} is unreadable" for xml in unreadable]
    reported = {case.node_id for case in cases}
    problems += [f"unreported: {node}" for node in sorted(set(owner) - reported)[:50]]
    problems += [f"unexpected: {node}" for node in sorted(reported - set(owner))[:50]]
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "durations.json").write_text(json.dumps(
        {"runner": summaries[0]["runner"], "seconds": test_durations.seconds_per_file(cases)}, indent=1))
    (args.out / "summary.json").write_text(json.dumps({
        "verdict": "failed" if problems else "ok", "shards": count, "problems": problems,
        "runner": summaries[0]["runner"], "files": sorted(f for s in summaries for f in s["files"]),
        "collected": sorted(owner), "collection_digest": summaries[0]["collection_digest"],
        "wall_seconds": max(s["wall_seconds"] for s in summaries),  # the shards run in parallel
        "cpu_seconds": sum(s["cpu_seconds"] for s in summaries),
    }, indent=1))
    for problem in problems:
        print(f"gate merge: {problem}")
    print(f"gate merge: {'ok' if not problems else 'FAILED'}: {len(args.dirs)} of {count} shards, "
          f"{len(owner)} node ids collected, {len(reported)} reported")
    return 1 if problems else 0
