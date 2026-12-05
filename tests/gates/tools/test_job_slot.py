"""The machine-wide job slots (``tools/jobs``): kernel file locks, three for ``tests`` and one for
``build``, taken by pytest itself. The gates of the one-slot behaviour run with ``ORPHEUS_JOB_LIMIT=1``.

Every gate drives CHILD Python processes through ``subprocess``: the lock is per process, so only a
second process can see it held. Each child gets a fresh temporary ``ORPHEUS_JOB_DIR`` and no
``ORPHEUS_JOB_SLOT`` (this session holds the real ``tests`` slot and carries the token), except the
gate about the inherited token. Handshakes are files appearing, never sleeps; a sleep only bounds a wait.
Helper and child code uses ``raise`` and exit codes, since ``python -O`` strips a bare ``assert``.

Ladder (declared per test by ``rests_on``): mutual exclusion is the foundation; death-frees-the-slot,
the token, the order, the bounded wait and the CLI rest on it; the pytest wiring rests on the exclusion,
the token and the bounded wait; token hygiene and the unwritable directory stand alone.

Gate 8 drives ``tests/gates/values/test_canonical_reals_rank_zero.py``: 12 tests, 0.12 s of test time
(about 7 s of session wall time, nearly all conftest import).
"""
from __future__ import annotations

import json
import os
import pathlib
import re
import signal
import subprocess
import sys
import time
from collections.abc import Callable, Iterator

import pytest

pytestmark = pytest.mark.foundation

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
ME = "tests/gates/tools/test_job_slot.py::"
EXCLUSION = ME + "test_a_second_process_waits_while_the_slot_is_held_and_takes_it_on_release"
TOKEN_GATE = ME + "test_an_inherited_token_skips_its_own_kind_only"
BOUNDED_GATE = ME + "test_a_bounded_wait_raises_slot_busy_naming_the_holder"
SMALL_TEST_FILE = "tests/gates/values/test_canonical_reals_rank_zero.py"
CHILD_TIMEOUT = 120
BOUND = 30.0

# child scripts: explicit raise / exit codes only
HOLDER = """
import os, pathlib, sys, time
from tools.jobs import slot
kind, ready, go = sys.argv[1:4]
s = slot.acquire(kind, command="holder " + kind, tree="/holder/tree")
pathlib.Path(ready).write_text(str(os.getpid()))
deadline = time.time() + 90
while not pathlib.Path(go).exists() and time.time() < deadline:
    time.sleep(0.05)
s.release()
"""

WAITER = """
import sys
from tools.jobs import slot
kind, log, tag, prio = sys.argv[1:5]
s = slot.acquire(kind, command="waiter " + tag, priority=int(prio))
with open(log, "a") as f:
    f.write(tag + "\\n")
s.release()
"""

STATUS = """
import json
from tools.jobs import slot
print(json.dumps(slot.status()))
"""


class Procs:
    """Spawns children with a clean job environment and kills and reaps every one by its handle."""

    def __init__(self, tmp: pathlib.Path) -> None:
        self.tmp = tmp
        self.jobdir = tmp / "jobs"
        self.handles: list[subprocess.Popen[str]] = []
        self.n = 0

    def env(self, **extra: str) -> dict[str, str]:
        drop = ("ORPHEUS_JOB_SLOT", "ORPHEUS_JOB_WAIT", "ORPHEUS_JOB_PRIORITY", "ORPHEUS_JOB_WIDTH",
                "PYTEST_XDIST_WORKER")
        env = {k: v for k, v in os.environ.items() if k not in drop}
        env["ORPHEUS_JOB_DIR"] = str(self.jobdir)
        env["ORPHEUS_JOB_LIMIT"] = "1"  # the one-slot gates; the gates about the count pass their own limit
        env.update(extra)
        return env

    def popen(self, args: list[str], env: dict[str, str] | None = None) -> tuple[subprocess.Popen[str], pathlib.Path]:
        self.n += 1
        err = self.tmp / f"err{self.n}.txt"
        handle = subprocess.Popen([sys.executable, "-O", *args], cwd=REPO_ROOT, env=env or self.env(),
                                  stdout=subprocess.DEVNULL, stderr=err.open("w"), text=True)
        self.handles.append(handle)
        return handle, err

    def run(self, args: list[str], env: dict[str, str] | None = None) -> subprocess.CompletedProcess[str]:
        return subprocess.run([sys.executable, "-O", *args], cwd=REPO_ROOT, env=env or self.env(),
                              capture_output=True, text=True, timeout=CHILD_TIMEOUT, check=False)

    def holder(self, kind: str = "tests", env: dict[str, str] | None = None
               ) -> tuple[subprocess.Popen[str], pathlib.Path, pathlib.Path]:
        """A child holding ``kind``; returns it once it has written its pid, with the release file's path."""
        ready, go = self.tmp / f"ready{self.n + 1}", self.tmp / f"go{self.n + 1}"
        handle, _ = self.popen(["-c", HOLDER, kind, str(ready), str(go)], env)
        if not wait_for(lambda: ready.exists() or handle.poll() is not None, BOUND) or not ready.exists():
            raise RuntimeError("the holder child never acquired its slot (exit "
                               f"{handle.poll()}): {text(self.tmp / f'err{self.n}.txt')[-300:]}")
        return handle, ready, go

    def status(self, env: dict[str, str] | None = None) -> dict:
        done = self.run(["-c", STATUS], env)
        if done.returncode != 0:
            raise RuntimeError(done.stderr)
        return json.loads(done.stdout)

    def reap(self) -> None:
        for h in self.handles:
            if h.poll() is None:
                h.kill()
            h.wait(timeout=BOUND)


@pytest.fixture
def procs(tmp_path: pathlib.Path) -> Iterator[Procs]:
    p = Procs(tmp_path)
    try:
        yield p
    finally:
        p.reap()


def wait_for(pred: Callable[[], bool], bound: float) -> bool:
    """Poll ``pred`` until true; the bound only limits the wait, the caller asserts on the event."""
    end = time.monotonic() + bound
    while time.monotonic() < end:
        if pred():
            return True
        time.sleep(0.05)
    return pred()


def text(p: pathlib.Path) -> str:
    return p.read_text() if p.exists() else ""


def lines(p: pathlib.Path) -> list[str]:
    return [x for x in text(p).splitlines() if x]


# --------------------------------------------------------------------------- 1


def test_a_second_process_waits_while_the_slot_is_held_and_takes_it_on_release(procs: Procs) -> None:
    """Mutual exclusion. Mutation: make ``acquire`` return without taking ``flock`` (or take a shared
    lock), so B acquires while A holds and the 'B still blocked' leg reddens."""
    a, ready, go = procs.holder()
    log = procs.tmp / "log"
    b, b_err = procs.popen(["-c", WAITER, "tests", str(log), "B", "50"])
    named = wait_for(lambda: any(x.startswith("job-slot:") and str(a.pid) in x for x in lines(b_err)), BOUND)
    assert named, f"B never wrote a job-slot line naming A's pid {a.pid}: {text(b_err)!r}"
    assert b.poll() is None and not lines(log), "B returned while A held the slot"
    go.write_text("go")
    assert wait_for(lambda: lines(log) == ["B"], BOUND), "B did not acquire after A released"
    assert b.wait(timeout=BOUND) == 0
    assert a.wait(timeout=BOUND) == 0


# --------------------------------------------------------------------------- 2


@pytest.mark.rests_on(EXCLUSION)
def test_a_killed_holder_frees_the_slot_and_status_reports_no_holder(procs: Procs) -> None:
    """Death frees the slot. Mutation: have ``status`` trust ``tests.holder.json`` without probing the
    lock (or release only by an explicit ``release``), so the post-kill holder is still reported."""
    a, _, _ = procs.holder()
    before = procs.status()["tests"]["holder"]
    assert before is not None and before["pid"] == a.pid, "control: the live holder must be reported"
    a.send_signal(signal.SIGKILL)
    a.wait(timeout=BOUND)
    record = procs.jobdir / "tests.holder.json"
    assert record.exists(), "the kill must leave the record behind, or this gate tests nothing"
    assert procs.status()["tests"]["holder"] is None
    log = procs.tmp / "log"
    b, _ = procs.popen(["-c", WAITER, "tests", str(log), "B", "50"])
    assert wait_for(lambda: lines(log) == ["B"], BOUND), "B did not acquire after A was killed"
    assert b.wait(timeout=BOUND) == 0


# --------------------------------------------------------------------------- 3


@pytest.mark.rests_on(EXCLUSION)
def test_an_inherited_token_skips_its_own_kind_only(procs: Procs) -> None:
    """The token is per kind and names the real holder. Mutation: make ``acquire`` skip for any
    non-empty token (or ignore the token), so the ``build`` leg or the ``tests`` leg reddens."""
    a, _, go_a = procs.holder("tests")
    b, _, _ = procs.holder("build")
    token_env = procs.env(ORPHEUS_JOB_SLOT=f"tests:{a.pid}")
    skip = procs.run(["-c", "from tools.jobs import slot\nprint(slot.acquire('tests'))"], token_env)
    assert skip.returncode == 0, skip.stderr
    assert skip.stdout.strip() == "None", "a token naming the holder of 'tests' must return None at once"
    both = procs.run(["-c", "from tools.jobs import slot\nprint(slot.acquire('tests'), slot.acquire('build'))"],
                     procs.env(ORPHEUS_JOB_SLOT=f"tests:{a.pid},build:{b.pid}"))
    assert both.stdout.strip() == "None None", both
    # per kind: with only a tests token, build is a real acquisition (build is held by b, so it waits)
    busy = ("import os\nfrom tools.jobs import slot\n"
            "try:\n    slot.acquire('build', wait=0.5)\nexcept slot.SlotBusy:\n    raise SystemExit(0)\n"
            "raise SystemExit(4)")
    assert procs.run(["-c", busy], token_env).returncode == 0, "a tests token must not skip build"
    go_a.write_text("go")
    a.wait(timeout=BOUND)


@pytest.mark.rests_on(EXCLUSION)
@pytest.mark.parametrize("which", ["one", "empty", "next"])
def test_a_token_naming_the_wrong_pid_does_not_skip_a_held_slot(procs: Procs, which: str) -> None:
    """Token validation, wrong pid. Mutation: return ``None`` on any token entry of the kind without
    comparing its pid with the holder record's, so the child skips and exits 4 instead of SlotBusy."""
    a, _, _ = procs.holder("tests")
    pid = {"one": "1", "empty": "", "next": str(a.pid + 1)}[which]
    script = ("from tools.jobs import slot\n"
              "try:\n    r = slot.acquire('tests', wait=0.5)\n"
              "except slot.SlotBusy:\n    raise SystemExit(0)\n"
              "print(r); raise SystemExit(4)")
    done = procs.run(["-c", script], procs.env(ORPHEUS_JOB_SLOT=f"tests:{pid}"))
    assert done.returncode == 0, (done.returncode, done.stdout, done.stderr)


@pytest.mark.rests_on(EXCLUSION)
def test_a_token_naming_a_dead_pid_skips_nothing_when_nobody_holds(procs: Procs) -> None:
    """Token validation, stale token. Mutation: return ``None`` for a token of the kind without
    checking that the slot is held now, so the child takes no slot and ``status`` shows no holder."""
    child, _, go = procs.holder("tests", procs.env(ORPHEUS_JOB_SLOT="tests:99999999"))
    holder = procs.status()["tests"]["holder"]
    assert holder is not None and holder["pid"] == child.pid, holder
    go.write_text("go")
    assert child.wait(timeout=BOUND) == 0


# --------------------------------------------------------------------------- 4


def test_an_unwritable_job_directory_raises_job_dir_error(procs: Procs) -> None:
    """Never silent. Mutation: catch ``OSError`` in ``job_dir``/``acquire`` and return ``None`` (or fall
    back to another directory), so no ``JobDirError`` is raised."""
    blocker = procs.tmp / "a_regular_file"
    blocker.write_text("x")
    env = procs.env(ORPHEUS_JOB_DIR=str(blocker / "sub"))
    script = ("from tools.jobs import slot\n"
              "for call in (lambda: slot.acquire('tests', wait=2), slot.job_dir):\n"
              "    try:\n        r = call()\n"
              "    except slot.JobDirError:\n        continue\n"
              "    except BaseException as e:\n        print(type(e).__name__); raise SystemExit(3)\n"
              "    print('RETURNED', r); raise SystemExit(4)\n"
              "print('JOBDIRERROR')")
    done = procs.run(["-c", script], env)
    assert done.returncode == 0 and done.stdout.strip() == "JOBDIRERROR", (done.stdout, done.stderr)


# --------------------------------------------------------------------------- 5


@pytest.mark.rests_on(EXCLUSION)
def test_waiters_are_served_first_come_within_a_priority_and_lower_number_first(procs: Procs) -> None:
    """Order. Mutation: serve by pid or by directory listing order (or ignore the priority field of the
    ticket name), so the served order is not ``W4, W1, W2, W3``."""
    _, _, go = procs.holder()
    log = procs.tmp / "log"
    queue = procs.jobdir / "tests.queue"

    def tickets() -> int:
        return len(list(queue.glob("*.json"))) if queue.exists() else 0

    for i, (tag, prio) in enumerate([("W1", 50), ("W2", 50), ("W3", 50), ("W4", 10)], start=1):
        procs.popen(["-c", WAITER, "tests", str(log), tag, str(prio)])
        assert wait_for(lambda: tickets() == i, BOUND), f"ticket {i} ({tag}) never appeared in {queue}"
    go.write_text("go")
    assert wait_for(lambda: len(lines(log)) == 4, BOUND), f"served so far: {lines(log)}"
    assert lines(log) == ["W4", "W1", "W2", "W3"]


# --------------------------------------------------------------------------- 6


@pytest.mark.rests_on(EXCLUSION)
def test_a_bounded_wait_raises_slot_busy_naming_the_holder(procs: Procs) -> None:
    """Bounded wait, API. Mutation: ignore ``wait`` (block forever, caught by the child timeout) or
    raise ``SlotBusy`` with ``holder=None``."""
    a, _, _ = procs.holder()
    script = ("import json\nfrom tools.jobs import slot\n"
              "try:\n    slot.acquire('tests', wait=0.5)\n"
              "except slot.SlotBusy as e:\n    print(json.dumps(e.holder)); raise SystemExit(0)\n"
              "raise SystemExit(4)")
    done = procs.run(["-c", script])
    assert done.returncode == 0, (done.stdout, done.stderr)
    assert json.loads(done.stdout)["pid"] == a.pid


@pytest.mark.rests_on(BOUNDED_GATE)
def test_the_cli_exits_75_with_a_job_slot_line_and_does_not_run_the_command(procs: Procs) -> None:
    """Bounded wait, CLI. Mutation: let ``run`` start the command after the wait passes, or exit with
    any code other than 75 (``BUSY_EXIT``), or print no ``job-slot:`` line."""
    holder, _, _ = procs.holder()
    marker = procs.tmp / "ran"
    cmd = [sys.executable, "-c", f"open({str(marker)!r}, 'w').write('x')"]
    done = procs.run(["-m", "tools.jobs", "run", "--kind", "tests", "--", *cmd],
                     procs.env(ORPHEUS_JOB_WAIT="0.5"))
    assert done.returncode == 75, (done.returncode, done.stdout, done.stderr)
    gave_up = [x for x in (done.stdout + done.stderr).splitlines() if x.startswith("job-slot: gave up")]
    assert gave_up and f"pid {holder.pid}" in gave_up[0], (done.stdout, done.stderr)
    assert not marker.exists(), "the command ran although the slot was never taken"


# --------------------------------------------------------------------------- 7


@pytest.mark.rests_on(EXCLUSION)
@pytest.mark.parametrize("code", [0, 3])
def test_run_returns_the_commands_exit_code_and_holds_the_build_slot_meanwhile(procs: Procs, code: int) -> None:
    """The ``run`` verb. Mutation: return a constant (0 or 1) instead of the command's code, or run the
    command without acquiring ``build``, so ``status`` shows no holder while it runs."""
    ready, go = procs.tmp / "cmd_ready", procs.tmp / "cmd_go"
    child = ("import pathlib, sys, time\n"
             f"pathlib.Path({str(ready)!r}).write_text('x')\n"
             f"end = time.time() + 90\n"
             f"while not pathlib.Path({str(go)!r}).exists() and time.time() < end:\n    time.sleep(0.05)\n"
             f"sys.exit({code})")
    run, _ = procs.popen(["-m", "tools.jobs", "run", "--", sys.executable, "-c", child])
    assert wait_for(lambda: ready.exists(), BOUND), "the command never started"
    holder = procs.status()["build"]["holder"]
    assert holder is not None and holder["pid"] == run.pid, holder
    go.write_text("go")
    assert run.wait(timeout=BOUND) == code
    assert procs.status()["build"]["holder"] is None


# --------------------------------------------------------------------------- 8


def pytest_args(*extra: str) -> list[str]:
    return ["-m", "pytest", "--color=no", "-q", "-p", "no:cacheprovider", *extra, SMALL_TEST_FILE]


def without_job_lines(out: str) -> str:
    return "\n".join(x for x in out.splitlines() if not x.startswith("job-slot:"))


@pytest.mark.rests_on(EXCLUSION, TOKEN_GATE, BOUNDED_GATE)
def test_a_held_tests_slot_ends_a_pytest_session_with_75_unless_collecting_or_carrying_the_token(procs: Procs) -> None:
    """The wiring in ``tests/conftest.py``. Mutations: take no slot in ``pytest_configure`` (leg b
    reddens: the session runs); take it under ``--collect-only`` (leg a reddens, or hangs to the child
    timeout); ignore the token (leg c reddens); let ``SlotBusy`` escape as a traceback instead of exit 75."""
    holder, _, _ = procs.holder("tests")
    # a: collection never waits (this leg is also green before the wiring exists: a control)
    a = procs.run(pytest_args("--collect-only"), procs.env(ORPHEUS_JOB_WAIT="1"))
    assert a.returncode == 0, (a.returncode, a.stdout[-400:], a.stderr[-400:])
    # b: the bounded wait ends the session: exit 75, a job-slot line, no verdict
    b = procs.run(pytest_args(), procs.env(ORPHEUS_JOB_WAIT="1"))
    out = b.stdout + b.stderr
    assert b.returncode == 75, (b.returncode, out[-600:])
    gave_up = [x for x in out.splitlines() if x.startswith("job-slot: gave up")]
    assert gave_up and f"pid {holder.pid}" in gave_up[0], out[-600:]
    assert "Traceback" not in out
    assert not re.search(r"\b(passed|failed|error)\b", without_job_lines(out)), out[-600:]
    # c: the holder's children carry its token and run
    c = procs.run(pytest_args(), procs.env(ORPHEUS_JOB_SLOT=f"tests:{holder.pid}", ORPHEUS_JOB_WAIT="1"))
    assert c.returncode == 0 and "passed" in c.stdout, (c.returncode, c.stdout[-600:], c.stderr[-600:])


# --------------------------------------------------------------------------- 9


def test_release_removes_the_token_entry_and_the_slot_can_be_taken_again(procs: Procs) -> None:
    """Token hygiene. Mutation: leave ``tests:<pid>`` in ``os.environ`` after ``release`` (the second
    ``acquire`` then returns ``None``) or never add it (the in-hold check reddens)."""
    script = ("import os\nfrom tools.jobs import slot\n"
              "def token():\n    return [e for e in os.environ.get('ORPHEUS_JOB_SLOT', '').split(',') if e]\n"
              "s = slot.acquire('tests')\n"
              "if s is None or f'tests:{os.getpid()}' not in token(): raise SystemExit(3)\n"
              "if slot.status()['tests']['holder'] is None: raise SystemExit(4)\n"
              "s.release()\n"
              "if any(e.startswith('tests:') for e in token()): raise SystemExit(5)\n"
              "if slot.status()['tests']['holder'] is not None: raise SystemExit(6)\n"
              "again = slot.acquire('tests')\n"
              "if again is None: raise SystemExit(7)\n"
              "again.release()\nprint('OK')")
    done = procs.run(["-c", script])
    assert done.returncode == 0 and done.stdout.strip() == "OK", (done.returncode, done.stderr)


# --------------------------------------------------------------------------- review additions

FORGER = """
import fcntl, json, os, pathlib, sys, time
queue, name, ready = sys.argv[1:4]
q = pathlib.Path(queue)
q.mkdir(exist_ok=True)
fd = os.open(q / ("." + name), os.O_RDWR | os.O_CREAT | os.O_EXCL, 0o644)
pid = int(name.rsplit("-", 1)[1].split(".")[0])
os.write(fd, json.dumps({"pid": pid, "tree": "/forged", "command": "forged", "since": time.time()}).encode())
fcntl.flock(fd, fcntl.LOCK_EX)
os.rename(q / ("." + name), q / name)
pathlib.Path(ready).write_text("x")
time.sleep(90)
"""

FORKER = """
import os, pathlib, sys, time
from tools.jobs import slot
ready, forked, go = sys.argv[1:4]
s = slot.acquire("tests", command="forker")
pathlib.Path(ready).write_text(str(os.getpid()))
child = os.fork()
if child == 0:
    s.release()
    os._exit(0)
os.waitpid(child, 0)
pathlib.Path(forked).write_text("x")
end = time.time() + 90
while not pathlib.Path(go).exists() and time.time() < end:
    time.sleep(0.05)
s.release()
"""


def tickets_in(procs: Procs) -> int:
    queue = procs.jobdir / "tests.queue"
    return len(list(queue.glob("*.json"))) if queue.exists() else 0


@pytest.mark.rests_on(EXCLUSION)
def test_a_killed_waiter_is_reaped_and_the_next_waiter_acquires(procs: Procs) -> None:
    """Dead tickets. Mutation: make ``_live_tickets`` keep a ticket whose lock can be taken (never
    remove or skip a dead ticket), so W2 waits behind the dead W1 and never acquires."""
    _, _, go = procs.holder()
    log = procs.tmp / "log"
    w1, _ = procs.popen(["-c", WAITER, "tests", str(log), "W1", "50"])
    assert wait_for(lambda: tickets_in(procs) == 1, BOUND)
    procs.popen(["-c", WAITER, "tests", str(log), "W2", "50"])
    assert wait_for(lambda: tickets_in(procs) == 2, BOUND)
    w1.send_signal(signal.SIGKILL)
    w1.wait(timeout=BOUND)
    go.write_text("go")
    assert wait_for(lambda: lines(log) == ["W2"], BOUND), f"served: {lines(log)}"


@pytest.mark.rests_on(EXCLUSION)
def test_a_forked_childs_release_does_not_free_the_parents_slot(procs: Procs) -> None:
    """Fork safety. Mutation: drop the ``os.getpid() == self.record['pid']`` guard in ``Slot.release``,
    so the fork child's release unlocks the shared descriptor and the third process acquires."""
    ready, forked, go = procs.tmp / "f_ready", procs.tmp / "f_forked", procs.tmp / "f_go"
    parent, _ = procs.popen(["-c", FORKER, str(ready), str(forked), str(go)])
    assert wait_for(lambda: forked.exists() or parent.poll() is not None, BOUND) and forked.exists()
    holder = procs.status()["tests"]["holder"]
    assert holder is not None and holder["pid"] == parent.pid, holder
    script = ("from tools.jobs import slot\n"
              "try:\n    slot.acquire('tests', wait=0.5)\n"
              "except slot.SlotBusy:\n    raise SystemExit(0)\n"
              "raise SystemExit(4)")
    assert procs.run(["-c", script]).returncode == 0, "the fork child's release freed the slot"
    go.write_text("go")
    assert parent.wait(timeout=BOUND) == 0


@pytest.mark.rests_on(EXCLUSION)
def test_release_removes_the_holder_record_which_is_present_while_held(procs: Procs) -> None:
    """The record's life. Mutation: leave ``<kind>.holder.json`` behind in ``Slot.release``, or never
    write it in ``acquire``."""
    script = ("import os\nfrom tools.jobs import slot\n"
              "s = slot.acquire('tests')\n"
              "rec = slot.job_dir() / 'tests.holder.json'\n"
              "if not rec.exists(): raise SystemExit(3)\n"
              "s.release()\n"
              "if rec.exists(): raise SystemExit(4)\n"
              "print('OK')")
    done = procs.run(["-c", script])
    assert done.returncode == 0 and done.stdout.strip() == "OK", (done.returncode, done.stderr)


@pytest.mark.rests_on(EXCLUSION)
def test_status_lists_the_waiters_in_service_order_with_their_records(procs: Procs) -> None:
    """Status. Mutation: list waiters in directory or pid order, or drop their records (the list
    then differs from ``[W1, W2]``)."""
    _, _, go = procs.holder()
    log = procs.tmp / "log"
    w1, _ = procs.popen(["-c", WAITER, "tests", str(log), "W1", "50"])
    assert wait_for(lambda: tickets_in(procs) == 1, BOUND)
    w2, _ = procs.popen(["-c", WAITER, "tests", str(log), "W2", "50"])
    assert wait_for(lambda: tickets_in(procs) == 2, BOUND)
    waiters = procs.status()["tests"]["waiters"]
    assert [w["pid"] for w in waiters] == [w1.pid, w2.pid], waiters
    assert all({"pid", "tree", "command", "since"} <= set(w) for w in waiters)
    go.write_text("go")
    assert wait_for(lambda: len(lines(log)) == 2, BOUND)


@pytest.mark.skipif(os.geteuid() == 0, reason="root passes every permission check")
def test_an_existing_unwritable_job_directory_raises_job_dir_error(procs: Procs) -> None:
    """Existing but read-only directory. Mutation: drop the ``os.access`` check in ``job_dir``, so it
    returns the path and the child exits 4."""
    ro = procs.tmp / "readonly"
    ro.mkdir()
    ro.chmod(0o500)
    try:
        script = ("from tools.jobs import slot\n"
                  "try:\n    slot.job_dir()\n"
                  "except slot.JobDirError:\n    print('JOBDIRERROR'); raise SystemExit(0)\n"
                  "raise SystemExit(4)")
        done = procs.run(["-c", script], procs.env(ORPHEUS_JOB_DIR=str(ro)))
        assert done.returncode == 0 and done.stdout.strip() == "JOBDIRERROR", (done.stdout, done.stderr)
    finally:
        ro.chmod(0o700)


@pytest.mark.rests_on(EXCLUSION)
def test_service_order_is_by_priority_then_arrival_not_by_pid(procs: Procs) -> None:
    """Arrival, not pid. Two forged live tickets bracket the real waiter W: one older with a huge pid,
    one newer with pid 1. Correct order is [old, W, new]: W waits for the old one and then acquires
    with the newer still live. Mutation: sort by (priority, pid) or ignore the time field, so W sits
    behind the pid-1 ticket and never acquires after the old one dies."""
    _, _, go = procs.holder()
    old = "050-00000000000000000001-99999999.json"
    new = "050-99999999999999999999-1.json"
    forged = []
    for i, name in enumerate((old, new)):
        ready = procs.tmp / f"forged{i}"
        handle, _ = procs.popen(["-c", FORGER, str(procs.jobdir / "tests.queue"), name, str(ready)])
        forged.append(handle)
        assert wait_for(ready.exists, BOUND), f"forged ticket {name} never appeared"
    log = procs.tmp / "log"
    procs.popen(["-c", WAITER, "tests", str(log), "W", "50"])
    assert wait_for(lambda: tickets_in(procs) == 3, BOUND)
    go.write_text("go")
    time.sleep(2.0)  # a bound on an absence: W must not pass the live older ticket
    assert lines(log) == [], "W acquired ahead of a live, older ticket"
    forged[0].send_signal(signal.SIGKILL)
    forged[0].wait(timeout=BOUND)
    assert wait_for(lambda: lines(log) == ["W"], BOUND), "W stayed behind a newer ticket with a smaller pid"


def test_a_malformed_priority_raises_value_error_naming_the_variable(procs: Procs) -> None:
    """Config errors are loud. Mutation: swallow the ``ValueError`` and fall back to the default
    priority, or raise one that does not name ``ORPHEUS_JOB_PRIORITY``."""
    script = ("from tools.jobs import slot\n"
              "try:\n    slot.acquire('tests', wait=1)\n"
              "except ValueError as e:\n    print(e); raise SystemExit(0)\n"
              "raise SystemExit(4)")
    done = procs.run(["-c", script], procs.env(ORPHEUS_JOB_PRIORITY="abc"))
    assert done.returncode == 0 and "ORPHEUS_JOB_PRIORITY" in done.stdout, (done.stdout, done.stderr)


@pytest.mark.rests_on(EXCLUSION, BOUNDED_GATE)
@pytest.mark.parametrize("option", ["--fixtures", "--fixtures-per-test", "--markers", "--setup-plan"])
def test_a_session_that_runs_no_test_takes_no_slot(procs: Procs, option: str) -> None:
    """The conftest exemption list. Mutation: take the slot under this option, so with a holder
    present the bounded wait ends the session with exit 75 instead of its normal 0."""
    procs.holder("tests")
    done = procs.run(pytest_args(option), procs.env(ORPHEUS_JOB_WAIT="1"))
    assert done.returncode == 0, (done.returncode, (done.stdout + done.stderr)[-400:])
    assert "job-slot:" not in done.stdout + done.stderr


@pytest.mark.rests_on(EXCLUSION)
def test_a_token_naming_a_killed_holder_whose_record_remains_skips_nothing(procs: Procs) -> None:
    """Token validation, the lock leg. Mutation: trust the holder record without probing the lock, so
    the child of a killed holder returns ``None`` and runs without the slot."""
    a, _, _ = procs.holder("tests")
    a.send_signal(signal.SIGKILL)
    a.wait(timeout=BOUND)
    assert (procs.jobdir / "tests.holder.json").exists(), "control: the kill must leave the record"
    script = ("from tools.jobs import slot\n"
              "r = slot.acquire('tests', wait=2)\n"
              "print('NONE' if r is None else 'SLOT')")
    done = procs.run(["-c", script], procs.env(ORPHEUS_JOB_SLOT=f"tests:{a.pid}"))
    assert done.returncode == 0 and done.stdout.strip() == "SLOT", (done.stdout, done.stderr)


def test_a_failed_holder_record_write_raises_and_leaves_the_slot_free(procs: Procs) -> None:
    """A holder with no record does not exist. Mutation: drop the ``lock.close()`` on the failed
    write, so the lock is still held while the ``JobDirError`` is being handled."""
    (procs.jobdir / "tests.holder.json").mkdir(parents=True)
    script = ("import os\nfrom tools.jobs import slot\n"
              "try:\n    slot.acquire('tests', wait=2)\n"
              "except slot.JobDirError:\n"
              "    fd = os.open(slot.job_dir() / 'tests.slot', os.O_RDWR)\n"
              "    print('FREE' if slot._try_lock(fd) else 'HELD'); raise SystemExit(0)\n"
              "raise SystemExit(4)")
    done = procs.run(["-c", script])
    assert done.returncode == 0 and done.stdout.strip() == "FREE", (done.stdout, done.stderr)


def test_a_malformed_wait_raises_value_error_naming_the_variable(procs: Procs) -> None:
    """Config errors are loud. Mutation: swallow the ``ValueError`` and wait unbounded, or raise one
    that does not name ``ORPHEUS_JOB_WAIT``."""
    script = ("from tools.jobs import slot\n"
              "try:\n    slot.acquire('tests')\n"
              "except ValueError as e:\n    print(e); raise SystemExit(0)\n"
              "raise SystemExit(4)")
    done = procs.run(["-c", script], procs.env(ORPHEUS_JOB_WAIT="abc"))
    assert done.returncode == 0 and "ORPHEUS_JOB_WAIT" in done.stdout, (done.stdout, done.stderr)


# --------------------------------------------------------------------------- several slots per kind
#
# The gates above run with ``ORPHEUS_JOB_LIMIT=1`` (``Procs.env``). The gates below pass their own limit,
# 3 (the count of the ``tests`` kind), and so exercise the real count. Handshakes are files and the
# ``status`` report; a sleep only bounds an absence.

THREE = "3"
THREE_HOLD_GATE = ME + "test_three_holders_of_tests_hold_at_once_and_a_fourth_takes_the_slot_one_frees"
WIDE_GATE = ME + "test_a_wide_job_waits_for_the_whole_kind_and_then_excludes_every_narrow_job"

BUSY_PROBE = ("from tools.jobs import slot\n"
              "try:\n    slot.acquire('{kind}', wait=0.5)\n"
              "except slot.SlotBusy:\n    raise SystemExit(0)\n"
              "raise SystemExit(4)")


def env3(procs: Procs, **extra: str) -> dict[str, str]:
    return procs.env(ORPHEUS_JOB_LIMIT=THREE, **extra)


def spawn_holder(procs: Procs, env: dict[str, str], kind: str = "tests"
                 ) -> tuple[subprocess.Popen[str], pathlib.Path, pathlib.Path]:
    """Like ``Procs.holder`` but returns at once: the child may still be waiting for its slots."""
    ready, go = procs.tmp / f"ready{procs.n + 1}", procs.tmp / f"go{procs.n + 1}"
    handle, _ = procs.popen(["-c", HOLDER, kind, str(ready), str(go)], env)
    return handle, ready, go


def is_busy(procs: Procs, env: dict[str, str], kind: str = "tests") -> bool:
    done = procs.run(["-c", BUSY_PROBE.format(kind=kind)], env)
    if done.returncode not in (0, 4):
        raise RuntimeError(done.stderr)
    return done.returncode == 0


@pytest.mark.rests_on(EXCLUSION)
def test_three_holders_of_tests_hold_at_once_and_a_fourth_takes_the_slot_one_frees(procs: Procs) -> None:
    """The count. Mutation: ``SLOTS = {"tests": 1, ...}`` (or ``_limit`` returning 1), so the second
    holder never acquires and ``procs.holder`` raises."""
    env = env3(procs)
    held = [procs.holder("tests", env) for _ in range(3)]
    report = procs.status(env)["tests"]
    assert report["slots"] == 3 and report["taken"] == 3, report
    assert sorted(h["pid"] for h in report["holders"]) == sorted(h[0].pid for h in held), report
    assert is_busy(procs, env), "a fourth job took a slot while three were held"
    log = procs.tmp / "log"
    procs.popen(["-c", WAITER, "tests", str(log), "D", "50"], env)
    assert not wait_for(lambda: lines(log) == ["D"], 1.0), "D acquired while three were held"
    held[1][2].write_text("go")
    assert wait_for(lambda: lines(log) == ["D"], BOUND), "D did not take the slot the middle holder freed"
    for _, _, go in held:
        go.write_text("go")


@pytest.mark.rests_on(EXCLUSION)
def test_the_build_kind_still_admits_one_holder_whatever_the_limit(procs: Procs) -> None:
    """``ORPHEUS_JOB_LIMIT`` only narrows. Mutation: ``_limit`` returns ``limit`` without the
    ``min(SLOTS[kind], ...)``, so a limit of 3 gives ``build`` three slots and the probe takes one."""
    env = env3(procs)
    procs.holder("build", env)
    assert is_busy(procs, env, "build"), "a second build job was admitted"
    assert procs.status(env)["build"]["taken"] == 1


@pytest.mark.rests_on(EXCLUSION, THREE_HOLD_GATE)
def test_a_wide_job_waits_for_the_whole_kind_and_then_excludes_every_narrow_job(procs: Procs) -> None:
    """Width ``all``. Mutation: ``_width`` returns 1 whatever is asked, so the wide job takes a free
    slot while the narrow holder holds (the 'still waiting' leg reddens)."""
    env = env3(procs)
    narrow, _, go_narrow = procs.holder("tests", env)
    wide, wide_ready, go_wide = spawn_holder(procs, env3(procs, ORPHEUS_JOB_WIDTH="all"))
    assert wait_for(lambda: any(w["pid"] == wide.pid for w in procs.status(env)["tests"]["waiters"]), BOUND)
    # over several polls of the waiter: a slot counted twice shows on its second poll
    assert not wait_for(wide_ready.exists, 1.5), "the wide job started while a narrow job held a slot"
    go_narrow.write_text("go")
    assert narrow.wait(timeout=BOUND) == 0
    assert wait_for(lambda: wide_ready.exists() or wide.poll() is not None, BOUND) and wide_ready.exists()
    assert is_busy(procs, env), "a narrow job took a slot while the wide job held the kind"
    report = procs.status(env)["tests"]
    assert report["taken"] == 3 and len(report["holders"]) == 1, report
    assert report["holders"][0]["pid"] == wide.pid and report["holders"][0]["width"] == 3, report
    go_wide.write_text("go")
    assert wide.wait(timeout=BOUND) == 0


WIDTH_SCRIPT = ("from tools.jobs import slot\n"
                "s = slot.acquire('tests'{arg})\n"
                "print(s.width); s.release()")
ERROR_SCRIPT = ("from tools.jobs import slot\n"
                "try:\n    slot.acquire('tests', wait=1)\n"
                "except ValueError as e:\n    print(e); raise SystemExit(0)\n"
                "raise SystemExit(4)")


@pytest.mark.rests_on(EXCLUSION)
@pytest.mark.parametrize("case", ["env_all", "argument", "bad_width", "zero_limit"])
def test_the_width_and_the_limit_are_read_and_a_malformed_value_names_its_variable(procs: Procs, case: str) -> None:
    """Configuration. Mutations, per case: ``env_all``, ``raw == "all"`` becomes ``raw == "none"`` (the
    child raises on the int conversion); ``argument``, ``acquire`` calls ``_width(None, ...)``;
    ``bad_width``, ``_number`` returns the default on ``ValueError``; ``zero_limit``, ``_limit`` drops
    its ``< 1`` refusal (limit 0 then gives an empty range and the width check raises a different message)."""
    if case == "env_all":
        done = procs.run(["-c", WIDTH_SCRIPT.format(arg="")], env3(procs, ORPHEUS_JOB_WIDTH="all"))
        assert done.returncode == 0 and done.stdout.strip() == "3", (done.stdout, done.stderr)
    elif case == "argument":
        done = procs.run(["-c", WIDTH_SCRIPT.format(arg=", width=3")], env3(procs))
        assert done.returncode == 0 and done.stdout.strip() == "3", (done.stdout, done.stderr)
    else:
        env = (env3(procs, ORPHEUS_JOB_WIDTH="abc") if case == "bad_width"
               else procs.env(ORPHEUS_JOB_LIMIT="0"))
        name = "ORPHEUS_JOB_WIDTH" if case == "bad_width" else "ORPHEUS_JOB_LIMIT"
        done = procs.run(["-c", ERROR_SCRIPT], env)
        assert done.returncode == 0 and name in done.stdout, (done.returncode, done.stdout, done.stderr)


@pytest.mark.rests_on(EXCLUSION, WIDE_GATE)
def test_a_wide_waiter_gives_its_partial_slots_back_to_a_smaller_priority_number(procs: Procs) -> None:
    """Give-back. A narrow holder holds slot 0; the wide waiter holds slots 1 and 2 (``taken == 3``,
    two holders); a priority-10 job then arrives and must acquire at once. Mutation: ``give_back()``
    in ``acquire`` becomes ``pass``, so the wide waiter keeps its slots and the priority-10 job never acquires."""
    env = env3(procs)
    narrow, _, go_narrow = procs.holder("tests", env)
    wide, wide_ready, go_wide = spawn_holder(procs, env3(procs, ORPHEUS_JOB_WIDTH="all"))

    def partial() -> bool:
        report = procs.status(env)["tests"]
        by_pid = {h["pid"]: h for h in report["holders"]}
        return (report["taken"] == 3 and set(by_pid) == {narrow.pid, wide.pid}
                and (by_pid[wide.pid]["held"], by_pid[wide.pid]["width"]) == (2, 3))

    assert wait_for(partial, BOUND), "the wide waiter never held the two free slots"
    assert not wide_ready.exists()
    log = procs.tmp / "log"
    procs.popen(["-c", WAITER, "tests", str(log), "N", "10"], env)
    assert wait_for(lambda: lines(log) == ["N"], 10.0), "the priority-10 job waited for the wide waiter"
    assert not wide_ready.exists(), "the wide waiter acquired while the narrow job still held a slot"
    go_narrow.write_text("go")
    assert wait_for(lambda: wide_ready.exists() or wide.poll() is not None, BOUND) and wide_ready.exists()
    go_wide.write_text("go")
    assert wide.wait(timeout=BOUND) == 0


@pytest.mark.rests_on(EXCLUSION, THREE_HOLD_GATE)
@pytest.mark.parametrize("unit", [1, 2])
def test_a_token_naming_the_holder_of_a_later_slot_skips(procs: Procs, unit: int) -> None:
    """The token reaches every slot. Mutation: ``_token_covers`` reads ``range(1)`` (slot 0 only), so
    the child of the slot-``unit`` holder takes a free slot and prints ``SLOT``."""
    env = env3(procs)
    holders = [procs.holder("tests", env) for _ in range(unit + 1)]
    script = ("from tools.jobs import slot\n"
              "r = slot.acquire('tests', wait=0.5)\n"
              "print('NONE' if r is None else 'SLOT')")
    done = procs.run(["-c", script], env3(procs, ORPHEUS_JOB_SLOT=f"tests:{holders[unit][0].pid}"))
    assert done.returncode == 0 and done.stdout.strip() == "NONE", (done.stdout, done.stderr)


@pytest.mark.rests_on(EXCLUSION, WIDE_GATE)
def test_releasing_a_wide_holder_removes_every_record_and_frees_every_slot(procs: Procs) -> None:
    """Release. Mutation: ``Slot.release`` loops over ``units[:1]``, so slots 1 and 2 stay locked with
    their records (the child exits 5 or 6)."""
    script = ("from tools.jobs import slot\n"
              "s = slot.acquire('tests', width=3)\n"
              "d = slot.job_dir()\n"
              "names = ['tests.holder.json', 'tests.1.holder.json', 'tests.2.holder.json']\n"
              "if s.width != 3 or not all((d / n).exists() for n in names): raise SystemExit(3)\n"
              "if slot.status()['tests']['taken'] != 3: raise SystemExit(4)\n"
              "s.release()\n"
              "if any((d / n).exists() for n in names): raise SystemExit(5)\n"
              "if slot.status()['tests']['taken'] != 0: raise SystemExit(6)\n"
              "again = slot.acquire('tests', width=3, wait=1)\n"
              "if again is None or again.width != 3: raise SystemExit(7)\n"
              "again.release(); print('OK')")
    done = procs.run(["-c", script], env3(procs))
    assert done.returncode == 0 and done.stdout.strip() == "OK", (done.returncode, done.stderr)


@pytest.mark.rests_on(EXCLUSION, WIDE_GATE)
def test_a_killed_wide_holder_frees_all_three_slots(procs: Procs) -> None:
    """Death. Mutation: ``_held_records`` reports every slot that has a lock file as held (drops the
    ``_try_lock`` probe), so ``status`` still shows ``taken == 3`` after the kill."""
    env = env3(procs)
    wide, _, _ = procs.holder("tests", env3(procs, ORPHEUS_JOB_WIDTH="all"))
    before = procs.status(env)["tests"]
    assert before["taken"] == 3 and before["holders"][0]["pid"] == wide.pid, "control: the wide holder is live"
    wide.send_signal(signal.SIGKILL)
    wide.wait(timeout=BOUND)
    assert (procs.jobdir / "tests.2.holder.json").exists(), "the kill must leave the records behind"
    after = procs.status(env)["tests"]
    assert after["taken"] == 0 and after["holders"] == [] and after["holder"] is None, after
    log = procs.tmp / "log"
    procs.popen(["-c", WAITER, "tests", str(log), "W", "50"], env3(procs, ORPHEUS_JOB_WIDTH="all"))
    assert wait_for(lambda: lines(log) == ["W"], BOUND), "a wide job could not take the kind after the kill"


@pytest.mark.rests_on(EXCLUSION, THREE_HOLD_GATE)
def test_the_cli_status_counts_the_taken_slots_and_names_each_holder(procs: Procs) -> None:
    """The CLI. Mutation: ``_status`` prints ``holders[:1]``, so one ``held by`` line is missing; or its
    header drops the count, so ``tests: 2 of 3 taken`` is absent."""
    env = env3(procs)
    free = procs.run(["-m", "tools.jobs", "status"], env)
    assert free.returncode == 0 and "tests: free" in free.stdout.splitlines(), free.stdout
    holders = [procs.holder("tests", env) for _ in range(2)]
    done = procs.run(["-m", "tools.jobs", "status"], env)
    out = done.stdout.splitlines()
    assert done.returncode == 0 and "tests: 2 of 3 taken" in out, done.stdout
    held = [x for x in out if "held by" in x]
    assert len(held) == 2 and all(any(f"pid {h[0].pid}" in x for x in held) for h in holders), done.stdout
    for _, _, go in holders:
        go.write_text("go")


@pytest.mark.rests_on(EXCLUSION)
def test_the_machines_count_is_three_tests_slots_with_no_limit_set(procs: Procs) -> None:
    """The shipped count. Mutation: ``SLOTS["tests"]`` becomes 1 or 4 (or ``_limit`` defaults to 1), so
    the second holder never acquires or the fourth job is admitted."""
    env = {k: v for k, v in procs.env().items() if k != "ORPHEUS_JOB_LIMIT"}
    for _ in range(3):
        procs.holder("tests", env)
    assert procs.status(env)["tests"]["taken"] == 3
    assert is_busy(procs, env), "a fourth job was admitted with no limit set"


@pytest.mark.rests_on(EXCLUSION, THREE_HOLD_GATE)
def test_a_waiter_that_sees_one_slot_does_not_stall_a_job_that_sees_three(procs: Procs) -> None:
    """Order is among the jobs that compete for a slot. Mutation: wait for every ticket ahead
    (``wanted`` becomes all the visible slots whenever a ticket is ahead), so C waits behind B while
    slots 1 and 2 are free."""
    one = procs.env()  # ORPHEUS_JOB_LIMIT=1
    procs.holder("tests", one)
    log = procs.tmp / "log"
    b, _ = procs.popen(["-c", WAITER, "tests", str(log), "B", "50"], one)
    assert wait_for(lambda: any(w["pid"] == b.pid for w in procs.status(one)["tests"]["waiters"]), BOUND)
    procs.popen(["-c", WAITER, "tests", str(log), "C", "50"], env3(procs))
    assert wait_for(lambda: lines(log) == ["C"], BOUND), "C waited behind a ticket that cannot use slots 1 and 2"


@pytest.mark.rests_on(EXCLUSION, WIDE_GATE)
def test_a_failed_record_write_of_a_wide_job_leaves_no_record_and_no_lock(procs: Procs) -> None:
    """The failure path gives back what it took. Mutation: drop ``give_back(held)`` from the
    exception path, so the record of slot 0 stays behind naming a process that holds nothing."""
    procs.jobdir.mkdir(parents=True, exist_ok=True)
    (procs.jobdir / "tests.1.holder.json").mkdir()
    script = ("import os\nfrom tools.jobs import slot\n"
              "try:\n    slot.acquire('tests', wait=2, width=3)\n"
              "except slot.JobDirError:\n"
              "    left = (slot.job_dir() / 'tests.holder.json').exists()\n"
              "    print('LEFT' if left else 'CLEAN', slot.status()['tests']['taken']); raise SystemExit(0)\n"
              "raise SystemExit(4)")
    done = procs.run(["-c", script], env3(procs))
    assert done.returncode == 0 and done.stdout.split() == ["CLEAN", "0"], (done.stdout, done.stderr)


@pytest.mark.rests_on(EXCLUSION, THREE_HOLD_GATE)
def test_a_token_reaches_a_later_slot_from_a_child_that_sees_one_slot(procs: Procs) -> None:
    """The token is checked against the machine's count, not the child's limit. Mutation:
    ``_token_covers`` reads ``range(_limit(kind))``, so a child with ``ORPHEUS_JOB_LIMIT=1`` of the
    slot-1 holder waits for slot 0 (``SlotBusy``, exit 3)."""
    env = env3(procs)
    holders = [procs.holder("tests", env) for _ in range(2)]
    script = ("from tools.jobs import slot\n"
              "try:\n    r = slot.acquire('tests', wait=0.5)\n"
              "except slot.SlotBusy:\n    raise SystemExit(3)\n"
              "print('NONE' if r is None else 'SLOT')")
    done = procs.run(["-c", script], procs.env(ORPHEUS_JOB_SLOT=f"tests:{holders[1][0].pid}"))
    assert done.returncode == 0 and done.stdout.strip() == "NONE", (done.returncode, done.stdout, done.stderr)
