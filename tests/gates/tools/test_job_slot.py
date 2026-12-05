"""The machine-wide job slot (``tools/jobs``): one kernel file lock per kind, taken by pytest itself.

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
        drop = ("ORPHEUS_JOB_SLOT", "ORPHEUS_JOB_WAIT", "ORPHEUS_JOB_PRIORITY", "PYTEST_XDIST_WORKER")
        env = {k: v for k, v in os.environ.items() if k not in drop}
        env["ORPHEUS_JOB_DIR"] = str(self.jobdir)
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

    def holder(self, kind: str = "tests") -> tuple[subprocess.Popen[str], pathlib.Path, pathlib.Path]:
        """A child holding ``kind``; returns it once it has written its pid, with the release file's path."""
        ready, go = self.tmp / f"ready{self.n + 1}", self.tmp / f"go{self.n + 1}"
        handle, _ = self.popen(["-c", HOLDER, kind, str(ready), str(go)])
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
    """The token is per kind. Mutation: make ``acquire`` skip for any non-empty token (or ignore the
    token), so the ``build`` leg or the ``tests`` leg reddens."""
    a, _, _ = procs.holder("tests")
    token_env = procs.env(ORPHEUS_JOB_SLOT=f"tests:{a.pid + 1}")
    skip = procs.run(["-c", "from tools.jobs import slot\nprint(slot.acquire('tests'))"], token_env)
    assert skip.returncode == 0, skip.stderr
    assert skip.stdout.strip() == "None", "a token for 'tests' must return None at once"
    other = ("import os\nfrom tools.jobs import slot\n"
             "s = slot.acquire('build', wait=10)\n"
             "if s is None: raise SystemExit(3)\n"
             "print(os.environ['ORPHEUS_JOB_SLOT'])\ns.release()")
    done = procs.run(["-c", other], token_env)
    assert done.returncode == 0, "with only a tests token, acquire('build') must take the real build slot"
    entries = done.stdout.strip().split(",")
    assert f"tests:{a.pid + 1}" in entries and any(e.startswith("build:") for e in entries)
    both = procs.env(ORPHEUS_JOB_SLOT="tests:1,build:2")
    two = ("from tools.jobs import slot\n"
           "print(slot.acquire('tests'), slot.acquire('build'))")
    assert procs.run(["-c", two], both).stdout.strip() == "None None"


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
    procs.holder()
    marker = procs.tmp / "ran"
    cmd = [sys.executable, "-c", f"open({str(marker)!r}, 'w').write('x')"]
    done = procs.run(["-m", "tools.jobs", "run", "--kind", "tests", "--", *cmd],
                     procs.env(ORPHEUS_JOB_WAIT="0.5"))
    assert done.returncode == 75, (done.returncode, done.stdout, done.stderr)
    assert any(x.startswith("job-slot:") for x in (done.stdout + done.stderr).splitlines())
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
    a = procs.run(pytest_args("--collect-only"))
    assert a.returncode == 0, (a.stdout, a.stderr)
    # b: the bounded wait ends the session: exit 75, a job-slot line, no verdict
    b = procs.run(pytest_args(), procs.env(ORPHEUS_JOB_WAIT="1"))
    out = b.stdout + b.stderr
    assert b.returncode == 75, (b.returncode, out[-600:])
    assert any(x.startswith("job-slot:") for x in out.splitlines()), out[-600:]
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
