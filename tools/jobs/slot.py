"""A machine-wide semaphore for heavy commands, held as a kernel file lock.

The rule "never two pytest sessions at once on this machine" was prose in
every brief, and prose is not enforcement: on 2026-12-04 about twenty shell
jobs launched by parallel agents ran at once and progress stopped. Here the
rule is ``fcntl.flock`` on one file per *kind* of job, taken by the job
itself when it starts (pytest in ``tests/conftest.py``, Sphinx in
``docs/conf.py``, anything else through ``python -m tools.jobs run``).

What the kernel guarantees, and what this module adds:

* **Mutual exclusion and release on death** are the kernel's: an exclusive
  ``flock`` is held by one open file description, and it is dropped when the
  last descriptor on it closes, which includes any death of the holder
  (``SIGKILL``, a harness timeout, a crash). No daemon holds state, so there
  is no state to go stale.
* **Order** is this module's: a waiter is a ticket file it holds a lock on,
  and a waiter takes the slot only when its ticket is the oldest live one
  (lower priority number first, then arrival). A ticket whose lock can be
  taken belongs to a dead process and is removed by whoever notices.
* **Nested sessions** are this module's: the holder puts ``kind:pid`` in
  ``ORPHEUS_JOB_SLOT``, child processes inherit it, and :func:`acquire`
  returns ``None`` for a kind the token names. A pytest session that
  launches a child pytest session therefore does not wait for itself.

The lock's descriptor is not inherited across ``exec`` (Python opens files
non-inheritable), so a ``subprocess`` child holds nothing and only the token
tells it to skip; a ``fork`` child shares the descriptor, so the slot stays
held while a forked worker outlives its parent.

Holes, stated: a checkout at a commit before this module carries no lock; a
``subprocess`` child that outlives a killed holder runs without the slot;
the token is an environment variable, so a process that sets it by hand
skips the lock (the ``job-guard`` hook refuses that spelling in a Bash
call).
"""
from __future__ import annotations

import errno
import fcntl
import json
import os
import sys
import time
from pathlib import Path
from typing import IO, Any

KINDS = ("tests", "build")
DIR_ENV = "ORPHEUS_JOB_DIR"
TOKEN_ENV = "ORPHEUS_JOB_SLOT"
WAIT_ENV = "ORPHEUS_JOB_WAIT"
PRIORITY_ENV = "ORPHEUS_JOB_PRIORITY"
DEFAULT_PRIORITY = 50
BUSY_EXIT = 75
PREFIX = "job-slot:"
_HEARTBEAT = 60.0

Record = dict[str, Any]


class JobDirError(OSError):
    """The lock directory cannot be created or written; never swallowed."""


class SlotBusy(Exception):
    """A bounded wait passed with the slot still taken."""

    def __init__(self, message: str, holder: Record | None) -> None:
        super().__init__(message)
        self.holder = holder


def job_dir() -> Path:
    """The lock directory: ``$ORPHEUS_JOB_DIR``, else ``~/.cache/orpheus-jobs``."""
    raw = os.environ.get(DIR_ENV)
    path = Path(raw) if raw else Path.home() / ".cache" / "orpheus-jobs"
    try:
        path.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise JobDirError(exc.errno or errno.EACCES,
                          f"{PREFIX} the lock directory {path} cannot be created ({exc}); "
                          f"set {DIR_ENV} to a writable directory") from exc
    if not os.access(path, os.W_OK | os.X_OK):
        raise JobDirError(errno.EACCES,
                          f"{PREFIX} the lock directory {path} is not writable; "
                          f"set {DIR_ENV} to a writable directory")
    return path


# --- the token ---------------------------------------------------------------

def _token_entries() -> list[str]:
    return [e for e in os.environ.get(TOKEN_ENV, "").split(",") if e]


def _token_names(kind: str) -> bool:
    return any(e.split(":", 1)[0] == kind for e in _token_entries())


def _token_set(entries: list[str]) -> None:
    if entries:
        os.environ[TOKEN_ENV] = ",".join(entries)
    else:
        os.environ.pop(TOKEN_ENV, None)


# --- locks -------------------------------------------------------------------

def _try_lock(fd: int) -> bool:
    try:
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError as exc:
        if exc.errno in (errno.EWOULDBLOCK, errno.EAGAIN, errno.EACCES):
            return False
        raise
    return True


def _read(path: Path) -> Record | None:
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError):
        return None


def _write_atomic(path: Path, record: Record) -> None:
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(record))
    os.replace(tmp, path)


def _live_tickets(queue: Path, *, stop_at: str | None = None) -> list[str]:
    """Names of live tickets in service order, removing the dead ones met.

    With ``stop_at``, the scan ends at that name and returns only what is
    ahead of it; the caller's own ticket is never opened, because a second
    descriptor on a file this process already locks would conflict with it.
    """
    try:
        names = sorted(n for n in os.listdir(queue) if not n.startswith("."))
    except FileNotFoundError:
        return []
    live: list[str] = []
    for name in names:
        if name == stop_at:
            break
        try:
            fd = os.open(queue / name, os.O_RDWR)
        except FileNotFoundError:
            continue
        try:
            if _try_lock(fd):
                try:
                    os.unlink(queue / name)
                except FileNotFoundError:
                    pass
            else:
                live.append(name)
        finally:
            os.close(fd)
    return live


class _Ticket:
    """A waiter's place in the queue: a file this process holds a lock on."""

    def __init__(self, queue: Path, priority: int, record: Record) -> None:
        queue.mkdir(exist_ok=True)
        pid = os.getpid()
        self.name = f"{priority:03d}-{time.time_ns():020d}-{pid}.json"
        self.path = queue / self.name
        # Locked under a hidden name and then renamed, so no scan can meet
        # the ticket unlocked and remove it as a dead one.
        hidden = queue / f".{self.name}"
        self._fd = os.open(hidden, os.O_RDWR | os.O_CREAT | os.O_EXCL, 0o644)
        os.write(self._fd, json.dumps(record).encode())
        fcntl.flock(self._fd, fcntl.LOCK_EX)
        os.rename(hidden, self.path)

    def close(self) -> None:
        try:
            os.unlink(self.path)
        except FileNotFoundError:
            pass
        os.close(self._fd)


def _held_line(kind: str, directory: Path, ahead: int) -> tuple[str, Record | None]:
    holder = _read(directory / f"{kind}.holder.json")
    behind = f"; {ahead} waiter(s) ahead" if ahead else ""
    if holder is None:
        return f"the {kind} slot is taken (holder not recorded){behind}", None
    elapsed = max(0.0, time.time() - float(holder.get("since", time.time())))
    return (f"the {kind} slot is held by pid {holder.get('pid')} for {elapsed:.0f} s, "
            f"tree {holder.get('tree')}, command: {holder.get('command')}{behind}"), holder


class Slot:
    """A held slot; release it, or let the process end."""

    def __init__(self, kind: str, directory: Path, lock: IO[str], record: Record) -> None:
        self.kind, self.record = kind, record
        self._directory, self._lock = directory, lock

    def release(self) -> None:
        if self._lock.closed:
            return
        entry = f"{self.kind}:{self.record['pid']}"
        if os.getpid() == self.record["pid"]:
            holder_path = self._directory / f"{self.kind}.holder.json"
            current = _read(holder_path)
            if current is not None and current.get("pid") == self.record["pid"]:
                try:
                    os.unlink(holder_path)
                except FileNotFoundError:
                    pass
            _token_set([e for e in _token_entries() if e != entry])
            fcntl.flock(self._lock, fcntl.LOCK_UN)
        self._lock.close()

    def __enter__(self) -> "Slot":
        return self

    def __exit__(self, *_exc: object) -> None:
        self.release()


def acquire(kind: str, *, command: str | None = None, tree: str | None = None,
            wait: float | None = None, priority: int | None = None,
            stream: IO[str] | None = None, poll: float = 0.2) -> Slot | None:
    """Hold the slot of ``kind``; ``None`` when an ancestor already holds it.

    Blocks, in arrival order within a priority, until the slot is this
    process's. While it waits it writes ``job-slot:`` lines, flushed at
    once, to ``stream`` (the real stderr by default): one when the wait
    starts and one a minute. ``wait`` (seconds, else ``$ORPHEUS_JOB_WAIT``,
    else unbounded) bounds the wait and raises :class:`SlotBusy`.
    """
    if kind not in KINDS:
        raise ValueError(f"unknown job kind {kind!r}; the kinds are {KINDS}")
    if _token_names(kind):
        return None
    directory = job_dir()
    if wait is None and os.environ.get(WAIT_ENV):
        wait = float(os.environ[WAIT_ENV])
    if priority is None:
        priority = int(os.environ.get(PRIORITY_ENV) or DEFAULT_PRIORITY)
    priority = min(999, max(0, priority))
    out = stream if stream is not None else sys.__stderr__
    record: Record = {"pid": os.getpid(), "tree": tree or os.getcwd(),
                      "command": command or " ".join(sys.argv), "since": time.time()}
    try:
        lock = open(directory / f"{kind}.slot", "a+")
        ticket = _Ticket(directory / f"{kind}.queue", priority, record)
    except OSError as exc:
        raise JobDirError(exc.errno or errno.EACCES,
                          f"{PREFIX} cannot write in the lock directory {directory} ({exc})") from exc
    started = time.monotonic()
    announced: float | None = None
    try:
        while True:
            ahead = _live_tickets(ticket.path.parent, stop_at=ticket.name)
            if not ahead and _try_lock(lock.fileno()):
                break
            now = time.monotonic()
            text, holder = _held_line(kind, directory, len(ahead))
            if wait is not None and now - started >= wait:
                raise SlotBusy(f"{PREFIX} gave up after {now - started:.1f} s: {text}", holder)
            # A holder writes its record just after it takes the lock; the first
            # line waits up to a second for that record, so it can name the holder.
            unnamed = holder is None and not ahead and now - started < 1.0
            if (announced is None and not unnamed) or (
                    announced is not None and now - announced >= _HEARTBEAT):
                if out is not None:
                    out.write(f"{PREFIX} waiting ({now - started:.0f} s so far): {text}\n")
                    out.flush()
                announced = now
            time.sleep(poll)
    except BaseException:
        lock.close()
        raise
    finally:
        ticket.close()
    record["since"] = time.time()
    _write_atomic(directory / f"{kind}.holder.json", record)
    _token_set(_token_entries() + [f"{kind}:{record['pid']}"])
    return Slot(kind, directory, lock, record)


def status() -> dict[str, dict[str, Any]]:
    """Per kind, the holder's record (or ``None``) and the waiters in service order.

    A holder record whose slot lock can be taken is stale (its process is
    dead) and is reported as ``None``.
    """
    directory = job_dir()
    report: dict[str, dict[str, Any]] = {}
    for kind in KINDS:
        holder: Record | None = None
        try:
            fd = os.open(directory / f"{kind}.slot", os.O_RDWR)
        except FileNotFoundError:
            fd = None
        if fd is not None:
            try:
                if _try_lock(fd):
                    fcntl.flock(fd, fcntl.LOCK_UN)
                else:
                    holder = _read(directory / f"{kind}.holder.json") or {}
            finally:
                os.close(fd)
        queue = directory / f"{kind}.queue"
        waiters = [w for w in (_read(queue / n) for n in _live_tickets(queue)) if w is not None]
        report[kind] = {"holder": holder, "waiters": waiters}
    return report
