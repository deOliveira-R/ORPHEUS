"""A machine-wide semaphore for heavy commands, held as kernel file locks.

The rule "never two pytest sessions at once on this machine" was prose in
every brief, and prose is not enforcement: on 2026-12-04 about twenty shell
jobs launched by parallel agents ran at once and progress stopped. Here the
rule is ``fcntl.flock`` on the slot files of a *kind* of job, taken by the
job itself when it starts (pytest in ``tests/conftest.py``, Sphinx in
``docs/conf.py``, anything else through ``python -m tools.jobs run``).

A kind has :data:`SLOTS` slots, one lock file each: three for ``tests``
(``[R]`` the user, 2026-12-05; 10 cores, 8 of them fast), one for ``build``.
A job holds one slot, or ``width`` of them: ``ORPHEUS_JOB_WIDTH=all`` gives
a run every slot it sees, for a run whose timing must not be shared.
``ORPHEUS_JOB_LIMIT=n`` makes a process see only the first ``n`` slots of
every kind; it can only narrow, so it cannot admit a job the machine's
count refuses. Slot 0 keeps the file names of the one-slot code
(``<kind>.slot``, ``<kind>.holder.json``); slot ``i`` is ``<kind>.<i>.slot``.

What the kernel guarantees, and what this module adds:

* **Mutual exclusion and release on death** are the kernel's: an exclusive
  ``flock`` is held by one open file description, and it is dropped when the
  last descriptor on it closes, which includes any death of the holder
  (``SIGKILL``, a harness timeout, a crash). No daemon holds state, so there
  is no state to go stale.
* **Order** is this module's: a waiter is a ticket file it holds a lock on,
  naming the slots it sees, and a waiter takes a slot only when no live
  ticket ahead of it (lower priority number first, then arrival) can use
  that slot. A ticket whose lock can be taken belongs to a dead process and
  is removed by whoever notices.
* **Nested sessions** are this module's: the holder puts ``kind:pid`` in
  ``ORPHEUS_JOB_SLOT``, child processes inherit it, and :func:`acquire`
  returns ``None`` for a kind the token names, provided the slot is held
  now and its holder's record carries the pid the token names. A pytest
  session that launches a child pytest session therefore does not wait for
  itself, and a token that outlived its holder skips nothing.

The lock's descriptor is not inherited across ``exec`` (Python opens files
non-inheritable), so a ``subprocess`` child holds nothing and only the token
tells it to skip. A ``fork`` child shares the descriptor: the slot stays
held while a forked worker outlives a parent that died, a ``release`` called
in the child is ignored, and an explicit ``release`` by the parent frees the
slot under a child that is still running.

Holes, stated:

* A checkout at a commit before this module carries no lock, and neither
  does a pytest session that loads no ``tests/conftest.py``
  (``--noconftest``, a ``--confcutdir`` below ``tests/``).
* A child of the holder that outlives it runs without the slot, whether the
  holder was killed or released.
* A process that sets ``ORPHEUS_JOB_DIR`` uses a private lock directory, and
  one that sets a live holder's token skips the lock; the ``job-guard`` hook
  refuses both spellings in a Bash call.
* A waiter that is stopped (``SIGSTOP``) keeps its place and any slot a
  wide job already took, so the waiters behind it wait while :func:`status`
  shows a slot free.
* Deleting a slot's lock file while it is held lets a second process take a
  new file of that name.
* Deleting a slot's holder record while it is held makes the holder's own
  child wait for its ancestor: the token is checked against that record.
* A process running the one-slot code (a checkout between ``144327699`` and
  ``1e3b9a0e9``) uses slot 0 only, waits behind every ticket ahead of it,
  and its child waits for slot 0 when its parent holds another slot.
* A waiter killed while it creates its ticket leaves a hidden file in the
  queue directory; nothing reads it.
* :func:`status` takes the slot lock for an instant to see whether it is
  held, so an ``acquire`` with ``wait=0`` at that instant reads busy.
"""
from __future__ import annotations

import errno
import fcntl
import json
import os
import sys
import time
from pathlib import Path
from collections.abc import Iterable, Sequence
from typing import IO, Any

#: How many jobs of each kind run at once on this machine.
SLOTS = {"tests": 3, "build": 1}
KINDS = tuple(SLOTS)
LIMIT_ENV = "ORPHEUS_JOB_LIMIT"
WIDTH_ENV = "ORPHEUS_JOB_WIDTH"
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


def _token_covers(kind: str, directory: Path) -> bool:
    """Whether an ancestor named by the token holds a slot of ``kind`` now."""
    pids = {e.split(":", 1)[1] for e in _token_entries()
            if ":" in e and e.split(":", 1)[0] == kind}
    if not pids:
        return False
    # Each record is read after its lock is seen held: a holder that took the slot between
    # the two steps has written its own pid, which the token does not name.
    return any(str(r.get("pid")) in pids for r in _held_records(kind, directory, range(SLOTS[kind])))


def _number(name: str, convert: type, default: Any) -> Any:
    raw = os.environ.get(name)
    if not raw:
        return default
    try:
        return convert(raw)
    except ValueError:
        raise ValueError(f"{PREFIX} ${name} must be {convert.__name__}, got {raw!r}") from None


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


def _unit_paths(directory: Path, kind: str, unit: int) -> tuple[Path, Path]:
    """The lock file and the holder's record of one slot; slot 0 keeps the one-slot names."""
    stem = kind if unit == 0 else f"{kind}.{unit}"
    return directory / f"{stem}.slot", directory / f"{stem}.holder.json"


def _held_records(kind: str, directory: Path, units: Iterable[int]) -> list[Record]:
    """The record of every slot among ``units`` whose lock is held now (``{}`` when unrecorded)."""
    held: list[Record] = []
    for unit in units:
        lock_path, record_path = _unit_paths(directory, kind, unit)
        try:
            fd = os.open(lock_path, os.O_RDWR)
        except FileNotFoundError:
            continue
        try:
            if _try_lock(fd):
                fcntl.flock(fd, fcntl.LOCK_UN)
                continue
        finally:
            os.close(fd)
        held.append(_read(record_path) or {})
    return held


def _holders(records: list[Record]) -> list[Record]:
    """The recorded holders, one per process, each with ``held``: how many slots it has now.

    A wide job records itself on every slot it takes, so ``held`` below its
    ``width`` marks a job that is still waiting for the rest of the kind.
    """
    seen: dict[Any, Record] = {}
    for record in records:
        if record:
            entry = seen.setdefault(record.get("pid"), {**record, "held": 0})
            entry["held"] += 1
    return list(seen.values())


def _describe(record: Record) -> str:
    elapsed = max(0.0, time.time() - float(record.get("since", time.time())))
    return (f"pid {record.get('pid')} for {elapsed:.0f} s, "
            f"tree {record.get('tree')}, command: {record.get('command')}")


def _held_line(kind: str, directory: Path, ahead: int, units: Sequence[int]) -> tuple[str, Record | None]:
    records = _held_records(kind, directory, units)
    holders = _holders(records)
    behind = f"; {ahead} waiter(s) ahead" if ahead else ""
    names = "; by ".join(map(_describe, holders)) if holders else "a holder not recorded"
    if len(units) == 1:
        text = f"the {kind} slot is held by {names}" if records else f"the {kind} slot is free"
    else:
        text = f"{len(records)} of {len(units)} {kind} slots are taken" + (f", by {names}" if records else "")
    return text + behind, holders[0] if holders else None


class Slot:
    """One or more held slots of a kind; release them, or let the process end."""

    def __init__(self, kind: str, record: Record, units: list[tuple[Path, IO[str]]]) -> None:
        self.kind, self.record = kind, record
        self._units = units

    @property
    def width(self) -> int:
        return len(self._units)

    def release(self) -> None:
        if not self._units:
            return
        units, self._units = self._units, []
        mine = os.getpid() == self.record["pid"]
        if mine:
            entry = f"{self.kind}:{self.record['pid']}"
            _token_set([e for e in _token_entries() if e != entry])
        for record_path, lock in units:
            if mine:
                _forget(record_path, self.record["pid"])
                fcntl.flock(lock, fcntl.LOCK_UN)
            lock.close()

    def __enter__(self) -> "Slot":
        return self

    def __exit__(self, *_exc: object) -> None:
        self.release()


def _forget(record_path: Path, pid: int) -> None:
    current = _read(record_path)
    if current is not None and current.get("pid") == pid:
        try:
            os.unlink(record_path)
        except FileNotFoundError:
            pass


def _limit(kind: str) -> int:
    limit = _number(LIMIT_ENV, int, SLOTS[kind])
    if limit < 1:
        raise ValueError(f"{PREFIX} ${LIMIT_ENV} must be at least 1, got {limit}")
    return min(SLOTS[kind], limit)


def _width(requested: int | None, visible: int) -> int:
    if requested is None:
        raw = os.environ.get(WIDTH_ENV)
        requested = visible if raw == "all" else _number(WIDTH_ENV, int, 1)
    if requested < 1:
        raise ValueError(f"{PREFIX} the width must be at least 1, got {requested}")
    return min(visible, requested)


def acquire(kind: str, *, command: str | None = None, tree: str | None = None,
            wait: float | None = None, priority: int | None = None, width: int | None = None,
            stream: IO[str] | None = None, poll: float = 0.2) -> Slot | None:
    """Hold ``width`` slots of ``kind``; ``None`` when a live ancestor already holds one.

    Blocks until the slots are this process's. A waiter takes a slot only
    when no ticket ahead of it (smaller priority number, then arrival) can
    use that slot, so the order is first come, first served among the jobs
    that compete for a slot, and a job that sees fewer slots does not stall
    the ones behind it. While it waits it writes ``job-slot:`` lines,
    flushed at once, to ``stream`` (the real stderr by default): one when
    the wait starts and one a minute. ``wait`` (seconds, else
    ``$ORPHEUS_JOB_WAIT``, else unbounded) bounds the wait and raises
    :class:`SlotBusy`. ``width`` (else ``$ORPHEUS_JOB_WIDTH``, a number or
    ``all``, else 1) is how many of the slots it sees the job holds; a wide
    job keeps the slots it has while it waits for the rest, and gives back
    any slot a ticket that arrives ahead of it can use.
    """
    if kind not in KINDS:
        raise ValueError(f"unknown job kind {kind!r}; the kinds are {KINDS}")
    directory = job_dir()
    if _token_covers(kind, directory):
        return None
    if wait is None:
        wait = _number(WAIT_ENV, float, None)
    if priority is None:
        priority = _number(PRIORITY_ENV, int, DEFAULT_PRIORITY)
    priority = min(999, max(0, priority))
    visible = range(_limit(kind))
    width = _width(width, len(visible))
    out = stream if stream is not None else sys.__stderr__
    record: Record = {"pid": os.getpid(), "tree": tree or os.getcwd(),
                      "command": command or " ".join(sys.argv), "since": time.time(),
                      "width": width, "units": list(visible)}
    locks: dict[int, IO[str]] = {}
    held: list[int] = []

    def give_back(units: Iterable[int]) -> None:
        for unit in list(units):
            try:
                _forget(_unit_paths(directory, kind, unit)[1], record["pid"])
            except OSError:
                pass
            fcntl.flock(locks[unit], fcntl.LOCK_UN)
            held.remove(unit)

    def refuse(exc: OSError) -> JobDirError:
        return JobDirError(exc.errno or errno.EACCES,
                           f"{PREFIX} cannot write in the lock directory {directory} ({exc})")

    try:
        for unit in visible:
            locks[unit] = open(_unit_paths(directory, kind, unit)[0], "a+")
        ticket = _Ticket(directory / f"{kind}.queue", priority, record)
    except OSError as exc:
        for lock in locks.values():
            lock.close()
        raise refuse(exc) from exc
    queue = ticket.path.parent
    started = time.monotonic()
    announced: float | None = None
    try:
        while True:
            ahead = _live_tickets(queue, stop_at=ticket.name)
            # The slots a ticket ahead can use; a ticket of the one-slot code names none and uses slot 0.
            wanted = {unit for name in ahead for unit in (_read(queue / name) or {"units": []}).get("units", [0])}
            give_back(unit for unit in held if unit in wanted)
            for unit in visible:
                if (len(held) < width and unit not in held and unit not in wanted
                        and _try_lock(locks[unit].fileno())):
                    held.append(unit)
                    record["since"] = time.time()
                    try:
                        _write_atomic(_unit_paths(directory, kind, unit)[1], record)
                    except OSError as exc:
                        raise refuse(exc) from exc
            if len(held) == width:
                break
            now = time.monotonic()
            text, holder = _held_line(kind, directory, len(ahead), visible)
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
        give_back(held)
        for lock in locks.values():
            lock.close()
        raise
    finally:
        ticket.close()
    for unit in visible:
        if unit not in held:
            locks[unit].close()
    _token_set(_token_entries() + [f"{kind}:{record['pid']}"])
    return Slot(kind, record, [(_unit_paths(directory, kind, unit)[1], locks[unit]) for unit in held])


def status() -> dict[str, dict[str, Any]]:
    """Per kind: the slot count, the holders' records and the waiters in service order.

    ``holder`` is the first holder or ``None`` (``{}`` for a held slot with no
    record). A record whose slot lock can be taken is stale (its process is
    dead) and is not reported.
    """
    directory = job_dir()
    report: dict[str, dict[str, Any]] = {}
    for kind in KINDS:
        records = _held_records(kind, directory, range(SLOTS[kind]))
        holders = _holders(records)
        queue = directory / f"{kind}.queue"
        waiters = [w for w in (_read(queue / n) for n in _live_tickets(queue)) if w is not None]
        report[kind] = {"slots": SLOTS[kind], "taken": len(records), "holders": holders,
                        "holder": holders[0] if holders else ({} if records else None), "waiters": waiters}
    return report
