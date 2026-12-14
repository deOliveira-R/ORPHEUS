"""``python -m tools.jobs``: read the job slots, or run a command while holding one.

``status`` prints, per kind, the holder and the waiters in service order.
``run [--kind build] -- <command...>`` takes the slot, runs the command and
exits with its code; a bounded wait that passes (``ORPHEUS_JOB_WAIT``) exits
75 with a ``job-slot:`` line and does not run the command.
``gate --workers N --out DIR [-m EXPR] [targets...]`` runs the gate tree as N concurrent serial pytest
sessions under one wide ``tests`` hold (``--slots one`` holds one; ``--shard K/N`` runs one balanced
shard of the files); ``gate merge DIR... --out DIR`` joins the shards' directories into one verdict
(``tools/jobs/gate.py``, #799).
"""
from __future__ import annotations

import argparse
import signal
import subprocess
import sys
import time

from tools.jobs import slot


def _line(record: slot.Record, now: float) -> str:
    return (f"pid {record.get('pid')}, {now - float(record.get('since', now)):.0f} s, "
            f"tree {record.get('tree')}, command: {record.get('command')}")


def _status() -> int:
    now = time.time()
    for kind, entry in slot.status().items():
        holders, waiters = entry["holders"], entry["waiters"]
        print(f"{kind}: {entry['taken']} of {entry['slots']} taken" if entry["taken"] else f"{kind}: free")
        for holder in holders:
            wide = ""
            if holder.get("width", 1) > 1:
                rest = "" if holder["held"] == holder["width"] else ", waiting for the rest"
                wide = f" ({holder['held']} of {holder['width']} slots{rest})"
            print(f"  held by {_line(holder, now)}{wide}")
        for place, waiter in enumerate(waiters, start=1):
            print(f"  waiting {place}: " + _line(waiter, now))
    return 0


def _run(kind: str, command: list[str]) -> int:
    try:
        held = slot.acquire(kind, command=" ".join(command))
    except slot.SlotBusy as busy:
        print(busy, file=sys.stderr, flush=True)
        return slot.BUSY_EXIT
    try:
        child = subprocess.Popen(command)
        # A stop sent to this wrapper stops the command, so the slot is never
        # released under a command that is still running.
        for signum in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP):
            signal.signal(signum, lambda received, _frame: child.send_signal(received))
        return child.wait()
    finally:
        if held is not None:
            held.release()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python -m tools.jobs", description=__doc__)
    verbs = parser.add_subparsers(dest="verb", required=True)
    verbs.add_parser("status", help="print the holder and the waiters of each slot")
    run = verbs.add_parser("run", help="run a command while holding a slot")
    run.add_argument("--kind", choices=slot.KINDS, default="build")
    run.add_argument("command", nargs=argparse.REMAINDER, help="-- <command...>")
    verbs.add_parser("gate", help="run the gate tree as concurrent pytest sessions (see gate.py)", add_help=False)
    args, rest = parser.parse_known_args(argv)
    if args.verb == "gate":
        from tools.jobs import gate
        return gate.main(rest)
    if rest:
        parser.error(f"unrecognized arguments: {' '.join(rest)}")
    if args.verb == "status":
        return _status()
    command = args.command[1:] if args.command[:1] == ["--"] else args.command
    if not command:
        parser.error("run needs a command after `--`")
    return _run(args.kind, command)


if __name__ == "__main__":
    sys.exit(main())
