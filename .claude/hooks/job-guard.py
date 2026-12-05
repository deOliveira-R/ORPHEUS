#!/usr/bin/env python3
"""PreToolUse hook on Bash: the second line behind the job slot (``tools/jobs/slot.py``).

pytest and Sphinx take their slot themselves, so they need no hook. Two spellings are
refused here:

1. A bare ``pyright`` or ``nexus analyze`` at command position: they are heavy and carry no
   lock of their own, so they run through ``python -m tools.jobs run -- <command>``.
2. A command that sets ``ORPHEUS_JOB_SLOT``: the variable is the token a slot's holder hands
   to its children, and setting it by hand skips the lock.

Exit 2 blocks the call and hands the reason back to the agent; anything else lets it
through. A word counts as a command only at command position (line start, or after
; && || | $( ), optionally behind ``npx`` or a path, so a quoted mention is text and passes;
what follows ``tools.jobs run ... --`` on the same simple command is already queued.
The payload arrives on stdin as JSON (``tool_name``, ``tool_input.command``).
"""
import json
import re
import sys

AT_COMMAND = r"(?:^|[;&|(]|\n)\s*"
ENV_PREFIX = r"(?:[A-Za-z_][A-Za-z0-9_]*=\S*\s+)*"
HEAVY = (AT_COMMAND + ENV_PREFIX +
         r"(?:npx\s+(?:--?\S+\s+)*)?(?:\S*/)?(pyright(?=\s|$)|nexus\s+analyze(?=\s|$))")
SETS_TOKEN = r"(?:^|[\s;&|(])(?:export\s+)?ORPHEUS_JOB_SLOT="


def main() -> int:
    try:
        payload = json.load(sys.stdin)
    except Exception:
        return 0
    if payload.get("tool_name") != "Bash":
        return 0
    cmd = (payload.get("tool_input") or {}).get("command") or ""
    if re.search(SETS_TOKEN, cmd):
        print("job-guard: setting `ORPHEUS_JOB_SLOT` by hand is refused: it is the token a job "
              "slot's holder hands to its children, and setting it skips the lock. Run the "
              "command plainly; it waits for its slot (`python -m tools.jobs status` shows the "
              "queue).", file=sys.stderr)
        return 2
    m = re.search(HEAVY, cmd)
    if m:
        name = " ".join(m.group(1).split())
        print(f"job-guard: a bare `{name}` is refused: heavy commands share one slot per kind on "
              f"this machine. Run it as `python -m tools.jobs run -- <the same command>`, in the "
              "background when it may wait; `python -m tools.jobs status` shows the queue.",
              file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
