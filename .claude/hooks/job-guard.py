#!/usr/bin/env python3
"""PreToolUse hook on Bash: the second line behind the job slot (``tools/jobs/slot.py``).

pytest and Sphinx take their slot themselves, so they need no hook. Two spellings are
refused here:

1. A bare ``pyright`` or ``nexus analyze`` at command position: they are heavy and carry no
   lock of their own, so they run through ``python -m tools.jobs run -- <command>``.
2. A command that sets ``ORPHEUS_JOB_SLOT`` or ``ORPHEUS_JOB_DIR``: the first is the token a
   slot's holder hands to its children, the second names the lock directory, and setting
   either by hand skips the machine's lock.

Exit 2 blocks the call and hands the reason back to the agent; anything else lets it
through. A word counts as a command only at command position (line start, or after
; && || | $( ), optionally behind a launcher (``npx``, ``time``, ``timeout N``, ``nice``,
``nohup``, ``env``, ``xargs``, ``uv run``, ``python -m``) or a path, so a quoted mention is
text and passes. The body of a heredoc is text and is not read. The simple command that
``tools.jobs run`` starts is queued, up to its first unquoted ``;``, ``|``, ``&`` or line end;
what follows that separator is read again.
The payload arrives on stdin as JSON (``tool_name``, ``tool_input.command``).
"""
import json
import re
import sys

AT_COMMAND = r"(?:^|[;&|(]|\n)\s*"
ENV_PREFIX = r"(?:[A-Za-z_][A-Za-z0-9_]*=\S*\s+)*"
LAUNCHER = (r"(?:(?:npx|time|nice|nohup|env|xargs|timeout\s+\S+|uv\s+run|\S*python[0-9.]*\s+-m)"
            r"\s+(?:(?:--?\S+|\d+)\s+)*" + ENV_PREFIX + r")*")
END = r"(?=[\s;|&)<>]|$)"
HEAVY = (AT_COMMAND + ENV_PREFIX + LAUNCHER +
         r"(?:\S*/)?(pyright" + END + r"|nexus\s+analyze" + END + r")")
SETS_LOCK = r"(?:^|[\s;&|(])(?:export\s+)?(ORPHEUS_JOB_SLOT|ORPHEUS_JOB_DIR)="
HEREDOC = r"<<-?\s*(['\"]?)(\w+)\1[^\n]*\n.*?\n\s*\2[ \t]*(?=\n|$)"
QUEUED = r"tools\.jobs\s+run\b(?:[^\n;|&'\"]|'[^']*'|\"[^\"]*\")*"


def main() -> int:
    try:
        payload = json.load(sys.stdin)
    except Exception:
        return 0
    if payload.get("tool_name") != "Bash":
        return 0
    cmd = (payload.get("tool_input") or {}).get("command") or ""
    cmd = re.sub(HEREDOC, "\n", cmd, flags=re.DOTALL)
    m = re.search(SETS_LOCK, cmd)
    if m:
        print(f"job-guard: setting `{m.group(1)}` by hand is refused: `ORPHEUS_JOB_SLOT` is the "
              "token a job slot's holder hands to its children and `ORPHEUS_JOB_DIR` names the "
              "lock directory, so setting either skips the lock. Run the command plainly; it "
              "waits for its slot (`python -m tools.jobs status` shows the queue).",
              file=sys.stderr)
        return 2
    m = re.search(HEAVY, re.sub(QUEUED, " ", cmd))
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
