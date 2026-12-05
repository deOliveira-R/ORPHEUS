"""One red per arm of ``.claude/hooks/job-guard.py`` (instrument-doctrine X1), the hook behind
the job slot (``tools/jobs/slot.py``): a bare heavy command that carries no lock of its own, and
a hand-set slot token. The hook runs as the harness runs it: a subprocess reading the PreToolUse
payload on stdin, exit 2 to refuse. Each refused spelling stands beside the allowed spelling that
differs from it by one thing, so a hook that refuses everything, or nothing, reddens a row.
"""
from __future__ import annotations

import json
import pathlib
import subprocess
import sys

import pytest

pytestmark = pytest.mark.foundation

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
HOOK = REPO_ROOT / ".claude" / "hooks" / "job-guard.py"
SETTINGS = REPO_ROOT / ".claude" / "settings.json"


def run(command: str, tool: str = "Bash") -> tuple[int, str]:
    payload = {"tool_name": tool, "tool_input": {"command": command}}
    done = subprocess.run([sys.executable, str(HOOK)], input=json.dumps(payload),
                          capture_output=True, text=True, check=False, timeout=30)
    return done.returncode, done.stderr


REFUSED_HEAVY = [
    "pyright",
    "npx pyright --outputjson orpheus/",
    "cd /somewhere && npx pyright orpheus/",
    "FOO=1 npx --yes pyright",
    ".venv/bin/nexus analyze orpheus --project-root .",
    "ls; nexus analyze tests",
    "pyright;",
    "npx pyright|tail -3",
    "pyright>log",
    "nexus analyze; ls",
    "time npx pyright orpheus/",
    "timeout 600 pyright",
    "nice -n 5 npx pyright",
    "nohup pyright &",
    "env X=1 pyright",
    "echo x | xargs pyright",
    ".venv/bin/python -m pyright orpheus",
    "uv run pyright",
    "python -m tools.jobs status\nnpx pyright",
    "python -m tools.jobs run -- true; pyright orpheus",
    "python -m tools.jobs run -- cd /x && npx pyright",
    "echo tools.jobs run; pyright",
    "# tools.jobs run\npyright",
]

ALLOWED = [
    "python -m tools.jobs run -- npx pyright --outputjson orpheus/",
    ".venv/bin/python -m tools.jobs run -- .venv/bin/nexus analyze orpheus --project-root .",
    "grep -rn 'pyright' docs/",
    'echo "npx pyright"',
    ".venv/bin/nexus callers some.node",
    "cat pyrightconfig.json",
    ".venv/bin/python -O -m pytest tests/gates/tools/test_job_guard.py",
    "sphinx-build -W docs docs/_build/html",
    "env | grep ORPHEUS_JOB_SLOT",
    "cat <<'EOF' > notes.txt\nsome prose\npyright is a type checker\nORPHEUS_JOB_SLOT=1\nEOF",
    "python -m tools.jobs run -- bash -c 'cd x && pyright orpheus'",
    "git log --grep pyright",
    "python -m tools.jobs run -- npx pyright --outputjson orpheus/ > out.json",
    'python -m tools.jobs run -- bash -c "cd x; pyright orpheus"',
]

REFUSED_TOKEN = [
    "ORPHEUS_JOB_SLOT=tests:1 python -O -m pytest tests",
    "export ORPHEUS_JOB_SLOT=tests:1; python -O -m pytest tests",
    "cd /x && ORPHEUS_JOB_SLOT=build:7 sphinx-build docs out",
    "ORPHEUS_JOB_DIR=/tmp/x python -m pytest tests",
]


@pytest.mark.parametrize("command", REFUSED_HEAVY)
def test_a_bare_heavy_command_is_refused_and_told_the_queued_spelling(command: str) -> None:
    code, why = run(command)
    assert code == 2, command
    assert "tools.jobs run" in why and "job-guard" in why


@pytest.mark.parametrize("command", REFUSED_TOKEN)
def test_a_hand_set_slot_token_is_refused(command: str) -> None:
    code, why = run(command)
    assert code == 2, command
    variable = "ORPHEUS_JOB_DIR" if "ORPHEUS_JOB_DIR=" in command else "ORPHEUS_JOB_SLOT"
    assert f"`{variable}` by hand" in why and "skips the lock" in why, why


@pytest.mark.parametrize("command", ALLOWED)
def test_a_queued_or_light_or_self_locking_command_passes(command: str) -> None:
    assert run(command) == (0, ""), command


def test_another_tool_and_a_malformed_payload_pass() -> None:
    assert run("npx pyright", tool="Read")[0] == 0
    done = subprocess.run([sys.executable, str(HOOK)], input="not json", capture_output=True,
                          text=True, check=False, timeout=30)
    assert done.returncode == 0


def test_the_hook_is_registered_on_bash_calls() -> None:
    """The file refuses nothing unless the settings run it: the registration is the wire."""
    settings = json.loads(SETTINGS.read_text())
    commands = [hook["command"] for entry in settings["hooks"]["PreToolUse"]
                if entry["matcher"] == "Bash" for hook in entry["hooks"]]
    assert sum("job-guard.py" in c for c in commands) == 1, commands
