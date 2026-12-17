"""Pyright error ratchet — the #226 burn-down instrument.

The package carries a large pre-existing type-error surface
(ORPHEUS#226: 734 errors at filing). Reaching zero is a per-module
burn-down; until then the enforceable invariant is monotonicity:
**no change may increase any module's pyright error count.** This
module is the single source for both sides of that contract:

- ``collect_module_counts`` — run pyright, bucket errors by top-level
  ``orpheus`` subpackage (the burn-down axis from the issue).
- ``python -m tests._harness.pyright_ratchet --update`` — regenerate
  the checked-in baseline after an intentional improvement.
- ``tests/gates/test_pyright_ratchet.py`` — compare live counts against the
  baseline (both directions: increase = regression, decrease =
  baseline must be tightened so the ratchet stays taut).

The baseline records the pyright version it was measured with:
version drift can move counts without any code change, so the test
surfaces the recorded version in its failure message as a triage
hint (it does NOT skip on mismatch — a silent skip would un-ratchet
every machine with a newer pyright).

Faithful-analysis recipe: the run names its own configuration, this
checkout's ``pyproject.toml``, and its own interpreter, the one running
it. Left to search, pyright prefers a ``pyrightconfig.json`` in an
ANCESTOR directory, and a git worktree under ``.claude/worktrees/`` has
one, generated at the main root with ``**/.*`` excluded: every run from
a worktree then read 0 files and, against a baseline of 0 errors, passed.
A run that did not read every module of ``orpheus/`` is therefore refused,
whatever its count.
"""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
BASELINE_PATH = Path(__file__).with_name("pyright_baseline.json")
_ROOT_BUCKET = "(root)"
UPDATE_CMD = "python -m tests._harness.pyright_ratchet --update"


def find_pyright() -> str | None:
    """The host pyright (npm/homebrew per README setup), if any."""
    return shutil.which("pyright")


def collect_module_diagnostics(pyright: str) -> tuple[dict[str, list[str]], str]:
    """Run pyright over ``orpheus/`` and bucket its ERROR diagnostics by
    top-level subpackage, each rendered as ``path:line:col message``.
    Returns ``(diagnostics, pyright_version)``.

    Only diagnostics of severity ``error`` are kept — warnings are not
    ratcheted (they fluctuate with pyright releases far more than errors
    do). The rendered lines are what a regression prints: a count that
    moved names the errors behind it, so a red read on another machine
    (a CI runner with newer stubs) can be acted on without re-running
    pyright there.
    """
    proc = subprocess.run(
        [pyright, "--outputjson", "-p", str(REPO_ROOT / "pyproject.toml"), "--pythonpath", sys.executable, "orpheus/"],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        timeout=600,
    )
    # pyright exits 1 when it finds errors — that IS the expected
    # state during the burn-down; only refuse unparseable output.
    report = json.loads(proc.stdout)
    modules, read = sum(1 for _ in (REPO_ROOT / "orpheus").rglob("*.py")), report["summary"]["filesAnalyzed"]
    if read < modules:
        raise RuntimeError(f"pyright read {read} of the {modules} modules under {REPO_ROOT / 'orpheus'}: its count says nothing")

    diagnostics: dict[str, list[str]] = {}
    for diag in report["generalDiagnostics"]:
        if diag.get("severity") != "error":
            continue
        path = Path(diag["file"]).resolve()
        rel = path.relative_to(REPO_ROOT / "orpheus")
        bucket = rel.parts[0] if len(rel.parts) > 1 else _ROOT_BUCKET
        start = diag["range"]["start"]
        diagnostics.setdefault(bucket, []).append(
            f"{path.relative_to(REPO_ROOT)}:{start['line'] + 1}:{start['character'] + 1} "
            f"{diag['message'].splitlines()[0]}"
        )
    return dict(sorted(diagnostics.items())), report["version"]


def collect_module_counts(pyright: str) -> tuple[dict[str, int], str]:
    """The per-module ERROR counts, derived from
    :func:`collect_module_diagnostics` (one pyright run, one definition of
    what is counted). Returns ``(counts, pyright_version)``.
    """
    diagnostics, version = collect_module_diagnostics(pyright)
    return {m: len(lines) for m, lines in diagnostics.items()}, version


def read_baseline() -> tuple[dict[str, int], str]:
    """Returns ``(per-module counts, pyright version at measurement)``."""
    data = json.loads(BASELINE_PATH.read_text())
    return data["modules"], data["pyright_version"]


def write_baseline(counts: dict[str, int], version: str) -> None:
    BASELINE_PATH.write_text(json.dumps(
        {
            "_comment": (
                "Pyright error ratchet baseline (ORPHEUS#226). "
                "Counts must only go DOWN. Regenerate after an "
                f"intentional improvement with: {UPDATE_CMD}"
            ),
            "pyright_version": version,
            "total": sum(counts.values()),
            "modules": counts,
        },
        indent=2,
    ) + "\n")


def main(argv: list[str] | None = None) -> int:
    args = argv if argv is not None else sys.argv[1:]
    pyright = find_pyright()
    if pyright is None:
        print("pyright not found on PATH (npm install -g pyright)", file=sys.stderr)
        return 1
    counts, version = collect_module_counts(pyright)
    if "--update" in args:
        write_baseline(counts, version)
        print(f"baseline updated: {sum(counts.values())} errors "
              f"across {len(counts)} modules (pyright {version})")
        return 0
    print(json.dumps({"pyright_version": version, "modules": counts}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
