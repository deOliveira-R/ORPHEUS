r"""N12 (#794), G14's one new witness: the ``if __debug__:`` check of ``CoupledField.__post_init__`` that refuses duplicate summand labels.

Of the 10 ``if __debug__:`` blocks of ``orpheus/`` (6 files) this was one of 2 with no test that raises its message (the other, ``SNMethodSpace.__post_init__``, retires with the unit). The row reads two children,
one under the plain interpreter (the check runs: the duplicate-label field is refused with the check's own sentence, the distinct-label control is built) and one under ``-O`` (the check is stripped: the duplicate-label field
is built), so the check is read both ways and the witness cannot be a constant. A child is used because the canonical run is ``-O``.

Mutation (a copy of ``coupled_system.py`` with the block's ``raise`` removed): the plain child constructs and the row reds.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.foundation

ROOT = Path(__file__).resolve().parents[4]

CODE = r"""
import json, sys
import numpy as np
import orpheus
from orpheus.numerics.coupled_system import CoupledField

class _Member:
    def to_flat(self): return np.zeros(2)
    @classmethod
    def from_flat(cls, flat, template): return cls()
    def copy(self): return self

out = {"file": orpheus.__file__, "debug": bool(__debug__)}
for name, labels in (("duplicate", ("a", "a")), ("distinct", ("a", "b"))):
    try:
        CoupledField(systems=(_Member(), _Member()), summand_labels=labels)
        out[name] = "constructed"
    except ValueError as error:
        out[name] = "ValueError: " + str(error)
print(json.dumps(out))
"""


def _run(*flags: str) -> dict:
    env = {k: v for k, v in os.environ.items() if k != "PYTHONOPTIMIZE"}
    env["PYTHONPATH"] = os.pathsep.join([str(ROOT), *([env["PYTHONPATH"]] if env.get("PYTHONPATH") else [])])
    r = subprocess.run([sys.executable, *flags, "-c", CODE], env=env, cwd=ROOT, capture_output=True, text=True, timeout=180)
    if r.returncode != 0:
        pytest.fail(f"the child ({flags}) exited {r.returncode}: {r.stderr[-400:]}")
    out = json.loads(r.stdout.strip().splitlines()[-1])
    if Path(out["file"]).resolve() != (ROOT / "orpheus" / "__init__.py").resolve():
        pytest.fail(f"the child did not import this tree: {out['file']}")
    return out


def test_duplicate_summand_labels_are_refused_under_debug_and_built_under_O() -> None:
    """``CoupledField(systems=(f, f), summand_labels=("a", "a"))`` raises ``ValueError: CoupledField: summand_labels must be a tuple with one distinct label per system`` in a plain child and is built in an ``-O`` child;
    the distinct-label control is built in both."""
    plain, optimised = _run(), _run("-O")
    problems = []
    if not plain["debug"] or optimised["debug"]:
        problems.append(f"the children's interpreters are wrong: plain debug {plain['debug']}, -O debug {optimised['debug']}")
    if not plain["duplicate"].startswith("ValueError: CoupledField: summand_labels must be a tuple with one distinct label per system"):
        problems.append(f"the plain child on duplicate labels: {plain['duplicate']}")
    if optimised["duplicate"] != "constructed":
        problems.append(f"the -O child on duplicate labels: {optimised['duplicate']}")
    if plain["distinct"] != "constructed" or optimised["distinct"] != "constructed":
        problems.append(f"the control (distinct labels): plain {plain['distinct']}, -O {optimised['distinct']}")
    if problems:
        pytest.fail("\n".join(problems))
