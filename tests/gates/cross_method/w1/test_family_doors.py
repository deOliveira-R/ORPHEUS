r"""G06m: the four field-family doors are content checks under ``__debug__`` (N06, spec 7.7 row G06m; D5).

Rows: the refusal runs in a subprocess WITHOUT ``-O`` (the pattern of G02h, ``test_trace_half_range_coherence.py``: the child drops the flag, so the row runs in the canonical ``-O`` run and in CI), with
the child importing the worktree (its ``orpheus.__file__`` is asserted); its control row runs the same code under ``-O`` and sees all four wrong spaces accepted; each door carries the tag
``SCOPE-BOUNDARY[guard]`` with a ``machinery:`` line (``ast`` over the docstrings); the three narrowing ``assert``s of ``radial_characteristic.py`` are absent (``ast``). First red on the base: the four doors raise
unconditionally (the control row, which wants them accepted under ``-O``, reddens), the doors carry no tag, and the three asserts exist (``[M]`` 4 doors, 3 asserts).
Not written here (NEEDS): the specification's first row asserts the VALUE of each family's content predicate on a wrong space; the predicates are unnamed in 6.7 and 7.7, so that row is written when the build names them.
Mutation: weaken the angular predicate to "has a factor ``angular``" and require the subprocess row to red.
"""

from __future__ import annotations

import ast
import os
import subprocess
import sys
from pathlib import Path

import pytest

pytestmark = [pytest.mark.foundation]

_ROOT = Path(__file__).resolve().parents[4]
ROOT = _ROOT / "orpheus"

CODE = """
import numpy as np, orpheus
print("file " + orpheus.__file__)
from orpheus.numerics.factor import Kind, Variance, VarianceChart
from orpheus.numerics.space import TensorSpace
from orpheus.transport.fields.angular_boundary_flux import AngularBoundaryFlux
from orpheus.transport.fields.scalar_boundary_flux import ScalarBoundaryFlux
from orpheus.transport.fields.radial_characteristic_boundary_flux import RadialCharacteristicBoundaryFlux
from orpheus.transport.fields.radial_characteristic_interior_flux import RadialCharacteristicInteriorFlux
plain = TensorSpace.declared("plain", (8,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
for name, family in (("angular", AngularBoundaryFlux), ("scalar", ScalarBoundaryFlux), ("radial_boundary", RadialCharacteristicBoundaryFlux), ("radial_interior", RadialCharacteristicInteriorFlux)):
    try:
        family(values=np.zeros(8), space=plain)
        print(name + " accepted")
    except (TypeError, ValueError) as error:
        print(name + " refused: " + str(error)[:120].replace(chr(10), " "))
    except Exception as error:
        print(name + " accepted-then-failed: " + type(error).__name__)
"""


def _run(*flags: str) -> list[str]:
    env = {k: v for k, v in os.environ.items() if k != "PYTHONOPTIMIZE"}
    env["PYTHONPATH"] = os.pathsep.join([str(_ROOT), *([env["PYTHONPATH"]] if env.get("PYTHONPATH") else [])])
    r = subprocess.run([sys.executable, *flags, "-c", CODE], env=env, cwd=_ROOT, capture_output=True, text=True, timeout=180)
    if r.returncode != 0:
        pytest.fail(f"the subprocess ({flags}) exited {r.returncode}: {r.stderr[-400:]}")
    lines = r.stdout.strip().splitlines()
    if not lines or Path(lines[0].split(" ", 1)[1]).resolve() != (ROOT / "__init__.py").resolve():
        pytest.fail(f"the child did not import the worktree: {lines[:1]}")
    return lines[1:]


def test_each_door_refuses_a_plain_space_when_debug_is_on() -> None:
    got = dict(line.split(" ", 1) for line in _run())
    bad = {k: v for k, v in got.items() if not v.startswith("refused")}
    if set(got) != {"angular", "scalar", "radial_boundary", "radial_interior"} or bad:
        pytest.fail(f"doors that did not refuse without -O: {bad}; read {sorted(got)}")


def test_the_control_sees_the_four_wrong_spaces_accepted_under_O() -> None:
    got = dict(line.split(" ", 1) for line in _run("-O"))
    refused = {k: v for k, v in got.items() if v.startswith("refused")}
    if len(got) != 4 or refused:
        pytest.fail(f"under -O the doors still refuse (they must be __debug__ checks): {refused}")


def test_each_door_carries_the_scope_boundary_tag_and_the_narrowing_asserts_are_gone() -> None:
    bases = (ROOT / "transport/fields/_bases.py").read_text()
    tree = ast.parse(bases)
    tagged = 0
    for cls in (n for n in ast.walk(tree) if isinstance(n, ast.ClassDef) and n.name in {"AngularBoundaryField", "ScalarBoundaryField", "RadialCharacteristicInteriorField", "RadialCharacteristicBoundaryField"}):
        doc = ast.get_docstring(cls) or ""
        post = next((n for n in cls.body if isinstance(n, ast.FunctionDef) and n.name == "__post_init__"), None)
        post_doc = (ast.get_docstring(post) or "") if post else ""
        text = doc + post_doc + "\n".join(bases.splitlines()[cls.lineno - 1 : cls.end_lineno])
        if "SCOPE-BOUNDARY[guard]" in text and "machinery:" in text:
            tagged += 1
    if tagged != 4:
        pytest.fail(f"{tagged} of 4 family doors carry SCOPE-BOUNDARY[guard] with a machinery: line")
    asserts = [n.lineno for n in ast.walk(ast.parse((ROOT / "sn/operators/radial_characteristic.py").read_text())) if isinstance(n, ast.Assert)]
    if asserts:
        pytest.fail(f"radial_characteristic.py holds {len(asserts)} bare asserts at lines {asserts}")
