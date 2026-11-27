r"""G06q: the levels reach each radial operator by the routes of 6.7 (N06, spec 7.7 row G06q; R3 as amended).

``ast`` over ``sn/operators/radial_characteristic.py``, ``sn/sweep/psi_half_angle_seed.py`` and ``sn/operators/boundary.py``: every ``Attribute`` named ``levels`` has the receiver ``self`` exactly; the two free
functions ``radial_characteristic_forward_residual`` and its transpose have a keyword-only parameter ``levels``; ``RadialCharacteristicReconstruction``, ``RadialCharacteristicEmission`` and
``RadialCharacteristicBoundaryOperator`` have a constructor parameter ``levels`` and ``RadialCharacteristicOperator`` has none. On the harness sphere and cylinder at ``ng`` 1 and 2 every radial operator reachable from
``problem.system`` carries ``levels == problem.radial_characteristic_levels`` (and at least 3 are reached); in a subprocess WITHOUT ``-O`` an operator constructed with a level the space does not hold, and one lacking a
level the space holds, are refused, and the control runs the same code under ``-O`` and sees both accepted.
First reds on the base: 14 ``Attribute``s named ``levels`` have another receiver (13 on a radial space, 1 on the boundary field ``seed``) and the free functions read ``interior_space.levels``; the other rows are
behavioural (the constructors take no ``levels``). Step (3) lands the routes; the guard row (subprocess) lands at step (3) with its ``__debug__`` check. Mutations: construct ``RadialCharacteristicBoundaryOperator``
with ``levels=()`` at one site (equality row); read ``self._ray_space.levels`` in one operator (``ast`` row). Exact on any host.
Unverified at the gates phase (see NEEDS): the constructor arguments of the subprocess row follow ``sn/coupled_system.py:652`` (``RadialCharacteristicBoundaryOperator(member_space, bc)``) with the field space of the problem as ``member_space``.
"""

from __future__ import annotations

import ast
import os
import subprocess
import sys
from pathlib import Path

import pytest

from tests.gates.cross_method.w1 import _fixtures as fx

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_snapshot_harness.py")]

_ROOT = Path(__file__).resolve().parents[4]
ROOT = _ROOT / "orpheus"
STEP3 = pytest.mark.xfail(strict=True, reason="the levels routes land at step (3) of N06")
FILES = ("sn/operators/radial_characteristic.py", "sn/sweep/psi_half_angle_seed.py", "sn/operators/boundary.py")


def _tree(rel: str) -> ast.AST:
    return ast.parse((ROOT / rel).read_text())


@STEP3
def test_every_levels_read_is_on_self() -> None:
    other = []
    for rel in FILES:
        for node in ast.walk(_tree(rel)):
            if isinstance(node, ast.Attribute) and node.attr == "levels" and not (isinstance(node.value, ast.Name) and node.value.id == "self"):
                other.append(f"{rel}:{node.lineno}")
    if other:
        pytest.fail(f"{len(other)} reads of .levels have a receiver other than self: {other[:6]}")


@STEP3
def test_the_signatures_carry_the_levels() -> None:
    seed = _tree("sn/sweep/psi_half_angle_seed.py")
    for name in ("radial_characteristic_forward_residual", "radial_characteristic_forward_residual_transpose"):
        fns = [n for n in ast.walk(seed) if isinstance(n, ast.FunctionDef) and n.name.startswith(name)]
        if not fns or not any("levels" in [a.arg for a in f.args.kwonlyargs] for f in fns):
            pytest.fail(f"{name} has no keyword-only parameter levels")
    operators = _tree("sn/operators/radial_characteristic.py")

    def init_params(cls: str) -> list[str]:
        node = next(n for n in ast.walk(operators) if isinstance(n, ast.ClassDef) and n.name == cls)
        fields = [s.target.id for s in node.body if isinstance(s, ast.AnnAssign) and isinstance(s.target, ast.Name)]
        init = next((f for f in node.body if isinstance(f, ast.FunctionDef) and f.name == "__init__"), None)
        return fields + ([a.arg for a in init.args.args + init.args.kwonlyargs] if init else [])

    for cls in ("RadialCharacteristicReconstruction", "RadialCharacteristicEmission"):
        if "levels" not in init_params(cls):
            pytest.fail(f"{cls} has no constructor parameter levels")
    boundary = _tree("sn/operators/boundary.py")
    node = next(n for n in ast.walk(boundary) if isinstance(n, ast.ClassDef) and n.name == "RadialCharacteristicBoundaryOperator")
    names = [s.target.id for s in node.body if isinstance(s, ast.AnnAssign) and isinstance(s.target, ast.Name)] + [a.arg for f in node.body if isinstance(f, ast.FunctionDef) and f.name == "__init__" for a in f.args.args + f.args.kwonlyargs]
    if "levels" not in names:
        pytest.fail("RadialCharacteristicBoundaryOperator has no constructor parameter levels")
    if "levels" in init_params("RadialCharacteristicOperator"):
        pytest.fail("RadialCharacteristicOperator has a constructor parameter levels: it reads tuple(start_cosines)")


def _reachable_radial_operators(system) -> list[object]:
    wanted = {"RadialCharacteristicReconstruction", "RadialCharacteristicEmission", "RadialCharacteristicBoundaryOperator", "RadialCharacteristicOperator"}
    seen, stack, found = set(), [system], []
    while stack:
        obj = stack.pop()
        if id(obj) in seen:
            continue
        seen.add(id(obj))
        if type(obj).__name__ in wanted:
            found.append(obj)
        if isinstance(obj, (tuple, list)):
            stack.extend(obj)
        elif isinstance(obj, dict):
            stack.extend(obj.values())
        elif hasattr(obj, "__dict__") and type(obj).__module__.startswith("orpheus"):
            stack.extend(vars(obj).values())
    return found


@STEP3
@pytest.mark.parametrize("kind", ["sphere", "cylinder"])
@pytest.mark.parametrize("ng", [1, 2])
def test_the_operators_built_by_the_coupled_system_carry_the_problems_levels(kind: str, ng: int) -> None:
    problem, _ = fx.sn_problem(kind, ng)
    operators = _reachable_radial_operators(problem.system)
    if len(operators) < 3:
        pytest.fail(f"{kind} ng={ng}: only {len(operators)} radial operators are reachable from problem.system; the walk is blind")
    levels = tuple(problem.radial_characteristic_levels)
    bad = [type(op).__name__ for op in operators if tuple(op.levels) != levels]
    if bad:
        pytest.fail(f"{kind} ng={ng}: operators whose levels differ from the problem's {levels}: {bad}")


CODE = """
import orpheus
print("file " + orpheus.__file__)
from tests.gates.cross_method.w1 import _fixtures as fx
from orpheus.sn.operators.boundary import RadialCharacteristicBoundaryOperator
p, _ = fx.sn_problem("cylinder", 2)
levels = tuple(p.radial_characteristic_levels)
space = p.radial_characteristic_field_space
for name, given in (("extra_level", (*levels, 99)), ("missing_level", levels[:-1])):
    try:
        RadialCharacteristicBoundaryOperator(space, p.bc["xmax"], levels=given)
        print(name + " accepted")
    except Exception as error:
        print(name + " refused: " + type(error).__name__)
"""


def _run(*flags: str) -> dict[str, str]:
    env = {k: v for k, v in os.environ.items() if k != "PYTHONOPTIMIZE"}
    env["PYTHONPATH"] = os.pathsep.join([str(_ROOT), *([env["PYTHONPATH"]] if env.get("PYTHONPATH") else [])])
    r = subprocess.run([sys.executable, *flags, "-c", CODE], env=env, cwd=_ROOT, capture_output=True, text=True, timeout=240)
    if r.returncode != 0:
        pytest.fail(f"the subprocess ({flags}) exited {r.returncode}: {r.stderr[-400:]}")
    lines = r.stdout.strip().splitlines()
    if Path(lines[0].split(" ", 1)[1]).resolve() != (ROOT / "__init__.py").resolve():
        pytest.fail(f"the child did not import the worktree: {lines[0]}")
    return dict(line.split(" ", 1) for line in lines[1:])


@STEP3
def test_a_level_mismatch_is_refused_under_debug_and_accepted_under_O() -> None:
    got = _run()
    if set(got) != {"extra_level", "missing_level"} or not all(v.startswith("refused") and not v.endswith("TypeError") for v in got.values()):
        pytest.fail(f"without -O the mismatched levels were not both refused: {got}")
    control = _run("-O")
    if not all(v == "accepted" for v in control.values()):
        pytest.fail(f"the control under -O does not see both accepted (the check must be __debug__): {control}")
