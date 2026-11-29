r"""G06m: the four field-family doors are content checks under ``__debug__`` (N06, spec 7.7 row G06m; D5).

Rows: the refusal runs in a subprocess WITHOUT ``-O`` (the pattern of ``tests/gates/cross_method/w1/test_radial_levels_routes.py``, whose child process drops the flag, so the row runs in the canonical ``-O`` run and in CI), with
the child importing the worktree (its ``orpheus.__file__`` is asserted); its control row runs the same code under ``-O`` and sees all four wrong spaces accepted; each door carries the tag
``SCOPE-BOUNDARY[guard]`` with a ``machinery:`` line (``ast`` over the docstrings); no narrowing ``assert`` is left in ``radial_characteristic.py`` (``ast``). First red on the base: the four doors raise
unconditionally (the control row, which wants them accepted under ``-O``, reddens), the doors carry no tag, and the asserts exist (``[M]`` 4 doors, 3 asserts).
The subprocess rows build each family on two wrong spaces: a direct sum of two plain tensor spaces and a bare tensor space. Every face field also has a structural floor, a space that carries a layout (``FaceField.__post_init__``), which is
not a content door and is not under ``__debug__``. A bare tensor space is refused by the floor under ``-O`` too (the structural-floor row pins that, as three rows of ``tests/gates/transport/fields`` do); a direct sum passes the floor and is no
family's trace, so what the control row sees accepted under ``-O`` is the content door alone.
The value row (the specification's first row) asserts each family's content predicate (``is_angular_trace``, ``is_hemispheric_trace``, ``is_radial_interior``, ``is_radial_boundary``) on the right space of its family (the positive
control) and on a bare tensor space, a direct sum of plain spaces and the three other families' spaces; it runs under ``-O``, where the doors do not.
Mutation (value row only: an in-process patch does not reach the child process of the subprocess rows): weaken the angular predicate to "every summand has a factor ``angular``", or the radial interior predicate to "is a direct sum", and require the value row to red.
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
from orpheus.numerics.direct_sum import DirectSumSpace
bare = TensorSpace.declared("plain", (8,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
half = TensorSpace.declared("plain", (4,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
spaces = {"sum": DirectSumSpace.of_pairs((("a", half), ("b", half))), "bare": bare}
for name, family in (("angular", AngularBoundaryFlux), ("scalar", ScalarBoundaryFlux), ("radial_boundary", RadialCharacteristicBoundaryFlux), ("radial_interior", RadialCharacteristicInteriorFlux)):
    for kind, space in spaces.items():
        try:
            family(values=np.zeros(8), space=space)
            print(name + "/" + kind + " accepted")
        except (TypeError, ValueError) as error:
            print(name + "/" + kind + " refused: " + str(error)[:120].replace(chr(10), " "))
        except Exception as error:
            print(name + "/" + kind + " accepted-then-failed: " + type(error).__name__)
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


FAMILIES = ("angular", "scalar", "radial_boundary", "radial_interior")


def test_each_door_refuses_a_wrong_space_when_debug_is_on() -> None:
    got = dict(line.split(" ", 1) for line in _run())
    bad = {k: v for k, v in got.items() if not v.startswith("refused")}
    if set(got) != {f"{name}/{kind}" for name in FAMILIES for kind in ("sum", "bare")} or bad:
        pytest.fail(f"doors that did not refuse without -O: {bad}; read {sorted(got)}")


def test_the_control_sees_the_four_wrong_spaces_accepted_under_O() -> None:
    got = dict(line.split(" ", 1) for line in _run("-O"))
    refused = {k: v for k, v in got.items() if k.endswith("/sum") and v.startswith("refused")}
    accepted = {k for k, v in got.items() if k.endswith("/sum") and v == "accepted"}
    if len(got) != 8 or refused or accepted != {f"{name}/sum" for name in FAMILIES}:
        pytest.fail(f"under -O the doors still refuse (they must be __debug__ checks): {refused}; accepted {sorted(accepted)}")


def test_the_structural_floor_still_refuses_a_bare_space_under_O() -> None:
    r"""The floor is not a content door: a space with no layout is refused by ``FaceField.__post_init__`` with ``-O`` too, for all four families."""
    got = dict(line.split(" ", 1) for line in _run("-O"))
    floor = {k for k, v in got.items() if k.endswith("/bare") and v.startswith("refused: ") and "requires a layout-bearing face" in v}
    if floor != {f"{name}/bare" for name in FAMILIES}:
        pytest.fail(f"the floor refused {sorted(floor)} of the four bare-space constructions under -O; read {got}")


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


def _family_spaces() -> dict[str, object]:
    r"""One right space per family (the angular and scalar traces of a slab, the radial interior and boundary sums over two levels) and two wrong ones."""
    import numpy as np

    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.geometry import StructuredGeometry
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.mesh import CellsByCount, Mesher
    from orpheus.numerics.axis import EnergyAxis
    from orpheus.numerics.direct_sum import DirectSumSpace
    from orpheus.numerics.factor import Factor, Kind, Variance, VarianceChart
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.numerics.space import TensorSpace
    from orpheus.numerics.spaces.radial_characteristic_space import radial_boundary_space, radial_interior_space
    from orpheus.transport.mesh.material_mesh import MaterialMesh
    from orpheus.transport.phase_spaces import angular_bulk_space, angular_trace_space, scalar_trace_space
    from orpheus.transport.spatial import DiamondDifference

    mesh = MaterialMesh(Mesher(StructuredGeometry.from_homogeneous(10.0, MirrorDeck())).partition(CellsByCount.uniform_width(4)).mesh, {0: get_mixture("A", "2g")})
    energy = Factor.whole_on(EnergyAxis.synthetic(2), Kind.MEASURE, VarianceChart.DENSITY)
    volumes = np.array([1.5, 2.5, 3.5, 4.5])
    plain = TensorSpace.declared("plain", (4,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    return {
        "angular": angular_trace_space(mesh, Quadrature.gauss_legendre(4), DiamondDifference()),
        "scalar": scalar_trace_space(mesh),
        "radial_interior": radial_interior_space((0, 1), energy, 4, volumes),
        "radial_boundary": radial_boundary_space((0, 1), energy, 4, volumes),
        "plain": plain,
        "sum of bulk angular": DirectSumSpace.of_pairs((("xmin", angular_bulk_space(mesh, Quadrature.gauss_legendre(4))),)),
        "sum of plain": DirectSumSpace.of_pairs((("a", plain), ("b", plain))),
    }


def test_each_family_predicate_is_true_of_its_own_space_only() -> None:
    r"""The value of the four content predicates on the seven spaces: the diagonal is True and every other cell False (it runs under ``-O``, where the doors do not)."""
    from orpheus.numerics.trace import is_angular_trace, is_hemispheric_trace, is_radial_boundary, is_radial_interior

    predicates = {"angular": is_angular_trace, "scalar": is_hemispheric_trace, "radial_interior": is_radial_interior, "radial_boundary": is_radial_boundary}
    spaces = _family_spaces()
    read = {(p, s): predicates[p](spaces[s]) for p in predicates for s in spaces}
    expected = {(p, s): p == s for p in predicates for s in spaces}
    wrong = {k: (read[k], expected[k]) for k in read if read[k] != expected[k]}
    if wrong or len(read) != 28:
        pytest.fail(f"{len(wrong)} of {len(read)} predicate readings differ from the expectation (read, expected): {wrong}")
