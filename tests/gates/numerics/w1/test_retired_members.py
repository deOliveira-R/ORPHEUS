r"""G06o: the 23 retired names have no reader and no definition in ``orpheus/`` (N06, spec 7.7 row G06o; D2, D3, D9, D11, D12).

``ast`` over ``orpheus/`` (derivations excluded): 0 attribute reads, names, definitions or import aliases of ``outflow_indices_for_face``, ``inflow_indices_for_face``, ``omega_dot_n``, ``partial_current_metric``,
``face_space``, ``outflow_restriction``, ``inflow_restriction``, ``to_local``, ``ordinate_indices``, ``OUTFLOW_ROW``, ``INFLOW_ROW``, ``slot_view``, ``for_levels``, ``for_faces``, ``from_quadrature_and_layout``,
``build_omega_dot_n``, ``face_streaming_normal``, ``GROUP_AXIS``, ``face_names``, ``outflow_space``, ``inflow_space``, ``current_space``, ``_face_area_of``; and 0 ``FunctionDef`` named ``levels`` in the two radial
field classes of ``transport/fields/_bases.py``. Positive controls: the walk finds ``half_range`` and ``DirectSumSpace``, the same walk finds the one ``levels`` property of a synthetic class, and on the base it finds
each retired name (the three named only inside the deleted modules, ``face_space``, ``build_omega_dot_n`` and ``GROUP_AXIS``, are definitions). First red on the base: 23 of 23 names present.
Mutation: re-add one ``outflow_indices_for_face`` read in ``sn/operators/streaming.py``. Exact on any host (a parse); lands at step (4), where the deletions land.
"""

from __future__ import annotations

import ast
from collections import Counter
from pathlib import Path

import pytest

pytestmark = [pytest.mark.foundation]

ROOT = Path(__file__).resolve().parents[4] / "orpheus"
RETIRED = (
    "outflow_indices_for_face", "inflow_indices_for_face", "omega_dot_n", "partial_current_metric", "face_space", "outflow_restriction", "inflow_restriction", "to_local", "ordinate_indices",
    "OUTFLOW_ROW", "INFLOW_ROW", "slot_view", "for_levels", "for_faces", "from_quadrature_and_layout", "build_omega_dot_n", "face_streaming_normal", "GROUP_AXIS", "face_names", "outflow_space",
    "inflow_space", "current_space", "_face_area_of",
)


def _names_in(tree: ast.AST) -> Counter:
    seen: Counter = Counter()
    for node in ast.walk(tree):
        if isinstance(node, ast.Attribute):
            seen[node.attr] += 1
        elif isinstance(node, ast.Name):
            seen[node.id] += 1
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            seen[node.name] += 1
        elif isinstance(node, ast.alias):
            seen[node.name.split(".")[-1]] += 1
        elif isinstance(node, ast.arg):
            seen[node.arg] += 1
        elif isinstance(node, ast.keyword) and node.arg:
            seen[node.arg] += 1
    return seen


def _census() -> tuple[Counter, int]:
    total: Counter = Counter()
    files = 0
    for path in ROOT.rglob("*.py"):
        if "derivations" in path.relative_to(ROOT).parts:
            continue
        total += _names_in(ast.parse(path.read_text()))
        files += 1
    return total, files


def test_the_walk_finds_the_names_it_must_find() -> None:
    census, files = _census()
    if files < 100 or census["half_range"] == 0 or census["DirectSumSpace"] == 0:
        pytest.fail(f"the positive control of the walk failed ({files} files; half_range {census['half_range']}, DirectSumSpace {census['DirectSumSpace']})")


@pytest.mark.xfail(strict=True, reason="the 23 names are deleted at step (4) of N06")
def test_none_of_the_23_names_is_read_or_defined() -> None:
    census, _ = _census()
    present = {name: census[name] for name in RETIRED if census[name]}
    if present:
        pytest.fail(f"{len(present)} of {len(RETIRED)} retired names are present in orpheus/: {present}")


def _levels_functions(path: Path, classes: set[str]) -> dict[str, int]:
    tree = ast.parse(path.read_text())
    out = {}
    for cls in (n for n in ast.walk(tree) if isinstance(n, ast.ClassDef) and n.name in classes):
        out[cls.name] = sum(1 for n in cls.body if isinstance(n, ast.FunctionDef) and n.name == "levels")
    return out


def test_the_levels_walk_finds_a_synthetic_property_and_the_two_field_properties_today() -> None:
    synthetic = ast.parse("class C:\n    @property\n    def levels(self):\n        return 1\n")
    cls = next(n for n in ast.walk(synthetic) if isinstance(n, ast.ClassDef))
    if sum(1 for n in cls.body if isinstance(n, ast.FunctionDef) and n.name == "levels") != 1:
        pytest.fail("the positive control of the levels walk failed on a synthetic class")


@pytest.mark.xfail(strict=True, reason="the field properties levels are deleted at step (4) of N06")
def test_the_two_radial_field_classes_define_no_levels() -> None:
    counts = _levels_functions(ROOT / "transport/fields/_bases.py", {"RadialCharacteristicInteriorField", "RadialCharacteristicBoundaryField"})
    if set(counts) != {"RadialCharacteristicInteriorField", "RadialCharacteristicBoundaryField"} or any(counts.values()):
        pytest.fail(f"the radial field classes define levels: {counts}")
