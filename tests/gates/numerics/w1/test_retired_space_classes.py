r"""G07a: none of the twelve retired space classes is defined under ``orpheus/`` (W1-P3, N07 spec 7.8; rulings R9 and R13).

The population is every ``.py`` of ``orpheus/`` outside ``derivations/``, parsed by ``ast``; the predicate is the number of ``ClassDef`` nodes named one of the
twelve retired names (``FullFieldSpace``, ``CoupledSpace``, ``DualSpace``, ``TensorProductSpace``, ``AngularTraceSpace``, ``AngularFaceTraceSpace``,
``ScalarTraceSpace``, ``FaceLayout``, ``FaceSlot``, ``_RadialCharacteristicSubSpace``, ``RadialCharacteristicInteriorSpace``,
``RadialCharacteristicBoundarySpace``). This file is the ONLY assertion of class absence for the twelve names: the class-absence arms of the four older tests
are removed in the commit that lands the unit's last row.

Controls inside the gate (X1): the walker finds ``DirectSumSpace`` and ``TensorSpace`` as ``ClassDef`` nodes of the same population, finds a retired name
planted in an in-memory source, and the population is a non-empty list that holds the module defining the two live arms.

First red at the base tip ``ac3536408`` (the tree of N07's text): 1 of 12 defined (``DualSpace`` in ``numerics/space.py``) over the population the test
prints; the control reads ``True``. Mutation: append ``class DualSpace(FunctionSpace): pass`` and ``class FullFieldSpace: pass`` to an in-memory copy of the
sources; the predicate reads 2 of 12 (the in-file planted-source control is the same mutation). Exact on any host: a parse of tracked text.
"""

from __future__ import annotations

import ast
from pathlib import Path

import pytest

pytestmark = pytest.mark.foundation

ROOT = Path(__file__).resolve().parents[4]

RETIRED = (
    "FullFieldSpace",
    "CoupledSpace",
    "DualSpace",
    "TensorProductSpace",
    "AngularTraceSpace",
    "AngularFaceTraceSpace",
    "ScalarTraceSpace",
    "FaceLayout",
    "FaceSlot",
    "_RadialCharacteristicSubSpace",
    "RadialCharacteristicInteriorSpace",
    "RadialCharacteristicBoundarySpace",
)


def _require(cond: object, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def class_names(source: str) -> set[str]:
    r"""The names of every ``ClassDef`` of one module source, at any depth."""
    return {n.name for n in ast.walk(ast.parse(source)) if isinstance(n, ast.ClassDef)}


def population() -> dict[str, str]:
    r"""``{path relative to the root: source}`` of every ``.py`` of ``orpheus/`` outside ``derivations/``."""
    return {
        str(p.relative_to(ROOT)): p.read_text()
        for p in sorted((ROOT / "orpheus").rglob("*.py"))
        if "derivations" not in p.parts and "__pycache__" not in p.parts
    }


def defined(sources: dict[str, str]) -> dict[str, list[str]]:
    r"""``{retired name: the files defining it}`` over a population of sources."""
    found: dict[str, list[str]] = {}
    for path, source in sources.items():
        for name in class_names(source) & set(RETIRED):
            found.setdefault(name, []).append(path)
    return found


def test_the_instrument_reads_a_planted_retired_class() -> None:
    clean = "class Live:\n    pass\n"
    _require(defined({"a.py": clean}) == {}, f"a source with no retired class reads {defined({'a.py': clean})}")
    planted = clean + "class DualSpace(FunctionSpace):\n    pass\nclass FullFieldSpace:\n    pass\n"
    _require(sorted(defined({"a.py": planted})) == ["DualSpace", "FullFieldSpace"], "a planted retired class is not found")
    nested = "def f():\n    class FaceSlot:\n        pass\n"
    _require(sorted(defined({"b.py": nested})) == ["FaceSlot"], "a retired class nested in a function is not found")
    _require(sorted(defined({"a.py": clean, "b.py": nested, "c.py": planted})) == ["DualSpace", "FaceSlot", "FullFieldSpace"], "the walker does not union the files")


def test_the_population_holds_the_two_live_arms() -> None:
    sources = population()
    _require(len(sources) > 100, f"INSTRUMENT DEAD: the population of orpheus/ outside derivations/ holds {len(sources)} files")
    _require("orpheus/numerics/space.py" in sources, "the module defining TensorSpace is not in the population")
    names = set().union(*(class_names(s) for s in sources.values()))
    _require({"DirectSumSpace", "TensorSpace"} <= names, f"the control fails: DirectSumSpace and TensorSpace are ClassDefs of the population, found {sorted({'DirectSumSpace', 'TensorSpace'} & names)}")


@pytest.mark.rests_on("tests/gates/numerics/w1/test_retired_space_classes.py::test_the_instrument_reads_a_planted_retired_class", "tests/gates/numerics/w1/test_retired_space_classes.py::test_the_population_holds_the_two_live_arms")
def test_none_of_the_twelve_retired_classes_is_defined() -> None:
    sources = population()
    found = defined(sources)
    _require(not found, f"{len(found)} of {len(RETIRED)} retired classes are defined over {len(sources)} files of orpheus/: {found}")
