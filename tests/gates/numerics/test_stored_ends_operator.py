r"""The stored-ends mechanism (W2a, unit A1): one base, ``StoredEndsOperator``, holds the two ends of an arrow :math:`V \to W`.

The rows:

* G1a: the five leaves of ``numerics/`` that stored their ends by hand are subclasses of the base, and an end is write-once;
* G1b: the transport subclass adds no storage and assigns neither end (by AST, with a planted subclass that does);
* G1c: the modules that hold or use the base import first in a fresh interpreter, in both orders of numerics and transport,
  and a planted pair of modules that import each other is found red by the same probe;
* G1d: the three classes with optional ends take both as required keywords, and a ``None`` end is refused;
* G1i: the base and the two transport classes that define no ``apply`` are abstract;
* G1j: the ends of a sum are stored, because they are agreed over everything that entered it: a spaceless term plus a placed
  zero is a one-term sum on the zero's spaces, and its dual keeps them (SQ33).

Interpreter class U: every assertion reads alike under ``python -O`` and plain, and the one gate that starts a fresh interpreter
starts it under the flag of the session. Helpers raise.
"""
from __future__ import annotations

import ast
import inspect
import pathlib
import subprocess
import sys
import tempfile

import numpy as np
import pytest

from orpheus.numerics.frame_faces import CrossGramInverse
from orpheus.numerics.operator import (
    IdentityOperator,
    IncompatibleOperatorComposition,
    OperatorSum,
    StoredEndsOperator,
    ZeroMorphism,
)
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.factor import Kind, Variance
from orpheus.numerics.space import TensorSpace, coordinate_space_of
from orpheus.numerics.elementary_operators import PermutationOperator, TraceRestrictionOperator
from orpheus.numerics.assembled_operator import SparseAssembledOperator
from tests._harness.operator_spaces import assembled_on, permutation_on, trace_restriction_on

ROOT = pathlib.Path(__file__).resolve().parents[3]
BOUND = ROOT / "orpheus" / "transport" / "operators" / "bound_operator.py"
V, W = coordinate_space_of((3,)), coordinate_space_of((2,))
MODULES = (
    "orpheus.numerics.operator",
    "orpheus.numerics.elementary_operators",
    "orpheus.numerics.assembled_operator",
    "orpheus.numerics.frame_faces",
    "orpheus.numerics.pairing",
    "orpheus.transport.operators.bound_operator",
)


def _leaves() -> dict[str, StoredEndsOperator]:
    return {
        "TraceRestrictionOperator": trace_restriction_on(np.array([0, 2]), 3),
        "PermutationOperator": permutation_on(np.array([2, 0, 1])),
        "SparseAssembledOperator": assembled_on(np.eye(3)),
        "CrossGramInverse": CrossGramInverse(np.ones(3), domain=V, codomain=V),
        "ZeroMorphism": ZeroMorphism(domain=V, codomain=W),
    }


@pytest.mark.l0
@pytest.mark.parametrize("name", list(_leaves()))
def test_g1a_a_leaf_is_a_stored_ends_operator_and_its_ends_are_write_once(name: str) -> None:
    op = _leaves()[name]
    if not isinstance(op, StoredEndsOperator):
        raise AssertionError(f"{name} is not a StoredEndsOperator")
    for end in ("domain", "codomain"):
        kept = getattr(op, end)
        with pytest.raises(AttributeError, match="write-once"):
            setattr(op, end, V)
        if getattr(op, end) is not kept:
            raise AssertionError(f"{name}.{end} moved after a refused second assignment")


def _assigned_ends(source: str) -> list[str]:
    """The classes of ``source`` that assign ``self._domain`` or ``self._codomain``, or declare ``domain`` or ``codomain`` in the class body."""
    found = []
    for node in ast.walk(ast.parse(source)):
        if not isinstance(node, ast.ClassDef):
            continue
        for inner in ast.walk(node):
            targets = inner.targets if isinstance(inner, ast.Assign) else [inner.target] if isinstance(inner, (ast.AnnAssign, ast.AugAssign)) else []
            if any(isinstance(t, ast.Attribute) and t.attr in ("_domain", "_codomain", "domain", "codomain") for t in targets):
                found.append(node.name)
        for stmt in node.body:
            if isinstance(stmt, ast.AnnAssign) and isinstance(stmt.target, ast.Name) and stmt.target.id in ("domain", "codomain"):
                found.append(node.name)
    return sorted(set(found))


@pytest.mark.l0
def test_g1b_the_transport_subclass_adds_no_storage_and_spells_neither_end() -> None:
    planted = "class Planted(Base):\n    def __init__(self, d):\n        self._domain = d\n"
    if _assigned_ends(planted) != ["Planted"]:
        raise AssertionError("the reader does not find a class that assigns self._domain")
    if _assigned_ends("class Clean(Base):\n    def f(self):\n        return self.domain\n") != []:
        raise AssertionError("the reader flags a class that only reads an end")
    assert _assigned_ends(BOUND.read_text(encoding="utf-8")) == []


def _imports_first(module: str, path: str | None = None) -> bool:
    """Whether ``module`` imports first in a fresh interpreter, under the flag of this session."""
    flags = [] if __debug__ else ["-O"]
    env = {"PYTHONPATH": path if path is not None else str(ROOT), "PATH": ""}
    done = subprocess.run([sys.executable, *flags, "-c", f"import {module}"], env=env, capture_output=True, text=True, timeout=120, cwd=path or str(ROOT))
    return done.returncode == 0


@pytest.mark.l0
def test_g1c_the_modules_import_first_and_a_planted_cycle_is_found_red() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        (pathlib.Path(tmp) / "cyc_a.py").write_text("from cyc_b import B\nclass A: ...\n")
        (pathlib.Path(tmp) / "cyc_b.py").write_text("from cyc_a import A\nclass B: ...\n")
        if _imports_first("cyc_a", tmp):
            raise AssertionError("the probe does not find the planted cyclic pair of modules")
    assert [m for m in MODULES if not _imports_first(m)] == []


@pytest.mark.l0
@pytest.mark.parametrize("cls", [TraceRestrictionOperator, PermutationOperator, SparseAssembledOperator], ids=lambda c: c.__name__)
def test_g1d_the_three_ends_are_required_keywords(cls: type) -> None:
    datum = {"TraceRestrictionOperator": (np.array([0, 2]), 3), "PermutationOperator": (np.array([2, 0, 1]),), "SparseAssembledOperator": (np.eye(3),)}[cls.__name__]
    with pytest.raises(TypeError, match="missing 2 required keyword-only arguments: 'domain' and 'codomain'"):
        cls(*datum)
    with pytest.raises(TypeError, match="missing 1 required keyword-only argument: 'codomain'"):
        cls(*datum, domain=V)
    with pytest.raises(TypeError, match="mandatory end"):
        cls(*datum, domain=None, codomain=None)


@pytest.mark.l0
def test_g1d_a_built_leaf_reads_back_the_two_spaces_it_was_given() -> None:
    """Each end is the object passed for it: two distinct spaces of one extent, so a codomain that returns the domain is found."""
    domain = TensorSpace.declared("domain-3", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    other = TensorSpace.declared("codomain-3", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    rows = TensorSpace.declared("codomain-2", (2,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    built = {
        "PermutationOperator": PermutationOperator(np.array([2, 0, 1]), domain=domain, codomain=other),
        "TraceRestrictionOperator": TraceRestrictionOperator(np.array([0, 2]), 3, domain=domain, codomain=rows),
        "SparseAssembledOperator": SparseAssembledOperator(np.ones((2, 3)), domain=domain, codomain=rows),
        "ZeroMorphism": ZeroMorphism(domain=domain, codomain=rows),
        "CrossGramInverse": CrossGramInverse(np.ones(3), domain=domain, codomain=other),
    }
    expected = {"PermutationOperator": other, "CrossGramInverse": other}
    for name, op in built.items():
        if op.domain is not domain or op.codomain is not expected.get(name, rows):
            raise AssertionError(f"{name} does not read back the spaces it was given")


def _fresh(code: str) -> subprocess.CompletedProcess:
    """Run ``code`` in a fresh interpreter under the flag of this session, from the root of the tree."""
    flags = [] if __debug__ else ["-O"]
    return subprocess.run([sys.executable, *flags, "-c", code], env={"PYTHONPATH": str(ROOT), "PATH": ""}, capture_output=True, text=True, timeout=120, cwd=str(ROOT))


@pytest.mark.l0
def test_g1i_the_base_is_abstract_and_so_are_the_two_transport_classes_without_an_apply() -> None:
    assert inspect.isabstract(StoredEndsOperator) and StoredEndsOperator.__abstractmethods__ == frozenset({"apply"})
    with pytest.raises(TypeError, match="Can't instantiate abstract class"):
        StoredEndsOperator(domain=V, codomain=V)  # type: ignore[abstract]
    probe = (
        "import inspect\n"
        "from orpheus.numerics.space import coordinate_space_of\n"
        "from orpheus.transport.operators.bound_operator import BoundOperator\n"
        "from orpheus.transport.operators.lift import CompositeBound\n"
        "V = coordinate_space_of((3,))\n"
        "for cls in (BoundOperator, CompositeBound):\n"
        "    assert inspect.isabstract(cls), cls\n"
        "    try:\n"
        "        cls(domain=V, codomain=V)\n"
        "    except TypeError as error:\n"
        "        assert \"Can't instantiate abstract class\" in str(error), error\n"
        "    else:\n"
        "        raise SystemExit(f'{cls.__name__} was built')\n"
    )
    # the probe's asserts are under ``python -O`` stripped, so it raises SystemExit itself where it matters
    done = _fresh(probe.replace("    assert inspect.isabstract(cls), cls\n", "    if not inspect.isabstract(cls):\n        raise SystemExit(f'{cls.__name__} is not abstract')\n").replace("        assert \"Can't instantiate abstract class\" in str(error), error\n", "        if \"Can't instantiate abstract class\" not in str(error):\n            raise SystemExit(str(error))\n"))
    assert done.returncode == 0, done.stderr


@pytest.mark.l0
def test_g1j_a_spaceless_term_plus_a_placed_zero_is_a_one_term_sum_on_the_zeros_spaces_and_its_dual_keeps_them() -> None:
    total = IdentityOperator() + ZeroMorphism(domain=V, codomain=V)
    if not (isinstance(total, OperatorSum) and len(total.terms) == 1):
        raise AssertionError(f"expected a one-term sum, got {total!r}")
    assert total.domain == V and total.codomain == V
    dual = total.dual()
    assert dual.domain == V.dual() and dual.codomain == V.dual()


@pytest.mark.l0
def test_g1j_a_sum_of_unlike_ends_is_refused() -> None:
    with pytest.raises(IncompatibleOperatorComposition, match="equal domains"):
        ZeroMorphism(domain=V, codomain=V) + ZeroMorphism(domain=W, codomain=V)
