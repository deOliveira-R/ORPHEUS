r"""The stored-ends mechanism (W2a, unit A1): one base, ``StoredEndsOperator``, holds the two ends of an arrow :math:`V \to W`.

The rows:

* G1a: the five leaves of ``numerics/`` that stored their ends by hand are subclasses of the base, an end is write-once, and no subclass
  of the base writes an end outside the mechanism (an AST walk with a planted control);
* G1b: the transport subclass adds no storage and assigns neither end (by AST, with a planted subclass that does);
* G1c: the modules that hold or use the base import first in a fresh interpreter, in both orders of numerics and transport,
  and a planted pair of modules that import each other is found red by the same probe;
* G1d: each leaf takes both ends as required keywords and admits only a space for each;
* G1k, G1l: ``assemble`` refuses an operand with no end, and the assembly of a posed operand composes, adds and adjoins on its own spaces;
* G1i: the base, and a subclass that defines no ``apply``, are abstract;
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
from scipy import sparse

from orpheus.numerics.assembled_operator import SparseAssembledOperator, assemble
from orpheus.numerics.frame_faces import CrossGramInverse
from orpheus.numerics.operator import (
    IdentityOperator,
    IncompatibleOperatorComposition,
    LinearOperator,
    OperatorSum,
    StoredEndsOperator,
    ZeroMorphism,
)
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.factor import Kind, Variance
from orpheus.numerics.space import TensorSpace, coordinate_space_of
from orpheus.numerics.elementary_operators import DiagonalOperator, PermutationOperator, TraceRestrictionOperator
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
    """The classes of ``source`` that assign ``self._domain`` or ``self._codomain``, or declare ``domain`` or ``codomain`` in the class body
    (a field, an assignment such as ``domain = property(...)``, or a ``def``)."""
    ends = ("domain", "codomain")
    found = []
    for node in ast.walk(ast.parse(source)):
        if not isinstance(node, ast.ClassDef):
            continue
        for inner in ast.walk(node):
            targets = inner.targets if isinstance(inner, ast.Assign) else [inner.target] if isinstance(inner, (ast.AnnAssign, ast.AugAssign)) else []
            if any(isinstance(t, ast.Attribute) and t.attr in ("_domain", "_codomain", *ends) for t in targets):
                found.append(node.name)
        for stmt in node.body:
            if isinstance(stmt, (ast.FunctionDef, ast.AsyncFunctionDef)) and stmt.name in ends:
                found.append(node.name)
            targets = stmt.targets if isinstance(stmt, ast.Assign) else [stmt.target] if isinstance(stmt, ast.AnnAssign) else []
            if any(isinstance(t, ast.Name) and t.id in ends for t in targets):
                found.append(node.name)
    return sorted(set(found))


@pytest.mark.l0
def test_g1b_the_transport_subclass_adds_no_storage_and_spells_neither_end() -> None:
    planted = "class Planted(Base):\n    def __init__(self, d):\n        self._domain = d\n"
    if _assigned_ends(planted) != ["Planted"]:
        raise AssertionError("the reader does not find a class that assigns self._domain")
    if _assigned_ends("class Clean(Base):\n    def f(self):\n        return self.domain\n") != []:
        raise AssertionError("the reader flags a class that only reads an end")
    for planted_body in ("    domain = property(lambda self: 1)\n", "    domain: int\n", "    def codomain(self):\n        return 1\n"):
        if _assigned_ends("class Planted(Base):\n" + planted_body) != ["Planted"]:
            raise AssertionError(f"the reader does not find a class that declares an end: {planted_body!r}")
    assert _assigned_ends(BOUND.read_text(encoding="utf-8")) == []


def _subclasses_of_the_base(trees: dict[str, ast.Module]) -> dict[str, ast.ClassDef]:
    """The classes of ``trees`` that are, by their base names and transitively, subclasses of ``StoredEndsOperator``."""
    classes = {n.name: n for tree in trees.values() for n in ast.walk(tree) if isinstance(n, ast.ClassDef)}
    found: set[str] = set()
    grew = True
    while grew:
        grew = False
        for name, node in classes.items():
            bases = {ast.unparse(b).split("[")[0].split(".")[-1] for b in node.bases}
            if name not in found and bases & ({"StoredEndsOperator"} | found):
                found.add(name)
                grew = True
    return {n: classes[n] for n in sorted(found)}


def _writes_an_end_outside_the_mechanism(node: ast.ClassDef) -> bool:
    """Whether the class assigns ``self._domain`` or ``self._codomain``, or writes an end by ``object.__setattr__`` or ``setattr``."""
    for inner in ast.walk(node):
        targets = inner.targets if isinstance(inner, ast.Assign) else [inner.target] if isinstance(inner, (ast.AnnAssign, ast.AugAssign)) else []
        if any(isinstance(t, ast.Attribute) and t.attr in ("_domain", "_codomain") for t in targets):
            return True
        if isinstance(inner, ast.Call) and ast.unparse(inner.func) in ("object.__setattr__", "setattr", "super().__setattr__"):
            return True
    return False


@pytest.mark.l0
def test_g1a_no_subclass_of_the_base_writes_an_end_outside_the_mechanism_and_a_planted_one_is_found() -> None:
    planted = ast.parse(
        "class Planted(StoredEndsOperator):\n    def __init__(self, d):\n        object.__setattr__(self, '_domain', d)\n"
        "class PlantedAssign(Planted):\n    def f(self, d):\n        self._codomain = d\n"
        "class Clean(StoredEndsOperator):\n    def apply(self, x):\n        return self.domain\n"
    )
    found = _subclasses_of_the_base({"p": planted})
    if sorted(found) != ["Clean", "Planted", "PlantedAssign"] or [n for n, c in found.items() if _writes_an_end_outside_the_mechanism(c)] != ["Planted", "PlantedAssign"]:
        raise AssertionError("the reader does not find the planted writers (and only them)")
    trees = {str(p): ast.parse(p.read_text(encoding="utf-8")) for p in (ROOT / "orpheus").rglob("*.py")}
    subclasses = _subclasses_of_the_base(trees)
    if "CrossGramInverse" not in subclasses or "BoundOperator" not in subclasses:
        raise AssertionError("the walk does not reach the subclasses it must")
    assert [n for n, c in subclasses.items() if _writes_an_end_outside_the_mechanism(c)] == []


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


_DATA = {
    "TraceRestrictionOperator": (np.array([0, 2]), 3),
    "PermutationOperator": (np.array([2, 0, 1]),),
    "SparseAssembledOperator": (np.eye(3),),
    "CrossGramInverse": (np.ones(3),),
    "ZeroMorphism": (),
}
_CLASSES = {"TraceRestrictionOperator": TraceRestrictionOperator, "PermutationOperator": PermutationOperator, "SparseAssembledOperator": SparseAssembledOperator,
            "CrossGramInverse": CrossGramInverse, "ZeroMorphism": ZeroMorphism}


@pytest.mark.l0
@pytest.mark.parametrize("name", list(_CLASSES))
def test_g1d_each_leaf_requires_both_ends_and_admits_only_a_space(name: str) -> None:
    cls, datum = _CLASSES[name], _DATA[name]
    with pytest.raises(TypeError, match="missing 2 required keyword-only arguments: 'domain' and 'codomain'"):
        cls(*datum)
    with pytest.raises(TypeError, match="missing 1 required keyword-only argument: 'codomain'"):
        cls(*datum, domain=V)
    refusal = "mandatory end|demands BOTH spaces" if name == "ZeroMorphism" else "mandatory end"
    for bad in (None, "V", 3):
        with pytest.raises(TypeError, match=refusal):
            cls(*datum, domain=bad, codomain=bad)


@pytest.mark.l0
def test_g1d_a_stored_ends_operator_of_the_tree_that_a_subclass_defines_admits_only_a_space() -> None:
    class Probe(StoredEndsOperator):
        def apply(self, x, /):
            return x

    assert Probe(domain=V, codomain=W).codomain is W
    for bad in (None, "V", 3):
        with pytest.raises(TypeError, match="mandatory end"):
            Probe(domain=V, codomain=bad)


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


@pytest.mark.l0
def test_g1i_the_base_is_abstract_and_a_subclass_without_an_apply_is_too() -> None:
    assert inspect.isabstract(StoredEndsOperator) and StoredEndsOperator.__abstractmethods__ == frozenset({"apply"})
    with pytest.raises(TypeError, match="Can't instantiate abstract class"):
        StoredEndsOperator(domain=V, codomain=V)  # type: ignore[abstract]

    class WithoutApply(StoredEndsOperator): ...

    with pytest.raises(TypeError, match="Can't instantiate abstract class"):
        WithoutApply(domain=V, codomain=V)  # type: ignore[abstract]


@pytest.mark.l0
def test_g1j_a_spaceless_term_plus_a_placed_zero_is_a_one_term_sum_on_the_zeros_spaces_and_its_dual_keeps_them() -> None:
    total = DiagonalOperator(np.ones(3), shape=(3,), spans=(0,)) + ZeroMorphism(domain=V, codomain=V)
    if not (isinstance(total, OperatorSum) and len(total.terms) == 1):
        raise AssertionError(f"expected a one-term sum, got {total!r}")
    assert total.domain == V and total.codomain == V
    dual = total.dual()
    assert dual.domain == V.dual() and dual.codomain == V.dual()


@pytest.mark.l0
def test_g1j_the_identity_beside_a_placed_zero_is_the_component_on_the_zeros_space() -> None:
    total = IdentityOperator() + ZeroMorphism(domain=V, codomain=V)
    assert total == IdentityOperator().placed_on(V, V) and total.domain is V
    dual = total.dual()
    assert dual.domain == V.dual() and dual.codomain == V.dual()


@pytest.mark.l0
def test_g1j_a_sum_of_unlike_ends_is_refused() -> None:
    with pytest.raises(IncompatibleOperatorComposition, match="equal domains"):
        ZeroMorphism(domain=V, codomain=V) + ZeroMorphism(domain=W, codomain=V)


@pytest.mark.l0
def test_the_builders_pose_the_shape_the_operator_acts_on_and_refuse_an_axis_without_it() -> None:
    perm = permutation_on(np.array([3, 0, 2, 1]), axis=1, shape=(3, 4))
    assert perm.domain.shape == (3, 4) and perm.codomain.shape == (3, 4)
    gamma = trace_restriction_on(np.array([1, 4]), 5, axis=1, shape=(2, 5, 3))
    assert gamma.domain.shape == (2, 5, 3) and gamma.codomain.shape == (2, 2, 3)
    with pytest.raises(ValueError, match="along axis 1 the shape"):
        permutation_on(np.array([3, 0, 2, 1]), axis=1)
    with pytest.raises(ValueError, match="no extent 4 along axis 0"):
        permutation_on(np.array([3, 0, 2, 1]), shape=(5,))


_STENCIL = np.array([[1.0, 2.0, 0.0], [0.0, 3.0, 4.0]])


class _Assemblable(LinearOperator):
    """A leaf that emits the 2x3 stencil ``_STENCIL``, posed on the ends it is given (``None`` where it has none)."""

    def __init__(self, domain, codomain) -> None:
        self._ends = (domain, codomain)

    @property
    def domain(self):
        return self._ends[0]

    @property
    def codomain(self):
        return self._ends[1]

    def apply(self, x, /):
        return _STENCIL @ np.asarray(x, dtype=float)

    @property
    def is_assemblable(self) -> bool:
        return True

    def assembled_matrix(self, emit, /):
        return sparse.csr_array(_STENCIL)


@pytest.mark.l0
def test_g1k_assemble_refuses_an_operand_with_no_end_and_names_it() -> None:
    with pytest.raises(TypeError, match=r"assemble: _Assemblable has no domain"):
        assemble(_Assemblable(None, None))
    with pytest.raises(TypeError, match=r"assemble: _Assemblable has no codomain"):
        assemble(_Assemblable(V, None))


@pytest.mark.l0
def test_g1l_the_assembly_of_a_posed_operand_keeps_its_spaces_and_its_adjoint_is_the_transpose_between_them() -> None:
    posed = assemble(_Assemblable(V, W))
    assert posed.domain is V and posed.codomain is W
    assert np.array_equal(posed.apply(np.array([1.0, 1.0, 1.0])), _STENCIL.sum(axis=1))
    adjoint = posed.H
    assert adjoint.domain == W and adjoint.codomain == V
    assert np.array_equal(adjoint.apply(np.array([1.0, 0.5])), _STENCIL.T @ np.array([1.0, 0.5]))
    assert np.array_equal(adjoint.apply(np.array([1.0, 0.5])), np.array([1.0, 3.5, 2.0]))
    other = permutation_on(np.array([1, 0]))
    composed = other @ posed
    assert composed.domain == V and composed.codomain == W
    summed = posed + posed
    assert summed.domain == V and summed.codomain == W


@pytest.mark.l0
def test_g1h_the_identity_plus_p_minus_p_is_the_identity_placed_on_the_ends_of_p() -> None:
    p = permutation_on(np.array([2, 0, 1]))
    assert IdentityOperator() + p - p == IdentityOperator().placed_on(V, V)


@pytest.mark.l0
def test_g1h_the_ends_of_a_sum_are_the_pair_agreed_over_everything_that_entered_it() -> None:
    p, q = permutation_on(np.array([2, 0, 1])), permutation_on(np.array([1, 2, 0]))
    total = p + 2.0 * q
    assert isinstance(total, OperatorSum) and total.domain == V and total.codomain == V
    cancelled = DiagonalOperator(np.ones(3), shape=(3,), spans=(0,)) + p - p
    assert isinstance(cancelled, OperatorSum) and len(cancelled.terms) == 1 and cancelled.domain == V and cancelled.codomain == V
    zero = ZeroMorphism(domain=V, codomain=W) + ZeroMorphism(domain=V, codomain=W)
    assert zero.domain == V and zero.codomain == W
