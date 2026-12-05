"""Each method's realizer table is declared over the space that method hands it (issue #765, W1 unit N06, W19 and W57).

``RealizerTable[SpaceT, OpT]`` is generic in the space its realizers read, and every method holds its table as a bare
``ClassVar[RealizerTable]`` (pyright refuses a ``ClassVar`` that carries a type variable), so the checker accepts a
method that holds diffusion's table beside an SN method space: the link holds by the construction of each method. This
file is that construction's witness until the boundary-law campaign types the link (plan
``.claude/plans/boundary_law_ontology.md``): for each of the five methods, the space named in the table's declaration
is the type of the expression the method passes to ``boundary_realizers.realize``. Both sides are read from the source
(the table's annotation; the call in ``realize_boundary_role``), so neither is typed here by hand.
"""
from __future__ import annotations

import ast
import importlib
import inspect
import textwrap

import pytest

pytestmark = pytest.mark.foundation

METHODS = [
    ("orpheus.sn.problem", "SNProblem"),
    ("orpheus.diffusion.augmented_mesh", "DiffusionMesh"),
    ("orpheus.cp.solver", "CPMesh"),
    ("orpheus.mc.solver", "MCMesh"),
    ("orpheus.moc.geometry", "MOCMesh"),
]


def _name(node: ast.expr) -> str:
    """The class a type expression names: ``X``, ``"X"`` or ``m.X``."""
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value.rpartition(".")[2]
    if isinstance(node, ast.Name):
        return node.id
    if isinstance(node, ast.Attribute):
        return node.attr
    raise AssertionError(f"not a class name: {ast.dump(node)}")


def _table_constant(holder: type) -> tuple[str, str]:
    """The module and the name of the constant a holder's class body binds to ``boundary_realizers``."""
    for klass in holder.__mro__:
        if "boundary_realizers" not in vars(klass):
            continue
        tree = ast.parse(inspect.getsource(importlib.import_module(klass.__module__)))
        body = next(n for n in ast.walk(tree) if isinstance(n, ast.ClassDef) and n.name == klass.__name__).body
        value = next(n.value for n in body if isinstance(n, ast.AnnAssign) and isinstance(n.target, ast.Name)
                     and n.target.id == "boundary_realizers" and n.value is not None)
        constant = _name(value)
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom):
                for alias in node.names:
                    if (alias.asname or alias.name) == constant:
                        package = klass.__module__.rpartition(".")[0] if node.level else None
                        return importlib.import_module("." * node.level + (node.module or ""), package).__name__, alias.name
        return klass.__module__, constant
    raise AssertionError(f"{holder.__name__} binds no boundary_realizers")


def _declared_space(module: str, constant: str) -> str:
    """The first type argument of the table constant's annotation, ``RealizerTable[<space>, <operator>]``."""
    tree = ast.parse(inspect.getsource(importlib.import_module(module)))
    for node in tree.body:
        if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name) and node.target.id == constant:
            annotation = node.annotation
            assert isinstance(annotation, ast.Subscript) and _name(annotation.value) == "RealizerTable", ast.dump(annotation)
            assert isinstance(annotation.slice, ast.Tuple) and len(annotation.slice.elts) == 2, ast.dump(annotation)
            return _name(annotation.slice.elts[0])
    raise AssertionError(f"{module}.{constant} has no annotated declaration")


def _handed_space(holder: type) -> str:
    """The type of the third argument of ``self.boundary_realizers.realize(...)`` in ``realize_boundary_role``.

    Three shapes are read, and any other fails here so that a new one is added on purpose: ``self`` (the holder),
    ``self.<property>`` (the property's return annotation) and a local bound by ``<Class>.<constructor>(...)``.
    """
    function = ast.parse(textwrap.dedent(inspect.getsource(holder.realize_boundary_role))).body[0]
    assert isinstance(function, ast.FunctionDef)
    calls = [n for n in ast.walk(function) if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
             and n.func.attr == "realize" and isinstance(n.func.value, ast.Attribute) and n.func.value.attr == "boundary_realizers"]
    assert len(calls) == 1 and len(calls[0].args) == 3, f"{holder.__name__}.realize_boundary_role: one realize call with three arguments"
    handed = calls[0].args[2]
    if isinstance(handed, ast.Name) and handed.id == "self":
        return holder.__name__
    if isinstance(handed, ast.Attribute) and isinstance(handed.value, ast.Name) and handed.value.id == "self":
        attribute = inspect.getattr_static(holder, handed.attr)
        getter = attribute.fget if isinstance(attribute, property) else getattr(attribute, "func", None)
        assert getter is not None, f"{holder.__name__}.{handed.attr} is not a property"
        definition = ast.parse(textwrap.dedent(inspect.getsource(getter))).body[0]
        assert isinstance(definition, ast.FunctionDef) and definition.returns is not None, f"{holder.__name__}.{handed.attr} declares no return type"
        return _name(definition.returns)
    if isinstance(handed, ast.Name):
        bound = [n.value for n in ast.walk(function) if isinstance(n, ast.Assign)
                 and any(isinstance(t, ast.Name) and t.id == handed.id for t in n.targets)]
        assert len(bound) == 1 and isinstance(bound[0], ast.Call) and isinstance(bound[0].func, ast.Attribute), handed.id
        return _name(bound[0].func.value)
    raise AssertionError(f"{holder.__name__}: an unread shape of the handed space, {ast.dump(handed)}")


@pytest.mark.parametrize("module,name", METHODS)
def test_the_table_is_declared_over_the_space_its_method_hands_it(module: str, name: str) -> None:
    """The typed link the checker cannot see. Mutation: bind another method's table in the class body
    (``SNProblem.boundary_realizers = DIFFUSION_REALIZERS``), so the declared space is ``DiffusionMethodSpace``
    and the handed one ``SNMethodSpace``."""
    holder = getattr(importlib.import_module(module), name)
    table_module, constant = _table_constant(holder)
    assert holder.boundary_realizers is getattr(importlib.import_module(table_module), constant)
    assert _declared_space(table_module, constant) == _handed_space(holder), (table_module, constant)


def test_the_five_methods_hold_five_tables() -> None:
    """No table serves two methods. Mutation: the same as above (two holders then share one table)."""
    tables = [getattr(importlib.import_module(m), n).boundary_realizers for m, n in METHODS]
    assert len({id(t) for t in tables}) == len(METHODS), [t.method for t in tables]
