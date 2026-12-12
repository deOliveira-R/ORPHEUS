r"""Source-text predicates the N11a gates share (spec 7.12). Not a test module: every function RETURNS data or raises, and none is collected.

Every predicate is a pure function of a source text (an ``ast``), so that its positive control is the same function run on a COPY of the text with the forbidden definition appended or a
body replaced. A helper module of a gate directory raises (``python -O`` strips a bare ``assert``); the collected files assert.
"""

from __future__ import annotations

import ast
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[4]
ORPHEUS = ROOT / "orpheus"


def fail(message: str) -> None:
    """Fail the running gate by name (an explicit ``pytest.fail``, which survives ``python -O`` where a bare ``assert`` of a helper does not)."""
    pytest.fail(message, pytrace=False)


def read(relative: str) -> str:
    """The text of ``orpheus/<relative>`` of the tree under test."""
    path = ORPHEUS / relative
    if not path.is_file():
        raise FileNotFoundError(f"{path} is not a file of the tree under test")
    return path.read_text()


def parse(text: str) -> ast.Module:
    return ast.parse(text)


def klass(tree: ast.AST, name: str) -> ast.ClassDef:
    found = [n for n in ast.walk(tree) if isinstance(n, ast.ClassDef) and n.name == name]
    if len(found) != 1:
        raise LookupError(f"class {name}: {len(found)} definitions, expected 1")
    return found[0]


def method(cls: ast.ClassDef, name: str) -> ast.FunctionDef:
    found = [n for n in cls.body if isinstance(n, ast.FunctionDef) and n.name == name]
    if len(found) != 1:
        raise LookupError(f"{cls.name}.{name}: {len(found)} definitions in the class body, expected 1")
    return found[0]


def defines(cls: ast.ClassDef, name: str) -> bool:
    return any(isinstance(n, ast.FunctionDef) and n.name == name for n in cls.body)


def names_in(node: ast.AST) -> set[str]:
    """Every identifier (a ``Name`` id or an ``Attribute`` attr) read or called inside ``node``."""
    out: set[str] = set()
    for n in ast.walk(node):
        if isinstance(n, ast.Name):
            out.add(n.id)
        elif isinstance(n, ast.Attribute):
            out.add(n.attr)
    return out


def called_names(node: ast.AST) -> list[str]:
    """The name or attribute of every call inside ``node``, in walk order."""
    out: list[str] = []
    for n in ast.walk(node):
        if isinstance(n, ast.Call):
            f = n.func
            out.append(f.attr if isinstance(f, ast.Attribute) else getattr(f, "id", "<expr>"))
    return out


def calls_of(node: ast.AST, attr: str) -> list[ast.Call]:
    """The calls ``<expr>.<attr>(...)`` inside ``node``."""
    return [n for n in ast.walk(node) if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and n.func.attr == attr]


def with_function_appended(text: str, source: str) -> str:
    """A copy of ``text`` with the module-level ``source`` appended (the planted forbidden definition of a positive control)."""
    return text + "\n\n" + source + "\n"


def with_method_replaced(text: str, class_name: str, method_name: str, body_source: str) -> str:
    """A copy of ``text`` in which ``class_name.method_name`` has the body ``body_source`` (a statement list) and the signature kept."""
    tree = parse(text)
    fn = method(klass(tree, class_name), method_name)
    fn.body = parse(body_source).body
    return ast.unparse(ast.fix_missing_locations(tree))


def with_statement_appended_to_method(text: str, class_name: str, method_name: str, statement: str) -> str:
    """A copy of ``text`` with one statement appended to the body of ``class_name.method_name`` (the planted violation of a positive control)."""
    tree = parse(text)
    fn = method(klass(tree, class_name), method_name)
    fn.body = [*fn.body, *parse(statement).body]
    return ast.unparse(ast.fix_missing_locations(tree))


def label_rule_spellings(tree: ast.AST) -> int:
    """The spellings of the per-summand label rule: ``BitAnd`` nodes of which EITHER operand is a call of ``.factor_labels()`` (the operands in either order)."""
    n = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.BitAnd):
            for side in (node.left, node.right):
                if isinstance(side, ast.Call) and isinstance(side.func, ast.Attribute) and side.func.attr == "factor_labels":
                    n += 1
                    break
    return n


def contraction_bodies(tree: ast.AST) -> list[tuple[str, int]]:
    """The ``np.sum(<a> * <b>)`` bodies (a call of ``sum`` on the name ``np`` whose argument is a product), as ``(enclosing function, line)``."""
    out: list[tuple[str, int]] = []
    for fn in ast.walk(tree):
        if isinstance(fn, ast.FunctionDef):
            for n in ast.walk(fn):
                if (
                    isinstance(n, ast.Call)
                    and isinstance(n.func, ast.Attribute)
                    and n.func.attr == "sum"
                    and isinstance(n.func.value, ast.Name)
                    and n.func.value.id == "np"
                    and n.args
                    and isinstance(n.args[0], ast.BinOp)
                    and isinstance(n.args[0].op, ast.Mult)
                ):
                    out.append((fn.name, n.lineno))
    return sorted(set(out), key=lambda t: t[1])


def raises_with_text(tree: ast.AST, fragment: str) -> list[tuple[int, str]]:
    """The ``raise`` statements whose message source holds ``fragment`` (a literal piece of an f-string or a string), as ``(line, innermost enclosing function)``, one entry per statement."""
    found: dict[int, str] = {}
    for fn in ast.walk(tree):
        if isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
            for n in ast.walk(fn):
                if isinstance(n, ast.Raise) and n.exc is not None and fragment in ast.unparse(n.exc):
                    found[n.lineno] = fn.name
    return sorted(found.items())
