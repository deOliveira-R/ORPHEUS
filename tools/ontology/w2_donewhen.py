"""The done-when script of the operator-ends wave (W2a): one row per measurable end state, each read from the tree.

Run it from a directory outside the repository, naming the tree to read::

    ORPHEUS_TREE=<tree root> <python> -I <tree root>/tools/ontology/w2_donewhen.py

It prints one line per row, ``<id> | <reading> | <status>``, then the record lines, and exits 0 (every row of the build
list is MET), 1 (one is MISSED) or 2 (``CONTROL FAILED <row>``: a planted positive control was not found by its predicate;
2 takes precedence). The status is ``MET``, ``MISSED`` or ``OWNED`` (a row of the hypothesis, printed with its reading and
never a target of the build list) and, on the record lines, ``RECORD``.

The instruments are ``tests/_harness/operator_ends.py`` (the walker, the verdict function, the end-pattern table, the
shortcut table); this script prints what they read. The module level imports only the standard library: the entry puts the
tree at ``sys.path[0]`` before the first import of ``orpheus``, which happens inside the entry's tree check.

Hard and record. The rows (the classes reached, the verdict of each, the three planted controls, the leaking set of the
shortcut table) are pinned by ``tests/gates/tools/test_w2_donewhen.py`` and ``tests/gates/numerics/test_operator_ends.py``.
The INSTANCE counts of the population are a record: the fixtures the harness reads by import are rewritten by later units
of another lane. They are printed as ``REC`` lines and held by the literal ``RECORD`` of the harness, which one command
re-records in place (a unit that moves them runs it, and commits the harness)::

    ORPHEUS_TREE=<tree root> <python> -I <tree root>/tools/ontology/w2_donewhen.py --record
"""
from __future__ import annotations

import ast
import dataclasses
import importlib
import os
import pathlib
import re
import sys
from collections.abc import Callable, Iterator
from typing import Any

HARNESS = "tests._harness.operator_ends"
NUMERICS = "orpheus/numerics"
SCAN_ROOTS = ("orpheus", "tests", "tools")
ASSIGNED = frozenset({"_domain", "_codomain"})
TARGET_ASSIGNERS = frozenset({"CoupledOperator", "SystemRestrictionOperator"})
TARGET_STORED_ENDS = frozenset({"SparseAssembledOperator", "PermutationOperator", "TraceRestrictionOperator", "CrossGramInverse", "ZeroMorphism"})
TARGET_NO_ENDS = 3
TARGET_CANONICAL = frozenset({"IdentityOperator", "ZeroOperator"})
SHORTCUT_TARGET = frozenset({"S1", "S4", "S21", "S22", "S23"})

#: The owned rows that no tracked instrument reads (the hypothesis of A3 and A5): printed without a number, the readings being the
#: prototype's. DW-A7, DW-A9 and DW-A10 are read below.
OWNED = (
    ("DW-A6", "SA-6 and NM-3: the strict xfail rows that the one adjoint flips (owned by the prototype, not read here)"),
    ("DW-A8", "test_dual_metric.py under the unified refusal predicate (owned by the prototype, not read here)"),
    ("DW-A11", "the ported shortcut gate, test_shortcut_prediction.py (owned by the prototype, not read here)"),
)


def harness() -> Any:
    """The instrument module, imported at first use (the tree is on ``sys.path`` by then)."""
    return importlib.import_module(HARNESS)


# ── the AST readers (DW-A3, DW-A5) ────────────────────────────────────────────────────────────────────────────────────


def parse_tree(root: pathlib.Path) -> dict[str, ast.Module]:
    """Every ``.py`` under ``orpheus/``, ``tests/`` and ``tools/`` of ``root``, parsed, keyed by repository path."""
    if not isinstance(root, pathlib.Path):
        raise TypeError(f"parse_tree: root must be a pathlib.Path, got {type(root).__name__}")
    out: dict[str, ast.Module] = {}
    for top in SCAN_ROOTS:
        base = root / top
        if not base.is_dir():
            raise ValueError(f"parse_tree: {base} is not a directory")
        for path in sorted(base.rglob("*.py")):
            if "__pycache__" in path.parts:
                continue
            out[path.relative_to(root).as_posix()] = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    return out


def _require_module(module: Any, reader: str) -> None:
    if not isinstance(module, ast.Module):
        raise TypeError(f"{reader}: expected a parsed module (ast.Module), got {type(module).__name__}")


def _classes(module: ast.Module) -> Iterator[ast.ClassDef]:
    return (n for n in ast.walk(module) if isinstance(n, ast.ClassDef))


def _own_nodes(cls: ast.ClassDef) -> Iterator[ast.AST]:
    """The nodes of a class body, not descending into a nested class."""
    stack: list[ast.AST] = list(cls.body)
    while stack:
        node = stack.pop()
        if isinstance(node, ast.ClassDef):
            continue
        yield node
        for child in ast.iter_child_nodes(node):
            if not isinstance(child, ast.ClassDef):
                stack.append(child)


def _targets(node: ast.AST) -> list[ast.expr]:
    if isinstance(node, ast.Assign):
        return list(node.targets)
    if isinstance(node, (ast.AnnAssign, ast.AugAssign)):
        return [node.target]
    return []


def hand_assigners(module: ast.Module) -> list[str]:
    """The classes of a module whose body assigns ``self._domain`` or ``self._codomain`` (any method, any assignment form)."""
    _require_module(module, "hand_assigners")
    found = []
    for cls in _classes(module):
        for node in _own_nodes(cls):
            for target in _targets(node):
                for part in ast.walk(target):
                    if (isinstance(part, ast.Attribute) and part.attr in ASSIGNED
                            and isinstance(part.value, ast.Name) and part.value.id == "self"):
                        found.append(cls.name)
                        break
                else:
                    continue
                break
            else:
                continue
            break
    return found


def _base_name(base: ast.expr) -> str | None:
    while isinstance(base, ast.Subscript):
        base = base.value
    if isinstance(base, ast.Name):
        return base.id
    if isinstance(base, ast.Attribute):
        return base.attr
    return None


def stored_ends_subclasses(module: ast.Module) -> list[str]:
    """The classes of a module with ``StoredEndsOperator`` among their bases (the base's own definition is not a subclass of itself)."""
    _require_module(module, "stored_ends_subclasses")
    return [c.name for c in _classes(module) if any(_base_name(b) == "StoredEndsOperator" for b in c.bases)]


def _names_constant_multiplier(node: ast.AST) -> bool:
    return (isinstance(node, ast.Name) and node.id == "ConstantMultiplier") or (isinstance(node, ast.Attribute) and node.attr == "ConstantMultiplier")


def constant_multiplier_sites(module: ast.Module) -> tuple[int, int]:
    """``(class definitions of ConstantMultiplier, isinstance or issubclass readers that name it)`` in a module."""
    _require_module(module, "constant_multiplier_sites")
    definitions = sum(1 for c in _classes(module) if c.name == "ConstantMultiplier")
    readers = 0
    for node in ast.walk(module):
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in ("isinstance", "issubclass")
                and len(node.args) == 2
                and any(_names_constant_multiplier(n) for n in ast.walk(node.args[1]))):
            readers += 1
    return definitions, readers


# ── the rows ──────────────────────────────────────────────────────────────────────────────────────────────────────────


@dataclasses.dataclass
class Context:
    """What the rows read: the tree's parsed sources and, built once, the harness's population, verdicts and shortcut table."""

    root: pathlib.Path
    sources: dict[str, ast.Module]
    population: Any
    verdicts: dict[str, str]
    shortcuts: list[Any]

    def __post_init__(self) -> None:
        if not isinstance(self.root, pathlib.Path) or not self.root.is_dir():
            raise ValueError(f"Context: root must be an existing directory, got {self.root!r}")
        if not self.sources:
            raise ValueError("Context: the parsed sources of the tree are empty")


@dataclasses.dataclass(frozen=True)
class Row:
    id: str
    read: Callable[[Context], tuple[str, bool]]      # (reading, at target)
    control: Callable[[Context], bool]               # True when the planted positive control is found

    def __post_init__(self) -> None:
        if not re.fullmatch(r"DW-A[1-9][0-9]*", self.id):
            raise ValueError(f"Row: id must read DW-A<number>, got {self.id!r}")
        if not (callable(self.read) and callable(self.control)):
            raise TypeError(f"Row {self.id}: read and control must be callable")


def _counts(counts: dict[str, int]) -> str:
    return ", ".join(f"{name} {n}" for name, n in counts.items())


def read_a1(ctx: Context) -> tuple[str, bool]:
    H = harness()
    concrete = H.concrete_class_names()
    reached = set(ctx.verdicts) & concrete
    missing = sorted(concrete - reached)
    text = (f"{len(reached)} of {len(concrete)} concrete classes reached, not reached: {', '.join(missing) if missing else 'none'}; "
            f"all {len(ctx.verdicts)}: {_counts(H.verdict_counts(ctx.verdicts))}; "
            f"numerics/ {len(H.numerics_class_names())}: {_counts(H.verdict_counts(ctx.verdicts, H.numerics_class_names()))}")
    return text, not missing


def control_a1(ctx: Context) -> bool:
    return all(want == got for _, want, got in harness().planted_verdicts(ctx.population))


def _classes_by_name() -> dict[str, type]:
    return {c.__qualname__: c for c in harness().all_operator_classes()}


def read_a2(ctx: Context) -> tuple[str, bool]:
    names = harness().no_ends_class_names(ctx.verdicts, _classes_by_name())
    n_no_ends = sum(1 for v in ctx.verdicts.values() if v == "no ends")
    return f"{len(names)} of {n_no_ends} no-ends classes await no ends: {', '.join(names)}", len(names) <= TARGET_NO_ENDS


def control_a2(ctx: Context) -> bool:
    H = harness()
    classes = dict(_classes_by_name())
    verdicts = dict(ctx.verdicts)
    base = H.no_ends_class_names(verdicts, classes)
    planted = H.planted_class("PlantedNoEnds")
    pointwise = H.planted_class("PlantedPointwise", base=H.numerics_operator.PointwiseOperator)
    classes.update(PlantedNoEnds=planted, PlantedPointwise=pointwise)
    verdicts.update(PlantedNoEnds="no ends", PlantedPointwise="no ends")
    after = H.no_ends_class_names(verdicts, classes)
    return len(after) == len(base) + 1 and "PlantedNoEnds" in after and "PlantedPointwise" not in after


def _numerics(ctx: Context) -> dict[str, ast.Module]:
    return {p: m for p, m in ctx.sources.items() if p.startswith(NUMERICS + "/")}


def read_a3(ctx: Context) -> tuple[str, bool]:
    assigners = sorted({n for m in _numerics(ctx).values() for n in hand_assigners(m)})
    stored = sorted({n for m in _numerics(ctx).values() for n in stored_ends_subclasses(m)})
    text = f"hand-assigning {len(assigners)}: {', '.join(assigners)}; subclasses of StoredEndsOperator in numerics/ {len(stored)}" + (f": {', '.join(stored)}" if stored else "")
    return text, frozenset(assigners) == TARGET_ASSIGNERS and frozenset(stored) == TARGET_STORED_ENDS


PLANTED_ASSIGNER = "class Planted:\n    def __init__(self, d):\n        self._domain = d\n"


def control_a3(ctx: Context) -> bool:
    real = {n for m in _numerics(ctx).values() for n in hand_assigners(m)}
    planted = set(hand_assigners(ast.parse(PLANTED_ASSIGNER)))
    return planted == {"Planted"} and len(real | planted) == len(real) + 1 and stored_ends_subclasses(
        ast.parse("class P(StoredEndsOperator):\n    pass\n")) == ["P"]


def read_a4(ctx: Context) -> tuple[str, bool]:
    got = harness().sum_law_reading(lambda a, b: a + b)
    text = "; ".join(f"{label}: {reading}" for label, reading in got.items())
    ok = (got["I + A"].startswith("refused (IncompatibleOperatorComposition)") and got["Ab + I"].startswith("refused (IncompatibleOperatorComposition)")
          and got["0 + A"].startswith("built") and got["I + B"].startswith("built"))
    return text, ok


def control_a4(ctx: Context) -> bool:
    H = harness()
    Incompatible = H.numerics_operator.IncompatibleOperatorComposition

    def refuses_first_two(a: Any, b: Any) -> Any:
        if isinstance(a, H.IdentityOperator) and not _same_space(a, b) or isinstance(b, H.IdentityOperator) and not _same_space(b, a):
            raise Incompatible("planted refusal")
        return a + b

    got = H.sum_law_reading(refuses_first_two)
    accepts = H.sum_law_reading(lambda a, b: a + b)
    return (got["I + A"].startswith("refused (") and got["Ab + I"].startswith("refused (") and got["0 + A"].startswith("built")
            and got["I + B"].startswith("built") and not accepts["I + A"].startswith("refused ("))


def _same_space(identity: Any, other: Any) -> bool:
    return other.domain == other.codomain


def read_a5(ctx: Context) -> tuple[str, bool]:
    defs = readers = 0
    for module in ctx.sources.values():
        d, r = constant_multiplier_sites(module)
        defs, readers = defs + d, readers + r
    return f"ConstantMultiplier: {defs} class definition, {readers} isinstance readers (orpheus/, tests/, tools/)", defs == 0 and readers == 0


def control_a5(ctx: Context) -> bool:
    planted = ast.parse("class ConstantMultiplier:\n    pass\n\ndef f(x):\n    return isinstance(x, ConstantMultiplier)\n\ndef g(x, m):\n    return isinstance(x, m.ConstantMultiplier)\n")
    return constant_multiplier_sites(planted) == (1, 2)


def read_a12(ctx: Context) -> tuple[str, bool]:
    H = harness()
    base = getattr(H.numerics_operator, "CanonicalMap", None)
    if base is None:
        return "0 classes under concept canonical_map (CanonicalMap does not exist)", False
    names = H.members_under(base, H.all_operator_classes())
    return f"{len(names)} classes under CanonicalMap: {', '.join(names)}", frozenset(names) == TARGET_CANONICAL


def control_a12(ctx: Context) -> bool:
    H = harness()
    head = H.planted_class("PlantedCanonicalMap", ends_none=False)
    members = [H.planted_class(n, base=head, ends_none=False) for n in ("PlantedIdentity", "PlantedZero", "PlantedThird")]
    return H.members_under(head, [head, *members]) == ["PlantedIdentity", "PlantedThird", "PlantedZero"]


def read_a7(ctx: Context) -> str:
    got = harness().across_pairing(ctx.population)
    return (f"across-pairing instances (codomain == domain.dual()) are of the classes {', '.join(got['by_class'])}; "
            f"the adjoint builds on {'every one' if got['h_built'] == got['n'] else 'only some'} of them, no refusal exists")


def read_a10(ctx: Context) -> str:
    got = harness().leaking_operator_reading()
    if not got["h_builds"]:
        return f"the #705 control: A.H of a leaking operator is refused ({got['refusal']})"
    return (f"the #705 control: A.H of a leaking operator builds, A.H.H is A: {got['double_adjoint_is_stored']}, the computed double adjoint "
            f"differs from A by {got['deviation']:.2f} (relative)")


def read_a9(ctx: Context) -> tuple[str, bool]:
    H = harness()
    leaking = sorted(H.leaking_sites(ctx.shortcuts, "codomain_side"), key=lambda s: int(s[1:]))
    pair = sorted(H.PULLBACK_PAIR, key=lambda s: int(s[1:]))
    return (f"shortcut table, codomain-side live block, singular space: inexact {', '.join(leaking)}; {', '.join(pair)} (the stored pullback pair) "
            "recorded and excluded"), frozenset(leaking) == SHORTCUT_TARGET


BUILD_ROWS = (
    Row("DW-A1", read_a1, control_a1),
    Row("DW-A2", read_a2, control_a2),
    Row("DW-A3", read_a3, control_a3),
    Row("DW-A4", read_a4, control_a4),
    Row("DW-A5", read_a5, control_a5),
    Row("DW-A12", read_a12, control_a12),
)
#: DW-A1 is a RECORD of today's reading: its target is "every concrete class reached", the readings are pinned by the gate.


def _number(row_id: str) -> int:
    return int(row_id.rsplit("A", 1)[1])


def run(root: pathlib.Path, rows: tuple[Row, ...] = BUILD_ROWS, population: Any = None, shortcuts: list[Any] | None = None) -> tuple[list[str], int]:
    """Read every row on ``root`` and return the printed lines and the exit code. ``population`` and ``shortcuts`` are the
    instruments' readings when the caller has them already (the gates reuse one build of each)."""
    H = harness()
    population = H.build_population() if population is None else population
    shortcuts = H.shortcut_table() if shortcuts is None else shortcuts
    ctx = Context(root, parse_tree(root), population, H.class_verdicts(population), shortcuts)
    keyed: list[tuple[int, str]] = []
    lost: list[str] = []
    red = False
    for row in rows:
        reading, at_target = row.read(ctx)
        if not row.control(ctx):
            lost.append(row.id)
        keyed.append((_number(row.id), f"{row.id} | {reading} | {'MET' if at_target else 'MISSED'}"))
        red = red or not at_target
    for row_id, reading in OWNED:
        keyed.append((_number(row_id), f"{row_id} | {reading} | OWNED"))
    keyed.append((9, f"DW-A9 | {read_a9(ctx)[0]} | OWNED"))
    keyed.append((7, f"DW-A7 | {read_a7(ctx)} | OWNED"))
    keyed.append((10, f"DW-A10 | {read_a10(ctx)} | OWNED"))
    lines = [line for _, line in sorted(keyed)]
    lines += H.render_record(H.measure_record(ctx.population))
    lines += [f"CONTROL FAILED {row_id}" for row_id in lost]
    return lines, (2 if lost else (1 if red else 0))


def enter(argv: list[str]) -> int:
    """The script entry: put ``ORPHEUS_TREE`` first on the path, check that ``orpheus`` resolves under it, run."""
    named = os.environ.get("ORPHEUS_TREE", "")
    if not named:
        print("CONTROL FAILED tree: ORPHEUS_TREE names no directory")
        return 2
    root = pathlib.Path(named).resolve()
    sys.path.insert(0, str(root))
    try:
        import orpheus
    except ImportError as error:
        print(f"CONTROL FAILED tree: orpheus does not import ({error})")
        return 2
    resolved = pathlib.Path(orpheus.__file__ or "").resolve()
    print(f"orpheus.__file__ = {resolved}")
    if root not in resolved.parents:
        print(f"CONTROL FAILED tree: {resolved} does not lie under {root}")
        return 2
    if argv == ["--record"]:
        H = harness()
        H.write_record(H.measure_record(H.build_population()), H.__file__)
        print(f"re-recorded the RECORD block of {H.__file__}")
        return 0
    if argv:
        print(f"unknown arguments {argv!r}; the only option is --record")
        return 2
    lines, code = run(root)
    print("\n".join(lines))
    return code


if __name__ == "__main__":
    sys.exit(enter(sys.argv[1:]))
