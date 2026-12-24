"""The done-when script of the operator-ends wave (W2a): one row per measurable end state, each read from the tree.

Run it from a directory outside the repository, naming the tree to read::

    ORPHEUS_TREE=<tree root> <python> -I <tree root>/tools/ontology/w2_donewhen.py

It prints one line per row, ``<id> | <reading> | <status>``, then the census and record lines, and exits 0 (every row of the build
list is MET), 1 (one is MISSED) or 2 (``CONTROL FAILED <row>``: a planted control was not found by its predicate; 2 takes
precedence). The status is ``MET``, ``MISSED`` or ``OWNED`` (a row of the hypothesis, printed with its reading and never a target of
the build list), ``MEASURED`` on the census line and ``RECORD`` on the record lines.

The rows, the entry and the exit law are the shared core ``tools/ontology/donewhen.py`` (the geometry wave's contract: a scan, a
target, a planted control with an expected count and members). The instruments are ``tests/_harness/operator_ends.py`` (the walker,
the verdict function, the ledger of end patterns and wrapper laws, the shortcut table); this script prints what they read. The
module level imports only the standard library: the core is imported by ``_core`` for the length of the import, and the harness
inside the functions that read it, after the entry has put the tree at ``sys.path[0]``.

Hard and record. The rows (the classes reached, the verdict of each, the planted controls, the leaking set of the shortcut table)
are pinned by ``tests/gates/tools/test_w2_donewhen.py`` and ``tests/gates/tools/test_operator_ends.py``. The OBJECT counts of the
population (the walker keys by ``id()``, so an object is counted once whatever its content) are a record: the fixtures the harness
reads by import are rewritten by later units of another lane. They are printed as ``REC`` lines and held by the literal ``RECORD``
of the harness, which one command re-records in place and prints the lines that moved (a unit that moves them runs it and commits
the harness)::

    ORPHEUS_TREE=<tree root> <python> -I <tree root>/tools/ontology/w2_donewhen.py --record
"""
from __future__ import annotations

import ast
import dataclasses
import functools
import pathlib
import re
import sys
from collections.abc import Iterator
from typing import Any

NUMERICS = "orpheus/numerics"
SCAN_ROOTS = ("orpheus", "tests", "tools")
ASSIGNED = frozenset({"_domain", "_codomain"})
#: The three classes that still hand-assign their ends after unit A1: the two of W2b, and the sum, whose ends are the pair agreed over everything that entered it
#: (an absorbed zero included), so they are stored and are no function of its terms; it takes the one mechanism with the placement of unit A2.
TARGET_ASSIGNERS = frozenset({"CoupledOperator", "SystemRestrictionOperator", "OperatorSum"})
TARGET_STORED_ENDS = frozenset({"SparseAssembledOperator", "PermutationOperator", "TraceRestrictionOperator", "CrossGramInverse", "ZeroMorphism"})
TARGET_NO_ENDS = frozenset({"RadialCharacteristicReconstruction", "TensorProductOperator", "RankOneOperator"})
TARGET_CANONICAL = frozenset({"IdentityOperator", "ZeroOperator"})
SHORTCUT_TARGET = frozenset({"refused S1", "refused S4", "refused S21", "refused S22", "refused S23"})

#: The test files the owned rows A6, A8 and A11 (A11 a target since A5b) read (parsed by the scan, never run: a count of the markers the files carry).
SA6_FILE, NM3_FILE = "tests/gates/sn/test_true_ends_step_a.py", "tests/gates/numerics/test_true_ends_member_seam.py"
DUAL_METRIC_FILE, SHORTCUT_FILE = "tests/gates/numerics/test_dual_metric.py", "tests/gates/numerics/test_shortcut_prediction.py"


@functools.cache
def _core() -> Any:
    """The shared core (``tools/ontology/donewhen.py``), imported from the tree this script belongs to; the tree is on the path for
    the import only, so ``enter`` is the first to put ``ORPHEUS_TREE`` at ``sys.path[0]``."""
    here = str(pathlib.Path(__file__).resolve().parents[2])
    sys.path.insert(0, here)
    try:
        from tools.ontology import donewhen
    finally:
        sys.path.remove(here)
    return donewhen


def harness() -> Any:
    """The instrument module, imported at first use (the tree is on ``sys.path`` by then)."""
    import tests._harness.operator_ends as module

    return module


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
    verdicts: dict[str, Any]
    shortcuts: list[Any]

    def __post_init__(self) -> None:
        if not isinstance(self.root, pathlib.Path) or not self.root.is_dir():
            raise ValueError(f"Context: root must be an existing directory, got {self.root!r}")
        if not self.sources:
            raise ValueError("Context: the parsed sources of the tree are empty")


def _reading(count: int, members: Any = (), census: Any = ()) -> Any:
    return _core().Reading(count, tuple(members), tuple(census))


def _counts(census: Any, prefix: str) -> str:
    return ", ".join(f"{name[len(prefix):]} {n}" for name, n in census if name.startswith(prefix))


def scan_a1(ctx: Context) -> Any:
    H = harness()
    concrete = H.concrete_class_names()
    missing = sorted(concrete - set(ctx.verdicts))
    readings = H.class_readings(ctx.population)
    census = [("concrete", len(concrete)), ("numerics", len(H.numerics_class_names())),
              ("with off-square objects", sum(1 for _, k, _ in readings.values() if k)),
              ("off the square, objects", sum(k for _, k, _ in readings.values())),
              ("hub-less objects", sum(H.hubless_counts(ctx.population).values())), ("hub-less classes", len(H.hubless_counts(ctx.population)))]
    census += [(f"all:{k}", n) for k, n in H.verdict_counts(ctx.verdicts).items()]
    census += [(f"numerics:{k}", n) for k, n in H.verdict_counts(ctx.verdicts, H.numerics_class_names()).items()]
    return _reading(len(concrete) - len(missing), missing, census)


def render_a1(r: Any) -> str:
    sizes = dict(r.census)
    return (f"{r.count} of {sizes['concrete']} concrete classes reached, not reached: {', '.join(r.members) if r.members else 'none'}; "
            f"all {sum(n for k, n in r.census if k.startswith('all:'))}: {_counts(r.census, 'all:')}; "
            f"numerics/ {sizes['numerics']}: {_counts(r.census, 'numerics:')}; "
            f"on-square verdicts, off-square alone when no object is on the square; {sizes['with off-square objects']} classes have objects off the square "
            f"({sizes['off the square, objects']} objects); {sizes['hub-less objects']} objects of {sizes['hub-less classes']} classes are built outside every hub "
            "and set no verdict")


def control_a1(ctx: Context) -> Any:
    """The planted verdicts read as planted: the count is how many do, the members are the ones that do not (none)."""
    got = harness().planted_verdicts(ctx.population)
    return _reading(sum(1 for _, want, read in got if want == read), [what for what, want, read in got if want != read])


def _classes_by_name() -> dict[str, type]:
    return {c.__qualname__: c for c in harness().all_operator_classes()}


def scan_a2(ctx: Context) -> Any:
    names = harness().no_ends_class_names(ctx.verdicts, _classes_by_name())
    n_no_ends = sum(1 for v in ctx.verdicts.values() if v is harness().Verdict.NO_ENDS)
    return _reading(len(names), names, [("no ends classes", n_no_ends)])


def render_a2(r: Any) -> str:
    return f"{r.count} of {dict(r.census)['no ends classes']} no-ends classes await no ends: {', '.join(r.members)}"


def control_a2(ctx: Context) -> Any:
    """Plant a class with literal ``None`` ends (found as one more) and a ``PointwiseOperator`` subclass (not counted)."""
    H = harness()
    classes = dict(_classes_by_name())
    verdicts = dict(ctx.verdicts)
    base = H.no_ends_class_names(verdicts, classes)
    classes.update(PlantedNoEnds=H.planted_class("PlantedNoEnds"),
                   PlantedPointwise=H.planted_class("PlantedPointwise", base=H.numerics_operator.PointwiseOperator))
    verdicts.update(PlantedNoEnds=H.Verdict.NO_ENDS, PlantedPointwise=H.Verdict.NO_ENDS)
    added = sorted(set(H.no_ends_class_names(verdicts, classes)) - set(base))
    return _reading(len(added), added)


def _numerics(ctx: Context) -> dict[str, ast.Module]:
    return {p: m for p, m in ctx.sources.items() if p.startswith(NUMERICS + "/")}


def scan_a3(ctx: Context) -> Any:
    assigners = sorted({n for m in _numerics(ctx).values() for n in hand_assigners(m)})
    stored = sorted({n for m in _numerics(ctx).values() for n in stored_ends_subclasses(m)})
    return _reading(len(assigners), [f"assigner {n}" for n in assigners] + [f"stored {n}" for n in stored])


def render_a3(r: Any) -> str:
    assigners = [m[len("assigner "):] for m in r.members if m.startswith("assigner ")]
    stored = [m[len("stored "):] for m in r.members if m.startswith("stored ")]
    return (f"hand-assigning {len(assigners)}: {', '.join(assigners)}; subclasses of StoredEndsOperator in numerics/ {len(stored)}"
            + (f": {', '.join(stored)}" if stored else ""))


def target_a3(r: Any) -> bool:
    return (frozenset(m[len("assigner "):] for m in r.members if m.startswith("assigner ")) == TARGET_ASSIGNERS
            and frozenset(m[len("stored "):] for m in r.members if m.startswith("stored ")) == TARGET_STORED_ENDS)


PLANTED_ASSIGNER = "class Planted:\n    def __init__(self, d):\n        self._domain = d\n"
PLANTED_STORED = "class P(StoredEndsOperator):\n    pass\n"


def control_a3(ctx: Context) -> Any:
    return _reading(1, [f"assigner {n}" for n in hand_assigners(ast.parse(PLANTED_ASSIGNER))]
                    + [f"stored {n}" for n in stored_ends_subclasses(ast.parse(PLANTED_STORED))])


def scan_a4(ctx: Context) -> Any:
    got = harness().sum_law_reading(lambda a, b: a + b)
    return _reading(len(got), [f"{label}: {reading}" for label, reading in got.items()])


def render_a4(r: Any) -> str:
    return "; ".join(r.members)


def target_a4(r: Any) -> bool:
    got = dict(m.split(": ", 1) for m in r.members)
    return (got["I + A"].startswith("refused (IncompatibleOperatorComposition)") and got["Ab + I"].startswith("refused (IncompatibleOperatorComposition)")
            and got["0 + A"].startswith("built") and got["I + B"].startswith("built"))


def _square(op: Any) -> bool:
    return bool(op.domain == op.codomain)


def control_a4(ctx: Context) -> Any:
    """A sum that refuses the two identity-first or identity-last sums of unlike spaces: the two refusals and the two builds are found."""
    H = harness()
    Incompatible = H.numerics_operator.IncompatibleOperatorComposition

    def refuses_first_two(a: Any, b: Any) -> Any:
        if isinstance(a, H.IdentityOperator) and not _square(b) or isinstance(b, H.IdentityOperator) and not _square(a):
            raise Incompatible("planted refusal")
        return a + b

    got = H.sum_law_reading(refuses_first_two)
    found = [label for label in ("I + A", "Ab + I") if got[label].startswith("refused (")]
    found += [label for label in ("0 + A", "I + B") if got[label].startswith("built")]
    return _reading(len(found), found)


def scan_a5(ctx: Context) -> Any:
    defs = readers = 0
    for module in ctx.sources.values():
        d, r = constant_multiplier_sites(module)
        defs, readers = defs + d, readers + r
    return _reading(defs + readers, ["definition"] * defs + ["reader"] * readers)


def render_a5(r: Any) -> str:
    defs, readers = r.members.count("definition"), r.members.count("reader")
    return f"ConstantMultiplier: {defs} class definition, {readers} isinstance readers (orpheus/, tests/, tools/)"


def control_a5(ctx: Context) -> Any:
    planted = ast.parse("class ConstantMultiplier:\n    pass\n\ndef f(x):\n    return isinstance(x, ConstantMultiplier)\n\ndef g(x, m):\n    return isinstance(x, m.ConstantMultiplier)\n")
    d, r = constant_multiplier_sites(planted)
    return _reading(d + r, ["definition"] * d + ["reader"] * r)


def scan_a12(ctx: Context) -> Any:
    H = harness()
    base = getattr(H.numerics_operator, "CanonicalMap", None)
    if base is None:
        return _reading(0, census=[("absent", 1)])
    names = H.members_under(base, H.all_operator_classes())
    return _reading(len(names), names)


def render_a12(r: Any) -> str:
    if dict(r.census).get("absent"):
        return "0 classes under concept canonical_map (CanonicalMap does not exist)"
    return f"{r.count} classes under CanonicalMap: {', '.join(r.members)}"


def control_a12(ctx: Context) -> Any:
    H = harness()
    head = H.planted_class("PlantedCanonicalMap", ends_none=False)
    members = [H.planted_class(n, base=head, ends_none=False) for n in ("PlantedIdentity", "PlantedZero", "PlantedThird")]
    names = H.members_under(head, [head, *members])
    return _reading(len(names), names)


def scan_a7(ctx: Context) -> Any:
    got = harness().across_pairing(ctx.population)
    return _reading(got["n"], list(got["by_class"]), [("built", got["h_built"]), ("refused", sum(got["refused_by"].values()))])


def target_a7(r: Any) -> bool:
    census = dict(r.census)
    return r.count > 0 and census["built"] == r.count and census["refused"] == 0


def render_a7(r: Any) -> str:
    census = dict(r.census)
    return (f"{r.count} across-pairing objects (codomain == domain.dual()) of the classes {', '.join(r.members)}, each a Riesz leg; "
            f"the adjoint builds on {census['built']} and is refused on {census['refused']}")


def control_a7(ctx: Context) -> Any:
    """Two planted operators, no legs, whose codomain is the dual of their domain: the reader finds both, the adjoint builds on the one with a transpose (SQ67: no refusal across the pairing) and
    is refused ``MissingAdjoint`` on the one with none (SQ70 S3)."""
    H = harness()
    hub = ctx.population.hubs["homog"]
    V = hub.spaces["flux"]
    ops = {name: H._synth(name, V, V.dual()) for name in ("PlantedAcross", "PlantedUntransposable")}
    type(ops["PlantedUntransposable"]).is_adjointable = False  # a fresh class per plant
    planted = tuple(H.Instance(name, "p", "planted", False, "homog", op) for name, op in ops.items())
    got = H.across_pairing(dataclasses.replace(ctx.population, instances=planted, n_structural=2, seeds={"planted": H.Seed(ops["PlantedAcross"], "homog")}))
    return _reading(got["h_built"], [*got["by_class"], *got["refused_by"]])


def _ordered(sites: Any) -> list[str]:
    return sorted(sites, key=lambda s: int(s[1:]))


def _a9_members(H: Any, rows: list[Any]) -> list[str]:
    return [f"refused {s}" for s in _ordered(H.refused_sites(rows))] + [f"inexact {s}" for s in _ordered(H.leaking_sites(rows, "codomain_side"))]


def scan_a9(ctx: Context) -> Any:
    members = _a9_members(harness(), ctx.shortcuts)
    return _reading(len(members), members)


def render_a9(r: Any) -> str:
    H = harness()
    of = {kind: [m.split()[1] for m in r.members if m.startswith(kind)] for kind in ("refused", "inexact")}
    return (f"shortcut table, codomain-side live block, singular space: refused NotDescending {', '.join(of['refused']) or 'none'}; inexact {', '.join(of['inexact']) or 'none'}; "
            f"{', '.join(_ordered(H.PULLBACK_PAIR))} (the stored pullback pair) recorded and excluded")


def control_a9(ctx: Context) -> Any:
    """A table in which one row is made to leak and one is made refused is read as holding one more of each."""
    H = harness()
    planted = {("S2", "singular"): {"codomain_side": 1.0, "defect_codomain_side": 1.0},
               ("S3", "singular"): {"codomain_side": None, "defect_codomain_side": None, "note": H.REFUSED_NOTE}}
    rows = [dataclasses.replace(r, **planted.get((r.site, r.space), {})) for r in ctx.shortcuts]
    added = sorted(set(_a9_members(H, rows)) - set(_a9_members(H, ctx.shortcuts)))
    return _reading(len(added), added)


def _involution(population: Any, extra: list[Any]) -> tuple[Any, ...]:
    """The involution over the undecided set, the objects of one adjoint solve and ``extra``."""
    from tools.ontology import w2_adjoint_feeder as F
    from tools.ontology.w2_adjoint_census import undecided_atoms

    got = F.involution(population, [*undecided_atoms(population.instances), *F.solve_objects(), *extra])
    return got.not_returned, len(got.moved), got.objects, len(got.unread)


def scan_a10(ctx: Context) -> Any:
    got = harness().leaking_operator_reading()
    if got["h_builds"]:
        return _reading(1, [f"builds; A.H.H is A: {got['double_adjoint_is_stored']}; leak {got['leak']:.2f}"])
    returned, moved, objects, unread = _involution(ctx.population, [])
    return _reading(0, [f"refused {got['refusal']}"], [("not returned", returned), ("moved", moved), ("objects", objects), ("unread", unread)])


def render_a10(r: Any) -> str:
    if r.count == 0:
        c = dict(r.census)
        return (f"the #705 control: A.H of a leaking operator is refused ({r.members[0]}); involution: {c['not returned']} stored inners no longer returned of {c['objects']} objects, "
                f"{c['moved']} values moved, {c['unread']} unread")
    return ("the #705 control: A.H of a leaking operator builds, A.H.H is A: " + r.members[0].split("A.H.H is A: ")[1].replace("; leak ", ", the codomain-side leak |P A (I - P)| of A is ")
            + " (absolute, read from the matrix)")


def target_a10(r: Any) -> bool:
    return r.count == 0 and r.members == ("refused NotDescending",) and dict(r.census)["moved"] == 0


def control_a10(ctx: Context) -> Any:
    """The leak is read from the matrix (a matrix with no kernel column on the live rows reads 0.00), and a planted object whose value moves under the involution is counted as moved."""
    H = harness()
    V = H._space1([1.0, 1.0, 0.0])
    clean = H.kernel_leak(H.np.eye(3), V)

    class Promising(H._DenseOp):
        promises_to_tolerance = True  # read UNDECIDED, so the door admits a leaking operator and its double adjoint is the formal arrow

    from tools.ontology import w2_adjoint_feeder as F

    planted = F.involution(ctx.population, [H.Instance("Promising", "planted.moving", "planted", False, None, Promising(H._MA, V, V))])
    return _reading(1, [f"leak {clean:.2f}", f"moved {len(planted.moved)}"])


def _is_xfail(node: ast.AST) -> bool:
    return isinstance(node, ast.Attribute) and node.attr == "xfail"


def xfail_reading(module: ast.Module, select: Any = lambda name: True, reason: str = "") -> tuple[list[str], int, int]:
    """``(the selected test functions carrying an xfail decorator, the number of selected test functions, the xfail marker sites of the module whose text holds reason)``.

    A site is an ``xfail`` attribute, called (the call is read, its arguments carry the reason) or bare; a decorator and a ``marks=`` entry are one site each."""
    functions = [n for n in ast.walk(module) if isinstance(n, ast.FunctionDef) and n.name.startswith("test_") and select(n.name)]
    marked = [f.name for f in functions if any(_is_xfail(n) and reason in ast.unparse(d) for d in f.decorator_list for n in ast.walk(d))]
    calls = [n for n in ast.walk(module) if isinstance(n, ast.Call) and _is_xfail(n.func)]
    called = {id(c.func) for c in calls}
    sites = [*calls, *(n for n in ast.walk(module) if _is_xfail(n) and id(n) not in called)]
    return marked, len(functions), sum(reason in ast.unparse(s) for s in sites)


_PLANTED_XFAIL = (
    "import pytest\n"
    "@pytest.mark.xfail(strict=True, reason='A5: descent')\ndef test_sa6_marked(): pass\n"
    "def test_sa6_clean(): pass\n"
    "@pytest.mark.xfail(reason='other')\ndef test_other(): pass\n"
)


def scan_a6(ctx: Context) -> Any:
    marked, n = [], 0
    for path in (SA6_FILE, NM3_FILE):
        m, k, _ = xfail_reading(ctx.sources[path], lambda name: name.startswith(("test_sa6", "test_nm3")))
        marked, n = marked + m, n + k
    return _reading(len(marked), marked, [("rows", n)])


def render_a6(r: Any) -> str:
    return f"SA-6 and NM-3: {r.count} of {dict(r.census)['rows']} test functions carry an xfail marker (the one adjoint flips them; the markers are removed)"


def control_a6(ctx: Context) -> Any:
    marked, n, _ = xfail_reading(ast.parse(_PLANTED_XFAIL), lambda name: name.startswith("test_sa6"))
    return _reading(len(marked), marked, [("rows", n)])


def scan_a8(ctx: Context) -> Any:
    marked, n, sites = xfail_reading(ctx.sources[DUAL_METRIC_FILE])
    return _reading(sites, marked, [("test functions", n)])


def render_a8(r: Any) -> str:
    return f"test_dual_metric.py under the unified refusal predicate: {dict(r.census)['test functions']} test functions, {r.count} xfail markers"


def control_a8(ctx: Context) -> Any:
    marked, n, sites = xfail_reading(ast.parse(_PLANTED_XFAIL))
    return _reading(sites, marked, [("test functions", n)])


def scan_a11(ctx: Context) -> Any:
    marked, n, sites = xfail_reading(ctx.sources[SHORTCUT_FILE], reason="A5: descent")
    return _reading(sites, marked, [("test functions", n)])


def render_a11(r: Any) -> str:
    return (f"the ported shortcut gate, test_shortcut_prediction.py: {dict(r.census)['test functions']} test functions, {r.count} xfail marker sites 'A5: descent' "
            f"on {len(r.members)} of them")


def target_a11(r: Any) -> bool:
    return r.count == 0 and not r.members and dict(r.census)["test functions"] > 0


def control_a11(ctx: Context) -> Any:
    marked, n, sites = xfail_reading(ast.parse(_PLANTED_XFAIL), reason="A5: descent")
    return _reading(sites, marked, [("test functions", n)])


def _owned(id_: str, scan: Any, render: Any, control: Any, count: int, members: tuple[str, ...], target: Any = lambda r: True) -> Any:
    return _core().ControlledRow(id_, scan, target, render, control, count, members, owned=True)


def build_rows() -> tuple[Any, ...]:
    """The rows of the build list (a unit moves them) and the owned rows, in the order of their numbers."""
    row = _core().ControlledRow
    rows = [
        row("DW-A1", scan_a1, lambda r: not r.members, render_a1, control_a1, 12, ()),
        row("DW-A2", scan_a2, lambda r: frozenset(r.members) == TARGET_NO_ENDS, render_a2, control_a2, 1, ("PlantedNoEnds",)),
        row("DW-A3", scan_a3, target_a3, render_a3, control_a3, 1, ("assigner Planted", "stored P")),
        row("DW-A4", scan_a4, target_a4, render_a4, control_a4, 4, ("I + A", "Ab + I", "0 + A", "I + B")),
        row("DW-A5", scan_a5, lambda r: r.count == 0, render_a5, control_a5, 3, ("definition", "reader", "reader")),
        row("DW-A12", scan_a12, lambda r: frozenset(r.members) == TARGET_CANONICAL, render_a12, control_a12, 3,
            ("PlantedIdentity", "PlantedThird", "PlantedZero")),
        _owned("DW-A7", scan_a7, render_a7, control_a7, 1, ("PlantedAcross", "PlantedUntransposable", "MissingAdjoint"), target=target_a7),
        row("DW-A9", scan_a9, lambda r: frozenset(r.members) == SHORTCUT_TARGET, render_a9, control_a9, 2, ("inexact S2", "refused S3")),
        row("DW-A10", scan_a10, target_a10, render_a10, control_a10, 1, ("leak 0.00", "moved 1")),
        _owned("DW-A6", scan_a6, render_a6, control_a6, 1, ("test_sa6_marked",), target=lambda r: r.count == 0),
        _owned("DW-A8", scan_a8, render_a8, control_a8, 2, ("test_other", "test_sa6_marked"), target=lambda r: r.count == 0),
        row("DW-A11", scan_a11, target_a11, render_a11, control_a11, 1, ("test_sa6_marked",)),
    ]
    return tuple(sorted(rows, key=lambda r: _number(r.id)))


def _number(row_id: str) -> int:
    match = re.fullmatch(r"DW-A([1-9][0-9]*)", row_id)
    if match is None:
        raise ValueError(f"a row id reads DW-A<number>, got {row_id!r}")
    return int(match.group(1))


def run(root: pathlib.Path, rows: tuple[Any, ...] | None = None, population: Any = None, shortcuts: list[Any] | None = None) -> tuple[list[str], int]:
    """Read every row on ``root`` and return the printed lines and the exit code. ``population`` and ``shortcuts`` are the
    instruments' readings when the caller has them already (the gates reuse one build of each)."""
    H = harness()
    rows = build_rows() if rows is None else rows
    population = H.build_population() if population is None else population
    shortcuts = H.shortcut_table() if shortcuts is None else shortcuts
    ctx = Context(root, parse_tree(root), population, H.class_verdicts(population), shortcuts)
    lines: list[str] = []
    lost: list[str] = []
    red = False
    for row in rows:
        _number(row.id)
        if not row.control_found(ctx):
            lost.append(row.id)
        reading = row.scan(ctx)
        at_target = row.target(reading)
        if row.owned:
            status = "OWNED" if at_target else "OWNED, the reading differs from the hypothesis"
        else:
            status = "MET" if at_target else "MISSED"
            red = red or not at_target
        lines.append(f"{row.id} | {row.render(reading)} | {status}")
    census = H.riesz_census(population)
    lines.append(f"CENSUS-riesz-duals | flux.dual() is not the response space on {len(census['broken'])} of {census['hubs']} hubs "
                 f"({', '.join(census['broken'])}); {census['legs_on_broken']} of {census['legs']} Riesz-leg objects stand on them "
                 "| MEASURED")
    lines += H.render_record(H.measure_record(ctx.population))
    lines += [f"CONTROL FAILED {row_id}" for row_id in lost]
    return lines, _core().exit_code(lost, red)


def main(root: pathlib.Path) -> int:
    lines, code = run(root)
    print("\n".join(lines))
    return code


def enter(argv: list[str]) -> int:
    """The script entry: the shared core checks the tree, then ``--record`` re-records the harness's RECORD or the rows are read."""
    def read(root: pathlib.Path) -> int:
        if argv == ["--record"]:
            H = harness()
            delta = H.write_record(H.measure_record(H.build_population()), str(H.RECORD_FILE))
            print(f"re-recorded {H.RECORD_FILE}")
            print("\n".join(f"  moved: {line}" for line in delta) if delta else "  nothing moved")
            return 0
        if argv:
            print(f"unknown arguments {argv!r}; the only option is --record")
            return 2
        return main(root)

    return _core().enter(read)


if __name__ == "__main__":
    sys.exit(enter(sys.argv[1:]))
