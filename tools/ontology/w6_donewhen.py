"""The done-when script of the geometry wave: one row per measurable end state, each read from the tree.

Run it from a directory outside the repository, naming the tree to read::

    ORPHEUS_TREE=<tree root> <python> -I <tree root>/tools/ontology/w6_donewhen.py

Every row except DW1 is a static AST predicate over ``orpheus/``: it imports nothing from the tree it reads.
DW1 is the one runtime row: it looks up ``group_of`` lazily and asks the real space for the quotient of each
of the six (coordinate system, dimension) pairs. The quantities that need built objects (the per-cell
material holders, the weighted cosine of a face, the exact encoding of a quotient) are read by the gates that
name them, not here.

A reading is evidence only if the instrument that gave it can read otherwise, so every row carries a planted
control: a source string (for DW1, a module) that the same predicate must find. A control is never a member of
the tree, because a member is deleted by the unit that turns its row green.

Exit codes: 0 when every row is at its target, 1 when some row is red (a name that is not yet minted reads
red), 2 when a planted control is not found (``CONTROL FAILED <row>``) or the tree check fails
(``CONTROL FAILED tree``); 2 takes precedence over 1.

The module level imports only the standard library: the entry puts the tree at ``sys.path[0]`` before the
first import of ``orpheus``, which happens inside the entry's tree check and inside the DW1 reader.
"""
from __future__ import annotations

import ast
import dataclasses
import importlib
import importlib.util
import io
import os
import pathlib
import sys
import tempfile
import tokenize
from collections import Counter
from collections.abc import Callable, Iterator, Mapping
from typing import Any, Protocol

TAG_MARKS = ("ELEGANCE-DEBT[", "SCOPE-BOUNDARY[")
DEFAULT_DW1_MODULE = "orpheus.geometry.spatial_group"
PLANTED_PATH = "orpheus/geometry/_planted.py"
FACE_MODULE = "orpheus/geometry/face.py"
CERTIFICATE_MODULE = "orpheus/reference/certificate.py"

# DW2a: the members and tag strings of the coordinate word, and the two functions that are the parse edge.
COORD_MEMBERS = frozenset(
    [("CoordSystem", m) for m in ("CARTESIAN", "CYLINDRICAL", "SPHERICAL")]
    + [("AxisCoord", m) for m in ("CARTESIAN", "RADIAL_SPHERICAL", "RADIAL_CYLINDRICAL")])
TAG_STRINGS = frozenset({"cartesian", "cylindrical", "spherical", "slab", "cylinder", "sphere",
                         "radial_spherical", "radial_cylindrical"})
PARSE_EDGE = frozenset({("orpheus/geometry/spatial_group.py", "group_of"),
                        ("orpheus/geometry/spatial_group.py", "coord_of"),
                        ("orpheus/geometry/spatial_group.py", "_group_table")})  # the one table both read
# DW2b: the attributes that relabel the coordinate word.
RELABEL = frozenset({"kept_columns", "acts_on_kept_space", "is_cartesian", "is_curvilinear", "kept_axes",
                     "orbit_dimension", "orbit_rank", "radial_block_dimension"})
# DW3: the face-name strings and the three functions of the retired string parser; the home of the strings, the typed face, is the one
# module exempt (the parser's own module is deleted, so a parser re-created at its path is counted like any other call).
FACE_STRINGS = frozenset({"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"})
FACE_PARSERS = frozenset({"face_normal", "face_name", "face_opposite"})
# DW4: the routines that scan a partition without being a locator, and the home of the one locator.
NON_LOCATORS = frozenset({
    "orpheus/data/micro_xs/gendf.py::_extract_mf6", "orpheus/geometry/symmetry.py::_letter_of",
    "orpheus/mc/solver.py::NeutronBank.initialize", "orpheus/mc/solver.py::_random_walk",
    "orpheus/numerics/axis.py::Restriction.positions_of",
    "orpheus/numerics/fredholm.py::PredictedKernel.of_closed_blocks",
    "orpheus/numerics/quadrature/registry.py::_lebedev_invert",
    "orpheus/sn/operators/loss_kernel_gauge.py::_block_support",
    "orpheus/transport/boundary_conditions/condition.py::_cone_refusal",
    "orpheus/geometry/chord.py::ConcentricPartition.coarsening"})
LOCATOR_HOME = "orpheus/geometry/region_partition.py::LevelCuts._search"
# DW5: the names of a region-to-material id map.
MATERIAL_ID_NAMES = frozenset({"mat_ids", "mat_map", "region_materials", "_mat_ids", "region_mat_ids"})
# DW6, DW7, DW10, DW12.
MESH_CLASSES = frozenset({"Mesh1D", "Mesh2D", "AxisMesh", "RadialAxisMesh"})
SECOND_HEADS = frozenset({"Chart", "DirectionDomain", "LineDomain", "DirectionShape", "LineShape"})
FRAME_READERS = frozenset({"mean_axis_cosine", "_face_cosine", "half_range"})
#: The public questions of the group head that a read of ``.by`` may call.  The first rows were the inventory of the
#: readers of their day; a group is asked, never opened (build rule 20): outside ``geometry/symmetry.py`` it is read
#: through these questions and never through its stored parts ``component``, ``finite``, ``lattice``, which stay out of
#: the list (the planted controls of ``tests/gates/cross_method/test_group_head_reads.py`` redden if one is admitted),
#: as does ``elements``, defined on a finite group only.  The questions a later reader needed are added here, each a
#: public question of the head: ``dimension``, ``representatives`` and ``is_finite`` (already public), and
#: ``translation_axes``, ``rotation_subgroup`` (the closed classification of the identity component's rotations),
#: ``rotation_generators``, ``component_generators``, ``generators``, ``is_compact``, ``fixed_axes``,
#: ``principal_normal_axes``, ``is_signed_permutation_group`` and ``is_linear_modulo_translations`` (minted when the
#: quotient's verbs and the section stopped opening the group).
BY_VERBS = frozenset({
    "name", "contains_element", "contains", "is_trivial", "lie_dimension", "generic_images",
    "generic_orbit_dimension", "is_normalised_by", "normalises", "linear_part", "is_subset_of_product",
    "orbit_stabiliser", "mirror_axis", "rotation_axis",
    "dimension", "representatives", "is_finite",
    "translation_axes", "rotation_subgroup", "rotation_generators", "component_generators", "generators", "is_compact",
    "fixed_axes", "principal_normal_axes", "is_signed_permutation_group", "is_linear_modulo_translations",
    "transverse_axes", "projected_speed"})
#: The stored parts of the group head, never a verb: outside :data:`GROUP_MODULE` no production module loads an
#: attribute of these names, whatever its receiver (a quotient's ``.by``, a parameter, a local).
BY_PARTS = frozenset({"component", "finite", "lattice"})
#: The module that defines the group head and alone reads its stored parts.
GROUP_MODULE = "orpheus/geometry/symmetry.py"

# The planted controls: one source per row, each arm of the predicate held by one member.
DOMAIN_CLASS = "orpheus/geometry/domain.py::Domain"
FACE_CLASS = FACE_MODULE + "::Face"

CONTROL_DW2A = '''\
def a(c):
    return c is CoordSystem.CYLINDRICAL
def b(s):
    return s == "sphere"
def c(s):
    match s:
        case "cylinder":
            return 1
def d():
    return {"slab": 1, "sphere": 2}
def e(s):
    return s in ("slab", "other")
'''
CONTROL_DW2B = '''\
def a(p):
    if p.is_cartesian:
        return 1
def b(p):
    return 1 if p.is_curvilinear else 2
def c(p):
    while p.kept_axes:
        pass
def d(p):
    match p.orbit_rank:
        case 1:
            pass
def e(p):
    return p.orbit_dimension == 2
def f(x):
    return x == CoordSystem.SPHERICAL.value
'''
CONTROL_DW3B = '''\
def a():
    return "ymax"
def b(axis):
    return axis + "min"
def c(u):
    return f"{u}max"
def d():
    "xmin"
'''
CONTROL_DW3C = '''\
def f(k, x):
    return face_normal(k), face_name(k), x.face_opposite(k)
'''
CONTROL_DW4 = '''\
import numpy as np
def a(x, e):
    return np.searchsorted(e, x)
def b(x, e):
    for i, v in enumerate(e):
        if x < v:
            return i
def c():
    "Unlike searchsorted."
def outer():
    def inner(x, e):
        return searchsorted(e, x)
'''
CONTROL_DW5 = '''\
class A:
    region_materials: tuple[int, ...]
class B:
    def __init__(self, m):
        self.mat_map = m
class C:
    materials: object
'''
CONTROL_DW6 = '''\
class Mesh1D:
    pass
def f(m):
    return isinstance(m, Mesh1D)
def g(mesh):
    return mesh.ndim == 1
def h(ndim):
    return ndim == 2
def i(m):
    return len(m.axes) == 3
def j(axes):
    return len(axes) == 1
def k(mesh):
    match mesh.ndim:
        case 1:
            pass
'''
CONTROL_DW7 = "class Chart:\n    pass\nclass DirectionDomain:\n    pass\nclass LineDomain:\n    pass\n" \
              "class DirectionShape:\n    pass\nclass LineShape:\n    pass\n"
CONTROL_DW8 = "GEOMETRY_ANGULAR_SYMMETRY = {}\ndef f():\n    return GEOMETRY_ANGULAR_SYMMETRY\n"
CONTROL_DW9 = '''\
class A:
    coord: int
class B:
    kind: CoordSystem
class C:
    def __init__(self, c):
        self.coord = c
class AxisCoord:
    pass
'''
CONTROL_DW10 = '''\
def a(face):
    return mean_axis_cosine(face.axis)
def b(q, label, s):
    return half_range(q, label.axis_index, s)
def c(n, key):
    return _face_cosine(n, face_normal(key)[0])
def d(face):
    ax = face.axis
    return mean_axis_cosine(ax)
def e(q, face):
    return half_range(q, axis=face.axis)
def f(q, face):
    nodes = q.nodes
    return nodes[:, face.axis]
def g(q, face):
    return q.axis_cosines(face.axis)
def h(face):
    return mirror_motion(AXIS_NAMES[face.axis], 3)
def i(problem):
    mu = _direction_cosines(problem)
    reflective = problem.reflective_axes
    for axis in reflective:
        mirrored = mu.copy()
        mirrored[:, axis] *= -1.0
def j(self):
    return tuple(self.quad.axis_cosines(a) for a, w in enumerate(self.axis_widths))
def k(face):
    return f"mu_{AXIS_NAMES[face.axis]}"
def l(problem):
    return [mirror_motion(AXIS_NAMES[axis], 3) for axis in problem.reflective_axes]
'''
CONTROL_DW12 = '''\
def a(q):
    return q.by.dim
def b(q):
    by = q.by
    return by.mirror_axis
def c(q):
    match q:
        case Quotient(by=g):
            pass
def d():
    return SubgroupOfO3
def f(q):
    by = q.by
    return by.dim
'''

FUNCTION_NODES = (ast.FunctionDef, ast.AsyncFunctionDef)
NAMED_SCOPES = (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)  # a scope that can carry a tag of its own
SCOPE_NODES = (*NAMED_SCOPES, ast.Lambda)


@dataclasses.dataclass(frozen=True)
class ParsedModule:
    """A parsed module with the lines whose comment holds a debt or scope tag. Both fields are required, so a
    module cannot be read without its tags: ``parse_source`` is the one constructor the script uses."""
    syntax: ast.Module
    tag_lines: frozenset[int]


Tree = Mapping[str, ParsedModule]


@dataclasses.dataclass(frozen=True)
class Member:
    """One thing a predicate found. ``kind`` says what it is, ``path`` the repository file, ``qualname`` the
    function or class, ``tagged`` whether a debt or scope tag covers it, ``number`` a line or a site count."""
    path: str
    qualname: str = ""
    kind: str = "function"
    tagged: bool = False
    number: int = 0

    def __str__(self) -> str:
        where = f"{self.path}::{self.qualname}"
        match self.kind:
            case "function" | "class":
                return where + (" [tagged]" if self.tagged else "")
            case "site":
                return f"{self.path}: {self.number}"
            case "read" | "outside the verbs":
                return f"{self.kind} {where}: {self.number}"
            case "SubgroupOfO3":
                return f"SubgroupOfO3 named in {self.path}"
            case "mesh class":
                return f"class {self.qualname} ({self.path})"
            case "pair":
                return f"{self.path}: {self.qualname}"
            case "isinstance site":
                return f"isinstance site ({self.path})"
            case "load" | "store":
                return f"{self.path}:{self.number} {self.kind}"
            case "stored part":
                return f"stored part {self.qualname} at {self.path}:{self.number}"
        raise ValueError(f"unknown member kind {self.kind!r}")


@dataclasses.dataclass(frozen=True)
class Reading:
    """What a predicate counted. ``count`` is the row's own unit (the members, the sites in them, or the reads
    and files of DW12) and is explicit; ``members`` are what it names; ``census`` is a reported population
    that is not part of the count."""
    count: int
    members: tuple[Member, ...] = ()
    census: tuple[tuple[str, int], ...] = ()

    def __post_init__(self) -> None:
        if isinstance(self.count, bool) or not isinstance(self.count, int) or self.count < 0:
            raise ValueError(f"a reading's count is a non-negative integer, got {self.count!r}")
        if not isinstance(self.members, tuple) or not all(isinstance(m, Member) for m in self.members):
            raise ValueError(f"a reading's members are a tuple of Member, got {self.members!r}")

    def lines(self) -> list[str]:
        return [str(m) for m in self.members] + [f"census {name}: {n}" for name, n in self.census]


class QuotientingSpace(Protocol):
    def quotient(self, group: object) -> object: ...


@dataclasses.dataclass(frozen=True)
class RuntimeContext:
    """What the runtime row reads: the module that should hold ``group_of`` and the space that quotients."""
    module: str
    space: Callable[[], QuotientingSpace] | None = None


def _check_row(row_id: str, control: str, *callables: object) -> None:
    if not isinstance(row_id, str) or not row_id:
        raise ValueError(f"a row has a non-empty string id, got {row_id!r}")
    if not all(callable(c) for c in callables):
        raise ValueError(f"row {row_id}: scan and target are callables")
    if not isinstance(control, str):
        raise ValueError(f"row {row_id}: the control is a source string, got {type(control).__name__}")


@dataclasses.dataclass(frozen=True)
class StaticRow:
    """A row read from the parsed tree. ``control`` is a planted source whose reading is exactly ``expected_count``
    with the rendered ``expected_members``: every arm of the predicate holds one member, so losing an arm changes
    the reading."""
    id: str
    scan: Callable[[Tree], Reading]
    target: Callable[[Reading], bool]
    control: str
    expected_count: int
    expected_members: tuple[str, ...]

    def __post_init__(self) -> None:
        _check_row(self.id, self.control, self.scan, self.target)

    def read(self, tree: Tree, context: RuntimeContext) -> Reading:
        return self.scan(tree)

    def control_found(self) -> bool:
        reading = self.scan({PLANTED_PATH: parse_source(self.control)})
        return reading.count == self.expected_count and sorted(map(str, reading.members)) == sorted(self.expected_members)


@dataclasses.dataclass(frozen=True)
class RuntimeRow:
    """DW1: a row read from the live package. ``control`` is the source of a module the reader must accept."""
    id: str
    target: Callable[[Reading], bool]
    control: str
    expected_count: int

    def __post_init__(self) -> None:
        _check_row(self.id, self.control, self.target)

    def read(self, tree: Tree, context: RuntimeContext) -> Reading:
        return read_dw1(context)

    def control_found(self) -> bool:
        return dw1_control_found(self.control, self.expected_count)


Row = StaticRow | RuntimeRow


class _Absent(Exception):
    """A name that a unit of the wave mints is not yet in the tree; the row reads red, not an error."""


# ---- reading the tree --------------------------------------------------------------------------------------

def parse_source(text: str) -> ParsedModule:
    """Parse ``text`` and record the lines whose comment holds a debt or scope tag."""
    lines = frozenset(tok.start[0] for tok in tokenize.generate_tokens(io.StringIO(text).readline)
                      if tok.type == tokenize.COMMENT and any(mark in tok.string for mark in TAG_MARKS))
    return ParsedModule(ast.parse(text), lines)


def load_tree(root: pathlib.Path) -> dict[str, ParsedModule]:
    """Every ``orpheus/**/*.py`` under ``root``, parsed, keyed by its repository path."""
    package = root / "orpheus"
    if not package.is_dir():
        raise ValueError(f"{root} holds no orpheus/ directory: the tree to read is the repository root")
    return {path.relative_to(root).as_posix(): parse_source(path.read_text())
            for path in sorted(package.rglob("*.py"))}


def package_of(rel: str) -> str:
    parts = rel.split("/")
    return parts[1] if len(parts) >= 3 else "<root>"


def in_derivations(rel: str) -> bool:
    return rel.startswith("orpheus/derivations/")


def production(tree: Tree) -> Iterator[tuple[str, ParsedModule]]:
    """The modules outside ``derivations/``."""
    return ((rel, mod) for rel, mod in tree.items() if not in_derivations(rel))


def functions(node: ast.AST, prefix: str = "") -> Iterator[tuple[str, ast.FunctionDef | ast.AsyncFunctionDef]]:
    """Every function with its dotted name; a nested function is its own entry."""
    for child in getattr(node, "body", []):
        if isinstance(child, FUNCTION_NODES):
            yield prefix + child.name, child
            yield from functions(child, prefix + child.name + ".")
        elif isinstance(child, ast.ClassDef):
            yield from functions(child, prefix + child.name + ".")


def own_nodes(fn: ast.AST) -> Iterator[ast.AST]:
    """The nodes of a function, not descending into a nested function, class or lambda."""
    stack = list(ast.iter_child_nodes(fn))
    while stack:
        node = stack.pop()
        yield node
        if not isinstance(node, SCOPE_NODES):
            stack.extend(ast.iter_child_nodes(node))


def is_tagged(module: ParsedModule, fn: ast.FunctionDef | ast.AsyncFunctionDef) -> bool:
    """A function is tagged when a comment in its own source lines holds ``ELEGANCE-DEBT[`` or ``SCOPE-BOUNDARY[``.
    The lines of a nested function or class are not its own: a tag inside a helper does not tag the function
    around it, which would read an untagged branch as covered."""
    nested = [(n.lineno, n.end_lineno or n.lineno) for n in ast.walk(fn) if n is not fn and isinstance(n, NAMED_SCOPES)]
    end = fn.end_lineno if fn.end_lineno is not None else fn.lineno
    return any(fn.lineno <= line <= end and not any(a <= line <= b for a, b in nested) for line in module.tag_lines)


def call_name(call: ast.Call) -> str | None:
    f = call.func
    return f.id if isinstance(f, ast.Name) else (f.attr if isinstance(f, ast.Attribute) else None)


def docstring_ids(module: ast.Module) -> set[int]:
    ids: set[int] = set()
    for node in ast.walk(module):
        if isinstance(node, (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)) and node.body:
            first = node.body[0]
            if isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant) and isinstance(first.value.value, str):
                ids.add(id(first.value))
    return ids


def classes(module: ast.Module) -> Iterator[ast.ClassDef]:
    return (node for node in ast.walk(module) if isinstance(node, ast.ClassDef))


def stored_names(cls: ast.ClassDef) -> set[str]:
    """The class-level annotated fields of ``cls`` and every ``self.<name>`` it assigns."""
    names = {n.target.id for n in cls.body if isinstance(n, ast.AnnAssign) and isinstance(n.target, ast.Name)}
    for node in ast.walk(cls):
        if isinstance(node, (ast.Assign, ast.AnnAssign)):
            for target in (node.targets if isinstance(node, ast.Assign) else [node.target]):
                if isinstance(target, ast.Attribute) and isinstance(target.value, ast.Name) and target.value.id == "self":
                    names.add(target.attr)
    return names


def tally(members: list[Member]) -> Reading:
    return Reading(len(members), tuple(members))


# ---- DW2a, DW2b: the coordinate word -----------------------------------------------------------------------

def is_coord_tag(expr: ast.AST) -> bool:
    if isinstance(expr, ast.Attribute) and isinstance(expr.value, ast.Name) and (expr.value.id, expr.attr) in COORD_MEMBERS:
        return True
    if isinstance(expr, ast.Constant) and isinstance(expr.value, str) and expr.value in TAG_STRINGS:
        return True
    if isinstance(expr, (ast.Tuple, ast.List, ast.Set)):
        return any(is_coord_tag(e) for e in expr.elts)
    return False


def branches_on_coord_tag(fn: ast.AST) -> bool:
    for node in own_nodes(fn):
        if isinstance(node, ast.Compare) and any(is_coord_tag(e) for e in [node.left, *node.comparators]):
            return True
        if isinstance(node, ast.match_case) and any(isinstance(p, ast.MatchValue) and is_coord_tag(p.value)
                                                   for p in ast.walk(node.pattern)):
            return True
        if isinstance(node, ast.Dict) and sum(1 for k in node.keys if k is not None and is_coord_tag(k)) >= 2:
            return True
    return False


def reads_relabel(expr: ast.AST) -> bool:
    for node in ast.walk(expr):
        if isinstance(node, ast.Attribute) and (node.attr in RELABEL or (node.attr == "value" and is_coord_tag(node.value))):
            return True
    return False


def branches_on_relabel(fn: ast.AST) -> bool:
    for node in own_nodes(fn):
        if isinstance(node, (ast.If, ast.IfExp, ast.While)) and reads_relabel(node.test):
            return True
        if isinstance(node, ast.Match) and reads_relabel(node.subject):
            return True
        if isinstance(node, ast.Compare) and reads_relabel(node):
            return True
    return False


def flagged_functions(tree: Tree, predicate: Callable[[ast.AST], bool], skip: frozenset[tuple[str, str]] = frozenset()) -> Reading:
    """The production functions for which ``predicate`` holds; a tagged one is a tagged member."""
    return tally([Member(rel, qual, "function", is_tagged(mod, fn))
                  for rel, mod in production(tree) for qual, fn in functions(mod.syntax)
                  if predicate(fn) and (rel, qual) not in skip])


def scan_dw2a(tree: Tree) -> Reading:
    return flagged_functions(tree, branches_on_coord_tag, PARSE_EDGE)


def scan_dw2b(tree: Tree) -> Reading:
    return flagged_functions(tree, branches_on_relabel)


def untagged_in(reading: Reading, packages: frozenset[str] | None) -> list[Member]:
    """The untagged members of ``reading`` in ``packages`` (every package when ``None``)."""
    return [m for m in reading.members if not m.tagged and (packages is None or package_of(m.path) in packages)]


def target_dw2a(reading: Reading) -> bool:
    inside = [m for m in reading.members if package_of(m.path) in {"geometry", "mesh", "transport"}]
    return not inside and not untagged_in(reading, frozenset({"sn", "cp"}))


def target_dw2b(reading: Reading) -> bool:
    return not untagged_in(reading, None)


# ---- DW3: the faces -----------------------------------------------------------------------------------------

def scan_dw3a(tree: Tree) -> Reading:
    return tally([Member(rel, "Face", "class") for rel, mod in production(tree) for c in classes(mod.syntax) if c.name == "Face"])


def is_face_suffix(fragment: ast.AST, previous: ast.AST | None) -> bool:
    """The constant ``min`` or ``max`` that follows a formatted value in an f-string."""
    return isinstance(fragment, ast.Constant) and fragment.value in ("min", "max") and isinstance(previous, ast.FormattedValue)


def face_string_sites(module: ast.Module) -> int:
    docs = docstring_ids(module)
    hits = 0
    for node in ast.walk(module):
        if isinstance(node, ast.Constant) and isinstance(node.value, str) and node.value in FACE_STRINGS and id(node) not in docs:
            hits += 1
        elif isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add) and isinstance(node.right, ast.Constant) \
                and node.right.value in ("min", "max"):
            hits += 1
        elif isinstance(node, ast.JoinedStr) and any(
                is_face_suffix(v, previous) for previous, v in zip([None, *node.values], node.values)):
            hits += 1
    return hits


def scan_dw3b(tree: Tree) -> Reading:
    """The face-name sites outside ``face.py``, with the two populations (production, ``derivations/``) as census."""
    found = [(rel, face_string_sites(mod.syntax)) for rel, mod in tree.items() if rel != FACE_MODULE]
    population = {"production": sum(n for rel, n in found if not in_derivations(rel)),
                  "derivations": sum(n for rel, n in found if in_derivations(rel))}
    return Reading(sum(n for _, n in found), tuple(Member(rel, kind="site", number=n) for rel, n in found if n),
                   tuple(population.items()))


def scan_dw3c(tree: Tree) -> Reading:
    found = [(rel, sum(1 for n in ast.walk(mod.syntax) if isinstance(n, ast.Call) and call_name(n) in FACE_PARSERS))
             for rel, mod in tree.items() if rel != FACE_MODULE]
    return Reading(sum(n for _, n in found), tuple(Member(rel, kind="site", number=n) for rel, n in found if n))


# ---- DW4: the locators --------------------------------------------------------------------------------------

def scans_bounded(fn: ast.AST) -> bool:
    """A ``for`` loop holding an ``if`` on an order comparison that returns the loop variable or a subscript."""
    for loop in own_nodes(fn):
        if not isinstance(loop, ast.For):
            continue
        names = {x.id for x in ast.walk(loop.target) if isinstance(x, ast.Name)}
        for branch in own_nodes(loop):
            if isinstance(branch, ast.If) and isinstance(branch.test, ast.Compare) \
                    and any(isinstance(o, (ast.Lt, ast.LtE, ast.Gt, ast.GtE)) for o in branch.test.ops):
                if any(isinstance(r, ast.Return) and any((isinstance(x, ast.Name) and x.id in names) or isinstance(x, ast.Subscript)
                                                         for x in ast.walk(r)) for r in ast.walk(branch)):
                    return True
    return False


def calls_searchsorted(fn: ast.AST) -> bool:
    """The name ``searchsorted`` in the function's own body (a docstring or a nested function does not count)."""
    return any((isinstance(n, ast.Name) and n.id == "searchsorted") or (isinstance(n, ast.Attribute) and n.attr == "searchsorted")
               for n in own_nodes(fn))


def scan_dw4(tree: Tree) -> Reading:
    found = []
    for rel, mod in production(tree):
        for qual, fn in functions(mod.syntax):
            ident = f"{rel}::{qual}"
            if ident not in NON_LOCATORS and ident != LOCATOR_HOME and (calls_searchsorted(fn) or scans_bounded(fn)):
                found.append(Member(rel, qual))
    return tally(found)


# ---- DW5: the material id maps ------------------------------------------------------------------------------

def scan_dw5(tree: Tree) -> Reading:
    found = []
    for rel, mod in production(tree):
        for cls in classes(mod.syntax):
            names = stored_names(cls)
            if names & MATERIAL_ID_NAMES or ("materials" in names and package_of(rel) in ("geometry", "mesh")):
                found.append(Member(rel, cls.name, "class"))
    return tally(found)


def target_dw5(reading: Reading) -> bool:
    return [str(m) for m in reading.members] == [DOMAIN_CLASS]


# ---- DW6: the mesh classes ----------------------------------------------------------------------------------

def is_dimension_operand(expr: ast.AST) -> bool:
    if isinstance(expr, ast.Attribute) and expr.attr == "ndim":
        return True
    if isinstance(expr, ast.Name) and expr.id == "ndim":
        return True
    if isinstance(expr, ast.Call) and isinstance(expr.func, ast.Name) and expr.func.id == "len" and expr.args:
        arg = expr.args[0]
        return (isinstance(arg, ast.Attribute) and arg.attr == "axes") or (isinstance(arg, ast.Name) and arg.id == "axes")
    return False


def is_dimension_branch(node: ast.AST) -> bool:
    if isinstance(node, ast.Compare):
        return any(is_dimension_operand(e) for e in [node.left, *node.comparators])
    if isinstance(node, ast.Match):
        return is_dimension_operand(node.subject)
    return False


def scan_dw6(tree: Tree) -> Reading:
    """The mesh classes and the ``isinstance`` sites on them (the count); the strict census of dimension
    branches, by population, is reported in ``census`` and is not part of the count."""
    found: list[Member] = []
    census: Counter[str] = Counter()
    for rel, mod in tree.items():
        part = "derivations" if in_derivations(rel) else ("mesh" if rel.startswith("orpheus/mesh/") else "production")
        for node in ast.walk(mod.syntax):
            if part != "derivations":
                if isinstance(node, ast.ClassDef) and node.name in MESH_CLASSES:
                    found.append(Member(rel, node.name, "mesh class"))
                if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "isinstance" \
                        and len(node.args) == 2 and any(isinstance(x, ast.Name) and x.id in MESH_CLASSES for x in ast.walk(node.args[1])):
                    found.append(Member(rel, kind="isinstance site"))
            if is_dimension_branch(node):
                census[part] += 1
    return Reading(len(found), tuple(found), tuple(sorted(census.items())))


def target_dw6(reading: Reading) -> bool:
    return sum(m.kind == "mesh class" for m in reading.members) == 1 and not any(m.kind == "isinstance site" for m in reading.members)


# ---- DW7, DW8, DW9 ------------------------------------------------------------------------------------------

def scan_dw7(tree: Tree) -> Reading:
    return tally([Member(rel, c.name, "class") for rel, mod in production(tree) for c in classes(mod.syntax) if c.name in SECOND_HEADS])


def scan_dw8(tree: Tree) -> Reading:
    found = []
    for rel, mod in production(tree):
        for node in ast.walk(mod.syntax):
            if isinstance(node, ast.Name) and node.id == "GEOMETRY_ANGULAR_SYMMETRY":
                found.append(Member(rel, kind="store" if isinstance(node.ctx, ast.Store) else "load", number=node.lineno))
    return tally(found)


def holds_coord(cls: ast.ClassDef) -> bool:
    for node in cls.body:
        if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name) \
                and (node.target.id == "coord" or "CoordSystem" in ast.unparse(node.annotation)):
            return True
    return "coord" in stored_names(cls)


def scan_dw9(tree: Tree) -> Reading:
    return tally([Member(rel, c.name, "class") for rel, mod in production(tree) for c in classes(mod.syntax)
                  if holds_coord(c) or c.name == "AxisCoord"])


def target_dw9(reading: Reading) -> bool:
    return all(package_of(m.path) == "sn" and m.qualname != "AxisCoord" for m in reading.members)


# ---- DW10: the frame law -----------------------------------------------------------------------------------

def is_frame_source(expr: ast.AST) -> bool:
    if isinstance(expr, ast.Attribute) and expr.attr in ("axis_index", "axis"):
        return True
    if isinstance(expr, ast.Subscript):
        return is_frame_source(expr.value)
    return isinstance(expr, ast.Call) and call_name(expr) == "face_normal"


#: The iterables whose elements are the axes of a mesh or of a section, never columns of R³: a loop over one of them binds a
#: section axis.  The population: an attribute ``reflective_axes``, ``axis_widths`` or ``axes``, ``range``/``enumerate``
#: of an expression that names one of them or ``ndim``, and a local name assigned from one of these.  A loop over ``range(3)``, ``range(d)`` or any other iterable binds
#: no frame index.
SECTION_AXIS_ITERABLES = frozenset({"reflective_axes", "axis_widths", "axes", "ndim"})
#: The call that mints a motion of R³ from an axis letter (``translation_motion`` reads a vector, not a letter).
MOTION_MINTERS = frozenset({"mirror_motion"})
#: The direction arrays, whose columns are columns of R³: a name bound from one of these (or from such a name's ``copy``)
#: indexed by a section axis reads the frame at the axis index.
DIRECTION_SOURCES = frozenset({"nodes", "directions", "_direction_cosines", "mu_x", "mu_y", "mu_z"})


def _names(node: ast.AST) -> set[str]:
    return {x.id if isinstance(x, ast.Name) else x.attr for x in ast.walk(node) if isinstance(x, (ast.Name, ast.Attribute))}


def is_section_axis_iterable(expr: ast.AST) -> bool:
    if isinstance(expr, ast.Attribute) and expr.attr in SECTION_AXIS_ITERABLES:
        return True
    return isinstance(expr, ast.Call) and call_name(expr) in ("range", "enumerate") and bool(_names(expr) & SECTION_AXIS_ITERABLES)


def _first_target(target: ast.AST) -> set[str]:
    """The name an axis loop binds: the target itself, or the first element of an ``enumerate`` pair."""
    if isinstance(target, ast.Name):
        return {target.id}
    if isinstance(target, ast.Tuple) and target.elts and isinstance(target.elts[0], ast.Name):
        return {target.elts[0].id}
    return set()


def reads_frame_unrouted(fn: ast.AST) -> bool:
    """A function reads a direction's component at a section axis: a frame reader (:data:`FRAME_READERS`, ``axis_cosines``)
    called at a frame index, ``AXIS_NAMES`` subscripted by a face's axis or a name bound from one (a letter of R³ read off a section axis,
    whether a motion is minted from it or not), a motion minted (:data:`MOTION_MINTERS`) from ``AXIS_NAMES`` at any frame index, or a
    direction array (:data:`DIRECTION_SOURCES`) indexed by one. The face's own module, whose name is the section's letter of
    its axis, is not scanned (:func:`scan_dw10`).  A frame index is a face's axis (:func:`is_frame_source`), a name bound from one, or a name a loop over a section's
    axes binds (:func:`is_section_axis_iterable`)."""
    bound: set[str] = set()
    face_bound: set[str] = set()
    directions: set[str] = set()
    iterables = {t.id for node in own_nodes(fn) if isinstance(node, ast.Assign) and is_section_axis_iterable(node.value)
                 for t in node.targets if isinstance(t, ast.Name)}
    for node in own_nodes(fn):
        if isinstance(node, ast.Assign) and is_frame_source(node.value):
            for target in node.targets:
                face_bound |= {x.id for x in ast.walk(target) if isinstance(x, ast.Name)}
            bound |= face_bound
        if isinstance(node, (ast.For, ast.comprehension)) and (
                is_section_axis_iterable(node.iter) or (isinstance(node.iter, ast.Name) and node.iter.id in iterables)):
            bound |= _first_target(node.target)
    for _ in range(2):
        for node in own_nodes(fn):
            if isinstance(node, ast.Assign) and (_names(node.value) & (DIRECTION_SOURCES | directions)):
                for target in node.targets:
                    if isinstance(target, ast.Name):
                        directions.add(target.id)

    def frame_index(arg: ast.AST) -> bool:
        return is_frame_source(arg) or (isinstance(arg, ast.Name) and arg.id in bound)

    for node in own_nodes(fn):
        if isinstance(node, ast.Subscript) and _names(node.value) & {"AXIS_NAMES"} and (
                is_frame_source(node.slice) or (isinstance(node.slice, ast.Name) and node.slice.id in face_bound)):
            return True
        if isinstance(node, ast.Call) and call_name(node) in MOTION_MINTERS:
            if any(isinstance(arg, ast.Subscript) and _names(arg.value) & {"AXIS_NAMES"} and frame_index(arg.slice) for arg in node.args):
                return True
        if isinstance(node, ast.Call) and call_name(node) in (FRAME_READERS | {"axis_cosines"}):
            if any(frame_index(arg) for arg in [*node.args, *(k.value for k in node.keywords)]):
                return True
        if isinstance(node, ast.Subscript):
            index = node.slice.elts if isinstance(node.slice, ast.Tuple) else [node.slice]
            receiver = node.value
            if not any(frame_index(i) for i in index):
                continue
            if (isinstance(receiver, ast.Attribute) and receiver.attr == "axis_cosines") or (
                    isinstance(receiver, ast.Name) and receiver.id in directions | DIRECTION_SOURCES) or (
                    isinstance(receiver, ast.Attribute) and receiver.attr in DIRECTION_SOURCES):
                return True
    return False


def scan_dw10(tree: Tree) -> Reading:
    return tally([Member(rel, qual) for rel, mod in production(tree) if rel != FACE_MODULE for qual, fn in functions(mod.syntax)
                  if reads_frame_unrouted(fn)])


# ---- DW12: the group of a quotient -------------------------------------------------------------------------

def is_by_load(node: ast.AST) -> bool:
    return isinstance(node, ast.Attribute) and node.attr == "by" and isinstance(node.ctx, ast.Load)


def by_reads(fn: ast.AST) -> tuple[int, int]:
    """``(reads, reads that are the receiver of an attribute outside the verb list)`` of ``.by`` in ``fn``.

    A read is a load of the attribute ``by`` (except the right side of an alias assignment), each use of a name
    bound from ``.by`` as the receiver of an attribute, and a ``match`` class pattern with the keyword ``by``."""
    nodes = list(own_nodes(fn))
    aliased = [n for n in nodes if isinstance(n, ast.Assign) and is_by_load(n.value)]
    alias = {t.id for n in aliased for t in n.targets if isinstance(t, ast.Name)}
    alias_values = {id(n.value) for n in aliased}
    reads = outside = 0
    for node in nodes:
        if is_by_load(node) and id(node) not in alias_values:
            reads += 1
        elif isinstance(node, ast.Attribute) and isinstance(node.value, ast.Name) and node.value.id in alias:
            reads += 1
        elif isinstance(node, ast.MatchClass) and "by" in node.kwd_attrs:
            reads += 1
        if isinstance(node, ast.Attribute) and node.attr not in BY_VERBS and (
                (is_by_load(node.value) and id(node.value) not in alias_values)
                or (isinstance(node.value, ast.Name) and node.value.id in alias)):
            outside += 1
    return reads, outside


def stored_part_loads(rel: str, syntax: ast.Module) -> list[Member]:
    """Every load of an attribute named for a stored part of the group (:data:`BY_PARTS`) in the module ``rel``, whatever
    its receiver, one member per load at its line; none in :data:`GROUP_MODULE`, which defines them."""
    if rel == GROUP_MODULE:
        return []
    return [Member(rel, node.attr, "stored part", number=node.lineno) for node in ast.walk(syntax)
            if isinstance(node, ast.Attribute) and node.attr in BY_PARTS and isinstance(node.ctx, ast.Load)]


def scan_dw12(tree: Tree) -> Reading:
    """The reads of ``.by`` (counted), the reads outside the verb list, the loads of a stored part of the group outside
    its module and the files naming ``SubgroupOfO3`` (members). The count is reads plus files, as the row writes it."""
    found, subgroup_files, count = [], set(), 0
    for rel, mod in production(tree):
        found += stored_part_loads(rel, mod.syntax)
        if rel != CERTIFICATE_MODULE:
            for qual, fn in functions(mod.syntax):
                reads, outside = by_reads(fn)
                if reads:
                    count += reads
                    found.append(Member(rel, qual, "read", number=reads))
                if outside:
                    found.append(Member(rel, qual, "outside the verbs", number=outside))
        if any((isinstance(n, ast.Name) and n.id == "SubgroupOfO3") or (isinstance(n, ast.Attribute) and n.attr == "SubgroupOfO3")
               for n in ast.walk(mod.syntax)):
            subgroup_files.add(rel)
    found += [Member(rel, kind="SubgroupOfO3") for rel in sorted(subgroup_files)]
    return Reading(count + len(subgroup_files), tuple(found))


def target_dw12(reading: Reading) -> bool:
    return not any(m.kind in ("outside the verbs", "stored part", "SubgroupOfO3") for m in reading.members)


# ---- DW1: the runtime row ----------------------------------------------------------------------------------

DW1_PAIRS = (("CARTESIAN", 1), ("CARTESIAN", 2), ("CARTESIAN", 3), ("CYLINDRICAL", 1), ("CYLINDRICAL", 2), ("SPHERICAL", 1))


def read_dw1(context: RuntimeContext, owner: object | None = None) -> Reading:
    """The pairs for which ``group_of(c, d)`` yields a group the space turns into a ``Quotient``. The module
    is looked up by name unless ``owner`` is given; a lookup that fails raises ``_Absent``."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.manifold import Quotient, RealSpace
    try:
        holder = owner if owner is not None else importlib.import_module(context.module)
        group_of = getattr(holder, "group_of")
    except (ImportError, AttributeError):
        raise _Absent("group_of") from None
    real_space = context.space() if context.space is not None else RealSpace(3)
    bad = []
    for name, dimension in DW1_PAIRS:
        label = f"({name}, {dimension})"
        try:
            ok = isinstance(real_space.quotient(group_of(getattr(CoordSystem, name), dimension)), Quotient)
        except Exception as error:
            bad.append(Member(label, kind="pair", qualname=type(error).__name__))
        else:
            if not ok:
                bad.append(Member(label, kind="pair", qualname="not a Quotient"))
    return Reading(len(DW1_PAIRS) - len(bad), tuple(bad))


def dw1_control_found(source: str, expected_count: int) -> bool:
    """The planted module alone, with a stub space that answers a ``Quotient`` (an instance of one of its concrete
    arms, found through the head so the script names no arm: the head is abstract), reads the expected count."""
    import inspect

    from orpheus.geometry.manifold import Quotient

    arm = next(c for c in Quotient.__subclasses__() if not inspect.isabstract(c))

    class StubSpace:
        def quotient(self, group: object) -> object:
            return object.__new__(arm)

    with tempfile.TemporaryDirectory() as scratch:
        path = pathlib.Path(scratch) / "_w6_dw1_planted.py"
        path.write_text(source)
        spec = importlib.util.spec_from_file_location("_w6_dw1_planted", path)
        if spec is None or spec.loader is None:
            return False
        planted = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(planted)
        try:
            return read_dw1(RuntimeContext("_w6_dw1_planted", StubSpace), planted).count == expected_count
        except _Absent:
            return False


def target_dw1(reading: Reading) -> bool:
    return reading.count == len(DW1_PAIRS)


# ---- the rows ----------------------------------------------------------------------------------------------

def count_zero(reading: Reading) -> bool:
    return reading.count == 0


PP = PLANTED_PATH

ROWS: tuple[Row, ...] = (
    RuntimeRow("DW1", target_dw1, 'def group_of(c, d):\n    return "trivial"\n', len(DW1_PAIRS)),
    StaticRow("DW2a", scan_dw2a, target_dw2a, CONTROL_DW2A, 5, (
        f"{PP}::a", f"{PP}::b", f"{PP}::c", f"{PP}::d", f"{PP}::e")),
    StaticRow("DW2b", scan_dw2b, target_dw2b, CONTROL_DW2B, 6, (
        f"{PP}::a", f"{PP}::b", f"{PP}::c", f"{PP}::d", f"{PP}::e", f"{PP}::f")),
    StaticRow("DW3a", scan_dw3a, lambda r: [str(m) for m in r.members] == [FACE_CLASS], "class Face:\n    pass\n",
              1, (f"{PP}::Face",)),
    StaticRow("DW3b", scan_dw3b, count_zero, CONTROL_DW3B, 3, (f"{PP}: 3",)),
    StaticRow("DW3c", scan_dw3c, count_zero, CONTROL_DW3C, 3, (f"{PP}: 3",)),
    StaticRow("DW4", scan_dw4, count_zero, CONTROL_DW4, 3, (f"{PP}::a", f"{PP}::b", f"{PP}::outer.inner")),
    StaticRow("DW5", scan_dw5, target_dw5, CONTROL_DW5, 3, (f"{PP}::A", f"{PP}::B", f"{PP}::C")),
    StaticRow("DW6", scan_dw6, target_dw6, CONTROL_DW6, 2, (f"class Mesh1D ({PP})", f"isinstance site ({PP})")),
    StaticRow("DW7", scan_dw7, count_zero, CONTROL_DW7, 5, tuple(f"{PP}::{n}" for n in sorted(SECOND_HEADS))),
    StaticRow("DW8", scan_dw8, count_zero, CONTROL_DW8, 2, (f"{PP}:1 store", f"{PP}:3 load")),
    StaticRow("DW9", scan_dw9, target_dw9, CONTROL_DW9, 4, tuple(f"{PP}::{n}" for n in ("A", "B", "C", "AxisCoord"))),
    StaticRow("DW10", scan_dw10, count_zero, CONTROL_DW10, 12, tuple(f"{PP}::{n}" for n in "abcdefghijkl")),
    StaticRow("DW12", scan_dw12, target_dw12, CONTROL_DW12, 5, (
        f"read {PP}::a: 1", f"outside the verbs {PP}::a: 1", f"read {PP}::b: 1", f"read {PP}::c: 1",
        f"read {PP}::f: 1", f"outside the verbs {PP}::f: 1", f"SubgroupOfO3 named in {PP}")),
)


def main(tree: pathlib.Path, rows: tuple[Row, ...] = ROWS, dw1_module: str = DEFAULT_DW1_MODULE,
         space: Callable[[], QuotientingSpace] | None = None) -> int:
    """Read every row on ``tree`` (a repository root) and return the exit code. The process is not checked here."""
    lost = [row.id for row in rows if not row.control_found()]
    source = load_tree(tree)
    context = RuntimeContext(dw1_module, space)
    red = False
    for row in rows:
        try:
            reading = row.read(source, context)
        except _Absent as absent:
            print(f"{row.id:<5} ABSENT {absent}")
            red = True
            continue
        at_target = row.target(reading)
        red = red or not at_target
        print(f"{row.id:<5} count {reading.count} {'GREEN' if at_target else 'RED'}")
        for line in reading.lines():
            print(f"        {line}")
    for row_id in lost:
        print(f"CONTROL FAILED {row_id}")
    return _core().exit_code(lost, red)


def _core() -> Any:
    """The shared core of the done-when scripts, ``donewhen.py`` beside this file, loaded by its path: the gate of this script refuses an
    import statement of anything that is not the standard library, in the module or in a function, so the core is read as a file."""
    path = pathlib.Path(__file__).resolve().with_name("donewhen.py")
    spec = importlib.util.spec_from_file_location("orpheus_tools_donewhen", path)
    if spec is None or spec.loader is None:
        raise ImportError(f"the shared core {path} cannot be loaded")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def enter() -> int:
    """The script entry: the shared core puts ``ORPHEUS_TREE`` first on the path, checks that ``orpheus`` resolves under it, runs ``main``."""
    return _core().enter(main)


if __name__ == "__main__":
    sys.exit(enter())
