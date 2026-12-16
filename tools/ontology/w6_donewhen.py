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
from typing import Any

Tree = Mapping[str, ast.Module]

TAG_MARKS = ("ELEGANCE-DEBT[", "SCOPE-BOUNDARY[")
TAG_LINES_ATTRIBUTE = "tag_lines"
DEFAULT_DW1_MODULE = "orpheus.geometry.spatial_group"
PLANTED_PATH = "orpheus/geometry/_planted.py"
FACE_MODULE = "orpheus/geometry/face.py"
PARSER_MODULE = "orpheus/geometry/faces.py"
CERTIFICATE_MODULE = "orpheus/reference/certificate.py"

# DW2a: the members and tag strings of the coordinate word, and the two functions that are the parse edge.
COORD_MEMBERS = frozenset(
    [("CoordSystem", m) for m in ("CARTESIAN", "CYLINDRICAL", "SPHERICAL")]
    + [("AxisCoord", m) for m in ("CARTESIAN", "RADIAL_SPHERICAL", "RADIAL_CYLINDRICAL")])
TAG_STRINGS = frozenset({"cartesian", "cylindrical", "spherical", "slab", "cylinder", "sphere",
                         "radial_spherical", "radial_cylindrical"})
PARSE_EDGE = frozenset({("orpheus/geometry/spatial_group.py", "group_of"),
                        ("orpheus/geometry/spatial_group.py", "coord_of")})
# DW2b: the attributes that relabel the coordinate word.
RELABEL = frozenset({"kept_columns", "acts_on_kept_space", "is_cartesian", "is_curvilinear", "kept_axes",
                     "orbit_dimension", "orbit_rank", "radial_block_dimension"})
# DW3: the face-name strings and the three functions of the string parser.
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
LOCATOR_HOME = "orpheus/geometry/region_partition.py::LevelCuts.interval_of"
# DW5: the names of a region-to-material id map.
MATERIAL_ID_NAMES = frozenset({"mat_ids", "mat_map", "region_materials", "_mat_ids", "region_mat_ids"})
# DW6, DW7, DW10, DW12.
MESH_CLASSES = frozenset({"Mesh1D", "Mesh2D", "AxisMesh", "RadialAxisMesh"})
SECOND_HEADS = frozenset({"Chart", "DirectionDomain", "LineDomain", "DirectionShape", "LineShape"})
FRAME_READERS = frozenset({"mean_axis_cosine", "_face_cosine", "half_range"})
BY_VERBS = frozenset({
    "name", "contains_element", "contains", "is_trivial", "lie_dimension", "generic_images",
    "generic_orbit_dimension", "is_normalised_by", "normalises", "linear_part", "is_subset_of_product",
    "orbit_stabiliser", "mirror_axis", "rotation_axis"})

FUNCTION_NODES = (ast.FunctionDef, ast.AsyncFunctionDef)
SCOPE_NODES = (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef, ast.Lambda)


@dataclasses.dataclass(frozen=True)
class Reading:
    """What a predicate counted: ``count`` and the ``members`` it names (a member is a string)."""
    count: int
    members: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        if isinstance(self.count, bool) or not isinstance(self.count, int) or self.count < 0:
            raise ValueError(f"a reading's count is a non-negative integer, got {self.count!r}")
        if not isinstance(self.members, tuple) or not all(isinstance(m, str) for m in self.members):
            raise ValueError(f"a reading's members are a tuple of strings, got {self.members!r}")


@dataclasses.dataclass(frozen=True)
class Row:
    """One done-when row: ``scan`` reads a tree, ``target`` says whether the reading is at the target, and
    ``control`` is the source (for DW1, the module) that ``scan`` must find."""
    id: str
    scan: Callable[..., Reading]
    target: Callable[[Reading], bool]
    control: str

    def __post_init__(self) -> None:
        if not isinstance(self.id, str) or not self.id:
            raise ValueError(f"a row has a non-empty string id, got {self.id!r}")
        if not callable(self.scan) or not callable(self.target):
            raise ValueError(f"row {self.id}: scan and target are callables")
        if not isinstance(self.control, str):
            raise ValueError(f"row {self.id}: the control is a source string, got {type(self.control).__name__}")


class _Absent(Exception):
    """A name that a unit of the wave mints is not yet in the tree; the row reads red, not an error."""


# ---- reading the tree --------------------------------------------------------------------------------------

def parse_source(text: str) -> ast.Module:
    """Parse ``text`` and record, on the module, the lines whose comment holds a debt or scope tag."""
    module = ast.parse(text)
    lines = frozenset(tok.start[0] for tok in tokenize.generate_tokens(io.StringIO(text).readline)
                      if tok.type == tokenize.COMMENT and any(mark in tok.string for mark in TAG_MARKS))
    setattr(module, TAG_LINES_ATTRIBUTE, lines)
    return module


def load_tree(root: pathlib.Path) -> dict[str, ast.Module]:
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


def production(tree: Tree) -> Iterator[tuple[str, ast.Module]]:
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


def is_tagged(module: ast.Module, fn: ast.FunctionDef | ast.AsyncFunctionDef) -> bool:
    """A function is tagged when a comment within its source span holds ``ELEGANCE-DEBT[`` or ``SCOPE-BOUNDARY[``."""
    end = fn.end_lineno if fn.end_lineno is not None else fn.lineno
    return any(fn.lineno <= line <= end for line in getattr(module, TAG_LINES_ATTRIBUTE, frozenset()))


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


def tally(members: list[str]) -> Reading:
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
    """The production functions for which ``predicate`` holds; a tagged one carries the suffix `` [tagged]``."""
    found = []
    for rel, mod in production(tree):
        for qual, fn in functions(mod):
            if predicate(fn) and (rel, qual) not in skip:
                found.append(f"{rel}::{qual}" + (" [tagged]" if is_tagged(mod, fn) else ""))
    return tally(found)


def scan_dw2a(tree: Tree) -> Reading:
    return flagged_functions(tree, branches_on_coord_tag, PARSE_EDGE)


def scan_dw2b(tree: Tree) -> Reading:
    return flagged_functions(tree, branches_on_relabel)


def untagged_in(reading: Reading, packages: frozenset[str] | None) -> list[str]:
    """The untagged members of ``reading`` in ``packages`` (every package when ``None``)."""
    return [m for m in reading.members if not m.endswith(" [tagged]")
            and (packages is None or package_of(m.split("::")[0]) in packages)]


def target_dw2a(reading: Reading) -> bool:
    inside = [m for m in reading.members if package_of(m.split("::")[0]) in {"geometry", "mesh", "transport"}]
    return not inside and not untagged_in(reading, frozenset({"sn", "cp"}))


def target_dw2b(reading: Reading) -> bool:
    return not untagged_in(reading, None)


# ---- DW3: the faces -----------------------------------------------------------------------------------------

def scan_dw3a(tree: Tree) -> Reading:
    return tally([f"{rel}::Face" for rel, mod in production(tree) for c in classes(mod) if c.name == "Face"])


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
                isinstance(v, ast.Constant) and str(v.value).endswith(("min", "max")) for v in node.values):
            hits += 1
    return hits


def scan_dw3b(tree: Tree) -> Reading:
    found = [(rel, face_string_sites(mod)) for rel, mod in tree.items() if rel != FACE_MODULE]
    return Reading(sum(n for _, n in found), tuple(f"{rel}: {n}" for rel, n in found if n))


def scan_dw3c(tree: Tree) -> Reading:
    found = [(rel, sum(1 for n in ast.walk(mod) if isinstance(n, ast.Call) and call_name(n) in FACE_PARSERS))
             for rel, mod in tree.items() if rel not in (FACE_MODULE, PARSER_MODULE)]
    return Reading(sum(n for _, n in found), tuple(f"{rel}: {n}" for rel, n in found if n))


# ---- DW4: the locators --------------------------------------------------------------------------------------

def scans_bounded(fn: ast.AST) -> bool:
    """A ``for`` loop holding an ``if`` on an order comparison that returns the loop variable or a subscript."""
    for loop in ast.walk(fn):
        if not isinstance(loop, ast.For):
            continue
        names = {x.id for x in ast.walk(loop.target) if isinstance(x, ast.Name)}
        for branch in ast.walk(loop):
            if isinstance(branch, ast.If) and isinstance(branch.test, ast.Compare) \
                    and any(isinstance(o, (ast.Lt, ast.LtE, ast.Gt, ast.GtE)) for o in branch.test.ops):
                if any(isinstance(r, ast.Return) and any((isinstance(x, ast.Name) and x.id in names) or isinstance(x, ast.Subscript)
                                                         for x in ast.walk(r)) for r in ast.walk(branch)):
                    return True
    return False


def scan_dw4(tree: Tree) -> Reading:
    found = []
    for rel, mod in production(tree):
        for qual, fn in functions(mod):
            ident = f"{rel}::{qual}"
            if ident not in NON_LOCATORS and ident != LOCATOR_HOME and ("searchsorted" in ast.unparse(fn) or scans_bounded(fn)):
                found.append(ident)
    return tally(found)


# ---- DW5: the material id maps ------------------------------------------------------------------------------

def scan_dw5(tree: Tree) -> Reading:
    found = []
    for rel, mod in production(tree):
        for cls in classes(mod):
            names = stored_names(cls)
            if names & MATERIAL_ID_NAMES or ("materials" in names and package_of(rel) in ("geometry", "mesh")):
                found.append(f"{rel}::{cls.name}")
    return tally(found)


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
    """The mesh classes and the ``isinstance`` sites on them (counted); the strict census of dimension branches
    is reported in the members under ``census`` and is not part of the count."""
    found: list[str] = []
    census: Counter[str] = Counter()
    for rel, mod in tree.items():
        part = "derivations" if in_derivations(rel) else ("mesh" if rel.startswith("orpheus/mesh/") else "production")
        for node in ast.walk(mod):
            if part != "derivations":
                if isinstance(node, ast.ClassDef) and node.name in MESH_CLASSES:
                    found.append(f"class {node.name} ({rel})")
                if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "isinstance" \
                        and len(node.args) == 2 and any(isinstance(x, ast.Name) and x.id in MESH_CLASSES for x in ast.walk(node.args[1])):
                    found.append(f"isinstance site ({rel})")
            if is_dimension_branch(node):
                census[part] += 1
    return Reading(len(found), tuple(found) + tuple(f"census {part}: {n}" for part, n in sorted(census.items())))


def target_dw6(reading: Reading) -> bool:
    classes_left = [m for m in reading.members if m.startswith("class ")]
    return len(classes_left) <= 1 and not any(m.startswith("isinstance site") for m in reading.members)


# ---- DW7, DW8, DW9 ------------------------------------------------------------------------------------------

def scan_dw7(tree: Tree) -> Reading:
    return tally([c.name for _, mod in production(tree) for c in classes(mod) if c.name in SECOND_HEADS])


def scan_dw8(tree: Tree) -> Reading:
    found = []
    for rel, mod in production(tree):
        for node in ast.walk(mod):
            if isinstance(node, ast.Name) and node.id == "GEOMETRY_ANGULAR_SYMMETRY":
                found.append(f"{rel}:{node.lineno} {'store' if isinstance(node.ctx, ast.Store) else 'load'}")
    return tally(found)


def holds_coord(cls: ast.ClassDef) -> bool:
    for node in cls.body:
        if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name) \
                and (node.target.id == "coord" or "CoordSystem" in ast.unparse(node.annotation)):
            return True
    return "coord" in stored_names(cls)


def scan_dw9(tree: Tree) -> Reading:
    return tally([f"{rel}::{c.name}" for rel, mod in production(tree) for c in classes(mod)
                  if holds_coord(c) or c.name == "AxisCoord"])


def target_dw9(reading: Reading) -> bool:
    return all(package_of(m.split("::")[0]) == "sn" and not m.endswith("::AxisCoord") for m in reading.members)


# ---- DW10: the frame law -----------------------------------------------------------------------------------

def is_frame_source(expr: ast.AST) -> bool:
    if isinstance(expr, ast.Attribute) and expr.attr in ("axis_index", "axis"):
        return True
    if isinstance(expr, ast.Subscript):
        return is_frame_source(expr.value)
    return isinstance(expr, ast.Call) and call_name(expr) == "face_normal"


def reads_frame_unrouted(fn: ast.AST) -> bool:
    bound: set[str] = set()
    for node in own_nodes(fn):
        if isinstance(node, ast.Assign) and is_frame_source(node.value):
            for target in node.targets:
                bound |= {x.id for x in ast.walk(target) if isinstance(x, ast.Name)}
    for node in own_nodes(fn):
        if isinstance(node, ast.Call) and call_name(node) in FRAME_READERS:
            for arg in [*node.args, *(k.value for k in node.keywords)]:
                if is_frame_source(arg) or (isinstance(arg, ast.Name) and arg.id in bound):
                    return True
    return False


def scan_dw10(tree: Tree) -> Reading:
    return tally([f"{rel}::{qual}" for rel, mod in production(tree) for qual, fn in functions(mod)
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


def scan_dw12(tree: Tree) -> Reading:
    found, subgroup_files, count = [], set(), 0
    for rel, mod in production(tree):
        if rel != CERTIFICATE_MODULE:
            for qual, fn in functions(mod):
                reads, outside = by_reads(fn)
                if reads:
                    count += reads
                    found.append(f"read {rel}::{qual}: {reads}")
                if outside:
                    found.append(f"outside the verbs {rel}::{qual}: {outside}")
        if any((isinstance(n, ast.Name) and n.id == "SubgroupOfO3") or (isinstance(n, ast.Attribute) and n.attr == "SubgroupOfO3")
               for n in ast.walk(mod)):
            subgroup_files.add(rel)
    found += [f"SubgroupOfO3 named in {rel}" for rel in sorted(subgroup_files)]
    return Reading(count + len(subgroup_files), tuple(found))


def target_dw12(reading: Reading) -> bool:
    return not any(m.startswith(("outside the verbs", "SubgroupOfO3")) for m in reading.members)


# ---- DW1: the runtime row ----------------------------------------------------------------------------------

DW1_PAIRS = (("CARTESIAN", 1), ("CARTESIAN", 2), ("CARTESIAN", 3), ("CYLINDRICAL", 1), ("CYLINDRICAL", 2), ("SPHERICAL", 1))


def scan_dw1(tree: Tree, *, module: Any, space: Callable[[], object] | None = None) -> Reading:
    """The pairs for which ``group_of(c, d)`` yields a group the space turns into a ``Quotient``. ``module``
    is a module name or a module object; a lookup that fails raises ``_Absent``. ``tree`` is not read."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.manifold import Quotient, RealSpace
    try:
        owner = importlib.import_module(module) if isinstance(module, str) else module
        group_of = getattr(owner, "group_of")
    except (ImportError, AttributeError):
        raise _Absent("group_of") from None
    real_space = space() if space is not None else RealSpace(3)
    bad = []
    for name, dimension in DW1_PAIRS:
        label = f"({name}, {dimension})"
        try:
            ok = isinstance(real_space.quotient(group_of(getattr(CoordSystem, name), dimension)), Quotient)  # type: ignore[attr-defined]
        except Exception as error:
            bad.append(f"{label}: {type(error).__name__}")
        else:
            if not ok:
                bad.append(f"{label}: not a Quotient")
    return Reading(len(DW1_PAIRS) - len(bad), tuple(bad))


def dw1_control_found(source: str) -> bool:
    """The planted module alone, with a stub space that answers a ``Quotient``, reads six of six."""
    from orpheus.geometry.manifold import Quotient

    class StubSpace:
        def quotient(self, group: object) -> object:
            return object.__new__(Quotient)

    with tempfile.TemporaryDirectory() as scratch:
        path = pathlib.Path(scratch) / "_w6_dw1_planted.py"
        path.write_text(source)
        spec = importlib.util.spec_from_file_location("_w6_dw1_planted", path)
        if spec is None or spec.loader is None:
            return False
        planted = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(planted)
        try:
            return scan_dw1({}, module=planted, space=StubSpace).count == len(DW1_PAIRS)
        except _Absent:
            return False


def target_dw1(reading: Reading) -> bool:
    return reading.count == len(DW1_PAIRS)


# ---- the rows ----------------------------------------------------------------------------------------------

def count_zero(reading: Reading) -> bool:
    return reading.count == 0


ROWS: tuple[Row, ...] = (
    Row("DW1", scan_dw1, target_dw1, 'def group_of(c, d):\n    return "trivial"\n'),
    Row("DW2a", scan_dw2a, target_dw2a,
        "from x import CoordSystem\ndef f(c):\n    return c is CoordSystem.CYLINDRICAL\n"),
    Row("DW2b", scan_dw2b, target_dw2b,
        "def f(q, p):\n    if q.kept_columns == 3:\n        return 1\n    if p.is_cartesian:\n        return 2\n"),
    Row("DW3a", scan_dw3a, lambda r: r.members == (FACE_MODULE + "::Face",), "class Face:\n    pass\n"),
    Row("DW3b", scan_dw3b, count_zero, 'def f(axis):\n    x = "ymax"\n    s = axis + "min"\n    return x, s\n'),
    Row("DW3c", scan_dw3c, count_zero, 'def f():\n    return face_normal("xmin")\n'),
    Row("DW4", scan_dw4, count_zero,
        "import numpy as np\ndef a(x, e):\n    return np.searchsorted(e, x)\n"
        "def b(x, e):\n    for i, v in enumerate(e):\n        if x < v:\n            return i\n"),
    Row("DW5", scan_dw5, lambda r: r.count <= 1 and all(m.endswith("::Domain") for m in r.members),
        "class K:\n    region_materials: tuple[int, ...]\n    def __init__(self, mesh):\n        self.mat_map: object = mesh.mat_ids\n"),
    Row("DW6", scan_dw6, target_dw6,
        "def f(m, mesh, arr):\n    if isinstance(m, Mesh1D):\n        pass\n    if mesh.ndim == 1:\n        pass\n"
        "    if arr.ndim == 2:\n        pass\n"),
    Row("DW7", scan_dw7, count_zero, "class Chart:\n    pass\n"),
    Row("DW8", scan_dw8, count_zero, "GEOMETRY_ANGULAR_SYMMETRY = {}\n"),
    Row("DW9", scan_dw9, target_dw9, "class K:\n    coord: CoordSystem\n"),
    Row("DW10", scan_dw10, count_zero,
        "def f(face, q, label, s):\n    a = mean_axis_cosine(face.axis)\n    b = half_range(q, label.axis_index, s)\n"
        "def g(n, key):\n    return _face_cosine(n, face_normal(key)[0])\n"),
    Row("DW12", scan_dw12, target_dw12,
        "def f(q, self):\n    match q:\n        case Quotient(by=b):\n            pass\n    by = self.entry.by\n    return by.mirror_axis\n"),
)


def control_found(row: Row) -> bool:
    if row.id == "DW1":
        return dw1_control_found(row.control)
    return row.scan({PLANTED_PATH: parse_source(row.control)}).count >= 1


def main(tree: pathlib.Path, rows: tuple[Row, ...] = ROWS, dw1_module: str = DEFAULT_DW1_MODULE,
         space: Callable[[], object] | None = None) -> int:
    """Read every row on ``tree`` (a repository root) and return the exit code. The process is not checked here."""
    lost = [row.id for row in rows if not control_found(row)]
    source = load_tree(tree)
    red = False
    for row in rows:
        try:
            reading = row.scan(source, module=dw1_module, space=space) if row.id == "DW1" else row.scan(source)
        except _Absent as absent:
            print(f"{row.id:<5} ABSENT {absent}")
            red = True
            continue
        at_target = row.target(reading)
        red = red or not at_target
        print(f"{row.id:<5} count {reading.count} {'GREEN' if at_target else 'RED'}")
        for member in reading.members:
            print(f"        {member}")
    for row_id in lost:
        print(f"CONTROL FAILED {row_id}")
    return 2 if lost else (1 if red else 0)


def enter() -> int:
    """The script entry: put ``ORPHEUS_TREE`` first on the path, check that ``orpheus`` resolves under it, run ``main``."""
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
    return main(root)


if __name__ == "__main__":
    sys.exit(enter())
