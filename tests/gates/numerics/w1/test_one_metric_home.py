r"""G07c: the metric has one home, the factors; the base holds no leaf branch; the arm question is asked at pinned doors only (N07 spec 7.8, 6.8; rulings R1 to R3, R6, R14, R20).

Eight legs over ``orpheus/`` outside ``derivations/``, one test function each (so a reading at any commit names its leg), each beside a planted-source control that
shows its predicate reads a known member:

1. ``#759``: 0 lines carry the tag (a text scan; the tag marks the branches kept for the legacy leaf).
2. ``inner_product_weights``: 0 keyword, attribute, annotated assignment, parameter or string constant of that name (the string constants cover ``getattr``/``hasattr``).
3. the dataclass fields of ``FunctionSpace``, ``TensorSpace`` and ``DirectSumSpace`` hold none of ``name``, ``shape``, ``metric``, ``inner_product_weights``.
4. every concrete member of the base is reached through at least one arm's MRO without an override, except ``coordinates_of`` (the sum extends it through ``super()``).
5. ``DirectSumSpace`` defines none of the six axis verbs, no ``_no_factors`` and no ``inner_product_weights``, and does not answer any of them at run time.
6. the seven messages of the retired refusals occur in 0 lines.
7. the doors: every spelling of the arm question (``isinstance``/``issubclass`` whose class argument names ``TensorSpace``, ``DirectSumSpace`` or ``SpaceArms``;
   ``type(x) is`` or ``==`` an arm; a class pattern ``case TensorSpace()``; ``_is_sum(x)``) sits in a function pinned by (file, qualified function) in ONE of TWO SETS: the
   tagged set (each node's function carries ``SCOPE-BOUNDARY[guard]`` in its docstring or on a comment line inside it, naming its machinery) and the untagged set
   (functions that answer per arm). A function in neither set, or in the wrong one, reads red; they are two test functions.
8. 0 unions (``|``, ``Union[...]``, ``Optional[...]``, each also inside a quoted annotation) of ``TensorSpace`` and ``DirectSumSpace``, and of ``Variance`` and ``FormlessVariance``, outside the two alias statements, each exempt only in its defining module (``SpaceArms`` in ``direct_sum.py``, ``VarianceArms`` in ``factor.py``).

The door predicate is the one of the unit's door census (``check/w_3_door_predicate.py`` of the opening), written here from its definition: this file reads no scratch
file. The two door literals are written from 7.8's row for the state AFTER the unit (R19: gates first); a door the built tree places differently is a finding reported with
the door it concerns, never a silent re-pin. The tagged set after the unit holds ``axis_marginal._mint``, ``moment_head.moment_head_axis``,
``MultiplicationOperator.__post_init__``, ``direct_sum.bulk_and_trace``, ``isotropic_transfer._plain_scalar_end`` (R31, the energy family's plain-scalar end) and ``FaceField.__post_init__`` (the W3 tag of ``_bases.py``); the second ``FaceField`` door,
``BoundaryField.from_face_arrays_on``, is a refuser (R20) and is either tagged (in the tagged set) or retyped (in neither set): it is never untagged. The untagged set holds the
functions that answer per arm. ``TraceRestrictionOperator._check_codomain_rows``, ``direct_sum.is_full_field`` (the one predicate of the full field, R24), ``trace._every_summand`` (the one fold of the summand predicates, which ``_summands_carry`` and ``is_angular_trace`` call; R33, E4), ``assert_energy_extent_conforms``, ``TensorSpace.__mul__`` and the
sum's own helpers (``_is_sum``, ``leaf``, ``with_coordinates``).

Readings at the base tip ``ac3536408`` are in the commit message of the gates commit; every leg but the planted-source controls reads red there. Exact on any host:
a parse of tracked text and class introspection. Mutations (each described for the reviewers): re-add the field ``inner_product_weights`` to the base; re-add one tag
line; re-add ``_axis_index`` to ``DirectSumSpace``; add one ``isinstance(x, DirectSumSpace)`` in a function not in the pin (the second spelling is read); delete the
``SCOPE-BOUNDARY[guard]`` tag from ``_mint`` (the tag leg).
"""

from __future__ import annotations

import ast
import dataclasses
import re
from pathlib import Path

import pytest

pytestmark = pytest.mark.foundation

ROOT = Path(__file__).resolve().parents[4]
HERE = "tests/gates/numerics/w1/test_one_metric_home.py"

# The text of a tag is spelled so that this file's own planted sources never read as a tag of orpheus/.
LEAF_TAG = "#" + "759"
TAG_RE = re.compile(r"SCOPE-BOUNDARY\[guard\]")
ARM_NAMES = frozenset({"TensorSpace", "DirectSumSpace", "SpaceArms"})
SUM_PREDICATES = frozenset({"_is_sum"})
AXIS_VERBS = ("_axis_index", "axis", "without_axis", "with_axis", "positions_spanned_by")
FIELDS = ("name", "shape", "metric", "inner_product_weights")
MESSAGES = (
    "is not its primal",
    "metric source of its own",
    "a legacy leaf holds no factor labels",
    "stores no metric source",
    "not constructed directly",
    "leaf space with no named factors",
    "arm is not on the FunctionSpace allow-list",
)
#: A concrete member of the base that both arms override and the base still keeps: the sum extends it through ``super()``.
LISTED_OVERRIDE = frozenset({"coordinates_of"})

#: The doors after the unit that refuse what is not a tensor space at an operator or field end, each carrying ``SCOPE-BOUNDARY[guard]``.
TAGGED_DOORS = frozenset({
    ("orpheus/numerics/axis_marginal.py", "_mint"),
    ("orpheus/numerics/spaces/moment_head.py", "moment_head_axis"),
    ("orpheus/transport/operators/multiplication_operator.py", "MultiplicationOperator.__post_init__"),
    ("orpheus/numerics/direct_sum.py", "bulk_and_trace"),
    ("orpheus/numerics/trial_test.py", "_walk"),
    ("orpheus/transport/fields/_bases.py", "FaceField.__post_init__"),
    ("orpheus/transport/operators/isotropic_transfer.py", "_plain_scalar_end"),
})
#: R20: a refuser that is tagged joins the tagged set, one that is retyped leaves both sets; never untagged.
FACE_FIELD_SECOND_DOOR = ("orpheus/transport/fields/_bases.py", "BoundaryField.from_face_arrays_on")
#: The functions that answer the arm question per arm and refuse nothing.
UNTAGGED_DOORS = frozenset({
    ("orpheus/numerics/elementary_operators.py", "TraceRestrictionOperator._check_codomain_rows"),
    ("orpheus/numerics/direct_sum.py", "is_full_field"),
    ("orpheus/numerics/trace.py", "_every_summand"),
    ("orpheus/transport/operators/_energy_conformity.py", "assert_energy_extent_conforms"),
    ("orpheus/numerics/space.py", "TensorSpace.__mul__"),
    ("orpheus/numerics/direct_sum.py", "_is_sum"),
    ("orpheus/numerics/direct_sum.py", "DirectSumSpace.leaf"),
    ("orpheus/numerics/direct_sum.py", "DirectSumSpace._block_forms"),
    ("orpheus/numerics/direct_sum.py", "_summand_verb"),
})


def _require(cond: object, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def population() -> dict[str, str]:
    r"""``{path relative to the root: source}`` of every ``.py`` of ``orpheus/`` outside ``derivations/``."""
    sources = {
        str(p.relative_to(ROOT)): p.read_text()
        for p in sorted((ROOT / "orpheus").rglob("*.py"))
        if "derivations" not in p.parts and "__pycache__" not in p.parts
    }
    _require(len(sources) > 100 and "orpheus/numerics/space.py" in sources, f"INSTRUMENT DEAD: the population holds {len(sources)} files")
    return sources


# --- the predicates, each a pure function of source text ---------------------------------------------------------------------

def lines_with(source: str, needle: str) -> list[int]:
    r"""The 1-based line numbers whose text contains ``needle``."""
    return [i for i, line in enumerate(source.splitlines(), 1) if needle in line]


def message_lines(source: str, fragment: str) -> list[int]:
    r"""The 1-based lines on which ``fragment`` occurs in the text of a module, a message split over two lines of a literal counting at its first line."""
    raw = lines_with(source, fragment)
    lines = source.splitlines()
    hits = set(raw)
    for n in ast.walk(ast.parse(source)):
        if isinstance(n, ast.Constant) and isinstance(n.value, str) and fragment in n.value:
            end = n.end_lineno or n.lineno
            if not any(fragment in lines[i - 1] for i in range(n.lineno, end + 1)):
                hits.add(n.lineno)
    return sorted(hits)


def ipw_nodes(source: str, name: str = "inner_product_weights") -> int:
    r"""The nodes of one module naming ``name``: a keyword, an attribute, an annotated-assignment target, a parameter, or a string constant."""
    count = 0
    for n in ast.walk(ast.parse(source)):
        if isinstance(n, ast.keyword) and n.arg == name:
            count += 1
        elif isinstance(n, ast.Attribute) and n.attr == name:
            count += 1
        elif isinstance(n, ast.AnnAssign) and isinstance(n.target, ast.Name) and n.target.id == name:
            count += 1
        elif isinstance(n, ast.arg) and n.arg == name:
            count += 1
        elif isinstance(n, ast.Constant) and n.value == name:
            count += 1
    return count


def _class(source: str, name: str) -> ast.ClassDef:
    found = [n for n in ast.walk(ast.parse(source)) if isinstance(n, ast.ClassDef) and n.name == name]
    _require(len(found) == 1, f"{len(found)} classes named {name} in the source, one expected")
    return found[0]


def members(cls: ast.ClassDef) -> dict[str, ast.AST]:
    r"""The methods, properties and annotated attributes defined in the body of a class, by name."""
    out: dict[str, ast.AST] = {}
    for n in cls.body:
        if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)):
            out[n.name] = n
        elif isinstance(n, ast.AnnAssign) and isinstance(n.target, ast.Name):
            out[n.target.id] = n
    return out


def is_abstract(member: ast.AST) -> bool:
    return isinstance(member, ast.FunctionDef) and any("abstractmethod" in ast.unparse(d) for d in member.decorator_list)


def reached_by_no_arm(base_source: str, sum_source: str) -> list[str]:
    r"""The concrete members of the base that BOTH arms override (so no arm reaches the base body), less the listed ``coordinates_of``."""
    base = members(_class(base_source, "FunctionSpace"))
    tensor = members(_class(base_source, "TensorSpace"))
    summed = members(_class(sum_source, "DirectSumSpace"))
    concrete = {m for m, node in base.items() if not is_abstract(node)}
    return sorted(m for m in concrete if m in tensor and m in summed and m not in LISTED_OVERRIDE)


def _names(e: ast.AST) -> set[str]:
    return (
        {n.id for n in ast.walk(e) if isinstance(n, ast.Name)}
        | {n.attr for n in ast.walk(e) if isinstance(n, ast.Attribute)}
        | {n.value for n in ast.walk(e) if isinstance(n, ast.Constant) and isinstance(n.value, str)}
    )


def door_spelling(n: ast.AST) -> str | None:
    r"""The spelling of the arm question at node ``n``, or ``None``."""
    if isinstance(n, ast.Call) and isinstance(n.func, ast.Name):
        if n.func.id in ("isinstance", "issubclass") and len(n.args) == 2 and _names(n.args[1]) & ARM_NAMES:
            return n.func.id
        if n.func.id in SUM_PREDICATES:
            return "_is_sum"
    if (
        isinstance(n, ast.Compare)
        and isinstance(n.left, ast.Call)
        and getattr(n.left.func, "id", "") == "type"
        and any(isinstance(o, (ast.Is, ast.IsNot, ast.Eq, ast.NotEq)) for o in n.ops)
        and any(_names(c) & ARM_NAMES for c in n.comparators)
    ):
        return "type-is"
    if isinstance(n, ast.MatchClass) and _names(n.cls) & ARM_NAMES:
        return "match"
    return None


def doors(source: str, rel: str) -> dict[tuple[str, str], tuple[set[str], bool]]:
    r"""``{(file, qualified function): (spellings, tagged)}``; tagged means the tag is in the function's docstring or on a comment line inside it."""
    tree = ast.parse(source)
    lines = source.splitlines()
    out: dict[tuple[str, str], tuple[set[str], bool]] = {}

    def walk(node: ast.AST, stack: list[str], fn: ast.AST | None) -> None:
        for c in ast.iter_child_nodes(node):
            if isinstance(c, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                walk(c, stack + [c.name], c if not isinstance(c, ast.ClassDef) else fn)
                continue
            spelling = door_spelling(c)
            if spelling:
                key = (rel, ".".join(stack) or "<module>")
                tagged = False
                if isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
                    doc = ast.get_docstring(fn) or ""
                    comments = "\n".join(l for l in lines[fn.lineno - 1 : fn.end_lineno] if l.strip().startswith("#"))
                    tagged = bool(TAG_RE.search(doc) or TAG_RE.search(comments))
                spellings, was = out.get(key, (set(), False))
                spellings.add(spelling)
                out[key] = (spellings, was or tagged)
            walk(c, stack, fn)

    walk(tree, [], None)
    return out


def door_sets(sources: dict[str, str]) -> tuple[set[tuple[str, str]], set[tuple[str, str]]]:
    r"""``(tagged, untagged)`` functions holding a door, over a population of sources."""
    tagged: set[tuple[str, str]] = set()
    untagged: set[tuple[str, str]] = set()
    for rel, source in sources.items():
        for key, (_, is_tagged) in doors(source, rel).items():
            (tagged if is_tagged else untagged).add(key)
    return tagged, untagged


#: The one module that defines each alias: an alias statement is exempt only in its own home, so a second ``SpaceArms: TypeAlias = ...`` elsewhere is read.
ALIAS_HOME = {"SpaceArms": "orpheus/numerics/direct_sum.py", "VarianceArms": "orpheus/numerics/factor.py"}


def _alias_lines(tree: ast.AST, rel: str) -> set[int]:
    r"""The line numbers of the alias definitions of the closed sums that module ``rel`` defines (``SpaceArms: TypeAlias = ...``, ``VarianceArms: TypeAlias = ...``)."""
    return {
        n.lineno
        for n in ast.walk(tree)
        if isinstance(n, ast.AnnAssign) and isinstance(n.target, ast.Name) and ALIAS_HOME.get(n.target.id) == rel
    }


def _is_union_node(n: ast.AST) -> bool:
    r"""Whether ``n`` spells a union: ``a | b``, ``Union[...]`` or ``Optional[...]`` (bare or attribute-qualified, as ``typing.Union``)."""
    if isinstance(n, ast.BinOp):
        return isinstance(n.op, ast.BitOr)
    if isinstance(n, ast.Subscript):
        head = n.value
        return (isinstance(head, ast.Name) and head.id in ("Union", "Optional")) or (isinstance(head, ast.Attribute) and head.attr in ("Union", "Optional"))
    return False


def _members(n: ast.AST) -> list[ast.AST]:
    r"""The direct operands of a union node: both sides of ``a | b``, the elements of ``Union[...]``, the one argument of ``Optional[...]``."""
    if isinstance(n, ast.BinOp):
        return [n.left, n.right]
    if isinstance(n, ast.Subscript):
        sl = n.slice
        return list(sl.elts) if isinstance(sl, ast.Tuple) else [sl]
    return []


def _direct_name(n: ast.AST) -> str | None:
    r"""The name of an operand that is a bare class name (``X`` or ``m.X``), and ``None`` for a parametrised one (``DirectSumSpace[TensorSpace]`` is a sum, not the union of two arms)."""
    if isinstance(n, ast.Name):
        return n.id
    if isinstance(n, ast.Attribute):
        return n.attr
    return None


def _union_pairs_in(expr: ast.AST, line: int, out: list[tuple[int, str]]) -> None:
    r"""Append ``(line, pair)`` for every union node under ``expr`` whose direct operands include both arms of one closed sum."""
    pairs = (frozenset({"TensorSpace", "DirectSumSpace"}), frozenset({"Variance", "FormlessVariance"}))
    for n in ast.walk(expr):
        if _is_union_node(n):
            names = {m for m in map(_direct_name, _members(n)) if m is not None}
            out.extend((line, " | ".join(sorted(pair))) for pair in pairs if pair <= names)


def bitor_pairs(source: str, rel: str = "") -> list[tuple[int, str]]:
    r"""``(line, pair)`` of every union of two arm names of one closed sum (``|``, ``Union[...]``, ``Optional[...]``, each also inside a quoted annotation), outside the alias statements of module ``rel``."""
    tree = ast.parse(source)
    allowed = _alias_lines(tree, rel)
    out: list[tuple[int, str]] = []
    for n in ast.walk(tree):
        if getattr(n, "lineno", None) in allowed:
            continue
        if isinstance(n, ast.Constant) and isinstance(n.value, str):
            try:
                parsed = ast.parse(n.value.strip(), mode="eval")
            except SyntaxError:
                continue
            _union_pairs_in(parsed, n.lineno, out)
        elif _is_union_node(n):
            _union_pairs_in(n, n.lineno, out)
    return sorted(set(out))


# --- the instrument, read on planted sources --------------------------------------------------------------------------------

def test_the_instrument_reads_a_planted_member_of_every_leg() -> None:
    _require(lines_with(f"x = 1  # {LEAF_TAG} leaf\ny = 2\n", LEAF_TAG) == [1], "a planted tag line is not found")
    _require(lines_with("x = 1\n", LEAF_TAG) == [], "a source with no tag reads a tag")
    planted = "f(inner_product_weights=1)\nx.inner_product_weights\ninner_product_weights: int = 0\ndef g(inner_product_weights): pass\ngetattr(x, 'inner_product_weights')\n"
    _require(ipw_nodes(planted) == 5, f"the walker reads {ipw_nodes(planted)} of 5 planted nodes (keyword, attribute, annotation, parameter, string)")
    _require(ipw_nodes("x = 1\n") == 0, "a clean source reads a node")
    split = 'raise TypeError(\n    "a dual space is not "\n    "its primal"\n)\n'
    _require(message_lines(split, "is not its primal") == [2] and lines_with(split, "is not its primal") == [], "a message split over two lines of a literal is not read as one occurrence")
    _require(message_lines('x = "metric source of its own"\n', "metric source of its own") == [1], "a one-line message is not read once")
    base = "class FunctionSpace:\n    def a(self): ...\n    def b(self): ...\n    @abstractmethod\n    def c(self): ...\n    def coordinates_of(self): ...\nclass TensorSpace:\n    def a(self): ...\n    def c(self): ...\n    def coordinates_of(self): ...\n"
    summed = "class DirectSumSpace:\n    def a(self): ...\n    def c(self): ...\n    def coordinates_of(self): ...\n"
    _require(reached_by_no_arm(base, summed) == ["a"], f"the reached-by-no-arm census reads {reached_by_no_arm(base, summed)}, [a] expected (b is reached; c is abstract; coordinates_of is listed)")
    spellings = {
        "isinstance": "def f(x):\n    return isinstance(x, DirectSumSpace)\n",
        "issubclass": "def f(x):\n    return issubclass(x, (A, TensorSpace))\n",
        "alias": "def f(x):\n    return isinstance(x, SpaceArms)\n",
        "type-is": "def f(x):\n    return type(x) is TensorSpace\n",
        "match": "def f(x):\n    match x:\n        case TensorSpace():\n            return 1\n",
        "_is_sum": "def f(x):\n    return _is_sum(x)\n",
    }
    for name, source in spellings.items():
        read = doors(source, "p.py")
        expected = "isinstance" if name == "alias" else name
        _require(set(read) == {("p.py", "f")} and read[("p.py", "f")] == ({expected}, False), f"the door spelling {name!r} reads {read}")
    _require(doors("def f(x):\n    return isinstance(x, Member)\n", "p.py") == {}, "a non-arm isinstance is read as a door")
    tag = "SCOPE-BOUNDARY" + "[guard]"
    docstring = f'def f(x):\n    """Refuses a sum.\n\n    {tag}\n    machinery: typed ends (W2)\n    """\n    if isinstance(x, DirectSumSpace):\n        raise TypeError\n'
    comment = f"def f(x):\n    # {tag}\n    if isinstance(x, DirectSumSpace):\n        raise TypeError\n"
    _require(doors(docstring, "p.py")[("p.py", "f")][1] is True, "a tag in the docstring is not read")
    _require(doors(comment, "p.py")[("p.py", "f")][1] is True, "a tag on a comment line inside the function is not read")
    _require(doors("def f(x):\n    return isinstance(x, DirectSumSpace)\n", "p.py")[("p.py", "f")][1] is False, "an untagged door reads as tagged")
    method = "class C:\n    def m(self, x):\n        return isinstance(x, TensorSpace)\n"
    _require(set(doors(method, "p.py")) == {("p.py", "C.m")}, "the key of a method does not carry its class")
    alias_ok = "SpaceArms: TypeAlias = TensorSpace | DirectSumSpace\nVarianceArms: TypeAlias = Variance | FormlessVariance\n"
    _require(bitor_pairs(alias_ok.splitlines()[0] + "\n", "orpheus/numerics/direct_sum.py") == [], "the space alias line reads as a stray union in its home")
    _require(bitor_pairs(alias_ok.splitlines()[1] + "\n", "orpheus/numerics/factor.py") == [], "the variance alias line reads as a stray union in its home")
    _require(len(bitor_pairs(alias_ok.splitlines()[0] + "\n", "orpheus/numerics/trace.py")) == 1, "a second alias outside its home is exempt")
    _require(len(bitor_pairs('def f(x: "Variance | FormlessVariance"): ...\n')) == 1, "a quoted union is not read")
    _require(len(bitor_pairs("def f(x: typing.Union[TensorSpace, DirectSumSpace]): ...\n")) == 1, "a Union[...] is not read")
    _require(len(bitor_pairs("def f(x: Union[Variance, FormlessVariance]): ...\n")) == 1, "a bare Union[...] is not read")
    _require(bitor_pairs('x: "Optional[DirectSumSpace[TensorSpace]]"\ny: DirectSumSpace[TensorSpace] | None\n') == [], "a parametrised sum reads as the union of the two arms")
    _require(len(bitor_pairs("def f(x: FormlessVariance | Variance): ...\ny: m.TensorSpace | m.DirectSumSpace\n")) == 2, "a stray union is not read in both spellings")
    _require(bitor_pairs("def f(x: Variance | None): ...\n") == [], "a union with one arm name reads as the pair")
    _require(door_sets({"a.py": docstring, "b.py": method}) == ({("a.py", "f")}, {("b.py", "C.m")}), "the door sets are not (tagged, untagged)")


def _synthetic_population(tagged: frozenset[tuple[str, str]], untagged: frozenset[tuple[str, str]], extra: str = "") -> dict[str, str]:
    r"""One source per file holding exactly one door in each pinned function (tagged where pinned tagged), so the pin's own predicate can be run on a population that satisfies it."""
    tag = "SCOPE-BOUNDARY" + "[guard]"
    files: dict[str, list[str]] = {}
    for is_tagged, keys in ((True, tagged), (False, untagged)):
        for rel, qualname in sorted(keys):
            *classes, function = qualname.split(".")
            indent = ""
            lines: list[str] = []
            for c in classes:
                lines.append(f"{indent}class {c}:")
                indent += "    "
            lines.append(f"{indent}def {function}(x):")
            if is_tagged:
                lines.append(f"{indent}    # {tag} machinery: typed ends (W2)")
            lines.append(f"{indent}    return isinstance(x, TensorSpace)")
            files.setdefault(rel, []).append("\n".join(lines))
    sources = {rel: "\n\n".join(parts) + "\n" for rel, parts in files.items()}
    if extra:
        sources["orpheus/extra.py"] = extra
    return sources


def test_the_door_pins_hold_on_a_population_that_satisfies_them_and_each_mutation_reddens_one() -> None:
    clean = _synthetic_population(TAGGED_DOORS, UNTAGGED_DOORS)
    _require(door_sets(clean) == (set(TAGGED_DOORS), set(UNTAGGED_DOORS)), "the pins do not read equal on a population built from them")
    extra = _synthetic_population(TAGGED_DOORS, UNTAGGED_DOORS, "def stray(x):\n    return isinstance(x, DirectSumSpace)\n")
    tagged, untagged = door_sets(extra)
    _require(tagged == set(TAGGED_DOORS) and untagged - UNTAGGED_DOORS == {("orpheus/extra.py", "stray")}, "a door added in a function outside the pin is not read as an extra untagged door")
    for spelling in ("type(x) is TensorSpace", "issubclass(x, SpaceArms)", "_is_sum(x)"):
        more = _synthetic_population(TAGGED_DOORS, UNTAGGED_DOORS, f"def stray(x):\n    return {spelling}\n")
        _require(("orpheus/extra.py", "stray") in door_sets(more)[1], f"the spelling {spelling!r} of the arm question is not read as a door")
    mint = ("orpheus/numerics/axis_marginal.py", "_mint")
    untagged_mint = _synthetic_population(TAGGED_DOORS - {mint}, UNTAGGED_DOORS | {mint})
    tagged, untagged = door_sets(untagged_mint)
    _require(mint not in tagged and mint in untagged, "dropping the tag of _mint does not move it from the tagged set to the untagged set")
    second = _synthetic_population(TAGGED_DOORS | {FACE_FIELD_SECOND_DOOR}, UNTAGGED_DOORS)
    _require(FACE_FIELD_SECOND_DOOR in door_sets(second)[0], "the second FaceField door, tagged, is not read in the tagged set")


# --- the legs ---------------------------------------------------------------------------------------------------------------

@pytest.mark.rests_on(HERE + "::test_the_instrument_reads_a_planted_member_of_every_leg")
def test_no_line_carries_the_leaf_tag() -> None:
    found = {rel: lines_with(s, LEAF_TAG) for rel, s in population().items() if lines_with(s, LEAF_TAG)}
    count = sum(len(v) for v in found.values())
    _require(not found, f"{count} lines in {len(found)} files carry the legacy-leaf tag: { {k: len(v) for k, v in found.items()} }")


@pytest.mark.rests_on(HERE + "::test_the_instrument_reads_a_planted_member_of_every_leg")
def test_inner_product_weights_is_spelled_nowhere() -> None:
    found = {rel: ipw_nodes(s) for rel, s in population().items() if ipw_nodes(s)}
    _require(not found, f"{sum(found.values())} nodes named inner_product_weights in {len(found)} files: {found}")


def test_the_three_space_classes_store_none_of_the_four_fields() -> None:
    from orpheus.numerics.direct_sum import DirectSumSpace
    from orpheus.numerics.space import FunctionSpace, TensorSpace

    held = {c.__name__: sorted({f.name for f in dataclasses.fields(c)} & set(FIELDS)) for c in (FunctionSpace, TensorSpace, DirectSumSpace)}
    _require(not any(held.values()), f"dataclass fields of the space classes that are among {FIELDS}: {held}")


@pytest.mark.rests_on(HERE + "::test_the_instrument_reads_a_planted_member_of_every_leg")
def test_every_concrete_member_of_the_base_is_reached_through_an_arm() -> None:
    sources = population()
    missed = reached_by_no_arm(sources["orpheus/numerics/space.py"], sources["orpheus/numerics/direct_sum.py"])
    _require(not missed, f"{len(missed)} concrete members of FunctionSpace are overridden by both arms, so no arm reaches the base body: {missed}")
    base = members(_class(sources["orpheus/numerics/space.py"], "FunctionSpace"))
    _require("__eq__" in base and "__eq__" not in members(_class(sources["orpheus/numerics/space.py"], "TensorSpace")), "the control fails: an inherited member (__eq__) is reached")


@pytest.mark.rests_on(HERE + "::test_the_instrument_reads_a_planted_member_of_every_leg")
def test_the_sum_defines_no_axis_verb_and_answers_none() -> None:
    from orpheus.numerics.direct_sum import DirectSumSpace

    sources = population()
    defined = sorted(set(members(_class(sources["orpheus/numerics/direct_sum.py"], "DirectSumSpace"))) & {*AXIS_VERBS, "_no_factors", "inner_product_weights"})
    _require(not defined, f"DirectSumSpace defines {defined}")
    answered = [v for v in (*AXIS_VERBS, "_no_factors") if hasattr(DirectSumSpace, v)]
    _require(not answered, f"DirectSumSpace answers {answered} at run time (defined or inherited)")


@pytest.mark.rests_on(HERE + "::test_the_instrument_reads_a_planted_member_of_every_leg")
def test_the_seven_dying_messages_occur_in_no_line() -> None:
    found: dict[str, int] = {}
    for fragment in MESSAGES:
        n = sum(len(message_lines(s, fragment)) for s in population().values())
        if n:
            found[fragment] = n
    _require(not found, f"{len(found)} of {len(MESSAGES)} retired message fragments occur under orpheus/ (fragment: lines): {found}")


@pytest.mark.rests_on(HERE + "::test_the_instrument_reads_a_planted_member_of_every_leg", HERE + "::test_the_door_pins_hold_on_a_population_that_satisfies_them_and_each_mutation_reddens_one")
def test_the_tagged_doors_are_pinned() -> None:
    tagged, _ = door_sets(population())
    allowed_extra = {FACE_FIELD_SECOND_DOOR} & tagged
    missing, extra = sorted(TAGGED_DOORS - tagged), sorted(tagged - TAGGED_DOORS - allowed_extra)
    _require(not missing and not extra, f"the tagged doors differ from the pinned set: missing {missing}, extra {extra} (the second FaceField door is read tagged: {bool(allowed_extra)})")


@pytest.mark.rests_on(HERE + "::test_the_instrument_reads_a_planted_member_of_every_leg", HERE + "::test_the_door_pins_hold_on_a_population_that_satisfies_them_and_each_mutation_reddens_one")
def test_the_untagged_doors_are_pinned() -> None:
    _, untagged = door_sets(population())
    missing, extra = sorted(UNTAGGED_DOORS - untagged), sorted(untagged - UNTAGGED_DOORS)
    _require(not missing and not extra, f"the untagged doors differ from the pinned set: missing {missing}, extra {extra}")


@pytest.mark.rests_on(HERE + "::test_the_instrument_reads_a_planted_member_of_every_leg")
def test_no_union_of_the_arms_outside_the_two_aliases() -> None:
    found = {rel: bitor_pairs(s, rel) for rel, s in population().items() if bitor_pairs(s, rel)}
    _require(not found, f"{sum(len(v) for v in found.values())} unions of the arms of a closed sum outside the two alias lines, in {len(found)} files: {found}")
