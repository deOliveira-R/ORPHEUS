r"""G07b: ``FunctionSpace`` is closed on exactly two arms, ``TensorSpace`` and ``DirectSumSpace``, both ``@final`` (N07 spec 7.8; rulings ON07-8, R3, R5).

Five claims, one test function each, so the reading of each at any commit is its own:

(i) ``FUNCTION_SPACE_ARMS`` is found BY NAME in ``orpheus.numerics.space`` (the earlier G04c found it by ``isinstance(v, Mapping)``, which its new declared type,
``frozenset[str]``, no longer satisfies), is a ``frozenset`` and equals the two qualified names of the members of ``typing.get_args(SpaceArms)`` (the closed sum named
in ``orpheus.numerics.direct_sum``). The closure is a set of strings, with no unit tag.
(ii) a direct subclass of ``FunctionSpace``, one of ``TensorSpace`` and one of ``DirectSumSpace`` each raise a ``TypeError`` containing "FunctionSpace has exactly two arms" at class creation.
(iii) ``FunctionSpace()`` raises the language's "Can't instantiate abstract class" ``TypeError``: no hand-written "not constructed directly" test stands behind it.
(iv) ``TensorSpace.__final__`` and ``DirectSumSpace.__final__`` are ``True``: the static half (pyright reads a subclass of a final arm as an error).
(v) the runtime closure of ``FunctionSpace`` over every ``orpheus`` module outside ``derivations`` equals the arms (the leg of G04c kept by its name), and no test class
subclasses a space (the census of G04c over ``tests/``, with ``DualSpace`` dropped from the names).

Names that exist only after the unit (``SpaceArms``) are imported inside the test functions, so the file collects at the base tip.

Readings at the base tip ``ac3536408`` (the commit message of the gates commit holds the run): (i) red, ``ImportError`` of ``SpaceArms`` (the alias is added in
commit 2; the equality itself reads red until commit 5, where the mapping holds 2 keys and not 3); (ii) red, 3 of 3 attempts raise the old sentence "arm is not on the
FunctionSpace allow-list"; (iii) red, ``FunctionSpace()`` raises "missing 2 required positional arguments" and ``FunctionSpace("x", (3,))`` "not constructed directly";
(iv) red, ``__final__`` is absent on both arms (green from commit 2); (v) green at the base tip and after (the mapping has 3 keys and the closure 3 classes; 2 and 2 after
commit 5): a regression pin on the equality, whose teeth are the mutation below. Mutations: add a third string to the mapping in an in-memory copy (the pure predicate
reads it, the planted rows below); remove ``@final`` from ``DirectSumSpace`` in an in-memory copy (leg (iv) reads ``False``). Exact on any host: classes and raises.
"""

from __future__ import annotations

import ast
import importlib
import pkgutil
import typing
from collections.abc import Iterable
from pathlib import Path

import pytest

pytestmark = pytest.mark.foundation

ROOT = Path(__file__).resolve().parents[4]
ARMS = frozenset({"orpheus.numerics.space.TensorSpace", "orpheus.numerics.direct_sum.DirectSumSpace"})
SPACE_NAMES = frozenset({"FunctionSpace", "TensorSpace", "DirectSumSpace"})


def _require(cond: object, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def qualified(cls: type) -> str:
    r"""The module-qualified name of a class, the spelling of an entry of ``FUNCTION_SPACE_ARMS``."""
    return f"{cls.__module__}.{cls.__qualname__}"


def arms_difference(declared: Iterable[str], alias: object) -> set[str]:
    r"""The symmetric difference between the declared set of arm names and the qualified names of the members of the closed sum ``alias``."""
    return set(declared) ^ {qualified(c) for c in typing.get_args(alias)}


def closure(root: type) -> list[type]:
    r"""Every subclass of ``root``, at any depth, found by walking ``__subclasses__``."""
    out: list[type] = []
    for sub in root.__subclasses__():
        out.append(sub)
        out += closure(sub)
    return out


def doubles(source: str) -> list[str]:
    r"""The classes of a module source that take a space as a base, by the plain name or by an attribute."""
    return [
        n.name
        for n in ast.walk(ast.parse(source))
        if isinstance(n, ast.ClassDef)
        and any((isinstance(b, ast.Name) and b.id in SPACE_NAMES) or (isinstance(b, ast.Attribute) and b.attr in SPACE_NAMES) for b in n.bases)
    ]


def test_the_instrument_reads_a_third_arm() -> None:
    class A: ...

    class B: ...

    class C: ...

    both = typing.Union[A, B]
    names = {qualified(A), qualified(B)}
    _require(arms_difference(names, both) == set(), "the two declared names do not equal the alias members")
    _require(arms_difference(names | {qualified(C)}, both) == {qualified(C)}, "a third declared name is not read")
    _require(arms_difference({qualified(A)}, both) == {qualified(B)}, "a missing declared name is not read")
    _require(doubles("class T(FunctionSpace): pass\nclass U(m.TensorSpace): pass") == ["T", "U"], "the census does not find planted subclasses of either spelling")
    _require(doubles("class T(Other): pass") == [], "the census finds a class with no space base")


@pytest.mark.rests_on("tests/gates/numerics/w1/test_closed_on_two_arms.py::test_the_instrument_reads_a_third_arm")
def test_the_arm_set_is_the_two_names_of_the_closed_sum() -> None:
    from orpheus.numerics import space
    from orpheus.numerics.direct_sum import SpaceArms

    _require(hasattr(space, "FUNCTION_SPACE_ARMS"), "numerics/space.py holds no FUNCTION_SPACE_ARMS")
    arms = space.FUNCTION_SPACE_ARMS
    _require(isinstance(arms, frozenset), f"FUNCTION_SPACE_ARMS is a {type(arms).__name__}, a frozenset of the two qualified names expected")
    _require(set(arms) == ARMS, f"FUNCTION_SPACE_ARMS differs from the two arms (symmetric difference {sorted(set(arms) ^ ARMS)})")
    diff = arms_difference(arms, SpaceArms)
    _require(not diff, f"FUNCTION_SPACE_ARMS and get_args(SpaceArms) differ in {sorted(diff)}")


@pytest.mark.rests_on("tests/gates/numerics/w1/test_closed_on_two_arms.py::test_the_instrument_reads_a_third_arm")
@pytest.mark.parametrize("base_name", ["FunctionSpace", "TensorSpace", "DirectSumSpace"])
def test_a_third_arm_and_a_subclass_of_an_arm_are_refused(base_name: str) -> None:
    from orpheus.numerics import direct_sum, space

    base = getattr(space, base_name, None) or getattr(direct_sum, base_name)
    with pytest.raises(TypeError, match="FunctionSpace has exactly two arms"):
        type("Stranger", (base,), {})


#: The 18 abstract members of the base (spec 6.8: 11 both arms define, 5 whose tensor body moves to ``TensorSpace``, ``riesz`` and ``factor_labels``).
ABSTRACT_MEMBERS = frozenset({
    "name", "shape", "identity_key", "has_coordinate_cone", "axis_index_of_coordinates", "unit", "apply_metric", "apply_inverse_metric",
    "member", "dual", "_make_dual", "inner_product", "negative", "metric_diagonal", "rank", "kernel_basis", "riesz", "factor_labels",
})


def test_the_base_is_abstract() -> None:
    """The base is abstract with exactly the 18 members of 6.8, read from the class and not by constructing it (the one construction call is the refusal row of G04x)."""
    import inspect

    from orpheus.numerics.space import FunctionSpace

    _require(inspect.isabstract(FunctionSpace), "FunctionSpace is not an abstract class")
    got = frozenset(FunctionSpace.__abstractmethods__)
    _require(got == ABSTRACT_MEMBERS, f"abstract members differ: missing {sorted(ABSTRACT_MEMBERS - got)}, extra {sorted(got - ABSTRACT_MEMBERS)}")


def test_both_arms_are_final() -> None:
    from orpheus.numerics.direct_sum import DirectSumSpace
    from orpheus.numerics.space import TensorSpace

    absent = [c.__name__ for c in (TensorSpace, DirectSumSpace) if getattr(c, "__final__", False) is not True]
    _require(not absent, f"{len(absent)} of 2 arms are not marked final (__final__ is not True): {absent}")


@pytest.mark.rests_on("tests/gates/numerics/w1/test_closed_on_two_arms.py::test_the_instrument_reads_a_third_arm")
def test_allow_list_equals_the_runtime_closure() -> None:
    import orpheus
    from orpheus.numerics import space

    imported = 0
    failed: list[str] = []
    for m in pkgutil.walk_packages(orpheus.__path__, "orpheus."):
        if m.name.startswith("orpheus.derivations"):
            continue
        imported += 1
        try:
            importlib.import_module(m.name)
        except Exception as e:  # noqa: BLE001  (counted and reported, never swallowed silently)
            failed.append(f"{m.name}: {type(e).__name__}")
    _require(not failed, f"{len(failed)} of {imported} orpheus modules did not import, so the closure is a lower bound: {failed[:4]}")
    found = {qualified(c) for c in closure(space.FunctionSpace) if c.__module__.startswith("orpheus")}
    declared = set(space.FUNCTION_SPACE_ARMS)
    _require(found == declared, f"closure of {len(found)} classes (over {imported} modules) differs from the declared {len(declared)}: {sorted(found ^ declared)}")


def test_no_test_double_subclasses_a_space() -> None:
    population = sorted((ROOT / "tests").rglob("*.py"))
    _require(len(population) > 500, f"INSTRUMENT DEAD: the census read {len(population)} test files")
    found = {str(p.relative_to(ROOT)): d for p in population if (d := doubles(p.read_text()))}
    _require(not found, f"{len(found)} of {len(population)} test files define a class that subclasses a space: {found}")
