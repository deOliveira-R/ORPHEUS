r"""G07b: ``FunctionSpace`` is closed on exactly two arms, ``TensorSpace`` and ``DirectSumSpace``, both ``@final`` (N07 spec 7.8; rulings ON07-8, R3, R5).

Six claims, one test function each, so the reading of each at any commit is its own:

(i) ``FUNCTION_SPACE_ARMS`` is found BY NAME in ``orpheus.numerics.space`` (the earlier G04c found it by ``isinstance(v, Mapping)``, which its new declared type,
``frozenset[str]``, no longer satisfies), is a ``frozenset`` and equals the two qualified names of the members of ``typing.get_args(SpaceArms)`` (the closed sum named
in ``orpheus.numerics.direct_sum``). The closure is a set of strings, with no unit tag.
(ii) a direct subclass of ``FunctionSpace``, one of ``TensorSpace`` and one of ``DirectSumSpace`` each raise a ``TypeError`` containing "FunctionSpace has exactly two arms" at class creation.
(iii) ``FunctionSpace`` is abstract (``inspect.isabstract``) and its ``__abstractmethods__`` are the 30 abstract members (the 21 of N09 named here, then the N11 five, ``riesz_refusal``, the two of SQ106 and ``kernel_on``): ``name``, ``shape``, ``identity_key``, ``has_coordinate_cone``, ``axis_index_of_coordinates``, ``unit``, ``apply_metric``, ``apply_inverse_metric``, ``member``, ``dual``, ``_make_dual``, ``negative``, ``metric_diagonal``, ``rank``, ``kernel_on``, ``kernel_basis_on``, ``riesz``, ``factor_labels``, ``integral`` (which #774 made each arm's), ``flat_on`` (which N09 declares), and the two steps of the pairing ``_admit`` and ``_pair`` (``inner_product`` is the base's own, concrete), read from the class and not by constructing it (R5, R23); the refusal of a construction,
the language's "Can't instantiate abstract class", is read by G04x (``test_base_and_legacy_fields_refuse.py``).
(iv) ``TensorSpace.__final__`` and ``DirectSumSpace.__final__`` are ``True``: the static half (pyright reads a subclass of a final arm as an error).
(v) the runtime closure of ``FunctionSpace`` over every ``orpheus`` module outside ``derivations`` equals the arms (the leg of G04c kept by its name), and no test class
subclasses a space (the census of G04c over ``tests/``, with ``DualSpace`` dropped from the names).

(vi) ``ABC.register`` spells a third arm with no subclass (``isinstance(Third(), FunctionSpace)`` becomes true). Three legs read it (R33, R34): the registry of each class of the closure, ``abc._get_dump(C)[0]`` for ``C`` the base and every class ``closure`` walks from it (the two arms), is empty
after every ``orpheus`` module is imported (the mechanism, whatever the receiver is called, wherever the class is bound, and whether the base or an arm receives it; ``abc._get_dump`` is a private CPython API, and if it
disappears the leg is replaced by a refusing ``register`` on the metaclass, which this unit does not build); no ``.register`` is read off a space class by name (call or decorator) in any file under ``orpheus/``
(an AST scan, the static half, which an aliased receiver escapes); and every class bound at the top level of a loaded ``orpheus`` module that ``issubclass`` reports under ``FunctionSpace`` has it in its ``__mro__`` (which a class
not bound at module level escapes). The registry leg is controlled on a local ABC, and by three plants (the base, ``TensorSpace`` and ``DirectSumSpace`` as the aliased receiver of an unbound class), each in its own subprocess because a registration cannot be undone.

Names that exist only after the unit (``SpaceArms``) are imported inside the test functions, so the file collects at the base tip.

Readings at the base tip ``ac3536408`` (the commit message of the gates commit holds the run): (i) red, ``ImportError`` of ``SpaceArms`` (the alias is added in
commit 2; the equality itself reads red until commit 5, where the mapping holds 2 keys and not 3); (ii) red, 3 of 3 attempts raise the old sentence "arm is not on the
FunctionSpace allow-list"; (iii) red, ``FunctionSpace()`` raises "missing 2 required positional arguments" and ``FunctionSpace("x", (3,))`` "not constructed directly";
(iv) red, ``__final__`` is absent on both arms (green from commit 2); (v) green at the base tip and after (the mapping has 3 keys and the closure 3 classes; 2 and 2 after
commit 5): a regression pin on the equality, whose teeth are the mutation below. Mutations: add a third string to the mapping in an in-memory copy (the pure predicate
reads it, the planted rows below); remove ``@final`` from ``DirectSumSpace`` in an in-memory copy (leg (iv) reads ``False``). Exact on any host: classes and raises.
"""

from __future__ import annotations

import abc
import ast
import importlib
import os
import pkgutil
import subprocess
import sys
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


def import_every_module() -> tuple[int, list[str]]:
    r"""Import every ``orpheus`` module outside ``derivations``: the count imported and the failures, each named (counted and reported, never swallowed silently)."""
    import orpheus

    imported = 0
    failed: list[str] = []
    for m in pkgutil.walk_packages(orpheus.__path__, "orpheus."):
        if m.name.startswith("orpheus.derivations"):
            continue
        imported += 1
        try:
            importlib.import_module(m.name)
        except Exception as e:  # noqa: BLE001
            failed.append(f"{m.name}: {type(e).__name__}")
    return imported, failed


def registrations(source: str) -> list[int]:
    r"""The lines of a module source that read ``.register`` off a space class, by the plain name or by an attribute, as a call or as a decorator (the attribute node, so ``@FunctionSpace.register`` is read)."""
    return [
        n.lineno
        for n in ast.walk(ast.parse(source))
        if isinstance(n, ast.Attribute)
        and n.attr == "register"
        and ((isinstance(n.value, ast.Name) and n.value.id in SPACE_NAMES) or (isinstance(n.value, ast.Attribute) and n.value.attr in SPACE_NAMES))
    ]


def virtual_subclasses(classes: Iterable[type], base: type) -> list[type]:
    r"""The classes ``issubclass`` reports under ``base`` that do not have it in their ``__mro__``: the registered, virtual subclasses."""
    return [c for c in classes if issubclass(c, base) and base not in c.__mro__]


def registered_classes(base: type) -> list[str]:
    r"""The qualified names of the classes registered on the ABC ``base``, read from its registry itself."""
    registry = abc._get_dump(base)[0]
    return sorted(qualified(ref()) for ref in registry if ref() is not None)


def registered_on_closure(root: type) -> dict[str, list[str]]:
    r"""The classes registered on ``root`` and on every class of its closure, each registry read itself, keyed by the qualified name of the class that owns it (an arm is an ABC with its own registry, and ``issubclass`` recurses into it)."""
    return {qualified(c): registered_classes(c) for c in [root, *closure(root)]}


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


#: The 30 abstract members of the base (``kernel_on`` of SQ108.1, the declared kernel a form states, beside ``kernel_basis_on``; ``has_zero`` and ``tensor_summands`` of SQ106; the 26 of N11 and ``riesz_refusal``, which W2a's unit A3 amend 2 declares so that both arms answer "does a label identification apply here" as a value; the 21 of N09, then ``sharp_on``, ``completed``, ``_make_euclidean`` (the arm's build of the memoised ``euclidean``), ``counting`` and ``functions``, which N11 declares so that both arms answer them (the sum arm is complete). The 21: the 20 of spec 6.8 less ``inner_product``, which the base spells once as ``_pair(_admit(x), _admit(y))``, and plus the two steps of the pairing that ``inner_product`` and ``norm`` share, ``_admit`` and ``_pair``; spec 6.8: 11 both arms define, 5 whose tensor body moves to ``TensorSpace``, ``riesz`` and ``factor_labels``; ``integral``, which #774 made each arm's: the product, respectively the concatenation, of the covectors of integration; and ``flat_on``, which N09 declares so that the pairing and the sum's own body can call it on a value typed ``FunctionSpace``).
ABSTRACT_MEMBERS = frozenset({
    "name", "shape", "identity_key", "has_coordinate_cone", "axis_index_of_coordinates", "unit", "apply_metric", "apply_inverse_metric",
    "member", "dual", "_make_dual", "negative", "metric_diagonal", "rank", "kernel_on", "kernel_basis_on", "riesz", "factor_labels", "integral", "flat_on",
    "_admit", "_pair", "sharp_on", "completed", "_make_euclidean", "counting", "functions", "riesz_refusal",
    # SQ106: the two questions the descent test asks a space, stated by each arm so that no reader asks which arm it holds.
    "has_zero", "tensor_summands",
})


def test_the_base_is_abstract() -> None:
    """The base is abstract with exactly the 30 members (the 21 of N09, the five of N11, the two of SQ106 and ``kernel_on`` of SQ108.1; 6.8's 18 less ``inner_product``, ``integral``, ``flat_on`` and the two steps of the pairing), read from the class and not by constructing it (the one construction call is the refusal row of G04x)."""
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
    from orpheus.numerics import space

    imported, failed = import_every_module()
    _require(not failed, f"{len(failed)} of {imported} orpheus modules did not import, so the closure is a lower bound: {failed[:4]}")
    found = {qualified(c) for c in closure(space.FunctionSpace) if c.__module__.startswith("orpheus")}
    declared = set(space.FUNCTION_SPACE_ARMS)
    _require(found == declared, f"closure of {len(found)} classes (over {imported} modules) differs from the declared {len(declared)}: {sorted(found ^ declared)}")


def test_no_test_double_subclasses_a_space() -> None:
    population = sorted((ROOT / "tests").rglob("*.py"))
    _require(len(population) > 500, f"INSTRUMENT DEAD: the census read {len(population)} test files")
    found = {str(p.relative_to(ROOT)): d for p in population if (d := doubles(p.read_text()))}
    _require(not found, f"{len(found)} of {len(population)} test files define a class that subclasses a space: {found}")


def test_the_register_instruments_read_a_planted_registration() -> None:
    """The positive controls of the two ``register`` legs, on a local ABC (a registration there changes no space): a planted call, decorator and attribute spelling are read, a clean source and a ``register`` on another receiver are not."""
    from abc import ABC

    class Base(ABC): ...

    class Plain(Base): ...

    class Stranger: ...

    Base.register(Stranger)
    _require(virtual_subclasses([Plain, Stranger, int], Base) == [Stranger], "the runtime leg does not read a registered class and only it")
    _require(registrations("FunctionSpace.register(Third)") == [1], "the scan does not read a registration call")
    _require(registrations("@TensorSpace.register\nclass T: ...") == [1], "the scan does not read a registration decorator")
    _require(registrations("m.DirectSumSpace.register(T)") == [1], "the scan does not read the attribute spelling")
    _require(registrations("Other.register(T)\nFunctionSpace.registry") == [], "the scan reads a register on another receiver or another attribute")


def test_no_space_class_is_registered_under_orpheus() -> None:
    """The static leg: 0 of the files under ``orpheus/`` read ``.register`` on a space class. First red at the tip: the scan, planted in a copy of ``orpheus/numerics/trace.py``, reads it (the control above); the tree has none."""
    population = sorted((ROOT / "orpheus").rglob("*.py"))
    _require(len(population) > 300, f"INSTRUMENT DEAD: the scan read {len(population)} files under orpheus/")
    found = {str(p.relative_to(ROOT)): lines for p in population if (lines := registrations(p.read_text()))}
    _require(not found, f"{len(found)} of {len(population)} files register a class on a space: {found}")


def test_every_subclass_by_issubclass_is_one_by_mro() -> None:
    """The runtime leg: over the classes bound at the top level of every loaded ``orpheus`` module, ``issubclass(c, FunctionSpace)`` holds only where ``FunctionSpace`` is in ``c.__mro__``, so no class is registered into the closed sum."""
    import sys

    from orpheus.numerics.space import FunctionSpace

    imported, failed = import_every_module()
    _require(not failed, f"{len(failed)} of {imported} orpheus modules did not import, so the census is a lower bound: {failed[:4]}")
    classes = {
        id(c): c
        for name, m in list(sys.modules.items())
        if name.startswith("orpheus") and m is not None
        for c in vars(m).values()
        if isinstance(c, type)
    }
    _require(len(classes) > 500, f"INSTRUMENT DEAD: the census read {len(classes)} classes")
    members = [c for c in classes.values() if issubclass(c, FunctionSpace)]
    _require(len(members) >= 3, f"INSTRUMENT DEAD: {len(members)} classes are subclasses of FunctionSpace (the base and its two arms at least)")
    virtual = virtual_subclasses(classes.values(), FunctionSpace)
    _require(not virtual, f"{len(virtual)} of {len(classes)} classes are registered under FunctionSpace with no subclassing: {[qualified(c) for c in virtual]}")


def test_the_registry_of_the_base_is_empty() -> None:
    """The registration leg that reads the mechanism: after every ``orpheus`` module is imported, the ABC registry of ``FunctionSpace`` and of every class of its closure lists no class, however the registering call was spelled."""
    from orpheus.numerics.space import FunctionSpace

    imported, failed = import_every_module()
    _require(not failed, f"{len(failed)} of {imported} orpheus modules did not import, so the registry is read too early: {failed[:4]}")
    owners = registered_on_closure(FunctionSpace)
    _require(len(owners) >= 3, f"INSTRUMENT DEAD: {len(owners)} registries read (the base and its two arms at least)")
    found = {owner: names for owner, names in owners.items() if names}
    _require(not found, f"{len(found)} of {len(owners)} registries list a class: {found}")


@pytest.mark.parametrize("receiver", ["FunctionSpace", "TensorSpace", "DirectSumSpace"])
def test_the_registry_leg_reads_an_aliased_registration(receiver: str) -> None:
    """The controls of the registry leg. In process, on a local ABC: an empty registry reads empty and a registered class is read. In a subprocess per receiver (a registration on a real space class cannot be undone, so it
    never runs in this process): an aliased receiver, the base or one of the two arms, registers a class not bound at module level, held by a name that lives until the read, so ``gc.collect()`` before the read cannot empty
    the weak registry; the name scan and the ``__mro__`` leg both miss it (the verify of the amend of commit 5, plant ``reg2``), and the registry leg over the closure reads it under the receiver's own key."""
    from abc import ABC

    class Base(ABC): ...

    class Stranger: ...

    _require(registered_classes(Base) == [], "a local ABC with no registration reads non-empty")
    Base.register(Stranger)
    _require(registered_classes(Base) == [qualified(Stranger)], "the registry leg does not read a registered class")
    code = (
        "import gc, sys; sys.path.insert(0, sys.argv[1])\n"
        "import orpheus.numerics.space as m\n"
        "import orpheus.numerics.direct_sum as d\n"
        "from tests.gates.numerics.w1.test_closed_on_two_arms import qualified, registered_on_closure, registrations\n"
        "_R = getattr(m, sys.argv[2], None) or getattr(d, sys.argv[2])\n"
        "held = type('_Third', (), {})\n"
        "_R.register(held)\n"
        "gc.collect()\n"
        "src = '_R = m.' + sys.argv[2] + '\\n_R.register(held)'\n"
        "found = {k: v for k, v in registered_on_closure(m.FunctionSpace).items() if v}\n"
        "print(found, registrations(src), qualified(_R))\n"
    )
    out = subprocess.run([sys.executable, "-O", "-c", code, str(ROOT), receiver], capture_output=True, text=True, env={**os.environ, "PYTHONPATH": str(ROOT)}, cwd=ROOT)
    _require(out.returncode == 0, f"the plant did not run: {out.stderr[-400:]}")
    owner = {"FunctionSpace": "orpheus.numerics.space.FunctionSpace", "TensorSpace": "orpheus.numerics.space.TensorSpace", "DirectSumSpace": "orpheus.numerics.direct_sum.DirectSumSpace"}[receiver]
    want = f"{{{owner!r}: ['__main__._Third']}} [] {owner}"
    _require(out.stdout.strip() == want, f"the registry leg did not read the {receiver} plant under its own key, or the name scan read it: {out.stdout.strip()!r}, wanted {want!r}")
