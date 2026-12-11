r"""N10b, the numerics half of the face-carrier gates (rows B3, B4, B5 and B6 of the specification; issue #760): the carrier of a sum is the tensor arm's ``CarrierSpec``.

The rows build toy sums over the N05 helper's tensor summands and read the text of ``orpheus/numerics/direct_sum.py``; this file imports no ``orpheus.transport`` and no ``tests.gates.cross_method`` (the face-family half of
B3 and B4 is ``tests/gates/cross_method/w1/test_face_carrier.py``). Every name that exists only after the unit (``NO_MINT``, ``composite_mint``, ``with_carrier``, ``Mint``) is read inside the row's body, so collection succeeds at the base
and each row fails with its own line.

First red at the base (every count a floor): B3 red (a sum's carrier is a ``SumCarrier``: ``with_carrier`` does not exist); B4 red (the sum drops the carrier on every derivation, ``dual(on=all) is dual()`` is False);
B5 red (``SumCarrier`` is defined, ``NO_MINT`` does not exist, ``CarrierSpec(member=None)`` is refused); B6 red (the table reads ``_is_flat`` in ``inner_product``, ``apply_metric`` and ``apply_inverse_metric``,
``is_composite_element`` in ``_blocks_of``, and the module defines ``_is_flat``, ``_on_flat``, ``_on_blocks`` and ``SumCarrier``; the run-time count of ``is_composite_element`` per call reads 2 or more).

Mutations (run in process or on a spliced text, none on disk): B3, ``_make_dual`` not swapping the carrier (the dual mints the primal class); B4, ``_settled`` returning the candidate always (``dual(on=all) is dual()`` False and ``with_summand`` landing on the dual not memoised);
``_flip`` keeping the carrier on every image (the refusal legs); B5, a ``zeros`` field re-added to the sum (the field-set leg); B6, the base's ``if _is_flat(x):`` arm spliced into ``inner_product``, ``is_composite_element`` spliced into ``_blocks_of``, one ``#``-``760`` spliced into a comment.

Host: every row is exact on any host (equality, identity, text and counts).
"""

from __future__ import annotations

import ast
import dataclasses
import re
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from tests.gates.numerics.w1 import _direct_sum_probe as dp

pytestmark = pytest.mark.foundation

ROOT = Path(__file__).resolve().parents[4]
DIRECT_SUM = ROOT / "orpheus" / "numerics" / "direct_sum.py"


def _require(cond: object, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _toy_member_classes() -> tuple[type, type]:
    from orpheus.numerics.space import Covector, Member

    class ToyPrimal(Member):
        pass

    class ToyDual(Covector):
        pass

    return ToyPrimal, ToyDual


def _toy_sums() -> list[Any]:
    """12 toy sums of 1 to 3 summands over the three tensor spaces of the N05 helper, in distinct orders and with distinct labels."""
    A, B, C = (dp.space_of(args) for args in (dp.A_ARGS, dp.B_ARGS, dp.C_ARGS))
    D = dp.direct_sum()
    picks = [(A,), (B,), (C,), (A, B), (B, A), (A, C), (C, B), (B, C), (A, B, C), (C, B, A), (B, A, C), (A, C, B)]
    return [D.of_pairs(tuple((f"s{i}", s) for i, s in enumerate(pick))) for pick in picks]


def _installed(S: Any, primal: Any, dual: Any) -> Any:
    from orpheus.numerics.space import CarrierSpec

    return S.with_carrier(CarrierSpec(member=primal, dual_member=dual))


@pytest.mark.verifies("spaces-direct-sum-carrier")
def test_the_carrier_follows_the_space() -> None:
    """B3, numerics half. ``with_carrier(CarrierSpec(member=A, dual_member=B))`` mints ``A`` from ``zero()`` and ``member`` and what ``B`` mints from ``dual().zero()`` and ``dual_zero()``, each with ``.space`` the space that minted;
    ``dual().dual() is S``; equality and the hash ignore the carrier. The labels for the verifies markers (``spaces-direct-sum-carrier``) land with the docs commit."""
    ToyPrimal, ToyDual = _toy_member_classes()
    sums = _toy_sums()
    _require(len(sums) == 12, f"the toy population holds {len(sums)} sums, expected 12")
    for S in sums:
        K = _installed(S, ToyPrimal, ToyDual)
        D = K.dual()
        _require(K == S and hash(K) == hash(S), f"{S.name}: the carrier entered the identity of the sum")
        _require(D.dual() is K, f"{S.name}: the dual of the dual is not the sum")
        for how, x in (("zero()", K.zero()), ("member", K.member(np.linspace(0.1, 1.0, K.n_coordinates)))):
            _require(type(x) is ToyPrimal and x.space is K, f"{S.name}: {how} minted {type(x).__name__} on {x.space is K}")
        for how, x in (("dual().zero()", D.zero()), ("dual_zero()", K.dual_zero()), ("dual().member", D.member(np.zeros(D.n_coordinates)))):
            _require(type(x) is ToyDual and x.space == D, f"{S.name}: {how} minted {type(x).__name__}")
        _require(K.has_zero and K.has_dual_zero and D.has_zero and D.has_dual_zero, f"{S.name}: a sum with both mints installed reports one missing")


def _images(S: Any) -> dict[str, Any]:
    """The 6 derived images of a toy sum other than itself (the 7th space is the sum): the dual, the Riesz images on the formed labels, on the first formed label, the partial dual on the first formed label,
    the sum with its first summand replaced by that summand's dual, and the Riesz image of the dual."""
    label0, s0 = S.summands[0]
    first = frozenset({sorted(s0.formed_labels)[0]})
    formed = frozenset(s0.formed_labels)

    def safe(f: Any) -> Any:
        try:
            return f()
        except ValueError:
            return None

    return {
        "dual": S.dual(),
        "riesz_formed": safe(lambda: S.riesz(on=formed)),
        "riesz_on1": safe(lambda: S.riesz(on=first)),
        "dual_on1": safe(lambda: S.dual(on=first)),
        "with_summand": safe(lambda: S.with_summand(label0, s0.dual())),
        "dual_riesz_formed": safe(lambda: S.dual().riesz(on=formed)),
    }


@pytest.mark.verifies("spaces-direct-sum-carrier")
def test_the_carrier_is_kept_on_the_space_and_its_dual_and_dropped_elsewhere() -> None:
    """B4, numerics half. The predicate is asserted PER IMAGE: a derived space mints exactly where it equals the sum or its all-slot dual, ``with_summand`` landing on the dual is the memoised dual, and on every other image ``zero()`` and
    ``member()`` raise ``RuntimeError`` naming the missing mint. Each image kind has a floor (one keeper or one refuser at least); the totals are a census in the failure message. ``dual(on=all) is dual()`` and ``riesz(on=frozenset()) is S``
    on the sum, and the same two on a tensor space (the control: one settle for both arms)."""
    ToyPrimal, ToyDual = _toy_member_classes()
    keepers: dict[str, int] = {}
    refusers: dict[str, int] = {}
    for S0 in _toy_sums():
        S = _installed(S0, ToyPrimal, ToyDual)
        _require(S.dual(on=S.factor_labels()) is S.dual(), f"{S.name}: dual(on=all) is not the memoised dual")
        _require(S.riesz(on=frozenset()) is S, f"{S.name}: riesz(on=nothing) is not the sum")
        for kind, image in _images(S).items():
            if image is None:
                continue
            keeps = image == S or image == S.dual()
            _require(image.has_zero == keeps, f"{S.name} {kind}: has_zero is {image.has_zero} where keeping is {keeps}")
            if keeps:
                keepers[kind] = keepers.get(kind, 0) + 1
                x = image.zero()
                _require(x.space is image and type(x) in (ToyPrimal, ToyDual), f"{S.name} {kind}: zero() minted {type(x).__name__}")
                if kind == "with_summand":
                    _require(image is S.dual(), f"{S.name}: with_summand landing on the dual is not the memoised dual")
                if image == S.dual():
                    _require(image is S.dual(), f"{S.name} {kind}: an image equal to the dual is not the memoised dual")
            else:
                refusers[kind] = refusers.get(kind, 0) + 1
                for door in (image.zero, lambda: image.member(np.zeros(image.n_coordinates))):
                    with pytest.raises(RuntimeError, match="zero-element factory"):
                        door()
    census = f"keepers {keepers}, refusers {refusers}"
    for kind in ("dual", "riesz_formed", "riesz_on1", "dual_on1", "with_summand", "dual_riesz_formed"):
        _require(keepers.get(kind, 0) + refusers.get(kind, 0) >= 1, f"image kind {kind} was never read ({census})")
    _require(keepers.get("dual", 0) == 12 and keepers.get("with_summand", 0) >= 1 and refusers.get("riesz_on1", 0) >= 1, f"the cells of the law are empty ({census})")
    # the tensor control
    for _, space in ((S.name, s) for S in _toy_sums() for _, s in S.summands):
        _require(space.dual(on=space.factor_labels()) is space.dual(), f"{space.name}: the tensor dual(on=all) is not the memoised dual")
        _require(space.riesz(on=frozenset()) is space, f"{space.name}: the tensor riesz(on=nothing) is not the space")


def test_the_carrier_is_one_object_on_both_arms() -> None:
    """B5. ``DirectSumSpace.carrier`` is a ``CarrierSpec`` and the ONLY carrier field; ``SumCarrier`` is neither defined nor exported; ``CarrierSpec`` admits a callable or ``None`` and refuses the rest; ``CarrierSpec(None, None)`` is
    swapped by ``dual()``; a tensor space holding a carrier whose member is ``None`` refuses ``member()`` by the one refusal both arms share (``mint_element``: "member mint"), and a tensor space accepts any callable mint (no guard reads it as a class); a sum with no mint refuses ``zero()`` and ``dual_zero()`` by the two fragments the
    coupled-operator gates pin; and the sum mints through ONE call, ``carrier.member(values=, space=)``, read by a spy that records the keyword names."""
    from orpheus.numerics import direct_sum as m
    from orpheus.numerics.space import CarrierSpec, Covector, Member, TensorSpace

    names = [f.name for f in dataclasses.fields(m.DirectSumSpace)]
    _require([n for n in names if "carrier" in n] == ["carrier"], f"the sum's carrier fields are {[n for n in names if 'carrier' in n]}")
    _require(not {"element_classes", "zeros", "dual_zeros"} & set(names), f"the sum holds a retired door: {names}")
    _require(not hasattr(m, "SumCarrier") and "SumCarrier" not in m.__all__, "SumCarrier is still defined or exported")
    _require(isinstance(m.NO_MINT, CarrierSpec) and m.NO_MINT.member is None and m.NO_MINT.dual_member is None, "NO_MINT is not CarrierSpec(None, None)")
    with pytest.raises(TypeError, match="must be a mint"):
        CarrierSpec(member=3)  # type: ignore[arg-type]

    def plain(*, values: Any, space: Any) -> Any:
        return Member(values=values, space=space)

    _require(CarrierSpec(None, None).dual() == CarrierSpec(None, None), "the empty pair is not swapped to itself")
    for a, b in ((plain, Member), (Member, plain), (plain, None)):
        _require(CarrierSpec(a, b).dual() == CarrierSpec(b, a), f"dual() of CarrierSpec({a!r}, {b!r}) is not the swapped pair")
    A = dp.space_of(dp.A_ARGS)
    with pytest.raises(RuntimeError, match="member mint"):
        TensorSpace(factors=A.factors, carrier=CarrierSpec(member=None)).member(np.zeros(A.n_coordinates))
    _require(type(TensorSpace(factors=A.factors, carrier=CarrierSpec(member=plain)).member(np.zeros(A.n_coordinates))) is Member, "a tensor space does not mint through any callable mint")
    _require(TensorSpace(factors=A.factors, carrier=CarrierSpec()).member(np.zeros(A.n_coordinates)).space.shape == A.shape, "the tensor arm lost its default pair")
    S = m.DirectSumSpace.of_pairs((("a", A),))
    _require(S.carrier == m.NO_MINT, "a sum built with no carrier does not hold NO_MINT")
    with pytest.raises(RuntimeError, match="zero-element factory"):
        S.zero()
    with pytest.raises(RuntimeError, match="DUAL zero-element factory"):
        S.dual_zero()
    calls: list[tuple[str, ...]] = []

    def recording(*, values: Any, space: Any) -> Any:
        calls.append(tuple(sorted(("values", "space"))))
        return Member(values=values, space=space)

    K = S.with_carrier(CarrierSpec(member=recording, dual_member=Covector))
    K.zero()
    K.member(np.ones(K.n_coordinates))
    _require(calls == [("space", "values")] * 2, f"the sum did not mint through the one keyword call: {calls}")


def _questions(source: str) -> dict[str, set[str]]:
    """Which function asks which question of the sum's text: the arm of a summand (``_is_sum``), the kind of an argument (``is_composite_element``), the chart door (``hasattr(., "blocks")`` and
    ``isinstance(., (ndarray, Member))``), and the retired form question (``_is_flat``). Nested functions count for their enclosing method."""
    tree = ast.parse(source)
    out: dict[str, set[str]] = {"_is_sum": set(), "is_composite_element": set(), "hasattr_blocks": set(), "isinstance_chart": set(), "_is_flat": set()}

    def read(owner: str, node: ast.AST) -> None:
        for call in ast.walk(node):
            if not isinstance(call, ast.Call):
                continue
            f = call.func
            if isinstance(f, ast.Name) and f.id in ("_is_sum", "is_composite_element", "_is_flat"):
                out[f.id].add(owner)
            elif isinstance(f, ast.Name) and f.id == "hasattr" and len(call.args) == 2 and ast.unparse(call.args[1]) in ("'blocks'", '"blocks"'):
                out["hasattr_blocks"].add(owner)
            elif isinstance(f, ast.Name) and f.id == "isinstance" and len(call.args) == 2 and {"ndarray", "Member"} <= {ast.unparse(n).split(".")[-1] for n in ast.walk(call.args[1])}:
                out["isinstance_chart"].add(owner)

    for top in tree.body:
        if isinstance(top, ast.ClassDef):
            for item in top.body:
                if isinstance(item, ast.FunctionDef):
                    read(item.name, item)
        elif isinstance(top, ast.FunctionDef):
            read(top.name, top)
    return out


def _defined(source: str) -> set[str]:
    return {n.name for n in ast.walk(ast.parse(source)) if isinstance(n, (ast.FunctionDef, ast.ClassDef))}


#: The tag token and the issue token, spelled by concatenation so that this file does not find itself.
_TAG = "ELEGANCE-DEBT" + r"\[guard\] #" + "760"
_ISSUE = "#" + "760"

_PLANTED = f'''
def _is_flat(x):
    return False

class DirectSumSpace:
    def inner_product(self, x, y):
        if _is_flat(x):
            return 0.0
    def _blocks_of(self, x, verb):
        if not is_composite_element(x):
            raise AttributeError(verb)
    def apply_metric(self, x):
        return 1  # {"ELEGANCE-DEBT[guard] #" + "760"}
'''
_CLEAN = '''
class DirectSumSpace:
    def inner_product(self, x, y):
        return 0.0
'''

_PINNED_TABLE = {
    "_is_sum": {"_block_forms", "leaf"},
    "is_composite_element": {"_cut"},
    "hasattr_blocks": {"coordinates_of"},
    "isinstance_chart": {"coordinates_of"},
    "_is_flat": set(),
}


def _scan_counts(source: str) -> tuple[int, int, int, int]:
    """(``_is_flat`` callers, callers of ``is_composite_element`` outside ``_cut``, retired definitions, tag-or-issue tokens) of a source."""
    q = _questions(source)
    retired = {"_is_flat", "_on_flat", "_on_blocks", "_assemble", "SumCarrier"}
    return (len(q["_is_flat"]), len(q["is_composite_element"] - {"_cut"}), len(retired & _defined(source)), len(re.findall(re.escape(_ISSUE), source)))


def _name_reads(source: str, name: str) -> int:
    return sum(1 for n in ast.walk(ast.parse(source)) if (isinstance(n, ast.Name) and n.id == name) or (isinstance(n, ast.Attribute) and n.attr == name))


def _tree_files(*subdirs: str) -> list[Path]:
    return [p for sub in subdirs for p in (ROOT / sub).rglob("*.py") if "__pycache__" not in p.parts]


def test_the_sum_asks_the_argument_kind_once_and_no_block_form() -> None:
    """B6. By ``ast`` over the text of ``direct_sum.py``: the table of questions equals the pinned table; no function ``_is_flat``, ``_on_flat``, ``_on_blocks`` or ``_assemble`` and no class ``SumCarrier`` is defined; no ``ast.Name`` or
    ``ast.Attribute`` named ``_is_flat`` stands anywhere under ``orpheus/`` or ``tests/``; no tag token or issue token remains under ``orpheus/``; and a RUN-TIME read: a spy on BOTH bindings of ``is_composite_element`` (the sum's and ``require_coordinates``'s, which ``flat_on`` asks) counts its calls per verb call on a typed
    element and on a bare array, exactly 1 per argument. Positive controls: a planted source with every defect reads ``(1, 1, 1, 1)`` by the four scans and a clean one ``(0, 0, 0, 0)``."""
    planted = _scan_counts(_PLANTED)
    _require(planted == (1, 1, 1, 1), f"the planted source reads {planted}, expected one of each defect")
    _require(_scan_counts(_CLEAN) == (0, 0, 0, 0), f"the clean source reads {_scan_counts(_CLEAN)}")
    _require(_name_reads(_PLANTED, "_is_flat") >= 1 and _name_reads(_CLEAN, "_is_flat") == 0, "the name scan does not tell the planted source from the clean one")

    source = DIRECT_SUM.read_text()
    found = _questions(source)
    _require(found == _PINNED_TABLE, f"the questions of direct_sum.py are {found}, pinned {_PINNED_TABLE}")
    retired = {"_is_flat", "_on_flat", "_on_blocks", "_assemble", "SumCarrier"}
    _require(not retired & _defined(source), f"direct_sum.py still defines {sorted(retired & _defined(source))}")
    stale = [str(p.relative_to(ROOT)) for p in _tree_files("orpheus", "tests") if _name_reads(p.read_text(), "_is_flat")]
    _require(not stale, f"_is_flat is still read in {stale}")
    tokens = [str(p.relative_to(ROOT)) for p in _tree_files("orpheus") if re.search(_TAG, p.read_text()) or re.search(re.escape(_ISSUE), p.read_text())]
    _require(not tokens, f"the retired tag or issue token stands in {tokens}")

    from orpheus.numerics import direct_sum as m

    S = dp.direct_sum().of_pairs((("a", dp.space_of(dp.A_ARGS)), ("b", dp.space_of(dp.B_ARGS))))
    typed, other = dp.toy_element(S, 1), dp.toy_element(S, 2)
    bare = np.linspace(0.1, 1.0, S.n_coordinates)
    seen = {"n": 0}
    from orpheus.numerics import space as space_module

    original = m.is_composite_element
    original_space = space_module.is_composite_element

    watched: list[Any] = []

    def counting(x: Any) -> bool:
        seen["n"] += any(x is w for w in watched)  # an argument of the verb under test; the summands' own asks of their operands are not the sum's
        return original(x)

    def count(call: Any) -> int:
        seen["n"] = 0
        call()
        return seen["n"]

    watched.extend([typed, other, bare])
    m.is_composite_element = counting  # both bindings of the one definition (the sum's and ``require_coordinates``'s), restored in the finally below; nothing on disk
    space_module.is_composite_element = counting
    try:
        verbs = {
            "apply_metric": lambda x: S.apply_metric(x),
            "apply_inverse_metric": lambda x: S.apply_inverse_metric(x),
            "flat_on": lambda x: S.flat_on(x, frozenset({"spatial"})),
        }
        for name, verb in verbs.items():
            if name == "flat_on":
                reads = {"bare": count(lambda: verb(bare))}
            else:
                reads = {"typed": count(lambda: verb(typed)), "bare": count(lambda: verb(bare))}
            _require(all(v == 1 for v in reads.values()), f"{name}: is_composite_element was called {reads} times (1 per argument expected)")
        completion = S.euclidean()  # the pairing and the norm are the completion's: the summands' energy slots are formless
        _require(count(lambda: completion.inner_product(typed, other)) == 2, "inner_product(typed, typed) did not ask the kind once per argument")
        _require(count(lambda: completion.inner_product(bare, bare)) == 2, "inner_product(bare, bare) did not ask the kind once per argument")
        _require(count(lambda: completion.norm(typed)) == 1, "norm(typed) did not ask the kind once (the sum cuts the argument once)")
    finally:
        m.is_composite_element = original
        space_module.is_composite_element = original_space


def test_the_pairing_is_added_in_label_order() -> None:
    """B8b (the amendment of QA 1, the order pin where CI runs). On a sum of three one-coordinate Euclidean summands whose terms are ``1.0``, ``1e16`` and ``-1e16`` the label-order loop and the reverse-order loop differ in bytes (read here, so the row is not
    vacuous: ``0.0`` against ``1.0``); the hand loop is written here in label order and ``inner_product`` of the production sum equals it in bytes. Reddens under a
    reversed summand loop."""
    from orpheus.numerics.direct_sum import DirectSumSpace
    from orpheus.numerics.space import coordinate_space_of

    S = DirectSumSpace.of_pairs(tuple((label, coordinate_space_of((1,))) for label in ("a", "b", "c")))
    x = np.ones(3)
    y = np.array([1.0, 1e16, -1e16])
    terms = [float(t) for t in x * y]
    forward = 0.0
    for t in terms:
        forward += t
    backward = 0.0
    for t in reversed(terms):
        backward += t
    _require(forward.hex() != backward.hex(), f"the fixture does not tell the two orders apart: {forward!r} against {backward!r}")
    live = S.inner_product(x, y)
    _require(live.hex() == forward.hex(), f"inner_product is {live!r}, the label-order loop reads {forward!r} (the reverse order reads {backward!r})")


def test_a_fault_inside_blocks_propagates_as_itself() -> None:
    """The kind is asked of the type (``blocks`` is declared), and the blocks are then read outside any ``try``: an ``AttributeError`` raised INSIDE the ``blocks`` property reaches the caller as itself, on the four verbs, and is not renamed into the refusal of an
    object that is not a carrier ("takes the typed element of the sum"). An object that declares no ``blocks`` still gets that refusal."""
    S = dp.direct_sum().of_pairs((("a", dp.space_of(dp.A_ARGS)), ("b", dp.space_of(dp.B_ARGS))))

    class Faulty:
        summand_labels = tuple(S.summand_labels)

        @property
        def blocks(self) -> Any:
            raise AttributeError("inner fault of blocks")

        def with_blocks(self, blocks: Any) -> Any:
            return self

    x = Faulty()
    for call in (lambda: S.apply_metric(x), lambda: S.apply_inverse_metric(x), lambda: S.inner_product(x, x), lambda: S.norm(x)):
        with pytest.raises(AttributeError, match="inner fault of blocks"):
            call()
