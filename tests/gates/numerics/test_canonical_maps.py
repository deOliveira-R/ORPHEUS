r"""The canonical maps (W2a, unit A2): the identity and the zero are placed by their neighbours, never by a space built for them.

The rows:

* G2a, G2b: ``I + A`` for ``A : V -> W`` and ``Ab + I`` for ``Ab : V -> V*`` are refused (``IncompatibleOperatorComposition``);
* G2c: ``0 + A`` is ``A``, ``I + B`` for an endomorphism builds;
* G2r: ``B + I`` holds ``id_V`` on the space object of ``B``; ``B + I == B + id_V``; ``(B + I) - id_V is B``; ``assemble(B + I)`` is ``B + 1``;
  ``I + I`` is the one-term sum ``2 I``; ``I == I``;
* G2s: the unplaced state folds over sums, products, scalars and the three arrows, so no wrapper lets ``I + A`` through;
* G2t, G2u: the zero is asymmetric: an unplaced zero in a product determines no end; in a sum it is absorbed;
* G2v: one law of placement, a row per constructor; G2w: the identity is placed by one determined space, the zero by both;
* G2e: the placed zero against ``ZeroMorphism`` on hand values; G2f: the adjoint and the dual are canonical maps;
* G2g, G2i: a field does not commute with a mixing operator and a placed field reports its space;
* G2h, G2k, G2l, G2o, G2p: ``ConstantMultiplier`` is named by nothing; the concept; the one placement datum; no space is built; the head is abstract.

Interpreter class U: every row reads alike under ``python -O`` and plain. Helpers raise.
"""
from __future__ import annotations

import ast
import inspect
import pathlib
import tomllib

import numpy as np
import pytest
from scipy import sparse

from orpheus.numerics import operator as op_mod
from orpheus.numerics.assembled_operator import MissingAssembly, SparseAssembledOperator, assemble
from orpheus.numerics.elementary_operators import DiagonalOperator
from orpheus.numerics.operator import (
    CanonicalMap,
    IdentityOperator,
    IncompatibleOperatorComposition,
    MissingAdjoint,
    OperatorProduct,
    OperatorSum,
    RieszLeg,
    ZeroMorphism,
    ZeroOperator,
    unplaced,
)
from orpheus.numerics.space import coordinate_space_of
from tests._harness.operator_spaces import field_on
from orpheus.numerics.operator import TensorProductOperator
from tests.gates.numerics._assembly_functor import Atom
from tests.gates.numerics._declared_support import declared_mod_kernel
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.factor import Kind, Variance
from orpheus.numerics.metric import DiagonalMetric

_DENSITY = Variance(Kind.FUNCTION, VarianceChart.DENSITY)
ROOT = pathlib.Path(__file__).resolve().parents[3]
V, W = coordinate_space_of((4,)), coordinate_space_of((5,))
VM = declared_mod_kernel("a2_v", (4,), Variance(Kind.FUNCTION, VarianceChart.DENSITY), form=DiagonalMetric(np.array([4.0, 0.25, 1.0, 2.0])))


def _carrier(rows: int, cols: int, domain, codomain, seed: int) -> SparseAssembledOperator:
    dense = np.random.default_rng(seed).integers(-3, 4, (rows, cols)).astype(float)
    return SparseAssembledOperator(sparse.csr_array(dense), domain=domain, codomain=codomain)


def _fixtures():
    B = _carrier(4, 4, V, V, 1)
    A = _carrier(5, 4, V, W, 2)
    return B, A, IdentityOperator(), ZeroOperator()


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def _refused(build) -> None:
    """The construction is refused by the placement law (not by the sum's own agreement law, whose message reads ``equal domains``)."""
    with pytest.raises(IncompatibleOperatorComposition, match="cannot be placed") as refusal:
        build()
    _require("equal domains" not in str(refusal.value), "the refusal is the placement's")


# ── G2a, G2b, G2c ───────────────────────────────────────────────────────


@pytest.mark.l0
def test_g2a_the_identity_beside_a_non_endomorphism_is_refused() -> None:
    _, A, I, _ = _fixtures()
    _refused(lambda: I + A)
    _refused(lambda: A + I)


@pytest.mark.l0
def test_g2b_the_identity_beside_a_map_into_the_dual_is_refused() -> None:
    Ab = RieszLeg(VM)
    _require(Ab.codomain != Ab.domain, "premise: the lowering is not an endomorphism")
    _refused(lambda: Ab + IdentityOperator())
    _refused(lambda: IdentityOperator() + Ab)


@pytest.mark.l0
def test_g2c_the_controls_the_zero_beside_a_map_and_the_identity_beside_an_endomorphism() -> None:
    B, A, I, Z = _fixtures()
    _require(Z + A is A, "0 + A is A")
    total = I + B
    _require(isinstance(total, OperatorSum) and total.domain is V and total.codomain is V, "I + B is a sum on the ends of B")


# ── G2r: the replacement ────────────────────────────────────────────────


@pytest.mark.l0
def test_g2r_a_sum_replaces_the_unplaced_identity_by_its_component_on_the_neighbours_space() -> None:
    B, _, I, _ = _fixtures()
    total = B + I
    identity_terms = [w for _, w in total.terms if isinstance(w, IdentityOperator)]
    _require(len(identity_terms) == 1, "one identity term")
    placed = identity_terms[0]
    _require(placed.domain is V and placed.codomain is V, "the term is id_V on the space object of B")
    _require(I.domain is None and I.codomain is None, "the operand itself is untouched")
    _require(total == B + I.placed_on(V, V), "B + I == B + id_V")
    _require(((B + I) - I.placed_on(V, V)) is B, "(B + I) - id_V is B")
    _require(((B + I) - I) is B, "(B + I) - I is B")


@pytest.mark.l0
def test_g2r_the_assembly_of_b_plus_i_is_b_plus_one() -> None:
    B, _, I, _ = _fixtures()
    expected = B.matrix.toarray() + np.eye(4)
    np.testing.assert_array_equal(assemble(B + I).matrix.toarray(), expected)
    np.testing.assert_array_equal(assemble(I.placed_on(V, V)).matrix.toarray(), np.eye(4))
    np.testing.assert_array_equal(assemble(ZeroOperator.between(V, W)).matrix.toarray(), np.zeros((5, 4)))


@pytest.mark.l0
def test_g2r_two_identities_collect_and_an_identity_equals_an_identity() -> None:
    I = IdentityOperator()
    twice = I + IdentityOperator()
    _require(isinstance(twice, OperatorSum) and len(twice.terms) == 1 and twice.terms[0][0] == 2.0, "I + I is the one-term sum 2 I")
    _require(twice.domain is None and twice.codomain is None, "with no placed neighbour the sum has no ends")
    _require(I == IdentityOperator(), "I == I")
    _require(I != I.placed_on(V, V), "an unplaced and a placed identity are different")
    _require(I.placed_on(V, V) == IdentityOperator().placed_on(V, V), "two identities placed on equal spaces are equal")
    _require(ZeroOperator() != IdentityOperator(), "the key reads the class")


# ── G2s: the state folds ────────────────────────────────────────────────


@pytest.mark.l0
@pytest.mark.parametrize(
    "spelling",
    [
        lambda I: I.dual(),
        lambda I: I @ I,
        lambda I: 2.5 * I,
        lambda I: (2.5 * I).H,
        lambda I: (I + I).dual(),
        lambda I: I + I,
        lambda I: I.inverse(),
    ],
    ids=["dual", "product", "scalar", "scalar-adjoint", "sum-dual", "sum", "inverse"],
)
def test_g2s_no_wrapper_lets_an_identity_beside_a_non_endomorphism_through(spelling) -> None:
    _, A, I, _ = _fixtures()
    word = spelling(I)
    _require(unplaced(word), "the spelling is unplaced")
    _refused(lambda: word + A)
    _refused(lambda: A + word)


@pytest.mark.l0
def test_g2s_the_predicate_reads_unplaced_and_placed() -> None:
    B, _, I, _ = _fixtures()
    _require(unplaced(I) and unplaced(I.dual()) and unplaced(I @ I) and unplaced(2.5 * I) and unplaced((2.5 * I).H), "unplaced")
    _require(not unplaced(I.placed_on(V, V)) and not unplaced(B + I) and not unplaced(B), "placed")
    _, A, _, _ = _fixtures()
    _require((A @ I).dual().codomain == V.dual(), "(A @ I).dual() ends on the dual of V")


# ── G2t, G2u: the zero ──────────────────────────────────────────────────


@pytest.mark.l0
def test_g2t_an_unplaced_zero_determines_only_the_end_it_sees() -> None:
    B, A, _, Z = _fixtures()
    _require((Z @ A).codomain is None and (Z @ A).domain is V, "Z @ A has its domain only")
    _require((A @ Z).domain is None and (A @ Z).codomain is W, "A @ Z has its codomain only")
    with pytest.raises(MissingAdjoint):
        (Z @ A).H
    placed = A.H @ Z @ A
    zero = [f for f in placed.factors if isinstance(f, ZeroOperator)][0]
    _require(zero.domain is W and zero.codomain is W, "with both neighbours placed the zero is placed")
    _require((Z @ A).domain is A.domain, "the domain is the neighbour's own space object")


@pytest.mark.l0
def test_g2u_the_sum_reader_keeps_an_unplaced_zero_and_mints_a_morphism_on_agreed_ends() -> None:
    B, _, I, Z = _fixtures()
    _require(type(Z - Z) is ZeroOperator and (Z - Z).domain is None, "Z - Z")
    _require(type(I + Z - I) is ZeroOperator, "I + Z - I")
    _require(isinstance(B - B, ZeroMorphism), "B - B is ZeroMorphism(V, V)")


# ── G2v, G2w: one law of placement ──────────────────────────────────────


@pytest.mark.l0
def test_g2v_a_scalar_multiple_and_a_sum_are_placed() -> None:
    B, A, I, _ = _fixtures()
    scaled = (2.5 * I) + B
    [(c, w)] = [(c, w) for c, w in scaled.terms if isinstance(w, IdentityOperator)]
    _require(c == 2.5 and w == I.placed_on(V, V), "2.5 I placed is 2.5 id_V")
    twice = (I + I) + B
    [(c2, w2)] = [(c, w) for c, w in twice.terms if isinstance(w, IdentityOperator)]
    _require(c2 == 2.0 and w2 == I.placed_on(V, V), "(I + I) + B holds 2 id_V")
    _refused(lambda: (I + I) + A)


@pytest.mark.l0
def test_g2v_a_product_is_placed_factor_by_factor() -> None:
    B, A, I, _ = _fixtures()
    [word] = [w for _, w in ((I @ I) + B).terms if isinstance(w, OperatorProduct)]
    _require(all(f == I.placed_on(V, V) for f in word.factors), "every factor of I @ I is id_V")
    _refused(lambda: (I @ I) + A)
    run = A @ I @ I
    _require(all(f.domain is V and f.codomain is V for f in run.factors[1:]), "A @ I @ I places both identities on V")
    left = I @ I @ A.H
    _require(all(f.domain is V and f.codomain is V for f in left.factors[:2]), "I @ I @ A.H places both on A.H's codomain")


@pytest.mark.l0
def test_g2v_the_dual_adjoint_and_inverse_are_placed_by_the_swapped_pair() -> None:
    B, A, I, _ = _fixtures()
    [dual_term] = [w for _, w in (I.dual() + B).terms if isinstance(w, IdentityOperator)]
    _require(dual_term.domain is V, "I.dual() + B holds id_V")
    [(c_adj, adj)] = [(c, w) for c, w in ((2.5 * I).H + B).terms if not isinstance(w, SparseAssembledOperator)]
    _require(adj == I.placed_on(V, V) and c_adj == 2.5, "(2.5 I).H + B holds 2.5 id_V (SQ42: the adjoint is linear on the canonical maps)")
    _require(((2.5 * I).H + B) == 2.5 * I.placed_on(V, V) + B, "(2.5 I).H + B is 2.5 id_V + B")
    _require((((2.5 * I).H + B) - 2.5 * I.placed_on(V, V)) is B, "the subtraction of 2.5 id_V leaves B")
    [inv] = [w for _, w in (I.inverse() + B).terms if isinstance(w, IdentityOperator)]
    _require(inv.domain is V, "I.inverse() + B holds id_V")
    _require(unplaced((I + I) + (I @ I)), "with nothing determined the word stays unplaced")


class _OneEnded(op_mod.LinearOperator):
    """A probe that declares its domain only (the tree holds no such sum operand)."""

    def __init__(self, domain) -> None:
        self._domain = domain

    @property
    def domain(self):
        return self._domain

    @property
    def codomain(self):
        return None

    def apply(self, x):
        return x


@pytest.mark.l0
def test_g2w_the_identity_is_placed_by_one_determined_space_and_the_zero_by_both() -> None:
    _, A, I, Z = _fixtures()
    one = _OneEnded(V)
    total = one + I
    [placed] = [w for _, w in total.terms if isinstance(w, IdentityOperator)]
    _require(placed == I.placed_on(V, V), "the identity is id_V")
    _require(total.domain is V and total.codomain is V, "the sum's pair reads V for both ends")
    _require(one + Z is one, "the unplaced zero is absorbed and the one-ended operand is the sum")
    _require(Z.placed_on(V, W).domain is V and Z.placed_on(V, W).codomain is W, "the zero admits two unequal spaces")
    _require(op_mod._placed(Z, V, None) is Z, "the zero with one end determined stays unplaced")


# ── G2e, G2f ────────────────────────────────────────────────────────────


@pytest.mark.l0
def test_g2e_the_placed_zero_agrees_with_zero_morphism_on_hand_values() -> None:
    placed = ZeroOperator.between(V, W)
    twin = ZeroMorphism(domain=V, codomain=W)
    _require(placed.domain is V and placed.codomain is W, "ends")
    for x in (np.ones(4), np.ones((4, 3))):
        got, want = placed.apply(x), twin.apply(x)
        _require(got.shape == want.shape == (5,) + x.shape[1:], "apply shape")
        np.testing.assert_array_equal(got, want)
    for y in (np.ones(5), np.ones((5, 2))):
        _require(placed.apply_transpose(y).shape == twin.apply_transpose(y).shape == (4,) + y.shape[1:], "apply_transpose shape")
    _require(placed.H == ZeroOperator.between(W, V) and placed.H.domain is W, ".H is the swapped placed zero")
    _require(placed.dual() == ZeroOperator.between(W.dual(), V.dual()), ".dual() is the zero on the dual ends")
    _require(ZeroOperator().apply(np.ones(4)).shape == (4,), "the unplaced zero echoes the operand")


@pytest.mark.l0
@pytest.mark.xfail(
    strict=True,
    raises=MissingAssembly,
    reason="W2b retires ZeroMorphism (SQ27, SQ46): until then B - B is the twin, which emits no assembly, while the placed zero emits the empty matrix",
)
def test_g2e_the_twin_assembles_as_the_placed_zero_does() -> None:
    B, _, _, _ = _fixtures()
    np.testing.assert_array_equal(assemble(B - B).matrix.toarray(), assemble(ZeroOperator.between(V, V)).matrix.toarray())


@pytest.mark.l0
def test_g2e_the_placement_calls_neither_the_twin_nor_a_space_builder() -> None:
    tree = ast.parse(pathlib.Path(inspect.getsourcefile(op_mod)).read_text())
    classes = {n.name: n for n in tree.body if isinstance(n, ast.ClassDef)}
    methods = [m for name in ("CanonicalMap", "ZeroOperator") for m in classes[name].body if isinstance(m, ast.FunctionDef) and m.name in ("between", "placed_on", "admits", "_determined_on")]
    _require(len(methods) == 6, f"control: the six placement methods are found, got {len(methods)}")
    forbidden = {"ZeroMorphism", "coordinate_space_of", "admit_matrix", "_along"}
    for method in methods:
        names = {n.id for n in ast.walk(method) if isinstance(n, ast.Name)} | {n.attr for n in ast.walk(method) if isinstance(n, ast.Attribute)}
        _require(not names & forbidden, f"{method.name} names {names & forbidden}")
    planted = ast.parse("def placed_on(self):\n    return coordinate_space_of((3,))\n").body[0]
    _require({n.id for n in ast.walk(planted) if isinstance(n, ast.Name)} & forbidden == {"coordinate_space_of"}, "control: a planted call is found 1 of 1")


@pytest.mark.l0
def test_g2f_the_adjoint_and_the_dual_of_a_canonical_map_are_canonical_maps() -> None:
    _, _, I, Z = _fixtures()
    _require(I.H is I and Z.H is Z, "unplaced adjoints are the map itself")
    _require(isinstance(I.dual(), IdentityOperator) and I.dual() is I, "I.dual() is an IdentityOperator")
    idv = I.placed_on(V, V)
    _require(idv.dual() == I.placed_on(V.dual(), V.dual()), "id_V.dual() is id_{V*}")
    _require(idv.H is idv, "id_V.H is id_V")
    zero = ZeroOperator.between(V, W)
    _require(isinstance(zero.H, ZeroOperator) and zero.H.domain is W and zero.H.codomain is V, "0_{V,W}.H is the placed 0_{W,V}")
    _require(zero.is_metric_free_adjoint and idv.is_metric_free_adjoint, "metric-free adjoint")


# ── G2g, G2i ────────────────────────────────────────────────────────────


@pytest.mark.l0
def test_g2g_a_field_does_not_commute_with_a_mixing_operator_and_a_constant_does() -> None:
    mix = np.array([[1.0, 2.0, 0.0], [0.0, 1.0, 3.0], [4.0, 0.0, 1.0]])
    D = DiagonalOperator(np.array([1.0, 2.0, 5.0]), shape=(3,), spans=(0,))
    I = IdentityOperator()
    x = np.array([1.0, -1.0, 2.0])
    field = np.abs(D.apply(mix @ x) - mix @ D.apply(x)).max() / np.abs(mix @ D.apply(x)).max()
    constant = np.abs(I.apply(mix @ x) - mix @ I.apply(x)).max()
    _require(field >= 1e-2, f"the field commutes ({field:.2e})")
    _require(constant <= 1e-12, f"the constant does not commute ({constant:.2e})")


@pytest.mark.l0
def test_g2i_a_placed_field_reports_its_space_and_an_interim_field_is_skipped() -> None:
    space = coordinate_space_of((3,))
    coefficient = np.array([1.0, 2.0, 3.0])
    placed = field_on(coefficient, space)
    interim = DiagonalOperator(coefficient, shape=(3,), spans=(0,))
    _require(placed.domain is space and placed.codomain is space, "a placed field reports its space")
    _require(interim.domain is None and interim.codomain is None, "an interim field has no ends")
    _require(not op_mod.contributes_no_ends(placed) and op_mod.contributes_no_ends(interim), "the product skips the interim field only")
    _require(not unplaced(interim), "an interim field is not unplaced: no neighbour places it")
    with pytest.raises(TypeError):
        DiagonalOperator(coefficient, shape=(3,), spans=(0,), space="not a space")  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        DiagonalOperator(coefficient, shape=(3,), spans=(0,), space=coordinate_space_of((4,)))
    A = _carrier(3, 3, space, space, 5)
    _require((A @ placed).domain is space and (placed @ A).codomain is space, "a placed field is a factor with ends")


# ── G2h, G2k, G2l, G2o, G2p ─────────────────────────────────────────────


def _symbol_readers(source: str) -> int:
    count = 0
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, ast.ClassDef) and node.name == "ConstantMultiplier":
            count += 1
        if isinstance(node, (ast.Name, ast.Attribute)) and (getattr(node, "id", None) == "ConstantMultiplier" or getattr(node, "attr", None) == "ConstantMultiplier"):
            count += 1
    return count


@pytest.mark.l0
def test_g2h_no_symbol_is_named_constant_multiplier() -> None:
    files = [p for top in ("orpheus", "tests", "tools") for p in (ROOT / top).rglob("*.py")]
    total = sum(_symbol_readers(p.read_text()) for p in files if p.name != "test_canonical_maps.py")
    _require(total == 0, f"ConstantMultiplier is named {total} times in code")
    _require(_symbol_readers("class ConstantMultiplier: pass\nisinstance(x, ConstantMultiplier)\nissubclass(y, m.ConstantMultiplier)\n") == 3, "control: a planted definition and two readers, 3 of 3")
    _require(not hasattr(op_mod, "ConstantMultiplier"), "the class is gone")


@pytest.mark.l0
def test_g2k_the_concept_has_one_head_two_arms_and_the_declared_twin() -> None:
    table = tomllib.loads((ROOT / "docs" / "architecture" / "concept_table.toml").read_text())
    rows = [c for c in table["concept"] if c["id"] == "canonical-map"]
    _require(len(rows) == 1, "one canonical-map row")
    roles: dict[str, str] = {}
    for line in (ROOT / "orpheus" / "numerics" / "operator.py").read_text().splitlines():
        if line.startswith("class ") and "# concept: canonical-map" in line:
            roles[line.split("(")[0].removeprefix("class ")] = line.split("role: ")[1].split(" ")[0]
    _require(roles == {"CanonicalMap": "head", "IdentityOperator": "arm", "ZeroOperator": "arm", "ZeroMorphism": "twin"}, f"roles {roles}")


@pytest.mark.l0
def test_g2l_a_canonical_map_holds_one_placement_datum_and_assigns_no_end() -> None:
    tree = ast.parse(pathlib.Path(inspect.getsourcefile(op_mod)).read_text())

    def assigns_an_end(cls: ast.ClassDef) -> bool:
        return any(
            isinstance(t, ast.Attribute) and t.attr in ("_domain", "_codomain")
            for n in ast.walk(cls) if isinstance(n, (ast.Assign, ast.AnnAssign))
            for t in (n.targets if isinstance(n, ast.Assign) else [n.target])
        )

    classes = {n.name: n for n in tree.body if isinstance(n, ast.ClassDef)}
    for name in ("CanonicalMap", "IdentityOperator", "ZeroOperator"):
        _require(not assigns_an_end(classes[name]), f"{name} assigns an end")
    planted = ast.parse("class P:\n    def __init__(self):\n        self._domain = 1\n").body[0]
    _require(assigns_an_end(planted), "control: a planted class assigning self._domain is found 1 of 1")  # type: ignore[arg-type]
    I = IdentityOperator()
    _require(I._placement is None and I.placed_on(V, V)._placement == (V, V), "one datum, None or the pair")
    _require(I.placed_on(V, V)._algebra_key() == ("IdentityOperator", (V, V)), "the key is (class, placement)")


@pytest.mark.l0
def test_g2o_placement_builds_no_space_and_refuses_what_is_not_one() -> None:
    B, _, I, _ = _fixtures()
    placed = [w for _, w in (B + I).terms if isinstance(w, IdentityOperator)][0]
    _require(placed.domain is B.domain, "the component stands on the neighbour's space object")
    with pytest.raises(TypeError):
        I.placed_on("not a space", V)  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        ZeroOperator().placed_on(V, None)  # type: ignore[arg-type]
    _refused(lambda: I.placed_on(V, W))
    minted = ("coordinate_space_of", "admit_matrix", "_along")
    calls = 0
    for path in (ROOT / "orpheus").rglob("*.py"):
        for node in ast.walk(ast.parse(path.read_text())):
            if isinstance(node, ast.Call):
                f = node.func
                name = f.id if isinstance(f, ast.Name) else f.attr if isinstance(f, ast.Attribute) else None
                calls += name in minted
    _require(calls == 5, f"the three space-minting calls number 5 in orpheus/, got {calls}")


@pytest.mark.l0
def test_g2p_the_head_is_abstract_and_the_arms_are_not() -> None:
    _require(inspect.isabstract(CanonicalMap), "CanonicalMap is abstract")
    with pytest.raises(TypeError, match="Can't instantiate abstract class"):
        CanonicalMap()  # type: ignore[abstract]
    _require(not inspect.isabstract(IdentityOperator) and not inspect.isabstract(ZeroOperator), "the arms are concrete")


@pytest.mark.l0
def test_g2q_the_sum_stores_the_agreed_pair() -> None:
    B, _, I, _ = _fixtures()
    spaceless = DiagonalOperator(np.ones(4), shape=(4,), spans=(0,))
    total = spaceless + ZeroMorphism(domain=V, codomain=W)
    _require(total.domain is V and total.codomain is W, "A + 0_{V,W} with A spaceless has the zero's ends")
    twice = IdentityOperator() + IdentityOperator()
    _require(twice.domain is None and twice.codomain is None, "I + I has None None")
    _require(isinstance(IdentityOperator() + ZeroOperator.between(V, V), IdentityOperator), "I + 0_{V,V} is id_V")


@pytest.mark.l0
def test_g2j_a_product_of_placed_factors_keeps_its_ends() -> None:
    B, A, I, _ = _fixtures()
    word = A @ I @ B
    _require(word.domain is V and word.codomain is W, "A @ I @ B on V -> W")
    with pytest.raises(IncompatibleOperatorComposition, match="OperatorProduct requires each factor's domain"):
        A @ I @ A


@pytest.mark.l0
def test_g2m_an_unplaced_map_acts_and_awaits_its_ends_where_they_are_needed() -> None:
    x = np.arange(4.0)
    I, Z = IdentityOperator(), ZeroOperator()
    _require(I.apply(x) is x and I.apply_transpose(x) is x, "an unplaced identity applies with no ends")
    np.testing.assert_array_equal(Z.apply(x), np.zeros(4))
    np.testing.assert_array_equal((I + I).apply(x), 2 * x)
    with pytest.raises(TypeError, match="IdentityOperator"):
        assemble(I)
    with pytest.raises(TypeError, match="ZeroOperator"):
        assemble(Z)
    _require(I.is_assemblable is False and I.placed_on(V, V).is_assemblable is True, "only a placed map has an extent to emit")
    _require(I.H is I and (I + I).H.domain is None, "the unplaced state adjoins")


# ── G2j on the tracked population ───────────────────────────────────────


@pytest.mark.l0
def test_g2j_the_products_of_the_tracked_population_keep_their_ends_and_the_identity_factor_is_placed() -> None:
    from tests._harness import operator_ends as H

    products = [i.op for i in H.build_population().instances if isinstance(i.op, OperatorProduct)]
    _require(len(products) == 54, f"54 OperatorProduct objects, got {len(products)}")
    holding = [p for p in products if any(isinstance(f, CanonicalMap) for f in p.factors)]
    _require(len(holding) == 2, f"two products hold a canonical map (frame.conjugate and its dual), got {len(holding)}")
    for word in holding:
        placed = [f for f in word.factors if isinstance(f, IdentityOperator)]
        _require(len(placed) == 1 and not unplaced(placed[0]), "its identity is a placed component")
        index = word.factors.index(placed[0])
        _require(placed[0].domain == word.factors[index + 1].codomain, "id_X stands on the codomain of the factor to its right")
    for product in products:
        speaking = [f for f in product.factors if not op_mod.contributes_no_ends(f)]
        _require(product.domain == getattr(speaking[-1], "domain", None) and product.codomain == getattr(speaking[0], "codomain", None), "the ends of a product are those of its speaking factors")


# ── The amend round: the adjoint is linear on the canonical maps (SQ42), placement is total (SQ43), the fold has one node set (SQ44) ──


@pytest.mark.l0
def test_g2x_the_adjoint_of_a_scalar_multiple_of_a_canonical_map_is_that_multiple_of_its_adjoint() -> None:
    _, _, I, Z = _fixtures()
    idv = I.placed_on(V, V)
    _require((2.5 * idv).H == 2.5 * idv, "(2.5 id_V).H is 2.5 id_V")
    _require((2.5 * I).H == 2.5 * I, "unplaced, (2.5 I).H is 2.5 I")
    _require((2.5 * idv + 1.5 * idv).H == 4.0 * idv, "a sum of canonical maps takes its adjoint term by term")
    zero = ZeroOperator.between(V, W)
    _require((3.0 * zero).H == ZeroOperator.between(W, V) or (3.0 * zero).H.codomain is V, "a scaled zero is the swapped zero (absorbed in a sum)")


@pytest.mark.l0
def test_g2x_the_adjoint_does_not_distribute_over_a_general_sum() -> None:
    B, _, I, _ = _fixtures()
    general = B + 2.5 * I.placed_on(V, V)
    _require(isinstance(general.H, op_mod.AdjointOperator), "a sum with a term that is no canonical map keeps the wrapper (SQ42 limit)")


@pytest.mark.l0
def test_g2x_on_a_singular_metric_the_scaled_identity_adjoint_acts_as_the_scaled_identity() -> None:
    VS = declared_mod_kernel("a2_vs", (4,), _DENSITY, form=DiagonalMetric(np.array([4.0, 0.0, 1.0, 2.0])))
    B = SparseAssembledOperator(sparse.csr_array(np.diag([1.0, 2.0, 3.0, 4.0])), domain=VS, codomain=VS)
    x = np.array([1.0, 2.0, 3.0, 4.0])
    want = 2.5 * x + B.apply(x)
    got = np.asarray(((2.5 * IdentityOperator()).H + B).apply(x))
    np.testing.assert_array_equal(got, want)
    np.testing.assert_array_equal(want, np.array([3.5, 9.0, 16.5, 26.0]))


@pytest.mark.l0
def test_g2y_a_partly_placed_word_in_a_sum_has_its_zero_placed_by_the_agreed_pair() -> None:
    _, A, _, Z = _fixtures()
    U = coordinate_space_of((6,))
    C = _carrier(6, 4, V, U, 3)
    total = Z @ A + C
    _require(total.domain is V and total.codomain is U, "Z @ A + C is a map V -> U")
    x = np.arange(1.0, 5.0)
    np.testing.assert_array_equal(total.apply(x), C.apply(x))
    [word] = [w for _, w in total.terms if isinstance(w, OperatorProduct)]
    _require(word.factors[0] == ZeroOperator.between(W, U) and word.factors[1] is A, "the zero is 0_{W,U}: placed by the sum's pair")


@pytest.mark.l0
def test_g2y_a_partly_placed_word_beside_an_operator_on_an_equal_shape_unequal_space_is_placed() -> None:
    _, A, _, Z = _fixtures()
    W2 = declared_mod_kernel("a2_w2", (5,), _DENSITY, form=DiagonalMetric(np.ones(5) * 2.0))
    _require(W2 != W, "premise: the same shape, a different space")
    C2 = _carrier(5, 4, V, W2, 3)
    total = Z @ A + C2
    _require(total.codomain is W2, "the sum is a map V -> W2")
    x = np.arange(1.0, 5.0)
    np.testing.assert_array_equal(total.apply(x), C2.apply(x))


@pytest.mark.l0
@pytest.mark.parametrize("spelling", ["dual", "adjoint"])
def test_g2y_the_dual_and_the_adjoint_place_by_the_swapped_pair(spelling) -> None:
    _, A, I, Z = _fixtures()
    total = {"dual": lambda: (Z @ I).H.dual() + A, "adjoint": lambda: (Z @ I).H + A}[spelling]()
    _require(total.domain is V and total.codomain is W, f"{spelling}: the sum is a map V -> W")
    _require(total.apply(np.ones(4)).shape == (5,), f"{spelling}: the sum applies")


@pytest.mark.l0
def test_g2z_an_identity_on_two_unequal_ends_is_refused_by_the_placement_law_in_a_sum_and_a_product() -> None:
    _, A, I, _ = _fixtures()
    _refused(lambda: (I @ I) + A)
    _refused(lambda: op_mod.composition(A, I, A))
    with pytest.raises(IncompatibleOperatorComposition, match="requires each factor's domain"):
        A @ I @ A  # left-associated: A @ I is A @ id_V, and the word then meets A under the product's own adjacency law


@pytest.mark.l0
def test_g2z_a_tensor_product_and_a_fused_atom_of_unplaced_identities_are_refused_beside_a_non_endomorphism() -> None:
    _, A, I, _ = _fixtures()
    tensor = TensorProductOperator((I, I))
    _require(unplaced(tensor), "the tensor product of unplaced identities awaits its ends")
    _refused(lambda: tensor + A)
    atom = Atom(I + I)
    _require(unplaced(atom), "a fused atom over I + I awaits its ends through its expansion")
    _refused(lambda: atom + A)
    B = _carrier(4, 4, V, V, 1)
    _refused(lambda: atom + B)  # SQ52: the placement inside an atom is not built, so even beside an endomorphism the atom is refused
    _refused(lambda: tensor + B)


@pytest.mark.l0
def test_g2z_an_unplaced_zero_inside_a_tensor_product_or_a_fused_atom_is_refused_beside_a_placed_operand() -> None:
    _, A, I, Z = _fixtures()
    _refused(lambda: TensorProductOperator((Z, Z)) + A)
    _refused(lambda: Atom(Z) + A)
    _refused(lambda: Atom(Z @ I) + A)
    _require((Atom(Z) + Atom(Z)).domain is None, "control: with no end determined nothing is refused")


@pytest.mark.l0
def test_g2z_the_inverse_node_of_the_parts_definition_has_a_witness() -> None:
    _, A, I, _ = _fixtures()
    inverse = op_mod.InverseOperator(2.0 * I)
    _require(isinstance(inverse, op_mod.InverseOperator) and unplaced(inverse), "premise: the wrapper stands over an unplaced scalar identity")
    _refused(lambda: inverse + A)


# ── W2a A5b: the placement over ``operands`` (SQ104.1, SQ105) ──────────


class _Holder(op_mod.LinearOperator):
    """A planted class that holds one operator as its part and has no placement law; its ends are stated where given."""

    def __init__(self, inner, ends=(None, None)) -> None:
        self.inner = inner
        self._ends = ends

    @property
    def operands(self):
        return (self.inner,)

    @property
    def domain(self):
        return self._ends[0]

    @property
    def codomain(self):
        return self._ends[1]

    def apply(self, x, /):
        return x


@pytest.mark.foundation
def test_g4place_a_holder_that_states_its_ends_is_kept_and_the_same_identity_in_a_sum_is_placed() -> None:
    """``(2 I) @ A`` takes its ends from ``A`` and ``0 A`` is placed by its neighbour; a planted holder that states its ends over an unplaced identity is kept as it is, while the same identity in a sum
    is placed. Red: with the parts walked and no rule for a stated end, the holder raises ``TypeError``."""
    _, A, I, Z = _fixtures()
    scaled = (2.0 * I) @ A
    _require(scaled.domain == V and scaled.codomain == W, "(2 I) @ A takes its ends from A")
    partly = (Z @ A) + A
    _require(partly.domain == V and partly.codomain == W and not unplaced(partly), "the product of the unplaced zero with A takes its codomain from its neighbour")
    holder = _Holder(I, (V, V))
    _require(not unplaced(holder) and op_mod._placed(holder, V, V) is holder, "a holder that states its ends is kept")
    total = holder + A.H @ A
    _require(any(w is holder for _, w in total.terms), "the holder is not rebuilt in a sum")
    placed = I + A.H @ A
    _require(any(isinstance(w, IdentityOperator) and w.domain == V for _, w in placed.terms), "the identity in a sum is placed on the neighbours' space")


@pytest.mark.foundation
def test_g4law_a_node_with_parts_no_ends_and_no_law_is_refused() -> None:
    """``_placed`` on a planted class that states ``operands``, states no end and has no law raises ``TypeError``, alone and as a factor of a word; the same class with its ends stated is returned as
    it is. Red: with the raise removed the planted class passes (M5-31)."""
    B, _, I, _ = _fixtures()
    bare = _Holder(I)
    with pytest.raises(TypeError, match="no placement law"):
        op_mod._placed(bare, V, V)
    with pytest.raises(TypeError, match="no placement law"):
        _ = bare @ B
    stated = _Holder(I, (V, V))
    _require(op_mod._placed(stated, V, V) is stated, "a class with stated ends is returned as it is")


@pytest.mark.foundation
def test_g4law_a_sweep_over_an_operator_with_no_ends_composes() -> None:
    """The five inverse wrappers derive their ends from their inner: over an operator that declares no ends they compose with a neighbour (the family's placement law)."""
    from orpheus.sn.operators.sweep_operator import SweepOperator

    class _Bare(op_mod.LinearOperator):
        domain = None
        codomain = None
        is_invertible = True

        def apply(self, x, /):
            return x

        def solve(self, x, /):
            return x

    B, _, _, _ = _fixtures()
    sweep = SweepOperator(_Bare())
    _require((B @ sweep).codomain == V and (sweep + B).domain == V, "a sweep over an operator with no ends composes")


def _derived_end_without_a_law(texts: dict[str, str], placed_source: str) -> list[str]:
    """The classes of ``texts`` that state ``operands`` and read one of them in ``domain`` or ``codomain``, neither themselves nor an ancestor named in an ``isinstance`` of ``_placed``."""
    classes: dict[str, tuple[ast.ClassDef, list[str]]] = {}
    for text in texts.values():
        for n in ast.walk(ast.parse(text)):
            if isinstance(n, ast.ClassDef):
                classes[n.name] = (n, [ast.unparse(b).split("[")[0].split(".")[-1] for b in n.bases])

    def mro(k):
        out = [k]
        for b in classes.get(k, (None, []))[1]:
            out += [x for x in mro(b) if x not in out]
        return out

    def self_reads(f):
        return {x.attr for x in ast.walk(f) if isinstance(x, ast.Attribute) and isinstance(x.value, ast.Name) and x.value.id == "self"}

    def expand(cls, attrs):
        methods = {f.name: f for m in reversed(mro(cls)) if m in classes for f in classes[m][0].body if isinstance(f, ast.FunctionDef)}
        seen = set()
        todo = set(attrs)
        while todo:
            a = todo.pop()
            seen.add(a)
            if a in methods:
                todo |= self_reads(methods[a]) - seen
        return seen

    placed = next(n for n in ast.walk(ast.parse(placed_source)) if isinstance(n, ast.FunctionDef) and n.name == "_placed")
    branches = {x.id for n in ast.walk(placed) if isinstance(n, ast.Call) and getattr(n.func, "id", "") == "isinstance" for x in ast.walk(n.args[1]) if isinstance(x, ast.Name)}
    offenders = []
    for cls, (node, _) in classes.items():
        own = {f.name: f for f in node.body if isinstance(f, ast.FunctionDef)}
        if "operands" not in own:
            continue
        parts = self_reads(own["operands"])
        heirs = [k for k in classes if cls in mro(k)]
        for heir in heirs:
            ends = [f for m in mro(heir) if m in classes for f in classes[m][0].body if isinstance(f, ast.FunctionDef) and f.name in ("domain", "codomain")][:2]
            derived = any(expand(heir, self_reads(f)) & expand(heir, parts) for f in ends)
            if derived and not branches & set(mro(heir)):
                offenders.append(heir)
    return sorted(set(offenders))


@pytest.mark.foundation
def test_g4law_every_class_that_derives_an_end_from_its_parts_has_a_placement_law() -> None:
    """By AST over ``orpheus/``: every class that states ``operands`` and reads one of them in ``domain`` or ``codomain`` is named, itself or by an ancestor, in a branch of ``_placed``, except
    ``FlattenedOperator`` (``operator.py`` cannot import it). Control: a planted class with a derived end and no branch is reported. Red: a branch that names ``InverseOperator`` alone (M5-32)."""
    texts = {str(p.relative_to(ROOT / "orpheus")): p.read_text() for p in sorted((ROOT / "orpheus").rglob("*.py"))}
    placed = texts["numerics/operator.py"]
    offenders = _derived_end_without_a_law(texts, placed)
    _require(offenders == ["FlattenedOperator"], f"classes that derive an end with no placement law: {offenders}")
    planted = texts | {"q.py": "class Q(LinearOperator):\n    @property\n    def operands(self):\n        return (self.inner,)\n\n    @property\n    def domain(self):\n        return self.inner.domain\n"}
    _require(_derived_end_without_a_law(planted, placed) == ["FlattenedOperator", "Q"], "the walk does not report a planted derived end")
