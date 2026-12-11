r"""G09c (rows 4, 6, 7, 8, 9, 11, 12 and 24 of 7.10): the VALUES of ``DualPairing`` against hand oracles (N09 spec 3.7).

Row 4 (ON09-U2: an integrated left factor in ``on`` pairs through the inverse form): bytewise ``(x / w) * y`` on 2000 draws per kind, the other two associations to ``1e-14`` of the sum of absolute terms, a density slot
``(w * x) * y``, and a sum with an integrated and a density leaf on the same label in both orders pairs each leaf through its own chart. Row 6: the form leg on the LEFT, ``sum((w * x) * y)``, on the
importance and on the response. Row 7: the value does not move with the representative of a quotiented index (0 of 500 draws move on each of the four (kind, chart) cells, 2000 in all). Row 6 runs 2000 draws on each of its two pairs. Row 8: the 421-group kernel bytes against the plain ``float(np.sum(x * y))``, with a control that the
reversed summation differs. Row 9 (the integral law R15n): ``DualPairing(bulk.dual().riesz(on), on).covector(L.unit)`` is ``bulk.integral``, values bytewise and space equal. Row 11: the value on a sum is the
ONE packed sum of the leaf products. Row 12: a one-summand sum pairs as its leaf. Row 25 (amendment 1, qa 4): the dense-form axis and the frame heads (dense, singular), in both charts, against a Gram typed by hand from the rule (no form of a space is read by the oracle). Row 24 (L10's clause): ``V.flat(x)`` and ``DualPairing(V, formed).covector(x)`` agree bytewise in values and differ in space.
The oracles are written from the weights typed by hand (``_pairing_probe.W``); no expected value reads a ``flat_on`` except rows 11 and 12 (value on a sum against the leaf walk, whose own oracle is row 10).

Reading at the base tip ``e03c2a741``: all red, ``ModuleNotFoundError: No module named 'orpheus.numerics.pairing'``. Exact on any host: computations against computations.
"""

from __future__ import annotations

from typing import cast

import numpy as np
import pytest

from orpheus.numerics.direct_sum import DirectSumSpace
from orpheus.numerics.space import TensorSpace
from tests.gates.numerics.w1 import _pair_probe as pp
from tests.gates.numerics.w1 import _pairing_probe as pr
from tests.gates.numerics.w1._pair_probe import D, F, I, M, fn3, trial3
from tests.gates.numerics.w1._pairing_probe import ANG, W

pytestmark = pytest.mark.foundation


def _w(shape: tuple[int, ...]) -> np.ndarray:
    return W.reshape((4,) + (1,) * (len(shape) - 1))


@pytest.mark.parametrize("kind", [M, F], ids=["measure", "function"])
@pytest.mark.verifies("spaces-pairing-value")
def test_row4_an_integrated_factor_pairs_through_the_inverse_form(kind: object) -> None:
    cls = pr.pairing_class()
    left = pp.tensor(kind, (pp.ANGULAR,), I)  # type: ignore[arg-type]
    p = cls(left, ANG)
    assert p.right.factors[0].chart is I and p.right.factors[0].kind is (F if kind is M else M), "the partner is the integrated factor of the opposite kind"
    g = np.random.default_rng(3)
    bad = [i for i in range(2000) if p(x := g.normal(size=4), y := g.normal(size=4)) != float(np.sum((x / W) * y))]
    assert not bad, f"{len(bad)} of 2000 draws differ from (x / w) * y"
    loose = []
    for _ in range(200):
        x, y = g.normal(size=4), g.normal(size=4)
        for h in (float(np.sum(x * y / W)), float(np.sum(x * (y / W)))):
            if abs(p(x, y) - h) > 1e-14 * float(np.sum(np.abs(x * y / W))) + 1e-300:
                loose.append(h)
    assert not loose, f"{len(loose)} other associations differ by more than 1e-14 of the sum of absolute terms"
    dens = cls(pp.tensor(kind, (pp.ANGULAR,), D), ANG)  # type: ignore[arg-type]
    x, y = g.normal(size=4), g.normal(size=4)
    assert dens(x, y) == float(np.sum((W * x) * y)), "a density slot reads (w * x) * y"


@pytest.mark.parametrize("which", [0, 1], ids=["integrated-then-density", "density-then-integrated"])
@pytest.mark.verifies("spaces-pairing-value")
def test_row4_a_sum_pairs_each_leaf_through_its_own_chart(which: int) -> None:
    cls, s = pr.pairing_class(), pr.mixed_sums()[which]
    p = cls(s, ANG)
    assert p.right == DirectSumSpace.of_pairs(tuple((n, c.riesz(on=ANG).dual()) for n, c in s.summands)), "the partner is the sum of the per-leaf partners"
    g = np.random.default_rng(5)
    bad = 0
    for _ in range(100):
        x, y = g.normal(size=s.shape), g.normal(size=p.right.shape)
        xs = s.unpack(x)
        hx = s.pack({n: ((xs[n] / W) if cast(TensorSpace, c).factor("angular").chart is I else (W * xs[n])).reshape(c.shape) for n, c in s.summands})
        bad += p(x, y) != float(np.sum(hx * y))
    assert bad == 0, f"{bad} of 100 draws differ from the one packed sum of the hand leaf products"


@pytest.mark.parametrize("which", ["importance", "response"])
@pytest.mark.verifies("spaces-pairing-value")
def test_row6_the_form_leg_is_on_the_left_operand(which: str) -> None:
    cls = pr.pairing_class()
    left = fn3() if which == "importance" else trial3().dual().riesz(on=ANG)
    p, g = cls(left, ANG), np.random.default_rng(7)
    bad = [i for i in range(2000) if p(x := g.normal(size=left.shape), y := g.normal(size=p.right.shape)) != float(np.sum((_w(left.shape) * x) * y))]
    assert not bad, f"{len(bad)} of 2000 draws differ from sum((w * x) * y)"


@pytest.mark.parametrize("chart", [D, I], ids=["density", "integrated"])
@pytest.mark.parametrize("which", [0, 1], ids=["function", "measure"])
@pytest.mark.verifies("spaces-pairing-value")
def test_row7_the_value_does_not_move_with_the_representative(which: int, chart: object) -> None:
    cls, left = pr.pairing_class(), pr.quotient_spaces(chart)[which]
    p, g = cls(left, frozenset({"a"})), np.random.default_rng(11)
    moved = 0
    for _ in range(500):
        x, y, d = g.normal(size=4), g.normal(size=4), g.normal()
        x2, y2 = x.copy(), y.copy()
        x2[3] += d
        y2[3] += d
        moved += (p(x, y) != p(x2, y)) + (p(x, y) != p(x, y2))
    assert moved == 0, f"the value moved on {moved} of 1000 representative changes (500 draws per kind and chart, 2000 in all)"


@pytest.mark.verifies("spaces-pairing-value")
def test_row8_the_421_group_kernel_bytes() -> None:
    cls = pr.pairing_class()
    e = pp.tensor(M, (pp.energy_axis(421),))
    p, g = cls(e.dual(), frozenset()), np.random.default_rng(20261207)
    same = differs = 0
    for _ in range(200):
        x, y = np.ones(421), g.uniform(0, 1, 421)
        a = float(np.sum(x * y))
        same += p(x, y) == a
        differs += float(np.sum((x * y)[::-1])) != a
    assert same == 200, f"{same} of 200 draws equal float(np.sum(x * y)) bytewise"
    assert differs > 0, "control: the reversed summation never differs, so the row cannot tell a summation order"


def _integral_cases() -> list[tuple[object, frozenset[str]]]:
    cs: list[tuple[object, frozenset[str]]] = [(pp.tensor(M, (pp.energy_axis(ng),)), frozenset()) for ng in (2, 4, 421)]
    cs += [(sp, frozenset(sp.formed_labels)) for sp in (trial3(), fn3(), pp.tensor(M, (pp.ANGULAR,)), pp.tensor(M, (pp.SPATIAL,)))]
    return cs


@pytest.mark.parametrize("index", range(7))
@pytest.mark.verifies("spaces-pairing-integral-law")
def test_row9_the_integral_law(index: int) -> None:
    e, on = _integral_cases()[index]
    left = e.dual().riesz(on=on)  # type: ignore[attr-defined]
    p = pr.pairing_class()(left, on)
    c = p.covector(left.unit)
    assert p.right == e
    assert c.values.tobytes() == np.asarray(e.integral.values).tobytes()  # type: ignore[attr-defined]
    assert c.space == e.integral.space  # type: ignore[attr-defined]


@pytest.mark.verifies("spaces-pairing-value")
def test_row11_the_value_on_a_sum_is_one_packed_sum() -> None:
    cls = pr.pairing_class()
    for left, on, count in ((pr.sum_of(fn3()), ANG, 100), (pr.hetero_sum(), frozenset({"spatial"}), 100)):
        p, g = cls(left, on), np.random.default_rng(13)
        bad = [i for i in range(count) if p(x := g.normal(size=left.shape), y := g.normal(size=p.right.shape)) != float(np.sum(pr.leafwise_flat_on(left, x, on).reshape(left.shape) * y))]
        assert not bad, f"{len(bad)} of {count} draws differ from the packed sum of the leaf products"


@pytest.mark.verifies("spaces-pairing-value")
def test_row11_a_per_summand_sum_would_differ() -> None:
    left = pr.sum_of(fn3())
    p, g = pr.pairing_class()(left, ANG), np.random.default_rng(17)
    packed = per_leaf = 0
    for _ in range(500):
        x, y = g.normal(size=left.shape), g.normal(size=p.right.shape)
        xs, ys, t = left.unpack(x), p.right.unpack(y), 0.0
        for n, c in left.summands:
            t += float(np.sum(pr.leafwise_flat_on(c, xs[n], ANG).reshape(c.shape) * ys[n].reshape(p.right.summand(n).shape)))
        v = p(x, y)
        packed += v == float(np.sum(pr.leafwise_flat_on(left, x, ANG).reshape(left.shape) * y))
        per_leaf += v == t
    assert packed == 500, f"the packed sum is read on {packed} of 500 draws"
    assert per_leaf < 500, "control: the per-summand sum equals the packed sum on every draw, so the row cannot tell them"


@pytest.mark.verifies("spaces-pairing-value")
def test_row12_a_one_summand_sum_pairs_as_its_leaf() -> None:
    cls, imp = pr.pairing_class(), fn3()
    one = DirectSumSpace.of_pairs((("only", imp),))
    po, pl, g = cls(one, ANG), cls(imp, ANG), np.random.default_rng(19)
    bad = [i for i in range(100) if pl(x := g.normal(size=imp.shape), y := g.normal(size=pl.right.shape)) != po(x.reshape(-1), y.reshape(-1))]
    assert not bad, f"{len(bad)} of 100 draws differ between the sum and its leaf"


@pytest.mark.verifies("spaces-pairing-value")
def test_row24_flat_and_covector_agree_in_values_and_differ_in_space() -> None:
    v = trial3().euclidean()  # a formless slot has no flat: the completion has one on every slot
    x = np.random.default_rng(2).normal(size=v.shape)
    f = v.flat(x)
    c = pr.pairing_class()(v, frozenset(v.formed_labels)).covector(x)
    assert np.asarray(f.values).tobytes() == np.asarray(c.values).tobytes()
    assert f.space == v.dual()
    assert c.space == v.riesz(on=set(v.formed_labels)), "the covector lives in left.riesz(on), the space of right.dual()"
    assert f.space != c.space


def _dense_gram() -> np.ndarray:
    """A 3 by 3 symmetric positive definite matrix typed by hand."""
    return np.array([[2.0, 0.5, -0.3], [0.5, 1.5, 0.2], [-0.3, 0.2, 1.1]])


def _dense_space(kind: object, chart: object) -> object:
    from orpheus.numerics.axis import Axis, BasisKind, Declared
    from orpheus.numerics.declaration import Coord
    from orpheus.numerics.metric import DenseMetric, Face
    from orpheus.numerics.factor import Factor, Subquotient, Variance
    from orpheus.numerics.space import TensorSpace

    axis = Axis("d", (3,), origin=Declared(BasisKind.NODAL, DenseMetric.of(DenseMetric.symmetrised(_dense_gram()), kernel=Coord(3, ()), face=Face.METRIC)))
    return TensorSpace.of_axes(Factor(axis, Variance(kind, chart), Subquotient.whole(3)))  # type: ignore[arg-type]


@pytest.mark.parametrize("chart", [D, I], ids=["density", "integrated"])
@pytest.mark.parametrize("kind", [M, F], ids=["measure", "function"])
@pytest.mark.verifies("spaces-pairing-value")
def test_row25_a_dense_form_axis_pairs_through_the_gram_and_its_inverse(kind: object, chart: object) -> None:
    """The density chart reads ``x^T G y``, the integrated one ``x^T G^{-1} y`` (the inverse form of ``DenseMetric.flipped``), with ``G`` typed here."""
    G = _dense_gram()
    left = _dense_space(kind, chart)
    p = pr.pairing_class()(left, frozenset({"d"}))
    H = G if chart is D else np.linalg.inv(G)
    g = np.random.default_rng(31)
    worst = 0.0
    for _ in range(200):
        x, y = g.normal(size=3), g.normal(size=3)
        worst = max(worst, abs(p(x, y) - float(x @ H @ y)) / float(np.abs(x) @ np.abs(H) @ np.abs(y)))
    assert worst <= 1e-13, f"the dense pairing differs from the hand Gram by {worst:.2e} (relative to the sum of absolute terms)"


FRAME_HEADS = [("GL4 L3", "gauss_legendre", 3), ("GL4 L5", "gauss_legendre", 5), ("folded(4,4) L2", "folded_product", 2), ("lebedev7 L3", "lebedev", 3)]


@pytest.mark.parametrize("view", ["head", "riesz", "dual"])
@pytest.mark.parametrize("name,rule,degree", FRAME_HEADS, ids=[h[0] for h in FRAME_HEADS])
@pytest.mark.verifies("spaces-pairing-value")
def test_row25_a_frame_head_pairs_through_the_gram_of_the_rule(name: str, rule: str, degree: int, view: str) -> None:
    """The Gram ``G = Phi^T diag(w) Phi`` is built from the rule's weights and the synthesis matrix, not from the space's form. A density chart reads ``x^T G y``; an integrated one (operands the moments of two
    angular functions, so in the range of ``G``) reads ``x^T G^+ y``. Singular Grams (L5 on four ordinates, the folded and Lebedev rules) are among the configurations. The relative tolerance is ``1e-13`` of the sum of absolute
    terms (reading at the build: worst 1.4e-15 over 100 draws on each of the twelve configurations)."""
    from orpheus.numerics.quadrature import Quadrature
    from tests.gates.numerics.test_unit_chart import _frame_head

    q = {"gauss_legendre": lambda: Quadrature.gauss_legendre(n_ordinates=4), "folded_product": lambda: Quadrature.folded_product(4, 4), "lebedev": lambda: Quadrature.lebedev(order=7)}[rule]()
    _, head, label, w, phi, _, _ = _frame_head(q, degree)
    G = phi.T @ (w[:, None] * phi)
    Gp = np.linalg.pinv(G, rcond=1e-10, hermitian=True)
    left = {"head": head, "riesz": head.riesz(), "dual": head.dual()}[view]
    integrated = left.factor(label).chart is I
    shape = head.axis(label).shape
    p = pr.pairing_class()(left, frozenset({label}))
    g = np.random.default_rng(4)
    worst = 0.0
    for _ in range(100):
        if integrated:
            x = (phi.T @ (w * g.normal(size=w.shape))).reshape(shape)
            y = (phi.T @ (w * g.normal(size=w.shape))).reshape(shape)
            H = Gp
        else:
            x, y, H = g.normal(size=shape), g.normal(size=shape), G
        worst = max(worst, abs(p(x, y) - float(x.ravel() @ H @ y.ravel())) / float(np.abs(x.ravel()) @ np.abs(H) @ np.abs(y.ravel())))
    assert worst <= 1e-13, f"{name} {view}: the pairing differs from the Gram of the rule by {worst:.2e}"
