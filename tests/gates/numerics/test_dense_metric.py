r"""The dense-metric family's own laws (campaign 1, P7 — group A of the
battery of record, ``scratch/p7_verification_plan.md`` §2).

L0 software invariants of a numerics primitive with no theory-page
``:label:`` — ``foundation``-marked, no ``verifies()`` markers.

⭐ The references are **hand-derived arithmetic in exact binary fractions**
(halves and quarters), so the value gates use ``==`` / ``array_equal``, not
tolerances. This is the ⛔⛔-mandated *independent* pin: reciprocity cannot
adjudicate a metric (``A† ≡ G⁻¹AᵀG`` is an identity for EVERY invertible
``G``), so the metric's correctness evidence is literals with no ORPHEUS
solver, frame, or quadrature in the chain (plus the wrong-metric
discriminator in ``test_frame.py``, which lands with the S3 dressing).
"""

from __future__ import annotations

import numpy as np
import pytest

from orpheus.numerics.basis.legendre_basis import LegendreBasis
from orpheus.numerics.frame import GalerkinFrame
from orpheus.geometry.manifold import SPHERE
from orpheus.numerics.measure import DiscreteMeasure
from orpheus.numerics.metric import (
    _DENSE_METRIC_SYMMETRY_RTOL,
    DenseMetric, MetricSide,
    DiagonalMetric,
)
from orpheus.numerics.frame import FRAME_GRAM_RANK_RTOL, frame_gram_kernel
from orpheus.numerics.quadrature.directional import Quadrature
from tests.gates._dense import declared_kernel
from orpheus.numerics.space import FunctionSpace
from orpheus.geometry.symmetry import SubgroupOfO3
from orpheus.numerics import frame_faces
from orpheus.numerics.factor import Kind, Variance
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.space import TensorSpace
from orpheus.numerics.declaration import Coord
from tests.gates.numerics._declared_support import declared_mod_kernel

pytestmark = pytest.mark.foundation


def _require(condition: bool, message: str) -> None:
    """A ``-O``-firing assertion (NOT a bare ``assert``)."""
    if not condition:
        pytest.fail(message)


def _equispaced_legendre_gram(*, L: int, n: int = 8) -> np.ndarray:
    r"""The Legendre Gram of an equispaced-equal-weight 1-D rule.

    ⭐ The only dense-AND-full-rank Legendre Gram that exists, by the
    dead-slot theorem (`[M]` 12 of 12 rows: a ``GL_n`` rule's Legendre Gram
    is diagonal-and-exact for ``L <= n-1`` and has a structurally zero
    ``(n, n)`` entry — ``P_n`` vanishes at its own roots), so a Gauss rule
    cannot supply one. `[M]` ``n = 8, L = 4``: rank 5/5, offdiag ``2.222e-01``.
    """
    mu = np.linspace(-1.0, 1.0, n + 2)[1:-1]
    weights = np.full(mu.size, 2.0 / mu.size)
    measure = DiscreteMeasure(
        nodes=mu, weights=weights, support=SPHERE.quotient(SubgroupOfO3.O2("x"))
    )
    return GalerkinFrame(LegendreBasis(L=L), measure).discrete_gram


#: Exact-binary-fraction fixture: every entry a multiple of 1/4, so G@x and
#: yᵀGx are exact in IEEE double and the gates below may use ``==``.
_G_LITERAL = np.array(
    [
        [2.0, 0.5, 0.0],
        [0.5, 1.0, 0.25],
        [0.0, 0.25, 4.0],
    ]
)
_X = np.array([1.0, 2.0, 3.0])
_Y = np.array([0.5, -1.0, 2.0])


class TestDenseMetricLaws:
    def test_dense_metric_pairing_matches_hand_derived_literals(self):
        """A1 — G@x and ⟨x,y⟩ against hand-derived exact literals.

        By hand: G@x = (2+1+0, 1/2+2+3/4, 0+1/2+12) = (3, 13/4, 25/2) and
        yᵀGx = 3/2 − 13/4 + 25 = 93/4 = 23.25 — all exact binary fractions,
        so the comparison is ``==``, not a tolerance.
        """
        metric = DenseMetric.of(_G_LITERAL, kernel=Coord(3, ()), side=MetricSide.METRIC)
        _require(
            bool(np.array_equal(metric.apply(_X), [3.0, 3.25, 12.5])),
            f"G@x != hand literal: {metric.apply(_X)!r}",
        )
        space = TensorSpace.declared("dense3", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY), form=metric)
        got = space.inner_product(_X, _Y)
        _require(
            got == 23.25,
            f"<x,y> = {got!r} != the hand-derived 23.25",
        )

    def test_dense_metric_matrix_and_pairing_are_symmetric(self):
        r"""A2 — the INSTALLED matrix is symmetric up to its own spelling's DERIVED rounding, element by element.

        A form that states ``G_sym`` at ``GRAM`` derives the exact-count inverse of ``G_sym`` (a hermitian
        SVD recombination, the spelling numpy's hermitian ``pinv`` shares), which is
        :math:`M = U\,\mathrm{diag}(s_k t_k)\,U^{\mathsf T}` from ONE
        eigendecomposition :math:`G_{\rm sym} = U \Lambda U^{\mathsf T}`
        (``t_k = fl(1/|λ_k|)`` on the kept modes, zero on the declared kernel,
        ``s_k = sign λ_k`` exact). Each element is a sum of ``K`` terms
        :math:`U_{ik} s_k t_k U_{jk}`, two roundings per term, in any
        association, so both :math:`M_{ij}` and :math:`M_{ji}` lie within
        :math:`\gamma_{K+1} A_{ij}` of ONE exact value symmetric in
        :math:`(i, j)`, with :math:`A_{ij} = \sum_k |U_{ik}|\,t_k\,|U_{jk}|`
        (Higham, *Accuracy and Stability*, Lemma 3.1 and eq. (4.4); an FMA
        only removes roundings). Hence, a theorem:
        :math:`|M_{ij} - M_{ji}| \le 2\gamma_{K+1} A_{ij}`, evaluated here in
        exact rationals from the same eigendecomposition.

        The bound is per element, and that is what makes the gate loaded. The
        honest spelling's asymmetry is a product-rounding effect, so it is
        small wherever :math:`A_{ij}` is small (the entries the Gram's own
        symmetry nearly zeroes). The NAIVE spelling this gate exists to catch
        (``pinv`` without ``hermitian=True``: an SVD whose two singular-vector
        sets are computed separately) carries a backward-error asymmetry of
        size :math:`u\,\kappa\,\|M\|` everywhere, uncorrelated with
        :math:`A_{ij}`. The witness leg asserts that separation on every Gram,
        two production ones and a constructed one with
        :math:`\kappa = 10^4` (chosen so the naive spelling's asymmetry is a
        MAGNITUDE effect too, while staying under the type's own
        ``_DENSE_METRIC_SYMMETRY_RTOL`` refusal, which would otherwise catch
        it first).

        ⛔ **Re-posed 2026-10 (platform drift).** The previous witness was a
        GLOBAL threshold, ``max|M - Mᵀ| > 2e-15`` for the naive spelling on
        the ``level_symmetric(4)`` L=3 Gram: a reading 1.8 times its floor,
        which fell to ``3.7e-16`` when the spherical-harmonic ``m = 0``
        column moved to Bonnet's recurrence. The installed-matrix leg was the
        hand-picked ``max|M - Mᵀ| <= 1e-15``.
        (History before that: re-keyed 2026-09-02, #429, off
        ``gauss_legendre(8)``'s L=2 Gram, which the ERR-080 repair made
        diagonal.)
        """
        from fractions import Fraction

        from tests._harness.float_bounds import gamma

        def honest_asymmetry_bound(gram: np.ndarray) -> np.ndarray:
            g_sym = (gram + gram.T) / 2.0
            lam, u = np.linalg.eigh(g_sym)
            mag = np.abs(lam)
            retained = mag > FRAME_GRAM_RANK_RTOL * mag.max()
            t = np.zeros_like(mag)
            t[retained] = 1.0 / mag[retained]
            k = mag.size
            uf = [[Fraction(float(abs(u[i, m]))) for m in range(k)] for i in range(k)]
            tf = [Fraction(float(v)) for v in t]
            two_gamma = 2 * gamma(k + 1)
            return np.array(
                [
                    [two_gamma * sum(uf[i][m] * tf[m] * uf[j][m] for m in range(k)) for j in range(k)]
                    for i in range(k)
                ],
                dtype=object,
            )

        def constructed_gram(k: int, kappa: float) -> np.ndarray:
            q, _ = np.linalg.qr(np.random.default_rng(7).standard_normal((k, k)))
            g = (q * np.geomspace(1.0, 1.0 / kappa, k)) @ q.T
            return (g + g.T) / 2.0

        def asymmetry(m: np.ndarray) -> np.ndarray:
            f = np.vectorize(lambda v: Fraction(float(v)), otypes=[object])
            return np.abs(f(m) - f(m.T))

        for label, gram in (
            ("equispaced(8)-L4", _equispaced_legendre_gram(L=4)),
            ("LS4-L3", np.asarray(frame_faces.angular_frame(Quadrature.level_symmetric(4), 3).discrete_gram)),
            ("constructed-kappa1e4", constructed_gram(8, 1e4)),
        ):
            bound = honest_asymmetry_bound(gram)
            metric = DenseMetric.of(DenseMetric.symmetrised(gram), kernel=frame_gram_kernel(gram), side=MetricSide.GRAM)
            outside = asymmetry(metric.matrix) > bound
            if np.any(outside):
                i, j = np.argwhere(outside)[0]
                pytest.fail(
                    f"{label}: installed |M[{i},{j}] - M[{j},{i}]| exceeds the derived "
                    f"2·gamma_(K+1)·A_ij = {float(bound[i, j]):.3e} — the installed matrix "
                    f"is not the hermitian pseudo-inverse's spelling"
                )

            # …and the NAIVE spelling this gate exists to catch violates the
            # same per-element bound (vv-principles #19: only the
            # wrong-spelling reading tells you the gate is loaded).
            symmetric = (gram + gram.T) / 2.0
            naive = np.linalg.pinv(symmetric, rcond=FRAME_GRAM_RANK_RTOL)
            _require(
                bool(np.any(asymmetry(naive) > 10 * bound)),
                f"{label}: the naive pinv spelling sits inside 10x the derived bound "
                f"everywhere — this gate cannot red on it, so it is not a witness",
            )

            rng = np.random.default_rng(20260830)
            x = rng.standard_normal(metric.dim)
            y = rng.standard_normal(metric.dim)
            space = declared_mod_kernel(f"parseval_{label}", (metric.dim,), Variance(Kind.FUNCTION, VarianceChart.DENSITY), form=metric)
            _require(
                space.inner_product(x, y)
                == pytest.approx(space.inner_product(y, x), rel=1e-14),
                f"{label}: pairing is not symmetric",
            )

    def test_dense_metric_refuses_an_asymmetric_matrix(self):
        """A3 — the symmetry guard's negative leg (an asymmetric form is
        not an inner product; the producer symmetrizes, the type refuses).
        The threshold quoted is the type's own
        (``_DENSE_METRIC_SYMMETRY_RTOL``, vv-principles #16)."""
        _require(
            _DENSE_METRIC_SYMMETRY_RTOL == 1e-12,
            "the gate's docstring quotes a stale threshold",
        )
        with pytest.raises(ValueError, match="requires a symmetric matrix"):
            DenseMetric.of(np.array([[1.0, 2.0], [0.0, 1.0]]), kernel=Coord(2, ()), side=MetricSide.METRIC)

    def test_dense_metric_refuses_a_matrix_that_does_not_span_the_space_shape(self):
        """A4 — the admission check at space construction: a (3,3) matrix
        cannot serve a (4,)-shaped space (modelled on the axes' own shape
        refusal, so the vocabulary stays greppable)."""
        with pytest.raises(ValueError, match="cannot serve a space"):
            TensorSpace.declared("wrong", (4,), Variance(Kind.FUNCTION, VarianceChart.DENSITY), form=DenseMetric.of(_G_LITERAL, kernel=Coord(3, ()), side=MetricSide.METRIC))

    def test_dense_inverse_metric_is_the_range_projector_not_the_identity(self):
        """A5 — the Moore–Penrose doctrine, hand-derived and exact.

        ``S = [[1,1,0],[1,1,0],[0,0,2]]`` has rank 2; ``S⁺S`` is the
        range projector ``[[.5,.5,0],[.5,.5,0],[0,0,1]]``. ON range the
        round trip is the identity; OFF range (the kernel direction
        ``(1,−1,0)``) it annihilates — ``max|Px − x| = 1`` exactly. The
        off-range leg is what makes the on-range leg informative
        (vv-principles #19): the separation is ~4.5e15×.
        """
        rank2 = np.array([[1.0, 1.0, 0.0], [1.0, 1.0, 0.0], [0.0, 0.0, 2.0]])
        s = DenseMetric.of(rank2, kernel=declared_kernel(rank2, 1), side=MetricSide.METRIC)
        on_range = np.array([1.0, 1.0, 0.0])
        off_range = np.array([1.0, -1.0, 0.0])
        round_on = s.apply_inverse(s.apply(on_range))
        round_off = s.apply_inverse(s.apply(off_range))
        _require(
            float(np.max(np.abs(round_on - on_range))) <= 1e-15,
            f"on-range round trip broke: {round_on!r}",
        )
        _require(
            float(np.max(np.abs(round_off - off_range)))
            == pytest.approx(1.0, abs=1e-15),
            f"off-range component was not annihilated: {round_off!r}",
        )

    def test_dense_metric_of_a_diagonal_matrix_reduces_to_the_hadamard_apply(self):
        """A6 — ``DenseMetric.of(diag(w)).apply`` equals the Hadamard apply
        bit-for-bit. [M] seed sweep at design time: 0 of 2000 draws differ
        at n = 3 / 15 / 225 — ``array_equal`` is a property of the
        arithmetic (a matmul row with one nonzero is that one product),
        not of a lucky draw."""
        rng = np.random.default_rng(7)
        for n in (3, 15, 225):
            w = rng.standard_normal(n) ** 2 + 0.1
            x = rng.standard_normal(n)
            dense = DenseMetric.of(np.diag(w), kernel=Coord(n, ()), side=MetricSide.METRIC).apply(x)
            hadamard = DiagonalMetric(w).apply(x)
            _require(
                bool(np.array_equal(dense, hadamard)),
                f"n={n}: diag-matrix apply differs from Hadamard",
            )

    def test_dense_metric_of_a_diagonal_matrix_reduces_to_the_hadamard_pairing(self):
        """A7 — the same reduction on the PAIRING face, at rtol=1e-12 and
        deliberately NOT ``array_equal``: [M] the two reduction trees
        differ on 60–70 % of draws at n=15 (the design scan's draw read
        1360 of 2000), worst per-seed deviation banded 46–16384 ULP /
        rel 9.2e-15–2.1e-12 over 40 seeds (archivist census) — a nulp
        pin taken from one green draw would be seed-fragile. This is
        also why the space's pairing is spelled
        ``sum(metric.apply(x) * y)`` and never densified (arm M13; the
        bit-exact witness is TestPairingSpelling below)."""
        rng = np.random.default_rng(11)
        for n in (3, 15, 225):
            w = rng.standard_normal(n) ** 2 + 0.1
            x = rng.standard_normal(n)
            y = rng.standard_normal(n)
            dense = TensorSpace.declared(f"d{n}", (n,), Variance(Kind.FUNCTION, VarianceChart.DENSITY), form=DenseMetric.of(np.diag(w), kernel=Coord(n, ()), side=MetricSide.METRIC)).inner_product(x, y)
            hadamard = TensorSpace.declared(f"h{n}", (n,), Variance(Kind.FUNCTION, VarianceChart.DENSITY), form=DiagonalMetric(w)).inner_product(x, y)
            _require(
                dense == pytest.approx(hadamard, rel=1e-12),
                f"n={n}: {dense!r} vs {hadamard!r}",
            )

    @pytest.mark.parametrize("shape", [(4,), (3, 4), (2, 3, 2)])
    def test_dense_metric_apply_equals_an_independent_einsum_reference(self, shape):
        """A8 — the flattening/reshape convention pinned against a second
        spelling: an explicit C-order ravel + einsum. The metric's block
        is row-major over the space shape — the same order as
        ``FrameBase.discrete_gram``'s ``table.reshape(N, K)``."""
        rng = np.random.default_rng(sum(shape))
        k = int(np.prod(shape))
        a = rng.standard_normal((k, k))
        g = a.T @ a + np.eye(k)
        x = rng.standard_normal(shape)
        got = DenseMetric.of(g, kernel=Coord(k, ()), side=MetricSide.METRIC).apply(x)
        ref = np.einsum("jk,k->j", g, x.ravel(order="C")).reshape(shape)
        _require(
            bool(np.allclose(got, ref, rtol=1e-14, atol=0.0)),
            f"shape {shape}: apply disagrees with the einsum reference",
        )

    def test_a_dense_metric_space_is_compared_by_its_metric_without_raising(self):
        """A9, restated by the space-membership unit (plan
        ``space_membership_covector_gauge.md``, U1): a space's identity
        carries its metric, so a member of one space is never admitted by an
        equal-shape space with another metric. Two spaces differing only in
        metric are UNEQUAL; two with equal metric content are equal,
        hash-equal and interchangeable as dict keys. The structural
        constraint of the original row survives: [M] a COMPARED metric
        field would make the dataclass ``__eq__`` return an ndarray and
        ``hash()`` raise (battery arm M12), so the comparison runs through
        the content digest and never reaches the matrix.
        """
        bare = TensorSpace.declared("same", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
        dressed = TensorSpace.declared("same", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY), form=DenseMetric.of(_G_LITERAL, kernel=Coord(3, ()), side=MetricSide.METRIC))
        twin = TensorSpace.declared("same", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY), form=DenseMetric.of(_G_LITERAL.copy(), kernel=Coord(3, ()), side=MetricSide.METRIC))
        _require((bare == dressed) is False, "a metric did not move space equality")
        _require((dressed == twin) is True, "equal metric content compared unequal")
        _require(hash(dressed) == hash(twin), "equal metric content hashed apart")
        _require({dressed: 1}[twin] == 1, "equal metric content broke dict-key interchange")


class TestDenseMetricPropagation:
    """Group C (partial — C1/C2): the sites that used to DROP a dense
    metric silently. C3 (the frame's gram probe) lives beside the frame
    gates; C4/C5 land with the S3 dressing."""

    def test_tensor_product_with_a_dense_metric_factor_does_not_go_silently_euclidean(self):
        """C1 — the product carries G ⊗ diag(w), lazily positioned.

        Hand-derived on separable probes: with x = xv ⊗ xw, y = yv ⊗ yw,
        ⟨x,y⟩_{G⊗w} = ⟨xv,yv⟩_G · ⟨xw,yw⟩_w = 23.25 · (2·1·1 + 0.5·2·0.5)
        = 23.25 · 2.5 = 58.125 — exact binary fractions, compared with
        ``==``. [M] the pre-repair behaviour dropped the dense factor
        entirely (Euclidean on that block); battery arm M8 is the revert.
        """
        v = TensorSpace.declared("V", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY), form=DenseMetric.of(_G_LITERAL, kernel=Coord(3, ()), side=MetricSide.METRIC))
        w = TensorSpace.declared("W", (2,), Variance(Kind.FUNCTION, VarianceChart.DENSITY), form=DiagonalMetric(np.array([2.0, 0.5])))
        product = v * w
        x = np.multiply.outer(_X, np.array([1.0, 2.0]))
        y = np.multiply.outer(_Y, np.array([1.0, 0.5]))
        got = product.inner_product(x, y)
        _require(
            got == 58.125,
            f"tensor-product pairing {got!r} != the hand-derived 58.125 "
            f"(the dense factor was dropped or mis-positioned)",
        )

    def test_the_dual_of_a_dense_metric_space_carries_the_inverse_pairing(self):
        """C2 — the dual carries the inverse Riesz form (S6a, ruling 26,
        #617): ``⟨x, y⟩_{V*} = xᵀ G⁺ y``, read off the primal's stored
        inverse face bit for bit, and equal to the pairing of the raises
        ``⟨G⁺x, G⁺y⟩_V``. Until S6a this row pinned the dual's pairing
        EQUAL to the primal's (23.25): the dual carried G. (The pre-P7
        defect it was born from, a Euclidean dual reading 4.5, is a third
        state; both old states red here.)"""
        v = TensorSpace.declared("V", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY), form=DenseMetric.of(_G_LITERAL, kernel=Coord(3, ()), side=MetricSide.METRIC))
        dual = v.dual()
        inv = np.linalg.pinv(_G_LITERAL, hermitian=True, rcond=1e-12)
        got = dual.inner_product(_X, _Y)
        # The name-built dual is a factor whose form is the stored inverse face. The factored walk applies a dense block by
        # ``DenseMetric.apply_block``, an ``einsum``, the route production already took; the retired test-only route of a name-built dense form
        # was ``DualMetric`` to ``DenseMetric.apply_inverse`` to a matmul on a reshaped array (since retired: the whole-element verbs and the block verb
        # are one body, ``metric._dense_block_action``). The pin compares with a hand ``inv @ x`` here, one association apart, 4e-16 on this probe, so it is a nulp band and not bit equality. The same move holds for the primal ``apply_metric`` and
        # ``inner_product`` of a name-built dense form (the measured counts are in the specification, 6.5, "Bit identity", and no production
        # value moves).
        _require(
            abs(got - float(np.sum((inv @ _X) * _Y))) <= 4 * np.finfo(float).eps * max(1.0, abs(got)),
            f"the dual's pairing {got!r} is not xᵀG⁺y off the stored inverse face",
        )
        raised = v.inner_product(inv @ _X, inv @ _Y)
        _require(
            abs(got - raised) <= 64 * np.finfo(float).eps * max(1.0, abs(got)),
            f"⟨x,y⟩_V* = {got!r} vs ⟨G⁺x, G⁺y⟩_V = {raised!r}",
        )
        _require(got != 23.25, "the dual pairs in G (the pre-S6a state)")


class TestPairingSpelling:
    def test_the_pairing_keeps_the_legacy_reduction_tree_bit_exactly(self):
        """A10 (battery arm M13's catcher — [M] the battery found every
        tolerance gate BLIND to a densified pairing, deviation ~2e-13).

        The diagonal pairing is bit-identical to the legacy
        ``np.sum(w * x * y)`` spelling — the guarantee that made the P7
        reroute invisible to every pinned number in the tree, promoted
        from a docstring claim to an ``==`` witness. [M] seed 1, n=15:
        the densified ``y @ (diag(w) @ x)`` spelling differs on this
        draw (−3.382498612232062 vs −3.3824986122320624), so this gate
        reds under the forbidden spelling while every rtol gate stays
        green.
        """
        rng = np.random.default_rng(1)
        n = 15
        w = rng.standard_normal(n) ** 2 + 0.1
        x = rng.standard_normal(n)
        y = rng.standard_normal(n)
        space = TensorSpace.declared("w15", (n,), Variance(Kind.FUNCTION, VarianceChart.DENSITY), form=DiagonalMetric(w))
        legacy = float(np.sum(w * x * y))
        _require(
            space.inner_product(x, y) == legacy,
            "the pairing left the legacy reduction tree",
        )
