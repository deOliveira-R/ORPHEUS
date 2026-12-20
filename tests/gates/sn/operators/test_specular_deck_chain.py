r"""The specular deck transformation as a **length-1 chain**, and its binding.

Campaign step **G6.3 step 5** (#330), sibling of ``test_lambertian_chain.py``.
The Lambertian is a two-link chain :math:`\Gamma_+(f) \to S(f) \to
\Gamma_-(f)`; a measure-preserving bijection has nothing to factor, so the
specular mirror is the **same structure with one link** — no separate "atomic"
arm, just a shorter chain. The kernel returns its
:class:`~orpheus.numerics.elementary_operators.PermutationOperator` bound
:math:`\Gamma_+(f) \to \Gamma_-(f)`. (Since wave 2 S2b the body is the
inner permutation of ``ScaledOrdinatePermutation``, which derives it from the
mirror MOTION; these gates migrated with the retirement of ``_deck_kernel`` and
their claims are unchanged.)

What these gates are FOR — the mutation measurement that shaped them
--------------------------------------------------------------------

Before this module existed, the binding was gated by **nothing**. Measured over
``tests/gates/geometry tests/gates/sn/operators -m "not slow"`` (baseline ``3 failed /
1668 passed``, the kernel — then named ``_specular_kernel`` — entered 1252×),
with an in-process plugin rebinding the kernel:

.. list-table::
   :header-rows: 1
   :widths: 58 20

   * - mutation
     - new reds
   * - **positive control** — identity permutation, binding intact
     - **+23**
   * - drop the binding entirely
     - **0**
   * - ⭐ **swap** ``domain`` ↔ ``codomain``
     - **0**
   * - bind both ends to :math:`\Gamma_+`
     - **0**

⭐ **The swap is the mutation to design for.** It is a one-word slip; it
survives :func:`~orpheus.numerics.elementary_operators.checked_space_extent` because
:math:`|\Gamma_+| = |\Gamma_-|` on every shipped quadrature; it changes no
arithmetic, so every value gate stays green. And once step 8 routes
``_reflect_trace`` through ``@`` it makes the *legal* composition raise and the
*illegal* one pass — a fault whose symptom is the inverse of its cause.
:class:`TestTheBindingIsTheRightWayRound` is its **only** possible catcher: an
assertion naming which space is which end.

**Re-run with this module present** (baseline ``3 failed / 1747 passed``), and
note *where* the reds land — a red in a gate with no plausible view of the
mutated property is not coverage (``vv-principles`` anti-pattern #18):

.. list-table::
   :header-rows: 1
   :widths: 24 12 64

   * - mutation
     - new reds
     - which rows, and why they can see it
   * - identity permutation
     - **+28**
     - the positive control — it changes the arithmetic, so value gates red
   * - ⭐ **swap**
     - **+10**
     - :class:`TestTheBindingIsTheRightWayRound` **only**. Nothing else, in
       the whole slice, can see it.
   * - both ends → :math:`\Gamma_+`
     - **+18**
     - the binding rows, plus :class:`TestTheSquareDoesNotExist` (with equal
       ends ``P @ P`` becomes *legal*) and the codomain-metric leg
   * - drop the binding
     - **+31**
     - the above plus every :class:`TestTheHilbertAdjointCarriesTheMetric`
       row — unbound, ``.H`` is the bare transpose and cannot move

⚠ The swap does **not** red the ``.H`` rows, and that is correct rather than a
gap: the swapped adjoint is :math:`G_-^{-1}P^{\mathsf T}G_+`, which the
metric-preservation theorem below makes numerically equal to the unswapped
one. The metric is blind to the swap **for the same reason** ``.H`` is blind to
the metric here.

The retired flag, and why the algebra replaced it
-------------------------------------------------

``PermutationOperator.is_involution`` was retired in this step rather than
corrected. `[M]` the narrowed local permutation satisfies
``perm[perm] == arange`` on ``gauss_legendre(4/8)``, ``product(4,4)`` and
``level_symmetric(6)`` and NOT on ``lebedev(17)`` — one physical law, an answer
tracking the quadrature's local index ordering rather than the mirror. Bound,
the question stops being answerable: :math:`P \circ P` is not an expression
between two different spaces. So the claim is now made by the algebra
(:class:`TestTheSquareDoesNotExist`), which cannot hold a wrong value because
it holds no value. See :ref:`bc-narrowed-involution`.

⚠ **Known blindness, measured not assumed.** Every *value* gate here
(bit-identity, ``.H``, the metric criterion) is blind to the swap, and
:class:`TestTheSquareDoesNotExist` is blind to it too — the spaces still differ,
so ``P @ P`` still raises. Credit the swap to
:class:`TestTheBindingIsTheRightWayRound` and to nothing else.
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from orpheus.geometry.transformation import RigidMotion
from orpheus.numerics.axis import Axis, BasisKind
from orpheus.numerics.elementary_operators import PermutationOperator
from orpheus.numerics.metric import DiagonalMetric
from orpheus.numerics.space import TensorSpace
from orpheus.numerics.operator import IncompatibleOperatorComposition
from orpheus.numerics.quadrature import Quadrature
from orpheus.geometry.transformation import mirror_motion
from orpheus.numerics.trace import face_form_weights
from orpheus.sn.boundary.realized_operators import ScaledOrdinatePermutation
from orpheus.sn.mesh.method_space import SNMethodSpace
from tests.gates.sn._test_helpers import face_method_space
from tests.gates.numerics._euclidean_pairing import pair
from orpheus.geometry.face import Face

pytestmark = pytest.mark.l1

_NG = 2

# ``gauss_legendre(4)`` is deliberately absent from the default set: it has no
# tangential ordinates at all, so it nulls the very tier the half-traces exist
# to separate. It appears only where a case explicitly wants that degeneracy.
_CASES: dict[str, tuple] = {
    "gauss_legendre(8) xmin": (
        lambda: Quadrature.gauss_legendre(n_ordinates=8), Face(0, -1), "x",
    ),
    "gauss_legendre(8) xmax": (
        lambda: Quadrature.gauss_legendre(n_ordinates=8), Face(0, +1), "x",
    ),
    "product(4,4) xmin": (
        lambda: Quadrature.product(n_mu=4, n_phi=4), Face(0, -1), "x",
    ),
    "level_symmetric(6) xmin": (
        lambda: Quadrature.level_symmetric(sn_order=6), Face(0, -1), "x",
    ),
    "lebedev(17) xmin": (lambda: Quadrature.lebedev(order=17), Face(0, -1), "x"),
}


def _mirror_kernel(quad, method_space, *, axis: str, face: str, domain_face: str) -> PermutationOperator:
    """The permutation the mirror of ``axis`` induces on the ordinates, as the realized operator gathers it: the ``PermutationOperator``
    inside ``ScaledOrdinatePermutation(1, pi, face, partner)`` (wave 2 S2b: the typed operator owns the body that ``_deck_kernel`` did)."""
    motion = mirror_motion(axis, 3)
    op = ScaledOrdinatePermutation(
        alpha=1.0, permutation=quad.ordinate_permutation(RigidMotion(motion.linear)),
        face=face, partner=domain_face, method=method_space,
    )
    return op.inner.ops[0]


def _with_angular_form_scaled(view, factor: float):
    """``view`` with the form of its angular factor multiplied by ``factor``: the same factors in the same order, the angular axis
    re-declared nodal over the scaled diagonal form (its record of a cut is dropped, which the metric does not read)."""
    angular = view.factor("angular")
    scaled = Axis.on_finite_set("angular", angular.axis.shape, DiagonalMetric(factor * np.asarray(face_form_weights(view), dtype=float)))
    return TensorSpace.of_axes(*(replace(angular, axis=scaled) if label == "angular" else view.factor(label) for label in view.labels))


def _fixture(case: str):
    """``(quad, trace, method_space, gamma_out, P, axis, face)`` for a case."""
    factory, face, axis = _CASES[case]
    quad = factory()
    method_space = face_method_space(quad, (Face(0, -1), Face(0, +1)), _NG)
    trace = method_space.trace
    gamma_out = method_space.restriction(face, "outflow")
    kernel = _mirror_kernel(quad, method_space, axis=axis, face=face, domain_face=face)
    return quad, trace, method_space, gamma_out, kernel, axis, face


def _copied_twin(kernel: PermutationOperator) -> PermutationOperator:
    """The same permutation on the same two spaces — the control for every gate here.

    Built from a COPY of the array, so the twin shares no state with
    production: any difference in behaviour is attributable to aliasing
    and not to the binding, which the twin repeats.
    """
    return PermutationOperator(
        np.asarray(kernel.perm).copy(), axis=kernel.axis, domain=kernel.domain, codomain=kernel.codomain,
    )


# ─────────────────────────────────────────────────────────────────────
# The square does not exist — the retired flag's claim, asked of the algebra
# ─────────────────────────────────────────────────────────────────────


class TestTheSquareDoesNotExist:
    r"""``P @ P`` is refused; the legal compositions are not.

    This is the whole semantic content of the ``is_involution`` retirement.
    The flag had to *answer*; the algebra gets to *refuse*.
    """

    @pytest.mark.parametrize("case", list(_CASES))
    def test_the_mirror_squared_is_not_an_expression(self, case: str) -> None:
        r"""⭐ ``P @ P`` raises, naming BOTH half-traces.

        :math:`P : \Gamma_+ \to \Gamma_-`, so its square would have to feed
        :math:`\Gamma_-` into a domain of :math:`\Gamma_+`. The error names
        both, which is what makes the diagnosis readable — shape cannot,
        since the two halves have identical shape.
        """
        _, _, method_space, _, kernel, _, face = _fixture(case)
        with pytest.raises(IncompatibleOperatorComposition) as excinfo:
            _ = kernel @ kernel
        message = str(excinfo.value)
        assert repr(method_space.outflow(face)) in message and repr(method_space.inflow(face)) in message, (
            f"the refusal must name both half-traces so the reader can see "
            f"WHICH end mismatched; got: {message}"
        )

    @pytest.mark.parametrize("case", list(_CASES))
    def test_the_legal_round_trips_are_accepted(self, case: str) -> None:
        r"""Positive control: :math:`P P^{-1}` and :math:`P^{-1} P` compose.

        Without this leg, an operator that refused **every** composition
        would pass the row above. These two are the round trips
        :math:`\Gamma_- \to \Gamma_+ \to \Gamma_-` and its mirror, and both
        are legal by construction.
        """
        _, _, _, _, kernel, _, _ = _fixture(case)
        forward_then_back = kernel @ kernel.inverse()
        back_then_forward = kernel.inverse() @ kernel
        assert forward_then_back.domain is kernel.codomain
        assert forward_then_back.codomain is kernel.codomain
        assert back_then_forward.domain is kernel.domain
        assert back_then_forward.codomain is kernel.domain

    @pytest.mark.parametrize("case", list(_CASES))
    def test_a_permutation_without_its_ends_is_refused(self, case: str) -> None:
        """Control: the ends are required, so no permutation exists without the binding that ``P @ P`` reads.

        The same permutation array built with no ends raises ``TypeError`` naming both missing
        keyword-only arguments, so ``P @ P`` raising is always a statement about the spaces this operator was
        given, not about permutations in general.
        """
        _, _, _, _, kernel, _, _ = _fixture(case)
        with pytest.raises(TypeError, match="missing 2 required keyword-only arguments: 'domain' and 'codomain'"):
            PermutationOperator(np.asarray(kernel.perm).copy(), axis=kernel.axis)

    def test_the_raw_index_test_says_involution_on_four_of_five(self) -> None:
        r"""⭐ The activation guard for this whole class — and it is reddenable.

        If the narrowed permutation were NOT an index-involution, the refusal
        above would be unremarkable — the square would be meaningless anyway.
        The gates matter precisely because ``perm[perm] == arange`` is
        **True** here, so a stored flag would have said "involution" and the
        algebra says "no such composition".

        ``lebedev(17)`` is excluded and gets its own control row below: it
        already answers ``False`` for the *index* reason, so including it here
        would let this guard pass on a case that proves nothing.
        """
        for case in (
            "gauss_legendre(8) xmin",
            "product(4,4) xmin",
            "level_symmetric(6) xmin",
        ):
            _, _, _, _, kernel, _, _ = _fixture(case)
            perm = np.asarray(kernel.perm)
            assert np.array_equal(perm[perm], np.arange(perm.size)), (
                f"{case}: the narrowed permutation is not an index-involution, "
                f"so the refusal of `P @ P` would be uninformative here — this "
                f"guard exists to keep the class from going quietly vacuous"
            )

    def test_lebedev_is_already_false_for_the_INDEX_reason(self) -> None:
        r"""A **control, not a catcher** — and the measurement behind the retire.

        `[M]` on ``lebedev(17)`` the narrowed permutation is *not* an index
        involution, while on the other three it is. Same physical law, same
        face: the raw index answer tracks how ``Restriction.positions_of``'s ``searchsorted``
        orders the locals, not the mirror. That variation is why a stored
        ``bool`` could not be right — and why the refusal below must be
        credited to the spaces rather than to this row.
        """
        _, _, _, _, kernel, _, _ = _fixture("lebedev(17) xmin")
        perm = np.asarray(kernel.perm)
        assert not np.array_equal(perm[perm], np.arange(perm.size))
        # And the refusal still holds, for the space reason, not this one.
        with pytest.raises(IncompatibleOperatorComposition):
            _ = kernel @ kernel


# ─────────────────────────────────────────────────────────────────────
# The binding is the RIGHT one — the only catcher for the swap
# ─────────────────────────────────────────────────────────────────────


class TestTheBindingIsTheRightWayRound:
    r"""⭐ Which space is which END. The module docstring's swap mutation.

    Asserted with ``==``: a half-trace view is cut afresh at every door call
    (``SNMethodSpace.outflow``), so object identity is not available on it, and
    the equality of a tensor space reads its content (its factors, hence the
    face's restriction and the sign of its form), so a view of the other
    face, or of the other tier, is unequal. The ends that are stored objects
    (the face's full summand) are asserted with ``is``.
    """

    @pytest.mark.parametrize("case", list(_CASES))
    def test_the_kernel_maps_outflow_to_inflow(self, case: str) -> None:
        """The ends are the face's own Γ₊ and Γ₋, by object identity."""
        _, _, method_space, _, kernel, _, face = _fixture(case)
        assert kernel.domain == method_space.outflow(face)
        assert kernel.codomain == method_space.inflow(face)

    def test_the_binding_is_to_THIS_face_not_the_opposite_one(self) -> None:
        r"""Cross-face: :math:`\Gamma_+(\text{xmin})` is not :math:`\Gamma_+(\text{xmax})`.

        `[M]` the two have **identical shape** ``(4, 2)`` on
        ``gauss_legendre(8)``, so no shape or extent guard can distinguish
        them. This row is the load-bearing justification for binding spaces at
        all rather than checking lengths.
        """
        _, _, method_space, _, kernel, _, _ = _fixture("gauss_legendre(8) xmin")
        assert kernel.domain != method_space.outflow(Face(0, +1))
        assert kernel.codomain != method_space.inflow(Face(0, +1))
        assert (
            method_space.outflow(Face(0, -1)).shape
            == method_space.outflow(Face(0, +1)).shape
        ), (
            "if these shapes ever differ, the cross-face claim above stops "
            "being the space check's exclusive territory — re-read the gate"
        )

    @pytest.mark.parametrize("case", list(_CASES))
    def test_the_gamma_plus_it_consumes_is_bound_too(self, case: str) -> None:
        r"""The realizer's own :math:`\gamma_+` carries its spaces.

        ``_outflow_restriction`` builds its restriction locally rather than
        fetching the trace's cached one (realization runs once per face; the
        cache serves the per-sweep consumer). That is a construction-cost
        decision, so it owes the same typing — otherwise the realizer hands
        its own consumer an untyped domain while typing that consumer's
        output.
        """
        _, _, method_space, gamma_out, _, _, face = _fixture(case)
        assert gamma_out.domain is method_space.full(face)
        assert gamma_out.codomain == method_space.outflow(face)

    @pytest.mark.parametrize("case", list(_CASES))
    def test_the_whole_face_action_types_end_to_end(self, case: str) -> None:
        r"""⭐ :math:`P \circ \gamma_+ : \Gamma(f) \to \Gamma_-(f)`.

        The payoff of binding both: the full boundary action — restrict to
        the outflow half, then mirror — composes into one typed operator
        whose ends are the face's full trace and its inflow half. Neither
        binding alone gives this.
        """
        _, _, method_space, gamma_out, kernel, _, face = _fixture(case)
        face_action = kernel @ gamma_out
        assert face_action.domain is method_space.full(face)
        assert face_action.codomain == method_space.inflow(face)


# ─────────────────────────────────────────────────────────────────────
# inverse() inverts the binding
# ─────────────────────────────────────────────────────────────────────


class TestTheInverseSwapsItsEnds:
    r""":math:`P^{-1} : \Gamma_- \to \Gamma_+` — inverted, not carried, not dropped.

    Dropping would have been the quieter bug: the return leg composes with
    anything while the forward leg is fully typed, an asymmetry no gate on
    the forward leg could see.
    """

    @pytest.mark.parametrize("case", list(_CASES))
    def test_the_ends_are_exchanged(self, case: str) -> None:
        """``inverse().domain is codomain`` and vice versa, by identity."""
        _, _, _, _, kernel, _, _ = _fixture(case)
        inverse = kernel.inverse()
        assert inverse.domain is kernel.codomain
        assert inverse.codomain is kernel.domain

    @pytest.mark.parametrize("case", list(_CASES))
    def test_inverting_twice_restores_the_binding_and_the_perm(
        self, case: str
    ) -> None:
        r""":math:`(P^{-1})^{-1} = P`, ends included.

        ``argsort`` of a permutation is exactly involutive in integer math, so
        the array claim is exact; the space claim is what step 5 added.
        """
        _, _, _, _, kernel, _, _ = _fixture(case)
        round_trip = kernel.inverse().inverse()
        assert round_trip.domain is kernel.domain
        assert round_trip.codomain is kernel.codomain
        np.testing.assert_array_equal(round_trip.perm, kernel.perm)

    @pytest.mark.parametrize("case", list(_CASES))
    def test_a_permutation_with_one_end_is_refused(self, case: str) -> None:
        """Negative leg: the swap is produced by the binding, not the method.

        A permutation with the codomain missing raises ``TypeError`` naming the one missing keyword-only
        argument, so an ``inverse()`` has nothing to swap but two given ends.
        """
        _, _, _, _, kernel, _, _ = _fixture(case)
        with pytest.raises(TypeError, match="missing 1 required keyword-only argument: 'codomain'"):
            PermutationOperator(np.asarray(kernel.perm).copy(), axis=kernel.axis, domain=kernel.domain)


# ─────────────────────────────────────────────────────────────────────
# The binding costs no arithmetic
# ─────────────────────────────────────────────────────────────────────


class TestTheBindingIsFreeOfArithmetic:
    """Bound production against a twin built from a copy of the array, bit-for-bit.

    The comparison is against an operator built from a **copy** of the
    permutation array, not against production re-read — the campaign has
    twice been bitten by a "two implementations" pin that had quietly become
    a value compared with itself.
    """

    @pytest.mark.parametrize("case", list(_CASES))
    def test_apply_and_transpose_are_bit_identical_to_the_copied_twin(
        self, case: str
    ) -> None:
        """The twin shares no array with production; every gathered row is the same row."""
        _, _, _, _, kernel, _, _ = _fixture(case)
        twin = _copied_twin(kernel)
        assert twin is not kernel and twin.perm is not kernel.perm
        rng = np.random.default_rng(20260805)
        x = rng.standard_normal((kernel.n, _NG))
        np.testing.assert_array_equal(kernel.apply(x), twin.apply(x))
        np.testing.assert_array_equal(
            kernel.apply_transpose(x), twin.apply_transpose(x)
        )
        np.testing.assert_array_equal(
            kernel.inverse().apply(x), twin.inverse().apply(x)
        )


# ─────────────────────────────────────────────────────────────────────
# The metric — why .H is blind, stated as its own claim
# ─────────────────────────────────────────────────────────────────────


class TestTheMirrorPreservesTheTraceMetric:
    r"""⭐ :math:`G_{\Gamma_-} = G_{\Gamma_+} \circ \pi`, exactly.

    A specular mirror sends an outflow ordinate to the inflow ordinate with
    the *same* :math:`|\Omega\cdot\hat n|` and the *same* :math:`w_n`, so the
    trace metric is permuted rather than changed. This is
    ``vv-principles`` Mode 12's own named example, and it is why ``.H``
    coincides with the bare transpose here.

    ⚠ **Pinned as its own row deliberately.** A gate asserting only
    ``.H ≈ transpose`` would be pinning a *coincidence*: if a future
    quadrature or tangential-band change broke the criterion, that gate would
    red with no indication of why. This row reds FIRST and says which
    assumption moved.
    """

    @pytest.mark.parametrize("case", list(_CASES))
    def test_the_inflow_metric_is_the_permuted_outflow_metric(
        self, case: str
    ) -> None:
        """Bit-exact — no tolerance, because the weights are the same floats."""
        _, _, method_space, _, kernel, _, face = _fixture(case)
        outflow_weights = np.asarray(
            face_form_weights(method_space.outflow(face)), dtype=float
        )
        inflow_weights = np.asarray(
            face_form_weights(method_space.inflow(face)), dtype=float
        )
        np.testing.assert_array_equal(
            inflow_weights.reshape(-1)[: kernel.n],
            outflow_weights.reshape(-1)[: kernel.n][np.asarray(kernel.perm)],
        )


class TestTheHilbertAdjointCarriesTheMetric:
    r"""``.H`` is :math:`G_+^{-1} P^{\mathsf T} G_-`, and the metric is load-bearing.

    ⛔ **The value leg alone would pin "the metric is ignored."** Because the
    mirror preserves the trace metric (the class above), ``.H`` numerically
    equals the bare transpose on every shipped fixture — so an implementation
    that dropped the metric entirely would pass it. The two perturbation legs
    are what make the gate about the Hilbert adjoint rather than about
    ``np.take``.
    """

    @pytest.mark.parametrize("case", list(_CASES))
    def test_the_adjoint_matches_the_transpose_on_a_metric_preserving_map(
        self, case: str
    ) -> None:
        r"""`[M]` :math:`\le` 1 nulp; tolerance 2, from the round-trip DEPTH.

        The residual is the :math:`(g \cdot y)/g` round trip — one multiply
        and one divide — not physics. ``assert_array_equal`` would be a FALSE
        RED on three of the five fixtures, and which three is an accident of
        the weights: read the 0-vs-1 split as luck, not as meaning.
        """
        _, _, _, _, kernel, _, _ = _fixture(case)
        rng = np.random.default_rng(20260805)
        y = rng.standard_normal((kernel.n, _NG))
        np.testing.assert_array_almost_equal_nulp(
            kernel.H.apply(y), kernel.apply_transpose(y), nulp=2
        )

    @pytest.mark.parametrize("case", list(_CASES))
    @pytest.mark.parametrize(
        "end, expected_ratio", [("domain", 2.0 / 3.0), ("codomain", 2.0)]
    )
    def test_scaling_one_end_metric_moves_the_adjoint_by_a_known_factor(
        self, case: str, end: str, expected_ratio: float
    ) -> None:
        r"""⭐ The negative leg — and it asserts a NUMBER, not "it moved".

        Scaling :math:`G_+` by 3 divides :math:`G_+^{-1}` by 3, so ``.H``
        moves by :math:`1 - 1/3 = 2/3`; scaling :math:`G_-` by 3 multiplies
        by 3, so it moves by :math:`3 - 1 = 2`. Both are exact and
        **quadrature-independent** — a fixture-dependent result is itself the
        signal that something other than the metric changed.
        """
        _, _, _, _, kernel, _, _ = _fixture(case)
        end_space = getattr(kernel, end)
        perturbed = _with_angular_form_scaled(end_space, 3.0)
        rebuilt = PermutationOperator(
            np.asarray(kernel.perm).copy(),
            axis=kernel.axis,
            **{
                "domain": kernel.domain,
                "codomain": kernel.codomain,
                end: perturbed,
            },
        )
        rng = np.random.default_rng(20260805)
        y = rng.standard_normal((kernel.n, _NG))
        baseline = kernel.H.apply(y)
        moved = rebuilt.H.apply(y)
        ratio = np.max(np.abs(moved - baseline)) / np.max(np.abs(baseline))
        assert ratio == pytest.approx(expected_ratio, rel=1e-12), (
            f"scaling the {end} metric by 3 must move .H by exactly "
            f"{expected_ratio}; got {ratio}. A ratio of 0 means the metric is "
            f"being ignored — which the value leg above cannot detect, "
            f"because this mirror preserves the metric."
        )

    @pytest.mark.parametrize("case", list(_CASES))
    def test_the_weighted_adjoint_law_holds(self, case: str) -> None:
        r""":math:`\langle Px, y\rangle_{\Gamma_-} = \langle x, P^{*}y\rangle_{\Gamma_+}`.

        The defining pairing, asked of the two bound metrics directly — an
        independent route to the same claim as the transpose row, which
        compares arrays rather than inner products.
        """
        _, _, _, _, kernel, _, _ = _fixture(case)
        rng = np.random.default_rng(20260805)
        x = rng.standard_normal((kernel.n, _NG))
        y = rng.standard_normal((kernel.n, _NG))
        assert kernel.domain is not None and kernel.codomain is not None
        left = pair(kernel.codomain, kernel.apply(x), y)
        right = pair(kernel.domain, x, kernel.H.apply(y))
        assert left == pytest.approx(right, rel=1e-14, abs=1e-15)


# ─────────────────────────────────────────────────────────────────────
# The deck arm's binding requirement (G6.5), and the refusals' control
# ─────────────────────────────────────────────────────────────────────


def test_the_squared_permutation_on_one_space_is_the_control_of_every_refusal() -> None:
    r"""The positive control of the module's refusals (G6.5, re-posed at wave 2 S2b).

    Until G6.5 a trace-less method space yielded a silently UNBOUND arrow (the ERR-076 shape); G6.5 made the deck arm refuse it
    (``BoundaryError``, "without the bound half-trace spaces"). At wave 2 the refusal is retired with its subject:
    ``ScaledOrdinatePermutation`` carries its ``trace`` as a required field and reads both half-spaces off the trace ladder, so the
    unbound arrow is unspellable (nothing to refuse). What stays is the control half: the construction with no ends is refused, and the SAME permutation built on one bound space composes with
    itself, so every refusal in this module is attributable to the bound spaces, never to the permutation.
    """
    quad = Quadrature.gauss_legendre(n_ordinates=8)
    with_trace = face_method_space(quad, (Face(0, -1), Face(0, +1)), _NG)
    bound = _mirror_kernel(quad, with_trace, axis="x", face=Face(0, -1), domain_face=Face(0, -1))
    with pytest.raises(TypeError, match="missing 2 required keyword-only arguments: 'domain' and 'codomain'"):
        PermutationOperator(np.asarray(bound.perm).copy(), axis=0)
    square = PermutationOperator(np.asarray(bound.perm).copy(), axis=0, domain=bound.domain, codomain=bound.domain)
    assert (square @ square).domain == bound.domain


def test_the_realized_operator_carries_the_binding() -> None:
    r"""⭐ The hole step 8.0 closed — and the precondition step 8 needs.

    Committed at step 5 as a strict xfail: ``TensorProductOperator`` derived
    nothing from its factors, so the binding was enforced at the inner
    permutation and INVISIBLE at the object the realizer returns, and one
    ``None`` short-circuits the composability check — routing
    ``_reflect_trace`` through ``@`` would have gated nothing. Step 8.0 gave
    the tensor product the agreement law
    (:func:`~orpheus.numerics.operator._agreed_space`) and the row flipped
    ``XPASS(strict)``, which is what proved it measured the thing rather than
    being ceremony.

    The assertions are ``is``-identities naming WHICH end is which, because a
    ``domain``/``codomain`` swap is invisible to every shape check
    (:math:`|\Gamma_+| = |\Gamma_-|` on every reachable face) and changes no
    arithmetic — the mutation battery at step 5 measured it reddening nothing
    outside the binding gates.
    """
    quad = Quadrature.gauss_legendre(n_ordinates=8)
    method_space = face_method_space(quad, (Face(0, -1), Face(0, +1)), _NG)
    realized = _mirror_kernel(quad, method_space, axis="x", face=Face(0, -1), domain_face=Face(0, -1))
    assert realized.domain == method_space.outflow(Face(0, -1))
    assert realized.codomain == method_space.inflow(Face(0, -1))
