r"""The Lambertian chain — the gates migrated off the retired welded operator.

Campaign step **G6.3 step 3b** (#330). ``AngularAverageOperator`` is retired;
its successor is the two-link chain committed in ``b4290873``:

.. math::

    \Gamma_+(f) \;\xrightarrow{\;C\;}\; S(f)
                \;\xrightarrow{\;B\;}\; \Gamma_-(f),
    \qquad R = B \circ C .

This module carries the claims of ``tests/gates/sn/operators/test_angular_average_operator.py``
that survive the retirement, re-posed on the chain. The classification (16
REWIRE / 5 DELETE, one verdict per test with its reason) is
``scratch/g6_3b_test_migration.md``; what is NOT here is there too, with the
gate that subsumes it.

It deliberately does **not** restate what
``tests/gates/sn/operators/test_lambertian_factored.py`` already gates — the
factoring's bit-identity, the composite typing, the wrong-way composition
refusal, the weighted adjoint law and its unbound-mutation leg, and the two
emission guards all live there. The complements this module adds are:

* **faces and axes.** The factored module tests ``xmin`` on three quadratures;
  every claim below runs on ``xmax`` / ``ymin`` / ``zmax`` as well, so the
  ``"{axis}{min|max}"`` outward-normal convention (the ERR-041 class) has a
  unit-level gate on both signs and all three axes.
* **a hand-spelled reference.** Every reference here is written from
  ``quad.weights`` / ``quad.mu_*`` and the face convention spelled out in
  :func:`_axis_and_sign` — never from
  :func:`~orpheus.numerics.tangential.half_range` or :class:`~orpheus.numerics.trace.FaceSpec`, the
  primitives production reads. The arithmetic (:math:`\mathrm{sign}\cdot\mu`) is
  necessarily the same on both sides; what the hand spelling keeps independent
  is *which face carries which outward normal* and *where the tangential set
  is*.
* **the one classifier.**
  :meth:`TestTheDomainIsGammaPlus.test_the_domain_is_the_owners_outflow_on_a_nudged_fixture` reads a cosine of one machine epsilon
  as genuine outflow: the trace and the chain read the half-range of :func:`~orpheus.numerics.tangential.half_range`, whose
  comparisons with zero are exact, so a second classifier with a band would read 2 rows where the owner reads 6.
* **the mirror-face adjoint.** :class:`TestReciprocityAgainstTheMirrorFace`
  says *what* :math:`R^{*}` is (the Lambertian kernel of the reversed face, a
  second production object) rather than that ``.H`` is self-consistent with
  itself.

⚠ **Known blindness, MEASURED rather than assumed.** This file reads each face's
outward sign from its key (``_half_traces``, ``_Trace.half``), so it is blind to
the outward-normal convention of the section: flipping
:meth:`Section.normal <orpheus.geometry.spatial_group.Section.normal>` to return
``-sign`` reddens **0** of its 37 rows (`[M]` 2026-12-17, a pytest plugin
patching the method). Every claim here is **symmetric in the two hemispheres**
(the average of a constant is the constant whichever half you average;
:math:`J^- = J^+` and the mirror-face reciprocity both swap into themselves).
The convention is gated where the half-ranges are read from the section:
``tests/gates/sn/primitives/test_axis_primitive.py`` (the ``f0_6``/``f0_7``
rows), ``tests/gates/mesh/w1/test_half_range_selectors.py`` and
``tests/gates/cross_method/w1/test_rz_frame.py``, which the same flip reddens
(12 of 52 rows over the three files).
"""

from __future__ import annotations


import numpy as np
import pytest

pass
from orpheus.numerics.measure import DiscreteMeasure
from orpheus.numerics.quadrature import Quadrature
from orpheus.numerics.tangential import half_range
from orpheus.numerics.trace import FaceSpec, current, inflow, outflow, trace_space
from tests.gates.cross_method.w1 import _trace_gate_fixtures as _g
from orpheus.sn.boundary.angular import (
    IsotropicEmissionOperator,
    PartialCurrentOperator,
)
from tests.gates.numerics._euclidean_pairing import pair
from orpheus.geometry.face import Face
from tests.gates.cross_method.w1._trace_gate_fixtures import hand_orbit_space

#: Group extent of every face slot. >1 so the trailing axis is never degenerate.
_NG = 3
_SEED = 20260804

#: ``(id, quadrature factory, face)``. Covers both outward signs, all three
#: axes, the 1-D slab adapter and two 3-D cubature families — the axis/face
#: dimension the factored module (``xmin`` only) does not carry.
_CASES = (
    ("lebedev17/xmax", lambda: Quadrature.lebedev(17), Face(0, +1)),
    ("ls4/ymin", lambda: Quadrature.level_symmetric(4), Face(1, -1)),
    ("gl8/xmax", lambda: Quadrature.gauss_legendre(8), Face(0, +1)),
    ("ls6/zmax", lambda: Quadrature.level_symmetric(6), Face(2, +1)),
    ("lebedev11/zmax", lambda: Quadrature.lebedev(11), Face(2, +1)),
)
_IDS = [case[0] for case in _CASES]

#: Reduction-depth bound, not a fitted number: both currents are
#: ``|Γ₊|``-term positive-summand contractions, so the error is
#: ``|Γ₊| · eps`` — ``49 × 2.2e-16 ≈ 1.1e-14`` on the deepest fixture
#: (``lebedev(17)``). `[M]` worst measured across the five cases: 4.8e-16.
_CURRENT_RTOL = 1e-13

#: ``R.H`` divides by ``G₊`` and multiplies by ``G₋`` where the mirror chain
#: multiplies directly, so the two differ by a ``(g·x)/g`` round trip — a few
#: ULP, never bit-identical. `[M]` worst measured: 1.4e-16 relative.
_ADJOINT_RTOL = 1e-14


# ─────────────────────────────────────────────────────────────────────
# Hand-spelled reference — the face convention written out, never fetched
# ─────────────────────────────────────────────────────────────────────


def _axis_and_sign(face: Face) -> tuple[str, int]:
    r"""The face's name ``"{axis}{min|max}"`` → ``(axis, outward sign)``, spelled by hand from the name's text.

    ``…max`` is the upper face (outward normal :math:`+\hat e_{\rm axis}`),
    ``…min`` the lower. This is the convention :class:`~orpheus.geometry.face.Face` (sign ``+1`` the upper face) and the
    section's :meth:`~orpheus.geometry.spatial_group.Section.normal` implement; writing it
    out here is what keeps the references below independent of it, so a flip
    reddens rather than cancels (the ERR-041 threat class).
    """
    axis, tag = face.name[:1], face.name[1:]
    if tag == "max":
        return axis, +1
    if tag == "min":
        return axis, -1
    raise ValueError(f"not a '{{axis}}{{min|max}}' face name: {face!r}")


def _signed_projection(quad: Quadrature, face: Face) -> np.ndarray:
    r""":math:`\Omega\cdot\hat n` at ``face``, from the raw cosines."""
    axis, sign = _axis_and_sign(face)
    mu = {"x": quad.mu_x, "y": quad.mu_y, "z": quad.mu_z}[axis]
    return float(sign) * np.asarray(mu, dtype=float)


def _half_traces(quad: Quadrature, face: Face) -> tuple[np.ndarray, np.ndarray]:
    r"""``(Γ₊, Γ₋)`` index arrays for ``face``, by the exact sign of the projection.

    The face partition is THREE-way — :math:`\Gamma_+ \sqcup \Gamma_- \sqcup`
    tangential — so "not inflow" is never spelled as "outflow" here.
    """
    odn = _signed_projection(quad, face)
    return (
        np.flatnonzero(odn > 0.0),
        np.flatnonzero(odn < 0.0),
    )


def _cosine_weights(quad: Quadrature, rows: np.ndarray, face: Face) -> np.ndarray:
    r"""``w_n |Ω·n̂|`` restricted to ``rows`` — the partial-current weight."""
    odn = _signed_projection(quad, face)
    return np.asarray(quad.weights, dtype=float)[rows] * np.abs(odn[rows])


# ─────────────────────────────────────────────────────────────────────
# The system under test — production's own construction
# ─────────────────────────────────────────────────────────────────────


class _Lambertian:
    r"""The bound chain :math:`R = B \circ C` on ONE face, plus its pieces.

    ⚠ The construction mirrors the body of
    :class:`~orpheus.sn.boundary.realized_operators.RankOneReemission`, which
    reads the hemisphere off the trace ladder, so the orientation cross-check
    of the builder it replaced has nothing left to compare (the ERR-041 catcher
    is in ``test_sn_boundary_realizer.py``). Calling the realizer here
    instead would make a unit module depend on the dispatch layer above it. If
    this file is folded into ``test_lambertian_factored.py``, this class and
    that module's ``_Lambertian`` collapse into one — see
    ``scratch/g6_3b_test_migration.md`` §6.
    """

    def __init__(self, trace: "_Trace", face: Face) -> None:
        self.trace = trace
        self.face = face
        self.gamma_plus = trace.tier(face, "outflow")
        self.gamma_minus = trace.tier(face, "inflow")
        self.current = current(trace.summand(face))

        face_metric = np.asarray(trace.summand(face).metric_diagonal())[:, 0]
        self.cos_w = face_metric[trace.kept_outflow(face)]
        self.norm = float(self.cos_w.sum())

        self.C = PartialCurrentOperator(
            self.cos_w, domain=self.gamma_plus, codomain=self.current,
        )
        self.B = IsotropicEmissionOperator(
            self.norm, self.gamma_minus.shape[0],
            domain=self.current, codomain=self.gamma_minus,
        )
        self.R = self.B @ self.C


class _Trace:
    r"""The production trace of one-point faces over ``faces`` (a direct sum of tensor spaces), with the quadrature it was built from.

    Each face is a hand ``FaceSpec`` of one point-like cell (the slot of a face is ``(N, _NG)``) whose position carries the face
    coordinate, so two faces are different spaces.
    """

    def __init__(self, quad: Quadrature, faces, ng: int = _NG) -> None:
        self.quad = quad
        specs = []
        for key in faces:
            axis, sign = _g.hand_face_axis_and_sign(key)
            position = np.zeros((1, 3))
            position[0, axis] = 0.0 if sign < 0 else 1.0
            specs.append(FaceSpec(key, (), np.ones(()), position, space=hand_orbit_space(np.asarray(position).shape[1])))
        self.sum = trace_space(tuple(specs), quad, _g.hand_energy_factor(ng))

    def summand(self, face: Face):
        return self.sum.summand(face)

    def half(self, face: Face):
        axis, sign = _g.hand_face_axis_and_sign(face)
        return half_range(self.quad, axis, sign=sign)

    def tier(self, face: str, which: str):
        return (outflow if which == "outflow" else inflow)(self.summand(face), self.half(face))

    def kept_outflow(self, face: Face) -> np.ndarray:
        return np.asarray(self.tier(face, "outflow").factor("angular").axis.restriction.indices)

    def kept_inflow(self, face: Face) -> np.ndarray:
        return np.asarray(self.tier(face, "inflow").factor("angular").axis.restriction.indices)


def _trace(quad: Quadrature, faces) -> "_Trace":
    """The production trace space over ``faces``, one slot of ``_NG`` groups."""
    return _Trace(quad, faces)


def _one_face(quad: Quadrature, face: Face) -> _Lambertian:
    return _Lambertian(_trace(quad, (face,)), face)


def _mirror_pair(quad: Quadrature, face: Face) -> tuple[_Lambertian, _Lambertian]:
    """This face's chain and the reversed face's, from ONE trace space."""
    trace = _trace(quad, sorted({face, face.opposite}))
    return _Lambertian(trace, face), _Lambertian(trace, face.opposite)


# ─────────────────────────────────────────────────────────────────────
# A — the domain IS Γ₊ (L0)
# ─────────────────────────────────────────────────────────────────────


@pytest.mark.l0
class TestTheDomainIsGammaPlus:
    r"""Which index set the chain reads, and against which threshold.

    MIGRATED from ``TestOutflowHalfTraceIsTheDomain``. Pre-B3.4a those rows
    asserted that a masked ``cos_w`` *erased* the incoming contribution; the
    narrowing made the erasure unspellable (the incoming ordinates are not in
    the domain) and the retirement leaves the claim exactly where it belongs —
    on the trace space that does the classifying and on the chain bound to it.
    """

    @pytest.mark.parametrize("quad_factory,face", [c[1:] for c in _CASES], ids=_IDS)
    def test_a_unit_outflow_re_emits_unit_intensity(self, quad_factory, face):
        r""":math:`R\,\mathbf 1 = \mathbf 1` — the normalisation is the
        :math:`\Gamma_+` sum.

        The surviving, honest form of the old "only the outgoing hemisphere
        contributes" row. It is not decoration: the normalisation lives in
        :class:`IsotropicEmissionOperator` and is the ONLY thing making the
        identity hold, so a norm taken over the full face slot (the pre-B3.4a
        shape) gives ``norm₊ / norm_full ≠ 1`` — an O(1) miss, on the cheapest
        row in the file.

        The probe is the old one restricted to :math:`\Gamma_+`: ``+1`` on the
        outgoing hemisphere, ``-1`` elsewhere, sliced by the HAND-SPELLED
        :math:`\Gamma_+`, so a production classification of a DIFFERENT SIZE
        fails on shape before it can fail on value.

        ⚠ It is blind to a same-size mis-classification — notably a flipped
        outward normal, `[M]` which leaves this row green because the average of
        a constant is that constant whichever hemisphere you average over. That
        is :meth:`test_the_half_traces_are_the_hand_spelled_ones`'s job, and
        only its.
        """
        quad = quad_factory()
        lam = _one_face(quad, face)
        outflow, inflow = _half_traces(quad, face)
        sign_field = np.where(_signed_projection(quad, face) > 0.0, +1.0, -1.0)
        psi = np.repeat(sign_field[:, None], _NG, axis=1)[outflow]

        result = np.asarray(lam.R.apply(psi))
        assert result.shape == (inflow.size, _NG), (
            f"emitted {result.shape}; Γ₋ on {face} is {inflow.size} ordinates "
            f"over {_NG} groups."
        )
        np.testing.assert_allclose(result, +1.0, rtol=1e-14)

    @pytest.mark.parametrize("quad_factory,face", [c[1:] for c in _CASES], ids=_IDS)
    def test_the_half_traces_are_the_hand_spelled_ones(self, quad_factory, face):
        r"""The production half-traces ARE the hand-spelled ones, and both sit
        strictly inside the face slot.

        The convention gate (ERR-041 class): ``…max`` must carry outward normal
        :math:`+\hat e_{\rm axis}`. A flipped renderer swaps the two index sets
        and this row is the first to say so, on all three axes and both signs.

        It also SUBSUMES the retired ``test_z_on_lebedev_succeeds``: the two
        ``zmax`` cases assert that a ``z`` face is realizable on a cubature with
        genuine :math:`\mu_z`, and the strict ``< N`` legs are what a revert to
        the full-face domain would break.
        """
        quad = quad_factory()
        lam = _one_face(quad, face)
        outflow, inflow = _half_traces(quad, face)

        np.testing.assert_array_equal(
            lam.trace.kept_outflow(face), outflow,
            err_msg=f"Γ₊({face}) is not the hand-spelled sign·μ > 0 set.",
        )
        np.testing.assert_array_equal(
            lam.trace.kept_inflow(face), inflow,
            err_msg=f"Γ₋({face}) is not the hand-spelled sign·μ < 0 set.",
        )
        assert lam.gamma_plus.shape[0] == outflow.size
        assert lam.gamma_minus.shape[0] == inflow.size
        assert 0 < outflow.size < quad.n_ordinates and 0 < inflow.size < quad.n_ordinates, (
            f"half-traces {outflow.size}/{inflow.size} are not strictly inside "
            f"the {quad.n_ordinates}-ordinate face slot — a full-N domain would be the "
            f"retired welded shape."
        )
        # The endpoints know WHICH face they are: every quadrature gives
        # |Γ₊(xmin)| == |Γ₊(xmax)|, so the face in the content of the spatial
        # axis is the only thing refusing a cross-face composition.
        domain, codomain = lam.R.domain, lam.R.codomain
        assert domain == lam.trace.tier(face, "outflow") and domain != lam.trace.tier(face, "inflow")
        assert codomain == lam.trace.tier(face, "inflow") and codomain != lam.trace.tier(face, "outflow")

    def test_the_domain_is_the_owners_outflow_on_a_nudged_fixture(self):
        r"""The domain is the owner's outflow set: a cosine of ``eps`` is genuine outflow, not tangential.

        Replaces ``test_the_domain_is_the_tangential_band_not_the_strict_compare`` (unit N02, ruling ``[ON02-2]``: the half-range is
        read exactly, ``c > 0``). The fixture is ``product(2, 4)`` with its 4 exactly-zero ``mu_x`` replaced by
        ``np.finfo(np.float64).eps``, strictly positive and below the retired band ``4 eps``; the nudge goes into the measure, so the
        trace space and the chain are both built from it.

        The teeth are the counts: the trace outflow tier at ``xmax`` has 6 ordinates and the chain's domain has 6 rows (the retired
        band read 2); the equality with ``half_range`` alone would be a tautology once the trace reads the owner. The first assertion
        is the activation guard.
        """
        eps = float(np.finfo(np.float64).eps)
        shipped = Quadrature.product(n_mu=2, n_phi=4)
        nodes = np.array(shipped.nodes, copy=True)
        nodes[nodes[:, 0] == 0.0, 0] = eps
        measure = DiscreteMeasure(nodes, shipped.weights, shipped.support, shipped.invariance_group, shipped.exactness)
        quad = Quadrature._on_fibration(measure, shipped.levels)

        odn = _signed_projection(quad, Face(0, +1))
        nudged = np.flatnonzero((odn > 0.0) & (odn < 4.0 * eps))
        assert nudged.size == 4, f"fixture not activated: cosines in (0, 4 eps) at {nudged.tolist()}"

        trace = _trace(quad, (Face(0, -1), Face(0, +1)))
        outflow = trace.kept_outflow(Face(0, +1))
        assert outflow.size == 6, f"the trace outflow tier has {outflow.size} ordinates at xmax, wanted 6: {outflow.tolist()}"
        assert set(nudged.tolist()) <= set(outflow.tolist()), "a cosine of eps is not read as outflow"

        lam = _Lambertian(trace, Face(0, +1))
        assert lam.gamma_plus.shape[0] == 6, f"the chain reads {lam.gamma_plus.shape[0]} rows, wanted 6"
        assert np.all(lam.cos_w > 0.0)
        out = lam.R.apply(np.ones((6, _NG)))
        assert np.all(np.isfinite(out)) and out.shape == (2, _NG)

        from orpheus.numerics.tangential import half_range

        assert tuple(outflow.tolist()) == tuple(half_range(quad, 0, sign=+1).outflow.indices)


# ─────────────────────────────────────────────────────────────────────
# B — cosine-weighted current conservation (L1)
# ─────────────────────────────────────────────────────────────────────


@pytest.mark.l1
class TestCosineWeightedCurrentConservation:
    r"""The current re-emitted on :math:`\Gamma_-` equals the one received on
    :math:`\Gamma_+`.

    .. math::

        J_- \;=\; \sum_{\Omega \in \Gamma_-} w\,|\Omega\cdot\hat n|\,
                  (R\psi)(\Omega)
        \;=\; \sum_{\Omega \in \Gamma_+} w\,|\Omega\cdot\hat n|\,\psi(\Omega)
        \;=\; J_+ ,

    i.e. a white face at :math:`\alpha = 1` returns exactly the partial current
    it received (Bell & Glasstone 1970 §1.5).

    ⭐ **Stronger than its counterpart next door.**
    ``test_the_chain_is_CONSERVATIVE_on_a_symmetric_quadrature`` drives
    :math:`\psi = \mathbf 1`, at which point the law collapses into its own
    activation guard (``cos_w_in.sum() == norm``) and the numerator carries no
    information. These rows drive a random positive :math:`\psi` and a strongly
    anisotropic one, so the cosine WEIGHTING is exercised and not merely the
    weight sum.

    Both reference sums are hand-spelled, so a face-convention flip reddens
    them; the quadrature's face symmetry is asserted inline as an activation
    guard rather than assumed (`[M]` it holds bit-identically on every
    quadrature × face pair in the tree, and a future asymmetric rule would make
    this operator genuinely non-conservative — which must red HERE, loudly,
    rather than be absorbed into a tolerance).
    """

    @staticmethod
    def _weights(quad, face):
        outflow, inflow = _half_traces(quad, face)
        w_plus = _cosine_weights(quad, outflow, face)
        w_minus = _cosine_weights(quad, inflow, face)
        np.testing.assert_allclose(
            w_plus.sum(), w_minus.sum(), rtol=1e-15,
            err_msg=(
                f"quadrature is not face-symmetric at {face}: the Γ₊ and Γ₋ "
                f"cosine-weighted weight sums differ, so a Lambertian face "
                f"cannot return the current it received."
            ),
        )
        return w_plus, w_minus

    @pytest.mark.parametrize("quad_factory,face", [c[1:] for c in _CASES], ids=_IDS)
    def test_the_reemitted_current_equals_the_received_current(
        self, quad_factory, face,
    ):
        """Random positive outflow — the numerator carries information."""
        quad = quad_factory()
        lam = _one_face(quad, face)
        w_plus, w_minus = self._weights(quad, face)

        rng = np.random.default_rng(_SEED)
        psi = rng.uniform(0.5, 1.5, size=lam.gamma_plus.shape)
        psi_in = np.asarray(lam.R.apply(psi))

        j_plus = (w_plus[:, None] * psi).sum(axis=0)
        j_minus = (w_minus[:, None] * psi_in).sum(axis=0)
        np.testing.assert_allclose(
            j_minus, j_plus, rtol=_CURRENT_RTOL,
            err_msg=f"J⁻ = {j_minus!r} vs J⁺ = {j_plus!r} on {face}",
        )

    def test_the_reemitted_current_with_a_strongly_anisotropic_input(self):
        r"""``exp(μ_z)·(μ_z + 2)``, per-group scaled — the one row where the
        cosine weighting is the dominant term rather than the weight sum.

        Also the only ``z``-axis conservation row, and the only one whose
        trailing (group) axis is non-degenerate, so a reduction that collapsed
        the group axis would be caught here rather than pass by symmetry.
        """
        quad = Quadrature.level_symmetric(6)
        face = Face(2, +1)
        lam = _one_face(quad, face)
        outflow, _ = _half_traces(quad, face)
        w_plus, w_minus = self._weights(quad, face)

        shape_field = np.exp(quad.mu_z) * (quad.mu_z + 2.0)
        psi = shape_field[outflow][:, None] * np.array([1.0, 3.0, 7.0])
        psi_in = np.asarray(lam.R.apply(psi))

        j_plus = (w_plus[:, None] * psi).sum(axis=0)
        j_minus = (w_minus[:, None] * psi_in).sum(axis=0)
        np.testing.assert_allclose(
            j_minus, j_plus, rtol=_CURRENT_RTOL,
            err_msg=f"J⁻ = {j_minus!r} vs J⁺ = {j_plus!r}",
        )


# ─────────────────────────────────────────────────────────────────────
# C — reciprocity, against the mirror face's own chain (L1)
# ─────────────────────────────────────────────────────────────────────


@pytest.mark.l1
class TestReciprocityAgainstTheMirrorFace:
    r"""The weighted adjoint of the Lambertian IS the Lambertian of the
    REVERSED face.

    With :math:`W_\pm = \operatorname{diag}(w\,|\Omega\cdot\hat n|)` on each
    half-trace,

    .. math::

        R^{*} \;=\; W_+^{-1} R^{\mathsf T} W_-
        \;=\; \mathbf 1_{\Gamma_+} \otimes
              \frac{w\,|\Omega\cdot\hat n|}{\operatorname{norm}_+}
              \bigg|_{\Gamma_-} ,

    which is the same form with the two half-traces exchanged — i.e. exactly
    the chain built on ``f.opposite``, whose :math:`\Gamma_+` IS this
    face's :math:`\Gamma_-`.

    ⭐ **Why this is not a restatement of the flagship gate next door.**
    ``test_the_WEIGHTED_adjoint_law_holds`` verifies that ``.H`` is
    *self-consistent* with the pairing; the first row here never touches ``.H``
    at all — its reference is a second production chain built from the OTHER
    face's data — so it is the one adjoint gate in the tree that is independent
    of the ``AdjointOperator`` machinery. The second row then closes the loop
    by measuring ``.H`` against it pointwise.
    """

    @staticmethod
    def _activate(lam, mirror):
        """The two preconditions, asserted rather than assumed."""
        face, opp = lam.face, mirror.face
        np.testing.assert_array_equal(
            lam.trace.kept_outflow(opp),
            lam.trace.kept_inflow(face),
            err_msg=f"Γ₊({opp}) is not Γ₋({face}); the mirror is not the adjoint's shape.",
        )
        np.testing.assert_array_equal(
            lam.trace.kept_inflow(opp),
            lam.trace.kept_outflow(face),
        )
        np.testing.assert_allclose(
            mirror.norm, lam.norm, rtol=1e-15,
            err_msg="the two faces' normalisations differ; reciprocity is not posed.",
        )
        # The two spaces carry the SAME ordinates and are still not equal:
        # the face is in the content of the spatial axis. This is the
        # reciprocity's cross-face content in one line.
        assert lam.gamma_minus != mirror.gamma_plus, (
            "Γ₋(f) compares EQUAL to Γ₊(f_opposite); a cross-face composition "
            "would then type-check while being wrong."
        )

    @pytest.mark.parametrize("quad_factory,face", [c[1:] for c in _CASES], ids=_IDS)
    def test_the_weighted_adjoint_is_the_mirror_face_kernel(
        self, quad_factory, face,
    ):
        r""":math:`\langle R\psi,\varphi\rangle_{\Gamma_-} =
        \langle \psi, R'\varphi\rangle_{\Gamma_+}` with :math:`R'` the reversed
        face's chain — no ``.H`` anywhere.
        """
        lam, mirror = _mirror_pair(quad_factory(), face)
        self._activate(lam, mirror)

        rng = np.random.default_rng(_SEED + 1)
        psi = rng.uniform(0.0, 1.0, size=lam.gamma_plus.shape)
        phi = rng.uniform(0.0, 1.0, size=lam.gamma_minus.shape)

        lhs = pair(lam.gamma_minus, lam.R.apply(psi), phi)
        rhs = pair(lam.gamma_plus, psi, mirror.R.apply(phi))
        assert lhs == pytest.approx(rhs, rel=_CURRENT_RTOL), (
            f"⟨Rψ,φ⟩_W₋ = {lhs!r} vs ⟨ψ,R'φ⟩_W₊ = {rhs!r}"
        )

    @pytest.mark.verifies("bc-response-factored-adjoint")
    @pytest.mark.parametrize("quad_factory,face", [c[1:] for c in _CASES], ids=_IDS)
    def test_H_is_pointwise_the_mirror_face_kernel(self, quad_factory, face):
        r"""``R.H`` and the reversed-face chain agree ELEMENTWISE.

        This is :eq:`bc-response-factored-adjoint`
        (:math:`R^{*} = G_+^{-1}R^{\mathsf T}G_-`) measured against an
        independently constructed production object, which is a different
        structural angle from both of its siblings: the dense-basis gate
        verifies :math:`R^{\mathsf T}` (Euclidean, not :math:`R^{*}`), and the
        weighted-law gate verifies :math:`R^{*}` through a pairing that already
        uses ``.H``. This row says what :math:`R^{*}` IS.

        `[M]` agreement is 0.0 – 1.4e-16 relative over the five cases. It is not
        bit-identical by construction: ``.H`` divides by :math:`G_+` where the
        mirror multiplies, a ``(g·x)/g`` round trip worth a couple of ULP.
        Dropping the metric from ``.H`` leaves the Euclidean
        :math:`(\cos w_+/\mathrm{norm}) \otimes \mathbf 1`, which is not
        proportional to this at all — an O(1) miss.
        """
        lam, mirror = _mirror_pair(quad_factory(), face)
        self._activate(lam, mirror)

        rng = np.random.default_rng(_SEED + 2)
        phi = rng.standard_normal(lam.gamma_minus.shape)

        expected = np.asarray(mirror.R.apply(phi))
        assert np.abs(expected).max() > 1e-3, (
            "the mirror kernel returned ~0 on this draw; the comparison below "
            "would be vacuous."
        )
        np.testing.assert_allclose(
            np.asarray(lam.R.H.apply(phi)), expected, rtol=_ADJOINT_RTOL,
        )


# ─────────────────────────────────────────────────────────────────────
# D — capability predicates (L0)
# ─────────────────────────────────────────────────────────────────────


@pytest.mark.l0
class TestCapabilityPredicates:
    def test_the_chain_is_adjointable_but_NOT_invertible(self):
        r"""INVERTED at G6.3 step 3, and half of it is gated nowhere else.

        The retired ``TestPredicates::test_apply_only`` asserted
        ``not is_adjointable and not is_invertible``. The first half now
        asserts the OPPOSITE of the contract — factoring supplied the transpose
        the welded operator withheld — and its replacement
        (``test_the_welded_operator_withheld_the_transpose_the_chain_supplies``)
        dies with the welded operator it names.

        The second half was never restated anywhere: :math:`R` is **rank one**,
        so it is not invertible *despite being square-shaped* — and it is
        square-shaped on every reachable fixture, which is exactly why the
        claim needs an assertion rather than an inference.
        """
        lam = _one_face(Quadrature.lebedev(11), Face(2, +1))
        assert lam.gamma_plus.shape == lam.gamma_minus.shape, (
            "activation: |Γ₊| != |Γ₋| here, so 'not invertible' would follow "
            "from the shape alone and the rank-one content would be untested."
        )
        assert lam.R.is_adjointable is True
        assert lam.R.is_invertible is False
        assert lam.C.is_adjointable is True and lam.B.is_adjointable is True


# ─────────────────────────────────────────────────────────────────────
# E — face realizability (L0)
# ─────────────────────────────────────────────────────────────────────


@pytest.mark.l0
class TestFaceRealizability:
    def test_a_z_face_on_a_slab_quadrature_is_a_rank_mismatch(self):
        r"""1-D Gauss-Legendre carries ``mu_z == zeros(N)``, so a ``z`` face is
        a RANK MISMATCH between the face layout and the cubature.

        RE-POSED onto its honest home. The retired row put this on
        ``AngularAverageOperator.from_quadrature``; the raise never came from
        the operator — it comes from
        :func:`~orpheus.numerics.trace.trace_space`, which reads the face's
        direction cosines, reached here through the builder that production uses. `[M]` message
        unchanged by the retirement.

        The positive control is the point of the second half: the SAME
        quadrature realizes its ``x`` faces, so the refusal is about the axis
        and not about the quadrature being unusable.
        """
        quad = Quadrature.gauss_legendre(8)
        with pytest.raises(ValueError, match="requires genuine mu_z"):
            _trace(quad, (Face(2, +1),))
        # Positive control — an x face on the same slab rule is fine.
        lam = _one_face(quad, Face(0, +1))
        assert lam.gamma_plus.shape[0] > 0


# ─────────────────────────────────────────────────────────────────────
# F — construction guards (L0)
# ─────────────────────────────────────────────────────────────────────


@pytest.mark.l0
class TestContractionGuards:
    r"""``cos_w`` must be the restriction to :math:`\Gamma_+`.

    MIGRATED from ``TestConstructionGuards``. The emission's two guards
    (non-positive ``norm``, empty codomain) are gated verbatim next door
    (``test_the_emission_refuses_a_degenerate_normalisation`` /
    ``..._an_empty_codomain``) and are NOT restated here. What is restated is
    the contraction's, because the version next door feeds it a synthetic
    ``[0.5, 0.0, 0.3]`` with no positive control — and `vv-principles`
    anti-#11: a guard tested only negatively validates the raising, not the
    invariant.
    """

    def test_a_real_masked_full_face_weight_vector_is_refused(self):
        """The pre-B3.4a shape, from a real quadrature, plus its control.

        A masked full-face ``cos_w`` — ``N`` entries zeroed off the outgoing
        hemisphere by a second classifier — is the defect the guard exists to
        name, so that is the input the negative feeds it, and the RESTRICTION
        of the same array is the positive control that the guard is not simply
        refusing everything.
        """
        quad = Quadrature.lebedev(17)
        face = Face(0, +1)
        outflow, _ = _half_traces(quad, face)
        odn = _signed_projection(quad, face)
        masked_full = np.where(odn > 0.0, np.asarray(quad.weights) * odn, 0.0)
        assert (masked_full == 0.0).any(), (
            "activation: the probe carries no zeros, so it is not the "
            "masked full-face shape the guard is aimed at."
        )

        with pytest.raises(ValueError, match="STRICTLY positive"):
            PartialCurrentOperator(masked_full)

        # Positive control: the restriction constructs cleanly and computes.
        restricted = PartialCurrentOperator(masked_full[outflow])
        assert restricted.apply(np.ones(outflow.size)) > 0.0

    @pytest.mark.parametrize(
        "bad,match",
        [
            (np.zeros((3, 2)), "must be 1-D"),
            (np.array([]), "empty"),
        ],
        ids=["two-dimensional", "empty"],
    )
    def test_a_malformed_weight_vector_is_refused(self, bad, match):
        """NET-NEW at the migration — the welded operator's ``ndim`` guard had
        no negative test and the successor's ``size == 0`` guard is new.

        Both are the same claim as the row above (``cos_w`` is the
        :math:`\\Gamma_+` restriction, so it is a non-empty 1-D vector); they
        are here because a retirement is the moment the successor's guards get
        the coverage the predecessor's never had.
        """
        with pytest.raises(ValueError, match=match):
            PartialCurrentOperator(bad)


# ─────────────────────────────────────────────────────────────────────
# G — the operator is decoupled from its inputs and outputs (L0)
# ─────────────────────────────────────────────────────────────────────


@pytest.mark.l0
class TestDecoupling:
    def test_mutating_the_source_weights_does_not_move_the_operator(self):
        """MIGRATED and strengthened from ``test_quadrature_reference_not_held``.

        The retired row asserted ``op._cos_w is not quad.weights`` — an
        identity check on a private attribute, which a shallow copy would also
        satisfy. The behavioural statement is that the operator's OUTPUT does
        not move when the caller's array does, and the chain adds a guarantee
        the welded operator did not have: the exposed view is read-only, so a
        consumer cannot reach in either.

        (The retired row's two ``hasattr(op, "quadrature")`` legs are dropped —
        API-smoke on attributes that never existed.)
        """
        source = np.array([1.0, 2.0, 3.0])
        contraction = PartialCurrentOperator(source)
        before = np.asarray(contraction.apply(np.ones(3)))

        source[0] = 1000.0
        np.testing.assert_array_equal(
            np.asarray(contraction.apply(np.ones(3))), before,
            err_msg="the operator aliased the caller's weight array.",
        )
        assert contraction.cos_w is not source
        with pytest.raises(ValueError, match="read-only"):
            contraction.cos_w[0] = 5.0

    def test_the_output_is_a_fresh_writeable_array(self):
        """Calling code may mutate the output without affecting later calls.

        Not cosmetic: :meth:`IsotropicEmissionOperator.apply` ends in
        ``np.broadcast_to(...).copy()``. Drop the ``copy()`` and every caller
        gets a NON-WRITEABLE stride-0 view of one scalar — this row reds on the
        write, before it can red on the value.
        """
        lam = _one_face(Quadrature.lebedev(5), Face(0, +1))
        psi = np.ones(lam.gamma_plus.shape)

        first = np.asarray(lam.R.apply(psi))
        assert first.flags.writeable, "the emitted array is a read-only view."
        first[0] = 999.0
        second = np.asarray(lam.R.apply(psi))
        assert not np.any(second == 999.0), (
            "a later apply saw the caller's mutation — the emission is "
            "handing out its own state."
        )


# ─────────────────────────────────────────────────────────────────────
# H — the shape contract (L0)
# ─────────────────────────────────────────────────────────────────────


@pytest.mark.l0
class TestShapeContract:
    def test_a_full_face_input_is_refused(self):
        r"""The whole face slot is NOT the domain.

        The un-migrated-caller threat: the shapes are plausible, the values
        would be silently wrong, and the guard is the only thing between them.
        Both wrong sizes land on the same message, so they are two inputs to
        one gate rather than two gates.
        """
        quad = Quadrature.lebedev(5)  # N = 14
        lam = _one_face(quad, Face(0, +1))
        n_plus = lam.gamma_plus.shape[0]
        assert n_plus < quad.n_ordinates  # activation: the two shapes differ

        for n_rows in (int(quad.n_ordinates), n_plus + 1):
            with pytest.raises(ValueError, match=r"PartialCurrentOperator\.apply \(\|Γ₊\|\).*leading shape"):
                lam.R.apply(np.ones((n_rows, _NG)))

    def test_trailing_axes_pass_through_and_the_emission_is_isotropic(self):
        r"""``(|Γ₊|, 5, 3) → (|Γ₋|, 5, 3)``, every leading-axis slice equal.

        The row count is asserted against the CODOMAIN, never against
        ``psi.shape``: `[M]` ``|Γ₊| == |Γ₋|`` on every quadrature × face pair in
        the tree, so ``result.shape == psi.shape`` sits inside the shape
        functional's invariance group (``vv`` Mode 12) and would stay green
        under a codomain that echoed the domain.
        :meth:`test_the_codomain_size_follows_n_inflow_not_the_input` breaks
        that degeneracy directly.
        """
        lam = _one_face(Quadrature.lebedev(11), Face(0, +1))
        rng = np.random.default_rng(_SEED + 3)
        psi = rng.uniform(0.0, 1.0, size=(lam.gamma_plus.shape[0], 5, 3))

        result = np.asarray(lam.R.apply(psi))
        assert result.shape == (lam.gamma_minus.shape[0], 5, 3)
        for row in range(result.shape[0]):
            np.testing.assert_allclose(result[row], result[0], rtol=1e-14)

    def test_the_codomain_size_follows_n_inflow_not_the_input(self):
        r"""The number of emitted rows comes from the CODOMAIN datum.

        The anti-Mode-12 leg of the shape contract, and the only row in either
        module that breaks the ``|Γ₊| == |Γ₋|`` coincidence: no
        quadrature-built chain can distinguish "emits :math:`|\Gamma_-|` rows"
        from "echoes its input's leading axis", so the halves have to be made
        unequal by hand.
        """
        chain = IsotropicEmissionOperator(6.0, 5) @ PartialCurrentOperator(
            np.array([1.0, 2.0, 3.0])
        )
        out = np.asarray(chain.apply(np.array([1.0, 1.0, 1.0])))
        assert out.shape == (5,), (
            f"emitted {out.shape[0]} rows for a 3-row input with |Γ₋| = 5 — "
            f"the codomain is echoing the domain."
        )
        np.testing.assert_allclose(out, 1.0, rtol=1e-14)
