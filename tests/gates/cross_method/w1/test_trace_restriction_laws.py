r"""G06e: the restriction onto a view and its adjoint (N06, spec 7.7 row G06e; D3, D4).

On cart2d/``product(4,4)`` (8 tangential ordinates per x face): ``R = TraceRestrictionOperator.onto(view, summand)`` satisfies ``R E = id`` on the view, ``R.H = E`` under the diagonal face form
and ``E R`` is the projector that zeroes the other half and the tangential rows; its shapes are ``(|indices|, ng, *face_shape)``. The ``onto`` refusals: a view of ``ymin`` against ``summand(xmin)``
is refused by ``Factor`` ("needs the quotient by its kernel"), a view of ``xmax`` by ``onto``'s own equality check (its sentence is written at the build and the specification fixes no fragment, so the row pins the exception class). The ERR-077 row uses the index constructor and pins
``'same extent,'`` (an unconditional ``raise``, so it runs under ``-O``).

The summand and its views are built by hand (``_trace_gate_fixtures.hand_summand``, ``view_of``) because ``numerics.trace`` does not exist at step (1). First red on the base: the ``onto`` rows are
import-only (``TraceRestrictionOperator.onto`` does not exist); the ERR-077 row's first red is behavioural: today the index constructor ACCEPTS the pair ``(summand(xmin), view of ymin)`` (3 of 3 views
constructed, ``getattr(space, "ordinate_indices", None)`` reads ``None`` on a tensor view). Mutations: transpose the scatter; read the restriction by ``getattr(space, "ordinate_indices", None)``
(reds the ERR-077 row); skip the equality check in ``onto`` (reds the ``xmax`` row).
"""

from __future__ import annotations

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _trace_gate_fixtures as g
from orpheus.geometry.face import Face

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_snapshot_harness.py")]

NG = 2


def _setup():
    mesh, q = g.cart2d(), g.rule("product(4,4)")
    out = {}
    for key in (Face(0, -1), Face(0, +1), Face(1, -1)):
        positions, shape = g.cart2d_face_positions(mesh, key)
        summand = g.hand_summand(q, key, positions, shape, NG)
        axis_index, sign = g.hand_face_axis_and_sign(key)
        outflow = g.hand_outflow(q, key)
        out[key] = (summand, g.view_of(summand, outflow), outflow)
    return q, out


def test_onto_satisfies_the_restriction_laws_on_the_x_face() -> None:
    from orpheus.numerics.elementary_operators import TraceRestrictionOperator

    q, s = _setup()
    summand, view, outflow = s[Face(0, -1)]
    R = TraceRestrictionOperator.onto(view, summand)
    n = summand.shape[0]
    if tuple(R.codomain.shape) != (len(outflow), NG, 2):
        pytest.fail(f"the restriction's codomain shape is {tuple(R.codomain.shape)}, expected {(len(outflow), NG, 2)}")
    rng = np.random.default_rng(3)
    y = rng.standard_normal(tuple(view.shape))
    x = rng.standard_normal(tuple(summand.shape))
    E = R.H
    if not np.array_equal(R.apply(E.apply(y)), y):
        pytest.fail("R E != id on the view")
    # E R zeroes every row outside the outflow set, tangential rows included, and keeps the outflow rows.
    projected = E.apply(R.apply(x))
    keep = np.zeros(n, dtype=bool)
    keep[list(outflow)] = True
    if np.any(projected[~keep] != 0.0) or not np.array_equal(projected[keep], x[keep]):
        pytest.fail("E R is not the projector onto the outflow rows")
    # R.H = E under the diagonal face form |c| w: <R x, y>_view = <x, E y>_summand, computed with hand weights.
    w = g.hand_flat_weight(q, Face(0, -1), tuple(summand.shape)).reshape(summand.shape)
    wv = w[list(outflow)]
    left = float(np.sum(wv * R.apply(x) * y))
    right = float(np.sum(w * x * E.apply(y)))
    if abs(left - right) > 1e-13 * max(abs(left), abs(right), 1.0):
        pytest.fail(f"R.H is not the face-form adjoint: {left} against {right}")


def test_onto_refuses_a_view_whose_kernel_the_summand_cannot_restrict_to() -> None:
    from orpheus.numerics.elementary_operators import TraceRestrictionOperator

    _, s = _setup()
    with pytest.raises(ValueError, match="needs the quotient by its kernel"):
        TraceRestrictionOperator.onto(s[Face(1, -1)][1], s[Face(0, -1)][0])


def test_onto_refuses_the_view_of_another_face_with_the_same_indices() -> None:
    from orpheus.numerics.elementary_operators import TraceRestrictionOperator

    _, s = _setup()
    accepted = TraceRestrictionOperator.onto(s[Face(0, -1)][1], s[Face(0, -1)][0])
    if accepted is None:
        pytest.fail("onto refuses the face's own view")
    with pytest.raises(ValueError):
        TraceRestrictionOperator.onto(s[Face(0, +1)][1], s[Face(0, -1)][0])


@pytest.mark.catches("ERR-077")
def test_the_index_constructor_refuses_a_codomain_view_of_another_face() -> None:
    from orpheus.numerics.elementary_operators import TraceRestrictionOperator

    _, s = _setup()
    summand, _, outflow = s[Face(0, -1)]
    with pytest.raises(ValueError, match="same extent,"):
        TraceRestrictionOperator(np.asarray(outflow), n_total=summand.shape[0], axis=0, domain=summand, codomain=s[Face(1, -1)][1])


def test_onto_gathers_along_the_angular_slot_of_a_summand_whose_angular_slot_is_not_leading() -> None:
    """A summand ordered ``<energy, angular, spatial>`` is a legal space: ``onto`` reads the slot by its label, so the gather lands on the angular rows, not on the energy rows."""
    from orpheus.numerics.elementary_operators import TraceRestrictionOperator
    from orpheus.numerics.space import TensorSpace

    q, s = _setup()
    summand, _view, outflow = s[Face(0, -1)]
    n = int(summand.factor("angular").axis.shape[0])
    moved = TensorSpace.of_axes(g.hand_energy_factor(n), summand.factor("angular"), summand.factor("spatial"))
    view = moved.restricted_on("angular", tuple(int(i) for i in outflow))
    R = TraceRestrictionOperator.onto(view, moved)
    x = np.random.default_rng(4).standard_normal(tuple(moved.shape))
    got = np.ascontiguousarray(R.apply(x))
    want = np.ascontiguousarray(x[:, list(outflow), :])
    if got.shape != want.shape or got.tobytes() != want.tobytes():
        pytest.fail("onto of an <energy, angular, spatial> summand does not gather the angular rows")


@pytest.mark.catches("ERR-077")
@pytest.mark.parametrize("rule_name", ["gauss_legendre(4)", "product(4,4)", "lebedev(17)"])
def test_the_index_constructor_refuses_a_gather_whose_rows_differ_from_the_codomains_in_one_row(rule_name: str) -> None:
    """ERR-077, same extent and DIFFERENT rows: the gather's index array and the codomain view's stored restriction are two objects whose
    agreement the extent check cannot see, so the constructor compares them elementwise. The gather is the honest outflow rows with the last row
    moved by one; the codomain is the face's own outflow view. The honest pair constructs (the positive control)."""
    from orpheus.numerics.elementary_operators import TraceRestrictionOperator
    from orpheus.numerics.quadrature import Quadrature

    q = {"gauss_legendre(4)": lambda: Quadrature.gauss_legendre(4), "product(4,4)": lambda: g.rule("product(4,4)"), "lebedev(17)": lambda: g.rule("lebedev(17)")}[rule_name]()
    positions, shape = g.cart2d_face_positions(g.cart2d(), Face(0, -1))
    summand = g.hand_summand(q, Face(0, -1), positions, shape, NG)
    outflow = g.hand_outflow(q, Face(0, -1))
    view = g.view_of(summand, outflow)
    honest = np.asarray(outflow, dtype=np.intp)
    shifted = honest.copy()
    shifted[-1] += 1
    with pytest.raises(ValueError, match="same extent,"):
        TraceRestrictionOperator(shifted, n_total=summand.shape[0], axis=0, domain=summand, codomain=view)
    TraceRestrictionOperator(honest, n_total=summand.shape[0], axis=0, domain=summand, codomain=view)


# ── the negative legs of the hand-built dishonest pairs (N06 W48; the rows the first re-posing dropped, qa-A A1) ──

_RULES = ["gauss_legendre(4)", "product(4,4)", "lebedev(17)"]


def _rule(rule_name: str):
    from orpheus.numerics.quadrature import Quadrature

    return {"gauss_legendre(4)": lambda: Quadrature.gauss_legendre(4), "product(4,4)": lambda: g.rule("product(4,4)"), "lebedev(17)": lambda: g.rule("lebedev(17)")}[rule_name]()


def _xmin(q):
    r"""``(summand, outflow indices, view)`` of the face ``xmin`` of cart2d under ``q``, by hand."""
    positions, shape = g.cart2d_face_positions(g.cart2d(), Face(0, -1))
    summand = g.hand_summand(q, Face(0, -1), positions, shape, NG)
    outflow = g.hand_outflow(q, Face(0, -1))
    return summand, outflow, g.view_of(summand, outflow)


@pytest.mark.catches("ERR-077")
@pytest.mark.parametrize("rule_name", _RULES)
def test_the_index_constructor_refuses_a_view_cut_from_an_axis_on_another_index_set_with_the_same_indices(rule_name: str) -> None:
    r"""The parent comparison of ``_check_codomain_rows`` (ERR-077), re-posed at N12 C3 (#794, Q19, Q23): the restriction names its parent's INDEX SET (its points and support, not its weighting), so a codomain whose
    restriction keeps the SAME rows but was cut from an axis on another index set (a counting set of the same size and form, no rule's points) is refused with the sentence naming "another angular axis". The
    honest pair constructs (the positive control) and the rows comparison, which this pair passes, does not fire: the only difference is the parent's index set. A view cut from the same points under another
    WEIGHTING (the rule's weights scaled by 1.01, so the face form ``|c| w`` differs) is no longer the raw constructor's refusal (it names the same index set): it is admitted here and refused by ``onto``, which
    compares the view with the summand restricted at the view's own indices (``ELEGANCE-DEBT[guard]`` #761 is the retirement)."""

    from orpheus.numerics.axis import Axis
    from orpheus.numerics.elementary_operators import TraceRestrictionOperator
    from orpheus.numerics.factor import Factor
    from orpheus.numerics.measure import DiscreteMeasure
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.numerics.space import TensorSpace

    q = _rule(rule_name)
    summand, outflow, view = _xmin(q)
    honest = np.asarray(outflow, dtype=np.intp)
    TraceRestrictionOperator(honest, n_total=summand.shape[0], axis=0, domain=summand, codomain=view)

    angular = summand.factor("angular")
    counting = Axis.on_finite_set("angular", angular.axis.shape, angular.axis.form)
    other = TensorSpace.of_axes(
        Factor(counting, angular.variance, angular.sk), *[summand.factor(label) for label in summand.labels if label != "angular"],
    )
    with pytest.raises(ValueError, match="another angular axis"):
        TraceRestrictionOperator(honest, n_total=summand.shape[0], axis=0, domain=summand, codomain=g.view_of(other, outflow))

    scaled = DiscreteMeasure(q.nodes, np.asarray(q.weights) * 1.01, q.support, q.invariance_group, q.exactness)
    reweighted = Quadrature._on_fibration(scaled, q.levels)
    other_summand, other_outflow, other_view = _xmin(reweighted)
    if tuple(other_outflow) != tuple(outflow):
        pytest.fail("the scaled rule changed the outflow rows: the pair would be refused by the rows comparison")
    TraceRestrictionOperator(honest, n_total=summand.shape[0], axis=0, domain=summand, codomain=other_view)  # admitted: the same index set
    with pytest.raises(ValueError):
        TraceRestrictionOperator.onto(other_view, summand)  # refused by onto's whole-summand comparison


@pytest.mark.parametrize("rule_name", _RULES)
def test_the_two_halves_of_one_face_do_not_compose(rule_name: str) -> None:
    r"""``gamma_+ @ gamma_-``: the codomain of ``gamma_-`` is ``Gamma_-(f)``, not the ``Gamma(f)`` that ``gamma_+`` acts on, so the chain does not connect (the ROLE, not the face, fails to match). The positive control:
    ``gamma_+ @ E_+`` composes (its codomain is the view the other end starts from)."""
    from orpheus.numerics.elementary_operators import TraceRestrictionOperator

    q = _rule(rule_name)
    summand, outflow, out_view = _xmin(q)
    inflow = g.hand_inflow(q, Face(0, -1))
    gamma_out = TraceRestrictionOperator.onto(out_view, summand)
    gamma_in = TraceRestrictionOperator.onto(g.view_of(summand, inflow), summand)
    if not g.composes(gamma_out, gamma_out.H):
        pytest.fail("the positive control gamma_+ @ E_+ does not compose")
    if g.composes(gamma_out, gamma_in):
        pytest.fail("gamma_+ @ gamma_- composed: the two halves of one face connect")


@pytest.mark.catches("ERR-077")
@pytest.mark.parametrize("rule_name", _RULES)
def test_a_codomain_of_the_wrong_extent_is_refused(rule_name: str) -> None:
    r"""The extent leg of ``_checked_space`` alone: a gather of the outflow rows bound to the FULL tier as its codomain (no restricted angular axis, so the rows comparison has nothing to
    read, and the extent of the angular slot differs from the number of rows) is refused with "along axis 0". The honest codomain constructs. Mutation: the extent check removed."""
    from orpheus.numerics.elementary_operators import TraceRestrictionOperator

    q = _rule(rule_name)
    summand, outflow, view = _xmin(q)
    honest = np.asarray(outflow, dtype=np.intp)
    TraceRestrictionOperator(honest, n_total=summand.shape[0], axis=0, domain=summand, codomain=view)
    with pytest.raises(ValueError, match="along axis 0"):
        TraceRestrictionOperator(honest, n_total=summand.shape[0], axis=0, domain=summand, codomain=summand)


@pytest.mark.parametrize("rule_name", _RULES)
def test_the_hilbert_adjoint_applies_the_metric_of_a_foreign_codomain(rule_name: str) -> None:
    r"""The metric is APPLIED by ``.H``; on the honest pair it merely cancels. Positive leg: on the honest pair ``.H`` equals the bare transpose to 2 ulp (the cancellation
    ``(g y)/g``). Negative leg: the same gather bound to a codomain of the same extent whose form is the view's own times 3 (a declared space, no restriction, so it is no other
    check's refusal) moves ``.H`` away from the transpose by a relative amount above 0.1 (O(1), against the 2 ulp). Mutation: ``adjoint`` returning ``self.dual()``, which ignores the metric,
    leaves the negative leg at 0."""
    from orpheus.numerics.elementary_operators import TraceRestrictionOperator
    from orpheus.numerics.factor import Kind, Variance
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.space import TensorSpace
    from tests.gates.numerics._declared_support import leading_aligned

    q = _rule(rule_name)
    summand, outflow, view = _xmin(q)
    honest = TraceRestrictionOperator.onto(view, summand)
    y = np.random.default_rng(20260804).standard_normal(tuple(view.shape))
    np.testing.assert_array_almost_equal_nulp(honest.H.apply(y), honest.apply_transpose(y), nulp=2)
    weights = np.asarray(view.apply_metric(np.ones(tuple(view.shape))), dtype=float) * 3.0
    foreign = TensorSpace.declared("foreign", tuple(view.shape), Variance(Kind.FUNCTION, VarianceChart.DENSITY), form=leading_aligned(weights, tuple(view.shape)))
    rebound = TraceRestrictionOperator(np.asarray(outflow, dtype=np.intp), n_total=summand.shape[0], axis=0, domain=summand, codomain=foreign)
    hilbert, euclidean = rebound.H.apply(y), rebound.apply_transpose(y)
    relative = float(np.abs(hilbert - euclidean).max() / np.abs(euclidean).max())
    if not relative > 0.1:
        pytest.fail(f"a x3 foreign metric shifted the adjoint by only {relative:.2e} relative: the metric is not applied")
