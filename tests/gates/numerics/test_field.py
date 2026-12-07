r"""Foundation tests for the L1 :class:`~orpheus.numerics.field.Field` ABC.

Pins the algebraic contract that every Depth-B typed field inherits
unchanged:

* Same-class + same-space addition / subtraction / negation return
  the same concrete subclass.
* Cross-class arithmetic raises ``TypeError`` (the Layer 1 gate —
  the runtime dimensional defense; runs in both ``pytest`` and
  ``python -O -m pytest``). Under View-G (issues #205 / #207) units
  live on the field role-leaf, not the space, so class identity *is*
  units identity.
* Cross-space arithmetic raises ``ValueError`` even within the same
  class (different shapes or names).
* Scalar multiplication / division / unary negation preserve class
  identity and space.
* :meth:`~Field.inner_product` reads the space's metric (Euclidean
  default; weighted when the space's factors carry a diagonal form).
* Direct instantiation of the abstract :class:`Field` is rejected.
* ``values.shape`` is validated against ``space.shape`` at
  construction.

These tests use a test-local concrete subclass ``_DummyField`` because
:class:`Field` is abstract by design. The concrete production fields
(``ScalarFlux``, ``AngularFlux``, …) are migrated to inherit from
:class:`Field` in later Depth-B steps (D-D through D-H) and carry
their own tests in ``tests/gates/transport/fields/``.

See ``.claude/plans/depth_b_field_on_function_space.md`` §3.2 for the
ABC spec and §7.1 for the test inventory; the View-G dimensional-
enforcement story (units live on the field role-leaf, not the space)
is in the field-vocabulary plan (issues #205 / #201).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pytest

from orpheus.numerics.field import Field
from orpheus.numerics.space import FunctionSpace
from orpheus.numerics.axis import Declared, Modal
from orpheus.numerics.factor import Factor, Kind, Variance
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.space import TensorSpace
from orpheus.numerics.metric import DiagonalMetric


# ─────────────────────────────────────────────────────────────────────
# Test fixtures: concrete subclasses.
# ─────────────────────────────────────────────────────────────────────


@dataclass(frozen=True, eq=False, kw_only=True)
class _DummyField(Field):
    """Minimal concrete subclass — no fields beyond Field's (values, space).

    Used to exercise the ABC's algebra in isolation, without dragging
    in any L2 transport field's added machinery.
    """


@dataclass(frozen=True, eq=False, kw_only=True)
class _OtherDummyField(Field):
    """A distinct concrete subclass with the same field signature as
    ``_DummyField``.

    The class identity invariant rejects cross-class arithmetic even
    when shape and units agree.
    """


@dataclass(frozen=True, eq=False, kw_only=True)
class _RichField(Field):
    """A concrete subclass that adds a non-defaulted extra field.

    Verifies that ``dataclasses.replace`` correctly propagates extra
    fields through the dunder algebra without manual override. The
    extra ``tag: str`` simulates the mesh / boundary / history fields
    that the L2 types will carry.
    """

    tag: str


# ─────────────────────────────────────────────────────────────────────
# Construction-time validation
# ─────────────────────────────────────────────────────────────────────


@pytest.mark.foundation
def test_field_is_abstract_direct_instantiation_rejected():
    """The ABC itself MUST refuse direct instantiation."""
    sp = TensorSpace.declared("dummy", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    with pytest.raises(TypeError, match="abstract"):
        Field(values=np.zeros(3), space=sp)


@pytest.mark.foundation
def test_field_post_init_validates_shape_mismatch():
    sp = TensorSpace.declared("dummy", (3, 2), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    with pytest.raises(ValueError, match="does not match space.shape"):
        _DummyField(values=np.zeros(5), space=sp)


@pytest.mark.foundation
def test_field_post_init_accepts_matching_shape():
    sp = TensorSpace.declared("dummy", (2, 3), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    f = _DummyField(values=np.zeros((2, 3)), space=sp)
    assert f.values.shape == (2, 3)
    assert f.space is sp


# ─────────────────────────────────────────────────────────────────────
# Same-class, same-space algebra
# ─────────────────────────────────────────────────────────────────────


@pytest.mark.foundation
def test_addition_returns_same_class_and_space():
    sp = TensorSpace.declared("dummy", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    a = _DummyField(values=np.array([1.0, 2.0, 3.0]), space=sp)
    b = _DummyField(values=np.array([10.0, 20.0, 30.0]), space=sp)
    c = a + b
    assert type(c) is _DummyField
    assert c.space is sp
    np.testing.assert_array_equal(c.values, [11.0, 22.0, 33.0])


@pytest.mark.foundation
def test_subtraction_returns_same_class_and_space():
    sp = TensorSpace.declared("dummy", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    a = _DummyField(values=np.array([10.0, 20.0, 30.0]), space=sp)
    b = _DummyField(values=np.array([1.0, 2.0, 3.0]), space=sp)
    c = a - b
    assert type(c) is _DummyField
    np.testing.assert_array_equal(c.values, [9.0, 18.0, 27.0])


@pytest.mark.foundation
def test_negation_returns_same_class():
    sp = TensorSpace.declared("dummy", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    a = _DummyField(values=np.array([1.0, -2.0, 3.0]), space=sp)
    c = -a
    assert type(c) is _DummyField
    np.testing.assert_array_equal(c.values, [-1.0, 2.0, -3.0])


@pytest.mark.foundation
def test_scalar_multiplication_left_and_right():
    sp = TensorSpace.declared("dummy", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    a = _DummyField(values=np.array([1.0, 2.0, 3.0]), space=sp)
    left = 2.5 * a
    right = a * 2.5
    assert type(left) is _DummyField
    assert type(right) is _DummyField
    np.testing.assert_array_equal(left.values, [2.5, 5.0, 7.5])
    np.testing.assert_array_equal(right.values, [2.5, 5.0, 7.5])


@pytest.mark.foundation
def test_scalar_division():
    sp = TensorSpace.declared("dummy", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    a = _DummyField(values=np.array([2.0, 4.0, 8.0]), space=sp)
    c = a / 2.0
    assert type(c) is _DummyField
    np.testing.assert_array_equal(c.values, [1.0, 2.0, 4.0])


# ─────────────────────────────────────────────────────────────────────
# Cross-class rejection (Layer 1 gate)
# ─────────────────────────────────────────────────────────────────────


@pytest.mark.foundation
def test_cross_class_addition_rejected():
    """Layer 1: ``type(self) is not type(other)`` raises TypeError.

    Even when ``space``, ``values.shape``, and ``units`` agree, two
    distinct Field subclasses MUST NOT add. Per plan §3.2:
    "Cross-class arithmetic (even with matching units) requires an
    explicit named composition."
    """
    sp = TensorSpace.declared("dummy", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    a = _DummyField(values=np.zeros(3), space=sp)
    b = _OtherDummyField(values=np.zeros(3), space=sp)
    with pytest.raises(TypeError, match="same-class partner"):
        _ = a + b


@pytest.mark.foundation
def test_cross_class_subtraction_rejected():
    sp = TensorSpace.declared("dummy", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    a = _DummyField(values=np.zeros(3), space=sp)
    b = _OtherDummyField(values=np.zeros(3), space=sp)
    with pytest.raises(TypeError, match="same-class partner"):
        _ = a - b


@pytest.mark.foundation
def test_cross_class_addition_rejected_on_shared_space():
    """The class-identity gate is units-independent.

    Two subclasses sharing the *same* geometric space (hence, under
    View-G, the same would-be units) MUST still refuse to add. This
    pins the "same units gives PERMISSION but not MEANING" semantics —
    same units is necessary-but-not-sufficient; class identity is what
    carries the physical kind. (Units are a role-leaf class constant,
    not a space property — issues #205 / #207.)
    """
    sp = TensorSpace.declared("dummy", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    a = _DummyField(values=np.zeros(3), space=sp)
    b = _OtherDummyField(values=np.zeros(3), space=sp)
    with pytest.raises(TypeError, match="same-class partner"):
        _ = a + b


# ─────────────────────────────────────────────────────────────────────
# Cross-space rejection (within same class)
# ─────────────────────────────────────────────────────────────────────


@pytest.mark.foundation
def test_cross_space_addition_rejected_on_shape_mismatch():
    sp_a = TensorSpace.declared("dummy", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    sp_b = TensorSpace.declared("dummy", (4,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    a = _DummyField(values=np.zeros(3), space=sp_a)
    b = _DummyField(values=np.zeros(4), space=sp_b)
    with pytest.raises(ValueError, match="equal space"):
        _ = a + b


@pytest.mark.foundation
def test_cross_space_addition_rejected_on_name_mismatch():
    sp_a = TensorSpace.declared("dummy_a", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    sp_b = TensorSpace.declared("dummy_b", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    a = _DummyField(values=np.zeros(3), space=sp_a)
    b = _DummyField(values=np.zeros(3), space=sp_b)
    with pytest.raises(ValueError, match="equal space"):
        _ = a + b


# ─────────────────────────────────────────────────────────────────────
# Diagnostics: linf, l2, inner_product, copy
# ─────────────────────────────────────────────────────────────────────


@pytest.mark.foundation
def test_linf_returns_max_absolute_value():
    sp = TensorSpace.declared("dummy", (4,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    a = _DummyField(values=np.array([1.0, -3.0, 2.0, -0.5]), space=sp)
    assert a.linf == pytest.approx(3.0)


@pytest.mark.foundation
def test_l2_reads_space_metric_euclidean():
    sp = TensorSpace.declared("dummy", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    a = _DummyField(values=np.array([1.0, 2.0, 2.0]), space=sp)
    # Euclidean ‖a‖₂ = √(1 + 4 + 4) = 3.
    assert a.l2 == pytest.approx(3.0)


@pytest.mark.foundation
def test_l2_reads_space_metric_weighted():
    w = np.array([1.0, 2.0, 3.0])
    sp = TensorSpace.declared("dummy", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY), form=DiagonalMetric(w))
    a = _DummyField(values=np.array([1.0, 1.0, 1.0]), space=sp)
    # ‖a‖_w = √(1·1 + 2·1 + 3·1) = √6.
    assert a.l2 == pytest.approx(np.sqrt(6.0))


@pytest.mark.foundation
def test_inner_product_euclidean_default():
    sp = TensorSpace.declared("dummy", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    a = _DummyField(values=np.array([1.0, 2.0, 3.0]), space=sp)
    b = _DummyField(values=np.array([4.0, 5.0, 6.0]), space=sp)
    # 1·4 + 2·5 + 3·6 = 32.
    assert a.inner_product(b) == pytest.approx(32.0)


@pytest.mark.foundation
def test_inner_product_rejects_cross_class():
    sp = TensorSpace.declared("dummy", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    a = _DummyField(values=np.zeros(3), space=sp)
    b = _OtherDummyField(values=np.zeros(3), space=sp)
    with pytest.raises(TypeError, match="same-class partner"):
        _ = a.inner_product(b)


@pytest.mark.foundation
def test_copy_returns_independent_ndarray():
    sp = TensorSpace.declared("dummy", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    a = _DummyField(values=np.array([1.0, 2.0, 3.0]), space=sp)
    b = a.copy()
    assert type(b) is _DummyField
    assert b.space is sp
    np.testing.assert_array_equal(a.values, b.values)
    # Mutating one must not affect the other. The ABC is frozen, but
    # the underlying ndarray is owned per instance.
    b.values[0] = 99.0
    assert a.values[0] == 1.0


# ─────────────────────────────────────────────────────────────────────
# Subclass with extra fields — replace() propagation
# ─────────────────────────────────────────────────────────────────────


@pytest.mark.foundation
def test_subclass_with_extra_field_propagates_through_addition():
    """Subclasses that add fields (e.g. ``tag``, future ``mesh``)
    MUST have those fields preserved across dunder arithmetic
    without manual override. ``dataclasses.replace`` handles this
    automatically when ``kw_only=True``.
    """
    sp = TensorSpace.declared("rich", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    a = _RichField(values=np.array([1.0, 2.0, 3.0]), space=sp, tag="alpha")
    b = _RichField(values=np.array([10.0, 20.0, 30.0]), space=sp, tag="alpha")
    c = a + b
    assert type(c) is _RichField
    assert c.tag == "alpha"
    assert c.space is sp
    np.testing.assert_array_equal(c.values, [11.0, 22.0, 33.0])


@pytest.mark.foundation
def test_subclass_with_extra_field_propagates_through_scalar_mul():
    sp = TensorSpace.declared("rich", (2,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    a = _RichField(values=np.array([1.0, 2.0]), space=sp, tag="beta")
    c = 3.0 * a
    assert type(c) is _RichField
    assert c.tag == "beta"
    np.testing.assert_array_equal(c.values, [3.0, 6.0])


@pytest.mark.foundation
def test_subclass_with_extra_field_propagates_through_negation_and_copy():
    sp = TensorSpace.declared("rich", (2,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    a = _RichField(values=np.array([1.0, 2.0]), space=sp, tag="gamma")
    neg = -a
    cp = a.copy()
    assert type(neg) is _RichField and neg.tag == "gamma"
    assert type(cp) is _RichField and cp.tag == "gamma"
    np.testing.assert_array_equal(neg.values, [-1.0, -2.0])
    np.testing.assert_array_equal(cp.values, [1.0, 2.0])


@pytest.mark.foundation
def test_where_largest_locates_the_peak():
    """where_largest(k) returns the k index tuples of largest |values|,
    largest first — the per-entry magnitude map (promoted from the retired
    displacement diagnostics surface at campaign 1 CS3, 2026-08-19)."""
    rng = np.random.default_rng(7)
    values = rng.normal(size=(4, 3, 5))
    field = _DummyField(
        values=values, space=TensorSpace.declared("map", (4, 3, 5), Variance(Kind.FUNCTION, VarianceChart.DENSITY)),
    )
    flat = np.abs(values)
    peak = tuple(int(i) for i in np.unravel_index(int(flat.argmax()), flat.shape))
    got = field.where_largest(1)
    if got[0] != peak:
        raise AssertionError(f"where_largest peak {got[0]} != argmax {peak}")
    top3 = field.where_largest(3)
    if len(top3) != 3:
        raise AssertionError("where_largest(3) did not return 3 indices")
    mags = [flat[t] for t in top3]
    if mags != sorted(mags, reverse=True):
        raise AssertionError(f"where_largest(3) not largest-first: {mags}")


@pytest.mark.foundation
def test_principal_bulk_leaf_of_a_leaf_is_itself():
    """A leaf is its own convergence-diagnostic carrier (CS3-R: each carrier
    answers ``principal_bulk_leaf`` for itself — a composite names its
    interior, a coupled block vector its first system's — so the iteration
    layer reads one property and no carrier anatomy)."""
    field = _DummyField(
        values=np.ones((2, 3)), space=TensorSpace.declared("leaf", (2, 3), Variance(Kind.FUNCTION, VarianceChart.DENSITY)),
    )
    if field.principal_bulk_leaf is not field:
        raise AssertionError("a leaf field must be its own principal bulk leaf")


# ─────────────────────────────────────────────────────────────────────
# The positive-cone membership predicate (campaign 1 CS3 step 4).
# K = {v ≥ 0} as an element PREDICATE — the coefficient-field cone
# doctrine (cone = property, not constructor invariant), now on Field.
# ─────────────────────────────────────────────────────────────────────


def _cone_field(values):
    arr = np.asarray(values, dtype=float)
    return _DummyField(values=arr, space=TensorSpace.declared("cone", arr.shape, Variance(Kind.FUNCTION, VarianceChart.DENSITY)))


@pytest.mark.foundation
def test_cone_apex_is_the_additive_identity():
    """The zero field is IN K (the cone contains its apex) — and it is the
    same object §4.1(d) proved is V's additive identity: apex and origin
    coincide, the exact statement the retired no-origin doctrine denied."""
    zero = _cone_field(np.zeros((2, 3)))
    if zero.cone_violations() != []:
        raise AssertionError("the zero field is not in K — the apex is missing")


@pytest.mark.foundation
def test_cone_closed_under_add_and_nonneg_scaling_not_under_difference():
    """K is closed under + and λ≥0·; NOT under − or λ<0· — the boundary of
    the cone is exactly why membership must be a predicate, never a type."""
    a = _cone_field([[1.0, 0.5], [2.0, 0.0]])
    b = _cone_field([[0.25, 1.5], [0.0, 3.0]])
    if (a + b).cone_violations() or (2.5 * a).cone_violations():
        raise AssertionError("K is not closed under + / λ≥0·")
    diff = b - a  # signed: leaves K
    if not diff.cone_violations():
        raise AssertionError("a signed difference reported cone membership")
    if not (-1.0 * a).cone_violations():
        raise AssertionError("λ<0 scaling reported cone membership")


@pytest.mark.foundation
def test_cone_violation_reports_the_exact_index():
    """One negative entry at a known index ⟹ rejected AND the report is
    that one index — the leg that makes a bool-returning design visibly
    worse (vv anti-#14: return the structure)."""
    vals = np.ones((3, 4))
    vals[1, 2] = -0.75
    field = _cone_field(vals)
    got = field.cone_violations()
    if got != [(1, 2)]:
        raise AssertionError(f"expected [(1, 2)], got {got}")
    vals2 = np.ones((2, 2))
    vals2[0, 1] = -3.0
    vals2[1, 0] = -0.5
    ordered = _cone_field(vals2).cone_violations()
    if ordered != [(0, 1), (1, 0)]:
        raise AssertionError(f"most-negative-first ordering broken: {ordered}")
    if _cone_field(vals2).cone_violations(k=1) != [(0, 1)]:
        raise AssertionError("the k cap did not keep the worst violation")


@pytest.mark.foundation
def test_cone_ieee_edge_cases():
    """-0.0 is a MEMBER (IEEE: -0.0 >= 0.0); nan is a violation (unordered
    entries are in no cone); +inf is admitted. The only place the predicate
    can be subtly wrong with no physics involved."""
    ok = _cone_field([0.0, -0.0, np.inf])
    if ok.cone_violations() != []:
        raise AssertionError("-0.0 / +inf wrongly reported as violations")
    bad = _cone_field([1.0, np.nan])
    if [t for t in bad.cone_violations()] != [(1,)]:
        raise AssertionError("nan entry not reported as a cone violation")


def _axis_field(values, kind):
    """A field on an axis-built space whose one factor has the given kind
    (a generic ``Axis`` — the Spatial/Harmonic subclasses are a CS2 fence)."""
    from orpheus.numerics.axis import Axis, BasisKind

    arr = np.asarray(values, dtype=float)
    if kind == "modal":
        kind = Modal(np.eye(arr.size)[0].reshape(arr.shape))
    space = TensorSpace.of_axes(Factor.whole_on(Axis("p", arr.shape, origin=Declared(kind)), Kind.MEASURE, VarianceChart.DENSITY))
    return _DummyField(values=arr, space=space), BasisKind


@pytest.mark.foundation
def test_modal_space_REFUSES_cone_violations():
    """E1 (CS1 step 4) — a MODAL space has no coordinate cone; the sign
    test is MEANINGLESS there and must be refused (not answered): a
    positive function may have negative expansion coefficients, so an
    answer would manufacture violations out of a basis choice. The typed
    error names the space and the reason."""
    from orpheus.numerics.axis import BasisKind

    field, _ = _axis_field([1.0, -0.5, 2.0], "modal")
    with pytest.raises(ValueError, match="MODAL factor") as exc:
        field.cone_violations()
    if field.space.name not in str(exc.value):
        raise AssertionError("the refusal must NAME the space it refused")


@pytest.mark.foundation
def test_nodal_axis_space_ANSWERS_cone_violations():
    """E2 (vv #11's positive leg) — the SAME values on an all-NODAL
    axis-built space answer exactly what the legacy path answers: the
    consult gates the modal case only, it does not change the arithmetic."""
    from orpheus.numerics.axis import BasisKind

    values = np.array([1.0, -0.5, 2.0, -3.0])
    nodal_field, _ = _axis_field(values, BasisKind.NODAL)
    if nodal_field.space.has_coordinate_cone is not True:
        raise AssertionError("precondition lost: the nodal space must answer True")
    if nodal_field.cone_violations() != _cone_field(values).cone_violations():
        raise AssertionError(
            "the nodal axis path diverged from the legacy cone arithmetic"
        )


@pytest.mark.foundation
def test_legacy_axes_none_space_keeps_legacy_behavior():
    """E3 — the third state, explicit: ``axes is None`` answers ``None``
    and the predicate behaves exactly as pre-CS1 (every row above this one
    in the file is the floor; this row pins the three-valued design so
    collapsing ``None`` into ``False`` — which would refuse every legacy
    space in the tree — reds loudly)."""
    field = _cone_field([[1.0, -2.0]])
    if field.space.has_coordinate_cone is not True:
        raise AssertionError("a declared nodal space answers True (it answered None while a name-built space was a leaf)")
    if field.cone_violations() != [(0, 1)]:
        raise AssertionError("the legacy path no longer answers")
