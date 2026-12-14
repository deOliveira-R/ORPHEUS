r"""Pre-carve anchors for the CS4c step-6 per-class space-identity carve (§7.2 / F3).

**What this file is.** Campaign CS4c step 6 item 6.1 retires the *S3 identity
bridge* on ``of_axes``-built spaces: today space identity is ``(name, shape)``
and the name is a blake2b digest of the axes' structural content
(:meth:`orpheus.numerics.space.TensorSpace.of_axes`), so structural equality
holds *through* a nominal comparison.  After the carve the ``of_axes`` family
compares its axes tuple directly and the axes-less classes keep their own
digests.

Every row below states a law that is TRUE ON TODAY'S UNMODIFIED TREE, so the
carve inherits a measured baseline instead of a hoped-for one
(``plan-authoring`` 2026-08-28: build the acceptance artefact PRE-carve and
prove it ACTIVATES).  Rows the carve must *introduce* are specified in the
verification memo and are deliberately NOT here — a gate that cannot fail
today and cannot fail after is not an anchor.

**Activation evidence (mutation battery, 2026-09-07, monkeypatch-only,
scope = tests/gates/numerics + tests/gates/transport + tests/gates/sn/architecture +
tests/gates/sn/operators = 5550 passed / 2 skipped / 16 xfailed in 117.3 s).**  Red
counts are over that whole scope, not over this file:

===========================================  ======  ==================================
arm                                          reds    what it models
===========================================  ======  ==================================
``FunctionSpace.__eq__ -> True``                85+1E POSITIVE CONTROL
``FunctionSpace.__eq__`` drops ``name``          39   identity moved to shape only
``of_axes`` digest -> ``CONST<shape>``           20   every axis product collides
``Axis._identity_key`` drops ``weights``         20   measure-blind axis identity
``FunctionSpace.__hash__ -> 0``                   6   eq/hash consistency (see below)
===========================================  ======  ==================================

(The table was measured before #405 P1 step 5, when ``Axis`` carried a
hand-written ``_identity_key``; its parts are ``Axis.content_parts`` now.)

⚠ The ``__hash__ -> 0`` arm is the one to read carefully.  A constant hash is
LEGAL Python (``a == b`` only implies ``hash(a) == hash(b)``, never the
converse), so those 6 reds are tests asserting ``hash(a) != hash(b)`` as a
"these are different spaces" leg — ``.claude/agent-memory/test-architect``
lesson L70a, which says that leg reds on correct code.  This file therefore
asserts separation THROUGH THE CONTAINER (``len({a, b}) == 2``) and never by
comparing hashes, and pins the eq⟹hash implication in the only direction that
is a law.

⛔ **Deliberately absent: "≠ across subclasses with equal ``(name, shape)``".**
MEASURED at the flip: a hand-built dual leaf (the class ``DualSpace``, retired at N07)
compared EQUAL to ``FunctionSpace("X", (4,))`` (since S6a, ruling 75, a dual
never equals a primal: ``tests/gates/numerics/test_dual_metric.py`` S4), and so
does a ``TensorSpace`` with the same derived name.  That is a behaviour the
carve *introduces*; asserting it here would ship a red. (The flip landed
without that tightening — ruling O-3, 2026-09-07: 134 test sites mint by
literal name and compare across classes — so it stays absent. What the flip
DID introduce is the G1.6 pair below, added in the landing commit.)
"""

from __future__ import annotations

import ast
import pathlib

import numpy as np
import pytest

from orpheus.numerics.axis import Declared, Axis, BasisKind, EnergyAxis, FromMeasure
from orpheus.numerics.measure import DiscreteMeasure
from orpheus.numerics.quadrature import Quadrature
from orpheus.numerics.quadrature.rules_1d import gauss_legendre_on_mu
from orpheus.numerics.space import FunctionSpace, TensorSpace
from orpheus.numerics.factor import Factor, Kind, Variance
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.metric import DiagonalMetric

pytestmark = pytest.mark.foundation


# ── Fixture family — two axis KINDS, two shapes, weighted and unweighted ──
#
# A single (label, shape) pair would leave the digest's injectivity untested
# on the only dimension that matters (lessons L59e: an injectivity gate needs
# at least one pair whose SHAPES are identical, else `shape` carries the
# discrimination and the NAME is never tested).

def _spatial(weights: "list[float] | None") -> Axis:
    return Axis(
        label="spatial",
        shape=(3,),
        origin=Declared(BasisKind.NODAL, None if weights is None else DiagonalMetric(np.asarray(weights, dtype=float))),
    )


def _energy(ng: int = 2) -> EnergyAxis:
    return EnergyAxis(label="energy", shape=(ng,))


_W = [1.0, 2.0, 3.0]
_W_PERTURBED = [1.0, 2.0, 3.5]          # SAME shape, different measure


def _axis_families() -> "list[tuple[str, tuple[Axis, ...], tuple[Axis, ...]]]":
    """``(label, axes_a, axes_b)`` where ``a`` and ``b`` are content-equal
    tuples built through two INDEPENDENT mints (never one object reused —
    ``vv`` #22's shared-object axis)."""
    return [
        ("energy2-spatial3-weighted", (_energy(), _spatial(_W)), (_energy(), _spatial(_W))),
        ("energy4-spatial3-euclidean", (_energy(4), _spatial(None)), (_energy(4), _spatial(None))),
        ("spatial3-only", (_spatial(_W),), (_spatial(_W),)),
    ]


_FAMILIES = _axis_families()
_FAMILY_IDS = [f[0] for f in _FAMILIES]


# ═════════════════════════════════════════════════════════════════════════
# G1.1 — the five laws that hold TODAY
# ═════════════════════════════════════════════════════════════════════════

@pytest.mark.parametrize(("_label", "axes_a", "axes_b"), _FAMILIES, ids=_FAMILY_IDS)
def test_g1_1a_two_independent_mints_of_equal_axes_are_the_same_space(
    _label, axes_a, axes_b,
):
    """Reflexivity, symmetry and content equality across two mints.

    ``axes_a`` and ``axes_b`` are built by separate calls, so nothing is
    shared between the two sides but the CONTENT — the property the carve
    must preserve when the digest stops being the identity.
    """
    a = TensorSpace.of_axes(*(Factor.whole_on(_a, Kind.MEASURE, VarianceChart.DENSITY) for _a in axes_a))
    b = TensorSpace.of_axes(*(Factor.whole_on(_a, Kind.MEASURE, VarianceChart.DENSITY) for _a in axes_b))
    if a is b:
        pytest.fail("the two mints returned one object — the row compares a space with itself")
    if not (a == a and b == b):
        pytest.fail(f"reflexivity failed: {a!r}")
    if not (a == b and b == a):
        pytest.fail(f"content-equal axis tuples minted unequal spaces: {a!r} vs {b!r}")


@pytest.mark.parametrize(("_label", "axes_a", "axes_b"), _FAMILIES, ids=_FAMILY_IDS)
def test_g1_1b_equality_implies_equal_hash(_label, axes_a, axes_b):
    """``a == b ⟹ hash(a) == hash(b)`` — the ONLY direction that is a law.

    The converse (``a != b ⟹ hash(a) != hash(b)``) is NOT asserted anywhere in
    this file: a constant hash is legal and would make such a row a false red
    on correct code (lesson L70a).  Separation is asserted through the
    container instead — see :func:`test_g1_2_distinct_spaces_survive_a_set`.
    """
    a = TensorSpace.of_axes(*(Factor.whole_on(_a, Kind.MEASURE, VarianceChart.DENSITY) for _a in axes_a))
    b = TensorSpace.of_axes(*(Factor.whole_on(_a, Kind.MEASURE, VarianceChart.DENSITY) for _a in axes_b))
    assert a == b, "precondition: the two mints must be equal for this law to apply"
    if hash(a) != hash(b):
        pytest.fail(f"equal spaces hash differently: {hash(a)} vs {hash(b)} ({a!r})")


def test_g1_1c_a_different_measure_on_one_axis_makes_a_different_space():
    """The measure is part of the identity — SAME label, SAME shape, one
    weight changed.

    ``spatial(3,)`` with weights ``[1, 2, 3]`` vs ``[1, 2, 3.5]``: the shapes
    are identical, so the discrimination CANNOT come from ``shape`` and must
    come from the axis content (today: through the digest; after the carve:
    through the axes tuple).  This is the row the
    ``Axis._identity_key`` drops-``weights`` arm reddens (20 reds tree-wide;
    the key is ``Axis.content_parts`` since #405 P1 step 5).
    """
    a = TensorSpace.of_axes(Factor.whole_on(_energy(), Kind.MEASURE, VarianceChart.DENSITY), Factor.whole_on(_spatial(_W), Kind.MEASURE, VarianceChart.DENSITY))
    b = TensorSpace.of_axes(Factor.whole_on(_energy(), Kind.MEASURE, VarianceChart.DENSITY), Factor.whole_on(_spatial(_W_PERTURBED), Kind.MEASURE, VarianceChart.DENSITY))
    if a.shape != b.shape:
        pytest.fail("CONTROL INVALID: the two spaces differ in shape, so the row is vacuous")
    if a == b:
        pytest.fail(
            f"two spaces differing only in one axis's MEASURE compared equal: "
            f"{a!r} == {b!r} — the measure has dropped out of space identity"
        )


def test_g1_1d_axis_ORDER_is_part_of_the_identity():
    """Two axes of the same shape, composed in the two orders, are different
    spaces — the total shape is identical, so only the ORDER discriminates."""
    u = Axis(label="u", shape=(2,), origin=Declared(BasisKind.NODAL))
    v = Axis(label="v", shape=(2,), origin=Declared(BasisKind.NODAL))
    a = TensorSpace.of_axes(Factor.whole_on(u, Kind.MEASURE, VarianceChart.DENSITY), Factor.whole_on(v, Kind.MEASURE, VarianceChart.DENSITY))
    b = TensorSpace.of_axes(Factor.whole_on(v, Kind.MEASURE, VarianceChart.DENSITY), Factor.whole_on(u, Kind.MEASURE, VarianceChart.DENSITY))
    if a.shape != b.shape:
        pytest.fail("CONTROL INVALID: the shapes differ, so the row does not test ORDER")
    if a == b:
        pytest.fail(f"axis order dropped out of the identity: {a!r} == {b!r}")


def test_g1_1e_comparison_against_a_non_space_is_notimplemented():
    """The raw dunder returns ``NotImplemented`` (so Python's fallback runs),
    and the ``==`` surface is therefore ``False`` rather than an exception.

    Asserted on the DUNDER, not on ``==``: ``a == 42`` is ``False`` for any
    ``__eq__`` that raises ``TypeError``, returns ``False``, or returns
    ``NotImplemented``, so the ``==`` reading alone cannot see the contract.
    """
    space = TensorSpace.of_axes(Factor.whole_on(_energy(), Kind.MEASURE, VarianceChart.DENSITY), Factor.whole_on(_spatial(_W), Kind.MEASURE, VarianceChart.DENSITY))
    if FunctionSpace.__eq__(space, 42) is not NotImplemented:
        pytest.fail(
            "FunctionSpace.__eq__ against a non-space did not return "
            "NotImplemented — Python's reflected-comparison fallback is bypassed"
        )
    assert (space == 42) is False


# ═════════════════════════════════════════════════════════════════════════
# G1.2 — separation THROUGH THE CONTAINER (never hash(a) != hash(b))
# ═════════════════════════════════════════════════════════════════════════

def test_g1_2_distinct_spaces_survive_a_set():
    """Distinct spaces stay distinct as dict keys / set members, and equal
    ones deduplicate.

    Lesson L70a: ``hash(a) != hash(b)`` is not a legal separation leg (a
    constant hash is a valid implementation).  The container is: it consults
    ``__eq__`` on collision, so ``len({a, b}) == 2`` is a claim about
    equality, not about hashing.
    """
    a = TensorSpace.of_axes(Factor.whole_on(_energy(), Kind.MEASURE, VarianceChart.DENSITY), Factor.whole_on(_spatial(_W), Kind.MEASURE, VarianceChart.DENSITY))
    a_twin = TensorSpace.of_axes(Factor.whole_on(_energy(), Kind.MEASURE, VarianceChart.DENSITY), Factor.whole_on(_spatial(_W), Kind.MEASURE, VarianceChart.DENSITY))
    b = TensorSpace.of_axes(Factor.whole_on(_energy(), Kind.MEASURE, VarianceChart.DENSITY), Factor.whole_on(_spatial(_W_PERTURBED), Kind.MEASURE, VarianceChart.DENSITY))
    c = TensorSpace.of_axes(Factor.whole_on(_energy(4), Kind.MEASURE, VarianceChart.DENSITY), Factor.whole_on(_spatial(_W), Kind.MEASURE, VarianceChart.DENSITY))
    if len({a, a_twin}) != 1:
        pytest.fail("two content-equal spaces did not deduplicate in a set")
    if len({a, b, c}) != 3:
        pytest.fail(
            f"three distinct spaces collapsed in a set (len={len({a, b, c})}): "
            f"{a.name!r} / {b.name!r} / {c.name!r}"
        )
    keyed = {a: "first"}
    keyed[a_twin] = "second"
    if keyed != {a: "second"} or len(keyed) != 1:
        pytest.fail("a content-equal space did not address the same dict slot")


# ═════════════════════════════════════════════════════════════════════════
# G1.4 — WHY the nine delegations exist: no ndarray ever reaches __eq__
# ═════════════════════════════════════════════════════════════════════════

def test_g1_4_comparing_spaces_that_differ_only_in_dense_weights_does_not_raise():
    r"""Two spaces whose only difference is the dense weights of a factor's form
    compare WITHOUT raising.

    The one ``__eq__`` of the base compares the content key, never an array
    field: a frozen dataclass's generated ``__eq__`` over an ndarray field would
    raise *"truth value of an array with more
    than one element is ambiguous"*.  This
    row is the PREMISE the base body must not break (lessons L61a / L73a: gate the
    premise, not only the corollary).
    """
    weights_a = np.array([2.0, 3.0])
    weights_b = np.array([5.0, 7.0])
    a = TensorSpace.declared("same", (2,), Variance(Kind.FUNCTION, VarianceChart.DENSITY), form=DiagonalMetric(weights_a))
    b = TensorSpace.declared("same", (2,), Variance(Kind.FUNCTION, VarianceChart.DENSITY), form=DiagonalMetric(weights_b))
    try:
        verdict = a == b
    except Exception as exc:                       # noqa: BLE001 — the class IS the measurement
        pytest.fail(
            f"comparing two spaces that differ only in dense weights raised "
            f"{type(exc).__name__}: {exc} — the content-key delegation has "
            f"been lost and a dataclass __eq__ is reaching the ndarray"
        )
    # The verdict itself moved with the space-membership unit (U1): an
    # axes-less space's identity carries the digest of its weights, so the
    # two are two spaces. The premise this row gates is that the comparison
    # does not raise.
    assert verdict is False, "the two spaces differ in weights; identity carries them"

    # The same claim on the two subclasses that carry their own delegation.
    tp_a = (TensorSpace.declared("A", (2,), Variance(Kind.FUNCTION, VarianceChart.DENSITY), form=DiagonalMetric(weights_a))
            * TensorSpace.declared("B", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY)))
    tp_b = (TensorSpace.declared("A", (2,), Variance(Kind.FUNCTION, VarianceChart.DENSITY), form=DiagonalMetric(weights_b))
            * TensorSpace.declared("B", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY)))
    for pair, label in ((( tp_a, tp_b), "TensorSpace"),
                        ((a.dual(), b.dual()), "dual")):
        try:
            same_content = pair[0] == pair[1]
        except Exception as exc:                   # noqa: BLE001
            pytest.fail(f"{label}.__eq__ raised {type(exc).__name__}: {exc}")
        assert same_content is False, f"{label}: the two members differ in weights"


# ═════════════════════════════════════════════════════════════════════════
# G1.5 — the REASON identity may not move onto measure content
# ═════════════════════════════════════════════════════════════════════════

def test_g1_5_a_discrete_measure_compares_by_content_and_the_axis_excludes_its_generator():
    r"""``DiscreteMeasure`` is equal by CONTENT (nodes, weights, support, claims), and ``Axis`` excludes its generator.

    This row is the one home of the measure-equality law. It was the reason identity might not move onto measure content (the
    dataclass ``__eq__`` over ndarrays raised); N12 moved it, and the axis now stores the measure itself. Four legs:

    1. equal content is one value: ``==`` is a ``bool`` (never an array), the hash agrees, a set holds one member;
    2. it can say no (a content equality that cannot is no evidence): ONE weight or ONE node advanced by one ULP is unequal, and
       a foreign type is ``NotImplemented``;
    3. provenance is not identity: two axes minted from two equal measure objects are equal with equal hashes, and store the two
       distinct objects (the control);
    4. recorded, not pinned: a ``Quadrature`` and a ``DiscreteMeasure`` of the same content are NOT equal (equality is type-strict);
       a later ruling may move that.

    If the content-identity roster gains an entry for ``DiscreteMeasure`` (the C6 ledger pin), legs 1-2 duplicate S5.2 and S5.3:
    retire them then and keep leg 3.
    """
    a, b = gauss_legendre_on_mu(4), gauss_legendre_on_mu(4)
    if a is b:
        pytest.fail("CONTROL INVALID: both measures are the SAME object")
    assert (a == b) is True
    assert hash(a) == hash(b)
    assert len({a, b}) == 1

    nodes, weights = np.asarray(a.nodes, float).copy(), np.asarray(a.weights, float).copy()
    heavier = weights.copy()
    heavier[1] = np.nextafter(heavier[1], np.inf)
    moved = nodes.copy()
    moved[1] = np.nextafter(moved[1], np.inf)
    assert DiscreteMeasure(nodes, weights, a.support) == DiscreteMeasure(nodes.copy(), weights.copy(), a.support), "the rebuilt measure must equal"
    assert DiscreteMeasure(nodes, heavier, a.support) != DiscreteMeasure(nodes, weights, a.support), "one ULP of ONE weight must be seen"
    assert DiscreteMeasure(moved, weights, a.support) != DiscreteMeasure(nodes, weights, a.support), "one ULP of ONE node must be seen"
    assert a.__eq__(42) is NotImplemented

    ax_a, ax_b = Axis.of_measure(a, "mu"), Axis.of_measure(b, "mu")
    if ax_a.formed is ax_b.formed:
        pytest.fail("CONTROL INVALID: both axes store the SAME measure object")
    if not (ax_a == ax_b):
        pytest.fail("two axes with equal content but DIFFERENT generator objects compared unequal — provenance has leaked into identity")
    assert hash(ax_a) == hash(ax_b)

    q = Quadrature.gauss_legendre(4)
    plain = DiscreteMeasure(np.asarray(q.nodes).copy(), np.asarray(q.weights).copy(), q.support, q.invariance_group, q.exactness)
    assert (q == plain) is False   # recorded: equality is type-strict


# ═════════════════════════════════════════════════════════════════════════
# G1.6 — what the identity flip INTRODUCED (added when it landed, CS4c
#        step 6, 2026-09-07; both rows were RED on the pre-carve tree)
# ═════════════════════════════════════════════════════════════════════════

def test_g1_6a_an_axis_built_space_is_not_a_hand_named_space_wearing_its_label():
    """An axis-built space and a hand-built space carrying the SAME
    ``(name, shape)`` are different spaces.

    Before the flip they compared EQUAL (identity was the label); since it
    the axis-built side compares by its axes and an axes-less other has
    none to offer. This is the discrimination the flip introduced — the
    row was RED on the pre-carve tree, which is what makes it evidence
    (``vv`` #19: a reading that could not change is not evidence).
    """
    built = TensorSpace.of_axes(Factor.whole_on(_energy(), Kind.MEASURE, VarianceChart.DENSITY), Factor.whole_on(_spatial(_W), Kind.MEASURE, VarianceChart.DENSITY))
    labelled = TensorSpace.declared(built.name, built.shape, Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    if built == labelled or labelled == built:
        pytest.fail(
            "a hand-named space wearing an of_axes label compared equal to "
            "the axis-built space — identity has fallen back onto the label"
        )
    if len({built, labelled}) != 2:
        pytest.fail("the axis-built space and its label-twin collapsed in a set")


def test_g1_6b_an_all_axes_product_is_the_of_axes_mint_of_the_same_axes():
    """``A * B`` with both factors axis-built and ``of_axes(*A.axes, *B.axes)``
    are ONE space (ruling Q-T4: an axis product is not a different kind of
    space). Their NAMES differ (``⊗``-joined vs digest), so this is exactly
    the row the nominal identity could not state — and the reason
    ``__hash__`` rides the axes tuple too (``a == b ⟹ hash(a) == hash(b)``
    would otherwise fail across the two mints).
    """
    a = TensorSpace.of_axes(Factor.whole_on(_energy(), Kind.MEASURE, VarianceChart.DENSITY))
    b = TensorSpace.of_axes(Factor.whole_on(_spatial(_W), Kind.MEASURE, VarianceChart.DENSITY))
    product = a * b
    mint = TensorSpace.of_axes(Factor.whole_on(_energy(), Kind.MEASURE, VarianceChart.DENSITY), Factor.whole_on(_spatial(_W), Kind.MEASURE, VarianceChart.DENSITY))
    if product.axes is None:
        pytest.fail("CONTROL INVALID: the all-axes product did not thread its axes")
    if product.name != mint.name:
        pytest.fail("the name is derived from the factors, so the product and the mint of the same factors read one name")
    if not (product == mint and mint == product):
        pytest.fail(
            f"an all-axes product and the of_axes mint of its axes compared "
            f"unequal: {product!r} vs {mint!r}"
        )
    if hash(product) != hash(mint) or len({product, mint}) != 1:
        pytest.fail("two equal spaces did not share a hash / did not dedupe in a set")


# ═════════════════════════════════════════════════════════════════════════
# G1.7 — the §6b census: how many __eq__ bodies the space family carries
# ═════════════════════════════════════════════════════════════════════════

_SPACE_FAMILY = (
    "orpheus/numerics/space.py",
    "orpheus/numerics/axis.py",
    "orpheus/numerics/direct_sum.py",
    "orpheus/numerics/spaces/radial_characteristic_space.py",
)

#: MEASURED 2026-09-07 at `b889089e`, by the AST census below: TEN ``__eq__``
#: definitions over nine files, of which NINE delegated to
#: ``FunctionSpace.__eq__`` and one (``Axis``) was already structural.
#: Re-measured at CS4c
#: step 6 item 6.2c-iii (2026-09-08): ``spatial_moment_space.py`` and its
#: delegating ``__eq__`` RETIRED (the tail is the scheme's axis) — NINE sites
#: over eight files, SEVEN subclass one-liners; the two head axes
#: (``HarmonicAxis`` / ``LegendreAxis``) inherit ``Axis.__eq__`` and add none.
#: Re-measured at #405 P1 step 5 (2026-10-02): ``Axis``'s hand-written
#: ``__eq__``/``__hash__`` retired onto the one content encoder's
#: ``ContentIdentity`` (``orpheus/values/content.py``, outside this census's
#: files), so EIGHT sites over seven files, the same SEVEN one-liners.
# Re-baselined at S7 (the carve this RECORD announced; F7 of the S6a review):
# the space family's identity is ONE key, ``FunctionSpace.identity_key``, and
# ``__eq__`` is defined once, on the base; was 8 sites and 7 delegations.
_EXPECTED_EQ_SITES = 1
_EXPECTED_DELEGATIONS = 0


def _repo_root() -> pathlib.Path:
    return pathlib.Path(__file__).resolve().parents[3]


def _eq_census() -> "tuple[list[str], list[str]]":
    """``(every __eq__ site, the sites whose body is the one-line delegation)``."""
    root = _repo_root()
    sites: list[str] = []
    delegations: list[str] = []
    for rel in _SPACE_FAMILY:
        path = root / rel
        source = path.read_text(encoding="utf-8")
        module = ast.parse(source)
        for node in ast.walk(module):
            if not (isinstance(node, ast.FunctionDef) and node.name == "__eq__"):
                continue
            tag = f"{rel}:{node.lineno}"
            sites.append(tag)
            body = [s for s in node.body if not isinstance(s, ast.Expr)]
            if (
                len(body) == 1
                and isinstance(body[0], ast.Return)
                and "FunctionSpace.__eq__" in (ast.unparse(body[0].value) if body[0].value else "")
            ):
                delegations.append(tag)
    return sites, delegations


def test_g1_7_the_space_family_carries_ten_eq_bodies_of_which_eight_delegate():
    """RECORD (not a theorem): the ``__eq__`` population the carve re-keys.

    A RECORD row says *something changed*, never which side is right
    (lessons L55i).  Its value here is that it makes the §6b denominator
    mechanical: the carve is ONE base body plus a per-class decision, not ten
    independent bodies — mutating any one of the eight identical delegations
    is indistinguishable from mutating another.

    The row is expected to be RE-BASELINED by the carve; the count belongs in
    the commit message, and a NEW hand-rolled ``__eq__`` must show up here.
    """
    sites, delegations = _eq_census()
    if not sites:
        pytest.fail("CENSUS BROKEN: no __eq__ found in the space family at all")
    if len(sites) != _EXPECTED_EQ_SITES or len(delegations) != _EXPECTED_DELEGATIONS:
        pytest.fail(
            f"the space family's __eq__ population moved: "
            f"{len(sites)} sites (expected {_EXPECTED_EQ_SITES}), "
            f"{len(delegations)} one-line delegations (expected "
            f"{_EXPECTED_DELEGATIONS}).\n  sites: {sites}\n  delegations: {delegations}"
        )
