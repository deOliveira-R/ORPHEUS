r"""S7a gates: an axis is identified by what fixes its space, and a space by one key.

Spec: ``scratch/numerics_untangling/packages/S7_gate_spec.md`` (rows I*, O*, Q*, K*, R58, LB*),
written by the test-architect before the carve; each row was measured red for its named reason
on the pre-carve tree (``e5e47220``) and its mutation arm is named in the spec (§2). Issue #631;
rulings 58, 63, 64, 71, 73, 82, 84 of ``.claude/plans/numerics_untangling.md``.
"""
from __future__ import annotations

import dataclasses
import importlib
import inspect
import pkgutil
import typing

import numpy as np
import pytest

import orpheus
from orpheus.numerics import axis as axis_mod
from orpheus.numerics import frame_faces as ff
from orpheus.numerics.axis import Axis, BasisKind, Modal
from orpheus.numerics.index_set import IndexSet
from orpheus.numerics.metric import NoForm
from orpheus.values.content import content_digest
from orpheus.numerics.frame import GalerkinFrame, PetrovGalerkinFrame
from orpheus.geometry.manifold import SPHERE, Quotient, SphereQuotient
from orpheus.geometry.symmetry import Realization
from orpheus.numerics.metric import DenseMetric, MetricSide
from orpheus.numerics.quadrature import Quadrature
from orpheus.numerics.quadrature.rules_1d import gauss_legendre_on_polar_orbit
from orpheus.numerics.space import FunctionSpace
from orpheus.numerics.direct_sum import DirectSumSpace, SpaceArms
from orpheus.numerics.factor import Factor, Kind, Variance
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.space import TensorSpace
from orpheus.numerics.declaration import Coord
from tests.gates.numerics._declared_support import whole_on_mod_kernel
from orpheus.numerics.direct_sum import BULK, DirectSumSpace, TRACE
from tests.gates.numerics._declared_support import declared_axis

pytestmark = pytest.mark.foundation



def _separated(a, b, what):
    """The separation legs (lessons M-identity (b)): ==, !=, both orders, and the container."""
    assert not (a == b) and not (b == a), f"{what}: the two compare EQUAL"
    assert a != b and b != a, f"{what}: != disagrees with =="
    assert len({a, b}) == 2, f"{what}: a set holds ONE of them (hash and == collide)"
    assert {a: 1}.get(b) is None, f"{what}: a dict keyed by one answers for the other"
    # Content-digest hashes: a collision on these specific pairs would itself be a defect.
    assert hash(a) != hash(b), f"{what}: equal hashes"


def _one(a, b, what):
    assert a == b and b == a, f"{what}: two spellings of one space compare unequal"
    assert hash(a) == hash(b), f"{what}: equal spaces with unequal hashes"
    assert len({a, b}) == 1, f"{what}: a set holds both"


# ═════════════════════════════════════════════════════════════════════════
# I — the #631 pairs, each beside the control pair that must stay equal
# ═════════════════════════════════════════════════════════════════════════

def test_I1_measure_spaces_with_different_weights_are_different_spaces():
    """Pair 1 (S7a). LS(4) and product(3, 8): 24 nodes each, different weights. TODAY the inline
    ``measure.space`` is nominal ``(L2[S^2], (24,))`` and they compare equal (census: 21 of 105 pairs)."""
    a, b = Quadrature.level_symmetric(4), Quadrature.product(3, 8)
    assert a.n_points == b.n_points == 24
    assert not np.array_equal(np.sort(a.weights), np.sort(b.weights)), "PREMISE: the weights differ"
    _separated(TensorSpace.of_measure(a, "angular", Variance(Kind.MEASURE, VarianceChart.DENSITY)), TensorSpace.of_measure(b, "angular", Variance(Kind.MEASURE, VarianceChart.DENSITY)), "LS(4) vs product(3,8) measure spaces")


def test_I1b_equal_atoms_and_support_with_different_weights_are_different_spaces():
    """The weights-only discriminator (I1's pair also differs in its nodes, so a weights-blind identity
    keeps I1 green): one node set on S², the weights doubled."""
    from orpheus.numerics.measure import DiscreteMeasure
    m = Quadrature.level_symmetric(4)
    m2 = DiscreteMeasure(nodes=m.nodes, weights=2.0 * m.weights, support=m.support)
    _separated(TensorSpace.of_measure(m, "angular", Variance(Kind.MEASURE, VarianceChart.DENSITY)), TensorSpace.of_measure(m2, "angular", Variance(Kind.MEASURE, VarianceChart.DENSITY)), "one node set, weights x2")
    _separated(Axis.of_measure(m, "angular"), Axis.of_measure(m2, "angular"), "one node set, weights x2 (axes)")


def test_I1c_two_mints_of_one_measure_are_one_space():
    """Control for I1: a fresh mint of the same rule is the same space (content, not instance)."""
    _one(TensorSpace.of_measure(Quadrature.level_symmetric(4), "angular", Variance(Kind.MEASURE, VarianceChart.DENSITY)),
         TensorSpace.of_measure(Quadrature.level_symmetric(4), "angular", Variance(Kind.MEASURE, VarianceChart.DENSITY)), "two LS(4) mints")


def test_I1d_the_quadrature_axis_and_the_measure_axis_of_one_rule_are_one_axis():
    """Control: ``Axis.of_quadrature(q)`` and ``Axis.of_measure(q, "angular")`` are one axis (the stored object is the whole content). Green today, must stay green."""
    q = Quadrature.product(4, 8)
    _one(Axis.of_quadrature(q), Axis.of_measure(q, "angular"), "of_quadrature vs of_measure")
    _one(TensorSpace.of_axes(Factor.whole_on(Axis.of_quadrature(q), Kind.MEASURE, VarianceChart.DENSITY)), TensorSpace.of_measure(q, "angular", Variance(Kind.MEASURE, VarianceChart.DENSITY)),
         "the SN angular space vs the measure space of the same rule (design §6)")


def test_I2_angular_axes_with_different_directions_are_different_axes():
    """Pair 2 (S7a). LS(4) vs product(2, 12): equal weights (all 4π/24), different directions.
    TODAY ``Axis.of_quadrature`` of the two is equal (the production angular axis)."""
    ls, pr = Quadrature.level_symmetric(4), Quadrature.product(2, 12)
    assert np.array_equal(ls.weights, pr.weights), "PREMISE: equal weights"
    assert not np.array_equal(np.sort(ls.nodes, axis=0), np.sort(pr.nodes, axis=0)), \
        "PREMISE: different direction sets"
    _separated(Axis.of_quadrature(ls), Axis.of_quadrature(pr), "LS(4) vs product(2,12) axes")
    _separated(TensorSpace.of_axes(Factor.whole_on(Axis.of_quadrature(ls), Kind.MEASURE, VarianceChart.DENSITY)), TensorSpace.of_axes(Factor.whole_on(Axis.of_quadrature(pr), Kind.MEASURE, VarianceChart.DENSITY)),
               "LS(4) vs product(2,12) spaces")


def test_I2b_the_same_mu_rule_about_two_poles_gives_two_axes():
    """Ruling 71's refutation of "nodes and label suffice": GL(8) on S²/O2_x vs S²/O2_z share nodes and
    weights; only the support separates them. TODAY ``Axis.of_measure`` of the two is equal."""
    gx, gz = gauss_legendre_on_polar_orbit(8, "x"), gauss_legendre_on_polar_orbit(8, "z")
    assert np.array_equal(gx.nodes, gz.nodes) and np.array_equal(gx.weights, gz.weights), "PREMISE"
    _separated(Axis.of_measure(gx, "angular"), Axis.of_measure(gz, "angular"), "GL8 about x vs about z")
    _one(Axis.of_measure(gx, "angular"), Axis.of_measure(gauss_legendre_on_polar_orbit(8, "x"), "angular"),
         "control: two GL8-about-x mints")


_G3 = np.array([[2.0, 0.3, 0.0], [0.3, 1.0, 0.2], [0.0, 0.2, 3.0]])


def _dense_head(G, label="head"):
    """The one-factor space whose axis is a coefficient (Modal) axis with the dense form ``G``."""
    ax = declared_axis(label, (3,), Modal(np.array([1.0, 0.0, 0.0])), DenseMetric.of(G, kernel=Coord(3, ()), side=MetricSide.METRIC))
    return TensorSpace.of_axes(Factor.whole_on(ax, Kind.MEASURE, VarianceChart.DENSITY))


def test_I5_a_dense_form_is_part_of_the_identity():
    """Pair 5 (S7a, design §1.5). Equal axes but for the dense form they carry: two spaces. The metric demonstrably differs (activation)."""
    G = _G3
    s1, s2 = _dense_head(G), _dense_head(2.0 * G)
    x = np.ones(3)
    assert not np.array_equal(s1.apply_metric(x), s2.apply_metric(x)), "ACTIVATION: the metrics differ"
    _separated(s1, s2, "two dense forms on one axis")
    _one(s1, _dense_head(G.copy()), "control: one dense form, two mints")
    base = TensorSpace.of_axes(Factor.whole_on(declared_axis("head", (3,), Modal(np.array([1.0, 0.0, 0.0]))), Kind.MEASURE, VarianceChart.DENSITY))
    _separated(s1, base, "a dense form vs the counting form")


def test_I5c_a_dense_form_is_its_stated_matrix_and_its_face():
    """The stated matrix and its face are content: the production dense head's form (the symmetrised frame Gram stated at ``GRAM``) is
    rebuilt equal through the same spelling and through ``dataclasses.replace``; the same form stated as ``G+`` at ``METRIC`` is a
    different form whose ``metric`` face is byte-equal and whose ``gram`` face differs in round-off. [M] on the production head of
    ``folded_product(2, 4)`` at ``L = 2`` (the S7 archivist, 2026-10-22: the two second faces differ in round-off)."""
    f = ff.angular_frame(Quadrature.folded_product(n_mu=2, n_phi=4), 2)
    form = ff.basis_space(f).factors[0].form
    assert isinstance(form, DenseMetric)
    same = DenseMetric.of(DenseMetric.symmetrised(f.discrete_gram), kernel=form.kernel, side=MetricSide.GRAM)
    _one(form, same, "the head form rebuilt through the same spelling")
    _one(form, dataclasses.replace(form), "replace(form) of the head form")
    metric_stated = DenseMetric.of(np.array(form.matrix), kernel=form.kernel, side=MetricSide.METRIC)
    assert np.asarray(form.matrix).tobytes() == np.asarray(metric_stated.matrix).tobytes(), "PREMISE: the metric faces are byte-equal"
    assert not np.array_equal(np.asarray(form.inverse_matrix), np.asarray(metric_stated.inverse_matrix)), \
        "PREMISE: the two gram faces differ in round-off"
    _separated(form, metric_stated, "the form stated as G+ vs the production form stated as the Gram")


def test_I5b_the_production_dense_head_carries_its_form_in_its_identity():
    """Pair 5 on a production head: ``basis_space`` of a DENSE-Gram frame (folded_product(2, 4), L = 2) holds one dense form on its one
    factor; a head over twice that form is a different space, over its own form the same."""
    f = ff.angular_frame(Quadrature.folded_product(n_mu=2, n_phi=4), 2)
    bs = ff.basis_space(f)
    forms = [fac.form for fac in bs.factors]
    dense = [k for k, form in enumerate(forms) if isinstance(form, DenseMetric)]
    assert dense == [0], f"PREMISE: the head carries one dense form on slot 0, got {forms}"
    form = forms[0]
    assert isinstance(form, DenseMetric)
    twice = DenseMetric.of(2.0 * np.asarray(form.matrix), kernel=form.kernel, side=MetricSide.METRIC)
    _separated(form, twice, "the head's form vs twice its Gram form")
    _one(form, dataclasses.replace(form), "the head's form vs its own")


def test_I6_F7_a_composite_dual_is_not_a_composite_of_named_spaces():
    """Pair 6 (S7a, F7 of the S6a review). TODAY ``of_pairs(a, b).dual() == of_pairs(a*, b*)`` with
    equal hashes: the composite folds member NAMES, which carry no covariance."""
    a, b = TensorSpace.declared("a", (2,), Variance(Kind.FUNCTION, VarianceChart.DENSITY)), TensorSpace.declared("b", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    lhs = DirectSumSpace.of_pairs(((BULK, a), (TRACE, b))).dual()
    rhs = DirectSumSpace.of_pairs(((BULK, TensorSpace.declared("a*", (2,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))), (TRACE, TensorSpace.declared("b*", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY)))))
    _separated(lhs, rhs, "F7: composite dual vs composite of starred names")
    _one(lhs, DirectSumSpace.of_pairs(((BULK, TensorSpace.declared("a", (2,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))), (TRACE, TensorSpace.declared("b", (3,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))))).dual(),
         "control: two composite duals of equal primals")
    _one(a.dual(), TensorSpace.declared("a", (2,), Variance(Kind.FUNCTION, VarianceChart.DENSITY)).dual(), "control: the dual of equal primals")


# ═════════════════════════════════════════════════════════════════════════
# LB — the measure space's label (orchestrator's ruling inside 63)
# ═════════════════════════════════════════════════════════════════════════

def test_LB_ii_the_frame_measure_space_is_the_sn_angular_space():
    q = Quadrature.level_symmetric(6)
    _one(ff.measure_space(ff.angular_frame(q, 2)), TensorSpace.of_axes(Factor.whole_on(Axis.of_quadrature(q), Kind.MEASURE, VarianceChart.DENSITY)),
         "measure_space(angular_frame(q, L)) vs of_axes(Axis.of_quadrature(q))")


def test_LB_iii_a_spatial_frame_measure_axis_is_labelled_spatial():
    from orpheus.numerics.basis.indicator_basis import IndicatorBasis
    from orpheus.geometry.manifold import RealSpace
    from orpheus.numerics.measure import DiscreteMeasure
    basis = IndicatorBasis((np.array([0.0, 1.0, 2.0]),), RealSpace(1))
    m = DiscreteMeasure(nodes=np.array([0.25, 0.75, 1.25, 1.75]), weights=np.full(4, 0.5), support=RealSpace(1))
    vs = ff.measure_space(GalerkinFrame(basis, m))
    assert vs.axes is not None, "the measure space is axis-built (S7a, ruling 63)"
    assert [ax.label for ax in vs.axes] == ["spatial"]






def test_LB_v_axis_label_refuses_a_support_with_no_role():
    """(v) ``DiscreteMeasure.axis_label`` refuses a support that is none of sphere/orbit space,
    RealSpace, EnergyGroups, IndexSet, naming the support. A bare Interval with no O(3) tag is the
    witness (a rule on ``Interval(-1, 1)`` spelled as a spatial interval)."""
    from orpheus.geometry.manifold import Interval
    from orpheus.numerics.measure import DiscreteMeasure
    m = DiscreteMeasure(nodes=np.array([-0.5, 0.5]), weights=np.array([1.0, 1.0]), support=Interval(-1.0, 1.0))
    if m.invariance_group is not None:
        pytest.fail("PREMISE: the witness carries no invariance tag (else phase answers angular)")
    with pytest.raises(NotImplementedError, match=r"Interval|\[-1"):
        _ = m.axis_label


# ═════════════════════════════════════════════════════════════════════════
# O — the Origin closed sum (ruling 64 with Declared, ruling 82)
# ═════════════════════════════════════════════════════════════════════════

def test_O1_an_axis_takes_no_kind_beside_its_stored_object():
    """``Axis(kind=NODAL, generator=basis)`` is unspellable: the signature has ``formed`` and no
    ``origin`` / ``kind`` / ``generator``, and passing ``kind=`` is a TypeError."""
    params = inspect.signature(Axis).parameters
    assert "formed" in params and not {"origin", "kind", "generator"} & set(params), list(params)
    with pytest.raises(TypeError):
        Axis("x", (3,), kind=BasisKind.NODAL)  # type: ignore[call-arg]
    assert not hasattr(Axis, "generator_as"), "generator_as retires with the union (design §2)"


def test_O2_each_mint_implies_its_kind_and_exposes_its_content():
    q = Quadrature.product(4, 8)
    assert Axis.of_quadrature(q).kind is BasisKind.NODAL and Axis.of_measure(q, "angular").kind is BasisKind.NODAL
    assert Axis.of_quadrature(q).support == q.support and np.array_equal(Axis.of_quadrature(q).nodes, q.nodes)
    bare = Axis.on_finite_set("s", (3,))
    assert bare.kind is BasisKind.NODAL and bare.support == IndexSet("s", 3) and np.array_equal(bare.nodes, np.arange(3.0)[:, None])
    f = ff.angular_frame(q, 2)
    # the frame head's unit is Phi^T w, read independently off the frame's trial table and the measure.
    unit = np.einsum("n...,n->...", np.asarray(f.table), np.asarray(q.weights))  # Phi^T w
    k = Axis.of_frame(f).kind
    assert isinstance(k, Modal)
    # 8 eps x the reduction depth (32 nodes): [M] today's dressed unit sits 4.4e-16 from this reference
    np.testing.assert_allclose(k.unit.ravel(), unit.ravel(), rtol=0, atol=1e-13)


def test_O3_the_direction_reads_are_the_declared_sites():
    """AST census of the two spellings by which a consumer reads the angular geometry through an axis (re-poses
    test_axis_generator G5_6b), each with its own ``found == declared``, its own positive control that the AST finds a named member,
    and its input count (the files parsed).

    * the CASE spelling, ``case FromQuadrature(...)``: the consumers that recovered the generating quadrature from the axis's origin. RETIRED at C2 of
      #794 (the consumers read ``axis.formed``): the set is empty, with its control that the same walk finds the spelling in a planted source;
    * the DOOR spellings by which a direction set was told by its support's class: ``isinstance(<x>, (Sphere, Quotient))`` and
      ``case Points(support=Sphere() | Quotient())``. RETIRED at the N12 amendment (Q36): the set is empty, and the question is asked at the 7 declared
      sites of the ONE predicate, ``Manifold.is_direction_set`` (an attribute read, so a second spelling of the test cannot hide in a ``match``).

    C5 fate (N12): the case half is subsumed by G7 (retire it there, in the same commit).
    """
    import ast
    import pathlib
    root = pathlib.Path(orpheus.__file__).parent
    case_sites: set[tuple[str, str]] = set()
    door_sites: set[tuple[str, str]] = set()
    predicate_sites: set[tuple[str, str]] = set()
    parsed = 0

    def _is_case_spelling(n) -> bool:
        return isinstance(n, ast.MatchClass) and getattr(n.cls, "id", getattr(n.cls, "attr", "")) == "FromQuadrature"

    def _tested_class_names(fn) -> set[str]:
        """The class names a function tests: every ``case Cls(...)`` pattern (nested in an or-pattern or a keyword pattern as well) and every class of an ``isinstance`` spec."""
        out: set[str] = set()
        for n in ast.walk(fn):
            if isinstance(n, ast.MatchClass):
                out.add(getattr(n.cls, "id", getattr(n.cls, "attr", "")))
            if isinstance(n, ast.Call) and getattr(n.func, "id", "") == "isinstance" and len(n.args) == 2:
                spec = n.args[1]
                out.update(getattr(e, "id", getattr(e, "attr", "")) for e in (spec.elts if isinstance(spec, ast.Tuple) else [spec]))
        return out

    def _is_door_function(fn) -> bool:
        """A function that tests BOTH ``Sphere`` and ``Quotient`` by class, in any spelling: one ``isinstance`` over the pair, two separate ``isinstance`` calls, ``case Sphere() | Quotient(base=Sphere())``."""
        names = _tested_class_names(fn)
        return "Sphere" in names and bool(names & {"Quotient", "FlatQuotient", "SphereQuotient", "TrivialQuotient"})

    for f in root.rglob("*.py"):
        tree = ast.parse(f.read_text())
        parsed += 1
        for fn in ast.walk(tree):
            if not isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue
            where = (str(f.relative_to(root.parent)), fn.name)
            if _is_door_function(fn):
                door_sites.add(where)
            for n in ast.walk(fn):
                if _is_case_spelling(n):
                    case_sites.add(where)
                if isinstance(n, ast.Attribute) and n.attr == "is_direction_set":
                    predicate_sites.add(where)
    declared_case: set[tuple[str, str]] = set()
    # The one admitted function that tests both classes: ``Basis.invariance_group`` maps the support to its SYMMETRY GROUP (a different question from "is a direction set"), so it matches the partition for the group it reads.
    declared_door = {("orpheus/numerics/basis/base.py", "invariance_group")}
    declared_predicate = {
        ("orpheus/transport/frames/harmonic_frame.py", "for_space"),
        ("orpheus/transport/frames/harmonic_frame.py", "moment_space_on"),
        ("orpheus/sn/angular/closure.py", "__init__"),
        ("orpheus/numerics/trace.py", "_directional"),
        ("orpheus/numerics/measure.py", "phase"),
        ("orpheus/numerics/frame_faces.py", "_harmonic_basis"),
        ("orpheus/numerics/quadrature/directional.py", "reading_of"),
        ("orpheus/geometry/manifold.py", "is_direction_set"),  # TrivialQuotient: M/{e} is a direction set iff M is
    }
    planted = ast.parse("def f(x):\n    match x:\n        case FromQuadrature(q):\n            pass\n")
    assert any(_is_case_spelling(n) for n in ast.walk(planted)), "CENSUS BROKEN: the case spelling is blind to a planted member"
    assert parsed > 0, "CENSUS BROKEN: no source file was parsed"
    # the door walker, run on the SIX spellings the base had (each planted in its own function), finds all six; ``phase`` and ``frame_faces`` were the two the earlier walker missed
    spellings = {
        "isinstance over the pair": "def f(m):\n    return isinstance(m.support, (Sphere, Quotient))\n",
        "case Points(support=Sphere() | Quotient())": "def f(m):\n    match m:\n        case Points(support=Sphere() | Quotient()):\n            pass\n",
        "case Sphere() | Quotient(base=Sphere())": "def f(m):\n    match m.support:\n        case Sphere() | Quotient(base=Sphere()):\n            pass\n",
        "two separate isinstance calls": "def f(m):\n    if isinstance(m, Sphere):\n        return 1\n    if isinstance(m, Quotient):\n        return 2\n",
        "case Quotient(base=Sphere()) beside isinstance Sphere": "def f(m):\n    if isinstance(m, Sphere):\n        return 1\n    match m:\n        case Quotient(base=Sphere()):\n            return 2\n",
        "isinstance over a tuple and a case": "def f(m):\n    match m:\n        case Sphere():\n            pass\n    return isinstance(m, (Quotient,))\n",
        "an arm of the point quotient beside Sphere": "def f(m):\n    return isinstance(m, (Sphere, SphereQuotient))\n",
    }
    blind = [name for name, src in spellings.items() if not any(_is_door_function(fn) for fn in ast.walk(ast.parse(src)) if isinstance(fn, ast.FunctionDef))]
    assert not blind, f"CENSUS BROKEN: the door walker is blind to the planted spellings {blind}"
    assert not _is_door_function(next(fn for fn in ast.walk(ast.parse("def f(m):\n    return isinstance(m, Sphere)\n")) if isinstance(fn, ast.FunctionDef))), "CENSUS BROKEN: a lone Sphere test is no door"
    assert ("orpheus/numerics/basis/base.py", "invariance_group") in door_sites, "CENSUS BROKEN: the door walker is blind to a known member"
    assert parsed > 0, "CENSUS BROKEN: no source file was parsed"
    assert predicate_sites, "CENSUS BROKEN: no reader of the direction-set predicate anywhere"
    assert ("orpheus/transport/frames/harmonic_frame.py", "for_space") in predicate_sites, "CENSUS BROKEN: the predicate census is blind to a known member"
    assert predicate_sites == declared_predicate, f"predicate: extra {sorted(predicate_sites - declared_predicate)}; missing {sorted(declared_predicate - predicate_sites)}"
    assert case_sites == declared_case, f"case: extra {sorted(case_sites - declared_case)}; missing {sorted(declared_case - case_sites)}"
    assert door_sites == declared_door, f"door: extra {sorted(door_sites - declared_door)}; missing {sorted(declared_door - door_sites)}"


def test_O5_the_energy_axis_is_nodal_points_with_no_form_and_takes_no_origin():
    """Ruling 82 + Q2: an EnergyAxis is the points of its groups under NoForm, and takes no origin."""
    from orpheus.numerics.axis import EnergyAxis
    ax = EnergyAxis.synthetic(2)
    assert ax.kind is BasisKind.NODAL and isinstance(ax.form, NoForm)
    with pytest.raises(TypeError):  # Q2 ruling: EnergyAxis takes no origin= argument at all
        EnergyAxis("energy", (2,), origin=None)  # type: ignore[call-arg]


# ═════════════════════════════════════════════════════════════════════════
# Q — the support is content-encodable (Quotient)
# ═════════════════════════════════════════════════════════════════════════

def test_Q1_a_quotient_has_a_content_digest_and_its_sympy_fields_are_not_content():
    sx, sz = gauss_legendre_on_polar_orbit(8, "x").support, gauss_legendre_on_polar_orbit(8, "z").support
    assert isinstance(sx, Quotient)
    assert content_digest(sx) != content_digest(sz), "S²/O2_x and S²/O2_z must differ as content"
    assert content_digest(sx) == content_digest(gauss_legendre_on_polar_orbit(8, "x").support)
    # The quotient IS its key, so its fields are exactly (base, by), both compared; the SymPy presentation and
    # every other datum are derived members, cached on the instance and never part of its value or its content.
    compare = {f.name: f.compare for f in dataclasses.fields(SphereQuotient)}
    assert compare == {"base": True, "by": True}
    untouched = SphereQuotient(SPHERE, Realization.o2("x"))
    touched = SphereQuotient(SPHERE, Realization.o2("x"))
    touched.invariant_presentation, touched.section, touched.realization  # noqa: B018 -- fill the instance caches
    assert "invariant_presentation" in vars(touched) and "invariant_presentation" not in vars(untouched)
    assert content_digest(touched) == content_digest(untouched) == content_digest(sx)


# ═════════════════════════════════════════════════════════════════════════
# K — one identity key (design §5)
# ═════════════════════════════════════════════════════════════════════════

def _all_space_classes():
    for m in pkgutil.walk_packages(orpheus.__path__, "orpheus."):
        if ".derivations" in m.name or "_traced_memo_boot" in m.name:
            continue
        importlib.import_module(m.name)

    def subs(c):
        for s in c.__subclasses__():
            yield s
            yield from subs(s)
    return sorted(set(subs(FunctionSpace)), key=lambda c: c.__qualname__)


def test_K1_equality_and_hash_are_defined_once_on_the_base():
    """No subclass of ``FunctionSpace`` defines its own ``__eq__`` or ``__hash__``: equality and hash are the base's, over the content identity."""
    # the production family only: a test module may define a toy subclass
    classes = [c for c in _all_space_classes() if c.__module__.startswith("orpheus.")]
    names = {c.__qualname__ for c in classes}
    arms = {c.__qualname__ for c in typing.get_args(SpaceArms)}
    assert arms and arms <= names, \
        f"CENSUS BROKEN: the arms {sorted(arms)} are not all among {sorted(names)}"
    own = sorted(c.__qualname__ for c in classes if "__eq__" in vars(c) or "__hash__" in vars(c))
    assert own == [], f"{len(own)} of {len(classes)} space classes define their own __eq__/__hash__: {own}"
    assert "identity_key" in vars(FunctionSpace)






# ═════════════════════════════════════════════════════════════════════════
# R58 — the Galerkin test-space predicate is `frame.test is frame.basis`
# ═════════════════════════════════════════════════════════════════════════

def test_R58_a_petrov_galerkin_frame_whose_test_is_its_basis_gets_the_dressed_test_space():
    from orpheus.numerics.basis.spherical_harmonic_basis import SphericalHarmonicBasis
    b, m = SphericalHarmonicBasis(L=2), Quadrature.product(4, 8)
    pg = PetrovGalerkinFrame(b, m, b)
    _one(ff.test_space(pg), ff.basis_space(pg), "test_space(PG(b, m, b)) vs basis_space")
    assert not (ff.test_space(pg) == TensorSpace.of_axes(whole_on_mod_kernel(Axis.of_basis(b), Kind.MEASURE, VarianceChart.DENSITY))), "the pre-S7 undressed answer"
    g = GalerkinFrame(b, m)
    _one(ff.test_space(g), ff.basis_space(g), "control: the Galerkin frame")
