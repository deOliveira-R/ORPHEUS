r"""W2a unit A3, G3a: the adjoint of a composite is one value at its ends, read over A0's population (``tests/_harness/operator_ends.py``).

Two parts, each an instrument with its own population and drop breakdown (X2):

* the TYPE gate (exact): over the 520 structural instances the ``.H`` of every inner that is a sum or a word is an ``AdjointOperator``, except the sums of canonical
  maps, which distribute (D10, SQ42). The drop breakdown of the census is pinned, so that a mutation moving rows into the drops reddens it.
* the VALUE gate (an independent numpy oracle, SQ58 and SQ59): for each ``AdjointOperator`` row whose ends carry a diagonal metric, the dense matrix ``M`` of the inner
  is assembled from ``inner.apply`` on unit members, ``y_oracle = diag(g_V)^+ M^T diag(g_W) x`` is computed in numpy (no ``apply_transpose``, no ``apply_metric``, no leg),
  and ``max |y - y_oracle| <= max(n, m) eps max_i S_i`` with ``S = |G_V^+| |M^T| |G_W| |x|`` componentwise (the standard forward-error bound of the product). The gate
  pins 213 compared rows and the drop breakdown. What would break the bound: an inner whose ``apply`` is an iterative or approximate map, or a reduction whose error
  exceeds ``k eps`` per term; none is among the 213.

The two parts share their input with the production they test: ``inner.apply`` and ``V.metric_diagonal()`` are read on both sides, so a defect in the axis weights
themselves is on both sides of the comparison and is invisible here (by design of a formula gate); the rows of ``test_one_adjoint.py`` that build the metric by hand from the weights a
fixture was given (G3t) are where that input axis is independent.

A third part, the DOORS gate (SQ62.6): over the same 520 instances ``posed(op)``, ``op.H`` and ``AdjointOperator(op)`` agree on every one (a refusal of one is a refusal of the others).

Instrument: the population is built once (about 13 s). Every assertion reads alike under ``python -O`` and plain. First red: the type gate at design (a) (the distributed
adjoint gives an ``OperatorSum`` or ``OperatorProduct`` on all 80 composite inners) and the value gate under mutation M3-12 (the whole arm's raising action applies the metric).
"""

from __future__ import annotations

import collections
import functools
import zlib

import numpy as np
import pytest

from orpheus.numerics import operator as O
from orpheus.numerics.identification import WHOLE, LabelIdentification
from tests._harness import operator_ends as OE
from tools.ontology import w2_adjoint_feeder as F
from tests.gates.numerics.test_one_adjoint import _Refuser, _holder_census, _orpheus_texts

pytestmark = pytest.mark.foundation

EPS = float(np.finfo(float).eps)

#: Pinned (SQ57, SQ59): the type gate over the 520 structural instances of the population of 3098.
COMPOSITE_H_TYPES = {("OperatorProduct", "AdjointOperator"): 27, ("OperatorSum", "AdjointOperator"): 51, ("OperatorSum", "OperatorSum"): 2}
#: the census's own spelling of its drops (``tools/ontology/w2_adjoint_census.py``)
CENSUS_DROPS = {"H domain None": 33, "H refused": 40, "apply raised ValueError": 64, "apply raised TypeError": 14, "apply raised AttributeError": 4}
VALUE_ROWS = 213
VALUE_DROPS = {
    "H not AdjointOperator": 55,
    "H refused": 40,
    "no diagonal metric": 3,
    "apply TypeError": 54,
    "apply AttributeError": 38,
    "apply NotInCoordinateSpace": 25,
    "apply RuntimeError": 22,
    # A gather and a permutation refuse an array without their axis with ValueError (``_array_along_axis``),
    # so 50 drops read as ValueError where they read as IndexError: 8 of the gather, 42 of the permutation.
    "apply ValueError": 70,
}


@functools.cache
def population() -> OE.Population:
    return OE.build_population()


def _structural():
    return [i for i in population().instances if not i.derived]


@functools.cache
def _type_reading() -> tuple[dict, dict, dict]:
    composite: collections.Counter = collections.Counter()
    drops: collections.Counter = collections.Counter()
    h_types: collections.Counter = collections.Counter()
    for inst in _structural():
        op = inst.op
        try:
            H = op.H
        except Exception as error:  # noqa: BLE001 - the reading is of any refusal
            h_types["REFUSED:" + type(error).__name__] += 1
            drops["H refused"] += 1
            continue
        h_types[type(H).__name__] += 1
        if isinstance(op, (O.OperatorSum, O.OperatorProduct)):
            composite[(type(op).__name__, type(H).__name__)] += 1
        if H.domain is None:
            drops["H domain None"] += 1
            continue
        rng = np.random.default_rng(zlib.crc32(inst.path.encode()))
        try:
            c = rng.standard_normal(H.domain.n_coordinates)
            try:
                x = H.domain.member(c.reshape(H.domain.shape))
            except Exception:  # noqa: BLE001
                x = c.reshape(H.domain.shape)
            H.apply(x)
        except Exception as error:  # noqa: BLE001
            drops["apply raised " + type(error).__name__] += 1
    return dict(composite), dict(drops), dict(h_types)


def test_g3a_type_gate_the_adjoint_of_a_composite_is_one_adjoint_operator() -> None:
    """The ``.H`` of a sum or a word is an ``AdjointOperator`` (78 of 80: 27 words, 51 sums); the other 2 are sums of canonical maps and distribute (D10). The population is
    3098 instances, 520 structural; the drop breakdown is pinned. Control: the count of composite inners is non-zero and the planted shape is found."""
    pop = population()
    assert (len(pop.instances), pop.n_structural, len(_structural())) == (3098, 520, 520)
    composite, drops, h_types = _type_reading()
    assert composite == COMPOSITE_H_TYPES, composite
    assert drops == CENSUS_DROPS, drops
    assert h_types.get("AdjointOperator") == 425 and h_types.get("REFUSED:Unbound") == 30, h_types


def _coords(space, y):
    return np.asarray(space.coordinates_of(y), float).ravel()


def _pinv_diag(g: np.ndarray) -> np.ndarray:
    out = np.zeros_like(g)
    nz = g != 0
    out[nz] = 1.0 / g[nz]
    return out


@functools.cache
def _value_reading() -> tuple[list[tuple], dict]:
    drops: collections.Counter = collections.Counter()
    rows: list[tuple] = []
    for inst in _structural():
        op = inst.op
        try:
            H = op.H
        except Exception:  # noqa: BLE001
            drops["H refused"] += 1
            continue
        if type(H) is not O.AdjointOperator:
            drops["H not AdjointOperator"] += 1
            continue
        V, W = op.domain, op.codomain
        if V is None or W is None:
            drops["end None"] += 1
            continue
        try:
            gV, gW = V.metric_diagonal(), W.metric_diagonal()
        except Exception as error:  # noqa: BLE001
            drops["metric_diagonal " + type(error).__name__] += 1
            continue
        if gV is None or gW is None:
            drops["no diagonal metric"] += 1
            continue
        gV, gW = np.asarray(gV, float).ravel(), np.asarray(gW, float).ravel()
        n, m = V.n_coordinates, W.n_coordinates
        try:
            E = np.eye(n)
            M = np.stack([_coords(W, op.apply(V.member(E[i].reshape(V.shape)))) for i in range(n)], axis=1)
            xc = np.random.default_rng(zlib.crc32(inst.path.encode())).standard_normal(m)
            y = _coords(H.codomain, H.apply(H.domain.member(xc.reshape(H.domain.shape))))
        except Exception as error:  # noqa: BLE001
            drops["apply " + type(error).__name__] += 1
            continue
        yo = _pinv_diag(gV) * (M.T @ (gW * xc))
        S = float((np.abs(_pinv_diag(gV)) * (np.abs(M.T) @ (np.abs(gW) * np.abs(xc)))).max())
        rows.append((float(np.abs(y - yo).max()), S, max(n, m), inst.path, inst.cls))
    return rows, dict(drops)


def test_g3a_value_gate_the_value_is_the_numpy_formula_within_the_derived_bound() -> None:
    """213 compared rows (pinned, with the drop breakdown) and 0 of 213 exceed ``max(n, m) eps S``. A row whose oracle output is exactly 0 has ``S = 0`` and deviates 0.0.
    Teeth: M3-12 moves 73 rows into the drops (the pin reddens) and 133 of the 140 left exceed the bound."""
    rows, drops = _value_reading()
    assert len(rows) == VALUE_ROWS and drops == VALUE_DROPS, (len(rows), drops)
    over = [r for r in rows if r[0] > r[2] * EPS * r[1]]
    assert not over, f"{len(over)} of {len(rows)} rows exceed the derived bound; worst {max(over, key=lambda r: r[0] / max(r[2] * EPS * r[1], 1e-300))[3:]}"
    assert all(r[0] == 0.0 for r in rows if r[1] == 0.0)
    assert sum(1 for r in rows if r[4] in ("OperatorSum", "OperatorProduct")) == 50, "the composite inners among the compared rows"


def test_g3a_the_three_doors_agree_over_the_population() -> None:
    """SQ62.6, S4. Over the 520 structural instances ``posed(op)`` is True exactly when ``op.H`` builds and when ``AdjointOperator(op)`` builds, and the two refusals are the same
    type. Controls: the population holds refused instances (40, of which 30 ``Unbound`` and 10 not adjointable, the latter the ones the base's ``posed`` read True on), so the
    agreement is not read over a population with nothing to refuse. First red: 10 of 520 read ``posed`` True and build at the constructor while ``.H`` raises."""
    disagree, refused = [], collections.Counter()
    for inst in _structural():
        op = inst.op
        posed = O.posed(op)
        via_h = _outcome(lambda op=op: op.H)
        via_ctor = _outcome(lambda op=op: O.AdjointOperator(op))
        refused[via_h] += 1
        if not (via_h == via_ctor and posed is (via_h == "built")):
            disagree.append((inst.path, type(op).__name__, posed, via_h, via_ctor))
    assert refused["Unbound"] == 30 and refused["MissingAdjoint"] == 10 and refused["built"] == 480, dict(refused)
    assert not disagree, f"{len(disagree)} of 520 instances: the doors disagree: {disagree[:3]}"


def _outcome(thunk) -> str:
    try:
        thunk()
    except O.MissingAdjoint as error:
        return type(error).__name__
    return "built"


def test_g3a_the_label_arm_refuses_at_an_own_end_only_over_the_population() -> None:
    """SQ64.1, N1. Under the transport pairing's own label ``LabelIdentification({"angular"})`` over the structural instances with an angular-labelled end (174 of 520): no read leaks a
    ``KeyError`` or a ``ValueError``; an instance whose own ends the identification meets is never refused ``UnmetIdentification`` (it builds, or it is refused for a reason that names
    the part: ``Unbound`` or not adjointable); an instance with an own end it does not meet is refused ``UnmetIdentification`` unless an earlier arm
    refuses it. Before the repair 25 of the 174 (all ``OperatorProduct``) were refused ``UnmetIdentification`` at an interior atom with both own ends met.
    Controls: the population holds instances of each class of read (built, refused at an own end), so the counts are not over an empty class."""
    L = LabelIdentification(frozenset({"angular"}))
    read = [i for i in _structural() if any(e is not None and "angular" in getattr(e, "labels", ()) for e in (getattr(i.op, "domain", None), getattr(i.op, "codomain", None)))]
    assert len(read) == 174, len(read)
    table: collections.Counter = collections.Counter()
    interior = []
    for inst in read:
        op = inst.op
        ends = [getattr(op, "domain", None), getattr(op, "codomain", None)]
        own_met = all(e is None or L.meets(e) is None for e in ends)
        outcome = _outcome(lambda op=op: op.adjoint(L))
        table[(own_met, outcome)] += 1
        if own_met and outcome == "UnmetIdentification":
            interior.append((inst.path, type(op).__name__))
    assert not interior, f"{len(interior)} of 174 refused at an interior atom with both own ends met: {interior[:3]}"
    assert dict(table) == {(True, "built"): 98, (False, "UnmetIdentification"): 76}, dict(table)  # the 25 of 174 that were refused at an interior atom now build (73 + 25)
    disagree = [(inst.path, type(inst.op).__name__) for inst in read
                if not (O.posed(inst.op, L) is (_outcome(lambda op=inst.op: op.adjoint(L)) == "built") and _outcome(lambda op=inst.op: op.adjoint(L)) == _outcome(lambda op=inst.op: O.AdjointOperator(op, L)))]
    assert not disagree, f"{len(disagree)} of 174: the three doors disagree under the label arm: {disagree[:3]}"


# ── W2a A5b: the placement over ``operands`` on the population ─────────


#: The holders the annotations do not show, met at run time over the population.
_UNSEEN_BY_ANNOTATION = ("AxisRetractionOperator", "DSACorrection", "IsotropicFission", "RadialCharacteristicEmission", "RankOneReemission", "ScaledOrdinatePermutation", "TensorProductOperator", "ZeroMap")


#: The diffusion objects that hold an unplaced identity and state both ends.
_HELD_IDENTITY = ("diffusion.loss", "diffusion.loss._terms[3][1]", "diffusion.pencil.lhs", "diffusion.resolvent", "diffusion.resolvent.H", "diffusion.resolvent.H._dual", "diffusion.resolvent.dual()")


def test_g4place_the_unplaced_leaves_of_the_population_and_the_holders_of_a_mirror() -> None:
    """Over the population ``_unplaced_leaves`` finds unplaced leaves on 40 objects (31 identities, 1 zero, 8 sums of them) and on none that states an end; each of the 7 diffusion objects that hold an
    unplaced identity is placed on its own ends as itself. Red: with the parts walked and no placement rule, the 7 raise ``TypeError``."""
    byid = {i.path: i.op for i in population().instances}
    found = {p: O._unplaced_leaves(op) for p, op in byid.items() if O._unplaced_leaves(op) is not None}
    counts = collections.Counter(type(byid[p]).__name__ for p in found)
    assert counts == {"IdentityOperator": 31, "OperatorSum": 8, "ZeroOperator": 1}, counts
    assert not [p for p in found if byid[p].domain is not None or byid[p].codomain is not None]
    for path in _HELD_IDENTITY:
        op = byid[path]
        assert O._placed(op, op.domain, op.codomain) is op, path


def test_g4hold_every_holder_seen_at_run_time_states_its_parts() -> None:
    """Over the population, the classes that hold an operator in an attribute or a container are 37; the 8 the annotations do not show (the AST reader of G4hold reads neither as stating nor as closed)
    are pinned by name."""
    from collections.abc import Mapping

    def holds(v: object, depth: int = 0) -> bool:
        if isinstance(v, O.LinearOperator):
            return True
        if depth < 3 and isinstance(v, (tuple, list)):
            return any(holds(x, depth + 1) for x in v)
        return depth < 3 and isinstance(v, Mapping) and any(holds(x, depth + 1) for x in v.values())

    holders: set[str] = set()
    for inst in population().instances:
        o = inst.op
        held = dict(getattr(o, "__dict__", {}))
        held |= {s: getattr(o, s) for c in type(o).__mro__ for s in getattr(c, "__slots__", ()) if hasattr(o, s)}
        if any(holds(v) for v in held.values()):
            holders.add(type(o).__name__)
    census = _holder_census(_orpheus_texts())
    assert len(holders) == 37, sorted(holders)
    missed = holders - set(census["stated"]) - set(census["closed"])
    assert sorted(missed) == sorted(_UNSEEN_BY_ANNOTATION), sorted(missed)


# ─────────────────────── the undecided set, equal ends, the two forms, the legs (W2a A5b) ───────────────────────

_UNDECIDED_BY_CLASS = {"HarmonicReconstructionOperator": 2, "LegendreMomentTransfer": 7, "ScatteringOperator": 1, "N2NOperator": 1, "_DualOperator": 21}


def _singular_space():
    return OE._space1([1.0, 2.0, 0.0])


def _regular_space():
    return OE._space1([1.0, 2.0, 3.0])


def test_g4d_the_undecided_set_is_pinned_by_class() -> None:
    from tools.ontology.w2_adjoint_census import posed, undecided_atoms

    instances = population().instances
    found = undecided_atoms(instances)
    assert dict(collections.Counter(i.cls for i in found)) == _UNDECIDED_BY_CLASS
    singular = {id(i.op): i.op for i in posed(instances) if WHOLE.kernel_basis(i.op.domain).shape[1]}
    assert (len(singular), sum(O.descent_proof(op, WHOLE) is not None for op in singular.values())) == (94, 45), "of the objects with a singular domain, the ones a law decides"
    V = _singular_space()
    planted = OE.Instance("_Refuser", "planted.refuser", "planted", False, None, _Refuser(OE._MA, V, V))
    assert len(undecided_atoms([*instances, planted])) == len(found) + 1


def test_g4eq_operators_that_compare_equal_have_equal_ends() -> None:
    from tools.ontology.w2_adjoint_census import equal_ends

    read, unequal = equal_ends(population().instances)
    assert (sum(read.values()), len(read)) == (8075, 10)
    assert not unequal
    planted = [OE.Instance("_SameKey", f"planted.{k}", "planted", False, None, _SameKey(OE._MA, V, V)) for k, V in enumerate((_singular_space(), _regular_space()))]
    assert dict(equal_ends(planted)[1]) == {"_SameKey": 1}


def test_g4v_the_two_probe_forms_give_one_verdict_and_bitwise_equal_images() -> None:
    from tools.ontology.w2_adjoint_census import label_arm_mints, two_forms

    assert two_forms(population().instances) == {"objects": 94, "both": 35, "differ": 0, "images": 299, "bitwise": 299}  # 299 = 264 images of kernel columns and 35 gain images
    assert label_arm_mints(population().instances) == (722, 0)
    V = _singular_space()
    planted = OE.Instance("_TwoBodies", "planted.two", "planted", False, None, _TwoBodies(OE._MK, V, V))
    seen = two_forms([planted])
    assert (seen["both"], seen["differ"]) == (1, 1) and seen["bitwise"] < seen["images"]


def test_g4t_every_leg_of_the_population_descends_by_law_and_by_the_exact_test() -> None:
    legs = [i.op for i in population().instances if type(i.op) is O.RieszLeg]
    reads = singular = singular_whole = 0
    wrong = []
    for leg in legs:
        for d in (WHOLE, *(LabelIdentification(frozenset({label})) for label in getattr(leg.domain, "labels", ()) or ())):
            if d.meets(leg.domain) is not None or d.meets(leg.codomain) is not None:
                continue
            reads += 1
            if O.descent_proof(leg, d) is not O.DescentVerdict.DESCENDS:
                wrong.append(("law", leg, d))
            kernel = d.kernel_basis(leg.domain)
            if kernel.shape[1] == 0:
                continue
            singular += 1
            singular_whole += d is WHOLE
            if O._probe(leg, leg.domain, kernel, d) is not O.DescentVerdict.DESCENDS:
                wrong.append(("exact", leg, d))
    assert (len(legs), reads, singular, singular_whole) == (850, 1572, 52, 28)
    assert wrong == []


class _SameKey(OE._DenseOp):
    """Compares equal to every other of its class, whatever its ends."""

    def __eq__(self, other):
        return type(other) is type(self)

    def __hash__(self):
        return hash(type(self))


class _TwoBodies(OE._DenseOp):
    """Acts on a typed member as its matrix and on a bare array as that matrix plus a leak."""

    def apply(self, x):
        values = np.asarray(getattr(x, "values", x))
        y = super().apply(values)
        if isinstance(x, np.ndarray):
            y = y + values.ravel()[2] * np.array([1.0, 0.0, 0.0]).reshape(y.shape)
        return y


# ── G4r (W2a A5b stage 5): the involution over the population ────────────────────────────────────────────────────────────


def test_g4r_the_involution_moves_no_value_and_names_what_it_cannot_read() -> None:
    """``A.H.H`` against ``A`` over the 32 objects of the undecided set and the objects of one adjoint solve on a singular trace. The 32 are no longer returned (``A.H.H`` is the formal arrow) and
    of them 30 are read with no value moved on the codomain's live block; the solve's 5 objects all descend and are returned.

    2 of the 32 are unread for cause: ``sn_box_p1.system.loss._blocks[0][0]._terms[1][1].source_reconstruction`` and ``..._terms[2][1].source_reconstruction``. Their ``HarmonicReconstructionOperator``
    takes only a typed moment carrier, the legs of the formal arrow hand it a bare array, and their sum mints no typed member (#788, #615; the typed carrier of W3 closes both)."""
    from tools.ontology.w2_adjoint_census import undecided_atoms

    undecided = undecided_atoms(population().instances)
    got = F.involution(population(), undecided)
    assert (got.objects, got.not_returned, got.moved) == (32, 32, ())
    root = "sn_box_p1.system.loss._blocks[0][0]._terms[{}][1].source_reconstruction"
    assert got.unread == (root.format(1), root.format(2))
    solve = F.involution(population(), F.solve_objects())
    assert (solve.objects, solve.not_returned, solve.moved, solve.unread) == (5, 0, (), ())


def test_g4r_a_planted_leaking_object_whose_double_adjoint_is_the_formal_arrow_is_counted_as_moved() -> None:
    class Promising(OE._DenseOp):
        promises_to_tolerance = True

    V = OE._space1([1.0, 2.0, 0.0])
    planted = OE.Instance("Promising", "planted.moving", "planted", False, None, Promising(OE._MA, V, V))
    got = F.involution(population(), [planted])
    assert (got.not_returned, got.moved) == (1, ("planted.moving",))
