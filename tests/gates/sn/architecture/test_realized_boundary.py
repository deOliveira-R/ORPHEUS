r"""Gates of the typed realized boundary operators ``orpheus/sn/boundary/realized_operators.py`` (wave 2, slice S2b).

Spec: ``.claude/plans/wave2_boundary_carve.md`` section 2.6 (the types), section 3 (laws L-A, L-E) and section 6.2 (S2b
gates 14 to 18 and 20). PLACEMENT: the spec names ``tests/gates/sn/operators/``; this file lives in ``tests/gates/sn/architecture/``
because the ``operators`` directory's ``conftest.py`` imports ``tests/gates/sn/_test_helpers.py``, which still imports the
retired ``BC``: a gate there has a conftest abort for its base red, which hides its own reason and aborts every file of the
same pytest invocation. ``architecture/`` has no conftest, so each gate fails at the line it names. The module under test
does not exist at the base tip: every row's first red is the missing module (the
accessor ``ro()`` of the helper imports it at first use), except the mass census, which reads only numerics and is green
today (it is the PRECONDITION of the divisor rule, run first as the spec asks).

What the types are
==================

Realization is a functor on the response network: the empty network goes to ``ZeroMap``, ``s * SpecularChain`` to
``ScaledOrdinatePermutation`` (``s P_pi``), ``d * DiffuseChain`` to ``RankOneReemission`` (``d (E o Rt)``), a sum to
``RealizedSum``. Each fact the consumers read (``return_fraction``, ``permutes_ordinates``, ``domain_face``,
``is_vacuum``) is a PROPERTY derived from the constructor's parameters ``(alpha, ..., face, method)``, and the operator
``inner`` is derived too, from the spaces read off the trace ladder: no fact is a field beside the operator, so a lying
``alpha`` is unspellable.

The ladder (``rests_on`` edges are declared on the tests)::

    test_the_mass_census_...                    precondition (numerics only; green at the base tip)
    test_the_constructors_take_exactly_...      foundation: the signatures
    test_the_typed_operators_answer_...         foundation: the facts of each type
        ^
    test_return_fraction_is_the_measured_...    edge: the fact equals the measured J-/J+ of the built operator
        ^
    test_reciprocity_...                        interior: L-A (i) on S16
    test_the_left_eigenvector_rider_...         interior: L-A (iv), with an independent witness
    test_the_algebra_object_delegates           composition: apply, transpose, spaces, identity
    test_the_declared_and_the_realized_composition_meet   composition: the chains' tiers meet the spaces

Mutations for the reviewers (each on a COPY of ``realized_operators.py`` built by transforming ``inspect.getsource``;
the verdict is per arm, and the measured red sets are in ``scratch/wave2_s2b/battery/``):

* M-free-norm: ``RankOneReemission`` takes a free ``norm`` argument (the lying-parameter shape DRAFT 2 left open):
  reddens ``test_the_constructors_take_exactly_their_parameters``.
* M-alpha-squared: the builders scale by ``alpha**2``: reddens the ratio gate and the rider (the one-vector ratio is
  the weaker witness, the array identity of the rider is the stronger).
* M-outflow-divisor: ``RankOneReemission`` divides by the OUTFLOW mass: reddens only on the asymmetric-trace rows
  (``M_+ != M_-``), the first red of law L-A (iv): on every shipped quadrature ``M_+ == M_-`` bitwise (the census), so
  no symmetric row can see it.
* M-sum-fsum (RETIRED at the S2b amend): a sum has at most two leaf terms, so ``fsum`` and left-to-right addition agree on
  every reachable sum and no row can separate them.
* M-reciprocity: a Lambertian weighted by ``c |mu|`` (``R ~ mu'^2``): reddens the reciprocity gate.
* M-stored-alpha: ``return_fraction`` becomes a stored field set by hand: reddens ``test_a_fact_cannot_be_set_by_hand``.
"""

from __future__ import annotations

import dataclasses
import functools
import inspect
import math
import operator

import numpy as np
import pytest

from tests.gates.sn.architecture import _realized_boundary_helpers as H
from orpheus.numerics.factor import Factor, Kind
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.space import TensorSpace
from orpheus.numerics.trace import face_form_weights
from orpheus.geometry.face import Face

_THIS = "tests/gates/sn/architecture/test_realized_boundary.py"

#: Slab traces of the four quadratures of the B3.4c measurement, per face.
_QUADS = ("gl8", "product(2,4)", "ls6", "lebedev17")
_FACES = (Face(0, -1), Face(0, +1))


def _build(kind: str, quad_name: str, face: str, *, alpha: float = 0.7):
    """One typed operator of ``kind`` on ``face`` of the slab trace of ``quad_name``; returns ``(op, quad, method)``."""
    quad = H.QUADRATURES[quad_name]()
    method = H.method_of(quad)
    R = H.ro()
    if kind == "zero":
        op = R.ZeroMap(face=face, method=method)
    elif kind == "specular":
        op = H.scaled_ordinate_permutation(alpha, H.mirror_pairing(quad, face), face, face, method)
    elif kind == "translation":
        partner = Face(0, +1) if face == Face(0, -1) else Face(0, -1)
        op = H.scaled_ordinate_permutation(1.0, H.identity_pairing(quad), face, partner, method)
    elif kind == "diffuse":
        op = R.RankOneReemission(alpha=alpha, face=face, method=method)
    elif kind == "sum":
        a = H.scaled_ordinate_permutation(0.3, H.mirror_pairing(quad, face), face, face, method)
        b = R.RankOneReemission(alpha=0.5, face=face, method=method)
        op = R.RealizedSum(terms=(a, b))
    else:  # pragma: no cover
        raise ValueError(kind)
    return op, quad, method


# ═════════════════════════════════════════════════════════════════════════════
# The precondition: the divisor rule (section 2.6, "The divisor rule"; R-11)
# ═════════════════════════════════════════════════════════════════════════════

#: The registry's population, listed HERE (a gate over a list owes its input count, X2). Gauss-Legendre, level-symmetric,
#: Lebedev and product rules, the four families of ``quadrature_registry``.
_CENSUS = (
    [(f"gl{n}", lambda n=n: H.quadrature_class().gauss_legendre(n_ordinates=n)) for n in (2, 4, 8, 16, 32, 64)]
    + [(f"ls{s}", lambda s=s: H.quadrature_class().level_symmetric(sn_order=s)) for s in (2, 4, 6, 8, 10, 12, 14, 16)]
    + [(f"lebedev{o}", lambda o=o: H.quadrature_class().lebedev(o)) for o in (3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31)]
    + [(f"product({a},{b})", lambda a=a, b=b: H.quadrature_class().product(n_mu=a, n_phi=b)) for a, b in ((2, 4), (4, 4), (4, 8), (8, 8), (8, 16), (16, 16))]
)

#: Pairs ``(quadrature, face)`` whose inflow and outflow masses differ in a bit. Section 8 row R-11 lists them by
#: quadrature BEFORE the commit; empty today (``[M]`` 70 of 70 pairs equal, 2026-10-23).
DECLARED_MASS_EXCEPTIONS: frozenset[tuple[str, str]] = frozenset()


@pytest.mark.foundation
def test_the_mass_census_inflow_equals_outflow_on_every_registry_rule() -> None:
    r"""``M_+ == M_-`` bitwise (the plain ``np.sum`` of ``w |Omega.n|`` over each half-trace) for every rule of the
    registry and both faces of a slab, or the pair is listed in :data:`DECLARED_MASS_EXCEPTIONS` (section 8, R-11).

    This is the divisor rule's precondition: the Lambertian image divides by the INFLOW mass, which equals the shipped
    OUTFLOW divisor exactly where these two sums are bit-equal, so the carry is bit-identical there. Population: 35
    rules times 2 faces, printed in the failure message. The control is the asymmetric trace of law L-A (iv): a rule
    whose outflow weights are scaled reads UNEQUAL, so a census that compared nothing could not pass it.

    Red input: none today (the census is green: a precondition, not a defect). It reddens on a registry rule whose
    half-trace masses differ, which is exactly the case section 8 row R-11 must then list.
    """
    unequal = []
    for name, build in _CENSUS:
        quad = build()
        method = H.method_of(quad)
        for face in _FACES:
            m_out, m_in = H.trace_weights(method, face)
            if float(np.sum(m_out)) != float(np.sum(m_in)):
                unequal.append((name, face))
    population = len(_CENSUS) * len(_FACES)
    assert population == 70, f"the census population changed: {population} pairs"
    assert frozenset(unequal) == DECLARED_MASS_EXCEPTIONS, f"{len(unequal)} of {population} (quadrature, face) pairs have M_+ != M_-: {unequal}; list them in R-11"
    proxy, method = H.asymmetric_method()
    m_out, m_in = H.trace_weights(method, Face(0, +1))
    assert float(np.sum(m_out)) != float(np.sum(m_in)), "the control: the scaled trace must read M_+ != M_-"


# ═════════════════════════════════════════════════════════════════════════════
# Gate 14: the facts are properties of the types
# ═════════════════════════════════════════════════════════════════════════════


@pytest.mark.foundation
def test_the_constructors_take_exactly_their_parameters() -> None:
    r"""The parameters ARE the type: ``ZeroMap(face, method)``, ``ScaledOrdinatePermutation(alpha, permutation, face,
    partner, method)``, ``RankOneReemission(alpha, face, method)``, ``RealizedSum(terms)``. No ``inner`` argument, and no
    ``norm``, ``contraction_weights`` or ``inflow_extent`` (all three are READ from the trace's half-spaces), so the
    lying-parameter shape DRAFT 2 left open is unspellable.

    Red input: the module does not exist at the base tip. Mutation M-free-norm: a ``RankOneReemission`` that takes a
    free ``norm`` reddens it.
    """
    R = H.ro()
    expected = {
        "ZeroMap": {"face", "method"},
        "ScaledOrdinatePermutation": {"alpha", "permutation", "face", "partner", "method"},
        "RankOneReemission": {"alpha", "face", "method"},
        "RealizedSum": {"terms"},
    }
    for name, parameters in expected.items():
        got = set(inspect.signature(getattr(R, name)).parameters)
        assert got == parameters, f"{name} takes {sorted(got)}, the spec says {sorted(parameters)}"
    for forbidden in ("inner", "norm", "contraction_weights", "inflow_extent"):
        for name in expected:
            assert forbidden not in inspect.signature(getattr(R, name)).parameters, f"{name} takes a {forbidden!r} argument"


@pytest.mark.foundation
@pytest.mark.rests_on(f"{_THIS}::test_the_constructors_take_exactly_their_parameters")
@pytest.mark.parametrize("quad_name", ("gl8", "lebedev17"))
@pytest.mark.parametrize("face", _FACES)
def test_the_typed_operators_answer_from_their_type(quad_name: str, face: str) -> None:
    r"""Each type answers the five questions the consumers ask of a realized face, from its own parameters:

    * ``ZeroMap``: ``is_vacuum`` True, ``return_fraction`` 0.0, ``permutes_ordinates`` False, ``domain_face == face``;
    * ``ScaledOrdinatePermutation`` of a mirror: ``permutes_ordinates`` True, ``return_fraction == alpha``,
      ``domain_face == partner``; of the identity with a partner (the translation wrap): ``permutes_ordinates`` False;
    * ``RankOneReemission``: ``permutes_ordinates`` False, ``return_fraction == alpha``, ``domain_face == face``;
    * ``RealizedSum``: ``return_fraction`` is the ``math.fsum`` of its terms' (bit-exact on a sum whose left-to-right
      float sum differs), ``permutes_ordinates`` False, ``is_vacuum`` False.

    Red input: the module does not exist at the base tip. Mutation: ``return_fraction`` of the sum as a plain ``sum``
    (M-sum-fsum, rows below); a mirror reporting ``permutes_ordinates`` False.
    """
    zero, _, _ = _build("zero", quad_name, face)
    assert zero.is_vacuum is True and zero.return_fraction == 0.0 and zero.permutes_ordinates is False and zero.domain_face == face

    mirror, _, _ = _build("specular", quad_name, face, alpha=0.7)
    assert mirror.is_vacuum is False and mirror.permutes_ordinates is True
    assert mirror.return_fraction == 0.7 and mirror.domain_face == face

    wrap, _, _ = _build("translation", quad_name, face)
    partner = Face(0, +1) if face == Face(0, -1) else Face(0, -1)
    assert wrap.permutes_ordinates is False and wrap.return_fraction == 1.0 and wrap.domain_face == partner

    diffuse, _, _ = _build("diffuse", quad_name, face, alpha=0.3)
    assert diffuse.permutes_ordinates is False and diffuse.return_fraction == 0.3 and diffuse.domain_face == face and diffuse.is_vacuum is False

    total, quad, method = _build("sum", quad_name, face)
    assert total.permutes_ordinates is False and total.is_vacuum is False and total.domain_face == face
    assert total.return_fraction == math.fsum([0.3, 0.5])

    # a wall has at most two chains (one specular, one diffuse), so a sum has at most two leaf terms and a two-term float addition is
    # correctly rounded: ``math.fsum`` and the left-to-right addition agree on every reachable sum (the three-term row that once
    # separated them is a repeated chain, which the parse refuses: ``test_the_sum_is_parsed_as_the_declared_cone``).
    assert total.return_fraction == 0.3 + 0.5


@pytest.mark.foundation
@pytest.mark.rests_on(f"{_THIS}::test_the_constructors_take_exactly_their_parameters")
def test_alpha_is_a_scale_in_the_half_open_unit_interval_and_the_sum_is_parsed() -> None:
    r"""``alpha`` lies in ``(0, 1]``: ``0`` is the ``ZeroMap`` (refused here), ``> 1`` is super-Markov, NaN and negative
    are not scales. ``RealizedSum`` is parsed: fewer than two terms, a ``ZeroMap`` term (a zero term is the empty
    network's image and is never summed) and terms on different faces are refused at construction. The controls
    construct (``alpha`` 1.0 and ``1e-12``; two terms on one face), so a type that refused everything cannot pass.

    Red input: the module does not exist at the base tip.
    """
    R = H.ro()
    quad = H.QUADRATURES["gl8"]()
    method = H.method_of(quad)
    pairing = H.mirror_pairing(quad, Face(0, +1))
    for bad in (0.0, -0.1, 1.0000000000000002, 2.0, float("nan"), float("inf")):
        with pytest.raises(ValueError):
            H.scaled_ordinate_permutation(bad, pairing, Face(0, +1), Face(0, +1), method)
        with pytest.raises(ValueError):
            R.RankOneReemission(alpha=bad, face=Face(0, +1), method=method)
    for good in (1.0, 1e-12):
        H.scaled_ordinate_permutation(good, pairing, Face(0, +1), Face(0, +1), method)
        R.RankOneReemission(alpha=good, face=Face(0, +1), method=method)
    a = H.scaled_ordinate_permutation(0.2, pairing, Face(0, +1), Face(0, +1), method)
    b = R.RankOneReemission(alpha=0.3, face=Face(0, +1), method=method)
    c = R.RankOneReemission(alpha=0.3, face=Face(0, -1), method=method)
    R.RealizedSum(terms=(a, b))
    with pytest.raises(ValueError):
        R.RealizedSum(terms=(a,))
    with pytest.raises(ValueError):
        R.RealizedSum(terms=(a, R.ZeroMap(face=Face(0, +1), method=method)))
    with pytest.raises(ValueError):
        R.RealizedSum(terms=(a, c))


@pytest.mark.foundation
@pytest.mark.rests_on(f"{_THIS}::test_the_typed_operators_answer_from_their_type")
def test_a_fact_cannot_be_set_by_hand() -> None:
    r"""The facts are derived, never stored: assigning ``alpha`` or a fact raises, and ``dataclasses.replace(op,
    alpha=...)`` REBUILDS the operator, so the rebuilt ``return_fraction`` and the rebuilt matrix both carry the new
    scale (the matrix is the array witness that ``inner`` is derived from ``alpha``, not stored beside it).

    Red input: the module does not exist at the base tip. Mutation M-stored-alpha: a ``return_fraction`` stored as a
    settable field.
    """
    R = H.ro()
    op, quad, method = _build("specular", "gl8", Face(0, +1), alpha=0.7)
    for name, value in (("alpha", 0.2), ("return_fraction", 0.2), ("permutes_ordinates", False), ("domain_face", Face(0, -1)), ("inner", None)):
        with pytest.raises(AttributeError):
            setattr(op, name, value)
    n = H.n_outflow(method, Face(0, +1))
    before = H.dense(op, n)
    rebuilt = dataclasses.replace(op, alpha=0.3)
    after = H.dense(rebuilt, n)
    assert rebuilt.return_fraction == 0.3 and after.max() == 0.3 and before.max() == 0.7
    assert isinstance(rebuilt, R.ScaledOrdinatePermutation)
    diffuse, _, _ = _build("diffuse", "gl8", Face(0, +1), alpha=0.7)
    scaled = dataclasses.replace(diffuse, alpha=0.35)
    assert scaled.return_fraction == 0.35
    np.testing.assert_allclose(H.dense(scaled, n), 0.5 * H.dense(diffuse, n), rtol=4 * np.finfo(float).eps, atol=0.0)


# Rider (b) of the WF2.2 record (an ``OrdinatePairing`` carrier) is decided NOT adopted (``realized_operators.py`` docstring): the facts
# a false permutation could corrupt are checked by the constructor itself, which
# ``test_a_pairing_that_does_not_cross_or_moves_measure_is_refused_at_construction`` witnesses. The strict xfail and the RECORD row
# that stood for the carrier are retired with the decision.


# ═════════════════════════════════════════════════════════════════════════════
# Gate 15: return_fraction is the measured partial-current ratio (ERR-094's collapse trigger)
# ═════════════════════════════════════════════════════════════════════════════


@pytest.mark.l1
@pytest.mark.catches("ERR-094")
@pytest.mark.rests_on(f"{_THIS}::test_the_typed_operators_answer_from_their_type", f"{_THIS}::test_the_mass_census_inflow_equals_outflow_on_every_registry_rule")
@pytest.mark.parametrize("kind", ("zero", "specular", "translation", "diffuse", "sum"))
@pytest.mark.parametrize("quad_name", _QUADS)
@pytest.mark.parametrize("face", _FACES)
def test_return_fraction_is_the_measured_partial_current_ratio(kind: str, quad_name: str, face: str) -> None:
    r"""For each type built over a synthetic positive outflow, ``J^- / J^+`` of the built operator's image equals
    ``return_fraction`` to ``1e-12``, with ``J^+ = sum(w|mu| psi)`` over ``Gamma_+`` and ``J^-`` the same over
    ``Gamma_-``, both in the ladder's metric (read from the half-spaces).

    This is the law-L-A witness that collapses ERR-094 structurally: the day an angle-dependent reflectivity ships, its
    realizer computes ``return_fraction`` on the actual trace and the type carries it. A ``ZeroMap`` returns nothing
    (``J^- = 0``). It is the WEAKER witness of the pair (one vector): the array identity of the rider gate is the
    stronger. Red input: the module does not exist at the base tip. Mutation M-alpha-squared: a builder scaling by
    ``alpha**2`` reads ``0.49`` against ``0.7``.
    """
    op, quad, method = _build(kind, quad_name, face, alpha=0.7)
    n_out = H.n_outflow(method, face)
    psi = H.positive_outflow(n_out)
    if kind == "translation":
        domain_face = op.domain_face
        m_out, _ = H.trace_weights(method, domain_face)
        _, m_in = H.trace_weights(method, face)
        psi = H.positive_outflow(H.n_outflow(method, domain_face))
    else:
        m_out, m_in = H.trace_weights(method, face)
    j_plus = float(np.sum(m_out * psi))
    j_minus = float(np.sum(m_in * np.asarray(op.apply(psi))))
    assert abs(j_minus / j_plus - op.return_fraction) <= 1e-12, f"{kind} on {quad_name}/{face}: J-/J+ = {j_minus / j_plus!r}, return_fraction = {op.return_fraction!r}"


# ═════════════════════════════════════════════════════════════════════════════
# Gate 16: reciprocity (law L-A (i))
# ═════════════════════════════════════════════════════════════════════════════


@pytest.mark.l1
@pytest.mark.rests_on(f"{_THIS}::test_return_fraction_is_the_measured_partial_current_ratio")
@pytest.mark.parametrize("face", _FACES)
def test_reciprocity(face: str) -> None:
    r"""Law L-A (i): :math:`M_+^{-1} B^{\mathsf T} M_- = P_{\rm rev}\, B\, P_{\rm rev}` for the specular and the
    Lambertian realized operators on an S16 slab face (``M_\pm`` the half-space metrics read from the ladder, ``P_rev``
    the :math:`\mu \to -\mu` reversal built by matching direction cosines, never from the realizer). ``array_equal`` for
    the specular image (its entries are ``alpha`` and the paired weights are bit-equal), ``1e-15`` for the Lambertian.

    The control makes the gate able to fail: the same check applied to the non-reciprocal matrix
    ``R(mu' -> mu) ~ mu'^2`` (the Lambertian built with ``c |mu|``) reads a defect orders above the bound.

    Red input: the module does not exist at the base tip; mutation M-reciprocity.
    """
    quad = H.QUADRATURES["gl16"]()
    method = H.method_of(quad)
    n = H.n_outflow(method, face)
    spec, _, _ = _build("specular", "gl16", face, alpha=0.7)
    diff, _, _ = _build("diffuse", "gl16", face, alpha=0.3)
    assert H.reciprocity_defect(H.dense(spec, n), quad, method, face) == 0.0
    assert H.reciprocity_defect(H.dense(diff, n), quad, method, face) <= 1e-15

    m_out, m_in = H.trace_weights(method, face)
    mu_out = np.abs(np.asarray(quad.mean_axis_cosine(0), dtype=float))[np.asarray(method.half_range(face).outflow.array())]
    wrong = np.ones((m_in.size, 1)) * (m_out * mu_out)[None, :] * 0.3 / float(np.sum(m_in))
    assert H.reciprocity_defect(wrong, quad, method, face) > 1e-3, "the control: a non-reciprocal response must read a defect"


# ═════════════════════════════════════════════════════════════════════════════
# Gate 17: the algebra object delegates; equality and hash are over the parameters
# ═════════════════════════════════════════════════════════════════════════════


@pytest.mark.foundation
@pytest.mark.rests_on(f"{_THIS}::test_the_typed_operators_answer_from_their_type")
@pytest.mark.parametrize("kind", ("zero", "specular", "translation", "diffuse", "sum"))
def test_the_algebra_object_delegates(kind: str) -> None:
    r"""``apply``, ``apply_transpose``, ``domain`` and ``codomain`` of each realized type equal those of
    the operator it builds (the shim contract of ``bound_compat.py:109-250``). Equality and hash are over the PARAMETERS (``type``, ``face``, ``partner``, ``alpha``, the
    permutation's index bytes), not over a stored operator:

    * two types with equal ``alpha`` and different ``partner`` compare unequal;
    * a type rebuilt from equal parameters (a new trace of the same quadrature) is equal, with an equal hash;
    * a type compared with its builder's bare operator is unequal, in both directions;
    * the old shim's string ``__eq__`` arm (#553) is NOT carried: ``op == "reflective"`` and ``op == "vacuum"`` are False.

    Red input: the module does not exist at the base tip. Mutation: a ``__eq__`` that keeps the string arm.
    """
    op, quad, method = _build(kind, "gl8", Face(0, +1))
    n_out = H.n_outflow(method, Face(0, +1)) if kind != "translation" else H.n_outflow(method, op.domain_face)
    x = H.positive_outflow(n_out)
    np.testing.assert_array_equal(op.apply(x), op.inner.apply(x))
    y = np.asarray(op.apply(x))
    np.testing.assert_array_equal(op.apply_transpose(y), op.inner.apply_transpose(y))
    assert op.domain == op.inner.domain and op.codomain == op.inner.codomain

    twin, _, _ = _build(kind, "gl8", Face(0, +1))
    assert twin == op and hash(twin) == hash(op), "equal parameters must compare and hash equal"
    assert op != op.inner and op.inner != op, "a type is not its builder's bare operator"
    for text in ("reflective", "vacuum", "white", "specular", "albedo"):
        assert (op == text) is False, f"the retired string arm answers {text!r} (#553)"
    assert len({op, twin}) == 1


@pytest.mark.foundation
@pytest.mark.rests_on(f"{_THIS}::test_the_algebra_object_delegates")
def test_equality_reads_the_partner_the_alpha_the_permutation_and_the_trace() -> None:
    r"""The parameter list of the equality is each of its members: the face, the alpha, the (partner, permutation) pair and the
    CONTENT of the two half-trace spaces each separate two values that agree on the others. The first three rows are
    valid constructions only as pairs (a slab face crosses either by its own mirror, partner = face, or by the identity from the
    opposite face), so the pair is varied together.

    The trace row is the S2b review's finding (``[M]`` ``ZeroMap`` and ``RankOneReemission`` on gl4 compared and hashed equal to
    their gl8 twins, while the domains had 2 and 4 ordinates): a trace space compares by ``(name, shape)`` only, so the key reads
    the half-spaces' ordinate indices and metric bytes.

    Red input: the module does not exist at the base tip; at the first amend tip the trace rows are the red. Mutation: an equality
    that drops the trace content from ``_key``.
    """
    quad = H.QUADRATURES["gl8"]()
    method = H.method_of(quad)
    ident = H.identity_pairing(quad)
    mirror = H.mirror_pairing(quad, Face(0, -1))

    def make(alpha=1.0, permutation=ident, face=Face(0, -1), partner=Face(0, +1)):
        return H.scaled_ordinate_permutation(alpha, permutation, face, partner, method)

    base = make()
    assert base == make()
    assert base != make(permutation=mirror, partner=Face(0, -1))
    assert base != make(alpha=0.5)
    assert base != make(face=Face(0, +1), partner=Face(0, -1))

    R = H.ro()
    other = H.quadrature_class().gauss_legendre(n_ordinates=4)
    other_method = H.method_of(other)
    pairs = (
        (R.ZeroMap(face=Face(0, -1), method=method), R.ZeroMap(face=Face(0, -1), method=other_method)),
        (R.RankOneReemission(alpha=0.5, face=Face(0, -1), method=method), R.RankOneReemission(alpha=0.5, face=Face(0, -1), method=other_method)),
        (make(permutation=mirror, partner=Face(0, -1)), H.scaled_ordinate_permutation(1.0, H.mirror_pairing(other, Face(0, -1)), Face(0, -1), Face(0, -1), other_method)),
    )
    for left, right in pairs:
        assert left != right and hash(left) != hash(right), f"{type(left).__name__} on two discretizations compares equal"
        assert len({left, right}) == 2


# ═════════════════════════════════════════════════════════════════════════════
# Gate 18: the left-eigenvector rider (law L-A (iv))
# ═════════════════════════════════════════════════════════════════════════════


def _split_pair_witness(method, face: str, alpha: float, psi: np.ndarray) -> np.ndarray:
    r""":math:`\alpha\,(E \circ R_t)\psi` built from ``AxisRetractionOperator`` and ``AxisSectionOperator`` over a
    TEST-LOCAL nodal axis carrying the measure :math:`w|\mu|` (the trace half-spaces carry no axes, so the numerics pair
    cannot be read off them: section 2.6, decision 57). A trivial one-group energy axis supplies the second axis a
    marginal needs. The divisors are ``math.fsum`` here and a plain ``np.sum`` in the realized operator, which differ by
    a rounding on lebedev 17 and GL 16 (``[M]``)."""
    from orpheus.numerics.axis import Axis, EnergyAxis
    from orpheus.numerics.axis_marginal import AxisRetractionOperator, AxisSectionOperator
    from orpheus.numerics.index_set import IndexSet
    from orpheus.numerics.measure import DiscreteMeasure
    from orpheus.numerics.space import FunctionSpace

    def space_of(weights: np.ndarray) -> FunctionSpace:
        points = IndexSet(label="angular", n=weights.size)
        measure = DiscreteMeasure(nodes=np.arange(weights.size, dtype=float), weights=weights, support=points)
        return TensorSpace.of_axes(Factor.whole_on(Axis.of_measure(measure, "angular"), Kind.MEASURE, VarianceChart.DENSITY), Factor.whole_on(EnergyAxis.synthetic(1), Kind.MEASURE, VarianceChart.DENSITY))

    m_out, m_in = H.trace_weights(method, face)
    retraction = AxisRetractionOperator.of(space_of(m_out), "angular")
    section = AxisSectionOperator.of(space_of(m_in), "angular")
    return alpha * np.asarray(section.apply(retraction.apply(psi[:, None])))[:, 0]


@pytest.mark.l1
@pytest.mark.rests_on(f"{_THIS}::test_return_fraction_is_the_measured_partial_current_ratio")
@pytest.mark.parametrize("quad_name", _QUADS)
@pytest.mark.parametrize("face", _FACES)
def test_the_left_eigenvector_rider(quad_name: str, face: str) -> None:
    r"""Law L-A (iv): ``op.apply_transpose(w|mu| on Gamma_-) == rho * (w|mu| on Gamma_+)`` with ``rho`` the return
    fraction, for the specular image (``array_equal``) and the Lambertian image (within the split pair's residual,
    ``ceil(N/3)`` ulp per entry, ``N`` the number of outflow ordinates; ``[M]`` 0 ulp on all eight rows, the bound is
    the contract of ``axis_marginal.py``). The vector ``w|mu|`` on ``Gamma_-`` is the ladder's metric: the left
    eigenvector of the response, the property that makes the return fraction the eigenvalue.

    The INDEPENDENT witness of the Lambertian is built without the realizer's divisor: the numerics pair over a
    test-local axis with the measure ``w|mu|`` (``_split_pair_witness``), within ``ceil(N/3) + 1`` ulp (the pair's own
    residual plus one rounding for the plain-versus-``fsum`` divisor; ``[M]`` at most 1).

    Red input: the module does not exist at the base tip. Mutations: M-alpha-squared (the specular array identity
    reads ``alpha**2 m`` against ``alpha m``); the divisor mutation M-outflow-divisor is NOT visible here (the masses
    are bit-equal on every shipped rule) and reddens the asymmetric-trace row below.
    """
    spec, quad, method = _build("specular", quad_name, face, alpha=0.7)
    diff, _, _ = _build("diffuse", quad_name, face, alpha=0.3)
    m_out, m_in = H.trace_weights(method, face)
    np.testing.assert_array_equal(spec.apply_transpose(m_in), 0.7 * m_out)
    bound = math.ceil(m_out.size / 3)
    got = np.asarray(diff.apply_transpose(m_in))
    ulps = np.max(np.abs(got - 0.3 * m_out) / np.spacing(np.abs(0.3 * m_out)))
    assert ulps <= bound, f"rider of the Lambertian: {ulps} ulp > {bound}"

    psi = H.positive_outflow(m_out.size)
    witness = _split_pair_witness(method, face, 0.3, psi)
    image = np.asarray(diff.apply(psi))
    witness_ulps = np.max(np.abs(image - witness) / np.spacing(np.abs(witness)))
    assert witness_ulps <= bound + 1, f"the realized Lambertian differs from alpha (E o Rt) of the numerics pair by {witness_ulps} ulp > {bound + 1}"


@pytest.mark.l1
@pytest.mark.rests_on(f"{_THIS}::test_the_left_eigenvector_rider")
def test_the_rider_on_a_trace_whose_masses_differ() -> None:
    r"""The first red of law L-A (iv): a delegating quadrature proxy whose OUTFLOW-side weights of ``xmax`` are scaled by
    1.1 builds a trace with ``M_+ = 0.5563404348779897 != M_- = 0.5057640317072634`` (``[M]`` ``_d3_trace_axes.py``;
    the unperturbed trace has ``M_+ == M_-``). On it the Lambertian built to the INFLOW-mass rule still has the
    eigenvalue its ``alpha`` declares, ``apply_transpose(w|mu| on Gamma_-) == alpha (w|mu| on Gamma_+)`` to
    ``ceil(N/3)`` ulp and ``J^-/J^+ = alpha``; an image dividing by the OUTFLOW mass has ``rho = alpha M_-/M_+``.

    Red input: the module does not exist at the base tip. Mutation M-outflow-divisor: a copy of ``RankOneReemission``
    that divides by the OUTFLOW mass reads ``rho = 0.3 * 0.909`` against ``0.3``, on this row only.
    """
    R = H.ro()
    proxy, method = H.asymmetric_method()
    m_out, m_in = H.trace_weights(method, Face(0, +1))
    assert float(np.sum(m_out)) != float(np.sum(m_in)), "the fixture must carry M_+ != M_-"
    op = R.RankOneReemission(alpha=0.3, face=Face(0, +1), method=method)
    got = np.asarray(op.apply_transpose(m_in))
    ulps = np.max(np.abs(got - 0.3 * m_out) / np.spacing(np.abs(0.3 * m_out)))
    assert ulps <= math.ceil(m_out.size / 3), f"rho moved: {ulps} ulp"
    psi = H.positive_outflow(m_out.size)
    j_plus = float(np.sum(m_out * psi))
    j_minus = float(np.sum(m_in * np.asarray(op.apply(psi))))
    assert abs(j_minus / j_plus - 0.3) <= 1e-12


# ═════════════════════════════════════════════════════════════════════════════
# Gate 20: the declared chain and the realized image meet
# ═════════════════════════════════════════════════════════════════════════════


@pytest.mark.foundation
@pytest.mark.rests_on(f"{_THIS}::test_the_typed_operators_answer_from_their_type")
@pytest.mark.parametrize("face", _FACES)
def test_the_declared_and_the_realized_composition_meet(face: str) -> None:
    r"""For each chain of the closed sum, ``chain.factors[0].domain`` is the tier of the outflow space the typed image
    derives from ``(face, trace)`` and ``chain.factors[-1].codomain`` the tier of its inflow space; for the diffuse
    chain the factor boundary ``factors[0].codomain`` is the tier of the ladder's ``current`` space. A CHECK of the
    declared tiers against the spaces, never a dispatch on ``role``. It witnesses the ladder's two fixed rungs, which is the whole
    content of rider (c): the declared composition is checked once, by ``chain_composes`` at import of ``network.py``, and the
    realization reads the same two rungs (a second check inside the leaf constructors could not fail on any reachable input and was
    deleted at the S2b amend).

    Red input: the module does not exist at the base tip. Mutation: a copy of ``DiffuseChain`` ending on ``"current"``
    (``factors = (CurrentRetraction,)``) reads ``"current" != "inflow"``.
    """
    from typing import get_args

    B = H.bc()
    R = H.ro()
    quad = H.QUADRATURES["gl8"]()
    method = H.method_of(quad)
    images = {
        B.SpecularChain: H.scaled_ordinate_permutation(1.0, H.mirror_pairing(quad, face), face, face, method),
        B.DiffuseChain: R.RankOneReemission(alpha=1.0, face=face, method=method),
    }
    assert set(images) == set(get_args(B.Chain)), "a chain of the closed sum has no image in this gate"
    outflow, inflow, current = method.outflow(face), method.inflow(face), method.current(face)
    for chain, image in images.items():
        first, last = getattr(method, chain.factors[0].domain)(face), getattr(method, chain.factors[-1].codomain)(face)
        assert chain.factors[0].domain == "outflow" and image.inner.domain == first == outflow, f"{chain.__name__}: the first factor does not start on the outflow tier"
        assert chain.factors[-1].codomain == "inflow" and image.inner.codomain == last == inflow, f"{chain.__name__}: the last factor does not end on the inflow tier"
    diffuse = B.DiffuseChain
    assert diffuse.factors[0].codomain == diffuse.factors[1].domain == "current"
    assert current.labels == tuple(label for label in outflow.labels if label != "angular"), "the current tier is the face summand with its angular slot contracted"


# ═════════════════════════════════════════════════════════════════════════════
# The S2b amend: what the review's probes measured (each red at the commit it reviewed)
# ═════════════════════════════════════════════════════════════════════════════


@pytest.mark.foundation
@pytest.mark.rests_on(f"{_THIS}::test_the_typed_operators_answer_from_their_type")
def test_the_sum_is_parsed_as_the_declared_cone() -> None:
    r"""``RealizedSum`` admits exactly what the declared wall's cone admits: return fractions summing to at most 1, one chain per
    type, one trace, and the zero map is the additive identity.

    ``[M]`` at the reviewed commit (GL8): ``specular(1) + RankOneReemission(1)`` built with ``return_fraction`` 2.0 (measured
    :math:`J^-/J^+` 2.0); ``0.9 P + 0.9 E`` gave 1.8; ``a + a`` gave 1.8 with ``permutes_ordinates`` False (a permutation hidden
    behind the sum); a gl8 term and an ls6 term constructed and failed only at ``inner``; ``ZeroMap + X`` raised instead of
    returning ``X``. Controls: ``0.5 P + 0.5 E`` (sum exactly 1) and ``0.3 P + 0.5 E`` construct.

    Red input: the over-unity sum constructs at the reviewed commit. Mutation: drop the ``fsum > 1`` refusal, or the
    repeated-chain refusal, or the one-trace refusal, or the zero drop of ``__add__``.
    """
    R = H.ro()
    quad = H.QUADRATURES["gl8"]()
    method = H.method_of(quad)

    def perm(alpha, q=quad, me=method):
        return H.scaled_ordinate_permutation(alpha, H.mirror_pairing(q, Face(0, -1)), Face(0, -1), Face(0, -1), me)

    def diff(alpha, me=method):
        return R.RankOneReemission(alpha=alpha, face=Face(0, -1), method=me)

    assert (perm(0.5) + diff(0.5)).return_fraction == 1.0
    assert (perm(0.3) + diff(0.5)).return_fraction == 0.8
    with pytest.raises(ValueError, match="super-Markov"):
        _ = perm(1.0) + diff(1.0)
    with pytest.raises(ValueError, match="super-Markov"):
        _ = perm(0.9) + diff(0.9)
    with pytest.raises(ValueError, match="appears twice"):
        _ = perm(0.4) + perm(0.4)
    ls6 = H.QUADRATURES["ls6"]()
    with pytest.raises(ValueError, match="different inflow spaces"):
        _ = perm(0.3) + diff(0.3, H.method_of(ls6))
    with pytest.raises(ValueError, match="different trace"):  # the parse of a sum built directly, not through ``a + b``
        R.RealizedSum(terms=(perm(0.3), diff(0.3, H.method_of(ls6))))
    zero = R.ZeroMap(face=Face(0, -1), method=method)
    one = perm(0.7)
    assert zero + one == one and one + zero == one and zero + zero == zero
    assert (zero + perm(0.3) + diff(0.5)).return_fraction == 0.8
    with pytest.raises(ValueError, match="different faces"):
        _ = R.ZeroMap(face=Face(0, +1), method=method) + one
    # The zero map is the identity only on its own face and discretization (the S2b integration, 2026-10-23: two zero maps on
    # different faces summed to the first, and a zero map on ls6 vanished from a gl8 sum, both unrefused).
    with pytest.raises(ValueError, match="different faces"):
        _ = R.ZeroMap(face=Face(0, -1), method=method) + R.ZeroMap(face=Face(0, +1), method=method)
    with pytest.raises(ValueError, match="different inflow spaces"):
        _ = R.ZeroMap(face=Face(0, -1), method=H.method_of(ls6)) + one


@pytest.mark.foundation
@pytest.mark.rests_on(f"{_THIS}::test_the_typed_operators_answer_from_their_type")
def test_a_pairing_that_does_not_cross_or_moves_measure_is_refused_at_construction() -> None:
    r"""``return_fraction == alpha`` rests on the permutation carrying the outflow measure onto the inflow measure, and the
    constructor checks it, together with the ERR-045 crossing, rather than at the first use of ``inner``.

    ``[M]`` at the reviewed commit: the identity permutation with ``partner == face`` (it does not cross) constructed, reported
    ``return_fraction`` 1.0 and raised only on ``.inner``; a mirror composed with a shift on gl8 at ``alpha`` 1 constructed and
    reported 1.0 where the measured :math:`J^-/J^+` on a non-uniform outflow was 1.198. Controls: the mirror and the identity
    wrap construct.

    Red input: both uncertified pairings construct at the reviewed commit. Mutation: drop ``self._gather`` from ``__post_init__``,
    or the measure comparison inside it.
    """
    from orpheus.geometry.transformation import Permutation

    quad = H.QUADRATURES["gl8"]()
    method = H.method_of(quad)
    H.scaled_ordinate_permutation(1.0, H.mirror_pairing(quad, Face(0, -1)), Face(0, -1), Face(0, -1), method)
    H.scaled_ordinate_permutation(1.0, H.identity_pairing(quad), Face(0, -1), Face(0, +1), method)
    with pytest.raises(ValueError, match="ERR-045"):
        H.scaled_ordinate_permutation(1.0, H.identity_pairing(quad), Face(0, -1), Face(0, -1), method)
    # a mirror followed by a transposition of two OUTFLOW ordinates of different measure: pi o sigma still maps inflow into outflow
    # (so it crosses) and moves measure, which is exactly the uncertified permutation a mirror-plus-shift would be.
    outflow = np.asarray(method.half_range(Face(0, -1)).outflow.indices)
    weights = face_form_weights(method.outflow(Face(0, -1)))
    first = 0
    second = next(j for j in range(1, len(outflow)) if weights[j] != weights[first])
    sigma = np.arange(quad.n_ordinates)
    sigma[outflow[first]], sigma[outflow[second]] = outflow[second], outflow[first]
    moved = Permutation(H.mirror_pairing(quad, Face(0, -1)).indices[sigma])
    with pytest.raises(ValueError, match="measure"):
        H.scaled_ordinate_permutation(1.0, moved, Face(0, -1), Face(0, -1), method)
