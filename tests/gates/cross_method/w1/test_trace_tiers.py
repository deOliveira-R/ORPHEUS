r"""The tiers of a face of the angular trace, and what each one's metric does (N06, K10).

The laws of the retired per-face tier class that survive as laws of its successor, posed on the four tier functions of ``orpheus/numerics/trace.py``
(``full``, ``outflow``, ``inflow``, ``current``) over a face summand of ``trace_space`` and ``half_range``. The oracles are hand rules from the
definitions (the face form is ``|c| w`` on the face's axis, the tangential set is the exact zero set of that form), never a read of the code under test.

* identity: the two half tiers of a face are different spaces, a tier equals itself across calls;
* structure: the two halves are disjoint, sorted and unique subsets of the ordinates, the full tier holds the tangential ordinates that neither half does, and
  the rows the halves exclude are exactly the rows the face form annihilates (one fact, not two coincidences);
* the metric: strictly positive on a half, not Euclidean, a round trip that is the identity on a half and the tangential projector on the full tier, the
  defining laws of an inner product;
* the current tier collapses ONLY the angular slot (every other slot survives), carries a unit metric, and is non-degenerate where the full tier is not;
* the rows of a tier are its own ordinates' rows: the restricted angular axis keeps the face form at its kept indices, in order, and the kept ordinates of
  the inflow tier point inward;
* the index constructor of the restriction still constructs unbound, and a restriction record refuses an unsorted, repeated, negative or empty index set;
* ``TraceRole`` names the four tiers.

Exact on any host except the sums, which compare with the stated ``approx`` or nulp bound derived from the round-trip depth.
"""

from __future__ import annotations

import numpy as np
import pytest

from orpheus.numerics.axis import Restriction
from orpheus.numerics.quadrature import Quadrature
from orpheus.numerics.tangential import half_range
from orpheus.numerics.trace import FaceSpec, current, full, inflow, outflow, trace_space
from tests.gates.cross_method.w1 import _trace_gate_fixtures as g
from orpheus.geometry.face import Face
from tests.gates.cross_method.w1._trace_gate_fixtures import hand_orbit_space

pytestmark = pytest.mark.foundation

# Lazily constructed: a quadrature built at COLLECTION time turns a construction failure into a collection error that takes the whole file down.
_QUADRATURES = {
    "gauss_legendre(4)": lambda: Quadrature.gauss_legendre(n_ordinates=4),
    "product(4,4)": lambda: Quadrature.product(n_mu=4, n_phi=4),
    "lebedev(17)": lambda: Quadrature.lebedev(order=17),
}
#: The fixtures that can SEE the tangential tier: ``gauss_legendre(4)`` has none, so a gate on it alone cannot see the middle tier.
_TANGENTIAL_BEARING = ["product(4,4)", "lebedev(17)"]
_ALL = list(_QUADRATURES)
_NG = 2
_CELLS = 5


def _face(key: str) -> FaceSpec:
    axis, sign = g.hand_face_axis_and_sign(key)
    positions = np.zeros((_CELLS, 3))
    positions[:, (axis + 1) % 3] = np.arange(_CELLS)
    positions[:, axis] = 0.0 if sign < 0 else 1.0
    return FaceSpec(key, (_CELLS,), np.ones(_CELLS), positions, space=hand_orbit_space(np.asarray(positions).shape[1]))


def _setup(name: str, keys=(Face(0, -1), Face(0, +1))):
    quad = _QUADRATURES[name]()
    trace = trace_space(tuple(_face(k) for k in keys), quad, g.hand_energy_factor(_NG))
    return quad, trace


def _tiers(quad, trace, key: str) -> dict:
    summand = trace.summand(key)
    axis, sign = g.hand_face_axis_and_sign(key)
    half = half_range(quad, axis, sign=sign)
    return {"full": full(summand), "outflow": outflow(summand, half), "inflow": inflow(summand, half), "current": current(summand)}


def _kept(view) -> tuple[int, ...]:
    return tuple(view.factor("angular").axis.restriction.indices)


def _form(quad, key: str) -> np.ndarray:
    return g.hand_face_form(quad, g.hand_face_axis_and_sign(key)[0])


@pytest.mark.parametrize("name", _ALL)
def test_opposite_halves_of_one_face_are_different_spaces_of_equal_shape(name):
    r"""``Gamma_+(f) != Gamma_-(f)``: equal shape on every shipped quadrature over DISJOINT index sets, so the role is load-bearing."""
    quad, trace = _setup(name)
    t = _tiers(quad, trace, Face(0, -1))
    assert t["outflow"].shape == t["inflow"].shape, "the fixture no longer exercises the collision"
    assert t["outflow"] != t["inflow"]
    assert set(_kept(t["outflow"])).isdisjoint(_kept(t["inflow"]))


@pytest.mark.parametrize("name", _ALL)
def test_a_tier_equals_itself_across_calls(name):
    r"""The positive leg of identity: without it the refusals are satisfiable by a type that never compares equal to anything."""
    quad, trace = _setup(name)
    first, second = _tiers(quad, trace, Face(0, -1)), _tiers(quad, trace, Face(0, -1))
    for tier in first:
        assert first[tier] == second[tier]
        assert hash(first[tier]) == hash(second[tier])


@pytest.mark.parametrize("name", _ALL)
def test_the_halves_are_disjoint_sorted_unique_subsets_of_the_ordinates(name):
    r"""``Gamma_+ and Gamma_-`` are disjoint, and each kept set is strictly increasing (a SET, presented canonically)."""
    quad, trace = _setup(name)
    t = _tiers(quad, trace, Face(0, -1))
    out, into = _kept(t["outflow"]), _kept(t["inflow"])
    assert set(out).isdisjoint(into)
    assert set(out) | set(into) <= set(range(quad.n_ordinates))
    for kept in (out, into):
        assert all(a < b for a, b in zip(kept, kept[1:]))
        assert t["outflow"].shape[0] == len(out) and t["inflow"].shape[0] == len(into)


def test_the_degenerate_fixture_is_degenerate():
    r"""Pins WHY ``gauss_legendre(4)`` is excluded from the tangential-bearing gates: its halves hold every ordinate."""
    quad, trace = _setup("gauss_legendre(4)")
    t = _tiers(quad, trace, Face(0, -1))
    assert t["full"].shape[0] - t["outflow"].shape[0] - t["inflow"].shape[0] == 0
    assert "gauss_legendre(4)" not in _TANGENTIAL_BEARING


@pytest.mark.parametrize("name", _ALL)
def test_the_rows_the_halves_exclude_are_exactly_the_rows_the_face_form_annihilates(name):
    r"""``ker(G_full) == full minus (Gamma_+ and Gamma_-)``: the non-partition and the degeneracy are ONE fact, both being ``Omega . n == 0``.

    Gated on every quadrature including ``gauss_legendre(4)``, where both sides are empty, and on the tangential-bearing ones the excess is strictly positive.
    """
    quad, trace = _setup(name)
    for key in (Face(0, -1), Face(0, +1)):
        t = _tiers(quad, trace, key)
        halves = set(_kept(t["outflow"])) | set(_kept(t["inflow"]))
        excluded = set(range(quad.n_ordinates)) - halves
        metric = np.asarray(t["full"].metric_diagonal())[:, 0, 0]
        assert set(np.flatnonzero(metric == 0.0).tolist()) == excluded
        assert set(np.flatnonzero(metric > 0.0).tolist()) == halves
        if name in _TANGENTIAL_BEARING:
            assert t["full"].shape[0] - t["outflow"].shape[0] - t["inflow"].shape[0] > 0


@pytest.mark.parametrize("name", _ALL)
@pytest.mark.parametrize("role", ["outflow", "inflow"])
def test_the_half_trace_metric_is_strictly_positive_and_is_the_face_form_at_its_kept_rows(role, name):
    r"""On a HALF the form is ``|c| w > 0`` at exactly the kept ordinates, in kept order: the tangential rows are excluded and every row of the tier is its own ordinate's row."""
    quad, trace = _setup(name)
    view = _tiers(quad, trace, Face(0, -1))[role]
    weights = np.asarray(view.metric_diagonal())
    assert (weights > 0.0).all()
    np.testing.assert_array_equal(weights[:, 0, 0], _form(quad, Face(0, -1))[list(_kept(view))])


@pytest.mark.parametrize("name", _ALL)
def test_the_metric_is_not_euclidean(name):
    r"""If ``G`` were constant ``A^dagger = G^-1 A^T G`` would collapse to ``A^T`` for every operator: the metric varies on the half."""
    quad, trace = _setup(name)
    weights = np.asarray(_tiers(quad, trace, Face(0, -1))["inflow"].metric_diagonal())
    assert not np.allclose(weights, weights.flat[0])


@pytest.mark.parametrize("name", _ALL)
@pytest.mark.parametrize("role", ["outflow", "inflow"])
def test_the_metric_round_trip_is_the_identity_on_a_half(role, name):
    r"""``G^+(G x) == x`` where ``G > 0``, at 2 nulp (one multiply, one divide), not ``allclose``."""
    quad, trace = _setup(name)
    view = _tiers(quad, trace, Face(0, -1))[role]
    x = np.random.default_rng(20260804).standard_normal(view.shape)
    np.testing.assert_array_almost_equal_nulp(view.apply_inverse_metric(view.apply_metric(x)), x, nulp=2)


@pytest.mark.parametrize("name", _TANGENTIAL_BEARING)
def test_the_full_tier_round_trip_is_the_tangential_projector_and_not_the_identity(name):
    r"""On the full tier the round trip is the projector that annihilates the tangential rows (zero weight, not a division by zero) and keeps the others."""
    quad, trace = _setup(name)
    full_tier = _tiers(quad, trace, Face(0, -1))["full"]
    tangential = np.asarray(full_tier.metric_diagonal()) == 0.0
    assert tangential.any(), "the fixture cannot exercise the null space"
    x = np.random.default_rng(20260804).standard_normal(full_tier.shape)
    round_tripped = full_tier.apply_inverse_metric(full_tier.apply_metric(x))
    assert (round_tripped[tangential] == 0.0).all()
    np.testing.assert_array_almost_equal_nulp(round_tripped[~tangential], x[~tangential], nulp=2)


@pytest.mark.parametrize("name", _ALL)
def test_the_inner_product_obeys_its_defining_laws_and_differs_from_the_euclidean_pairing(name):
    r"""Symmetry, linearity, definiteness and the induced norm on ``Gamma_-`` (strictly positive metric), and the weighted pairing is not the bare sum."""
    quad, trace = _setup(name)
    space = _tiers(quad, trace, Face(0, -1))["inflow"].euclidean()  # the energy slot is formless: the pairing is the completion's (counting energy)
    rng = np.random.default_rng(20260804)
    x, y, z = (rng.standard_normal(space.shape) for _ in range(3))
    assert space.inner_product(x, y) == pytest.approx(space.inner_product(y, x))
    assert space.inner_product(2.5 * x + y, z) == pytest.approx(2.5 * space.inner_product(x, z) + space.inner_product(y, z))
    assert space.inner_product(x, x) > 0.0
    assert space.inner_product(np.zeros(space.shape), x) == pytest.approx(0.0)
    assert space.norm(x) == pytest.approx(np.sqrt(space.inner_product(x, x)))
    assert not np.isclose(space.inner_product(x, y), float(np.sum(x * y)), rtol=1e-9)


@pytest.mark.parametrize("name", _ALL)
def test_the_current_tier_collapses_only_the_angular_slot(name):
    r"""``S(f)`` is the face summand with the ordinate slot integrated out: the group slot and the codim-1 spatial slot both survive (a 1-D fixture could not tell "collapse slot 0" from "keep one trailing slot")."""
    quad, trace = _setup(name)
    for key in (Face(0, -1), Face(0, +1)):
        t = _tiers(quad, trace, key)
        assert t["current"].shape == t["full"].shape[1:] == (_NG, _CELLS)
        assert t["current"].labels == ("energy", "spatial")


@pytest.mark.parametrize("name", _ALL)
def test_the_current_tier_metric_is_unit_and_the_tier_is_not_any_other_tier(name):
    r"""The angular measure is CONSUMED by the contraction that lands on ``S(f)``, so what remains carries the face measure of the face cells (1 on this fixture): recorded, not defaulted. The two faces' currents differ although their shapes agree."""
    quad, trace = _setup(name)
    xmin, xmax = _tiers(quad, trace, Face(0, -1)), _tiers(quad, trace, Face(0, +1))
    weights = xmin["current"].metric_diagonal()
    assert weights is not None and np.all(np.asarray(weights) == 1.0)
    assert xmin["current"].shape == xmax["current"].shape
    assert xmin["current"] != xmax["current"]
    assert xmin["current"] != xmin["full"] and xmin["current"] != xmin["outflow"] and xmin["current"] != xmin["inflow"]


@pytest.mark.parametrize("name", _TANGENTIAL_BEARING)
def test_the_current_tier_is_admissible_as_a_chain_intermediate_and_the_full_tier_is_not(name):
    r"""The factored-adjoint theorem needs an INVERTIBLE intermediate metric: ``S(f)`` has none zero, while the full tier's is exactly zero on the tangential ordinates."""
    quad, trace = _setup(name)
    t = _tiers(quad, trace, Face(0, -1))
    assert (np.asarray(t["current"].metric_diagonal()) > 0.0).all()
    assert (np.asarray(t["full"].metric_diagonal()) == 0.0).any()


@pytest.mark.parametrize("name", _ALL)
def test_the_inflow_tier_keeps_the_ordinates_that_point_inward_and_the_outflow_tier_those_that_point_outward(name):
    r"""``Gamma_-(f) = {Omega : Omega . n_f < 0}``, read from the quadrature's own nodes at the kept indices and the face normal written out: ``xmin`` has the outward normal ``-x``, so its inflow is ``mu_x > 0``, and ``xmax`` is the mirror (else the row would pass for a tier that kept every ordinate)."""
    quad, trace = _setup(name)
    nodes = np.asarray(quad.nodes)
    mu_x = lambda kept: (nodes if nodes.ndim == 1 else nodes[:, 0])[list(kept)]  # noqa: E731
    assert np.all(mu_x(_kept(_tiers(quad, trace, Face(0, -1))["inflow"])) > 0.0)
    assert np.all(mu_x(_kept(_tiers(quad, trace, Face(0, +1))["inflow"])) < 0.0)
    assert np.all(mu_x(_kept(_tiers(quad, trace, Face(0, -1))["outflow"])) < 0.0)
    assert np.all(mu_x(_kept(_tiers(quad, trace, Face(0, +1))["outflow"])) > 0.0)


def test_the_restriction_constructor_by_indices_requires_its_ends():
    from orpheus.numerics.elementary_operators import TraceRestrictionOperator

    quad, trace = _setup("product(4,4)")
    kept = _kept(_tiers(quad, trace, Face(0, -1))["outflow"])
    with pytest.raises(TypeError, match="missing 2 required keyword-only arguments: 'domain' and 'codomain'"):
        TraceRestrictionOperator(kept, n_total=int(quad.n_ordinates))


@pytest.mark.parametrize("indices", [(3, 1, 5), (1, 3, 3), (-1, 2), ()], ids=["unsorted", "repeated", "negative", "empty"])
def test_a_restriction_record_refuses_an_index_set_that_is_not_sorted_unique_non_negative_and_non_empty(indices):
    r"""The index set of a restriction is a SET, presented canonically (the legal form constructs)."""
    with pytest.raises(ValueError, match="sorted ascending and unique"):
        Restriction(b"parent", indices)
    assert Restriction(b"parent", (1, 3, 5)).indices == (1, 3, 5)


def test_trace_role_names_the_four_tiers():
    r"""``TraceRole`` is exactly the four tiers, and the package re-export is the same object."""
    from typing import get_args

    import orpheus.numerics.spaces as spaces
    from orpheus.numerics.trace import TraceRole

    assert set(get_args(TraceRole)) == {"full", "outflow", "current", "inflow"}
    assert spaces.TraceRole is TraceRole
