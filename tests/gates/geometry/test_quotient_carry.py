r"""The carrying element of an orbit space: the motion of the group that takes a point to its representative.

:meth:`~orpheus.geometry.manifold.Quotient.carry` answers, for a point :math:`x` of the base, an element :math:`g` of the
group with :math:`g x` in the fundamental domain, built by the fold (the translations dropped, the turn about the rotation
axis or onto the radial ray, the reflections into the chamber). :meth:`~orpheus.geometry.manifold.Quotient.representative`
answers the point of the section that stands for each orbit, whichever way the orbit was given: a base point is carried,
a chart point is lifted. The gates:

- the carrying element is an element of the group, read by the group's own membership verb, on seeded points and on the
  points where it is not unique (a wall, the rotation axis, the origin, the antipode of the radial ray), for the 37 tabled
  groups on the flat base and the 15 orbit spaces of the sphere;
- it takes the point to its representative to a few ulp, and the representative lies in the fundamental domain;
- the representative of a base point and of its chart point are one point, to the accuracy the chart can give (the
  test's own bound, below);
- near the rotation axis the representative keeps the transverse component of the point to a few ulp, at
  :math:`s = 10^{-6}` and :math:`10^{-8}`.

The chart of a sphere's orbit space drops the column the unit norm determines and rebuilds it as
:math:`\sqrt{1 - u^2}`: an error of one ulp in :math:`u` is an error :math:`\varepsilon / d` in the rebuilt column
:math:`d`, and at most :math:`\sqrt{\varepsilon}` where :math:`d` is below :math:`\sqrt{\varepsilon}`. That is the bound
the two readings of the representative are held to on the sphere; on the flat base the chart keeps every section column
and the bound is a few ulp.

First red: ``Quotient`` has no ``carry`` and no ``representative`` (``AttributeError``). Mutation (in process,
``pass4/probes``): the representative of a base point spelled as the round trip ``section_lift(orbit_coordinates(x))``
reddens the conditioning row here and the two fibre rows of ``test_oriented_lines.py`` (the fibre is a function of the
orbit; a direction on a mirror keeps its isotropy).
"""
from __future__ import annotations

import math

import numpy as np
import pytest

from orpheus.geometry.manifold import SPHERE, RealSpace
from orpheus.geometry.symmetry import Realization
from tests.gates.geometry._orbit_population import sphere_hand_count
from tests.gates.geometry._spatial_population import tabled_groups

_EPS = float(np.finfo(float).eps)
_FLAT = [RealSpace(3).quotient(g) for g in tabled_groups()]
_SPHERE = [SPHERE.quotient(g) for g in sphere_hand_count().values() if not g.is_trivial]
_ALL = _FLAT + _SPHERE


def _points(q, n: int, seed: int) -> np.ndarray:
    """Seeded points of the base, then the points where the carrying element is not unique: a coordinate on a wall of
    the chamber, the rotation axis, the origin (flat base) and the antipode of the radial ray."""
    rng = np.random.default_rng(seed)
    x = rng.standard_normal((n, 3))
    special = [x[0] * np.array([0.0, 1.0, 1.0]), x[1] * np.array([1.0, 0.0, 1.0]), x[2] * np.array([1.0, 1.0, 0.0]),
               np.array([0.0, 0.0, -0.8]), np.array([0.0, -0.8, 0.0]), np.array([-0.8, 0.0, 0.0])]
    x = np.concatenate([x, np.array(special)])
    if q.base == SPHERE:
        return x / np.linalg.norm(x, axis=1)[:, None]
    return np.concatenate([x, np.zeros((1, 3))])


@pytest.mark.foundation
@pytest.mark.parametrize("q", _ALL, ids=[q.name for q in _ALL])
def test_the_carrying_element_is_an_element_of_the_group(q) -> None:
    """``q.by.contains_element(q.carry(x))`` on 16 seeded points (``default_rng(47)``) and the 6 or 7 points where the
    element is not unique; it is the identity at the representative, bitwise."""
    for x in _points(q, 16, 47):
        g = q.carry(x)
        assert q.by.contains_element(g), (q.name, x.tolist())
        y = np.asarray(q.representative(x[None, :]), dtype=float)[0]
        np.testing.assert_array_equal(q.carry(y).linear, np.eye(3))
        np.testing.assert_array_equal(q.carry(y).translation, np.zeros(3))


@pytest.mark.foundation
@pytest.mark.parametrize("q", _ALL, ids=[q.name for q in _ALL])
def test_the_carrying_element_takes_a_point_to_its_representative(q) -> None:
    """``carry(x) x == representative(x)`` to 4 ulp of ``|x|``, and the representative lies in the fundamental domain."""
    x = _points(q, 16, 48)
    rep = np.asarray(q.representative(x), dtype=float)
    carried = np.stack([q.carry(p).on_points(p[None, :])[0] for p in x])
    np.testing.assert_allclose(carried, rep, rtol=0.0, atol=4 * _EPS * max(1.0, float(np.abs(x).max())))
    assert q.fundamental_domain.contains(rep), q.name


def _chart_bound(q, rep: np.ndarray) -> np.ndarray:
    """The accuracy the chart can give, per point: on the sphere ``min(8 eps / d, 4 sqrt(eps))`` in the rebuilt column
    ``d``, else 4 ulp."""
    if q.base != SPHERE:
        return np.full(rep.shape[0], 4 * _EPS * max(1.0, float(np.abs(rep).max())))
    dropped = [c for c in q.section.subspace.axes if c not in q._chart_columns]
    if not dropped:
        return np.full(rep.shape[0], 4 * _EPS)
    d = np.abs(rep[:, dropped[0]])
    with np.errstate(divide="ignore"):
        return np.minimum(8 * _EPS / d, 4 * math.sqrt(_EPS))


@pytest.mark.foundation
@pytest.mark.parametrize("q", _ALL, ids=[q.name for q in _ALL])
def test_the_representative_of_a_point_and_of_its_chart_point_agree(q) -> None:
    """``representative(x)`` and ``representative(orbit_coordinates(x))`` are one point to the chart's accuracy, on 16
    seeded points (``default_rng(49)``) and the special points."""
    x = _points(q, 16, 49)
    rep = np.asarray(q.representative(x), dtype=float)
    from_chart = np.asarray(q.representative(q.orbit_coordinates(x)), dtype=float).reshape(rep.shape)
    bound = _chart_bound(q, rep)
    assert np.all(np.abs(from_chart - rep).max(axis=1) <= bound), (q.name, float(np.abs(from_chart - rep).max()))


def test_the_orbit_spaces_whose_chart_is_as_wide_as_the_base() -> None:
    """Where a chart point and a base point have one width the width reads both as base points, and both readings of
    the representative are the carry of a point of the chamber (the row above holds them equal). The population: 9 of the
    52 orbit spaces (the 37 flat ones and the 15 of the sphere, its trivial group included): on the flat base exactly
    those by a finite group with no translation (the trivial group and the seven groups of coordinate mirrors, whose
    section is the whole space), on the sphere the trivial group alone. First red: the sphere's population read without
    its trivial group (8, the review's S54)."""
    sphere = [SPHERE.quotient(g) for g in sphere_hand_count().values()]
    wide = {q.name for q in _FLAT + sphere if q.realization.ambient_dim == q.base.ambient_dim}
    rule = {q.name for q in _FLAT if q.by.is_finite and not q.by.translation_axes} | {
        q.name for q in sphere if q.by.is_trivial}
    assert len(_FLAT) + len(sphere) == 52
    assert wide == rule and len(wide) == 9, sorted(wide)


@pytest.mark.foundation
@pytest.mark.parametrize("s", [1e-6, 1e-8])
def test_the_representative_is_conditioned_near_the_axis(s: float) -> None:
    """On ``S^2/Dinfh_z`` a direction at transverse size ``s`` off the axis, reached from outside the chamber
    (negative axial component, transverse part in the third quadrant): the representative's transverse component equals
    ``s`` to 4 ulp of ``s``, and its axial component is the point's, negated, exactly."""
    q = SPHERE.quotient(Realization.dinfh("z"))
    phi = 4.0
    omega = np.array([s * math.cos(phi), s * math.sin(phi), -math.sqrt((1.0 - s) * (1.0 + s))])
    rep = np.asarray(q.representative(omega[None, :]), dtype=float)[0]
    transverse = math.hypot(omega[0], omega[1])
    assert abs(math.hypot(rep[0], rep[1]) - transverse) <= 4 * _EPS * transverse, rep.tolist()
    assert rep[2] == -omega[2]


_ONE_COORDINATE = np.array([0.3, 0.5, 0.9])


#: Each row's orbit space and the verbs that read a set of points on its arm, written by hand: the sphere's orbit spaces
#: have the orbit barycentres, a flat one has not (its orbit mean identifies no orbit), and ``S^2/{e}`` and
#: ``R^3/sigma_x`` have a chart as wide as their base.
_SET_READERS = {
    "T_xz:O2_y": (lambda: RealSpace(3).quotient(next(g for g in tabled_groups() if g.name == "T_xz:O2_y")),
                  ("representative", "coordinates", "action")),
    "S^2/Dinfh": (lambda: SPHERE.quotient(Realization.dinfh("z")),
                  ("representative", "coordinates", "orbit_barycentres", "action")),
    "S^2/O2_x": (lambda: SPHERE.quotient(Realization.o2("x")),
                 ("representative", "coordinates", "orbit_barycentres", "action")),
    "S^2/e": (lambda: SPHERE.quotient(Realization.trivial()),
              ("representative", "coordinates", "orbit_barycentres", "action")),
    "sigma_x": (lambda: RealSpace(3).quotient(Realization.mirror("x")), ("representative", "coordinates", "action")),
    "T_x:sigma_x": (lambda: RealSpace(3).quotient(next(g for g in tabled_groups() if g.name == "T_x:sigma_x")),
                    ("representative", "coordinates", "action")),
}


@pytest.mark.foundation
@pytest.mark.parametrize("label", sorted(_SET_READERS))
def test_a_one_dimensional_array_is_a_set_of_one_coordinate_points(label: str) -> None:
    """One rule for an array of shape ``(n,)`` in every verb that reads a set of points: ``n`` points of one coordinate.
    Each verb of the row's arm (written by hand per row) reads ``(3,)`` as the three chart points ``(3, 1)`` or refuses
    both; never one point in one verb and three in another (the measure's reader of the same rule:
    ``tests/gates/numerics/test_spatial_quotient_measures.py``). First red (the review's S51): the reading of ``(3,)``
    was decided per verb, so on ``sigma_x`` (a chart as wide as the base) ``representative`` read one point where
    ``orbit_barycentres`` read three one-coordinate points and refused them; on a one-column chart the verbs agreed
    already.  ``sigma_x`` and ``S^2/{e}`` keep the pairs that could disagree there (``representative`` and
    ``coordinates``, and on the sphere ``orbit_barycentres``).  Reddens: a verb a row names deleted from its arm."""
    from orpheus.geometry.transformation import RigidMotion

    build, names = _SET_READERS[label]
    q = build()
    verbs = {name: (q.action(RigidMotion.identity(3)).apply if name == "action" else getattr(q, name)) for name in names}
    column = _ONE_COORDINATE[:, None]
    answered = 0
    for name, verb in verbs.items():
        try:
            as_set = np.asarray(verb(column), dtype=float)
        except ValueError:
            with pytest.raises(ValueError):
                verb(_ONE_COORDINATE)
            continue
        flat = np.asarray(verb(_ONE_COORDINATE), dtype=float)
        np.testing.assert_array_equal(flat.reshape(as_set.shape), as_set, err_msg=f"{q.name}: {name}")
        assert as_set.shape[0] >= 3, (q.name, name, as_set.shape)
        answered += 1
    assert answered >= 2 or q.realization.ambient_dim != 1, q.name  # on a one-column chart representative and the
    # action answer


def test_one_point_of_several_coordinates_is_spelled_as_a_row() -> None:
    """Where one coordinate is neither the base's width nor the chart's, an array ``(d,)`` is refused, and the refusal
    says how to spell one point: ``(1, d)``. ``carry`` reads one point, and refuses two."""
    q = RealSpace(3).quotient(Realization.mirror("x"))
    with pytest.raises(ValueError, match=r"\(1, 3\)"):
        q.representative(_ONE_COORDINATE)
    np.testing.assert_array_equal(q.representative(_ONE_COORDINATE[None, :]), [[0.3, 0.5, 0.9]])
    with pytest.raises(ValueError, match="one point"):
        q.carry(np.stack([_ONE_COORDINATE, _ONE_COORDINATE]))


@pytest.mark.foundation
@pytest.mark.parametrize("c", [1e-170, 1e170])
def test_the_fold_is_homogeneous(c: float) -> None:
    """For ``O(3)`` on ``R^3`` the representative and the carry of ``c x`` are ``c`` times and the same as those of
    ``x``, to 4 ulp, at ``c = 1e-170`` and ``1e170``, where the squares of the coordinates underflow or overflow (16
    seeded points, ``default_rng(53)``). First red (the review's S53): the norm taken by ``np.linalg.norm`` and the
    Householder vector by its squares."""
    q = RealSpace(3).quotient(Realization.o3())
    x = np.random.default_rng(53).standard_normal((16, 3))
    rep, rep_c = np.asarray(q.representative(x)), np.asarray(q.representative(c * x))
    np.testing.assert_allclose(rep_c / c, rep, rtol=4 * _EPS, atol=0.0)
    for p in x:
        np.testing.assert_allclose(q.carry(c * p).linear, q.carry(p).linear, rtol=0.0, atol=4 * _EPS)
