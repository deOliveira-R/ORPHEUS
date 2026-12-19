r"""Gates for the oriented lines of space modulo a group, :class:`~orpheus.geometry.manifold.LineQuotient`
(``ORIENTED_LINES.quotient(by)``), and for its fibre over a direction, :class:`~orpheus.geometry.manifold.LineFibre`
(``LineQuotient.over(direction)``).

The line quotient is a bundle over the direction quotient :math:`S^2/\mathrm{lin}(G)`. Its fibre over a direction
:math:`\Omega` is the impact plane :math:`\Omega^\perp` modulo the isotropy :math:`H_\Omega` and the projected
translations :math:`P_\Omega U`: an orbit space of the plane, ``RealSpace(2).quotient(...)``, so it has 0, 1 or 2
coordinates and its orbit volume is the flat arm's own. The invariant measure on lines,
:math:`\mathrm{d}A_\perp\,\mathrm{d}\Omega` per unit measure of :math:`U`, is the fibre's orbit volume times the speed
:math:`|P_{U^\perp}\Omega|` (asked of the group) times the direction measure.

The rows.

* THE DENSITY ON THE THREE ROWS, pointwise and by hand (``l0``, ``verifies("geometry-measure-on-lines")``): :math:`2\pi b`
  on the sphere, :math:`2|P\Omega|` per unit height on the 1-D cylinder, :math:`|\Omega_x|` per unit area on the slab.
* CAUCHY'S LAW over the population of the spatial law (``l1``, ``verifies("geometry-line-domain")``): the integral of a
  body's chord against the measure is :math:`4\pi` times the body's measure per unit of :math:`U`. The fibre's range
  (its coordinates and their domain) and its fold are the TEST's, from its own orbit search on the group's elements
  (:func:`_fibre_by_hand`); production contributes only the fibre's orbit volume, read once per group through ``over``
  at one generic direction, and the speed, asked of the group. The bodies: the ball centred on the origin for a group
  with no translation, the cylinder about the translation axis for one, the slab normal to the transverse axis for two.
  :math:`E(3)` is outside the law: its translations span space, so every direction lies in :math:`U`, a translation along
  every line fixes it, and no line has a compact stabiliser (its own row says so).
* ONE READING STANDS FOR THE STRATUM: the fibre's orbit volume is the same at 8 seeded generic directions per group, and
  at the direction the cp solver asks (:math:`e_x`) on the 1-D cylinder and the sphere it is the generic value.
* THE FIBRE'S MAPS: ``coordinates(lines(c)) == c``; every representative line runs along the fibre's direction; the
  coordinates are constant on the orbits of :math:`H_\Omega` and :math:`P_\Omega U`; a direction in the span :math:`U` of
  the translations (where a translation fixes the line) is refused by name.
* THE VERB SUCCESSORS (G6d) on the three rows.

X1, in both directions (in process, on ``OrbitVolume.constant``, the one place :math:`|W|` enters the density): with
:math:`|W| = 2` everywhere the law reddens every row whose fibre has no fold; with :math:`|W| = 1` everywhere it reddens
every row whose fibre has one; a third control drops the speed (1 everywhere) and reddens exactly the rows whose
speed is not 1 on the sample, the 21 of 36 with translations ([M] 2026-12-16, n = 64: the moved rows read at least
0.375 off 1, the others at most 2e-6, as do all 36 unmutated; ``scratch/ontology/w6/open/U6/pass3/probes/q18_speed_arm.out``).

Independence (X4): the law's fold, range and chord are the test's; the shared upstream with production is the group's
published questions (``translation_axes``, ``representatives``, ``rotation_subgroup``) and ``OrbitVolume.at``.
"""
from __future__ import annotations

import math

import numpy as np
import pytest

from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.line import Line
from orpheus.geometry.manifold import ORIENTED_LINES, LineQuotient, RealSpace
from orpheus.geometry.orbit_volume import OrbitVolume, unit_ball_volume, unit_sphere_area
from orpheus.geometry.spatial_group import group_of
from orpheus.geometry.symmetry import AxisRotation, FullRotation, NoRotation, Realization
from tests.gates.geometry._spatial_population import tabled_groups

_E = np.eye(3)
_HERE = "tests/gates/geometry/test_oriented_lines.py::"
_GENERIC = np.array([0.3141592653589793, 0.5772156649015329, 0.7548776662466927]) / np.linalg.norm(
    [0.3141592653589793, 0.5772156649015329, 0.7548776662466927])
_ROWS = [("CARTESIAN", CoordSystem.CARTESIAN), ("CYLINDRICAL", CoordSystem.CYLINDRICAL), ("SPHERICAL", CoordSystem.SPHERICAL)]


_POPULATION = list(tabled_groups())
_LAW = [g for g in _POPULATION if len(g.translation_axes) < 3]


# -- the test's own fibre: the orbit search on the group's elements ------------------------------------------------------


def _rotation(axis: int, angle: float) -> np.ndarray:
    """The rotation by ``angle`` in the plane of the two other axes, taken in increasing order ``(p, q)``: it carries
    ``e_p`` towards ``e_q`` (so about ``y`` it is the left-handed turn, which the angle formula below expects)."""
    p, q = [i for i in range(3) if i != axis]
    R = np.eye(3)
    R[p, p] = R[q, q] = math.cos(angle)
    R[q, p], R[p, q] = math.sin(angle), -math.sin(angle)
    return R


def _isotropy_by_hand(g: Realization, omega: np.ndarray) -> "tuple[list[np.ndarray], bool]":
    """The linear elements of ``g`` fixing the direction ``omega``, and whether a rotation about ``omega`` is among them.

    A coset representative ``m`` contributes itself where there is no rotation; with rotations about the axis ``a`` it
    contributes the rotation of ``m omega`` onto ``omega`` about ``a``, where one exists (the ``a`` components agree);
    with every rotation, ``omega`` is fixed by a circle of them."""
    rotation = g.rotation_subgroup
    if isinstance(rotation, FullRotation):
        return [], True
    out = []
    for m in g.representatives:
        Q = m.linear
        if isinstance(rotation, AxisRotation):
            a = rotation.axis
            v = Q @ omega
            if abs(v[a] - omega[a]) > 1e-12:
                continue
            p, q = [i for i in range(3) if i != a]
            angle = math.atan2(omega[q], omega[p]) - math.atan2(v[q], v[p])
            Q = _rotation(a, angle) @ Q
        if np.allclose(Q @ omega, omega, atol=1e-12) and not any(np.allclose(Q, R, atol=1e-12) for R in out):
            out.append(Q)
    return out, False


def _fibre_by_hand(g: Realization, omega: np.ndarray) -> dict:
    """The fibre over ``omega`` by the test's own orbit search: the rank of the projected translations, the impact axis
    ``e1`` (normal to the projected translation, where there is one), whether an element of the isotropy reverses it, the
    order of the isotropy, and whether it holds a rotation about ``omega``."""
    U = list(g.translation_axes)
    H, rotating = _isotropy_by_hand(g, omega)
    out = {"rank": len(U), "rotating": rotating, "order": len(H)}
    if len(U) == 1:
        along = _E[U[0]] - omega * omega[U[0]]
        e1 = np.cross(along / np.linalg.norm(along), omega)
        out["e1"] = e1 / np.linalg.norm(e1)
        out["folds"] = any(np.allclose(Q @ out["e1"], -out["e1"], atol=1e-12) for Q in H)
    return out


# -- the bodies and their chords, by hand --------------------------------------------------------------------------------

_R = 1.0


def _measure(rank: int) -> float:
    """The body's measure per unit of U: the unit ball, the unit disc of the cylinder, the slab of half-width 1."""
    return {0: 4.0 * math.pi / 3.0, 1: math.pi, 2: 2.0}[rank]


def _gauss(lo: float, hi: float, n: int = 64) -> "tuple[np.ndarray, np.ndarray]":
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (hi - lo) * x + 0.5 * (hi + lo), 0.5 * (hi - lo) * w


def _inner(g: Realization, omega: np.ndarray, volume: OrbitVolume) -> float:
    """The fibre integral over ``omega``: production's orbit volume times the test's chord over the test's range.

    No translation: a ball's chord depends on the impact radius alone, ``2 sqrt(1 - b^2)``. A radial fibre integrates the
    orbit volume over ``b`` in [0, 1]; a finite isotropy of order ``n`` makes the fibre the plane modulo ``n`` elements,
    the plane's integral of the chord, ``(4 pi / 3)``, over ``n``, times the orbit volume. One translation: the chord of
    the cylinder at transverse offset ``s`` is ``2 sqrt(1 - s^2) / sqrt(1 - omega_u^2)``, over ``s`` in [0, 1] where the
    isotropy reverses ``e1`` and in [-1, 1] otherwise. Two: the slab's chord ``2 / |omega_t|``, a point fibre."""
    fibre = _fibre_by_hand(g, omega)
    rank = fibre["rank"]
    if rank == 0:
        if fibre["rotating"]:
            b, w = _gauss(0.0, _R)
            return float(np.sum(w * volume.at(b) * 2.0 * np.sqrt(1.0 - b * b)))
        return float(volume.at(np.array([0.0]))[0]) * (4.0 * math.pi / 3.0) / fibre["order"]
    if rank == 1:
        u = g.translation_axes[0]
        s, w = _gauss(0.0 if fibre["folds"] else -_R, _R)
        chord = 2.0 * np.sqrt(1.0 - s * s) / math.sqrt(1.0 - omega[u] ** 2)
        return float(np.sum(w * volume.at(np.abs(s)) * chord))
    (t,) = [i for i in range(3) if i not in g.translation_axes]
    return float(volume.at(np.array([0.0]))[0]) * 2.0 / abs(omega[t])


def _cauchy_ratio(g: Realization, n: int = 256) -> float:
    """The law's reading: the integral over the sphere (a Sobol sample of (w, phi), weight 4 pi / n) of the speed asked
    of the group times the fibre integral, over 4 pi times the body's measure. The fibre's orbit volume is read once,
    through ``over`` at the generic direction; the directions of the sample within 1e-9 of the span of the translations
    are dropped (a set of measure zero, where a translation fixes the line)."""
    from scipy.stats import qmc

    lines = ORIENTED_LINES.quotient(g)
    volume = lines.over(_GENERIC).plane.orbit_volume
    q = qmc.Sobol(2, seed=0).random(n)
    w, phi = 2.0 * q[:, 0] - 1.0, 2.0 * math.pi * q[:, 1]
    s = np.sqrt(np.clip(1.0 - w * w, 0.0, None))
    omega = np.stack([s * np.cos(phi), s * np.sin(phi), w], axis=-1)
    speed = g.projected_speed(omega)
    total = 0.0
    for k in range(n):
        if g.translation_axes and np.linalg.norm(omega[k, [i for i in range(3) if i not in g.translation_axes]]) < 1e-9:
            continue
        total += speed[k] * _inner(g, omega[k], volume)
    return total * (4.0 * math.pi / n) / (4.0 * math.pi * _measure(len(g.translation_axes)))


# -- the gates ----------------------------------------------------------------------------------------------------------


@pytest.mark.l0
@pytest.mark.verifies("geometry-measure-on-lines")
def test_the_density_on_the_three_rows_by_hand() -> None:
    """The fibre density at the cp solver's direction and at a generic one: 2 pi b on the sphere, 2 |P Omega| on the 1-D
    cylinder (the fold of the impact sign, per unit height), |Omega_x| on the slab (a point fibre, per unit area)."""
    b = np.array([0.0, 0.25, 0.7, 1.3])
    for omega in (_E[0], _GENERIC):
        sphere = ORIENTED_LINES.quotient(group_of(CoordSystem.SPHERICAL, 1)).over(omega)
        np.testing.assert_allclose(sphere.density(b[:, None]), 2.0 * math.pi * b, rtol=4e-16, atol=0.0)
        cylinder = ORIENTED_LINES.quotient(group_of(CoordSystem.CYLINDRICAL, 1)).over(omega)
        np.testing.assert_allclose(cylinder.density(b[:, None]), np.full(4, 2.0 * math.hypot(omega[0], omega[1])), rtol=4e-16)
        slab = ORIENTED_LINES.quotient(group_of(CoordSystem.CARTESIAN, 1)).over(omega)
        np.testing.assert_allclose(slab.density(np.zeros((4, 0))), np.full(4, abs(omega[0])), rtol=4e-16)


def test_the_population_of_the_line_law() -> None:
    """37 groups admitted by the spatial law ([M] 2026-12-16; 36 before the point section joined E(3)); E(3) is the one
    outside the line law, so 36 law rows."""
    assert len(_POPULATION) == 37
    assert [g.translation_axes for g in _POPULATION if g not in _LAW] == [(0, 1, 2)]


@pytest.mark.l1
@pytest.mark.verifies("geometry-line-domain")
@pytest.mark.parametrize("group", _LAW, ids=[g.name for g in _LAW])
@pytest.mark.rests_on(_HERE + "test_one_reading_stands_for_the_generic_stratum")
def test_cauchys_law_on_every_line_quotient(group: Realization) -> None:
    """The integral of the body's chord against the line measure is 4 pi times the body's measure per unit of U, to
    2e-3 (the Sobol rows over the sphere; the fibre integrals are Gauss-Legendre)."""
    assert abs(_cauchy_ratio(group) - 1.0) <= 2e-3


def _ratios_with_constant(monkeypatch: pytest.MonkeyPatch, weyl: int) -> dict[str, float]:
    def constant(self) -> float:
        return unit_ball_volume(self.exponent) * weyl / 2.0

    def area_constant(self) -> float:
        return unit_sphere_area(self.exponent) * weyl / 2.0

    monkeypatch.setattr(OrbitVolume, "constant", property(constant))
    monkeypatch.setattr(OrbitVolume, "area_constant", property(area_constant))  # `at` reads the area form, `cell_measures` the volume form
    try:
        return {g.name: _cauchy_ratio(g, n=64) for g in _LAW}
    finally:
        monkeypatch.undo()


@pytest.mark.foundation
@pytest.mark.parametrize("weyl", [1, 2])
def test_the_law_reddens_when_the_fold_is_wrong_in_either_direction(monkeypatch: pytest.MonkeyPatch, weyl: int) -> None:
    """X1: with |W| forced to ``weyl`` everywhere, every row whose true fold differs reads off 1 by a factor 2, and
    at least one row moves in each direction."""
    readings = _ratios_with_constant(monkeypatch, weyl)
    truth = {g.name: ORIENTED_LINES.quotient(g).over(_GENERIC).plane.orbit_volume.weyl_order for g in _LAW}
    moved = [name for name, r in readings.items() if abs(r - 1.0) > 0.25]
    assert moved and sorted(moved) == sorted(n for n, w in truth.items() if w != weyl), (moved, truth)


@pytest.mark.foundation
def test_the_law_reddens_when_the_speed_is_dropped(monkeypatch: pytest.MonkeyPatch) -> None:
    """X1, the third control: with the speed the group answers forced to 1 on every direction, every row whose speed is
    not 1 on every direction of the law's own sample reads off 1, and no other row moves. The expected set is the test's:
    the rows whose true speed departs from 1 somewhere on the sample (the rows with translations)."""
    q = __import__("scipy.stats", fromlist=["qmc"]).qmc.Sobol(2, seed=0).random(64)
    w, phi = 2.0 * q[:, 0] - 1.0, 2.0 * math.pi * q[:, 1]
    s = np.sqrt(np.clip(1.0 - w * w, 0.0, None))
    sample = np.stack([s * np.cos(phi), s * np.sin(phi), w], axis=-1)
    expected = sorted(g.name for g in _LAW if np.any(np.abs(g.projected_speed(sample) - 1.0) > 1e-12))
    monkeypatch.setattr(Realization, "projected_speed", lambda self, directions: np.ones(np.shape(directions)[:-1]))
    try:
        readings = {g.name: _cauchy_ratio(g, n=64) for g in _LAW}
    finally:
        monkeypatch.undo()
    moved = sorted(name for name, r in readings.items() if abs(r - 1.0) > 0.05)
    assert expected and moved == expected, (moved, expected, readings)


@pytest.mark.foundation
@pytest.mark.parametrize("group", _LAW, ids=[g.name for g in _LAW])
def test_one_reading_stands_for_the_generic_stratum(group: Realization) -> None:
    """The fibre's orbit volume at 8 seeded generic directions (``default_rng(20261216)``, standard normal, normalised)
    equals the one at the generic direction the law reads."""
    lines = ORIENTED_LINES.quotient(group)
    want = lines.over(_GENERIC).plane.orbit_volume
    for omega in np.random.default_rng(20261216).standard_normal((8, 3)):
        assert lines.over(omega / np.linalg.norm(omega)).plane.orbit_volume == want


@pytest.mark.foundation
@pytest.mark.parametrize("coord", [CoordSystem.CYLINDRICAL, CoordSystem.SPHERICAL], ids=["cylinder", "sphere"])
def test_the_cp_direction_reads_the_generic_fibre(coord: CoordSystem) -> None:
    """The cp solver asks the fibre over e_x, a direction with a larger isotropy than the generic one; its orbit volume is
    still the generic one on the 1-D cylinder and the sphere, so the solver's density is the disintegration's."""
    lines = ORIENTED_LINES.quotient(group_of(coord, 1))
    assert lines.over(_E[0]).plane.orbit_volume == lines.over(_GENERIC).plane.orbit_volume


@pytest.mark.foundation
@pytest.mark.parametrize("group", _LAW, ids=[g.name for g in _LAW])
def test_the_fibre_lifts_and_reads_its_coordinates(group: Realization) -> None:
    """``coordinates(lines(c)) == c`` to 8 ulp of the coordinate's size; every representative line runs along the
    fibre's direction; the coordinates are constant on the orbits of the isotropy and the projected translations
    (seeded impact points, ``default_rng(5)``)."""
    fibre = ORIENTED_LINES.quotient(group).over(_GENERIC)
    k = fibre.plane.section.dimension
    rng = np.random.default_rng(5)
    c = np.abs(rng.uniform(0.1, 1.5, size=(16, k)))
    lines = fibre.lines(c)
    np.testing.assert_allclose(fibre.coordinates(lines), c, rtol=8 * np.finfo(float).eps, atol=8 * np.finfo(float).eps)
    np.testing.assert_array_equal(lines.direction, np.broadcast_to(fibre.direction, lines.direction.shape))
    impact = rng.standard_normal((16, 3))
    impact -= np.outer(impact @ fibre.direction, fibre.direction)
    here = fibre.coordinates(Line.through(impact, np.broadcast_to(fibre.direction, impact.shape)))
    H, _ = _isotropy_by_hand(group, fibre.direction)
    for Q in H:
        moved = Line.through(impact @ Q.T, np.broadcast_to(fibre.direction, impact.shape))
        np.testing.assert_allclose(fibre.coordinates(moved), here, atol=1e-12)
    for u in group.translation_axes:
        moved = Line.through(impact + 0.7 * _E[u], np.broadcast_to(fibre.direction, impact.shape))
        np.testing.assert_allclose(fibre.coordinates(moved), here, atol=1e-12)


_FIXED = "a translation along each line fixes it"


def _directions(seed: int) -> np.ndarray:
    """8 seeded directions (``default_rng(seed)``), then each with one coordinate set to 0 (a direction on a coordinate
    plane, a mirror of many groups), then the three axes, each in both senses."""
    rng = np.random.default_rng(seed)
    v = rng.standard_normal((8, 3))
    on_planes = v.copy()
    on_planes[np.arange(8), np.arange(8) % 3] = 0.0
    out = np.concatenate([v, on_planes, _E, -_E])
    return out / np.linalg.norm(out, axis=1)[:, None]


def _turns(g: Realization, rng: np.random.Generator) -> "list[np.ndarray]":
    """Seeded linear elements of ``g``, not from the carry: each coset representative's linear part, times a seeded turn
    about the rotation axis, or times a seeded proper rotation when every rotation is in the group."""
    out = []
    for m in g.representatives:
        Q = m.linear
        match g.rotation_subgroup:
            case AxisRotation(axis=a):
                Q = _rotation(a, float(rng.uniform(0.0, 2.0 * math.pi))) @ Q
            case FullRotation():
                R, r = np.linalg.qr(rng.standard_normal((3, 3)))
                R = R * np.sign(np.diag(r))
                Q = (R if np.linalg.det(R) > 0 else -R) @ Q
        out.append(Q)
    return out


def _fibre_or_none(lines: LineQuotient, omega: np.ndarray):
    try:
        return lines.over(omega)
    except ValueError as refusal:
        assert _FIXED in str(refusal)
        return None


@pytest.mark.foundation
@pytest.mark.parametrize("group", _LAW, ids=[g.name for g in _LAW])
def test_the_fibre_is_a_function_of_the_orbit(group: Realization) -> None:
    """``over(Q Omega)`` and ``over(Omega)`` have one orbit volume, one speed (to 4 ulp) and one planar dimension, for the
    seeded linear elements ``Q`` of the group (``_turns``, ``default_rng(40)``) at the directions of ``_directions(40)``:
    seeded ones, ones on a coordinate plane, and the axes. A direction in the span of the translations is refused on
    both sides alike. First red, on the tree before the carry: the fibre over a direction reached from outside the
    chamber onto a mirror read the trivial isotropy (qa's N1, 9 of 37 groups at least)."""
    lines = ORIENTED_LINES.quotient(group)
    rng = np.random.default_rng(40)
    bad = []
    for omega in _directions(40):
        here = _fibre_or_none(lines, omega)
        for Q in _turns(group, rng):
            there = _fibre_or_none(lines, Q @ omega)
            if here is None or there is None:
                assert here is None and there is None, (omega.tolist(), Q.tolist())
                continue
            if (there.plane.orbit_volume != here.plane.orbit_volume
                    or abs(there.speed - here.speed) > 4 * np.finfo(float).eps
                    or there.plane.dim != here.plane.dim):
                bad.append((omega.round(3).tolist(), str(here.plane.orbit_volume), str(there.plane.orbit_volume)))
    assert not bad, bad[:4]


_MIRROR_GROUPS = [g for g in _LAW if isinstance(g.rotation_subgroup, NoRotation)]


@pytest.mark.foundation
@pytest.mark.parametrize("group", _MIRROR_GROUPS, ids=[g.name for g in _MIRROR_GROUPS])
def test_a_direction_on_a_mirror_keeps_its_isotropy(group: Realization) -> None:
    """On a group with no rotation, the representative of a direction is the direction with its chamber's columns made
    non-negative, exactly; so the isotropy read at the representative of a direction on a coordinate plane, reached
    from outside the chamber, is the isotropy at that exact point (``_directions(41)``, each negated)."""
    df = ORIENTED_LINES.quotient(group).direction_factor
    for omega in -_directions(41):
        hand = omega.copy()
        for column, _ in df.section.chamber:
            hand[column] = abs(hand[column])
        rep = np.asarray(df.representative(omega[None, :]), dtype=float)[0]
        assert df.isotropy(rep) == df.isotropy(hand), (group.name, omega.tolist(), rep.tolist())


@pytest.mark.foundation
@pytest.mark.parametrize("group", _LAW, ids=[g.name for g in _LAW])
def test_the_fibre_over_an_asked_direction_reads_back_its_lines(group: Realization) -> None:
    """The fibre answers for the direction asked, off the chamber too (``-_GENERIC`` and ``_directions(42)`` negated): its
    direction is the one asked, bitwise; its lines run along it; ``coordinates(lines(c)) == c`` to 8 ulp; and its density
    equals the density of the fibre over the representative to 4 ulp."""
    lines = ORIENTED_LINES.quotient(group)
    df = lines.direction_factor
    rng = np.random.default_rng(42)
    for omega in np.concatenate([-_GENERIC[None, :], -_directions(42)]):
        fibre = _fibre_or_none(lines, omega)
        if fibre is None:
            continue
        np.testing.assert_array_equal(fibre.direction, omega)
        k = fibre.plane.section.dimension
        c = np.abs(rng.uniform(0.1, 1.5, size=(8, k)))
        drawn = fibre.lines(c)
        np.testing.assert_allclose(drawn.direction, np.broadcast_to(omega, drawn.direction.shape), atol=2 * np.finfo(float).eps)
        np.testing.assert_allclose(fibre.coordinates(drawn), c, rtol=8 * np.finfo(float).eps, atol=8 * np.finfo(float).eps)
        rep = np.asarray(df.representative(omega[None, :]), dtype=float)[0]
        np.testing.assert_allclose(fibre.density(c), lines.over(rep).density(c), rtol=4 * np.finfo(float).eps)


_FRAME_ROWS = [g for g in _LAW if g.name in ("D_2h", "T_yz:O2_x")]


@pytest.mark.foundation
@pytest.mark.parametrize("group", _FRAME_ROWS, ids=[g.name for g in _FRAME_ROWS])
def test_the_impact_axes_on_a_finite_group_and_on_two_translations(group: Realization) -> None:
    """The fibre's impact axes at a direction of the chamber are orthonormal, normal to the direction and right-handed
    (``e1 = e2 x Omega``), and the projected translations lie in the span of the axes the steps name and are normal to
    the others. The rows the Cauchy law cannot see: on a finite group and on two translations the orbit volume is the
    same in any frame, so a frame with its axes exchanged passes the law and reddens here (qa's blind spot)."""
    assert len(_FRAME_ROWS) == 2
    for omega in _directions(43)[:8]:
        omega = np.abs(omega)
        fibre = _fibre_or_none(ORIENTED_LINES.quotient(group), omega)
        if fibre is None:
            continue
        e = fibre.axes.columns
        np.testing.assert_allclose(e.T @ e, np.eye(2), atol=4 * np.finfo(float).eps)
        np.testing.assert_allclose(omega @ e, 0.0, atol=4 * np.finfo(float).eps)
        np.testing.assert_allclose(e[:, 0], np.cross(e[:, 1], omega), atol=4 * np.finfo(float).eps)
        others = [j for j in range(2) if j not in fibre.axes.steps]
        for u in group.translation_axes:
            projected = _E[u] - omega * omega[u]
            np.testing.assert_allclose(projected @ e[:, others], 0.0, atol=4 * np.finfo(float).eps)
        assert len(fibre.axes.steps) == len(group.translation_axes)




def test_a_direction_in_the_span_of_the_translations_is_refused_by_name() -> None:
    """Omega in the span U of the translations: a translation along the line fixes it, its stabiliser is not compact, and
    the refusal says so. The slab's in-plane directions (e_y, e_z, and their bisector), the cylinder's axis (both
    senses), and for E(3), the one group of the population whose translations span space, every direction: the generic
    one and the three axes. Control: the slab's and the cylinder's generic direction answer a fibre."""
    for coord, omegas in ((CoordSystem.CARTESIAN, (_E[1], _E[2], (_E[1] + _E[2]) / math.sqrt(2.0))),
                          (CoordSystem.CYLINDRICAL, (_E[2], -_E[2]))):
        lines = ORIENTED_LINES.quotient(group_of(coord, 1))
        for omega in omegas:
            with pytest.raises(ValueError, match=_FIXED):
                lines.over(omega)
        assert lines.over(_GENERIC).speed > 0.0
    (e3,) = [g for g in _POPULATION if len(g.translation_axes) == 3]
    assert e3.name == "T_xyz:O3" and [g for g in _POPULATION if g not in _LAW] == [e3]
    for omega in (_GENERIC, *_E):
        with pytest.raises(ValueError, match=_FIXED):
            ORIENTED_LINES.quotient(e3).over(omega)


@pytest.mark.foundation
def test_g6d_the_verb_successors_on_the_three_rows() -> None:
    """[G6d] The retired ``Chart`` verbs and their successors on the three rows, by hand: ``acts_on_kept_space`` is a
    folded section, ``kept_columns`` the orbit volume's exponent, ``measure_density`` ``orbit_volume.at``,
    ``line_domain().shape`` the line quotient's direction factor (O3, Dinfh, O2_x). ``directions_at`` has no production
    successor: the references' ``BodyForms.directions_at`` holds it.
    """
    table = {"CARTESIAN": (False, 1, "O2_x"), "CYLINDRICAL": (True, 2, "Dinfh"), "SPHERICAL": (True, 3, "O3")}
    for name, coord in _ROWS:
        q = RealSpace(3).quotient(group_of(coord, 1))
        acts, d, factor = table[name]
        assert q.section.is_folded is acts
        assert q.orbit_volume.exponent == d
        np.testing.assert_allclose(q.orbit_volume.at(np.array([0.5, 1.5])), coord.measure_constant * coord.measure_coordinate.derivative(np.array([0.5, 1.5])), rtol=4 * np.finfo(float).eps, atol=0)  # `at` is the closed-form area; c*T' is its derivation, within 2 ulp on the sphere
        assert ORIENTED_LINES.quotient(q.by).direction_factor.by.name == factor


@pytest.mark.foundation
def test_over_admits_exactly_the_directions_of_lines() -> None:
    """``over`` reads the law of a line's direction (``Line.direction_refusal``), not a tolerance of its own: on the
    cylinder's line space a direction 1e-13 off unit length is refused at ``over``, one 2 ulp off is admitted and its
    fibre's ``lines`` answer. First red (the review's S52): ``over`` admitted within 1e-12, and the refusal came later,
    from ``fibre.lines``."""
    lines = ORIENTED_LINES.quotient(group_of(CoordSystem.CYLINDRICAL, 1))
    omega = np.array([0.6, 0.0, 0.8])
    with pytest.raises(ValueError, match="unit vector"):
        lines.over(omega * (1.0 + 1e-13))
    fibre = lines.over(omega * (1.0 + 2 * np.finfo(float).eps))
    assert np.asarray(fibre.lines(np.array([[0.3]])).direction).shape == (1, 3)
