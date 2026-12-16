"""Gates for the oriented lines of space modulo a group, :class:`~orpheus.geometry.manifold.LineQuotient`
(``ORIENTED_LINES.quotient(by)``), which replaced ``Chart.line_domain`` and its ``LineDomain`` in W6 U6.

Rows LD1-LD5 are the retired ``test_line_domain.py``'s, re-posed with every expected value unchanged: ``LineShape``
(a tag the old domain was branched on) is gone from production, and a row's realization is read from its axes. Rows G6a
and G6d and the Cauchy law outside the three rows are U6's (``.claude/plans/ontology_w6_spec.md`` 6.7, 6.13). The
directions at a point (G6f) left production with the references' closed forms (ruling S1 of U6): their gate is
``tests/gates/derivations/test_body_forms.py``.

P1 step (b), third rung, of the characteristic-reference campaign
(``.claude/plans/characteristic_reference_architecture.md``, "P1 step (b), third
rung: API sketch", item 2, and the user's ruling of 2026-10-06 that the
cylinder's second coordinate is the polar angle theta = arccos mu_z).
Verification spec ``scratch/characteristic_architecture/p1_step_b3/spec.md``,
rows LD1-LD5.

The object: the oriented lines of space modulo the chart's group, a box in at
most two coordinates, with the invariant measure dA_perp dOmega counted per
unit of the discarded measure. Its density is the beam density
(``LineQuotient.beam_density``, gated in ``test_quotient_rows.py``) times the direction
measure the quotient folds into one point: 4 pi on the sphere, 2 pi x 2 sin
theta on the cylinder (the azimuth, the fold theta <-> pi - theta, and
dOmega = sin theta dtheta dphi), 2 pi on the slab. In closed form 8 pi^2 b,
8 pi sin^2 theta and 2 pi |mu|, typed here.

Independence (X4). LD3 (Cauchy) integrates the domain's density times the 3-D
chord length the P0 kernel returns (``ConcentricPartition.chord``, gated against
closed forms in ``test_chord.py``) with a rule written here, and compares with
4 pi times ``orbit_volume.cell_measures``, a derivation sharing no identity with a chord
integral. Stabiliser, declared: on the cylinder the chord carries 1/|P Omega|
(the kernel's obliquity) and the density |P Omega|, so their product is blind to
a common error in both; LD2 pins the density pointwise.

Levels: LD2 ``l0`` with ``verifies("geometry-measure-on-lines")``; LD3 ``l1``
with ``verifies("geometry-line-domain")`` (minted 2026-10-07); the others are
``foundation``.
"""
from __future__ import annotations

import math

import numpy as np
import pytest

from orpheus.geometry.chord import ConcentricPartition, line_image
from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.manifold import ORIENTED_LINES, Quotient, RealSpace
from orpheus.geometry.spatial_group import group_of

_EPS = float(np.finfo(float).eps)
_HERE = "tests/gates/geometry/test_oriented_lines.py::"
_CHART = "tests/gates/geometry/test_quotient_rows.py::"
_CHORD = "tests/gates/geometry/test_chord.py::"
_MEASURE = "tests/gates/geometry/test_line_measure.py::"

_SLAB, _CYL, _SPH = (RealSpace(3).quotient(group_of(c, 1)) for c in (CoordSystem.CARTESIAN, CoordSystem.CYLINDRICAL, CoordSystem.SPHERICAL))
_COORD_OF = {_SLAB: CoordSystem.CARTESIAN, _CYL: CoordSystem.CYLINDRICAL, _SPH: CoordSystem.SPHERICAL}

#: (id, chart, axes, bounds): the table by hand, from the groups. O(3) folds a line's orientation; D_inf_h
#: (with the axial translations) folds the azimuth and theta <-> pi - theta; O(2)_x fixes the kept space, so a
#: slab line and its reverse are two orbits (mu and -mu).
_TABLE = [
    ("sphere", _SPH, ("impact",), ((0.0, math.inf),)),
    ("cylinder", _CYL, ("impact", "polar_angle"), ((0.0, math.inf), (0.0, math.pi / 2))),
    ("slab", _SLAB, ("cosine",), ((-1.0, 1.0),)),
]


@pytest.mark.foundation
@pytest.mark.parametrize(("chart", "axes", "bounds"), [t[1:] for t in _TABLE], ids=[t[0] for t in _TABLE])
def test_the_line_quotient_of_each_row(chart, axes, bounds) -> None:
    """[LD1] Axes and bounds per row, by hand; the three rows produce three distinct axis tuples.

    First reds: the cylinder's polar bound pi (no fold of theta and pi - theta;
    LD3 reds by a factor 2 too); the second axis left as the axial cosine.
    """
    domain = ORIENTED_LINES.quotient(chart.by)
    assert domain.axes == axes
    assert domain.bounds == bounds
    assert len({ORIENTED_LINES.quotient(c.by).axes for _, c, *_ in _TABLE}) == len(_TABLE)


_SPHERE_AXES, _CYLINDER_AXES, _SLAB_AXES = (t[2] for t in _TABLE)


def _grid(chart: Quotient) -> np.ndarray:
    axes = ORIENTED_LINES.quotient(chart.by).axes
    if axes == _SPHERE_AXES:
        return np.array([[0.0], [0.3], [1.9], [37.0]])
    if axes == _CYLINDER_AXES:
        b, t = np.meshgrid([0.0, 0.3, 1.9, 37.0], [0.0, 0.2, 0.7, 1.3, math.pi / 2], indexing="ij")
        return np.stack([b.ravel(), t.ravel()], axis=-1)
    if axes == _SLAB_AXES:
        return np.array([[-1.0], [-0.3], [0.0], [0.7], [1.0]])
    raise AssertionError(chart)


def _by_hand(chart: Quotient, q: np.ndarray) -> np.ndarray:
    axes = ORIENTED_LINES.quotient(chart.by).axes
    if axes == _SPHERE_AXES:
        return 8.0 * math.pi ** 2 * q[:, 0]
    if axes == _CYLINDER_AXES:
        return 8.0 * math.pi * np.sin(q[:, 1]) ** 2
    if axes == _SLAB_AXES:
        return 2.0 * math.pi * np.abs(q[:, 0])
    raise AssertionError(chart)


@pytest.mark.l0
@pytest.mark.verifies("geometry-measure-on-lines")
@pytest.mark.parametrize("chart", [t[1] for t in _TABLE], ids=[t[0] for t in _TABLE])
@pytest.mark.rests_on(_HERE + "test_the_line_quotient_of_each_row", _CHART + "test_the_beam_density_of_each_chart")
def test_the_density_is_the_beam_density_times_the_folded_directions(chart) -> None:
    """[LD2] density = 8 pi^2 b (sphere), 8 pi sin^2 theta (cylinder), 2 pi |mu| (slab); and = beam density x fold.

    The closed forms typed here, 8 ulp; the factorisation leg reads
    ``Chart.beam_density`` of the domain's own lines times the fold (4 pi, 4 pi
    sin theta, 2 pi), 4 ulp. Not divided by 4 pi (that is the consumer's). First
    reds: the sphere's fold 2 pi; the cylinder without one sin theta (the
    Jacobian of mu_z -> theta, or the beam's |P Omega|); the slab's density
    without |mu|; a division by 4 pi here.
    """
    domain = ORIENTED_LINES.quotient(chart.by)
    q = _grid(chart)
    got = domain.density(q)
    want = _by_hand(chart, q)
    np.testing.assert_allclose(got, want, rtol=8 * _EPS, atol=8 * _EPS * float(np.max(want)))
    impact = q[:, 0] if domain.axes != _SLAB_AXES else np.zeros(len(q))
    beam = domain.beam_density(impact, domain.lines(q).direction)
    fold = {_SPHERE_AXES: 4.0 * math.pi + 0.0 * q[:, 0], _SLAB_AXES: 2.0 * math.pi + 0.0 * q[:, 0],
            _CYLINDER_AXES: 4.0 * math.pi * np.sin(q[:, -1])}[domain.axes]
    np.testing.assert_allclose(got, beam * fold, rtol=4 * _EPS, atol=4 * _EPS * float(np.max(want)))


_N = 32


def _pieces_in_b(breakpoints) -> tuple[np.ndarray, np.ndarray]:
    """Nodes and weights on b in [0, R]: per piece [lo, hi], Gauss-Legendre in phi with b = hi sin(phi) (``test_line_measure``)."""
    x, w = np.polynomial.legendre.leggauss(_N)
    edges = [0.0, *[r for r in breakpoints if r > 0.0]]
    nodes, weights = [], []
    for lo, hi in zip(edges, edges[1:]):
        a, b = math.asin(lo / hi), math.pi / 2
        phi = 0.5 * (b - a) * x + 0.5 * (b + a)
        nodes.append(hi * np.sin(phi))
        weights.append(0.5 * (b - a) * w * hi * np.cos(phi))
    return np.concatenate(nodes), np.concatenate(weights)


def _test_rule(chart: Quotient, breakpoints) -> tuple[np.ndarray, np.ndarray]:
    """The test's own rule on the domain (never the reference's ``LineRule``)."""
    x, w = np.polynomial.legendre.leggauss(_N)
    axes = ORIENTED_LINES.quotient(chart.by).axes
    if axes == _SPHERE_AXES:
        b, wb = _pieces_in_b(breakpoints)
        return b[:, None], wb
    if axes == _CYLINDER_AXES:
        b, wb = _pieces_in_b(breakpoints)
        theta, wt = math.pi / 4 * (x + 1.0), math.pi / 4 * w
        bb, tt = np.meshgrid(b, theta, indexing="ij")
        return np.stack([bb.ravel(), tt.ravel()], axis=-1), np.outer(wb, wt).ravel()
    if axes == _SLAB_AXES:
        half = 0.5 * (x + 1.0)
        return np.concatenate([-half, half])[:, None], np.concatenate([0.5 * w, 0.5 * w])
    raise AssertionError(chart)


_BODIES = [
    ("sphere_solid", _SPH, (0.0, 0.5, 1.5, 2.0)),
    ("sphere_hollow", _SPH, (0.4, 0.5, 1.5, 2.0)),
    ("cylinder_solid", _CYL, (0.0, 0.5, 1.5, 2.0)),
    ("cylinder_hollow", _CYL, (0.4, 0.5, 1.5, 2.0)),
    ("slab", _SLAB, (0.0, 0.4, 1.5, 2.3)),
]


@pytest.mark.l1
@pytest.mark.verifies("geometry-line-domain")
@pytest.mark.parametrize(("chart", "breakpoints"), [b[1:] for b in _BODIES], ids=[b[0] for b in _BODIES])
@pytest.mark.rests_on(_HERE + "test_the_density_is_the_beam_density_times_the_folded_directions",
                      _CHORD + "test_every_slot_length_matches_the_closed_form",
                      _MEASURE + "test_cauchys_mean_chord_is_four_volume_over_surface")
def test_cauchys_formula_on_the_line_quotient(chart, breakpoints) -> None:
    """[LD3] The integral over the domain of density x the 3-D chord length through the body is 4 pi x its measure.

    The chord lengths are the kernel's (every slot inside the body: the cavity of a
    hollow body is outside it); the measure is ``orbit_volume.cell_measures`` (the one
    definition); the rule is this file's: per piece b = r_j sin(phi) (absorbing
    each chord's square-root end), Gauss-Legendre in theta, and in mu on each
    sign. 64 n P eps (the reduction depth; `[M]` on the spec's prototype with the
    reference's own rule: 0 sphere, 7.1e-13 cylinder at 16, 2.2e-16 slab). First
    reds (`[M]` the spec's arms): the sphere's fold 2 pi: -0.50; the cylinder's fold 2 pi: -0.50;
    the cylinder density without |P Omega|: +0.53; the slab without |mu|: +13.
    """
    domain = ORIENTED_LINES.quotient(chart.by)
    q, w = _test_rule(chart, breakpoints)
    partition = ConcentricPartition.of(_COORD_OF[chart], breakpoints)
    chord = partition.chord(domain.lines(q))
    inside = (chord.slot_region < partition.n_regions) & np.isfinite(chord.slot_length)
    length = np.sum(np.where(inside, chord.slot_length, 0.0), axis=-1)
    total = float(np.sum(w * domain.density(q) * length))
    want = 4.0 * math.pi * float(np.sum(chart.orbit_volume.cell_measures(np.asarray(breakpoints))))
    pieces = len([r for r in breakpoints if r > 0.0])
    assert abs(total / want - 1.0) <= 64 * _N * pieces * _EPS, f"{total / want - 1.0:.2e}"


@pytest.mark.foundation
@pytest.mark.parametrize("chart", [t[1] for t in _TABLE], ids=[t[0] for t in _TABLE])
@pytest.mark.rests_on(_HERE + "test_the_line_quotient_of_each_row",
                      _CHART + "test_the_image_of_a_line_and_its_shift")
def test_the_representative_lines_carry_their_coordinates(chart) -> None:
    """[LD4] b of each representative line under ``chord.line_image`` is the coordinate b to 2 ulp; cos(theta) its axial
    cosine, bitwise; the slab line's Omega_x is mu, bitwise; every direction a unit vector.

    Not bitwise in b (`[M]` 2026-10-06: 1 ulp at b = 0.3, theta = 0.2): a ``Line``
    stores its moment p x Omega and returns its foot as Omega x m, so the foot's
    b is 0.3 (Omega_x^2 + Omega_z^2) rounded, and the docstring of
    the retired ``LineDomain.lines`` ("bit for bit") claimed more than the kernel's Plücker
    representation delivers. First red: the representative foot at (b, 0, 0) with an in-plane direction
    having an x component (the image's b is then not the coordinate).
    """
    domain = ORIENTED_LINES.quotient(chart.by)
    q = _grid(chart)
    lines = domain.lines(q)
    np.testing.assert_allclose(np.linalg.norm(lines.direction, axis=-1), 1.0, rtol=0.0, atol=2 * _EPS)
    if domain.axes == _SLAB_AXES:
        np.testing.assert_array_equal(lines.direction[:, 0], q[:, 0])
    else:
        np.testing.assert_allclose(line_image(chart, lines).impact_parameter, q[:, 0], rtol=2 * _EPS, atol=0.0)
        if domain.axes == _CYLINDER_AXES:
            np.testing.assert_array_equal(lines.direction[:, 2], np.cos(q[:, 1]))


_BAD = [
    ("sphere_b_negative", _SPH, [[-1e-12]], "lies in"),
    ("sphere_b_nan", _SPH, [[math.nan]], "lies in"),
    ("sphere_b_inf", _SPH, [[math.inf]], "lies in"),
    ("cylinder_theta_above", _CYL, [[0.3, math.pi / 2 + 1e-12]], "lies in"),
    ("cylinder_theta_below", _CYL, [[0.3, -1e-12]], "lies in"),
    ("slab_mu_above", _SLAB, [[1.0 + 1e-12]], "lies in"),
    ("cylinder_one_coordinate", _CYL, [[0.3]], "have shape"),
    ("sphere_two_coordinates", _SPH, [[0.3, 0.1]], "have shape"),
]


@pytest.mark.foundation
@pytest.mark.parametrize("verb", ["lines", "density"])
@pytest.mark.parametrize(("chart", "bad", "fragment"), [b[1:] for b in _BAD], ids=[b[0] for b in _BAD])
def test_a_coordinate_off_the_domain_is_refused(chart, bad, fragment, verb) -> None:
    """[LD5] A coordinate outside its bound or not finite, or of the wrong width, is refused by its own fragment.

    The two fragments are disjoint (asserted once). First red: either guard
    deleted (its legs return a line or a density silently).
    """
    assert "lies in" not in "have shape" and "have shape" not in "lies in"
    with pytest.raises(ValueError, match=fragment):
        getattr(ORIENTED_LINES.quotient(chart.by), verb)(np.array(bad))


# ── U6 gates (``.claude/plans/ontology_w6_spec.md`` 6.7 and the G6 rows of 6.13) ────────────────────────────────────────

import hashlib  # noqa: E402
import itertools  # noqa: E402

from orpheus.geometry.chord import RadialImage  # noqa: E402
from orpheus.geometry.line import Line  # noqa: E402
from orpheus.geometry.manifold import SPHERE, LineQuotient  # noqa: E402
from orpheus.geometry.symmetry import CoordinateSubspace, Lattice, Realization  # noqa: E402
from tests.gates.geometry import test_spatial_quotient_law as _law  # noqa: E402
from tests.gates.geometry._tables.chart_lines import CHART_LINES  # noqa: E402

_E = np.eye(3)


def _digest(a) -> str:
    """sha256 of the float64 bytes, the encoding ``scratch/ontology/w6/open/U6/tables/capture_u6.py`` recorded the retired ``Chart`` with."""
    return hashlib.sha256(np.ascontiguousarray(np.asarray(a, dtype=float)).tobytes()).hexdigest()


def _points(seed: int, bounds, n: int = 2001) -> np.ndarray:
    """The capture's sample: uniform in the box (the impact parameter capped at 3), first and last rows at the corners."""
    lo = np.array([b[0] for b in bounds], dtype=float)
    hi = np.array([min(b[1], 3.0) for b in bounds], dtype=float)
    q = lo + (hi - lo) * np.random.default_rng(seed).uniform(size=(n, len(bounds)))
    if len(bounds):
        q[0], q[1] = lo, hi
    return q


def _hexbounds(bounds) -> tuple:
    return tuple((float(a).hex(), float(b).hex()) for a, b in bounds)


_ROWS = [("CARTESIAN", CoordSystem.CARTESIAN), ("CYLINDRICAL", CoordSystem.CYLINDRICAL), ("SPHERICAL", CoordSystem.SPHERICAL)]


@pytest.mark.foundation
@pytest.mark.parametrize(("name", "coord"), _ROWS, ids=[r[0].lower() for r in _ROWS])
def test_g6a_the_line_quotient_reads_the_retired_line_domain_bitwise(name: str, coord: CoordSystem) -> None:
    """[G6a, the digest half] On each row: axes, bounds, the representative lines' feet and directions, the density, the
    beam density and the projected speed equal the retired ``Chart(coord).line_domain()`` / ``Chart.beam_density`` /
    ``Chart.projected_speed`` bit for bit (sha256 of float64 bytes; the record is ``_tables/chart_lines.py``, captured on
    the base tree by ``scratch/ontology/w6/open/U6/tables/capture_u6.py``). First red `[M]` 2026-12-16: the cylinder's direction density as the w box's
    4 pi with no sin(theta) (the density digest moves); ``beam_density`` with ``k = dim(section) - 2`` in place of the fibre's
    orbit volume (the sphere's and the cylinder's beam digests move).
    """
    lines, record = ORIENTED_LINES.quotient(group_of(coord, 1)), CHART_LINES[name]
    assert lines.axes == record["axes"]
    assert _hexbounds(lines.bounds) == record["bounds"]
    q = _points(0, lines.bounds)
    ln = lines.lines(q)
    assert _digest(ln.foot) == record["foot"]
    assert _digest(ln.direction) == record["direction"]
    assert _digest(lines.density(q)) == record["density"]
    b = np.random.default_rng(1).uniform(0.0, 3.0, 2001)
    om = np.random.default_rng(2).normal(size=(2001, 3))
    om /= np.linalg.norm(om, axis=1)[:, None]
    assert _digest(lines.beam_density(b, om)) == record["beam_density"]
    assert _digest(lines.spatial.projected_speed(om)) == record["projected_speed"]


# ---- the Cauchy law beyond the three rows: a test-side chord against production's fibre and direction box -------------

_NO_LATTICE = Lattice(CoordinateSubspace(3, ()), ())


def _population() -> list[Realization]:
    """The groups the spatial law admits (``test_spatial_quotient_law``'s generators, twists and translation sets)."""
    seen: dict[Realization, None] = {}
    for k in range(4):
        for gens in itertools.combinations(_law.GENERATORS, k):
            for twists in _law.ROTATIONS.values():
                for u in itertools.chain.from_iterable(itertools.combinations(range(3), n) for n in range(4)):
                    try:
                        g = Realization.generated_by(tuple(_law.GENERATORS[x] for x in gens),
                                                     tuple(twists) + tuple((np.zeros((3, 3)), _E[i]) for i in u), _NO_LATTICE)
                    except ValueError:
                        continue
                    seen.setdefault(g, None)
    out = []
    for g in seen:
        try:
            if g.orbit_stabiliser == g:
                RealSpace(3).quotient(g)
                out.append(g)
        except (ValueError, NotImplementedError):
            continue
    return out


def _admitted() -> list[LineQuotient]:
    admitted = []
    for g in _population():
        try:
            lines = ORIENTED_LINES.quotient(g)
            lines.fibre  # noqa: B018
        except NotImplementedError:
            continue
        admitted.append(lines)
    return admitted


_ADMITTED = _admitted()


def _ball_chord(perp: list[int], foot: np.ndarray, omega: np.ndarray) -> np.ndarray:
    """The chord of the line (foot, omega) through the unit ball of the columns ``perp`` (|P_perp x| <= 1)."""
    p, d = foot[:, perp], omega[:, perp]
    a, b, c = (d * d).sum(-1), 2.0 * (p * d).sum(-1), (p * p).sum(-1) - 1.0
    disc = b * b - 4.0 * a * c
    ok = (disc > 0.0) & (a > 0.0)
    return np.where(ok, np.sqrt(np.where(ok, disc, 0.0)) / np.where(a > 0.0, a, 1.0), 0.0)


def _cauchy_ratio(lines: LineQuotient, n_qmc: int = 2 ** 16) -> float:
    """The integral over the line quotient of chord x density, over 4 pi x the ball's measure per unit of U.

    The directions run over the whole sphere, uniformly (a Sobol sample of (w, phi), weight 4 pi / n): the integrand is
    invariant under the group, so its integral over S^2 is its integral over the direction quotient against the
    quotient's pushed-forward measure, and the gate shares no direction chart with production. The fibre's density is
    production's (``beam_density``); only the foot of a fibre coordinate is built here: the origin for a point fibre,
    ``b (Omega x P_Omega e_u)/|.|`` for a line fibre, ``b f`` with ``f`` a unit vector of the impact plane for a radial
    one. The impact parameter runs over [0, 1] where the fibre folds it (constant 2, or the radial fibre) and over
    [-1, 1] otherwise.
    """
    from scipy.stats import qmc

    fibre, u = lines.fibre, lines.by.component.translations.axes
    perp = [i for i in range(3) if i not in u]
    measure = {3: 4.0 * math.pi / 3.0, 2: math.pi, 1: 2.0}[len(perp)]
    folded = fibre.exponent == 2 or fibre.constant == 2.0
    tail = [] if len(u) == 2 else [(0.0, 1.0) if folded else (-1.0, 1.0)]
    bounds = [(-1.0, 1.0), (0.0, 2.0 * math.pi)] + tail
    lo, hi = np.array([b[0] for b in bounds]), np.array([b[1] for b in bounds])
    q = lo + qmc.Sobol(len(bounds), seed=0).random(n_qmc) * (hi - lo)
    wq = np.full(n_qmc, float(np.prod(hi - lo)) / n_qmc)              # dOmega = dw dphi (Archimedes)
    w, phi = q[:, 0], q[:, 1]
    s_ = np.sqrt(np.clip(1.0 - w * w, 0.0, None))
    omega = np.stack([s_ * np.cos(phi), s_ * np.sin(phi), w], axis=-1)
    b = q[:, 2] if q.shape[1] > 2 else np.zeros(len(q))
    if len(u) == 2:
        foot = np.zeros_like(omega)
    elif len(u) == 1:
        along = _E[u[0]] - omega * omega[:, [u[0]]]
        foot = b[:, None] * np.cross(omega, along / np.linalg.norm(along, axis=1)[:, None])
    else:
        f = np.cross(omega, _E[0])
        small = np.linalg.norm(f, axis=1) < 1e-8
        f[small] = np.cross(omega[small], _E[1])
        foot = b[:, None] * f / np.linalg.norm(f, axis=1)[:, None]
    density = lines.beam_density(np.abs(b), omega)
    return float(np.sum(wq * density * _ball_chord(perp, foot, omega))) / (4.0 * math.pi * measure)


@pytest.mark.l1
@pytest.mark.verifies("geometry-line-domain")
@pytest.mark.parametrize("lines", _ADMITTED, ids=[ln.by.name for ln in _ADMITTED])
def test_g6a_cauchys_law_on_every_admitted_line_quotient(lines: LineQuotient) -> None:
    """[G6a, the law half] For every admitted line quotient (`[M]` 2026-12-16: 11 of the 36 groups the spatial law admits;
    16 have a linear part outside the sphere table, 9 a finite generic fibre group, the fibre's scope edge), the integral
    of the chord through the ball ``|P_{U perp} x| <= 1`` against production's line measure is 4 pi times the ball's
    measure per unit of U. 2e-3 (the quasi-Monte Carlo rows; the Gauss-Legendre rows read 1e-7 `[M]`).
    """
    assert len(_ADMITTED) == 11, [ln.by.name for ln in _ADMITTED]
    assert abs(_cauchy_ratio(lines) - 1.0) <= 2e-3


@pytest.mark.foundation
def test_g6a_the_cauchy_reading_reddens_when_the_fibre_loses_its_fold(monkeypatch: pytest.MonkeyPatch) -> None:
    """X1 for G6a: with the fibre's fold dropped (the radial fibre's pi taken as pi/2, a line fibre's 2 as 1), the law
    reads 0.5 on the sphere and the 1-D cylinder and stays 1 on the slab (its fibre is a point). In process."""
    original = LineQuotient.beam_density

    def unfolded(self, b, d):
        f = self.fibre
        fold = 0.5 if (f.exponent == 2 or f.constant == 2.0) else 1.0
        return fold * f.at(np.asarray(b, dtype=float)) * self.spatial.projected_speed(d)

    monkeypatch.setattr(LineQuotient, "beam_density", unfolded)
    readings = {c.name: _cauchy_ratio(ORIENTED_LINES.quotient(group_of(c, 1))) for _, c in _ROWS}
    monkeypatch.setattr(LineQuotient, "beam_density", original)
    assert abs(readings["SPHERICAL"] - 0.5) <= 2e-3 and abs(readings["CYLINDRICAL"] - 0.5) <= 2e-3
    assert abs(readings["CARTESIAN"] - 1.0) <= 2e-3


@pytest.mark.foundation
def test_g6d_the_verb_successors_on_the_three_rows() -> None:
    """[G6d] The retired ``Chart`` verbs and their successors on the three rows, by hand: ``acts_on_kept_space`` is a
    non-trivial Weyl group, ``kept_columns`` the orbit volume's exponent, ``measure_density`` ``orbit_volume.at``,
    ``line_domain().shape`` the line quotient's direction factor (O3, Dinfh, O2_x). ``directions_at`` has no production
    successor (ruling S1 of U6: the references' ``BodyForms.directions_at``).
    """
    table = {"CARTESIAN": (False, 1, "O2_x"), "CYLINDRICAL": (True, 2, "Dinfh"), "SPHERICAL": (True, 3, "O3")}
    for name, coord in _ROWS:
        q = RealSpace(3).quotient(group_of(coord, 1))
        acts, d, factor = table[name]
        assert (not q.section.weyl.is_trivial) is acts
        assert q.orbit_volume.exponent == d
        np.testing.assert_array_equal(q.orbit_volume.at(np.array([0.5, 1.5])), coord.measure_density(np.array([0.5, 1.5])))
        assert ORIENTED_LINES.quotient(q.by).direction_factor.by.name == factor
