"""Gates for the references' own closed forms of a concentric body, :class:`orpheus.derivations.common.body_forms.BodyForms`.

W6 U6 (ruling S1 of the orchestrator's U6 rulings, 2026-12-16): ``Chart`` retired from production, and the closed
references kept the closed forms they read in a table of their own, on numpy, with no group object, written from the
retired ``Chart`` and trimmed to what a reference reads. This file holds the table to two things:

- its rows by hand, per coordinate word (the kept columns, the radial flag, the singular strata, the volume density,
  the projected speed and the beam density): the rows of the retired ``tests/gates/geometry/test_chart.py`` that read
  these members, every expected value unchanged;
- the retired ``Chart``'s own readings, bit for bit (sha256 of float64 bytes), on the points the capture used: the line
  box (``CHART_LINES``) and the direction box at ten points (``DIRECTION_DOMAIN``), both recorded on the base tree by
  ``scratch/ontology/w6/open/U6/tables/capture_u6.py`` into ``tests/gates/geometry/_tables/chart_lines.py``. The
  stabiliser and the impact parameter the capture also recorded are not read: no reference reads either member, so
  the table does not carry them.

The direction box's and the line box's laws are ``test_body_forms_directions.py`` and ``test_body_forms_lines.py``;
the agreement with production's derived answers is ``test_body_forms_agree.py``.
"""
from __future__ import annotations

import hashlib

import mpmath as mp
import numpy as np
import pytest

from orpheus.derivations.common.body_forms import BodyForms
from orpheus.geometry.coord import CoordSystem
from tests.gates.geometry._tables.chart_lines import CHART_LINES, DIRECTION_DOMAIN

_EPS = float(np.finfo(float).eps)
_SLAB, _CYL, _SPH = (BodyForms(c) for c in (CoordSystem.CARTESIAN, CoordSystem.CYLINDRICAL, CoordSystem.SPHERICAL))


@pytest.mark.foundation
def test_the_body_forms_of_each_word() -> None:
    """The radial flag, the singular strata and the stratum predicate (``on_stratum``, the one spelling both readers
    take) per word, by hand; the volume density ``1, 2 pi c, 4 pi c^2`` (the kept columns ``d`` through ``T = c^d``).

    Slab: ``d = 1``, its group fixes the kept space, so its coordinate is signed and it has no stratum. Cylinder:
    ``d = 2``; sphere: ``d = 3``; both act on the kept space as ``O(d)`` and have one stratum, the axis or the centre,
    at 0. First reds: the slab marked radial (its coordinate becomes ``|x_0|``); a stratum on the slab.
    """
    rows = ((_SLAB, False, ()), (_CYL, True, (0.0,)), (_SPH, True, (0.0,)))
    for forms, radial, strata in rows:
        assert forms.radial is radial
        assert forms.strata == strata
        np.testing.assert_array_equal(forms.on_stratum(np.array([0.0, 0.5, -0.0])), [radial, False, radial])
    c = np.array([0.0, 0.5, 1.5])
    np.testing.assert_array_equal(_SLAB.measure_density(c), np.ones(3))
    np.testing.assert_allclose(_CYL.measure_density(c), 2 * np.pi * c, rtol=2 * _EPS, atol=0)
    np.testing.assert_allclose(_SPH.measure_density(c), 4 * np.pi * c ** 2, rtol=2 * _EPS, atol=0)


@pytest.mark.l0
@pytest.mark.verifies("geometry-cylinder-axial-factor")
def test_the_projected_speed_is_summed_from_components() -> None:
    """``|P Omega|``: ``|Omega_x|`` (slab), ``sqrt(Omega_x^2 + Omega_y^2)`` (cylinder), 1 (sphere).

    Reference: mpmath at 50 dps on the stored float components. The near-axial direction
    ``(0, 1e-6, sqrt(1 - 1e-12))`` is the conditioning row: the sum of squares is within 2 ulp, while
    ``sqrt(1 - Omega_z^2)`` errs by ``[M]`` 8.9e-5 relative (spec §2 regime 5).
    First red: ``1 - Omega_z^2`` (the same mathematics, a different float spelling).
    """
    mp.mp.dps = 50
    rows = np.array([
        [0.0, 0.6, 0.8], [0.28, 0.0, -0.96], [0.0, 1.0, 0.0], [0.0, 0.8, -0.6],
        [0.0, 1e-6, float(np.sqrt(1.0 - 1e-12))],
    ])
    speed = _CYL.projected_speed(rows)
    for omega, got in zip(rows, speed):
        exact = mp.sqrt(mp.mpf(omega[0]) ** 2 + mp.mpf(omega[1]) ** 2)
        assert abs(mp.mpf(got) - exact) <= 2 * mp.mpf(np.spacing(float(exact)))
    np.testing.assert_array_equal(_SLAB.projected_speed(rows), np.abs(rows[:, 0]))
    np.testing.assert_array_equal(_SPH.projected_speed(rows), np.ones(len(rows)))


@pytest.mark.l0
@pytest.mark.verifies("geometry-measure-on-lines")
def test_the_beam_density_of_each_word() -> None:
    """The parallel-beam density over ``b >= 0``: ``2 pi b`` (sphere), ``2 |P Omega|`` (cylinder, the lines at
    ``+-b``), ``|Omega_x|`` (slab). Hand values at ``b = 0.7`` and ``Omega = (0.28, 0.0, -0.96)``: sphere ``1.4 pi``;
    cylinder 0.56; slab 0.28, independent of ``b``. First reds: the cylinder's density without ``|P Omega|``; without
    the ``2`` of the two lines at ``+-b``.
    """
    omega = np.array([0.28, 0.0, -0.96])
    b = np.array([0.0, 0.7, 1.9])
    np.testing.assert_allclose(_SPH.beam_density(b, omega), 2 * np.pi * b, rtol=2 * _EPS, atol=0)
    np.testing.assert_array_equal(_CYL.beam_density(b, omega), np.full(3, 0.56))
    np.testing.assert_array_equal(_SLAB.beam_density(b, omega), np.full(3, 0.28))


# ── the retired Chart's readings, bit for bit ───────────────────────────────────────────────────────────────────────


def _digest(a) -> str:
    """sha256 of the float64 bytes, the encoding the capture recorded the retired ``Chart`` with."""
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


def _unhex(bounds) -> tuple:
    """The capture's bounds, read back from their hexadecimal spelling (the line box keeps no bounds of its own)."""
    return tuple((float.fromhex(a), float.fromhex(b)) for a, b in bounds)


@pytest.mark.foundation
@pytest.mark.parametrize("name", sorted(CHART_LINES), ids=[n.lower() for n in sorted(CHART_LINES)])
def test_the_line_box_reads_the_retired_chart_bitwise(name: str) -> None:
    """[S1] Axes, the representative lines' feet and directions (sampled in the capture's bounds), the density, the beam density and the projected
    speed equal the retired ``Chart(coord).line_domain()`` / ``Chart.beam_density`` / ``Chart.projected_speed`` bit for
    bit. First red `[M]` 2026-12-16 (pass 2): one ulp moved in the sphere's line density misses its digest."""
    forms, record = BodyForms(CoordSystem[name]), CHART_LINES[name]
    box = forms.line_box
    assert box.axes == record["axes"]
    q = _points(0, _unhex(record["bounds"]))
    lines = box.lines(q)
    assert _digest(lines.foot) == record["foot"]
    assert _digest(lines.direction) == record["direction"]
    assert _digest(box.density(q)) == record["density"]
    b = np.random.default_rng(1).uniform(0.0, 3.0, 2001)
    omega = np.random.default_rng(2).normal(size=(2001, 3))
    omega /= np.linalg.norm(omega, axis=1)[:, None]
    assert _digest(forms.beam_density(b, omega)) == record["beam_density"]
    assert _digest(forms.projected_speed(omega)) == record["projected_speed"]


@pytest.mark.foundation
@pytest.mark.parametrize("key", sorted(DIRECTION_DOMAIN), ids=[k.lower().replace(":", "_") for k in sorted(DIRECTION_DOMAIN)])
def test_the_direction_box_reads_the_retired_chart_bitwise(key: str) -> None:
    """[S1] At each of the capture's ten points, the stratum flag, the axes, the bounds, the density and the
    representative directions equal the retired ``Chart(coord).directions_at(c)`` bit for bit."""
    name, c = key.split(":")
    box = BodyForms(CoordSystem[name]).directions_at(float(c))
    record = DIRECTION_DOMAIN[key]
    assert box.on_stratum is record["on_stratum"]
    assert box.axes == record["axes"]
    assert _hexbounds(box.bounds) == record["bounds"]
    assert float(box.density).hex() == record["density"]
    assert _digest(box.direction(_points(0, box.bounds))) == record["direction"]


@pytest.mark.foundation
def test_the_digest_reading_moves_with_one_ulp() -> None:
    """X1 for the two bitwise rows: one ulp moved in one reading misses the record."""
    box = _SPH.line_box
    density = box.density(_points(0, _unhex(CHART_LINES["SPHERICAL"]["bounds"])))
    assert _digest(density) == CHART_LINES["SPHERICAL"]["density"]
    density[5] = np.nextafter(density[5], np.inf)
    assert _digest(density) != CHART_LINES["SPHERICAL"]["density"]
