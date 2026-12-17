"""Gates for the references' own closed forms of a concentric body, :class:`orpheus.derivations.common.body_forms.BodyForms`.

W6 U6 (ruling S1 of the orchestrator's U6 rulings, 2026-12-16): ``Chart`` retired from production, and the closed
references kept the closed forms they read in a table of their own, on numpy, with no group object, written from the
retired ``Chart`` and trimmed to what a reference reads. This file holds the table to two things:

- its rows by hand, per coordinate word (the kept columns, the radial flag, the singular strata, the volume density,
  the projected speed and the beam density): the rows of the retired ``tests/gates/geometry/test_chart.py`` that read
  these members, every expected value unchanged;
- the retired ``Chart``'s own readings, as recorded VALUES at 16 points per row compared within 4 ulp of
  ``max(1, |value|)``, and exactly where no libm is involved (the axes, the flags, the bounds, the scalar density): the
  line box (``CHART_LINES``) and the direction box at ten points (``DIRECTION_DOMAIN``), captured on the tree of
  e84034549 (the last commit with the ``Chart``) by ``scratch/ontology/w6/open/U6/pass4/probes/capture_s55.py`` into
  ``tests/gates/geometry/_tables/chart_lines.py``. Until ruling S55 the arrays were sha256 digests of their float64
  bytes, which pin one platform's ``sin`` and ``cos``: three rows were red on Linux. The stabiliser the
  capture also recorded is not read: no reference reads it.

The direction box's and the line box's laws are ``test_body_forms_directions.py`` and ``test_body_forms_lines.py``;
the agreement with production's derived answers is ``test_body_forms_agree.py``.
"""
from __future__ import annotations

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


# ── the retired Chart's readings, as recorded values ────────────────────────────────────────────────────────────────

_ULPS = 4
_RECORDED = 16  # the points per row the capture recorded: the box's two corners, then the sample's next 14


def _recorded(rows) -> np.ndarray:
    """A recorded reading, read back from its rows of hex floats."""
    return np.array([[float.fromhex(v) for v in row] for row in rows])


def _assert_reads(got, rows, what: str) -> None:
    """``got`` at the recorded points equals the record within ``_ULPS`` ulp of ``max(1, |value|)``: a value through
    ``sin`` or ``cos`` is libm's, which differs between platforms by an ulp, so its bytes are not pinned."""
    want = _recorded(rows)
    got = np.asarray(got, dtype=float)[:_RECORDED].reshape(want.shape)
    np.testing.assert_allclose(got, want, rtol=0.0, atol=0.0 + _ULPS * _EPS * float(np.maximum(1.0, np.abs(want)).max()),
                               err_msg=what)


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
def test_the_line_box_reads_the_retired_chart(name: str) -> None:
    """[S1] The axes exactly; the representative lines' feet and directions (sampled in the capture's bounds), the
    density, the beam density and the projected speed equal the retired ``Chart(coord).line_domain()`` /
    ``Chart.beam_density`` / ``Chart.projected_speed`` at the 16 recorded points within 4 ulp."""
    forms, record = BodyForms(CoordSystem[name]), CHART_LINES[name]
    box = forms.line_box
    assert box.axes == record["axes"]
    q = _points(0, _unhex(record["bounds"]))
    lines = box.lines(q)
    _assert_reads(lines.foot, record["foot"], "foot")
    _assert_reads(lines.direction, record["direction"], "direction")
    _assert_reads(box.density(q)[:, None], record["density"], "density")
    b = np.random.default_rng(1).uniform(0.0, 3.0, 2001)
    omega = np.random.default_rng(2).normal(size=(2001, 3))
    omega /= np.linalg.norm(omega, axis=1)[:, None]
    _assert_reads(forms.beam_density(b, omega)[:, None], record["beam_density"], "beam density")
    _assert_reads(forms.projected_speed(omega)[:, None], record["projected_speed"], "projected speed")


@pytest.mark.foundation
@pytest.mark.parametrize("key", sorted(DIRECTION_DOMAIN), ids=[k.lower().replace(":", "_") for k in sorted(DIRECTION_DOMAIN)])
def test_the_direction_box_reads_the_retired_chart(key: str) -> None:
    """[S1] At each of the capture's ten points, the stratum flag, the axes, the bounds and the density exactly, and
    the representative directions at the 16 recorded points within 4 ulp, equal the retired
    ``Chart(coord).directions_at(c)``."""
    name, c = key.split(":")
    box = BodyForms(CoordSystem[name]).directions_at(float(c))
    record = DIRECTION_DOMAIN[key]
    assert box.on_stratum is record["on_stratum"]
    assert box.axes == record["axes"]
    assert _hexbounds(box.bounds) == record["bounds"]
    assert float(box.density).hex() == record["density"]
    _assert_reads(box.direction(_points(0, box.bounds)), record["direction"], "direction")


@pytest.mark.foundation
def test_the_recorded_reading_refuses_a_value_moved_past_its_tolerance() -> None:
    """X1 for the two recorded rows: the sphere's line density read as recorded passes, and one value moved by twice
    the tolerance (8 ulp of ``max(1, |value|)``) is refused."""
    box = _SPH.line_box
    density = box.density(_points(0, _unhex(CHART_LINES["SPHERICAL"]["bounds"])))[:, None]
    _assert_reads(density, CHART_LINES["SPHERICAL"]["density"], "density")
    scale = float(np.maximum(1.0, np.abs(density[:_RECORDED])).max())
    density[5] += 2 * _ULPS * _EPS * scale
    with pytest.raises(AssertionError):
        _assert_reads(density, CHART_LINES["SPHERICAL"]["density"], "density")
