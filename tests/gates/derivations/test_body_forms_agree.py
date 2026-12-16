"""Production's derived answers held against the references' own closed forms (W6 U6, ruling S1).

Since U6 the closed references read a table of their own, :class:`~orpheus.derivations.common.body_forms.BodyForms`,
written from the retired ``Chart`` on numpy with no group object; production derives the same answers from the
orbit space: the line quotient ``ORIENTED_LINES.quotient(by)`` (its chart, its fibre's orbit volume, its density), the
orbit space's projected speed and orbit volume, and the Weyl group of its section. This file holds the two sides
to each other on the three coordinate words, bit for bit where both sides spell the same float operations, and states
what they share.

**What the two sides share (X4).** These agreements are not independent evidence for the parts both sides read:

- :class:`~orpheus.geometry.coord.MeasureCoordinate` (``T = c^d``) and its derivative: ``BodyForms.measure_density``
  reads it through ``CoordSystem.measure_density``, production's ``OrbitVolume.at`` reads it directly;
- :class:`~orpheus.geometry.line.Line` (``Line.through``, the Plücker pair): both sides return their representative
  lines as one, so a defect of the representation is common to both;
- :func:`~orpheus.geometry.chord.half_chord`, the chord kernel both the references' kernels and production's chord
  read (not read here; named because a Cauchy or chord gate on either side reads it).

Everything else is spelled twice: the line chart's three entries (production's ``_sphere_lines``, ``_cylinder_lines``,
``_slab_lines`` against ``LineBox.lines``), the direction densities (``4 pi``, ``4 pi sin theta``, ``2 pi``), the beam
density (production: the fibre's orbit volume times ``|P_{U perp} Omega|``; the references: ``S_{d-2} b^{d-2}``
times ``|P Omega|`` by word), the projected speed (production: summed over the columns outside the translations; the
references: by word), and the radial flag (production: a non-trivial Weyl group of the section; the references: by
word).
"""
from __future__ import annotations

import numpy as np
import pytest

from orpheus.derivations.common.body_forms import BodyForms
from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.manifold import ORIENTED_LINES, RealSpace
from orpheus.geometry.spatial_group import group_of

_WORDS = (CoordSystem.CARTESIAN, CoordSystem.CYLINDRICAL, CoordSystem.SPHERICAL)


def _sample(bounds, seed: int, n: int = 4001) -> np.ndarray:
    lo = np.array([b[0] for b in bounds], dtype=float)
    hi = np.array([min(b[1], 3.0) for b in bounds], dtype=float)
    q = lo + (hi - lo) * np.random.default_rng(seed).uniform(size=(n, len(bounds)))
    q[0], q[1] = lo, hi
    return q


def _directions(seed: int, n: int = 4001) -> np.ndarray:
    omega = np.random.default_rng(seed).normal(size=(n, 3))
    omega[0] = (0.0, 1e-6, float(np.sqrt(1.0 - 1e-12)))         # the near-axial conditioning row
    omega[1] = (0.0, 0.0, 1.0)                                   # along the cylinder's axis
    return omega / np.linalg.norm(omega, axis=1)[:, None]


@pytest.mark.foundation
@pytest.mark.parametrize("coord", _WORDS, ids=[c.name.lower() for c in _WORDS])
def test_the_line_quotient_is_the_references_line_box(coord: CoordSystem) -> None:
    """Axes, bounds, the representative lines (feet and directions) and the density of the line quotient equal the
    references' line box bit for bit on 4001 points per word, both corners included. First reds (pass 2, in process):
    production's cylinder direction density without its ``sin theta``; the references' sphere density with ``2 pi``."""
    lines, box = ORIENTED_LINES.quotient(group_of(coord, 1)), BodyForms(coord).line_box
    assert lines.axes == box.axes
    assert lines.bounds == box.bounds
    q = _sample(lines.bounds, 7)
    production, reference = lines.lines(q), box.lines(q)
    np.testing.assert_array_equal(production.foot, reference.foot)
    np.testing.assert_array_equal(production.direction, reference.direction)
    np.testing.assert_array_equal(lines.density(q), box.density(q))


@pytest.mark.foundation
@pytest.mark.parametrize("coord", _WORDS, ids=[c.name.lower() for c in _WORDS])
def test_the_beam_density_and_projected_speed_are_the_references(coord: CoordSystem) -> None:
    """The line quotient's beam density and the orbit space's projected speed equal the references' bit for bit, on
    4001 directions (the near-axial row and the axial direction included) and impact parameters in [0, 3]. First reds
    (pass 2, in process): production's fibre without its fold (the sphere's ``pi`` as ``pi / 2``); the projected
    speed as ``sqrt(1 - Omega_z^2)``."""
    forms = BodyForms(coord)
    lines = ORIENTED_LINES.quotient(group_of(coord, 1))
    omega = _directions(11)
    b = np.random.default_rng(12).uniform(0.0, 3.0, len(omega))
    np.testing.assert_array_equal(lines.spatial.projected_speed(omega), forms.projected_speed(omega))
    np.testing.assert_array_equal(lines.beam_density(b, omega), forms.beam_density(b, omega))


@pytest.mark.foundation
@pytest.mark.parametrize("coord", _WORDS, ids=[c.name.lower() for c in _WORDS])
def test_the_orbit_space_is_the_references_body(coord: CoordSystem) -> None:
    """The orbit space's volume density, its exponent and its radial flag are the references' (the density bit for
    bit: both read ``MeasureCoordinate``, the shared part); the references' strata are where production's section has a
    chamber wall (0 on a radial body, none on the slab). First red (pass 2, in process): the references' slab marked
    radial."""
    forms = BodyForms(coord)
    quotient = RealSpace(3).quotient(group_of(coord, 1))
    c = np.random.default_rng(13).uniform(0.0, 3.0, 4001)
    np.testing.assert_array_equal(quotient.orbit_volume.at(c), forms.measure_density(c))
    assert quotient.orbit_volume.exponent == forms.kept_columns
    radial = not quotient.section.weyl.is_trivial
    assert radial is forms.radial
    assert forms.strata == ((0.0,) if radial else ())
