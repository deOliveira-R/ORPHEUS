"""Production's derived answers held against the references' own closed forms.

The closed references read a table of their own, :class:`~orpheus.derivations.common.body_forms.BodyForms`; production
derives the same answers from the orbit spaces of the body's group: the density of the line quotient's fibre over a
direction (``ORIENTED_LINES.quotient(by).over(Omega)``), the speed the group answers (``Realization.projected_speed``),
the orbit volume and the section's walls.  This file holds the two sides to each other on the three coordinate words,
bit for bit where both spell the same float operations and within a stated ulp bound where they do not.

**What the two sides share at run time (X4).** These agreements are not independent evidence for the parts both read:

- :class:`~orpheus.geometry.coord.MeasureCoordinate` (``T = c^d``) and its derivative: ``BodyForms.measure_density``
  is the chart's constant times that derivative, while production's ``OrbitVolume.at`` is the closed-form area and does not read it
  (the two are one quantity in two roundings: bitwise on the slab and the cylinder, within 2 ulp on the sphere);
- :class:`~orpheus.geometry.line.Line`: both sides return their representative lines as one;
- the chord, :meth:`~orpheus.geometry.chord.ConcentricPartition.chord`: the references' line kernels and production's
  collision-probability solver both read it (not read here; named because a Cauchy or chord gate on either side does).

Everything else is spelled twice: the beam density (production: the plane's orbit volume at the impact parameter times
``|P_{U perp} Omega|`` asked of the group; the references: ``S_{d-2} b^{d-2}`` times ``|P Omega|`` by word), the projected
speed (production: summed over the columns transverse to the translations; the references: by word), and the radial
flag (production: a folded section; the references: by word).  The references' line box and production's fibre are
not compared coordinate for coordinate: production has no line chart, and the line measure is compared as a measure.
"""
from __future__ import annotations

import numpy as np
import pytest

from orpheus.derivations.common.body_forms import BodyForms
from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.manifold import ORIENTED_LINES, RealSpace
from orpheus.geometry.spatial_group import group_of

_WORDS = (CoordSystem.CARTESIAN, CoordSystem.CYLINDRICAL, CoordSystem.SPHERICAL)


def _directions(seed: int, n: int = 4001) -> np.ndarray:
    omega = np.random.default_rng(seed).normal(size=(n, 3))
    omega[0] = (0.0, 1e-6, float(np.sqrt(1.0 - 1e-12)))         # the near-axial conditioning row
    omega[1] = (0.0, 0.0, 1.0)                                   # along the cylinder's axis
    return omega / np.linalg.norm(omega, axis=1)[:, None]


@pytest.mark.foundation
@pytest.mark.parametrize("coord", _WORDS, ids=[c.name.lower() for c in _WORDS])
def test_the_projected_speed_is_the_references(coord: CoordSystem) -> None:
    """The speed the group answers equals the references' bit for bit on 4001 directions (the near-axial row and the
    axial direction included). First red (in process): the projected speed as ``sqrt(1 - Omega_z^2)``."""
    omega = _directions(11)
    np.testing.assert_array_equal(group_of(coord, 1).projected_speed(omega), BodyForms(coord).projected_speed(omega))


#: [M] 2026-12-16: the largest relative departure is 1 ulp (the sphere's ``pi * 2b`` against ``2 pi * b``); 4 ulp is the
#: bound, so a product taken in another order still passes and a missing factor does not.
_BEAM_ULPS = 4


@pytest.mark.foundation
@pytest.mark.parametrize("coord", _WORDS, ids=[c.name.lower() for c in _WORDS])
def test_the_line_measure_is_the_references(coord: CoordSystem) -> None:
    """The density of the fibre over each of the first 64 of the directions, at 33 impact parameters in [0, 3], equals
    the references' beam density within ``_BEAM_ULPS`` ulp. Where the direction lies in the span of the translations
    (by hand: the slab's directions with ``Omega_x = 0``, the cylinder's with ``Omega_x = Omega_y = 0``) production
    refuses by name and the references read 0; the count of those directions is the test's. First reds (in process):
    the fibre's orbit volume without its fold (the sphere's ``pi`` as ``pi / 2``); the speed dropped."""
    forms, lines = BodyForms(coord), ORIENTED_LINES.quotient(group_of(coord, 1))
    b = np.random.default_rng(12).uniform(0.0, 3.0, 33)
    transverse = {CoordSystem.CARTESIAN: [0], CoordSystem.CYLINDRICAL: [0, 1], CoordSystem.SPHERICAL: [0, 1, 2]}[coord]
    directions = _directions(11)[:64]
    in_span = int(np.sum(np.all(directions[:, transverse] == 0.0, axis=-1)))
    singular = 0
    for omega in directions:
        reference = forms.beam_density(b, np.broadcast_to(omega, (len(b), 3)))
        try:
            fibre = lines.over(omega)
        except ValueError as refusal:
            assert "a translation along each line fixes it" in str(refusal)
            np.testing.assert_array_equal(reference, 0.0)
            singular += 1
            continue
        coordinates = b[:, None] if fibre.plane.section.dimension else np.zeros((len(b), 0))
        np.testing.assert_allclose(fibre.density(coordinates), reference, rtol=_BEAM_ULPS * np.finfo(float).eps, atol=0)
    assert singular == in_span and (in_span > 0) is (coord is not CoordSystem.SPHERICAL)


@pytest.mark.foundation
@pytest.mark.parametrize("coord", _WORDS, ids=[c.name.lower() for c in _WORDS])
def test_the_orbit_space_is_the_references_body(coord: CoordSystem) -> None:
    """The orbit space's volume density, its exponent and its radial flag are the references' (the density bit for
    bit on the slab and the cylinder, within 2 ulp on the sphere: the references spell c*T'(r), production the closed-form area); the references' strata are where production's section has a
    chamber wall (0 on a radial body, none on the slab). First red (pass 2, in process): the references' slab marked
    radial."""
    forms = BodyForms(coord)
    quotient = RealSpace(3).quotient(group_of(coord, 1))
    c = np.random.default_rng(13).uniform(0.0, 3.0, 4001)
    # production's `at` is the closed-form area (S_(p-1)/2 |W| r**(p-1)); the references' `measure_density` is c*T'(r) from the chart's own
    # constant and exponent (two rounded factors): bitwise on the slab and the cylinder, within 2 ulp on the sphere (1861 of 4001 draws differ)
    if coord is CoordSystem.SPHERICAL:
        np.testing.assert_allclose(quotient.orbit_volume.at(c), forms.measure_density(c), rtol=2 * np.finfo(float).eps, atol=0)
        assert np.any(quotient.orbit_volume.at(c) != forms.measure_density(c)), "control: the two bodies are two roundings, not one body"
    else:
        np.testing.assert_array_equal(quotient.orbit_volume.at(c), forms.measure_density(c))
    radial = quotient.section.is_folded
    assert radial is forms.radial
    assert forms.strata == ((0.0,) if radial else ())
