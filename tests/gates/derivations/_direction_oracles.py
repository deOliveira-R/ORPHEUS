"""Test-side oracles of the closed references' direction boxes (W6 U6).

* :func:`tangencies` (was ``DirectionDomain.tangencies``, row 6 of the W0 dead census, then a free function in
  ``tests/gates/geometry/_geometry_oracles.py``): the closed-form break set of a direction box at a level. Since W6 U6 it
  reads the references' own table, :class:`~orpheus.derivations.common.body_forms.DirectionBox`, so it lives in the
  derivations layer of the tests, beside its two readers (``test_body_forms_directions.py`` and
  ``test_characteristic_reading.py``).
"""

from __future__ import annotations

from math import pi
from typing import assert_never

import numpy as np

from orpheus.derivations.common.body_forms import DirectionBox, DirectionShape, _sine


def tangencies(direction_domain: DirectionBox, level: float) -> np.ndarray:
    r"""The values of the first axis where the line through ``direction_domain.point`` is tangent to :math:`c` = ``level``.

    Defined on a radial body (the group acts on the kept space), for
    :math:`0 < \ell \le c`, where :math:`b = \ell` has solutions:
    :math:`\Omega_x = \pm\sqrt{(1 - \ell/c)(1 + \ell/c)}` on the sphere,
    :math:`\alpha = \arcsin(\ell/c)` and :math:`\pi - \arcsin(\ell/c)` on
    the cylinder, one value (the grazing direction) at :math:`\ell = c`.
    Sorted; empty elsewhere, on the slab and on a stratum.
    """
    r, l = direction_domain.orbit_coordinate, float(level)
    if not direction_domain.forms.radial or not 0.0 < l <= r:
        return np.empty(0)
    ratio = l / r
    match direction_domain.shape:
        case DirectionShape.COSINE:
            m = float(_sine(np.asarray(ratio)))
            return np.unique([-m, m])
        case DirectionShape.ANGLE_AXIAL:
            a = float(np.arcsin(ratio))
            return np.unique([a, pi - a])
        case DirectionShape.WHOLE | DirectionShape.AXIAL_COSINE:
            return np.empty(0)
        case unreachable:
            assert_never(unreachable)
