r"""The invariants a value of the orbit space states at construction: an :class:`~orpheus.geometry.orbit_volume.OrbitVolume`
cannot be built with a Weyl order that is not a positive integer, a rank that is not a dimension or an exponent that
is no power of the measure coordinate, and an :class:`~orpheus.geometry.manifold.InvariantPresentation` cannot be built
with generators that are not a tuple.  Each refusal is an unconditional ``raise``, so it reads the same under ``python -O``
and under the plain interpreter.
"""

from __future__ import annotations

import numpy as np
import pytest

from orpheus.geometry.manifold import InvariantPresentation
from orpheus.geometry.orbit_volume import OrbitVolume

pytestmark = pytest.mark.foundation


def test_a_legal_orbit_volume_is_built() -> None:
    """The positive control of the refusals below: the half-space density :math:`2\\pi r^2` (a Weyl group of one element) is a legal value."""
    v = OrbitVolume(3, 1, 0)
    assert (v.exponent, v.weyl_order, v.translation_rank) == (3, 1, 0)


@pytest.mark.parametrize("exponent, order, constant", [(1, 1, 1.0), (1, 4, 4.0), (2, 2, np.pi), (3, 2, 4.0 * np.pi / 3.0)])
def test_the_constant_is_the_unit_ball_times_half_the_weyl_order(exponent: int, order: int, constant: float) -> None:
    """The closed forms by hand: :math:`|W|` points, :math:`\\pi r^2` and :math:`4\\pi r^3/3` on their half lines."""
    assert OrbitVolume(exponent, order, 0).constant == pytest.approx(constant, rel=4e-16)


@pytest.mark.parametrize(
    "arguments",
    [(2, 0, 0), (2, -1, 0), (2, 1.5, 0), (2, 2.0, 0), (2, True, 0), (2, "2", 0)],
)
def test_the_weyl_order_is_a_positive_integer(arguments: tuple) -> None:
    with pytest.raises(ValueError, match="positive integer"):
        OrbitVolume(*arguments)


@pytest.mark.parametrize("arguments", [(2, 1, -1), (2, 1, True), (2, 1, 1.5)])
def test_the_translation_rank_is_a_dimension(arguments: tuple) -> None:
    with pytest.raises(ValueError, match="translation rank"):
        OrbitVolume(*arguments)


@pytest.mark.parametrize("exponent", [0, 4, -1])
def test_the_exponent_is_a_power_of_the_measure_coordinate(exponent: int) -> None:
    with pytest.raises(ValueError, match="exponent"):
        OrbitVolume(exponent, 1, 0)


def test_the_generators_of_a_presentation_are_a_tuple() -> None:
    InvariantPresentation(generators=(), syzygy=(), gram=None, det_gram=None, singular_stratum=None)
    with pytest.raises(TypeError, match="generators"):
        InvariantPresentation(generators=[1], syzygy=(), gram=None, det_gram=None, singular_stratum=None)
    with pytest.raises(TypeError, match="syzygy"):
        InvariantPresentation(generators=(), syzygy=[1], gram=None, det_gram=None, singular_stratum=None)
