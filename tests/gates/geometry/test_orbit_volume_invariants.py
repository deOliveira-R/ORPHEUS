r"""The invariants a value of the orbit space states at construction: an :class:`~orpheus.geometry.orbit_volume.OrbitVolume`
cannot be built with a constant that is not a finite positive number, a rank that is not a dimension or an exponent that
is no power of the measure coordinate, and an :class:`~orpheus.geometry.manifold.InvariantPresentation` cannot be built
with generators that are not a tuple.  Each refusal is an unconditional ``raise``, so it reads the same under ``python -O``
and under the plain interpreter.
"""

from __future__ import annotations

import pytest

from orpheus.geometry.manifold import InvariantPresentation
from orpheus.geometry.orbit_volume import OrbitVolume, unit_ball_volume

pytestmark = pytest.mark.foundation


def test_a_legal_orbit_volume_is_built() -> None:
    """The positive control of the refusals below: the sphere's volume, :math:`4\\pi r^2`, is a legal value."""
    v = OrbitVolume(3, unit_ball_volume(3) / 2.0, 0)
    assert (v.exponent, v.translation_rank) == (3, 0)


@pytest.mark.parametrize(
    "arguments",
    [(2, 0.0, 0), (2, -1.0, 0), (2, float("nan"), 0), (2, float("inf"), 0), (2, True, 0), (2, "2", 0)],
)
def test_the_constant_is_a_finite_positive_number(arguments: tuple) -> None:
    with pytest.raises(ValueError, match="finite positive number"):
        OrbitVolume(*arguments)


@pytest.mark.parametrize("arguments", [(2, 1.0, -1), (2, 1.0, True), (2, 1.0, 1.5)])
def test_the_translation_rank_is_a_dimension(arguments: tuple) -> None:
    with pytest.raises(ValueError, match="translation rank"):
        OrbitVolume(*arguments)


@pytest.mark.parametrize("exponent", [0, 4, -1])
def test_the_exponent_is_a_power_of_the_measure_coordinate(exponent: int) -> None:
    with pytest.raises(ValueError, match="exponent"):
        OrbitVolume(exponent, 1.0, 0)


def test_the_generators_of_a_presentation_are_a_tuple() -> None:
    InvariantPresentation(generators=(), syzygy=(), gram=None, det_gram=None, singular_stratum=None)
    with pytest.raises(TypeError, match="generators"):
        InvariantPresentation(generators=[1], syzygy=(), gram=None, det_gram=None, singular_stratum=None)
    with pytest.raises(TypeError, match="syzygy"):
        InvariantPresentation(generators=(), syzygy=[1], gram=None, det_gram=None, singular_stratum=None)
