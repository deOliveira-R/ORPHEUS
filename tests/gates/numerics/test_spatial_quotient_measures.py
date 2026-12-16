r"""The measure layer's readings of the orbit spaces of U3b (G3e, and the ``pushforward_reference`` legs of G3k): they live
here because they import ``orpheus.numerics``, which the geometry gates may not (``tests/gates/test_test_layers.py``)."""

from __future__ import annotations

import pytest

from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.manifold import SPHERE, Quotient, RealSpace
from orpheus.geometry.spatial_group import group_of
from orpheus.geometry.symmetry import Realization
from orpheus.numerics.generating_measure import pushforward_reference
from orpheus.values.content import encode_exact


def test_G3e_a_folded_rule_encodes() -> None:
    from orpheus.numerics.quadrature import Quadrature

    rule = Quadrature.product(4, 8)
    encode_exact(rule.index_set)  # the control: an unfolded rule encodes
    folded = rule.quotient(Realization.mirror("y"))
    assert isinstance(folded.index_set.support, Quotient)
    encode_exact(folded.index_set)


def test_G3k_pushforward_reference_answers_none_on_the_new_sphere_entries() -> None:
    assert pushforward_reference(SPHERE.quotient(Realization.dinfh())) is None
    assert pushforward_reference(SPHERE.quotient(Realization.dnh(1))) is None


@pytest.mark.parametrize("d", [1, 2, 3])
def test_pushforward_reference_is_a_declared_boundary_on_the_flat_base(d: int) -> None:
    """SCOPE-BOUNDARY[pushforward]: the half-line measures are W8a's; the arm answers None, never the catch-all raise."""
    assert pushforward_reference(RealSpace(3).quotient(group_of(CoordSystem.CARTESIAN, d))) is None
