r"""The measure layer's readings of the orbit spaces of U3b (G3e, and the ``pushforward_reference`` legs of G3k): they live
here because they import ``orpheus.numerics``, which the geometry gates may not (``tests/gates/test_test_layers.py``)."""

from __future__ import annotations

import numpy as np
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


def test_pushforward_reference_answers_on_every_sphere_entry_the_law_admits() -> None:
    """On the 15 sphere entries: ``LEGENDRE`` on S^2/O(2)_a (Archimedes: the axial cosine is uniform), ``None`` on every
    other (a weighted disk, a half or quarter disk, [0, 1], the point, the base itself), never the catch-all refusal."""
    from orpheus.numerics.generating_measure import LEGENDRE
    from tests.gates.geometry._orbit_population import sphere_hand_count

    answers = {name: pushforward_reference(SPHERE.quotient(g)) for name, g in sphere_hand_count().items()}
    assert {n for n, a in answers.items() if a is LEGENDRE} == {"O2_x", "O2_y", "O2_z"}
    assert all(a is None for n, a in answers.items() if not n.startswith("O2_")), answers


@pytest.mark.parametrize("name", ["S^2/O2_x", "sigma_x"])
def test_the_unfolded_support_reads_a_one_dimensional_array_as_one_coordinate_points(name: str) -> None:
    """The candidate set of a measure reads an array ``(n,)`` as ``n`` points of one coordinate, the rule of every verb
    that reads a set of points (``test_quotient_carry.py`` holds the orbit space's own verbs to it): on an orbit space with
    a one-column chart ``(3,)`` answers what ``(3, 1)`` answers, and where one coordinate is neither the base's width nor
    the chart's (``R^3/sigma_x``, three chart columns) both are refused, the array never read as one point of R^3.
    Mutation: ``Quotient._point_set`` reading ``(d,)`` as one point of the base reddens both rows."""
    from orpheus.numerics.measure import _unfolded_points

    q = {
        "S^2/O2_x": SPHERE.quotient(Realization.o2("x")),
        "sigma_x": RealSpace(3).quotient(Realization.mirror("x")),
    }[name]
    points = np.array([0.3, 0.5, 0.9])
    if name == "S^2/O2_x":
        column = _unfolded_points(q, points[:, None])
        assert column.shape[0] >= 3
        np.testing.assert_array_equal(_unfolded_points(q, points), column)
        return
    for array in (points, points[:, None]):
        with pytest.raises(ValueError):
            _unfolded_points(q, array)
