r"""The cell mean of a continuous reference (``ContinuousReferenceSolution.phi_cell_average``) against the closed-form volume mean, and the one point of contact with a mesh
(``tests/gates/_reference_pairing.py``).

The reference is built here with the flux :math:`\phi_g = 1 - b_g r^2`, whose mean over the cell :math:`[a, c]` under the measure :math:`r^p\,dr` is
:math:`1 - b\,m_{p+2}/m_p` with :math:`m_k = (c^{k+1} - a^{k+1})/(k+1)`: the trial is inside the exactness of the 8 Gauss points, so the two agree to round-off (the closed
form loses about :math:`64\,\varepsilon` in a thin outer cell at 16 cells). The slab arm is a control of the measure, not a catcher of it: there the plain
:math:`dx` mean is the volume mean; the cylinder and sphere arms see the difference.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from orpheus.derivations.reference_values import continuous_get
from tests._harness import meshes
from tests.gates._reference_pairing import flux_at_centres, flux_cell_average

pytestmark = pytest.mark.foundation

_B = (1.0, 0.5)


def _reference(word: str):
    """``homo_2eg`` re-posed on the geometry word ``word`` with the flux :math:`1 - b_g r^2`."""
    base = continuous_get("homo_2eg")
    return dataclasses.replace(base, problem=dataclasses.replace(base.problem, geometry_type=word), phi=lambda r, g=0: 1.0 - _B[g] * np.asarray(r) ** 2)


@pytest.mark.parametrize("n_cells", [4, 16])
@pytest.mark.parametrize("inner", [0.0, 0.5], ids=["solid", "hollow"])
@pytest.mark.parametrize(("word", "exponent"), [("slab", 0), ("cylinder", 1), ("cylinder-1d", 1), ("sphere", 2), ("sphere-1d", 2)])
@pytest.mark.parametrize("grading", [1.0, 2.0], ids=["uniform", "graded"])
def test_the_cell_mean_is_the_closed_form_volume_mean(word: str, exponent: int, inner: float, n_cells: int, grading: float) -> None:
    """Red at the base: the verb takes a mesh (``AttributeError`` on an array), and its plain-``dx`` body differs from the volume mean on a cylinder and a sphere by 1e-2 to
    1e-1. Mutations: the plain ``dx`` mean; the cylinder's exponent for the sphere; the normalisation by the weight sum dropped; the first cell's width used for every cell (the
    graded arm); ``sphere`` and ``cylinder`` exchanged in the word table (the two long words)."""
    edges = inner + (1.0 - inner) * np.linspace(0.0, 1.0, n_cells + 1) ** grading

    def moment(k: int) -> np.ndarray:
        return np.diff(edges ** (k + 1)) / (k + 1)

    reference = _reference(word)
    for g in (0, 1):
        closed = 1.0 - _B[g] * moment(exponent + 2) / moment(exponent)
        np.testing.assert_allclose(reference.phi_cell_average(edges, g), closed, rtol=1e-13, atol=0.0)


def test_an_unknown_geometry_word_is_refused() -> None:
    """A word of no one-dimensional body is refused by name, never read as a default."""
    with pytest.raises(ValueError, match="cartesian-2d"):
        _reference("cartesian-2d").phi_cell_average(np.linspace(0.0, 1.0, 3))


@pytest.mark.parametrize("read", [flux_cell_average, flux_at_centres], ids=["cell average", "centres"])
def test_the_harness_admits_a_mesh_of_the_references_coordinate_system_only(read) -> None:
    """A sphere mesh against a slab reference and a slab mesh against a sphere reference are refused; a homogeneous reference admits every word. Mutation: the admission
    made to compare nothing."""
    slab, sphere = meshes.homogeneous_slab(1.0, 4), meshes.homogeneous_sphere(1.0, 4)
    for word, wrong in (("slab", sphere), ("sphere-1d", slab)):
        with pytest.raises(ValueError, match="the mesh is"):
            read(_reference(word), wrong)
    for word, right in (("slab", slab), ("sphere-1d", sphere), ("homogeneous", slab), ("homogeneous", sphere)):
        assert read(_reference(word), right).shape == (4,)
