r"""The A|B|A cross-check problem is posed once, and the SN fixtures pose that problem (#405 P2 step 7b.2, gate R7b2.1).

:mod:`._aba_reference` defines the A|B|A specification. The cross-check's SN
fixtures spell the same body in two places (the snapshot generator's
``_sphere_3region``/``_cylinder_3region``, and since the review round of
7b.2.3 the standoff and unified files read ``aba_uniform_width_mesh`` and
``aba_materials`` here) and its materials in two ways (``get_mixture`` with a
P1 moment dropped at ``scattering_order=0``, and the isotropic rebuilds).
Nothing asserted that they pose one problem (X4); these rows do: the
geometry's breakpoints, region materials and outer role, and the isotropic
transport data (σ_t, the P0 transfer matrix, νΣ_f, χ, bit for bit).

First red on ``65b0de93``: the helper ``_aba_reference`` did not exist (this
change writes it). Declared finding the rows pin: ``get_mixture("A"|"B",
"2g")`` carries a P1 moment the cross-check never solves (both sides are
isotropic), so the specification's materials are the P0 rebuilds.
"""
from __future__ import annotations

from tests._harness.faces import roles_in_face_order
import numpy as np
import pytest

from orpheus.data.macro_xs.synthetic import get_mixture
from orpheus.geometry import CoordSystem
from orpheus.geometry.domain import coordinate_word
from orpheus.geometry.face import Face
from tests.gates.sn.verification.analytical._aba_reference import (
    ABA_MATERIAL_IDS,
    ABA_RADII,
    aba_specification,
    aba_uniform_width_mesh,
)

pytestmark = pytest.mark.foundation

_COORDS = (CoordSystem.SPHERICAL, CoordSystem.CYLINDRICAL)


def _transport_data(mixture):
    return (np.asarray(mixture.SigT), mixture.SigS[0].toarray(), np.asarray(mixture.SigP), np.asarray(mixture.chi))


@pytest.mark.parametrize("coord", _COORDS, ids=lambda c: c.name.lower())
def test_r7b2_1_the_specification(coord) -> None:
    spec = aba_specification(coord)
    assert spec.geometry.one_axis_factor().breakpoints == (0.0, *ABA_RADII)
    assert tuple(spec.geometry.materials) == ABA_MATERIAL_IDS
    assert roles_in_face_order(spec.geometry) == (0,)  # a curved face: a tag, bound to WallCondition.specular(1.0) (the meaning change, Appendix B)
    assert spec.n_groups == 2 and spec.n_regions == 3
    assert all(len(m.SigS) == 1 for m in spec.materials.values()), "the specification's materials are isotropic"
    assert aba_specification(coord) is spec  # one definition, built once


def test_r7b2_1_the_library_mixtures_carry_a_p1_moment_the_problem_drops() -> None:
    """Activation of the isotropic rebuild: the library's moderator carries a P1 moment (mean cosine 0.6), so a
    specification built from ``get_mixture`` would pose another problem."""
    assert len(get_mixture("B", "2g").SigS) == 2 and np.any(get_mixture("B", "2g").SigS[1].toarray() != 0.0)


@pytest.mark.parametrize("coord", _COORDS, ids=lambda c: c.name.lower())
def test_r7b2_1_the_snapshot_fixtures_mesh_the_specifications_body(coord) -> None:
    from tests.gates.sn.regression import _generate_snapshots as generator

    config = (generator._sphere_3region("2g", 40) if coord is CoordSystem.SPHERICAL
              else generator._cylinder_3region("2g", 40, "folded_4x8"))
    mesh, spec = config["mesh"], aba_specification(coord)
    assert coordinate_word(mesh.domain) is coord
    assert set(spec.geometry.one_axis_factor().breakpoints) <= set(float(e) for e in mesh.edges_along(0))
    assert mesh.domain.materials == tuple(spec.geometry.materials)
    assert mesh.domain.roles[Face(0, +1)] == 0
    for mid, mixture in config["materials"].items():
        for a, b in zip(_transport_data(mixture), _transport_data(spec.materials[mid])):
            np.testing.assert_array_equal(a, b)


@pytest.mark.parametrize("coord", _COORDS, ids=lambda c: c.name.lower())
def test_r7b2_1_the_uniform_width_mesh(coord) -> None:
    """``aba_uniform_width_mesh``, the standoff and unified rows' body since the review round of 7b.2.3 (they had
    two builders and two ``_make_2g_mixture`` rebuilds): 40 cells of one width put 10, 20, 10 in the three regions,
    every breakpoint an edge, the labels the regions, the map the specification's."""
    mesh, spec = aba_uniform_width_mesh(coord, 40), aba_specification(coord)
    assert set(spec.geometry.one_axis_factor().breakpoints) <= set(float(e) for e in mesh.edges_along(0))
    np.testing.assert_array_equal(np.bincount(mesh.region_ids), [10, 20, 10])
    assert mesh.domain.materials == tuple(spec.geometry.materials)
    widths = np.diff(np.asarray(mesh.edges_along(0)))
    assert float(np.max(np.abs(widths - 0.05))) <= 4 * np.spacing(2.0)
