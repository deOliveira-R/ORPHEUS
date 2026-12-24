"""Verify the slab collision probability solver against analytical CP eigenvalues."""

import pytest

from orpheus.derivations import get
from orpheus.geometry import CoordSystem, Domain, MirrorDeck
from orpheus.geometry.face import Face
from orpheus.mesh import CellsByCount
from orpheus.cp.solver import CPParams, solve_cp
from orpheus.transport.boundary_conditions import WallCondition
from tests._harness import meshes

# Every test in this file exercises the slab CP pipeline end-to-end
# against an analytical CPmatrix eigenvalue (see PR-2 derivations).
pytestmark = [pytest.mark.l1, pytest.mark.verifies(
    "collision-rate",
    "e3-def",
    "self-slab",
    "p-inf",
    "dd-slab",
    "dc-slab",
    "second-diff-general",
    "one-group-kinf",
    "matrix-eigenvalue",
    "mg-balance",
    # test_slab_cp_eigenvalue catches ERR-009 (P vs P^T): the heterogeneous
    # eigenvalue diverges if the P^T flux-balance is wrong.
    "p-transpose-flux-balance",
)]


@pytest.mark.catches("ERR-009")
@pytest.mark.parametrize("case_name", [
    "cp_slab_1eg_1rg",
    "cp_slab_1eg_2rg",
    "cp_slab_1eg_4rg",
    "cp_slab_2eg_1rg",
    "cp_slab_2eg_2rg",
    "cp_slab_2eg_4rg",
    "cp_slab_4eg_1rg",
    "cp_slab_4eg_2rg",
    "cp_slab_4eg_4rg",
])
def test_slab_cp_eigenvalue(case_name):
    """Slab CP solver must match the analytical CP eigenvalue."""
    case = get(case_name)
    gp = case.geom_params
    geometry = Domain.from_thicknesses(coord=CoordSystem.CARTESIAN, thicknesses=gp["thicknesses"], mat_ids=gp["mat_ids"], roles={Face(0, -1): MirrorDeck(), Face(0, 1): 0})
    mesh = meshes.mesh_of(geometry, CellsByCount.uniform_width(1))
    result = solve_cp(case.materials, mesh,
                      params=CPParams(
                          keff_tol=1e-7, flux_tol=1e-6),
                      boundary_conditions={0: WallCondition.white()})

    err = abs(result.keff - case.k_inf)
    assert err < 1e-6, (
        f"{case_name}: solver={result.keff:.10f} "
        f"analytical={case.k_inf:.10f} err={err:.2e}"
    )
