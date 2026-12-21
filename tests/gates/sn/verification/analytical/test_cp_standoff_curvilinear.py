"""Curvilinear SN ↔ CP cross-checks (ancillary code-to-code standoff).

Split from the legacy ``tests/gates/sn/test_cylindrical.py`` /
``test_spherical.py`` (SN taxonomy reorg). These are the SN-vs-CP
cross-checks: homogeneous-1G (both must hit the analytical k_inf, so
the white-BC vs reflective-BC gap vanishes) and heterogeneous (~10%
agreement — the white-BC approximation gap). Per ``vv-principles``
this is L4-style code-to-code agreement *backed by* the analytical
k_inf at the homogeneous limit; the heterogeneous leg is a benchmark
band, not a verification target.

The cylindrical legs are below; the spherical leg is appended by the
test_spherical split (phase 4).
"""

import numpy as np
import pytest

from orpheus.data.macro_xs.synthetic import get_mixture
from orpheus.geometry import CoordSystem
from orpheus.numerics.quadrature import Quadrature
from orpheus.sn.solver import solve_sn
from orpheus.transport.boundary_conditions import WallCondition
from tests.gates.sn._test_helpers import (
    CURVED_REFLECTIVE,
    curvilinear_homogeneous_mesh as _homogeneous_mesh,
    curvilinear_two_region_mesh as _two_region_mesh,
)

# KEEP-SITE (step 3', R106/R108): ``solve_cp`` reads the OLD mesh member ``mesh.N`` (orpheus/cp/solver.py:1118), so the CP meshes of this file stay on the old
# class, built here and nowhere else; they retire when the method meshes read the structured mesh and these two take the builders of ``_test_helpers``.
def _old_homogeneous_mesh(n_cells, total_width, *, mat_id, coord, role):
    from orpheus.geometry import Domain
    from orpheus.mesh import CellsByCount, Mesher
    return Mesher(Domain.uniform_boundary(coord, (0.0, total_width), (mat_id,), role)).partition(CellsByCount.uniform_volume(n_cells)).mesh


def _old_two_region_mesh(outers, mat_ids, n_cells, coord, role):
    from orpheus.geometry import Domain
    from orpheus.mesh import CellsByCount, Mesher
    return Mesher(Domain.uniform_boundary(coord, (0.0, *outers), mat_ids, role)).partition(tuple(CellsByCount.uniform_volume(n) for n in n_cells)).mesh

# Equation-coverage list preserved verbatim from the legacy
# legacy modules so no verifies(...) edge is lost in the split. Cylinder
# and sphere carry DIFFERENT lists, so they are applied per-section.
_CYL_VERIFIES = pytest.mark.verifies(
    "transport-cylindrical",
    "alpha-cylindrical",
    "alpha-recursion",
    "wdd-closure",
    "wdd-face",
    "mm-weights",
    "multigroup",
    "reflective-bc",
    "one-group-kinf",
    "matrix-eigenvalue",
    "mg-balance",
    "balance-general",
)
_SPH_VERIFIES = pytest.mark.verifies(
    "transport-spherical",
    "alpha-recursion",
    "wdd-closure",
    "wdd-face",
    "multigroup",
    "reflective-bc",
    "one-group-kinf",
    "matrix-eigenvalue",
    "mg-balance",
    "balance-general",
)


# ═══════════════════════════════════════════════════════════════════════
# Cylindrical SN ↔ CP
# ═══════════════════════════════════════════════════════════════════════

@_CYL_VERIFIES
@pytest.mark.l1
def test_cross_check_with_cp_1g():
    """SN and CP on the same cylindrical geometry should give close k_inf."""
    from orpheus.cp.solver import solve_cp

    mix = get_mixture("A", "1g")

    mesh_sn = _homogeneous_mesh(20, 2.0, mat_id=0, coord=CoordSystem.CYLINDRICAL)
    quad = Quadrature.folded_product(n_mu=4, n_phi=8)
    result_sn = solve_sn({0: mix}, mesh_sn, quad,
                         max_inner=500, inner_tol=1e-10, boundary_conditions=CURVED_REFLECTIVE)

    mesh_cp = _old_homogeneous_mesh(
        1, 2.0, mat_id=0, coord=CoordSystem.CYLINDRICAL, role=0,
    )
    result_cp = solve_cp({0: mix}, mesh_cp, boundary_conditions={0: WallCondition.white()})

    np.testing.assert_allclose(
        result_sn.outcome.keff, result_cp.keff, rtol=1e-6,
        err_msg=f"SN keff={result_sn.outcome.keff:.6f} vs CP keff={result_cp.keff:.6f}",
    )


@_CYL_VERIFIES
@pytest.mark.l2
@pytest.mark.slow
def test_heterogeneous_sn_vs_cp_cross_check():
    """Heterogeneous SN and CP should agree within ~10%."""
    from orpheus.cp.solver import solve_cp

    mix_fuel = get_mixture("A", "1g")
    mix_mod = get_mixture("B", "1g")
    materials = {2: mix_fuel, 0: mix_mod}

    mesh_sn = _two_region_mesh(
        outers=(0.5, 1.0), mat_ids=(2, 0), n_cells=(20, 20),
        coord=CoordSystem.CYLINDRICAL,
    )
    quad = Quadrature.folded_product(n_mu=4, n_phi=8)
    result_sn = solve_sn(materials, mesh_sn, quad,
                         max_inner=500, inner_tol=1e-10, boundary_conditions=CURVED_REFLECTIVE)

    mesh_cp = _old_two_region_mesh(
        outers=(0.5, 1.0), mat_ids=(2, 0), n_cells=(10, 10),
        coord=CoordSystem.CYLINDRICAL,
        role=0,  # the tag 0, bound to the white wall at the CP solve (CP supports vacuum and white only)
    )
    result_cp = solve_cp(materials, mesh_cp, boundary_conditions={0: WallCondition.white()})

    np.testing.assert_allclose(
        result_sn.outcome.keff, result_cp.keff, rtol=0.10,
        err_msg=f"SN={result_sn.outcome.keff:.6f} vs CP={result_cp.keff:.6f}",
    )


# ═══════════════════════════════════════════════════════════════════════
# Spherical SN ↔ CP (split from the legacy test_spherical.py)
# ═══════════════════════════════════════════════════════════════════════

@_SPH_VERIFIES
@pytest.mark.l1
def test_cross_check_with_cp_1g_sphere():
    """SN and CP on the same spherical geometry should give close k_inf.

    For homogeneous 1G, both must match the analytical value exactly.
    The white-BC (CP) vs reflective-BC (SN) difference vanishes for
    homogeneous infinite medium.
    """
    from orpheus.cp.solver import solve_cp

    mix = get_mixture("A", "1g")

    mesh_sn = _homogeneous_mesh(20, 2.0, mat_id=0, coord=CoordSystem.SPHERICAL)
    quad = Quadrature.gauss_legendre(8)
    result_sn = solve_sn({0: mix}, mesh_sn, quad,
                         max_inner=500, inner_tol=1e-10, boundary_conditions=CURVED_REFLECTIVE)

    mesh_cp = _old_homogeneous_mesh(
        1, 2.0, mat_id=0, coord=CoordSystem.SPHERICAL, role=0,
    )
    result_cp = solve_cp({0: mix}, mesh_cp, boundary_conditions={0: WallCondition.white()})

    np.testing.assert_allclose(
        result_sn.outcome.keff, result_cp.keff, rtol=1e-6,
        err_msg=f"SN keff={result_sn.outcome.keff:.6f} vs CP keff={result_cp.keff:.6f}",
    )
