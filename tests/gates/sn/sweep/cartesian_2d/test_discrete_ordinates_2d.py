"""Verify the 2D SN solver (level-symmetric SN quadrature, mesh convergence)."""

import numpy as np
import pytest

from orpheus.data.macro_xs.synthetic import get_mixture
from orpheus.mesh import Mesh2D
from orpheus.numerics.quadrature import Quadrature
from orpheus.sn.solver import solve_sn
from orpheus.geometry.deck import MirrorDeck
from orpheus.geometry.face import Face

# 2D SN mesh convergence — L2 integration check.
pytestmark = [
    pytest.mark.l2,
    pytest.mark.verifies(
        "transport-cartesian-2d",
        "dd-cartesian-2d",
        "multigroup",
    ),
]


@pytest.mark.slow
@pytest.mark.catches("ERR-003")
@pytest.mark.parametrize("ng_key,label", [("1g", "1G"), ("2g", "2G")])
def test_do_mesh_convergence(ng_key, label):
    """2D SN solver must converge with mesh refinement.

    This test catches ERR-003 (octant batching breaking reflective-BC
    ordering on multigroup heterogeneous problems). The original
    catcher was the now-deleted
    ``tests.gates.sn.test_cartesian.test_heterogeneous_convergence``,
    which consumed the T3 Richardson references from
    ``orpheus.derivations.sn._derive_sn_heterogeneous`` — those
    references were deleted in Phase 2.1a of the verification
    campaign. The catcher marker is reassigned here because the
    2G heterogeneous fuel+moderator 2D run with default reflective
    BCs exercises exactly the same ordinate-ordering coupling that
    produced the original bug (see the Phase 2.1a commit for full
    context, and ``docs/theory/verification/error_catalog.rst`` ERR-003 for the
    failure-mode description).
    """
    fuel = get_mixture("A", ng_key)
    mod = get_mixture("B", ng_key)
    materials = {2: fuel, 0: mod}

    # Genuine 2-D Cartesian (nx>1, ny>1, real x-heterogeneity fuel|mod) ⟹ O_h
    # symmetry, so the SN-canonical level-symmetric set is the right tool, not
    # Lebedev (the SO(3) spherical-harmonic-MOMENT cubature — over-quadrature
    # here: lebedev(17) is O_h N=110 doe=17). level_symmetric(4) is the SAME
    # O_h invariance group at N=24 doe=3. The assertion is a CONVERGENCE TREND
    # (diffs[-1] < diffs[0] under mesh refinement), which is quadrature-agnostic:
    # any consistent SN set converges, so the trend holds for any quadrature.
    # Verified: 1G diffs 1.10e-4→3.08e-5, 2G diffs 6.81e-5→2.88e-5 (both halve);
    # whole-file 114.8s → ~36s.
    quad = Quadrature.level_symmetric(sn_order=4)

    keffs = []
    deltas = [0.1, 0.05, 0.02]
    for delta in deltas:
        n_fuel = max(2, round(0.5 / delta))
        n_mod = max(2, round(0.5 / delta))
        nx = n_fuel + n_mod
        ny = 2

        mat = np.zeros((nx, ny), dtype=int)
        mat[:n_fuel, :] = 2
        mat[n_fuel:, :] = 0

        mesh = Mesh2D(
            edges_x=np.linspace(0, nx * delta, nx + 1),
            edges_y=np.linspace(0, ny * delta, ny + 1),
            mat_map=mat,
            face_roles={
                Face(0, -1): MirrorDeck(), Face(0, +1): MirrorDeck(),
                Face(1, -1): MirrorDeck(), Face(1, +1): MirrorDeck(),
            },
        )
        result = solve_sn(
            materials, mesh, quad,
            inner_solver="source_iteration",
            max_outer=300, inner_tol=1e-6,
        )
        keffs.append(result.outcome.keff)

    diffs = [abs(keffs[i] - keffs[i + 1]) for i in range(len(keffs) - 1)]
    assert diffs[-1] < diffs[0], (
        f"SN not converging: diffs={diffs}"
    )
