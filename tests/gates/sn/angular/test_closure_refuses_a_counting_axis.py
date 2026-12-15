r"""N12 (#794), G11: the Morel-Montry closure refuses a stored measure that is not the posed quadrature.

``MorelMontryAngularSweep.__init__`` reads the quadrature's ordinates, levels and weights from its angular axis. On the axis of ``V.counting()`` the stored measure is a measure on ONES over the same points, not the posed rule, so
the closure refuses it (``ValueError`` naming the axis): a mixture of the posed rule's ``alpha`` and ``tau`` with ones is unspellable. RE-POSED at the N12 amendment (Q36): the closure narrows the stored measure by CONTENT (``Quadrature.reading_of``: a measure on a direction set is a quadrature), so the counting axis is no longer refused for its class; it is
refused because the dome ``alpha`` of the redistribution (a function of the posed weights) is not the dome of the axis's weights (``_require_dome_of_weights``). The spherical rule is Gauss-Legendre 4: at order 2 the
posed weights ARE ones, the counting axis equals the posed axis in content, and a closure on it is the posed closure.
Built on the posed axis, the closure's constants are the ones the formulas give:
``_dAw_per_level`` is the cell-area factor over the posed weights per level, ``_c_in_per_level`` is ``(1 - tau) / tau * alpha_out + alpha_in`` from the redistribution's ``alpha`` and the rule's ``tau`` (``morel_montry_tau_per_level``), not from the closure's stored copies.

GUARD, green at the base: the closure on a counting axis already refuses by ``quadrature_refusal`` (``closure.py``, the ``case _:`` arm, not under ``__debug__``, so ``-O`` reads it). Its evidence of teeth is its mutation: the
refusal dropped (``_require_dome_of_weights`` not called in ``__init__``, a source patch in process) constructs on the counting axis and reds this row. Closures: spherical and cylindrical.
"""

from __future__ import annotations

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _n12_population as pop12

pytestmark = pytest.mark.foundation


def _spherical():
    from tests.gates.sn._test_helpers import make_tiny_spherical_sn_mesh

    return make_tiny_spherical_sn_mesh(sn_order=4)


def _cylindrical():
    from orpheus.geometry import StructuredGeometry
    from orpheus.mesh import CellsByCount, Mesher
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.sn.problem import SNProblem
    from orpheus.transport.boundary_conditions import WallCondition
    from tests.gates._exterior import conditions_for
    from tests.gates.sn._test_helpers import placeholder_materials

    mesh = Mesher(StructuredGeometry.cylinder((0.01, 2.0), (0,), inner=0, outer=1)).partition(CellsByCount.uniform_width(8)).mesh
    quad = Quadrature.folded_product(n_mu=4, n_phi=6)
    conditions = {0: WallCondition.specular(1.0), 1: WallCondition.vacuum()}
    return SNProblem(mesh, quad, placeholder_materials(ng=2), boundary_conditions=conditions_for(mesh, conditions))


def closure_checks(problem) -> list[str]:
    """The readings of one closure pair: ``[]`` when the closure on the posed axis has its formulas' constants and the closure on the counting axis refuses."""
    from orpheus.sn.angular.closure import MorelMontryAngularSweep, morel_montry_tau_per_level

    reduced = problem.reduced
    angular, pairing, axis = reduced.angular, reduced.redistribution_pairing, reduced.angular_axis
    problems: list[str] = []
    closure = MorelMontryAngularSweep(angular, pairing, axis)
    quad = problem.quad
    delta_a = np.asarray(pairing, dtype=float)[:, 0, 0]
    weights = np.asarray(quad.weights, dtype=float)
    for p, level in enumerate(closure.level_indices):
        expected = delta_a[:, None] / weights[np.asarray(level)][None, :]
        if np.ascontiguousarray(closure._dAw_per_level[p]).tobytes() != np.ascontiguousarray(expected).tobytes():
            problems.append(f"level {p}: _dAw_per_level is not the cell-area factor over the posed weights")
        alpha, tau = np.asarray(angular.alpha_per_level[p]), np.asarray(morel_montry_tau_per_level(quad, angular.coord)[p])
        m = tau.size
        c_in = (1.0 - tau) / tau * alpha[1:m + 1] + alpha[:m]
        if np.ascontiguousarray(closure._c_in_per_level[p]).tobytes() != np.ascontiguousarray(c_in).tobytes():
            problems.append(f"level {p}: _c_in_per_level is not (1 - tau)/tau * alpha_out + alpha_in of the redistribution's alpha and the rule's tau")
    counted = pop12.one_axis_space(axis).counting().axis(axis.label)
    try:
        MorelMontryAngularSweep(angular, pairing, counted)
        problems.append("the closure constructs on a counting axis (a measure on ones is read as the posed quadrature)")
    except ValueError as error:
        if axis.label not in str(error):
            problems.append(f"the refusal does not name the axis: {error}")
        if "the dome of this axis's weights" not in str(error):
            problems.append(f"the refusal is not the dome check's (the tau guard refuses the spherical counting axis too, for another reason): {error}")
    return problems


@pytest.mark.parametrize("make", [_spherical, _cylindrical], ids=["spherical", "cylindrical"])
def test_the_closure_refuses_a_counting_axis_and_reads_the_posed_one(make) -> None:
    problems = closure_checks(make())
    if problems:
        pytest.fail("\n".join(problems))
