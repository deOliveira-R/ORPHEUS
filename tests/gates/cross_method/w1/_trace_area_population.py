r"""The populations of the N10c gates (R9: the face area is in the trace form): not a gate file.

* :func:`population` is the 25 SN problems of the unit: the 12 problems of the snapshot harness (four kinds at one, two and three groups), the 4 problems of the
  keff estimator gate (the sphere, the cylinder, the slab, the 3-D vacuum box), the 3 two-dimensional vacuum boxes (square, non-square, graded) and the 6
  ``_SINGULAR`` rows of the loss-kernel gauge. It is built on demand and cached; no census of it is typed in a gate (each gate reads the count from the list).
* :func:`leaking_builders` is the 8 problems whose faces leak (albedos 0.2 to 0.7, so the inflow is non-zero) on which the leakage is read at every call of a solve.
"""

from __future__ import annotations

import functools
from collections.abc import Callable

import numpy as np

from orpheus.data.macro_xs.synthetic import get_mixture
from orpheus.geometry import CoordSystem, StructuredGeometry
from orpheus.geometry.deck import MirrorDeck
from orpheus.mesh import AxisMesh, CellsByCount, Mesher
from orpheus.numerics.quadrature import Quadrature
from orpheus.sn.problem import SNProblem
from orpheus.transport.boundary_conditions import WallCondition
from tests.gates._exterior import conditions_for

_VACUUM = {0: WallCondition.vacuum()}


def _box(edges, tags, table, quad=None) -> SNProblem:
    axes = tuple(AxisMesh(edges=np.asarray(e, float), role_low=lo, role_high=hi) for e, (lo, hi) in zip(edges, tags))
    return SNProblem.from_axes(axes, quad or Quadrature.level_symmetric(sn_order=4), {0: get_mixture("A", "2g")}, boundary_conditions=conditions_for(axes, table))


def _builders() -> dict[str, Callable[[], SNProblem]]:
    from tests.gates.cross_method.w1._fixtures import GROUPS, SN_KINDS, sn_problem
    from tests.gates.sn.eigenvalue import test_keff_estimator_gate as keff
    from tests.gates.sn.operators import test_loss_kernel_gauge as gauge

    out: dict[str, Callable[[], SNProblem]] = {}
    for kind in SN_KINDS:
        for ng in GROUPS:
            out[f"harness.{kind}.ng{ng}"] = lambda k=kind, g=ng: sn_problem(k, g)[0]

    def posed(shape: str) -> SNProblem:
        from orpheus.sn.solver import _as_problem

        mesh = keff._posed_mesh(shape)
        quad = Quadrature.folded_product(n_mu=4, n_phi=8) if shape == "cylinder" else Quadrature.gauss_legendre(8)
        return _as_problem(
            mesh, quad, keff._FUEL_MODERATOR, scattering_order=0,
            boundary_conditions=conditions_for(mesh, {0: WallCondition.vacuum(), 1: WallCondition.vacuum()}),
        )

    for shape in ("sphere", "cylinder", "slab"):
        out[f"keff.{shape}"] = lambda s=shape: posed(s)
    out["keff.box3d"] = keff._d3_vacuum_sn_mesh
    out["box2d.square"] = lambda: _box(([0, 0.25, 0.5, 0.75, 1.0],) * 2, [(0, 0)] * 2, _VACUUM)
    out["box2d.nonsquare"] = lambda: _box((np.linspace(0, 1.3, 4), np.linspace(0, 0.7, 3)), [(0, 0)] * 2, _VACUUM)
    out["box2d.graded"] = lambda: _box(([0, 0.1, 0.35, 0.9, 1.6], [0, 0.2, 0.5, 1.4]), [(0, 0)] * 2, _VACUUM)
    for label, cells, bcs, kw in gauge._SINGULAR:
        out["gauge." + label] = lambda c=cells, b=bcs, k=kw: gauge._mesh(c, b, **k)
    return out


@functools.cache
def population() -> dict[str, SNProblem]:
    r"""The 25 SN problems of the unit, by name."""
    return {name: build() for name, build in _builders().items()}


_SPEC, _WHITE = WallCondition.specular, WallCondition.white
_TABLE = {0: _SPEC(0.3), 1: _WHITE(0.5), 2: _SPEC(0.7), 3: _WHITE(0.2), 4: _SPEC(0.4), 5: _WHITE(0.6)}
_SPHERICAL_TABLE = {0: _SPEC(0.3), 1: _SPEC(0.5)}


def _one_d(geometry, quad, cells: int, table):
    mesh = Mesher(geometry).partition(CellsByCount.uniform_width(cells)).mesh
    return mesh, quad, conditions_for(mesh, table)


def _boxed(edges, tags, quad):
    axes = tuple(AxisMesh(edges=np.asarray(e, float), role_low=lo, role_high=hi) for e, (lo, hi) in zip(edges, tags))
    return axes, quad, conditions_for(axes, _TABLE)


def leaking_builders() -> dict[str, Callable[[], tuple]]:
    r"""The 8 leaking problems: name -> ``() -> (mesh_or_axes, quadrature, boundary conditions)`` for ``solve_sn``."""
    from tests.gates.sn.eigenvalue import test_keff_estimator_gate as keff

    gl, fp, ls = Quadrature.gauss_legendre(8), Quadrature.folded_product(n_mu=4, n_phi=8), Quadrature.level_symmetric(sn_order=4)
    return {
        "slab": lambda: _one_d(StructuredGeometry.slab((0.0, 4.0), (0,), left=0, right=1), gl, 20, _TABLE),
        "sphere.solid": lambda: _one_d(StructuredGeometry.sphere((0.0, 4.0), (0,), outer=1), gl, 20, _SPHERICAL_TABLE),
        "cylinder.solid": lambda: _one_d(StructuredGeometry.cylinder((0.0, 4.0), (0,), outer=1), fp, 12, _SPHERICAL_TABLE),
        "sphere.hollow": lambda: _one_d(StructuredGeometry.sphere((1.0, 4.0), (0,), outer=1, inner=0), gl, 20, {0: _SPEC(1.0), 1: _SPEC(0.5)}),
        "box2d.square": lambda: _boxed((np.linspace(0, 1, 5), np.linspace(0, 1, 5)), [(0, 1), (2, 3)], ls),
        "box2d.nonsquare": lambda: _boxed((np.linspace(0, 1.3, 4), np.linspace(0, 0.7, 3)), [(0, 1), (2, 3)], ls),
        "box2d.graded": lambda: _boxed(([0, 0.1, 0.35, 0.9, 1.6], [0, 0.2, 0.5, 1.4]), [(0, 1), (2, 3)], ls),
        "box3d": lambda: _boxed(keff._D3_EDGES, [(0, 1), (2, 3), (4, 5)], Quadrature.level_symmetric(sn_order=4)),
    }


MIXTURE = {0: get_mixture("A", "2g")}


def leaking_problem(name: str) -> SNProblem:
    r"""The leaking problem ``name`` as an :class:`~orpheus.sn.problem.SNProblem` (the same mesh, quadrature and boundary conditions ``solve_sn`` receives)."""
    from orpheus.sn.solver import _as_problem

    mesh, quad, conditions = leaking_builders()[name]()
    return _as_problem(mesh, quad, MIXTURE, boundary_conditions=conditions)
