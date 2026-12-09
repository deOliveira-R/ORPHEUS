"""The populations of the N10b face-carrier gates (``test_face_carrier.py``).

Not a test module. Every function RETURNS data and none asserts. It names no class N10b adds: each gate row reads the new surfaces inside its own body, so collection succeeds on the base.

(P1, P2) The face sums: the angular trace of 25 fixtures (the 12 harness SN fixtures, the 4 eigenvalue-gate fixtures, the 3 two-dimensional boxes and the 6 singular-gauge boxes), the radial interior and boundary sums of
the harness sphere and cylinder at 1, 2 and 3 groups (12), and the diffusion scalar trace at 1, 2 and 3 groups (3): 40 base sums. (P1) the leaves of the ``FaceField`` family are enumerated at run time.
"""

from __future__ import annotations

import functools
import importlib
import pkgutil
from typing import Any, Callable

import numpy as np

from tests.gates.cross_method.w1 import _fixtures as fx

#: The family of each face sum: the classes of the flux, of the source/sink and of the residual that live on a space of that family (module path, class name).
FAMILY_LEAVES: dict[str, tuple[tuple[str, str], ...]] = {
    "angular": (
        ("orpheus.transport.fields.angular_boundary_flux", "AngularBoundaryFlux"),
        ("orpheus.transport.fields.angular_boundary_source_sink", "AngularBoundarySourceSink"),
        ("orpheus.transport.residuals.angular_boundary_residual", "AngularBoundaryResidual"),
    ),
    "scalar": (
        ("orpheus.transport.fields.scalar_boundary_flux", "ScalarBoundaryFlux"),
        ("orpheus.transport.fields.scalar_boundary_source_sink", "ScalarBoundarySourceSink"),
    ),
    "radial_interior": (
        ("orpheus.transport.fields.radial_characteristic_interior_flux", "RadialCharacteristicInteriorFlux"),
        ("orpheus.transport.fields.radial_characteristic_interior_source_sink", "RadialCharacteristicInteriorSourceSink"),
        ("orpheus.transport.residuals.radial_characteristic_interior_residual", "RadialCharacteristicInteriorResidual"),
    ),
    "radial_boundary": (
        ("orpheus.transport.fields.radial_characteristic_boundary_flux", "RadialCharacteristicBoundaryFlux"),
        ("orpheus.transport.fields.radial_characteristic_boundary_source_sink", "RadialCharacteristicBoundarySourceSink"),
        ("orpheus.transport.residuals.radial_characteristic_boundary_residual", "RadialCharacteristicBoundaryResidual"),
    ),
}
#: The eight leaves of the first draft: every flux and source/sink class of the four families.
LISTED_EIGHT = frozenset(name for family in FAMILY_LEAVES.values() for _, name in family if not name.endswith("Residual"))
RESIDUAL_THREE = frozenset(name for family in FAMILY_LEAVES.values() for _, name in family if name.endswith("Residual"))


def family_classes(family: str) -> list[type]:
    return [getattr(importlib.import_module(module), name) for module, name in FAMILY_LEAVES[family]]


def flux_class(family: str) -> type:
    return family_classes(family)[0]


def role_classes(family: str) -> list[type]:
    """The flux class and the source/sink class of a family (the residual is read apart)."""
    return family_classes(family)[:2]


def import_every_module() -> None:
    """Import every module of ``orpheus.transport`` and ``orpheus.sn``, so that the runtime walk of ``FaceField.__subclasses__()`` sees every leaf."""
    import orpheus.sn
    import orpheus.transport

    for package in (orpheus.transport, orpheus.sn):
        for info in pkgutil.walk_packages(package.__path__, package.__name__ + "."):
            importlib.import_module(info.name)


def leaves() -> list[type]:
    """The concrete leaves of the ``FaceField`` family, by a walk of ``__subclasses__`` after every module is imported."""
    from orpheus.transport.fields._bases import FaceField

    import_every_module()
    seen: set[type] = set()
    stack = [FaceField]
    while stack:
        for sub in stack.pop().__subclasses__():
            if sub not in seen:
                seen.add(sub)
                stack.append(sub)
    return sorted((c for c in seen if not c.__subclasses__()), key=lambda c: c.__name__)


def _conds(carrier: Any, table: dict[int, Any]) -> Any:
    from tests.gates._exterior import conditions_for

    return conditions_for(carrier, table)


def _box_problem(edges: Any, tags: Any, table: Any) -> Any:
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.mesh import AxisMesh
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.sn.problem import SNProblem

    axes = tuple(AxisMesh(edges=np.asarray(e, float), role_low=lo, role_high=hi) for e, (lo, hi) in zip(edges, tags))
    return SNProblem.from_axes(axes, Quadrature.level_symmetric(sn_order=4), {0: get_mixture("A", "2g")}, boundary_conditions=_conds(axes, table))


def _posed(shape: str) -> Any:
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.transport.boundary_conditions import WallCondition
    from tests.gates.sn.eigenvalue import test_keff_estimator_gate as K

    mesh = K._posed_mesh(shape)
    quad = Quadrature.folded_product(n_mu=4, n_phi=8) if shape == "cylinder" else Quadrature.gauss_legendre(8)
    vacuum = {0: WallCondition.vacuum(), 1: WallCondition.vacuum()}
    return K._as_problem(mesh, quad, K._FUEL_MODERATOR, scattering_order=0, boundary_conditions=_conds(mesh, vacuum))


def angular_problem_builders() -> dict[str, Callable[[], Any]]:
    """The 25 builders of the problems whose angular trace is read: name to a zero-argument builder."""
    from orpheus.geometry.deck import MirrorDeck  # noqa: F401  (the gauge fixtures name it through their own module)
    from orpheus.transport.boundary_conditions import WallCondition
    from tests.gates.sn.eigenvalue import test_keff_estimator_gate as K
    from tests.gates.sn.operators import test_loss_kernel_gauge as G

    out: dict[str, Callable[[], Any]] = {}
    for kind in fx.SN_KINDS:
        for ng in fx.GROUPS:
            out[f"harness.{kind}.ng{ng}"] = lambda k=kind, g=ng: fx.sn_problem(k, g)[0]
    for shape in ("sphere", "cylinder", "slab"):
        out[f"keff.{shape}"] = lambda s=shape: _posed(s)
    out["keff.box3d"] = K._d3_vacuum_sn_mesh
    vacuum = {0: WallCondition.vacuum()}
    out["box2d.square"] = lambda: _box_problem(([0, .25, .5, .75, 1.0], [0, .25, .5, .75, 1.0]), [(0, 0), (0, 0)], vacuum)
    out["box2d.nonsquare"] = lambda: _box_problem((np.linspace(0, 1.3, 4), np.linspace(0, .7, 3)), [(0, 0), (0, 0)], vacuum)
    out["box2d.graded"] = lambda: _box_problem(([0, .1, .35, .9, 1.6], [0, .2, .5, 1.4]), [(0, 0), (0, 0)], vacuum)
    for label, cells, bcs, kw in G._SINGULAR:
        out["gauge." + label] = lambda c=cells, b=bcs, k=kw: G._mesh(c, b, **k)
    return out


@functools.cache
def angular_traces() -> list[tuple[str, Any]]:
    return [(name, build().angular_trace) for name, build in angular_problem_builders().items()]


@functools.cache
def face_sums() -> list[tuple[str, str, Any]]:
    """The 40 base sums: ``(name, family, space)``."""
    out: list[tuple[str, str, Any]] = [(f"{name}.angular", "angular", trace) for name, trace in angular_traces()]
    for kind in ("sphere", "cylinder"):
        for ng in fx.GROUPS:
            problem, _ = fx.sn_problem(kind, ng)
            out.append((f"harness.{kind}.ng{ng}.radial_interior", "radial_interior", problem.radial_characteristic_interior_space))
            out.append((f"harness.{kind}.ng{ng}.radial_boundary", "radial_boundary", problem.radial_characteristic_boundary_space))
    for ng in fx.GROUPS:
        mesh, _, _ = fx.diffusion_problem(ng)
        out.append((f"diffusion.ng{ng}.scalar", "scalar", mesh.scalar_trace))
    return out


def packed_probe(n: int) -> np.ndarray:
    """A deterministic nonconstant probe of ``n`` coordinates (computed, not typed)."""
    return np.linspace(0.1, 1.0, n)


def hand_pairing(space: Any, cx: Any, cy: Any) -> tuple[float, float, float]:
    """The packed hand statement of the pairing of two coordinate vectors on ``space`` (R10) and the bound of the cause: ``(hand, scale, bound)`` with
    ``hand = sum(apply_metric(cx) * cy)`` (one NumPy pass over the packed chart), ``scale = sum(|apply_metric(cx) * cy|)`` and ``bound = 2 n eps scale``, the largest difference two orderings of the same ``n`` products can have to first order.
    It shares with production the inputs and the verb ``apply_metric`` and nothing of the pairing's body."""
    terms = np.asarray(space.apply_metric(np.asarray(cx))) * np.asarray(cy)
    eps = float(np.finfo(float).eps)
    n = int(space.n_coordinates)
    scale = float(np.sum(np.abs(terms)))
    return float(np.sum(terms)), scale, 2.0 * n * eps * scale


def within_the_cause(space: Any, live: float, cx: Any, cy: Any) -> bool:
    hand, _, bound = hand_pairing(space, cx, cy)
    return abs(live - hand) <= bound


def norm_within_the_cause(space: Any, live_norm: float, cx: Any) -> bool:
    """``norm`` is the square root of the pairing: its square is compared with the hand pairing, within the bound plus the two roundings of the root and the square."""
    hand, _, bound = hand_pairing(space, cx, cx)
    eps = float(np.finfo(float).eps)
    return abs(live_norm * live_norm - hand) <= bound + 4.0 * eps * abs(hand)


def same_bytes(a: Any, b: Any) -> bool:
    a, b = np.ascontiguousarray(a), np.ascontiguousarray(b)
    return a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes()
