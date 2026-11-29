"""The population builder of the trace record (N06, spec 6.7 "Bit identity", decision D8).

Not a test module. Every function RETURNS data and none asserts (``python -O`` strips an ``assert`` outside a collected module).

The record is taken ONCE, on the unchanged base (commit (0) of unit N06), by ``write_record``. Its keys and stored bytes are fixed there and
are never re-taken. The record was taken on the leaf traces of that base (``AngularTraceSpace``, ``ScalarTraceSpace``, the two radial space
classes) through their verbs; the angular population is now read through the holder of the pairing of a face with its tiers,
``SNMethodSpace`` (``_Reader`` below: the doors ``full``, ``outflow``, ``inflow``, ``current``, ``net_current``, ``restriction`` and
``half_range``), over the trace ``trace_space`` builds, and the radial rows through the radial sums the problem binds. The re-point changed
how each quantity is READ and never which key it is stored under.

Population: the 12 harness SN problems (the harness slab, box, sphere and cylinder at ``ng`` 1, 2, 3), cart2d (the ``_phase_space_cases``
mesh, ``nx = 3``, ``ny = 2``, ``ng = 2``) at the four tangential rules ``product(4,4)``, ``lebedev(17)``, ``level_symmetric(4)`` and the
signed ``lebedev(13)``, each with the diamond closure and the linear-discontinuous closure (whose face tail is a fourth slot), the scalar
trace of the three diffusion fixtures, and the radial interior and boundary spaces of the harness sphere and cylinder.

Keys are ``(fixture, quantity)`` pairs; the arrays are the flat C-order bytes of what each verb returns.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from tests.gates.cross_method.w1 import _fixtures as fx, _snapshot as snap

Key = tuple[str, str]

#: The tangential rules of the record (``K`` sizes 8, 12, 0 and 16 per face on cart2d).
RULES: tuple[str, ...] = ("product(4,4)", "lebedev(17)", "level_symmetric(4)", "lebedev(13)")
SCHEMES: tuple[str, ...] = ("DD", "LD")
_VIEW_SEED = 5


def _flat(array) -> np.ndarray:
    return np.ascontiguousarray(np.asarray(array)).reshape(-1)


def _rule(name: str):
    from orpheus.numerics.quadrature import Quadrature

    return {
        "product(4,4)": lambda: Quadrature.product(4, 4),
        "lebedev(17)": lambda: Quadrature.lebedev(17),
        "level_symmetric(4)": lambda: Quadrature.level_symmetric(4),
        "lebedev(13)": lambda: Quadrature.lebedev(13),
    }[name]()


def _scheme(name: str):
    from orpheus.transport.spatial import DiamondDifference, LinearDiscontinuous

    return {"DD": DiamondDifference, "LD": LinearDiscontinuous}[name]()


def cart2d_traces() -> dict[str, tuple[object, object]]:
    """``{fixture: (method space, quadrature)}`` for cart2d at the four rules, both closures: the trace of ``angular_trace_space`` held by an
    ``SNMethodSpace`` with the mesh's faces and their half-ranges."""
    from tests.gates.transport import _phase_space_cases as cases
    from orpheus.numerics.tangential import half_range
    from orpheus.sn.mesh.method_space import SNMethodSpace
    from orpheus.transport.phase_spaces import angular_trace_space, trace_faces

    out: dict[str, tuple[object, object]] = {}
    mesh = cases.GEOMETRIES["cart2d"]()
    faces = trace_faces(mesh)
    for rule in RULES:
        for scheme in SCHEMES:
            q = _rule(rule)
            halves = tuple(half_range(q, face.axis_index, sign=face.sign) for face in faces)
            holder = SNMethodSpace(quadrature=q, trace=angular_trace_space(mesh, q, _scheme(scheme)), faces=faces, half_ranges=halves)
            out[f"cart2d_{rule}_{scheme}"] = (holder, q)
    return out


def harness_traces() -> dict[str, tuple[object, object]]:
    """``{fixture: (method space, quadrature)}`` for the 12 harness SN problems: each problem's own ``method_space``."""
    out: dict[str, tuple[object, object]] = {}
    for kind in fx.SN_KINDS:
        for ng in fx.GROUPS:
            problem, _ = fx.sn_problem(kind, ng)
            out[snap.sn_fixture_name(kind, ng)] = (problem.method_space, problem.quad)
    return out


# --------------------------------------------------------------------------------------------------------------------------------------
# The one section that names production's members: the doors of the holder (``SNMethodSpace``); the keys below do not change.
# --------------------------------------------------------------------------------------------------------------------------------------


class _Reader:
    """Reads a trace, its faces and its views through the doors of the method space that holds them."""

    def __init__(self, method_space, quadrature) -> None:
        self.method, self.quadrature = method_space, quadrature
        self.trace = method_space.trace

    def faces(self) -> tuple[str, ...]:
        return tuple(face.key for face in self.method.faces)

    def summand(self, face: str):
        return self.method.full(face)

    def outflow(self, face: str):
        return self.method.outflow(face)

    def inflow(self, face: str):
        return self.method.inflow(face)

    def current(self, face: str):
        return self.method.current(face)

    def outflow_positions(self, face: str) -> np.ndarray:
        return np.asarray(self.method.half_range(face).outflow.indices)

    def inflow_positions(self, face: str) -> np.ndarray:
        return np.asarray(self.method.half_range(face).inflow.indices)

    def tangential_indices(self, face: str) -> np.ndarray:
        return np.asarray(self.method.half_range(face).tangential.indices)

    def outflow_restriction(self, face: str):
        return self.method.restriction(face, "outflow")

    def inflow_restriction(self, face: str):
        return self.method.restriction(face, "inflow")

    def net_current(self, face: str, view: np.ndarray) -> np.ndarray:
        return self.method.net_current(face).apply(view)

    def slot_shape(self, face: str) -> tuple[int, ...]:
        return tuple(self.trace.layout.blocks[face].shape)


def _matrix_of(operator, domain_shape: tuple[int, ...]) -> np.ndarray:
    """The dense matrix of ``operator``: column ``j`` is ``operator.apply`` of the ``j``-th unit array of ``domain_shape`` (flat C order), the rows flat C order."""
    n = int(np.prod(domain_shape))
    columns = []
    for j in range(n):
        e = np.zeros(n)
        e[j] = 1.0
        columns.append(_flat(operator.apply(e.reshape(domain_shape))))
    return np.ascontiguousarray(np.stack(columns, axis=1))


def _space_verbs(space, prefix: str, out: dict[str, np.ndarray], *, probed: bool) -> None:
    n = int(space.n_coordinates)
    v = snap._probe_vector(n)
    out[f"{prefix}.apply_metric_ones"] = snap._apply(space, "apply_metric", np.ones(n))
    diagonal = space.metric_diagonal()
    if diagonal is not None:
        out[f"{prefix}.metric_diagonal"] = _flat(diagonal)
    if probed:
        out[f"{prefix}.apply_metric"] = snap._apply(space, "apply_metric", v)
        out[f"{prefix}.apply_inverse_metric"] = snap._apply(space, "apply_inverse_metric", v)


def _trace_arrays(reader: _Reader) -> dict[str, np.ndarray]:
    out: dict[str, np.ndarray] = {}
    trace = reader.trace
    _space_verbs(trace, "trace", out, probed=True)
    out["trace.rank"] = np.array([trace.rank])
    out["trace.n"] = np.array([trace.n_coordinates])
    out["trace.kernel_basis"] = _flat(trace.kernel_basis())
    out["trace.kernel_basis.shape"] = np.array(np.shape(trace.kernel_basis()))
    dual = trace.dual()
    n = int(trace.n_coordinates)
    v = snap._probe_vector(n)
    out["trace.dual.apply_metric"] = snap._apply(dual, "apply_metric", v)
    out["trace.dual.apply_inverse_metric"] = snap._apply(dual, "apply_inverse_metric", v)
    for face in reader.faces():
        out[f"{face}.slot_shape"] = np.array(reader.slot_shape(face))
        for tier, space in (("summand", reader.summand(face)), ("outflow", reader.outflow(face)), ("inflow", reader.inflow(face))):
            _space_verbs(space, f"{face}.{tier}", out, probed=True)
        current = reader.current(face)
        out[f"{face}.current.shape"] = np.array(tuple(current.shape))
        diagonal = current.metric_diagonal()
        if diagonal is not None:
            out[f"{face}.current.metric_diagonal"] = _flat(diagonal)
        outflow, inflow = reader.outflow_positions(face), reader.inflow_positions(face)
        out[f"{face}.index.outflow"] = outflow.astype(np.int64)
        out[f"{face}.index.inflow"] = inflow.astype(np.int64)
        out[f"{face}.index.tangential"] = reader.tangential_indices(face).astype(np.int64)
        shape = reader.slot_shape(face)
        x = np.random.default_rng(_VIEW_SEED).standard_normal(shape)
        for tier, restriction in (("outflow", reader.outflow_restriction(face)), ("inflow", reader.inflow_restriction(face))):
            out[f"{face}.restriction.{tier}.apply"] = _flat(restriction.apply(x))
            y = np.random.default_rng(_VIEW_SEED + 1).standard_normal(tuple(restriction.codomain.shape))
            out[f"{face}.restriction.{tier}.H.apply"] = _flat(restriction.H.apply(y))
            out[f"{face}.restriction.{tier}.matrix"] = _matrix_of(restriction, tuple(restriction.domain.shape))
            out[f"{face}.restriction.{tier}.H.matrix"] = _matrix_of(restriction.H, tuple(restriction.codomain.shape))
        out[f"{face}.net_current"] = _flat(reader.net_current(face, x))
    return out


def _scalar_arrays(trace) -> dict[str, np.ndarray]:
    out: dict[str, np.ndarray] = {}
    _space_verbs(trace, "scalar_trace", out, probed=True)
    out["scalar_trace.rank"] = np.array([trace.rank])
    n = int(trace.n_coordinates)
    v = snap._probe_vector(n)
    dual = trace.dual()
    out["scalar_trace.dual.apply_metric"] = snap._apply(dual, "apply_metric", v)
    out["scalar_trace.dual.apply_inverse_metric"] = snap._apply(dual, "apply_inverse_metric", v)
    return out


def _radial_arrays(problem) -> dict[str, np.ndarray]:
    out: dict[str, np.ndarray] = {}
    interior = problem.radial_characteristic_interior_space
    _space_verbs(interior, "radial_interior", out, probed=True)
    boundary = problem.radial_characteristic_boundary_space
    _space_verbs(boundary, "radial_boundary", out, probed=True)
    return out


def capture_trace_probes() -> dict[Key, np.ndarray]:
    """``{(fixture, quantity): flat array}`` over the population."""
    arrays: dict[Key, np.ndarray] = {}

    def take(fixture: str, produced: dict[str, np.ndarray]) -> None:
        for quantity, array in produced.items():
            arrays[(fixture, quantity)] = np.ascontiguousarray(array)

    for name, (trace, q) in {**harness_traces(), **cart2d_traces()}.items():
        take(name, _trace_arrays(_Reader(trace, q)))
    for ng in fx.GROUPS:
        mesh, _solver, _ = fx.diffusion_problem(ng)
        take(snap.diffusion_fixture_name(ng), _scalar_arrays(mesh.scalar_trace))
    for kind in ("sphere", "cylinder"):
        for ng in fx.GROUPS:
            problem, _ = fx.sn_problem(kind, ng)
            take(snap.sn_fixture_name(kind, ng), _radial_arrays(problem))
    return arrays


def write_record(directory) -> dict[Key, np.ndarray]:
    """Take the record: ``trace_probes.npz`` (keys ``fixture::quantity``), ``MANIFEST.txt`` and ``STAMP.txt`` under ``directory``."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    arrays = capture_trace_probes()
    np.savez_compressed(directory / "trace_probes.npz", **{f"{f}::{n}": a for (f, n), a in arrays.items()})
    lines = [f"{f}\t{n}\t{tuple(a.shape)}\t{a.dtype}\t{snap.sha1(a)}" for (f, n), a in sorted(arrays.items())]
    (directory / "MANIFEST.txt").write_text("\n".join(lines) + "\n")
    (directory / "STAMP.txt").write_text("\t".join(snap.host_stamp()) + "\n")
    return arrays

