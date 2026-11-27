r"""G06j: the hemispheric trace of the diffusion slab (N06, spec 7.7 row G06j; amendment A8).

``hemispheric_trace`` has summands ``<angular_2, energy, spatial ()>`` with the two-point angular axis (outflow ``{0}``, inflow ``{1}``, form ``Diag(1)``, ``(MEASURE, INTEGRATED)``) and the face-spatial axis minted
``FromMeasure`` (atom the face coordinate, weights ``A_f``); its ``metric_diagonal`` and ``apply_metric(ones)`` reproduce the stored harness row ``scalar_trace`` on the 3 diffusion fixtures (group (b)) and its
(d) and dual verbs reproduce the record; ``ast``: it calls no pushforward and no ``half_range``. First red on the base: import only. Mutation: set the angular form to ``Diag(m_h)`` (the hemisphere sum of ``|mu| w``).
Host-keyed (stored bytes): not in the CI step.
"""

from __future__ import annotations

import ast
from pathlib import Path

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _fixtures as fx, _snapshot as snap, _trace_gate_fixtures as g

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_snapshot_harness.py")]

HARNESS = Path(__file__).resolve().parent / "snapshots"
RECORD = Path(__file__).resolve().parent / "trace_probes" / "trace_probes.npz"


@pytest.mark.parametrize("ng", fx.GROUPS)
def test_the_hemispheric_trace_reproduces_the_stored_bytes(ng: int) -> None:
    from orpheus.numerics.trace import hemispheric_trace
    from orpheus.transport.phase_spaces import trace_faces

    mesh, _solver, _ = fx.diffusion_problem(ng)
    trace = hemispheric_trace(tuple(trace_faces(mesh)), g.energy_factor(mesh))
    name = snap.diffusion_fixture_name(ng)
    stored = snap.load_snapshots(HARNESS)
    recorded = np.load(RECORD)
    n = int(trace.n_coordinates)
    v = snap._probe_vector(n)
    checks = [
        (stored[(name, "b.scalar_trace.metric_diagonal")], np.ascontiguousarray(trace.metric_diagonal()).reshape(-1)),
        (stored[(name, "b.scalar_trace.apply_metric_ones")], snap._apply(trace, "apply_metric", np.ones(n))),
        (recorded[f"{name}::scalar_trace.apply_metric"], snap._apply(trace, "apply_metric", v)),
        (recorded[f"{name}::scalar_trace.apply_inverse_metric"], snap._apply(trace, "apply_inverse_metric", v)),
        (recorded[f"{name}::scalar_trace.dual.apply_metric"], snap._apply(trace.dual(), "apply_metric", v)),
        (recorded[f"{name}::scalar_trace.dual.apply_inverse_metric"], snap._apply(trace.dual(), "apply_inverse_metric", v)),
    ]
    bad = [i for i, (stored_array, live) in enumerate(checks) if stored_array.tobytes() != live.tobytes()]
    if bad:
        pytest.fail(f"ng={ng}: {len(bad)} of {len(checks)} hemispheric quantities differ from the stored bytes")
    for key in (f.key for f in trace_faces(mesh)):
        summand = trace.summand(key)
        if tuple(summand.labels) != ("angular", "energy", "spatial"):
            pytest.fail(f"summand {key} has labels {summand.labels}")
        angular = summand.factor("angular")
        if tuple(angular.axis.shape) != (2,) or not np.array_equal(np.asarray(angular.axis.form.weights), np.ones(2)):
            pytest.fail(f"summand {key}: the angular axis is not the two-point Diag(1)")


def test_the_hemispheric_builder_calls_no_pushforward_and_no_half_range() -> None:
    from orpheus.numerics import trace as trace_module

    tree = ast.parse(Path(trace_module.__file__).read_text())
    fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "hemispheric_trace")
    called = {getattr(c.func, "id", getattr(c.func, "attr", "")) for c in ast.walk(fn) if isinstance(c, ast.Call)}
    forbidden = {name for name in called if "pushforward" in name or name == "half_range"}
    if forbidden:
        pytest.fail(f"hemispheric_trace calls {sorted(forbidden)}")
    if "_face_summand" not in called:
        pytest.fail("the control failed: hemispheric_trace does not call _face_summand")


def test_the_face_weight_is_the_face_measure() -> None:
    """A face of measure other than 1 (cart2d: the transverse widths) has the weights ``1 (angular) x 1 (energy) x A_f`` along its spatial slot, written here by hand."""
    from orpheus.numerics.trace import hemispheric_trace
    from orpheus.transport.phase_spaces import trace_faces

    mesh = g.cart2d()
    faces = tuple(trace_faces(mesh))
    trace = hemispheric_trace(faces, g.energy_factor(mesh))
    unit = [face.key for face in faces if np.all(np.asarray(face.measure) == 1.0)]
    if unit:
        pytest.fail(f"the control is inert: faces {unit} have unit measure")
    for face in faces:
        summand = trace.summand(face.key)
        expected = np.broadcast_to(np.asarray(g.hand_face_area_cart2d_like(mesh, face.key)).reshape(-1), (2, mesh.ng, int(np.prod(face.cell_shape)))).reshape(-1)
        live = np.ascontiguousarray(summand.metric_diagonal()).reshape(-1)
        if live.tobytes() != np.ascontiguousarray(expected).tobytes():
            pytest.fail(f"{face.key}: the summand's weights are not the face measure A_f")
