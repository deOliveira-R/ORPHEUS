r"""``trace_faces`` is the one spelling of the traced-face list both trace spaces read (layer DAG Phase 4).

Before Phase 4 the list ``[(face_name, face_shape) for label in face_labels(axes)]`` was spelled twice, in
``SNProblem.boundary_face_layout`` and ``DiffusionMesh._init_core``: a twin. Its retirement makes the mesh function
load-bearing (``retirement-audit`` D.18). The list is now read from the structured mesh by ``trace_faces``, which takes its labels from ``trace_face_labels``;
the axis-tuple ``trace_face_shapes`` has no production caller and retires with the axes. This file is the witness of the one list, two ways:

* the ROUTE: a decoy list (the honest one reversed) installed on ``orpheus.transport.phase_spaces`` moves a freshly
  posed SN slab's traced faces (``SNProblem.faces``), and an activation counter proves that the diffusion pose called it too. Both trace sums
  pack their summands in the canonical order of the face keys, so neither sum moves: the diffusion trace's labels read the canonical order under the decoy.
  A second decoy drops a face from the list ``phase_spaces.trace_faces`` returns: under it the SN angular trace's labels and the diffusion scalar
  trace's labels both read the shortened list (built through ``angular_trace_space`` and ``scalar_trace_space`` on the mesh, since a problem or a
  diffusion mesh may refuse a shortened face list at its binding), so the traces' content comes from the one list and not only the call;
  without the decoy both read the full list. The control leg (no decoy) keeps the honest order;
* the CENSUS: over ``orpheus/`` (AST), the face-layout and trace-space builders are called only where the list has its
  one reader: ``trace_space`` and ``hemispheric_trace`` at 1 site each, all in ``orpheus/transport/phase_spaces.py``; ``CoproductLayout.from_named_shapes`` (the retired ``angular_face_layout`` was its one caller, N06 W54), ``for_faces`` and ``from_quadrature_and_layout`` are called nowhere. Positive control: the census finds ``phase_spaces.py``'s ``trace_space`` call.

Cross-method because it poses both an SN problem and a diffusion mesh.
"""
from __future__ import annotations

import ast
import pathlib

import pytest

import orpheus
from orpheus.diffusion import DiffusionMesh
from orpheus.numerics.quadrature import Quadrature
from orpheus.sn.problem import SNProblem
from orpheus.transport import phase_spaces
from tests.gates.transport import _phase_space_cases as cases
from orpheus.geometry.face import Face

pytestmark = pytest.mark.foundation

ORPHEUS_ROOT = pathlib.Path(orpheus.__file__).resolve().parent


def _poses():
    mm = cases.slab()
    mesh = cases.carried_mesh(mm)
    sn = SNProblem(mesh, Quadrature.gauss_legendre(4), mm.materials)
    diffusion = DiffusionMesh(mesh, mm.materials)
    scalar_layout = diffusion.scalar_trace.layout
    if scalar_layout is None:
        pytest.fail("the diffusion scalar trace carries no face layout")
    return [face.key for face in sn.faces], list(scalar_layout.blocks)


def test_the_control_poses_read_the_honest_order() -> None:
    angular, scalar = _poses()
    if angular != [Face(0, -1), Face(0, +1)] or scalar != [Face(0, -1), Face(0, +1)]:
        pytest.fail(f"control: the slab traces read {angular} and {scalar}")


@pytest.mark.rests_on("tests/gates/mesh/test_trace_face_shapes.py::test_the_traced_faces_are_the_hand_inventory", "tests/gates/cross_method/test_one_traced_face_list.py::test_the_control_poses_read_the_honest_order")
def test_both_traces_move_with_the_one_list(monkeypatch: pytest.MonkeyPatch) -> None:
    honest = phase_spaces.trace_face_labels
    calls = []

    def decoy(mesh):
        calls.append(mesh.ndim)
        return tuple(reversed(honest(mesh)))

    monkeypatch.setattr(phase_spaces, "trace_face_labels", decoy)
    angular, scalar = _poses()
    if not calls:
        pytest.fail("activation: neither pose called the list through phase_spaces")
    if angular != [Face(0, +1), Face(0, -1)]:
        pytest.fail(f"the SN angular faces did not move with the list: {angular}")
    if scalar != [Face(0, -1), Face(0, +1)]:
        pytest.fail(f"the diffusion scalar trace is not packed in the canonical order of the face keys under the decoy: {scalar}")
    mm = cases.slab()
    before = len(calls)
    DiffusionMesh(cases.carried_mesh(mm), mm.materials)
    if len(calls) == before:
        pytest.fail("activation: the diffusion pose did not read the list through phase_spaces")


def test_both_traces_read_the_list_trace_faces_returns(monkeypatch: pytest.MonkeyPatch) -> None:
    from orpheus.transport.spatial import DiamondDifference

    mm = cases.slab()
    quadrature = Quadrature.gauss_legendre(4)

    def labels():
        return list(phase_spaces.angular_trace_space(mm, quadrature, DiamondDifference()).summand_labels), list(phase_spaces.scalar_trace_space(mm).summand_labels)

    if labels() != ([Face(0, -1), Face(0, +1)], [Face(0, -1), Face(0, +1)]):
        pytest.fail(f"control: the full list reads {labels()}")
    honest = phase_spaces.trace_faces
    monkeypatch.setattr(phase_spaces, "trace_faces", lambda mesh: honest(mesh)[:1])
    angular, scalar = labels()
    if angular != [Face(0, -1)] or scalar != [Face(0, -1)]:
        pytest.fail(f"with a face dropped from the list the angular trace reads {angular} and the scalar trace {scalar}, expected ['xmin'] both")


_BUILDERS = ("from_named_shapes", "for_faces", "from_quadrature_and_layout", "trace_space", "hemispheric_trace")
_EXPECTED = {
    "from_named_shapes": set(),
    "for_faces": set(),
    "from_quadrature_and_layout": set(),
    "trace_space": {"transport/phase_spaces.py"},
    "hemispheric_trace": {"transport/phase_spaces.py"},
}


def _call_sites() -> dict[str, list[str]]:
    sites: dict[str, list[str]] = {name: [] for name in _BUILDERS}
    files = sorted(ORPHEUS_ROOT.rglob("*.py"))
    if len(files) < 100:
        pytest.fail(f"the census read {len(files)} files under {ORPHEUS_ROOT}")
    for path in files:
        for node in ast.walk(ast.parse(path.read_text())):
            if isinstance(node, ast.Call):
                name = node.func.attr if isinstance(node.func, ast.Attribute) else node.func.id if isinstance(node.func, ast.Name) else None
                if name in _BUILDERS:
                    sites[name].append(path.relative_to(ORPHEUS_ROOT).as_posix())
    return sites


def test_the_trace_builders_are_called_only_beside_the_one_list() -> None:
    sites = _call_sites()
    if "transport/phase_spaces.py" not in sites["trace_space"]:
        pytest.fail("positive control: the census does not find phase_spaces' own trace_space call")
    for name, expected in _EXPECTED.items():
        if set(sites[name]) != expected or len(sites[name]) != len(expected):
            pytest.fail(f"{name} is called at {sorted(sites[name])}; the one-list sites are {sorted(expected)}")
