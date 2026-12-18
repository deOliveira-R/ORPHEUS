"""The face is a typed value, and a face name enters at one door: G11b, G11c, G11d and G11e of ``.claude/plans/ontology_w6_spec.md``.

- **G11b.** ``orpheus/`` holds one ``Face`` class (DW3a), no face-name constant outside ``geometry/face.py`` (DW3b, the
  references in ``derivations/`` included) and no call of the retired name parsers ``face_normal``, ``face_name`` and
  ``face_opposite`` (DW3c). First red `[M]` at 20a49bbb3: DW3b reads 68 (57 production, 11 in ``derivations/``), DW3c
  reads 26 in 11 files.
- **G11c.** The one door from a name to a face is :meth:`Face.parse <orpheus.geometry.face.Face.parse>`: the trace's door
  holds no name parser (``_is_face`` is gone), a trace's summand is looked up by a face and never by its name, a
  :class:`~orpheus.numerics.trace.FaceSpec` refuses a name, a :class:`~orpheus.transport.boundary_conditions.Binding`
  refuses a name. First red at 20a49bbb3: ``_is_face`` parsed a name, and ``summand("xmax")`` answered.
- **G11d.** A :class:`~orpheus.numerics.trace.FaceSpec` holds its face, its cells, their measure, their positions and the
  orbit space the positions are points of, and nothing else; its normal is a property read from that orbit space's
  section. First red at 20a49bbb3: the key was a ``str`` and the record had no orbit space.
- **G11e.** No reader of a direction's component normal to a face reads it at the face's axis index (DW10). First red
  `[M]` at 20a49bbb3: 4 readers.

The scans are the done-when script's own predicates; each is shown to read a planted member first (X1).
"""
from __future__ import annotations

import ast
import dataclasses
import pathlib

import numpy as np
import pytest

from orpheus.geometry.face import Face
from orpheus.numerics.trace import FaceSpec
from tools.ontology import w6_donewhen as dw

REPO_ROOT = pathlib.Path(__file__).resolve().parents[4]


def _planted(source: str, rel: str = "orpheus/geometry/_planted.py") -> dict:
    return {rel: dw.parse_source(source)}


def test_the_scans_read_a_planted_face_name_a_planted_parser_and_a_planted_index_reader() -> None:
    """X1 for G11b and G11e: a planted ``"xmin"`` is one DW3b site, a planted ``face_normal(k)`` one DW3c site, a planted
    ``mean_axis_cosine(face.axis)`` one DW10 reader."""
    assert dw.scan_dw3b(_planted('def f():\n    return "xmin"\n')).count == 1
    assert dw.scan_dw3c(_planted("def f(k):\n    return face_normal" + "(k)\n")).count == 1
    assert dw.scan_dw10(_planted("def f(q, face):\n    return q.mean_axis_cosine(face.axis)\n")).count == 1


def test_g11b_one_face_class_and_no_face_name_outside_its_door() -> None:
    tree = dw.load_tree(REPO_ROOT)
    assert dw.scan_dw3a(tree).count == 1
    names = dw.scan_dw3b(tree)
    assert names.count == 0, [str(m) for m in names.members]
    parsers = dw.scan_dw3c(tree)
    assert parsers.count == 0, [str(m) for m in parsers.members]
    assert not (REPO_ROOT / "orpheus" / "geometry" / "faces.py").exists()


def test_g11c_the_trace_door_holds_no_name_parser() -> None:
    source = (REPO_ROOT / "orpheus" / "numerics" / "trace.py").read_text()
    defined = {node.name for node in ast.walk(ast.parse(source)) if isinstance(node, ast.FunctionDef)}
    assert "_is_face" not in defined


def test_g11c_a_name_is_not_a_face_anywhere_but_at_parse() -> None:
    from tests.gates.cross_method.w1._fixtures import sn_problem

    problem, _ = sn_problem("slab", 1)
    trace = problem.method_space.trace
    assert trace.summand_labels == (Face(0, -1), Face(0, +1))
    with pytest.raises(KeyError, match="is not a summand label"):
        trace.summand("xmax")
    assert trace.summand(Face.parse("xmax")) is trace.summand(Face(0, +1))
    with pytest.raises(KeyError, match="Unknown face"):
        problem.method_space.half_range("xmax")
    face = problem.faces[0]
    with pytest.raises(TypeError, match="FaceSpec key must be a Face"):
        FaceSpec(key=face.key.name, cell_shape=face.cell_shape, measure=face.measure, positions=face.positions, space=face.space)
    with pytest.raises(ValueError, match="are not faces"):
        dataclasses.replace(problem.binding, tags=type(problem.binding.tags)({"xmax": 1}))


def test_g11d_a_face_record_holds_its_face_its_cells_and_its_orbit_space() -> None:
    fields = tuple(f.name for f in dataclasses.fields(FaceSpec))
    assert fields == ("key", "cell_shape", "measure", "positions", "space")
    public = sorted(name for name in vars(FaceSpec) if not name.startswith("_") and name not in fields)
    assert public == ["normal"], public
    from tests.gates.cross_method.w1._fixtures import sn_problem

    problem, _ = sn_problem("box", 1)
    for face in problem.faces:
        assert isinstance(face.key, Face)
        assert face.space == problem.orbit_space
        assert face.normal == face.space.section.normal(face.key)
        assert np.asarray(face.positions).shape[1] == face.space.section.dimension


def test_g11e_no_reader_takes_the_normal_at_the_face_axis_index() -> None:
    readers = dw.scan_dw10(dw.load_tree(REPO_ROOT))
    assert readers.count == 0, [str(m) for m in readers.members]


@pytest.mark.parametrize("rule", ["level_symmetric", "lebedev"])
@pytest.mark.parametrize("ndim", [2, 3])
def test_a_reflect_list_holds_one_face_per_axis(rule: str, ndim: int) -> None:
    """Each Gauss-Seidel group of the sweep schedule reflects at most one face of each axis, so sorting its list by the face
    order and by the name order gives one list, and the order in which a group reflects cannot move a value. The rules are
    the two whose octants outflow through several faces (each face shared by several groups); every face of the box is
    specular. X1: every face is reflected by some group, and some group reflects two faces (of two axes). First red at
    20a49bbb3: the schedule's faces were names, so no face of this fixture was reflected."""
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.sn.loss_representation.sweep_schedule import SweepSchedule

    quadrature = Quadrature.level_symmetric(sn_order=8) if rule == "level_symmetric" else Quadrature.lebedev(order=11)
    walls = frozenset(face for face in Face.all() if face.axis < ndim)
    lists = [group.reflect_faces for group in SweepSchedule.gauss_seidel(ndim, quadrature.octants, walls).groups]
    assert {face for faces in lists for face in faces} == walls
    assert max(len(faces) for faces in lists) >= 2
    for faces in lists:
        assert len({face.axis for face in faces}) == len(faces), faces
        assert list(faces) == sorted(faces) == sorted(faces, key=lambda face: face.name)
