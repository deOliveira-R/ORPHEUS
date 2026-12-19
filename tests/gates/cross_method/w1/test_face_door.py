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
    # The three spellings the first scan missed, and a loop over a section's axes reading a direction array (one each).
    assert dw.scan_dw10(_planted("def f(q, face):\n    nodes = q.nodes\n    return nodes[:, face.axis]\n")).count == 1
    assert dw.scan_dw10(_planted("def f(q, face):\n    return q.axis_cosines(face.axis)\n")).count == 1
    assert dw.scan_dw10(_planted("def f(face):\n    return mirror_motion(AXIS_NAMES[face.axis], 3)\n")).count == 1
    assert dw.scan_dw10(_planted("def f(p):\n    mu = _direction_cosines(p)\n    for a in p.reflective_axes:\n        mu[:, a] *= -1\n")).count == 1
    # A face's letter read off its axis is a frame read anywhere but the face's own module, whose name is that letter.
    letter = "def f(face):\n    return AXIS_NAMES[face.axis] + 'min'\n"
    assert dw.scan_dw10(_planted(letter)).count == 1
    assert dw.scan_dw10(_planted(letter, dw.FACE_MODULE)).count == 0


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
    if __debug__:  # the face record's refusal of a name is a misuse check (the strip-verified pair is below)
        face = problem.faces[0]
        with pytest.raises(TypeError, match="is not a Face"):
            FaceSpec(key=face.key.name, cell_shape=face.cell_shape, measure=face.measure, positions=face.positions, space=face.space)
    with pytest.raises(TypeError, match="Binding: 'xmax' is not a Face"):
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


# ---- a face on a wall of the chamber, and the refusals of the face record ------------------------------------------------

def _record(key: Face, positions, space, cell_shape=()):
    measure = np.ones(cell_shape) if cell_shape else np.array(1.0)
    return FaceSpec(key=key, cell_shape=cell_shape, measure=measure, positions=np.asarray(positions, dtype=float), space=space)


def test_the_section_says_whether_a_face_at_a_coordinate_lies_on_a_wall() -> None:
    """The one rule, a verb of the section: a face lies on a wall of the chamber iff it is a wall face of the section and its
    coordinate is 0. The solid and the hollow radial bodies and the (r, z) section have the wall ``xmin``; the Cartesian
    sections have none. The domain's inventory reads the same verb: the solid sphere has ``xmax`` alone, the hollow one both.
    First red at c49dba1ad: the section had no such verb."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.domain import orbit_space_of
    from orpheus.geometry.region_partition import Box

    sphere = orbit_space_of(CoordSystem.SPHERICAL, 1).section
    assert sphere.on_wall(Face(0, -1), 0.0)
    assert not sphere.on_wall(Face(0, -1), 0.5)
    assert not sphere.on_wall(Face(0, +1), 0.0)
    assert orbit_space_of(CoordSystem.CYLINDRICAL, 2).section.on_wall(Face(0, -1), 0.0)
    assert not orbit_space_of(CoordSystem.CYLINDRICAL, 2).section.on_wall(Face(1, -1), 0.0)
    assert not orbit_space_of(CoordSystem.CARTESIAN, 1).section.on_wall(Face(0, -1), 0.0)
    from orpheus.geometry.domain import face_inventory

    space = orbit_space_of(CoordSystem.SPHERICAL, 1)
    assert face_inventory(space, Box((0.0,), (1.0,))) == (Face(0, +1),)
    assert face_inventory(space, Box((0.5,), (1.0,))) == (Face(0, -1), Face(0, +1))


def test_a_face_record_on_a_wall_of_the_chamber_is_refused_and_one_off_it_is_admitted() -> None:
    """A face that lies on a wall of the chamber is an interior point of the orbit space and not a face of it: the pole of a
    solid sphere and the axis ``xmin`` of a solid (r, z) section are refused, the inner face of a hollow sphere (at r = 0.5)
    and the axial faces of the (r, z) section at z = 0 are admitted. Mutation: the predicate reduced to ``key in
    wall_faces`` refuses the hollow sphere's inner face. First red at c49dba1ad: the pole was admitted."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.domain import orbit_space_of

    sphere = orbit_space_of(CoordSystem.SPHERICAL, 1)
    with pytest.raises(ValueError, match="lies on a wall of the chamber"):
        _record(Face(0, -1), [[0.0]], sphere)
    assert _record(Face(0, -1), [[0.5]], sphere).key == Face(0, -1)
    rz = orbit_space_of(CoordSystem.CYLINDRICAL, 2)
    with pytest.raises(ValueError, match="lies on a wall of the chamber"):
        _record(Face(0, -1), [[0.0, 0.5], [0.0, 1.5]], rz, (2,))
    assert _record(Face(1, -1), [[0.5, 0.0], [1.5, 0.0]], rz, (2,)).key == Face(1, -1)


def test_each_refusal_of_the_face_record_names_its_offender() -> None:
    """Each refusal of a face record names its offender, the face, by its name: a face off the section (``Face(2, +1)`` on
    the 2-D (x, y) section), positions of the wrong width, the wall face of the test above, a bool cell extent, a zero
    extent, a measure of the wrong shape and a non-finite position (the non-positive measure is a misuse check under
    ``if __debug__:``, gated in ``tests/gates/cross_method/w1/test_trace_selectors.py``). First red at c49dba1ad: the wall
    face was admitted. Each refusal removed in turn reddens this test (the battery ``facespec_drop_<k>``)."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.domain import orbit_space_of

    xy = orbit_space_of(CoordSystem.CARTESIAN, 2)
    with pytest.raises(ValueError, match=r"the face's axis 2 is not an axis of the 2-dimensional section"):
        _record(Face(2, +1), [[0.5, 0.5]], xy, (1,))
    with pytest.raises(ValueError, match=r"positions has shape \(1, 3\), expected \(1, 2\)"):
        _record(Face(1, +1), [[0.5, 1.0, 0.0]], xy, (1,))
    with pytest.raises(ValueError, match="xmin lies on a wall of the chamber"):
        _record(Face(0, -1), [[0.0]], orbit_space_of(CoordSystem.CYLINDRICAL, 1))
    slab = orbit_space_of(CoordSystem.CARTESIAN, 1)
    with pytest.raises(TypeError, match=r"FaceSpec xmax: a cell extent is an integer and not a bool"):
        FaceSpec(Face(0, +1), (True,), np.ones(1), np.ones((1, 1)), space=slab)
    with pytest.raises(ValueError, match=r"FaceSpec xmax: cell_shape must be positive extents, got \(0,\)"):
        FaceSpec(Face(0, +1), (0,), np.ones((0,)), np.zeros((0, 1)), space=slab)
    with pytest.raises(ValueError, match=r"FaceSpec xmax: measure has shape \(2,\), expected the cell shape \(1,\)"):
        FaceSpec(Face(0, +1), (1,), np.ones(2), np.ones((1, 1)), space=slab)
    with pytest.raises(ValueError, match="FaceSpec xmax: measure and positions must be finite"):
        _record(Face(0, +1), [[np.inf]], slab, (1,))


@pytest.mark.skipif(not __debug__, reason="the refusal of a value that is not a Face is a misuse check under if __debug__:")
def test_a_value_that_is_not_a_face_is_refused_by_the_one_check_in_both_records() -> None:
    """The face record, the pairing and the section's normal refuse a name in place of a face by the one misuse check (one
    message, naming the caller)."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.deck import FacePairing
    from orpheus.geometry.domain import orbit_space_of
    from orpheus.geometry.transformation import mirror_motion

    slab = orbit_space_of(CoordSystem.CARTESIAN, 1)
    with pytest.raises(TypeError, match="FaceSpec: 'xmax' is not a Face"):
        _record("xmax", [[1.0]], slab)  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="FacePairing: 'xmax' is not a Face"):
        FacePairing("xmax", "xmax", mirror_motion("x", 3), slab.section)  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="Section.normal: 'xmax' is not a Face"):
        slab.section.normal("xmax")  # type: ignore[arg-type]


@pytest.mark.skipif(__debug__, reason="strip-verified companion: under -O the misuse check is compiled out")
def test_under_minus_o_the_misuse_check_of_the_face_record_is_compiled_out() -> None:
    """The companion: under ``python -O`` the check is gone, so the type checker is the witness (it reads ``key: Face``)."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.domain import orbit_space_of

    with pytest.raises(AttributeError):
        _record("xmax", [[1.0]], orbit_space_of(CoordSystem.CARTESIAN, 1))  # type: ignore[arg-type]


def test_the_refusal_of_a_value_that_is_not_a_face_is_spelled_once() -> None:
    """One helper spells the refusal; the input boundaries (the roles of a mesh, a binding, the roles of a domain) call it
    unconditionally and read the same message. First red at c49dba1ad: six spellings, three exception types."""
    from orpheus.geometry import face as face_module
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.domain import Domain
    from orpheus.mesh.face_roles import FaceRoles

    assert callable(face_module.require_face)
    with pytest.raises(TypeError, match="Domain.roles: 'xmin' is not a Face"):
        Domain.from_thicknesses(coord=CoordSystem.CARTESIAN, thicknesses=(1.0,), mat_ids=(0,), roles={"xmin": 0, "xmax": 0})  # type: ignore[dict-item]
    from orpheus.geometry.region_partition import Box

    with pytest.raises(TypeError, match="the mesh: 'xmin' is not a Face"):
        FaceRoles.over(Box((0.0,), (1.0,)), {"xmin": 0, "xmax": 0}, "the mesh", coord=CoordSystem.CARTESIAN)
    sources = {p: (REPO_ROOT / p).read_text() for p in ("orpheus/geometry/deck.py", "orpheus/numerics/trace.py", "orpheus/mesh/face_roles.py",
                                                         "orpheus/transport/boundary_conditions/binding.py", "orpheus/geometry/domain.py",
                                                         "orpheus/geometry/spatial_group.py")}
    def refuses_a_non_face(node: ast.AST) -> bool:
        """``if not isinstance(<x>, Face): raise ...``, the refusal spelled in place."""
        test = node.test if isinstance(node, ast.If) else None
        return (isinstance(test, ast.UnaryOp) and isinstance(test.op, ast.Not) and isinstance(test.operand, ast.Call)
                and ast.unparse(test.operand).startswith("isinstance(") and ast.unparse(test.operand).endswith(", Face)")
                and any(isinstance(n, ast.Raise) for n in node.body))

    assert refuses_a_non_face(ast.parse("if not isinstance(k, Face):\n    raise TypeError(k)\n").body[0])  # X1
    spelled = {p for p, s in sources.items() if any(refuses_a_non_face(n) for n in ast.walk(ast.parse(s)))}
    assert not spelled, spelled


# ---- messages print a face's name ------------------------------------------------------------------------------------

def _repr_sites(source: str) -> list[int]:
    """The message sites printing a face by its representation: a ``!r`` conversion of a bare face (a name or attribute
    ``face``/``partner``), outside a ``__repr__``, and a name sort of faces (``sorted(<x>.name for <x> in ...)`` or
    ``sorted(str(<x>) for <x> in ...)``, ``<x>`` one of ``face``, ``f``, ``held``, the names the tree gives a face)."""
    import re

    tree = ast.parse(source)
    in_repr = {id(n) for fn in ast.walk(tree) if isinstance(fn, ast.FunctionDef) and fn.name == "__repr__" for n in ast.walk(fn)}
    found = []
    for node in ast.walk(tree):
        if isinstance(node, ast.FormattedValue) and id(node) not in in_repr:
            segment = ast.get_source_segment(source, node.value) or ""
            if node.conversion == ord("r") and re.fullmatch(r"(?:\w+\.)*(?:face|partner)", segment):
                found.append(node.lineno)
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "sorted" and node.args:
            segment = ast.get_source_segment(source, node.args[0]) or ""
            if re.match(r"\(?(?:(face|f|held)\.name|str\((face|f|held)\)) for (face|f|held) in", segment):
                found.append(node.lineno)
    return found


def test_a_message_prints_a_face_by_its_name_and_lists_faces_in_their_order() -> None:
    """No message prints ``Face(axis=..., sign=...)``: a face is printed by its text (its name) and a list of faces is
    sorted by the face's own order. X1: a planted ``{face!r}`` and a planted name sort are two sites. First red at
    c49dba1ad: 11 representation sites and 9 name sorts."""
    planted = 'def f(face, faces):\n    raise ValueError(f"{face!r} {sorted(f.name for f in faces)}")\n'
    assert len(_repr_sites(planted)) == 2
    sites = {str(p.relative_to(REPO_ROOT)): _repr_sites(p.read_text()) for p in sorted((REPO_ROOT / "orpheus").rglob("*.py"))}
    found = {p: lines for p, lines in sites.items() if lines}
    assert not found, found


# ---- the adapters take the orbit space -----------------------------------------------------------------------------

def test_the_face_adapters_take_the_orbit_space_and_the_domain_reads_the_word_only_to_pose_one() -> None:
    """``face_inventory`` and ``why_faces_differ`` take an orbit space; in ``domain.py`` the coordinate word is read only by
    :func:`orbit_space_of` and the factories of :class:`Domain`. First red at c49dba1ad: both adapters took the word."""
    import inspect

    from orpheus.geometry import domain

    for fn in (domain.face_inventory, domain.why_faces_differ):
        assert list(inspect.signature(fn).parameters)[0] == "space", fn
    source = (REPO_ROOT / "orpheus/geometry/domain.py").read_text()
    tree = ast.parse(source)
    readers = set()
    for qual, fn in dw.functions(tree):
        if any(isinstance(n, ast.Name) and n.id == "CoordSystem" for n in ast.walk(fn)):
            readers.add(qual)
    factories = {"Domain.slab", "Domain.cylinder", "Domain.sphere", "Domain.uniform_boundary", "Domain.from_thicknesses",
                 "Domain.wigner_seitz_pin_cell", "Domain.pwr_slab_half_cell", "Domain.interval", "_interval_parts"}
    # the door, the plane's orbit space (the one read a periodic cell makes) and the tagged reverse read
    doors = {"orbit_space_of", "_plane", "coordinate_word"}
    assert readers <= factories | doors, readers - factories - doors


def test_the_axis_roles_are_keyed_by_the_inventory_of_the_domain_rule() -> None:
    """The roles of an axis tuple are keyed by the faces of :func:`face_inventory` of their orbit space and box, in that
    order, on the five carriers (slab, solid sphere, hollow sphere, 2-D, 3-D): one rule of the faces of a box."""
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.geometry.domain import face_inventory, orbit_space_of
    from orpheus.geometry.region_partition import Box
    from orpheus.mesh.axis import AxisCoord, AxisMesh, RadialAxisMesh, coord_system, roles_of_axes

    slab = AxisMesh(edges=[0.0, 1.0], role_low=0, role_high=1)
    carriers = [
        (slab,),
        (RadialAxisMesh(edges=[0.0, 1.0], coord=AxisCoord.RADIAL_SPHERICAL, role_outer=0),),
        (RadialAxisMesh(edges=[0.5, 1.0], coord=AxisCoord.RADIAL_SPHERICAL, role_outer=0, role_inner=1),),
        (slab, AxisMesh(edges=[0.0, 2.0], role_low=MirrorDeck(), role_high=0)),
        (slab, slab, AxisMesh(edges=[0.0, 3.0], role_low=0, role_high=0)),
    ]
    for axes in carriers:
        box = Box(tuple(float(a.edges[0]) for a in axes), tuple(float(a.edges[-1]) for a in axes))
        assert tuple(roles_of_axes(axes)) == face_inventory(orbit_space_of(coord_system(axes), len(axes)), box), axes
