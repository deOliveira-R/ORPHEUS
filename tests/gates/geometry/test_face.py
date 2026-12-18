r"""The typed face and the one home of the axis letters (U1 of the geometry wave; gates G1a and G1b).

A face of a box is named by an axis index and an outward sign, :class:`orpheus.geometry.face.Face`, a plain frozen
dataclass compared by value. The letters ``x``, ``y``, ``z`` name the position of a section coordinate, and their one
table lives in :mod:`orpheus.geometry.coord`, imported by :mod:`orpheus.geometry.face` (the lowest module every user
of a letter already imports, so ``coord`` imports nothing from the face module). The one door from a face name to a face
is :meth:`Face.parse <orpheus.geometry.face.Face.parse>`; the word-keyed helpers of the retired ``orpheus.geometry.faces``
(``face_name``, ``face_normal``, ``face_opposite``) were the second door and are gone (G11b).

Every name the unit mints is imported inside the test bodies, so the file collects before the unit lands. Both gates
are interpreter class U: every refusal is an unconditional ``raise`` and every assertion is a plain ``assert`` in a
collected test module, so ``python -O`` and the plain interpreter read the same.

* G1a ``test_the_face_*``: round trip of the six names, their order, the derived ``FACE_NAMES``, the refusals, the
  involution of ``opposite``, value equality and hash. First red: the import (``orpheus.geometry.face`` does not exist).
  Mutation: drop the sign flip in ``opposite``; ``test_opposite_is_an_involution_on_the_same_axis`` reddens.
* G1b ``test_the_axis_letters_*``: one object in ``coord`` and ``face``, and no import of a face module in
  ``coord.py``. First red: ``coord.py`` has no ``AXIS_NAMES`` today. Mutation: a second tuple in ``face.py``; the
  identity reddens.

Every test is ``foundation``; claim kind THEOREM (laws of a two-integer value type and one definition site).
"""

from __future__ import annotations

import ast
import dataclasses
import pathlib

import pytest

_SIX = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
_COORD = pathlib.Path(__file__).resolve().parents[3] / "orpheus" / "geometry" / "coord.py"
_HERE = "tests/gates/geometry/test_face.py::"


@pytest.mark.foundation
def test_the_face_names_round_trip_and_come_in_the_stated_order() -> None:
    from orpheus.geometry.face import FACE_NAMES, Face

    faces = Face.all()
    assert isinstance(faces, tuple) and len(faces) == 6
    assert tuple(f.name for f in faces) == _SIX
    assert FACE_NAMES == tuple(f.name for f in Face.all())
    for s in _SIX:
        assert Face.parse(s).name == s
    for f in faces:
        assert Face.parse(f.name) == f
    # the letter is the section coordinate's position, the sign is the outward direction
    assert [(f.axis, f.sign) for f in faces] == [(0, -1), (0, 1), (1, -1), (1, 1), (2, -1), (2, 1)]


@pytest.mark.foundation
def test_the_faces_are_ordered_as_their_inventory_and_read_as_their_names() -> None:
    """A face owns its order: ``sorted`` of any faces is the order of ``Face.all()`` (the axis first, the ``-1`` face first),
    from every starting order, and the text of a face is its name. The name order differs (``xmax`` sorts before ``xmin``),
    so a sort that read the names would fail the first assertion. First red at 20a49bbb3: a face was not orderable
    (``TypeError``)."""
    from orpheus.geometry.face import Face

    faces = Face.all()
    assert sorted(faces) == list(faces)
    assert sorted(reversed(faces)) == list(faces)
    assert sorted(faces, key=lambda f: f.name) != list(faces)  # X1: the name order is another order
    assert Face(0, -1) < Face(0, +1) < Face(1, -1)
    assert [str(f) for f in faces] == [f.name for f in faces]


@pytest.mark.foundation
@pytest.mark.parametrize("bad", ["xmid", "inner", "outer", "", "XMIN", "x", "xmin "])
def test_the_parse_edge_refuses_every_other_string(bad: str) -> None:
    from orpheus.geometry.face import Face

    with pytest.raises(ValueError, match=r"^Unknown face name"):
        Face.parse(bad)


@pytest.mark.foundation
@pytest.mark.parametrize("axis, sign", [(3, 1), (0, 0), (-1, 1), (0, 2), (1, -2), (True, 1), (0, True), (1.0, 1), (0, 1.0), ("1", 1)])
def test_the_constructor_refuses_a_non_face(axis: int, sign: int) -> None:
    from orpheus.geometry.face import Face

    with pytest.raises((ValueError, TypeError)):
        Face(axis, sign)  # type: ignore[arg-type]


@pytest.mark.foundation
@pytest.mark.parametrize("axis, sign", [(True, 1), (0, True), (1.0, 1), (0, 1.0), (0.7, 1)])
def test_the_type_refusal_is_a_type_error(axis: object, sign: object) -> None:
    from orpheus.geometry.face import Face

    with pytest.raises(TypeError):
        Face(axis, sign)  # type: ignore[arg-type]


@pytest.mark.foundation
def test_a_numpy_integer_is_a_face_and_is_stored_as_an_int() -> None:
    import numpy as np

    from orpheus.geometry.face import Face

    f = Face(np.int64(1), np.int64(-1))
    assert f == Face(1, -1) and hash(f) == hash(Face(1, -1)) and type(f.axis) is int and type(f.sign) is int
    assert Face(np.int64(1), np.int64(1)).name == "ymax"


@pytest.mark.foundation
@pytest.mark.rests_on(_HERE + "test_the_face_names_round_trip_and_come_in_the_stated_order")
def test_opposite_is_an_involution_on_the_same_axis() -> None:
    from orpheus.geometry.face import Face

    for f in Face.all():
        assert f.opposite != f
        assert f.opposite.sign == -f.sign
        assert f.opposite.axis == f.axis
        assert f.opposite.opposite == f


@pytest.mark.foundation
@pytest.mark.rests_on(_HERE + "test_the_face_names_round_trip_and_come_in_the_stated_order")
def test_a_face_is_a_frozen_value_compared_by_value() -> None:
    from orpheus.geometry.face import Face
    from orpheus.values.content import ContentIdentity

    a, b = Face(1, -1), Face.parse("ymin")
    assert a == b and hash(a) == hash(b) and a is not b
    assert len({Face(0, 1), Face(0, 1), Face(0, -1)}) == 2
    assert dataclasses.is_dataclass(Face) and Face.__dataclass_params__.frozen  # type: ignore[attr-defined]
    with pytest.raises(dataclasses.FrozenInstanceError):
        a.axis = 2  # type: ignore[misc]
    # a plain value: no roster entry, no content-identity base (R12)
    assert not issubclass(Face, ContentIdentity)


@pytest.mark.foundation
def test_the_axis_letters_are_one_object_in_coord_and_face() -> None:
    import importlib.util

    from orpheus.geometry import coord, face

    assert face.AXIS_NAMES is coord.AXIS_NAMES
    assert coord.AXIS_NAMES == ("x", "y", "z")
    assert dict(coord.AXIS_INDEX) == {"x": 0, "y": 1, "z": 2}
    # the word-keyed face module retired: FACE_NAMES has one definition, in face.py
    assert importlib.util.find_spec("orpheus.geometry.faces") is None
    assert face.FACE_NAMES == tuple(f.name for f in face.Face.all())


def _imports_a_face_module(source: str) -> list[str]:
    """The imported module paths in ``source`` whose last segment is ``face`` or ``faces`` (also ``from . import faces``)."""
    hits: list[str] = []
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, ast.Import):
            hits += [a.name for a in node.names if a.name.split(".")[-1] in ("face", "faces")]
        elif isinstance(node, ast.ImportFrom):
            mod = node.module or ""
            if mod.split(".")[-1] in ("face", "faces"):
                hits.append(mod)
            hits += [f"{mod}.{a.name}" for a in node.names if a.name in ("face", "faces")]
    return hits


@pytest.mark.foundation
def test_the_import_census_sees_each_spelling_of_a_face_import() -> None:
    """Positive control (X1): each shape the census claims to see, it sees."""
    for src in (
        "import orpheus.geometry.face",
        "import orpheus.geometry.faces as f",
        "from orpheus.geometry.faces import AXIS_NAMES",
        "from orpheus.geometry.face import Face",
        "from .face import Face",
        "from . import faces",
        "def f():\n    from orpheus.geometry.faces import face_name",
    ):
        assert _imports_a_face_module(src), src
    assert not _imports_a_face_module("import numpy as np\nfrom orpheus.values.content import encode")


@pytest.mark.foundation
@pytest.mark.rests_on(_HERE + "test_the_import_census_sees_each_spelling_of_a_face_import")
def test_coord_imports_nothing_from_the_face_modules() -> None:
    """``coord.py`` is the lower module: ``face.py`` imports the letters from it, never the reverse."""
    assert _COORD.is_file()
    assert _imports_a_face_module(_COORD.read_text(encoding="utf-8")) == []


def test_the_partner_of_a_face_is_the_decks() -> None:
    """A mirror glues a face to itself and a translation to its opposite: the partner is the deck's, read without a frame by
    the pairing and by the closure of the pairings. First red at c49dba1ad: the partner was read from a pairing minted in a
    dimension made up for it (``face.axis + 1``)."""
    from orpheus.geometry.deck import MirrorDeck, TranslationDeck
    from orpheus.geometry.face import Face

    for face in Face.all():
        assert MirrorDeck().partner(face) == face
        assert TranslationDeck().partner(face) == face.opposite
    source = (pathlib.Path(__file__).resolve().parents[3] / "orpheus" / "geometry" / "deck.py").read_text()
    closes = next(n for n in ast.walk(ast.parse(source)) if isinstance(n, ast.FunctionDef) and n.name == "check_pairings_close")
    assert "pairing_of" not in ast.unparse(closes) and "axis + 1" not in ast.unparse(closes)
