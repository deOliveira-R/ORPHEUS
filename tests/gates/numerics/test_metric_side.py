r"""The side of a dense metric pair is ``MetricSide``, not ``Face`` (U1 of the geometry wave; gates G1c and G1d).

``orpheus.numerics.metric.Face(Enum){METRIC, GRAM}`` names which of a metric and its Gram matrix a dense form states.
It is not a face of a box, and the strong name belongs to :class:`orpheus.geometry.face.Face`. The enum is renamed
``MetricSide`` and the keyword of :meth:`DenseMetric.of` ``face=`` becomes ``side=``. The content encoding names an enum
member by its class qualname and member name and a schema by the ordered part names, so the rename is visible in every
encoding that walks a ``DenseMetric`` (G1d pins that one encoding, by its bytes).

Every name the unit mints is imported inside the test bodies. Both gates are interpreter class U: the refusals are a
``TypeError`` from the signature and plain asserts in a collected test module, so ``-O`` and the plain interpreter agree.

* G1c ``test_the_rename_*``. First red: the keyword is ``face=`` and the enum ``numerics.metric.Face`` (the import of
  ``MetricSide`` fails). Mutation: keep the old keyword; ``test_the_old_keyword_is_refused`` reddens.
* G1d ``test_the_encoding_*``. First red: today's encoding carries ``stated,kernel,face`` and ``Face.GRAM``. Mutations:
  keep the class name ``Face`` (the member chunk and the qualname legs redden), or keep the part name ``"face"`` in
  ``DenseMetric.content_parts`` (the schema leg reddens).

Every test is ``foundation``; claim kind THEOREM for G1c (a naming law over the production classes), REFERENCE for
G1d (substring pins of the schema and member chunks written out here, not read off the encoder; the digest leg compares two
readings of one encoder).
"""

from __future__ import annotations

import importlib
import pkgutil

import numpy as np
import pytest

_HERE = "tests/gates/numerics/test_metric_side.py::"


def _numerics_classes_named_face() -> list[str]:
    import orpheus.numerics as numerics

    found: list[str] = []
    for info in pkgutil.walk_packages(numerics.__path__, prefix="orpheus.numerics."):
        module = importlib.import_module(info.name)
        for name, obj in vars(module).items():
            if isinstance(obj, type) and obj.__module__ == module.__name__ and obj.__qualname__ == "Face":
                found.append(f"{module.__name__}.{name}")
    return found


@pytest.mark.foundation
def test_the_rename_leaves_no_class_named_face_in_numerics() -> None:
    from orpheus.numerics import metric
    from orpheus.numerics.metric import MetricSide

    assert _numerics_classes_named_face() == []
    assert not hasattr(metric, "Face")
    assert MetricSide.__qualname__ == "MetricSide" and MetricSide.__module__ == "orpheus.numerics.metric"
    assert {m.name for m in MetricSide} == {"METRIC", "GRAM"}


@pytest.mark.foundation
def test_the_census_sees_a_class_named_face() -> None:
    """Positive control (X1): the filter above finds the geometric ``Face`` when pointed at its module."""
    import orpheus.geometry.face as face_module

    hits = [n for n, o in vars(face_module).items() if isinstance(o, type) and o.__qualname__ == "Face"]
    assert hits == ["Face"]


@pytest.mark.foundation
@pytest.mark.rests_on(_HERE + "test_the_census_sees_a_class_named_face")
def test_no_two_production_classes_share_a_qualname_now_that_the_geometric_face_exists() -> None:
    from orpheus.geometry.face import Face
    from tests.gates.test_content_identity_census import _orpheus_classes, shared_qualnames

    classes = _orpheus_classes()
    assert Face in classes, "activation: the geometric Face is in the population the census walks"
    shared = shared_qualnames(classes)
    assert "Face" not in shared, shared
    assert [c.__module__ for c in classes if c.__qualname__ == "Face"] == ["orpheus.geometry.face"]


@pytest.mark.foundation
@pytest.mark.rests_on(_HERE + "test_the_rename_leaves_no_class_named_face_in_numerics")
def test_the_new_keyword_constructs_for_both_sides() -> None:
    from orpheus.numerics.declaration import Coord
    from orpheus.numerics.metric import DenseMetric, MetricSide

    for side in MetricSide:
        m = DenseMetric.of(np.eye(2), kernel=Coord(2, ()), side=side)
        assert m.side is side


@pytest.mark.foundation
@pytest.mark.rests_on(_HERE + "test_the_new_keyword_constructs_for_both_sides")
def test_the_old_keyword_is_refused() -> None:
    from orpheus.numerics.declaration import Coord
    from orpheus.numerics.metric import DenseMetric, MetricSide

    with pytest.raises(TypeError):
        DenseMetric.of(np.eye(2), kernel=Coord(2, ()), face=MetricSide.METRIC)  # type: ignore[call-arg]
    with pytest.raises(TypeError):
        DenseMetric.of(np.eye(2), kernel=Coord(2, ()), side=MetricSide.METRIC, face=MetricSide.METRIC)  # type: ignore[call-arg]


def _gram_form():
    from orpheus.numerics.declaration import Coord
    from orpheus.numerics.metric import DenseMetric, MetricSide

    return DenseMetric.of(np.eye(2), kernel=Coord(2, ()), side=MetricSide.GRAM)


@pytest.mark.foundation
@pytest.mark.rests_on(_HERE + "test_the_new_keyword_constructs_for_both_sides")
def test_the_encoding_names_the_side_by_its_new_class_and_part_name() -> None:
    from orpheus.values.content import encode

    blob = encode(_gram_form())
    assert b"DenseMetric|v1|stated,kernel,side" in blob
    assert b"MetricSide.GRAM" in blob
    assert b"Face.GRAM" not in blob
    assert b",face" not in blob


@pytest.mark.foundation
@pytest.mark.rests_on(_HERE + "test_the_encoding_names_the_side_by_its_new_class_and_part_name")
def test_the_encoding_digest_is_the_digest_of_the_encoding() -> None:
    from orpheus.values.content import content_digest, encode
    from orpheus.values.digest import digest

    m = _gram_form()
    assert content_digest(m) == digest(encode(m))
    # the other side encodes differently, so the digest reads the side
    from orpheus.numerics.declaration import Coord
    from orpheus.numerics.metric import DenseMetric, MetricSide

    other = DenseMetric.of(np.eye(2), kernel=Coord(2, ()), side=MetricSide.METRIC)
    assert encode(other) != encode(m) and content_digest(other) != content_digest(m)
