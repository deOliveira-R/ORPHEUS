r"""N12 amendment (#794), Q38: the smaller findings of the two reviews, each as a gate.

* a head of coefficients has its layout and its support (``Coefficients.layout`` and ``.support`` are required; the helper a test declares a modal head with passes both: qa ``c``, elegance ``C2``);
* an axis on points has one atom per index of its shape, counted on the DERIVED nodes (qa ``m1``: an axis on ``IndexSet("x", 5)`` of shape ``(3,)``, and a ``cells`` axis on ``EnergyGroups(4)``, constructed);
* ``Points`` keeps no alias of the caller's array (qa ``m2``: a write after construction moved a fresh ``Axis.of_measure`` of the same measure away from the old axis);
* an axis is minted with its ``formed`` keyword (a required parameter, not a refusal of ``None``), and a head of coefficients has no point subset to cut;
* the guards the reviews found untagged carry their ``ELEGANCE-DEBT[guard]`` tag, and the present-tense sentences that named the retired spellings (the five-arm origin, ``Quadrature.measure``, the stored ``level_structure``) are gone.

First reds at ``9181a511d``: every row but the last two constructs the illegal state; the prose row finds the sentences. Mutations: ``Points`` back to ``np.asarray`` (the aliasing row), the atom count back to ``given`` (the count row).
"""

from __future__ import annotations

import ast
import dataclasses
import inspect
import re
from pathlib import Path

import numpy as np
import pytest

pytestmark = pytest.mark.foundation

ROOT = Path(__file__).resolve().parents[4]


def _fail(problems: list[str]) -> None:
    if problems:
        pytest.fail("\n".join(problems))


def test_a_head_of_coefficients_has_its_layout_and_its_support() -> None:
    from orpheus.numerics.axis import BasisKind, Coefficients, Modal, VarianceChart
    from orpheus.numerics.coefficient_layout import ModeLayout
    from orpheus.numerics.index_set import IndexSet
    from tests.gates.numerics._declared_support import declared_axis

    problems = []
    for field in dataclasses.fields(Coefficients):
        if field.name in ("layout", "support") and (field.default is not dataclasses.MISSING or field.default_factory is not dataclasses.MISSING):
            problems.append(f"Coefficients.{field.name} has a default")
    layout, support = ModeLayout(np.array([1.0, 0.0]), "m"), IndexSet("m", 2)
    for what, args in (("no layout", (None, BasisKind.NODAL, support, VarianceChart.DENSITY)), ("no support", (layout, BasisKind.NODAL, None, VarianceChart.DENSITY))):
        try:
            Coefficients(*args)
            problems.append(f"Coefficients constructs with {what}")
        except TypeError:
            pass
    head = declared_axis("m", (2, 3), Modal(np.eye(1, 6)[0].reshape(2, 3)))
    if head.layout is None or head.support is None:
        problems.append("the test helper declares a modal head without its layout or its support")
    _fail(problems)


def test_the_atom_count_is_read_on_the_derived_nodes() -> None:
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.index_set import EnergyGroups, IndexSet
    from orpheus.numerics.measure import FormedIndexSet, Points
    from orpheus.numerics.metric import NoForm

    problems = []
    cases = {
        "IndexSet('x', 5) with shape (3,)": lambda: Axis("x", (3,), formed=FormedIndexSet.of(Points(None, IndexSet("x", 5)), NoForm())),
        "cells on EnergyGroups(4) with shape (3,)": lambda: Axis("cells", (3,), formed=FormedIndexSet.of(Points(None, EnergyGroups(4)), NoForm())),
    }
    for name, build in cases.items():
        try:
            build()
            problems.append(f"{name}: constructs")
        except ValueError as error:
            if "atoms" not in str(error):
                problems.append(f"{name}: the refusal does not speak of atoms: {error}")
    try:
        Axis("x", (5,), formed=FormedIndexSet.of(Points(None, IndexSet("x", 5)), NoForm()))
    except ValueError as error:
        problems.append(f"the control (5 atoms, shape (5,)) is refused: {error}")
    _fail(problems)


def test_points_keep_no_alias_of_the_callers_array() -> None:
    from orpheus.geometry.manifold import RealSpace
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.measure import DiscreteMeasure, Points

    nodes = np.array([0.25, 0.75])
    points = Points(nodes, RealSpace(1))
    problems = []
    if np.shares_memory(points.given, nodes):
        problems.append("Points shares memory with the caller's array")
    if points.given.flags.writeable:
        problems.append("Points keeps a writable array")
    measure = DiscreteMeasure(nodes=nodes, weights=np.array([0.4, 0.6]), support=RealSpace(1))
    before = Axis.of_measure(measure, "spatial")
    digest = before.content_digest
    nodes[0] = 0.5  # the caller writes after the construction
    after = Axis.of_measure(measure, "spatial")
    if after != before or after.content_digest != digest:
        problems.append("a write by the caller moved the axis a fresh mint of the same measure makes")
    _fail(problems)


def test_an_axis_is_minted_with_its_formed_and_a_head_has_no_point_subset() -> None:
    from orpheus.numerics.axis import Axis, BasisKind, Coefficients, VarianceChart
    from orpheus.numerics.coefficient_layout import ModeLayout
    from orpheus.numerics.index_set import IndexSet
    from orpheus.numerics.measure import FormedIndexSet
    from orpheus.numerics.metric import DiagonalMetric

    problems = []
    formed_parameter = inspect.signature(Axis.__init__).parameters["formed"]
    if formed_parameter.default is not inspect.Parameter.empty or formed_parameter.kind is not inspect.Parameter.KEYWORD_ONLY:
        problems.append("Axis(..., formed=) is not a required keyword-only parameter")
    try:
        Axis("x", (3,))  # type: ignore[call-arg]
        problems.append("an axis constructs without its stored object")
    except TypeError:
        pass
    head = Axis("m", (3,), formed=FormedIndexSet.of(Coefficients(ModeLayout(np.ones(3), "m"), BasisKind.NODAL, IndexSet("m", 3), VarianceChart.DENSITY), DiagonalMetric.counting((3,))))
    try:
        head.restricted((0,))
        problems.append("a head of coefficients is cut into a points axis that is no subset of its parent's index set")
    except ValueError as error:
        if "head of coefficients" not in str(error):
            problems.append(f"the refusal does not name the head: {error}")
    _fail(problems)


def _docstring_and_comment_text(node_text: str) -> str:
    return node_text


#: ``(file, function or method path, the token that must stand in its docstring or in the comment lines above its first ``raise``/``if __debug__``)``: the four guards the elegance review found untagged.
TAGGED = (
    ("orpheus/numerics/measure.py", "FormedIndexSet.__post_init__", "ELEGANCE-DEBT[guard] #803"),
    ("orpheus/numerics/quadrature/directional.py", "Quadrature._on_fibration", "ELEGANCE-DEBT[guard] #804"),
)

#: ``(file, token)``: the tags that are not on a method of a class (a class docstring, a module function, a docstring line), found by the text.
TAGGED_BY_TEXT = (
    ("orpheus/sn/mesh/method_space.py", "ELEGANCE-DEBT[guard] #805"),
    ("orpheus/sn/angular/closure.py", "ELEGANCE-DEBT[guard] #806"),
    ("orpheus/numerics/axis.py", "(#807)"),
    ("orpheus/numerics/axis.py", "SCOPE-BOUNDARY[guard] a head of coefficients is refused"),
    ("orpheus/numerics/trace.py", "SCOPE-BOUNDARY[guard] the door answers"),
)


def test_the_guards_the_review_found_untagged_are_tagged_or_gone() -> None:
    from orpheus.numerics.axis import Axis

    problems = []
    for rel, path, token in TAGGED:
        text = (ROOT / rel).read_text()
        tree = ast.parse(text)
        owner, _, name = path.partition(".")
        found = None
        for node in ast.walk(tree):
            if isinstance(node, ast.ClassDef) and node.name == owner:
                for child in node.body:
                    if isinstance(child, ast.FunctionDef) and child.name == name:
                        found = ast.get_source_segment(text, child)
        if found is None:
            problems.append(f"{path} not found in {rel}")
        elif token not in found:
            problems.append(f"{path} carries no {token}")
    for rel, token in TAGGED_BY_TEXT:
        if token not in (ROOT / rel).read_text():
            problems.append(f"{rel} carries no {token!r}")
    axis_init = inspect.getsource(Axis.__init__)
    if "raise" in axis_init:
        problems.append("Axis.__init__ still refuses by hand (the required keyword makes the refusal unspellable)")
    _fail(problems)


#: The present-tense sentences the reviews found naming a retired spelling (elegance A11, qa m8): ``(file, regex that must not match)``.
STALE = (
    ("orpheus/numerics/quadrature/rules_sphere.py", r"stores it on\s+the ``level_structure`` field"),
    ("orpheus/numerics/quadrature/rules_sphere.py", r"holds the :class:`LevelStructure` on its ``level_structure`` field"),
    ("orpheus/numerics/quadrature/rules_product.py", r"on its ``level_structure`` field for hot-path access"),
    ("orpheus/numerics/quadrature/registry.py", r"whose ``level_structure`` rides with the measure"),
    ("orpheus/numerics/factor.py", r"the index set, its form and its origin"),
    ("orpheus/sn/problem.py", r"its boundary trace, from which its quadrature"),
    ("orpheus/sn/mesh/method_space.py", r"a trace of another face list[^.]*cannot be passed"),
    ("orpheus/transport/fields/_bases.py", r"factor minted from a quadrature"),
    ("orpheus/numerics/frame_faces.py", r"frame\.measure is q\.measure"),
    ("tests/gates/numerics/test_measure_phase.py", r"is stored on the rule"),
    ("tests/gates/numerics/test_heads_on_the_axis.py", r"is read from the origin"),
    ("tests/gates/transport/spatial/test_cell_basis_head.py", r"origin ``FromBasis``"),
    ("tests/gates/numerics/test_axis_generator.py", r"the record is\s+``Axis\.origin``"),
    ("tests/gates/numerics/test_registry_rule_list.py", r"``cls\(measure="),
    ("tests/gates/transport/test_material_mesh.py", r"stays\s+``Declared``"),
    ("tests/gates/numerics/test_unit_chart.py", r"depends on the axis's origin"),
)


def test_no_present_tense_sentence_names_a_retired_spelling() -> None:
    problems = []
    probe = "stores it on\nthe ``level_structure`` field"
    if not re.search(STALE[0][1], probe):
        problems.append("CENSUS BROKEN: the first pattern is blind to its own known member")
    for rel, pattern in STALE:
        if re.search(pattern, (ROOT / rel).read_text()):
            problems.append(f"{rel}: still matches {pattern!r}")
    _fail(problems)


def test_the_index_set_key_tells_two_labels_apart_on_any_host() -> None:
    r"""qa m5: of the wider set the dropped-``label`` mutation of ``Axis.index_set_key`` reddened only the host-keyed digest record; this row reads it on any host.

    Two axes on the same points and the same shape that differ only in their label have different keys, and a cut of each keeps the difference (a cut is keyed on its parent's key). Mutation: ``label`` removed from the parts
    of ``index_set_key`` (``part[0] not in ("form", "label")``) reds this row at both asserts.
    """
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.measure import DiscreteMeasure
    from orpheus.geometry.manifold import RealSpace

    measure = DiscreteMeasure(nodes=np.array([0.25, 0.5, 0.75]), weights=np.array([0.2, 0.5, 0.3]), support=RealSpace(1))
    first, second = Axis.of_measure(measure, "left"), Axis.of_measure(measure, "right")
    problems = []
    if first.index_set_key == second.index_set_key:
        problems.append("two labels, one index-set key")
    if first.restricted((0, 2)).index_set_key == second.restricted((0, 2)).index_set_key:
        problems.append("two labels, one index-set key after a cut")
    _fail(problems)


def test_the_aliases_are_retired_the_narrowing_has_its_own_name_and_the_four_doors_refuse_in_one_voice() -> None:
    """Elegance item g and Q36 clause e, C5: ``Quadrature.level_structure`` and ``folded_by`` were aliases of ``levels`` and ``index_set.fold`` (0 and 4 readers outside the aliases' own tests, all re-pointed) and are gone;
    ``Quadrature.of`` is the INHERITED constructor of ``FormedIndexSet`` and the narrowing is ``Quadrature.reading_of``; the four family doors of ``_bases.py`` refuse through the one ``FaceField._require_door``; the
    ``"hemispheres"`` literal is spelled once in ``numerics/trace.py``."""
    from orpheus.numerics.measure import FormedIndexSet
    from orpheus.numerics.quadrature.directional import Quadrature

    problems = []
    for alias in ("level_structure", "folded_by"):
        if hasattr(Quadrature, alias):
            problems.append(f"Quadrature.{alias} is still an alias")
    if Quadrature.of is not FormedIndexSet.of or not hasattr(Quadrature, "reading_of"):
        problems.append("Quadrature.of is not the inherited constructor, or Quadrature.reading_of is missing")
    bases = (ROOT / "orpheus/transport/fields/_bases.py").read_text()
    if bases.count("self._require_door(") != 4 or bases.count("def _require_door(") != 1:
        problems.append(f"the four doors do not refuse through FaceField._require_door ({bases.count('self._require_door(')} calls)")
    trace = (ROOT / "orpheus/numerics/trace.py").read_text()
    if len(re.findall(r'"hemispheres"', trace)) != 1:
        problems.append(f"the literal \"hemispheres\" is spelled {len(re.findall(chr(34) + 'hemispheres' + chr(34), trace))} times in numerics/trace.py")
    if "shape == (2,)" in trace:
        problems.append("the redundant shape == (2,) is still asked by the hemispheres door")
    _fail(problems)
