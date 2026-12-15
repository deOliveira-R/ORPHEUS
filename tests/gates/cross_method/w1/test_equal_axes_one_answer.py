r"""N12 amendment (#794), Q36: the class of the stored object decides nothing; "the points lie on a direction set" is ONE predicate.

Two axes equal in identity (one digest, one space name) may store objects of two classes: the rule's own :class:`~orpheus.numerics.quadrature.Quadrature` and a plain
:class:`~orpheus.numerics.measure.DiscreteMeasure` over the same points and form (``Axis.of_measure`` of a measure built by hand, or the identity completion ``A.with_form(A.form)``). A
:class:`Quadrature` adds no field to a measure, so the two carry the same content, and every reader must give them ONE answer. Before the amendment two readers answered by the class
(``MorelMontryAngularSweep.__init__`` and ``ReducedOperator.streaming_terms`` refused the plain measure by ``isinstance``) and the others by the support; the direction-set test was spelled
at five sites, with one of them (``frame_faces._harmonic_basis``) already disagreeing on a quotient of a non-sphere base.

The rows: (1) on 3 rules (Gauss-Legendre 4 and 8 on the sphere, where the review's probe p4 rule level-symmetric S4 is refused by the spherical closure even posed, the folded product 4 x 6 on the cylinder: the p4 probe's product rule has no monotone arcs, so the cylinder's closure refuses it posed; it is replaced by the shipped cylinder rule) the axis of the quadrature, the axis of a plain measure with the same content and the identity completion are equal, and
get the same answer from ``Quadrature.reading_of``, ``MorelMontryAngularSweep``, ``ReducedOperator.streaming_terms``, ``IdentityAngularClosure`` and ``HarmonicFrame.for_space`` and ``moment_space_on``; a measure that is not
on directions is refused by each of them (the negative leg); (2) the verbs that return the same measure under another form or restriction keep the receiver's class; (3) a census: no production module outside
``quadrature/directional.py`` narrows a stored measure by the class ``Quadrature`` (``ast``: ``isinstance`` and ``case Quadrature(...)``), and the one predicate ``Manifold.is_direction_set`` is read at the declared sites.

Mutations: ``Quadrature.reading_of`` replaced by ``isinstance`` in a reader (row 1 and the census red); ``DiscreteMeasure.with_form`` back to ``FormedIndexSet.of`` (row 2 red).
First reds at ``9181a511d``: row 1 raises ``ValueError`` in ``MorelMontryAngularSweep`` and ``streaming_terms`` on the plain measure; row 2 reads ``DiscreteMeasure`` for a quadrature's completion; the census finds the 2 sites
``sn/angular/closure.py`` and ``sn/mesh/reduced_operator.py``.
"""

from __future__ import annotations

import ast
import dataclasses
from pathlib import Path

import numpy as np
import pytest

pytestmark = pytest.mark.foundation

ORPHEUS = Path(__file__).resolve().parents[4] / "orpheus"


def _rules():
    from orpheus.numerics.quadrature import Quadrature

    return {
        "gauss_legendre(8)": lambda: Quadrature.gauss_legendre(8),
        "gauss_legendre(4)": lambda: Quadrature.gauss_legendre(4),
        "folded_product(4,6)": lambda: Quadrature.folded_product(4, 6),
    }


def _plain_twin(q):
    """A plain ``DiscreteMeasure`` with the quadrature's index set, form and claims: the same content, the other class."""
    from orpheus.numerics.measure import DiscreteMeasure

    twin = DiscreteMeasure(index_set=q.index_set, form=q.form, invariance_group=q.invariance_group, exactness=q.exactness)
    if type(twin) is not DiscreteMeasure:
        raise RuntimeError("the control twin must be a plain DiscreteMeasure")
    return twin


def _axes(q):
    from orpheus.numerics.axis import Axis

    posed = Axis.of_quadrature(q)
    plain = Axis.of_measure(_plain_twin(q), "angular")
    completed = posed.with_form(posed.form)
    return {"posed": posed, "plain": plain, "completed": completed}


def _problem(rule: str):
    """The mesh and the reduced operator a rule is posed on: the sphere for the two single-level rules, the cylinder for the folded product."""
    from orpheus.geometry import StructuredGeometry
    from orpheus.mesh import CellsByCount, Mesher
    from orpheus.sn.mesh.reduced_operator import cylindrical_streaming, spherical_streaming

    q = _rules()[rule]()
    if not rule.startswith("folded"):
        mesh = Mesher(StructuredGeometry.sphere((0.0, 1.0), (0,), outer=0)).partition(CellsByCount.uniform_width(5)).mesh
        return q, mesh, spherical_streaming(mesh, q)
    mesh = Mesher(StructuredGeometry.cylinder((0.0, 1.0), (0,), outer=0)).partition(CellsByCount.uniform_width(5)).mesh
    return q, mesh, cylindrical_streaming(mesh, q)


def _answer(call) -> str:
    """What a door says, as a comparable word: ``admit``, or the class name of its refusal."""
    try:
        call()
    except Exception as error:
        return "refuse:" + type(error).__name__
    return "admit"


@pytest.mark.parametrize("rule", list(_rules()))
def test_equal_axes_get_one_answer_from_every_reader(rule: str) -> None:
    """Q36 (1): on each of the 3 rules the posed axis, the plain-measure axis and the identity completion are equal, and every reader answers them alike (and admits them)."""
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.sn.angular.closure import IdentityAngularClosure, MorelMontryAngularSweep
    from orpheus.transport.frames.harmonic_frame import HarmonicFrame
    from tests.gates.cross_method.w1 import _n12_population as pop12

    q, _mesh, op = _problem(rule)
    axes = _axes(q)
    problems: list[str] = []
    if not (axes["posed"] == axes["plain"] == axes["completed"]):
        problems.append("the control is vacuous: the three axes are not equal")
    if type(axes["plain"].formed) is not type(_plain_twin(q)):
        problems.append("the plain axis does not store a plain measure")
    angular, pairing = op.angular, op.redistribution_pairing
    readers = {
        "Quadrature.reading_of": lambda ax: Quadrature.reading_of(ax.formed, label=ax.label, consumer="gate"),
        "MorelMontryAngularSweep": lambda ax: MorelMontryAngularSweep(angular, pairing, ax),
        "streaming_terms": lambda ax: dataclasses.replace(op, angular_axis=ax).streaming_terms(
            cell_idx=1, direction_idx=0, **({"mu_level_idx": 0} if op.mesh.coord.name == "CYLINDRICAL" else {})
        ),
        "IdentityAngularClosure": lambda ax: IdentityAngularClosure(angular, pairing, ax),
        "HarmonicFrame.for_space": lambda ax: HarmonicFrame.for_space(pop12.one_axis_space(ax), 1),
        "HarmonicFrame.moment_space_on": lambda ax: HarmonicFrame.for_space(pop12.one_axis_space(ax), 1).moment_space_on(pop12.one_axis_space(ax)),
    }
    for reader, call in readers.items():
        answers = {name: _answer(lambda ax=ax: call(ax)) for name, ax in axes.items()}
        if set(answers.values()) != {"admit"}:
            problems.append(f"{reader}: {answers} (every equal axis must be admitted, with one answer)")
    if problems:
        pytest.fail(f"{rule}:\n" + "\n".join(problems))


@pytest.mark.parametrize("rule", list(_rules()))
def test_the_narrowed_measure_has_the_same_content_as_the_posed_one(rule: str) -> None:
    """``Quadrature.reading_of`` of the plain twin is a quadrature with the posed index set, form, claims and levels (the narrowing carries all of the content, and invents none)."""
    from orpheus.numerics.quadrature import Quadrature

    q = _rules()[rule]()
    narrowed = Quadrature.reading_of(_plain_twin(q), label="angular", consumer="gate")
    if type(narrowed) is not Quadrature or Quadrature.reading_of(q, label="angular", consumer="gate") is not q:
        pytest.fail("Quadrature.reading_of must return a Quadrature, and the same object where it is one")
    if not (narrowed.index_set is q.index_set and narrowed.form is q.form and narrowed.invariance_group == q.invariance_group and narrowed.exactness == q.exactness):
        pytest.fail("the narrowed quadrature does not carry the posed index set, form and claims")
    if narrowed == q and (narrowed.levels is None) != (q.levels is None):
        pytest.fail("equal quadratures with different levels")
    if q.levels is not None and narrowed.levels.differences(q.levels):
        pytest.fail(f"the levels differ: {narrowed.levels.differences(q.levels)}")


def test_a_measure_not_on_directions_is_refused_by_every_door() -> None:
    """Q36, the negative leg: a measure on a spatial support is refused by ``Quadrature.reading_of`` and by each reader, naming the axis and the asker."""
    from orpheus.geometry.manifold import RealSpace
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.measure import DiscreteMeasure
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.sn.angular.closure import IdentityAngularClosure, MorelMontryAngularSweep
    from orpheus.transport.frames.harmonic_frame import HarmonicFrame
    from tests.gates.cross_method.w1 import _n12_population as pop12

    q, _mesh, op = _problem("gauss_legendre(4)")
    spatial = Axis.of_measure(DiscreteMeasure(nodes=np.linspace(0.1, 0.9, 4), weights=np.full(4, 0.25), support=RealSpace(1)), "angular")
    doors = {
        "Quadrature.reading_of": lambda: Quadrature.reading_of(spatial.formed, label=spatial.label, consumer="gate"),
        "MorelMontryAngularSweep": lambda: MorelMontryAngularSweep(op.angular, op.redistribution_pairing, spatial),
        "streaming_terms": lambda: dataclasses.replace(op, angular_axis=spatial).streaming_terms(cell_idx=1, direction_idx=0),
        "IdentityAngularClosure": lambda: IdentityAngularClosure(op.angular, op.redistribution_pairing, spatial),
        "HarmonicFrame.for_space": lambda: HarmonicFrame.for_space(pop12.one_axis_space(spatial), 1),
    }
    problems = []
    for door, call in doors.items():
        try:
            call()
            problems.append(f"{door}: admits a measure on RealSpace")
        except ValueError as error:
            if "angular" not in str(error):
                problems.append(f"{door}: the refusal does not name the axis: {error}")
        except Exception as error:  # noqa: BLE001 - a refusal of another type is the finding
            problems.append(f"{door}: refuses with {type(error).__name__}, expected ValueError")
    if problems:
        pytest.fail("\n".join(problems))


def test_the_verbs_that_keep_the_measure_keep_its_class() -> None:
    """Q36 (3): ``with_form`` (also through the axis), ``restrict`` and ``partition_by_labels`` return the receiver's class; a plain measure stays plain and a non-diagonal form leaves the measures."""
    from orpheus.numerics.measure import DiscreteMeasure, FormedIndexSet
    from orpheus.numerics.metric import DiagonalMetric, NoForm
    from orpheus.numerics.quadrature import Quadrature

    problems = []
    for name, build in _rules().items():
        q = build()
        axis = _axes(q)["posed"]
        completed = axis.with_form(axis.form)
        counting = axis.with_form(DiagonalMetric(np.ones(q.n_points)))
        restricted = q.restrict(lambda nodes: np.ones(len(nodes), dtype=bool))
        parts = q.partition_by_labels(np.zeros(q.n_points, dtype=int))
        for what, obj in (("q.with_form", q.with_form(q.form)), ("Axis.with_form(form)", completed.formed), ("Axis.with_form(ones)", counting.formed),
                          ("q.restrict", restricted), ("partition_by_labels", parts[0].measure)):
            if type(obj) is not Quadrature:
                problems.append(f"{name}: {what} returns {type(obj).__name__}, expected Quadrature")
        if type(q.with_form(NoForm())) is not FormedIndexSet:
            problems.append(f"{name}: a form that is not diagonal must leave the measures")
        plain = _plain_twin(q)
        if type(plain.with_form(plain.form)) is not DiscreteMeasure or type(plain.restrict(lambda nodes: np.ones(len(nodes), dtype=bool))) is not DiscreteMeasure:
            problems.append(f"{name}: a plain measure's verbs must return a plain measure")
    if problems:
        pytest.fail("\n".join(problems))


def _class_narrowings(text: str) -> list[int]:
    """The lines of ``text`` that narrow a value by the class ``Quadrature``: ``isinstance(x, Quadrature)`` (also inside a tuple) and ``case Quadrature(...)``."""
    out = []
    for node in ast.walk(ast.parse(text)):
        if isinstance(node, ast.Call) and getattr(node.func, "id", "") == "isinstance" and len(node.args) == 2:
            spec = node.args[1]
            names = [getattr(e, "id", getattr(e, "attr", "")) for e in (spec.elts if isinstance(spec, ast.Tuple) else [spec])]
            if "Quadrature" in names:
                out.append(node.lineno)
        if isinstance(node, ast.MatchClass) and getattr(node.cls, "id", getattr(node.cls, "attr", "")) == "Quadrature":
            out.append(node.lineno)
    return out


def test_no_production_module_narrows_a_stored_measure_by_the_class_quadrature() -> None:
    """Q36 census (``ast`` over ``orpheus/``, 411 files): outside ``numerics/quadrature/directional.py`` (``Quadrature.reading_of`` is the one narrowing) no module tests ``isinstance(..., Quadrature)`` or matches
    ``case Quadrature(...)``. The positive control: the same walk finds both spellings in a planted source."""
    planted = "def f(x):\n    if isinstance(x, (A, Quadrature)):\n        pass\n    match x:\n        case Quadrature():\n            pass\n"
    if len(_class_narrowings(planted)) != 2:
        pytest.fail("CENSUS BROKEN: the walk is blind to a planted spelling")
    files = sorted(ORPHEUS.rglob("*.py"))
    if len(files) < 400:
        pytest.fail(f"CENSUS BROKEN: {len(files)} files read, expected the 411 of orpheus/")
    found = {str(p.relative_to(ORPHEUS)): lines for p in files if (lines := _class_narrowings(p.read_text())) and p.relative_to(ORPHEUS).as_posix() != "numerics/quadrature/directional.py"}
    if found:
        pytest.fail(f"stored measures are narrowed by the class Quadrature at {found}; the class carries no content, call Quadrature.reading_of")


def test_the_reading_equals_its_input_with_the_claims_on_the_61_rules_and_is_claimless_without() -> None:
    """The docstring of ``Quadrature.reading_of`` states two measured counts, asserted here over the 61 rules of ``_axis_form_population``: the reading of the plain twin that carries the claims is EQUAL to the
    rule (and hash-equal, with the same axis digest) on 61 of 61; the reading of a twin without the claims (an equal axis, the identity omits claims) is a quadrature WITHOUT them, and equals the rule on 6 of 61
    (measured: the rules that declare no claim)."""
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.measure import DiscreteMeasure
    from orpheus.numerics.quadrature import Quadrature
    from tests.gates.cross_method.w1 import _axis_form_population as pop

    rules = [(name, build()) for name, build in pop._rules()]
    claimed, claimless, claimless_axis_equal = 0, 0, 0
    for name, q in rules:
        with_claims = Quadrature.reading_of(_plain_twin(q), label="angular", consumer="gate")
        if with_claims == q and hash(with_claims) == hash(q) and Axis.of_quadrature(with_claims).content_digest == Axis.of_quadrature(q).content_digest:
            claimed += 1
        bare = DiscreteMeasure(index_set=q.index_set, form=q.form)
        without = Quadrature.reading_of(bare, label="angular", consumer="gate")
        claimless += int(without == q)
        claimless_axis_equal += int(Axis.of_measure(bare, "angular") == Axis.of_quadrature(q))
    if (len(rules), claimed) != (61, 61):
        pytest.fail(f"{claimed} of {len(rules)} readings with the claims equal the rule, expected 61 of 61")
    if claimless_axis_equal != 61 or claimless != 6:
        pytest.fail(f"claimless twins: {claimless_axis_equal} of 61 equal axes, {claimless} readings equal the rule (expected 61 axes equal and 6 readings equal)")
