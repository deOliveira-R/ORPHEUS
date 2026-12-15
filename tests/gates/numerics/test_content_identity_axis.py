r"""Content identity of the ``Axis`` family (#405 P1 step 5, the 5a move).

``Axis`` carried a hand-written ``_identity_key`` tuple and a private
``_structural_bytes`` encoder (scalars by ``repr``, so ``1 != 1.0``) until
step 5 moved it onto the one content encoder,
:class:`~orpheus.values.content.ContentIdentity`. Its parts are its
dataclass fields: ``origin`` is provenance, not identity (the module
docstring's slot table, ruling of 2026-08-20; the origin replaced the
``generator`` slot at S7 of the numerics untangling), so it is declared
``field(compare=False)``, the encoder's one spelling of "not content", while
the kind, the support and the atoms it derives are parts (ruling 71). The
unit (the coordinates of the constant function, numerics-untangling rulings
39 and 41) is content on a MODAL axis only, and by the type: the kind is
``BasisKind.NODAL`` or ``Modal(unit)``, so a modal axis's ``kind`` part carries
its unit and a nodal one's carries nothing new (every nodal digest is the one
it was before the unit existed). The modal entries' ``kind`` part therefore
has a leg that moves only the unit.

The roster also holds :class:`~orpheus.values.content.FrozenMapping`, the
one frozen mapping value the content types hold (``Materials``, ``BC``
params, ``FaceRoles``).

The S5.2, S5.3 and pickle rows run the shared checkers of
``tests/gates/_content_identity_helpers.py`` over this roster; S5.9's
population row (``tests/gates/test_content_identity_census.py``) reads it,
so an ``Axis`` subclass added without an entry reds there.
"""

from __future__ import annotations

import dataclasses
from typing import Any

import numpy as np
import pytest

from orpheus.numerics.axis import Axis, BasisKind, Coefficients, EnergyAxis, IndexSetKey, Modal, Restriction, VarianceChart
from orpheus.numerics.coefficient_layout import CellLayout, HarmonicLayout, LegendreLayout, ModeLayout, PolynomialLayout, TensorLayout
from orpheus.values.content import FrozenMapping
from orpheus.geometry.manifold import RealSpace
from orpheus.numerics.measure import DiscreteMeasure, FormedIndexSet, Points
from orpheus.numerics.metric import DiagonalMetric, NoForm
from tests.gates.numerics._declared_support import declared_axis
from tests.gates._content_identity_helpers import (
    Entry,
    check_equal_pair,
    check_perturbation,
    check_pickle,
    check_population,
    leg,
    pair_ids,
    param_id,
    perturbation_ids,
)

pytestmark = pytest.mark.foundation

_W = np.array([0.5, 1.5])


def _measure(nodes=(0.25, 0.75)) -> DiscreteMeasure:
    """A two-atom spatial measure with the roster's weights."""
    return DiscreteMeasure(nodes=np.array(nodes), weights=_W.copy(), support=RealSpace(1))


def _axis(**kw) -> Axis:
    """An axis whose form is the diagonal form of ``weights`` on the finite support its label names, or, by ``kind=Modal(unit)``, on a coefficient head declared by its unit;
    ``measure=`` mints the axis from a discrete measure (which supplies its own form, and ``weights`` is dropped)."""
    base: dict[str, Any] = dict(label="spatial", shape=(2,), weights=_W, kind=BasisKind.NODAL, measure=None, restriction=None)
    built = dict(base | kw)
    if built["measure"] is not None:
        axis = Axis.of_measure(built["measure"], built["label"])
    else:
        axis = declared_axis(built["label"], built["shape"], built["kind"], DiagonalMetric(np.asarray(built["weights"], dtype=float)))
    return axis if built["restriction"] is None else dataclasses.replace(axis, restriction=built["restriction"])


def _energy(**kw) -> EnergyAxis:
    base: dict[str, Any] = dict(label="energy", shape=(2,), edges=np.array([1.0, 2.0, 3.0]))
    return EnergyAxis(**(base | kw))


_E0 = np.array([1.0, 0.0])


def _read_only(array: np.ndarray) -> np.ndarray:
    array.flags.writeable = False
    return array


def _forged(value, name: str, part):
    """``value`` with one field overwritten past its constructor's laws."""
    object.__setattr__(value, name, part)
    return value


def _coefficients_formed(*, layout=LegendreLayout(1), kind=BasisKind.NODAL, support=RealSpace(1), form=None) -> FormedIndexSet:
    """The stored object of a coefficient head with the named views: the one object an axis stores, from which its kind, support and layout are read."""
    return FormedIndexSet(Coefficients(layout, kind, support, VarianceChart.DENSITY), DiagonalMetric(_W.copy()) if form is None else form)


def _origin_legs(build) -> dict:
    """The legs of the two parts the origin derives beside the kind (ruling 71).
    The support leg mints the axis lawfully from a measure, which brings the
    atoms with it; no lawful axis has atoms without a support, so the atoms leg
    forges the field on a built instance to witness that the encoder reads it."""
    return {
        "support": (leg("minted from a spatial measure", lambda: build(measure=_measure()), "nodes"),),
        "nodes": (leg("atoms forged", lambda: _forged(build(), "nodes", _read_only(np.array([0.25, 0.75])))),),
        # No lawful two-index sampled or declared axis carries a layout (only a
        # basis's coefficient axis does); the leg forges it.
        "layout": (leg("layout constructed", lambda: Axis("spatial", (2,), formed=_coefficients_formed(layout=LegendreLayout(1))), "support", "nodes"),),
    }


def _base_legs(build) -> dict:
    """A leg per base part, for any member's builder (the shape leg moves the
    weights with it, since the weights live on the shape; on a modal member it
    moves the kind too, since the unit lives on the shape). The kind leg mints
    the other kind lawfully through the declared kind; a modal member has a
    second kind leg that moves only the unit."""
    if build().kind is BasisKind.NODAL:
        return {
            "label": (leg("another role", lambda: build(label="other"), "support"),),  # a finite set's support is named by its label (IndexSet(label, n))
            "shape": (leg("another shape", lambda: build(shape=(3,), weights=np.array([0.5, 1.5, 2.0])), "form", "support", "nodes"),),  # and counted by its shape
            "kind": (leg("the other kind", lambda: build(kind=Modal(_E0)), "support", "nodes", "layout"),),  # a modal head is no point set (no nodes, another support) and has the layout of its basis (a nodal axis has none)
            "form": (leg("one weight", lambda: build(weights=np.array([0.5, 2.5]))),),
            "restriction": (leg("a restriction", lambda: build(restriction=Restriction(b"parent", (0, 1)))),),
        } | _origin_legs(build)
    return {
        "label": (leg("another role", lambda: build(label="other")),),
        "shape": (leg(
            "another shape",
            lambda: build(shape=(3,), weights=np.array([0.5, 1.5, 2.0]), kind=Modal(np.array([1.0, 0.0, 0.0]))),
            "form", "kind",
        ),),
        "kind": (
            leg("the other kind", lambda: build(kind=BasisKind.NODAL)),
            leg("the moments of one, not e0", lambda: build(kind=Modal(np.array([2.0, 0.0])))),
        ),
        "form": (leg("one weight", lambda: build(weights=np.array([0.5, 2.5]))),),
        "restriction": (leg("a restriction", lambda: build(restriction=Restriction(b"parent", (0, 1)))),),
        "support": (leg("support forged", lambda: _forged(build(), "support", RealSpace(1))),),
        "nodes": (leg("atoms forged", lambda: _forged(build(), "nodes", _read_only(np.array([0.25, 0.75])))),),
        "layout": (leg("layout forged", lambda: _forged(build(), "layout", LegendreLayout(1))),),
    }


_PARTS = ("label", "shape", "restriction", "form", "kind", "support", "nodes", "layout")

_AXIS = Entry(
    cls=Axis, base=_axis, parts=_PARTS, fields_are_parts=False,
    perturb=_base_legs(_axis),
    pairs=(
        ("two builds", _axis, _axis),
        ("weights as ints vs floats", lambda: _axis(weights=np.array([2, 3])),
         lambda: _axis(weights=np.array([2.0, 3.0]))),
        ("the stored object is the content: two content-equal measures",
         lambda: _axis(measure=_measure()), lambda: _axis(measure=_measure())),
        ("the stored object is the content: a measure and its axis mint",
         lambda: _axis(measure=_measure()), lambda: Axis.of_measure(_measure(), "spatial")),
    ),
)

_ENERGY = Entry(
    cls=EnergyAxis, base=_energy, parts=_PARTS + ("edges",), fields_are_parts=False,
    perturb={
        "label": (leg("another role", lambda: _energy(label="other")),),
        "shape": (leg("another shape", lambda: _energy(shape=(3,), edges=np.array([1.0, 2.0, 3.0, 4.0])), "edges", "support", "nodes"),),
        # An EnergyAxis is the points of its groups under NoForm BY CONSTRUCTION (it takes
        # no origin), so no constructible instance differs in ``kind``, ``form``,
        # ``support`` or ``nodes``; the legs
        # forge the field on a built instance to witness that the encoder
        # still reads the part (it is content, inherited from Axis).
        "kind": (leg("kind forged", lambda: _forged(_energy(), "formed", _coefficients_formed(kind=Modal(np.array([1.0, 0.0])), form=NoForm())), "support", "nodes", "layout"),),
        "form": (leg("form forged", lambda: _forged(_energy(), "form", DiagonalMetric(np.array([0.5, 1.5])))),),
        "restriction": (leg("a restriction", lambda: _energy(restriction=Restriction(b"parent", (0, 1)))),),
        "support": (leg("support forged", lambda: _forged(_energy(), "formed", _coefficients_formed(support=RealSpace(1), form=NoForm())), "nodes", "layout"),),
        "nodes": (leg("atoms forged", lambda: _forged(_energy(), "nodes", _read_only(np.array([0.25, 0.75])))),),
        "layout": (leg("layout forged", lambda: _forged(_energy(), "formed", _coefficients_formed(layout=LegendreLayout(1), form=NoForm())), "support", "nodes"),),
        "edges": (leg("a group edge", lambda: _energy(edges=np.array([1.0, 2.5, 3.0]))),),
    },
    pairs=(("two builds", _energy, _energy),),
)

_HARMONIC_LAYOUT = Entry(
    cls=HarmonicLayout, base=lambda: HarmonicLayout(2), parts=("L",),
    perturb={"L": (leg("another order", lambda: HarmonicLayout(3)),)},
    pairs=(("two builds", lambda: HarmonicLayout(2), lambda: HarmonicLayout(2)),),
)

_LEGENDRE_LAYOUT = Entry(
    cls=LegendreLayout, base=lambda: LegendreLayout(2), parts=("L",),
    perturb={"L": (leg("another order", lambda: LegendreLayout(3)),)},
    pairs=(("two builds", lambda: LegendreLayout(2), lambda: LegendreLayout(2)),),
)

_CELL_LAYOUT = Entry(
    cls=CellLayout, base=lambda: CellLayout((np.array([0.0, 1.0, 2.0]),)), parts=("edges",),
    perturb={"edges": (
        leg("shifted edges, equal widths (H2b)", lambda: CellLayout((np.array([1.0, 2.0, 3.0]),))),
        leg("one interior edge", lambda: CellLayout((np.array([0.0, 0.5, 2.0]),))),
    )},
    pairs=(
        ("two builds", lambda: CellLayout((np.array([0.0, 1.0, 2.0]),)), lambda: CellLayout((np.array([0.0, 1.0, 2.0]),))),
        ("edges as ints vs floats", lambda: CellLayout((np.array([0, 1, 2]),)), lambda: CellLayout((np.array([0.0, 1.0, 2.0]),))),
    ),
)

_MODE_LAYOUT = Entry(
    cls=ModeLayout, base=lambda: ModeLayout(np.array([0.5, 0.0]), "modes"), parts=("unit", "label"),
    perturb={
        "unit": (leg("another constant projection", lambda: ModeLayout(np.array([0.5, 0.25]), "modes")),),
        "label": (leg("another family", lambda: ModeLayout(np.array([0.5, 0.0]), "other")),),
    },
    pairs=(("two builds", lambda: ModeLayout(np.array([0.5, 0.0]), "modes"), lambda: ModeLayout(np.array([0.5, 0.0]), "modes")),),
)

_POLYNOMIAL_LAYOUT = Entry(
    cls=PolynomialLayout, base=lambda: PolynomialLayout(2), parts=("n",),
    perturb={"n": (leg("another count", lambda: PolynomialLayout(3)),)},
    pairs=(("two builds", lambda: PolynomialLayout(2), lambda: PolynomialLayout(2)),),
)

_TENSOR_LAYOUT = Entry(
    cls=TensorLayout, base=lambda: TensorLayout((PolynomialLayout(2), PolynomialLayout(2)), "spatial_moment"),
    parts=("factors", "label"),
    perturb={
        "factors": (
            leg("another factor count", lambda: TensorLayout((PolynomialLayout(2), PolynomialLayout(3)), "spatial_moment")),
            leg("one factor fewer", lambda: TensorLayout((PolynomialLayout(2),), "spatial_moment")),
        ),
        "label": (leg("another product", lambda: TensorLayout((PolynomialLayout(2), PolynomialLayout(2)), "other")),),
    },
    pairs=(("two builds",
            lambda: TensorLayout((PolynomialLayout(2), PolynomialLayout(2)), "spatial_moment"),
            lambda: TensorLayout((PolynomialLayout(2), PolynomialLayout(2)), "spatial_moment")),),
)

_MODAL = Entry(
    cls=Modal, base=lambda: Modal(_E0), parts=("unit",),
    perturb={"unit": (leg("the moments of one, not e0", lambda: Modal(np.array([2.0, 0.0]))),)},
    pairs=(
        ("two builds", lambda: Modal(_E0), lambda: Modal(_E0)),
        ("a negative zero is zero", lambda: Modal(np.array([1.0, 0.0])), lambda: Modal(np.array([1.0, -0.0]))),
    ),
)

_FROZEN_MAPPING = Entry(
    cls=FrozenMapping, base=lambda: FrozenMapping({"a": 1.0, "b": 2.0}), parts=("items",),
    fields_are_parts=False,  # not a dataclass: its content is its items
    perturb={
        "items": (
            leg("a value", lambda: FrozenMapping({"a": 1.0, "b": 2.5})),
            leg("a key", lambda: FrozenMapping({"a": 1.0, "c": 2.0})),
            leg("an item dropped", lambda: FrozenMapping({"a": 1.0})),
        ),
    },
    pairs=(
        ("two builds", lambda: FrozenMapping({"a": 1.0, "b": 2.0}), lambda: FrozenMapping({"a": 1.0, "b": 2.0})),
        ("item order", lambda: FrozenMapping({"a": 1.0, "b": 2.0}), lambda: FrozenMapping({"b": 2.0, "a": 1.0})),
        ("an int vs a float value", lambda: FrozenMapping({"a": 1, "b": 2.0}), lambda: FrozenMapping({"a": 1.0, "b": 2.0})),
    ),
)

_POINTS = Entry(
    cls=Points, base=lambda: Points(np.array([0.25, 0.75]), RealSpace(1)), parts=("nodes", "support"),
    fields_are_parts=False,  # the fibration is no identity part until C3 of #794 (the transitional clause); the nodes are the given ones or derived
    perturb={
        "nodes": (leg("another atom", lambda: Points(np.array([0.25, 0.5]), RealSpace(1))),),
        "support": (leg("another support", lambda: Points(np.array([0.25, 0.75]), RealSpace(2))),),
    },
    pairs=(
        ("two builds", lambda: Points(np.array([0.25, 0.75]), RealSpace(1)), lambda: Points(np.array([0.25, 0.75]), RealSpace(1))),
        ("nodes as ints vs floats", lambda: Points(np.array([2, 3]), RealSpace(1)), lambda: Points(np.array([2.0, 3.0]), RealSpace(1))),
    ),
)

_COEFFICIENTS = Entry(
    cls=Coefficients, base=lambda: Coefficients(LegendreLayout(1), BasisKind.NODAL, RealSpace(1), VarianceChart.DENSITY),
    parts=("layout", "kind", "support", "unit_chart", "structure"),
    perturb={
        "layout": (leg("another layout", lambda: Coefficients(LegendreLayout(2), BasisKind.NODAL, RealSpace(1), VarianceChart.DENSITY)),),
        "kind": (leg("the other kind", lambda: Coefficients(LegendreLayout(1), Modal(_E0), RealSpace(1), VarianceChart.DENSITY)),),
        "support": (leg("another support", lambda: Coefficients(LegendreLayout(1), BasisKind.NODAL, RealSpace(2), VarianceChart.DENSITY)),),
        "unit_chart": (leg("the other chart", lambda: Coefficients(LegendreLayout(1), BasisKind.NODAL, RealSpace(1), VarianceChart.INTEGRATED)),),
        "structure": (leg("a factor count", lambda: Coefficients(LegendreLayout(1), BasisKind.NODAL, RealSpace(1), VarianceChart.DENSITY, (2, 2))),),
    },
    pairs=(("two builds", lambda: Coefficients(LegendreLayout(1), BasisKind.NODAL, RealSpace(1), VarianceChart.DENSITY),
            lambda: Coefficients(LegendreLayout(1), BasisKind.NODAL, RealSpace(1), VarianceChart.DENSITY)),),
)

_INDEX_SET_KEY = Entry(
    cls=IndexSetKey, base=lambda: IndexSetKey((("label", "x"), ("shape", (2,)))), parts=("parts",),
    perturb={"parts": (leg("another part", lambda: IndexSetKey((("label", "y"), ("shape", (2,))))), leg("a part dropped", lambda: IndexSetKey((("label", "x"),))))},
    pairs=(("two builds", lambda: IndexSetKey((("label", "x"), ("shape", (2,)))), lambda: IndexSetKey((("label", "x"), ("shape", (2,))))),),
)

ROSTER: tuple[Entry, ...] = (
    _AXIS, _ENERGY, _MODAL, _HARMONIC_LAYOUT, _LEGENDRE_LAYOUT, _CELL_LAYOUT, _MODE_LAYOUT, _POLYNOMIAL_LAYOUT, _TENSOR_LAYOUT, _FROZEN_MAPPING,
    _POINTS, _COEFFICIENTS, _INDEX_SET_KEY,
)


@pytest.mark.parametrize("entry", ROSTER, ids=lambda e: e.id)
def test_s5_3_population(entry: Entry) -> None:
    check_population(entry)


@pytest.mark.parametrize(
    "entry,part,the_leg",
    [pytest.param(e, p, l, id=param_id(e.id, p, l[0])) for e, p, l in perturbation_ids(ROSTER)],
)
def test_s5_3_a_moved_part_moves_the_digest(entry: Entry, part: str, the_leg) -> None:
    check_perturbation(entry, part, the_leg)


@pytest.mark.parametrize(
    "entry,pair", [pytest.param(e, p, id=param_id(e.id, p[0])) for e, p in pair_ids(ROSTER)]
)
def test_s5_2_equal_content_is_one_value(entry: Entry, pair) -> None:
    """First red (the old ``repr`` scalar encoding): integer weights and their
    float twin gave different ``_structural_bytes``, so different space names."""
    check_equal_pair(entry, pair)


@pytest.mark.parametrize("entry", ROSTER, ids=lambda e: e.id)
def test_s5_2_pickle_round_trip(entry: Entry) -> None:
    check_pickle(entry)
