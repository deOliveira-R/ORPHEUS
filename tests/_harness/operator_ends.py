r"""The instruments of the ends census (W2a, unit A0): one walker, one verdict function, one ledger of end patterns and wrapper laws, one shortcut table.

Nothing here is a gate. ``tools/ontology/w2_donewhen.py`` prints the rows of the done-when from these instruments, and
``tests/gates/tools/test_operator_ends.py`` and ``tests/gates/tools/test_w2_donewhen.py`` read them. The module imports no builder of ``tests/_harness``
(the restriction seed is the outflow restriction of a face of the box hub, on the hub's own bulk and trace spaces) and names no path outside the tracked tree.

What is hard and what is a record
=================================

*Hard* (a later unit that moves one of these edits it by name, in its own commit): the classes the walk reaches (every concrete
class of ``LinearOperator``), the ledger ``CLASS_LEDGER`` (one row per class: its end pattern, or ``None`` for a wrapper whose law is
in ``WRAPPER_LAWS``, and the verdict the class reads at the tip; every count and every set of the done-when is derived from it),
the planted controls (``planted_verdicts``, ``wrapper_readings``), the shortcut table's leaking set (``LEAKING_ROWS`` of the gate).
A unit that adds, moves or retires a class edits its row of the ledger; the counts it moves are read from the ledger by the gates, and
it also edits the one pinned DW-A1 line and the one docs sentence of counts, and re-records. The ledger's pattern column is an input with no second source
(each row names the file and class of the declaration it is read against).

*Record* (the object counts of the population, in the file ``operator_ends_record.json`` beside this module): the fixtures this module reads by import
are rewritten by later units of another lane, so a count that rests on them is the tip's reading and not a law. The walker keys by
``id()`` (62 of the 79 operator classes define no equality), so what it counts are objects, and ``id()`` is also its guard against a
cycle. One command re-records the file and prints the lines that moved::

    ORPHEUS_TREE=<tree root> <python> -I <tree root>/tools/ontology/w2_donewhen.py --record

Every function that refuses a malformed argument raises (``raise``, never ``assert``), so the refusal holds under ``python -O``.
"""

from __future__ import annotations

import collections
import dataclasses
import enum
import functools
import inspect
import json
import pathlib
import re
from collections.abc import Callable, Iterator, Mapping
from typing import Any

import numpy as np

import orpheus
from orpheus.numerics import operator as numerics_operator
from orpheus.numerics.axis import Axis, VarianceChart
from orpheus.numerics.declaration import Coord
from orpheus.numerics.direct_sum import DirectSumSpace
from orpheus.numerics.factor import Factor, Kind, Subquotient, Variance
from orpheus.numerics.metric import DiagonalMetric
from orpheus.numerics.operator import (
    AdjointOperator,
    IdentityOperator,
    InverseOperator,
    LinearOperator,
    MissingAdjoint,
    OperatorProduct,
    OperatorSum,
    TensorProductOperator,
    ZeroMorphism,
    _DualOperator,
    composition,
    linear_combination,
)
from orpheus.numerics.flat_operator import FlattenedOperator
from orpheus.numerics.space import TensorSpace

# ── the verdicts, the end patterns and the laws of the wrappers ──────────────────────────────────────────────────────────
# The role of each atom class on the four-space square of a hub (flux, source, importance, response) is an INPUT of the
# instrument: the 2026-11-12 operator map's ``square role`` column, one row per class in ``CLASS_LEDGER``. A role is a typed
# value (``EndPattern``), a wrapper has a law of its own in ``WRAPPER_LAWS``, and a verdict is a ``Verdict``.

FS = ("flux", "source", "importance", "response")
NO_ROLE = "no role"   # the role of a dual space that no space of the hub is


@enum.unique
class Verdict(enum.IntEnum):
    """The verdicts, worst first: the order of the members is the order in which ``verdict`` asks, once the question can be put
    (an instance with no end, or built outside a hub, or of a class the ledger does not know, is answered before the first
    member), and the order in which a class reads its worst object on the square. An object with no hub does not set a class's
    verdict (it is counted beside the class); ``UNDECIDED`` is a class's reading only when no object of it has a hub."""
    OFF_SQUARE = 0       # an end has a leaf on an axis the hub's four spaces do not carry
    WRONG_SPACE = 1      # the ends are on the square's axes but no space of the hub carries them (a Riesz leg that fails its law reads WRONG_VARIANCE, not this)
    WRONG_VARIANCE = 2   # the ends are spaces of the hub, but not the ones the end pattern asks
    NO_ENDS = 3          # an end is ``None``
    UNDECIDED = 4        # no hub, no ledger row, or a role outside the square
    UNPLACED = 5         # an end is ``None`` and the class awaits its placement (a ``CanonicalMap``)
    FITS = 6

    @property
    def label(self) -> str:
        return "FITS" if self is Verdict.FITS else self.name.lower().replace("_", "-" if self is Verdict.OFF_SQUARE else " ")


class EndPattern:
    """What a class declares about its two ends on the square of a hub. A sum type: ``Arrow``, ``Same``, ``Partner``, ``Free``,
    ``Outside``. The laws below are the algebra of the wrappers on a pattern, read for ``A: V -> W``:

    * ``inverse()`` is ``W -> V``; ``adjoint()`` (``.H``, ``sharp . dual . flat``) is ``W -> V``: the ends swap and nothing is
      dualised; ``dual(role_of_dual)`` is ``W.dual() -> V.dual()``, the role of each dual end read from the spaces' own ``dual()``
      (``role_of_dual`` maps a role to the role of its space's dual, or to ``NO_ROLE``);
    * ``then(next)`` is the composite that applies ``self`` first; it refuses a middle that does not match."""

    def inverse(self) -> EndPattern:
        return self

    def adjoint(self) -> EndPattern:
        return self.inverse()

    def dual(self, role_of_dual: Mapping[str, str]) -> EndPattern:
        return self

    def then(self, following: EndPattern) -> EndPattern:
        if isinstance(self, Free):
            return following
        if isinstance(following, Free):
            return self
        if isinstance(self, Outside):
            return self
        if isinstance(following, Outside):
            return following
        if isinstance(self, Same) and isinstance(following, Same):
            return self
        if isinstance(self, Same) and isinstance(following, Arrow):
            return following
        if isinstance(self, Arrow) and isinstance(following, Same):
            return self
        if isinstance(self, Arrow) and isinstance(following, Arrow):
            if self.cod != following.dom:
                raise ValueError(f"then: the middle does not match, {self.dom}->{self.cod} then {following.dom}->{following.cod}")
            return Arrow(self.dom, following.cod)
        raise ValueError(f"then: no law for {self!r} then {following!r}")

    def reading(self, d: Any, c: Any, rd: set, rc: set) -> tuple[Verdict, str]:
        raise NotImplementedError


@dataclasses.dataclass(frozen=True)
class Arrow(EndPattern):
    """Declared ``dom -> cod``, two roles of the square."""
    dom: str
    cod: str

    def __post_init__(self) -> None:
        for role in (self.dom, self.cod):
            if role not in FS and role != NO_ROLE:
                raise ValueError(f"Arrow: {role!r} is not a role of the square {FS}")

    def inverse(self) -> EndPattern:
        return Arrow(self.cod, self.dom)

    def dual(self, role_of_dual: Mapping[str, str]) -> EndPattern:
        return Arrow(role_of_dual.get(self.cod, NO_ROLE), role_of_dual.get(self.dom, NO_ROLE))

    def reading(self, d: Any, c: Any, rd: set, rc: set) -> tuple[Verdict, str]:
        if not rd or not rc:
            return Verdict.WRONG_SPACE, f"an end is on no space of the hub: dom roles {sorted(rd)}, cod roles {sorted(rc)}"
        if self.dom in rd and self.cod in rc:
            return Verdict.FITS, f"{self.dom}->{self.cod}"
        return Verdict.WRONG_VARIANCE, f"expected {self.dom}->{self.cod}; declared dom roles {sorted(rd)}, cod roles {sorted(rc)}"


@dataclasses.dataclass(frozen=True)
class Same(EndPattern):
    """Role-preserving: the two ends carry a common role."""

    def reading(self, d: Any, c: Any, rd: set, rc: set) -> tuple[Verdict, str]:
        if not rd or not rc:
            return Verdict.WRONG_SPACE, f"an end is on no space of the hub: dom roles {sorted(rd)}, cod roles {sorted(rc)}"
        if rd & rc:
            return Verdict.FITS, f"same-role: dom roles {sorted(rd)}, cod roles {sorted(rc)}"
        return Verdict.WRONG_VARIANCE, f"role-preserving map but dom roles {sorted(rd)} and cod roles {sorted(rc)} disjoint"


@dataclasses.dataclass(frozen=True)
class Partner(EndPattern):
    """A Riesz leg, judged by its own law and not by the hub's table: ``codomain == domain.dual()``. The dual is an involution, so a leg that raises into ``V`` (``V.dual() -> V``)
    satisfies the same relation, and the direction of a leg is not judged."""

    def reading(self, d: Any, c: Any, rd: set, rc: set) -> tuple[Verdict, str]:
        law = "codomain == domain.dual()"
        return (Verdict.FITS, f"Riesz leg: {law}") if c == d.dual() else (Verdict.WRONG_VARIANCE, f"Riesz leg: {law} fails")


@dataclasses.dataclass(frozen=True)
class Free(EndPattern):
    """Any two ends (the identity, the zero, a scalar, a diagonal): both ends present and on the square."""

    def reading(self, d: Any, c: Any, rd: set, rc: set) -> tuple[Verdict, str]:
        return Verdict.FITS, "free role: both ends present (vacuous: any two ends fit)"


@dataclasses.dataclass(frozen=True)
class Outside(EndPattern):
    """A role outside the square (a head space), or a composite no law reads: the verdict is ``undecided`` and ``why`` says why."""
    why: str

    def __post_init__(self) -> None:
        if not self.why:
            raise ValueError("Outside: the reason is not empty")

    def reading(self, d: Any, c: Any, rd: set, rc: set) -> tuple[Verdict, str]:
        return Verdict.UNDECIDED, f"role outside the square: {self.why}"


def _head(what: str) -> Outside:
    return Outside(what)


def _fs() -> Arrow:
    return Arrow("flux", "source")


def _sf() -> Arrow:
    return Arrow("source", "flux")


#: What the ledger holds for one class: the end pattern of an atom (``None`` for a wrapper, whose pattern is its law applied to
#: its operands) and the verdict the class reads at the tip, the worst over its hub-keyed objects on the square (``OFF_SQUARE`` when none is). One row
#: per concrete class; a unit that adds, moves or retires a class edits that row (and see the module docstring for what else moves).
LedgerRow = tuple["EndPattern | None", Verdict]

CLASS_LEDGER: dict[str, LedgerRow] = {}   # filled below, after the laws it names

# LEDGER-BEGIN
CLASS_LEDGER.update({
    'AdjointOperator': (None, Verdict.WRONG_VARIANCE),  # orpheus/numerics/operator.py::AdjointOperator
    'AxisPullbackOperator': (Same(), Verdict.FITS),  # orpheus/numerics/axis_marginal.py::AxisPullbackOperator
    'AxisRetractionOperator': (Same(), Verdict.FITS),  # orpheus/numerics/axis_marginal.py::AxisRetractionOperator
    'AxisSectionOperator': (Same(), Verdict.FITS),  # orpheus/numerics/axis_marginal.py::AxisSectionOperator
    'BulkAnalysisOperator': (Outside('window (moment) head'), Verdict.OFF_SQUARE),  # orpheus/sn/operators/windowing.py::BulkAnalysisOperator
    'BulkLift': (Arrow('flux', 'source'), Verdict.WRONG_VARIANCE),  # orpheus/transport/operators/lift.py::BulkLift
    'CoupledOperator': (Arrow('flux', 'source'), Verdict.WRONG_VARIANCE),  # orpheus/numerics/coupled_system.py::CoupledOperator
    'CoupledSubstitutionOperator': (Arrow('source', 'flux'), Verdict.OFF_SQUARE),  # orpheus/numerics/coupled_system.py::CoupledSubstitutionOperator
    'CrossGramInverse': (Outside('head (coefficient) space'), Verdict.UNDECIDED),  # orpheus/numerics/frame_faces.py::CrossGramInverse
    'DSACorrection': (Same(), Verdict.FITS),  # orpheus/sn/acceleration/dsa.py::DSACorrection
    'DiagonalOperator': (Free(), Verdict.NO_ENDS),  # orpheus/numerics/elementary_operators.py::DiagonalOperator
    'DiffusionBoundaryOperator': (Arrow('flux', 'source'), Verdict.WRONG_VARIANCE),  # orpheus/diffusion/operators.py::DiffusionBoundaryOperator
    'FissionMomentOperator': (Outside('head (moment) space'), Verdict.OFF_SQUARE),  # orpheus/transport/operators/fission.py::FissionMomentOperator
    'FissionOperator': (Arrow('flux', 'source'), Verdict.WRONG_VARIANCE),  # orpheus/transport/operators/fission.py::FissionOperator
    'FlattenedOperator': (None, Verdict.WRONG_VARIANCE),  # orpheus/numerics/flat_operator.py::FlattenedOperator
    'FrameAnalysis': (Outside('head (coefficient) space'), Verdict.OFF_SQUARE),  # orpheus/numerics/frame_faces.py::FrameAnalysis
    'FrameReconstruction': (Outside('head (coefficient) space'), Verdict.OFF_SQUARE),  # orpheus/numerics/frame_faces.py::FrameReconstruction
    'GreenOperator': (Arrow('source', 'flux'), Verdict.WRONG_SPACE),  # orpheus/numerics/green_operator.py::GreenOperator
    'HarmonicAnalysisOperator': (Outside('head (moment) space'), Verdict.OFF_SQUARE),  # orpheus/transport/frames/harmonic_frame.py::HarmonicAnalysisOperator
    'HarmonicReconstructionOperator': (Outside('head (moment) space'), Verdict.OFF_SQUARE),  # orpheus/transport/frames/harmonic_frame.py::HarmonicReconstructionOperator
    'IdentityOperator': (Free(), Verdict.UNPLACED),  # orpheus/numerics/operator.py::IdentityOperator
    'InverseOperator': (None, Verdict.WRONG_VARIANCE),  # orpheus/numerics/operator.py::InverseOperator
    'IsotropicEmissionOperator': (Same(), Verdict.FITS),  # orpheus/sn/boundary/angular.py::IsotropicEmissionOperator
    'IsotropicFission': (Arrow('flux', 'source'), Verdict.WRONG_VARIANCE),  # orpheus/transport/operators/isotropic_transfer.py::IsotropicFission
    'IsotropicN2N': (Arrow('flux', 'source'), Verdict.WRONG_VARIANCE),  # orpheus/transport/operators/isotropic_transfer.py::IsotropicN2N
    'IsotropicScattering': (Arrow('flux', 'source'), Verdict.WRONG_VARIANCE),  # orpheus/transport/operators/isotropic_transfer.py::IsotropicScattering
    'IsotropicTransfer': (Arrow('flux', 'source'), Verdict.WRONG_VARIANCE),  # orpheus/transport/operators/isotropic_transfer.py::IsotropicTransfer
    'KernelProjectionGauge': (Same(), Verdict.FITS),  # orpheus/numerics/kernel_projection_gauge.py::KernelProjectionGauge
    'LeakageOperator': (Arrow('flux', 'source'), Verdict.WRONG_VARIANCE),  # orpheus/diffusion/operators.py::LeakageOperator
    'LegendreMomentTransfer': (Outside('head (moment) space'), Verdict.OFF_SQUARE),  # orpheus/transport/operators/transfer.py::LegendreMomentTransfer
    'MatrixInverseOperator': (Arrow('source', 'flux'), Verdict.WRONG_VARIANCE),  # orpheus/numerics/matrix_inverse_operator.py::MatrixInverseOperator
    'MultiplicationOperator': (Arrow('flux', 'source'), Verdict.WRONG_VARIANCE),  # orpheus/transport/operators/multiplication_operator.py::MultiplicationOperator
    'N2NOperator': (Arrow('flux', 'source'), Verdict.WRONG_VARIANCE),  # orpheus/transport/operators/n2n.py::N2NOperator
    'OperatorProduct': (None, Verdict.WRONG_SPACE),  # orpheus/numerics/operator.py::OperatorProduct
    'OperatorSum': (None, Verdict.WRONG_SPACE),  # orpheus/numerics/operator.py::OperatorSum
    'PartialCurrentOperator': (Same(), Verdict.FITS),  # orpheus/sn/boundary/angular.py::PartialCurrentOperator
    'PermutationOperator': (Same(), Verdict.FITS),  # orpheus/numerics/elementary_operators.py::PermutationOperator
    'PointwiseOperator': (Free(), Verdict.NO_ENDS),  # orpheus/numerics/operator.py::PointwiseOperator
    'RadialCharacteristicBoundaryOperator': (Arrow('flux', 'source'), Verdict.OFF_SQUARE),  # orpheus/sn/operators/boundary.py::RadialCharacteristicBoundaryOperator
    'RadialCharacteristicEmission': (Arrow('flux', 'source'), Verdict.OFF_SQUARE),  # orpheus/sn/operators/radial_characteristic.py::RadialCharacteristicEmission
    'RadialCharacteristicOperator': (Arrow('flux', 'source'), Verdict.OFF_SQUARE),  # orpheus/sn/operators/radial_characteristic.py::RadialCharacteristicOperator
    'RadialCharacteristicReconstruction': (Outside('head (moment) space'), Verdict.NO_ENDS),  # orpheus/sn/operators/radial_characteristic.py::RadialCharacteristicReconstruction
    'RadialCharacteristicSeeding': (Arrow('flux', 'source'), Verdict.OFF_SQUARE),  # orpheus/sn/operators/radial_characteristic.py::RadialCharacteristicSeeding
    'RankOneOperator': (Free(), Verdict.NO_ENDS),  # orpheus/numerics/elementary_operators.py::RankOneOperator
    'RankOneReemission': (Same(), Verdict.FITS),  # orpheus/sn/boundary/realized_operators.py::RankOneReemission
    'RealizedSum': (Same(), Verdict.FITS),  # orpheus/sn/boundary/realized_operators.py::RealizedSum
    'RieszLeg': (Partner(), Verdict.FITS),  # orpheus/numerics/operator.py::RieszLeg
    'SNBoundaryOperator': (Arrow('flux', 'source'), Verdict.WRONG_VARIANCE),  # orpheus/sn/operators/boundary.py::SNBoundaryOperator
    'SNMaskedBoundaryOperator': (Arrow('flux', 'source'), Verdict.WRONG_VARIANCE),  # orpheus/sn/operators/boundary.py::SNMaskedBoundaryOperator
    'ScaledOrdinatePermutation': (Same(), Verdict.FITS),  # orpheus/sn/boundary/realized_operators.py::ScaledOrdinatePermutation
    'ScatteringOperator': (Arrow('flux', 'source'), Verdict.WRONG_VARIANCE),  # orpheus/transport/operators/scattering.py::ScatteringOperator
    'ScheduledInvertibleOperator': (Arrow('flux', 'source'), Verdict.WRONG_VARIANCE),  # orpheus/sn/operators/scheduled_invertible.py::ScheduledInvertibleOperator
    'SparseAssembledOperator': (Free(), Verdict.FITS),  # orpheus/numerics/assembled_operator.py::SparseAssembledOperator
    'StreamingCollisionOperator': (Arrow('flux', 'source'), Verdict.WRONG_VARIANCE),  # orpheus/sn/operators/streaming.py::StreamingCollisionOperator
    'StreamingOperator': (Arrow('flux', 'source'), Verdict.WRONG_VARIANCE),  # orpheus/sn/operators/streaming.py::StreamingOperator
    'SweepOperator': (Arrow('source', 'flux'), Verdict.WRONG_VARIANCE),  # orpheus/sn/operators/sweep_operator.py::SweepOperator
    'SystemRestrictionOperator': (Same(), Verdict.OFF_SQUARE),  # orpheus/numerics/coupled_system.py::SystemRestrictionOperator
    'TensorProductOperator': (None, Verdict.NO_ENDS),  # orpheus/numerics/operator.py::TensorProductOperator
    'TraceRestrictionOperator': (Outside('restriction onto a subset of a trace space'), Verdict.UNDECIDED),  # orpheus/numerics/elementary_operators.py::TraceRestrictionOperator
    'TransferOperator': (Arrow('flux', 'source'), Verdict.WRONG_VARIANCE),  # orpheus/transport/operators/transfer.py::TransferOperator
    'WindowedSweep': (Outside('window (moment) head'), Verdict.OFF_SQUARE),  # orpheus/sn/operators/windowing.py::WindowedSweep
    'ZeroMap': (Same(), Verdict.FITS),  # orpheus/sn/boundary/realized_operators.py::ZeroMap
    'ZeroMorphism': (Free(), Verdict.FITS),  # orpheus/numerics/operator.py::ZeroMorphism
    'ZeroOperator': (Free(), Verdict.UNPLACED),  # orpheus/numerics/operator.py::ZeroOperator
    '_DualOperator': (None, Verdict.WRONG_SPACE),  # orpheus/numerics/operator.py::_DualOperator
})
# LEDGER-END


# ── the laws of the wrappers: one table, keyed by the wrapper's class ────────────────────────────────────────────────────

def _operand(sub: Callable[[Any], EndPattern | None], operand: Any) -> EndPattern:
    pattern = sub(operand)
    return pattern if pattern is not None else Outside(f"an operand of class {type(operand).__name__} has no row in the ledger")


def _sum_law(op: Any, sub: Callable, role_of_dual: Mapping[str, str]) -> EndPattern:
    """The terms of a sum share their ends: the sum reads as its first term that says more than 'any two ends'."""
    patterns = [_operand(sub, term) for _, term in op.terms]
    return next((p for p in patterns if isinstance(p, Arrow)), patterns[0])


def _product_law(op: Any, sub: Callable, role_of_dual: Mapping[str, str]) -> EndPattern:
    """``factors`` run left to right and the last is applied first: the pattern is the chain ``then`` of the factors in the
    order they are applied; a middle that does not match is an ``Outside`` that says so."""
    patterns = [_operand(sub, factor) for factor in reversed(op.factors)]
    try:
        result = patterns[0]
        for following in patterns[1:]:
            result = result.then(following)
        return result
    except ValueError as refusal:
        return Outside(str(refusal))


def _inverse_law(op: Any, sub: Callable, role_of_dual: Mapping[str, str]) -> EndPattern:
    return _operand(sub, op.inner).inverse()


def _adjoint_law(op: Any, sub: Callable, role_of_dual: Mapping[str, str]) -> EndPattern:
    return _operand(sub, op.inner).adjoint()


def _dual_law(op: Any, sub: Callable, role_of_dual: Mapping[str, str]) -> EndPattern:
    return _operand(sub, op.inner).dual(role_of_dual)


def _flattened_law(op: Any, sub: Callable, role_of_dual: Mapping[str, str]) -> EndPattern:
    return _operand(sub, op.inner)


def _tensor_law(op: Any, sub: Callable, role_of_dual: Mapping[str, str]) -> EndPattern:
    return Free()


WRAPPER_LAWS: dict[type, Callable[[Any, Callable, Mapping[str, str]], EndPattern]] = {
    OperatorSum: _sum_law, OperatorProduct: _product_law, InverseOperator: _inverse_law, AdjointOperator: _adjoint_law,
    _DualOperator: _dual_law, FlattenedOperator: _flattened_law, TensorProductOperator: _tensor_law,
}


def pattern_of(op: Any, role_of_dual: Mapping[str, str]) -> EndPattern | None:
    """The end pattern of ``op``: its class's row of the ledger, or its wrapper's law applied to its operands (``None``: the
    class has no row)."""
    row = CLASS_LEDGER.get(type(op).__name__)
    if row is None:
        return None
    if row[0] is not None:
        return row[0]
    return WRAPPER_LAWS[type(op)](op, lambda operand: pattern_of(operand, role_of_dual), role_of_dual)

# ── the classes ───────────────────────────────────────────────────────────────────────────────────────────────────────


def all_operator_classes() -> list[type]:
    """Every subclass of ``LinearOperator`` defined under ``orpheus``, sorted by (module, name), every ``orpheus`` module imported."""
    import importlib
    import pkgutil

    for module in pkgutil.walk_packages(orpheus.__path__, "orpheus."):
        try:
            importlib.import_module(module.name)
        except Exception:  # a module that does not import is a module the walk cannot reach; the count below shows it
            continue
    seen: set[type] = set()
    stack: list[type] = [LinearOperator]
    found: list[type] = []
    while stack:
        for sub in stack.pop().__subclasses__():
            if sub not in seen:
                seen.add(sub)
                stack.append(sub)
                found.append(sub)
    return sorted((c for c in found if c.__module__.startswith("orpheus")), key=lambda c: (c.__module__, c.__qualname__))


def is_concrete(cls: type) -> bool:
    return not inspect.isabstract(cls) and not getattr(cls, "_is_protocol", False)


def concrete_class_names() -> frozenset[str]:
    return frozenset(c.__qualname__ for c in all_operator_classes() if is_concrete(c))


def awaits_no_ends(cls: type) -> bool:
    """A concrete class that reads ``no ends`` and awaits them neither from a field's space (``PointwiseOperator``) nor from a
    neighbour (``CanonicalMap``). The canonical-map head is read by ``getattr`` so the instrument lands before the class does."""
    canonical = getattr(numerics_operator, "CanonicalMap", None)
    if issubclass(cls, numerics_operator.PointwiseOperator):
        return False
    return not (canonical is not None and issubclass(cls, canonical))


# ── the walker ───────────────────────────────────────────────────────────────────────────────────────────────────────

DERIVED_FORMS: tuple[tuple[str, Callable[[Any], Any]], ...] = (
    ("H", lambda o: o.H), ("inverse()", lambda o: o.inverse()), ("dual()", lambda o: o.dual()))
NODE_CAP = 20000
MAX_DEPTH = 14   # an object deeper than this is not walked; the count of such cuts is ``Walker.depth_cut`` and the script prints it


class Walker:
    """Collect the ``LinearOperator`` instances reachable from seeds through the attributes of ``orpheus`` objects and their
    containers; the derived reach (``.H``, ``.inverse()``, ``.dual()``) is a separate pass over ``DERIVED_FORMS``.
    Each instance once, by identity; ``capped`` is set when the node cap is hit."""

    def __init__(self, max_nodes: int = NODE_CAP) -> None:
        if not isinstance(max_nodes, int) or max_nodes < 1:
            raise ValueError(f"Walker: max_nodes must be a positive int, got {max_nodes!r}")
        self.max_nodes = max_nodes
        self.seen: dict[int, tuple[Any, str]] = {}
        self.root_of: dict[int, str] = {}
        self._visited: dict[int, Any] = {}
        self.capped = False
        self.depth_cut = 0
        self.refusals: collections.Counter[str] = collections.Counter()

    def walk(self, obj: Any, path: str = "root", depth: int = 0, root: str | None = None) -> None:
        if depth > MAX_DEPTH:
            self.depth_cut += 1
            return
        if len(self.seen) > self.max_nodes:
            self.capped = True
            return
        key = id(obj)
        if key in self._visited:
            return
        self._visited[key] = obj
        root = path if root is None else root
        if isinstance(obj, LinearOperator):
            self.seen[key] = (obj, path)
            self.root_of[key] = root
        if isinstance(obj, (np.ndarray, str, bytes, int, float, complex, bool, type(None), np.generic)):
            return
        if isinstance(obj, dict):
            for k, v in list(obj.items())[:200]:
                self.walk(v, f"{path}[{k!r}]", depth + 1, root)
            return
        if isinstance(obj, (list, tuple, set, frozenset)):
            for n, v in enumerate(list(obj)[:200]):
                self.walk(v, f"{path}[{n}]", depth + 1, root)
            return
        if not (type(obj).__module__ or "").startswith("orpheus"):
            return
        if inspect.isclass(obj) or inspect.isfunction(obj) or inspect.ismodule(obj):
            return
        held: dict[str, Any] = {}
        try:
            held.update(vars(obj))
        except TypeError:
            pass
        for slot in getattr(type(obj), "__slots__", ()) or ():
            if hasattr(obj, slot):
                held[slot] = getattr(obj, slot)
        for name, value in held.items():
            if not name.startswith("__"):
                self.walk(value, f"{path}.{name}", depth + 1, root)

    def derive_pass(self) -> None:
        """One pass: each instance found so far is asked for its derived forms, and the answers are walked."""
        for _, (op, path) in list(self.seen.items()):
            for name, call in DERIVED_FORMS:
                try:
                    result = call(op)
                except Exception as refusal:  # a form the operator refuses is not an instance; the refusals are counted by reason
                    self.refusals[f"{name} {type(refusal).__name__}"] += 1
                    continue
                self.walk(result, f"{path}.{name}", root=self.root_of[id(op)])


# ── the seeds ────────────────────────────────────────────────────────────────────────────────────────────────────────

SEED_FAILURES: list[tuple[str, str]] = []


def _attempt(label: str, make: Callable[[], Any]) -> Any:
    try:
        return make()
    except Exception as error:  # a seed that does not build is recorded, and the record is pinned
        SEED_FAILURES.append((label, type(error).__name__))
        return None


def realized_sum_seed(problem: Any) -> Any:
    """``RealizedSum(terms=(a, b))`` on the slab hub's own spaces: ``a`` a ``ScaledOrdinatePermutation`` of the slab fixture's
    boundary at its low face, ``b`` a ``RankOneReemission`` on the same face and method space. Every end of the three is an end the
    fixture builds, which ``seed_misfits`` asserts."""
    from orpheus.geometry.face import Face
    from orpheus.sn.boundary import realized_operators as RO

    base = problem.bc[Face(0, -1)]
    a = RO.ScaledOrdinatePermutation(alpha=0.3, permutation=base.permutation, face=base.face, partner=base.partner, method=base.method)
    b = RO.RankOneReemission(alpha=0.5, face=base.face, method=base.method)
    return RO.RealizedSum(terms=(a, b))


def _walk_ops(root: Any) -> list[Any]:
    walker = Walker()
    walker.walk(root, "r")
    return [op for op, _ in walker.seen.values()]


def _seed_sn_problem(put: Callable[..., None], k: str, p: Any) -> None:
    """The seeds of one SN problem under the key ``k``: the problem, its attributes, its splittings and Greens, the solver, the DSA correction and the bound walls."""
    from orpheus.sn.splitting import Splitting, resolve_schedule

    put(k, p, k)
    for a in ("pencil", "system", "fission", "four_spaces", "method_space", "full_field_space", "angular_trace", "predicted_kernel"):
        r = _attempt(f"{k}.{a}", lambda: getattr(p, a))
        if r is not None:
            put(f"{k}.{a}", r, k)
    for sch in ("jacobi", "gauss_seidel"):
        sp = _attempt(f"{k}.Splitting[{sch}]", lambda: Splitting.from_schedule(p.system, resolve_schedule(p, sch)))
        if sp is not None:
            put(f"{k}.split[{sch}]", sp, k)
            g = _attempt(f"{k}.split[{sch}].green", lambda: sp.green())
            if g is not None:
                put(f"{k}.split[{sch}].green", g, k)
    from orpheus.sn.solver import SNSolver

    so = _attempt(f"{k}.SNSolver", lambda: SNSolver(p))
    if so is not None:
        put(f"{k}.solver", so, k)
    from orpheus.sn.acceleration.dsa import DSACorrection

    d = _attempt(f"{k}.DSACorrection.from_problem", lambda: DSACorrection.from_problem(p))
    if d is not None:
        put(f"{k}.dsa", d, k)
    for face, rb in p.bc.items():
        put(f"{k}.bc[{face}]", rb, k)
        for nm in ("inner", "_derive_inner"):
            if hasattr(type(rb), nm):
                r = _attempt(f"{k}.bc[{face}].{nm}", lambda: (getattr(rb, nm)() if nm.startswith("_") else getattr(rb, nm)))
                if r is not None:
                    put(f"{k}.bc[{face}].{nm}", r, k)


def _seed_window(put: Callable[..., None], k: str, p: Any) -> None:
    """The windowed angular representation and sweep of a box problem."""
    from orpheus.sn.splitting import Splitting, resolve_schedule

    def window():
        from orpheus.sn.solver import _angular_representation

        sp = Splitting.from_schedule(p.system, resolve_schedule(p, "jacobi"))
        scat = next(t for t in _walk_ops(p.system.loss) if type(t).__name__ == "ScatteringOperator")
        rep = _angular_representation(scat, p)
        return rep, rep.precondition(sp.green().implicit_inverse)

    r = _attempt(f"{k}.windowed representation + precondition", window)
    if r is not None:
        put(f"{k}.window", r[0], k)
        put(f"{k}.windowed_sweep", r[1], k)


def _seed_cached_members(S: Mapping[str, Seed], put: Callable[..., None]) -> None:
    """Seed the cached members (a property read, or a method of no argument) of every operator the seeds reach so far."""
    # the cached members of the operators found so far (a property read, no argument)
    walker = Walker()
    for k, v in S.items():
        walker.walk(v.obj, k)
    for op, path in list(walker.seen.values()):
        for nm in ("kernel", "full_transfer_kernel", "full_fission_kernel", "isotropic_energy", "on_moment_domain"):
            if hasattr(type(op), nm):
                r = _attempt(f"{type(op).__name__}.{nm} @ {path}", lambda: getattr(op, nm)() if nm == "on_moment_domain" else getattr(op, nm))
                if isinstance(r, LinearOperator):
                    put(f"{path}.{nm}", r, S[walker.root_of[id(op)]].hub)
        if hasattr(type(op), "_moment_transfer"):
            for skip in (True, False):
                r = _attempt(f"{type(op).__name__}._moment_transfer({skip})", lambda: op._moment_transfer(skip_l0=skip))
                if r is not None:
                    put(f"{path}._moment_transfer[{skip}]", r, S[walker.root_of[id(op)]].hub)


def seeds() -> dict[str, Seed]:
    """The population's seeds, each carrying the hub whose spaces it is built on: the fixtures of the W1 harness, the direct seeds
    (built on the slab fixture's spaces, so keyed to the slab hub) and the ``RealizedSum`` seed (the slab fixture's own boundary
    operators). A seed that belongs to no hub (``None``) reads ``undecided``. The fixtures call mesh constructors (``Mesher``, ``Mesh2D``,
    ``DiffusionMesh``); the harness itself calls none."""
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.homogeneous.solver import HomogeneousProblem
    from orpheus.numerics import frame_faces as FF
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.sn.splitting import Splitting, resolve_schedule
    from tests.gates.cross_method.w1 import _fixtures as FX

    SEED_FAILURES.clear()
    S: dict[str, Seed] = {}

    def put(key: str, obj: Any, hub: str | None, fixture: bool = True) -> None:
        S[key] = Seed(obj, hub, fixture)

    problems = {f"sn_{kind}": FX.sn_problem(kind, 2)[0] for kind in ("slab", "sphere", "cylinder", "box")}
    problems["sn_slab_anisotropic"] = _attempt("slab scattering_order 1", lambda: problems["sn_slab"].with_scattering_order(1))
    problems["sn_box_p1"] = _attempt("box scattering_order 1", lambda: problems["sn_box"].with_scattering_order(1))
    problems = {k: v for k, v in problems.items() if v is not None}
    for k, p in problems.items():
        _seed_sn_problem(put, k, p)
    dm, ds, _ = FX.diffusion_problem(2)
    put("diffusion.mesh", dm, "diffusion")
    for a in ("loss", "leakage", "boundary", "fission", "pencil", "resolvent", "predicted_kernel", "eigen_posing"):
        r = _attempt(f"diffusion.{a}", lambda: getattr(ds, a))
        if r is not None:
            put(f"diffusion.{a}", r, "diffusion")
    hp = HomogeneousProblem(get_mixture("A", "2g"))
    put("homog", hp, "homog")
    for a in ("pencil", "loss", "production", "four_spaces", "eigen_posing", "predicted_kernel"):
        r = _attempt(f"homog.{a}", lambda: getattr(hp, a))
        if r is not None:
            put(f"homog.{a}", r, "homog")
    fr = _attempt("angular_frame(level_symmetric(4), 3)", lambda: FF.angular_frame(Quadrature.level_symmetric(4), 3))
    if fr is not None:
        put("frame", fr, None)
        for nm, make in (("CrossGramInverse.of", lambda: FF.CrossGramInverse.of(fr)),
                         ("conjugate", lambda: FF.conjugate(fr, IdentityOperator())),
                         ("basis_space", lambda: FF.basis_space(fr)), ("measure_space", lambda: FF.measure_space(fr))):
            r = _attempt(f"frame.{nm}", make)
            if r is not None:
                put(f"frame.{nm}", r, None)
    # direct seeds: the algebra constructors, and the two class seeds that no production path builds
    r = _attempt("2.5 * Identity", lambda: 2.5 * IdentityOperator())
    if r is not None:
        put("scalar_multiple", r, None)
    r = _attempt("PointwiseOperator()", numerics_operator.PointwiseOperator)
    if r is not None:
        put("pointwise_operator", r, None)
    from orpheus.numerics.elementary_operators import RankOneOperator
    from orpheus.numerics.functional import InnerProductFunctional
    if "sn_box" in problems:
        def outflow_restriction(p=problems["sn_box"]):
            space = p.method_space
            return space.restriction(next(iter(space.trace.summand_labels)), "outflow")

        r = _attempt("sn_box.method_space.restriction(first face, outflow)", outflow_restriction)
        if r is not None:
            put("sn_box.restriction", r, "sn_box")
    r = _attempt("RankOneOperator(ell, InnerProductFunctional(r, axis=0))",
                 lambda: RankOneOperator(np.array([1.0, 2, 3]), InnerProductFunctional(np.array([4.0, 5, 6]), axis=0)))
    if r is not None:
        put("gate_rank_one", r, None)
    from orpheus.numerics.assembled_operator import assemble

    r = _attempt("assemble(diffusion loss)", lambda: assemble(ds.loss))
    if r is not None:
        put("diffusion.assembled_loss", r, "diffusion", fixture=False)
    for k in ("sn_slab", "sn_box", "sn_box_p1", "sn_slab_anisotropic"):
        if k in problems:
            f = _attempt(f"{k}.fission.full_fission_kernel", lambda: problems[k].fission.full_fission_kernel)
            if f is not None:
                put(f"{k}.full_fission_kernel", f, k)
    for k in ("sn_box", "sn_box_p1"):
        if k in problems:
            _seed_window(put, k, problems[k])
    _seed_cached_members(S, put)
    # the bases no production path builds: direct construction from the fields of a subclass instance
    from orpheus.transport.operators.isotropic_transfer import IsotropicTransfer
    from orpheus.transport.operators.transfer import TransferOperator

    ops = _walk_ops(problems["sn_slab"].system.loss)  # the direct seeds are built on the slab's own spaces: keyed to the slab hub
    sc = next((o for o in ops if type(o).__name__ == "ScatteringOperator"), None)
    iso = next((o for o in ops if type(o).__name__ == "IsotropicScattering"), None)
    if sc is not None:
        r = _attempt("direct TransferOperator", lambda: TransferOperator(
            sc.transfer, domain=sc.domain, codomain=sc.codomain, flux_analysis=sc.flux_analysis, source_reconstruction=sc.source_reconstruction))
        if r is not None:
            put("direct_TransferOperator", r, "sn_slab", fixture=False)
    if iso is not None:
        r = _attempt("direct IsotropicTransfer", lambda: IsotropicTransfer(iso.transfer, domain=iso.domain, codomain=iso.codomain))
        if r is not None:
            put("direct_IsotropicTransfer", r, "sn_slab", fixture=False)
    # The RealizedSum seed no production path builds: posed on the slab hub's own boundary operators (its ends are ends the slab
    # fixture builds, which ``seed_misfits`` asserts), keyed to the slab hub and not built by its fixture.
    r = _attempt("realized_sum_seed()", lambda: realized_sum_seed(problems["sn_slab"]))
    if r is not None:
        put("realized_sum", r, "sn_slab", fixture=False)
    return S


# ── the hubs and the population ──────────────────────────────────────────────────────────────────────────────────────────


def _leaves(space: Any) -> Iterator[TensorSpace]:
    if isinstance(space, TensorSpace):
        yield space
    elif isinstance(space, DirectSumSpace):
        for label in space.summand_labels:
            yield from _leaves(space.summand(label))


@dataclasses.dataclass(frozen=True)
class Hub:
    """One problem's four-space square: the four spaces by role, the table of what each role carries on each axis label, the
    labels the square is built on, the role of the dual of each role's space (read from the spaces' own ``dual()``), and the ends
    of the operators the problem's fixture builds (``end_spaces``)."""
    name: str
    spaces: Mapping[str, Any]
    end_spaces: tuple[Any, ...] = dataclasses.field(default=(), compare=False, repr=False)

    def __post_init__(self) -> None:
        if tuple(self.spaces) != FS:
            raise ValueError(f"Hub {self.name!r}: the four spaces are {FS}, got {tuple(self.spaces)}")

    @functools.cached_property
    def table(self) -> dict[str, dict[str, set]]:
        table: dict[str, dict[str, set]] = {}
        for role in FS:
            by_label: dict[str, set] = collections.defaultdict(set)
            for leaf in _leaves(self.spaces[role]):
                for f in leaf.factors:
                    by_label[f.axis.label].add((f.kind.value, f.chart.value))
            table[role] = by_label
        return table

    @functools.cached_property
    def labels(self) -> frozenset[str]:
        return frozenset(label for by_label in self.table.values() for label in by_label)

    @functools.cached_property
    def role_of_dual(self) -> dict[str, str]:
        """For each role, the role of the hub whose space is the dual of that role's space (``NO_ROLE`` when none is)."""
        return {r: next((q for q in FS if self.spaces[q] == self.spaces[r].dual()), NO_ROLE) for r in FS}

    def with_end_spaces(self, ends: tuple[Any, ...]) -> Hub:
        return dataclasses.replace(self, end_spaces=ends)


@dataclasses.dataclass(frozen=True)
class Seed:
    """What the walk starts from: the object, the hub whose spaces it is built on (``None``: it belongs to no hub, and every
    object reached from it is counted beside its class and sets no verdict), and whether the hub's fixture built it (a seed built here is asserted to stand
    on the hub's own spaces: ``seed_misfits``). The window seeds and the cached members are read from the fixture's operators and stand on
    moment spaces, off the square by construction, so they stay ``fixture=True``: the assertion has teeth for the five seeds the harness builds
    from spaces and for ``diffusion.assembled_loss``."""
    obj: Any
    hub: str | None
    fixture: bool = True

    def __post_init__(self) -> None:
        if self.hub is not None and (not isinstance(self.hub, str) or not self.hub):
            raise ValueError(f"Seed: the hub is None or the name of a hub, got {self.hub!r}")


@dataclasses.dataclass(frozen=True)
class Instance:
    cls: str
    path: str
    seed: str
    derived: bool
    hub: str | None
    op: Any = dataclasses.field(compare=False, repr=False)

    def __post_init__(self) -> None:
        if not self.cls or not self.path or not self.seed:
            raise ValueError("Instance: the class name, the path and the seed key must be non-empty")
        if not isinstance(self.op, LinearOperator):
            raise TypeError(f"Instance: op must be a LinearOperator, got {type(self.op).__name__}")


@dataclasses.dataclass(frozen=True)
class Population:
    instances: tuple[Instance, ...]
    n_structural: int
    capped: bool
    seed_failures: tuple[tuple[str, str], ...]
    hubs: Mapping[str, Hub]
    seeds: Mapping[str, Seed]
    depth_cut: int = 0
    refusals: Mapping[str, int] = dataclasses.field(default_factory=dict)

    def __post_init__(self) -> None:
        if not 0 <= self.n_structural <= len(self.instances):
            raise ValueError(f"Population: {self.n_structural} structural objects of {len(self.instances)}")
        unknown = {i.hub for i in self.instances if i.hub is not None} - set(self.hubs)
        if unknown:
            raise ValueError(f"Population: objects name hubs with no four spaces: {sorted(unknown)}")
        for i in self.instances:
            if i.seed not in self.seeds or self.seeds[i.seed].hub != i.hub:
                raise ValueError(f"Population: the hub of an object is the hub of its seed; {i.path!r} has hub {i.hub!r}, seed {i.seed!r}")

    @property
    def n_derived(self) -> int:
        return len(self.instances) - self.n_structural


def _hubs(S: Mapping[str, Seed]) -> dict[str, Hub]:
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.homogeneous.solver import HomogeneousProblem

    hubs: dict[str, Hub] = {}
    for key, seed in S.items():
        if key.startswith("sn_") and "." not in key:
            hubs[key] = Hub(key, _four(seed.obj.four_spaces))
    hubs["diffusion"] = Hub("diffusion", _four(S["diffusion.mesh"].obj.four_spaces))
    hubs["homog"] = Hub("homog", _four(S["homog"].obj.four_spaces))
    return hubs


def _four(four_spaces: Any) -> dict[str, Any]:
    return {role: getattr(four_spaces, role) for role in FS}


def _contains(spaces: list[Any], space: Any) -> bool:
    return any(space == s for s in spaces)


def build_population() -> Population:
    S = seeds()
    walker = Walker()
    for key, seed in S.items():
        walker.walk(seed.obj, key, root=key)
    n_structural = len(walker.seen)
    walker.derive_pass()
    hubs = _hubs(S)
    fixture_ends: dict[str, list[Any]] = {h: [] for h in hubs}
    rows = []
    for k, (op, path) in walker.seen.items():
        root = walker.root_of[k]
        hub = S[root].hub
        derived = any(t in path for t in (".H", ".inverse()", ".dual()"))
        if hub is not None and S[root].fixture and not derived:
            for end in (op.domain, op.codomain):
                if end is not None and not _contains(fixture_ends[hub], end):
                    fixture_ends[hub].append(end)
        rows.append(Instance(type(op).__qualname__, path, root, derived, hub, op))
    hubs = {h: hub.with_end_spaces(tuple(fixture_ends[h])) for h, hub in hubs.items()}
    return Population(tuple(rows), n_structural, walker.capped, tuple(SEED_FAILURES), hubs, S, walker.depth_cut, dict(walker.refusals))


def hubless_only_classes(population: Population) -> list[str]:
    """The classes judged only through seeds that belong to no hub (every object reads ``undecided``), sorted."""
    judged = {i.cls for i in population.instances if i.hub is not None}
    return sorted({i.cls for i in population.instances} - judged)


def seed_misfits(population: Population) -> list[tuple[str, str]]:
    """A seed keyed to a hub is a fact asserted: every end of every object the seed itself holds (not the forms derived from it) is
    one of the end spaces the hub's fixture builds. Returns ``(seed key, path)`` of each object with an end that is not."""
    out = []
    for inst in population.instances:
        seed = population.seeds[inst.seed]
        if seed.hub is None or inst.derived:
            continue
        ends = population.hubs[seed.hub].end_spaces
        if any(end is not None and not _contains(list(ends), end) for end in (inst.op.domain, inst.op.codomain)):
            out.append((inst.seed, inst.path))
    return out


# ── the verdict function ─────────────────────────────────────────────────────────────────────────────────────────────────


def end_roles(space: Any, hub: Hub) -> tuple[set, set]:
    """(the roles of the hub consistent with every factor of every leaf of ``space``, the axis labels the hub's square lacks)."""
    table = hub.table
    roles = set(FS)
    foreign: set[str] = set()
    for leaf in _leaves(space):
        labels = {f.axis.label for f in leaf.factors}
        foreign |= labels - hub.labels
        for f in leaf.factors:
            v = (f.kind.value, f.chart.value)
            roles &= {r for r in FS if v in table[r].get(f.axis.label, set())}
    return roles, foreign


def _awaits_placement(op: Any) -> bool:
    canonical = getattr(numerics_operator, "CanonicalMap", None)
    return canonical is not None and isinstance(op, canonical)


def verdict(op: Any, hub: Hub | None) -> tuple[Verdict, str]:
    """The verdict of one instance on its hub (``None``: built outside any hub). Three questions are answered before the first
    member of ``Verdict``: an end that is ``None`` (``NO_ENDS``, or ``UNPLACED`` for a ``CanonicalMap`` awaiting its ends), no hub
    (``UNDECIDED``), a class without a row in the ledger (``UNDECIDED``). Then the checks run in the order of the members of
    ``Verdict``: ``OFF_SQUARE`` for every pattern (an end with an axis the hub's square lacks), then the pattern's own reading
    (``WRONG_SPACE``, ``WRONG_VARIANCE``, ``FITS``)."""
    d, c = op.domain, op.codomain
    if d is None or c is None:
        if _awaits_placement(op):
            return Verdict.UNPLACED, "an unplaced canonical map awaits its ends"
        return Verdict.NO_ENDS, "None end: " + ",".join(n for n, x in (("domain", d), ("codomain", c)) if x is None)
    if hub is None:
        return Verdict.UNDECIDED, "no hub's four spaces for this instance (built outside a hub)"
    pattern = pattern_of(op, hub.role_of_dual)
    if pattern is None:
        return Verdict.UNDECIDED, "no row in the ledger (class not in the end-pattern table)"
    (rd, fd), (rc, fc) = end_roles(d, hub), end_roles(c, hub)
    if fd | fc:
        return Verdict.OFF_SQUARE, f"an end has leaves on axes the hub's square lacks: {sorted(fd | fc)}"
    return pattern.reading(d, c, rd, rc)


def class_readings(population: Population) -> dict[str, tuple[Verdict, int, int]]:
    """The reading of each class as ``(verdict, k, N)``: the worst verdict over its hub-keyed objects on the square, and ``k`` of its ``N``
    objects off the square. An object with no hub is counted in ``N`` and sets nothing: a class reads ``OFF_SQUARE`` when every hub-keyed
    object is off the square, and reads as its hub-less objects only when it has no hub-keyed one (``hubless_counts`` says how many)."""
    on: dict[str, Verdict] = {}
    anyhub: set[str] = set()
    fallback: dict[str, Verdict] = {}
    off: collections.Counter[str] = collections.Counter()
    total: collections.Counter[str] = collections.Counter()
    for inst in population.instances:
        v, _ = verdict(inst.op, population.hubs.get(inst.hub) if inst.hub is not None else None)
        total[inst.cls] += 1
        if inst.hub is None:
            if inst.cls not in fallback or v < fallback[inst.cls]:
                fallback[inst.cls] = v
            continue
        anyhub.add(inst.cls)
        if v is Verdict.OFF_SQUARE:
            off[inst.cls] += 1
        elif inst.cls not in on or v < on[inst.cls]:
            on[inst.cls] = v
    return {cls: ((on.get(cls, Verdict.OFF_SQUARE) if cls in anyhub else fallback[cls]), off[cls], total[cls]) for cls in total}


def hubless_counts(population: Population) -> dict[str, int]:
    """The objects of each class built outside every hub (they are counted beside the class and do not set its verdict)."""
    return dict(sorted(collections.Counter(i.cls for i in population.instances if i.hub is None).items()))


def class_verdicts(population: Population) -> dict[str, Verdict]:
    """The verdict of each class over its on-square objects (``OFF_SQUARE`` when none is on the square)."""
    return {cls: reading[0] for cls, reading in class_readings(population).items()}


def verdict_counts(verdicts: Mapping[str, Verdict], names: frozenset[str] | None = None) -> dict[str, int]:
    """The class counts by verdict label, in the order of ``Verdict``, over ``names`` (every class if ``None``)."""
    bad = sorted(str(v) for v in verdicts.values() if not isinstance(v, Verdict))
    if bad:
        raise ValueError(f"verdict_counts: not verdicts: {bad}; the verdicts are {[v.label for v in Verdict]}")
    chosen = [v for k, v in verdicts.items() if names is None or k in names]
    return {v.label: chosen.count(v) for v in Verdict if chosen.count(v)}


def ledger_counts(names: frozenset[str] | None = None) -> dict[str, int]:
    """The same counts, read from the ledger's own verdict column."""
    return verdict_counts({k: row[1] for k, row in CLASS_LEDGER.items()}, names)


def numerics_class_names() -> frozenset[str]:
    return frozenset(c.__qualname__ for c in all_operator_classes() if is_concrete(c) and c.__module__.startswith("orpheus.numerics."))


# ── the three planted controls of the verdict function (DW-A1's column) ──────────────────────────────────────────────


def _synth(name: str, domain: Any, codomain: Any) -> LinearOperator:
    """An atom of class ``name`` (so its row of the ledger applies) with the declared ends, and an identity action that
    is its own transpose and inverse, so ``.H``, ``.dual()`` and ``.inverse()`` can be built over it."""
    cls = type(name, (LinearOperator,), dict(domain=property(lambda s: domain), codomain=property(lambda s: codomain),
                                              apply=lambda s, x: x, apply_transpose=lambda s, y: y, solve=lambda s, y: y,
                                              is_invertible=True, is_adjointable=True))
    return cls()


def planted_verdicts(population: Population) -> list[tuple[str, Verdict, Verdict]]:
    """``(what is planted, want, got)`` for the planted controls of the verdict function, each on a hub's own spaces. Every branch
    that can read a verdict has a planted positive beside its planted negative: the foreign label (off-square), a domain on no space
    of the hub (wrong space), the cod of an arrow that is not its role (wrong variance), a ``None`` end (no ends), an ``arrow``
    bound the right way round (FITS) and the wrong way round (wrong variance), a Riesz leg that obeys its own law and one that does
    not, a ``same`` and a ``free`` atom. A verdict function that reads an arrow backwards, never reads FITS, or reads ``partner``
    as ``same`` reddens one of them."""
    slab, homog = population.hubs["sn_slab"], population.hubs["homog"]
    ax = Axis.on_finite_set("planted_label", (2,), DiagonalMetric(np.ones(2)))
    foreign = TensorSpace.of_axes(Factor(ax, Variance(Kind.FUNCTION, VarianceChart.DENSITY), Subquotient.whole(2)))
    sf, hf = slab.spaces, homog.spaces
    out = []
    for what, name, want, hub, d, c in (
            ("(W, V): domain on a foreign label", "MultiplicationOperator", Verdict.OFF_SQUARE, slab, foreign, sf["flux"]),
            ("(V, V.dual()) on the slab, where no space is the dual of flux", "MultiplicationOperator", Verdict.WRONG_SPACE, slab, sf["flux"], sf["flux"].dual()),
            ("(V, V.dual()) on the homogeneous hub", "MultiplicationOperator", Verdict.WRONG_VARIANCE, homog, hf["flux"], hf["flux"].dual()),
            ("a literal None end", "MultiplicationOperator", Verdict.NO_ENDS, slab, None, sf["flux"]),
            ("arrow, flux -> source", "MultiplicationOperator", Verdict.FITS, slab, sf["flux"], sf["source"]),
            ("arrow, source -> flux (the wrong way round)", "MultiplicationOperator", Verdict.WRONG_VARIANCE, slab, sf["source"], sf["flux"]),
            ("Riesz lowering leg, V -> V.dual(), on the slab", "RieszLeg", Verdict.FITS, slab, sf["flux"], sf["flux"].dual()),
            ("Riesz lowering leg, V -> V (not the dual)", "RieszLeg", Verdict.WRONG_VARIANCE, slab, sf["flux"], sf["flux"]),
            ("Riesz raising leg, V.dual() -> V", "RieszLeg", Verdict.FITS, slab, sf["flux"].dual(), sf["flux"]),
            ("same, flux -> flux", "PermutationOperator", Verdict.FITS, slab, sf["flux"], sf["flux"]),
            ("same, flux -> source", "PermutationOperator", Verdict.WRONG_VARIANCE, slab, sf["flux"], sf["source"]),
            ("free, flux -> source", "DiagonalOperator", Verdict.FITS, slab, sf["flux"], sf["source"])):
        got, _ = verdict(_synth(name, d, c), hub)
        out.append((what, want, got))
    return out


def wrapper_readings(population: Population) -> dict[str, Verdict]:
    """A correctly bound synthetic atom ``A: flux -> source`` on the homogeneous hub (the hub whose spaces are each other's duals),
    and the verdict of ``A``, of ``A.H`` (``source -> flux``), of its inverse (``source -> flux``) and of its dual
    (``importance -> response``, the duals of the swapped ends): each reads FITS, by its own law."""
    hub = population.hubs["homog"]
    atom = _synth("MultiplicationOperator", hub.spaces["flux"], hub.spaces["source"])
    forms = {"atom": atom, "adjoint": AdjointOperator(atom), "inverse": InverseOperator(atom), "dual": _DualOperator(atom)}
    return {name: verdict(op, hub)[0] for name, op in forms.items()}


# ── the measurement: where the dual of a role's space is not a space of the hub ──────────────────────────────────────────


def riesz_census(population: Population) -> dict[str, Any]:
    """On how many hubs ``flux.dual()`` is not the hub's response space (the slab: angular function-integrated against
    function-density), which hubs, and how many Riesz-leg objects stand on them. A measurement for the question of kinds
    (wave W3), not a verdict on the legs, which are judged by their own law."""
    broken = sorted(name for name, hub in population.hubs.items() if hub.role_of_dual["flux"] != "response")
    legs = [i for i in population.instances if i.cls == "RieszLeg" and i.hub is not None]
    on_broken = [i for i in legs if i.hub in broken]
    return {"hubs": len(population.hubs), "broken": broken, "legs": len(legs), "legs_on_broken": len(on_broken)}


# ── the shortcut table: the 27 sites of the shortcut census, each on a full-rank and a singular space ─────────────────
# A shortcut returns a stored object where a round trip would compute it. Seventeen of the 27 sites compare two matrices of ``V -> W``
# and are read on three blocks by ``block_readings`` (S4 reads a round-trip residual on the same blocks, S7 a definition defect), the one definition of the columns: the whole chart (every coordinate, kernel
# ones included), the two-sided live block ``P_W (.) P_V`` (where a computed double adjoint equals ``A`` whether or not ``A`` leaks
# the kernel, so it cannot see a leak) and the CODOMAIN-SIDE live block ``P_W (.)`` (every input, the output on the live coordinates
# of the codomain), which reads the leak ``|P_W A (I - P_V)|``. The projectors come from each end's ``Subquotient.live``
# (``live_coordinates``). Seven sites (S6, S11, S12, S18, S19, S25, S27) have no space to restrict, or no object built: they read
# one vector residual or one geometry object, and their three columns are that reading by construction (``_plain``). S26 and the
# singular-space rows of S19 and S24 are not read (``NOT_TESTABLE`` of the gate).

TOL = 1e-10
_DV = Variance(Kind.FUNCTION, VarianceChart.DENSITY)
W_FULL = [1.0, 2.0, 0.5]
W_SING = [1.0, 1.0, 0.0]
SPACE_NAMES = ("full rank", "singular", "singular, A keeps the kernel", "singular, contracted axis")


def _axis(label: str, weights: list[float]) -> Axis:
    return Axis.on_finite_set(label, (len(weights),), DiagonalMetric(np.asarray(weights, float)))


def _subquotient(weights: list[float]) -> Subquotient:
    n = len(weights)
    kernel = tuple(i for i, x in enumerate(weights) if x == 0.0)
    return Subquotient(Coord(n, tuple(range(n))), Coord(n, kernel)) if kernel else Subquotient.whole(n)


def _space1(weights: list[float]) -> TensorSpace:
    return TensorSpace.of_axes(Factor(_axis("V", weights), _DV, _subquotient(weights)))


class _DenseOp(LinearOperator):
    """A dense matrix operator, adjointable and invertible, on given ends."""

    def __init__(self, M: Any, d: Any, c: Any) -> None:
        self.M = np.asarray(M, float)
        self._d = d
        self._c = c

    @property
    def is_adjointable(self) -> bool:
        return True

    @property
    def is_invertible(self) -> bool:
        return True

    @property
    def domain(self) -> Any:
        return self._d

    @property
    def codomain(self) -> Any:
        return self._c

    def apply(self, x: Any) -> Any:
        return (self.M @ np.asarray(x).ravel()).reshape(self._c.shape)

    def apply_transpose(self, x: Any) -> Any:
        return (self.M.T @ np.asarray(x).ravel()).reshape(self._d.shape)

    def solve(self, b: Any) -> Any:
        return np.linalg.solve(self.M, np.asarray(b).ravel()).reshape(self._d.shape)

    def solve_transpose(self, b: Any) -> Any:
        return np.linalg.solve(self.M.T, np.asarray(b).ravel()).reshape(self._c.shape)

    @property
    def is_transpose_invertible(self) -> bool:
        return True

    def inverse(self) -> Any:
        return InverseOperator(self)


# well conditioned, leaks every coordinate into every other, so a kernel coordinate leaks into the visible ones
_MA = np.array([[1.0, 0.1, 0.5], [0.2, 1.3, 0.7], [0.2, 0.1, 1.6]])
_MK = np.array([[1.0, 0.4, 0.0], [0.3, 1.2, 0.0], [0.0, 0.0, 0.0]])    # ker G in ker A (column 2 zero) and range A in range G (row 2 zero)
_MKI = np.array([[1.0, 0.4, 0.0], [0.3, 1.2, 0.0], [0.0, 0.0, 1.0]])   # invertible, block-decoupled from the kernel coordinate
_MB = np.array([[1.2, 0.0, 0.3], [0.4, 0.9, 0.0], [0.1, 0.2, 1.1]])


def _dense(op: Any, dom: Any, cod: Any) -> np.ndarray:
    n = dom.n_coordinates
    return np.stack([np.asarray(op.apply(np.eye(n)[i].reshape(dom.shape))).ravel() for i in range(n)], axis=1)


def _dev(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.abs(a - b).max() / max(1.0, np.abs(b).max()))


def _live(space: Any) -> np.ndarray:
    return np.where(np.abs(np.asarray(space.apply_metric(np.ones(space.shape))).ravel()) > 0)[0]


def _defect(A: Any, Hh: Any, V: Any, W: Any, *, x_live: bool, y_live: bool, n: int = 24) -> float:
    """``max |<A x, y>_W - <x, H y>_V|`` over random ``x`` in ``V``, ``y`` in ``W``; each side optionally restricted to its live coordinates."""
    rng = np.random.default_rng(0)
    mv = np.zeros(V.n_coordinates)
    mv[_live(V) if x_live else slice(None)] = 1
    mw = np.zeros(W.n_coordinates)
    mw[_live(W) if y_live else slice(None)] = 1
    worst = 0.0
    for _ in range(n):
        x = (rng.standard_normal(V.n_coordinates) * mv).reshape(V.shape)
        y = (rng.standard_normal(W.n_coordinates) * mw).reshape(W.shape)
        lhs = W.inner_product(np.asarray(A.apply(x)).reshape(W.shape), y)
        rhs = V.inner_product(x, np.asarray(Hh.apply(y)).reshape(V.shape))
        worst = max(worst, abs(lhs - rhs))
    return float(worst)


@dataclasses.dataclass(frozen=True)
class ShortcutReading:
    """One site on one space: the deviation of the stored object from the computed one, whole chart / two-sided live block /
    codomain-side live block, and the definition defect of the adjoint pair on the same three. ``None``: not read."""

    site: str
    space: str
    whole: float | None
    two_sided: float | None
    codomain_side: float | None
    defect_whole: float | None
    defect_two_sided: float | None
    defect_codomain_side: float | None
    note: str
    tolerance: float = TOL

    def __post_init__(self) -> None:
        if self.site not in SITES:
            raise ValueError(f"ShortcutReading: unknown site {self.site!r}")
        if self.space not in SPACE_NAMES:
            raise ValueError(f"ShortcutReading: unknown space {self.space!r}")
        if not (isinstance(self.tolerance, float) and self.tolerance > 0.0):
            raise ValueError(f"ShortcutReading {self.site}/{self.space}: tolerance must be a positive float, got {self.tolerance!r}")
        for name in ("whole", "two_sided", "codomain_side", "defect_whole", "defect_two_sided", "defect_codomain_side"):
            value = getattr(self, name)
            if value is not None and not (np.isfinite(value) and value >= 0.0):
                raise ValueError(f"ShortcutReading {self.site}/{self.space}: {name} must be a finite non-negative deviation, got {value!r}")

    def exact_on(self, column: str) -> bool | None:
        dev = {"whole": self.whole, "two_sided": self.two_sided, "codomain_side": self.codomain_side}[column]
        dfn = {"whole": self.defect_whole, "two_sided": self.defect_two_sided, "codomain_side": self.defect_codomain_side}[column]
        if dev is None and dfn is None:
            return None
        return bool((dev is None or dev < self.tolerance) and (dfn is None or dfn < self.tolerance))


def _spaces() -> dict[str, TensorSpace]:
    return {"full rank": _space1(W_FULL), "singular": _space1(W_SING), "singular, A keeps the kernel": _space1(W_SING),
            "singular, contracted axis": _space1(W_SING)}


def _two_axis(weights_k: list[float], weights_r: list[float]) -> TensorSpace:
    return TensorSpace.of_axes(Factor(_axis("k", weights_k), _DV, _subquotient(weights_k)), Factor(_axis("r", weights_r), _DV, _subquotient(weights_r)))


def live_coordinates(space: Any) -> np.ndarray:
    """The flat indices of the live coordinates of a ``TensorSpace``, from the ``Subquotient.live`` of each of its factors (a factor with
    no declared live set is live everywhere): the projector of the codomain-side and two-sided blocks."""
    per_factor = [np.asarray(f.sk.live if f.sk.live is not None else range(f.sk.n), dtype=int) for f in space.factors]
    shape = tuple(f.sk.n for f in space.factors)
    grids = np.meshgrid(*per_factor, indexing="ij")
    return np.sort(np.ravel_multi_index(tuple(g.ravel() for g in grids), shape))


def block_readings(computed: np.ndarray, stored: np.ndarray, V: Any, W: Any) -> dict[str, float]:
    """The deviation of a ``stored`` matrix from the ``computed`` one on the three blocks of ``V -> W``: the whole chart, the two-sided
    live block ``P_W (.) P_V`` and the codomain-side live block ``P_W (.)`` (every input, the output on the live coordinates of ``W``).
    The one definition of the three columns; the projectors come from each end's ``Subquotient.live``."""
    if computed.shape != stored.shape or computed.shape != (W.n_coordinates, V.n_coordinates):
        raise ValueError(f"block_readings: matrices {computed.shape} and {stored.shape} are not {(W.n_coordinates, V.n_coordinates)}")
    lv, lw = live_coordinates(V), live_coordinates(W)
    return dict(whole=_dev(computed, stored), two_sided=_dev(computed[np.ix_(lw, lv)], stored[np.ix_(lw, lv)]),
                codomain_side=_dev(computed[lw, :], stored[lw, :]))


def _blocks(computed: np.ndarray, stored: np.ndarray, V: Any, W: Any, defect: float | None = None, note: str = "") -> dict[str, Any]:
    """A site read on the three blocks by ``block_readings``; ``defect`` (a definition defect with no restriction of its own) stands on all three."""
    return dict(**block_readings(computed, stored, V, W), defect_whole=defect, defect_two_sided=defect, defect_codomain_side=defect, note=note)


def _plain(whole: float | None, defect: float | None = None, note: str = "") -> dict[str, Any]:
    """A site read on one vector residual or one geometry object, with no space of its own to restrict (the identity's inverse, a stateless
    dyad, the metric's own dual, a derivation tier): its three columns are that one reading, by construction and not by measurement."""
    return dict(whole=whole, two_sided=whole, codomain_side=whole, defect_whole=defect, defect_two_sided=defect, defect_codomain_side=defect, note=note)


def _site_readings(space_name: str, spaces: Mapping[str, TensorSpace], realized_box: Any, diffusion_resolvent: Any) -> dict[str, Callable[[], dict[str, Any]]]:
    V = spaces[space_name]
    keep = space_name == "singular, A keeps the kernel"
    MAx = _MK if keep else _MA
    MAinv = _MKI if keep else _MA
    L = _live(V)
    n = V.n_coordinates
    sing = V.rank < n

    def mat(op: Any, d: Any = V, c: Any = V) -> np.ndarray:
        return _dense(op, d, c)

    def s1() -> dict[str, Any]:
        A = _DenseOp(MAx, V, V)
        H = A.H
        HH = H.H
        if HH is not A:
            raise RuntimeError("S1: no shortcut taken")
        Hc = AdjointOperator(H)
        a, b = mat(Hc), mat(A)
        return dict(**block_readings(a, b, V, V),
                    defect_whole=_defect(H, HH, V, V, x_live=False, y_live=False), defect_two_sided=_defect(H, HH, V, V, x_live=True, y_live=True),
                    defect_codomain_side=_defect(H, HH, V, V, x_live=False, y_live=True), note="H.H is A: True")

    def s2() -> dict[str, Any]:
        A = _DenseOp(MAx, V, V)
        D = A.dual()
        if D.dual() is not A:
            raise RuntimeError("S2: no shortcut taken")
        return _blocks(mat(_DualOperator(D)), mat(A), V, V, None, "D.dual() is A")

    def s3() -> dict[str, Any]:
        A = _DenseOp(MAinv, V, V)
        I = InverseOperator(A)
        if I.inverse() is not A:
            raise RuntimeError("S3: no shortcut taken")
        return _blocks(np.linalg.inv(mat(I)), mat(A), V, V, None, "I.inverse() is A")

    def s4() -> dict[str, Any]:
        A = _DenseOp(MAinv, V, V)
        Hi = A.H.inverse()
        Mh = mat(A.H)
        resid = Mh @ mat(Hi) - np.eye(n)                      # does the returned object invert the TRUE adjoint?
        whole = float(np.abs(resid).max())
        live2 = _dev(Mh[np.ix_(L, L)] @ mat(Hi)[np.ix_(L, L)], np.eye(len(L)))
        cod = float(np.abs(resid[L, :]).max())
        return dict(whole=whole, two_sided=live2, codomain_side=cod, defect_whole=None, defect_two_sided=None, defect_codomain_side=None,
                    note=f"round trip (A.H)(shortcut) - I; rank of the true adjoint {int(np.linalg.matrix_rank(Mh))} of {n}")

    def s5() -> dict[str, Any]:
        A = _DenseOp(MAinv, V, V)
        return _blocks(mat(A.dual().inverse()), np.linalg.inv(mat(A.dual())), V, V)

    def s6() -> dict[str, Any]:
        I = IdentityOperator()
        if I.inverse() is not I:
            raise RuntimeError("S6: no shortcut taken")
        x = np.random.default_rng(0).standard_normal(V.shape)
        return _plain(float(np.abs(np.asarray(I.inverse().apply(x)) - x).max()), None, "stateless (no ends); exact by construction")

    def s7() -> dict[str, Any]:
        I = IdentityOperator()
        if I.adjoint() is not I:
            raise RuntimeError("S7: no shortcut taken")
        d = _defect(I, I, V, V, x_live=False, y_live=False)
        return dict(whole=None, two_sided=None, codomain_side=None, defect_whole=d, defect_two_sided=_defect(I, I, V, V, x_live=True, y_live=True),
                    defect_codomain_side=_defect(I, I, V, V, x_live=False, y_live=True), note="definition defect of (I, I.H) on V")

    def s8() -> dict[str, Any]:
        Z = ZeroMorphism(domain=V, codomain=V)
        Hz = Z.adjoint()
        return _blocks(mat(Hz), np.zeros((n, n)), V, V, _defect(Z, Hz, V, V, x_live=False, y_live=False), "constructs, no stored object returned")

    def axis_site(which: str) -> dict[str, Any]:
        from orpheus.numerics.axis_marginal import AxisRetractionOperator

        if space_name == "singular, contracted axis":
            full = _two_axis(W_SING, W_FULL)
        elif sing:
            full = _two_axis([1.0, 2.0, 0.5, 1.5], W_SING)
        else:
            full = _two_axis([1.0, 2.0, 0.5, 1.5], W_FULL)
        R = AxisRetractionOperator.of(full, "k")
        P = R.H
        marg = R.codomain
        if which == "R":
            if P.H is not R:
                raise RuntimeError("S9: no shortcut taken")
            a, b = mat(P, marg, full), mat(AdjointOperator(R), marg, full)
            return dict(**block_readings(a, b, marg, full),
                        defect_whole=_defect(R, P, full, marg, x_live=False, y_live=False), defect_two_sided=_defect(R, P, full, marg, x_live=True, y_live=True),
                        defect_codomain_side=_defect(R, P, full, marg, x_live=False, y_live=True), note="R.H (stored pullback) vs AdjointOperator(R)")
        Rr = P.H
        a, b = mat(Rr, full, marg), mat(AdjointOperator(P), full, marg)
        return dict(**block_readings(a, b, full, marg),
                    defect_whole=_defect(P, Rr, marg, full, x_live=False, y_live=False), defect_two_sided=_defect(P, Rr, marg, full, x_live=True, y_live=True),
                    defect_codomain_side=_defect(P, Rr, marg, full, x_live=False, y_live=True), note="P.H (stored retraction) vs AdjointOperator(P)")

    def s11() -> dict[str, Any]:
        w = W_SING if sing else W_FULL
        G = DiagonalMetric(np.asarray(w, float))
        DD = G.dual().dual()
        x = np.random.default_rng(0).standard_normal(3)
        computed = np.linalg.pinv(np.linalg.pinv(np.diag(np.asarray(w))))
        return _plain(float(np.abs(np.asarray(DD.apply(x)) - computed @ x).max()), None, f"D.dual() is the primal: {DD is G}")

    def s12() -> dict[str, Any]:
        fresh = V.dual()._make_dual() if hasattr(V.dual(), "_make_dual") else None
        ok = (fresh == V) if fresh is not None else None
        return _plain(0.0 if ok else 1.0, None, f"V.dual().dual() is V: {V.dual().dual() is V}; recomputed V** == V: {ok}")

    def s13() -> dict[str, Any]:
        from orpheus.numerics.green_operator import GreenOperator

        M = _DenseOp(np.diag([2.0, 2.5, 3.0]) + 0.1 * (_MB - np.diag(np.diag(_MB))), V, V)
        Nn = _DenseOp(0.2 * _MB, V, V)
        G = GreenOperator(M, Nn, tol=1e-12, max_iter=500)
        GD = G.dual()
        Am = M.M - Nn.M
        return _blocks(mat(GD.dual()), np.linalg.inv(Am), V, V, _dev(mat(GD), np.linalg.inv(Am.T)), f"GD.dual() is G: {GD.dual() is G}")

    def s14() -> dict[str, Any]:
        S = linear_combination(((1.0, _DenseOp(_MA, V, V)), (2.0, _DenseOp(_MB, V, V))))
        return _blocks(mat(S.dual()), (_MA + 2 * _MB).T, V, V, None, "recombination of the terms' duals")

    def s15() -> dict[str, Any]:
        S = linear_combination(((2.0, _DenseOp(_MA, V, V)),))
        return _blocks(mat(S.inverse()), np.linalg.inv(2.0 * _MA), V, V, None, f"type {type(S).__name__}")

    def s16() -> dict[str, Any]:
        P = composition(_DenseOp(_MA, V, V), _DenseOp(_MB, V, V))
        return _blocks(mat(P.dual()), (_MA @ _MB).T, V, V, None, "reversed product of duals")

    def s17() -> dict[str, Any]:
        P = composition(_DenseOp(_MA, V, V), _DenseOp(_MB, V, V))
        return _blocks(mat(P.inverse()), np.linalg.inv(_MA @ _MB), V, V, None, f"returns {type(P.inverse()).__name__}")

    def s18() -> dict[str, Any]:
        from orpheus.numerics.elementary_operators import DiagonalOperator

        a = DiagonalOperator(np.array([1.0, 2.0]), shape=(2, 3), spans=(0,))
        b = DiagonalOperator(np.array([1.5, 0.5, 2.0]), shape=(2, 3), spans=(1,))
        T = a & b
        x = np.random.default_rng(0).standard_normal((2, 3))
        return _plain(float(np.abs(np.asarray(T.inverse().apply(np.asarray(T.apply(x)))) - x).max()), None, "round trip T^-1 T x, no space on the operator")

    def s19() -> dict[str, Any]:
        if sing:
            raise RuntimeError("no ravellable template on a singular space")
        try:
            diffusion_resolvent.inverse()
        except Exception as error:
            raise RuntimeError(f"the production instance refuses its own inverse by guard: {type(error).__name__}") from error
        return _plain(None, None, "inverse minted")

    def s20() -> dict[str, Any]:
        from orpheus.numerics.elementary_operators import PermutationOperator

        P = PermutationOperator(np.array([2, 0, 1]), axis=0, domain=V, codomain=V)
        return _blocks(mat(P.inverse()) @ mat(P), np.eye(3), V, V, None, "P^-1 P = I")

    def pencil_like(which: str) -> dict[str, Any]:
        from orpheus.numerics.pencil import OperatorPencil

        A = _DenseOp(MAx, V, V)
        B = _DenseOp(_MB * (np.asarray(W_SING) != 0) if keep else _MB, V, V)  # where A keeps the kernel the second member keeps it too
        P = OperatorPencil(A, B)
        if which == "S21":
            HH = P.H.H
            lhs_H, lhs_HH, shortcut = P.H.lhs, HH.lhs, HH.lhs is A
        elif which == "S22":
            from orpheus.homogeneous.solver import HomogeneousProblem
            from orpheus.data.macro_xs.synthetic import get_mixture

            E0 = HomogeneousProblem(get_mixture("A", "2g")).eigen_posing
            E = type(E0)(P, E0.spectral_map)
            HH = E.H().H()
            lhs_H, lhs_HH, shortcut = E.H().pencil.lhs, HH.pencil.lhs, HH.pencil.lhs is A
        else:
            from orpheus.numerics.posing import SourcePosing

            q = V.member(np.ones(n))
            Q = SourcePosing(A, q)
            QH = Q.H(q)
            QHH = QH.H(q)
            lhs_H, lhs_HH, shortcut = QH.operator, QHH.operator, QHH.operator is A
        a, b = mat(AdjointOperator(lhs_H)), mat(lhs_HH)
        return dict(**block_readings(a, b, V, V),
                    defect_whole=_defect(lhs_H, lhs_HH, V, V, x_live=False, y_live=False), defect_two_sided=_defect(lhs_H, lhs_HH, V, V, x_live=True, y_live=True),
                    defect_codomain_side=_defect(lhs_H, lhs_HH, V, V, x_live=False, y_live=True), note=f"the double adjoint is A: {shortcut} (inherits S1)")

    def s24() -> dict[str, Any]:
        if sing:
            raise RuntimeError("no production face space with a kernel exists in the hubs")
        rb = realized_box
        I = rb.inverse()
        d, c = rb.domain, rb.codomain
        return _blocks(mat(I, c, d), np.linalg.inv(mat(rb, d, c)), c, d, None, f"{type(rb).__name__} on the production box")

    def s25() -> dict[str, Any]:
        from orpheus.geometry.transformation import RigidMotion

        th = 0.7
        Q = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
        m = RigidMotion(Q, np.array([0.3, -1.1]))
        mi = m.inverse()
        x = np.array([0.4, 2.0])
        back = mi.linear @ (m.linear @ x + m.translation) + mi.translation
        return _plain(float(np.abs(back - x).max()), None, "geometry object, no space")

    def s26() -> dict[str, Any]:
        raise RuntimeError("FacePairing.inverse delegates to RigidMotion.inverse (S25); geometry, no space")

    def s27() -> dict[str, Any]:
        from orpheus.derivations.common.dense_pencil import DensePencil

        Hp = DensePencil(_MA, _MB).adjoint()
        return _plain(float(max(np.abs(Hp.loss - _MA.T).max(), np.abs(Hp.production - _MB.T).max())), None, "derivation tier, Euclidean by definition")

    return {"S1": s1, "S2": s2, "S3": s3, "S4": s4, "S5": s5, "S6": s6, "S7": s7, "S8": s8,
            "S9": lambda: axis_site("R"), "S10": lambda: axis_site("P"), "S11": s11, "S12": s12, "S13": s13, "S14": s14,
            "S15": s15, "S16": s16, "S17": s17, "S18": s18, "S19": s19, "S20": s20,
            "S21": lambda: pencil_like("S21"), "S22": lambda: pencil_like("S22"), "S23": lambda: pencil_like("S23"),
            "S24": s24, "S25": s25, "S26": s26, "S27": s27}


SITES = tuple(f"S{i}" for i in range(1, 28))
#: The two sites of the stored pullback pair (W2b's): read and recorded, excluded from any target.
PULLBACK_PAIR = frozenset({"S9", "S10"})


#: The note of a row whose operand the door refuses because it does not descend; distinct from a row that is ``not testable``.
REFUSED_NOTE = "refused NotDescending"


def refused_sites(rows: list[ShortcutReading], *, spaces: tuple[str, ...] = ("singular",)) -> frozenset[str]:
    """The sites the door refuses on any of ``spaces``."""
    return frozenset(r.site for r in rows if r.space in spaces and r.note == REFUSED_NOTE)


def shortcut_table(tolerance: float | None = None) -> list[ShortcutReading]:
    """The 27 sites on the four spaces (the contracted-axis space only for S9 and S10), one reading each. A site that cannot be
    built on a space reads ``None`` in every column and carries ``not testable: ...`` in its note."""
    from tests.gates.cross_method.w1 import _fixtures as FX

    tol = TOL if tolerance is None else tolerance
    if not (isinstance(tol, float) and tol > 0.0):
        raise ValueError(f"shortcut_table: tolerance must be a positive float, got {tolerance!r}")
    spaces = _spaces()
    box = FX.sn_problem("box", 2)[0]
    realized = next(r for r in box.bc.values() if type(r).__name__ == "ScaledOrdinatePermutation")
    _, ds, _ = FX.diffusion_problem(2)
    rows: list[ShortcutReading] = []
    for site in SITES:
        for name in SPACE_NAMES:
            if name == "singular, contracted axis" and site not in PULLBACK_PAIR:
                continue
            reading = _site_readings(name, spaces, realized, ds.resolvent.inner)[site]
            try:
                out = reading()
                rows.append(ShortcutReading(site, name, out["whole"], out["two_sided"], out["codomain_side"], out["defect_whole"],
                                            out["defect_two_sided"], out["defect_codomain_side"], out["note"], tol))
            except numerics_operator.NotDescending:  # the door refuses the shortcut's operand: a state of the site, not a gap of the harness
                rows.append(ShortcutReading(site, name, None, None, None, None, None, None, REFUSED_NOTE, tol))
            except Exception as error:  # a site that cannot be built on this space is recorded as not testable
                rows.append(ShortcutReading(site, name, None, None, None, None, None, None, f"not testable: {type(error).__name__}", tol))
    return rows


def leaking_sites(rows: list[ShortcutReading], column: str, *, spaces: tuple[str, ...] = ("singular",)) -> frozenset[str]:
    """The sites that read inexact on ``column`` on any of ``spaces`` (default: the singular space), the stored pullback pair excluded."""
    if column not in ("whole", "two_sided", "codomain_side"):
        raise ValueError(f"leaking_sites: unknown column {column!r}")
    unknown = set(spaces) - set(SPACE_NAMES)
    if unknown:
        raise ValueError(f"leaking_sites: unknown spaces {sorted(unknown)}")
    return frozenset(r.site for r in rows if r.space in spaces and r.site not in PULLBACK_PAIR and r.exact_on(column) is False)



# ── the sum law (DW-A4) ──────────────────────────────────────────────────────────────────────────────────────────────


def sum_law_cases() -> dict[str, tuple[Any, Any, Any]]:
    """The four operands of the sum law: ``(left, right, x)`` with ``x`` a bare vector of the sum's domain. ``A : V -> W`` (a
    different space, 4 coordinates to 5), ``Ab : V -> V.dual()`` (the same extent, a different variance), ``B : V -> V``
    (an endomorphism); the configuration of the discriminating probe of the specification (before W2a's A2, ``I + A`` built and its
    apply raised ``ValueError`` and ``Ab + I`` built and applied; now both are refused)."""
    from scipy import sparse

    from orpheus.numerics.assembled_operator import SparseAssembledOperator

    V = TensorSpace.declared("v", (4,), _DV)
    W = TensorSpace.declared("w", (5,), _DV)
    A = SparseAssembledOperator(sparse.random(5, 4, density=0.8, random_state=0), domain=V, codomain=W)
    Ab = SparseAssembledOperator(sparse.eye(4).tocsr(), domain=V, codomain=V.dual())
    B = SparseAssembledOperator(sparse.random(4, 4, density=0.8, random_state=1), domain=V, codomain=V)
    x = np.random.default_rng(1).standard_normal(4)
    zero = numerics_operator.ZeroOperator()
    return {"I + A": (IdentityOperator(), A, x), "Ab + I": (Ab, IdentityOperator(), x), "0 + A": (zero, A, x), "I + B": (IdentityOperator(), B, x)}


def sum_law_reading(add: Callable[[Any, Any], Any]) -> dict[str, str]:
    """What ``add`` does with each of the four sums: ``refused (<Name>)`` at construction, or ``built`` followed by what applying
    the sum to a member of its domain does (``apply raised <Name>`` or ``applies``)."""
    out: dict[str, str] = {}
    for label, (left, right, x) in sum_law_cases().items():
        try:
            total = add(left, right)
        except Exception as error:
            out[label] = f"refused ({type(error).__name__})"
            continue
        try:
            total.apply(x)
            out[label] = "built, applies"
        except Exception as error:
            out[label] = f"built, apply raised {type(error).__name__}"
    return out


# ── the across-pairing instances (DW-A7) and the leaking operator (DW-A10) ────────────────────────────────────────────


def across_pairing(population: Population) -> dict[str, Any]:
    """The instances whose codomain is the dual of their domain (``codomain == domain.dual()``): how many, of which classes, and on
    how many of them ``.H`` builds (no refusal exists today)."""
    hits = []
    for inst in population.instances:
        d, c = inst.op.domain, inst.op.codomain
        if d is not None and c is not None and c == d.dual():
            hits.append(inst)
    built = 0
    refused_by: collections.Counter = collections.Counter()
    for inst in hits:
        try:
            inst.op.H
            built += 1
        except MissingAdjoint as refusal:  # the refusal the row counts; any other exception is a defect and propagates
            refused_by[type(refusal).__name__] += 1
    return {"n": len(hits), "of": len(population.instances), "by_class": dict(sorted(collections.Counter(i.cls for i in hits).items())), "h_built": built, "refused_by": dict(sorted(refused_by.items()))}


def kernel_leak(matrix: np.ndarray, space: Any) -> float:
    """``max |P_W A (I - P_V)|`` for a square ``matrix`` on ``space``: the kernel columns of ``A`` on the live rows."""
    live = _live(space)
    kernel = np.setdiff1d(np.arange(space.n_coordinates), live)
    return float(np.abs(matrix[np.ix_(live, kernel)]).max()) if len(kernel) and len(live) else 0.0


def leaking_operator_reading() -> dict[str, Any]:
    """The #705 control: an operator that leaks a kernel coordinate of its domain into the live ones, on a zero-weight diagonal
    space. Does ``A.H`` build, is ``A.H.H`` the stored ``A``, and what is the leak ``max |P_W A (I - P_V)|`` (the kernel column of
    ``A`` on the live rows, read from the matrix: no draw)?"""
    V = _space1([1.0, 1.0, 0.0])
    matrix = np.array([[1, 0, 0.5], [0, 1, 0.7], [0.2, 0.1, 1.0]])
    leaking = _DenseOp(matrix, V, V)
    out: dict[str, Any] = {"zero_weight_space_builds": V.rank < V.n_coordinates}
    try:
        H = leaking.H
    except Exception as error:
        out.update(h_builds=False, refusal=type(error).__name__)
        return out
    out.update(h_builds=True, double_adjoint_is_stored=H.H is leaking, leak=kernel_leak(matrix, V))
    return out


# ── the planted classes of the controls ──────────────────────────────────────────────────────────────────────────────


def planted_class(name: str, base: type = LinearOperator, *, ends_none: bool = True) -> type:
    """A class built for a control: outside ``orpheus`` (its module is ``planted``), so the walk of the tree never meets it."""
    body: dict[str, Any] = dict(apply=lambda s, x: x, __module__="planted")
    if ends_none:
        body.update(domain=property(lambda s: None), codomain=property(lambda s: None))
    return type(name, (base,), body)


def no_ends_class_names(verdicts: Mapping[str, Verdict], classes: Mapping[str, type]) -> list[str]:
    """DW-A2's predicate: the classes whose verdict is ``no ends`` and that are neither under ``PointwiseOperator`` nor under
    ``CanonicalMap`` (``awaits_no_ends``), sorted."""
    return sorted(n for n, v in verdicts.items() if v is Verdict.NO_ENDS and n in classes and awaits_no_ends(classes[n]))


def members_under(base: type, classes: list[type]) -> list[str]:
    """DW-A12's predicate: the names of the classes in ``classes`` that are strict subclasses of ``base``."""
    if not isinstance(base, type):
        raise TypeError(f"members_under: base must be a class, got {base!r}")
    return sorted(c.__qualname__ for c in classes if c is not base and issubclass(c, base))


# ── measuring and rendering the record ───────────────────────────────────────────────────────────────────────────────


def measure_record(population: Population) -> dict[str, Any]:
    """The object counts of a population, as the literal ``RECORD`` holds them (objects, not instances: the walker keys by ``id()``)."""
    per_class = collections.Counter(i.cls for i in population.instances)
    return {
        "objects": len(population.instances), "structural": population.n_structural, "derived": population.n_derived,
        "capped": population.capped, "depth_cut": population.depth_cut, "across": across_pairing(population)["n"],
        "refusals": dict(sorted(population.refusals.items())),
        "off_square": {c: k for c, (_, k, _) in sorted(class_readings(population).items()) if k},
        "hubless": hubless_counts(population),
        "seed_failures": sorted(f"{label} -> {exc}" for label, exc in population.seed_failures),
        "per_class": dict(sorted(per_class.items())),
    }


def render_record(record: Mapping[str, Any]) -> list[str]:
    """The ``REC`` lines the script prints for ``record`` (one line per reading)."""
    lines = [f"REC-population | objects {record['objects']} (structural {record['structural']}, derived {record['derived']}); "
             f"node cap {'HIT' if record['capped'] else 'not hit'} | RECORD",
             f"REC-depth | {record['depth_cut']} walks stopped at depth {MAX_DEPTH} | RECORD",
             f"REC-refused | {sum(record['refusals'].values())} derived forms refused: "
             + ", ".join(f"{reason} {n}" for reason, n in record["refusals"].items()) + " | RECORD",
             f"REC-seeds | {len(record['seed_failures'])} seeds did not build | RECORD"]
    lines.append(f"REC-off-square | {sum(record['off_square'].values())} objects of {len(record['off_square'])} classes are off the square | RECORD")
    lines.append(f"REC-hubless | {sum(record['hubless'].values())} objects of {len(record['hubless'])} classes are built outside every hub | RECORD")
    lines.append(f"REC-across | {record['across']} of {record['objects']} objects have codomain == domain.dual() | RECORD")
    lines += [f"REC-seed-failure | {text} | RECORD" for text in record["seed_failures"]]
    lines += [f"REC-class | {name} {count}" + (f" ({record['off_square'][name]} off the square)" if name in record["off_square"] else "") + " | RECORD"
              for name, count in record["per_class"].items()]
    return lines


def record_text(record: Mapping[str, Any]) -> str:
    """The text of the record file: JSON, one reading per line of the object, as ``--record`` writes it."""
    return json.dumps(record, indent=1) + "\n"


def record_delta(old: Mapping[str, Any], new: Mapping[str, Any]) -> list[str]:
    """The lines that differ between two records, one per moved reading (what ``--record`` prints)."""
    lines = []
    for key in sorted(set(old) | set(new)):
        a, b = old.get(key), new.get(key)
        if isinstance(a, dict) and isinstance(b, dict):
            lines += [f"{key}[{k}]: {a.get(k)} -> {b.get(k)}" for k in sorted(set(a) | set(b), key=str) if a.get(k) != b.get(k)]
        elif isinstance(a, list) and isinstance(b, list):
            lines += [f"{key}: - {x}" for x in a if x not in b] + [f"{key}: + {x}" for x in b if x not in a]
        elif a != b:
            lines.append(f"{key}: {a} -> {b}")
    return lines


def write_record(record: Mapping[str, Any], path: str) -> list[str]:
    """Rewrite the record file ``path`` with ``record``; return the lines that moved against the file it replaces."""
    if not isinstance(path, str) or not path.endswith(".json"):
        raise ValueError(f"write_record: path must be the name of a .json file, got {path!r}")
    old = json.loads(pathlib.Path(path).read_text(encoding="utf-8")) if pathlib.Path(path).exists() else {}
    delta = record_delta(old, record)
    pathlib.Path(path).write_text(record_text(record), encoding="utf-8")
    return delta


#: The record file beside this module: the object counts of the tip, re-recorded by the script's ``--record``.
RECORD_FILE = pathlib.Path(__file__).with_name("operator_ends_record.json")
RECORD: dict[str, Any] = json.loads(RECORD_FILE.read_text(encoding="utf-8"))


def problem_objects(problem: Any, k: str) -> dict[str, Any]:
    """The operators an SN problem reaches, keyed by the walker path the population gives the same object when ``problem`` is the seed ``k``: the population's own per-problem seeding and walker."""
    S: dict[str, Seed] = {}

    def put(key: str, obj: Any, hub: str | None, fixture: bool = True) -> None:
        S[key] = Seed(obj, hub, fixture)

    _seed_sn_problem(put, k, problem)
    _seed_cached_members(S, put)
    walker = Walker()
    for key, seed in S.items():
        walker.walk(seed.obj, key, root=key)
    walker.derive_pass()
    return {path: op for op, path in walker.seen.values()}
