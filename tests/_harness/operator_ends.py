r"""The instruments of the ends census (W2a, unit A0): one walker, one verdict function, one end-pattern table, one shortcut table.

Nothing here is a gate. ``tools/ontology/w2_donewhen.py`` prints the rows of the done-when from these instruments, and
``tests/gates/numerics/test_operator_ends.py`` and ``tests/gates/tools/test_w2_donewhen.py`` read them. The module imports no
builder of ``tests/_harness`` (the builders of unit A1 are not here) and names no path outside the tracked tree.

What is hard and what is a record
=================================

*Hard* (a later unit that moves one of these edits it by name, in its own commit): the classes the walk reaches (``EXPECTED_REACHED``
is the walk's concrete classes, ``END_PATTERN`` and ``WRAPPERS`` their keys), the verdict of each (``EXPECTED_VERDICT``), the three
planted controls, the shortcut table's leaking set (``LEAKING``).

*Record* (the instance counts of the population, between the two ``RECORD`` markers below): the fixtures this module reads by import
are rewritten by later units of another lane, so a count that rests on them is the tip's reading and not a law. One command
re-records it, in place::

    ORPHEUS_TREE=<tree root> <python> -I <tree root>/tools/ontology/w2_donewhen.py --record

Every function that refuses a malformed argument raises (``raise``, never ``assert``), so the refusal holds under ``python -O``.
"""

from __future__ import annotations

import collections
import dataclasses
import inspect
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
    OperatorProduct,
    OperatorSum,
    ZeroMorphism,
    _DualOperator,
    composition,
    linear_combination,
)
from orpheus.numerics.space import TensorSpace

# ── the end-pattern table ────────────────────────────────────────────────────────────────────────────────────────────
# The role of each atom class on the four-space square of a hub (flux, source, importance, response). An INPUT of the
# instrument: the 2026-11-12 operator map's ``square role`` column. The values are ``arrow`` (declared ``a -> b``), ``same``,
# ``partner``, ``free`` and ``outside``; there is no ``scalar`` value: the identity and the zero read ``free``.

FS = ("flux", "source", "importance", "response")
PARTNER = {"flux": "response", "response": "flux", "source": "importance", "importance": "source"}


def _arrow(domain: str, codomain: str) -> tuple[str, str, str]:
    return ("arrow", domain, codomain)


_SAME = ("same",)
_FREE = ("free",)


def _outside(why: str) -> tuple[str, str]:
    return ("outside", why)


END_PATTERN: dict[str, tuple[str, ...]] = {
    # numerics
    "RieszLowerOperator": ("partner",), "RieszRaiseOperator": ("partner",),
    "SparseAssembledOperator": _FREE, "ZeroMorphism": _FREE, "RankOneOperator": _FREE, "DiagonalOperator": _FREE,
    "TraceRestrictionOperator": _SAME, "PermutationOperator": _SAME, "SystemRestrictionOperator": _SAME,
    "KernelProjectionGauge": _SAME, "AxisRetractionOperator": _SAME, "AxisSectionOperator": _SAME, "AxisPullbackOperator": _SAME,
    "CrossGramInverse": _outside("head (coefficient) space"), "FrameAnalysis": _outside("head (coefficient) space"),
    "FrameReconstruction": _outside("head (coefficient) space"),
    "CoupledOperator": _arrow("flux", "source"), "CoupledSubstitutionOperator": _arrow("source", "flux"),
    "MatrixInverseOperator": _arrow("source", "flux"), "GreenOperator": _arrow("source", "flux"),
    "IdentityOperator": _FREE, "ZeroOperator": _FREE, "ConstantMultiplier": _FREE, "PointwiseOperator": _FREE,
    # transport
    "BoundOperator": _arrow("flux", "source"), "CompositeBound": _arrow("flux", "source"), "BulkLift": _arrow("flux", "source"),
    "TransferOperator": _arrow("flux", "source"), "ScatteringOperator": _arrow("flux", "source"),
    "N2NOperator": _arrow("flux", "source"), "FissionOperator": _arrow("flux", "source"),
    "MultiplicationOperator": _arrow("flux", "source"), "IsotropicTransfer": _arrow("flux", "source"),
    "IsotropicScattering": _arrow("flux", "source"), "IsotropicN2N": _arrow("flux", "source"),
    "IsotropicFission": _arrow("flux", "source"),
    "LegendreMomentTransfer": _outside("head (moment) space"), "FissionMomentOperator": _outside("head (moment) space"),
    "HarmonicAnalysisOperator": _outside("head (moment) space"), "HarmonicReconstructionOperator": _outside("head (moment) space"),
    # diffusion
    "LeakageOperator": _arrow("flux", "source"), "DiffusionBoundaryOperator": _arrow("flux", "source"),
    # sn
    "StreamingOperator": _arrow("flux", "source"), "StreamingCollisionOperator": _arrow("flux", "source"),
    "ScheduledInvertibleOperator": _arrow("flux", "source"), "SweepOperator": _arrow("source", "flux"),
    "WindowedSweep": _outside("window (moment) head"), "BulkAnalysisOperator": _outside("window (moment) head"),
    "SNBoundaryOperator": _arrow("flux", "source"), "SNMaskedBoundaryOperator": _arrow("flux", "source"),
    "RadialCharacteristicBoundaryOperator": _arrow("flux", "source"), "RadialCharacteristicOperator": _arrow("flux", "source"),
    "RadialCharacteristicSeeding": _arrow("flux", "source"), "RadialCharacteristicEmission": _arrow("flux", "source"),
    "RadialCharacteristicReconstruction": _outside("head (moment) space"),
    "DSACorrection": _SAME, "PartialCurrentOperator": _SAME, "IsotropicEmissionOperator": _SAME,
    "ZeroMap": _SAME, "ScaledOrdinatePermutation": _SAME, "RankOneReemission": _SAME, "RealizedSum": _SAME,
}
#: The concrete classes whose role is derived from their operands, not tabulated: a wrapper has no row of ``END_PATTERN``.
WRAPPERS = frozenset({"OperatorSum", "OperatorProduct", "InverseOperator", "AdjointOperator", "_DualOperator",
                      "FlattenedOperator", "TensorProductOperator"})

VERDICT_ORDER = ("wrong space", "wrong variance", "no ends", "undecided", "unplaced", "FITS")

# ── the classes ──────────────────────────────────────────────────────────────────────────────────────────────────────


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


class Walker:
    """Collect the ``LinearOperator`` instances reachable from seeds through the attributes of ``orpheus`` objects and their
    containers; the derived reach (``.H``, ``.inverse()``, ``.dual()``) is a separate pass over ``DERIVED_FORMS``.
    Each instance once, by identity; ``capped`` is set when the node cap is hit."""

    def __init__(self, max_nodes: int = NODE_CAP) -> None:
        if not isinstance(max_nodes, int) or max_nodes < 1:
            raise ValueError(f"Walker: max_nodes must be a positive int, got {max_nodes!r}")
        self.max_nodes = max_nodes
        self.seen: dict[int, tuple[Any, str]] = {}
        self._visited: dict[int, Any] = {}
        self.capped = False

    def walk(self, obj: Any, path: str = "root", depth: int = 0) -> None:
        if depth > 14:
            return
        if len(self.seen) > self.max_nodes:
            self.capped = True
            return
        key = id(obj)
        if key in self._visited:
            return
        self._visited[key] = obj
        if isinstance(obj, LinearOperator):
            self.seen[key] = (obj, path)
        if isinstance(obj, (np.ndarray, str, bytes, int, float, complex, bool, type(None), np.generic)):
            return
        if isinstance(obj, dict):
            for k, v in list(obj.items())[:200]:
                self.walk(v, f"{path}[{k!r}]", depth + 1)
            return
        if isinstance(obj, (list, tuple, set, frozenset)):
            for n, v in enumerate(list(obj)[:200]):
                self.walk(v, f"{path}[{n}]", depth + 1)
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
                self.walk(value, f"{path}.{name}", depth + 1)

    def derive_pass(self) -> None:
        """One pass: each instance found so far is asked for its derived forms, and the answers are walked."""
        for _, (op, path) in list(self.seen.items()):
            for name, call in DERIVED_FORMS:
                try:
                    result = call(op)
                except Exception:  # a form the operator refuses is not an instance
                    continue
                self.walk(result, f"{path}.{name}")


# ── the seeds ────────────────────────────────────────────────────────────────────────────────────────────────────────

SEED_FAILURES: list[tuple[str, str]] = []


def _attempt(label: str, make: Callable[[], Any]) -> Any:
    try:
        return make()
    except Exception as error:  # a seed that does not build is recorded, and the record is pinned
        SEED_FAILURES.append((label, type(error).__name__))
        return None


def realized_sum_seed() -> Any:
    """``RealizedSum(terms=(a, b))`` from a ``ScaledOrdinatePermutation`` and a ``RankOneReemission`` on one face of a quadrature's
    trace, as ``test_realized_boundary.py::_build("sum", "gl8", Face(0, -1))`` builds it. No mesh constructor."""
    from orpheus.geometry.face import Face
    from tests.gates.sn.architecture import _realized_boundary_helpers as H

    face = Face(0, -1)
    quad = H.QUADRATURES["gl8"]()
    method = H.method_of(quad)
    a = H.scaled_ordinate_permutation(0.3, H.mirror_pairing(quad, face), face, face, method)
    b = H.ro().RankOneReemission(alpha=0.5, face=face, method=method)
    return H.ro().RealizedSum(terms=(a, b))


def _walk_ops(root: Any) -> list[Any]:
    walker = Walker()
    walker.walk(root, "r")
    return [op for op, _ in walker.seen.values()]


def seeds() -> dict[str, Any]:
    """The population's seeds: the fixtures of the W1 harness, the direct seeds and the ``RealizedSum`` seed."""
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.homogeneous.solver import HomogeneousProblem
    from orpheus.numerics import frame_faces as FF
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.sn.splitting import Splitting, resolve_schedule
    from tests.gates.cross_method.w1 import _fixtures as FX

    SEED_FAILURES.clear()
    S: dict[str, Any] = {}
    problems = {f"sn_{kind}": FX.sn_problem(kind, 2)[0] for kind in ("slab", "sphere", "cylinder", "box")}
    problems["sn_slab_anisotropic"] = _attempt("slab scattering_order 1", lambda: problems["sn_slab"].with_scattering_order(1))
    problems["sn_box_p1"] = _attempt("box scattering_order 1", lambda: problems["sn_box"].with_scattering_order(1))
    problems = {k: v for k, v in problems.items() if v is not None}
    for k, p in problems.items():
        S[k] = p
        for a in ("pencil", "system", "fission", "four_spaces", "method_space", "full_field_space", "angular_trace", "predicted_kernel"):
            r = _attempt(f"{k}.{a}", lambda: getattr(p, a))
            if r is not None:
                S[f"{k}.{a}"] = r
        for sch in ("jacobi", "gauss_seidel"):
            sp = _attempt(f"{k}.Splitting[{sch}]", lambda: Splitting.from_schedule(p.system, resolve_schedule(p, sch)))
            if sp is not None:
                S[f"{k}.split[{sch}]"] = sp
                g = _attempt(f"{k}.split[{sch}].green", lambda: sp.green())
                if g is not None:
                    S[f"{k}.split[{sch}].green"] = g
        from orpheus.sn.solver import SNSolver

        so = _attempt(f"{k}.SNSolver", lambda: SNSolver(p))
        if so is not None:
            S[f"{k}.solver"] = so
        from orpheus.sn.acceleration.dsa import DSACorrection

        d = _attempt(f"{k}.DSACorrection.from_problem", lambda: DSACorrection.from_problem(p))
        if d is not None:
            S[f"{k}.dsa"] = d
        for face, rb in p.bc.items():
            S[f"{k}.bc[{face}]"] = rb
            for nm in ("inner", "_derive_inner"):
                if hasattr(type(rb), nm):
                    r = _attempt(f"{k}.bc[{face}].{nm}", lambda: (getattr(rb, nm)() if nm.startswith("_") else getattr(rb, nm)))
                    if r is not None:
                        S[f"{k}.bc[{face}].{nm}"] = r
    dm, ds, _ = FX.diffusion_problem(2)
    S["diffusion.mesh"] = dm
    for a in ("loss", "leakage", "boundary", "fission", "pencil", "resolvent", "predicted_kernel", "eigen_posing"):
        r = _attempt(f"diffusion.{a}", lambda: getattr(ds, a))
        if r is not None:
            S[f"diffusion.{a}"] = r
    hp = HomogeneousProblem(get_mixture("A", "2g"))
    S["homog"] = hp
    for a in ("pencil", "loss", "production", "four_spaces", "eigen_posing", "predicted_kernel"):
        r = _attempt(f"homog.{a}", lambda: getattr(hp, a))
        if r is not None:
            S[f"homog.{a}"] = r
    fr = _attempt("angular_frame(level_symmetric(4), 3)", lambda: FF.angular_frame(Quadrature.level_symmetric(4), 3))
    if fr is not None:
        S["frame"] = fr
        for nm, make in (("CrossGramInverse.of", lambda: FF.CrossGramInverse.of(fr)),
                         ("conjugate", lambda: FF.conjugate(fr, IdentityOperator())),
                         ("basis_space", lambda: FF.basis_space(fr)), ("measure_space", lambda: FF.measure_space(fr))):
            r = _attempt(f"frame.{nm}", make)
            if r is not None:
                S[f"frame.{nm}"] = r
    # direct seeds: the algebra constructors, and the two class seeds that no production path builds
    r = _attempt("2.5 * Identity", lambda: 2.5 * IdentityOperator())
    if r is not None:
        S["scalar_multiple"] = r
    for name, key in (("ConstantMultiplier", "constant_multiplier"), ("PointwiseOperator", "pointwise_operator")):
        cls = getattr(numerics_operator, name, None)  # the class is retired by a later unit: its seed goes with it
        if cls is not None:
            r = _attempt(f"{name}()", cls)
            if r is not None:
                S[key] = r
    from orpheus.numerics.elementary_operators import RankOneOperator, TraceRestrictionOperator
    from orpheus.numerics.functional import InnerProductFunctional

    r = _attempt("TraceRestrictionOperator([1,3,4], n_total=6)", lambda: TraceRestrictionOperator(np.array([1, 3, 4]), n_total=6))
    if r is not None:
        S["gate_trace_restriction"] = r
    r = _attempt("RankOneOperator(ell, InnerProductFunctional(r, axis=0))",
                 lambda: RankOneOperator(np.array([1.0, 2, 3]), InnerProductFunctional(np.array([4.0, 5, 6]), axis=0)))
    if r is not None:
        S["gate_rank_one"] = r
    from orpheus.numerics.assembled_operator import assemble

    r = _attempt("assemble(diffusion loss)", lambda: assemble(ds.loss))
    if r is not None:
        S["diffusion.assembled_loss"] = r
    for k in ("sn_slab", "sn_box", "sn_box_p1", "sn_slab_anisotropic"):
        if k in problems:
            f = _attempt(f"{k}.fission.full_fission_kernel", lambda: problems[k].fission.full_fission_kernel)
            if f is not None:
                S[f"{k}.full_fission_kernel"] = f
    for k in ("sn_box", "sn_box_p1"):
        if k in problems:
            def window(p=problems[k]):
                from orpheus.sn.solver import _angular_representation

                sp = Splitting.from_schedule(p.system, resolve_schedule(p, "jacobi"))
                scat = next(t for t in _walk_ops(p.system.loss) if type(t).__name__ == "ScatteringOperator")
                rep = _angular_representation(scat, p)
                return rep, rep.precondition(sp.green().implicit_inverse)

            r = _attempt(f"{k}.windowed representation + precondition", window)
            if r is not None:
                S[f"{k}.window"], S[f"{k}.windowed_sweep"] = r
    # the cached members of the operators found so far (a property read, no argument)
    walker = Walker()
    for k, v in S.items():
        walker.walk(v, k)
    for op, path in list(walker.seen.values()):
        for nm in ("kernel", "full_transfer_kernel", "full_fission_kernel", "isotropic_energy", "on_moment_domain"):
            if hasattr(type(op), nm):
                r = _attempt(f"{type(op).__name__}.{nm} @ {path[:40]}", lambda: getattr(op, nm)() if nm == "on_moment_domain" else getattr(op, nm))
                if isinstance(r, LinearOperator):
                    S[f"{path}.{nm}"] = r
        if hasattr(type(op), "_moment_transfer"):
            for skip in (True, False):
                r = _attempt(f"{type(op).__name__}._moment_transfer({skip})", lambda: op._moment_transfer(skip_l0=skip))
                if r is not None:
                    S[f"{path}._moment_transfer[{skip}]"] = r
    # the four bases no production path builds: direct construction from the fields of a subclass instance
    from orpheus.transport.operators.bound_operator import BoundOperator
    from orpheus.transport.operators.isotropic_transfer import IsotropicTransfer
    from orpheus.transport.operators.lift import CompositeBound
    from orpheus.transport.operators.transfer import TransferOperator

    ops = _walk_ops(problems["sn_slab"].system.loss)
    sc = next((o for o in ops if type(o).__name__ == "ScatteringOperator"), None)
    iso = next((o for o in ops if type(o).__name__ == "IsotropicScattering"), None)
    if sc is not None:
        r = _attempt("direct BoundOperator", lambda: BoundOperator(domain=sc.domain, codomain=sc.codomain))
        if r is not None:
            S["direct_BoundOperator"] = r
        r = _attempt("direct CompositeBound", lambda: CompositeBound(domain=sc.domain, codomain=sc.codomain))
        if r is not None:
            S["direct_CompositeBound"] = r
        r = _attempt("direct TransferOperator", lambda: TransferOperator(
            sc.transfer, domain=sc.domain, codomain=sc.codomain, flux_analysis=sc.flux_analysis, source_reconstruction=sc.source_reconstruction))
        if r is not None:
            S["direct_TransferOperator"] = r
    if iso is not None:
        r = _attempt("direct IsotropicTransfer", lambda: IsotropicTransfer(iso.transfer, domain=iso.domain, codomain=iso.codomain))
        if r is not None:
            S["direct_IsotropicTransfer"] = r
    # The mesh-free RealizedSum seed. It is keyed under the slab hub ("sn_slab." names the hub of its verdict): the verdict reads
    # the role table of the hub the key names, and an instance built outside every hub reads ``undecided``, which would move
    # PermutationOperator, ScaledOrdinatePermutation, RankOneReemission and RealizedSum from FITS to undecided (a row of
    # test_operator_ends.py reddens if the seed is judged with no hub). The seed's spaces are the trace spaces of a quadrature on
    # the slab's face, which is what the slab hub's four spaces carry.
    r = _attempt("realized_sum_seed()", realized_sum_seed)
    if r is not None:
        S["sn_slab.realized_sum"] = r
    return S


# ── the population ───────────────────────────────────────────────────────────────────────────────────────────────────


@dataclasses.dataclass(frozen=True)
class Instance:
    cls: str
    module: str
    path: str
    derived: bool
    hub: str | None
    op: Any = dataclasses.field(compare=False, repr=False)

    def __post_init__(self) -> None:
        if not self.cls or not self.path:
            raise ValueError("Instance: the class name and the seed path must be non-empty")
        if self.hub is not None and self.path.split(".")[0] != self.hub:
            raise ValueError(f"Instance: hub {self.hub!r} is not the head of the path {self.path!r}")
        if not isinstance(self.op, LinearOperator):
            raise TypeError(f"Instance: op must be a LinearOperator, got {type(self.op).__name__}")


@dataclasses.dataclass(frozen=True)
class Population:
    instances: tuple[Instance, ...]
    n_structural: int
    capped: bool
    seed_failures: tuple[tuple[str, str], ...]
    hubs: Mapping[str, Any]

    def __post_init__(self) -> None:
        if not 0 <= self.n_structural <= len(self.instances):
            raise ValueError(f"Population: {self.n_structural} structural instances of {len(self.instances)}")
        unknown = {i.hub for i in self.instances if i.hub is not None} - set(self.hubs)
        if unknown:
            raise ValueError(f"Population: instances name hubs with no role table: {sorted(unknown)}")

    @property
    def n_derived(self) -> int:
        return len(self.instances) - self.n_structural


def _leaves(space: Any) -> Iterator[TensorSpace]:
    if isinstance(space, TensorSpace):
        yield space
    elif isinstance(space, DirectSumSpace):
        for label in space.summand_labels:
            yield from _leaves(space.summand(label))


def _role_table(four_spaces: Any) -> dict[str, dict[str, set]]:
    table: dict[str, dict[str, set]] = {}
    for role in FS:
        by_label: dict[str, set] = collections.defaultdict(set)
        for leaf in _leaves(getattr(four_spaces, role)):
            for f in leaf.factors:
                by_label[f.axis.label].add((f.kind.value, f.chart.value))
        table[role] = by_label
    return table


def _hub_tables(S: Mapping[str, Any]) -> dict[str, dict]:
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.homogeneous.solver import HomogeneousProblem

    hubs: dict[str, dict] = {}
    for key, value in S.items():
        if key.startswith("sn_") and "." not in key:
            hubs[key] = _role_table(value.four_spaces)
    hubs["diffusion"] = _role_table(S["diffusion.mesh"].four_spaces)
    hubs["homog"] = _role_table(HomogeneousProblem(get_mixture("A", "2g")).four_spaces)
    return hubs


def build_population() -> Population:
    S = seeds()
    walker = Walker()
    for k, v in S.items():
        walker.walk(v, k)
    n_structural = len(walker.seen)
    walker.derive_pass()
    hubs = _hub_tables(S)
    rows = []
    for op, path in walker.seen.values():
        head = path.split(".")[0]
        derived = any(t in path for t in (".H", ".inverse()", ".dual()"))
        cls = type(op)
        rows.append(Instance(cls.__qualname__, cls.__module__.replace("orpheus.", ""), path, derived, head if head in hubs else None, op))
    return Population(tuple(rows), n_structural, walker.capped, tuple(SEED_FAILURES), hubs)


# ── the verdict function ─────────────────────────────────────────────────────────────────────────────────────────────

SQUARE_LABELS = frozenset({"angular", "energy", "spatial"})


def _core(space: Any) -> Any:
    while isinstance(space, DirectSumSpace) and len(space.summand_labels) == 1:
        space = space.summand(space.summand_labels[0])
    return space


def end_roles(space: Any, table: Mapping[str, Mapping[str, set]]) -> tuple[set, set, int]:
    """(the roles consistent with every factor of every leaf, the foreign labels, the number of leaves read)."""
    if space is None:
        return set(), set(), 0
    roles = set(FS)
    foreign: set[str] = set()
    n = 0
    for leaf in _leaves(space):
        labels = {f.axis.label for f in leaf.factors}
        if not labels <= SQUARE_LABELS:
            foreign |= labels - SQUARE_LABELS
            continue
        n += 1
        for f in leaf.factors:
            v = (f.kind.value, f.chart.value)
            roles &= {r for r in FS if v in table[r].get(f.axis.label, set())}
    return roles, foreign, n


def expected_role(op: Any, depth: int = 0) -> tuple[str, ...] | None:
    """The role the end-pattern table gives ``op``: an atom's own, a wrapper's derived from its operands."""
    name = type(op).__name__
    if name in END_PATTERN:
        return END_PATTERN[name]
    try:
        if name == "OperatorSum":
            for _, term in op.terms:
                e = expected_role(term, depth + 1)
                if e is not None and e[0] == "arrow":
                    return e
            return expected_role(op.terms[0][1], depth + 1)
        if name == "OperatorProduct":
            first, last = op._factors[-1], op._factors[0]  # _factors[-1] is applied first
            ef, el = expected_role(first, depth + 1), expected_role(last, depth + 1)
            if ef and el and ef[0] == "arrow" and el[0] == "arrow":
                return _arrow(ef[1], el[2])
            return ef if ef and ef[0] != "free" else el
        if name == "InverseOperator":
            e = expected_role(op.inner, depth + 1)
            if e and e[0] == "arrow":
                return _arrow(e[2], e[1])
            return e
        if name in ("AdjointOperator", "_DualOperator"):
            inner = op._inner if hasattr(op, "_inner") else getattr(op, "inner", None) or getattr(op, "operator", None)
            e = expected_role(inner, depth + 1) if inner is not None else None
            if e and e[0] == "arrow":
                return _arrow(PARTNER[e[2]], PARTNER[e[1]])
            return e
        if name == "FlattenedOperator":
            return expected_role(op.inner, depth + 1)
        if name == "TensorProductOperator":
            return _FREE
    except Exception as ex:
        return _outside(f"expected() failed: {type(ex).__name__} {str(ex)[:60]}")
    return None


def _awaits_placement(op: Any) -> bool:
    canonical = getattr(numerics_operator, "CanonicalMap", None)
    return canonical is not None and isinstance(op, canonical)


def verdict(op: Any, table: Mapping[str, Mapping[str, set]] | None) -> tuple[str, str]:
    """The verdict of one instance against the role table of its hub (``None``: built outside any hub). The order of
    the checks is the order of ``VERDICT_ORDER``; ``unplaced`` is returned only for an instance of a class under
    ``CanonicalMap`` whose ends are undeclared, so it is never read before the class exists."""
    d, c = op.domain, op.codomain
    if d is None or c is None:
        if _awaits_placement(op):
            return "unplaced", "an unplaced canonical map awaits its ends"
        return "no ends", "None end: " + ",".join(n for n, x in (("domain", d), ("codomain", c)) if x is None)
    e = expected_role(op)
    if table is None:
        return "undecided", "no hub's four spaces for this instance (built outside a hub)"
    rd, fd, nd = end_roles(d, table)
    rc, fc, nc = end_roles(c, table)
    if e is None:
        return "undecided", "no expected role (class not in the role table)"
    if e[0] == "outside":
        return "undecided", f"role outside the square: {e[1]}"
    if nd == 0 or nc == 0:
        return "wrong space", f"an end has no leaf on the labels of the four spaces (labels met: {sorted(fd | fc)})"
    if e[0] == "free":
        return "FITS", "free role: both ends present"
    if e[0] == "same":
        if rd & rc:
            return "FITS", f"same-role: dom roles {sorted(rd)}, cod roles {sorted(rc)}"
        return "wrong variance", f"role-preserving map but dom roles {sorted(rd)} and cod roles {sorted(rc)} disjoint"
    if e[0] == "partner":
        if any(PARTNER[r] in rc for r in rd):
            return "FITS", "partner pair"
        return "wrong variance", f"cod is not the partner of dom: dom {sorted(rd)}, cod {sorted(rc)}"
    if e[0] == "arrow":
        if e[1] in rd and e[2] in rc:
            return "FITS", f"{e[1]}->{e[2]}"
        return "wrong variance", f"expected {e[1]}->{e[2]}; declared dom roles {sorted(rd)}, cod roles {sorted(rc)}"
    return "undecided", "unreadable role"


def class_verdicts(population: Population) -> dict[str, str]:
    """The worst verdict over the instances of each class, in ``VERDICT_ORDER``."""
    worst: dict[str, str] = {}
    for inst in population.instances:
        table = population.hubs.get(inst.hub) if inst.hub is not None else None
        v, _ = verdict(inst.op, table)
        if inst.cls not in worst or VERDICT_ORDER.index(v) < VERDICT_ORDER.index(worst[inst.cls]):
            worst[inst.cls] = v
    return worst


def verdict_counts(verdicts: Mapping[str, str], names: frozenset[str] | None = None) -> dict[str, int]:
    bad = sorted({v for v in verdicts.values() if v not in VERDICT_ORDER})
    if bad:
        raise ValueError(f"verdict_counts: unknown verdicts {bad}; the verdicts are {VERDICT_ORDER}")
    chosen = [v for k, v in verdicts.items() if names is None or k in names]
    return {v: chosen.count(v) for v in VERDICT_ORDER if chosen.count(v)}


def numerics_class_names() -> frozenset[str]:
    return frozenset(c.__qualname__ for c in all_operator_classes() if is_concrete(c) and c.__module__.startswith("orpheus.numerics."))


# ── the three planted controls of the verdict function (DW-A1's column) ──────────────────────────────────────────────


def _synth(name: str, domain: Any, codomain: Any) -> LinearOperator:
    cls = type(name, (LinearOperator,), dict(domain=property(lambda s: domain), codomain=property(lambda s: codomain),
                                              apply=lambda s, x: x))
    return cls()


def planted_verdicts(population: Population) -> list[tuple[str, str, str]]:
    """``(what is planted, want, got)`` for the planted controls of the verdict function, on the slab hub's own spaces: three
    negatives (a domain on a foreign label reads wrong space, ``(V, V.dual())`` wrong variance, a literal ``None`` end no ends) and,
    beside them, the positives of every branch that can read FITS: an ``arrow`` atom bound the right way round, the same atom bound
    the wrong way round (wrong variance), a ``partner`` leg from flux to response, a ``same`` atom on one space, a ``free`` atom on
    two. A verdict function that reads an arrow backwards, never reads FITS, or reads ``partner`` as ``same`` reddens one of them."""
    table = population.hubs["sn_slab"]
    fs = _slab_four_spaces()
    V = fs.flux
    ax = Axis.on_finite_set("planted_label", (2,), DiagonalMetric(np.ones(2)))
    W = TensorSpace.of_axes(Factor(ax, Variance(Kind.FUNCTION, VarianceChart.DENSITY), Subquotient.whole(2)))
    out = []
    for what, name, want, d, c in (
            ("(W, V): domain on a foreign label", "MultiplicationOperator", "wrong space", W, V),
            ("(V, V.dual())", "MultiplicationOperator", "wrong variance", V, V.dual()),
            ("a literal None end", "MultiplicationOperator", "no ends", None, V),
            ("arrow, flux -> source", "MultiplicationOperator", "FITS", fs.flux, fs.source),
            ("arrow, source -> flux (the wrong way round)", "MultiplicationOperator", "wrong variance", fs.source, fs.flux),
            ("partner, flux -> response", "RieszLowerOperator", "FITS", fs.flux, fs.response),
            ("same, flux -> flux", "PermutationOperator", "FITS", fs.flux, fs.flux),
            ("free, flux -> source", "DiagonalOperator", "FITS", fs.flux, fs.source)):
        got, _ = verdict(_synth(name, d, c), table)
        out.append((what, want, got))
    return out


def _slab_four_spaces() -> Any:
    from tests.gates.cross_method.w1 import _fixtures as FX

    return FX.sn_problem("slab", 2)[0].four_spaces



# ── the shortcut table: the 27 sites of the shortcut census, each on a full-rank and a singular space ─────────────────
# A shortcut returns a stored object where a round trip would compute it. It is read three ways: on the whole chart (every
# coordinate, kernel ones included), on the two-sided live block (inputs and outputs restricted to the live coordinates,
# where a computed double adjoint ``P_W A P_V`` equals ``A`` whether or not ``A`` leaks the kernel, so it cannot see a leak),
# and on the CODOMAIN-SIDE live block, ``|P_W (computed - stored)|`` (every input, the output restricted to the live
# coordinates of the codomain), which reads the leak ``|P_W A (I - P_V)|``. One definition each, written here once.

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


def _plain(whole: float | None, defect: float | None = None, note: str = "") -> dict[str, Any]:
    """A site whose three columns read alike (it has no kernel-sensitive restriction): the whole-chart reading stands for all."""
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
        return dict(whole=_dev(a, b), two_sided=_dev(a[np.ix_(L, L)], b[np.ix_(L, L)]), codomain_side=_dev(a[L, :], b[L, :]),
                    defect_whole=_defect(H, HH, V, V, x_live=False, y_live=False), defect_two_sided=_defect(H, HH, V, V, x_live=True, y_live=True),
                    defect_codomain_side=_defect(H, HH, V, V, x_live=False, y_live=True), note="H.H is A: True")

    def s2() -> dict[str, Any]:
        A = _DenseOp(MAx, V, V)
        D = A.dual()
        if D.dual() is not A:
            raise RuntimeError("S2: no shortcut taken")
        return _plain(_dev(mat(_DualOperator(D)), mat(A)), None, "D.dual() is A")

    def s3() -> dict[str, Any]:
        A = _DenseOp(MAinv, V, V)
        I = InverseOperator(A)
        if I.inverse() is not A:
            raise RuntimeError("S3: no shortcut taken")
        return _plain(_dev(np.linalg.inv(mat(I)), mat(A)), None, "I.inverse() is A")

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
        return _plain(_dev(mat(A.dual().inverse()), np.linalg.inv(mat(A.dual()))))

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
        return _plain(float(np.abs(mat(Hz)).max()), _defect(Z, Hz, V, V, x_live=False, y_live=False), "constructs, no stored object returned")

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
        Lf, Lm = _live(full), _live(marg)
        if which == "R":
            if P.H is not R:
                raise RuntimeError("S9: no shortcut taken")
            a, b = mat(P, marg, full), mat(AdjointOperator(R), marg, full)
            return dict(whole=_dev(a, b), two_sided=_dev(a[np.ix_(Lf, Lm)], b[np.ix_(Lf, Lm)]), codomain_side=_dev(a[Lf, :], b[Lf, :]),
                        defect_whole=_defect(R, P, full, marg, x_live=False, y_live=False), defect_two_sided=_defect(R, P, full, marg, x_live=True, y_live=True),
                        defect_codomain_side=_defect(R, P, full, marg, x_live=False, y_live=True), note="R.H (stored pullback) vs AdjointOperator(R)")
        Rr = P.H
        a, b = mat(Rr, full, marg), mat(AdjointOperator(P), full, marg)
        return dict(whole=_dev(a, b), two_sided=_dev(a[np.ix_(Lm, Lf)], b[np.ix_(Lm, Lf)]), codomain_side=_dev(a[Lm, :], b[Lm, :]),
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
        return _plain(_dev(mat(GD.dual()), np.linalg.inv(Am)), _dev(mat(GD), np.linalg.inv(Am.T)), f"GD.dual() is G: {GD.dual() is G}")

    def s14() -> dict[str, Any]:
        S = linear_combination(((1.0, _DenseOp(_MA, V, V)), (2.0, _DenseOp(_MB, V, V))))
        return _plain(_dev(mat(S.dual()), (_MA + 2 * _MB).T), None, "recombination of the terms' duals")

    def s15() -> dict[str, Any]:
        S = linear_combination(((2.0, _DenseOp(_MA, V, V)),))
        return _plain(_dev(mat(S.inverse()), np.linalg.inv(2.0 * _MA)), None, f"type {type(S).__name__}")

    def s16() -> dict[str, Any]:
        P = composition(_DenseOp(_MA, V, V), _DenseOp(_MB, V, V))
        return _plain(_dev(mat(P.dual()), (_MA @ _MB).T), None, "reversed product of duals")

    def s17() -> dict[str, Any]:
        P = composition(_DenseOp(_MA, V, V), _DenseOp(_MB, V, V))
        return _plain(_dev(mat(P.inverse()), np.linalg.inv(_MA @ _MB)), None, f"returns {type(P.inverse()).__name__}")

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
        return _plain(_dev(mat(P.inverse()) @ mat(P), np.eye(3)), None, "P^-1 P = I")

    def pencil_like(which: str) -> dict[str, Any]:
        from orpheus.numerics.pencil import OperatorPencil

        A = _DenseOp(MAx, V, V)
        B = _DenseOp(_MB, V, V)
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
        return dict(whole=_dev(a, b), two_sided=_dev(a[np.ix_(L, L)], b[np.ix_(L, L)]), codomain_side=_dev(a[L, :], b[L, :]),
                    defect_whole=_defect(lhs_H, lhs_HH, V, V, x_live=False, y_live=False), defect_two_sided=_defect(lhs_H, lhs_HH, V, V, x_live=True, y_live=True),
                    defect_codomain_side=_defect(lhs_H, lhs_HH, V, V, x_live=False, y_live=True), note=f"the double adjoint is A: {shortcut} (inherits S1)")

    def s24() -> dict[str, Any]:
        if sing:
            raise RuntimeError("no production face space with a kernel exists in the hubs")
        rb = realized_box
        I = rb.inverse()
        d, c = rb.domain, rb.codomain
        return _plain(_dev(mat(I, c, d), np.linalg.inv(mat(rb, d, c))), None, f"{type(rb).__name__} on the production box")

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
    (an endomorphism); the configuration of the discriminating probe of the specification (``I + A``: the sum builds and its
    apply raises ``ValueError``; ``Ab + I`` builds and applies)."""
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
    for inst in hits:
        try:
            inst.op.H
            built += 1
        except Exception:  # a refusal is what the row would count
            continue
    return {"n": len(hits), "of": len(population.instances), "by_class": dict(sorted(collections.Counter(i.cls for i in hits).items())), "h_built": built}


def leaking_operator_reading() -> dict[str, Any]:
    """The #705 control: an operator that leaks a kernel coordinate of its domain into the live ones, on a zero-weight diagonal
    space. Does ``A.H`` build, is ``A.H.H`` the stored ``A``, and by how much (relative) does the computed double adjoint differ?"""
    V = _space1([1.0, 1.0, 0.0])
    leaking = _DenseOp(np.array([[1, 0, 0.5], [0, 1, 0.7], [0.2, 0.1, 1.0]]), V, V)
    out: dict[str, Any] = {"zero_weight_space_builds": V.rank < V.n_coordinates}
    try:
        H = leaking.H
    except Exception as error:
        out.update(h_builds=False, refusal=type(error).__name__)
        return out
    out.update(h_builds=True, double_adjoint_is_stored=H.H is leaking)
    x = np.random.default_rng(0).standard_normal(3)
    computed = AdjointOperator(H).apply(x)
    out["deviation"] = float(np.linalg.norm(computed - leaking.apply(x)) / np.linalg.norm(leaking.apply(x)))
    return out


# ── the planted classes of the controls ──────────────────────────────────────────────────────────────────────────────


def planted_class(name: str, base: type = LinearOperator, *, ends_none: bool = True) -> type:
    """A class built for a control: outside ``orpheus`` (its module is ``planted``), so the walk of the tree never meets it."""
    body: dict[str, Any] = dict(apply=lambda s, x: x, __module__="planted")
    if ends_none:
        body.update(domain=property(lambda s: None), codomain=property(lambda s: None))
    return type(name, (base,), body)


def no_ends_class_names(verdicts: Mapping[str, str], classes: Mapping[str, type]) -> list[str]:
    """DW-A2's predicate: the classes whose verdict is ``no ends`` and that are neither under ``PointwiseOperator`` nor under
    ``CanonicalMap`` (``awaits_no_ends``), sorted."""
    return sorted(n for n, v in verdicts.items() if v == "no ends" and n in classes and awaits_no_ends(classes[n]))


def members_under(base: type, classes: list[type]) -> list[str]:
    """DW-A12's predicate: the names of the classes in ``classes`` that are strict subclasses of ``base``."""
    if not isinstance(base, type):
        raise TypeError(f"members_under: base must be a class, got {base!r}")
    return sorted(c.__qualname__ for c in classes if c is not base and issubclass(c, base))


# ── measuring and rendering the record ───────────────────────────────────────────────────────────────────────────────


def measure_record(population: Population) -> dict[str, Any]:
    """The instance counts of a population, as the literal ``RECORD`` holds them."""
    per_class = collections.Counter(i.cls for i in population.instances)
    return {
        "instances": len(population.instances), "structural": population.n_structural, "derived": population.n_derived,
        "capped": population.capped, "across": across_pairing(population)["n"], "seed_failures": sorted(f"{label} -> {exc}" for label, exc in population.seed_failures),
        "per_class": dict(sorted(per_class.items())),
    }


def render_record(record: Mapping[str, Any]) -> list[str]:
    """The ``REC`` lines the script prints for ``record`` (one line per reading)."""
    lines = [f"REC-population | instances {record['instances']} (structural {record['structural']}, derived {record['derived']}); "
             f"node cap {'HIT' if record['capped'] else 'not hit'} | RECORD",
             f"REC-seeds | {len(record['seed_failures'])} seeds did not build | RECORD"]
    lines.append(f"REC-across | {record['across']} of {record['instances']} instances have codomain == domain.dual() | RECORD")
    lines += [f"REC-seed-failure | {text} | RECORD" for text in record["seed_failures"]]
    lines += [f"REC-class | {name} {count} | RECORD" for name, count in record["per_class"].items()]
    return lines


def record_source(record: Mapping[str, Any]) -> str:
    """The Python text of ``RECORD = {...}``, one reading per line, as ``--record`` writes it between the markers."""
    out = ["RECORD: dict[str, Any] = {",
           f"    \"instances\": {record['instances']}, \"structural\": {record['structural']}, \"derived\": {record['derived']}, \"capped\": {record['capped']},",
           f"    \"across\": {record['across']},",
           "    \"seed_failures\": ["]
    out += [f"        {text!r}," for text in record["seed_failures"]]
    out += ["    ],", "    \"per_class\": {"]
    out += [f"        {name!r}: {count}," for name, count in record["per_class"].items()]
    out += ["    },", "}"]
    return "\n".join(out) + "\n"


def write_record(record: Mapping[str, Any], path: str) -> None:
    """Rewrite the text between the two markers of ``path`` (this module) with ``record``."""
    if not isinstance(path, str) or not path.endswith(".py"):
        raise ValueError(f"write_record: path must be the name of a .py file, got {path!r}")
    text = open(path, encoding="utf-8").read()
    pattern = re.compile(r"(# RECORD-BEGIN\n).*?(# RECORD-END\n)", re.S)
    if len(pattern.findall(text)) != 1:
        raise ValueError(f"write_record: {path} does not carry exactly one RECORD block")
    new = pattern.sub(lambda m: m.group(1) + record_source(record) + m.group(2), text)
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(new)


#: The verdict of each concrete class (the worst over its instances). A RECORD of the tip's reading, labelled so: its only law is the three
#: planted controls of planted_verdicts. A unit that moves a class edits its line in its own commit (the hard gates name the class).
EXPECTED_VERDICT: dict[str, str] = {
    'AdjointOperator': 'wrong space',
    'AxisPullbackOperator': 'FITS',
    'AxisRetractionOperator': 'FITS',
    'AxisSectionOperator': 'FITS',
    'BoundOperator': 'undecided',
    'BulkAnalysisOperator': 'undecided',
    'BulkLift': 'wrong variance',
    'CompositeBound': 'undecided',
    'ConstantMultiplier': 'no ends',
    'CoupledOperator': 'wrong variance',
    'CoupledSubstitutionOperator': 'wrong variance',
    'CrossGramInverse': 'undecided',
    'DSACorrection': 'FITS',
    'DiagonalOperator': 'no ends',
    'DiffusionBoundaryOperator': 'wrong variance',
    'FissionMomentOperator': 'undecided',
    'FissionOperator': 'wrong variance',
    'FlattenedOperator': 'wrong variance',
    'FrameAnalysis': 'undecided',
    'FrameReconstruction': 'undecided',
    'GreenOperator': 'wrong variance',
    'HarmonicAnalysisOperator': 'undecided',
    'HarmonicReconstructionOperator': 'undecided',
    'IdentityOperator': 'no ends',
    'InverseOperator': 'wrong space',
    'IsotropicEmissionOperator': 'FITS',
    'IsotropicFission': 'wrong variance',
    'IsotropicN2N': 'wrong variance',
    'IsotropicScattering': 'wrong variance',
    'IsotropicTransfer': 'undecided',
    'KernelProjectionGauge': 'FITS',
    'LeakageOperator': 'wrong variance',
    'LegendreMomentTransfer': 'undecided',
    'MatrixInverseOperator': 'wrong variance',
    'MultiplicationOperator': 'wrong variance',
    'N2NOperator': 'wrong variance',
    'OperatorProduct': 'wrong variance',
    'OperatorSum': 'wrong space',
    'PartialCurrentOperator': 'FITS',
    'PermutationOperator': 'FITS',
    'PointwiseOperator': 'no ends',
    'RadialCharacteristicBoundaryOperator': 'wrong space',
    'RadialCharacteristicEmission': 'wrong space',
    'RadialCharacteristicOperator': 'wrong space',
    'RadialCharacteristicReconstruction': 'no ends',
    'RadialCharacteristicSeeding': 'wrong space',
    'RankOneOperator': 'no ends',
    'RankOneReemission': 'FITS',
    'RealizedSum': 'FITS',
    'RieszLowerOperator': 'wrong space',
    'RieszRaiseOperator': 'wrong space',
    'SNBoundaryOperator': 'wrong variance',
    'SNMaskedBoundaryOperator': 'wrong variance',
    'ScaledOrdinatePermutation': 'FITS',
    'ScatteringOperator': 'wrong variance',
    'ScheduledInvertibleOperator': 'wrong variance',
    'SparseAssembledOperator': 'FITS',
    'StreamingCollisionOperator': 'wrong variance',
    'StreamingOperator': 'wrong variance',
    'SweepOperator': 'wrong variance',
    'SystemRestrictionOperator': 'FITS',
    'TensorProductOperator': 'no ends',
    'TraceRestrictionOperator': 'no ends',
    'TransferOperator': 'undecided',
    'WindowedSweep': 'undecided',
    'ZeroMap': 'FITS',
    'ZeroMorphism': 'FITS',
    'ZeroOperator': 'no ends',
    '_DualOperator': 'wrong space',
}

# ── the record: the instance counts of the population (re-recorded by the script's --record) ─────────────────────────
# RECORD-BEGIN
RECORD: dict[str, Any] = {
    "instances": 3095, "structural": 516, "derived": 2579, "capped": False,
    "across": 834,
    "seed_failures": [
        'N2NOperator.kernel @ sn_box.system.loss._blocks[0][0]._terms[ -> ValueError',
        'N2NOperator.kernel @ sn_box_p1.system.loss._blocks[0][0]._ter -> ValueError',
        'N2NOperator.kernel @ sn_cylinder.system.loss._blocks[0][0]._t -> ValueError',
        'N2NOperator.kernel @ sn_slab.system.loss._blocks[0][0]._terms -> ValueError',
        'N2NOperator.kernel @ sn_slab_anisotropic.system.loss._blocks[ -> ValueError',
        'N2NOperator.kernel @ sn_sphere.system.loss._blocks[0][0]._ter -> ValueError',
        'ScatteringOperator.kernel @ sn_box.system.loss._blocks[0][0]._terms[ -> ValueError',
        'ScatteringOperator.kernel @ sn_cylinder.system.loss._blocks[0][0]._t -> ValueError',
        'ScatteringOperator.kernel @ sn_slab.system.loss._blocks[0][0]._terms -> ValueError',
        'ScatteringOperator.kernel @ sn_sphere.system.loss._blocks[0][0]._ter -> ValueError',
        'sn_box.DSACorrection.from_problem -> NotImplementedError',
        'sn_box_p1.DSACorrection.from_problem -> NotImplementedError',
        'sn_cylinder.DSACorrection.from_problem -> NotImplementedError',
        'sn_sphere.DSACorrection.from_problem -> NotImplementedError',
    ],
    "per_class": {
        'AdjointOperator': 419,
        'AxisPullbackOperator': 6,
        'AxisRetractionOperator': 6,
        'AxisSectionOperator': 6,
        'BoundOperator': 1,
        'BulkAnalysisOperator': 2,
        'BulkLift': 2,
        'CompositeBound': 1,
        'ConstantMultiplier': 1,
        'CoupledOperator': 20,
        'CoupledSubstitutionOperator': 12,
        'CrossGramInverse': 1,
        'DSACorrection': 2,
        'DiagonalOperator': 8,
        'DiffusionBoundaryOperator': 1,
        'FissionMomentOperator': 6,
        'FissionOperator': 12,
        'FlattenedOperator': 2,
        'FrameAnalysis': 7,
        'FrameReconstruction': 7,
        'GreenOperator': 22,
        'HarmonicAnalysisOperator': 18,
        'HarmonicReconstructionOperator': 18,
        'IdentityOperator': 36,
        'InverseOperator': 18,
        'IsotropicEmissionOperator': 4,
        'IsotropicFission': 14,
        'IsotropicN2N': 14,
        'IsotropicScattering': 14,
        'IsotropicTransfer': 2,
        'KernelProjectionGauge': 1,
        'LeakageOperator': 1,
        'LegendreMomentTransfer': 38,
        'MatrixInverseOperator': 7,
        'MultiplicationOperator': 8,
        'N2NOperator': 12,
        'OperatorProduct': 54,
        'OperatorSum': 126,
        'PartialCurrentOperator': 4,
        'PermutationOperator': 57,
        'PointwiseOperator': 1,
        'RadialCharacteristicBoundaryOperator': 2,
        'RadialCharacteristicEmission': 4,
        'RadialCharacteristicOperator': 2,
        'RadialCharacteristicReconstruction': 4,
        'RadialCharacteristicSeeding': 2,
        'RankOneOperator': 9,
        'RankOneReemission': 3,
        'RealizedSum': 1,
        'RieszLowerOperator': 417,
        'RieszRaiseOperator': 417,
        'SNBoundaryOperator': 6,
        'SNMaskedBoundaryOperator': 4,
        'ScaledOrdinatePermutation': 9,
        'ScatteringOperator': 12,
        'ScheduledInvertibleOperator': 2,
        'SparseAssembledOperator': 1,
        'StreamingCollisionOperator': 6,
        'StreamingOperator': 6,
        'SweepOperator': 24,
        'SystemRestrictionOperator': 2,
        'TensorProductOperator': 53,
        'TraceRestrictionOperator': 1,
        'TransferOperator': 1,
        'WindowedSweep': 2,
        'ZeroMap': 4,
        'ZeroMorphism': 18,
        'ZeroOperator': 1,
        '_DualOperator': 1091,
    },
}
# RECORD-END
