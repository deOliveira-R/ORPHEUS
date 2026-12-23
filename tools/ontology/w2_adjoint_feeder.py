r"""The feeder of W2a unit A5b: read the defining identity of a built adjoint on a member its operator really takes.

The identity is :math:`B_W(A\psi, \phi) = B_V(\psi, A^{d}\phi)`, with :math:`B` the space's own form on the whole arm and the
forms of the identification's slots on a label arm. Many operators of the population take no generic array, so each side is fed
the first member its operator accepts, out of a fixed list of typed constructions, and, where none is accepted, a batch over the
spectator axes of the operator's root (the pairing then summed over the batch).

A reading is a reading only if the adjoint's image is not zero (X1): on a zero image the two sides agree whatever the adjoint is.

Population: A0's (``tests/_harness/operator_ends.build_population``). Verb::

    TREE=<tree root> <python> [-O] -I tools/ontology/w2_adjoint_feeder.py
"""

from __future__ import annotations

import collections
import dataclasses
import os
import sys
import warnings
import zlib
from typing import Any

import numpy as np

SEEDS = 5


@dataclasses.dataclass(frozen=True)
class Reading:
    """One (object, identification) read: ``residual`` is the identity's defect over the magnitude of its two sides, ``image`` the largest entry of the adjoint's image."""

    path: str
    cls: str
    residual: float | None
    image: float
    feed: str
    errors: tuple[str, ...] = ()

    @property
    def read(self) -> bool:
        return self.residual is not None and self.image > 0.0


def _flat(space: Any, y: Any) -> np.ndarray:
    try:
        return np.asarray(space.coordinates_of(y), float).ravel()
    except (TypeError, ValueError, AttributeError, KeyError):
        return np.asarray(y.to_flat() if hasattr(y, "to_flat") else getattr(y, "values", y), float).ravel()


def _shaped(space: Any, c: np.ndarray) -> np.ndarray:
    return c.reshape(space.shape) if hasattr(space, "shape") else c


def _member(space: Any, c: np.ndarray) -> Any:
    try:
        return space.member(_shaped(space, c))
    except (TypeError, ValueError):
        return space.member(c)


def _source_twins() -> dict[str, type]:
    from orpheus.numerics.field import Field

    def walk(c: type) -> set[type]:
        return {c} | {x for s in c.__subclasses__() for x in walk(s)}

    return {c.__name__: c for c in walk(Field) if c.__name__.endswith("SourceSink")}


def _as_source(block: Any, twins: dict[str, type]) -> Any:
    """``block`` with every flux leaf read in the source role, the role a transposed solve takes."""
    for cls in type(block).__mro__:
        twin = twins.get(cls.__name__.replace("Flux", "SourceSink"))
        if twin is not None and twin is not cls:
            return twin(values=block.values, space=block.space)
    if hasattr(block, "blocks"):
        return block.with_blocks(tuple(_as_source(b, twins) for b in block.blocks))
    return block


def _composite(space: Any, c: np.ndarray, bulk_role: type) -> Any:
    """A composite on a space with no installed mint, built block by block: ``bulk_role`` on the bulk with the angular trace."""
    from orpheus.transport.fields.angular_boundary_flux import AngularBoundaryFlux
    from orpheus.transport.fields.harmonic_moment_flux import HarmonicMomentFlux
    from orpheus.transport.full_field import FullField

    bulk, trace = space.summand("bulk"), space.summand("trace")
    kwargs = {"L": bulk.shape[0] - 1} if bulk_role is HarmonicMomentFlux else {}
    return FullField(
        interior=bulk_role(values=_shaped(bulk, c[space.slice_of("bulk")]), space=bulk, **kwargs),
        boundary=AngularBoundaryFlux(values=_shaped(trace, c[space.slice_of("trace")]), space=trace),
    )


def _feeds() -> dict[str, Any]:
    from orpheus.transport.fields.angular_flux import AngularFlux
    from orpheus.transport.fields.angular_source_sink import AngularSourceSink
    from orpheus.transport.fields.harmonic_moment_flux import HarmonicMomentFlux
    from orpheus.transport.fields.harmonic_moment_source_sink import HarmonicMomentSourceSink

    twins = _source_twins()
    plain = lambda cls: lambda s, c: cls(values=_shaped(s, c), space=s)
    moment = lambda cls: lambda s, c: cls(values=_shaped(s, c), space=s, L=s.shape[0] - 1)
    return {
        "member": _member,
        "array": _shaped,
        "AngularFlux": plain(AngularFlux),
        "AngularSourceSink": plain(AngularSourceSink),
        "HarmonicMomentFlux": moment(HarmonicMomentFlux),
        "HarmonicMomentSourceSink": moment(HarmonicMomentSourceSink),
        "moment composite": lambda s, c: _composite(s, c, HarmonicMomentFlux),
        "angular composite": lambda s, c: _composite(s, c, AngularFlux),
        "source composite": lambda s, c: _as_source(_member(s, c), twins),
        "angular source composite": lambda s, c: _as_source(_composite(s, c, AngularFlux), twins),
    }


def _form(space: Any, on: frozenset[str] | None, x: np.ndarray, inverse: bool = False) -> np.ndarray:
    """The form of ``space`` on the slots ``on`` it carries with a form (the others at weight one), on flat coordinates, summand by summand."""
    from orpheus.numerics.space import TensorSpace

    if isinstance(space, TensorSpace):
        slots = frozenset(space.formed_labels) if on is None else frozenset(on) & frozenset(space.formed_labels)
        return np.asarray((space.sharp_on if inverse else space.apply_form_on)(_shaped(space, x), slots)).ravel() if slots else x
    if hasattr(space, "summands"):
        out = np.zeros_like(x)
        for label in space.summand_labels:
            out[space.slice_of(label)] = _form(space.summand(label), on, x[space.slice_of(label)], inverse)
        return out
    return np.asarray((space.apply_inverse_metric if inverse else space.apply_metric)(_shaped(space, x))).ravel()


def _bound_ends(op: Any) -> tuple[Any, ...]:
    """The spaces a field fed to ``op`` may be bound to: its domain, then every end of the operators it wraps that has as many coordinates (a dual takes fields bound to the primal spaces)."""
    ends, inner = [op.domain], getattr(op, "inner", None)
    while inner is not None:
        ends += [e for e in (inner.codomain, inner.domain) if e is not None and e.n_coordinates == op.domain.n_coordinates and e is not ends[0]]
        inner = getattr(inner, "inner", None)
    return tuple(ends)


def _attempt(op: Any, domain: Any, codomain: Any, batch: np.ndarray, tail: tuple[int, ...], feeds: dict, used: set[str]) -> np.ndarray:
    """``op`` applied to the columns of ``batch``, as columns of codomain coordinates."""
    k = batch.shape[1]
    if tail:
        y = np.asarray(op.apply(batch.reshape(tuple(domain.shape) + tail)), float)
        used.add("batch")
        return y.reshape(codomain.n_coordinates, k)
    errors = []
    for name, feed, end in ((n, f, e) for e in _bound_ends(op) for n, f in feeds.items()):
        try:
            y = _flat(codomain, op.apply(feed(end, batch[:, 0])))
            if y.size != codomain.n_coordinates:
                raise ValueError(f"image of size {y.size}")
        except Exception as error:  # noqa: BLE001 - a refused feed is recorded and the next one tried
            errors.append(f"{name}: {type(error).__name__} {str(error)[:120]}")
            continue
        used.add(name)
        return y[:, None]
    raise _Unfed(tuple(errors))


class _Unfed(Exception):
    pass


def read(op: Any, identification: Any, path: str, tails: tuple[tuple[int, ...], ...] = ()) -> Reading:
    """The identity of ``op.adjoint(identification)``, on up to :data:`SEEDS` draws until the adjoint's image is not zero."""
    from orpheus.numerics.identification import WHOLE

    adjoint = op.adjoint(identification)
    V, W = op.domain, op.codomain
    on = None if identification is WHOLE else identification.on
    feeds = _feeds()
    errors: tuple[str, ...] = ()
    result = Reading(path, type(op).__name__, None, 0.0, "")
    for tail in ((), *tails):
        k = int(np.prod(tail)) if tail else 1
        for seed in range(SEEDS):
            rng = np.random.default_rng([zlib.crc32(path.encode()), seed])
            psi, phi = rng.standard_normal((V.n_coordinates, k)), rng.standard_normal((W.n_coordinates, k))
            used: set[str] = set()
            try:
                back = _attempt(adjoint, adjoint.domain, adjoint.codomain, phi, tail, feeds, used)
                image = _attempt(op, V, W, psi, tail, feeds, used)
            except _Unfed as unfed:
                errors += unfed.args[0]
                break
            except Exception as error:  # noqa: BLE001
                errors += (f"batch {tail}: {type(error).__name__} {str(error)[:120]}",)
                break
            left = sum(_form(W, on, image[:, j]) @ phi[:, j] for j in range(k))
            right = sum(_form(V, on, psi[:, j]) @ back[:, j] for j in range(k))
            scale = sum(np.abs(_form(W, on, np.abs(image[:, j]))) @ np.abs(phi[:, j]) + np.abs(_form(V, on, np.abs(psi[:, j]))) @ np.abs(back[:, j]) for j in range(k))
            residual = 0.0 if left == right else float(abs(left - right) / max(scale, 1e-300))
            result = Reading(path, type(op).__name__, residual, float(np.abs(back).max()), "+".join(sorted(used)))
            if result.read:
                return result
        if result.residual is not None:
            return result  # fed and every image zero: not a reading
    return dataclasses.replace(result, errors=errors)


def tails_of(population: Any) -> dict[str, tuple[tuple[int, ...], ...]]:
    """For each root, the spectator axes met on an end of one of its objects, smallest first."""
    from orpheus.numerics.space import TensorSpace

    tails: dict[str, set] = collections.defaultdict(set)
    for inst in population.instances:
        for end in (inst.op.domain, inst.op.codomain):
            if isinstance(end, TensorSpace):
                shape = tuple(end.shape)
                for k in range(1, len(shape)):
                    tails[inst.path.split(".")[0]].add(shape[k:])
    return {root: tuple(sorted(t, key=lambda s: (int(np.prod(s)), len(s)))) for root, t in tails.items()}


def zero_by_data(problem: Any) -> bool:
    """Every mixture of ``problem`` has an identically zero (n,2n) table."""
    return all(np.count_nonzero(table.toarray()) == 0 for mixture in problem.materials.values() for table in mixture.Sig2)


#: The companion's (n,2n) tables at scattering orders 0 and 1 (from group, to group).
COMPANION_SIG2 = (((0.010, 0.020), (0.0, 0.005)), ((0.004, 0.006), (0.0, 0.002)))


def companion_problem(problem: Any) -> Any:
    """``problem`` with a nonzero (n,2n) table at orders 0 and 1: the data on which the (n,2n) objects, zero operators on the fixture, have an image."""
    from scipy.sparse import csr_matrix

    from orpheus.sn.problem import SNProblem
    from tests.gates._exterior import conditions_for
    from tests.gates.cross_method.w1 import _fixtures as FX

    tables = [csr_matrix(np.array(table)) for table in COMPANION_SIG2]
    materials = {key: dataclasses.replace(mixture, Sig2=list(tables)) for key, mixture in problem.materials.items()}
    return SNProblem(problem.mesh, problem.quad, materials, scheme=None, scattering_order=problem.scattering_order, boundary_conditions=conditions_for(problem.mesh, FX._sn_table()))


def moment_kernels(population: Any) -> list[Any]:
    """The structural products whose adjoint on the ``angular`` arm is built and whose ``apply`` refuses a bare array of their domain with the moment verbs' ``ValueError``."""
    from orpheus.numerics import operator as O

    d = _angular()
    out = []
    for inst in population.instances:
        op = inst.op
        if inst.derived or not isinstance(op, O.OperatorProduct) or op.domain is None or not any(e is not None and "angular" in getattr(e, "labels", ()) for e in (op.domain, op.codomain)):
            continue
        try:
            op.adjoint(d)
        except O.MissingAdjoint:
            continue
        try:
            op.apply(_shaped(op.domain, np.zeros(op.domain.n_coordinates)))
        except ValueError:
            out.append(inst)
        except Exception:  # noqa: BLE001 - any other refusal of an array is not the moment verbs'
            continue
    return out


def _angular() -> Any:
    from orpheus.numerics.identification import LabelIdentification

    return LabelIdentification(frozenset({"angular"}))


@dataclasses.dataclass(frozen=True)
class Tally:
    """The readings of a list of objects: those read where they stand, those zero there by their data and read on the companion, and those not read."""

    read: tuple[Reading, ...]
    companion: tuple[Reading, ...]
    unread: tuple[Reading, ...]

    @property
    def worst(self) -> float:
        return max((r.residual for r in (*self.read, *self.companion) if r.residual is not None), default=0.0)


def tally(population: Any, instances: list[Any], identification: Any) -> Tally:
    """Read every instance. An object with a zero image whose problem's (n,2n) table is identically zero is read on the companion problem; an object read in neither place is named in ``unread``.

    A zero image is no evidence: such an object counts through its companion reading only.
    """
    from tests._harness import operator_ends as OE

    tails = tails_of(population)
    companions: dict[str, Any] = {}
    read_here: list[Reading] = []
    read_there: list[Reading] = []
    unread: list[Reading] = []
    for inst in instances:
        root = inst.path.split(".")[0]
        here = read(inst.op, identification, inst.path, tails.get(root, ()))
        if here.read:
            read_here.append(here)
            continue
        seed = population.seeds.get(root)
        if here.residual is None or seed is None or not hasattr(seed.obj, "materials") or not zero_by_data(seed.obj):
            unread.append(here)
            continue
        if root not in companions:
            companions[root] = OE.problem_objects(companion_problem(seed.obj), root)
        other = companions[root].get(inst.path)
        if other is None or type(other).__name__ != inst.cls:
            unread.append(dataclasses.replace(here, errors=(f"the companion holds no {inst.cls} at this path",)))
            continue
        there = read(other, identification, inst.path, tails.get(root, ()))
        (read_there if there.read else unread).append(there)
    return Tally(tuple(read_here), tuple(read_there), tuple(unread))


def main(tree: str) -> int:
    sys.path.insert(0, tree)
    warnings.simplefilter("ignore")
    import orpheus
    from orpheus.numerics.identification import WHOLE
    from tests._harness import operator_ends as OE
    from tools.ontology.w2_adjoint_census import undecided_atoms

    print(orpheus.__file__, "plain" if __debug__ else "-O")
    population = OE.build_population()
    bad = 0
    for name, instances, d in (("undecided, whole arm", undecided_atoms(population.instances), WHOLE), ("moment kernels, angular arm", moment_kernels(population), _angular())):
        result = tally(population, instances, d)
        print(f"{name}: {len(instances)} objects; read {len(result.read)}; zero by data, read on the companion {len(result.companion)}; not read {len(result.unread)}; worst residual {result.worst:.1e}")
        for reading in result.unread:
            print("   NOT READ", reading.cls, reading.path, reading.errors[:1])
        bad += len(result.unread) + (result.worst > 1e-12)
    return int(bad > 0)


if __name__ == "__main__":
    raise SystemExit(main(os.environ["TREE"]))
