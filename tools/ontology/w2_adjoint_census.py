r"""W2a unit A3: the census of ``op.H`` over A0's population, captured on one tree and compared across two.

Two verbs, each an instrument with its population stated (X2): the population is the STRUCTURAL instances of ``tests/_harness/operator_ends.build_population()``
(520 of 3098), keyed by the walker's path.

``capture``: for every structural instance, the type of ``op.H`` (or ``REFUSED:<class>``) and ``op.H`` applied to a member seeded by ``crc32`` of the path, with the
per-reason drop breakdown (a count downstream of a filter cannot count what the filter dropped).

    TREE=<tree root> OUT=<file.pkl> <python> [-O] -I tools/ontology/w2_adjoint_census.py capture

``compare``: two captures, printing the type moves, the values compared (bitwise equal on how many) and the newly refused or built.

    <python> -I tools/ontology/w2_adjoint_census.py compare <base.pkl> <after.pkl>

Acceptance of A3 against the A2 tip: every applied value bitwise equal (365 of 365), 0 newly refused, 0 newly built, 0 shape moves, and exactly 30 type moves from
``REFUSED:MissingAdjoint`` to ``REFUSED:Unbound`` (the refusal of an unbound end now names its own class).
"""

from __future__ import annotations

import collections
import os
import pickle
import sys
import warnings
import zlib
from collections.abc import Iterable
from typing import Any

import numpy as np


def capture(tree: str, out: str) -> None:
    sys.path.insert(0, tree)
    warnings.simplefilter("ignore")
    import orpheus
    from tests._harness import operator_ends as OE

    print(orpheus.__file__, "plain" if __debug__ else "-O")
    pop = OE.build_population()
    structural = [i for i in pop.instances if not i.derived]
    print("population", len(pop.instances), "structural", len(structural), "n_structural", pop.n_structural)
    rows: dict[str, tuple] = {}
    drops: collections.Counter = collections.Counter()
    for inst in structural:
        op = inst.op
        try:
            H = op.H
        except Exception as error:  # noqa: BLE001 - the census reads any refusal
            rows[inst.path] = (inst.cls, "REFUSED:" + type(error).__name__, None, str(error)[:120])
            drops["H refused"] += 1
            continue
        d = H.domain
        if d is None:
            rows[inst.path] = (inst.cls, type(H).__name__, None, "no domain")
            drops["H domain None"] += 1
            continue
        rng = np.random.default_rng(zlib.crc32(inst.path.encode()))
        try:
            c = rng.standard_normal(d.n_coordinates)
            try:
                x = d.member(c.reshape(d.shape) if hasattr(d, "shape") else c)
            except Exception:  # noqa: BLE001
                x = c.reshape(d.shape)
            y = H.apply(x)
            cod = H.codomain
            try:
                yv = np.asarray(cod.coordinates_of(y), float).ravel() if cod is not None else np.asarray(y, float).ravel()
            except Exception:  # noqa: BLE001
                yv = np.asarray(getattr(y, "values", y), float).ravel()
            rows[inst.path] = (inst.cls, type(H).__name__, yv, "")
        except Exception as error:  # noqa: BLE001
            rows[inst.path] = (inst.cls, type(H).__name__, None, "apply " + type(error).__name__ + ": " + str(error)[:100])
            drops["apply raised " + type(error).__name__] += 1
    print("rows", len(rows), "applied", sum(1 for r in rows.values() if r[2] is not None), "drops", dict(drops))
    print("H types", dict(collections.Counter(r[1] for r in rows.values())))
    with open(out, "wb") as handle:
        pickle.dump(rows, handle)


def compare(base_file: str, after_file: str) -> None:
    with open(base_file, "rb") as handle:
        base = pickle.load(handle)
    with open(after_file, "rb") as handle:
        after = pickle.load(handle)
    if set(base) != set(after):
        raise SystemExit(f"the two captures key different instances: {len(set(base) ^ set(after))} differ")
    n = len(base)
    type_moves: collections.Counter = collections.Counter()
    val, newly_refused, newly_built, shape_moves = [], [], [], []
    for key in base:
        cb, tb, vb, _ = base[key]
        ca, ta, va, na = after[key]
        if tb != ta:
            type_moves[(cb, tb, ta)] += 1
            if ta.startswith("REFUSED") and not tb.startswith("REFUSED"):
                newly_refused.append((key, cb, ta, na))
            if tb.startswith("REFUSED") and not ta.startswith("REFUSED"):
                newly_built.append((key, cb, ta))
        if vb is not None and va is not None:
            if vb.shape != va.shape:
                shape_moves.append((key, cb, vb.shape, va.shape))
                continue
            val.append((key, cb, tb, ta, bool(np.array_equal(vb, va))))
    print(f"N = {n} structural instances; .H type changed on {sum(type_moves.values())} of {n}")
    for (c, tb, ta), count in sorted(type_moves.items(), key=lambda t: -t[1]):
        print(f"   {count:4d}  {c}: {tb} -> {ta}")
    print(f"values compared on {len(val)} of {n} (both sides applied); bitwise equal {sum(v[4] for v in val)}")
    print(f"newly refused: {len(newly_refused)}; newly built: {len(newly_built)}; shape moves: {len(shape_moves)}")
    for row in newly_refused + newly_built + shape_moves:
        print("  ", row)


def posed(instances: Iterable[Any]) -> list[Any]:
    """The instances whose two ends are declared: the ones the fold judges."""
    return [i for i in instances if i.op.domain is not None and i.op.codomain is not None]


def undecided_atoms(instances: Iterable[Any], identification: Any = None) -> list[Any]:
    """The posed instances the fold leaves ``UNDECIDED``."""
    from orpheus.numerics import operator as O
    from orpheus.numerics.identification import WHOLE

    d = WHOLE if identification is None else identification
    return [i for i in posed(instances) if O.descent_verdict(i.op, d) is O.DescentVerdict.UNDECIDED]


def equal_ends(instances: Iterable[Any]) -> tuple[collections.Counter, collections.Counter]:
    """Over the pairs of operators that compare equal, by class: the pairs read, and the pairs whose ends differ."""
    by_class: dict[type, list] = collections.defaultdict(list)
    seen: set[int] = set()
    for inst in instances:
        if id(inst.op) not in seen:
            seen.add(id(inst.op))
            by_class[type(inst.op)].append(inst.op)
    read: collections.Counter = collections.Counter()
    unequal: collections.Counter = collections.Counter()
    for cls, ops in by_class.items():
        for k, a in enumerate(ops):
            for b in ops[k + 1 :]:
                if a == b:
                    read[cls.__name__] += 1
                    if a.domain != b.domain or a.codomain != b.codomain:
                        unequal[cls.__name__] += 1
    return read, unequal


def two_forms(instances: Iterable[Any]) -> dict[str, Any]:
    """The exact test on every bound operator with a singular domain, once per input form: the typed member and the bare array.

    Counts the objects, those both forms read, the verdicts that differ among those and the images compared and bitwise equal, on the whole arm.
    """
    from orpheus.numerics import operator as O
    from orpheus.numerics.identification import WHOLE

    counts = {"objects": 0, "both": 0, "differ": 0, "images": 0, "bitwise": 0}
    seen: set[int] = set()
    for inst in posed(instances):
        op = inst.op
        if id(op) in seen:
            continue
        seen.add(id(op))
        kernel = WHOLE.kernel_basis(op.domain)
        if kernel.shape[1] == 0:
            continue
        counts["objects"] += 1
        readings = [_read_one_form(op, form, kernel) for form in _both_forms(op.domain)]
        if len(readings) < 2 or any(r is None for r in readings):
            continue
        counts["both"] += 1
        (v1, y1), (v2, y2) = readings
        counts["differ"] += v1 is not v2
        counts["images"] += len(y1)
        counts["bitwise"] += sum(np.array_equal(a, b) for a, b in zip(y1, y2))
    return counts


def _both_forms(space: Any) -> list:
    from orpheus.numerics import operator as O

    return list(O._input_forms(space))


def _read_one_form(op: Any, form: Any, kernel: np.ndarray) -> Any:
    """The exact test's verdict and the images of the kernel columns with ``op`` fed in ``form`` alone, or ``None`` where it takes no such form."""
    from orpheus.numerics import operator as O
    from orpheus.numerics.identification import WHOLE

    both = O._input_forms
    O._input_forms = lambda space: iter([form])
    try:
        verdict = O._probe(op, op.domain, kernel, WHOLE)
        if verdict is O.DescentVerdict.UNDECIDED:
            return None
        gain = np.random.default_rng(O._PROBE_SEED).standard_normal(op.domain.n_coordinates)  # the gain application, then each kernel column
        images = [np.asarray(op.codomain.coordinates_of(op.apply(form(c))), float).ravel() for c in (gain, *(k / np.abs(k).max() for k in kernel.T))]
    finally:
        O._input_forms = both
    return verdict, images


def label_arm_mints(instances: Iterable[Any]) -> tuple[int, int]:
    """Over the Riesz legs of the population under each label arm that meets both ends: the reads, and those whose leg's codomain mints a member differently from its domain.

    The exact test takes the typed member only where the space mints one, so only such a leg could move a verdict between a decision and ``UNDECIDED``.
    """
    from orpheus.numerics import operator as O
    from orpheus.numerics.identification import LabelIdentification

    reads = moved = 0
    for inst in instances:
        leg = inst.op
        if type(leg) is not O.RieszLeg:
            continue
        for label in getattr(leg.domain, "labels", ()) or ():
            d = LabelIdentification(frozenset({label}))
            if d.meets(leg.domain) is None and d.meets(leg.codomain) is None:
                reads += 1
                moved += leg.codomain.has_zero != leg.domain.has_zero
    return reads, moved


def main(argv: list[str]) -> int:
    if argv[:1] == ["capture"]:
        capture(os.environ["TREE"], os.environ["OUT"])
        return 0
    if argv[:1] == ["compare"] and len(argv) == 3:
        compare(argv[1], argv[2])
        return 0
    print("usage: capture (TREE, OUT in the environment) | compare <base.pkl> <after.pkl>")
    return 2


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
