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
