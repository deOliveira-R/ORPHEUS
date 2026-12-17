"""Grow the candidate sets of ``s5_invariance_baseline.json`` to the set the measure reads its candidates from.

The baseline records, per rule, the candidate groups read from the orbit barycentres (``PointSpace.ambient_points``),
which the measure does not read on a fold by a finite group: it reads the images of each node's representative under
the group (``orpheus.numerics.measure._unfolded_points``).  This script reads that set on the tree it runs in, checks
that it holds every recorded candidate, writes the union into each rule's ``candidates`` and records the change under
``candidates_grown``.  It was run once, on the tip ``6e6eb1b89``, before the orbit spaces were split by their base; the
verdicts of the added groups are the record's own where it has them (``is_invariant_under``), all ``False``.

Run from the repository root: ``python tests/gates/numerics/data/grow_s5_candidates.py``.
"""
from __future__ import annotations

import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT))

import orpheus  # noqa: E402

if not pathlib.Path(orpheus.__file__).resolve().is_relative_to(ROOT):
    raise SystemExit(f"orpheus is imported from {orpheus.__file__}, not from {ROOT}")

from orpheus.geometry import symmetry  # noqa: E402
from orpheus.numerics import measure  # noqa: E402
from tests.gates.numerics import test_invariance_composition as composition  # noqa: E402

DATA = pathlib.Path(__file__).with_name("s5_invariance_baseline.json")


def main() -> None:
    payload = json.loads(DATA.read_text())
    if "candidates_grown" in payload:
        raise SystemExit("the candidate sets are grown already")
    window = measure.WEIGHT_ATOL * payload["node_window_factor"]
    grown = {}
    for label in composition._ANSWERED:
        m, _ = composition._built(label)
        read = {g.name for g in symmetry.candidate_groups(measure._unfolded_points(m.support, m.nodes), atol=window)}
        rule = payload["rules"][label]
        recorded = set(rule["candidates"])
        if not recorded <= read:
            raise SystemExit(f"{label}: the measure's set loses {sorted(recorded - read)}")
        if read != recorded:
            grown[label] = sorted(read - recorded)
            rule["candidates"] = sorted(read)
    payload["candidates_grown"] = {
        "by": "symmetry.candidate_groups on measure._unfolded_points, the set the measure reads its candidates from",
        "commit": "6e6eb1b89",
        "generator": "tests/gates/numerics/data/grow_s5_candidates.py",
        "added": grown,
    }
    DATA.write_text(json.dumps(payload, sort_keys=True, separators=(",", ":")) + "\n")
    print(f"{len(grown)} of {len(composition._ANSWERED)} answered rules grew")


if __name__ == "__main__":
    main()
