"""Re-key the certificate record of ``s5_invariance_baseline.json`` by each element's linear part.

Run once, on a tree where a finite group still lists its elements in the closure order
(``orpheus.geometry.symmetry._closure_order``): there the recorded permutations, kept in that order, are the
tree's own, and each is paired with the element it belongs to. After the closure order is deleted a group
lists its elements in the canonical order alone, so a positional record no longer says which element a
permutation belongs to; the pair does.

For every answered label and every finite group the script rebuilds the certificate, RAISES unless the
permutations of its elements, in the order the tree gives them, equal the recorded list, and then replaces
the list by one ``[linear part as nine doubles in row-major order, permutation]`` pair per element. The three
``chart_mu`` labels are refused by every group (the interval has no O(3) action), so no certificate can be
rebuilt for them and their recorded lists are left as they are. The file is written in the spelling the
frozen generator ``generate_s5_invariance_baseline.py`` used, so the diff is the certificate values only. That
generator is frozen at the commit it names and does not import on a later tree (it reads the retired
``orpheus.numerics.invariance``), so it still writes the positional record and this script is what writes the pairs.

    PYTHONPATH=<tree> python tests/gates/numerics/data/capture_u3a_certificates.py
"""
from __future__ import annotations

import json
import pathlib
import sys

import orpheus.geometry.symmetry as symmetry
from tests.gates.numerics import test_invariance_composition as T

RECORD = pathlib.Path(__file__).resolve().parent / "s5_invariance_baseline.json"


def _spelled(payload: dict) -> str:
    return json.dumps(payload, sort_keys=True, separators=(",", ":")) + "\n"


def main() -> None:
    if not hasattr(symmetry, "_closure_order"):
        raise SystemExit("the closure order is deleted: the ordered record can no longer be matched to its elements")
    text = RECORD.read_text()
    payload = json.loads(text)
    if _spelled(payload) != text:
        raise SystemExit("the record is not in the generator's spelling: positive control failed")
    rebuilt = pairs = certified = 0
    for label in T._ANSWERED:
        measure, _ = T._built(label)
        record = payload["rules"][label]["certificate_permutations"]
        for name, want in record.items():
            cert = measure.certificate_under(T._groups()[name])
            if want is None:
                if cert is not None:
                    raise SystemExit(f"{label} {name}: recorded uncertified, the tree certifies it")
                pairs += 1
                continue
            if cert is None:
                raise SystemExit(f"{label} {name}: recorded certified, the tree refuses it")
            got = [[int(i) for i in p.indices] for p in cert.permutations]
            if got != want:
                raise SystemExit(f"{label} {name}: the ordered record differs from the tree")
            record[name] = [
                [[float(x) for x in op.linear.ravel()], perm]
                for op, perm in zip(cert.operators, got, strict=True)
            ]
            pairs += 1
            certified += 1
            rebuilt += len(got)
    RECORD.write_text(_spelled(payload))
    print(f"pairs {pairs} (certified {certified}), elements {rebuilt}", file=sys.stderr)


if __name__ == "__main__":
    main()
