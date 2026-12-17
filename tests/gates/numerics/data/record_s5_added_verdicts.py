"""Record the verdicts of the candidate groups the grown candidate sets of ``s5_invariance_baseline.json`` added.

``grow_s5_candidates.py`` grew the candidate sets of 26 rules by the divisor groups their unfolded points offer; 100 of
the 128 added groups had a recorded verdict already, and 28 (``C_12``, ``C_16``, ``C_32``, ``D_12h``, ``D_16h``,
``D_32h``) had none, so no gate would see one of them turn ``True``.  This script writes each missing verdict into the
rule's ``is_invariant_under``, and only where two derivations agree:

* the measure's own verdict, ``DiscreteMeasure.is_invariant_under``;
* a derivation by hand that shares none of the measure's machinery.  A group acts on the orbit space ``S^2/sigma_a``
  only if it normalises the mirror, and the rotation by ``2 pi / n`` about z normalises ``sigma_a`` iff it maps the
  mirror's normal ``e_a`` to itself or its negative: ``a = z``, or ``n <= 2``.  Where it does, each node is written
  beside its mirror image (a node given in the chart first gets its dropped column back, the mirror's axis, as the
  square root of one less the others' squares), and the rule is invariant under ``C_n`` iff the rotation maps every
  unfolded node onto an unfolded node of the same weight, within the measure's node window.  ``D_nh`` contains
  ``C_n``, so a rule that is not ``C_n``-invariant is not ``D_nh``-invariant; a ``D_nh`` whose ``C_n`` is admitted is
  not decided by hand, and the script stops there;
* the record's own verdicts, by downward closure: a group that contains a recorded subgroup with a ``False`` verdict
  is not an invariance group either (``test_the_record_is_downward_closed`` is the law).  A ``False`` with no such
  subgroup stops the script.

Run on the tree that split the orbit spaces by their base, every one of the 28 is ``False``, each decided by the
normaliser (the rotation test decides none of them) and each witnessed by a recorded ``False`` subgroup.  The rule by
hand is not vacuous: over the ``C_n`` verdicts the record already held on the mirror-fold rules it agrees on 204 of 204,
33 of them ``True``.

A first rule by hand, the rotation test alone, was refuted: on ``folded_product|n_mu=2,n_phi=16`` (a ``sigma_y`` fold)
the unfolded nodes are ``C_16``-invariant about z, and the measure answers ``False``.  The fact it establishes: a group
that does not normalise the fold's mirror does not act on the orbit space, so its verdict is ``False`` whatever the
unfolded nodes do; the normaliser clause above is that fact.

A disagreement stops the script and writes nothing.  It was run once, on the tree that split the orbit spaces by their
base.  Run from the repository root: ``python tests/gates/numerics/data/record_s5_added_verdicts.py``.
"""
from __future__ import annotations

import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT))

import orpheus  # noqa: E402

if not pathlib.Path(orpheus.__file__).resolve().is_relative_to(ROOT):
    raise SystemExit(f"orpheus is imported from {orpheus.__file__}, not from {ROOT}")

from orpheus.geometry.symmetry import Realization  # noqa: E402
from orpheus.numerics import measure  # noqa: E402
from tests.gates.numerics import test_invariance_composition as composition  # noqa: E402

DATA = pathlib.Path(__file__).with_name("s5_invariance_baseline.json")


def _unfolded_by_hand(m, axis: int) -> "tuple[np.ndarray, np.ndarray]":
    x = np.asarray(m.nodes, dtype=float)
    w = np.asarray(m.weights, dtype=float)
    if x.ndim == 2 and x.shape[1] == 2:
        full = np.zeros((len(x), 3))
        full[:, [i for i in range(3) if i != axis]] = x
        full[:, axis] = np.sqrt(np.maximum(1.0 - (x * x).sum(axis=1), 0.0))
        x = full
    mirrored = x.copy()
    mirrored[:, axis] *= -1.0
    return np.vstack([x, mirrored]), np.concatenate([w, w])


def _rotation_invariant(points: np.ndarray, weights: np.ndarray, n: int, window: float) -> bool:
    c, s = np.cos(2.0 * np.pi / n), np.sin(2.0 * np.pi / n)
    turned = points @ np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]]).T
    for p, wp in zip(turned, weights):
        near = np.max(np.abs(points - p), axis=1) <= window
        if not np.any(near & (np.abs(weights - wp) <= window)):
            return False
    return True


def _by_name(name: str) -> Realization:
    return composition._groups()[name]


def main() -> None:
    payload = json.loads(DATA.read_text())
    if "verdicts_added" in payload:
        raise SystemExit("the added verdicts are recorded already")
    window = measure.WEIGHT_ATOL * payload["node_window_factor"]
    written: dict[str, dict[str, bool]] = {}
    for label, added in payload["candidates_grown"]["added"].items():
        rule = payload["rules"][label]
        m, _ = composition._built(label)
        axis = "xyz".index(m.support.by.name[-1])
        points, weights = _unfolded_by_hand(m, axis)
        for name in added:
            if name in rule["is_invariant_under"]:
                continue
            n = int(name.split("_")[1].rstrip("h"))
            group = Realization.cn(n) if name.startswith("C_") else Realization.dnh(n)
            ours = bool(m.is_invariant_under(group))
            by_hand = (axis == 2 or n <= 2) and _rotation_invariant(points, weights, n, window)
            if by_hand and not name.startswith("C_"):
                raise SystemExit(f"{label}: {name}: its C_{n} is admitted, and the derivation by hand does not decide D_{n}h")
            if not ours and not any(v is False and group.contains(_by_name(h)) for h, v in rule["is_invariant_under"].items()):
                raise SystemExit(f"{label}: {name}: False, and no recorded subgroup is False")
            if ours != by_hand:
                raise SystemExit(f"{label}: {name}: the measure answers {ours}, the derivation by hand {by_hand}")
            written.setdefault(label, {})[name] = ours
    for label, verdicts in written.items():
        payload["rules"][label]["is_invariant_under"].update(verdicts)
    payload["verdicts_added"] = {
        "by": "DiscreteMeasure.is_invariant_under, agreeing with the rotation of the mirror-unfolded nodes by hand",
        "generator": "tests/gates/numerics/data/record_s5_added_verdicts.py",
        "added": {label: sorted(v) for label, v in written.items()},
    }
    DATA.write_text(json.dumps(payload, sort_keys=True, separators=(",", ":")) + "\n")
    count = sum(len(v) for v in written.values())
    print(f"{count} verdicts on {len(written)} rules, all {sorted({b for v in written.values() for b in v.values()})}")


if __name__ == "__main__":
    main()
