r"""N12 (#794), G5(a): the digest of each of the 610 axes, and the names of the 13 production spaces, equal the record ``axis_digests_794.json``.

HOST-KEYED (the record's ``host`` key), not listed in CI (the same ruling as ``test_axis_form_bytes.py``): the record was taken on the macOS arm64 host from the PRE-BUILD variant of the unit, and the nodes of a rule enter a digest as float bytes. The
host-independent shadow (the partition of the 610 occurrences by digest) is ``test_axis_identity_parts.py``. The moves the record holds are 442 of 610 occurrences: bare energy 116, hemispheric 6, other bare 36, restricted tiers 74,
fibration 210; red at the base on all 442 and on 13 of 13 space names. Mutation: the support of a bare axis dropped (red 158 of 610).
"""

from __future__ import annotations

import json
import platform
from pathlib import Path

import pytest

from orpheus.numerics.measure import EnergyGroups, IndexSet
from tests.gates.cross_method.w1 import _n12_population as pop12

pytestmark = pytest.mark.foundation

RECORD = json.loads((Path(__file__).parent / "axis_digests_794.json").read_text())
N_MOVED = 442
HOST = RECORD["host"]


def _on_the_recording_host() -> bool:
    return {"system": platform.system(), "machine": platform.machine()} == HOST


def test_the_population_and_the_names_are_the_recorded_ones_on_every_host() -> None:
    """The keys, on every host: the 610 occurrences and the 13 space names are the record's, and a digest differs from the record on another host ONLY where a float of a rule can enter it (#550: the nodes of a
    level-symmetric rule differ between hosts); an axis on a finite support (counting set, energy groups) has integer nodes and differs nowhere."""
    axes = pop12.population_610()
    spaces = pop12.spaces13()
    assert list(axes) == list(RECORD["axes"])
    assert list(spaces) == list(RECORD["spaces"])
    if _on_the_recording_host():
        return
    differ = [k for k, a in axes.items() if a.content_digest.hex()[:16] != RECORD["axes"][k]]
    finite = [k for k in differ if isinstance(axes[k].support, (IndexSet, EnergyGroups))]
    assert not finite, f"{len(finite)} of {len(differ)} differing digests are on a finite support, where no host float enters: {finite[:3]}"


def test_the_digests_are_the_recorded_ones() -> None:
    here = {"system": platform.system(), "machine": platform.machine()}
    if here != HOST:
        pytest.skip(f"the record axis_digests_794.json is host-keyed to {HOST}; this host is {here}: the digest values read only on the host that took them (#550)")
    axes = pop12.population_610()
    problems = []
    differ = [k for k, a in axes.items() if a.content_digest.hex()[:16] != RECORD["axes"].get(k)]
    if differ:
        problems.append(f"{len(differ)} of {len(axes)} axis digests differ from the record taken on the variant (expected moves at the base {N_MOVED}): {differ[:3]}")
    names = {n: V.name for n, V in pop12.spaces13().items()}
    moved = [n for n in names if names[n] != RECORD["spaces"].get(n)]
    if moved:
        problems.append(f"{len(moved)} of {len(names)} space names differ from the record")
    if problems:
        pytest.fail("\n".join(problems))
