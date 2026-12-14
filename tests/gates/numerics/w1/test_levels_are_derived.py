r"""N12 (#794), levels are a function of the identity and the fold of the support: G18 (spec 7.12-c, Q15).

``Points.levels`` is derived from ``(nodes, fibration)`` and ``Points.fold`` from the support, never stored. The reference is ``levels_794.json``, the level structure the 61 rules STORED at the base of the unit (integers exact, the floats
``level_mu`` and ``azimuth`` within an absolute 1e-15, which no host difference reaches: the values are the correctly rounded Gauss nodes and ``arctan2`` of table nodes), so the derivation is held to the generator's own structure and
not to a second spelling of itself.

First red at the base: ``Points`` does not exist and ``Quadrature`` has the fields ``level_structure`` and ``folded_by``. The refusal of a level-merging fold (the polar mirror) is green at the base and must stay so: the quotient's
mass certificate survives the derivation.

Mutations: ``fibration`` left out of the content (two rules differing only in it are equal while their levels differ); a derivation that groups with a tolerance (red on a rule whose levels differ by less than it).
"""

from __future__ import annotations

import dataclasses
import json
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _axis_form_population as pop

pytestmark = pytest.mark.foundation

RECORD = json.loads((Path(__file__).parent / "levels_794.json").read_text())["rules"]
N_RULES, N_LEVELLED, N_QUOTIENT = 61, 38, 14
ATOL = 1e-15


def _key(levels: Any) -> Any:
    if levels is None:
        return None
    return (
        int(levels.n_levels), tuple(np.asarray(i).tobytes() for i in levels.level_indices), np.asarray(levels.level_mu).tobytes(),
        np.asarray(levels.hemisphere).tobytes(), np.asarray(levels.azimuth).tobytes(),
    )


def _matches(levels: Any, rec: Any) -> str | None:
    """``None`` when ``levels`` is the recorded structure, else the first thing that differs."""
    if rec is None:
        return None if levels is None else "carries a structure where the base stored none"
    if levels is None:
        return "carries none where the base stored one"
    if int(levels.n_levels) != rec["n_levels"]:
        return "n_levels"
    if [[int(i) for i in x] for x in levels.level_indices] != rec["level_indices"]:
        return "level_indices"
    if [int(x) for x in np.asarray(levels.hemisphere)] != rec["hemisphere"]:
        return "hemisphere"
    if not np.allclose(np.asarray(levels.level_mu, dtype=float), rec["level_mu"], rtol=0, atol=ATOL):
        return "level_mu"
    if not np.allclose(np.asarray(levels.azimuth, dtype=float), rec["azimuth"], rtol=0, atol=ATOL):
        return "azimuth"
    return None


def test_levels_and_fold_are_functions_of_the_identity() -> None:
    """G18. On the 61 rules: ``Points.levels`` equals the structure the base stored (``n_levels``, ``level_indices``, ``hemisphere`` exactly; ``level_mu`` and ``azimuth`` within 1e-15) on the 38 levelled rules and is ``None`` on the 23
    others; two ``Points`` equal in content (the eight parts and the fibration) have equal ``levels`` (61 x 61 pairs of two builds, none equal with different levels); ``Points.fold is support.by`` for every rule with a ``Quotient`` support
    (14) and ``None`` for the others; ``Points`` has no ``levels`` or ``fold`` FIELD; a level-merging fold (the polar mirror) is refused by the quotient's certificate."""
    from orpheus.geometry.manifold import Quotient
    from orpheus.geometry.symmetry import SubgroupOfO3
    from orpheus.numerics.quadrature.directional import Quadrature

    # the quotient's certificate (green at the base and after the unit)
    with pytest.raises(ValueError, match="does not act on the fiber"):
        Quadrature.product(4, 8).quotient(SubgroupOfO3.Mirror("z"))
    problems: list[str] = []
    try:
        from orpheus.numerics.measure import Points
    except ImportError as error:
        stored = sorted({"level_structure", "folded_by"} & {f.name for f in dataclasses.fields(Quadrature)})
        pytest.fail(f"Points does not exist ({error}); Quadrature stores the fields {stored}")
    rules = [(name, build) for name, build in pop._rules()]
    if len(rules) != N_RULES:
        problems.append(f"the population holds {len(rules)} rules, expected {N_RULES}")
    keyed: list[tuple[bytes, Any]] = []
    keyed_second: list[tuple[bytes, Any]] = []
    wrong: list[str] = []
    levelled = quotient = fold_wrong = 0
    for name, build in rules:
        q, q2 = build(), build()
        points, points2 = q.index_set, q2.index_set
        reason = _matches(points.levels, RECORD[name])
        if reason is not None:
            wrong.append(f"{name}: {reason}")
        levelled += points.levels is not None
        keyed.append((points.content_digest, _key(points.levels)))
        keyed_second.append((points2.content_digest, _key(points2.levels)))
        support = points.support
        if isinstance(support, Quotient):
            quotient += 1
            fold_wrong += points.fold is not support.by
        else:
            fold_wrong += points.fold is not None
    if wrong:
        problems.append(f"{len(wrong)} of {len(rules)} rules differ from the stored structure: {wrong[:3]}")
    if levelled != N_LEVELLED:
        problems.append(f"{levelled} rules derive a structure, expected {N_LEVELLED}")
    if quotient != N_QUOTIENT:
        problems.append(f"{quotient} rules have a Quotient support, expected {N_QUOTIENT}")
    if fold_wrong:
        problems.append(f"{fold_wrong} of {len(rules)} rules: fold is not the support's own group (or None)")
    equal_pairs = contradictions = 0
    for digest_a, key_a in keyed:
        for digest_b, key_b in keyed_second:
            if digest_a == digest_b:
                equal_pairs += 1
                contradictions += key_a != key_b
    if equal_pairs < N_RULES:
        problems.append(f"{equal_pairs} equal pairs among the 61 x 61 of two builds, expected at least {N_RULES} (the control is vacuous)")
    if contradictions:
        problems.append(f"{contradictions} pairs equal in content have different levels")
    field_names = {f.name for f in dataclasses.fields(Points)}
    if {"levels", "fold"} & field_names:
        problems.append(f"Points has the fields {sorted({'levels', 'fold'} & field_names)}")
    if problems:
        pytest.fail("\n".join(problems))
