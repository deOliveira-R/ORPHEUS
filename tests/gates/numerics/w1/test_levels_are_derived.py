r"""N12 (#794), levels are a function of the identity and the fold of the support: G18 (spec 7.12-c, Q15).

``Quadrature.levels`` is derived from ``(nodes, fibration)`` (read at the quadrature rank, Q25: ``LevelStructure`` lives there, so ``Points`` carries no ``levels``) and ``Points.fold`` from the support, never stored. The reference is ``levels_794.json``, the level structure the 61 rules STORED at the base of the unit (integers exact, the floats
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
    """G18. On the 61 rules: ``Quadrature.levels`` equals the structure the base stored (``n_levels``, ``level_indices``, ``hemisphere`` exactly; ``level_mu`` and ``azimuth`` within 1e-15) on the 38 levelled rules and is ``None`` on the 23
    others; two quadratures equal in identity have equal ``levels`` (61 x 61 pairs of two builds, none equal with different levels), and ``levels`` equals ``LevelStructure.derive(nodes, fibration)`` on the fields production reads; ``Points.fold is support.by`` for every rule with a ``Quotient`` support
    (14) and ``None`` for the others; ``Points`` has no ``levels`` attribute and no ``levels`` or ``fold`` FIELD, and ``Quadrature.levels`` is no field; a level-merging fold (the polar mirror) is refused by the quotient's certificate."""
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
    keyed: list[tuple[Any, Any]] = []
    keyed_second: list[tuple[Any, Any]] = []
    wrong: list[str] = []
    levelled = quotient = fold_wrong = 0
    for name, build in rules:
        q, q2 = build(), build()
        points, points2 = q.index_set, q2.index_set
        levels = q.levels
        reason = _matches(levels, RECORD[name])
        if reason is not None:
            wrong.append(f"{name}: {reason}")
        levelled += levels is not None
        if levels is not None:
            from orpheus.numerics.quadrature.rules_sphere import LevelStructure

            not_derived = levels.differences(LevelStructure.derive(q.nodes, points.fibration))
            if not_derived:
                wrong.append(f"{name}: levels differ from derive(nodes, fibration) in {not_derived}")
        keyed.append((q, _key(levels)))
        keyed_second.append((q2, _key(q2.levels)))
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
    for quad_a, key_a in keyed:
        for quad_b, key_b in keyed_second:
            if quad_a == quad_b:
                equal_pairs += 1
                contradictions += key_a != key_b
    if equal_pairs < N_RULES:
        problems.append(f"{equal_pairs} equal pairs among the 61 x 61 of two builds, expected at least {N_RULES} (the control is vacuous)")
    if contradictions:
        problems.append(f"{contradictions} pairs equal in identity have different levels")
    field_names = {f.name for f in dataclasses.fields(Points)}
    if {"levels", "fold"} & field_names:
        problems.append(f"Points has the fields {sorted({'levels', 'fold'} & field_names)}")
    if hasattr(Points, "levels"):
        problems.append("Points has a levels attribute: the derivation is read at the quadrature rank")
    if "levels" in {f.name for f in dataclasses.fields(Quadrature)}:
        problems.append("Quadrature stores a levels field: the structure is derived, never stored")
    if problems:
        pytest.fail("\n".join(problems))


def test_a_level_order_that_is_not_derived_is_refused() -> None:
    r"""The transitional spelling ``Quadrature(measure=, level_structure=)`` refuses a level structure that is not the one the nodes have.

    A level order is DERIVED from the nodes, not a second input; single-sourcing it made this guard load-bearing, and it is the one
    witness of the refusal. Control (accepted): the derived structure itself, and the same structure with ``azimuth`` moved by 1e-9
    (``azimuth`` is outside the comparison, Q29: no value reader exists, and the producers' staggered structure differs from the
    derivation there by at most 5.6e-17; adding it to the comparison turns this control red on purpose). Refused, one arm per field the
    comparison reads, each with a premise leg that the arm DIFFERS from the derived structure in the stated field (else the arm is
    vacuous): ``lexsort_ties`` (the other tie-break: eta then xi), ``azimuthal`` (the omega order), ``rolled`` (the level list rolled by
    one), ``level_mu_1ulp`` (one entry one ULP up), ``hemisphere_flip`` (one sign). Not reached by this row, said plainly: ``n_levels``
    (no arm's verdict depends on it) and ``polar_invariant`` (refused earlier, by the fibration check, with another message).

    Shelf life: pins the TRANSITIONAL spelling and retires with it in C5, where the row that the parameter is gone replaces it.
    Mutations (read in process, one field dropped from ``LevelStructure.differences`` at a time): without ``level_indices`` the first
    three arms are accepted; without ``level_mu`` the fourth; without ``hemisphere`` the fifth; ``differences -> ()`` accepts all five.
    """
    from orpheus.numerics.quadrature.directional import Quadrature

    q = Quadrature.product(4, 8)
    ls = q.levels
    assert ls is not None
    nodes = np.asarray(q.nodes)
    levels = [np.asarray(level) for level in ls.level_indices]

    def with_indices(per_level: list[np.ndarray]) -> Any:
        return dataclasses.replace(ls, level_indices=type(ls.level_indices)(per_level))

    flipped = np.asarray(ls.hemisphere).copy()
    flipped[0] = -flipped[0]
    level_mu = np.asarray(ls.level_mu, dtype=float).copy()
    level_mu[1] = np.nextafter(level_mu[1], np.inf)
    arms: dict[str, tuple[Any, str]] = {
        "lexsort_ties": (with_indices([lv[np.lexsort((nodes[lv, 1], nodes[lv, 0]))] for lv in levels]), "level_indices"),
        "azimuthal": (
            with_indices([lv[np.argsort(np.mod(np.arctan2(nodes[lv, 1], nodes[lv, 0]), 2.0 * np.pi), kind="stable")] for lv in levels]),
            "level_indices",
        ),
        "rolled": (with_indices(levels[-1:] + levels[:-1]), "level_indices"),
        "level_mu_1ulp": (dataclasses.replace(ls, level_mu=level_mu), "level_mu"),
        "hemisphere_flip": (dataclasses.replace(ls, hemisphere=flipped), "hemisphere"),
    }

    # the controls: accepted
    Quadrature(measure=q, level_structure=ls)
    Quadrature(measure=q, level_structure=dataclasses.replace(ls, azimuth=np.asarray(ls.azimuth) + 1e-9))

    def differs_in(candidate: Any) -> tuple[str, ...]:
        """The premise leg, read straight off the arrays (not through ``differences``, which is the guard under test)."""
        same_indices = all(np.array_equal(a, b) for a, b in zip(candidate.level_indices, ls.level_indices))
        return tuple(
            field for field, same in (
                ("level_indices", same_indices),
                ("level_mu", np.array_equal(candidate.level_mu, ls.level_mu)),
                ("hemisphere", np.array_equal(candidate.hemisphere, ls.hemisphere)),
            ) if not same
        )

    for name, (candidate, field) in arms.items():
        assert differs_in(candidate) == (field,), f"{name}: the arm does not differ from the derived structure in {field} alone"
        with pytest.raises(ValueError, match="not the one the nodes have"):
            Quadrature(measure=q, level_structure=candidate)
