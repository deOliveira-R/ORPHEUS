r"""N12 (#794), levels are a function of the identity and the fold of the support: G18 (spec 7.12-c, Q15), re-posed by Q34.

``Quadrature.levels`` is derived from ``(nodes, fibration)`` (read at the quadrature rank, Q25: ``LevelStructure`` lives there, so ``Points`` carries no ``levels``) and ``Points.fold`` from the support, never stored. The record is ``levels_794.json``, the level
structure the 61 rules STORED at the base of the unit, taken on the macOS arm64 host. Each claim has its own assertion:

(a) STRUCTURE against the record, on every host, exact: the level count, the membership partition, the hemisphere signs and the order inside a level. No float is read.
(b) VALUES against production on this host, bitwise: the derived ``level_mu`` equals the ``level_mu`` the rule's builder computed (the structure the builder passed to the quadrature it built). This is the claim "derived, never stored", and it is host independent.
(c) VALUES against the record, ONLY on the host that took it (``level_mu`` bitwise; ``azimuth`` within 1e-15, which is the derivation's own difference from the producers' staggered value on three folded rules, 5.6e-17, Q29, not a host difference) (the record's ``host`` key); on another host the arm skips and names the key. There is no tolerance: ``level_mu`` of a level-symmetric rule is the root of an ill-conditioned moment-matching
    equation (``_moment_matched_mu1_sq``, #550), and it differs between hosts by up to 17418 ulp (measured on x86-64 Linux, S2 to S16: 0, 2, 40, 92, 1561, 3378, 17418, 11589), so the sentence that no host difference reaches 1e-15 was refuted.

First red at the base: ``Points`` does not exist and ``Quadrature`` has the fields ``level_structure`` and ``folded_by``. The refusal of a level-merging fold (the polar mirror) is green at the base and must stay so: the quotient's mass certificate survives the derivation.

Reds, each in process: (a) a permuted membership, (b) a perturbed derived value (``test_each_arm_has_its_red``). Mutations: ``fibration`` left out of the content (two rules differing only in it are equal while their levels differ); a derivation that groups with a tolerance (red on a rule whose levels differ by less than it).
"""

from __future__ import annotations

import dataclasses
import json
import platform
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _axis_form_population as pop

pytestmark = pytest.mark.foundation

RECORD = json.loads((Path(__file__).parent / "levels_794.json").read_text())["rules"]
N_RULES, N_LEVELLED, N_QUOTIENT = 61, 38, 14
HOST = json.loads((Path(__file__).parent / "levels_794.json").read_text())["host"]


def _key(levels: Any) -> Any:
    if levels is None:
        return None
    return (
        int(levels.n_levels), tuple(np.asarray(i).tobytes() for i in levels.level_indices), np.asarray(levels.level_mu).tobytes(),
        np.asarray(levels.hemisphere).tobytes(), np.asarray(levels.azimuth).tobytes(),
    )


def _structure_differs(levels: Any, rec: Any) -> str | None:
    """Arm (a). ``None`` when ``levels`` has the recorded structure (count, partition, order inside a level, hemisphere), else the first thing that differs. No float is read."""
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
    return None


def _values_differ_from_builder(levels: Any, built: Any) -> str | None:
    """Arm (b). ``None`` when the derived ``level_mu`` is bitwise the builder's, else ``level_mu``."""
    return None if np.array_equal(np.asarray(levels.level_mu, dtype=float), np.asarray(built.level_mu, dtype=float)) else "level_mu"


AZIMUTH_ATOL = 1e-15
"""``azimuth`` is read within this absolute tolerance, not bitwise, on the recording host: it is NOT a host difference but the derivation's own (Q29, no value reader): the producers' staggered azimuth of the three folded rules differs from the derived one by at most 5.6e-17."""


def _values_differ_from_record(levels: Any, rec: Any) -> str | None:
    """Arm (c). ``None`` when ``level_mu`` is bitwise the record's and ``azimuth`` is within ``AZIMUTH_ATOL`` of it, else the first that differs."""
    if rec is None:
        return None
    if not np.array_equal(np.asarray(levels.level_mu, dtype=float), np.asarray(rec["level_mu"], dtype=float)):
        return "level_mu"
    if not np.allclose(np.asarray(levels.azimuth, dtype=float), np.asarray(rec["azimuth"], dtype=float), rtol=0, atol=AZIMUTH_ATOL):
        return "azimuth"
    return None


def _built_with_structures(build: Any) -> tuple[Any, Any]:
    """``(quadrature, the level structure its builder handed to the one door)``: each builder poses its rule through ``Quadrature._on_fibration(measure, structure)``, so the builder's own structure is read as it is handed over."""
    from orpheus.numerics.quadrature.directional import Quadrature

    given: dict[int, Any] = {}
    original = Quadrature.__dict__["_on_fibration"]

    def spy(cls: Any, measure: Any, structure: Any = None) -> Any:
        rule = original.__func__(cls, measure, structure)
        given[id(rule)] = structure
        return rule

    setattr(Quadrature, "_on_fibration", classmethod(spy))
    try:
        q = build()
    finally:
        setattr(Quadrature, "_on_fibration", original)
    return q, given.get(id(q))


def _arm_a_problems() -> list[str]:
    return [f"{name}: {reason}" for name, build in pop._rules() if (reason := _structure_differs(build().levels, RECORD[name])) is not None]


def test_arm_a_the_structure_is_the_recorded_one_on_every_host() -> None:
    """(a) count, partition, order inside a level and hemisphere of the 61 rules equal the record (38 levelled, 23 with none), exactly."""
    wrong = _arm_a_problems()
    if wrong:
        pytest.fail(f"{len(wrong)} of {N_RULES} rules differ from the stored structure:\n" + "\n".join(wrong))


def test_arm_b_the_derived_values_are_the_builders_on_this_host() -> None:
    """(b) on every rule whose builder hands over a level structure, the derived ``level_mu`` is bitwise that structure's; the count of rules read is stated."""
    wrong: list[str] = []
    read = 0
    for name, build in pop._rules():
        q, built = _built_with_structures(build)
        if built is None or q.levels is None:
            continue
        read += 1
        if (reason := _values_differ_from_builder(q.levels, built)) is not None:
            wrong.append(f"{name}: {reason}")
    if read < N_LEVELLED - 14:
        pytest.fail(f"only {read} rules handed a structure over: the arm is vacuous (a quotient folds a rule and keeps none)")
    if wrong:
        pytest.fail(f"{len(wrong)} of {read} rules: the derived values are not the builder's:\n" + "\n".join(wrong))


def test_arm_c_the_values_are_the_recorded_ones_on_the_host_that_took_them() -> None:
    """(c) ``level_mu`` equals the record bitwise and ``azimuth`` within ``AZIMUTH_ATOL``, only on the record's host (#550: no other host reproduces ``level_mu`` of a level-symmetric rule)."""
    here = {"system": platform.system(), "machine": platform.machine()}
    if here != HOST:
        pytest.skip(f"the record levels_794.json is host-keyed to {HOST}; this host is {here}: arm (c) reads only on the host that took it (#550)")
    wrong = [f"{name}: {reason}" for name, build in pop._rules() if (reason := _values_differ_from_record(build().levels, RECORD[name])) is not None]
    if wrong:
        pytest.fail(f"{len(wrong)} of {N_RULES} rules differ from the record:\n" + "\n".join(wrong))


def test_each_arm_has_its_red() -> None:
    """In process: (a) a permuted membership is read by arm (a), (b) a perturbed derived value by arm (b), (c) a one-ulp value by arm (c); each premise leg shows the mutant differs from the clean one, and the clean one is accepted."""
    import dataclasses as dc

    from orpheus.numerics.quadrature.directional import Quadrature

    q = Quadrature.product(4, 8)
    ls = q.levels
    rec = RECORD["product(4,8)"]
    assert _structure_differs(ls, rec) is None
    members = [np.asarray(x).copy() for x in ls.level_indices]
    members[0][[0, 1]] = members[0][[1, 0]]
    permuted = dc.replace(ls, level_indices=type(ls.level_indices)(members))
    assert _structure_differs(permuted, rec) == "level_indices"
    _, built = _built_with_structures(lambda: Quadrature.product(4, 8))
    assert built is not None and _values_differ_from_builder(ls, built) is None
    bumped = np.asarray(ls.level_mu, dtype=float).copy()
    bumped[1] = np.nextafter(bumped[1], np.inf)
    perturbed = dc.replace(ls, level_mu=bumped)
    assert not np.array_equal(perturbed.level_mu, ls.level_mu)
    assert _values_differ_from_builder(perturbed, built) == "level_mu"
    assert _values_differ_from_record(perturbed, {"level_mu": list(ls.level_mu), "azimuth": list(ls.azimuth)}) == "level_mu"
    assert _values_differ_from_record(ls, {"level_mu": list(ls.level_mu), "azimuth": list(ls.azimuth)}) is None


def test_levels_and_fold_are_functions_of_the_identity() -> None:
    """G18. On the 61 rules: ``Quadrature.levels`` is derived on the 38 levelled rules and is ``None`` on the 23 others (its values and structure against the record and the builders are the arms above); two quadratures equal in identity have equal ``levels`` (61 x 61 pairs of two builds, none equal with different levels), and ``levels`` equals ``LevelStructure.derive(nodes, fibration)`` on the fields production reads; ``Points.fold is support.by`` for every rule with a ``Quotient`` support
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
        problems.append(f"{len(wrong)} of {len(rules)} rules: {wrong}")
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
    r"""The producers' spelling (``Quadrature._on_fibration(measure, structure)``) refuses a level structure that is not the one the nodes have.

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
    Quadrature._on_fibration(q, ls)
    Quadrature._on_fibration(q, dataclasses.replace(ls, azimuth=np.asarray(ls.azimuth) + 1e-9))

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
            Quadrature._on_fibration(q, candidate)
