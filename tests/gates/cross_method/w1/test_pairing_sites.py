r"""G09f (rows 21 to 23, 25 and 26 of 7.10, amendment 1): the four production sites, the tagged estimator sums, HP6's value, HP3's n2n term and HP10's reading (N09 spec 6.10, ON09-U1).

Row 21: each of the four sites is ``covector.evaluate(...)`` and none constructs a ``DualPairing``. By qualname: ``SNSolver.compute_production_rate`` (HP3) and ``SNSolver.compute_keff`` (HP4) hold exactly one
``.integral.evaluate`` call, ``Solution.read`` (HP6) and ``HomogeneousResult.read`` (HP10) exactly one other ``.evaluate`` call, and 0 ``DualPairing`` calls. THE OPERAND'S TYPING IS NOT ASSERTED at HP3 and HP4: there the
operand is a bare array in the solver (an ``np.zeros`` filled in place) and is minted a member at the site from the same space as the covector, so the check ``evaluate`` makes is the shape and
nothing more; typing it waits for a unit that may move values (#793: the pullback spelling moves the value by one unit in the last place, on 1 of the 7 SN cases measured). HP10's typing is asserted by rows 3 and 4 of ``test_operands_are_members.py`` and by the mutant of
``test_row21_the_re_mint_at_hp10_reddens_the_argument_row``: the site hands ``evaluate`` the stored state unchanged, through the pullback of the weight covector. At HP6 the operand IS born typed (``self.scalar_flux`` is a ``ScalarFlux`` of the bulk space), and the site hands it to ``evaluate`` unchanged: the argument of the
one call is the attribute ``self.scalar_flux`` (by ``ast``), and a behavioural row (``test_row21_hp6_refuses_a_flux_of_another_space_of_the_same_shape``) hands ``read`` a flux of another space of the same shape and requires the refusal
(the re-mint ``phi.member(np.asarray(self.scalar_flux.values))`` would accept it). A separate count asserts that ``DualPairing`` is constructed in ``orpheus/`` outside ``pairing.py`` exactly twice, both in ``transport/four_spaces.py``
(a construction is a call whose name, or whose attribute, or whose ``import ... as`` alias, is ``DualPairing``): ON09-U1 rules that ``DualPairing`` is constructed in production only where a form leg exists, because the type admits an empty ``on``,
which is the spelling ON09-U1 rejects at the sites and which only this count enforces. Mutations of a copy of the source (each anchor asserted to occur once) redden one site each.
Row 22: HP1 (``posing._pair``) and HP2 (``KEigenvalue.compute_production_rate``) each carry one ``ELEGANCE-DEBT[pairing-chart]`` tag with the issue ``#751`` and their docstrings say the truth (no ``when the operator's action absorbs the
measure``, no ``canonical convention``, and ``COORDINATE sum`` in HP2's), and so do the neighbouring docstrings (``compute_keff``, the posing module's, ``SpectralMap``'s), asserted on ``" ".join(doc.split())`` because the phrases wrap across source
lines. Row 23: HP6, ``Solution.read`` of a flux integral on the ``_aba`` fixture, is within ``rtol = 4 * eps`` of today's ``np.tensordot`` on 18 weights (the two sides are different reductions, ``tensordot`` through BLAS against the
covector's ``float(np.sum(...))``: a tolerance and not the bytes; on a host other than the macOS Accelerate one the 4-eps bound is read for the first time by CI). Row 25: HP3 has a value witness: on the n2n fixture of the keff gate,
``compute_production_rate(phi)`` minus its value with the n2n term removed equals the hand emission ``2 * sum_c V_c (S01 phi_0c + S10 phi_1c)`` (the production rate is the renormalisation anchor, so every k-valued gate is blind to it by scale
invariance). Row 26: HP10 reads ``np.dot(weights, flux)`` bytewise on the 2-group mixtures and within ``4 * eps`` at 4 groups (reading of this row's own draws, seed 8, one mixture per library with 10 weights each: 10 of 10 bytewise at 2 groups, 9 of 10 at 4 groups, worst 2.0e-16; the reviewer's draws read 17 of 20 and 2.1e-16).

Reading at the base tip ``e03c2a741``: row 21 red, ``(True, False)`` at each site (0 evaluate calls) and 0 of 2 constructions; row 22 red, 0 and 0 tags with the old phrases; row 23 holds (production IS today's ``tensordot``).
Exact on any host except rows 23 and 26's tolerance legs off the macOS host (not run in CI before this unit).
"""

from __future__ import annotations

import ast
import io
import tokenize
from typing import Callable

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _pairing_real as real

pytestmark = pytest.mark.foundation

TAG = "ELEGANCE-DEBT[pairing-chart]"
SITES = (
    ("HP3", "orpheus/sn/solver.py", "SNSolver.compute_production_rate", ".integral.evaluate"),
    ("HP4", "orpheus/sn/solver.py", "SNSolver.compute_keff", ".integral.evaluate"),
    ("HP6", "orpheus/sn/solution.py", "Solution.read", ".evaluate"),
    ("HP10", "orpheus/homogeneous/solver.py", "HomogeneousResult.read", ".evaluate"),
)
Reader = Callable[[str], str]


def _read(rel: str) -> str:
    return (real.ROOT / rel).read_text()


def _function(src: str, qual: str) -> ast.AST:
    nodes = ast.parse(src).body
    node: ast.AST | None = None
    for part in qual.split("."):
        node = next(x for x in nodes if getattr(x, "name", None) == part)
        nodes = getattr(node, "body", [])
    assert node is not None
    return node


def site_row(read: Reader) -> dict[str, tuple[bool, bool]]:
    """Per site: (no DualPairing call, exactly one evaluate call of the site's kind). The operand's typing is not asserted here (see the module docstring)."""
    out = {}
    for site, rel, qual, tail in SITES:
        calls = [c for c in ast.walk(_function(read(rel), qual)) if isinstance(c, ast.Call)]
        names = [ast.unparse(c.func) for c in calls]
        ev = [c for c in calls if ast.unparse(c.func).endswith(tail) and (tail != ".evaluate" or not ast.unparse(c.func).endswith(".integral.evaluate"))]
        out[site] = (not any(n.split(".")[-1] == "DualPairing" for n in names), len(ev) == 1)
    return out


def evaluate_argument(read: Reader, rel: str, qual: str) -> str:
    """The unparsed argument of the one ``.evaluate`` call of the function ``qual`` of the file ``rel``."""
    calls = [c for c in ast.walk(_function(read(rel), qual)) if isinstance(c, ast.Call) and ast.unparse(c.func).endswith(".evaluate")]
    return ast.unparse(calls[0].args[0]) if len(calls) == 1 and len(calls[0].args) == 1 else f"{len(calls)} calls"


def hp6_argument(read: Reader) -> str:
    """The unparsed argument of the one ``.evaluate`` call of ``Solution.read``."""
    return evaluate_argument(read, "orpheus/sn/solution.py", "Solution.read")


def hp10_argument(read: Reader) -> str:
    """The unparsed argument of the one ``.evaluate`` call of ``HomogeneousResult.read``."""
    return evaluate_argument(read, "orpheus/homogeneous/solver.py", "HomogeneousResult.read")


def constructions(read_root: Callable[[], dict[str, str]]) -> list[str]:
    """The files of ``orpheus/`` (outside ``numerics/pairing.py``) holding a call ``DualPairing(...)``, one entry per call."""
    hits = []
    for rel, src in read_root().items():
        if rel.endswith("numerics/pairing.py"):
            continue
        tree = ast.parse(src)
        names = {"DualPairing"} | {a.asname for n in ast.walk(tree) if isinstance(n, (ast.Import, ast.ImportFrom)) for a in n.names if a.name.split(".")[-1] == "DualPairing" and a.asname}
        hits += [rel for n in ast.walk(tree) if isinstance(n, ast.Call) and ast.unparse(n.func).split(".")[-1] in names]
    return hits


def _orpheus_sources() -> dict[str, str]:
    return {str(p.relative_to(real.ROOT)): p.read_text() for p in (real.ROOT / "orpheus").rglob("*.py")}


def test_row21_the_four_sites_are_one_evaluate_and_build_no_pairing() -> None:
    row = site_row(_read)
    assert row == {s: (True, True) for s, *_ in SITES}, f"(no DualPairing, one evaluate) per site: {row}"


def test_row21_hp6_evaluates_the_typed_flux_it_holds() -> None:
    assert hp6_argument(_read) == "self.scalar_flux", "HP6 hands evaluate the stored typed flux, not a re-minted member"


@pytest.mark.verifies("spaces-pairing-sites-contraction")
def test_row21_hp6_refuses_a_flux_of_another_space_of_the_same_shape() -> None:
    import copy

    from orpheus.transport.fields.scalar_flux import ScalarFlux
    from tests.gates.sn import test_solution_read as T

    sol, _ = T._aba()
    phi = sol.problem.bulk_space
    alien = phi.riesz(on=phi.formed_labels)
    assert alien != phi and alien.shape == phi.shape, "the control space must differ from the bulk space and share its shape"
    bad = copy.copy(sol)
    bad.__dict__["scalar_flux"] = ScalarFlux(values=np.asarray(sol.scalar_flux.values), space=alien)
    with pytest.raises(ValueError, match="is not a member of"):
        bad.read(T._group_total(0))


def test_row21_dual_pairing_is_constructed_in_production_only_in_the_two_four_spaces_verbs() -> None:
    hits = constructions(_orpheus_sources)
    assert hits == ["orpheus/transport/four_spaces.py"] * 2, (
        "ON09-U1: DualPairing is constructed in production only where a form leg exists, the two FourSpaces verbs; "
        f"the type admits an empty on, which is the spelling ON09-U1 rejects at the sites: found {hits}"
    )


def test_row21_the_scan_finds_a_planted_construction() -> None:
    planted = {**_orpheus_sources(), "orpheus/x.py": "def f(s):\n    return DualPairing(s, frozenset())\n"}
    assert constructions(lambda: planted).count("orpheus/x.py") == 1
    aliased = {**_orpheus_sources(), "orpheus/z.py": "from orpheus.numerics.pairing import DualPairing as P\n\ndef f(s):\n    return P(s, frozenset())\n"}
    assert constructions(lambda: aliased).count("orpheus/z.py") == 1, "a construction through an import alias is a construction"
    spelled = {**_orpheus_sources(), "orpheus/y.py": "def f(s):\n    return pairing.DualPairing(s, frozenset())\n"}
    assert constructions(lambda: spelled).count("orpheus/y.py") == 1, "a construction through the module attribute is a construction"


MUTATIONS = {
    "construct a DualPairing at HP6": ("HP6", "orpheus/sn/solution.py", "phi.dual().member(integrals).evaluate(self.scalar_flux)", "DualPairing(phi.dual(), frozenset())(phi.dual().member(integrals), self.scalar_flux)"),
    # no mutation of the operand at HP3 or HP4: their operand is a bare accumulator whose typing waits (module docstring), so no row asserts it and no mutant reddens one; HP10's operand mutant reads its argument, below.
    "hand sum back at HP3": ("HP3", "orpheus/sn/solver.py", "energy.integral.evaluate(energy.member(n2n_rate))", "n2n_rate.sum()"),
    "a second evaluate at HP4": ("HP4", "orpheus/sn/solver.py", "energy.integral.evaluate(energy.member(emission_n2n))", "energy.integral.evaluate(energy.member(emission_n2n)) + energy.integral.evaluate(energy.member(emission_n2n))"),
}


@pytest.mark.parametrize("name", list(MUTATIONS))
def test_row21_each_mutation_reddens_its_site_only(name: str) -> None:
    site, rel, old, new = MUTATIONS[name]
    src = _read(rel)
    assert src.count(old) == 1, f"the anchor of {name!r} occurs {src.count(old)} times in {rel}"
    row = site_row(lambda r: src.replace(old, new, 1) if r == rel else _read(r))
    red = sorted(s for s, v in row.items() if not all(v))
    assert red == [site], f"{name}: sites read red {red}, expected {[site]}"


def test_row21_the_re_mint_at_hp6_reddens_the_argument_row() -> None:
    rel = "orpheus/sn/solution.py"
    src = _read(rel)
    old = "evaluate(self.scalar_flux)"
    assert src.count(old) == 1, f"the anchor occurs {src.count(old)} times"
    mutated = src.replace(old, "evaluate(phi.member(np.asarray(self.scalar_flux.values)))", 1)
    assert hp6_argument(lambda r: mutated if r == rel else _read(r)) != "self.scalar_flux"


def test_row21_the_re_mint_at_hp10_reddens_the_argument_row() -> None:
    rel = "orpheus/homogeneous/solver.py"
    src = _read(rel)
    old = "evaluate(self.outcome.state)"
    assert src.count(old) == 1, f"the anchor occurs {src.count(old)} times"
    assert hp10_argument(_read) == "self.outcome.state", "HP10 hands evaluate the stored state, not a re-minted member"
    mutated = src.replace(old, "evaluate(pose.sub('energy').member(self.flux))", 1)
    assert hp10_argument(lambda r: mutated if r == rel else _read(r)) != "self.outcome.state"


def _node_tags(src: str, qual: str) -> int:
    node = _function(src, qual)
    lo, hi = node.lineno - 3, node.end_lineno  # type: ignore[attr-defined]
    return sum(1 for t in tokenize.generate_tokens(io.StringIO(src).readline) if t.type == tokenize.COMMENT and lo <= t.start[0] <= hi and TAG in t.string)


def _doc(src: str, qual: str) -> str:
    return " ".join((ast.get_docstring(_function(src, qual)) or "").split())  # type: ignore[arg-type]


def test_row22_hp1_and_hp2_each_carry_one_tag() -> None:
    assert _node_tags(_read("orpheus/numerics/posing.py"), "_pair") == 1, "HP1 (posing._pair) carries one pairing-chart tag"
    assert _node_tags(_read("orpheus/numerics/iteration.py"), "KEigenvalue.compute_production_rate") == 1, "HP2 carries one pairing-chart tag"


def _tag_lines(src: str) -> list[str]:
    return [ln for ln in src.splitlines() if "ELEGANCE-DEBT[pairing-chart]" in ln]


def test_row22_every_token_carries_issue_751() -> None:
    """The ledger gate (``test_elegance_debt_is_tagged.py``) reads every ``ELEGANCE-DEBT[<word>]`` token for its issue and its retiring change; this row pins WHICH issue: #751 tracks exactly these estimator sums."""
    lines = _tag_lines(_read("orpheus/numerics/posing.py")) + _tag_lines(_read("orpheus/numerics/iteration.py"))
    assert len(lines) == 6 and all("#751" in ln for ln in lines), f"{len(lines)} token lines, without #751: {[ln.strip()[:60] for ln in lines if '#751' not in ln]}"


def test_row22_the_neighbouring_docstrings_tell_the_truth() -> None:
    keff = _doc(_read("orpheus/numerics/iteration.py"), "KEigenvalue.compute_keff")
    assert "term-for-term" not in keff and "absorbed into the operators' action" not in keff, "compute_keff's docstring still says the retired claim"
    posing = " ".join(_read("orpheus/numerics/posing.py").split())
    assert "The pairing is the explicit weight's" not in posing, "the posing module docstring still names the coordinate sum a pairing"
    assert "the two pairings :math:`a = \\langle w" not in posing and "two pairings :math:`a" not in posing, "SpectralMap's docstring still names the two sums pairings"


def test_row22_the_docstrings_tell_the_truth() -> None:
    hp2 = _doc(_read("orpheus/numerics/iteration.py"), "KEigenvalue.compute_production_rate")
    for old in ("when the operator's action absorbs the measure", "canonical convention"):
        assert old not in hp2, f"HP2's docstring still says {old!r}"
    assert "COORDINATE sum" in hp2
    assert "explicit-weight pairing" not in _doc(_read("orpheus/numerics/posing.py"), "_pair"), "HP1's docstring still calls a coordinate sum a pairing"


def test_row22_the_tag_predicate_finds_a_planted_tag() -> None:
    planted = "def f(x):\n    # " + TAG + " W5: a coordinate sum\n    return x\n"
    assert _node_tags(planted, "f") == 1 and _node_tags(planted.replace(TAG, "OTHER"), "f") == 0


EPS = float(np.finfo(float).eps)


@pytest.mark.verifies("spaces-pairing-sites-contraction")
def test_row23_hp6_is_within_four_eps_of_tensordot() -> None:
    from tests.gates.sn import test_solution_read as T

    sol, _ = T._aba()
    flux = np.asarray(sol.scalar_flux.values)
    weights = [T._group_total(g) for g in range(2)] + [T._cell_indicator(i, g) for i in range(8) for g in range(2)]
    # The cell integrals of the 18 weights by hand, in their order: the declared cells' volumes where the weight is 1 (group g: every cell of g; indicator (i, g): cell i of g).
    hand = []
    for g in range(2):
        ints = np.zeros_like(flux)
        ints[g] = T._VOLUMES
        hand.append(ints)
    for i in range(8):
        for g in range(2):
            ints = np.zeros_like(flux)
            ints[g, i] = T._VOLUMES[i]
            hand.append(ints)
    worst, bad = 0.0, []
    for w, ints in zip(weights, hand, strict=True):
        today = float(np.tensordot(ints, flux, axes=ints.ndim))
        rel = abs(sol.read(w).value - today) / max(abs(today), 1e-300)
        worst = max(worst, rel)
        if rel > 4 * EPS:
            bad.append(rel)
    assert len(weights) == 18, f"the fixture has {len(weights)} weights, expected 18"
    assert not bad, f"{len(bad)} of 18 weights differ from tensordot by more than 4 eps: worst {worst:.3e}"


@pytest.mark.verifies("spaces-pairing-sites-contraction")
def test_row25_hp3_adds_the_hand_emission() -> None:
    """``compute_production_rate(phi) - (the same with the n2n term removed)`` is the hand emission ``2 * sum_c V_c (S[0,1] phi_0c + S[1,0] phi_1c)``, the kernel being ``S = [[0, 0.03], [0.01, 0]]`` indexed (from, to) of the
    keff gate's fixture. Dropping the term, doubling it, or swapping (from, to) moves the difference by far more than the tolerance."""
    from orpheus.transport.material_field import TransferMaterialField
    from tests.gates.sn.eigenvalue import test_keff_estimator_gate as K

    solver, _, phi = K._solve({0: K._mixture_with_n2n()}, K._mesh([(0, 8.0, 40)], K._REFLECTIVE, K.CoordSystem.CARTESIAN))
    full = solver.compute_production_rate(phi)
    keep = TransferMaterialField.add_to_group_rate
    try:
        TransferMaterialField.add_to_group_rate = lambda self, rate, flux, volume: None  # type: ignore[method-assign]
        without = solver.compute_production_rate(phi)
    finally:
        TransferMaterialField.add_to_group_rate = keep  # type: ignore[method-assign]
    vol = np.asarray(solver.volume, float)
    flux = np.asarray(phi, float).reshape(2, -1)
    hand = 2.0 * float(np.sum(vol * (0.03 * flux[0] + 0.01 * flux[1])))
    assert hand > 0.0 and abs((full - without) - hand) <= 1e-12 * hand, f"the n2n term of HP3 is {full - without!r}; the hand emission is {hand!r}"


@pytest.mark.verifies("spaces-pairing-sites-contraction")
def test_row26_hp10_reads_np_dot_within_four_eps_on_two_and_four_groups() -> None:
    """The population is NAMED: of the four library mixtures A to D, mixture A solves at 2 and at 4 groups and mixtures B, C and D refuse with ``ScaleGauge`` at both (read at the verification), so each group count is
    10 weight draws on mixture A alone (seed 8, weights uniform on [0.1, 2)); the row asserts which mixtures answer and which refuse, and a mixture that moves between the two reddens it. Reading at the amendment: the reading equals
    ``np.dot(weights, flux)`` bytewise on 10 of 10 draws at 2 groups on the macOS host and on 9 of 10 on the Linux runner of CI (run 48100905893, 2026-12-08: the order of a two-term sum against ``np.dot`` is the platform's, not a
    contract); at 4 groups 9 of 10 are bytewise on macOS and the worst is 2.0e-16 relative (the reviewer's draws: 17 of 20, 2.1e-16). So the assertion at both group counts is the ``4 * eps`` tolerance, and the bytewise counts are
    readings, not pins."""
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.homogeneous.solver import solve_homogeneous_infinite
    from orpheus.numerics.mesh_free_function import Symbolic, values_without_position
    from orpheus.numerics.observable import FluxIntegral

    g = np.random.default_rng(8)
    exact = {"2g": [0, 0], "4g": [0, 0]}
    worst = {"2g": 0.0, "4g": 0.0}
    answered: dict[str, list[str]] = {"2g": [], "4g": []}
    refused: dict[str, list[str]] = {"2g": [], "4g": []}
    for key in ("2g", "4g"):
        for mat in "ABCD":
            try:
                res = solve_homogeneous_infinite(get_mixture(mat, key))
            except ValueError as err:
                assert str(err).startswith("ScaleGauge"), f"mixture {mat} at {key} refused with something other than ScaleGauge: {err}"
                refused[key].append(mat)
                continue
            answered[key].append(mat)
            ng = res.flux.shape[0]
            for _ in range(10):
                w = FluxIntegral(Symbolic.of(*[float(a) for a in g.uniform(0.1, 2.0, ng)]))
                ws = np.array([float(x) for x in values_without_position(w.weight, ng)])
                old = float(np.dot(ws, res.flux))
                new = res.read(w).value
                exact[key][0] += old == new
                exact[key][1] += 1
                worst[key] = max(worst[key], abs(old - new) / abs(old))
    assert answered == {"2g": ["A"], "4g": ["A"]} and refused == {"2g": ["B", "C", "D"], "4g": ["B", "C", "D"]}, f"answered {answered}, refused {refused}"
    assert exact["2g"][1] == 10 and exact["4g"][1] == 10, f"draws: {exact}"
    assert worst["2g"] <= 4 * EPS, f"2 groups: worst relative {worst['2g']:.3e} against {4 * EPS:.3e}"
    assert worst["4g"] <= 4 * EPS, f"4 groups: worst relative {worst['4g']:.3e} against {4 * EPS:.3e}"
