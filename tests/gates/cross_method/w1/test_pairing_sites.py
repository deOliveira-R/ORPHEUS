r"""G09f (rows 21, 22 and 23 of 7.10): the four production sites, the two tagged estimator sums, and HP6's value (N09 spec 6.10, ON09-U1).

Row 21: each of the four sites is ``covector.evaluate(member)`` and none constructs a ``DualPairing``. By qualname: ``SNSolver.compute_production_rate`` (HP3) and ``SNSolver.compute_keff`` (HP4) hold exactly one
``.integral.evaluate`` call, ``Solution.read`` (HP6) and ``HomogeneousResult.read`` (HP10) exactly one other ``.evaluate`` call, 0 ``DualPairing`` calls, and the argument of the one call is a call of ``.member`` (a typed operand).
A separate count asserts that ``DualPairing`` is constructed in ``orpheus/`` outside ``pairing.py`` exactly twice, both in ``transport/four_spaces.py``: ON09-U1 rules that ``DualPairing`` is constructed in production only where a form leg
exists, because the type admits an empty ``on``, which is the spelling ON09-U1 rejects at the sites and which only this count enforces. Four mutations of a copy of the source (each anchor asserted to occur once) redden one site each.
Row 22: HP1 (``posing._pair``) and HP2 (``KEigenvalue.compute_production_rate``) each carry one ``ELEGANCE-DEBT[pairing-chart]`` tag (W5) and their docstrings say the truth (no ``when the operator's action absorbs the
measure``, no ``canonical convention``, and ``COORDINATE sum`` in HP2's), asserted on ``" ".join(doc.split())`` because the phrases wrap across source lines. Row 23: HP6, ``Solution.read`` of a flux integral on the ``_aba``
fixture, is within ``rtol = 4 * eps`` of today's ``np.tensordot`` on 18 weights (the two sides are different reductions, ``tensordot`` through BLAS against the covector's ``float(np.sum(...))``: a tolerance and not the bytes; on
a host other than the macOS Accelerate one the 4-eps bound is read for the first time by CI).

Reading at the base tip ``e03c2a741``: row 21 red, ``(True, False, False)`` at each site (0 evaluate calls, untyped) and 0 of 2 constructions; row 22 red, 0 and 0 tags with the old phrases; row 23 holds (production IS today's ``tensordot``).
Exact on any host except row 23's reading off the macOS host (not run in CI before this unit).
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


def site_row(read: Reader) -> dict[str, tuple[bool, bool, bool]]:
    """Per site: (no DualPairing call, exactly one evaluate call of the site's kind, its argument a call of ``.member``)."""
    out = {}
    for site, rel, qual, tail in SITES:
        calls = [c for c in ast.walk(_function(read(rel), qual)) if isinstance(c, ast.Call)]
        names = [ast.unparse(c.func) for c in calls]
        ev = [c for c in calls if ast.unparse(c.func).endswith(tail) and (tail != ".evaluate" or not ast.unparse(c.func).endswith(".integral.evaluate"))]
        typed = len(ev) == 1 and len(ev[0].args) == 1 and isinstance(ev[0].args[0], ast.Call) and ast.unparse(ev[0].args[0].func).endswith(".member")
        out[site] = (not any(n.split(".")[-1] == "DualPairing" for n in names), len(ev) == 1, typed)
    return out


def constructions(read_root: Callable[[], dict[str, str]]) -> list[str]:
    """The files of ``orpheus/`` (outside ``numerics/pairing.py``) holding a call ``DualPairing(...)``, one entry per call."""
    hits = []
    for rel, src in read_root().items():
        if rel.endswith("numerics/pairing.py"):
            continue
        hits += [rel for n in ast.walk(ast.parse(src)) if isinstance(n, ast.Call) and ast.unparse(n.func).split(".")[-1] == "DualPairing"]
    return hits


def _orpheus_sources() -> dict[str, str]:
    return {str(p.relative_to(real.ROOT)): p.read_text() for p in (real.ROOT / "orpheus").rglob("*.py")}


def test_row21_the_four_sites_are_evaluate_of_a_typed_member() -> None:
    row = site_row(_read)
    assert row == {s: (True, True, True) for s, *_ in SITES}, f"(no DualPairing, one evaluate, typed) per site: {row}"


def test_row21_dual_pairing_is_constructed_in_production_only_in_the_two_four_spaces_verbs() -> None:
    hits = constructions(_orpheus_sources)
    assert hits == ["orpheus/transport/four_spaces.py"] * 2, (
        "ON09-U1: DualPairing is constructed in production only where a form leg exists, the two FourSpaces verbs; "
        f"the type admits an empty on, which is the spelling ON09-U1 rejects at the sites: found {hits}"
    )


def test_row21_the_scan_finds_a_planted_construction() -> None:
    planted = {**_orpheus_sources(), "orpheus/x.py": "def f(s):\n    return DualPairing(s, frozenset())\n"}
    assert constructions(lambda: planted).count("orpheus/x.py") == 1
    spelled = {**_orpheus_sources(), "orpheus/y.py": "def f(s):\n    return pairing.DualPairing(s, frozenset())\n"}
    assert constructions(lambda: spelled).count("orpheus/y.py") == 1, "a construction through the module attribute is a construction"


MUTATIONS = {
    "construct a DualPairing at HP6": ("HP6", "orpheus/sn/solution.py", "phi.dual().member(integrals).evaluate(phi.member(flux))", "DualPairing(phi.dual(), frozenset())(phi.dual().member(integrals), phi.member(flux))"),
    "bare array operand at HP10": ("HP10", "orpheus/homogeneous/solver.py", "energy.member(self.flux)", "self.flux"),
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


def _node_tags(src: str, qual: str) -> int:
    node = _function(src, qual)
    lo, hi = node.lineno - 3, node.end_lineno  # type: ignore[attr-defined]
    return sum(1 for t in tokenize.generate_tokens(io.StringIO(src).readline) if t.type == tokenize.COMMENT and lo <= t.start[0] <= hi and TAG in t.string)


def _doc(src: str, qual: str) -> str:
    return " ".join((ast.get_docstring(_function(src, qual)) or "").split())  # type: ignore[arg-type]


def test_row22_hp1_and_hp2_each_carry_one_tag() -> None:
    assert _node_tags(_read("orpheus/numerics/posing.py"), "_pair") == 1, "HP1 (posing._pair) carries one pairing-chart tag"
    assert _node_tags(_read("orpheus/numerics/iteration.py"), "KEigenvalue.compute_production_rate") == 1, "HP2 carries one pairing-chart tag"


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


def test_row23_hp6_is_within_four_eps_of_tensordot() -> None:
    from tests.gates.sn import test_solution_read as T

    sol, mesh = T._aba()
    flux = np.asarray(sol.scalar_flux.values)
    weights = [T._group_total(g) for g in range(2)] + [T._cell_indicator(i, g) for i in range(8) for g in range(2)]
    worst, bad = 0.0, []
    for w in weights:
        ints = mesh.cell_integrals(w.weight)
        today = float(np.tensordot(ints, flux, axes=ints.ndim))
        rel = abs(sol.read(w).value - today) / max(abs(today), 1e-300)
        worst = max(worst, rel)
        if rel > 4 * EPS:
            bad.append(rel)
    assert len(weights) == 18, f"the fixture has {len(weights)} weights, expected 18"
    assert not bad, f"{len(bad)} of 18 weights differ from tensordot by more than 4 eps: worst {worst:.3e}"
