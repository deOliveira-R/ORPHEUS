r"""G08e: the coarse-balance law L14 on a toy built as a ``TrialTest`` (N08 spec 7.9, law L14; rulings R4, R5, R14, R15, R17, R24, R27).

L14: a merge preserves the pairing of each role with its partner. The toy has three axes: ``angular``, 4 ordinates of unequal weights, node-tested, merged 4 to 2 as ``{0,1}`` and ``{2,3}``; ``energy``, formless, 3 groups
merged to 2 (``{0,1}``, ``{2}``); ``spatial``, 4 cells of volumes ``0.4, 1.1, 0.7, 1.6`` merged ``{0,1}``, ``{2,3}``. The uniform control has equal weights, 4 groups merged ``{0,1}``, ``{2,3}`` and unit volumes.
The four fields (flux = the trial, source = the pair's ``residual_space``, importance = the test, response = the pair's ``functional_space``) are merged slot by slot by a rule read from the ``(kind, chart)`` of that slot
of the pair's four spaces, never by the field's name: ``(MEASURE, INTEGRATED)`` sums; ``(MEASURE, DENSITY)`` is the form-weighted average; a function is the average weighted by its pairing partner (importance's is source,
response's is flux), through the form leg when both are in the density chart (2 of the 12 slots) and through the canonical leg otherwise. The merge is a helper of this file: production has no partition-merge operator
(its pieces: ``frame_faces.project`` reproduces the function rule, the overlap table's ``@T`` the sum rule). Where the helper meets a cell L14 has no rule for (a function cell with no pairing partner) it raises ``ValueError``
naming the cell, never a ``KeyError``. A mutation of the pair that changes a role's kind (the residual or functional derived from the wrong space) reaches that ``ValueError`` in every leg, so the four legs redden by the helper's
refusal and not by a leg's assertion; the legs' own assertions are exercised by the edits of the rule map below.

The truth is computed from the fine fields and hand rules, never from the pair: the two pairings ``<importance, source>`` and ``<response, flux>`` carry the angular form (``w_A``) and no other (the test and the functional are in the
density chart on ``angular`` only, against a partner in the density chart); the trial mass ``<trial, 1>`` carries ``w_A`` and the volumes ``V`` (both density charts of the trial).

Rows: ``test_kinds_of_the_four_roles``, then one row per leg (``test_pairing_importance_source``, ``test_pairing_response_flux``, ``test_trial_mass``, ``test_energy_balance_equation``), each over seeds 0 to 19 and both merges
with each reading below ``1e-13`` (the correct rule alone: 160 readings, maximum about ``1.5e-15`` on the measuring host), and ``test_rule_map_edits_redden_their_legs``, the legs' positive controls: each edit of the helper's rule map
(function-summed, mean rule, sum the density slot, form leg dropped, roles swapped, roles swapped with charts kept) reddens its legs above ``1e-2`` on every seed and leaves the others below ``1e-13``. The edits are edits of this file's
rule map, not mutations of production.

Reading at the base tip ``3d61767f7``: all red, ``ModuleNotFoundError: No module named 'orpheus.numerics.trial_test'``. The thresholds are exact to no bit; the readings sit at least a factor 28 from a threshold on the broken
side and 67 on the holding side on the measuring host (macOS arm64); other hosts reread them.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pytest

from orpheus.numerics.axis import Axis
from orpheus.numerics.factor import Kind
from tests.gates.numerics.w1 import _pair_probe as pp
from tests.gates.numerics.w1._pair_probe import D, F, I, M, cell, diag_axis, energy_axis, tensor

pytestmark = pytest.mark.foundation


AX = ("angular", "energy", "spatial")
ROLES = ("flux", "source", "importance", "response")
KEY = {"flux": "psi", "source": "q", "importance": "psid", "response": "R"}
PARTNER = {"importance": "source", "response": "flux"}
HOLD, BROKE = 1e-13, 1e-2
SEEDS = range(20)

#: The rule of a cell; ``(FUNCTION, *)`` cells are read with their partner.
BASE_RULES = {(M, I): "SUM", (M, D): "FORMAVG", (F, D): "FUNC", (F, I): "FUNC"}


class Case:
    """One toy: the weights of the three axes, the three partitions, the trial and the test."""

    def __init__(self, name: str, w_angular: list[float], groups: int, volumes: list[float], t_energy: list[list[int]], t_spatial: list[list[int]]) -> None:
        self.name, self.ng = name, groups
        self.wA, self.V = np.asarray(w_angular, float), np.asarray(volumes, float)
        self.T = {"angular": np.array([[1, 0], [1, 0], [0, 1], [0, 1]], float), "energy": np.asarray(t_energy, float), "spatial": np.asarray(t_spatial, float)}
        self.w = {"angular": self.wA, "energy": None, "spatial": self.V}
        self.W = {"angular": self.wA @ self.T["angular"], "energy": None, "spatial": self.V @ self.T["spatial"]}
        self.shape = (4, groups, 4)
        self.TE = self.T["energy"]
        axes: tuple[Axis, ...] = (diag_axis("angular", tuple(w_angular)), energy_axis(groups), diag_axis("spatial", tuple(volumes)))
        self.trial, self.test = tensor(M, axes), tensor(F, axes)


NONUNI = Case("non-uniform", [0.7, 1.3, 0.45, 2.1], 3, [0.4, 1.1, 0.7, 1.6], [[1, 0], [1, 0], [0, 1]], [[1, 0], [1, 0], [0, 1], [0, 1]])
UNI = Case("uniform", [1, 1, 1, 1], 4, [1, 1, 1, 1], [[1, 0], [1, 0], [0, 1], [0, 1]], [[1, 0], [1, 0], [0, 1], [0, 1]])
CASES = (NONUNI, UNI)


def pair_cells(case: Case) -> dict[str, dict[str, tuple[Kind, Any]]]:
    """The cells of the pair's four spaces, read from the pair the class under test derives."""
    pair = pp.pair_class()(case.trial, case.test, frozenset({"angular"}))
    spaces = {"flux": pair.trial, "source": pair.residual_space, "importance": pair.test, "response": pair.functional_space}
    return {role: {label: cell(spaces[role], label) for label in AX} for role in ROLES}


def fields(case: Case, seed: int) -> dict[str, np.ndarray]:
    rng = np.random.default_rng(seed)
    return {key: rng.uniform(0.2, 2.0, case.shape) for key in KEY.values()}


def bc(v: np.ndarray, k: int) -> np.ndarray:
    shape = [1, 1, 1]
    shape[k] = -1
    return np.asarray(v).reshape(shape)


def reduce_axis(x: np.ndarray, case: Case, axis: str, weight: np.ndarray | None = None) -> np.ndarray:
    k = AX.index(axis)
    y = x if weight is None else x * weight
    return np.moveaxis(np.tensordot(y, case.T[axis], axes=([k], [0])), -1, k)


def merge(f: dict[str, np.ndarray], case: Case, cells: dict, rules: dict = BASE_RULES, partner: dict = PARTNER, noform: bool = False) -> dict[str, np.ndarray]:
    """Merge the four fields axis by axis; each slot's rule is read from its cell, a function's leg from (its cell, its partner's chart)."""
    state = {role: f[KEY[role]] for role in ROLES}
    for axis in AX:
        k = AX.index(axis)
        form, merged_form = case.w[axis], case.W[axis]
        out: dict[str, np.ndarray] = {}
        for role in ROLES:
            kind, chart = cells[role][axis]
            if kind is M:
                rule = rules[(kind, chart)]
                if rule == "SUM":
                    out[role] = reduce_axis(state[role], case, axis)
                elif rule == "FORMAVG":
                    out[role] = reduce_axis(state[role], case, axis, bc(form, k)) / bc(merged_form, k)
                elif rule == "MEANSUM":
                    out[role] = reduce_axis(state[role], case, axis) / bc(case.T[axis].sum(0), k)
        for role in ROLES:
            kind, chart = cells[role][axis]
            if kind is F:
                if role not in partner or partner[role] not in out:
                    raise ValueError(f"no L14 rule: role {role!r} has the FUNCTION cell {(kind.name, chart.name)} on {axis!r} and no pairing partner")
                p = partner[role]
                rule = rules[(kind, chart)]
                if rule == "SUM":
                    out[role] = reduce_axis(state[role], case, axis)
                elif rule == "FUNC":
                    if chart == D and cells[p][axis][1] == D and not noform:
                        out[role] = reduce_axis(state[role] * state[p], case, axis, bc(form, k)) / (bc(merged_form, k) * out[p])
                    else:
                        out[role] = reduce_axis(state[role] * state[p], case, axis) / out[p]
        state = out
    return {KEY[role]: v for role, v in state.items()}


def pairing(case: Case, f: dict, g: dict, fine_key: str, other_key: str) -> float:
    """The relative change of ``<fine_key, other_key>``: the angular form weights it (hand rule), no other axis does."""
    a = float((bc(case.wA, 0) * f[fine_key] * f[other_key]).sum())
    b = float((bc(case.W["angular"], 0) * g[fine_key] * g[other_key]).sum())
    return abs(b - a) / abs(a)


def mass(case: Case, f: dict, g: dict) -> float:
    fine = float((bc(case.wA, 0) * bc(case.V, 2) * f["psi"]).sum())
    coarse = float((bc(case.W["angular"], 0) * bc(case.W["spatial"], 2) * g["psi"]).sum())
    return abs(coarse - fine) / abs(fine)


def balance(case: Case, seed: int, cells: dict, rules: dict) -> float:
    """The energy balance equation of the merge, on a flux and a source this function draws and solves for itself (it reads none of the merged fields of the legs):
    the only channels from the pair are the source's energy cell and the rule that cell selects for the merged source."""
    kind_q, chart_q = cells["source"]["energy"]
    chart = {"SUM": "sum", "MEANSUM": "mean"}.get(rules.get((kind_q, chart_q))) if kind_q is M else "sum"
    roles = "right" if kind_q is M else "swapped"
    rng = np.random.default_rng(seed)
    ng = case.ng
    sig_s = rng.uniform(0.0, 0.4, (ng, ng))
    sig_s[np.tril_indices(ng, -1)] *= 0.2
    nsf, chi = rng.uniform(0.05, 0.3, ng), rng.uniform(0.1, 1.0, ng)
    chi /= chi.sum()
    sig_t = sig_s.sum(1) + rng.uniform(0.05, 0.3, ng) + nsf
    A = np.diag(sig_t) - sig_s.T - np.outer(chi, nsf)
    q = rng.uniform(0.2, 2.0, ng)
    psi = np.linalg.solve(A, q)
    T = case.TE
    n = T.sum(0)
    PSI = psi @ T if chart == "sum" else (psi @ T) / n
    if roles == "right":
        Q = q @ T if chart == "sum" else (q @ T) / n
    else:
        w2 = np.linalg.solve(A.T, np.ones(ng))
        Q = ((q * w2) @ T) / (w2 @ T)
    den = psi @ T
    S_c = np.einsum("fg,f,fF,gG->FG", sig_s, psi, T, T) / den[:, None]
    Ac = np.diag((sig_t * psi) @ T / den) - S_c.T - np.outer(T.T @ chi, (nsf * psi) @ T / den)
    return float(np.linalg.norm(Ac @ PSI - Q) / np.linalg.norm(Q))


def readings(case: Case, cells: dict, rules: dict = BASE_RULES, partner: dict = PARTNER, noform: bool = False) -> dict[str, np.ndarray]:
    out: dict[str, list[float]] = {"pair_a": [], "pair_b": [], "mass": [], "balance": []}
    for seed in SEEDS:
        f = fields(case, seed)
        g = merge(f, case, cells, rules, partner, noform)
        out["pair_a"].append(pairing(case, f, g, "psid", "q"))
        out["pair_b"].append(pairing(case, f, g, "R", "psi"))
        out["mass"].append(mass(case, f, g))
        out["balance"].append(balance(case, seed, cells, rules))
    return {k: np.array(v) for k, v in out.items()}


def _leg_holds(leg: str) -> None:
    for case in CASES:
        r = readings(case, pair_cells(case))[leg]
        assert r.max() < HOLD, f"{leg} on the {case.name} merge reads up to {r.max():.3e}, not below {HOLD:g}"


#: the cells of the four spaces of the pair, from the definitions (7.13), in the toy's naming
KINDS = {"flux": M, "source": M, "importance": F, "response": F}


@pytest.mark.verifies("spaces-trial-test-derived")
def test_kinds_of_the_four_roles() -> None:
    """Reads the kind of each slot of the four spaces: it sees the ``dual`` half of the derivation and not ``riesz`` (``riesz`` keeps the kind), so it reddens under 0 of the 2 mutations that only drop or empty ``riesz``."""
    for case in CASES:
        cells = pair_cells(case)
        wrong = {(role, label): cells[role][label][0] for role in ROLES for label in AX if cells[role][label][0] is not KINDS[role]}
        assert not wrong, f"{case.name}: slots whose kind is not their role's: {wrong}"


def test_the_helper_refuses_a_cell_with_no_rule() -> None:
    """A role whose slot is a function cell with no pairing partner has no L14 rule: the helper names it (a ValueError, never a KeyError)."""
    cells = pair_cells(NONUNI)
    cells["source"] = {**cells["source"], "angular": (F, D)}
    with pytest.raises(ValueError, match=r"no L14 rule: role 'source' has the FUNCTION cell"):
        merge(fields(NONUNI, 0), NONUNI, cells)


@pytest.mark.verifies("spaces-trial-test-coarse-balance")
def test_pairing_importance_source() -> None:
    _leg_holds("pair_a")


@pytest.mark.verifies("spaces-trial-test-coarse-balance")
def test_pairing_response_flux() -> None:
    _leg_holds("pair_b")


@pytest.mark.verifies("spaces-trial-test-coarse-balance")
def test_trial_mass() -> None:
    _leg_holds("mass")


@pytest.mark.verifies("spaces-trial-test-coarse-balance")
def test_energy_balance_equation() -> None:
    """The energy balance equation of the merge: the third relation of ``spaces-trial-test-coarse-balance`` (the coarse operator collapsed with the flux weights balances the merged source)."""
    _leg_holds("balance")


def _swapped(cells: dict, keep_charts: bool) -> dict:
    """Roles exchanged: flux reads the importance cells, source the response cells, and vice versa; ``keep_charts``: kinds exchanged, each slot keeps its chart (a formless slot's chart follows its kind)."""
    swap = {"flux": "importance", "importance": "flux", "source": "response", "response": "source"}
    if not keep_charts:
        return {r: cells[swap[r]] for r in ROLES}
    implied = {M: I, F: D}
    return {r: {a: (cells[swap[r]][a][0], implied[cells[swap[r]][a][0]] if a == "energy" else cells[r][a][1]) for a in AX} for r in ROLES}


SWAPPED_PARTNER = {"flux": "response", "source": "importance"}

#: edit name -> (keywords for ``readings``, legs red on both merges, legs red on the non-uniform merge only)
EDITS = {
    "function-summed": (lambda c: dict(rules={**BASE_RULES, (F, D): "SUM", (F, I): "SUM"}), {"pair_a", "pair_b"}, set()),
    "mean rule": (lambda c: dict(rules={**BASE_RULES, (M, I): "MEANSUM"}), {"mass"}, {"balance"}),
    "sum the density slot": (lambda c: dict(rules={**BASE_RULES, (M, D): "SUM"}), {"mass"}, set()),
    "form leg dropped": (lambda c: dict(noform=True), {"pair_a", "pair_b"}, set()),
    "roles swapped": (lambda c: dict(cells=_swapped(pair_cells(c), False), partner=SWAPPED_PARTNER), {"balance", "mass"}, set()),
    "roles swapped, charts kept": (lambda c: dict(cells=_swapped(pair_cells(c), True), partner=SWAPPED_PARTNER), {"balance", "mass"}, set()),
}


@pytest.mark.parametrize("edit", list(EDITS))
def test_rule_map_edits_redden_their_legs(edit: str) -> None:
    """The legs' positive controls: an edit of the rule map reddens its legs (above 1e-2 on every seed) and leaves the others holding (below 1e-13)."""
    keywords, both, nonuniform_only = EDITS[edit]
    for case in CASES:
        kw = keywords(case)
        kw.setdefault("cells", pair_cells(case))
        r = readings(case, **kw)
        red = both | (nonuniform_only if case is NONUNI else set())
        for leg, values in r.items():
            if leg in red:
                assert values.min() > BROKE, f"{edit} on the {case.name} merge: leg {leg} reads as low as {values.min():.3e}, not above {BROKE:g}"
            elif not (leg in nonuniform_only):
                assert values.max() < HOLD, f"{edit} on the {case.name} merge: leg {leg} reads up to {values.max():.3e}, not below {HOLD:g}"
