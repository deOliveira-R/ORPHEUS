r"""G11h (N11b, spec 7.12-b rows 1 to 4): the operands are born typed, the site returns a member and the 0-D read hands the stored state to ``evaluate``.

Site 1 (the per-group production, ``SNSolver.compute_group_production_rate``) returns a member of the energy factor of the bulk space, and ``MaterialMesh.integrate_per_group`` is the retraction along the
spatial axis applied to a density and minted on the retraction's codomain (rows 1 and 2); ``HomogeneousResult.read`` (HP10) is ``pullback_covector(R, E.dual().member(weights)).evaluate(self.outcome.state)``:
exactly one ``.evaluate`` call whose argument is the stored state, no ``.flux`` read inside it, one ``pullback_covector`` call and one ``.member(`` call, the weight covector (row 3), and a stored state on another
space is refused by ``read`` itself, not by the outcome (row 4).

A row whose specified API does not exist at the base tip fails on its claim, through ``getattr`` and ``pytest.fail`` naming the missing clause, never by an ``AttributeError`` of the setup. Every check of a helper is
an explicit ``raise`` or ``pytest.fail`` (``python -O`` strips a bare ``assert`` of a helper; the ``assert`` of a collected test body survives). Every tolerance is a rounding count: a sum of ``n`` positive terms has relative
error at most ``n eps`` on each side, two associations double it (``2 n eps`` times the sum of the absolute terms); the value rows read the oracle's own data (cell volumes, group count, the cross sections of the
fixture), never a metric of the space under test.

Controls (green at the base tip, by design): ``test_site_1_value_is_the_hand_sum`` and ``test_integrate_per_group_value_is_the_retired_spelling`` read the VALUE through ``getattr(rate, "values", rate)``, so that they hold
for the bare array today and for the member after the unit (a bit-preserving edit); ``test_hp10_reads_the_weighted_sum`` and the unreplaced-result control of row 4 are the same kind. Rows 3 and 4 share the
``ast`` helper of ``test_pairing_sites.py`` (``_function``, ``_read``): the generalisation of its ``hp6_argument`` to a qualname is local here until the re-posed file carries it (T1).

Recorded run at the base tip ``6330d4c8b`` (``python -O -m pytest``, the three N11b files together, ``scratch/ontology/w1/open/N11b/gates/run_base.log``): this file 26 rows, 16 red on their claims (row 1 on 5 of 5 by "returns a bare ndarray", row 2 on 6 of 6 by the same, row 3 by the argument clause, row 4 on 4 of 4 by the ``TypeError`` of ``self.flux`` against ``pytest.raises(ValueError)``), 10 green (the controls named above).
"""

from __future__ import annotations

import ast
import copy
import dataclasses
import re
from typing import Any

import numpy as np
import pytest

from tests.gates.cross_method import _source_chart_cases as cc
from tests.gates.cross_method.w1 import _n11_fixtures as fx
from tests.gates.cross_method.w1 import test_pairing_sites as ps
from tests.gates.numerics.w1 import _source_probe as sp

pytestmark = [
    pytest.mark.foundation,
    pytest.mark.rests_on(
        "tests/gates/cross_method/w1/test_pairing_sites.py",
        "tests/gates/numerics/w1/test_retraction_reads_the_factor.py",
        "tests/gates/numerics/w1/test_pullback_covector.py",
    ),
]

EPS = fx.EPS
SN_NAMES = tuple(cc.problems())
HOMOGENEOUS_FILE = "orpheus/homogeneous/solver.py"


def _require(condition: object, message: str) -> None:
    if not condition:
        sp.fail(message)


def _values(x: Any) -> np.ndarray:
    """The coordinates of a member, or the bare array itself (so that a value row holds on both sides of the unit)."""
    return np.asarray(getattr(x, "values", x), dtype=float)


def _sn_solver(name: str) -> Any:
    import warnings

    from orpheus.sn.solver import SNSolver

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return SNSolver(cc.problems()[name]())


def _is_member_of(x: Any, space: Any, label: str) -> None:
    """Fail naming ``label`` unless ``x`` is not an ``ndarray`` and carries ``.space == space``."""
    _require(not isinstance(x, np.ndarray), f"{label}: returns a bare ndarray, not a member of the space {space!r}")
    got = getattr(x, "space", None)
    _require(got is not None, f"{label}: the returned {type(x).__name__} carries no .space")
    _require(got == space, f"{label}: the returned member lives on {got!r}, not on {space!r}")


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Row 1: site 1 returns a member of the energy factor
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------


@pytest.mark.parametrize("name", SN_NAMES)
def test_site_1_returns_a_member_of_the_energy_factor(name: str) -> None:
    solver = _sn_solver(name)
    problem = solver.problem
    flux = fx.draws(problem.bulk_space, 1, seed=3)[0]
    rate = solver.compute_group_production_rate(flux)
    _is_member_of(rate, problem.bulk_space.sub("energy"), f"{name}: compute_group_production_rate")
    shape = tuple(np.asarray(rate.values).shape)
    assert shape == (problem.ng,), f"{name}: the member's values have shape {shape}, expected ({problem.ng},)"


def _n2n_2d_solver() -> Any:
    """The (n,2n) fixture shared with ``tests/gates/sn/operators/test_solver_components.py::solver_2g_n2n`` (a non-zero, asymmetric ``Sig2`` in the fuel): the 2-D problem on which the (n,2n) writer is active."""
    from tests.gates.sn._independent_dd_sweep import solver_2g_n2n_case

    return solver_2g_n2n_case()[0]


def test_site_1_value_is_the_hand_sum() -> None:
    """The control of row 1: on the 2-D (n,2n) problem the total of the per-group production is the explicit-``einsum`` reference of ``test_production_rate_shape_and_sum``.

    The reference is the fission sum ``sum_{g,c} nuSigma_f[g,c] phi[g,c] V_c`` plus ``2 sum_c V_c sum_g phi[g,c] sum_{g'} Sigma_2[g -> g' of the cell's material]``; every term is positive (a positive flux, non-negative
    data), so the sum of the absolute terms IS the sum. Each side sums at most ``T = 2 ng c`` products (fission and (n,2n), ``c`` cells) and ``ng`` group totals; the two associations double the bound:
    ``2 (T + ng) eps`` times the sum. Green at the base tip (the bare array) and after the unit (the member): the value is read through ``.values`` when there is one.
    """
    solver = _n2n_2d_solver()
    problem = solver.problem
    flux = fx.draws(problem.bulk_space, 1, seed=5)[0]
    got = float(_values(solver.compute_group_production_rate(flux)).sum())
    vol = np.asarray(solver.volume, dtype=float)
    ref = float(np.einsum("gxy,gxy,xy->", np.asarray(problem.mat_xs.fission_production), flux, vol))
    nx, ny = problem.spatial_shape
    for ix in range(nx):
        for iy in range(ny):
            material = int(problem.mat_map[ix, iy])
            row_sums = np.asarray(problem.mat_xs.n2n_matrix(material).sum(axis=1)).ravel()
            ref += 2.0 * float(np.dot(row_sums, flux[:, ix, iy])) * float(vol[ix, iy])
    terms = 2 * problem.ng * nx * ny + problem.ng
    assert ref > 0.0 and abs(got - ref) <= 2 * terms * EPS * ref, f"the total production is {got!r}; the explicit-einsum reference is {ref!r} (bound {2 * terms * EPS * ref:.3e})"
    zero_n2n = float(np.einsum("gxy,gxy,xy->", np.asarray(problem.mat_xs.fission_production), flux, vol))
    assert ref - zero_n2n > 1e-3 * ref, "the (n,2n) term must be a sizeable share of the reference, or this row is blind to its writer"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Row 2: integrate_per_group is the retraction along the spatial axis
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------


def _mesh_of(name: str) -> Any:
    if name == "diffusion":
        return fx.dm()
    return cc.problems()[name]()


MESH_NAMES = (*SN_NAMES, "diffusion")


def _density_draws(mesh: Any, n: int = 20) -> list[np.ndarray]:
    rng = np.random.default_rng(2)
    return [0.5 + rng.random(tuple(mesh.bulk_space.shape)) for _ in range(n)]


@pytest.mark.parametrize("name", MESH_NAMES)
def test_integrate_per_group_is_the_spatial_retraction(name: str) -> None:
    from orpheus.numerics.axis_marginal import AxisRetractionOperator

    mesh = _mesh_of(name)
    bulk = mesh.bulk_space
    codomain = AxisRetractionOperator.of(bulk, "spatial").codomain
    ng = int(mesh.ng)
    weights = np.asarray(mesh.volumes, dtype=float).reshape(-1)
    cells = weights.size
    for i, d in enumerate(_density_draws(mesh)):
        got = mesh.integrate_per_group(d)
        _is_member_of(got, codomain, f"{name} draw {i}: integrate_per_group")
        flat = np.moveaxis(d, 0, -1).reshape(-1, ng)
        retired = np.asarray(mesh.volume_measure(flat), dtype=float)
        scale = np.abs(flat).T @ weights
        err = np.abs(_values(got) - retired)
        assert np.all(err <= 2 * cells * EPS * scale), f"{name} draw {i}: the member differs from the retired spelling by {float((err / scale).max()):.3e} relative, over the bound {2 * cells * EPS:.3e}"


@pytest.mark.parametrize("name", MESH_NAMES)
def test_integrate_per_group_value_is_the_retired_spelling(name: str) -> None:
    """The control of row 2: the VALUE (read through ``.values`` when there is one) is the volume measure of the flat view within ``2 n eps`` times the sum of the absolute terms, green at the base tip."""
    mesh = _mesh_of(name)
    ng = int(mesh.ng)
    weights = np.asarray(mesh.volumes, dtype=float).reshape(-1)
    for i, d in enumerate(_density_draws(mesh)):
        flat = np.moveaxis(d, 0, -1).reshape(-1, ng)
        retired = np.asarray(mesh.volume_measure(flat), dtype=float)
        scale = np.abs(flat).T @ weights
        err = np.abs(_values(mesh.integrate_per_group(d)) - retired)
        assert np.all(err <= 2 * weights.size * EPS * scale), f"{name} draw {i}: value differs by {float((err / scale).max()):.3e} relative"
        # the hand sum is a third route: sum_i V_i d[g, i], each side bounded by n eps
        hand = np.einsum("ig,i->g", flat, weights)
        assert np.all(np.abs(hand - retired) <= 2 * weights.size * EPS * scale), f"{name} draw {i}: the hand sum differs from the volume measure"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Row 3: HP10 hands the stored state to evaluate, through the pullback of the weight covector
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------


def _calls(read_text: str, qual: str = "HomogeneousResult.read") -> list[ast.Call]:
    return [c for c in ast.walk(ps._function(read_text, qual)) if isinstance(c, ast.Call)]


def _hp10_facts(text: str) -> dict[str, Any]:
    """The facts of ``HomogeneousResult.read`` that row 3 reads: its ``.evaluate`` calls, their arguments and receivers, the ``pullback_covector`` calls, the ``.member(`` calls."""
    calls = _calls(text)
    evaluates = [c for c in calls if ast.unparse(c.func).endswith(".evaluate")]
    members = [c for c in calls if isinstance(c.func, ast.Attribute) and c.func.attr == "member"]
    pullbacks = [c for c in calls if ast.unparse(c.func).split(".")[-1] == "pullback_covector"]
    flux_reads_in_evaluate = [n for c in evaluates for n in ast.walk(c) if isinstance(n, ast.Attribute) and n.attr == "flux"]
    return {
        "evaluates": len(evaluates),
        "argument": ps.evaluate_argument(lambda _rel: text, "", "HomogeneousResult.read"),
        "pullbacks": len(pullbacks),
        "members": [ast.unparse(m) for m in members],
        "weight_member_ok": len(members) == 1 and isinstance(members[0].func.value, ast.Call) and isinstance(members[0].func.value.func, ast.Attribute) and members[0].func.value.func.attr == "dual"
        and [ast.unparse(a) for a in members[0].args] == ["weights"],
        "flux_reads_in_evaluate": len(flux_reads_in_evaluate),
        "pose_space_calls": len([c for c in calls if ast.unparse(c.func) == "_pose_space"]),
        "pose_from_posing": sum(ast.unparse(n) == "self.outcome.posing.domain" for n in ast.walk(ps._function(text, "HomogeneousResult.read")) if isinstance(n, ast.Attribute)),
    }


def _check_hp10(text: str) -> list[str]:
    """The clauses of row 3 that ``text`` violates (empty: all hold)."""
    f = _hp10_facts(text)
    bad = []
    if f["evaluates"] != 1:
        bad.append(f"{f['evaluates']} .evaluate calls, expected exactly 1")
    if f["argument"] != "self.outcome.state":
        bad.append(f"the argument of evaluate is {f['argument']!r}, expected the stored state 'self.outcome.state'")
    if f["pullbacks"] != 1:
        bad.append(f"{f['pullbacks']} calls of pullback_covector, expected exactly 1")
    if not f["weight_member_ok"]:
        bad.append(f"the .member( calls are {f['members']}, expected the one weight covector '<energy>.dual().member(weights)'")
    if f["pose_space_calls"] or f["pose_from_posing"] != 1:
        bad.append(f"the pose is read from the mixture ({f['pose_space_calls']} calls of _pose_space) or not once from the posing ({f['pose_from_posing']} reads of self.outcome.posing.domain); read takes its pose from the question the state answers")
    if f["flux_reads_in_evaluate"]:
        bad.append(f"{f['flux_reads_in_evaluate']} reads of .flux inside the evaluate call")
    return bad


def test_hp10_reads_the_pullback_of_the_weight_covector() -> None:
    bad = _check_hp10(ps._read(HOMOGENEOUS_FILE))
    assert not bad, "HomogeneousResult.read: " + "; ".join(bad)


def test_hp10_clause_reader_finds_the_present_spelling_and_a_planted_flux_read() -> None:
    """The positive control of row 3: the reader reads each clause red on a copy of the source carrying the retired spelling or a planted ``.flux`` operand, and green on a hand-written conforming body."""
    conforming = (
        "class HomogeneousResult:\n"
        "    def read(self, observable):\n"
        "        pose = self.outcome.posing.domain\n"
        "        spatial = AxisRetractionOperator.of(pose, 'spatial')\n"
        "        return Measured(pullback_covector(spatial, pose.sub('energy').dual().member(weights)).evaluate(self.outcome.state))\n"
    )
    assert _check_hp10(conforming) == [], f"the conforming body reads red: {_check_hp10(conforming)}"
    retired = conforming.replace("pullback_covector(spatial, pose.sub('energy').dual().member(weights)).evaluate(self.outcome.state)", "energy.dual().member(weights).evaluate(energy.member(self.flux))")
    assert len(_check_hp10(retired)) >= 3, f"the retired spelling reads {_check_hp10(retired)}"
    flux_operand = conforming.replace("evaluate(self.outcome.state)", "evaluate(self.outcome.state.__class__(self.flux))")
    assert any("flux" in b for b in _check_hp10(flux_operand)), "a planted .flux read inside evaluate is not read"
    two = conforming.replace("return Measured(", "x = pose.dual().member(weights)\n        return Measured(")
    assert any(".member(" in b for b in _check_hp10(two)), "a second .member( call is not read"
    from_mixture = conforming.replace("pose = self.outcome.posing.domain", "pose = _pose_space(self.mixture)")
    assert any("pose is read from the mixture" in b for b in _check_hp10(from_mixture)), "a pose read from the mixture is not read"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Row 4: read refuses a state on another space
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------


def _weights(ng: int) -> Any:
    from orpheus.numerics.mesh_free_function import Symbolic
    from orpheus.numerics.observable import FluxIntegral

    return FluxIntegral(Symbolic.of(*[0.3 + 0.1 * g for g in range(ng)]))


def _aliens(pose: Any) -> dict[str, Any]:
    energy = pose.sub("energy")
    out = {"energy alien": pose.euclidean(), "spatial alien": pose.riesz(on=pose.formed_labels)}
    for name, space in out.items():
        if not (space != pose and space.shape == pose.shape):
            raise ValueError(f"the {name} must differ from the pose and share its shape")
    if out["energy alien"].sub("energy") == energy or out["spatial alien"].sub("energy") != energy:
        raise ValueError("the energy alien must differ in the energy factor, the spatial alien in the spatial slot only")
    return out


@pytest.mark.parametrize("key", ["2g", "4g"])
def test_hp10_reads_the_weighted_sum(key: str) -> None:
    """The control of row 4: the unreplaced result reads, and the reading is the weighted sum of the group flux within ``2 ng eps`` of the sum of the absolute terms (green at the base tip)."""
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.homogeneous.solver import solve_homogeneous_infinite
    from orpheus.numerics.mesh_free_function import values_without_position

    res = solve_homogeneous_infinite(get_mixture("A", key))
    ng = int(res.flux.shape[0])
    obs = _weights(ng)
    w = np.array([float(x) for x in values_without_position(obs.weight, ng)])
    got = float(res.read(obs).value)
    hand = float(np.dot(w, np.asarray(res.flux)))
    assert abs(got - hand) <= 2 * ng * EPS * float(np.sum(np.abs(w * np.asarray(res.flux)))), f"{key}: read is {got!r}, the weighted sum {hand!r}"


@pytest.mark.parametrize("alien", ["energy alien", "spatial alien"])
@pytest.mark.parametrize("key", ["2g", "4g"])
def test_hp10_refuses_a_state_on_another_space(key: str, alien: str) -> None:
    """``read``'s own door: the outcome's construction check is bypassed through ``object.__setattr__`` on a copy, so the refusal tested is the covector's pairing with the stored state. At the base tip the
    state is a bare array and ``read`` takes ``self.flux`` of the replaced ``ScalarFlux``: a ``TypeError`` ("'ScalarFlux' object is not subscriptable") is the red, on the claim that ``read`` raises ``ValueError``."""
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.homogeneous.solver import _pose_space, solve_homogeneous_infinite
    from orpheus.transport.fields.scalar_flux import ScalarFlux

    res = solve_homogeneous_infinite(get_mixture("A", key))
    ng = int(res.flux.shape[0])
    obs = _weights(ng)
    res.read(obs)  # the control: the unreplaced result reads
    pose = _pose_space(res.mixture)
    state = res.outcome.state
    values = np.asarray(getattr(state, "values", state))
    bad_state = ScalarFlux(values=values, space=_aliens(pose)[alien])
    outcome = copy.copy(res.outcome)
    object.__setattr__(outcome, "state", bad_state)
    bad = dataclasses.replace(res, outcome=outcome)
    with pytest.raises(ValueError, match=re.escape("is not a member of")):
        bad.read(obs)


def test_hp10_takes_its_pose_from_the_question_the_state_answers() -> None:
    """The pose of ``read`` is the posing's domain, not a re-derivation from ``mixture``: a result whose ``mixture`` is replaced by a mixture of another group count reads what the unreplaced result reads (the body that
    re-derives the pose from the mixture pairs the 2-group state with a 4-group pose and raises ``ValueError`` at this row)."""
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.homogeneous.solver import solve_homogeneous_infinite

    res = solve_homogeneous_infinite(get_mixture("A", "2g"))
    obs = _weights(int(res.flux.shape[0]))
    other = dataclasses.replace(res, mixture=get_mixture("A", "4g"))
    assert float(other.read(obs).value) == float(res.read(obs).value), "read followed the mixture and not the posing"
