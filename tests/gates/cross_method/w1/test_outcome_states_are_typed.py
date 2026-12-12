r"""G11i (N11b, spec 7.12-b rows 5 to 8): every outcome stores a typed state, and the outcome refuses a state of another space at construction.

An outcome (``EigenOutcome``, ``SourceOutcome``) is constructed in ``orpheus/`` at exactly 7 places (row 5: an ``ast`` census with its planted controls), each construction is read on a live call by a spy on the two
``__post_init__`` bodies, and each stores a state that is not an ``ndarray``, carries a ``.space`` that is a ``FunctionSpace`` (B14) and whose space equals the posing's domain (row 6: ``posing.pencil.lhs.domain`` for the
eigen outcome, ``posing.operator.domain`` for the source outcome). The diffusion flux IS the stored state (row 7). The outcome's construction check (a real ``raise`` in ``__post_init__``, the state-on-domain law, one body for both kinds) refuses a state of another space (row 8):
it is not under ``__debug__``, so it runs in the canonical ``python -O`` session and in CI like every other row. Rows 6 and 7 are the census of the 7 live constructions: since the guard refuses a bare or foreign state at construction, a planted bare
state in a production solve reddens on the guard (row 8 is the witness of the refusal), and rows 6 and 7 read what the 7 constructions store, not the refusal.

Every check of a helper is an explicit ``raise`` or ``pytest.fail``; the ``assert`` of a collected test body survives ``python -O``. No tolerance is chosen: the comparisons are identities of objects, equalities of spaces
and one bytewise equality between two calls of one body (row 7: ``DiffusionSolver.solve_fixed_source`` against the flat form of the stored state, one LU back-substitution on one right-hand side).

Controls green at the base tip, by design: row 5 (the denominator of row 6: 7 of 7 constructions today), the setup of row 8's cells and the unreplaced-outcome control (an outcome reconstructs from its own fields).

Recorded run at the base tip ``6330d4c8b`` (``python -O -m pytest``, ``scratch/ontology/w1/open/N11b/gates/run_base.log``): row 6 red by (2) and (3) on 2 of 7, row 7 red by the identity of ``flux`` and the stored state, row 8 (then under ``__debug__``) red on 4 of 4 cells, ``DID NOT RAISE``.
"""

from __future__ import annotations

import ast
import dataclasses
import re
import sys
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from tests.gates.numerics.w1 import _source_probe as sp

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_production_pair.py")]

ROOT = Path(__file__).resolve().parents[4]
CLASSES = ("EigenOutcome", "SourceOutcome")
# the seven constructions of the unit's denominator: (qualname of the enclosing function, outcome class)
TABLE = (
    ("solve_homogeneous_infinite", "EigenOutcome"),
    ("solve_diffusion_fixed_source", "SourceOutcome"),
    ("solve_sn", "EigenOutcome"),
    ("solve_sn_adjoint", "EigenOutcome"),
    ("solve_sn_adjoint_fixed_source", "SourceOutcome"),
    ("_solve_fixed_source_si", "SourceOutcome"),
    ("_solve_fixed_source_krylov", "SourceOutcome"),
)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Row 5: the denominator
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------


def _aliases(tree: ast.AST) -> dict[str, str]:
    """``{local name: outcome class}``: the two class names themselves and every ``import ... as`` alias of one of them."""
    out = {c: c for c in CLASSES}
    for node in ast.walk(tree):
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            for a in node.names:
                if a.asname and a.name.split(".")[-1] in CLASSES:
                    out[a.asname] = a.name.split(".")[-1]
    return out


def _constructions(source: str) -> list[tuple[str, str, bool, int]]:
    """``(qualname, class, has a state= keyword, line)`` of every call of an outcome class in ``source``, found by the last name component of the callee (an alias resolved; a subscripted callee read through)."""
    tree = ast.parse(source)
    alias = _aliases(tree)
    found: list[tuple[str, str, bool, int]] = []

    def qualname(stack: tuple[tuple[str, bool], ...]) -> str:
        parts: list[str] = []
        for i, (name, _) in enumerate(stack):
            if i and stack[i - 1][1]:
                parts.append("<locals>")
            parts.append(name)
        return ".".join(parts)

    def visit(node: ast.AST, stack: tuple[tuple[str, bool], ...]) -> None:
        for child in ast.iter_child_nodes(node):
            inner = stack
            if isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef)):
                inner = (*stack, (child.name, True))
            elif isinstance(child, ast.ClassDef):
                inner = (*stack, (child.name, False))
            if isinstance(child, ast.Call):
                callee = child.func.value if isinstance(child.func, ast.Subscript) else child.func
                last = callee.attr if isinstance(callee, ast.Attribute) else getattr(callee, "id", None)
                if last in alias:
                    found.append((qualname(stack), alias[last], any(k.arg == "state" for k in child.keywords), child.lineno))
            visit(child, inner)

    visit(tree, ())
    return found


def _orpheus_sources() -> dict[str, str]:
    return {str(p.relative_to(ROOT)): p.read_text() for p in sorted((ROOT / "orpheus").rglob("*.py"))}


def _census(sources: dict[str, str]) -> list[tuple[str, str, str, bool]]:
    """``(file, qualname, class, has state=)`` over ``sources``."""
    return [(rel, q, c, s) for rel, text in sources.items() for q, c, s, _ in _constructions(text)]


def test_every_outcome_construction_is_enumerated() -> None:
    rows = _census(_orpheus_sources())
    pairs = sorted((q, c) for _, q, c, _ in rows)
    assert pairs == sorted(TABLE), f"the constructions of the outcomes in orpheus/ are {pairs}, the table has {sorted(TABLE)}"
    assert all(s for *_, s in rows), f"constructions with no state= keyword: {[(f, q) for f, q, _, s in rows if not s]}"


def test_the_census_reads_a_planted_eighth_and_a_planted_stateless_construction() -> None:
    """The positive control of row 5: the same pass over ``orpheus/`` plus planted files reads 8, names a construction with no ``state=``, resolves an alias and reads through a subscripted callee."""
    base = _orpheus_sources()
    assert len(_census(base)) == 7, f"the control needs the 7 constructions of the tree, read {len(_census(base))}"
    planted = {**base, "orpheus/x.py": "def f(p, s):\n    return EigenOutcome(posing=p, state=s)\n"}
    assert len(_census(planted)) == 8 and ("orpheus/x.py", "f", "EigenOutcome", True) in _census(planted)
    stateless = {**base, "orpheus/y.py": "class K:\n    def m(self, p):\n        return SourceOutcome(posing=p)\n"}
    assert ("orpheus/y.py", "K.m", "SourceOutcome", False) in _census(stateless), "a construction with no state= is not named"
    aliased = {**base, "orpheus/z.py": "from orpheus.numerics.outcome import EigenOutcome as EO\n\ndef g(p, s):\n    return EO(posing=p, state=s)\n"}
    assert ("orpheus/z.py", "g", "EigenOutcome", True) in _census(aliased), "a construction through an import alias is not read"
    subscripted = {**base, "orpheus/w.py": "def h(p, s):\n    return EigenOutcome[object](posing=p, state=s)\n"}
    assert ("orpheus/w.py", "h", "EigenOutcome", True) in _census(subscripted), "a construction through a subscripted callee is not read"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The seven live fixtures (one per construction), recorded by a spy on the two __post_init__ bodies
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------


def _caller_qualname() -> str:
    """The qualname of the first frame above the spy that is not an ``__init__`` (the function that constructed the outcome)."""
    frame = sys._getframe(2)
    while frame is not None and frame.f_code.co_name == "__init__":
        frame = frame.f_back
    if frame is None:
        raise RuntimeError("the spy found no constructing frame")
    return frame.f_code.co_qualname


def _diffusion_mesh() -> Any:
    from tests.gates.diffusion import _wave2_helpers as H

    return H.diffusion_mesh(*H.build("slab", ("vacuum",)))


def _run_the_seven(record: Any) -> None:
    """Run one live fixture per entry of the table: the same fixtures as the unit's admission measurement (a vacuum slab, ``np.ones((8, 2, 10))`` as the external source, a seeded detector density for the adjoint)."""
    import orpheus.diffusion.solver as DS
    import orpheus.homogeneous.solver as HS
    import orpheus.sn.solver as SS
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.numerics.quadrature import Quadrature
    from tests.gates._exterior import conditions_for
    from tests.gates.sn.eigenvalue import test_keff_estimator_gate as K

    mixture = K._mixture_with_n2n()
    mesh = K._mesh([(0, 4.0, 10)], K._VACUUM, K.CoordSystem.CARTESIAN)
    quad = Quadrature.gauss_legendre(8)
    bc = conditions_for(mesh, K._CONDITIONS)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        SS.solve_sn({0: mixture}, mesh, quad, keff_tol=1e-9, flux_tol=1e-8, boundary_conditions=bc)
        SS.solve_sn_adjoint({0: mixture}, mesh, quad, keff_tol=1e-9, flux_tol=1e-8, boundary_conditions=bc)
        source = np.ones((8, 2, 10))
        SS.solve_sn_fixed_source({0: mixture}, mesh, quad, source, boundary_conditions=bc, inner_solver="source_iteration")
        SS.solve_sn_fixed_source({0: mixture}, mesh, quad, source, boundary_conditions=bc, inner_solver="krylov")
        SS.solve_sn_adjoint_fixed_source({0: mixture}, mesh, quad, np.random.default_rng(1).uniform(0.5, 1.5, (2, 10)), boundary_conditions=bc, max_inner=50)
        HS.solve_homogeneous_infinite(get_mixture("A", "2g"))
        dm = _diffusion_mesh()
        DS.solve_diffusion_fixed_source(dm, np.random.default_rng(7).random(dm.full_field_space.summand("bulk").shape))


def _record_the_seven() -> list[tuple[str, str, Any, Any]]:
    """``[(caller qualname, class, state, the posing's domain)]`` of the seven live constructions, the spy restored on return."""
    from orpheus.numerics.outcome import EigenOutcome, SourceOutcome

    recorded: list[tuple[str, str, Any, Any]] = []
    patch = pytest.MonkeyPatch()
    try:
        for cls, domain_of in ((EigenOutcome, lambda o: o.posing.pencil.lhs.domain), (SourceOutcome, lambda o: o.posing.operator.domain)):
            original = cls.__post_init__

            def spy(self: Any, _original: Any = original, _name: str = cls.__name__, _domain_of: Any = domain_of) -> None:
                _original(self)
                recorded.append((_caller_qualname(), _name, self.state, _domain_of(self)))

            patch.setattr(cls, "__post_init__", spy)
        _run_the_seven(recorded)
    finally:
        patch.undo()
    return recorded


def test_every_outcome_stores_a_typed_state() -> None:
    from orpheus.numerics.space import FunctionSpace

    recorded = _record_the_seven()
    callers = sorted((q, c) for q, c, _, _ in recorded)
    problems: list[str] = []
    if callers != sorted(TABLE):
        problems.append(f"(1) the recorded constructions are {callers}, row 5's table is {sorted(TABLE)}")
    untyped = [q for q, _, state, _ in recorded if isinstance(state, np.ndarray) or not isinstance(getattr(state, "space", None), FunctionSpace)]
    if untyped:
        problems.append(f"(2) {len(untyped)} of {len(recorded)} states are not typed (an ndarray, or no .space that is a FunctionSpace): {untyped}")
    off_domain = [q for q, _, state, domain in recorded if getattr(state, "space", None) != domain]
    if off_domain:
        problems.append(f"(3) {len(off_domain)} of {len(recorded)} states do not live on the posing's domain: {off_domain}")
    assert not problems, " | ".join(problems)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Row 7: the diffusion flux is the stored state
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------


def test_the_diffusion_flux_is_the_stored_state() -> None:
    from orpheus.diffusion.solver import DiffusionSolver, solve_diffusion_fixed_source

    mesh = _diffusion_mesh()
    source = np.random.default_rng(7).random(mesh.full_field_space.summand("bulk").shape)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ds = solve_diffusion_fixed_source(mesh, source)
    state = ds.outcome.state
    assert ds.flux is state, f"flux is not the stored state (the state is a {type(state).__name__}; flux a {type(ds.flux).__name__} minted on each call)"
    assert getattr(state, "space", None) == mesh.full_field_space, f"the stored state lives on {getattr(state, 'space', type(state).__name__)!r}, not on the mesh's full-field space"
    solver = DiffusionSolver(mesh)
    q_flat = np.concatenate([np.asarray(source, dtype=float).ravel(), np.zeros(solver.template.boundary.values.size)])
    flat = np.asarray(ds.flux.to_flat())
    assert flat.tobytes() == np.asarray(solver.solve_fixed_source(q_flat)).tobytes(), "the flat form of the stored state is not the solve's flat answer, byte for byte"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Row 8: the outcome refuses a state of another space (an always-on check)
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------


def _alien_cells() -> list[tuple[str, Any, Any]]:
    """``[(cell name, outcome, replacement state)]``: the eigen outcome of the 0-D result with the state on the energy alien, on the spatial alien and as the bare ``(2, 1)`` array, and the source outcome of the
    diffusion result with the state a ``ScalarFlux`` on the bulk summand (a space of the mesh that is not the full-field sum the posing's domain is)."""
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.diffusion.solver import solve_diffusion_fixed_source
    from orpheus.homogeneous.solver import _pose_space, solve_homogeneous_infinite
    from orpheus.transport.fields.scalar_flux import ScalarFlux

    res = solve_homogeneous_infinite(get_mixture("A", "2g"))
    pose = _pose_space(res.mixture)
    state = res.outcome.state
    values = np.asarray(getattr(state, "values", state))
    if values.shape != (2, 1):
        raise ValueError(f"the 0-D state has coordinates of shape {values.shape}, expected (2, 1)")
    energy_alien, spatial_alien = pose.euclidean(), pose.riesz(on=pose.formed_labels)
    if not (energy_alien.sub("energy") != pose.sub("energy") and spatial_alien.sub("energy") == pose.sub("energy") and spatial_alien != pose):
        raise ValueError("the aliens of the pose are not the energy alien and the spatial alien")
    mesh = _diffusion_mesh()
    bulk = mesh.full_field_space.summand("bulk")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ds = solve_diffusion_fixed_source(mesh, np.random.default_rng(7).random(bulk.shape))
    return [
        ("eigen, state on the energy alien", res.outcome, ScalarFlux(values=values, space=energy_alien)),
        ("eigen, state on the spatial alien", res.outcome, ScalarFlux(values=values, space=spatial_alien)),
        ("eigen, state the bare (2, 1) array", res.outcome, values),
        ("source, state a ScalarFlux on the bulk summand", ds.outcome, ScalarFlux(values=np.ones(bulk.shape), space=bulk)),
    ]


CELLS = ("eigen, state on the energy alien", "eigen, state on the spatial alien", "eigen, state the bare (2, 1) array", "source, state a ScalarFlux on the bulk summand")


def test_the_unreplaced_outcome_reconstructs() -> None:
    """The control of row 8, green at the base tip and after the unit: an outcome rebuilt from its own fields is accepted (the check refuses a state, not a reconstruction)."""
    for name, outcome, _ in _alien_cells():
        again = dataclasses.replace(outcome)
        assert again.state is outcome.state, f"{name}: the reconstruction changed the stored state"


@pytest.mark.parametrize("cell", CELLS)
def test_the_outcome_refuses_a_state_of_another_space(cell: str) -> None:
    by_name = {name: (outcome, state) for name, outcome, state in _alien_cells()}
    outcome, state = by_name[cell]
    with pytest.raises(ValueError, match=re.escape("state-on-domain law is violated")):
        dataclasses.replace(outcome, state=state)


@pytest.mark.parametrize("state_kind", ["a bare array", "a typed state"])
def test_an_outcome_on_an_unbound_posing_refuses(state_kind: str) -> None:
    """A posing whose operator declares no domain poses its question on no space: ``posing.domain`` raises, so an outcome built on it refuses any state, the bare array included
    (an earlier body compared ``None`` with the state's missing ``.space`` and admitted a bare array)."""
    import copy
    from types import SimpleNamespace

    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.homogeneous.solver import solve_homogeneous_infinite

    outcome = solve_homogeneous_infinite(get_mixture("A", "2g")).outcome
    unbound = copy.copy(outcome.posing)
    object.__setattr__(unbound, "pencil", SimpleNamespace(lhs=SimpleNamespace(domain=None)))
    with pytest.raises(ValueError, match=re.escape("declares no domain")):
        unbound.domain
    state = np.asarray(outcome.state.values) if state_kind == "a bare array" else outcome.state
    with pytest.raises(ValueError, match=re.escape("declares no domain")):
        dataclasses.replace(outcome, posing=unbound, state=state)


def test_the_sentinel_of_the_roster_reads_the_orpheus_tree() -> None:
    """The positive control of the census input: ``orpheus/`` has files, and the helper module of the source predicates resolves the same tree this file reads (X2: print the input count)."""
    sources = _orpheus_sources()
    assert len(sources) > 100 and (ROOT / "orpheus" / "numerics" / "outcome.py").is_file(), f"{len(sources)} files read under {ROOT}"
    assert sp.ROOT == ROOT, f"the source-probe root is {sp.ROOT}, this file's is {ROOT}"
