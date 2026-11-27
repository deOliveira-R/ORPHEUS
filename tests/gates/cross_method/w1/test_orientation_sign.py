r"""G06h: the orientation of a face is ``HalfRange`` and the net current is a function (N06, spec 7.7 row G06h; D2, R2, R4).

``half_range(q, face.axis_index, sign=face.sign).sign()`` is +1 on outflow, -1 on inflow, 0 on tangential for the four tangential rules; the covector ``sign * |c| w`` equals the outward ``c w`` BY VALUE
(``np.array_equal``) and byte for byte on the non-tangential rows (the two differ in the sign of zero on the tangential rows of a min face); the OUTPUT of ``net_current(summand, half_range)`` of
``numerics/trace.py`` on a seeded view is byte-equal to the hand rule ``sum_m sign |c| w view`` on the four tangential rules at ``ng = 2`` and, against the record, the value of today's
``AngularBoundaryFlux.net_current`` (gate G06n holds those bytes); the output arm reads the half-range through ``problem.half_range(key)`` (one production caller, ``sn/solver.py:1745``); ``ast``: no
``FunctionDef`` named ``net_current`` in class ``AngularBoundaryFlux``, exactly one at module level in ``numerics/trace.py`` with no ``einsum`` in its body (positive control:
``ScalarBoundaryFlux.net_current`` is found by the same walk), ``HalfRange(`` is called only inside ``half_range`` and no class named ``Orientation`` exists.

First reds on the base: the sign and value rows are import-only for the successor; the ``ast`` row's first red is behavioural (``AngularBoundaryFlux.net_current`` is defined). Steps: the sign and value arms at
(2); the output arm reads the holder's ``half_range(key)``, which lands at (3); the ``ast`` arm lands with the deletion at (4). Mutations: flip the sign (value and output rows); drop the sign (output row);
give ``net_current`` its own ``einsum`` (``ast`` row). Host: the output row compares two spellings of one contraction byte for byte (the prototype measured 28 of 28 and 16 of 16 equal on this host), so it is not claimed exact on every numpy and stays out of the CI step; the sign and covector rows are exact on any host.

Two rows belong to the index arrays of a half-range's ``Coord`` (ruling W17): ``Coord.array()`` is a read-only ``intp`` array of the indices, and ``ast`` finds 0 calls of
``np.asarray(<expr>.outflow|inflow|tangential.indices, dtype=...)`` under ``orpheus/`` outside ``numerics/declaration.py`` (positive control: a planted source with two such casts and one other cast). Exact on any host.
"""

from __future__ import annotations

import ast
from pathlib import Path

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _fixtures as fx, _trace_gate_fixtures as g

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_snapshot_harness.py")]

ROOT = Path(__file__).resolve().parents[4] / "orpheus"
STEP4 = pytest.mark.xfail(strict=True, reason="AngularBoundaryFlux.net_current is deleted at step (4) of N06")


@pytest.mark.parametrize("rule", g.RULES)
def test_the_sign_of_a_half_range_and_the_covector_equal_the_outward_cosine_weight(rule: str) -> None:
    from orpheus.numerics.tangential import half_range

    q = g.rule(rule)
    faces, _ = g.build_trace(g.cart2d(), q)
    for face in faces:
        sign = half_range(q, face.axis_index, sign=face.sign).sign()
        c = face.sign * np.asarray(q.mean_axis_cosine(face.axis_index))
        if not np.array_equal(sign, np.sign(c).astype(np.int8)):
            pytest.fail(f"{rule} {face.key}: sign() is not +1 on outflow, -1 on inflow, 0 on tangential")
        covector = sign * g.hand_face_form(q, face.axis_index)
        outward = c * np.asarray(q.weights)
        if not np.array_equal(covector, outward):
            pytest.fail(f"{rule} {face.key}: sign * |c| w differs by value from the outward c w")
        live = c != 0.0
        if covector[live].tobytes() != outward[live].tobytes():
            pytest.fail(f"{rule} {face.key}: the non-tangential rows differ by bytes")


@pytest.mark.parametrize("rule", g.RULES)
def test_the_net_current_output_is_the_hand_contraction(rule: str) -> None:
    from orpheus.numerics.trace import net_current

    q = g.rule(rule)
    mesh = g.cart2d()
    faces, trace = g.build_trace(mesh, q)
    for face in faces:
        summand = trace.summand(face.key)
        half = g.half_of(q, face)
        view = np.random.default_rng(11).standard_normal(tuple(summand.shape))
        got = np.ascontiguousarray(net_current(summand, half).apply(view))
        want = np.ascontiguousarray(g.hand_net_current(q, face.key, view))
        if got.shape != want.shape or got.tobytes() != want.tobytes():
            pytest.fail(f"{rule} {face.key}: net_current's output differs from the hand contraction")


RECORD = Path(__file__).resolve().parent / "trace_probes" / "trace_probes.npz"
_VIEW_SEED = 5


def _record_row(recorded, fixture: str, face: str) -> np.ndarray:
    return recorded[f"{fixture}::{face}.net_current"]


def test_the_net_current_output_is_the_recorded_bytes_on_the_harness_problems() -> None:
    """The OUTPUT of ``net_current(summand, problem.half_range(key))`` on the seeded view, byte for byte against the value the record holds (today's ``AngularBoundaryFlux.net_current``), on the 12 harness SN problems (0 of 12 differ is required)."""
    from orpheus.numerics.trace import net_current, trace_space
    from tests.gates.cross_method.w1 import _snapshot as snap

    recorded = np.load(RECORD)
    bad, checked = [], 0
    for kind in fx.SN_KINDS:
        for ng in fx.GROUPS:
            problem, _ = fx.sn_problem(kind, ng)
            trace = trace_space(problem.faces, problem.quad, g.energy_factor(problem))
            for face in problem.faces:
                summand = trace.summand(face.key)
                view = np.random.default_rng(_VIEW_SEED).standard_normal(tuple(summand.shape))
                got = np.ascontiguousarray(net_current(summand, problem.half_range(face.key)).apply(view)).reshape(-1)
                checked += 1
                if got.tobytes() != _record_row(recorded, snap.sn_fixture_name(kind, ng), face.key).tobytes():
                    bad.append((kind, ng, face.key))
    if checked == 0 or bad:
        pytest.fail(f"{len(bad)} of {checked} harness net currents differ from the recorded bytes: {bad}")


@pytest.mark.parametrize("scheme", ["DD", "LD"])
@pytest.mark.parametrize("rule", g.RULES)
def test_the_net_current_output_is_the_recorded_bytes_on_cart2d(rule: str, scheme: str) -> None:
    from orpheus.numerics.trace import net_current

    q = g.rule(rule)
    faces, trace = g.build_trace(g.cart2d(), q, scheme)
    recorded = np.load(RECORD)
    for face in faces:
        summand = trace.summand(face.key)
        view = np.random.default_rng(_VIEW_SEED).standard_normal(tuple(summand.shape))
        got = np.ascontiguousarray(net_current(summand, g.half_of(q, face)).apply(view)).reshape(-1)
        if got.tobytes() != _record_row(recorded, f"cart2d_{rule}_{scheme}", face.key).tobytes():
            pytest.fail(f"cart2d {rule} {scheme} {face.key}: net_current's output differs from the recorded bytes")


def test_the_net_current_reads_the_angular_slot_by_its_label() -> None:
    """A summand ordered ``<energy, angular, spatial>`` with ``ng == n`` is a legal space: the sign lands on the angular slot, not on slot 0."""
    from orpheus.numerics.space import TensorSpace
    from orpheus.numerics.trace import net_current

    q = g.rule("product(4,4)")
    mesh = g.cart2d()
    faces, trace = g.build_trace(mesh, q)
    face = faces[0]
    summand = trace.summand(face.key)
    n = int(summand.factor("angular").axis.shape[0])
    ng_plain = g.hand_energy_factor(n)
    moved = TensorSpace.of_axes(ng_plain, summand.factor("angular"), summand.factor("spatial"))
    view = np.random.default_rng(3).standard_normal(tuple(moved.shape))
    got = np.ascontiguousarray(net_current(moved, g.half_of(q, face)).apply(view))
    want = np.ascontiguousarray(g.hand_net_current(q, face.key, np.moveaxis(view, 1, 0)))
    if got.shape != want.shape or got.tobytes() != want.tobytes():
        pytest.fail("net_current of an <energy, angular, spatial> summand with ng == n is not the contraction over the angular slot")


def test_the_problem_holds_the_half_range_of_each_face() -> None:
    problem, _ = fx.sn_problem("box", 2)
    for face in problem.faces:
        if problem.half_range(face.key) != g.half_of(problem.quad, face):
            pytest.fail(f"problem.half_range({face.key!r}) is not half_range(q, axis_index, sign=sign)")


def _functions(path: Path, cls: str | None) -> list[str]:
    tree = ast.parse(path.read_text())
    if cls is None:
        return [n.name for n in tree.body if isinstance(n, ast.FunctionDef)]
    owner = next(n for n in ast.walk(tree) if isinstance(n, ast.ClassDef) and n.name == cls)
    return [n.name for n in owner.body if isinstance(n, ast.FunctionDef)]


def test_the_ast_walk_finds_the_scalar_flux_net_current() -> None:
    if "net_current" not in _functions(ROOT / "transport/fields/scalar_boundary_flux.py", "ScalarBoundaryFlux"):
        pytest.fail("the positive control failed: ScalarBoundaryFlux.net_current is not found")


@STEP4
def test_the_net_current_is_one_function_with_no_einsum_and_no_orientation_class_exists() -> None:
    if "net_current" in _functions(ROOT / "transport/fields/angular_boundary_flux.py", "AngularBoundaryFlux"):
        pytest.fail("AngularBoundaryFlux still defines net_current")
    path = ROOT / "numerics/trace.py"
    tree = ast.parse(path.read_text())
    funcs = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "net_current"]
    if len(funcs) != 1:
        pytest.fail(f"numerics/trace.py defines {len(funcs)} module-level net_current functions, expected 1")
    if any(isinstance(c, ast.Call) and getattr(c.func, "attr", getattr(c.func, "id", "")) == "einsum" for c in ast.walk(funcs[0])):
        pytest.fail("net_current's body calls einsum: a second contraction beside the angular retraction")
    classes, constructions = set(), []
    for p in ROOT.rglob("*.py"):
        if "derivations" in p.relative_to(ROOT).parts:
            continue
        t = ast.parse(p.read_text())
        classes |= {n.name for n in ast.walk(t) if isinstance(n, ast.ClassDef)}
        for fn in (n for n in ast.walk(t) if isinstance(n, ast.FunctionDef)):
            if any(isinstance(c, ast.Call) and getattr(c.func, "id", "") == "HalfRange" for c in ast.walk(fn)):
                constructions.append((p.name, fn.name))
    if "Orientation" in classes:
        pytest.fail("a class named Orientation exists")
    if {n for _, n in constructions} - {"half_range"}:
        pytest.fail(f"HalfRange( is called outside half_range: {sorted(set(constructions))}")


_COORD_PARTS = {"outflow", "inflow", "tangential"}


def _index_casts_of_a_half_range_coord(source: str) -> list[int]:
    """The lines of ``np.asarray(<expr>.<outflow|inflow|tangential>.indices, dtype=...)`` calls: the cast of a ``HalfRange``'s ``Coord`` that ``Coord.array()`` is."""
    lines = []
    for node in ast.walk(ast.parse(source)):
        if not (isinstance(node, ast.Call) and getattr(node.func, "attr", None) == "asarray" and node.args):
            continue
        first = node.args[0]
        if (
            isinstance(first, ast.Attribute)
            and first.attr == "indices"
            and isinstance(first.value, ast.Attribute)
            and first.value.attr in _COORD_PARTS
            and any(k.arg == "dtype" for k in node.keywords)
        ):
            lines.append(node.lineno)
    return lines


def test_the_coord_array_is_a_read_only_intp_array_of_its_indices() -> None:
    from orpheus.numerics.declaration import Coord

    coord = Coord(7, (1, 3, 6))
    array = coord.array()
    if array.dtype != np.intp or array.tolist() != [1, 3, 6] or array.flags.writeable:
        pytest.fail(f"Coord.array() is {array.dtype} {array.tolist()} writeable={array.flags.writeable}, expected a read-only intp array [1, 3, 6]")
    if Coord(4, ()).array().shape != (0,):
        pytest.fail("the array of the empty Coord is not of shape (0,)")


def test_no_consumer_casts_the_indices_of_a_half_range_coord_itself() -> None:
    planted = "import numpy as np\nx = np.asarray(half.outflow.indices, dtype=np.intp)\ny = np.asarray(a.b.tangential.indices, dtype=np.int64)\nz = np.asarray(rows, dtype=np.intp)\n"
    if _index_casts_of_a_half_range_coord(planted) != [2, 3]:
        pytest.fail("the positive control failed: the planted casts are not found by the walk")
    found = []
    for path in sorted(ROOT.rglob("*.py")):
        if path.name == "declaration.py":
            continue
        found += [f"{path.relative_to(ROOT)}:{n}" for n in _index_casts_of_a_half_range_coord(path.read_text())]
    if found:
        pytest.fail(f"{len(found)} casts of a half-range Coord's indices outside declaration.py, which Coord.array() spells: {found}")
