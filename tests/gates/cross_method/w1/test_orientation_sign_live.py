r"""G06h, the rows of the orientation of a face that are exact on any host (N06, spec 7.7 row G06h; D2, R2, R4; split from ``test_orientation_sign.py`` by N07).

``half_range(q, face.normal[0], sign=face.normal[1]).sign()`` is +1 on outflow, -1 on inflow, 0 on tangential for the four tangential rules; the covector ``sign * |c| w`` equals the outward ``c w`` BY VALUE
(``np.array_equal``) and byte for byte on the non-tangential rows (the two differ in the sign of zero on the tangential rows of a min face); the problem holds ``half_range(q, axis_index, sign=sign)`` of each face;
``ast``: no ``FunctionDef`` named ``net_current`` in class ``AngularBoundaryFlux``, exactly one at module level in ``numerics/trace.py`` with no ``einsum`` in its body (positive control:
``ScalarBoundaryFlux.net_current`` is found by the same walk), ``HalfRange(`` is called only inside ``half_range`` and no class named ``Orientation`` exists.

Two rows belong to the index arrays of a half-range's ``Coord`` (ruling W17): ``Coord.array()`` is a read-only ``intp`` array of the indices, and ``ast`` finds 0 calls of
``np.asarray(<expr>.outflow|inflow|tangential.indices, dtype=...)`` under ``orpheus/`` outside ``numerics/declaration.py`` (positive control: a planted source with two such casts and one other cast).

Exact on any host: no row loads a stored record or contracts a view. The sign and covector rows compare elementwise products of the quadrature's own arrays (one multiplication per element, no reduction, so no
summation order), the ``ast`` rows read parse trees, the ``Coord`` rows read an integer index array, and the half-range row compares two equal-by-construction values. The file is listed in the CI step
"The space algebra gates (W1)". The rows that compare a contraction byte for byte, which depends on the summation order of the host's numpy, are in ``test_orientation_sign.py``.
"""

from __future__ import annotations

import ast
from pathlib import Path

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _fixtures as fx, _trace_gate_fixtures as g

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_snapshot_harness.py")]

ROOT = Path(__file__).resolve().parents[4] / "orpheus"


@pytest.mark.parametrize("rule", g.RULES)
def test_the_sign_of_a_half_range_and_the_covector_equal_the_outward_cosine_weight(rule: str) -> None:
    from orpheus.numerics.tangential import half_range

    q = g.rule(rule)
    faces, _ = g.build_trace(g.cart2d(), q)
    for face in faces:
        sign = half_range(q, face.normal[0], sign=face.normal[1]).sign()
        c = face.normal[1] * np.asarray(q.mean_axis_cosine(face.normal[0]))
        if not np.array_equal(sign, np.sign(c).astype(np.int8)):
            pytest.fail(f"{rule} {face.key}: sign() is not +1 on outflow, -1 on inflow, 0 on tangential")
        covector = sign * g.hand_face_form(q, face.normal[0])
        outward = c * np.asarray(q.weights)
        if not np.array_equal(covector, outward):
            pytest.fail(f"{rule} {face.key}: sign * |c| w differs by value from the outward c w")
        live = c != 0.0
        if covector[live].tobytes() != outward[live].tobytes():
            pytest.fail(f"{rule} {face.key}: the non-tangential rows differ by bytes")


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
