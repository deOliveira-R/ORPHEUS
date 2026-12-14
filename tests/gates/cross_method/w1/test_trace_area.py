r"""N10c gates (7.11-c rows C1, C2, C5, C6, C7, C9, C12, C13, C14): the face area is in the trace form, and the leakage is the integral of the oriented current (R9, R20).

The trace inner product of a face is a surface integral: its face-spatial factor is the measure of the face cell, ``Diag(A_f)``, and its metric diagonal is ``(|c| w) * A_f`` per slot. The area the oracles
carry is a HAND statement from the raw edges and the coordinate system (``g_face_area``), never ``FaceSpec.measure`` and never the space under test. C2 is the witness that the two agree.

Rows: C1 the form is ``(|c| w) * A_f`` bytewise on every summand of the 25 SN problems; C2 ``FaceSpec.measure`` is the analytic area per kind; C5 the leakage reads the face measure; C6 the leakage admits only
its own face (typed, the summand read from the problem); C7 the face-moment refusal is one function with one call site; C9 the balance weights are the oriented trace form; C12 the three spellings of the oriented
current are one operator (two summation orders of it, agreeing to rounding); C13 the loss conserves through the trace form (no solve, no gauge, no reciprocity); C14 the operator-level reversal identity (no solve, no inverse).

Host-independence: bytes are asserted only where one rounding of a product of two doubles is read (C1, C2's per-kind leg, C13's second leg) or between two views of one body (C12 (b) against (c)); every other row is a
tolerance row with its derivation beside it. Mutations are in process (``orpheus.numerics.trace._face_summand``), never an edit of a tracked file.
"""

from __future__ import annotations

import ast
import functools
import inspect
import warnings
from pathlib import Path

import numpy as np
import pytest

from orpheus.numerics.eigenvalue import power_iteration
from orpheus.sn.solver import SNSolver
from orpheus.transport import phase_spaces
from orpheus.transport.fields.angular_boundary_flux import AngularBoundaryFlux
from tests.gates.cross_method.w1 import _trace_area_population as population, _trace_gate_fixtures as g
from tests.gates.sn._reversal_oracle import reversal_hand
from tests.gates.sn._test_helpers import g_face_area
from tests.gates.sn.operators import test_loss_kernel_gauge as gauge_rows
from tests.gates.transport._singular_loss_fixtures import dense_of

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_trace_metric_bytes.py")]

_EPS = float(np.finfo(float).eps)
_POPULATION = list(population.population())
_REPO = Path(__file__).resolve().parents[4]


def _area_over(area: np.ndarray, shape: tuple[int, ...]) -> np.ndarray:
    r"""The hand area broadcast against a face slot ``(ordinate, group, *cells[, moments])``."""
    return area.reshape((1, 1) + area.shape + (1,) * (len(shape) - 2 - area.ndim))


def _hand_diagonal(problem, face: str, shape: tuple[int, ...]) -> np.ndarray:
    r"""``(|c| w) * A_f`` of a face slot, flat in slot order: the hand cosine form of the quadrature times the hand area (one rounding of a product of two doubles)."""
    form = g.hand_flat_weight(problem.quad, face, shape).reshape(shape)
    return (form * _area_over(np.asarray(g_face_area(problem, face)), shape)).reshape(-1)


@pytest.mark.catches("ERR-130")
@pytest.mark.parametrize("name", _POPULATION)
@pytest.mark.verifies("spaces-trace-area-inner")
def test_the_trace_form_carries_the_area(name: str) -> None:
    r"""C1: each angular face summand of the 25 SN problems has ``metric_diagonal()`` bytes equal to the hand ``(|c| w) * g_face_area`` in slot order.

    Bytes: ``(|c| w) · A_f`` is one rounding of a product of two doubles, identical on any host. Population read from the list (not a typed census).
    Mutations (in process, ``_face_summand``): the counting form and ``A_f**2`` redden every non-slab problem (their area is not 1).
    """
    problem = population.population()[name]
    trace = problem.angular_trace
    for face in trace.summand_labels:
        summand = trace.summand(face)
        expected = _hand_diagonal(problem, face, tuple(summand.shape))
        flat = np.ascontiguousarray(summand.metric_diagonal()).reshape(-1)
        if flat.shape != expected.shape or flat.tobytes() != expected.tobytes():
            pytest.fail(f"{name} {face}: the metric diagonal is not (|c| w) * A_f, worst relative {np.max(np.abs(flat - expected) / np.max(np.abs(expected))):.3e}")


def _analytic_area(problem, face: str) -> np.ndarray:
    r"""The analytic area of a face cell, per kind, from the raw edges: slab 1; sphere ``4 pi R^2``; cylinder ``2 pi R`` per unit height; a box face the product of the transverse widths."""
    from orpheus.geometry import CoordSystem
    from orpheus.geometry.faces import face_normal

    axis, sign = face_normal(face)
    edges = [np.asarray(a.edges, dtype=float) for a in problem.axes]
    if problem.ndim == 1:
        radius = edges[0][0 if sign < 0 else -1]
        return np.asarray({CoordSystem.CARTESIAN: 1.0, CoordSystem.CYLINDRICAL: 2.0 * np.pi * radius, CoordSystem.SPHERICAL: 4.0 * np.pi * radius**2}[problem.coord])
    widths = [np.diff(e) for k, e in enumerate(edges) if k != axis]
    return np.multiply.outer(widths[0], widths[1]) if len(widths) == 2 else widths[0]


@pytest.mark.parametrize("name", _POPULATION)
def test_face_measure_is_the_analytic_area(name: str) -> None:
    r"""C2: ``FaceSpec.measure`` equals the hand area of ``g_face_area`` (bytes: the same sequence of IEEE multiplications, identical on any host) and the ANALYTIC area (``4 pi R^2``, ``2 pi R``, products of widths) to ``4 eps`` relative.

    On boxes ``g_face_area`` and ``trace_faces`` are the same ``np.multiply.outer`` of the transverse widths, so the box leg's teeth are the transverse-order mutants of the keff gate
    (``test_transverse_ordering_mutants_red_the_3d_vacuum_leg``); the 1-D arm (``4 pi r^2`` from the edges against the mesh's areas) is independent.
    """
    problem = population.population()[name]
    for spec in problem.faces:
        hand = np.asarray(g_face_area(problem, spec.key))
        measure = np.asarray(spec.measure)
        if hand.shape != measure.shape or hand.tobytes() != measure.tobytes():
            pytest.fail(f"{name} {spec.key}: FaceSpec.measure differs from the hand area")
        np.testing.assert_allclose(measure, _analytic_area(problem, spec.key), rtol=4 * _EPS, atol=0.0)


def _reversed_measure(measure: np.ndarray) -> np.ndarray:
    return measure[::-1]


@pytest.mark.parametrize("name", ["box2d.graded", "box3d"])
def test_the_leakage_reads_the_face_measure(name: str, monkeypatch: pytest.MonkeyPatch) -> None:
    r"""C5: a transverse-ordering mutant of ``trace_faces`` (the first transverse axis enumerated descending) moves keff and the leakage of the leaking box by more than ``1e-6`` relative: the leakage reads
    ``FaceSpec.measure`` through the trace form. The graded 2-D box and the 3-D box are the boxes whose widths are not palindromic (the non-square box has uniform widths, which the reversal cannot move).
    """
    from dataclasses import replace

    def solve():
        solver = SNSolver(population.leaking_problem(name), keff_tol=1e-10, flux_tol=1e-9, max_inner=2000, inner_tol=1e-12)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            outcome = power_iteration(solver, max_iter=2000)
        production = solver.compute_production_rate(outcome.flux_distribution)
        return float(outcome.keff), float(solver._boundary_leakage_rate(production))

    keff, leakage = solve()
    true_faces = phase_spaces.trace_faces
    monkeypatch.setattr(phase_spaces, "trace_faces", lambda mesh: tuple(replace(face, measure=_reversed_measure(face.measure)) for face in true_faces(mesh)))
    keff_mut, leakage_mut = solve()
    assert abs(keff_mut / keff - 1.0) > 1e-6 and abs(leakage_mut / leakage - 1.0) > 1e-6, (keff, keff_mut, leakage, leakage_mut)


def _solved(problem):
    r"""A solver of ``problem`` with the trace of a converged k-eigenvalue iteration (so ``_boundary_leakage_rate`` can be called)."""
    solver = SNSolver(problem, keff_tol=1e-8, flux_tol=1e-7, max_inner=2000, inner_tol=1e-10)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        power_iteration(solver, max_iter=500)
    return solver


def _swap_cases():
    r"""``(problem name or leaking name, leaking face, partner face)`` for every ordered pair of faces of equal trace shape on a problem that has a leaking face."""
    cases = []
    sources = {f"leaking.{n}": (lambda n=n: population.leaking_problem(n)) for n in population.leaking_builders()}
    sources |= {n: (lambda n=n: population.population()[n]) for n in _POPULATION if n.startswith(("keff.", "box2d."))}
    for label, build in sources.items():
        problem = build()
        shapes = {face: tuple(problem.angular_trace.summand(face).shape) for face in problem.angular_trace.summand_labels}
        for face, op in problem.bc.items():
            if op.return_fraction == 1.0:
                continue
            cases += [(label, face, other) for other in shapes if other != face and shapes[other] == shapes[face]]
    return cases


_SWAPS = _swap_cases()


@pytest.mark.parametrize("label,face,partner", _SWAPS, ids=[f"{a}:{b}<-{c}" for a, b, c in _SWAPS])
def test_the_leakage_admits_only_its_own_face(label: str, face: str, partner: str, monkeypatch: pytest.MonkeyPatch) -> None:
    r"""C6: the leakage's operand is admitted through ``domain.coordinates_of(trace.block(face))`` (the domain of the door's operator, read by ``bound_ends``) with the summand taken from ``self.problem.angular_trace``: the SWAP (``AngularBoundaryFlux.block``
    returning the partner face's block of equal shape) makes ``_boundary_leakage_rate`` raise ``ValueError``. At the base the hand spelling reads the view of the face it is told: the swap is accepted and returns a wrong
    leakage. Mutations: the operand stripped to ``.values``, ``summand = block.space``, the hand ``* face_area`` back (the ``ast`` row below).
    """
    problem = population.population()[label] if label in population.population() else population.leaking_problem(label.removeprefix("leaking."))
    solver = _solved(problem)
    original = AngularBoundaryFlux.block
    monkeypatch.setattr(AngularBoundaryFlux, "block", lambda self, key: original(self, partner if key == face else key))
    with pytest.raises(ValueError):
        solver._boundary_leakage_rate(1.0)


def _tree(function) -> ast.AST:
    return ast.parse(inspect.getsource(function).replace("\n    ", "\n", 0).lstrip() if False else __import__("textwrap").dedent(inspect.getsource(function)))


def test_the_leakage_reads_the_summand_from_the_problem_and_builds_no_pairing() -> None:
    r"""C6 (``ast``): ``SNSolver._boundary_leakage_rate`` reads the oriented current through the method space's keyed door ``net_current(face)`` (which pairs the problem's own summand with the face's own half-range; never read off the operand), spells no half-range, constructs no ``DualPairing`` and names neither ``face_area`` nor ``face_measures``;
    its admission is ``coordinates_of`` of the face's block."""
    tree = _tree(SNSolver._boundary_leakage_rate)
    names = {node.id for node in ast.walk(tree) if isinstance(node, ast.Name)} | {node.attr for node in ast.walk(tree) if isinstance(node, ast.Attribute)}
    assert not names & {"DualPairing", "face_area", "face_measures"}, names & {"DualPairing", "face_area", "face_measures"}
    text = inspect.getsource(SNSolver._boundary_leakage_rate)
    assert "method.net_current(" in text and "block.space" not in text and "half_range" not in text and "angular_trace.summand(" not in text  # the pair is made by the method space's keyed door (R30)
    assert "coordinates_of(" in text and ".block(" in text


def _calls(tree: ast.AST, name: str) -> list[ast.Call]:
    return [n for n in ast.walk(tree) if isinstance(n, ast.Call) and (getattr(n.func, "id", None) == name or getattr(n.func, "attr", None) == name)]


def test_the_face_moment_refusal_is_the_one_declared_edge() -> None:
    r"""C7: ``require_cell_average_face(face, summand)`` raises ``NotImplementedError`` on a linear-discontinuous summand (factors angular, energy, spatial, moments) and not on the diamond-difference one; it is
    called at ONE site, ``cell_average_net_current`` (before its ``net_current`` call), which the keyed doors of the method space read for the leakage and for the covector; ``_balance_weights`` on an LD problem raises through it; and
    ``net_current`` itself does NOT refuse (the trace-record population calls it on 4 of 4 LD fixtures). The tag is read by the ledger gate ``test_elegance_debt_is_tagged``.
    """
    from orpheus.numerics.trace import net_current, require_cell_average_face
    from orpheus.sn.operators.loss_kernel_gauge import _balance_weights
    from orpheus.transport.spatial.linear_discontinuous import LinearDiscontinuous

    mesh, q = g.cart2d(), g.rule("level_symmetric(4)")
    _, dd = g.build_trace(mesh, q, "DD")
    faces, ld = g.build_trace(mesh, q, "LD")
    face = faces[0].key
    assert ld.summand(face).labels == ("angular", "energy", "spatial", "moments")
    require_cell_average_face(face, dd.summand(face))
    with pytest.raises(NotImplementedError):
        require_cell_average_face(face, ld.summand(face))
    net_current(ld.summand(face), g.half_of(q, faces[0]))  # the refusal is not in net_current
    from orpheus.sn.mesh.method_space import SNMethodSpace

    with pytest.raises(NotImplementedError):
        SNMethodSpace(mesh, q, faces, g.scheme("LD")).net_current(face)  # the keyed door of the leakage refuses it
    with pytest.raises(NotImplementedError):
        _balance_weights(gauge_rows._mesh((3, 4), [(gauge_rows._R, gauge_rows._R)] * 2, scheme=LinearDiscontinuous()))

    def scope(path: str, qualname: str):
        module = ast.parse((_REPO / path).read_text())
        parts = qualname.split(".")
        node: ast.AST = module
        for part in parts:
            node = next(n for n in ast.walk(node) if isinstance(n, (ast.FunctionDef, ast.ClassDef)) and n.name == part)
        return node

    node = scope("orpheus/numerics/trace.py", "cell_average_net_current")
    refusal, current = _calls(node, "require_cell_average_face"), _calls(node, "net_current")
    assert len(refusal) == 1 and len(current) == 1 and refusal[0].lineno < current[0].lineno, ([c.lineno for c in refusal], [c.lineno for c in current])
    covector = scope("orpheus/numerics/trace.py", "oriented_current_covector")
    assert not _calls(covector, "cell_average_net_current") and not _calls(covector, "require_cell_average_face")  # a function of the operator: nothing to refuse
    sites = [p for p in (_REPO / "orpheus").rglob("*.py") if any(_calls(ast.parse(p.read_text()), "require_cell_average_face"))]
    assert sorted(p.name for p in sites) == ["trace.py"], sites


@pytest.mark.parametrize("name", _POPULATION)
def test_balance_weights_are_the_oriented_trace_form(name: str) -> None:
    r"""C9: the trace half of ``_balance_weights`` equals the hand ``-(Ω·n_f) w_n g_face_area`` on the 25 fixtures (the telescoping of the cell balances into the net face current).

    The 1-D curvilinear problems differ from the counting reading by exactly the area (44.4, 10.9, 200, 36.7 by kind); the d >= 2 problems agree to 1.9e-16 (13 of 21 bytewise). Tolerance ``4 eps`` relative to
    the largest weight. Mutations: area 1 in 1-D; the sign dropped.
    """
    from orpheus.sn.operators.loss_kernel_gauge import _balance_weights

    problem = population.population()[name]
    trace = problem.angular_trace
    n_bulk = int(np.prod(problem.full_field_space.summand("bulk").shape))
    weights = np.asarray(_balance_weights(problem))[n_bulk:]
    hand = np.zeros(trace.n_coordinates)
    cosines = {face: row for face, row in zip(trace.summand_labels, __import__("tests.gates.sn._test_helpers", fromlist=["face_omega_dot_n"]).face_omega_dot_n(problem))}
    quad_weights = np.asarray(problem.quad.weights, dtype=float)
    for face, slot in trace.layout.blocks.items():
        area = np.asarray(g_face_area(problem, face))
        lead = (slice(None),) + (None,) * (len(slot.shape) - 1)
        hand[slot.region] = np.broadcast_to(-(cosines[face] * quad_weights)[lead] * _area_over(area, slot.shape), slot.shape).ravel()
    assert np.max(np.abs(weights - hand)) <= 4 * _EPS * np.max(np.abs(hand)), (name, np.max(np.abs(weights - hand)) / np.max(np.abs(hand)))


def _kernel_dimension_rows():
    return [row for row in gauge_rows._SINGULAR]


@pytest.mark.parametrize("label,cells,bcs,kwargs", gauge_rows._SINGULAR, ids=[row[0] for row in gauge_rows._SINGULAR])
def test_the_balance_weights_keep_the_kernel_dimension(label, cells, bcs, kwargs) -> None:
    r"""C9 (kernel leg): the kernel dimension of the gauge rows is the combinatorial law's, whatever the weights' area (``predicted_kernel_dimension`` builds nothing)."""
    from orpheus.sn.operators.loss_kernel_gauge import predicted_discretization_kernel
    from tests.gates.sn.operators._kernel_dimension import predicted_kernel_dimension

    problem = gauge_rows._mesh(cells, bcs, **kwargs)
    assert predicted_discretization_kernel(problem).dimension == predicted_kernel_dimension(problem)


def _faces_of(problem):
    return [(face, problem.angular_trace.summand(face), problem.method_space.half_range(face)) for face in problem.angular_trace.summand_labels]


@pytest.mark.parametrize("name", _POPULATION)
def test_the_oriented_current_is_one_operator_read_three_ways_and_the_readings_agree(name: str) -> None:
    r"""C12: per face, (a) the leakage's value ``F = integral.evaluate(N x)``, (b) the covector read ``Σ J_f · x`` with ``J_f = oriented_current_covector(N)``, (c) minus the gauge's trace half of ``_balance_weights``.
    (b) and (c) are bytes (the gauge half IS the covector read); (a) equals (b) to ``2 γ_{n+2} Σ|terms|`` on random operands (the two reduce in different orders). A mutation of ``net_current``'s sign moves the three together
    and keeps THIS row green by design (one operator); C3 and C11 redden it.
    """
    from orpheus.numerics.trace import net_current, oriented_current_covector
    from orpheus.sn.operators.loss_kernel_gauge import _balance_weights

    problem = population.population()[name]
    rng = np.random.default_rng(11)
    n_bulk = int(np.prod(problem.full_field_space.summand("bulk").shape))
    balance = np.asarray(_balance_weights(problem))[n_bulk:]
    trace = problem.angular_trace
    for face, summand, half in _faces_of(problem):
        current = net_current(summand, half)
        covector = np.asarray(oriented_current_covector(current).values)
        slot = trace.layout.blocks[face]
        if balance[slot.region].tobytes() != (-covector).reshape(-1).tobytes():
            pytest.fail(f"{name} {face}: the gauge's trace half is not minus the covector read, byte for byte")
        operand = rng.standard_normal(summand.shape)
        value = current.codomain.integral.evaluate(current.codomain.member(np.asarray(current.apply(operand))))
        terms = covector * operand
        bound = 2 * (terms.size + 2) * _EPS * float(np.sum(np.abs(terms)))
        assert abs(value - float(np.sum(terms))) <= bound, (name, face, value, float(np.sum(terms)), bound)


_REVERSAL_ROWS = [("uniform", 1.0, 2), ("graded1.5", 1.5, 2), ("graded2.0", 2.0, 2), ("graded1.5_LS4", 1.5, 4)]


def _dense_loss(problem) -> np.ndarray:
    system, template = gauge_rows._loss_system(problem)
    return dense_of(lambda e: gauge_rows._apply_loss(system, template, e), template.to_flat().size)


def _closed_box(stretch: float, order: int, c: float):
    from orpheus.numerics.quadrature import Quadrature

    return gauge_rows._mesh((3, 4), [(gauge_rows._R, gauge_rows._R)] * 2, c=c, ng=1, quad=Quadrature.level_symmetric(sn_order=order), stretch=stretch)


@pytest.mark.catches("ERR-130")
@pytest.mark.parametrize("label,stretch,order", _REVERSAL_ROWS, ids=[r[0] for r in _REVERSAL_ROWS])
@pytest.mark.verifies("spaces-trace-area-conservation")
@pytest.mark.verifies("spaces-trace-area-inner")
def test_the_loss_conserves_through_the_trace_form(label: str, stretch: float, order: int) -> None:
    r"""C13 (row K): on the closed Cartesian boxes of the S15b population at ``c = 1``, the metric-free conservation covector ``w = [V w ; −σ |c| w A_f]``, built by hand from the raw edges, annihilates the dense loss:
    ``|wᵀA| / (|w| |A|_2)`` at most ``4 eps`` (the spectral norm of A; the loss has no metric; readings at the unit tip 8.9e-18 to 3.1e-17 with the area, 3.3e-2 to 6.5e-2 without); AND the trace metric diagonal equals ``|w_trace|`` bytewise (the form the
    operator's own balance induces). It witnesses the trace form; it does NOT say which gauged member is right (that follows from the dense G-projection of P2 and the reciprocity of S15d).
    Mutations: the covector without the area (red on the first leg); the counting form in ``_face_summand`` (red on the second leg).
    """
    problem = _closed_box(stretch, order, 1.0)
    hand = reversal_hand(problem)
    covector = np.concatenate([hand.bulk_weight, -hand.sigma * hand.cosine * hand.area])
    loss = _dense_loss(problem)
    assert covector.size == loss.shape[0]
    defect = np.linalg.norm(covector @ loss) / (np.linalg.norm(covector) * np.linalg.norm(loss, 2))
    assert defect <= 4 * _EPS, defect
    form = np.asarray(problem.angular_trace.metric_diagonal())
    assert form.tobytes() == np.abs(hand.cosine * hand.area).tobytes(), np.max(np.abs(form - hand.cosine * hand.area))


@pytest.mark.catches("ERR-130")
@pytest.mark.verifies("spaces-trace-area-green")
def test_the_adjoint_reverses_the_operator() -> None:
    r"""C14 (row O): the operator-level reversal identity ``A^H T = T' A`` on the graded ``(3,4)`` LS2 box at ``c = 0.9``, with ``A^H = G^-1 A^T G`` (production's ``G``), ``T`` equal to ``P`` on the bulk and ``−σP`` on the
    trace (the unknowns) and ``T'`` equal to ``P`` on the bulk and ``+σP`` on the trace (the equations): ``‖A^H T − T' A‖ / ‖A‖`` at most ``64 eps``. No solve, no inverse, no gauge. It turns the step of the #636 proof
    "the adjoint lands on ``S P`` of the forward member" from a premise into a consequence. The other three trace signs for ``T'`` read 0.15 to 0.44 (the control below asserts each is above ``1e-3``).
    """
    problem = _closed_box(1.5, 2, 0.9)
    hand = reversal_hand(problem)
    loss = _dense_loss(problem)
    metric = np.concatenate([np.asarray(problem.full_field_space.summand("bulk").metric_diagonal(), float).ravel(), np.asarray(problem.angular_trace.metric_diagonal(), float)])
    if np.any(metric <= 0.0):
        raise ValueError("the control needs a strictly positive metric on this box")
    adjoint = (loss.T * metric[None, :]) / metric[:, None]
    n = loss.shape[0]

    def reversal(trace_sign: np.ndarray) -> np.ndarray:
        matrix = np.zeros((n, n))
        matrix[np.arange(n), hand.perm] = 1.0
        matrix[hand.n_bulk:] *= trace_sign[:, None]
        return matrix

    unknown = reversal(-hand.sigma)
    scale = np.linalg.norm(loss)
    defect = np.linalg.norm(adjoint @ unknown - reversal(hand.sigma) @ loss) / scale
    assert defect <= 64 * _EPS, defect
    for control in (np.ones_like(hand.sigma), -np.ones_like(hand.sigma), -hand.sigma):
        assert np.linalg.norm(adjoint @ unknown - reversal(control) @ loss) / scale > 1e-3
