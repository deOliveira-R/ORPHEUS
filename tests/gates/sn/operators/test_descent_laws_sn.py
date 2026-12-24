r"""W2a unit A5b, G5s: on the transport and SN classes each descent law equals the exact test.

``A : V → W`` descends to the quotient by the form's kernel iff :math:`P_W A (I - P_V) = 0`. A law answers from the operator's structure; the exact test
(``operator._probe``) answers by application. Every node of the loss, the production, both sides of both splittings, their inverses and the moment-domain bindings is
read on three cylinders and three two-dimensional problems whose trace has a kernel. Where a law speaks the two agree, and the exact test decided. Each law's premise is
broken once, and there the exact test reads a leak and the law does not claim a descent.

Stabiliser: these rows cannot see a law that is right on every problem here and wrong on a bulk form with a kernel (none of these has one); that premise is the
``reads_bulk_alone`` row on a planted space.
"""

from __future__ import annotations

import dataclasses
from functools import cache

import numpy as np
import pytest

from orpheus.geometry import CoordSystem, Domain
from orpheus.geometry.face import Face
from orpheus.mesh import CellsByCount, Mesh2D, Mesher
from orpheus.numerics import metric
from orpheus.numerics import operator as O
from orpheus.numerics.declaration import Coord
from orpheus.numerics.elementary_operators import TraceRestrictionOperator
from orpheus.numerics.identification import WHOLE
from orpheus.numerics.quadrature import Quadrature
from orpheus.numerics.space import TensorSpace
from orpheus.sn import solver as X
from orpheus.sn.operators.boundary import SNBoundaryOperator
from orpheus.sn.operators.streaming import StreamingCollisionOperator
from orpheus.sn.operators.sweep_operator import SweepOperator
from orpheus.sn.problem import SNProblem
from orpheus.sn.splitting import Splitting, resolve_schedule
from orpheus.transport.boundary_conditions import WallCondition
from orpheus.transport.fields.angular_boundary_flux import AngularBoundaryFlux
from orpheus.transport.fields.angular_boundary_source_sink import AngularBoundarySourceSink
from orpheus.transport.fields.angular_flux import AngularFlux
from orpheus.transport.fields.angular_source_sink import AngularSourceSink
from orpheus.transport.fields.radial_characteristic_boundary_flux import RadialCharacteristicBoundaryFlux
from orpheus.transport.fields.radial_characteristic_boundary_source_sink import RadialCharacteristicBoundarySourceSink
from orpheus.transport.fields.radial_characteristic_interior_flux import RadialCharacteristicInteriorFlux
from orpheus.transport.fields.radial_characteristic_interior_source_sink import RadialCharacteristicInteriorSourceSink
from orpheus.transport.full_field import FullField
from orpheus.transport.operators.multiplication_operator import MultiplicationOperator
from orpheus.transport.spatial.linear_discontinuous import LinearDiscontinuous
from tests._harness import operator_ends as OE
from tests.gates._exterior import conditions_for
from tests.gates.numerics.test_canonical_maps import V, _fixtures
from tests.gates.sn.operators import test_g_adjoint_reciprocity as G
from tests.gates.sn.operators.test_loss_transpose_solve import _cyl_degenerate, _fresh_source, _loss

pytestmark = pytest.mark.foundation

_VACUUM = {0: WallCondition.vacuum()}
_SCHEDULES = ("jacobi", "gauss_seidel")


def _cylinder(cells: int, order: int = 1) -> SNProblem:
    mesh = Mesher(Domain.cylinder((0.0, 0.3, 0.8, 1.0), (0, 1, 0), outer=0)).partition(CellsByCount.uniform_width(cells)).mesh
    return SNProblem(mesh, Quadrature.folded_product(n_mu=4, n_phi=6), G._balanced_2g_mixtures(), scattering_order=order, boundary_conditions=conditions_for(mesh, _VACUUM))


def _cylinder_degenerate() -> SNProblem:
    mesh = Mesher(Domain.cylinder((0.0, 1.0), (0,), outer=0)).partition(CellsByCount.uniform_width(4)).mesh
    mixtures = {0: G._balanced_2g_mixtures()[0]}
    return SNProblem(mesh, Quadrature.folded_product(n_mu=2, n_phi=6), mixtures, scattering_order=1, boundary_conditions=conditions_for(mesh, _VACUUM))


def _linear_discontinuous() -> SNProblem:
    faces = (Face(0, -1), Face(0, 1), Face(1, -1), Face(1, 1))
    mesh = Mesh2D(edges_x=np.linspace(0.0, 2.0, 4), edges_y=np.array([0.0, 1.0, 1.5]), mat_map=np.array([[0, 1], [1, 0], [0, 0]]), coord=CoordSystem.CARTESIAN, face_roles={f: 0 for f in faces})
    return SNProblem(mesh, Quadrature.product(4, 4), G._balanced_2g_mixtures(), scheme=LinearDiscontinuous(), scattering_order=1, boundary_conditions=conditions_for(mesh, _VACUUM))


_PROBLEMS = {
    "cylinder 1": lambda: _cylinder(1),
    "cylinder 3": lambda: _cylinder(3),
    "cylinder degenerate": _cylinder_degenerate,
    "box vacuum": lambda: G._cart2d_product44_problem("vacuum", G._balanced_2g_mixtures(), scattering_order=1),
    "box reflective": lambda: G._cart2d_product44_problem("reflective", G._balanced_2g_mixtures(), scattering_order=1),
    "box LD": _linear_discontinuous,
}


@cache
def _problem(name: str) -> SNProblem:
    return _PROBLEMS[name]()


def _nodes(problem: SNProblem) -> "list[tuple[str, O.LinearOperator]]":
    """Every operator object of the loss, the production, both splittings' sides, their parts and their inverses, each once."""
    system = problem.system
    seen: dict[int, tuple[str, O.LinearOperator]] = {}

    def add(op: O.LinearOperator, path: str) -> None:
        if id(op) in seen:
            return
        seen[id(op)] = (path, op)
        for i, part in enumerate(op.operands):
            add(part, f"{path}/{i}")
        if op.is_invertible and not isinstance(op, O.InverseWrapMixin):
            try:
                inverse = op.inverse()
            except (np.linalg.LinAlgError, ValueError):
                # A dense materialisation of the loss, the production or a lagged grid: singular on the trace kernel, or not materialisable under linear discontinuous. There is no such node.
                return
            add(inverse, f"{path}^-1")

    add(system.loss, "loss")
    add(system.production, "production")
    for schedule in _SCHEDULES:
        splitting = Splitting.from_schedule(system, resolve_schedule(problem, schedule))
        add(splitting.implicit, f"M({schedule})")
        for k, lagged in enumerate(splitting.explicit):
            add(lagged, f"N({schedule}){k}")
    return list(seen.values())


def _singular(op: O.LinearOperator) -> bool:
    return op.domain is not None and op.codomain is not None and op.domain.kernel_basis().shape[1] > 0


_SOURCE_TWIN = {
    AngularFlux: AngularSourceSink,
    AngularBoundaryFlux: AngularBoundarySourceSink,
    RadialCharacteristicInteriorFlux: RadialCharacteristicInteriorSourceSink,
    RadialCharacteristicBoundaryFlux: RadialCharacteristicBoundarySourceSink,
}


def _as_source(x):
    """A flux-role composite read as the source composite with the same values, block by block: what an inverse takes."""
    if (twin := _SOURCE_TWIN.get(type(x))) is not None:  # first: a face field has blocks of its own
        return twin(values=x.values, space=x.space)
    if hasattr(x, "blocks"):
        return x.with_blocks(tuple(_as_source(block) for block in x.blocks))
    return x


def _exact(op: O.LinearOperator) -> str:
    """The exact test; where the probe's flux-role member is not what the node takes (an inverse takes a source), the same test fed source-role columns."""
    verdict = O._probe(op, op.domain, op.domain.kernel_basis(), WHOLE)
    if verdict is not O.DescentVerdict.UNDECIDED:
        return verdict.value
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(O, "_input_forms", lambda space: iter([lambda x: _as_source(space.member(x))]))
        return O._probe(op, op.domain, op.domain.kernel_basis(), WHOLE).value


@pytest.mark.parametrize("name", _PROBLEMS)
def test_g5s_every_node_with_a_law_agrees_with_the_exact_test_which_decided(name: str) -> None:
    answered, disagreeing, unreadable = [], [], []
    for path, op in _nodes(_problem(name)):
        if not _singular(op) or (law := op.descends_by_law(WHOLE)) is None:
            continue
        answered.append(type(op).__name__)
        if (exact := _exact(op)) == "undecided":
            unreadable.append((path, type(op).__name__))
        elif exact != law.value:
            disagreeing.append((path, type(op).__name__, law.value, exact))
    assert disagreeing == []
    # Under linear discontinuous the fission gather refuses a moment axis, so no test can apply the fission or the production; every other node with a law is read.
    assert unreadable == ([("production", "CoupledOperator"), ("production/0", "FissionOperator")] if name == "box LD" else [])
    required = {"StreamingOperator", "SweepOperator", "SNBoundaryOperator", "ScatteringOperator", "N2NOperator", "FissionOperator", "MultiplicationOperator", "StreamingCollisionOperator", "OperatorSum"}
    assert required <= set(answered), sorted(required - set(answered))
    if name.startswith("cylinder"):
        assert {"CoupledOperator", "CoupledSubstitutionOperator"} <= set(answered), sorted(set(answered))


_MOMENT_PROBLEMS = {
    "cylinder P0": lambda: _cylinder(3, order=0),
    "box reflective P0": lambda: G._cart2d_product44_problem("reflective", G._balanced_2g_mixtures(), scattering_order=0),
    "cylinder P1": lambda: _problem("cylinder 3"),
    "box reflective P1": lambda: _problem("box reflective"),
    "box LD P1": lambda: _problem("box LD"),
}


@pytest.mark.parametrize("name", _MOMENT_PROBLEMS)
def test_g5s_the_moment_domain_bindings_descend_read_on_typed_composites(name: str) -> None:
    """Their domain mints no member, so the exact test cannot feed them: the composite is built here and its image read.

    At scattering order 0 the moment bulk of each has no kernel and the law decides all three. At order 1 the moment head of scattering and (n,2n) has dead slots, so the bulk rule is silent on those two and they read UNDECIDED; their image of every kernel vector is read here by hand.
    """
    problem = _MOMENT_PROBLEMS[name]()
    proven = []
    for term in ("scattering", "n2n", "fission"):
        whole = getattr(problem.system.factors, term)
        moment = whole.on_moment_domain()
        space, codomain = whole.domain, moment.codomain
        assert moment.domain.kernel_basis().shape[1] > 0
        singular_bulk = moment.domain.summand("bulk").kernel_basis().shape[1] > 0
        law = moment.descends_by_law(WHOLE)
        assert (law is None) == singular_bulk, (term, law)
        assert singular_bulk == (name.endswith("P1") and term != "fission"), term
        if law is None:
            # the sum mints no member (#788, closed by the typed carrier of W3), so the exact test cannot feed it: the verdict is
            # UNDECIDED, and the reading below is the hand one, taken through the composite built here
            assert O.descent_verdict(moment, WHOLE) is O.DescentVerdict.UNDECIDED, term
        else:
            proven.append(term)
            assert law.value == "descends"
        if (name, term) == ("box LD P1", "fission"):
            continue  # the gather of this binding refuses a moment axis, so there is no image to read
        kernel_out = codomain.kernel_basis()
        for column in space.kernel_basis().T:
            x = space.member(column / np.abs(column).max())
            y = np.asarray(codomain.coordinates_of(moment.apply(FullField(interior=whole.flux_analysis.apply(x.interior), boundary=x.boundary))), float)
            assert float(np.abs(y - kernel_out @ (kernel_out.T @ y)).max()) == 0.0, term
    assert proven == (["fission"] if name.endswith("P1") else ["scattering", "n2n", "fission"])


class _Leak(O.LinearOperator):
    """``I + e_live f^T`` in coordinates, typed in and out, with its exact inverse: it sends the direction ``f`` to a live slot."""

    def __init__(self, space, live: int, f: np.ndarray) -> None:
        self.space, self.live, self.f = space, live, f

    domain = property(lambda self: self.space)
    codomain = property(lambda self: self.space)
    is_invertible = True
    is_adjointable = False

    def _act(self, x, sign: float):
        v = np.array(self.space.coordinates_of(x), float)
        v[self.live] += sign * float(self.f @ v)
        return self.space.member(v)

    def apply(self, x):
        return self._act(x, 1.0)

    def solve(self, b):
        return self._act(b, -1.0)

    def inverse(self):
        return O.InverseOperator(self)


@pytest.mark.parametrize("name", ["cylinder 3", "box reflective", "box LD"])
def test_g5s_an_inverse_of_a_word_with_a_leaking_factor_gets_no_law(name: str) -> None:
    """``Y @ (L+C)`` with ``Y`` leaking, and ``(L+C) @ X`` with ``X`` leaking on a direction the sweep never returns: the law says nothing, the exact test reads the two apart.

    Such a direction exists on the two-dimensional problems; on a cylinder the sweep returns every kernel direction, so there only the first word is posed, and that is asserted.
    """
    loss = _problem(name).system.factors.streaming_collision
    space, kernel = loss.domain, loss.domain.kernel_basis()
    live = space.slice_of("bulk").start
    sweep = loss.inverse()
    returned = np.stack([np.asarray(space.coordinates_of(sweep.apply(space.member(r))), float) for r in kernel.T], 1)
    u, s, _ = np.linalg.svd(kernel.T @ returned)
    assert sweep.descends_by_law(WHOLE) is O.DescentVerdict.DESCENDS  # the unperturbed inverse is proven, so the silence below is the word's
    after = (_Leak(space, live, kernel[:, 0]) @ loss).inverse()
    assert after.descends_by_law(WHOLE) is None and _exact(after) == "leaks"
    never_returned = int((s < 1e-10).sum())
    if name.startswith("cylinder"):
        assert never_returned == 0
        return
    assert never_returned > 0
    before = (loss @ _Leak(space, live, kernel @ u[:, -1])).inverse()
    assert before.descends_by_law(WHOLE) is None and _exact(before) == "descends"


@pytest.mark.parametrize("build", ["box vacuum", "box LD"])
def test_g5s_one_tangential_streaming_coefficient_of_1e_13_voids_the_streaming_law(build: str) -> None:
    problem = _PROBLEMS[build]()
    face = Face(0, -1)
    ordinate = problem.half_range(face).tangential.indices[0]
    axes = [np.array(a) for a in problem._streaming_axes]
    axes[0][ordinate, :] = 1e-13 * axes[0].max()
    problem._streaming_axes = tuple(axes)
    loss = problem.system.factors.streaming_collision
    intact = _PROBLEMS[build]().system.factors.streaming_collision
    for op in (intact.streaming, intact, intact.inverse()):
        assert op.descends_by_law(WHOLE) is O.DescentVerdict.DESCENDS, type(op).__name__
    for op in (loss.streaming, loss, loss.inverse()):
        assert op.descends_by_law(WHOLE) is None and _exact(op) == "leaks", type(op).__name__


def _enlarge(problem: SNProblem, half: str, monkeypatch: pytest.MonkeyPatch) -> None:
    """One more kernel slot on the last face, on an ordinate of its ``half`` range: what a zero weight on a crossing ordinate would do."""
    trace = problem.system.factors.streaming_collision.domain.summand("trace")
    face = trace.summand_labels[-1]
    target = trace.summand(face)
    ordinate = getattr(problem.half_range(face), half).indices[0]
    declared_on, basis_on = TensorSpace.kernel_on, TensorSpace.kernel_basis_on

    def enlarged(space, on):
        kernel = declared_on(space, on)
        if space is not target:
            return kernel
        slot = np.zeros(space.shape, dtype=bool)
        slot[ordinate] = True
        return Coord(kernel.n, tuple(sorted(set(kernel.indices) | set(np.flatnonzero(slot.ravel()).tolist()))))

    def basis(space, on):
        return np.eye(space.n_coordinates)[:, enlarged(space, on).array()] if space is target else basis_on(space, on)

    monkeypatch.setattr(TensorSpace, "kernel_on", enlarged)
    monkeypatch.setattr(TensorSpace, "kernel_basis_on", basis)


@pytest.mark.parametrize("name", ["cylinder 3", "box reflective"])
def test_g5s_an_inflow_slot_in_the_kernel_voids_the_streaming_and_sweep_laws(name: str, monkeypatch: pytest.MonkeyPatch) -> None:
    """The walks read the inflow ordinates of a face, so the exact test reads a leak where the laws say nothing."""
    problem = _PROBLEMS[name]()
    loss = problem.system.factors.streaming_collision
    for op in (loss.streaming, loss, loss.inverse()):
        assert op.descends_by_law(WHOLE) is O.DescentVerdict.DESCENDS, type(op).__name__
    _enlarge(problem, "inflow", monkeypatch)
    for op in (loss.streaming, loss, loss.inverse()):
        assert op.descends_by_law(WHOLE) is None and _exact(op) == "leaks", type(op).__name__


@pytest.mark.parametrize("name", ["cylinder 3", "box reflective"])
def test_g5s_an_outflow_slot_in_the_kernel_voids_the_boundary_law(name: str, monkeypatch: pytest.MonkeyPatch) -> None:
    """The boundary operator consumes outflow ordinates. The cylinder's walls are vacuum, whose action is zero, so there the exact test reads no leak."""
    problem = _PROBLEMS[name]()
    boundary = problem.system.factors.boundary
    reflecting = Splitting.from_schedule(problem.system, resolve_schedule(problem, "gauss_seidel")).implicit.inverse()
    for op in (boundary, reflecting):
        assert op.descends_by_law(WHOLE) is O.DescentVerdict.DESCENDS, type(op).__name__
    _enlarge(problem, "outflow", monkeypatch)
    assert boundary.descends_by_law(WHOLE) is None and reflecting.descends_by_law(WHOLE) is None
    assert _exact(boundary) == ("leaks" if name == "box reflective" else "descends")


@pytest.mark.parametrize("name", ["box vacuum", "box reflective"])
def test_g5s_a_sweep_walking_a_second_representation_object_gets_no_law(name: str, monkeypatch: pytest.MonkeyPatch) -> None:
    loss = _PROBLEMS[name]().system.factors.streaming_collision
    sweep = loss.inverse()
    assert sweep.descends_by_law(WHOLE) is not None
    representation = loss.loss_representation
    assert representation is loss.streaming.loss_representation
    second = dataclasses.replace(representation)
    monkeypatch.setattr(type(loss), "loss_representation", property(lambda self: second))
    assert sweep.descends_by_law(WHOLE) is None


def test_g5s_the_bulk_rule_is_silent_where_the_bulk_form_has_a_kernel() -> None:
    from orpheus.numerics.direct_sum import DirectSumSpace
    from orpheus.transport.operators.lift import reads_bulk_alone

    definite, singular = OE._space1(OE.W_FULL), OE._space1(OE.W_SING)
    assert reads_bulk_alone(DirectSumSpace.of(bulk=definite, trace=singular), WHOLE).value == "descends"
    assert reads_bulk_alone(DirectSumSpace.of(bulk=singular, trace=definite), WHOLE) is None


# ── G4w (W2a A5b stage 5): the door applies nothing on a production adjoint solve ────────────────────────────────────────


def _box(cells: tuple[int, int], order: int):
    faces = (Face(0, -1), Face(0, 1), Face(1, -1), Face(1, 1))
    mesh = Mesh2D(edges_x=np.linspace(0.0, 2.0, cells[0] + 1), edges_y=np.linspace(0.0, 1.5, cells[1] + 1), mat_map=np.add.outer(np.arange(cells[0]), np.arange(cells[1])) % 2, coord=CoordSystem.CARTESIAN, face_roles={f: 0 for f in faces})
    return mesh, Quadrature.product(4, 4), order


def _ring(cells: int, order: int):
    mesh = Mesher(Domain.cylinder((0.0, 0.3, 0.8, 1.0), (0, 1, 0), outer=0)).partition(CellsByCount.uniform_width(cells)).mesh
    return mesh, Quadrature.folded_product(n_mu=4, n_phi=6), order


_ADJOINT_EIGEN = {
    **{f"cylinder {n} cells P{order}": (lambda n=n, order=order: _ring(n, order)) for n in (3, 12) for order in (0, 1)},
    **{f"box {nx}x{ny} P{order}": (lambda nx=nx, ny=ny, order=order: _box((nx, ny), order)) for nx, ny in ((4, 6), (16, 16)) for order in (0, 1)},
}


def _count_probes(monkeypatch: pytest.MonkeyPatch) -> list:
    calls: list = []
    real = O._probe

    def probe(*args):
        calls.append(type(args[0]).__name__)
        return real(*args)

    monkeypatch.setattr(O, "_probe", probe)
    return calls


@pytest.mark.parametrize("name", _ADJOINT_EIGEN)
def test_g4w_a_production_adjoint_eigen_solve_runs_no_exact_test(name: str, monkeypatch: pytest.MonkeyPatch) -> None:
    mesh, quadrature, order = _ADJOINT_EIGEN[name]()
    calls = _count_probes(monkeypatch)
    X.solve_sn_adjoint(G._balanced_2g_mixtures(), mesh, quadrature, scattering_order=order, max_outer=2, boundary_conditions=conditions_for(mesh, _VACUUM))
    assert calls == []


@pytest.mark.parametrize("cells", [(4, 6), (8, 8)], ids=["4x6", "8x8"])
def test_g4w_a_production_adjoint_fixed_source_solve_runs_no_exact_test(cells: tuple[int, int], monkeypatch: pytest.MonkeyPatch) -> None:
    mesh, quadrature, order = _box(cells, 1)
    calls = _count_probes(monkeypatch)
    detector = np.ones((2, *cells))
    X.solve_sn_adjoint_fixed_source(G._balanced_2g_mixtures(), mesh, quadrature, detector, scattering_order=order, boundary_conditions=conditions_for(mesh, _VACUUM))
    assert calls == []


@pytest.mark.parametrize("cls", [MultiplicationOperator, SNBoundaryOperator], ids=["the multiplier's law removed", "the boundary law removed"])
def test_g4w_the_count_reads_an_exact_test_where_a_law_is_removed(cls: type, monkeypatch: pytest.MonkeyPatch) -> None:
    mesh, quadrature, order = _ring(3, 0)
    calls = _count_probes(monkeypatch)
    monkeypatch.setattr(cls, "descends_by_law", lambda self, identification: None)
    X.solve_sn_adjoint(G._balanced_2g_mixtures(), mesh, quadrature, scattering_order=order, max_outer=2, boundary_conditions=conditions_for(mesh, _VACUUM))
    assert calls != []


def _singular_box(order: int):
    """The reflective 2x2 box of a signed rule: its loss is singular, so a solve builds the kernel gauge and takes the adjoint of one gather per summand."""
    mesh = Mesh2D(edges_x=np.linspace(0.0, 2.0, 3), edges_y=np.linspace(0.0, 3.0, 3), mat_map=np.add.outer(np.arange(2), np.arange(2)) % 2, coord=CoordSystem.CARTESIAN,
                  face_roles={Face(axis, side): 0 for axis in (0, 1) for side in (-1, 1)})
    return mesh, Quadrature.lebedev(order)


_SINGULAR_SOLVES = {"forward eigen": X.solve_sn, "adjoint eigen": X.solve_sn_adjoint}


@pytest.mark.parametrize("solve", _SINGULAR_SOLVES)
def test_g4w_a_solve_on_a_singular_loss_runs_no_exact_test(solve: str, monkeypatch: pytest.MonkeyPatch) -> None:
    """SQ107: the gauge's gathers descend by their slots."""
    mesh, quadrature = _singular_box(11)
    calls = _count_probes(monkeypatch)
    _SINGULAR_SOLVES[solve](G._balanced_2g_mixtures(), mesh, quadrature, scattering_order=0, max_outer=2, boundary_conditions=conditions_for(mesh, {0: WallCondition.specular(1.0)}))
    assert calls == []


def test_g4w_the_singular_solve_runs_an_exact_test_where_the_gather_law_is_removed(monkeypatch: pytest.MonkeyPatch) -> None:
    mesh, quadrature = _singular_box(11)
    calls = _count_probes(monkeypatch)
    monkeypatch.setattr(TraceRestrictionOperator, "descends_by_law", lambda self, identification: None)
    X.solve_sn(G._balanced_2g_mixtures(), mesh, quadrature, scattering_order=0, max_outer=2, boundary_conditions=conditions_for(mesh, {0: WallCondition.specular(1.0)}))
    assert calls != []


def test_g4b_the_adjoint_of_the_sweep_on_the_degenerate_cylinder_solves_nothing_at_construction(monkeypatch: pytest.MonkeyPatch) -> None:
    """G4b. The sweep states its descent by law, so ``.H`` probes it with no solve; with the law removed the same construction probes the 9 kernel columns (mutant M5-3, the guard's red)."""
    problem = _cyl_degenerate()
    loss = _loss(problem)
    counts = {"solve": 0, "solve_transpose": 0}
    real = {name: getattr(StreamingCollisionOperator, name) for name in counts}
    for name in counts:
        def wrap(self, rhs, *args, _name=name, **kwargs):
            counts[_name] += 1
            return real[_name](self, rhs, *args, **kwargs)

        monkeypatch.setattr(StreamingCollisionOperator, name, wrap)
    sweep = loss.inverse()
    built = sweep.H
    assert counts == {"solve": 0, "solve_transpose": 0}
    built.apply(_fresh_source(problem))
    assert counts == {"solve": 0, "solve_transpose": 1}


def test_g4law_a_sweep_over_an_operator_with_no_ends_composes() -> None:
    """The five inverse wrappers derive their ends from their inner: over an operator that declares no ends they compose with a neighbour (the family's placement law)."""
    class _Bare(O.LinearOperator):
        domain = None
        codomain = None
        is_invertible = True

        def apply(self, x, /):
            return x

        def solve(self, x, /):
            return x

    B, _, _, _ = _fixtures()
    sweep = SweepOperator(_Bare())
    assert (B @ sweep).codomain == V and (sweep + B).domain == V, "a sweep over an operator with no ends composes"


def test_the_verdicts_of_a_regular_400_cell_adjoint_solve_build_no_dense_basis(monkeypatch: pytest.MonkeyPatch) -> None:
    r"""The kernel's dimension is read from the rank: every form of this slab is regular, so no verdict asks for a basis of a kernel or of a range.

    Counted at the producers, ``_block_split`` of every form (it builds the dense live block). The positive control is a kernel basis asked of a form with a dense block, after the solve.
    """
    calls: list[str] = []
    for form in (metric.DiagonalMetric, metric.DenseMetric, metric.FactoredMetric, metric.DualMetric):
        real = form._block_split

        def counted(self, shape, _real=real, _name=form.__name__):
            calls.append(_name)
            return _real(self, shape)

        monkeypatch.setattr(form, "_block_split", counted)
    mesh = Mesher(Domain.slab((0.0, 0.5, 1.5, 2.0), (0, 1, 0), left=0, right=0)).partition(CellsByCount.uniform_width(400)).mesh
    X.solve_sn_adjoint(G._balanced_2g_mixtures(), mesh, Quadrature.gauss_legendre(n_ordinates=8), boundary_conditions=conditions_for(mesh, _VACUUM), max_outer=1)
    assert calls == []
    metric.FactoredMetric((((2,), metric.DiagonalMetric(np.array([1.0, 0.0]))),))._block_split((2,))
    assert calls
