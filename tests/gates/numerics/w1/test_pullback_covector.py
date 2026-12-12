r"""G11j (N11b, spec 7.12-b row 9): ``pullback_covector(op, covector)`` is the transpose pairing, and the one body of the pullback.

The pullback of a covector :math:`c` on the codomain of a bound operator :math:`T` is a covector on the dual of its domain, :math:`T^{\mathsf T} c`, whose value on a member :math:`x` of the domain is
:math:`\langle c, T x\rangle`. Four clauses, on two bound operators of one numerics-built ``energy x spatial`` space (2 groups by 5 cells, non-uniform cell weights, the constructors of ``_tensor_probe``): the
retraction along the spatial axis (a coarsening, codomain the energy factor) and the Riesz raising leg (a diagonal operator from the dual of the space to the space, so that the dual of its codomain is a space whose members are covectors):

(i) ``pullback_covector(op, c).evaluate(x)`` equals ``c.evaluate(op.apply(x))`` within ``2 (m + 1) eps`` times the sum of the absolute terms, ``m = n_domain + n_codomain`` (each side is two nested sums: the
transposed action then the contraction on one side, the action then the contraction on the other; each is bounded by ``(m + 1) eps`` times the sum of the absolute terms ``sum_ij |c_i| |T_ij| |x_j|``, where ``T`` is the
dense matrix of the operator read off its action on the unit vectors; two associations double it); (ii) ``pullback_covector(op, codomain.integral)`` is ``integral_pullback_covector(op)`` in values (bytewise: one
body, two calls) and in space; (iii) a covector of another space (the dual of the energy alien, ``E.euclidean()``) is refused, ``is not a member of``, and a bare array is refused, ``must be a Covector``; (iv) the covector's space is ``domain.dual()``. Clause (i) is also posed on a third, non-symmetric square operator (``NONSYMMETRIC``,
bound on a 3-group counting space): the Riesz leg is diagonal, so a body that applies :math:`T` where :math:`T^{\mathsf T}` belongs agrees with the right one there, and the non-symmetric operator is the one on which the transposed body reads red by value
(``test_the_clause_reader_reddens_on_a_transposed_pullback``).

Where ``pullback_covector`` does not exist yet, each clause fails on the claim through ``getattr`` and ``pytest.fail`` naming it (never an ``ImportError`` of the setup). Every check of a helper is an explicit ``pytest.fail``;
the ``assert`` of a collected test body survives ``python -O``. Exact on any host: every comparison is a computation against a computation, and a bytewise equality is stated only between two calls of one body.

Controls green at the base tip, by design: ``test_integral_pullback_covector_is_the_transpose_pairing`` states clause (i) for the specialisation that exists today, so it reads the derived bound on production values and
proves the bound is not too tight; and ``test_the_clause_reader_reddens_on_a_wrong_pullback`` plants a pullback that ignores its covector and requires the clause (i) reader to read it red.

Recorded run at the base tip ``6330d4c8b`` (``python -O -m pytest``, the three N11b files together, ``scratch/ontology/w1/open/N11b/gates/run_base.log``): this file 5 tests, 3 red (the law on 2 operators and the refusal, each "has no pullback_covector"), 2 green (the two controls). Read under the unit's prototype bodies the worst measured ratio of clause (i) to its bound is 0.039 on the retraction and 0.019 on the raising leg; the covector-ignoring mutant reads 4.9e13 and 2.1e13.
"""

from __future__ import annotations

import re
from typing import Any, Callable

import numpy as np
import pytest

from tests.gates.numerics.w1 import _source_probe as sp
from tests.gates.numerics.w1 import _tensor_probe as P

pytestmark = [
    pytest.mark.foundation,
    pytest.mark.rests_on(
        "tests/gates/numerics/w1/test_retraction_reads_the_factor.py",
        "tests/gates/numerics/w1/test_one_spelling_of_the_contraction.py",
    ),
]

EPS = float(np.finfo(float).eps)
CELL_WEIGHTS = (1.1, 0.35, 2.7, 0.9, 1.6)
#: the retraction (a coarsening), the Riesz raising leg (diagonal) and a NON-SYMMETRIC square operator (a bound lower-triangular matrix, the shape of the (n,2n) operator): on the diagonal leg ``T c = T^T c``, so only the third reads a transposed body by value.
OPS = ("retraction", "riesz raise", "nonsymmetric square")
NONSYMMETRIC = ((1.0, 0.0, 0.0), (2.0, 3.0, 0.0), (0.5, 4.0, 1.5))


def _pullback_covector() -> Callable[[Any, Any], Any]:
    import orpheus.numerics.operator as operator_module

    found = getattr(operator_module, "pullback_covector", None)
    if found is None:
        sp.fail("orpheus.numerics.operator has no pullback_covector: the one body of the pullback of a covector through a bound operator does not exist")
    return found


def _space() -> Any:
    TS = P.tensor_space()
    return TS.of_axes(P.formless_factor(P.formless_axis(2, "energy")), P.density_factor(P.diag_axis(CELL_WEIGHTS, "spatial")))


def _operator(name: str, space: Any) -> Any:
    from orpheus.numerics.axis_marginal import AxisRetractionOperator
    from orpheus.numerics.operator import RieszRaiseOperator

    if name == "nonsymmetric square":
        from tests.gates.numerics._energy_pencil import bound, energy_space

        return bound(np.array(NONSYMMETRIC), energy_space(len(NONSYMMETRIC)))
    return AxisRetractionOperator.of(space, "spatial") if name == "retraction" else RieszRaiseOperator(space)


def _dense(op: Any, n_domain: int, n_codomain: int) -> np.ndarray:
    """The matrix of ``op`` read off its action on the unit vectors of the domain (a hand oracle for the sum of the absolute terms, never for the value)."""
    domain = op.domain
    columns = []
    for j in range(n_domain):
        unit = np.zeros(n_domain)
        unit[j] = 1.0
        columns.append(np.asarray(op.apply(unit.reshape(domain.shape)), dtype=float).reshape(-1))
    matrix = np.stack(columns, axis=1)
    if matrix.shape != (n_codomain, n_domain):
        sp.fail(f"the dense matrix has shape {matrix.shape}, expected {(n_codomain, n_domain)}")
    return matrix


def _draws(shape: tuple[int, ...], n: int, seed: int) -> list[np.ndarray]:
    rng = np.random.default_rng(seed)
    return [0.5 + rng.random(shape) for _ in range(n)]


def _transpose_pairing_ratio(pullback: Callable[[Any, Any], Any], name: str, covector_of: Callable[[Any, np.ndarray], Any]) -> float:
    """The worst ``|<T^T c, x> - <c, T x>| / (2 (m + 1) eps S)`` over 5 seeded draws of ``(c, x)``; at most 1 means clause (i) holds."""
    space = _space()
    op = _operator(name, space)
    domain, codomain = op.domain, op.codomain
    n_domain, n_codomain = int(np.prod(domain.shape)), int(np.prod(codomain.shape))
    matrix = np.abs(_dense(op, n_domain, n_codomain))
    m = n_domain + n_codomain
    worst = 0.0
    for c_values, x_values in zip(_draws(tuple(codomain.shape), 5, 21), _draws(tuple(domain.shape), 5, 22), strict=True):
        covector = covector_of(codomain, c_values)
        x = domain.member(x_values)
        lhs = float(pullback(op, covector).evaluate(x))
        rhs = float(covector.evaluate(codomain.member(np.asarray(op.apply(x_values)))))
        scale = float(np.abs(c_values).reshape(-1) @ matrix @ np.abs(x_values).reshape(-1))
        worst = max(worst, abs(lhs - rhs) / (2 * (m + 1) * EPS * scale))
    return worst


def _covector_on_the_dual(codomain: Any, values: np.ndarray) -> Any:
    return codomain.dual().member(values)


@pytest.mark.parametrize("name", OPS)
def test_pullback_covector_is_the_transpose_pairing_and_one_body(name: str) -> None:
    pullback = _pullback_covector()
    worst = _transpose_pairing_ratio(pullback, name, _covector_on_the_dual)
    assert worst <= 1.0, f"{name}: (i) <T^T c, x> differs from <c, T x> by {worst:.3f} times the derived bound 2 (m + 1) eps S"
    from orpheus.numerics.operator import integral_pullback_covector

    space = _space()
    op = _operator(name, space)
    via_primitive = pullback(op, op.codomain.integral)
    specialised = integral_pullback_covector(op)
    assert np.asarray(via_primitive.values).tobytes() == np.asarray(specialised.values).tobytes(), f"{name}: (ii) pullback(op, codomain.integral) differs from integral_pullback_covector(op) in values"
    assert via_primitive.space == specialised.space, f"{name}: (ii) the two covectors live on different spaces"
    assert via_primitive.space == op.domain.dual(), f"{name}: (iv) the covector lives on {via_primitive.space!r}, not on domain.dual()"
    assert pullback(op, _covector_on_the_dual(op.codomain, np.ones(tuple(op.codomain.shape)))).space == op.domain.dual(), f"{name}: (iv) a weight covector lives on another space than domain.dual()"


def test_a_covector_of_another_space_is_refused() -> None:
    pullback = _pullback_covector()
    space = _space()
    op = _operator("retraction", space)
    energy = space.sub("energy")
    alien = energy.euclidean()
    if alien == energy or tuple(alien.shape) != tuple(energy.shape):
        sp.fail("the control space must differ from the energy factor and share its shape")
    pullback(op, energy.dual().member(np.array([0.3, 0.7])))  # the control: the covector of the codomain's dual is admitted
    with pytest.raises(ValueError, match=re.escape("is not a member of")):
        pullback(op, alien.dual().member(np.array([0.3, 0.7])))
    with pytest.raises(TypeError, match=re.escape("must be a Covector")):
        pullback(op, np.array([0.3, 0.7]))  # a bare array is not a covector: the shape leg of the door is not a way in


def test_integral_pullback_covector_is_the_transpose_pairing() -> None:
    """The control of clause (i): the specialisation that exists at the base tip obeys the law within the derived bound (``c`` its integral), so the bound is read on production values and is not too tight."""
    from orpheus.numerics.operator import integral_pullback_covector

    for name in OPS:
        space = _space()
        op = _operator(name, space)
        domain, codomain = op.domain, op.codomain
        n_domain, n_codomain = int(np.prod(domain.shape)), int(np.prod(codomain.shape))
        matrix = np.abs(_dense(op, n_domain, n_codomain))
        cov = integral_pullback_covector(op)
        c_values = np.asarray(codomain.integral.values, dtype=float)
        m = n_domain + n_codomain
        for x_values in _draws(tuple(domain.shape), 5, 22):
            lhs = float(cov.evaluate(domain.member(x_values)))
            rhs = float(codomain.integral.evaluate(codomain.member(np.asarray(op.apply(x_values)))))
            scale = float(np.abs(c_values).reshape(-1) @ matrix @ np.abs(x_values).reshape(-1))
            assert abs(lhs - rhs) <= 2 * (m + 1) * EPS * scale, f"{name}: the integral's pullback differs from the pairing by {abs(lhs - rhs) / scale:.3e} relative"


def test_the_clause_reader_reddens_on_a_transposed_pullback() -> None:
    """The positive control of clause (i) on the non-symmetric operator: a pullback that applies :math:`T` (``op.apply``) where :math:`T^{\\mathsf T}` belongs reads red BY VALUE, and agrees on the diagonal Riesz leg (which cannot see it)."""
    from orpheus.numerics.operator import Covector, bound_ends

    def applies_T_not_its_transpose(op: Any, covector: Any) -> Any:
        domain, codomain = bound_ends(op)
        return Covector(values=np.asarray(op.apply(codomain.dual().coordinates_of(covector))), space=domain.dual())

    worst = _transpose_pairing_ratio(applies_T_not_its_transpose, "nonsymmetric square", _covector_on_the_dual)
    assert worst > 1.0, f"a transposed body reads {worst:.3f} of the bound on the non-symmetric operator; the reader cannot see it"
    diagonal = _transpose_pairing_ratio(applies_T_not_its_transpose, "riesz raise", _covector_on_the_dual)
    assert diagonal <= 1.0, f"on the diagonal leg a transposed body reads {diagonal:.3f}: the leg is not blind to it, so the third operator adds nothing"


def test_the_clause_reader_reddens_on_a_wrong_pullback() -> None:
    """The positive control of clause (i): a pullback that ignores its covector and uses the codomain's integral is read red on a covector other than the integral (the mutation of the row)."""
    from orpheus.numerics.operator import integral_pullback_covector

    def ignores_the_covector(op: Any, covector: Any) -> Any:
        return integral_pullback_covector(op)

    for name in OPS:
        worst = _transpose_pairing_ratio(ignores_the_covector, name, _covector_on_the_dual)
        assert worst > 1.0, f"{name}: a pullback that ignores its covector reads {worst:.3f} of the bound; the reader cannot see it"
