r"""G06l: the index map of a view is the inverse of its injection (N06, spec 7.7 row G06l; D3).

``Restriction.positions_of(rows)`` satisfies ``indices[positions_of(g)] == g``; a row outside the kept set is refused with the fragment ``'are not ordinates of'`` (ERR-045's sentence); on cart2d at
``lebedev(17)`` the partner rows of the mirror of x are not a prefix of the outflow set, so ``arange`` differs from the answer, and the answer equals ``np.searchsorted`` into the sorted indices, computed
here from the definition and independent of ``positions_of``. (On ``product(4,4)`` and ``level_symmetric(4)`` the partner rows ARE a prefix on every face, which makes the ``arange`` mutation invisible there; ``[M]`` a sweep
found a prefix on 8 of 8 (rule, face) pairs for those two rules and a non-prefix on 8 of 8 for ``lebedev(17)`` and ``lebedev(13)``.) First red on the base: import only (``Restriction.positions_of`` does not exist); today the map is ``AngularFaceTraceSpace.to_local``.
Mutations: return ``arange(len(rows))`` (cart2d row); drop the refusal (crossed-set row). Exact on any host (integer index arithmetic). Step (1): the row builds its axes by hand.
The third arm compares the gather of ``ScaledOrdinatePermutation`` (its private ``_gather``) on a mirror of x with the inverse computed here by the definition (``argsort`` of the permutation, then ``searchsorted`` into the sorted outflow set).
"""

from __future__ import annotations

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _trace_gate_fixtures as g

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_snapshot_harness.py")]


def _mirror_x_partners(q, rows) -> np.ndarray:
    """For each ordinate row, the row of the ordinate whose mu_x is negated and whose other cosines are equal (the mirror of x), found by matching the cosines."""
    mu = np.stack([np.asarray(q.mean_axis_cosine(i)) for i in range(3)], axis=1)
    out = []
    for r in rows:
        target = mu[r] * np.array([-1.0, 1.0, 1.0])
        hit = np.flatnonzero(np.all(np.isclose(mu, target, rtol=0.0, atol=1e-12), axis=1))
        out.append(int(hit[0]))
    return np.asarray(out)


def test_positions_of_is_the_inverse_of_the_injection_and_not_a_prefix_on_cart2d() -> None:
    from orpheus.numerics.axis import Axis

    q = g.rule("lebedev(17)")
    parent = Axis.of_quadrature(q, "angular", face_axis=0)
    outflow = np.asarray(g.hand_outflow(q, "xmin"))
    view = parent.restricted(tuple(int(i) for i in outflow))
    rows = _mirror_x_partners(q, np.asarray(g.hand_inflow(q, "xmin")))
    positions = np.asarray(view.restriction.positions_of(rows))
    if not np.array_equal(np.asarray(view.restriction.indices)[positions], rows):
        pytest.fail("indices[positions_of(g)] != g")
    if not np.array_equal(positions, np.searchsorted(np.sort(outflow), rows)):
        pytest.fail("positions_of differs from the searchsorted definition")
    if np.array_equal(positions, np.arange(len(rows))):
        pytest.fail("the control is inert: the partner rows are a prefix, so arange cannot be told from the answer")


def test_a_row_outside_the_kept_set_is_refused_with_the_err_045_sentence() -> None:
    from orpheus.numerics.axis import Axis

    q = g.rule("lebedev(17)")
    parent = Axis.of_quadrature(q, "angular", face_axis=0)
    view = parent.restricted(tuple(int(i) for i in g.hand_outflow(q, "xmin")))
    crossed = np.asarray(g.hand_inflow(q, "xmin"))
    with pytest.raises(ValueError, match="are not ordinates of"):
        view.restriction.positions_of(crossed)


@pytest.mark.parametrize("rule", ["lebedev(17)", "level_symmetric(4)"])
def test_the_gather_of_a_mirror_is_the_inverse_of_the_injection_by_the_definition(rule: str) -> None:
    from orpheus.geometry.transformation import RigidMotion
    from orpheus.sn.boundary.realized_operators import ScaledOrdinatePermutation
    from tests.gates.sn._test_helpers import face_method_space

    q = g.rule(rule)
    permutation = q.ordinate_permutation(RigidMotion.reflection(normal=np.eye(3)[0]))
    method = face_method_space(q, ("xmin", "xmax"))
    live = ScaledOrdinatePermutation(alpha=1.0, permutation=permutation, face="xmin", partner="xmin", method=method)._gather
    outflow, inflow = np.sort(np.asarray(g.hand_outflow(q, "xmin"))), np.asarray(g.hand_inflow(q, "xmin"))
    preimage = np.argsort(np.asarray(permutation.indices))[inflow]
    expected = np.searchsorted(outflow, preimage)
    if rule == "lebedev(17)" and np.array_equal(expected, np.arange(len(expected))):
        pytest.fail("the control is inert: the gather is a prefix, so arange cannot be told from the answer")
    if not np.array_equal(np.asarray(live), expected):
        pytest.fail(f"{rule}: the gather of the mirror is not the position of each partner row in the sorted outflow set")
