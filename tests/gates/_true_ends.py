r"""#707 true ends: the one adapter the Step A gates reach the transport pairing through (a root helper, not judged by
the test-layer gate).

The pairing is ``DualPairing(left, on)`` (N09, R12): the pairing of ``left`` with the partner it derives, ``right = left.riesz(on=on).dual()``.
The Step A gates obtain it from the operator's end ``state_space`` by ``DualPairing(state_space.dual().riesz(on={angular, spatial}), {angular})``, spelled
in :func:`pairing_of` (R16: one argument, because the helper has no pair to reach ``FourSpaces`` through; ``tests/gates/cross_method/w1/_pairing_real.py`` spells the same importance for the production verbs).
The derived partner of that pairing is the source space the true ends will give the operator (#707); it is NOT the operator's codomain today (the operator is V to V, so its codomain equals its domain).
``.adjoint`` is not built (the partial Riesz operator of W2 gives the pairing's adjoint by ``.H``), so the three SA-6 calls of ``pairing.adjoint(A)`` still raise
``AttributeError``; SA-7 and SA-8 are refused on membership (``ValueError: ... is not a member of DirectSumSpace``). ``.dual()`` stays the metric-free arrow and ``.H`` refuses on V -> V*.
"""

from __future__ import annotations

from typing import Any

#: The fragment the ``.H`` refusal on a V → V* operator must carry: it names the replacement (Pattern 4 corollary 3).
H_REFUSAL_FRAGMENT = "DualPairing"


def pairing_of(state_space: Any) -> Any:
    """The transport pairing of a state space ``V`` with the data side its form leg derives: ``DualPairing(V* riesz-ed on angular and spatial, {angular})`` (R16, one argument)."""
    from orpheus.numerics.pairing import DualPairing

    return DualPairing(state_space.dual().riesz(on={"angular", "spatial"}), frozenset({"angular"}))
