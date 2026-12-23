"""The one-leg mutation of a built adjoint, shared by the SN per-leg battery (M-10a/b) and by the gate that runs it on an across operator.

The two Riesz legs of a built adjoint are selected by POSITION, never by their pair: for an across operator the two are equal. ``domain_leg`` is the leg at the inner's domain end (the last
factor applied, :math:`G_V^{+}`) and ``codomain_leg`` the one at its codomain end (the first applied, :math:`G_W`). The key of a position is the id of its test node."""

from __future__ import annotations

from orpheus.numerics import operator as _operator_module

RIESZ_LEGS = {
    "domain_leg": "_domain_leg",
    "codomain_leg": "_codomain_leg",
}


def with_one_leg_dropped(position: str):
    """``AdjointOperator.__init__`` that replaces the leg at ``position`` by the identity after the real body has built the three factors.
    ``op.H`` mints a new adjoint on every call, so a mutation of one built object would not reach the arrow the residual reads. ``position`` is a value of :data:`RIESZ_LEGS`."""
    if position not in RIESZ_LEGS.values():
        raise ValueError(f"{position!r} is not the position of a leg: {sorted(RIESZ_LEGS.values())}")
    real = _operator_module.AdjointOperator.__init__

    def init(self, *args, **kwargs):
        real(self, *args, **kwargs)
        setattr(self, position, _operator_module.IdentityOperator())

    return init
