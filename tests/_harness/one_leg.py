"""The one-leg mutation of a built adjoint, shared by the SN per-leg battery (M-10a/b) and by the gate that runs it on an across operator, and the one reader of leg constructions.

The two Riesz legs of a built adjoint are selected by POSITION, never by their pair: for an across operator the two are equal. ``domain_leg`` is the leg at the inner's domain end (the last
factor applied, :math:`G_V^{+}`) and ``codomain_leg`` the one at its codomain end (the first applied, :math:`G_W`). The key of a position is the id of its test node."""

from __future__ import annotations

import ast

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


def leg_constructions(text: str) -> list[tuple[str, str | None, str, bool]]:
    """``(leg, enclosing class, argument source, stamp form)`` of every construction of a Riesz leg in ``text``: a call of ``RieszLeg``, of an attribute of that name, or of a name the file
    assigns or imports from it (``leg = O.RieszLeg``; ``from ... import RieszLeg as L``). ONE reader, so the two censuses of leg constructions cannot drift apart."""
    tree = ast.parse(text)

    def is_leg(e: ast.AST) -> bool:
        return (isinstance(e, ast.Attribute) and e.attr == "RieszLeg") or (isinstance(e, ast.Name) and e.id == "RieszLeg")

    names = {"RieszLeg"}
    for n in ast.walk(tree):
        if isinstance(n, ast.ImportFrom):
            names |= {a.asname for a in n.names if a.name == "RieszLeg" and a.asname}
        if isinstance(n, ast.Assign) and is_leg(n.value):
            names |= {t.id for t in n.targets if isinstance(t, ast.Name)}

    out: list[tuple[str, str | None, str, bool]] = []

    def walk(node: ast.AST, cls: str | None) -> None:
        for child in ast.iter_child_nodes(node):
            if isinstance(child, ast.Call):
                f = child.func
                if is_leg(f) or (isinstance(f, ast.Name) and f.id in names):
                    arg = child.args[0] if child.args else None
                    stamp = isinstance(arg, ast.Call) and isinstance(arg.func, ast.Attribute) and arg.func.attr == "at"
                    out.append(("RieszLeg", cls, "" if arg is None else ast.unparse(arg), stamp))
            walk(child, child.name if isinstance(child, ast.ClassDef) else cls)

    walk(tree, None)
    return out
