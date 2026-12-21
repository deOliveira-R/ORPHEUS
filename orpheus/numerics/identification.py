r"""The identification a space has with a partner, and its value at one space, the Riesz pair (concept ``identification``).

An *identification* is a rule that, for every space, names the partner space and the form that identifies the space with it. It is a sum type with two arms: the
whole arm, ``WHOLE``, whose partner is ``V.dual()`` and whose legs apply the forms of every formed slot, and the label arm ``LabelIdentification(on)``, whose partner is
``V.riesz(on)`` and whose legs apply the forms of the slots ``on`` only (the transport pairing's). The two arms share their legs on the formed slots and differ in the
partner by an element of the kind group, so they are two arms and not one class with an optional label set (W1's law L10).

A *Riesz pair* ``RieszPair(space, identification)`` is the identification evaluated at one space, made by ``identification.at(space)``: the stamp a Riesz leg carries.
It names the two actions ``lower`` (``space -> partner``) and ``raise_`` (``partner -> space``) and mints no operator; the legs are built from it in ``operator.py``,
the module that knows operators.

An adjoint relative to an identification ``d`` is ``A^d = lower_{d.at(V*)} . A^T . raise_{d.at(W*)}``: two Riesz pairs of ``d``, one at each end, so what an adjoint is
relative to is the space-free identification and not a space-bound pair (``docs/theory/foundations/operator_adjoint.rst``, ``operator-adjoint-composites``).
"""

from __future__ import annotations

from abc import ABCMeta, abstractmethod
from dataclasses import dataclass
from typing import Any, Final

from orpheus.numerics.space import FunctionSpace


class Identification(metaclass=ABCMeta):  # concept: identification | role: head | kind: element
    r"""The rule that gives every space its identification with a partner: two arms, :class:`WholeIdentification` and :class:`LabelIdentification`.

    Not to be read as the albedo's outflow-to-inflow map (a map between two different spaces that leaves the numbers unchanged, the chart's W2-U7): this is the rule of
    the Riesz legs of a space."""

    @abstractmethod
    def partner(self, space: FunctionSpace) -> FunctionSpace:
        r"""The space the lowering leg of ``space`` lands in."""

    @abstractmethod
    def lower(self, space: FunctionSpace, x: Any) -> Any:
        r"""The action of the lowering leg of ``space``: its forms applied to ``x``."""

    @abstractmethod
    def raise_(self, space: FunctionSpace, x: Any) -> Any:
        r"""The action of the raising leg of ``space``: ``partner(space) -> space``, the pseudo-inverse forms."""

    def at(self, space: FunctionSpace) -> "RieszPair":
        r"""This identification evaluated at ``space``: the one constructor of a :class:`RieszPair`."""
        return RieszPair(space, self)


@dataclass(frozen=True)
class WholeIdentification(Identification):  # concept: identification | role: arm | kind: element
    r"""Every space with its dual, through the forms of all its formed slots (a formless slot is the canonical identification of weight one): ``.H``."""

    def partner(self, space: FunctionSpace) -> FunctionSpace:
        return space.dual()

    def lower(self, space: FunctionSpace, x: Any) -> Any:
        return space.apply_metric(x)

    def raise_(self, space: FunctionSpace, x: Any) -> Any:
        # the form of the dual is the pseudo-inverse form, and the membership check asks the leg's domain (the partner)
        return space.dual().apply_metric(x)

    def __repr__(self) -> str:
        return "WHOLE"


@dataclass(frozen=True)
class LabelIdentification(Identification):  # concept: identification | role: arm | kind: element
    r"""Every space with its Riesz image on the slots ``on``: the forms of those slots only, the others untouched (the transport pairing, ``DualPairing(left, on)``)."""

    on: frozenset[str]

    def partner(self, space: FunctionSpace) -> FunctionSpace:
        return space.riesz(on=self.on)

    def lower(self, space: FunctionSpace, x: Any) -> Any:
        return space.apply_form_on(x, self.on)

    def raise_(self, space: FunctionSpace, x: Any) -> Any:
        return space.apply_inverse_form_on(x, self.on)


@dataclass(frozen=True)
class RieszPair:  # concept: identification | role: component | kind: element
    r"""The identification ``identification`` evaluated at ``space``: the partner and the two form actions at one space, the stamp a Riesz leg carries.

    Made only by :meth:`Identification.at`. The law (I3): the pair of the dual space under the same identification, :meth:`dual`, is what the adjoint of a leg and the
    transpose of a leg are the legs of."""

    space: FunctionSpace
    identification: Identification

    @property
    def partner(self) -> FunctionSpace:
        return self.identification.partner(self.space)

    def dual(self) -> "RieszPair":
        r"""The pair of the dual space under the same identification (I3)."""
        return self.identification.at(self.space.dual())


#: The identification of the Hilbert adjoint ``.H``: a value, not a default ``None``.
WHOLE: Final = WholeIdentification()
