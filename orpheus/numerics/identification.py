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
from collections.abc import Iterable
from dataclasses import dataclass
from typing import Any, Final, Optional

from orpheus.numerics.space import FunctionSpace


class NotIdentifiable(TypeError):  # concept: identification | role: annex | kind: record
    r"""The refusal of an identification at a space it does not apply to: a label the space does not hold, or a slot of the label set that carries no form.

    The identification's own vocabulary: :meth:`Identification.at`, the one constructor of a Riesz pair, raises it, so no leg exists at such a space. The adjoint's refusal that wraps it,
    :class:`~orpheus.numerics.operator.UnmetIdentification`, is also a ``MissingAdjoint``."""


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
        r"""This identification evaluated at ``space``: the one constructor of a :class:`RieszPair`.

        Raises
        ------
        NotIdentifiable
            Where the identification does not meet ``space`` (:meth:`meets`): a pair at such a space would have no partner, so it is not spellable."""
        reason = self.meets(space)
        if reason is not None:
            raise NotIdentifiable(f"the identification {self!r} does not apply at {space!r}: {reason}")
        return RieszPair(space, self)

    def adjoint_end(self, space: FunctionSpace) -> FunctionSpace:
        r"""The end an adjoint relative to this identification has where its inner has the end ``space``: the partner of the DUAL of ``space``, ``d.at(space.dual()).partner``.

        The one spelling of the end of an adjoint, :math:`A^d : d.\mathrm{partner}(W^*) \to d.\mathrm{partner}(V^*)`, read by the adjoint's ends, by the canonical maps' and the zero's
        adjoints, and by the placement of an adjoint word. For ``WHOLE`` it is ``space`` itself (``V**`` is ``V``); it is an involution on the ends the identification reaches."""
        return self.at(space.dual()).partner

    @abstractmethod
    def meets(self, space: FunctionSpace) -> Optional[str]:
        r"""Why this identification does not apply at ``space`` (the reason, in words), or ``None`` where it does: the one predicate of "the identification meets the space".

        Abstract: a new arm states where it applies, and does not inherit "everywhere"."""


@dataclass(frozen=True)
class WholeIdentification(Identification):  # concept: identification | role: arm | kind: element
    r"""Every space with its dual, through the forms of all its formed slots (a formless slot is the canonical identification of weight one): ``.H``."""

    def meets(self, space: FunctionSpace) -> Optional[str]:
        r"""The whole arm applies at every space: a formless slot is the canonical identification of weight one."""
        return None

    def partner(self, space: FunctionSpace) -> FunctionSpace:
        return space.dual()

    def lower(self, space: FunctionSpace, x: Any) -> Any:
        return space.apply_metric(x)

    def raise_(self, space: FunctionSpace, x: Any) -> Any:
        # the form of the dual is the pseudo-inverse form, and the membership check asks the leg's domain (the partner)
        return space.dual().apply_metric(x)

    def __repr__(self) -> str:
        return "WHOLE"


@dataclass(frozen=True, init=False)
class LabelIdentification(Identification):  # concept: identification | role: arm | kind: element
    r"""Every space with its Riesz image on the slots ``on``: the forms of those slots only, the others untouched (the transport pairing, ``DualPairing(left, on)``).

    ``on`` is PARSED here: any iterable of labels is frozen to a ``frozenset`` (so a set, a list or a generator names the same identification and the value hashes), a bare string is refused
    (it would read as its characters) and the EMPTY set is refused, both as misuse checks under ``if __debug__:`` (SQ60.6): the adjoint relative to no identification is the dual (``A.dual()``), which has its one spelling, and an identification
    with ``partner(V) == V`` would make every endomorphism lie across it. Whether the labels name slots of a given space is the question of :meth:`meets`."""

    on: frozenset[str]

    def __init__(self, on: Iterable[str]) -> None:
        labels = frozenset(on)
        if __debug__:
            if isinstance(on, str):
                raise TypeError(f"LabelIdentification: the labels are given as a collection, not the string {on!r}")
            if not labels:
                raise ValueError("LabelIdentification: the label set is empty; the adjoint relative to no identification is the dual (A.dual()), not an identification")
        object.__setattr__(self, "on", labels)

    def meets(self, space: FunctionSpace) -> Optional[str]:
        r"""A label arm applies where every label of ``on`` names a slot of the space and the slot carries a form: the space's own parse of the labels, read as a value
        (:meth:`~orpheus.numerics.space.FunctionSpace.riesz_refusal`), not a refusal caught out of :meth:`partner`."""
        return space.riesz_refusal(self.on)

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

    def lower(self, x: Any) -> Any:
        r"""The lowering action at this pair's space, ``space -> partner``: its identification's forms applied to ``x``."""
        return self.identification.lower(self.space, x)

    def raise_(self, x: Any) -> Any:
        r"""The raising action at this pair's space, ``partner -> space``: its identification's pseudo-inverse forms applied to ``x``."""
        return self.identification.raise_(self.space, x)

    def dual(self) -> "RieszPair":
        r"""The pair of the dual space under the same identification (I3)."""
        return self.identification.at(self.space.dual())


#: The identification of the Hilbert adjoint ``.H``: a value, not a default ``None``.
WHOLE: Final = WholeIdentification()
