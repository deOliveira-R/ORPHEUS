r"""The identification a space has with a partner, and its value at one space, the Riesz pair (concept ``identification``).

An *identification* is a rule that, for every space, names the partner space and the form that identifies the space with it. It is a sum type with two arms: the
whole arm, ``WHOLE``, whose partner is ``V.dual()`` and whose legs apply the forms of every formed slot, and the label arm ``LabelIdentification(on)``, whose partner is
``V.riesz(on)`` and whose legs apply the forms of the slots ``on`` only (the transport pairing's). The two arms share their legs on the formed slots and differ in the
partner by an element of the kind group, so they are two arms and not one class with an optional label set (W1's law L10).

A *Riesz pair* ``RieszPair(space, identification)`` is the identification evaluated at one space, made by ``identification.at(space)``: the stamp a Riesz leg carries.
It names the action ``lower`` (``space -> partner``) and mints no operator; the legs are built from it in ``operator.py``, the module that knows operators. The action back,
``partner -> space``, is ``lower`` of the pair at the partner, so no second action is named.

An adjoint relative to an identification ``d`` is ``A^d = lower_{d.at(V*)} . A^T . lower_{d.at(d.adjoint_end(W))}``: two Riesz pairs of ``d``, one at each end, so what an adjoint is
relative to is the space-free identification and not a space-bound pair (``docs/theory/foundations/operator_adjoint.rst``, ``operator-adjoint-composites``).
"""

from __future__ import annotations

from abc import ABCMeta, abstractmethod
from collections.abc import Iterable
from dataclasses import dataclass
from typing import Any, Final, Optional

from numpy.typing import NDArray

from orpheus.numerics.declaration import Declaration
from orpheus.numerics.space import FunctionSpace, label_set


class NotIdentifiable(TypeError):  # concept: identification | role: annex | kind: record
    r"""The refusal of an identification at a space it does not apply to: a label the space does not hold, or a slot of the label set that carries no form.

    The identification's own vocabulary: the construction of a Riesz pair raises it, directly or through :meth:`Identification.at`, so no leg exists at such a space. Its subclass at the adjoint's doors,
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

    def at(self, space: FunctionSpace) -> "RieszPair":
        r"""This identification evaluated at ``space``: ``RieszPair(space, self)``.

        Raises
        ------
        NotIdentifiable
            Where the identification does not meet ``space`` (:meth:`meets`): the pair refuses itself at construction, so a pair with no partner is not spellable."""
        return RieszPair(space, self)

    def adjoint_end(self, space: FunctionSpace) -> FunctionSpace:
        r"""The end an adjoint relative to this identification has where its inner has the end ``space``: the partner of the DUAL of ``space``, ``d.at(space.dual()).partner``.

        The one spelling of the end of an adjoint, :math:`A^d : d.\mathrm{partner}(W^*) \to d.\mathrm{partner}(V^*)`, read by the adjoint's ends, by the canonical maps' and the zero's
        adjoints, and by the placement of an adjoint word. For ``WHOLE`` it is ``space`` itself (``V**`` is ``V``); it is an involution on the ends the identification reaches."""
        return self.at(space.dual()).partner

    @abstractmethod
    def labels_held(self, space: FunctionSpace) -> frozenset[str]:
        r"""The restriction of this identification to ``space``: the factor labels it names that ``space`` holds, the part of it that lives there.

        A summand of a direct sum holds some of the sum's labels only, and the form of the sum restricted to the summand is the form of exactly those. It is what :meth:`kernel` and
        :meth:`kernel_basis` read. :meth:`meets` is another question, whether the WHOLE identification applies at the space."""

    def kernel(self, space: FunctionSpace) -> Declaration:
        r"""The declared kernel of the forms of :meth:`labels_held` at ``space``: its dimension and its dead coordinates, with no basis built. A formless slot has none."""
        return space.kernel_on(self.labels_held(space))

    def kernel_basis(self, space: FunctionSpace) -> NDArray:
        r"""An orthonormal basis of :meth:`kernel`."""
        return space.kernel_basis_on(self.labels_held(space))

    @abstractmethod
    def meets(self, space: FunctionSpace) -> Optional[str]:
        r"""Why the WHOLE identification does not apply at ``space`` (the reason, in words), or ``None`` where it does: the one predicate of "the identification meets the space". A space that holds some
        of the labels only is not met, although the identification restricts to it (:meth:`labels_held`).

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

    def labels_held(self, space: FunctionSpace) -> frozenset[str]:
        return space.factor_labels()

    def __repr__(self) -> str:
        return "WHOLE"


@dataclass(frozen=True, init=False)
class LabelIdentification(Identification):  # concept: identification | role: arm | kind: element
    r"""Every space with its Riesz image on the slots ``on``: the forms of those slots only, the others untouched (the transport pairing, ``DualPairing(left, on)``).

    ``on`` is PARSED here by :func:`~orpheus.numerics.space.label_set`, the one parse of a label collection: any iterable of labels is frozen to a ``frozenset`` (so a set, a list or a generator
    names the same identification and the value hashes) and a bare string is ONE label (never its characters). The EMPTY set is the neutral identification: it lowers and raises nothing, so the
    adjoint of an operator with both ends declared, relative to it, is the dual (``A.dual()``), a value of the one law (with an undeclared end it is refused ``Unbound``: an identification is
    read at the ends). Whether the labels name slots of a given space is the question of :meth:`meets`."""

    on: frozenset[str]

    def __init__(self, on: Iterable[str]) -> None:
        object.__setattr__(self, "on", label_set(on))

    def meets(self, space: FunctionSpace) -> Optional[str]:
        r"""A label arm applies where every label of ``on`` names a slot of the space and the slot carries a form: the space's own parse of the labels, read as a value
        (:meth:`~orpheus.numerics.space.FunctionSpace.riesz_refusal`), not a refusal caught out of :meth:`partner`."""
        return space.riesz_refusal(self.on)

    def partner(self, space: FunctionSpace) -> FunctionSpace:
        return space.riesz(on=self.on)

    def lower(self, space: FunctionSpace, x: Any) -> Any:
        return space.apply_form_on(x, self.on)

    def labels_held(self, space: FunctionSpace) -> frozenset[str]:
        return self.on & space.factor_labels()


@dataclass(frozen=True)
class RieszPair:  # concept: identification | role: component | kind: element
    r"""The identification ``identification`` evaluated at ``space``: the partner and the form action at one space, the stamp a Riesz leg carries.

    A pair is a MET identification: its construction refuses (:class:`NotIdentifiable`) an identification that does not apply at the space (:meth:`Identification.meets`). A pair and a :class:`~orpheus.numerics.operator.RieszLeg` are in bijection, and the pair is the value this module can name: ``identification.py``
    does not know operators (SQ89), so the leg is built from a pair in ``operator.py`` and the pair exists here.

    The law (I3): under the same identification, the adjoint of a leg is the leg of the pair of the dual space, :meth:`dual`, and the transpose of a leg is the leg of the pair of
    the partner's dual, :meth:`transpose`. The two spaces are one exactly where the partner of ``V`` is ``V`` itself (the empty label set); under the whole identification, whose partner is ``V*``, they differ."""

    space: FunctionSpace
    identification: Identification

    def __post_init__(self) -> None:
        reason = self.identification.meets(self.space)
        if reason is not None:
            raise NotIdentifiable(f"the identification {self.identification!r} does not apply at {self.space!r}: {reason}")

    @property
    def partner(self) -> FunctionSpace:
        return self.identification.partner(self.space)

    def lower(self, x: Any) -> Any:
        r"""The lowering action at this pair's space, ``space -> partner``: its identification's forms applied to ``x``."""
        return self.identification.lower(self.space, x)

    def dual(self) -> "RieszPair":
        r"""The pair of the dual space under the same identification (I3): the pair of the leg's adjoint."""
        return self.identification.at(self.space.dual())

    def transpose(self) -> "RieszPair":
        r"""The pair of the partner's dual under the same identification (I3): the pair of the leg's transpose :math:`f^{\mathsf T} : \mathrm{partner}(V)^* \to V^*`. On the whole
        identification ``partner(V)*`` is ``V``, so it is this pair's value; on a label arm it is another space."""
        return self.identification.at(self.partner.dual())


#: The identification of the Hilbert adjoint ``.H``: a value, not a default ``None``.
WHOLE: Final = WholeIdentification()
