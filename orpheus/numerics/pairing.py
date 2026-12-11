r"""The dual pairing of a space with the space its form leg derives from it (concept ``pairing``).

``DualPairing(left, on)`` is the pairing of ``left`` with ``right = left.riesz(on=on).dual()``: the labels in ``on`` are paired through the factor's form (both factors in one chart,
the form leg; on an integrated factor the form is applied in its inverse, which ``flat_on`` computes), every other label through the canonical leg (opposite charts). ``right`` is derived, so a pair of spaces that does not pair cannot be written. The value is
``covector(x).evaluate(y)``; ``covector(x)`` is ``left.flat_on(x, on)`` held as a covector of ``right.dual()``.

The module holds the other covector minted from a pairing of spaces, :func:`integral_pullback_covector`: the integration covector of a bound operator's codomain pulled back through the operator, a covector of the dual of its domain.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property
from typing import TYPE_CHECKING, Any

import numpy as np

from orpheus.numerics.operator import bound_ends
from orpheus.numerics.space import Covector, FunctionSpace

if TYPE_CHECKING:
    from orpheus.numerics.operator import LinearOperator


@dataclass(frozen=True)
class DualPairing:  # concept: pairing | role: head | kind: element
    r"""An element of :math:`(\mathrm{left} \otimes \mathrm{right})^*`: the pairing of ``left`` with ``left.riesz(on=on).dual()``, the labels of ``on`` through the form."""

    left: FunctionSpace
    on: frozenset[str]

    def __post_init__(self) -> None:
        object.__setattr__(self, "on", self.left.factor_labels_in(self.on))
        self.right  # derived here once, so a label with no form is refused by riesz at construction

    @cached_property
    def right(self) -> FunctionSpace:
        r"""The partner space, ``left.riesz(on=on).dual()`` (not a field: it is a function of the two that are).

        The same derivation as :class:`~orpheus.numerics.trial_test.TrialTest`'s ``residual_space`` (``test.dual().riesz(on=node_tested)``) in the other word order: the two spaces are equal by the
        Klein law (``riesz(on).dual() == dual().riesz(on)``), witnessed by row 2 of the N09 gates (``test_pairing_object.py``) and by rows 16 and 17 (``importance_source().right == source``).
        They are not merged: the class of ``member`` is decided by the CARRIER of the space (``CarrierSpec``, W3), and the two spellings are one space with one carrier, reached by two words.
        Over the Klein population (64 ``(space, on)`` cases, read at the verification): on a tensor space with a non-empty ``on`` (16 cases) ``right.member`` mints a ``Covector`` and
        ``left.dual().riesz(on).member`` a plain ``Member``; with ``on`` empty (8 cases) the two are the same space and mint a ``Covector`` on 4 and a ``Member`` on 4; a direct sum refuses either mint on
        all 40. Row 1b gates the first case and the empty-``on`` ones."""
        return self.left.riesz(on=self.on).dual()

    def covector(self, x: Any) -> Covector:
        r"""The covector of ``right.dual()`` whose values are ``left.flat_on(x, on)``."""
        # The raw constructor, one mint for every arm: over the Klein population ``right.dual().member(values)`` is a plain ``Member`` (no ``evaluate``) on 20 of the 24 tensor cases, a ``Covector`` on
        # the 4 with ``on`` empty, and refused on all 40 sum cases. The class follows the carrier of the space, and the carrier that follows the space (``CarrierSpec``, #707, W3) is the retiring
        # change: this line retires when ``right.dual().member`` mints the ``Covector`` on every case.
        return Covector(values=np.asarray(self.left.flat_on(self.left.coordinates_of(x), self.on)), space=self.right.dual())

    def __call__(self, x: Any, y: Any) -> float:
        return self.covector(x).evaluate(y)


def integral_pullback_covector(op: "LinearOperator") -> Covector:
    r""":math:`T^{\mathsf T}\!\int_{\mathrm{codomain}}`: the integration covector of the codomain of a bound operator :math:`T`, pulled back through :math:`T`, a member of the dual of its domain.

    The value on a member :math:`x` of the domain is :math:`\langle 1, T x\rangle_{\mathrm{codomain}}`. It is a function of the operator alone: the covector is minted on the dual of the domain from the two
    ends the operator is bound on, so no coefficient, face or half-range is read here and none can disagree with the operator. Its two consumers are the oriented current of a face
    (:func:`~orpheus.numerics.trace.oriented_current_covector`, :math:`T` the retraction against the face form) and the volume-integrated reaction rate
    (:class:`~orpheus.transport.integrated_reaction_rate.IntegratedReactionRate`, :math:`T` the multiplier of the cross section).
    """
    domain, codomain = bound_ends(op)
    # the dual arrow refuses the typed integral of its own codomain (#783): it acts on the integral's coordinates and the covector is minted on the domain's dual space directly
    return Covector(values=np.asarray(op.dual().apply(np.asarray(codomain.integral.values))), space=domain.dual())
