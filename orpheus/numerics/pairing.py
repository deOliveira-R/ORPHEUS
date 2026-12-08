r"""The dual pairing of a space with the space its form leg derives from it (concept ``pairing``).

``DualPairing(left, on)`` is the pairing of ``left`` with ``right = left.riesz(on=on).dual()``: the labels in ``on`` are paired through the factor's form (both factors in one chart,
the form leg; on an integrated factor the form is applied in its inverse, which ``flat_on`` computes), every other label through the canonical leg (opposite charts). ``right`` is derived, so a pair of spaces that does not pair cannot be written. The value is
``covector(x).evaluate(y)``; ``covector(x)`` is ``left.flat_on(x, on)`` held as a covector of ``right.dual()``.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property
from typing import Any

import numpy as np

from orpheus.numerics.space import Covector, FunctionSpace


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
        They are not merged: the member class follows the word order (``CarrierSpec``, W3). An element of THIS spelling is minted a ``Covector`` by ``right.member`` on a tensor space, and the other
        spelling mints a plain ``Member`` (row 1b gates it); a direct sum has no carrier and refuses either mint."""
        return self.left.riesz(on=self.on).dual()

    def covector(self, x: Any) -> Covector:
        r"""The covector of ``right.dual()`` whose values are ``left.flat_on(x, on)``."""
        # The raw constructor, because no door of the space mints this element: ``right.dual().member(values)`` returns a plain ``Member`` with no ``evaluate`` on a tensor space and refuses on a
        # direct sum (no carrier). What is missing is the carrier that follows the space (``CarrierSpec``, #707, W3); this line retires when ``right.dual().member`` mints the ``Covector``.
        return Covector(values=np.asarray(self.left.flat_on(self.left.coordinates_of(x), self.on)), space=self.right.dual())

    def __call__(self, x: Any, y: Any) -> float:
        return self.covector(x).evaluate(y)
