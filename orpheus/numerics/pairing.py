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
        r"""The partner space, ``left.riesz(on=on).dual()`` (not a field: it is a function of the two that are)."""
        return self.left.riesz(on=self.on).dual()

    def covector(self, x: Any) -> Covector:
        r"""The covector of ``right.dual()`` whose values are ``left.flat_on(x, on)``."""
        return Covector(values=np.asarray(self.left.flat_on(self.left.coordinates_of(x), self.on)), space=self.right.dual())

    def __call__(self, x: Any, y: Any) -> float:
        return self.covector(x).evaluate(y)
