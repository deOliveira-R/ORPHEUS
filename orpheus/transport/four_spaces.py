r"""The four spaces of a transport problem, read from the trial/test pair (concept ``four``).

A :class:`~orpheus.numerics.trial_test.TrialTest` holds the pair ``(trial, test, node_tested)`` and derives its residual and functional spaces under structural names. Transport reads the same four
spaces under its own names: the **flux** lives in the trial space, the **source** in the residual space (where :math:`A u - q` lives), the **importance** in the test space and the **response** in the
functional space. :class:`FourSpaces` is that reading: it holds the pair and nothing else, and each name is a read-only property of one member, so no space is stored twice.
"""

from __future__ import annotations

from dataclasses import dataclass

from orpheus.numerics.direct_sum import SpaceArms
from orpheus.numerics.space import FunctionSpace
from orpheus.numerics.trial_test import TrialTest


@dataclass(frozen=True)
class FourSpaces:  # concept: four | role: head | kind: element
    r"""The flux, source, importance and response spaces of one pair, under transport's names."""

    pair: TrialTest

    @property
    def flux(self) -> SpaceArms:
        return self.pair.trial

    @property
    def source(self) -> FunctionSpace:
        return self.pair.residual_space

    @property
    def importance(self) -> SpaceArms:
        return self.pair.test

    @property
    def response(self) -> FunctionSpace:
        return self.pair.functional_space
