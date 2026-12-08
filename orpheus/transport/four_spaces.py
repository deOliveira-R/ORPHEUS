r"""The four spaces of a transport problem, read from the trial/test pair (concept ``four``).

A :class:`~orpheus.numerics.trial_test.TrialTest` holds the pair ``(trial, test, node_tested)`` and derives its residual and functional spaces under structural names. Transport reads the same four
spaces under its own names: the **flux** lives in the trial space, the **source** in the residual space (where :math:`A u - q` lives), the **importance** in the test space and the **response** in the
functional space. :class:`~orpheus.transport.four_spaces.FourSpaces` is that reading: it holds the pair and nothing else, and each name is a read-only property of one member, so no space is stored twice.
"""

from __future__ import annotations

from dataclasses import dataclass

from orpheus.numerics.direct_sum import SpaceArms
from orpheus.numerics.pairing import DualPairing
from orpheus.numerics.trial_test import TrialTest


@dataclass(frozen=True)
class FourSpaces:  # concept: four | role: head | kind: element
    r"""The flux, source, importance and response spaces of one pair, under transport's names (:ref:`spaces-trial-test-four`)."""

    pair: TrialTest

    @property
    def flux(self) -> SpaceArms:
        r"""The space of the unknown: the pair's ``trial``."""
        return self.pair.trial

    @property
    def source(self) -> SpaceArms:
        r"""The space of the source and the residual :math:`A u - q`: the pair's ``residual_space``."""
        return self.pair.residual_space

    @property
    def importance(self) -> SpaceArms:
        r"""The space of the test functions: the pair's ``test``."""
        return self.pair.test

    @property
    def response(self) -> SpaceArms:
        r"""The space of an output functional: the pair's ``functional_space``."""
        return self.pair.functional_space

    def importance_source(self) -> DualPairing:
        r"""The pairing of the importance with the source: ``DualPairing(importance, node_tested)``, whose derived partner is the source."""
        return DualPairing(self.importance, self.pair.node_tested)

    def response_flux(self) -> DualPairing:
        r"""The pairing of the response with the flux: ``DualPairing(response, node_tested)``, whose derived partner is the flux."""
        return DualPairing(self.response, self.pair.node_tested)
