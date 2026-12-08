r"""The real slab flux sum and its spaces, for the N09 cross-method gates. Not a test module: every function RETURNS data and none asserts.

The pair is built from the in-tree fixture of the source-chart law (``slab_dd_p1``, the ``FissionOperator``'s domain): the flux sum, the importance ``flux.dual().riesz(on={angular, spatial})``, and the
pair ``TrialTest(flux, importance, {angular})``. Imports are at call time where they reach ``orpheus.transport``.
"""

from __future__ import annotations

import warnings
from pathlib import Path
from typing import Any

from orpheus.numerics.trial_test import TrialTest
from tests.gates.cross_method import _source_chart_cases as cc

ANGULAR = frozenset({"angular"})
ROOT = Path(__file__).resolve().parents[4]


def flux_space() -> Any:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        problem = cc.problems()["slab_dd_p1"]()
        return cc.atoms(problem)["FissionOperator"].domain


def four() -> Any:
    from orpheus.transport.four_spaces import FourSpaces

    flux = flux_space()
    return FourSpaces(TrialTest(flux, flux.dual().riesz(on={"angular", "spatial"}), ANGULAR))
