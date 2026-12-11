r"""The real slab flux sum and its spaces, for the N09 cross-method gates. Not a test module: every function RETURNS data and none asserts.

The pair is the hub's: the in-tree fixture of the source-chart law (``slab_dd_p1``, the ``FissionOperator``'s domain) declares its pair on ``SNProblem.four_spaces`` (the flux sum, its nodal-function test, ``{angular}`` node-tested).
Imports are at call time where they reach ``orpheus.transport``.
"""

from __future__ import annotations

import warnings
from pathlib import Path
from typing import Any

from tests.gates.cross_method import _source_chart_cases as cc

ROOT = Path(__file__).resolve().parents[4]


def flux_space() -> Any:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        problem = cc.problems()["slab_dd_p1"]()
        return cc.atoms(problem)["FissionOperator"].domain


def four() -> Any:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return cc.problems()["slab_dd_p1"]().four_spaces
