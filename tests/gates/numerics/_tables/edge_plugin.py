"""A pytest plugin that records, for every ``IndicatorBasis.evaluate`` call, how many of its points sit on an interior edge or are not finite.

Load it with ``-p tests.gates.numerics._tables.edge_plugin``. Each call is recorded before the wrapped method runs, so a call
that the method refuses is still counted. At the end of the session the records are written as JSON to the file named by the
environment variable ``ORPHEUS_EDGE_PLUGIN_OUT``, one object per call with the keys ``points``, ``on_edge`` and ``nonfinite``.

An *interior edge* is an entry of ``edges[1:-1]`` of an axis: it is a cut between two cells, and the cell that owns a point on it
is the convention under test. The two end edges are not cuts (the end cells are open) and are never counted. The calls counted are
those of ``IndicatorBasis.evaluate`` itself; a subclass that overrides ``evaluate`` (``OverlapBasis``) is not wrapped.
"""
from __future__ import annotations

import json
import os
from typing import Any

import numpy as np
from numpy.typing import NDArray

#: The environment variable that names the file the records are written to.
OUT_ENV = "ORPHEUS_EDGE_PLUGIN_OUT"

RECORDS: list[dict[str, int]] = []


def interior_edges(edges: NDArray) -> NDArray:
    """The edges that are cuts between two cells: every edge but the first and the last."""
    return np.asarray(edges)[1:-1]


def record_of(basis: Any, points: Any) -> dict[str, int]:
    """The reading of one call: the number of points, those on an interior edge of some axis, and those not finite."""
    pts = np.asarray(points, dtype=float)
    if pts.ndim == 1:
        pts = pts[:, None]
    on_edge = np.zeros(pts.shape[0], dtype=bool)
    for axis, edges in enumerate(basis.edges_per_axis):
        if axis < pts.shape[1]:
            on_edge |= np.isin(pts[:, axis], interior_edges(edges))
    return {
        "points": int(pts.shape[0]),
        "on_edge": int(on_edge.sum()),
        "nonfinite": int((~np.isfinite(pts)).any(axis=1).sum()),
    }


def pytest_configure(config: Any) -> None:
    from orpheus.numerics.basis.indicator_basis import IndicatorBasis

    wrapped = IndicatorBasis.evaluate

    def evaluate(self: Any, points: Any, /) -> NDArray:
        RECORDS.append(record_of(self, points))
        return wrapped(self, points)

    setattr(IndicatorBasis, "evaluate", evaluate)


def pytest_sessionfinish(session: Any, exitstatus: int) -> None:
    with open(os.environ[OUT_ENV], "w") as handle:
        json.dump(RECORDS, handle)
