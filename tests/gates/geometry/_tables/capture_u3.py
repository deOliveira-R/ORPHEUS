"""Capture ``COORD_MEASURES``: the measure bodies of ``CoordSystem`` that a later unit deletes, read on the tree that holds them.

Run from the repository root on the commit before the orbit volume of a quotient is derived; it rewrites ``coord_measures.py``
beside it::

    PYTHONPATH=. .venv/bin/python tests/gates/geometry/_tables/capture_u3.py

``DENSITY[word]`` is ``CoordSystem.<word>.measure_density`` on ``numpy.linspace(0, 5, 2001)`` for the three words, each value
written as ``float.hex`` so that the table is the bytes; ``AREAS[word]`` is ``compute_areas_1d`` on the edges
``(0, 0.5, 1, 1.7)``; ``SHELLS[word]`` is ``measure_constant * diff(measure_coordinate(edges))`` on the same edges; ``VOLUMES_2D[(nr, nz)]`` is ``compute_volumes_2d(CYLINDRICAL, ...)`` on ``linspace(0, 1.3, nr + 1)`` by
``linspace(-0.4, 0.9, nz + 1)`` for 2x2 and 8x8 cells.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from orpheus.geometry.coord import CoordSystem, compute_areas_1d, compute_volumes_2d

RADII = np.linspace(0.0, 5.0, 2001)
EDGES_1D = np.array([0.0, 0.5, 1.0, 1.7])
CELLS_2D = ((2, 2), (8, 8))


def edges_2d(nr: int, nz: int) -> "tuple[np.ndarray, np.ndarray]":
    """The (r, z) edges of the captured 2-D tables."""
    return np.linspace(0.0, 1.3, nr + 1), np.linspace(-0.4, 0.9, nz + 1)


def _hexes(a: np.ndarray) -> str:
    return "(" + ", ".join(repr(float(x).hex()) for x in np.asarray(a, dtype=float).ravel()) + ",)"


def main() -> None:
    lines = [
        '"""COORD_MEASURES: CoordSystem.measure_density, compute_areas_1d and compute_volumes_2d, captured by capture_u3.py."""',
        "DENSITY = {",
    ]
    for c in CoordSystem:
        lines.append(f"    {c.name!r}: {_hexes(c.measure_density(RADII))},")
    lines += ["}", "AREAS = {"]
    for c in CoordSystem:
        lines.append(f"    {c.name!r}: {_hexes(compute_areas_1d(c, EDGES_1D))},")
    lines += ["}", "SHELLS = {"]
    for c in CoordSystem:
        lines.append(f"    {c.name!r}: {_hexes(c.measure_constant * np.diff(c.measure_coordinate(EDGES_1D)))},")
    lines += ["}", "VOLUMES_2D = {"]
    for nr, nz in CELLS_2D:
        er, ez = edges_2d(nr, nz)
        lines.append(f"    ({nr}, {nz}): {_hexes(compute_volumes_2d(CoordSystem.CYLINDRICAL, er, ez))},")
    lines += ["}", ""]
    (Path(__file__).parent / "coord_measures.py").write_text("\n".join(lines))


if __name__ == "__main__":
    main()
