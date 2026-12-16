"""Capture ``REGION_CONTAINING``: ``ConcentricPartition.region_containing`` read on the tree that still holds its own interval body.

Run from the repository root on the commit before the one that makes ``region_containing`` a delegate of
``LevelCuts.interval_of``; it rewrites ``region_containing.py`` beside it::

    PYTHONPATH=. .venv/bin/python tests/gates/geometry/_tables/capture_u4.py

The four partitions are the ones of the interface-convention gate. Each is read at 2000 points of
``numpy.random.default_rng(6).uniform(lo, 4.0, 2000)`` (a fresh generator per partition; ``lo = -3`` on the slab and ``0``
on the distance charts) followed by every breakpoint and one ulp either side of it. The ulp below ``0.0`` on a distance
chart is left out: that value is refused (``test_chord.py``, the negative-distance gate), so it has no region to record.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

import orpheus
from orpheus.geometry.chart import Chart
from orpheus.geometry.chord import ConcentricPartition
from orpheus.geometry.coord import CoordSystem

PARTITIONS = (
    ("cartesian", CoordSystem.CARTESIAN, (-1.0, 0.5, 2.0), -3.0),
    ("cylindrical_hollow", CoordSystem.CYLINDRICAL, (0.0, 0.5, 1.0, 2.0), 0.0),
    ("spherical_shell", CoordSystem.SPHERICAL, (0.5, 1.0, 2.0), 0.0),
    ("cylindrical_single", CoordSystem.CYLINDRICAL, (0.0, 2.0), 0.0),
)


def points_of(coord: CoordSystem, breakpoints: tuple[float, ...], lo: float) -> np.ndarray:
    drawn = np.random.default_rng(6).uniform(lo, 4.0, 2000)
    near = [f(v) for v in breakpoints for f in (lambda v: v, lambda v: np.nextafter(v, -np.inf), lambda v: np.nextafter(v, np.inf))]
    near = [v for v in near if coord is CoordSystem.CARTESIAN or v >= 0.0]
    return np.concatenate([drawn, np.asarray(near, dtype=float)])


def main() -> None:
    assert Path(orpheus.__file__).resolve().is_relative_to(Path.cwd().resolve()), orpheus.__file__
    lines = [
        '"""``REGION_CONTAINING``: the regions ``ConcentricPartition.region_containing`` returned on the tree before it became a delegate.',
        "",
        "Captured by ``capture_u4.py`` beside this file (read its docstring for the points and the exclusion). Each row is",
        "``(coordinate system name, breakpoints, points, regions)``; the points are exact ``repr`` floats.",
        '"""',
        "from __future__ import annotations",
        "",
        "REGION_CONTAINING: tuple[tuple[str, tuple[float, ...], tuple[float, ...], tuple[int, ...]], ...] = (",
    ]
    for label, coord, bp, lo in PARTITIONS:
        pts = points_of(coord, bp, lo)
        regions = ConcentricPartition(Chart(coord), bp).region_containing(pts)
        lines.append(f"    ({coord.name!r}, {bp!r},")
        lines.append("     (" + ", ".join(repr(float(v)) for v in pts) + ",),")
        lines.append("     (" + ", ".join(str(int(k)) for k in regions) + ",)),")
    lines.append(")")
    out = Path(__file__).with_name("region_containing.py")
    out.write_text("\n".join(lines) + "\n")
    print(out, "written")


if __name__ == "__main__":
    main()
