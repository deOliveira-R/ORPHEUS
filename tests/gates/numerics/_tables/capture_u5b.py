"""Capture ``INDICATOR_EVALUATE``: the cell ``IndicatorBasis.evaluate`` returned before it called the interval body of the partition.

Run from the repository root on the commit before the one that makes ``IndicatorBasis.evaluate`` read the cuts of a
``RegionPartition``; it rewrites ``indicator_evaluate.py`` beside it::

    PYTHONPATH=. .venv/bin/python tests/gates/numerics/_tables/capture_u5b.py

The basis is the one-axis partition with edges (0, 1, 3, 4), whose cuts are the interior edges 1 and 3. The points are
4000 of ``numpy.random.default_rng(6).uniform(-2, 6, 4000)``, then every edge and one ulp either side of it, then four points
beyond the end edges. Off the cuts the table records the cell the old body returned. On a cut the old body gave the
point to the upper cell (``side="right"``), and the table records the lower cell instead, written by hand as the inner-owns
reading: a point on an interior edge joins the lower cell, the number of cuts strictly below it. The script refuses to
write unless the old body differs from the table on exactly the points that lie on a cut, and nowhere else.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

import orpheus
from orpheus.geometry.manifold import RealSpace
from orpheus.numerics.basis.indicator_basis import IndicatorBasis

EDGES = (0.0, 1.0, 3.0, 4.0)
CUTS = EDGES[1:-1]
FAR = (-5.0, -0.5, 4.5, 9.0)


def points_of() -> np.ndarray:
    drawn = np.random.default_rng(6).uniform(-2.0, 6.0, 4000)
    near = [f(e) for e in EDGES for f in (lambda e: e, lambda e: np.nextafter(e, -np.inf), lambda e: np.nextafter(e, np.inf))]
    return np.concatenate([drawn, np.asarray(near, dtype=float), np.asarray(FAR, dtype=float)])


def inner_owns(value: float) -> int:
    """The cell of a point under the inner-owns reading: the number of cuts strictly below it."""
    return sum(1 for cut in CUTS if cut < value)


def main() -> None:
    assert Path(orpheus.__file__).resolve().is_relative_to(Path.cwd().resolve()), orpheus.__file__
    pts = points_of()
    basis = IndicatorBasis(edges_per_axis=(np.asarray(EDGES),), partition_of=RealSpace(1))
    old = basis.evaluate(pts).argmax(axis=1)
    cells = np.array([inner_owns(v) for v in pts])
    on_cut = np.isin(pts, CUTS)
    differ = old != cells
    if not np.array_equal(differ, on_cut):
        raise SystemExit(f"the old body differs from the inner-owns reading off the cuts: {int((differ & ~on_cut).sum())} points")
    if not on_cut.any() or not differ.any():
        raise SystemExit("no point on a cut: the table would carry no convention")
    lines = [
        '"""``INDICATOR_EVALUATE``: the cell ``IndicatorBasis.evaluate`` gave each point before it called the interval body of the partition.',
        "",
        "Captured by ``capture_u5b.py`` beside this file (read its docstring for the points and the one convention that differs).",
        "The basis has edges (0, 1, 3, 4). ``POINTS`` are exact ``repr`` floats and ``CELLS[i]`` is the cell of ``POINTS[i]``.",
        '"""',
        "from __future__ import annotations",
        "",
        f"EDGES: tuple[float, ...] = {EDGES!r}",
        "",
        "POINTS: tuple[float, ...] = (" + ", ".join(repr(float(v)) for v in pts) + ",)",
        "",
        "CELLS: tuple[int, ...] = (" + ", ".join(str(int(k)) for k in cells) + ",)",
    ]
    out = Path(__file__).with_name("indicator_evaluate.py")
    out.write_text("\n".join(lines) + "\n")
    print(out, "written;", len(pts), "points,", int(on_cut.sum()), "on a cut, all differing from the old body")


if __name__ == "__main__":
    main()
