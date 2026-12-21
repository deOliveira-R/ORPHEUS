"""Capture ``MATERIAL_ID_AT``: the three Monte Carlo ``material_id_at`` read on the tree that still holds their own bodies.

Run from the repository root on the commit before the one that makes the three routines call the partition's point form; it
rewrites ``material_id_at.py`` beside it::

    PYTHONPATH=. .venv/bin/python tests/gates/mc/_tables/capture_u5.py

Three geometries, each read at 2000 points of ``numpy.random.default_rng(6).uniform(0, p, (2000, 2))`` for its pitch p, then on
the cut rows. The ids at the 2000 drawn points are what the routines answer today (a point on no cut reads the same under
either interface convention). **The ids on the cut rows are written by hand as inner-owns**: an interface value belongs to the
inner (lower) region, whatever today's routine answers, so the slab pin cell and ``MCMesh`` (outer-owns today) differ from the
table on their cuts, which is the first red of the gate. The script prints how many cut rows each routine misses.

* ``slab``: ``default_slab_pin_cell()``, pitch 3.6, boundaries (0.7, 0.9, 2.7, 2.9), materials (0, 1, 2, 1, 0). Cut rows: each
  boundary and one ulp either side, at y = p/2.
* ``concentric``: ``default_concentric_pin_cell()``, pitch 3.6, cuts (0.9, 1.1), materials (2, 1, 0). Cut rows: on each cut
  the two points (c - r_k, c) and (c, c - r_k) (c = p/2; the computed distance is recorded and is exactly r_k at pitch 3.6),
  with one ulp of the moving coordinate either side (the id of each is inner-owns on its computed distance), and the four corners of the pitch box.
* ``mesh``: the slab ``MCMesh`` of ``test_mcmesh_cartesian_lookup`` (edges (0, 0.5, 1.0), materials (2, 0)), pitch 2.0, cut
  (0.5). Cut rows: the cut and one ulp either side, at y = p/2.

Each row of the table is ``(name, pitch, points, ids)``; the points are exact ``repr`` floats, the drawn ones first.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

import orpheus
from orpheus.geometry import Domain, TranslationDeck
from orpheus.mc.solver import MCMesh, default_concentric_pin_cell, default_slab_pin_cell
from orpheus.mesh import CellsByCount, Mesher

N_DRAWN = 2000


def drawn(pitch: float) -> list[tuple[float, float]]:
    return [(float(x), float(y)) for x, y in np.random.default_rng(6).uniform(0.0, pitch, (N_DRAWN, 2))]


def around(v: float) -> tuple[float, float, float]:
    return float(np.nextafter(v, -np.inf)), float(v), float(np.nextafter(v, np.inf))


def slab_rows() -> tuple[list[tuple[float, float]], list[int]]:
    pitch, cuts, mats = 3.6, (0.7, 0.9, 2.7, 2.9), (0, 1, 2, 1, 0)
    pts = []
    ids = []
    for k, cut in enumerate(cuts):
        below, at, above = around(cut)
        for x, region in ((below, k), (at, k), (above, k + 1)):
            pts.append((x, pitch / 2.0))
            ids.append(mats[region])
    return pts, ids


def concentric_rows() -> tuple[list[tuple[float, float]], list[int], list[float]]:
    pitch, cuts, mats = 3.6, (0.9, 1.1), (2, 1, 0)
    c = pitch / 2.0
    pts, ids, dist = [], [], []
    for k, r in enumerate(cuts):
        for axis in (0, 1):
            low = c - r
            for v in around(low):
                p = (v, c) if axis == 0 else (c, v)
                d = float(np.sqrt((p[0] - c) ** 2 + (p[1] - c) ** 2))
                # Inner-owns by hand on the computed distance: d <= r_k is region k, otherwise the next. At r = 1.1 the
                # computed distance of the ulp below is 1.1 as well (it rounds), so that row is on the cut, not beyond it.
                region = next(j for j, rr in enumerate((*cuts, np.inf)) if d <= rr)
                pts.append(p)
                ids.append(mats[region])
                dist.append(d)
    for p in ((0.0, 0.0), (pitch, 0.0), (0.0, pitch), (pitch, pitch)):
        pts.append(p)
        ids.append(mats[-1])
        dist.append(float(np.hypot(p[0] - c, p[1] - c)))
    return pts, ids, dist


def mesh_rows() -> tuple[list[tuple[float, float]], list[int]]:
    pitch, cut, mats = 2.0, 0.5, (2, 0)
    pts, ids = [], []
    for x, region in zip(around(cut), (0, 0, 1)):
        pts.append((x, pitch / 2.0))
        ids.append(mats[region])
    return pts, ids


def _material(routine, x: float, y: float) -> int:
    """The material at ``(x, y)`` of a pin-cell domain (one verb, ``material_at``) or of an ``MCMesh`` (its ``material_id_at``)."""
    if isinstance(routine, Domain):
        return int(routine.material_at((x, y)))
    return routine.material_id_at(x, y)


def main() -> None:
    assert Path(orpheus.__file__).resolve().is_relative_to(Path.cwd().resolve()), orpheus.__file__
    slab = default_slab_pin_cell()
    conc = default_concentric_pin_cell()
    mesh = Mesher(Domain.slab((0.0, 0.5, 1.0), (2, 0), left=TranslationDeck(), right=TranslationDeck())
                  ).partition(CellsByCount.uniform_width(1)).mesh
    mc_mesh = MCMesh(mesh, pitch=2.0)
    cut_pts = {"slab": slab_rows(), "concentric": concentric_rows()[:2], "mesh": mesh_rows()}
    dists = concentric_rows()[2]
    # Each recorded radial row: on the cut exactly (the middle of each triple) at pitch 3.6.
    for i, (d, r) in enumerate(zip(dists[:12], [0.9] * 6 + [1.1] * 6)):
        if i % 3 == 1:
            assert d == r, (i, d, r)
    rows = []
    for name, pitch, routine in (("slab", 3.6, slab), ("concentric", 3.6, conc), ("mesh", 2.0, mc_mesh)):
        pts = drawn(pitch)
        ids = [_material(routine, x, y) for x, y in pts]
        cp, ci = cut_pts[name]
        missed = sum(_material(routine, x, y) != i for (x, y), i in zip(cp, ci))
        print(f"{name}: {len(pts)} drawn points, {len(cp)} cut rows, today's routine misses {missed} of them")
        rows.append((name, pitch, tuple(pts) + tuple(cp), tuple(ids) + tuple(ci)))
    out = Path(__file__).with_name("material_id_at.py")
    lines = [
        '"""``MATERIAL_ID_AT``: the three Monte Carlo ``material_id_at`` on the tree before they called the partition.',
        "",
        "Captured by ``capture_u5.py`` beside this file (read its docstring for the points and for which ids are written by hand).",
        "Each row is ``(name, pitch, points, ids)``; the points are exact ``repr`` floats, the 2000 drawn ones first and then the cut rows.",
        "The radial cut rows of ``concentric`` are exact: the computed distance of each middle row equals its radius at pitch 3.6.",
        '"""',
        "from __future__ import annotations",
        "",
        f"RADIAL_DISTANCES: tuple[float, ...] = {tuple(dists)!r}",
        "",
        "MATERIAL_ID_AT: tuple[tuple[str, float, tuple[tuple[float, float], ...], tuple[int, ...]], ...] = (",
    ]
    for name, pitch, pts, ids in rows:
        lines.append(f"    ({name!r}, {pitch!r},")
        lines.append(f"     {pts!r},")
        lines.append(f"     {ids!r}),")
    lines.append(")")
    out.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
