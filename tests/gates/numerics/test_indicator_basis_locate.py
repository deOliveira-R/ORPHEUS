"""``IndicatorBasis.evaluate`` reads the interval body of the partition its edges cut, and refuses what has no cell.

The cells of an ``IndicatorBasis`` are the intervals between its edges, so ``evaluate`` is the one interval body of a
``RegionPartition`` read at the interior edges: a point that lies on an interior edge belongs to the lower cell, the two end
cells are open, and the cell of a point is the number of interior edges strictly below it. Two refusals sit beside it. Edges that
do not increase strictly are refused at construction (they used to reverse the cells in silence), and a point that is not finite
is refused by ``evaluate`` (it used to land in an end cell).

Every refusal here is an unconditional ``raise`` of the class, so each gate reads the same under ``python -O`` and without it.

* G5d, ``test_g5d_*``: the cell of a point. The oracle of the first row is ``INDICATOR_EVALUATE`` (a record of what the old body
  gave off the cuts, with the inner-owns reading written by hand on them; kind RECORD); the second row is the closed form, the
  number of cuts strictly below the point (kind THEOREM); the third reads a two-axis partition against the same closed form per
  axis, which the one-axis rows cannot see (the C-order flat index).
* G5e, ``test_g5e_*``: the plugin ``_tables/edge_plugin.py`` counts, per ``evaluate`` call, the points on an interior edge. The
  gate runs it in a subprocess on a planted file, so that the census of the gate files that exercise an edge is an instrument with
  a witness.
* G5f, ``test_g5f_*``: the refusals.
"""
from __future__ import annotations

import json
import subprocess
import sys
import textwrap
from pathlib import Path

import numpy as np
import pytest

import orpheus
from orpheus.geometry.manifold import RealSpace
from orpheus.numerics.basis.indicator_basis import IndicatorBasis
from tests.gates.numerics._tables.indicator_evaluate import CELLS, EDGES, POINTS

_BASIS_EDGES = np.array(EDGES)
_ONE_AXIS = "tests/gates/numerics/test_indicator_basis.py::test_partition_of_unity"
_INTERFACE = "tests/gates/geometry/test_region_partition.py::test_g4e_an_interface_value_belongs_to_the_lower_interval"


def _basis() -> IndicatorBasis:
    return IndicatorBasis(edges_per_axis=(_BASIS_EDGES.copy(),), partition_of=RealSpace(1))


def _one_hot(cells: np.ndarray, n: int) -> np.ndarray:
    table = np.zeros((cells.shape[0], n))
    table[np.arange(cells.shape[0]), cells] = 1.0
    return table


@pytest.mark.rests_on(_ONE_AXIS, _INTERFACE)
def test_g5d_evaluate_gives_each_point_the_cell_the_table_records() -> None:
    """The table holds the old cell off the cuts and the inner-owns cell on them, over 4016 points.

    The points are 4000 drawn from ``default_rng(6)`` on (-2, 6), every edge with one ulp either side, and four beyond the
    ends; two of them lie on a cut (1.0 and 3.0), where the old body gave the upper cell. First red: ``evaluate(1.0)`` reads
    cell 1 and the table says 0. Mutation: restore ``side="right"``.
    """
    points = np.array(POINTS)
    cells = np.array(CELLS)
    np.testing.assert_equal((points.shape, cells.shape), ((4016,), (4016,)))
    np.testing.assert_array_equal(_basis().evaluate(points), _one_hot(cells, 3))


@pytest.mark.rests_on(_ONE_AXIS, _INTERFACE)
def test_g5d_the_cell_of_a_point_is_the_number_of_cuts_strictly_below_it() -> None:
    """The closed form, free of the table: ``cell = (x > 1) + (x > 3)``, the end cells open on both sides.

    The same 4016 points, so the 4000 drawn, the ulps and the exterior points are all read; the two points on a cut
    discriminate the convention, and a point on an end edge (0.0, 4.0) belongs to the nearer end cell either way.
    """
    points = np.array(POINTS)
    cells = (points > 1.0).astype(int) + (points > 3.0).astype(int)
    np.testing.assert_array_equal(_basis().evaluate(points), _one_hot(cells, 3))
    np.testing.assert_array_equal(cells, np.array(CELLS))


@pytest.mark.rests_on(_ONE_AXIS, _INTERFACE)
@pytest.mark.parametrize(
    ("x", "cell"),
    [(1.0, 0), (3.0, 1), (float(np.nextafter(1.0, 2.0)), 1), (float(np.nextafter(3.0, 4.0)), 2),
     (float(np.nextafter(1.0, 0.0)), 0), (0.0, 0), (4.0, 2), (-1e300, 0), (1e300, 2)],
    ids=["on-cut-1", "on-cut-3", "ulp-above-1", "ulp-above-3", "ulp-below-1", "first-edge", "last-edge", "far-below", "far-above"],
)
def test_g5d_a_point_on_an_interior_edge_joins_the_lower_cell_and_the_ends_stay_open(x: float, cell: int) -> None:
    """Each convention of the interval body by name: the cuts own downward, the end edges and the far exterior stay in the end cells."""
    np.testing.assert_array_equal(_basis().evaluate(np.array([x])), _one_hot(np.array([cell]), 3))


@pytest.mark.rests_on(_ONE_AXIS, _INTERFACE)
def test_g5d_a_two_axis_partition_is_the_c_order_product_of_its_axes() -> None:
    """On edges ((0, 1, 3), (0, 2, 5, 9)) the cell is ``3 * (x > 1) + (y > 2) + (y > 5)``; the last axis varies fastest.

    The one-axis rows null the flat index, and a swap of the two axes in the ravel changes only this row. The points are the
    cut values of both axes crossed with one ulp either side, plus 2000 drawn from ``default_rng(6)``.
    """
    cuts_x, cuts_y = (1.0,), (2.0, 5.0)

    def near(c: float) -> list[float]:
        return [c, float(np.nextafter(c, -np.inf)), float(np.nextafter(c, np.inf))]

    xs = [v for c in cuts_x for v in near(c)] + [-1.0, 0.0, 3.0, 4.0]
    ys = [v for c in cuts_y for v in near(c)] + [-1.0, 0.0, 9.0, 10.0]
    grid = np.array([(x, y) for x in xs for y in ys])
    drawn = np.random.default_rng(6).uniform(-1.0, 10.0, (2000, 2))
    points = np.concatenate([grid, drawn])
    basis = IndicatorBasis(
        edges_per_axis=(np.array([0.0, 1.0, 3.0]), np.array([0.0, 2.0, 5.0, 9.0])), partition_of=RealSpace(2),
    )
    cells = 3 * (points[:, 0] > 1.0).astype(int) + (points[:, 1] > 2.0).astype(int) + (points[:, 1] > 5.0).astype(int)
    np.testing.assert_equal(basis.n_cells, 6)
    np.testing.assert_array_equal(basis.evaluate(points), _one_hot(cells, 6))


# ── G5e: the plugin that counts the points on an interior edge ──────────────────────────────────────────────────────────
_PLUGIN = "tests.gates.numerics._tables.edge_plugin"
_PLANTED = textwrap.dedent(
    """
    import numpy as np
    from orpheus.geometry.manifold import RealSpace
    from orpheus.numerics.basis.indicator_basis import IndicatorBasis


    def test_four_calls() -> None:
        basis = IndicatorBasis(edges_per_axis=(np.array([0.0, 1.0, 3.0, 4.0]),), partition_of=RealSpace(1))
        basis.evaluate(np.array([1.0]))
        basis.evaluate(np.array([0.5]))
        basis.evaluate(np.array([0.0]))
        try:
            basis.evaluate(np.array([np.nan]))
        except ValueError:
            pass
    """
)


def _run_planted(tmp_path: Path, plugin: str = _PLUGIN) -> list[dict[str, int]]:
    """Run the planted file under ``plugin`` in a subprocess of the same interpreter mode and read the per-call records."""
    root = Path(orpheus.__file__).resolve().parents[1]
    (tmp_path / "test_planted.py").write_text(_PLANTED)
    (tmp_path / "pytest.ini").write_text("[pytest]\n")
    out = tmp_path / "records.json"
    env = {"PATH": "/usr/bin:/bin", "PYTHONPATH": str(root), "ORPHEUS_EDGE_PLUGIN_OUT": str(out)}
    command = [sys.executable, *(["-O"] * sys.flags.optimize), "-m", "pytest", "-p", "no:cacheprovider", "-q", "--color=no",
               "-c", str(tmp_path / "pytest.ini"), "--rootdir", str(tmp_path), "-p", plugin, str(tmp_path / "test_planted.py")]
    done = subprocess.run(command, cwd=tmp_path, env=env, capture_output=True, text=True, timeout=180)
    if done.returncode != 0 or not out.exists():
        raise AssertionError(f"the planted run failed (exit {done.returncode}):\n{done.stdout}\n{done.stderr}")
    return json.loads(out.read_text())


def test_g5e_the_plugin_counts_the_points_on_an_interior_edge_and_not_the_others(tmp_path: Path) -> None:
    """The planted call at x = 1.0 (an interior edge of edges (0, 1, 3, 4)) reads 1; x = 0.5 and the end edge x = 0.0 read 0.

    The fourth call is not finite and reads 0 on an edge and 1 not finite. The interior edge is the control of the census:
    with edges (1, 2, 3) the call at 1.0 is an end edge and would read 0 for any plugin. Mutation: the plugin probes the end
    edges instead; the first call reads 0 and the third reads 1.
    """
    records = _run_planted(tmp_path)
    read = [(r["points"], r["on_edge"], r["nonfinite"]) for r in records]
    np.testing.assert_equal(read, [(1, 1, 0), (1, 0, 0), (1, 0, 0), (1, 0, 1)])


# ── G5f: the refusals ───────────────────────────────────────────────────────────────────────────────────────────────────
def test_g5f_edges_that_do_not_increase_strictly_are_refused_at_construction() -> None:
    """A descending axis, a descending axis among ascending ones, an axis that repeats an edge, an infinite edge, a single edge and a two-dimensional edge array; the first three construct on the base tip.

    Mutation: drop the edge check of ``__post_init__``.
    """
    refused = [
        ((np.array([1e7, 1e3, 1e-5]),), RealSpace(1)),
        ((np.array([0.0, 1.0]), np.array([2.0, 1.0, 0.0])), RealSpace(2)),
        ((np.array([0.0, 1.0, 1.0, 2.0]),), RealSpace(1)),
        ((np.array([-np.inf, 0.0, np.inf]),), RealSpace(1)),
        ((np.array([0.0, 1.0, np.inf]),), RealSpace(1)),
        ((np.array([0.0]),), RealSpace(1)),
        ((np.array([[0.0, 1.0], [2.0, 3.0]]),), RealSpace(1)),
    ]
    for edges, manifold in refused:
        with pytest.raises(ValueError):
            IndicatorBasis(edges_per_axis=edges, partition_of=manifold)


def test_g5f_an_overlap_basis_inherits_the_refusal() -> None:
    """``OverlapBasis`` overrides ``evaluate`` and not the construction, so descending coarse edges are refused there too."""
    from orpheus.numerics.basis.overlap_basis import OverlapBasis

    descending = (np.array([2.5, 1.5, 0.5]),)
    table = np.array([[1.0, 0.0], [0.0, 1.0]])
    with pytest.raises(ValueError):
        OverlapBasis(edges_per_axis=descending, partition_of=RealSpace(1), overlap_table=table, fine=RealSpace(1))
    ascending = OverlapBasis(
        edges_per_axis=(descending[0][::-1].copy(),), partition_of=RealSpace(1), overlap_table=table, fine=RealSpace(1),
    )
    np.testing.assert_array_equal(ascending.evaluate(np.array([0.0, 1.0])), table)


@pytest.mark.parametrize("bad", [np.nan, np.inf, -np.inf], ids=["nan", "+inf", "-inf"])
def test_g5f_a_point_that_is_not_finite_is_refused_by_evaluate(bad: float) -> None:
    """Today ``nan`` and ``+inf`` read the last cell and ``-inf`` the first. Mutation: drop the finiteness check."""
    basis = _basis()
    with pytest.raises(ValueError):
        basis.evaluate(np.array([bad]))
    with pytest.raises(ValueError):
        basis.evaluate(np.array([0.5, bad, 2.0]))  # one bad point refuses the whole call


def test_g5f_a_non_finite_coordinate_on_any_axis_is_refused() -> None:
    """The second coordinate of a two-axis point is read like the first."""
    basis = IndicatorBasis(
        edges_per_axis=(np.array([0.0, 1.0, 3.0]), np.array([0.0, 2.0, 5.0])), partition_of=RealSpace(2),
    )
    with pytest.raises(ValueError):
        basis.evaluate(np.array([[0.5, np.nan]]))
    with pytest.raises(ValueError):
        basis.evaluate(np.array([[np.inf, 1.0]]))


def test_g5f_the_refusals_leave_the_finite_cases_alone() -> None:
    """The positive legs: an ascending basis constructs and a batch of finite points, the exterior included, is answered.

    A refusal that also refused these would turn every other row of this file red for the wrong reason.
    """
    basis = _basis()
    far = np.array([-1e300, -5.0, 0.5, 1e300])
    table = basis.evaluate(far)
    np.testing.assert_array_equal(table.sum(axis=1), np.ones(4))
    np.testing.assert_array_equal(table.argmax(axis=1), np.array([0, 0, 0, 2]))
