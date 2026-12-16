"""The retirement of ``Chart`` (W6 U6), held structurally: G6b, G6c and G6e of ``.claude/plans/ontology_w6_spec.md``.

- **G6b.** No production class is named ``Chart``, ``DirectionDomain``, ``LineDomain``, ``DirectionShape`` or
  ``LineShape`` (DW7 of ``tools/ontology/w6_donewhen.py``, which reads ``orpheus/`` outside ``derivations/``: the
  references keep their own ``DirectionShape`` and ``LineShape`` in ``orpheus/derivations/common/body_forms.py``, ruling
  S1 of U6), and no function of ``geometry/`` branches on an attribute that relabels the coordinate word (DW2b, read in
  ``geometry``). First red `[M]` at a4433fbbd: DW7 reads 5 and DW2b reads 11 in ``geometry``.
- **G6c.** ``cp/solver.py`` names no ``Chart`` and imports nothing from ``orpheus.geometry.chart`` (AST). First red: it
  imported ``Chart`` at a4433fbbd.
- **G6e.** :class:`~orpheus.geometry.chord.ConcentricPartition` holds the orbit space, a level cut and a pose, and
  nothing else (its digest has no chart leg; ``test_content_identity_geometry.py`` varies the three). First red: a
  ``chart`` field at a4433fbbd.

The scans are the done-when script's own predicates; each is shown to read a planted member first (X1).
"""
from __future__ import annotations

import ast
import dataclasses
import pathlib

from orpheus.geometry.chord import ConcentricPartition
from tests.gates._retired import _controls
from tools.ontology import w6_donewhen as dw

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
_HERE = "tests/gates/geometry/test_chart_retired.py::"


def _planted(source: str, rel: str = "orpheus/geometry/_planted.py") -> dict:
    return {rel: dw.parse_source(source)}


def test_the_scans_read_a_planted_second_head_and_a_planted_relabel_branch() -> None:
    """X1 for G6b: a planted ``class Chart`` is one DW7 member; a planted branch on ``kept_columns == 3`` is one DW2b
    member in ``geometry``."""
    assert dw.scan_dw7(_planted("class Chart:\n    pass\n")).count == 1
    branch = "def f(chart):\n    if chart.kept_columns == 3:\n        return 1\n    return 0\n"
    assert [m.path for m in dw.scan_dw2b(_planted(branch)).members] == ["orpheus/geometry/_planted.py"]


def test_g6b_no_second_head_and_no_relabel_branch_in_geometry() -> None:
    tree = dw.load_tree(REPO_ROOT)
    heads = dw.scan_dw7(tree)
    assert heads.count == 0, [str(m) for m in heads.members]
    branches = [str(m) for m in dw.scan_dw2b(tree).members if dw.package_of(m.path) == "geometry"]
    assert not branches, branches


def _names_chart(source: str) -> list[str]:
    hits = []
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, ast.ImportFrom) and node.module == "orpheus.geometry.chart":
            hits.append(f"line {node.lineno}: from orpheus.geometry.chart import ...")
        elif isinstance(node, ast.Name) and node.id == "Chart":
            hits.append(f"line {node.lineno}: Chart")
        elif isinstance(node, ast.Attribute) and node.attr == "Chart":
            hits.append(f"line {node.lineno}: .Chart")
    return hits


def test_g6c_the_cp_solver_names_no_chart() -> None:
    assert len(_names_chart(_controls.PLANTED_CHART_IMPORT)) == 2      # X1: the planted import and read are both found
    hits = _names_chart((REPO_ROOT / "orpheus" / "cp" / "solver.py").read_text())
    assert not hits, hits


def test_g6e_a_concentric_partition_holds_its_orbit_space_its_level_cut_and_its_pose() -> None:
    assert tuple(f.name for f in dataclasses.fields(ConcentricPartition)) == ("quotient", "levels", "pose")
