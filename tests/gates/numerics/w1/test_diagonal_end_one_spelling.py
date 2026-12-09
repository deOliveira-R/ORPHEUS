r"""G10a: the diagonal form's two ends have one spelling, whatever the origin of its axis (N10a, #756; spec 6.11-a and 7.11-a rows A1 and A2).

A1 reads source text (``ast`` and ``re`` over ``pathlib``), never an import, so no row of it feeds production a wrong form. A1a: ``orpheus/numerics/factor.py`` names neither
``FromFrame`` nor ``_masked_reciprocal`` (no ``ast.Name``, import alias or attribute of either). A1b: ``_masked_reciprocal`` is defined nowhere under ``orpheus/``. A1c: no tag
``ELEGANCE-DEBT[guard]`` naming issue 756 survives in ``orpheus/`` (the token is built by concatenation, so this file does not find itself and the scan is ``orpheus/`` only). A1p is the
positive control of the three scans: ONE planted source string carries one member of each, and a clean planted source reads zero of each.

A2: for 3 diagonal frame heads (``level_symmetric(4)`` L = 2, ``folded_product(2, 4)`` L = 1, ``gauss_legendre(8)`` L = 2) and the two charts of one quadrature axis, the two ends of the
factor are a ``DiagonalMetric`` on DENSITY whose weights are the axis form's bytes, and a ``DualMetric`` whose primal is a ``DiagonalMetric`` with the same weight bytes on INTEGRATED; for 3
dense frame heads (``folded_product(2, 4)`` L = 2, ``product(4, 4)`` L = 2, ``level_symmetric(4)`` L = 3) both ends are ``DenseMetric`` and the INTEGRATED end has the content digest of the
DENSITY end flipped. A form is never an argument of an axis, so no row feeds a wrong form: that state is unspellable (witness: G03d, ``test_axis_form_derived.py``).

First red at ``1f6d87214``: A1a, A1b, A1c red (both names present, 1 definition, 4 tokens), A1p green by design (it is the control); A2 red on 3 of 8 factors (the 3 diagonal heads read
``(DualMetric, DiagonalMetric)``). Mutations: A1, a string splice into the scanned TEXT (the import and a branch back into ``factor.py``; a ``def _masked_reciprocal`` into ``metric.py``; one token
into a comment), each 1 reading red; A2, the base ``Factor._face_of`` put back reddens 3 of 8. Exact on any host: source text and classes.
"""

from __future__ import annotations

import ast
import re
from pathlib import Path

import numpy as np
import pytest

pytestmark = pytest.mark.foundation

ROOT = Path(__file__).resolve().parents[4]
PACKAGE = ROOT / "orpheus"
FACTOR_SOURCE = PACKAGE / "numerics" / "factor.py"
TAG = re.compile("ELEGANCE-DEBT" + r"\[guard\] #" + "756" + r"(?!\d)")
_DIAGONAL_HEADS = (("level_symmetric", (4,), 2), ("folded_product", (2, 4), 1), ("gauss_legendre", (8,), 2))
_DENSE_HEADS = (("folded_product", (2, 4), 2), ("product", (4, 4), 2), ("level_symmetric", (4,), 3))


def _require(cond: object, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _named(tree: ast.AST, name: str) -> int:
    """Occurrences of ``name`` as an ``ast.Name``, an import alias (``name`` or ``asname``) or an attribute, anywhere in the tree."""
    count = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Name) and node.id == name:
            count += 1
        elif isinstance(node, ast.alias) and name in (node.name, node.asname):
            count += 1
        elif isinstance(node, ast.Attribute) and node.attr == name:
            count += 1
    return count


def _defined(tree: ast.AST, name: str) -> int:
    """Definitions of ``name``: a function, a class or an assignment target."""
    count = 0
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and node.name == name:
            count += 1
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name) and node.target.id == name:
            count += 1
        elif isinstance(node, ast.Assign):
            count += sum(isinstance(t, ast.Name) and t.id == name for t in node.targets)
    return count


def frame_branch_count(source: str) -> int:
    return _named(ast.parse(source), "FromFrame")


def reciprocal_reference_count(source: str) -> int:
    return _named(ast.parse(source), "_masked_reciprocal")


def reciprocal_definition_count(source: str) -> int:
    return _defined(ast.parse(source), "_masked_reciprocal")


def token_count(source: str) -> int:
    return len(TAG.findall(source))


def _package_sources() -> dict[Path, str]:
    out = {p: p.read_text() for p in sorted(PACKAGE.rglob("*.py")) if "__pycache__" not in p.parts}
    _require(len(out) > 100 and FACTOR_SOURCE in out, f"the scan of orpheus/ read {len(out)} files and not factor.py: the walk is vacuous")
    return out


def test_factor_names_neither_the_frame_branch_nor_the_masked_reciprocal() -> None:
    source = FACTOR_SOURCE.read_text()
    branch, reference = frame_branch_count(source), reciprocal_reference_count(source)
    _require(branch == 0 and reference == 0, f"orpheus/numerics/factor.py names FromFrame {branch} time(s) and _masked_reciprocal {reference} time(s); a diagonal form has one spelling whatever the origin of its axis")


def test_the_masked_reciprocal_is_defined_nowhere() -> None:
    found = {p.relative_to(ROOT).as_posix(): n for p, s in _package_sources().items() if (n := reciprocal_definition_count(s))}
    _require(not found, f"_masked_reciprocal is defined in {found}; it is retired")


def test_no_tag_names_756_in_the_package() -> None:
    found = {p.relative_to(ROOT).as_posix(): n for p, s in _package_sources().items() if (n := token_count(s))}
    _require(not found, f"{sum(found.values())} ELEGANCE-DEBT[guard] token(s) name #756 in {found}; the debt is paid")


def test_the_scans_read_a_planted_source() -> None:
    planted = (
        "class Factor:\n"
        "    def _face_of(self, density, chart):\n"
        "        if isinstance(self.axis.origin, FromFrame):\n"
        "            return _masked_reciprocal(density)  # " + "ELEGANCE-DEBT" + "[guard] #" + "756" + " the head's own spelling\n"
        "        return density\n"
        "\n"
        "\n"
        "def _masked_reciprocal(w):\n"
        "    return w\n"
    )
    clean = "class Factor:\n    def _face_of(self, density, chart):\n        return density\n"
    reads = lambda s: (frame_branch_count(s), reciprocal_reference_count(s), reciprocal_definition_count(s), token_count(s))  # noqa: E731
    _require(reads(planted) == (1, 1, 1, 1), f"the scans read (branch, reference, definition, token) = {reads(planted)} on the planted source, expected (1, 1, 1, 1)")
    _require(reads(clean) == (0, 0, 0, 0), f"the scans read {reads(clean)} on a clean source, expected (0, 0, 0, 0)")
    near = "ELEGANCE-DEBT" + "[guard] #" + "7561"
    _require(token_count(near) == 0, "the token scan reads issue 7561 as issue 756")


def _ends(factor) -> dict:
    return {factor.chart: factor.form, factor.riesz().chart: factor.riesz().form}


def test_a_diagonal_factor_has_one_end_pair() -> None:
    from orpheus.numerics.axis import Axis, VarianceChart
    from orpheus.numerics.factor import Factor, Kind
    from orpheus.numerics.frame_faces import angular_frame, basis_space
    from orpheus.numerics.metric import DenseMetric, DiagonalMetric, DualMetric
    from orpheus.numerics.quadrature.directional import Quadrature
    from orpheus.values.content import content_digest

    def head(factory: str, args: tuple[int, ...], L: int):
        return basis_space(angular_frame(getattr(Quadrature, factory)(*args), L)).factors[0]

    diagonal = {f"diagonal head {fac}{args} L={L}": head(fac, args, L) for fac, args, L in _DIAGONAL_HEADS}
    axis = Axis.of_quadrature(Quadrature.gauss_legendre(8))
    diagonal |= {f"quadrature axis, {chart.name}": Factor.whole_on(axis, Kind.MEASURE, chart) for chart in VarianceChart}
    bad: list[str] = []
    for label, factor in diagonal.items():
        ends = _ends(factor)
        weights = np.ascontiguousarray(factor.axis.form.weights).tobytes()
        density, integrated = ends[VarianceChart.DENSITY], ends[VarianceChart.INTEGRATED]
        ok = (
            isinstance(density, DiagonalMetric)
            and np.ascontiguousarray(density.weights).tobytes() == weights
            and isinstance(integrated, DualMetric)
            and isinstance(integrated.primal, DiagonalMetric)
            and np.ascontiguousarray(integrated.primal.weights).tobytes() == weights
        )
        if not ok:
            bad.append(f"{label}: ({type(density).__name__}, {type(integrated).__name__}) on (DENSITY, INTEGRATED)")
    for fac, args, L in _DENSE_HEADS:
        ends = _ends(head(fac, args, L))
        density, integrated = ends[VarianceChart.DENSITY], ends[VarianceChart.INTEGRATED]
        ok = isinstance(density, DenseMetric) and isinstance(integrated, DenseMetric) and content_digest(integrated) == content_digest(density.flipped())
        if not ok:
            bad.append(f"dense head {fac}{args} L={L}: ({type(density).__name__}, {type(integrated).__name__}) on (DENSITY, INTEGRATED)")
    _require(not bad, f"{len(bad)} of {len(diagonal) + len(_DENSE_HEADS)} factors are off the one end pair: {bad}")
