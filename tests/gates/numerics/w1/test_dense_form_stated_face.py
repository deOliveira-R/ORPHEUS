r"""G03q: the stated face of a dense form is content (N03, spec 7.4; the user's ruling of 2026-11-24).

On the 21 harness Grams (17 frame-built, 4 hand-written), each built once in this process as the frame's own spelling,
``d = DenseMetric.of(DenseMetric.symmetrised(G), kernel=k, side=MetricSide.GRAM)``: ``dataclasses.replace(d)`` keeps both faces' bytes; ``d.flipped().flipped()`` has the
stated matrix and the face of ``d``; ``d.flipped()``'s ``matrix`` and ``inverse_matrix`` are ``d``'s ``inverse_matrix`` and ``matrix``; the form stated as
``G+`` (``DenseMetric.of(d.matrix, kernel=k, side=METRIC)``) has a content digest different from ``d``'s (21 of 21: a field differs) and the same ``metric``
face bytes; one stated matrix at the two faces is two digests; ``replace(d, inverse_matrix=)`` and ``replace(d, matrix=)`` raise (both are derived);
``inverse_of`` is not an attribute of ``DenseMetric`` and ``DenseMetric.of(m, kernel=k)`` without ``side`` raises ``TypeError``; a matrix stated at either
face is taken as stored (``.matrix`` has the bytes of the matrix handed, the other face is its exact-count inverse); and, by ``ast``, no ``replace(`` in
``orpheus/`` passes a dense form's own field (``form``, ``side``, ``stated``, ``kernel``, ``matrix`` or ``inverse_matrix``) except the ONE in
``DenseMetric.flipped``, which is the flip: ``flipped`` is ``replace`` of the face, so a ``replace`` of a dense form's face anywhere else is the flip
spelled by hand, and a ``replace`` of its pair is a second form built beside the constructor. The ``ast`` leg reads keywords, not the receiver's type, so
a ``replace`` on a form that passes none of the six fields is outside it.

Exact on any host: every byte comparison is of a computation with the same computation (``replace``, a double flip) or a field with itself; the gate
does not assert the host-arithmetic count of Grams on which ``replace`` moved the gram face before the unit. First red at ``ff305e0f``: import-only
(``MetricSide``, ``flipped`` and the ``side`` keyword do not exist). Mutations: the second face re-derived from ``matrix`` (the N01 defect: the flip is not the other
face), ``flipped()`` returns ``self``, ``side`` dropped from the content, ``inverse_of`` kept as a method.
"""

from __future__ import annotations

import ast
import dataclasses
import textwrap
from pathlib import Path

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _fixtures as fx

pytestmark = pytest.mark.foundation

_FIELDS = {"form", "side", "stated", "kernel", "matrix", "inverse_matrix"}

#: The one ``replace`` of a dense form's field in ``orpheus/``: the flip itself (``DenseMetric.flipped`` is ``replace`` of the face).
_FLIP_SITE = ("numerics/metric.py", "DenseMetric", "flipped")


def _require(cond: object, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _grams() -> list[tuple[str, np.ndarray, object]]:
    out = []
    for family, _text, build in fx.frame_families():
        gram = np.asarray(build(), dtype=float)
        kernel, _ = fx.declared_kernel_of(family, gram)
        out.append((family, gram, kernel))
    return out


def test_the_stated_face_is_content() -> None:
    from orpheus.numerics.declaration import Coord
    from orpheus.numerics.metric import DenseMetric, MetricSide
    from orpheus.values.content import content_digest

    grams = _grams()
    _require(len(grams) == 21, f"{len(grams)} Grams, expected the 21 of the harness")
    for family, gram, k in grams:
        d = DenseMetric.of(DenseMetric.symmetrised(gram), kernel=k, side=MetricSide.GRAM)
        r = dataclasses.replace(d)
        _require(d.matrix.tobytes() == r.matrix.tobytes() and d.inverse_matrix.tobytes() == r.inverse_matrix.tobytes(), f"[{family}] replace moved a face")
        ff = d.flipped().flipped()
        _require(ff.stated.tobytes() == d.stated.tobytes() and ff.side is d.side, f"[{family}] two flips are not the identity")
        f = d.flipped()
        _require(f.side is not d.side, f"[{family}] flipped() kept the face")
        _require(f.matrix.tobytes() == d.inverse_matrix.tobytes() and f.inverse_matrix.tobytes() == d.matrix.tobytes(), f"[{family}] flipped() is not the other face")
        as_metric = DenseMetric.of(d.matrix, kernel=k, side=MetricSide.METRIC)
        _require(content_digest(as_metric) != content_digest(d), f"[{family}] the form stated as G+ has the digest of inverse_of(G)'s form")
        _require(as_metric.matrix.tobytes() == d.matrix.tobytes(), f"[{family}] the metric face of the form stated as G+ differs")
        _require(content_digest(DenseMetric.of(d.stated, kernel=k, side=MetricSide.METRIC)) != content_digest(DenseMetric.of(d.stated, kernel=k, side=MetricSide.GRAM)), f"[{family}] the face is not content")
        # a matrix stated at either face is taken as stored; the other face is the exact-count inverse
        m = np.ascontiguousarray(d.stated)
        at_metric = DenseMetric.of(m, kernel=k, side=MetricSide.METRIC)
        at_gram = DenseMetric.of(m, kernel=k, side=MetricSide.GRAM)
        _require(at_metric.matrix.tobytes() == m.tobytes() and at_gram.inverse_matrix.tobytes() == m.tobytes(), f"[{family}] a stated matrix was not taken as stored")
        _require(at_metric.inverse_matrix.tobytes() == at_gram.matrix.tobytes(), f"[{family}] the second faces of the two statements differ")
    _, _, k0 = grams[0]
    d0 = DenseMetric.of(DenseMetric.symmetrised(grams[0][1]), kernel=k0, side=MetricSide.GRAM)
    for kw in ("inverse_matrix", "matrix"):
        try:
            dataclasses.replace(d0, **{kw: d0.matrix})
        except (TypeError, ValueError):
            pass
        else:
            pytest.fail(f"replace(d, {kw}=) was accepted: the field is derived")
    _require(not hasattr(DenseMetric, "inverse_of"), "DenseMetric still has inverse_of")
    try:
        DenseMetric.of(np.eye(3), kernel=Coord(3, ()))  # type: ignore[call-arg]
    except TypeError:
        pass
    else:
        pytest.fail("DenseMetric.of(m, kernel=k) without a face was accepted")


def test_no_replace_in_orpheus_passes_a_dense_forms_field() -> None:
    import orpheus

    root = Path(orpheus.__file__).parent
    files = sorted(root.rglob("*.py"))
    _require(len(files) > 200, f"the census reads {len(files)} files")
    hits = []
    exempt = []
    n_replace = 0
    for p in files:
        tree = ast.parse(p.read_text())
        owner: dict[ast.AST, tuple[str, str]] = {}
        for cls in (c for c in ast.walk(tree) if isinstance(c, ast.ClassDef)):
            for fn in (f for f in cls.body if isinstance(f, ast.FunctionDef)):
                for inner in ast.walk(fn):
                    owner[inner] = (cls.name, fn.name)
        for n in ast.walk(tree):
            if isinstance(n, ast.Call) and ((isinstance(n.func, ast.Name) and n.func.id == "replace") or (isinstance(n.func, ast.Attribute) and n.func.attr == "replace" and isinstance(n.func.value, ast.Name) and n.func.value.id == "dataclasses")):
                n_replace += 1
                if any(k.arg in _FIELDS for k in n.keywords):
                    site = f"{p.relative_to(root)}:{n.lineno}"
                    (exempt if (p.relative_to(root).as_posix(), *owner.get(n, ("", ""))) == _FLIP_SITE else hits).append(site)
    _require(n_replace > 20, f"the census saw {n_replace} replace calls: the filter dropped them")
    _require(len(exempt) == 1, f"{len(exempt)} replace calls in DenseMetric.flipped pass the face, expected 1: the flip is not replace of the face ({exempt})")
    _require(not hits, f"{len(hits)} of {n_replace} replace calls pass a dense form's field outside DenseMetric.flipped: {hits}")


def _callee_name(call: ast.Call) -> str:
    f = call.func
    return f.id if isinstance(f, ast.Name) else f.attr if isinstance(f, ast.Attribute) else ""


def _calls_named(source: str, name: str) -> list[int]:
    """The line numbers of the calls in ``source`` whose callee is the name ``name`` (``name(...)`` or ``mod.name(...)``); a ``case name():`` pattern is no ``Call``."""
    return [n.lineno for n in ast.walk(ast.parse(source)) if isinstance(n, ast.Call) and _callee_name(n) == name]


def _rst_samples(text: str) -> list[str]:
    """The ``.. code-block:: python`` bodies of an ``rst`` page that parse as Python."""
    lines, out, i = text.splitlines(), [], 0
    while i < len(lines):
        if lines[i].strip().startswith(".. code-block:: python"):
            body, i = [], i + 1
            while i < len(lines) and (not lines[i].strip() or lines[i].startswith(" ")):
                body.append(lines[i])
                i += 1
            try:
                ast.parse(textwrap.dedent("\n".join(body)))
            except SyntaxError:
                continue
            out.append(textwrap.dedent("\n".join(body)))
        else:
            i += 1
    return out


def census_dense_metric_calls(root: Path) -> tuple[int, int]:
    """``(calls, files read)``: the calls named ``DenseMetric`` in the ``.py`` files of ``orpheus/`` and ``tests/`` under ``root`` and in the parsing python code blocks of ``docs/``."""
    n, read = 0, 0
    for sub in ("orpheus", "tests"):
        for p in sorted((root / sub).rglob("*.py")):
            try:
                n += len(_calls_named(p.read_text(), "DenseMetric"))
            except SyntaxError:
                continue
            read += 1
    for p in sorted((root / "docs").rglob("*.rst")):
        if "_build" in p.parts:
            continue
        for sample in _rst_samples(p.read_text()):
            n += len(_calls_named(sample, "DenseMetric"))
            read += 1
    return n, read


def test_a_dense_metric_is_constructed_only_through_of() -> None:
    r"""The construction of a ``DenseMetric`` is ``DenseMetric.of`` alone: the census over ``orpheus/``, ``tests/`` and the parsing python code blocks of
    ``docs/`` counts 0 calls whose callee is the name ``DenseMetric`` (a ``case DenseMetric():`` pattern is no call), the one construction being the
    ``cls(...)`` inside ``DenseMetric.of``, located by AST (1 site); and ``orpheus/`` constructs ``_DenseForm`` once, in that same ``of`` (the tests build one, in
    ``test_content_identity_metric.py``, the content test of the pair itself). Positive control: a source string spelling the construction
    counts 1, and a ``case DenseMetric():`` string counts 0. First red: at ``9a0ab3e6f`` the census counts 120 calls (42 files)."""
    import orpheus

    _require(_calls_named("x = DenseMetric(m, kernel=k, face=f)", "DenseMetric") == [1], "the census does not count a direct construction")
    _require(_calls_named("x = metric.DenseMetric(m, kernel=k, face=f)", "DenseMetric") == [1], "the census does not count a qualified construction")
    _require(_calls_named("match v:\n    case DenseMetric():\n        pass\n", "DenseMetric") == [], "the census counts a class pattern as a call")

    root = Path(orpheus.__file__).parent.parent
    n, read = census_dense_metric_calls(root)
    _require(read > 1000, f"the census read {read} sources: the walk dropped them")
    _require(n == 0, f"{n} calls named DenseMetric outside DenseMetric.of: the constructor is DenseMetric.of")

    tree = ast.parse((root / "orpheus" / "numerics" / "metric.py").read_text())
    dense = [c for c in tree.body if isinstance(c, ast.ClassDef) and c.name == "DenseMetric"]
    of = [f for c in dense for f in c.body if isinstance(f, ast.FunctionDef) and f.name == "of"]
    _require(len(dense) == 1 and len(of) == 1, f"DenseMetric.of is not located by AST ({len(dense)} classes, {len(of)} of)")
    site = [c for c in ast.walk(of[0]) if isinstance(c, ast.Call) and _callee_name(c) == "cls"]
    _require(len(site) == 1, f"{len(site)} cls(...) calls in DenseMetric.of, expected the one exempt construction")

    in_of = [c for c in ast.walk(of[0]) if isinstance(c, ast.Call) and _callee_name(c) == "_DenseForm"]
    total = sum(len(_calls_named(p.read_text(), "_DenseForm")) for p in sorted((root / "orpheus").rglob("*.py")))
    _require(len(in_of) == 1, f"{len(in_of)} _DenseForm constructions in DenseMetric.of, expected 1")
    _require(total == 1, f"orpheus/ constructs _DenseForm {total} times, expected the 1 in DenseMetric.of")
