r"""G03d, G03h, G03i: the axis carries one form from one home, the origin that minted it (N03, spec 7.4).

G03d. A weight and a form are not arguments of an axis on any of the five mints (``of_measure``, ``of_quadrature``, ``of_basis``, ``of_frame``,
``on_finite_set``): ``Axis(label, shape, weights=w, formed=...)`` raises ``TypeError`` for ``w`` equal to what the stored object determines and for ``w``
disagreeing, a third positional argument raises, and ``Axis(..., form=DiagonalMetric(w), formed=...)`` raises ``TypeError``; ``Axis.of_measure`` and
``Axis.of_quadrature`` carry the measure's weights in ``axis.form``; the retired guard tag does not appear in ``numerics/axis.py``, the wave-tagged
issues of the ledger gate do not name it, and no ``determined_weights`` definition remains in ``orpheus/``.

G03h. ``Axis.restricted((0, 2))`` has shape ``(2,)``, the principal submatrix as its form, a ``restriction`` record (the parent's content digest and the
indices), points on the counting support, and refusals on a rank-2 axis, a ``Modal`` parent, an unsorted set, a repeated index and an empty set (fragment
"sorted ascending and unique") and on a dense parent (a declared edge tagged ``SCOPE-BOUNDARY[guard]``); a restricted axis and a ``Declared`` axis of equal
content compare unequal.

G03i (re-spelled at N12 C2 of #794: the face is the summand's key, ``face_axis=`` is retired). The angular axis of the face ``xmin``, ``ymin``, ``zmin`` of the trace
of ``product(2, 4)`` has form ``Diag(abs(cosine) * w + 0.0)`` with zeros exactly where the cosine is ``0.0``, an identity different from the bulk axis; a key naming
no coordinate and the face of a 1-D rule along ``y`` (an all-kernel form, minted by the retired keyword) are refused.

Exact on any host (each comparison is of a computation with the computation it must equal; the counts are exact). First red at ``ff305e0f``: G03d is
behavioural (a ``weights=`` equal to the measure's is accepted: red against ``TypeError``; a disagreeing one is a ``ValueError``; the ``form=`` call is
already a ``TypeError``: green; the retired tag appears once); G03h is import-only on ``Axis.restricted``; G03i's ``face_axis=`` is a ``TypeError``.
Mutations: re-add the ``weights`` and ``form`` keywords, accepted and ignored (G03d); drop ``restriction`` from the identity (G03h); the cosine in place of
``abs(cosine)`` (G03i: the gate's own ``array_equal`` reddens, no refusal intervenes).
"""

from __future__ import annotations

import ast
import re
from pathlib import Path

import numpy as np
import pytest
from tests.gates.numerics._declared_support import declared_axis
from orpheus.geometry.face import Face
from tests.gates.cross_method.w1._trace_gate_fixtures import hand_orbit_space

pytestmark = pytest.mark.foundation


def _require(cond: object, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _orpheus_root() -> Path:
    import orpheus

    return Path(orpheus.__file__).parent


def _arms() -> list[tuple[str, tuple[str, tuple[int, ...]], object, np.ndarray]]:
    """``(mint, (label, shape), formed, weights the stored object determines or ones)`` for the five mints."""
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.basis.spherical_harmonic_basis import SphericalHarmonicBasis
    from orpheus.numerics.frame_faces import angular_frame, basis_space
    from orpheus.numerics.quadrature.directional import Quadrature

    q = Quadrature.gauss_legendre(4)
    b = SphericalHarmonicBasis(L=1)
    fr = angular_frame(Quadrature.level_symmetric(4), 2)
    head = basis_space(fr).axes[0]
    shape_b = (int(b.layout.shape[0]),)
    mints = (
        ("of_measure", Axis.of_measure(q, "x"), np.asarray(q.weights, dtype=float)),
        ("of_quadrature", Axis.of_quadrature(q), np.asarray(q.weights, dtype=float)),
        ("of_basis", Axis.of_basis(b), np.ones(shape_b)),
        ("of_frame", Axis.of_frame(fr), np.ones(head.shape)),
        ("on_finite_set", Axis.on_finite_set("s", (3,)), np.ones(3)),
    )
    return [(name, (axis.label, axis.shape), axis.formed, w) for name, axis, w in mints]


def test_no_weights_or_form_argument_on_any_mint() -> None:
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.metric import DiagonalMetric

    arms = _arms()
    _require(len(arms) == 5, f"{len(arms)} mints built, expected the five")
    for arm, (label, shape), formed, w in arms:
        for name, kw in (("equal weights", {"weights": w}), ("disagreeing weights", {"weights": 2.0 * w + 1.0}), ("form=", {"form": DiagonalMetric(w)})):
            try:
                Axis(label, shape, formed=formed, **kw)  # type: ignore[arg-type]
            except TypeError:
                continue
            except Exception as e:
                pytest.fail(f"[{arm}] {name}: raised {type(e).__name__} ({str(e)[:80]}), not TypeError")
            pytest.fail(f"[{arm}] {name}: the axis was constructed")
        try:
            Axis(label, shape, w, formed=formed)  # type: ignore[misc]
        except TypeError:
            pass
        else:
            pytest.fail(f"[{arm}] a third positional argument was accepted")


def test_the_generator_arms_carry_their_measure_in_the_form() -> None:
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.metric import DiagonalMetric
    from orpheus.numerics.quadrature.directional import Quadrature

    q = Quadrature.gauss_legendre(4)
    w = np.asarray(q.weights) + 0.0
    for name, ax in (("of_measure", Axis.of_measure(q, "x")), ("of_quadrature", Axis.of_quadrature(q))):
        _require(isinstance(ax.form, DiagonalMetric), f"{name}: the form is {type(ax.form).__name__}")
        _require(np.asarray(ax.form.weights).tobytes() == np.ascontiguousarray(w).tobytes(), f"{name}: the form's weights are not the measure's")


def test_the_retired_guard_and_its_properties_are_gone() -> None:
    from tests.gates import test_elegance_debt_is_tagged as ledger

    axis_src = (_orpheus_root() / "numerics" / "axis.py").read_text()
    _require("ELEGANCE-DEBT[guard] #710" not in axis_src, "numerics/axis.py still carries the retired guard's tag")
    _require(710 not in ledger._WAVE_TAGGED_ISSUES, "the ledger gate's wave-tagged issues still name the retired guard")
    files = sorted(_orpheus_root().rglob("*.py"))
    _require(len(files) > 200, f"the census reads {len(files)} files")
    defs = [
        f"{p.relative_to(_orpheus_root())}:{n.lineno}"
        for p in files
        for n in ast.walk(ast.parse(p.read_text()))
        if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)) and n.name == "determined_weights"
    ]
    _require(not defs, f"{len(defs)} definitions of determined_weights remain: {defs}")
    _require(re.search(r"\bdetermined_weights\b", axis_src) is None, "numerics/axis.py still names determined_weights")


def test_axis_restricted() -> None:
    from orpheus.numerics.axis import Axis, BasisKind, Modal
    from orpheus.numerics.metric import DenseMetric, DiagonalMetric, MetricSide
    from orpheus.numerics.declaration import Coord
    from orpheus.numerics.quadrature.directional import Quadrature
    ax = Axis.of_quadrature(Quadrature.gauss_legendre(4))
    r = ax.restricted((0, 2))
    _require(r.shape == (2,), f"the restricted axis has shape {r.shape}")
    _require(np.array_equal(r.form.weights, np.asarray(ax.form.weights)[[0, 2]]), "the form is not the principal submatrix")
    _require(r.restriction is not None and r.restriction.parent_key == ax.index_set_key and tuple(r.restriction.indices) == (0, 2), f"the restriction record is {r.restriction}")
    # N12 C3 (#794): the cut keeps its parent's nodes and support (F9), is nodal, declares no fibration (a subset of a rule is not a rule) and makes no claim
    _require(r.kind is BasisKind.NODAL and r.support == ax.support and np.array_equal(r.nodes, np.asarray(ax.nodes)[[0, 2]]), "the cut does not keep its parent's nodes and support")
    _require(getattr(r.index_set, "fibration", None) is None, "the cut declares a fibration")
    refusals = (
        ("unsorted", lambda: ax.restricted((2, 0))),
        ("repeated", lambda: ax.restricted((1, 1))),
        ("empty", lambda: ax.restricted(())),
        ("rank 2", lambda: Axis.on_finite_set("r2", (2, 2)).restricted((0,))),
        ("modal", lambda: declared_axis("m", (3,), Modal(np.ones(3))).restricted((0,))),
        (
            "dense parent",
            lambda: Axis.on_finite_set("d", (3,), DenseMetric.of(np.diag([1.0, 2.0, 3.0]), kernel=Coord(3, ()), side=MetricSide.METRIC)).restricted((0, 1)),
        ),
    )
    for label, call in refusals:
        try:
            call()
        except ValueError as e:
            if label in ("unsorted", "repeated"):
                _require("sorted ascending and unique" in str(e), f"[{label}] the refusal does not say 'sorted ascending and unique': {e}")
        else:
            pytest.fail(f"[{label}] restricted accepted it")
    declared = Axis.on_finite_set("angular", (2,), DiagonalMetric(np.asarray(ax.form.weights)[[0, 2]]))
    _require(r != declared and r.content_digest != declared.content_digest, "a restricted axis equals a Declared axis of equal content")


def test_the_dense_parent_edge_is_tagged() -> None:
    from tests.gates import test_elegance_debt_is_tagged as ledger

    src = (_orpheus_root() / "numerics" / "axis.py").read_text()
    lines = src.splitlines()
    sites = [i for i, ln in enumerate(lines) if "SCOPE-BOUNDARY[guard]" in ln]
    _require(bool(sites), "numerics/axis.py carries no SCOPE-BOUNDARY[guard] (the dense-parent edge of Axis.restricted)")
    _require(not ledger._boundary_violations_in(src, label="axis.py"), "a boundary tag of axis.py lacks machinery, ruling or revisit")


def test_face_weighted_quadrature_axis() -> None:
    r"""G03i, re-spelled at N12 C2 (#794): the face is the key of the summand, so the face form is read off the trace mint's angular axis."""
    import numpy as np  # noqa: F811
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.quadrature.directional import Quadrature
    from orpheus.numerics.trace import FaceSpec, trace_space
    from tests.gates.cross_method.w1 import _trace_gate_fixtures as g

    def face_axis(q, key):
        positions = np.zeros((1, 3))
        return trace_space((FaceSpec(key, (1,), np.ones(1), positions, space=hand_orbit_space(np.asarray(positions).shape[1])),), q, g.hand_energy_factor(1)).summand(key).axis("angular")

    q = Quadrature.product(2, 4)
    w = np.asarray(q.weights)
    for k, key in enumerate((Face(0, -1), Face(1, -1), Face(2, -1))):
        c = np.asarray(q.mean_axis_cosine(k))
        a = face_axis(q, key)
        fw = np.asarray(a.form.weights)
        _require(np.array_equal(fw, np.abs(c) * w + 0.0), f"face {key}: the form is not abs(cosine) * w")
        _require(bool(np.array_equal(c == 0.0, fw == 0.0)), f"face {key}: the zeros of the form are not the zeros of the cosine")
    _require(face_axis(q, Face(0, -1)) != Axis.of_quadrature(q), "the face-weighted axis has the identity of the bulk axis")
    if __debug__:  # the not-a-face refusal is a misuse check, stripped by -O; its witness is test_face_door.py
        try:
            face_axis(q, "xmin")
        except TypeError:
            pass
        else:
            pytest.fail("a face name was accepted as a face key (the one door from a name is Face.parse)")
    try:
        face_axis(Quadrature.gauss_legendre(4), Face(1, -1))
    except ValueError as e:
        _require("genuine mu_y cosines" in str(e), f"the face of a 1-D rule along y is refused for another reason: {e}")
    else:
        pytest.fail("the all-kernel face of a 1-D rule along y was minted")