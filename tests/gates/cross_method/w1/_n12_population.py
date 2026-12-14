r"""The populations of the N12 gates (#794): the 610 axes, the 13 production spaces, the 74 angular face legs. Not a test module: every function RETURNS data or raises.

The 610-axis population is the one the record ``tests/gates/numerics/w1/axis_digests_794.json`` was taken on: the factor axes of every summand of the 40 face sums of ``_face_carrier_population`` (536 with the rule axes below
minus the restricted tiers), the restricted tier of the angular axis of each summand of the 25 angular sums (kept indices ``range(0, n, 2)``, ``(0,)`` for one ordinate), and, for each of the 61 rules of ``_axis_form_population``,
the bulk axis and the face axis of each coordinate with a non-zero mean cosine. The keys are the record's.
"""

from __future__ import annotations

import functools
import inspect
from typing import Any

import numpy as np

from tests.gates.cross_method import test_member_seam_builders as mb
from tests.gates.cross_method.w1 import _axis_form_population as pop
from tests.gates.cross_method.w1 import _face_carrier_population as fp
from tests.gates.cross_method.w1 import _n11_fixtures as fx


def face_axis(quadrature: Any, a: int) -> Any:
    """The angular axis of the face whose normal is coordinate ``a`` on ``quadrature``: the bulk's points with the form ``|c_a| w``.

    N12-BASE-BRANCH (removed in build commit C5 of #794): the first branch spells the base's keyword ``face_axis=``; G7 and G8 fail while ``Axis.of_quadrature`` takes it, so this branch cannot outlive the unit.
    """
    from orpheus.numerics.axis import Axis

    if "face_axis" in inspect.signature(Axis.of_quadrature).parameters:  # N12-BASE-BRANCH
        return Axis.of_quadrature(quadrature, "angular", face_axis=a)  # N12-BASE-BRANCH
    from orpheus.numerics.measure import DiscreteMeasure
    from orpheus.numerics.metric import DiagonalMetric

    cosine = np.asarray(quadrature.mean_axis_cosine(a), dtype=float)
    return Axis.of_measure(DiscreteMeasure(index_set=quadrature.index_set, form=DiagonalMetric(np.abs(cosine) * np.asarray(quadrature.weights, dtype=float))), "angular")


def spaces13() -> dict[str, Any]:
    """The 13 production spaces: the 7 fixtures of ``_n11_fixtures`` and the 6 spaces of ``test_member_seam_builders``."""
    spaces = {n: fx.space(n) for n in fx.SPACE_NAMES}
    for n, (build, _) in mb._spaces().items():
        spaces["mb:" + n] = build()
    return spaces


def leaves(space: Any, prefix: str = "") -> list[tuple[str, Any]]:
    from orpheus.numerics.space import TensorSpace

    if isinstance(space, TensorSpace):
        return [(prefix, space)]
    out: list[tuple[str, Any]] = []
    for label, summand in space.summands:
        out += leaves(summand, prefix + "/" + label)
    return out


def restricted_kept(n: int) -> tuple[int, ...]:
    return tuple(range(0, n, 2)) if n > 1 else (0,)


def population_610() -> dict[str, Any]:
    """``{key: axis}``, 610 entries, in the record's key order."""
    out: dict[str, Any] = {}
    for name, family, S in fp.face_sums():
        for label, summand in S.summands:
            for f in summand.factors:
                out[f"{name}/{label}/{f.axis.label}"] = f.axis
            if family == "angular":
                a = summand.axis("angular")
                out[f"{name}/{label}/restricted"] = a.restricted(restricted_kept(a.shape[0]))
    from orpheus.numerics.axis import Axis

    for rname, build in pop._rules():
        q = build()
        out[f"rule:{rname}:bulk"] = Axis.of_quadrature(q)
        for a in range(3):
            if np.any(np.asarray(q.mean_axis_cosine(a)) != 0):
                out[f"rule:{rname}:face{a}"] = face_axis(q, a)
    return out


def angular_legs() -> list[tuple[str, str, Any]]:
    """The 74 legs ``(sum name, face key, summand)`` of the 25 angular sums, read from the problems of :func:`angular_problems`, so that a leg and its rule (:func:`leg_rule`) are of ONE problem instance."""
    return [(f"{name}.angular", label, summand) for name, problem in angular_problems().items() for label, summand in problem.angular_trace.summands]


def one_axis_space(axis: Any) -> Any:
    """The tensor space of one factor on ``axis``, in the chart its form says (a formless axis is a formless measure slot)."""
    from orpheus.numerics.declaration import Coord
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.factor import Factor, FormlessVariance, Kind, Subquotient, Variance
    from orpheus.numerics.space import TensorSpace

    n = int(np.prod(axis.shape))
    kernel = getattr(axis.form, "kernel", None)
    sk = Subquotient.whole(n) if kernel is None or len(getattr(kernel, "indices", ())) == 0 else Subquotient(Coord(n, tuple(range(n))), kernel)
    variance = FormlessVariance.MEASURE if type(axis.form).__name__ == "NoForm" else Variance(Kind.MEASURE, VarianceChart.DENSITY)
    return TensorSpace.of_axes(Factor(axis, variance, sk))


def bare_axis(label: str, shape: tuple[int, ...], form: Any) -> Any:
    """A hand-declared finite-set axis: points on the finite support the label names, with ``form``.

    N12-BASE-BRANCH (removed in build commit C5 of #794): the base spells it with the ``Declared`` origin.
    """
    from orpheus.numerics.axis import Axis

    if hasattr(Axis, "on_finite_set"):
        return Axis.on_finite_set(label, shape, form)
    from orpheus.numerics.axis import BasisKind, Declared  # N12-BASE-BRANCH

    return Axis(label, shape, origin=Declared(BasisKind.NODAL, form))  # N12-BASE-BRANCH


def twin_axis(axis: Any) -> Any:
    """The axis of the same content built by hand through ``Axis.of_measure``: the nodes, the support and the form of ``axis`` and no provenance.

    N12-BASE-BRANCH (removed in build commit C5 of #794): the base rebuilds the measure from nodes, weights and support; after the unit the measure is the pair (index set, form) the axis already stores.
    """
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.measure import DiscreteMeasure

    formed = getattr(axis, "formed", None)
    if formed is not None:
        return Axis.of_measure(DiscreteMeasure(index_set=axis.index_set, form=axis.form), axis.label)
    return Axis.of_measure(DiscreteMeasure(nodes=np.asarray(axis.nodes), weights=np.asarray(axis.form.weights), support=axis.support), axis.label)  # N12-BASE-BRANCH


def angular_factor(quadrature: Any, a: int) -> Any:
    """The face-angular factor of the face on coordinate ``a`` of ``quadrature``, built by the one face mint."""
    from orpheus.numerics import trace as T

    names = ("x", "y", "z")
    face = T.FaceSpec(key=names[a] + "max", cell_shape=(), measure=np.array(1.0), positions=np.zeros((1, 3)))
    return T._angular_factor(face, quadrature)


def live_dimension(space: Any) -> int:
    sk = space.factors[0].sk
    live = sk.live
    return len(live) if live is not None else int(space.factors[0].axis.shape[0])


def rule_pairs() -> list[tuple[str, int, Any]]:
    """The (rule, face-axis) pairs a trace exists on: 163 of the 61 rules x 3 coordinates (those with a non-zero cosine somewhere)."""
    out = []
    for rname, build in pop._rules():
        q = build()
        for a in range(3):
            if np.any(np.asarray(q.mean_axis_cosine(a))):
                out.append((rname, a, q))
    return out


@functools.cache
def angular_problems() -> dict[str, Any]:
    """The 25 problems whose angular trace is read, by the name ``fp.face_sums`` uses without its ``.angular`` suffix."""
    return {name: build() for name, build in fp.angular_problem_builders().items()}


def leg_rule(sum_name: str) -> Any:
    """The posed quadrature of the angular sum ``sum_name`` (``<problem>.angular``)."""
    return angular_problems()[sum_name.removesuffix(".angular")].quad
