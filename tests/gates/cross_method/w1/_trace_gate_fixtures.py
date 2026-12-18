"""The fixtures and the hand rules of the N06 trace gates (G06a to G06q).

Not a test module. Every function RETURNS data and none asserts. Nothing here imports ``orpheus.numerics.trace``, ``trace_faces`` or any other name unit N06
adds at module level: each gate row imports what it reads inside the row, so collection succeeds on the base and each row fails with its own line.

The hand rules are written from the definitions and never call a production predicate: the face form of the angular factor is ``abs(mean_axis_cosine) * weights``,
a kernel is ``flatnonzero(form == 0.0)``, a view's local position is ``searchsorted`` into its sorted indices.
"""

from __future__ import annotations

import numpy as np

RULES: tuple[str, ...] = ("product(4,4)", "lebedev(17)", "level_symmetric(4)", "lebedev(13)")


def rule(name: str):
    from orpheus.numerics.quadrature import Quadrature

    return {
        "product(4,4)": lambda: Quadrature.product(4, 4),
        "lebedev(17)": lambda: Quadrature.lebedev(17),
        "level_symmetric(4)": lambda: Quadrature.level_symmetric(4),
        "lebedev(13)": lambda: Quadrature.lebedev(13),
    }[name]()


def scheme(name: str):
    from orpheus.transport.spatial import DiamondDifference, LinearDiscontinuous

    return {"DD": DiamondDifference, "LD": LinearDiscontinuous}[name]()


def cart2d():
    """The ``_phase_space_cases`` mesh: faces ``xmin``, ``xmax`` of 2 cells and ``ymin``, ``ymax`` of 3 cells, ``nx = 3``, ``ny = 2``, ``ng = 2``."""
    from tests.gates.transport import _phase_space_cases as cases

    return cases.GEOMETRIES["cart2d"]()


def box3d_problem():
    """The 3-D box of ``test_keff_estimator_gate.py::_d3_vacuum_sn_mesh``: 6 faces, ``xmin`` and ``xmax`` of shape ``(3, 2)``, ``ymin`` and ``ymax`` of shape ``(4, 2)``, ``zmin`` and ``zmax`` of shape ``(4, 3)`` (measured, qa-B P2)."""
    from tests.gates.sn.eigenvalue.test_keff_estimator_gate import _d3_vacuum_sn_mesh

    return _d3_vacuum_sn_mesh()


def energy_factor(mesh):
    """The problem's own bulk energy factor (an ``EnergyAxis``), the factor production's ``angular_bulk_space`` reuses."""
    return mesh.bulk_space.factor("energy")


def hand_energy_factor(ng: int):
    """A plain energy factor built by hand: ``Declared(NODAL, NoForm)`` under ``FormlessVariance.MEASURE``. NOT the production factor (an ``EnergyAxis``); only for the hand-built summands of the restriction laws, which never read the energy slot's origin."""
    from orpheus.numerics.axis import Axis, BasisKind
    from orpheus.numerics.factor import FormlessVariance, Factor, Subquotient
    from orpheus.numerics.metric import NoForm

    return Factor(Axis.on_finite_set("energy", (ng,), NoForm()), FormlessVariance.MEASURE, Subquotient.whole(ng))


def hand_face_form(q, axis_index: int) -> np.ndarray:
    """The face form ``|c| w`` of the angular factor, from the definition."""
    return np.abs(np.asarray(q.mean_axis_cosine(axis_index))) * np.asarray(q.weights)


def hand_face_angular_axis(q, axis_index: int):
    """The angular axis of the face whose normal is coordinate ``axis_index``: the bulk's own points with the form ``|c| w``, built by hand (the trace mint's spelling; the face is the summand's key, not an argument of ``Axis``)."""
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.measure import DiscreteMeasure
    from orpheus.numerics.metric import DiagonalMetric

    return Axis.of_measure(DiscreteMeasure(index_set=q.index_set, form=DiagonalMetric(hand_face_form(q, axis_index))), "angular")


def hand_tangential(q, axis_index: int) -> tuple[int, ...]:
    """The tangential set: the exact zero weights of the face form."""
    return tuple(int(k) for k in np.flatnonzero(hand_face_form(q, axis_index) == 0.0))


def hand_face_axis_and_sign(key: "Face") -> tuple[int, int]:
    """``(axis_index, sign)`` of a face. The hand oracles below read the cosine at the face's axis index, which is the
    section's column only on a Cartesian section (whose columns are a prefix of ``(0, 1, 2)``): every fixture of this module
    is one (:func:`hand_orbit_space`)."""
    return key.axis, key.sign


def hand_orbit_space(width: int):
    """The orbit space a hand face's positions are points of: the Cartesian section of dimension ``width`` (the width of
    the positions)."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.domain import orbit_space_of

    return orbit_space_of(CoordSystem.CARTESIAN, width)


def hand_outflow(q, key: "Face") -> tuple[int, ...]:
    axis, sign = hand_face_axis_and_sign(key)
    return tuple(int(k) for k in np.flatnonzero(sign * np.asarray(q.mean_axis_cosine(axis)) > 0.0))


def hand_inflow(q, key: "Face") -> tuple[int, ...]:
    axis, sign = hand_face_axis_and_sign(key)
    return tuple(int(k) for k in np.flatnonzero(sign * np.asarray(q.mean_axis_cosine(axis)) < 0.0))


def hand_flat_weight(q, key: "Face", shape: tuple[int, ...]) -> np.ndarray:
    """The flat weight of a face slot of ``shape``: ``|c| w`` along the leading (angular) slot, constant along every other slot, C order."""
    axis, _ = hand_face_axis_and_sign(key)
    form = hand_face_form(q, axis)
    return np.ascontiguousarray(np.broadcast_to(form.reshape((form.shape[0],) + (1,) * (len(shape) - 1)), shape)).reshape(-1)


def hand_net_current(q, key: "Face", view: np.ndarray) -> np.ndarray:
    """``sum_m sign_m |c_m| w_m view[m]``: the covector ``sign * |c| w`` against the view, ``sign`` from the cosines' signs and the face's sign."""
    axis, face_sign = hand_face_axis_and_sign(key)
    c = np.asarray(q.mean_axis_cosine(axis))
    sign = np.sign(face_sign * c)
    covector = sign * hand_face_form(q, axis)
    return np.einsum("m,m...->...", covector, view)


def hand_face_area_cart2d_like(mesh, key: "Face") -> np.ndarray:
    """The face-cell areas of a Cartesian mesh by the definition: the transverse widths, outer product in ascending axis order (the arithmetic of the face area: widths of the transverse axes, multiplied in ascending axis order)."""
    edges = [np.asarray(a.edges, float) for a in mesh.axes]
    axis, _ = hand_face_axis_and_sign(key)
    widths = [np.diff(e) for i, e in enumerate(edges) if i != axis]
    if not widths:
        return np.asarray(1.0)
    out = widths[0]
    for w in widths[1:]:
        out = np.multiply.outer(out, w)
    return out


def view_of(summand, half_indices):
    """The summand with its angular axis restricted at ``half_indices``, built by hand from ``Axis.restricted`` (as ``p25`` does)."""
    from orpheus.numerics.factor import Kind, Factor, Subquotient, Variance
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.space import TensorSpace

    idx = tuple(int(i) for i in half_indices)
    angular = summand.factor("angular")
    restricted = Factor(angular.axis.restricted(idx), Variance(Kind.MEASURE, VarianceChart.DENSITY), Subquotient.whole(len(idx)))
    return TensorSpace.of_axes(restricted, *[summand.factor(label) for label in summand.labels if label != "angular"])


def hand_summand(q, key: "Face", positions: np.ndarray, cell_shape: tuple[int, ...], ng: int, tail: tuple[int, ...] = ()):
    """A face summand built by hand (no ``numerics.trace``) from ``TensorSpace``, ``Factor`` and a ``FromMeasure`` spatial axis, as ``p25`` does; counting weights.
    The spatial support is the Cartesian orbit space the positions are points of (:func:`hand_orbit_space`)."""
    from orpheus.numerics.axis import Axis, BasisKind
    from orpheus.numerics.declaration import Coord
    from orpheus.numerics.factor import Factor, Kind, Subquotient, Variance
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.measure import DiscreteMeasure
    from orpheus.numerics.space import TensorSpace

    md = Variance(Kind.MEASURE, VarianceChart.DENSITY)
    axis_index, _ = hand_face_axis_and_sign(key)
    angular_axis = hand_face_angular_axis(q, axis_index)
    n = int(np.prod(angular_axis.shape))
    kernel = hand_tangential(q, axis_index)
    angular = Factor(angular_axis, md, Subquotient(Coord(n, tuple(range(n))), Coord(n, kernel)))
    cells = int(np.prod(cell_shape)) if cell_shape else 1
    spatial = Factor(
        Axis.of_measure(DiscreteMeasure(nodes=np.asarray(positions), weights=np.ones(cells), support=hand_orbit_space(np.asarray(positions).shape[1])), "spatial", tuple(cell_shape)),
        md, Subquotient.whole(cells))
    factors = [angular, hand_energy_factor(ng), spatial]
    if tail:
        factors.append(Factor(Axis.on_finite_set("moments", tuple(tail)), md, Subquotient.whole(int(np.prod(tail)))))
    return TensorSpace.of_axes(*factors)


def cart2d_face_positions(mesh, key: "Face") -> tuple[np.ndarray, tuple[int, ...]]:
    """The face-cell positions of a 2-D Cartesian face in C order: the face coordinate on the face's axis, the cell centres on the transverse axis."""
    ex, ey = (np.asarray(a.edges, float) for a in mesh.axes)
    cx, cy = (ex[:-1] + ex[1:]) / 2, (ey[:-1] + ey[1:]) / 2
    if key.axis == 0:
        return np.array([[ex[0] if key.sign < 0 else ex[-1], y] for y in cy]), (len(cy),)
    return np.array([[x, ey[0] if key.sign < 0 else ey[-1]] for x in cx]), (len(cx),)


def build_trace(mesh, q, scheme_name: str = "DD"):
    """``(faces, trace)`` through the builders of unit N06 (imports inside: a base without the unit fails here with the missing module)."""
    from orpheus.numerics.trace import trace_space
    from orpheus.transport.phase_spaces import trace_faces

    faces = tuple(trace_faces(mesh))
    moments = None if scheme_name == "DD" else scheme(scheme_name).cell_basis(mesh.ndim)
    return faces, trace_space(faces, q, energy_factor(mesh), face_moments=moments)


def half_of(q, face):
    from orpheus.numerics.tangential import half_range

    column, sign = face.normal
    return half_range(q, column, sign=sign)


def chain_operators(summand, half):
    """``(C, E)`` of one face: the production ``PartialCurrentOperator`` and ``IsotropicEmissionOperator`` over the face's views, weights read from the views' angular factors."""
    from orpheus.numerics.trace import current, inflow, outflow
    from orpheus.sn.boundary.angular import IsotropicEmissionOperator, PartialCurrentOperator

    out_view, in_view, cur = outflow(summand, half), inflow(summand, half), current(summand)
    ow = np.asarray(out_view.factor("angular").axis.form.weights)
    iw = np.asarray(in_view.factor("angular").axis.form.weights)
    C = PartialCurrentOperator(ow, domain=out_view, codomain=cur)
    E = IsotropicEmissionOperator(float(np.sum(iw)), int(in_view.factor("angular").axis.shape[0]), domain=cur, codomain=in_view)
    return C, E


def composes(*operators) -> bool:
    """True iff ``operators[0] @ operators[1] @ ...`` is accepted; the refusal read is ``IncompatibleOperatorComposition`` only."""
    from orpheus.numerics.operator import IncompatibleOperatorComposition

    try:
        out = operators[0]
        for op in operators[1:]:
            out = out @ op
    except IncompatibleOperatorComposition:
        return False
    return True
