r"""The boundary trace as one direct sum over faces whose summands are tensor spaces (concept ``trace``).

The trace of a transport field on the boundary is the direct sum :math:`\bigoplus_f \Gamma(f)`, one summand per face, labelled by
the face's key. Each summand is the tensor space :math:`V_\Omega \otimes V_E \otimes V_f` (angular, energy, face-spatial), with a
fourth factor of moments where the scheme has a face tail, so a face slot has the shape ``(N, ng, *cell_shape[, tail])``.

* The angular factor is the quadrature's axis with the face form :math:`|c|\,w` (``c`` the direction cosine along the face's axis)
  and the subquotient :math:`V/K`, ``K`` the exact zero set of that form: the tangential ordinates carry no partial current and are
  quotiented away.
* The energy factor is the problem's own bulk energy factor.
* The face-spatial factor is the axis of the face's measure: its atoms are the face-cell positions, listed in C order over the
  face's cell shape (the law of the pairing, :meth:`~orpheus.numerics.axis.FromMeasure.form_over`), and its label ``"spatial"`` is common to
  all faces. The face is therefore in the content of the axis, and the spaces of two different faces are different spaces.

The orientation of a face is :class:`~orpheus.numerics.tangential.HalfRange`. The views of a face, :func:`outflow`, :func:`inflow`,
:func:`current` and :func:`full`, are functions of the summand (and the half-range), and :func:`net_current` is the functional of a
face that the angular retraction composed with the sign of the half-range makes. :func:`hemispheric_trace` is the diffusion
trace, built by the same :func:`_face_summand`.
"""

from __future__ import annotations

import operator
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import TYPE_CHECKING, Literal, assert_never

import numpy as np
from numpy.typing import NDArray

from orpheus.geometry.faces import AXIS_NAMES, face_normal
from orpheus.geometry.manifold import RealSpace
from orpheus.numerics.axis import Axis, BasisKind, Declared, FromMeasure, FromQuadrature
from orpheus.numerics.axis_marginal import AxisRetractionOperator
from orpheus.numerics.declaration import Coord
from orpheus.numerics.direct_sum import DirectSumSpace, SpaceArms
from orpheus.numerics.elementary_operators import DiagonalOperator
from orpheus.numerics.factor import Factor, Kind, Subquotient, Variance
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.measure import DiscreteMeasure
from orpheus.numerics.metric import DenseMetric, DiagonalMetric, NoForm
from orpheus.numerics.operator import bound_ends
from orpheus.numerics.space import Covector, TensorSpace, factor_tail
from orpheus.numerics.tangential import HalfRange
from orpheus.values.content import ContentIdentity

if TYPE_CHECKING:
    from orpheus.numerics.operator import LinearOperator
    from orpheus.numerics.quadrature import Quadrature

__all__ = [
    "HEMISPHERIC_HALF_RANGE",
    "FaceSpec",
    "TraceRole",
    "cell_average_net_current",
    "current",
    "oriented_current_covector",
    "full",
    "hemispheric_trace",
    "face_form_weights",
    "face_rule",
    "inflow",
    "is_angular_trace",
    "is_hemispheric_trace",
    "is_radial_boundary",
    "is_radial_interior",
    "net_current",
    "outflow",
    "require_cell_average_face",
    "trace_space",
]

#: The four tiers of a face's ladder: the full summand, its two half-traces and the angle-integrated current.
TraceRole = Literal["full", "outflow", "inflow", "current"]

#: The half-range of the hemispheric trace's two-point angular axis: the outflow point (index 0), the inflow point (index 1), no tangential point. The two points ARE the two parts
#: of a half-range of a two-point ordinate set, so the tiers and the net current of the hemispheric trace are the functions of this module (:func:`net_current`) read on it.
HEMISPHERIC_HALF_RANGE = HalfRange(Coord(2, (0,)), Coord(2, (1,)), Coord(2, ()), 2)

_MEASURE_DENSITY = Variance(Kind.MEASURE, VarianceChart.DENSITY)


@dataclass(frozen=True, eq=False)
class FaceSpec(ContentIdentity):  # concept: trace | role: component | kind: element
    r"""One boundary face, as the trace reads it: a frozen value with content identity.

    Parameters
    ----------
    key : str
        The face's canonical name (``"xmin"``, ``"ymax"``, ...), the label of its summand in the trace. The axis the face lies on
        and the sign of its outward normal are read from the key (:func:`~orpheus.geometry.faces.face_normal`) and stored nowhere
        else, so the key and the normal cannot disagree.
    cell_shape : tuple[int, ...]
        The shape of the face's cells, ``()`` on a 1-D face (a point).
    measure : NDArray
        The face-cell measure, of shape ``cell_shape`` (a 0-d array on a point face).
    positions : NDArray
        The face-cell positions, shape ``(prod(cell_shape), ndim)``, in C order over ``cell_shape``: the face coordinate on
        :attr:`axis_index` and the cell centres on the transverse axes, ascending.

    The arrays are stored read-only; equality and hash read the content.

    SCOPE-BOUNDARY[face-adapter] a face is a record of four attributes that a function builds from a mesh, not a typed object of the mesh.
    machinery: a typed ``Face`` of the mesh (W6)
    ruling: ``.claude/plans/ontology_w1_spec.md`` section 6.7, "FaceSpec and trace_faces"
    revisit: W6, which types the faces

    Raises
    ------
    ValueError
        If ``key`` is not a canonical face name, or the shapes disagree; under ``if __debug__:`` also if a face-cell measure is not positive
        (a raw-constructor misuse check, not a guarantee).
    """

    key: str
    cell_shape: tuple[int, ...]
    measure: NDArray
    positions: NDArray

    @property
    def axis_index(self) -> int:
        r"""The axis the face lies on, read from :attr:`key`."""
        return face_normal(self.key)[0]

    @property
    def sign(self) -> int:
        r"""The outward normal's sign along :attr:`axis_index`, ``+1`` or ``-1``, read from :attr:`key`."""
        return face_normal(self.key)[1]

    def __post_init__(self) -> None:
        if not isinstance(self.key, str) or not self.key:
            raise TypeError(f"FaceSpec key must be a non-empty str, got {self.key!r}")
        axis_index = face_normal(self.key)[0]
        if any(isinstance(n, (bool, np.bool_)) for n in self.cell_shape):
            raise TypeError(f"FaceSpec {self.key!r}: a cell extent is an integer and not a bool, got {self.cell_shape!r}")
        shape = tuple(operator.index(n) for n in self.cell_shape)
        if any(n <= 0 for n in shape):
            raise ValueError(f"FaceSpec {self.key!r}: cell_shape must be positive extents, got {shape}")
        measure = np.array(self.measure, dtype=float)
        if measure.shape != shape:
            raise ValueError(f"FaceSpec {self.key!r}: measure has shape {measure.shape}, expected the cell shape {shape}")
        positions = np.array(self.positions, dtype=float)
        cells = int(np.prod(shape, dtype=np.int64))
        if positions.ndim != 2 or positions.shape[0] != cells or positions.shape[1] <= axis_index:
            raise ValueError(
                f"FaceSpec {self.key!r}: positions has shape {positions.shape}, expected ({cells}, ndim) with ndim > axis_index {axis_index}"
            )
        if not (bool(np.isfinite(measure).all()) and bool(np.isfinite(positions).all())):
            raise ValueError(f"FaceSpec {self.key!r}: measure and positions must be finite")
        if __debug__:
            # ELEGANCE-DEBT[guard] #706: a face cell of non-positive measure is refused by the raw constructor under ``if __debug__:``; it retires when a metric
            # refuses a non-positive weight where one is not admitted, so that the face-cell measure reaches the metric checked.
            if not bool((measure > 0.0).all()):
                raise ValueError(f"FaceSpec {self.key!r}: every face-cell measure must be positive, got a non-positive entry (minimum {float(measure.min()):g})")
        measure.setflags(write=False)
        positions.setflags(write=False)
        object.__setattr__(self, "cell_shape", shape)
        object.__setattr__(self, "measure", measure)
        object.__setattr__(self, "positions", positions)


def _face_spatial(face: FaceSpec, weights: NDArray) -> Factor:
    r"""The face-spatial factor: the axis ``"spatial"`` minted from the discrete measure on the face's cells.

    The atoms are the face-cell positions and the weights are ``weights`` (one per cell, in C order over the cell shape), so the
    face is in the axis's content.
    """
    cells = int(np.prod(face.cell_shape, dtype=np.int64))
    flat = np.asarray(weights, dtype=float).reshape(-1)
    if flat.size != cells:
        raise ValueError(f"face {face.key!r}: {flat.size} weights for {cells} face cells")
    measure = DiscreteMeasure(nodes=face.positions, weights=flat, support=RealSpace(int(face.positions.shape[1])))
    axis = Axis("spatial", face.cell_shape, origin=FromMeasure(measure))
    return Factor(axis, _MEASURE_DENSITY, Subquotient.whole(cells))


def _face_summand(face: FaceSpec, angular: Factor, energy: Factor, weights: NDArray, moments: Factor | None = None) -> TensorSpace:
    r"""The one function that builds a face summand: ``<angular, energy, spatial>``, and ``moments`` last where the scheme has a face tail."""
    factors = [angular, energy, _face_spatial(face, weights)]
    if moments is not None:
        factors.append(moments)
    return TensorSpace.of_axes(*factors)


def _diagonal_face_form(axis: Axis, owner: str) -> DiagonalMetric:
    r"""The face form :math:`|c|\,w` of a face-angular axis, which is diagonal: read through an exhaustive ``match`` on the form, the
    two other arms refused by name (the convention :class:`~orpheus.numerics.metric.NoForm`'s docstring states)."""
    match axis.form:
        case DiagonalMetric() as form:
            return form
        case DenseMetric() | NoForm():
            raise TypeError(f"{owner}: the angular axis of a quadrature carries a diagonal form, got {type(axis.form).__name__}")


def _angular_factor(face: FaceSpec, quadrature) -> Factor:
    r"""The face-angular factor ``V/K``: the quadrature's axis with the form :math:`|c|\,w`, ``K`` the exact zero set of that form."""
    cosine = np.asarray(quadrature.mean_axis_cosine(face.axis_index))
    if not np.any(cosine):
        raise ValueError(
            f"Face {face.key!r} requires genuine mu_{AXIS_NAMES[face.axis_index]} cosines, but every ordinate of the quadrature has "
            f"mu_{AXIS_NAMES[face.axis_index]} == 0 — a rank-mismatch between the face layout and the angular cubature."
        )
    axis = Axis.of_quadrature(quadrature, "angular", face_axis=face.axis_index)
    n = int(axis.shape[0])
    kernel = _diagonal_face_form(axis, f"Face {face.key!r}").kernel
    return Factor(axis, _MEASURE_DENSITY, Subquotient(Coord(n, tuple(range(n))), kernel))


def _moments_factor(face_moments, axis_index: int) -> Factor | None:
    r"""The face-moment factor of a face on the axis ``axis_index``, ``None`` where the scheme has no face tail on it.

    SCOPE-BOUNDARY[cell-moment] the factor is declared nodal with the counting form; its coordinates are expansion coefficients, which that kind does not say.
    machinery: the typed cell-moment factor and the chart of in-cell and face moments
    ruling: ``.claude/plans/ontology_w1_spec.md`` section 6.7, "The face summand" (P2-3, O1)
    revisit: W3, the cell-moment factor
    """
    if face_moments is None:
        return None
    tail = factor_tail(int(face_moments.face_dimension(axis_index)))
    if not tail:
        return None
    return Factor(Axis("moments", tail, origin=Declared(BasisKind.NODAL, None)), _MEASURE_DENSITY, Subquotient.whole(int(np.prod(tail))))


def _sum_of(faces: tuple[FaceSpec, ...], summands: list[TensorSpace]) -> DirectSumSpace[TensorSpace]:
    return DirectSumSpace.of_pairs(tuple((face.key, summand) for face, summand in zip(faces, summands)))


def _parsed_faces(faces: Sequence[FaceSpec]) -> tuple[FaceSpec, ...]:
    r"""The faces of a trace in the one order a trace lists them, ``(axis_index, sign)`` ascending (the order of :func:`~orpheus.mesh.axis.face_labels`), so two orders of one set of faces are one trace."""
    parsed = tuple(faces)
    if not parsed or not all(isinstance(face, FaceSpec) for face in parsed):
        raise TypeError(f"a trace is built over a non-empty sequence of FaceSpec, got {[type(f).__name__ for f in parsed]}")
    keys = [face.key for face in parsed]
    if len(set(keys)) != len(keys):
        raise ValueError(f"a trace needs one face per key, got the keys {keys}")
    return tuple(sorted(parsed, key=lambda face: (face.axis_index, face.sign)))


def trace_space(faces: Sequence[FaceSpec], quadrature, energy: Factor, *, face_moments=None) -> DirectSumSpace[TensorSpace]:
    r"""The angular boundary trace: one summand ``<angular, energy, spatial[, moments]>`` per face, labelled by ``face.key``.

    The face-spatial weights are the face's measure :math:`A_f` (``FaceSpec.measure``, minted once by ``trace_faces``), so the metric diagonal of a
    slot is :math:`(|c|\,w)\,A_f`: the trace inner product is the surface integral of the trace, not a sum with counting weight on the face cells.
    ``face_moments`` is the scheme's within-cell basis (its face dimension is the tail), or ``None`` on a slopeless closure.

    Raises
    ------
    ValueError
        If a face has a zero cosine on every ordinate ("requires genuine mu"), or two faces share a key.
    """
    parsed = _parsed_faces(faces)
    summands = [
        _face_summand(
            face, _angular_factor(face, quadrature), energy, face.measure,
            _moments_factor(face_moments, face.axis_index),
        )
        for face in parsed
    ]
    return _sum_of(parsed, summands)


def hemispheric_trace(faces: Sequence[FaceSpec], energy: Factor) -> DirectSumSpace[TensorSpace]:
    r"""The diffusion trace: per face a summand ``<angular_2, energy, spatial>`` over the two-point angular axis (outflow ``{0}``, inflow ``{1}``).

    The angular form is ``Diag(1)`` and the variance ``(MEASURE, INTEGRATED)``, so the stored coordinates are partial currents; the
    face-spatial weights are the face's measure.
    """
    parsed = _parsed_faces(faces)
    angular = Factor(
        Axis("angular", (2,), origin=Declared(BasisKind.NODAL, DiagonalMetric(np.ones(2)))),
        Variance(Kind.MEASURE, VarianceChart.INTEGRATED), Subquotient.whole(2),
    )
    summands = [_face_summand(face, angular, energy, face.measure) for face in parsed]
    return _sum_of(parsed, summands)


def full(summand: TensorSpace) -> TensorSpace:
    r"""The full tier of a face: the summand itself."""
    return summand


def outflow(summand: TensorSpace, half: HalfRange) -> TensorSpace:
    r"""The outflow tier of a face: the summand restricted to the outflow ordinates of ``half``."""
    return summand.restricted_on("angular", half.outflow.indices)


def inflow(summand: TensorSpace, half: HalfRange) -> TensorSpace:
    r"""The inflow tier of a face: the summand restricted to the inflow ordinates of ``half``."""
    return summand.restricted_on("angular", half.inflow.indices)


def current(summand: TensorSpace) -> TensorSpace:
    r"""The current tier of a face: the summand with its angular slot contracted."""
    return summand.without_axis("angular")


def net_current(summand: TensorSpace, half_range: HalfRange):
    r"""The net current through a face, the functional of the face: the angular retraction composed with the sign of the half-range.

    The retraction contracts the angular slot against the face form :math:`|c|\,w`, so the covector is :math:`\sigma\,|c|\,w`
    (:math:`\sigma` is :meth:`~orpheus.numerics.tangential.HalfRange.sign`), which equals the outward :math:`c\,w` by value. The operator's domain is the
    summand and its codomain is :func:`current` of it.

    The pairing of ``summand`` with ``half_range`` is the caller's: nothing here refuses a half-range that is another face's. In ``orpheus/`` a face's half-range is passed
    by one caller, the keyed door of the SN method space, :meth:`~orpheus.sn.mesh.method_space.SNMethodSpace.net_current` (the census gate ``test_trace_door.py`` is the enforcement); the scalar
    trace passes the constant :data:`HEMISPHERIC_HALF_RANGE`, which is no face's.
    """
    slot = summand.labels.index("angular")
    return AxisRetractionOperator.of(summand, "angular") @ DiagonalOperator(half_range.sign(), shape=summand.shape, spans=(slot,))


def require_cell_average_face(face: str, summand: TensorSpace) -> None:
    r"""Refuse a face summand whose face is not a cell average: the one declared edge of the oriented current, called by :func:`cell_average_net_current` and by no other function.

    The oriented current of :func:`net_current` integrates every face-moment slot with the counting form; only slot 0, the transverse average, is the face integral. A summand with a
    ``moments`` factor (the linear-discontinuous trace) is therefore refused here, and :func:`net_current` itself is not: it acts on a summand with a face tail as the retraction and the sign it is.

    SCOPE-BOUNDARY[guard] the oriented current integrates every face-moment slot with the counting form; only slot 0 is the face integral
        machinery: the typed cell-moment factor of the trace (``_moments_factor``), whose integration covector selects the transverse-average moment
        ruling: ``.claude/plans/ontology_w1_spec.md`` section 6.7 (P2-3, O1), the declared edge of the face summand
        revisit: W3, with the cell-moment factor

    Raises
    ------
    NotImplementedError
        If ``summand`` carries a ``moments`` factor.
    """
    if "moments" in summand.labels:
        raise NotImplementedError(
            f"face current on {face!r}: the trace carries a transverse face-moment tail (factors {summand.labels}, shape {summand.shape}). The oriented current integrates every "
            f"face-moment slot with the counting form, and only the transverse-average moment integrates to the face integral (higher Legendre face moments integrate to zero over each "
            f"face cell), so the face integral needs the typed cell-moment factor (the cell-moment scope boundary of the trace)."
        )


def cell_average_net_current(face: str, summand: TensorSpace, half_range: HalfRange):
    r"""The oriented current of a cell-average face: the refusal of :func:`require_cell_average_face`, then :func:`net_current`.

    The one function that gives the current of a face whose coordinates are cell averages; the pairing of ``summand`` with ``half_range`` is the caller's (see :func:`net_current`).
    """
    require_cell_average_face(face, summand)
    return net_current(summand, half_range)


def oriented_current_covector(current: LinearOperator) -> Covector:
    r""":math:`J = N^{\mathsf T}` applied to the integral of :math:`N`'s codomain, for an oriented-current operator :math:`N` (:func:`net_current`): the integral of the current is :math:`J \cdot x` for a field :math:`x` of the domain.

    A function of the operator alone: the covector lives on the dual of the operator's domain, and the codomain's integral carries the face form :math:`\mathrm{Diag}(A_f)`, so no face, summand or
    half-range is read here and none can disagree with the operator.
    """
    domain, codomain = bound_ends(current)
    # the dual arrow refuses the typed integral of its own codomain (#783): it acts on the integral's coordinates and the covector is minted on the domain's dual space directly
    return Covector(values=np.asarray(current.dual().apply(np.asarray(codomain.integral.values))), space=domain.dual())


def _every_summand(space: SpaceArms, holds: Callable[[TensorSpace], bool]) -> bool:
    r"""Whether ``space`` is a direct sum whose every summand is a tensor space satisfying ``holds``: the one fold of the summand predicates.

    A tensor space is not a sum and answers ``False``; a summand that is not a tensor space (a nested sum) answers ``False``, so the walk does not recurse.
    """
    match space:
        case DirectSumSpace():
            return all(isinstance(summand, TensorSpace) and holds(summand) for _, summand in space.summands)
        case TensorSpace():
            return False
        case _:
            assert_never(space)


def _summands_carry(space: SpaceArms, labels: tuple[str, ...]) -> bool:
    r"""Every summand of the direct sum ``space`` is a tensor space whose factor labels are ``labels``, in that order."""
    return _every_summand(space, lambda summand: summand.labels == labels)


def _face_origin(summand: TensorSpace) -> FromQuadrature | None:
    r"""The origin of the summand's angular axis when it is a quadrature's face-weighted axis (a face axis given, as :func:`trace_space` builds it), else ``None``: the bulk's angular axis has no face axis."""
    origin = summand.axis("angular").origin
    return origin if isinstance(origin, FromQuadrature) and origin.face_axis is not None else None


def face_rule(summand: TensorSpace) -> "tuple[Quadrature, int]":
    r"""The quadrature a face summand's angular axis samples and the axis of the direction cosine that weights it: the angular origin's content.

    Raises
    ------
    TypeError
        If the angular axis is not minted from a quadrature with a face axis (the summand is not a summand of :func:`trace_space`).
    """
    origin = _face_origin(summand)
    if origin is None or origin.face_axis is None:
        raise TypeError(f"the angular axis of a face summand is minted from a quadrature with a face axis, got the origin {type(summand.axis('angular').origin).__name__}")
    return origin.quadrature, origin.face_axis


def is_angular_trace(space: SpaceArms) -> bool:
    r"""The content predicate of the angular boundary family: a direct sum whose every summand is a tensor space with an angular factor minted from a quadrature WITH a face axis (a sum of bulk angular spaces is not the trace)."""
    return _every_summand(space, lambda summand: "angular" in summand.labels and _face_origin(summand) is not None)


def is_hemispheric_trace(space) -> bool:
    r"""The content predicate of the diffusion family: a direct sum of tensor spaces ``<angular_2, energy, spatial>`` whose angular factor has two points and the variance ``(MEASURE, INTEGRATED)``."""
    return _summands_carry(space, ("angular", "energy", "spatial")) and all(
        s.axis("angular").shape == (2,) and s.factor("angular").variance == Variance(Kind.MEASURE, VarianceChart.INTEGRATED) for _, s in space.summands
    )


def is_radial_interior(space) -> bool:
    r"""The content predicate of the radial interior family: a direct sum of tensor spaces ``<energy, cells>``, one per leg."""
    return _summands_carry(space, ("energy", "cells"))


def is_radial_boundary(space) -> bool:
    r"""The content predicate of the radial boundary family: a direct sum of tensor spaces ``<energy, corner>``, one per leg."""
    return _summands_carry(space, ("energy", "corner"))


def face_form_weights(view: TensorSpace) -> NDArray:
    r"""The per-ordinate face form :math:`|c|\,w` of a face summand or one of its views: the weights of its angular axis's diagonal form, one per kept ordinate."""
    return np.asarray(_diagonal_face_form(view.axis("angular"), repr(view)).weights)

