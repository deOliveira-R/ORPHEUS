r"""The boundary trace as one direct sum over faces whose summands are tensor spaces (concept ``trace``).

The trace of a transport field on the boundary is the direct sum :math:`\bigoplus_f \Gamma(f)`, one summand per face, labelled by
the face's key. Each summand is the tensor space :math:`V_\Omega \otimes V_E \otimes V_f` (angular, energy, face-spatial), with a
fourth factor of moments where the scheme has a face tail, so a face slot has the shape ``(N, ng, *cell_shape[, tail])``.

* The angular factor is the quadrature's axis with the face form :math:`|c|\,w` (``c`` the direction cosine along the face's axis)
  and the subquotient :math:`V/K`, ``K`` the exact zero set of that form: the tangential ordinates carry no partial current and are
  quotiented away.
* The energy factor is the problem's own bulk energy factor.
* The face-spatial factor is the axis of the face's measure: its atoms are the face-cell positions, listed in C order over the
  face's cell shape (the law of the pairing, :meth:`~orpheus.numerics.axis.Axis.of_measure`), and its label ``"spatial"`` is common to
  all faces. The face is therefore in the content of the axis, and the spaces of two different faces are different spaces.

The orientation of a face is :class:`~orpheus.numerics.tangential.HalfRange`. The views of a face, :func:`outflow`, :func:`inflow`,
:func:`current` and :func:`full`, are functions of the summand (and the half-range), and :func:`net_current` is the functional of a
face that the angular retraction composed with the sign of the half-range makes. :func:`hemispheric_trace` is the diffusion
trace, built by the same :func:`_face_summand`.
"""

from __future__ import annotations

import operator
from collections.abc import Callable, Hashable, Sequence
from dataclasses import dataclass
from typing import TYPE_CHECKING, Literal, TypeIs, assert_never

import numpy as np
from numpy.typing import NDArray

from orpheus.geometry.coord import AXIS_NAMES
from orpheus.geometry.face import Face, require_face
from orpheus.geometry.manifold import Quotient
from orpheus.numerics.axis import Axis
from orpheus.numerics.axis_marginal import AxisRetractionOperator
from orpheus.numerics.declaration import Coord
from orpheus.numerics.direct_sum import DirectSumSpace, SpaceArms
from orpheus.numerics.elementary_operators import DiagonalOperator
from orpheus.numerics.factor import Factor, Kind, Subquotient, Variance
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.index_set import IndexSet
from orpheus.numerics.measure import DiscreteMeasure
from orpheus.numerics.metric import DenseMetric, DiagonalMetric, NoForm
from orpheus.numerics.operator import integral_pullback_covector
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
    key : Face
        The face (:class:`~orpheus.geometry.face.Face`), the label of its summand in the trace: the axis of the orbit space's section
        the face is normal to, and the sign of its outward normal. Its normal in the ambient space is read from :attr:`space`
        (:meth:`~orpheus.geometry.spatial_group.Section.normal`) and stored nowhere else.
    cell_shape : tuple[int, ...]
        The shape of the face's cells, ``()`` on a 1-D face (a point).
    measure : NDArray
        The face-cell measure, of shape ``cell_shape`` (a 0-d array on a point face).
    positions : NDArray
        The face-cell positions, shape ``(prod(cell_shape), ndim)``, in C order over ``cell_shape``: points of :attr:`space` in the
        coordinates of its section, the face coordinate on the face's axis and the cell centres on the transverse axes, ascending.
    space : Quotient
        The orbit space the positions are points of (``RealSpace(3).quotient(group)``). Its section is the frame of the face: the
        outward normal of the swept face at a section point lies in the section, along the ambient column
        :meth:`Section.normal <orpheus.geometry.spatial_group.Section.normal>` names, so a reader of a direction's component
        normal to the face asks the section and never the face's axis index.

    The arrays are stored read-only; equality and hash read the content.

    SCOPE-BOUNDARY[face-adapter] a face is a record that a function builds from a mesh, not an object of the mesh's domain.
    machinery: the faces of a domain (:attr:`~orpheus.geometry.domain.Domain.faces`) carried by the mesh posed on it
    ruling: ``.claude/plans/ontology_w1_spec.md`` section 6.7, "FaceSpec and trace_faces"; the face became a typed value at the retirement of the face names
    revisit: when the mesh is posed on a domain

    Raises
    ------
    ValueError
        If the axis of ``key`` is not an axis of the section of ``space``, the shapes disagree, or the face lies on a wall of
        the chamber (:meth:`Section.on_wall <orpheus.geometry.spatial_group.Section.on_wall>` at every cell: the pole of a
        solid sphere is not a face of its orbit space, the inner face of a hollow one is); under ``if __debug__:`` also if a
        face-cell measure is not positive (a raw-constructor misuse check, not a guarantee).
    TypeError
        Under ``if __debug__:``, if ``key`` is not a :class:`~orpheus.geometry.face.Face` (a misuse check; the type checker reads
        ``key: Face``).
    """

    key: Face
    cell_shape: tuple[int, ...]
    measure: NDArray
    positions: NDArray
    space: Quotient

    @property
    def normal(self) -> tuple[int, int]:
        r"""The outward normal of the face in the ambient space, ``(column, sign)``: the section of :attr:`space` reads it
        (:meth:`Section.normal <orpheus.geometry.spatial_group.Section.normal>`), the one place a face's frame is read."""
        return self.space.section.normal(self.key)

    def __post_init__(self) -> None:
        if __debug__:
            require_face(self.key, "FaceSpec")
        section = self.space.section
        if self.key.axis >= section.dimension:
            raise ValueError(f"FaceSpec {self.key.name}: the face's axis {self.key.axis} is not an axis of the {section.dimension}-dimensional section of {self.space.name}")
        if any(isinstance(n, (bool, np.bool_)) for n in self.cell_shape):
            raise TypeError(f"FaceSpec {self.key.name}: a cell extent is an integer and not a bool, got {self.cell_shape!r}")
        shape = tuple(operator.index(n) for n in self.cell_shape)
        if any(n <= 0 for n in shape):
            raise ValueError(f"FaceSpec {self.key.name}: cell_shape must be positive extents, got {shape}")
        measure = np.array(self.measure, dtype=float)
        if measure.shape != shape:
            raise ValueError(f"FaceSpec {self.key.name}: measure has shape {measure.shape}, expected the cell shape {shape}")
        positions = np.array(self.positions, dtype=float)
        cells = int(np.prod(shape, dtype=np.int64))
        if positions.ndim != 2 or positions.shape[0] != cells or positions.shape[1] != section.dimension:
            raise ValueError(
                f"FaceSpec {self.key.name}: positions has shape {positions.shape}, expected ({cells}, {section.dimension}), the section's dimension"
            )
        if not (bool(np.isfinite(measure).all()) and bool(np.isfinite(positions).all())):
            raise ValueError(f"FaceSpec {self.key.name}: measure and positions must be finite")
        if all(section.on_wall(self.key, float(c)) for c in positions[:, self.key.axis]):
            raise ValueError(
                f"FaceSpec {self.key.name} lies on a wall of the chamber of {self.space.name} (coordinate 0 on a walled axis): an "
                f"interior point of the orbit space, as the centre of a solid body is, and not a face of it"
            )
        if __debug__:
            # ELEGANCE-DEBT[guard] #706: a face cell of non-positive measure is refused by the raw constructor under ``if __debug__:``; it retires when a metric
            # refuses a non-positive weight where one is not admitted, so that the face-cell measure reaches the metric checked.
            if not bool((measure > 0.0).all()):
                raise ValueError(f"FaceSpec {self.key.name}: every face-cell measure must be positive, got a non-positive entry (minimum {float(measure.min()):g})")
        measure.setflags(write=False)
        positions.setflags(write=False)
        object.__setattr__(self, "cell_shape", shape)
        object.__setattr__(self, "measure", measure)
        object.__setattr__(self, "positions", positions)


def _face_spatial(face: FaceSpec, weights: NDArray) -> Factor:
    r"""The face-spatial factor: the axis ``"spatial"`` minted from the discrete measure on the face's cells.

    The atoms are the face-cell positions, points of the orbit space ``face.space`` (the measure's support), and the weights are
    ``weights`` (one per cell, in C order over the cell shape), so the face and the frame of its normal are in the axis's content.
    """
    cells = int(np.prod(face.cell_shape, dtype=np.int64))
    flat = np.asarray(weights, dtype=float).reshape(-1)
    if flat.size != cells:
        raise ValueError(f"face {face.key.name}: {flat.size} weights for {cells} face cells")
    measure = DiscreteMeasure(nodes=face.positions, weights=flat, support=face.space)
    axis = Axis.of_measure(measure, "spatial", face.cell_shape)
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
    column, _ = face.normal
    cosine = np.asarray(quadrature.mean_axis_cosine(column))
    if not np.any(cosine):
        raise ValueError(
            f"Face {face.key.name} requires genuine mu_{AXIS_NAMES[column]} cosines, but every ordinate of the quadrature has "
            f"mu_{AXIS_NAMES[column]} == 0 — a rank-mismatch between the face layout and the angular cubature."
        )
    # The cosine is the direction's component along the face's normal, the ambient column the section names (``Section.normal``),
    # never the face's axis index: on the (r, z) section the face ``ymax`` is normal to the column z.
    # The face is the summand's key, not a field of the axis: the points are the bulk's own
    # object, and the form :math:`|c|\,w` is computed here, once. It carries no claim (an exactness or an invariance group is about the pair it was
    # made for: 106 of 145 face measures are not certified by the rule's group), and is exactly zero where the cosine is exactly zero.
    axis = Axis.of_measure(
        DiscreteMeasure(index_set=quadrature.index_set, form=DiagonalMetric(np.abs(cosine) * np.asarray(quadrature.weights, dtype=float))),
        "angular",
    )
    n = int(axis.shape[0])
    kernel = _diagonal_face_form(axis, f"Face {face.key.name}").kernel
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
    return Factor(Axis.on_finite_set("moments", tail), _MEASURE_DENSITY, Subquotient.whole(int(np.prod(tail))))


def _sum_of(faces: tuple[FaceSpec, ...], summands: list[TensorSpace]) -> DirectSumSpace[Face, TensorSpace]:
    return DirectSumSpace.of_pairs(tuple((face.key, summand) for face, summand in zip(faces, summands)))


def _parsed_faces(faces: Sequence[FaceSpec]) -> tuple[FaceSpec, ...]:
    r"""The faces of a trace in the one order a trace lists them, the order of the faces themselves (:class:`~orpheus.geometry.face.Face`, the axis first and the sign second), so two orders of one set of faces are one trace."""
    parsed = tuple(faces)
    if not parsed or not all(isinstance(face, FaceSpec) for face in parsed):
        raise TypeError(f"a trace is built over a non-empty sequence of FaceSpec, got {[type(f).__name__ for f in parsed]}")
    keys = [face.key for face in parsed]
    if len(set(keys)) != len(keys):
        raise ValueError(f"a trace needs one face per key, got the keys {[k.name for k in keys]}")
    spaces = {face.space for face in parsed}
    if len(spaces) != 1:
        raise ValueError(f"a trace is the boundary of one orbit space, got faces in {len(spaces)}: {sorted(s.name for s in spaces)}")
    return tuple(sorted(parsed, key=lambda face: face.key))


def trace_space(faces: Sequence[FaceSpec], quadrature, energy: Factor, *, face_moments=None) -> DirectSumSpace[Face, TensorSpace]:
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
            _moments_factor(face_moments, face.key.axis),
        )
        for face in parsed
    ]
    return _sum_of(parsed, summands)


def hemispheric_trace(faces: Sequence[FaceSpec], energy: Factor) -> DirectSumSpace[Face, TensorSpace]:
    r"""The diffusion trace: per face a summand ``<angular_2, energy, spatial>`` over the two-point angular axis (outflow ``{0}``, inflow ``{1}``).

    The angular form is ``Diag(1)`` and the variance ``(MEASURE, INTEGRATED)``, so the stored coordinates are partial currents; the
    face-spatial weights are the face's measure.
    """
    parsed = _parsed_faces(faces)
    angular = Factor(
        Axis.on_finite_set("angular", (2,), DiagonalMetric(np.ones(2)), support=_HEMISPHERES),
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


def require_cell_average_face(face: Face, summand: TensorSpace) -> None:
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
            f"face current on {face.name}: the trace carries a transverse face-moment tail (factors {summand.labels}, shape {summand.shape}). The oriented current integrates every "
            f"face-moment slot with the counting form, and only the transverse-average moment integrates to the face integral (higher Legendre face moments integrate to zero over each "
            f"face cell), so the face integral needs the typed cell-moment factor (the cell-moment scope boundary of the trace)."
        )


def cell_average_net_current(face: Face, summand: TensorSpace, half_range: HalfRange):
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
    return integral_pullback_covector(current)


def _every_summand(space: SpaceArms, holds: Callable[[Hashable, TensorSpace], bool], together: Callable[[Sequence[tuple[Hashable, TensorSpace]]], bool] = lambda legs: True) -> bool:
    r"""Whether ``space`` is a direct sum whose every ``(key, summand)`` leg is a tensor space satisfying ``holds(key, summand)`` and whose legs, taken together, satisfy ``together``: the one fold of the leg predicates.

    A tensor space is not a sum and answers ``False``; a summand that is not a tensor space (a nested sum) answers ``False``, so the walk does not recurse. ``together`` reads only legs that ``holds`` has admitted.
    """
    match space:
        case DirectSumSpace():
            legs = [(key, summand) for key, summand in space.summands if isinstance(summand, TensorSpace)]
            return len(legs) == len(space.summands) and all(holds(key, summand) for key, summand in legs) and together(legs)
        case TensorSpace():
            return False
        case _:
            assert_never(space)


def _is_primal(space: SpaceArms) -> bool:
    r"""Every slot of every summand is of kind MEASURE: a measure space, neither a dual nor a space of functions, so the role's own carrier mints the role there."""
    return _every_summand(space, lambda _key, summand: all(factor.variance.kind is Kind.MEASURE for factor in summand.factors))


def carries(space: SpaceArms, holds: Callable[[Hashable, TensorSpace], bool], together: Callable[[Sequence[tuple[Hashable, TensorSpace]]], bool] = lambda legs: True) -> bool:
    r"""THE door law of the four boundary families: every leg has the family's content (``holds``), the legs together are one family's (``together``, which reads admitted legs only), and the space is primal.

    SCOPE-BOUNDARY[guard] the door answers by the CONTENT of the space, and the role classes of ``transport/fields/_bases.py`` consult it under ``__debug__`` (the one refusal, ``FaceField._require_door``).
    machinery: the typed boundary members, whose class follows their space (W3)
    ruling: ``.claude/plans/ontology_w1_spec.md`` section 6.7, "The doors (D5)"
    revisit: W3, when a member's class is a function of its space and the check has nothing left to compare
    """
    return _every_summand(space, holds, together) and _is_primal(space)


def _directional(axis: Axis) -> bool:
    r"""The axis lives on a direction set: the one predicate of the support (:attr:`~orpheus.geometry.manifold.Manifold.is_direction_set`), as :meth:`DiscreteMeasure.phase`'s ``angular`` arm asks it."""
    support = axis.support
    return support is not None and support.is_direction_set


#: The two cells of a face's sphere (outflow ``{0}``, inflow ``{1}``): the one finite support the hemispheric trace and its door both name.
_HEMISPHERES = IndexSet("hemispheres", 2)


def _hemispheres(axis: Axis) -> bool:
    r"""The axis is the two cells of a face's sphere: points on the finite support :data:`_HEMISPHERES` (its size is the support's, so the shape is not asked again)."""
    return axis.support == _HEMISPHERES


def _face_cosine(nodes: NDArray, column: int) -> NDArray:
    r"""The orbit-mean cosine of the points along the ambient ``column``: the column of the nodes, zero on a column the rule has quotiented away (the reading of :meth:`Quadrature.mean_axis_cosine
    <orpheus.numerics.quadrature.directional.Quadrature.mean_axis_cosine>`, which this module may not import)."""
    nodes = np.asarray(nodes, dtype=float)
    dim = 1 if nodes.ndim == 1 else nodes.shape[1]
    if column >= dim:
        return np.zeros(nodes.shape[0])
    return nodes if nodes.ndim == 1 else nodes[:, column]


def _face_normal(key: Hashable, summand: TensorSpace) -> tuple[int, int] | None:
    r"""The ambient column and sign of the outward normal of the face leg ``(key, summand)``, read from the section of the orbit space its face-spatial
    measure is supported on (:meth:`Section.normal <orpheus.geometry.spatial_group.Section.normal>`), the one place a face's frame is read; ``None`` when
    the leg is no face leg: its key is not a :class:`~orpheus.geometry.face.Face`, or it has no face-spatial measure supported on an orbit space (a bulk
    space keyed by a face carries no frame)."""
    if not isinstance(key, Face) or "spatial" not in summand.labels:
        return None
    support = summand.axis("spatial").support
    return support.section.normal(key) if isinstance(support, Quotient) else None


def _is_face_leg(key: Hashable, summand: TensorSpace) -> bool:
    r"""The leg is keyed by a face and framed by the section of its face-spatial support (:func:`_face_normal`): the content both face doors ask before their family's own."""
    return _face_normal(key, summand) is not None


def _faces_are_weighed(legs: Sequence[tuple[Hashable, TensorSpace]]) -> bool:
    r"""The legs of a face-keyed sum are the legs of ONE rule weighed by the face form :math:`|c|\,w`: three conjuncts, each of the CONTENT of the legs and none of how they were made.

    (a) every leg's angular axis has the same points (the same support and the same nodes), so a sum of two rules is refused; (b) the form of a leg vanishes wherever the cosine
    :math:`c` of its key's normal (read from the section of the leg's face-spatial support, :func:`_face_normal`) does, so a leg keyed by another face than the one it was weighed for, and a leg weighed by the bulk weights where :math:`c = 0`, are refused; (c) across legs
    :math:`f / |c|` is one weight vector where two cosines are both non-zero (to :data:`_WEIGHT_RTOL`, the rounding of a product and a quotient), so a bulk-weighted leg beside an honest one is refused.

    A sum EVERY leg of which is under the counting form (every weight one) is the completion of a face sum, which changes the form and nothing else: it keeps (a) and is exempt from (b) and (c), so
    ``counting()`` of a face sum is admitted. The exemption is all or none: one counting leg beside a face-weighted leg, or a bulk-weighted leg on a rule whose bulk weights are all one
    (``gauss_legendre(2)``), is no completion and is read by (b) and (c) like any leg.

    What the conjuncts cannot tell apart is a sum all of whose legs carry the same form :math:`f` on a rule whose cosines are all non-zero: by content that sum IS the trace of the rule with the weights :math:`f / |c|`, a legitimate
    other rule (``bc-one-door-law``). The door reads content and never provenance.
    """
    points = None
    weight = None
    forms = []
    for _key, summand in legs:
        axis = summand.axis("angular")
        nodes = np.asarray(axis.nodes)
        if points is None:
            points = (axis.support, nodes)
        elif axis.support != points[0] or nodes.shape != points[1].shape or not np.array_equal(nodes, points[1]):
            return False
        if not isinstance(axis.form, DiagonalMetric):
            return False
        forms.append(np.asarray(axis.form.weights, dtype=float).reshape(-1))
    if all(bool(np.all(form == 1.0)) for form in forms):
        return True  # the counting completion of a whole sum: the same points under the counting form, which the rule's weights do not enter (conjuncts b and c read none)
    for (key, summand), form in zip(legs, forms, strict=True):
        normal = _face_normal(key, summand)
        if normal is None:
            return False
        nodes = np.asarray(summand.axis("angular").nodes)
        cosine = np.abs(_face_cosine(nodes, normal[0]))
        live = cosine != 0.0
        if bool(np.any(form[~live] != 0.0)):
            return False
        ratio = np.full(cosine.shape, np.nan)
        ratio[live] = form[live] / cosine[live]
        if weight is None:
            weight = ratio
            continue
        both = live & ~np.isnan(weight)
        if not np.allclose(ratio[both], weight[both], rtol=_WEIGHT_RTOL, atol=0.0):
            return False
        weight = np.where(np.isnan(weight), ratio, weight)
    return True


#: The relative agreement of the weight vector :math:`f / |c|` read off two legs of a trace: both are the rule's weights through one product and one quotient.
_WEIGHT_RTOL = 1e-12


def is_angular_trace(space: SpaceArms) -> TypeIs[DirectSumSpace[Face, TensorSpace]]:
    r"""The door of the angular boundary family: a primal direct sum whose every leg is keyed by a face and has ``(angular, energy, spatial, ...)`` factors with a discrete measure on a direction set as its angular axis,
    and whose legs are the face forms of one rule (:func:`_faces_are_weighed`)."""
    return carries(
        space,
        lambda key, summand: summand.labels[:3] == ("angular", "energy", "spatial")
        and _is_face_leg(key, summand)
        and isinstance(summand.axis("angular").formed, DiscreteMeasure)
        and _directional(summand.axis("angular")),
        _faces_are_weighed,
    )


def is_hemispheric_trace(space: SpaceArms) -> TypeIs[DirectSumSpace[Face, TensorSpace]]:
    r"""The door of the diffusion family: a primal direct sum of face legs ``<angular, energy, spatial>`` whose angular axis is the two hemispheres and whose variance is ``(MEASURE, INTEGRATED)``."""
    return carries(
        space,
        lambda key, summand: summand.labels == ("angular", "energy", "spatial")
        and _is_face_leg(key, summand)
        and _hemispheres(summand.axis("angular"))
        and summand.factor("angular").variance == Variance(Kind.MEASURE, VarianceChart.INTEGRATED),
    )


def is_radial_interior(space: SpaceArms) -> bool:
    r"""The door of the radial interior family: a primal direct sum of tensor spaces ``<energy, cells>``, one per leg."""
    return carries(space, lambda _key, summand: summand.labels == ("energy", "cells"))


def is_radial_boundary(space: SpaceArms) -> bool:
    r"""The door of the radial boundary family: a primal direct sum of tensor spaces ``<energy, corner>``, one per leg."""
    return carries(space, lambda _key, summand: summand.labels == ("energy", "corner"))


def face_form_weights(view: TensorSpace) -> NDArray:
    r"""The per-ordinate face form :math:`|c|\,w` of a face summand or one of its views: the weights of its angular axis's diagonal form, one per kept ordinate."""
    return np.asarray(_diagonal_face_form(view.axis("angular"), repr(view)).weights)

