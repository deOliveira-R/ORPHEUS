r"""The transport phase spaces, built from their ingredients: a material mesh and the method's generators.

Every space a transport field lives on is a product or a sum of factors that are already typed below the method
layer: the quadrature's ordinate axis (numerics), the material mesh's scalar bulk :math:`V_E \otimes V_r` (this
package), the scheme's within-cell moment axis (:mod:`orpheus.transport.spatial`) and the traced faces of the mesh
(:mod:`orpheus.mesh`). This module spells each space once, as a raw function of those ingredients:

* :func:`angular_bulk_space` — :math:`V_\Omega \otimes V_E \otimes V_r`;
* :func:`angular_trace_over_faces` and :func:`angular_trace_space` — the angular boundary trace, one tensor-space summand per traced
  face shaped ``(N, ng, *face_shape, *moment_tail)`` (its layout is the trace's own, ``trace.layout.blocks``);
* :func:`scalar_trace_space` — the scalar ``(J⁺, J⁻)`` trace, the angular trace with the angular measure integrated out.

The angular TRIAL space is the scheme's verb,
:meth:`~orpheus.transport.spatial.scheme.DiscretizationSchemeBase.trial_space`, applied to the angular bulk; the
full-field space is :meth:`DirectSumSpace.of_pairs
<orpheus.numerics.direct_sum.DirectSumSpace.of_pairs>` of a ``bulk`` and a ``trace`` summand; the harmonic moment
space is :meth:`HarmonicFrame.moment_space_on
<orpheus.transport.frames.harmonic_frame.HarmonicFrame.moment_space_on>`. None of them needs a function here.

A method's problem owns these spaces as cached properties (:class:`~orpheus.sn.problem.SNProblem`,
:class:`~orpheus.diffusion.augmented_mesh.DiffusionMesh`), and each property is one call to the function below, so the
rule has one spelling and the hub keeps one instance per problem (layer DAG ruling 24). A consumer that holds a material
mesh and a quadrature, and no problem, builds the same space here: equal content, a fresh instance.
"""
from __future__ import annotations

from collections.abc import Hashable
from functools import reduce
from typing import TYPE_CHECKING

import numpy as np

from orpheus.mesh import trace_face_shapes
from orpheus.numerics.axis import Axis
from orpheus.numerics.factor import Factor, Kind, Subquotient, Variance
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.space import CarrierSpec, TensorSpace
from orpheus.numerics.trace import FaceSpec, hemispheric_trace, trace_space

if TYPE_CHECKING:
    from orpheus.geometry.face import Face
    from orpheus.mesh.structured import StructuredMesh
    from orpheus.numerics.direct_sum import DirectSumSpace
    from orpheus.numerics.quadrature.directional import Quadrature
    from orpheus.transport.mesh.material_mesh import MaterialMesh
    from orpheus.transport.spatial.scheme import DiscretizationSchemeBase

__all__ = ["angular_bulk_space", "angular_trace_over_faces", "angular_trace_space", "scalar_trace_space", "trace_face_labels", "trace_faces", "with_face_carrier"]


def trace_face_labels(mesh: "StructuredMesh") -> "tuple[Face, ...]":
    r"""The faces of ``mesh`` that carry a trace, axis by axis with the lower face first: the faces of its domain, less the inner face of a radial axis.

    The inner face of a hollow radial body is a tag the domain lists and the trace does not (the radial axis has no inner-surface trace, #511); the pole of a solid radial
    axis is on a wall of the orbit space and is not a face of the domain at all. A radial axis is one whose orbit volume has an exponent above 1
    (:meth:`FlatQuotient.axis_volume <orpheus.geometry.manifold.FlatQuotient.axis_volume>`). This is the order of the angular and scalar traces' summands and of the faces of
    :func:`trace_faces`.
    """
    quotient = mesh.domain.quotient
    return tuple(face for face in mesh.domain.faces if not (face.sign < 0 and quotient.axis_volume(face.axis).exponent > 1))


def trace_faces(mesh) -> tuple[FaceSpec, ...]:
    r"""The traced faces of ``mesh``, one :class:`~orpheus.numerics.trace.FaceSpec` per face of :func:`~orpheus.mesh.axis.trace_face_shapes`, in that order.

    ``measure`` is the face-cell area: on a 1-D mesh the scalar ``areas`` at the face's endpoint (``1.0`` slab, :math:`2\pi R`
    cylinder, :math:`4\pi R^2` sphere, a 0-d array), and on a mesh of two or more axes the outer product of the OTHER axes' edge
    widths in ascending axis order (2-D: the single transverse width vector; 3-D: the ``(n_t0, n_t1)`` transverse-area product).
    ``positions`` lists the face-cell positions in C order over ``cell_shape``: the face coordinate on the face's axis and the
    cell centres of the transverse axes, ascending, as points of the mesh's orbit space (``mesh.orbit_space``), which every face
    carries as its ``space`` and whose section is the frame of its normal.

    SCOPE-BOUNDARY[face-adapter] the faces are read from the mesh's axes by this function; the mesh is not yet posed on a domain whose faces it would read.
    machinery: the faces of a domain (:attr:`~orpheus.geometry.domain.Domain.faces`) carried by the mesh posed on it
    ruling: ``.claude/plans/ontology_w1_spec.md`` section 4, contract 2 (amended at the opening of N06); the faces became typed values at the retirement of the face names
    revisit: when the mesh is posed on a domain
    """
    out = []
    space = mesh.orbit_space
    for face, cell_shape in trace_face_shapes(mesh.axes):
        axis_index, sign = face.axis, face.sign
        edges = [np.asarray(axis.edges, dtype=float) for axis in mesh.axes]
        coordinate = float(edges[axis_index][-1] if sign > 0 else edges[axis_index][0])
        if mesh.ndim == 1:
            areas = mesh.areas
            measure = np.asarray(float(areas[-1] if sign > 0 else areas[0]))
            positions = np.array([[coordinate]])
        else:
            transverse = [j for j in range(mesh.ndim) if j != axis_index]
            measure = reduce(np.multiply.outer, (np.diff(edges[j]) for j in transverse))
            centres = np.meshgrid(*((edges[j][:-1] + edges[j][1:]) / 2 for j in transverse), indexing="ij")
            columns = []
            for j in range(mesh.ndim):
                columns.append(np.full(centres[0].size, coordinate) if j == axis_index else centres[transverse.index(j)].reshape(-1))
            positions = np.stack(columns, axis=1)
        out.append(FaceSpec(
            key=face, cell_shape=tuple(cell_shape), measure=measure, positions=positions, space=space,
        ))
    return tuple(out)


def angular_bulk_space(mesh: MaterialMesh, quadrature: Quadrature) -> TensorSpace:
    r"""The per-ordinate bulk space :math:`V_\Omega \otimes V_E \otimes V_r`, axes ``(angular, energy, spatial)``.

    The ordinate axis is :meth:`Axis.of_quadrature <orpheus.numerics.axis.Axis.of_quadrature>` (the weights
    :math:`w_n`, NODAL, carrying the quadrature as its origin); the energy and spatial axes are the material mesh's
    :attr:`~orpheus.transport.mesh.material_mesh.MaterialMesh.bulk_space` axes, reused, so the scalar bulk is this
    space minus axis 0 and the two cannot disagree on the shared factors.

    No pairing of chart and quadrature is checked here. Today the only refusal of a quadrature that does not serve its
    chart is in :func:`~orpheus.sn.mesh.reduced_operator.cylindrical_streaming`, which refuses a quadrature without
    level structure. Whether suitability is a property of this space or of the streaming operator is not yet derived
    (#686).
    """
    angular = Axis.of_quadrature(quadrature)
    return TensorSpace.of_axes(
        Factor(angular, Variance(Kind.MEASURE, VarianceChart.DENSITY), Subquotient.whole(int(np.prod(angular.shape)))),
        *mesh.bulk_space.factors,
    )


def with_face_carrier[L: Hashable](space: "DirectSumSpace[L, TensorSpace]", flux_class: type) -> "DirectSumSpace[L, TensorSpace]":
    r"""``space`` with the face family's carrier installed: the sum mints the ``flux_class`` field from its packed coordinates, and its dual a plain :class:`~orpheus.numerics.space.Covector`.

    The numerics builders of the face sums name no transport class, so the layer that owns the leaves installs the carrier (the member seam). The role classes (the source/sink and the residual share the
    flux's space) are the W3 edge of :class:`~orpheus.numerics.space.CarrierSpec`."""
    return space.with_carrier(CarrierSpec(member=flux_class))


def angular_trace_over_faces(
    faces: "tuple[FaceSpec, ...]", mesh: MaterialMesh, quadrature: Quadrature, scheme: DiscretizationSchemeBase,
) -> "DirectSumSpace[Face, TensorSpace]":
    r"""The angular boundary trace over the given ``faces``: :func:`~orpheus.numerics.trace.trace_space`, the energy factor the mesh's own bulk energy factor and the
    face-moment tail the scheme's within-cell basis (:meth:`~orpheus.transport.spatial.scheme.DiscretizationSchemeBase.cell_basis`).

    The one call of ``trace_space`` in the package. A holder of the faces (:attr:`SNProblem.faces <orpheus.sn.problem.SNProblem.faces>`) builds its trace from
    them, so the faces the problem lists are the faces the trace was built from by construction and not by the determinism of :func:`trace_faces`.
    """
    from orpheus.transport.fields.angular_boundary_flux import AngularBoundaryFlux

    return with_face_carrier(
        trace_space(faces, quadrature, mesh.bulk_space.factor("energy"), face_moments=scheme.cell_basis(mesh.ndim)), AngularBoundaryFlux,
    )


def angular_trace_space(
    mesh: MaterialMesh, quadrature: Quadrature, scheme: DiscretizationSchemeBase,
) -> "DirectSumSpace[Face, TensorSpace]":
    r"""The angular boundary trace of ``mesh``: :func:`angular_trace_over_faces` over :func:`trace_faces`.

    One summand ``<angular, energy, spatial[, moments]>`` per traced face. Its metric is the partial-current surface measure
    :math:`|\Omega\cdot\hat n_f|\,w_n\,A_f` on each face.
    """
    return angular_trace_over_faces(trace_faces(mesh), mesh, quadrature, scheme)


def scalar_trace_space(mesh: MaterialMesh) -> "DirectSumSpace[Face, TensorSpace]":
    r"""The scalar boundary trace: :func:`~orpheus.numerics.trace.hemispheric_trace` over :func:`trace_faces`.

    One summand ``<angular_2, energy, spatial>`` per traced face: a ``(J⁺, J⁻)`` pair per group, the pair being the two points of the
    angular axis (:data:`~orpheus.numerics.trace.HEMISPHERIC_HALF_RANGE` ``.outflow``, :data:`~orpheus.numerics.trace.HEMISPHERIC_HALF_RANGE` ``.inflow``), the energy
    factor the mesh's own bulk energy factor, and the face metric the face-cell measure of :func:`trace_faces` (slab 1, cylinder
    :math:`2\pi R`, sphere :math:`4\pi R^2`).

    The faces' measures are the per-face-cell measures of :func:`trace_faces` at every dimension, so the builder carries no dimension check: the
    diffusion stencil that consumes this trace refuses a mesh of two or more axes where it is built
    (:class:`~orpheus.diffusion.augmented_mesh.DiffusionMesh`).
    """
    from orpheus.transport.fields.scalar_boundary_flux import ScalarBoundaryFlux

    return with_face_carrier(hemispheric_trace(trace_faces(mesh), mesh.bulk_space.factor("energy")), ScalarBoundaryFlux)
