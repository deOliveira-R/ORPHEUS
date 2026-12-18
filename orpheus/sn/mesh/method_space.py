r"""SN method space: the problem's four inputs, from which the boundary trace, the quadrature and the half-ranges a realizer reads are derived.

The :class:`SNMethodSpace` is the SN-specific argument to
the SN table's door, :meth:`RealizerTable.realize <orpheus.transport.boundary_conditions.realization.RealizerTable.realize>` on
:data:`~orpheus.sn.boundary.realizer.SN_REALIZERS`. It turns a declared
unit (a chain of the response network) into a
:class:`~orpheus.sn.boundary.realized_operators.RealizedBoundary`, and it has FOUR fields, the inputs of the trace and nothing else:

* :attr:`mesh` -- the problem's mesh: the bulk energy factor and the dimension the trace is built over;
* :attr:`quadrature` -- the problem's one rule, the points every summand's angular axis is formed over;
* :attr:`faces` -- the traced faces (:class:`~orpheus.numerics.trace.FaceSpec`);
* :attr:`scheme` -- the discretization scheme, whose within-cell basis is the trace's face-moment tail.

The method space MINTS its own trace (:attr:`trace`, :func:`~orpheus.transport.phase_spaces.angular_trace_over_faces`), once, AT CONSTRUCTION: the guarantee
that the four inputs make a trace is the constructor's and not the first reader's. A trace of another rule than the one given, and a scalar family, cannot be passed: there is no argument that could
disagree with the trace. The four inputs themselves are parsed at construction (a quadrature that lacks its weights, an empty face list, a mesh or a scheme that
lacks what the trace reads are ``TypeError``s naming the field), and a rule foreign to its mesh is refused: where the mesh poses a rule (an :class:`~orpheus.sn.problem.SNProblem` does, as ``quad``) the
quadrature is that rule. A face list other than the mesh's own remains spellable (the mesh-less test holder passes point faces; ``ELEGANCE-DEBT`` on the guard below names what retires it).
Everything else a realizer reads is a function of the trace and of the key:

* the face keys are :attr:`trace.summand_labels <orpheus.numerics.direct_sum.DirectSumSpace.summand_labels>`;
* the half-range (:class:`~orpheus.numerics.tangential.HalfRange`) of a face is the partition of the rule's ordinates by the sign of
  :math:`\sigma_f\,\Omega\cdot e_{c_f}`, where :math:`(c_f, \sigma_f)` is the outward normal the section of the face's orbit space names
  (:attr:`FaceSpec.normal <orpheus.numerics.trace.FaceSpec.normal>`): the face is the key of the summand, not a field of its axis; :meth:`~SNMethodSpace.half_range`
  reads one by the face (:class:`~orpheus.geometry.face.Face`).

A half-range of the wrong sign, of another face, a missing one, a face set that differs from the trace's and a rule that differs from the
trace's are therefore not refused: there is no argument to pass them by. The pair (summand, half-range) of a face is made in ONE place, here: the doors
:meth:`~SNMethodSpace.full`, :meth:`~SNMethodSpace.outflow`, :meth:`~SNMethodSpace.inflow`, :meth:`~SNMethodSpace.current`, :meth:`~SNMethodSpace.net_current` each read the face's summand with its half-range through the functions of
:mod:`orpheus.numerics.trace`, and :meth:`~SNMethodSpace.restriction` returns the restriction of a face's summand onto one of its two
half-traces, built once per face and tier by :meth:`TraceRestrictionOperator.onto
<orpheus.numerics.elementary_operators.TraceRestrictionOperator.onto>`. The typed realized operators read every half-space of a face
through these doors, and every door answers a face that is not in the trace with the one ``KeyError`` sentence of :meth:`~SNMethodSpace.half_range`.

The pairing of a label with its summand is made at the one production door, :func:`~orpheus.numerics.trace.trace_space`, which pairs each
:class:`~orpheus.numerics.trace.FaceSpec` with its own key; the method space calls it with the faces it holds, so the keys and the summands
agree by construction.

The space is held by the problem and compared by identity (``eq=False``): it is built once per problem, mints its trace in its constructor and holds the cache of the restrictions in one place.
The face a realization acts on is the :class:`~orpheus.transport.boundary_conditions.FaceSite`
the realizer receives beside the space, so there is exactly one face value per realization. The ERR-041 invariant itself, that ``inflow(face)`` holds exactly the ordinates with
:math:`\Omega\cdot n_f < 0`, is witnessed on the realizer
(``tests/gates/sn/operators/test_sn_boundary_realizer.py::TestVacuumRealizesOnTheTrace``).
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property
from typing import TYPE_CHECKING, Literal, assert_never

from orpheus.geometry.face import Face
from orpheus.numerics.elementary_operators import TraceRestrictionOperator
from orpheus.numerics.tangential import half_range
from orpheus.numerics.trace import cell_average_net_current, current, full, inflow, outflow

if TYPE_CHECKING:
    from orpheus.numerics.axis import Restriction
    from orpheus.numerics.operator import LinearOperator
    from orpheus.numerics.direct_sum import DirectSumSpace
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.numerics.space import TensorSpace
    from orpheus.numerics.tangential import HalfRange
    from orpheus.numerics.trace import FaceSpec
    from orpheus.transport.mesh.material_mesh import MaterialMesh
    from orpheus.transport.spatial.scheme import DiscretizationSchemeBase


__all__ = ["SNMethodSpace"]


@dataclass(frozen=True, eq=False)
class SNMethodSpace:  # concept: hub | role: component | kind: element
    r"""The method space of an SN face realization: the problem's inputs, and what is derived from them.

    See the module docstring for what is derived. The canonical construction site is ``SNProblem.__init__``,
    ``SNMethodSpace(self, self.quad, self.faces, self.scheme)``, built once per problem. The trace is minted in the constructor (it is no field); the half-ranges
    and the cache of the restrictions are :func:`~functools.cached_property`\ s, derived from it on the first read.

    ELEGANCE-DEBT[guard] #805: the four inputs are independent fields, so a rule foreign to its mesh is spellable and is refused here (:meth:`__post_init__`), and a face list other than the mesh's own
    is not. It retires when the space is built from the problem alone (``SNMethodSpace.of(problem)``, whose faces, rule and scheme are the problem's own attributes) and the mesh-less test holder builds a
    problem-shaped holder whose faces are its own.
    """

    mesh: "MaterialMesh"
    quadrature: "Quadrature"
    faces: "tuple[FaceSpec, ...]"
    scheme: "DiscretizationSchemeBase"

    def __post_init__(self) -> None:
        from orpheus.numerics.trace import FaceSpec
        from orpheus.transport.phase_spaces import angular_trace_over_faces

        if not hasattr(self.quadrature, "weights") or not hasattr(self.quadrature, "n_ordinates"):
            raise TypeError(f"SNMethodSpace: the quadrature must be a rule (weights, n_ordinates), got {type(self.quadrature).__name__}")
        if not (isinstance(self.faces, tuple) and self.faces and all(isinstance(face, FaceSpec) for face in self.faces)):
            raise TypeError(f"SNMethodSpace: the faces must be a non-empty tuple of FaceSpec, got {self.faces!r}")
        for field, value, needs in (("mesh", self.mesh, ("bulk_space", "ndim")), ("scheme", self.scheme, ("cell_basis",))):
            missing = [name for name in needs if not hasattr(value, name)]
            if missing:
                raise TypeError(f"SNMethodSpace: the {field} must provide {missing} (the trace is built from them), got {type(value).__name__}")
        posed = getattr(self.mesh, "quad", None)
        if posed is not None and posed != self.quadrature:
            raise ValueError(
                f"SNMethodSpace: the quadrature of {self.quadrature.n_ordinates} ordinates is foreign to its mesh, which poses a rule of {posed.n_ordinates} ordinates; "
                f"the method space is built over the rule the mesh poses"
            )
        self.__dict__["_trace"] = angular_trace_over_faces(self.faces, self.mesh, self.quadrature, self.scheme)

    @property
    def trace(self) -> "DirectSumSpace[Face, TensorSpace]":
        r"""The angular boundary trace of the problem's rule over its faces, minted by the constructor with the one builder, so a trace of another rule or of a scalar family cannot be passed.

        A property over the stored value, because the method space meets the protocol
        :class:`~orpheus.transport.fields.angular_boundary_source_sink.AngularTierDoors` through this member and pyright 1.1.410 does not read a
        ``cached_property`` as the property of a protocol."""
        return self.__dict__["_trace"]

    @cached_property
    def _half_ranges(self) -> "dict[Face, HalfRange]":
        r"""The half-range of every face, keyed by the face: the partition of the rule's ordinates by the sign of :math:`\sigma_f\,\Omega\cdot e_{c_f}`,
        the ambient column :math:`c_f` and the sign :math:`\sigma_f` the face's normal in the section of its orbit space (:attr:`FaceSpec.normal
        <orpheus.numerics.trace.FaceSpec.normal>`), never its axis index."""
        out: dict[Face, HalfRange] = {}
        for face in self.faces:
            column, sign = face.normal
            out[face.key] = half_range(self.quadrature, column, sign=sign)
        return out

    def _summand(self, key: Face) -> "TensorSpace":
        r"""The summand of the face keyed ``key``, by the one ``KeyError`` sentence of :meth:`half_range` when ``key`` is not a face of the trace."""
        self.half_range(key)
        return self.trace.summand(key)

    def full(self, key: Face) -> "TensorSpace":
        r""":math:`\Gamma(f)`, the whole ordinate slot of the face keyed ``key``: its summand."""
        return full(self._summand(key))

    def outflow(self, key: Face) -> "TensorSpace":
        r""":math:`\Gamma_+(f)`, the outflow half-trace of the face keyed ``key``."""
        return outflow(self._summand(key), self.half_range(key))

    def inflow(self, key: Face) -> "TensorSpace":
        r""":math:`\Gamma_-(f)`, the inflow half-trace of the face keyed ``key``."""
        return inflow(self._summand(key), self.half_range(key))

    def current(self, key: Face) -> "TensorSpace":
        r""":math:`S(f)`, the angle-integrated trace of the face keyed ``key``."""
        return current(self._summand(key))

    def net_current(self, key: Face) -> "LinearOperator":
        r""":math:`N_f`, the oriented current of the face keyed ``key``: its own summand with its own half-range (:func:`~orpheus.numerics.trace.cell_average_net_current`, which refuses a face-moment tail)."""
        return cell_average_net_current(key, self._summand(key), self.half_range(key))

    @cached_property
    def _restrictions(self) -> "dict[tuple[str, Face], TraceRestrictionOperator]":
        r"""The restriction of every face's summand onto its two half-traces, keyed ``(tier, key)``: built once, on the first read."""
        out: dict[tuple[str, Face], TraceRestrictionOperator] = {}
        for key in self.trace.summand_labels:
            summand = self.trace.summand(key)
            out[("outflow", key)] = TraceRestrictionOperator.onto(self.outflow(key), summand)
            out[("inflow", key)] = TraceRestrictionOperator.onto(self.inflow(key), summand)
        return out

    def restriction(self, key: Face, tier: Literal["outflow", "inflow"]) -> TraceRestrictionOperator:
        r"""The restriction :math:`\gamma_\pm` of the face keyed ``key`` onto its ``tier`` half-trace (``"outflow"`` or ``"inflow"``, the
        two half tiers of :data:`~orpheus.numerics.trace.TraceRole`).

        Raises
        ------
        KeyError
            If ``key`` is not the key of a traced face.
        AssertionError
            If ``tier`` is neither ``"outflow"`` nor ``"inflow"`` (the dispatch is closed; ``typing.assert_never``, which no ``-O`` strips).
        """
        self.half_range(key)
        match tier:
            case "outflow" | "inflow":
                return self._restrictions[(tier, key)]
            case _:
                assert_never(tier)

    def kept(self, key: Face, tier: Literal["outflow", "inflow"]) -> "Restriction":
        r"""The record of the cut of the face keyed ``key`` onto its ``tier`` half-trace: the ordinates the view keeps, with
        :meth:`~orpheus.numerics.axis.Restriction.positions_of`, the inverse of the view's injection. Equal by content to the restriction
        the view's angular axis stores; the holder hands it because it made the cut."""
        half = self.half_range(key)
        match tier:
            case "outflow":
                rows = half.outflow
            case "inflow":
                rows = half.inflow
            case _:
                assert_never(tier)
        return self._summand(key).axis("angular").restriction_at(rows.indices)

    def normal(self, key: Face) -> tuple[int, int]:
        r"""The outward normal of the face ``key`` in the ambient space, ``(column, sign)``: :attr:`FaceSpec.normal
        <orpheus.numerics.trace.FaceSpec.normal>` of the face, read from the section of its orbit space.

        Raises
        ------
        KeyError
            If ``key`` is not the key of a traced face (the one sentence of :meth:`half_range`).
        """
        self.half_range(key)
        return next(face.normal for face in self.faces if face.key == key)

    def half_range(self, key: Face) -> "HalfRange":
        r"""The half-range of the face keyed ``key``.

        Raises
        ------
        KeyError
            If ``key`` is not the key of a traced face (the message names the keys, the labels of the trace).
        """
        try:
            return self._half_ranges[key]
        except KeyError:
            raise KeyError(f"Unknown face '{key}': the traced faces are {[face.name for face in self.trace.summand_labels]}") from None
