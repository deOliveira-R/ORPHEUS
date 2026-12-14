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

The method space MINTS its own trace (:attr:`trace`, :func:`~orpheus.transport.phase_spaces.angular_trace_over_faces`, built once on the first read),
so a rule that is foreign to the trace, a trace of another face list and a scalar family cannot be passed: there is no argument that could disagree
with it. Everything else a realizer reads is a function of the trace and of the key:

* the face keys are :attr:`trace.summand_labels <orpheus.numerics.direct_sum.DirectSumSpace.summand_labels>`;
* the half-range (:class:`~orpheus.numerics.tangential.HalfRange`) of a face is the partition of the rule's ordinates by the sign of
  :math:`\sigma_f\,\mu_{a_f}`, where :math:`(a_f, \sigma_f)` is the outward normal read from the face's key
  (:func:`~orpheus.geometry.faces.face_normal`): the face is the key of the summand, not a field of its axis; :meth:`~SNMethodSpace.half_range`
  reads one by the face's key.

A half-range of the wrong sign, of another face, a missing one, a face set that differs from the trace's and a rule that differs from the
trace's are therefore not refused: there is no argument to pass. The pair (summand, half-range) of a face is made in ONE place, here: the doors
:meth:`~SNMethodSpace.full`, :meth:`~SNMethodSpace.outflow`, :meth:`~SNMethodSpace.inflow`, :meth:`~SNMethodSpace.current`, :meth:`~SNMethodSpace.net_current` each read the face's summand with its half-range through the functions of
:mod:`orpheus.numerics.trace`, and :meth:`~SNMethodSpace.restriction` returns the restriction of a face's summand onto one of its two
half-traces, built once per face and tier by :meth:`TraceRestrictionOperator.onto
<orpheus.numerics.elementary_operators.TraceRestrictionOperator.onto>`. The typed realized operators read every half-space of a face
through these doors, and every door answers a face that is not in the trace with the one ``KeyError`` sentence of :meth:`~SNMethodSpace.half_range`.

The pairing of a label with its summand is made at the one production door, :func:`~orpheus.numerics.trace.trace_space`, which pairs each
:class:`~orpheus.numerics.trace.FaceSpec` with its own key; the method space calls it with the faces it holds, so the keys and the summands
agree by construction.

The space is held by the problem and compared by identity (``eq=False``): it is built once per problem and holds the cache of the restrictions in one place.
The face a realization acts on is the :class:`~orpheus.transport.boundary_conditions.FaceSite`
the realizer receives beside the space, so there is exactly one face value per realization. The ERR-041 invariant itself, that ``inflow(face)`` holds exactly the ordinates with
:math:`\Omega\cdot n_f < 0`, is witnessed on the realizer
(``tests/gates/sn/operators/test_sn_boundary_realizer.py::TestVacuumRealizesOnTheTrace``).
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property
from typing import TYPE_CHECKING, Literal, assert_never

from orpheus.geometry.faces import face_normal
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
    ``SNMethodSpace(self, self.quad, self.faces, self.scheme)``, built once per problem. The derived readings (:attr:`trace`, the half-ranges and the
    cache of the restrictions) are :func:`~functools.cached_property`\ s, so they are no fields.
    """

    mesh: "MaterialMesh"
    quadrature: "Quadrature"
    faces: "tuple[FaceSpec, ...]"
    scheme: "DiscretizationSchemeBase"

    @property
    def trace(self) -> "DirectSumSpace[TensorSpace]":
        r"""The angular boundary trace of the problem's rule over its faces: the one builder, so a foreign rule, a trace of another face list or of a scalar family cannot be passed.

        Built once, on the first read (:attr:`_trace`). A property over the cached value, because the method space meets the protocol
        :class:`~orpheus.transport.fields.angular_boundary_source_sink.AngularTierDoors` through this member and pyright 1.1.410 does not read a
        ``cached_property`` as the property of a protocol."""
        return self._trace

    @cached_property
    def _trace(self) -> "DirectSumSpace[TensorSpace]":
        from orpheus.transport.phase_spaces import angular_trace_over_faces

        return angular_trace_over_faces(self.faces, self.mesh, self.quadrature, self.scheme)

    @cached_property
    def _half_ranges(self) -> "dict[str, HalfRange]":
        r"""The half-range of every face, keyed by the face's key: the partition of the rule's ordinates by the sign of :math:`\sigma_f\,\mu_{a_f}`, :math:`(a_f, \sigma_f)` read from the key."""
        out: dict[str, HalfRange] = {}
        for label in self.trace.summand_labels:
            axis_index, sign = face_normal(label)
            out[label] = half_range(self.quadrature, axis_index, sign=sign)
        return out

    def _summand(self, key: str) -> "TensorSpace":
        r"""The summand of the face keyed ``key``, by the one ``KeyError`` sentence of :meth:`half_range` when ``key`` is not a face of the trace."""
        self.half_range(key)
        return self.trace.summand(key)

    def full(self, key: str) -> "TensorSpace":
        r""":math:`\Gamma(f)`, the whole ordinate slot of the face keyed ``key``: its summand."""
        return full(self._summand(key))

    def outflow(self, key: str) -> "TensorSpace":
        r""":math:`\Gamma_+(f)`, the outflow half-trace of the face keyed ``key``."""
        return outflow(self._summand(key), self.half_range(key))

    def inflow(self, key: str) -> "TensorSpace":
        r""":math:`\Gamma_-(f)`, the inflow half-trace of the face keyed ``key``."""
        return inflow(self._summand(key), self.half_range(key))

    def current(self, key: str) -> "TensorSpace":
        r""":math:`S(f)`, the angle-integrated trace of the face keyed ``key``."""
        return current(self._summand(key))

    def net_current(self, key: str) -> "LinearOperator":
        r""":math:`N_f`, the oriented current of the face keyed ``key``: its own summand with its own half-range (:func:`~orpheus.numerics.trace.cell_average_net_current`, which refuses a face-moment tail)."""
        return cell_average_net_current(key, self._summand(key), self.half_range(key))

    @cached_property
    def _restrictions(self) -> "dict[tuple[str, str], TraceRestrictionOperator]":
        r"""The restriction of every face's summand onto its two half-traces, keyed ``(tier, key)``: built once, on the first read."""
        out: dict[tuple[str, str], TraceRestrictionOperator] = {}
        for key in self.trace.summand_labels:
            summand = self.trace.summand(key)
            out[("outflow", key)] = TraceRestrictionOperator.onto(self.outflow(key), summand)
            out[("inflow", key)] = TraceRestrictionOperator.onto(self.inflow(key), summand)
        return out

    def restriction(self, key: str, tier: Literal["outflow", "inflow"]) -> TraceRestrictionOperator:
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

    def kept(self, key: str, tier: Literal["outflow", "inflow"]) -> "Restriction":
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

    def half_range(self, key: str) -> "HalfRange":
        r"""The half-range of the face keyed ``key``.

        Raises
        ------
        KeyError
            If ``key`` is not the key of a traced face (the message names the keys, the labels of the trace).
        """
        try:
            return self._half_ranges[key]
        except KeyError:
            raise KeyError(f"Unknown face {key!r}: the traced faces are {list(self.trace.summand_labels)}") from None
