r"""SN method space: the quadrature, the boundary trace and the faces a realizer reads.

The :class:`SNMethodSpace` is the SN-specific argument to
the SN table's door, :meth:`RealizerTable.realize <orpheus.transport.boundary_conditions.realization.RealizerTable.realize>` on
:data:`~orpheus.sn.boundary.realizer.SN_REALIZERS`. It carries the four things an SN realizer needs to turn a declared
unit (a chain of the response network) into a
:class:`~orpheus.sn.boundary.realized_operators.RealizedBoundary`:

* :attr:`quadrature` -- the angular quadrature (ordinate direction cosines and weights).
* :attr:`trace` -- the angular boundary trace, the direct sum of :func:`~orpheus.numerics.trace.trace_space` with one tensor-space
  summand per face, labelled by the face's key.
* :attr:`faces` -- the traced faces (:class:`~orpheus.numerics.trace.FaceSpec`), in the order of the trace's summands.
* :attr:`half_ranges` -- the half-range (:class:`~orpheus.numerics.tangential.HalfRange`) of each face, in the order of :attr:`faces`;
  the method :meth:`~SNMethodSpace.half_range` reads one by the face's key.

A half-range is a partition of the ordinates and names no face, so the pair (summand, half-range) of a face is made in ONE place, here:
the doors :meth:`~SNMethodSpace.full`, :meth:`~SNMethodSpace.outflow`, :meth:`~SNMethodSpace.inflow`, :meth:`~SNMethodSpace.current` and
:meth:`~SNMethodSpace.net_current` each read ``trace.summand(key)`` with ``half_range(key)`` through the functions of
:mod:`orpheus.numerics.trace`, and :meth:`~SNMethodSpace.restriction` returns the restriction of a face's summand onto one of its two
half-traces, built once per face and tier by :meth:`TraceRestrictionOperator.onto
<orpheus.numerics.elementary_operators.TraceRestrictionOperator.onto>`. The typed realized operators read every half-space of a face
through these doors.

The space holds the faces of the problem and no mesh. The face a realization acts on is the :class:`~orpheus.transport.boundary_conditions.FaceSite`
the realizer receives beside the space, so there is exactly one face value per realization: the space never selects a face, and a reader
reads a face's half-range and tiers from it by the face's key. The ERR-041 invariant itself, that ``inflow(face)`` holds exactly the ordinates with
:math:`\Omega\cdot n_f < 0`, is witnessed on the realizer
(``tests/gates/sn/operators/test_sn_boundary_realizer.py::TestVacuumRealizesOnTheTrace``).
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property
from typing import TYPE_CHECKING, Literal

from orpheus.numerics.elementary_operators import TraceRestrictionOperator
from orpheus.numerics.trace import current, full, inflow, net_current, outflow

if TYPE_CHECKING:
    from orpheus.numerics.axis import Restriction
    from orpheus.numerics.direct_sum import DirectSumSpace
    from orpheus.numerics.operator import LinearOperator
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.numerics.space import TensorSpace
    from orpheus.numerics.tangential import HalfRange
    from orpheus.numerics.trace import FaceSpec


__all__ = ["SNMethodSpace"]


@dataclass(frozen=True)
class SNMethodSpace:  # concept: hub | role: component | kind: element
    r"""The method space of an SN face realization: the quadrature, the boundary trace and the faces with their half-ranges.

    See the module docstring for the field semantics. :attr:`faces` and :attr:`half_ranges` are tuples that compare by content, in
    the same order. The canonical construction site is ``SNProblem.method_space``, which is built once per problem. The cache of the
    restrictions is a :func:`~functools.cached_property`, so it is no field: it enters neither the equality nor the hash.
    """

    quadrature: "Quadrature"
    trace: "DirectSumSpace[TensorSpace]"
    faces: "tuple[FaceSpec, ...]"
    half_ranges: "tuple[HalfRange, ...]"

    def full(self, key: str) -> "TensorSpace":
        r""":math:`\Gamma(f)`, the whole ordinate slot of the face keyed ``key``: its summand."""
        return full(self.trace.summand(key))

    def outflow(self, key: str) -> "TensorSpace":
        r""":math:`\Gamma_+(f)`, the outflow half-trace of the face keyed ``key``."""
        half = self.half_range(key)
        return outflow(self.trace.summand(key), half)

    def inflow(self, key: str) -> "TensorSpace":
        r""":math:`\Gamma_-(f)`, the inflow half-trace of the face keyed ``key``."""
        half = self.half_range(key)
        return inflow(self.trace.summand(key), half)

    def current(self, key: str) -> "TensorSpace":
        r""":math:`S(f)`, the angle-integrated trace of the face keyed ``key``."""
        return current(self.trace.summand(key))

    def net_current(self, key: str) -> "LinearOperator":
        r"""The net current through the face keyed ``key``: the functional :func:`~orpheus.numerics.trace.net_current` of its summand and its half-range."""
        half = self.half_range(key)
        return net_current(self.trace.summand(key), half)

    @cached_property
    def _restrictions(self) -> "dict[tuple[str, str], TraceRestrictionOperator]":
        r"""The restriction of every face's summand onto its two half-traces, keyed ``(tier, key)``: built once, on the first read."""
        out: dict[tuple[str, str], TraceRestrictionOperator] = {}
        for face in self.faces:
            summand = self.trace.summand(face.key)
            out[("outflow", face.key)] = TraceRestrictionOperator.onto(self.outflow(face.key), summand)
            out[("inflow", face.key)] = TraceRestrictionOperator.onto(self.inflow(face.key), summand)
        return out

    def restriction(self, key: str, tier: Literal["outflow", "inflow"]) -> TraceRestrictionOperator:
        r"""The restriction :math:`\gamma_\pm` of the face keyed ``key`` onto its ``tier`` half-trace (``"outflow"`` or ``"inflow"``, the
        two half tiers of :data:`~orpheus.numerics.trace.TraceRole`).

        Raises
        ------
        KeyError
            If ``key`` is not the key of a traced face.
        """
        self.half_range(key)
        return self._restrictions[(tier, key)]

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
        return self.trace.summand(key).axis("angular").restriction_at(rows.indices)

    def half_range(self, key: str) -> "HalfRange":
        r"""The half-range of the face keyed ``key``.

        Raises
        ------
        KeyError
            If ``key`` is not the key of a traced face (the message names the keys).
        """
        for face, half in zip(self.faces, self.half_ranges):
            if face.key == key:
                return half
        raise KeyError(f"Unknown face {key!r}: the traced faces are {[face.key for face in self.faces]}")
