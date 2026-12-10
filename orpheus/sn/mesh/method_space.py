r"""SN method space: the boundary trace, from which the quadrature and the half-ranges a realizer reads are derived.

The :class:`SNMethodSpace` is the SN-specific argument to
the SN table's door, :meth:`RealizerTable.realize <orpheus.transport.boundary_conditions.realization.RealizerTable.realize>` on
:data:`~orpheus.sn.boundary.realizer.SN_REALIZERS`. It turns a declared
unit (a chain of the response network) into a
:class:`~orpheus.sn.boundary.realized_operators.RealizedBoundary`, and it has ONE field:

* :attr:`trace` -- the angular boundary trace, the direct sum of :func:`~orpheus.numerics.trace.trace_space` with one tensor-space
  summand per face, labelled by the face's key.

Everything else a realizer reads is a function of the trace and is derived from it, so there is no argument that could disagree with it:

* the face keys are :attr:`trace.summand_labels <orpheus.numerics.direct_sum.DirectSumSpace.summand_labels>`;
* :attr:`quadrature` is the one rule the summands' angular axes are minted from (:func:`~orpheus.numerics.trace.face_rule`);
* the half-range (:class:`~orpheus.numerics.tangential.HalfRange`) of a face is the partition of that rule's ordinates by the sign of
  :math:`\sigma_f\,\mu_{a_f}`, where the axis :math:`a_f` is the face axis of the summand's own angular origin and :math:`\sigma_f` is the
  sign of the outward normal read from the face's label (:func:`~orpheus.geometry.faces.face_normal`); :meth:`~SNMethodSpace.half_range`
  reads one by the face's key.

A half-range of the wrong sign, of another face, a missing one, a face set that differs from the trace's and a rule that differs from the
trace's are therefore not refused: there is no argument to pass. The pair (summand, half-range) of a face is made in ONE place, here: the doors
:meth:`~SNMethodSpace.full`, :meth:`~SNMethodSpace.outflow`, :meth:`~SNMethodSpace.inflow`, :meth:`~SNMethodSpace.current`, :meth:`~SNMethodSpace.net_current` and :meth:`~SNMethodSpace.current_covector` each read the face's summand with its half-range through the functions of
:mod:`orpheus.numerics.trace`, and :meth:`~SNMethodSpace.restriction` returns the restriction of a face's summand onto one of its two
half-traces, built once per face and tier by :meth:`TraceRestrictionOperator.onto
<orpheus.numerics.elementary_operators.TraceRestrictionOperator.onto>`. The typed realized operators read every half-space of a face
through these doors, and every door answers a face that is not in the trace with the one ``KeyError`` sentence of :meth:`~SNMethodSpace.half_range`.

What stays a trust point is the pairing of a label with its summand, made at the one production door,
:func:`~orpheus.numerics.trace.trace_space`, which pairs each :class:`~orpheus.numerics.trace.FaceSpec` with its own key: the face form
:math:`|c|\,w` does not see the sign, so a trace built by hand with two opposite faces' summands under each other's labels is a trace this
class accepts. There is a second state: under ``-O``, where the parse of :meth:`~SNMethodSpace.__post_init__` does not run, a summand of another axis under a face's label
(the ``ymin`` summand under ``xmin``) is accepted too, and that face then answers the other face's half-range. Neither state is reachable from a problem: the one
``FaceSpec(`` site and the one ``trace_space(`` site of production (``phase_spaces.py``) are both keyed per face.

The space holds no mesh. The face a realization acts on is the :class:`~orpheus.transport.boundary_conditions.FaceSite`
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
from orpheus.numerics.trace import cell_average_net_current, current, face_current_covector, face_rule, full, inflow, is_angular_trace, outflow

if TYPE_CHECKING:
    from numpy.typing import NDArray

    from orpheus.numerics.axis import Restriction
    from orpheus.numerics.operator import LinearOperator
    from orpheus.numerics.direct_sum import DirectSumSpace
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.numerics.space import TensorSpace
    from orpheus.numerics.tangential import HalfRange


__all__ = ["SNMethodSpace"]


@dataclass(frozen=True)
class SNMethodSpace:  # concept: hub | role: component | kind: element
    r"""The method space of an SN face realization: the boundary trace, and what is derived from it.

    See the module docstring for what is derived. The canonical construction site is ``SNProblem.method_space``, ``SNMethodSpace(trace)``,
    built once per problem. The derived readings (:attr:`quadrature`, the half-ranges and the cache of the restrictions) are
    :func:`~functools.cached_property`\ s, so they are no fields: they enter neither the equality nor the hash.
    """

    trace: "DirectSumSpace[TensorSpace]"

    def __post_init__(self) -> None:
        if __debug__:
            # SCOPE-BOUNDARY[guard] a raw-constructor misuse check, under ``if __debug__:`` (the guarantee is the derivation of the quadrature and the half-ranges from the trace, not this parse); a raw construction on a trace whose summands are another family, another axis or two rules is a misuse the check does not guarantee against under ``-O``.
            # machinery: the angular trace of one rule as a type, minted at the trace's construction (W3)
            # ruling: W46 and W62 of unit N06 (``.claude/plans/ontology_w1_spec.md`` section 7.7), with the user's standing ruling of 2026-10-30
            # revisit: W3, when the trace is typed as the angular trace of one rule and a sum of another family or of two rules is unspellable here
            if not is_angular_trace(self.trace):
                raise TypeError(f"SNMethodSpace is posed on the angular boundary trace (a direct sum of face summands whose angular axes are minted from a quadrature with a face axis), got {self.trace!r}")
            rule = face_rule(self.trace.summands[0][1])[0]
            for label, summand in self.trace.summands:
                summand_rule, axis_index = face_rule(summand)
                if axis_index != face_normal(label)[0]:
                    raise ValueError(f"SNMethodSpace: the summand {label!r} weights its angular axis by the cosine along axis {axis_index}, but the face {label!r} lies on axis {face_normal(label)[0]}")
                if summand_rule != rule:
                    raise ValueError(f"SNMethodSpace: the summand {label!r} samples another quadrature than the first summand: a trace is posed on one rule")

    @cached_property
    def quadrature(self) -> "Quadrature":
        r"""The one angular quadrature the summands' angular axes are minted from (the first summand's; a trace is posed on one rule)."""
        return face_rule(self.trace.summands[0][1])[0]

    @cached_property
    def _half_ranges(self) -> "dict[str, HalfRange]":
        r"""The half-range of every face, keyed by the summand's label: the partition of the rule's ordinates by the sign of :math:`\sigma_f\,\mu_{a_f}`, the axis :math:`a_f` read from the summand's angular origin and the sign :math:`\sigma_f` from the label."""
        out: dict[str, HalfRange] = {}
        for label, summand in self.trace.summands:
            rule, axis_index = face_rule(summand)
            out[label] = half_range(rule, axis_index, sign=face_normal(label)[1])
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

    def current_covector(self, key: str) -> "NDArray":
        r""":math:`J_f`, the oriented current of the face keyed ``key`` read as a covector on its coordinates (:func:`~orpheus.numerics.trace.face_current_covector`)."""
        return face_current_covector(key, self._summand(key), self.half_range(key))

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
