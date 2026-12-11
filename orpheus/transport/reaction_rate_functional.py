r"""The §5.6 reaction-rate functional :math:`\langle \Sigma_x, \cdot\rangle`.

The reaction rate is the contraction of a flux against a reaction cross
section over the energy-group axis — the most fundamental scalar diagnostic
of reactor analysis:

.. math::

    r_x(\vec r) \;=\; \langle \Sigma_x, \phi\rangle
                \;=\; \sum_{g'} \Sigma_{x,g'}(\vec r)\,\phi_{g'}(\vec r) .

It is a :class:`~orpheus.numerics.functional.Functional` (field → scalar-field,
fiberwise over space) — a **co-vector** :math:`\langle \Sigma_x|`, the dual
companion of a flux :class:`~orpheus.numerics.vector.Vector`. The two named
instances are the **production rate** (``Σx = νΣf``) and the **absorption
rate** (``Σx = Σa``); the Rayleigh-quotient eigenvalue is their ratio
``k = ⟨νΣf,φ⟩ / ⟨Σa,φ⟩``.

Where this sits in the operator algebra
=======================================

:class:`ReactionRateFunctional` is the **row-factor of the fission rank-1
dyad**. Fission is the single-mode (rank-1 / ℓ=0) reaction kernel

.. math::

    F \;=\; |\chi\rangle\langle \nu\Sigma_f|
      \;=\; \texttt{outer}(\chi,\; \mathrm{ReactionRateFunctional}(\nu\Sigma_f)) ,

so :meth:`evaluate` (the contraction ``⟨νΣf, φ⟩``) **is** the production-rate
contraction the fission matvec performs — not a parallel description of it.
This is the rank-1 degenerate of the multi-mode scattering kernel
``R∘Λ∘M`` (the :class:`~orpheus.transport.frames.harmonic_frame.HarmonicFrame`
manages the analogous *stack* of co-vectors); see
:mod:`orpheus.transport.operators.integral_kernel_operator`.

Specialisation of :class:`InnerProductFunctional`
=================================================

:class:`ReactionRateFunctional` **specialises** the generic numerics co-vector
:class:`~orpheus.numerics.functional.InnerProductFunctional` (``⟨w, ·⟩``) by
carrying the weight as a domain-typed
:class:`~orpheus.transport.fields.cross_section_field.CrossSectionField` — which
brings ``.mesh``, the ``1/cm`` units, and the group/spatial shape — exactly as
:class:`~orpheus.transport.frames.harmonic_frame.HarmonicFrame` specialises
:class:`~orpheus.numerics.frame.GalerkinFrame`. The contraction is inherited
unchanged (the group axis, ``axis=0``); only the typed construction surface is
added.

References
----------

* Grand Report v3 §5.6 — the suffix law (Operator / Kernel / Functional);
  the reaction rate as the canonical Functional.
* Lewis, E.E. & Miller, W.F. (1993). *Computational Methods of Neutron
  Transport*. ANS. §1.1 — reaction rates and the fission source.
"""

from __future__ import annotations

from dataclasses import dataclass

from orpheus.numerics.functional import InnerProductFunctional
from orpheus.transport.fields.cross_section_field import CrossSectionField

__all__ = ["ReactionRateFunctional"]


@dataclass(frozen=True, eq=False, init=False, repr=False)
class ReactionRateFunctional(InnerProductFunctional):  # concept: rate | role: head | kind: element.covector
    r"""The reaction-rate co-vector :math:`\langle \Sigma_x, \phi\rangle`.

    A domain-typed :class:`~orpheus.numerics.functional.InnerProductFunctional`
    whose weight is a reaction cross section
    :math:`\Sigma_x` carried as a
    :class:`~orpheus.transport.fields.cross_section_field.CrossSectionField`.
    The group axis (``axis=0``) is contracted; the spatial axes survive as the
    per-cell reaction-rate **density** (no volume measure folded in — the
    volume-integrated rate is a separate spatial-measure concern).

    Build with the production cross section for the fission emission density
    (``ReactionRateFunctional(CrossSectionField.fission_production_of(mat_xs))``) or with the
    absorption cross section for the absorption rate. The weight is a
    snapshot of ``cross_section.values`` at construction: build the
    functional again after a depletion or feedback update. (The fission
    operator's own production rate is a separate, cached gather; the two
    sources of per-cell νΣ_f are #648.)

    Parameters
    ----------
    cross_section : CrossSectionField
        The reaction cross section :math:`\Sigma_x` (``1/cm``), shape
        ``(ng, *spatial)``. Production = :math:`\nu\Sigma_f`; absorption =
        :math:`\Sigma_a`.
    """

    cross_section: CrossSectionField

    def __init__(self, cross_section: CrossSectionField) -> None:
        # Set the inherited (frozen) base fields directly — the GalerkinFrame
        # specialisation pattern. The weight IS the cross section's value array
        # (axis 0 = groups); ``cross_section`` is retained for the domain handle
        # (``.mesh``, units).
        object.__setattr__(self, "cross_section", cross_section)
        object.__setattr__(self, "weight", cross_section.values)
        object.__setattr__(self, "axis", 0)

    def __repr__(self) -> str:
        return f"ReactionRateFunctional({self.cross_section!r})"
