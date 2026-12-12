r"""The volume-integrated reaction rate :math:`\langle \Sigma_x, \phi\rangle_V`: the integral co-vector pulled back through the multiplier of the cross section.

:class:`IntegratedReactionRate` composes a :class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator` with the space's integration co-vector, so it sits above the
operators; the per-cell functional :class:`~orpheus.transport.reaction_rate_functional.ReactionRateFunctional`, which the operators consume, sits below them
(:mod:`orpheus.transport.reaction_rate_functional`).
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from functools import cached_property
from typing import TYPE_CHECKING

from orpheus.numerics.operator import integral_pullback_covector
from orpheus.numerics.space import Covector
from orpheus.transport.fields.cross_section_field import CrossSectionField
from orpheus.transport.operators.multiplication_operator import MultiplicationOperator

if TYPE_CHECKING:
    from orpheus.transport.fields.scalar_flux import ScalarFlux

__all__ = ["IntegratedReactionRate"]


@dataclass(frozen=True, eq=False, init=False, repr=False)
class IntegratedReactionRate:  # concept: rate | role: twin | kind: element.covector
    r"""The volume-integrated reaction rate :math:`\langle \Sigma_x, \phi\rangle_V`, the integral co-vector pulled back through the multiplier of :math:`\Sigma_x`.

    A :class:`~orpheus.numerics.functional.Functional` returning a **scalar**
    (not a scalar-field): the total reaction rate over the whole spatial domain,

    .. math::

        R_x(\phi) \;=\; \int_V \sum_{g'} \Sigma_{x,g'}(\vec r)\,\phi_{g'}(\vec r)\,dV
                  \;=\; \langle \Sigma_x, \phi\rangle_V
                  \;=\; \sum_i c_i\,\phi_i ,
        \qquad c = M[\Sigma_x]^{\mathsf T}\,\textstyle\int_V = \Sigma_x \odot \textstyle\int_V .

    It IS the co-vector of its cross section on the cross section's space
    :math:`V`: :attr:`covector` is the rate :math:`r(\phi) = \langle 1, M[\Sigma_x]\phi\rangle`
    read as a co-vector, the integration co-vector :attr:`~orpheus.numerics.space.FunctionSpace.integral`
    pulled back through the multiplier :math:`M[\Sigma_x]` (a
    :class:`~orpheus.numerics.space.Covector`, minted once, :meth:`_pullback`), and the value on
    a flux is the canonical contraction. The space's integration co-vector is the product of
    the energy axis's counting measure (a theorem of the multigroup
    convention, :class:`~orpheus.numerics.axis.EnergyAxis`) and the spatial
    axis's cell volumes, so the contraction is :math:`\sum_g \sum_i \Sigma_{x,gi}\,\phi_{gi}\,V_i`.
    The space answers the measure (CS4b S3); this class reads no axis.

    It equals the volume integral of the per-cell reaction-rate density: the
    fibrewise co-vector :class:`~orpheus.transport.reaction_rate_functional.ReactionRateFunctional` contracts the group
    axis and leaves a density over the cells, and integrating that density
    over the cells gives :math:`R_x(\phi)`. The two are one integral in two
    association orders, which is why they agree to round-off and not bit
    for bit.

    Until the space-membership unit U2 (2026-10-30) the body contracted the
    group axis through the per-cell density :class:`~orpheus.transport.reaction_rate_functional.ReactionRateFunctional`
    and then summed against the last axis's weights, which assumed the
    spatial measure sat on the last axis. The two spellings re-associate one
    product and reduce in another order: `[M]` the spec's drift battery, 144
    of 202 calls bit-equal and the rest within 4.2e-16 relative
    (``scratch/membership_covector/spec/spec.md`` §U2.3).

    This is the canonical typed object for the **k-eigenvalue numerator and
    denominator** — ``k = R_{νΣf}(φ) / R_{Σa}(φ)`` (plus per-method terms: the diffusion
    leakage, an explicit additive correction, and the SN ``(n,2n)`` emission, a linear functional of the flux (the integral
    pulled back through its operator) that this class does not read because its operator is not a multiplier). The unweighted call is the
    **φ†=1 degenerate** of the adjoint-weighted bilinear
    :math:`\langle \phi^\dagger, M[\Sigma_x]\,\phi\rangle = \int_V \sum_g
    \phi^\dagger_g \Sigma_{x,g} \phi_g\,dV` — which is **LIVE** (P6, #281):
    pass ``adjoint=`` (the importance :math:`\varphi^*`, a
    :class:`~orpheus.transport.fields.scalar_flux.ScalarFlux`) to
    :meth:`evaluate` for the bilinear itself, the vector-channel worth
    numerator of the eigenvalue-consistent collapse (theorem T1 of the
    algebra of record, :mod:`orpheus.derivations.common.homogenization`).

    Parameters
    ----------
    cross_section : CrossSectionField
        The reaction cross section :math:`\Sigma_x`, a member of the space
        whose metric supplies the volume integral. Production =
        :math:`\nu\Sigma_f`; absorption = :math:`\Sigma_a`.
    """

    cross_section: CrossSectionField

    def __init__(self, cross_section: CrossSectionField) -> None:
        object.__setattr__(self, "cross_section", cross_section)

    @staticmethod
    def _pullback(density: CrossSectionField) -> Covector:
        r"""The co-vector :math:`M[\rho]^{\mathsf T}\,\int_V = \rho \odot \int_V` of :math:`V^{*}`, for the coefficient field ``density`` of the space :math:`V` it lives on: the rate is
        :math:`r(\phi) = \langle 1, M[\rho]\phi\rangle`, so its co-vector is the integration co-vector :attr:`~orpheus.numerics.space.FunctionSpace.integral`
        pulled back through the multiplier (a coefficient is the symbol of a zeroth-order operator, :mod:`orpheus.transport.fields._coefficient_role`): the one primitive
        :func:`~orpheus.numerics.operator.integral_pullback_covector`, applied to the multiplier. It touches neither ``flat`` nor ``DualPairing``."""
        space = density.space
        multiplier = MultiplicationOperator(coefficient=density, domain=space, codomain=space)
        return integral_pullback_covector(multiplier)

    @cached_property
    def covector(self) -> Covector:
        r"""The co-vector :math:`\Sigma_x \odot \int_V` on :math:`V^{*}` (:meth:`_pullback`), minted once per rate."""
        return self._pullback(self.cross_section)

    def evaluate(self, phi, *, adjoint: "ScalarFlux | None" = None) -> float:
        r"""Return :math:`\langle \Sigma_x, \phi\rangle_V` — or the bilinear.

        With ``adjoint=None`` (the default): the volume-integrated reaction
        rate, the pairing of :attr:`covector` with ``phi``. With ``adjoint=``
        an importance field :math:`\varphi^*`, the **adjoint-weighted
        bilinear**

        .. math::

            \big\langle \varphi^*\!\odot\Sigma_x,\; \phi\big\rangle_V
            \;=\; \int_V \sum_g \varphi^*_g\,\Sigma_{x,g}\,\phi_g\,dV ,

        the vector-channel worth numerator of the eigenvalue-consistent
        collapse (T1, :mod:`orpheus.derivations.common.homogenization`).
        The importance is folded into the DENSITY (it pairs with the test
        side, never the carrier) and the result is the covector of the folded coefficient, pulled back
        through its multiplier (:meth:`_pullback`). The degenerate law is exact: a flat :math:`\varphi^* = 1`
        reproduces the unweighted call bit-for-bit (``1.0 * x == x`` in IEEE
        floats, and both route through one mint).

        Parameters
        ----------
        phi : Field or NDArray
            The flux, a member of the cross section's space: a typed member
            is compared by content on every run; a bare array must have the
            space's exact shape, checked on every run.
        adjoint : ScalarFlux, optional
            The importance :math:`\varphi^*` (e.g.
            ``adjoint_solution.importance``), on the SAME space as the cross
            section (content equality, the σ↔geometry pairing).

        Raises
        ------
        ValueError
            If ``phi`` or ``adjoint`` is not a member of the cross section's
            space.
        """
        if adjoint is None:
            return self.covector.evaluate(phi)
        # The importance folds into the coefficient (it pairs with the test
        # side, never the carrier); the space's own membership verb admits it.
        folded = replace(self.cross_section, values=self.cross_section.space.coordinates_of(adjoint) * self.cross_section.values)
        return self._pullback(folded).evaluate(phi)

    def __repr__(self) -> str:
        return f"IntegratedReactionRate({self.cross_section!r})"
