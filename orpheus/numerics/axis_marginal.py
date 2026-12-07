r"""The marginal over one axis of a product space: retraction, section, pullback.

A space built from axes, :math:`V = V_k \otimes V_{\rm rest}`, carries the
product metric :math:`G = G_k \otimes G_{\rm rest}` (an axis-built space
admits no other: its metric is derived from its axes, and a positioned form
sits only on a measure-less axis's own block). Marginalising over the axis
:math:`k` is integration along it, which is the pairing with the constant
function :math:`1` on that factor.

**The unit, its covector and its embedding** (ruling 36 of the numerics-untangling plan).
The axis owns its unit :math:`u`, the coordinates of the constant function
:math:`1` in the axis's own representation
(:attr:`~orpheus.numerics.axis.Axis.unit`; minted with the axis, ruling 37):
all ones on a nodal axis, :math:`e_0` on a continuum harmonic or Legendre
head, the moments :math:`\Phi^{\mathsf T} w` on a head a frame has dressed,
:math:`e_0` on the LD scheme's spatial-moment axis. The covector of
integration is the coordinates of :math:`1` in the chart opposite to the slot's
(:meth:`~orpheus.numerics.factor.Factor.integration_covector`, where the law is derived): in a slot of the unit's own chart
(:attr:`~orpheus.numerics.axis.Axis.unit_chart`) it is :math:`m = G_k\,u`, the slot's form applied to the unit (the weights, a
positioned form, or the identity of the counting measure), and then :math:`\langle m, c\rangle = \langle u, c\rangle_{G_k}` is
the integral of the function :math:`c` represents, against whatever measure
the axis carries; in a slot of the other chart it is :math:`u` itself. What the pullback and the section EMBED is the coordinates of :math:`1` in the
slot's own chart, :math:`u_s` (:math:`u_s = u` in a slot of the unit's chart, :math:`G_D\,u` in an INTEGRATED slot over a DENSITY unit, :math:`G_D^{-1}u`
in a DENSITY slot over an INTEGRATED unit; :math:`G_D` is the density-chart form, and :math:`G_D^{-1}` is its inverse face: the inverse face of a frame head's Gram, the
masked reciprocal on a diagonal head and the Moore–Penrose inverse on a dense one) (:meth:`~orpheus.numerics.factor.Factor.embedded_constant`), and :math:`\langle m, u_s\rangle` is the measure's MASS (:math:`\Sigma w`, :math:`4\pi`, the reference
cell's volume 1).

**The three arrows**, minted together, once per (space, axis label):

* the retraction :math:`R = m^{\mathsf T} \otimes \mathrm{id}_{\rm rest}`
  (:class:`AxisRetractionOperator`), fibre integration, the pushforward
  :math:`\pi_*`;
* the pullback :math:`\pi^* = u_s \otimes \mathrm{id}_{\rm rest}`
  (:class:`AxisPullbackOperator`), the Hilbert adjoint :math:`R^\dagger`
  exactly, because under the product metric
  :math:`\langle R\psi, \phi\rangle_{\rm rest}
  = \langle \psi, u_s \otimes \phi\rangle_G`, wherever :math:`u_s` is built: the slot's form carries the constant of one chart to the other,
  :math:`G_k u_s = m` (on a frame head :math:`m = u` lies in the range of the Gram, so this holds on a singular head too): no metric sandwich, and
  :math:`G` is never inverted in the adjoint's own law;
* the section :math:`E = (u_s / \langle m, u_s\rangle) \otimes
  \mathrm{id}_{\rm rest}` (:class:`AxisSectionOperator`), the Moore–Penrose
  right inverse :math:`R^\dagger (R R^\dagger)^{-1}` and the operator with :math:`R \circ E =
  \mathrm{id}` in every chart. A zero mass (a signed measure summing to zero, or a slot whose embedded constant has no mass: the constant inside its ``K``, or absent from ``S`` on a head orthogonal to the constants) is refused where the mass is read, so the
  section is never applied through a division by it.

The nodal case is the pair the tree shipped before the unit existed:
:math:`u = 1`, :math:`m = w`, :math:`\langle m, u\rangle = \Sigma w`. The
retraction and the pullback are bit-identical to it (gated), and so is the
section wherever its divisor is: that divisor is now the correctly rounded
mass, ``math.fsum`` (ruling 38), which differs from the retired spelling (the
throw-away frame's Gram entry) on 68 of 120 shipped rules.

**What is refused, and why** (at the one mint, :func:`_mint`, except the two refusals that read a value only the section and the pullback need,
the zero mass, at :attr:`AxisSectionOperator.mass`, and the representative on a singular form, at the first read of the embedded constant):

* a direct sum, refused first by the guard of :func:`_mint` (it has no named factors of its own: ask a summand), or a label naming not exactly one axis (the tensor space's
  by-label resolver, ``TensorSpace._axis_index``);
* a typed :class:`~orpheus.numerics.axis.EnergyAxis`: the energy axis
  persists at its one-cell member, and its collapse is condensation;
* a single-axis space: its marginal would be a bare scalar, not a space;
* the section over an axis of zero mass;
* the section and the pullback over a DENSITY slot of a head written in the INTEGRATED chart whose form is singular and whose slot quotients by a kernel:
  the density coordinates of the constant are then a coset of the kernel, and its representative is not ruled (the code returns one, the minimum-norm
  representative the slot's own Riesz map returns for every member). They refuse at the first read of the embedded constant; the retraction over the
  slot is built and legal.

Before ruling 36 a MODAL axis was refused ("the modal average is the
coefficient at the average slot") and so was a positioned form on the
collapsed axis ("two measures on one block"). Both refusals are retired: the
unit makes the modal marginal an integral, and a form on the axis's block IS
:math:`G_k`, which :math:`m = G_k u` uses.

The arrows are downstream constructors of the space (``.of(space, label)``,
ruling 34's form); the space itself carries no lift verb.
"""

from __future__ import annotations

import math
from functools import cached_property
from typing import TYPE_CHECKING, NamedTuple

import numpy as np

from orpheus.numerics.axis import EnergyAxis, FromBasis, VarianceChart
from orpheus.numerics.coefficient_layout import CellLayout
from orpheus.numerics.declaration import intersect
from orpheus.numerics.instance_cache import cached_on
from orpheus.numerics.metric import NoForm
from orpheus.numerics.operator import LinearOperator

if TYPE_CHECKING:
    from orpheus.numerics.direct_sum import SpaceArms
    from orpheus.numerics.factor import Factor
    from orpheus.numerics.space import Member, TensorSpace

__all__ = ["AxisPullbackOperator", "AxisRetractionOperator", "AxisSectionOperator"]


def _frozen(array: np.ndarray) -> np.ndarray:
    r"""``array`` with its write flag cleared: a cached array shared by every holder of the memoised arrows is read-only."""
    array.setflags(write=False)
    return array


class _AxisMarginalBase(LinearOperator):  # concept: natural | role: head | kind: morphism.operator
    r"""What the three arrows of one axis marginal retain.

    The bound product spaces, the ndarray dims the axis occupies, the axis's
    shape, and one flat vector over the axis (the covector :math:`m` on the
    retraction, the constant :math:`u_s` in the slot's chart on the pullback and the section). Nothing
    else: no axis, no frame, no generator.

    An axis may span several ndarray dims (the 2-D spatial axis is one
    factor of shape ``(nx, ny)``); the arrows contract and scatter over all
    of them. Every arrow is born bound: an operator without its two spaces
    does not exist here.
    """

    def __init__(
        self,
        *,
        full_space: "TensorSpace",
        marginal_space: "TensorSpace",
        axis_shape: tuple[int, ...],
        dims: tuple[int, ...],
    ) -> None:
        self._full_space = full_space
        self._marginal_space = marginal_space
        self._axis_shape = axis_shape
        self._dims = dims

    # ── the two kernels (one spelling per direction) ────────────────────

    def _contract(self, x: np.ndarray, vector: np.ndarray) -> np.ndarray:
        r"""``Σ_axis vector · x`` — the pairing with a flat vector over the axis.

        Spelled to be BIT-IDENTICAL with the shipped angular reduction
        (``einsum("n,ng...->g...", w, values)``) on its case, a leading
        one-dim axis: ``moveaxis`` to the front is then the identity view
        (gated ``np.array_equal``). A multi-dim axis is fused to one flat
        dim first.
        """
        x = np.asarray(x)
        if len(self._dims) == 1:
            moved = np.moveaxis(x, self._dims[0], 0)
        else:
            moved = np.moveaxis(x, self._dims, range(len(self._dims)))
            moved = moved.reshape(-1, *moved.shape[len(self._dims):])
        return np.einsum("n,n...->...", vector, moved)

    def _scatter(self, x: np.ndarray, vector: np.ndarray) -> np.ndarray:
        r"""``vector ⊗ x`` — ``x`` placed across the axis dims, slot ``n``
        scaled by ``vector[n]`` (a fresh C-contiguous array)."""
        out = np.multiply.outer(vector.reshape(self._axis_shape), np.asarray(x))
        return np.ascontiguousarray(np.moveaxis(out, range(len(self._dims)), self._dims))

    @property
    def is_invertible(self) -> bool:
        return False

    @property
    def is_adjointable(self) -> bool:
        return True


class AxisRetractionOperator(_AxisMarginalBase):  # concept: natural | role: arm | kind: morphism.operator
    r"""The retraction :math:`R = \pi_* = m^{\mathsf T} \otimes \mathrm{id}`:
    fibre integration over one named axis,
    :math:`(R\psi)(\cdot) = \sum_n m_n\, \psi(n, \cdot)`.

    **Canonical names.** :math:`R \circ E = \mathrm{id}` (up to the
    re-association of :math:`\Sigma_n m_n u_n / \langle m, u\rangle`:
    `[M]` at most :math:`N/3` ULP over 120 shipped rules, :math:`N` the
    axis's slot count) makes :math:`R` a *retraction* (split epimorphism)
    and :math:`E` its *section* (Mac Lane, CWM §I.5). Its Hilbert adjoint is
    the pullback :math:`\pi^*` (:class:`AxisPullbackOperator`), returned by
    :meth:`adjoint` as an object minted with the retraction, so
    ``R.H.H is R``. The generic metric sandwich :math:`\sharp\,
    R^{\mathsf T} \flat` is the same operator in exact arithmetic on a
    nonsingular metric; it re-associates and so rounds a few ULP away, and
    where the metric is singular (a zero weight, a frame head of deficient
    rank) the adjoint is not unique and the two differ while both satisfy
    reciprocity. The closed form is the law, and the sandwich is its
    independent witness.

    On the angular axis this is the scalar flux
    :math:`\phi = \sum_n w_n \psi_n` (`[M]` bit-identical with the shipped
    einsum), on a spatial axis the volume integral, and on a moment head the
    integral of the represented function: :math:`\langle m, \varphi\rangle =
    \int \psi\,d\mu` on a frame-dressed head (:math:`m = G^{+} B e_0`),
    :math:`4\pi c_{00}` on a continuum harmonic head.

    The two lifts differ by the mass: :math:`R^\dagger = \langle m,
    u\rangle\, E` up to rounding. Naming both arrows is the anti-ERR-051
    move: a single verb would have had to choose a convention, and a
    re-pointed call site would silently change a source by the mass.

    Structurally rank-deficient (the marginal discards the axis); the
    Euclidean transpose is the scatter :math:`m \otimes \phi`.
    """

    def __init__(
        self,
        *,
        full_space: "TensorSpace",
        marginal_space: "TensorSpace",
        axis_shape: tuple[int, ...],
        dims: tuple[int, ...],
        factor: "Factor",
    ) -> None:
        super().__init__(
            full_space=full_space, marginal_space=marginal_space,
            axis_shape=axis_shape, dims=dims,
        )
        self._factor = factor
        # The adjoint is minted with the retraction from the same induced
        # data; the pair refer to each other, so ``R.H.H is R``.
        self._pullback = AxisPullbackOperator(self)

    @classmethod
    def of(cls, space: "SpaceArms", axis_label: str) -> "AxisRetractionOperator":
        r"""The retraction over ``axis_label`` of ``space``, minted once per
        (space, label) together with its section and pullback (:func:`_lift`)."""
        return _lift(space, axis_label).retraction

    @cached_property
    def _unit(self) -> np.ndarray:
        r"""The constant function's coordinates in the slot's own chart, flat, read from the factor when the section or the pullback first needs
        them (:meth:`~orpheus.numerics.factor.Factor.embedded_constant`, which forwards to :meth:`~orpheus.numerics.factor.Factor.unit_in`; the retraction never reads it).

        In a DENSITY slot over a unit written in the INTEGRATED chart they are :math:`G_D^{-1}u` (:math:`G_D` the density-chart form, the frame head's Gram),
        the inverse of the unit's own map :math:`u = G_D\,u_D`: unique where the slot's subquotient has no kernel, built there. Where the slot is a quotient
        by a kernel of a singular form (a direction of the form's kernel lies in the slot's space) the value is a coset, and the representative is not ruled: the first read
        refuses. A slot whose space meets the form's kernel in 0 has an invertible form on it and is built, a quotient by a named coordinate included. The array is read-only.

        Raises
        ------
        ValueError
            In a DENSITY slot over an INTEGRATED unit, where a direction of the axis's form kernel lies in the slot's space (the slot quotients by it).
        """
        factor = self._factor
        if factor.chart is VarianceChart.DENSITY and factor.axis.unit_chart is VarianceChart.INTEGRATED and not isinstance(factor.axis.form, NoForm):
            kernel_in_slot = intersect(factor.sk.S, factor.axis.form.kernel)  # the form's own kernel directions that lie in the slot's S (constructibility puts them in K)
            if kernel_in_slot.dim > 0:
                # SCOPE-BOUNDARY[guard]
                # machinery: the ruling on the representative of the density-chart constant modulo the kernel of a singular form (the code returns the minimum-norm one)
                # ruling: issue #774, the comment titled "Design record: D5 and its amendments" (the declared edge of the section and the pullback)
                # revisit: the user's ruling on the representative, or the first consumer of a section or pullback on such a slot
                raise ValueError(
                    f"axis_marginal: the unit of axis {factor.axis.label!r} is written in the integrated chart and the slot is in the density chart, and the "
                    f"form is singular with {kernel_in_slot.dim} direction(s) of its kernel in the slot's space (the slot quotients by them), so the "
                    f"constant function's density coordinates are a coset and its representative is not ruled; the section and the pullback refuse at their first "
                    f"read of the embedded constant (the retraction is built)"
                )
        return _frozen(factor.embedded_constant().ravel())

    @cached_property
    def covector(self) -> np.ndarray:
        r"""The covector of integration of the slot, flat over the axis (:meth:`~orpheus.numerics.factor.Factor.integration_covector`; :math:`m = G_k u` in a slot
        of the unit's chart). Read-only: the retraction is shared by every holder of the space's memo."""
        return _frozen(self._factor.integration_covector().ravel())

    def adjoint(self) -> "AxisPullbackOperator":
        r"""The Hilbert adjoint :math:`R^\dagger = \pi^*`, the pullback."""
        return self._pullback

    @property
    def domain(self) -> "TensorSpace":
        r"""The full space, the product carrying the integrated axis."""
        return self._full_space

    @property
    def codomain(self) -> "TensorSpace":
        r"""The marginal space: the remaining axes, measures and forms intact."""
        return self._marginal_space

    def apply(self, x: "np.ndarray | Member") -> np.ndarray:
        return self._contract(self._full_space.leading_coordinates_of(x), self.covector)

    def apply_transpose(self, x: "np.ndarray | Member") -> np.ndarray:
        r"""The scatter :math:`m \otimes \phi`, the Euclidean transpose."""
        return self._scatter(
            self._marginal_space.leading_coordinates_of(x), self.covector,
        )


class AxisSectionOperator(_AxisMarginalBase):  # concept: natural | role: arm | kind: morphism.operator
    r"""The section of the axis retraction,
    :math:`E = (u_s / \langle m, u_s\rangle) \otimes \mathrm{id}`:
    :math:`(E\phi)(n, \cdot) = (u_s)_n\, \phi(\cdot) / \langle m, u_s\rangle`, with :math:`u_s` the constant function's coordinates in the slot's chart.

    **Canonical name.** :math:`E` is DEFINED by :math:`R \circ E =
    \mathrm{id}`, the right inverse of the retraction (split monomorphism;
    Mac Lane CWM §I.5); it is the Moore–Penrose right inverse
    :math:`R^\dagger (R R^\dagger)^{-1}`. "Embedding" was rejected as
    non-canonical (ratified 2026-08-24): the pullback is an embedding too,
    so that name cannot discriminate the two arrows. The composite
    :math:`P = E \circ R` is the conditional expectation onto the functions
    constant along the axis.

    **The divisor is the mass** :math:`\langle m, u_s\rangle` of the axis's
    measure, summed correctly rounded (``math.fsum``, ruling 38): a named
    quantity, platform-free where the summands are exact reads (a nodal slot), and the correctly rounded sum of the summands as computed where they come through
    :math:`G^{-1}` (a re-charted frame head: about 2 ulp off :math:`\Sigma w` on ``lebedev7``), where the retired spelling (the
    1×1 Gram entry of a throw-away indicator frame) was the least accurate
    of the candidates (`[M]` up to 39 ULP off the correctly rounded sum, on
    ``lebedev29``).

    On the angular axis this is the isotropic-source projection
    :math:`Q / \Sigma w` broadcast across the ordinates (``u_s = 1``; divide,
    then scatter, the shipped kernel's float operations). It is NOT the
    adjoint of :class:`AxisRetractionOperator`: that is the pullback, which
    does not divide.

    An axis of zero mass has no section: the read of :attr:`mass` refuses (so neither :meth:`apply` nor :meth:`of` divides by it), while the
    retraction over the same axis stays legal.
    """

    def __init__(
        self,
        *,
        full_space: "TensorSpace",
        marginal_space: "TensorSpace",
        axis_shape: tuple[int, ...],
        dims: tuple[int, ...],
        retraction: AxisRetractionOperator,
    ) -> None:
        super().__init__(
            full_space=full_space, marginal_space=marginal_space,
            axis_shape=axis_shape, dims=dims,
        )
        self._retraction = retraction

    @property
    def _unit(self) -> np.ndarray:
        return self._retraction._unit

    @classmethod
    def of(cls, space: "SpaceArms", axis_label: str) -> "AxisSectionOperator":
        r"""The section over ``axis_label`` of ``space``, minted once per
        (space, label) with the retraction (:func:`_lift`).

        Raises
        ------
        ValueError
            If the slot's mass is zero (a signed measure summing to zero, the constant inside its ``K``, the constant absent from ``S`` on a head orthogonal to the constants, or the zero
            space; read against the axis's scale): the section divides by it, so none exists (the refusal is
            :attr:`mass`'s, read here).
        ValueError
            If the slot is a DENSITY slot of a head written in the INTEGRATED
            chart whose form is singular and which quotients by a kernel: the
            constant's density coordinates are then a coset and its
            representative is not ruled (the refusal is that of
            :attr:`AxisRetractionOperator._unit`, read through the mass; the
            pullback's ``apply`` reads the same constant and refuses alike).
        """
        section = _lift(space, axis_label).section
        section.mass  # the first read of the mass: it refuses a zero mass and an unruled embedded constant
        return section

    @cached_property
    def mass(self) -> float:
        r"""The mass :math:`\langle m, u_s\rangle` of the axis's measure, summed
        correctly rounded (``math.fsum``): :math:`\Sigma w` on a nodal axis,
        :math:`4\pi` on a sphere-rule head, not the sum of a modal head's
        weights (those are its metric, :math:`4\pi/(2\ell+1)` on a continuum
        harmonic head).

        Raises
        ------
        ValueError
            If the mass is ZERO, which it is mathematically in three cases: a signed measure (or a modal head whose span is orthogonal to the constants) whose terms cancel;
            the constant inside ``K`` (the embedded constant is then the zero element of ``S/K``), the zero space ``K = S`` being the extreme of this; and a head whose integrated unit is a multiple of ``e_0``
            (an orthogonal head) whose slot lacks the constant's mode. The last is not a general criterion: the section exists exactly when the mass is nonzero, and on a dense head a slot that lacks the constant can have one
            (equispaced 8 nodes, degree 3, ``S`` = the P2 mode alone: mass 0.1935).
            "Zero" is read against the scale of the AXIS (:meth:`~orpheus.numerics.factor.Factor.constant_scale`, the terms of the mass of the whole axis), not of the slot's own terms:
            the slot's terms shrink with the constant, so a floor taken from them shrinks with the round-off and never fires. A mass below ``64 eps`` times that scale is round-off.
            The section divides by the mass, so the refusal is here, where the mass is read, and the section's ``apply`` and ``of`` read it before they divide: the 1e-31 of a
            quotiented-away constant is never a divisor.
        ValueError
            The refusal of the embedded constant, as :meth:`AxisSectionOperator.of` lists it (the mass pairs the covector with that constant).

        The value is cached on the instance; a test double may assign ``mass`` on an instance, which shadows the descriptor (the floor is the read's).
        """
        factor = self._retraction._factor
        covector, unit = self._retraction.covector, self._unit
        mass = math.fsum(covector * unit)
        if abs(mass) <= 64.0 * np.finfo(float).eps * factor.constant_scale():
            if factor.sk.dim == 0:
                cause = "the slot's quotient S/K is the zero space (K is all of S), which holds no constant"
            elif factor.sk.is_whole:
                cause = "a signed measure (or a modal head orthogonal to the constants) whose terms cancel"
            else:
                cause = (
                    "a signed measure whose terms cancel, or the integration covector vanishing on the slot's embedded constant "
                    "(the measured instance is the constant lying inside K, whose class in S/K is then zero)"
                )
            raise ValueError(
                f"axis_marginal: the section over axis {factor.axis.label!r} of {self._full_space!r} has "
                f"zero total weight (the mass <m, u_s> is 0 against the axis's scale {factor.constant_scale():.3g}; cause: {cause}) "
                f"— the section divides by the mass, so none exists. The "
                f"retraction over this axis is still legal."
            )
        return mass

    @property
    def domain(self) -> "TensorSpace":
        r"""The marginal space the section lifts FROM."""
        return self._marginal_space

    @property
    def codomain(self) -> "TensorSpace":
        r"""The full space the section lifts INTO."""
        return self._full_space

    def apply(self, x: "np.ndarray | Member") -> np.ndarray:
        coordinates = self._marginal_space.leading_coordinates_of(x)
        # Divide THEN scatter: on a nodal axis (u = 1) these are the shipped
        # isotropic-source kernel's float operations, so the equivalence
        # gate pins np.array_equal.
        return self._scatter(coordinates / self.mass, self._unit)

    def apply_transpose(self, x: "np.ndarray | Member") -> np.ndarray:
        r"""The pairing with :math:`u` over the mass, the Euclidean transpose."""
        coordinates = self._full_space.leading_coordinates_of(x)
        return self._contract(coordinates, self._unit) / self.mass


class AxisPullbackOperator(_AxisMarginalBase):  # concept: natural | role: arm | kind: morphism.operator
    r"""The pullback :math:`\pi^* = u_s \otimes \mathrm{id}` along the
    projection that forgets one axis: :math:`(\pi^*\phi)(n, \cdot) = (u_s)_n\,
    \phi(\cdot)`, the constant function along the axis (its coordinates :math:`u_s` in the slot's chart) times :math:`\phi`.
    The Hilbert adjoint of :class:`AxisRetractionOperator`.

    **Why it is the adjoint.** For :math:`R\psi = \sum_n m_n \psi_n` with
    :math:`m = G_k u_s` (the slot's form carries the constant of one chart to the other), on a full space whose metric is the product
    :math:`G = G_k \otimes G_{\rm rest}`,

    .. math::

       \langle R\psi, \phi\rangle_{\rm rest}
       = \sum_{n,n'} (G_k)_{n n'} (u_s)_{n'} \langle \psi_n, \phi\rangle_{\rm rest}
       = \langle \psi, u_s \otimes \phi\rangle_G,

    so :math:`R^\dagger = \pi^*`, with no metric in it. Every axis-built
    space carries the product metric, so the closed form is the adjoint of
    every retraction :func:`_lift` can mint, and ``.H`` carries no guard.

    **The detector lift.** On the angular axis (:math:`u = 1`) this is how a
    detector response :math:`\Sigma_d(\vec r, g)` enters phase space: the
    functional :math:`\psi \mapsto \langle \Sigma_d, R\psi\rangle` has the
    Riesz representative :math:`R^\dagger \Sigma_d = \pi^*\Sigma_d`, with no
    division by the mass. A source rate enters through the section
    :class:`AxisSectionOperator` instead. The two lifts differ by
    :math:`R \circ R^\dagger = \langle m, u_s\rangle`: :math:`4\pi` for a rule
    on the whole sphere, 2 for a 1-D rule.

    Minted only by the retraction it is the adjoint of; the two refer to
    each other, so ``R.H.H is R``.
    """

    def __init__(self, retraction: AxisRetractionOperator) -> None:
        if hasattr(retraction, "_pullback"):
            raise TypeError(
                "AxisPullbackOperator is minted by its retraction, once; read "
                "it as retraction.H (a second pullback would break R.H.H is R)"
            )
        super().__init__(
            full_space=retraction.domain,
            marginal_space=retraction.codomain,
            axis_shape=retraction._axis_shape,
            dims=retraction._dims,
        )
        self._retraction = retraction

    @property
    def _unit(self) -> np.ndarray:
        return self._retraction._unit

    @property
    def domain(self) -> "TensorSpace":
        r"""The marginal space the pullback lifts FROM."""
        return self._marginal_space

    @property
    def codomain(self) -> "TensorSpace":
        r"""The full space the pullback lifts INTO."""
        return self._full_space

    def apply(self, x: "np.ndarray | Member") -> np.ndarray:
        return self._scatter(self._marginal_space.leading_coordinates_of(x), self._unit)

    def apply_transpose(self, x: "np.ndarray | Member") -> np.ndarray:
        r"""The pairing with :math:`u`, the Euclidean transpose."""
        return self._contract(self._full_space.leading_coordinates_of(x), self._unit)

    def adjoint(self) -> AxisRetractionOperator:
        r"""The involution as an object identity: ``R.H.H is R``."""
        return self._retraction


class _AxisMarginal(NamedTuple):  # concept: natural | role: part | kind: morphism
    """One axis's marginal arrows (the section's mass is read when it is asked, and the read refuses a zero mass)."""

    retraction: AxisRetractionOperator
    section: AxisSectionOperator


def _lift(space: "SpaceArms", axis_label: str) -> _AxisMarginal:
    r"""The marginal over ``axis_label``, minted once per (space, label).

    The one mint of the three arrows (the stage-2 discipline: what the
    operators retain is induced data copied out of the axis and the space,
    and nothing holds the generator). Memoised in the space's private slot
    ``"_axis_marginal"``, so the retraction, the section and the pullback
    share ONE marginal-space instance (``R.codomain is E.domain``) and a
    carrier that caches its spaces gets warm operators.
    """
    return cached_on(space, "_axis_marginal", axis_label, lambda: _mint(space, axis_label))


def _mint(space: "SpaceArms", axis_label: str) -> _AxisMarginal:
    r"""The one mint of the three arrows over ``axis_label`` of a tensor space; a direct sum is refused here, before any axis verb is asked of it.

    SCOPE-BOUNDARY[guard] the refusal of a direct sum at an operator end typed by its space
    machinery: operator ends typed by their space, so that an operator's domain says which sum it takes (W2 of the chart, operators on true ends)
    ruling: [ON05-3] and [ON05-19] of the amendment record in .claude/plans/ontology_w1_spec.md; N07 R2 (2026-12-05)
    revisit: W2
    """
    from orpheus.numerics.direct_sum import DirectSumSpace  # local: direct_sum.py builds on space.py, which builds on this module's operators

    if isinstance(space, DirectSumSpace):
        raise TypeError(
            f"axis marginal over {axis_label!r}: {space!r} is a direct sum with no named factors of its own; "
            f"ask a summand, summand(label), as in space.summand({space.summand_labels[0]!r}), one of {list(space.summand_labels)}"
        )
    # Axis-built, exactly one label hit: the space's by-label resolver, the
    # one home of that refusal vocabulary.
    k = space._axis_index(axis_label)
    axes = space.axes
    axis = axes[k]
    if isinstance(axis, EnergyAxis):
        raise TypeError(
            f"axis marginal: axis {axis_label!r} is a typed EnergyAxis, which "
            f"PERSISTS at its one-cell member (collapse doctrine clause 2 — "
            f"the one-group limit keeps its edges and spectrum, because "
            f"⟨σ̄,φ⟩ consumes the partition). The energy collapse is "
            f"condensation: use EnergyGrid.overlap_to / the Petrov-Galerkin "
            f"condensation frame, not a drop-form marginal."
        )
    match axis.origin:
        case FromBasis(basis) if isinstance(basis.layout, CellLayout):
            raise TypeError(
                f"axis marginal: axis {axis_label!r} of {space!r} is a "
                f"partition's raw coefficient head, which is MEASURE-FREE: its "
                f"cells carry volume only against the fine measure a frame binds "
                f"(a spherical shell is 4πr²Δr, a coarse group counts its fine "
                f"groups). Integrate the frame's dressed head "
                f"(frame_faces.basis_space(frame)), whose unit is the cell masses."
            )
        case _:
            pass
    if len(axes) == 1:
        raise ValueError(
            f"axis marginal: {space!r} has only the {axis_label!r} axis — its "
            f"marginal would be a bare scalar, which is not a FunctionSpace. "
            f"Contract with the space's inner product instead."
        )

    # The ndarray dims this axis occupies: axes map to dims by cumulative
    # rank (an axis's shape may span several dims).
    start = sum(len(ax.shape) for ax in axes[:k])
    dims = tuple(range(start, start + len(axis.shape)))
    # The marginal keeps the remaining axes' measures and forms, so the full
    # metric is exactly G_k ⊗ (the marginal's metric).
    marginal_space = space.without_axis(axis_label)

    # The retraction holds the factor and reads from it, when first needed, the covector of integration (the constant function's coordinates
    # in the chart opposite to the slot's) and, for the section and the pullback, the constant in the slot's own chart (Factor.embedded_constant, Factor.integration_covector).
    retraction = AxisRetractionOperator(
        full_space=space, marginal_space=marginal_space,
        axis_shape=axis.shape, dims=dims,
        factor=space.factors[k],
    )
    section = AxisSectionOperator(
        full_space=space, marginal_space=marginal_space,
        axis_shape=axis.shape, dims=dims,
        retraction=retraction,
    )
    return _AxisMarginal(retraction, section)
