r"""Canonical directional :class:`Quadrature` for SN transport.

ONE class — :class:`Quadrature` — which IS a :class:`DiscreteMeasure`
(the mathematical primitive; a quadrature is a discrete measure on a
direction set) and adds the SN-side derived data used by the sweep, the
BC realisers, and the harmonic-moment field:

* **Ordinate permutations** — :meth:`Quadrature.ordinate_permutation`
  answers "which permutation does a rigid motion induce on this rule's
  weighted ordinates?", certified (every image matches a node, the
  match is a bijection, the matched weights are equal) or ``None``.
  The boundary realizer, the specular certifications, and the
  curvilinear pole seed all read this one source; consumers that pay
  it per iteration hoist the derived ``.indices`` to construction
  (e.g. ``_OneDimScanWalk._ensure_pole_mirror``). Until G6.3 §7d a
  precomputed per-axis mirror table (``reflection_partners`` /
  ``reflection_index``) carried the same answers for the three
  axis-mirrors only; the general method retired it.
* **Octant partition** — disjoint sign-of-direction decomposition
  of the sphere cubature. Cached lazily via the underlying
  :meth:`DiscreteMeasure.partition_by`.
* **Spherical-harmonics evaluation** — the :math:`(N, L+1, 2L+1)`
  table of real spherical harmonics evaluated at the ordinates. The
  P_N Galerkin reconstruction and the harmonic-moment field consume
  this.
* **Level structure** — for cylindrical SN, the per-level
  :math:`(\mu_p, \mathrm{indices})` metadata returned alongside the
  measure by :func:`level_symmetric_sn` / :func:`product_mu_phi`.

The four families of SN quadrature (GL1D / Lebedev / Level-Symmetric
/ Product) become **classmethod factories** on a single
:class:`Quadrature` class — there is no per-family Python subclass
(R-1 Phase A detour-C: full retirement of the SN-side adapter
hierarchy). Construction sites change from
``GaussLegendre1D.create(8)`` to ``Quadrature.gauss_legendre(8)`` and
similar.

Why a single class instead of free functions
--------------------------------------------

The :class:`DiscreteMeasure` primitive is enough mathematically; the
class only adds:

1. The *SN-side derived-data surface* (``ordinate_permutation``,
   octants) over the one underlying measure.
2. A *bundling* for the cylindrical-level side-channel
   (:class:`LevelStructure`) that one of two quadrature families
   carries.
3. Convenience methods (``axis_cosines``) that take an axis index
   and return the right slice of derived data.

The angular frame of a quadrature is not one of them: a frame is the join
of a basis and a measure, downstream of the quadrature, so it is built by
:func:`orpheus.numerics.frame_faces.angular_frame`.

These are all session-time concerns rather than primitive-time math.
Keeping them on a thin class is structurally honest: one cache, one
bundle, one access surface.

Legacy denormalised views
-------------------------

The :class:`Quadrature` class keeps ``mu_x`` / ``mu_y`` / ``mu_z`` /
``weights`` / ``n_ordinates`` as ``@property`` views over the underlying
``measure`` and ``measure.nodes`` columns. These names are SN slab
convention; for cylindrical SN they are mis-leading (LS column 0 is
the *radial* cosine :math:`\eta`, NOT a Cartesian X-projection).
They survive only because the legacy consumer call sites (~150 reads
across orpheus/+tests/) use these names.

⛔ This paragraph used to close *"Migration to :meth:`axis_cosines` is a
follow-up"*, and phase 0.2 (2026-09-01) made that the wrong target for two of
the three. ``mu_x`` is axis 0 and is never suppressed, so it is a view over
:meth:`Quadrature.axis_cosines`. ``mu_y`` / ``mu_z`` are read for the FLUX
question — `[M]` the full-suite census attributes 31 reads of ``mu_z`` to
:math:`\Omega\cdot\hat n_f` alone — so they are views over
:meth:`Quadrature.mean_axis_cosine`, and migrating them to ``axis_cosines``
would make every 1-D consumer raise. The migration target depends on which
question the call site is asking; that is the whole content of 0.2. The Pattern 7 violation that
made them dangerous (denormalised dataclass *fields* in four
parallel adapter classes) is closed by construction here: there is
exactly ONE producer of the ordinate data, the ``measure``; the
named accessors are derived views with no separate storage.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property
from typing import TYPE_CHECKING

import numpy as np

from orpheus.numerics.measure import DiscreteMeasure, DiscreteMeasurePartition, FormedIndexSet, Points, direction_refusal
from orpheus.numerics.measure import WEIGHT_ATOL
from orpheus.geometry.symmetry import Realization
from orpheus.numerics.tangential import half_range

if TYPE_CHECKING:
    from orpheus.geometry.transformation import Permutation, RigidMotion
    from orpheus.numerics.exactness import ExactnessClaim
    from orpheus.numerics.metric import DiagonalMetric

from .rules_1d import gauss_legendre_on_mu, gauss_legendre_on_polar_orbit
from .rules_circle import STAGGERED, periodic_trapezoid
from .rules_product import product_mu_phi, spherical_product
from .rules_sphere import LevelStructure, lebedev_sphere, level_symmetric_sn

#: Ambient dimension of the direction space. Directions live on
#: :math:`S^2 \subset \mathbb{R}^3`, so an axis index is meaningful for
#: ``0 <= i < 3`` and meaningless outside it — whatever a particular RULE
#: suppresses. This is the bound :meth:`Quadrature.mean_axis_cosine` checks,
#: and it is a different question from the rule's own ``dim``: ``dim <= i < 3``
#: names a real axis this rule has quotiented away (mean zero, a genuine
#: answer), while ``i >= 3`` names no axis at all. Matches the width of the
#: base's ambient space every orbit-space entry lifts into
#: (:meth:`~orpheus.geometry.manifold.SphereQuotient.orbit_barycentres`).
_DIRECTION_AMBIENT_DIM = 3


# ═══════════════════════════════════════════════════════════════════════
# Quadrature — the single directional-quadrature class
# ═══════════════════════════════════════════════════════════════════════


@dataclass(frozen=True, init=False, eq=False)
class Quadrature(DiscreteMeasure):  # concept: quadrature | role: head | kind: measure | welded: quadrature, schedule, orbit, value
    r"""Directional quadrature: a :class:`DiscreteMeasure` on the sphere or polar interval, with the direction vocabulary the SN sweep reads.

    A quadrature IS a measure on directions, :math:`\mu = \sum_i w_i \delta_{\Omega_i}`: it holds none. It adds the vocabulary of directions
    (cosines, octants, ordinate permutations, the level structure its points declare) and no field.

    Construction is via the named classmethod factories:

    * :meth:`gauss_legendre` — slab 1-D polar quadrature
      (Gauss-Legendre on :math:`[-1, 1]`).
    * :meth:`lebedev` — 3-D :math:`O_h`-invariant sphere cubature.
    * :meth:`level_symmetric` — Carlson-Lathrop S_N triangular
      cubature (cylindrical SN compatible).
    * :meth:`product` — Gauss-Legendre :math:`(\mu)`
      :math:`\times` equispaced :math:`(\phi)` (cylindrical SN
      compatible).

    The pair spelling ``Quadrature(index_set=, form=)`` is the measure's own (and ``Quadrature(nodes=, weights=, support=)`` its raw one). The level structure
    is a function of the points (:attr:`Quadrature.levels`, under the fibration the points declare), and the fold a function of the support
    (:attr:`~orpheus.numerics.measure.Points.fold`).
    """

    @classmethod
    def reading_of(cls, measure: "FormedIndexSet", *, label: str, consumer: str) -> "Quadrature":
        r"""The quadrature a stored measure IS, decided by its CONTENT: ``measure`` itself where it is a :class:`Quadrature`, the :class:`Quadrature` on the same index set, form, invariance group and exactness
        where it is a discrete measure whose points lie on a direction set (:attr:`~orpheus.geometry.manifold.Manifold.is_direction_set`), and a refusal otherwise (:func:`~orpheus.numerics.measure.direction_refusal`,
        naming the axis ``label`` and the asker ``consumer``).

        A quadrature adds no field to a measure, so the class of a stored object carries no content and must decide nothing: two equal axes get one answer whichever of the two classes they store.

        The reading is equal to its input (equal, with equal hash, axis digest, levels and claims) where the input carries the claims of the rule, the invariance group and the exactness: measured on 61 of 61 registry rules.
        An input without the claims (a plain measure on the same points and weights, which is an EQUAL AXIS, since the axis identity omits the claims) reads as a quadrature WITHOUT them, equal to the registry rule
        on 6 of 61 only: the readers of this verb (the sweep, the streaming operator) read the nodes, the weights and the levels, never the claims. The name is not ``of``: ``FormedIndexSet.of`` is the constructor
        from an index set and a form, and a classmethod of that name with another signature would break the substitution of a quadrature for its parent.
        """
        if isinstance(measure, cls):
            return measure
        if isinstance(measure, DiscreteMeasure) and measure.support.is_direction_set:
            return cls(index_set=measure.index_set, form=measure.form, invariance_group=measure.invariance_group, exactness=measure.exactness)
        raise direction_refusal(label, measure, consumer)

    @classmethod
    def _on_fibration(cls, measure: DiscreteMeasure, structure: "LevelStructure | None" = None) -> "Quadrature":
        r"""The rule a builder posed: ``measure`` over :class:`Points` that declare the polar invariant of ``structure`` as their fibration (the points of ``measure`` itself where
        ``structure`` is ``None``). The level structure the builder computed is checked against the one the nodes have under that invariant: a level order is derived from the
        nodes, it is not a second input.

        ELEGANCE-DEBT[guard] #804: the two refusals below compare a second implementation of the level structure (the producers') with the derivation, because the producers still compute and return it.
        They retire when the producers declare the fibration and return the measure only, the producers' structure moving to a test as the fuller-view oracle.
        """
        points = measure.index_set
        if structure is not None:
            invariant = structure.polar_invariant
            if points.fibration is not None and invariant is not points.fibration:
                raise ValueError(f"Quadrature: the measure's points fibre over {points.fibration.name}, the level structure over {invariant.name}")
            points = Points(points.given, measure.support, invariant)
            unequal = structure.differences(LevelStructure.derive(points.nodes, invariant))
            if unequal:
                raise ValueError(
                    f"Quadrature: the level structure given is not the one the nodes have under {invariant.name} ({', '.join(unequal)} differ from "
                    f"LevelStructure.derive(nodes, {invariant.name})); a level order is derived from the nodes, it is not a second input"
                )
        return cls(index_set=points, form=measure.form, invariance_group=measure.invariance_group, exactness=measure.exactness)

    @property
    def levels(self) -> "LevelStructure | None":
        r"""The level structure the nodes have under the declared fibration (``None`` where none is declared): DERIVED, never stored; computed once (:attr:`_levels`).

        A property over the cached value, because the quadrature meets the protocol :class:`~orpheus.sn.angular.redistribution.AngularMeasure` through this member and pyright 1.1.410 does not read a
        ``cached_property`` as the property of a protocol.

        The direction vocabulary a quadrature adds to a measure: a function of ``(nodes, fibration)``, read at this rank because
        :class:`~orpheus.numerics.quadrature.rules_sphere.LevelStructure` is.
        """
        return self._levels

    @cached_property
    def _levels(self) -> "LevelStructure | None":
        fibration = self.index_set.fibration
        return None if fibration is None else LevelStructure.derive(self.nodes, fibration)

    # ── identity: CONTENT (consumers campaign step 1, R-cc3, 2026-09-12) ──
    # A quadrature is a generating datum of every SN Problem, so two rules
    # carrying the same nodes, weights, support, invariance group, exactness
    # claim and fibration compare ``==`` and hash equal whatever objects they
    # are (the level structure and the fold are functions of those). ⚠ There
    # is no rule NAME to fall back on — the content IS the identity. The
    # angular frames built on a rule live in the rule's private
    # ``"_frame_faces"`` slot (``frame_faces.angular_frame``), outside the
    # fields and excluded (provenance is not identity — the Axis precedent).
    # Computed once: the points and the form are frozen, so nothing can move
    # the data after construction.
    @cached_property
    def _identity_key(self) -> tuple:
        fibration = self.index_set.fibration
        return (
            self.nodes.shape, np.ascontiguousarray(self.nodes).tobytes(),
            np.ascontiguousarray(self.weights).tobytes(),
            self.support, self.invariance_group, self.exactness,
            None if fibration is None else fibration.name,
        )

    def __eq__(self, other: object) -> bool:
        if type(other) is not type(self):
            return NotImplemented
        return self._identity_key == other._identity_key  # type: ignore[attr-defined]

    def __hash__(self) -> int:
        return hash((type(self), self._identity_key))

    # ────────────────────────────────────────────────────────────
    # Canonical scalar / array accessors
    # ────────────────────────────────────────────────────────────

    @property
    def n_ordinates(self) -> int:
        """Number of ordinates :math:`N`."""
        return self.n_points

    def axis_cosines(self, axis_index: int) -> np.ndarray:
        r"""Direction cosines along axis :math:`i` (dim-agnostic).

        For 1-D slab quadratures (``nodes.shape == (N,)``), only
        :math:`i = 0` is meaningful; any other index is REFUSED (see the
        raise below — until phase 0.2, 2026-09-01, it returned zeros, and
        that zero fallback was the accessor-shaped spelling of ERR-080's
        fabrication). For multi-dim cubatures, returns ``nodes[:, axis_index]``;
        an axis beyond the measure's intrinsic dimensionality is likewise
        refused (the dim-agnostic shape primitive in
        :mod:`orpheus.mesh.axis` interprets "no quadrature data on
        this axis" as "no ordinate is outflowing on it").

        This is the **canonical** per-axis accessor for new
        dim-agnostic code. The legacy :attr:`mu_x` / :attr:`mu_y` /
        :attr:`mu_z` properties are views over
        :meth:`mean_axis_cosine`, not over this method — see there.
        """
        nodes = self.nodes
        dim = 1 if nodes.ndim == 1 else nodes.shape[1]
        if not 0 <= axis_index < dim:
            raise ValueError(
                f"axis_cosines({axis_index}) has no answer: this rule's "
                f"directions live in {dim} component(s). An ordinate of a "
                f"{dim}-D rule is an ORBIT of the suppressed rotations, not a "
                f"point of the sphere, so it has no cosine along a suppressed "
                f"axis — there is no representative to return. If you want "
                f"the ORBIT MEAN (which is 0 on a suppressed axis, and is the "
                f"right answer for a flux or an outflow partition), call "
                f"mean_axis_cosine({axis_index}) instead."
            )
        return nodes if nodes.ndim == 1 else nodes[:, axis_index]

    def mean_axis_cosine(self, axis_index: int) -> np.ndarray:
        r"""The orbit-mean direction cosine :math:`\langle \Omega_i \rangle`.

        The companion to :meth:`axis_cosines`, and the one whose zero is an
        **answer** rather than a fallback. The two are one formula read at two
        levels: an ordinate of a rule that has suppressed some rotations is an
        **orbit**, and this returns the mean of :math:`\Omega_i` over it.

        * When the orbit is a **single point** (``axis_index < dim`` — every
          axis of a sphere cubature), the mean is that point's own cosine, so
          this agrees with :meth:`axis_cosines` exactly.
        * When the orbit is a **circle** (a 1-D polar rule's suppressed
          azimuthal axes), the mean of :math:`\cos\varphi` and
          :math:`\sin\varphi` over :math:`[0, 2\pi)` is :math:`0` — so the
          zero is *derived*, not defaulted.

        ⭐ `[M]` 2026-09-01, against an explicit periodic-trapezoid
        quadrature of the :math:`SO(2)` orbit of each ``gauss_legendre(8)``
        ordinate: the orbit barycentre is :math:`(\mu, 0, 0)` to **1.1e-16**
        in the constant component and **1.7e-17** in the two averaged ones —
        i.e. to the reference's own round-off. ⚠ Do not quote a tighter
        figure: comparing the *forgery* to :math:`(\mu,0,0)` is exact by
        construction (those columns are literal zeros) and measures nothing.
        The claim that carries information is that the **orbit mean** lands
        there, and its precision is the reference quadrature's. That number is worth carrying, because it says exactly
        what ERR-080 is: the tree was not computing garbage, it was computing
        this mean **correctly** and handing it to a basis that needs a POINT.
        And :math:`\lVert(\mu,0,0)\rVert = |\mu| \neq 1` is not a coincidence
        either — the barycentre of a circle of unit vectors is its centre,
        which lies strictly inside the ball, i.e. it is the one point of the
        convex hull guaranteed *not* to be on the orbit (except at
        :math:`\mu = \pm 1`, where the circle degenerates to a point).

        **Use this for a flux question, never for a coordinate one.** Asking
        *"how much flows across a face normal to axis i?"* is asking for
        :math:`\langle \Omega_i \rangle`, and nothing flows along an axis the
        rule has no extent in. Asking *"where on the sphere is ordinate n?"*
        is a coordinate question and belongs to :meth:`axis_cosines`, which
        refuses rather than inventing a representative.
        """
        nodes = self.nodes
        dim = 1 if nodes.ndim == 1 else nodes.shape[1]
        if not 0 <= axis_index < _DIRECTION_AMBIENT_DIM:
            raise ValueError(
                f"mean_axis_cosine({axis_index}): directions live on "
                f"S^2 in R^{_DIRECTION_AMBIENT_DIM}, so there is no axis "
                f"{axis_index} to average over. Note this is NOT the same "
                f"refusal as a suppressed axis: an index in "
                f"[{dim}, {_DIRECTION_AMBIENT_DIM}) names a real axis this "
                f"rule has quotiented away, and its orbit mean is 0."
            )
        if axis_index >= dim:
            return np.zeros(self.n_points)
        return self.axis_cosines(axis_index)

    # ────────────────────────────────────────────────────────────
    # Legacy mu_x / mu_y / mu_z (back-compat @property views)
    # ────────────────────────────────────────────────────────────

    @property
    def mu_x(self) -> np.ndarray:
        r"""Axis-0 direction cosines. Legacy SN slab convention name.

        Equivalent to :meth:`axis_cosines(0)`. For cylindrical SN
        this is :math:`\eta` (the radial cosine), NOT a Cartesian-X
        projection — the column index, not the name, is the actual
        semantic.
        """
        return self.axis_cosines(0)

    @property
    def mu_y(self) -> np.ndarray:
        r"""Axis-1 orbit-mean direction cosine. Legacy SN slab convention name.

        A view over :meth:`mean_axis_cosine`, **not** over
        :meth:`axis_cosines` — `[M]` the full-suite census records this
        accessor being read on 1-D rules, where the coordinate does not exist
        and the flux answer (zero) is what every consumer wants.
        """
        return self.mean_axis_cosine(1)

    @property
    def mu_z(self) -> np.ndarray:
        r"""Axis-2 direction cosines. Legacy SN slab convention name.

        For cylindrical SN this is the axial cosine :math:`\mu` —
        the Cartesian-Z label aligns with the cylindrical convention
        here (axial ≡ z), so the name is not misleading.

        A view over :meth:`mean_axis_cosine`, **not** over
        :meth:`axis_cosines`: the direction cosine along an axis is read
        as a flux question (nothing flows along an axis a rule suppresses).
        """
        return self.mean_axis_cosine(2)

    # ────────────────────────────────────────────────────────────
    # Cylindrical-SN frame aliases (ORPHEUS's own axis naming)
    # ────────────────────────────────────────────────────────────
    #
    # ⛔ This header read "(Bailey 2009 / Hébert convention)" until
    # 2026-08-27.  Both halves were wrong.  "Bailey 2009" named a
    # non-existent Annals of Nuclear Energy record (see
    # ``docs/theory/methods/sn/curvilinear_one_group.rst``
    # §bmc-equation-map); and the ATTRIBUTION of the axis assignment
    # below is false in BOTH sources — [VERIFIED ON SCAN] Hébert
    # (3.152)/(3.157) p. 91 and Bailey-Morel-Chang 2010 Eq. (48) p. 156
    # both assign μ = radial, η = azimuthal, ξ = axial, i.e. the
    # opposite of the names used here.  ORPHEUS may name its own axes
    # freely; what it may not do is credit the naming to sources that
    # use the other one.  ⚠ The axis table below is DELIBERATELY LEFT
    # UNCHANGED — whether any arithmetic depends on the assignment has
    # not been audited, and that audit is filed separately.
    #
    # In cylindrical SN, the natural direction-cosine names are
    # (η, ξ, μ) — radial, azimuthal, axial. These are the SAME
    # three columns of the underlying ``measure.nodes`` as
    # (mu_x, mu_y, mu_z), but the cylindrical-frame names are
    # honest about what they represent:
    #
    #   η = Ω · r̂  (radial cosine)       = nodes[:, 0]
    #   ξ = Ω · φ̂  (azimuthal cosine)    = nodes[:, 1]
    #   μ = Ω · ẑ   (axial cosine)        = nodes[:, 2]  ← same as mu_z
    #
    # The ``mu_x`` name is **misleading in cylindrical context** —
    # column 0 is the radial cosine, NOT a Cartesian-X projection.
    # Cylindrical-context call sites should read ``quad.eta`` /
    # ``quad.xi`` so the consumer code is self-documenting about
    # which coordinate frame it is operating in.

    @property
    def eta(self) -> np.ndarray:
        r"""Cylindrical-frame radial cosine :math:`\eta = \Omega \cdot \hat{r}`.

        Same data as :attr:`mu_x` (column 0 of ``measure.nodes``);
        the cylindrical-frame name is honest about the geometric
        meaning. Use this in cylindrical-SN call sites where the
        slab name ``mu_x`` would mislead a reader into thinking
        the column is a Cartesian-X projection.
        """
        return self.axis_cosines(0)

    @property
    def xi(self) -> np.ndarray:
        r"""Cylindrical-frame azimuthal cosine :math:`\xi = \Omega \cdot \hat{\varphi}`.

        Same data as :attr:`mu_y` (column 1 of ``measure.nodes``);
        the cylindrical-frame name is honest about the geometric
        meaning.
        """
        return self.axis_cosines(1)

    # ────────────────────────────────────────────────────────────
    # Ordinate permutations
    # ────────────────────────────────────────────────────────────

    def ordinate_permutation(
        self, motion: "RigidMotion"
    ) -> "Permutation | None":
        r"""The permutation ``motion`` induces on this rule's weighted
        ordinates, or ``None`` if the motion does not carry them onto
        themselves.

        **The single source for "which ordinate permutation does a rigid
        motion induce?"** (G6.3 step 7). Before this method the tree had two
        paths to that answer — a certified axis-mirror table
        (``reflection_index``, precomputed at construction and retired at
        §7d.3) and nothing at all for any other motion — so a translation
        deck element realized through a hand-argued identity and a sector
        rotation had no path. This method is the general question, asked
        with exactly the discipline the table carried:

        * the same reading of the nodes — ON the rule's orbit space
          (#429 tracker 2.2b, 2026-09-02): a polar marginal's :math:`\mu`
          is carried to the base through the entry's lift and acted on
          through the entry's
          :meth:`~orpheus.geometry.manifold.GSpace.action`, a
          fold's REPRESENTATIVES likewise (so :math:`\sigma_y` on a
          :math:`\sigma_y`-folded rule is the IDENTITY permutation of the
          stored ordinates — it acts trivially on the orbit space — where
          the ambient reading found no permutation and a reflecting face
          on a folded rule was refused), a bare sphere rule as itself; a
          lower-dimensional motion is lifted through
          :meth:`~orpheus.geometry.transformation.RigidMotion.embedded_in`;
        * the same two tolerance windows (node window
          :data:`~orpheus.numerics.measure._NODE_WINDOW_FACTOR` times the
          weight window, the measure-level claim recorded on
          :meth:`~orpheus.numerics.measure.DiscreteMeasure.relabelling_to`);
        * the same three certifications, delivered by
          :meth:`~orpheus.numerics.measure.DiscreteMeasure.permutation_under` (the
          single-motion face of the closure ``is_invariant_under`` and
          ``certificate_under`` read, so the three cannot disagree):
          every image matches a node (no bare ``argmin`` — ERR-074), the
          match is a **bijection** (ERR-073), and the matched nodes carry
          equal weights (a deck transformation is measure-preserving —
          ERR-042's third check).

        Returning the :class:`~orpheus.geometry.transformation.Permutation`
        rather than a ``bool`` or a bare index array is the L-013 lesson:
        the returned object PROVES its own bijectivity at construction, and
        every downstream reading (the boundary trace arrow, orbit structure,
        fixed points) is a reading of :math:`\pi`. ``None`` is the honest
        "this motion is not a symmetry of this rule" — callers own the
        domain-specific refusal message.

        Convention (pinned by the core's homomorphism law):
        :math:`g(\Omega_i) = \Omega_{\pi(i)}` — ``pi.indices[i]`` is the
        index of ordinate :math:`i`'s IMAGE.

        The match runs through
        :attr:`~orpheus.geometry.transformation.RigidMotion.linear_part`,
        because ordinates are DIRECTIONS: the translation does not act on
        them (a wrap's ordinate permutation is the identity — `[M]` feeding
        the affine element instead translates the nodes off the sphere and
        answers ``None``, a false "not a symmetry").
        """
        motion3 = (
            motion if motion.dimension == 3 else motion.embedded_in(3)
        )
        return self.permutation_under(motion3.linear_part)

    # ────────────────────────────────────────────────────────────
    # The fold — quotient by a symmetry subgroup (Q5.6)
    # ────────────────────────────────────────────────────────────

    def quotient(
        self, group: "Realization", *, atol: float = WEIGHT_ATOL
    ) -> "Quadrature":
        r"""The quotient quadrature :math:`\mu / G` — **THE FOLD**, lifted
        to the :class:`Quadrature` tier.

        Delegates both halves to the landed primitives and adds nothing:

        * the **measure** folds by orbit-stabilizer
          (:meth:`~orpheus.numerics.measure.DiscreteMeasure.quotient` —
          total mass preserved exactly, weights *derived* as
          :math:`W = w \cdot |G| / |\mathrm{Stab}|`, the exactness claim
          dropped, the symmetry consumed);
        * the **level structure** DESCENDS by selection
          (:meth:`~orpheus.numerics.quadrature.rules_sphere.LevelStructure.quotient`
          — charts bit-copied, each level's order the parent's η-order
          RESTRICTED to the surviving representatives, fiberwise
          certified by per-level mass).

        Every refusal arm lives on those primitives (a non-invariant
        measure, a continuous group, a 1-D measure without the 3-D
        realization, a level-merging fold, a foreign measure); this
        lift owns none.  A rule without a level structure (Lebedev)
        folds its measure alone and keeps no level structure.

        For the cylindrical σ_y-fold with the DERIVED staggered offset,
        use :meth:`folded_product` — it co-selects the offset the free
        fold requires (T25) so the incoherent NODE_ALIGNED-plus-fold
        combination is not spellable.
        """
        folded_measure = DiscreteMeasure.quotient(self, group, atol=atol)
        levels = self.levels
        if levels is not None:
            # The CERTIFICATE of the fold, kept as a check on the pair (this rule's derived levels, the folded rule): a level-merging fold is
            # refused. The structure it descends is not used: the folded rule's levels are derived from its own points and the same fibration.
            levels.quotient(parent=self, onto=folded_measure)
        return Quadrature(
            index_set=Points(folded_measure.index_set.given, folded_measure.support, self.index_set.fibration),
            form=folded_measure.form,
            invariance_group=folded_measure.invariance_group,
            exactness=folded_measure.exactness,
        )

    # ────────────────────────────────────────────────────────────
    # Octants (cached partition by sign-of-direction)
    # ────────────────────────────────────────────────────────────

    @cached_property
    def octants(self) -> tuple[DiscreteMeasurePartition, ...]:
        r"""Disjoint partition of this quadrature by sign-of-direction.

        Realises the direct-sum decomposition

        .. math::

            \mu_{S^2} \;=\; \bigoplus_{\sigma} \mu_\sigma,
            \qquad \sigma = (\mathrm{sign}\,\mu_x,
                              \mathrm{sign}\,\mu_y,
                              \mathrm{sign}\,\mu_z)

        The sign of component :math:`i` is the half-range sign of axis
        :math:`i` (:meth:`~orpheus.numerics.tangential.HalfRange.sign`): a
        pure-axis ordinate, whose cosine is exactly ``0.0``, carries a ``0``
        component in its octant label and forms its own partition entry.
        Cached lazily — partitioning is mesh-time work, paid once.
        """
        signs = [half_range(self, i).sign() for i in range(self.dim)]
        labels = signs[0] if self.dim == 1 else np.stack(signs, axis=1)
        return self.partition_by_labels(labels)

    # ────────────────────────────────────────────────────────────
    # Level-structure passthroughs (cylindrical SN)
    # ────────────────────────────────────────────────────────────

    @property
    def n_levels(self) -> int:
        r"""Number of polar levels (cylindrical SN side-channel).

        ``1`` for slab quadratures (the GL :math:`\mu` axis is the
        only "level"). For cylindrical-compatible cubatures
        (level-symmetric, product) returns
        :attr:`LevelStructure.n_levels`.
        """
        levels = self.levels
        if levels is None:
            return 1
        return levels.n_levels

    @property
    def level_indices(self) -> list[np.ndarray]:
        r"""Per-level ordinate-index lists (cylindrical SN side-channel).

        ``[arange(N)]`` for slab quadratures (single "level"). For
        cylindrical-compatible cubatures returns
        :attr:`LevelStructure.level_indices`.
        """
        levels = self.levels
        if levels is None:
            return [np.arange(self.n_points)]
        return levels.level_indices

    @property
    def level_mu(self) -> np.ndarray:
        r"""Per-level polar cosines (cylindrical SN side-channel).

        ``np.array([0.0])`` for slab quadratures. For
        cylindrical-compatible cubatures returns
        :attr:`LevelStructure.level_mu`.
        """
        levels = self.levels
        if levels is None:
            return np.array([0.0])
        return levels.level_mu

    # ────────────────────────────────────────────────────────────
    # Classmethod factories
    # ────────────────────────────────────────────────────────────

    @classmethod
    def gauss_legendre(cls, n_ordinates: int = 16) -> "Quadrature":
        r""":math:`N`-point Gauss-Legendre quadrature on the polar
        marginal :math:`S^2/O(2)_x \cong [-1, 1]`.

        Slab transport polar quadrature: :math:`\mu = \hat\Omega \cdot
        \hat e_x`, the cosine against the slab's streaming axis. ``n_ordinates``
        must be even for SN (half-range integration over each
        hemisphere).

        The measure DECLARES its orbit space (tracker 2.4, 2026-09-01):
        its support is ``SPHERE.quotient(Realization.o2("x"))`` — the
        stabiliser of the axis, since #432 — and its sampled axis carries
        that support as content (ruling 71), so it cannot be mistaken for a
        spatial rule on the same interval — see
        :func:`~orpheus.numerics.quadrature.rules_1d.gauss_legendre_on_polar_orbit`.

        The x-mirror pairs ordinate :math:`i` with :math:`N - 1 - i`
        by GL-node symmetry; the y- and z-mirrors fix every ordinate
        (1-D nodes embed as :math:`(\mu, 0, 0)`). Both facts are
        DERIVED by :meth:`ordinate_permutation`, not stored.
        """
        return cls._on_fibration(gauss_legendre_on_polar_orbit(n_ordinates, axis="x"))

    @classmethod
    def lebedev(cls, order: int = 17) -> "Quadrature":
        r"""Lebedev :math:`O_h`-invariant cubature on the sphere
        :math:`S^2`.

        ``order`` is the polynomial-exactness order. Common values
        are 5, 7, 11, 17, 21, ... — see
        :func:`orpheus.numerics.quadrature.lebedev_sphere` for the
        full list of supported orders.

        Weights sum to :math:`4\pi`.
        """
        return cls._on_fibration(lebedev_sphere(order))

    @classmethod
    def level_symmetric(cls, sn_order: int = 4) -> "Quadrature":
        r"""Carlson-Lathrop level-symmetric :math:`S_N` cubature.

        ``sn_order`` (even :math:`\ge 2`) is the standard SN order;
        for :math:`S_N` the cubature has :math:`N (N + 2)`
        ordinates. Supported: :math:`S_2` through :math:`S_{18}` —
        the family **refuses above** :math:`S_{18}` (the per-orbit
        weight solve goes negative on the moment-matched nodes from
        :math:`S_{20}`, and :math:`S_{22}` is intrinsically dead for
        the whole even-moment family; #327/#337, and see
        :func:`~orpheus.numerics.quadrature.rules_sphere.level_symmetric_sn`).

        Provides the per-level :math:`(\mu_p, \mathrm{indices})`
        side-channel required by the cylindrical SN sweep.
        :math:`O_h`-invariant; weights sum to :math:`4\pi`.
        """
        measure, structure = level_symmetric_sn(sn_order)
        return cls._on_fibration(measure, structure)

    @classmethod
    def product(cls, n_mu: int = 8, n_phi: int = 8) -> "Quadrature":
        r"""Product quadrature: Gauss-Legendre on :math:`\mu` and
        equispaced on :math:`\phi`.

        The polar angle :math:`\theta` is discretised via GL on
        :math:`\mu = \cos\theta \in [-1, 1]`; the azimuthal angle
        :math:`\phi` is discretised uniformly on :math:`[0, 2\pi)`.

        Direction cosines (cylindrical SN convention):

        * :math:`\eta = \mu_x = \sin\theta \cos\phi` — radial cosine
        * :math:`\xi  = \mu_y = \sin\theta \sin\phi` — azimuthal cosine
        * :math:`\mu  = \mu_z = \cos\theta`           — axial cosine

        Weights sum to :math:`4\pi`. Provides the per-level
        side-channel required by the cylindrical SN sweep.
        """
        measure, structure = product_mu_phi(n_mu, n_phi)
        return cls._on_fibration(measure, structure)

    @classmethod
    def folded_product(cls, n_mu: int = 8, n_phi: int = 8) -> "Quadrature":
        r"""The σ_y-QUOTIENT of the staggered product rule — the
        cylindrical fold.

        Builds :math:`\mathrm{GL}(n_\mu) \times
        \mathrm{trapezoid}(n_\varphi,\ \mathrm{STAGGERED})` on
        :math:`S^2` and quotients it by the azimuthal mirror
        :math:`\sigma_y` (:math:`\xi \to -\xi`).  ``n_phi`` counts the
        PARENT circle's nodes; the fold keeps one representative per
        mirror orbit, so the result carries
        :math:`n_\mu \cdot n_\varphi / 2` ordinates on the
        :math:`\xi > 0` half — each level a strictly η-monotone ARC in
        march order (:eq:`folded-level-arc`).

        **This is a QUOTIENT, not a half-range restriction**: each
        orbit's representative carries the WHOLE orbit weight
        (:math:`2w` — the action is free), so total mass stays
        :math:`4\pi` bit-exactly and no consumer carries a
        compensating factor.  ξ-odd functions are *not in the
        quotient's space* — the honest phase space for 1-D
        azimuthally-symmetric transport, where :math:`\psi` is ξ-even
        by geometric theorem.

        **The offset is DERIVED, not chosen** (T25): the fold is free
        — no node fixed by the mirror, :math:`\Sigma = \emptyset` —
        exactly when the azimuthal nodes straddle the mirror planes,
        i.e. the STAGGERED shift at even :math:`n_\varphi`.  That is
        why this factory exists rather than a ``fold=`` flag on
        :meth:`product`: offset-selection and fold-intent must be
        co-selected, or the incoherent NODE_ALIGNED-plus-fold
        combination (a node ON :math:`\Sigma`, an edge-node march
        start, the :math:`\tau = 0` division) becomes spellable.

        Consequences on the M-M closure (all gated): every level
        consumes an independent ψ½ seed
        (:func:`~orpheus.sn.angular.closure.march_start_structure_per_level`
        — carrying), :math:`\tau \in [\tfrac14, \tfrac34]`
        strictly away from the :math:`\{0, 1\}` singularities, and the
        reversal identity :math:`\tau_m + \tau_{M-1-m} = 1` holds to
        0.5--12 ULP (:eq:`morel-montry-folded-arc`).

        ⚠ Both numbers were **re-posed at Q5.6.4** (2026-08-11), when the
        azimuthal cell partition moved from the η-midpoint (chord) to the
        midpoint in ω.  They read :math:`[\tfrac15, \tfrac45]` and
        *bit-exact* on the chord partition — whose reversal symmetry was
        exact precisely because its two end cells were stretched
        symmetrically, cancelling a 17.5 % ω-width defect against itself.

        Raises
        ------
        ValueError
            If ``n_phi`` is odd: the staggered rule at odd
            :math:`n_\varphi` places one node per level ON the mirror
            (:math:`\varphi = \pi \in \Sigma`), so the fold is not
            free and the arc would start on an edge node.
        """
        if n_phi % 2 != 0:
            raise ValueError(
                f"folded_product requires an even n_phi: the staggered "
                f"circle rule at odd n_phi={n_phi} places one node per "
                f"level ON the mirror plane (phi = pi is in Sigma), so "
                f"the sigma_y fold is not free and the folded arc would "
                f"start on an edge node (tau_raw = 0, the division the "
                f"fold exists to remove)."
            )
        measure, structure = spherical_product(
            gauss_legendre_on_mu(n_mu),
            periodic_trapezoid(n_phi, shift=STAGGERED),
        )
        full = cls._on_fibration(measure, structure)
        return full.quotient(Realization.mirror("y"))


__all__ = ["Quadrature"]
