r"""Discrete measures and quadrature composition primitives.

A *quadrature rule* is mathematically a **discrete measure** on a
measurable space :math:`(\mathcal{X}, \Sigma)` — a finite weighted
sum of Dirac atoms,

.. math::
   :label: discrete-measure-definition

   \mu = \sum_{i=1}^{N} w_i \, \delta_{x_i},
   \qquad x_i \in \mathcal{X}, \quad w_i \in \mathbb{R}.

The Lebesgue integral of an integrable test function :math:`f` against
:math:`\mu` is the familiar quadrature sum,

.. math::
   :label: discrete-measure-integrate

   \int_{\mathcal{X}} f \, d\mu \;=\; \sum_{i=1}^{N} w_i \, f(x_i).

This module promotes that view to a first-class primitive. The
project's single quadrature class
(:class:`~orpheus.numerics.quadrature.Quadrature`, reached through its
named factories) composes 1-D rules into 2-D / :math:`S^2` rules
**internally**, hiding the tensor-product structure behind
:meth:`~orpheus.numerics.quadrature.Quadrature.product`. With
:class:`DiscreteMeasure` the four canonical operations are exposed:

- **Tensor product** ``μ * ν``. Product measure on
  :math:`\mathcal{X} \times \mathcal{Y}` — Fubini-Tonelli on discrete
  factors, in place of a product implicit inside a rule constructor.
- **Direct sum** ``μ + ν``. Concatenation on a shared space — used
  when a domain is partitioned into subintervals each carrying its
  own rule.
- **Pushforward** ``μ.pushforward(φ)``. Image measure
  :math:`\varphi_* \mu` under a typed map
  :math:`\varphi : \mathcal{X} \to \mathcal{Y}`
  (a :class:`~orpheus.geometry.manifold.ManifoldMap`, whose codomain
  is where the image lives). The change-of-variables
  identity holds verbatim:
  :math:`\int g \, d(\varphi_* \mu) = \int g \circ \varphi \, d\mu`.
- **Restriction** ``μ.restrict(E)``. Indicator-multiplication
  :math:`\mathbf{1}_E \cdot \mu` — used for half-range SN sweeps and
  for cutting bundles to a region.

The :class:`BundleMeasure` class implements **disintegration**: a
measure on a fibered space :math:`\pi : \mathcal{X} \to \mathcal{B}`
is given by a base measure on :math:`\mathcal{B}` plus, for each base
point, a fiber measure on :math:`\pi^{-1}(b)`. This is the structure
MoC ray quadratures need (parallel ray bundles per polar angle), and
is shipped here so the abstraction is correct from day one — the SN
side of the campaign does not consume :class:`BundleMeasure` directly,
but the MoC migration in Wave 2 does.

References
----------

* Stoer, J. and Bulirsch, R. (2002). *Introduction to Numerical
  Analysis*, 3rd ed. Springer. Chapter 3 (numerical integration);
  Theorem 3.6.20 (Gauss-Legendre exactness for polynomials of
  degree :math:`\le 2N-1`).
* Trefethen, L.N. (2008). "Is Gauss quadrature better than
  Clenshaw-Curtis?" *SIAM Review* **50**, 67-87. Measure-theoretic
  perspective on spectral integration rules.
* Bourbaki, N. (1969). *Éléments de mathématique. Intégration*,
  Chapter VI §3 (disintegration of measures).

See Also
--------

:ref:`discrete-measures` (theory page) — composition algebra,
metadata-propagation table, structural connections to
:class:`~orpheus.numerics.quadrature.Quadrature` and the upcoming
``invariance_group`` tag from Issue 3.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from enum import Enum
from functools import cached_property
from typing import TYPE_CHECKING, Callable, Literal, Protocol, overload, runtime_checkable

import numpy as np
from numpy.typing import NDArray

# ⭐ Module-scope imports, safe by the LAYERING rather than by luck: ``symmetry``
# imports only ``geometry.transformation`` and the numpy-only
# ``roots_of_unity``; ``manifold`` imports ``symmetry``; this module imports
# both.  The arrows run one way — measure → manifold → symmetry — and read like
# the mathematics: groups, certificates and the lattice < G-spaces < measures
# (pushforward, relabelling, and the invariance compositions).  Until S5 of the
# numerics untangling (2026-10-19) an ``invariance`` module sat between, which
# this module imported for its kernel and which imported this one back for its
# types; the concept-order gate held that edge as pending.  The live witness of
# the order is the fresh-interpreter gate in ``tests/gates/test_layer_imports.py``
# and ``tests/gates/numerics/test_concept_order.py``.
from orpheus.geometry.transformation import Permutation, RigidMotion, permutation_between
from orpheus.geometry.symmetry import (
    OrbitCertificate,
    Realization,
    candidate_groups,
    maximal_satisfying,
)
from orpheus.geometry.manifold import (
    COSINE_INTERVAL,
    DoesNotMap,
    DoesNotNormalise,
    FlatQuotient,
    Interval,
    Manifold,
    ManifoldMap,
    OutOfDimension,
    PointSpace,
    Quotient,
    RealSpace,
    SphereQuotient,
)
from orpheus.numerics.coordinate_space import leading_coordinates
from orpheus.numerics.index_set import EnergyGroups, IndexSet
from orpheus.numerics.metric import DiagonalMetric, Form
from orpheus.values.content import ContentIdentity

if TYPE_CHECKING:
    from collections.abc import Iterable

    # ``exactness`` does not import this module (it imports only
    # ``manifold``), so this import need not be typing-only.
    from orpheus.numerics.exactness import ExactnessClaim

# ---------------------------------------------------------------------------
# The point set a measure lives on
# ---------------------------------------------------------------------------

# ⛔ Until 2026-09-01 this section defined ``Space = str`` plus six ``SPACE_*``
# string tags, and its comment read: *"Treated as opaque labels at runtime —
# composition operations stitch them together (e.g. `"[-1,1]" * "S^1"` →
# `"[-1,1] × S^1"`) but no type-level enforcement is attempted, in line with
# the design note in `.claude/plans/sn_reshape.md` Issue 2 ('Don't try to
# enforce ``Space`` types via Python generics — not expressive enough without
# runtime overhead')."*
#
# ⭐ That note was answered rather than overruled. The objection was to
# *generics* — a phantom type parameter, erased at runtime, buying nothing;
# it is still correct. What ships instead is a closed sum of ORDINARY VALUES
# (:mod:`orpheus.geometry.manifold`), so the "stitching" the comment describes
# is now :meth:`Manifold.__mul__` returning a ``Product`` that can answer
# ``dim`` and ``contains``, at no runtime cost and with no generics.
#
# ``Space = str`` was retired 2026-09-01 (#429 tracker 2.0c): a measure now
# names the point set it lives on with a :class:`~orpheus.geometry.manifold.Manifold`,
# so ``support`` carries the object's structure — its dimension, its membership
# predicate, its quotient and product algebra — instead of a tag that only a
# reader could interpret. The six ``SPACE_*`` string constants below retired
# with it; their replacements are the shipped ``Manifold`` members
# (``REAL_LINE``, ``HALF_LINE``, ``COSINE_INTERVAL``,
# ``CIRCLE``, ``SPHERE``; the unit interval and the energy axis moved to the
# test side on 2026-11-20) and every one of them reproduces the
# retired tag's spelling bit-identically through :attr:`Manifold.name`
# (``[M]`` 10 of 10 at the retype).
# ⭐ The circle names the MANIFOLD, not a chart of it — a distinction that
# outlived the tag it was written for, and is now carried by the type. The tag
# was ``"[0,2π)"`` until 2026-08-02, which made it assert a COORDINATE; the
# load-bearing consequence is that the periodic trapezoid's nodes are the roots
# of unity as POINTS (:func:`~orpheus.geometry.roots_of_unity.roots_of_unity`),
# because only in that representation is an on-axis node exactly ``0.0`` — an
# angle chart would have re-introduced the very rounding
# :mod:`~orpheus.geometry.roots_of_unity` exists to remove. Uniform measure on
# S^1 has mass 2π, on S^2 mass 4π — one family, one rule. That is now
# :class:`~orpheus.geometry.manifold.Circle` and
# :class:`~orpheus.geometry.manifold.Sphere`, which cannot be spelled as a chart.

# The physical FACTOR of transport phase space (position × direction × energy)
# a measure discretises. A closed enumeration — there are exactly these factors
# (steady-state transport) — so :attr:`DiscreteMeasure.phase` is a derived
# *category*, NOT an arbitrary string. The three factors are genuinely
# different objects (a compact O(3)-sphere vs an unbounded energy half-line vs
# a bounded mesh domain); each earns its own typed support as it is first
# Frame-bound (the angular factor is the worked instance — see :attr:`phase`).
Phase = Literal["angular", "spatial", "energy"]


# ---------------------------------------------------------------------------
# Core primitive
# ---------------------------------------------------------------------------


#: The WEIGHT window every invariance verb defaults to — the absolute
#: tolerance at which two weights are one weight.  Spelled once: the measure
#: verbs and the quadrature's fold default to THIS name, so the day the window
#: becomes relative (see :data:`_NODE_WINDOW_FACTOR`) one edit moves every
#: caller.  (In ``invariance`` until S5, 2026-10-19.)
WEIGHT_ATOL = 1e-13

#: The node-match window is this multiple of the WEIGHT window. The asymmetry is
#: deliberate and worth naming rather than leaving as a bare ``* 100``: a node
#: coordinate is the accumulated result of a matrix product against a
#: constructed direction cosine, so it carries more round-off than a weight,
#: which is usually read straight from a table. Both windows are ABSOLUTE — for
#: rules whose weights are O(1e-3) the weight test is correspondingly stricter
#: in relative terms, which is a known characteristic of this check and not an
#: accident of it.
_NODE_WINDOW_FACTOR = 100.0


def _node_window(weight_atol: float) -> float:
    """The node-match window that goes with a weight window."""
    return weight_atol * _NODE_WINDOW_FACTOR


def _no_action(support: PointSpace, dimension: int) -> TypeError:
    """The refusal of an O(d) question on a point space acted on in another dimension."""
    return TypeError(
        f"{support.name} has no O({dimension}) action: the "
        f"{type(support).__name__} {support.name} is acted on by the motions of "
        f"R^{support.acting_dimension}. To ask an O({dimension}) question of a "
        f"rule on a chart, read it on the orbit space whose chart it is "
        f"(DiscreteMeasure.on_orbit_space)."
    )


def _as_columns(points: np.ndarray) -> np.ndarray:
    """``(n,)`` coordinates as the ``(n, 1)`` column a point-set match wants."""
    arr = np.asarray(points, dtype=float)
    return arr if arr.ndim == 2 else arr[:, None]


class PolarInvariant(Enum):  # concept: quadrature | role: component | kind: element
    r"""Which invariant a quadrature's levels are the fibers OF.

    A level is a **fiber of an invariant**, not an orbit, and the two
    shipped producers fiber over *different* invariants — which the
    single ``LevelStructure`` type used to erase.

    * :attr:`SIGNED_MU_Z` — :func:`product_mu_phi`. Each Gauss-Legendre
      polar node is its own level, so the levels run over the whole
      range :math:`\mu_z \in [-1, 1]` and the fiber over a level is a
      full circle.
    * :attr:`ABS_MU_Z` — :func:`level_symmetric_sn`. Levels are indexed
      by :math:`|\mu_z|`, so each carries BOTH hemispheres and the
      fiber is two circles.

    Consequence, and the reason this has to be on the type: "the
    ordinates of level :math:`p`" means a different set in the two
    cases, so any consumer that reads ``level_indices`` without knowing
    the invariant is reading an ambiguous object.
    """

    SIGNED_MU_Z = "signed_mu_z"
    ABS_MU_Z = "abs_mu_z"


@dataclass(frozen=True, eq=False)
class Points(ContentIdentity):  # concept: measure | role: component | kind: set
    r"""The nodes of a discrete measure and what they are nodes OF: the index set of a point-evaluation axis.

    No weight, no exactness claim, no invariance group (a group is a claim about nodes and weights together: 106 of 145 face measures
    :math:`|c| w` are not certified by the rule's group). ``given`` holds the nodes of a rule or of a cut, and is ``None`` exactly when the nodes
    are ``arange(n)`` on a finite support (an :class:`~orpheus.numerics.index_set.IndexSet` or :class:`~orpheus.numerics.index_set.EnergyGroups`
    with its count), where :attr:`nodes` derives them. ``fibration`` is the one declaration of a rule, which invariant its levels fibre over;
    the level structure (:attr:`~orpheus.numerics.quadrature.directional.Quadrature.levels`) is a function of ``(nodes, fibration)`` and :attr:`fold` of the support, never stored.
    """  # sources: scratch/ontology/w1/open/794/review/elegance_design.md

    given: NDArray | None
    support: Manifold
    fibration: PolarInvariant | None = None

    def __post_init__(self) -> None:
        if not isinstance(self.support, Manifold):
            raise TypeError(f"Points: the support must be a Manifold, got {type(self.support).__name__}")
        if self.given is None:
            count = self.support.n if isinstance(self.support, IndexSet) else self.support.ng if isinstance(self.support, EnergyGroups) else None
            if count is None:
                raise ValueError(
                    f"Points: the nodes may be left to the support only on a finite support with its count (IndexSet(label, n), EnergyGroups(ng)); got {self.support!r}"
                )
        else:
            given = np.array(self.given)  # a COPY: the points keep no alias of the caller's array, so a write by the caller cannot move the digest of an axis built on them
            if given.ndim not in (1, 2):
                raise ValueError(f"Points: nodes must be 1-D (N,) or 2-D (N, d), got shape {given.shape}")
            given.setflags(write=False)
            object.__setattr__(self, "given", given)
        if self.fibration is not None:
            if not isinstance(self.fibration, PolarInvariant):
                raise TypeError(f"Points: the fibration must be a PolarInvariant or None, got {self.fibration!r}")
            if self.given is None or np.ndim(self.given) != 2 or np.shape(self.given)[1] != 3:
                raise ValueError("Points: a fibration is declared on (N, 3) direction cosines, which this point set does not hold")

    @cached_property
    def nodes(self) -> NDArray:
        r"""The nodes: the given array, or on a finite support ``arange(n)`` as a column (derived from the support: one copy of the extent less)."""
        if self.given is not None:
            return self.given
        support = self.support
        n = support.n if isinstance(support, IndexSet) else support.ng if isinstance(support, EnergyGroups) else None
        if n is None:
            raise ValueError(f"Points: no nodes given and the support {support!r} is not a finite set with its count")
        return np.arange(n, dtype=float)[:, None]

    @property
    def fold(self) -> "Realization | None":
        r"""The group the support was folded BY (:attr:`Quotient.by`), or ``None``: derived from the support."""
        return self.support.by if isinstance(self.support, Quotient) else None

    def content_parts(self) -> tuple[tuple[str, object], ...]:
        nodes = self.nodes.view()
        nodes.flags.writeable = False
        parts = (("nodes", nodes), ("support", self.support))
        return parts if self.fibration is None else parts + (("fibration", self.fibration.name),)


@dataclass(frozen=True, eq=False)
class FormedIndexSet[I]:  # concept: measure | role: component | kind: set
    r"""An index set with a form on it: the one object an axis stores.

    The index set names the degrees of freedom (:class:`Points`, or the weightless ``Coefficients`` of a basis: the sum is spelt where it is closed, in ``axis``); the
    form is the metric on them (the existing :data:`~orpheus.numerics.metric.Form` sum: a diagonal mass vector, a Gram, or none). Points with a
    diagonal form are a :class:`DiscreteMeasure`: build that pair with :meth:`of`, the one constructor.
    """

    index_set: I
    form: Form

    def __post_init__(self) -> None:
        # ELEGANCE-DEBT[guard] #803: points with a diagonal form are a DiscreteMeasure, and the one constructor (``of``) says so; the raw constructor still spells the plain pair, so it is refused here under
        # ``__debug__``. It retires when the class of a stored measure is a function of content at ``of`` (Q36 refused promotion in the measure module, against the concept order) or the raw constructor is private.
        if __debug__ and type(self) is FormedIndexSet and isinstance(self.index_set, Points) and isinstance(self.form, DiagonalMetric):
            raise TypeError("points with a diagonal form are a DiscreteMeasure: build them with FormedIndexSet.of")

    @overload
    @staticmethod
    def of(index_set: Points, form: DiagonalMetric) -> "DiscreteMeasure": ...
    @overload
    @staticmethod
    def of[J](index_set: J, form: Form) -> "FormedIndexSet[J]": ...
    @staticmethod
    def of(index_set: object, form: Form) -> "FormedIndexSet":
        r"""A :class:`DiscreteMeasure` for exactly the pair (:class:`Points`, :class:`~orpheus.numerics.metric.DiagonalMetric`), a plain :class:`FormedIndexSet` otherwise."""
        if isinstance(index_set, Points) and isinstance(form, DiagonalMetric):
            return DiscreteMeasure(index_set=index_set, form=form)
        return FormedIndexSet(index_set, form)

    def with_form(self, form: Form) -> "FormedIndexSet[I]":
        r"""The completion's one verb: the SAME index set object under a new form."""
        return FormedIndexSet.of(self.index_set, form)


@dataclass(frozen=True, init=False)
class DiscreteMeasure(FormedIndexSet[Points]):  # concept: measure | role: head | kind: measure | welded: measure, factor, quadrature
    r"""A finite weighted point measure on a measurable space.

    Algebraic shape: :math:`\mu = \sum_i w_i \, \delta_{x_i}`.
    See :eq:`discrete-measure-definition`.

    Parameters
    ----------
    nodes : np.ndarray
        Array of node coordinates. Shape is one of:

        - ``(N,)`` — 1-D measure (a 1-D node is a scalar).
        - ``(N, d)`` — d-dimensional measure with ``N`` atoms in
          :math:`\mathbb{R}^d`. ``d`` is the geometric dimension of
          ``space``; tensor-product measures stack dimensions.

        Conversion from ``(N,)`` to ``(N, 1)`` is at the user's
        discretion — both shapes are accepted and routed correctly
        in :meth:`integrate`. Composition operations preserve the
        caller's choice.
    weights : np.ndarray
        Array of weights, shape ``(N,)``. Weights MAY be negative
        (e.g. signed quadratures) but most rules in this codebase
        produce non-negative weights.
    support : Manifold
        The **point set the atoms live on** — :class:`Sphere`,
        :class:`Interval`, :class:`RealSpace`, an orbit space
        :class:`Quotient`, … (:mod:`orpheus.geometry.manifold`).

        It is an OBJECT, not a tag, and three things are derived from it that
        a string could only assert: :attr:`phase` (which factor of transport
        phase space this discretises) reads its TYPE; the sampled axis
        carries it as content (ruling 71); and :meth:`quotient` folds onto
        ``support.quotient(G)`` — the catalogue's orbit space, not a
        fabricated one. Direct sum requires equal supports and the tensor
        product multiplies them, both through the manifold's own algebra.

        NOTE: this is the *continuous support*, distinct from the induced
        *discrete function space*
        :meth:`TensorSpace.of_measure(self, label)
        <orpheus.numerics.space.TensorSpace.of_measure>` (the
        operator-algebra domain) and from the physical :attr:`phase`
        (angular/spatial/energy).
    invariance_group : Realization | None, optional
        The maximal subgroup of :math:`O(3)` under which the measure is
        invariant (its nodes permute among themselves with weights
        preserved), as a typed
        :class:`~orpheus.geometry.symmetry.Realization` — e.g.
        ``Realization.oh()`` for a Lebedev cubature,
        ``Realization.dnh(n_phi)`` for a product rule, ``Realization.mirror('x')``
        for the slab's polar marginal — never a continuous group for a finite
        point set, which is closed under an axial group :math:`O(2)_a` (or
        its rotation half) only on the axis (ERR-072; the slab's rule *spent*
        ``O2('x')`` instead, see :attr:`quotient_group`). ``None`` means
        "unspecified". This symmetry is the structural
        signature of the **angular** phase-space factor: a measure carrying
        an :math:`O(3)`-subgroup invariance lives on :math:`S^2` (Erlangen —
        the group fixes the homogeneous space), which :attr:`phase` reads.
    exactness : ExactnessClaim | None, optional
        What this rule integrates exactly, stated **whole**: the
        reference measure the claim is against, and the degree indexing
        that reference's own orthogonal system
        (:class:`~orpheus.numerics.exactness.ExactnessClaim`).

        .. math::

           \sum_i w_i \, f(x_i) \;=\; \int_\mathcal{X} f \,
           d\lambda \qquad \text{for every } f \in V.

        ``None`` if the rule has no exactness claim or it has not been
        computed.

        **This used to be two loose fields** — a bare
        ``degree_of_exactness`` beside a generating measure — and a
        degree could therefore exist without saying what it was about.
        Two measured consequences, and they are *different* bugs:

        * same degree, different **measure**: `[M]` Gauss-Chebyshev is
          exact to :math:`2n-1` against
          :math:`\int q\,(1-x^2)^{-1/2}dx` and misses
          :math:`\int q\,dx` by **0.696** at :math:`n=4,\ q=x^6`;
        * same degree, different **space**: `[M]` :math:`n` equispaced
          nodes on an interval are the midpoint rule (*algebraic*
          degree 1); the same nodes on the circle are the periodic
          trapezoid (*trigonometric* degree :math:`n-1`).

        :attr:`degree_of_exactness` survives as a **derived read-only
        view** over this one field, so the convenient reading remains
        available while the storage that let the two drift apart is
        gone. The reference is read off the claim itself,
        ``exactness.reference``.

        A claim whose reference is a
        :class:`~orpheus.numerics.generating_measure.GeneratingMeasure`
        **cannot over-claim** — the degree follows from the
        construction. A rule without one rests on external authority (a
        published table plus a citation, as Lebedev and level-symmetric
        :math:`S_N` do). `[M]` That is exactly how issue #327 was
        possible: ``level_symmetric_sn`` hand-assigned one equal weight
        to every ordinate, so nothing constrained its advertised
        degree, and it WAS degree-3 at every order while claiming
        :math:`N-1` — until 2026-08-06, when the weights became
        per-:math:`O_h`-orbit moment-solved and the gate
        (``tests/gates/numerics/test_advertised_degree_is_measured.py``)
        began asserting measured == advertised both directions.

    Notes
    -----

    The class is **frozen** (immutable). Composition operations return
    new instances; mutation is not supported. This matches the
    mathematical convention that a measure is a fixed object, not a
    state to be evolved.

    Composition algebra (see :ref:`discrete-measures` for the full
    propagation table):

    - ``μ * ν`` — tensor product, returns a measure on
      ``μ.support * ν.support`` (the product manifold).
    - ``μ + ν`` — direct sum on a shared space; raises ``ValueError``
      if ``μ.support != ν.support``.
    - ``μ.pushforward(φ)`` — image measure under a typed map ``φ``
      (:class:`~orpheus.geometry.manifold.ManifoldMap`), on
      ``φ.codomain``; refused unless ``φ.domain == μ.support``. Weights
      are preserved; nodes become ``φ(nodes)``. The Jacobian of ``φ`` is
      the **caller's responsibility**: this is the φ-image semantics,
      not a Radon-Nikodym derivative against a reference measure.
    - ``μ.quotient(G)`` — the fold: one atom per :math:`G`-orbit on
      ``μ.support.quotient(G)``, carrying the summed orbit weight
      :math:`W = w \cdot |G| / |\mathrm{Stab}|`. Mass is preserved;
      refuses unless the measure is certified :math:`G`-invariant.
    - ``μ.restrict(E)`` — keep atoms where ``E(x)`` is true; drop the
      rest. Weights of kept atoms are preserved.
    """

    index_set: Points
    form: DiagonalMetric
    invariance_group: "Realization | None"
    exactness: "ExactnessClaim | None"

    def __init__(
        self,
        nodes: np.ndarray | None = None,
        weights: np.ndarray | None = None,
        support: Manifold | None = None,
        invariance_group: "Realization | None" = None,
        exactness: "ExactnessClaim | None" = None,
        *,
        index_set: Points | None = None,
        form: DiagonalMetric | None = None,
    ) -> None:
        # Two spellings of one object: the raw ``DiscreteMeasure(nodes, weights, support)`` (a legitimate raw constructor) and the pair
        # ``DiscreteMeasure(index_set=, form=)``. A mixture is refused: half of each has no meaning.
        if index_set is None and form is None:
            if nodes is None or weights is None or support is None:
                raise TypeError("DiscreteMeasure: give nodes, weights and support, or index_set and form")
            index_set, form = Points(np.asarray(nodes), support), DiagonalMetric(np.asarray(weights))
        elif index_set is None or form is None or nodes is not None or weights is not None or support is not None:
            raise TypeError("DiscreteMeasure: index_set and form are given together, and without nodes, weights or support")
        object.__setattr__(self, "index_set", index_set)
        object.__setattr__(self, "form", form)
        object.__setattr__(self, "invariance_group", invariance_group)
        object.__setattr__(self, "exactness", exactness)
        self.__post_init__()

    def __post_init__(self) -> None:  # pragma: no cover - guard
        # Invariants enforced at construction. Frozen dataclasses
        # forbid attribute mutation, so we never re-check.
        if not isinstance(self.index_set, Points):
            raise TypeError(f"a DiscreteMeasure lives on Points, got {type(self.index_set).__name__}")
        if not isinstance(self.form, DiagonalMetric):
            raise TypeError(f"a DiscreteMeasure is weighed by a DiagonalMetric, got {type(self.form).__name__}")
        if self.weights.ndim != 1:
            raise ValueError(
                f"weights must be 1-D, got shape {self.weights.shape}"
            )
        if self.nodes.shape[0] != self.weights.shape[0]:
            raise ValueError(
                f"nodes and weights disagree on N: nodes.shape="
                f"{self.nodes.shape}, weights.shape={self.weights.shape}"
            )
        if self.nodes.ndim not in (1, 2):
            raise ValueError(
                f"nodes must be 1-D (N,) or 2-D (N, d), got shape "
                f"{self.nodes.shape}"
            )

    def with_form(self, form: Form) -> "FormedIndexSet[Points]":
        r"""The SAME points under a new form, of the receiver's own class (a :class:`~orpheus.numerics.quadrature.directional.Quadrature` stays one): the claims (invariance group, exactness) are about the pair
        the receiver was made for and are not carried. A form that is not diagonal leaves the measures: the pair is a plain :class:`FormedIndexSet`."""
        if isinstance(form, DiagonalMetric):
            return type(self)(index_set=self.index_set, form=form)
        return FormedIndexSet.of(self.index_set, form)

    @property
    def nodes(self) -> np.ndarray:
        return self.index_set.nodes

    @property
    def weights(self) -> np.ndarray:
        return self.form.weights

    @property
    def support(self) -> Manifold:
        return self.index_set.support

    # ------------------------------------------------------------------
    # Properties
    # ------------------------------------------------------------------

    @property
    def n_points(self) -> int:
        """Number of atoms (length of ``weights``)."""
        return int(self.weights.shape[0])

    @property
    def dim(self) -> int:
        """Geometric dimension :math:`d` of the node array.

        Returns ``1`` for ``(N,)``-shaped nodes, otherwise ``nodes.shape[1]``.
        """
        if self.nodes.ndim == 1:
            return 1
        return int(self.nodes.shape[1])

    @property
    def axis_label(self) -> str:
        r"""The label of the axis this measure samples: its phase, or, for a
        finite index set, the set's own name.

        The sampled space of a measure is
        :meth:`TensorSpace.of_measure(measure, label)
        <orpheus.numerics.space.TensorSpace.of_measure>`, one axis minted
        from the measure (ruling 63); this is the label a caller that knows
        only the measure passes. A measure discretising a factor of phase
        space is labelled by that factor (:attr:`phase`: ``"angular"``,
        ``"spatial"``, ``"energy"``), so a frame's measure space over a
        quadrature IS the SN angular space over the same rule. A measure on
        an :class:`~orpheus.numerics.index_set.IndexSet` discretises no factor
        of phase space (the loss-kernel gauge's per-orbit trace sets), so it
        is labelled by the set's own name, which is what distinguishes one
        such set from another. Anything else is refused by :attr:`phase`,
        naming the support.
        """
        if isinstance(self.support, IndexSet):
            return self.support.name
        return self.phase

    @property
    def quotient_group(self) -> "Realization | None":
        r"""The group this measure's support was folded BY, or ``None``.

        ⭐ **Derived, never stored** — tracker 2.0d asked for a
        ``quotient_group`` FIELD and it dissolved into 2.0c at the phase
        opener: :attr:`Quotient.by` already *is* the group, so a stored copy
        would be a second home for one fact and the two would have to be kept
        in agreement by hand across every operation that rebuilds a measure
        (:meth:`restrict`, :meth:`consolidate`, :meth:`partition_by`,
        :meth:`on_orbit_space`, …).

        ⚠ Distinct from :attr:`invariance_group`, and the two are almost
        complementary: ``invariance_group`` is the symmetry the measure
        **HAS**, ``quotient_group`` the symmetry it has **SPENT**. A folded
        rule reports ``None`` for the first (the mirror was quotiented away,
        so its nodes are no longer closed under it) and the group for the
        second. Reading either as the other is
        ``plan-authoring`` §3's ambiguous-name hazard, and ``invariance_group``
        has drawn it before.
        """
        return self.support.by if isinstance(self.support, Quotient) else None

    @property
    def phase(self) -> Phase:
        r"""Which factor of transport phase space this measure discretises.

        Transport lives on phase space = position × direction × energy. A
        measure always discretises exactly one factor; :attr:`phase` is *which*
        — a derived **category**, read from the measure's structure rather than
        a hand-set label (see :data:`Phase`).

        Derivation, by category — a ``match`` on the TYPE of the support
        manifold (the user's ruling of 2026-09-01: ``Phase`` is a transport
        taxonomy and a manifold is pure geometry, so the dispatch lives on
        the measure and reads the manifold's type):

        * **angular** — iff :attr:`support` is a :class:`Sphere` or any
          quotient of one: Lebedev's :math:`S^2`, the fold's
          :math:`S^2/\sigma_y`, the slab's :math:`S^2/O(2)_x` (declared
          by :func:`~orpheus.numerics.quadrature.rules_1d.gauss_legendre_on_polar_orbit`
          since tracker 2.4). The direction variable lives on the sphere,
          and every residual symmetry a rule spent still leaves it there.
          ⚠ One more input is angular by a *fallback*: a rule on a bare
          :class:`Interval` that carries an :math:`O(3)` invariance tag —
          the chart-level :math:`\mu`-rule
          :func:`~orpheus.numerics.quadrature.rules_1d.gauss_legendre_on_mu`
          itself, which serves as the polar FACTOR of product rules and so
          cannot declare an orbit space. It is the one shipped input that
          reaches that arm (`[M]` 2026-09-01).
        * **spatial** — iff :attr:`support` is a :class:`RealSpace`. Spatial
          measures carry no :math:`O(3)` symmetry (a mesh is not
          rotation-invariant); they are a *different category*.
        * **energy** — iff :attr:`support` is :class:`EnergyGroups`. The
          multigroup energy axis: a **counting** measure on the discrete group
          index (``weights = 1``; ``φ_g`` is group-integrated), Frame-bound by
          energy condensation
          (:meth:`~orpheus.data.macro_xs.mixture.Mixture.condense`, via
          :meth:`~orpheus.data.energy_grid.EnergyGrid.as_measure`).

        Anything else raises — an untagged rule on an ambiguous point set
        has no determined phase. The asymmetry IS the signal: each factor
        gets its own typed machinery as it is bound, not a premature uniform
        abstraction (the user's design ruling). The phase cannot be read off
        the bare nodes — a :math:`\mu\in[-1,1]` chart is geometrically
        indistinguishable from a 1-D spatial interval, and an energy group
        index from any integer-noded counting rule; the physical identity is
        exactly what the support manifold supplies.
        """
        match self.support:
            # A sphere and any quotient of one are the direction variable's
            # home, whatever residual symmetry the rule spent. The quotient arm
            # is what the shipped fold needs: ``folded_product(4, 8)`` lives on
            # S²/σ_y with ``invariance_group=None`` (the mirror was quotiented
            # AWAY, so the measure is not invariant under it), and before this
            # arm existed asking it for its phase RAISED.
            case support if support.is_direction_set:
                return "angular"
            case EnergyGroups():
                return "energy"
            case RealSpace():
                return "spatial"
            case _ if self.invariance_group is not None:
                # ⚠ The one genuinely ambiguous point set, and the reason
                # ``phase`` is a property of the MEASURE and not of the
                # manifold: a rule on ``Interval(-1, 1)`` spells itself
                # exactly as a 1-D spatial interval would. The O(3) symmetry
                # is what tells them apart, and it lives on the measure.
                #
                # Since tracker 2.4 (2026-09-01) the SLAB no longer needs
                # this arm — its quadrature declares S^2/O2_x and answers
                # from the Sphere-quotient arm above. ⛔ The arm is NOT
                # unreachable, though, which the 2.4 pre-flight predicted
                # it would be: the chart-level μ-rule `gauss_legendre_on_mu`
                # keeps a bare Interval with a Mirror('x') tag, because it is
                # also the polar FACTOR of every product rule and a factor
                # declaring an orbit space about x inside a product about z
                # would be a false claim. `[M]` that rule is the one shipped
                # input still arriving here.
                return "angular"
        raise NotImplementedError(
            f"phase is undetermined for a measure on {self.support.name!r}: "
            f"the direction factor is any sphere or quotient of one, the "
            f"energy factor is EnergyGroups, and the position factor is "
            f"RealSpace. An Interval is ambiguous between the slab's μ-axis "
            f"and a 1-D spatial interval, so it is angular only when the "
            f"measure carries the O(3) symmetry that says so."
        )

    # ------------------------------------------------------------------
    # Lebesgue integral against the discrete measure
    # ------------------------------------------------------------------

    def integrate(
        self,
        f: Callable[[np.ndarray], np.ndarray] | np.ndarray,
    ) -> np.ndarray:
        r"""Compute :math:`\int f \, d\mu \;=\; \sum_i w_i \, f(x_i)`.

        See :eq:`discrete-measure-integrate`.

        Parameters
        ----------
        f : callable | np.ndarray
            Either a vectorised test function called once with the
            full ``nodes`` array (returning an array of shape ``(N,)``
            or ``(N, k)`` for vector-valued integrands), OR a
            pre-evaluated value array of shape ``(N,)`` or ``(N, k)``.
            The array overload is the load-bearing affordance for
            ``mesh.volume_measure(scalar_flux)`` — at production
            integration sites where ``f(nodes)`` would be redundant
            (the values are already in hand), passing the array
            directly avoids the round-trip through a ``lambda x:
            values`` wrapper.

        Returns
        -------
        np.ndarray
            ``Σ_i w_i f(x_i)``. Shape is ``()`` for scalar
            integrands or ``(k,)`` for vector-valued integrands.

        Notes
        -----

        When ``f`` is callable, it is called **once** with the full
        node array, not per-node. Vectorise your integrand (use
        ``np.cos``, not ``math.cos``) — the project's test suite
        assumes this.
        """
        if callable(f):
            values = f(self.nodes)
        else:
            values = f
        # The integrand is a function on the nodes: its leading axis is the
        # node axis exactly, a vector-valued integrand's trailing axes ride
        # (an einsum would broadcast a length-1 node axis over every node).
        values_arr = leading_coordinates(
            np.asarray(values), (self.n_points,), owner="DiscreteMeasure.integrate",
        )
        if values_arr.ndim == 1:
            return np.dot(self.weights, values_arr)
        # Vector-valued integrand: contract the leading axis.
        return np.einsum("i,i...->...", self.weights, values_arr)

    # ------------------------------------------------------------------
    # Dunder ergonomics — measure as functional, iterable, indexed
    # ------------------------------------------------------------------

    def __call__(
        self,
        f: Callable[[np.ndarray], np.ndarray] | np.ndarray,
    ) -> np.ndarray:
        """Alias for :meth:`integrate`. Lets ``mu(f)`` read as math."""
        return self.integrate(f)

    def __iter__(self):
        """Iterate over ``(node, weight)`` pairs."""
        for i in range(self.n_points):
            yield (self.nodes[i], self.weights[i])

    def __len__(self) -> int:
        """Return :attr:`n_points`."""
        return self.n_points

    def __getitem__(self, i: int) -> tuple[np.ndarray, float]:
        """Return the ``i``-th ``(node, weight)`` pair."""
        return (self.nodes[i], self.weights[i])

    def __repr__(self) -> str:
        if self.invariance_group is None:
            return (
                f"{type(self).__name__}(support={self.support.name!r}, "
                f"n_points={self.n_points})"
            )
        return (
            f"{type(self).__name__}(support={self.support.name!r}, "
            f"n_points={self.n_points}, "
            f"invariance_group={self.invariance_group!r})"
        )

    # ------------------------------------------------------------------
    # Tensor product (Fubini-Tonelli on discrete factors)
    # ------------------------------------------------------------------

    def __mul__(self, other: DiscreteMeasure) -> DiscreteMeasure:
        r"""Tensor product :math:`\mu \otimes \nu`.

        Returns the product measure on
        :math:`\mathcal{X} \times \mathcal{Y}`. With :math:`N_1 = |\mu|`
        and :math:`N_2 = |\nu|`, the result has :math:`N_1 N_2` atoms.

        Node convention:

        - If both factors are 1-D (``dim == 1``), the result has
          shape ``(N_1 N_2, 2)``, with column 0 carrying ``μ``-nodes
          and column 1 carrying ``ν``-nodes (Cartesian-product order
          — outer loop ``μ``, inner loop ``ν``, matching
          ``np.meshgrid(..., indexing='ij')``).
        - If either factor is multi-dimensional, both factors are
          first promoted to ``(N, d)`` form via ``[:, None]`` and
          then horizontally stacked; result shape ``(N_1 N_2, d_1
          + d_2)``.

        Weights are the outer product flattened in Cartesian order:
        ``w_ij = μ.weights[i] * ν.weights[j]``.

        Metadata propagation (see :ref:`discrete-measures` for the
        full table):

        - ``space`` becomes ``f"{μ.support} × {ν.support}"``.
        - ``invariance_group`` becomes ``None`` unless both factors
          carry compatible groups (Issue 3 will refine this).
        - ``degree_of_exactness`` becomes ``min(p_μ, p_ν)`` if both are
          set **and the two factors share a generating measure**, else
          ``None``. (For separable polynomials of degree :math:`p` per
          axis, both rules need to integrate monomials up to :math:`p`
          exactly.)
        - the claim's ``reference`` becomes a ``ProductMeasure``: the
          product rule's reference is the *product* measure :math:`w_\mu \otimes
          w_\nu`, which a 1-D
          :class:`~orpheus.numerics.generating_measure.GeneratingMeasure`
          cannot name.

        .. note:: Why the degree needs the shared-measure condition

           A degree of exactness is a claim relative to a measure, so
           combining two rules with *different* references produces a
           claim about a mongrel measure no consumer expects. `[M]`
           ``LEGENDRE.gauss(4) * CHEBYSHEV_T.gauss(4)`` used to advertise
           ``degree_of_exactness = 7`` while integrating the constant
           ``1`` to **6.2832** instead of 4 — Gauss-Chebyshev is not
           exact for the unweighted integral even at degree **0**
           (3.1416 vs 2). The composite was exact for neither factor's
           measure while claiming both their degrees.

           When both factors share a reference the product measure is
           that measure's product power — a canonical object — and
           ``min`` is the right claim about it. Two untagged rules count
           as sharing (both ``None``), which is the pre-2026-08-02
           behaviour for every rule that does not yet declare a measure.
        """
        # Promote 1-D nodes to column form so we can hstack uniformly.
        a = self.nodes if self.nodes.ndim == 2 else self.nodes[:, None]
        b = other.nodes if other.nodes.ndim == 2 else other.nodes[:, None]
        n1, d1 = a.shape
        n2, d2 = b.shape

        # Cartesian product of nodes: outer loop μ, inner loop ν.
        # Equivalent to np.meshgrid(a_idx, b_idx, indexing='ij'),
        # but vectorised through tile/repeat to avoid creating
        # explicit index grids.
        a_rep = np.repeat(a, n2, axis=0)            # (n1*n2, d1)
        b_tile = np.tile(b, (n1, 1))                # (n1*n2, d2)
        new_nodes = np.hstack([a_rep, b_tile])      # (n1*n2, d1+d2)

        # Outer product of weights, flattened in matching order.
        new_weights = np.outer(self.weights, other.weights).reshape(-1)

        # Metadata propagation. ⭐ The product of the two point sets IS the
        # product manifold — ``Manifold.__mul__`` — not a string that spells one.
        new_space = self.support * other.support

        return DiscreteMeasure(
            nodes=new_nodes,
            weights=new_weights,
            support=new_space,
            invariance_group=None,
            # A TENSOR product, so the reference is the PRODUCT measure —
            # not either factor's. ``tensor_with``, not ``combined_with``:
            # the direct sum below lands on the same space and keeps the
            # shared reference, and one helper serving both is how a
            # product came to inherit a factor's reference and claim
            # exactness against a measure it is not exact against.
            exactness=self._tensor_exactness(other),
        )

    # ------------------------------------------------------------------
    # Direct sum (concatenation on a shared space)
    # ------------------------------------------------------------------

    def __add__(self, other: DiscreteMeasure) -> DiscreteMeasure:
        r"""Direct sum :math:`\mu \oplus \nu` on a shared space.

        Concatenates atoms — useful when a domain is partitioned and
        each piece carries its own quadrature rule (e.g. composite
        Simpson, panelled Gauss-Legendre).

        Requires ``self.support == other.support`` and matching node
        dimensionality (``self.dim == other.dim``). Node arrays are
        concatenated along axis 0; weights are concatenated.

        Metadata propagation:

        - ``space`` is preserved (must already match).
        - ``invariance_group`` is set to ``None`` — concatenation
          generally breaks any invariance the factors had.
        - ``degree_of_exactness`` is set to ``min(p_μ, p_ν)`` if both
          are set **and the two pieces share a generating measure**,
          else ``None`` — the composite rule is at most as exact as its
          weakest piece on the union domain, and only if the two pieces
          are exact against the *same* measure (see :meth:`__mul__` for
          the measurement that motivated the condition).
        - ``exactness`` is set to ``None``: the union's reference is a
          measure on the union domain, not either piece's.

        Raises
        ------
        ValueError
            If the two measures live on different spaces or have
            different node dimensionality.
        """
        if self.support != other.support:
            raise ValueError(
                f"direct sum requires equal spaces, got "
                f"{self.support.name!r} and {other.support.name!r}"
            )
        if self.dim != other.dim:
            raise ValueError(
                f"direct sum requires equal node dimensions, got "
                f"dim={self.dim} and dim={other.dim}"
            )

        new_nodes = np.concatenate([self.nodes, other.nodes], axis=0)
        new_weights = np.concatenate([self.weights, other.weights])

        return DiscreteMeasure(
            nodes=new_nodes,
            weights=new_weights,
            support=self.support,
            invariance_group=None,
            # A direct sum carries NO claim, and that is a correction.
            # ``__add__`` requires equal supports, so summing two rules
            # for λ yields a rule for **2λ** — its reference is λ₁ + λ₂,
            # not the shared λ. Keeping the shared reference would assert
            # exactness against a measure the sum is not exact against,
            # which is exactly the error the product side just fixed.
            # The predecessor kept ``min(p₁, p₂)`` with the reference
            # dropped — a half-claim, and the state this carve removes.
            # Nothing consumes a direct sum's degree, so the honest
            # answer is no claim rather than a sum-measure type built on
            # speculation.
            exactness=None,
        )

    # ------------------------------------------------------------------
    # Shared combination rule
    # ------------------------------------------------------------------

    def _tensor_exactness(
        self, other: DiscreteMeasure
    ) -> "ExactnessClaim | None":
        r"""The claim of a TENSOR PRODUCT of the two, or ``None``.

        Separate from :meth:`_combined_exactness` because the two
        operations land on **different spaces**, and therefore make
        claims about different reference measures. Until 2026-08-02 one
        helper served both, which is how a product could report a factor's
        reference — asserting exactness against a measure it is not exact
        against. `[M]` a test caught it on the first run of the carve:
        ``LEGENDRE.gauss(3) * LEGENDRE.gauss(4)`` reported ``legendre``
        where the reference is ``legendre ⊗ legendre``.
        """
        if self.exactness is None or other.exactness is None:
            return None
        return self.exactness.tensor_with(other.exactness)

    # ------------------------------------------------------------------
    # Derived views over the exactness claim
    # ------------------------------------------------------------------

    @property
    def degree_of_exactness(self) -> int | None:
        """The claim's degree, or ``None``.

        A **derived view**, not storage — reading it without
        :attr:`exactness` is reading half a claim, which is precisely
        the state that let a Gauss-Legendre and a Gauss-Chebyshev degree
        look interchangeable. Kept because the degree alone is genuinely
        the useful reading at a call site that already knows the
        reference.
        """
        return None if self.exactness is None else self.exactness.degree

    # ------------------------------------------------------------------
    # Pushforward (image measure)
    # ------------------------------------------------------------------

    def pushforward(self, phi: ManifoldMap) -> DiscreteMeasure:
        r"""Image measure :math:`\varphi_* \mu` under the typed map :math:`\varphi`.

        For any test function :math:`g` on the target space,

        .. math::
           :label: discrete-measure-pushforward

           \int_{\mathcal{Y}} g \, d(\varphi_* \mu)
           \;=\; \int_{\mathcal{X}} (g \circ \varphi) \, d\mu
           \;=\; \sum_i w_i \, g(\varphi(x_i)).

        Computationally this is "apply ``φ`` to the nodes, keep the
        weights." Note the asymmetry: the **change-of-variables
        Jacobian is NOT applied** — the pushforward is the φ-image
        of the discrete measure, not a Radon-Nikodym derivative
        against a target reference measure. If the user wants
        ``g(y) dy = h(x) dx`` semantics on a smooth target measure,
        they must pre-multiply the weights by the Jacobian
        :math:`|\det D\varphi|^{-1}` themselves.

        For a non-invertible ``φ``, :math:`\varphi_* \mu` may have
        atoms collapsing onto the same target point — the caller's
        ``g`` will then see those weights summed implicitly through
        the integration step. Mathematically valid; numerically the
        node array will contain duplicates with separate weights.

        Parameters
        ----------
        phi : ManifoldMap
            The map :math:`\varphi : \mathcal{X} \to \mathcal{Y}`, carrying
            both point sets. ``φ.domain`` must be this measure's support;
            the image lives on ``φ.codomain``. Applied once to the full
            ``nodes`` array.

            ⭐ **The target is READ off the map, never named at the call
            site** (#429 tracker 2.3, 2026-09-02). Until 2026-09-01 this
            method took a bare callable and *fabricated* the support as
            ``f"φ_*({self.support})"``; tracker 2.0c made the caller name
            it (``new_space=``); this step makes the map carry it, so a
            codomain cannot be forged where the map is applied — the
            ERR-080 move (the barycentre map declared to land on
            :math:`S^2`) is unspellable through this verb. Only ``φ``'s
            author knows :math:`\mathcal{Y}`, and the map IS that author's
            statement.

        Returns
        -------
        DiscreteMeasure
            A new measure on ``φ.codomain`` with ``nodes = φ(nodes)`` and
            unchanged weights. ``invariance_group`` is dropped (in general
            ``φ`` does not preserve a group action), and ``exactness`` is
            dropped (an honest claim would be against the pushforward
            reference, which the caller re-attaches if it knows it —
            :func:`~orpheus.numerics.quadrature.rules_product.spherical_product`
            does, through the product theorem).

        Raises
        ------
        ValueError
            If ``φ.domain`` is not this measure's support — a map out of
            :math:`M` cannot be applied to a measure on :math:`X \neq M`,
            however compatible the arrays happen to be. The refusal is by
            manifold VALUE, so the slab's :math:`S^2/O(2)_x` rule is
            refused by a map out of the bare interval its numbers live on.
        """
        if phi.domain != self.support:
            raise ValueError(
                f"cannot push a measure on {self.support.name!r} forward "
                f"along a map out of {phi.domain.name!r}: the map's domain "
                f"must be the measure's support. Build the map out of "
                f"{self.support.name!r}, or hand this verb a measure on "
                f"{phi.domain.name!r} — the same numbers on a different "
                f"manifold are a different measure."
            )
        new_nodes = phi(self.nodes)
        if new_nodes.shape[0] != self.n_points:
            raise ValueError(
                f"pushforward map must preserve number of atoms, "
                f"got {new_nodes.shape[0]} from N={self.n_points}"
            )

        return DiscreteMeasure(
            nodes=new_nodes,
            weights=self.weights.copy(),
            support=phi.codomain,
            invariance_group=None,
            exactness=None,
        )

    def consolidate(self, *, atol: float = 1e-12) -> DiscreteMeasure:
        r"""Merge coincident atoms, summing their weights.

        The reduction :meth:`pushforward` documents but does not perform:
        a non-invertible :math:`\varphi` collapses atoms onto a shared
        target point, leaving duplicate nodes carrying separate weights.
        That is mathematically valid — a caller integrating against it sums
        them implicitly — but it is an *unreduced* representation, and code
        that inspects ``nodes`` (counting them, partitioning them, matching
        them under a group action) sees a different object than the measure
        it represents.

        This is the second half of a quotient. With
        :math:`\varphi = ` "map each node to its orbit representative",

        .. math::

           \mathrm{quotient}(G) \;=\;
           \mathrm{pushforward}(\varphi)\ \texttt{.consolidate()},

        and the summed weights are exactly the orbifold measure
        :math:`W = w \cdot |G| / |\mathrm{Stab}|` that orbit-stabilizer
        predicts — derived, not chosen.

        **Total mass is preserved exactly** (the weights are summed, not
        dropped), which is the in-tree discriminator between a QUOTIENT and
        a :meth:`restrict`-style restriction: the latter drops mass.

        Unlike :meth:`pushforward`, both ``invariance_group`` and
        ``degree_of_exactness`` are **preserved**. Consolidation moves no
        node and changes no integral — :math:`\int g\,d\mu` is identical
        for every test function — so neither claim can be invalidated by
        it. A group that permuted the original atoms still permutes the
        merged ones, since merging is by position.

        Parameters
        ----------
        atol : float, optional
            Nodes within this distance are treated as one atom.

        Returns
        -------
        DiscreteMeasure
            The reduced measure. Idempotent: consolidating twice equals
            consolidating once.
        """
        nodes = self.nodes
        flat = nodes.reshape(self.n_points, -1)
        keys = (np.round(flat / atol) * atol + 0.0).astype(np.float64)

        # Group by rounded position, preserving first-appearance order so
        # the result is deterministic and reads like the input.
        seen: dict[bytes, int] = {}
        order: list[int] = []
        merged_weights: list[float] = []
        for i in range(self.n_points):
            key = keys[i].tobytes()
            slot = seen.get(key)
            if slot is None:
                seen[key] = len(order)
                order.append(i)
                merged_weights.append(float(self.weights[i]))
            else:
                merged_weights[slot] += float(self.weights[i])

        if len(order) == self.n_points:
            return self  # already reduced — nothing coincides

        return DiscreteMeasure(
            nodes=nodes[np.array(order, dtype=np.int64)],
            weights=np.array(merged_weights, dtype=np.float64),
            support=self.support,
            invariance_group=self.invariance_group,
            exactness=self.exactness,
            # Consolidation merges coincident atoms and changes no
            # integral, so the reference measure is untouched — the
            # same reason the degree survives.
        )

    # ------------------------------------------------------------------
    # Quotient by a symmetry group
    # ------------------------------------------------------------------

    def on_orbit_space(self, orbit_space: Quotient) -> DiscreteMeasure:
        r"""The same atoms, read as chart coordinates of an orbit space.

        A rule built on a manifold :math:`C` is a rule on every orbit
        space :math:`M/H` whose chart codomain
        (:attr:`~orpheus.geometry.manifold.Quotient.realization`) is
        :math:`C`: same points, same weights — only what the measure
        KNOWS about its support changes, from "an interval" to "the polar
        marginal of a sphere, about this axis". It is how the slab says
        its :math:`\mu`-rule lives on :math:`S^2/O(2)_x` rather than on
        the interval a chart happens to map onto, which is ERR-080's
        defect class stated at the level of spaces (tracker 2.4, 2026-09-01):
        `[M]` before it, an 8-node slab ANGULAR space and an 8-node SPATIAL
        space on :math:`[-1,1]` were ``==`` and hash-equal.

        It is NOT a :meth:`pushforward` — no map is applied — and NOT a
        :meth:`quotient` — the fold starts from a measure on the BASE and
        identifies orbits, whereas a :math:`\mu`-rule was never on
        :math:`S^2` to begin with.

        ``invariance_group`` is DROPPED: a subgroup of :math:`O(3)` is a
        statement about an embedding, and the orbit space fixes an
        embedding (its axis) that the chart did not. The adopter that
        knows the residual re-tags it. ``exactness`` survives: the
        reference measure is a measure on the chart, and the chart is
        unchanged.

        Raises
        ------
        ValueError
            If ``orbit_space.realization`` is not this measure's support —
            the one precondition, refused where the declaration is written.
        """
        if orbit_space.realization != self.support:
            raise ValueError(
                f"a measure on {self.support.name!r} cannot be read on "
                f"{orbit_space.name!r}: that orbit space's chart is "
                f"{orbit_space.realization.name!r}. A rule declares the "
                f"orbit space whose CHART it was built on; to fold a rule on "
                f"the base manifold, use quotient()."
            )
        return type(self)(index_set=Points(self.index_set.given, orbit_space, self.index_set.fibration), form=self.form, exactness=self.exactness)

    # ── Invariance — the measure's question, answered on its support ──
    # S5 of the numerics untangling (2026-10-19, rulings 42-47): every verb is a
    # COMPOSITION of this measure's pushforward with its support's action,
    # through one group-free verb, :meth:`relabelling_to`.  Until then five
    # verbs delegated to an ``invariance`` module that asked every support on
    # R^3/{e} after zero-padding its nodes, and hand-rolled the match.

    def relabelling_to(
        self, other: DiscreteMeasure, *, atol: float = WEIGHT_ATOL,
    ) -> "Permutation | None":
        r"""The permutation :math:`\pi` with ``other``'s atom :math:`i` equal to
        this measure's atom :math:`\pi(i)`, or ``None`` if no bijection exists.

        Two atoms are equal when their points are equal in the support's
        :meth:`~orpheus.geometry.manifold.Manifold.coordinates` (the point
        identity: two representatives of one orbit are one point of a
        quotient) to the NODE window, :data:`_NODE_WINDOW_FACTOR` times
        ``atol``, and their weights to ``atol``.  The match is
        :func:`~orpheus.geometry.transformation.permutation_between`, so
        ERR-073's bijection guard and ERR-074's no-bare-``argmin`` guard hold;
        the weight leg compares the TWO measures' weights,
        :math:`w^{\mu}_{\pi(i)} = w^{\nu}_i` (S5 finding F1: a one-array
        leg, ``permutation_preserving``, is right only when ``other`` is a
        pushforward of this measure).

        It is the orderless, weak grade of the measure equality #403 owes; it
        does not close #403, whose ordered content equality is another
        question.

        Group-free, so it is defined on EVERY support: two permuted
        energy-group measures relabel onto each other (the user's ruling of
        2026-10-19 put the point identity on :class:`Manifold`).

        Raises
        ------
        ValueError
            If the two measures live on different supports: the same numbers on
            a different manifold are a different measure.
        """
        if other.support != self.support:
            raise ValueError(
                f"cannot relabel a measure on {self.support.name!r} onto one on "
                f"{other.support.name!r}: a relabelling is between two measures "
                f"on the same support."
            )
        if other.n_points != self.n_points:
            return None
        pi = permutation_between(
            _as_columns(self.support.coordinates(self.nodes)),
            _as_columns(self.support.coordinates(other.nodes)),
            atol=_node_window(atol),
        )
        if pi is None or np.any(np.abs(self.weights[pi.indices] - other.weights) > atol):
            return None
        return pi

    def _point_space(self) -> PointSpace:
        """The support as a point space (a G-space whose elements are points), or the refusal that it is not one.

        ELEGANCE-DEBT[guard] #624 — retires when the measure is typed by its
        support, so the invariance verbs exist only on a measure over a G-space."""
        if not isinstance(self.support, PointSpace):
            raise TypeError(
                f"{self.support.name} is not a G-space: no rigid motion acts on "
                f"the points of the {type(self.support).__name__} {self.support.name}, so a "
                f"measure on it has no invariance question to answer. The "
                f"G-spaces of points are the sphere, the ball, the circle, an interval, "
                f"R^d and an orbit space."
            )
        return self.support

    def _acted_on_in(self, dimension: int) -> PointSpace:
        r"""The support as a G-space acted on by the motions of
        :math:`\mathbb{R}^{d}`, or the refusal naming it.

        ELEGANCE-DEBT[guard] #624 — retires when the measure is typed by its
        support, so an O(d) verb exists only where the support is acted on in d."""
        support = self._point_space()
        if support.acting_dimension != dimension:
            raise _no_action(support, dimension)
        return support

    def permutation_under(
        self, motion: "RigidMotion", *, atol: float = WEIGHT_ATOL,
    ) -> "Permutation | None":
        r"""The permutation ``motion`` induces on the weighted atoms, or
        ``None`` if it is not a symmetry of this measure:

        .. math::

           \pi_g \;=\; \mu.\mathrm{relabelling\_to}\big(
              \mu.\mathrm{pushforward}(\mathrm{support.action}(g))\big).

        One spelling for 1-D, 2-D and 3-D G-spaces.  ``None``, never a raise,
        when the support's action refuses the motion (a translation off the
        sphere, a non-normaliser of the group a fold spent): the callers own
        their refusal messages and branch on ``None`` (S5 finding F5).
        Convention: :math:`g(x_i) = x_{\pi(i)}`.

        Raises
        ------
        TypeError
            If the support is not a G-space, or is not acted on by motions of
            ``motion``'s dimension (``no O(d) action``).
        """
        support = self._point_space()
        match support.refusal(motion):
            case None:
                return self.relabelling_to(self.pushforward(support.action(motion)), atol=atol)
            case OutOfDimension():
                raise _no_action(support, motion.dimension)
            case DoesNotMap() | DoesNotNormalise():
                return None  # g does not act on the support: no symmetry of a measure on it

    def certificate_under(
        self, group: "Realization", *, atol: float = WEIGHT_ATOL,
    ) -> "OrbitCertificate | None":
        r"""The realized action of ``group`` on this measure — every ELEMENT's
        :meth:`permutation_under` — or ``None``.

        ``None`` when the group is CONTINUOUS (no finite element set to permute
        nodes by: POLICY, while the measure may well be invariant under it),
        when it does not act on the measure's support (on an orbit space: it
        does not normalise the group spent there), or when some element does
        not permute the weighted nodes there.  Built from the group's ELEMENTS,
        not a generating set: orbit closure only needs generators, but a
        point's stabilizer may be generated by a non-generator, so the singular
        set needs them all.  Its ``operators`` are the ambient motions; its
        ``permutations`` are of the measure's atoms in the support's
        coordinates — for a fold, the permutations of the REPRESENTATIVES; for a
        polar marginal, the permutations of :math:`\mu`.
        """
        self._acted_on_in(3)
        realization = group
        if not realization.is_finite:
            return None
        permutations = []
        for g in realization.elements:
            pi = self.permutation_under(g, atol=atol)
            if pi is None:
                return None
            permutations.append(pi)
        return OrbitCertificate(
            operators=tuple(realization.elements), permutations=tuple(permutations)
        )

    def is_invariant_under(
        self, group: "Realization", *, atol: float = WEIGHT_ATOL,
    ) -> bool:
        r"""``True`` iff this measure is invariant under every element of
        ``group``, asked ON its support.

        Three facts, in the order they are cheapest and most decisive:

        1. :math:`G` must NORMALISE :math:`H`, the group the support has spent
           (:attr:`quotient_group`; the trivial group on a bare G-space), else
           it does not act on :math:`M/H` at all
           (:meth:`Realization.normalises
           <orpheus.geometry.symmetry.Realization.normalises>`, exact through
           the Lie algebra) — ``False``.
        2. A CONTINUOUS :math:`G` is decided exactly through its realization:
           the identity component :math:`G^0` has connected orbits, and a
           connected orbit inside a finite set is a point, so :math:`G^0` must
           FIX every node's ORBIT: each of the elements that generate a dense
           subgroup of :math:`G^0` (:attr:`Realization.component_generators
           <orpheus.geometry.symmetry.Realization.component_generators>`) must
           induce the identity permutation of the atoms,
           read through the support's orbit coordinate
           (:meth:`permutation_under`).  Exact: the motions of :math:`G^0` that
           carry an orbit onto itself form a closed subgroup (``G`` normalises
           ``H``, step 1), and a closed subgroup that holds a dense one is
           :math:`G^0`.  No orbit mean is read, so the test answers on an
           orbit space whose mean does not identify its orbits (S²/D_1h).
        3. Every element (finite :math:`G`) or coset representative (continuous
           :math:`G`) must permute the weighted atoms: :meth:`permutation_under`,
           the composition.

        ⚠ There is no ":math:`G \subseteq H` ⇒ ``True``" short circuit: the
        composition re-proves it (a group inside :math:`H` acts trivially on
        :math:`M/H`, so every element's relabelling is the identity; `[M]`
        deleting it reddened 0 of 2290 kernel calls).  ⚠ And step 1 is not
        redundant with step 3: for a CONTINUOUS group the representatives do
        not cover :math:`G^0`, and the ``component`` half of ``normalises`` is
        the only check that :math:`G^0` normalises :math:`H` — deleting it is a
        silent wrong ``True`` in ERR-072's direction.

        Raises
        ------
        TypeError
            If the support is not a G-space acted on by :math:`O(3)`.
        """
        support = self._acted_on_in(3)
        if not group.normalises(self.quotient_group or Realization.trivial()):
            return False
        realization = group
        if not realization.is_finite and not all(
            (pi := self.permutation_under(g, atol=atol)) is not None and pi == Permutation.identity(self.n_points)
            for g in realization.component_generators
        ):
            return False
        return all(
            self.permutation_under(g, atol=atol) is not None
            for g in realization.representatives
        )

    def singular_set_under(
        self, group: "Realization", *, atol: float = WEIGHT_ATOL,
    ) -> np.ndarray:
        r"""The **singular set** :math:`\Sigma` of this measure under ``group``:
        the indices of the nodes fixed by some non-identity element.

        Under a reflection the fixed locus is a **mirror**; a point on two
        mirrors is a corner reflector; a point on a rotation axis with no mirror
        through it is a cone point.  Membership is decided by
        :math:`\pi_M(i) = i` — an **integer identity**, exact, with no
        tolerance. The tree once asked this question of a direction cosine with three float cutoffs; it asks it now of the
        half-range (:func:`~orpheus.numerics.tangential.half_range`), which compares a cosine with exact zero, and no
        tolerance did any work on a shipped rule.

        Raises
        ------
        ValueError
            If this measure is not ``group``-invariant: :math:`\Sigma` is
            defined only on an invariant set.
        """
        cert = self.certificate_under(group, atol=atol)
        if cert is None:
            raise ValueError(
                f"the singular set is defined only for a {group.name}-invariant "
                f"measure with a finite realization; no certificate exists "
                f"because {group.name} is continuous (no finite node "
                f"permutation), or does not ACT on this measure's orbit space "
                f"{self.support.name} (it does not normalise the group "
                f"already spent there), or acts there without permuting the "
                f"weighted nodes — this measure is not {group.name}-invariant "
                f"on its orbit space."
            )
        return cert.singular_set

    def symmetry_groups(
        self,
        *,
        atol: float = WEIGHT_ATOL,
        candidates: "Iterable[Realization] | None" = None,
        method: Literal["walk", "bruteforce"] = "walk",
    ) -> "tuple[Realization, ...]":
        r"""The maximal expressible groups leaving this measure invariant — its
        symmetry, computed from the nodes, never declared.

        The lattice walk (:func:`~orpheus.geometry.symmetry.maximal_satisfying`)
        with :meth:`is_invariant_under` as its predicate, over
        :func:`~orpheus.geometry.symmetry.candidate_groups` of the atoms'
        ambient points.  Several incomparable maxima can survive (a rule may
        carry both a rotation group and a reflection with neither inside the
        other); the true :math:`\mathrm{Sym}(\mu)` is the group they GENERATE,
        which need not be expressible in the candidate set.

        The answer is about the group's realization in the **standard setting**
        (principal axis along z for :math:`C_n`, :math:`D_{nh}` and
        :math:`D_{\infty h}`), not up to conjugation; :class:`Mirror`,
        :class:`SO2` and :class:`O2` are offered on all three axes, so a polar
        marginal along :math:`x` reports :math:`O(2)_x`.
        """
        support = self._acted_on_in(3)
        cands = (
            tuple(candidates) if candidates is not None
            else candidate_groups(_unfolded_points(support, self.nodes), atol=_node_window(atol))
        )
        return maximal_satisfying(
            lambda g: self.is_invariant_under(g, atol=atol), cands, method=method,
        )

    def quotient(
        self,
        group: "Realization",
        *,
        atol: float = WEIGHT_ATOL,
    ) -> DiscreteMeasure:
        r"""The quotient measure :math:`\mu / G` on the orbifold
        :math:`\mathcal{X}/G` — THE FOLD.

        Names the composite both halves already document (the equation
        renders as :eq:`discrete-measure-quotient` on the theory page —
        this module is not rendered by Sphinx, so the label lives
        there):

        .. math::

           \mu / G \;=\; \mathrm{pushforward}(\varphi_{\mathrm{rep}})
           \texttt{.consolidate()},
           \qquad
           \varphi_{\mathrm{rep}}(x_i) = x_{\min(G \cdot i)},

        where :math:`\varphi_{\mathrm{rep}}` sends every node to its
        orbit's representative. The representative is the orbit's
        first-appearing member — the only *group-generic* section (a
        geometric section such as :math:`\xi \mapsto |\xi|` exists only
        for a mirror; a rotation orbit has no sign to take the absolute
        value of) — so the quotient's atoms appear in the parent's own
        storage order.

        **The defining law** (what makes this a quotient and not a
        convention): for every :math:`G`-invariant :math:`f`,

        .. math::

           \int f \, d(\mu/G) \;=\; \int f \, d\mu ,

        because each orbit's weights are *summed onto* the
        representative, giving the orbit-stabilizer weight

        .. math::

           W \;=\; w \cdot |G| \, / \, |\mathrm{Stab}(x)|

        — derived, not chosen. For a non-invariant :math:`f` the
        quotient instead integrates :math:`f \circ \varphi_{\mathrm{rep}}`:
        a :math:`\xi`-odd integrand that vanished on the full sphere by
        cancellation is *reported differently* on the fold. That is the
        quotient being honest about its smaller space, not an error —
        consumers that need odd moments must keep the full measure.

        **Total mass is preserved exactly** (weights are summed, never
        dropped) — the in-tree discriminator between a QUOTIENT and a
        :meth:`restrict`-style restriction. When the action is **free**
        (empty singular set :math:`\Sigma = \varnothing`, i.e. no node
        is fixed by a non-identity element), every orbit has length
        exactly :math:`|G|` and the weights collapse to a uniform
        :math:`|G| \cdot w` — no mixed :math:`w`/:math:`2w` sum. A free
        action is the fold's well-posedness condition: a rule is
        admissible for a fold iff it places no node on :math:`\Sigma`.

        **Precondition by construction.** The quotient is defined only
        on a :math:`G`-invariant measure; the certificate
        (:meth:`certificate_under`) is the
        proof, and it cannot be built for a non-invariant measure, a
        CONTINUOUS group (no finite node permutation), or nodes without
        a 3-D realization — all three refuse loudly here.

        **The fold consumes the symmetry.** The result carries
        ``invariance_group=None``: the representative section is not
        :math:`G`-equivariant, so no residual invariance is guaranteed
        (ask :meth:`symmetry_groups`
        of the result if one is needed). Consequently a SECOND
        ``quotient(group)`` refuses — except in the degenerate case
        where every node was fixed (the action was trivial), where the
        quotient is the identity on ``(nodes, weights)`` and literally
        idempotent. ``exactness`` is likewise dropped (through
        :meth:`pushforward`): an honest claim would be against the
        pushforward reference :math:`\varphi_* \lambda`, a type nothing
        consumes yet — minting it on speculation is worse than silence
        (the direct-sum precedent).

        Parameters
        ----------
        group : Realization
            The finite symmetry group to quotient by, e.g.
            ``Realization.mirror("y")`` for the cylindrical
            :math:`\xi`-fold.
        atol : float, optional
            Node-matching tolerance for building the certificate — the
            one honestly-numerical step. Orbit membership itself is an
            integer identity on the resulting permutations.

        Returns
        -------
        DiscreteMeasure
            One atom per :math:`G`-orbit, at the orbit's first-appearing
            node, carrying the summed orbit weight, on the orbit space
            ``support.quotient(group)`` — the catalogue's entry, read off
            the retraction's codomain.

        Raises
        ------
        ValueError
            If no certificate exists (measure not ``group``-invariant,
            or ``group`` continuous / without a finite realization on
            these nodes).
        """
        certificate = self.certificate_under(group, atol=atol)
        if certificate is None:
            raise ValueError(
                f"a quotient is defined only for a {group.name}-invariant "
                f"measure with a finite realization; no certificate exists "
                f"because {group.name} is continuous (no finite node "
                f"permutation), or does not ACT on this measure's orbit "
                f"space {self.support.name} (it does not normalise the group "
                f"already spent there), or acts there without permuting the "
                f"weighted nodes — this measure is not {group.name}-invariant "
                f"on its orbit space."
            )

        representative = np.arange(self.n_points, dtype=np.int64)
        for orbit in certificate.orbits():
            representative[orbit] = orbit.min()

        # ⭐ The orbit retraction is a MAP, typed: out of this measure's
        # support, onto the ORBIT SPACE that ``GSpace.quotient`` builds —
        # the same orbit space a geometry consults, not a second spelling
        # of its name. Its image stays in the BASE's coordinates (the
        # representative is a node of the parent), which is the quotient's
        # section coordinate system (``Quotient.contains`` accepts both).
        retraction = ManifoldMap(
            domain=self.support,
            codomain=self._point_space().quotient(group),
            apply=lambda nodes: nodes[representative],
        )
        return self.pushforward(retraction).consolidate()

    # ------------------------------------------------------------------
    # Restriction
    # ------------------------------------------------------------------

    def restrict(
        self,
        predicate: Callable[[np.ndarray], np.ndarray],
    ) -> DiscreteMeasure:
        r"""Restriction :math:`\mathbf{1}_E \cdot \mu` to the set
        :math:`E = \{ x : \text{predicate}(x) \text{ is true} \}`.

        Drops atoms outside :math:`E`; weights of kept atoms are
        preserved. Used for half-range SN sweeps
        (:math:`E = \{\mu > 0\}`), for cutting MoC bundles to a
        region, and generally for any measure restricted to a
        measurable subset.

        Parameters
        ----------
        predicate : callable
            Vectorised mask function. Called once with the full
            ``nodes`` array; must return a boolean array of shape
            ``(N,)``.

        Returns
        -------
        DiscreteMeasure
            A new measure with the kept subset of nodes/weights.
            ``space`` is unchanged (the restriction lives on the
            same space, with support a subset). ``invariance_group``
            is dropped (a restriction typically breaks any invariance
            the original carried, unless ``E`` is invariant — caller
            may re-tag).  ``degree_of_exactness`` is dropped (the
            restricted rule is no longer exact for the original
            polynomial class).
        """
        mask = np.asarray(predicate(self.nodes), dtype=bool)
        if mask.shape != (self.n_points,):
            raise ValueError(
                f"predicate must return a boolean array of shape "
                f"({self.n_points},), got shape {mask.shape}"
            )
        return type(self)(
            nodes=self.nodes[mask],
            weights=self.weights[mask],
            support=self.support,
            invariance_group=None,
            exactness=None,
        )

    # ------------------------------------------------------------------
    # Partition (disjoint decomposition by labelling predicate)
    # ------------------------------------------------------------------

    def partition_by(
        self,
        predicate: Callable[[np.ndarray], np.ndarray],
    ) -> tuple["DiscreteMeasurePartition", ...]:
        r"""Disjoint partition by node-label predicate.

        Realises the inverse of :meth:`__add__`: from a measure
        :math:`\mu` and a labelling map :math:`\ell : \mathcal{X} \to L`
        on the nodes, returns the disjoint decomposition

        .. math::
           :label: discrete-measure-partition

           \mu \;=\; \bigoplus_{\lambda \in L} \mu_\lambda,
           \qquad
           \mu_\lambda
           \;=\; \sum_{i : \ell(x_i) = \lambda} w_i \, \delta_{x_i}.

        Each output entry carries the partition label, the indices
        into the parent measure, and the restricted measure
        :math:`\mu_\lambda`. The decomposition is **disjoint** by
        construction (every node appears in exactly one partition
        entry) and **preserves total mass** (sum of partition weights
        equals total mass of :math:`\mu`).

        The canonical use is the **angular octant partition** of a
        spherical cubature: the predicate
        :math:`\ell(\Omega) = (\mathrm{sign}\,\mu_x, \mathrm{sign}\,\mu_y,
        \mathrm{sign}\,\mu_z)` produces the eight octants of :math:`S^2`
        (or four for a 2-D cubature where :math:`\mu_z = 0` is degenerate
        and contributes a separate ``sign=0`` entry).

        Other consumers (per :ref:`tensorial-framing`):

        * MoC track-bundle direction grouping (per polar angle).
        * MC boundary-current scoring by hemisphere.
        * SN boundary-realiser incoming-ordinate masking
          (Grand Report v3 §16A.5).

        Parameters
        ----------
        predicate : callable
            Vectorised labelling map. Called once with the full
            ``nodes`` array (shape ``(N,)`` for 1-D nodes or
            ``(N, d)`` for multi-dimensional). Must return either:

            - A 1-D array of shape ``(N,)`` of scalar labels (e.g.
              integer octant indices), OR
            - A 2-D array of shape ``(N, k)`` of compound labels
              (e.g. octant signs ``(sign_x, sign_y, sign_z)``).

        Returns
        -------
        tuple of DiscreteMeasurePartition
            One entry per unique label, in lexicographic order of
            labels. Each entry carries:

            - ``label`` — the predicate output, as a tuple (always a
              tuple even for scalar labels, so keys round-trip cleanly).
            - ``indices`` — 1-D ``int`` array of indices into
              ``self.nodes`` / ``self.weights``.
            - ``measure`` — the restricted :class:`DiscreteMeasure`
              on the same space as ``self``.

        Notes
        -----

        Inverse-of-direct-sum identity: for any partition predicate
        :math:`\ell`, the direct sum of partition measures equals
        ``self`` modulo ordering and metadata,

        .. math::

           \mu \;=\; \mu_{\lambda_1} \oplus \mu_{\lambda_2}
                     \oplus \cdots \oplus \mu_{\lambda_K}.

        ``invariance_group`` and ``degree_of_exactness`` are dropped
        on each partition entry — a partition typically breaks any
        global invariance, and the polynomial-exactness of the parent
        rule does not survive restriction.
        """
        return self.partition_by_labels(predicate(self.nodes))

    def partition_by_labels(
        self,
        labels: np.ndarray,
    ) -> tuple["DiscreteMeasurePartition", ...]:
        r"""Disjoint partition by a label array held for the nodes.

        The labels are data: one per node, ``(N,)`` scalar labels or ``(N, k)`` compound labels, in the node order of
        this measure. :meth:`partition_by` is this method applied to the labels its predicate computes from the nodes;
        a caller that already holds the labels (the octant labels read from the half-range of each axis) passes them
        here without a predicate that ignores its argument. The entries, their order and their tuple labels are those
        documented on :meth:`partition_by`.

        Raises
        ------
        ValueError
            If ``labels`` does not have one row per node, or is neither 1-D nor 2-D.
        """
        labels = np.asarray(labels)
        if labels.ndim == 0 or labels.shape[0] != self.n_points:
            raise ValueError(
                f"predicate must return labels for all {self.n_points} "
                f"nodes; got labels of shape {labels.shape}."
            )
        if labels.ndim == 1:
            unique_labels = np.unique(labels)
            label_tuples = [(_to_python_scalar(u),) for u in unique_labels]
            masks = [labels == u for u in unique_labels]
        elif labels.ndim == 2:
            # Compound label: group by row equality.
            unique_rows = np.unique(labels, axis=0)
            label_tuples = [
                tuple(_to_python_scalar(v) for v in row) for row in unique_rows
            ]
            masks = [np.all(labels == row, axis=1) for row in unique_rows]
        else:
            raise ValueError(
                f"predicate output must be 1-D or 2-D, got shape "
                f"{labels.shape}"
            )

        result = []
        for label, mask in zip(label_tuples, masks):
            indices = np.where(mask)[0]
            measure = type(self)(
                nodes=self.nodes[indices],
                weights=self.weights[indices],
                support=self.support,
                invariance_group=None,
                exactness=None,
            )
            result.append(
                DiscreteMeasurePartition(
                    label=label, indices=indices, measure=measure,
                )
            )
        return tuple(result)

    # ------------------------------------------------------------------
    # Convenience
    # ------------------------------------------------------------------

    def with_metadata(
        self,
        *,
        invariance_group: "Realization | None" = None,
        exactness: "ExactnessClaim | None" = None,
    ) -> DiscreteMeasure:
        """Return a copy with optional metadata fields populated.

        Used by Issue 3 (symmetry tagging) and by quadrature-rule
        constructors that tag a measure after building it.

        The former ``degree_of_exactness: int`` parameter is **retired**,
        not renamed: it took a bare degree with no reference, so it was
        an API through which a half-claim could be attached to a rule
        after the fact — the exact state the exactness carve exists to
        make unspellable. `[M]` it had **zero** callers; every
        ``with_metadata`` call in the tree passes ``invariance_group``
        only.
        """
        return replace(
            self,
            invariance_group=(
                invariance_group
                if invariance_group is not None
                else self.invariance_group
            ),
            exactness=(
                exactness if exactness is not None else self.exactness
            ),
        )


# ---------------------------------------------------------------------------
# Partition entry (return type of DiscreteMeasure.partition_by)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class DiscreteMeasurePartition:  # concept: measure | role: component | kind: measure
    r"""One entry of a :meth:`DiscreteMeasure.partition_by` decomposition.

    Carries a partition label, the indices into the parent measure,
    and the restricted measure :math:`\mu_\lambda` on the same space.

    The label is a Python tuple — even for scalar labels it is wrapped
    as a length-1 tuple so partition-keyed dicts (e.g.
    ``Mapping[OctantLabel, SweepDependencyGraph]`` in the SN sweep)
    have uniform key shape regardless of label dimensionality.

    Attributes
    ----------
    label : tuple
        The predicate output for this partition. For a scalar-label
        predicate (e.g. integer index), a length-1 tuple
        ``(idx,)``. For a compound-label predicate (e.g. octant signs
        ``(sign_x, sign_y, sign_z)``), the full tuple.
    indices : np.ndarray
        Indices into the parent measure's ``nodes`` / ``weights``.
        Shape ``(N_part,)``, dtype ``int``.
    measure : DiscreteMeasure
        Restricted measure :math:`\mu_\lambda` on the same space as
        the parent. ``invariance_group`` and ``degree_of_exactness``
        are dropped (a partition typically breaks any invariance the
        parent had).
    """

    label: tuple
    indices: np.ndarray
    measure: DiscreteMeasure


def _to_python_scalar(v):
    """Convert a numpy scalar to a built-in int/float for tuple labels.

    Used internally by :meth:`DiscreteMeasure.partition_by` so the
    returned ``label`` tuples have stable Python types (suitable for
    dict keys).
    """
    if isinstance(v, np.integer):
        return int(v)
    if isinstance(v, np.floating):
        return float(v)
    return v


# ---------------------------------------------------------------------------
# Bundle measures (disintegration)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class BundleMeasure:  # concept: measure | role: twin | kind: measure
    r"""Disintegrated measure on a fibered space.

    A fibered space is a measurable space :math:`\mathcal{X}` equipped
    with a projection :math:`\pi : \mathcal{X} \to \mathcal{B}` to a
    base space :math:`\mathcal{B}`. By the disintegration theorem
    (Bourbaki 1969, Integration VI §3), under mild regularity any
    measure :math:`\mu` on :math:`\mathcal{X}` decomposes as

    .. math::
       :label: bundle-measure-disintegration

       \int_\mathcal{X} f \, d\mu
       \;=\; \int_\mathcal{B} \! \left[
           \int_{\pi^{-1}(b)} f \, d\mu_b
       \right] d\mu_\mathcal{B}(b),

    i.e. a base measure :math:`\mu_\mathcal{B}` on :math:`\mathcal{B}`
    plus, for each base point :math:`b`, a fiber measure :math:`\mu_b`
    on the fiber :math:`\pi^{-1}(b)`.

    For MoC ray-bundle quadratures (Wave 2 of the SN-reshape campaign)
    the base is the angular sphere (or a half-range thereof) and the
    fiber over each direction is the set of parallel rays through the
    geometry — a set whose discretisation depends on the direction.
    The fiber measures cannot be hoisted into a single product
    measure because their support varies with the base point.

    SN does not consume :class:`BundleMeasure` directly in the SN
    reshape campaign, but the abstraction is shipped in Phase 0 so
    MoC migration in Wave 2 does not have to revisit the primitives
    layer (per the design note in
    ``.claude/plans/sn_reshape.md`` Issue 2).

    Parameters
    ----------
    base : DiscreteMeasure
        Measure on the base space :math:`\mathcal{B}`.
    fiber_factory : callable
        Map sending each base node ``b`` (a single row of
        ``base.nodes``) to the fiber measure :math:`\mu_b` on
        :math:`\pi^{-1}(b)`. Called lazily — only when
        :meth:`integrate` is invoked or when explicit fiber
        materialisation is requested. Returns a
        :class:`DiscreteMeasure`.

    Notes
    -----

    The class is **frozen**. Composition operations (tensor product
    of bundles, concatenation across bases, …) are not implemented
    here — they are not needed by SN or MoC at Phase 0. Add them
    incrementally when a consumer needs them.
    """

    base: DiscreteMeasure
    fiber_factory: Callable[[np.ndarray], DiscreteMeasure]

    def integrate(
        self,
        f: Callable[[np.ndarray, np.ndarray], np.ndarray],
    ) -> np.ndarray:
        r"""Iterated integral against the disintegrated measure.

        Computes :math:`\int_\mathcal{B} \int_{\pi^{-1}(b)} f(b, x) \,
        d\mu_b(x) \, d\mu_\mathcal{B}(b)`. See
        :eq:`bundle-measure-disintegration`.

        Parameters
        ----------
        f : callable
            Two-argument test function ``f(base_node, fiber_node)``
            returning a scalar (or array). The base node is a single
            row of ``base.nodes`` (scalar if ``base.dim == 1``); the
            fiber node argument is the **full fiber-node array** for
            that base point — the function is expected to be
            vectorised over the fiber axis.

        Returns
        -------
        np.ndarray
            The iterated sum :math:`\sum_i w_i^B \sum_j w_{ij}^F
            f(b_i, x_{ij})`.
        """
        base_nodes = self.base.nodes
        is_1d = base_nodes.ndim == 1

        total: float | np.ndarray = 0.0
        for i, w_b in enumerate(self.base.weights):
            b = base_nodes[i] if is_1d else base_nodes[i]
            fiber = self.fiber_factory(b)
            inner = fiber.integrate(lambda x, b=b: f(b, x))
            total = total + w_b * inner
        return np.asarray(total)


def direction_refusal(label: str, stored: object, consumer: str) -> ValueError:
    r"""The one spelling of the refusal of a consumer that needs a measure on a direction set (:meth:`Quadrature.reading_of
    <orpheus.numerics.quadrature.directional.Quadrature.reading_of>`) and is handed another object: the message names the axis, the asker and what the axis stores (its class and, where it has one, its support)."""
    support = getattr(stored, "support", None)
    over = "" if support is None else f" over {support.name}"
    return ValueError(
        f"axis '{label}': {consumer} needs a discrete measure on a direction set (the sphere or an orbit space of it), "
        f"but the object this axis stores, minted through Axis.of_*, is a {type(stored).__name__}{over}. "
        f"Mint the axis via Axis.of_quadrature(quad) or Axis.of_measure(<a measure on the sphere>) so consumers can recover what the axis forgot."
    )


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------


__all__ = [
    "direction_refusal",
    "PolarInvariant",
    "BundleMeasure",
    "DiscreteMeasure",
    "DiscreteMeasurePartition",
    "FormedIndexSet",
    "Points",
    "WEIGHT_ATOL",
]


#: The edge of the points a measure's candidate groups are read from (:func:`_unfolded_points`).
#: SCOPE-BOUNDARY[candidate-points] machinery: candidate groups read from the orbits of a continuous group (its
#: invariants) instead of from points; ruling: the orchestrator, 2026-12-16, with the rulings on the orbit-space split,
#: on the maintainer's list of boundaries; revisit: a flat orbit space by a continuous group whose candidates are asked.
_CANDIDATE_POINTS_BOUNDARY = "SCOPE-BOUNDARY[candidate-points]"


def _unfolded_points(support: PointSpace, nodes: np.ndarray) -> np.ndarray:
    r"""The ambient points a candidate set is read from, by the support's own cases: on an orbit space by a FINITE group
    (the trivial one included), every image of every node's representative
    (:meth:`~orpheus.geometry.manifold.Quotient.representative`: the node carried onto the section when it is given as a
    point of the base, lifted when it is given in the chart; the unfolded support, the points the folded rule came
    from); on the sphere's orbit space by a continuous group, the orbit barycentres
    (:meth:`~orpheus.geometry.manifold.SphereQuotient.orbit_barycentres`; a circle's finite carrier is its centre on the
    axis); on a space that is no orbit space, the nodes.

    A flat orbit space by a continuous group has no such points, and is refused: the orbit mean of a circle loses its
    radius and a lattice orbit has no mean, so no point stands for the orbit (the boundary declared at
    ``_CANDIDATE_POINTS_BOUNDARY``)."""
    match support:
        case Quotient(by=group) if group.is_finite:
            return np.concatenate(group.generic_images(support.representative(nodes)))
        case SphereQuotient():
            return support.orbit_barycentres(nodes)
        case FlatQuotient():
            raise ValueError(
                f"{_CANDIDATE_POINTS_BOUNDARY}: no points to read candidate groups from on {support.name}: the orbit mean "
                f"does not identify the orbits of a continuous group on a flat base"
            )
        case Quotient():
            raise TypeError(f"{support.name} is no arm of the closed sum FlatQuotient | SphereQuotient | TrivialQuotient")
        case _:
            return np.asarray(nodes, dtype=float)
