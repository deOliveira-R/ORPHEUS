r"""The manifold a measure lives on and a basis is defined over.

A :class:`Manifold` is the *point set* — level 1 of the three-level stack
that :doc:`the theory page </theory/foundations/spaces>` describes:

.. code-block:: text

    level 1   the manifold M            S^2, [-1,1], R^d, M/H, M x N
    level 2   fields on it              L^2(M)          <- FunctionSpace
    level 3   coefficients              R^K             <- a Basis's shape

Until 2026-08 level 1 was ``Space = str`` — an opaque tag whose own
docstring called the entries *"recommendations, not constraints"*.  Three
consequences, all measured, and all of them the reason this type exists:

* **Nothing could be refused.**  A 1-D quadrature could declare its nodes
  live on :math:`S^2` while supplying :math:`\mu_y = \mu_z = 0`, which is
  not a point of the sphere.  That forgery is the first link of
  **ERR-080** — a live wrong-answer defect in :math:`P_L` scattering.
  (Plain text, not a ``:ref:``: `[M]` the ``error-entry`` directive emits a
  ``container`` + ``rubric`` and **no** ``nodes.target``, so there is no
  label to resolve — ``vv-error-ERR-080`` occurs nowhere else in ``docs/``
  or ``orpheus/``.  Every one of the ~150 ERR citations in ``orpheus/`` is
  plain text for the same reason.)  :meth:`Manifold.contains` refuses it at
  construction, three hops before the symptom.
* **The algebra ran as string concatenation.**  ``f"{a} x {b}"`` was the
  product, ``f"{a}/{H.name}"`` the quotient, ``f"phi_*({a})"`` the
  pushforward codomain.  Those are :meth:`__mul__`, :meth:`quotient` and a
  :class:`ManifoldMap`'s codomain; the interpolation *was* the operation,
  unnamed.
* **The vocabulary drifted.**  ``'S^2/<sigma_y>'`` and ``'S^2/sigma_y'``
  both shipped, naming one quotient and unequal under ``==``.

The type is a **closed sum**: a small frozen variant set, with the
operations every manifold answers (:attr:`dim`, :attr:`ambient_dim`,
:meth:`contains`, :meth:`__mul__`, :attr:`name`) on the base, and the operations only a
*quotient* can answer on :class:`Quotient` alone.  A sphere has no syzygy
ideal, and under this shape it cannot be asked for one.

⚠ **The import direction is** ``manifold -> symmetry`` **, at module scope,
since R2 of #434 (2026-09-03).**  A :class:`Quotient` is a manifold and a
group, so this module imports :class:`~orpheus.geometry.symmetry.Realization`
like any other dependency (and, since layer DAG WP-B of 2026-10-22, the axis
table from :mod:`orpheus.geometry.coord`, its one home); ``symmetry`` imports
only :mod:`orpheus.geometry.transformation`, the axis table and the roots of
unity.  Until R2 the direction ran the other
way — ``symmetry`` held the invariance kernel and therefore imported
``measure``, which imports this module, so a module-scope ``manifold ->
symmetry`` edge closed a cycle and the group could be referenced here only
under ``TYPE_CHECKING``, ten of its members duck-typed (`[M]` by AST on a
``group`` / ``.by`` receiver, 24 sites — the count has been published as three,
seven and nine under narrower predicates).  From R2 the kernel lived in an
``invariance`` module that ``measure`` imported and that imported ``measure``
back; since S5 of the numerics untangling (2026-10-19) invariance is the
measure's own composition of its pushforward with its support's
:meth:`GSpace.action`, and no such module exists.  This module imports
nothing from the measure layer, at any scope: it says which point set a
measure lives on, and the measure a degree of exactness on an orbit space is
AGAINST (the pushforward of the base's Lebesgue measure) is the measure
layer's answer,
:func:`~orpheus.numerics.generating_measure.pushforward_reference`.

Why a closed sum rather than a polymorphic hierarchy: the members are
stable (about a dozen, and every new orbit space is another *instance* of
:class:`Quotient`, not another class) while the operations keep growing.
The deciding evidence is that every datum an orbit space derives from its base
and its group (the section, the two maps, the orbit volume, the isotropy, the
invariant presentation) belongs to :class:`Quotient` alone — on a hierarchy they
would sit on the base returning ``None`` for every non-quotient, which is
the tax :attr:`Realization.mirror_axis` already pays and which
``directional.py`` already branches on.

One intermediate layer is real and is typed: :class:`GSpace`, the members a
group of rigid motions acts on, carrying :meth:`GSpace.action` by one law,
:math:`g` acts iff :math:`g(M) = M`, and the one door to their orbit spaces,
:meth:`GSpace.quotient`.  It has two kinds: a :class:`PointSpace`, whose
elements are points of the space the motions act on or orbits of them
(:class:`Sphere`, :class:`Ball`, :class:`Circle`, :class:`Interval`,
:class:`RealSpace`, :class:`Quotient`), and the oriented lines
(:class:`OrientedLines`), whose elements are lines.  It is the same
rule the base states for quotients — an operation lives on the families that
answer it — applied to the action: an energy-group index set has no action,
and asking it for one is a type error rather than a zero-padded answer.

**The members live in two modules** (layer DAG WP-B, 2026-10-22, ruling 8 of
``.claude/plans/layer_dag.md``).  The base and every geometric member are this
module, in geometry: a point set and the rigid motions acting on it are
statements about the domain, which numerics (measures, quadratures, bases)
imports.  The two finite index sets, :class:`~orpheus.numerics.index_set.IndexSet`
and :class:`~orpheus.numerics.index_set.EnergyGroups`, are the support of a
counting measure and stay in numerics (:mod:`orpheus.numerics.index_set`), which
subclasses this base across the boundary, the allowed direction.  This module
names neither: each member answers :attr:`Manifold.ambient_dim` itself, where
until WP-B a module-level ``match`` named every member, the index sets included.
Until 2026-10-22 this module was ``orpheus/numerics/manifold.py``.
"""

from __future__ import annotations

import functools
from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from collections.abc import Callable
from typing import Any, Generic, Protocol, TypeVar, cast

import numpy as np
from numpy.typing import ArrayLike, NDArray

from orpheus.geometry.coord import AXIS_INDEX, AXIS_NAMES
from orpheus.geometry.face import Face
from orpheus.geometry.orbit_volume import OrbitVolume
from orpheus.geometry.coord import AngularChart
from orpheus.geometry.spatial_group import Section
from orpheus.geometry.symmetry import (
    AxisRotation,
    CoordinateSubspace,
    FullRotation,
    Lattice,
    NoRotation,
    Realization,
    Rotation,
    _exp_twist,
    scaled_norm,
)

from orpheus.geometry.line import Line
from orpheus.geometry.transformation import RigidMotion

__all__ = [
    "Manifold",
    "GSpace",
    "PointSpace",
    "Refusal",
    "OutOfDimension",
    "DoesNotMap",
    "DoesNotNormalise",
    "Ball",
    "FundamentalDomain",
    "Sphere",
    "Circle",
    "Interval",
    "RealSpace",
    "Product",
    "Point",
    "OrbitSpace",
    "Quotient",
    "FlatQuotient",
    "SphereQuotient",
    "TrivialQuotient",
    "OrientedLines",
    "LineQuotient",
    "LineFibre",
    "ImpactAxes",
    "ORIENTED_LINES",
    "SPHERE",
    "CIRCLE",
    "COSINE_INTERVAL",
    "HALF_LINE",
    "REAL_LINE",
    "POINT",
    "ManifoldMap",
    "archimedes",
    "quotient_onto",
]

#: Tolerance for :meth:`Manifold.contains` on a curved manifold.  A node
#: set is admitted when it satisfies the defining equation to this
#: absolute tolerance.  Chosen to match the construction quality of the
#: shipped quadrature rules, whose nodes are exact to a few ULP; it is
#: NOT a physics tolerance and no caller should widen it to make a
#: measure fit.
_MEMBERSHIP_ATOL = 1e-12


@dataclass(frozen=True)
class Manifold(ABC):  # concept: manifold | role: head | kind: set
    r"""The point set a measure is supported on — the closed sum's base.

    Only the operations **every** manifold answers live here.  Anything a
    particular family alone can answer belongs on that family, so that
    asking a sphere for a quotient's syzygy ideal is a type error rather
    than a ``None``.

    Subclassing outside this module and :mod:`orpheus.numerics.index_set`
    (the finite index sets) is not supported: the set is closed
    so that a new operation can be checked against every member.
    """

    @property
    def is_direction_set(self) -> bool:
        r"""Whether the points of this manifold are directions: the sphere, and an orbit space of the sphere (:class:`Sphere`, :class:`SphereQuotient`); no other support is.

        The one predicate of "the points lie on a direction set". Every reader that asks it (the angular readers of the sweep, the trace's door, the harmonic frame, the phase of a measure) calls
        this property and none re-spells it as a test on the support's class.
        """
        return False

    @property
    @abstractmethod
    def dim(self) -> int:
        """Topological dimension of the manifold."""
        ...

    @property
    @abstractmethod
    def ambient_dim(self) -> int:
        r"""Ambient coordinate count: how many columns a point of this manifold occupies.

        The *embedding* width, distinct from :attr:`dim` (the *topological*
        dimension): :class:`Sphere` is a 2-manifold carried in 3 columns, and
        :class:`~orpheus.numerics.index_set.EnergyGroups` is 0-dimensional
        carried in 1. Both numbers are real and neither derives from the other,
        which is why this is a separate question rather than an arithmetic on
        :attr:`dim`.

        Abstract, so every member answers it: a member that forgets it cannot be
        instantiated. The laws: additive on :class:`Product`, the base's on
        :class:`FundamentalDomain`, the realization's on :class:`Quotient`.
        Until layer DAG WP-B (2026-10-22) this was a module-level ``match``
        naming every member, the index sets included; that match was the one
        place the geometric members named the numerics ones, and the property
        dissolved it (ruling 8 of ``.claude/plans/layer_dag.md``).
        """
        ...

    @property
    @abstractmethod
    def name(self) -> str:
        """Display name, used in messages and in space names.

        The names reproduce the retired ``SPACE_*`` string tags exactly,
        so the migration off ``Space = str`` does not silently re-word
        any message a test pins.
        """
        ...

    @abstractmethod
    def contains(self, points: ArrayLike) -> bool:
        r"""``True`` iff every row of ``points`` is a point OF this manifold.

        This is the predicate that makes a support claim falsifiable.  A
        measure whose nodes fail it is not a measure on this manifold,
        whatever its tag says.

        Parameters
        ----------
        points
            ``(n, d)`` array of candidate points, or ``(n,)`` for a
            1-dimensional ambient space.

        Notes
        -----
        The check is on the AMBIENT coordinates, so it catches the
        ERR-080 class directly: a 1-D quadrature's ordinates
        :math:`(\mu, 0, 0)` satisfy :math:`\|\Omega\| = 1` only at
        :math:`\mu = \pm 1`, so :class:`Sphere` refuses them.
        """
        ...

    def __mul__(self, other: object) -> "Product":
        r"""The product manifold :math:`M \times N`.

        Replaces ``new_space = f"{self.support} x {other.support}"``.
        """
        if not isinstance(other, Manifold):
            return NotImplemented
        return Product(self, other)

    def coordinates(self, points: ArrayLike) -> NDArray:
        """The point identity: two points of this manifold are one point iff
        these coordinates agree.

        The points themselves, except on a :class:`Quotient`, where two
        representatives of one orbit are one point.  On every manifold, not
        only a :class:`GSpace`: relabelling two measures needs no group (the
        user's ruling of 2026-10-19, amending ruling 43)."""
        return np.asarray(points, dtype=float)

    def _as_points(self, points: ArrayLike, ambient: int) -> NDArray:
        """Coerce ``points`` to ``(n, ambient)``, or raise saying why not."""
        arr = np.atleast_1d(np.asarray(points, dtype=float))
        if ambient == 1 and arr.ndim == 1:
            arr = arr[:, None]
        if arr.ndim != 2 or arr.shape[1] != ambient:
            raise ValueError(
                f"{self.name}.contains expects points of ambient dimension "
                f"{ambient} — an (n, {ambient}) array"
                f"{' or an (n,) array' if ambient == 1 else ''}; got shape "
                f"{arr.shape}."
            )
        return arr


@dataclass(frozen=True)
class GSpace(Manifold):  # concept: manifold | role: arm | kind: set
    r"""A manifold a group of rigid motions acts on — a :math:`G`-space, :math:`G \le E(d)`.

    **One law**: a motion :math:`g` acts on :math:`M` iff :math:`g(M) = M`, and the action is
    then :math:`x \mapsto g(x)`, :math:`M \to M`.  :meth:`action` states it once; each family answers the three things
    only it knows: the :math:`d` of the motions it is acted on by (:attr:`acting_dimension`), whether :math:`g` preserves
    the data that define it (:meth:`_refusal`), and how :math:`g` moves an element (:meth:`_image_map`).  Its orbit space
    under a group is :meth:`quotient`, the one door to the concept ``orbit``: it answers an :class:`OrbitSpace`, and each
    kind of G-space narrows the type it returns.

    Two kinds are in the closed sum, told apart by what an element is.  A :class:`PointSpace` has for elements the points
    of the :math:`\mathbb{R}^d` the motions act on, or orbits of such points: its acting dimension is its ambient width,
    and the motion moves an element as a point.  The oriented lines (:class:`OrientedLines`) have lines for elements: six columns
    acted on by the motions of :math:`\mathbb{R}^3`, a line moved by moving its direction and its foot, and no position
    in :math:`\mathbb{R}^3`.  A member that has no meaning on one kind lives on the other, never as a refusal.
    """

    @abstractmethod
    def quotient(self, group: Realization) -> "OrbitSpace[Any]":
        r"""The orbit space :math:`M/G`, an :class:`OrbitSpace`: a :class:`Quotient` of a :class:`PointSpace`, a
        :class:`LineQuotient` of the oriented lines."""

    @property
    @abstractmethod
    def acting_dimension(self) -> int:
        """The :math:`d` of the rigid motions in :math:`E(d)` asked to act here."""

    @abstractmethod
    def _refusal(self, motion: "RigidMotion") -> "DoesNotMap | DoesNotNormalise | None":
        """The family's own law: why ``motion`` does not map this manifold onto
        itself, or ``None``.

        Called by :meth:`refusal` with a motion of :attr:`acting_dimension`
        only.  Every family answers :class:`DoesNotMap`; a quotient also
        answers :class:`DoesNotNormalise`.
        """
        ...

    def refusal(self, motion: "RigidMotion") -> "Refusal | None":
        r"""Why ``motion`` does not act on this manifold, or ``None`` if it does
        — the one door to the law, as a VALUE.

        A typed value rather than an exception, so a caller that turns "this
        motion is no symmetry here" into ``None`` branches on the KIND and
        cannot swallow an unrelated error (an ``except ValueError`` around
        :meth:`action` would read an internal bug as "not a symmetry").  The kinds are a closed sum:
        :class:`OutOfDimension`, :class:`DoesNotMap`, :class:`DoesNotNormalise`.
        """
        if motion.dimension != self.acting_dimension:
            return OutOfDimension(
                f"{motion!r} does not act on {self.name}: it is a motion of "
                f"R^{motion.dimension}, and {self.name} is acted on by the "
                f"motions of R^{self.acting_dimension}."
            )
        return self._refusal(motion)

    @abstractmethod
    def _image_map(self, motion: "RigidMotion") -> Callable[[NDArray], NDArray]:
        """The action's ``apply``: how ``motion`` moves the elements, shape kept."""

    def action(self, motion: "RigidMotion") -> ManifoldMap:
        r"""The action of ``motion`` on this manifold, :math:`x \mapsto g(x)`,
        as the typed arrow :math:`M \to M`.

        Raises
        ------
        ValueError
            With the :meth:`refusal`'s message: ``does not act`` (the motion is
            not one of :math:`E(d)` for this manifold's
            :attr:`acting_dimension`), ``does not map`` (it does not carry the
            manifold onto itself), ``normalise`` (on a quotient, it does not
            normalise the group spent there).
        """
        refusal = self.refusal(motion)
        if refusal is not None:
            raise ValueError(refusal.message)
        return ManifoldMap(domain=self, codomain=self, apply=self._image_map(motion))


_Arm = TypeVar("_Arm", bound="Quotient", covariant=True)


class _NamesArm(Protocol[_Arm]):  # concept: orbit | role: interface | kind: set
    """A base that names the arm of its orbit spaces (:meth:`PointSpace._arm`): the one table of the arms, read by the
    door at run time and by the type of :meth:`PointSpace.quotient` for the type checker."""

    def _arm(self) -> "type[_Arm]": ...


@dataclass(frozen=True)
class PointSpace(GSpace):  # concept: manifold | role: arm | kind: set
    r"""A G-space whose elements are points of the :math:`\mathbb{R}^d` the motions act on, or orbits of such points.

    An invariance question ("does :math:`g` permute these atoms?") is asked of
    a measure ON its support, so the support must say how :math:`g` moves its
    points and where each point sits.  The families that can say it are the members of this class:
    :class:`Sphere`, :class:`Ball`, :class:`Circle`, :class:`Interval`,
    :class:`RealSpace` and :class:`Quotient`.
    :class:`~orpheus.numerics.index_set.EnergyGroups`,
    :class:`~orpheus.numerics.index_set.IndexSet`, :class:`Point`, :class:`Product` and
    :class:`FundamentalDomain` are not G-spaces and carry no :meth:`action` at all — asking a group index set how a
    reflection moves it is a type error, not a ``None``: a support asked on
    :math:`\mathbb{R}^3/\{e\}` after zero-padding its nodes answers for the padding's
    columns, not for itself.

    Each family answers the law of :class:`GSpace` by the data that define it:

    =====================  ==================================  =========================
    family                 defining data                       :math:`g(M) = M` iff
    =====================  ==================================  =========================
    Sphere, Ball, Circle   centred at the origin               :math:`g` fixes the origin
    RealSpace(d)           all of :math:`\mathbb{R}^d`          always (:math:`E(d)`)
    Interval [a, b]        the endpoint set :math:`\{a, b\}`   :math:`g` permutes it
    Quotient M/H           the base and :math:`H`              the base's law, and
                                                               :math:`g H g^{-1} = H`
    =====================  ==================================  =========================

    There is no special case: the polar mirror :math:`\mu \to -\mu` of
    ``COSINE_INTERVAL`` is the Interval law's answer at :math:`a + b = 0`
    (:math:`x \mapsto a + b - x`), and on :math:`[0, 1]` the same law admits
    :math:`x \mapsto 1 - x`.  What is special about :math:`[-1, 1]` is that it
    is the chart of :math:`S^2/O(2)_x`, where :math:`\mu \to -\mu` is the
    action :math:`\sigma_x` induces on the quotient — a fact a gate checks
    (the polar mirror spelled twice must agree), never a branch.

    Two readings of a point accompany the action:

    * :attr:`acting_dimension` — the :math:`d` of the motions in :math:`E(d)`
      that are asked to act: the base's ambient width on a quotient (its
      points are acted on through the base), the manifold's own elsewhere;
    * :meth:`~Manifold.coordinates` — the point identity, inherited from
      :class:`Manifold` (every manifold has one; a quotient overrides it).

    Where an orbit sits in the space the motions act on is not a reading every point space has: the orbit mean
    identifies the orbits only on some (:attr:`SphereQuotient.barycentre`), and the points a measure's candidate groups
    are read from are :func:`~orpheus.numerics.measure._unfolded_points`'s question.
    """

    def quotient(self: "_NamesArm[_Arm]", group: Realization) -> "_Arm":
        r"""The orbit space :math:`M/H`: the arm this base names (:meth:`_arm`), built on ``(self, group)``, interned; its
        type is read off the same answer (:class:`_NamesArm`), so the type checker and the door read one table.

        On a G-space only: an orbit space is the set of orbits of a group
        ACTING on the manifold, and a manifold no rigid motion acts on has
        none.

        An orbit space is its base and its group: every datum it answers is
        derived from the pair (:class:`Quotient`).  One law admits a group on
        a flat base :math:`\mathbb{R}^d` and on the sphere alike: the base
        maps itself onto itself under each of the group's generators (the
        sphere refuses a motion that moves its centre), the group is its own
        stabiliser and has a section (:meth:`Section.of
        <orpheus.geometry.spatial_group.Section.of>` answers).  The sphere's
        15 orbit spaces with a coordinate section are the law's; what stays
        hand-written is the invariant presentation of 7 of them, and the
        engine that would derive the rest is **deferred, not refused**.

        Raises
        ------
        ValueError
            When the group is not a group of the motions of :math:`\mathbb{R}^d` the base is acted on by
            (:func:`_assert_group_dimension`; the base's own trivial group is ``Realization.trivial(d)``).  When the
            group has no section: :meth:`Section.of
            <orpheus.geometry.spatial_group.Section.of>`'s refusal, whose tag
            names the declared scope boundary it meets (an
            affine Weyl group, a Weyl group not generated by reflections, an
            oblique section), prefixed with the orbit space's name.  When a sphere's group has a
            translation, a lattice or a shift.  When ``group`` is not the orbit
            space's STABILISER
            (:attr:`~orpheus.geometry.symmetry.Realization.orbit_stabiliser`)
            — the largest subgroup with its orbits.  A smaller orbit-equivalent
            group names the same point set, so it is not a second entry
            but a second spelling, and it is refused with the theorem
            (``SPHERE.quotient(Realization.so2("x"))`` is refused naming
            ``O2("x")``).  And when ``self`` is already an orbit space and
            ``group`` lies in the group it spent: such a group acts TRIVIALLY
            here, the quotient is the identity, and ``S^2/sigma_y/sigma_y``
            would be a second spelling of ``S^2/sigma_y``, refused naming the
            orbit space the caller already has.
        NotImplementedError
            When the base is neither a sphere nor flat (an orbit space of an
            orbit space, a circle, an interval, a ball) and the group is not
            the trivial one: no orbit-space engine reads such a base.  The
            trivial group's orbit space is answered on every base (its section
            is the whole ambient space, with no wall).

        Notes
        -----
        Interned on ``(self, group)``: a quotient is built ONCE, and every
        slab quadrature carries one, so a derivation per rule construction
        would put ~6 ms of SymPy on the path of every slab solve (the
        invariant presentation, built on demand, is the part that costs). Every :class:`Manifold` is a frozen
        value type and hashable, which is what the intern requires. The
        returned object is shared, which is safe for the same reason.
        """
        return cast("_Arm", _interned_quotient(cast("PointSpace", self), group))

    def _arm(self) -> "type[Quotient]":
        r"""The arm of :class:`Quotient` this base's orbit spaces are, named once: :class:`TrivialQuotient` on a base no
        orbit-space engine reads (a circle, an interval, a ball), where only :math:`M/\{e\}` is derived.  A flat base
        answers :class:`FlatQuotient`, the sphere :class:`SphereQuotient`, and an orbit space the abstract head
        :class:`Quotient` (:meth:`Quotient._arm`).  The head admits a base under an arm iff the arm the base names is the
        class being built (:meth:`Quotient._admission`)."""
        return TrivialQuotient

    def _orbit_space(self, group: Realization) -> "Quotient":
        r"""The orbit space this base has under ``group``: the arm the base names (:meth:`_arm`), built from the base and
        the group; the arm's admission refuses what it derives no orbit space for."""
        return self._arm()(self, group)

    def _generic_probe(self) -> NDArray:
        """A set of generic points of this base, where the base writes one (the sphere, a flat base); else the refusal."""
        raise NotImplementedError(
            f"Quotient.descending_slots: no default probe set for a "
            f"quotient of {self.name}; pass generic base points "
            f"as probe=."
        )

    @property
    def acting_dimension(self) -> int:
        """The manifold's own ambient width: its points are points of the space the motions act on."""
        return self.ambient_dim

    def _image_map(self, motion: "RigidMotion") -> Callable[[NDArray], NDArray]:
        """The motion on the points, shape kept."""
        return functools.partial(_apply_motion, motion)


def _apply_motion(motion: "RigidMotion", points: NDArray) -> NDArray:
    """``motion`` on ``points``, keeping an ``(n,)`` interval array ``(n,)``.

    Module-level, partially applied, so the arrow is picklable (as
    :func:`_act_through` is)."""
    arr = np.asarray(points, dtype=float)
    if arr.ndim == 1:
        return motion.on_points(arr[:, None])[:, 0]
    return motion.on_points(arr)


@dataclass(frozen=True)
class Refusal:  # concept: manifold | role: annex | kind: record
    """Why a rigid motion does not act on a :class:`GSpace` — a closed sum of
    three kinds, each carrying the message :meth:`GSpace.action` raises."""

    message: str


@dataclass(frozen=True)
class OutOfDimension(Refusal):  # concept: manifold | role: annex | kind: record
    """The motion is not one of :math:`E(d)` for the space's acting dimension."""


@dataclass(frozen=True)
class DoesNotMap(Refusal):  # concept: manifold | role: annex | kind: record
    r"""The motion does not carry the manifold onto itself: :math:`g(M) \ne M`."""


@dataclass(frozen=True)
class DoesNotNormalise(Refusal):  # concept: manifold | role: annex | kind: record
    r"""On an orbit space :math:`M/H`: the motion does not normalise :math:`H`,
    so :math:`[p] \mapsto [g p]` is not a function of the orbit."""


def _origin_refusal(manifold: Manifold, motion: "RigidMotion") -> DoesNotMap | None:
    """The centred families' law: :math:`g(M) = M` iff :math:`g` fixes the origin."""
    if np.all(np.abs(motion.translation) <= _MEMBERSHIP_ATOL):
        return None
    return DoesNotMap(
        f"{motion!r} does not map {manifold.name} onto itself: it moves the "
        f"centre to {np.asarray(motion.translation).tolist()}. Only the motions "
        f"fixing the origin, O({motion.dimension}), carry {manifold.name} onto itself."
    )


# ---------------------------------------------------------------------------
# Curved members — the defining equation IS the membership predicate
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Sphere(PointSpace):  # concept: manifold | role: arm | kind: set
    r""":math:`S^2 = \{\Omega \in \mathbb{R}^3 : \|\Omega\| = 1\}`."""

    @property
    def is_direction_set(self) -> bool:
        return True

    @property
    def dim(self) -> int:
        return 2

    @property
    def ambient_dim(self) -> int:
        return 3

    @property
    def name(self) -> str:
        return "S^2"

    def contains(self, points: ArrayLike) -> bool:
        arr = self._as_points(points, 3)
        return bool(
            np.all(
                np.abs(np.linalg.norm(arr, axis=1) - 1.0) <= _MEMBERSHIP_ATOL
            )
        )


    def _refusal(self, motion: "RigidMotion") -> DoesNotMap | None:
        return _origin_refusal(self, motion)

    def _arm(self) -> "type[SphereQuotient]":
        """:class:`SphereQuotient`, for every group: the sphere is the level set of the flat orbit space under any."""
        return SphereQuotient

    def _generic_probe(self) -> NDArray:
        return _GENERIC_SPHERE_PROBE


@dataclass(frozen=True)
class Circle(PointSpace):  # concept: manifold | role: arm | kind: set
    r""":math:`S^1 = \{u \in \mathbb{R}^2 : \|u\| = 1\}`.

    The circle names the MANIFOLD, not a chart of it — the tag was
    ``"[0,2pi)"`` until 2026-08-02, which asserted a coordinate.  Its
    nodes are the roots of unity as POINTS, because only in that
    representation is an on-axis node exactly ``0.0``.
    """

    @property
    def dim(self) -> int:
        return 1

    @property
    def ambient_dim(self) -> int:
        return 2

    @property
    def name(self) -> str:
        return "S^1"

    def contains(self, points: ArrayLike) -> bool:
        arr = self._as_points(points, 2)
        return bool(
            np.all(
                np.abs(np.linalg.norm(arr, axis=1) - 1.0) <= _MEMBERSHIP_ATOL
            )
        )


    def _refusal(self, motion: "RigidMotion") -> DoesNotMap | None:
        return _origin_refusal(self, motion)


# ---------------------------------------------------------------------------
# Flat members
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Interval(PointSpace):  # concept: manifold | role: arm | kind: set
    r"""The real interval :math:`[a, b]`, endpoints included.

    One family, not three tags: the retired ``SPACE_INTERVAL_M11``,
    ``SPACE_INTERVAL_01``, ``SPACE_HALF_LINE`` and ``SPACE_R`` are four
    MEMBERS of it — which is what ``generating_measure.py``'s
    ``support=f"[{a},{b}]"`` was already saying, one interpolation at a
    time.
    """

    a: float
    b: float

    def __post_init__(self) -> None:
        if not self.a < self.b:
            raise ValueError(
                f"Interval requires a < b; got a={self.a!r}, b={self.b!r}. "
                f"A degenerate interval is a point, not a 1-manifold."
            )

    @property
    def dim(self) -> int:
        return 1

    @property
    def ambient_dim(self) -> int:
        return 1

    @property
    def name(self) -> str:
        # Reproduce the retired tags verbatim so no pinned message moves.
        if self.a == -np.inf and self.b == np.inf:
            return "R"
        if self.a == 0.0 and self.b == np.inf:
            return "[0,inf)"
        return f"[{_fmt(self.a)},{_fmt(self.b)}]"

    def contains(self, points: ArrayLike) -> bool:
        arr = self._as_points(points, 1)[:, 0]
        # Finiteness is a SEPARATE condition from the bounds: on an
        # unbounded interval `inf <= inf` holds, and infinity is not a
        # point of R.  A NaN fails every comparison and so is refused
        # by the bounds anyway; asserting finiteness says why.
        return bool(
            np.all(np.isfinite(arr))
            and np.all(arr >= self.a - _MEMBERSHIP_ATOL)
            and np.all(arr <= self.b + _MEMBERSHIP_ATOL)
        )


    def _refusal(self, motion: "RigidMotion") -> DoesNotMap | None:
        r""":math:`g([a, b]) = [a, b]` iff :math:`g` permutes the endpoint set
        :math:`\{a, b\}`: the identity always, :math:`x \mapsto a + b - x`
        on a bounded interval, every motion on :math:`\mathbb{R}`, only the
        identity on a half-line.  The endpoints may be infinite; ``g(±inf)``
        is read off the affine map, as the image interval's own ends."""
        q = float(motion.linear[0, 0])
        t = float(motion.translation[0])
        lo, hi = sorted((q * self.a + t, q * self.b + t))
        if np.isclose(lo, self.a, rtol=0.0, atol=_MEMBERSHIP_ATOL) and np.isclose(
            hi, self.b, rtol=0.0, atol=_MEMBERSHIP_ATOL
        ):
            return None
        return DoesNotMap(
            f"{motion!r} does not map {self.name} onto itself: it carries it "
            f"onto [{_fmt(lo)},{_fmt(hi)}]. A motion acts on an interval iff it "
            f"permutes the endpoints {{{_fmt(self.a)}, {_fmt(self.b)}}}."
        )


@dataclass(frozen=True)
class RealSpace(PointSpace):  # concept: manifold | role: arm | kind: set
    r""":math:`\mathbb{R}^d` — the spatial manifold, indexed by ``d``.

    Replaces the interpolated ``support=f"spatial_R{ndim}"``.
    """

    d: int

    def __post_init__(self) -> None:
        if self.d < 1:
            raise ValueError(
                f"RealSpace requires d >= 1; got d={self.d!r}."
            )

    @property
    def dim(self) -> int:
        return self.d

    @property
    def ambient_dim(self) -> int:
        return self.d

    @property
    def name(self) -> str:
        return f"spatial_R{self.d}"

    def contains(self, points: ArrayLike) -> bool:
        arr = self._as_points(points, self.d)
        return bool(np.all(np.isfinite(arr)))


    def _refusal(self, motion: "RigidMotion") -> DoesNotMap | None:
        r"""Every motion of :math:`E(d)` maps :math:`\mathbb{R}^d` onto itself."""
        return None

    def _arm(self) -> "type[FlatQuotient]":
        """:class:`FlatQuotient` for every group, the trivial one included: a flat base has a section for each."""
        return FlatQuotient

    def _generic_probe(self) -> NDArray:
        r"""A SET of generic points of :math:`\mathbb{R}^d`, over which the generic orbit dimension is the MAXIMUM (orbit
        dimension is upper semicontinuous: it drops only on the singular stratum, so the largest orbit in a probe set is
        the generic one).  `[M]` 2026-09-03 (elegance review): with ONE probe row placed on the axis, a single-point
        spelling of the law inverted it; the maximum over the set is what makes "generic" a computation rather than a
        claim about a seeded draw.  Read by :attr:`FlatQuotient.orbit_volume` and by the descent probe
        (:meth:`Quotient.descending_slots`)."""
        v = np.random.default_rng(20260903).normal(size=(4, self.d))
        return v / (2.0 * np.linalg.norm(v, axis=1)[:, None])


# ---------------------------------------------------------------------------
# Recursive members
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Product(Manifold):  # concept: manifold | role: arm | kind: set
    r""":math:`M \times N`, with coordinates concatenated in that order."""

    left: Manifold
    right: Manifold

    @property
    def dim(self) -> int:
        return self.left.dim + self.right.dim

    @property
    def ambient_dim(self) -> int:
        """Additive: the factors' columns, concatenated."""
        return self.left.ambient_dim + self.right.ambient_dim

    @property
    def name(self) -> str:
        return f"{self.left.name} × {self.right.name}"

    def contains(self, points: ArrayLike) -> bool:
        arr = np.atleast_2d(np.asarray(points, dtype=float))
        split = self.left.ambient_dim
        if arr.shape[1] != split + self.right.ambient_dim:
            raise ValueError(
                f"{self.name}.contains expects ambient dimension "
                f"{split + self.right.ambient_dim}; got shape {arr.shape}."
            )
        return self.left.contains(arr[:, :split]) and self.right.contains(
            arr[:, split:]
        )


@dataclass(frozen=True)
class Ball(PointSpace):  # concept: manifold | role: arm | kind: set
    r"""The closed unit ball :math:`D^d = \{p \in \mathbb{R}^d : \|p\| \le 1\}`.

    Minted 2026-08-31 because the derivation demanded it: ``S^2/sigma_y``
    IS the closed 2-disk in invariant coordinates, and no shipped member
    could say so.  ``Product(COSINE_INTERVAL, COSINE_INTERVAL)`` is the
    bounding SQUARE, and the discriminator is measured — ``(0.9, 0.9)``
    is in the square and not in the disk, and it corresponds to NO
    direction, since ``eta^2 + mu^2 = 1.62 > 1`` forces ``xi^2 < 0``.
    """

    d: int

    @property
    def dim(self) -> int:
        return self.d

    @property
    def ambient_dim(self) -> int:
        return self.d

    @property
    def name(self) -> str:
        return f"D^{self.d}"

    def contains(self, points: ArrayLike) -> bool:
        arr = self._as_points(points, self.d)
        return bool(
            np.all(np.isfinite(arr))
            and np.all(
                np.sum(arr * arr, axis=1) <= 1.0 + _MEMBERSHIP_ATOL
            )
        )


    def _refusal(self, motion: "RigidMotion") -> DoesNotMap | None:
        return _origin_refusal(self, motion)


@dataclass(frozen=True)
class Point(Manifold):  # concept: manifold | role: arm | kind: set
    r"""The one-point manifold: dimension 0, carried in 0 coordinates.

    The orbit space of a group acting TRANSITIVELY is a point: :math:`O(3)`
    carries any direction onto any other, so :math:`S^2/O(3)` has one orbit
    (:func:`_sphere_mod_o3`). It is the angular domain of a method that
    integrates direction away analytically: collision probability's
    isotropic angular domain is this point (#440).

    Zero coordinates, not one: a chart of an orbit space reads the
    invariants that SURVIVE the base's own ideal, and on :math:`S^2` the one
    :math:`O(3)` invariant, :math:`x^2 + y^2 + z^2`, is the constant 1, so
    none survives. A point is therefore an ``(n, 0)`` array, and every such
    row is the point.

    Not a finite index set (:class:`~orpheus.numerics.index_set.IndexSet`):
    that is a labelled set of degree-of-freedom indices, carried in one
    column, with no geometry; this is a point of space.
    """

    @property
    def dim(self) -> int:
        return 0

    @property
    def ambient_dim(self) -> int:
        return 0

    @property
    def name(self) -> str:
        return "point"

    def contains(self, points: ArrayLike) -> bool:
        self._as_points(points, 0)
        return True


@dataclass(frozen=True)
class FundamentalDomain(Manifold):  # concept: orbit | role: part | kind: set
    r"""A strict fundamental domain of :math:`H` acting on ``base`` — the
    IMAGE of a section of :math:`M \to M/H`, in the BASE's coordinates.

    Cut from ``base`` by closed half-spaces
    :math:`\langle p, n_i \rangle \ge 0`.  One normal cuts a half-space;
    an antipodal PAIR :math:`\{n, -n\}` cuts the hyperplane
    :math:`\langle p, n \rangle = 0`, so equalities need no second slot —
    which is why one tuple expresses both the :math:`\sigma_y` hemisphere
    and the :math:`SO(2)` half-meridian.

    ⭐ **This is the OTHER half of a quotient, and the tree has always
    needed it.**  :meth:`~orpheus.numerics.measure.DiscreteMeasure.quotient`
    computes orbit representatives and then keeps ``nodes[representative]``
    — a SELECTION, applying no chart — so every measure it emits carries
    the base's ambient columns.  A chart codomain
    (:attr:`Quotient.realization`) cannot validate those points; only a
    fundamental domain can.

    ⛔ **The inequalities must be CLOSED.**  ``[M]`` the cylindrical march
    seeds a level at :math:`\xi = 0` exactly — on the stratum — so a strict
    :math:`\langle p, n \rangle > 0` would refuse a direction production
    marches from (`coding-elegance` anti-pattern #18's half (ii): every
    legal value must be admitted, which is a claim about the PRODUCERS).
    """

    base: Manifold
    #: Outward normals of the closed half-spaces, in the base's ambient
    #: coordinates.  An antipodal pair spells an equality.
    normals: tuple[tuple[float, ...], ...]
    #: Short label for :attr:`name` (e.g. ``"xi>=0"``), since a normal
    #: tuple makes an unreadable one.
    label: str

    @property
    def dim(self) -> int:
        """``base.dim`` less one per antipodal pair (each is an equality).

        An inequality carves a region WITH BOUNDARY and does not drop
        dimension; an equality does.  This is what lets the σ_y
        hemisphere read 2 and the SO(2) half-meridian read 1 from one
        rule — and :class:`Quotient` gates it against the chart.
        """
        seen = {tuple(n) for n in self.normals}
        pairs = sum(
            1
            for n in seen
            if tuple(-c for c in n) in seen and n < tuple(-c for c in n)
        )
        return self.base.dim - pairs

    @property
    def ambient_dim(self) -> int:
        """Invariant: a fundamental domain is cut from its base's columns."""
        return self.base.ambient_dim

    @property
    def name(self) -> str:
        return f"{self.base.name}|{self.label}"

    def contains(self, points: ArrayLike, *, scale: float = 1.0) -> bool:
        """The points lie in the base and on the inner side of every wall, each wall read at the tolerance
        ``_MEMBERSHIP_ATOL * scale``: the walls are hyperplanes through the origin, so a point ``scale`` times the size of
        another is read at a tolerance ``scale`` times the other's (the isotropy passes the point's size)."""
        arr = self._as_points(points, self.base.ambient_dim)
        if not self.base.contains(arr):
            return False
        # Closed half-spaces — see the class docstring's ⛔ note on why
        # this may not be strict.
        return bool(
            all(
                np.all(arr @ np.asarray(n, dtype=float) >= -_MEMBERSHIP_ATOL * scale)
                for n in self.normals
            )
        )


@dataclass(frozen=True)
class InvariantPresentation:  # concept: orbit | role: component | kind: element
    r"""The invariant-theoretic presentation of an orbit space: the derivation's symbolic output, built on demand.

    ``generators`` are minimal generators of the invariant ring as SymPy expressions in the ambient coordinates (``()`` only
    for the trivial group); ``syzygy`` the generators of the syzygy ideal (empty when the invariants are algebraically
    independent); ``gram`` the Procesi–Schwarz matrix :math:`P_{ij} = \langle \nabla p_i, \nabla p_j \rangle` re-expressed in
    the invariants; ``det_gram`` its determinant, whose vanishing locus is the orbit-space boundary; ``singular_stratum`` the
    singular stratum as a locus in the realization's coordinates, or ``None`` when every orbit has one orbit type.  A
    record with no content identity of its own: it is a function of the quotient's key ``(base, by)``, read through
    :attr:`Quotient.invariant_presentation`, and never part of a quotient's value.
    """

    generators: tuple[Any, ...]
    syzygy: tuple[Any, ...]
    gram: Any
    det_gram: Any
    singular_stratum: Any | None

    def __post_init__(self) -> None:
        for name in ("generators", "syzygy"):
            if not isinstance(getattr(self, name), tuple):
                raise TypeError(f"the {name} of an invariant presentation are a tuple, got {type(getattr(self, name)).__name__}")


_B = TypeVar("_B", bound="GSpace")


class OrbitSpace(ABC, Generic[_B]):  # concept: orbit | role: head | kind: set
    r"""The orbit space :math:`M/G` of a G-space :math:`M`, whatever :math:`M` is: its base, its group and its name
    ``base/by``; generic in the base, which each arm narrows.

    The concept is one; how its data are derived is the arm's.  :class:`Quotient` derives them from a flat section, on a
    flat base or the unit sphere; :class:`LineQuotient` derives them from a bundle over the directions, on the oriented
    lines.  So this head holds only what an orbit space of lines answers too, and is abstract through the one thing each
    arm answers in its own way, its admission (:meth:`_admission`).  A section, a fold into a chamber, a lift and a
    realization are a :class:`Quotient`'s, and a line quotient has none, because an oriented line is not a point of the
    space the motions act on.  Every ``M.quotient(G)`` answers one of the two arms
    (``tests/gates/geometry/test_orbit_space.py``).
    """

    base: _B
    by: Realization

    def __post_init__(self) -> None:
        if not isinstance(self.by, Realization):
            raise TypeError(f"the group of an orbit space is a Realization, got {type(self.by).__name__}")
        self._assert_base()
        _assert_group_dimension(self.base, self.by)
        self._admission()

    @abstractmethod
    def _assert_base(self) -> None:
        """Refuse a base of a type the arm has no orbit space for, first: the dimension law after it asks the base a
        question only a G-space answers."""

    @abstractmethod
    def _admission(self) -> None:
        """Refuse a base or a group the arm has no orbit space for: a point orbit space by its arm's law (a flat
        section, the cone's section on the sphere, the trivial group on a base no engine reads), a line quotient by its
        spatial and direction factors."""

    @property
    def name(self) -> str:
        """``base/by``: the base's name and the group's, which together are the orbit space's key."""
        return f"{self.base.name}/{self.by.name}"


@dataclass(frozen=True)
class Quotient(OrbitSpace["PointSpace"], PointSpace):  # concept: orbit | role: arm | kind: set
    r"""The orbit space :math:`M/H` of a point space: its base and the group it is quotiented by, and nothing else.

    A point of :math:`M/H` is an orbit of points, so the orbit space is itself a point space: it has a chart (the
    :attr:`realization`), the quotient map onto it (:meth:`orbit_coordinates`), a right inverse (:attr:`section_lift`),
    a fundamental domain in the base, the isotropy group at a point and the invariant
    ring's presentation.  This class holds what follows from those maps alone, on every base: the action of a motion
    through the lift, the two coordinate systems a point may arrive in, the descent probe.  How the maps are derived is the
    arm's, chosen once by the base's own :meth:`PointSpace.quotient`:

    * :class:`FlatQuotient`, :math:`\mathbb{R}^d/H`: project onto a section and fold into its chamber;
    * :class:`SphereQuotient`, :math:`S^2/H`: the level set :math:`|x| = 1` of :math:`\mathbb{R}^3/H`, read in the flat
      orbit space's chart less the one column the unit norm determines;
    * :class:`TrivialQuotient`, :math:`M/\{e\}` on a base with no flat section: every map is the identity.

    None of the derived data is stored, so two quotients with the same base and group are one value.

    ⚠ An orbit space is generally an **orbifold**, not a quotient manifold: where the action is not free, the image of
    :math:`H`'s fixed-point set is a singular stratum (for :math:`S^2/O(2)_a`, :math:`\mu = \pm 1`, the poles).
    """

    base: "PointSpace"
    by: Realization

    def _assert_base(self) -> None:
        if not isinstance(self.base, PointSpace):
            door = f"; its orbit space under {self.by.name} is its own door, {type(self.base).__name__}.quotient(...)" if (
                isinstance(self.base, GSpace)) else ""
            raise TypeError(
                f"the base {getattr(self.base, 'name', self.base)!r} is not a point space, so no group acts on its points "
                f"and it has no Quotient{door}."
            )

    def _admission(self) -> None:
        arm = self.base._arm()
        if arm is not type(self):
            # SCOPE-BOUNDARY[guard] machinery: arms with no public constructor, so that only the base's door builds one;
            # ruling: the orchestrator, 2026-12-17: every arm is built as arm(base, by), the base names its arm once, and
            # this law refuses the other arms, on the user's list of boundaries; revisit: when the arms lose that constructor.
            raise TypeError(
                f"{self.name}: the orbit spaces of {self.base.name} are {arm.__name__}s, not {type(self).__name__}s; spell "
                f"{self.base.name}.quotient({self.by!r})"
            )
        self._admit()

    @abstractmethod
    def _admit(self) -> None:
        """The arm's admission law: refuse a base or a group the arm derives no orbit space for."""

    def _arm(self) -> "type[Quotient]":
        """The abstract head itself: an orbit space names no arm of its own, because its quotient is its base's
        (:math:`(M/H)/G` is answered by its own door, :meth:`_orbit_space`), and the head cannot be constructed, so the
        answer is no second state of the table."""
        return Quotient

    @functools.cached_property
    def section(self) -> Section:
        r"""The section :math:`\Sigma` of the group with its Weyl group and closed chamber (:meth:`Section.of
        <orpheus.geometry.spatial_group.Section.of>`), read off the group alone, so one value on every arm: the orbit
        space's section is :math:`\Sigma \cap C \cap M` on the base :math:`M` (the flat arm's chart reads its axes, the
        sphere arm's is the level set of the flat one's, and the trivial group's section is the whole ambient space)."""
        return Section.of(self.by)

    def _orbit_space(self, group: Realization) -> "Quotient":
        """:math:`(M/H)/G`: :math:`M/H` itself when ``G`` lies in ``H`` (it acts trivially here); a group in the spent one
        other than the trivial is refused as a second spelling; any other meets the engine boundary."""
        if group.is_trivial:
            return self
        if self.by.contains(group):
            raise ValueError(
                f"{self.name}/{group.name} is {self.name}: {group.name} lies in "
                f"the spent group {self.by.name}, so it acts trivially on the "
                f"orbit space and the quotient is the identity — there is "
                f"nothing to quotient. The orbit space is {self.name} already."
            )
        _engine_boundary(self, group)
        raise AssertionError("unreachable: the engine boundary raises")  # pragma: no cover

    def __reduce__(self) -> "tuple[Callable[..., Quotient], tuple[PointSpace, Realization]]":
        """A quotient crosses a pickle as its key, ``(base, by)``, rebuilt through the base's door, so the admission runs
        again on load, the arm is chosen again, and none of the cached derived data travels with it."""
        return (_quotient_of, (self.base, self.by))

    def __setstate__(self, state: "dict[str, Any]") -> None:
        """A pickle written before the quotient was its key carries the retired stored fields: it is refused, never loaded
        with them shadowing the derived data."""
        raise TypeError(
            f"a quotient is its key (base, by) and is rebuilt from it; this pickle carries a state of {sorted(state)}, "
            f"written by a layout that stored derived data"
        )

    # -- what each arm derives ----------------------------------------------------------------------------------------

    @functools.cached_property
    def realization(self) -> Manifold:
        """The manifold the chart maps onto (the arm's :meth:`_realization`, derived once)."""
        return self._realization()

    @abstractmethod
    def _realization(self) -> Manifold:
        """The arm's derivation of :attr:`realization`."""

    @abstractmethod
    def orbit_coordinates(self, points: ArrayLike) -> NDArray:
        """The orbit coordinate of base points."""

    @abstractmethod
    def _section_lift(self, chart: ArrayLike) -> NDArray:
        """The section lift's apply: chart coordinates to a point of the base whose orbit coordinate they are."""

    @property
    @abstractmethod
    def fundamental_domain(self) -> "FundamentalDomain":
        """The image of the section lift in the base's coordinates."""

    @abstractmethod
    def isotropy(self, point: ArrayLike) -> Realization:
        """The isotropy group at a point of the fundamental domain."""

    @functools.cached_property
    def invariant_presentation(self) -> InvariantPresentation:
        """The invariant ring's presentation, derived once (a derived member, cached on the instance and never part of its
        value): the trivial group's on every base (:func:`_mod_trivial`), else the arm's :meth:`_invariant_presentation`."""
        if self.by.is_trivial:
            return _mod_trivial(self.base, self.by)
        return self._invariant_presentation()

    def _invariant_presentation(self) -> InvariantPresentation:
        """The arm's presentation for a non-trivial group: none is derived here, and this arm reads no table of builders
        (:func:`_presentation_boundary`)."""
        raise _presentation_boundary(self, "this arm reads no table of builders, so implement the derivation engine")

    # -- what follows from the maps -------------------------------------------------------------------------------------

    def _base_points(self, arr: NDArray) -> NDArray:
        """``arr`` when it is an ``(n, ambient_dim)`` array of points of the base, else the refusal that says so."""
        if arr.ndim != 2 or arr.shape[1] != self.base.ambient_dim:
            raise ValueError(
                f"{self.name}: the orbit coordinate reads points of the base ({self.base.ambient_dim} columns), got shape "
                f"{arr.shape}"
            )
        return arr

    def _chart_points(self, chart: ArrayLike) -> NDArray:
        """``chart`` as an ``(n, k)`` array of points of the chart (``k`` the realization's columns), read as every set of
        points is (:meth:`_point_set`), else the refusal."""
        k = self.realization.ambient_dim
        arr = self._point_set(chart)
        if arr.shape[1] != k:
            raise ValueError(f"{self.name}: chart points have {k} columns, got shape {np.asarray(chart).shape}")
        if not self.realization.contains(arr):
            raise ValueError(
                f"{self.name}: a chart point lies outside the orbit space's chart ({self.realization.name}), so it is the "
                f"orbit coordinate of no orbit"
            )
        return arr

    @property
    def section_lift(self) -> ManifoldMap:
        r"""The section lift :math:`s : M/H \to M`, chart coordinates to the point of the fundamental domain whose orbit
        coordinate they are: a right inverse of the quotient map on every entry, :math:`\pi \circ s = \mathrm{id}`."""
        return ManifoldMap(domain=self, codomain=self.base, apply=self._section_lift)

    @property
    def dim(self) -> int:
        return self.realization.dim

    @property
    def ambient_dim(self) -> int:
        """The realization's columns: the orbit space is carried in its invariant chart."""
        return self.realization.ambient_dim

    @property
    def quotient_map(self) -> ManifoldMap:
        r"""The quotient map :math:`\pi : M \to M/H`, as a typed arrow.

        Its codomain is THIS entry — never the :attr:`realization`, which
        is where the same numbers land when read as a chart, and which is
        exactly the reading tracker 2.4 made refusable (a rule on
        :math:`[-1,1]` is not a rule on :math:`S^2/O(2)_x`).  A measure
        pushed forward along it lives on the orbit space; a function on
        the orbit space pulled back along it is :math:`H`-invariant by
        construction, which is what :class:`~orpheus.numerics.basis.descent.Descent`
        reads, and what a frame tabulates through (:func:`quotient_onto`).

        ⚠ Its image is in the REALIZATION's coordinates.  The orbit
        retraction that :meth:`DiscreteMeasure.quotient
        <orpheus.numerics.measure.DiscreteMeasure.quotient>` builds lands
        on the same codomain in the SECTION's coordinates (a representative
        per realized orbit, still in the base's ambient width); the two
        are the two honest coordinate systems :meth:`contains` accepts.

        Derived, not stored, for the reason
        :attr:`~orpheus.numerics.basis.base.Basis.invariance_group` is:
        the arrow is a function of data derived from ``base`` and ``by``
        (:attr:`base`, itself, :meth:`orbit_coordinates`), and a stored
        copy would be one more thing able to disagree with them.  `[M]`
        2026-09-02: :math:`\pi_a \circ \varphi_a = \mathrm{pr}_1`
        bit-exactly on 12 of 12 (three axes × four Gauss orders) and
        :math:`\beta_a \circ \pi_a` the axial projection on 3 of 3 —
        :func:`archimedes` and :attr:`section_lift` are the arrows on
        either side of this one.
        """
        return ManifoldMap(
            domain=self.base, codomain=self, apply=self.orbit_coordinates
        )

    def _point_set(self, points: ArrayLike) -> NDArray:
        """A set of points as ``(n, w)``: the one reading of an array for every verb that reads a set (:meth:`representative`,
        :meth:`orbit_barycentres`, :meth:`coordinates`, the action).  An array ``(n,)`` is ``n`` points of one
        coordinate, always; one point of ``d`` coordinates is ``(1, d)``.  The width then says which coordinates
        (:meth:`_given_as_base_points`), and refuses one that is neither."""
        arr = np.asarray(points, dtype=float)
        if arr.ndim == 1:
            return arr[:, None]
        if arr.ndim != 2:
            raise ValueError(f"{self.name}: a set of points is an array (n, w) or (n,); got shape {arr.shape}")
        return arr

    def _given_as_base_points(self, arr: NDArray) -> bool:
        """Whether ``(n, w)`` points are given in the base's coordinates (``True``) or the chart's (``False``), read off
        their width: the one place the two coordinate systems are told apart.  The base's width wins where the two widths
        agree (a flat orbit space whose section is the whole space, and the trivial group), which is right there: a chart
        point is then a point of the chamber, which the fold and the carry leave where it is."""
        width = arr.shape[1]
        if width == self.base.ambient_dim:
            return True
        if width == self.realization.ambient_dim:
            return False
        raise ValueError(
            f"{self.name}: points of width {width} are in neither the base's coordinates ({self.base.ambient_dim}) nor the "
            f"chart's ({self.realization.ambient_dim}); an array (n,) is n points of one coordinate, and one point of d "
            f"coordinates is spelled (1, d), here (1, {self.base.ambient_dim}) or (1, {self.realization.ambient_dim})."
        )

    def _chart_of(self, arr: NDArray) -> NDArray:
        """Chart coordinates from ``(n, w)`` points of either width: the orbit coordinate of base points, the points
        themselves when they are chart points."""
        if self._given_as_base_points(arr):
            return np.asarray(self.orbit_coordinates(arr))
        return arr[:, 0] if arr.shape[1] == 1 else arr

    def carry(self, point: ArrayLike) -> RigidMotion:
        r"""The element :math:`g` of the group that carries the base point ``point`` onto its representative,
        :math:`g x \in \Sigma \cap C` (plus nothing of the translations): built by the fold (:func:`_folding`), the
        identity on the fundamental domain.

        Where the point has an isotropy the element is not unique, and the one answered takes no step that is not
        needed: no reflection in a wall the point lies on, no turn of a point on the rotation axis, the identity at the
        origin, and at the antipode of a full rotation group's radial ray the half-turn of :func:`_onto_ray`.  The same on
        a flat base and on the sphere: the fold reads only the group and the section (on a base no engine reads, only the
        trivial group is admitted, whose fold is the identity).  It reads one point, ``(d,)`` or ``(1, d)``, and refuses more."""
        arr, d = np.asarray(point, dtype=float), self.base.ambient_dim
        if arr.shape not in ((d,), (1, d)):
            raise ValueError(f"{self.name}: carry reads one point of the base, of shape ({d},) or (1, {d}); got shape {arr.shape}")
        x = self._base_points(arr.reshape(1, d))
        _, Q, t = _folding(self.by, self.section, x)
        return RigidMotion(Q[0], t[0])

    def representative(self, points: ArrayLike) -> NDArray:
        r"""The point of the section's image that stands for each orbit, ``(n, base.ambient_dim)``, whichever way the
        orbit is given: a base point is carried (:meth:`carry`; the value is the fold's, the carry's image evaluated in
        ``hypot``, the scaled norm and ``abs``, exact to an ulp), a chart point is lifted (:attr:`section_lift`, the one map that answers
        a point from coordinates alone; on the sphere it rebuilds the dropped column as :math:`\sqrt{1 - u^2}`, so it is
        accurate to :math:`\varepsilon / d` in that column :math:`d`).  The points are a set (:meth:`_point_set`: an
        array ``(n,)`` is ``n`` points of one coordinate), and their width tells the two apart
        (:meth:`_given_as_base_points`)."""
        arr = self._point_set(points)
        if self._given_as_base_points(arr):
            return _fold(self.by, self.section, arr)
        return self._section_lift(arr[:, 0] if arr.shape[1] == 1 else arr)

    @property
    def acting_dimension(self) -> int:
        """The BASE's acting dimension: an orbit space is acted on through its base."""
        return self.base.acting_dimension

    @property
    def is_direction_set(self) -> bool:
        """The base's answer, on every arm: the orbits of directions are sets of directions."""
        return self.base.is_direction_set

    def _refusal(self, motion: "RigidMotion") -> DoesNotMap | DoesNotNormalise | None:
        r""":math:`g` acts on :math:`M/H` iff it maps the base onto itself AND NORMALISES :math:`H` (:math:`gHg^{-1} = H`):
        then :math:`g` carries every :math:`H`-orbit onto an :math:`H`-orbit and the image orbit is a function of the orbit
        alone.  The base's law runs first; the normaliser test reads the WHOLE motion
        (:meth:`Realization.is_normalised_by`)."""
        base_refusal = self.base._refusal(motion)
        if base_refusal is not None:
            return base_refusal
        if not self.by.is_normalised_by(motion):
            return DoesNotNormalise(
                f"{motion!r} does not descend to {self.name}: it does not "
                f"normalise {self.by.name} (g H g^-1 != H), so [p] -> [g p] "
                f"is not a function of the orbit. Only the normaliser of the "
                f"quotienting group acts on an orbit space."
            )
        return None

    def _image_map(self, motion: "RigidMotion") -> Callable[[NDArray], NDArray]:
        r""":math:`[p] \mapsto [g\,s([p])]`: the motion applied to the representative of the orbit, read back as its orbit
        coordinate (chart coordinates out, the convention of :attr:`quotient_map`)."""
        return functools.partial(_act_through, self, motion)

    def coordinates(self, points: ArrayLike) -> NDArray:
        r"""The orbit's chart coordinates from a point in either of the quotient's coordinate systems: the orbit coordinate
        of a base point (project, then fold), and the identity on a chart point; the points are a set
        (:meth:`_point_set`).  Chart coordinates of one column are ``(n,)``, on every arm."""
        return np.asarray(self._chart_of(self._point_set(points)), dtype=float)

    def descending_slots(
        self, basis: Any, *, probe: ArrayLike | None = None, atol: float = 1e-12,
    ) -> NDArray:
        r"""Which slots of a basis on my BASE descend to me — the isotypic probe.

        A function on the base descends to the orbit space iff it is constant on the fibres of :attr:`quotient_map`: tabulate
        ``basis`` at generic base points and at their images under the group's GENERIC elements
        (:meth:`Realization.generic_images <orpheus.geometry.symmetry.Realization.generic_images>`) and keep the slots that
        agree to ``atol`` at every image.  Returns a boolean mask over the table's mode axes.  The default probe is the base's
        own generic point set (:meth:`PointSpace._generic_probe`); a base with none needs ``probe=``.
        """
        points = np.asarray(self.base._generic_probe() if probe is None else probe, dtype=float)
        if not self.base.contains(points):
            raise ValueError(
                f"Quotient.descending_slots: the probe points are not on the "
                f"base {self.base.name}."
            )
        reference = np.asarray(basis.evaluate(points))
        mask = np.ones(reference.shape[1:], dtype=bool)
        for image in self.by.generic_images(points):
            mask &= np.all(
                np.isclose(basis.evaluate(image), reference, rtol=0.0, atol=atol),
                axis=0,
            )
        return mask

    def contains(self, points: ArrayLike) -> bool:
        r"""Membership, in either of the quotient's two coordinate systems: chart coordinates (the :attr:`realization`'s
        language) or a representative in the base (the :attr:`fundamental_domain`'s), told apart by width by the one rule
        every verb reads (:meth:`_given_as_base_points`); the points are a set (:meth:`_point_set`)."""
        arr = self._point_set(points)
        if self._given_as_base_points(arr):
            return self.fundamental_domain.contains(arr)
        return self.realization.contains(arr[:, 0] if arr.shape[1] == 1 else arr)


def _quotient_of(base: "PointSpace", group: Realization) -> Quotient:
    """``base.quotient(group)``, module-level so that a pickled quotient is rebuilt through its base's door."""
    return base.quotient(group)


def _chamber_image(columns: "tuple[int, ...]", chamber: "tuple[tuple[int, int], ...]", whole: Callable[[int], Manifold],
                   line: Manifold, half_line: Manifold) -> Manifold:
    """The chart's image: ``whole(k)`` for ``k`` columns (``line`` for one), cut by the chamber's walls among them
    (``half_line`` for one column with its wall); the point for none."""
    k = len(columns)
    walls = [c for c, _ in chamber if c in columns]
    if k == 0:
        return POINT
    if k == 1:
        return half_line if walls else line
    if not walls:
        return whole(k)
    return FundamentalDomain(
        whole(k), tuple(tuple(1.0 if columns[j] == w else 0.0 for j in range(k)) for w in walls),
        " & ".join(f"{AXIS_NAMES[w]}>=0" for w in walls),
    )


def _read_columns(folded: NDArray, positions: "list[int]") -> NDArray:
    """The chart columns at ``positions`` of an ``(n, w)`` array: ``(n,)`` for one, ``(n, k)`` otherwise."""
    return folded[:, positions[0]] if len(positions) == 1 else folded[:, positions]


@dataclass(frozen=True)
class FlatQuotient(Quotient):  # concept: orbit | role: arm | kind: set
    r"""The orbit space :math:`\mathbb{R}^d/H` of a flat base: everything is derived from the section.

    The group is the orbit space's **stabiliser**, the largest group with its orbits (#432), and it has a section
    (:meth:`Section.of <orpheus.geometry.spatial_group.Section.of>` answers): the orbit coordinate projects onto the
    section, folds into its closed chamber (:func:`_fold`) and reads the section's columns; the lift writes them back; the
    orbit volume is the measure of an orbit per unit measure of the translations.  The trivial group is an ordinary member:
    its section is the whole space with no wall, and every map is the identity by the same derivation.
    """

    base: "RealSpace"
    by: Realization

    def _admit(self) -> None:
        _admit_by_section(self)

    @functools.cached_property
    def _chart_columns(self) -> "tuple[int, ...]":
        """The ambient columns the chart reads: the section's axes."""
        return self.section.subspace.axes

    def _realization(self) -> Manifold:
        """The chart's image: the section's columns cut by the chamber's walls, unbounded."""
        return _chamber_image(self._chart_columns, self.section.chamber, RealSpace, REAL_LINE, HALF_LINE)

    def orbit_coordinates(self, points: ArrayLike) -> NDArray:
        r"""The orbit coordinate of base points: project onto the section, fold into the closed chamber, read the chart's
        columns.  One column returns ``(n,)``, none ``(n, 0)``."""
        arr = self._base_points(np.asarray(points, dtype=float))
        columns = self._chart_columns
        if not columns:
            return np.empty((arr.shape[0], 0))
        return _read_columns(_fold(self.by, self.section, arr), list(columns))

    def _section_lift(self, chart: ArrayLike) -> NDArray:
        arr = self._chart_points(chart)
        out = np.zeros((arr.shape[0], self.base.ambient_dim))
        out[:, list(self._chart_columns)] = arr
        return out

    @property
    def fundamental_domain(self) -> "FundamentalDomain":
        r"""The image of the section lift, :math:`\Sigma \cap C`, cut from the base by the section's
        :meth:`~orpheus.geometry.spatial_group.Section.fundamental_normals`; labelled by its walls (``"all"`` when none)."""
        section = self.section
        walls = [f"{AXIS_NAMES[c]}>=0" for c, _ in section.chamber]
        return FundamentalDomain(self.base, section.fundamental_normals(), " & ".join(walls) if walls else "all")

    def isotropy(self, point: ArrayLike) -> Realization:
        r"""The isotropy group :math:`G_x = \{Q \in \mathrm{lin}(G) : (I - Q)x \in U\}` at a point ``x`` of
        :math:`(\Sigma \cap C) + U`, the section's image moved by the translations; a point reached from it only by a
        rotation has a conjugate isotropy that is not coordinate-aligned, so pass its representative
        (:meth:`representative`).  Returned as a :class:`Realization` with no translations.

        The action is linear, so :math:`G_{\lambda x} = G_x` for every :math:`\lambda > 0`, and the group is read at the
        point scaled to unit size, :math:`z = (x \bmod U) / \max_i |(x \bmod U)_i|`, at the absolute tolerance
        :math:`10^{-12}`.  The entry check reads the walls at the same relative tolerance.  At the centre the comparison
        is exact, which is right there: every element fixes the origin."""
        x = np.asarray(point, dtype=float).reshape(-1)
        g = self.by
        U = list(g.translation_axes)
        on_section = x.copy()
        on_section[U] = 0.0
        size = float(np.abs(on_section).max()) if x.size else 0.0
        if x.shape != (self.base.ambient_dim,) or not self.fundamental_domain.contains(on_section[None, :], scale=size):
            raise ValueError(
                f"{self.name}: the isotropy is asked at a point of the section's image plus the translations "
                f"({self.fundamental_domain.name}, translations along {[AXIS_NAMES[a] for a in U]}); got {x.tolist()}"
            )
        d = g.dimension

        def mod_u(v: NDArray) -> NDArray:
            v = np.array(v, dtype=float)
            v[U] = 0.0
            return v

        z = on_section / size if size else on_section
        tol = _MEMBERSHIP_ATOL if size else 0.0
        twists = []
        generators = g.rotation_generators
        for W in generators:
            if np.abs(mod_u(W @ z)).max() <= tol:
                twists.append((W, np.zeros(d)))
        motions = []
        for m in g.linear_part().representatives:
            Q = m.linear
            if np.abs(mod_u(z - Q @ z)).max() <= tol:
                motions.append(_rigid(Q))
                continue
            for W in generators:
                y = Q.T @ z
                angle = np.arctan2(float(y @ (W @ z)), float(y @ (-(W @ (W @ z)))))
                Qk = Q @ _exp_twist(W, np.zeros(d), angle).linear
                if np.abs(mod_u(z - Qk @ z)).max() <= tol:
                    motions.append(_rigid(Qk))
                    break
        return Realization.generated_by(tuple(motions), tuple(twists), Lattice(CoordinateSubspace(d, ()), ()))

    @property
    def orbit_volume(self) -> OrbitVolume:
        r"""The orbit volume :math:`c\,T'(r)` per unit measure of the translations, derived from the group: :math:`p = 1 +`
        the generic orbit dimension :math:`- \dim U`, :math:`c = V_p |W| / 2` (:mod:`~orpheus.geometry.orbit_volume`).
        The radius :math:`r` is the section's :attr:`radial_column`."""
        g = self.by
        rank = len(g.translation_axes)
        orbit = 0 if g.lie_dimension == 0 else g.generic_orbit_dimension(self.base._generic_probe())
        p = 1 + orbit - rank
        return OrbitVolume(p, self.section.weyl_order, rank)

    def axis_volume(self, axis: int) -> OrbitVolume:
        r"""The orbit volume that measures an interval along ``axis`` of the section: the quotient's own :attr:`orbit_volume` on the one axis whose ambient column is the
        :attr:`radial_column`, and the unit volume (exponent 1, Weyl order 1, translation rank 0, so the constant is 1 and :math:`T(r) = r`) on every other.

        The measure of a product of axis intervals is the product of their axis measures, and the whole density of the orbit space (the orbit volume :math:`c\,T'(r)` with its
        Weyl order) sits on the radial axis: a plane folded by a mirror measures its first axis as twice the width, a cylinder's (r, z) section measures its second axis as the
        width. On a translation group the radial column is the first axis by declared convention, and its orbit volume has the exponent 1 and the constant 1.
        On an axis that is not radial the measure of an interval is bitwise the difference of its ends.

        ``axis`` is an integer of ``0 .. section.dimension - 1``; a negative index does not read from the end.
        """
        if isinstance(axis, bool) or not isinstance(axis, (int, np.integer)):
            raise TypeError(f"{self.name}.axis_volume: the axis is an integer, got {type(axis).__name__} {axis!r}")
        if not 0 <= axis < self.section.dimension:
            raise ValueError(f"{self.name}.axis_volume: the axis is one of 0 .. {self.section.dimension - 1} of the section, got {axis}")
        if self.section.direction(int(axis)) == self.radial_column:
            return self.orbit_volume
        return OrbitVolume(1, 1, 0)

    @functools.cached_property
    def _rotations(self) -> Rotation:
        """The rotations of the group (its identity component's rotation part), read once for :attr:`radial_column` and
        :meth:`is_curved`."""
        return self.by.rotation_subgroup

    def is_curved(self, face: Face) -> bool:
        r"""Whether the rotations of the group move the outward normal of ``face`` (a face of a box in the section), so that
        the surface the group sweeps from the face is curved: the radial face of a cylinder or a sphere, the face ``xmax`` of
        the (r, z) section. A face whose normal is the axis of the rotations (``ymax`` of the (r, z) section, normal to z) and
        every face of a group with no rotation are flat. The normal is the column the section names for the face
        (:meth:`Section.normal <orpheus.geometry.spatial_group.Section.normal>`), never the face's axis index."""
        column, _ = self.section.normal(face)
        return column not in self._rotations.fixed_axes(self.base.d)

    @property
    def radial_column(self) -> int:
        r"""The ambient column of the section coordinate the orbit volume and the angular chart read as the radius: the
        section's axis in the plane of the rotation (an axial group), the section's one axis (a full rotation group), else
        its first axis."""
        section = self.section
        match self._rotations:
            case AxisRotation(axis=axis):
                in_plane = _in_plane_axis(section, axis)
                if in_plane is not None:
                    return in_plane
            case NoRotation() | FullRotation():
                pass
        return section.direction(0)

    @property
    def angular_chart(self) -> AngularChart:
        r"""The chart in which a function on phase space reads its direction: the polar axis is the :attr:`radial_column`,
        and the azimuth is measured from the last ambient column outside the span of the polar axis's images under the
        group, or from none when there is none.

        **Declared convention.** On a group with a continuous rotation the polar axis is determined up to an element of the
        group; on the groups with none it is the section's first axis, a convention."""
        if self.base.d != 3:
            raise NotImplementedError(f"{self.name}: the angular chart is derived on R^3")
        polar = self.radial_column
        e = np.eye(3)[polar]
        span: set[int] = set()
        for m in self.by.representatives:
            v = m.linear @ e
            images = [v] + [W @ v for W in self.by.rotation_generators]
            for w in images:
                span |= {i for i in range(3) if w[i] != 0.0}
        outside = [i for i in range(3) if i not in span]
        return AngularChart(polar_axis=polar, azimuth_reference=outside[-1] if outside else None)


@dataclass(frozen=True)
class SphereQuotient(Quotient):  # concept: orbit | role: arm | kind: set
    r"""The orbit space :math:`S^2/H` of the unit sphere, for every group: the level set :math:`|x| = 1` of the flat
    orbit space :math:`\mathbb{R}^3/H` (:attr:`cone`).

    :math:`H` is linear, so it preserves the norm, and :math:`|x|^2` is an invariant: the orbits on the sphere are the
    orbits in :math:`\mathbb{R}^3` that meet it, and every datum here is the cone's restricted.  The section and its
    chamber, the fold, the fundamental domain's walls and the isotropy are the cone's; the chart is the cone's columns less
    the one the unit norm determines (:attr:`_dropped_column`, a wall of the chamber, so its sign is fixed and the level set
    is a graph over the other columns); the lift is the cone's, with that column set to the square root of one less the
    others' squares; the chart's image lies in the unit ball.  What is the sphere's own: that column, the bounded
    realization, the barycentre's predicate (the orbit mean is read against the sphere's dimension, one less than the
    cone's) and the hand-written invariant presentations (:func:`_sphere_presentations`).  Where the chamber has no wall
    (the trivial group's), no column's sign is fixed, so the level set is no graph over the others: nothing is dropped,
    the chart is the sphere itself and every map is the cone's.
    """

    base: "Sphere"
    by: Realization

    def _admit(self) -> None:
        _assert_acts_and_is_stabiliser(self.base, self.by)
        try:
            self.cone  # noqa: B018
        except ValueError as refusal:
            raise ValueError(f"{self.name}: {refusal.__cause__ or refusal}") from refusal
        self._dropped_column  # noqa: B018  a chamber with walls has one, or the group is refused by name

    @functools.cached_property
    def cone(self) -> FlatQuotient:
        r"""The flat orbit space :math:`\mathbb{R}^3/H`, whose level set :math:`|x| = 1` this is."""
        return RealSpace(3).quotient(self.by)

    @functools.cached_property
    def _dropped_column(self) -> "int | None":
        r"""The section column the unit norm determines, its sign fixed by a wall of the chamber; ``None`` where the chamber has
        no wall to fix it (the trivial group's).

        On an axial group it is the orbit circle's radius, the section's axis in the plane of the rotation
        (:func:`_in_plane_axis`, the column :func:`_fold` turns each point onto), which the unit norm determines: the chart
        keeps the axial coordinate on every axis (:math:`|\Omega_a|` on :math:`D_{\infty h}`), and the radius is a wall,
        since the stabiliser's rotation by :math:`\pi` about :math:`e_a` reflects it.  On a full rotation group it is the
        section's one axis, which the Weyl group of :math:`O(3)` reflects.  On a finite group no rotation exchanges the walls,
        and the column is the first wall, a declared convention: conjugate groups then drop columns in different places of
        their walls, which no rule could avoid, since only a permutation of the groups' own walls would
        (``test_the_dropped_column_is_equivariant_except_on_the_finite_groups_with_several_walls`` counts the pairs).

        Every non-trivial group the law admits on the sphere has such a column: a finite group with a coordinate section is
        its own Weyl group, generated by reflections (else :meth:`Section.of <orpheus.geometry.spatial_group.Section.of>`
        refuses), and not trivial.  A group with none is refused by name."""
        section, group = self.section, self.by
        if not section.chamber:
            return None
        match group.rotation_subgroup:
            case AxisRotation(axis=axis):
                column = _in_plane_axis(section, axis)
            case NoRotation() | FullRotation():
                column = next((c for c, _ in section.chamber), None)
        if column is None or column not in {c for c, _ in section.chamber}:
            raise ValueError(
                f"S^2/{group.name}: the chart of an orbit space of the sphere drops the section column the unit norm "
                f"determines, whose sign a wall fixes, and the section {section.subspace.axes} of {group.name} has no such "
                f"column (walls {[c for c, _ in section.chamber]})"
            )
        return column

    @functools.cached_property
    def _kept(self) -> "list[int]":
        """The positions, among the cone's chart columns, of the columns this chart keeps."""
        return [i for i, c in enumerate(self.cone._chart_columns) if c != self._dropped_column]

    @functools.cached_property
    def _chart_columns(self) -> "tuple[int, ...]":
        """The cone's chart columns less the one the unit norm determines."""
        return tuple(c for c in self.cone._chart_columns if c != self._dropped_column)

    def _realization(self) -> Manifold:
        """The chart's image: the kept columns cut by the chamber's walls, inside the unit ball; the sphere itself when
        nothing is dropped."""
        if self._dropped_column is None:
            return self.base
        return _chamber_image(self._chart_columns, self.section.chamber, Ball, COSINE_INTERVAL, Interval(0.0, 1.0))

    def orbit_coordinates(self, points: ArrayLike) -> NDArray:
        """The cone's orbit coordinate, less the column the unit norm determines."""
        arr = self._base_points(np.asarray(points, dtype=float))
        if not self._chart_columns:
            return np.empty((arr.shape[0], 0))
        folded = np.asarray(self.cone.orbit_coordinates(arr))
        return _read_columns(folded.reshape(folded.shape[0], -1), self._kept)

    def _section_lift(self, chart: ArrayLike) -> NDArray:
        """The cone's lift of the chart point completed by the determined column, :math:`\\sqrt{1 - |c|^2}`."""
        arr = self._chart_points(chart)
        if self._dropped_column is None:
            return self.cone._section_lift(arr)
        cone_chart = np.zeros((arr.shape[0], arr.shape[1] + 1))
        cone_chart[:, self._kept] = arr
        cone_chart[:, self.cone._chart_columns.index(self._dropped_column)] = self._unit_norm_complement(arr)
        return self.cone._section_lift(cone_chart)

    def _require_barycentre(self) -> "tuple[int, ...]":
        """The coordinate axes the group fixes, when the orbit mean identifies the orbits (at least :attr:`dim` of them);
        else the barycentre boundary's refusal.  Every group the sphere admits is linear and compact, so its orbits have a
        mean; whether the mean tells them apart is the question."""
        fixed = self.by.fixed_axes
        if len(fixed) < self.dim:
            raise ValueError(
                f"{_BARYCENTRE_BOUNDARY}: the orbit mean does not identify the orbits of {self.name} (the group fixes "
                f"{len(fixed)} coordinate axes, and the orbit space has dimension {self.dim})"
            )
        return fixed

    def _barycentre(self, chart: ArrayLike) -> NDArray:
        """The barycentre's apply: the Reynolds projector onto the fixed axes, applied to the section lift."""
        return self._reynolds(self._section_lift(chart), self._require_barycentre())

    @property
    def barycentre(self) -> ManifoldMap:
        r"""The barycentre :math:`b : S^2/H \to D^3`, chart coordinates to the mean of the orbit (the Reynolds projector
        applied to the section lift): equivariant, and a right inverse of the quotient map only where the orbit mean
        identifies the orbit (the norm gives back what the mean loses for some groups and not for others).  Elsewhere it
        raises (the barycentre boundary).  The mean lies in the ball, and on the sphere itself exactly where the projector
        is the identity: where the group fixes every axis, so every orbit is one point."""
        fixed = self._require_barycentre()
        codomain = self.base if len(fixed) == self.base.ambient_dim else Ball(self.base.ambient_dim)
        return ManifoldMap(domain=self, codomain=codomain, apply=self._barycentre)

    def orbit_barycentres(self, points: ArrayLike) -> NDArray:
        r"""The orbit barycentre of each point, in the base's ambient space, from a point in either of the quotient's
        coordinate systems (the base's or the chart's, told apart by width; the points are a set, :meth:`_point_set`):
        the Reynolds projector applied to each orbit's representative (:meth:`representative`); raises where
        :attr:`barycentre` does."""
        return self._reynolds(np.asarray(self.representative(points), dtype=float), self._require_barycentre())

    @property
    def fundamental_domain(self) -> "FundamentalDomain":
        """The cone's fundamental domain cut from the sphere."""
        cone = self.cone.fundamental_domain
        return FundamentalDomain(self.base, cone.normals, cone.label)

    def isotropy(self, point: ArrayLike) -> Realization:
        """The cone's isotropy, at a point of the sphere's fundamental domain."""
        x = np.asarray(point, dtype=float).reshape(-1)
        if x.shape != (3,) or not self.fundamental_domain.contains(x[None, :], scale=float(np.abs(x).max())):
            raise ValueError(
                f"{self.name}: the isotropy is asked at a point of the section's image ({self.fundamental_domain.name}); "
                f"got {x.tolist()}"
            )
        return self.cone.isotropy(x)

    def _invariant_presentation(self) -> InvariantPresentation:
        """The invariant ring's presentation, where it is written by hand (:func:`_sphere_presentations`)."""
        builder = _sphere_presentations().get(self.by)
        if builder is None:
            raise _presentation_boundary(
                self, "register its builder in orpheus/geometry/manifold.py's _sphere_presentations, or implement the "
                "derivation engine")
        return builder(self.base, self.by)

    @staticmethod
    def _reynolds(lifted: NDArray, fixed: "tuple[int, ...]") -> NDArray:
        """The Reynolds projector on points of the section: the orbit mean keeps the fixed columns."""
        out = np.zeros_like(lifted)
        out[:, list(fixed)] = lifted[:, list(fixed)]
        return out

    @staticmethod
    def _unit_norm_complement(chart: NDArray) -> NDArray:
        r""":math:`\sqrt{1 - |c|^2}` of ``(n, k)`` chart points, the coordinate the unit norm determines; spelled
        :math:`\sqrt{(1 - u)(1 + u)}` for one column, which keeps the digits near :math:`|u| = 1`."""
        k = chart.shape[1]
        if k == 0:
            return np.ones(chart.shape[0])
        if k == 1:
            u = chart[:, 0]
            return np.sqrt(np.maximum((1.0 - u) * (1.0 + u), 0.0))
        return np.sqrt(np.maximum(1.0 - (chart * chart).sum(axis=1), 0.0))


@dataclass(frozen=True)
class TrivialQuotient(Quotient):  # concept: orbit | role: arm | kind: set
    r""":math:`M/\{e\}` on a point space no orbit-space engine reads (a circle, an interval, a ball): every orbit
    is one point, so the chart is the base and every map is the identity.  On a flat base the trivial group is a
    :class:`FlatQuotient` like any other (its section is the whole space), on the sphere a :class:`SphereQuotient` (its
    level set), and on an orbit space :math:`(M/H)/\{e\}` is :math:`M/H` itself.

    The default arm (:meth:`PointSpace._arm`): any other group on such a base meets the engine boundary
    (:func:`_engine_boundary`) in its admission.  No production path builds one today; the arm stays because
    :math:`\{e\}` acts on every point space, so :math:`M/\{e\}` has an answer on each, and refusing it for want of an
    engine would be false.  A base that gains an engine names its own arm and leaves this one, as the sphere did when
    its arm came to answer every group.  It has no barycentre: the orbit mean is asked where it can identify an orbit
    (:attr:`SphereQuotient.barycentre`)."""

    base: "PointSpace"
    by: Realization

    def _admit(self) -> None:
        if not self.by.is_trivial:
            _engine_boundary(self.base, self.by)

    def _realization(self) -> Manifold:
        return self.base

    def orbit_coordinates(self, points: ArrayLike) -> NDArray:
        """The points themselves, read as the chart's columns (every column of the base): ``(n,)`` for one column, as on
        every arm."""
        arr = self._base_points(np.asarray(points, dtype=float))
        return _read_columns(arr, list(range(arr.shape[1])))

    def _section_lift(self, chart: ArrayLike) -> NDArray:
        """The chart points themselves, as points of the base; a point outside the chart is refused."""
        return self._chart_points(chart)

    @property
    def fundamental_domain(self) -> "FundamentalDomain":
        return FundamentalDomain(self.base, (), "all")

    def isotropy(self, point: ArrayLike) -> Realization:
        """The trivial group, at every point of the base."""
        x = np.asarray(point, dtype=float).reshape(1, -1)
        if not self.base.contains(x):
            raise ValueError(f"{self.name}: the isotropy is asked at a point of {self.base.name}; got {x.tolist()}")
        return self.by


# ---------------------------------------------------------------------------
# The shipped members. Until 2026-09-01 (#429 tracker 2.0c) each of these had a
# string twin in ``measure.py`` — ``SPACE_SPHERE``, ``SPACE_INTERVAL_M11``, … —
# and ``DiscreteMeasure.support`` carried the twin rather than the member. Both
# vocabularies shipped at once, which is why the comments below name what each
# member replaced: the tags are gone, and every one of these reproduces its
# tag's spelling bit-identically through :attr:`Manifold.name`.
# ---------------------------------------------------------------------------

SPHERE = Sphere()
CIRCLE = Circle()
COSINE_INTERVAL = Interval(-1.0, 1.0)  # replaced SPACE_INTERVAL_M11
HALF_LINE = Interval(0.0, float(np.inf))  # replaced SPACE_HALF_LINE
REAL_LINE = Interval(float(-np.inf), float(np.inf))  # replaced SPACE_R
POINT = Point()


# ---------------------------------------------------------------------------
# Maps between manifolds — the ARROWS of the category the members above are
# the objects of (2026-09-02, #429 tracker 2.3)
# ---------------------------------------------------------------------------

# The axis table (``AXIS_NAMES`` / ``AXIS_INDEX``) lives in
# :mod:`orpheus.geometry.coord` and is imported above. It lived HERE from
# 2026-09-02 to 2026-09-03 because this module could not import ``symmetry``
# at module scope, and moved back to ``symmetry`` (as ``AXIS_LETTER``) with R2
# of #434 when the import direction reversed (`[M]` keeping it here under the
# new direction closed a 2-cycle that killed 6 of 9 entry points); since layer
# DAG WP-B (2026-10-22) it is the face naming's table, merged with the
# point groups' transcription of it.

#: Nine GENERIC unit directions — no component zero, no two related by a
#: coordinate symmetry — the base points at which an orbit-space entry asks
#: which functions of a basis are constant on its fibres
#: (:meth:`Quotient.descending_slots`).  Deterministic (a fixed seed) so the
#: answer is reproducible, normalised so they ARE points of :math:`S^2`
#: (`[M]` 2026-09-02: the retired mirror probe's five directions had norms
#: 0.83–0.998 and were refused the day the harmonics refused off-sphere
#: points; normalising them left every mask bit-identical, 15 of 15).
_GENERIC_SPHERE_PROBE: NDArray = (
    lambda g: g / np.linalg.norm(g, axis=1)[:, None]
)(np.random.default_rng(20260902).normal(size=(9, 3)))


@dataclass(frozen=True)
class ManifoldMap:  # concept: manifold | role: component | kind: morphism
    r"""A map :math:`\varphi : M \to N` between manifolds — an arrow, TYPED.

    The point-level analogue of a
    :class:`~orpheus.numerics.operator.LinearOperator`: where an operator
    carries its ``domain`` and ``codomain`` as function spaces, a map
    carries its two point sets, and every construction that used to be
    *"apply a callable to the nodes and name the result's manifold by
    hand"* becomes an arrow whose codomain is READ.  The two induced arrows
    on the levels above are the reason the type exists:

    * the **pushforward** of a measure,
      :meth:`DiscreteMeasure.pushforward(phi) <orpheus.numerics.measure.DiscreteMeasure.pushforward>`
      — :math:`\varphi_*\mu` lives on :math:`N` **because** :math:`\varphi`
      says so, and a measure on :math:`X \neq M` is refused;
    * the **pullback** of a function, :math:`f \mapsto f \circ \varphi`,
      which is what :func:`~orpheus.numerics.measure.DiscreteMeasure.integrate`
      evaluates on the pushed measure
      (:eq:`discrete-measure-pushforward`) and what a frame applies to its
      basis along :func:`quotient_onto` (the G0 arrow, #429 tracker 2.2) —
      :class:`~orpheus.numerics.basis.descent.Descent` reads the same map.

    ⭐ **Why this is a repair and not decoration.**  `[M]` at 2.3's opener
    (2026-09-02) the tree spelled THREE such maps around the quotient, none
    typed: the orbit retraction inside
    :meth:`~orpheus.numerics.measure.DiscreteMeasure.quotient` (a lambda
    plus a hand-named ``new_space``), the Archimedes chart inside
    ``spherical_product`` (a loop plus the literal ``support=SPHERE``), and
    the orbit-barycentre map :math:`S^2/O(2)_a \to D^3` spelled **twice**
    — honestly by ``_embedded_nodes`` (then in ``symmetry``, in ``invariance``
    from R2 until S5, which retired it for ``PointSpace.ambient_points``, since retired in its turn), and
    dishonestly by the
    ERR-080 forgery arm, which applies the SAME :math:`\mu \mapsto \mu\,\hat
    e_a` and declares the result on :math:`S^2`.  A codomain that is a
    field of the map cannot be forged at the call site; that is the whole
    of what this type buys.  (`[M]` 2026-09-02: :class:`Ball` had no consumer
    outside this module — ``Ball(2)`` is the :math:`\sigma_y` entry's
    :attr:`~Quotient.realization` — and ``Ball(3)`` had never been
    constructed; :attr:`SphereQuotient.barycentre` is the first arrow whose
    CODOMAIN is a ball, which is what makes the forged codomain refusable in kind.)

    **Composition** is ``psi @ phi`` for :math:`\psi \circ \varphi`, refused
    unless ``phi.codomain == psi.domain`` — the same guard, at the same
    tier, as :class:`~orpheus.numerics.operator.OperatorProduct`.  The law
    that makes it a functor, and the one intrinsic property worth testing
    (there is nothing else a map of finite point sets can get wrong that
    :meth:`Manifold.contains` does not already catch):

    .. math::

       (\psi \circ \varphi)_* \mu \;=\; \psi_* (\varphi_* \mu).

    Parameters
    ----------
    domain, codomain : Manifold
        The two point sets.  Compared by VALUE (every manifold is a frozen
        value type), so a map out of ``COSINE_INTERVAL * CIRCLE`` accepts a
        measure whose support was built by the same product — and refuses
        one on ``S^2/O2_x * S^1``, which is the same numbers meaning a
        different function of direction.
    apply : callable
        The map on AMBIENT coordinates, vectorised over an
        ``(n, domain.ambient_dim)`` array (``(n,)`` is accepted for a 1-D
        domain) and returning ``(n, codomain.ambient_dim)``.  It is called
        ONCE with the whole array, so an index-based map — the orbit
        retraction ``nodes -> nodes[representative]``, a well-defined map
        on the finite node set that happens to be spelled by index — is a
        map like any other.

    Notes
    -----
    The **Jacobian is not this type's business**.  ``pushforward`` is the
    :math:`\varphi`-image (weights preserved), and a change of variables
    against a target reference measure is the caller's — the same
    asymmetry the pushforward has always documented.  The pushforward
    REFERENCE measure of an orbit space (the :math:`2\pi\,d\mu`
    of Archimedes' hat-box) is a fact about measures, not about the point
    set or the map: it is
    :func:`~orpheus.numerics.generating_measure.pushforward_reference`.

    No membership check runs on the image: :meth:`Manifold.contains` at
    measure CONSTRUCTION (tracker 0.1b) is the ruled home of that refusal,
    and a map whose ``apply`` lands outside its declared codomain is caught
    there, on the measure it produced, rather than twice.
    """

    domain: Manifold
    codomain: Manifold
    apply: Callable[[NDArray], NDArray]

    def __call__(self, points: ArrayLike) -> NDArray:
        """``apply`` on a float array — the map, as a map."""
        return np.asarray(self.apply(np.asarray(points, dtype=float)))

    def __matmul__(self, other: object) -> "ManifoldMap":
        r"""Composition :math:`\psi \circ \varphi` as ``psi @ phi``.

        Refused unless ``phi.codomain == psi.domain`` — a map out of the
        wrong point set is a type error at the level of spaces, exactly as
        an operator product over unequal spaces is.
        """
        if not isinstance(other, ManifoldMap):
            return NotImplemented
        if other.codomain != self.domain:
            raise ValueError(
                f"cannot compose: the inner map lands on "
                f"{other.codomain.name!r} but the outer map is defined on "
                f"{self.domain.name!r}. A composition psi @ phi needs "
                f"phi.codomain == psi.domain."
            )
        inner, outer = other.apply, self.apply
        return ManifoldMap(
            domain=other.domain,
            codomain=self.codomain,
            apply=lambda points: outer(inner(points)),
        )


@functools.cache
def archimedes(axis: str = "z") -> ManifoldMap:
    r"""The Archimedes chart :math:`[-1,1] \times S^1 \to S^2` about ``axis``.

    Write :math:`a` for the axis and :math:`b, c` for its two cyclic
    successors (:math:`z \to x, y`; :math:`x \to y, z`; :math:`y \to z, x`
    — a right-handed frame in every case).  Then

    .. math::

       (\mu,\ (\cos\varphi, \sin\varphi)) \;\mapsto\;
       \mu\,\hat e_a + \sqrt{1-\mu^2}\,(\cos\varphi\,\hat e_b
       + \sin\varphi\,\hat e_c),

    which for ``axis="z"`` is :eq:`product-mu-phi-cosines` verbatim:
    :math:`\mu_x = \sin\theta\cos\varphi`, :math:`\mu_y = \sin\theta
    \sin\varphi`, :math:`\mu_z = \mu`.  The domain is the PRODUCT
    manifold ``COSINE_INTERVAL * CIRCLE`` — a polar factor times a circle
    factor, in that coordinate order — so
    :func:`~orpheus.numerics.quadrature.rules_product.spherical_product`
    reads as ``(polar * azimuthal).pushforward(archimedes("z"))`` and its
    support is the chart's codomain, not a literal.

    **Named for Archimedes' hat-box theorem**, which is the statement about
    this map that transport needs: the pushforward of the uniform measure
    :math:`d\Omega` along the polar coordinate :math:`\mu = \Omega \cdot
    \hat e_a` is :math:`2\pi\,d\mu` — uniform on :math:`[-1,1]` — so a
    Gauss-Legendre rule in :math:`\mu` times any circle rule is exact on
    the sphere against Lebesgue measure.  That fact is what
    ``AngularSymmetry.reference`` answers (``LEGENDRE`` for every axis), via
    :func:`~orpheus.numerics.generating_measure.pushforward_reference`; the
    map is the geometric half of it.

    ⚠ It is a *parametrisation*, not a chart in the strict sense: the
    circle collapses at :math:`\mu = \pm 1` (both poles are the image of
    a whole fibre), which is exactly the singular stratum of
    :math:`S^2/O(2)_a` — the map is one-to-one off the stratum and the
    stratum is where it is not.  Its inverse on :math:`S^2 \setminus
    \{\pm \hat e_a\}` is the :math:`(\mu, \varphi)` chart.

    Memoised so that two requests for the same axis are ONE object, which
    is what lets a derivation agreement be stated by identity.

    Raises
    ------
    ValueError
        For an ``axis`` other than ``"x"``, ``"y"``, ``"z"``.
    """
    try:
        a = AXIS_INDEX[axis]
    except KeyError:
        raise ValueError(
            f"axis must be one of {sorted(AXIS_INDEX)}, got {axis!r}"
        ) from None
    b, c = (a + 1) % 3, (a + 2) % 3

    def apply(points: NDArray) -> NDArray:
        mu, cos_phi, sin_phi = points[:, 0], points[:, 1], points[:, 2]
        sin_theta = np.sqrt(1.0 - mu**2)
        out = np.empty((points.shape[0], 3))
        out[:, a] = mu
        out[:, b] = sin_theta * cos_phi
        out[:, c] = sin_theta * sin_phi
        return out

    return ManifoldMap(
        domain=COSINE_INTERVAL * CIRCLE, codomain=SPHERE, apply=apply
    )


# ---------------------------------------------------------------------------
# The orbit space: the induced arrows, the door and the admission law
# ---------------------------------------------------------------------------


def quotient_onto(source: Manifold, target: Manifold) -> ManifoldMap | None:
    r"""The quotient map ``source -> target`` when ``target`` is a quotient of ``source`` — else ``None``.

    The arrow a FRAME tabulates its basis through (#429 tracker 2.2, G0,
    user-ruled 2026-09-02: ONE predicate, the lattice one): a frame binding
    functions on ``target`` to a rule on ``source`` is admissible iff this
    arrow exists, and its table is the basis pulled back along it. Three
    honest cases:

    * ``source == target`` — the identity (equality is the special case
      :math:`K = H`; the slab rule on :math:`S^2/O(2)_x` and the Legendre
      basis on the same entry);
    * ``target`` is a quotient of ``source`` itself — the entry's own
      :attr:`Quotient.quotient_map` (a Legendre basis on a full-sphere rule:
      :math:`P_\ell(\Omega\cdot\hat e_a)`, legitimate on a Lebedev or
      level-symmetric rule);
    * both are quotients of one base and the group ``source`` SPENT is
      contained in the group ``target`` was quotiented BY (:math:`K \subseteq H`,
      :meth:`Realization.contains <orpheus.geometry.symmetry.Realization.contains>`)
      — the induced map :math:`M/K \to M/H` (:class:`_Induced`), applied to
      the source's points in either of its coordinate systems: a folded
      rule's nodes are points of the base and are read as they stand, and
      a source given in its REALIZATION's coordinates (the slab rule's
      cosines) is lifted to the base by its own section lift first.

    ``None`` is the refusal — the Part I bug (full harmonics on the slab's
    :math:`S^2/O(2)_x`: ``Trivial ⊉ O2('x')``), or the full harmonics on a
    mirror fold. The Legendre basis on a :math:`\sigma_b`-fold
    (:math:`b \ne a`) is ADMITTED by the third case (#432, 2026-09-02):
    the entry is named by its stabiliser :math:`O(2)_a` and
    :math:`\sigma_b \in O(2)_a`, so the induced :math:`S^2/\sigma_b \to
    S^2/O(2)_a` exists and the fold's section coordinates are read
    straight into :math:`\mu`. Until then the basis could only declare the
    derived lower bound :math:`SO(2)_a`, and that pairing — mathematically
    admissible — was over-refused.
    """
    if source == target:
        return ManifoldMap(domain=source, codomain=target, apply=_all_coordinates)
    if isinstance(source, Quotient) and source.base == target and source.by.is_trivial:
        # M/{e} -> M: the trivial quotient IS the base (`_mod_trivial`'s
        # theorem, `P = I`), so the arrow is its own section lift, chart
        # points in and points of the base out.  Unreachable by any shipped
        # unfolded rule (they declare the bare sphere), recorded because the
        # lattice says it exists.
        return source.section_lift
    if isinstance(target, Quotient):
        if source == target.base:
            return target.quotient_map
        if (
            isinstance(source, Quotient)
            and source.base == target.base
            and target.by.contains(source.by)
        ):
            return ManifoldMap(domain=source, codomain=target, apply=_Induced(source, target))
    return None


@dataclass(frozen=True)
class _Induced:  # concept: orbit | role: part | kind: morphism
    r"""The apply of the induced map :math:`M/K \to M/H` (:math:`K \subseteq H`): a point of the source, in either of its
    coordinate systems (:meth:`Quotient._given_as_base_points`), sent to the target's orbit coordinate.  A point of the
    base is read by the target as it stands; a chart point of the source is lifted to the base first by the source's
    section lift, the one map that answers a point from its chart coordinates.  A value, so that two arrows between the
    same orbit spaces are equal and a pickled one round-trips equal."""

    source: "Quotient"
    target: "Quotient"

    def __call__(self, points: ArrayLike) -> NDArray:
        arr = self.source._point_set(points)
        if not self.source._given_as_base_points(arr):
            arr = self.source._section_lift(arr[:, 0] if arr.shape[1] == 1 else arr)
        return self.target.orbit_coordinates(arr)


def _act_through(orbit_space: Quotient, motion: "RigidMotion", points: NDArray) -> NDArray:
    r""":math:`[p] \mapsto \pi(g\,s([p]))` — :meth:`Quotient.action`'s apply, through the representative :math:`s([p])`
    of each orbit (:meth:`Quotient.representative`: a base point folded, a chart point lifted by the section, a right
    inverse of :math:`\pi` on every entry, where the barycentre is one only where it identifies the orbits); a
    module-level function partially applied so the arrow is picklable."""
    return orbit_space.orbit_coordinates(motion.on_points(orbit_space.representative(points)))


def _all_coordinates(points: NDArray) -> NDArray:
    """The identity — ``M/{e}``'s orbit coordinates ARE the point's, and its
    lift is the same map."""
    return np.asarray(points)


@functools.cache
def _interned_quotient(base: PointSpace, group: Realization) -> Quotient:
    """The interned body of :meth:`PointSpace.quotient` — see its Notes.  The arm is the base's own
    (:meth:`PointSpace._orbit_space`); its admission is the arm's, after the head's one law (the group's dimension is the
    base's, :func:`_assert_group_dimension`), asked here first so that no door's own refusal answers a mismatch before it
    and a door that answers without constructing (``(M/H)/{e}`` is ``M/H``) is held to it too."""
    _assert_group_dimension(base, group)
    return base._orbit_space(group)


#: SCOPE-BOUNDARY[barycentre] machinery: an equivariant injective embedding of the orbit space (the invariant polynomials
#: as coordinates); ruling: the orchestrator, 2026-12-15, reported to the maintainer (ontology_w6_spec section 10.5);
#: revisit: when a reader of the barycentre asks it on an orbit space the predicate refuses (S^2/D_1h is one).
_BARYCENTRE_BOUNDARY = "SCOPE-BOUNDARY[barycentre]"


def _rigid(Q: NDArray) -> "RigidMotion":
    return RigidMotion(Q)


def _in_plane_axis(section: Section, axis: int) -> "int | None":
    """The first axis of the section other than the rotation axis ``axis``, the one the section keeps in the plane of the
    rotation (``None`` when the section is the rotation axis alone)."""
    return next((c for c in section.subspace.axes if c != axis), None)


def _fold(group: Realization, section: Section, points: NDArray) -> NDArray:
    """Project base points onto the section and fold them into its closed chamber (:func:`_folding`'s points)."""
    return _folding(group, section, points)[0]


def _folding(group: Realization, section: Section, points: NDArray) -> "tuple[NDArray, NDArray, NDArray]":
    r"""The fold of base points ``(n, d)`` into the section's closed chamber and the element of the group that performs
    it, in one body: ``(folded, Q, t)`` with ``folded`` :math:`= Q x + t` per point, ``Q`` ``(n, d, d)``, ``t`` ``(n, d)``.

    Three steps, each an element of the group: drop the translations (the shift :math:`-x_U`); turn the point about the
    rotation axis onto the section's axis in the rotation plane (the turn by the angle :math:`\operatorname{atan2}(x_c,
    x_b)`), or, for a full rotation group, onto the radial ray (:func:`_onto_ray`); then reflect into the chamber (the
    mirror of each wall the point lies behind).  The folded values are computed by ``hypot``, the scaled norm
    (:func:`~orpheus.geometry.symmetry.scaled_norm`) and ``abs``, exact to an ulp and homogeneous (no square underflows
    or overflows); the element is built from the same quantities.  Where the element is not unique it is the one with no
    step that is not needed: no reflection in a wall the point lies on, no turn of a point on the rotation axis, the
    identity at the origin, and the half-turn :func:`_onto_ray` names at the antipode of the radial ray."""
    p = np.array(points, dtype=float)
    n, d = p.shape
    Q = np.broadcast_to(np.eye(d), (n, d, d)).copy()
    shift = np.zeros_like(p)
    U = group.translation_axes
    if U:
        shift[:, list(U)] = -p[:, list(U)]
        p[:, list(U)] = 0.0
    axes = section.subspace.axes
    match group.rotation_subgroup:
        case AxisRotation(axis=axis):
            b = _in_plane_axis(section, axis)
            c = next((i for i in range(3) if i not in (axis, b)), None)
            if b is not None and c is not None and c not in axes:
                r = np.hypot(p[:, b], p[:, c])
                turned = r > 0.0
                safe = np.where(turned, r, 1.0)
                cos, sin = np.where(turned, p[:, b] / safe, 1.0), np.where(turned, p[:, c] / safe, 0.0)
                Q[:, b, b], Q[:, b, c], Q[:, c, b], Q[:, c, c] = cos, sin, -sin, cos
                p[:, b] = r
                p[:, c] = 0.0
        case FullRotation() if axes:  # every rotation of the space or of the plane (with translations spanning the
            # space the section is the origin, where the translations have already carried the point)
            Q = _onto_ray(p, axes[0])
            p[:, axes[0]] = scaled_norm(p)
            p[:, [i for i in range(d) if i != axes[0]]] = 0.0
        case FullRotation():
            pass
        case NoRotation():
            pass
    for column, _ in section.chamber:
        behind = p[:, column] < 0.0
        Q[behind, column, :] *= -1.0
        p[:, column] = np.abs(p[:, column])
    return p, Q, np.einsum("nij,nj->ni", Q, shift)


def _onto_ray(points: NDArray, axis: int) -> NDArray:
    r"""Proper rotations ``(n, d, d)`` carrying each point :math:`x` onto :math:`|x| e_a`, built from one Householder
    reflection and one coordinate mirror: :math:`D_a H` with :math:`H` the reflection taking :math:`x` to
    :math:`-|x| e_a` when :math:`x_a \ge 0` (no cancellation, and the identity on the ray), else :math:`D_j H` with
    :math:`H` taking :math:`x` to :math:`|x| e_a` and :math:`j` the first other axis (at the antipode
    :math:`x = -|x| e_a` this is the half-turn about :math:`e_k`, :math:`k` the remaining axis, in 3-D; the mirror
    :math:`D_j` in the plane).  The identity at the origin."""
    n, d = points.shape
    e = np.eye(d)[axis]
    r = scaled_norm(points)
    front = points[:, axis] >= 0.0
    w = points + np.where(front, r, -r)[:, None] * e
    length = scaled_norm(w)
    u = w / np.where(length > 0.0, length, 1.0)[:, None]
    H = np.eye(d)[None, :, :] - 2.0 * np.einsum("ni,nj->nij", u, u)
    H[length == 0.0] = np.eye(d)
    j = next(i for i in range(d) if i != axis)
    D = np.broadcast_to(np.eye(d), (n, d, d)).copy()
    D[front, axis, axis] = -1.0
    D[~front, j, j] = -1.0
    R = D @ H
    R[r == 0.0] = np.eye(d)
    return R


@functools.cache
def _sphere_presentations() -> "dict[Realization, Callable[[PointSpace, Realization], InvariantPresentation]]":
    r"""The orbit spaces of the sphere whose invariant presentation is derived by hand: each group, with the derivation.

    The 15 orbit spaces of the sphere with a coordinate section are the admission law's (:meth:`SphereQuotient._admit`), not this table's; their charts, section lifts,
    fundamental domains and realizations are derived from the section.  What a section does not give is the invariant ring's
    presentation (generators, syzygies, the Procesi-Schwarz matrix), written here for 7 of them; the trivial quotient's is
    :func:`_mod_trivial`, on every base.  An entry outside the table meets :func:`_presentation_boundary`, the declared
    boundary."""
    table: dict = {Realization.o2(a): _sphere_mod_o2 for a in "xyz"}
    table.update({Realization.mirror(a): _sphere_mod_mirror for a in "xyz"})
    table[Realization.o3()] = _sphere_mod_o3
    return table


def _admit_by_section(q: "FlatQuotient") -> None:
    r"""The admission law of a flat orbit space, refused where the quotient is written.

    The group must act on the base: the base answers whether each of the group's generators
    (:attr:`~orpheus.geometry.symmetry.Realization.generators`) maps it onto itself (:meth:`GSpace.refusal`), which
    refuses a group acting on another dimension.  Then the group must be its own stabiliser
    (:func:`_assert_named_by_stabiliser`) and have a section (:meth:`Section.of
    <orpheus.geometry.spatial_group.Section.of>` answers; its tagged refusal is re-raised with the orbit space's name).
    The trivial group passes all three: it has no generator, it is its own stabiliser, and its section is the whole space.
    The sphere's law is this one asked of the cone :math:`\mathbb{R}^3/H` (:class:`SphereQuotient`)."""
    base, group = q.base, q.by
    _assert_acts_and_is_stabiliser(base, group)
    try:
        q.section  # the answer stays cached on the quotient
    except ValueError as refusal:
        raise ValueError(f"{base.name}/{group.name}: {refusal}") from refusal


def _assert_acts_and_is_stabiliser(base: PointSpace, group: Realization) -> None:
    """Refuse a group that does not act on ``base`` (the base answers for each generator, :meth:`GSpace.refusal`) or that
    is not its own stabiliser (:func:`_assert_named_by_stabiliser`): the first two clauses of every admission."""
    for motion in group.generators:
        refusal = base.refusal(motion)
        if refusal is not None:
            raise ValueError(f"{base.name}/{group.name}: the group does not act on {base.name}: {refusal.message}")
    _assert_named_by_stabiliser(base, group)


def _assert_group_dimension(base: "GSpace", group: Realization) -> None:
    """The one admission law of every orbit space: its group is a group of the motions its base is acted on by.

    SCOPE-BOUNDARY[guard] machinery: a group minted by the motion group of its base, so that its dimension is the base's
    and a group of another space cannot be handed to a door; ruling: the orchestrator, 2026-12-17, an admission law of the
    pair (base, group) a constructor can be handed, kept, on the user's list of boundaries; revisit: when groups are
    minted by their base's motion group."""
    if group.dimension != base.acting_dimension:
        raise ValueError(
            f"{base.name}/{group.name}: {base.name} is acted on by the motions of R^{base.acting_dimension}, and "
            f"{group.name} is a group of R^{group.dimension}; name the base's own group (the trivial one is "
            f"Realization.trivial(dimension={base.acting_dimension}))"
        )


def _engine_boundary(base: PointSpace, group: Realization) -> None:
    """The door of a base with no section of the ambient group (an orbit space, a circle, an interval, a ball) under a
    non-trivial group: the group's refusals first, then the declared boundary.

    **SCOPE-BOUNDARY[guard]** — machinery: the orbit-space engine for a base that is neither flat nor a sphere, which
    would derive the quotient from the invariant ring (Procesi-Schwarz) where no section of the ambient group applies.
    ruling: D0.1, the user, 2026-08-31, "deferred, not refused" (:ref:`manifold-engine-seed`). revisit: an orbit space
    requested on such a base."""
    _assert_acts_and_is_stabiliser(base, group)
    raise NotImplementedError(
        f"no orbit space is derived for {base.name}/{group.name}: one law admits a group on a flat base and on the sphere "
        f"(a group acting on the base, its own stabiliser, with a section), and {base.name} is neither. "
        f"{_derive_once(base)}, or implement the orbit-space engine for such a base."
    )


def _derive_once(base: PointSpace) -> str:
    """The recipe of the invariant ring of a group on ``base``, the one spelling every refusal of a derivation cites."""
    return (
        f"Derive it once (minimal invariants p_1..p_k of R[x]^H; syzygy ideal I by elimination; Procesi-Schwarz P_ij = "
        f"<grad p_i, grad p_j> with P >= 0; intersect with the ideal of {base.name})"
    )


def _presentation_boundary(orbit_space: "Quotient", where: str) -> NotImplementedError:
    r"""The refusal of an invariant presentation no derivation answers, one message on every arm: the presentations
    derived so far (the trivial quotient's on every base, the sphere's hand table, :func:`_sphere_presentations`), the
    recipe, then ``where`` the arm would read an answer: the sphere arm names its table, an arm that reads none says so.

    **SCOPE-BOUNDARY[guard]** — machinery: the Gröbner-basis invariant engine, which would derive every admitted entry's
    presentation (minimal invariants, the syzygy ideal by elimination, the Procesi-Schwarz matrix restricted to the base).
    ruling: D0.1, the user, 2026-08-31, "deferred, not refused" (:ref:`manifold-engine-seed`). revisit: a consumer of the
    presentation of an admitted entry outside the table (the 4 mirror groups with several walls, the 3 :math:`D_{\infty h}`,
    any flat orbit space)."""
    derived = sorted(f"{SPHERE.name}/{g.name}" for g in _sphere_presentations())
    return NotImplementedError(
        f"no invariant presentation is derived for {orbit_space.name}: the derived presentations are the trivial "
        f"quotient's, on every base, and the {len(derived)} sphere entries {derived}. {_derive_once(orbit_space.base)}; "
        f"{where}."
    )


def _sphere_mod_o2(base: PointSpace, group: Realization) -> InvariantPresentation:
    r"""``S^2 / O(2)_a = [-1, 1]``, derived per the standard procedure.

    Write :math:`a` for the axis and :math:`b, c` for the other two.
    Invariants of :math:`O(2)_a` — the rotations about :math:`a` AND the
    mirrors through it — acting on :math:`\mathbb{R}^3` are :math:`p_1 =
    x_a` and :math:`p_2 = x_b^2 + x_c^2`; they are algebraically
    independent, so the syzygy ideal is empty.  ⭐ They are exactly the
    invariants of the rotation half :math:`SO(2)_a` alone: a vertical
    mirror fixes :math:`x_a` and :math:`x_b^2 + x_c^2`, so
    :math:`\mathbb{R}[x]^{SO(2)_a} = \mathbb{R}[x]^{O(2)_a}`, the two
    groups have the same orbits (the constant-:math:`\mu` circles), and
    this ONE derivation is the orbit space of both.  **The entry is named
    by the stabiliser** — the largest group with these orbits, which is
    :math:`O(2)_a = \{g : g\hat e_a = \hat e_a\}` — and asking for the
    quotient by :math:`SO(2)_a` is refused with that theorem, at
    :class:`SphereQuotient`'s construction (:meth:`SphereQuotient._admit`), reading
    :attr:`~orpheus.geometry.symmetry.Realization.orbit_stabiliser`
    (:func:`_assert_named_by_stabiliser`; this builder is a pure
    derivation and trusts ``group``), so one
    orbit space has one spelling (#432, 2026-09-02; until then the entry
    was keyed and named by the rotation half, and the Legendre basis on it
    could declare only that lower bound).  The Procesi–Schwarz matrix is

    .. math:: P = \begin{pmatrix} 1 & 0 \\ 0 & 4 p_2 \end{pmatrix},
              \qquad \det P = 4 p_2,

    so :math:`\mathbb{R}^3/O(2)_a = \{p_2 \ge 0\}`.  Adjoining the
    sphere's own ideal :math:`p_1^2 + p_2 = 1` and writing
    :math:`\mu = p_1`:

    .. math:: S^2/O(2)_a = \{\mu \in \mathbb{R} : 1 - \mu^2 \ge 0\}
              = [-1, 1].

    ⭐ The three axes are ONE derivation reading the axis off the group —
    three table keys, not three procedures — exactly as the mirrors
    are (2026-09-01, tracker 2.4).  The three orbit spaces are isometric
    and their realizations identical, and they are still three different
    quotients: :math:`\mu` is the cosine against a DIFFERENT axis in
    each, so a rule on :math:`S^2/O(2)_x` (the slab's — `[M]` the real
    spherical-harmonic pole is :math:`x`) and a rule on
    :math:`S^2/O(2)_z` (the polar factor of a product rule) carry the
    same numbers and mean different functions of direction.  That is why
    :attr:`Quotient.name` spells the axis (``S^2/O2_x``) and why the two
    do not compare equal.

    ⭐ :math:`\det P = 4(1-\mu^2)` is the squared orbit radius, and it is
    the SAME polynomial as the curvilinear angular-redistribution
    coefficient in :math:`(1/r)\,\partial_\mu[(1-\mu^2)\psi]` — the
    quotient's connection term.  Its zeros, :math:`\mu = \pm 1`, are the
    poles: the two points with full stabilizer, hence the singular
    stratum, hence why the orbit space is an orbifold.

    ⭐ The entry's remaining derivation output (#429 tracker 3.1,
    2026-09-02).  The **quotient map** is the surviving invariant read as
    a function of direction, :math:`\pi_a : \Omega \mapsto \Omega \cdot
    \hat e_a = p_1` — `[M]` :math:`\pi_a \circ \varphi_a = \mathrm{pr}_1`
    bit-exactly against the Archimedes parametrisation, on every axis.
    The measure a degree of exactness here is against (Archimedes' hat-box
    theorem, ``LEGENDRE``) is the measure layer's:
    :func:`~orpheus.numerics.generating_measure.pushforward_reference`.

    SymPy is imported lazily: it costs ~250 ms and no module of
    :mod:`orpheus.geometry` imports it at module scope (`[M]` 2026-10-22: its
    3 imports there are function-local, in this module), so a session that never asks for a
    quotient never pays for it — and :meth:`GSpace.quotient` memoises,
    so a session that asks pays the derivation once.
    """
    import sympy as sp

    axis = group.rotation_axis
    if axis is None:
        # An admission contract, so a real raise: `-O` strips `assert`.
        # Reachable only by registering this builder under a non-axial key.
        raise ValueError(
            f"the axial orbit-space derivation needs an axis, and "
            f"{group.name!r} has none. Register _sphere_mod_o2 only against "
            f"O2 entries."
        )
    coords = sp.symbols("x y z", real=True)
    x_a = coords[axis]
    x_b, x_c = (c for i, c in enumerate(coords) if i != axis)
    p1, p2 = sp.symbols("p1 p2", real=True)

    invariants = (x_a, x_b**2 + x_c**2)
    gram_xyz = _procesi_schwarz(invariants, coords)
    # Re-express in the invariants: <grad p2, grad p2> = 4(x_b^2+x_c^2) = 4 p2.
    gram = gram_xyz.subs({x_b**2 + x_c**2: p2}).applyfunc(sp.simplify)
    gram = gram.subs({x_b: sp.sqrt(p2), x_c: 0})  # on the orbit, wlog
    gram = gram.applyfunc(sp.simplify)
    det_gram = sp.simplify(gram.det())

    return InvariantPresentation(
        generators=(p1 - x_a, p2 - (x_b**2 + x_c**2)),
        syzygy=(),
        gram=sp.ImmutableMatrix(gram),
        det_gram=det_gram,
        singular_stratum=sp.simplify(1 - sp.Symbol("u0", real=True) ** 2),
    )


def _sphere_mod_mirror(base: PointSpace, group: Realization) -> InvariantPresentation:
    r"""``S^2 / <sigma_a> = D^2``, derived per the standard procedure.

    The shipped CYLINDRICAL FOLD.  ``[M]``
    :meth:`~orpheus.numerics.quadrature.directional.Quadrature.folded_product`
    ends in ``full.quotient(Realization.mirror("y"))``, so this entry is
    what makes the fold's support expressible as a typed quotient at all.

    Write :math:`a` for the mirrored axis and :math:`b, c` for the other
    two.  The invariant ring :math:`\mathbb{R}[x,y,z]^{\langle \sigma_a
    \rangle}` is minimally generated by :math:`p_1 = x_b`, :math:`p_2 =
    x_c`, :math:`p_3 = x_a^2`.  ⭐ The syzygy ideal is **empty**, and
    predictably so rather than by luck: :math:`\sigma_a` is a REFLECTION,
    so Chevalley–Shephard–Todd forces the invariant ring to be a
    polynomial ring — the three generators are algebraically independent
    by a theorem, not by inspection.  Hence

    .. math:: P = \mathrm{diag}(1,\, 1,\, 4 p_3),
              \qquad \det P = 4 p_3,

    so :math:`\mathbb{R}^3/\langle\sigma_a\rangle = \{p_3 \ge 0\}`.
    Adjoining the sphere's ideal :math:`p_1^2 + p_2^2 + p_3 = 1` and
    eliminating :math:`p_3 = 1 - p_1^2 - p_2^2` leaves the CLOSED UNIT
    DISK :math:`\{p_1^2 + p_2^2 \le 1\} = D^2`.

    ⚠ The dimension does NOT drop — :math:`\dim = 2 - 0 = 2`, because
    :math:`H` is finite.  That single fact is what makes this entry
    structurally unlike ``S^2/O(2)_a`` (where :math:`2 - 1 = 1`) and is
    why it, and not the first entry, forced the chart-vs-section ruling:
    with no reduction, the chart buys nothing and the section is
    canonical.

    :math:`\det P = 4 x_a^2` vanishes exactly on the mirror's own
    fixed-point set, the great circle :math:`x_a = 0` — which in the
    realization's coordinates is the disk's BOUNDARY, and is a circle,
    not a finite point set.

    ⭐ The entry's remaining derivation output (#429 tracker 3.1,
    2026-09-02).  The **quotient map** is the pair of surviving invariants
    read as functions of direction, :math:`\pi_a : \Omega \mapsto (x_b,
    x_c)` — the disk coordinates — and it is :math:`\sigma_a`-invariant
    bit-exactly, since the reflection touches only the column it drops.
    The pushforward of :math:`d\Omega` along it is a weighted disk measure
    that no shipped reference measure spells; that fact, and why, is
    :func:`~orpheus.numerics.generating_measure.pushforward_reference`.

    Full derivation with SymPy output, the Molien completeness check and
    the ``dim(m/m^2)`` minimality check:
    ``scratch/sigma_y_orbit_derivation.md`` (untracked; the load-bearing
    content is reproduced in ``docs/theory/foundations/manifolds.rst``).
    """
    import sympy as sp

    axis = group.mirror_axis
    if axis is None:
        # An admission contract, so a real raise: `-O` strips `assert`,
        # and this is the one precondition the derivation cannot check
        # from its own arguments.  Reachable only by registering this
        # builder under a non-Mirror key.
        raise ValueError(
            f"the reflection orbit-space derivation needs a mirror axis, "
            f"and {group.name!r} has none. Register "
            f"_sphere_mod_mirror only against Mirror entries."
        )
    coords = sp.symbols("x y z", real=True)
    x_a = coords[axis]
    kept = [c for i, c in enumerate(coords) if i != axis]
    u = sp.symbols("u0:3", real=True)

    invariants = (kept[0], kept[1], x_a**2)
    gram_xyz = _procesi_schwarz(invariants, coords)
    # Re-express in the invariants: <grad p_3, grad p_3> = 4 x_a^2 = 4 p_3.
    gram = gram_xyz.subs({x_a**2: u[2]}).applyfunc(sp.simplify)
    det_gram = sp.simplify(gram.det())

    return InvariantPresentation(
        generators=(
            u[0] - invariants[0],
            u[1] - invariants[1],
            u[2] - invariants[2],
        ),
        syzygy=(),
        gram=sp.ImmutableMatrix(gram),
        det_gram=det_gram,
        singular_stratum=sp.simplify(1 - u[0] ** 2 - u[1] ** 2),
    )


def _mod_trivial(base: PointSpace, group: Realization) -> InvariantPresentation:
    r"""``M/{e} = M`` — the identity quotient, derived not tabulated.

    The invariant ring of the trivial group is all of
    :math:`\mathbb{R}[x_1..x_n]`, minimally generated by the coordinates,
    so :math:`P_{ij} = \langle \nabla x_i, \nabla x_j \rangle =
    \delta_{ij}` and :math:`\det P = 1`.  A determinant that vanishes
    nowhere means an empty singular stratum; here the action is also free — which
    is right, vacuously, because the only group element is the identity.

    ⭐ Who reads it.  Not the registry: `[M]` ``AngularSymmetry.support``
    hands out the bare ``SPHERE`` for a geometry that spends nothing and
    never this entry (0 production ``SPHERE.quotient(Trivial)`` sites).  It
    is the table's positive control: the procedure reproducing a known
    answer.  Until S5 (2026-10-19) it was also the orbit space a measure that
    named no group was asked ON (``invariance._ambient_orbit_space``,
    ``RealSpace(3)/{e}``, after zero-padding the nodes into
    :math:`\mathbb{R}^3`); since S5 a measure is asked on its own support,
    which must be a :class:`PointSpace`.
    (Until 2026-09-03 this paragraph claimed the registry read it — the
    twin it names had been absorbed the other way, by the registry handing
    out the base.)

    The quotient map is the identity (every coordinate survives).  The
    pushforward of Lebesgue along it is Lebesgue on the BASE, which the
    measure layer does not spell generically
    (:func:`~orpheus.numerics.generating_measure.pushforward_reference`),
    and the registry's trivial arm reads ``UNIFORM_ON_SPHERE`` off the bare
    sphere it hands out as the domain — that arm never sees this entry
    (#429 tracker 3.1, user-ruled 2026-09-02).
    """
    import sympy as sp

    n = base.ambient_dim
    coords = sp.symbols(f"x0:{n}", real=True)
    return InvariantPresentation(
        generators=tuple(coords),
        syzygy=(),
        gram=sp.ImmutableMatrix(sp.eye(n)),
        det_gram=sp.Integer(1),
        singular_stratum=None,
    )


def _procesi_schwarz(invariants: "tuple[Any, ...]", coords: "tuple[Any, ...]") -> Any:
    r"""The Procesi–Schwarz matrix :math:`P_{ij} = \langle \nabla p_i, \nabla p_j
    \rangle` of ``invariants`` in the ambient ``coords``, before each entry
    re-expresses it in its invariants (a substitution that is the entry's own:
    it depends on which polynomial each invariant is).  Spelled once for the
    table's builders (the axial, the mirror and the point entry)."""
    import sympy as sp

    grad = [[sp.diff(p, v) for v in coords] for p in invariants]
    return sp.Matrix([[sum(gi * gj for gi, gj in zip(a, b)) for b in grad] for a in grad])



def _sphere_mod_o3(base: PointSpace, group: Realization) -> InvariantPresentation:
    r"""``S^2 / O(3) = {pt}``, derived per the standard procedure (#440).

    The invariant ring :math:`\mathbb{R}[x,y,z]^{O(3)}` is generated by
    :math:`p_1 = x^2 + y^2 + z^2` alone (the first fundamental theorem for
    the orthogonal group), so the syzygy ideal is empty and

    .. math:: P = \langle \nabla p_1, \nabla p_1 \rangle = 4 p_1,
              \qquad \det P = 4 p_1,

    so :math:`\mathbb{R}^3/O(3) = \{p_1 \ge 0\}`, the radial ray.
    Adjoining the sphere's own ideal :math:`p_1 = 1` fixes the one
    invariant: no coordinate survives, and the orbit space is a POINT. The
    dimension law agrees: :math:`O(3)` is transitive on :math:`S^2`, so its
    generic orbit is the whole sphere, and
    :math:`\dim S^2/O(3) = 2 - 2 = 0` (not :math:`2 - \dim O(3) = -1`).

    The chart is constant (``(n, 0)`` out, :meth:`Quotient.orbit_coordinates`); the barycentre is the orbit
    barycentre, the Reynolds projector onto :math:`O(3)`'s fixed subspace of
    :math:`\mathbb{R}^3`, which is :math:`\{0\}`: every orbit's barycentre
    is the origin, which lies in the ball, not on the sphere. The action is
    transitive with every stabiliser conjugate to :math:`O(2)`, so there is
    one orbit type and no singular stratum (:math:`\det P = 4` on the sphere
    vanishes nowhere). The action is NOT free: free means every stabiliser
    is trivial, and these are whole copies of :math:`O(2)`.

    Who reads it: collision probability's isotropic angular domain is this
    point, today an unstated convention (#440 holds the consumer wiring and
    the one-node measure of weight :math:`4\pi`, which is the measure
    layer's).
    """
    import sympy as sp

    coords = x, y, z = sp.symbols("x y z", real=True)
    p1 = sp.Symbol("p1", real=True)
    invariant = x**2 + y**2 + z**2
    # <grad p1, grad p1> = 4 |x|^2 = 4 p1, re-expressed in the invariant.
    gram = _procesi_schwarz((invariant,), coords).subs(x**2, p1 - y**2 - z**2).applyfunc(sp.simplify)
    return InvariantPresentation(
        generators=(p1 - invariant,),
        syzygy=(),
        gram=sp.ImmutableMatrix(gram),
        det_gram=sp.simplify(gram.det()),
        singular_stratum=None,
    )


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _assert_named_by_stabiliser(base: Manifold, group: Realization) -> None:
    r"""Refuse a group that is not its own
    :attr:`~orpheus.geometry.symmetry.Realization.orbit_stabiliser`.

    An orbit space is named by its stabiliser — the largest subgroup of
    :math:`O(3)` with its orbits.  A smaller orbit-equivalent group
    (:math:`SO(2)_a` for :math:`O(2)_a`; :math:`SO(3)` for :math:`O(3)`)
    has the same invariant ring, hence the same orbits, hence the same
    orbit space: a second SPELLING of one entry, which is the defect class
    ERR-080 belongs to (one orbit space, two unequal objects).  Refused
    with the theorem and the spelling to use, at the one door, the admission
    (:meth:`SphereQuotient._admit` and :func:`_admit_by_section`, run by :meth:`OrbitSpace.__post_init__`), so the message is
    never "no orbit space is derived" for one that exists (#432, 2026-09-02).
    """
    stabiliser = group.orbit_stabiliser
    if group == stabiliser:
        return
    raise ValueError(
        f"{base.name}/{group.name} is the orbit space "
        f"{base.name}/{stabiliser.name}: {group.name} and its stabiliser "
        f"{stabiliser.name} — the largest subgroup of O(3) with its orbits — "
        f"have the same invariant ring, so the same orbits and ONE orbit "
        f"space. An orbit space is named by its stabiliser; spell "
        f"{stabiliser!r} (#432)."
    )


def _fmt(v: float) -> str:
    """Format an endpoint the way the retired string tags did."""
    return str(int(v)) if float(v).is_integer() else repr(v)


def _column_refusal(columns: NDArray) -> "str | None":
    r"""Why six columns ``(..., 6)`` are not oriented lines, or ``None``: the direction is a line's
    (:meth:`Line.direction_refusal <orpheus.geometry.line.Line.direction_refusal>`), and the foot is a finite point of
    its impact plane, :math:`|\Omega \cdot p| \le 10^{-12} \max(1, |p|_\infty)`.  The one membership law of the
    line space: :meth:`OrientedLines.contains` and :meth:`OrientedLines.line` both ask it."""
    omega, foot = columns[..., :3], columns[..., 3:]
    refusal = Line.direction_refusal(omega)
    if refusal is not None:
        return refusal
    if not np.all(np.isfinite(foot)):
        return "a line's foot is a finite point"
    off = np.abs(np.sum(omega * foot, axis=-1))
    if not np.all(off <= _MEMBERSHIP_ATOL * np.maximum(1.0, np.abs(foot).max(axis=-1, initial=0.0))):
        return f"a line's foot lies in its impact plane; the largest departure is {float(off.max()):.3e}"
    return None


def _move_lines(motion: "RigidMotion", points: NDArray) -> NDArray:
    r"""``motion`` on oriented lines given as six columns :math:`(\Omega, p)`, shape kept: the columns read as a
    :class:`~orpheus.geometry.line.Line`, moved by :meth:`~orpheus.geometry.line.Line.moved_by` (the one spelling of the
    action on lines) and given back.  Module-level, partially applied, so the arrow is picklable (as
    :func:`_apply_motion` is)."""
    arr = np.asarray(points, dtype=float)
    return OrientedLines.columns(OrientedLines.line(arr.reshape(-1, 6)).moved_by(motion)).reshape(arr.shape)


@dataclass(frozen=True)
class OrientedLines(GSpace):  # concept: manifold | role: arm | kind: set
    r"""The space of oriented lines of :math:`\mathbb{R}^3`: a direction :math:`\Omega` with an impact point :math:`p` in
    the plane :math:`\Omega^\perp`, so a point is the six columns :math:`(\Omega, p)` and the manifold has dimension 4.

    A G-space that is not a :class:`PointSpace`: the rigid motions of :math:`\mathbb{R}^3` act on it, every one of them
    carrying a line onto a line, by :math:`(\Omega, p) \mapsto (Q\Omega, P_{(Q\Omega)^\perp}(Qp + t))` (the image of the
    foot, projected back onto the impact plane of the image direction: the image line's own foot).  Its elements are the
    :class:`~orpheus.geometry.line.Line` values, read from the six columns by :meth:`line` and written back by
    :meth:`columns`, and the action is :meth:`~orpheus.geometry.line.Line.moved_by`, spelled once; but a line has no position in :math:`\mathbb{R}^3`.  Its orbit space under a group is :meth:`quotient`, a :class:`LineQuotient`: not a
    :class:`Quotient`, because none of a quotient's derived data (a flat section, a fold into a chamber, a realization)
    exists on it.
    """

    @property
    def dim(self) -> int:
        return 4

    @property
    def ambient_dim(self) -> int:
        return 6

    @property
    def name(self) -> str:
        return "lines_R3"

    def contains(self, points: ArrayLike) -> bool:
        """Whether the six columns are lines: exactly the columns :meth:`line` reads (:func:`_column_refusal`, whose
        direction law is the line's own, :meth:`Line.direction_refusal <orpheus.geometry.line.Line.direction_refusal>`)."""
        return _column_refusal(self._as_points(points, 6)) is None

    @property
    def acting_dimension(self) -> int:
        """The lines of :math:`\\mathbb{R}^3` are acted on by the motions of :math:`\\mathbb{R}^3`."""
        return 3

    def _refusal(self, motion: "RigidMotion") -> None:
        """None: every rigid motion of the space carries the set of its lines onto itself."""
        return None

    def _image_map(self, motion: "RigidMotion") -> Callable[[NDArray], NDArray]:
        return functools.partial(_move_lines, motion)

    @staticmethod
    def line(points: ArrayLike) -> "Line":
        """The oriented lines whose six columns are ``points`` ``(..., 6)``: direction, then foot."""
        arr = np.asarray(points, dtype=float)
        refusal = _column_refusal(arr)
        if refusal is not None:
            raise ValueError(f"lines_R3: {refusal}")
        return Line.through(arr[..., 3:], arr[..., :3])

    @staticmethod
    def columns(line: "Line") -> NDArray:
        """The six columns ``(..., 6)`` of oriented lines: the direction, then the foot (the point closest to the origin)."""
        return np.concatenate([line.direction, line.foot], axis=-1)

    def quotient(self, group: Realization) -> "LineQuotient":
        """The orbit space of oriented lines under ``group`` (:class:`LineQuotient`), memoised."""
        return _line_quotient(group)


ORIENTED_LINES = OrientedLines()


#: machinery: the stabiliser of the line orbits (the largest group with a group's line orbits).
#: ruling: the orchestrator, 2026-12-16, reported to the maintainer, recorded on the theory page of lines and chords.
#: revisit: a reader that asks the lines modulo a group which is not the symmetry group of a body.
_LINE_STABILISER_BOUNDARY = "SCOPE-BOUNDARY[line-stabiliser]"


@dataclass(frozen=True)
class LineQuotient(OrbitSpace[OrientedLines]):  # concept: orbit | role: arm | kind: set
    r"""The oriented lines of :math:`\mathbb{R}^3` modulo a group :math:`G` of rigid motions: a bundle over the direction
    quotient :math:`S^2/\mathrm{lin}(G)` whose fibre over a direction is an orbit space of a plane (:meth:`over`).

    The fibre over :math:`\Omega` is the impact plane :math:`\Omega^\perp` modulo the isotropy :math:`H_\Omega` of
    :math:`\Omega` in :math:`\mathrm{lin}(G)` (read by the direction quotient's :meth:`Quotient.isotropy`), acting linearly
    on :math:`\Omega^\perp`, and the projected translations :math:`P_\Omega U`: a group of motions of the plane, so the
    fibre is ``RealSpace(2).quotient(...)`` and has 0, 1 or 2 coordinates.  The invariant measure on lines,
    :math:`\mathrm{d}A_\perp\,\mathrm{d}\Omega` per unit measure of :math:`U`, is the fibre's orbit volume times the speed
    :math:`|P_{U^\perp}\Omega|` (:meth:`Realization.projected_speed <orpheus.geometry.symmetry.Realization.projected_speed>`,
    the Jacobian of the unit cell of :math:`U` projected onto the impact plane) times the direction measure.  The law it
    is held to is Cauchy's: the integral of a body's chord length against it is :math:`4\pi` times the body's measure per
    unit of :math:`U` (``tests/gates/geometry/test_oriented_lines.py``).

    **Admission.** A line orbit space is admitted where the group's point orbit space and its direction orbit space are:
    the group of a body is its own point stabiliser (a body invariant under a group is invariant under the group's point
    stabiliser, which has the same point orbits), and its linear part has an orbit space of the sphere.  ⚠ The point law
    is not the line law: :math:`SO(2)_z` with the axial translations has the point orbits of :math:`D_{\infty h}` with
    them and not their line orbits (the moment's axial component is invariant under the first and flipped by a mirror of
    the second).  So a group that is not its own point stabiliser is refused: its line orbit space is another space, which
    is not built.  SCOPE-BOUNDARY[line-stabiliser] machinery: the stabiliser of the line orbits (the largest group with a
    group's line orbits), which would admit such a group under its own name.
    ruling: the orchestrator, 2026-12-16, reported to the maintainer; recorded on the theory page of lines and chords.
    revisit: a reader that asks the lines modulo a group which is not the symmetry group of a body.

    Attributes
    ----------
    by:
        The group, as the spatial quotient names it (its orbit stabiliser).
    """

    by: Realization
    base: OrientedLines = field(default=ORIENTED_LINES, init=False, repr=False)

    def _assert_base(self) -> None:
        """Nothing to refuse: the base is the oriented lines, a field no constructor sets."""

    def _admission(self) -> None:
        stabiliser = self.by.orbit_stabiliser
        if stabiliser != self.by:
            raise ValueError(
                f"{self.name}: {_LINE_STABILISER_BOUNDARY}: a line quotient is built for the symmetry group of a body, "
                f"which is its own point stabiliser; {self.by.name} is not (its point stabiliser is {stabiliser.name}), and "
                f"its line orbits are not {stabiliser.name}'s, so its line orbit space is another space, which is not built."
            )
        self.spatial  # noqa: B018  the point orbit space's admission is the line quotient's first
        self.direction_factor  # noqa: B018  and the direction orbit space's the second

    @functools.cached_property
    def spatial(self) -> "FlatQuotient":
        """The orbit space of points under the same group, whose image of a line the chord reads."""
        return RealSpace(3).quotient(self.by)

    @functools.cached_property
    def direction_factor(self) -> Quotient:
        r"""The base of the bundle: :math:`S^2/\mathrm{lin}(G)`."""
        return SPHERE.quotient(self.by.linear_part())

    def over(self, direction: ArrayLike) -> "LineFibre":
        r"""The fibre over the unit ``direction`` :math:`\Omega`: :math:`\Omega^\perp` modulo :math:`H_\Omega` and
        :math:`P_\Omega U`, as an orbit space of the plane in impact axes of :math:`\Omega^\perp` (:class:`LineFibre`).

        The fibre answers for the direction asked.  Its group is read at the direction's representative
        :math:`\Omega_0 = g\Omega` on the direction quotient's chamber, where the isotropy is coordinate-aligned
        (:meth:`Quotient.carry` gives :math:`g`, :meth:`Quotient.representative` the point, exact to an ulp): the impact
        axes are built at :math:`\Omega_0` (:meth:`ImpactAxes.at`) and carried back by :math:`g^{-1}`, so the planar
        group, read in the axes, is the same at :math:`\Omega` and at :math:`\Omega_0`, and the fibre over every direction
        of an orbit has one orbit volume.

        ⚠ The fibre's orbit volume is the fibre's own.  At a direction with a larger isotropy than the generic one (on a
        mirror, on the rotation axis) it is that fibre's orbit volume, which is not the density of the disintegration of
        the line measure there: the directions of larger isotropy have measure zero, and the disintegration's density is
        the generic one (``test_one_reading_stands_for_the_generic_stratum``; the cp solver's direction :math:`e_x` reads
        the generic value on the 1-D cylinder and the sphere).

        Raises
        ------
        ValueError
            When :math:`\Omega` lies in the span :math:`U` of the translations (the slab's in-plane directions, the
            cylinder's axis, every direction of :math:`E(3)`): a translation along each line then fixes it, so the line's
            stabiliser is not compact and the lines carry no measure per unit measure of :math:`U`.  This is exactly
            where :math:`P_\Omega U` loses rank, and where the speed :math:`|P_{U^\perp}\Omega|` vanishes.
        """
        omega = np.asarray(direction, dtype=float).reshape(-1)
        refusal = Line.direction_refusal(omega) if omega.shape == (3,) else "a direction of R^3 has three components"
        if refusal is not None:
            raise ValueError(f"{self.name}: the fibre is asked over the direction of a line; {refusal}; got {omega.tolist()}")
        speed = float(self.by.projected_speed(omega))
        translations = self.by.translation_axes
        if speed <= _MEMBERSHIP_ATOL:
            raise ValueError(
                f"{self.name}: the direction {omega.tolist()} lies in the span of the translations along "
                f"{[AXIS_NAMES[u] for u in translations]}, so a translation along each line fixes it: the stabiliser of a "
                f"line is not compact and the lines have no measure per unit measure of the translations"
            )
        df = self.direction_factor
        g = df.carry(omega)
        representative = df.representative(omega[None, :])[0]
        isotropy = df.isotropy(representative)
        axes = ImpactAxes.at(representative, translations)
        e = axes.columns
        motions = tuple(_rigid(e.T @ m.linear @ e) for m in isotropy.representatives)
        twists = tuple((e.T @ W @ e, np.zeros(2)) for W in isotropy.rotation_generators)
        twists += tuple((np.zeros((2, 2)), np.eye(2)[j]) for j in axes.steps)
        planar = Realization.generated_by(motions, twists, Lattice(CoordinateSubspace(2, ()), ()))
        return LineFibre(self, omega, axes.carried_by(g.linear.T), RealSpace(2).quotient(planar.orbit_stabiliser), speed)


@dataclass(frozen=True, eq=False)
class ImpactAxes:  # concept: orbit | role: component | kind: element
    r"""An orthonormal pair :math:`(e_1, e_2)` of the impact plane :math:`\Omega^\perp` of a fibre, with the axes among
    them that the projected translations :math:`P_\Omega U` span: the two facts the fibre's planar group is read in.

    Attributes
    ----------
    columns:
        :math:`(e_1, e_2)` as the columns of a ``(3, 2)`` array.
    steps:
        The indices of the axes the projected translations span: ``()`` with no translation, ``(1,)`` with one (it lies
        along :math:`e_2`), ``(0, 1)`` with two (they span the plane, since :math:`\Omega \notin U`).
    """

    columns: NDArray
    steps: "tuple[int, ...]"

    @classmethod
    def at(cls, omega: NDArray, translations: "tuple[int, ...]") -> "ImpactAxes":
        r"""The axes at :math:`\Omega`: :math:`e_2 = P_\Omega e_a / |P_\Omega e_a|` and :math:`e_1 = e_2 \times \Omega`
        (right-handed), where :math:`a` is the translation axis least aligned with :math:`\Omega`, else the coordinate axis
        least aligned with it (the last on a tie); a single projected translation then lies along :math:`e_2`."""
        least_aligned = sorted(range(3), key=lambda i: (abs(omega[i]), -i))
        candidates = [a for a in least_aligned if a in translations] + least_aligned
        along = next(v for v in (np.eye(3)[a] - omega * omega[a] for a in candidates)
                     if float(scaled_norm(v)) > _MEMBERSHIP_ATOL)  # two coordinate axes never both lie along a unit Omega
        e2 = along / scaled_norm(along)
        e1 = np.cross(e2, omega)
        steps = {0: (), 1: (1,), 2: (0, 1)}[len(translations)]
        return cls(np.stack([e1 / scaled_norm(e1), e2], axis=1), steps)

    def carried_by(self, linear: NDArray) -> "ImpactAxes":
        """The axes moved by an orthogonal map, which commutes with the translations (an element of the group's linear
        part): the columns move and the steps stay."""
        return ImpactAxes(linear @ self.columns, self.steps)


@dataclass(frozen=True, eq=False)
class LineFibre:  # concept: orbit | role: component | kind: set
    r"""The fibre of a line quotient over one direction :math:`\Omega`: the lines along :math:`\Omega`, modulo the group,
    as the orbit space ``plane`` of the impact plane in the impact ``axes`` :math:`(e_1, e_2)` (:meth:`LineQuotient.over`).

    A line along :math:`\Omega` is its foot in :math:`\Omega^\perp`, and the foot read in the axes is a point of
    :math:`\mathbb{R}^2`; so the fibre's coordinates are the plane's orbit coordinates, its lines are the plane's section
    lift carried by the axes, and its density is the plane's orbit volume times the speed the group answers.

    Attributes
    ----------
    quotient:
        The line quotient it is a fibre of.
    direction:
        The direction :math:`\Omega` asked, ``(3,)``.
    axes:
        The impact axes of :math:`\Omega^\perp`: built at the direction's representative on the chamber and carried back
        to :math:`\Omega`, so they are right-handed with :math:`\Omega` where the carrying element is a rotation.
    plane:
        :math:`\mathbb{R}^2` modulo the isotropy and the projected translations read in the axes.
    speed:
        :math:`|P_{U^\perp}\Omega|` as the group answers it at :math:`\Omega`, constant on the direction's orbit.
    """

    quotient: LineQuotient
    direction: NDArray
    axes: ImpactAxes
    plane: "FlatQuotient"
    speed: float

    def lines(self, coordinates: ArrayLike) -> Line:
        """The representative lines at the plane's orbit coordinates ``(..., k)``: through the section lift carried by the
        axes, along the fibre's direction."""
        foot = self.plane.section_lift(np.asarray(coordinates, dtype=float)) @ self.axes.columns.T
        return Line.through(foot, np.broadcast_to(self.direction, foot.shape))

    def density(self, coordinates: ArrayLike) -> NDArray:
        r"""The density of :math:`\mathrm{d}A_\perp` at the plane's orbit coordinates ``(..., k)``, per unit measure of the
        translations: the plane's orbit volume at the lift's radius times :math:`|P_{U^\perp}\Omega|`.  :math:`2\pi b` on
        the sphere, :math:`2|P\Omega|` per unit height on the 1-D cylinder, :math:`|\Omega_x|` per unit area on the
        slab."""
        radius = scaled_norm(self.plane.section_lift(np.asarray(coordinates, dtype=float)))
        return self.plane.orbit_volume.at(radius) * self.speed

    def coordinates(self, lines: Line) -> NDArray:
        """The plane's orbit coordinates of lines along the fibre's direction: their feet read in the axes."""
        if not np.all(np.abs(lines.direction - self.direction) <= _MEMBERSHIP_ATOL):
            raise ValueError(f"{self.quotient.name}: the fibre over {self.direction.tolist()} holds the lines along it alone")
        return self.plane.orbit_coordinates(lines.foot.reshape(-1, 3) @ self.axes.columns).reshape(*lines.shape, -1)


@functools.cache
def _line_quotient(group: Realization) -> LineQuotient:
    """The memoised body of :meth:`OrientedLines.quotient`."""
    return LineQuotient(group)
