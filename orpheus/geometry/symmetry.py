r"""Subgroups of :math:`O(3)` — named, realized, and ordered by containment.

Quadrature *selection* is fundamentally a symmetry-matching problem.
A geometry has a natural symmetry group :math:`G_{\text{geom}}`
(slab :math:`\to` :math:`O(2)` about the slab normal, sphere :math:`\to`
:math:`O(3)`, hexagonal lattice :math:`\to` :math:`D_{6h}`, …) and an
angular quadrature carries an *invariance group*
:math:`G_{\text{quad}}` — the maximal subgroup of :math:`O(3)` that
permutes the quadrature nodes among themselves while preserving
weights. The selection rule is

.. math::
   :label: subgroup-of-o3-containment

   G_{\text{geom}} \subseteq G_{\text{quad}}
   \;\Longleftrightarrow\;
   \forall\, g \in G_{\text{geom}},\; g \in G_{\text{quad}}.

The "if and only if" is a tautology of subgroup containment, but its
*application* is non-trivial: given a geometry-quadrature pair, decide
whether the quadrature respects every symmetry the geometry exhibits.
A failure (e.g. integrating an :math:`O_h`-symmetric flux against an
:math:`SO(2)`-only product quadrature) introduces spurious
azimuthal-symmetry breaking that pollutes higher-order moments — the
classical observation behind Lebedev grids in computational chemistry
(Lebedev 1976, Stiefel & Fässler 1979).

ORPHEUS's relevant subgroup lattice of :math:`O(3)` is **finite and small**: six named
groups plus the parameterised families :math:`C_n`, :math:`D_{nh}`,
:math:`\sigma_a`, :math:`SO(2)_a` and :math:`O(2)_a`, and every relation
in it is COMPUTED, never tabulated. :math:`\mathfrak{so}(3)` is simple and
three-dimensional, so its Lie subalgebras are :math:`\{0\}`, one line
:math:`\mathbb{R}\,[\hat a]_\times` per axis :math:`\hat a`, and
:math:`\mathfrak{so}(3)` itself: there is no two-dimensional one. A closed
subgroup of :math:`E(d)`, :math:`d \le 3`, is an extension of its linear part by its
translations, and is held as :class:`Realization`: the identity component (a basis of
twists, :class:`IdentityComponent`: the translations, a
:class:`CoordinateSubspace`, and a rotation part that is none, one axis with a pitch,
or :math:`\mathfrak{so}(3)`), a lattice of translations (:class:`Lattice`) and one
representative per connected component (:class:`CosetMotions`, or a
:class:`NamedPointGroup` for the finite families that are not coordinate signed
permutations). Containment, the normaliser, the identity component and the question
"does the connected part fix these nodes" are each ONE computation on that data, and a
group has ONE canonical form, built in the rationals at one door
(:meth:`Realization.generated_by`), so two generating sets of one group are one value.
The tag of :class:`SubgroupOfO3`, one of :class:`_NamedSubgroup`,
:class:`Cn`, :class:`Dnh`, :class:`Mirror`, :class:`SO2` and :class:`O2`, is
the group's name, and :func:`_realize` is the one place it is
read to build the realization, through the named constructors of :class:`Realization`.
A hand-written relation TABLE and a
hand-written dispatch ARM lived here until 2026-09-02, and each shipped a
false edge before it went (``_NAMED_LATTICE``'s ``D_nh ⊆ O2``, retired
2026-08-02; ``_axial_contains``'s ``SO2('x') ⊉ C_1``, retired 2026-09-02):
the argument for computing rather than hand-maintaining, made twice, in
two different shapes.

Whether a MEASURE is invariant under a group is the measure's question, and
it lives with the measure: :meth:`DiscreteMeasure.is_invariant_under
<orpheus.numerics.measure.DiscreteMeasure.is_invariant_under>` and its siblings
are compositions of the measure's own pushforward with its support's
:meth:`~orpheus.geometry.manifold.GSpace.action` (S5 of the numerics
untangling, 2026-10-19).  What is a statement about a GROUP acting on a POINT
SET, and needs nothing from a measure, lives here: the realized action of a
finite group on a point set (:class:`OrbitCertificate`), the candidate groups a
point set is worth testing against (:func:`candidate_groups`), and the walk of
the subgroup lattice that returns the maximal members satisfying a
downward-closed predicate (:func:`maximal_satisfying`, :func:`maximal_subgroups`).
Between R2 of #434 (2026-09-03) and S5 those lived in a separate
``invariance`` module, above ``measure``, which imported it back: a cycle the
concept-order gate held as pending.  This module imports, from orpheus, only
:mod:`orpheus.geometry.transformation`, :mod:`orpheus.geometry.deck`,
:mod:`orpheus.geometry.faces` (the axis letters), :mod:`orpheus.values.content` (the
content identity of a group) and
:mod:`~orpheus.geometry.roots_of_unity` — a numpy-only leaf (`[M]`
2026-10-22: its imports are ``numpy`` and ``numpy.typing``), and it must STAY
below :mod:`~orpheus.geometry.spatial_group`, which imports it, and below
``numerics.measure`` and ``geometry.manifold``, because the day it imports either
this module re-acquires a cycle: a group is a group.

References
----------

* Hamermesh, M. (1962). *Group Theory and Its Application to Physical
  Problems*. Addison-Wesley. §2.5 (finite point groups), §9.4
  (octahedral and icosahedral groups).
* Stiefel, E. and Fässler, A. (1979). *Group Theoretical Methods and
  Their Applications*. Birkhäuser. Chapters 4-5 (crystallographic
  point groups, invariant theory of finite groups).
* Lebedev, V.I. (1976). "Quadratures on a sphere." *USSR Computational
  Mathematics and Mathematical Physics* **16**(2), 10-24. The
  octahedral-invariant construction the :math:`O_h` invariance check
  (:meth:`~orpheus.numerics.measure.DiscreteMeasure.is_invariant_under`) validates.
* Carlson, B.G. and Lathrop, K.D. (1968). "Transport theory: the
  method of discrete ordinates." In *Computing Methods in Reactor
  Physics*, Greenspan, Kelber, Okrent, eds., Gordon & Breach.
  Level-symmetric :math:`S_N` quadratures, also :math:`O_h`-invariant
  by construction.

See Also
--------

:ref:`discrete-measures` (theory page) — section "Symmetry groups for
quadrature invariance" — narrates how invariance ties into the
quadrature-admission legs of the registry:
:meth:`AngularSymmetry.admits_domain
<orpheus.numerics.quadrature.registry.AngularSymmetry.admits_domain>` consults
:meth:`SubgroupOfO3.contains` and
:meth:`AngularSymmetry.admits_symmetry
<orpheus.numerics.quadrature.registry.AngularSymmetry.admits_symmetry>` the
measure's own nodes.  (This paragraph said "Issue 5 … will install" until
2026-09-03.)
"""

from __future__ import annotations

import functools
import itertools
import operator
from dataclasses import dataclass, field
from functools import cached_property
from enum import Enum
from fractions import Fraction
from typing import Callable, ClassVar, Iterable, Literal, SupportsIndex

import numpy as np

from orpheus.geometry.transformation import (
    Permutation,
    RigidMotion,
    close_group as _close_rigid_motions,
)

from orpheus.values.content import ContentIdentity

from .deck import mirror_motion
from .faces import AXIS_INDEX, AXIS_NAMES
from .roots_of_unity import roots_of_unity


#: The absolute tolerance under which two realized operators, or a vector and
#: its image, are the same ELEMENT — the one band for every element-level
#: comparison a :class:`Realization` makes (membership, containment, the
#: normaliser).  Absolute, never relative: `[M]` ``np.allclose``'s default
#: ``rtol=1e-5`` on a unit component turned a written ``atol=1e-12`` into an
#: effective 1e-5 (elegance review, 2026-09-02).  The realized worst near-fix
#: residual over every shipped finite tag is 6.7e-16 and the realized
#: elements' orthogonality defect 1.3e-15 (qa census, 2026-09-02), so the band
#: is slack by six orders either way; what matters is that it is ONE band.
#: (Named ``_MEMBERSHIP_ATOL`` until 2026-09-02, when the same name in
#: ``manifold.py`` — a POINT on a manifold, 1e-12 — made a grep answer twice.)
_ELEMENT_ATOL: float = 1e-9

#: :math:`I_3`, minted once — every zero-dimensional membership test compares to it.
_IDENTITY_3: np.ndarray = np.eye(3)


# ---------------------------------------------------------------------------
# Group enumeration
# ---------------------------------------------------------------------------


class _NamedSubgroup(Enum):  # concept: group | role: part | kind: set
    """Named, parameter-free subgroups of :math:`O(3)`.

    Parameterised families (:class:`Cn`, :class:`Dnh`, :class:`Mirror`,
    :class:`SO2`, :class:`O2`) are separate types so their parameter — an
    order, or an axis — is type-safe without dragging parameters into the
    enum machinery. Two entries have LEFT this enum for that reason, each
    after shipping a wrong answer: ``Z2`` became ``Mirror(axis)`` on
    2026-08-02 and ``SO2`` became ``SO2(axis)`` on 2026-09-01 (tracker
    2.4 of the angular-spaces campaign, #429).
    """

    Trivial = "Trivial"        # {e}
    Dinfh = "Dinfh"            # D_∞h — the FULL cylindrical group (see below)
    OctahedralOh = "Oh"        # full octahedral group, 48 elements
    IcosahedralIh = "Ih"       # full icosahedral group, 120 elements
    SO3 = "SO3"                # proper rotations of the sphere
    O3 = "O3"                  # orthogonal group of R^3 (top of lattice)

    # ``Dinfh`` was named ``O2`` until 2026-08-02, and the name was
    # wrong in a load-bearing way. The entry is REALIZED as axial
    # rotations + σ_h, which is C_∞h; true O(2) embedded in 3-D is
    # C_∞v (rotations + VERTICAL mirrors) — and since 2026-09-02 THAT
    # group ships as the axis-parameterised :class:`O2` (#432): the
    # stabiliser of the axis vector, which is what the old name should
    # have meant. Neither D_∞h nor O(2)_a contains D_{nh}, because
    # D_{nh} carries C₂ axes lying IN the plane, and those flip the
    # axis — so the lattice's asserted ``D_nh ⊆ O2`` was false under
    # both readings, and a committed test pinned it.
    #
    # D_∞h — C_∞ rotations, the in-plane C₂ axes, σ_h, the vertical
    # mirrors and the improper products — DOES contain every D_{nh},
    # so the relation the test asserted is correct once the name is.
    # (It is the continuous symmetry an axisymmetric cylinder HAS; the
    # geometry table does not spend it — `[M]` 2026-09-02 the cylinder
    # row's ``spent`` group is ``Trivial`` and nothing outside
    # this module and its tests consumes ``Dinfh``.) In the new
    # vocabulary it is the stabiliser of the z-axis as a LINE,
    # D_∞h = O(2)_z × {e, σ_h}, and ``Dinfh.contains(O2("z"))`` is the
    # edge that says so.


@dataclass(frozen=True)
class Cn:  # concept: group | role: part | kind: set
    """Cyclic group :math:`C_n` of :math:`n`-fold proper rotations
    about a fixed axis.

    Parameters
    ----------
    n : int
        Order of the cyclic group; must be :math:`\\ge 1`. ``Cn(1)``
        is the trivial group; ``Cn(2)`` is the rotation-only sibling
        of :class:`Mirror` — ``Cn(2)`` is specifically the
        :math:`180^{\\circ}`-ROTATION group (:math:`\\det = +1`), where a
        mirror is a reflection (:math:`\\det = -1`). Same order, different
        group, and the two spellings exist to keep them apart.
    """

    n: int

    def __post_init__(self) -> None:  # pragma: no cover - guard
        if self.n < 1:
            raise ValueError(f"Cn requires n >= 1, got n={self.n}")


@dataclass(frozen=True)
class Dnh:  # concept: group | role: part | kind: set
    """Dihedral group :math:`D_{nh}` of order :math:`4n`.

    :math:`D_{nh}` is the full symmetry group of an :math:`n`-prism:
    :math:`n` proper rotations about the principal axis, :math:`n`
    rotations through perpendicular :math:`C_2` axes, plus a horizontal
    mirror plane and the improper rotations that combine these.

    Parameters
    ----------
    n : int
        Order of the principal axis; must be :math:`\\ge 1`. Common
        cases for ORPHEUS: ``Dnh(2)`` for rectangular Cartesian 2-D
        geometries, ``Dnh(4)`` for square lattices, ``Dnh(6)`` for
        hexagonal lattices (forward-looking — not yet consumed).
    """

    n: int

    def __post_init__(self) -> None:  # pragma: no cover - guard
        if self.n < 1:
            raise ValueError(f"Dnh requires n >= 1, got n={self.n}")


@dataclass(frozen=True)
class Mirror:  # concept: group | role: part | kind: set
    r"""The order-2 reflection group :math:`\{e, \sigma_a\}`.

    **Parameterised by the plane, because the plane is not a
    convention.** This family replaced a parameter-free ``Z2`` entry on
    2026-08-02, and the entry was wrong in a way no test could see.

    ``Z2`` was realized as :math:`\sigma_z` while its docstring said
    *"pick* :math:`z \to -z` *as a canonical representative; any single
    reflection works, the choice is convention"*. `[M]` That is false on
    a rule this tree ships: ``product(4, 3)`` is closed under
    :math:`\sigma_z` and **not** under :math:`\sigma_x`, and ``Z2``
    answered ``True``. The claim survived because every fixture that
    reached it was symmetric in all three planes, where the answer is
    ``True`` either way — a degenerate fixture masking an overload, one
    more instance of the pattern this campaign keeps finding.

    Worse, the tag meant two DIFFERENT things by node shape: the 3-D arm
    tested :math:`\sigma_z`, the 1-D arm tested :math:`x \to -x` on the
    single coordinate (plane-free). The tree's canonical embedding of a
    polar marginal is :math:`(\mu, 0, 0)` (see
    :meth:`~orpheus.numerics.quadrature.directional.Quadrature.axis_cosines`),
    so the slab mirror :math:`\mu \to -\mu` **is** :math:`\sigma_x` — a
    different matrix from the one the 3-D arm used. `[M]` On an
    ASYMMETRIC :math:`\mu`-set the two arms disagree: the 3-D arm
    certifies ``True`` for a set that violates :math:`\mu \to -\mu`,
    which is a false certification in the dangerous direction (the
    ERR-072 family).

    Naming the plane is what makes the two arms say the same thing. On a
    1-D measure embedded as :math:`(\mu, 0, 0)`, :math:`\sigma_y` and
    :math:`\sigma_z` fix every node **pointwise** — so they hold
    trivially, and :math:`\sigma_x` is the one real test. That is now
    derived from the embedding rather than asserted by a branch.

    Parameters
    ----------
    axis : str
        The mirror's NORMAL, one of ``"x"`` / ``"y"`` / ``"z"``; the
        plane is the one perpendicular to it through the origin. So
        ``Mirror("z")`` is :math:`\sigma_h` for an axial geometry and
        ``Mirror("x")`` is the slab's polar mirror.

    See Also
    --------
    Cn
        The PROPER order-2 sibling is ``Cn(2)`` — a rotation, not a
        reflection. Keeping the two spellings distinct is the point:
        ``Mirror`` has :math:`\det = -1` and therefore lies in no
        proper-rotation group.
    """

    axis: str

    def __post_init__(self) -> None:  # pragma: no cover - guard
        if self.axis not in AXIS_NAMES:
            raise ValueError(
                f"Mirror requires axis in x/y/z, got {self.axis!r}. The "
                f"axis names the mirror's NORMAL; there is no unnamed "
                f"reflection, which is exactly what the retired Z2 tag "
                f"pretended there was."
            )


@dataclass(frozen=True)
class SO2:  # concept: group | role: part | kind: set
    r"""The continuous group :math:`C_\infty` of proper rotations about a
    named coordinate axis.

    **Parameterised by the axis, because the axis is not a convention** —
    the ruling :class:`Mirror` records for the plane, reached the same
    way, one month later. Until 2026-09-01 this was the parameter-free
    named entry ``SO2``, realized about :math:`z`: its exactness test
    asked whether every node had :math:`\rho = \sqrt{x^2 + y^2} = 0`.
    The slab's polar marginal embeds along :math:`x`, so `[M]`
    ``SO2.is_invariant`` read ``False`` on the one shipped rule whose
    orbit space IS :math:`S^2/SO(2)` — the axis-convention collision
    the angular-spaces plan (#429) recorded as its Part IV obstacle 1.

    The tree genuinely carries two poles, so no fiat can settle it. The
    slab and sphere geometries, and the real spherical-harmonic basis
    (``cos θ = μ_x`` in ``_evaluate_real_sh``), are about :math:`x`;
    the product rules, :math:`C_n`, :math:`D_{nh}` and
    :math:`D_{\infty h}` are about :math:`z`. One Gauss–Legendre rule on
    :math:`\mu` serves BOTH — as the slab's rule on :math:`S^2/SO(2)_x`
    and as the polar factor of a product on :math:`S^2/SO(2)_z` — so the
    group a marginal was quotiented by cannot be spelled without its axis,
    and two orbit spaces that differ only in the axis must not compare
    equal.

    Parameters
    ----------
    axis : str
        The rotation axis, one of ``"x"`` / ``"y"`` / ``"z"``.
        ``SO2("x")`` is the group the slab and sphere geometries spend
        (:data:`~orpheus.numerics.quadrature.registry.GEOMETRY_ANGULAR_SYMMETRY`).
        ``SO2("z")`` is the one the finite families sit inside —
        :math:`C_n \subset SO(2)_z \subset D_{\infty h}` — because those
        are realized about :math:`z` in the standard setting; a
        :math:`C_n` lies in no other axis's rotation group.

    See Also
    --------
    Mirror
        The reflection family, parameterised for the same reason.
    Cn
        The finite cyclic subgroups, about :math:`z` only. They are not
        axis-parameterised: no consumer has yet needed a :math:`C_n`
        about another axis, and the project unifies after the second
        instance, not before it.
    """

    axis: str

    def __post_init__(self) -> None:  # pragma: no cover - guard
        if self.axis not in AXIS_NAMES:
            raise ValueError(
                f"SO2 requires axis in x/y/z, got {self.axis!r}. The axis "
                f"names the rotation axis; there is no unnamed axial "
                f"rotation group, which is exactly what the retired bare "
                f"SO2 entry pretended there was."
            )


@dataclass(frozen=True)
class O2:  # concept: group | role: part | kind: set
    r"""The continuous group :math:`O(2)_a = C_{\infty v}` — the stabiliser
    of a named coordinate axis in :math:`O(3)`.

    Every rotation about the axis :math:`a` **and** every reflection in a
    plane CONTAINING it:

    .. math:: O(2)_a \;=\; \{\, g \in O(3) : g\,\hat e_a = \hat e_a \,\},

    the subgroup fixing the axis vector pointwise. Its identity component
    is :class:`SO2` (the proper half); the other component is the coset
    :math:`SO(2)_a\,\sigma_v` of the vertical mirrors. Embedded in three
    dimensions it is the point group :math:`C_{\infty v}` — NOT
    :math:`C_{\infty h}` (rotations plus the mirror PERPENDICULAR to the
    axis, which flips :math:`\hat e_a`), and not :math:`D_{\infty h}`,
    which is the stabiliser of the axis as a LINE,
    :math:`\{g : g\hat e_a = \pm\hat e_a\} = O(2)_a \times \{e, \sigma_h\}`.

    **Why it exists (#432, 2026-09-02): an orbit space is named by the
    LARGEST group with its orbits.** The :math:`SO(2)_a`-orbits on
    :math:`S^2` are the circles of constant :math:`\mu = \Omega \cdot
    \hat e_a`, and the group carrying every one of those circles onto
    itself is exactly the stabiliser of :math:`\hat e_a` — a vertical
    mirror reflects each circle into itself. So the invariant rings
    coincide,

    .. math:: \mathbb{R}[x]^{SO(2)_a} \;=\; \mathbb{R}[x]^{O(2)_a}
              \;=\; \mathbb{R}[\,x_a,\; x_b^2 + x_c^2\,],

    the orbit-space derivation is one procedure with one output, and the
    catalogue entry :math:`S^2/O(2)_a` records THIS group
    (``manifold._sphere_mod_o2``; asking for the quotient by
    :math:`SO(2)_a` is refused with the theorem, at the catalogue door and
    at :class:`~orpheus.geometry.manifold.Quotient`'s construction, both
    reading :attr:`SubgroupOfO3.orbit_stabiliser`). A basis on that
    entry — the Legendre polynomials :math:`P_\ell(\mu)` — therefore
    declares the FULL group its functions have, and the frame's lattice
    gate admits it on a :math:`\sigma_b`-folded rule (:math:`b \ne a`)
    because :math:`\sigma_b \in O(2)_a`. Until this member existed
    :attr:`~orpheus.numerics.basis.base.Basis.invariance_group` could only
    be DERIVED as the strict lower bound :math:`SO(2)_a`, and that
    mathematically admissible pairing was over-refused.

    ⚠ **The name has history.** ``O2`` was the name of the
    :math:`D_{\infty h}` entry until 2026-08-02 and was retired because
    that entry realizes :math:`C_{\infty h}` (see the note on
    :class:`_NamedSubgroup`). This class is the *other* group — the one the
    old name should have meant — and it is axis-parameterised for the
    reason :class:`SO2` is: the tree carries two poles.

    **Exact invariance.** A finite point set is :math:`O(2)_a`-closed iff
    every node lies ON the axis — the same criterion as :math:`SO(2)_a`,
    since :math:`SO(2)_a \subseteq O(2)_a` forces axis support and a point
    on the axis is fixed by every vertical mirror — decided, never sampled
    (ERR-072).

    Parameters
    ----------
    axis : str
        The fixed axis, one of ``"x"`` / ``"y"`` / ``"z"``. ``O2("x")`` is
        the group the slab and sphere geometries spend
        (:data:`~orpheus.numerics.quadrature.registry.GEOMETRY_ANGULAR_SYMMETRY`):
        a slab is invariant under every rotation about its normal AND
        under :math:`y \to -y`, which is why its flux depends on
        :math:`\Omega` only through :math:`\mu`.

    See Also
    --------
    SO2
        The proper half — the identity component.
    """

    axis: str

    def __post_init__(self) -> None:  # pragma: no cover - guard
        if self.axis not in AXIS_NAMES:
            raise ValueError(
                f"O2 requires axis in x/y/z, got {self.axis!r}. The axis "
                f"names the axis the group fixes; there is no unnamed "
                f"axial group, for the reason there is no unnamed axial "
                f"rotation group."
            )


# ---------------------------------------------------------------------------
# Public façade
# ---------------------------------------------------------------------------


@dataclass(frozen=True, slots=True)
class SubgroupOfO3:  # concept: group | role: head | kind: set
    """Subgroup-of-:math:`O(3)` lattice with containment + invariance checks.

    Class attributes (named entries) are pre-instantiated singletons:

    .. code-block:: python

        SubgroupOfO3.Trivial
        SubgroupOfO3.Dinfh
        SubgroupOfO3.OctahedralOh
        SubgroupOfO3.IcosahedralIh
        SubgroupOfO3.SO3
        SubgroupOfO3.O3

    Parameterised families are constructors:

    .. code-block:: python

        SubgroupOfO3.Cn(6)        # cyclic order 6
        SubgroupOfO3.Dnh(6)       # dihedral D_6h (hex lattice)
        SubgroupOfO3.Mirror('z')  # {e, sigma_z} — the plane is named
        SubgroupOfO3.SO2('x')     # rotations about x — the axis is named
        SubgroupOfO3.O2('x')      # rotations about x AND the mirrors through it

    Containment via :meth:`contains` implements
    :eq:`subgroup-of-o3-containment`, COMPUTED from the two groups'
    :attr:`realization`.  Whether a measure is invariant under this group is
    the MEASURE's question — :meth:`DiscreteMeasure.is_invariant_under
    <orpheus.numerics.measure.DiscreteMeasure.is_invariant_under>` (R2 of
    #434; until 2026-09-03 an ``is_invariant`` method lived here and dragged
    the measure module into this one's imports).

    A frozen value type, like every tag it wraps and every
    :class:`~orpheus.geometry.manifold.Manifold` that carries one as a field:
    `[M]` 2026-09-02, with a writable slot, ``g._tag = …`` succeeded and moved
    ``hash(quotient)`` from under three memos keyed on it.
    """

    #: The tag — the group's IDENTITY and name: a named enum member or a
    #: parameterised family.  Every question about the group is answered by
    #: its :attr:`realization`, derived from the tag once and cached.
    _tag: "_NamedSubgroup | Cn | Dnh | Mirror | SO2 | O2"

    # Pre-instantiated named singletons — assigned at module scope below,
    # after the class and ``_NamedSubgroup`` are fully defined.  Declared
    # here as ClassVars so the public ``SubgroupOfO3.Trivial`` / ``.OctahedralOh``
    # / ... access surface is statically known. ``SO2``, ``O2`` and ``Mirror``
    # are NOT here: all three are axis-parameterised constructors below.
    Trivial: ClassVar["SubgroupOfO3"]
    Dinfh: ClassVar["SubgroupOfO3"]
    OctahedralOh: ClassVar["SubgroupOfO3"]
    IcosahedralIh: ClassVar["SubgroupOfO3"]
    SO3: ClassVar["SubgroupOfO3"]
    O3: ClassVar["SubgroupOfO3"]

    def __post_init__(self) -> None:
        # C_1 IS the trivial group: one group, one spelling — #432's naming
        # law applied to the finite families.  `[M]` 2026-09-02 a second
        # value for {e} gave a different orbit_stabiliser, a different hash,
        # and an EMPTY `_maximal` (each spelling "strictly" contained the
        # other).  Normalised here, on the type, so no constructor can mint
        # the second spelling.
        if isinstance(self._tag, Cn) and self._tag.n == 1:
            object.__setattr__(self, "_tag", _NamedSubgroup.Trivial)

    # --- Constructors ----------------------------------------------------

    @classmethod
    def _from_named(cls, name: _NamedSubgroup) -> "SubgroupOfO3":
        return cls(name)

    @classmethod
    def Cn(cls, n: int) -> "SubgroupOfO3":
        """Cyclic group :math:`C_n` of :math:`n`-fold proper rotations.
        ``Cn(1)`` IS :attr:`Trivial` — one group, one spelling."""
        return cls(Cn(n))

    @classmethod
    def Dnh(cls, n: int) -> "SubgroupOfO3":
        """Dihedral group :math:`D_{nh}` of order :math:`4n`."""
        return cls(Dnh(n))

    @classmethod
    def Mirror(cls, axis: str) -> "SubgroupOfO3":
        r"""Reflection group :math:`\{e, \sigma_a\}` about the plane
        normal to ``axis``. Replaced the parameter-free ``Z2`` on
        2026-08-02 — see :class:`Mirror` for why the plane is not a
        convention."""
        return cls(Mirror(axis))

    @classmethod
    def SO2(cls, axis: str) -> "SubgroupOfO3":
        r"""The axial rotation group :math:`C_\infty` about ``axis``.
        Replaced the parameter-free ``SO2`` entry on 2026-09-01 — see
        :class:`SO2` for why the axis is not a convention."""
        return cls(SO2(axis))

    @classmethod
    def O2(cls, axis: str) -> "SubgroupOfO3":
        r"""The stabiliser :math:`O(2)_a = C_{\infty v}` of ``axis`` — the
        rotations about it AND the mirrors through it. The group a
        :math:`\mu`-orbit space is named by (#432, 2026-09-02) — see
        :class:`O2`."""
        return cls(O2(axis))

    @property
    def rotation_axis(self) -> int | None:
        r"""The coordinate index of an AXIAL group's axis, else ``None``.

        ``SO2("x") → 0``, ``O2("x") → 0``, ``…("y") → 1``, ``…("z") → 2``:
        the two families whose every element fixes one coordinate axis
        pointwise — the proper rotations about it, and (for
        :math:`O(2)_a`, since 2026-09-02) those together with the mirrors
        through it. Every other subgroup answers ``None``, including the
        ones that CONTAIN axial rotations without fixing the axis
        (:math:`D_{\infty h}` flips it by :math:`\sigma_h`; :math:`SO(3)`
        and :math:`O(3)` move it) and the finite cyclic groups, which are
        realized about :math:`z` without naming it. The continuous dual of
        :attr:`mirror_axis`: it identifies the axis whose polar interval the
        group's orbit space on :math:`S^2` IS, which is what an orbit-space
        derivation (``manifold._sphere_mod_o2`` needs the invariant
        coordinate) and the orbit barycentre of a polar marginal
        (:meth:`Quotient.ambient_points
        <orpheus.geometry.manifold.Quotient.ambient_points>` puts :math:`\mu`
        on THIS axis) read off it.
        """
        tag = self._tag
        if isinstance(tag, (SO2, O2)):
            return AXIS_INDEX[tag.axis]
        return None

    @property
    def is_trivial(self) -> bool:
        r"""``True`` for :math:`\{e\}` — the one group that acts trivially on
        every orbit space, admitted on every base by the catalogue door
        (which reads this, not the NAME — #434 R4)."""
        return self._tag is _NamedSubgroup.Trivial

    @property
    def realization(self) -> "Realization":
        r"""The group as what it IS — its identity component and one
        representative per connected component (:class:`Realization`),
        derived from the tag once (:func:`_realize`) and cached.  Every
        predicate on this class is a computation on it.  ⚠ Not to be confused
        with :attr:`~orpheus.geometry.manifold.Quotient.realization`, which
        is the MANIFOLD an orbit space is (``Ball(2)`` for
        :math:`S^2/\sigma_y`): a group's realization is its structure, an
        orbit space's is its shape."""
        return _realize(self._tag)

    @property
    def dim(self) -> int:
        r"""The group's dimension as a Lie group — 0 for a finite member, 1 for
        the axial families and :math:`D_{\infty h}`, 3 for :math:`SO(3)` and
        :math:`O(3)`.  Read off the identity component, which is the half that
        has one.  ⚠ **NOT** what an orbit space's dimension law subtracts: that
        is the generic ORBIT's dimension (:meth:`generic_orbit_dimension`), and
        ``dim H`` is wrong for :math:`O(3)` on :math:`S^2` (3, orbits 2) and
        :math:`SO(3)` on :math:`\mathbb{R}^3` — a law spelled ``base.dim -
        by.dim`` would give −1 and 0 (#434 R4, 2026-09-03)."""
        return self.realization.component.dim

    def generic_orbit_dimension(self, points: np.ndarray) -> int:
        r"""The dimension of this group's generic orbit through ``points`` —
        the largest :math:`G^0`-orbit over the probe set
        (:meth:`IdentityComponent.orbit_dimension`; the coset representatives
        move orbits without changing their dimension).  ⚠ NOT :attr:`dim`:
        :math:`O(3)` has :math:`\dim 3` and 2-dimensional orbits on
        :math:`S^2`.  The one surface :mod:`~orpheus.geometry.manifold`'s
        dimension law reads."""
        return self.realization.component.orbit_dimension(points)

    @property
    def orbit_stabiliser(self) -> "SubgroupOfO3":
        r"""The largest subgroup of :math:`O(3)` with this group's orbits —
        the group an orbit space is NAMED BY.

        Two groups with the same orbits on :math:`S^2` have the same
        invariant ring, hence ONE orbit space; so a catalogue entry
        :math:`S^2/H` is keyed on the LARGEST such group, and asking for
        the quotient by a smaller orbit-equivalent one is refused with this
        answer — at construction, by
        :class:`~orpheus.geometry.manifold.Quotient`, and at the catalogue
        door (#432, 2026-09-02).  Well-defined: the elements of
        :math:`O(3)` carrying every :math:`H`-orbit onto itself form a group
        containing :math:`H` with the same orbits, and every group with
        those orbits lies inside it.

        Exactly two FAMILIES are not their own stabiliser (`[M]` 4 of 26
        distinct members: :math:`SO(2)_x`, :math:`SO(2)_y`, :math:`SO(2)_z`,
        :math:`SO(3)`) — the CONNECTED groups, whose improper extension fixes
        every invariant:

        * :math:`SO(2)_a \to O(2)_a`:
          :math:`\mathbb{R}[x]^{SO(2)_a} = \mathbb{R}[x]^{O(2)_a} =
          \mathbb{R}[x_a,\, x_b^2 + x_c^2]` — a vertical mirror carries
          each constant-:math:`\mu` circle onto itself (:class:`O2`).
        * :math:`SO(3) \to O(3)`: :math:`\mathbb{R}[x]^{SO(3)} =
          \mathbb{R}[x]^{O(3)} = \mathbb{R}[\,|x|^2\,]` — the orbits are
          the spheres, and :math:`S^2/SO(3) = S^2/O(3)` is a point.

        Every other member answers itself.  `[R]` for a FINITE group an
        isometry that carries every orbit onto itself agrees with one
        element on an open set of points, hence everywhere — so
        :math:`\{e\}`, :math:`C_n`, :math:`D_{nh}` (with :math:`D_{1h}`),
        :math:`\sigma_a`, :math:`O_h`, :math:`I_h` are each their own;
        :math:`D_{\infty h}`, :math:`O(2)_a` and :math:`O(3)` are the
        stabilisers of their own orbit families (the latitude-circle pairs
        about :math:`z`, the circles about :math:`a`, the sphere).
        `[M]` 2026-09-02 the two non-identity cases are the two whose
        orbit-space entry the two groups would otherwise DUPLICATE:
        ``Quotient.descending_slots`` under ``O2(a)`` and under the
        pre-#432 ``SO2(a)`` entry are ``array_equal`` at every axis and
        :math:`L \le 4` — the invariant rings realized, not asserted.
        """
        realization = self.realization
        if realization.is_finite:
            return self
        if realization.component.dim == 3:
            return SubgroupOfO3.O3
        # A torus about a: the orbits are unions of circles about a.  When
        # the group acts trivially on the circles' heights (G ⊆ O(2)_a) the
        # partition's stabiliser is O(2)_a; when it pairs ±μ (D_∞h) it is the
        # stabiliser of the axis as a LINE, D_∞h(a) — the group itself.
        axial = SubgroupOfO3.O2(_letter_of(realization.component.axis))
        if axial.contains(self):
            return axial
        if self.contains(axial):
            return self
        raise NotImplementedError(
            f"the orbit stabiliser of {self.name} — a group with a torus "
            f"component neither inside nor containing {axial.name} — is not "
            f"spelled; no shipped member reaches this."
        )

    @property
    def mirror_axis(self) -> int | None:
        r"""The negated coordinate index for a single-mirror group, else None.

        ``Mirror("x") → 0``, ``Mirror("y") → 1``, ``Mirror("z") → 2``;
        every other subgroup (including those that CONTAIN mirrors)
        answers ``None`` — the property identifies the group whose sole
        non-identity element is one coordinate reflection, which is
        what a fold-aware consumer (the folded quadrature's σ-even
        harmonic sub-basis, Q5.6) needs to know.
        """
        tag = self._tag
        if isinstance(tag, Mirror):
            return AXIS_INDEX[tag.axis]
        return None

    # --- Repr / name -----------------------------------------------------

    def __repr__(self) -> str:
        tag = self._tag
        if isinstance(tag, _NamedSubgroup):
            return f"SubgroupOfO3.{tag.name}"
        if isinstance(tag, Cn):
            return f"SubgroupOfO3.Cn({tag.n})"
        if isinstance(tag, Dnh):
            return f"SubgroupOfO3.Dnh({tag.n})"
        if isinstance(tag, Mirror):
            return f"SubgroupOfO3.Mirror({tag.axis!r})"
        if isinstance(tag, SO2):
            return f"SubgroupOfO3.SO2({tag.axis!r})"
        if isinstance(tag, O2):
            return f"SubgroupOfO3.O2({tag.axis!r})"
        return f"SubgroupOfO3({tag!r})"

    @property
    def name(self) -> str:
        """Human-readable name for the group (used in error messages)."""
        tag = self._tag
        if isinstance(tag, _NamedSubgroup):
            return tag.value
        if isinstance(tag, (Cn, Dnh)):
            return _family_name(tag)
        if isinstance(tag, Mirror):
            return f"sigma_{tag.axis}"
        if isinstance(tag, SO2):
            # The orbit-space catalogue keys on this string, so an
            # axis-blind name would merge three quotients into one entry.
            return f"SO2_{tag.axis}"
        if isinstance(tag, O2):
            # `S^2/O2_x` is the slab's orbit space's name (#432).
            return f"O2_{tag.axis}"
        return repr(tag)

    # --- Containment lattice --------------------------------------------

    def is_subset_of_product(self, *, gamma: "SubgroupOfO3", kappa: "SubgroupOfO3") -> bool:
        r"""``True`` iff ``self ⊆ gamma · kappa`` — every element of this group
        is :math:`\gamma k` for some :math:`\gamma \in \Gamma`, :math:`k \in K`.
        Keyword-only, because the two factors play different ROLES — :math:`\Gamma`
        is enumerated and must be finite, :math:`K` may be continuous — and two
        same-typed positionals would let them swap silently.  (The ANSWER is
        symmetric: for a subgroup :math:`H = H^{-1}`, so :math:`H \subseteq
        \Gamma K \iff H^{-1} \subseteq K^{-1}\Gamma^{-1} = K\Gamma`; and
        :math:`\gamma^{-1}` ranges over :math:`\Gamma` exactly as :math:`\gamma`
        does — `[M]` 2026-09-03 the battery arms mutating either are EQUIVALENT
        mutants, 0 reds on 3297 rows, by these two identities and not by a
        missing gate.)

        The question a registry's stage 0 asks of a FOLD (R3 of #434,
        2026-09-03): a rule whose support was quotiented by :math:`H` is
        admissible for a geometry that SPENT :math:`K` in its dimensional
        reduction and whose solution still has the finite symmetry
        :math:`\Gamma` in the local frame iff :math:`H \subseteq \Gamma K` —
        the fold spent nothing the solution does not have.  :math:`\Gamma K`
        is a SET, not a group (:math:`\Gamma` need not normalise :math:`K`),
        and the test is TOTAL: no join, no coset space, no case that raises
        (the predecessor, ``manifold.spent_group``, raised on the induced
        arrow between two quotients — the coset arm that coverage decides).

        **Theorem — the two conjuncts, and why they are exact.**
        :math:`\Gamma K = \bigcup_{\gamma \in \Gamma} \gamma K` is a finite
        union of closed cosets.  :math:`H^0` is connected and contains
        :math:`e`, so it lies inside the single coset containing :math:`e` —
        and :math:`e \in \gamma K \Rightarrow \gamma \in K \Rightarrow \gamma K
        = K`, so that coset is :math:`K` itself: :math:`H \subseteq \Gamma K
        \Rightarrow H^0 \subseteq K^0`, the first conjunct, decided on the Lie
        algebras (:meth:`IdentityComponent.contains`).  Then :math:`H =
        \bigsqcup_r r H^0` over the coset representatives :math:`r` of
        :math:`H`, and with :math:`H^0 \subseteq K`: :math:`r H^0 \subseteq
        r K \subseteq \Gamma K \iff r \in \Gamma K \iff \exists \gamma:
        \gamma^{-1} r \in K` — the second conjunct, decided by
        :meth:`Realization.contains_element` over :math:`\Gamma`'s elements.
        Both implications reverse, so the predicate is the definition, not
        an approximation of it.  :math:`\Gamma` must be FINITE — its
        elements are enumerated — and a continuous :math:`\Gamma` is refused.

        `[M]` 2026-09-03 the PRODUCT is not either factor: :math:`O(2)_x
        \subseteq O_h \cdot SO(2)_x` while neither :math:`O_h` nor
        :math:`SO(2)_x` contains :math:`O(2)_x` — :math:`O(2)_x = SO(2)_x
        \sqcup \sigma_z\,SO(2)_x` and :math:`\sigma_z \in O_h` (`[M]` 217
        such triples over the 21 members ``docs/theory/foundations/manifolds.rst``
        enumerates; the count moves with the member set, the witness does
        not).  With :math:`\Gamma = \{e\}` it
        is :meth:`contains`, bit-equal on 441 of 441 ordered pairs.  The
        registry's shipped rows are its consumers and live in its docstring.
        """
        if not gamma.realization.is_finite:
            raise ValueError(
                f"'{self.name} ⊆ {gamma.name}·{kappa.name}' is decided over "
                f"{gamma.name}'s elements, so that factor must be finite; "
                f"{gamma.name} is continuous"
            )
        return self.realization.is_subset_of_product(
            gamma=gamma.realization, kappa=kappa.realization
        )

    def contains(self, other: "SubgroupOfO3") -> bool:
        r"""``True`` iff ``other ⊆ self`` in the :math:`O(3)` lattice.

        Implements :eq:`subgroup-of-o3-containment` by COMPUTATION on the two
        realizations (:meth:`Realization.contains`): the other group's
        identity component must lie in this one's — a torus in a torus iff the
        axes are parallel, anything in :math:`SO(3)`, :math:`\{e\}` in
        everything — and every one of the other group's coset representatives
        must be an ELEMENT of this group (:meth:`Realization.contains_element`,
        decided by which coset it lands in).  Containment is literal subgroup
        containment *in the standard setting* (principal axis along
        :math:`z`, vertex on :math:`x`), which is the question the
        quadrature-selection gate asks because a rule and its geometry are used
        in one frame; subconjugacy (:math:`\exists g: gHg^{-1} \le K`) is a
        different question and would get its own verb.

        The relations this computes, for the record and for the reader who
        wants the lattice at a glance: :math:`C_n \subseteq C_m` and
        :math:`D_{nh}` iff :math:`n \mid m`; :math:`C_n \subseteq SO(2)_z
        \subseteq D_{\infty h}` for every :math:`n`; :math:`D_{nh} \subseteq
        D_{\infty h}` and :math:`\not\subseteq O(2)_a` (its in-plane
        :math:`C_2` axes and :math:`\sigma_h` flip the axis); :math:`\sigma_b
        \subseteq O(2)_a` iff :math:`b \ne a`; :math:`D_{1h} = \{e, C_2^x,
        \sigma_y, \sigma_z\} \subseteq O(2)_x`; :math:`O_h \supseteq C_4,
        D_{4h}, C_2, D_{2h}` and the three coordinate mirrors (`[M]` — the
        comment that once called these "out of scope for the static lattice"
        was stale the day the finite arm was computed); :math:`O_h, I_h,
        D_{\infty h}, O(2)_a \not\subseteq SO(3)` (improper elements);
        :math:`SO(2)_a \subseteq O(2)_a \subseteq O(3)`; :math:`O(2)_z
        \subseteq D_{\infty h} = O(2)_z \times \{e, \sigma_h\}` and no
        other axis.  None of these is written down anywhere: each is what the
        two realizations say.

        Reflexivity (``self.contains(self) == True``) is a THEOREM of the
        realization — `[M]` 2026-09-03, ``realization.contains(itself)`` is
        ``True`` on all 31 expressible members — and the equality fast path
        in :func:`_tags_contain` is a cost memo on top of it (:math:`I_h`
        reflexivity is otherwise 120 × 120 element comparisons), not the
        reason it holds.

        Parameters
        ----------
        other : SubgroupOfO3
            The candidate subgroup.

        Returns
        -------
        bool
            ``True`` iff every element of ``other`` is also an element
            of ``self``.
        """
        return _tags_contain(self._tag, other._tag)

    # --- Invariance check -----------------------------------------------

    def is_normalised_by(
        self, motion: RigidMotion, *, atol: float = _ELEMENT_ATOL,
    ) -> bool:
        r"""``True`` iff ``motion`` normalises this group, :math:`g H g^{-1}
        = H` — the condition under which :math:`g` DESCENDS to the orbit
        space :math:`M/H`.

        An isometry carries :math:`H`-orbits onto :math:`H`-orbits exactly
        when it normalises :math:`H`; then :math:`[p] \mapsto [g\,p]` is a
        function of the orbit and :math:`g` acts on :math:`M/H`
        (:meth:`GSpace.action
        <orpheus.geometry.manifold.GSpace.action>`). Otherwise
        the image of an orbit depends on the representative and there is
        no action to speak of. Decided EXACTLY, family by family:

        * a FINITE group — the conjugated element set equals the element
          set (:meth:`RigidMotion.conjugated_by
          <orpheus.geometry.transformation.RigidMotion.conjugated_by>`);
        * :math:`SO(2)_a` and :math:`O(2)_a` — :math:`g` carries the line
          of :math:`a` onto itself, :math:`g\hat e_a = \pm\hat e_a`
          (the rotations about :math:`a` are conjugated to the rotations
          about :math:`g\hat e_a`, and the mirrors through :math:`a` to the
          mirrors through :math:`g\hat e_a`);
        * :math:`D_{\infty h}` — likewise for :math:`z`;
        * :math:`\{e\}`, :math:`SO(3)`, :math:`O(3)` — normal in
          :math:`O(3)`, so by everything.

        `[M]` 2026-09-02: :math:`C_4` about :math:`z` does not normalise
        :math:`\sigma_y` (it conjugates it to :math:`\sigma_x`), so it does
        not act on :math:`S^2/\sigma_y`; :math:`\sigma_x` does, and acts on
        the disk as :math:`(x, z) \mapsto (-x, z)`.

        Asked of the motion's LINEAR part: a point group acts on
        directions, and a translation does not move a direction — the
        convention :meth:`Quadrature.ordinate_permutation
        <orpheus.numerics.quadrature.directional.Quadrature.ordinate_permutation>`
        already states (a wrap's ordinate permutation is the identity), so
        a translated deck element normalises exactly what its rotation
        does.  Decided on the realization (:meth:`Realization.is_normalised_by`):
        :math:`g` must carry the Lie algebra onto itself (a torus: :math:`g\hat
        a = \pm\hat a`) and conjugate every coset representative into the
        group — which for a FINITE group is the conjugated element set equalling
        the element set, and for :math:`O(2)_a` / :math:`D_{\infty h}` the line
        criterion above, both from one body.
        """
        return self.realization.is_normalised_by(motion.linear_part, atol=atol)

    def normalises(
        self, other: "SubgroupOfO3", *, atol: float = _ELEMENT_ATOL,
    ) -> bool:
        r"""``True`` iff every element of ``self`` normalises ``other`` —
        ``self`` ACTS on the orbit space :math:`M/\text{other}`.

        Decided EXACTLY on the realization (:meth:`Realization.normalises`):
        the identity component through the Lie algebra — :math:`G^0
        \subseteq N(H)` iff :math:`[\mathfrak g, \mathfrak h] \subseteq
        \mathfrak h` and :math:`X - \mathrm{Ad}_s X \in \mathfrak h` for
        every generator :math:`X` and every coset representative :math:`s` of
        :math:`H` (:meth:`IdentityComponent.normalises` carries the proof) —
        and the coset representatives of ``self`` one by one.  On a finite
        ``other`` the Lie condition reads "every element commutes with the
        rotation generator :math:`[\hat e_a]_\times`" (conjugation by a
        connected group into a discrete one is constant); on :math:`O(2)_b` it
        reads :math:`a = b`; :math:`\{e\}`, :math:`SO(3)` and :math:`O(3)` are
        normal in everything.  Never sampled (ERR-072).
        """
        return self.realization.normalises(other.realization, atol=atol)

    def generic_images(self, points: "np.ndarray") -> list["np.ndarray"]:
        r"""The images of ``points`` under a GENERIC set of this group's elements.

        The surface an orbit-space entry's isotypic probe needs
        (:meth:`Quotient.descending_slots
        <orpheus.geometry.manifold.Quotient.descending_slots>`, #429 tracker
        3.4): a function is constant on the group's orbits iff it agrees at
        every point with its value at every image. For a FINITE group the
        generic set is every element (the memoised closure of the
        realization). For :math:`SO(2)_a` it is rotations about :math:`a` by
        INCOMMENSURATE angles, and for :math:`O(2)_a` those rotations
        together with each composed with one vertical mirror — a generic
        element of each component: a finite sample of a continuous group
        generates a finite SUBgroup, and a sample of right angles generates
        :math:`C_4`, which `[M]` 2026-09-02 falsely admits the
        :math:`m = \pm 4` real-harmonic slots at :math:`L \ge 4`
        (``vv-principles`` #13 — this is the trap
        :meth:`~orpheus.numerics.measure.DiscreteMeasure.is_invariant_under` avoids
        by deciding continuous groups EXACTLY; a probe of FUNCTIONS cannot,
        so it samples where no finite subgroup can hide). :math:`D_{\infty h}`
        has an axis (:math:`z`) and four components, so since 2026-09-02 (R1
        of #434) its realization samples the torus composed with each coset
        representative — `[M]` 6 angles × 4 components = 24 images, where the
        retired tag dispatch refused it as "continuous". :math:`SO(3)` and
        :math:`O(3)` have no axis to rotate about and still refuse until a
        consumer needs them (:meth:`Realization.generic_images`).

        ``points`` is ``(N, 3)``; each image is ``(N, 3)``, the linear part
        of the element applied row-wise (every realized element fixes the
        origin).
        """
        return self.realization.generic_images(points)


# ---------------------------------------------------------------------------
# The realization — a closed subgroup of O(3) as what it IS
# ---------------------------------------------------------------------------


def _realized_ops(tag) -> "list[RigidMotion] | None":
    r"""The FINITE generating set of ``tag``, or ``None`` if continuous.

    Every realization is in the **standard setting**: principal axis along
    z, vertex on the x-axis.  These are GENERATING sets, not groups
    (:math:`D_{nh}` ships :math:`2n+1` matrices for a group of order
    :math:`4n`); :func:`_realize` closes them.  Kept as the finite half's
    entry point because the exactness gates read it by name.
    """
    if isinstance(tag, _NamedSubgroup):
        if tag is _NamedSubgroup.Trivial:
            return [RigidMotion.identity(3)]
        if tag is _NamedSubgroup.OctahedralOh:
            return _octahedral_ops()
        if tag is _NamedSubgroup.IcosahedralIh:
            return _icosahedral_ops()
        return None  # Dinfh / SO3 / O3 are continuous — no finite set
    if isinstance(tag, (SO2, O2)):
        return None  # continuous, whatever the axis
    if isinstance(tag, Mirror):
        # One generator, so the closed group is {e, sigma_a}: order 2.
        return _reflections(tag.axis)
    if isinstance(tag, Cn):
        return _cyclic_ops(tag.n)
    if isinstance(tag, Dnh):
        return _cyclic_ops(tag.n) + _reflections("z") + _vertical_mirrors(tag.n)
    raise ValueError(
        f"{tag!r} is not a member of the lattice; a tag with no arm here "
        f"would otherwise read as CONTINUOUS, which is the bare-return "
        f"defect the retired `_contains` shipped."
    )


def _close_group(ops: "list[RigidMotion]") -> "list[RigidMotion]":
    """The group generated by ``ops`` — closure under composition.

    A thin wrapper on :func:`~orpheus.geometry.transformation.close_group`,
    kept because callers here always mean *the point group in the standard
    3-D setting*. The rounding-key trick, the quadratic-not-cubic membership
    test and the finite-group cap all live in the core, where the cap
    raises a NAMED refusal rather than a bare ``ValueError``.
    """
    return list(_close_rigid_motions(ops, dimension=3))


def _skew(vector: np.ndarray) -> np.ndarray:
    r"""The infinitesimal rotation :math:`[v]_\times` about ``vector`` — the
    generator with :math:`R_v(\theta) = \exp(\theta\,[\hat v]_\times)`."""
    v = np.asarray(vector, dtype=float)
    return np.array(
        [[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]]
    )


def _axis_of(generator: np.ndarray) -> np.ndarray:
    """The unit axis of a one-dimensional generator — :func:`_skew`'s inverse."""
    axis = np.array([generator[2, 1], generator[0, 2], generator[1, 0]])
    return axis / np.linalg.norm(axis)


def _letter_of(axis: np.ndarray) -> str:
    """The coordinate letter of a unit axis along a coordinate direction.

    The realization carries AXES as vectors; the named members carry them as
    letters.  A group about a non-coordinate axis has no named member yet,
    and this is where that refusal lives.
    """
    for i, letter in enumerate(AXIS_NAMES):
        if abs(abs(float(axis[i])) - 1.0) <= _ELEMENT_ATOL:
            return letter
    raise NotImplementedError(
        f"no named member of the lattice is about the axis {axis}; the named "
        f"axial families are about x, y and z."
    )


def _perpendicular_letter(axis: str) -> str:
    r"""The first coordinate axis other than ``axis`` — the normal of the
    vertical mirror representing :math:`O(2)_a`'s improper coset.  Any plane
    containing the axis generates that coset; a coordinate mirror is a
    bit-exact signed diagonal."""
    return next(b for b in AXIS_NAMES if b != axis)


# ---------------------------------------------------------------------------
# The group with translations: value types
# ---------------------------------------------------------------------------

#: The largest ambient dimension of a group.  The twist model admits a non-polar double rotation in dimension 4, so the
#: admission rule is stated and checked for dimension at most 3 only.
_MAX_DIMENSION: int = 3

#: SCOPE-BOUNDARY[dimension] machinery: groups in d above 3 (the twist model admits a non-polar double rotation in d = 4,
#: so the admission rule is stated and gated for d at most 3); ruling: Q3 (a), the orchestrator, 2026-12-15,
#: ontology_w6_spec section 4; revisit: a geometry in d above 3.
_DIMENSION_BOUNDARY = "SCOPE-BOUNDARY[dimension]"

#: SCOPE-BOUNDARY[oblique-group] machinery: a canonical form of a group that is not coordinate-aligned; ruling: Q3 (a),
#: the orchestrator, 2026-12-15, ontology_w6_spec section 4; revisit: a geometry whose group is not coordinate-aligned
#: (none is in use).
_OBLIQUE_GROUP = "SCOPE-BOUNDARY[oblique-group]"


def _whole(value: object, label: str) -> int:
    """``value`` as an ``int``: an integer or a numpy integer, never a ``bool``, a float or a string."""
    if isinstance(value, bool):
        raise TypeError(f"{label} must be an integer, got the bool {value!r}")
    if not isinstance(value, SupportsIndex):
        raise TypeError(f"{label} must be an integer, got {value!r} of type {type(value).__name__}")
    return operator.index(value)


def _exact(value: object, label: str) -> Fraction:
    """The exact rational of a real: every double is a dyadic rational, so ``Fraction(x)`` loses nothing."""
    if isinstance(value, bool) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise TypeError(f"{label} must be a real number, got {value!r} of type {type(value).__name__}")
    if isinstance(value, (int, np.integer)):
        return Fraction(int(value))
    x = float(value)
    if not np.isfinite(x):
        raise ValueError(f"{label} must be finite, got {x!r}")
    return Fraction(x)


def _pair(x: Fraction) -> "tuple[str, str]":
    """A rational as the pair of decimal strings the content encoding carries (a double's denominator can exceed 2**53)."""
    return (str(x.numerator), str(x.denominator))


@dataclass(frozen=True, eq=False)
class CoordinateSubspace(ContentIdentity):  # concept: group | role: part | kind: element
    r"""The subspace of :math:`\mathbb{R}^{\rm ambient}` spanned by named coordinate axes.

    It is the continuous translations :math:`U` of a group, the section :math:`\Sigma` of an orbit space, and the axes a
    lattice runs along.  An oblique subspace cannot be spelled: ``axes`` is a strictly increasing tuple of coordinate
    indices, each below ``ambient``.
    """

    ambient: int
    axes: "tuple[int, ...]"

    def __post_init__(self) -> None:
        ambient = _whole(self.ambient, "ambient")
        if ambient < 1:
            raise ValueError(f"the ambient dimension must be at least 1, got {ambient}")
        axes = tuple(_whole(a, "an axis") for a in self.axes)
        if any(not 0 <= a < ambient for a in axes):
            raise ValueError(f"every axis must lie in 0 <= axis < {ambient}, got {axes}")
        if any(a >= b for a, b in zip(axes, axes[1:])):
            raise ValueError(f"the axes must be strictly increasing, got {axes}")
        object.__setattr__(self, "ambient", ambient)
        object.__setattr__(self, "axes", axes)

    @property
    def dimension(self) -> int:
        """The number of axes spanned."""
        return len(self.axes)


@dataclass(frozen=True, eq=False)
class Lattice(ContentIdentity):  # concept: group | role: part | kind: element
    r"""A discrete group of translations :math:`\Lambda`, one positive length along each coordinate axis of ``axes``."""

    axes: CoordinateSubspace
    lengths: "tuple[float, ...]"

    def __post_init__(self) -> None:
        if not isinstance(self.axes, CoordinateSubspace):
            raise TypeError(f"a lattice runs along a CoordinateSubspace, got {type(self.axes).__name__}")
        if len(self.lengths) != len(self.axes.axes):
            raise ValueError(
                f"a lattice has one length per axis: {len(self.axes.axes)} axes, {len(self.lengths)} lengths"
            )
        lengths = tuple(float(_exact(x, "a lattice length")) for x in self.lengths)
        if any(x <= 0.0 for x in lengths):
            raise ValueError(f"every lattice length must be positive, got {lengths}")
        object.__setattr__(self, "lengths", lengths)


# -- exact algebra of twists ---------------------------------------------------------------------------------------


def _omega_coordinates(W: "list[list]", d: int) -> list:
    """The coordinates of a skew matrix: the axial vector in d = 3, the entries below the diagonal otherwise."""
    if d == 3:
        return [W[2][1], W[0][2], W[1][0]]
    return [W[j][i] for i in range(d) for j in range(i + 1, d)]


def _omega_matrix(c: "list", d: int) -> "list[list]":
    """The skew matrix of the coordinates :func:`_omega_coordinates` reads (entries are rationals or floats)."""
    zero = c[0] * 0 if len(c) else 0
    W = [[zero for _ in range(d)] for _ in range(d)]
    if d == 3:
        x, y, z = c
        return [[zero, -z, y], [z, zero, -x], [-y, x, zero]]
    k = 0
    for i in range(d):
        for j in range(i + 1, d):
            W[j][i], W[i][j] = c[k], -c[k]
            k += 1
    return W


def _rotation_count(d: int) -> int:
    return d * (d - 1) // 2


def _twist_bracket(a: "list[Fraction]", b: "list[Fraction]", d: int) -> "list[Fraction]":
    """The bracket of se(d): ``[(W1, v1), (W2, v2)] = ([W1, W2], W1 v2 - W2 v1)``, rows as coordinates then ``v``."""
    n = _rotation_count(d)
    W1, W2 = _omega_matrix(a[:n], d), _omega_matrix(b[:n], d)
    v1, v2 = a[n:], b[n:]
    product = [
        [sum(W1[i][k] * W2[k][j] - W2[i][k] * W1[k][j] for k in range(d)) for j in range(d)] for i in range(d)
    ]
    shift = [sum(W1[i][k] * v2[k] - W2[i][k] * v1[k] for k in range(d)) for i in range(d)]
    return _omega_coordinates(product, d) + shift


def _pivot(row: "list[Fraction]") -> int:
    return next(i for i, x in enumerate(row) if x != 0)


def _reduced_row_echelon(rows: "list[list[Fraction]]") -> "list[list[Fraction]]":
    """The reduced row echelon form over the rationals: the unique basis, pivots 1 and cleared in every other row."""
    m = [list(r) for r in rows]
    out: list[list[Fraction]] = []
    width = len(m[0]) if m else 0
    for col in range(width):
        pick = next((i for i, r in enumerate(m) if r[col] != 0), None)
        if pick is None:
            continue
        p = m.pop(pick)
        p = [x / p[col] for x in p]
        m = [[x - r[col] * y for x, y in zip(r, p)] for r in m]
        out = [[x - r[col] * y for x, y in zip(r, p)] for r in out]
        out.append(p)
    return sorted(out, key=_pivot)


def _in_row_space(basis: "list[list[Fraction]]", vec: "list[Fraction]") -> bool:
    """``vec`` lies in the span of the reduced row echelon ``basis`` (exactly)."""
    v = list(vec)
    for row in basis:
        c = v[_pivot(row)]
        if c != 0:
            v = [x - c * y for x, y in zip(v, row)]
    return all(x == 0 for x in v)


def _in_float_span(rows: "list[np.ndarray]", vec: np.ndarray, atol: float) -> bool:
    """``vec`` lies in the span of ``rows`` to ``atol`` (a least-squares residual)."""
    if not rows:
        return bool(np.abs(vec).max(initial=0.0) <= atol)
    A = np.stack(rows, axis=1)
    coeff, *_ = np.linalg.lstsq(A, vec, rcond=None)
    return bool(np.abs(A @ coeff - vec).max() <= atol)


@dataclass(frozen=True)
class NoRotation:  # concept: group | role: part | kind: element
    r"""The rotation part of a component that does not rotate: a finite group, translations only."""

    @property
    def rank(self) -> int:
        """The dimension of the rotation algebra: 0."""
        return 0

    def holds(self, Q: np.ndarray, atol: float) -> np.ndarray:
        r"""Which of the linear parts ``Q`` (a stack of shape ``(n, d, d)``) lie in the rotation group: the identity alone."""
        d = Q.shape[-1]
        return np.abs(Q - np.eye(d)).max(axis=(1, 2)) <= atol

    def content(self) -> tuple:
        """The part of the canonical form that names this rotation."""
        return ("none",)


def _rational(x, what: str) -> Fraction:
    """``x`` as an exact rational: an ``int`` or a ``Fraction`` is held as a ``Fraction``; a ``float`` (whose value is a
    binary fraction nobody spelled) and a ``bool`` are refused, so one rational has one spelling and one exact key."""
    if isinstance(x, bool) or not isinstance(x, (int, Fraction)):
        raise TypeError(f"{what} is an exact rational (an int or a Fraction), got {type(x).__name__} {x!r}")
    return Fraction(x)


def _require_bracket_closure(basis: "list[list[Fraction]]", d: int) -> None:
    """The twists ``basis`` close under the bracket of se(d), or raise."""
    for x in basis:
        for y in basis:
            if not _in_row_space(basis, _twist_bracket(x, y, d)):
                raise ValueError(
                    "the twists do not close under the bracket of se(d): the bracket of two of them lies outside their "
                    "span (for example the rotations about x and about z force the one about y, and a rotation about z "
                    "with translations along x alone forces the translation along y)"
                )


@dataclass(frozen=True)
class AxisRotation:  # concept: group | role: part | kind: element
    r"""The rotation part of a component that turns about one coordinate axis through the origin, with a pitch.

    ``pitch`` is the translation along the axis that goes with a unit turn, reduced modulo the translations of the
    component: zero for a pure rotation.
    """

    axis: int
    pitch: Fraction

    def __post_init__(self) -> None:
        object.__setattr__(self, "pitch", _rational(self.pitch, "the pitch"))

    @property
    def rank(self) -> int:
        """The dimension of the rotation algebra: 1."""
        return 1

    def holds(self, Q: np.ndarray, atol: float) -> np.ndarray:
        r"""Which of the linear parts ``Q`` (a stack ``(n, d, d)``) lie in the rotation group: the proper motions that fix the axis."""
        d = Q.shape[-1]
        return (np.linalg.det(Q) > 0.0) & (np.abs(Q[:, :, self.axis] - np.eye(d)[self.axis]).max(axis=1) <= atol)

    def content(self) -> tuple:
        """The part of the canonical form that names this rotation, the pitch as a string pair."""
        return ("axis", self.axis, _pair(self.pitch))


@dataclass(frozen=True)
class FullRotation:  # concept: group | role: part | kind: element
    r"""The rotation part of a component that holds every rotation of its space: :math:`SO(3)`, or :math:`SO(2)` in the plane."""

    ambient: int

    @property
    def rank(self) -> int:
        """The dimension of the rotation algebra: 3 in space, 1 in the plane."""
        return self.ambient * (self.ambient - 1) // 2

    def holds(self, Q: np.ndarray, atol: float) -> np.ndarray:
        r"""Which of the linear parts ``Q`` (a stack ``(n, d, d)``) lie in the rotation group: every proper motion."""
        return np.linalg.det(Q) > 0.0

    def content(self) -> tuple:
        """The part of the canonical form that names this rotation."""
        return ("so3",) if self.ambient == 3 else ("so2",)


#: The rotation part of a component: none, one coordinate axis with its pitch, or every rotation of the space.
Rotation = NoRotation | AxisRotation | FullRotation


@dataclass(frozen=True)
class IdentityComponent:  # concept: group | role: part | kind: set
    r"""The connected component of the identity of a closed subgroup of :math:`E(d)`, :math:`G^0 = \exp\mathfrak g`,
    held as its canonical data: the continuous translations :math:`U` (``translations``) and the rotation part
    (``rotation``: none, one coordinate axis with its pitch reduced modulo :math:`U`, or every rotation of the space).
    The ambient dimension is the subspace's.  The constructor rebuilds the reduced rows of :math:`\mathfrak g` from
    the two data and runs every law on them (the dimension cap, the rotation part legal in the dimension, the pitch
    reduced modulo the translations, closure under the bracket of :math:`\mathfrak{se}(d)`), so a component built
    through its constructor cannot skip a law.  :meth:`spanned_by` reads a caller's twists and reduces them to this
    form.  Compared by value: the two data are its whole identity; the rows and the float twists are cached.
    """

    translations: CoordinateSubspace
    rotation: Rotation

    def __post_init__(self) -> None:
        if not isinstance(self.translations, CoordinateSubspace):
            raise TypeError(f"translations must be a CoordinateSubspace, got {type(self.translations).__name__}")
        if not isinstance(self.rotation, (NoRotation, AxisRotation, FullRotation)):
            raise TypeError(f"rotation must be NoRotation, AxisRotation or FullRotation, got {type(self.rotation).__name__}")
        d = self.translations.ambient
        if d > _MAX_DIMENSION:
            raise ValueError(
                f"{_DIMENSION_BOUNDARY}: a group in dimension {d} is not admitted; the cap is {_MAX_DIMENSION}"
            )
        rot = self.rotation
        if isinstance(rot, AxisRotation):
            if d != 3:
                raise ValueError(f"a rotation about one axis is a rotation of space (d = 3), not of dimension {d}")
            if not (isinstance(rot.axis, int) and 0 <= rot.axis < 3):
                raise ValueError(f"the rotation axis is a coordinate index 0, 1 or 2, got {rot.axis!r}")
            if rot.axis in self.translations.axes and rot.pitch != 0:
                raise ValueError("the pitch is reduced modulo the translations: along a translation axis it is 0")
        if isinstance(rot, FullRotation) and (rot.ambient != d or d < 2):
            raise ValueError(f"every rotation of the space is FullRotation({d}) in dimension {d} >= 2, got {rot!r}")
        _require_bracket_closure([list(r) for r in self._rows], d)

    @classmethod
    def spanned_by(cls, ambient: int, twists: "tuple[tuple[np.ndarray, np.ndarray], ...]") -> "IdentityComponent":
        r"""The component whose algebra the ``twists`` span: pairs :math:`(\omega, v)`, ``omega`` a :math:`d \times d`
        skew matrix and ``v`` a vector, read exactly in the rationals, reduced, closed under the bracket and classified.
        The reading door; the constructor takes the reduced form."""
        d = _whole(ambient, "ambient")
        if d < 1:
            raise ValueError(f"the ambient dimension must be at least 1, got {d}")
        if d > _MAX_DIMENSION:
            raise ValueError(
                f"{_DIMENSION_BOUNDARY}: a group in dimension {d} is not admitted; the cap is {_MAX_DIMENSION}"
            )
        n = _rotation_count(d)
        rows: list[list[Fraction]] = []
        for twist in twists:
            if len(twist) != 2:
                raise ValueError(f"a twist is a pair (omega, v), got {len(twist)} entries")
            omega = np.array(twist[0], dtype=float)
            v = np.array(twist[1], dtype=float)
            if omega.shape != (d, d):
                raise ValueError(f"omega must be a {d}x{d} skew matrix, got shape {omega.shape}")
            if v.shape != (d,):
                raise ValueError(f"v must have shape ({d},), got {v.shape}")
            if not (np.all(np.isfinite(omega)) and np.all(np.isfinite(v))):
                raise ValueError("a twist must be finite")
            if not np.array_equal(omega, -omega.T):
                raise ValueError(f"omega must be skew-symmetric, got\n{omega}")
            rows.append(
                [_exact(x, "omega") for x in _omega_coordinates(omega.tolist(), d)] + [_exact(x, "v") for x in v]
            )
        basis = _reduced_row_echelon(rows)
        _require_bracket_closure(basis, d)
        pure = [r for r in basis if all(x == 0 for x in r[:n])]
        rotating = [r for r in basis if any(x != 0 for x in r[:n])]
        axes: list[int] = []
        for r in pure:
            nonzero = [i for i, x in enumerate(r[n:]) if x != 0]
            if len(nonzero) != 1:
                raise ValueError(f"{_OBLIQUE_GROUP}: the translation subspace is not spanned by coordinate axes")
            axes.append(nonzero[0])
        translations = CoordinateSubspace(d, tuple(sorted(axes)))
        component = cls(translations, cls._classify(d, rotating, translations))
        if __debug__ and component._rows != tuple(tuple(r) for r in basis):
            raise AssertionError("the reduced twists are not the rows of their canonical data (a classification defect)")
        return component

    @property
    def ambient(self) -> int:
        """The dimension of the space the group acts on: the subspace's."""
        return self.translations.ambient

    @cached_property
    def _rows(self) -> "tuple[tuple[Fraction, ...], ...]":
        """The reduced row echelon basis of the algebra, each row the rotation coordinates then ``v``, rebuilt from the data."""
        d = self.ambient
        n = _rotation_count(d)
        zero = Fraction(0)
        rows: list[list[Fraction]] = []
        for i in self.translations.axes:
            rows.append([zero] * n + [Fraction(int(j == i)) for j in range(d)])
        rot = self.rotation
        if isinstance(rot, AxisRotation):
            rows.append([Fraction(int(j == rot.axis)) for j in range(n)] + [rot.pitch * int(j == rot.axis) for j in range(d)])
        elif isinstance(rot, FullRotation):
            for k in range(n):
                rows.append([Fraction(int(j == k)) for j in range(n)] + [zero] * d)
        return tuple(tuple(r) for r in _reduced_row_echelon(rows))

    @cached_property
    def _twist_floats(self) -> "tuple[tuple[np.ndarray, np.ndarray], ...]":
        d = self.ambient
        n = _rotation_count(d)
        out = []
        for r in self._rows:
            W = np.array(_omega_matrix([float(x) for x in r[:n]], d)) if n else np.zeros((d, d))
            v = np.array([float(x) for x in r[n:]])
            W.flags.writeable = v.flags.writeable = False
            out.append((W, v))
        return tuple(out)

    @staticmethod
    def _classify(d: int, rotating: "list[list[Fraction]]", translations: CoordinateSubspace) -> Rotation:
        """The rotation part: :class:`NoRotation`, :class:`AxisRotation` or :class:`FullRotation`.

        A rotation row that moves its axis off the origin (a component of ``v`` outside the translations and the axis)
        is refused: a posed centre belongs to the level of the region partition and not to the group.
        """
        n = _rotation_count(d)
        if not rotating:
            return NoRotation()
        for r in rotating:
            off = [i for i, x in enumerate(r[n:]) if x != 0 and i not in translations.axes]
            if d == 3 and len(rotating) == 1:
                axis = [i for i, x in enumerate(r[:n]) if x != 0]
                if len(axis) != 1:
                    raise ValueError(f"{_OBLIQUE_GROUP}: the rotation axis is not a coordinate axis")
                off = [i for i in off if i != axis[0]]
            if off:
                raise ValueError(
                    "a rotation axis off the origin is not a group property: its centre belongs to the level of the "
                    f"partition, not to the group (twist component outside the translations along axes {off})"
                )
        if d == 3 and len(rotating) == 1:
            r = rotating[0]
            a = next(i for i, x in enumerate(r[:n]) if x != 0)
            return AxisRotation(a, r[n + a] / r[a])
        if d == 3 and len(rotating) == 3:
            return FullRotation(3)
        if d == 2 and len(rotating) == 1:
            return FullRotation(2)
        raise ValueError(f"the rotation part of a group in dimension {d} has dimension {len(rotating)}, which cannot close")

    # -- the data -------------------------------------------------------------------------------------------------

    @property
    def dim(self) -> int:
        """The rank of the rotation part (not :attr:`lie_dimension`, which counts the translations too)."""
        return self.rotation.rank

    @property
    def lie_dimension(self) -> int:
        """The dimension of the Lie algebra, the translations included."""
        return len(self._rows)

    @property
    def generators(self) -> "tuple[np.ndarray, ...]":
        """The rotation parts as 3x3 skew matrices (defined for d = 3): none, one axis, or the three coordinate rotations."""
        if self.ambient != 3:
            raise ValueError(f"the rotation generators are 3x3 skew matrices, defined for d = 3, not d = {self.ambient}")
        rotation = self.rotation
        if isinstance(rotation, NoRotation):
            return ()
        if isinstance(rotation, AxisRotation):
            return (_skew(np.eye(3)[rotation.axis]),)
        return tuple(_skew(e) for e in np.eye(3))

    @property
    def axis(self) -> np.ndarray:
        """The torus axis, a unit vector.  Only a one-dimensional component of a group in space has one."""
        if not isinstance(self.rotation, AxisRotation):
            raise ValueError(f"only a torus has an axis; this component has rotation rank {self.dim}.")
        return np.eye(3)[self.rotation.axis]

    @property
    def pitch(self) -> Fraction:
        """The translation along the axis that goes with a unit rotation: zero unless the axis is outside the translations."""
        return self.rotation.pitch if isinstance(self.rotation, AxisRotation) else Fraction(0)

    # -- membership and the algebra -------------------------------------------------------------------------------

    def _contains_matrix(self, Q: np.ndarray, atol: float) -> bool:
        r"""The linear part :math:`Q` lies in the rotation group of :math:`G^0`: the identity for a finite group, a proper
        motion fixing the axis for a torus, any proper motion for :math:`SO(3)` or :math:`SO(2)`."""
        return bool(self.rotation.holds(Q[None], atol)[0])

    def contains_element(self, motion: RigidMotion, *, atol: float = _ELEMENT_ATOL) -> bool:
        r"""The LINEAR part of ``motion`` lies in the rotation group of :math:`G^0` (the translations belong to
        :meth:`Realization.contains_element`, which reads the whole motion)."""
        return self._contains_matrix(motion.linear, atol)

    def contains(self, other: "IdentityComponent") -> bool:
        r""":math:`\mathfrak h \subseteq \mathfrak g`, exactly, in the rationals."""
        if other.ambient != self.ambient:
            return False
        basis = [list(r) for r in self._rows]
        return all(_in_row_space(basis, list(r)) for r in other._rows)

    def _conjugated_rows(self, A: np.ndarray, s: np.ndarray) -> "list[np.ndarray]":
        """The twists of this algebra conjugated by the motion ``x -> Ax + s``, as coordinate rows."""
        d = self.ambient
        out = []
        for W, v in self._twist_floats:
            W2 = A @ W @ A.T
            v2 = A @ v - W2 @ s
            out.append(np.concatenate([_omega_coordinates(W2.tolist(), d), v2]))
        return out

    def _float_rows(self) -> "list[np.ndarray]":
        d = self.ambient
        return [np.concatenate([_omega_coordinates(W.tolist(), d), v]) for W, v in self._twist_floats]

    def is_normalised_by(self, motion: RigidMotion, *, atol: float = _ELEMENT_ATOL) -> bool:
        r""":math:`\mathrm{Ad}_g\,\mathfrak g = \mathfrak g` for ``motion`` :math:`g = (A, s)`: the twist :math:`(\omega, v)`
        goes to :math:`(A\omega A^{\mathsf T},\; Av - A\omega A^{\mathsf T}s)`, which must lie in the algebra.  A
        translation of the algebra along a curved axis therefore fails: the rotation's :math:`v` moves."""
        rows = self._float_rows()
        return all(_in_float_span(rows, c, atol) for c in self._conjugated_rows(motion.linear, motion.translation))

    def normalises(self, other: "Realization", *, atol: float = _ELEMENT_ATOL) -> bool:
        r"""Does :math:`G^0` normalise :math:`H` (``other``), EXACTLY, through the Lie algebra.

        :math:`G^0 \subseteq N(H)` iff :math:`\mathfrak g \subseteq \mathrm{Lie}\,N(H)`, and

        .. math::

           \mathrm{Lie}\,N(H) \;=\; \{\,X \in \mathfrak{se}(d) :
           [X, \mathfrak h] \subseteq \mathfrak h \ \text{ and }\
           X - \mathrm{Ad}_s X \in \mathfrak h \ \ \forall\, s \in H \,\}.

        Necessity is the derivative at :math:`t = 0` of :math:`\exp(tX)\,s\,\exp(-tX)\,s^{-1} \in H^0`.  Sufficiency:
        with :math:`Y_s = X - \mathrm{Ad}_s X \in \mathfrak h`, the curve :math:`f(t) = \exp(tX)\,s\,\exp(-tX)\,s^{-1}`
        satisfies :math:`f'(t) f(t)^{-1} = \mathrm{Ad}_{\exp(tX)} Y_s \in \mathrm{Ad}_{\exp(tX)}\mathfrak h = \mathfrak h`
        (the first condition makes :math:`\mathfrak h` :math:`\mathrm{Ad}_{\exp(tX)}`-stable), so :math:`f` stays in
        :math:`H^0`, and conjugation by :math:`\exp(tX)` carries each component of :math:`H` onto itself.  Checking the
        second condition on the coset REPRESENTATIVES alone suffices for all of :math:`H`: for :math:`s\,h` with
        :math:`h = \exp Y`, :math:`Y \in \mathfrak h`, :math:`X - \mathrm{Ad}_{sh}X = (X - \mathrm{Ad}_s X) +
        \mathrm{Ad}_s (X - \mathrm{Ad}_h X)`, where :math:`X - \mathrm{Ad}_h X = -(\mathrm{ad}_Y X + \tfrac12
        \mathrm{ad}_Y^2 X + \dots) \in \mathfrak h` by the first condition, and :math:`\mathrm{Ad}_s` preserves
        :math:`\mathfrak h` because :math:`H^0` is normal in :math:`H`.  The lattice of :math:`H` is carried too: the
        translation of a lattice generator is one more representative.

        On a FINITE :math:`H` (:math:`\mathfrak h = 0`) this reads "every element commutes with :math:`X`":
        conjugation by a connected group into a discrete one is constant.  On :math:`O(2)_b` it reads :math:`\hat a
        \parallel \hat b`.  On :math:`D_{\infty h}` it reads :math:`\hat a = \hat z`.  One body, every answer the
        retired per-family arms gave.
        """
        h = other.component
        if h.ambient != self.ambient:
            return False
        d = self.ambient
        mine, theirs = self._float_rows(), h._float_rows()
        for c in mine:
            for hc in theirs:
                if not _in_float_span(theirs, np.array(_twist_bracket(list(c), list(hc), d), dtype=float), atol):
                    return False
        if mine:
            for s in other.representatives:
                for c, moved in zip(mine, self._conjugated_rows(s.linear, s.translation)):
                    if not _in_float_span(theirs, c - moved, atol):
                        return False
        return True

    def fixes(self, points: np.ndarray, *, atol: float) -> bool:
        r"""``True`` iff :math:`G^0` fixes every one of ``points``: every Killing field :math:`Wp + v` of the algebra
        vanishes there.

        The exact criterion for a CONNECTED group's invariance of a finite set: its orbits are connected, and a connected
        orbit inside a finite set is a point.  For a torus about :math:`\hat a`, :math:`\hat a \times p` vanishes iff
        :math:`p` lies ON the axis; for :math:`SO(3)` iff :math:`p = 0`; a group with translations fixes nothing.

        This is the criterion that replaced the sampled :math:`\{0, 90, 180, 270\}^\circ` check, which tested closure
        under :math:`C_4` and called it :math:`SO(2)` (ERR-072).  Consequence, and it is intended: **no real angular
        cubature is SO(2)-invariant.**  The measures that DO pass are the polar marginals: a rule on
        :math:`S^2/O(2)_a` embeds ON axis :math:`a`, where the group acts trivially.
        """
        pts = np.asarray(points, dtype=float)
        if pts.ndim == 1:
            pts = pts[None, :]
        if pts.size == 0:
            return True
        return all(bool(np.abs(pts @ W.T + v).max() <= atol) for W, v in self._twist_floats)

    def orbit_dimension(self, points: np.ndarray, *, atol: float = _ELEMENT_ATOL) -> int:
        r"""The dimension of the LARGEST :math:`G^0`-orbit through ``points``: :math:`\max_p
        \operatorname{rank}[Wp + v : (W, v) \in \mathfrak g]`, the tangent space of the orbit through :math:`p`; orbit
        dimension is upper semicontinuous, so the maximum over a generic probe set IS the generic value.  The rank is
        taken at the element band.  What an orbit space's dimension law subtracts
        (:class:`~orpheus.geometry.manifold.Quotient`): `[D]` a torus on :math:`S^2` has 1-dimensional orbits,
        :math:`SO(3)` 2-dimensional ones, :math:`SO(3)` on :math:`\mathbb{R}^3` also 2; a translation adds its own
        direction.
        """
        if not self._twist_floats:
            return 0
        pts = np.atleast_2d(np.asarray(points, dtype=float))
        if pts.shape[-1] != self.ambient:
            raise ValueError(f"points must have {self.ambient} columns, got shape {pts.shape}")
        return max(
            int(np.linalg.matrix_rank(np.stack([W @ p + v for W, v in self._twist_floats]), tol=atol)) for p in pts
        )


class NonPolarAction(ValueError):  # concept: group | role: annex | kind: record
    r"""The action of a group has no flat orthogonal section: a screw.

    SCOPE-BOUNDARY[guard] machinery: a general orbit-space engine for non-polar actions; ruling: Q3 (a), the
    orchestrator, 2026-12-15, ontology_w6_spec section 4; revisit: a helical geometry with a consumer.  The refusal is
    held in the data model: the screw is a value that the invariant refuses, not an unspellable state.

    A group acts polarly when the distribution of orbit normals :math:`N_x = \{\xi : \xi\cdot X(x) = 0\ \forall X\}` is
    integrable (Frobenius): for every :math:`\xi, \eta \in N_x` and every rotation part :math:`\omega` of the algebra,
    :math:`\omega\cdot(\xi\times\eta) = 0`, because :math:`\mathrm{curl}\,X = 2\omega` and :math:`d X^\flat(\xi, \eta) =
    2\,\omega\cdot(\xi\times\eta)`.  On the canonical form the rule is exact and has no sample point: **the action is
    non-polar iff the rotation part is one coordinate axis a with a pitch h ≠ 0 and the translations U are not a-perp.**
    """


def _require_polar(component: IdentityComponent) -> None:
    r"""Invariant I4: refuse a screw.

    With one axis :math:`a` and pitch :math:`h`, bracket closure makes :math:`U` one of 0, :math:`\langle a\rangle`,
    :math:`a^\perp`, :math:`\mathbb{R}^3`.  If :math:`U` holds :math:`a` the pitch reduces to 0.  If :math:`U = a^\perp` and
    :math:`h \neq 0` the orbits are all of :math:`\mathbb{R}^3` and :math:`N_x = 0`, so there is nothing to integrate.  If
    :math:`U = 0` and :math:`h \neq 0`, :math:`N_x` is 2-dimensional off the axis, its unit normal is :math:`X/|X|`, and
    :math:`\omega\cdot(\xi\times\eta) = h/\sqrt{\rho^2 + h^2}` at distance :math:`\rho` from the axis, never 0.  If
    :math:`h = 0` the field :math:`\omega\times p` is hypersurface-orthogonal.  With no rotation :math:`N_x = U^\perp` is
    constant, and with :math:`\mathfrak{so}(3)` it is the radial line or 0.
    """
    kind = component.rotation
    if not isinstance(kind, AxisRotation) or kind.pitch == 0:
        return
    axis = kind.axis
    others = tuple(i for i in range(component.ambient) if i != axis)
    if component.translations.axes == others:
        return
    raise NonPolarAction(
        f"the action is not polar: rotation axis {axis}, pitch {float(kind.pitch)!r}, translation axes "
        f"{component.translations.axes}; Frobenius residual h/sqrt(rho^2+h^2) at distance rho from the axis"
    )


# -- integer matrices and exact cosets -----------------------------------------------------------------------------


def _identity_ints(d: int) -> "tuple[int, ...]":
    return tuple(1 if i == j else 0 for i in range(d) for j in range(d))


def _int_product(A: "tuple[int, ...]", B: "tuple[int, ...]", d: int) -> "tuple[int, ...]":
    return tuple(sum(A[i * d + k] * B[k * d + j] for k in range(d)) for i in range(d) for j in range(d))


def _int_transpose(A: "tuple[int, ...]", d: int) -> "tuple[int, ...]":
    return tuple(A[j * d + i] for i in range(d) for j in range(d))


def _int_determinant(A: "tuple[int, ...]", d: int) -> int:
    if d == 1:
        return A[0]
    if d == 2:
        return A[0] * A[3] - A[1] * A[2]
    return (
        A[0] * (A[4] * A[8] - A[5] * A[7]) - A[1] * (A[3] * A[8] - A[5] * A[6]) + A[2] * (A[3] * A[7] - A[4] * A[6])
    )


def _int_apply(A: "tuple[int, ...]", t: "tuple[Fraction, ...]", d: int) -> "tuple[Fraction, ...]":
    return tuple(Fraction(sum(A[i * d + j] * t[j] for j in range(d))) for i in range(d))


@functools.cache
def _signed_permutations(d: int) -> "tuple[tuple[int, ...], ...]":
    """Every coordinate signed permutation matrix of dimension ``d``, row-major integers."""
    out = []
    for perm in itertools.permutations(range(d)):
        for signs in itertools.product((1, -1), repeat=d):
            M = [0] * (d * d)
            for column, row in enumerate(perm):
                M[row * d + column] = signs[column]
            out.append(tuple(M))
    return tuple(out)


def _signed_permutation_ints(Q: np.ndarray) -> "tuple[int, ...] | None":
    """The integer entries of ``Q`` when it is EXACTLY a coordinate signed permutation, else ``None``."""
    if not np.all(np.isin(Q, (-1.0, 0.0, 1.0))):
        return None
    A = np.abs(Q)
    if not (np.all(A.sum(axis=0) == 1.0) and np.all(A.sum(axis=1) == 1.0)):
        return None
    return tuple(int(x) for x in Q.ravel())


class _CosetRules:  # concept: group | role: part | kind: element
    """The arithmetic of cosets of the continuous part and the lattice, in the rationals.

    An element is a pair ``(Q, t)``: ``Q`` the integer entries of a signed permutation, ``t`` a tuple of rationals reduced
    modulo ``U + Lambda`` (to zero along a translation axis and into ``[0, length)`` along a lattice axis).
    """

    def __init__(self, component: IdentityComponent, lattice: Lattice) -> None:
        self.d = component.ambient
        self.kind = component.rotation
        self.pitch = component.pitch
        self.U = frozenset(component.translations.axes)
        self.L = {a: Fraction(x) for a, x in zip(lattice.axes.axes, lattice.lengths)}
        self.identity = _identity_ints(self.d)
        #: A rotation group with a pitch has no non-identity linear part inside its cosets (see :meth:`same_coset`).
        self.rigid = isinstance(self.kind, NoRotation) or self.pitch != 0

    def reduce(self, t: "tuple[Fraction, ...]") -> "tuple[Fraction, ...]":
        out = []
        for i, x in enumerate(t):
            if i in self.U:
                out.append(Fraction(0))
            elif i in self.L:
                length = self.L[i]
                out.append(x - length * (x // length))
            else:
                out.append(x)
        return tuple(out)

    def linear(self, Q: "tuple[int, ...]") -> bool:
        """``Q`` lies in the rotation group of the continuous part (the identity when that part is none or a screw).

        The exact-integer instance of the ``holds`` predicate of the rotation classes (:meth:`AxisRotation.holds`), which reads a float stack; a gate compares the two on the
        signed permutations of each rotation kind."""
        if self.rigid:
            return Q == self.identity
        if _int_determinant(Q, self.d) != 1:
            return False
        if isinstance(self.kind, AxisRotation):
            a, d = self.kind.axis, self.d
            return all(Q[i * d + a] == (1 if i == a else 0) for i in range(d))
        return True

    def require_normalising(self, Q: "tuple[int, ...]") -> None:
        """Invariant I1: the linear part carries ``U`` and ``Lambda`` onto themselves and the rotation algebra onto itself."""
        d = self.d
        image = {j: next(i for i in range(d) if Q[i * d + j] != 0) for j in range(d)}
        for j in self.U:
            if image[j] not in self.U:
                raise ValueError(f"I1: a linear part does not normalise the translations U (axis {j} goes to axis {image[j]})")
        for j, length in self.L.items():
            if image[j] not in self.L or self.L[image[j]] != length:
                raise ValueError(f"I1: a linear part does not normalise the lattice (axis {j} goes to axis {image[j]})")
        if isinstance(self.kind, AxisRotation) and image[self.kind.axis] != self.kind.axis:
            raise ValueError(f"I1: a linear part does not normalise the rotation about axis {self.kind.axis}")

    def same_coset(self, p: "tuple", q: "tuple") -> bool:
        """Do ``p`` and ``q`` lie in one coset?  Raises (invariant I2) when their linear parts agree up to the rotation group
        and their shifts do not: the group would hold a translation outside ``U + Lambda``."""
        d = self.d
        Qd = _int_product(_int_transpose(p[0], d), q[0], d)
        if not self.linear(Qd):
            if self.pitch != 0 and isinstance(self.kind, AxisRotation) and _int_determinant(Qd, d) == 1:
                a = self.kind.axis
                if all(Qd[i * d + a] == (1 if i == a else 0) for i in range(d)):
                    raise ValueError(
                        "I2: closure fails, the product of two representatives is a turn about the axis of a screw, "
                        "which is not a motion of the group"
                    )
            return False
        shift = self.reduce(_int_apply(_int_transpose(p[0], d), tuple(b - a for a, b in zip(p[1], q[1])), d))
        if any(shift):
            raise ValueError(
                f"I2: closure fails, a product of representatives lies outside the group (shift {tuple(map(str, shift))})"
            )
        return True


class _CosetSet:  # concept: group | role: part | kind: element
    """A growing list of coset representatives, with a dictionary on the linear part when that part is rigid."""

    def __init__(self, rules: _CosetRules) -> None:
        self.rules = rules
        self.items: list[tuple] = []
        self._by_linear: dict[tuple[int, ...], list[int]] = {}

    def find(self, p: tuple) -> "int | None":
        if self.rules.rigid:
            candidates = self._by_linear.get(p[0], ())
        else:
            candidates = range(len(self.items))
        for k in candidates:
            if self.rules.same_coset(self.items[k], p):
                return k
        return None

    def add(self, p: tuple) -> None:
        self._by_linear.setdefault(p[0], []).append(len(self.items))
        self.items.append(p)


def _canonical_cosets(
    component: IdentityComponent,
    lattice: Lattice,
    motions: "tuple[RigidMotion, ...]",
    shifts: "tuple[tuple[Fraction, ...], ...] | None" = None,
) -> "CosetMotions":
    r"""The canonical coset representatives of the group generated by ``motions``, ``component`` and ``lattice``.

    The cosets of :math:`G^0(U+\Lambda)` are found by closing the generators exactly in the rationals (a shift that
    disagrees with its linear part raises, invariant I2).  The identity coset is represented by the identity; every other
    coset by the signed permutation :func:`_coset_key` picks (the fewest entries differing from the identity, then the least
    row-major tuple), paired with its reduced shift; the tuple lists the identity coset first and the others sorted.  The
    reduced shifts are rationals and stay rationals in the result (:attr:`CosetMotions.shifts`): a shift reduced modulo a
    lattice length is in general not a double, and the motions carry its nearest double.  ``shifts``, when given, are the
    exact translations of ``motions`` (the canonical form of a group read back from its own cosets); otherwise each
    translation is read as the exact value of its double.
    """
    d = component.ambient
    rules = _CosetRules(component, lattice)
    generators = []
    for k, m in enumerate(motions):
        Q = _signed_permutation_ints(m.linear)
        if Q is None:
            raise ValueError("the linear part of a coset representative must be a coordinate signed permutation")
        rules.require_normalising(Q)
        exact = shifts[k] if shifts is not None else tuple(_exact(x, "a shift") for x in m.translation)
        generators.append((Q, rules.reduce(tuple(exact))))
    cosets = _CosetSet(rules)
    start = (rules.identity, tuple(Fraction(0) for _ in range(d)))
    cosets.add(start)
    frontier = [start]
    while frontier:
        r = frontier.pop()
        for g in generators:
            product = (_int_product(r[0], g[0], d), rules.reduce(tuple(a + b for a, b in zip(r[1], _int_apply(r[0], g[1], d)))))
            if cosets.find(product) is None:
                cosets.add(product)
                frontier.append(product)
    permutations = _signed_permutations(d)
    others = []
    for Q, t in cosets.items[1:]:
        if rules.rigid:
            least = Q
        else:
            Qt = _int_transpose(Q, d)
            least = min((P for P in permutations if rules.linear(_int_product(Qt, P, d))), key=_coset_key)
        others.append((least, t))
    others.sort(key=lambda item: (_coset_key(item[0]), item[1]))
    pairs = [(rules.identity, cosets.items[0][1])] + others
    return CosetMotions(tuple(tuple(Q) for Q, _ in pairs), tuple(tuple(t) for _, t in pairs))


def _coset_key(Q: "tuple[int, ...]") -> "tuple[int, tuple[int, ...]]":
    """The order that picks a coset's representative: the fewest entries differing from the identity matrix, then the least
    row-major integer tuple.

    The identity represents its own coset (no entry differs).  The rule keeps the representatives the circle and dihedral
    groups have always had (the vertical mirror of :math:`O(2)_a`, the horizontal mirror :math:`\\sigma_h` of
    :math:`D_{\\infty h}`); the plain least row-major tuple would represent :math:`D_{\\infty h}`'s horizontal-mirror coset
    by the inversion :math:`-I`, which lies in it, and the identity coset of :math:`SO(2)_a` by a half-turn.
    """
    d = round(len(Q) ** 0.5)
    return (sum(1 for i, x in enumerate(Q) if x != (1 if i % (d + 1) == 0 else 0)), Q)


@dataclass(frozen=True)
class CosetMotions:  # concept: group | role: part | kind: element
    r"""One rigid motion per coset of the continuous part and the lattice, held as its canonical data: each linear part a
    coordinate signed permutation as its integer entries (``linears``, row-major), each translation an exact rational
    (``shifts``).  The motions and their stacked arrays are cached; a shift reduced modulo a lattice length need not be a
    double, and its motion then carries the nearest one.  The closure of the set (invariant I2) is decided exactly when a
    :class:`Realization` is built from it.
    """

    linears: "tuple[tuple[int, ...], ...]"
    shifts: "tuple[tuple[Fraction, ...], ...]"

    def __post_init__(self) -> None:
        linears = tuple(tuple(int(x) for x in L) for L in self.linears)
        shifts = tuple(tuple(_rational(x, "a shift") for x in t) for t in self.shifts)
        if not linears:
            raise ValueError("a finite part has at least the identity coset; `linears` must not be empty")
        if len(shifts) != len(linears):
            raise ValueError(f"one shift per linear part: {len(linears)} linear parts, {len(shifts)} shifts")
        d = round(len(linears[0]) ** 0.5)
        for L, t in zip(linears, shifts):
            if len(L) != d * d or len(t) != d:
                raise ValueError("the motions of one finite part share one dimension")
            if _signed_permutation_ints(np.array(L, dtype=float).reshape(d, d)) is None:
                raise ValueError(f"the linear part of a coset motion must be a coordinate signed permutation, got {L}")
        object.__setattr__(self, "linears", linears)
        object.__setattr__(self, "shifts", shifts)

    @property
    def dimension(self) -> int:
        return len(self.shifts[0])

    @cached_property
    def motions(self) -> "tuple[RigidMotion, ...]":
        d = self.dimension
        return tuple(
            RigidMotion(np.array(L, dtype=float).reshape(d, d), np.array([float(x) for x in t]))
            for L, t in zip(self.linears, self.shifts)
        )

    @cached_property
    def _stack(self) -> "tuple[np.ndarray, np.ndarray]":
        return np.stack([m.linear for m in self.motions]), np.stack([m.translation for m in self.motions])


def _snapped(motion: RigidMotion) -> RigidMotion:
    """``motion`` with its linear part replaced by the coordinate signed permutation it lies within :data:`_ELEMENT_ATOL` of,
    when there is one; the translation is never altered."""
    Q = np.round(motion.linear)
    if np.abs(motion.linear - Q).max() <= _ELEMENT_ATOL and _signed_permutation_ints(Q + 0.0) is not None:
        return RigidMotion(Q + 0.0, motion.translation)
    return motion


def _family_name(tag: "Cn | Dnh") -> str:
    """The name of a member of the families :math:`C_n` and :math:`D_{nh}`, rendered from its parameter."""
    return f"C_{tag.n}" if isinstance(tag, Cn) else f"D_{tag.n}h"


def _tag_text(tag: object) -> str:
    if isinstance(tag, Cn):
        return f"Cn({tag.n})"
    if isinstance(tag, Dnh):
        return f"Dnh({tag.n})"
    return str(tag.value) if isinstance(tag, _NamedSubgroup) else repr(tag)


@dataclass(frozen=True)
class NamedPointGroup:  # concept: group | role: part | kind: element
    r"""A finite family whose linear parts are not coordinate signed permutations: :math:`C_n` and :math:`D_{nh}` about z
    for n other than 1, 2 and 4, and :math:`I_h`.

    The tag is the one :class:`SubgroupOfO3` holds.  Its closure is the family's own theorem, checked on the family at
    :data:`_ELEMENT_ATOL`; it admits no shift and no lattice (a shifted hexagonal group is refused,
    SCOPE-BOUNDARY[oblique-group] machinery: a canonical form of a group that is not coordinate-aligned; ruling: Q3 (a),
    the orchestrator, 2026-12-15, ontology_w6_spec section 4; revisit: a geometry whose group is not coordinate-aligned).
    """

    tag: "Cn | Dnh | _NamedSubgroup"

    def __post_init__(self) -> None:
        tag = self.tag
        if not (isinstance(tag, (Cn, Dnh)) or tag is _NamedSubgroup.IcosahedralIh):
            raise ValueError(f"a named point group is a Cn, a Dnh or the icosahedral group, got {tag!r}")
        if all(_signed_permutation_ints(op.linear) is not None for op in _realized_ops(tag) or ()):
            raise ValueError(
                f"{_tag_text(tag)} has coordinate signed permutations for linear parts, so its one form is CosetMotions"
            )

    @property
    def dimension(self) -> int:
        return 3


@functools.cache
def _named_elements(tag: "Cn | Dnh | _NamedSubgroup") -> "tuple[RigidMotion, ...]":
    """The elements of a named finite family, closed from its own generators (never through the door)."""
    ops = _realized_ops(tag)
    if ops is None:
        raise ValueError(f"{tag!r} is not a finite family")
    return tuple(_close_group(ops))


@functools.cache
def _named_stack(tag: "Cn | Dnh | _NamedSubgroup") -> "tuple[np.ndarray, np.ndarray]":
    elements = _named_elements(tag)
    return np.stack([m.linear for m in elements]), np.stack([m.translation for m in elements])


@dataclass(frozen=True, eq=False)
class Realization(ContentIdentity):  # concept: group | role: part | kind: set
    r"""A closed subgroup of :math:`E(d)`, :math:`d \le 3`, as an extension :math:`1 \to T \to G \to P \to 1`: its
    translations :math:`T` (a continuous part :math:`U` and a lattice :math:`\Lambda`), its rotation algebra and its finite
    part, with a pitch on a rotation generator and a shift on a finite element allowed.

    A group has ONE canonical form, built at one restricted door (:meth:`generated_by`) in the rationals, and its
    equality, hash and digest are the content's (:class:`~orpheus.values.content.ContentIdentity`), so two generating sets
    of one group are one value and a shift has an exact encoding.  Every predicate is one body: an element lies in
    :math:`G` iff it lies in some coset (:meth:`contains_element`); :math:`H \subseteq G` iff :math:`\mathfrak h \subseteq
    \mathfrak g` and every representative of :math:`H` is an element (:meth:`contains`); :math:`g` normalises :math:`G`
    iff it preserves :math:`\mathfrak g` and conjugates every representative into :math:`G` (:meth:`is_normalised_by`),
    the WHOLE motion, so a translation along a mirror's normal does not normalise the mirror; :math:`G` normalises
    :math:`H` iff its component does, exactly, and each of its representatives does (:meth:`normalises`).  A
    hand-maintained relation table is a claim with no construction behind it; a realization cannot disagree with itself.

    Invariants, each an unconditional ``raise`` at construction: (I1) the linear parts normalise :math:`U + \Lambda` and
    the rotation algebra; (I2) closure, the product of two representatives lies in the coset of a representative, so a
    shift cannot disagree with its linear part; (I3) the lattice axes and the translation axes are disjoint; (I4) the
    action is polar (:class:`NonPolarAction`); the finite part is canonical, the dimensions agree and are at most 3.

    Parameters
    ----------
    component:
        The continuous part.
    finite:
        :class:`CosetMotions`, the canonical coset representatives (the identity coset first), or
        :class:`NamedPointGroup`; build it with :meth:`generated_by` and the named constructors, never by hand.
    lattice:
        The lattice of translations, along coordinate axes outside the translations of ``component``.
    """

    component: IdentityComponent
    finite: "CosetMotions | NamedPointGroup"
    lattice: Lattice

    def __post_init__(self) -> None:
        if not isinstance(self.component, IdentityComponent):
            raise TypeError(f"component must be an IdentityComponent, got {type(self.component).__name__}")
        if not isinstance(self.finite, (CosetMotions, NamedPointGroup)):
            raise TypeError(f"finite must be CosetMotions or NamedPointGroup, got {type(self.finite).__name__}")
        if not isinstance(self.lattice, Lattice):
            raise TypeError(f"lattice must be a Lattice, got {type(self.lattice).__name__}")
        d = self.component.ambient
        if self.lattice.axes.ambient != d or self.finite.dimension != d:
            raise ValueError(
                f"the dimensions disagree: component {d}, lattice {self.lattice.axes.ambient}, finite part {self.finite.dimension}"
            )
        lattice_axes = set(self.lattice.axes.axes)
        if lattice_axes & set(self.component.translations.axes):
            raise ValueError("I3: the lattice axes and the translation axes must be disjoint")
        kind = self.component.rotation
        if lattice_axes:
            if isinstance(kind, AxisRotation):
                if lattice_axes - {kind.axis}:
                    raise ValueError("I1: a rotation about one axis does not normalise a lattice along another axis")
                if kind.pitch != 0:
                    raise ValueError("I1: a lattice along the axis of a screw is not closed (the pitch is incommensurate)")
            elif not isinstance(kind, NoRotation):
                raise ValueError("I1: a rotation group does not normalise a lattice")
        if isinstance(self.finite, CosetMotions):
            if _canonical_cosets(self.component, self.lattice, self.finite.motions, self.finite.shifts) != self.finite:
                raise ValueError(
                    "the finite part is not the canonical coset representatives of its group (identity first, least "
                    "signed permutations, shifts reduced); build the group with Realization.generated_by"
                )
        else:
            self._check_named(self.finite)
        _require_polar(self.component)

    def _check_named(self, named: NamedPointGroup) -> None:
        if self.component.ambient != 3:
            raise ValueError(f"{_OBLIQUE_GROUP}: a named point group is a group in dimension 3")
        if self.lattice.axes.axes:
            raise ValueError(f"{_OBLIQUE_GROUP}: a named point group admits no lattice")
        if not isinstance(self.component.rotation, NoRotation):
            raise ValueError(f"{_OBLIQUE_GROUP}: a named point group admits no continuous rotation")
        U = self.component.translations.axes
        Qs, _ = _named_stack(named.tag)
        for j in U:
            outside = [i for i in range(3) if i not in U]
            if outside and np.abs(Qs[:, outside, j]).max() > _ELEMENT_ATOL:
                raise ValueError("I1: a linear part does not normalise the translations U")

    # -- the door ---------------------------------------------------------------------------------------------------

    @classmethod
    def generated_by(
        cls,
        motions: "tuple[RigidMotion, ...]",
        twists: "tuple[tuple[np.ndarray, np.ndarray], ...]",
        lattice: Lattice,
    ) -> "Realization":
        r"""The group generated by ``motions`` (the finite part), ``twists`` (the continuous part) and ``lattice``.

        Each twist is a pair: :math:`\omega` as a :math:`d \times d` skew matrix and :math:`v`.  The dimension is the
        lattice's.  Every real is converted to its exact rational; the reduction is row reduction over the rationals, never
        a floating orthonormalisation.  The door admits coordinate-aligned translations, rotation axes through the origin
        after reduction, coordinate-aligned lattices and the two arms of the finite part; it refuses an oblique
        translation subspace, rotation axis or lattice, an axis off the origin, a finite part of neither arm and a
        :class:`NamedPointGroup` with a shift or a lattice, with a ``ValueError`` naming the boundary.

        A linear part within :data:`_ELEMENT_ATOL` of a coordinate signed permutation is that signed permutation exactly (a
        half-turn built from ``cos`` and ``sin`` has entries of order :math:`10^{-16}`, and the group it generates must not
        depend on that rounding), and a generator with no shift whose linear part already lies in the rotation group of the
        continuous part adds nothing (a group has one form whichever redundant generators it is given).

        SCOPE-BOUNDARY[oblique-group] machinery: a canonical form of a group that is not coordinate-aligned; ruling: Q3 (a),
        the orchestrator, 2026-12-15, ontology_w6_spec section 4; revisit: a geometry whose group is not coordinate-aligned
        (none is in use).
        """
        if not isinstance(lattice, Lattice):
            raise TypeError(f"lattice must be a Lattice, got {type(lattice).__name__}")
        d = lattice.axes.ambient
        component = IdentityComponent.spanned_by(d, tuple(twists))
        motions = tuple(motions)
        for m in motions:
            if not isinstance(m, RigidMotion):
                raise TypeError(f"the finite part is given as RigidMotions, got {type(m).__name__}")
            if m.dimension != d:
                raise ValueError(f"a motion of dimension {m.dimension} cannot generate a group in dimension {d}")
        motions = tuple(_snapped(m) for m in motions)
        motions = tuple(m for m in motions if not (np.all(m.translation == 0.0) and component.contains_element(RigidMotion(m.linear))))
        if all(_signed_permutation_ints(m.linear) is not None for m in motions):
            return cls(component, _canonical_cosets(component, lattice, motions), lattice)
        return cls._named(motions, component, lattice)

    @classmethod
    def _named(cls, motions: "tuple[RigidMotion, ...]", component: IdentityComponent, lattice: Lattice) -> "Realization":
        """The named arm: close the linear parts at :data:`_ELEMENT_ATOL` and match the closed set element for element
        against each family's own element set (built from the family's generators, never through the door)."""
        if component.ambient != 3:
            raise ValueError(f"{_OBLIQUE_GROUP}: a finite part that is not a set of signed permutations is admitted in dimension 3 only")
        closed = list(_close_rigid_motions([RigidMotion(m.linear) for m in motions], dimension=3))
        order = len(closed)
        candidates: list[Cn | Dnh | _NamedSubgroup] = [Cn(order)]
        if order % 4 == 0:
            candidates.append(Dnh(order // 4))
        if order == 120:
            candidates.append(_NamedSubgroup.IcosahedralIh)
        for tag in candidates:
            family = _named_stack(tag)[0] if _realized_ops(tag) is not None else None
            if family is None or len(family) != order:
                continue
            if all(bool(np.abs(family - m.linear).max(axis=(1, 2)).min() <= _ELEMENT_ATOL) for m in closed):
                break
        else:
            raise ValueError(f"{_OBLIQUE_GROUP}: the finite part is a group of order {order} that is neither a signed-permutation group nor a named family")
        if lattice.axes.axes:
            raise ValueError(f"{_OBLIQUE_GROUP}: a named point group admits no lattice")
        if any(float(np.abs(m.translation).max()) > 0.0 for m in motions):
            raise ValueError(f"{_OBLIQUE_GROUP}: a named point group admits no shift")
        if all(_signed_permutation_ints(op.linear) is not None for op in _realized_ops(tag) or ()):
            return cls(component, _canonical_cosets(component, lattice, tuple(_realized_ops(tag) or ())), lattice)
        return cls(component, NamedPointGroup(tag), lattice)

    # -- the named d = 3 groups ----------------------------------------------------------------------------------------

    @staticmethod
    def _no_lattice() -> Lattice:
        return Lattice(CoordinateSubspace(3, ()), ())

    @classmethod
    def trivial(cls) -> "Realization":
        """The group :math:`\\{e\\}` in space."""
        return cls.generated_by((), (), cls._no_lattice())

    @classmethod
    def cn(cls, n: int) -> "Realization":
        r""":math:`C_n`: the :math:`n` proper rotations about z (``cn(1)`` IS :meth:`trivial`: one group, one spelling)."""
        tag = Cn(_whole(n, "n"))
        ops = _realized_ops(tag) or []
        if all(_signed_permutation_ints(op.linear) is not None for op in ops):
            return cls.generated_by(tuple(ops), (), cls._no_lattice())
        return cls(IdentityComponent(CoordinateSubspace(3, ()), NoRotation()), NamedPointGroup(tag), cls._no_lattice())

    @classmethod
    def dnh(cls, n: int) -> "Realization":
        r""":math:`D_{nh}` of order :math:`4n`: the prism group about z."""
        tag = Dnh(_whole(n, "n"))
        ops = _realized_ops(tag) or []
        if all(_signed_permutation_ints(op.linear) is not None for op in ops):
            return cls.generated_by(tuple(ops), (), cls._no_lattice())
        return cls(IdentityComponent(CoordinateSubspace(3, ()), NoRotation()), NamedPointGroup(tag), cls._no_lattice())

    @classmethod
    def mirror(cls, axis: str) -> "Realization":
        r""":math:`\{e, \sigma_a\}`, the reflection in the plane NORMAL to ``axis``."""
        return cls.generated_by((_reflections(_checked_axis(axis))[0],), (), cls._no_lattice())

    @classmethod
    def so2(cls, axis: str) -> "Realization":
        r""":math:`SO(2)_a`, the rotations about ``axis``."""
        return cls.generated_by((), ((_skew(_axis_vector(_checked_axis(axis))), np.zeros(3)),), cls._no_lattice())

    @classmethod
    def o2(cls, axis: str) -> "Realization":
        r""":math:`O(2)_a`, the rotations about ``axis`` and the mirrors through it."""
        axis = _checked_axis(axis)
        sigma = RigidMotion.reflection(normal=_axis_vector(_perpendicular_letter(axis)))
        return cls.generated_by((sigma,), ((_skew(_axis_vector(axis)), np.zeros(3)),), cls._no_lattice())

    @classmethod
    def dinfh(cls) -> "Realization":
        r""":math:`D_{\infty h}` about z: the rotations, :math:`\sigma_h` and the vertical mirrors."""
        return cls.generated_by(
            (RigidMotion.reflection(normal=_axis_vector("z")), RigidMotion.reflection(normal=_axis_vector("x"))),
            ((_skew(_axis_vector("z")), np.zeros(3)),),
            cls._no_lattice(),
        )

    @classmethod
    def so3(cls) -> "Realization":
        r""":math:`SO(3)`."""
        return cls.generated_by((), tuple((_skew(e), np.zeros(3)) for e in np.eye(3)), cls._no_lattice())

    @classmethod
    def o3(cls) -> "Realization":
        r""":math:`O(3)`: :math:`SO(3)` and the inversion."""
        return cls.generated_by(
            (RigidMotion.inversion(3),), tuple((_skew(e), np.zeros(3)) for e in np.eye(3)), cls._no_lattice()
        )

    @classmethod
    def oh(cls) -> "Realization":
        r""":math:`O_h`, the 48 signed permutations, from a cyclic permutation, a transposition and a sign flip."""
        generators = (
            RigidMotion.signed_permutation(permutation=(1, 2, 0), signs=(1.0, 1.0, 1.0)),
            RigidMotion.signed_permutation(permutation=(1, 0, 2), signs=(1.0, 1.0, 1.0)),
            RigidMotion.signed_permutation(permutation=(0, 1, 2), signs=(-1.0, 1.0, 1.0)),
        )
        return cls.generated_by(generators, (), cls._no_lattice())

    @classmethod
    def ih(cls) -> "Realization":
        r""":math:`I_h`, the 120 elements of the icosahedral group."""
        return cls(IdentityComponent(CoordinateSubspace(3, ()), NoRotation()), NamedPointGroup(_NamedSubgroup.IcosahedralIh), cls._no_lattice())

    # -- the data ---------------------------------------------------------------------------------------------------

    def content_parts(self) -> "tuple[tuple[str, object], ...]":
        """The canonical form, five parts in order: the dimension, the translation axes, the rotation kind (a pitch as a
        string pair), the lattice (sorted ``(axis, length)`` pairs, each length a string pair) and the finite part."""
        c = self.component
        lattice = tuple(sorted((a, _pair(Fraction(x))) for a, x in zip(self.lattice.axes.axes, self.lattice.lengths)))
        if isinstance(self.finite, CosetMotions):
            finite: tuple = ("cosets", tuple(
                (L, tuple(_pair(x) for x in t))
                for L, t in zip(self.finite.linears, self.finite.shifts)
            ))
        else:
            finite = ("tag", _tag_text(self.finite.tag))
        return (
            ("dimension", c.ambient),
            ("translations", c.translations.axes),
            ("rotation", c.rotation.content()),
            ("lattice", lattice),
            ("finite", finite),
        )

    @property
    def dimension(self) -> int:
        """The dimension :math:`d` of the space the group acts on."""
        return self.component.ambient

    @property
    def lie_dimension(self) -> int:
        """The dimension of the Lie algebra, the translations included (the old ``dim``; ``dimension`` is the ambient field)."""
        return self.component.lie_dimension

    @property
    def is_finite(self) -> bool:
        """``True`` for a group with no continuous part and no lattice: its representatives are every element."""
        return self.component.lie_dimension == 0 and not self.lattice.axes.axes

    @property
    def is_trivial(self) -> bool:
        r"""``True`` for :math:`\{e\}` (a property, as ever: written without parentheses)."""
        return self.is_finite and isinstance(self.finite, CosetMotions) and len(self.finite.motions) == 1

    @property
    def representatives(self) -> "tuple[RigidMotion, ...]":
        """One motion per coset of the continuous part and the lattice, the identity first (every element, for a finite group)."""
        if isinstance(self.finite, CosetMotions):
            return (_closure_order(self) if self.is_finite else None) or self.finite.motions
        return _named_elements(self.finite.tag)

    @property
    def elements(self) -> "tuple[RigidMotion, ...]":
        """Every element, defined for a FINITE group, where the representatives are the elements."""
        if not self.is_finite:
            raise ValueError(
                "a continuous group has no finite element set; ask its identity component and coset representatives instead."
            )
        return self.representatives

    @property
    def name(self) -> str:
        """The name of the group: a string, never ``None``.

        A member of the families :math:`C_n` and :math:`D_{nh}` that is not a signed-permutation group, and :math:`I_h`,
        answers its name from its parameter; a signed-permutation group that a named constructor builds answers that
        constructor's name (the first of the 27 named groups, in the order Trivial first, that it equals); any other group answers a rendering of its canonical form that prints all five content
        parts, so two different groups have two names.
        """
        if isinstance(self.finite, NamedPointGroup):
            tag = self.finite.tag
            return tag.value if isinstance(tag, _NamedSubgroup) else _family_name(tag)
        for tag, group in _named_groups():
            if group == self:
                return SubgroupOfO3(tag).name
        return "Realization" + "".join(f"[{label}={value!r}]" for label, value in self.content_parts())

    @property
    def rotation_axis(self) -> "int | None":
        r"""The coordinate index of the axis every element of an AXIAL group in space fixes pointwise, else ``None``
        (:math:`D_{\infty h}` flips its axis, :math:`SO(3)` and :math:`O(3)` move it, a finite group has none)."""
        kind = self.component.rotation
        if self.dimension != 3 or not isinstance(kind, AxisRotation):
            return None
        a = kind.axis
        if all(np.array_equal(m.linear[:, a], np.eye(3)[a]) for m in self.representatives):
            return a
        return None

    @property
    def mirror_axis(self) -> "int | None":
        """The negated coordinate index of a single-mirror group in space (its sole non-identity element is one coordinate
        reflection through the origin), else ``None``."""
        if self.dimension != 3 or not isinstance(self.finite, CosetMotions) or not self.is_finite:
            return None
        if len(self.finite.motions) != 2:
            return None
        m = self.finite.motions[1]
        diagonal = np.diag(m.linear)
        if np.abs(m.translation).max() == 0.0 and np.array_equal(m.linear, np.diag(diagonal)) and int((diagonal == -1.0).sum()) == 1:
            return int(np.flatnonzero(diagonal == -1.0)[0])
        return None

    # -- membership and the laws ------------------------------------------------------------------------------------

    def _stack(self) -> "tuple[np.ndarray, np.ndarray]":
        if isinstance(self.finite, CosetMotions):
            return self.finite._stack
        return _named_stack(self.finite.tag)

    def contains_element(self, motion: RigidMotion, *, atol: float = _ELEMENT_ATOL) -> bool:
        r"""``motion`` :math:`\in G`, on the data: it lies in some coset :math:`r\,G^0(U + \Lambda)`, i.e. :math:`r^{-1}g`
        has a linear part in the rotation group and a shift in :math:`U + \Lambda` (and, on a screw, along its axis at
        the pitch of its turn).  The whole motion is read, translation included."""
        if motion.dimension != self.dimension:
            raise ValueError(f"a motion of dimension {motion.dimension} is not an element of a group in dimension {self.dimension}")
        Qs, ts = self._stack()
        Q, t = motion.linear, motion.translation
        d = self.dimension
        Qd = np.einsum("rji,jk->rik", Qs, Q)
        shift = np.einsum("rji,rj->ri", Qs, t[None, :] - ts)
        kind = self.component.rotation
        ok = kind.holds(Qd, atol)
        U = self.component.translations.axes
        pitch = float(self.component.pitch)
        for i in range(d):
            if i in U:
                continue
            x = shift[:, i]
            if i in self.lattice.axes.axes:
                length = self.lattice.lengths[self.lattice.axes.axes.index(i)]
                ok &= np.abs(x - length * np.round(x / length)) <= atol
            elif isinstance(kind, AxisRotation) and i == kind.axis and pitch != 0.0:
                b, c = (i + 1) % 3, (i + 2) % 3
                theta = np.arctan2(Qd[:, c, b], Qd[:, b, b])
                turns = np.round((x / pitch - theta) / (2.0 * np.pi))
                ok &= np.abs(x - pitch * (theta + 2.0 * np.pi * turns)) <= atol
            else:
                ok &= np.abs(x) <= atol
        return bool(ok.any())

    def _lattice_translations(self) -> "tuple[RigidMotion, ...]":
        d = self.dimension
        return tuple(
            RigidMotion.translation_by(length * np.eye(d)[a]) for a, length in zip(self.lattice.axes.axes, self.lattice.lengths)
        )

    def contains(self, other: "Realization", *, atol: float = _ELEMENT_ATOL) -> bool:
        r""":math:`H \subseteq G`: :math:`\mathfrak h \subseteq \mathfrak g` (exactly), every representative of :math:`H` and
        every lattice translation of :math:`H` is an element of :math:`G`."""
        if other.dimension != self.dimension:
            return False
        return (
            self.component.contains(other.component)
            and all(self.contains_element(s, atol=atol) for s in other.representatives)
            and all(self.contains_element(s, atol=atol) for s in other._lattice_translations())
        )

    def is_subset_of_product(
        self, *, gamma: "Realization", kappa: "Realization", atol: float = _ELEMENT_ATOL,
    ) -> bool:
        r""":math:`G \subseteq \Gamma K`: :math:`\mathfrak g \subseteq \mathfrak k` and every representative :math:`r` of
        :math:`G` (and every lattice translation) has some :math:`\gamma \in \Gamma` with :math:`\gamma^{-1} r \in K`
        (the theorem is on :meth:`SubgroupOfO3.is_subset_of_product`, which guards that :math:`\Gamma` is finite before
        delegating here).  :meth:`contains` is the :math:`\Gamma = \{e\}` case."""
        if not kappa.component.contains(self.component):
            return False
        return all(
            any(kappa.contains_element(g.inverse() @ r, atol=atol) for g in gamma.elements)
            for r in (*self.representatives, *self._lattice_translations())
        )

    def is_normalised_by(self, motion: RigidMotion, *, atol: float = _ELEMENT_ATOL) -> bool:
        r""":math:`g G g^{-1} = G` for the WHOLE motion :math:`g = (A, s)`: :math:`g` preserves :math:`\mathfrak g`, carries
        the lattice onto itself and conjugates every representative into :math:`G`, where conjugation sends :math:`(Q, t)`
        to :math:`(AQA^{-1},\, At + (I - AQA^{-1})s)`.  This answers the descent to :math:`\mathbb{R}^d/G`; the descent to
        :math:`S^{d-1}/P` is the question of :meth:`linear_part`, asked of the linear part of the motion.  A
        translation along a mirror's normal does not normalise the mirror: the answer of the linear part alone is
        ``True``, and `[M]` 6 of 6 probed groups are fooled by it."""
        if motion.dimension != self.dimension:
            raise ValueError(f"a motion of dimension {motion.dimension} cannot normalise a group in dimension {self.dimension}")
        if not self.component.is_normalised_by(motion, atol=atol):
            return False
        if not all(self.contains_element(RigidMotion.translation_by(motion.linear @ t.translation), atol=atol) for t in self._lattice_translations()):
            return False
        return all(self.contains_element(r.conjugated_by(motion), atol=atol) for r in self.representatives)

    def normalises(self, other: "Realization", *, atol: float = _ELEMENT_ATOL) -> bool:
        r"""Every element of :math:`G` normalises :math:`H`: the identity component exactly
        (:meth:`IdentityComponent.normalises`), the representatives and the lattice translations one by one."""
        return (
            self.component.normalises(other, atol=atol)
            and all(other.is_normalised_by(r, atol=atol) for r in self.representatives)
            and all(other.is_normalised_by(t, atol=atol) for t in self._lattice_translations())
        )

    def linear_part(self) -> "Realization":
        r"""The group of linear parts: the rotation algebra and the finite part with every translation and shift dropped, a
        :class:`Realization` with no translation, no lattice and no shift (the group :math:`P` of the sequence
        :math:`1 \to T \to G \to P \to 1`, as acting on directions)."""
        if isinstance(self.finite, NamedPointGroup):
            return self
        d = self.dimension
        twists = tuple(
            (W, np.zeros(d))
            for (W, _), row in zip(self.component._twist_floats, self.component._rows)
            if any(x != 0 for x in row[: _rotation_count(d)])
        )
        return Realization.generated_by(
            tuple(RigidMotion(m.linear) for m in self.finite.motions), twists, Lattice(CoordinateSubspace(d, ()), ())
        )

    def generic_orbit_dimension(self, points: np.ndarray) -> int:
        r"""The dimension of this group's generic orbit through ``points``: the largest :math:`G^0`-orbit over the probe set
        (:meth:`IdentityComponent.orbit_dimension`; the coset representatives and the lattice move orbits without
        changing their dimension).  NOT :attr:`lie_dimension`: :math:`O(3)` has dimension 3 and 2-dimensional orbits on
        :math:`S^2`.  2, 2, 2, 1, 0, 1 on the slab, the 1-D cylinder, the sphere, the (r,z) cylinder, Cartesian 3-D and
        Cartesian 2-D."""
        return self.component.orbit_dimension(points)

    @property
    def orbit_stabiliser(self) -> "Realization":
        r"""The largest group with this group's orbits: the group an orbit space is NAMED BY (a property: the isotropy at a
        point is :meth:`Quotient.isotropy`, a different verb).

        A finite group is its own; :math:`SO(3)` gives :math:`O(3)`; a torus gives :math:`O(2)_a` when :math:`O(2)_a`
        contains it and itself when it contains :math:`O(2)_a` (the stabiliser of the axis as a line,
        :math:`D_{\infty h}`).  A group with translations or a lattice is not spelled.
        """
        if self.is_finite:
            return self
        if self.component.translations.axes or self.lattice.axes.axes or self.dimension != 3:
            raise NotImplementedError(
                f"the orbit stabiliser of {self.name} — a group with translations or a lattice — is not spelled; no shipped member reaches this."
            )
        if self.component.dim == 3:
            return Realization.o3()
        axial = Realization.o2(_letter_of(self.component.axis))
        if axial.contains(self):
            return axial
        if self.contains(axial):
            return self
        raise NotImplementedError(
            f"the orbit stabiliser of {self.name} — a group with a torus component neither inside nor containing "
            f"{axial.name} — is not spelled; no shipped member reaches this."
        )

    def generic_images(self, points: np.ndarray) -> "list[np.ndarray]":
        r"""The images of ``points`` under a GENERIC set of the group's elements.

        A finite group: every element.  A rotation component: rotations by INCOMMENSURATE angles
        (:data:`_INCOMMENSURATE_ANGLES`), each composed with every coset representative, a generic element of each
        component, because a finite sample of a continuous group generates a finite SUBgroup, and a sample of right angles
        generates :math:`C_4`, which `[M]` 2026-09-02 falsely admits the :math:`m = \pm 4` real-harmonic slots at :math:`L
        \ge 4` (``vv-principles`` #13).  A continuous translation or a lattice samples the finite part only (a translation
        does not move a direction).  :math:`SO(3)` and :math:`O(3)` refuse until a consumer needs them.

        The images of a continuous group depend on WHICH element represents each coset, since a representative is composed with
        the sampled angles and not with the whole circle: another choice samples other points of the same orbits.
        """
        pts = np.asarray(points, dtype=float)
        kind = self.component.rotation
        if isinstance(kind, FullRotation) and kind.ambient == 3:
            raise NotImplementedError(
                "a group with SO(3) as its identity component has no rotation axis to sample about, and its generic "
                "images are not sampled another way; no consumer has needed them yet."
            )
        reps = self.representatives
        if isinstance(kind, NoRotation):
            return [pts @ r.linear.T for r in reps]
        if isinstance(kind, AxisRotation):
            rotations = [RigidMotion.rotation_about_axis(axis=self.component.axis, angle=a) for a in _INCOMMENSURATE_ANGLES]
        else:
            rotations = [RigidMotion(np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])) for a in _INCOMMENSURATE_ANGLES]
        return [pts @ (rotation @ r).linear.T for r in reps for rotation in rotations]


@functools.cache
def _closure_order(group: Realization) -> "tuple[RigidMotion, ...] | None":
    """The elements of a finite group in the order its generating set closes to when it is one of the named finite groups,
    else ``None`` (its canonical coset order stands).

    The readers that pair a group's elements with a recorded list (the certificates of a measure's invariance) hold
    the order in which a named group has always listed them.  The order is a function of the value, so two equal
    groups list the same elements.

    ELEGANCE-DEBT[element-order] #809: one accessor serves two orders, the canonical coset order and the closure order of 27
    named groups; this lookup retires with ``SubgroupOfO3``, when the recorded certificates are compared without an order."""
    for tag, named in _named_groups():
        if _realized_ops(tag) is not None and named == group:
            return _named_elements(tag)
    return None


@functools.cache
def _tags_contain(outer, inner) -> bool:
    """:meth:`SubgroupOfO3.contains` on the two TAGS — memoised, because a
    containment answer is a pure function of them and the lattice walk asks
    :math:`O(n^3)` questions per measure, most of them repeats (`[M]` 420
    per walk on a slab rule — 203 distinct pairs, 217 cache hits,
    ``cache_info`` after one ``gauss_legendre(8).measure.symmetry_groups()``,
    2026-09-03)."""
    if outer == inner:
        return True
    return _realize(outer).contains(_realize(inner))


def _checked_axis(axis: str) -> str:
    """``axis`` is one of the three coordinate letters, or a ``ValueError`` names it."""
    if axis not in AXIS_NAMES:
        raise ValueError(f"axis must be one of {AXIS_NAMES}, got {axis!r}")
    return axis


@functools.cache
def _named_groups() -> "tuple[tuple[_NamedSubgroup | Cn | Dnh | Mirror | SO2 | O2, Realization], ...]":
    """The 27 named groups of :class:`SubgroupOfO3`, each with its tag, in the order :attr:`Realization.name` matches them
    (``Trivial`` before ``Cn(1)``, which is the same group)."""
    tags = (
        _NamedSubgroup.Trivial,
        *(Cn(n) for n in range(2, 7)),
        *(Dnh(n) for n in range(1, 7)),
        *(Mirror(a) for a in AXIS_NAMES),
        *(SO2(a) for a in AXIS_NAMES),
        *(O2(a) for a in AXIS_NAMES),
        _NamedSubgroup.Dinfh,
        _NamedSubgroup.OctahedralOh,
        _NamedSubgroup.IcosahedralIh,
        _NamedSubgroup.SO3,
        _NamedSubgroup.O3,
    )
    return tuple((tag, _realize(tag)) for tag in tags)


@functools.cache
def _realize(tag) -> Realization:
    r"""The realization of a tag — the ONE place the tag is read for structure, through the named constructors of
    :class:`Realization`.

    :math:`SO(2)_a = \exp(\mathbb R[\hat a]_\times)`; :math:`O(2)_a = SO(2)_a \sqcup SO(2)_a\,\sigma_v`; :math:`D_{\infty h} =
    SO(2)_z \sqcup SO(2)_z\sigma_h \sqcup SO(2)_z\sigma_v \sqcup SO(2)_z\sigma_h\sigma_v`; :math:`SO(3) = \exp\mathfrak{so}(3)`;
    :math:`O(3) = SO(3) \sqcup SO(3)(-I)`; the finite members by closing their generating set (:func:`_realized_ops`).
    Memoised on the tag — an immutable value — because the lattice walk asks :math:`O(n^3)` questions per measure and every
    one would otherwise re-close the same group (`[M]` a single walk once rebuilt :math:`I_h` 41 times, 9.3 s of a 9.4 s walk).
    """
    if isinstance(tag, SO2):
        return Realization.so2(tag.axis)
    if isinstance(tag, O2):
        return Realization.o2(tag.axis)
    if isinstance(tag, Mirror):
        return Realization.mirror(tag.axis)
    if isinstance(tag, Cn):
        return Realization.cn(tag.n)
    if isinstance(tag, Dnh):
        return Realization.dnh(tag.n)
    named = {
        _NamedSubgroup.Trivial: Realization.trivial,
        _NamedSubgroup.Dinfh: Realization.dinfh,
        _NamedSubgroup.OctahedralOh: Realization.oh,
        _NamedSubgroup.IcosahedralIh: Realization.ih,
        _NamedSubgroup.SO3: Realization.so3,
        _NamedSubgroup.O3: Realization.o3,
    }
    if tag in named:
        return named[tag]()
    raise ValueError(f"{tag!r} is not a member of the lattice; a tag with no arm here would otherwise read as CONTINUOUS.")


_INCOMMENSURATE_ANGLES: tuple[float, ...] = (
    1.0, float(np.sqrt(2.0)), float(np.e), 2.5, float(np.sqrt(7.0)),
    float(np.pi / 3.0 + 0.1),
)


def _axis_vector(axis: str) -> np.ndarray:
    """The unit vector along a named coordinate axis."""
    try:
        return np.eye(3)[AXIS_INDEX[axis]]
    except KeyError:
        raise ValueError(f"axis must be x/y/z, got {axis!r}") from None


def _reflections(axis: str) -> list[RigidMotion]:
    r"""The single coordinate mirror whose NORMAL is ``axis``.

    :math:`\sigma_x` is the reflection in the plane :math:`x = 0`, i.e. the
    one with normal :math:`\hat e_x` — not "a reflection through the x axis",
    which in :math:`\mathbb{R}^3` would be :math:`\mathrm{diag}(1,-1,-1)`, a
    half-turn with :math:`\det = +1`. The core makes the wrong reading
    unspellable by taking ``normal`` keyword-only; this wrapper exists to
    translate the tag's axis LETTER into that normal.
    """
    return [mirror_motion(axis, 3)]


def _inversion_op() -> RigidMotion:
    r"""Inversion through the origin, :math:`x \to -x`.

    :math:`\det = (-1)^3 = -1`, and it fixes only the origin — so in
    :math:`\mathbb{R}^3` it is neither a reflection (which would fix a plane)
    nor a rotation (which would fix a line). That is why the core builds it
    from its definition rather than from either family.
    """
    return RigidMotion.inversion(3)


def _cyclic_ops(n: int) -> list[RigidMotion]:
    r""":math:`C_n`: the ``n`` proper rotations about the z-axis.

    The angles are the :math:`n`-th roots of unity, taken from
    :func:`~orpheus.geometry.roots_of_unity.roots_of_unity` as exact points
    on the circle rather than recomputed from :math:`\theta_k = 2\pi k/n`
    through :func:`numpy.cos`. Two reasons, and the second is the
    structural one:

    1. The symmetric angles have exactly-representable components
       (:math:`\cos(\pi/2) = 0`) that a rounded :math:`\pi/2` does not
       reproduce. `[M]` at :math:`n = 4` this takes the operator matrices
       from 30/36 exactly-representable entries to **36/36**, and the
       landing residual on ``product(4, 4)`` from ``2.1e-16`` to exactly
       ``0.0``.
    2. It is the SAME generator the azimuthal rules are built from
       (:func:`~orpheus.numerics.quadrature.periodic_trapezoid`). A checker
       that derives its own cosines is a second spelling of the very nodes
       it is checking — so the two sides could drift, and the tolerance
       absorbing that drift would be reported as the rule's own accuracy.
    """
    cos, sin = roots_of_unity(np.arange(n), n)
    return [
        RigidMotion.rotation_from_circle_point(
            plane=(_axis_vector("x"), _axis_vector("y")), point=(cos[k], sin[k])
        )
        for k in range(n)
    ]


def _vertical_mirrors(n: int) -> list[RigidMotion]:
    r"""The n vertical mirror planes of :math:`D_{nh}` (containing the z-axis).

    Built as the **coset** :math:`C_n\,\sigma_0` — that is,
    :math:`\sigma_k = R(2\pi k/n)\,\sigma_0`, where :math:`\sigma_0` is the
    :math:`\varphi = 0` mirror (normal :math:`\hat e_y`). This is the group
    fact :math:`D_n = C_n \sqcup C_n\sigma` spelled directly, and it has
    three consequences worth naming:

    - The mirror set IS the rotation set carried by one reflection, not a
      second trigonometric construction of the same angles. There is one
      source of truth for the :math:`n`-fold angles in this module.
    - :math:`\sigma_0` is a coordinate mirror, hence a bit-exact signed
      diagonal, so composing with it is a column sign flip and introduces
      **no** round-off. `[M]` the mirrors' landing residual is therefore
      exactly EQUAL to the rotations' on every rule measured — the mirror
      half can no longer be the worse half, which it previously was by
      1.7--4.8x because it went through a half-angle and a normalisation.
    - The half-angle disappears. The normal at :math:`k\pi/n + \pi/2` is
      a root of unity of order :math:`4n`, i.e. a *different* generator
      from the rule's own order-:math:`n` one; the coset form needs only
      the order-:math:`n` roots the rules themselves use.

    The plane placement is the convention that matters, and it is fixed
    by the standard :math:`D_{nh}` setting: the principal axis along z
    with a vertex on the **x-axis**, so :math:`\sigma_v` through
    :math:`\varphi = 0` is a symmetry. This is the setting every
    azimuthal rule in the tree is built in —
    :func:`~orpheus.numerics.quadrature.periodic_trapezoid` puts a node
    at :math:`\varphi = 0` for the unshifted (``NODE_ALIGNED``) family.
    Composing on the RIGHT by :math:`\sigma_0` is what places the k-th
    plane at :math:`k\pi/n`: :math:`\sigma_k` sends
    :math:`\varphi \mapsto 2\pi k/n - \varphi`, whose fixed azimuths are
    :math:`k\pi/n` and :math:`k\pi/n + \pi`.

    Previously the k-th **normal** was placed at :math:`k\pi/n`, i.e.
    every plane was rotated by :math:`\pi/2`. For even ``n`` that maps
    the normal set onto itself (:math:`\pi/2` is then a multiple of
    :math:`\pi/n`) and is invisible; for **odd** ``n`` it is a
    genuinely different set of planes, and
    ``Dnh(n).is_invariant(product(4, n))`` read ``False`` for
    ``n = 3, 5, 7`` while the rule is demonstrably closed under the
    :math:`\varphi = 0` mirror at every ``n``. Orthogonality,
    determinant, closure and group order are all preserved by a rotated
    mirror set, so none of those checks can see it. Two gates can, by
    different mechanisms: the plane-placement gate in
    ``tests/gates/numerics/test_invariance_verdicts.py`` compares the placement against
    the setting, and the mirror-accuracy gate in
    ``tests/gates/numerics/test_symmetry_exactness.py`` sees it as a RESIDUAL
    — rotating the planes takes the mirrors off the odd-``n`` rule
    entirely, so the landing blows up from ``2.5e-16`` to ``1.97e-01``.
    `[M]` that second gate reds on odd ``n`` and stays green on even
    ``n``, which is this paragraph's own claim, measured.
    """
    sigma_0 = RigidMotion.reflection(normal=_axis_vector("y"))
    return [rotation @ sigma_0 for rotation in _cyclic_ops(n)]


@functools.cache
def _octahedral_ops() -> list[RigidMotion]:
    """Generator set for the full octahedral group :math:`O_h` (48 elements).

    Memoised (2026-09-01): it is a constant, and until the realization
    was cached (:func:`_realize`, 2026-09-02) every containment question
    involving :math:`O_h` asked ``_realized_ops`` for it — see
    :func:`_icosahedral_ops` for the measurement.

    The full group is generated by:

    - All sign flips on the three coordinate axes (8 elements,
      :math:`(\\pm 1)^3`).
    - All coordinate permutations of :math:`(x, y, z)` (6 elements,
      :math:`S_3`).

    The Cartesian product gives :math:`8 \\times 6 = 48` matrices —
    exactly :math:`|O_h|`. The orbit-closure check applies all 48; a
    measure invariant under all of them is :math:`O_h`-invariant.
    """
    from itertools import product, permutations
    return [
        RigidMotion.signed_permutation(permutation=perm, signs=signs)
        for signs in product([-1.0, 1.0], repeat=3)
        for perm in permutations([0, 1, 2])
    ]


@functools.cache
def _icosahedral_ops() -> list[RigidMotion]:
    """Generator set for the icosahedral group :math:`I_h` (120 elements).

    ⚠ Memoised (2026-09-01), and it matters: this "generator set" is
    itself a full 120-element CLOSURE (~0.2 s).  `[M]` before the
    realization was cached (:func:`_realize`, 2026-09-02) a single
    ``symmetry_groups`` walk (then ``maximal_invariance_groups``, in this
    module) over a product rule rebuilt it
    **41 times** (9.3 s of a 9.4 s walk) once the axial family offered
    three axes instead of one — the retired containment dispatch asked
    for the generating set on every question, before any element cache
    was consulted.

    The icosahedral group is generated by a 5-fold rotation about a
    vertex axis and a 3-fold rotation about a face axis, plus
    inversion. We construct a representative orbit by:

    1. Listing the 12 vertices of a regular icosahedron.
    2. Generating proper rotations that map the first vertex to each
       other vertex (12 cosets) — gives the 60 elements of :math:`I`.
    3. Multiplying by inversion to extend to :math:`I_h` (120 elements).

    This is the standard construction; see Hamermesh 1962 §9.4.
    """
    # Icosahedron vertices (golden-ratio convention, normalised).
    phi = (1.0 + np.sqrt(5.0)) / 2.0
    raw = np.array([
        [0,  1,  phi], [0,  1, -phi], [0, -1,  phi], [0, -1, -phi],
        [1,  phi, 0], [1, -phi, 0], [-1,  phi, 0], [-1, -phi, 0],
        [phi, 0,  1], [phi, 0, -1], [-phi, 0,  1], [-phi, 0, -1],
    ], dtype=float)
    raw /= np.linalg.norm(raw[0])

    # 5-fold rotation about the axis through raw[0] = (0, 1, phi)/|.|.
    axis5 = raw[0]
    R5 = _rotation_about_axis(axis5, 2.0 * np.pi / 5.0)

    # 3-fold rotation about a face center (choose center of face
    # containing raw[0], raw[2], raw[8]: average and normalise).
    face = (raw[0] + raw[2] + raw[8]) / 3.0
    axis3 = face / np.linalg.norm(face)
    R3 = _rotation_about_axis(axis3, 2.0 * np.pi / 3.0)

    # The group generated by the 5-fold, the 3-fold and inversion IS I_h —
    # 120 elements. The hand-rolled BFS that used to live here (with its own
    # dedup-by-allclose and its own iteration cap) was a second closure
    # implementation; the core's is the one that carries the cap as a NAMED
    # refusal.
    return list(_close_rigid_motions([R5, R3, _inversion_op()]))


def _rotation_about_axis(axis: np.ndarray, theta: float) -> RigidMotion:
    r"""Rotation about ``axis`` by ``theta``.

    Delegates to the core, which builds the rotation **plane** orthogonal to
    ``axis`` and rotates in it. "About an axis" is a three-dimensional
    convenience — the :math:`(d-2)`-dimensional fixed set happens to be a line
    — not a separate construction.
    """
    return RigidMotion.rotation_about_axis(axis=axis, angle=theta)


# ---------------------------------------------------------------------------
# Public attribute install
# ---------------------------------------------------------------------------

# Pre-instantiated singletons attached to the public class. These are
# the canonical way users obtain a SubgroupOfO3 for a named entry.
SubgroupOfO3.Trivial = SubgroupOfO3._from_named(_NamedSubgroup.Trivial)
SubgroupOfO3.Dinfh = SubgroupOfO3._from_named(_NamedSubgroup.Dinfh)
SubgroupOfO3.OctahedralOh = SubgroupOfO3._from_named(_NamedSubgroup.OctahedralOh)
SubgroupOfO3.IcosahedralIh = SubgroupOfO3._from_named(_NamedSubgroup.IcosahedralIh)
SubgroupOfO3.SO3 = SubgroupOfO3._from_named(_NamedSubgroup.SO3)
SubgroupOfO3.O3 = SubgroupOfO3._from_named(_NamedSubgroup.O3)


# ---------------------------------------------------------------------------
# The realized action of a finite group on a point set
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class OrbitCertificate:  # concept: orbit | role: annex | kind: record
    r"""The realized action of a group on a point set.

    Returned by the closure check instead of a bare ``True``. The check
    ALREADY computes, for each operator :math:`M` and node :math:`i`, the
    index :math:`\pi_M(i)` with :math:`M x_i = x_{\pi_M(i)}` — it simply
    discarded it. A ``-> bool`` predicate that internally builds the
    permutation IS the missing primitive; widening the return type is
    cheaper than minting a class to recompute it.

    Everything below is a *reading* of the permutations, not new work:

    * :attr:`singular_set` — the orbifold **singular set**
      :math:`\Sigma = \{x : \mathrm{Stab}(x) \neq \{e\}\}`. Because
      :math:`\pi_M(i) = i` means exactly :math:`M x_i = x_i`, i.e.
      :math:`x_i \in \mathrm{Fix}(M)`, membership is an **integer
      identity** — exact, with no tolerance. The only place a tolerance
      enters is matching nodes while BUILDING :math:`\pi`, which is the
      one place the question is honestly numerical.
    * ``stabilizer_order`` (the test-side oracle) — :math:`|\mathrm{Stab}(x_i)|`, the orbit
      type; by orbit-stabilizer the orbit length is :math:`|G|` divided
      by it.
    * :meth:`orbits` — the :math:`G`-orbits themselves.

    A certificate exists only for a :math:`G`-INVARIANT set, so
    :math:`\Sigma` is unrepresentable without the closure proof — which is
    the precondition ("the quotient is defined only on a G-invariant
    measure") enforced by construction rather than by a comment.  It is a
    statement about a group acting on a point set and needs nothing from a
    measure, which is why it lives here and not beside the measure that
    builds it (S5, 2026-10-19).
    """

    operators: tuple[RigidMotion, ...]
    permutations: tuple[Permutation, ...]

    @property
    def n_points(self) -> int:
        return self.permutations[0].n if self.permutations else 0

    @property
    def _non_identity(self) -> list[Permutation]:
        """The permutations of operators other than the identity.

        The identity fixes every point, so including it would report the
        whole set as singular. The test asks the ELEMENT whether it is the
        identity of its own dimension, rather than comparing against a
        hard-coded ``np.eye(3)`` — the certificate is a statement about a
        group acting on a point set, and nothing in it is three-dimensional.
        """
        return [
            perm
            for M, perm in zip(self.operators, self.permutations)
            if not M.approximately_equals(RigidMotion.identity(M.dimension))
        ]

    @property
    def singular_set(self) -> np.ndarray:
        r"""Indices of the **singular points** — :math:`\Sigma`.

        A point is singular iff some non-identity group element fixes it.
        Under a reflection the fixed locus is a **mirror**; a point fixed
        by two mirrors is a corner reflector; a point on a rotation axis
        with no mirror is a cone point.
        """
        fixed = np.zeros(self.n_points, dtype=bool)
        for perm in self._non_identity:
            fixed[perm.fixed_points] = True
        return np.flatnonzero(fixed)

    def orbits(self) -> tuple[np.ndarray, ...]:
        """The :math:`G`-orbits, as arrays of node indices."""
        parent = list(range(self.n_points))

        def find(a: int) -> int:
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            return a

        for perm in self.permutations:
            for i, j in enumerate(perm.indices):
                ra, rb = find(i), find(int(j))
                if ra != rb:
                    parent[ra] = rb

        buckets: dict[int, list[int]] = {}
        for i in range(self.n_points):
            buckets.setdefault(find(i), []).append(i)
        return tuple(np.array(v, dtype=np.int64) for v in buckets.values())


# ---------------------------------------------------------------------------
# The subgroup lattice, and walking it
# ---------------------------------------------------------------------------
#
# Crystallography does not ASK a structure what its symmetry group is — it
# walks the subgroup lattice downward from high symmetry until it reaches
# the symmetry the structure actually has. The graph is the Hasse diagram of
# the lattice: nodes are groups, edges are MAXIMAL-subgroup relations
# (International Tables Vol. A1 renders it as a Bärnighausen tree).
#
# A DECLARED invariance group is a claim with no construction behind it, and
# such claims have already shipped false here twice. A COMPUTED one cannot lie
# about the object it was computed from.


def _distinct_azimuths(points: np.ndarray, atol: float) -> int:
    r"""Number of distinct azimuthal angles among the off-axis points.

    Bounds the cyclic families: a :math:`C_n` rotation (``n > 1``) fixes no
    azimuth, so the azimuths split into FREE orbits of size ``n`` and
    therefore ``n`` divides this count. That turns two infinite families
    into a handful of divisors.  ``atol`` is BOTH the off-axis cut and the
    angle-merge window (until R2 of #434 a literal ``1e-9`` shadowed the
    argument for the merge, so the function's own parameter could not move
    its answer — `[M]` inert on all 15 shipped rules, witnessed by a
    manufactured pair of near-coincident azimuths).
    """
    rho = np.hypot(points[:, 0], points[:, 1])
    off_axis = points[rho > atol]
    if off_axis.shape[0] == 0:
        return 0
    phi = np.sort(np.mod(np.arctan2(off_axis[:, 1], off_axis[:, 0]), 2.0 * np.pi))
    distinct = [phi[0]]
    for p in phi[1:]:
        if p - distinct[-1] > atol:
            distinct.append(float(p))
    # The first and last can be the same angle seen either side of the branch.
    if len(distinct) > 1 and (2.0 * np.pi - distinct[-1] + distinct[0]) < atol:
        distinct.pop()
    return len(distinct)


def candidate_groups(points: np.ndarray, *, atol: float) -> tuple[SubgroupOfO3, ...]:
    r"""The expressible groups worth testing against a point set in
    :math:`\mathbb{R}^3`.

    The named entries always, plus :math:`C_n` / :math:`D_{nh}` for each
    divisor of the points' distinct-azimuth count (see
    :func:`_distinct_azimuths` for why divisors suffice).  ``points`` are
    AMBIENT points — a measure hands its support's
    :meth:`~orpheus.geometry.manifold.GSpace.ambient_points`, the orbit
    barycentres on a quotient (ruling 46), never the stored width: until R2
    of #434 this branched on ``measure.nodes.shape[1]``, so ONE fold had two
    candidate sets by spelling (`[M]` 20 names at ambient width, 15 at chart
    width, reporting {D_2h} and {sigma_x, sigma_y, sigma_z}).  On the
    barycentres a polar marginal's set is :math:`(\mu, 0, 0)`, two
    z-azimuths, so :math:`D_{2h}` is offered and absorbs :math:`\sigma_x`
    in the walk's answer.  ``atol`` is a POSITION window (the off-axis cut
    and the angle merge) and is the caller's to state: this module sits
    below the measure that owns the node window.
    """
    named = [
        SubgroupOfO3.Trivial,
        SubgroupOfO3.Dinfh, SubgroupOfO3.OctahedralOh,
        SubgroupOfO3.IcosahedralIh, SubgroupOfO3.SO3, SubgroupOfO3.O3,
    ]
    # All three mirrors, always. The parameter set of a reflection family
    # is {x, y, z} — FINITE BY CONSTRUCTION, so unlike Cn/Dnh (which need
    # the distinct-azimuth divisor bound to stay finite) it needs no bound
    # at all, and unlike the retired parameter-free Z2 it offers the walk
    # all three planes instead of silently only sigma_z.
    named += [SubgroupOfO3.Mirror(a) for a in AXIS_NAMES]
    # And all three axial rotation groups, for the same reason: offering
    # only z (what the retired bare SO2 amounted to) made every x-pole
    # rule — the slab's own polar marginal — read as carrying no
    # continuous symmetry at all.
    named += [SubgroupOfO3.SO2(a) for a in AXIS_NAMES]
    # And the three stabilisers O(2)_a above them (#432, 2026-09-02).
    # Finite-vs-finite the walk never sees them as equal, and on a polar
    # marginal they are what is MAXIMAL: the slab's rule reports O(2)_x
    # (with its μ → −μ mirror σ_x beside it, since σ_x flips the axis and
    # so lies in neither) where it used to stop at the rotations.
    named += [SubgroupOfO3.O2(a) for a in AXIS_NAMES]
    n_az = _distinct_azimuths(np.asarray(points, dtype=float), atol)
    families: list[SubgroupOfO3] = []
    for d in (d for d in range(1, n_az + 1) if n_az % d == 0) if n_az else (1,):
        if d > 1:  # C_1 IS Trivial, already in `named`; D_1h is a real group of order 4
            families.append(SubgroupOfO3.Cn(d))
        families.append(SubgroupOfO3.Dnh(d))
    return tuple(named + families)


def _maximal(groups: Iterable[SubgroupOfO3]) -> tuple[SubgroupOfO3, ...]:
    """Those members not STRICTLY contained in another member.

    Strict containment — ``h ⊇ g`` and not ``g ⊇ h`` — as the docstring has
    always said; until R2 of #434 the body tested ``h != g and h.contains(g)``,
    which drops BOTH members of an equal-but-distinct pair (`[M]` with
    ``Cn(1)`` a second value for ``{e}`` that emptied the walk's answer on a
    symmetry-free measure; R1 merged the pair, so no expressible pair can
    tell the two predicates apart today — the gate's witness is synthetic).
    """
    items = list(groups)
    return tuple(
        g for g in items
        if not any(h.contains(g) and not g.contains(h) for h in items)
    )


def maximal_subgroups(
    group: SubgroupOfO3, candidates: Iterable[SubgroupOfO3],
) -> tuple[SubgroupOfO3, ...]:
    """The Hasse edges below ``group`` — its maximal proper subgroups.

    Derived from :meth:`SubgroupOfO3.contains`, never tabulated: a
    hand-drawn Bärnighausen tree would be exactly the unverifiable claim
    the computed lattice exists to eliminate.
    """
    below = [h for h in candidates if h != group and group.contains(h)]
    return _maximal(below)


def maximal_satisfying(
    predicate: Callable[[SubgroupOfO3], bool],
    candidates: Iterable[SubgroupOfO3],
    *,
    method: Literal["walk", "bruteforce"] = "walk",
) -> tuple[SubgroupOfO3, ...]:
    r"""The maximal candidates satisfying ``predicate``.

    For a DOWNWARD-CLOSED predicate (if :math:`G` satisfies it and
    :math:`H \le G`, so does :math:`H` — invariance is one), the satisfying
    set is an order ideal, giving the walk both prunings: a failing node
    kills every supergroup, a passing node implies every subgroup.

    Parameters
    ----------
    method : {"walk", "bruteforce"}
        ``"walk"`` descends the Hasse diagram with both prunings;
        ``"bruteforce"`` tests every candidate.  ⚠ Their agreement is NOT
        evidence that the predicate is downward-closed, nor that the lattice
        is right: the walk descends from every failing node, so it visits
        every candidate not below an accepted one, and the two return the
        same maximal set for ANY predicate (`[M]` 2000 of 2000 random
        non-downward-closed predicates on LS8's 32 candidates, 0
        disagreements; S5's finding F2, 2026-10-19).  They are one definition
        evaluated twice; downward closure has its own law gate
        (``test_invariance_verdicts.py::test_invariance_is_downward_closed``).
    """
    cands = tuple(candidates)
    if method == "bruteforce":
        return _maximal(g for g in cands if predicate(g))
    if method != "walk":
        raise ValueError(f"method must be 'walk' or 'bruteforce', got {method!r}")

    accepted: list[SubgroupOfO3] = []
    visited: set[SubgroupOfO3] = set()
    stack = list(_maximal(cands))
    while stack:
        group = stack.pop()
        if group in visited:
            continue
        visited.add(group)
        if any(a.contains(group) for a in accepted):
            continue  # already implied by an accepted supergroup
        if predicate(group):
            accepted.append(group)  # everything below is implied — do not descend
        else:
            stack.extend(maximal_subgroups(group, cands))
    return _maximal(accepted)


__all__ = [
    "IdentityComponent",
    "OrbitCertificate",
    "Realization",
    "SubgroupOfO3",
    "candidate_groups",
    "maximal_satisfying",
    "maximal_subgroups",
]
