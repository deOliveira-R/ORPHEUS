r"""The deck transformations: how a domain continues across one of its faces.

A transport domain :math:`D` closes its boundary in exactly two ways (the architecture of record, :ref:`bc-architecture-of-record`).
Either the domain *ends* at the face and an exterior model supplies the inflow (a boundary condition, a response
kernel plus a source, which is the transport layer's), or the domain *continues* across the face: the inflow
trace at :math:`f` is the outflow trace at a partner face :math:`f'` carried by an isometry :math:`g` of the
covering space,

.. math::

    \gamma_-\psi|_f = G_g\,\gamma_+\psi|_{f'},

with :math:`G_g` the Koopman operator of :math:`g`. :math:`G_g` is invertible, measure preserving and has no
parameter beyond :math:`g`: it has no amplitude, no source, nothing to scale. This module is the geometry's half:
the isometry classes, the two decks that are minted, the pairing a realizer reads of a deck, and the parse of a
face role. It names no response and imports no transport vocabulary.

**The classes of isometry (Chasles).** A non-identity isometry of :math:`E^n` (:math:`n \le 3`) is of exactly one
of six types: translation, reflection, rotation, glide reflection, screw motion, rotoreflection (a type, not a
conjugacy class: translations of different lengths are not conjugate).
Dimension 1 has two (translation, reflection), dimension 2 four (adding rotation and glide reflection),
dimension 3 six. :class:`IsometryClass` enumerates them and :data:`ISOMETRY_CLASSES_BY_DIMENSION` records which
exist where.

**Why only two are minted.** The admissible decks of a chart are :math:`N(G_c)/G_c`, the normaliser of the
chart's own symmetry group modulo that group; on a Cartesian axis that is the mirror and the translation, and on
a 1-D radial chart it is trivial (:func:`admitted_decks`: a reflecting curved wall is a response, never a deck).
A rotation's partner face is not derivable from the face (a quarter turn about a corner pairs ``xmin`` with
``ymin`` or ``ymax``), a glide reflection and a screw carry a translation part and a rotoreflection an order, so
their fields are designed with the 2-D and 3-D geometry values. Minting them now would mint four types with
guessed fields and four unreachable arms in every method. The classification stays complete because the
deferred classes are rows of :data:`DEFERRED_DECKS`, keyed by the Enum, each naming the type it will have and the
machinery that mints it.

**A deck has no field.** The face fixes the plane (mirror), the partner and the direction of the translation, so
:class:`MirrorDeck` and :class:`TranslationDeck` store nothing and compare equal to themselves by type. A wrong
axis declaration (the class of defect where a mirror carried an axis different from its face's) is unspellable.
The position of a mirror plane is not stored on the deck: it is the box's, and :func:`pairing_of` reads it, so the
pairing's motion carries the plane at the face (a translation :math:`2p`) while a realizer reads only the motion's
linear part, on which the offset has no effect.

**Dispatch.** :data:`DeckTransformation` is a closed sum type and there is no registry. Two mechanisms read it,
and they govern different things. BEHAVIOUR (what a deck does: its motion at a face) is an exhaustive ``match`` ending
in ``case _: assert_never(...)`` (:func:`exact_deck_motion`, the one derivation of a deck's motion, which
:func:`deck_motion` rounds and :func:`pairing_of` lifts into the ambient space), so the day a third deck is minted the
type checker fails that match until it decides; the partner of a face is a method of each deck (``partner``), read
without a frame. MEMBERSHIP (is this value a deck, which deck types does a chart admit) reads the alias
itself, by ``isinstance(x, DeckTransformation)`` and ``get_args(DeckTransformation)``, so a minted deck is a member
the moment the alias names it and no site re-spells the union by hand.

**Who reads a deck.** The colouring (:mod:`orpheus.geometry.colouring`) compares the two end roles of a slab and reads
which faces a deck pairs; the binding (:func:`orpheus.transport.boundary_conditions.bind`) partitions a carrier's roles
into decks and tags; four of the five realizer tables (SN, diffusion, CP, MC) hold one
:class:`~orpheus.transport.boundary_conditions.DeckRealizer` that matches the sum exhaustively; MoC registers none, so
a deck meets that table's unregistered door (#654). The theory of the split between a deck (a symmetry of the domain,
a gluing) and a response (a model of the exterior) is :ref:`bc-architecture-of-record`.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from types import MappingProxyType
from collections.abc import Iterable
from fractions import Fraction
from typing import TYPE_CHECKING, ClassVar, Mapping, TypeAlias, assert_never, get_args

import numpy as np

from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.face import Face, require_face
from orpheus.geometry.transformation import RigidMotion
from orpheus.values.content import ContentIdentity

if TYPE_CHECKING:
    from orpheus.geometry.region_partition import Box
    from orpheus.geometry.spatial_group import Section

__all__ = [
    "DEFERRED_DECKS",
    "ISOMETRY_CLASSES_BY_DIMENSION",
    "DeckError",
    "DeckTransformation",
    "DeferredDeck",
    "FacePairing",
    "FaceRole",
    "IsometryClass",
    "MirrorDeck",
    "TranslationDeck",
    "admitted_decks",
    "check_pairings_close",
    "deck_motion",
    "exact_deck_motion",
    "pairing_of",
    "parse_face_role",
    "parse_face_role_on",
    "parse_face_roles",
]


class DeckError(ValueError):  # concept: role | role: annex | kind: record
    """The geometry's refusal of an ill-posed deck declaration (not a boundary-condition error)."""


class IsometryClass(Enum):  # concept: role | role: component | kind: element
    """The six types of non-identity isometries of :math:`E^n`, :math:`n \\le 3` (Chasles)."""

    TRANSLATION = "translation"
    REFLECTION = "reflection"
    ROTATION = "rotation"
    GLIDE_REFLECTION = "glide reflection"
    SCREW_MOTION = "screw motion"
    ROTOREFLECTION = "rotoreflection"


#: The classes that exist in each dimension; the classes of dimension :math:`n` are a proper subset of those of
#: :math:`n + 1`.
ISOMETRY_CLASSES_BY_DIMENSION: Mapping[int, frozenset[IsometryClass]] = MappingProxyType(
    {
        1: frozenset({IsometryClass.TRANSLATION, IsometryClass.REFLECTION}),
        2: frozenset(
            {IsometryClass.TRANSLATION, IsometryClass.REFLECTION, IsometryClass.ROTATION, IsometryClass.GLIDE_REFLECTION}
        ),
        3: frozenset(IsometryClass),
    }
)


@dataclass(frozen=True, eq=False)
class MirrorDeck(ContentIdentity):  # concept: role | role: arm | kind: element
    r"""The face is glued to itself by the reflection in its own plane: the domain continues as its mirror image.

    No field: the face fixes the plane. Two mirror decks are equal whichever face they sit on, and generate the
    same group :math:`\mathbb{Z}_2`.
    """

    isometry_class: ClassVar[IsometryClass] = IsometryClass.REFLECTION

    def partner(self, face: Face) -> Face:
        """The face a mirror glues ``face`` to: the face itself."""
        return face


@dataclass(frozen=True, eq=False)
class TranslationDeck(ContentIdentity):  # concept: role | role: arm | kind: element
    r"""The face is glued to the opposite face of the same axis by a translation: the domain is periodic.

    No field: the face fixes the partner (:attr:`~orpheus.geometry.face.Face.opposite`) and the direction. The
    length of the translation is the box's width, read at the face (:func:`exact_deck_motion`): a deck does not know
    the domain's extent.
    """

    isometry_class: ClassVar[IsometryClass] = IsometryClass.TRANSLATION

    def partner(self, face: Face) -> Face:
        """The face a translation glues ``face`` to: the opposite face of its axis."""
        return face.opposite


#: The minted decks, a closed sum.
DeckTransformation: TypeAlias = MirrorDeck | TranslationDeck

#: What a boundary face carries: a deck (the domain continues) or an ``int`` tag (the domain ends; the tag names
#: the exterior model the problem binds to it). A ``bool`` is not a tag.
FaceRole: TypeAlias = DeckTransformation | int


@dataclass(frozen=True)
class DeferredDeck:  # concept: role | role: annex | kind: record
    """An isometry class named and not minted: the type it will have and the machinery that mints it."""

    isometry_class: IsometryClass
    name: str
    trigger: str


#: The four classes the minted decks do not cover. Keyed by the Enum, so the classification is complete:
#: ``minted | deferred == set(IsometryClass)``.
DEFERRED_DECKS: Mapping[IsometryClass, DeferredDeck] = MappingProxyType(
    {
        IsometryClass.ROTATION: DeferredDeck(
            IsometryClass.ROTATION, "RotationDeck", "the 2-D geometry value (a rotation's partner face is not derivable from the face)"
        ),
        IsometryClass.GLIDE_REFLECTION: DeferredDeck(
            IsometryClass.GLIDE_REFLECTION, "GlideDeck", "the 2-D geometry value (a glide carries a translation part)"
        ),
        IsometryClass.SCREW_MOTION: DeferredDeck(
            IsometryClass.SCREW_MOTION, "ScrewDeck", "a 3-D geometry value (a screw carries an axis and a translation part)"
        ),
        IsometryClass.ROTOREFLECTION: DeferredDeck(
            IsometryClass.ROTOREFLECTION, "RotoreflectionDeck", "a 3-D geometry value (a rotoreflection carries an order)"
        ),
    }
)


@dataclass(frozen=True)
class FacePairing:  # concept: role | role: weld | kind: element | welded: role, face
    r"""What a realizer reads of a deck: the face, its partner, the rigid motion of the ambient space carrying the partner
    onto it, and the section of the orbit space the face bounds.

    Derived from a deck, a face, a section and a box by :func:`pairing_of`, never stored on the deck. The motion is the
    deck's motion at the face (:func:`exact_deck_motion`) lifted into the ambient space by the section
    (:meth:`~orpheus.geometry.spatial_group.Section.lift_motion`): the mirror's plane sits at the face's position and the
    translation is the box's exact width, rounded once to doubles. The class states the law its section can read:

    * the face and its partner are faces of the section (their axis is an axis of it);
    * a face paired with itself carries a reflection in its own plane: the linear part is the reflection of the column
      the section names for the face (:meth:`~orpheus.geometry.spatial_group.Section.normal`), and the translation lies
      along that column (the plane's position);
    * a pair of distinct faces whose motion is a translation (linear part the identity) is the periodic gluing: the
      partner is ``face.opposite`` and the translation is non-zero, along the face's column, with the face's outward
      sign;
    * a pair of distinct faces whose motion is not a translation (a rotation, a glide, a screw or a rotoreflection) is
      refused: it belongs to a class of :data:`DEFERRED_DECKS`, and a pairing exists only for a minted deck.

    What the law cannot read is the face's position, which is the box's and not the pairing's: a hand-built self-mirror
    may carry its plane anywhere along the column (a translation :math:`2q` for any :math:`q`), where :func:`pairing_of`
    places it at the face.

    The ordinate permutation a realizer reads is the action of the motion's linear part on directions
    (:attr:`~orpheus.geometry.transformation.RigidMotion.linear_part`): two boxes of different widths give two motions
    and one permutation.

    SCOPE-BOUNDARY[guard] machinery: the deferred decks of :data:`DEFERRED_DECKS`, each stating its own pairing law here.
    ruling: the orchestrator, wave 2 WF2.2 integration, 2026-10-23 (a pairing exists only for a minted deck; a quarter turn glues adjacent faces, so no law of today's admits it).
    revisit: when the first deferred deck is minted, its row adds its arm to this law.

    Raises
    ------
    DeckError
        If the law above fails. Under ``if __debug__:`` also ``TypeError`` if a face is not a
        :class:`~orpheus.geometry.face.Face` (a misuse check; the type checker reads ``face: Face``).
    """

    face: Face
    partner: Face
    motion: RigidMotion
    section: "Section"

    def __post_init__(self) -> None:
        if __debug__:
            for named in (self.face, self.partner):
                require_face(named, "FacePairing")
        for named in (self.face, self.partner):
            if named.axis >= self.section.dimension:
                raise DeckError(f"face {named} is on axis {named.axis}, not an axis of the {self.section.dimension}-dimensional section")
        column, sign = self.section.normal(self.face)
        ambient = self.section.subspace.ambient
        if self.motion.dimension != ambient:
            raise DeckError(f"face {self.face} is paired by a motion of dimension {self.motion.dimension}, not one of the ambient space of dimension {ambient}")
        along = self.motion.translation
        off_column = np.delete(along, column)
        if self.is_self_paired:
            reflection = np.eye(ambient)
            reflection[column, column] = -1.0
            if not (np.array_equal(self.motion.linear, reflection) and not np.any(off_column != 0.0)):
                raise DeckError(f"face {self.face} is paired with itself by a motion that is not the reflection in its own plane")
        elif self.motion.is_translation:
            if self.partner != self.face.opposite or np.any(off_column != 0.0) or np.sign(along[column]) != sign:
                raise DeckError(
                    f"face {self.face} is glued to {self.partner} by a translation {along.tolist()}: a translation pairs a face "
                    f"with its opposite, along its axis, with its outward sign"
                )
        else:
            raise DeckError(
                f"face {self.face} is glued to {self.partner} by a motion that is neither its own mirror nor a translation: "
                f"that is a deferred deck (DEFERRED_DECKS), and a pairing exists only for a minted deck"
            )

    @property
    def is_self_paired(self) -> bool:
        """The face is its own partner (a mirror)."""
        return self.partner == self.face

    @property
    def permutes_ordinates(self) -> bool:
        """The motion moves directions (it is not a translation): the single source is ``RigidMotion.is_translation``."""
        return not self.motion.is_translation

    @property
    def inverse(self) -> "FacePairing":
        r"""The pairing seen from the partner: :math:`(f', f, g^{-1})`, the adjoint's pairing (law L-A)."""
        return FacePairing(self.partner, self.face, self.motion.inverse(), self.section)


def pairing_of(deck: DeckTransformation, face: Face, *, section: "Section", box: "Box") -> FacePairing:
    """The pairing of ``face`` of ``box`` under ``deck``: the partner is the deck's (``deck.partner``) and the motion is
    :func:`deck_motion` lifted into the ambient space by ``section`` (:meth:`Section.lift_motion
    <orpheus.geometry.spatial_group.Section.lift_motion>`), so its lengths are those of :func:`exact_deck_motion` rounded once to
    doubles."""
    return FacePairing(face, deck.partner(face), section.lift_motion(deck_motion(deck, face, box)), section)


def exact_deck_motion(deck: DeckTransformation, face: "Face", box: "Box") -> tuple[int, Fraction]:
    r"""The motion of ``deck`` on ``face`` of ``box``, exact, as the pair :math:`(s, t)` of the map
    :math:`x_a \mapsto s\,x_a + t` on the face's axis :math:`a` (every other coordinate fixed); one exhaustive match.

    A mirror is the reflection in the face's plane at :math:`p`: :math:`(-1, 2p)`. A translation carries the opposite face
    onto this one: :math:`(+1, \pm w)`, :math:`w` the box's exact width on the axis and the sign the face's. :math:`p` and
    :math:`w` are the exact rationals of the box's doubles, so a motion read here is never rounded; the double motion
    (:func:`deck_motion`) is derived from this one.
    """
    match deck:
        case MirrorDeck():
            return -1, 2 * Fraction(box.position(face))
        case TranslationDeck():
            return 1, face.sign * box.width(face.axis)
        case _:
            assert_never(deck)


def deck_motion(deck: DeckTransformation, face: "Face", box: "Box") -> RigidMotion:
    """The motion of ``deck`` on ``face`` of ``box`` in doubles, in the box's coordinates: :func:`exact_deck_motion` rounded
    once, for the questions a group of motions answers in doubles (``is_normalised_by``)."""
    s, t = exact_deck_motion(deck, face, box)
    linear = np.eye(box.dimension)
    linear[face.axis, face.axis] = s
    return RigidMotion(linear, float(t) * np.eye(box.dimension)[face.axis])


def admitted_decks(coord: CoordSystem, axis: int) -> frozenset[type[DeckTransformation]]:
    r"""The deck types a face of ``axis`` admits on ``coord``: :math:`N(G_c)/G_c`.

    A Cartesian axis, and any non-radial axis of a curvilinear chart, admits the mirror and the translation. The
    radial first axis of a cylinder or a sphere admits none: :math:`G_c` absorbs the rotational symmetry and the
    quotient is trivial, so a reflecting curved wall is a response (a tagged face with a specular wall
    condition), never a deck.

    SCOPE-BOUNDARY[face-adapter] the radial axis is read from the coordinate word, a twin of :meth:`FlatQuotient.is_curved <orpheus.geometry.manifold.FlatQuotient.is_curved>`: of the three carriers that reach it through :func:`parse_face_role_on`, the radial axis mesh holds only the word, while the structured geometry and the mesh's face roles hold an orbit space.
    machinery: the carriers posed on a :class:`~orpheus.geometry.domain.Domain`, whose quotient answers ``is_curved`` for each face
    ruling: the orchestrator, 2026-12-18: tagged and reported rather than re-signed while one carrier holds only the word
    revisit: when the radial axis mesh is posed on a domain
    """
    if coord is not CoordSystem.CARTESIAN and axis == 0:
        return frozenset()
    return frozenset(get_args(DeckTransformation))


def parse_face_role(role: object, where: str) -> FaceRole:
    """A deck, or an ``int`` tag (numpy integers coerced to ``int``); anything else is a ``TypeError`` naming ``where``.

    A ``bool`` is not a tag (the twin of the material-id rule, ``orpheus/data/materials.py``). No sign restriction.
    """
    if isinstance(role, DeckTransformation):
        return role
    if isinstance(role, int | np.integer) and not isinstance(role, bool):
        return int(role)
    raise TypeError(f"{where}: a face role is a MirrorDeck, a TranslationDeck or an int tag, got {role!r} of type {type(role).__name__}")


def check_pairings_close(roles: Mapping[Face, FaceRole], where: str) -> None:
    """A deck gluing a face to a DIFFERENT face requires the same deck type there (an involution); else ``DeckError``.

    The partner is the deck's (``deck.partner``), read without a frame (today only the translation glues two faces; a
    mirror is self-paired and has nothing to close).
    """
    for face, role in roles.items():
        if isinstance(role, DeckTransformation):
            partner = role.partner(face)
            if partner != face and type(roles.get(partner)) is not type(role):
                raise DeckError(f"{where}: face {face} carries a {type(role).__name__} but its partner {partner} carries {roles.get(partner)!r}")


def tags_of(roles: Iterable[FaceRole]) -> frozenset[int]:
    """The tags among ``roles``, the decks excluded: the ONE predicate behind every ``tags`` property."""
    return frozenset(role for role in roles if not isinstance(role, DeckTransformation))


def parse_face_role_on(role: object, coord: CoordSystem, axis: int, where: str) -> FaceRole:
    r"""One face role, parsed and admitted on the ``axis`` of ``coord``: :func:`parse_face_role`, then the chart's deck rule.

    A deck on a face whose axis admits none (:func:`admitted_decks`: the radial first axis of a cylinder or a sphere)
    is a :class:`DeckError` naming the quotient :math:`W = N(G_c)/G_c`, which is trivial there. The one place the
    refusal is spelled: the geometry, both meshes and both axis classes read their roles through it.
    """
    parsed = parse_face_role(role, where)
    if isinstance(parsed, DeckTransformation) and type(parsed) not in admitted_decks(coord, axis):
        raise DeckError(
            f"{where}: a {type(parsed).__name__} on axis {axis} of a {coord.name.lower()} chart: "
            f"W = N(G_c)/G_c is trivial on the radial axis of a curvilinear chart: a reflecting curved wall is a response; "
            f"bind a specular exterior condition to a tag"
        )
    return parsed


def parse_face_roles(roles: Mapping[Face, object], coord: CoordSystem, where: str) -> dict[Face, FaceRole]:
    """The roles of named faces, each through :func:`parse_face_role_on` at its own axis, then the pairings closed once.

    ``roles`` maps a :class:`~orpheus.geometry.face.Face` to its declared role; the order of the result is the order given. The count
    of faces against the chart's inventory is the caller's (the geometry's boundary points, the mesh's
    ``face_inventory``): this function reads only what each face and its partner carry.
    """
    parsed = {face: parse_face_role_on(role, coord, face.axis, f"{where}[{face}]") for face, role in roles.items()}
    check_pairings_close(parsed, where)
    return parsed
