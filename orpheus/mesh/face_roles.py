r"""The boundary faces of a mesh and the role each one carries.

A mesh's boundary is a finite set of faces, and each face carries one role: a
deck (the domain continues across it) or an ``int`` tag (the domain ends there;
the problem binds the tag to an exterior condition). Both the set and its names follow from the mesh's coordinate system and
its extent, by the one rule of a domain's faces, :func:`~orpheus.geometry.domain.face_inventory`:
the faces of the mesh's box less those on a wall of the orbit space (the centre :math:`r = 0` of a solid cylinder or sphere is
an interior point and carries no role); each face is a :class:`~orpheus.geometry.face.Face`, a solid radial axis's outer
surface being ``Face(0, +1)`` (``xmax``).

:class:`FaceRoles` is the value both :class:`~orpheus.mesh.structured.Mesh1D`
and :class:`~orpheus.mesh.structured.Mesh2D` store: a mapping from face
to role over exactly the inventory, in inventory order. A role per face, rather
than per side, is the seed for a side whose faces carry different roles.

**What ``FaceRoles.over`` checks.** The method :meth:`FaceRoles.over` enforces the following. The declared faces are exactly the inventory (a keyed refusal names the faces the
mesh has, and :func:`~orpheus.geometry.domain.why_faces_differ` says why a face is wrong); every key is a :class:`~orpheus.geometry.face.Face` (a name is read at
:meth:`Face.parse <orpheus.geometry.face.Face.parse>`, the one door from a name to a face, before it reaches here); each role is a deck or an ``int``
tag; a deck is one the face's axis admits on the coordinate system
(:func:`~orpheus.geometry.deck.admitted_decks`: on a cylinder or a sphere the radial axis admits none, a reflecting curved
wall is a tagged face with a specular condition) and the pairings close
(:func:`~orpheus.geometry.deck.parse_face_roles`: a mirror pairs a face with itself, a translation pairs it with the
opposite face, and the opposite face must carry the translation too). :attr:`FaceRoles.tags` is the set of tags the
faces carry, which is what the binding's exact cover is taken over.

**A carrier need not store a FaceRoles.** ``Mesh1D`` and ``Mesh2D`` store one; ``MaterialMesh`` derives the same mapping from
its axes (its ``face_roles`` property returns :func:`~orpheus.mesh.axis.roles_of_axes` of the axes), and all three satisfy the binding's carrier contract
(:class:`~orpheus.transport.boundary_conditions.BoundaryCarrier`). The architecture of record is
:ref:`bc-architecture-of-record`.
"""

from __future__ import annotations

from collections.abc import Mapping


from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.deck import FaceRole, parse_face_roles, tags_of
from orpheus.geometry.domain import face_inventory, why_faces_differ
from orpheus.geometry.face import Face
from orpheus.geometry.region_partition import Box
from orpheus.values.content import FrozenMapping


class FaceRoles(FrozenMapping[Face, FaceRole]):  # concept: mesh | role: component | kind: element
    """One boundary role per face of a mesh: an ordered, frozen, picklable mapping.

    Built by :meth:`over`, which checks the declaration against the mesh's
    :func:`face_inventory`. Iteration yields the faces in inventory
    order. A :class:`~orpheus.values.content.FrozenMapping`, so equality
    and hash are content identity: the same faces carrying equal roles,
    whatever the order the caller gave; it is equal only to another
    ``FaceRoles``.
    """

    __slots__ = ()

    @classmethod
    def over(
        cls,
        box: Box,
        roles: object,
        where: str,
        *,
        coord: CoordSystem,
    ) -> "FaceRoles":
        """The roles of ``roles`` (a mapping from face to role) over the faces of ``box`` on ``coord``, or a keyed refusal.

        The faces are :func:`face_inventory` ``(coord, box)``. A key is a :class:`~orpheus.geometry.face.Face`; a face name is
        read at its one door, :meth:`Face.parse <orpheus.geometry.face.Face.parse>`, before it reaches this one.
        ``coord`` is required: a default of ``CARTESIAN`` would admit a mirror on a radial face for a caller that
        omits it. Each role is a deck or an ``int`` tag; a deck must be one the face's axis admits on ``coord``
        (:func:`~orpheus.geometry.deck.admitted_decks`) and the pairings close
        (:func:`~orpheus.geometry.deck.parse_face_roles`).
        """
        inventory = face_inventory(coord, box)
        names = tuple(face.name for face in inventory)
        if not isinstance(roles, Mapping):
            raise TypeError(
                f"{where} is a mapping from face to role over the faces "
                f"{names}, got {type(roles).__name__}"
            )
        named = tuple(key for key in roles if not isinstance(key, Face))
        if named:
            raise TypeError(f"{where}: a role is keyed by a Face, got {named!r}; read a face name with Face.parse")
        keyed = dict(roles)
        given = tuple(keyed)
        if set(given) != set(inventory):
            raise ValueError(
                f"{where}: this {coord.name.lower()} mesh has the boundary faces "
                f"{names}, one role each; got the faces {tuple(face.name for face in given)}"
                + why_faces_differ(coord, box, given)
            )
        parsed = parse_face_roles({face: keyed[face] for face in inventory}, coord, where)
        return cls(tuple(parsed.items()))

    @property
    def tags(self) -> frozenset[int]:
        """The tags its faces carry (the decks excluded)."""
        return tags_of(self.values())


__all__ = ["FaceRoles"]
