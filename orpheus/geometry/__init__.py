"""The geometry layer: shapes, coordinate systems and face roles, with no discretisation.

* :class:`~orpheus.geometry.domain.Domain`: a box in an orbit space, its region partition, one material id per region and
  one role per face off the walls of the orbit space, a pure shape and boundary description with no cell counts.
  Reference solvers consume it directly. A role is a deck or an ``int`` tag; the domain names no response.
* :class:`CoordSystem`, the input word of :func:`~orpheus.geometry.spatial_group.group_of`, and the
  :class:`AngularChart` each orbit space declares for a direction.
* :mod:`~orpheus.geometry.transformation`: rigid motions and permutations.
* :mod:`~orpheus.geometry.symmetry`: the closed subgroups of :math:`O(3)`,
  realized; :mod:`~orpheus.geometry.roots_of_unity`, the exact realization of
  :math:`C_n` they generate.
* :mod:`~orpheus.geometry.manifold`: the point sets the groups act on (the
  :class:`~orpheus.geometry.manifold.Manifold` closed sum, its G-spaces and
  orbit spaces), which numerics' measures are supported on.
* :mod:`~orpheus.geometry.deck`: the decks (how a domain continues across a face), a closed sum of
  :class:`MirrorDeck` and :class:`TranslationDeck`; :mod:`~orpheus.geometry.colouring`: the stabiliser of a
  layered geometry's fundamental domain.
* :mod:`~orpheus.geometry.face`: the typed :class:`~orpheus.geometry.face.Face`, an axis index and an
  outward sign, whose :meth:`~orpheus.geometry.face.Face.parse` is the one door from a face name to a face
  (the axis letters themselves live in :mod:`~orpheus.geometry.coord`).

The last three moved down from :mod:`orpheus.numerics` at layer DAG WP-B
(2026-10-22): numerics imports the points and the group action, never the
reverse.

The mesh is an overlay on the geometry and lives in its own package,
:mod:`orpheus.mesh`, which imports this one and never the reverse:
a :class:`~orpheus.mesh.mesher.Mesher` discretises a
:class:`~orpheus.geometry.domain.Domain`.
"""

from .extent import GeometryExtent
from .colouring import ColouringSymmetry, FaceIsometry, Symmetries, UncomputedSymmetries, colouring_symmetry
from .deck import (
    DeckError,
    DeckTransformation,
    FacePairing,
    FaceRole,
    IsometryClass,
    MirrorDeck,
    TranslationDeck,
    admitted_decks,
    check_pairings_close,
    pairing_of,
    parse_face_role,
)
from .coord import AngularChart, CoordSystem, MeasureCoordinate
from .domain import Domain
from .transformation import (
    NotAFinitePointGroupError,
    Permutation,
    RigidMotion,
    close_group,
    mirror_motion,
)

__all__ = [
    "GeometryExtent",
    "AngularChart",
    "ColouringSymmetry",
    "CoordSystem",
    "DeckError",
    "DeckTransformation",
    "Domain",
    "FaceIsometry",
    "FacePairing",
    "FaceRole",
    "IsometryClass",
    "MirrorDeck",
    "Symmetries",
    "TranslationDeck",
    "UncomputedSymmetries",
    "MeasureCoordinate",
    "NotAFinitePointGroupError",
    "Permutation",
    "RigidMotion",
    "admitted_decks",
    "check_pairings_close",
    "close_group",
    "colouring_symmetry",
    "mirror_motion",
    "pairing_of",
    "parse_face_role",
]
