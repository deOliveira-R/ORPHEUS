r"""The boundary-face naming of an axis-aligned domain: the axis letters and the face bijection.

A boundary face of an axis-aligned domain is completely described by its
OUTWARD NORMAL, and for an axis-aligned face that normal is sparse,
:math:`\hat n_f = \mathrm{sign}\cdot\hat e_{\rm axis}`. This module holds the
two encodings of that object and the bijection between them: the pair
``(axis index, outward sign)`` and the face NAME ``"{axis}{min|max}"``.

It is geometry (layer DAG WP-B, 2026-10-22, ruling 1 of
``.claude/plans/layer_dag.md``): a face, its normal and the name of a
coordinate axis are statements about the domain, and need no measure. Until
2026-10-22 these names lived in ``orpheus/numerics/coproduct_layout.py`` beside the
flat-buffer descriptor and the streaming-normal measure, which stay in numerics
(:mod:`orpheus.numerics.coproduct_layout`). That measure half is generic in its face
key and does not import these names: it never reads them.

:data:`~orpheus.geometry.coord.AXIS_NAMES` is the ONE spelling of :math:`\mathbb{R}^3`'s axis letters
in the tree; this module re-exports it with its inverse ``AXIS_INDEX``, and the
point groups (:mod:`orpheus.geometry.symmetry`) read it to name the axis of
:math:`SO(2)_a` and :math:`O(2)_a` and the normal of :math:`\sigma_a`. The
functions here delegate to :class:`~orpheus.geometry.face.Face`, the typed face,
and ``FACE_NAMES`` is derived there.

This module is transitional: it is deleted at U11 of ``.claude/plans/ontology_w6_spec.md`` section 6.9, and its
importers then read the letters from :mod:`orpheus.geometry.coord` and the face from :mod:`orpheus.geometry.face`.

This module imports :mod:`orpheus.geometry.coord` (the letters and the 1-D face
inventory of :func:`face_inventory`) and :mod:`orpheus.geometry.face`.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Literal

from orpheus.geometry.coord import AXIS_INDEX, AXIS_NAMES, CoordSystem
from orpheus.geometry.face import FACE_NAMES, Face

if TYPE_CHECKING:
    import numpy as np
    from numpy.typing import NDArray

__all__ = [
    "AXIS_INDEX",
    "AXIS_NAMES",
    "FACE_NAMES",
    "face_inventory",
    "face_name",
    "face_normal",
    "face_opposite",
    "why_faces_differ",
]


# ─────────────────────────────────────────────────────────────────────
# The face-name bijection
# ─────────────────────────────────────────────────────────────────────
#
# A boundary face of an axis-aligned mesh is completely described by its
# OUTWARD NORMAL, and for an axis-aligned face that normal is sparse:
# ``n_f = sign · ê_axis``. So ``(axis, outward_sign)`` and the face NAME
# ``"{axis}{min|max}"`` are two encodings of one object, and the map between
# them is a bijection. The object is :class:`~orpheus.geometry.face.Face`; the
# three functions below are the string-keyed spelling of its verbs, and the
# letters they render through are :data:`~orpheus.geometry.coord.AXIS_NAMES`.


def face_name(axis: int, outward_sign: Literal[-1, 1]) -> str:
    r"""Render ``(axis index, outward-normal sign)`` as the canonical face name.

    The forward direction of the face-name bijection: ``(0, -1) -> "xmin"``.
    Inverse of :func:`face_normal`.

    Parameters
    ----------
    axis : int
        Position of the axis in :data:`AXIS_NAMES`.
    outward_sign : int
        ``+1`` for the axis's ``max`` face, ``-1`` for its ``min`` face.

    Raises
    ------
    TypeError
        If ``axis`` or ``outward_sign`` is not an integer (a numpy integer is one; a ``bool``, a float and a string
        are not).
    ValueError
        If ``axis`` is outside the named-axis inventory, or ``outward_sign``
        is not ``±1``. Both are fail-loud rather than clamped: a caller that
        does not know its own face's orientation cannot be handed a guess.

    Examples
    --------
    >>> face_name(0, -1), face_name(1, +1)
    ('xmin', 'ymax')
    """
    return Face(axis, outward_sign).name


def face_normal(face: str) -> tuple[int, int]:
    r"""Parse a canonical face name into ``(axis index, outward-normal sign)``.

    The reverse direction of the face-name bijection: ``"xmin" -> (0, -1)``.
    Inverse of :func:`face_name`. The returned pair IS the face's outward
    normal :math:`\hat n_f = \mathrm{sign}\cdot\hat e_{\rm axis}`, stored
    sparsely — which is why :attr:`~orpheus.numerics.trace.FaceSpec.axis_index`
    and :attr:`~orpheus.numerics.trace.FaceSpec.sign` read it from the face NAME
    alone.

    Raises
    ------
    ValueError
        If ``face`` is not a canonical face name.

    Examples
    --------
    >>> face_normal("xmin"), face_normal("ymax")
    ((0, -1), (1, 1))
    """
    parsed = Face.parse(face)
    return parsed.axis, parsed.sign


def face_opposite(face: str) -> str:
    r"""The face across the domain: same axis, opposite outward normal.

    ``"xmin" -> "xmax"``. An involution, and the only thing a *translation*
    deck transformation needs to know about where it was installed — which is
    why :class:`~orpheus.geometry.deck.TranslationDeck` carries the motion
    rather than a partner face (the partner is configuration, the motion is
    intrinsic).

    The two faces' outward normals are opposite (:math:`\hat n_f =
    -\hat n_{f'}`), so a direction OUTGOING at one is INCOMING at the other —
    the reason a periodic pair's crossing comes for free, with
    :math:`|\Omega\cdot\hat n|` preserved.

    .. note::

       This is the *geometric* opposite, not a gluing map. A non-opposite
       identification — a hex partner, a rotational quotient — is a different
       object and needs an explicit partner map (issue **#178**).

    Examples
    --------
    >>> face_opposite("xmin"), face_opposite(face_opposite("xmin"))
    ('xmax', 'xmin')
    """
    return Face.parse(face).opposite.name


def face_inventory(
    coord: CoordSystem, first_axis_edges: Sequence[float] | NDArray[np.floating], dimension: int,
) -> tuple[str, ...]:
    """The names of a domain's boundary faces, axis by axis, inner face first.

    Along the first axis the faces are the
    :meth:`~orpheus.geometry.coord.CoordSystem.boundary_points` of its end
    points (both ends on a slab and on a hollow cylinder or sphere, only the
    outer surface on a solid one, whose centre is an interior point); along
    every further axis both ends. The ONE inventory rule: the geometry's
    face roles and the mesh's both read it.
    """
    along_first = coord.boundary_points(float(first_axis_edges[0]), float(first_axis_edges[-1]))
    signs = (-1, +1) if len(along_first) == 2 else (+1,)
    return tuple(
        face_name(axis, sign)
        for axis in range(dimension)
        for sign in (signs if axis == 0 else (-1, +1))
    )


def why_faces_differ(coord: CoordSystem, inventory: tuple[str, ...], given: tuple[str, ...]) -> str:
    """The reason a declaration's faces differ from the inventory, when there is one (else ``""``).

    The ONE wording of the two curvilinear count mismatches: the geometry and the mesh both read it.
    """
    if coord is CoordSystem.CARTESIAN:
        return ""
    if "xmin" in given and "xmin" not in inventory:
        return (
            f" (the centre r = 0 of a solid {coord.name.lower()} body is an "
            f"interior point and carries no role)"
        )
    if "xmin" in inventory and "xmin" not in given:
        return (
            f" (a hollow {coord.name.lower()} body has an inner surface, "
            f"which needs its own role)"
        )
    return ""
