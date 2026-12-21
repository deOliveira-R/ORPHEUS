r"""The exterior conditions a carrier's faces ask for, selected from a file's ``{tag: condition}`` table: the ONE definition.

Not a test module. A face's role is a deck (a symmetry of the domain: ``MirrorDeck``, ``TranslationDeck``) or an ``int`` tag of the
exterior, and the condition a tag stands for is declared where the method is known. A test file declares one table, ``{tag: condition}``,
for the tags its meshes carry; :func:`conditions_for` selects, for one carrier, the entries of the table its faces carry. It exists because
the exact cover is strict (a condition for a tag no face carries is refused, ``UnusedConditionError``) while a test file builds meshes of
several kinds (deck-only meshes need no condition, tagged ones need theirs). The selection is mechanical and visible: it never fills in a
missing tag (a tag the table lacks is a ``KeyError`` naming the tag), and it never invents a condition for a tag.

The two readers of this module are ``tests/gates/_exterior.py`` (the gates' door, which re-exports it) and the bit-identity harness
``tests/gates/cross_method/w1/_fixtures.py``. The harness used to hold a copy of its own of ``conditions_for`` and of ``declare_sides`` ("frozen by
design": a later edit of a gate was not to move the stored bytes). The copies were one definition spelled twice (the harness ``conditions_for`` was the
gates' with ``tags_of_carrier`` inlined; its ``declare_sides`` was the gates' line for line), so each is one definition here. What protects the stored bytes
of ``cross_method/w1/snapshots`` is G00a (``test_snapshot_harness.py::test_every_snapshot_equal``) going red if a selection ever changed, not the file being
unedited. The roles are read from the domain of the carrier's mesh, so a :class:`~orpheus.mesh.structured.StructuredMesh` is served as it is and, during the
interim, an old mesh class through the one door (``structured_of``).
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

from orpheus.geometry.deck import DeckTransformation
from orpheus.mesh.axis import roles_of_axes
from orpheus.mesh.legacy_adapter import structured_of

__all__ = ["conditions_for", "declare_sides", "tags_of_carrier"]


def _roles_of(carrier: Any) -> Mapping[Any, Any]:
    """The roles of the faces of ``carrier``, read from a domain: a structured mesh's own; a problem's or a carrier's (it holds ``structured``); an old mesh through the
    door (``structured_of``, interim); a tuple of axes by their own roles."""
    if hasattr(carrier, "domain"):
        return carrier.domain.roles
    if hasattr(carrier, "structured"):
        return carrier.structured.domain.roles
    if hasattr(carrier, "face_roles"):
        return structured_of(carrier).domain.roles
    return roles_of_axes(tuple(carrier))


def tags_of_carrier(carrier: Any) -> tuple[int, ...]:
    """The integer tags the faces of ``carrier`` carry, ascending: a structured mesh, a mesh class, a problem or a carrier, or a tuple of axes."""
    roles = _roles_of(carrier)
    return tuple(sorted({int(role) for role in roles.values() if not isinstance(role, DeckTransformation)}))


def conditions_for(carrier: Any, table: Mapping[int, Any]) -> dict[int, Any]:
    """The entries of ``table`` for the tags ``carrier``'s faces carry (empty for a deck-only carrier).

    Raises
    ------
    KeyError
        A tag the carrier carries has no entry in ``table`` (the table is the file's declaration of what its tags mean; a missing
        tag is a file that built a face this table does not describe, never a tag to be filled in).
    """
    tags = tags_of_carrier(carrier)
    missing = [tag for tag in tags if tag not in table]
    if missing:
        raise KeyError(f"the table declares {sorted(table)} but the carrier's faces carry the tags {list(tags)}: no condition for {missing}")
    return {tag: table[tag] for tag in tags}


def declare_sides(*sides: Any) -> tuple[tuple[Any, ...], dict[int, Any]]:
    """The roles and the ``{tag: condition}`` of faces declared by VALUE, in face order (rule R1, a slab's ``left, right``).

    A side is a deck (``MirrorDeck()``, ``TranslationDeck()``: it is its own role and needs no condition) or a condition (a tag is
    minted for it). Sides holding EQUAL conditions share one tag, numbered ``0, 1, ...`` in face order, exactly as the codemod
    numbers them. Returns ``(roles, conditions)``; a deck-only declaration has ``conditions == {}``.
    """
    roles: list[Any] = []
    conditions: dict[int, Any] = {}
    for side in sides:
        if isinstance(side, DeckTransformation):
            roles.append(side)
            continue
        tag = next((t for t, held in conditions.items() if held == side), None)
        if tag is None:
            tag = len(conditions)
            conditions[tag] = side
        roles.append(tag)
    return tuple(roles), conditions
