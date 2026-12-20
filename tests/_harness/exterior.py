r"""The exterior conditions a carrier's faces ask for, selected from a file's ``{tag: condition}`` table: the ONE definition.

Not a test module. A face's role is a deck (a symmetry of the domain: ``MirrorDeck``, ``TranslationDeck``) or an ``int`` tag of the
exterior, and the condition a tag stands for is declared where the method is known. A test file declares one table, ``{tag: condition}``,
for the tags its meshes carry; :func:`conditions_for` selects, for one carrier, the entries of the table its faces carry. It exists because
the exact cover is strict (a condition for a tag no face carries is refused, ``UnusedConditionError``) while a test file builds meshes of
several kinds (deck-only meshes need no condition, tagged ones need theirs). The selection is mechanical and visible: it never fills in a
missing tag (a tag the table lacks is a ``KeyError`` naming the tag), and it never invents a condition for a tag.

The two readers of this module are ``tests/gates/_exterior.py`` (the gates' door, which re-exports it) and the bit-identity harness
``tests/gates/cross_method/w1/_fixtures.py``. The harness used to hold a copy of its own ("frozen by design": a later edit of a gate was not to
move the stored bytes). The two copies were one definition spelled twice (the harness one is the gates' with ``tags_of_carrier`` inlined), so
they are one definition here. What now protects the stored bytes of ``cross_method/w1/snapshots`` is G00a
(``test_snapshot_harness.py::test_every_snapshot_equal``) going red if the selection ever changed, not the file being unedited: this file is
edited by the mesh unit that retires the old classes (it reads ``face_roles`` of the carrier today).
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

from orpheus.geometry.deck import DeckTransformation
from orpheus.mesh.axis import roles_of_axes

__all__ = ["conditions_for", "tags_of_carrier"]


def tags_of_carrier(carrier: Any) -> tuple[int, ...]:
    """The integer tags the faces of ``carrier`` carry, ascending: a mesh or problem (``face_roles``) or a tuple of axes."""
    roles = carrier.face_roles if hasattr(carrier, "face_roles") else roles_of_axes(tuple(carrier))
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
