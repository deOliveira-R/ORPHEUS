"""The orbit space M/G is one concept whatever M is (W6 U6, the orchestrator's ruling S11 of 2026-12-16).

:class:`~orpheus.geometry.manifold.OrbitSpace` is the head of the concept ``orbit``: it holds the base, the group and the
name, and nothing an orbit space of oriented lines cannot answer. :class:`~orpheus.geometry.manifold.Quotient` (data
derived from a flat section, on a flat base or the unit sphere) and :class:`~orpheus.geometry.manifold.LineQuotient` (data
derived from a bundle over the directions) are its two arms.

- **S11a.** Every ``M.quotient(G)`` answers an ``OrbitSpace``, over every manifold of the closed sum that has a
  ``quotient`` verb, at the trivial group and at the 1-D groups of the three bodies.
- **S11b.** The key is ``(base, by)`` and the name is ``f"{base.name}/{by.name}"``, read from the head on both arms; two
  orbit spaces are equal iff their keys are.
- **S11c.** Nothing the head declares raises on a line quotient (each public member of ``OrbitSpace`` read on every
  admitted line quotient), and the head cannot be instantiated: it is one of its arms.
- **S11d.** ``LineQuotient`` is not a ``Quotient``: it inherits no section, fold, lift or realization (the ruling refuses
  ``LineQuotient(Quotient)``).

First red `[M]` at a4433fbbd plus U6's second pass: ``OrbitSpace`` does not exist (collection error), and a
``LineQuotient`` is not an instance of any orbit-space head.
"""
from __future__ import annotations

import inspect

import pytest

from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.manifold import (
    ORIENTED_LINES,
    SPHERE,
    GSpace,
    LineQuotient,
    Manifold,
    OrbitSpace,
    Quotient,
    RealSpace,
)
from orpheus.geometry.spatial_group import group_of
from orpheus.geometry.symmetry import Realization

pytestmark = pytest.mark.foundation

_HERE = "tests/gates/geometry/test_orbit_space.py::"
_BODIES = (CoordSystem.CARTESIAN, CoordSystem.CYLINDRICAL, CoordSystem.SPHERICAL)


def _orbit_spaces() -> list[OrbitSpace]:
    spaces: list[OrbitSpace] = [RealSpace(3).quotient(Realization.trivial()), SPHERE.quotient(Realization.trivial())]
    for coord in _BODIES:
        g = group_of(coord, 1)
        spaces += [RealSpace(3).quotient(g), SPHERE.quotient(g.linear_part()), ORIENTED_LINES.quotient(g)]
    return spaces


def _head_members() -> list[str]:
    """The public members the head declares (its own ``__dict__``, not an arm's)."""
    return sorted(n for n in vars(OrbitSpace) if not n.startswith("_"))


def test_s11a_every_quotient_verb_answers_an_orbit_space() -> None:
    """Every manifold class with a ``quotient`` verb (the G-spaces and the oriented lines) answers an ``OrbitSpace``; the
    population is read from the closed sum, and the control is that it holds both arms' bases."""
    with_verb = {c for c in _walk(Manifold) if "quotient" in vars(c)}
    assert {GSpace, type(ORIENTED_LINES)} <= with_verb, with_verb
    spaces = _orbit_spaces()
    assert {type(q) for q in spaces} == {Quotient, LineQuotient}
    assert all(isinstance(q, OrbitSpace) for q in spaces), [type(q).__name__ for q in spaces if not isinstance(q, OrbitSpace)]


def _walk(cls: type) -> set[type]:
    out = set()
    for sub in cls.__subclasses__():
        out |= {sub} | _walk(sub)
    return out


@pytest.mark.rests_on(_HERE + "test_s11a_every_quotient_verb_answers_an_orbit_space")
def test_s11b_the_key_and_the_name_are_read_from_the_head() -> None:
    """On both arms: ``key == (base, by)``, ``name == base.name + "/" + by.name``, and equality is equality of keys. The
    head's own ``name`` is the one read (neither arm overrides it)."""
    assert "name" not in vars(Quotient) and "name" not in vars(LineQuotient)
    assert "key" not in vars(Quotient) and "key" not in vars(LineQuotient)
    for q in _orbit_spaces():
        assert q.key == (q.base, q.by), q.name
        assert q.name == f"{q.base.name}/{q.by.name}"
    g = group_of(CoordSystem.SPHERICAL, 1)
    assert ORIENTED_LINES.quotient(g) == LineQuotient(g) and ORIENTED_LINES.quotient(g).base is ORIENTED_LINES
    assert ORIENTED_LINES.quotient(g).key != RealSpace(3).quotient(g).key


@pytest.mark.rests_on(_HERE + "test_s11a_every_quotient_verb_answers_an_orbit_space")
def test_s11c_nothing_on_the_head_raises_on_a_line_quotient() -> None:
    """Each public member of the head is read on every admitted line quotient of the three bodies; the head itself is
    abstract. Control: the member list holds the key and the name."""
    members = _head_members()
    assert {"key", "name"} <= set(members), members
    for coord in _BODIES:
        q = ORIENTED_LINES.quotient(group_of(coord, 1))
        for m in members + ["base", "by"]:
            getattr(q, m)
    assert inspect.isabstract(OrbitSpace)
    with pytest.raises(TypeError):
        OrbitSpace()  # type: ignore[abstract]


def test_s11d_a_line_quotient_is_not_a_quotient() -> None:
    """The ruling refuses ``LineQuotient(Quotient)``: none of a quotient's section, fold, lift or realization exists on
    lines, so none is reachable on a line quotient."""
    q = ORIENTED_LINES.quotient(group_of(CoordSystem.CYLINDRICAL, 1))
    assert not isinstance(q, Quotient)
    for verb in ("section", "section_lift", "orbit_coordinates", "realization", "isotropy", "orbit_volume"):
        assert not hasattr(q, verb), verb
