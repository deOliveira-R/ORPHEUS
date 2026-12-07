r"""G07e: the text of ``name`` of a space and of its dual is a literal that unit N07 does not move (N07 spec 7.8, ON07-6).

This file holds a WELD, not a property of ``name``: ``numerics/kernel_projection_gauge.py`` turns the display string ``name`` of a space into an axis label that
enters identity, and ``DirectSumSpace`` feeds the names of its summands to a content digest. Until the follow-up that derives that label from
``content_digest(space.identity_key())`` lands, the characters of ``name`` are part of the identity of the spaces built from it, so a unit that rewrites how a space
computes ``name`` (N07 moves the field to a property of each arm) must leave every character as it was.

The fixture: ``a = TensorSpace.declared("a", (2,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))``, ``b`` the same with label ``"b"`` and shape ``(3,)``,
the sum ``DirectSumSpace.of_pairs((("x", a), ("y", b)))`` and the nested sum ``DirectSumSpace.of_pairs((("p", sum), ("q", a)))``. The eight strings are the name of
each of the four spaces and of its dual; each ends in a 16-hex-digit prefix of a content digest of the identity key, with no float formatting, so they are the
same on any host (a stored literal that is not a stored byte record).

GREEN at the base tip by its nature: the unit must not move what it reads, and the strings are the base tip's (the names were read on this tree before the
literals were written). Its first red is its mutation: the join glyph of a derived tensor name, or ``name_digest``, rebound in process in every module that binds
it (the control below counts the rebinds and reads the mutant's names against the honest ones before it credits the pin).
"""

from __future__ import annotations

import sys

import pytest

pytestmark = pytest.mark.foundation

PINNED = {
    "tensor": ("a(2,)#d9ab0270753a8d97", "a(2,)#5f1c61a134c6b79d"),
    "product": ("a(2,)*b(3,)#1cbfa38dd1fd6ec7", "a(2,)*b(3,)#690a2f24ea2f8339"),
    "sum": ("dsum(x ⊕ y)#53e329df8e3a424d", "dsum(x ⊕ y)#e76805fcd955abf8"),
    "nested": ("dsum(p ⊕ q)#6d273254abe571fa", "dsum(p ⊕ q)#3260fd2c31bad0d3"),
}


def _require(cond: object, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def names_read() -> dict[str, tuple[str, str]]:
    r"""``{fixture: (name, name of its dual)}`` of the four spaces of the docstring, built fresh."""
    from orpheus.numerics.direct_sum import DirectSumSpace
    from orpheus.numerics.factor import Kind, Variance
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.space import TensorSpace

    variance = Variance(Kind.FUNCTION, VarianceChart.DENSITY)
    a = TensorSpace.declared("a", (2,), variance)
    b = TensorSpace.declared("b", (3,), variance)
    total = DirectSumSpace.of_pairs((("x", a), ("y", b)))
    nested = DirectSumSpace.of_pairs((("p", total), ("q", a)))
    spaces = {"tensor": a, "product": a * b, "sum": total, "nested": nested}
    return {key: (space.name, space.dual().name) for key, space in spaces.items()}


@pytest.mark.rests_on("tests/gates/numerics/w1/test_space_names_are_unchanged.py::test_a_rebound_name_digest_moves_the_names")
def test_the_names_of_the_four_spaces_and_their_duals_are_the_pinned_text() -> None:
    read = names_read()
    moved = {key: (read[key], PINNED[key]) for key in PINNED if read[key] != PINNED[key]}
    _require(not moved, f"{len(moved)} of {len(PINNED)} fixtures read a name that is not the pinned text (read, pinned): {moved}")


def test_a_rebound_name_digest_moves_the_names() -> None:
    r"""The mutation of the pin, run in process: every binding of ``name_digest`` in ``sys.modules`` is replaced, the names are read again and must differ from the honest ones."""
    from orpheus.values import content

    honest = names_read()
    original = content.name_digest
    patched = 0
    rebound: list[tuple[object, str]] = []
    try:
        for module in list(sys.modules.values()):
            if module is not None and getattr(module, "name_digest", None) is original:
                setattr(module, "name_digest", lambda value: "0" * 16)
                rebound.append((module, "name_digest"))
                patched += 1
        _require(patched >= 2, f"INSTRUMENT DEAD: name_digest is bound in {patched} modules, the defining module and one consumer at least expected")
        mutant = names_read()
    finally:
        for module, attribute in rebound:
            setattr(module, attribute, original)
    _require(mutant != honest, f"the mutation did not bite: {patched} bindings rebound and the names read the same")
    _require(mutant != PINNED, "the mutant names equal the pinned text")
    _require(names_read() == honest, "the rebinding was not restored")
