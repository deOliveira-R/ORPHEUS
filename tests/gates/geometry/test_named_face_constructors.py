r"""The geometry constructors that name each boundary point's role (P1 step 3a; roles at wave 2, slice S1).

``Domain.slab(breakpoints, mat_ids, *, left, right)``,
``.cylinder(..., *, outer, inner=None)`` and ``.sphere(..., *, outer,
inner=None)`` name the face each role belongs to, where the bare constructor
takes a position-coded tuple; ``.uniform_boundary(coord, breakpoints,
mat_ids, role)`` puts one role on the whole boundary whatever its point count;
``.from_homogeneous(width, boundary)`` is the finite slab a test uses for the
infinite medium (spec S4.1). Ruling 3 of 2026-09-29
(``.claude/plans/reference_cache.md``, "P1 step 3 opened").

Every constructor here is a SPELLING of the bare constructor, never a second
definition of the geometry: each one equals the bare constructor's value field
by field (the population is ``dataclasses.fields(Domain)``, so a
field added later is compared without editing this file), and each refusal is
the bare constructor's own, reached through its one boundary check (the
message is compared as a string, which is the route witness: a second door
would word its own). Every test is ``foundation``; claim kind THEOREM unless
stated.
"""
from __future__ import annotations

from tests._harness.faces import roles_in_face_order
import dataclasses
import math
import re
from collections.abc import Callable
from fractions import Fraction

import pytest

from orpheus.geometry import CoordSystem, Domain, MirrorDeck
from orpheus.geometry.spatial_group import coord_of
from tests._harness.faces import by_face

pytestmark = pytest.mark.foundation

_HERE = "tests/gates/geometry/test_named_face_constructors.py"
_GEOMETRY = "tests/gates/geometry/test_domain_factories.py"
_S2_1 = f"{_GEOMETRY}::TestBreakpointLaws::test_refusal"
_S2_2 = f"{_GEOMETRY}::TestTheBoundaryIsDerived::test_boundary_points"

_SLAB = CoordSystem.CARTESIAN
_CYLINDER = CoordSystem.CYLINDRICAL
_SPHERE = CoordSystem.SPHERICAL
_RADIAL = {"cylinder": _CYLINDER, "sphere": _SPHERE}

#: Two different roles (tags, so the radial bodies take them too), so a constructor that swaps the faces is seen.
_LAW_A = 0
_LAW_B = 1


def _typed_law():
    """A third role, distinct from both (a tag: a deck is refused on a radial face)."""
    return 2


def _bare(coord, breakpoints, mat_ids, face_roles) -> Domain:
    return Domain.interval(coord, breakpoints, mat_ids, by_face(face_roles))


def _assert_same_value(named: Domain, bare: Domain) -> None:
    """Field by field over the TYPE's fields."""
    if type(named) is not Domain:
        raise AssertionError(f"the named constructor built a {type(named).__name__}")
    for f in dataclasses.fields(Domain):
        mine, theirs = getattr(named, f.name), getattr(bare, f.name)
        if mine != theirs:
            raise AssertionError(f"field {f.name}: {mine!r} != {theirs!r}")


def _message(build: Callable[[], object], error: type[Exception]) -> str:
    with pytest.raises(error) as caught:
        build()
    return str(caught.value)


def _assert_disjoint(table) -> None:
    """Each row's fragment is in its own message and in no other row's."""
    messages = {case: _message(build, error) for case, build, error, _ in table}
    for case, _, _, fragment in table:
        for other, message in messages.items():
            other_fragment = next(f for c, _, _, f in table if c == other)
            if other_fragment == fragment:
                continue
            if fragment in message:
                raise AssertionError(
                    f"the fragment of {case!r} ({fragment!r}) is in {other!r}: {message!r}"
                )


# ─────────────────────────────────────────────────────────────────────
# slab
# ─────────────────────────────────────────────────────────────────────


class TestSlab:
    """``slab(breakpoints, mat_ids, *, left, right)``."""

    @pytest.mark.rests_on(_S2_1, _S2_2)
    @pytest.mark.parametrize("breakpoints", [(0.0, 1.0, 3.0), (-1.0, 2.0)], ids=["origin", "negative-origin"])
    def test_equals_the_bare_constructor(self, breakpoints):
        mat_ids = tuple(range(len(breakpoints) - 1))
        law = _typed_law()
        _assert_same_value(
            Domain.slab(breakpoints, mat_ids, left=_LAW_A, right=law),
            _bare(_SLAB, breakpoints, mat_ids, (_LAW_A, law)),
        )
        _assert_same_value(
            Domain.slab(breakpoints, mat_ids, left=_LAW_B, right=_LAW_A),
            _bare(_SLAB, breakpoints, mat_ids, (_LAW_B, _LAW_A)),
        )


_SLAB_REFUSALS = [
    ("no-left", lambda: Domain.slab((0.0, 1.0), (0,), right=_LAW_A),  # type: ignore[arg-type, call-arg]  # a refusal input
     TypeError, "'left'"),
    ("no-right", lambda: Domain.slab((0.0, 1.0), (0,), left=_LAW_A),  # type: ignore[arg-type, call-arg]  # a refusal input
     TypeError, "'right'"),
    ("positional-laws", lambda: Domain.slab((0.0, 1.0), (0,), _LAW_A, _LAW_A),  # type: ignore[arg-type, call-arg]  # a refusal input
     TypeError, "positional argument"),
    ("none-law", lambda: Domain.slab((0.0, 1.0), (0,), left=None, right=_LAW_A),  # type: ignore[arg-type, call-arg]  # a refusal input
     TypeError, "a face role is a MirrorDeck, a TranslationDeck or an int tag, got None"),
    ("breakpoints", lambda: Domain.slab((0.0, 0.0), (0,), left=_LAW_A, right=_LAW_A),
     ValueError, "strictly increasing"),
]


def test_negative_zero_is_one_position():
    """qa F4: ``-0.0`` is canonicalised to ``+0.0`` by the shared parser, so
    a slab from ``-0.0`` is the slab from ``0.0``, bit for bit."""
    g = Domain.slab((-0.0, 1.0), (0,), left=_LAW_A, right=_LAW_A)
    assert math.copysign(1.0, g.one_axis_factor().breakpoints[0]) == 1.0
    assert g == Domain.slab((0.0, 1.0), (0,), left=_LAW_A, right=_LAW_A)


class TestSlabRefusals:
    @pytest.mark.parametrize(
        "build, error, fragment", [pytest.param(b, e, f, id=c) for c, b, e, f in _SLAB_REFUSALS],
    )
    def test_refusal(self, build, error, fragment):
        with pytest.raises(error, match=re.escape(fragment)):
            build()

    @pytest.mark.rests_on(f"{_HERE}::TestSlabRefusals::test_refusal")
    def test_refusal_fragments_are_disjoint(self):
        _assert_disjoint(_SLAB_REFUSALS)

    def test_the_refusals_are_the_bare_constructors(self):
        """The route witness: the same defect, spelled through the bare
        constructor, gives the same message character for character."""
        assert _message(
            lambda: Domain.slab((0.0, 1.0), (0,), left=None, right=_LAW_A),  # type: ignore[arg-type]  # a refusal input
            TypeError,
        ) == _message(lambda: _bare(_SLAB, (0.0, 1.0), (0,), (None, _LAW_A)), TypeError)
        assert _message(
            lambda: Domain.slab((0.0, 0.0), (0,), left=_LAW_A, right=_LAW_A), ValueError,
        ) == _message(lambda: _bare(_SLAB, (0.0, 0.0), (0,), (_LAW_A, _LAW_A)), ValueError)


# ─────────────────────────────────────────────────────────────────────
# cylinder, sphere
# ─────────────────────────────────────────────────────────────────────


class TestRadial:
    """``cylinder`` and ``sphere``: ``outer`` always, ``inner`` exactly when hollow."""

    @pytest.mark.rests_on(_S2_1, _S2_2)
    @pytest.mark.parametrize("name", _RADIAL)
    def test_a_solid_body_equals_the_bare_constructor(self, name):
        law = _typed_law()
        build = getattr(Domain, name)
        _assert_same_value(
            build((0.0, 0.5, 2.0), (0, 1), outer=law),
            _bare(_RADIAL[name], (0.0, 0.5, 2.0), (0, 1), (law,)),
        )

    @pytest.mark.rests_on(_S2_1, _S2_2)
    @pytest.mark.parametrize("name", _RADIAL)
    def test_a_hollow_body_equals_the_bare_constructor(self, name):
        """The inner role goes first (the bare order), whichever keyword is
        written first."""
        build = getattr(Domain, name)
        _assert_same_value(
            build((0.5, 2.0), (0,), outer=_LAW_A, inner=_LAW_B),
            _bare(_RADIAL[name], (0.5, 2.0), (0,), (_LAW_B, _LAW_A)),
        )
        _assert_same_value(
            build((0.5, 2.0), (0,), inner=_LAW_A, outer=_LAW_B),
            _bare(_RADIAL[name], (0.5, 2.0), (0,), (_LAW_A, _LAW_B)),
        )

    @pytest.mark.parametrize("name", _RADIAL)
    def test_an_absent_inner_is_never_a_stored_none(self, name):
        g = getattr(Domain, name)((0.0, 2.0), (0,), outer=_LAW_A)
        assert roles_in_face_order(g) == (_LAW_A,)
        assert None not in roles_in_face_order(g)


def _radial_refusals(name: str):
    build = getattr(Domain, name)
    return [
        ("no-outer", lambda: build((0.0, 2.0), (0,)), TypeError, "'outer'"),
        ("positional-law", lambda: build((0.0, 2.0), (0,), _LAW_A), TypeError, "positional argument"),
        ("inner-on-a-solid-body", lambda: build((0.0, 2.0), (0,), outer=_LAW_A, inner=_LAW_B),
         ValueError, "the centre r = 0"),
        ("hollow-without-inner", lambda: build((0.5, 2.0), (0,), outer=_LAW_A),
         ValueError, "inner surface of a hollow body does, and needs its own role"),
        ("none-outer", lambda: build((0.0, 2.0), (0,), outer=None), TypeError, "a face role is a MirrorDeck, a TranslationDeck or an int tag, got None"),
        ("negative-radius", lambda: build((-0.5, 2.0), (0,), outer=_LAW_A),
         ValueError, "leaves the closed chamber"),
    ]


class TestRadialRefusals:
    @pytest.mark.parametrize("name", _RADIAL)
    @pytest.mark.parametrize(
        "case", [c for c, *_ in _radial_refusals("sphere")],
    )
    def test_refusal(self, name, case):
        _, build, error, fragment = next(r for r in _radial_refusals(name) if r[0] == case)
        with pytest.raises(error, match=re.escape(fragment)):
            build()

    @pytest.mark.rests_on(f"{_HERE}::TestRadialRefusals::test_refusal")
    @pytest.mark.parametrize("name", _RADIAL)
    def test_refusal_fragments_are_disjoint(self, name):
        _assert_disjoint(_radial_refusals(name))

    @pytest.mark.parametrize("name", _RADIAL)
    def test_an_explicit_none_inner_is_the_absent_keyword(self, name):
        """``inner=None`` is the absent keyword: on a hollow body it is
        refused exactly as an omitted ``inner`` is, and on a solid body it
        builds the one-law geometry."""
        build = getattr(Domain, name)
        assert _message(lambda: build((0.5, 2.0), (0,), outer=_LAW_A, inner=None), ValueError) == (
            _message(lambda: build((0.5, 2.0), (0,), outer=_LAW_A), ValueError)
        )
        assert roles_in_face_order(build((0.0, 2.0), (0,), outer=_LAW_A, inner=None)) == (_LAW_A,)

    @pytest.mark.parametrize("name", _RADIAL)
    def test_the_refusals_are_the_bare_constructors(self, name):
        """The route witness: one boundary check, one message."""
        build, coord = getattr(Domain, name), _RADIAL[name]
        assert _message(lambda: build((0.0, 2.0), (0,), outer=_LAW_A, inner=_LAW_B), ValueError) == (
            _message(lambda: _bare(coord, (0.0, 2.0), (0,), (_LAW_B, _LAW_A)), ValueError)
        )
        assert _message(lambda: build((0.5, 2.0), (0,), outer=_LAW_A), ValueError) == (
            _message(lambda: _bare(coord, (0.5, 2.0), (0,), (_LAW_A,)), ValueError)
        )


# ─────────────────────────────────────────────────────────────────────
# uniform_boundary
# ─────────────────────────────────────────────────────────────────────

#: (coord, breakpoints, the number of boundary points, S2.2's table).
_UNIFORM_TABLE = [
    (_SLAB, (0.0, 1.0, 2.0), 2),
    (_SLAB, (-1.0, 2.0), 2),
    (_CYLINDER, (0.0, 1.0, 2.0), 1),
    (_CYLINDER, (0.5, 2.0), 2),
    (_SPHERE, (0.0, 1.0, 2.0), 1),
    (_SPHERE, (0.5, 2.0), 2),
]


class TestUniformBoundary:
    """``uniform_boundary(coord, breakpoints, mat_ids, role)``: ``role`` at
    every boundary point, two on a slab or a hollow body, one on a solid
    cylinder or sphere."""

    @pytest.mark.rests_on(_S2_1, _S2_2)
    @pytest.mark.parametrize(
        "coord, breakpoints, n_points", _UNIFORM_TABLE,
        ids=[f"{c.name.lower()}-r0={b[0]}" for c, b, _ in _UNIFORM_TABLE],
    )
    def test_equals_the_bare_constructor(self, coord, breakpoints, n_points):
        law = _typed_law()
        mat_ids = tuple(range(len(breakpoints) - 1))
        _assert_same_value(
            Domain.uniform_boundary(coord, breakpoints, mat_ids, law),
            _bare(coord, breakpoints, mat_ids, (law,) * n_points),
        )

    @pytest.mark.rests_on(f"{_HERE}::TestUniformBoundary::test_equals_the_bare_constructor")
    @pytest.mark.parametrize("coord", (_CYLINDER, _SPHERE), ids=lambda c: c.name.lower())
    @pytest.mark.parametrize(
        "r_0", [Fraction(1, 10**400), -0.0], ids=["fraction-below-the-smallest-float", "negative-zero"],
    )
    def test_hollowness_is_the_geometry_s_decision(self, coord, r_0):
        """The route witness for ONE definition of hollowness: an ``r_0``
        whose raw value is not ``0.0`` but whose parsed float is (a
        ``Fraction`` below the smallest subnormal), or the reverse spelling
        (``-0.0``), gives the solid geometry the bare constructor parses. A
        second hollowness test on the RAW input refused the Fraction row
        ([M] 2026-09-29, before the fix)."""
        g = Domain.uniform_boundary(coord, (r_0, 1.0), (0,), _LAW_A)
        assert not (g.one_axis_factor().breakpoints[0] > 0.0 and coord_of(g.quotient.by) is not CoordSystem.CARTESIAN)
        assert roles_in_face_order(g) == (_LAW_A,)
        assert math.copysign(1.0, g.one_axis_factor().breakpoints[0]) == 1.0

    @pytest.mark.parametrize("breakpoints", [(-1.0, 1.0), (0.0, 1.0)], ids=["negative-origin", "origin"])
    def test_a_string_coordinate_gets_the_retirement_refusal(self, breakpoints):
        """The coordinate is parsed FIRST, so a retired string tag is refused whatever the breakpoints. The refusal is the
        door's own (``group_of reads a CoordSystem, got str``): the retirement message that named the kind tags ``('SLB', 'CYL', 'SPH')``
        went with ``StructuredGeometry``, and its teaching text is kept in the module docstring of ``tests/gates/_retired/rows_w6_u7b.py``."""
        with pytest.raises(TypeError, match="group_of reads a CoordSystem, got str"):
            Domain.uniform_boundary("SLB", breakpoints, (0,), _LAW_A)  # type: ignore[arg-type]  # a refusal input

    def test_a_none_law_is_refused_by_the_bare_check(self):
        with pytest.raises(TypeError, match="a face role is a MirrorDeck, a TranslationDeck or an int tag, got None"):
            Domain.uniform_boundary(_SPHERE, (0.0, 1.0), (0,), None)  # type: ignore[arg-type]  # a refusal input


# ─────────────────────────────────────────────────────────────────────
# S4.1 — from_homogeneous
# ─────────────────────────────────────────────────────────────────────


class TestFromHomogeneous:
    r"""S4.1: ``from_homogeneous(width, boundary)`` is the slab ``[0, width]``
    of material 0 with ``boundary`` on both faces.

    Mutation witness: pass ``boundary`` to one face only (the other a fixed
    role) → the identity leg reds on the second face.
    """

    @pytest.mark.rests_on(f"{_HERE}::TestSlab::test_equals_the_bare_constructor")
    @pytest.mark.parametrize("width", [2.5, 3, 1e-3], ids=["float", "int", "thin"])
    def test_equals_the_named_slab(self, width):
        law = _typed_law()
        g = Domain.from_homogeneous(width, law)
        _assert_same_value(g, Domain.slab((0.0, width), (0,), left=law, right=law))
        assert g.one_axis_factor().breakpoints == (0.0, float(width))
        assert g.materials == (0,)
        assert coord_of(g.quotient.by) is _SLAB
        assert roles_in_face_order(g)[0] == law and roles_in_face_order(g)[1] == law

    @pytest.mark.parametrize("law", [MirrorDeck(), 0, 7], ids=["mirror", "tag-0", "tag-7"])
    def test_both_faces_carry_the_role(self, law):
        g = Domain.from_homogeneous(1.0, law)
        assert roles_in_face_order(g) == (law, law)


_HOMOGENEOUS_REFUSALS = [
    ("negative-zero", lambda: Domain.from_homogeneous(-0.0, _LAW_B),
     ValueError, "the width is positive and finite"),
    ("zero", lambda: Domain.from_homogeneous(0.0, _LAW_B),
     ValueError, "the width is positive and finite"),
    ("negative", lambda: Domain.from_homogeneous(-1.0, _LAW_B),
     ValueError, "the width is positive and finite"),
    ("inf", lambda: Domain.from_homogeneous(math.inf, _LAW_B),
     ValueError, "the width is positive and finite"),
    ("nan", lambda: Domain.from_homogeneous(math.nan, _LAW_B),
     ValueError, "is NaN, which is not a number"),  # NaN: parse_real's own refusal since #405 P1 step 5
    ("string", lambda: Domain.from_homogeneous("1.0", _LAW_B),  # type: ignore[arg-type, call-arg]  # a refusal input
     TypeError, "must be a real number"),
    ("bool", lambda: Domain.from_homogeneous(True, _LAW_B),
     TypeError, "must be a real number"),
    ("none-law", lambda: Domain.from_homogeneous(1.0, None),  # type: ignore[arg-type, call-arg]  # a refusal input
     TypeError, "a face role is a MirrorDeck, a TranslationDeck or an int tag, got None"),
]


class TestFromHomogeneousRefusals:
    @pytest.mark.parametrize(
        "build, error, fragment",
        [pytest.param(b, e, f, id=c) for c, b, e, f in _HOMOGENEOUS_REFUSALS],
    )
    def test_refusal(self, build, error, fragment):
        with pytest.raises(error, match=re.escape(fragment)):
            build()

    @pytest.mark.rests_on(f"{_HERE}::TestFromHomogeneousRefusals::test_refusal")
    def test_refusal_fragments_are_disjoint(self):
        _assert_disjoint(_HOMOGENEOUS_REFUSALS)
