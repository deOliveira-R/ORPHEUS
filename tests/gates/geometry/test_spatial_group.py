"""Gates of the group with translations: ``Realization`` made dimension-generic, polar admission, ``Section`` and the parse edge.

A group here is a closed subgroup of the rigid motions of d-space, d at most 3: a continuous part (twists), a lattice of
translations and a finite part. It acts polarly when a flat section meets every orbit orthogonally; the admission is decided
exactly on the canonical form, and the oracle of that decision lives in this file (the Frobenius residual of the orbit-normal
distribution), never in production.

The ladder, by the gate ids of the unit's specification, each rung resting on the ones below it:

* G2a: membership of 26 motions in four groups, against ``CHART_CONTAINS`` (a RECORD of the retiring chart, captured by
  ``_tables/capture_u2.py``, deleted at W6 U6, in the git history) and the hand predicate of the fourth column. The foundation: every other rung reads membership.
* G2f: closure on E(2), the invariant that keeps a shift consistent with its linear part.
* G2b: polar admission on the twelve rows, against the gate's own Frobenius oracle (a THEOREM-grade independent route).
* G2c: the whole-motion normaliser, against the linear-part-only answer the retiring class gives (which a translation fools).
* G2d: one group has one form: equality, digest and rational encoding of shifts, the refusals of what the door does not admit.
* G2e: the named constructors against ``SUBGROUP_VERBS`` (a RECORD of the retired ``SubgroupOfO3`` on its 27 groups).
* G2g, G2j, G2h, G2i: the section and its chamber, the dimension cap, the parse edge and its inverse.

Every refusal is an unconditional ``raise``, so every gate reads the same under ``python -O`` and without it (class U).
The names the unit mints are imported inside each test, so the file collects on the tree before the unit.
"""
from __future__ import annotations

import itertools
import re

import numpy as np
import pytest

from tests.gates.geometry._tables.chart_contains import CHART_CONTAINS
from tests.gates.geometry._tables.motions_u2 import motions_with_membership
from tests.gates.geometry._tables.subgroup_verbs import SUBGROUP_VERBS

_THIS = "tests/gates/geometry/test_spatial_group.py"


def _id(name: str) -> str:
    return f"{_THIS}::{name}"


_A = _id("test_g2a_membership_of_26_motions_in_the_four_groups")
_B = _id("test_g2b_polar_admission_on_the_twelve_rows")
_F = _id("test_g2f_closure_on_e2_keeps_a_shift_consistent_with_its_linear_part")
_G = _id("test_g2g_the_section_reads_the_ambient_column")

_E3 = np.eye(3)
_Z3 = np.zeros(3)
_POINTS = tuple(np.array(p) for p in ((0.4, 0.3, 0.2), (-0.7, 0.2, 0.5), (0.1, -0.6, 0.3)))


def _skew(a) -> np.ndarray:
    x, y, z = a
    return np.array([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]])


def _no_lattice(d: int = 3):
    from orpheus.geometry.symmetry import CoordinateSubspace, Lattice

    return Lattice(CoordinateSubspace(d, ()), ())


def _twist_rows() -> dict[str, tuple[tuple[np.ndarray, np.ndarray], ...]]:
    """The 12 rows of the admission table as twists (omega axial vector, v), by the specification's labels."""
    e, z = _E3, _Z3
    return {
        "r1": (),
        "r2": ((z, e[2]),),
        "r3": ((z, e[0]), (z, e[1])),
        "r4": ((z, e[0]), (z, e[1]), (z, e[2])),
        "r5": ((e[2], z),),
        "r6": ((e[2], 0.3 * e[2]),),
        "r7": ((e[2], z), (z, e[2])),
        "r8": ((e[2], z), (z, e[0]), (z, e[1])),
        "r9": ((e[2], 0.3 * e[2]), (z, e[0]), (z, e[1])),
        "r10": ((e[2], z), (z, e[0]), (z, e[1]), (z, e[2])),
        "r11": ((e[0], z), (e[1], z), (e[2], z)),
        "r12": ((e[0], z), (e[1], z), (e[2], z), (z, e[0]), (z, e[1]), (z, e[2])),
    }


def _as_matrices(twists) -> tuple[tuple[np.ndarray, np.ndarray], ...]:
    return tuple((_skew(w) if np.ndim(w) == 1 else w, np.asarray(v, dtype=float)) for w, v in twists)


def _build(twists):
    from orpheus.geometry.symmetry import Realization

    return Realization.generated_by((), _as_matrices(twists), _no_lattice())


def _frobenius_residual(twists, x: np.ndarray) -> float:
    """The oracle of polar admission, in this file's own words: the largest |xi^T W eta| over an orthonormal basis of the
    orbit normals N_x = {xi : xi . X(x) = 0 for every Killing field X of the algebra} and over the rotation parts W.

    It reads no production code. The residual is zero exactly where N is integrable (Frobenius), and on a screw it is
    h / sqrt(rho^2 + h^2) at distance rho from the axis.
    """
    mats = _as_matrices(twists)
    if not mats:
        return 0.0
    fields = np.array([W @ x + v for W, v in mats])
    _, s, vt = np.linalg.svd(fields, full_matrices=True)
    rank = int(np.sum(s > 1e-12))
    normals = vt[rank:]
    if len(normals) < 2:
        return 0.0
    return max(abs(xi @ W @ eta) for W, _ in mats for xi, eta in itertools.combinations(normals, 2))


# ---------------------------------------------------------------------------------------------------------------------
# G2a: membership
# ---------------------------------------------------------------------------------------------------------------------


def test_g2a_membership_of_26_motions_in_the_four_groups() -> None:
    """The 26 motions read the membership of ``CHART_CONTAINS`` in the slab, the 1-D cylinder, the sphere and 2-D Cartesian.

    The first three columns are what the retiring ``Chart(c).contains`` answered (a RECORD; ``capture_u2.py``, deleted at W6 U6, in the git history), the fourth the
    hand predicate "linear part the identity or the mirror about z, translation along e_z". The table's literals equal the
    strings written beside the motions, so the record and the law are one reading (26 of 26).
    Reddened by: testing the linear part only (the slab column and the cylinder column redden on +e_x).
    """
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.spatial_group import group_of

    groups = [group_of(CoordSystem.CARTESIAN, 1), group_of(CoordSystem.CYLINDRICAL, 1), group_of(CoordSystem.SPHERICAL, 1), group_of(CoordSystem.CARTESIAN, 2)]
    motions = motions_with_membership()
    assert len(motions) == 26 == len(CHART_CONTAINS)
    wrong = []
    for (name, m, literal), (tname, recorded) in zip(motions, CHART_CONTAINS, strict=True):
        assert name == tname and literal == recorded, (name, literal, recorded)
        got = "".join("T" if g.contains_element(m) else "F" for g in groups)
        if got != recorded:
            wrong.append((name, recorded, got))
    assert not wrong, wrong


# ---------------------------------------------------------------------------------------------------------------------
# G2f: closure
# ---------------------------------------------------------------------------------------------------------------------


def test_g2f_closure_on_e2_keeps_a_shift_consistent_with_its_linear_part() -> None:
    """A glide whose square is a translation outside the group is refused; with that translation as lattice it constructs.

    The mirror sigma: (x, y) -> (x, -y) with shift (0.5, 0) squares to the translation (1, 0). With no lattice the group is not
    closed and ``generated_by`` raises; with the lattice of length 1 along x it constructs. A mirror whose shift lies along its
    normal is the mirror about a displaced line and constructs with no lattice, equal to ``RigidMotion.reflection`` there.
    Reddened by: dropping the closure invariant (the first leg then constructs).
    """
    from orpheus.geometry.symmetry import CoordinateSubspace, Lattice, Realization
    from orpheus.geometry.transformation import RigidMotion

    glide = RigidMotion(np.diag([1.0, -1.0]), (0.5, 0.0))
    with pytest.raises(ValueError):
        Realization.generated_by((glide,), (), _no_lattice(2))
    Realization.generated_by((glide,), (), Lattice(CoordinateSubspace(2, (0,)), (1.0,)))
    shifted = RigidMotion(np.diag([1.0, -1.0]), (0.0, 0.5))
    a = Realization.generated_by((shifted,), (), _no_lattice(2))
    b = Realization.generated_by((RigidMotion.reflection(normal=(0.0, 1.0), offset=0.25),), (), _no_lattice(2))
    assert a == b


# ---------------------------------------------------------------------------------------------------------------------
# G2b: polar admission
# ---------------------------------------------------------------------------------------------------------------------


@pytest.mark.rests_on(_A)
def test_g2b_polar_admission_on_the_twelve_rows() -> None:
    """Eleven of twelve rows construct; the screw r6 raises ``NonPolarAction`` with its axis, pitch, translations and residual.

    The oracle is this file's Frobenius residual at three points: it is zero to 1e-12 on exactly the rows the door admits
    (12 of 12 verdicts agree) and on r6 equals h / sqrt(rho^2 + h^2) to 1e-12 (0.514496, 0.381000, 0.442326). The same screw at
    pitch 0 constructs; r7 written in 40 random bases of its algebra (``default_rng(20261215)``) constructs in 40 of 40 and
    each equals r7 as first written.
    Reddened by: dropping the exception U = a-perp (r9 is refused); never refusing on the pitch (r6 is admitted); the
    per-generator test X . curl X = 0 would refuse r7 in its random bases.
    """
    from orpheus.geometry.symmetry import NonPolarAction, Realization

    rows = _twist_rows()
    admitted: dict[str, bool] = {}
    for key, tw in rows.items():
        try:
            _build(tw)
            admitted[key] = True
        except NonPolarAction:
            admitted[key] = False
    assert [k for k, ok in admitted.items() if not ok] == ["r6"]
    residual = {k: max(_frobenius_residual(tw, p) for p in _POINTS) for k, tw in rows.items()}
    assert all((residual[k] <= 1e-12) == admitted[k] for k in rows), residual

    with pytest.raises(NonPolarAction, match=re.escape("rotation axis 2, pitch 0.3, translation axes ()")) as info:
        _build(rows["r6"])
    assert "h/sqrt(rho^2+h^2)" in str(info.value)
    closed_form = [0.3 / np.hypot(np.hypot(p[0], p[1]), 0.3) for p in _POINTS]
    measured = [_frobenius_residual(rows["r6"], p) for p in _POINTS]
    np.testing.assert_allclose(measured, closed_form, rtol=0, atol=1e-12)
    np.testing.assert_allclose(closed_form, [0.514496, 0.381000, 0.442326], rtol=0, atol=1e-6)
    _build(((_E3[2], _Z3),))

    rng = np.random.default_rng(20261215)
    base = _as_matrices(rows["r7"])
    reference = Realization.generated_by((), base, _no_lattice())
    built = 0
    while built < 40:
        a = rng.standard_normal((2, 2))
        if abs(np.linalg.det(a)) < 1e-3:
            continue
        tw = tuple((a[i, 0] * base[0][0] + a[i, 1] * base[1][0], a[i, 0] * base[0][1] + a[i, 1] * base[1][1]) for i in range(2))
        assert Realization.generated_by((), tw, _no_lattice()) == reference
        built += 1


# ---------------------------------------------------------------------------------------------------------------------
# G2c: the whole-motion normaliser
# ---------------------------------------------------------------------------------------------------------------------


@pytest.mark.rests_on(_A)
def test_g2c_the_normaliser_reads_the_whole_motion() -> None:
    """A translation along a mirror's normal does not normalise it; the linear part of the same motion does.

    The mirror about x against the translation by e_x is ``False`` and by e_z ``True``; O(2) about z and D_inf,h against the
    translation by e_x are ``False``. For m a quarter-ish turn about z (0.7 rad) followed by e_x, ``g.is_normalised_by(m)`` is
    ``False`` while ``g.linear_part().is_normalised_by(m.linear_part)`` is ``True``, and the linear-part group is not normalised
    by a turn about x (``False``). The retiring class answers ``True`` to the translation against 3 of 3 of these groups.
    Reddened by: reading the linear part only (the first and the whole-motion legs redden).
    """
    from orpheus.geometry.symmetry import Realization
    from orpheus.geometry.transformation import RigidMotion

    t = RigidMotion.translation_by
    assert Realization.mirror("x").is_normalised_by(t((1, 0, 0))) is False
    assert Realization.mirror("x").is_normalised_by(t((0, 0, 1))) is True
    m = RigidMotion(RigidMotion.rotation_about_axis(axis=(0, 0, 1), angle=0.7).linear, (1, 0, 0))
    turn_x = RigidMotion.rotation_about_axis(axis=(1, 0, 0), angle=0.7)
    for g in (Realization.o2("z"), Realization.dinfh()):
        assert g.is_normalised_by(t((1, 0, 0))) is False
        assert g.is_normalised_by(m) is False
        assert g.linear_part().is_normalised_by(m.linear_part) is True
        assert g.linear_part().is_normalised_by(turn_x) is False


# ---------------------------------------------------------------------------------------------------------------------
# G2d: one group, one form
# ---------------------------------------------------------------------------------------------------------------------


@pytest.mark.rests_on(_A, _F)
def test_g2d_one_group_one_form() -> None:
    """Two generating sets of one group are equal and have one digest; the shifts encode exactly; the door refuses what it cannot hold.

    (i) mirrors at x = 0 and x = 1.5 with the lattice 3 along x equal the mirror at 0 with that lattice (and without the lattice
    the pair raises). (i') the shifts 0.1 and 1e-7 give different digests and ``content_parts`` holds their denominators
    ``"36028797018963968"`` and ``"9444732965739290427392"`` as strings. (ii) r7 in two bases is one group. (iii) r9 and r8 differ.
    (iv) the named mirror equals the mirror built from its generator. (v) a rotation axis off the origin, an oblique translation
    and a ``NamedPointGroup`` with a shift or with a lattice each raise ``ValueError`` (the last two matching
    ``SCOPE-BOUNDARY[oblique-group]``). (vi) the first representative of O(2), SO(2) and D_inf,h about z is the identity.
    (vii) the six orders of the three coordinate mirrors and three orders of C_4v's generators are one group each, and the
    mirror at x = -0.1 under the lattice 3 builds (its reduced shift is not a double). (viii) a redundant turn inside SO(2)_z, and a
    half-turn about x spelled with rounding noise, are the groups they are.
    Reddened by: hashing the generating set (i); the least signed permutation for every coset (vi); admitting a shift or a
    lattice on the named arm (v); not sorting the cosets (vii); a double for a shift (vii).
    """
    from orpheus.geometry.symmetry import CoordinateSubspace, Lattice, Realization
    from orpheus.geometry.transformation import RigidMotion as M

    r = M.reflection
    lat3 = Lattice(CoordinateSubspace(3, (0,)), (3.0,))
    two = Realization.generated_by((r(normal=(1, 0, 0), offset=0.0), r(normal=(1, 0, 0), offset=1.5)), (), lat3)
    one = Realization.generated_by((r(normal=(1, 0, 0), offset=0.0),), (), lat3)
    assert two == one and two.content_digest == one.content_digest
    with pytest.raises(ValueError):
        Realization.generated_by((r(normal=(1, 0, 0), offset=0.0), r(normal=(1, 0, 0), offset=1.5)), (), _no_lattice())

    g1 = Realization.generated_by((M(np.diag([-1.0, 1.0, 1.0]), (0.1, 0.0, 0.0)),), (), _no_lattice())
    g2 = Realization.generated_by((M(np.diag([-1.0, 1.0, 1.0]), (1e-7, 0.0, 0.0)),), (), _no_lattice())
    assert g1.content_digest != g2.content_digest
    assert "36028797018963968" in repr(g1.content_parts())
    assert "9444732965739290427392" in repr(g2.content_parts())
    ulp = Realization.generated_by((M(np.diag([-1.0, 1.0, 1.0]), (float(np.nextafter(0.1, 1.0)), 0.0, 0.0)),), (), _no_lattice())
    assert g1.content_digest != ulp.content_digest and g1 != ulp

    rows = _twist_rows()
    r7a = _build(rows["r7"])
    r7b = _build(((_E3[2], _E3[2]), (_Z3, _E3[2])))
    assert r7a == r7b and r7a.content_digest == r7b.content_digest
    assert _build(rows["r9"]) != _build(rows["r8"])
    assert Realization.mirror("x") == Realization.generated_by((r(normal=(1, 0, 0), offset=0.0),), (), _no_lattice())

    off_axis = ((_skew((0, 0, 1)), np.array([0.0, -1.0, 0.0])),)
    with pytest.raises(ValueError):
        Realization.generated_by((), off_axis, _no_lattice())
    oblique = ((np.zeros((3, 3)), np.array([1.0, 1.0, 0.0])),)
    with pytest.raises(ValueError):
        Realization.generated_by((), oblique, _no_lattice())
    turn3 = M.rotation_about_axis(axis=(0, 0, 1), angle=2 * np.pi / 3).linear
    with pytest.raises(ValueError, match=r"SCOPE-BOUNDARY\[oblique-group\]"):
        Realization.generated_by((M(turn3, (0.0, 0.0, 0.5)),), (), _no_lattice())
    with pytest.raises(ValueError, match=r"SCOPE-BOUNDARY\[oblique-group\]"):
        Realization.generated_by((M(turn3),), (), Lattice(CoordinateSubspace(3, (2,)), (1.5,)))

    # (vii) the order of the generators is not part of the group (law L3), and a mirror whose reduced shift is not a double builds.
    sx, sy, sz = (r(normal=e) for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1)))
    d2h = [Realization.generated_by(order, (), _no_lattice()) for order in itertools.permutations((sx, sy, sz))]
    assert all(g == d2h[0] and g.content_digest == d2h[0].content_digest for g in d2h)
    c4 = M.rotation_about_axis(axis=(0, 0, 1), angle=np.pi / 2)
    c4v = [Realization.generated_by(order, (), _no_lattice()) for order in ((c4, sx), (sx, c4), (sx, c4 @ c4 @ c4))]
    assert all(g == c4v[0] and g.content_digest == c4v[0].content_digest for g in c4v)
    negative = Realization.generated_by((r(normal=(1, 0, 0), offset=-0.1),), (), lat3)
    assert negative.contains_element(r(normal=(1, 0, 0), offset=-0.1))
    # (viii) a redundant generator inside the identity component is not a different group.
    assert Realization.generated_by((M.rotation_about_axis(axis=(0, 0, 1), angle=2 * np.pi / 3),), ((_skew((0, 0, 1)), np.zeros(3)),), _no_lattice()) == Realization.so2("z")
    noisy_c2 = Realization.generated_by((M.rotation_about_axis(axis=(1, 0, 0), angle=np.pi),), (), _no_lattice())
    assert noisy_c2 == Realization.generated_by((M(np.diag([1.0, -1.0, -1.0])),), (), _no_lattice())

    for g in (Realization.o2("z"), Realization.so2("z"), Realization.dinfh()):
        np.testing.assert_array_equal(g.representatives[0].linear, np.eye(3))
        assert g.representatives[0].translation.tolist() == [0.0, 0.0, 0.0]


# ---------------------------------------------------------------------------------------------------------------------
# G2e: the named constructors against SUBGROUP_VERBS
# ---------------------------------------------------------------------------------------------------------------------


def _new_group(name: str):
    from orpheus.geometry.symmetry import Realization as R

    fixed = {"Trivial": R.trivial, "Dinfh": R.dinfh, "Oh": R.oh, "Ih": R.ih, "SO3": R.so3, "O3": R.o3}
    if name in fixed:
        return fixed[name]()
    family, arg = name[:-1].split("(")
    return {"Cn": lambda a: R.cn(int(a)), "Dnh": lambda a: R.dnh(int(a)), "Mirror": R.mirror, "SO2": R.so2, "O2": R.o2}[family](arg)


_LINEAR_PARTS = [m.linear_part for _, m, _ in motions_with_membership()]
_GENERIC_POINT = np.array([[0.3, 0.5, 0.7]])


@pytest.mark.rests_on(_A)
def test_g2e_the_27_named_groups_count_and_name_verbs() -> None:
    """The 27 constructors answer ``name``, ``lie_dimension`` (the old ``dim``), ``is_trivial``, the axes and the stabiliser name of the table.

    ``name`` is total and a string (Cn(1) and Trivial are one value with two constructors, both named 'Trivial').
    Reddened by: building ``dnh(n)`` as ``cn(n)`` (the Dnh rows redden on ``name``, ``lie_dimension`` and ``contains``).
    """
    assert len(SUBGROUP_VERBS) == 27
    bad = []
    for k, row in SUBGROUP_VERBS.items():
        g = _new_group(k)
        got = {
            "name": g.name, "dim": g.lie_dimension, "is_trivial": g.is_trivial, "rotation_axis": g.rotation_axis,
            "mirror_axis": g.mirror_axis, "orbit_stabiliser_name": g.orbit_stabiliser.name,
        }
        bad += [(k, v, row[v], got[v]) for v in got if got[v] != row[v]]
    assert not bad, bad


@pytest.mark.rests_on(_A)
def test_g2e_the_27_named_groups_act_like_the_table() -> None:
    """``contains_element``, ``is_normalised_by`` (on the 26 linear parts), ``generic_images`` and ``generic_orbit_dimension`` equal the table.

    ``generic_images`` at (0.3, 0.5, 0.7) is compared as a sorted set of rows rounded to 12 places, never as a list (the
    canonical order is not the old order); SO3 and O3 refuse it with ``NotImplementedError``, as recorded.
    """
    bad = []
    for k, row in SUBGROUP_VERBS.items():
        g = _new_group(k)
        if tuple(bool(g.contains_element(m)) for m in _LINEAR_PARTS) != row["contains_element"]:
            bad.append((k, "contains_element"))
        if tuple(g.is_normalised_by(m) for m in _LINEAR_PARTS) != row["is_normalised_by"]:
            bad.append((k, "is_normalised_by"))
        if g.generic_orbit_dimension(np.array([p for p in _POINTS])) != row["generic_orbit_dimension"]:
            bad.append((k, "generic_orbit_dimension"))
        if row["generic_images"] == "NotImplementedError":
            with pytest.raises(NotImplementedError):
                g.generic_images(_GENERIC_POINT)
        else:
            images = tuple(sorted(tuple(float(x) + 0.0 for x in np.round(a.ravel(), 12)) for a in g.generic_images(_GENERIC_POINT)))
            if images != row["generic_images"]:
                bad.append((k, "generic_images"))
    assert not bad, bad


@pytest.mark.rests_on(_A)
def test_g2e_the_27_named_groups_order_like_the_table() -> None:
    """``contains`` and ``normalises`` on the 729 ordered pairs, and ``is_subset_of_product`` for gamma in {Trivial, Mirror z, Dnh 2} against the 27."""
    from orpheus.geometry.symmetry import Realization as R

    groups = {k: _new_group(k) for k in SUBGROUP_VERBS}
    gammas = (R.trivial(), R.mirror("z"), R.dnh(2))
    bad = []
    for k, row in SUBGROUP_VERBS.items():
        g = groups[k]
        if tuple(g.normalises(h) for h in groups.values()) != row["normalises"]:
            bad.append((k, "normalises"))
        if tuple(g.contains(h) for h in groups.values()) != row["contains"]:
            bad.append((k, "contains"))
        if tuple(g.is_subset_of_product(gamma=G, kappa=K) for G in gammas for K in groups.values()) != row["is_subset_of_product"]:
            bad.append((k, "is_subset_of_product"))
    assert not bad, bad


@pytest.mark.rests_on(_A)
def test_g2e_a_group_outside_the_27_has_a_name_of_its_own() -> None:
    """r7, the slab and the lattice mirror have pairwise different names, each different from the 27 constructors' names.

    The fallback renders the canonical form (all five content parts), so two different groups have two names; ``name`` is never
    ``None``. ``cn(7)``, ``dnh(8)`` and ``cn(12)`` carry the names ``C_7``, ``D_8h`` and ``C_12``.
    Reddened by: a fallback that returns a constant (the three names collapse); naming only a hand-listed set of tags.
    """
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.spatial_group import group_of
    from orpheus.geometry.symmetry import CoordinateSubspace, Lattice, Realization
    from orpheus.geometry.transformation import RigidMotion as M

    lat3 = Lattice(CoordinateSubspace(3, (0,)), (3.0,))
    outside = [
        _build(_twist_rows()["r7"]),
        group_of(CoordSystem.CARTESIAN, 1),
        Realization.generated_by((M.reflection(normal=(1, 0, 0), offset=0.0), M.reflection(normal=(1, 0, 0), offset=1.5)), (), lat3),
    ]
    names = [g.name for g in outside]
    assert all(isinstance(n, str) for n in names) and len(set(names)) == 3
    assert not set(names) & {row["name"] for row in SUBGROUP_VERBS.values()}

    # A parametric family is named by its parameter, beyond the 27 (the retiring class renders C_7 and D_8h).
    for made, name in ((Realization.cn(7), "C_7"), (Realization.dnh(8), "D_8h"), (Realization.cn(12), "C_12")):
        assert made.name == name


# ---------------------------------------------------------------------------------------------------------------------
# G2g: the section
# ---------------------------------------------------------------------------------------------------------------------


@pytest.mark.rests_on(_A)
def test_g2g_the_section_reads_the_ambient_column() -> None:
    """The (r,z) cylinder's section maps axis 1 to ambient column 2; a slab's section has no axis 1; the chamber refuses points outside it.

    ``Section.of(group_of(CYLINDRICAL, 2))`` has a Weyl group of order 2, ``direction(1) == 2``, ``normal(Face(1, 1)) == (2, 1)``;
    the 2-D Cartesian section reads ``direction(1) == 1``; the slab's ``normal(Face(1, 1))`` raises ``ValueError`` (the silent
    wrong frame of the retiring face reader); the 1-D cylinder's ``lift((-0.5,))`` raises (outside the chamber x >= 0).
    The plane's SO(2) and O(2) have a ray as section, a Weyl group of order 2 and the chamber ``((0, 1),)``.
    Reddened by: ``direction(axis)`` returning ``axis`` (the (r,z) leg); a section of the plane's SO(2) that is the plane.
    """
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.face import Face
    from orpheus.geometry.spatial_group import Section, group_of

    rz = Section.of(group_of(CoordSystem.CYLINDRICAL, 2))
    assert rz.weyl_order == 2 and rz.chamber == ((0, 1),) and rz.direction(1) == 2 and rz.normal(Face(1, 1)) == (2, 1)
    assert Section.of(group_of(CoordSystem.CARTESIAN, 2)).direction(1) == 1
    with pytest.raises(ValueError):
        Section.of(group_of(CoordSystem.CARTESIAN, 1)).normal(Face(1, 1))
    with pytest.raises(ValueError):
        Section.of(group_of(CoordSystem.CYLINDRICAL, 1)).lift((-0.5,))

    # SO(2) and O(2) in the plane act polarly: the section is the radial ray, W is the half-turn, the chamber r >= 0.
    from orpheus.geometry.symmetry import CoordinateSubspace, Lattice, Realization
    from orpheus.geometry.transformation import RigidMotion as M

    plane = Lattice(CoordinateSubspace(2, ()), ())
    turn = (np.array([[0.0, -1.0], [1.0, 0.0]]), np.zeros(2))
    for mirrors in ((), (M.reflection(normal=(1, 0)),)):
        s2 = Section.of(Realization.generated_by(mirrors, (turn,), plane))
        assert s2.dimension == 1 and s2.weyl_order == 2 and s2.chamber == ((0, 1),)


# ---------------------------------------------------------------------------------------------------------------------
# G2j: the chamber
# ---------------------------------------------------------------------------------------------------------------------


def _orbit_points_in_chamber(g, section, p: np.ndarray) -> int:
    orbit = {tuple(np.round(m.linear @ p, 12) + 0.0) for m in g.representatives}
    return sum(all(sign * q[col] >= 0 for col, sign in section.chamber) for q in orbit)


@pytest.mark.rests_on(_G)
def test_g2j_the_chamber_is_a_strict_fundamental_domain_or_refused() -> None:
    """``fundamental_normals`` of the 10 sphere groups equal the table; the chamber meets each orbit once; the refused groups carry their tags.

    On the 124 nonzero points of {-0.75, -0.5, 0, 0.5, 0.75}^3 (64 orbits under a lone C2 about x, 10 of them met twice by y >= 0) the closed chamber meets the orbit exactly once for sigma_x,
    sigma_y, sigma_z, D_1h and the trivial group (124 of 124 each). A lone C2 about x (spelled exactly, ``diag(1, -1, -1)``) and the
    inversion raise ``SCOPE-BOUNDARY[non-reflection-weyl]``; ``dnh(4)`` raises ``[oblique-section]``; the lattice group of G2d (i)
    raises ``[affine-weyl]``, and so does the mirror that sends ``x`` to ``1 - x``, a finite group with a shift and no lattice, whose
    wall ``x = 1/2`` is off the origin. r4 (a transitive group) answers the section with no axes and no wall.
    Reddened by: admitting any finite W (the C2 section constructs, with one orbit point in the chamber on 4 of 124); building W from the
    signed permutations of the group only (``cn(3)``, ``dnh(3)``, ``dnh(5)``, ``dnh(6)`` construct a section whose chamber meets 120 of 124 orbits wrongly);
    reading a shift as linear (the shifted mirror constructs a section whose wall is the plane ``x = 0``).
    """
    from orpheus.geometry.spatial_group import Section
    from orpheus.geometry.symmetry import CoordinateSubspace, Lattice, Realization as R
    from orpheus.geometry.transformation import RigidMotion as M

    ex, ey, ez = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    neg = lambda v: tuple(-c for c in v)  # noqa: E731
    table = {
        "O2(x)": (R.o2("x"), {neg(ez), ez, ey}), "O2(y)": (R.o2("y"), {neg(ex), ex, ez}), "O2(z)": (R.o2("z"), {neg(ey), ey, ex}),
        "Mirror(x)": (R.mirror("x"), {ex}), "Mirror(y)": (R.mirror("y"), {ey}), "Mirror(z)": (R.mirror("z"), {ez}),
        "O3": (R.o3(), {ey, neg(ey), ez, neg(ez), ex}), "Trivial": (R.trivial(), set()),
        "Dinfh": (R.dinfh(), {ey, neg(ey), ex, ez}), "D_1h": (R.dnh(1), {ey, ez}),
    }
    for k, (g, want) in table.items():
        got = {tuple(int(round(float(c))) for c in v) for v in Section.of(g).fundamental_normals()}
        assert got == want, (k, got, want)

    grid = [p for p in itertools.product((-0.75, -0.5, 0.0, 0.5, 0.75), repeat=3) if any(p)]
    assert len(grid) == 124
    for g in (R.mirror("x"), R.mirror("y"), R.mirror("z"), R.dnh(1), R.trivial()):
        s = Section.of(g)
        assert sum(_orbit_points_in_chamber(g, s, np.array(p)) == 1 for p in grid) == 124

    c2x = R.generated_by((M(np.diag([1.0, -1.0, -1.0])),), (), _no_lattice())
    refused = {
        "non-reflection-weyl": [c2x, R.generated_by((M.inversion(3),), (), _no_lattice()), R.cn(3), R.cn(5)],
        "oblique-section": [R.dnh(3), R.dnh(4), R.dnh(5), R.dnh(6), R.ih()],
        "affine-weyl": [R.generated_by((M.reflection(normal=(1, 0, 0), offset=0.0), M.reflection(normal=(1, 0, 0), offset=1.5)), (), Lattice(CoordinateSubspace(3, (0,)), (3.0,))),
                        R.generated_by((M(np.diag([-1.0, 1.0, 1.0]), np.array([1.0, 0.0, 0.0])),), (), _no_lattice())],
    }
    assert Section.of(_build(_twist_rows()["r4"])) == Section(CoordinateSubspace(3, ()), ())
    for tag, groups in refused.items():
        for g in groups:
            with pytest.raises(ValueError, match=re.escape(f"SCOPE-BOUNDARY[{tag}]")):
                Section.of(g)


# ---------------------------------------------------------------------------------------------------------------------
# G2h: the dimension cap
# ---------------------------------------------------------------------------------------------------------------------


@pytest.mark.rests_on(_B)
def test_g2h_a_group_in_four_dimensions_is_refused() -> None:
    """The double rotation of so(4) (planes (0,1) and (2,3)) raises ``ValueError`` matching ``SCOPE-BOUNDARY[dimension]``.

    Such an action is not polar in d = 4 although each plane rotation is, so the admission rule is stated and gated for d <= 3.
    Reddened by: raising the cap to 4 (the twist constructs).
    """
    from orpheus.geometry.symmetry import Realization

    w = np.zeros((4, 4))
    w[1, 0], w[0, 1], w[3, 2], w[2, 3] = 1.0, -1.0, 1.0, -1.0
    with pytest.raises(ValueError, match=r"SCOPE-BOUNDARY\[dimension\]"):
        Realization.generated_by((), ((w, np.zeros(4)),), _no_lattice(4))


# ---------------------------------------------------------------------------------------------------------------------
# G2i: the parse edge
# ---------------------------------------------------------------------------------------------------------------------


@pytest.mark.rests_on(_G)
def test_g2i_the_parse_edge_and_its_inverse() -> None:
    """The six pairs build; the 1-D and (r,z) cylinders are two groups; ``coord_of`` inverts ``group_of`` on 6 of 6.

    ``group_of(SPHERICAL, 2)`` and ``group_of(CARTESIAN, 0)`` raise ``ValueError``. Each cylinder's Weyl group has order 2.
    Reddened by: ``coord_of`` reading a group with a translation rank above 0 as ``CARTESIAN`` (the round trip on
    (CYLINDRICAL, 1)); ``group_of`` answering by the word alone (the two cylinders become one value).
    """
    from orpheus.geometry.coord import CoordSystem as C
    from orpheus.geometry.spatial_group import Section, coord_of, group_of

    pairs = [(C.CARTESIAN, 1), (C.CARTESIAN, 2), (C.CARTESIAN, 3), (C.CYLINDRICAL, 1), (C.CYLINDRICAL, 2), (C.SPHERICAL, 1)]
    assert group_of(C.CYLINDRICAL, 1) != group_of(C.CYLINDRICAL, 2)
    for d in (1, 2):
        assert Section.of(group_of(C.CYLINDRICAL, d)).weyl_order == 2
    for c, d in pairs:
        g = group_of(c, d)
        assert coord_of(g) is c
        assert group_of(coord_of(g), Section.of(g).dimension) == g
    for c, d in ((C.SPHERICAL, 2), (C.CARTESIAN, 0)):
        with pytest.raises(ValueError):
            group_of(c, d)


# ---------------------------------------------------------------------------------------------------------------------
# G2k: one rotation predicate
# ---------------------------------------------------------------------------------------------------------------------


@pytest.mark.rests_on(_A)
def test_g2k_the_exact_and_the_float_rotation_predicates_agree_on_the_signed_permutations() -> None:
    """``_CosetRules.linear`` (exact integers) and ``Rotation.holds`` (floats) answer alike on the 48 signed permutations of each rotation kind.

    The kinds are none (trivial), one axis (``so2('z')``, ``so2('x')``), every rotation (``so3()``) and, in the plane, the full
    rotation; 48 + 48 + 48 + 48 + 8 matrices are asked. Reddened by: editing one of the two bodies alone (the axis column test).
    """
    from orpheus.geometry.symmetry import Lattice, CoordinateSubspace, Realization, _CosetRules, _signed_permutations

    plane = Realization.generated_by((), ((np.array([[0.0, -1.0], [1.0, 0.0]]), np.zeros(2)),), Lattice(CoordinateSubspace(2, ()), ()))
    checked = 0
    for g in (Realization.trivial(), Realization.so2("z"), Realization.so2("x"), Realization.so3(), plane):
        d = g.dimension
        rules = _CosetRules(g.component, g.lattice)
        for Q in _signed_permutations(d):
            matrix = np.array(Q, dtype=float).reshape(1, d, d)
            assert rules.linear(Q) == bool(g.component.rotation.holds(matrix, 1e-9)[0]), (g.name, Q)
            checked += 1
    assert checked == 4 * 48 + 8
