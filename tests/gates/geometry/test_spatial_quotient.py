r"""The orbit space is its key: a :class:`~orpheus.geometry.manifold.Quotient` holds its base and its group, and every other
datum is derived (the gates G3a to G3e and G3h to G3m of the U3b specification, ``.claude/plans/ontology_w6_spec.md``).

The quotients of :math:`\mathbb{R}^3` by the six groups of :func:`~orpheus.geometry.spatial_group.group_of` exist here for
the first time; the sphere's eight entries of before keep their numbers, and two sphere entries are new (S²/Dinfh,
S²/D_1h).  ``COORD_MEASURES`` (``_tables/coord_measures.py``) is the record of ``CoordSystem``'s measure bodies, captured
by ``_tables/capture_u3.py`` before the orbit volume was derived, so that the derived density is compared with the bytes
the coordinate word produced.
"""

from __future__ import annotations

import ast
import dataclasses
import inspect

import numpy as np
import pytest
import sympy

from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.manifold import SPHERE, FlatQuotient, FundamentalDomain, Quotient, RealSpace, SphereQuotient
from orpheus.geometry.spatial_group import Section, _skew, group_of
from orpheus.geometry.symmetry import CoordinateSubspace, Lattice, Realization
from orpheus.geometry.transformation import RigidMotion
from orpheus.values.content import encode_exact
from tests.gates.geometry._tables import coord_measures as COORD_MEASURES
from tests.gates.geometry._tables.capture_u3 import CELLS_2D, EDGES_1D, RADII, edges_2d

E3 = RealSpace(3)
ROWS = {
    "slab": (CoordSystem.CARTESIAN, 1),
    "cylinder": (CoordSystem.CYLINDRICAL, 1),
    "rz": (CoordSystem.CYLINDRICAL, 2),
    "sphere": (CoordSystem.SPHERICAL, 1),
    "cartesian2d": (CoordSystem.CARTESIAN, 2),
    "cartesian3d": (CoordSystem.CARTESIAN, 3),
}
ONE_D = {"slab": "CARTESIAN", "cylinder": "CYLINDRICAL", "sphere": "SPHERICAL"}
SPHERE_GROUPS = {
    **{f"O2_{a}": Realization.o2(a) for a in "xyz"},
    **{f"sigma_{a}": Realization.mirror(a) for a in "xyz"},
    "O3": Realization.o3(),
    "Trivial": Realization.trivial(),
    "Dinfh": Realization.dinfh(),
    "D_1h": Realization.dnh(1),
}
NONE = Lattice(CoordinateSubspace(3, ()), ())


def _row(name: str) -> FlatQuotient:
    return E3.quotient(group_of(*ROWS[name]))


def _entries() -> "list[FlatQuotient | SphereQuotient]":
    return [_row(n) for n in ROWS] + [SPHERE.quotient(g) for g in SPHERE_GROUPS.values()]


def _unhex(values: "tuple[str, ...]") -> np.ndarray:
    return np.array([float.fromhex(v) for v in values])


def _ulps(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.abs(a - b) / np.spacing(np.maximum(np.abs(a), np.abs(b)))


# -- G3a the orbit volume ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize(
    "name, expected",
    [
        ("slab", (1, 1.0, 2)),
        ("cylinder", (2, np.pi, 1)),
        ("rz", (2, np.pi, 0)),
        ("sphere", (3, 4.0 * np.pi / 3.0, 0)),
        ("cartesian2d", (1, 1.0, 1)),
        ("cartesian3d", (1, 1.0, 0)),
    ],
)
def test_G3a_the_orbit_volume_is_derived_from_the_group(name: str, expected: tuple) -> None:
    v = _row(name).orbit_volume
    assert (v.exponent, v.constant, v.translation_rank) == expected


def test_G3a_a_mirror_added_to_the_slab_doubles_its_constant() -> None:
    e, z = np.eye(3), np.zeros(3)
    group = Realization.generated_by(
        (RigidMotion.reflection(normal=e[1]), RigidMotion.reflection(normal=e[0])),
        ((_skew(e[0]), z), (np.zeros((3, 3)), e[1]), (np.zeros((3, 3)), e[2])),
        NONE,
    )
    assert E3.quotient(group).orbit_volume.constant == 2.0


@pytest.mark.parametrize("name", sorted(ONE_D))
def test_G3a_the_density_is_the_coordinate_words_bytes(name: str) -> None:
    v = _row(name).orbit_volume
    got = v.at(RADII)
    density = _unhex(COORD_MEASURES.DENSITY[ONE_D[name]])
    # `at` is the closed-form AREA of the orbit; the frozen DENSITY is the retired ``measure_density`` c*T'(r), a second rounding of the same
    # quantity: bitwise on the slab and the cylinder, within 2 ulp on the sphere (4 pi/3 * 3 r**2 against 4 pi * r**2)
    assert np.array_equal(got, density) if name != "sphere" else _ulps(got, density).max() <= 2
    closed = {"slab": np.ones_like(RADII), "cylinder": 2.0 * np.pi * RADII, "sphere": 4.0 * np.pi * RADII**2}[name]
    assert np.array_equal(got, closed)  # the closed forms are what `at` evaluates, bitwise on all three rows
    # the face areas (the frozen table of the retired ``compute_areas_1d``): bitwise on all three rows
    assert np.array_equal(v.at(EDGES_1D), _unhex(COORD_MEASURES.AREAS[ONE_D[name]]))
    shells = _unhex(COORD_MEASURES.SHELLS[ONE_D[name]])
    assert np.array_equal(v.cell_measures(EDGES_1D), shells)


@pytest.mark.parametrize("cells", CELLS_2D)
def test_G3a_the_rz_cell_is_the_radial_measure_times_the_axial_width(cells: tuple) -> None:
    er, ez = edges_2d(*cells)
    v = _row("rz").orbit_volume
    got = v.cell_measures(er)[:, None] * np.diff(ez)[None, :]
    assert np.allclose(got.ravel(), _unhex(COORD_MEASURES.VOLUMES_2D[cells]), rtol=0, atol=1e-14)
    r_mid = 0.5 * (er[:-1] + er[1:])  # the coarea integral, exact for a linear density by the midpoint rule
    assert np.allclose(got, (v.at(r_mid) * np.diff(er))[:, None] * np.diff(ez)[None, :], rtol=0, atol=1e-14)


def test_G3a_no_coordinate_word_is_read_by_the_orbit_volume() -> None:
    from orpheus.geometry import orbit_volume as orbit_volume_module  # imported here: the module does not exist at the base

    sources = [inspect.getsource(orbit_volume_module), inspect.getsource(FlatQuotient.orbit_volume.fget)]
    names = {n.id for s in sources for n in ast.walk(ast.parse(inspect.cleandoc(s))) if isinstance(n, ast.Name)}
    names |= {n.attr for s in sources for n in ast.walk(ast.parse(inspect.cleandoc(s))) if isinstance(n, ast.Attribute)}
    assert "MeasureCoordinate" in names  # the positive control: the scan reads the module's names
    assert "CoordSystem" not in names


# -- G3b exact encoding -----------------------------------------------------------------------------------------------

def test_G3b_a_quotient_is_its_key_and_encodes_exactly() -> None:
    assert [f.name for f in dataclasses.fields(Quotient)] == ["base", "by"]
    entries = _entries()
    digests = {encode_exact(q) for q in entries}
    assert len(entries) == 16
    assert len(digests) == 16
    with pytest.raises(TypeError):
        dataclasses.replace(entries[0], section=None)


def test_G3b_a_quotient_crosses_a_pickle_as_its_key() -> None:
    """Plain pickle carries the key and nothing derived: the derived data is rebuilt (the laws run again), so the bytes
    name neither the section nor the chart columns, and a pickle of the retired layout is refused."""
    import pickle

    q = _row("slab")
    q.section, q.realization  # the derived data is cached on the instance before it is dumped
    blob = pickle.dumps(q)
    assert pickle.loads(blob) == q
    assert b"section" not in blob and b"_chart_columns" not in blob
    stale = FlatQuotient.__new__(FlatQuotient)
    with pytest.raises(TypeError, match="is its key"):
        stale.__setstate__({"base": E3, "by": q.by, "section": q.section})


# -- G3c the section lift and the barycentre ---------------------------------------------------------------------------

def _realization_points(q: Quotient, n: int) -> np.ndarray:
    rng = np.random.default_rng(20261216)
    if q.realization.dim == 0:
        return np.empty((n, 0))
    if q.by.is_trivial:
        v = rng.normal(size=(n, q.base.ambient_dim))
        return v / np.linalg.norm(v, axis=1, keepdims=True) if q.base == SPHERE else v
    lo = 0.0 if "x>=0" in q.realization.name or q.realization.name == "[0,1]" else -1.0
    if q.realization.dim == 1:
        return np.linspace(lo if q.realization.name != "[0,1]" else 0.0, 1.0, n)
    pts = []
    while len(pts) < n:
        x = rng.uniform(-1, 1, size=2)
        if x @ x <= 1.0 and q.realization.contains(x[None, :]):
            pts.append(x)
    return np.array(pts)


@pytest.mark.parametrize("name", sorted(ONE_D))
def test_G3c_the_section_lift_is_a_right_inverse_on_the_rows(name: str) -> None:
    q = _row(name)
    c = np.linspace(0.0, 7.3, 1001)
    assert np.array_equal(q.orbit_coordinates(q.section_lift(c)), c)


@pytest.mark.parametrize("group", list(SPHERE_GROUPS), ids=list(SPHERE_GROUPS))
def test_G3c_the_section_lift_is_a_right_inverse_on_the_sphere(group: str) -> None:
    q = SPHERE.quotient(SPHERE_GROUPS[group])
    c = _realization_points(q, 2001)
    back = np.asarray(q.orbit_coordinates(q.section_lift(c)))
    assert np.array_equal(back.reshape(c.shape), c)


@pytest.mark.parametrize("group", ["O2_x", "O2_y", "O2_z", "sigma_x", "sigma_y", "sigma_z", "O3", "Trivial"])
def test_G3c_the_barycentre_is_equivariant_where_it_is_admitted(group: str) -> None:
    q = SPHERE.quotient(SPHERE_GROUPS[group])
    rng = np.random.default_rng(7)
    P = rng.normal(size=(64, 3)); P /= np.linalg.norm(P, axis=1, keepdims=True)
    for g in (RigidMotion.reflection(normal=(1.0, 0.0, 0.0)), RigidMotion.reflection(normal=(0.0, 0.0, 1.0))):
        if q.refusal(g) is None:
            assert np.allclose(q.orbit_barycentres(g.on_points(P)), g.on_points(q.orbit_barycentres(P)), rtol=0, atol=1e-15)


def test_G3c_the_barycentre_of_D1h_forgets_the_axial_square() -> None:
    q = SPHERE.quotient(Realization.dnh(1))
    with pytest.raises(ValueError, match=r"SCOPE-BOUNDARY\[barycentre\]"):
        q.barycentre


# -- G3d the direction law --------------------------------------------------------------------------------------------

def test_G3d_the_section_directions_of_the_six_rows() -> None:
    """A REGRESSION row: the six rows' section directions as ``Section.of`` answers them, pinned so that a change of the
    direction convention is seen here first.  It reads the group's section, not the quotient's, so it is green before the
    quotient derives anything; G3h pins that the quotient's section IS ``Section.of`` of its group."""
    sections = {n: Section.of(group_of(*ROWS[n])) for n in ROWS}
    got = {n: tuple(s.direction(i) for i in range(s.dimension)) for n, s in sections.items()}
    assert got == {"slab": (0,), "cylinder": (0,), "rz": (0, 2), "sphere": (0,), "cartesian2d": (0, 1), "cartesian3d": (0, 1, 2)}


# -- G3h derivation ---------------------------------------------------------------------------------------------------

def test_G3h_every_entry_derives_its_section_and_domain() -> None:
    entries = _entries()
    assert sum(q.section == Section.of(q.by) for q in entries) == 16
    for name, q in zip(SPHERE_GROUPS, entries[6:]):
        normals, label = SPHERE_DOMAINS[name]
        assert q.section.fundamental_normals() == normals, name
        assert q.fundamental_domain == FundamentalDomain(SPHERE, normals, label), name


def test_G3h_the_dimension_law_is_a_theorem_of_the_derivation() -> None:
    """dim(M/H) = dim M - (generic orbit dimension of H on M): no longer a construction check, so a gate (16 entries)."""
    rng = np.random.default_rng(20261216)
    probes = {3: rng.normal(size=(6, 3)), 2: None}
    for q in _entries():
        g, base_dim = q.by, q.base.dim
        pts = probes[3] if isinstance(q.base, RealSpace) else probes[3] / np.linalg.norm(probes[3], axis=1, keepdims=True)
        orbit = 0 if g.lie_dimension == 0 and not g.component.translations.axes else g.generic_orbit_dimension(pts)
        if isinstance(q.base, RealSpace):
            assert q.dim == base_dim - orbit, q.name
        else:
            assert q.dim == base_dim - min(orbit, base_dim), q.name


#: The closed fundamental domains of the ten sphere entries: the normals of 2.1's table and the label its walls spell
#: (the labels of S^2/sigma_a and S^2/Trivial are the stored ones of before, ``[M]`` ``amend2/probe7_fd_class.out``).
_EY, _EZ, _EX = (0.0, 1.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0)
_NEG = lambda v: tuple(-c for c in v)  # noqa: E731
SPHERE_DOMAINS = {
    "O2_x": ((_EZ, _NEG(_EZ), _EY), "y>=0"),
    "O2_y": ((_EX, _NEG(_EX), _EZ), "z>=0"),
    "O2_z": ((_EY, _NEG(_EY), _EX), "x>=0"),
    "sigma_x": ((_EX,), "x>=0"),
    "sigma_y": ((_EY,), "y>=0"),
    "sigma_z": ((_EZ,), "z>=0"),
    "O3": ((_EY, _NEG(_EY), _EZ, _NEG(_EZ), _EX), "x>=0"),
    "Trivial": ((), "all"),
    "Dinfh": ((_EY, _NEG(_EY), _EX, _EZ), "x>=0 & z>=0"),
    "D_1h": ((_EY, _EZ), "y>=0 & z>=0"),
}


# -- G3i one spelling, G3j no translation on the sphere --------------------------------------------------------------

def test_G3i_the_cylinder_spelled_with_SO2_is_refused() -> None:
    """A REGRESSION row: the stabiliser refusal (#432), read on the flat base where U3b first admits it.  The law it
    pins lives in ``_assert_named_by_stabiliser``, which the sphere entries already exercised before U3b."""
    e, z = np.eye(3), np.zeros(3)
    so2 = Realization.generated_by((), ((_skew(e[2]), z), (np.zeros((3, 3)), e[2])), NONE)
    with pytest.raises(ValueError, match="stabiliser"):
        E3.quotient(so2)


def test_G3h_a_group_of_another_dimension_than_the_base_is_refused() -> None:
    """The defence against a group acting on R^1 quotienting R^3 (the law's population is all of dimension 3): the head's
    admission law answers that the group is a group of another space than the one the base is acted on by, on
    the flat base and on the sphere alike, before the stabiliser is asked (a continuous group of the plane would
    otherwise meet the stabiliser's refusal first).  Until the orbit spaces were split by their base, the base's motion check answered it (``is a motion of
    R^k``); that check now runs after the law and is not reached from the door on a dimension mismatch."""
    mirror_1d = Realization.generated_by((RigidMotion(np.array([[-1.0]])),), (), Lattice(CoordinateSubspace(1, ()), ()))
    assert mirror_1d.dimension == 1  # the positive control: the group is legal where it acts
    with pytest.raises(ValueError, match=r"acted on by the motions of R\^3, and .* is a group of R\^1"):
        E3.quotient(mirror_1d)
    o2_plane = Realization.generated_by(
        (RigidMotion(np.diag([-1.0, 1.0])),), ((np.array([[0.0, -1.0], [1.0, 0.0]]), np.zeros(2)),),
        Lattice(CoordinateSubspace(2, ()), ()))
    with pytest.raises(ValueError, match=r"acted on by the motions of R\^3, and .* is a group of R\^2"):
        SPHERE.quotient(o2_plane)


def test_G3c_two_representatives_of_a_point_have_one_coordinate_on_a_line() -> None:
    """On :math:`\\mathbb{R}^1/\\{\\pm 1\\}` the base and the chart are both one column wide, and a 1-D array of scalar points
    must fold exactly as the same points laid out as a column: the base's width wins (the fold is the identity on the
    chamber)."""
    mirror_1d = Realization.generated_by((RigidMotion(np.array([[-1.0]])),), (), Lattice(CoordinateSubspace(1, ()), ()))
    line = RealSpace(1).quotient(mirror_1d)
    flat = np.array([-0.5, 0.3, -0.7])
    assert np.array_equal(line.coordinates(flat), np.abs(flat))
    assert np.array_equal(line.coordinates(flat[:, None]), np.abs(flat))


def test_G3c_a_chart_point_outside_the_chart_is_the_orbit_coordinate_of_no_orbit() -> None:
    """The section lift refuses a chart point the realization does not contain: below the chamber's wall on a flat base,
    beyond the cosine's interval and beyond the disk on a sphere (where the unit norm would otherwise give NaN, or a point
    off the sphere)."""
    ball = E3.quotient(Realization.o3())
    assert ball.section_lift(np.array([0.5]))[0, 0] == 0.5  # inside the chart: the control
    with pytest.raises(ValueError, match="outside the orbit space's chart"):
        ball.section_lift(np.array([-0.5]))
    with pytest.raises(ValueError, match="outside the orbit space's chart"):
        SPHERE.quotient(Realization.o2("z")).section_lift(np.array([1.5]))
    with pytest.raises(ValueError, match="outside the orbit space's chart"):
        SPHERE.quotient(Realization.mirror("z")).section_lift(np.array([[2.0, 0.0]]))


def _sphere_movers() -> "dict[str, Realization]":
    """One group per kind of motion that moves the sphere's centre: a continuous translation, a shift, a lattice."""
    return {
        "translation": group_of(CoordSystem.CARTESIAN, 2),
        "shift": Realization.generated_by((RigidMotion(np.diag([-1.0, 1.0, 1.0]), np.array([1.0, 0.0, 0.0])),), (), NONE),
        "lattice": Realization.generated_by((), (), Lattice(CoordinateSubspace(3, (2,)), (1.0,))),
    }


@pytest.mark.parametrize("kind", ["translation", "shift", "lattice"])
def test_G3j_a_sphere_admits_no_motion_that_moves_its_centre(kind: str) -> None:
    """The sphere answers that a generator of the group moves its centre, for each kind of such motion, and the admission
    re-raises that answer with the orbit space's name: the sphere's reason, not the stabiliser's ("not spelled", which a
    lattice would otherwise meet) nor the affine Weyl group's (which a shifted mirror would otherwise meet)."""
    group = _sphere_movers()[kind]
    assert all(E3.refusal(m) is None for m in group.generators)  # the control: the flat base refuses no generator
    with pytest.raises(ValueError, match=r"does not act on S\^2: .* does not map S\^2 onto itself: it moves the centre"):
        SPHERE.quotient(group)


# -- G3k the sphere fibres and the isotropy -----------------------------------------------------------------------------

def test_G3k_the_two_new_sphere_entries() -> None:
    dinfh, d1h = SPHERE.quotient(Realization.dinfh()), SPHERE.quotient(Realization.dnh(1))
    assert (dinfh.realization.name, d1h.realization.name) == ("[0,1]", "D^2|z>=0")  # the label is the walls
    w = np.linspace(0.0, 1.0, 11)
    assert np.array_equal(dinfh.section_lift(w), np.stack([np.sqrt((1 - w) * (1 + w)), 0 * w, w], axis=1))
    omega = np.array([[0.3, -0.5, -0.4]]) / np.linalg.norm([0.3, -0.5, -0.4])
    g = RigidMotion.reflection(normal=(1.0, 0.0, 0.0))  # sigma_x normalises D_1h and is not in it, so the action moves points
    assert d1h.refusal(g) is None and not Realization.dnh(1).contains_element(g)
    for member in (omega, omega * np.array([1, -1, 1]), omega * np.array([1, 1, -1])):
        assert np.allclose(d1h.action(g).apply(d1h.orbit_coordinates(member)), d1h.orbit_coordinates(g.on_points(member)))


def test_G3k_the_barycentre_answers_exactly_where_the_predicate_admits() -> None:
    """The sphere arm answers its barycentre on 8 of its 10 entries and refuses the two whose fixed axes are fewer than
    its dimension; the flat arm does not carry the member (until the orbit spaces were split by their base it answered
    one flat entry too, 9 in all)."""
    answered, absent = [], []
    for q in _entries():
        if not isinstance(q, SphereQuotient):
            assert not hasattr(q, "barycentre"), q.name
            absent.append(q.name)
            continue
        try:
            q.barycentre
            answered.append(q.name)
        except ValueError as exc:
            assert "SCOPE-BOUNDARY[barycentre]" in str(exc)
    assert len(answered) == 8 and all(n.startswith("S^2/") for n in answered), answered
    assert len(absent) == 6 and not any(n.startswith("S^2/") for n in absent), absent


ISOTROPY = [
    ("slab", (0.7, 0.2, -0.3), Realization.o2("x")),
    ("slab", (0.1, 0.0, 0.0), Realization.o2("x")),
    ("cylinder", (0.0, 0.0, 0.4), Realization.dinfh()),
    ("cylinder", (0.6, 0.0, 0.2), Realization.dnh(1)),
    ("sphere", (0.0, 0.0, 0.0), Realization.o3()),
    ("sphere", (0.5, 0.0, 0.0), Realization.o2("x")),
    ("rz", (0.0, 0.0, 0.3), Realization.o2("z")),
    ("rz", (0.4, 0.0, 0.3), Realization.mirror("y")),
    ("cartesian2d", (0.2, 0.3, 0.4), Realization.mirror("z")),
    ("cartesian3d", (0.2, 0.3, 0.4), Realization.trivial()),
]


@pytest.mark.parametrize("name, point, expected", ISOTROPY, ids=[f"{n}{p}" for n, p, _ in ISOTROPY])
def test_G3k_the_isotropy_at_a_section_point(name: str, point: tuple, expected: Realization) -> None:
    assert _row(name).isotropy(np.array(point)) == expected


# -- G3l the angular chart, G3m the invariant presentation -------------------------------------------------------------

def test_G3l_the_angular_chart_reads_the_coordinate_words_literals() -> None:
    got = {n: (_row(n).angular_chart.polar_axis, _row(n).angular_chart.azimuth_reference) for n in ("slab", "cylinder", "rz", "sphere")}
    assert got == {"slab": (0, 2), "cylinder": (0, 2), "rz": (0, 2), "sphere": (0, None)}


@pytest.mark.parametrize("name", list(ROWS))
def test_G3l_the_quotient_chart_equals_the_coordinate_words_over_all_six_rows(name: str) -> None:
    """Two spellings of one chart until the coordinate word's table retires (its angular chart is read from the quotient
    then): every row, the two Cartesian ones of two and three dimensions included, which rest on the declared convention."""
    assert _row(name).angular_chart == ROWS[name][0].angular_chart


def test_G3m_the_presentation_is_not_a_field() -> None:
    names = {f.name for f in dataclasses.fields(Quotient)}
    assert not names & {"generators", "syzygy", "gram", "det_gram", "singular_stratum"}
    p = SPHERE.quotient(Realization.o2("z")).invariant_presentation
    assert len(p.generators) == 2 and p.syzygy == ()



def test_G3m_the_flat_arm_derives_the_trivial_presentation_in_every_dimension() -> None:
    """The flat arm answers the presentation of R^d/{e} by the law of the trivial group's invariant ring, R[x_1..x_d]:
    the d coordinates generate it, with no syzygy and the identity Gram matrix; it is read on R^3/{e} and on the plane
    R^2/{e} of a line fibre (``LineQuotient.over``, the trivial direction factor S^2/{e}).  Any other flat group is
    refused at the engine boundary.  Reddens: the flat arm refusing the trivial group (a mutation)."""
    from orpheus.geometry.manifold import ORIENTED_LINES

    plane = ORIENTED_LINES.quotient(Realization.trivial()).over(np.array([0.36, 0.48, 0.8])).plane
    for q, d in ((RealSpace(3).quotient(Realization.trivial()), 3), (plane, 2)):
        assert isinstance(q, FlatQuotient) and q.by.is_trivial and q.dim == d, q.name
        p = q.invariant_presentation
        assert len(p.generators) == d and p.syzygy == (), q.name
        assert p.gram == sympy.eye(d), q.name
    with pytest.raises(NotImplementedError, match="the derived presentations are the trivial quotient's, on every base"):
        _row("slab").invariant_presentation

# -- the translation axes are the group's ---------------------------------------------------------------------------------

def test_the_translation_axes_are_a_property_of_the_group() -> None:
    """``Realization.translation_axes`` is the axes of the continuous translations U, read against the group's membership:
    an axis is in U iff the group holds the translation by an arbitrary step along it (0.37, no lattice length).  No
    production module outside the group's own reads the component it is stored in: that is the stored-part scan of
    ``tests/gates/cross_method/test_group_head_reads.py``."""
    seen = set()
    for name in ROWS:
        g = group_of(*ROWS[name])
        d = g.dimension
        held = tuple(i for i in range(d) if g.contains_element(RigidMotion.translation_by(0.37 * np.eye(d)[i])))
        assert g.translation_axes == held, name
        seen.add(held)
    assert {(1, 2), (2,), ()} <= seen  # the control: rows with a plane, a line and no translations
