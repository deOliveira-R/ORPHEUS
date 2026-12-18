r"""Content identity of the geometry layer: ``StructuredGeometry``, its decks, rigid motions, partitions and colouring
symmetry (#405 P1 step 5).

Spec: ``.claude/plans/reference_p1_spec.md`` §1.5, the geometry legs of S5.2 and S5.3. The encoder and the mixin are
gated in ``tests/gates/values/test_content_identity.py``.

The law rows of the original file (``BC``, the boundary laws, their parts, the law algebra, the contentless source of S5.5, and the S5.4 NaN and non-real-parameter refusals of those types)
retired with ``orpheus/geometry/boundary/`` in WF2.4 of the wave-2 carve: their subject types no longer exist. Their successors
are values of the transport layer (``WallCondition`` and its network), gated in ``tests/gates/transport/``.
"""

from __future__ import annotations

from fractions import Fraction

import numpy as np
import pytest

from orpheus.geometry import CoordSystem, StructuredGeometry
from orpheus.geometry.manifold import RealSpace
from orpheus.geometry.spatial_group import group_of
from orpheus.geometry.chord import ConcentricPartition
from orpheus.geometry.colouring import ColouringSymmetry, FaceIsometry, UncomputedSymmetries
from orpheus.geometry.deck import MirrorDeck, TranslationDeck
from orpheus.geometry.domain import Domain
from orpheus.geometry.face import Face
from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition, Unbounded
from orpheus.geometry.symmetry import CoordinateSubspace, Lattice, Realization
from orpheus.geometry.transformation import RigidMotion
from orpheus.values.content import FrozenMapping, content_digest, encode_exact
from tests.gates._content_identity_helpers import (
    Entry,
    check_equal_pair,
    check_perturbation,
    check_pickle,
    check_population,
    leg,
    pair_ids,
    param_id,
    perturbation_ids,
    require,
)

pytestmark = pytest.mark.foundation

_HERE = "tests/gates/geometry/test_content_identity_geometry.py"
_ENCODER = "tests/gates/values/test_content_identity.py"
_S51 = f"{_ENCODER}::test_s5_1_digests_and_hashes_are_seed_stable"

_SPH, _CYL = CoordSystem.SPHERICAL, CoordSystem.CYLINDRICAL


def _geometry(**over) -> StructuredGeometry:
    """A hollow sphere, two intervals, the tags 1 (inner) and 0 (outer)."""
    kw = dict(
        coord=_SPH, breakpoints=(0.5, 1.0, 2.0), mat_ids=(0, 1),
        face_roles=(1, 0),
    )
    kw.update(over)
    return StructuredGeometry(**kw)  # type: ignore[arg-type]  # kwargs assembled for the perturbation table


# ── The roster ──────────────────────────────────────────────────────────────

_GEOMETRY = Entry(
    cls=StructuredGeometry, base=_geometry,
    parts=("coord", "breakpoints", "mat_ids", "face_roles"),
    perturb={
        "coord": (leg("cylinder", lambda: _geometry(coord=_CYL)),),
        "breakpoints": (
            leg("an interior breakpoint", lambda: _geometry(breakpoints=(0.5, 1.5, 2.0))),
            leg("the outer breakpoint one ulp", lambda: _geometry(breakpoints=(0.5, 1.0, float(np.nextafter(2.0, 3.0))))),
        ),
        "mat_ids": (leg("a material id", lambda: _geometry(mat_ids=(0, 2))),),
        "face_roles": (
            leg("the inner tag", lambda: _geometry(face_roles=(2, 0))),
            leg("the outer tag", lambda: _geometry(face_roles=(1, 3))),
            leg("the tags swapped between the faces", lambda: _geometry(face_roles=(0, 1))),
        ),
    },
    pairs=(
        ("two builds", _geometry, _geometry),
        ("int breakpoints", _geometry, lambda: _geometry(breakpoints=(0.5, 1, 2))),
        ("a numpy-integer tag vs an int tag", _geometry, lambda: _geometry(face_roles=(np.int64(1), np.int64(0)))),
    ),
)

# ── C1 (#405 P3 step 2c): paste into tests/gates/geometry/test_content_identity_geometry.py ──────────────────────
# Imports to add: from orpheus.geometry.manifold import RealSpace; from orpheus.geometry.chord import ConcentricPartition;
#                 from orpheus.geometry.transformation import RigidMotion; from orpheus.values.content import encode_exact
# and the two entries appended to ROSTER: (..., _GEOMETRY, _RIGID_MOTION, _PARTITION).

_Q90 = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])            # a quarter turn about z, exact


def _motion(**over) -> RigidMotion:
    kw = dict(linear=_Q90, translation=np.array([0.5, -0.25, 1.0]))
    kw.update(over)
    return RigidMotion(**kw)  # type: ignore[arg-type]  # kwargs assembled for the perturbation table


_RIGID_MOTION = Entry(
    cls=RigidMotion, base=_motion, parts=("linear", "translation"),
    perturb={
        "linear": (
            leg("a reflection for the turn", lambda: _motion(linear=np.diag([1.0, 1.0, -1.0]))),
            leg("the other quarter turn", lambda: _motion(linear=_Q90.T)),
        ),
        "translation": (
            leg("one component one ulp", lambda: _motion(translation=np.array([0.5, -0.25, float(np.nextafter(1.0, 2.0))]))),
            leg("components swapped", lambda: _motion(translation=np.array([-0.25, 0.5, 1.0]))),
        ),
    },
    pairs=(
        ("two builds", _motion, _motion),
        ("int arrays", _motion, lambda: _motion(linear=_Q90.astype(int), translation=np.array([0.5, -0.25, 1]))),
        ("signed zero in the translation", lambda: _motion(translation=np.array([-0.0, 0.0, 0.0])),
         lambda: _motion(translation=np.zeros(3))),
        ("the identity, named and built", lambda: RigidMotion.identity(3), lambda: RigidMotion(np.eye(3))),
        ("an omitted translation is the zero one", lambda: RigidMotion(_Q90), lambda: RigidMotion(_Q90, np.zeros(3))),
    ),
)


def _partition(**over) -> ConcentricPartition:
    """The base partition through its one door ``of`` (U6: the fields are the orbit space, the level cut and the pose; the
    door poses the coordinate word as the orbit space, so a perturbation of the word is a perturbation of ``quotient``,
    and ``breakpoints`` is read off the level cut, so a perturbation of the breakpoints is a perturbation of ``levels``)."""
    kw = dict(coord=_SPH, breakpoints=(0.0, 0.5, 1.5, 2.0), pose=RigidMotion.translation_by(np.array([0.0, 0.0, 1.0])))
    kw.update(over)
    return ConcentricPartition.of(kw["coord"], kw["breakpoints"], kw["pose"])  # type: ignore[arg-type]


_PARTITION = Entry(
    cls=ConcentricPartition, base=_partition, parts=("quotient", "levels", "pose"),
    perturb={
        "quotient": (leg("cylinder", lambda: _partition(coord=_CYL)),),
        "levels": (
            leg("an interior breakpoint", lambda: _partition(breakpoints=(0.0, 0.6, 1.5, 2.0))),
            leg("the outer breakpoint one ulp", lambda: _partition(breakpoints=(0.0, 0.5, 1.5, float(np.nextafter(2.0, 3.0))))),
        ),
        "pose": (leg("the identity pose", lambda: _partition(pose=RigidMotion.identity(3))),),
    },
    pairs=(
        ("two builds", _partition, _partition),
        ("int breakpoints", _partition, lambda: _partition(breakpoints=(0, 0.5, 1.5, 2))),
        ("a list of breakpoints", _partition, lambda: _partition(breakpoints=[0.0, 0.5, 1.5, 2.0])),
        ("the default pose is the identity", lambda: ConcentricPartition.of(_SPH, (0.0, 1.0)),
         lambda: ConcentricPartition.of(_SPH, (0.0, 1.0), RigidMotion.identity(3))),
        ("of a geometry vs built", lambda: ConcentricPartition.of(_geometry().coord, _geometry().breakpoints),
         lambda: ConcentricPartition.of(_SPH, (0.5, 1.0, 2.0))),
    ),
)


# ── Wave 2, unit L1: the decks and the colouring symmetry (``wave2_boundary_carve.md`` §5.0, §5.1 gate 10) ─────────
# A deck has no field (the face supplies the plane and the partner), so the two decks are parts-free entries;
# they are distinct values by TYPE (``test_deck.py::test_a_deck_is_its_type_and_has_no_field``).

_MIRROR_DECK = Entry(
    cls=MirrorDeck, base=MirrorDeck, parts=(), perturb={},
    pairs=(("two builds", MirrorDeck, MirrorDeck),),
)
_TRANSLATION_DECK = Entry(
    cls=TranslationDeck, base=TranslationDeck, parts=(), perturb={},
    pairs=(("two builds", TranslationDeck, TranslationDeck),),
)


def _swap(left: str = Face(0, -1), right: str = Face(0, +1)) -> FrozenMapping:
    return FrozenMapping({left: right, right: left})


def _face_isometry(**over) -> FaceIsometry:
    """The mirror ``x -> 3 - x`` of a slab ``[0, 3]`` and the permutation it induces on the end faces."""
    kw = dict(motion=RigidMotion.reflection(normal=np.array([1.0]), offset=1.5), faces=_swap())
    kw.update(over)
    return FaceIsometry(**kw)  # type: ignore[arg-type]  # kwargs assembled for the perturbation table


_FACE_ISOMETRY = Entry(
    cls=FaceIsometry, base=_face_isometry, parts=("motion", "faces"),
    perturb={
        "motion": (
            leg("the plane moved one ulp", lambda: _face_isometry(
                motion=RigidMotion.reflection(normal=np.array([1.0]), offset=float(np.nextafter(1.5, 2.0))))),
            leg("a translation for the reflection", lambda: _face_isometry(motion=RigidMotion.translation_by(np.array([3.0])))),
        ),
        "faces": (
            leg("the identity permutation", lambda: _face_isometry(faces=FrozenMapping({Face(0, -1): Face(0, -1), Face(0, +1): Face(0, +1)}))),
            leg("another axis", lambda: _face_isometry(faces=_swap(Face(1, -1), Face(1, +1)))),
        ),
    },
    pairs=(
        ("two builds", _face_isometry, _face_isometry),
        ("the permutation's insertion order", _face_isometry,
         lambda: _face_isometry(faces=FrozenMapping({Face(0, +1): Face(0, -1), Face(0, -1): Face(0, +1)}))),
    ),
)


def _identity_element() -> FaceIsometry:
    return FaceIsometry(RigidMotion.identity(1), FrozenMapping({Face(0, -1): Face(0, -1), Face(0, +1): Face(0, +1)}))


def _colouring(**over) -> ColouringSymmetry:
    kw = dict(elements=(_identity_element(), _face_isometry()))
    kw.update(over)
    return ColouringSymmetry(**kw)  # type: ignore[arg-type]  # kwargs assembled for the perturbation table


_COLOURING_SYMMETRY = Entry(
    cls=ColouringSymmetry, base=_colouring, parts=("elements",),
    perturb={
        "elements": (
            leg("the identity alone", lambda: _colouring(elements=(_identity_element(),))),
            leg("another mirror", lambda: _colouring(elements=(_identity_element(), _face_isometry(
                motion=RigidMotion.reflection(normal=np.array([1.0]), offset=2.0))))),
        ),
    },
    pairs=(("two builds", _colouring, _colouring),),
)
_UNCOMPUTED_SYMMETRIES = Entry(
    cls=UncomputedSymmetries, base=lambda: UncomputedSymmetries("Mesh2D"), parts=("carrier",),
    perturb={"carrier": (leg("another carrier", lambda: UncomputedSymmetries("Mesh3D")),)},
    pairs=(("two builds", lambda: UncomputedSymmetries("Mesh2D"), lambda: UncomputedSymmetries("Mesh2D")),),
)


# ── The region partition (``geometry/region_partition.py``) ─────────────────────────────────────────────────────────

def _box(**over) -> Box:
    kw = dict(lower=(0.0, 0.0), upper=(2.0, 3.0))
    kw.update(over)
    return Box(**kw)  # type: ignore[arg-type]


def _level(**over) -> Level:
    kw = dict(axes=(0, 1), centre=(1.0, 1.5))
    kw.update(over)
    return Level(**kw)  # type: ignore[arg-type]


def _cuts(**over) -> LevelCuts:
    kw = dict(level=Level.axis(0), cuts=(0.5, 1.0), lower=Bounded(0.0), upper=Bounded(2.0))
    kw.update(over)
    return LevelCuts(**kw)  # type: ignore[arg-type]


def _region_partition(**over) -> RegionPartition:
    kw = dict(factors=(_cuts(), LevelCuts(Level.axis(1), (1.0,), Unbounded(), Unbounded())), box=_box())
    kw.update(over)
    return RegionPartition(**kw)  # type: ignore[arg-type]


_BOX = Entry(
    cls=Box, base=_box, parts=("lower", "upper"),
    perturb={
        "lower": (leg("a lower corner", lambda: _box(lower=(0.5, 0.0))),),
        "upper": (leg("an upper corner", lambda: _box(upper=(2.0, 3.5))),),
    },
    pairs=(("two builds", _box, _box), ("lists of corners", _box, lambda: _box(lower=[0, 0], upper=[2, 3]))),
)
_LEVEL = Entry(
    cls=Level, base=_level, parts=("axes", "centre"),
    perturb={
        "axes": (leg("the axes", lambda: _level(axes=(0, 2))),),
        "centre": (leg("the centre", lambda: _level(centre=(1.0, 1.6))),),
    },
    pairs=(("two builds", _level, _level), ("radial against its constructor", _level, lambda: Level.radial((0, 1), (1.0, 1.5)))),
)
_BOUNDED = Entry(
    cls=Bounded, base=lambda: Bounded(1.0), parts=("value",),
    perturb={"value": (leg("the value", lambda: Bounded(1.5)), leg("one ulp", lambda: Bounded(float(np.nextafter(1.0, 2.0)))))},
    pairs=(("an int", lambda: Bounded(1.0), lambda: Bounded(1)),),
)
_UNBOUNDED = Entry(
    cls=Unbounded, base=Unbounded, parts=(), perturb={},
    pairs=(("two builds", Unbounded, Unbounded),),
)
_LEVEL_CUTS = Entry(
    cls=LevelCuts, base=_cuts, parts=("level", "cuts", "lower", "upper"),
    perturb={
        "level": (leg("another axis", lambda: _cuts(level=Level.axis(1))),),
        "cuts": (leg("a cut", lambda: _cuts(cuts=(0.5, 1.5))),),
        "lower": (leg("an unbounded end", lambda: _cuts(lower=Unbounded())), leg("another value", lambda: _cuts(lower=Bounded(-1.0)))),
        "upper": (leg("an unbounded end", lambda: _cuts(upper=Unbounded())), leg("another value", lambda: _cuts(upper=Bounded(3.0)))),
    },
    pairs=(("two builds", _cuts, _cuts), ("a list of cuts", _cuts, lambda: _cuts(cuts=[0.5, 1.0]))),
)
_REGION_PARTITION = Entry(
    cls=RegionPartition, base=_region_partition, parts=("factors", "box"),
    perturb={
        "factors": (leg("a cut of the second factor", lambda: _region_partition(
            factors=(_cuts(), LevelCuts(Level.axis(1), (1.5,), Unbounded(), Unbounded())))),),
        "box": (leg("a wider box on the unbounded axis", lambda: _region_partition(box=_box(upper=(2.0, 4.0)))),),
    },
    pairs=(("two builds", _region_partition, _region_partition),),
)


def _subspace(**over) -> CoordinateSubspace:
    kw = dict(ambient=3, axes=(0, 2))
    kw.update(over)
    return CoordinateSubspace(**kw)  # type: ignore[arg-type]


_COORDINATE_SUBSPACE = Entry(
    cls=CoordinateSubspace, base=_subspace, parts=("ambient", "axes"),
    perturb={
        "ambient": (leg("one more dimension", lambda: _subspace(ambient=4)),),
        "axes": (leg("another axis", lambda: _subspace(axes=(0, 1))), leg("one axis fewer", lambda: _subspace(axes=(0,)))),
    },
    pairs=(("two builds", _subspace, _subspace), ("numpy-integer axes", _subspace, lambda: _subspace(axes=(np.int64(0), np.int64(2))))),
)


def _lattice(**over) -> Lattice:
    kw = dict(axes=CoordinateSubspace(3, (0,)), lengths=(2.0,))
    kw.update(over)
    return Lattice(**kw)  # type: ignore[arg-type]


_LATTICE = Entry(
    cls=Lattice, base=_lattice, parts=("axes", "lengths"),
    perturb={
        "axes": (leg("another axis", lambda: _lattice(axes=CoordinateSubspace(3, (1,)))),),
        "lengths": (
            leg("another length", lambda: _lattice(lengths=(2.5,))),
            leg("one ulp", lambda: _lattice(lengths=(float(np.nextafter(2.0, 3.0)),))),
            leg("a length no double holds", lambda: _lattice(lengths=(Fraction(2) + Fraction(1, 3),))),
        ),
    },
    pairs=(
        ("two builds", _lattice, _lattice), ("an int length", _lattice, lambda: _lattice(lengths=(2,))),
        ("a Fraction that is a double", _lattice, lambda: _lattice(lengths=(Fraction(2),))),
    ),
)


def _skew_axis(a: int) -> np.ndarray:
    x, y, z = np.eye(3)[a]
    return np.array([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]])


def _group(*, d: int = 3, shift: float = 0.5, length: float = 2.0, twists: tuple = ()) -> Realization:
    """The mirror about x with a shift along its normal, repeated along x by a lattice: a finite part, a lattice and, by ``twists``, a continuous part."""
    sigma = RigidMotion(np.diag([-1.0] + [1.0] * (d - 1)), np.array([shift] + [0.0] * (d - 1)))
    return Realization.generated_by((sigma,), twists, Lattice(CoordinateSubspace(d, (0,)), (length,)))


_REALIZATION = Entry(
    cls=Realization, base=_group, parts=("dimension", "translations", "rotation", "lattice", "finite"),
    perturb={
        "dimension": (leg("the plane", lambda: _group(d=2), "finite"),),
        "translations": (leg("a translation along y", lambda: _group(twists=((np.zeros((3, 3)), np.array([0.0, 1.0, 0.0])),))),),
        "rotation": (leg("a turn about the lattice axis", lambda: _group(twists=((_skew_axis(0), np.zeros(3)),))),),
        "lattice": (
            leg("another length", lambda: _group(length=3.0)),
            leg("one ulp", lambda: _group(length=float(np.nextafter(2.0, 3.0)))),
        ),
        "finite": (leg("another shift", lambda: _group(shift=0.25)), leg("the shift one ulp", lambda: _group(shift=float(np.nextafter(0.5, 1.0))))),
    },
    pairs=(
        ("two builds", _group, _group),
        ("a shift repeated by the lattice", _group, lambda: _group(shift=2.5)),
        ("a second mirror a lattice length away", _group, lambda: Realization.generated_by(
            (RigidMotion(np.diag([-1.0, 1.0, 1.0]), np.array([0.5, 0.0, 0.0])), RigidMotion(np.diag([-1.0, 1.0, 1.0]), np.array([2.5, 0.0, 0.0]))),
            (), Lattice(CoordinateSubspace(3, (0,)), (2.0,)))),
    ),
    fields_are_parts=False,
)


def _domain(**over) -> Domain:
    kw = dict(
        quotient=RealSpace(3).quotient(group_of(CoordSystem.CARTESIAN, 1)),
        regions=RegionPartition((LevelCuts(Level.axis(0), (1.0,), Bounded(0.5), Bounded(2.0)),), Box((0.5,), (2.0,))),
        materials=(0, 1), roles=FrozenMapping({Face(0, -1): 0, Face(0, 1): 1}),
    )
    kw.update(over)
    return Domain(**kw)  # type: ignore[arg-type]


_DOMAIN = Entry(
    cls=Domain, base=_domain, parts=("quotient", "regions", "materials", "roles"),
    perturb={
        "quotient": (leg("the hollow cylinder's orbit space", lambda: _domain(quotient=RealSpace(3).quotient(group_of(CoordSystem.CYLINDRICAL, 1)))),),
        "regions": (
            leg("a cut", lambda: _domain(regions=RegionPartition((LevelCuts(Level.axis(0), (1.25,), Bounded(0.5), Bounded(2.0)),), Box((0.5,), (2.0,))))),
            leg("the box", lambda: _domain(regions=RegionPartition((LevelCuts(Level.axis(0), (1.0,), Bounded(0.5), Bounded(2.5)),), Box((0.5,), (2.5,))))),
        ),
        "materials": (leg("swapped", lambda: _domain(materials=(1, 0))),),
        "roles": (
            leg("a tag", lambda: _domain(roles=FrozenMapping({Face(0, -1): 2, Face(0, 1): 1}))),
            leg("a deck for a tag", lambda: _domain(roles=FrozenMapping({Face(0, -1): 0, Face(0, 1): MirrorDeck()}))),
            leg("swapped between faces", lambda: _domain(roles=FrozenMapping({Face(0, -1): 1, Face(0, 1): 0}))),
        ),
    },
    pairs=(
        ("two builds", _domain, _domain),
        ("the roles in another order", _domain, lambda: _domain(roles=FrozenMapping({Face(0, 1): 1, Face(0, -1): 0}))),
        ("the factory", _domain, lambda: Domain.slab((0.5, 1.0, 2.0), (0, 1), left=0, right=1)),
        ("numpy material ids", _domain, lambda: _domain(materials=np.array([0, 1]))),
    ),
)

ROSTER: tuple[Entry, ...] = (
    _GEOMETRY, _RIGID_MOTION, _PARTITION,
    _BOX, _LEVEL, _BOUNDED, _UNBOUNDED, _LEVEL_CUTS, _REGION_PARTITION,
    _MIRROR_DECK, _TRANSLATION_DECK, _FACE_ISOMETRY, _COLOURING_SYMMETRY, _UNCOMPUTED_SYMMETRIES,
    _COORDINATE_SUBSPACE, _LATTICE, _REALIZATION, _DOMAIN,
)


# ── S5.3 ─────────────────────────────────────────────────────────────────────


@pytest.mark.rests_on(_S51)
@pytest.mark.parametrize("entry", ROSTER, ids=lambda e: e.id)
def test_s5_3_population(entry: Entry) -> None:
    check_population(entry)


@pytest.mark.rests_on(f"{_HERE}::test_s5_3_population")
@pytest.mark.parametrize(
    "entry,part,the_leg",
    [pytest.param(e, p, l, id=param_id(e.id, p, l[0])) for e, p, l in perturbation_ids(ROSTER)],
)
def test_s5_3_a_moved_part_moves_the_digest(entry: Entry, part: str, the_leg) -> None:
    check_perturbation(entry, part, the_leg)


# ── S5.2 ─────────────────────────────────────────────────────────────────────


@pytest.mark.rests_on(_S51)
@pytest.mark.parametrize(
    "entry,pair", [pytest.param(e, p, id=param_id(e.id, p[0])) for e, p in pair_ids(ROSTER)]
)
def test_s5_2_equal_content_is_one_value(entry: Entry, pair) -> None:
    """First red with the encoder present: every ``BC`` pair, and the geometry
    pairs, raise ``TypeError: unhashable type: 'dict'`` at ``hash``."""
    check_equal_pair(entry, pair)


@pytest.mark.rests_on(_S51)
@pytest.mark.parametrize("entry", [e for e in ROSTER if e.pickles], ids=lambda e: e.id)
def test_s5_2_pickle_round_trip(entry: Entry) -> None:
    check_pickle(entry)
