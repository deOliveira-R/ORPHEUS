r"""The orbit stabiliser of a group with translations: :math:`U \rtimes (O(U) \times \mathrm{Stab}(K'))`.

``Realization.orbit_stabiliser`` answers the largest group that keeps every orbit of the group, the group an orbit
space is named by. A finite group is its own (a shift or none); a lattice, a shift or a pitch is refused as before. A
group with translations :math:`U` answers :math:`U \rtimes (O(U) \times \mathrm{Stab}(K'))`, with :math:`O(U)` one
reflection per axis of :math:`U` plus the rotation twists of :math:`U`'s plane or space, and
:math:`\mathrm{Stab}(K')` the orthogonal group of :math:`U^\perp` when the rotation axis lies in :math:`U` and
:math:`U^\perp` is a plane, else the linear parts of the representatives restricted to :math:`U^\perp`.

Four gates.

* THE SIX ROWS. Each of the six groups of ``group_of`` is its own stabiliser and the stabiliser is idempotent.
* FOUR HAND GROUPS, written from their twists and not read from the catalogue: SO(2)_x with U_yz and U_yz alone give
  the slab row; SO(2)_z with U_z gives the 1-D cylinder row; U_z alone gives the Cartesian 2-D row. Each stabiliser
  equals the row, is idempotent and contains its group.
* THE ORBIT LAW. For each hand group, each representative of the stabiliser composed with the rotation by 0, 0.7 and
  2.3 rad about the group's rotation axis maps a sampled point (``default_rng(7)``, standard normal) into the orbit of
  the point under the group, decided from the orbit invariants of the group (exact on :math:`U^\perp` for a finite
  :math:`K'`, the radius in :math:`U^\perp` when the rotation axis lies in :math:`U`, the axial coordinate and the
  radius otherwise). This is the gate that reddens a stabiliser TOO LARGE: the stabiliser of the rows is read by the
  equality above, which a too-small or a too-large answer both fail only if the row is the one the hand group has.
* THE BOUNDARY. :math:`C_3` about z with U_z has the stabiliser :math:`C_{3h} = C_3 \times \{1, \sigma_z\}`, which is
  neither a signed-permutation group nor a member of the two named families, so the door refuses it with a
  ``ValueError`` that names the oblique group (``SCOPE-BOUNDARY[oblique-group]``, #810).

First reds at the tree before the stabiliser reads translations: ``orbit_stabiliser`` raises on 3 of the 6 rows (the
slab, the 1-D cylinder and the Cartesian 2-D rows) and on the four hand groups; the rows that are finite groups answer
as they did. Mutations (reviewers, on a temporary copy): the orthogonal group of :math:`U` dropped from the answer
reddens the slab, Cartesian 2-D and 1-D cylinder rows and all four hand groups with the orbit law green; the
stabiliser taken to be :math:`O(U^\perp)` whatever :math:`K'` is reddens the orbit law on 3 of the 4 hand groups
(SO(2)_x with U_yz, U_yz alone and U_z alone; SO(2)_z with U_z is unaffected, its :math:`K'` is already :math:`O(2)`).
A mutation of what a named constructor computes must first call ``cache_clear()`` on the eleven constructors.

Interpreter class U.
"""
from __future__ import annotations

import numpy as np
import pytest

from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.spatial_group import group_of
from orpheus.geometry.symmetry import AxisRotation, FullRotation, Realization
from orpheus.geometry.transformation import RigidMotion
from tests.gates.geometry._group_population import no_lattice, skew, translations

_ME = "tests/gates/geometry/test_orbit_stabiliser_translations.py::"
_ROW_KEYS = (
    (CoordSystem.CARTESIAN, 1), (CoordSystem.CARTESIAN, 2), (CoordSystem.CARTESIAN, 3),
    (CoordSystem.CYLINDRICAL, 1), (CoordSystem.CYLINDRICAL, 2), (CoordSystem.SPHERICAL, 1),
)


def _hand(name: str) -> Realization:
    z = np.zeros(3)
    if name == "SO(2)_x with U_yz":
        return Realization.generated_by((), ((skew(0), z),) + translations(1, 2), no_lattice())
    if name == "U_yz alone":
        return Realization.generated_by((), translations(1, 2), no_lattice())
    if name == "SO(2)_z with U_z":
        return Realization.generated_by((), ((skew(2), z),) + translations(2), no_lattice())
    if name == "U_z alone":
        return Realization.generated_by((), translations(2), no_lattice())
    raise KeyError(name)


_HAND = {  # name -> the row it must answer
    "SO(2)_x with U_yz": (CoordSystem.CARTESIAN, 1),
    "U_yz alone": (CoordSystem.CARTESIAN, 1),
    "SO(2)_z with U_z": (CoordSystem.CYLINDRICAL, 1),
    "U_z alone": (CoordSystem.CARTESIAN, 2),
}


@pytest.mark.parametrize(("coord", "dimension"), _ROW_KEYS)
def test_a_row_of_the_catalogue_is_its_own_orbit_stabiliser(coord, dimension):
    g = group_of(coord, dimension)
    assert g.orbit_stabiliser == g


@pytest.mark.rests_on(_ME + "test_a_row_of_the_catalogue_is_its_own_orbit_stabiliser")
@pytest.mark.parametrize(("coord", "dimension"), _ROW_KEYS)
def test_the_orbit_stabiliser_of_a_row_is_idempotent(coord, dimension):
    st = group_of(coord, dimension).orbit_stabiliser
    assert st.orbit_stabiliser == st


@pytest.mark.parametrize("name", list(_HAND))
def test_a_hand_written_group_answers_its_row_and_contains_itself(name):
    g = _hand(name)
    st = g.orbit_stabiliser
    assert st == group_of(*_HAND[name])
    assert st.orbit_stabiliser == st
    assert st.contains(g)


def _same_orbit(g: Realization, x: np.ndarray, y: np.ndarray) -> bool:
    """Whether ``y`` is in the orbit of ``x`` under ``g``, from the orbit invariants of ``g``."""
    u = list(g.component.translations.axes)
    perp = [i for i in range(3) if i not in u]
    xs, ys = x[perp], y[perp]
    rot = g.component.rotation
    for m in g.representatives:
        z = m.linear[np.ix_(perp, perp)] @ xs
        if isinstance(rot, AxisRotation) and rot.axis in u:
            if np.isclose(np.linalg.norm(z), np.linalg.norm(ys)):
                return True
        elif isinstance(rot, AxisRotation):
            a = perp.index(rot.axis) if rot.axis in perp else None
            others = [i for i in range(len(perp)) if i != a]
            if a is not None and np.isclose(z[a], ys[a]) and np.isclose(np.linalg.norm(z[others]), np.linalg.norm(ys[others])):
                return True
        elif isinstance(rot, FullRotation):
            if np.isclose(np.linalg.norm(z), np.linalg.norm(ys)):
                return True
        elif np.allclose(z, ys):
            return True
    return False


@pytest.mark.rests_on(_ME + "test_a_hand_written_group_answers_its_row_and_contains_itself")
@pytest.mark.parametrize("name", list(_HAND))
def test_every_element_of_the_stabiliser_keeps_the_orbits_of_the_group(name):
    g = _hand(name)
    st = g.orbit_stabiliser
    rng = np.random.default_rng(7)
    rot = st.component.rotation
    bad = 0
    total = 0
    for m in st.representatives:
        for theta in (0.0, 0.7, 2.3):
            k = m
            if isinstance(rot, AxisRotation):
                turn = RigidMotion.rotation_about_axis(axis=np.eye(3)[rot.axis], angle=theta).linear
                k = RigidMotion(turn @ m.linear, m.translation)
            x = rng.normal(size=3)
            total += 1
            if not _same_orbit(g, x, k.linear @ x + k.translation):
                bad += 1
    assert total > 0
    assert bad == 0, f"{bad} of {total} images leave the orbit of the sampled point"


def test_a_cyclic_group_with_a_translation_along_its_axis_is_refused_as_an_oblique_group():
    c3 = RigidMotion(RigidMotion.rotation_about_axis(axis=[0, 0, 1.0], angle=2 * np.pi / 3).linear)
    g = Realization.generated_by((c3,), translations(2), no_lattice())
    with pytest.raises(ValueError, match="order 6"):
        g.orbit_stabiliser


def test_an_off_origin_mirror_is_its_own_orbit_stabiliser():
    """A finite group answers itself before the shift is asked: the mirror at x = 1/2 has a shift and is finite."""
    g = Realization.generated_by((RigidMotion(np.diag([-1.0, 1.0, 1.0]), (1.0, 0.0, 0.0)),), (), no_lattice())
    assert g.is_finite
    assert g.orbit_stabiliser == g


def _screw_with_its_normal_plane() -> Realization:
    """The screw about z of pitch 1 with every translation of the plane normal to z: a transitive group, the one kind of
    screw the constructor admits (a screw without that plane is not polar, and a pitch along a translation axis reduces
    to none)."""
    z = np.zeros((3, 3))
    e = np.eye(3)
    return Realization.generated_by((), ((skew(2), e[2]), (z, e[0]), (z, e[1])), no_lattice())


def test_a_screw_is_not_its_linear_part_with_its_translations():
    """A pitch moves the origin off the translations, so the screw is not ``U x| lin(G)``: its name is not that of SO(2)_z
    with the same translations, whose orbits are planes while the screw's one orbit is the whole space. Mutation: the
    pitch arm of ``is_linear_modulo_translations`` dropped gives both groups one name."""
    screw = _screw_with_its_normal_plane()
    planar = Realization.generated_by((), ((skew(2), np.zeros(3)),) + translations(0, 1), no_lattice())
    assert screw != planar
    assert planar.is_linear_modulo_translations and not screw.is_linear_modulo_translations
    assert screw.name != planar.name
    with pytest.raises(NotImplementedError, match="a pitch"):
        screw.orbit_stabiliser


@pytest.mark.parametrize("step", [1.0, float(np.sqrt(2.0))])
def test_the_generators_of_a_translation_are_not_all_periodic_at_one_step(step):
    """The powers of one translation are a lattice, so a set periodic at its step is carried onto itself by them and not by
    the group. For each step the generators use, some generator along z is no multiple of it, on the translations along z
    and on the screw. Mutation: one step per twist."""
    for group in (Realization.generated_by((), translations(2), no_lattice()), _screw_with_its_normal_plane()):
        along = [float(m.translation[2]) for m in group.component_generators if m.translation[2] != 0.0]
        assert any(np.isclose(x / step, round(x / step)) for x in along)  # the step is one of them
        assert any(not np.isclose(x / step, round(x / step)) for x in along)
