"""G7m: the domain and the structured geometry agree member by member while the two builders exist.

Regression by design: it pins the two spellings of one 1-D domain against each other (the eight factories of the same name,
and the two deck admissions) and retires with ``StructuredGeometry`` at U7b, its invariant carried by G7i. The successor
table it reads, one row per member a production reader of ``StructuredGeometry`` asks:

==================  =====================================================================
``breakpoints``     ``regions.factors[0].breakpoints``
``mat_ids``         ``materials``
``face_roles``      ``roles`` in the order of ``faces`` (a factory's positional ``face_roles`` is its ``roles`` keyed by face)
``boundary_points`` ``box.position(face)`` for each face
``tags``            the ``int`` roles
``measure(edges)``  ``quotient.orbit_volume.cell_measures(edges)``
``coord``           ``coord_of(quotient.by)`` (the factories' word; no property of the domain)
``symmetry``        ``symmetry.elements`` and ``face_permutation`` of each
==================  =====================================================================
"""
from __future__ import annotations

import numpy as np
import pytest


def _factory_cases():
    from orpheus.geometry.coord import CoordSystem as C
    from orpheus.geometry.deck import MirrorDeck as M, TranslationDeck as T
    from orpheus.geometry.face import Face

    low, high = Face(0, -1), Face(0, +1)

    return (
        ("slab", (), dict(breakpoints=(0.0, 0.7, 2.1), mat_ids=(0, 1), left=0, right=1)),
        ("slab", (), dict(breakpoints=(0.0, 1.0, 3.0, 4.0), mat_ids=(0, 1, 0), left=M(), right=M())),
        ("slab", (), dict(breakpoints=(0.1, 0.4), mat_ids=(3,), left=T(), right=T())),
        ("cylinder", (), dict(breakpoints=(0.0, 0.41, 0.475, 0.71), mat_ids=(2, 1, 0), outer=0)),
        ("cylinder", (), dict(breakpoints=(0.3, 0.41, 0.71), mat_ids=(1, 0), outer=0, inner=1)),
        ("sphere", (), dict(breakpoints=(0.0, 0.5, 1.7), mat_ids=(1, 0), outer=0)),
        ("sphere", (), dict(breakpoints=(0.2, 1.7), mat_ids=(0,), outer=1, inner=0)),
        ("uniform_boundary", (C.SPHERICAL, (0.0, 1.0, 2.0), (0, 1), 0), {}),
        ("uniform_boundary", (C.CARTESIAN, (0.0, 1.0, 2.0), (0, 0), M()), {}),
        ("uniform_boundary", (C.CYLINDRICAL, (0.5, 1.0), (0,), 2), {}),
        ("from_homogeneous", (2.0, M()), {}),
        ("from_homogeneous", (1.5, 0), {}),
        ("from_thicknesses", (), dict(coord=C.CARTESIAN, thicknesses=(0.9, 0.2, 0.7), mat_ids=(2, 1, 0), face_roles=(M(), 0)),
         dict(roles={low: M(), high: 0})),
        ("from_thicknesses", (), dict(coord=C.SPHERICAL, thicknesses=(0.5, 0.25), mat_ids=(0, 1), face_roles=(0,)),
         dict(roles={high: 0})),
        ("from_thicknesses", (), dict(coord=C.CYLINDRICAL, thicknesses=(0.5, 0.25), mat_ids=(0, 1), face_roles=(1, 0), r_0=0.1),
         dict(roles={low: 1, high: 0})),
        ("wigner_seitz_pin_cell", (), {}),
        ("wigner_seitz_pin_cell", (), dict(r_fuel=0.41, r_clad=0.475, pitch=1.26)),
        ("pwr_slab_half_cell", (), {}),
    )


#: Each case is (factory, args, the old keyword arguments, the domain's roles keyed by face where the old factory takes a
#: positional ``face_roles``, else None): the parity gate spells both forms.
_CASES = tuple(c if len(c) == 4 else (*c, None) for c in _factory_cases())


@pytest.mark.foundation
@pytest.mark.parametrize("name,args,kwargs,keyed", _CASES, ids=[f"{c[0]}-{i}" for i, c in enumerate(_CASES)])
def test_g7m_the_eight_factories_agree_member_by_member(name, args, kwargs, keyed) -> None:
    """Every member of the successor table equal, bitwise (floats by bytes, motions by their arrays)."""
    from orpheus.geometry.coord import CoordSystem
    from orpheus.geometry.domain import Domain
    from orpheus.geometry.spatial_group import coord_of
    from orpheus.geometry.structured_geometry import StructuredGeometry

    old = getattr(StructuredGeometry, name)(*args, **kwargs)
    new_kwargs = kwargs if keyed is None else {k: v for k, v in kwargs.items() if k != "face_roles"} | keyed
    new = getattr(Domain, name)(*args, **new_kwargs)
    breakpoints = new.regions.factors[0].breakpoints
    assert breakpoints == tuple(old.breakpoints)
    assert np.asarray(breakpoints).tobytes() == np.asarray(old.breakpoints).tobytes()
    assert new.materials == tuple(old.mat_ids)
    assert tuple(new.roles[f] for f in new.faces) == tuple(old.face_roles)
    assert tuple(new.box.position(f) for f in new.faces) == tuple(old.boundary_points)
    assert frozenset(r for r in new.roles.values() if isinstance(r, int)) == old.tags
    assert coord_of(new.quotient.by) is old.coord
    assert ("xmin" in [f.name for f in new.faces] and old.coord is not CoordSystem.CARTESIAN) == old.is_hollow
    edges = np.linspace(breakpoints[0], breakpoints[-1], 9)
    assert new.quotient.orbit_volume.cell_measures(edges).tobytes() == np.asarray(old.measure(edges), dtype=float).tobytes()

    def motions(elements):
        return {(np.asarray(m.linear).tobytes(), np.asarray(m.translation).tobytes()) for m in elements}

    assert motions(new.symmetry.elements) == motions(e.motion for e in old.symmetry.elements)
    mine = {tuple(sorted((k.name, v.name) for k, v in new.face_permutation(m).items())) for m in new.symmetry.elements}
    assert mine == {tuple(sorted(e.faces.items())) for e in old.symmetry.elements}


@pytest.mark.foundation
def test_g7m_the_two_deck_admissions_agree_on_every_face_of_the_six_rows() -> None:
    """``Weyl.is_normalised_by`` of the deck's motion against ``admitted_decks``, for each deck kind on each face of a box of
    each of the six rows of ``group_of``'s table (the box off every wall, so every face of the box is a face of the domain):
    the domain builds exactly where the old admission admits."""
    from orpheus.geometry.coord import CoordSystem as C
    from orpheus.geometry.deck import DeckError, MirrorDeck, TranslationDeck, admitted_decks
    from orpheus.geometry.domain import Domain
    from orpheus.geometry.face import Face
    from orpheus.geometry.manifold import RealSpace
    from orpheus.geometry.region_partition import Bounded, Box, Level, LevelCuts, RegionPartition
    from orpheus.geometry.spatial_group import group_of
    from orpheus.values.content import FrozenMapping

    rows = [(C.CARTESIAN, 1), (C.CARTESIAN, 2), (C.CARTESIAN, 3), (C.CYLINDRICAL, 1), (C.CYLINDRICAL, 2), (C.SPHERICAL, 1)]
    checked = 0
    for coord, k in rows:
        quotient = RealSpace(3).quotient(group_of(coord, k))
        lower, upper = (0.5,) * k, (1.5,) * k
        regions = RegionPartition(tuple(LevelCuts(Level.axis(a), (), Bounded(0.5), Bounded(1.5)) for a in range(k)), Box(lower, upper))
        faces = [Face(a, s) for a in range(k) for s in (-1, +1)]
        for face in faces:
            for deck in (MirrorDeck, TranslationDeck):
                roles = {f: 0 for f in faces}
                roles[face] = deck()
                if deck is TranslationDeck:
                    roles[face.opposite] = deck()
                try:
                    Domain(quotient, regions, (0,), FrozenMapping(roles))
                    built = True
                except DeckError:
                    built = False
                assert built == (deck in admitted_decks(coord, face.axis)), (coord, k, face.name, deck.__name__)
                checked += 1
    assert checked == 2 * 2 * (1 + 2 + 3 + 1 + 2 + 1)
