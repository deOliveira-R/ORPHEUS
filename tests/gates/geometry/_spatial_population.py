r"""The population of the spatial quotient law, written down: the 37 groups the law admits, each by the generators that
spell it, and the rule that derives them.

The rule (:func:`derived_groups`): every group spanned by up to three of the nine signed-permutation generators of
:data:`GENERATORS`, one of the five rotation kinds of :data:`ROTATIONS` and one of the eight coordinate translation sets,
deduplicated by group equality, then kept when it is its own orbit stabiliser and
:meth:`Section.of <orpheus.geometry.spatial_group.Section.of>` answers.  Deriving it costs about 70 s
(``Realization.generated_by`` over the 5399 candidates), so the files that read the groups read the table
(:func:`tabled_groups`, 37 constructions), and one gate, ``test_spatial_quotient_law.py::test_the_rule_derives_the_table``,
derives the population and holds it equal to the table as a set, both ways.

Each row is ``(name, generators, rotation, translation axes)``: the group's own name, the keys of :data:`GENERATORS` and
:data:`ROTATIONS` of the first spelling the rule meets, and the translated coordinate axes.  The name is checked against
the built group's, so a row spelled wrong is refused where it is read.
"""

from __future__ import annotations

import functools
import itertools

import numpy as np

from orpheus.geometry.spatial_group import Section, _skew
from orpheus.geometry.symmetry import CoordinateSubspace, Lattice, Realization
from orpheus.geometry.transformation import RigidMotion

NONE = Lattice(CoordinateSubspace(3, ()), ())
_E = np.eye(3)


def _diag(*s: float) -> RigidMotion:
    return RigidMotion(np.diag(np.array(s, dtype=float)))


def _perm(p: "tuple[int, ...]", s: "tuple[int, ...]" = (1, 1, 1)) -> RigidMotion:
    M = np.zeros((3, 3))
    for i, j in enumerate(p):
        M[i, j] = s[i]
    return RigidMotion(M)


GENERATORS = {
    "sx": _diag(-1, 1, 1), "sy": _diag(1, -1, 1), "sz": _diag(1, 1, -1),
    "C2x": _diag(1, -1, -1), "C2y": _diag(-1, 1, -1), "C2z": _diag(-1, -1, 1), "inv": _diag(-1, -1, -1),
    "C4z": _perm((1, 0, 2), (-1, 1, 1)), "sxy": _perm((1, 0, 2)),
}
ROTATIONS = {
    "none": [], "rx": [(_skew(_E[0]), np.zeros(3))], "ry": [(_skew(_E[1]), np.zeros(3))],
    "rz": [(_skew(_E[2]), np.zeros(3))], "full": [(_skew(_E[i]), np.zeros(3)) for i in range(3)],
}

#: The 37 admitted groups: (name, generators, rotation, translation axes).
TABLE = (
    ('Trivial', (), 'none', ()),
    ('sigma_x', ('sx',), 'none', ()),
    ('T_x:sigma_x', ('sx',), 'none', (0,)),
    ('O2_y', ('sx',), 'ry', ()),
    ('T_xz:O2_y', ('sx',), 'ry', (0, 2)),
    ('O2_z', ('sx',), 'rz', ()),
    ('T_xy:O2_z', ('sx',), 'rz', (0, 1)),
    ('O3', ('sx',), 'full', ()),
    ('T_xyz:O3', ('sx',), 'full', (0, 1, 2)),
    ('sigma_y', ('sy',), 'none', ()),
    ('T_y:sigma_y', ('sy',), 'none', (1,)),
    ('O2_x', ('sy',), 'rx', ()),
    ('T_yz:O2_x', ('sy',), 'rx', (1, 2)),
    ('sigma_z', ('sz',), 'none', ()),
    ('T_z:sigma_z', ('sz',), 'none', (2,)),
    ('sigma_xy', ('sx', 'sy'), 'none', ()),
    ('T_x:sigma_xy', ('sx', 'sy'), 'none', (0,)),
    ('T_y:sigma_xy', ('sx', 'sy'), 'none', (1,)),
    ('Dinfh_x', ('sx', 'sy'), 'rx', ()),
    ('T_x:Dinfh_x', ('sx', 'sy'), 'rx', (0,)),
    ('T_yz:Dinfh_x', ('sx', 'sy'), 'rx', (1, 2)),
    ('Dinfh_y', ('sx', 'sy'), 'ry', ()),
    ('T_y:Dinfh_y', ('sx', 'sy'), 'ry', (1,)),
    ('T_xz:Dinfh_y', ('sx', 'sy'), 'ry', (0, 2)),
    ('sigma_xz', ('sx', 'sz'), 'none', ()),
    ('T_x:sigma_xz', ('sx', 'sz'), 'none', (0,)),
    ('T_z:sigma_xz', ('sx', 'sz'), 'none', (2,)),
    ('Dinfh', ('sx', 'sz'), 'rz', ()),
    ('T_z:Dinfh', ('sx', 'sz'), 'rz', (2,)),
    ('T_xy:Dinfh', ('sx', 'sz'), 'rz', (0, 1)),
    ('D_1h', ('sy', 'sz'), 'none', ()),
    ('T_y:D_1h', ('sy', 'sz'), 'none', (1,)),
    ('T_z:D_1h', ('sy', 'sz'), 'none', (2,)),
    ('D_2h', ('sx', 'sy', 'sz'), 'none', ()),
    ('T_x:D_2h', ('sx', 'sy', 'sz'), 'none', (0,)),
    ('T_y:D_2h', ('sx', 'sy', 'sz'), 'none', (1,)),
    ('T_z:D_2h', ('sx', 'sy', 'sz'), 'none', (2,)),
)


def _spelled(generators: "tuple[str, ...]", rotation: str, translations: "tuple[int, ...]") -> Realization:
    return Realization.generated_by(
        tuple(GENERATORS[x] for x in generators),
        tuple(ROTATIONS[rotation]) + tuple((np.zeros((3, 3)), _E[i]) for i in translations), NONE,
    )


@functools.cache
def tabled_groups() -> "tuple[Realization, ...]":
    """The table's groups, in its order; a row whose built group does not carry the row's name is refused."""
    groups = []
    for name, generators, rotation, translations in TABLE:
        g = _spelled(generators, rotation, translations)
        if g.name != name:
            raise ValueError(f"the row {name!r} spells the group {g.name!r}")
        groups.append(g)
    return tuple(groups)


def derived_groups() -> "tuple[Realization, ...]":
    """The population by the rule (the module docstring): about 70 s."""
    groups: dict[Realization, None] = {}
    for k in range(4):
        for generators in itertools.combinations(GENERATORS, k):
            for rotation in ROTATIONS:
                for translations in itertools.chain.from_iterable(itertools.combinations(range(3), n) for n in range(4)):
                    try:
                        g = _spelled(generators, rotation, translations)
                    except ValueError:  # the twists do not close under the bracket
                        continue
                    groups.setdefault(g, None)
    admitted = []
    for g in groups:
        try:
            if g.orbit_stabiliser != g:
                continue
        except NotImplementedError:  # the stabiliser is not derived for this group: the law cannot admit it
            continue
        try:
            Section.of(g)
        except (ValueError, NotImplementedError):
            continue
        admitted.append(g)
    return tuple(admitted)
