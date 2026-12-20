"""The two mirror-folded Cartesian planes, the orbit spaces of the groups that fold one or both axes of a plane with the third direction translated.

The tree builds only the six quotients of ``orbit_space_of``; these two are the legal flat quotients outside that table. Each is the half-plane or the quarter-plane
of a section of two axes (the plane has the translations of the third direction), with a Weyl group of order 2 and 4: flat orbit spaces whose orbit volume has the
exponent 1 and a constant of ``|W|`` times the plane's. Hand-stated by the tests that read them, never read off the quotient.
"""

from __future__ import annotations

import numpy as np


def folded_plane(name: str):
    """The quotient ``name``: ``"fold-x"`` (the plane folded by x to -x, Weyl order 2) or ``"fold-xy"`` (both x and y folded, Weyl order 4)."""
    from orpheus.geometry.manifold import RealSpace
    from orpheus.geometry.spatial_group import CoordinateSubspace, Lattice, Realization
    from orpheus.geometry.symmetry import RigidMotion

    e = np.eye(3)
    mirrors = {"fold-x": (e[2], e[0]), "fold-xy": (e[2], e[0], e[1])}[name]
    none = Lattice(CoordinateSubspace(3, ()), ())
    group = Realization.generated_by(tuple(RigidMotion.reflection(normal=n) for n in mirrors), ((np.zeros((3, 3)), e[2]),), none)
    return RealSpace(3).quotient(group)
