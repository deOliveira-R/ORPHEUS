"""The hollow body shared by SN's and diffusion's refusals of a declared inner condition (#511; layer-DAG re-filing, Phase 1b).

SN and diffusion both build on the radial axis, which has one trace slot (the outer surface), so both refuse a declared inner
condition through the one ``hollow_inner_refusal`` of ``orpheus/transport/boundary_conditions/admission.py``. Their gates,
``tests/gates/sn/architecture/test_sn_hollow_inner_law.py`` and ``tests/gates/diffusion/test_diffusion_hollow_inner_law.py``, were
one file, ``tests/gates/mesh/test_hollow_inner_law.py``, until the re-filing; the two methods may not import each other, so the
body and the table of refused conditions they share live here, at the layer of the shared refusal. The definitions are that file's,
unchanged; the body's tags ``_INNER`` and ``_OUTER`` stay the mesh gate's and are imported from it.
"""
from __future__ import annotations

from orpheus.data.macro_xs.synthetic import get_mixture
from orpheus.geometry import CoordSystem, Domain
from tests._harness.faces import by_face
from orpheus.mesh import CellsByCount
from orpheus.mesh.structured import StructuredMesh
from tests._harness import meshes
from orpheus.transport.boundary_conditions import WallCondition
from tests.gates.mesh.test_hollow_inner_law import _INNER, _OUTER

_REFUSED_INNER_LAWS = {
    "vacuum": WallCondition.vacuum(),
    "white": WallCondition.white(0.5),
    "specular_half": WallCondition.specular(0.5),
}


def _conditions(inner) -> dict:
    return {_INNER: inner, _OUTER: WallCondition.vacuum()}


def _materials():
    return {0: get_mixture("B", "2g")}


def _hollow_mesh(coord: CoordSystem) -> StructuredMesh:
    """A hollow body [0.5, 2.0] declared on a geometry, 8 cells; the inner face carries tag 1, the outer face tag 0."""
    geometry = Domain.interval(coord, (0.5, 2.0), (0,), by_face((_INNER, _OUTER)))
    return meshes.mesh_of(geometry, CellsByCount.uniform_volume(8))
