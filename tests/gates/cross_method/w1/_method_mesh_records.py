"""The declarations and readings behind the two records of U9b step 3' (rows G2 and G7 of ``test_method_meshes_read_the_structured_mesh.py``): the declared bodies and what is read of them.

A record, not a reference: the readings run production, and the JSON beside this module holds what production returned at the base commit, before the method meshes read
the structured mesh. The values are pinned by hand elsewhere (G2's docstring names the gates). The meshes themselves are built by the test module, which reads them off these
declarations: this module builds none.
"""

from __future__ import annotations

import numpy as np

#: The declared bodies: breakpoints, one material id per region, cells per region. Two materials, unequal widths.
BREAKPOINTS = (0.0, 0.7, 2.1)
MATERIALS = (2, 1)
CELLS = (3, 4)
#: One group's total cross section per material id, read through the DECLARED per-cell ids.
SIG_T = {1: 0.4, 2: 1.3}


def declared_cell_materials() -> np.ndarray:
    return np.repeat(MATERIALS, CELLS)


PITCH_SLAB = BREAKPOINTS[-1]
PITCH_CYLINDER = 4.6
#: 64 fixed points of the pitch box, an 8 by 8 lattice off the cuts, as fractions of the pitch.
LATTICE = np.array([((i + 0.37) / 8.0, (j + 0.61) / 8.0) for i in range(8) for j in range(8)])


def cp_readings(mesh) -> dict[str, np.ndarray]:
    from orpheus.cp.solver import CPMesh
    from orpheus.transport.boundary_conditions import WallCondition

    sig_t = np.array([SIG_T[int(m)] for m in declared_cell_materials()])
    return {"P_inf": CPMesh(mesh, boundary_conditions={0: WallCondition.white()}).compute_pinf_group(sig_t)}


def moc_readings(mesh) -> dict[str, np.ndarray]:
    from orpheus.moc.geometry import MOCMesh
    from orpheus.moc.quadrature import MOCQuadrature
    from orpheus.transport.boundary_conditions import WallCondition

    moc = MOCMesh(mesh, MOCQuadrature.create(n_azi=4, n_polar=1), ray_spacing=0.2, boundary_conditions={0: WallCondition.specular(1.0)})
    return {
        "radii": moc.radii,
        "region_areas": moc.region_areas,
        "region_mat_ids": np.asarray(moc.region_mat_ids),
        "pitch": np.asarray(moc.pitch),
    }


def mc_slab_readings(mesh) -> dict[str, np.ndarray]:
    from orpheus.mc.solver import MCMesh

    mc = MCMesh(mesh, PITCH_SLAB)
    return {"ids": np.array([mc.material_id_at(float(x), float(y)) for x, y in LATTICE * PITCH_SLAB], dtype=np.int64)}


def mc_cylinder_readings(partition_input) -> dict[str, np.ndarray]:
    """``partition_input`` is what ``_partition_of`` takes: the ``Mesh1D`` at the base, the structured mesh from step 3' on. No cylinder ``MCMesh`` can be built (#547)."""
    from orpheus.mc.solver import _partition_of

    cells = _partition_of(partition_input, PITCH_CYLINDER).locate(LATTICE * PITCH_CYLINDER)
    return {"cells": np.asarray(cells, dtype=np.int64), "ids": declared_cell_materials()[cells].astype(np.int64)}


def face_readings(spec_tuple) -> list[dict]:
    """The ``FaceSpec`` tuple of ``trace_faces`` as plain data: key, cell shape and orbit space as written, measure and positions as floats."""
    return [
        {
            "key": [s.key.axis, s.key.sign],
            "cell_shape": list(s.cell_shape),
            "space": s.space.name,
            "measure": np.asarray(s.measure).tolist(),
            "positions": np.asarray(s.positions).tolist(),
        }
        for s in spec_tuple
    ]
