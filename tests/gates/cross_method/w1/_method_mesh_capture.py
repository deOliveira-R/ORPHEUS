"""Run ONCE at the base commit of U9b step 3' (``eb402cd4c``) to write ``method_mesh_base.json``: what production returned for the declared bodies while the method meshes
read the ``Mesh1D`` and ``trace_faces`` read the axes. It imports production, so it is a record and not a reference; it does not run at any later commit.
"""

from __future__ import annotations

import json
import pathlib
import sys

import numpy as np

from tests.gates.cross_method.w1 import _method_mesh_records as records
from tests.gates.cross_method.w1.test_carriers_read_the_structured_mesh import _face_cases
from tests.gates.cross_method.w1.test_method_meshes_read_the_structured_mesh import record_cp_bodies, record_mc_cylinder, record_mc_slab, record_moc_body


def main(out: pathlib.Path) -> None:
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.mesh.legacy_adapter import structured_of
    from orpheus.mesh.axis import AxisMesh
    from orpheus.transport.mesh.material_mesh import MaterialMesh
    from orpheus.transport.phase_spaces import trace_faces

    plain = lambda reading: {k: np.asarray(v).tolist() for k, v in reading.items()}
    methods = {
        **{f"cp {name}": plain(records.cp_readings(mesh)) for name, mesh in record_cp_bodies().items()},
        "moc": plain(records.moc_readings(record_moc_body())),
        "mc slab": plain(records.mc_slab_readings(record_mc_slab())),
        "mc cylinder": plain(records.mc_cylinder_readings(record_mc_cylinder())),
    }
    mixtures = {0: get_mixture("A", "2g")}
    cases = dict(_face_cases())
    # ``_face_cases``' boxes carry the same edges on every axis, so a swap of the transverse axes is invisible on them: a 2-D box of unequal axes is recorded beside them.
    cases["2-D box, unequal axes"] = structured_of((AxisMesh(np.array([0.0, 1.0, 3.0]), 1, 2), AxisMesh(np.array([0.0, 0.5, 0.9, 2.0]), 1, 2)))
    faces = {name: records.face_readings(trace_faces(MaterialMesh(mesh, mixtures))) for name, mesh in cases.items()}
    out.write_text(json.dumps({"base": "eb402cd4c", "methods": methods, "faces": faces}, indent=1) + "\n")


if __name__ == "__main__":
    main(pathlib.Path(sys.argv[1]))
