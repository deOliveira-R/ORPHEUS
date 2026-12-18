r"""L0 pins for the endpoint crosswalk ``face_of_endpoint`` (C4, issue #220; the face became a typed value).

``face_of_endpoint(axis_index, endpoint)`` is the SINGLE-SOURCED reading of an axis endpoint label as the
:class:`~orpheus.geometry.face.Face` that ``CoproductLayout``, the trace space, ``SNProblem.bc``, and the sweep
schedule all key on (it rendered the ``"{axis}{min|max}"`` string as ``FaceLabel.face_name`` until the face was typed). Before C4
the crosswalk was implicit: ``boundary_face_layout`` hand-listed the
names per geometry, and the curvilinear ``"outer" → "xmax"``
translation was duplicated at two sites. These pins fix the rendering
exhaustively so a drift in the crosswalk fails HERE, at L0, not as a
mis-keyed boundary operator three layers up.

Verification design:
``.claude/agent-memory/test-architect/c4_snmesh_bc_dict_verification.md``
(G1.1 exhaustive table, G1.2 fail-loud negative, G2.14 d=3 synthetic
admission — the crosswalk is a pure function, so d=3 needs no Mesh3D).

The expectation table below is hand-transcribed (mirror-not-import,
vv L11): it must NOT be generated from ``AXIS_NAMES`` or
``_ENDPOINT_SIGN``, otherwise the test is tautological against the
production derivation it verifies.
"""
from __future__ import annotations

import pytest

from orpheus.mesh import face_of_endpoint
from orpheus.geometry.face import Face

pytestmark = [pytest.mark.foundation]


# Hand-transcribed (axis_index, endpoint) → face-name table covering
# every canonical endpoint on every named axis, d ∈ {1, 2, 3}.
# "outer" renders as the max face of its axis: a solid radial axis's
# outer surface IS its high face (the historical curvilinear
# convention — sphere/cylinder boundary operators key on "xmax").
_EXPECTED_FACE_NAME = {
    (0, "min"): Face(0, -1),
    (0, "max"): Face(0, +1),
    (0, "outer"): Face(0, +1),
    (1, "min"): Face(1, -1),
    (1, "max"): Face(1, +1),
    (1, "outer"): Face(1, +1),
    (2, "min"): Face(2, -1),
    (2, "max"): Face(2, +1),
    (2, "outer"): Face(2, +1),
}


class TestFaceNameCrosswalk:
    def test_exhaustive_axis_endpoint_table(self) -> None:
        """Every canonical (axis, endpoint) pair renders per the table."""
        for (axis_index, endpoint), expected in _EXPECTED_FACE_NAME.items():
            rendered = face_of_endpoint(axis_index, endpoint)
            if rendered != expected:
                pytest.fail(
                    f"face_of_endpoint({axis_index}, {endpoint!r}) = "
                    f"{rendered!r}; expected {expected!r}"
                )

    def test_d3_renders_z_faces(self) -> None:
        """The d=3 admission pin: a third axis names z-faces, today.

        No Mesh3D exists (C5); the crosswalk being a pure function of
        ``(axis_index, endpoint)`` is exactly what makes the 3-axis rendering
        verifiable NOW, so the derived loop of ``angular_trace.layout`` is
        z-correct by construction the day a 3-axis mesh constructs.
        """
        rendered = [
            face_of_endpoint(a, ep)
            for a in range(3)
            for ep in ("min", "max")
        ]
        if rendered != [Face(0, -1), Face(0, +1), Face(1, -1), Face(1, +1), Face(2, -1), Face(2, +1)]:
            pytest.fail(f"d=3 face-name inventory wrong: {rendered}")

    def test_noncanonical_endpoint_fails_loud(self) -> None:
        """An overridden endpoint label has NO face name (ValueError).

        ``AxisMesh.label_low`` / ``label_high`` are user-overridable
        (e.g. ``"left"`` / ``"right"``); a renamed endpoint must not
        silently desynchronize from the ``"{axis}{min|max}"`` world.
        """
        with pytest.raises(ValueError, match="left"):
            face_of_endpoint(0, "left")

    def test_unnamed_axis_fails_loud(self) -> None:
        """An axis beyond the named inventory raises: the face it would name is refused by ``Face`` itself (a ``ValueError``
        naming the inventory; it was an ``IndexError`` of the name table while the crosswalk rendered a string)."""
        with pytest.raises(ValueError, match="outside the named-axis inventory"):
            face_of_endpoint(len("xyz"), "min")
