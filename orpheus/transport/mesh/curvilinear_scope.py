"""The one door that refuses a two-dimensional curvilinear mesh.

A :class:`~orpheus.mesh.structured.StructuredMesh` on the :math:`(r, z)` orbit space of the cylinder builds, and its cell volumes are correct, but the transport and
diffusion operators that would stream through it (the curvilinear closures of the two-dimensional cylinder) are not built. :func:`refuse_curvilinear_2d` is the one place
that states that refusal. No posing calls it yet: the postings that build a method's problem on a mesh keep their own refusals, and this function is the one they read once
they are posed over :class:`~orpheus.mesh.structured.StructuredMesh`.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from orpheus.mesh.structured import StructuredMesh

__all__ = ["refuse_curvilinear_2d"]

# SCOPE-BOUNDARY[rz-mesh] is the token the refusal's message carries, so that a reader of the message finds the boundary.
# machinery: the 2-D curvilinear closures of the SN streaming and diffusion operators (read in the docstring of refuse_curvilinear_2d)
# ruling: the orchestrator, 2026-12-15, on the specification of the geometry chapter (the (r, z) mesh stays a scope boundary)
# revisit: the method wave that lifts the (r, z) mesh
_RZ_MESH = "SCOPE-BOUNDARY[rz-mesh]"


def refuse_curvilinear_2d(mesh: "StructuredMesh") -> None:
    r"""Raise ``NotImplementedError`` for a mesh of two axes whose orbit space is curved: some axis has an orbit volume of exponent above 1, the density that grows with
    the radius (:meth:`FlatQuotient.axis_volume <orpheus.geometry.manifold.FlatQuotient.axis_volume>`); the :math:`(r, z)` mesh, solid or hollow.

    The Cartesian plane is flat, and so is a plane folded by mirrors (its orbit volume has the exponent 1 and a Cartesian streaming operator exists for it), and a body
    of one axis is not two-dimensional, so none of them is refused. The refusal is an unconditional ``raise`` and holds under ``python -O``. Its message names ``2-D
    non-Cartesian`` (the fragment the frame gates read) and carries the boundary's own token, the constant ``_RZ_MESH``.

    SCOPE-BOUNDARY[rz-mesh] a method posed on the two-dimensional cylindrical mesh needs the streaming operator of that geometry.
    machinery: the 2-D curvilinear closures of the SN streaming and diffusion operators
    ruling: the orchestrator, 2026-12-15, on the specification of the geometry chapter (the (r, z) mesh stays a scope boundary)
    revisit: the method wave that lifts the (r, z) mesh
    """
    quotient = mesh.domain.quotient
    if mesh.ndim == 2 and any(quotient.axis_volume(a).exponent > 1 for a in range(mesh.ndim)):
        raise NotImplementedError(
            f"2-D non-Cartesian meshes have no streaming operator: the orbit space {quotient.name} is curved (an orbit volume that grows with the radius) in two "
            f"dimensions; {_RZ_MESH} (see refuse_curvilinear_2d for the machinery it waits for)"
        )
