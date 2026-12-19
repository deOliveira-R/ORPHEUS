"""The one door that refuses a two-dimensional curvilinear mesh.

A :class:`~orpheus.mesh.structured.StructuredMesh` on the :math:`(r, z)` orbit space of the cylinder builds, and its cell volumes and its
faces are correct, but the transport and diffusion operators that would stream through it (the curvilinear closures of the two-dimensional
cylinder) are not built. Each method's posing therefore asks :func:`refuse_curvilinear_2d` and nothing else asks the question.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from orpheus.mesh.structured import StructuredMesh

__all__ = ["refuse_curvilinear_2d"]


def refuse_curvilinear_2d(mesh: "StructuredMesh") -> None:
    r"""Raise ``NotImplementedError`` for a mesh of two axes whose orbit space folds (a non-trivial Weyl group): the :math:`(r, z)` mesh.

    The Cartesian plane has a trivial Weyl group and a body of one axis is not two-dimensional, so neither is refused. The refusal is an
    unconditional ``raise`` and holds under ``python -O``. Its message names ``2-D non-Cartesian`` and the scope boundary ``rz-mesh`` (the bracketed token itself stays in this docstring, where the ledger reads its fields).

    SCOPE-BOUNDARY[rz-mesh] a method posed on the two-dimensional cylindrical mesh needs the streaming operator of that geometry.
    machinery: the 2-D curvilinear closures of the SN streaming and diffusion operators
    ruling: the orchestrator, 2026-12-15, on the specification of the geometry wave (the (r, z) mesh stays a scope boundary)
    revisit: the method wave that lifts the (r, z) mesh
    """
    if mesh.ndim == 2 and mesh.domain.quotient.section.weyl_order > 1:
        raise NotImplementedError(
            f"2-D non-Cartesian meshes have no streaming operator: the orbit space {mesh.domain.quotient.name} folds (a Weyl group of order "
            f"{mesh.domain.quotient.section.weyl_order}) in two dimensions; this is the scope boundary rz-mesh (see refuse_curvilinear_2d for the machinery it waits for)"
        )
