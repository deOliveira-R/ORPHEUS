r"""L0 — the codim-1 :class:`FaceField` hierarchy (C2b of the FaceField carve).

C2b introduced :class:`~orpheus.transport.fields._bases.FaceField` — the shared
codim-1 parent that owns the flat-buffer / :class:`CoproductLayout` discipline ONCE —
and re-parented the two codim-1 loci under it as **siblings**:

* :class:`BoundaryField` (``FaceField[str]``) — the SPATIAL faces;
* :class:`RadialCharacteristicInteriorField` / :class:`RadialCharacteristicBoundaryField`
  (``FaceField[tuple[int, int]]``) — System B's ψ½ ANGULAR-edge pole-seed split
  members (Phase C 4e retired the unified single-buffer base; its
  ``RadialCharacteristicField`` name was reminted onto System B's split
  composite at 4e-e1b).

This module pins the two load-bearing structural facts the carve must preserve:

1. **Sibling, NOT child.** The :class:`~orpheus.transport.full_field.FullField`
   composite discriminates its boundary slot by ``isinstance(·, BoundaryField)``;
   the ψ½ pole members MUST FAIL that test. If a refactor made a
   ``RadialCharacteristic*Field`` a *child* of :class:`BoundaryField` (or
   collapsed :class:`BoundaryField` into :class:`FaceField`), the composite would
   silently accept a pole field in its boundary slot — a wrong-slot bug invisible
   to every value gate.
2. **The metric descends PER LEAF, never on the ABC** (ERR-067). :class:`FaceField`
   unifies *structure* only; the Hilbert metric lives on each leaf's space (pole
   ``V_cell``; trace ``|Ω·n̂|·w·A_f``). Unifying a single metric onto the shared ABC
   would re-introduce the ghost-metric class of bug.

All assertions are ``np.testing.assert_*`` (function calls — they fire under the
canonical ``python -O``; vv Mode 8).
"""

from __future__ import annotations

import numpy as np
import pytest

from orpheus.transport.fields._bases import (
    BulkField,
    Field,
    FaceField,
    BoundaryField,
    AngularBoundaryField,
    ScalarBoundaryField,
    RadialCharacteristicInteriorField,
    RadialCharacteristicBoundaryField,
)
from orpheus.transport.fields.angular_boundary_flux import AngularBoundaryFlux
from orpheus.transport.fields.radial_characteristic_interior_flux import (
    RadialCharacteristicInteriorFlux,
)
from typing import NamedTuple

from orpheus.geometry import StructuredGeometry
from orpheus.mesh import CellsByCount, Mesher
from orpheus.numerics.quadrature import Quadrature
from orpheus.numerics.direct_sum import DirectSumSpace
from orpheus.numerics.space import TensorSpace
from orpheus.numerics.axis import EnergyAxis
from orpheus.numerics.factor import Factor, Kind
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.spaces.radial_characteristic_space import radial_interior_space
from orpheus.transport.mesh.material_mesh import MaterialMesh
from orpheus.transport.phase_spaces import angular_trace_space
from orpheus.transport.spatial import DiamondDifference
from tests.gates.transport._materials import placeholder_materials


pytestmark = [pytest.mark.foundation]


class _Loci(NamedTuple):
    """The two codim-1 loci of one sphere: its angular boundary trace and its ψ½ pole (interior) space."""

    angular_trace: DirectSumSpace[Face, TensorSpace]
    pole_space: DirectSumSpace[Face, TensorSpace]


def _sphere_mesh() -> _Loci:
    r"""A 2-cell equal-volume reflective sphere of radius 1, one group, GL2 — it carries ONE seed-carrying mu-level
    (a ψ½ block, levels ``(0,)``) AND an angular boundary trace, so both codim-1 loci are constructible. The trace is
    the builder's and the pole space is posed by hand from the radial interior builder
    (``[M]`` the SN problem on this mesh reads levels ``(0,)``); the SN problem's own mint of the ψ½ spaces is gated in
    ``tests/gates/sn/mesh/test_radial_characteristic_split_spaces.py``."""
    mesh = MaterialMesh(
        Mesher(StructuredGeometry.sphere((0.0, 1.0), (0,), outer=0)).partition(CellsByCount.uniform_volume(2)).mesh,
        placeholder_materials(ng=1),
    )
    quadrature = Quadrature.gauss_legendre(2)
    energy = Factor.whole_on(EnergyAxis.synthetic(1), Kind.MEASURE, VarianceChart.DENSITY)
    pole = radial_interior_space((0,), energy, 2, np.asarray(mesh.volumes, dtype=float).ravel())
    return _Loci(angular_trace_space(mesh, quadrature, DiamondDifference()), pole)


# ── A. The class-level hierarchy ─────────────────────────────────────────


class TestFaceFieldIsTheCodim1Parent:
    def test_every_face_family_descends_from_facefield(self):
        for family in (
            BoundaryField,
            RadialCharacteristicInteriorField,
            RadialCharacteristicBoundaryField,
            AngularBoundaryField,
            ScalarBoundaryField,
        ):
            np.testing.assert_(
                issubclass(family, FaceField),
                f"{family.__name__} is not a FaceField",
            )
            np.testing.assert_(issubclass(family, Field))

    def test_facefield_is_codim1_disjoint_from_the_bulk_locus(self):
        # FaceField is codim-1; BulkField is codim-0. Neither is under the other.
        np.testing.assert_(not issubclass(FaceField, BulkField))
        np.testing.assert_(not issubclass(BulkField, FaceField))


class TestPoleIsSiblingNotChild:
    r"""THE load-bearing guard for the FullField boundary-slot discriminator."""

    def test_pole_is_not_a_boundaryfield_subclass(self):
        # If this flips, isinstance(pole, BoundaryField) in FullField.__post_init__
        # starts returning True and the composite accepts the pole in its
        # boundary slot — silently wrong. Both split ψ½ members must fail it.
        for pole_base in (
            RadialCharacteristicInteriorField, RadialCharacteristicBoundaryField,
        ):
            np.testing.assert_(not issubclass(pole_base, BoundaryField))
            np.testing.assert_(not issubclass(BoundaryField, pole_base))

    def test_pole_and_boundary_share_the_facefield_parent(self):
        np.testing.assert_(issubclass(RadialCharacteristicInteriorField, FaceField))
        np.testing.assert_(issubclass(RadialCharacteristicBoundaryField, FaceField))
        np.testing.assert_(issubclass(BoundaryField, FaceField))


# ── B. Constructed-instance discrimination ───────────────────────────────


class TestConstructedInstancesDiscriminate:
    def test_constructed_pole_fails_the_boundary_isinstance(self):
        mesh = _sphere_mesh()
        pole = RadialCharacteristicInteriorFlux.zeros(mesh.pole_space)
        boundary = AngularBoundaryFlux.zeros(mesh.angular_trace)
        # The exact test FullField.__post_init__ runs on its boundary slot.
        np.testing.assert_(not isinstance(pole, BoundaryField))  # the guarded fact
        np.testing.assert_(isinstance(pole, FaceField))
        np.testing.assert_(isinstance(boundary, BoundaryField))
        np.testing.assert_(isinstance(boundary, FaceField))


# ── C. __post_init__ fires exactly once (no double validation via MRO) ───


class TestPostInitFiresOnce:
    def test_facefield_post_init_runs_exactly_once_per_construction(self, monkeypatch):
        r"""The re-parent must not double-run the layout/shape validation.

        Each leaf's ``__post_init__`` calls ``super().__post_init__()`` exactly
        once up the (single-inheritance) chain to :meth:`FaceField.__post_init__`.
        A spy on the ABC's validator confirms one call per constructed field —
        a regression that re-declared ``__post_init__`` on the intermediate
        :class:`BoundaryField` (double validation) would count 2.
        """
        mesh = _sphere_mesh()
        calls = {"n": 0}
        original = FaceField.__post_init__

        def counting_post_init(self) -> None:
            calls["n"] += 1
            original(self)

        monkeypatch.setattr(FaceField, "__post_init__", counting_post_init)

        RadialCharacteristicInteriorFlux.zeros(mesh.pole_space)
        np.testing.assert_equal(calls["n"], 1, err_msg="pole: post_init != once")

        calls["n"] = 0
        AngularBoundaryFlux.zeros(mesh.angular_trace)
        np.testing.assert_equal(calls["n"], 1, err_msg="boundary: post_init != once")


# ── D. ERR-067 — the metric descends per leaf, never on the ABC ──────────


class TestMetricIsPerLeaf:
    @pytest.mark.catches("ERR-067")
    def test_metric_descends_per_leaf_not_on_the_facefield_abc(self):
        r"""FaceField unifies STRUCTURE only — the metric stays per-leaf.

        ERR-067 tripwire: the pole's state metric is SPD ``V_cell`` (never the
        retired ghost ``0``), and the two codim-1 leaves carry STRUCTURALLY
        DISTINCT metrics (pole ``V_cell`` vs trace ``|Ω·n̂|·w·A_f``). A refactor that
        pulled a single uniform metric onto the shared :class:`FaceField` ABC
        would collapse them to equal — this reddens.
        """
        mesh = _sphere_mesh()
        pole_space = RadialCharacteristicInteriorFlux.zeros(mesh.pole_space).space
        trace_space_ = AngularBoundaryFlux.zeros(mesh.angular_trace).space
        pole_w = pole_space.apply_metric(np.ones(tuple(pole_space.shape)))
        trace_w = trace_space_.apply_metric(np.ones(tuple(trace_space_.shape)))

        # The pole's state metric exists and is SPD (nonzero) — NOT the ghost 0.
        np.testing.assert_(pole_w is not None, "pole carries no state metric")
        np.testing.assert_(
            bool(np.all(np.asarray(pole_w) > 0.0)),
            "pole metric is not strictly positive (ghost G_sd=0 regression?)",
        )
        np.testing.assert_(trace_w is not None, "trace carries no metric")

        # Per-leaf ⇒ the two metrics are NOT the same array (would be equal only
        # if a single uniform metric were unified onto the shared ABC).
        pw, tw = np.asarray(pole_w), np.asarray(trace_w)
        unified = pw.shape == tw.shape and np.array_equal(pw, tw)
        np.testing.assert_(
            not unified,
            "pole and trace metrics are identical — the per-leaf metric may "
            "have been unified onto the FaceField ABC (ERR-067 regression).",
        )
