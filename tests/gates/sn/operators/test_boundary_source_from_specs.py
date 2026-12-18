r"""The declaration -> snapshot bridge: ``AngularBoundarySourceSink.from_method`` (file name kept: it was ``from_specs``).

Phase **P1** of `.claude/plans/archive/affine_boundary_source_channel.md`, re-posed at wave 2 S2b. The affine boundary law is
:math:`\gamma_-\psi = L\,\gamma_+\psi + q`, and there are two routes to :math:`q`, related as *declaration -> snapshot* rather
than as duplicates:

* :meth:`~orpheus.transport.fields.AngularBoundarySourceSink.prescribed_inflow` — the **known-per-face-array** route;
* :meth:`~orpheus.transport.fields.AngularBoundarySourceSink.from_method` — the **declared-condition** route: it reads the
  sources of a ``Binding`` (the tagged faces whose bound ``WallCondition`` has a nonzero source), samples each on that face's inflow
  half-trace (the table's source verb takes the method space and samples on ``method_space.inflow(face)``) and packs the result.

The earlier bridge ``from_specs`` took a per-face mapping of ``InflowSourceSpec`` recipes; the recipe is now the condition's
``InflowTerms`` (``WallCondition.uniform(v)`` for a constant, ``WallCondition.framed(FaceFrameInflow(sampler))`` for a profile),
the mapping is the binding (so an unknown face is unspellable), and the sample goes through ``SN_REALIZERS.sample_inflow``.

⭐ **The load-bearing claim is the last class in this module:** the bridge evaluates each recipe at the face's inflow half-trace and
writes the result to the inflow rows **in order**. The oracle is the sampler called DIRECTLY on the half-trace space.

⚠ **What these gates deliberately do NOT claim.** They pin the *materialisation*, not the *wiring*: that a declared inflow reaches a
solve is gated in ``tests/gates/sn/solve/test_declared_inflow_reaches_the_rhs.py``.

Moved from ``tests/gates/transport/`` by layer DAG Phase 4 (2026-11-01): every row samples through SN's realizer table
(``SN_REALIZERS``) or the SN problem's declared boundary source, so the file's claims are SN's.
"""

from __future__ import annotations

import numpy as np
import pytest

from orpheus.geometry import StructuredGeometry
from orpheus.mesh import CellsByCount, Mesher
from orpheus.numerics.quadrature import Quadrature
from orpheus.sn.boundary.realizer import SN_REALIZERS
from orpheus.sn.problem import SNProblem
from orpheus.transport.boundary_conditions import FaceFrameInflow, InflowTerms, WallCondition
from orpheus.transport.fields import AngularBoundarySourceSink
from tests.gates.transport._materials import placeholder_materials
from orpheus.geometry.face import Face

pytestmark = pytest.mark.l1


def _slab(xmin: WallCondition | None = None, xmax: WallCondition | None = None, n_ord: int = 8, ng: int = 2, nx: int = 4) -> SNProblem:
    """A two-face slab, tag 0 on ``xmin`` and tag 1 on ``xmax`` (vacuum unless a condition is given). ``ng = 2`` so the trailing-axis
    broadcast is exercised."""
    mesh = Mesher(StructuredGeometry.slab((0.0, 2.0), (0,), left=0, right=1)).partition(CellsByCount.uniform_volume(nx)).mesh
    return SNProblem(
        mesh, Quadrature.gauss_legendre(n_ordinates=n_ord), placeholder_materials(ng=ng),
        boundary_conditions={0: xmin or WallCondition.vacuum(), 1: xmax or WallCondition.vacuum()},
    )


@pytest.mark.catches("ERR-047")
class TestTheRecipeLandsOnTheInflowSlotsOnly:
    r""":math:`q \in \Gamma_-` — by construction, not by an erasure.

    ⭐ **The ERR-047 marker MIGRATED here at P3** (2026-08-05) from the law-tier rows of
    ``tests/gates/geometry/test_bc_universal_invariants.py``. The source verb of the SN table takes the METHOD space and
    ``SNSource.sample`` samples on ``method_space.inflow(face)``, so a source sampled off the inflow half-trace of its face cannot
    be written, and the catcher is the value row ``test_a_source_is_sampled_on_the_inflow_tier_of_every_face``. The catalogued
    hazard is unchanged in substance: an inflow source written into slots the sweep discards leaves the total inflow SHORT of
    intent. What changed is which code could commit it.
    """

    def test_the_inflow_rows_carry_the_recipes_value(self) -> None:
        """A constant recipe fills every inflow ordinate of the named face."""
        sn = _slab(xmin=WallCondition.uniform(2.5))
        q = sn.declared_boundary_source()
        inflow = sn.half_range(Face(0, -1)).inflow.array()
        np.testing.assert_array_equal(np.asarray(q.face_view(Face(0, -1)))[inflow], 2.5)

    def test_every_other_row_of_that_face_is_zero(self) -> None:
        r"""⭐ The outflow AND tangential rows stay zero.

        This is the claim that :math:`q` lives on :math:`\Gamma_-` on the declared route. What it catches is a placement
        defect: values written to the wrong rows (``[M]`` qa's ``mask_to_outflow`` arm). A sampler cannot return a
        whole slot (it is refused unless it returns exactly the :math:`\Gamma_-` shape, the row of
        ``TestTheContractIsEnforced``), so a single dropped mask does not reach this row: it reddens only when the
        projector of ``prescribed_inflow_on`` AND the scatter of ``from_method`` are both dropped. The single-mask catchers
        are ``tests/gates/transport/fields/test_angular_boundary_source_sink_residual.py``'s two ERR-047 rows.
        """
        sn = _slab(xmin=WallCondition.uniform(2.5))
        inflow = sn.half_range(Face(0, -1)).inflow.array()
        view = np.asarray(sn.declared_boundary_source().face_view(Face(0, -1)))
        others = np.ones(view.shape[0], dtype=bool)
        others[inflow] = False
        assert others.any(), (
            "this fixture has no non-inflow ordinates, so the claim is vacuous — pick a quadrature/face where Γ₊ or the "
            "tangential set is non-empty"
        )
        np.testing.assert_array_equal(view[others], 0.0)

    def test_faces_absent_from_the_declarations_stay_vacuum(self) -> None:
        """An undeclared source is untouched — the declaration is not broadcast."""
        sn = _slab(xmin=WallCondition.uniform(2.5))
        np.testing.assert_array_equal(np.asarray(sn.declared_boundary_source().face_view(Face(0, +1))), 0.0)

    @pytest.mark.parametrize("wall", [WallCondition.vacuum(), WallCondition.uniform(0.0)], ids=["vacuum", "zero-source"])
    def test_a_sourceless_boundary_equals_the_zero_trace(self, wall) -> None:
        """Both spellings of "no inflow" reproduce the canonical zero field."""
        sn = _slab(xmin=wall)
        assert sn.declared_boundary_source().linf == AngularBoundarySourceSink.zeros(sn.angular_trace).linf == 0.0

    def test_a_source_is_sampled_on_the_inflow_tier_of_every_face(self) -> None:
        r"""⭐ ERR-047 as a value: the source the table's verb returns on the method space equals the terms sampled on
        ``method.inflow(face)``, on every face of the fixture.

        The sampler is a tier probe: it answers ``3`` on a space equal to the face's inflow half-trace and ``-7`` on any other
        space, so a source sampled on the face's OUTFLOW half-trace (a real space of the same size, which no shape check could
        tell apart) reads ``-7`` where the hand-written expectation, :math:`u + w \cdot 3` on the shape of
        :math:`\Gamma_-(f)`, reads ``2.25``. The expectation is written from the definition of the terms, not through
        ``sample_terms``."""
        sn = _slab()
        faces = tuple(face.key for face in sn.faces)
        assert faces == (Face(0, -1), Face(0, +1)), faces
        for key in faces:
            inflow = sn.method_space.inflow(key)

            class _TierProbe:
                def sample(self, space, expected=inflow):
                    return np.full(space.shape, 3.0 if space == expected else -7.0)

            terms = InflowTerms(1.5, ((0.25, FaceFrameInflow(_TierProbe())),))
            sampled = SN_REALIZERS.sample_inflow(terms, sn.face_site(key), sn.method_space)
            expected = 1.5 + 0.25 * 3.0 * np.ones(inflow.shape)
            assert sampled.shape == expected.shape == tuple(inflow.shape)
            np.testing.assert_array_equal(sampled, expected, err_msg=f"face {key!r}: the source was not sampled on the inflow tier")


class TestTheContractIsEnforced:
    """The one invariant a sampler promises: the array has the requested shape."""

    def test_a_sampler_returning_the_wrong_shape_is_refused(self) -> None:
        r"""Caught at materialisation because it cannot be caught later — an over-long array would raise deep in the packing with a
        message about slots, and an array of the wrong TRAILING shape could broadcast silently into the wrong group."""

        class _Liar:
            def sample(self, space):
                shape = tuple(space.shape)
                return np.zeros((shape[0] + 1,) + shape[1:])

        sn = _slab(xmin=WallCondition.framed(FaceFrameInflow(_Liar())))
        with pytest.raises(ValueError, match="not exactly space.shape"):
            sn.declared_boundary_source()

    def test_the_positive_leg_of_the_refusal(self) -> None:
        """An honest sampler on a real face constructs — so the row above pins the DISAGREEMENT, not "everything is rejected"."""

        class _Honest:
            def sample(self, space):
                return np.ones(space.shape)

        q = _slab(xmin=WallCondition.framed(FaceFrameInflow(_Honest()))).declared_boundary_source()
        assert isinstance(q, AngularBoundarySourceSink)


class TestTheTwoRoutesAgreeByConstruction:
    r"""⭐ The keystone: the bridge delivers exactly what the SAMPLER produces.

    ``from_method`` asks each recipe for ``space.shape`` on the face's inflow half-trace and writes the answer to that face's inflow
    rows. The oracle asks the same sampler for the same space, derived by hand from the trace. Independence is intact: one side is the
    bridge, the other is the user's own sampler object; neither calls the other.
    """

    # (the value -1.0 of the earlier recipe row is gone: a negative inflow is outside the positive cone and ``WallCondition.uniform``
    # refuses it at construction, ``BoundaryResponseNotPositiveError``, gated in ``test_wall_condition.py``; 7.25 takes its place)
    @pytest.mark.parametrize("value", [2.5, 7.25, 0.0])
    def test_the_bridge_reproduces_the_recipes_own_values(self, value: float) -> None:
        """Bit-identical to the recipe's own output, on the inflow rows."""
        sn = _slab(xmin=WallCondition.uniform(value))
        inflow = sn.half_range(Face(0, -1)).inflow.array()
        bridged = np.asarray(sn.declared_boundary_source().face_view(Face(0, -1)))[inflow]
        direct = value * np.ones(sn.method_space.inflow(Face(0, -1)).shape)
        np.testing.assert_array_equal(bridged, direct)

    def test_a_nonconstant_recipe_also_agrees(self) -> None:
        r"""⭐ The negative leg — a constant recipe cannot see an ORDERING bug.

        Every assertion above uses a recipe whose output is uniform, so a bridge that shuffled the inflow rows, or wrote them
        transposed, would pass all of them. This sampler's value varies along the ordinate axis AND the group axis, so the comparison
        pins the row ORDER as well as the values.
        """

        class _Ramp:
            """``q[n, g] = n + 10·g`` — distinct in BOTH axes, deliberately."""

            def sample(self, space):
                shape = tuple(space.shape)
                n, ng = shape[0], shape[1]
                return (np.arange(n, dtype=float)[:, None] + 10.0 * np.arange(ng, dtype=float)[None, :]).reshape(shape)

        sn = _slab(xmin=WallCondition.framed(FaceFrameInflow(_Ramp())))
        inflow = sn.half_range(Face(0, -1)).inflow.array()
        bridged = np.asarray(sn.declared_boundary_source().face_view(Face(0, -1)))[inflow]
        direct = _Ramp().sample(sn.method_space.inflow(Face(0, -1)))

        np.testing.assert_array_equal(bridged, direct)
        # Activation guard: the fixture must actually vary, or the ordering claim above is vacuous.
        assert bridged.min() != bridged.max(), (
            "the ramp collapsed to a constant — this row's whole purpose is a recipe that DISCRIMINATES row order, so a constant "
            "makes it blind"
        )


# ``TestTheTraceDoorsRefuseANonSNCarrier`` (Layer-DAG P3) is RETIRED with its subject (wave 2 S2b): it pinned the typed doors
# ``from_problem_laws`` / ``prescribed_inflow`` opened on a ``MaterialMesh`` carrier (``TransportMethod.bc`` and
# ``mesh.angular_trace``), refusing a bare material mesh and a diffusion mesh by name ("owns no angular trace"). ``from_method``
# takes the method itself, typed by the structural ``AngularTraceMethod`` protocol (its binding, angular trace, realizer table, face-site hook and
# ``method_space``), so a carrier with no angular trace does not satisfy the parameter's type: the refusal is static, and the doors
# have no runtime subject. The diffusion half of the control (``DiffusionMesh``
# owns no angular trace) is slice S3's. ``prescribed_inflow`` keeps its own door, gated by its callers.
