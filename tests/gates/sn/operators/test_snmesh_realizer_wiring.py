r"""Tests for the SNProblem BC-resolution wiring (Wave 8 + C188.3 + C4 + #290 P7b).

The Wave-8 SNProblem routes BC resolution through the realizer table
(:data:`~orpheus.sn.boundary.realizer.SN_REALIZERS`, one door) for every supported mesh. C4 (#220) made
the resolution surface dimension-generic: ONE loop over the face
labels populates the face-keyed :attr:`SNProblem.bc` dict
(``sn.bc[Face(0, -1)]`` …), whose keys equal
``angular_trace.layout.blocks`` by construction (both derived from
``face_labels`` through the single-sourced
:func:`~orpheus.mesh.axis.face_of_endpoint` crosswalk). Since #290 P7b that loop is
the ONE shared ``TransportMethod`` body
(:func:`orpheus.transport.method.realize_boundary`), and the SN realizer
table is the arm it dispatches. Each entry is a typed
:class:`~orpheus.sn.boundary.realized_operators.RealizedBoundary` (wave 2 S2b:
the forwarding shim of the earlier spelling is retired), whose ``inner`` is the
1-arg realized :class:`LinearOperator`. The pre-C4 named attributes
(``bc_xmin`` … ``bc_ymax``, ``bc_left`` / ``bc_right`` aliases,
degenerate 1-D y-placeholders) are retired — negatives pinned below.

Issue #188 / C188.3: the curvilinear bypass branch in
``_resolve_one`` is gone. With the unified
angular trace's curvilinear
support (:func:`~orpheus.numerics.trace.trace_space`), 1-D spherical and 1-D cylindrical meshes route through the
SAME realizer path as Cartesian meshes — but a solid
sphere / cylinder has only the outer (``xmax``) boundary face; the
pole r=0 is the angular closure's regularity condition, so the
``bc`` dict has NO pole entry (structurally absent, not ``None``).

V&V tags
--------
``@pytest.mark.l1`` — the wiring assertions are cross-implementation
checks (Wave-5 realizer dispatch + Wave-2 trace-mask construction +
Wave-8 composition produce the same observable per-face apply).

Verification design (C4):
``.claude/agent-memory/test-architect/c4_snmesh_bc_dict_verification.md``.
"""
from __future__ import annotations

import numpy as np
import pytest

from orpheus.geometry import StructuredGeometry
from orpheus.mesh import CellsByCount, Mesh2D, Mesher
from orpheus.sn.boundary.realized_operators import ScaledOrdinatePermutation, ZeroMap
from orpheus.numerics.elementary_operators import PermutationOperator
from orpheus.numerics.operator import ZeroMorphism
from orpheus.numerics.operator import (
    IdentityOperator,
    LinearOperator,
    TensorProductOperator,
)
from orpheus.sn.problem import SNProblem
from orpheus.numerics.quadrature import Quadrature
from tests._harness.references import mirror_partner_indices
from tests.gates.sn._test_helpers import local_positions, placeholder_materials
from orpheus.geometry.deck import MirrorDeck, TranslationDeck
from orpheus.transport.boundary_conditions import WallCondition
from tests.gates._exterior import conditions_for
from orpheus.geometry.face import Face

#: Exterior conditions of the tags this file's meshes carry (wave 2: a face's role is a deck or an int tag; the condition a tag
#: stands for is declared at the solve, keyword ``boundary_conditions``).
_CONDITIONS = {0: WallCondition.vacuum(), 1: WallCondition.specular(1.0)}
#: The table of a curved body whose faces all carry the tag 1, the unit specular wall (a curved reflector is a response, rule R2).
_REFLECTING_CURVED = {1: WallCondition.specular(1.0)}



pytestmark = pytest.mark.l1


def _angular_factor(op: LinearOperator) -> LinearOperator:
    """Return the angular factor of a realized boundary operator.

    Wave T step T.1 lifted every realized boundary operator into a
    ``TensorProductOperator`` of the form ``<angular-op> ⊗ Identity``
    (the angular law on the ordinate axis, identity on the spatial
    axis). Before T.1 the realized ``inner`` WAS the bare angular op.
    This accessor returns the angular factor (``ops[0]``) when the
    inner is a tensor product, else the bare op — so the structural
    assertions below survive the T.1 lift without being blind to it.
    """
    if isinstance(op, TensorProductOperator):
        # ``<angular-op> ⊗ Identity``: ops[1] MUST be the spatial
        # identity, ops[0] the angular law the test inspects.
        assert len(op.ops) == 2, f"expected a 2-factor TP, got {len(op.ops)}"
        assert isinstance(op.ops[1], IdentityOperator), (
            f"TP spatial factor is {type(op.ops[1]).__name__}, not Identity"
        )
        return op.ops[0]
    return op


# ─────────────────────────────────────────────────────────────────────
# Fixtures
# ─────────────────────────────────────────────────────────────────────


@pytest.fixture
def quad_2d():
    """LebedevSphere(17) — the canonical 2-D Cartesian quadrature."""
    return Quadrature.lebedev(17)


@pytest.fixture
def quad_1d():
    """GaussLegendre1D(8) — 1-D Cartesian / curvilinear quadrature."""
    return Quadrature.gauss_legendre(8)


# ─────────────────────────────────────────────────────────────────────
# 2-D Cartesian: realizer wiring + the narrowed zero map Γ₊ → Γ₋
# ─────────────────────────────────────────────────────────────────────


def test_2d_cartesian_vacuum_xmin_is_the_zero_map(quad_2d):
    r"""Vacuum on xmin: the realized operator maps :math:`\Gamma_+ \to \Gamma_-`
    and its whole image is zero.

    RE-POSED at campaign phase **B3.2** (C-1). The pre-B3.2 claim was
    "zeros ONLY the inflow ordinates; outflow + tangential pass through
    unchanged" — the ``IncomingOrdinateMaskTensor`` contract. With the law's
    domain narrowed there is nothing to pass through: vacuum's entire content
    is :math:`R = 0`, so it realizes as the honest zero map and the preserved
    rows leave the picture rather than being justified.
    """
    mesh = Mesh2D(
        edges_x=np.linspace(0, 1, 5), edges_y=np.linspace(0, 1, 4),
        mat_map=np.zeros((4, 3), dtype=int),
        face_roles={
            Face(0, -1): 0,
            Face(0, +1): MirrorDeck(),
            Face(1, -1): MirrorDeck(),
            Face(1, +1): MirrorDeck(),
        },
    )
    sn = SNProblem(mesh, quad_2d, placeholder_materials(), boundary_conditions=conditions_for(mesh, _CONDITIONS))
    assert isinstance(sn.bc[Face(0, -1)], ZeroMap)

    rng = np.random.default_rng(42)
    # S4-amendment: the probe is an HONEST Γ₊ element — (ng=1, ny=3)
    # trailing, the declared trace shape (the bound ZeroMorphism emits its
    # DECLARED codomain zero, not an echo of arbitrary probe trailing).
    psi = rng.uniform(0.5, 2.0, size=(quad_2d.n_ordinates, 1, 3))
    inflow = np.flatnonzero(quad_2d.mu_x > 0.0)
    outflow = np.flatnonzero(quad_2d.mu_x < 0.0)
    out = sn.bc[Face(0, -1)].apply(psi[outflow])
    assert out.shape == (inflow.size, 1, 3), (
        f"vacuum on xmin emitted {out.shape}; the narrowed codomain is Γ₋."
    )
    np.testing.assert_array_equal(out, 0.0)


def test_2d_cartesian_reflective_ymax_returns_narrowed_permutation(quad_2d):
    r"""Reflective on ymax: the realized operator returns ``psi[ref][inflow]``,
    the pre-B3.2 full-face gather RESTRICTED to :math:`\Gamma_-`.

    RE-POSED at B3.2. The reference is the pre-B3.2 full-face gather with the
    inflow rows selected — which is exactly the bit-identity claim the phase
    makes at the mesh-wired operator — and its partner map is the independent
    geometric reference (§7d.3), built without ``positions_of`` and without any
    production pairing derivation, so neither a remap error nor a pairing
    error can cancel against it.
    """
    mesh = Mesh2D(
        edges_x=np.linspace(0, 1, 5), edges_y=np.linspace(0, 1, 4),
        mat_map=np.zeros((4, 3), dtype=int),
        face_roles={
            Face(0, -1): MirrorDeck(),
            Face(0, +1): MirrorDeck(),
            Face(1, -1): MirrorDeck(),
            Face(1, +1): MirrorDeck(),
        },
    )
    sn = SNProblem(mesh, quad_2d, placeholder_materials(), boundary_conditions=conditions_for(mesh, _CONDITIONS))
    assert isinstance(sn.bc[Face(1, +1)], ScaledOrdinatePermutation) and sn.bc[Face(1, +1)].alpha == 1.0

    rng = np.random.default_rng(1)
    psi = rng.standard_normal(size=(quad_2d.n_ordinates, 4, 2))
    inflow = sn.half_range(Face(1, +1)).inflow.array()
    outflow = sn.half_range(Face(1, +1)).outflow.array()
    expected = psi[mirror_partner_indices(quad_2d, "y")][inflow]
    np.testing.assert_array_equal(sn.bc[Face(1, +1)].apply(psi[outflow]), expected)


def test_2d_reflective_y_face_builds_y_axis_permutation(quad_2d):
    r"""A y-face's reflective law reflects across the Y axis — structurally.

    The pre-C4 ``_resolve_one`` mapped every non-y face to axis ``"x"``
    via a hand-listed membership test (``"y" if face in ("ymin",
    "ymax") else "x"``) — correct at d≤2 by string coincidence, but a
    z-face would have silently built the X-axis permutation (the wrong
    reflection partner — vv Mode-9 class). Post-C4 the axis IS the
    label's own ``AXIS_NAMES[axis_index]``.

    RE-POSED at **B3.2**: the realized permutation now lives on the REDUCED
    ordinate axis, so the pinned value is
    ``local_positions(mirror_partner[inflow], outflow)`` rather than the
    full-face partner map itself. The non-vacuity guard is re-posed with
    it, and STRENGTHENED — the pre-B3.2 guard ("x and y reflection maps
    differ") is no longer sufficient, because the narrowing could in principle
    collapse two distinct full-face maps onto the same reduced one. The guard
    asked here is the one that actually matters: on THIS face, does the WRONG
    axis produce a different narrowed permutation (or refuse outright)?
    """
    mesh = Mesh2D(
        edges_x=np.linspace(0, 1, 5), edges_y=np.linspace(0, 1, 4),
        mat_map=np.zeros((4, 3), dtype=int),
        face_roles={
            Face(0, -1): MirrorDeck(),
            Face(0, +1): MirrorDeck(),
            Face(1, -1): MirrorDeck(),
            Face(1, +1): MirrorDeck(),
        },
    )
    sn = SNProblem(mesh, quad_2d, placeholder_materials(), boundary_conditions=conditions_for(mesh, _CONDITIONS))
    for face, axis, wrong_axis in (
        (Face(1, -1), "y", "x"), (Face(1, +1), "y", "x"), (Face(0, -1), "x", "y"),
    ):
        inflow = sn.half_range(face).inflow.array()
        outflow = sn.half_range(face).outflow.array()
        expected = local_positions(
            mirror_partner_indices(quad_2d, axis)[inflow], outflow,
        )
        # Non-vacuity, per face and IN THE NARROWED COORDINATES: the wrong
        # axis must be distinguishable here, else the pin proves nothing.
        try:
            wrong = local_positions(
                mirror_partner_indices(quad_2d, wrong_axis)[inflow], outflow,
            )
        except KeyError:
            pass  # the wrong axis maps Γ₋ off Γ₊ entirely — production refuses
        else:
            if np.array_equal(wrong, expected):
                pytest.fail(
                    f"vacuous pin at {face!r}: the {axis!r} and {wrong_axis!r} "
                    f"reflection maps agree once narrowed to this face's "
                    f"half-traces."
                )
        perm = _angular_factor(sn.bc[face].inner)
        assert isinstance(perm, PermutationOperator)
        np.testing.assert_array_equal(perm.perm, expected)


def test_2d_cartesian_construction_populates_trace(quad_2d):
    """SNProblem on a Cartesian mesh populates the unified trace of :attr:`method_space`.
    Carries the per-face inflow indices used by the realizer.
    """
    mesh = Mesh2D(
        edges_x=np.linspace(0, 1, 5), edges_y=np.linspace(0, 1, 4),
        mat_map=np.zeros((4, 3), dtype=int),
        face_roles={face: MirrorDeck() for face in (Face(0, -1), Face(0, +1), Face(1, -1), Face(1, +1))},
    )
    sn = SNProblem(mesh, quad_2d, placeholder_materials(), boundary_conditions=conditions_for(mesh, _CONDITIONS))
    assert sn.method_space.trace is not None
    assert tuple(face.key for face in sn.faces) == (Face(0, -1), Face(0, +1), Face(1, -1), Face(1, +1))
    # xmin: inflow ordinates have mu_x > 0
    np.testing.assert_array_equal(
        sn.half_range(Face(0, -1)).inflow.array(),
        np.flatnonzero(quad_2d.mu_x > 0.0),
    )


# ─────────────────────────────────────────────────────────────────────
# 1-D Cartesian: realizer wiring through bc["xmin"] / bc["xmax"]
# ─────────────────────────────────────────────────────────────────────


def test_1d_cartesian_vacuum_right_is_the_zero_map(quad_1d):
    r"""1-D slab with vacuum on right: the realized operator is the zero map
    :math:`\Gamma_+ \to \Gamma_-`.

    RE-POSED at **B3.2** from "zeros only the inflow rows, passes the rest
    through" — see the 2-D sibling for why the pass-through claim retired.
    """
    geom = StructuredGeometry.slab((0.0, 2.0), (0,), left=MirrorDeck(), right=0)
    mesh = Mesher(geom).partition(CellsByCount.uniform_width(8)).mesh
    sn = SNProblem(mesh, quad_1d, placeholder_materials(), boundary_conditions=conditions_for(mesh, _CONDITIONS))
    assert isinstance(sn.bc[Face(0, +1)], ZeroMap)

    # S4-amendment: an honest Γ₊ element carries the declared ng=1 tail.
    psi = np.arange(quad_1d.n_ordinates, dtype=float).reshape(quad_1d.n_ordinates, 1)
    inflow = np.flatnonzero(quad_1d.mu_x < 0.0)
    outflow = np.flatnonzero(quad_1d.mu_x > 0.0)
    out = sn.bc[Face(0, +1)].apply(psi[outflow])
    assert out.shape == (inflow.size, 1)
    np.testing.assert_array_equal(out, 0.0)


# ─────────────────────────────────────────────────────────────────────
# C4 (#220): the bc-dict inventory IS the face inventory
# ─────────────────────────────────────────────────────────────────────


def test_bc_inventory_equals_face_layout_across_geometries(quad_1d, quad_2d):
    """``set(sn.bc) == set(angular_trace.layout.blocks)`` — by construction.

    Both sides derive from ``face_labels`` through the SAME
    ``face_of_endpoint`` crosswalk, so the BC inventory and the
    face layout cannot drift. Entry counts: slab 2, 2-D Cartesian 4,
    sphere 1, cylinder 1 (issue #220 acceptance). The 1-D inventories
    carry NO y-entries — the pre-C4 degenerate y-placeholders (a
    realized no-op ``ReflectiveBoundary(axis="y")`` pair no production
    code ever read) are retired, dict misses fail loud below.
    """
    slab = SNProblem(
        Mesher(StructuredGeometry.slab(
            (0.0, 1.0), (0,), left=MirrorDeck(), right=MirrorDeck(),
        )).partition(CellsByCount.uniform_width(4)).mesh,
        quad_1d, placeholder_materials(),
    )
    two_d = SNProblem(
        (_carrier1 := Mesh2D(edges_x=np.linspace(0, 1, 5), edges_y=np.linspace(0, 1, 4),
               mat_map=np.zeros((4, 3), dtype=int),
               face_roles={face: MirrorDeck() for face in (Face(0, -1), Face(0, +1), Face(1, -1), Face(1, +1))})),
        quad_2d, placeholder_materials(), boundary_conditions=conditions_for(_carrier1, _CONDITIONS),
    )
    sphere = SNProblem(
        Mesher(StructuredGeometry.sphere(
            (0.1, 1.0), (0,), inner=1, outer=1,
        )).partition(CellsByCount.uniform_width(5)).mesh,
        quad_1d, placeholder_materials(), boundary_conditions=_REFLECTING_CURVED,
    )
    cylinder = SNProblem(
        Mesher(StructuredGeometry.cylinder(
            (0.1, 1.0), (0,), inner=1, outer=1,
        )).partition(CellsByCount.uniform_width(5)).mesh,
        Quadrature.folded_product(n_mu=4, n_phi=8), placeholder_materials(), boundary_conditions=_REFLECTING_CURVED,
    )
    expected = {
        "slab": (slab, {Face(0, -1), Face(0, +1)}),
        "2d": (two_d, {Face(0, -1), Face(0, +1), Face(1, -1), Face(1, +1)}),
        "sphere": (sphere, {Face(0, +1)}),
        "cylinder": (cylinder, {Face(0, +1)}),
    }
    for name, (sn, faces) in expected.items():
        if set(sn.bc) != faces:
            pytest.fail(f"{name}: bc keys {set(sn.bc)} != {faces}")
        if set(sn.bc) != set(sn.angular_trace.layout.blocks):
            pytest.fail(f"{name}: bc keys drift from angular_trace.layout")


def test_bc_dict_misses_and_retired_attributes_fail_loud(quad_1d):
    """Negatives: a face that doesn't exist is a ``KeyError`` (plain
    dict — no masking default), and the retired named attributes are
    ``AttributeError`` (no silent ``None`` placeholder survives; a read-through
    ``@property`` reappearing would be a deprecation outliving its
    cycle).
    """
    slab = SNProblem(
        Mesher(StructuredGeometry.slab(
            (0.0, 1.0), (0,), left=MirrorDeck(), right=MirrorDeck(),
        )).partition(CellsByCount.uniform_width(4)).mesh,
        quad_1d, placeholder_materials(),
    )
    with pytest.raises(KeyError):
        slab.bc[Face(1, -1)]
    for retired in (
        "bc_left", "bc_right", "bc_xmin", "bc_xmax", "bc_ymin", "bc_ymax",
    ):
        with pytest.raises(AttributeError):
            getattr(slab, retired)


# ─────────────────────────────────────────────────────────────────────
# 1-D curvilinear: realizer path (Issue #188 / C188.3)
# ─────────────────────────────────────────────────────────────────────


def test_1d_spherical_vacuum_routes_through_realizer(quad_1d):
    r"""Spherical vacuum routes through :class:`SNBoundaryRealizer`. A
    solid sphere has exactly ONE boundary — the outer radius
    (``xmax``); the pole r=0 is the angular closure's regularity
    condition, not a BC face. The angular trace therefore
    carries only the ``xmax`` face, and the ``bc`` dict has NO pole
    entry (structurally absent).

    RE-POSED at **B3.2**: the realizer's vacuum branch returns the zero map
    :math:`\Gamma_+ \to \Gamma_-` (a :class:`ZeroMorphism`), not an
    ``IncomingOrdinateMaskTensor`` lifted into a tensor product. The
    routing claim — curvilinear meshes go through the SAME realizer path as
    Cartesian ones — is what this test is for and it is unchanged; only the
    object at the end of that path moved.
    """
    geom = StructuredGeometry.sphere((0.1, 1.0), (0,), inner=1, outer=0)
    mesh = Mesher(geom).partition(CellsByCount.uniform_width(5)).mesh
    sn = SNProblem(mesh, quad_1d, placeholder_materials(), boundary_conditions=conditions_for(mesh, _CONDITIONS))
    # Realizer path: the entry is the realized 1-arg op — since B3.2 the honest
    # ``Γ₊ → Γ₋`` zero map (no tensor-product lift: there is no full-face
    # projector left to decompose).
    assert isinstance(sn.bc[Face(0, +1)], ZeroMap)
    assert isinstance(sn.bc[Face(0, +1)].inner, ZeroMorphism)
    # Issue #176 / C176.1 dropped the _quadrature attribute entirely.
    assert not hasattr(sn.bc[Face(0, +1)], "_quadrature")
    # ONE boundary: no inner-face entry at the pole (C4 — structurally
    # absent, not None).
    assert set(sn.bc) == {Face(0, +1)}
    # The unified trace carries only the outer ``xmax`` face.
    assert sn.method_space.trace is not None
    assert tuple(face.key for face in sn.faces) == (Face(0, +1),)
    # The outer-face inflow indices are the mu_x < 0 ordinates
    # (Ω · n_xmax = +mu_x; inflow iff Ω · n < 0).
    expected_inflow = np.flatnonzero(quad_1d.mu_x < 0.0)
    np.testing.assert_array_equal(
        sn.half_range(Face(0, +1)).inflow.array(),
        expected_inflow,
    )

    # B3.2: the zero map onto Γ₋ — the whole image, not a masked full face.
    # S4-amendment: an honest Γ₊ element carries the declared ng=1 tail.
    psi = np.arange(quad_1d.n_ordinates, dtype=float).reshape(quad_1d.n_ordinates, 1) + 1.0
    outflow = sn.half_range(Face(0, +1)).outflow.array()
    out = sn.bc[Face(0, +1)].apply(psi[outflow])
    assert out.shape == (expected_inflow.size, 1)
    np.testing.assert_array_equal(out, 0.0)


def test_1d_cylindrical_one_boundary_outer_reflective():
    """A solid cylinder has ONE boundary — the outer radius (``xmax``).
    Any law on the inner face is moot: the centreline
    is a geometry-forced symmetry handled by the angular closure,
    not an externally-imposed BC. So the ``bc`` dict has no pole
    entry, and only the outer reflective BC is realized. The
    :class:`ReflectiveBoundary` branch produces a
    :class:`PermutationOperator`, carried with no bound quadrature.

    RE-POSED at **B3.2**: the permutation is on the REDUCED ordinate axis, so
    its table is ``local_positions(mirror_partner[inflow], outflow)`` and its
    length is :math:`|\\Gamma_+|`. Both the structural pin and the value pin
    move with it; the reference stays the pre-B3.2 full-face gather,
    restricted, with the partner map from the independent geometric
    reference (§7d.3).
    """
    geom = StructuredGeometry.cylinder(
        (0.1, 1.0), (0,), inner=1, outer=1,
    )
    mesh = Mesher(geom).partition(CellsByCount.uniform_width(5)).mesh
    quad = Quadrature.folded_product(n_mu=4, n_phi=8)
    sn = SNProblem(mesh, quad, placeholder_materials(), boundary_conditions=conditions_for(mesh, _CONDITIONS))
    # ONE boundary: no inner-face entry at the pole (the inner-face
    # law on the mesh is ignored — the axis is the pole
    # closure's regularity condition, always symmetric by geometry).
    assert set(sn.bc) == {Face(0, +1)}
    assert sn.method_space.trace is not None
    assert tuple(face.key for face in sn.faces) == (Face(0, +1),)
    # Outer face: realizer path; the entry is a realized 1-arg op,
    # post-T.1 lifted into ``Permutation ⊗ Identity``.
    assert isinstance(sn.bc[Face(0, +1)], ScaledOrdinatePermutation)
    outer_perm = _angular_factor(sn.bc[Face(0, +1)].inner)
    assert isinstance(outer_perm, PermutationOperator)
    assert not hasattr(sn.bc[Face(0, +1)], "_quadrature")
    inflow = sn.half_range(Face(0, +1)).inflow.array()
    outflow = sn.half_range(Face(0, +1)).outflow.array()
    np.testing.assert_array_equal(
        outer_perm.perm,
        local_positions(mirror_partner_indices(quad, "x")[inflow], outflow),
    )
    assert outer_perm.perm.size == outflow.size < quad.n_ordinates

    # Bit-equivalence: the operator's 1-arg apply matches the
    # ReflectiveBoundary semantics — ``psi[mirror_partner]`` RESTRICTED to
    # Γ₋, which is the pre-B3.2 value this face's consumer actually read.
    rng = np.random.default_rng(7)
    psi = rng.standard_normal(size=(quad.n_ordinates, 2))
    np.testing.assert_array_equal(
        sn.bc[Face(0, +1)].apply(psi[outflow]),
        psi[mirror_partner_indices(quad, "x")][inflow],
    )


# ─────────────────────────────────────────────────────────────────────
# The realizer table (replaces the retired registry contract)
# ─────────────────────────────────────────────────────────────────────
#
# ``test_registry_contains_only_vacuum_and_reflective`` pinned ``SNProblem.BOUNDARY_OPERATOR_REGISTRY`` to
# ``{"vacuum", "reflective"}``, "the kinds the legacy SNProblem accepted": the string registry is retired with the tag
# vocabulary (wave 2 S2b), and its successor, the sealed realizer table ``SN_REALIZERS``, is gated where it lives
# (``test_sn_boundary_realizer.py``: the table's membership, its unregistered-unit door, its admission rows). The "adding
# white/periodic/albedo requires sweep-side wiring" premise is gone with it: white and the translation wrap realize to typed
# operators the sweep schedule and the boundary operator read.


def test_a_half_declared_translation_pair_is_refused():
    """A translation quotient is symmetric: a face glued to a partner that is not glued back is not an identification, and the
    refusal comes before any SN object exists (the geometry's own role check, a ``DeckError``): the boundary block is never built
    with an outflow consumed twice.

    Re-posed from ``test_unknown_bc_kind_raises_valueerror`` ("'reflective'.*'vacuum'" listed the registry's two kinds when a
    periodic tag was met), whose subject, the registry's kind list, is retired."""
    from orpheus.geometry.deck import DeckError

    with pytest.raises(DeckError, match="partner"):
        StructuredGeometry.slab((0.0, 1.0), (0,), left=TranslationDeck(), right=MirrorDeck())
