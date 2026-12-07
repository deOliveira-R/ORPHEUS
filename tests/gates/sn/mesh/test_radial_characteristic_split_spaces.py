r"""B.1b — the split ψ½ ray spaces (System B's interior ⊕ boundary layout).

Space-level gates for the two radial direct sums of the ψ½ ray, one summand per
``(level, sign)`` leg: :func:`~orpheus.numerics.spaces.radial_characteristic_space.radial_interior_space`
(the ``cells`` legs, ``G_sd = V_cell``) and
:func:`~orpheus.numerics.spaces.radial_characteristic_space.radial_boundary_space`
(the ``corner`` legs, ``G = V(r = R)``) — the substrate for posing the ψ½ ray as
its own composite.

The layout oracle is a **hand-known arange fingerprint**: the two sums read the ONE
shared ``_leg_keys`` walk, so the arange pins the layout
order and the offsets against a value computed independently of production.

⚠ **Mandatory config-blindness fixture (test-architect
``coupled_operator_b1_split_verification.md``):** the sphere carries ONE level,
so a per-level-position offset bug (``2*pos → pos``) is INVISIBLE on it
(``pos ∈ {0}`` ⇒ ``2·0 = 0``). A MULTI-LEVEL synthetic ``(0, 2, 5)``
fixture (non-contiguous levels) is required — such a bug reds it while staying
green on the sphere, and the asymmetry IS the evidence.

vv Mode-8 discipline: ``np.testing.assert_*`` / ``pytest.raises`` only (no bare
``assert`` on numerical claims — the canonical invocation is ``python -O``).

Since layer DAG Phase 4 (2026-11-01) the file's tail holds five rows moved from
tests/gates/transport/test_radial_characteristic_field.py, whose subject is the problem's composite ψ½ space.
"""

from __future__ import annotations

import numpy as np
import pytest

from orpheus.geometry import CoordSystem, StructuredGeometry
from orpheus.mesh import CellsByCount, Mesher
from orpheus.numerics.quadrature import Quadrature
from orpheus.numerics.axis import EnergyAxis
from orpheus.numerics.direct_sum import DirectSumSpace
from orpheus.numerics.factor import Factor, Kind
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.spaces.radial_characteristic_space import leg_label, radial_boundary_space, radial_interior_space
from orpheus.sn.problem import SNProblem
from tests.gates.sn._test_helpers import placeholder_materials, CURVED_REFLECTIVE, radial_leg_view, reflective_role
from tests.gates._exterior import conditions_for
from orpheus.transport.radial_characteristic_field import RadialCharacteristicField

pytestmark = pytest.mark.foundation

#: A GRADED (non-uniform) cell-volume vector — so ``tile(V, ng)`` (interior) and
#: ``full(*, V[-1])`` (boundary) differ bit-exactly and the metric-partition
#: mutation bites (a uniform V would make the two metrics coincide).
_CV = np.array([0.065, 0.458, 1.244, 2.422])
_NG, _NX = 2, 4
_SPHERE_LEVELS: tuple[int, ...] = (0,)  # the production carrying instance
_MULTI_LEVELS: tuple[int, ...] = (0, 2, 5)  # the config-blindness fixture


def _energy() -> Factor:
    """The problem's bulk energy factor, ``_NG`` groups: the factor every summand of the two sums reuses."""
    return Factor.whole_on(EnergyAxis.synthetic(_NG), Kind.MEASURE, VarianceChart.DENSITY)


def _interior(levels: tuple[int, ...], cell_volumes: np.ndarray = _CV) -> DirectSumSpace:
    return radial_interior_space(levels, _energy(), _NX, cell_volumes)


def _boundary(levels: tuple[int, ...], cell_volumes: np.ndarray = _CV) -> DirectSumSpace:
    return radial_boundary_space(levels, _energy(), _NX, cell_volumes)


def _legs(levels: tuple[int, ...]) -> list[tuple[int, int]]:
    """The canonical ``(level, sign)`` leg order: level ascending, sign ∈ (-1, +1)."""
    return [(lvl, s) for lvl in levels for s in (-1, +1)]


# ── Mesh builders (replicated from test_radial_characteristic_carrier) ──


def _mesh_1d(coord: CoordSystem, quad, *, nx: int = 4, ng: int = 2) -> SNProblem:
    # Reflective on every boundary point: both slab faces; on a solid body
    # the r = 0 pole/axis is an interior point and carries no law.
    geometry = StructuredGeometry.uniform_boundary(coord, (0.0, 1.0), (0,), reflective_role(coord))
    mesh = Mesher(geometry).partition(CellsByCount.uniform_width(nx)).mesh
    return SNProblem(mesh, quad, placeholder_materials(ng=ng), boundary_conditions=conditions_for(mesh, CURVED_REFLECTIVE))


def _sphere() -> SNProblem:
    """Sphere-GL: τ_raw,0 ≈ 0.42 ∈ (0, 1) — the CARRYING instance (1 level)."""
    return _mesh_1d(CoordSystem.SPHERICAL, Quadrature.gauss_legendre(4))


def _cyl_folded() -> SNProblem:
    """Cylinder on the admitted folded family — carrying on EVERY level.

    (Until Q5.6.3 this file held the two non-carrying cylinder fixtures;
    the admission flip made them unconstructible — their refusals are
    gated in ``test_cylindrical_quadrature_admission.py``.)"""
    return _mesh_1d(
        CoordSystem.CYLINDRICAL, Quadrature.folded_product(n_mu=2, n_phi=4),
    )


def _slab() -> SNProblem:
    """Cartesian: never carries."""
    return _mesh_1d(CoordSystem.CARTESIAN, Quadrature.gauss_legendre(4))


# ── Construction + identity ──


class TestRadialSumConstruction:
    def test_the_sums_shapes_sum_to_the_combined_layout(self) -> None:
        i = _interior(_MULTI_LEVELS)
        b = _boundary(_MULTI_LEVELS)
        n_legs = len(_MULTI_LEVELS) * 2
        np.testing.assert_array_equal(i.shape, (n_legs * _NG * _NX,))
        np.testing.assert_array_equal(b.shape, (n_legs * _NG,))
        # The two shapes sum to the hand-known combined ψ½ layout size (per
        # leg: cells ng·nx + corner ng); the composite space is (ni + nb,).
        np.testing.assert_equal(
            i.shape[0] + b.shape[0], n_legs * (_NG * _NX + _NG),
        )

    def test_identity_is_name_shape(self) -> None:
        i1 = _interior(_SPHERE_LEVELS)
        i2 = _interior(_SPHERE_LEVELS)
        b = _boundary(_SPHERE_LEVELS)
        if i1 != i2 or hash(i1) != hash(i2):
            pytest.fail("(name, shape) identity: two equal-input builds differ")
        if i1 == b:
            pytest.fail("interior and boundary sums must have distinct names")
        # The identity is content identity: a different cell-volume vector (the
        # metric) is a different interior sum, whose shape is unchanged.
        other = _interior(_SPHERE_LEVELS, 2.0 * _CV)
        if other.shape != i1.shape or other == i1:
            pytest.fail("a different metric must mint a different interior sum of the same shape")
        # The name carries a CONTENT digest suffix (never pin the full literal,
        # R4); the readable half is the legs' labels.
        for space in (i1, b):
            if not (space.name.startswith("dsum(") and "level0-" in space.name and "#" in space.name):
                pytest.fail(f"the name {space.name!r} does not carry the legs and a content digest")

    def test_empty_levels_rejected(self) -> None:
        with pytest.raises(ValueError, match="levels is empty"):
            _interior(())

    def test_nonascending_levels_rejected(self) -> None:
        with pytest.raises(ValueError, match="strictly ascending"):
            _boundary((2, 0))

    def test_cell_volumes_must_be_spd(self) -> None:
        with pytest.raises(ValueError, match="strictly positive"):
            _interior(_SPHERE_LEVELS, np.array([0.0, 1.0, 1.0, 1.0]))

    @pytest.mark.parametrize("bad", [np.nan, np.inf, -np.inf])
    @pytest.mark.parametrize("build", [_interior, _boundary], ids=["interior", "boundary"])
    def test_cell_volumes_must_be_finite(self, build, bad) -> None:
        r"""A non-finite volume is refused AS non-finite, by both sums (``nan <= 0`` is False, so the positivity check read it as valid and the retired group-uniformity
        refusal then misdiagnosed it as "the metric varies over the groups"). The positive control: the finite volumes build."""
        build(_SPHERE_LEVELS, np.array([1.0, 2.0, 3.0, 4.0]))
        with pytest.raises(ValueError, match="must be finite"):
            build(_SPHERE_LEVELS, np.array([1.0, bad, 1.0, 1.0]))


# ── G-B1: layout fidelity via HAND-KNOWN arange fingerprint ──


class TestLayoutFidelityArangeFingerprint:
    """Each ``(level, sign)`` leg maps to a CONTIGUOUS, hand-known arange
    range (legs in level-ascending, sign ∈ (-1, +1) order), read by the leg's
    label through the sum's own slice. The multi-level fixture is the
    load-bearing case (the sphere is offset-blind at one level)."""

    @pytest.mark.parametrize("levels", [_SPHERE_LEVELS, _MULTI_LEVELS])
    def test_interior_slots_are_hand_known_aranges(self, levels) -> None:
        i = _interior(levels)
        buf = np.arange(i.shape[0], dtype=float)
        block = _NG * _NX
        for leg_idx, (level, sign) in enumerate(_legs(levels)):
            expected = np.arange(
                leg_idx * block, (leg_idx + 1) * block, dtype=float,
            ).reshape(_NG, _NX)
            np.testing.assert_array_equal(radial_leg_view(i, buf, level, sign), expected)

    @pytest.mark.parametrize("levels", [_SPHERE_LEVELS, _MULTI_LEVELS])
    def test_boundary_slots_are_hand_known_aranges(self, levels) -> None:
        b = _boundary(levels)
        buf = np.arange(b.shape[0], dtype=float)
        block = _NG
        for leg_idx, (level, sign) in enumerate(_legs(levels)):
            expected = np.arange(
                leg_idx * block, (leg_idx + 1) * block, dtype=float,
            )
            np.testing.assert_array_equal(radial_leg_view(b, buf, level, sign), expected)

    def test_unknown_level_and_sign_reject(self) -> None:
        i = _interior(_SPHERE_LEVELS)
        buf = np.zeros(i.shape[0])
        with pytest.raises(KeyError, match="is not a block"):
            radial_leg_view(i, buf, 7, -1)  # level 7 not carrying: the sum's own lookup of a label it does not hold
        with pytest.raises(ValueError, match="sign must be"):
            radial_leg_view(i, buf, 0, 0)  # sign 0 illegal


# ── G-B3: metric partition + conservation (ERR-067-adjacent gauge) ──


class TestMetricPartition:
    def test_interior_metric_is_tile_v_cell(self) -> None:
        i = _interior(_MULTI_LEVELS)
        expected = np.concatenate([np.tile(_CV, _NG)] * (len(_MULTI_LEVELS) * 2))
        np.testing.assert_array_equal(i.metric_diagonal(), expected)

    def test_boundary_metric_is_v_at_outer_radius(self) -> None:
        b = _boundary(_MULTI_LEVELS)
        expected = np.full(len(_MULTI_LEVELS) * 2 * _NG, _CV[-1])
        np.testing.assert_array_equal(b.metric_diagonal(), expected)


# ── G-C2: mesh presence = ray-carrying (the new SNProblem properties) ──


class TestMeshPresence:
    def test_sphere_carries_both_split_spaces_aligned_with_composite(self) -> None:
        sn = _sphere()
        i = sn.radial_characteristic_interior_space
        b = sn.radial_characteristic_boundary_space
        c = sn.radial_characteristic_field_space
        if i is None or b is None or c is None:
            pytest.fail("sphere must carry the ψ½ spaces (R12a)")
        legs = tuple(leg_label(0, sign) for sign in (-1, +1))
        if not (i.summand_labels == b.summand_labels == legs):
            pytest.fail(f"leg mismatch: {i.summand_labels} / {b.summand_labels}")
        # The split shapes sum to the composite space's flat size (4e — the
        # composite is the successor of the retired unified space).
        np.testing.assert_array_equal(
            (i.shape[0] + b.shape[0],), c.shape,
        )

    def test_folded_cylinder_carries_both_split_spaces_aligned_with_composite(
        self,
    ) -> None:
        """Q5.6.3 — the multi-level twin of the sphere presence gate."""
        sn = _cyl_folded()
        i = sn.radial_characteristic_interior_space
        b = sn.radial_characteristic_boundary_space
        c = sn.radial_characteristic_field_space
        if i is None or b is None or c is None:
            pytest.fail("folded cylinder must carry the ψ½ spaces (R12a)")
        n_levels = len(sn.quad.level_indices)
        legs = tuple(leg_label(p, sign) for p in range(n_levels) for sign in (-1, +1))
        if i.summand_labels != legs or b.summand_labels != legs:
            pytest.fail(f"leg mismatch: {i.summand_labels} / {b.summand_labels}")
        np.testing.assert_array_equal(
            (i.shape[0] + b.shape[0],), c.shape,
        )

    @pytest.mark.parametrize("mesh_fn", [_slab])
    def test_noncarrying_meshes_have_no_split_spaces(self, mesh_fn) -> None:
        sn = mesh_fn()
        # The presence trichotomy is single-sourced: no composite → no split.
        if sn.radial_characteristic_field_space is not None:
            pytest.skip("mesh unexpectedly carries a seed level")
        if sn.radial_characteristic_interior_space is not None:
            pytest.fail("non-carrying mesh has an interior split space")
        if sn.radial_characteristic_boundary_space is not None:
            pytest.fail("non-carrying mesh has a boundary split space")

    def test_split_spaces_are_cached(self) -> None:
        sn = _sphere()
        if sn.radial_characteristic_interior_space is not sn.radial_characteristic_interior_space:
            pytest.fail("interior space is not cached (one instance per mesh)")
        if sn.radial_characteristic_boundary_space is not sn.radial_characteristic_boundary_space:
            pytest.fail("boundary space is not cached")


# ── Moved from tests/gates/transport/test_radial_characteristic_field.py by layer DAG Phase 4 (2026-11-01): the rows whose
# subject is the SN problem's composite ψ½ space (content equals the problem's mint, members are its cached split
# spaces, presence and caching, the absent space refused). Class names kept, so the ids keep their tails; the meshes
# are this file's ``_sphere`` / ``_slab``, the same as the source file's. The composite FIELD's own algebra stays in
# transport, posed on hand-built spaces.


class TestCompositeConstruction:


    def test_derived_space_content_equals_the_carrier_mint(self) -> None:
        sn = _sphere()
        c = RadialCharacteristicField.flux_zeros(sn.radial_characteristic_field_space)
        if c.space != sn.radial_characteristic_field_space:
            pytest.fail("derived composite space must content-equal the mint")


class TestPresence:
    def test_flux_zeros_refuses_the_noncarrying_mesh_none_space(self) -> None:
        """R12a presence gate, post-S5: a non-carrying mesh's cached
        ``radial_characteristic_field_space`` is ``None``, and the
        composite allocator REFUSES it with the presence diagnosis (the
        pre-S5 spelling raised inside the leaf factory; the space-keyed
        allocators diagnose at the member-space parse)."""
        with pytest.raises(ValueError, match="System B is absent"):
            RadialCharacteristicField.flux_zeros(
                _slab().radial_characteristic_field_space
            )

    def test_source_zeros_shares_the_same_presence_gate(self) -> None:
        with pytest.raises(ValueError, match="System B is absent"):
            RadialCharacteristicField.source_zeros(None)


class TestRadialCharacteristicFieldSpace:
    r"""``SNProblem.radial_characteristic_field_space`` — System B's member space.

    The DP1 ruling realized: the SAME family-blind ``DirectSumSpace`` class
    System A uses, instantiated over the two split ψ½ spaces. The identity
    name is the family rule (CS4b S4): ``dsum(interior ⊕ boundary)#<digest>`` folded from
    the MEMBER spaces' content — the pre-S4 ``"radial_characteristic"``
    role tag left the space name (G2.3: role is class identity; the role
    lives on ``RadialCharacteristicField``). The metric rows exercise the
    ``_rebuild`` presence-dispatch 2-BLOCK arm on the REAL composite (before
    B.2b this path raised — ``_rebuild`` always passed the seed kwarg to a
    hook that has none); the FullField row pins the 3-slot arm byte-identical
    (test-architect G-b2: exercise BOTH arms). Space ``==`` is
    ``(name, shape)``-only (Mode-12 note), so member identity is asserted
    with ``is``, and every value row is ``array_equal`` (bit-id — a re-label
    moves no arithmetic).
    """


    def test_member_spaces_are_the_split_instances(self) -> None:
        # Space == is (name, shape)-only — assert the MEMBER identity with
        # ``is`` (the cached split spaces, one instance per mesh).
        sn = _sphere()
        space = sn.radial_characteristic_field_space
        if space.summand("interior") is not sn.radial_characteristic_interior_space:
            pytest.fail("interior member is not THE cached interior split space")
        if space.summand("boundary") is not sn.radial_characteristic_boundary_space:
            pytest.fail("trace member is not THE cached boundary split space")
        if hasattr(space, "radial_characteristic_space"):
            pytest.fail("the direct sum still exposes a third-slot field — "
                        "the B.2d eviction leaked into the space class")

    def test_presence_and_caching(self) -> None:
        if _slab().radial_characteristic_field_space is not None:
            pytest.fail("a non-carrying mesh has no System B, hence no space")
        sn = _sphere()
        if (sn.radial_characteristic_field_space
                is not sn.radial_characteristic_field_space):
            pytest.fail("the composite space must be cached (one per mesh)")
