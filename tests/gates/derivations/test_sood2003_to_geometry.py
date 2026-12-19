r"""Foundation tests for :meth:`La13511Case.to_geometry`.

The Phase B adapter on
:mod:`orpheus.derivations.continuous.sood_registry.sood2003` lifts the
published critical dimension off ``GeometrySpec`` (a registry-truth
artefact) onto :class:`La13511Truth` and provides
:meth:`La13511Case.to_geometry` to build a new-API
:class:`~orpheus.geometry.domain.Domain`
on demand.

These tests cover:

* Slab (1G): full-width cm + vacuum-vacuum laws, a Cartesian geometry
  with two boundary points.
* Sphere (1G): a solid sphere of radius cm + one outer vacuum law.
* Cylinder (1G): a solid cylinder of radius cm + one outer vacuum law.
* Infinite-medium: raises :class:`ValueError` pointing the caller at
  ``MomentSpace.solve_kinf`` / ``solve_homogeneous_infinite``.
* Round-trip consistency: the new-API extent ``breakpoints[-1] -
  breakpoints[0]`` matches the legacy ``geometry_spec.domain_extent_cm``
  to machine precision modulo author transcription rounding.
* The cases' citations are gated in
  ``tests/gates/derivations/test_registry_citations_resolve.py``.
"""
from __future__ import annotations

from tests._harness.faces import roles_in_face_order
import math

import pytest

from orpheus.derivations.continuous.sood_registry import (
    SOOD2003_CASES,
    PUA_1_0_IN,
    PUA_1_0_SL,
    PUB_1_0_CY_STUB,
    PU_2_0_IN,
    UA_1_0_CY_STUB,
    UA_1_0_SL_STUB,
    UA_1_0_SP_STUB,
)
from orpheus.derivations.common.continuous_reference import VACUUM_EXTERIOR, VACUUM_TAG
from orpheus.geometry.spatial_group import coord_of
from orpheus.geometry.deck import tags_of
from orpheus.geometry import CoordSystem, Domain


# ═══════════════════════════════════════════════════════════════════
# Slab adapter — full-width cm, vacuum-vacuum BCs
# ═══════════════════════════════════════════════════════════════════


@pytest.mark.foundation
def test_slab_to_geometry_full_width_with_vacuum_bcs() -> None:
    r"""1G slab case: ``to_geometry()`` returns a slab with full-width cm.

    For ``Ua-1-0-SL`` (U-235 (a), 1G isotropic, ``c=1.30``):

    * ``truth.critical_dimension_mfp = 0.93772556`` (half-thickness in mfp).
    * ``Σ_t = 0.32640``.
    * Expected full slab width: :math:`2 \cdot 0.93772556 / 0.32640
      = 5.74586815...` cm.

    The geometry must be a slab with one interval of that full-width cm
    and vacuum-vacuum laws.
    """
    case = UA_1_0_SL_STUB
    geom = case.to_geometry()

    sigma_t = float(case.materials[0].SigT[0])
    expected_full_width_cm = 2.0 * case.truth.critical_dimension_mfp / sigma_t

    assert isinstance(geom, Domain)
    assert coord_of(geom.quotient.by) is CoordSystem.CARTESIAN
    assert geom.materials == (0,)  # registry convention: primary mixture at mat_id=0
    assert geom.one_axis_factor().breakpoints[0] == 0.0
    assert math.isclose(geom.one_axis_factor().breakpoints[-1], expected_full_width_cm, rel_tol=1e-12)
    assert math.isclose(
        geom.one_axis_factor().breakpoints[-1] - geom.one_axis_factor().breakpoints[0], expected_full_width_cm, rel_tol=1e-12,
    )

    # A slab has two boundary points (left, right); both carry the one vacuum tag, which the
    # exterior binds to the vacuum wall (nothing returned).
    assert (geom.box.lower[0], geom.box.upper[0]) == (0.0, geom.one_axis_factor().breakpoints[-1])
    assert roles_in_face_order(geom) == (VACUUM_TAG, VACUUM_TAG)
    assert tags_of(geom.roles.values()) == frozenset(VACUUM_EXTERIOR)


# ═══════════════════════════════════════════════════════════════════
# Sphere adapter — radius cm, single vacuum BC
# ═══════════════════════════════════════════════════════════════════


@pytest.mark.foundation
def test_sphere_to_geometry_radius_with_vacuum_outer_bc() -> None:
    r"""1G sphere case: ``to_geometry()`` returns a sphere with radius cm.

    For ``Ua-1-0-SP`` (U-235 (a), 1G isotropic, ``c=1.30``):

    * ``truth.critical_dimension_mfp = 2.4248249802`` (radius in mfp).
    * ``Σ_t = 0.32640``.
    * Expected radius: :math:`2.4248249802 / 0.32640 \approx 7.4290`
      cm.
    """
    case = UA_1_0_SP_STUB
    geom = case.to_geometry()

    sigma_t = float(case.materials[0].SigT[0])
    expected_R_cm = case.truth.critical_dimension_mfp / sigma_t

    assert isinstance(geom, Domain)
    assert coord_of(geom.quotient.by) is CoordSystem.SPHERICAL
    assert geom.materials == (0,)  # registry convention: primary mixture at mat_id=0
    assert geom.one_axis_factor().breakpoints[0] == 0.0
    assert math.isclose(geom.one_axis_factor().breakpoints[-1], expected_R_cm, rel_tol=1e-12)
    assert math.isclose(geom.one_axis_factor().breakpoints[-1] - geom.one_axis_factor().breakpoints[0], expected_R_cm, rel_tol=1e-12)

    # A solid body has one boundary point, the outer surface; the centre
    # is an interior point and carries no role.
    assert geom.box.upper[0] == geom.one_axis_factor().breakpoints[-1] and len(geom.faces) == 1
    assert roles_in_face_order(geom) == (VACUUM_TAG,)
    assert tags_of(geom.roles.values()) == frozenset(VACUUM_EXTERIOR)


# ═══════════════════════════════════════════════════════════════════
# Cylinder adapter — radius cm, single vacuum BC
# ═══════════════════════════════════════════════════════════════════


@pytest.mark.foundation
def test_cylinder_to_geometry_radius_with_vacuum_outer_bc() -> None:
    r"""1G cylinder case: ``to_geometry()`` returns a cylinder with radius cm.

    For ``Ua-1-0-CY`` (U-235 (a), 1G isotropic, ``c=1.30``):

    * ``truth.critical_dimension_mfp = 1.72500292`` (radius in mfp).
    * ``Σ_t = 0.32640``.
    * Expected radius: :math:`1.72500292 / 0.32640 \approx 5.2849` cm.
    """
    case = UA_1_0_CY_STUB
    geom = case.to_geometry()

    sigma_t = float(case.materials[0].SigT[0])
    expected_R_cm = case.truth.critical_dimension_mfp / sigma_t

    assert isinstance(geom, Domain)
    assert coord_of(geom.quotient.by) is CoordSystem.CYLINDRICAL
    assert geom.materials == (0,)  # registry convention: primary mixture at mat_id=0
    assert geom.one_axis_factor().breakpoints[0] == 0.0
    assert math.isclose(geom.one_axis_factor().breakpoints[-1], expected_R_cm, rel_tol=1e-12)
    assert math.isclose(geom.one_axis_factor().breakpoints[-1] - geom.one_axis_factor().breakpoints[0], expected_R_cm, rel_tol=1e-12)

    # A solid body has one boundary point, the outer surface; the centre
    # is an interior point and carries no role.
    assert geom.box.upper[0] == geom.one_axis_factor().breakpoints[-1] and len(geom.faces) == 1
    assert roles_in_face_order(geom) == (VACUUM_TAG,)
    assert tags_of(geom.roles.values()) == frozenset(VACUUM_EXTERIOR)


# ═══════════════════════════════════════════════════════════════════
# Infinite-medium — must raise with a directive error message
# ═══════════════════════════════════════════════════════════════════


@pytest.mark.foundation
def test_infinite_to_geometry_raises_with_kinf_pointer() -> None:
    """Infinite-medium cases raise ValueError pointing at the kinf APIs.

    ``PUa-1-0-IN`` is a bare infinite medium — there is no geometry
    to build. The error message must point the caller at
    ``MomentSpace.solve_kinf`` / ``solve_homogeneous_infinite``
    so a fresh consumer can recover.
    """
    case = PUA_1_0_IN
    with pytest.raises(ValueError) as excinfo:
        case.to_geometry()

    msg = str(excinfo.value)
    assert "infinite" in msg.lower()
    # Point at one of the kinf entry points by name.
    assert (
        "solve_kinf" in msg or "solve_homogeneous_infinite" in msg
    ), f"error message must mention a k_inf entry point; got: {msg}"


@pytest.mark.foundation
def test_infinite_2g_to_geometry_raises() -> None:
    """2G infinite case (``PU-2-0-IN``) also raises."""
    with pytest.raises(ValueError, match="infinite"):
        PU_2_0_IN.to_geometry()


# ═══════════════════════════════════════════════════════════════════
# Round-trip — new-API extent derives from truth.critical_dimension_mfp
# ═══════════════════════════════════════════════════════════════════


@pytest.mark.foundation
@pytest.mark.parametrize(
    "case_id",
    [
        c.case_id
        for c in SOOD2003_CASES.values()
        if c.geometry_kind != "infinite"
    ],
)
def test_to_geometry_extent_matches_truth_mfp(case_id: str) -> None:
    r"""The extent ``geom.breakpoints[-1] - geom.breakpoints[0]`` derives from ``truth.critical_dimension_mfp``.

    For ``"slab"``: the full slab width is :math:`2 \cdot
    (\text{cd}_{\rm mfp} / \Sigma_t)`. For ``"sphere"`` /
    ``"cylinder"``: the radius is :math:`\text{cd}_{\rm mfp} /
    \Sigma_t`. The geometry produced by :meth:`to_geometry` MUST
    match this derivation exactly (no second source of truth).
    """
    case = SOOD2003_CASES[case_id]
    geom = case.to_geometry()
    sigma_t = float(case.materials[0].SigT[0])
    cd_cm = float(case.truth.critical_dimension_mfp) / sigma_t
    expected_cm = 2.0 * cd_cm if case.geometry_kind == "slab" else cd_cm
    extent = geom.one_axis_factor().breakpoints[-1] - geom.one_axis_factor().breakpoints[0]
    assert math.isclose(extent, expected_cm, rel_tol=1e-12), (
        f"{case_id}: truth-derived extent={expected_cm}, "
        f"to_geometry()={extent}"
    )


# ═══════════════════════════════════════════════════════════════════
# Truth.critical_dimension_mfp — populated for every finite case
# ═══════════════════════════════════════════════════════════════════


@pytest.mark.foundation
@pytest.mark.parametrize(
    "case_id",
    [
        c.case_id
        for c in SOOD2003_CASES.values()
        if c.geometry_kind != "infinite"
    ],
)
def test_truth_critical_dimension_mfp_populated(case_id: str) -> None:
    """``truth.critical_dimension_mfp`` is populated for every finite case.

    Phase F dropped the legacy ``geometry_spec`` carrier — the published
    critical dimension now lives ONLY on :class:`La13511Truth`. Every
    finite case (slab / sphere / cylinder) MUST carry a non-None
    ``truth.critical_dimension_mfp`` so :meth:`La13511Case.to_geometry`
    can derive the geometry-cm extent.
    """
    case = SOOD2003_CASES[case_id]
    assert case.truth.critical_dimension_mfp is not None, (
        f"{case_id}: truth.critical_dimension_mfp must be non-None for "
        f"finite cases (geometry_kind={case.geometry_kind!r})"
    )
    assert case.truth.critical_dimension_mfp > 0


@pytest.mark.foundation
@pytest.mark.parametrize(
    "case_id",
    [
        c.case_id
        for c in SOOD2003_CASES.values()
        if c.geometry_kind == "infinite"
    ],
)
def test_truth_critical_dimension_mfp_none_for_infinite(case_id: str) -> None:
    """Infinite-medium cases have ``truth.critical_dimension_mfp = None``."""
    case = SOOD2003_CASES[case_id]
    assert case.truth.critical_dimension_mfp is None
