r"""S6.3 — the ``loss_action`` returns ``(L+C)ψ`` convention pin (#222).

After S6.3 the within-group loss action ``(L+C)ψ`` is the representation's walk
(:meth:`LossRepresentation.loss_action`), and the relation ``L = (L+C) − C``
(``C = σ_t⊙``) holds because that walk is **affine in σ**.  This file pins that
convention as a TESTED invariant (``sn_sweep_strategy.md`` §S6.1
locked-decision 2: the representation returns the FULL within-group loss —
returning ``L·ψ`` would re-couple ``C`` into every walk).

⛔ This header previously said the operator's :meth:`apply` "applies the ONLY
algebra glue, the Resolution-A collision subtraction". That was true of the
original posing and is false at HEAD: since #257 S8b ``apply`` delegates to
``streaming_action`` = ``loss_action(zero_sigma, psi)`` and performs no
subtraction. The two function-level docstrings below (``the +C glue``, ``the
affine relation``) were already correct — it was this module header that
lagged the body it introduces.

Two checks, complementary:

* **structural (NON-tautological).**  On a FULLY REFLECTIVE box a FLAT angular
  flux is the streaming fundamental mode ``L·ψ_flat = 0`` (the diamond-difference
  closure annihilates it — the SAME fact the analytical ``k_inf = 1.875`` anchor
  rests on).  So ``loss_action`` MUST return ``(L+C)ψ_flat = C·ψ_flat =
  σ_t·ψ_flat`` (collision only), and ``apply`` MUST return ``≈ 0``.  A
  representation that returned ``L·ψ`` (or a sign-flipped / double-counted ``C``)
  FAILS this — it is the check that ``loss_action`` is the FULL loss, not the bare
  streaming.  It anchors the convention to an independent analytical fact.

  ⭐ This bullet used to end "the ``−C`` glue checks alone are tautological
  (``apply`` is DEFINED as ``loss_action − σ_t·ψ``)".  The retirement that made
  ``apply`` σ-free **promoted** those checks rather than breaking them, and the
  claim class moved without a line of the test body changing: with
  ``apply(ψ) = loss_action(0, ψ)``, the glue assertion below reads
  ``loss_action(0,ψ) == loss_action(σ_t,ψ) − σ_t⊙ψ`` — the **affinity of the
  walk in σ**, a falsifiable property of two independently-evaluated walks.
  It is no longer a restatement of a definition.  Recorded because a docstring
  that talks a gate DOWN is how a load-bearing gate gets deleted as redundant.

* **the −C glue, cross-checked against an INDEPENDENT collision operator.**
  ``apply(ψ).interior == loss_action(σ_t, ψ).interior − C.apply(ψ).interior`` on a ≥2G
  heterogeneous NON-FLAT config, where ``C`` is a SEPARATELY-constructed
  :class:`~orpheus.transport.operators.multiplication_operator.MultiplicationOperator`
  (``M[σ_t]``; #261 retired the former ``CollisionOperator`` thin subclass) — so
  the subtrahend is verified to be exactly ``σ_t·ψ`` (the same σ_t), applied
  ONCE, not the production self-check.

``-O``-safe (vv Mode 8): ``np.testing`` / ``pytest.fail`` only.  ``foundation`` —
a software/algebra invariant (no theory ``:label:``).  ≥2G heterogeneous (vv
§H1/§H2: a 1-group uniform box makes ``σ_t·ψ`` flat and the ``(L+C)``-vs-``L``
distinction degenerate).
"""
from __future__ import annotations

import numpy as np
import pytest

from orpheus.sn.operators.streaming import StreamingCollisionOperator
from orpheus.geometry import CoordSystem, StructuredGeometry
from orpheus.mesh import CellsByCount, Mesh2D, Mesher
from orpheus.numerics.quadrature import Quadrature
from orpheus.sn.problem import SNProblem
from orpheus.sn.operators.streaming import StreamingOperator
from orpheus.transport.operators.multiplication_operator import MultiplicationOperator
from orpheus.transport.fields.angular_flux import AngularFlux
from orpheus.transport.fields.angular_boundary_flux import AngularBoundaryFlux
from orpheus.transport.timed_full_field import TimedFullField
from tests.gates.sn._test_helpers import placeholder_materials
from orpheus.geometry.deck import MirrorDeck
from orpheus.geometry.face import Face

pytestmark = [
    pytest.mark.foundation,
    # S5.5: the theory page labels for the math this file pins —
    # loss_action returns (L+C)psi (loss-rep-LpC) and the operator's
    # only glue is the Resolution-A subtraction (loss-rep-resolution-a).
    pytest.mark.verifies("loss-rep-LpC", "loss-rep-resolution-a"),
]


def _slab_2g(nx: int = 5) -> SNProblem:
    """1-D slab, reflective, 2G (CumprodScan → M_spatial._compute_LpC)."""
    geom = StructuredGeometry.slab(
        (0.0, 2.0), (0,), left=MirrorDeck(), right=MirrorDeck(),
    )
    mesh = Mesher(geom).partition(CellsByCount.uniform_width(nx)).mesh
    return SNProblem(mesh, Quadrature.gauss_legendre(4), placeholder_materials(ng=2))


def _cart2d_2g(nx: int = 4, ny: int = 5) -> SNProblem:
    """2-D Cartesian, reflective, 2G, NON-SQUARE (the d=2 representation
    walk — ScanMarch default since S6.9)."""
    mesh = Mesh2D(
        edges_x=np.linspace(0.0, 2.0, nx + 1),
        edges_y=np.linspace(0.0, 2.0, ny + 1),
        mat_map=np.zeros((nx, ny), dtype=int),
        coord=CoordSystem.CARTESIAN,
        face_roles={
            Face(0, -1): MirrorDeck(),
            Face(0, +1): MirrorDeck(),
            Face(1, -1): MirrorDeck(),
            Face(1, +1): MirrorDeck(),
        },
    )
    return SNProblem(mesh, Quadrature.level_symmetric(4), placeholder_materials(ng=2))


_CASES = {"slab_2g": _slab_2g, "cart2d_2g": _cart2d_2g}


def _zeros_state(sn: SNProblem) -> TimedFullField:
    return TimedFullField.zeros(interior=AngularFlux, boundary=AngularBoundaryFlux, space=sn.full_field_space)


@pytest.mark.parametrize("case", list(_CASES))
def test_loss_action_is_full_loss_LpC_flat_reflective(case):
    r"""[L0 structural] loss_action returns (L+C)ψ: flat-reflective → σ_t·ψ; apply → 0.

    The NON-tautological anchor.  A flat ψ on a fully-reflective box is the
    streaming fundamental (``L·ψ_flat = 0``), so ``loss_action`` MUST equal
    ``C·ψ_flat = σ_t·ψ_flat`` and ``apply.interior`` MUST be ``≈ 0``.
    """
    sn = _CASES[case]()
    # Uniform σ_t so the flat-reflective fundamental is exact (L·ψ_flat = 0).
    sig_t = np.full((sn.ng, *sn.spatial_shape), 0.7)
    L = StreamingOperator.pose(sn)        # pure σ-free streaming (#257 S8b)
    rep = L.loss_representation

    psi = _zeros_state(sn)
    psi.interior.values[...] = 1.0   # FLAT in space + angle (the reflective fundamental)
    for face in psi.boundary.layout.blocks:
        psi.boundary.face_view(face)[...] = 1.0   # flat trace (in = out = avg)

    lpc = rep.loss_action(sig_t, psi)
    lpsi = L.apply(psi)

    np.testing.assert_allclose(
        lpc.interior.values, sig_t[None] * psi.interior.values, rtol=0.0, atol=1e-12,
        err_msg=(
            f"[{case}] loss_action(flat) != σ_t·ψ — loss_action is NOT the FULL "
            "(L+C) loss (it must be C·ψ when streaming is annihilated)."
        ),
    )
    np.testing.assert_allclose(
        lpsi.interior.values, 0.0, rtol=0.0, atol=1e-11,
        err_msg=(
            f"[{case}] apply(flat_reflective).interior != 0 — the streaming "
            "fundamental L·ψ_flat = 0 is broken (k_inf annihilation)."
        ),
    )


@pytest.mark.parametrize("case", list(_CASES))
def test_pure_L_plus_C_recovers_loss_action_het(case):
    r"""[L0] the +C glue: (L_pure + C).apply == loss_action(σ_t), C INDEPENDENT (≥2G het).

    #257 S8b — the ``−C`` glue MOVED from inside ``L.apply`` to the
    ``OperatorSum`` (pure ``L`` + ``C``).  Two assertions pin the new
    composition:

    * ``(L + C).apply == loss_action(σ_t)`` BYTE-EXACT — the composite
      ``StreamingCollisionOperator.apply`` IS ``loss_action(σ_t)`` (the full loss).
    * ``L.apply ≈ loss_action(σ_t) − C·ψ`` to FP ULP — the affine relation
      ``streaming_action(ψ) = M(σ_t)ψ − σ_t⊙ψ``, with ``C`` a SEPARATELY
      built :class:`MultiplicationOperator` so the subtrahend is the verified
      ``σ_t·ψ`` (same σ_t), applied ONCE.  pure ``L`` re-associates the FP
      reduction tree vs subtracting ``C·ψ`` off the σ-bearing matvec, so
      the agreement is to a few ULP, not bit-exact.
    """
    sn = _CASES[case]()
    rng = np.random.default_rng([sum(map(ord, case)), 2026])
    sig_t = rng.uniform(0.3, 3.0, size=(sn.ng, *sn.spatial_shape))   # heterogeneous
    L = StreamingOperator.pose(sn)               # pure σ-free streaming (#257 S8b)
    C = MultiplicationOperator.from_mesh(sig_t, sn)        # INDEPENDENT collision operator
    rep = L.loss_representation

    psi = _zeros_state(sn)
    psi.interior.values[...] = rng.standard_normal(psi.interior.values.shape)   # NON-flat
    for face in psi.boundary.layout.blocks:
        fv = psi.boundary.face_view(face)
        fv[...] = rng.standard_normal(fv.shape)

    lpc = rep.loss_action(sig_t, psi)
    lpsi = L.apply(psi)
    cpsi = C.apply(psi)
    composite = StreamingCollisionOperator(L, C).apply(psi)  # the atom's own apply (S2: explicit)

    # non-vacuous guard: C·ψ must be non-trivial (else the pin is degenerate).
    if float(np.max(np.abs(cpsi.interior.values))) < 1e-6:
        pytest.fail(f"[{case}] C·ψ ≈ 0 — the het/non-flat config degenerated.")

    # (1) the +C glue recovers the full loss BYTE-EXACT (the composite IS
    #     loss_action(σ_t)).
    np.testing.assert_array_equal(
        composite.interior.values, lpc.interior.values,
        err_msg=(
            f"[{case}] (L+C).apply != loss_action(σ_t) — the composite must "
            "recover the full within-group loss bit-exactly."
        ),
    )
    # (2) pure L.apply == loss_action(σ_t) − C·ψ to FP ULP (the affine
    #     relation streaming_action = M(σ_t) − σ_t⊙ψ).
    np.testing.assert_allclose(
        lpsi.interior.values, lpc.interior.values - cpsi.interior.values,
        rtol=1e-12, atol=1e-12,
        err_msg=(
            f"[{case}] pure L.apply != loss_action − C·ψ — the affine "
            "streaming_action relation drifted beyond FP."
        ),
    )
