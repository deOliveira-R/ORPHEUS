r"""The curvilinear MMS suite CANNOT adjudicate the per-level ordinate
ordering — this file is that Mode-7 declaration made executable.

Promoted 2026-08-01 from
``derivations/diagnostics/diag_326_mms_ordering_blindness.py``
(numerics-investigator, GitHub issue **#326**).

WHY IT LIVES HERE
-----------------
``test_mms_curvilinear.py`` and ``test_curvilinear_aniso_convergence.py`` are
the gates a fresh session will reach for when asked "does the curvilinear MMS
see X?".  For X = *the per-level ordinate ordering* the answer is **no, and
exactly no** — but nothing in those files says so, and their Mode-7 honest-scope
note exists only as prose.  This module is the executable form of it, so the
claim cannot decay silently.

THE SITUATION
-------------
``rules_product.py`` derives each mu-level's order from the nodes
(:meth:`~orpheus.numerics.quadrature.rules_sphere.LevelStructure.derive`):
``eta = mu_x = sin(theta) cos(phi)`` ascending, ties broken by increasing phi.
``eta`` is 2-to-1 over ``phi`` in ``[0, 2*pi)``: the azimuthal mirror pair
``(phi, 2*pi - phi)`` shares it. The azimuths are roots of unity, so the ties are
exact and the tie-break is a named rule, pinned by
``tests/gates/numerics/test_rules_product.py::test_e4_the_level_order_tie_break_is_NAMED_not_round_off``.
A quadrature's level order is DERIVED from its nodes and is not a second input
(a structure that is not the derived one is refused), so there is one order and
no tie-break to swap: this file no longer compares orderings.

WHAT THIS FILE PROVES
---------------------
1. The cell partition refuses the full-circle double cover
   (``test_the_full_circle_double_cover_is_REFUSED_by_the_cell_partition``).

2. **BOTH production cylindrical MMS ansatzes are functions of ``eta_n`` and
   ``xi_n**2`` ONLY** (``mms/sn.py``: ``psi_n = (A + B*eta_n)/W``;
   ``Q_n = eta A' + eta**2 B' + xi**2 B/r + (SigT-SigS) A + SigT eta B``).  The
   mirror pair shares ``eta`` and shares ``xi**2``.  So it carries identical
   ``psi_ref``, identical ``Q``, identical ``w``: swapping it is a PURE
   RELABELING of two ordinates carrying identical data, and
   ``phi = sum_n w_n psi_n`` is invariant.

   **Therefore the curvilinear MMS is structurally blind to the entire
   ``xi``-ODD sector.**  That is ``vv-principles`` Mode 12 in exact form: the
   measured functional's invariance group CONTAINS the mutation class.  No
   tolerance, no mesh refinement, no quadrature order can expose it through
   these ansatzes.

3. A ``xi``-ODD companion ansatz ``psi_n = (A(r) + B(r) xi_n)/W`` leaves the
   symmetric sector and sees the mirror-pair swap, but it does NOT
   adjudicate: there is no "right" labelling to find; the closure itself is
   what is under-determined.

WHAT THIS FILE IS BLIND TO
--------------------------
It verifies no transport equation and carries no ``verifies(...)`` edge.  Every
row is a claim about the TEST DESIGN (an algebraic reduction invariant, a
property of an MMS case object, a blindness measurement), which is what
``foundation`` means.  The criterion that DOES bite the underlying defect is
the geometric ``xi``-mirror symmetry —
``tests/gates/sn/sweep/curvilinear/test_azimuthal_mirror_symmetry.py``.
"""

from __future__ import annotations

from fractions import Fraction

from tests._harness.float_bounds import gamma

from dataclasses import dataclass, replace

import numpy as np
import pytest

from orpheus.derivations.continuous.mms.sn import (
    _make_1g_mixture,
    build_cylindrical_mms_case,
    build_cylindrical_anisotropic_mms_case,
)
from orpheus.geometry import CoordSystem, Domain, mirror_motion
from orpheus.mesh import CellsByCount
from orpheus.mesh.structured import StructuredMesh
from tests._harness import meshes
from orpheus.numerics.quadrature import (
    STAGGERED,
    Quadrature,
    gauss_legendre_on_mu,
    periodic_trapezoid,
    spherical_product,
)
from orpheus.sn import solve_sn_fixed_source
from orpheus.transport.boundary_conditions import WallCondition
from tests.gates._exterior import conditions_for

#: Exterior conditions of the tags this file's meshes carry (wave 2: a face's role is a deck or an int tag; the condition a tag
#: stands for is declared at the solve, keyword ``boundary_conditions``). Tag 0 is the vacuum wall.
_CONDITIONS = {0: WallCondition.vacuum()}


def _xi_mirror_pairing(quad: Quadrature) -> np.ndarray:
    """The σ_y (ξ-mirror) ordinate pairing, from production's own source."""
    pi = quad.ordinate_permutation(mirror_motion("y", 3))
    assert pi is not None, "every fixture here is σ_y-closed (k = 0 plane)"
    return pi.indices

from tests.gates.sn._test_helpers import volume_weighted_l2

# Every claim here is about test design / quadrature algebra, not about a
# transport equation — so the whole module is `foundation` and NOTHING carries
# a `verifies(...)` edge.
pytestmark = pytest.mark.foundation


# ── 1. the cell partition refuses the full-circle double cover ─────────

def test_the_full_circle_double_cover_is_REFUSED_by_the_cell_partition():
    r"""The full-circle level has no angular cells, and saying so is the fix.

    ⛔ **Retired-with-tombstone at Q5.6.4 (2026-08-11):** this row used to
    be ``test_the_degenerate_eta_pair_splits_tau_into_one_and_one_half``,
    which asserted that a mirror pair's shared ``eta`` collapses its
    angular cell (``eta_edge[m+1] = (eta[m]+eta[m+1])/2 = eta[m]``,
    giving ``tau_raw`` the ``[0,1,0,1,…]`` double-cover fingerprint) and
    that the ``[1/2, 1]`` absorber then laundered it into
    ``{1, 1/2}``.  **Both halves of that thesis are gone:** the absorber
    RETIRED, and the cell partition is no longer taken in ``eta`` at all
    (:func:`~orpheus.sn.angular.closure.angular_cell_edges_per_level`
    takes the midpoint in :math:`\omega`), so a shared ``eta`` no longer
    collapses anything — the two mirror partners have DIFFERENT
    :math:`\omega`.

    The successor claim is strictly stronger, and it is what this file is
    about: the double cover is now **refused at the partition**, with a
    message naming the cause, rather than being silently laundered into a
    finite wrong answer 400 lines downstream.  A full-circle level
    carries :math:`\omega` of both signs, so "the midpoint in
    :math:`\omega`" is undefined for it — that is not a tolerance
    question, and no epsilon appears below.

    ⚠ Note ``product(2, 8)`` is ALSO refused earlier, at cylindrical
    ``SNProblem`` admission (``assert_carrying_quadrature``).  This row
    exercises the partition producer DIRECTLY, so it still pins the
    inner guard for any caller that reaches it without a mesh.
    """
    from orpheus.sn.angular.closure import (
        angular_cell_edges_per_level,
        morel_montry_tau_per_level,
    )
    quad = Quadrature.product(n_mu=2, n_phi=8)
    omega = np.arctan2(quad.mu_y[quad.level_indices[0]],
                       quad.mu_x[quad.level_indices[0]])
    assert np.any(omega < 0.0) and np.any(omega > 0.0), (
        f"fixture is not a double cover any more: omega={omega} has one "
        f"sign, so it cannot exercise the refusal this row pins"
    )
    for producer in (angular_cell_edges_per_level, morel_montry_tau_per_level):
        with pytest.raises(ValueError, match="not a monotone arc in omega"):
            producer(quad, CoordSystem.CYLINDRICAL)


# ── 2. the ansatzes live inside the symmetric sector ────────────────────

def _fold_parent(n_mu: int = 4, n_phi: int = 8) -> Quadrature:
    """The σ_y-closed PARENT of the production default — the same
    spelling :meth:`Quadrature.folded_product` quotients (GL(n_mu) ×
    staggered trapezoid(n_phi)), built full so the mirror pairing
    exists.  Staggered ⟹ Σ = ∅ ⟹ the pairing is a PERFECT matching
    (no fixed points) — strictly stronger than the pre-6.3
    NODE_ALIGNED fixture, whose Σ nodes were self-paired."""
    measure, structure = spherical_product(
        gauss_legendre_on_mu(n_mu),
        periodic_trapezoid(n_phi, shift=STAGGERED),
    )
    return Quadrature._on_fibration(measure, structure)


@pytest.mark.parametrize(
    "builder",
    [build_cylindrical_mms_case, build_cylindrical_anisotropic_mms_case],
    ids=["isotropic", "anisotropic"],
)
def test_production_mms_source_is_identical_on_the_mirror_pair(builder):
    """``Q_n`` and ``psi_ref`` depend on ``eta`` and ``xi**2`` only.

    The PARITY leg is exact, and the reason is a theorem, not a reading.
    The σ_y partner of every parent ordinate carries the SAME ``eta``, the
    NEGATED ``xi`` and the same weight, bit for bit (asserted first: the
    staggered trapezoid's azimuths are generated by the group action, so
    the mirror image of a node is the node with its sign bit flipped). Both
    builders evaluate every transcendental on the cell centres alone and
    reach the ordinates only through IEEE-754 basic operations
    (``eta * A'``, ``eta**2 * B'``, ``xi**2 * B/r``, ``sigma_t * eta * B``,
    one sum, one division by the shared ``Σw``); each is correctly rounded,
    so identical operands give identical results and ``(-xi)**2 == xi**2``
    exactly. Hence ``Q[n] == Q[partner[n]]`` bit for bit, on every platform
    and every quadrature perturbation that keeps the mirror exact. Any
    ``xi``-odd dependence, however small, reddens it.

    Until 2026-10 this leg asserted ``atol=1e-15``: an absolute tolerance
    with no derivation, about 15 ULP of the source's ~0.07 scale, so it
    admitted a ``xi``-odd contamination of that size while claiming the
    sector was empty.

    The RESTRICTION leg pins three things, each at the tier where it is exact.

    1. Each folded node IS a parent node, bit for bit (representative
       selection, Q5.1/Q5.3).
    2. The fold preserves MASS exactly: the folded weights and the parent
       weights have the same sum in exact rational arithmetic (`[M]`
       2026-10-01: difference 0 on GL-4 × staggered trapezoid-8). This is
       the property the per-ordinate density's ``/ Σw`` normalisation rests
       on, asserted on the exact sums rather than on their float shadows.
    3. The folded case's source rows are the parent's rows at the kept
       nodes, within a DERIVED bound. Both rows are
       ``fl(numerator / fl(Σw))`` with a bit-identical numerator (same node,
       same mesh, elementwise arithmetic), and the two float sums are of
       ``N_f`` and ``N_p`` weights with the same exact value. A float sum of
       ``N`` terms is the exact sum times :math:`(1+\\theta_{N-1})` in any
       order, and the division adds one rounding, so the two rows' ratio is
       :math:`(1+\\theta_{N_f})/(1+\\theta_{N_p})` and
       :math:`|Q_f - Q_p| \\le \\gamma_{N_f+N_p}\\,|Q_p|` (Higham Lemma 3.1,
       eq. (4.4)).

    Until 2026-10 leg 3 asserted ``array_equal``: the folded and parent
    float sums differ by 1 ULP on today's rules, so equality held only when
    the two divisions happened to round alike (red in 6 of 10 ±3-ULP
    perturbations of the GL-4 rule).
    """
    case = builder()                                  # folded default
    parent_case = replace(case, quadrature=_fold_parent())
    quad = parent_case.quadrature
    partner = _xi_mirror_pairing(quad)
    np.testing.assert_array_equal(
        np.sort(partner), np.arange(len(partner)),
    )  # a permutation…
    assert not np.any(partner == np.arange(len(partner))), (
        "staggered parent must have NO σ_y-fixed ordinate (Σ = ∅)"
    )  # …with no fixed points
    mesh = case.build_mesh(20)
    # The premise of the parity theorem: the pair's data is an exact mirror.
    np.testing.assert_array_equal(quad.weights, quad.weights[partner])
    np.testing.assert_array_equal(quad.eta, quad.eta[partner])
    np.testing.assert_array_equal(quad.xi, -quad.xi[partner])
    Q_parent = parent_case.external_source(mesh)      # (2N, ng, nx)
    np.testing.assert_array_equal(Q_parent, Q_parent[partner])

    # Restriction leg.
    folded = case.quadrature
    parent_nodes = np.column_stack([quad.mu_x, quad.mu_y, quad.mu_z])
    folded_nodes = np.column_stack(
        [folded.mu_x, folded.mu_y, folded.mu_z]
    )
    fold_to_parent = np.array([
        np.flatnonzero((parent_nodes == node).all(axis=1))[0]
        for node in folded_nodes
    ])
    exact_mass_folded = sum(Fraction(float(w)) for w in folded.weights)
    exact_mass_parent = sum(Fraction(float(w)) for w in quad.weights)
    if exact_mass_folded != exact_mass_parent:
        pytest.fail(
            f"the fold changed the exact mass: Σw_folded - Σw_parent = "
            f"{float(exact_mass_folded - exact_mass_parent):.3e}"
        )
    Q_folded = case.external_source(mesh)             # (N, ng, nx)
    restricted = Q_parent[fold_to_parent]
    if Q_folded.shape != restricted.shape:
        pytest.fail(f"shape {Q_folded.shape} != {restricted.shape}")
    bound = gamma(len(folded.weights) + len(quad.weights))
    for got, want in zip(Q_folded.ravel(), restricted.ravel()):
        if abs(Fraction(float(got)) - Fraction(float(want))) > bound * abs(Fraction(float(want))):
            pytest.fail(
                f"folded source row {got!r} vs the parent's {want!r}: outside "
                f"gamma_(N_f+N_p) — the folded case computes the source differently"
            )


# ── 3. the MMS ladders are invariant (the headline negative result) ─────

def _ladder(case, n_cells):
    errors = []
    for nc in n_cells:
        mesh = case.build_mesh(nc)
        result = solve_sn_fixed_source(
            case.materials, mesh, case.quadrature,
            case.external_source(mesh), max_inner=800, inner_tol=1e-13, boundary_conditions=conditions_for(mesh, _CONDITIONS),
        )
        errors.append(volume_weighted_l2(
            np.asarray(result.scalar_flux.values)[0, :],
            case.phi_exact(mesh.centres_along(0)), mesh.volumes,
        ))
    return np.asarray(errors)


# ── 4. the xi-ODD companion: sees it, but still cannot adjudicate ───────

@dataclass
class _CylXiOddMMSCase:
    r"""``psi_n(r) = (A(r) + B(r) xi_n)/W`` — the same ``A``, ``B`` shapes as
    the production anisotropic case, but ODD in the azimuthal cosine, so the
    mirror pair carries DIFFERENT data.

    Substituting into ``eta d_r psi - (xi/r) d_omega psi + SigT psi
    = Qext + SigS phi/W`` with ``d_omega xi = eta`` and
    ``phi = sum_n w_n psi_n = A`` (since ``sum_n w_n xi_n = 0``)::

        Qext_n = [eta A' + eta xi B' - eta xi B/r
                  + (SigT - SigS) A + SigT xi B] / W

    ``A(R) = B(R) = 0`` and ``A(0) = B(0) = 0``, so psi vanishes at both r = 0
    (reflective) and r = R (vacuum) exactly as the production case does.
    """

    sigma_t: float
    sigma_s: float
    radius: float
    materials: dict
    mat_id: int
    quadrature: Quadrature

    def A(self, r):
        return np.sin(np.pi * np.asarray(r) / self.radius)

    def Ap(self, r):
        R = self.radius
        return (np.pi / R) * np.cos(np.pi * np.asarray(r) / R)

    def B(self, r):
        rr = np.asarray(r) / self.radius
        return rr * (1.0 - rr) * np.cos(np.pi * rr)

    def Bp(self, r):
        R = self.radius
        rr = np.asarray(r) / R
        return ((1.0 - 2.0 * rr) * np.cos(np.pi * rr) / R
                - (np.pi / R) * rr * (1.0 - rr) * np.sin(np.pi * rr))

    def phi_exact(self, r):
        return self.A(r)

    def build_mesh(self, n_cells: int) -> StructuredMesh:
        return meshes.mesh_of(Domain.cylinder((0.0, self.radius), (self.mat_id,), outer=0), CellsByCount.uniform_width(n_cells))

    def external_source(self, mesh: StructuredMesh) -> np.ndarray:
        r = mesh.centres_along(0)
        A_, Ap_, B_, Bp_ = self.A(r), self.Ap(r), self.B(r), self.Bp(r)
        eta, xi = self.quadrature.eta, self.quadrature.xi
        W = float(self.quadrature.weights.sum())
        Q = (
            eta[:, None] * Ap_[None, :]
            + (eta * xi)[:, None] * Bp_[None, :]
            - (eta * xi)[:, None] * (B_ / r)[None, :]
            + (self.sigma_t - self.sigma_s) * A_[None, :]
            + self.sigma_t * xi[:, None] * B_[None, :]
        ) / W
        return Q[:, None, :]


def _build_xi_odd_case(n_mu: int = 4, n_phi: int = 8) -> _CylXiOddMMSCase:
    return _CylXiOddMMSCase(
        sigma_t=1.0, sigma_s=0.5, radius=5.0,
        materials={1: _make_1g_mixture(1.0, 0.5)}, mat_id=1,
        quadrature=Quadrature.product(n_mu=n_mu, n_phi=n_phi),
    )


def test_xi_odd_companion_source_DOES_differ_on_the_mirror_pair():
    """Control: the companion ansatz really leaves the symmetric sector."""
    case = _build_xi_odd_case()
    partner = _xi_mirror_pairing(case.quadrature)
    Q = case.external_source(case.build_mesh(20))
    rel = float(np.max(np.abs(Q - Q[partner])) / np.max(np.abs(Q)))
    print(f"xi-odd companion: mirror-pair source difference {rel:.3e}")
    assert rel > 1e-2, (
        f"the xi-odd companion source is (nearly) mirror-symmetric "
        f"({rel:.3e}) — it would be as blind as the production ansatz"
    )


def test_the_xi_odd_companion_fixture_is_INADMISSIBLE_since_the_63_flip():
    r"""⛔ RETIRED-WITH-TOMBSTONE — the adjudicator outlived its question.

    This row was
    ``test_xi_odd_companion_sees_the_tie_break_but_does_not_adjudicate_it``
    (``@pytest.mark.slow``), and it RAN A SOLVE on ``product(4, 8)`` — a
    FULL-CIRCLE rule.  Its record, kept because the measurement was real
    and is the reason #326's ordering question closed the way it did:

        Measured 2026-08-01 (``product(4, 8)``, nx [10,20,40,80]):
          lexsort [0.0727, 0.0790, 0.0806, 0.0810]  orders [-0.12, -0.03, -0.007]
          stable  [0.0877, 0.0827, 0.0815, 0.0812]  orders [+0.08, +0.02, +0.005]
        20.6 % apart at nx=10, 0.28 % apart at nx=80, spatial order ~0 for
        both: they converge to the SAME angular floor from opposite sides.
        Neither is "correct"; the floor is the defect.

    **Two independent reasons it is retired, and it should have ridden the
    6.3 flip commit** (task #22 scheduled exactly this class — "the 3
    ``_XFAIL_326`` rows + mechanism tests RIDE THE 6.3 FLIP COMMIT as
    retire-with-tombstone"); it was missed because it is ``slow``-marked
    and the `-m "not slow"` ledger never selected it:

    1. `[M]` its fixture is **inadmissible**: a cylindrical ``SNProblem``
       refuses a full-circle rule at construction
       (``assert_carrying_quadrature``, the 6.3 flip), so the solve raises
       before any coefficient is computed.  ⚠ This has been RED in the
       slow tier since the flip, uncounted by the #51 ledger — found
       2026-08-11 while re-running the τ slice without the marker filter.
    2. Its question is **closed**: T22 adjudicated the per-level ordering
       (the fold makes the η-tie unspellable on arcs), so there is nothing
       left for an adjudicator to decide.

    The successor claim is the refusal itself — which is the honest
    statement, and it is fast, so the ``slow`` marker goes too.
    """
    with pytest.raises(ValueError, match="CARRYING"):
        _ladder(_build_xi_odd_case(), [10])
