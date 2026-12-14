r"""The homogeneous operators pose on ONE real space (campaign 1, CS1 3b).

The positive FLOOR that succeeded the four ``test_monomorphic_leaves``
strict-xfail rows (``test_model_generic_leaf_declares_a_space[C|F-2g|4g]``,
deleted at 3b), plus the refusal witnesses and the vv#19 loaded/blind
``.H`` pair. Gate ids D1–D11 refer to the CS1 battery of record
(``scratch/cs1_verification_plan.md`` §2).

⭐⭐ HOME: deliberately NOT ``test_homogeneous.py`` — that module's
``pytestmark = [l1, verifies(<19 labels>)]`` would write FALSE
equation-TESTS edges for every foundation invariant added there (the
in-tree precedent is ``tests/gates/numerics/test_matrix_inverse_operator.py``,
hosted out of that file for exactly this reason). These are software
invariants of the posing, so ``foundation``, never ``verifies(...)``.
"""

from __future__ import annotations

from orpheus.transport.fields.cross_section_field import CrossSectionField

import dataclasses

import numpy as np
import pytest

from orpheus.data.materials import energy_axis_of
from orpheus.data.macro_xs.synthetic import get_mixture
from orpheus.homogeneous.solver import HomogeneousProblem, _pose_space
from orpheus.numerics.axis import Declared, Axis, BasisKind, EnergyAxis
from orpheus.numerics.matrix_inverse_operator import MatrixInverseOperator
from orpheus.numerics.assembled_operator import MissingAssembly, assemble
from orpheus.numerics.operator import IncompatibleOperatorComposition
from orpheus.numerics.space import FunctionSpace
from tests.gates.transport._carrier_helpers import unit_cell_carrier
from orpheus.transport.operators.isotropic_transfer import (
    IsotropicFission,
)
from orpheus.transport.operators.isotropic_transfer import (
    IsotropicN2N,
    IsotropicScattering,
)
from orpheus.transport.operators.multiplication_operator import (
    MultiplicationOperator,
)
from orpheus.numerics.metric import DiagonalMetric, NoForm
from orpheus.numerics.factor import Factor, Kind
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.space import TensorSpace

pytestmark = pytest.mark.foundation

_EDGES_2G = np.array([1.0e7, 1.0e3, 1.0e-3])
_EDGES_4G = np.array([1.0e7, 1.0e5, 1.0e3, 1.0, 1.0e-3])


def _require(condition: bool, message: str) -> None:
    """A ``-O``-firing assertion (NOT a bare ``assert``)."""
    if not condition:
        pytest.fail(message)


def _mix(groups: str, edges: np.ndarray | None = None):
    """The mixture behind the carrier (optionally ``eg``-bearing)."""
    mix = get_mixture("A", groups)
    if edges is not None:
        mix = dataclasses.replace(mix, eg=edges)
    return mix




def _carrier(groups: str, edges: np.ndarray | None = None):
    """A GENUINE unit-width one-cell carrier — for the rows that exercise the
    carrier path (``from_mesh``, ``mesh.bulk_space``). The solver itself
    builds no carrier since the CS4c coda; until then this helper mirrored its
    fabricated ``from_materials`` carrier."""
    return unit_cell_carrier({0: _mix(groups, edges)})


def _mat_xs(groups: str, edges: np.ndarray | None = None):
    """The XS field of :func:`_carrier`'s carrier (the field does not know its carrier)."""
    return _carrier(groups, edges).mat_xs


def _fused_loss_matrix(mat_xs) -> np.ndarray:
    """The independent loss reference ``diag(Σt) − (Σs0 + 2Σ2)ᵀ`` from raw XS."""
    sig_t = mat_xs.total_cross_section[:, 0]
    sig_s0 = mat_xs.sig_s_legendre(0)[0]
    sig_2 = mat_xs.n2n_matrix(0)
    return np.diag(sig_t) - (sig_s0 + 2.0 * sig_2).T


@pytest.mark.parametrize("groups", ["2g", "4g"])
@pytest.mark.parametrize("with_eg", [False, True], ids=["synthetic", "gridded"])
def test_every_homogeneous_operator_reports_the_same_space(
    groups: str, with_eg: bool
) -> None:
    r"""D1 ⭐ / **G2.2** — the FLOOR: C, IsoS, IsoN2N, F, M⁻¹, K pose on ONE space.

    Successor of the four deleted R1 xfail rows; re-pointed at CS4a K2:
    the ONE space is now the MIXTURE-MINTED Energy ⊗ point
    (``_pose_space``, mirroring production), never read off the carrier —
    the carrier comparison lives in the G2.1 identity bridge below.
    Asserts the whole posing agrees on it: shape ``(ng, 1)``, all-NODAL
    (coordinate cone present), energy arm per the mixture's data.
    """
    edges = {False: None, True: {"2g": _EDGES_2G, "4g": _EDGES_4G}[groups]}[with_eg]
    mix = _mix(groups, edges)
    mat_xs = unit_cell_carrier({0: mix}).mat_xs
    ng = mat_xs.ng
    space = _pose_space(mix)

    _require(space.shape == (ng, 1), f"bulk_space shape {space.shape} != ({ng}, 1)")
    _require(space.has_coordinate_cone is True, "the scalar bulk is all-NODAL")
    axes = space.axes
    assert axes is not None
    energy_axis = axes[0]
    _require(
        isinstance(energy_axis, EnergyAxis),
        "the first factor must be the EnergyAxis",
    )
    assert isinstance(energy_axis, EnergyAxis)
    _require(
        (energy_axis.edges is not None) == with_eg,
        f"energy arm wrong: edges={'present' if energy_axis.edges is not None else 'absent'} "
        f"for the {'eg-bearing' if with_eg else 'grid-less'} carrier",
    )
    _require(
        np.array_equal(axes[1].form.weights, np.ones(axes[1].shape)),
        "the quotient point's unit volume must be the counting form "
        "(the normalized density convention)",
    )

    loss = HomogeneousProblem(mix).loss
    production = IsotropicFission.from_material_xs(mat_xs, space=space)
    inverse = MatrixInverseOperator(loss)
    K = inverse @ production
    operators = {
        "C": MultiplicationOperator(
            coefficient=CrossSectionField.total_of(mat_xs), domain=space, codomain=space,
        ),
        "IsoS": IsotropicScattering.from_material_xs(mat_xs, space=space),
        "IsoN2N": IsotropicN2N.from_material_xs(mat_xs, space=space),
        "F": production,
        "loss": loss,
        "M_inv": inverse,
        "K": K,
    }
    for name, op in operators.items():
        _require(
            op.domain == space and op.codomain == space,
            f"{name}: domain={op.domain!r}, codomain={op.codomain!r} — the "
            f"posing does not agree on the mixture-minted space",
        )


def test_two_group_and_four_group_sum_is_REFUSED() -> None:
    """D2 — the refusal witness the space threading ACTIVATES: an ill-posed
    cross-group sum, both arms bound, dies at construction with the
    established provenance fragment (the ``_agreed_space`` pins' shared
    vocabulary — do not invent new wording)."""
    c_2g = MultiplicationOperator.from_mesh(
        CrossSectionField.total_of(_mat_xs("2g")), _carrier("2g"),
    )
    c_4g = MultiplicationOperator.from_mesh(
        CrossSectionField.total_of(_mat_xs("4g")), _carrier("4g"),
    )
    _require(
        c_2g.domain is not None and c_4g.domain is not None,
        "precondition lost: the chain no longer binds the carrier",
    )
    with pytest.raises(IncompatibleOperatorComposition, match="equal domains"):
        _ = c_2g + c_4g


def test_matrix_inverse_of_2g_loss_composed_with_4g_fission_is_REFUSED() -> None:
    """D3 — the product-guard witness: ``M⁻¹(2g) @ F(4g)`` dies at
    construction naming the composition law."""
    loss_2g = HomogeneousProblem(_mix("2g")).loss
    mat_4g = _mat_xs("4g")
    f_4g = IsotropicFission.from_material_xs(
        mat_xs=mat_4g, space=mat_4g.space,
    )
    with pytest.raises(
        IncompatibleOperatorComposition, match="OperatorProduct requires each factor's domain"
    ):
        _ = MatrixInverseOperator(loss_2g) @ f_4g


def test_H_is_bit_identical_to_the_pre_CS1_euclidean_transpose() -> None:
    r"""D4a ⭐ — the vv#19 NEUTRALITY leg (the LOADED leg is D4b).

    The threaded ``bulk_space`` carries identity metrics BY THE COUNTING
    THEOREM (group integrals × group averages pair without widths ⟹
    energy metric = I) and the quotient point's unit volume canonicalizes
    to the counting weight — so the threaded ``loss.H`` must stay
    BIT-identical to the pre-CS1 path. The comparison is the vv#12 direct
    form: the SAME loss built space-less versus the production threaded
    one, ``np.array_equal`` — with the bare side spelled by its honest
    verb ``apply_transpose`` (the S4-amendment refuses ``.H`` on an
    unbound non-multiplier: the Euclidean reference is exactly what the
    representation-transpose verb states)
    (an independent matmul reference would associate differently and
    fail at 1 ULP — measured; the *value* claim rides on D9's fused
    matrix at ``atol=1e-12``). ⚠ And by the SCALAR-COMMUTATOR argument
    (F2, measured): even a non-unit uniform cell volume could not move
    ``.H`` — ``G = cI`` commutes with everything — so this gate alone can
    never certify the metric plumbing; D4b's control is the loaded leg.
    """
    mat_xs = _mat_xs("2g")
    posed = _pose_space(_mix("2g"))
    loss_threaded = HomogeneousProblem(_mix("2g")).loss
    # The Euclidean reference: since CS4c step 2 a space-BARE multiplier
    # is unspellable (mandatory ends), so the raw-transpose side is the
    # SAME threaded build read through apply_transpose — bit-identical to
    # the retired bare spelling (apply_transpose never touched a metric).
    loss_bare = MultiplicationOperator(
        coefficient=CrossSectionField.total_of(mat_xs),
        domain=posed, codomain=posed,
    ) - (
        IsotropicScattering.from_material_xs(mat_xs, space=posed)
        + IsotropicN2N.from_material_xs(mat_xs, space=posed)
    )
    x = np.array([[1.0], [2.0]])
    got = np.asarray(loss_threaded.H.apply(x))
    old = np.asarray(loss_bare.apply_transpose(x))
    _require(
        bool(np.array_equal(got, old)),
        f"threaded loss.H moved off the pre-CS1 Euclidean-transpose path: "
        f"{got.ravel()} != {old.ravel()} — the counting theorem promises "
        f"bit-identity",
    )


def test_H_MOVES_under_a_per_group_weighted_axis() -> None:
    r"""D4b ⭐ — the vv#19 CONTROL: a per-GROUP energy weight moves ``.H``.

    ⚠ Deliberately NON-PHYSICAL: the counting-measure theorem forbids a
    weighted energy axis on a real problem (``EnergyAxis`` REFUSES
    weights at construction), so the toy uses a generic ``Axis`` — its
    whole job is to prove the adjoint machinery actually consults the
    threaded metric (``[M]`` component 0 moves ~4.75×; the whole vector
    is asserted). Without this leg, D4a's green is indistinguishable
    from a blind gate (vv#19: only the deliberately-wrong structure
    discriminates loaded from blind).

    ⭐ PROMOTED at CS4a K2: with G2.7 declaring itself a THEOREM
    corollary (a non-catcher for metric plumbing — its equality is
    ``0.0`` under defect and fix on every counting space), this gate is
    the ONLY metric-consultation witness for the four energy leaves in
    the whole suite. It is no longer "the control beside D4a"; it is the
    load-bearing instrument.
    """
    hub = _carrier("2g")
    mat_xs = hub.mat_xs
    w_energy = np.array([2.0, 5.0])
    weighted_space = TensorSpace.of_axes(Factor.whole_on(Axis("energy", (2,), origin=Declared(BasisKind.NODAL, DiagonalMetric(w_energy))), Kind.MEASURE, VarianceChart.DENSITY), Factor.whole_on(Axis("spatial", (1,), origin=Declared(BasisKind.NODAL)), Kind.MEASURE, VarianceChart.DENSITY))
    collision = MultiplicationOperator.from_mesh(
        CrossSectionField.total_of(mat_xs), hub, space=weighted_space,
    )
    k_iso = IsotropicScattering.from_material_xs(mat_xs, space=weighted_space) + IsotropicN2N.from_material_xs(
        mat_xs, space=weighted_space,
    )
    loss_weighted = collision - k_iso

    x = np.array([[1.0], [2.0]])
    a_fused = _fused_loss_matrix(mat_xs)
    w = w_energy.reshape(2, 1)
    # The Hilbert adjoint under G = diag(w) ⊗ 1: G⁻¹ Aᵀ (G x), built
    # independently from the fused matrix.
    reference = ((a_fused.T @ (w * x).ravel()).reshape(2, 1)) / w
    euclidean = (a_fused.T @ x.ravel()).reshape(2, 1)
    got = np.asarray(loss_weighted.H.apply(x))
    _require(
        bool(np.allclose(got, reference, rtol=1e-14, atol=0.0)),
        f"weighted .H disagrees with the independent G⁻¹AᵀG reference: "
        f"{got.ravel()} != {reference.ravel()}",
    )
    _require(
        not np.allclose(got, euclidean, rtol=1e-10, atol=0.0),
        "the control did not MOVE — the adjoint machinery is not "
        "consulting the threaded metric (a blind gate, vv#19)",
    )


def test_bulk_space_energy_arm_distinguishes_gridded_from_synthetic() -> None:
    r"""D6 ⭐ — the SAME mixture with and without ``eg`` mints UNEQUAL
    spaces (F1's production witness, and B2's injectivity in production:
    same shape, different partition ⟹ different name ⟹ different space).

    Since CS4a K1 the energy arm DELEGATES to the one shared rule
    (``orpheus.data.materials.energy_axis_of`` — gated at its own home,
    ``tests/gates/transport/test_kernels.py``); this row is kept as the
    carrier-level delegation proof.
    """
    bare = _mat_xs("2g").space
    gridded = _mat_xs("2g", _EDGES_2G).space
    _require(bare.shape == gridded.shape, "precondition: same index set")
    _require(
        bare != gridded,
        "the energy partition was dropped from the space identity — a "
        "gridded and a grid-less problem would compose silently",
    )


@pytest.mark.rests_on("tests/gates/numerics/test_matrix_carrier_membership.py::TestTheForwardArmReturnsAMember::test_energy_point_member_in_member_out")
def test_plain_multiplier_assembles_its_own_diagonal() -> None:
    """D8, INVERTED at CS4c step 5. Until then this row pinned the plain
    multiplier's assemble REFUSAL ("no composite flat layout on a plain
    bulk space"). The plain binding now emits the bulk diagonal on its
    OWN ends — the same diagonal the engine multiplies, in the domain's
    C-ravel — so the surviving claim is the emission itself:
    ``assemble().as_matrix() == diag(Σ_t)`` exactly, and its matvec IS
    ``apply`` on a bare array of the bound shape. Since #683 the emission
    acts on MEMBERS: it takes and returns the bound ``(ng, 1)`` shape, so the
    comparison is member to member, with no ravel on either side."""
    hub = _carrier("2g")
    mat_xs = hub.mat_xs
    collision = MultiplicationOperator.from_mesh(
        CrossSectionField.total_of(mat_xs), hub,
    )
    _require(collision.domain is not None, "precondition lost: C is unbound")
    _require(collision.is_assemblable, "the plain multiplier must be assemblable")
    sigma_t = np.asarray(CrossSectionField.total_of(mat_xs).values)
    emitted = assemble(collision)
    _require(
        bool(np.array_equal(emitted.as_matrix(), np.diag(sigma_t.ravel()))),
        "the plain emission is not diag(Σ_t) in the domain's C-ravel",
    )
    x = np.arange(1.0, 1.0 + sigma_t.size).reshape(sigma_t.shape)
    _require(
        bool(np.array_equal(emitted.apply(x), collision.apply(x))),
        "the plain emission's matvec is not the plain apply",
    )


def test_as_matrix_derives_the_basis_shape_from_the_threaded_domain() -> None:
    r"""D9 — with both production ``basis_shape=(ng, 1)`` spellings
    deleted, the bare ``as_matrix()`` derivation is LOAD-BEARING: it must
    reproduce the independent fused loss matrix.

    (⚠ battery M23: a leftover explicit spelling is value-identical, so
    "the spellings are gone" has no runtime witness — that half is a grep
    obligation on the 3b commit, not this gate's claim.)
    """
    mat_xs = _mat_xs("2g")
    loss = HomogeneousProblem(_mix("2g")).loss
    got = loss.as_matrix()
    _require(
        bool(np.allclose(got, _fused_loss_matrix(mat_xs), rtol=0.0, atol=1e-12)),
        "bare as_matrix() (deriving (ng, 1) from the threaded domain) "
        "disagrees with the independent fused loss matrix",
    )


# ═════════════════════════════════════════════════════════════════════════
# CS4a K2 — the mixture-minted pose (G2.1, G2.3–G2.7)
# ═════════════════════════════════════════════════════════════════════════

def _all_d5_mixtures():
    """The 8 D5 cases — the byte gate's own list (one source, Pattern 2)."""
    from tests.gates.homogeneous._homogeneous_population import mixture_cases

    return mixture_cases()


def test_minted_space_and_a_unit_cell_carriers_bulk_space_share_their_arms() -> None:
    r"""**G2.1** ⭐ — the space-identity bridge, on all 8 D5 cases.

    ⛔ RE-POSED at S7 (the user's ruling, 2026-10-21: "distinct; collapse is a
    map"). Ruling 71 makes a sampled axis's atoms content, so the one-cell
    carrier's spatial factor (one atom at the cell centre on ℝ, weight 1) and
    the pose's quotient point (a counting point with no atoms) are two
    spaces: isometric, not equal. The collapse ℝ → {*} is a pushforward, an
    operator, not an identity. What the bridge keeps is the no-second-spelling
    law per arm: the ENERGY axes are one axis, and the spatial factors carry
    one measure (the counting weight), so the ``volumes ×2`` arm still reds
    here. Until S7 the row asserted ``minted == carrier_space``.

    The history below is the row's until S7. It was RE-KEYED
    at the CS4c coda (C1) to a GENUINE unit-width one-cell ``Mesh1D``
    carrier (the fabricated ``from_materials`` carrier retires at C2; the
    ruling said retire this gate, and the verification plan measured that
    its reference object survives and that it is a live catcher — the
    ``volumes ×2`` arm reds it and does NOT red G1.6, which gates only the
    energy rule — so it is kept, re-keyed, stated for the user to overrule).

    ``_pose_space(mix)`` and a unit-cell carrier's ``bulk_space``
    must mint ``==`` spaces: both route the energy arm through the ONE
    rule (``orpheus.data.materials.energy_axis_of``) and both canonicalize the
    quotient point to the counting weight, so a divergence means a
    second spelling of either arm has appeared — exactly what the K1
    hoist exists to make unspellable. Denominator honesty (CS4a-R
    QA-F6): for the ENERGY arm the discriminating case is
    ``homo_2eg_with_eg`` alone — `[M]` 7 of the 8 cases carry
    ``eg=None``, where both sides are synthetic and cannot differ — and
    rule-CORRECTNESS is G1.6's (this gate owns no-second-spelling;
    breaking the shared rule itself leaves this gate green by design).

    ⚠ ``==`` and never ``is`` — they are distinct objects by
    construction, and the ``is not`` precondition is asserted so this
    row can never degrade into an identity tautology. ⚠ POST-K2 reading:
    the carrier side is a REFERENCE, not the production source —
    production consumes only the mint; this bridge is what keeps the
    reference honest.
    """
    for name, mix in sorted(_all_d5_mixtures().items()):
        minted = _pose_space(mix)  # type: ignore[arg-type]
        carrier_space = unit_cell_carrier({0: mix}).bulk_space  # type: ignore[dict-item]
        _require(minted is not carrier_space, f"{name}: precondition lost")
        _require(
            minted.axis("energy") == carrier_space.axis("energy"),
            f"{name}: the mixture-minted energy axis != the carrier's "
            f"— a second spelling of the energy arm has appeared",
        )
        point, cell = minted.axis("spatial"), carrier_space.axis("spatial")
        _require(
            point.shape == cell.shape == (1,) and np.array_equal(point.form.weights, np.ones(1)) and np.array_equal(cell.form.weights, np.ones(1)),
            f"{name}: the quotient point and the unit cell must carry one "
            f"measure, the counting weight — a second spelling of the "
            f"quotient point's measure has appeared",
        )
        _require(
            # N12 Q17: the point is points on the COUNTING support (nodes = its index), the cell's atom sits on RealSpace; the two stay two spaces.
            point.support != cell.support and not np.array_equal(point.nodes, cell.nodes) and minted != carrier_space,
            f"{name}: the unit cell's atom must keep it a different space "
            f"from the quotient point (ruling 71; collapse is a map)",
        )


#: ``[M]`` 2026-08-21 @ 15bbf935 (PRE-carve): ``IntegratedReactionRate(
#: xs_field).evaluate(phi)`` on ``get_mixture("A", ·)``'s degenerate
#: carrier, ``phi = np.random.default_rng(4242).random((ng, 1)) * 10.0``
#: (the p2_rate.py probe configuration). (production, absorption) pairs.
_FROZEN_PRE_CARVE_RATES = {
    "1g": (5.866886064424134, 3.9112573762827556),
    "2g": (1.5385362882121392, 0.827937004750311),
    "4g": (1.0205081306057884, 0.7778804468990971),
}


@pytest.mark.parametrize("groups", ["1g", "2g", "4g"])
def test_rate_re_pose_reproduces_the_frozen_pre_carve_values(groups: str) -> None:
    r"""**G2.3** ⭐ — the rate re-pose is a value no-op, pinned against FROZEN values.

    The frozen side is a RECORD of the retired spelling
    (``IntegratedReactionRate.evaluate``, measured at the commit before
    the re-pose landed — configuration in the constant's comment), so
    the row stays a genuine pre-carve pin even though the old spelling
    has left the homogeneous path. Bit-exact ``==``: the two spellings
    were measured 0-ULP identical on every shipped quotient case.

    Scope (CS4a-R QA-F8): this row re-computes the pairing IN-TEST, so
    the PRODUCTION rate lines are covered elsewhere — sig_prod/sig_abs
    ride the D5 byte payload (`[M]` a point-weight mutation reds all 8
    byte rows + the production-rate-100 gate). And on the pose (unit
    weight) the volume-weighted and counting spellings are bit-identical
    (V ≡ 1), so this row carries no information about the K2a MECHANISM
    — that is G2.4 + G2.5's, per G2.4's inversion table.
    """
    mix = _mix(groups)
    problem = HomogeneousProblem(mix)
    space = _pose_space(mix)
    ng = mix.ng
    rng = np.random.default_rng(4242)
    phi = rng.random((ng, 1)) * 10.0

    production = space.euclidean().inner_product(
        np.asarray(problem.fission_production_field.values), phi
    )
    absorption = space.euclidean().inner_product(
        np.asarray(problem.absorption_cross_section_field.values), phi
    )
    frozen_production, frozen_absorption = _FROZEN_PRE_CARVE_RATES[groups]
    _require(
        production == frozen_production,
        f"production rate moved off the frozen pre-carve value: "
        f"{production!r} != {frozen_production!r}",
    )
    _require(
        absorption == frozen_absorption,
        f"absorption rate moved off the frozen pre-carve value: "
        f"{absorption!r} != {frozen_absorption!r}",
    )


def test_the_space_measure_is_consulted(monkeypatch) -> None:
    r"""**G2.5** ⭐ — G2.4's vv#19 partner: a point weight of 2.0 MOVES the answer.

    G2.4 alone is compatible with "the rate reads nothing"; this leg
    proves the re-posed pairing consults the SPACE's measure. Weight
    2.0 is deliberate: ×2 and ÷2 are exact in binary floating point, so
    every ratio below is asserted BIT-exactly. Expected moves — the
    normalization ⟨νΣf, φ⟩ = 100 divides the eigenvector by the doubled
    pairing, so ``flux`` HALVES; both condensed cross sections are
    UNCHANGED — σ̄x = ⟨Σx,φ⟩/⟨1,φ⟩ is the SAME pairing top and bottom, so
    the measure cancels (the CS4a-R XD-6 intensivity ruling: this leg is
    the measure-INVARIANCE witness — re-spell the denominator as a bare
    ``phi.sum()`` and it reds by exactly the weight factor, `[M]` probe
    ``scratch/cs4a_r_probe_one_group_xs_measure.py``); ``k_inf`` is
    unchanged (a ratio, blind by construction). Until CS4a-R this leg
    asserted the rates DOUBLE — the covariant behaviour the pre-review
    spelling shipped, recorded as intended before the intensivity ruling
    decided it.
    """
    import orpheus.homogeneous.solver as solver_module
    from orpheus.homogeneous.solver import solve_homogeneous_infinite

    mix = _mix("2g")
    baseline = solve_homogeneous_infinite(mix)

    def weighted_pose(m):
        return TensorSpace.of_axes(Factor.whole_on(energy_axis_of([m]), Kind.MEASURE, VarianceChart.DENSITY), Factor.whole_on(Axis(
                "spatial", (1,),
                origin=Declared(BasisKind.NODAL, DiagonalMetric(np.array([2.0]))),
            ), Kind.MEASURE, VarianceChart.DENSITY))

    monkeypatch.setattr(solver_module, "_pose_space", weighted_pose)
    weighted = solve_homogeneous_infinite(mix)

    _require(
        bool(np.array_equal(weighted.flux, baseline.flux / 2.0)),
        f"flux did not halve under a point weight of 2.0 — the re-posed "
        f"pairing is not consulting the space's measure: "
        f"{weighted.flux} vs {baseline.flux}",
    )
    _require(
        weighted.sig_prod == baseline.sig_prod
        and weighted.sig_abs == baseline.sig_abs,
        "the condensed cross sections moved under the weighted point — "
        "σ̄ = ⟨Σ,φ⟩/⟨1,φ⟩ must be measure-invariant (XD-6: both legs the "
        "same pairing, the weight cancels bit-exactly)",
    )
    _require(weighted.k_inf == baseline.k_inf, "k_inf moved under a measure change")


def test_minted_space_counting_premise() -> None:
    r"""**G2.6** — the PREMISE leg of the counting-measure adjoint theorem.

    The minted quotient space's metric is the identity — a fact about
    the MINT, red-capable (M2.7: give the point weight 2.0 and
    ``apply_metric`` moves). The theorem's conclusion (``A† = Aᵀ``) is
    then a corollary G2.7 cites, never measures.
    """
    for groups in ("1g", "2g", "4g"):
        space = _pose_space(_mix(groups))
        ng = int(space.shape[0])
        rng = np.random.default_rng(20260821)
        x = rng.random((ng, 1))
        y = rng.random((ng, 1))
        _require(
            bool(np.array_equal(space.apply_metric(x), x)),
            f"{groups}: the minted metric is not the identity",
        )
        _require(
            space.euclidean().inner_product(x, y) == float(np.sum(x * y)),
            f"{groups}: the minted pairing is not the bare contraction",
        )
        axes = space.axes
        assert axes is not None
        _require(
            isinstance(axes[0], EnergyAxis) and isinstance(axes[0].form, NoForm),
            f"{groups}: the energy factor is not the counting EnergyAxis",
        )
        _require(
            np.array_equal(axes[1].form.weights, np.ones(axes[1].shape)),
            f"{groups}: the quotient point is not counting-weighted",
        )


def test_adjoint_equals_transpose_on_the_minted_space() -> None:
    r"""**G2.7** — the counting-measure adjoint COROLLARY. Claim kind: THEOREM.

    ``op.H.apply(x) == op.apply_transpose(x)`` for all four energy
    leaves on the minted space. Falsifier honesty (CS4a-R QA-F3): the
    only REACHABLE falsifier is ``AdjointOperator.apply`` ceasing to
    delegate to ``apply_transpose`` (which also reds D4b) — the metric
    factors are provably ``is``-identity on the counting space, so `[M]`
    even a dense AFFINE ``apply_transpose`` passes this equality (a
    "leaf gaining a non-diagonal energy coupling", this docstring's
    pre-review falsifier, cannot fire it).

    ⛔ **This gate does NOT certify that the threaded metric is
    consulted.** ``[M]`` 2026-08-20 (verification plan F1): ``.H`` vs
    ``apply_transpose`` reads ``0.000e+00`` for all four leaves with
    ``space=None``, with the quotient space, and ``≤2.2e-16`` on a
    meshed spherical bulk of 56 000× volume spread — ``[G, Aᵀ] = 0``
    exactly, because the leaves are spatially diagonal and the energy
    metric is counting by an ``EnergyAxis`` construction refusal. There
    is no reachable falsifier on any counting space. The
    metric-consultation claim is discharged by
    :func:`test_H_MOVES_under_a_per_group_weighted_axis` (D4b, the
    promoted sole witness) and by nothing else.
    """
    mix = _mix("2g")
    mat_xs = unit_cell_carrier({0: mix}).mat_xs
    space = _pose_space(mix)
    operators = {
        "C": MultiplicationOperator(
            coefficient=CrossSectionField.total_of(mat_xs), domain=space, codomain=space,
        ),
        "IsoS": IsotropicScattering.from_material_xs(mat_xs, space=space),
        "IsoN2N": IsotropicN2N.from_material_xs(mat_xs, space=space),
        "F": IsotropicFission.from_material_xs(mat_xs, space=space),
    }
    x = np.array([[1.25], [-0.75]])
    for name, op in operators.items():
        adjoint_image = np.asarray(op.H.apply(x))
        transpose_image = np.asarray(op.apply_transpose(x))
        _require(
            bool(np.array_equal(adjoint_image, transpose_image)),
            f"{name}: the counting-measure corollary broke — .H no longer "
            f"equals the transpose on the minted space (a leaf gained a "
            f"non-diagonal energy coupling?)",
        )
