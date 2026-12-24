r"""A homogeneous CP cell with a white boundary is an infinite medium.

The closed form (Wigner–Seitz). A homogeneous cell whose boundary
re-emits its outgoing partial current isotropically (the white, or Mark,
boundary) cannot lose neutrons, so it is an infinite medium: in every
group the flux is flat in space, the group spectrum is the
infinite-medium eigenvector, and ``k = k∞``. For discrete collision
probabilities the statement holds EXACTLY, not to discretisation error:
the white fill makes every row of :math:`P^\infty` sum to 1
(:eq:`p-inf`, :eq:`cp-infinite-lattice-sum`), reciprocity
:math:`\Sigma_t V_i P_{ij} = \Sigma_t V_j P_{ji}` then makes the uniform
vector a fixed point of the CP equations, and the solve reduces to the
0-D eigenproblem. So the rows below compare a CP solve with a closed
form to the solver's own tolerance.

The reference. The dense 0-D pencil ``ρ(A⁻¹F)`` with
``A = diag(Σ_t) − Σ_s0ᵀ`` (``SigS`` is stored ``[from, to]``) and
``F = χ ⊗ νΣ_f``, assembled here from the raw arrays of the
:class:`~orpheus.data.macro_xs.mixture.Mixture`, independently of every CP
matrix. The dense eigensolver is a shared, trusted primitive
(``instrument-doctrine`` X4); the pencil itself is pinned against the
SymPy k∞ of the homogeneous derivations by
:func:`test_the_pencil_reproduces_the_sympy_kinf`.

The rows, per configuration:

- C1, ``|k − k∞| ≤ 10 × keff_tol``, with ``keff_tol`` read from the
  :class:`~orpheus.cp.solver.CPParams` that drove the solve.
- C2, per group, ``max_i |φ_ig / ⟨φ_g⟩ − 1| ≤ _FLATNESS_BAND``, with
  ``⟨φ_g⟩`` the volume-weighted cell average.
- C3, the group spectrum ``⟨φ_g⟩ / Σ_g ⟨φ_g⟩`` equals the pencil's
  eigenvector to ``10 × flux_tol``.

The three rows partition the defects, measured 2026-09-25 with four
in-process arms over this module (``python -O``; per-arm counts are over
the 33 configurations green at the time (the three #509 sphere cells excluded), 27 for C2):

========================================  ======  ======  ======
arm                                       C1      C2      C3
========================================  ======  ======  ======
A: the white fill dropped (vacuum)        33 red  27 red  33 red
B: the white fill halved (albedo ½)       33 red  27 red  33 red
C: a 1e-3 row-sum defect, one P_cell row  blind   27 red  blind
D: the scattering transpose flipped       33 red  blind   33 red
========================================  ======  ======  ======

So ``k`` and the spectrum are invariant under a conservation defect of
one row of :math:`P^{cell}` (``instrument-doctrine``, the stabiliser;
``vv-principles`` Mode 12): C2 is the only row that sees it, and C1
alone would be a gate whose invariance group contains that error. The
flat shape is invariant under a wrong scattering convention, which only
C1 and C3 see.

What they null: spatial heterogeneity (one material). The heterogeneous
continuous rung is #507; the flat-source CP discrete-exact cases carry
the heterogeneous discrete claim.

The grid: coordinate ∈ {slab, cylinder, sphere} × R ∈ {0.5, 2, 10} cm
(mixture A has ``Σ_t`` between 0.4 and 1.05 cm⁻¹, so these are about
0.2 to 10 mean free paths; 0.5 is leakage-dominated, where the white
boundary carries the whole answer) × groups ∈ {2, 4}. At one group
``k = νΣ_f/Σ_a`` is independent of the flux shape (``vv-principles``
anti-pattern 3), and the 1G sphere at R = 10 shows ``k = k∞`` exactly
while its shape is wrong (the RECORD row below). Also: a geometrically
graded mesh (11 cells, refined toward the OUTER boundary) at R = 0.5 and
R = 4, and a ONE-cell mesh at R = 2. A one-cell mesh is flat by
construction, so it carries C1 and C3 and not C2.

#509, closed by #578 (2026-10-10). Until then the CP sphere's line density
over the impact parameter was spelled ``y`` with a literal 2 where the
measure is ``2 pi y`` (``LineQuotient.over(Omega).density``), so its first-collision
probabilities read ``1/pi`` of the closed form and the white cell was not
flat at large optical radius (``k/k_inf - 1 = 4.7e-2`` at R = 10, 2G;
flatness deviation 4.8e-2 at 1G). The three sphere cells that were strict
xfails citing #509 (R = 10 at 2G and 4G, graded R = 4 at 4G) pass since the
density is read from the chart; :func:`test_the_1g_sphere_at_ten_mean_free_paths_is_flat`
is the row that recorded the defect, re-posed as the law it now meets.
"""
from __future__ import annotations

import contextlib
import dataclasses
import functools
import io

import numpy as np
import pytest

from orpheus.cp.solver import CPParams, CPResult, solve_cp
from orpheus.data.macro_xs.mixture import Mixture
from orpheus.derivations import get as get_case
from orpheus.data.macro_xs.synthetic import get_mixture
from orpheus.geometry import CoordSystem, Domain
from orpheus.transport.boundary_conditions import WallCondition
from orpheus.mesh import CellEdges, CellsByCount
from orpheus.mesh.structured import StructuredMesh
from tests.gates.cp._cp_geometry import cp_body
from tests._harness import meshes

_MAT_ID = 2

#: The solver tolerances that drive every solve here. C1 and C3 read
#: their bounds off the instance that drove the solve, never a copy.
_PARAMS = CPParams(keff_tol=1e-12, flux_tol=1e-12, max_outer=2000)

#: C2's band: a relative flatness bound measured over the population, not
#: derived from one tolerance (the flux is flat to rounding, independently
#: of how far the power iteration ran). Measured 2026-09-25 over the 27
#: spatial configurations below that realise the closed form: worst
#: 5.4e-14 (CAR-R0.5-graded11-4g), so the band has about 19x headroom.
#: The weakest signal it must see is 3.4e-5 (arm C, a 1e-3 row-sum defect
#: on one row of P_cell, weakest over the same 27 configurations).
_FLATNESS_BAND = 1e-12

_FOUNDATION = "tests/gates/cp/test_verification.py::TestMultiGroupProperties"
_PENCIL_ROWS = (
    "tests/gates/cp/test_white_boundary_infinite_medium.py"
    "::test_the_pencil_reproduces_the_sympy_kinf",
)


@dataclasses.dataclass(frozen=True)
class WhiteCell:
    """One homogeneous white-boundary configuration of mixture A."""

    coord: CoordSystem
    radius: float  # outer radius or slab width [cm]
    mesh: str  # "uniform", "graded" or "one-cell"
    n_cells: int
    groups: str  # macro_xs.synthetic group key, "2g" or "4g"

    @property
    def id(self) -> str:
        return (f"{self.coord.name[:3]}-R{self.radius:g}-{self.mesh}"
                f"{self.n_cells}-{self.groups}")

    def edges(self) -> np.ndarray:
        """Cell edges [cm]; the graded mesh is geometric, refined toward
        the outer boundary (spacing ratio about 0.66 per cell)."""
        if self.mesh == "uniform":
            return np.linspace(0.0, self.radius, self.n_cells + 1)
        if self.mesh == "graded":
            edges = self.radius * (1 - np.geomspace(1.0, 1e-2, self.n_cells + 1)) / (1 - 1e-2)
            edges[0], edges[-1] = 0.0, self.radius
            return edges
        return np.array([0.0, self.radius])

    def mesh1d(self) -> StructuredMesh:
        # The outer face is the tag 0, bound to the white wall at the solve (the curvilinear cell's only face: its axis
        # or centre is not a boundary); on a slab, a mirror at the left face,
        # which CP's kernel images whatever is declared (#513).
        geometry = cp_body(
            self.coord, (0.0, self.radius), (_MAT_ID,), 0,
        )
        rule = (CellEdges(self.edges()) if self.mesh == "graded"
                else CellsByCount.uniform_width(self.n_cells))
        return meshes.mesh_of(geometry, rule)

    def foundation_rungs(self) -> tuple[str, ...]:
        """The CP matrix-property rungs for this coordinate (2G): the
        white-filled P_inf row sums and a reciprocity pair."""
        tag = f"2g-CoordSystem.{self.coord.name}"
        return (f"{_FOUNDATION}::test_row_sums_multigroup[{tag}]",
                f"{_FOUNDATION}::test_reciprocity_multigroup[{tag}]")


def _grid() -> list[WhiteCell]:
    cells = []
    for coord in (CoordSystem.CARTESIAN, CoordSystem.CYLINDRICAL, CoordSystem.SPHERICAL):
        for groups in ("2g", "4g"):
            cells += [WhiteCell(coord, radius, "uniform", n, groups)
                      for radius, n in ((0.5, 5), (2.0, 10), (10.0, 20))]
            cells += [WhiteCell(coord, radius, "graded", 11, groups) for radius in (0.5, 4.0)]
            cells.append(WhiteCell(coord, 2.0, "one-cell", 1, groups))
    return cells


#: The sphere cells the CP sphere's lost pi (ERR-107, until #578 the xfails of #509) reddens, by id: the large group
#: optical radius ones. `[M]` 2026-10-11, the density divided by pi again (``ta/battery`` arm CP_pi_back): exactly these
#: three cells red in C1, C2 and C3; every other cell stays green.
_ERR_107_CELLS = frozenset({"SPH-R10-uniform20-2g", "SPH-R10-uniform20-4g", "SPH-R4-graded11-4g"})


def _params(cells: list[WhiteCell]) -> list:
    out = []
    for cell in cells:
        marks = [pytest.mark.rests_on(*cell.foundation_rungs(), *_PENCIL_ROWS)]
        if cell.id in _ERR_107_CELLS:
            marks.append(pytest.mark.catches("ERR-107"))
        out.append(pytest.param(cell, id=cell.id, marks=marks))
    return out


@functools.cache
def _mixture(groups: str) -> Mixture:
    return get_mixture("A", groups)


_ALL_CELLS = _grid()
_SPATIAL_CELLS = [c for c in _ALL_CELLS if c.mesh != "one-cell"]
_ALL_PARAMS = _params(_ALL_CELLS)
_SPATIAL_PARAMS = _params(_SPATIAL_CELLS)


@functools.cache
def _infinite_medium(groups: str) -> tuple[float, np.ndarray]:
    """k∞ and the normalised group spectrum of mixture A, from the dense
    0-D pencil assembled from the raw arrays."""
    mix = _mixture(groups)
    for order, sig2 in enumerate(mix.Sig2):
        # Premise: A below omits the (n,2n) loss; every library mixture
        # ships Sig2 = 0, and a non-zero one would make the pencil wrong.
        assert sig2.count_nonzero() == 0, (
            f"mixture A {groups} carries (n,2n) at order {order}; the pencil omits it"
        )
    sig_s0 = mix.SigS[0].toarray()  # [from, to] [1/cm]
    loss = np.diag(mix.SigT) - sig_s0.T  # [1/cm]
    production = np.outer(np.asarray(mix.chi), mix.SigP)  # [1/cm]
    eigenvalues, eigenvectors = np.linalg.eig(np.linalg.solve(loss, production))
    dominant = int(np.argmax(np.real(eigenvalues)))
    spectrum = np.abs(np.real(eigenvectors[:, dominant]))
    return float(np.real(eigenvalues[dominant])), spectrum / spectrum.sum()


@functools.cache
def _solve(cell: WhiteCell) -> tuple[CPResult, CPParams]:
    params = _PARAMS
    with contextlib.redirect_stdout(io.StringIO()):
        result = solve_cp({_MAT_ID: _mixture(cell.groups)}, cell.mesh1d(), params, boundary_conditions={0: WallCondition.white()})
    assert result.record.fully_converged, f"{cell.id}: the CP solve did not converge"
    return result, params


def _group_averages(cell: WhiteCell, result: CPResult) -> np.ndarray:
    """The volume-weighted cell average of the flux per group, ``(ng,)``."""
    volumes = result.geometry.volumes
    return volumes @ result.flux / volumes.sum()


@pytest.mark.foundation
@pytest.mark.rests_on(
    "tests/gates/homogeneous/test_homogeneous.py::test_kinf_exact[homo_2eg]",
    "tests/gates/homogeneous/test_homogeneous.py::test_kinf_exact[homo_4eg]",
)
@pytest.mark.parametrize("groups, case_name", [("2g", "homo_2eg"), ("4g", "homo_4eg")])
def test_the_pencil_reproduces_the_sympy_kinf(groups: str, case_name: str) -> None:
    r"""The in-test reference agrees with the SymPy k∞ of the homogeneous
    derivations for the same mixture (a different derivation: the
    characteristic polynomial, not a dense eigensolve), so the rows below
    compare against a reference that is itself anchored. The case's
    material is checked to be mixture A first."""
    case = get_case(case_name)
    (case_mix,) = case.materials.values()
    mix = _mixture(groups)
    for field in ("SigT", "SigP"):
        np.testing.assert_array_equal(getattr(case_mix, field), getattr(mix, field))
    k_inf, _ = _infinite_medium(groups)
    assert abs(k_inf - case.k_inf) <= 1e-13 * case.k_inf, (k_inf, case.k_inf)


@pytest.mark.l1
@pytest.mark.verifies("cp-white-cell-infinite-medium", "p-inf", "cp-infinite-lattice-sum")
@pytest.mark.parametrize("cell", _ALL_PARAMS)
def test_k_is_the_infinite_medium_k(cell: WhiteCell) -> None:
    """C1: ``|k − k∞| ≤ 10 × keff_tol`` (keff_tol of the driving
    CPParams). Measured worst 2.1e-13 (CAR-R4-graded11-2g) against 1e-11.
    Blind to a one-row conservation defect of P_cell (arm C); see the
    module docstring."""
    result, params = _solve(cell)
    k_inf, _ = _infinite_medium(cell.groups)
    bound = 10 * params.keff_tol
    assert abs(result.keff - k_inf) <= bound, (
        f"{cell.id}: k = {result.keff!r}, k∞ = {k_inf!r}, "
        f"|Δk| = {abs(result.keff - k_inf):.3e} > {bound:.1e}"
    )


@pytest.mark.l1
@pytest.mark.verifies("cp-white-cell-infinite-medium", "p-inf", "cp-infinite-lattice-sum")
@pytest.mark.parametrize("cell", _SPATIAL_PARAMS)
def test_flux_is_flat_in_every_group(cell: WhiteCell) -> None:
    """C2: per group, ``max_i |φ_ig/⟨φ_g⟩ − 1| ≤ _FLATNESS_BAND``. The only
    row that sees a conservation defect of one row of P_cell (arm C), to
    which C1 and C3 are blind; itself blind to the scattering convention
    (arm D)."""
    result, _ = _solve(cell)
    deviation = np.max(np.abs(result.flux / _group_averages(cell, result) - 1.0), axis=0)
    assert np.all(deviation <= _FLATNESS_BAND), (
        f"{cell.id}: per-group flatness deviation {deviation} > {_FLATNESS_BAND:.0e}"
    )


@pytest.mark.l1
@pytest.mark.verifies("cp-white-cell-infinite-medium", "p-inf", "cp-infinite-lattice-sum")
@pytest.mark.parametrize("cell", _ALL_PARAMS)
def test_group_spectrum_is_the_infinite_medium_eigenvector(cell: WhiteCell) -> None:
    """C3: the normalised group spectrum equals the pencil's dominant
    eigenvector to ``10 × flux_tol``. Measured worst 4.9e-13
    (CYL-R0.5-uniform5-2g) against 1e-11. Sees the scattering-transpose
    convention (arm D); blind to arm C."""
    result, params = _solve(cell)
    _, reference = _infinite_medium(cell.groups)
    averages = _group_averages(cell, result)
    spectrum = averages / averages.sum()
    bound = 10 * params.flux_tol
    np.testing.assert_allclose(
        spectrum, reference, rtol=0.0, atol=bound,
        err_msg=f"{cell.id}: group spectrum is not the infinite-medium eigenvector",
    )


@pytest.mark.l1
@pytest.mark.catches("ERR-107")
@pytest.mark.verifies("cp-white-cell-infinite-medium")
def test_the_1g_sphere_at_ten_mean_free_paths_is_flat() -> None:
    """The 1G sphere, R = 10 cm, 10 uniform cells, white boundary, is flat to ``_FLATNESS_BAND``. At one group
    ``k = k_inf`` whatever the shape, so only the shape can see a wrong line density.

    Until #578 this row was the RECORD of #509 (green while the deviation stayed above 1e-3; measured 4.8e-2 on
    2026-09-25). `[M]` 2026-10-10 after the density was read from ``LineQuotient.over(Omega).density``: 5.6e-16. First red: the
    sphere's y-weights divided by pi (the spelling before #578), deviation 4.8e-2.
    """
    cell = WhiteCell(CoordSystem.SPHERICAL, 10.0, "uniform", 10, "1g")
    result, _ = _solve(cell)
    deviation = float(np.max(np.abs(result.flux / _group_averages(cell, result) - 1.0)))
    assert deviation <= _FLATNESS_BAND, f"1G sphere R = 10: flatness deviation {deviation:.2e}"
