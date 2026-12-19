#!/usr/bin/env python3
"""Run the SLAB collision probability transport calculation.

Uses the same materials and geometry as the Discrete Ordinates (SN)
exercise to allow direct slab-to-slab comparison of eigenvalues.

Reference results:
    SN (slab geometry):   keff = 1.04188
"""

from pathlib import Path

from orpheus.data.macro_xs.recipes import borated_water, uo2_fuel, zircaloy_clad
from orpheus.geometry import CoordSystem, Domain, MirrorDeck
from orpheus.geometry.face import Face
from orpheus.mesh import CellsByCount, Mesher
from orpheus.cp.solver import solve_cp
from orpheus.transport.boundary_conditions import WallCondition

OUTPUT = Path("results")


def main():
    print("=" * 70)
    print("COLLISION PROBABILITY (SLAB) — PWR PIN CELL")
    print("=" * 70)

    # Same materials as SN
    fuel = uo2_fuel(temp_K=900)
    clad = zircaloy_clad(temp_K=600)
    cool = borated_water(temp_K=600, pressure_MPa=16.0, boron_ppm=4000)
    materials = {2: fuel, 1: clad, 0: cool}

    # Match SN geometry: fuel 0.9 cm, clad 0.2 cm, coolant 0.7 cm.
    # Geometry layer: shape + BCs only. Mesh layer: per-region cell counts.
    # CP's slab kernel images a mirror at the left face (the fuel centreline), and closes the right face
    # (the cell boundary) with the white wall: the right face is the tag 0, bound to the white wall at the solve.
    geom = Domain.from_thicknesses(coord=CoordSystem.CARTESIAN, thicknesses=(0.9, 0.2, 0.7), mat_ids=(2, 1, 0), roles={Face(0, -1): MirrorDeck(), Face(0, 1): 0})
    mesh = Mesher(geom).partition((
        CellsByCount.uniform_volume(10),  # fuel
        CellsByCount.uniform_volume(3),   # clad
        CellsByCount.uniform_volume(7),   # cool
    )).mesh

    n_fuel = (mesh.mat_ids == 2).sum()
    n_clad = (mesh.mat_ids == 1).sum()
    n_cool = (mesh.mat_ids == 0).sum()

    print(f"\n  Half-cell: {mesh.total_width:.3f} cm")
    print(f"  Fuel: {mesh.volumes[mesh.mat_ids == 2].sum():.3f} cm")
    print(f"  Clad: {mesh.volumes[mesh.mat_ids == 1].sum():.3f} cm")
    print(f"  Cool: {mesh.volumes[mesh.mat_ids == 0].sum():.3f} cm")
    print(f"  Sub-regions: {n_fuel} fuel + {n_clad} clad "
          f"+ {n_cool} cool = {mesh.N} total")
    print()

    result = solve_cp(materials, mesh, boundary_conditions={0: WallCondition.white()})

    print(f"\n  keff = {result.keff:.5f}  (SN slab reference: 1.04188)")
    print(f"  Outer iterations: {len(result.keff_history)}")
    print(f"  Wall time: {result.elapsed_seconds:.1f}s")


if __name__ == "__main__":
    main()
