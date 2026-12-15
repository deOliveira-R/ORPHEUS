# W6 (Geometry) — the synthesis of the design panel

**Inputs.** Three drafts: group first (`panel/design_group_first.md`, "GF"), chart first (`panel/design_chart_first.md`, "CF") and consumer first (`panel/design_consumer_first.md`, "UF"). Three attacks: native structure (`panel/attack_native_structure.md`), elegance (`panel/attack_elegance.md`) and claims (`panel/attack_claims.md`). The opening inputs (`opening_inputs.md`), contract 2 of `.claude/plans/ontology_w1_spec.md` (lines 296-335), and the rulings of `.claude/plans/boundary_law_ontology.md` (architecture E; the ninth, tenth and twelfth exchanges).

**Tree measured.** The main checkout at `de62cedb1` (branch `refactor/ontology`). N12, the in-flight W1 unit, has its head at `1bc8e5beb` in `.claude/worktrees/w1-n11-a5`. It is **not merged**: `git merge-base --is-ancestor` returned false on 2026-12-14. Its file list is `panel/_n12_files.txt` (187 files).

**Probes written for this synthesis.** Both run from any directory and print `orpheus.__file__` first.
- `synth/polar_probe.py` tests the polar claim against the tree (blocks P1 to P8).
- `synth/donewhen.py` holds the done-when predicates, repaired. It exits 1 while any predicate is red. Its reading on 2026-12-14 is `synth/donewhen.out`.
- `synth/polar_probe.out` is the polar probe's reading on 2026-12-14.
- `synth/reconcile.py` reconciles two counts with the opening inputs (section 2.3 and section 2.5).

The command for either is `R=/Users/rodrigo/git/nuclear/ORPHEUS; cd /tmp && $R/.venv/bin/python -I $R/scratch/ontology/w6/synth/<name>.py`.

**Markers.** `[M]` is measured, with the probe block or the file and section. `[R]` is reasoned and not measured.

**The design in one sentence.** Each geometry is a group with translations, and every group in use acts polarly. Its orbit space is therefore a `Quotient` carrying a section Σ, a finite Weyl group W and an orbit volume. A domain is a box in that section with two colourings: materials on one region partition, and roles on typed faces. A mesh is that domain with axes, and there is one locator, on the partition.

---

## 1. The one idea: every continuous group in use acts polarly

### 1.1 The claim, in plain words

A group G acting by isometries on ℝⁿ acts *polarly* when there is a flat subspace Σ, the *section*, that meets every orbit and meets it orthogonally.

What this gives:
- The *Weyl group* `W = N_G(Σ)/Z_G(Σ)` is finite. It is the elements of G that map Σ to itself, modulo those that fix Σ pointwise.
- The orbit space is the section folded by W: `ℝⁿ/G = Σ/W`.

From the pair (Σ, W), five things follow without further data:
1. **The orbit coordinate.** It is the point of Σ/W that an orbit meets. For the cylinder this is r = |(x, y)|.
2. **An exact section.** Σ itself is a set of representatives: `π(section(c)) = c`.
3. **The density.** The coarea formula, Weyl integration in the compact case, weights Σ by the volume of the orbit through each point: 1, 2πr and 4πr² for the three 1-D charts.
4. **The strata.** These are the walls of W, the fixed sets of its reflections, where the orbit drops in dimension: the cylinder's axis and the sphere's centre. A field on the orbit space is regular at a wall when it is even across it.
5. **The admissible decks.** A deck is a fold of the domain onto itself, held in orbit coordinates. The decks are the isometries of Σ that normalise W, taken modulo W: `N_{Isom(Σ)}(W)/W`. This is the twelfth exchange's `N(G_c)/G_c`, read on the section.

Three rules then follow from the one object (Σ, W):
- **"The radial centre is not a face."** r = 0 lies on a wall of W, so it is interior to Σ/W. It is a fold of the section, not an edge of the domain.
- **"Regularity at a stratum."** A function on Σ/W is a W-invariant function on Σ. Restricted invariants are exactly the W-invariants (Chevalley restriction), so regularity is evenness across the wall.
- **"No deck on a curved face."** When W = Z₂ is the reflection of a line at 0, the only isometries of the line that normalise it are x ↦ ±x. No translation normalises it, and no reflection at a point other than 0 does. So `N(W)/W` is trivial, and *no* face of a radial axis admits a deck, whether it is the outer face or the inner face of a hollow body.

The first two follow from the walls of W. The third follows from the normaliser of W. **They are two readings of one object, not one predicate.** The hollow inner face separates them: it is a face (not on a wall), and it admits no deck (trivial normaliser). The tree spells the two readings at two tag tests. `CoordSystem.boundary_points` (`coord.py:185`) gives the first. `admitted_decks` (`deck.py:333`, `coord is not CARTESIAN and axis == 0`) gives the second. `[M]` P4: on the cylinder and the sphere, r = 0 is not a face, the hollow inner end is a face, and axis 0 admits no deck.

### 1.2 The table

| row | G_c (the continuous group) | Σ (section) | W | density on Σ | strata (walls of W) | status |
|---|---|---|---|---|---|---|
| Cartesian 1-D (slab) | translations along y and z, with O(2) of the (y,z) plane (linear part `O2("x")`) | the x line | trivial | 1 | none | W, Σ, density, strata `[M]` P1, P2, P7, P4 |
| Cartesian 2-D (x,y) | translations along z, with the z mirror | the xy plane | trivial | 1 | none | `[R]`; cell volumes `[M]` P5 (8.7e-4 against a grid count); faces `[M]` P6 |
| Cartesian 3-D | none (the identity) | ℝ³ | trivial | 1 | none | `[R]`; faces `[M]` P8 (six faces, mirror and translation on each axis) |
| cylinder 1-D radial | translations along z, with D∞h about z | the x line | Z₂ (x ↦ −x) | 2πr | the axis r = 0, isotropy D∞h | W `[M]` P1; section `[M]` P2; density `[M]` P7 (0 ulps); stratum `[M]` P4 |
| cylinder (r,z) | rotations about z, with the mirrors containing z (O(2) about z) | the xz plane | Z₂ (x ↦ −x) | 2πr | the line r = 0 (the z axis) | `[R]`, no 2-D `Chart` exists; cell volumes `[M]` P5 (7.9e-3, a coarse grid); r = 0 absent from the faces `[M]` P6 |
| sphere 1-D | O(3) about the centre | the x line | Z₂ (x ↦ −x) | 4πr² | the centre, isotropy O(3) | W `[M]` P1; section `[M]` P2; density `[M]` P7 (at most 2 ulps); stratum `[M]` P4 |

**The readings behind the table.**
- **P1**, the Weyl group. `Chart(coord).contains` decides which of four section-reversing motions lie in G_c: the reflection of e_x, the half-turns about z and about y, and −I. The slab admits 0 of 4. The cylinder and the sphere admit 4 of 4. The control is the identity, which is contained in all three.
- **P2**, the exact section. `Chart.orbit_coordinate(c·e_x) == c` holds bitwise on 1001 points of [0, 7.3] for all three charts. `π(−2e_x)` reads 2.0 on the cylinder and the sphere (W folds the line) and −2.0 on the slab.
- **P7**, the density. `CoordSystem.measure_density(r)` equals the orbit volume 1, 2πr and 4πr² to 0, 0 and 2 ulps on 2001 points of [0, 5]. On the sphere 1080 of 2001 points are bitwise equal. `compute_areas_1d` is 0 ulps on all three. The control is 2πr read against the sphere's density, which differs by up to 282.7.
- **P3**, the cell measure. `CoordSystem.measure` was compared with a Lebesgue count of the preimage under the shipped quotient map. The relative differences are 8.1e-7 on the slab, 1.8e-5 on the cylinder and 1.4e-3 on the sphere (a 300³ grid). The control is r³ in place of r² on the cylinder, which misses by 1.07. One upstream is shared: `Chart.kept_columns` reads `measure_coordinate.exponent` (`chart.py:122-124`), so the grid side and the table side share one integer per row. P3 is evidence for the integrand, not for that integer.
- **Decks, from the native-structure attack N3** (`[R]` by hand, compared with `admitted_decks`). On the slab's axis, on the z axis of (r,z), and on each Cartesian axis, `N(W)/W` contains the mirror and the translation, and `admitted_decks` agrees on all of these. On the (x,y) plane, `N(W)/W` is all of E(2), which adds the rotation and the glide. Neither is minted: both are `DEFERRED_DECKS` rows.

### 1.3 Where the claim fails or is unnecessary

- **The screw fails.** A screw motion about z with pitch h ≠ 0 generates a one-parameter group whose Killing field X has X·(curl X) = 2h ≠ 0. By Frobenius, the distribution orthogonal to its orbits is not integrable, so there is no orthogonal section, no Weyl group and no folding. `[R]` native-structure attack N2; the probe prints +0.60 at h = 0.3 and 0.00 at h = 0. The tree has 0 consumers of a helical geometry `[R]`, since no row of the twelve in GF section 2 is used by a method. The screw is the one non-polar row of GF's twelve.
  - The design therefore admits a group only if it is polar, and refuses the screw at construction. That refusal is a declared scope boundary (`SCOPE-BOUNDARY[guard]`), whose missing machinery is a general orbit-space engine for non-polar actions (question Q3).
- **Cartesian with translations only is unnecessary.** W is trivial, the density is 1 and there are no strata. The polar data says only that the orbit coordinate is the kept Cartesian coordinates, which the axis tuple already says. Nothing is lost by treating these rows by the same object, and nothing is gained except uniformity. The claim earns its keep on the three curvilinear rows.
- **The 3-D Cartesian row has no continuous group at all.** Its only structure is the deck group on the box. The polar machinery degenerates to Σ = ℝ³ and W = 1.

---
## 2. The composed design, concept by concept

The concepts follow the order of the W6 outcome row. The layer contract holds throughout: `geometry/` imports only `values/` (`tests/gates/test_layer_imports.py`), so every type below except the mesh lives in `geometry/`. The mesh lives in `mesh/`, which may import `geometry/`.

### 2.1 The group with translations: `SpatialGroup`

**What it is.** A closed subgroup G of the rigid motions E(d) = ℝᵈ ⋊ O(d). Every such group sits in the exact sequence `1 → T → G → P → 1`. Here T = G ∩ ℝᵈ is its translation subgroup, and P ⊂ O(d), its *point group*, is the set of linear parts.

T is a continuous part U (a linear subspace) plus a lattice Λ in a complement of U. The non-symmorphic shift v assigns to each linear part the translation it carries modulo T (a glide or a screw). The structure is a group extension. The membership law is: m = (Q, t) ∈ G iff Q ∈ P and t − v(Q) ∈ U + Λ.

**Type.** `SpatialGroup(dimension: int, translations: Subspace, lattice: Lattice, point: PointGroup, shift: ShiftMap)`.
- The shape is chart-first's (U, Λ, P, v) with the dimension stated.
- The point group is held once. The continuous rotations are read from P's identity component, never stored as a second field. This fixes the elegance finding GF-2, the rotation algebra stored twice.
- **Invariant:** P normalises U + Λ.
- **Admission:** the action of the continuous part is polar (section 1). A non-polar group (the screw) is refused at construction, under a declared scope boundary (Q3).
- **Content identity:** the canonical (d, U, Λ, P, v). Two generating sets of one group compare equal. For example, two mirrors at x = 0 and x = L is the same group as one mirror and the translation 2L. This closes the defect that round 2 item 2 measured (closure to order 2), cited by the elegance attack, line 144.
- **Module:** `geometry/spatial_group.py`.

**The normaliser takes the whole motion.** `is_normalised_by(m)` tests `m G m⁻¹ = G` on (Q, t). `[M]` claims F6: the linear-part-only test `SubgroupOfO3.Dinfh.is_normalised_by(translation e_x)` answers `True` today. That is wrong for the slab's x-mirror, which a translation along x does not normalise.

**What it replaces.** It is the group a `Quotient` of ℝ³ is taken by. Today `RealSpace(3).quotient` raises on 3 of 3 linear parts, `[M]` `donewhen.py` DW1, so no group value with translations exists. `Chart.group`'s `match` (`chart.py:127`) becomes the parse edge of section 2.3.

**Where Γ̄ lives.** The deck group Γ̄ is the discrete group of folds of the domain. It is a `SpatialGroup` on Σ, with dimension equal to the orbit-space dimension, never a group in E(3).
- `[M]` claims F6: `SubgroupOfO3.Dinfh` has no axis, so a slab with one mirror cannot be held as a 3-D group (the native-structure attack, F3).
- With the decks minted today (mirror and translation), Γ̄ is a product of per-axis subgroups of E(1): {1, Z₂, Z, D∞}. `[M]` native-structure N4: axis-aligned decks commute; the quarter turn and the glide do not.

**Source and findings answered.** The group shape is CF's. Polarity as admission is the native-structure attack's frame F1. The whole-motion normaliser is CF's G-list, reproduced by claims F6. Γ̄ on Σ is native-structure F3, which refutes GF section 6.2.

### 2.2 The orbit space: `Quotient` with a section

**What it is.** ℝⁿ/G = Σ/W (section 1). The `Quotient` (`geometry/manifold.py`) already carries the base, the group, the orbit coordinate, the lift and the catalogue of directions. CF section 1 counts 11 of its fields and laws, and finds that 0 of them need a second type.

**The type gains two things.**
- **`section: Section(subspace, weyl: PointGroup)`.** The lift is then exact, because the section is a set of representatives. `[M]` claims F6: `Quotient.lift` is documented as the barycentre, a right inverse into the ball, so an ℝ³/O(3) entry needs this new slot.
- **`orbit_volume(c)`, the density.** For the three 1-D rows it is bitwise the existing `CoordSystem.measure_density`, `[M]` P7. The measure constant stays the recursion `V_d = V_{d−2}·2π/d`. That recursion is bitwise equal to `measure_constant`, and the closed form π^{d/2}/Γ(d/2+1) misses at d = 3, `[M]` native-structure N1a and N1c.

**`Quotient.by` widens** from `SubgroupOfO3` to `SpatialGroup`. A `SubgroupOfO3` is the `SpatialGroup` with U = 0, Λ = 0 and v = 0, so the existing `SPHERE.quotient(...)` callers pass through one constructor; there is no union head.
- `[M]` claims F6: 23 `.by` sites. 15 are inside `manifold.py`, 1 is a homonym (`reference/certificate.py:120`), and 7 are in 4 numerics files.
- 3 of those numerics files are N12 files (claims F2), so the retype waits for N12.
- `generating_measure.py:964` matches on `(base, by)` and is reached through `quadrature/registry.py:180`, an N12 file. Every new catalogue entry and the retype must meet it.

**Content identity.** A `Quotient` has a content digest, but `encode_exact` refuses it because it holds a `functools.partial`. `[M]` elegance GF-7. The type is made encodable in the same unit; this is a precondition of the memo keying a mesh that holds a `Quotient`.

**`OrientedLines`.** This is the quotient of the space of oriented lines by G. It is the home of CP's `beam_density` and `line_domain`, which CP reads at `cp/solver.py:273` and `:275`. `Chart` cannot retire until this exists (elegance UF-1, a violation found against consumer-first).
- `DirectionDomain` (the directions at an orbit point) is the quotient of S² by the stabiliser of that point.
- `[M]` claims F6: the catalogue lacks `S²/Dinfh` and `S²/D_1h`, so those two entries are owed before `Chart.directions_at` folds into the `Quotient`.

**`Chart` retired.** It carries nothing the group lacks: elegance CF-1, a violation of O22, one head per concept.
- `[M]` `donewhen.py` DW2b: 7 of `Chart`'s methods, and 4 functions in `chord.py`, branch on its relabelled tags `acts_on_kept_space` and `kept_columns`.
- 23 files under `orpheus/` and `tests/` name `Chart` (`[M]` `git grep -lP '\bChart'`, derivations excluded). The opening inputs count 30 files with the documentation, and 0 of those 30 name `Quotient`.

**Source and findings answered.** The section slot and the normaliser are CF's. `OrientedLines` is GF's. The retirement is CF-1 with UF-1's precondition.

### 2.3 The coordinate system, derived: the parse edge `group_of(coord, kept)`

**What it is.** `CoordSystem` is a *name* a user or a factory writes. Mathematically it denotes a group, and the group is the value. It is parsed once, at the input boundary (the specification and the mesh factories), by `group_of(coord, kept) -> SpatialGroup`.

`kept` is a required argument because `CYLINDRICAL` names two groups. The 1-D radial cylinder keeps translations along z. The (r,z) cylinder keeps none. Elegance GF-8 cites round 2 item 5; this is the refutation of the `CoordSystem.group` property, which cannot be single-valued.

**Type.** A free function in `geometry/spatial_group.py`. The enum survives only as the parse edge's input vocabulary, as an input boundary in the sense of `coding-standards`. It is not stored on any object: `.coord` is read at 102 sites in 24 files, `[M]` claims F7.

**What it replaces.** It replaces the coordinate-system tag tests, which are counted by kind below.
- `[M]` `donewhen.py` DW2a: 46 functions branch on a member or a tag string, 13 of them in `geometry/`. The opening inputs' 47 (`panel/disc.py`) is the same 46 plus one module-scope member, the dict `GEOMETRY_ANGULAR_SYMMETRY` in `quadrature/registry.py` (`[M]` `synth/reconcile.py`, a set difference). That dict is DW8.
- DW2b: 17 functions branch on a relabelled tag, 11 in `geometry/` and 6 in `sn/`.
- `AxisCoord` (`mesh/axis.py`) is the second spelling of the same tag and retires with it.

**SN's row D.** UF section 1.1 sorts the 47 functions into rows A to D. Row D is 21 functions, SN 19 and CP 2. They choose between different method machinery (the curvilinear closures) and do not compute geometry. Elegance GF-9 shows that re-pointing them to "the same few verbs" only moves the tag. Their scope is Q7.

### 2.4 The typed face: `Face`

**What it is.** A face of the box in Σ is a codimension-1 cell of the box's cubical complex. A box face is named by (axis, outward sign).

**Type.** `Face(axis: int, sign: Literal[-1, +1])`, frozen, in `geometry/face.py`.
- `Face.name` renders `"xmin"`.
- `Face.parse(str)` is the one input boundary for strings.
- The partner of a face under a deck is not a field of the face. It is derived from Γ̄, because the face of a rotation deck's partner cannot be derived from the face alone (native-structure F4, on p4).

**The frame of `Face.axis`.** The axis indexes the coordinates of the section Σ, not columns of ℝ³. On the slab and the 1-D radial charts the two agree. On (r,z), axis 1 is z, which is ℝ³ column 2.
- Contract 2 passes the face's axis to `mean_axis_cosine(axis_index)` (`numerics/axis.py:396`, read in `quadrature/directional.py:267`), and that function indexes a direction in ℝ³ (elegance ALL-1).
- The design: the section supplies the embedding `section.direction(face.axis)`, and the trace reads the direction, never the bare index.
- `[R]` today the hazard is probably latent for SN. `SNProblem`'s cylindrical arm (`sn/problem.py:352-353`) states `Mesh1D` only by a bare `assert`, which `-O` strips. `cylindrical_streaming` (`sn/mesh/reduced_operator.py:720`) checks the coordinate system and not the dimension.
- Whether diffusion's (r,z) path reads the index is not measured (section 7).

**`FaceSpec` (contract 2) is preserved.** It carries a `Face`, and `.axis_index` and `.sign` read through it. `.key: str` stays until N12's summand keys are settled (Q8).

**What it replaces.** `[M]` `donewhen.py` DW3:
- 57 face-name string constants in production: `cp` 2, `geometry` 4, `mesh` 15, `moc` 1 and `sn` 35;
- 24 calls to the string parsers outside the face module, in 10 files;
- the face spellings `FaceLabel`, `FaceSpec.key`, `FaceSite`, `FacePairing`, `FaceIsometry.faces`, `FaceRoles` and `SiteClass` (opening inputs).

In tests there are 2 308 face literals in 191 files (claims F7). Those migrate through `Face.parse` and stay legal as test input.

**`numerics.metric.Face(Enum){METRIC, GRAM}` is a homonym.** It is renamed so that the strong name goes to its perfect match, the geometric face (`coding-standards`, naming). The new name is the specification's choice. The rename waits for N12, because `numerics/axis.py:144`, which imports it, is an N12 file, and because `DenseMetric.face` (`metric.py:623`) is a keyword field (claims F2).

**Face roles** (the role colouring) are stored once, on the domain (section 2.5). Today they are stored twice: `structured_geometry.py:177` and `mesh/structured.py:135`, plus `:464` on `Mesh2D` (elegance GF-6 and CF-4).

**N12's `_is_face(key: str)`.** N12 adds it at `numerics/trace.py:385`. It parses a direct-sum summand key through `face_normal`, which is a new string-keyed face door that no draft counted (claims F3). Its fate is Q8.

### 2.5 The region partition, the domain and the mesh

**What they are.** The fundamental domain is a box in Σ/W with two colourings: materials on the regions of one partition, and roles on its faces. The partition is a finite cover of the box by regions.
- Today two shapes exist: per-axis cuts (a product of interval partitions) and concentric shells about a posed centre.
- A mesh is a second, finer partition with axes.
- The region-to-material assignment *on the mesh* is the overlay kernel `A_ij = |C_i ∩ R_j| / |C_i|`, which `OverlapBasis` already carries.
- The mesh is *exact* iff every row of A has a single 1, meaning no cell straddles two regions.

**Types.**
- `RegionPartition` in `geometry/region_partition.py`. It is a closed sum of two arms: `AxisCuts` (one strictly increasing edge tuple per axis) and `ConcentricPartition(radii, pose: RigidMotion)`.
  - It is one type with two arms, not a union head (elegance UF-3). An exhaustive `match` lives only in `locate` and in the overlay kernel.
  - `[M]` native-structure N6: the posed `ConcentricPartition` reproduces `pwr_pin_2d().mat_map` on all 100 cells, with 32 of the 100 cells straddling. So the 2-D pin cell is this type with a pose, not a second concept.
  - The module name avoids a second `partition` stem beside `mesh/partition.py` (elegance ALL-2).
- `Domain(quotient: Quotient, box: Box, regions: RegionPartition, materials: Mapping[region, material], roles: Mapping[Face, FaceRole])` in `geometry/domain.py`. It replaces `StructuredGeometry`.
  - **Invariant:** the roles' keys are exactly the face inventory of the box in Σ/W, which comes from section 1 (no face on a wall of W).
  - Γ̄ is derived from the deck roles. Whether it is also stored is Q4.
- `StructuredMesh(domain: Domain, axes: tuple[Axis1D, ...])` in `mesh/`. Its `cell_materials` is the overlay of the axes on `domain.regions`, coloured by `domain.materials`, and `is_exact` reads A.
  - This is computable because the mesh holds the partition, which fixes elegance CF-3.
  - It replaces `Mesh1D`, `Mesh2D`, `AxisMesh` and `RadialAxisMesh`. `[M]` DW6: 4 mesh classes, and 13 `isinstance` sites on them in 7 files. Restricted to `Mesh1D` and `Mesh2D`, the same scan reads 11 sites in 6 files, the opening inputs' figure (`[M]` `synth/reconcile.py`).

**Region-to-material storage today.** `[M]` DW5: 10 classes store it under the names `mat_ids`, `mat_map`, `region_materials`, `region_mat_ids` and `_mat_ids`. The census includes `self.x: T = …` assignments, the hole claims F4 found. The rename-proof content probe finds the slab's materials on `StructuredGeometry.mat_ids`, `Mesh1D.region_materials` and `Mesh1D.mat_ids`. The method objects are not yet probed (section 7). The #569 readers are `diffusion/augmented_mesh.py:184`, `sn/problem.py:212` and `transport/mesh/material_mesh.py:182`. They read `mesh.domain.materials` through the mesh, so #569 closes non-vacuously (elegance UF-5).

**The axis tuple (claims F1).** `MaterialMesh` names the axis tuple its "PRIMARY representation (C5.1)". `MaterialMesh.from_axes(mesh=None)` is called by `sn/solver.py` and `sn/problem.py` and by 13 test files. It is the only 3-D carrier: the 3-D gate `tests/gates/sn/solve/test_d3_admission.py` builds `_d3_axes`. There are 135 constructor sites, 9 in `mesh/legacy_adapter.py` and 126 in tests. On the `mesh=None` path, `mat_map` has no geometric source. No draft placed the axis tuple. The composed design makes the tuple the `axes` field of `StructuredMesh`, so the tuple stays primary for the method, and the domain is what was missing. The choice is Q5.

### 2.6 The locator

**What it is.** It is the map from a point of the domain to the region containing it.
- On the interior of a region it is unique.
- On an interface it is a *convention*. `[M]` native-structure N5b: on the slab (0, 1, 3, 4) folded by x ↦ 4 − x, neither the inner-owns nor the outer-owns convention is equivariant under the mirror deck. Both fail at 2 of 2 interior breakpoints.
- The one-sided limit along a direction u, `locate(x + 0⁺·u)`, is equivariant when the deck also maps u. It passes 4 of 4 `[R]`, by the probe's hand locator.
- A point locator has no direction. A ray tracer (MoC, CP's chords, and MC's flights) has one.

**Type.** `RegionPartition.locate(points) -> RegionIndex` keeps today's inner-owns convention (`region_containing`, `chord.py:142`) with no argument. Its exterior codes are n (inside the inner hole) and n + 1 (outside), as `chord.py:122-132` returns today. GF's −1 and n are wrong (elegance GF-1).

`RegionPartition.locate_along(points, directions)` is the one-sided limit. It is the verb a ray tracer calls. The two verbs keep each call site to one convention with no switch. That answers elegance UF-2: `towards=` made two conventions spellable at one door.

**What it replaces.** `[M]` DW4: 5 locators outside the home, read from the function bodies:
- MC's `ConcentricPinCell.material_id_at`, `SlabPinCell.material_id_at` and `MCMesh.material_id_at` (`mc/solver.py`);
- MoC's `_identify_region` (`moc/geometry.py`, which adds `+1e-12`);
- `IndicatorBasis.evaluate` (`numerics/basis/indicator_basis.py`, outer-owns and clipped).

`[M]` claims F8: 0 of 1 604 points in the `IndicatorBasis` probe lie on an interior edge, and 4 are exterior and clamped. So the change of convention there is invisible on today's inputs, and the clamping is the behaviour that changes. MC uses delta tracking (native-structure F5), so MC's locators read a point, and they migrate to `locate`.

**`IndicatorBasis` stays in `numerics/`.** `numerics` may import `geometry` (the layer table), so `IndicatorBasis.evaluate` calls `locate` on an `AxisCuts` built from its edges.

---

## 3. Questions for the maintainer

Each question gives its options, what each means for the slab, the cylinder, the sphere, the pin cell and the SN and diffusion solvers, its sizing (never an argument), and a recommendation with its reason. Q4 reopens ruled text and says so. Q2 is posed inside the ninth exchange's ruling on `GlideDeck`. The hollow inner face is settled by ruling D5 and is not asked.

**Q1. What becomes of `Chart` and of `CoordSystem`?**
- (a) `Chart` retires into `Quotient`. `CoordSystem` survives only as the input word of one parse function `group_of(coord, kept)`, at the specification and the mesh factories. A slab, a cylinder or a sphere is then written as today in a deck or a test, and no object below the factory holds the word. The SN and diffusion problems ask their mesh's quotient for the density and the strata instead of matching on `coord`.
- (b) Keep `CoordSystem` as a stored field naming the group, as today (`.coord` on meshes and problems). This keeps 102 `.coord` reads in 24 files unchanged. Every new geometry, such as the (r,z) cylinder, then needs a new arm in every `match`.
- Sizing: (a) re-spells 102 `.coord` sites in 24 files and the 23 files under `orpheus/` and `tests/` that name `Chart` (`git grep -lP '\bChart'`, derivations excluded; 0 of them N12).
- **Recommend (a).** `CYLINDRICAL` names two different groups (1-D radial and (r,z)), so the word cannot be the value. A stored tag is a type that was never made.

**Q2. Lattices and the rotation and glide decks: one decision.** With only mirror and translation decks, the deck group is a product of independent per-axis groups (`[M]` native-structure N4). A rotation or glide deck couples two axes and needs a lattice and a point group together. So "are lattices values" and "when do rotation and glide decks arrive" are one decision. Ruled text: the ninth exchange (ruling 3) mints `GlideDeck` with the 2-D geometry.
- (a) In W6, hold the deck group as the general `SpatialGroup` on Σ (lattice, point group, shift). Mint only the mirror and translation decks now. Rotation and glide arrive with the 2-D geometry, as ruled, as new deck types that need no new group shape. On the slab, two reflecting walls make the infinite dihedral group, an honest value with content identity. The 2-D pin cell's quarter-turn symmetry becomes expressible later without changing the type.
- (b) Hold only the per-axis product now, a tuple of {1, Z₂, Z, D∞}, and generalise when the 2-D geometry arrives. This is simpler today, and the type is replaced later, which re-keys every digest a second time.
- (c) No group values: generated pairings with a refusal (UF). Round 2 item 2 measured the defect of this: two mirrors close to order 2.
- Sizing: (a) is one type plus its gate; (b) is the same now and a second carve later.
- **Recommend (a).** It is the shape the 2-D ruling will need, and it is consistent with the ninth exchange.

**Q3. Polarity as the admission rule, and the screw as a scope boundary.**
- (a) `SpatialGroup` refuses a non-polar continuous part at construction. The refusal is a `SCOPE-BOUNDARY[guard]` whose machinery is a general orbit-space engine for non-polar actions; revisit when a helical geometry (a twisted assembly) has a consumer. Every geometry in use today is polar (section 1.2), so the guard refuses nothing that exists.
- (b) Admit any closed group, and let the `Quotient` catalogue refuse what it cannot fold. The refusal then sits at a second door.
- Sizing: (a) is one predicate (X·curl X = 0 for each Killing generator) and its gate.
- **Recommend (a).** One door, at the type, with the reason in the type's own data model.

**Q4. Is the deck group stored, or only derived? This reopens round 2 ruling 1.** Round 2 ruling 1 and the ninth exchange say "derived and stored". CF conformed and flagged it (its Q6, `design_chart_first.md:221`). The tenth exchange's item 2 already accepted the digest change that storing causes, so the digest is not an argument either way. The argument is the redundancy: `deck_group` would duplicate `face_roles`. Elegance CF-6 sides with derived-only, because a stored derived value beside its source is a habitat for disagreement.
- (a) Derived and stored, as ruled: the domain computes Γ̄ from its deck roles at construction and holds it. Its digest then includes Γ̄, which is redundant with the roles.
- (b) Derived only: a cached property of the domain, absent from its fields and its digest. A slab with two mirrors reads its D∞ from the roles on demand.
- Sizing: equal.
- **Recommend (b), with the ninth exchange's text amended.** Same behaviour for every solver, and one less stored copy. If the ruling is kept as written, the stored value is tagged debt and a gate checks that it equals the derivation (CF's G11).

**Q5. What happens to the axis tuple, the production primary mesh?**
- (a) The axis tuple becomes the `axes` field of `StructuredMesh(domain, axes)`. Every `from_axes(mesh=None)` caller, and the 3-D gate, builds a `Domain` first: a box, a region partition and its materials. The 3-D SN path gains a material source it lacks today.
- (b) The axis tuple stays a free-standing mesh, and the domain is optional upstream of it. The `mesh=None` path keeps no geometric material source, and the region-to-material map stays stored on `MaterialMesh` as well.
- Sizing: (a) re-spells 135 constructor sites (9 in the legacy adapter, 126 in tests) and 2 production `from_axes` calls (`sn/problem.py`, `sn/solver.py`).
- **Recommend (a).** Under (b) the material map has two homes and the 3-D carrier has no geometry, which is the weld W6 exists to remove.

**Q6. The locator: one convention, and what happens outside the domain.**
- (a) Inner-owns with no argument for points (today's `region_containing`), plus a separate `locate_along(points, directions)` for rays, the one-sided limit. The exterior gives the named codes n (the hollow centre) and n + 1 (outside). MC's and MoC's locators and `IndicatorBasis.evaluate` call these.
- (b) One verb with a direction argument (`towards=`). Two conventions are then spellable at one call.
- (c) One fixed convention for points and rays. Rays then disagree across a mirror deck: no fixed convention is equivariant (`[M]` N5b).
- Sizing: 5 locators re-pointed; `IndicatorBasis` stops clamping 4 exterior points of 1 604 in the probe.
- **Recommend (a).** Each caller states what it is: a point or a ray.

**Q7. SN's and CP's 21 "row D" functions: in W6 or in the method waves?** These choose method machinery (curvilinear closures, quadrature admission), not geometry.
- (a) W6 removes every tag test in `geometry/`, `mesh/` and `transport/`, and the parse edge feeds SN and CP a typed quotient. The 19 SN and 2 CP functions dispatch on the quotient's type in the SN and CP waves. W6's predicate is per package.
- (b) W6 removes all 46, including SN's 20 and CP's 2.
- Sizing: (b) adds the SN curvilinear closure code to W6.
- **Recommend (a).** Those branches choose a method closure, which is the method wave's ontology. Under (a) they keep reading the parse edge's word until their wave, and W6's predicate says so per package, so nothing is hidden.

**Q8. N12's string-keyed face door (`_is_face(key: str)`, `numerics/trace.py:385`).**
- (a) N12 integrates as written. A W6 unit after N12 re-keys the face summands by `Face`, so `_is_face` becomes a type test.
- (b) Amend N12 before it integrates, so its summand keys are `Face` from the start. This holds N12 for a W6 type, and two units would be in flight on one file, which B10 forbids unless N12 owns the change.
- Sizing: (a) is one follow-up unit on `trace.py` and its gates.
- **Recommend (a).** It respects B10. The string door lives for one merge cycle, tagged `ELEGANCE-DEBT[guard]` with this unit as its retirement.

*Settled by ruling, not asked:* the hollow body's inner surface is a tag and never a deck (D5, twelfth exchange). Section 1 derives the same answer, since N(W)/W is trivial on a radial axis.

---

## 4. Done-when predicates

All of these are in `synth/donewhen.py`, one block each. Run it with `R=/Users/rodrigo/git/nuclear/ORPHEUS; cd /tmp && $R/.venv/bin/python -I $R/scratch/ontology/w6/synth/donewhen.py`.
- It exits 1 while any predicate is red.
- In a unit's worktree, set `ORPHEUS_TREE=<worktree root>`, because `scratch/` is untracked and absent there.
- `orpheus.__file__` is printed first, so a probe that imported the wrong tree is visible.

**How "red today" is known.** `[M]` 2026-12-14, `synth/donewhen.out`: 12 of 12 predicates are RED, with the exit code 1. Each predicate's positive control fired, as listed in the table.

| id | predicate | reading today | target | positive control |
|---|---|---|---|---|
| DW1 | a group value with translations exists, and `RealSpace(3).quotient(G)` returns a `Quotient` | no `geometry/spatial_group.py`; 3 of 3 linear parts raise | module present, and its gate `tests/gates/geometry/test_spatial_quotient.py` green | the three calls are made (a 0 would mean the catalogue answered) |
| DW2a | functions branching on a coordinate-system member or tag string, per package | 20 in geometry, mesh and transport; 46 in all (geometry 13, mesh 6, sn 20, cp 2, mc 3, moc 1, transport 1) | geometry, mesh and transport at 0, except the one parse edge listed in `PARSE_EDGE`; sn and cp per Q7 | `compute_areas_1d` flagged |
| DW2b | functions branching on a relabelled tag (`kept_columns`, `acts_on_kept_space` and six candidate new names, or the enum's `.value`) | 17 (geometry 11, sn 6) | 0 | `Chart.orbit_coordinate` flagged |
| DW3a | classes named `Face` | 1, the homonym in `numerics/metric.py` | exactly one, in `geometry/face.py` | the homonym is found |
| DW3b | face-name string constants outside `geometry/face.py`, docstrings excluded; f-strings and `+ "min"` concatenations counted too | 57; 0 f-strings; 0 concatenations | 0 | 57 reproduces the opening inputs' count |
| DW3c | calls to `face_normal`, `face_name`, `face_opposite` or `Face.parse` outside the face module | 24 in 10 files | 0, after Q8's unit | `numerics/trace.py` flagged |
| DW4 | locators by body (`searchsorted` or a bounded scan), minus 9 named non-locators and the home | 5 | 0 outside `RegionPartition` | `SlabPinCell.material_id_at` flagged |
| DW5 | attributes holding the slab's region materials, by content (the verdict); classes storing one by name (the census) | 3 attributes; 10 classes | 1 attribute, the domain's | `MaterialMesh` (annotated self-assignment) and `MOCMesh` caught by the census; the content probe's own control is in `panel/chart_first_g9_probe.py` |
| DW6 | mesh classes, and `isinstance` sites on them | 4 classes; 13 sites in 7 files | 1 class; 0 sites | `Mesh1D` found |
| DW7 | a second orbit-space head | `Chart` present | no `Chart` | `Chart` found |
| DW8 | `GEOMETRY_ANGULAR_SYMMETRY` name nodes in production | 1, its definition, with 0 readers | 0 | the definition is found |
| DW9 | classes storing a `coord` field; the `AxisCoord` enum | 8 classes; `AxisCoord` present | 0 classes outside `sn/`; no `AxisCoord`; `CoordSystem` stays as the parse edge's input (Q1) | `Mesh1D` found |

**The holes from claims F3 to F6, and how each is repaired.**
- **Annotated assignments (F4).** DW5 reads `ast.AnnAssign` targets on `self` as well as `ast.Assign`. The control is `MaterialMesh.mat_map`, declared as `self.mat_map: np.ndarray = …` (`material_mesh.py:242`), which is now caught.
  - DW5's name list is closed. Its rename-proof half is the content probe in the same block, which finds the slab's materials on 3 attributes of the geometry and the mesh.
  - The method objects are owed (section 7).
- **Relabelled tags (F5).** DW2b reads every branch test (an `if`, a conditional expression, a `while`, a `match` subject or a comparison) for a read of a derived tag. It catches `chart.kept_columns == 3` at `chart.py:361` and `:495`, and `acts_on_kept_space`.
  - Its name list is **closed**: a relabel under a new name escapes it. The specification adds each new derived attribute of the group (for example `orbit_dimension`) to `RELABEL` in the unit that mints it. The six candidate names are already listed.
- **The string door (F3).** DW3c counts calls to the face-string parsers, so N12's `_is_face` → `face_normal` path is caught. The control is `numerics/trace.py`.
- **Dependence on one directory (F6).** Both scripts derive the tree from `__file__` or from `ORPHEUS_TREE`, `chdir` to it, and print `orpheus.__file__`. Run from `/tmp`, they read the main checkout (`donewhen.out`, first line).
- **The P1 filter difference.** DW2a reads 46 functions where `panel/disc.py` reads 47. The difference is the one module-scope member, `GEOMETRY_ANGULAR_SYMMETRY`, which DW8 reads (`[M]` `synth/reconcile.py`).
- **A rename must not turn a predicate green.** DW5's verdict is the content probe, not the name census. 3 attributes hold the slab's materials today; the target is 1. U7 re-points the probe's two constructors (`StructuredGeometry.slab`, `Mesher`) to `Domain` and `StructuredMesh`, so the probe follows the objects, not their names.
- **A target must be reachable under the recommendations.** DW9 does not demand that `CoordSystem` disappear, since Q1(a) keeps it as the parse edge's input. It demands that no class outside `sn/` stores a `coord` field (8 store one today, 1 of them in `sn/`) and that `AxisCoord` is gone. DW2a is scoped to `geometry/`, `mesh/` and `transport/` (20 of the 46 today), with `sn/` and `cp/` per Q7.

---

## 5. Unit order, leaves first, against N12

N12 is not merged (header). Its 187-file list is `panel/_n12_files.txt`, and B10 forbids two units in flight on one file. The intersections below were read from that list on 2026-12-14, file by file.

| unit | content | files it touches | N12 files among them | starts |
|---|---|---|---|---|
| U1 | `Face` type, `name` and `parse`, added; `faces.py`'s functions keep their signatures | `geometry/face.py` (new), new gate file | none | **before N12** |
| U2 | `SpatialGroup`: polar admission, the whole-motion normaliser on the new type, content identity, `group_of(coord, kept)`; `SubgroupOfO3` unchanged | `geometry/spatial_group.py` (new), new gate file | none (`SubgroupOfO3` is named in 50 files, 31 of them N12, so it is not edited) | **before N12** |
| U3a | `Quotient` gains `section`, `orbit_volume` and exact encoding, additively; the catalogue gains `S²/Dinfh` and `S²/D_1h` | `geometry/manifold.py`, new gate file `tests/gates/geometry/test_spatial_quotient.py` | none, if `test_manifold.py` (N12's) is left alone and the constructor signature is kept (`Quotient` is named in 28 files, 18 of them N12) | **before N12** |
| U4 | `RegionPartition` (two arms, `locate`, `locate_along`); `ConcentricPartition` and `region_containing` re-homed | `geometry/region_partition.py` (new), `geometry/chord.py`, the 18 files naming `ConcentricPartition` | 0 of 18; `region_containing` 0 of 4 | **before N12** |
| U5a | MC's and MoC's locators call `locate` | `mc/solver.py`, `moc/geometry.py` and their tests (`material_id_at` 4 files, `_identify_region` 3) | 0 of 4; 0 of 3 | after U4; **before N12** |
| U5b | `IndicatorBasis.evaluate` calls `locate` and stops clamping | `numerics/basis/indicator_basis.py` and the files naming `IndicatorBasis` | 10 of 26 | **waits for N12** |
| U6 | `OrientedLines`; `DirectionDomain` and `LineDomain` fold into the `Quotient`; CP reads lines from it; `Chart` retires | `geometry/manifold.py`, `geometry/chart.py`, `cp/solver.py`, the files naming `Chart`, `DirectionDomain`, `LineDomain` | 0 of 23; 0 of 4; 0 of 2 | after U3a; **before N12**, provided no N12 file reads `Chart` through another name (the grep is `\bChart`) |
| U7a | `Domain` minted beside `StructuredGeometry`; face roles once; Γ̄ derived (Q4); the specification factories build it | `geometry/domain.py` (new), `geometry/deck.py`, `geometry/colouring.py`, new gate file | none (`admitted_decks` 0 of 7) | after U1, U2, U4; **before N12** |
| U7b | `StructuredGeometry` retires into `Domain` | the 295 files naming `StructuredGeometry` | 20 of 295 | **waits for N12** |
| U8 | `Quotient.by` retyped to `SpatialGroup`; the 7 external `.by` sites; `generating_measure.py:964` | `geometry/manifold.py`, `numerics/measure.py`, `numerics/quadrature/registry.py`, `numerics/quadrature/ordinate_pairing.py`, `numerics/generating_measure.py` | 3 (`measure.py`, `registry.py`, `ordinate_pairing.py`); `generating_measure.py` is not an N12 file | **waits for N12** |
| U9 | `StructuredMesh(domain, axes)` absorbs `Mesh1D`, `Mesh2D`, `AxisMesh`, `RadialAxisMesh` and `from_axes` (Q5); #569 readers | `mesh/structured.py`, `mesh/axis.py`, `mesh/legacy_adapter.py`, `transport/mesh/material_mesh.py`, `transport/mesh/material_xs_field.py`, `sn/problem.py`, `sn/solver.py`, `diffusion/augmented_mesh.py` | 2 (`material_mesh.py`, `sn/problem.py`) | **waits for N12** and U7b |
| U10 | `CoordSystem` reduced to the parse edge (Q1); `AxisCoord` and `GEOMETRY_ANGULAR_SYMMETRY` retire | `geometry/coord.py`, `mesh/axis.py`, `numerics/quadrature/registry.py`, and the files reading `.coord`. Claims F7 counts 24; `grep -rlE '\.coord\b' orpheus` without derivations lists 32, which includes definition sites | 6 of the 32 (`sn/angular/closure.py`, `sn/mesh/reduced_operator.py`, `sn/problem.py`, `transport/mesh/material_mesh.py`, `transport/method.py`, `transport/spatial/scheme.py`) | **waits for N12**, U8 and U9 |
| U11 | face strings re-keyed: `FaceSpec` carries `Face`; N12's `_is_face` becomes a type test (Q8); the `metric.Face` homonym renamed | `numerics/trace.py`, `numerics/axis.py`, `numerics/metric.py`, `numerics/factor.py`, the files naming `face_name` (25, 4 N12), `face_normal` (25, 11 N12), `face_opposite` (7, 1 N12) | at least 11 | **waits for N12** and U1 |

The counts in the N12 column are `git grep -lP '\b<symbol>' -- orpheus tests`, derivations excluded, intersected with `panel/_n12_files.txt` on 2026-12-14.

Units U1, U2, U3a, U4, U5a, U6 and U7a can start before N12 integrates: each mints additively or edits only files N12 does not hold. Units U5b, U7b and U8 to U11 wait for it, because each retires or re-types a symbol that N12's files name. U1, U2 and U4 are mutually file-disjoint and can run in parallel. U3a, U6 and U8 share `manifold.py` and run in sequence.

---

## 6. Refuted candidates

Each entry gives the question it was refuted for and the structural reason.

1. **"The polar reading makes the three geometry rules one predicate."** Refuted for the question "is there one test?". The fact it establishes is that there is one object (Σ, W) with two derived readings: the walls of W, and the normaliser of W. The hollow inner face is a face that admits no deck (section 1.1, `[M]` P4).
2. **Group-first's claim that G1 and G4 are disjoint from N12.** Refuted for scheduling. 7 of the 43 face-helper files and 3 of the 7 external `.by` files are N12 files, and the `metric.Face` rename touches `numerics/axis.py` (claims F2; elegance GF-4).
3. **Group-first's deck group as a 3-D group generated with G_c.** Refuted for "where Γ̄ lives". `SubgroupOfO3.Dinfh` has no axis, so a slab with one mirror cannot be held (claims F6; native-structure F3).
4. **Group-first's exterior codes −1 and n.** Refuted for the locator's contract. The tree returns n and n + 1 (`chord.py:122-132`; elegance GF-1).
5. **Chart-first's `Chart(coord, kept)` as a thin generator.** Refuted for O22. It holds nothing the group lacks, and `CYLINDRICAL` names two groups (elegance CF-1, GF-8).
6. **Chart-first's `is_exact` on a mesh that does not hold the partition.** Refuted for computability (elegance CF-3).
7. **Chart-first's integer `m` valuing `CoordSystem`.** Refuted for "the tag is gone". It converts the tag to an integer and keeps the derivation running from coordinate system to group (elegance CF-2; claims F5).
8. **Consumer-first's `towards=` argument on one locator.** Refuted for "one convention". It makes two conventions spellable at one door (elegance UF-2). The fact it establishes, that rays need the directional limit, is kept as `locate_along`.
9. **Consumer-first's union head for the region partition.** Refuted for the type shape (elegance UF-3). The pin cell is the concentric arm with a pose (`[M]` N6).
10. **Consumer-first's "no lattice" and generated pairings.** Refuted for the deck group's value. Two mirrors close to order 2 (round 2 item 2; elegance UF-4).
11. **Consumer-first's invariant `len(axes) == len(kept_axes)`.** Refuted for the slab and the cylinder, where the orbit space has 1 coordinate and kept_axes has 1 or 2 (native-structure N1b; the attack names two senses of "kept_axes").
12. **The closed form π^{d/2}/Γ(d/2+1) as the measure constant.** Refuted for "one definition". It misses `measure_constant` bitwise at d = 3, while the recursion matches (`[M]` N1a, N1c).
13. **A fixed locator convention equivariant under a mirror deck.** Refuted for every fixed convention: 2 of 2 interior breakpoints fail for each (`[M]` N5b).
14. **The linear-part-only normaliser.** Refuted for deck admission. It accepts a translation as normalising the slab's mirror (`[M]` claims F6).
15. **The screw as a polar row.** Refuted for admission (Frobenius, native-structure N2, `[R]`).
16. **Field-name-only storage predicates.** Refuted as an instrument. They miss annotated self-assignments (claims F4), and are repaired in DW5.

---

## 7. What is not known

- **The frame of `Face.axis` on an (r,z) mesh, end to end.** Whether a 2-D cylindrical mesh can reach `mean_axis_cosine` through SN is not measured: the only refusal is a bare `assert` (`sn/problem.py:353`), stripped under `-O`. Whether diffusion's (r,z) path reads the face axis as an ℝ³ index is not measured. Owed: a contract-2 probe on an (r,z) `Mesh2D` (elegance ALL-1). Who: explorer for the reader census, test-architect for the gate in U11.
- **The 2-D rows of the polar table.** The group, the section and W for (x,y) and (r,z) are `[R]`, because no 2-D `Chart` exists. They become `[M]` in U2's and U3a's gates, which construct `group_of(CYLINDRICAL, kept=(r,z))` and assert W, the walls and the density. Who: test-architect.
- **The sphere's grid check.** P3 reads 1.4e-3 on a 300³ grid. A finer grid, or a radial quadrature, would separate the integrand from the grid error. P7 already pins the density bitwise. Who: anyone, in the probe.
- **Region-to-material storage on method objects.** DW5's content probe reads the geometry and the mesh only. `CPSolver`, `MCMesh`, `MOCMesh`, `MaterialMesh` and `MaterialXSField` are counted by name, not by content. Who: test-architect, extending the probe to a built problem of each method.
- **The material source on the `mesh=None` path.** Claims F1 says `mat_map` has no geometric source there. Where its values come from in the 13 test files and 2 production callers is not traced. Q5 depends on it for sizing. Who: explorer.
- **Encoding a `Quotient` and a `RegionPartition`.** The memo's choice between `content_digest` and `encode_exact` for a mesh that holds them is not traced (elegance, unverified list). Who: explorer, before U3a.
- **The specification factory files for U7.** These are not intersected with N12's list here. Who: the U7 brief's author, against `panel/_n12_files.txt`, at dispatch.
- **N12's final file list.** 187 files today. Re-intersect at N12's integration, before U8 to U11 start. Who: the orchestrator.
- **GF's twelve-row classification.** It was checked by hand only. Who: test-architect, as a parametrised gate in U2.
