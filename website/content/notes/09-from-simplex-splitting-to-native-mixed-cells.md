+++
title = "From Simplex Splitting to Native Mixed Cells — and Mesher Rough Edges"
date = 2026-11-29
description = "Why slicing structured quad, prism, and hex PMLs into triangles and tetrahedra inflated DOFs and broke symmetry, how native mixed cells fixed it, and which meshing rough edges remain."

[extra]
note_number = "09"
crates = "femcore::mesh::mixed · femcore::meshing · femcore::adapt"
reading_time = "7 min"
+++

Early contract `ADR 0004` required every PDE solver to read only simplices (`SimplexMesh`: triangles in 2D, tetrahedra in 3D). Whenever `femcore::meshing` extruded structured rectangular absorbing layers (`Quad` in 2D, `Prism` and `Hex` in 3D), `Mesh::discretise()` sliced every quad into two triangles, every prism into three tetrahedra, and every hexahedron into six chiral tetrahedra before solving.

Our clean-room mesher (`docs/ports/meshers/PROVENANCE.md`) was written from scratch in Rust without reading GPL/LGPL meshers (`Gmsh`, `TetGen`, `CGAL`, `Mmg`). Unifying `0`-based and `1`-based boundary tags solved early bookkeeping errors—but splitting structured Perfectly Matched Layers (`PML`) into simplices quietly degraded open-boundary accuracy (`ADR 0128`).

## 1. Why Splitting Structured Layers Hurt Accuracy

{{ <interactive_figure src="figures/interactive/mesh_blocks.html" number="FIG 03" title="Interactive Colorfigure: Native Mixed Blocks vs Cut Tetrahedra" meta="Colorfigures · 3D Orbit" caption="Toggle **Cut into tets** and **Cutaway** to inspect how splitting structured hexahedral/prismatic shells introduces diagonal edges that break rotational symmetry and inflate Nédélec DOFs." height="560" /> }}

Cutting tensor-product absorbing shells into simplices broke three physical properties at once:

1. **`2×–6×` cell bloat and skewed Nédélec edges:** Slicing quads, prisms, and hexes inflated 3D PML Nédélec degrees of freedom (`DOFs`) by **`29%–57%`**, slowing direct factorisations while leaning basis edges obliquely across normal decay and tangential propagation directions.
2. **Broken $C\_{4v}$ rotational symmetry:** Choosing a diagonal cut orientation inside square or cylindrical shells broke mirror symmetry, splitting degenerate optical doublets inside symmetric cavities.
3. **Tangential locking near singular coordinate stretches:** Under Rational PMLs and Infinite Elements, metric terms grow like $(1 - t)^{-2}$ toward infinity. Simplicial shape functions coupled radial stretching with transverse fields and locked tightly, reflecting outgoing waves prematurely.

`ADR 0128` replaced splitting with native `MixedDiscretisation` (`femcore::mesh::mixed`, `fem_mixed`, `edge_mixed`). `Tri + Quad` (2D) and `Tet + Prism + Hex` (3D) now reach physics assembly intact, enforced by canonical $D\_3$/$D\_4$ face matching and zero-pyramid conformity (`validate_conforming`). On 3D Nédélec cavities, native mixed shells hold discrete cohomology ($\|K G\_{1,2}\|\_\infty < 10^{-13}$) and preserve $C\_{4v}$ doublet degeneracy ($|\Delta f / f| < 10^{-13}$), while lazy projection (`MixedToSimplexProjector`) keeps HDF5/XDMF export compatible.

Concentric `geom::Op::Pml` extrusion also retired manual 26-corner airbox slicing (`ADR 0052`, `ADR 0069`) and catches invalid topologies—such as spherical PMLs cutting layered wafers ($\partial\_R \varepsilon \neq 0$)—before meshing starts (`validate_pml_ray_invariance`).

{{ <interactive_figure src="figures/interactive/pml_layers.html" number="FIG 04" title="Interactive Colorfigure: Structured Multi-Piece Absorbing Layers" meta="Colorfigures · 3D Orbit" caption="Click **Send a wave** or **Pull the absorber apart** to compare inline simplex DOF counts (`60,528`) against structured face/edge/corner PML shells (`5,112`)." height="560" /> }}

## 2. Rough Edges Still Visible in Practice

Even with native mixed elements and curved quadratic tetrahedra (`ADR 0082`, `ADR 0110`), `ROUGH_SPOTS.md` and benchmark audits highlight four meshing behaviours users should watch out for:

- **Narrow-gap fillet locking in `sheet3d`:** Tiny `200–300 nm` arc chords along superconducting fingers exhausted 2D Ruppert `max_steiner_multiplier` on `9480093a` (`S1.4 GenIDC`, `365.6%` error vs. `4.04%` with 3-layer `planar_bem` in `1.03 s`). `FR-28` (`ADR 0126`) adds medial-axis gap seeding and cross-gap splitting so `bug4` passes in CI (`v0.3` full-fleet verification queued).
- **Slanted rhombic periodic walls (`R29`):** Axis-aligned rectangular or box supercells guarantee identical opposite boundary nodes automatically. Slanted hexagonal polygon walls risk sub-nanometre Ruppert refinement mismatches between Floquet pairs—which is why [Application Note 01](/tutorials/optomechanical-crystal-safavi-naeini-2010/) converts hexagonal lattices onto orthorhombic rectangular supercells with `sweep_axis = "Z"`.

{{ <interactive_figure src="figures/interactive/periodic_cell.html" number="FIG 05" title="Interactive Colorfigure: Periodic Boundary Pairs and Edge Classes" meta="Colorfigures · 3D Orbit" caption="Periodic Floquet pairing relies on matching surface node positions across translated boundaries; axis-aligned pairs preserve identical vertex classes while slanted walls risk asymmetric Ruppert splits." height="540" /> }}

- **Curved geometry scope limits (`R32`, `R33`):** Enabling quadratic `curved = true` bends boundaries inside `ems::cavity` and conformal `sheet3d_curve` arcs (`ADR 0121`), whereas 3D `sms` and `dfs` still integrate straight geometry, and sharp creases between two curved faces or periodic pairs remain piecewise linear.
- **Unscaled local `add_size` zones in convergence checks (`R11b`):** Uniform mesh refinement scales global `h`, yet older setups left explicit `add_size` patches constant (`ADR 0061`). On MEMS anchor-loss corners dominated by stress singularities, bulk-only refinement converges slowly (`~4%` $Q$ shift) unless `scale_sizes = true` (`ADR 0112`, now the default) scales local size rules proportionally.

Surfacing diagnostics like `min_pml_scaled_jacobian`, Ruppert Steiner exhaustion errors, and `layer_frac` filtering ensures geometry limits appear clearly before results are trusted.
