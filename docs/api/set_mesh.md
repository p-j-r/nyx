# `set_mesh`

**Set the mesh settings** · access `edit`: changes the project

Give only what changes. `adapt_scale`, `adapt_grade`, `adapt_max_cells`, `gap_cells`, `max_cells`, `dz_min`, `max_z_slabs`, `z_growth_ratio`, `max_steiner_multiplier`, `singular_edges`, `quarter_point_xi`, `pml_mode`, `structured_pml`, `geom_order`, `boundary_layers`, `first_layer`, `growth_ratio`, `sweep`, or `sweep_axis` set to null return to their defaults. `sweep` extrudes a 2D cross-section or a 3D geometry model along `sweep_axis` (default "Y") through layered intervals with optional `fill` or per-layer `regions` remap and creates end-cap boundary names (`ymin`/`ymax`, `xmin`/`xmax`, or `zmin`/`zmax` listed by `geometry_names`). With `physics_sizing: true`, default points per wavelength scale with physics order as `ppw = 12 / p` (12 at p=1, 6 at p=2, 4 at p=3, 3 at p=4, 2 at p=6, 1.5 at p=8). With `curved: true`, quadratic isoparametric geometry is applied for order `<= 2`, and high-order curving (`geom_order` in `3..=8`, auto-matched to the highest active physics order `>= 3` when `geom_order` is null) enforces at least 1 curved cell per 45 degrees of arc across 2D curved edges, 3D curved faces/edges, and native `Prism`/`Hex` swept extrusions. With `physics` the settings that physics is meshed with on its own are edited instead (per-physics meshing), and `active_domains` keeps only some regions of a mesh.

## Arguments

| Argument | Type | Required | Default | What it is |
|---|---|---|---|---|
| `active_domains` | list of text or null | no |  | mesh only these regions (names or name* patterns); the other cells are dropped and the region names are kept, so fields still pair by region name across meshes; null meshes every region |
| `adapt_goal` | text or null: `auto`, `q_factor`, `eigenfrequency`, `s21`, `compliance`, `energy`, `null` | no |  | goal functional for Dual-Weighted Residual (DWR) AMR including PML domains: null keeps standard residual/Hessian AMR (except axisymmetric_eigenfrequency PML); "auto", "q_factor", "eigenfrequency", "s21", "compliance", or "energy" activates goal-oriented DWR AMR |
| `adapt_grade` | number or null | no |  | adaptive / AMR metric gradation slope (> 0); null uses 0.4 |
| `adapt_growth` | number or null | no |  | target mesh cell growth multiplier per ems::cavity / sms AMR pass (> 1.0); null uses 1.5 |
| `adapt_max_cells` | integer or null | no |  | adaptive / AMR maximum cell count (>= 1); null uses 2000000 |
| `adapt_passes` | integer or null | no |  | number of outer goal-oriented AMR passes for ems::cavity (Maxwell residual) and sms (Hessian estimator); null or 1 disables AMR |
| `adapt_rel_tol` | number or null | no |  | relative quantity-of-interest tolerance between consecutive ems::cavity / sms AMR passes; null uses 1e-3 |
| `adapt_scale` | number or null | no |  | adaptive meshing: the factor on the sizes the model asks for (smaller is finer); null is the simple mesher |
| `allow_inactive_holes` | true or false or null | no |  | allow topological holes when active_domains excludes interior/prefix-matched regions (default false) |
| `allow_inactive_materials` | true or false or null | no |  | allow material assignments on regions excluded by active_domains (default false) |
| `boundary_layers` | integer or null | no |  | 3D boundary-layer inflation: global number of prism layers (>= 1) applied to exterior boundaries; null disables global BL unless per-boundary Size rules set it |
| `corner_grading` | true or false | no |  | 3D sheet stack: radical Morrison-Lewis corner grading toward sharp 2D sheet corners, default false |
| `curved` | true or false | no |  | curved (quadratic or high-order isoparametric) geometry for 2D curved arcs, 2D-to-3D swept cross-sections, 3D curved surfaces (ems::cavity, dfs, sheet3d), and fitted sheet arc rims, default false |
| `dz_min` | number or null | no |  | 3D sheet stack: floor on initial vertical z-slab thickness near sheet planes in metres; null disables the floor |
| `edge_grading` | true or false | no |  | 2D-to-3D swept meshes: geometric interface slab grading (conformal graded Quad/Hex on axis-aligned rectilinear multi-region cross-sections, corner-graded Tri/Prism fallback otherwise) paired with material+halo variable-order hp refinement for order >= 3 ems::cavity solves, default false |
| `exclude_domains` | list of text or null | no |  | regions explicitly excluded from active_domains without triggering unintentional_inactive_hole; null clears |
| `first_layer` | number or null | no |  | 3D boundary-layer inflation: global first prism layer thickness in metres (> 0); null defaults to h / 20 when boundary_layers is set |
| `gap_cells` | number or null | no |  | 3D sheet stack: target minimum number of 2D triangles across narrow coplanar gaps between conductor sheets (positive number, e.g. 2.5); null disables automatic gap clamping |
| `geom_order` | integer or null | no |  | high-order geometric polynomial order (1..=8) when curved is true; null auto-matches the highest active physics order >= 3 (otherwise keeps legacy order <= 2 curving) |
| `growth_ratio` | number or null | no |  | 3D boundary-layer inflation: global layer thickness growth ratio (>= 1.0); null defaults to 1.2 |
| `h` | number | no |  | global element size in metres |
| `max_cells` | integer or null | no |  | maximum number of mesh cells allowed before aborting meshing (overrides the default 2,000,000 cap on adaptive meshing and enforces pre-allocation guard on 3D sheet stacks); null restores default |
| `max_dev` | number or null | no |  | largest chord deviation from a curved edge or face, metres; null: h / 50 for the adaptive mesher and no limit for the simple 3D mesher |
| `max_steiner_multiplier` | integer or null | no |  | 2D Ruppert refinement: cap on additional Steiner vertices as a multiple of initial PSLG vertices; null uses default max(20 * n_init, 100000) |
| `max_z_slabs` | integer or null | no |  | 3D sheet stack: maximum total number of horizontal z-slabs across active stack layers (must be >= active stack layers); null disables the cap |
| `own` | true or false | no |  | with physics: false drops the physics' own mesh settings so it uses the project mesh again |
| `physics` | text | no |  | edit the settings this physics is meshed with on its own (per-physics meshing; it starts from the project mesh settings); fields of physics on different meshes are transferred by region name |
| `physics_sizing` | true or false | no |  | size the elements from the waves of the physics (points per wavelength: default 12 / p) |
| `pml_mode` | text or null: `auto`, `structured`, `inline`, `null` | no |  | how absorbing layers are meshed: "auto" (default, structured native Quad/Prism/Hex layers when PML regions exist), "structured", or "inline" (legacy unstructured simplices) |
| `points_per_wavelength` | number or null | no |  | points per shortest wavelength when physics_sizing is on; null: 12 / p (12 for p=1, 6 for p=2, 4 for p=3, 3 for p=4, 2 for p=6, 1.5 for p=8) |
| `quarter_point_xi` | number or null | no |  | 3D sheet stack: Barsoum quarter-point mid-edge parameter xi_QP in [0.25, 0.50]; null uses 0.25 |
| `retain_amr_data` | true or false | no |  | retain transient cellwise ElectroAmrData / CellErrorIndicator data on SolveResult instead of stripping them after solve, default false |
| `singular_edges` | text or null: `none`, `quarter_point`, `null` | no |  | 3D sheet stack: edge singularity enrichment on zero-thickness conductor rims ("none" or "quarter_point"); null uses study defaults |
| `strict_mesh` | true or false | no |  | fail meshing if 2D Ruppert refinement terminates early before completion or drops unhealed collinear sliver triangles, default true |
| `structured_pml` | true or false or null | no |  | legacy boolean alias for pml_mode (true -> "structured", false -> "inline") |
| `sweep` | list of object or null | no |  | layers to sweep a 2D cross-section or 3D geometry model along sweep_axis (default Y) |
| `sweep[].domain_offset` | integer | no |  | added to the domain numbers of the layer's cells |
| `sweep[].fill` | text | no |  | region name: every cell of the layer belongs to it |
| `sweep[].n` | integer | yes |  | cells across the thickness |
| `sweep[].regions` | object | no |  | optional per-layer region remap { source_region: target_region } in this layer |
| `sweep[].thickness` | number | yes |  | thickness of the layer along sweep_axis, metres |
| `sweep_axis` | text or null: `X`, `Y`, `Z`, `x`, `y`, `z`, `null` | no |  | axis along which `sweep` extrudes a 2D cross-section or 3D model ("X", "Y", or "Z"); null defaults to "Y" |
| `target_tol` | number or null | no |  | target relative discretization tolerance used to certify error bounds (e.g. Prager-Synge flux_bounds) before a convergence check; null uses default 1e-2 |
| `z_coarsen` | true or false | no |  | 3D sheet stack: progressively coarsen the 2D sheet triangulation away from the conductor plane along z via conforming pure-tetrahedral transition slabs, default false |
| `z_growth_ratio` | number or null | no |  | 3D sheet stack: geometric growth ratio (> 1.0) for vertical z-slab thickness away from sheet planes; null uses default 1.35 |

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"set_mesh","args":{}}
```
