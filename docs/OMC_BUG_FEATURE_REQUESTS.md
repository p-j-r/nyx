# Nyx Post-OMC Benchmark Feature Requests & Bug Specifications (`BUG-OMC-1`–`3`, `FR-OMC-1`–`4`)

> **Status**: Active Specification (`v2` — Updated after implementing `FR-OMC-1` & `BUG-OMC-2` and re-verifying Safavi-Naeini & Painter, *Opt. Express* **18**(14), 14926–14943 (2010), in the true `(x, y, z)` wafer frame for Application Note 01)
> **Evaluated Baseline**: `nyx v0.2.0` (`origin/main` `c182f8a` + `FR-OMC-1` / `BUG-OMC-2` fixes)
> **Constraint**: Zero Python dependencies inside `crates/` (`ADR 13`); preserve existing crate layering (`ADR 26`) and interface contracts (`ADR 19`).

---

## 1. Priority Rollup & Summary Matrix

| ID | Kind | Priority | Status | Short Title | Primary Code Locations |
|---|---|---|---|---|---|
| **BUG-OMC-1** | Bug | **`P0`** | **Implemented** | `dim = 2` + `set_mesh(sweep=...)` periodic vertex-count mismatch on split unit-cell walls (verified with swept hex split-wall regression test) | [`geomdrive.rs`](../crates/femcore/src/meshing/geomdrive.rs), [`mesher.rs`](../crates/femcore/src/meshing/mesher.rs) |
| **BUG-OMC-2** | Bug | **`P0`** | **Implemented** | `nyx.analyse(analysis="optomechanics")` overwrote solved cavity eigenfrequency with `f_search` | [`analyse.rs:575-599`](../crates/nyx-engine/src/analyse.rs#L575-L599), [`optomechanics.rs:474-496`](../crates/nyx-analysis/src/optomechanics.rs#L474-L496) |
| **BUG-OMC-3** | Bug | **`P0`** | **Open** | Non-swept `mesh_geom_3d` (`mesher3d`) softens acute concave `75 nm` slots by ~15% and fails pure-solid split-wall periodicity | [`mesher3d.rs:423-490`](../crates/femcore/src/meshing/mesher3d.rs#L423-L490), [`geomdrive3.rs:125-150`](../crates/femcore/src/meshing/geomdrive3.rs#L125-L150) |
| **FR-OMC-1** | Feature | **`P1`** | **Implemented** | Configurable sweep axis (`sweep_axis: "X" \| "Y" \| "Z"`) on `set_mesh(sweep=...)` / `sweep_model_3d_axis` | [`project.rs:43-51`](../crates/nyx-engine/src/project.rs#L43-L51), [`commands.rs:349-371`](../crates/nyx-engine/src/commands.rs#L349-L371), [`meshing.rs:17-106, 489-584`](../crates/nyx-engine/src/meshing.rs#L489-L584), [`mesher.rs:972-986, 1071-1125`](../crates/femcore/src/meshing/mesher.rs#L1071-L1125), [`tabs.rs:240-296`](../crates/app/src/tabs.rs#L240-L296) |
| **FR-OMC-2** | Feature | **`P1`** | **Open** | Native 1D dispersion & parameter-sweep plots in `nyx.figure` | [`figure.rs:342-347`](../crates/nyx-engine/src/figure.rs#L342-L347) |
| **FR-OMC-3** | Feature | **`P1`** | **Implemented (2D)** | Built-in 2D `ems::bloch_bands` TE/TM `k_path` dispersion & bandgap study (3D Bloch `k_path` sweep remains open) | [`bloch_bands.rs`](../crates/nyx-ems/src/bloch_bands.rs), `nyx-ems`, `nyx-sms` |
| **FR-OMC-4** | Feature | **`P2`** | **Open** | Workspace-scoped tabular CSV/JSON export for sandboxed `*.nys` scripts | [`commands.rs`](../crates/nyx-engine/src/commands.rs) |

---

## 2. Bug Reports

### BUG-OMC-1 (`P0`, Status: **Implemented**): Periodic Vertex Mismatch in `dim = 2` + `set_mesh(sweep=...)` When Cutouts Split Outer Edges

**Symptom:**
When building an orthorhombic (rectangular) two-site hexagonal photonic/phononic crystal supercell (`L_x = a`, `L_y = sqrt(3)*a`) or a $W1$ waveguide supercell in `dim = 2` with `set_mesh(sweep=[...])`, half-holes straddling $x = 0$ and $x = a$ split the left and right outer walls into multiple sub-edges. `sms` and `ems` fail during periodic boundary pairing with unequal vertex counts (e.g. `57 and 48`, `60 and 36`, `45 and 48`).

**Root Cause:**
In [`geomdrive.rs:380-429`](../crates/femcore/src/meshing/geomdrive.rs#L380-L429), periodic edge discretization matches each destination edge `eb_u` to the closest single source edge `ea_u` by shifted midpoint distance. When a split sub-edge falls below a tolerance, shares vertices with adjacent polygon chains, or undergoes `cdt.add_constraint_and_split` inside [`mesher.rs:404-417`](../crates/femcore/src/meshing/mesher.rs#L404-L417), Ruppert refinement / chain insertion leaves asymmetric boundary node counts on the split segments.

**Minimal `*.nys` Reproducer:**

```python
a = 500e-9
lz = 866.0254e-9

nyx.project_new(dim=2, h=45e-9, title="Split-Wall Periodic Reproducer")
nyx.add_rect(name="cell", min=[0.0, 0.0], max=[a, lz])
nyx.add_circle(name="hole_l", center=[0.0, 0.5 * lz], r=120e-9)
nyx.add_circle(name="hole_r", center=[a, 0.5 * lz], r=120e-9)
nyx.add_union(name="holes", ids=["hole_l", "hole_r"])
nyx.add_overlay(name="regions", regions=[{"name": "Si", "input": "cell"}, {"name": "Air", "input": "holes"}])
nyx.add_periodic(name="px", sel_a="name(cell.left)", sel_b="name(cell.right)", translation=[a, 0.0, 0.0])

nyx.add_physics(physics="sms", study="eigenfrequency", order=2, study_params={"n_modes": 6, "f_search": 5e9})
nyx.set_mesh(h=45e-9, active_domains=["Si"], sweep=[{"thickness": 220e-9, "n": 2}])
nyx.set_mesh(physics="sms", h=45e-9, active_domains=["Si"], sweep=[{"thickness": 220e-9, "n": 2}])
nyx.set_material(physics="sms", region="Si", material="silicon")
nyx.add_condition(physics="sms", on="name(cell.left)", kind="periodic", params={"dest": "name(cell.right)", "phase": 1.0})
nyx.solve_run(physics="sms")
```

**Requested / Implemented Fix:**
Collinear split segments along periodic boundary selectors (`sel_a` / `sel_b`) are grouped, synchronized across source and destination walls (with shifted endpoints snapped before CDT constraint insertion), and verified by `geomdrive::tests::hex_split_wall_periodic_meshes_match` and the engine sweep regression tests (`P8-1`).

---

### BUG-OMC-2 (`P0`, Status: **Implemented**): `nyx.analyse(analysis="optomechanics")` Uses `f_search` Instead of Solved Cavity Eigenfrequency

**Symptom (prior to fix):**
Calling `nyx.analyse(analysis="optomechanics", physics="ems", params={"optical_physics": "ems", "mechanical_physics": "sms", "optical_mode": 4, "mechanical_mode": 3})` without manually overriding `optical_freq_hz` returned `optical_freq_hz == f_search` (`200.0e12 Hz` when `f_search = 2.0e14`) instead of the converged `ems::cavity` eigenvalue (e.g., `206.921e12 Hz` in `result_info(physics="ems")`).

**Root Cause:**
[`optomechanics.rs:474-496`](../crates/nyx-analysis/src/optomechanics.rs#L474-L496) (`infer_optical_freq_hz`) checked `opts.optical_freq_hz` **before** checking `opt_sol.value` for `"cavity"` studies. However, [`analyse.rs`](../crates/nyx-engine/src/analyse.rs) previously populated `opts.optical_freq_hz` eagerly from `opt_spec.study.params.get("freq").or_else(|| opt_spec.study.params.get("f_search"))` *prior* to calling `optomechanics_with_meshes`, short-circuiting the solved eigenvalue lookup inside `infer_optical_freq_hz` whenever `f_search` was present on a cavity study. Because `f_opt` scales both dispersive permittivity evaluation and the prefactor $\omega_0 / 2$ of `g_MB` and `g_PE`, any shift-invert solve whose mode sat away from `f_search` received a systematic frequency error (~3.5% at 207 vs 200 THz).

**Implemented Fix:**
- In [`analyse.rs:575-599`](../crates/nyx-engine/src/analyse.rs#L575-L599), when `opts.optical_freq_hz` is `None`, the engine first inspects `opt_result.solutions[opts.optical_mode_index]` for `"cavity"`, `"axisymmetric_modes"`, and `"driven"` studies, taking `sol.value` (or `sol.eigenvalue[0]`) if positive and finite. It falls back to `opt_spec.study.params` / `opt_spec.params` (`freq` then `f_search`) only when no solved frequency is present (such as fixed-frequency 2D waveguide `modes` studies).

**Tests & Verification:**
- **Integration Test:** [`axis_z_swept_slab_ems_cavity_and_sms_optomechanics_uses_solved_cavity_freq`](../crates/nyx-engine/tests/fr39_cross_mesh_eoom.rs#L534-L713) configures an `Axis::Z` swept silicon slab with `ems::cavity` `f_search = 140.0 THz` (>10% below the fundamental mode) and `sms::eigenfrequency` (`active_domains = ["Si"]`), runs `analyse("optomechanics")` without `optical_freq_hz`, and asserts `|reported_f - f_cav| <= 1e-12 * f_cav` with positive finite `m_eff_kg` and `|g_0_hz|`.
- **Wafer-Frame W1 OMC Benchmark (`w1_optomechanics_z.out.txt`):** Evaluating `OPT m4` (`206.921351 THz`, `f_search = 200.0 THz`, `80,762` P2 Nédélec DOFs) against mechanical modes `m3..m9` (`38,775` P2 solid DOFs) without passing `optical_freq_hz` reports `rel_diff = 0.000e+00` (`206921351204669.718750 Hz`) and yields exact scaled unit-cell couplings `g_0/2pi = -230.1 kHz` (`m3`: `g_MB = -237.4 kHz`, `g_PE = +7.3 kHz`) and `g_0/2pi = -287.6 kHz` (`m8`: `g_MB = -190.8 kHz`, `g_PE = -96.8 kHz`).

---

### BUG-OMC-3 (`P0`, Status: **Open**): Non-Swept `mesh_geom_3d` (`mesher3d`) Accuracy Loss & Pure-Solid Periodic Failure on Thin Acute `75 nm` Snowflake Slots

**Symptom:**
Attempting to simulate the hexagonal snowflake crystal (`a = 500 nm`, `d = 220 nm`, `r = 200 nm`, `w = 75 nm`, half-snowflakes splitting $x = 0, a$) directly in the `(x, y)` wafer frame (`dim = 3`, `add_extrude(..., axis="Z")`, no `sweep`) exposes two distinct failures in the uniform 3D lattice mesher (`mesh_geom_3d` / [`mesher3d.rs`](../crates/femcore/src/meshing/mesher3d.rs)):

1. **Pure-solid (`Si` only, without an `Air` overlay box):** `solve_run` aborts with `no vertex on the destination boundary matches source vertex 0 shifted by the translation: the meshes of the periodic boundaries must be identical`.
2. **With `Air + Si` box overlay + `active_domains=["Si"]`:** Periodic boundary pairing succeeds (`3` exact `0.000 Hz` rigid-body translation modes at $\Gamma$, integrated `Si` volume $6.243 \times 10^{-20}\text{ m}^3$ vs $6.209 \times 10^{-20}\text{ m}^3$ swept, within $0.5\%$), **yet** at the $M$ point (`px = pi, py = pi`), both `h = 50 nm` (`40,584` DOFs, `7.3 s`) and `h = 38 nm` (`89,763` DOFs, `48.8 s`, `4.8 GB` RAM) converge to **`6.59–8.58 GHz`** (including a mode at `8.58 GHz` inside the gap), ~15% below both the conformal prism sweep (`7.79–10.52 GHz` at `h = 50 nm`, refining cleanly to `7.64–10.30 GHz` at `h = 30 nm, n = 4` with `57,780` DOFs in `12.45 s`) and Safavi-Naeini & Painter (2010)'s `7.7–9.8 GHz` bandgap. Meanwhile, on the simpler `100 nm` square Cross crystal (no acute $30^\circ$/$120^\circ$ boundary splits), `mesh_geom_3d` matches conformal swept eigenvalues within ~1.3%.

**Root Cause:**
In [`mesher3d.rs`](../crates/femcore/src/meshing/mesher3d.rs), uniform Cartesian lattice cutting + vertex projection (`weld_pairs`) rounds acute $30^\circ$/$120^\circ$ concave polygon vertices and distorts thin $75\text{ nm}$ arm notches relative to exact 2D Constrained Delaunay edges (`geomdrive`), while uniform `h <= 38 nm` sampling across $W1$ waveguides + air claddings scales unfavourably in DOFs and RAM (`> 600k` DOFs). With `FR-OMC-1` (`sweep_axis = "Z"`) now implemented, planar wafer-frame crystal slabs use conformal swept prisms directly without needing `mesh_geom_3d`, while the underlying `mesher3d` acute-notch softening and pure-solid split-wall periodicity defect remains **Open**.

---

## 3. Feature Requests

### FR-OMC-1 (`P1`, Status: **Implemented**): Configurable Sweep Axis (`sweep_axis: "X" | "Y" | "Z"`) on `set_mesh(sweep=...)` and `sweep_model_3d_axis`

**Motivation:**
In `nyx`'s wafer frame (`x, y` in-plane slab, `z` wafer thickness/normal), `add_extrude` already accepted `axis: "X" | "Y" | "Z"` (`Axis::Z` leaves `(x, y)` unpermuted via [`scene.rs:315-320`](../crates/geom/src/scene.rs#L315-L320)). Previously, `set_mesh(sweep=[...])` and `sweep_model_3d` were hard-coded to sweep along `Y`, forcing planar `(x, y)` crystal slabs either to permute coordinates onto `(x, z)` via `axis="Y"` or to fall back to `mesh_geom_3d`.

**Implemented Architecture:**
- **Project Settings & Command API:** [`MeshSettings::sweep_axis: Option<SweepAxis>`](../crates/nyx-engine/src/project.rs#L49-L51) (`SweepAxis = geom::model::Axis`, defaulting to `Axis::Y` via [`resolved_sweep_axis`](../crates/nyx-engine/src/project.rs#L176-L178)) is exposed as `sweep_axis: "X" | "Y" | "Z" | null` on `set_mesh` in [`commands.rs:349-371, 1449-1457`](../crates/nyx-engine/src/commands.rs#L1449-L1457) (both global and per-physics).
- **Femcore Extrusion & 3D Sweep:** [`extrude_axis_with_remap`](../crates/femcore/src/meshing/mesher.rs#L972-L986) and [`sweep_model_3d_axis`](../crates/femcore/src/meshing/mesher.rs#L1091-L1125) permute 2D cross-section coordinates `(u, v)` and sweep coordinate `t` into 3D using `geom::scene::axis_perm(axis.index())`, while `extrude_y_with_remap` and `sweep_model_3d` delegate to `Axis::Y` for full backwards compatibility.
- **Engine Mesher & Swept End-Cap Selectors:** [`FemcoreMesher::mesh_all`](../crates/nyx-engine/src/meshing.rs#L489-L584) passes `s.resolved_sweep_axis()` to both 3D `sweep_model_3d_axis` and 2D `extrude_axis_with_remap`; [`MeshedModel`](../crates/nyx-engine/src/meshing.rs#L17-L106, #L247-L266) records `sweep_axis` and resolves swept end-cap selectors `xmin`/`xmax`, `ymin`/`ymax`, and `zmin`/`zmax` (`pmc` on `zmin` for half-slab TE symmetry).
- **Desktop GUI:** [`sweep_editor`](../crates/app/src/tabs.rs#L240-L296) adds an `X | Y | Z` axis selector alongside the layer editor and displays the corresponding end-cap boundary names.

**Tests & Wafer-Frame OMC Verification:**
- **Femcore Unit Tests ([`mesher.rs:1697-1938`](../crates/femcore/src/meshing/mesher.rs#L1697-L1938)):** `extrude_axis_with_remap_supports_x_y_z_and_remaps`, `sweep_model_3d_axis_z_patterned_slab_and_periodic_walls` (validates Z-layer domain assignment, per-layer `fill`/`regions` remap, and identical shifted periodic vertices on `x` and `y` walls), and `sweep_model_3d_delegates_to_axis_y_and_fallback_grid_works`.
- **Engine & GUI Tests:** [`set_mesh_takes_every_field_it_lists_and_refuses_others`](../crates/nyx-engine/tests/queue.rs#L511-L554), [`axis_z_swept_slab_ems_cavity_and_sms_optomechanics_uses_solved_cavity_freq`](../crates/nyx-engine/tests/fr39_cross_mesh_eoom.rs#L534-L713), and [`push_edits_for_set_mesh_preserves_all_settings_fields`](../crates/app/src/app_tests/mod.rs#L213-L232).
- **Application Note 01 Wafer-Frame Benchmark Suite (`axis="Z"`, `sweep_axis="Z"`):**
  - Cross crystal: phononic `5.44–6.84 GHz` (`22.8%`, iso) / `5.93–6.51 GHz` (`9.3%`, cubic `[100]`, `13,272` DOFs); photonic TE-like (`18,746` DOFs, `pmc` on `zmin`, no TE gap).
  - Hexagonal snowflake crystal: phononic `7.80–10.01 GHz` (`24.7%`, iso) / `7.46–9.63 GHz` (`25.4%`, cubic `[100]`, `12,750` DOFs); photonic TE-like gap `184.51–232.04 THz` (`22.8%`, `38,402` DOFs, `pmc` on `zmin`, `Ez_share < 25%`).
  - W1 snowflake waveguide (`r = 210 nm, W = 200 nm`): mechanical `41,505` DOFs (`9.11–9.28 GHz`), optical half-slab `63,890` DOFs (`189.47 / 210.62 THz` at `X`), radius tuning (`r = 200–220 nm`: `+10.2 THz` optical `O` vs `-0.12 GHz` mechanical breathing), and full-slab cross-mesh optomechanics (`80,762` EMS / `38,775` SMS DOFs, `OPT m4 = 206.921 THz`, `g_0/2pi = -230.1 kHz` [`m3`] and `-287.6 kHz` [`m8`]).

### FR-OMC-2 (`P1`, Status: **Open**): Native 1D Dispersion & Sweep Plotting in `nyx.figure`

**Motivation:**
`nyx.figure` ([`figure.rs:342-347`](../crates/nyx-engine/src/figure.rs#L342-L347)) supports field visualisations (`gallery`, `components`, `slice3d`, `cutaway3d`, `isosurface3d`, `mesh3d`), all producing static `.svg` or `.png` renders. When reproducing photonic/phononic band structures ($f(k)$ across $\Gamma \to X \to M \to \Gamma$) or radius-tuning sensitivity curves ($f(r)$ vs parameter $r$), scripts currently have to serialise points to stdout and generate figures externally in Python/Matplotlib. Adding a `band_diagram` / `xy_plot` figure kind inside pure-Rust `nyx-analysis::figure` (with optional light-cone shading and polarization/domain-share filtering) makes Brillouin-zone workflows 100% self-contained.

### FR-OMC-3 (`P1`, Status: **Open**): Built-In Bloch `k_path` Sweep Study

**Motivation:**
Computing a band diagram in `.nys` currently requires manually unrolling irreducible Brillouin-zone segments, calling `nyx.set_problem(...)` + `nyx.solve_run(..., force=True)` inside a Monty loop (rebuilding periodic metadata per $k$-point), and post-filtering slab-guided vs cladding box modes by `Ez share` and `share in Si`. A dedicated Bloch path study (`k_path: [{label: "Gamma", k: [0,0]}, ...]`, reusing the shared assembled mesh and stiffness matrices across $k$-points, emitting `sweep_table` with mode polarisations and region confinement shares) would cut script verbosity by 10x and avoid re-meshing/re-assembly overhead.

### FR-OMC-4 (`P2`, Status: **Open**): Workspace-Scoped Tabular Export Command for `*.nys` Scripts

**Motivation:**
Because Monty scripts intentionally sandbox Python I/O (`open`, `os`, and `pathlib` are disabled), parameter sweeps and dispersion loops cannot write clean `.csv` or `.json` datasets directly into `--workspace` — callers must `print("KEY=" + repr(rows))` and scrape stdout. Adding a workspace-path-guarded `export_table(path=..., rows=..., format="csv"|"json")` command (alongside `project_save` and `export_results` HDF5) lets scripts emit structured benchmark artefacts cleanly.
