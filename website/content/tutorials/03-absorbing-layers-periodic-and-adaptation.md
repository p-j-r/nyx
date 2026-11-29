+++
title = "Absorbing Layers (PML), Periodic Cells, and Mesh Adaptation"
weight = 3
description = "Wrap open domains in outward or inward PMLs, match Floquet-periodic unit cell boundaries, and run metric or goal-oriented adaptive refinement."

[extra]
kicker = "TUTORIAL 03 · OPEN, PERIODIC & ADAPTIVE MESHES"
tabs = "Geometry · Physics"
commands = "add_pml · add_pml_conditions · add_periodic · pml_diagnostics · set_mesh"
+++

Open cavities radiating into free space, infinite grating arrays, and sharp field discontinuities each require specialised boundary and refinement setups. `nyx` keeps all three inside the same feature list and mesh pipeline so geometry changes propagate cleanly into boundary conditions.

## 1. Extruding Perfectly Matched Layers (PMLs)

Rather than padding a simulation box by hand and slicing 26 corner domains, `add_pml` generates Cartesian, Cylindrical, or Spherical absorbing regions directly around your domain (`Inward` inside an enclosing window, or `Outward` extruded beyond physical outer faces). Pairing `add_pml` with `add_pml_conditions` (**Add PML Conditions from Geometry**) automatically populates the stretch coordinate equations for the selected physics.

{{ <interactive_figure src="figures/interactive/pml_layers.html" number="FIG 04" title="Interactive Colorfigure: Absorbing Layers" meta="Colorfigures · 3D Orbit" caption="Click **Send a wave**, adjust **Grading (order)** and **Strength**, or **Pull the absorber apart** to inspect face (1D), edge (2D), and corner (3D) PML tensor pieces." height="580" /> }}

## 2. Floquet–Bloch Periodic Unit Cells

Periodic boundary conditions equate unknowns along paired opposite boundaries up to a Bloch phase shift $\exp(-j\phi)$ across the lattice translation vector, collapsing corner DOFs into a single shared equivalence class. Axis-aligned rectangular or box cells guarantee identical surface meshes on source and destination walls; verify surface node matching in `check_project` and keep non-orthogonal slanted hexagonal layouts on rectangular supercells when Ruppert edge counts diverge.

{{ <interactive_figure src="figures/interactive/periodic_cell.html" number="FIG 05" title="Interactive Colorfigure: Periodic Cell" meta="Colorfigures · 3D Orbit" caption="Toggle **Pairs**, **Phase**, and **Repeat the cell** to trace how source/destination walls, shared edges, and unit-cell corners merge into reduced free unknowns." height="580" /> }}

{% <gui_code id="t03-bc-open" title="Add Outward PML or Periodic Boundary Pair" cli="nyx run open_and_periodic.nys --workspace ."> %}
1. **Absorbing layers:** In the **Geometry** tab under **Features**, add a **pml** feature (`outward (exterior)` or `inward (window)`), pick **Auto / Cartesian / Cylindrical / Spherical**, then switch to the **Physics** tab and click **Add PML Conditions from Geometry**.
2. **Periodic unit cell:** In **Geometry** → **Features**, add a **Periodic pair** feature setting boundary selector A (`boundary(xmin)`), selector B (`boundary(xmax)`), and the 3D translation vector `[pitch, 0, 0]`.
---CODE---
# Outward Cartesian PML + auto-calibrated absorption
nyx.add_pml(
    name="pml_outer",
    mode="Outward",
    coord="Cartesian",
    layers=5,
    grading=2.0,
)
nyx.add_pml_conditions(physics="ems", auto_scale=True, profile="auto")
print(nyx.pml_diagnostics())

# Or pair opposite walls for a periodic lattice of period 500 nm along x
nyx.add_periodic(
    name="period_x",
    sel_a="boundary(xmin)",
    sel_b="boundary(xmax)",
    translation=[5e-7, 0.0, 0.0],
)
{% </gui_code> %}

## 3. Anisotropic Metric & Goal-Oriented Adaptation

Thin boundary layers and high-contrast interfaces waste triangles if refined isotropically everywhere. Enabling adaptive meshing (`adapt_scale`) and goal-oriented passes (`adapt_passes`, driven by Prager–Synge energy mismatch in `dfs`, Maxwell residual in `ems::cavity`, or Hessian metrics in `sms`) stretches triangles tangentially along interfaces while packing resolution normal to steep gradients.

{{ <interactive_figure src="figures/interactive/mesh_adaptation.html" number="FIG 06" title="Interactive Colorfigure: Mesh Adaptation" meta="Colorfigures · 3D Orbit" caption="Step through adaptation passes, toggle **Metric ellipses**, and compare against a **Uniform mesh** at identical triangle counts." height="580" /> }}

{% <gui_code id="t03-adapt" title="Enable Adaptive Metric Refinement" cli="nyx run adapt_mesh.nys --workspace ."> %}
1. In the **Geometry** tab under mesh settings, tick **adaptive mesh** and enter a **size factor** (`adapt_scale`, e.g. `0.8`, smaller is finer).
2. Click **Build mesh** to preview metric sizing, or configure outer goal-oriented **Mesh convergence** / AMR passes in the **Study** tab before clicking **Compute**.
---CODE---
nyx.set_mesh(
    adapt_scale=0.8,
    adapt_grade=0.4,
    adapt_passes=3,
    adapt_growth=1.5,
    adapt_rel_tol=1e-3,
    adapt_max_cells=500000,
)
nyx.solve_run()
{% </gui_code> %}
