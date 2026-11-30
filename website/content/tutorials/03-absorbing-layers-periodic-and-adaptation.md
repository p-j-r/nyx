+++
title = "Absorbing Layers (PML), Periodic Cells, and Mesh Adaptation"
weight = 3
description = "Surround open models with auto-calibrated PMLs, pair Floquet–Bloch periodic boundaries, and run metric or goal-oriented adaptive mesh refinement."

[extra]
kicker = "TUTORIAL 03 · OPEN, PERIODIC & ADAPTIVE MESHES"
tabs = "Geometry · Physics"
commands = "add_pml · add_pml_conditions · add_periodic · pml_diagnostics · set_mesh"
math = true
+++

Three boundary tools solve most infinite or singular setups in computational physics: Perfectly Matched Layers (`PML`) absorb outgoing waves, periodic boundary pairs wrap infinite crystal arrays onto one unit cell, and adaptive mesh refinement (`AMR`) packs elements where fields change fastest.

## 1. Extruding Perfectly Matched Layers (PMLs)

Instead of slicing `26` box corners around a 3D cavity by hand, call `add_pml`. It generates Cartesian, Cylindrical, or Spherical absorbing domains either **outward** from your exterior faces (`mode="Outward"`) or **inward** inside an outer frame (`mode="Inward"`). Pairing `add_pml` with `add_pml_conditions` (**Add PML Conditions from Geometry**) writes the coordinate-stretch tensors for every physics in your project automatically.

{{ <interactive_figure src="figures/interactive/pml_layers.html" number="FIG 04" title="Interactive Colorfigure: Absorbing Layers" meta="Colorfigures · 3D Orbit" caption="Click **Send a wave**, adjust **Grading (order)** and **Strength**, or **Pull the absorber apart** to inspect face (1D), edge (2D), and corner (3D) PML tensor regions." height="580" /> }}

## 2. Floquet–Bloch Periodic Unit Cells

Periodic boundary pairs lock degrees of freedom (`DOFs`) on opposite boundaries together up to a Bloch phase factor $\exp(-j\phi)$ along the lattice vector. On box or rectangular supercells (`plane(x = 0)` paired with `plane(x = a)`), `nyx` matches surface triangulations automatically. Check `check_project()` before solving, and use `sweep_axis = "Z"` on patterned 3D slabs whenever holes split outer unit-cell walls.

{{ <interactive_figure src="figures/interactive/periodic_cell.html" number="FIG 05" title="Interactive Colorfigure: Periodic Cell" meta="Colorfigures · 3D Orbit" caption="Toggle **Pairs**, **Phase**, and **Repeat the cell** to trace how source/destination walls, shared edges, and corners merge into reduced free unknowns." height="580" /> }}

{% <gui_code id="t03-bc-open" title="Configure Outward PML & Periodic Boundary Pair" cli="nyx run open_and_periodic.nys --workspace ."> %}
1. **Absorbing layers:** In the **Geometry** tab under **Features**, add a **pml** feature (`Outward` or `Inward`, `Auto / Cartesian / Cylindrical / Spherical`), then switch to **Physics** and click **Add PML Conditions from Geometry**.
2. **Periodic pair:** Under **Geometry** -> **Features**, add a **Periodic pair** feature with selector A (`outer & plane(x = 0)`), selector B (`outer & plane(x = 5e-7)`), and translation vector `[5e-7, 0.0, 0.0]`.
---CODE---
# Part A: Outward Cartesian PML + auto-calibrated absorption
nyx.project_new(dim=2, h=1.5e-7, title="Open waveguide core with outward PML")
nyx.add_rect(name="clad", min=["-1e-6", "-1e-6"], max=["1e-6", "1e-6"])
nyx.add_rect(name="core", min=["-2.5e-7", "-1.5e-7"], max=["2.5e-7", "1.5e-7"])
nyx.add_overlay(
    name="regions",
    regions=[{"name": "clad", "input": "clad"}, {"name": "Si", "input": "core"}],
)
nyx.add_pml(name="pml_outer", mode="Outward", coord="Cartesian", layers=4, grading=2.0)

nyx.add_physics(
    physics="ems",
    study="modes",
    order=2,
    study_params={"freq": 193.414489e12, "n_modes": 2, "n_target": 2.6},
)
nyx.set_material(physics="ems", region="Si", material="silicon")
nyx.set_material(physics="ems", region="clad", material="silica")
nyx.add_pml_conditions(physics="ems", auto_scale=True, profile="auto")
print("pml_diagnostics:", nyx.pml_diagnostics())

# Part B: Periodic unit cell of pitch 500 nm along x
nyx.project_new(dim=2, h=1e-7, title="Periodic unit cell (pitch 500 nm)")
nyx.add_rect(name="cell", min=[0.0, -5e-7], max=[5e-7, 5e-7])
nyx.add_overlay(name="regions", regions=[{"name": "Si", "input": "cell"}])
nyx.add_periodic(
    name="period_x",
    sel_a="outer & plane(x = 0)",
    sel_b="outer & plane(x = 5e-7)",
    translation=[5e-7, 0.0, 0.0],
)
nyx.add_physics(
    physics="ems",
    study="modes",
    order=2,
    study_params={"freq": 193.414489e12, "n_modes": 2, "n_target": 3.4},
)
nyx.set_material(physics="ems", region="Si", material="silicon")
nyx.add_condition(
    physics="ems",
    kind="periodic",
    on="outer & plane(x = 0)",
    params={"dest": "outer & plane(x = 5e-7)", "phase": 0.0},
)
print("periodic_check:", nyx.check_project())
{% </gui_code> %}

## 3. Anisotropic Metric & Goal-Oriented Adaptation

Thin metal rims and steep material interfaces waste cells if you refine the whole domain uniformly. Adaptive meshing (`adapt_scale`) stretches triangles along smooth boundaries while packing fine resolution across sharp gradients. In 3D electrostatics (`dfs`), cavities (`ems::cavity`), and solid mechanics (`sms`), `adapt_passes` drives goal-oriented outer loops using Prager–Synge flux jumps, Maxwell residuals, or Hessian error indicators.

{{ <interactive_figure src="figures/interactive/mesh_adaptation.html" number="FIG 06" title="Interactive Colorfigure: Mesh Adaptation" meta="Colorfigures · 3D Orbit" caption="Step through adaptation passes, toggle **Metric ellipses**, and compare against a **Uniform mesh** at identical triangle counts." height="580" /> }}

{% <gui_code id="t03-adapt" title="Enable Adaptive Metric Refinement" cli="nyx run adapt_mesh.nys --workspace ."> %}
1. Open `examples/15_soi_wire.nyx.json` and expand mesh settings in the **Geometry** tab.
2. Tick **adaptive mesh** and enter a **size factor** (`adapt_scale`, e.g. `0.8`, smaller is finer).
3. Click **Build mesh** to preview metric sizing, or set **Mesh convergence** / AMR passes before clicking **Compute**.
---CODE---
nyx.project_open(path="examples/15_soi_wire.nyx.json")

nyx.set_mesh(
    adapt_scale=0.8,
    adapt_grade=0.4,
    adapt_passes=3,
    adapt_growth=1.5,
    adapt_rel_tol=1e-3,
    adapt_max_cells=500000,
)
nyx.solve_run()
print(nyx.result_info(physics="ems")[0]["dofs"])
{% </gui_code> %}
