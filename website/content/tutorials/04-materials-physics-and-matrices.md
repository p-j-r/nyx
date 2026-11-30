+++
title = "Materials, Physics Assignment, DOFs, and Sparse Matrices"
weight = 4
description = "Assign curated or fetched materials with wafer-frame crystal rotations, configure ems/sms/dfs physics, and see how element order shapes sparse matrices."

[extra]
kicker = "TUTORIAL 04 · MATERIALS, PHYSICS & MATRICES"
tabs = "Materials · Physics · Study"
commands = "add_physics · set_material · add_condition · set_study · check_project"
+++

Once the geometry and mesh are ready, three tabs connect the model to the solver: **Materials** (per-region permittivity, elasticity, thermal, or superconducting properties), **Physics** (the governing Partial Differential Equation (`PDE`) and boundary conditions), and **Study** (static, eigenmode, driven sweep, or transient time stepping, plus polynomial order).

## 1. Scalar vs. Vector Unknowns and System Sparsity

Scalar physics (`dfs` electrostatics/heat and `sms` displacements) place degrees of freedom (`DOFs`) on mesh vertices (`P1`) and edge midpoints (`P2`). Electromagnetic waves (`ems`) pair tangentially continuous Nédélec edge elements for transverse fields with nodal Lagrange elements for the longitudinal component so spurious unphysical modes cannot appear. Before factorising with sparse `LU` or `LDL^T`, `nyx` applies fill-reducing orderings (`AMD`, `COLAMD`) to keep memory compact.

{{ <interactive_figure src="figures/interactive/element_unknowns.html" number="FIG 07" title="Interactive Colorfigure: Where the Unknowns Live" meta="Colorfigures · 3D Orbit" caption="Switch **Physics** and **Order** (`P1` vs `P2`) to compare vertex, edge-midpoint, oriented Nédélec edge, and tetrahedral face degrees of freedom." height="580" /> }}

{{ <interactive_figure src="figures/interactive/matrix_structure.html" number="FIG 08" title="Interactive Colorfigure: Matrix Structure" meta="Colorfigures · 3D Orbit" caption="Inspect mixed edge-edge, coupling, and node-node blocks, switch fill orderings (**Order**), and click **Factorise** to preview sparse fill-in." height="580" /> }}

## 2. Step-by-Step Assignment

- **Materials (`set_material`):** Use built-in presets (`"silicon"`, `"silica"`), fetch remote records into unit-checked TOML (`fetch_material`), rotate anisotropic crystals via Bunge `Z–X–Z` angles (`{"material": "lithium_niobate", "euler_deg": [0, 90, 0]}`), or pass quick inline constants (`{"eps_r": 11.7}`).
- **Boundary conditions (`add_condition`):** Attach `pec`, `pmc`, `ground`, `voltage`, `fixed`, `port`, or `periodic` conditions to named boundaries or boolean geometry selectors (`"outer & plane(x = 0)"`).

{% <gui_code id="t04-phys" title="Assign Materials, Physics, Conditions & Check Project" cli="nyx run setup_physics.nys --workspace ."> %}
1. **Geometry:** Build the substrate (`BOX`), cladding (`clad`), and silicon core (`Si`).
2. **Physics tab:** Click **+ add physics**, pick `ems` (Electromagnetic Waves), `sms` (Solid Mechanics), or `dfs` (Electrostatics / Heat), and add conditions with **+ add condition**.
3. **Materials tab:** Assign presets under **All regions**, search remote catalogs, or enable **crystal axes rotated in the wafer** with Bunge Euler angles.
4. **Study tab:** Select the study (`modes` for 2D waveguides, `cavity` for 3D enclosures), enter `freq` or vacuum wavelength, and set **element order** (`2` recommended for waveguides).
---CODE---
nyx.project_new(dim=2, h=1.5e-7, title="SOI waveguide physics and materials setup")

nyx.add_rect(name="clad_r", min=["-1.5e-6", "-1.5e-6"], max=["1.5e-6", "1.5e-6"])
nyx.add_rect(name="box_r",  min=["-1.5e-6", "-1.5e-6"], max=["1.5e-6", "0.0"])
nyx.add_rect(name="si_r",   min=["-2.5e-7", "0.0"],     max=["2.5e-7", "3.0e-7"])
nyx.add_overlay(
    name="regions",
    regions=[
        {"name": "clad", "input": "clad_r", "kind": "Material"},
        {"name": "BOX",  "input": "box_r",  "kind": "Material"},
        {"name": "Si",   "input": "si_r",   "kind": "Material"},
    ],
)

nyx.add_physics(
    physics="ems",
    study="modes",
    order=2,
    study_params={
        "freq": 193414489032258.06,
        "n_modes": 2,
        "n_target": 2.75,
    },
)

nyx.set_material(physics="ems", region="Si",   material="silicon")
nyx.set_material(physics="ems", region="BOX",  material="silica")
nyx.set_material(physics="ems", region="clad", material="silica")

nyx.add_condition(physics="ems", kind="pec", on="outer")
print(nyx.check_project())
{% </gui_code> %}
