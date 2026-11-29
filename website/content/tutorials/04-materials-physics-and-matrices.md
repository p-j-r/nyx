+++
title = "Materials, Physics Assignment, DOFs, and Sparse Matrices"
weight = 4
description = "Assign curated or remote materials with wafer-frame crystal rotations, configure ems/sms/dfs physics, and see how element order shapes sparse matrices."

[extra]
kicker = "TUTORIAL 04 · MATERIALS, PHYSICS & MATRICES"
tabs = "Materials · Physics · Study"
commands = "add_physics · set_material · add_condition · set_study · check_project"
math = false
+++

Once domains and boundaries exist on a mesh, setting up a problem connects three tabs: **Materials** (per-region permittivity, elasticity, or thermal properties), **Physics** (governing PDE and boundary conditions), and **Study** (static, eigenmode, driven frequency sweep, or transient time stepping, plus polynomial element order).

## Scalar vs Vector Unknowns and System Sparsity

Choosing between Lagrange nodal elements (`dfs`, `sms`) and tangentially continuous Nédélec edge elements (`ems`) changes both where unknowns live on triangles/tetrahedra and how symmetric, block-coupled sparse matrices populate before `AMD` or `COLAMD` ordering reduces fill-in.

{{ <interactive_figure src="figures/interactive/element_unknowns.html" number="FIG 07" title="Interactive Colorfigure: Where the Unknowns Live" meta="Colorfigures · 3D Orbit" caption="Switch **Physics** and **Order** (`P1` vs `P2`) to compare vertex, edge-midpoint, oriented Nédélec edge, and tetrahedral face degrees of freedom." height="580" /> }}

{{ <interactive_figure src="figures/interactive/matrix_structure.html" number="FIG 08" title="Interactive Colorfigure: Matrix Structure" meta="Colorfigures · 3D Orbit" caption="Inspect mixed edge-edge, coupling, and node-node blocks, switch fill orderings (**Order**), and click **Factorise** to preview sparse fill-in." height="580" /> }}

## Step-by-Step Assignment

- **Materials (`set_material`):** Reference built-in entries (`"silicon"`, `"silica"`), open-database TOML imports (`fetch_material`), rotated crystals (`{"material": "LiNbO3", "euler_deg": [0, 90, 0]}` via Bunge Z-X-Z angles), or inline tensors (`{"eps_r": 11.7}`).
- **Boundary Conditions (`add_condition`):** Bind physical conditions such as `pec`, `pmc`, `ground`, `voltage`, `fixed`, or `port` to boundary names or boolean geometry selectors (`"outer & plane(x = 0)"`).

{% <gui_code id="t04-phys" title="Assign Materials, Physics, Conditions & Study" cli="nyx run setup_physics.nys --workspace ."> %}
1. **Physics tab:** Click **+ add physics** and select `ems` (Electromagnetic Waves), `sms` (Solid Mechanics), or `dfs` (Electrostatics / Heat). Add conditions via **+ add condition** using typed selectors or **Pick on mesh**.
2. **Materials tab:** Under **All regions**, pick a library preset, **Search catalog** for curated/remote records, or apply rotated crystals using **crystal axes rotated in the wafer** and **Bunge angles (degrees)**.
3. **Study tab:** Pick the study kind (such as `modes` for cross-sections or `cavity` for 3D enclosures), enter `freq` or **wavelength λ₀ (vacuum) [m]**, and set **element order** (`2` recommended for Nédélec waveguides).
---CODE---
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

nyx.add_condition(physics="ems", kind="pec", on="boundary(outer)")
print(nyx.check_project())
{% </gui_code> %}
