+++
title = "Meshing Plates, Blocks, and Native Mixed Elements"
weight = 2
description = "Configure element size, wavelength-based physics sizing, local refinement patches, curved quadratic elements, and native mixed-cell meshing."

[extra]
kicker = "TUTORIAL 02 · MESHING PLATES & BLOCKS"
tabs = "Geometry"
commands = "add_size · set_mesh · mesh_build"
math = false
+++

Before any finite-element matrix is assembled, the resolved geometry must be discretised into non-overlapping cells. In 2D plates `nyx` combines unstructured triangles (`Tri`) with structured quadrilateral absorbing layers (`Quad`); in 3D blocks it combines tetrahedra (`Tet`) with native prisms (`Prism`) and hexahedra (`Hex`) rather than splitting structured layers into skewed simplices.

{{ <interactive_figure src="figures/interactive/mesh_plates.html" number="FIG 02" title="Interactive Colorfigure: Mesh Plates (2D)" meta="Colorfigures · 3D Orbit" caption="Inspect 2D triangulated plates and compare native structured quads against cut triangles via **Cut quads** and **Find worst cell**." height="580" /> }}

{{ <interactive_figure src="figures/interactive/mesh_blocks.html" number="FIG 03" title="Interactive Colorfigure: Mesh Blocks (3D)" meta="Colorfigures · 3D Orbit" caption="Switch **Lift a block**, **Cut into tets**, and **Cutaway** to see why native prisms and hexahedra avoid chiral tetrahedral bias and preserve symmetry." height="580" /> }}

## Sizing Controls and Mixed-Cell Meshing

Four settings in `set_mesh` and the **Geometry** tab control almost every mesh quality trade-off:

- **`element size h (m)` (`h`):** Global target edge length before local refinements are applied.
- **`size the mesh from the physics` (`physics_sizing` + `points_per_wavelength`):** Caps element sizes inside each material from the shortest physical wavelength (`12` points per wavelength by default at `order = 1`, `6` at `order = 2`).
- **`Mesh size` (`add_size`):** Overrides target `h`, `max_deviation` on curved arcs, or `min_layers` inside thin sheets on any region or geometric selector.
- **`absorbing layers` (`pml_mode`):** Keep at **Auto** or **Structured** (`"structured"`) to emit native `Quad`, `Prism`, and `Hex` cells inside absorbing wings; select **Inline** (`"inline"`) only when comparing against legacy simplicial PMLs.

{% <gui_code id="t02-mesh" title="Configure Sizing, Refinement & Build the Mesh" cli="nyx run mesh_setup.nys --workspace ."> %}
1. In the **Geometry** tab, set **element size h (m)** (for example `3e-7`).
2. Tick **size the mesh from the physics** and optionally override **ppw** (`points per wavelength`).
3. To refine a small waveguide core or gap locally, add a **Mesh size** feature in **Features** targeting `region(core)` with a tighter `h` (e.g. `4e-8`).
4. Keep **absorbing layers** on **Auto** (or **Structured**), then click **Build mesh**.
5. Under **Mesh** in the viewport toolbar, toggle **edges** and **boundary numbers** to inspect triangle quality and label placement.
---CODE---
nyx.project_open(path="examples/15_soi_wire.nyx.json")

nyx.add_size(
    name="refine_core",
    sel="region(Si)",
    h=4e-8,
)

nyx.set_mesh(
    h=3e-7,
    physics_sizing=True,
    points_per_wavelength=8,
    pml_mode="structured",
    curved=False,
)

mesh_stats = nyx.mesh_build(wait=True)
print(mesh_stats)
{% </gui_code> %}

Enabling `curved = true` switches boundary cells in 3D electromagnetic (`ems`), electrostatic/thermal (`dfs`), and conformal `sheet3d` runs to quadratic `CurvedTet` geometry so curved metal walls or spheres avoid faceted staircasing error.
