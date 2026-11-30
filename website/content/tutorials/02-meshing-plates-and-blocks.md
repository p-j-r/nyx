+++
title = "Meshing Plates, Blocks, and Native Mixed Elements"
weight = 2
description = "Control element size, wavelength-based physics sizing, local refinement patches, curved quadratic elements, and native mixed-cell meshing."

[extra]
kicker = "TUTORIAL 02 · MESHING PLATES & BLOCKS"
tabs = "Geometry"
commands = "add_size · set_mesh · mesh_build"
+++

Before `nyx` can assemble finite-element matrices, it cuts the geometry into small, non-overlapping cells. In 2D plates, it pairs unstructured triangles (`Tri`) with structured quadrilateral absorbing layers (`Quad`). In 3D blocks, it pairs tetrahedra (`Tet`) with native prisms (`Prism`) and hexahedra (`Hex`), avoiding diagonal simplicial cuts inside structured layers.

{{ <interactive_figure src="figures/interactive/mesh_plates.html" number="FIG 02" title="Interactive Colorfigure: Mesh Plates (2D)" meta="Colorfigures · 3D Orbit" caption="Inspect 2D triangulated plates and compare native structured quads against cut triangles via **Cut quads** and **Find worst cell**." height="580" /> }}

{{ <interactive_figure src="figures/interactive/mesh_blocks.html" number="FIG 03" title="Interactive Colorfigure: Mesh Blocks (3D)" meta="Colorfigures · 3D Orbit" caption="Switch **Lift a block**, **Cut into tets**, and **Cutaway** to see why native prisms and hexahedra avoid chiral tetrahedral bias and preserve crystal symmetry." height="580" /> }}

## 1. Key Sizing and Element-Type Controls

Four controls in `set_mesh` and the **Geometry** tab handle almost every mesh quality trade-off:

- **Global element size (`h`):** Sets the baseline edge length in metres before local overrides apply.
- **Physics-based sizing (`physics_sizing` + `points_per_wavelength`):** Limits cell size inside each material from the shortest physical wavelength (`12` points per wavelength at `order = 1`, `6` at `order = 2` by default).
- **Local size overrides (`add_size`):** Tightens `h`, curved-arc chord error (`max_deviation`), or thin-layer element counts (`min_layers`) inside named regions or selector boxes.
- **Absorbing-layer cell type (`pml_mode`):** Leave on `"auto"` or `"structured"` to keep native `Quad`, `Prism`, and `Hex` cells inside absorbing wings; pick `"inline"` only when benchmarking against legacy simplex-split meshes.

{% <gui_code id="t02-mesh" title="Configure Sizing, Refinement & Build the Mesh" cli="nyx run mesh_setup.nys --workspace ."> %}
1. Open the **Geometry** tab and set **element size h (m)** (for instance `3e-7`).
2. Tick **size the mesh from the physics** and set **points per wavelength** if needed (`8` here).
3. To pack finer elements into a waveguide core or narrow gap, add a **Mesh size** feature targeting `region(Si)` with a tighter `h` (`4e-8`).
4. Leave **absorbing layers** on **Auto** (or **Structured**), then click **Build mesh**.
5. In the viewport toolbar under **Mesh**, toggle **edges** and **boundary numbers** to inspect element shape and boundary IDs.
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

Enabling `curved = true` upgrades boundary cells in 3D electromagnetic (`ems`), electrostatic/thermal (`dfs`), and conformal `sheet3d` models to quadratic `CurvedTet` geometry so spheres, cylinders, and curved metal arcs do not suffer faceted staircasing error.
