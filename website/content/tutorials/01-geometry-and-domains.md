+++
title = "Geometry Construction, Regions, and Wafer-Frame Extrusions"
weight = 1
description = "Learn how nyx evaluates shapes in painter's order, resolves overlays into domains, and extrudes 2D patterns along +y or +z in the wafer frame."

[extra]
kicker = "TUTORIAL 01 · GEOMETRY & DOMAINS"
tabs = "Geometry"
commands = "set_param · add_rect · add_circle · add_overlay · geometry_names"
+++

Every `nyx` model uses SI units (metres) in the **wafer frame**: `x` runs laterally across the chip, `z` points perpendicular to the wafer surface, and `y` runs along a waveguide. You build a geometry as an ordered stack of features, then assign domain names at the end with **Regions (overlay)**. Later shapes overwrite earlier ones (painter's order).

{{ <interactive_figure src="figures/interactive/geometry_domains.html" number="FIG 01" title="Interactive Colorfigure: Geometry to Domains" meta="Colorfigures · 3D Orbit" caption="Toggle **Stack the layers**, **Wrap in absorber**, and **Sweep along y** to see painter's order, automatic PML sub-domain splitting, and wafer-frame extrusion." height="580" /> }}

## 1. Painter's Order and Parametric Dimensions

Naming geometric dimensions as parameters (`w`, `t`, `clad_h`) lets parameter sweeps and optimisers update a device without rewriting coordinates by hand. Follow three rules in **Regions (overlay)**:

1. Place broad background regions first (`air`, cladding, substrate).
2. Add patterned cores, etched trenches, and metal electrodes below them so foreground shapes overwrite backgrounds cleanly.
3. Add **absorbing window** or **PML** operations at the end so every touched region splits automatically into `<region>.pml_<piece>` sub-domains.

{% <gui_code id="t01-geom" title="Build a Parametric 2D Cross-Section" cli="nyx run cross_section.nys --workspace ."> %}
1. Open the **Geometry** tab and select **plate (2D)** (or **block** for a 3D slab).
2. Under **Parameters**, click **+ parameter** and add `w = 5e-7`, `t = 3e-7`, and `box_h = 2e-6`.
3. Under **Features**, add shapes driven by expressions (for example `min = [-w/2, 0]`, `max = [w/2, t]` for a waveguide ridge or a circular core with radius `r = 3.5e-7`).
4. Add a **Regions (overlay)** feature and order regions from background to foreground (`air` -> `sub` -> `core`).
5. Expand **Names and numbers** (`region`, `kind`, `number`, `boundary`) to confirm resolved region names and boundary tags before meshing.
---CODE---
nyx.project_new(dim=2, h=2e-7, title="Parametric waveguide cross-section")

nyx.set_param(name="w", value=5e-7)
nyx.set_param(name="t", value=3e-7)

nyx.add_rect(name="clad", min=["-2e-6", "-1e-6"], max=["2e-6", "1.3e-6"])
nyx.add_rect(name="sub",  min=["-2e-6", "-1e-6"], max=["2e-6", "0"])
nyx.add_circle(name="core", center=["0", "3e-7"], r="3.5e-7")

nyx.add_overlay(
    name="regions",
    naming="Region",
    regions=[
        {"name": "air",  "input": "clad", "kind": "Material"},
        {"name": "sub",  "input": "sub",  "kind": "Material"},
        {"name": "core", "input": "core", "kind": "Material"},
    ],
)

print(nyx.geometry_names())
{% </gui_code> %}

## 2. Extruding Along `+y` or `+z` in the Wafer Frame

A 2D layout becomes a 3D solid in two ways:

- **Mesh-level `sweep`:** `set_mesh(..., sweep=[...], sweep_axis="Y" | "Z")` extrudes a 2D cross-section directly into stacked prismatic or hexahedral layers.
- **Geometry-level `add_extrude`:** Sweeps a 2D profile along `"Y"` (waveguide propagation axis, generating `ymin`/`ymax` caps) or `"Z"` (patterned silicon or superconducting chip thicknesses in the wafer plane, paired with `sweep_axis="Z"` in [Application Note 01](/tutorials/optomechanical-crystal-safavi-naeini-2010/)).
