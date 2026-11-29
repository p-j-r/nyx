+++
title = "Geometry Construction, Regions, and Wafer-Frame Extrusions"
weight = 1
description = "How nyx evaluates parametric shapes in painter order, resolves overlapping overlays into integer domains, and extrudes 2D cross-sections along +y."

[extra]
kicker = "TUTORIAL 01 · GEOMETRY & DOMAINS"
tabs = "Geometry"
commands = "set_param · add_rect · add_circle · add_overlay · geometry_names"
math = false
+++

Every `nyx` model uses the **wafer frame** and SI units (metres): `x` runs laterally across the chip, `z` points normal to the wafer surface, and `y` is the longitudinal propagation axis. A geometry is an ordered list of features that refer only to earlier features, combined at the end by a **Regions (overlay)** rule where later shapes overwrite earlier ones (painter's order).

{{ <interactive_figure src="figures/interactive/geometry_domains.html" number="FIG 01" title="Interactive Colorfigure: Geometry to Domains" meta="Colorfigures · 3D Orbit" caption="Toggle **Stack the layers**, **Wrap in absorber**, and **Sweep along y** to see painter's order resolution, automatic PML sub-domain splitting, and wafer-frame extrusion." height="580" /> }}

## Painter's Order and Parametric Dimensions

Defining lengths as named parameters (`w`, `t`, `clad_h`) lets parameter sweeps and sensitivity analyses reshape a cross-section without rebuilding feature coordinates by hand. In `Regions (overlay)`:

1. Place broad background domains first (`air`, outer cladding, substrate).
2. Layer patterned slabs, trenches, and waveguide cores below them so later shapes overwrite earlier regions cleanly.
3. Add optional **absorbing window** or **PML** operations after the physical stack so every touched region splits automatically into `<region>.pml_<piece>` sub-domains.

{% <gui_code id="t01-geom" title="Build a Parametric 2D Cross-Section" cli="nyx run cross_section.nys --workspace ."> %}
1. Open the **Geometry** tab in the left rail and select **plate (2D)** (or **block (plate swept along y)** to extrude along `y`).
2. Under **Parameters**, click **+ parameter** to add `w = 5e-7`, `t = 3e-7`, and `box_h = 2e-6`.
3. Under **Features**, add shapes using symbolic expressions (for instance `min = [-w/2, 0]`, `max = [w/2, t]` for a ridge or a circle radius `r = 3.5e-7`).
4. Add a **Regions (overlay)** entry and order regions from background to foreground (`air` -> `sub` -> `core`).
5. Expand **Names and numbers** (`region`, `kind`, `number`, `boundary`) to verify resolved region names and boundary indices before meshing.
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

## Extruding Along Propagation Axis `+y`

A 2D cross-section defined in `(x, z)` converts directly into a 3D slab or block by specifying `sweep` intervals along `+y`. Each interval sets a `thickness` in metres and the cell count `n` along the sweep direction, automatically generating `ymin` and `ymax` end caps plus side boundary tags derived from the profile regions.
