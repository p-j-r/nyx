+++
title = "Post-Processing, Stokes Polarisation, Formulas, and Sweeps"
weight = 6
description = "Classify optical mode polarisation on the Poincaré sphere, evaluate custom field formulas in Rust without Python element loops, and stream parameter sweeps."

[extra]
kicker = "TUTORIAL 06 · POST-PROCESSING & ANALYSIS"
tabs = "Analysis · Results"
commands = "analyse · confinement · integrate · line_cut · sweep_run"
+++

Raw field arrays alone rarely answer device questions: you usually need mode polarisation fractions, confinement factors inside one layer, line profiles along a gap, or sweeps over waveguide width and wavelength. `nyx` runs every reduction inside Rust at quadrature points so scripts never iterate element-by-element.

## Phase-Invariant Polarisation on the Poincaré Sphere

Because complex eigensolvers return modes multiplied by an arbitrary global phase $e^{i\theta}$, comparing raw real parts of `Ex` and `Ez` fluctuates across runs. The **Analysis** tab (`analyse(analysis="polarization", physics="ems")`) integrates bilinear Stokes parameters across the waveguide cross-section, cancelling arbitrary phases identically so quasi-TE, quasi-TM, and circular/hybrid modes map deterministically onto the Poincaré sphere.

{{ <interactive_figure src="figures/interactive/polarization_sphere.html" number="FIG 10" title="Interactive Colorfigure: Polarization on the Sphere" meta="Colorfigures · 3D Orbit" caption="Switch **Mode**, **Time convention**, or **Run time** to watch how the electric field tip traces a polarisation ellipse and maps onto the Stokes Poincaré sphere." height="580" /> }}

## Field Formulas, Line Cuts, and Sweeps

Any text expression accepted by `integrate`, `confinement`, `extremum`, `probe`, or `line_cut` evaluates directly inside `femcore::expr` with built-in access to solution fields (`Ex`, `Ey`, `Ez`, `norm2(E)`, `abs2(Ey)`), spatial coordinates (`x`, `y`, `z`), material fields (`eps_r`, `rho`), region predicates (`region("Si")`), and conditionals (`where(z > 0, ...)`).

{% <gui_code id="t06-post" title="Classify Polarisation, Evaluate Formulas & Sweep" cli="nyx run docs/scripting-samples/mode_figures.nys --workspace ."> %}
1. Switch to the **Analysis** tab after solving an electromagnetic cross-section to view the Poincaré sphere plot and modal **Table** (Stokes shares, ellipticity, degree of polarisation).
2. Click **Copy table**, **Export CSV...**, or **Export sphere (SVG)...** to save publication-ready data and vector plots directly.
3. For swept metrics across parameter values, open the **Sweep** workflow view (`sweepui`) or launch a reproducible batch sweep in a `*.nys` script.
---CODE---
nyx.project_open(path="examples/15_soi_wire.nyx.json")
nyx.solve_run()

# Stokes & Poincare polarisation table
pol = nyx.analyse(analysis="polarization", physics="ems")
print(pol)

# Rust-side quadrature integrals (no Python element loop)
power = "eps_r * norm2(E)"
core  = nyx.integrate(expr=power, physics="ems", region="Si")["value"]
total = nyx.integrate(expr=power, physics="ems")["value"]
print("confinement in Si: %.4f" % (core / total))

# Line profile along z = 110 nm across the core
cut = nyx.line_cut(
    expr="norm(E)", physics="ems", n=25,
    **{"from": [-1e-6, 1.1e-7], "to": [1e-6, 1.1e-7]},
)

# Parametric sweep across core widths with warm reuse optional
sweep = nyx.sweep_run(
    name="width_scan",
    points=[{"label": "w=%dnm" % int(w * 1e9), "edits": [{"cmd": "set_param", "args": {"name": "w", "value": w}}]}
            for w in [4e-7, 5e-7, 6e-7]],
    post_analyses=[{"cmd": "integrate", "args": {"expr": power, "physics": "ems", "region": "Si"}, "label": "core_energy"}],
)
print(nyx.sweep_table(name="width_scan"))
{% </gui_code> %}

From here you can also run domain-specific reductions through `analyse` for `capacitance_matrix`, hierarchical cQED `hamiltonian` flux sweeps, `tls_participation`, 2-port `network` / Touchstone synthesis, `piezo_resonator`, and `optomechanics`.
