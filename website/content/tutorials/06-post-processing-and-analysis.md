+++
title = "Post-Processing, Stokes Polarisation, Formulas, and Sweeps"
weight = 6
description = "Classify optical mode polarisation on the Poincaré sphere, compute custom quadrature integrals inside Rust, plot line cuts, and automate parameter sweeps."

[extra]
kicker = "TUTORIAL 06 · POST-PROCESSING & ANALYSIS"
tabs = "Analysis · Results"
commands = "analyse · confinement · integrate · line_cut · sweep_run"
+++

Raw field arrays rarely answer a design question directly. Most workflows need mode polarisation shares, optical confinement in one region, gap profiles, or swept metrics across device dimensions. `nyx` runs every reduction directly inside Rust at Gauss quadrature points so `*.nys` scripts never loop over finite elements in Python.

## 1. Phase-Invariant Polarisation on the Poincaré Sphere

Eigensolvers return complex modes with an arbitrary global phase factor $e^{i\theta}$, so comparing raw $\mathrm{Re}(E\_x)$ and $\mathrm{Re}(E\_z)$ changes from run to run. Switching to the **Analysis** tab—or calling `analyse(analysis="polarization", physics="ems")`—integrates bilinear Stokes parameters across the waveguide cross-section. Arbitrary phases cancel identically, placing quasi-TE, quasi-TM, and hybrid/chiral modes at fixed points on the Poincaré sphere.

{{ <interactive_figure src="figures/interactive/polarization_sphere.html" number="FIG 10" title="Interactive Colorfigure: Polarization on the Sphere" meta="Colorfigures · 3D Orbit" caption="Switch **Mode**, **Time convention**, or **Run time** to watch the electric-field vector trace its polarisation ellipse and map onto the Stokes Poincaré sphere." height="580" /> }}

## 2. Field Formulas, Line Cuts, and Parameter Sweeps

Commands such as `integrate`, `confinement`, `extremum`, `probe`, and `line_cut` evaluate text expressions inside `femcore::expr`. Built-in variables expose solved fields (`Ex`, `Ey`, `Ez`, `norm2(E)`, `abs2(Ey)`), coordinates (`x`, `y`, `z`), material constants (`eps_r`, `rho`), region predicates (`region("Si")`), and conditionals (`where(z > 0, ...)`).

{% <gui_code id="t06-post" title="Classify Polarisation, Evaluate Formulas & Sweep" cli="nyx run docs/scripting-samples/mode_figures.nys --workspace ."> %}
1. After solving a waveguide cross-section, open **Analysis** to inspect the Poincaré sphere and Stokes table (TE/TM share, ellipticity, degree of polarisation).
2. Use **Copy table**, **Export CSV...**, or **Export sphere (SVG)...** to save numerical tables and publication plots.
3. For geometry or wavelength scans, open the **Sweep** workflow view (`sweepui`) or run `nyx.sweep_run(...)` in a `*.nys` script.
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

# Line profile across z = 110 nm in the core
cut = nyx.line_cut(
    expr="abs(Ex)^2 + abs(Ez)^2",
    physics="ems",
    n=25,
    **{"from": [-1e-6, 1.1e-7], "to": [1e-6, 1.1e-7]},
)
print("line_cut points:", len(cut["s"]))

# Parametric sweep across core widths
sweep = nyx.sweep_run(
    name="width_scan",
    points=[{"label": "w=%dnm" % int(w * 1e9), "edits": [{"cmd": "set_param", "args": {"name": "w", "value": w}}]}
            for w in [4e-7, 5e-7, 6e-7]],
    post_analyses=[{"cmd": "integrate", "args": {"expr": power, "physics": "ems", "region": "Si"}, "label": "core_energy"}],
)
print(nyx.sweep_table(sweep=sweep["sweep"], wait_s=120))
{% </gui_code> %}

The same `analyse` interface also runs domain reductions for `capacitance_matrix`, hierarchical superconducting `hamiltonian` flux sweeps, `tls_participation`, 2-port `network` synthesis, `piezo_resonator`, and `optomechanics`.
