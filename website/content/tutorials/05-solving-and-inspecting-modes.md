+++
title = "Solving, Inspecting Fields, Convergence Checks, and HDF5 Export"
weight = 5
description = "Run solves in an isolated worker process, inspect un-averaged interface fields, measure mesh convergence errors, and save compressed HDF5 files."

[extra]
kicker = "TUTORIAL 05 · SOLVING & FIELD INSPECTION"
tabs = "Study · Results"
commands = "solve_run · result_info · convergence_check · figure · export_results"
math = true
+++

Clicking **Compute** in the desktop app—or calling `nyx.solve_run()` in a script—launches a separate `nyx-worker` process. Before assembling any matrix, the worker checks expected memory against past runs in `solve_history.jsonl`, solves the discrete system, and sends eigenvalues, residuals, and per-cell fields back to your session.

{{ <interactive_figure src="figures/interactive/mode_field.html" number="FIG 09" title="Interactive Colorfigure: A Solved Mode" meta="Colorfigures · 3D Orbit" caption="Toggle **Mode**, **Mesh**, **Arrows**, and **Send a wave** on the silicon wire waveguide to inspect field confinement, `P2` mesh cards, and propagation along `+y`." height="580" /> }}

## 1. Two Habits for Trustworthy Results

1. **Check un-averaged fields at material boundaries:** Normal electric fields ($E\_z$, $E\_x$) jump sharply across high-index silicon boundaries because $\varepsilon\_1 E\_{\perp,1} = \varepsilon\_2 E\_{\perp,2}$. Standard vertex averaging hides these peaks. Both the **Results** tab and `nyx.figure()` evaluate per-element `CellFields` directly so sharp jumps stay intact.
2. **Verify mesh convergence (`convergence_check`):** Run a 2-grid comparison or a 3-grid Roache Grid Convergence Index (`GCI`) study before trusting sensitive frequencies or Q-factors. On open-boundary Perfectly Matched Layer (`PML`) solves, inspect `layer_frac` alongside $Q = \mathrm{Re}\,f / (2|\mathrm{Im}\,f|)$ to separate physical device modes from unphysical absorber modes.

{% <gui_code id="t05-solve" title="Solve, Verify Mesh Convergence & Export HDF5" cli="nyx run solve_and_export.nys --workspace ."> %}
1. In the **Study** tab, click **Compute**. Live solver progress and Peak RSS memory appear in the status bar, and **Stop** cancels cleanly.
2. Expand **Mesh convergence**, pick **2 grids** or **3 grids (GCI)**, set **finer by** and **tolerance**, and click **Check convergence**.
3. Open **Results** to inspect eigenmodes, choose a field component (`|E|`, `Ex`, `Ey`, `Ez`, or displacement `u`), adjust colour limits, or reload saved `.h5` files via **Load stored fields**.
---CODE---
nyx.project_open(path="examples/15_soi_wire.nyx.json")

# Worker-isolated solve + modal summary
nyx.solve_run()
info = nyx.result_info(physics="ems")
for sol in info[0]["solutions"]:
    print(sol["label"], "val =", sol["value"])

# Multi-grid Richardson / GCI convergence verification
conv = nyx.convergence_check(physics="ems", grids=2, factor=0.6, tolerance=1e-3)
print("converged:", conv.get("converged"))

# Save self-contained project + packed HDF5 fields (zero C libhdf5)
nyx.export_results(path="out/soi_wire.h5", wait=True)
{% </gui_code> %}

Exported `.h5` files use pure-Rust `L2ShuffleLzfPacked` HDF5 chunks carrying both the field arrays and the full project definition, so opening any `.h5` file later in the desktop **Dashboard** restores geometry, mesh, and plots in one step.
